"""Prepare matched solid interface and fragment geometries from audited DFT parents."""
import hashlib
import json
import sqlite3
import zipfile
from contextlib import closing
from itertools import islice, product

import numpy as np
from pymatgen.analysis.interfaces.coherent_interfaces import CoherentInterfaceBuilder
from pymatgen.analysis.interfaces.zsl import ZSLGenerator
from pymatgen.analysis.structure_matcher import StructureMatcher
from pymatgen.core import Structure
from pymatgen.io.vasp import Poscar
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer

from optimize_sei_composites import ROOT


DB = ROOT / "results/crystal_database_v1/sei_crystal_phases.sqlite"
OUT = ROOT / "results/beta_halide_coherent_interfaces_v1"
CALCULATIONS = {
    "LiF": ("COD:9008667","DFT:LiF:original_native:b20db892444c8dcf"),
    "LiCl": ("COD:9008665","DFT:L2:LiCl_COD9008665:native:job195116"),
    "beta_Li3N": ("project_polymorph:beta_Li3N_ideal","DFT:L2:beta_Li3N_ideal:native:job194841"),
}
HALIDE_PLANES = ((1,0,0),(1,1,0),(1,1,1))
BETA_PLANES = ((0,0,1),(1,0,0),(1,1,0))
FORMAL = {"Li":1,"F":-1,"Cl":-1,"N":-3}
SCREEN = dict(max_principal_strain=.05,max_2D_area_A2=240.,max_atoms=260,
              min_periodic_distance_A=1.2,max_formal_dipole_density_e_A=.05)


def sha(payload):
    return hashlib.sha256(payload).hexdigest()


def audited_parent(db, phase, calculation):
    query = """SELECT g.structure_json,g.raw_structure_sha256,r.source_audit_path,
                      r.source_audit_sha256,r.provenance_json FROM calculation_record r
               JOIN calculation_geometry g ON g.calculation_id=r.id
               WHERE r.id=? AND r.single_phase_id=? AND g.role='undisplaced_relaxed_parent'"""
    encoded, digest, audit, audit_sha, provenance = db.execute(query,(calculation,phase)).fetchone()
    assert sha((ROOT/audit).read_bytes())==audit_sha
    stored = Structure.from_dict(json.loads(encoded))
    provenance = json.loads(provenance)
    source = provenance["source_archive"]
    if "parent_member" in provenance:
        archive = ROOT/"results/server_bundles"/source["file"]
        member = provenance["parent_member"]
    else:
        archive = ROOT/source["local_file"]
        member = "campaigns/Level1_parent_native_elastic_GPU_v1/LiCl_COD9008665/job_195116/base0075/POSCAR"
    assert archive.stat().st_size==source["bytes"] and sha(archive.read_bytes())==source["sha256"]
    with zipfile.ZipFile(archive) as raw:
        payload = raw.read(member)
    assert sha(payload)==digest
    parent = Structure.from_str(payload.decode(),fmt="poscar")
    assert parent.is_ordered and parent.composition==stored.composition
    assert np.allclose(parent.lattice.matrix,stored.lattice.matrix,atol=1e-8,rtol=0)
    assert np.allclose(parent.frac_coords,stored.frac_coords,atol=1e-8,rtol=0)
    analyzer = SpacegroupAnalyzer(parent,symprec=.01)
    spacegroup = analyzer.get_space_group_number()
    conventional = analyzer.get_conventional_standard_structure()
    assert StructureMatcher(scale=False).fit(parent,conventional)
    return conventional,dict(phase_id=phase,calculation_id=calculation,parent_sha256=digest,
        audit_path=audit,audit_sha256=audit_sha,raw_member=member,spacegroup=spacegroup,
        standardization_symprec_A=.01,conventional_structure=conventional.as_dict())


def geometric_checks(interface, *, coherent_strain=None):
    cell = interface.lattice.matrix
    normal = np.cross(*cell[:2])
    area = float(np.linalg.norm(normal))
    normal /= area
    height = float(cell[2]@normal)
    z = np.mod(interface.cart_coords@normal,height)
    sorted_z = np.sort(z)
    gaps = np.diff(np.r_[sorted_z,sorted_z[0]+height])
    vacuum = float(gaps.max())
    z = np.mod(z-sorted_z[(np.argmax(gaps)+1)%len(z)],height)
    charges = np.array([FORMAL[s.specie.symbol] for s in interface])
    parts = np.array(interface.site_properties["interface_label"])
    component_charges = {label:int(charges[parts==label].sum()) for label in ("substrate","film")}
    density = float(charges@z/area)
    matrix = interface.distance_matrix.copy()
    np.fill_diagonal(matrix,np.inf)
    minimum = float(matrix.min())
    cross = float(matrix[np.ix_(parts=="substrate",parts=="film")].min())
    strain = np.asarray(interface.interface_properties["strain"] if coherent_strain is None else coherent_strain)
    maximum = float(np.abs(np.linalg.eigvalsh(strain)).max())
    reasons = []
    if any(component_charges.values()): reasons.append("nonneutral_formal_fragment")
    if abs(density) > SCREEN["max_formal_dipole_density_e_A"]: reasons.append("formal_normal_dipole")
    if minimum < SCREEN["min_periodic_distance_A"] or vacuum < 14.9: reasons.append("collision_or_vacuum")
    if maximum > SCREEN["max_principal_strain"]: reasons.append("coherent_strain")
    if area > SCREEN["max_2D_area_A2"] or len(interface) > SCREEN["max_atoms"]: reasons.append("size_budget")
    return dict(atoms=len(interface),area_A2=area,vacuum_A=vacuum,min_distance_A=minimum,
                minimum_cross_interface_distance_A=cross,formal_fragment_charges_e=component_charges,
                formal_dipole_per_area_e_A=density,film_Green_strain=strain.tolist(),
                maximum_absolute_principal_Green_strain=maximum,geometry_screen_reasons=reasons)


def write_matched_triplet(interface, folder, *, root=OUT):
    folder.mkdir(parents=True,exist_ok=True)
    order = sorted(range(len(interface)),key=lambda i:interface[i].specie.symbol)
    labels = interface.site_properties["interface_label"]
    indices = {"combined":order, **{part:[i for i in order if labels[i]==part] for part in ("substrate","film")}}
    assert sorted(indices["substrate"]+indices["film"]) == list(range(len(interface)))
    records = {}
    for name, included in indices.items():
        actual = Structure(interface.lattice,[interface[i].specie for i in included],interface.frac_coords[included])
        path = folder/(name+".vasp")
        Poscar(actual).write_file(path)
        contents = path.read_bytes()
        reconstructed = Structure.from_str(contents.decode(),fmt="poscar")
        assert [site.specie for site in reconstructed] == [site.specie for site in actual]
        assert np.allclose(reconstructed.lattice.matrix,interface.lattice.matrix,atol=1e-8,rtol=0)
        assert np.allclose(reconstructed.frac_coords,actual.frac_coords,atol=1e-8,rtol=0)
        records[name] = dict(geometry_path=path.relative_to(root).as_posix(),sha256=sha(contents),
                             source_atom_indices=included,formula=actual.formula)
    return records


def main():
    with closing(sqlite3.connect(DB.resolve().as_uri()+"?mode=ro",uri=True)) as db:
        sources = {name:audited_parent(db,*ids) for name,ids in CALCULATIONS.items()}
    assert [sources[name][1]["spacegroup"] for name in CALCULATIONS] == [225,225,194]
    OUT.mkdir(exist_ok=False)
    rows = []
    for halide, plane, beta_plane in product(("LiF","LiCl"),HALIDE_PLANES,BETA_PLANES):
        builder = CoherentInterfaceBuilder(substrate_structure=sources[halide][0],film_structure=sources["beta_Li3N"][0],
            substrate_miller=plane,film_miller=beta_plane,label_index=True,
            zslgen=ZSLGenerator(max_area=240.,max_length_tol=.04,max_angle_tol=.03))
        passed=[]
        attempts=[]
        for end in builder.terminations if builder.zsl_matches else ():
            variants = builder.get_interfaces(end,gap=2.,vacuum_over_film=15.,
                          film_thickness=10.,substrate_thickness=10.,in_layers=False)
            for candidate in islice(variants,8):
                checks = geometric_checks(candidate)
                attempts.append(dict(termination=end,**checks))
                if not checks["geometry_screen_reasons"]:
                    passed.append((candidate,attempts[-1]))
        passed.sort(key=lambda item:(item[1]["atoms"],item[1]["maximum_absolute_principal_Green_strain"]))
        name = f"{halide}_{''.join(map(str,plane))}_beta_{''.join(map(str,beta_plane))}"
        selected=[dict(record,inputs=write_matched_triplet(candidate,OUT/name/f"candidate_{i:02d}"))
                  for i,(candidate,record) in enumerate(passed[:2],1)]
        rows.append(dict(halide=halide,halide_hkl=plane,beta_hkl=beta_plane,
                         total_ZSL_matches=len(builder.zsl_matches),terminations=len(builder.terminations),
                         attempts=attempts,selected=selected))
        print(name,len(builder.zsl_matches),len(attempts),len(selected),flush=True)
    report=dict(phase_sources={name:entry for name,(_,entry) in sources.items()},criteria=SCREEN,
                slab_thickness_nominal_A=10.,initial_gap_A=2.,vacuum_nominal_A=15.,
                match_limit_per_termination=8,candidates_written=rows,
                scope="Conventional cells from audited DFT parents. Initial coherent slabs, one unrelaxed lateral "
                      "registry per lattice match. Formal dipole is a geometric proxy. Nothing is relaxed or "
                      "submitted, and no separation energy, wet adhesive strength or fracture property is assigned.")
    (OUT/"manifest.json").write_text(json.dumps(report,indent=2,allow_nan=False),encoding="utf-8")


if __name__=="__main__":
    main()
