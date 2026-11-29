"""Independent source-to-reconstruction audit, with no energetic admission."""
from pathlib import Path
import hashlib
import json
import numpy as np
from monty.serialization import loadfn
ROOT=Path(__file__).resolve().parents[1]
OXI={'Li':1,'Ag':1,'S':-2}
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    base=ROOT/'campaigns/paper_Ag2S_interface_geometry_v3';folder=ROOT/'campaigns/paper_compensated_interface_geometry_v2'
    manifest_path=folder/'manifest.json';config=json.loads(manifest_path.read_text());rows=[]
    for row in config['candidates']:
        source_path=base/row['source_candidate'];path=folder/row['file']
        if sha(source_path)!=row['source_structure_sha256'] or sha(path)!=row['structure_sha256']:raise ValueError('Raw structure source differs')
        source=loadfn(source_path);actual=loadfn(path);labels=source.site_properties['interface_label']
        if source.species!=actual.species or source.composition!=actual.composition or labels!=actual.site_properties['interface_label']:raise ValueError('Species/order/stoichiometry changed')
        if not np.allclose(source.lattice.matrix[:2],actual.lattice.matrix[:2],atol=1e-9,rtol=0):raise ValueError('Epitaxial in-plane matching changed')
        normal=np.cross(*actual.lattice.matrix[:2]);area=np.linalg.norm(normal);normal/=area
        heights={};components={}
        for label in ['substrate','film']:
            indices=[i for i,x in enumerate(labels) if x==label];q=np.array([OXI[actual[i].specie.symbol] for i in indices])
            old=source.cart_coords[indices]@normal;z=actual.cart_coords[indices]@normal
            if q.sum()!=0:raise ValueError('Non-neutral component after reconstruction')
            original_dipole=float(q@old);dipole=float(q@z)
            if abs(dipole)>1e-7:raise ValueError('Residual component formal dipole')
            delta=actual.cart_coords[indices]-source.cart_coords[indices]
            # JSON readback wraps sites into the in-plane periodic cell. Remove
            # only equivalent a/b translations; retain the physical normal move.
            branch=delta@np.linalg.inv(actual.lattice.matrix);branch[:,:2]-=np.rint(branch[:,:2]);delta=branch@actual.lattice.matrix
            if not np.allclose(delta-(delta@normal)[:,None]*normal,0,atol=1e-8,rtol=0):raise ValueError('Unrecorded lateral rearrangement')
            moved={m['atom']:m['reconstruction_normal_displacement_A'] for m in row['moved_atoms'] if m['component']==label}
            unchanged=[j for j,i in enumerate(indices) if i not in moved]
            if not unchanged:raise ValueError('No component rigid-shift reference atoms')
            shift=float(np.mean((delta@normal)[unchanged]));expected=np.array([shift+moved.get(i,0) for i in indices])
            if not np.allclose(delta@normal,expected,atol=1e-8,rtol=0):raise ValueError('Atomic movement provenance differs')
            heights[label]=z
            components[label]=dict(formal_charge_e=0,source_formal_dipole_eA=original_dipole,
                reconstructed_formal_dipole_eA=dipole,moved_atom_indices=sorted(moved),rigid_normal_shift_A=shift)
        q=np.array([OXI[site.specie.symbol] for site in actual]);z=actual.cart_coords@normal
        dipole=float(q@z);height=float(actual.lattice.matrix[2]@normal);ordered=np.sort(z%height)
        vacuum=float(np.diff(np.r_[ordered,ordered[0]+height]).max())
        dist=actual.distance_matrix;np.fill_diagonal(dist,np.inf);minimum=float(dist.min())
        gap=float(min(heights['film'])-max(heights['substrate']))
        if abs(vacuum-row['source_original_geometry']['vacuum_gap_A'])>1e-6 or abs(gap-2)>1e-6 or minimum<=1.2:raise ValueError('Vacuum/gap/overlap gate failed')
        if abs(dipole/area)>1e-8:raise ValueError('Total formal dipole failed')
        rows.append(dict(id=row['id'],source_split_group=row['source_structure_sha256'],atoms=len(actual),components=components,
            formal_dipole_density_e_A=dipole/area,minimum_periodic_distance_A=minimum,vacuum_gap_A=vacuum,initial_gap_A=gap,
            source_maximum_principal_Green_strain=row['maximum_absolute_principal_Green_strain'],
            below_5percent_principal_Green_strain=bool(row['maximum_absolute_principal_Green_strain']<=.05),
            geometric_screen_passed=True,electronic_polarization_verified=False,relaxed_interface_stability_verified=False))
    out=ROOT/'results/compensated_paper_interface_raw_geometry_audit_v1';out.mkdir(exist_ok=False)
    report=dict(manifest_sha256=sha(manifest_path),candidates=rows,geometric_passes=len(rows),
        below_5percent_strain_candidates=sum(r['below_5percent_principal_Green_strain'] for r in rows),
        candidate_count_is_not_independent_sample_count=True,DFT_labels_created=0,
        limitation='Actual ion relocations create new reconstructed finite-slab candidates. They are not recovered author inputs or proven ground-state interfaces. Formal-charge dipole cancellation does not prove electronic insulation, real polarization compensation, interfacial stability, adhesion or Li transport.')
    (out/'analysis.json').write_text(json.dumps(report,indent=2));(out/'executed_analyzer.py').write_bytes(Path(__file__).read_bytes())
    print(json.dumps(dict(output=str(out.relative_to(ROOT)),geometric_passes=len(rows),under_5percent_strain=report['below_5percent_strain_candidates'],DFT_labels_created=0)))

if __name__=='__main__':main()
