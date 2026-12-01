"""Local audit of vacancy identity, charge and endpoint convergence."""
from pathlib import Path
import json
import hashlib
import sys
import numpy as np
from scipy.optimize import linear_sum_assignment
from pymatgen.core import Structure

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'scripts'))
from validate_interface_snapshot import electron_charge_from_xml

def identify_vacancy(reference,current):
    if not np.allclose(reference.lattice.matrix,current.lattice.matrix,atol=1e-6):
        raise ValueError('Endpoint cell changed')
    li_ref=[i for i,s in enumerate(reference) if s.specie.symbol=='Li']
    li_cur=[i for i,s in enumerate(current) if s.specie.symbol=='Li']
    fw_ref=[i for i,s in enumerate(reference) if s.specie.symbol!='Li']
    fw_cur=[i for i,s in enumerate(current) if s.specie.symbol!='Li']
    if len(li_ref)-len(li_cur)!=1 or len(fw_ref)!=len(fw_cur):raise ValueError('Not a single Li vacancy')
    if [reference[i].specie.symbol for i in fw_ref]!=[current[i].specie.symbol for i in fw_cur]:
        raise ValueError('Framework atom order not preserved')
    shifts=[]
    for i,j in zip(fw_ref,fw_cur):
        _,image=reference.lattice.get_distance_and_image(reference[i].frac_coords,current[j].frac_coords)
        shifts.append(reference.lattice.get_cartesian_coords(current[j].frac_coords+image-reference[i].frac_coords))
    shift=np.mean(shifts,axis=0)
    coords=current.frac_coords[li_cur]-reference.lattice.get_fractional_coords(shift)
    dist=reference.lattice.get_all_distances(coords,reference.frac_coords[li_ref])
    rows,cols=linear_sum_assignment(dist)
    missing=list(set(range(len(li_ref)))-set(cols))
    if len(missing)!=1:raise ValueError('Ambiguous vacancy count')
    return dict(vacancy_site_in_pristine=li_ref[missing[0]],
        Li_assignment_RMS_A=float(np.sqrt(np.mean(dist[rows,cols]**2))),
        Li_assignment_max_A=float(dist[rows,cols].max()),framework_translation_A=shift.tolist())

def main():
    base=ROOT/'results/server_snapshots/Li2S'
    reference=Structure.from_file(base/'CONTCAR');reference.make_supercell([2,2,2])
    inputs=ROOT/'campaigns/diffusion_pilot_v1/Li2S_VLi_minus1'
    snapshot=ROOT/'results/vacancy_endpoint_snapshots';snapshot.mkdir(exist_ok=True)
    data={}
    for name in ['initial','final']:
        expected=identify_vacancy(reference,Structure.from_file(inputs/name/'POSCAR'))
        row=dict(expected=expected,endpoint_converged=False)
        structure=snapshot/(name+'_CONTCAR')
        status=snapshot/(name+'_completed.json')
        if structure.exists():
            row['actual']=identify_vacancy(reference,Structure.from_file(structure))
            row['vacancy_identity_retained']=row['actual']['vacancy_site_in_pristine']==expected['vacancy_site_in_pristine']
            row['structure_sha256']=hashlib.sha256(structure.read_bytes()).hexdigest()
        if status.exists():
            row['DFT']=json.loads(status.read_text())
            row['endpoint_converged']=bool(row.get('vacancy_identity_retained') and row['DFT']['max_force_eV_A']<=.025)
        xml=snapshot/(name+'_vasprun.xml')
        if xml.exists():row['charge_e']=electron_charge_from_xml(xml.read_bytes())
        data[name]=row
    distinct=data['initial']['expected']['vacancy_site_in_pristine']!=data['final']['expected']['vacancy_site_in_pristine']
    report=dict(endpoints=data,expected_vacancy_sites_distinct=distinct,
        endpoint_energy_difference_eV=abs(data['initial']['DFT']['energy_eV']-data['final']['DFT']['energy_eV']) if all('DFT' in data[n] for n in ['initial','final']) else None,
        supercell=[2,2,2],vacancy_fraction_of_Li_sites=1/sum(s.specie.symbol=='Li' for s in reference),
        NEB_barrier_eV=None,ionic_conductivity_S_cm=None,production_transport_admitted=False,
        limitations=['Finite-size convergence pending','Fixed high vacancy concentration is not an equilibrium carrier concentration'])
    (ROOT/'results/Li2S_vacancy_endpoint_audit.json').write_text(json.dumps(report,indent=2))
    print(json.dumps(report,indent=2))

if __name__=='__main__':main()
