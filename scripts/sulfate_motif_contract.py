"""Prospective geometric identity screen derived from the actual source crystal."""
from pathlib import Path
import hashlib,json
from pymatgen.core import Structure,Composition

ROOT=Path(__file__).resolve().parents[1]
CONTRACT=ROOT/'results/Li2SO4_source_derived_motif_contract_v1.json'
def sha(data):return hashlib.sha256(data).hexdigest()

def source_structure():
    package=ROOT/'deployment/crystal_cohort_level1_GPU_v1';config=json.loads((package/'manifest.json').read_bytes());entry=next(v for v in config['materials'] if v['case']=='Li2SO4_COD1010467');path=package/entry['POSCAR']
    if sha(path.read_bytes())!=config['files'][entry['POSCAR']]:raise ValueError('Actual frozen sulfate source coordinates differ')
    return Structure.from_file(path),path

def derive():
    structure,path=source_structure();shells=[]
    for site in structure:
        if site.specie.symbol!='S':continue
        distances=sorted(float(n.nn_distance) for n in structure.get_neighbors(site,6.) if n.specie.symbol=='O')
        if len(distances)<5:raise ValueError('Insufficient source oxygen neighbors')
        shells.append(dict(first_four_S_O_distances_A=distances[:4],fifth_O_distance_A=distances[4]))
    fourth=max(v['first_four_S_O_distances_A'][-1] for v in shells);fifth=min(v['fifth_O_distance_A'] for v in shells)
    if not fourth<fifth:raise ValueError('No global source separation between fourth and fifth oxygen shells')
    return dict(formula='Li2SO4',source_POSCAR=path.relative_to(ROOT).as_posix(),source_POSCAR_sha256=sha(path.read_bytes()),
                source_sulfur_neighbor_shells=shells,largest_fourth_O_distance_A=fourth,smallest_fifth_O_distance_A=fifth,
                prospective_S_O_cutoff_A=(fourth+fifth)/2,rule='Midpoint of global fourth/fifth source S-O shell gap; exactly4O perS and1S perO',
                geometric_identity_only=True,oxidation_state_or_phase_stability_assigned=False)

def screen_with_contract(structure,contract):
    if structure.composition.element_composition.reduced_composition!=Composition('Li2SO4').reduced_composition:return dict(applicable=False,geometric_motif_passed=False)
    cutoff=contract['prospective_S_O_cutoff_A'];sulfur=[];oxygen=[]
    for site in structure:
        if site.specie.symbol=='S':sulfur.append([float(n.nn_distance) for n in structure.get_neighbors(site,cutoff) if n.specie.symbol=='O'])
        if site.specie.symbol=='O':oxygen.append([float(n.nn_distance) for n in structure.get_neighbors(site,cutoff) if n.specie.symbol=='S'])
    passed=bool(sulfur and oxygen and all(len(v)==4 for v in sulfur) and all(len(v)==1 for v in oxygen))
    return dict(applicable=True,geometric_motif_passed=passed,S_O_degrees=[len(v) for v in sulfur],O_S_degrees=[len(v) for v in oxygen],
                S_O_distances_A=sulfur,prospective_source_derived_cutoff_A=cutoff,source_POSCAR_sha256=contract['source_POSCAR_sha256'],
                scope='Source-relative isolated SO4 connectivity only; no bond order, oxidation state, thermodynamic or phonon stability assignment')

def screen_sulfate_motif(structure):
    contract=json.loads(CONTRACT.read_bytes())
    if contract!=derive():raise ValueError('Prospective source-derived sulfate motif contract changed')
    result=screen_with_contract(structure,contract);result['prospective_contract_sha256']=sha(CONTRACT.read_bytes());return result

if __name__=='__main__':
    if CONTRACT.exists():raise ValueError('Do not overwrite prospective structure identity contract')
    contract=derive();source,_=source_structure();check=screen_with_contract(source,contract)
    seed=Structure.from_file(ROOT/'deployment/sulfate_Level1_chunked_GPU_v1/restart_seed_POSCAR');seed_check=screen_with_contract(seed,contract)
    if not check['geometric_motif_passed'] or not seed_check['geometric_motif_passed']:raise ValueError('Source/actual closed seed does not retain source sulfate connectivity')
    CONTRACT.write_text(json.dumps(contract,indent=2),encoding='utf-8')
    (CONTRACT.parent/'Li2SO4_source_and_closed_seed_motif_validation_v1.json').write_text(json.dumps(dict(source=check,actual_closed_seed=seed_check,new_DFT_outputs_used=False,contract_fixed_before_new_final_structure=True),indent=2))
    print(json.dumps(dict(prospective_cutoff_A=contract['prospective_S_O_cutoff_A'],source_and_closed_seed_passed=True)))
