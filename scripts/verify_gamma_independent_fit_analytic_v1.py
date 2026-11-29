"""Analytical finite-strain validation fixtures only; no DFT material labels."""
from pathlib import Path
import hashlib,json,sys
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from finite_strain_DFT_contract import states,fit
from audit_gamma_all_closed_strains_v1 import independent_fit

def samples(c,prestress):
    rows=[]
    for point in states():
        f=np.asarray(point['deformation_gradient']);e=np.asarray(point['Green_Lagrange_strain'])
        epsilon=np.array([e[0,0],e[1,1],e[2,2],2*e[1,2],2*e[0,2],2*e[0,1]])
        components=prestress+c@epsilon
        # Physical forward map: prescribed second Piola stress -> Cauchy stress.
        s=np.array([[components[0],components[5],components[4]],
                    [components[5],components[1],components[3]],
                    [components[4],components[3],components[2]]])
        sigma=(f@s@f.T)/np.linalg.det(f)
        rows.append(dict(index=point['index'],deformation_gradient=f.tolist(),Cauchy_tensile_GPa=sigma.tolist(),max_force_eV_A=.001))
    return rows

def main():
    c=np.array([[150,40,30,2,3,4],[40,170,35,1,0,2],[30,35,160,0,1,3],
                [2,1,0,50,3,1],[3,0,1,3,60,2],[4,2,3,1,2,70]],float)
    prestress=np.array([.02,-.01,.015,.004,-.003,.002]);assert np.linalg.eigvalsh(c).min()>0
    positive=samples(c,prestress);independent=independent_fit(positive,states());contract=fit(positive)
    assert contract['accepted']
    errors={k:float(abs(v-c).max()) for k,v in independent.items()}
    assert max(errors.values())<1e-8 and np.allclose(contract['C_raw_GPa'],c,atol=1e-8,rtol=0)
    unstable=c.copy();unstable[-1,-1]=-5;negative=samples(unstable,prestress);negative_fit=fit(negative)
    assert not negative_fit['accepted'] and negative_fit['properties'] is None and np.linalg.eigvalsh(negative_fit['C_raw_GPa']).min()<0
    assert np.allclose(independent_fit(negative,states())['full'],unstable,atol=1e-8,rtol=0)
    try:independent_fit(positive[:-1],states())
    except ValueError as exc:assert 'exactly 24 unique points' in str(exc)
    else:raise AssertionError('Incomplete analytical fixture incorrectly fitted')
    report=dict(validation_fixture_only=True,new_DFT_calculations=0,new_material_property_labels=0,
        known_analytic_C_GPa=c.tolist(),nonzero_second_Piola_intercept_GPa=prestress.tolist(),
        coupled_normal_and_engineering_shear_terms_recovered=True,full_and_half_range_maximum_absolute_error_GPa=errors,
        negative_Born_tensor_preserved_and_rejected=True,incomplete_23_point_fixture_refused=True,
        auditor_sha256=hashlib.sha256((ROOT/'scripts/audit_gamma_all_closed_strains_v1.py').read_bytes()).hexdigest())
    out=ROOT/'results/gamma_independent_fit_analytic_validation_v1.json'
    if out.exists():raise ValueError('Do not overwrite analytical validation')
    out.write_text(json.dumps(report,indent=2),encoding='utf-8');print(json.dumps(report))

if __name__=='__main__':main()
