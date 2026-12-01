"""Complete relaxed-ion finite-strain derivatives with work-conjugate stresses."""
import numpy as np
from sei import vrh,cauchy_to_second_piola

ORDER=([0,1,2,1,0,0],[0,1,2,2,2,1])


def states():
    result=[]
    for magnitude in [.005,.01]:
        for component in range(6):
            for sign in [-1,1]:
                e=np.zeros((3,3))
                if component<3:e[component,component]=sign*magnitude
                else:
                    i,j=[(1,2),(0,2),(0,1)][component-3];e[i,j]=e[j,i]=sign*magnitude/2
                values,vectors=np.linalg.eigh(np.eye(3)+2*e)
                f=(vectors*np.sqrt(values))@vectors.T
                result.append(dict(index=len(result),magnitude=magnitude,component=component,sign=sign,
                    Green_Lagrange_strain=e.tolist(),deformation_gradient=f.tolist()))
    return result


def fit(samples,force_limit=.005,tensor_relative_limit=.05,asymmetry_limit_GPa=.1,B_G_range_limit=.15):
    expected=states();data={row['index']:row for row in samples}
    if len(data)!=len(samples) or set(data)!=set(range(24)):raise ValueError('Exactly 24 unique closed strain points required')
    stresses={};forces_ok=True
    for spec in expected:
        row=data[spec['index']];f=np.asarray(spec['deformation_gradient'])
        if not np.allclose(row['deformation_gradient'],f,atol=1e-12,rtol=0):raise ValueError('Wrong prescribed finite deformation')
        sigma=np.asarray(row['Cauchy_tensile_GPa'],float);force=row['max_force_eV_A']
        if sigma.shape!=(3,3) or not np.isfinite(sigma).all() or not np.isfinite(force) or force<0:raise ValueError('Finite actual derivatives required')
        forces_ok&=force<=force_limit
        stresses[(spec['magnitude'],spec['component'],spec['sign'])]=cauchy_to_second_piola(sigma,f)[ORDER]
    tensors={}
    for magnitude in [.005,.01]:
        tensors[magnitude]=np.column_stack([(stresses[(magnitude,j,1)]-stresses[(magnitude,j,-1)])/(2*magnitude) for j in range(6)])
    # Least-squares slope with an intercept over symmetric +/- strain points.
    combined=sum(c*m*m for m,c in tensors.items())/sum(m*m for m in tensors)
    half=tensors[.005];asym=max(float(abs(c-c.T).max()) for c in [combined,half])
    relative=float(np.linalg.norm(combined-half)/max(np.linalg.norm(half),1e-30))
    full_properties=half_properties=None;reason=None;sensitivity=None
    try:
        full_properties=vrh((combined+combined.T)/2);half_properties=vrh((half+half.T)/2)
        sensitivity=max(abs(full_properties[k]/half_properties[k]-1) for k in ['B_GPa','G_GPa'])
    except ValueError as exc:reason=str(exc)
    accepted=bool(forces_ok and reason is None and relative<=tensor_relative_limit and asym<=asymmetry_limit_GPa and sensitivity<=B_G_range_limit)
    return dict(accepted=accepted,all_24_forces_accepted=bool(forces_ok),C_raw_GPa=combined.tolist(),C_half_range_raw_GPa=half.tolist(),
        maximum_asymmetry_GPa=asym,relative_tensor_range_difference=relative,B_G_range_sensitivity=sensitivity,
        rejection_reason=reason,properties=full_properties if accepted else None,
        half_range_properties=half_properties if accepted else None,
        limits=dict(force_eV_A=force_limit,tensor_relative=tensor_relative_limit,asymmetry_GPa=asymmetry_limit_GPa,B_G_range=B_G_range_limit),
        native_IBRION6_tensor=False,full_phonon_stability_verified=False,fracture_toughness=None,ionic_conductivity_S_cm=None)
