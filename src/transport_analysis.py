"""He2017-style Einstein/NE analysis, plus explicit collective Li correlation.

Input is already unwrapped, equilibrated, fixed-cell NVT. This module never
unwraps a sparsely sampled trajectory, invents a carrier population or admits MD.
"""
import numpy as np

ELEMENTARY_CHARGE_C=1.602176634e-19
BOLTZMANN_J_K=1.380649e-23


def nernst_einstein(diffusivity_m2_s, temperature_K, number_density_m3, charge_e=1):
    values=np.array([diffusivity_m2_s,temperature_K,number_density_m3,charge_e],float)
    if not np.isfinite(values).all() or diffusivity_m2_s<0 or temperature_K<=0 or number_density_m3<=0 or charge_e==0:
        raise ValueError('Finite D>=0, T>0, n>0 and nonzero ionic charge required')
    charge=abs(charge_e)*ELEMENTARY_CHARGE_C
    mobility=charge*diffusivity_m2_s/(BOLTZMANN_J_K*temperature_K)
    sigma=number_density_m3*charge*mobility
    return dict(mobility_NE_m2_V_s=float(mobility),conductivity_NE_S_m=float(sigma),
                conductivity_NE_S_cm=float(sigma/100))


def analyze_li_transport(unwrapped_positions_A,frame_interval_fs,temperature_K,volume_A3,
                         fit_window_fs,axes=(0,1,2),framework_displacement_A=None):
    """Multi-origin self and collective MSD for ONE Li species, charge +e.

    framework_displacement_A is a (frames,3) displacement of the immobile
    framework, with periodic unwrapping handled upstream. Never subtract the
    Li sublattice's own mean: that would erase the collective current.
    Reduced axes describe directional diffusivity, not a bulk conductivity
    of a vacuum slab. volume_A3 must be a physically defined conducting volume.
    """
    xyz=np.asarray(unwrapped_positions_A,float)
    if xyz.ndim!=3 or xyz.shape[2]!=3 or xyz.shape[0]<10 or xyz.shape[1]<1 or not np.isfinite(xyz).all():
        raise ValueError('Expected finite unwrapped coordinates (>=10 frames, >=1 Li, 3)')
    if (not np.isfinite([frame_interval_fs,temperature_K,volume_A3]).all()
            or min(frame_interval_fs,temperature_K,volume_A3)<=0):
        raise ValueError('Positive finite interval, temperature and physical volume required')
    axes=tuple(axes)
    if not axes or len(set(axes))!=len(axes) or any(a not in (0,1,2) for a in axes):
        raise ValueError('Axes must be distinct Cartesian axes')
    if framework_displacement_A is not None:
        drift=np.asarray(framework_displacement_A,float)
        if drift.shape!=(len(xyz),3) or not np.isfinite(drift).all():raise ValueError('Invalid framework displacement')
        xyz=xyz-drift[:,None,:]
    window=np.asarray(fit_window_fs,float)
    if window.shape!=(2,) or not np.isfinite(window).all() or not 0<window[0]<window[1]:
        raise ValueError('Explicit positive increasing lag-time fit window required')
    max_lag=min(len(xyz)//2,int(np.floor(window[1]/frame_interval_fs)))
    min_lag=max(1,int(np.ceil(window[0]/frame_interval_fs)))
    lags=np.arange(min_lag,max_lag+1)
    if len(lags)<4:raise ValueError('At least four lag points within the first half trajectory required')
    # Cap cost without changing requested time bounds. Lags are correlated;
    # ordinary least-squares errors are not valid confidence intervals.
    lags=np.unique(np.linspace(min_lag,max_lag,min(200,len(lags))).round().astype(int))
    tracer=[];collective=[];origins=[];self_matrices=[];collective_matrices=[]
    n=xyz.shape[1];dimension=len(axes)
    for lag in lags:
        displacement=(xyz[lag:]-xyz[:-lag])[:,:,axes]
        self_matrices.append(np.einsum('tni,tnj->ij',displacement,displacement)/(len(displacement)*n))
        summed=displacement.sum(axis=1)
        collective_matrices.append(summed.T@summed/(len(displacement)*n))
        tracer.append(float(np.mean(np.sum(displacement**2,axis=2))))
        collective.append(float(np.mean(np.sum(displacement.sum(axis=1)**2,axis=1))/n))
        origins.append(int(len(displacement)))
    times=lags*frame_interval_fs
    slope,intercept=np.polyfit(times,tracer,1)
    collective_slope,collective_intercept=np.polyfit(times,collective,1)
    # 1 Angstrom^2/fs = 1e-5 m^2/s.
    diffusion=float(slope/(2*dimension)*1e-5)
    charge_diffusion=float(collective_slope/(2*dimension)*1e-5)
    density=n/(volume_A3*1e-30)
    # Tensor definition has 2t, whereas the scalar trace average has 2*d*t.
    # Retain negative fitted eigenvalues as a statistical diagnostic; clipping
    # them would manufacture a physically admissible transport label.
    self_tensor=np.polyfit(times,np.asarray(self_matrices).reshape(len(times),-1),1)[0].reshape(dimension,dimension)*.5e-5
    collective_tensor=np.polyfit(times,np.asarray(collective_matrices).reshape(len(times),-1),1)[0].reshape(dimension,dimension)*.5e-5
    conductivity_factor=density*ELEMENTARY_CHARGE_C**2/(BOLTZMANN_J_K*temperature_K)
    prediction=slope*times+intercept
    variance=float(np.sum((np.array(tracer)-np.mean(tracer))**2))
    r2=float(1-np.sum((np.array(tracer)-prediction)**2)/variance) if variance>0 else None
    log_exponent=float(np.polyfit(np.log(times),np.log(tracer),1)[0]) if min(tracer)>0 else None
    result=dict(Li_count=n,axes=list(axes),dimension=dimension,temperature_K=float(temperature_K),
        conducting_volume_A3=float(volume_A3),Li_number_density_m3=float(density),
        fit_lag_time_fs=times.tolist(),time_origins_per_lag=origins,
        tracer_MSD_A2=tracer,collective_Li_MSD_per_ion_A2=collective,
        tracer_intercept_A2=float(intercept),collective_intercept_A2=float(collective_intercept),
        D_self_m2_s=diffusion,D_collective_Li_m2_s=charge_diffusion,
        D_self_tensor_m2_s=self_tensor.tolist(),D_collective_Li_tensor_m2_s=collective_tensor.tolist(),
        conductivity_NE_tensor_S_cm=(self_tensor*conductivity_factor/100).tolist(),
        conductivity_collective_Li_tensor_S_cm=(collective_tensor*conductivity_factor/100).tolist(),
        mobility_NE_tensor_m2_V_s=(self_tensor*ELEMENTARY_CHARGE_C/(BOLTZMANN_J_K*temperature_K)).tolist(),
        tensor_axes_Cartesian=list(axes),
        D_self_tensor_eigenvalues_m2_s=np.linalg.eigvalsh(self_tensor).tolist(),
        D_collective_Li_tensor_eigenvalues_m2_s=np.linalg.eigvalsh(collective_tensor).tolist(),
        tensor_interpretation='Finite-window slope estimates, without positivity clipping or transport admission',
        tracer_fit_R2=r2,MSD_log_slope=log_exponent,
        correlation_factor_definition='f = D_collective_Li / D_self; not its inverse',
        f=float(charge_diffusion/diffusion) if diffusion>0 else None,
        drift_correction='framework_displacement' if framework_displacement_A is not None else 'none_explicitly_supplied',
        total_multispecies_conductivity_S_cm=None,production_transport_admitted=False,
        uncertainty_status='Correlated-lag regression has no independent confidence interval; replicate/block and hopping convergence required',
        method_reference='https://pmc.ncbi.nlm.nih.gov/articles/PMC5482052/')
    if diffusion>=0:result.update(nernst_einstein(diffusion,temperature_K,density))
    else:result.update(conductivity_NE_S_cm=None,conductivity_NE_S_m=None,mobility_NE_m2_V_s=None)
    result['conductivity_collective_Li_S_cm']=(nernst_einstein(charge_diffusion,temperature_K,density)['conductivity_NE_S_cm']
        if charge_diffusion>=0 else None)
    return result
