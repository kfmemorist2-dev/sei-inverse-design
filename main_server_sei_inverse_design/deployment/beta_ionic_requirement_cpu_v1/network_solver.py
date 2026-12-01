import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import cg, spsolve

def conductivity(field, axis, *, phase=None, interface_asr=0.0, voxel_cm=None,
                 terminal_asr=None, return_flux=False, interface_pairs_asr=None, linear_solver=spsolve):
    """Finite volumes on cubic cells, with optional ASR at unlike voxel faces.

    With interfacial resistance enabled, field is in S/cm and interface_asr
    is expressed per local interface area in ohm cm虏. Optional terminal ASR
    maps use the transverse array order after moving the driving axis first.
    Alternatively, interface_pairs_asr assigns ASR to unordered pairs of labels.
    A field with three trailing components gives diagonal conductivity along
    the three spatial array axes, in the same order as those axes.
    A custom linear solver must return the node voltages; flux balance is
    checked independently here.
    """
    field = np.asarray(field)
    directional = field.ndim == 4 and field.shape[-1] == 3
    if field.ndim != 3 and not directional:
        raise ValueError("Expected a cubic-cell scalar field or three diagonal components")
    if axis not in (-3, -2, -1, 0, 1, 2):
        raise ValueError("Driving axis must be a spatial array axis")
    axis %= 3
    if directional and (not np.isfinite(field).all() or (field <= 0).any()):
        raise ValueError("Diagonal conductivity components must be positive and finite")
    spatial = field.shape[:3]
    if not np.isfinite(interface_asr) or interface_asr < 0:
        raise ValueError("Interface ASR must be finite and nonnegative")
    pairs = interface_pairs_asr or {}
    if pairs and interface_asr:
        raise ValueError("Use either a common or pair-specific internal ASR")
    if any(a >= b or not np.isfinite(r) or r < 0 for (a, b), r in pairs.items()):
        raise ValueError("Interface pairs must have ascending distinct labels and nonnegative finite ASR")
    if (interface_asr or pairs or terminal_asr is not None) and (
            not voxel_cm or not np.isfinite(voxel_cm) or voxel_cm <= 0):
        raise ValueError("ASR requires positive voxel spacing")
    if interface_asr or pairs:
        if phase is None or phase.shape != spatial:
            raise ValueError("Internal interface ASR requires phase labels")
        phase = np.moveaxis(phase, axis, 0)
    field = np.moveaxis(field, axis, 0)
    aligned = field.shape[:3]
    indices = np.arange(np.prod(aligned)).reshape(aligned)
    driving_axis = axis
    axis_order = [driving_axis, *(dim for dim in range(3) if dim != driving_axis)]
    rows, cols, weights = [], [], []
    for dim in range(3):
        lo = [slice(None)] * 3
        hi = lo.copy()
        lo[dim], hi[dim] = slice(None, -1), slice(1, None)
        lo, hi = tuple(lo), tuple(hi)
        a, b = indices[lo].ravel(), indices[hi].ravel()
        normal_field = field[..., axis_order[dim]] if directional else field
        resistance = (1/normal_field[lo]+1/normal_field[hi])/2
        if interface_asr:
            resistance += (interface_asr/voxel_cm)*(phase[lo]!=phase[hi])
        for (p, q), asr in pairs.items():
            pair = ((phase[lo] == p) & (phase[hi] == q)) | ((phase[lo] == q) & (phase[hi] == p))
            resistance += (asr/voxel_cm)*pair
        g = (1/resistance).ravel()
        rows.extend((a, b, a, b))
        cols.extend((a, b, b, a))
        weights.extend((g, g, -g, -g))
    shape = (indices.size, indices.size)
    laplacian = coo_matrix((np.concatenate(weights), (np.concatenate(rows), np.concatenate(cols))),
                           shape=shape).tocsr()
    boundary = np.zeros(indices.size)
    rhs = np.zeros(indices.size)
    left = indices[0].ravel()
    right = indices[-1].ravel()
    def terminal_conductance(face, asr):
        values = np.broadcast_to(np.asarray(asr, dtype=float), face.shape)
        if np.isnan(values).any() or (values < 0).any():
            raise ValueError("Terminal ASR must be nonnegative")
        return (1/(0.5/face+values/voxel_cm)).ravel()

    normal_field = field[..., driving_axis] if directional else field
    if terminal_asr is None:
        left_g, right_g = 2*normal_field[0].ravel(), 2*normal_field[-1].ravel()
    else:
        left_g = terminal_conductance(normal_field[0], terminal_asr[0])
        right_g = terminal_conductance(normal_field[-1], terminal_asr[1])
        if not left_g.any() or not right_g.any():
            raise ValueError("Each terminal needs at least one open face")
    boundary[left] += left_g
    boundary[right] += right_g
    rhs[left] = left_g
    voltage = linear_solver(laplacian + diags(boundary), rhs)
    inlet_flux = left_g*(1-voltage[left])
    outlet_flux = right_g*voltage[right]
    inlet, outlet = inlet_flux.sum(), outlet_flux.sum()
    if not np.isclose(inlet, outlet, rtol=1e-8, atol=1e-20):
        raise RuntimeError("Current balance failed")
    effective = float(inlet*aligned[0]/left.size)
    if return_flux:
        shape = aligned[1:]
        return effective, inlet_flux.reshape(shape), outlet_flux.reshape(shape)
    return effective

def solve_voltage(matrix, rhs):
    """Diagonally precondition the symmetric positive-definite voxel network."""
    preconditioner = diags(1 / matrix.diagonal()).tocsr()
    voltage, status = cg(matrix, rhs, M=preconditioner, rtol=1e-13, maxiter=12000)
    residual = np.linalg.norm(matrix @ voltage - rhs) / np.linalg.norm(rhs)
    if status or residual > 1e-8:
        raise RuntimeError(f"Voxel network failed iterative convergence: {status}, residual {residual:.3g}")
    return voltage
