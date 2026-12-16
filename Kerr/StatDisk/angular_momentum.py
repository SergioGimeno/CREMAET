import json
import pathlib
from math import isfinite

import numpy as np
import scipy as sp
import scipy.interpolate
import scipy.optimize

from . import numerics


with open(pathlib.Path('StatDisk/paths.json')) as f:
    PATHS = json.load(f)
for key, path in PATHS.items():
    PATHS[key] = pathlib.Path(path)


class _NoBracketError(RuntimeError):
    """The interval has no sign change and neither endpoint meets the tolerance."""


def compute_full_potential(radial_pot, full_ang_mom, pot_cusp):
    radial_coord_array, radial_potential_array = radial_pot
    r_array = full_ang_mom['r']
    theta_array = full_ang_mom['theta']
    gtt_array = full_ang_mom['gtt']
    gtphi_array = full_ang_mom['gtphi']
    gphiphi_array = full_ang_mom['gphiphi']
    gtt_radial_array = full_ang_mom['gtt_radial']
    gtphi_radial_array = full_ang_mom['gtphi_radial']
    gphiphi_radial_array = full_ang_mom['gphiphi_radial']
    r0_array = full_ang_mom['r0']
    l_array = full_ang_mom['l0']

    potential_radial_spline = numerics.potential_spline(radial_coord_array, radial_potential_array)
    radial_index = np.sum(theta_array == np.pi/2)
    len_r_array = len(r_array)
    if radial_index == 0 or len_r_array % radial_index:
        raise ValueError("The potential requires a rectangular radial/angular grid")
    for key in ('theta', 'gtt', 'gtphi', 'gphiphi', 'gtt_radial',
                'gtphi_radial', 'gphiphi_radial', 'r0', 'l0', 'grr', 'gthetatheta'):
        if len(full_ang_mom[key]) != len_r_array:
            raise ValueError("Misaligned metric or angular-momentum array: " + key)
    r_grid = r_array.reshape(-1, radial_index)
    theta_grid = theta_array.reshape(-1, radial_index)
    if not (np.all(r_grid == r_grid[-1]) and np.all(theta_grid == theta_grid[:, :1])):
        raise ValueError("The potential grid is not rectangular")

    # Keep every grid cell, including the axis and physically excluded cells.
    full_pot = np.empty((7, len_r_array), dtype=float)
    full_pot[0] = r_array
    full_pot[1] = theta_array
    full_pot[2] = gtt_array
    full_pot[3] = gtphi_array
    full_pot[4] = gphiphi_array
    full_pot[5] = l_array
    full_pot[6] = 10
    excluded = ((r0_array == -1) | (theta_array == 0)
                | ((r_array <= pot_cusp['r_int_max']) & (theta_array >= np.pi/200)))
    full_pot[5, excluded] = 0
    active = ~excluded
    active_indices = np.flatnonzero(active)
    if '_radial_geometry' in full_ang_mom:
        radial_part = numerics.radial_potential_values(full_ang_mom['_radial_geometry'],
            full_ang_mom['_radial_law'], radial_coord_array, radial_potential_array, r0_array[active])
    else:
        radial_part = potential_radial_spline(r0_array[active])
    u_t_full = _u_t_formula(
        gtt_array[active], gtphi_array[active], gphiphi_array[active], l_array[active]
    )
    u_t_radial = _u_t_formula(
        gtt_radial_array[active], gtphi_radial_array[active],
        gphiphi_radial_array[active], l_array[active]
    )
    if not np.isfinite(radial_part).all():
        raise FloatingPointError('Von Zeipel radius is outside the finite radial potential coverage')
    full_ang_mom.setdefault('_exclusion_counts', {})['non_timelike'] = int(np.count_nonzero(~(np.isfinite(u_t_full) & np.isfinite(u_t_radial))))
    physical = (np.isfinite(radial_part) & np.isfinite(u_t_full) & np.isfinite(u_t_radial)
                & (u_t_full < 0) & (u_t_radial < 0))
    full_pot[5, active_indices[~physical]] = 0
    full_pot[6, active_indices[physical]] = (
        radial_part[physical] + np.log(u_t_full[physical] / u_t_radial[physical])
    )
    full_pot_lens = (len_r_array, radial_index)
    _clean_potential(full_pot, full_pot_lens, pot_cusp['W_c'])
    return full_pot, full_pot_lens


def compute_l0(interp_metric, l_kepler_mins, model_cfg, r_H):
    geometry = numerics.RadialMetric(interp_metric, r_H)
    interp_metric['_geometry'] = geometry
    x = numerics.potential_nodes(interp_metric)
    alpha = model_cfg['new_law_exponent']
    lms, rms, lmb = (l_kepler_mins[k] for k in ('l_ms', 'r_ms', 'l_mb'))
    switch = model_cfg['new_sub_or_super_l0_lmb']
    if alpha >= 2:
        raise ValueError('The angular-momentum exponent must be below two for W(infinity)=0')
    def profile(l0):
        law = (l0, alpha, rms, lms)
        r, w, diagnostics = numerics.potential_profile(geometry, law, x)
        critical = numerics.critical_points(r, w)
        numerics.selected_profile_precision(geometry, critical, diagnostics)
        return critical, diagnostics
    def bracket_from_centers(function, lower, upper, prec):
        """Recover a bracket from circular-orbit centres that lie on the resolved grid."""
        if not (0 <= alpha < 1):
            raise RuntimeError('No calibrated bracket on this angular-momentum branch')
        radial_limit = float(geometry.radius(x[-4]))
        if radial_limit <= rms:
            raise RuntimeError('Radial potential grid does not extend beyond the ISCO')
        # At a centre, ell_0 = ell_ms * (ell_K(r_c)/ell_ms)**(1-alpha).
        # As alpha approaches one, uniform steps in ell_0 can skip all valid centres.
        centers = np.geomspace(rms, radial_limit, 49)[1:]
        lk = geometry.kepler(centers)
        trials = lms*(lk[np.isfinite(lk) & (lk > 0)]/lms)**(1-alpha)
        trials = np.unique(np.r_[lower, trials[(trials>lower) & (trials<upper)], upper])
        previous = None
        for ell in trials:
            try:
                value = function(ell)
            except (RuntimeError, ValueError):
                previous = None
                continue
            if not np.isfinite(value):
                previous = None
                continue
            if abs(value) <= prec:
                return ell, ell
            if previous is not None and (value<0) != (previous[1]<0):
                return previous[0], ell
            previous = ell, value
        raise RuntimeError('No calibrated solution with a resolved centre on this radial grid')

    inner_tol = max(1e-13, abs(lms)*1e-12)
    if alpha == 0:
        effective_lmb = lmb
        effective, _ = profile(effective_lmb)
    else:
        cusp_value = lambda ell: profile(ell)[0]['W_cusp']
        try:
            effective_lmb = _bisect(cusp_value, lms+.05*(lmb-lms), lmb,
                                    prec=1e-12, tol=inner_tol, maxiter=256)
        except (RuntimeError, ValueError, FloatingPointError):
            if not (0 < alpha < 1):
                raise
            a, b = bracket_from_centers(cusp_value, lms, lmb, 1e-12)
            effective_lmb = _bisect(cusp_value, a, b, prec=1e-12, tol=inner_tol, maxiter=256)
        effective, _ = profile(effective_lmb)
    reference = effective['W_c']
    target = model_cfg['new_W_frac']*reference
    if switch == -1:
        lower, upper = lms+.05*(lmb-lms), effective_lmb
    elif switch == 1:
        lower, upper = effective_lmb, 4*effective_lmb
    else:
        width = .05*(effective_lmb-lms)
        lower, upper = effective_lmb-width, effective_lmb+width
    def residual(l0):
        p, _ = profile(l0)
        inner = p['W_int_max'] if switch == -1 else 0.
        return p['W_c']-inner-target
    # A high-l0 upper endpoint can leave the supported timelike
    # topology. Find a valid bracket by approaching it from the lower end.
    if switch == 1:
        candidates = np.linspace(lower, upper, 33)
        a, fa = lower, residual(lower)
        for b in candidates[1:]:
            try:
                fb = residual(b)
            except (RuntimeError, ValueError):
                continue
            if fa == 0 or fb == 0 or (fa < 0) != (fb < 0):
                lower, upper = a, b
                break
            a, fa = b, fb
        else:
            lower, upper = bracket_from_centers(residual, effective_lmb, upper,
                                                 max(1e-12, abs(reference)*1e-9))
    tolerance = max(1e-13, abs(lms)*1e-11)
    precision = max(1e-12, abs(reference)*1e-9)
    try:
        l0 = _bisect(residual, lower, upper, tol=tolerance, prec=precision, maxiter=256)
    except (RuntimeError, ValueError, FloatingPointError):
        if not (0 < alpha < 1) or switch == 1:
            raise
        lower, upper = bracket_from_centers(residual, lms, effective_lmb if switch == -1 else upper, precision)
        l0 = _bisect(residual, lower, upper, tol=tolerance, prec=precision, maxiter=256)
    achieved, diagnostic = profile(l0)
    actual_residual = residual(l0)
    interp_metric['_law_context'] = (l0, alpha, rms, lms)
    geometry.diagnostics['calibration'] = {
        'l_0': float(l0), 'effective_l_mb': float(effective_lmb),
        'W_reference': float(reference), 'W_target': float(target),
        'residual': float(actual_residual), 'residual_tolerance': float(precision),
        'angular_momentum_tolerance': float(tolerance),
        'inner_angular_momentum_tolerance': float(inner_tol),
        'inner_residual_tolerance': 1e-12,
        'potential': diagnostic,
    }
    return l0


def compute_radial_potential(l_radial_array, interp_metric, r_H):
    geometry = interp_metric.get('_geometry')
    if geometry is None:
        geometry = numerics.RadialMetric(interp_metric, r_H)
        interp_metric['_geometry'] = geometry
    law = interp_metric.get('_law_context')
    if law is None:
        if not np.allclose(l_radial_array, l_radial_array[0], rtol=0, atol=0):
            raise ValueError('A variable angular-momentum law needs its calibration context')
        law = (float(l_radial_array[0]), 0., np.inf, 1.)
    r, w, diagnostics = numerics.potential_profile(geometry, law, numerics.potential_nodes(interp_metric))
    geometry.diagnostics['potential'] = diagnostics
    return r, w


def find_center_cusp(radial_pot):
    return numerics.critical_points(*radial_pot)


def _find_r_int_max(radial_coord_array, radial_potential):
    p = numerics.critical_points(radial_coord_array, radial_potential)
    return p['r_int_max'], p['W_int_max'], p['r_cusp'], p['W_cusp']


def _keplerian_ang_mom(interp_metric, r_H):
    geometry = interp_metric.get('_geometry') or numerics.RadialMetric(interp_metric, r_H)
    return geometry.kepler(geometry.radius(interp_metric['x'][1:-1]))


def _mock_radial_ang_mom(l0, alpha, rms, lms, interp_metric, r_H):
    x_array = interp_metric['x'][1:-1]
    r_array = _compute_r(x_array, r_H)
    l_kepler_array = _keplerian_ang_mom(interp_metric, r_H)
    l_eq_array = _angular_momentum_law(l0, alpha, rms, r_array, l_kepler_array, lms)

    return (l_eq_array, r_array)


def full_angular_momentum(new_init_data, l_radial_array, interp_metric, pot_cusp, r_H):
    x_array = new_init_data['x']
    theta_array = new_init_data['theta']
    F1_array = new_init_data['F1']
    F2_array = new_init_data['F2']
    F0_array = new_init_data['F0']
    W_array = new_init_data['W']

    x_radial_array = interp_metric['x']
    F2_radial_array = interp_metric['F2']
    F0_radial_array = interp_metric['F0']
    W_radial_array = interp_metric['W']
    r_int_max = pot_cusp['r_int_max']
    r_center = pot_cusp['r_center']

    # Remove points corresponding to x = 0 and x = 1.
    for i, x in enumerate(x_array):
        if x == 1:
            x_segment_len = i+1
            break
    mask = np.ones(len(x_array), dtype=bool)
    mask[::x_segment_len] = False  # Zeros
    mask[x_segment_len-1::x_segment_len] = False  # Ones

    full_x_array = x_array[mask]
    full_theta_array = theta_array[mask]
    full_F1_array = F1_array[mask]
    full_F2_array = F2_array[mask]
    full_F0_array = F0_array[mask]
    full_W_array = W_array[mask]

    full_r_array = _compute_r(full_x_array, r_H)
    full_N_array = _compute_N(full_r_array, r_H)
    full_r_array_corrected = full_r_array * np.sin(full_theta_array)
    full_gtt_array = _compute_g_tt(
        full_r_array_corrected,
        full_F0_array,
        full_F2_array,
        full_W_array,
        full_N_array
    )
    full_gtphi_array = _compute_g_tphi(full_r_array_corrected, full_F2_array, full_W_array)
    full_gphiphi_array = _compute_g_phiphi(full_r_array_corrected, full_F2_array)
    full_grr_array = np.exp(2*full_F1_array) / full_N_array
    full_gthetatheta_array = np.exp(2*full_F1_array) * full_r_array**2

    # Remove first and last points corresponding to x = 0 and x = 1.
    x_radial_new = x_radial_array[1:-1]
    F2_radial_new = F2_radial_array[1:-1]
    F0_radial_new = F0_radial_array[1:-1]
    W_radial_new = W_radial_array[1:-1]

    full_r_radial_array = _compute_r(x_radial_new, r_H)
    full_N_radial = _compute_N(full_r_radial_array, r_H)
    full_gtt_radial_array = _compute_g_tt(
        full_r_radial_array,
        F0_radial_new,
        F2_radial_new,
        W_radial_new,
        full_N_radial
    )
    full_gtphi_radial_array = _compute_g_tphi(full_r_radial_array, F2_radial_new, W_radial_new)
    full_gphiphi_radial_array = _compute_g_phiphi(full_r_radial_array, F2_radial_new)

    gtt_radial_spline = sp.interpolate.UnivariateSpline(full_r_radial_array, full_gtt_radial_array, k=3, s=0)
    gtphi_radial_spline = sp.interpolate.UnivariateSpline(full_r_radial_array, full_gtphi_radial_array, k=3, s=0)
    gphiphi_radial_spline = sp.interpolate.UnivariateSpline(full_r_radial_array, full_gphiphi_radial_array, k=3, s=0)
    l_radial_spline = sp.interpolate.UnivariateSpline(full_r_radial_array, l_radial_array, k=3, s=0)

    geometry = interp_metric.get('_geometry') or numerics.RadialMetric(interp_metric, r_H)
    if '_law_context' in interp_metric:
        l_radial_spline = lambda r: geometry.ell(np.asarray(r), interp_metric['_law_context'])

    def f_bisect(r, gtt, gtphi, gphiphi):
        l_eq = l_radial_spline(r)
        gtt_eq, gtphi_eq, gphiphi_eq = geometry.components(r)
        # Von Zeipel's equation.
        terms = np.asarray([
            gtt*gtphi_eq*l_eq**2, -gtphi*gtt_eq*l_eq**2,
            gtt*gphiphi_eq*l_eq, -gphiphi*gtt_eq*l_eq,
            gtphi*gphiphi_eq, -gphiphi*gtphi_eq])
        scale = np.maximum(np.sum(np.abs(terms), axis=0), np.finfo(float).tiny)
        return np.sum(terms, axis=0)/scale

    r_max_aux = 1.5 * np.sqrt(2) * 30 * r_center  # DOC
    r_min_aux = r_int_max

    bisect_prec = 1e-12  # Dimensionless normalized equation residual
    max_iter = 10_000_000
    r_max = np.sqrt(2) * 30 * r_center  # DOC

    mask = (full_r_array > r_int_max) & (full_r_array < r_max)
    full_r_array = full_r_array[mask]
    full_theta_array = full_theta_array[mask]
    full_gtt_array = full_gtt_array[mask]
    full_gtphi_array = full_gtphi_array[mask]
    full_gphiphi_array = full_gphiphi_array[mask]
    full_grr_array = full_grr_array[mask]
    full_gthetatheta_array = full_gthetatheta_array[mask]

    if not all(np.isfinite(values).all() for values in (full_gtt_array, full_gtphi_array, full_gphiphi_array, full_grr_array, full_gthetatheta_array)):
        raise FloatingPointError('Non-finite interpolated metric before von Zeipel calculation')
    output_len = np.sum(mask)
    aux = np.empty(output_len)
    full_ang_mom = {
        key: np.empty_like(aux) for key in (
            'r', 'theta', 'grr', 'gtt', 'gtphi', 'gphiphi', 'gthetatheta',
            'gtt_radial', 'gtphi_radial', 'gphiphi_radial', 'r0', 'l0'
        )
    }
    # Same independent bisections and stopping criteria, in bounded vector batches.
    roots = np.full(output_len, -1., dtype=float)
    equator = full_theta_array == np.pi/2
    roots[equator] = full_r_array[equator]
    off_equator = np.flatnonzero(~equator)
    for first in range(0, len(off_equator), 8192):
        indices = off_equator[first:first+8192]
        roots[indices] = _bisect_array(f_bisect, r_min_aux, r_max_aux,
            (full_gtt_array[indices], full_gtphi_array[indices], full_gphiphi_array[indices]),
            prec=bisect_prec, tol=1e-10*np.maximum(1.,full_r_array[indices]), maxiter=256)
    physical = roots != -1
    residual = np.abs(f_bisect(roots[physical],full_gtt_array[physical],
                         full_gtphi_array[physical],full_gphiphi_array[physical]))
    maximum_residual = float(np.max(residual, initial=0.))
    if maximum_residual > 1e-8:
        raise RuntimeError('Von Zeipel root has an unresolved normalized residual')
    full_ang_mom.update(r=full_r_array, theta=full_theta_array, grr=full_grr_array,
        gtt=full_gtt_array, gtphi=full_gtphi_array, gphiphi=full_gphiphi_array,
        gthetatheta=full_gthetatheta_array, r0=roots)
    for key in ('l0','gtt_radial','gtphi_radial','gphiphi_radial'):
        full_ang_mom[key].fill(0.)
    full_ang_mom['l0'][physical] = l_radial_spline(roots[physical])
    for key, values in zip(('gtt_radial','gtphi_radial','gphiphi_radial'),
                           geometry.components(roots[physical])):
        full_ang_mom[key][physical] = values
    no_bracket_count = int(np.count_nonzero(~physical))

    full_ang_mom['_radial_geometry'] = geometry
    full_ang_mom['_radial_law'] = interp_metric.get('_law_context', (l_radial_array[0], 0., np.inf, 1.))
    full_ang_mom['_exclusion_counts'] = {'no_bracket': no_bracket_count, 'maximum_normalized_residual': maximum_residual}
    return full_ang_mom, r_max


# def obtain_l_eq():
#     x_array = np.loadtxt(PATHS['radial_interp_metric'], unpack=True)[0]
#     r_H, M_ADM, J_ADM = np.loadtxt(PATHS['metric_parameters'])[[0,4,5]]
#     l_b, r_mb = np.loadtxt(PATHS['lmb_rmb'])

#     with open(PATHS['disk_model']) as f:
#         numerical_input = json.load(f)
#     K = numerical_input["K"]
#     alpha = numerical_input["alpha"]
#     a_par = numerical_input["a_par"]
#     if a_par == -1:  # Use the Kerr radial shift a^2/r_+.
#         a_par = (J_ADM / M_ADM)**2  / (M_ADM + np.sqrt(M_ADM**2 - (J_ADM / M_ADM)**2))
#     if K == 0:
#         K = l_b / (r_mb + a_par)**alpha

#     r_array = _compute_r(x_array[1:-1], r_H)
#     l_eq_array = K * (r_array + a_par)**alpha

#     to_save = np.column_stack([r_array, l_eq_array])

#     np.savetxt(PATHS['l_eq'], to_save)


def obtain_l_eq_new(interp_metric, l_kepler_mins, model_cfg, l0, r_H):
    l_ms = l_kepler_mins['l_ms']
    r_ms = l_kepler_mins['r_ms']
    alpha = model_cfg["new_law_exponent"]

    l_eq_array, r_array = _mock_radial_ang_mom(l0, alpha, r_ms, l_ms, interp_metric, r_H)

    return (r_array, l_eq_array)


def obtain_l_kepler(interp_metric, r_H):
    geometry = numerics.RadialMetric(interp_metric, r_H)
    r = geometry.radius(interp_metric['x'][1:-1])
    gtt, gtp, gpp, _, _, _, alpha2, _ = geometry.evaluate(r)
    determinant = alpha2*gpp
    with np.errstate(invalid='ignore', divide='ignore'):
        root = np.sqrt(determinant)*np.sqrt(1+gtt)
        lmb_profile = (gpp-determinant)/(root-gtp)
    ut = _u_t_formula(gtt, gtp, gpp, lmb_profile)
    valid = np.isfinite(ut) & np.isfinite(lmb_profile) & (1+gtt >= 0)
    lmb_profile = np.where(valid, lmb_profile, np.nan)
    lk = geometry.kepler(r)
    def minimum(values, lower_radius, function):
        indices = np.flatnonzero(np.isfinite(values) & (r > lower_radius))
        if not indices.size:
            raise RuntimeError('No physical orbital branch in the supplied radial domain')
        i = indices[np.argmin(values[indices])]
        if i == 0 or i == len(r)-1 or not np.isfinite(values[i-1:i+2]).all():
            raise RuntimeError('Orbital minimum lies at a domain boundary or branch gap')
        result = sp.optimize.minimize_scalar(function, bounds=(r[i-1], r[i+1]),
                                             method='bounded', options={'xatol': 1e-13*max(1., r[i]), 'maxiter': 128})
        if not result.success or not np.isfinite(result.fun):
            raise RuntimeError('Orbital minimum refinement failed')
        return float(result.x), float(result.fun)
    def marginal_bound(radius):
        tt, tp, pp, _, _, _, a2, _ = geometry.evaluate(np.asarray(radius))
        with np.errstate(invalid='ignore', divide='ignore'):
            value = (pp-a2*pp)/(np.sqrt(a2*pp)*np.sqrt(1+tt)-tp)
        return float(value)
    rmb, lmb = minimum(lmb_profile, r_H, marginal_bound)
    rms, lms = minimum(lk, 1.001*rmb, lambda radius: float(geometry.kepler(np.asarray(radius))))
    return ((r, lk), {'l_mb': lmb, 'r_mb': rmb, 'l_ms': lms, 'r_ms': rms})


def _clean_potential(full_pot, full_pot_lens, W_center):
    full_length, radial_length = full_pot_lens
    theta_length = full_length // radial_length
    W_tolerance = 0.0  # The physical bound surface; density cuts are applied separately.

    # Clean by mutability
    for i in range(radial_length):
        partial_WArray = full_pot[6,i::radial_length]
        partial_lArray = full_pot[5,i::radial_length]

        for j_max in range(theta_length):
            if partial_WArray[j_max] < W_tolerance:
                break
        else:
            j_max = theta_length
        partial_WArray[:j_max] = 10
        partial_lArray[:j_max] = 0


#-----------------------------------------------------------------------
#
# Formulas and utility functions
#
#-----------------------------------------------------------------------

def _compute_r(x_array, r_H):
    return np.hypot(np.asarray(x_array)/(1-np.asarray(x_array)), r_H)


def _omega_function(gtt, gtphi, gphiphi):
    value = gtphi**2 - gtt*gphiphi
    return value


def _A_function(gtt, gtphi, drgtt, drgtphi, drgphiphi):
    value = - (gtphi**2*drgtt - 2*gtt*gtphi*drgtphi + gtt**2*drgphiphi)
    return value


def _B_function(gtt, gtphi, gphiphi, drgtt, drgtphi, drgphiphi):
    value = -gtphi*gphiphi*drgtt + (gtphi**2 + gtt*gphiphi)*drgtphi - gtt*gtphi*drgphiphi
    return value


def _C_function(gtphi, gphiphi, drgtt, drgtphi, drgphiphi):
    value = - (gphiphi**2*drgtt - 2*gtphi*gphiphi*drgtphi + gtphi**2*drgphiphi)
    return value


def _w_func(gtt, gtphi, gphiphi, l, drgtt, drgtphi, drgphiphi):
    value = (
        (1 / (2*_omega_function(gtt, gtphi, gphiphi)))
        * ((_A_function(gtt, gtphi, drgtt, drgtphi, drgphiphi)*l**2
           + 2*_B_function(gtt, gtphi, gphiphi, drgtt, drgtphi, drgphiphi)*l
           + _C_function(gtphi, gphiphi, drgtt, drgtphi, drgphiphi))
          / (gtt*l**2 + 2*gtphi*l + gphiphi))
    )
    return value


def _u_t_formula(gtt, gtphi, gphiphi, l):
    gtt, gtphi, gphiphi, l = map(np.asarray, (gtt, gtphi, gphiphi, l))
    with np.errstate(over='ignore', invalid='ignore'):
        capital_l = gtphi**2 - gtt*gphiphi
        denominator = gtt*l**2 + 2*gtphi*l + gphiphi
        future = gphiphi + l*gtphi
    physical = ((capital_l > 0) & (denominator > 0) & (future > 0)
                & np.isfinite(capital_l) & np.isfinite(denominator) & np.isfinite(future))
    # NaN marks a nonphysical branch; compute_full_potential excludes it explicitly.
    value = np.full(np.shape(capital_l), np.nan, dtype=float)
    np.divide(capital_l, denominator, out=value, where=physical)
    np.sqrt(value, out=value)
    return -value


def _compute_N(r_array, r_H):
    value = 1 - r_H / r_array
    return value


def _compute_g_tt(r_array, F0_array, F2_array, W_array, N_array):
    value = -np.exp(2*F0_array) * N_array + np.exp(2*F2_array) * r_array**2 * W_array**2
    return value


def _compute_g_tphi(r_array, F2_array, W_array):
    value = -r_array**2 * np.exp(2*F2_array) * W_array
    return value


def _compute_g_phiphi(r_array, F2_array):
    value = r_array**2 * np.exp(2*F2_array)
    return value


def _compute_omega_func(r_array, F2_array, F0_array, N_array):
    value = np.sqrt(np.exp(2*(F0_array + F2_array)) * N_array * r_array**2)
    return value


def _compute_l_kepler(g_tt, g_tphi, g_phiphi, drg_tt, drg_tphi, drg_phiphi):
    g_tt, g_tphi, g_phiphi, drg_tt, drg_tphi, drg_phiphi = np.broadcast_arrays(
        g_tt, g_tphi, g_phiphi, drg_tt, drg_tphi, drg_phiphi
    )
    with np.errstate(over='ignore', invalid='ignore'):
        discriminant = drg_tphi**2 - drg_tt * drg_phiphi
        root = np.full(discriminant.shape, np.nan, dtype=float)
        real_root = np.isfinite(discriminant) & (discriminant >= 0)
        np.sqrt(discriminant, out=root, where=real_root)
        branch = -drg_tphi + root
        numerator = -(branch * g_phiphi + drg_phiphi * g_tphi)
        denominator = branch * g_tphi + drg_phiphi * g_tt
    valid = (real_root & np.isfinite(numerator) & np.isfinite(denominator)
             & (denominator != 0))
    value = np.full(discriminant.shape, np.nan, dtype=float)
    with np.errstate(over='ignore'):
        np.divide(numerator, denominator, out=value, where=valid)
    value[~np.isfinite(value)] = np.nan
    return value


@np.vectorize
def _angular_momentum_law(l0, alpha, rms, r, l_kepler, lms):
    if r > rms:
        l = l0 * (l_kepler / lms)**alpha
    else:
        l = l0
    return l


def _bisect(f, a, b, args=(), prec=1e-8, tol=None, maxiter=100):
    """Find root of a function within [a, b] using a custom bisection."""
    if tol is None:
        tol = prec

    fa = f(a, *args)
    fb = f(b, *args)
    if not (isfinite(fa) and isfinite(fb)):
        raise FloatingPointError("Non-finite endpoint value in bisection")

    if fa == 0 or fb == 0 or (fa < 0) == (fb < 0):
        if np.fabs(fa) <= prec:
            value = a
        elif np.fabs(fb) <= prec:
            value = b
        else:
            raise _NoBracketError("there is no 0 between the given interval")
    else:
        for i in range(maxiter):
            c = a + (b-a) / 2
            fc = f(c, *args)
            if not isfinite(fc):
                raise FloatingPointError("Non-finite midpoint value in bisection")
            if np.fabs(fc) <= prec or np.fabs(b-a) <= tol:
                value = c
                break
            if c == a or c == b:
                raise RuntimeError("bisection stagnated before convergence")
            if (fa < 0) != (fc < 0):
                b = c
            else:
                a = c
        else:  # Reached max_iter
            raise RuntimeError("bisection did not converge")

    return value


def _bisect_array(f, left, right, args, prec, tol, maxiter=256):
    """Independent scalar bisections in a vector batch; -1 means no bracket."""
    a, b = np.full_like(args[0],left), np.full_like(args[0],right)
    fa, fb = f(a,*args), f(b,*args)
    if not (np.isfinite(fa).all() and np.isfinite(fb).all()):
        raise FloatingPointError('Non-finite endpoint value in bisection')
    exceptional = (fa==0) | (fb==0) | ((fa<0)==(fb<0))
    use_a = exceptional & (np.abs(fa)<=prec)
    use_b = exceptional & ~use_a & (np.abs(fb)<=prec)
    roots = np.full_like(a,-1.)
    roots[use_a],roots[use_b] = a[use_a],b[use_b]
    pending = ~exceptional
    for _ in range(maxiter):
        indices = np.flatnonzero(pending)
        if not len(indices):return roots
        c = a[indices]+(b[indices]-a[indices])/2
        fc = f(c,*(arg[indices] for arg in args))
        if not np.isfinite(fc).all():
            raise FloatingPointError('Non-finite midpoint value in bisection')
        done = (np.abs(fc)<=prec) | (np.abs(b[indices]-a[indices])<=tol[indices])
        roots[indices[done]] = c[done]
        pending[indices[done]] = False
        if np.any(~done & ((c==a[indices]) | (c==b[indices]))):
            raise RuntimeError('bisection stagnated before convergence')
        upper = ~done & ((fa[indices]<0)!=(fc<0))
        lower = ~done & ~upper
        b[indices[upper]] = c[upper]
        a[indices[lower]],fa[indices[lower]] = c[lower],fc[lower]
    if np.any(pending):raise RuntimeError('bisection did not converge')
    return roots
