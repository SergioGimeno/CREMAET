"""Numerical controls and radial geometry shared by the equilibrium stages.

The production mesh is unchanged.  Derivatives are taken from the same
interpolant as the fields; the exterior potential is normalized at infinity.
"""
import json
import warnings

import numpy as np
from scipy.integrate import cumulative_trapezoid, quad
from scipy.interpolate import CubicSpline


def cumulative_simpson(y, x, initial=0.):
    """Integrate local interpolating quadratics, including partial panels.

    This explicit form also supports the SciPy versions used with Python 3.9.
    The coordinate array must be strictly increasing.
    """
    y, x = np.asarray(y), np.asarray(x)
    if len(x) < 3 or np.any(np.diff(x) <= 0):
        raise ValueError('Simpson accumulation requires three ordered nodes')
    h1, h2 = np.diff(x)[:-1], np.diff(x)[1:]
    first = h1/6*((3-h1/(h1+h2))*y[:-2]+(3+h1/h2)*y[1:-1]
                  -h1*h1/(h2*(h1+h2))*y[2:])
    second = h2/6*(-h2*h2/(h1*(h1+h2))*y[:-2]+(3+h2/h1)*y[1:-1]
                   +(3-h2/(h1+h2))*y[2:])
    intervals = np.empty(len(x)-1)
    intervals[:-1:2] = first[::2]
    intervals[1::2] = second[::2]
    if len(intervals) % 2:
        intervals[-1] = second[-1]
    return np.r_[initial, initial+np.cumsum(intervals)]


DEFAULTS = {
    'mass_density_cutoff': 1e-7,
    'density_rtol': 1e-10,
    'density_atol': 1e-17,
    'pressure_rtol': 1e-12,
    'rho_export_cutoff': 1e-17,
    'quality_tolerance': 1e-8,
}


def controls(model):
    supplied = model.get('numerics', {})
    if not isinstance(supplied, dict):
        raise ValueError('numerics must be an object')
    unknown = set(supplied) - set(DEFAULTS)
    if unknown:
        raise ValueError('Unknown numerical control: ' + ', '.join(sorted(unknown)))
    values = {**DEFAULTS, **supplied}
    for key, value in values.items():
        if isinstance(value, bool) or not isinstance(value, (int, float)) or not np.isfinite(value) or value <= 0:
            raise ValueError('Numerical control must be finite and positive: ' + key)
    if values['mass_density_cutoff'] >= 1:
        raise ValueError('mass_density_cutoff must be below one')
    # At the retained surface the bracket error must resolve the requested cut.
    if values['density_atol'] > values['mass_density_cutoff'] * 1e-6:
        raise ValueError('density_atol is too large for the retained density cutoff')
    return values


def write_controls(path, values):
    keys = ('mass_density_cutoff', 'density_rtol', 'density_atol',
            'pressure_rtol', 'rho_export_cutoff')
    path.write_text('&numerical_controls\n' + ''.join(
        ' {} = {:.17e}\n'.format(key, values[key]) for key in keys) + '/\n')


class RadialMetric:
    """Equatorial metric, with analytic derivatives of its cubic x splines."""
    def __init__(self, metric, r_h):
        self.r_h = float(r_h)
        self.x = np.asarray(metric['x'])
        source = metric.get('_source', metric)
        self.splines = {name: CubicSpline(source['x'], source[name], extrapolate=False)
                        for name in ('F0', 'F2', 'W')}
        self.parameters = metric.get('_metric_parameters', {})
        self.diagnostics = metric.setdefault('_numerical_diagnostics', {})
        if not np.isfinite(self.r_h) or self.r_h <= 0:
            raise ValueError('The radial metric requires a positive horizon radius')
        if any(abs(float(s(1.))) > 1e-10 for s in self.splines.values()):
            raise ValueError('Metric potentials must approach zero at x=1')
        self.mass = float(self.parameters.get('M_ADM', self.r_h/2 + self.splines['F0'](1., 1)))
        self.angular_momentum = float(self.parameters.get('J_ADM', -self.splines['W'](1., 3)/12))
        if not np.isfinite(self.mass) or self.mass <= 0 or not np.isfinite(self.angular_momentum):
            raise ValueError('A positive finite asymptotic mass is required')
        self._prepare_exterior(source)

    def radius(self, x):
        return np.hypot(np.asarray(x)/(1-np.asarray(x)), self.r_h)

    def _prepare_exterior(self, source):
        x = np.asarray(source['x'])[-9:-1]
        r = self.radius(x)
        self.exterior_scale = float(r[-1])
        z = self.exterior_scale/r
        self.exterior = {}
        for name, degrees in [('F0', (2, 3, 4)), ('F2', (1, 2, 3, 4)), ('W', (4, 5, 6))]:
            values = np.asarray(source[name])[-9:-1]
            c = np.zeros(7)
            if name == 'F0':
                c[1] = (self.r_h/2-self.mass)/self.exterior_scale
            elif name == 'W':
                c[3] = 2*self.angular_momentum/self.exterior_scale**3
            fixed = np.polynomial.polynomial.polyval(z, c)
            matrix = np.column_stack([z**degree for degree in degrees])
            c[list(degrees)] = np.linalg.lstsq(matrix, values-fixed, rcond=None)[0]
            self.exterior[name] = c
        fitted = {name: np.polynomial.polynomial.polyval(z, c)
                  for name, c in self.exterior.items()}
        self.diagnostics['asymptotic_fit'] = {
            'radius_min': float(r[0]), 'radius_max': float(r[-1]),
            'mass_used': self.mass, 'angular_momentum_used': self.angular_momentum,
            'field_max_residual': {name: float(np.max(np.abs(fitted[name]-np.asarray(source[name])[-9:-1])))
                                   for name in fitted},
            'description': 'constrained inverse-radius fit; residuals are diagnostics, not rigorous error bounds',
        }

    def fields(self, r, exterior=False):
        r = np.asarray(r, dtype=float)
        if np.any(~np.isfinite(r)) or np.any(r <= self.r_h):
            raise ValueError('Metric evaluation requires finite r above the horizon')
        if exterior:
            z = self.exterior_scale/r
            fields = [np.polynomial.polynomial.polyval(z, self.exterior[n]) for n in ('F0', 'F2', 'W')]
            derivatives = [-z/r*np.polynomial.polynomial.polyval(
                z, np.polynomial.polynomial.polyder(self.exterior[n])) for n in ('F0', 'F2', 'W')]
        else:
            u = np.sqrt((r-self.r_h)*(r+self.r_h))
            x = u/(1+u)
            dxdr = r/(u*(1+u)**2)
            fields = [self.splines[n](x) for n in ('F0', 'F2', 'W')]
            derivatives = [self.splines[n](x, 1)*dxdr for n in ('F0', 'F2', 'W')]
        return (*fields, *derivatives)

    def evaluate(self, r, exterior=False):
        r = np.asarray(r, dtype=float)
        f0, f2, omega, df0, df2, domega = self.fields(r, exterior)
        n = (r-self.r_h)/r
        alpha2 = np.exp(2*f0)*n
        gphi = np.exp(2*f2)*r*r
        da2 = alpha2*(2*df0 + self.r_h/(r*r*n))
        dgphi = gphi*(2/r+2*df2)
        gtt = -alpha2+gphi*omega*omega
        gtphi = -gphi*omega
        dgtt = -da2+dgphi*omega*omega+2*gphi*omega*domega
        dgtphi = -dgphi*omega-gphi*domega
        return gtt, gtphi, gphi, dgtt, dgtphi, dgphi, alpha2, omega

    def components(self, r):
        """Metric values only, without computing unused radial derivatives."""
        r = np.asarray(r, dtype=float)
        if np.any(~np.isfinite(r)) or np.any(r <= self.r_h):
            raise ValueError('Metric evaluation requires finite r above the horizon')
        u = np.sqrt((r-self.r_h)*(r+self.r_h))
        x = u/(1+u)
        f0, f2, omega = [self.splines[name](x) for name in ('F0','F2','W')]
        n = (r-self.r_h)/r
        alpha2 = np.exp(2*f0)*n
        gphi = np.exp(2*f2)*r*r
        return -alpha2+gphi*omega*omega, -gphi*omega, gphi

    def kepler(self, r, exterior=False):
        gtt, gtp, gpp, dtt, dtp, dpp, _, _ = self.evaluate(r, exterior)
        disc = dtp*dtp-dtt*dpp
        with np.errstate(invalid='ignore', divide='ignore'):
            om = (-dtp+np.sqrt(disc))/dpp
            norm = -(gtt+2*om*gtp+om*om*gpp)
            ell = -(gtp+om*gpp)/(gtt+om*gtp)
        valid = (disc >= 0) & (norm > 0) & (gtt+om*gtp < 0) & np.isfinite(ell)
        return np.where(valid, ell, np.nan)

    def ell(self, r, law, exterior=False):
        r = np.asarray(r)
        l0, alpha, rms, lms = law
        value = np.full(r.shape, l0, dtype=float)
        if alpha == 0:
            return value
        outside = r > rms
        lk = self.kepler(r[outside], exterior)
        if np.any(~np.isfinite(lk)) or np.any(lk/lms <= 0):
            raise ValueError('Angular-momentum law leaves its continuous timelike Keplerian branch')
        value[outside] *= (lk/lms)**alpha
        return value

    def partial_w(self, r, law, exterior=False):
        f0, f2, omega, df0, df2, domega = self.fields(r, exterior)
        r = np.asarray(r)
        ell = self.ell(r, law, exterior)
        n = (r-self.r_h)/r
        a2 = np.exp(2*f0)*n
        gpp = np.exp(2*f2)*r*r
        p = 1-ell*omega
        q = ell*ell*a2/gpp
        denominator = p*p-q
        loga = 2*df0+self.r_h/(r*r*n)
        logg = 2/r+2*df2
        derivative = -2*ell*p*domega-q*(loga-logg)
        with np.errstate(divide='ignore', invalid='ignore'):
            result = .5*(loga-derivative/denominator)
        return np.where((denominator > 0) & (p > 0), result, np.nan)

    def log_ut(self, r, law):
        r = np.asarray(r)
        f0, f2, omega, _, _, _ = self.fields(r)
        ell = self.ell(r, law)
        alpha2 = np.exp(2*f0)*(r-self.r_h)/r
        denominator = (1-ell*omega)**2-ell*ell*alpha2/(np.exp(2*f2)*r*r)
        with np.errstate(invalid='ignore', divide='ignore'):
            value = .5*(np.log(alpha2)-np.log(denominator))
        return np.where((denominator > 0) & (1-ell*omega > 0), value, np.nan)


def potential_nodes(metric):
    if metric.get('_input_grid', False):
        # The original nodes may be nonuniform. Subdivide each finite input
        # interval for the auxiliary quadrature without resampling the metric.
        edges = np.asarray(metric['x'])[:-1]
        fractions = np.arange(1, 51)/50
        return (edges[:-1, None]+np.diff(edges)[:, None]*fractions).ravel()
    x = np.asarray(metric['x'])[1:-1]
    step = (x[1]-x[0])/50
    return step*np.arange(1, 50*len(x)+1)


def potential_profile(geometry, law, x):
    if law[1] >= 2:
        raise ValueError('Normalization at infinity requires angular-momentum exponent below two')
    r = geometry.radius(x)
    if law[1] == 0:
        geometry._quadrature_check = None
        w = geometry.log_ut(r, law)
        excluded = np.flatnonzero(~np.isfinite(w))
        start = int(excluded[-1]+1) if excluded.size else 0
        w[:start] = np.nan
        return r, w, {'reference': 'infinity', 'method': 'exact constant-ell first integral',
                      'excluded_inner_samples': start, 'quadrature_difference': 0.}
    u = x/(1-x)
    drdx = u/(r*(1-x)**2)
    f = geometry.partial_w(r, law)*drdx
    finite = np.isfinite(f)
    first = np.flatnonzero(~finite)
    start = int(first[-1]+1) if first.size else 0
    if len(x)-start < 4:
        raise RuntimeError('No continuous physical exterior branch for the radial potential')
    rmax = float(r[-1])
    # The infinite tail is evaluated in inverse radius with a constrained,
    # asymptotically flat metric. No production-grid points are added.
    def tail_integrand(v):
        if v == 0:
            return 0.
        radius = rmax/v
        return float(geometry.partial_w(np.array([radius]), law, True)[0])*rmax/(v*v)
    tail, tail_error = quad(tail_integrand, 0., 1., epsabs=2e-13, epsrel=2e-10, limit=100)
    if not np.isfinite(tail) or not np.isfinite(tail_error):
        raise FloatingPointError('Non-finite asymptotic potential tail')
    revx = -x[start:][::-1]
    revf = -f[start:][::-1]
    simpson = cumulative_simpson(revf, x=revx, initial=0.)[::-1]-tail
    trap = cumulative_trapezoid(revf, x=revx, initial=0.)[::-1]-tail
    w = np.full_like(r, np.nan)
    w[start:] = simpson
    geometry._quadrature_check = (r[start:], np.abs(simpson-trap))
    diagnostics = {'reference': 'infinity', 'method': 'compact-coordinate cumulative Simpson',
                   'tail': float(tail), 'tail_quadrature_error': float(tail_error),
                   'outer_radius': rmax, 'excluded_inner_samples': start,
                   'quadrature_difference': float(np.max(np.abs(simpson-trap)))}
    return r, w, diagnostics


def selected_profile_precision(geometry, critical, diagnostics):
    comparison = getattr(geometry, '_quadrature_check', None)
    diagnostics['quadrature_difference_on_fluid_branch'] = 0.
    if comparison is not None:
        radii, difference = comparison
        selected = radii >= critical['r_int_max']
        if np.any(selected):
            diagnostics['quadrature_difference_on_fluid_branch'] = float(np.max(difference[selected]))
    diagnostics['quadrature_comparison_scope'] = 'Simpson versus trapezoid; diagnostic, not a rigorous error bound'


def local_extremum(r, y, index, minimum):
    first = max(0, index-2)
    last = min(len(r), index+3)
    x = r[first:last]
    z = y[first:last]
    if len(x) < 4 or np.any(~np.isfinite(z)):
        return float(r[index]), float(y[index])
    p = np.polynomial.Polynomial.fit(x, z, min(4, len(x)-1))
    candidates = [float(t.real) for t in p.deriv().roots()
                  if abs(t.imag) < 1e-10 and r[index-1] <= t.real <= r[index+1]
                  and ((p.deriv(2)(t.real) > 0) == minimum)]
    if not candidates:
        return float(r[index]), float(y[index])
    radius = min(candidates, key=lambda t: abs(t-r[index]))
    return radius, float(p(radius))


def critical_points(r, w):
    r, w = np.asarray(r), np.asarray(w)
    finite = np.flatnonzero(np.isfinite(w))
    if finite.size < 5 or np.any(np.diff(finite) != 1):
        raise RuntimeError('Potential does not contain one continuous finite exterior branch')
    lo, hi = finite[0], finite[-1]
    minima = [i for i in range(lo+1, hi) if w[i] <= w[i-1] and w[i] < w[i+1] and w[i] < 0]
    if not minima:
        raise RuntimeError('Center of the supported potential branch not found')
    center_index = minima[-1]
    maxima = [i for i in range(lo+1, center_index) if w[i] >= w[i-1] and w[i] > w[i+1]]
    if not maxima:
        # The existing super-Keplerian family can have an inner W=0 surface
        # outside a light surface, without a physical cusp. Do not invent a
        # cusp from the pole of the non-timelike potential continuation.
        rc, wc = local_extremum(r, w, center_index, True)
        inner = CubicSpline(r[lo:center_index+1], w[lo:center_index+1], extrapolate=False)
        roots = inner.roots(extrapolate=False)
        roots = roots[(roots > r[lo]) & (roots < rc)]
        if w[lo] <= 0 or not roots.size:
            raise RuntimeError('No physical cusp or bound inner surface on the selected branch')
        return {'r_int_max': float(roots[-1]), 'r_center': rc, 'W_int_max': 0.,
                'W_c': wc, 'r_cusp': float('nan'), 'W_cusp': float('nan')}
    cusp_index = maxima[-1]
    if any(cusp_index < i < center_index for i in minima):
        raise RuntimeError('Ambiguous multiple potential centers in the selected branch')
    rc, wc = local_extremum(r, w, center_index, True)
    rx, wx = local_extremum(r, w, cusp_index, False)
    if wx <= 0:
        ri, wi = rx, wx
    else:
        segment = (r > rx) & (r <= r[center_index])
        spline = CubicSpline(np.r_[rx, r[segment]], np.r_[wx, w[segment]], extrapolate=False)
        roots = spline.roots(extrapolate=False)
        roots = roots[(roots >= rx) & (roots < rc)]
        if not roots.size:
            raise RuntimeError('No bound inner surface between cusp and center')
        ri, wi = float(roots[-1]), 0.
    return {'r_int_max': ri, 'r_center': rc, 'W_int_max': wi, 'W_c': wc,
            'r_cusp': rx, 'W_cusp': wx}


def potential_spline(r, w):
    finite = np.isfinite(w)
    if np.count_nonzero(finite) < 4:
        raise ValueError('Not enough physical radial potential points')
    return CubicSpline(np.asarray(r)[finite], np.asarray(w)[finite], extrapolate=False)


def radial_potential_values(geometry, law, r, w, targets):
    """Evaluate the finite profile and its explicitly normalized exterior tail."""
    targets = np.asarray(targets)
    spline = potential_spline(r, w)
    values = spline(targets)
    outside = targets > r[-1]
    if not np.any(outside):
        return values
    if law[1] == 0:
        values[outside] = geometry.log_ut(targets[outside], law)
        return values
    from scipy.special import roots_jacobi
    radii, inverse = np.unique(targets[outside], return_inverse=True)
    estimates = []
    weight_exponent = min(0., 1-law[1])
    for order in (16, 32):
        nodes, weights = roots_jacobi(order, 0., weight_exponent)
        v = (nodes+1)/2
        weights = weights/2**(1+weight_exponent)
        rr = radii[:, None]/v
        f = geometry.partial_w(rr.ravel(), law, True).reshape(rr.shape)
        integral = np.sum(f*radii[:, None]/v**(2+weight_exponent)*weights, axis=1)
        estimates.append(-integral)
    difference = np.abs(estimates[1]-estimates[0])
    geometry.diagnostics['exterior_potential_max_rule_difference'] = float(np.max(difference))
    # Near the integrability limit use the same adaptive reference as the
    # calibration, rather than trusting a poorly resolved quadrature rule.
    bad = difference > np.maximum(1e-12, 1e-8*np.abs(estimates[1]))
    for index in np.flatnonzero(bad):
        radius = radii[index]
        def integrand(v):
            return float(geometry.partial_w(np.array([radius/v]), law, True)[0])*radius/(v*v)
        estimates[1][index] = -quad(integrand, 0., 1., epsabs=2e-13, epsrel=2e-10, limit=100)[0]
    values[outside] = estimates[1][inverse]
    return values
