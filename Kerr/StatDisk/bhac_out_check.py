#!/usr/bin/env python3
"""Check a CREMAET t=0 BHAC_out table, independently of any BHAC evolution."""
import argparse
from contextlib import contextmanager
import json
from pathlib import Path
import tarfile

import numpy as np

COLUMNS = 'r theta rho u1 u2 u3 p b1 b2 b3 s tr1 lfac xi'
SCHEMA = 1
CONSISTENCY_TOL = 2e-6  # Default for an archived table tested with exact Kerr.
BALANCE_TOL = 5e-3  # Residual in units of the local scale M_ADM/r^2.
BULK_FRACTION = 1e-3


def load_metric(path, **kwargs):
    # Keep NumPy's fast file reader for ordinary production tables.
    try:
        return np.loadtxt(path, **kwargs)
    except ValueError:
        with Path(path).open('rb') as stream:
            return np.loadtxt((line.replace(b'D', b'E').replace(b'd', b'e')
                               for line in stream), **kwargs)


@contextmanager
def table_stream(path):
    path = Path(path)
    if path.name.endswith(('.tgz', '.tar.gz', '.tar')):
        with tarfile.open(path) as archive:
            matches = [m for m in archive if m.isfile() and Path(m.name).name == 'BHAC_out.dat']
            if len(matches) != 1:
                raise ValueError('Expected exactly one BHAC_out.dat in the archive')
            with archive.extractfile(matches[0]) as stream:
                yield stream
    else:
        with path.open('rb') as stream:
            yield stream


def read_table(path):
    """Read the final export, including the header and float64 grid layout."""
    with table_stream(path) as stream:
        if stream.readline().split() != COLUMNS.encode().split():
            raise ValueError('Unexpected BHAC_out.dat columns')
        total, nr, nt = map(int, stream.readline().split())
        if nr < 3 or nt < 3 or nt % 2 != 1 or total != nr*nt:
            raise ValueError('Invalid Ntotal, Nr, Ntheta for a full StatDisk grid')
        if float(stream.readline()) != 0:
            raise ValueError('Expected an initial table with time zero')
        table = np.empty((total,14))
        for start in range(0,total,32768):
            stop = min(start+32768,total)
            block = np.loadtxt(stream,max_rows=stop-start,ndmin=2)
            if block.shape != (stop-start,14):
                raise ValueError(f'Invalid or truncated data starting at row {start+1} (expected {total} rows)')
            table[start:stop] = block
        if any(line.strip() for line in stream):
            raise ValueError(f'Extra content after the declared {total} data rows')
    return table.reshape(nt, nr, 14)


def read_constants(path):
    constants = np.loadtxt(path, ndmin=1)
    if (constants.shape != (6,) or not np.all(np.isfinite(constants)) or
            constants[0] <= 0 or constants[1] < 0 or min(constants[2:4]) <= 1 or
            constants[4] <= 0 or not constants[5] > 0):
        raise ValueError('Expected K, Km, Gamma, q, rho_c, beta_m,c in thermodynamic_constants.dat')
    return constants


class KerrMetric:
    """Analytic BL metric; spin is a/M and r is the physical BL radius."""
    def __init__(self, mass, spin):
        if not np.all(np.isfinite([mass, spin])) or mass <= 0 or abs(spin) >= 1:
            raise ValueError('Require finite M>0 and -1<a/M<1')
        self.mass, self.spin, self.a = mass, spin, mass*spin
        gap = mass*np.sqrt((1-spin)*(1+spin))
        self.rp, self.rm = mass+gap, mass-gap

    def values(self, r, theta):
        a2 = self.a**2
        s2 = np.sin(theta)**2
        sigma = r*r+a2*np.cos(theta)**2
        delta = (r-self.rp)*(r-self.rm)
        A = (r*r+a2)**2-a2*delta*s2
        return (np.sqrt(sigma*delta/A), 2*self.mass*self.a*r/A,
                np.array([sigma/delta, sigma, A*s2/sigma]))

    def geometry(self, r, theta):
        if np.any(r <= self.rp):
            raise ValueError('Material appears at or inside the Kerr horizon')
        lapse, omega, g = self.values(r, theta)
        eps = 1e-22
        radial = self.values(r+eps*1j, theta)
        polar = self.values(r, theta+eps*1j)
        da = np.array([radial[0].imag, polar[0].imag])/eps
        dw = np.array([radial[1].imag, polar[1].imag])/eps
        dg = np.stack([radial[2].imag, polar[2].imag], axis=1)/eps
        return lapse, omega, g, da, dw, dg


class SplineMetric:
    """The native StatDisk numerical metric in its table coordinates."""
    def __init__(self, metric_path, parameters_path, kerr_bl=False):
        from scipy.interpolate import RectBivariateSpline

        params = load_metric(parameters_path, ndmin=1)
        if params.shape != (9,) or not np.isfinite(params).all() or params[0] < 0 or params[4] <= 0:
            raise ValueError('Invalid StatDisk metric_parameters.dat')
        self.rh, self.mass, self.shift = params[0], params[4], 0.
        if kerr_bl:
            m, a = self.mass, params[5]/self.mass
            kerr = KerrMetric(m, a/m)
            if not np.isclose(self.rh, kerr.rp-kerr.rm, rtol=1e-9, atol=1e-12*m):
                raise ValueError('Inconsistent Kerr metric parameters')
            self.shift = a*a/kerr.rp
        rows = load_metric(metric_path, ndmin=2)
        if rows.shape[1] != 7 or not np.all(np.isfinite(rows)):
            raise ValueError('Expected x theta F1 F2 F0 phi W as numerical metric columns')
        nb = np.flatnonzero(rows[:, 1] != rows[0, 1])
        if not len(nb) or len(rows) % nb[0]:
            raise ValueError('Invalid numerical metric grid')
        grid = rows.reshape(-1, nb[0], 7)
        x, t = grid[0, :, 0], grid[:, 0, 1]
        if not (np.all(grid[..., 0] == x) and np.all(grid[..., 1] == t[:, None]) and
                np.all(np.diff(x) > 0) and np.all(np.diff(t) > 0) and
                np.allclose([x[0], x[-1], t[0], t[-1]], [0, 1, 0, np.pi/2], rtol=0, atol=1e-10)):
            raise ValueError('Invalid axes in the numerical metric grid')
        t = t.copy(); t[-1] = np.pi/2
        self.splines = [RectBivariateSpline(x,t,grid[..., k].T) for k in (4,2,3,6)]

    def geometry(self, r, theta):
        r = r-self.shift
        if np.any(r <= self.rh):
            raise ValueError('Material appears at or inside the numerical horizon')
        north = theta <= np.pi/2
        t = np.where(north, theta, np.pi-theta)
        y = np.sqrt((r-self.rh)*(r+self.rh))
        x = y/(1+y)
        N = (r-self.rh)/r
        F = np.array([s.ev(x,t) for s in self.splines])
        Fr = np.array([s.ev(x,t,dx=1) for s in self.splines])*r/(y*(1+y)**2)
        Ft = np.array([s.ev(x,t,dy=1) for s in self.splines])*np.where(north,1.,-1.)
        lapse = np.exp(F[0])*np.sqrt(N)
        g = np.array([np.exp(2*F[1])/N, np.exp(2*F[1])*r*r,
                      np.exp(2*F[2])*(r*np.sin(theta))**2])
        dn = self.rh/(r*r*N)
        da = lapse*np.array([Fr[0]+.5*dn, Ft[0]])
        dg = g[:, None]*np.array([[2*Fr[1]-dn, 2*Ft[1]], [2*Fr[1]+2/r, 2*Ft[1]],
                                  [2*Fr[2]+2/r, 2*Ft[2]+2/np.tan(theta)]])
        return lapse, F[3], g, da, np.array([Fr[3],Ft[3]]), dg


def _check_grid(table):
    nt, nr, _ = table.shape
    radius, theta = table[0, :, 0], table[:, 0, 1]
    if not np.isfinite(table).all():
        raise ValueError('Non-finite value in BHAC_out.dat')
    if (np.any(radius <= 0) or np.any(np.diff(radius) <= 0) or np.any(np.diff(theta) <= 0) or
            not np.array_equal(table[..., 0], np.broadcast_to(radius, (nt,nr))) or
            not np.array_equal(table[..., 1], np.broadcast_to(theta[:, None], (nt,nr))) or
            not np.allclose(theta+theta[::-1], np.pi, rtol=0, atol=2e-12) or
            not np.allclose(theta[[0,-1]], [0,np.pi], rtol=0, atol=2e-12)):
        raise ValueError('Invalid tensor grid, row order, or polar reflection')
    rho, p = table[..., 2], table[..., 6]
    matter = rho > 0
    if np.any(rho < 0) or np.any(p < 0) or np.any(matter & (p == 0)):
        raise ValueError('Invalid density or gas pressure')
    if not np.any(matter) or np.any(matter[[0, -1]]):
        raise ValueError('Expected material away from the axes and no material on the axes')
    if (np.any(matter != matter[::-1]) or
            np.any(table[..., (3, 4, 7, 8, 10)] != 0)):
        raise ValueError('Invalid reflected support or a nonzero poloidal component/placeholder')
    if (any(np.any((table[...,j] != 0) & ~matter) for j in (5,6,9,11,13)) or
            np.any((table[...,12] != 1) & ~matter)):
        raise ValueError('Invalid vacuum placeholders')
    return radius, theta, matter


def _summarize(values, select, radius, theta, rho):
    j, i = np.nonzero(select & np.isfinite(values))
    if not len(j):
        return {'count': 0}
    v = values[j,i]
    k = np.argmax(np.abs(v))
    return dict(count=len(v), p95_abs=float(np.quantile(np.abs(v),.95)),
                max_abs=float(abs(v[k])), signed_at_max=float(v[k]),
                max_at=dict(r=float(radius[i[k]]), theta=float(theta[j[k]]), rho=float(rho[j[k],i[k]])))


def check_export_reference(table, potential, inner_potential, rho_cut, shift, mass, constants, tol):
    """Match the final export to the actual potential, metric and ell sent to Fortran."""
    nt = (table.shape[0]+1)//2
    potential = np.asarray(potential)
    if (potential.ndim != 2 or potential.shape[0] != 7 or potential.shape[1] % nt or
            not np.isfinite(potential).all() or not np.isfinite(inner_potential) or inner_potential > 0):
        raise ValueError('Invalid equilibrium reference for the BHAC export')
    r, theta, gtt, gtp, gpp, expected_ell, W = potential.reshape(7,nt,-1)
    extra = table.shape[1]-r.shape[1]
    if extra < 0:
        raise ValueError('BHAC_out.dat is missing radial nodes of the solved grid')
    north = table[:nt,extra:]
    if (not np.allclose(north[...,0],r+shift,rtol=5e-13,atol=5e-14*mass) or
            not np.allclose(north[...,1],theta,rtol=0,atol=5e-14)):
        raise ValueError('BHAC_out.dat coordinates do not match the solved grid')
    if np.any(table[:nt,:extra,2]!=0):
        raise ValueError('BHAC_out.dat contains matter in its inner padding')

    kg,km,gamma,q,_,_ = constants
    L = gtp*gtp-gtt*gpp
    depth = inner_potential-W
    candidate = (depth>0)&(theta>1e-17)
    if np.any(L[candidate]<=0):
        raise ValueError('Nonpositive determinant on the intended fluid support')
    # The EOS integral is monotone, so testing it at rho_cut identifies
    # the support above the export cutoff without re-solving the density.
    hminus_at_cut = gamma/(gamma-1)*kg*rho_cut**(gamma-1)
    Q_cut = np.zeros_like(depth)
    Q_cut[candidate] = (np.log1p(hminus_at_cut)+q/(q-1)*km*L[candidate]**(q-1)*
                        (rho_cut*(1+hminus_at_cut))**(q-1))
    margin = tol*np.maximum(depth,Q_cut)
    uncertain = candidate & (abs(depth-Q_cut)<=margin)
    expected = candidate & (depth>Q_cut)
    active = north[...,2]>0
    if np.any(active & (north[...,2]<=rho_cut)):
        raise ValueError('BHAC_out.dat contains a nonzero density at or below rho_export_cutoff')
    extra_fluid = active & ~expected & ~uncertain
    missing_fluid = expected & ~active & ~uncertain
    if np.any(extra_fluid) or np.any(missing_fluid):
        j, i = np.argwhere(extra_fluid|missing_fluid)[0]
        raise ValueError(f'BHAC_out.dat support disagrees with W_in-W and rho_export_cutoff: '
                         f'{int(missing_fluid.sum())} missing, {int(extra_fluid.sum())} extra '
                         f'(first at r={north[j,i,0]:.16g}, theta={theta[j,i]:.16g})')
    if not np.any(active) or np.any(gpp[active]<=0):
        raise ValueError('BHAC_out.dat reference check has no valid fluid cells')

    rho, p, u3, bphi, bt, lorentz = (north[...,k][active] for k in (2,6,5,9,11,12))
    al = np.sqrt(L[active]/gpp[active])
    omega = -gtp[active]/gpp[active]
    u_phi = gpp[active]*u3
    ell = u_phi/(al*lorentz+omega*u_phi)
    pm = (gpp[active]*(bphi-omega*bt)**2-(al*bt)**2)/2
    gas = gamma/(gamma-1)*p
    Q = np.log1p(gas/rho)+q/(q-1)*pm/(rho+gas)
    rel_Q = Q/depth[active]-1
    rel_ell = (ell-expected_ell[active])/np.maximum(mass,abs(expected_ell[active]))
    checks = {}
    for name, err in [('relative_euler_integral_error',rel_Q),('scaled_angular_momentum_error',rel_ell)]:
        grid = np.zeros_like(depth); grid[active] = err
        if not np.isfinite(err).all():
            raise ValueError('Nonfinite '+name+' against the solved equilibrium')
        stats = _summarize(grid,active,north[0,:,0],theta[:,0],north[...,2])
        if stats['max_abs']>tol:
            where = stats['max_at']
            raise ValueError(f'BHAC_out.dat {name}={stats["max_abs"]:.5g} exceeds {tol:.5g} '
                             f'at r={where["r"]:.16g}, theta={where["theta"]:.16g}')
        checks[name] = stats
    return dict(status='PASS',north_fluid_nodes=int(active.sum()),inner_padding_radial_nodes=extra,
                cutoff_ambiguous_north_nodes=int(uncertain.sum()),rho_export_cutoff=float(rho_cut),
                W_inner=float(inner_potential),tolerance=tol,**checks)


def audit(table, geometry, mass, gamma=4./3., q=4./3., constants=None,
          consistency_tol=CONSISTENCY_TOL, balance_tol=BALANCE_TOL, bulk_fraction=BULK_FRACTION):
    """Return the compact report and a full equatorial profile (no BHAC grid assumed)."""
    if (not np.all(np.isfinite([mass,gamma,q,consistency_tol,balance_tol,bulk_fraction])) or
            mass <= 0 or min(gamma,q) <= 1 or min(consistency_tol,balance_tol,bulk_fraction) <= 0 or bulk_fraction >= 1):
        raise ValueError('Invalid mass, EOS exponents or audit thresholds')
    r, theta, matter = _check_grid(table)
    rho, p = table[...,2], table[...,6]
    coords_r, coords_t = np.broadcast_to(r, rho.shape)[matter], np.broadcast_to(theta[:, None], rho.shape)[matter]
    # Split native geometry evaluation into chunks to bound temporary memory.
    n = len(coords_r)
    lapse, omega, g, da, dw, dg = (np.empty(shape+(n,)) for shape in [(),(),(3,),(2,),(2,),(3,2)])
    for start in range(0,n,32768):
        sl = slice(start,start+32768)
        result = geometry.geometry(coords_r[sl],coords_t[sl])
        for destination, source in zip((lapse,omega,g,da,dw,dg), result):
            destination[..., sl] = source
    if not all(np.isfinite(v).all() for v in (lapse,omega,g,da,dw,dg)) or np.any(g <= 0) or np.any(lapse <= 0):
        raise ValueError('Invalid metric on material')

    local_rho, local_p = rho[matter], p[matter]
    u3, bp, bt, stored_w, stored_xi = (table[...,k][matter] for k in (5,9,11,12,13))
    h1 = (gamma/(gamma-1))*(local_p/local_rho)
    w = local_rho+(gamma/(gamma-1))*local_p
    Gpp = g[2]
    L = lapse*lapse*Gpp
    W = np.sqrt(1+Gpp*u3*u3)
    xi = w*W*W
    uc_phi = Gpp*u3
    minus_ut = lapse*W+omega*uc_phi
    if np.any(minus_ut <= 0):
        raise ValueError('Nonpositive circular energy on material')
    ell = uc_phi/minus_ut
    euler_bp = bp-omega*bt
    b2 = Gpp*euler_bp**2-(lapse*bt)**2
    orth = -minus_ut*bt+uc_phi*bp
    if np.any(b2 < 0):
        raise ValueError('The exported magnetic four-vector has negative norm')
    pm = b2/2
    K_data = local_p/local_rho**gamma
    mag_factor = L**(q-1)*w**q
    K, Km = (float(np.median(K_data)), float(np.median(pm/mag_factor))) if constants is None else constants[:2]
    tiny = np.finfo(float).tiny
    values = {
        'lorentz_relative': stored_w/W-1,
        'xi_relative': stored_xi/xi-1,
        'four_velocity_norm': (W-stored_w)*(W+stored_w),
        'magnetic_orthogonality_relative': orth/np.maximum(np.sqrt(b2),tiny),
        'magnetic_norm_relative': (b2-2*Km*mag_factor)/np.maximum(2*Km*mag_factor,tiny),
        'gas_polytrope_relative': K_data/K-1,
    }
    maxima = {k: float(np.max(np.abs(v))) for k,v in values.items()}
    if not np.all(np.isfinite(list(maxima.values()))):
        raise ValueError('Non-finite EOS or primitive consistency residual')
    issues = [k for k,v in maxima.items() if v > consistency_tol]
    asym = {}
    for col in (2,5,6,9,11,12,13):
        field = table[...,col]
        asym[COLUMNS.split()[col]] = float(np.max(np.abs(field-field[::-1]))/max(np.max(np.abs(field)),tiny))
    if max(asym.values()) > consistency_tol:
        issues.append('equatorial_reflection')

    # a_i = partial_i ln(-u_t)|_ell. D_i ln(-u_t) also carries G_rot*d_i ell.
    d = 1-ell*omega
    A = Gpp*d*d-(ell*lapse)**2
    if np.any(d <= 0) or np.any(A <= 0):
        raise ValueError('The circular orbit is not future-directed timelike')
    dl = 2*da/lapse+dg[2]/Gpp
    d_A = dg[2]*d*d-2*Gpp*d*ell*dw-2*ell*ell*lapse*da
    a = .5*(dl-d_A/A)
    G_rot = (omega*Gpp*d+ell*lapse*lapse)/A
    Q = np.log1p(h1)+q/(q-1)*pm/w
    if not all(np.isfinite(x).all() for x in (a,G_rot,Q)):
        raise ValueError('Non-finite Euler balance terms')

    def grid(v, fill=0.):
        x = np.full(rho.shape, fill)
        x[matter] = v
        return x

    Pm, Qg, le, log_ut, rot = map(grid, (pm, Q, ell, np.log(minus_ut), G_rot))
    edge = matter & (rho < bulk_fraction*np.max(rho))
    equator = len(theta)//2
    rows = []
    warnings = []
    notices = []
    support_entries = matter[:,0].astype(int)+np.sum(matter[:,1:] & ~matter[:,:-1],axis=1)
    disjoint_rays = int(np.count_nonzero(support_entries>1))
    if disjoint_rays:
        notices.append('disconnected_radial_support_check_surface_or_export_cutoff')
    eq_indices = np.flatnonzero(matter[equator])
    equatorial_support = {}
    if len(eq_indices):
        a0, a1 = eq_indices[0],eq_indices[-1]
        equatorial_support = dict(first_r=float(r[a0]),last_r=float(r[a1]),
                                  first_rho=float(rho[equator,a0]),last_rho=float(rho[equator,a1]))
    breakdown = {}
    for k, name in enumerate(('radial','polar')):
        axis, nodes = 1-k, (r,theta)[k]
        proper_accel_scale = grid(np.sqrt(g[k])*(mass/coords_r**2), np.nan)
        # Unthresholded three-point estimates for the report and equatorial profile.
        dP = np.gradient(p+Pm, nodes, axis=axis)
        direct = grid(a[k]+(dP[matter]+pm*dl[k])/w, np.nan)
        rel = grid(np.divide(direct[matter], np.abs(a[k]), out=np.full(n,np.nan),
                             where=np.abs(a[k]) > 1e-6*np.sqrt(g[k])*mass/coords_r**2), np.nan)
        left, mid, right = [np.take(matter, range(i, len(nodes)-2+i), axis=axis) for i in range(3)]
        core = [slice(None)]*2; core[axis] = slice(1,-1); core = tuple(core)
        interior = np.zeros_like(matter); interior[core] = mid & left & right
        cross = np.zeros_like(matter); cross[core] = mid & ~(left & right)

        # Integrate the first integral over adjacent material nodes: dQ +
        # d ln(-u_t) - Omega/(1-Omega*ell) d ell = 0. The only quadrature is
        # trapezoidal in ell along the interval; it vanishes for constant ell.
        li = [slice(None)]*2; ri = list(li); li[axis] = slice(None,-1); ri[axis] = slice(1,None)
        li, ri = tuple(li), tuple(ri)
        widths = np.diff(nodes) if axis == 1 else np.diff(nodes)[:, None]
        scale = .5*(proper_accel_scale[li]+proper_accel_scale[ri])
        gravity = np.diff(log_ut,axis=axis)-np.diff(le,axis=axis)*.5*(rot[li]+rot[ri])
        defect = (np.diff(Qg,axis=axis)+gravity)/(widths*scale)
        at_end = np.full(rho.shape,np.nan); at_end[ri] = defect
        paired = matter[li] & matter[ri]
        if not np.all(np.isfinite(defect[paired])):
            raise ValueError(f'Non-finite {name} interval balance on material')
        edge_pair = np.zeros_like(matter); bulk_pair = edge_pair.copy()
        edge_pair[ri] = paired & (edge[li] | edge[ri])
        bulk_pair[ri] = paired & ~(edge[li] | edge[ri])
        bal = {'bulk': _summarize(at_end,bulk_pair,r,theta,rho),
               'edge': _summarize(at_end,edge_pair,r,theta,rho)}
        for region,s in bal.items():
            if s.get('max_abs',0) > balance_tol:
                warnings.append(f'{name}_{region}_integrated_balance')
        if not bal['bulk']['count']:
            warnings.append(f'{name}_no_bulk_pairs')
        breakdown[name] = dict(interval_balance_over_gravity_scale=bal,
            three_point_over_local_abs_acceleration={
                'material_stencil': _summarize(rel,interior,r,theta,rho),
                'crosses_vacuum': _summarize(rel,cross,r,theta,rho)},
            three_point_over_gravity_scale={
                'material_stencil': _summarize(direct/proper_accel_scale,interior,r,theta,rho),
                'crosses_vacuum': _summarize(direct/proper_accel_scale,cross,r,theta,rho)})
        if k == 0:
            sel = matter[equator]
            usable = interior[equator] | cross[equator]
            rel_eq = np.where(usable,rel[equator],np.nan)
            direct_scale = np.where(usable,(direct/proper_accel_scale)[equator],np.nan)
            interval_rel = np.full(rho.shape[1],np.nan)
            divider = np.abs(gravity[equator])/(widths*scale[equator])
            np.divide(defect[equator],divider,out=interval_rel[1:],where=divider>1e-6)
            rows = np.column_stack([r[sel],rho[equator,sel],p[equator,sel],Pm[equator,sel],
                le[equator,sel],rel_eq[sel],cross[equator,sel],at_end[equator,sel],
                direct_scale[sel],interval_rel[sel]])

    return dict(schema=SCHEMA,status='FAIL' if issues else 'WARN' if warnings else 'PASS',
        failed_consistency_checks=issues,balance_warnings=warnings,stencil_notices=notices,
        thresholds=dict(consistency=consistency_tol,balance_over_gravity_scale=balance_tol,bulk_density_over_peak=bulk_fraction),
        active_cells=n,row_count=len(r)*len(theta),radial_nodes=len(r),angular_nodes=len(theta),
        angular_rays_with_disconnected_material=disjoint_rays,
        closed_outer_table=not bool(np.any(matter[:,-1])),outer_density_over_peak=float(np.max(rho[:,-1])/np.max(rho)),
        equatorial_support=equatorial_support,
        gamma=float(gamma),q=float(q),K=float(K),Km=float(Km),eos_constants_source='supplied' if constants is not None else 'inferred from table',
        max_errors=maxima,reflection_max_peak_scaled=asym,equilibrium=breakdown), rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('table',type=Path,help='BHAC_out.dat or an archive ending in .tgz, .tar.gz or .tar')
    parser.add_argument('--spin',type=float,help='Kerr spin a/M, required for analytic BL')
    parser.add_argument('--mass',type=float,default=1.,help='Kerr mass M (default 1)')
    parser.add_argument('--metric-data',type=Path,help='initial_metric_data.dat for a numerical metric')
    parser.add_argument('--metric-parameters',type=Path,help='metric_parameters.dat for a numerical metric')
    parser.add_argument('--kerr-bl',action='store_true',help='Numerical Kerr metric with BL radii in BHAC_out')
    parser.add_argument('--constants',type=Path,help='Exact EOS constants from the same run')
    parser.add_argument('--gamma',type=float,help='Gas exponent; default 4/3 if no constants are supplied')
    parser.add_argument('--q',type=float,help='Magnetic exponent; default 4/3 if no constants are supplied')
    parser.add_argument('--consistency-tol',type=float,default=CONSISTENCY_TOL)
    parser.add_argument('--balance-tol',type=float,default=BALANCE_TOL)
    parser.add_argument('--bulk-fraction',type=float,default=BULK_FRACTION)
    parser.add_argument('--out',type=Path,help='Write JSON to this file instead of stdout')
    parser.add_argument('--equator',type=Path,help='Also write a CSV with the equatorial profile')
    args = parser.parse_args()
    if (args.metric_data is None) != (args.metric_parameters is None):
        parser.error('Supply both numerical metric files together')
    if args.metric_data and args.spin is not None:
        parser.error('Use either the numerical metric files or the analytic Kerr spin')
    if not args.metric_data and (args.spin is None or args.kerr_bl):
        parser.error('For analytic Kerr provide --spin; reserve --kerr-bl for numerical input')
    inputs = {p.resolve() for p in (args.table,args.metric_data,args.metric_parameters,args.constants) if p}
    outputs = [p.resolve() for p in (args.out,args.equator) if p]
    if set(outputs) & inputs or len(set(outputs)) != len(outputs):
        parser.error('Use different paths for the input and output files')
    try:
        constants = read_constants(args.constants) if args.constants else None
        eos = constants[2:4] if constants is not None else (4./3.,4./3.)
        gamma, q = (default if given is None else given for given,default in zip((args.gamma,args.q),eos))
        if constants is not None and not np.allclose([gamma,q],eos,rtol=1e-9,atol=0):
            raise ValueError('--gamma or --q does not match the supplied thermodynamic constants')
        if args.metric_data:
            metric = SplineMetric(args.metric_data,args.metric_parameters,args.kerr_bl)
            chart = 'Kerr_BL_from_numerical_metric' if args.kerr_bl else 'StatDisk_numerical'
        else:
            metric = KerrMetric(args.mass,args.spin)
            chart = 'Kerr_BL_analytic'
        report, profile = audit(read_table(args.table),metric,metric.mass,gamma,q,constants,
                                args.consistency_tol,args.balance_tol,args.bulk_fraction)
        report.update(file=args.table.name,metric=chart,mass=float(metric.mass))
        if args.spin is not None:
            report['a_over_M'] = args.spin
        if args.equator:
            np.savetxt(args.equator,profile,delimiter=',',header=
                'r,rho,p,pm,ell,three_point_over_abs_a_r,crosses_vacuum,interval_over_gravity_scale,'
                'three_point_over_gravity_scale,interval_over_abs_mean_a_r',comments='')
    except (OSError, ValueError, tarfile.TarError, FloatingPointError) as error:
        report = dict(schema=SCHEMA,status='FAIL',file=args.table.name,error=str(error))
    output = json.dumps(report,indent=2,allow_nan=False)+'\n'
    if args.out:
        args.out.write_text(output)
        print(f"{report['status']}: {args.out}")
        for key in ('error','failed_consistency_checks','balance_warnings','stencil_notices'):
            if report.get(key):
                print(f'{key}: {report[key]}')
    else:
        print(output,end='')
    return {'PASS': 0, 'WARN': 1, 'FAIL': 2}[report['status']]


if __name__ == '__main__':
    raise SystemExit(main())
