"""Exact-interpolant metric export and consistency checks for the BHAC bridge."""
import hashlib
import json
import shutil
from pathlib import Path

import numpy as np
from scipy.interpolate import RectBivariateSpline

if __package__:
    from . import bhac_out_check
else:
    # The separate companion loads this file by path, without a StatDisk package.
    from importlib.util import module_from_spec, spec_from_file_location
    _spec = spec_from_file_location('statdisk_bhac_out_check', Path(__file__).with_name('bhac_out_check.py'))
    bhac_out_check = module_from_spec(_spec)
    _spec.loader.exec_module(bhac_out_check)

METRIC_KIND = 'kerr_bl'
FIELD_NAMES = ('F0', 'F1', 'F2', 'W')


def digest(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(1024*1024), b''):
            h.update(block)
    return h.hexdigest()


class Metric:
    def __init__(self, initial, parameters, kind=METRIC_KIND):
        self.r_h = float(parameters['r_H'])
        self.mass = float(parameters['M_ADM'])
        self.shift = 0.
        if kind == 'kerr_bl':
            mass, angular = parameters['M_ADM'], parameters['J_ADM']
            spin = angular/mass/mass
            if mass <= 0 or abs(spin) >= 1:
                raise ValueError('The Kerr bridge requires a subextremal metric')
            rplus = mass*(1+np.sqrt((1-spin)*(1+spin)))
            a = angular/mass
            self.shift = a*(a/rplus)
            expected_horizon = 2*mass*np.sqrt((1-spin)*(1+spin))
            if not np.isclose(self.r_h, expected_horizon, rtol=1e-9, atol=1e-12*mass):
                raise ValueError('Kerr metric parameters disagree with its numerical horizon coordinate')
        x, theta = initial[:2]
        nx = np.flatnonzero(np.diff(theta))[0]+1
        self.x, self.theta = x[:nx], theta[::nx]
        self.splines = {name: RectBivariateSpline(self.x, self.theta,
                        initial[index].reshape(len(self.theta), nx).T)
                        for name, index in zip(FIELD_NAMES, (4, 2, 3, 6))}

    def geometry(self, radius, theta):
        radius, theta = np.broadcast_arrays(np.asarray(radius, dtype=float), np.asarray(theta, dtype=float))
        r = radius-self.shift
        if np.any(~np.isfinite(r)) or np.any(~np.isfinite(theta)) or np.any(r <= self.r_h):
            raise ValueError('The static metric is defined only outside the horizon')
        th = np.mod(theta, 2*np.pi)
        sign = np.ones_like(th)
        reflected = th > np.pi
        th = np.where(reflected, 2*np.pi-th, th)
        sign = np.where(reflected, -sign, sign)
        reflected = th > np.pi/2
        th = np.where(reflected, np.pi-th, th)
        sign = np.where(reflected, -sign, sign)
        u = np.sqrt((r-self.r_h)*(r+self.r_h))
        x = u/(1+u)
        dxdr = r/(u*(1+u)**2)
        f = np.array([s.ev(x, th) for s in self.splines.values()])
        fr = np.array([s.ev(x, th, dx=1)*dxdr for s in self.splines.values()])
        ft = np.array([s.ev(x, th, dy=1)*sign for s in self.splines.values()])
        n = (r-self.r_h)/r
        dn = self.r_h/(r*r)
        alpha = np.exp(f[0])*np.sqrt(n)
        omega = f[3]
        g = np.array([np.exp(2*f[1])/n, np.exp(2*f[1])*r*r,
                      np.exp(2*f[2])*r*r*np.sin(theta)**2])
        da = np.array([alpha*(fr[0]+dn/(2*n)), alpha*ft[0]])
        dw = np.array([fr[3], ft[3]])
        dg = np.empty((3, 2)+r.shape)
        dg[0, 0] = g[0]*(2*fr[1]-dn/n)
        dg[0, 1] = 2*g[0]*ft[1]
        dg[1, 0] = g[1]*(2*fr[1]+2/r)
        dg[1, 1] = 2*g[1]*ft[1]
        dg[2, 0] = g[2]*(2*fr[2]+2/r)
        dg[2, 1] = 2*g[2]*ft[2]+2*np.exp(2*f[2])*r*r*np.sin(theta)*np.cos(theta)
        return alpha, omega, g, da, dw, dg

    def write_spline(self, path):
        first = next(iter(self.splines.values()))
        tx, tt = first.get_knots()
        nx, nt = len(tx)-4, len(tt)-4
        with Path(path).open('w') as stream:
            stream.write('STATDISK_METRIC_V1\n')
            stream.write('{} {} {:.17e} {:.17e}\n'.format(nx, nt, self.r_h, self.shift))
            np.savetxt(stream, tx[None, :], fmt='%.17e')
            np.savetxt(stream, tt[None, :], fmt='%.17e')
            for spline in self.splines.values():
                np.savetxt(stream, spline.get_coeffs().reshape(nx, nt), fmt='%.17e')


def _table_checks(table, metric, constants, tolerance, reference=None):
    try:
        data = bhac_out_check.read_table(table)
        report, _ = bhac_out_check.audit(data, metric, metric.mass,
                                        constants[2], constants[3], constants, consistency_tol=tolerance)
        if reference is not None and report['status'] != 'FAIL':
            potential, inner_potential, rho_cut = reference
            report['against_solved_equilibrium'] = bhac_out_check.check_export_reference(
                data,potential,inner_potential,rho_cut,metric.shift,metric.mass,constants,tolerance)
    except ValueError as error:
        raise ValueError(f'Invalid BHAC_out.dat: {error}') from error
    if report['status'] == 'FAIL':
        failed = ', '.join(report['failed_consistency_checks'])
        raise ValueError(f'BHAC_out.dat consistency failed ({failed}): {report["max_errors"]}')
    return report


def validate_table(initial, parameters, table, constants_path, tolerance=1e-8, *, reference=None):
    """Validate the existing fluid output without creating another directory."""
    constants = bhac_out_check.read_constants(constants_path)
    report = _table_checks(Path(table), Metric(initial, parameters), constants, tolerance, reference)
    if report['balance_warnings']:
        print('BHAC_out.dat equilibrium WARN: '+', '.join(report['balance_warnings'])+
              ' (see BHAC_consistency in numerical_checks.json)')
    else:
        print('BHAC_out.dat equilibrium PASS (see BHAC_consistency in numerical_checks.json)')
    if report['stencil_notices']:
        print('BHAC_out.dat support notices: '+', '.join(report['stencil_notices']))
    return report


def export_bundle(initial, parameters, table, constants_path, output, gamma, tolerance=1e-8):
    output = Path(output)
    output.mkdir(parents=True, exist_ok=False)
    table = Path(table)
    constants = bhac_out_check.read_constants(constants_path)
    metric = Metric(initial, parameters)
    checks = _table_checks(table, metric, constants, tolerance)
    metric.write_spline(output/'statdisk_metric.spline')
    shutil.copy2(table, output/'BHAC_out.dat')
    # A finite table is also supplied for inspection. The native reader uses
    # the spline coefficients, including their original infinity boundary.
    radii = np.hypot(metric.x[1:-1]/(1-metric.x[1:-1]), metric.r_h)+metric.shift
    angles = np.r_[metric.theta, np.pi-metric.theta[-2::-1]]
    rr, tt = np.meshgrid(radii, angles)
    alpha, omega, g, _, _, _ = metric.geometry(rr.ravel(), tt.ravel())
    with (output/'BHAC_metric.dat').open('w') as stream:
        stream.write('r theta alpha beta_phi gamma_rr gamma_thetatheta gamma_phiphi\n')
        stream.write('{} {} {}\n'.format(rr.size, len(radii), len(angles)))
        np.savetxt(stream, np.column_stack([rr.ravel(), tt.ravel(), alpha, -omega, *g]), fmt='%.17e')
    # Portable probes include equatorial reflection and polar ghost angles.
    ir = np.unique(np.linspace(0, len(radii)-1, 9).astype(int))
    probe_theta = np.array([-.07, .07, .43, np.pi/2-.03, np.pi/2+.03, np.pi-.07, np.pi+.07])
    pr, pt = np.meshgrid(radii[ir], probe_theta)
    alpha, omega, g, da, dw, dg = metric.geometry(pr.ravel(), pt.ravel())
    np.savetxt(output/'metric_probes.dat', np.column_stack([pr.ravel(), pt.ravel(), alpha, omega,
               *g, *da, *dw, dg[0, 0], dg[0, 1], dg[1, 0], dg[1, 1], dg[2, 0], dg[2, 1]]), fmt='%.17e')
    metadata = {'format': 'STATDISK_BHAC_V1', 'metric_kind': METRIC_KIND,
                'r_H_numerical': metric.r_h, 'radial_shift': metric.shift,
                'horizon_radius_in_table': metric.r_h+metric.shift,
                'Gamma': float(gamma), 'q': float(constants[3]),
                'K_gas': float(constants[0]), 'K_magnetic': float(constants[1]),
                'rho_c': float(constants[4]), 'beta_c': float(constants[5]),
                'closed_outer_table': checks['closed_outer_table'],
                'fluid_r_min': float(np.loadtxt(table, skiprows=3, max_rows=1)[0]),
                'fluid_r_max': float(np.loadtxt(table, skiprows=3, max_rows=checks['radial_nodes'])[-1, 0]),
                'native_coordinate': 'q=log(r_table-r_H_table), theta in radians',
                'primitive_convention': 'u3=Gamma*v^phi; b3=b^phi; tr1=b^t',
                'expected_bhac_commit': '0e77c037b646d9407563a7455fbb6690901cefff',
                'native_validation': 'not run by exporter', 'checks': checks}
    metadata['files_sha256'] = {p.name: digest(p) for p in output.iterdir() if p.is_file()}
    (output/'bundle.json').write_text(json.dumps(metadata, indent=2, allow_nan=False)+'\n')
    return metadata
