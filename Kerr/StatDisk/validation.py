"""Per-model numerical diagnostics and preservation of complete outputs."""
import datetime
import hashlib
import json
import os
from pathlib import Path
import shutil
import tempfile
import zipfile

import numpy as np

VERSION = '1.1'
ACTIVE_RUN = None


def normalize_branch(config):
    """Accept existing model files, storing a single unambiguous canonical key."""
    key = 'new_sub_or_super_l0_lmb'
    old = 'new_sub_or_super_Kepler'
    if old in config:
        legacy = config.pop(old)
        if isinstance(legacy, bool) or not isinstance(legacy, (int, float)) or legacy not in (-1, 0, 1):
            raise ValueError(f"{old} must be -1, 0 or 1")
        if key in config and config[key] != legacy:
            raise ValueError(f"Conflicting values for {key} and {old}")
        config.setdefault(key, legacy)
    if key not in config:
        raise ValueError(f"Missing model parameter '{key}'")


def safe_json(value):
    if isinstance(value, dict):
        return {str(k): safe_json(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [safe_json(v) for v in value]
    if isinstance(value, np.ndarray):
        return safe_json(value.tolist())
    if isinstance(value, (np.integer, np.floating)):
        value = value.item()
    if isinstance(value, float) and not np.isfinite(value):
        return None
    return value


def dump(path, content):
    Path(path).write_text(json.dumps(safe_json(content), indent=2, allow_nan=False)+'\n')


def validate_parameters(parameters):
    if not all(np.isfinite(v) for v in parameters.values()):
        raise ValueError('Metric input parameters must be finite; unavailable NaNs belong to output diagnostics')
    if parameters['r_H'] <= 0 or parameters['M_ADM'] <= 0:
        raise ValueError('This workflow requires a positive horizon radius and ADM mass')


def metric_diagnostics(parameters, radial):
    geometry = radial['_geometry']
    # Use original finite source nodes. Densifying the final interval to x=1
    # can turn small spline errors in W into a large spurious r**3*W limit.
    source = radial.get('_source', radial)
    valid = np.flatnonzero((source['x'] > 0) & (source['x'] < 1))
    selection = valid[-8:]
    if len(selection) < 6:
        raise ValueError('ADM diagnostics require at least six finite source nodes')
    rr = geometry.radius(source['x'][selection])
    f0, f2, omega = (np.asarray(source[k])[selection] for k in ('F0', 'F2', 'W'))
    gphi = np.exp(2*f2)*rr*rr
    tt = -np.exp(2*f0)*(1-geometry.r_h/rr)+gphi*omega*omega
    tp = -gphi*omega
    m_est = (1+tt)*rr/2
    j_est = -tp*rr/2
    fits = {}
    for name, values, supplied in [('mass', m_est, parameters['M_ADM']),
                                  ('angular_momentum', j_est, parameters['J_ADM'])]:
        limit = []
        residual = []
        for start in (0, 4):
            p = np.polynomial.Polynomial.fit(1/rr[start:], values[start:], 2)
            limit.append(float(p(0)))
            residual.append(float(np.max(np.abs(p(1/rr[start:])-values[start:]))))
        fits[name] = {'supplied': supplied, 'extrapolated': limit[0],
                      'fit_window_difference': abs(limit[1]-limit[0]),
                      'maximum_fit_residual': max(residual),
                      'evaluation_nodes': 'last eight original finite source nodes',
                      'radial_domain': [float(rr[0]), float(rr[-1])],
                      'description': 'finite-radius extrapolation diagnostic; not a rigorous error bound'}
    return {'ADM_from_metric': fits,
            'horizon_mass_from_input': parameters['M_H'],
            'horizon_mass_from_original_balance': parameters['M_ADM']-parameters['M_SF'],
            'horizon_angular_momentum_from_input': parameters['J_H'],
            'horizon_angular_momentum_from_original_m_times_J_SF_balance':
                parameters['J_ADM']-parameters['m']*parameters['J_SF'],
            'scalar_units': {'mu': 1., 'frequency': parameters['m']*parameters['W_H'],
                             'convention': 'original synchronized scalar normalization retained'}}


def new_run(base, source, parameters, config, numerical_controls, input_paths, metric_input=None):
    global ACTIVE_RUN
    base = Path(base)
    # Preserve the original Results/model/magnetization location and reuse
    # behaviour; metadata and full tables are files within that same directory.
    destination = base
    destination.mkdir(parents=True, exist_ok=True)
    ACTIVE_RUN = destination
    hashes = {}
    for path in Path(source).iterdir():
        if path.is_file() and path.suffix in ('.py', '.f90', '.json'):
            hashes[path.name] = hashlib.sha256(path.read_bytes()).hexdigest()
    for path in (Path(source)/'bhac').rglob('*'):
        if path.is_file() and path.suffix in ('.py', '.f90', '.t', '.h'):
            hashes[str(path.relative_to(source))] = hashlib.sha256(path.read_bytes()).hexdigest()
    for path in input_paths:
        hashes['input/'+Path(path).name] = hashlib.sha256(Path(path).read_bytes()).hexdigest()
    dump(destination/'run_metadata.json', {'revision': VERSION, 'variant': 'Kerr', 'status': 'running',
         'metric_input': metric_input,
         'metric_parameters': parameters, 'model': config, 'numerical_controls': numerical_controls,
         'sha256': hashes, 'created_utc': datetime.datetime.now(datetime.timezone.utc).isoformat(),
         'full_resolution_archive': 'raw_tables.zip', 'BHAC_output': 'BHAC_out.dat'})
    return destination


def _sha256(stream):
    digest = hashlib.sha256()
    for block in iter(lambda: stream.read(1024 * 1024), b''):
        digest.update(block)
    return digest.hexdigest()


def archive_raw(data, destination, started_ns, input_paths):
    paths = []
    names = {Path(p).name for p in input_paths}
    for path in Path(data).iterdir():
        if (path.name != 'radial_initial_metric_data.dat' and path.is_file() and path.suffix in ('.dat', '.txt', '.par', '.json')
                and (path.stat().st_mtime_ns >= started_ns or path.name in names
                     or path.name.endswith('.build.json'))):
            paths.append(path)
    bhac = Path(data)/'BHAC_out.dat'
    if bhac not in paths:
        raise FileNotFoundError('No fresh BHAC_out.dat for this run')

    files = [(p, p.name) for p in sorted(paths)]
    files.extend((Path(p), 'inputs/'+Path(p).name) for p in input_paths)
    destination = Path(destination)
    # Keep the previous archive until the new full-resolution export is verified.
    with tempfile.TemporaryDirectory(prefix='.raw-', dir=destination) as tmp:
        stage = Path(tmp)
        bundle = stage/'raw_tables.zip'
        index = {}
        with zipfile.ZipFile(bundle, 'w', compression=zipfile.ZIP_DEFLATED, compresslevel=4) as archive:
            for path, name in files:
                archive.write(path, name)
                with path.open('rb') as stream:
                    index[name] = {'bytes': path.stat().st_size, 'sha256': _sha256(stream)}
        with zipfile.ZipFile(bundle) as archive, archive.open(bhac.name) as stream:
            if _sha256(stream) != index[bhac.name]['sha256']:
                raise ValueError('BHAC_out.dat archive checksum mismatch')
        manifest = stage/'raw_tables_index.json'
        dump(manifest, index)
        bundle.replace(destination/bundle.name)
        manifest.replace(destination/manifest.name)
    bhac.unlink()


def finish(status, error=None):
    if ACTIVE_RUN is not None:
        dump(ACTIVE_RUN/'run_status.json', {'status': status,
             'error': None if error is None else str(error),
             'finished_utc': datetime.datetime.now(datetime.timezone.utc).isoformat()})
