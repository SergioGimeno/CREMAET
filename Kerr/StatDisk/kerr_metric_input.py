"""Prepare the Kerr metric table and parameter file before the ordinary StatDisk run."""
import hashlib
import json
import math
from pathlib import Path
import subprocess
import tempfile

import numpy as np


# The Fortran writer uses these fixed names in its working directory.
_OUTPUTS = {
    'init_metric': 'initial_metric_data.dat',
    'metric_parameters': 'metric_parameters.dat',
}


def _signature(path):
    """Hash even a high-resolution table without loading it into memory."""
    digest = hashlib.sha256()
    rows = 0
    last = b'\n'
    with path.open('rb') as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b''):
            digest.update(chunk)
            rows += chunk.count(b'\n')
            last = chunk[-1:]
    return {'sha256': digest.hexdigest(), 'rows': rows + int(last != b'\n')}


def _read_seed(raw):
    # Allow customary Fortran D exponents as well as blank- or comma-separated M,J.
    try:
        mass, j = (float(word.replace('d', 'e').replace('D', 'E'))
                   for word in raw.decode('ascii').replace(',', ' ').split())
    except (ValueError, UnicodeError) as err:
        raise ValueError('first_metric_parameters.dat must contain exactly two numbers: M J') from err
    if not (math.isfinite(mass) and mass > 0 and math.isfinite(j) and abs(j/mass/mass) < 1):
        raise ValueError('Kerr requires a finite M > 0 and abs(J)/M**2 < 1')
    return mass, j


def prepare(paths, launcher_cfg, build):
    """Run the Kerr generator or use explicitly supplied metric data."""
    seed = paths['kerr_seed']
    data = paths['data']
    # Keep ownership with the inputs even if someone cleans the working data/ directory.
    cache = seed.with_name('.cremaet-kerr-metric')
    targets = {name: paths[key] for key, name in _OUTPUTS.items()}
    missing = [str(p) for p in targets.values() if not p.is_file()]
    cfg = launcher_cfg.get('kerr_metric', {})
    if not isinstance(cfg, dict) or set(cfg) - {'mode', 'x_length', 'theta_length'}:
        raise ValueError('kerr_metric must be an object with mode, x_length and/or theta_length')
    mode = cfg.get('mode', 'auto')
    if mode not in ('auto', 'generate', 'files'):
        raise ValueError("kerr_metric.mode must be 'auto', 'generate' or 'files'")
    nx, nt = cfg.get('x_length', 251), cfg.get('theta_length', 30)
    if mode != 'files' and (type(nx) is not int or type(nt) is not int
                             or nx < 10 or nt < 4 or nx * nt > 2**31 - 1):
        raise ValueError('Kerr grid requires integer x_length >= 10, theta_length >= 4, '
                         'with product <= 2147483647')
    supplied = {'mode': 'files'}
    if mode == 'auto':
        if cache.is_file() or len(missing) == len(targets):
            mode = 'generate'
        elif missing:
            raise FileNotFoundError('Incomplete supplied Kerr metric; missing: ' + ', '.join(missing)
                + ". Restore the missing files, or select kerr_metric.mode='generate' to replace the set.")
        else:
            mode = 'files'
            # A config without generator settings treats complete supplied tables as inputs.
            # With an explicit automatic configuration, refuse ambiguous seed/grid settings.
            if 'kerr_metric' in launcher_cfg and seed.is_file():
                mass, j = _read_seed(seed.read_bytes())
                supplied['requested_generation'] = {'M': mass, 'J': j, 'x_length': nx, 'theta_length': nt}
    if mode == 'files':
        if missing:
            raise FileNotFoundError('Missing Kerr metric input(s): ' + ', '.join(missing)
                + ". To generate them, set kerr_metric.mode to 'generate' and supply " + str(seed))
        print("Using supplied Kerr metric tables without overwriting them.")
        return supplied
    if not seed.is_file():
        raise FileNotFoundError(f"Kerr generation requires {seed} (M J). "
                                "To use existing tables set kerr_metric.mode to 'files'.")
    raw = seed.read_bytes()
    mass, j = _read_seed(raw)
    data.mkdir(exist_ok=True)
    exe = paths['kerr_generator']
    binary_sha = build(exe, paths['kerr_generator_code'], extra_flags=('-O2',))
    key = {'seed_sha256': hashlib.sha256(raw).hexdigest(), 'generator_sha256': binary_sha,
           'x_length': nx, 'theta_length': nt}
    info = {'mode': 'generate', 'x_length': nx, 'theta_length': nt, 'generator_sha256': binary_sha}
    try:
        previous = json.loads(cache.read_text())
    except (FileNotFoundError, ValueError):
        previous = None
    if (isinstance(previous, dict) and previous.get('inputs') == key and not missing
            and previous.get('tables') == {n: _signature(p) for n, p in targets.items()}):
        print(f"Reusing verified Kerr metric ({nx} x {nt})")
        return info

    print(f"Generating Kerr metric ({nx} x {nt}; M={mass:g}, J={j:g})", flush=True)
    # A failed generator must not truncate an existing metric. Check the actual
    # row counts as well: an old executable may silently ignore the grid arguments.
    with tempfile.TemporaryDirectory(prefix='.kerr-', dir=seed.parent) as tmp:
        stage = Path(tmp)
        (stage / 'first_metric_parameters.dat').write_bytes(raw)
        subprocess.run([str(exe.resolve()), str(nx), str(nt)], cwd=stage, check=True)
        tables = {n: _signature(stage / n) for n in targets}
        if tables['initial_metric_data.dat']['rows'] != nx * nt:
            raise ValueError(f'Kerr generator did not write the requested {nx} x {nt} grid')
        # Row count alone cannot distinguish grids with the same product.
        # Inspect the transition to the second polar block before replacing any input.
        with (stage / 'initial_metric_data.dat').open('rb') as stream:
            first = next(stream).split()[:2]
            for _ in range(nx - 1):
                last = next(stream).split()[:2]
            following = next(stream).split()[:2]
        if (list(map(float, first)) != [0., 0.] or list(map(float, last)) != [1., 0.]
                or len(following) != 2 or float(following[0]) != 0. or not float(following[1]) > 0.):
            raise ValueError(f'Kerr generator did not write the requested {nx} x {nt} grid')
        params = np.loadtxt(stage / 'metric_parameters.dat', ndmin=1)
        if (params.shape != (9,) or not np.isfinite(params).all()
                or not np.array_equal(params[2:6], [mass, j, mass, j])):
            raise ValueError('Generated Kerr parameters disagree with first_metric_parameters.dat')
        manifest = stage / 'manifest.json'
        manifest.write_text(json.dumps({'inputs': key, 'tables': tables}, indent=2) + '\n')
        # Put the expected hashes in place first; an interrupted installation
        # cannot pass the next generated run's cache check with a mixed set.
        manifest.replace(cache)
        for name, target in targets.items():
            (stage / name).replace(target)
    return info


def check_supplied(info, parameters, dimensions):
    request = info.get('requested_generation')
    if request is None:
        return
    expected = (request['M'], request['J'], request['M'], request['J'])
    actual = tuple(parameters[k] for k in ('M_H', 'J_H', 'M_ADM', 'J_ADM'))
    grid = (request['x_length'], request['theta_length'])
    if actual != expected or tuple(dimensions) != grid:
        raise ValueError(
            f"Supplied Kerr tables have (M_H,J_H,M_ADM,J_ADM)={actual}, grid={tuple(dimensions)}; "
            f"automatic generation requests M={expected[0]}, J={expected[1]}, grid={grid}. "
            "Choose kerr_metric.mode='files' to keep the tables, or 'generate' to replace them. "
            "No input tables were changed.")
