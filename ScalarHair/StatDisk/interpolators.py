import json
import pathlib

import numpy as np
import scipy as sp
import scipy.interpolate


with open(pathlib.Path('StatDisk/paths.json')) as f:
    PATHS = json.load(f)
for key, path in PATHS.items():
    PATHS[key] = pathlib.Path(path)


def _validate_metric_input(x_array, fields, theta_array=None):
    """Validate and infer a radial-fast rectangular grid from its coordinates.

    Ten radial nodes retain the existing eight finite interior nodes used by
    the asymptotic metric fit. Cubic angular splines require four angles.
    """
    arrays = (x_array,) + tuple(fields)
    if theta_array is not None:
        arrays += (theta_array,)
    if any(np.ndim(array) != 1 for array in arrays):
        raise ValueError("Metric input arrays must be one-dimensional")
    if not len(x_array) or any(len(array) != len(x_array) for array in arrays):
        raise ValueError("Metric input has incompatible array lengths")
    if any(not np.all(np.isfinite(array)) for array in arrays):
        raise ValueError("Metric input contains non-finite coordinates or field values")
    if theta_array is None:
        x_length, theta_length = len(x_array), 0
    else:
        changes = np.flatnonzero(theta_array != theta_array[0])
        if not changes.size:
            raise ValueError("Metric input requires at least four distinct polar angles")
        x_length = int(changes[0])
        if len(x_array) % x_length:
            raise ValueError("Metric coordinate blocks have inconsistent radial lengths")
        theta_length = len(x_array) // x_length
        if theta_length < 4:
            raise ValueError("Metric input requires at least four distinct polar angles")
    if x_length < 10:
        raise ValueError("Metric input requires at least ten radial nodes, including x=0 and x=1")
    radial = x_array[:x_length]
    if radial[0] != 0 or radial[-1] != 1 or not np.all(np.diff(radial) > 0):
        raise ValueError("Metric radial coordinates must increase strictly from x=0 to x=1")
    if theta_array is not None:
        x_grid = x_array.reshape(theta_length, x_length)
        theta_grid = theta_array.reshape(theta_length, x_length)
        angles = theta_grid[:, 0]
        if not (np.all(x_grid == radial) and np.all(theta_grid == angles[:, None])):
            raise ValueError("Metric coordinate blocks do not form the expected rectangular grid")
        if (angles[0] != 0 or not np.isclose(angles[-1], np.pi/2, rtol=0, atol=1e-8)
                or not np.all(np.diff(angles) > 0)):
            raise ValueError("Metric polar coordinates must increase from the axis to the equator")
    return x_length, theta_length


def equatorial_input(full_metric):
    """Infer the grid and take the source nodes on its validated equatorial row."""
    if full_metric.ndim != 2 or full_metric.shape[0] != 7:
        raise ValueError("Expected seven metric columns: x theta F1 F2 F0 phi W")
    dims = _validate_metric_input(full_metric[0], full_metric[2:], full_metric[1])
    last = full_metric[:, -dims[0]:]
    return dims, tuple(last[i] for i in (0, 2, 3, 4, 5, 6))


def interpolate(x_array, theta_array, F1_array, F2_array, F0_array, phi_array, W_array, refine=True):
    x_len, theta_len = _validate_metric_input(
        x_array, (F1_array, F2_array, F0_array, phi_array, W_array), theta_array)

    if not refine:
        # Keep input samples; only canonicalize the rounded equatorial label.
        values = (x_array, theta_array, F1_array, F2_array, F0_array, phi_array, W_array)
        initial = {key: np.array(value, copy=True) for key, value in zip(
            ('x', 'theta', 'F1', 'F2', 'F0', 'phi', 'W'), values)}
        initial['theta'][-x_len:] = np.pi/2
        angles = initial['theta'][::x_len].copy()
        PATHS['full_metric_len'].write_text(f"{len(x_array)} {x_len}")
        return initial, angles

    F1_grid = F1_array.reshape((theta_len, x_len))
    F2_grid = F2_array.reshape((theta_len, x_len))
    F0_grid = F0_array.reshape((theta_len, x_len))
    phi_grid = phi_array.reshape((theta_len, x_len))
    W_grid = W_array.reshape((theta_len, x_len))

    x_coordinate_array = x_array[:x_len]
    theta_coordinate_array = theta_array[::x_len]

    F1_inter = sp.interpolate.RectBivariateSpline(
        theta_coordinate_array, 
        x_coordinate_array, 
        F1_grid
    )
    F2_inter = sp.interpolate.RectBivariateSpline(
        theta_coordinate_array, 
        x_coordinate_array, 
        F2_grid
    )
    F0_inter = sp.interpolate.RectBivariateSpline(
        theta_coordinate_array, 
        x_coordinate_array, 
        F0_grid
    )
    phi_inter = sp.interpolate.RectBivariateSpline(
        theta_coordinate_array, 
        x_coordinate_array, 
        phi_grid
    )
    W_inter = sp.interpolate.RectBivariateSpline(
        theta_coordinate_array, 
        x_coordinate_array, 
        W_grid
    )

    new_x_length = 10 * x_len  # DOC
    x_final_array = np.arange(new_x_length) / (new_x_length-1)

    new_theta_length = 10 * theta_len  # DOC
    theta_final_array = np.arange(new_theta_length) * np.pi/2 / (new_theta_length-1)
    # Downstream symmetry and equatorial slices use these exact endpoints.
    theta_final_array[0], theta_final_array[-1] = 0., np.pi/2

    interpolated = np.empty((7, new_theta_length*new_x_length), dtype=float)
    for i in range(new_theta_length):
        current_theta = theta_final_array[i]
        j = i * new_x_length
        interpolated_i = interpolated[:,j:j+new_x_length]  # Modified by mutability
        interpolated_i[0] = x_final_array
        interpolated_i[1] = current_theta
        interpolated_i[2] = F1_inter.ev(current_theta, x_final_array)
        interpolated_i[3] = F2_inter.ev(current_theta, x_final_array)
        interpolated_i[4] = F0_inter.ev(current_theta, x_final_array)
        interpolated_i[5] = phi_inter.ev(current_theta, x_final_array)
        interpolated_i[6] = W_inter.ev(current_theta, x_final_array)

    interpolated_dict = {
        key: interpolated[i]
        for i, key in enumerate(['x', 'theta', 'F1', 'F2', 'F0', 'phi', 'W'])
    }

    # FORTRAN input
    with open(PATHS['full_metric_len'], 'w') as f:
        f.write(f"{interpolated.shape[1]} {new_x_length}")

    return interpolated_dict, theta_final_array


def interpolate_radial(x_array, F1_array, F2_array, F0_array, phi_array, W_array, r_H, refine=True):
    x_len, _ = _validate_metric_input(x_array, (F1_array, F2_array, F0_array, phi_array, W_array))
    if not np.isfinite(r_H) or r_H <= 0:
        raise ValueError("A finite positive horizon radius is required")
    if not refine:
        radial = {key: np.array(value, copy=True) for key, value in zip(
            ('x', 'F1', 'F2', 'F0', 'phi', 'W'),
            (x_array, F1_array, F2_array, F0_array, phi_array, W_array))}
        radial['_source'] = {key: radial[key].copy() for key in ('x', 'F0', 'F2', 'W')}
        radial['_input_grid'] = True
        return radial, r_H * np.exp(F2_array[0])
    F1_interpolated = sp.interpolate.interp1d(x_array, F1_array, kind='cubic')
    F2_interpolated = sp.interpolate.interp1d(x_array, F2_array, kind='cubic')
    F0_interpolated = sp.interpolate.interp1d(x_array, F0_array, kind='cubic')
    phi_interpolated = sp.interpolate.interp1d(x_array, phi_array, kind='cubic')
    W_interpolated = sp.interpolate.interp1d(x_array, W_array, kind='cubic')

    new_x_length = 10 * x_len  # DOC
    x_final_array = np.arange(new_x_length) / (new_x_length-1)

    interp_metric = {
        "x": x_final_array,
        "F1": F1_interpolated(x_final_array),
        "F2": F2_interpolated(x_final_array),
        "F0": F0_interpolated(x_final_array),
        "phi": phi_interpolated(x_final_array),
        "W": W_interpolated(x_final_array)
    }
    interp_metric['_source'] = {
        'x': np.array(x_array, copy=True), 'F0': np.array(F0_array, copy=True),
        'F2': np.array(F2_array, copy=True), 'W': np.array(W_array, copy=True)}
    peri_r_h = r_H * np.exp(F2_array[0])

    return interp_metric, peri_r_h
