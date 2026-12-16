import json
import pathlib

import numpy as np
import scipy as sp
import scipy.interpolate
import scipy.integrate
import warnings

MASS_DIAGNOSTICS = {}


def compute_sf_mass(r_array, theta_array, integrand_array):
    theta_array = np.asarray(theta_array)
    if theta_array.ndim != 1 or not theta_array.size:
        raise ValueError("Scalar-field mass requires a nonempty angular array")
    theta0 = theta_array[0]
    for i, theta in enumerate(theta_array):
        if theta != theta0:
            radial_length = i
            break
    else:
        raise ValueError("Scalar-field mass requires several angular blocks")

    theta_coordinates = theta_array[::radial_length]
    radial_coordinates, integrand_grid = _reshape_mass_grid(
        r_array, integrand_array, theta_coordinates, radial_length, theta_array
    )
    final_mass = _compute_mass_integral(radial_coordinates, theta_coordinates, integrand_grid, 'scalar')

    return final_mass


def compute_torus_mass(r_array, mass_integrand, theta_coordinates, radial_length, theta_array=None):
    radial_coordinates, integrand_grid = _reshape_mass_grid(
        r_array, mass_integrand, theta_coordinates, radial_length, theta_array
    )
    final_mass = _compute_mass_integral(radial_coordinates, theta_coordinates, integrand_grid, 'torus')
    assert final_mass!=0, "null torus mass!"

    return final_mass


def compute_torus_rest_mass(r_array, mass_integrand, theta_coordinates, radial_length, theta_array=None):
    radial_coordinates, integrand_grid = _reshape_mass_grid(
        r_array, mass_integrand, theta_coordinates, radial_length, theta_array
    )
    final_mass = _compute_mass_integral(radial_coordinates, theta_coordinates, integrand_grid, 'rest_mass')
    assert final_mass!=0, "null thorus rest mass!"

    return final_mass


def _reshape_mass_grid(r_array, mass_integrand, theta_coordinates, radial_length, theta_array=None):
    r_array, mass_integrand, theta_coordinates = map(
        np.asarray, (r_array, mass_integrand, theta_coordinates)
    )
    if not isinstance(radial_length, (int, np.integer)) or radial_length < 4:
        raise ValueError("The mass spline requires at least four radial nodes")
    if theta_coordinates.ndim != 1 or len(theta_coordinates) < 4:
        raise ValueError("The mass spline requires at least four angular nodes")
    expected = len(theta_coordinates) * radial_length
    if (r_array.ndim != 1 or mass_integrand.ndim != 1
            or r_array.size != expected or mass_integrand.size != expected):
        raise ValueError("Mass coordinates and integrand have incompatible lengths")
    if not (np.all(np.isfinite(r_array)) and np.all(np.isfinite(theta_coordinates))
            and np.all(np.isfinite(mass_integrand))):
        raise ValueError("Non-finite mass coordinates or integrand")
    radial_coordinates = r_array[:radial_length]
    if not (np.all(np.diff(radial_coordinates) > 0)
            and np.all(np.diff(theta_coordinates) > 0)):
        raise ValueError("Mass coordinates must be strictly increasing")
    if not np.all(r_array.reshape(-1, radial_length) == radial_coordinates):
        raise ValueError("Mass radial blocks do not form the same grid")
    if theta_array is not None:
        theta_array = np.asarray(theta_array)
        if (theta_array.ndim != 1 or theta_array.size != expected
                or not np.all(theta_array.reshape(-1, radial_length) == theta_coordinates[:, None])):
            raise ValueError("Mass angular blocks do not match the integration grid")
    return radial_coordinates, mass_integrand.reshape(len(theta_coordinates), radial_length)


def _compute_mass_integral(r_array, theta_array, integrand_grid, name="unspecified"):
    r_min = r_array[0]
    r_max = r_array[-1]
    theta_min = theta_array[0]
    theta_max = theta_array[-1]
    if not (abs(theta_min)<1e-12 and abs(theta_max-np.pi/2)<1e-12):
        raise ValueError('The 4*pi mass factor requires one complete equatorially symmetric hemisphere')
    torus_integrand_spline = sp.interpolate.RectBivariateSpline(
        theta_array, 
        r_array, 
        integrand_grid
    )
    mass = torus_integrand_spline.integral(theta_min, theta_max, r_min, r_max)
    mass = 4 * np.pi * mass

    simpson = 4*np.pi*sp.integrate.simpson(
        sp.integrate.simpson(integrand_grid, x=r_array, axis=1), x=theta_array)
    # A shape-preserving integral supplies an independent boundary diagnostic.
    radial = sp.interpolate.PchipInterpolator(r_array, integrand_grid, axis=1).integrate(r_min, r_max)
    pchip = 4*np.pi*sp.interpolate.PchipInterpolator(theta_array, radial).integrate(theta_min, theta_max)
    scale = max(abs(mass), abs(simpson), abs(pchip), np.finfo(float).tiny)
    MASS_DIAGNOSTICS[name] = {
        'primary': 'interpolating tensor cubic spline', 'mass': float(mass),
        'simpson': float(simpson), 'shape_preserving': float(pchip),
        'relative_method_spread': float(max(abs(mass-simpson), abs(mass-pchip))/scale),
        'radial_domain': [float(r_min), float(r_max)],
        'inner_integrand_over_peak': float(np.max(np.abs(integrand_grid[:, 0]))/
             max(np.max(np.abs(integrand_grid)), np.finfo(float).tiny)),
        'outer_integrand_over_peak': float(np.max(np.abs(integrand_grid[:, -1]))/
             max(np.max(np.abs(integrand_grid)), np.finfo(float).tiny)),
        'outer_integrand_is_zero': bool(np.all(integrand_grid[:, -1] == 0)),
        'description': 'method differences and edge values are diagnostics, not certified total-error bounds'}
    if not np.isfinite(mass) or (name=='rest_mass' and mass<=0):
        raise ValueError('Invalid integrated mass: '+name)
    if MASS_DIAGNOSTICS[name]['relative_method_spread']>1e-3:
        warnings.warn('Mass integration methods differ by more than 0.1%: '+name, RuntimeWarning)
    if (name in ('torus','rest_mass') and
            MASS_DIAGNOSTICS[name]['outer_integrand_over_peak'] > 1e-6):
        warnings.warn('Matter support reaches the outer integration boundary; '
                      'the reported mass covers only the finite tabulated domain: '+name,
                      RuntimeWarning)
    return mass 
