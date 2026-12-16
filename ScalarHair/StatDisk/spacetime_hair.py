import json
import pathlib

import numpy as np
import scipy as sp
import scipy.interpolate


with open(pathlib.Path('StatDisk/paths.json')) as f:
    PATHS = json.load(f)
for key, path in PATHS.items():
    PATHS[key] = pathlib.Path(path)


def compute_horizon(new_init_data, x_length, r_H):
    theta_array = new_init_data['theta']
    F1_array = new_init_data['F1']
    F2_array = new_init_data['F2']

    init_data_len = len(theta_array)
    r_h_array = r_H * np.exp(F2_array[:init_data_len:x_length])
    exp_F1_array = np.exp(F1_array[:init_data_len:x_length])
    theta_new_array = theta_array[:init_data_len:x_length]

    r_array = r_h_array * np.sin(theta_new_array)
    z_array = r_h_array * np.cos(theta_new_array)
    peri_horizon = (r_array, z_array)

    exp_F1_array_spline = sp.interpolate.UnivariateSpline(theta_new_array, exp_F1_array, s=0)
    Lp = 4 * r_H * exp_F1_array_spline.integral(0, np.pi/2)
    Le = 2 * np.pi * r_h_array[-1]
    sphericity = Le / Lp

    return peri_horizon, sphericity


def correct_phi(init_data):
    init_data['phi'] = init_data['phi'] / np.sqrt(4*np.pi)