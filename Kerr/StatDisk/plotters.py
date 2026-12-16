import json
import pathlib

from matplotlib import pyplot as plt
import numpy as np
import scipy as sp
import scipy.interpolate


with open(pathlib.Path('StatDisk/paths.json')) as f:
    PATHS = json.load(f)
for key, path in PATHS.items():
    PATHS[key] = pathlib.Path(path)


def densities(filename, xyh_energ_density, xyh_total_energ_density, r_center, r_H):
    x_array, y_array, heightArray = xyh_energ_density
    x_array_bis, y_array_bis, heightArray_bis = xyh_total_energ_density

    x_max = r_center * 2.5
    y_max = x_max

    numIndexes = 4000
    xi = np.linspace(np.min(x_array), np.max(x_array),numIndexes)
    yi = np.linspace(np.min(y_array), np.max(y_array),numIndexes)
    xi_bis = np.linspace(np.min(x_array_bis), np.max(x_array_bis),numIndexes)
    yi_bis = np.linspace(np.min(y_array_bis), np.max(y_array_bis),numIndexes)
    xi, yi = np.mgrid[
        np.min(x_array):np.max(x_array):4000j,
        np.min(y_array):np.max(y_array):4000j
    ]
    xi_bis, yi_bis = np.mgrid[
        np.min(x_array_bis):np.max(x_array_bis):4000j,
        np.min(y_array_bis):np.max(y_array_bis):4000j
    ]

    DEM = sp.interpolate.griddata((x_array, y_array), heightArray, (xi, yi), method='cubic')
    DEM_bis = sp.interpolate.griddata(
        (x_array_bis, y_array_bis),
        heightArray_bis,
        (xi_bis, yi_bis),
        method='cubic'
    )

    z_min = np.min(heightArray)
    z_max = np.max(heightArray)
    z_min_bis = np.min(heightArray_bis)
    z_max_bis = np.max(heightArray_bis)

    level0 = z_max / 10
    level1 = z_max / 5
    level2 = z_max / 3
    level3 = z_max / 2
    level4 = z_max / 1.1
    levels = [level0, level1, level2, level3, level4]

    level0_bis = z_max_bis / 10
    level1_bis = z_max_bis / 5
    level2_bis = z_max_bis / 3
    level3_bis = z_max_bis / 2
    level4_bis = z_max_bis / 1.1
    levels_bis = [level0_bis, level1_bis, level2_bis, level3_bis, level4_bis]

    circle1 = plt.Circle((0, 0), r_H, color='black')
    circle2 = plt.Circle((0, 0), r_H, color='black')

    plt.close('all')

    xi = np.linspace(np.min(x_array), np.max(x_array),numIndexes)
    yi = np.linspace(np.min(y_array), np.max(y_array),numIndexes)
    xi_bis = np.linspace(np.min(x_array_bis), np.max(x_array_bis),numIndexes)
    yi_bis = np.linspace(np.min(y_array_bis), np.max(y_array_bis),numIndexes)

    f, (ax1, ax2) = plt.subplots(2, sharex=True, figsize=(16,32.1))

    circle1 = plt.Circle((0, 0), r_H, color='black')
    circle2 = plt.Circle((0, 0), r_H, color='black')
    a1 = ax1.imshow(
        DEM.transpose(), 
        cmap='RdBu', 
        vmin=np.min(heightArray), 
        vmax=np.max(heightArray), 
        extent=[np.min(x_array), np.max(x_array), np.min(y_array), np.max(y_array)],
        interpolation='nearest',
        origin='lower'
    )
    ax1.contour(xi, yi, DEM.transpose(), levels, linewidths=0.5, colors='k')
    cbaxes1 = f.add_axes([0.92, 0.51, 0.03, 0.36])
    cbaxes2 = f.add_axes([0.92, 0.12, 0.03, 0.36]) 
    cb_1 = plt.colorbar(a1, cax=cbaxes1)
    cb_1.ax.tick_params(labelsize=25)
    a2 = ax2.imshow(
        DEM_bis.transpose(),
        cmap='jet',
        vmin=np.min(heightArray_bis),
        vmax=np.max(heightArray_bis),
        extent=[np.min(x_array_bis), np.max(x_array_bis), np.min(y_array_bis), np.max(y_array_bis)],
        interpolation='nearest',
        origin='lower'
    )
    ax2.contour(xi_bis, yi_bis, DEM_bis.transpose(), levels_bis, linewidths=0.5, colors='k')
    cb_2 = plt.colorbar(a2, cax=cbaxes2)
    cb_2.ax.tick_params(labelsize=25)
    lx = ax2.set_xlabel("$r$ sin $\\theta$", fontsize=40)
    ax1.axis([0, x_max, 0, x_max])
    ax2.axis([0, y_max, -y_max, 0])
    ax1.set_ylim([0, y_max])
    ax1.set_xlim([0, x_max])
    ax2.set_xlim([0, x_max])
    ax2.set_ylim([-y_max,0])
    f.subplots_adjust(hspace=0)
    ax1.add_artist(circle1)
    ax2.add_artist(circle2)
    ax1.tick_params(axis='both', labelsize=25, pad=10)
    ax2.tick_params(axis='both', labelsize=25, pad=10)
    f.text(
        0.04,
        0.5,
        "$r$ cos $\\theta$",
        ha='center',
        va='center',
        rotation='vertical',
        fontsize=40
    )
    plt.savefig(filename, bbox_inches='tight',  pad_inches=0.7)
    plt.close()


def density_phi(xyh_density, xyh_phi_distrib, r_center, r_H):
    x_array, y_array, heightArray = xyh_density
    x_array_bis, y_array_bis, heightArray_bis = xyh_phi_distrib
    x_max = r_center * 2.5
    y_max = x_max
    numIndexes = 4000

    xi, yi = np.mgrid[
        np.min(x_array):np.max(x_array):4000j,
        np.min(y_array):np.max(y_array):4000j
    ]
    xi_bis, yi_bis = np.mgrid[
        np.min(x_array_bis):2*x_max:4000j,
        -2*x_max:np.max(y_array_bis):4000j
    ]


    DEM = sp.interpolate.griddata((x_array, y_array), heightArray, (xi, yi), method='cubic')
    DEM_bis = sp.interpolate.griddata(
        (x_array_bis, y_array_bis),
        heightArray_bis,
        (xi_bis, yi_bis),
        method='cubic'
    )

    z_min = np.min(heightArray)
    z_max = np.max(heightArray)
    z_min_bis = np.min(heightArray_bis)
    z_max_bis = np.max(heightArray_bis)

    level0 = z_max / 10
    level1 = z_max / 5
    level2 = z_max / 3
    level3 = z_max / 2
    level4 = z_max / 1.1
    levels = [level0, level1, level2, level3, level4]

    level0_bis = z_max_bis / 10
    level1_bis = z_max_bis / 5
    level2_bis = z_max_bis / 3
    level3_bis = z_max_bis / 2
    level4_bis = z_max_bis / 1.1
    levels_bis = [level0_bis, level1_bis, level2_bis, level3_bis, level4_bis]

    plt.close('all')

    xi = np.linspace(np.min(x_array), np.max(x_array), numIndexes)
    yi = np.linspace(np.min(y_array), np.max(y_array), numIndexes)
    xi_bis = np.linspace(np.min(x_array_bis), 2*x_max, numIndexes)
    yi_bis = np.linspace(-2*x_max, np.max(y_array_bis), numIndexes)

    f, (ax1, ax2) = plt.subplots(2, sharex=True, figsize=(16,32.1))

    circle1 = plt.Circle((0, 0), r_H, color='black')
    circle2 = plt.Circle((0, 0), r_H, color='black')
    a1 = ax1.imshow(
        DEM.transpose(),
        cmap='RdBu',
        vmin=np.min(heightArray),
        vmax=np.max(heightArray),
        extent=[np.min(x_array), np.max(x_array), np.min(y_array), np.max(y_array)],
        interpolation='nearest',
        origin='lower'
    )
    ax1.contour(xi, yi, DEM.transpose(), levels, linewidths=0.5, colors='k')
    cbaxes1 = f.add_axes([0.92, 0.51, 0.03, 0.36])
    cbaxes2 = f.add_axes([0.92, 0.12, 0.03, 0.36]) 
    cb_1 = plt.colorbar(a1, cax=cbaxes1)
    cb_1.ax.tick_params(labelsize=25)
    a2 = ax2.imshow(
        DEM_bis.transpose(),
        cmap='jet',
        vmin=np.min(heightArray_bis),
        vmax=np.max(heightArray_bis),
        extent=[np.min(x_array_bis), 2*x_max, -2*x_max, np.max(y_array_bis)],
        interpolation='nearest',
        origin='lower'
    )
    ax2.contour(xi_bis, yi_bis, DEM_bis.transpose(), levels_bis, linewidths=0.5, colors='k')
    cb_2 = plt.colorbar(a2, cax=cbaxes2)
    cb_2.ax.tick_params(labelsize=25)
    lx = ax2.set_xlabel("$r$ sin $\\theta$", fontsize=40)
    ax1.axis([0, x_max, 0, x_max])
    ax2.axis([0, x_max, -x_max, 0])
    ax1.set_ylim([0, x_max])
    ax1.set_xlim([0, x_max])
    ax2.set_xlim([0, x_max])
    ax2.set_ylim([-x_max,0])
    f.subplots_adjust(hspace=0)
    ax1.add_artist(circle1)
    ax2.add_artist(circle2)
    ax1.tick_params(axis='both', labelsize=25, pad=10)
    ax2.tick_params(axis='both', labelsize=25, pad=10)
    f.text(
        0.04,
        0.5,
        "$r$ cos $\\theta$",
        ha='center',
        va='center',
        rotation='vertical',
        fontsize=40
    )
    plt.savefig(PATHS['dens_phi_plot'], bbox_inches='tight',  pad_inches=0.7)
    plt.close()


def _radial_plot_slice(r_array, values, r_max):
    r_array, values = np.asarray(r_array), np.asarray(values)
    if (r_array.ndim != 1 or values.ndim != 1 or len(r_array) != len(values)
            or not len(r_array) or not np.all(np.isfinite(r_array))
            or not np.all(np.diff(r_array) > 0)):
        raise ValueError("Invalid radial profile for plotting")
    stop = np.searchsorted(r_array, r_max, side='left')
    if stop == 0:
        raise ValueError("No radial samples below the plot limit")
    selected = values[:stop]
    finite = selected[np.isfinite(selected)]
    if not len(finite):
        raise ValueError("No finite values in the selected radial plot interval")
    # Keep NaN gaps in the curve; only the axis limits use finite samples.
    return r_array[:stop], selected, finite


def l_distribution(r_array, l_array, r_center, r_H):
    r_max = 2.5 * r_center

    new_r_array, new_l_array, finite_l = _radial_plot_slice(r_array, l_array, r_max)

    r_max = 2.5 * r_center
    y_min = 0.9 * np.min(finite_l)
    y_max = np.max(finite_l)

    plt.plot(new_r_array, new_l_array, c='black', linewidth=3)
    plt.axis([r_H, r_max, y_min, y_max])
    lx = plt.xlabel("$r$", fontsize=22)
    ly = plt.ylabel("$l$", fontsize=22)
    plt.savefig(PATHS['l_distr_plot'], dpi=900)
    plt.close()


def l_kep_l_distribution(rl_kepler, l_kepler_mins, rl_eq, r_center, r_H):
    r_array, l_kepler_array = rl_kepler
    r_array_2, l_array = rl_eq
    l_ms = l_kepler_mins['l_ms']
    r_ms = l_kepler_mins['r_ms']

    r_max = 2.5 * r_center

    new_r_array, new_l_kepler_array, finite_kepler = _radial_plot_slice(r_array, l_kepler_array, r_max)

    new_r_array_2, new_l_array, finite_l = _radial_plot_slice(r_array_2, l_array, r_max)

    y_min = min([0.9 * l_ms, np.min(finite_l)])  # DOC
    y_max = max([np.max(finite_kepler), np.max(finite_l)])

    plt.plot(new_r_array, new_l_kepler_array, c='black', linewidth=3)
    plt.plot(new_r_array_2, new_l_array, c='blue', linewidth=3)
    plt.axis([r_H, r_max, y_min, y_max])
    lx = plt.xlabel("$r$", fontsize=22)
    ly = plt.ylabel("$l$", fontsize=22)
    plt.savefig(PATHS['l_kep_l_distr_plot'], dpi=900)
    plt.close()


def l_kepler(rl_kepler, l_kepler_mins, r_center, r_H):
    r_array, l_kepler_array = rl_kepler
    l_ms = l_kepler_mins['l_ms']
    r_ms = l_kepler_mins['r_ms']

    r_max = 2.5 * r_center
    y_min = 0.9 * l_ms

    new_r_array, new_l_kepler_array, finite_kepler = _radial_plot_slice(r_array, l_kepler_array, r_max)

    y_max = np.max(finite_kepler)

    plt.plot(new_r_array, new_l_kepler_array, c='black', linewidth=3)
    plt.axis([r_H, r_max, y_min, y_max])
    lx = plt.xlabel("$r$", fontsize=22)
    ly = plt.ylabel("$l_{\\rm{K}}$", fontsize=22)
    plt.savefig(PATHS['l_kepler_plot'], dpi=900)
    plt.close()


def log_radial_density(r_values, density, r_H):
    log_density = np.log10(density)
    dens_max = np.max(log_density)
    dens_max += 0.5
    r_max = np.max(r_values)
    plt.plot(r_values, log_density, c='black', linewidth=3)
    plt.axis([r_H, r_max, -5, dens_max])
    lx = plt.xlabel("$r$", fontsize=22)
    ly = plt.ylabel("$\log_{10} \/ \\rho$", fontsize=22)
    plt.savefig(PATHS['log_radial_dens_plot'], dpi=900)
    plt.close()


# def peri_densities():
#     r_H = np.loadtxt(PATHS['raw_intrinsic'])[0]
#     peri_r_center = np.loadtxt(PATHS['raw_peri_physical'])[7]
#     r_hor_element_array, z_hor_element_array = np.loadtxt(PATHS['peri_horizon'], unpack=True)
#     x_array, y_array, heightArray = np.loadtxt(PATHS['matter_total_energy_dens_peri'], unpack=True)  # FOTRAN output
#     x_array_bis, y_array_bis, heightArray_bis = np.loadtxt(PATHS['field_total_energy_density_peri'], unpack=True)  # FORTRAN output

#     x_max = peri_r_center * 2.5
#     y_max = x_max

#     numIndexes = 4000
#     xi = np.linspace(np.min(x_array), np.max(x_array),numIndexes)
#     yi = np.linspace(np.min(y_array), np.max(y_array),numIndexes)
#     xi_bis = np.linspace(np.min(x_array_bis), np.max(x_array_bis),numIndexes)
#     yi_bis = np.linspace(np.min(y_array_bis), np.max(y_array_bis),numIndexes)

#     xi, yi = np.mgrid[
#         np.min(x_array):np.max(x_array):4000j,
#         np.min(y_array):np.max(y_array):4000j
#     ]
#     xi_bis, yi_bis = np.mgrid[
#         np.min(x_array_bis):np.max(x_array_bis):4000j,
#         np.min(y_array_bis):np.max(y_array_bis):4000j
#     ]

#     DEM = sp.interpolate.griddata(
#         (x_array, y_array),
#         heightArray,
#         (xi, yi),
#         method='cubic'
#     )
#     DEM_bis = sp.interpolate.griddata(
#         (x_array_bis, y_array_bis),
#         heightArray_bis,
#         (xi_bis, yi_bis),
#         method='cubic'
#     )

#     z_min = np.min(heightArray)
#     z_max = np.max(heightArray)
#     z_min_bis = np.min(heightArray_bis)
#     z_max_bis = np.max(heightArray_bis)

#     level0 = z_max / 10
#     level1 = z_max / 5
#     level2 = z_max / 3
#     level3 = z_max / 2
#     level4 = z_max / 1.1
#     levels = [level0, level1, level2, level3, level4]

#     level0_bis = z_max_bis / 10
#     level1_bis = z_max_bis / 5
#     level2_bis = z_max_bis / 3
#     level3_bis = z_max_bis / 2
#     level4_bis = z_max_bis / 1.1
#     levels_bis = [level0_bis, level1_bis, level2_bis, level3_bis, level4_bis]

#     circle1 = plt.Circle((0, 0), r_H, color='black')
#     circle2 = plt.Circle((0, 0), r_H, color='black')

#     horizon_x = np.linspace(0, r_hor_element_array[-1], num=100, endpoint=True)
#     horizon_y = sp.interpolate.interp1d(r_hor_element_array, z_hor_element_array, kind='cubic')

#     plt.close('all')

#     xi = np.linspace(np.min(x_array), np.max(x_array),numIndexes)
#     yi = np.linspace(np.min(y_array), np.max(y_array),numIndexes)
#     xi_bis = np.linspace(np.min(x_array_bis), np.max(x_array_bis),numIndexes)
#     yi_bis = np.linspace(np.min(y_array_bis), np.max(y_array_bis),numIndexes)

#     f, (ax1, ax2) = plt.subplots(2, sharex=True, figsize=(16,32.1))

#     a1 = ax1.imshow(
#         DEM.transpose(),
#         cmap='RdBu',
#         vmin=np.min(heightArray),
#         vmax=np.max(heightArray),
#         extent=[np.min(x_array), np.max(x_array), np.min(y_array), np.max(y_array)],
#         interpolation='nearest',
#         origin='lower'
#     )
#     ax1.contour(xi, yi, DEM.transpose(), levels, linewidths=0.5, colors='k')
#     ax1.fill_between(horizon_x, horizon_y(horizon_x), 0, color='black')
#     cbaxes1 = f.add_axes([0.92, 0.51, 0.03, 0.36])
#     cbaxes2 = f.add_axes([0.92, 0.12, 0.03, 0.36]) 
#     cb_1 = plt.colorbar(a1, cax=cbaxes1)
#     cb_1.ax.tick_params(labelsize=25)
#     a2 = ax2.imshow(
#         DEM_bis.transpose(),
#         cmap='jet',
#         vmin=np.min(heightArray_bis),
#         vmax=np.max(heightArray_bis),
#         extent=[np.min(x_array_bis), np.max(x_array_bis), np.min(y_array_bis), np.max(y_array_bis)],
#         interpolation='nearest',
#         origin='lower'
#     )
#     ax2.contour(xi_bis, yi_bis, DEM_bis.transpose(), levels_bis, linewidths=0.5, colors='k')
#     ax2.fill_between(horizon_x, -horizon_y(horizon_x), 0, color='black')
#     cb_2 = plt.colorbar(a2, cax=cbaxes2)
#     cb_2.ax.tick_params(labelsize=25)
#     lx = ax2.set_xlabel("$r$ sin $\\theta$", fontsize=40)
#     ax1.axis([0, x_max, 0, x_max])
#     ax2.axis([0, y_max, -y_max, 0])
#     ax1.set_ylim([0, y_max])
#     ax1.set_xlim([0, x_max])
#     ax2.set_xlim([0, x_max])
#     ax2.set_ylim([-y_max,0])
#     f.subplots_adjust(hspace=0)
#     ax1.add_artist(circle1)
#     ax2.add_artist(circle2)
#     ax1.tick_params(axis='both', labelsize=25, pad=10)
#     ax2.tick_params(axis='both', labelsize=25, pad=10)
#     f.text(
#         0.04,
#         0.5,
#         "$r$ cos $\\theta$",
#         ha='center',
#         va='center',
#         rotation='vertical',
#         fontsize=40
#     )
#     plt.savefig(PATHS['total_peri_dens_plot'], bbox_inches='tight',  pad_inches=0.7)
#     plt.close()


# def peri_density_phy():
#     peri_r_center = np.loadtxt(PATHS['raw_peri_physical'])[7]
#     r_hor_element_array, z_hor_element_array = np.loadtxt(PATHS['peri_horizon'], unpack=True)
#     x_array, y_array, heightArray = np.loadtxt(PATHS['peri_density'], unpack=True)  # FORTRAN output
#     x_array_bis, y_array_bis, heightArray_bis = np.loadtxt(PATHS['peri_phi_distr'], unpack=True)  # FORTRAN output

#     x_max = peri_r_center * 2.5
#     y_max = x_max
#     numIndexes = 4000

#     xi, yi = np.mgrid[
#         np.min(x_array):np.max(x_array):4000j,
#         np.min(y_array):np.max(y_array):4000j
#     ]
#     xi_bis, yi_bis = np.mgrid[
#         np.min(x_array_bis):2*x_max:4000j,
#         -2*x_max:np.max(y_array_bis):4000j
#     ]

#     DEM = sp.interpolate.griddata((x_array, y_array), heightArray, (xi, yi), method='cubic')
#     DEM_bis = sp.interpolate.griddata(
#         (x_array_bis, y_array_bis),
#         heightArray_bis,
#         (xi_bis, yi_bis),
#         method='cubic'
#     )

#     z_min = np.min(heightArray)
#     z_max = np.max(heightArray)
#     z_min_bis = np.min(heightArray_bis)
#     z_max_bis = np.max(heightArray_bis)

#     level0 = z_max / 10
#     level1 = z_max / 5
#     level2 = z_max / 3
#     level3 = z_max / 2
#     level4 = z_max / 1.1
#     levels = [level0, level1, level2, level3, level4]

#     level0_bis = z_max_bis / 10
#     level1_bis = z_max_bis / 5
#     level2_bis = z_max_bis / 3
#     level3_bis = z_max_bis / 2
#     level4_bis = z_max_bis / 1.1
#     levels_bis = [level0_bis, level1_bis, level2_bis, level3_bis, level4_bis]

#     horizon_x = np.linspace(0, r_hor_element_array[-1], num=100, endpoint=True)
#     horizon_y = sp.interpolate.interp1d(r_hor_element_array, z_hor_element_array, kind='cubic')

#     plt.close('all')

#     xi = np.linspace(np.min(x_array), np.max(x_array),numIndexes)
#     yi = np.linspace(np.min(y_array), np.max(y_array),numIndexes)
#     xi_bis = np.linspace(np.min(x_array_bis), 2*x_max,numIndexes)
#     yi_bis = np.linspace(-2*x_max, np.max(y_array_bis),numIndexes)

#     f, (ax1, ax2) = plt.subplots(2, sharex=True, figsize=(16,32.1))

#     a1 = ax1.imshow(
#         DEM.transpose(),
#         cmap='RdBu',
#         vmin=np.min(heightArray),
#         vmax=np.max(heightArray),
#         extent=[np.min(x_array), np.max(x_array), np.min(y_array), np.max(y_array)],
#         interpolation='nearest',
#         origin='lower'
#     )
#     ax1.contour(xi, yi, DEM.transpose(), levels, linewidths=0.5, colors='k')
#     ax1.fill_between(horizon_x, horizon_y(horizon_x), 0, color='black')
#     cbaxes1 = f.add_axes([0.92, 0.51, 0.03, 0.36])
#     cbaxes2 = f.add_axes([0.92, 0.12, 0.03, 0.36]) 
#     cb_1 = plt.colorbar(a1, cax=cbaxes1)
#     cb_1.ax.tick_params(labelsize=25)
#     a2 = ax2.imshow(
#         DEM_bis.transpose(),
#         cmap='jet',
#         vmin=np.min(heightArray_bis),
#         vmax=np.max(heightArray_bis),
#         extent=[np.min(x_array_bis), 2*x_max, -2*x_max, np.max(y_array_bis)],
#         interpolation='nearest',
#         origin='lower'
#     )
#     ax2.contour(xi_bis, yi_bis, DEM_bis.transpose(), levels_bis, linewidths=0.5, colors='k')
#     ax2.fill_between(horizon_x, -horizon_y(horizon_x), 0, color='black')
#     cb_2 = plt.colorbar(a2, cax=cbaxes2)
#     cb_2.ax.tick_params(labelsize=25)
#     lx = ax2.set_xlabel("$r$ sin $\\theta$", fontsize=40)
#     ax1.axis([0, x_max, 0, x_max])
#     ax2.axis([0, x_max, -x_max, 0])
#     ax1.set_ylim([0, x_max])
#     ax1.set_xlim([0, x_max])
#     ax2.set_xlim([0, x_max])
#     ax2.set_ylim([-x_max,0])
#     f.subplots_adjust(hspace=0)
#     ax1.tick_params(axis='both', labelsize=25, pad=10)
#     ax2.tick_params(axis='both', labelsize=25, pad=10)
#     f.text(
#         0.04,
#         0.5,
#         "$r$ cos $\\theta$",
#         ha='center',
#         va='center',
#         rotation='vertical',
#         fontsize=40
#     )
#     plt.savefig(PATHS['peri_density_phi'], bbox_inches='tight', pad_inches=0.7)
#     plt.close()


# def peri_total_ang_mom_density():
#     peri_r_center = np.loadtxt(PATHS['raw_peri_physical'])[7]
#     r_hor_element_array, z_hor_element_array = np.loadtxt(PATHS['peri_horizon'], unpack=True)
#     x_array, y_array, heightArray = np.loadtxt(PATHS['matter_total_ang_mom_dens_peri'], unpack=True)  # FORTRAN output

#     peri_r_max = peri_r_center * 2.5
#     x_max = peri_r_max
#     y_max = x_max

#     numIndexes = 4000
#     xi = np.linspace(np.min(x_array), np.max(x_array),numIndexes)
#     yi = np.linspace(np.min(y_array), np.max(y_array),numIndexes)

#     xi, yi = np.mgrid[
#         np.min(x_array):np.max(x_array):4000j,
#         np.min(y_array):np.max(y_array):4000j
#     ]

#     DEM = sp.interpolate.griddata((x_array, y_array), heightArray, (xi, yi), method='cubic')

#     z_min = np.min(heightArray)
#     z_max = np.max(heightArray)

#     level0 = z_max / 10
#     level1 = z_max / 5
#     level2 = z_max / 3
#     level3 = z_max / 2
#     level4 = z_max / 1.1
#     levels = [level0, level1, level2, level3, level4]

#     xi = np.linspace(np.min(x_array), np.max(x_array),numIndexes)
#     yi = np.linspace(np.min(y_array), np.max(y_array),numIndexes)

#     horizon_x = np.linspace(0, r_hor_element_array[-1], num=100, endpoint=True)
#     horizon_y = sp.interpolate.interp1d(r_hor_element_array, z_hor_element_array, kind='cubic')

#     plt.figure(figsize=(13,13))
#     plt.contour(xi, yi, DEM.transpose(), levels, linewidths=0.5, colors='k')
#     plt.imshow(
#         DEM.transpose(),
#         cmap='RdBu',
#         vmin=np.min(heightArray),
#         vmax=np.max(heightArray),
#         extent=[np.min(x_array), np.max(x_array), np.min(y_array), np.max(y_array)],
#         interpolation='nearest',
#         origin='lower'
#     )
#     cb = plt.colorbar(fraction=0.046, pad=0.04)
#     cb.ax.tick_params(labelsize=25)
#     plt.plot(horizon_x, horizon_y(horizon_x), c='black', linewidth=0.1)
#     plt.fill_between(horizon_x, horizon_y(horizon_x), 0, color='black')
#     plt.ylim([0,x_max])
#     plt.xlim([0,x_max])
#     plt.tick_params(labelsize=35, pad=12)
#     lx = plt.xlabel("$R$ sin $\\theta$", fontsize=40)
#     ly = plt.ylabel("$R$ cos $\\theta$", fontsize=40)
#     plt.savefig(PATHS['matter_total_ang_mom_dens_peri_plot'])
#     plt.close()


# def peri_total_energy_density():
#     peri_r_center = np.loadtxt(PATHS['raw_peri_physical'])[7]
#     r_hor_element_array, z_hor_element_array = np.loadtxt(PATHS['peri_horizon'], unpack=True)
#     x_array, y_array, heightArray = np.loadtxt(PATHS['matter_total_energy_dens_peri'], unpack=True)  # FOTRAN output

#     peri_r_max = peri_r_center * 2.5
#     x_max = peri_r_max
#     y_max = x_max

#     numIndexes = 4000
#     xi = np.linspace(np.min(x_array), np.max(x_array),numIndexes)
#     yi = np.linspace(np.min(y_array), np.max(y_array),numIndexes)
#     xi, yi = np.mgrid[
#         np.min(x_array):np.max(x_array):4000j,
#         np.min(y_array):np.max(y_array):4000j
#     ]

#     DEM = sp.interpolate.griddata((x_array, y_array), heightArray, (xi, yi), method='cubic')

#     z_min = np.min(heightArray)
#     z_max = np.max(heightArray)

#     level0 = z_max / 10
#     level1 = z_max / 5
#     level2 = z_max / 3
#     level3 = z_max / 2
#     level4 = z_max / 1.1
#     levels = [level0, level1, level2, level3, level4]

#     xi = np.linspace(np.min(x_array), np.max(x_array),numIndexes)
#     yi = np.linspace(np.min(y_array), np.max(y_array),numIndexes)

#     horizon_x = np.linspace(0, r_hor_element_array[-1], num=100, endpoint=True)
#     horizon_y = sp.interpolate.interp1d(r_hor_element_array, z_hor_element_array, kind='cubic')

#     plt.figure(figsize=(13,13))
#     plt.contour(xi, yi, DEM.transpose(), levels, linewidths=0.5, colors='k')
#     plt.imshow(
#         DEM.transpose(),
#         cmap='RdBu',
#         vmin=np.min(heightArray),
#         vmax=np.max(heightArray),
#         extent=[np.min(x_array), np.max(x_array), np.min(y_array), np.max(y_array)],
#         interpolation='nearest',
#         origin='lower'
#     )
#     cb = plt.colorbar(fraction=0.046, pad=0.04)
#     cb.ax.tick_params(labelsize=25)
#     plt.plot(horizon_x, horizon_y(horizon_x), c='black', linewidth=0.1)
#     plt.fill_between(horizon_x, horizon_y(horizon_x), 0, color='black')
#     plt.ylim([0,x_max])
#     plt.xlim([0,x_max])
#     plt.tick_params(labelsize=35, pad=12)
#     lx = plt.xlabel("$R$ sin $\\theta$", fontsize=40)
#     ly = plt.ylabel("$R$ cos $\\theta$", fontsize=40)
#     plt.savefig(PATHS['matter_total_energy_dens_peri_plot'])
#     plt.close()


def radial_potential(radial_pot, pot_cusp, r_H):
    radial_pot_array, potential_array = radial_pot
    r_center = pot_cusp['r_center']
    W_cusp = pot_cusp['W_cusp']
    W_c = pot_cusp['W_c']

    if W_cusp > 0:
        y_max = W_cusp * 1.1
    else:
        y_max = 0
    r_max = 2.5 * r_center
    y_min = 1.1 * W_c

    plt.plot(radial_pot_array, potential_array, c='black', linewidth=1)
    plt.axis([r_H, r_max, y_min, y_max])
    lx = plt.xlabel("$r$", fontsize=22)
    ly = plt.ylabel("$W_{\\rm{eq}}$", fontsize=22)
    plt.savefig(PATHS['radial_pot_plot'], dpi=900)


def total_ang_mom_density(x_array, y_array, heightArray, r_center, r_H):
    x_max = r_center * 2.5
    y_max = x_max
    numIndexes = 4000

    xi = np.linspace(np.min(x_array), np.max(x_array),numIndexes)
    yi = np.linspace(np.min(y_array), np.max(y_array),numIndexes)
    xi, yi = np.mgrid[
        np.min(x_array):np.max(x_array):4000j, 
        np.min(y_array):np.max(y_array):4000j
    ]

    DEM = sp.interpolate.griddata((x_array, y_array), heightArray, (xi, yi), method='cubic')

    z_min = np.min(heightArray)
    z_max = np.max(heightArray)

    level0 = z_max / 10
    level1 = z_max / 5
    level2 = z_max / 3
    level3 = z_max / 2
    level4 = z_max / 1.1
    levels = [level0, level1, level2, level3, level4]

    xi = np.linspace(np.min(x_array), np.max(x_array),numIndexes)
    yi = np.linspace(np.min(y_array), np.max(y_array),numIndexes)

    plt.figure(figsize=(13,11.5))
    plt.contour(xi, yi, DEM.transpose(), levels, linewidths=0.5, colors='k')
    plt.imshow(
        DEM.transpose(),
        cmap='RdBu',
        vmin=np.min(heightArray),
        vmax=np.max(heightArray),
        extent=[np.min(x_array), np.max(x_array), np.min(y_array), np.max(y_array)],
        interpolation='nearest',
        origin='lower'
    )
    cb = plt.colorbar(fraction=0.046, pad=0.04)
    cb.ax.tick_params(labelsize=25)
    circle2 = plt.Circle((0, 0), r_H, color='black')
    fig = plt.gcf()
    ax = fig.gca()
    ax.add_artist(circle2)
    plt.ylim([0,x_max])
    plt.xlim([0,x_max])
    plt.tick_params(labelsize=35, pad=12)
    lx = plt.xlabel("$r$ sin $\\theta$", fontsize=40)
    ly = plt.ylabel("$r$ cos $\\theta$", fontsize=40)
    plt.savefig(PATHS['matter_total_ang_mom_dens_plot'])
    plt.close()


def total_energy_density(x_array, y_array, heightArray, r_center, r_H):
    x_max = r_center * 2.5
    y_max = x_max
    numIndexes = 4000

    xi = np.linspace(np.min(x_array), np.max(x_array),numIndexes)
    yi = np.linspace(np.min(y_array), np.max(y_array),numIndexes)
    xi, yi = np.mgrid[
        np.min(x_array):np.max(x_array):4000j,
        np.min(y_array):np.max(y_array):4000j
    ]

    DEM = sp.interpolate.griddata((x_array, y_array), heightArray, (xi, yi), method='cubic')

    z_min = np.min(heightArray)
    z_max = np.max(heightArray)

    level0 = z_max / 10
    level1 = z_max / 5
    level2 = z_max / 3
    level3 = z_max / 2
    level4 = z_max / 1.1
    levels = [level0, level1, level2, level3, level4]

    xi = np.linspace(np.min(x_array), np.max(x_array),numIndexes)
    yi = np.linspace(np.min(y_array), np.max(y_array),numIndexes)

    plt.figure(figsize=(13,11.5))
    plt.contour(xi, yi, DEM.transpose(), levels, linewidths=0.5, colors='k')
    plt.imshow(
        DEM.transpose(),
        cmap='RdBu',
        vmin=np.min(heightArray),
        vmax=np.max(heightArray),
        extent=[np.min(x_array), np.max(x_array), np.min(y_array), np.max(y_array)],
        interpolation='nearest',
        origin='lower'
    )
    cb = plt.colorbar(fraction=0.046, pad=0.04)
    cb.ax.tick_params(labelsize=25)
    circle2 = plt.Circle((0, 0), r_H, color='black')
    fig = plt.gcf()
    ax = fig.gca()
    ax.add_artist(circle2)
    plt.ylim([0,x_max])
    plt.xlim([0,x_max])
    plt.tick_params(labelsize=35, pad=12)
    lx = plt.xlabel("$r$ sin $\\theta$", fontsize=40)
    ly = plt.ylabel("$r$ cos $\\theta$", fontsize=40)
    plt.savefig(PATHS['matter_total_energy_dens_plot'])
    plt.close()


def von_zeipel(r_center, r_array, theta_array, r0_array, r_H):
    heightArray = r0_array
    x_array = r_array * np.sin(theta_array)
    y_array = r_array * np.cos(theta_array)

    x_max = r_center * 2.5
    y_max = x_max
    numIndexes = 4000

    xi = np.linspace(np.min(x_array), np.max(x_array), numIndexes)
    yi = np.linspace(np.min(y_array), np.max(y_array), numIndexes)
    xi, yi = np.mgrid[
        np.min(x_array):np.max(x_array):4000j,
        np.min(y_array):np.max(y_array):4000j
    ]

    DEM = sp.interpolate.griddata((x_array, y_array), heightArray, (xi, yi), method='cubic')

    z_min = np.min(heightArray)
    z_max = np.max(heightArray)

    level0 = z_max / 10
    level1 = z_max / 5
    level2 = z_max / 3
    level3 = z_max / 2
    level4 = z_max / 1.1
    levels = [level0, level1, level2, level3, level4]

    xi = np.linspace(np.min(x_array), np.max(x_array), numIndexes)
    yi = np.linspace(np.min(y_array), np.max(y_array), numIndexes)

    plt.figure(figsize=(13,11.5))
    plt.contour(xi, yi, DEM, levels, linewidths=0.5, colors='k')
    plt.imshow(
        DEM.transpose(),
        cmap='RdBu',
        vmin=np.min(heightArray),
        vmax=np.max(heightArray),
        extent=[np.min(x_array), np.max(x_array), np.min(y_array), np.max(y_array)],
        interpolation='nearest',
        origin='lower'
    )
    cb = plt.colorbar(fraction=0.046, pad=0.04)
    cb.ax.tick_params(labelsize=25)
    circle2 = plt.Circle((0, 0), r_H, color='black')
    fig = plt.gcf()
    ax = fig.gca()
    ax.add_artist(circle2)
    plt.ylim([0,x_max])
    plt.xlim([0,x_max])
    plt.tick_params(labelsize=35, pad=12)
    lx = plt.xlabel("$r$ sin $\\theta$", fontsize=40)
    ly = plt.ylabel("$r$ cos $\\theta$", fontsize=40)
    plt.savefig(PATHS['new_angular_momentum_plot'])
    plt.close()


# def peri_rho_contour():
#     peri_r_center = np.loadtxt(PATHS['raw_peri_physical'])[7]
#     r_hor_element_array, z_hor_element_array = np.loadtxt(PATHS['peri_horizon'], unpack=True)
#     x_array, y_array, heightArray = np.loadtxt(PATHS['peri_density'], unpack=True)  # FORTRAN output
#     # FIX: Ara plot_labels és model_graph en launcher.py
#     with open(PATHS['model_for_graphs'], 'r') as jsonFile:
#         plot_labels = json.load(jsonFile)

#     model_label = str(plot_labels["model"])
#     submodel_label = float(plot_labels["magnetisation"])
#     if submodel_label.is_integer():
#         submodel_label = int(submodel_label)

#     submodel_label = "$\\beta_{\mathrm{m_c}}$ = $10^{" + str(submodel_label) + "}$"

#     peri_r_max = peri_r_center * 2.5
#     x_max = peri_r_max
#     y_max = x_max
#     numIndexes = 4000

#     xi = np.linspace(np.min(x_array), np.max(x_array),numIndexes)
#     yi = np.linspace(np.min(y_array), np.max(y_array),numIndexes)
#     xi, yi = np.mgrid[
#         np.min(x_array):np.max(x_array):4000j,
#         np.min(y_array):np.max(y_array):4000j
#     ]

#     DEM = sp.interpolate.griddata((x_array, y_array), heightArray, (xi, yi), method='cubic')

#     z_min = np.min(heightArray)
#     z_max = np.max(heightArray)

#     level0 = z_max / 10
#     level1 = z_max / 5
#     level2 = z_max / 3
#     level3 = z_max / 2
#     level4 = z_max / 1.1
#     levels = [level0, level1, level2, level3, level4]

#     xi = np.linspace(np.min(x_array), np.max(x_array),numIndexes)
#     yi = np.linspace(np.min(y_array), np.max(y_array),numIndexes)

#     horizon_x = np.linspace(0, r_hor_element_array[-1], num=100, endpoint=True)
#     horizon_y = sp.interpolate.interp1d(r_hor_element_array, z_hor_element_array, kind='cubic')

#     plt.figure(figsize=(13,13))
#     plt.contour(xi, yi, DEM.transpose(), levels, linewidths=0.5, colors='k')
#     plt.imshow(
#         DEM.transpose(),
#         cmap='RdBu',
#         vmin=np.min(heightArray),
#         vmax=np.max(heightArray),
#         extent=[np.min(x_array), np.max(x_array), np.min(y_array), np.max(y_array)],
#         interpolation='nearest',
#         origin='lower'
#     )
#     cb = plt.colorbar(fraction=0.046, pad=0.04)
#     cb.ax.tick_params(labelsize=25)
#     plt.plot(horizon_x, horizon_y(horizon_x), c='black', linewidth=0.1)
#     fig = plt.gcf()
#     ax = fig.gca()
#     plt.fill_between(horizon_x, horizon_y(horizon_x), 0, color='black')
#     plt.ylim([0,x_max])
#     plt.xlim([0,x_max])
#     plt.tick_params(labelsize=35, pad=12)
#     lx = plt.xlabel("$R$ sin $\\theta$", fontsize=40)
#     ly = plt.ylabel("$R$ cos $\\theta$", fontsize=40)
#     plt.text(
#         0.02,
#         0.96,
#         model_label,
#         horizontalalignment='left',
#         verticalalignment='center',
#         transform=ax.transAxes,
#         fontsize=27,
#         fontname='Times New Roman'
#     )
#     plt.text(
#         0.02,
#         0.91,
#         submodel_label,
#         horizontalalignment='left',
#         verticalalignment='center',
#         transform=ax.transAxes,
#         fontsize=27,
#         fontname='Times New Roman',
#         fontstyle='italic'
#     )
#     plt.savefig(PATHS['peri_density_plot'])
#     plt.close()


def angular_velocity(x_array, y_array, heightArray, r_horizon_array,
        z_horizon_array, peri_r_center):
    peri_r_max = peri_r_center * 2.5
    x_max = peri_r_max
    y_max = x_max
    numIndexes = 4000

    xi = np.linspace(np.min(x_array), np.max(x_array), numIndexes)
    yi = np.linspace(np.min(y_array), np.max(y_array), numIndexes)
    xi, yi = np.mgrid[
        np.min(x_array):np.max(x_array):4000j,
        np.min(y_array):np.max(y_array):4000j
    ]

    DEM = sp.interpolate.griddata((x_array, y_array), heightArray, (xi, yi), method='cubic')

    z_min = np.min(heightArray)
    z_max = np.max(heightArray)

    level0 = z_max / 10
    level1 = z_max / 5
    level2 = z_max / 3
    level3 = z_max / 2
    level4 = z_max / 1.1
    levels = [level0, level1, level2, level3, level4]

    xi = np.linspace(np.min(x_array), np.max(x_array),numIndexes)
    yi = np.linspace(np.min(y_array), np.max(y_array),numIndexes)

    horizon_x = np.linspace(0, r_horizon_array[-1], num=100, endpoint=True)
    horizon_y = sp.interpolate.interp1d(r_horizon_array, z_horizon_array, kind='cubic')

    plt.figure(figsize=(13,13))
    plt.contour(xi, yi, DEM.transpose(), levels, linewidths=0.5, colors='k')
    plt.imshow(
        DEM.transpose(),
        cmap='RdBu',
        vmin=np.min(heightArray),
        vmax=np.max(heightArray),
        extent=[np.min(x_array), np.max(x_array), np.min(y_array), np.max(y_array)],
        interpolation='nearest',
        origin='lower'
    )
    cb = plt.colorbar(fraction=0.046, pad=0.04)
    cb.ax.tick_params(labelsize=25)
    plt.plot(horizon_x, horizon_y(horizon_x), c='black', linewidth=0.1)
    plt.fill_between(horizon_x, horizon_y(horizon_x), 0, color='black')
    plt.ylim([0,x_max])
    plt.xlim([0,x_max])
    plt.tick_params(labelsize=35, pad=12)
    lx = plt.xlabel("$R$ sin $\\theta$", fontsize=40)
    ly = plt.ylabel("$R$ cos $\\theta$", fontsize=40)
    plt.savefig(PATHS['ang_vel_dist_plot'])
    plt.close()


# def peri_radial_density():
#     peri_r_h, peri_r_center = np.loadtxt(PATHS['raw_peri_physical'])[[0,7]]
#     r_values, density = np.loadtxt(PATHS['peri_radial_dens'])  # FOTRAN output

#     dens_max = np.max(density)
#     dens_max += 0.05 * dens_max
#     r_max = peri_r_center * 2.5
#     plt.plot(r_values, density, c='black', linewidth=3)
#     plt.axis([peri_r_h, r_max, 0, dens_max])
#     lx = plt.xlabel("$R$", fontsize=22)
#     ly = plt.ylabel("$\\rho$", fontsize=22)
#     plt.savefig(PATHS['peri_radial_dens_plot'], dpi=900)
#     plt.close()


# def peri_radial_mag_pressure():
#     peri_r_h, peri_r_center = np.loadtxt(PATHS['raw_peri_physical'])[[0,7]]
#     r_values, mag_pressure = np.loadtxt(PATHS['peri_radial_mag_pressure'], unpack=True)  # FOTRAN output

#     mag_press_max = np.max(mag_pressure)
#     mag_press_max += 0.05 * mag_press_max
#     r_max = peri_r_center * 2.5
#     plt.plot(r_values, mag_pressure, c='black', linewidth=3)
#     plt.axis([peri_r_h, r_max, 0, mag_press_max])
#     lx = plt.xlabel("$R$", fontsize=22)
#     ly = plt.ylabel("$p_{m}$", fontsize=22)
#     plt.savefig(PATHS['peri_radial_mag_pressure_plot'], dpi=900)
#     plt.close()


# def peri_radial_pressure():
#     peri_r_h, peri_r_center = np.loadtxt(PATHS['raw_peri_physical'])[[0,7]]
#     r_values, pressure = np.loadtxt(PATHS['peri_radial_pressure'], unpack=True)  # FOTRAN output

#     press_max = np.max(pressure)
#     press_max += 0.05 * press_max
#     r_max = peri_r_center * 2.5
#     plt.plot(r_values, pressure, c='black', linewidth=3)
#     plt.axis([peri_r_h, r_max, 0, press_max])
#     lx = plt.xlabel("$R$", fontsize=22)
#     ly = plt.ylabel("$p$", fontsize=22)
#     plt.savefig(PATHS['peri_radial_pressure_plot'], dpi=900)
#     plt.close()


# def peri_radial_total_pressure():
#     peri_r_h, peri_r_center = np.loadtxt(PATHS['raw_peri_physical'])[[0,7]]
#     r_values, total_pressure = np.loadtxt(PATHS['peri_radial_total_pressure'], unpack=True)  # FOTRAN output
    
#     total_press_max = np.max(total_pressure)
#     total_press_max += 0.05 * total_press_max
#     r_max = peri_r_center * 2.5
#     plt.plot(r_values, total_pressure, c='black', linewidth=3)
#     plt.axis([peri_r_h, r_max, 0, total_press_max])
#     lx = plt.xlabel("$R$", fontsize=22)
#     ly = plt.ylabel("$p_{t}$", fontsize=22)
#     plt.savefig(PATHS['peri_radial_total_pressure_plot'], dpi=900)
#     plt.close()


def radial_density(r_array, density, r_center, r_H):
    dens_max = np.max(density)
    dens_max += 0.05 * dens_max
    r_max = r_center * 2.5
    plt.plot(r_array, density, c='black', linewidth=3)
    plt.axis([r_H, r_max, 0, dens_max])
    lx = plt.xlabel("$r$", fontsize=22)
    ly = plt.ylabel("$\\rho$", fontsize=22)
    plt.savefig(PATHS['radial_density_plot'], dpi=900)
    plt.close()


def radial_mag_pressure(r_array, mag_pressure, r_center, r_H):    
    mag_press_max = np.max(mag_pressure)
    mag_press_max += 0.05 * mag_press_max
    r_max = r_center * 2.5
    plt.plot(r_array, mag_pressure, c='black', linewidth=3)
    plt.axis([r_H, r_max, 0, mag_press_max])
    lx = plt.xlabel("$r$", fontsize=22)
    ly = plt.ylabel("$p_{m}$", fontsize=22)
    plt.savefig(PATHS['radial_mag_pressure_plot'], dpi=900)
    plt.close()


def radial_pressure(r_array, pressure, r_center, r_H):
    press_max = np.max(pressure)
    press_max = np.max(pressure)
    press_max += 0.05 * press_max
    r_max = r_center * 2.5
    plt.plot(r_array, pressure, c='black', linewidth=3)
    plt.axis([r_H, r_max, 0, press_max])
    lx = plt.xlabel("$r$", fontsize=22)
    ly = plt.ylabel("$p$", fontsize=22)
    plt.savefig(PATHS['radial_pressure_plot'], dpi=900)
    plt.close()


def radial_total_pressure(r_array, total_pressure, r_center, r_H):
    total_press_max = np.max(total_pressure)
    total_press_max += 0.05 * total_press_max
    r_max = r_center * 2.5
    plt.plot(r_array, total_pressure, c='black', linewidth=3)
    plt.axis([r_H, r_max, 0, total_press_max])
    lx = plt.xlabel("$r$", fontsize=22)
    ly = plt.ylabel("$p_{t}$", fontsize=22)
    plt.savefig(PATHS['radial_total_pressure_plot'], dpi=900)
    plt.close()


def rho_contour_plot(x_array, y_array, heightArray, r_center, r_H, a_star, magnetisation):
    model_label = "$a = " + str(a_star) + "$"
    submodel_label = float(magnetisation)
    if submodel_label.is_integer():
        submodel_label = int(submodel_label)
    submodel_label = f"$\\beta_{{\mathrm{{m_c}}}}$ = $10^{{{submodel_label}}}$"

    x_max = r_center * 2.5
    y_max = x_max
    numIndexes = 4000

    xi = np.linspace(np.min(x_array), np.max(x_array),numIndexes)
    yi = np.linspace(np.min(y_array), np.max(y_array),numIndexes)
    xi, yi = np.mgrid[
        np.min(x_array):np.max(x_array):4000j,
        np.min(y_array):np.max(y_array):4000j
    ]

    DEM = sp.interpolate.griddata((x_array, y_array), heightArray, (xi, yi), method='cubic')

    z_min = np.min(heightArray)
    z_max = np.max(heightArray)

    level0 = z_max / 10
    level1 = z_max / 5
    level2 = z_max / 3
    level3 = z_max / 2
    level4 = z_max / 1.1
    levels = [level0, level1, level2, level3, level4]

    xi = np.linspace(np.min(x_array), np.max(x_array),numIndexes)
    yi = np.linspace(np.min(y_array), np.max(y_array),numIndexes)

    figures, axes = plt.subplots(figsize=(13,11.5))
    plt.contour(xi, yi, DEM.transpose(), levels, linewidths=0.5, colors='k')
    plt.imshow(
        DEM.transpose(),
        cmap='RdBu',
        vmin=np.min(heightArray),
        vmax=np.max(heightArray),
        extent=[np.min(x_array), np.max(x_array), np.min(y_array), np.max(y_array)],
        interpolation='nearest',
        origin='lower'
    )
    cb = plt.colorbar(fraction=0.046, pad=0.04)
    cb.ax.tick_params(labelsize=25)
    circle2 = plt.Circle((0, 0), r_H, color='black')
    fig = plt.gcf()
    ax = fig.gca()
    ax.add_artist(circle2)
    plt.ylim([0,x_max])
    plt.xlim([0,x_max])
    plt.tick_params(labelsize=35, pad=12)
    lx = plt.xlabel("$r$ sin $\\theta$", fontsize=40)
    ly = plt.ylabel("$r$ cos $\\theta$", fontsize=40)
    plt.text(
        0.02,
        0.96,
        model_label,
        horizontalalignment='left',
        verticalalignment='center',
        transform=ax.transAxes,
        fontsize=27,
        fontname='Times New Roman'
    )
    plt.text(
        0.02,
        0.91,
        submodel_label,
        horizontalalignment='left',
        verticalalignment='center',
        transform=ax.transAxes,
        fontsize=27,
        fontname='Times New Roman',
        fontstyle='italic'
    )
    plt.savefig(PATHS['density_plot'])
    plt.close()

def BL_rho_contour_plot(x_array, y_array, heightArray, r_center, r_H, a_star, magnetisation):
    model_label = "$a = " + str(a_star) + "$"
    submodel_label = float(magnetisation)
    if submodel_label.is_integer():
        submodel_label = int(submodel_label)
    submodel_label = f"$\\beta_{{\mathrm{{m_c}}}}$ = $10^{{{submodel_label}}}$"

    x_max = r_center * 2.5
    y_max = x_max
    numIndexes = 4000

    xi = np.linspace(np.min(x_array), np.max(x_array),numIndexes)
    yi = np.linspace(np.min(y_array), np.max(y_array),numIndexes)
    xi, yi = np.mgrid[
        np.min(x_array):np.max(x_array):4000j,
        np.min(y_array):np.max(y_array):4000j
    ]

    DEM = sp.interpolate.griddata((x_array, y_array), heightArray, (xi, yi), method='cubic')

    z_min = np.min(heightArray)
    z_max = np.max(heightArray)

    level0 = z_max / 10
    level1 = z_max / 5
    level2 = z_max / 3
    level3 = z_max / 2
    level4 = z_max / 1.1
    levels = [level0, level1, level2, level3, level4]

    xi = np.linspace(np.min(x_array), np.max(x_array),numIndexes)
    yi = np.linspace(np.min(y_array), np.max(y_array),numIndexes)

    figures, axes = plt.subplots(figsize=(13,11.5))
    plt.contour(xi, yi, DEM.transpose(), levels, linewidths=0.5, colors='k')
    plt.imshow(
        DEM.transpose(),
        cmap='RdBu',
        vmin=np.min(heightArray),
        vmax=np.max(heightArray),
        extent=[np.min(x_array), np.max(x_array), np.min(y_array), np.max(y_array)],
        interpolation='nearest',
        origin='lower'
    )
    cb = plt.colorbar(fraction=0.046, pad=0.04)
    cb.ax.tick_params(labelsize=25)
    circle2 = plt.Circle((0, 0), r_H, color='black')
    fig = plt.gcf()
    ax = fig.gca()
    ax.add_artist(circle2)
    plt.ylim([0,x_max])
    plt.xlim([0,x_max])
    plt.tick_params(labelsize=35, pad=12)
    lx = plt.xlabel("$r$ sin $\\theta$", fontsize=40)
    ly = plt.ylabel("$r$ cos $\\theta$", fontsize=40)
    plt.text(
        0.02,
        0.96,
        model_label,
        horizontalalignment='left',
        verticalalignment='center',
        transform=ax.transAxes,
        fontsize=27,
        fontname='Times New Roman'
    )
    plt.text(
        0.02,
        0.91,
        submodel_label,
        horizontalalignment='left',
        verticalalignment='center',
        transform=ax.transAxes,
        fontsize=27,
        fontname='Times New Roman',
        fontstyle='italic'
    )
    plt.savefig(PATHS['BL_density_plot'])
    plt.close()