import json
import pathlib
import shutil
import subprocess
import hashlib
import os
import shlex
import time

import numpy as np

from . import angular_momentum
from . import interpolators
from . import mass
from . import plotters
from . import spacetime_hair
from . import header_for_BHAC
from . import numerics
from . import validation
from .bhac_out_check import load_metric
from . import bhac_metric
from . import kerr_metric_input


with open(pathlib.Path('StatDisk/paths.json')) as f:
    PATHS = json.load(f)
for key, path in PATHS.items():
    PATHS[key] = pathlib.Path(path)

DISK_OUTPUT_FIELDS = (
    'p_c', 'mag_p_c', 'r_H', 'l_k_H', 'l_k_ADM', 'rho_c', 'gamma', 'q',
    'mag_beta_c', 'r_int', 'r_int_max', 'r_center', 'h_c', 'epsilon_c',
    'peri_r_center', 'peri_r_init', 'W_int', 'W_int_max', 'W_center', 'l_0',
    'alpha', 'new_sub_or_super_l0_lmb', 'a', 'a_star', 'a_star_H',
)


def _compute_model(submodel_name):
    started_ns = time.time_ns()
    mass.MASS_DIAGNOSTICS.clear()
    with open(PATHS['launch_params']) as jsonFile:
        launcher_cfg = json.load(jsonFile)
    with open(PATHS['disk_model']) as jsonFile:
        model_cfg = json.load(jsonFile)
    _validate_model_parameters(model_cfg)
    numerical_controls = numerics.controls(model_cfg)
    _validate_launcher_options(launcher_cfg, model_cfg)
    metric_input = kerr_metric_input.prepare(PATHS, launcher_cfg, _build_fortran)
    _check_input_files()

    print("Loading parameters")

    # Metric parameters
    metpars = {
        key: val for key, val in
        zip(
            ['r_H', 'W_H', 'M_H', 'J_H', 'M_ADM', 'J_ADM', 'M_SF', 'J_SF', 'm'],
            _load_parameter_vector(PATHS['metric_parameters'], 9, reader=load_metric)
        )
    }
    validation.validate_parameters(metpars)
    r_H = metpars['r_H']
    M_H = metpars['M_H']
    J_H = metpars["J_H"]
    if M_H <= 0 or abs(J_H/M_H/M_H) >= 1:
        raise ValueError('The Kerr coordinate conversion requires a positive subextremal horizon mass')
    a_H = J_H/M_H
    spin_H = a_H/M_H
    R_H_BL = M_H*(1+np.sqrt((1-spin_H)*(1+spin_H)))

    init_metric = load_metric(PATHS['init_metric'], unpack=True)

    input_dimensions, radial_init_metric = interpolators.equatorial_input(init_metric)
    kerr_metric_input.check_supplied(metric_input, metpars, input_dimensions)
    _setup_output_directory()

    if model_cfg['new_ang_mom_law_switch']:
        aux = model_cfg["new_r_int"]
        model_new_r_int_str = aux if aux != -1 else ""
        
        aux = model_cfg["new_W_frac"]
        model_new_W_frac_str = aux if aux != 1 else ""

        aux = model_cfg["new_law_exponent"]
        model_new_law_exponent_str = aux if aux != 0 else ""

        aux = model_cfg["new_sub_or_super_l0_lmb"]
        branch_label = {0: "", 1: "super", -1: "sub"}[aux]

        model_name = (
            f"new_law{branch_label}{model_new_W_frac_str}"
            f"{model_new_law_exponent_str}{model_new_r_int_str}"
        )
        _create_disk_model_new_law_file(submodel_name, model_cfg)
    
    else:
        # law_switch_str = "old_law"

        # if model_cfg['K'] == 0:
        #     model_K_str = "l_b"
        # else:
        #     model_K_str = str(model_cfg['K'])
        # if model_cfg['alpha'] == 0:
        #     model_alpha_str = ""
        # else:
        #     model_alpha_str = str(model_cfg['alpha'])
        # if model_cfg['r_int'] == -1:
        #     model_r_int_str = ""
        # else:
        #     model_r_int_str = str(model_cfg['r_int'])
        # if model_cfg['a_par'] == -1 and model_cfg['alpha'] != 0:
        #     model_a_par_str = "corrected"
        # else:
        #     model_a_par_str = ""

        # model_name = model_K_str + model_alpha_str + model_r_int_str + model_a_par_str
        # _create_disk_model_file(submodel_name)
        raise ಠ_ಠ

    if submodel_name[0] == "-":
        submodel_name = "_" + submodel_name[1:]

    input_paths = [PATHS[key] for key in ('disk_model','init_metric','launch_params',
                   'metric_parameters')]
    if metric_input['mode'] == 'generate':
        input_paths.append(PATHS['kerr_seed'])
    res_path = validation.new_run(PATHS['results']/model_name/submodel_name,
               pathlib.Path(__file__).parent, metpars, model_cfg, numerical_controls, input_paths,
               metric_input=metric_input)
    numerics.write_controls(PATHS['data']/'numerical_controls.par', numerical_controls)

    refine_metric = launcher_cfg['interpolate']
    print("Interpolating" if refine_metric else "Using original metric grid")
    init_data, theta_array = interpolators.interpolate(*init_metric, refine=refine_metric)
    print("Interpolating radial" if refine_metric else "Using original radial metric grid")
    interp_metric, peri_r_h = interpolators.interpolate_radial(
        *radial_init_metric, r_H, refine=refine_metric)
    interp_metric['_metric_parameters'] = metpars
    print("Computing horizon")
    peri_horizon, sphericity = spacetime_hair.compute_horizon(
        init_data, len(interp_metric['x']), r_H)

    if launcher_cfg['compute_angular_momentum']:
        print("Obtaining keplerian l")
        rl_kepler, l_kepler_mins = angular_momentum.obtain_l_kepler(interp_metric, r_H)
        if model_cfg['new_ang_mom_law_switch']:
            l0 = angular_momentum.compute_l0(interp_metric, l_kepler_mins, model_cfg, r_H)
            rl_eq = angular_momentum.obtain_l_eq_new(
                interp_metric,
                l_kepler_mins,
                model_cfg,
                l0,
                r_H
            )
        else:
            l0 = angular_momentum.obtain_l_eq()
        print("Computing radial potential")
        radial_pot = angular_momentum.compute_radial_potential(rl_eq[1], interp_metric, r_H)
        print("Finding center cusp")
        pot_cusp = angular_momentum.find_center_cusp(radial_pot)
        numerics.selected_profile_precision(interp_metric['_geometry'], pot_cusp, interp_metric['_numerical_diagnostics']['potential'])
        print("Plotting")
        plotters.radial_potential(radial_pot, pot_cusp, r_H)
        plotters.l_kepler(rl_kepler, l_kepler_mins, pot_cusp['r_center'], r_H)
        plotters.l_distribution(*rl_eq, pot_cusp['r_center'], r_H)
        plotters.l_kep_l_distribution(rl_kepler, l_kepler_mins, rl_eq, pot_cusp['r_center'], r_H)
        print("Computing full angular momentum")
        full_ang_mom, r_max = angular_momentum.full_angular_momentum(
            init_data,
            rl_eq[1],
            interp_metric,
            pot_cusp,
            r_H
        )
        plotters.von_zeipel(
            pot_cusp['r_center'],
            full_ang_mom['r'],
            full_ang_mom['theta'],
            full_ang_mom['r0'],
            r_H
        )
        print("Computing full potential")
        full_pot, full_pot_lens = angular_momentum.compute_full_potential(
            radial_pot,
            full_ang_mom,
            pot_cusp
        )

    # Write FORTRAN input files
    np.savetxt(
        PATHS['new_init_data'],
        np.column_stack([
            init_data['x'],
            init_data['theta'],
            init_data['F1'],
            init_data['F2'],
            init_data['F0'],
            init_data['phi'],
            init_data['W']
        ])
    )
    np.savetxt(PATHS['law_status'], [model_cfg['new_ang_mom_law_switch']], fmt='%i')
    np.savetxt(PATHS['r_int_max_r_center'], [pot_cusp['r_int_max'], pot_cusp['r_center']])
    np.savetxt(PATHS['W_int_max_W_center'], [pot_cusp['W_int_max'], pot_cusp['W_c']])
    np.savetxt(PATHS['l0'], [l0])
    np.savetxt(
        PATHS['radial_polar_metrics'],
        np.column_stack([full_ang_mom['grr'], full_ang_mom['gthetatheta']])
    )
    np.savetxt(PATHS['r_max_computations'], [r_max])
    np.savetxt(PATHS['full_pot_distr'], full_pot.T)
    with open(PATHS['full_radial_len'], 'w') as f:
        f.write("{} {}".format(*full_pot_lens))

    # Run FORTRAN scripts
    print("Running 'compute_disk.f90'")
    _compute_disk()
    print("Running 'compute_v_eq.f90'")
    _compute_v_eq()
    # print("Running 'compute_phi_densities.f90'")
    # _compute_phi_densities()

    # Load FORTRAN output files
    mass_r, mass_theta, mass_integrand = np.loadtxt(PATHS['total_mass_integrand'], unpack=True)
    rest_mass_r, rest_mass_theta, rest_mass_integrand = np.loadtxt(PATHS['rest_mass_integrand'], unpack=True)
    if not (np.array_equal(mass_r, rest_mass_r) and np.array_equal(mass_theta, rest_mass_theta)):
        raise ValueError("Total and rest-mass integrands use different coordinate grids")
    # sf_mass_r, sf_theta, sf_mass_integrand = np.loadtxt(PATHS['total_sf_mass_integrand'], unpack=True)


    print("Writing output for BHAC")
    disk_outputs = dict(zip(DISK_OUTPUT_FIELDS,
        _load_parameter_vector(PATHS['other_values'], len(DISK_OUTPUT_FIELDS))))
    bhac_checks = header_for_BHAC.write_header(lambda staged: bhac_metric.validate_table(
        init_metric, metpars, staged, PATHS['data']/'thermodynamic_constants.dat',
        numerical_controls['quality_tolerance'],
        reference=(full_pot, disk_outputs['W_int'], numerical_controls['rho_export_cutoff'])))


    print("Obtaining maxima")
    max_values = {
        key: _get_max_pair(PATHS[key]) for key in (
            'radial_density',
            'radial_mag_pressure',
            'radial_pressure',
            'radial_spec_enthalpy',
            'radial_spec_internal_energy',
            'radial_matter_total_ang_mom_dens',
            'radial_matter_total_energy_dens',
            'radial_total_pressure',
            'peri_radial_dens',
            'peri_radial_mag_pressure',
            'peri_radial_pressure',
            'peri_radial_spec_enthalpy',
            'peri_radial_spec_internal_energy',
            'radial_matter_total_ang_mom_dens_peri',
            'radial_matter_total_energy_dens_peri',
            'peri_radial_total_pressure',
            'BL_radial_density',
            'BL_radial_pressure',
            'BL_radial_mag_pressure',
            'BL_radial_total_pressure'
        )
    }
    other_vals = {
        **disk_outputs,
        **{
            key: val for key, val in zip(
                ['v_H', 'a_eq'],
                _load_parameter_vector(PATHS['v_H_a_eq_M_J_ADM'], 4)[:2]  # FORTRAN output
            )
        },
        'l_mb': l_kepler_mins['l_mb'],
        'peri_r_h': peri_r_h,
        'sphericity': sphericity
    }

    print("Computing torus mass")
    torus_mass = mass.compute_torus_mass(
        mass_r, mass_integrand, theta_array, full_pot_lens[1], theta_array=mass_theta
    )
    print("Computing torus rest mass")
    torus_rest_mass = mass.compute_torus_rest_mass(
        mass_r,
        rest_mass_integrand,
        theta_array,
        full_pot_lens[1],
        theta_array=rest_mass_theta
    )
    # print("Computing sf mass")
    # torus_sf_mass = mass.compute_sf_mass(sf_mass_r, sf_theta, sf_mass_integrand)

    # Save results
    np.savetxt(PATHS['torus_mass'], [torus_mass])
    np.savetxt(PATHS['torus_rest_mass'], [torus_rest_mass])
    # np.savetxt(PATHS['sf_mass'], [torus_sf_mass])

    _final_data_printer(metpars, pot_cusp, max_values, other_vals)
    checks = {'numerical_controls': numerical_controls,
              'radial_calculations': interp_metric.get('_numerical_diagnostics', {}),
              'orbital_references': l_kepler_mins, 'potential_critical_points': pot_cusp,
              'mass_integration': mass.MASS_DIAGNOSTICS,
              'global_metric_diagnostics': validation.metric_diagnostics(metpars, interp_metric),
              'BHAC_consistency': bhac_checks,
              'production_interpolation_input': list(input_dimensions),
              'metric_input_refined': refine_metric,
              'production_interpolation_output': [len(interp_metric['x']), len(theta_array)],
              'potential_masks': full_ang_mom.get('_exclusion_counts', {}),
              'cusp_available': bool(np.isfinite(pot_cusp['r_cusp']))}
    validation.dump(PATHS['data']/'numerical_checks.json', checks)
    validation.dump(res_path/'numerical_checks.json', checks)
    validation.archive_raw(PATHS['data'], res_path, started_ns, input_paths)


    # Keep every tenth row of the selected tables after archiving them at full resolution.
    # TODO: Move this downsampling step to Fortran.
    print("Downsampling")
    data_files_to_downsample = (
        PATHS['density'],
        PATHS['peri_density'],
        # PATHS['phi_distr'],
        # PATHS['peri_phi_distr'],
        PATHS['matter_total_ang_mom_dens'],
        PATHS['matter_total_energy_dens_peri'],
        PATHS['matter_total_ang_mom_dens_peri'],
        # PATHS['field_total_energy_density'],
        # PATHS['field_total_energy_density_peri'],
        PATHS['ang_vel_dist'],
        PATHS['BL_density']
    )
    for filename in data_files_to_downsample:
        np.savetxt(filename, np.loadtxt(filename)[::10])

    # Move the selected files into the run directory created before the calculation.

    print("Compiling last plots and wrapping up")
    files_to_move = [
        PATHS['ang_vel_centre'],
        PATHS['density'],
        PATHS['intrinsic_formatted'],
        PATHS['l_distr_plot'],
        PATHS['l_kep_l_distr_plot'],
        PATHS['peri_physical_formatted'],
        PATHS['peri_radial_dens'],
        PATHS['physical_formatted'],
        PATHS['radial_density'],
        # PATHS['sf_mass'],
        PATHS['torus_mass'],
        PATHS['torus_rest_mass'],
        # PATHS['total_densities_plot'],
        # PATHS['total_densities']
        PATHS['BL_density']
    ]
    if launcher_cfg['plot_standard_coordinates']:
        radial_density = np.loadtxt(PATHS['radial_density'], unpack=True)  # FORTRAN output
        plotters.radial_density(*radial_density, pot_cusp['r_center'], r_H)
        plotters.radial_pressure(
            *np.loadtxt(PATHS['radial_pressure'], unpack=True),  # FORTRAN output
            pot_cusp['r_center'],
            r_H
        )
        plotters.radial_mag_pressure(
            *np.loadtxt(PATHS['radial_mag_pressure'], unpack=True),  # FORTRAN output
            pot_cusp['r_center'],
            r_H
        )
        plotters.radial_total_pressure(
            *np.loadtxt(PATHS['radial_total_pressure'], unpack=True),  # FORTRAN output
            pot_cusp['r_center'],
            r_H
        )
        xyh_density = np.loadtxt(PATHS['density'], unpack=True)  # FORTRAN output
        plotters.rho_contour_plot(
            *xyh_density,
            pot_cusp['r_center'],
            r_H,
            other_vals['a_star'],
            submodel_name

        )
        xyh_density = np.loadtxt(PATHS['BL_density'], unpack=True)  # FORTRAN output
        plotters.BL_rho_contour_plot(
            *xyh_density,
            pot_cusp['r_center'] + (((a_H) ** 2) / (R_H_BL)),
            R_H_BL,
            other_vals['a_star'],
            submodel_name
        
        )
        # plotters.density_phi(
        #     xyh_density,
        #     np.loadtxt(PATHS['phi_distr'], unpack=True),  # FORTRAN output
        #     pot_cusp['r_center'],
        #     r_H
        # )
        xyh_energ_density = np.loadtxt(PATHS['matter_total_energy_dens'], unpack=True)  # FORTRAN output
        plotters.total_energy_density(*xyh_energ_density, pot_cusp['r_center'], r_H)
        plotters.total_ang_mom_density(
            *np.loadtxt(PATHS['matter_total_ang_mom_dens'], unpack=True),  # FORTRAN output
            pot_cusp['r_center'],
            r_H
        )
        # plotters.densities(
        #     PATHS['total_densities_plot'],
        #     xyh_energ_density,
        #     np.loadtxt(PATHS['field_total_energy_density'], unpack=True),  # FORTRAN output
        #     pot_cusp['r_center'],
        #     r_H
        # )
        plotters.angular_velocity(
            *np.loadtxt(PATHS['ang_vel_dist'], unpack=True),  # FORTRAN output
            *peri_horizon,
            other_vals['peri_r_center']
        )
        plotters.log_radial_density(*radial_density, r_H)
        files_to_move += [
            PATHS['density_plot'],
            # PATHS['dens_phi_plot'],
            PATHS['log_radial_dens_plot'],
            PATHS['matter_total_ang_mom_dens_plot'],
            PATHS['matter_total_energy_dens_plot'],
            PATHS['radial_density_plot'],
            PATHS['radial_mag_pressure_plot'],
            PATHS['radial_pot_plot'],
            PATHS['radial_pressure_plot'],
            PATHS['radial_total_pressure_plot'],
            PATHS['BL_density_plot']
        ]
    if launcher_cfg['plot_perimeteral']:
        # plotters.peri_radial_density()
        # plotters.peri_radial_pressure()
        # plotters.peri_radial_mag_pressure()
        # plotters.peri_radial_total_pressure()
        # plotters.peri_rho_contour()
        # plotters.peri_density_phy()
        # plotters.peri_total_energy_density()
        # plotters.peri_total_ang_mom_density()
        # plotters.peri_densities()
        # files_to_move += [
        #     PATHS['matter_total_ang_mom_dens_peri_plot'],
        #     PATHS['matter_total_energy_dens_peri_plot'],
        #     PATHS['peri_density_plot'],
        #     PATHS['peri_density_phi'],
        #     PATHS['peri_radial_dens_plot'],
        #     PATHS['peri_radial_mag_pressure_plot'],
        #     PATHS['peri_radial_pressure_plot'],
        #     PATHS['peri_radial_total_pressure_plot'],
        #     PATHS['total_peri_dens_plot']
        # ]
        raise ಠ_ಠ

    for file in files_to_move:
        try:
            shutil.move(file, res_path/file.name)
        except FileNotFoundError as error:
            print(error)

    print("Finished.")
    return res_path


def _build_fortran(compiled_file, code_file, extra_flags=()):
    cwd = compiled_file.parent
    compiler = shlex.split(os.environ.get('STATDISK_FC', 'gfortran'))
    flags = ['-fimplicit-none', *extra_flags]
    compiler_version = subprocess.run(compiler+['--version'], check=True,
                                      capture_output=True, text=True).stdout.splitlines()[0]
    identity = {'source_sha256': hashlib.sha256(code_file.read_bytes()).hexdigest(),
                'compiler': compiler, 'compiler_version': compiler_version, 'flags': flags}
    stamp = compiled_file.with_name(compiled_file.name+'.build.json')
    try:
        previous = json.loads(stamp.read_text()) if stamp.is_file() else None
    except (OSError, ValueError):
        previous = None
    executable_hash = hashlib.sha256(compiled_file.read_bytes()).hexdigest() if compiled_file.is_file() else None
    expected = {**identity, 'executable_sha256': executable_hash}
    if executable_hash is None or expected != previous:
        subprocess.run(compiler+flags+[f'-J{cwd}', '-o', str(compiled_file), str(code_file)], check=True)
        executable_hash = hashlib.sha256(compiled_file.read_bytes()).hexdigest()
        identity['executable_sha256'] = executable_hash
        stamp.write_text(json.dumps(identity, indent=2)+'\n')
    return executable_hash


def _execute_fortran(compiled_file, code_file):
    _build_fortran(compiled_file, code_file)
    code = subprocess.run([str(compiled_file.resolve())], cwd=compiled_file.parent)
    if code.returncode != 0:
        raise RuntimeError(f'The program {compiled_file} failed with exit code {code.returncode}')



def _compute_disk():
    _execute_fortran(PATHS['compute_disk'], PATHS['compute_disk_code'])


# def _compute_phi_densities():
#     _execute_fortran(PATHS['compute_phi'], PATHS['compute_phi_code'])


def _compute_v_eq():
    _execute_fortran(PATHS['compute_v_eq'], PATHS['compute_v_eq_code'])


# def _create_disk_model_file(submodel_name):
#     with open(PATHS['disk_model']) as f:
#         numerical_input = json.load(f)

#     submodel_number = 10 ** float(submodel_name)
#     to_save = (
#         " &num_sol_Input\n"
#         f" rho_c = {numerical_input['rho_c']}\n"
#         f" gamma = {numerical_input['gamma']}\n"
#         f" q = {numerical_input['q']}\n"
#         f" mag_beta_c = {submodel_number}\n"
#         f" r_int = {numerical_input['r_int']}\n"
#         f" K = {numerical_input['K']}\n"
#         f" alpha = {numerical_input['alpha']}\n"
#         f" a_par = {numerical_input['a_par']}\n"
#         " /\n"
#     )

#     with open(PATHS['numerical'], 'w') as f:  # FORTRAN input
#         f.write(to_save)


def _create_disk_model_new_law_file(submodel_name, model_cfg):
    try:
        submodel_number = 10**float(submodel_name)
    except (TypeError, ValueError, OverflowError) as error:
        raise ValueError("The magnetization exponent must give a finite positive beta") from error
    if not np.isfinite(submodel_number) or submodel_number <= 0:
        raise ValueError("The magnetization exponent must give a finite positive beta")
    to_save = (
        " &num_sol_Input_new\n"
        f" rho_c = {model_cfg['rho_c']}\n"
        f" gamma = {model_cfg['gamma']}\n"
        f" q = {model_cfg['q']}\n"
        f" mag_beta_c = {submodel_number}\n"
        f" new_W_frac = {model_cfg['new_W_frac']}\n"
        f" new_law_exponent = {model_cfg['new_law_exponent']}\n"
        f" new_sub_or_super_l0_lmb = {model_cfg['new_sub_or_super_l0_lmb']}\n"
        f" new_r_int = {model_cfg['new_r_int']}\n"
        " /\n"
    )

    with open(PATHS['numerical_new'], 'w') as f:  # Includes FORTRAN input
        f.write(to_save)


def _final_data_printer(metpars, pot_cusp, max_values, other_vals):
    intrinsic_names = [
        'r_H', 'W_H', 'M_H', 'J_H', 'M_ADM', 'J_ADM', 'M_SF', 'J_SF', 'm', 'a_star', 'a_star_H', 
        'l_k_H', 'l_k_ADM', 'l_0', 'alpha', 'new_sub_or_super_l0_lmb', 'rho_c', 'gamma', 'q', 'mag_beta_c', 'v_H',
        'a_eq', 'sphericity'
    ]
    intrinsic_full = [
        metpars['r_H'], metpars['W_H'], metpars['M_H'], metpars['J_H'], metpars['M_ADM'],
        metpars['J_ADM'], metpars['M_SF'], metpars['J_SF'], metpars['m'], other_vals['a_star'],
        other_vals['a_star_H'], other_vals['l_k_H'], other_vals['l_k_ADM'], other_vals['l_0'],
        other_vals['alpha'], other_vals['new_sub_or_super_l0_lmb'], other_vals['rho_c'], other_vals['gamma'],
        other_vals['q'], other_vals['mag_beta_c'], other_vals['v_H'], other_vals['a_eq'],
        other_vals['sphericity']
    ]

    physical_names = [
        'p_c', 'mag_p_c', 'l_0', 'alpha', 'new_sub_or_super_l0_lmb', 'mag_beta_c', 'r_int', 'r_cusp', 'r_int_max',
        'l_mb', 'h_c', 'epsilon_c', 'r_center', 'W_cusp', 'W_center', 'W_int_max',
        'W_int', 'r_max_dens', 'density_max', 'r_max_mag_press', 'mag_pressure_max', 'r_max_press',
        'pressure_max', 'r_max_total_press', 'total_pressure_max', 'r_max_sp_energy',
        'specific_internal_energy_max', 'r_max_sp_enth', 'specific_enthalpy_max'
    ]
    physical_full = [
        other_vals['p_c'], other_vals['mag_p_c'], other_vals['l_0'], other_vals['alpha'],
        other_vals['new_sub_or_super_l0_lmb'], other_vals['mag_beta_c'], other_vals['r_int'], pot_cusp['r_cusp'],
        pot_cusp['r_int_max'], other_vals['l_mb'], other_vals['h_c'], other_vals['epsilon_c'],
        pot_cusp['r_center'], pot_cusp['W_cusp'], pot_cusp['W_c'], pot_cusp['W_int_max'],
        other_vals['W_int'], *max_values['radial_density'], *max_values['radial_mag_pressure'],
        *max_values['radial_pressure'], *max_values['radial_total_pressure'],
        *max_values['radial_spec_internal_energy'], *max_values['radial_spec_enthalpy']
    ]

    perimeteral_physical_names = [
        'peri_r_h', 'p_c', 'mag_p_c', 'mag_beta_c', 'h_c', 'epsilon_c', 'peri_r_init',
        'peri_r_center', 'peri_r_max_dens', 'density_max', 'peri_r_max_mag_press',
        'mag_pressure_max', 'peri_r_max_press', 'pressure_max', 'peri_r_max_total_press',
        'total_pressure_max', 'peri_r_max_sp_energy', 'specific_internal_energy_max',
        'peri_r_max_sp_enth', 'specific_enthalpy_max'
    ]
    perimeteral_physical_full = [
        other_vals['peri_r_h'], other_vals['p_c'], other_vals['mag_p_c'], other_vals['mag_beta_c'],
        other_vals['h_c'], other_vals['epsilon_c'], other_vals['peri_r_init'],
        other_vals['peri_r_center'], *max_values['peri_radial_dens'],
        *max_values['peri_radial_mag_pressure'], *max_values['peri_radial_pressure'],
        *max_values['peri_radial_total_pressure'], *max_values['peri_radial_spec_internal_energy'],
        *max_values['peri_radial_spec_enthalpy']
    ]

    densities_names = [
        'peri_r_max_energy_density', 'energy_density_max',
        'peri_r_max_total_ang_mom_dens', 'total_ang_mom_dens_max',
        'r_max_energy_density', 'r_max_total_ang_mom_dens'
    ]
    densities_full = [
        *max_values['radial_matter_total_energy_dens_peri'],
        *max_values['radial_matter_total_ang_mom_dens_peri'],
        max_values['radial_matter_total_energy_dens'][0],
        max_values['radial_matter_total_ang_mom_dens'][0]
    ]
    
    intrinsic_out = _format_output(intrinsic_names, intrinsic_full)
    physical_out = _format_output(physical_names, physical_full)
    perimeteral_physical_out = _format_output(perimeteral_physical_names, perimeteral_physical_full)
    total_densities_out = _format_output(densities_names, densities_full)

    # Save output data
    np.savetxt(PATHS['raw_intrinsic'], intrinsic_full)
    np.savetxt(PATHS['raw_physical'], physical_full)
    np.savetxt(PATHS['raw_peri_physical'], perimeteral_physical_full)
    np.savetxt(PATHS['raw_total_dens'], densities_full)

    with open(PATHS['intrinsic_formatted'], 'w') as f:
            f.write(intrinsic_out)
    with open(PATHS['physical_formatted'], 'w') as f:
            f.write(physical_out)
    with open(PATHS['peri_physical_formatted'], 'w') as f:
            f.write(perimeteral_physical_out)
    with open(PATHS['total_densities'], 'w') as f:
            f.write(total_densities_out)


def _format_output(names, values):
    formatted = ""
    for i in range(len(values)):
        formatted += f"{names[i]} = {values[i]}\n"
    
    return formatted


def _load_parameter_vector(filename_in, expected_length, reader=np.loadtxt):
    values = reader(filename_in, ndmin=1)
    if values.ndim != 1 or values.size != expected_length:
        raise ValueError(f"'{filename_in}' must contain exactly {expected_length} parameter values")
    # Diagnostic NaNs remain valid text values in these tables.
    return values


def _validate_launcher_options(launcher_cfg, model_cfg):
    if not isinstance(launcher_cfg['interpolate'], bool):
        raise ValueError("Launcher option 'interpolate' must be true or false")
    for key in ('compute_angular_momentum',):
        if not launcher_cfg[key]:
            raise NotImplementedError("The current workflow requires " + key + "=true")
    if not model_cfg['new_ang_mom_law_switch']:
        raise NotImplementedError("The old angular-momentum law is not implemented in this launcher")
    if launcher_cfg['plot_perimeteral']:
        raise NotImplementedError("Perimeteral plotting is not implemented in this launcher")


def _validate_model_parameters(model_cfg):
    validation.normalize_branch(model_cfg)
    if model_cfg.get('new_ang_mom_law_switch'):
        # Accept older input files without reporting inactive parameters as model settings.
        for obsolete in ('K', 'alpha', 'r_int', 'a_par'):
            model_cfg.pop(obsolete, None)
    for key in ('rho_c', 'gamma', 'q', 'new_W_frac', 'new_law_exponent', 'new_r_int',
                'new_sub_or_super_l0_lmb'):
        value = model_cfg[key]
        if isinstance(value, bool) or not isinstance(value, (int, float)) or not np.isfinite(value):
            raise ValueError(f"Model parameter '{key}' must be a finite number")
    if model_cfg['rho_c'] <= 0 or model_cfg['gamma'] <= 1 or model_cfg['q'] <= 1:
        raise ValueError("The model requires rho_c > 0, gamma > 1 and q > 1")
    if model_cfg['new_W_frac'] <= 0 or model_cfg['new_law_exponent'] >= 2:
        raise ValueError('Require positive new_W_frac and exponent below two')
    if model_cfg['new_r_int'] != -1 and model_cfg['new_r_int'] <= 0:
        raise ValueError("The inner radius must be -1 (automatic) or positive")
    if model_cfg['new_sub_or_super_l0_lmb'] not in (-1, 0, 1):
        raise ValueError("new_sub_or_super_l0_lmb must be -1, 0 or 1")


def _get_max_pair(filename_in):
    values = np.loadtxt(filename_in, ndmin=2)
    if not values.size:
        raise ValueError(f"The profile '{filename_in}' is empty")
    if values.shape[1] != 2:
        raise ValueError(f"The profile '{filename_in}' must have two columns")
    if not np.isfinite(values[:,1]).all():
        raise ValueError(f"Non-finite physical profile values: {filename_in}")
    finite_coordinates = np.isfinite(values[:,0])
    if np.any((~finite_coordinates) & (values[:,1] != 0)):
        raise ValueError(f"Nonzero profile value at a non-finite coordinate: {filename_in}")
    values = values[finite_coordinates]
    if not len(values):
        raise ValueError(f"No finite profile coordinates: {filename_in}")
    x_array, y_array = values.T
    
    i_max = np.argmax(y_array)
    y_max = y_array[i_max]
    x_max = x_array[i_max]
    
    return x_max, y_max


def _check_input_files():
    files = [
        PATHS['disk_model'],
        PATHS['init_metric'],
        PATHS['launch_params'],
        PATHS['metric_parameters']
    ]
    for file in files:
        if not file.is_file():
            raise FileNotFoundError(f"'{file}' not found")


def _setup_output_directory():
    files = [
        PATHS['disk_model'],
        PATHS['init_metric'],
        PATHS['launch_params'],
        PATHS['metric_parameters']
    ]
    PATHS['data'].mkdir(exist_ok=True)
    for file in files:
        shutil.copy(file, PATHS['data']/file.name)


ಠ_ಠ = NotImplementedError  # Very important hack, TODO motivation


def compute_model(submodel_name):
    """Public entry point; archive status accompanies successful or failed runs."""
    validation.ACTIVE_RUN = None
    try:
        destination = _compute_model(submodel_name)
    except BaseException as error:
        validation.finish('failed', error)
        raise
    validation.finish('completed')
    return destination
