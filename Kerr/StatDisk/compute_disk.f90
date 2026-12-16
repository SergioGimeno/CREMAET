module statdisk_disk_globals
  implicit none
  double precision, parameter :: pi=acos(-1.0d0)
  double precision, save :: mass_density_cutoff=1.0d-7
  double precision, save :: density_rtol=1.0d-10, density_atol=1.0d-17
  double precision, save :: pressure_rtol=1.0d-12, rho_export_cutoff=1.0d-17
contains
  subroutine read_numerical_controls()
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    integer :: lu, ios
    logical :: exists
    namelist /numerical_controls/ mass_density_cutoff, density_rtol, density_atol, &
      pressure_rtol, rho_export_cutoff
    inquire(file='numerical_controls.par',exist=exists)
    if (.not.exists) return
    open(newunit=lu,file='numerical_controls.par',status='old',iostat=ios)
    if (ios/=0) error stop 'Cannot open numerical_controls.par'
    read(lu,nml=numerical_controls,iostat=ios)
    close(lu)
    if (ios/=0) error stop 'Invalid numerical_controls namelist'
    if (.not.all(ieee_is_finite([mass_density_cutoff,density_rtol,density_atol, &
        pressure_rtol,rho_export_cutoff]))) error stop 'Non-finite numerical control'
    if (min(mass_density_cutoff,density_rtol,density_atol,pressure_rtol,rho_export_cutoff)<=0d0) &
      error stop 'Numerical controls must be positive'
    if (mass_density_cutoff>=1d0.or.density_atol>mass_density_cutoff*1d-6) &
      error stop 'Density accuracy is inconsistent with the retained cutoff'
  end subroutine read_numerical_controls
end module statdisk_disk_globals

program compute_disk

	use statdisk_disk_globals
	use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_is_finite

	implicit none

	integer :: r_length, theta_length, r_c_index, full_length, r_int_index, law_switch
	integer :: r_int_near_index
	double precision :: equatorial_value
	double precision :: a, a_star
	double precision :: r_H, W_H, M_H, J_H, M_ADM, J_ADM, M_SF, J_SF, m
	double precision :: rho_c, gamma, q, mag_beta_c, r_int, K, alpha, a_par
	double precision :: new_W_frac, new_law_exponent, new_sub_or_super_l0_lmb, new_r_int, l0
	double precision, dimension(:), allocatable :: r_coord_array
	double precision, dimension(:), allocatable :: theta_array
	double precision, dimension(:), allocatable :: g_tt_array
	double precision, dimension(:), allocatable :: g_tphi_array
	double precision, dimension(:), allocatable :: g_phiphi_array
	double precision, dimension(:), allocatable :: g_rr_array
	double precision, dimension(:), allocatable :: g_thetatheta_array
	double precision, dimension(:), allocatable :: l_array
	double precision, dimension(:), allocatable :: potential_array
	double precision, dimension(:), allocatable :: r_cart_array
	double precision, dimension(:), allocatable :: z_cart_array
	double precision, dimension(:), allocatable :: pressure_array
	double precision, dimension(:), allocatable :: total_pressure_array
	double precision, dimension(:), allocatable :: specific_enthalpy_array
	double precision, dimension(:), allocatable :: specific_internal_energy_array
	double precision, dimension(:), allocatable :: mag_pressure_array
	double precision, dimension(:), allocatable :: density_array
	double precision, dimension(:), allocatable :: capital_l_function_array
	double precision, dimension(:), allocatable :: u_t_array
	double precision, dimension(:), allocatable :: u_phi_array
	double precision, dimension(:), allocatable :: u_t_con_array
	double precision, dimension(:), allocatable :: u_phi_con_array
	double precision, dimension(:), allocatable :: v_phi_con_array
	double precision, dimension(:), allocatable :: perimeteral_coordinate_array
	double precision, dimension(:), allocatable :: peri_r_cart_array
	double precision, dimension(:), allocatable :: peri_z_cart_array
	double precision, dimension(:), allocatable :: Ttt_mixed_array
	double precision, dimension(:), allocatable :: Ttphi_mixed_array
	double precision, dimension(:), allocatable :: Trr_mixed_array
	double precision, dimension(:), allocatable :: Tthetatheta_mixed_array
	double precision, dimension(:), allocatable :: Tphiphi_mixed_array
	double precision, dimension(:), allocatable :: rho_torus_array
	double precision, dimension(:), allocatable :: Total_energy_density_array
	double precision, dimension(:), allocatable :: differential_mass_array
	double precision, dimension(:), allocatable :: angular_velocity_array
	double precision, dimension(:), allocatable :: differential_rest_mass_array
	double precision, dimension(:), allocatable :: BL_r_coordinate_array
	double precision, dimension(:), allocatable :: BL_r_cart_array
	double precision, dimension(:), allocatable :: BL_z_cart_array
	double precision, dimension(:), allocatable :: xi_array
	double precision, dimension(:), allocatable :: B_phi_con_array
	double precision, dimension(:), allocatable :: lorentz_factor_array
	double precision, dimension(:), allocatable :: lapse_function_array
	double precision, dimension(:), allocatable :: shift_vector_array
	double precision, dimension(:), allocatable :: four_vector_b_phi_con_array
	double precision, dimension(:), allocatable :: four_vector_b_0_con_array
	double precision, dimension(:), allocatable :: extra_r_BL_coord_array
	double precision :: l_kepler, r_mb
	double precision :: W_int_max, r_int_max, W_center, r_center
	double precision :: W_int
	double precision :: p_c, mag_p_c, pressure_constant, mag_pressure_constant, r_c, perimeteral_r_c
	double precision :: epsilon_c, h_c
	double precision :: capital_l_function_at_center
	double precision :: l_k_H, l_k_ADM, a_star_H, v_H, a_eq, l_mb, l_int
	double precision :: peri_r_int, peri_r_center, R_H_BL, BL_r_int, BL_r_center
	double precision :: transformation_to_BL_coordinates
	double precision :: x_diff, r_to_compactified
	double precision :: x_diff_total, x_requested
	integer :: first_grid_index, inner_grid_index, n_extra

	integer, parameter :: EXTENSION_NONE    = 0
	integer, parameter :: EXTENSION_HORIZON = 1
	integer, parameter :: EXTENSION_CUSTOM  = 2

	! By default the export adds no radial points inside the solved grid.
	integer, parameter :: extension_mode = EXTENSION_NONE

	double precision, parameter :: r_int_grid_requested = 2.5d0  ! Used only with EXTENSION_CUSTOM.

	Namelist /num_sol_Input/ rho_c, gamma, q, mag_beta_c, r_int, K, alpha, a_par
	Namelist /num_sol_Input_new/ rho_c, gamma, q, mag_beta_c, new_W_frac, new_law_exponent, new_sub_or_super_l0_lmb, new_r_int

	call read_numerical_controls()

	open(unit=1, file="full_potential_distribution.dat", status="old")
	open(unit=2, file="metric_parameters.dat", status="old")
	open(unit=3, file="W_int_max_W_center.txt", status="old")
	open(unit=4, file="r_int_max_r_center.txt", status="old")
	open(unit=53, file="law_status.dat", status="old")
	open(unit=5, file="full_and_radial_length.dat", status="old")
	open(unit=54, file="l0.dat",status="old")
	read(54,*) l0
	close(54)
	read(53, *) law_switch
	close(53)
	if (law_switch == 0) then
		Open (unit = 41, file = "numerical.par", status = "old" )
		Read (unit = 41, nml = num_sol_Input)
		Close(unit = 41)
	else if (law_switch == 1) then
		Open (unit = 52, file = "numerical_new.par", status = "old" )
		Read (unit = 52, nml = num_sol_Input_new)
		Close(unit = 52)
		K = l0
		alpha = new_law_exponent
		a_par = new_sub_or_super_l0_lmb
		r_int = new_r_int
		if (.not. all(ieee_is_finite([new_W_frac, new_law_exponent, new_sub_or_super_l0_lmb]))) &
			error stop "Non-finite angular-momentum law parameter"
		if (new_sub_or_super_l0_lmb /= -1.0d0 .and. new_sub_or_super_l0_lmb /= 0.0d0 .and. &
			new_sub_or_super_l0_lmb /= 1.0d0) error stop "Invalid l0 branch switch"
	else
		error stop "Invalid angular-momentum law status"
	end if
	if (.not. all(ieee_is_finite([rho_c, gamma, q, mag_beta_c, r_int, K, alpha, a_par]))) &
		error stop "Non-finite model parameter"
	if (rho_c <= 0.0d0 .or. gamma <= 1.0d0 .or. q <= 1.0d0 .or. mag_beta_c <= 0.0d0) &
		error stop "The model requires rho_c>0, gamma>1, q>1 and mag_beta_c>0"
	if (r_int /= -1.0d0 .and. r_int <= 0.0d0) error stop "Invalid inner radius"
	open(unit = 8, file="pressure.dat")  ! Not used in Python
	open(unit = 9, file="mag_pressure.dat")  ! Not used in Python
	open(unit = 10, file="density.dat")
	open(unit = 11, file="radial_density.dat")
	open(unit = 12, file="radial_pressure.dat")
	open(unit = 13, file="radial_mag_pressure.dat")
	open(unit = 14, file="other_values.dat")
	open(unit = 15, file="radial_specific_enthalpy.dat")
	open(unit = 16, file="radial_specific_internal_energy.dat")
	open(unit = 17, file="radial_total_pressure.dat")
	open(unit = 18, file="total_pressure.dat")  ! Not used in Python
	open(unit = 24, file="perimeteral_density.dat")
	open(unit = 25, file="perimeteral_radial_density.dat")
	open(unit = 26, file="perimeteral_radial_pressure.dat")
	open(unit = 27, file="perimeteral_radial_mag_pressure.dat")
	open(unit = 28, file="perimeteral_radial_specific_enthalpy.dat")
	open(unit = 29, file="perimeteral_radial_specific_internal_energy.dat")
	open(unit = 30, file="perimeteral_radial_total_pressure.dat")
	open(unit = 31, file="perimeteral_r_center.dat")
	open(unit = 32, file="perimeteral_r_int.dat")
	open(unit = 33, file="matter_Total_energy_density.dat")
	open(unit = 34, file="matter_Total_energy_density_peri.dat")
	open(unit = 35, file="matter_Total_angular_momentum_density.dat")
	open(unit = 36, file="matter_Total_angular_momentum_density_peri.dat")
	open(unit = 37, file="radial_matter_Total_energy_density.dat")
	open(unit = 38, file="radial_matter_Total_energy_density_peri.dat")
	open(unit = 39, file="radial_matter_Total_angular_momentum_density.dat")
	open(unit = 40, file="radial_matter_Total_angular_momentum_density_peri.dat")
	open(unit = 42, file="ang_velocity_at_centre.dat")  ! End result, not used in Python
	open(unit = 43, file="radial_and_polar_metrics.dat", status="old")
	open(unit = 44, file="total_mass_integrand.dat")
	open(unit = 45, file="angular_velocity_distribution.dat")
	open(unit = 46, file="rest_mass_integrand.dat")
	open(unit = 71, file= "BL_rh_rint_rc.dat")
	open(unit = 72, file= "BHAC_out_fortran.dat", status="replace")

	read(2,*) r_H, W_H, M_H, J_H, M_ADM, J_ADM, M_SF, J_SF, m
	read(3,*) W_int_max, W_center
	read(4,*) r_int_max, r_center
	read(5,*) full_length, r_length
	if (full_length <= 0 .or. r_length <= 0) error stop "Grid dimensions must be positive"
	if (mod(full_length, r_length) /= 0) error stop "Grid dimensions do not form rectangular blocks"
	if (r_length < 4) error stop "At least four radial nodes are required"


	theta_length = full_length / r_length

	allocate(r_coord_array(1:full_length))
	allocate(theta_array(1:full_length))
	allocate(g_tt_array(1:full_length))
	allocate(g_tphi_array(1:full_length))
	allocate(g_phiphi_array(1:full_length))
	allocate(g_rr_array(1:full_length))
	allocate(g_thetatheta_array(1:full_length))
	allocate(l_array(1:full_length))
	allocate(potential_array(1:full_length))
	allocate(r_cart_array(1:full_length))
	allocate(z_cart_array(1:full_length))
	allocate(pressure_array(1:full_length))
	allocate(total_pressure_array(1:full_length))
	allocate(specific_enthalpy_array(1:full_length))
	allocate(specific_internal_energy_array(1:full_length))
	allocate(mag_pressure_array(1:full_length))
	allocate(density_array(1:full_length))
	allocate(capital_l_function_array(1:full_length))
	allocate(u_t_array(1:full_length))
	allocate(u_phi_array(1:full_length))
	allocate(u_t_con_array(1:full_length))
	allocate(u_phi_con_array(1:full_length))
	allocate(v_phi_con_array(1:full_length))
	allocate(perimeteral_coordinate_array(1:full_length))
	allocate(peri_r_cart_array(1:full_length))
	allocate(peri_z_cart_array(1:full_length))
	allocate(Ttt_mixed_array(1:full_length))
	allocate(Ttphi_mixed_array(1:full_length))
	allocate(Trr_mixed_array(1:full_length))
	allocate(Tthetatheta_mixed_array(1:full_length))
	allocate(Tphiphi_mixed_array(1:full_length))
	allocate(rho_torus_array(1:full_length))
	allocate(Total_energy_density_array(1:full_length))
	allocate(differential_mass_array(1:full_length))
	allocate(angular_velocity_array(1:full_length))
	allocate(differential_rest_mass_array(1:full_length))
	allocate(BL_r_coordinate_array(1:full_length))
	allocate(BL_r_cart_array(1:full_length))
	allocate(BL_z_cart_array(1:full_length))
	allocate(xi_array(1:full_length))
	allocate(B_phi_con_array(1:full_length))
	allocate(lorentz_factor_array(1:full_length))
	allocate(lapse_function_array(1:full_length))
	allocate(shift_vector_array(1:full_length))
	allocate(four_vector_b_phi_con_array(1:full_length))
	allocate(four_vector_b_0_con_array(1:full_length))

	! ! print *, full_length

	call read_data(full_length, r_coord_array, theta_array, g_tt_array, g_tphi_array, g_phiphi_array, l_array, potential_array)
	call read_radial_and_polar_metrics(full_length, g_rr_array, g_thetatheta_array)

	x_diff = r_to_compactified(r_coord_array(2), r_H) - &
	         r_to_compactified(r_coord_array(1), r_H)

	if (x_diff <= 0.0d0) then
	    error stop "Invalid compactified radial-grid spacing"
	end if

	x_diff_total = r_to_compactified(r_coord_array(1), r_H) / x_diff
	first_grid_index = nint(x_diff_total)
	! x_diff_int = nint(x_diff_total)
	! print *, x_diff, x_diff_total, x_diff_int

	select case (extension_mode)

	case (EXTENSION_NONE)

	    ! Keep the first solved radial point as the first point in the export.
	    inner_grid_index = first_grid_index
	    n_extra = 0

	case (EXTENSION_HORIZON)

	    ! Start at the first grid point strictly outside the horizon.
	    inner_grid_index = 1
	    n_extra = first_grid_index - 1

	case (EXTENSION_CUSTOM)

	    if (r_int_grid_requested <= r_H .or. &
	        r_int_grid_requested >= r_coord_array(1)) then
	        error stop "Requested inner radius is outside the valid interval"
	    end if

	    x_requested = r_to_compactified(r_int_grid_requested, r_H)
	    inner_grid_index = nint(x_requested / x_diff)

	    inner_grid_index = max(1, &
	        min(inner_grid_index, first_grid_index - 1))

	    n_extra = first_grid_index - inner_grid_index

	case default

	    error stop "Invalid grid extension mode"

	end select

	! Horizon mass is read from metric_parameters.dat.
	! The original J_ADM-m*J_SF balance is checked in numerical_checks.json.

	a = J_ADM / M_ADM

	a_star = a / M_ADM

	! ! print *, M_H, J_H, a_star

	if (M_H == 0.0d0) then
		a_star_H = ieee_value(0.0d0, ieee_quiet_nan)
	else
		a_star_H = J_H / (M_H ** 2)
	end if

	! print *, "    black hole spin = ", J_H / (M_H ** 2)

	! ! print *, (M_ADM + Sqrt(M_ADM ** 2 - (J_ADM / M_ADM) ** 2))

	if (M_H == 0.0d0) then
		l_k_H = ieee_value(0.0d0, ieee_quiet_nan)
	else
		l_k_H = l_kepler(r_mb((J_H / (M_H ** 2)), M_H), J_H / M_H, M_H)
	end if
	l_k_ADM = l_kepler(r_mb((J_ADM / (M_ADM ** 2)), M_ADM), J_ADM / M_ADM, M_ADM)

	! ! print *, r_mb(J_ADM / (M_ADM ** 2), M_ADM), l_kepler(r_mb((J_H / (M_H ** 2)), M_H), J_H / M_H, M_H)

	! ! print *, r_int, W_int
	if (r_int /= -1.0d0 .and. r_int >= r_center) &
		error stop "Inner radius must lie below the disk center"
	if (r_int == -1.0d+0) then
		r_int = r_int_max
		W_int = W_int_max
		call find_W_int(full_length, r_length, r_coord_array, theta_array, potential_array, &
			r_int, W_int, r_int_index, r_int_max, W_int_max, r_int_near_index)
	else
		call find_W_int(full_length, r_length, r_coord_array, theta_array, potential_array, &
			r_int, W_int, r_int_index, r_int_max, W_int_max, r_int_near_index)
	end if

	! ! print *, r_int, W_int, r_int_index

	call find_r_c_index(full_length, r_coord_array, theta_array, potential_array, r_center, r_c_index)

	peri_r_center = Sqrt(equatorial_value(full_length, r_length, r_coord_array, &
		g_phiphi_array, r_center, r_c_index))
	peri_r_int = Sqrt(equatorial_value(full_length, r_length, r_coord_array, &
		g_phiphi_array, r_int, r_int_near_index))

	if (M_H <= 0d0 .or. abs(a_star_H) >= 1d0) &
		error stop "Kerr coordinate conversion requires a subextremal horizon"
	R_H_BL = M_H*(1d0+Sqrt((1d0-a_star_H)*(1d0+a_star_H)))
	BL_r_int = transformation_to_BL_coordinates(r_int, R_H_BL, a)
	BL_r_center = transformation_to_BL_coordinates(r_center, R_H_BL, a)
	write(71, *) R_H_BL, BL_r_int, BL_r_center
	close(71)

	if (n_extra < 0) then
	    error stop "Negative number of extra radial points"
	end if
	allocate(extra_r_BL_coord_array(n_extra))

	if (n_extra > 0) then
	    call compute_BL_coordinate_extra_array( &
	        n_extra, inner_grid_index, x_diff, &
	        extra_r_BL_coord_array, a, R_H_BL, r_H)
	end if

	! print *, "    r_c = ", r_center, "  radial grid value at r_c_index = ", r_coord_array(r_c_index)

	call compute_cartesian_coordinates(full_length, r_cart_array, z_cart_array, r_coord_array, theta_array)
	call bisection_pressure_constant(W_center, W_int, gamma, q, pressure_constant, rho_c, mag_beta_c)

	! print *, "    pressure_constant = ", pressure_constant

	call compute_pressure_at_center(p_c, rho_c, gamma, pressure_constant)
	call compute_capital_function_array(full_length, g_tt_array, g_tphi_array, &
	g_phiphi_array, capital_l_function_array)

	capital_l_function_at_center = equatorial_value(full_length, r_length, r_coord_array, &
		capital_l_function_array, r_center, r_c_index)

	call compute_mag_pressure_at_center(mag_p_c, p_c, mag_beta_c)
	call compute_mag_pressure_constant(capital_l_function_at_center, &
	mag_pressure_constant, rho_c, mag_p_c, gamma, q, pressure_constant)
	open(unit=109,file='thermodynamic_constants.dat',status='replace')
	write(109,*) pressure_constant,mag_pressure_constant,gamma,q,rho_c,mag_beta_c
	close(109)
	call compute_specific_internal_energy_at_center(epsilon_c, pressure_constant, rho_c, gamma)
	call compute_specific_enthalpy_at_center(h_c, rho_c, p_c, epsilon_c)
	call compute_density(full_length, density_array, potential_array, pressure_constant, &
	mag_pressure_constant, capital_l_function_array, gamma, q, rho_c, W_int)
	call compute_pressure(full_length, pressure_array, pressure_constant, density_array, gamma)
	call compute_mag_pressure(full_length, mag_pressure_array, mag_pressure_constant, &
	density_array, capital_l_function_array, gamma, q, pressure_constant)
	call compute_specific_internal_energy(full_length, specific_internal_energy_array, density_array, pressure_constant, gamma)
	call compute_specific_enthalpy(full_length, specific_enthalpy_array, density_array, pressure_constant, gamma)
	call compute_total_pressure(full_length, pressure_array, mag_pressure_array, total_pressure_array)
	call compute_u_t(full_length, capital_l_function_array, g_phiphi_array, g_tphi_array, g_tt_array, l_array, u_t_array)
	call compute_u_phi(full_length, u_t_array, u_phi_array, l_array)
	call compute_u_t_con(full_length, g_phiphi_array, g_tphi_array, g_tt_array, l_array, u_t_array, u_t_con_array)
	call compute_u_phi_con(full_length, g_phiphi_array, g_tphi_array, g_tt_array, l_array, u_t_con_array, u_phi_con_array)
	call compute_perimeteral_coordinate(full_length, r_coord_array, perimeteral_coordinate_array, g_phiphi_array, &
	theta_array)
	call compute_peri_cartesian_coordinates(full_length, peri_r_cart_array, peri_z_cart_array, &
	perimeteral_coordinate_array, theta_array)

	call compute_BL_coordinate(full_length, r_coord_array, BL_r_coordinate_array, a, R_H_BL)
	call compute_BL_cartesian_coordinates(full_length, BL_r_cart_array, BL_z_cart_array, &
	BL_r_coordinate_array, theta_array)

	call print_radial_specific_enthalpy(full_length, specific_enthalpy_array, r_cart_array, r_int_index)
	call print_radial_specific_internal_energy(full_length, specific_internal_energy_array, r_cart_array, r_int_index)
	call print_radial_density(full_length, density_array, r_cart_array, r_int_index, rho_c)
	call print_radial_total_pressure(full_length, total_pressure_array, r_cart_array, r_int_index)
	call print_radial_mag_pressure(full_length, mag_pressure_array, r_cart_array, r_int_index)
	call print_radial_pressure(full_length, pressure_array, r_cart_array, r_int_index)
	call write_density_to_file(full_length, r_cart_array, z_cart_array, density_array, rho_c)
	call write_pressure_to_file(full_length, r_cart_array, z_cart_array, pressure_array)
	call write_mag_pressure_to_file(full_length, r_cart_array, z_cart_array, mag_pressure_array)
	call write_total_pressure_to_file(full_length, r_cart_array, z_cart_array, total_pressure_array)
	call print_perimeteral_radial_density(full_length, density_array, peri_r_cart_array, r_int_index, rho_c)
	call print_perimeteral_radial_pressure(full_length, pressure_array, peri_r_cart_array, r_int_index)
	call print_peri_radial_mag_pressure(full_length, mag_pressure_array, peri_r_cart_array, r_int_index)
	call print_peri_radial_specific_enthalpy(full_length, specific_enthalpy_array, peri_r_cart_array, r_int_index)
	call print_peri_radial_specific_internal_energy(full_length, specific_internal_energy_array, &
	peri_r_cart_array, r_int_index)
	call print_peri_radial_total_pressure(full_length, total_pressure_array, peri_r_cart_array, r_int_index)
	call write_peri_density_to_file(full_length, peri_r_cart_array, peri_z_cart_array, density_array&
	, perimeteral_coordinate_array, rho_c)

	call compute_Ttt_mixed_array(full_length, density_array, pressure_array, mag_pressure_array, &
	specific_enthalpy_array, g_tt_array, g_tphi_array, g_phiphi_array, l_array, Ttt_mixed_array)
	call compute_Ttphi_mixed_array(full_length, density_array, specific_enthalpy_array, &
	g_tt_array, g_tphi_array, g_phiphi_array, l_array, Ttphi_mixed_array)
	call compute_Trr_mixed_array(full_length, pressure_array, mag_pressure_array, Trr_mixed_array)
	call compute_Tthetatheta_mixed_array(full_length, pressure_array, mag_pressure_array, Tthetatheta_mixed_array)
	call compute_Tphiphi_mixed_array(full_length, density_array, pressure_array, mag_pressure_array, &
	specific_enthalpy_array, g_tt_array, g_tphi_array, g_phiphi_array, l_array, Tphiphi_mixed_array)
	call compute_rho_torus_array(full_length, density_array, pressure_array, mag_pressure_array, &
	specific_enthalpy_array, g_tt_array, g_tphi_array, g_phiphi_array, l_array, rho_torus_array)
	call compute_Total_energy_density_mixed_array(full_length, Ttt_mixed_array, Trr_mixed_array, Tthetatheta_mixed_array, &
	Tphiphi_mixed_array, Total_energy_density_array, rho_torus_array)

	call print_radial_total_energy(full_length, Total_energy_density_array, r_cart_array, r_int_index)
	call print_perimeteral_radial_total_energy(full_length, Total_energy_density_array, peri_r_cart_array, r_int_index)
	call print_radial_total_ang_mom(full_length, Ttphi_mixed_array, r_cart_array, r_int_index)
	call print_perimeteral_radial_total_ang_mom(full_length, Ttphi_mixed_array, peri_r_cart_array, r_int_index)

	call write_total_energy_density_to_file(full_length, r_cart_array, z_cart_array, &
	Total_energy_density_array)
	call write_peri_total_energy_density_to_file(full_length, peri_r_cart_array, peri_z_cart_array, &
	Total_energy_density_array)
	call write_total_ang_mom_density_to_file(full_length, r_cart_array, z_cart_array, &
	Ttphi_mixed_array)
	call write_peri_total_ang_mom_density_to_file(full_length, peri_r_cart_array, peri_z_cart_array, &
	Ttphi_mixed_array)
	call compute_angular_velocity_distribution(full_length, u_t_con_array, u_phi_con_array, angular_velocity_array)
	call compute_disc_total_mass(full_length, r_coord_array, theta_array, r_H, g_tt_array, g_tphi_array, &
	g_phiphi_array, g_rr_array, g_thetatheta_array, differential_mass_array, Total_energy_density_array, density_array, &
	rho_c)
	call compute_disc_rest_mass(full_length, r_coord_array, theta_array, r_H, g_tt_array, g_tphi_array, &
	g_phiphi_array, g_rr_array, g_thetatheta_array, differential_rest_mass_array, density_array, u_t_con_array, &
	rho_c)
	call write_differential_mass_array_to_file(full_length, r_coord_array, theta_array, differential_mass_array)
	call write_angular_velocity_distribution_to_file(full_length, r_cart_array, z_cart_array, angular_velocity_array, &
		density_array)
	call write_differential_rest_mass_array_to_file(full_length, r_coord_array, theta_array, differential_rest_mass_array)

	perimeteral_r_c = peri_r_center
	! print *, "    perimeteral_r_c = ", perimeteral_r_c, "peri_r_center = ", peri_r_center

	! print *, "    W_c: ", potential_array(r_c_index), "at theta = ", theta_array(r_c_index), "with index = ", r_c_index

	! print *, "    p_c: ", p_c
	! Retain p_c evaluated at the physical center.
	r_c = r_center
	! print *, "    p_c: ", p_c, "at r = ", r_center
	! print *, "    mag_p_c: ", mag_p_c
	! Retain mag_p_c evaluated at the physical center.
	! print *, "    mag_p_c: ", mag_p_c, "at r = ", r_center
	! Retain rho_c evaluated at the physical center.
	! print *, "    rho_c: ", rho_c, "at r = ", r_center
	! print *, h_c
	! Retain h_c evaluated at the physical center.
	! print *, "    h_c: ", h_c, "at r = ", r_center
	! Retain epsilon_c evaluated at the physical center.
	! print *, "    epsilon_c: ", epsilon_c, "at r = ", r_center
	! print *, "    (u_t_cov, u_t_con, u_phi_cov, u_phi_con) at center = ", u_t_array(r_c_index), &
	! u_t_con_array(r_c_index), u_phi_array(r_c_index), u_phi_con_array(r_c_index)
	! print *, "    normalization test: ", u_t_array(r_c_index) * u_t_con_array(r_c_index)&
	!  + u_phi_array(r_c_index) * u_phi_con_array(r_c_index)
	write(42, *) equatorial_value(full_length, r_length, r_coord_array, &
		angular_velocity_array, r_center, r_c_index)

	call print_other_values(p_c, mag_p_c, r_H, l_k_H, l_k_ADM, rho_c, gamma, q, mag_beta_c, &
	r_int, r_int_max, r_center, h_c, epsilon_c, peri_r_center, peri_r_int, W_int, W_int_max, W_center, &
	K, alpha, a_par, a, a_star, a_star_H)

	write(31, *) peri_r_center
	write(32, *) peri_r_int
	open(unit = 75, file="BL_radial_total_pressure.dat")
	open(unit = 76, file="BL_radial_mag_pressure.dat")
	open(unit = 77, file="BL_radial_pressure.dat")
	open(unit = 78, file="BL_radial_density.dat")
	open(unit = 79, file="BL_density.dat")

	call print_BL_radial_total_pressure(full_length, total_pressure_array, BL_r_cart_array, r_int_index)
	call print_BL_radial_mag_pressure(full_length, mag_pressure_array, BL_r_cart_array, r_int_index)
	call print_BL_radial_pressure(full_length, pressure_array, BL_r_cart_array, r_int_index)
	call print_BL_radial_density(full_length, density_array, BL_r_cart_array, r_int_index)
	call write_BL_density_to_file(full_length, BL_r_cart_array, BL_z_cart_array, density_array)

	call compute_lapse_function(full_length, lapse_function_array, g_tt_array, g_tphi_array, g_phiphi_array)
	call compute_shift_vector_phi_con(full_length, shift_vector_array, g_tphi_array, g_phiphi_array)
	call compute_lorentz_factor(full_length, lorentz_factor_array, lapse_function_array, u_t_con_array, density_array)
	call compute_v_phi_con(full_length, u_phi_con_array, v_phi_con_array, lapse_function_array, shift_vector_array, &
	lorentz_factor_array, density_array)
	call compute_xi(full_length, xi_array, density_array, specific_enthalpy_array, lorentz_factor_array)
	call compute_four_b_phi_con(full_length, four_vector_b_phi_con_array, mag_pressure_array, g_tt_array, &
	g_tphi_array, g_phiphi_array, l_array)
	call compute_four_b_0_con(full_length, four_vector_b_0_con_array, four_vector_b_phi_con_array, l_array)
	! call write_BHAC_out(full_length, BL_r_coordinate_array, theta_array, density_array, pressure_array, &
	! 	v_phi_con_array, B_phi_con_array, lorentz_factor_array , xi_array, theta_length, r_length)
	call write_BHAC_out(full_length, BL_r_coordinate_array, theta_array, density_array, pressure_array, &
		v_phi_con_array, four_vector_b_phi_con_array, four_vector_b_0_con_array,lorentz_factor_array ,&
		 xi_array, theta_length, r_length, n_extra, extra_r_BL_coord_array)

	close(1)
	close(2)
	close(3)
	close(4)
	close(5)
	close(8)
	close(9)
	close(10)
	close(11)
	close(12)
	close(13)
	close(14)
	close(15)
	close(16)
	close(17)
	close(18)
	close(24)
	close(25)
	close(26)
	close(27)
	close(28)
	close(29)
	close(30)
	close(31)
	close(32)
	close(33)
	close(34)
	close(35)
	close(36)
	close(37)
	close(38)
	close(39)
	close(40)
	close(42)
	close(43)
	close(44)
	close(45)
	close(46)
	close(75)
	close(76)
	close(77)
	close(78)
	close(79)
	close(72)


end program compute_disk

function cubic_radial_value(x, y, radius)
    implicit none
    double precision :: x(4), y(4), radius, cubic_radial_value, weight
    integer :: i, j
    cubic_radial_value = 0.0d0
    do i = 1, 4
        if (radius == x(i)) then
            cubic_radial_value = y(i)
            return
        end if
    end do
    do i = 1, 4
        weight = 1.0d0
        do j = 1, 4
            if (j /= i) weight = weight*(radius-x(j))/(x(i)-x(j))
        end do
        cubic_radial_value = cubic_radial_value + weight*y(i)
    end do
end function cubic_radial_value

function equatorial_value(full_length, r_length, radii, values, radius, nearest_index)
    implicit none
    integer :: full_length, r_length, nearest_index, first
    double precision :: radii(full_length), values(full_length), radius, equatorial_value
    double precision :: cubic_radial_value
    if (r_length < 4) error stop "At least four radial nodes are required for interpolation"
    first = max(full_length-r_length+1, min(nearest_index-1, full_length-3))
    equatorial_value = cubic_radial_value(radii(first:first+3), values(first:first+3), radius)
end function equatorial_value



subroutine compute_BL_coordinate_extra_array(n_extra, inner_grid_index, x_diff, extra_r_BL_coord_array, a, R_H_BL, r_H)

	use statdisk_disk_globals

	implicit none

	integer :: x_diff_int_index, n_extra, inner_grid_index
	integer :: grid_index
	double precision :: current_x, compactified_to_r, x_diff
	double precision, dimension(1:n_extra) :: extra_r_BL_coord_array
	double precision :: a, R_H_BL, r_H
	double precision :: current_BL_r_coordinate, current_r_coord, transformation_to_BL_coordinates

	do x_diff_int_index = 1, n_extra

	    grid_index = inner_grid_index + x_diff_int_index - 1
	    current_x = dble(grid_index)*x_diff

	    current_r_coord = compactified_to_r(current_x, r_H)

	    current_BL_r_coordinate = transformation_to_BL_coordinates( &
	        current_r_coord, R_H_BL, a)

	    extra_r_BL_coord_array(x_diff_int_index) = &
	        current_BL_r_coordinate

	end do
	
end subroutine compute_BL_coordinate_extra_array


subroutine write_BHAC_out(full_length, BL_r_coordinate_array, theta_array, density_array, pressure_array, v_phi_con_array, &
	four_vector_b_phi_con_array, four_vector_b_0_con_array, lorentz_factor_array, xi_array, theta_length, r_length,&
	n_extra, extra_r_BL_coord_array)

	use statdisk_disk_globals

	implicit none

	integer :: full_length, theta_index, theta_length, radial_index, r_length, full_length_index
	integer :: n_extra, x_diff_int_index
	double precision, dimension(1:full_length) :: BL_r_coordinate_array
	double precision, dimension(1: n_extra) :: extra_r_BL_coord_array
	double precision, dimension(1:full_length) :: theta_array
	double precision, dimension(1:full_length) :: density_array
	double precision, dimension(1:full_length) :: pressure_array
	double precision, dimension(1:full_length) :: v_phi_con_array
	double precision, dimension(1:full_length) :: four_vector_b_phi_con_array
	double precision, dimension(1:full_length) :: four_vector_b_0_con_array
	double precision, dimension(1:full_length) :: lorentz_factor_array
	double precision, dimension(1:full_length) :: xi_array
	double precision :: current_r, current_theta, current_density, current_pressure, current_v_phi_con, prev_theta
	double precision :: current_four_vector_b_phi_con, current_four_vector_b_0_con, current_lorentz_factor,current_xi
	double precision :: current_r_extra

	prev_theta = -1.d0

	do full_length_index = 1, full_length, 1
		
		current_r = BL_r_coordinate_array(full_length_index)
		current_theta = theta_array(full_length_index)
		if (current_theta .ne. prev_theta) then

			do x_diff_int_index = 1, n_extra, 1

				current_r_extra = extra_r_BL_coord_array(x_diff_int_index)
				current_density = 0.d0
				current_pressure = 0.d0
				current_v_phi_con = 0.d0
				current_lorentz_factor = 1.0d0
				current_four_vector_b_phi_con = 0.0d0
				current_four_vector_b_0_con = 0.0d0
				current_xi = 0.0d0
				write(72, *) current_r_extra, current_theta, current_density, 0.0d0, 0.0d0, current_lorentz_factor*current_v_phi_con, &
				current_pressure, 0.0d0, 0.0d0, current_four_vector_b_phi_con, 0.0d0, current_four_vector_b_0_con, &
				current_lorentz_factor, current_xi

			end do

		end if


		current_density = density_array(full_length_index)
		current_pressure = pressure_array(full_length_index)
		current_v_phi_con = v_phi_con_array(full_length_index)
		current_four_vector_b_phi_con = four_vector_b_phi_con_array(full_length_index)
		current_four_vector_b_0_con = four_vector_b_0_con_array(full_length_index)
		current_lorentz_factor = lorentz_factor_array(full_length_index)
		current_xi = xi_array(full_length_index)

		if (current_density <= rho_export_cutoff .or. current_theta <= 1.0d-17) then

			current_density = 0.d0
			current_pressure = 0.d0
			current_v_phi_con = 0.d0
			current_lorentz_factor = 1.0d0
			current_four_vector_b_phi_con = 0.0d0
			current_four_vector_b_0_con = 0.0d0
			current_xi = 0.0d0

		else

		end if


		write(72, *) current_r, current_theta, current_density, 0.0d0, 0.0d0, current_lorentz_factor*current_v_phi_con, &
		current_pressure, 0.0d0, 0.0d0, current_four_vector_b_phi_con, 0.0d0, current_four_vector_b_0_con, &
		current_lorentz_factor, current_xi
		prev_theta = current_theta


	end do

do theta_index = 2, theta_length, 1

    do radial_index = 1, r_length, 1

        full_length_index = &
            (theta_length - theta_index)*r_length + radial_index

        current_r = BL_r_coordinate_array(full_length_index)
        current_theta = theta_array(full_length_index)

        if (radial_index .eq. 1) then

            do x_diff_int_index = 1, n_extra, 1

                current_r_extra = extra_r_BL_coord_array(x_diff_int_index)

                write(72, *) current_r_extra, pi-current_theta, &
                    0.0d0, 0.0d0, 0.0d0, 0.0d0, &
                    0.0d0, 0.0d0, 0.0d0, 0.0d0, &
                    0.0d0, 0.0d0, 1.0d0, 0.0d0

            end do

        end if

        current_density = density_array(full_length_index)
        current_pressure = pressure_array(full_length_index)
        current_v_phi_con = v_phi_con_array(full_length_index)
        current_four_vector_b_phi_con = &
            four_vector_b_phi_con_array(full_length_index)
        current_four_vector_b_0_con = &
            four_vector_b_0_con_array(full_length_index)
        current_lorentz_factor = lorentz_factor_array(full_length_index)
        current_xi = xi_array(full_length_index)
        if (current_density <= rho_export_cutoff .or. current_theta <= 1.0d-17) then

			current_lorentz_factor = 1.d0
			current_v_phi_con = 0.0d0
			current_four_vector_b_phi_con = 0.0d0
			current_four_vector_b_0_con = 0.0d0
			current_xi = 0.0d0
			current_density = 0.0d0
			current_pressure = 0.0d0

		else

		end if
        current_theta = pi - current_theta

        write(72, *) current_r, current_theta, current_density, &
            0.0d0, 0.0d0, current_lorentz_factor*current_v_phi_con, &
            current_pressure, 0.0d0, 0.0d0, &
            current_four_vector_b_phi_con, 0.0d0, &
            current_four_vector_b_0_con, &
            current_lorentz_factor, current_xi

    end do

end do

end subroutine write_BHAC_out

subroutine compute_v_phi_con(full_length, u_phi_con_array, v_phi_con_array, lapse_function_array, shift_vector_array, &
	lorentz_factor_array, density_array)

	use statdisk_disk_globals

	implicit none

	integer :: full_length, full_length_index
	double precision, dimension(1:full_length) :: v_phi_con_array
	double precision, dimension(1:full_length) :: u_phi_con_array
	double precision, dimension(1:full_length) :: lapse_function_array
	double precision, dimension(1:full_length) :: shift_vector_array
	double precision, dimension(1:full_length) :: lorentz_factor_array
	double precision, dimension(1:full_length) :: density_array
	double precision :: v_phi_con, current_lapse_function, current_shift_vector, current_lorentz_factor, &
	current_density, current_v_phi_con, current_u_phi_con

	do full_length_index = 1, full_length

		current_lapse_function = lapse_function_array(full_length_index)
		current_lorentz_factor = lorentz_factor_array(full_length_index)
		current_shift_vector = shift_vector_array(full_length_index)
		current_u_phi_con = u_phi_con_array(full_length_index)
		current_density = density_array(full_length_index)

		if (current_density <= rho_export_cutoff) then

			v_phi_con_array(full_length_index) = 0.d0

		else

			v_phi_con_array(full_length_index) = v_phi_con(current_u_phi_con, current_lorentz_factor, &
				current_shift_vector, current_lapse_function)

		end if

	end do
	
end subroutine compute_v_phi_con

subroutine compute_four_b_phi_con(full_length, four_vector_b_phi_con_array, mag_pressure_array, g_tt_array, &
	g_tphi_array, g_phiphi_array, l_array)

	use statdisk_disk_globals

	implicit none

	integer :: full_length, full_length_index
	double precision, dimension(1:full_length) :: four_vector_b_phi_con_array
	double precision, dimension(1:full_length) :: mag_pressure_array
	double precision, dimension(1:full_length) :: g_tt_array
	double precision, dimension(1:full_length) :: g_tphi_array
	double precision, dimension(1:full_length) :: g_phiphi_array
	double precision, dimension(1:full_length) :: l_array
	double precision :: four_vector_b_phi_con, current_mag_pressure, current_g_tt, current_g_tphi, &
	current_g_phiphi, current_l

	do full_length_index = 1, full_length

		current_mag_pressure = mag_pressure_array(full_length_index)
		current_g_tt = g_tt_array(full_length_index)
		current_g_tphi = g_tphi_array(full_length_index)
		current_g_phiphi = g_phiphi_array(full_length_index)
		current_l = l_array(full_length_index)


		! Avoid 0/0 on the axis and in unmagnetized vacuum cells.
		if (current_mag_pressure <= 0.0d0) then
			four_vector_b_phi_con_array(full_length_index) = 0.0d0
		else
			four_vector_b_phi_con_array(full_length_index) = four_vector_b_phi_con(current_mag_pressure, current_g_tt,&
			 current_g_tphi, current_g_phiphi, current_l)
		end if

	end do
	
end subroutine compute_four_b_phi_con

subroutine compute_four_b_0_con(full_length, four_vector_b_0_con_array, four_vector_b_phi_con_array, l_array)

	use statdisk_disk_globals

	implicit none

	integer :: full_length, full_length_index
	double precision, dimension(1:full_length) :: four_vector_b_phi_con_array
	double precision, dimension(1:full_length) :: four_vector_b_0_con_array
	double precision, dimension(1:full_length) :: l_array
	double precision :: four_vector_b_0_con, current_four_vector_b_phi_con, current_g_tt, current_l

	do full_length_index = 1, full_length

		current_four_vector_b_phi_con = four_vector_b_phi_con_array(full_length_index)
		current_l = l_array(full_length_index)

		four_vector_b_0_con_array(full_length_index) = four_vector_b_0_con(current_four_vector_b_phi_con ,current_l)

	end do
	
end subroutine compute_four_b_0_con


subroutine compute_B_phi_con(full_length, B_phi_con_array, lapse_function_array, mag_pressure_array, g_tt_array, &
	g_tphi_array, g_phiphi_array, l_array, u_t_array)

	use statdisk_disk_globals

	implicit none

	integer :: full_length, full_length_index
	double precision, dimension(1:full_length) :: B_phi_con_array
	double precision, dimension(1:full_length) :: lapse_function_array
	double precision, dimension(1:full_length) :: mag_pressure_array
	double precision, dimension(1:full_length) :: g_tt_array
	double precision, dimension(1:full_length) :: g_tphi_array
	double precision, dimension(1:full_length) :: g_phiphi_array
	double precision, dimension(1:full_length) :: l_array
	double precision, dimension(1:full_length) :: u_t_array
	double precision :: B_phi_con, current_lapse_function, current_mag_pressure, current_g_tt, current_g_tphi, &
	current_g_phiphi, current_l, current_u_t

	do full_length_index = 1, full_length

		current_lapse_function = lapse_function_array(full_length_index)
		current_mag_pressure = mag_pressure_array(full_length_index)
		current_g_tt = g_tt_array(full_length_index)
		current_g_tphi = g_tphi_array(full_length_index)
		current_g_phiphi = g_phiphi_array(full_length_index)
		current_l = l_array(full_length_index)
		current_u_t = u_t_array(full_length_index)

		B_phi_con_array(full_length_index) = B_phi_con(current_lapse_function, current_mag_pressure, current_g_tt,&
		 current_g_tphi, current_g_phiphi, current_l, current_u_t)

	end do
	
end subroutine compute_B_phi_con


subroutine compute_xi(full_length, xi_array, density_array, specific_enthalpy_array, lorentz_factor_array)

	use statdisk_disk_globals

	implicit none

	integer :: full_length, full_length_index
	double precision, dimension(1:full_length) :: xi_array
	double precision, dimension(1:full_length) :: lorentz_factor_array
	double precision, dimension(1:full_length) :: specific_enthalpy_array
	double precision, dimension(1:full_length) :: density_array
	double precision :: xi, current_density, current_specific_enthalpy, current_lorentz_factor

	do full_length_index = 1, full_length

		current_density = density_array(full_length_index)
		current_specific_enthalpy = specific_enthalpy_array(full_length_index)
		current_lorentz_factor = lorentz_factor_array(full_length_index)

		if (current_density < rho_export_cutoff) then
			xi_array(full_length_index) = 0.d0
		else

			xi_array(full_length_index) = xi(current_density, current_specific_enthalpy, current_lorentz_factor)

		end if

	end do
	
end subroutine compute_xi

subroutine compute_lorentz_factor(full_length, lorentz_factor_array, lapse_function_array, u_t_con_array, density_array)

	use statdisk_disk_globals

	implicit none

	integer :: full_length, full_length_index
	double precision, dimension(1:full_length) :: lorentz_factor_array
	double precision, dimension(1:full_length) :: lapse_function_array
	double precision, dimension(1:full_length) :: u_t_con_array
	double precision, dimension(1:full_length) :: density_array
	double precision :: lorentz_factor, current_lapse_function, current_u_t_con, current_density

	do full_length_index = 1, full_length

		current_lapse_function = lapse_function_array(full_length_index)
		current_u_t_con = u_t_con_array(full_length_index)
		current_density = density_array(full_length_index)

		if (current_density <= rho_export_cutoff) then
			lorentz_factor_array(full_length_index) = 1.0d0
		else

			lorentz_factor_array(full_length_index) = lorentz_factor(current_lapse_function, current_u_t_con)

		end if

		
	end do
	
end subroutine compute_lorentz_factor

subroutine compute_shift_vector_phi_con(full_length, shift_vector_array, g_tphi_array, g_phiphi_array)

	use statdisk_disk_globals

	implicit none

	integer :: full_length, full_length_index
	double precision, dimension(1:full_length) :: shift_vector_array
	double precision, dimension(1:full_length) :: g_tphi_array
	double precision, dimension(1:full_length) :: g_phiphi_array
	double precision :: shift_vector_phi_con
	double precision :: shift_vector, current_g_tphi, current_g_phiphi

	do full_length_index = 1, full_length

		current_g_tphi = g_tphi_array(full_length_index)
		current_g_phiphi = g_phiphi_array(full_length_index)


		shift_vector_array(full_length_index) = shift_vector_phi_con(current_g_tphi, current_g_phiphi)

	end do
	
end subroutine compute_shift_vector_phi_con

subroutine compute_lapse_function(full_length, lapse_function_array, g_tt_array, g_tphi_array, g_phiphi_array)

	use statdisk_disk_globals

	implicit none

	integer :: full_length, full_length_index
	double precision, dimension(1:full_length) :: lapse_function_array
	double precision, dimension(1:full_length) :: g_tt_array
	double precision, dimension(1:full_length) :: g_tphi_array
	double precision, dimension(1:full_length) :: g_phiphi_array
	double precision :: lapse_function, current_g_tt, current_g_tphi, current_g_phiphi

	do full_length_index = 1, full_length

		current_g_tt = g_tt_array(full_length_index)
		current_g_tphi = g_tphi_array(full_length_index)
		current_g_phiphi = g_phiphi_array(full_length_index)


		lapse_function_array(full_length_index) = lapse_function(current_g_tt, current_g_tphi, current_g_phiphi)

	end do
	
end subroutine compute_lapse_function

subroutine compute_BL_coordinate(full_length, r_coord_array, BL_r_coordinate_array, a, R_H_BL)

	use statdisk_disk_globals

	implicit none

	integer :: full_length, full_length_index
	double precision, dimension(1:full_length) :: BL_r_coordinate_array
	double precision, dimension(1:full_length) :: r_coord_array
	double precision :: a, R_H_BL
	double precision :: current_BL_r_coordinate, current_r_coord, transformation_to_BL_coordinates

	do full_length_index = 1, full_length

		current_r_coord = r_coord_array(full_length_index)

		current_BL_r_coordinate = transformation_to_BL_coordinates(current_r_coord, R_H_BL, a)

		BL_r_coordinate_array(full_length_index) = current_BL_r_coordinate

	end do
	
end subroutine compute_BL_coordinate


subroutine compute_BL_cartesian_coordinates(full_length, BL_r_cart_array, BL_z_cart_array, &
	BL_r_coordinate_array, theta_array)

	implicit none

	integer :: full_length, full_length_index
	double precision, dimension(1:full_length) :: BL_r_cart_array
	double precision, dimension(1:full_length) :: BL_z_cart_array
	double precision, dimension(1:full_length) :: BL_r_coordinate_array
	double precision, dimension(1:full_length) :: theta_array
	double precision :: current_BL_r_cart, current_BL_z_cart
	double precision :: current_BL_r, current_theta

	do full_length_index = 1, full_length, 1
		current_BL_r = BL_r_coordinate_array(full_length_index)
		current_theta = theta_array(full_length_index)

		current_BL_r_cart = current_BL_r * Sin(current_theta)
		current_BL_z_cart = current_BL_r * Cos(current_theta)

		BL_r_cart_array(full_length_index) = current_BL_r_cart
		BL_z_cart_array(full_length_index) = current_BL_z_cart

	end do

end subroutine compute_BL_cartesian_coordinates

subroutine write_BL_density_to_file(full_length, r_cart_array, z_cart_array, density_array)

	use statdisk_disk_globals, only: rho_export_cutoff

	implicit none

	integer :: full_length, full_length_index
	double precision, dimension(1:full_length) :: r_cart_array
	double precision, dimension(1:full_length) :: z_cart_array
	double precision, dimension(1:full_length) :: density_array
	double precision :: current_r_cart, current_z_cart, current_density

	do full_length_index = 1, full_length, 1
		
		current_r_cart = r_cart_array(full_length_index)
		current_z_cart = z_cart_array(full_length_index)
		current_density = density_array(full_length_index)

		if (current_density == current_density) then

			if (current_r_cart <= 1.0d-8) then

				current_r_cart = 0.d0

			end if

			if (current_z_cart <= 1.0d-8) then

				current_z_cart = 0.d0

			end if

			if (current_density <= rho_export_cutoff) then

				current_density = 0.d0

			end if

			if (current_density > 0) then

				write(79, *) current_r_cart, current_z_cart, current_density

			else 

			end if

		else 

		end if

	end do

end subroutine write_BL_density_to_file

subroutine print_BL_radial_density(full_length, density_array, r_cart_array, r_int_index)

	use statdisk_disk_globals

	implicit none

	integer :: full_length, full_length_index, r_int_index
	double precision, dimension(1:full_length) :: density_array
	double precision, dimension(1:full_length) :: r_cart_array
	double precision :: current_density, current_r_cart

	do full_length_index = r_int_index, full_length, 1

		current_density = density_array(full_length_index)
		current_r_cart = r_cart_array(full_length_index)

		if (current_density == current_density) then

			if (current_density >= 1.0d-17) then

				write(78, *) current_r_cart, current_density

			else

			end if

		end if
		
	end do

end subroutine print_BL_radial_density

subroutine print_BL_radial_pressure(full_length, pressure_array, r_cart_array, r_int_index)

	use statdisk_disk_globals

	implicit none

	integer :: full_length, full_length_index, r_int_index
	double precision, dimension(1:full_length) :: pressure_array
	double precision, dimension(1:full_length) :: r_cart_array
	double precision :: current_pressure, current_r_cart

	do full_length_index = r_int_index, full_length, 1

		current_pressure = pressure_array(full_length_index)
		current_r_cart = r_cart_array(full_length_index)

		if (current_pressure == current_pressure) then
			write(77, *) current_r_cart, current_pressure
		end if
		
	end do

end subroutine print_BL_radial_pressure

subroutine print_BL_radial_mag_pressure(full_length, mag_pressure_array, r_cart_array, r_int_index)

	use statdisk_disk_globals

	implicit none

	integer :: full_length, full_length_index, r_int_index
	double precision, dimension(1:full_length) :: mag_pressure_array
	double precision, dimension(1:full_length) :: r_cart_array
	double precision :: current_mag_pressure, current_r_cart

	do full_length_index = r_int_index, full_length, 1

		current_mag_pressure = mag_pressure_array(full_length_index)
		current_r_cart = r_cart_array(full_length_index)

		if (current_mag_pressure == current_mag_pressure) then

			write(76, *) current_r_cart, current_mag_pressure

		end if
		
	end do

end subroutine print_BL_radial_mag_pressure

subroutine print_BL_radial_total_pressure(full_length, total_pressure_array, r_cart_array, r_int_index)

	use statdisk_disk_globals

	implicit none

	integer :: full_length, full_length_index, r_int_index
	double precision, dimension(1:full_length) :: total_pressure_array
	double precision, dimension(1:full_length) :: r_cart_array
	double precision :: current_total_pressure, current_r_cart

	do full_length_index = r_int_index, full_length, 1

		current_total_pressure = total_pressure_array(full_length_index)
		current_r_cart = r_cart_array(full_length_index)

		if (current_total_pressure == current_total_pressure) then
			write(75, *) current_r_cart, current_total_pressure
		end if
		
	end do

end subroutine print_BL_radial_total_pressure

subroutine write_differential_rest_mass_array_to_file(full_length, r_coord_array, theta_array, differential_rest_mass_array)

	implicit none

	integer full_length, full_length_index
	double precision, dimension(1:full_length) :: r_coord_array
	double precision, dimension(1:full_length) :: theta_array
	double precision, dimension(1:full_length) :: differential_rest_mass_array
	double precision :: current_r_coord, current_theta, current_differential_rest_mass, mirror_theta

	do full_length_index = 1, full_length, 1

		current_theta = theta_array(full_length_index)
		current_r_coord = r_coord_array(full_length_index)
		current_differential_rest_mass = differential_rest_mass_array(full_length_index)
		write(46, *) current_r_coord, current_theta, current_differential_rest_mass

	end do

end subroutine write_differential_rest_mass_array_to_file

subroutine write_differential_mass_array_to_file(full_length, r_coord_array, theta_array, differential_mass_array)

	implicit none

	integer full_length, full_length_index
	double precision, dimension(1:full_length) :: r_coord_array
	double precision, dimension(1:full_length) :: theta_array
	double precision, dimension(1:full_length) :: differential_mass_array
	double precision :: current_r_coord, current_theta, current_differential_mass, mirror_theta

	do full_length_index = 1, full_length, 1

		current_theta = theta_array(full_length_index)
		current_r_coord = r_coord_array(full_length_index)
		current_differential_mass = differential_mass_array(full_length_index)
		write(44, *) current_r_coord, current_theta, current_differential_mass

	end do

end subroutine write_differential_mass_array_to_file

subroutine write_angular_velocity_distribution_to_file(full_length, r_cart_array, z_cart_array, angular_velocity_array, &
	density_array)

	implicit none

	integer full_length, full_length_index
	double precision, dimension(1:full_length) :: r_cart_array
	double precision, dimension(1:full_length) :: z_cart_array
	double precision, dimension(1:full_length) :: density_array
	double precision, dimension(1:full_length) :: angular_velocity_array
	double precision :: current_r_cart, current_z_cart, current_angular_velocity, current_density

	do full_length_index = 1, full_length, 1

		current_density = density_array(full_length_index)
		if (current_density > 0) then

			current_r_cart = r_cart_array(full_length_index)
			current_z_cart = z_cart_array(full_length_index)
			current_angular_velocity = angular_velocity_array(full_length_index)

			write(45, *) current_r_cart, current_z_cart, current_angular_velocity

		end if

	end do

end subroutine write_angular_velocity_distribution_to_file

subroutine compute_angular_velocity_distribution(full_length, u_t_con_array, u_phi_con_array, angular_velocity_array)

	implicit none

	integer :: full_length, full_length_index
	double precision, dimension(1:full_length) :: u_t_con_array
	double precision, dimension(1:full_length) :: u_phi_con_array
	double precision, dimension(1:full_length) :: angular_velocity_array
	double precision :: current_u_t_con, current_u_phi_con, current_angular_velocity

	do full_length_index = 1, full_length, 1

		current_u_t_con = u_t_con_array(full_length_index)

		if (current_u_t_con > 0.d0) then

			current_u_phi_con = u_phi_con_array(full_length_index)
			current_angular_velocity = current_u_phi_con / current_u_t_con

		else

			current_angular_velocity = 0.d0

		end if

		angular_velocity_array(full_length_index) = current_angular_velocity

	end do

end subroutine compute_angular_velocity_distribution

subroutine compute_disc_rest_mass(full_length, r_coord_array, theta_array, r_H, g_tt_array, g_tphi_array, &
	g_phiphi_array, g_rr_array, g_thetatheta_array, differential_rest_mass_array, density_array, u_t_con_array, &
	rho_c)

	use statdisk_disk_globals, only: mass_density_cutoff

	implicit none

	integer :: full_length, full_length_index
	double precision, dimension(1:full_length) :: r_coord_array
	double precision, dimension(1:full_length) :: theta_array
	double precision, dimension(1:full_length) :: g_tt_array
	double precision, dimension(1:full_length) :: g_tphi_array
	double precision, dimension(1:full_length) :: g_phiphi_array
	double precision, dimension(1:full_length) :: g_rr_array
	double precision, dimension(1:full_length) :: g_thetatheta_array
	double precision, dimension(1:full_length) :: u_t_con_array
	double precision, dimension(1:full_length) :: density_array
	double precision, dimension(1:full_length) :: differential_rest_mass_array
	double precision :: compute_F0, compute_F1, compute_F2, compute_W, volume_element
	double precision :: r_H
	double precision :: current_r, current_theta, current_g_tt, current_g_tphi, current_g_phiphi
	double precision :: current_g_rr, current_g_thetatheta
	double precision :: current_F0, current_F1, current_F2, current_W, current_volume_element
	double precision :: current_u_t_con, current_density, density_threshold
	double precision :: current_differential_rest_mass, rho_c

	density_threshold = mass_density_cutoff * rho_c
	current_differential_rest_mass = 0.d0

	do full_length_index = 1, full_length, 1

		current_differential_rest_mass = 0.d0
		current_r = r_coord_array(full_length_index)
		current_theta = theta_array(full_length_index)
		current_density = density_array(full_length_index)          

		if (current_density < density_threshold) then

			current_differential_rest_mass = 0.d0

		else if (current_theta < 1.0d-6 .or. current_r == r_H) then

			current_differential_rest_mass = 0.d0

		else
			current_g_tt = g_tt_array(full_length_index)
			current_g_tphi = g_tphi_array(full_length_index)
			current_g_phiphi = g_phiphi_array(full_length_index)
			current_g_rr = g_rr_array(full_length_index)
			current_g_thetatheta = g_thetatheta_array(full_length_index)
			current_u_t_con = u_t_con_array(full_length_index)
			if (current_g_tphi**2-current_g_tt*current_g_phiphi<=0d0.or. &
				current_g_rr<=0d0.or.current_g_thetatheta<=0d0) &
				error stop "Invalid active metric volume element"
			current_volume_element = sqrt(current_g_tphi**2-current_g_tt*current_g_phiphi)* &
				sqrt(current_g_rr)*sqrt(current_g_thetatheta)

			current_differential_rest_mass = current_density * current_u_t_con * current_volume_element

		end if

	differential_rest_mass_array(full_length_index) = current_differential_rest_mass

	end do

end subroutine compute_disc_rest_mass

subroutine compute_disc_total_mass(full_length, r_coord_array, theta_array, r_H, g_tt_array, g_tphi_array, &
	g_phiphi_array, g_rr_array, g_thetatheta_array, differential_mass_array, Total_energy_density_array, density_array, &
	rho_c)

	use statdisk_disk_globals, only: mass_density_cutoff

	implicit none

	integer :: full_length, full_length_index
	double precision, dimension(1:full_length) :: r_coord_array
	double precision, dimension(1:full_length) :: theta_array
	double precision, dimension(1:full_length) :: g_tt_array
	double precision, dimension(1:full_length) :: g_tphi_array
	double precision, dimension(1:full_length) :: g_phiphi_array
	double precision, dimension(1:full_length) :: g_rr_array
	double precision, dimension(1:full_length) :: g_thetatheta_array
	double precision, dimension(1:full_length) :: Total_energy_density_array
	double precision, dimension(1:full_length) :: density_array
	double precision, dimension(1:full_length) :: differential_mass_array
	double precision :: compute_F0, compute_F1, compute_F2, compute_W, volume_element
	double precision :: r_H
	double precision :: current_r, current_theta, current_g_tt, current_g_tphi, current_g_phiphi
	double precision :: current_g_rr, current_g_thetatheta
	double precision :: current_F0, current_F1, current_F2, current_W, current_volume_element
	double precision :: current_Total_energy_density, current_density, density_threshold
	double precision :: current_differential_mass, rho_c

	density_threshold = mass_density_cutoff * rho_c
	current_differential_mass = 0.d0

	do full_length_index = 1, full_length, 1

		current_differential_mass = 0.d0
		current_r = r_coord_array(full_length_index)
		current_theta = theta_array(full_length_index)
		current_density = density_array(full_length_index)          

		if (current_density < density_threshold) then

			current_differential_mass = 0.d0

		else if (current_theta < 1.0d-6 .or. current_r == r_H) then

			current_differential_mass = 0.d0

		else
			current_g_tt = g_tt_array(full_length_index)
			current_g_tphi = g_tphi_array(full_length_index)
			current_g_phiphi = g_phiphi_array(full_length_index)
			current_g_rr = g_rr_array(full_length_index)
			current_g_thetatheta = g_thetatheta_array(full_length_index)
			current_Total_energy_density = Total_energy_density_array(full_length_index)
			if (current_g_tphi**2-current_g_tt*current_g_phiphi<=0d0.or. &
				current_g_rr<=0d0.or.current_g_thetatheta<=0d0) &
				error stop "Invalid active metric volume element"
			current_volume_element = sqrt(current_g_tphi**2-current_g_tt*current_g_phiphi)* &
				sqrt(current_g_rr)*sqrt(current_g_thetatheta)

			current_differential_mass = current_Total_energy_density * current_volume_element

		end if

	differential_mass_array(full_length_index) = current_differential_mass

	end do

end subroutine compute_disc_total_mass

subroutine read_radial_and_polar_metrics(full_length, g_rr_array, g_thetatheta_array)

	implicit none

	integer :: full_length, full_length_index
	double precision :: r, theta, g_rr, g_thetatheta
	double precision, dimension(1:full_length) :: g_rr_array
	double precision, dimension(1:full_length) :: g_thetatheta_array

	do full_length_index = 1, full_length, 1

		read(43, *) g_rr, g_thetatheta
		g_rr_array(full_length_index) = g_rr
		g_thetatheta_array(full_length_index) = g_thetatheta
			
	end do

end subroutine read_radial_and_polar_metrics

subroutine write_total_energy_density_to_file(full_length, r_cart_array, z_cart_array, &
	Total_energy_density_array)

	implicit none

	integer :: full_length, full_length_index
	double precision, dimension(1:full_length) :: r_cart_array
	double precision, dimension(1:full_length) :: z_cart_array
	double precision, dimension(1:full_length) :: Total_energy_density_array
	double precision :: current_r_cart, current_z_cart, current_Total_energy_density

	do full_length_index = 1, full_length, 1
		
		current_r_cart = r_cart_array(full_length_index)
		current_z_cart = z_cart_array(full_length_index)
		current_Total_energy_density = Total_energy_density_array(full_length_index)

		if (current_Total_energy_density == current_Total_energy_density) then

			if (current_r_cart <= 1.0d-8) then

				current_r_cart = 0.d0

			end if

			if (current_z_cart <= 1.0d-8) then

				current_z_cart = 0.d0

			end if

			if (current_Total_energy_density <= 1.0d-8) then

				current_Total_energy_density = 0.d0

			end if

			if (current_Total_energy_density > 0.d0) then

				write(33, *) current_r_cart, current_z_cart, current_Total_energy_density

			else

			end if

		else 

		end if

	end do

end subroutine write_total_energy_density_to_file

subroutine write_peri_total_energy_density_to_file(full_length, peri_r_cart_array, peri_z_cart_array, &
	Total_energy_density_array)

	implicit none

	integer :: full_length, full_length_index
	double precision, dimension(1:full_length) :: peri_r_cart_array
	double precision, dimension(1:full_length) :: peri_z_cart_array
	double precision, dimension(1:full_length) :: Total_energy_density_array
	double precision :: current_peri_r_cart, current_peri_z_cart, current_Total_energy_density

	do full_length_index = 1, full_length, 1
		
		current_peri_r_cart = peri_r_cart_array(full_length_index)
		current_peri_z_cart = peri_z_cart_array(full_length_index)
		current_Total_energy_density = Total_energy_density_array(full_length_index)

		if (current_Total_energy_density == current_Total_energy_density) then

			if (current_peri_r_cart <= 1.0d-8) then

				current_peri_r_cart = 0.d0

			end if

			if (current_peri_z_cart <= 1.0d-8) then

				current_peri_z_cart = 0.d0

			end if

			if (current_Total_energy_density <= 1.0d-8) then

				current_Total_energy_density = 0.d0

			end if

			if (current_Total_energy_density > 0.d0) then

				write(34, *) current_peri_r_cart, current_peri_z_cart, current_Total_energy_density

			else

			end if

		else 

		end if

	end do

end subroutine write_peri_total_energy_density_to_file

subroutine write_total_ang_mom_density_to_file(full_length, r_cart_array, z_cart_array, &
	Ttphi_mixed_array)

	implicit none

	integer :: full_length, full_length_index
	double precision, dimension(1:full_length) :: r_cart_array
	double precision, dimension(1:full_length) :: z_cart_array
	double precision, dimension(1:full_length) :: Ttphi_mixed_array
	double precision :: current_r_cart, current_z_cart, current_Total_ang_mom_density

	do full_length_index = 1, full_length, 1
		
		current_r_cart = r_cart_array(full_length_index)
		current_z_cart = z_cart_array(full_length_index)
		current_Total_ang_mom_density = Ttphi_mixed_array(full_length_index)

		if (current_Total_ang_mom_density == current_Total_ang_mom_density) then

			if (current_r_cart <= 1.0d-8) then

				current_r_cart = 0.d0

			end if

			if (current_z_cart <= 1.0d-8) then

				current_z_cart = 0.d0

			end if

			if (current_Total_ang_mom_density <= 1.0d-8) then

				current_Total_ang_mom_density = 0.d0

			end if

			if (current_Total_ang_mom_density > 0.d0) then

			write(35, *) current_r_cart, current_z_cart, current_Total_ang_mom_density

			else

			end if

		else 

		end if

	end do

end subroutine write_total_ang_mom_density_to_file

subroutine write_peri_total_ang_mom_density_to_file(full_length, peri_r_cart_array, peri_z_cart_array, &
	Ttphi_mixed_array)

	implicit none

	integer :: full_length, full_length_index
	double precision, dimension(1:full_length) :: peri_r_cart_array
	double precision, dimension(1:full_length) :: peri_z_cart_array
	double precision, dimension(1:full_length) :: Ttphi_mixed_array
	double precision :: current_peri_r_cart, current_peri_z_cart, current_Total_ang_mom_density

	do full_length_index = 1, full_length, 1
		
		current_peri_r_cart = peri_r_cart_array(full_length_index)
		current_peri_z_cart = peri_z_cart_array(full_length_index)
		current_Total_ang_mom_density = Ttphi_mixed_array(full_length_index)

		if (current_Total_ang_mom_density == current_Total_ang_mom_density) then

			if (current_peri_r_cart <= 1.0d-8) then

				current_peri_r_cart = 0.d0

			end if

			if (current_peri_z_cart <= 1.0d-8) then

				current_peri_z_cart = 0.d0

			end if

			if (current_Total_ang_mom_density <= 1.0d-8) then

				current_Total_ang_mom_density = 0.d0

			end if

			if (current_Total_ang_mom_density > 0.d0) then

				write(36, *) current_peri_r_cart, current_peri_z_cart, current_Total_ang_mom_density

			else

			end if

		else 

		end if

	end do

end subroutine write_peri_total_ang_mom_density_to_file

subroutine print_radial_total_energy(full_length, Total_energy_density_array, r_cart_array, r_int_index)

	use statdisk_disk_globals

	implicit none

	integer :: full_length, full_length_index, r_int_index
	double precision, dimension(1:full_length) :: Total_energy_density_array
	double precision, dimension(1:full_length) :: r_cart_array
	double precision :: current_Total_energy_density, current_r_cart

	do full_length_index = r_int_index, full_length, 1

		current_Total_energy_density = Total_energy_density_array(full_length_index)
		current_r_cart = r_cart_array(full_length_index)

		if (current_Total_energy_density == current_Total_energy_density) then

			write(37, *) current_r_cart, current_Total_energy_density

		end if
		
	end do

end subroutine print_radial_total_energy

subroutine print_perimeteral_radial_total_energy(full_length, Total_energy_density_array, peri_r_cart_array, r_int_index)

	use statdisk_disk_globals

	implicit none

	integer :: full_length, full_length_index, r_int_index
	double precision, dimension(1:full_length) :: Total_energy_density_array
	double precision, dimension(1:full_length) :: peri_r_cart_array
	double precision :: current_Total_energy_density, current_peri_r_cart

	do full_length_index = r_int_index, full_length, 1

		current_Total_energy_density = Total_energy_density_array(full_length_index)
		current_peri_r_cart = peri_r_cart_array(full_length_index)

		if (current_Total_energy_density == current_Total_energy_density) then

			write(38, *) current_peri_r_cart, current_Total_energy_density

		end if
		
	end do

end subroutine print_perimeteral_radial_total_energy

subroutine print_radial_total_ang_mom(full_length, Ttphi_mixed_array, r_cart_array, r_int_index)

	use statdisk_disk_globals

	implicit none

	integer :: full_length, full_length_index, r_int_index
	double precision, dimension(1:full_length) :: Ttphi_mixed_array
	double precision, dimension(1:full_length) :: r_cart_array
	double precision :: current_Total_ang_mom_density, current_r_cart

	do full_length_index = r_int_index, full_length, 1

		current_Total_ang_mom_density = Ttphi_mixed_array(full_length_index)
		current_r_cart = r_cart_array(full_length_index)

		if (current_Total_ang_mom_density == current_Total_ang_mom_density) then

			write(39, *) current_r_cart, current_Total_ang_mom_density

		end if
		
	end do

end subroutine print_radial_total_ang_mom

subroutine print_perimeteral_radial_total_ang_mom(full_length, Ttphi_mixed_array, peri_r_cart_array, r_int_index)

	use statdisk_disk_globals

	implicit none

	integer :: full_length, full_length_index, r_int_index
	double precision, dimension(1:full_length) :: Ttphi_mixed_array
	double precision, dimension(1:full_length) :: peri_r_cart_array
	double precision :: current_Total_ang_mom_density, current_peri_r_cart

	do full_length_index = r_int_index, full_length, 1

		current_Total_ang_mom_density = Ttphi_mixed_array(full_length_index)
		current_peri_r_cart = peri_r_cart_array(full_length_index)

		if (current_Total_ang_mom_density == current_Total_ang_mom_density) then

			write(40, *) current_peri_r_cart, current_Total_ang_mom_density

		end if
		
	end do

end subroutine print_perimeteral_radial_total_ang_mom

subroutine compute_Ttt_mixed_array(full_length, density_array, pressure_array, mag_pressure_array, &
	specific_enthalpy_array, g_tt_array, g_tphi_array, g_phiphi_array, l_array, Ttt_mixed_array)

	implicit none

	integer :: full_length, full_length_index
	double precision, dimension(1:full_length) :: density_array
	double precision, dimension(1:full_length) :: pressure_array
	double precision, dimension(1:full_length) :: mag_pressure_array
	double precision, dimension(1:full_length) :: specific_enthalpy_array
	double precision, dimension(1:full_length) :: g_tt_array
	double precision, dimension(1:full_length) :: g_tphi_array
	double precision, dimension(1:full_length) :: g_phiphi_array
	double precision, dimension(1:full_length) :: l_array
	double precision, dimension(1:full_length) :: Ttt_mixed_array

	double precision :: current_density, current_pressure, current_mag_pressure
	double precision :: current_specific_enthalpy, current_g_tt, current_g_tphi, current_g_phiphi
	double precision :: Ttt_mixed, current_Ttt_mixed, current_l

	do full_length_index = 1, full_length, 1

		current_density = density_array(full_length_index)
		current_pressure = pressure_array(full_length_index)
		current_mag_pressure = mag_pressure_array(full_length_index)
		current_specific_enthalpy = specific_enthalpy_array(full_length_index)
		current_g_tt = g_tt_array(full_length_index)
		current_g_tphi = g_tphi_array(full_length_index)
		current_g_phiphi = g_phiphi_array(full_length_index)
		current_l = l_array(full_length_index)

		current_Ttt_mixed = Ttt_mixed(current_density, current_pressure, current_mag_pressure, &
			current_specific_enthalpy, current_g_tt, current_g_tphi, current_g_phiphi, current_l)
		Ttt_mixed_array(full_length_index) = current_Ttt_mixed

	end do

end subroutine compute_Ttt_mixed_array

subroutine compute_rho_torus_array(full_length, density_array, pressure_array, mag_pressure_array, &
	specific_enthalpy_array, g_tt_array, g_tphi_array, g_phiphi_array, l_array, rho_torus_array)

	implicit none

	integer :: full_length, full_length_index
	double precision, dimension(1:full_length) :: density_array
	double precision, dimension(1:full_length) :: pressure_array
	double precision, dimension(1:full_length) :: mag_pressure_array
	double precision, dimension(1:full_length) :: specific_enthalpy_array
	double precision, dimension(1:full_length) :: g_tt_array
	double precision, dimension(1:full_length) :: g_tphi_array
	double precision, dimension(1:full_length) :: g_phiphi_array
	double precision, dimension(1:full_length) :: l_array
	double precision, dimension(1:full_length) :: rho_torus_array

	double precision :: current_density, current_pressure, current_mag_pressure
	double precision :: current_specific_enthalpy, current_g_tt, current_g_tphi, current_g_phiphi
	double precision :: rho_torus, current_rho_torus, current_l

	do full_length_index = 1, full_length, 1

		current_density = density_array(full_length_index)
		current_pressure = pressure_array(full_length_index)
		current_mag_pressure = mag_pressure_array(full_length_index)
		current_specific_enthalpy = specific_enthalpy_array(full_length_index)
		current_g_tt = g_tt_array(full_length_index)
		current_g_tphi = g_tphi_array(full_length_index)
		current_g_phiphi = g_phiphi_array(full_length_index)
		current_l = l_array(full_length_index)

		current_rho_torus = rho_torus(current_density, current_pressure, current_mag_pressure, &
			current_specific_enthalpy, current_g_tt, current_g_tphi, current_g_phiphi, current_l)
		rho_torus_array(full_length_index) = current_rho_torus

	end do

end subroutine compute_rho_torus_array


subroutine compute_Ttphi_mixed_array(full_length, density_array, specific_enthalpy_array, &
	g_tt_array, g_tphi_array, g_phiphi_array, l_array, Ttphi_mixed_array)

	implicit none

	integer :: full_length, full_length_index
	double precision, dimension(1:full_length) :: density_array
	double precision, dimension(1:full_length) :: specific_enthalpy_array
	double precision, dimension(1:full_length) :: g_tt_array
	double precision, dimension(1:full_length) :: g_tphi_array
	double precision, dimension(1:full_length) :: g_phiphi_array
	double precision, dimension(1:full_length) :: l_array
	double precision, dimension(1:full_length) :: Ttphi_mixed_array

	double precision :: current_density
	double precision :: current_specific_enthalpy, current_g_tt, current_g_tphi, current_g_phiphi
	double precision :: Ttphi_mixed, current_Ttphi_mixed, current_l

	do full_length_index = 1, full_length, 1

		current_density = density_array(full_length_index)
		current_specific_enthalpy = specific_enthalpy_array(full_length_index)
		current_g_tt = g_tt_array(full_length_index)
		current_g_tphi = g_tphi_array(full_length_index)
		current_g_phiphi = g_phiphi_array(full_length_index)
		current_l = l_array(full_length_index)

		current_Ttphi_mixed = Ttphi_mixed(current_density, &
			current_specific_enthalpy, current_g_tt, current_g_tphi, current_g_phiphi, current_l)
		Ttphi_mixed_array(full_length_index) = current_Ttphi_mixed

	end do

end subroutine compute_Ttphi_mixed_array

subroutine compute_Trr_mixed_array(full_length, pressure_array, mag_pressure_array, Trr_mixed_array)

	implicit none

	integer :: full_length, full_length_index
	double precision, dimension(1:full_length) :: pressure_array
	double precision, dimension(1:full_length) :: mag_pressure_array
	double precision, dimension(1:full_length) :: specific_enthalpy_array
	double precision, dimension(1:full_length) :: Trr_mixed_array

	double precision :: current_pressure, current_mag_pressure
	double precision :: Trr_mixed, current_Trr_mixed

	do full_length_index = 1, full_length, 1

		current_pressure = pressure_array(full_length_index)
		current_mag_pressure = mag_pressure_array(full_length_index)

		current_Trr_mixed = Trr_mixed(current_pressure, current_mag_pressure)
		Trr_mixed_array(full_length_index) = current_Trr_mixed

	end do

end subroutine compute_Trr_mixed_array

subroutine compute_Tthetatheta_mixed_array(full_length, pressure_array, mag_pressure_array, Tthetatheta_mixed_array)

	implicit none

	integer :: full_length, full_length_index
	double precision, dimension(1:full_length) :: pressure_array
	double precision, dimension(1:full_length) :: mag_pressure_array
	double precision, dimension(1:full_length) :: specific_enthalpy_array
	double precision, dimension(1:full_length) :: Tthetatheta_mixed_array

	double precision :: current_pressure, current_mag_pressure
	double precision :: Tthetatheta_mixed, current_Tthetatheta_mixed

	do full_length_index = 1, full_length, 1

		current_pressure = pressure_array(full_length_index)
		current_mag_pressure = mag_pressure_array(full_length_index)

		current_Tthetatheta_mixed = Tthetatheta_mixed(current_pressure, current_mag_pressure)
		Tthetatheta_mixed_array(full_length_index) = current_Tthetatheta_mixed

	end do

end subroutine compute_Tthetatheta_mixed_array

subroutine compute_Tphiphi_mixed_array(full_length, density_array, pressure_array, mag_pressure_array, &
	specific_enthalpy_array, g_tt_array, g_tphi_array, g_phiphi_array, l_array, Tphiphi_mixed_array)

	implicit none

	integer :: full_length, full_length_index
	double precision, dimension(1:full_length) :: density_array
	double precision, dimension(1:full_length) :: pressure_array
	double precision, dimension(1:full_length) :: mag_pressure_array
	double precision, dimension(1:full_length) :: specific_enthalpy_array
	double precision, dimension(1:full_length) :: g_tt_array
	double precision, dimension(1:full_length) :: g_tphi_array
	double precision, dimension(1:full_length) :: g_phiphi_array
	double precision, dimension(1:full_length) :: l_array
	double precision, dimension(1:full_length) :: Tphiphi_mixed_array

	double precision :: current_density, current_pressure, current_mag_pressure
	double precision :: current_specific_enthalpy, current_g_tt, current_g_tphi, current_g_phiphi
	double precision :: Tphiphi_mixed, current_Tphiphi_mixed, current_l

	do full_length_index = 1, full_length, 1

		current_density = density_array(full_length_index)
		current_pressure = pressure_array(full_length_index)
		current_mag_pressure = mag_pressure_array(full_length_index)
		current_specific_enthalpy = specific_enthalpy_array(full_length_index)
		current_g_tt = g_tt_array(full_length_index)
		current_g_tphi = g_tphi_array(full_length_index)
		current_g_phiphi = g_phiphi_array(full_length_index)
		current_l = l_array(full_length_index)

		current_Tphiphi_mixed = Tphiphi_mixed(current_density, current_pressure, current_mag_pressure, &
			current_specific_enthalpy, current_g_tt, current_g_tphi, current_g_phiphi, current_l)
		Tphiphi_mixed_array(full_length_index) = current_Tphiphi_mixed

	end do

end subroutine compute_Tphiphi_mixed_array

subroutine compute_Total_energy_density_mixed_array(full_length, Ttt_mixed_array, Trr_mixed_array, Tthetatheta_mixed_array, &
	Tphiphi_mixed_array, Total_energy_density_array, rho_torus_array)

	implicit none

	integer :: full_length, full_length_index
	double precision, dimension(1:full_length) :: Ttt_mixed_array
	double precision, dimension(1:full_length) :: Trr_mixed_array
	double precision, dimension(1:full_length) :: Tthetatheta_mixed_array
	double precision, dimension(1:full_length) :: Tphiphi_mixed_array
	double precision, dimension(1:full_length) :: rho_torus_array
	double precision, dimension(1:full_length) :: Total_energy_density_array

	double precision :: current_Ttt_mixed, current_Trr_mixed, current_Tphiphi_mixed, current_Tthetatheta_mixed
	double precision :: current_Total_energy_density, current_rho_torus

	do full_length_index = 1, full_length, 1

		current_Ttt_mixed = Ttt_mixed_array(full_length_index)
		current_Trr_mixed = Trr_mixed_array(full_length_index)
		current_Tthetatheta_mixed = Tthetatheta_mixed_array(full_length_index)
		current_Tphiphi_mixed = Tphiphi_mixed_array(full_length_index)
		current_rho_torus = rho_torus_array(full_length_index)

		current_Total_energy_density = - current_Ttt_mixed + current_Trr_mixed + current_Tthetatheta_mixed + current_Tphiphi_mixed
		current_Total_energy_density = current_rho_torus
		Total_energy_density_array(full_length_index) = current_Total_energy_density

	end do

end subroutine compute_Total_energy_density_mixed_array

subroutine print_other_values(p_c, mag_p_c, r_H, l_k_H, l_k_ADM, rho_c, gamma, q, mag_beta_c, &
	r_int, r_int_max, r_center, h_c, epsilon_c, peri_r_center, peri_r_int, W_int, W_int_max, W_center, &
	K, alpha, a_par, a, a_star, a_star_H)

	implicit none

	double precision :: p_c, mag_p_c, r_H, l_k_H, l_k_ADM, l
	double precision :: rho_c, gamma, q, mag_beta_c, r_int, r_mb_real, l_mb, r_center, h_c, epsilon_c
	double precision :: peri_r_center, peri_r_int, W_int, W_int_max, W_center, r_int_max
	double precision :: K, alpha, a_par, a, a_star, a_star_H

	write(14, *) p_c, mag_p_c, r_H, l_k_H, l_k_ADM, rho_c, gamma, q, mag_beta_c, &
	r_int, r_int_max, r_center, h_c, epsilon_c, peri_r_center, peri_r_int, W_int, W_int_max, W_center, &
	K, alpha, a_par, a, a_star, a_star_H

end subroutine print_other_values

subroutine write_peri_density_to_file(full_length, peri_r_cart_array, peri_z_cart_array, density_array&
	, perimeteral_coordinate_array, rho_c)

	use statdisk_disk_globals, only: mass_density_cutoff

	implicit none

	integer :: full_length, full_length_index
	double precision, dimension(1:full_length) :: peri_r_cart_array
	double precision, dimension(1:full_length) :: peri_z_cart_array
	double precision, dimension(1:full_length) :: density_array
	double precision, dimension(1:full_length) :: perimeteral_coordinate_array
	double precision :: current_peri_r_cart, current_peri_z_cart, current_density, density_threshold, rho_c

	density_threshold = mass_density_cutoff * rho_c

	do full_length_index = 1, full_length, 1
		
		current_peri_r_cart = peri_r_cart_array(full_length_index)
		current_peri_z_cart = peri_z_cart_array(full_length_index)
		current_density = density_array(full_length_index)

		if (current_density == current_density) then

			if (current_peri_r_cart <= 1.0d-8) then

				current_peri_r_cart = 0.d0

			end if

			if (current_peri_z_cart <= 1.0d-8) then

				current_peri_z_cart = 0.d0

			end if

			if (current_density < density_threshold) then

				current_density = 0.d0

			end if

			if (current_density > 0) then

				write(24, *) current_peri_r_cart, current_peri_z_cart, current_density
			else 

			end if

		else 

		end if

	end do

end subroutine write_peri_density_to_file

subroutine print_peri_radial_total_pressure(full_length, total_pressure_array, peri_r_cart_array, r_int_index)

	use statdisk_disk_globals

	implicit none

	integer :: full_length, full_length_index, r_int_index
	double precision, dimension(1:full_length) :: total_pressure_array
	double precision, dimension(1:full_length) :: peri_r_cart_array
	double precision :: current_total_pressure, current_peri_r_cart

	do full_length_index = r_int_index, full_length, 1

		current_total_pressure = total_pressure_array(full_length_index)
		current_peri_r_cart = peri_r_cart_array(full_length_index)

		if (current_total_pressure == current_total_pressure) then
			write(30, *) current_peri_r_cart, current_total_pressure
		end if
		
	end do

end subroutine print_peri_radial_total_pressure

subroutine print_peri_radial_specific_internal_energy(full_length, specific_internal_energy_array, &
	peri_r_cart_array, r_int_index)

	use statdisk_disk_globals

	implicit none

	integer :: full_length, full_length_index, r_int_index
	double precision, dimension(1:full_length) :: specific_internal_energy_array
	double precision, dimension(1:full_length) :: peri_r_cart_array
	double precision :: current_specific_internal_energy, current_peri_r_cart

	do full_length_index = r_int_index, full_length, 1

		current_specific_internal_energy = specific_internal_energy_array(full_length_index)
		current_peri_r_cart = peri_r_cart_array(full_length_index)

		if (current_specific_internal_energy == current_specific_internal_energy) then

			write(29, *) current_peri_r_cart, current_specific_internal_energy

		end if
		
	end do

end subroutine print_peri_radial_specific_internal_energy

subroutine print_peri_radial_specific_enthalpy(full_length, specific_enthalpy_array, peri_r_cart_array, r_int_index)

	use statdisk_disk_globals

	implicit none

	integer :: full_length, full_length_index, r_int_index
	double precision, dimension(1:full_length) :: specific_enthalpy_array
	double precision, dimension(1:full_length) :: peri_r_cart_array
	double precision :: current_specific_enthalpy, current_peri_r_cart

	do full_length_index = r_int_index, full_length, 1

		current_specific_enthalpy = specific_enthalpy_array(full_length_index)
		current_peri_r_cart = peri_r_cart_array(full_length_index)

		if (current_specific_enthalpy == current_specific_enthalpy) then

			write(28, *) current_peri_r_cart, current_specific_enthalpy

		end if
		
	end do

end subroutine print_peri_radial_specific_enthalpy

subroutine print_peri_radial_mag_pressure(full_length, mag_pressure_array, peri_r_cart_array, r_int_index)

	use statdisk_disk_globals

	implicit none

	integer :: full_length, full_length_index, r_int_index
	double precision, dimension(1:full_length) :: mag_pressure_array
	double precision, dimension(1:full_length) :: peri_r_cart_array
	double precision :: current_mag_pressure, current_peri_r_cart

	do full_length_index = r_int_index, full_length, 1

		current_mag_pressure = mag_pressure_array(full_length_index)
		current_peri_r_cart = peri_r_cart_array(full_length_index)

		if (current_mag_pressure == current_mag_pressure) then

			write(27, *) current_peri_r_cart, current_mag_pressure

		end if
		
	end do

end subroutine print_peri_radial_mag_pressure

subroutine print_perimeteral_radial_pressure(full_length, pressure_array, peri_r_cart_array, r_int_index)

	use statdisk_disk_globals

	implicit none

	integer :: full_length, full_length_index, r_int_index
	double precision, dimension(1:full_length) :: pressure_array
	double precision, dimension(1:full_length) :: peri_r_cart_array
	double precision :: current_pressure, current_peri_r_cart

	do full_length_index = r_int_index, full_length, 1

		current_pressure = pressure_array(full_length_index)
		current_peri_r_cart = peri_r_cart_array(full_length_index)

		if (current_pressure == current_pressure) then
			write(26, *) current_peri_r_cart, current_pressure
		end if
		
	end do

end subroutine print_perimeteral_radial_pressure

subroutine print_perimeteral_radial_density(full_length, density_array, peri_r_cart_array, r_int_index, rho_c)

	use statdisk_disk_globals

	implicit none

	integer :: full_length, full_length_index, r_int_index
	double precision, dimension(1:full_length) :: density_array
	double precision, dimension(1:full_length) :: peri_r_cart_array
	double precision :: rho_c
	double precision :: current_density, current_peri_r_cart

	do full_length_index = r_int_index, full_length, 1

		current_density = density_array(full_length_index)
		current_peri_r_cart = peri_r_cart_array(full_length_index)

		if (current_density == current_density) then

			if (current_density >= mass_density_cutoff * rho_c) then

				write(25, *) current_peri_r_cart, current_density

			end if

		end if
		
	end do

end subroutine print_perimeteral_radial_density

subroutine write_total_pressure_to_file(full_length, r_cart_array, z_cart_array, total_pressure_array)

	implicit none

	integer :: full_length, full_length_index
	double precision, dimension(1:full_length) :: r_cart_array
	double precision, dimension(1:full_length) :: z_cart_array
	double precision, dimension(1:full_length) :: total_pressure_array
	double precision :: current_r_cart, current_z_cart, current_total_pressure

	do full_length_index = 1, full_length, 1
		
		current_r_cart = r_cart_array(full_length_index)
		current_z_cart = z_cart_array(full_length_index)
		current_total_pressure = total_pressure_array(full_length_index)

		if (current_total_pressure == current_total_pressure) then

			if (current_total_pressure > 0) then

				write(18, *) current_r_cart, current_z_cart, current_total_pressure

			else 

			end if

		else 

		end if

	end do

end subroutine write_total_pressure_to_file

subroutine write_mag_pressure_to_file(full_length, r_cart_array, z_cart_array, mag_pressure_array)

	implicit none

	integer :: full_length, full_length_index
	double precision, dimension(1:full_length) :: r_cart_array
	double precision, dimension(1:full_length) :: z_cart_array
	double precision, dimension(1:full_length) :: mag_pressure_array
	double precision :: current_r_cart, current_z_cart, current_mag_pressure

	do full_length_index = 1, full_length, 1
		
		current_r_cart = r_cart_array(full_length_index)
		current_z_cart = z_cart_array(full_length_index)
		current_mag_pressure = mag_pressure_array(full_length_index)

		if (current_mag_pressure == current_mag_pressure) then

			if (current_mag_pressure > 0) then

				write(9, *) current_r_cart, current_z_cart, current_mag_pressure

			else 

			end if

		else 

		end if

	end do

end subroutine write_mag_pressure_to_file

subroutine write_pressure_to_file(full_length, r_cart_array, z_cart_array, pressure_array)

	implicit none

	integer :: full_length, full_length_index
	double precision, dimension(1:full_length) :: r_cart_array
	double precision, dimension(1:full_length) :: z_cart_array
	double precision, dimension(1:full_length) :: pressure_array
	double precision :: current_r_cart, current_z_cart, current_pressure

	do full_length_index = 1, full_length, 1
		
		current_r_cart = r_cart_array(full_length_index)
		current_z_cart = z_cart_array(full_length_index)
		current_pressure = pressure_array(full_length_index)

		if (current_pressure == current_pressure) then

			if (current_pressure > 0) then

				write(8, *) current_r_cart, current_z_cart, current_pressure

			else 

			end if

		else 

		end if

	end do

end subroutine write_pressure_to_file

subroutine write_density_to_file(full_length, r_cart_array, z_cart_array, density_array, rho_c)

	implicit none

	integer :: full_length, full_length_index
	double precision, dimension(1:full_length) :: r_cart_array
	double precision, dimension(1:full_length) :: z_cart_array
	double precision, dimension(1:full_length) :: density_array
	double precision :: rho_c
	double precision :: current_r_cart, current_z_cart, current_density

	do full_length_index = 1, full_length, 1
		
		current_r_cart = r_cart_array(full_length_index)
		current_z_cart = z_cart_array(full_length_index)
		current_density = density_array(full_length_index)

		if (current_density == current_density) then

			if (current_r_cart <= 1.0d-8) then

				current_r_cart = 0.d0

			end if

			if (current_z_cart <= 1.0d-8) then

				current_z_cart = 0.d0

			end if

			if (current_density <= 1.0d-8 * rho_c) then

				current_density = 0.d0

			end if

			if (current_density > 0) then

				write(10, *) current_r_cart, current_z_cart, current_density

			else 

			end if

		else 

		end if

	end do

end subroutine write_density_to_file

subroutine print_radial_mag_pressure(full_length, mag_pressure_array, r_cart_array, r_int_index)

	use statdisk_disk_globals

	implicit none

	integer :: full_length, full_length_index, r_int_index
	double precision, dimension(1:full_length) :: mag_pressure_array
	double precision, dimension(1:full_length) :: r_cart_array
	double precision :: current_mag_pressure, current_r_cart

	do full_length_index = r_int_index, full_length, 1

		current_mag_pressure = mag_pressure_array(full_length_index)
		current_r_cart = r_cart_array(full_length_index)

		if (current_mag_pressure == current_mag_pressure) then

			write(13, *) current_r_cart, current_mag_pressure

		end if
		
	end do

end subroutine print_radial_mag_pressure

subroutine print_radial_pressure(full_length, pressure_array, r_cart_array, r_int_index)

	use statdisk_disk_globals

	implicit none

	integer :: full_length, full_length_index, r_int_index
	double precision, dimension(1:full_length) :: pressure_array
	double precision, dimension(1:full_length) :: r_cart_array
	double precision :: current_pressure, current_r_cart

	do full_length_index = r_int_index, full_length, 1

		current_pressure = pressure_array(full_length_index)
		current_r_cart = r_cart_array(full_length_index)

		if (current_pressure == current_pressure) then
			write(12, *) current_r_cart, current_pressure
		end if
		
	end do

end subroutine print_radial_pressure

subroutine print_radial_total_pressure(full_length, total_pressure_array, r_cart_array, r_int_index)

	use statdisk_disk_globals

	implicit none

	integer :: full_length, full_length_index, r_int_index
	double precision, dimension(1:full_length) :: total_pressure_array
	double precision, dimension(1:full_length) :: r_cart_array
	double precision :: current_total_pressure, current_r_cart

	do full_length_index = r_int_index, full_length, 1

		current_total_pressure = total_pressure_array(full_length_index)
		current_r_cart = r_cart_array(full_length_index)

		if (current_total_pressure == current_total_pressure) then
			write(17, *) current_r_cart, current_total_pressure
		end if
		
	end do

end subroutine print_radial_total_pressure

subroutine print_radial_density(full_length, density_array, r_cart_array, r_int_index, rho_c)

	use statdisk_disk_globals

	implicit none

	integer :: full_length, full_length_index, r_int_index
	double precision, dimension(1:full_length) :: density_array
	double precision, dimension(1:full_length) :: r_cart_array
	double precision :: rho_c
	double precision :: current_density, current_r_cart

	do full_length_index = r_int_index, full_length, 1

		current_density = density_array(full_length_index)
		current_r_cart = r_cart_array(full_length_index)

		if (current_density == current_density) then

			if (current_density >= mass_density_cutoff * rho_c) then

				write(11, *) current_r_cart, current_density

			else

			end if

		end if
		
	end do

end subroutine print_radial_density

subroutine print_radial_specific_internal_energy(full_length, specific_internal_energy_array, r_cart_array, r_int_index)

	use statdisk_disk_globals

	implicit none

	integer :: full_length, full_length_index, r_int_index
	double precision, dimension(1:full_length) :: specific_internal_energy_array
	double precision, dimension(1:full_length) :: r_cart_array
	double precision :: current_specific_internal_energy, current_r_cart

	do full_length_index = r_int_index, full_length, 1

		current_specific_internal_energy = specific_internal_energy_array(full_length_index)
		current_r_cart = r_cart_array(full_length_index)

		if (current_specific_internal_energy == current_specific_internal_energy) then

			write(16, *) current_r_cart, current_specific_internal_energy

		end if
		
	end do

end subroutine print_radial_specific_internal_energy

subroutine print_radial_specific_enthalpy(full_length, specific_enthalpy_array, r_cart_array, r_int_index)

	use statdisk_disk_globals

	implicit none

	integer :: full_length, full_length_index, r_int_index
	double precision, dimension(1:full_length) :: specific_enthalpy_array
	double precision, dimension(1:full_length) :: r_cart_array
	double precision :: current_specific_enthalpy, current_r_cart

	do full_length_index = r_int_index, full_length, 1

		current_specific_enthalpy = specific_enthalpy_array(full_length_index)
		current_r_cart = r_cart_array(full_length_index)

		if (current_specific_enthalpy == current_specific_enthalpy) then

			write(15, *) current_r_cart, current_specific_enthalpy

		end if
		
	end do

end subroutine print_radial_specific_enthalpy

subroutine compute_peri_cartesian_coordinates(full_length, peri_r_cart_array, peri_z_cart_array, &
	perimeteral_coordinate_array, theta_array)

	implicit none

	integer :: full_length, full_length_index
	double precision, dimension(1:full_length) :: peri_r_cart_array
	double precision, dimension(1:full_length) :: peri_z_cart_array
	double precision, dimension(1:full_length) :: perimeteral_coordinate_array
	double precision, dimension(1:full_length) :: theta_array
	double precision :: current_peri_r_cart, current_peri_z_cart
	double precision :: current_perimeteral_r, current_theta

	do full_length_index = 1, full_length, 1

		current_perimeteral_r = perimeteral_coordinate_array(full_length_index)
		current_theta = theta_array(full_length_index)

		current_peri_r_cart = current_perimeteral_r * Sin(current_theta)
		current_peri_z_cart = current_perimeteral_r * Cos(current_theta)

		peri_r_cart_array(full_length_index) = current_peri_r_cart
		peri_z_cart_array(full_length_index) = current_peri_z_cart

	end do

end subroutine compute_peri_cartesian_coordinates

subroutine compute_perimeteral_coordinate(full_length, r_coord_array, perimeteral_coordinate_array, g_phiphi_array, &
	theta_array)

	use statdisk_disk_globals

	implicit none

	integer :: full_length, full_length_index
	double precision, dimension(1:full_length) :: perimeteral_coordinate_array
	double precision, dimension(1:full_length) :: r_coord_array
	double precision, dimension(1:full_length) :: theta_array
	double precision, dimension(1:full_length) :: g_phiphi_array
	double precision :: current_perimeteral_coordinate, current_r_coord, current_g_phiphi, current_theta

	do full_length_index = 1, full_length

		current_g_phiphi = g_phiphi_array(full_length_index)
		current_r_coord = r_coord_array(full_length_index)
		current_theta = theta_array(full_length_index)

		if (current_theta == 0.d+0) then
			perimeteral_coordinate_array(full_length_index) = 0.d+0
		else

			current_perimeteral_coordinate = Sqrt((current_g_phiphi) / (Sin(current_theta) ** 2))

			perimeteral_coordinate_array(full_length_index) = current_perimeteral_coordinate
		end if

	end do
	
end subroutine compute_perimeteral_coordinate

subroutine compute_u_phi_con(full_length, g_phiphi_array, g_tphi_array, g_tt_array, l_array, u_t_con_array, u_phi_con_array)

	use statdisk_disk_globals

	implicit none

	integer :: full_length, full_length_index
	double precision, dimension(1:full_length) :: u_phi_con_array
	double precision, dimension(1:full_length) :: u_t_con_array
	double precision, dimension(1:full_length) :: g_phiphi_array
	double precision, dimension(1:full_length) :: g_tphi_array
	double precision, dimension(1:full_length) :: g_tt_array
	double precision, dimension(1:full_length) :: l_array
	double precision :: current_omega, current_g_tt, current_g_tphi, current_g_phiphi, current_l
	double precision :: u_phi_con, omega, current_u_t_con, current_u_phi_con

	do full_length_index = 1, full_length

		current_g_tt = g_tt_array(full_length_index)
		current_g_tphi = g_tphi_array(full_length_index)
		current_g_phiphi = g_phiphi_array(full_length_index)
		current_u_t_con = u_t_con_array(full_length_index)
		current_l = l_array(full_length_index)

		current_omega = omega(current_g_tt, current_g_tphi, current_g_phiphi, current_l)

		current_u_phi_con = u_phi_con(current_u_t_con, current_omega)

		u_phi_con_array(full_length_index) = current_u_phi_con

	end do
	
end subroutine compute_u_phi_con

subroutine compute_u_t_con(full_length, g_phiphi_array, g_tphi_array, g_tt_array, l_array, u_t_array, u_t_con_array)

	use statdisk_disk_globals

	implicit none

	integer :: full_length, full_length_index
	double precision, dimension(1:full_length) :: u_t_con_array
	double precision, dimension(1:full_length) :: u_t_array
	double precision, dimension(1:full_length) :: g_phiphi_array
	double precision, dimension(1:full_length) :: g_tphi_array
	double precision, dimension(1:full_length) :: g_tt_array
	double precision, dimension(1:full_length) :: l_array
	double precision :: current_u_t, current_omega, current_g_tt, current_g_tphi, current_g_phiphi, current_l
	double precision :: u_t_con, omega, current_u_t_con

	do full_length_index = 1, full_length

		current_g_tt = g_tt_array(full_length_index)
		current_g_tphi = g_tphi_array(full_length_index)
		current_g_phiphi = g_phiphi_array(full_length_index)
		current_u_t = u_t_array(full_length_index)
		current_l = l_array(full_length_index)

		current_omega = omega(current_g_tt, current_g_tphi, current_g_phiphi, current_l)

		current_u_t_con = u_t_con(current_u_t, current_l, current_omega)

		u_t_con_array(full_length_index) = current_u_t_con

	end do
	
end subroutine compute_u_t_con

subroutine compute_u_phi(full_length, u_t_array, u_phi_array, l_array)

	use statdisk_disk_globals

	implicit none

	integer :: full_length, full_length_index
	double precision, dimension(1:full_length) :: u_phi_array
	double precision, dimension(1:full_length) :: u_t_array
	double precision, dimension(1:full_length) :: l_array
	double precision :: current_u_t, current_u_phi, current_l
	double precision :: u_phi

	do full_length_index = 1, full_length

		current_u_t = u_t_array(full_length_index)
		current_l = l_array(full_length_index)
		current_u_phi = u_phi(current_u_t, current_l)

		u_phi_array(full_length_index) = current_u_phi

	end do
	
end subroutine compute_u_phi

subroutine compute_u_t(full_length, capital_l_function_array, g_phiphi_array, g_tphi_array, g_tt_array, l_array, u_t_array)

	use statdisk_disk_globals

	implicit none

	integer :: full_length, full_length_index
	double precision, dimension(1:full_length) :: u_t_array
	double precision, dimension(1:full_length) :: capital_l_function_array
	double precision, dimension(1:full_length) :: g_phiphi_array
	double precision, dimension(1:full_length) :: g_tphi_array
	double precision, dimension(1:full_length) :: g_tt_array
	double precision, dimension(1:full_length) :: l_array
	double precision :: current_l_function, current_g_tt, current_g_tphi, current_g_phiphi, current_l
	double precision :: u_t, current_u_t

	do full_length_index = 1, full_length

		current_l_function = capital_l_function_array(full_length_index)
		current_g_tt = g_tt_array(full_length_index)
		current_g_tphi = g_tphi_array(full_length_index)
		current_g_phiphi = g_phiphi_array(full_length_index)
		current_l = l_array(full_length_index)

		current_u_t = u_t(current_l_function, current_g_phiphi, current_g_tphi, current_g_tt, current_l)

		u_t_array(full_length_index) = current_u_t

	end do
	
end subroutine compute_u_t

subroutine compute_specific_enthalpy(full_length, specific_enthalpy_array, density_array, pressure_constant, gamma)

	use statdisk_disk_globals

	implicit none

	integer :: full_length, full_length_index
	double precision, dimension(1:full_length) :: specific_enthalpy_array
	double precision, dimension(1:full_length) :: density_array
	double precision :: gamma, pressure_constant
	double precision :: current_density
	double precision :: current_specific_enthalpy

	do full_length_index = 1, full_length

		current_density = density_array(full_length_index)

		if (current_density > 0.d0) then

			current_specific_enthalpy = 1 + ((pressure_constant * gamma * &
				(current_density ** (gamma - 1))) / (gamma - 1))

		else

			current_specific_enthalpy = 0d+0

		end if

		specific_enthalpy_array(full_length_index) = current_specific_enthalpy

	end do

end subroutine compute_specific_enthalpy

 subroutine compute_specific_internal_energy(full_length, specific_internal_energy_array, density_array, pressure_constant, gamma)

	use statdisk_disk_globals

	implicit none

	integer :: full_length, full_length_index
	double precision, dimension(1:full_length) :: specific_internal_energy_array
	double precision, dimension(1:full_length) :: density_array
	double precision :: gamma, pressure_constant
	double precision :: current_density
	double precision :: current_specific_internal_energy

	do full_length_index = 1, full_length

		current_density = density_array(full_length_index)

		if (current_density > 0.d0) then

			current_specific_internal_energy = ((pressure_constant * (current_density ** &
				(gamma - 1))) / (gamma - 1))

		else

			current_specific_internal_energy = 0.d0

		end if

		specific_internal_energy_array(full_length_index) = current_specific_internal_energy

	end do

 end subroutine compute_specific_internal_energy

subroutine compute_total_pressure(full_length, pressure_array, mag_pressure_array, total_pressure_array)

	use statdisk_disk_globals

	implicit none

	integer :: full_length, full_length_index
	double precision, dimension(1:full_length) :: pressure_array
	double precision, dimension(1:full_length) :: mag_pressure_array
	double precision, dimension(1:full_length) :: total_pressure_array
	double precision :: current_total_pressure, current_pressure, current_mag_pressure

	do full_length_index = 1, full_length

		current_pressure = pressure_array(full_length_index)
		current_mag_pressure = mag_pressure_array(full_length_index)
		current_total_pressure = current_pressure + current_mag_pressure

		total_pressure_array(full_length_index) = current_total_pressure

	end do
	
end subroutine compute_total_pressure

subroutine compute_mag_pressure(full_length, mag_pressure_array, mag_pressure_constant, &
	density_array, capital_l_function_array, gamma, q, pressure_constant)

	use statdisk_disk_globals

	implicit none

	integer :: full_length, full_length_index
	double precision :: mag_pressure_constant, pressure_constant, gamma, q
	double precision, dimension(1:full_length) :: mag_pressure_array
	double precision, dimension(1:full_length) :: density_array
	double precision, dimension(1:full_length) :: capital_l_function_array
	double precision :: current_density, current_mag_pressure, current_l_function, current_parenthesis

	do full_length_index = 1, full_length

		current_density = density_array(full_length_index)
		current_l_function = capital_l_function_array(full_length_index)
		if (current_density <= 0.0d0) then
			mag_pressure_array(full_length_index) = 0.0d0
			cycle
		end if
		current_parenthesis = current_density * (1 + ((pressure_constant * gamma * &
			(current_density ** (gamma - 1))) / (gamma - 1)))

		current_mag_pressure = mag_pressure_constant * ((current_l_function&
		 ** (q - 1)) * (current_parenthesis ** (q)))

		mag_pressure_array(full_length_index) = current_mag_pressure

	end do

end subroutine compute_mag_pressure

subroutine compute_pressure(full_length, pressure_array, pressure_constant, density_array, gamma)

	use statdisk_disk_globals

	implicit none

	integer :: full_length, full_length_index
	double precision, dimension(1:full_length) :: pressure_array
	double precision, dimension(1:full_length) :: density_array
	double precision :: current_density, current_pressure, pressure_constant, gamma

	do full_length_index = 1, full_length

		current_density = density_array(full_length_index)
		current_pressure = pressure_constant * (current_density ** gamma)

		pressure_array(full_length_index) = current_pressure

	end do
	
end subroutine compute_pressure

subroutine compute_density(full_length,density_array,potential_array,pressure_constant, &
    mag_pressure_constant,capital_l_function_array,gamma,q,rho_c,W_int)
  use statdisk_disk_globals
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  integer :: full_length,cell,i,expansions
  double precision :: density_array(full_length),potential_array(full_length),capital_l_function_array(full_length)
  double precision :: pressure_constant,mag_pressure_constant,gamma,q,rho_c,W_int
  double precision :: u,v,w,fu,fv,fw,potential,lmetric,to_bisect_density,accuracy
  double precision :: cutoff_residual,potential_accuracy
  logical :: converged,emittable
  if (.not.all(ieee_is_finite([pressure_constant,mag_pressure_constant,gamma,q,rho_c,W_int]))) &
    error stop 'Non-finite density solver input'
  if (pressure_constant<=0d0.or.mag_pressure_constant<0d0.or.gamma<=1d0.or.q<=1d0.or.rho_c<=0d0) &
    error stop 'Invalid density solver input'
  if (.not.all(ieee_is_finite(potential_array))) error stop 'Non-finite density potential'
  density_array=0d0
  do cell=1,full_length
    potential=potential_array(cell)
    if (potential>=W_int.or.potential>0d0) cycle
    lmetric=capital_l_function_array(cell)
    if (.not.ieee_is_finite(lmetric).or.lmetric<=0d0) then
      write(*,*) 'Invalid active density metric at cell',cell
      error stop 'Invalid metric in an active density cell'
    end if
    ! Decide which side of the export cut the monotone EOS root lies on.
    ! A width test with density_atol alone can misclassify the smallest cells.
    cutoff_residual=to_bisect_density(potential,W_int,gamma,q,pressure_constant, &
      mag_pressure_constant,lmetric,rho_export_cutoff)
    if (.not.ieee_is_finite(cutoff_residual)) error stop 'Non-finite EOS at the export density cut'
    if (cutoff_residual==0d0) then
      density_array(cell)=rho_export_cutoff
      cycle
    end if
    emittable=cutoff_residual<0d0
    potential_accuracy=max(density_rtol,16d0*epsilon(1d0))*(W_int-potential)
    u=0d0
    fu=potential-W_int
    v=1d0
    fv=to_bisect_density(potential,W_int,gamma,q,pressure_constant,mag_pressure_constant,lmetric,rho_c*v)
    expansions=0
    do while(fv<0d0)
      if (.not.ieee_is_finite(fv).or.expansions>=128) error stop 'Cannot bracket the density root'
      v=2d0*v
      if (rho_c>1d0) then
        if (v>huge(1d0)/rho_c) error stop 'Density bracket exceeds floating-point range'
      end if
      fv=to_bisect_density(potential,W_int,gamma,q,pressure_constant,mag_pressure_constant,lmetric,rho_c*v)
      expansions=expansions+1
    end do
    if (.not.ieee_is_finite(fv)) error stop 'Non-finite density bracket residual'
    converged=.false.
    do i=1,256
      w=u+(v-u)/2d0
      fw=to_bisect_density(potential,W_int,gamma,q,pressure_constant,mag_pressure_constant,lmetric,rho_c*w)
      if (.not.ieee_is_finite(fw)) error stop 'Non-finite density residual'
      accuracy=max(density_atol,density_rtol*abs(w))
      if (fw==0d0.or.(v-u)<=2d0*accuracy) then
        if ((rho_c*w>rho_export_cutoff).eqv.emittable) then
          if (.not.emittable.or.abs(fw)<=potential_accuracy) then
            converged=.true.
            exit
          end if
        end if
      end if
      if (w==u.or.w==v) error stop 'Density bisection stagnated before convergence'
      if (fw<0d0) then
        u=w
        fu=fw
      else
        v=w
        fv=fw
      end if
    end do
    if (.not.converged) error stop 'Density bisection did not converge'
    density_array(cell)=rho_c*w
  end do
end subroutine compute_density

subroutine compute_specific_enthalpy_at_center(h_c, rho_c, p_c, epsilon_c)

	implicit none

	double precision :: h_c
	double precision :: rho_c, p_c, epsilon_c

	h_c = 1 + epsilon_c + (p_c / rho_c)

end subroutine compute_specific_enthalpy_at_center

subroutine compute_specific_internal_energy_at_center(epsilon_c, pressure_constant, rho_c, gamma)

	implicit none

	double precision :: epsilon_c
	double precision :: pressure_constant, rho_c, gamma

	epsilon_c = (pressure_constant * (rho_c ** (gamma - 1))/(gamma - 1))
	
end subroutine compute_specific_internal_energy_at_center

subroutine compute_mag_pressure_constant(capital_l_function_at_center, &
	mag_pressure_constant, rho_c, mag_p_c, gamma, q, pressure_constant)

	use statdisk_disk_globals

	implicit none

	double precision :: capital_l_function_at_center
	double precision :: mag_pressure_constant
	double precision :: rho_c, mag_p_c, gamma, q
	double precision :: denominator, w_func_c, pressure_constant

	w_func_c = rho_c * (1 + ((pressure_constant * gamma * (rho_c ** (gamma - 1))) / (gamma - 1)))
	denominator = (capital_l_function_at_center ** (q - 1)) * (w_func_c ** (q))

	mag_pressure_constant = mag_p_c / (denominator)

end subroutine compute_mag_pressure_constant

subroutine compute_mag_pressure_at_center(mag_p_c, p_c, mag_beta_c)

	use statdisk_disk_globals

	implicit none

	double precision :: mag_p_c
	double precision :: p_c, mag_beta_c

	mag_p_c = p_c / mag_beta_c

end subroutine compute_mag_pressure_at_center

subroutine compute_capital_function_array(full_length, g_tt_array, g_tphi_array, &
	g_phiphi_array, capital_l_function_array)

	use statdisk_disk_globals

	implicit none

	integer :: full_length, full_length_index
	double precision, dimension(1:full_length) :: g_tt_array
	double precision, dimension(1:full_length) :: g_tphi_array
	double precision, dimension(1:full_length) :: g_phiphi_array
	double precision, dimension(1:full_length) :: capital_l_function_array
	double precision :: current_g_tt, current_g_tphi, current_g_phiphi, current_l_function

	do full_length_index = 1, full_length, 1

		current_g_tt = g_tt_array(full_length_index)
		current_g_tphi = g_tphi_array(full_length_index)
		current_g_phiphi = g_phiphi_array(full_length_index)
		current_l_function = current_g_tphi ** 2 - current_g_tt * current_g_phiphi

		capital_l_function_array(full_length_index) = current_l_function
		
	end do

end subroutine compute_capital_function_array

subroutine compute_pressure_at_center(p_c, rho_c, gamma, pressure_constant)

	use statdisk_disk_globals

	implicit none

	double precision :: p_c
	double precision :: rho_c, gamma, pressure_constant

	p_c = pressure_constant * ((rho_c) ** (gamma))

end subroutine compute_pressure_at_center

subroutine compute_cartesian_coordinates(full_length, r_cart_array, z_cart_array, r_coord_array, theta_array)

	implicit none

	integer :: full_length, full_length_index
	double precision, dimension(1:full_length) :: r_cart_array
	double precision, dimension(1:full_length) :: z_cart_array
	double precision, dimension(1:full_length) :: r_coord_array
	double precision, dimension(1:full_length) :: theta_array
	double precision :: current_r_cart, current_z_cart
	double precision :: current_r, current_theta

	do full_length_index = 1, full_length, 1

		current_r = r_coord_array(full_length_index)
		current_theta = theta_array(full_length_index)

		current_r_cart = current_r * Sin(current_theta)
		current_z_cart = current_r * Cos(current_theta)

		r_cart_array(full_length_index) = current_r_cart
		z_cart_array(full_length_index) = current_z_cart

	end do

end subroutine compute_cartesian_coordinates

subroutine bisection_pressure_constant(W_center,W_int,gamma,q,pressure_constant,rho_c,mag_beta_c)
  use statdisk_disk_globals
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  double precision :: W_center,W_int,gamma,q,pressure_constant,rho_c,mag_beta_c
  double precision :: u,v,w,fw,fu,delta,a,upper,denominator,magupper,power
  double precision :: to_bisect_K,stable_expm1
  integer :: i
  logical :: converged
  if (.not.all(ieee_is_finite([W_center,W_int,gamma,q,rho_c,mag_beta_c]))) &
    error stop 'Non-finite central thermodynamic input'
  if (rho_c<=0d0.or.mag_beta_c<=0d0.or.gamma<=1d0.or.q<=1d0) &
    error stop 'Invalid central thermodynamic input'
  delta=W_int-W_center
  if (delta<=0d0) error stop 'The central potential must be below the inner potential'
  a=gamma/(gamma-1d0)
  if (delta>=log(huge(1d0))) error stop 'Potential gap is outside floating-point range'
  upper=stable_expm1(delta)/a
  denominator=-1d0
  if (mag_beta_c<q/(delta*(q-1d0)*a)) denominator=q-delta*mag_beta_c*(q-1d0)*a
  if (denominator>0d0) then
    magupper=delta*(q-1d0)*mag_beta_c/denominator
    if (magupper>0d0) upper=min(upper,magupper)
  end if
  if (.not.ieee_is_finite(upper).or.upper<=0d0) error stop 'Invalid dimensionless pressure bracket'
  u=0d0
  v=upper*(1d0+64d0*epsilon(1d0))
  fu=-delta
  fw=to_bisect_K(W_center,W_int,gamma,q,v,1d0,mag_beta_c)
  if (.not.ieee_is_finite(fw).or.fw<0d0) error stop 'Pressure root is not bracketed'
  converged=.false.
  do i=1,256
    w=u+(v-u)/2d0
    fw=to_bisect_K(W_center,W_int,gamma,q,w,1d0,mag_beta_c)
    if (.not.ieee_is_finite(fw)) error stop 'Non-finite pressure residual'
    if (fw==0d0.or.(v-u)<=2d0*pressure_rtol*max(abs(w),tiny(1d0))) then
      converged=.true.
      exit
    end if
    if (w==u.or.w==v) error stop 'Pressure bisection stagnated before convergence'
    if (fw<0d0) then
      u=w
      fu=fw
    else
      v=w
    end if
  end do
  if (.not.converged) error stop 'Pressure bisection did not converge'
  power=rho_c**(gamma-1d0)
  if (.not.ieee_is_finite(power).or.power<=0d0) error stop 'Invalid density normalization'
  pressure_constant=w/power
  if (.not.ieee_is_finite(pressure_constant).or.pressure_constant<=0d0) &
    error stop 'Invalid pressure constant'
end subroutine bisection_pressure_constant

subroutine find_r_c_index(full_length, r_coord_array, theta_array, potential_array, r_center, r_c_index)

	use statdisk_disk_globals

	implicit none

	integer :: full_length, full_length_index, r_c_index
	double precision, dimension(1:full_length) :: r_coord_array
	double precision, dimension(1:full_length) :: theta_array
	double precision, dimension(1:full_length) :: potential_array
	double precision :: current_theta, current_r_coord, r_center, previous_difference, current_difference

	r_c_index = 0
	previous_difference = huge(1.0d0)

	do full_length_index = 1, full_length, 1
		current_theta = theta_array(full_length_index)
		if (current_theta > ((pi / 2) - 0.00001d0)) then
			current_r_coord = r_coord_array(full_length_index)
			current_difference = abs(current_r_coord - r_center)
			if (current_difference > previous_difference) then
				! Preserve the existing node and tie convention at the center.
				r_c_index = full_length_index - 1
				exit
			else
				previous_difference = current_difference
			end if
		end if

	end do

	if (r_c_index == 0) error stop "No equatorial center node found"

end subroutine find_r_c_index

subroutine find_W_int(full_length, r_length, r_coord_array, theta_array, potential_array, &
    r_int, W_int, r_int_index, r_int_max, W_int_max, r_int_near_index)
    use statdisk_disk_globals
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    integer :: full_length, r_length, full_length_index, r_int_index, r_int_near_index
    integer :: current_full_length_index, full_length_index_2, first, equatorial_first
    double precision :: r_coord_array(full_length), theta_array(full_length), potential_array(full_length)
    double precision :: previous_difference, current_difference, current_theta, current_r_coord
    double precision :: W_int, r_int, current_W_pot, r_int_max, W_int_max, x(4), y(4)
    double precision :: equatorial_value, cubic_radial_value

    r_int_index = 0
    r_int_near_index = 0
    previous_difference = huge(1.0d0)
    do full_length_index = 1, full_length
        current_theta = theta_array(full_length_index)
        if (current_theta >= ((pi/2.0d0)-0.00001d0)) then
            current_r_coord = r_coord_array(full_length_index)
            current_difference = abs(current_r_coord-r_int)
            current_full_length_index = full_length_index
            if (current_difference > previous_difference) then
                r_int_near_index = current_full_length_index-1
                do full_length_index_2 = current_full_length_index, full_length
                    current_W_pot = potential_array(full_length_index_2-1)
                    if (current_W_pot <= 0.0d0) then
                        ! Preserve the deliberately outward auxiliary node.
                        r_int_index = full_length_index_2
                        exit
                    end if
                end do
                exit
            else
                previous_difference = current_difference
            end if
        end if
    end do
    if (r_int_index == 0) error stop "No admissible equatorial inner node found"
    if (r_int < r_int_max) error stop "Inner radius is below the supported inner boundary"
    if (r_length < 4) error stop "At least four radial nodes are required for interpolation"

    if (r_int == r_int_max) then
        ! The fine Python potential already supplies this boundary value.
        W_int = W_int_max
    else
        equatorial_first = full_length-r_length+1
        first = max(equatorial_first, min(r_int_near_index-1, full_length-3))
        if (r_int < r_coord_array(equatorial_first)) then
            ! Include the known boundary when it lies below the first grid node.
            x(1) = r_int_max
            y(1) = W_int_max
            x(2:4) = r_coord_array(equatorial_first:equatorial_first+2)
            y(2:4) = potential_array(equatorial_first:equatorial_first+2)
            if (any(y >= 10.0d0)) error stop "Inner potential interpolation crosses excluded cells"
            W_int = cubic_radial_value(x, y, r_int)
        else
            if (any(potential_array(first:first+3) >= 10.0d0)) &
                error stop "Inner potential interpolation crosses excluded cells"
            W_int = equatorial_value(full_length, r_length, r_coord_array, potential_array, &
                r_int, r_int_near_index)
        end if
    end if
    if (.not. ieee_is_finite(W_int)) error stop "Non-finite interpolated inner potential"
    if (W_int > 0.0d0) error stop "Inner potential is above the supported bound"
end subroutine find_W_int

subroutine read_data(full_length, r_coord_array, theta_array, g_tt_array, g_tphi_array, g_phiphi_array, l_array, potential_array)

	implicit none

	integer :: full_length, full_length_index
	double precision :: r, theta, g_tt, g_tphi, g_phiphi, l, potential
	double precision, dimension(1:full_length) :: r_coord_array
	double precision, dimension(1:full_length) :: theta_array
	double precision, dimension(1:full_length) :: g_tt_array
	double precision, dimension(1:full_length) :: g_tphi_array
	double precision, dimension(1:full_length) :: g_phiphi_array
	double precision, dimension(1:full_length) :: l_array
	double precision, dimension(1:full_length) :: potential_array

	do full_length_index = 1, full_length, 1

		read(1, *) r, theta, g_tt, g_tphi, g_phiphi, l, potential
		r_coord_array(full_length_index) = r
		theta_array(full_length_index) = theta
		g_tt_array(full_length_index) = g_tt
		g_tphi_array(full_length_index) = g_tphi
		g_phiphi_array(full_length_index) = g_phiphi
		l_array(full_length_index) = l
		potential_array(full_length_index) = potential
			
	end do

end subroutine read_data

function r_mb(a_star, M)

	use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan

	implicit none

	double precision :: r_mb
	double precision :: a_star, M

	if (.not. all(ieee_is_finite([a_star, M]))) then
		r_mb = ieee_value(0.0d0, ieee_quiet_nan)
		return
	end if
	if (M <= 0.0d0 .or. abs(a_star) > 1.0d0) then
		r_mb = ieee_value(0.0d0, ieee_quiet_nan)
		return
	end if

	r_mb = 2 * M * (1 - a_star / 2.d0 + Sqrt(1 - a_star))

end function r_mb

function l_kepler(r, a, M)

	use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan

	implicit none

	double precision :: l_kepler
	double precision :: r, a, M, denominator

	if (.not. all(ieee_is_finite([r, a, M]))) then
		l_kepler = ieee_value(0.0d0, ieee_quiet_nan)
		return
	end if
	if (r <= 0.0d0 .or. M <= 0.0d0 .or. abs(a) > M) then
		l_kepler = ieee_value(0.0d0, ieee_quiet_nan)
		return
	end if
	denominator = r ** 1.5d0 - 2 * M * (r ** 0.5d0) + a * (M ** 0.5d0)
	if (denominator == 0.0d0) then
		l_kepler = ieee_value(0.0d0, ieee_quiet_nan)
		return
	end if

	l_kepler = ((M ** (0.5d0)) * (r ** 2 - 2 * a * (M ** 0.5d0) * (r ** 0.5d0) + a ** 2) / denominator)

end function l_kepler

function to_bisect_K(W_center,W_int,gamma,q,pressure_constant,rho_c,mag_beta_c)
  implicit none
  double precision :: W_center,W_int,gamma,q,pressure_constant,rho_c,mag_beta_c,to_bisect_K
  double precision :: x,hminus,stable_log1p
  x=pressure_constant*rho_c**(gamma-1d0)
  hminus=gamma*x/(gamma-1d0)
  to_bisect_K=W_center-W_int+stable_log1p(hminus)+(q/(q-1d0))*(x/(1d0+hminus))/mag_beta_c
end function to_bisect_K

function to_bisect_density(W,W_int,gamma,q,pressure_constant,mag_pressure_constant,capital_l_function,rho)
  implicit none
  double precision :: W,W_int,gamma,q,pressure_constant,mag_pressure_constant,capital_l_function,rho,to_bisect_density
  double precision :: hminus,stable_log1p
  hminus=gamma*pressure_constant*rho**(gamma-1d0)/(gamma-1d0)
  to_bisect_density=W-W_int+stable_log1p(hminus)+q/(q-1d0)*mag_pressure_constant* &
    capital_l_function**(q-1d0)*(rho*(1d0+hminus))**(q-1d0)
end function to_bisect_density

function u_t(capital_l_function, g_phiphi, g_tphi, g_tt, l)

	implicit none

	double precision :: u_t
	double precision :: capital_l_function, g_phiphi, g_tphi, g_tt, l

	if (capital_l_function <= 0.0d0 .or. g_phiphi + 2.0d0*l*g_tphi + l*l*g_tt <= 0.0d0) then
		u_t = 0.0d0
		return
	end if

	u_t = -Sqrt((capital_l_function / (g_phiphi + 2.d0 * l * g_tphi + (l ** 2) * g_tt)))

end function u_t

function u_phi(u_t, l)

	implicit none

	double precision :: u_phi
	double precision :: u_t, l

	u_phi = - u_t * l

end function u_phi

function omega(g_tt,g_tphi, g_phiphi, l)

	implicit none

	double precision :: omega
	double precision :: g_phiphi, g_tphi, g_tt, l

	if (l*g_tphi + g_phiphi == 0.0d0) then
		omega = 0.0d0
		return
	end if

	omega = - ((l * g_tt + g_tphi) / (l * g_tphi + g_phiphi))

end function omega

function u_t_con(u_t, l, omega)

	implicit none

	double precision :: u_t_con
	double precision :: u_t, l, omega

	if (u_t == 0.0d0 .or. 1.0d0-l*omega <= 0.0d0) then
		u_t_con = 0.0d0
		return
	end if

	u_t_con = - ((1.d0) / (u_t * (1 - l * omega)))

end function u_t_con

function u_phi_con(u_t_con, omega)

	implicit none

	double precision :: u_phi_con
	double precision :: u_t_con, omega

	u_phi_con = omega * u_t_con

end function u_phi_con

function Ttt_mixed(density, pressure, mag_pressure, specific_enthalpy, g_tt, g_tphi, g_phiphi, l)

	implicit none

	double precision :: Ttt_mixed
	double precision :: density, pressure, mag_pressure, specific_enthalpy, g_tt, g_tphi, g_phiphi, l

	if (density == 0.0d0) then
		Ttt_mixed = pressure-mag_pressure
		return
	end if

	Ttt_mixed = pressure - mag_pressure - (((g_phiphi + g_tphi * l) * density * specific_enthalpy) &
		/ (g_phiphi + 2 * g_tphi * l + g_tt * (l ** 2)))

end function Ttt_mixed

function Ttphi_mixed(density, specific_enthalpy, g_tt, g_tphi, g_phiphi, l)

	implicit none

	double precision :: Ttphi_mixed
	double precision :: density, specific_enthalpy, g_tt, g_tphi, g_phiphi, l

	if (density == 0.0d0) then
		Ttphi_mixed = 0.0d0
		return
	end if

	Ttphi_mixed = (((g_phiphi + g_tphi * l) * l * density * specific_enthalpy) &
		/ (g_phiphi + 2 * g_tphi * l + g_tt * (l ** 2)))

end function Ttphi_mixed

function Tphiphi_mixed(density, pressure, mag_pressure, specific_enthalpy, g_tt, g_tphi, g_phiphi, l)

	implicit none

	double precision :: Tphiphi_mixed
	double precision :: density, pressure, mag_pressure, specific_enthalpy, g_tt, g_tphi, g_phiphi, l

	if (density == 0.0d0) then
		Tphiphi_mixed = pressure-mag_pressure
		return
	end if

	Tphiphi_mixed = pressure - mag_pressure - (((g_tphi + g_tt * l) * density * specific_enthalpy * l) &
		/ (g_phiphi + 2 * g_tphi * l + g_tt * (l ** 2)))

end function Tphiphi_mixed

function Trr_mixed(pressure, mag_pressure)

	implicit none

	double precision :: Trr_mixed
	double precision :: pressure, mag_pressure

	Trr_mixed = pressure + mag_pressure

end function Trr_mixed

function Tthetatheta_mixed(pressure, mag_pressure)

	implicit none

	double precision :: Tthetatheta_mixed
	double precision :: pressure, mag_pressure

	Tthetatheta_mixed = pressure + mag_pressure

end function Tthetatheta_mixed

function rho_torus(density, pressure, mag_pressure, specific_enthalpy, g_tt, g_tphi, g_phiphi, l)

	implicit none

	double precision :: rho_torus
	double precision :: density, pressure, mag_pressure, specific_enthalpy, g_tt, g_tphi, g_phiphi, l

	if (density == 0.0d0) then
		rho_torus = 2.0d0*(pressure+mag_pressure)
		return
	end if
	
	rho_torus = (((density * specific_enthalpy) * (g_phiphi - g_tt * (l ** 2))) / (g_phiphi + 2 * g_tphi * l + g_tt * &
		(l ** 2))) + 2 * (pressure + mag_pressure)

end function rho_torus

function volume_element(F0, F1, F2, r, theta)

	implicit none

	double precision :: F0, F1, F2, r, theta
	double precision :: volume_element

	volume_element = Sqrt(Exp(2*F0 + 4*F1 + 2*F2) * (r ** 4) * (Sin(theta) ** 2))

end function volume_element

function compute_F1(g_thetatheta, r)

	implicit none

	double precision :: g_thetatheta, r
	double precision :: compute_F1

	compute_F1 = (1.d0/2.d0) * Log(g_thetatheta / (r ** 2))

end function compute_F1

function compute_W(g_phiphi, g_tphi)

	implicit none

	double precision :: g_phiphi, g_tphi
	double precision :: compute_W

	compute_W = - g_tphi / g_phiphi

end function compute_W

function compute_F2(g_phiphi, r, theta)

	implicit none

	double precision :: g_phiphi, r, theta
	double precision :: compute_F2

	compute_F2 = (1.d0/2.d0) * Log(g_phiphi / ((r ** 2) * (Sin(theta) ** 2)))

end function compute_F2

function compute_F0(g_tt, g_tphi, g_phiphi, r_H, r)

	implicit none

	double precision :: g_tt, g_tphi, g_phiphi, r_H, r
	double precision :: compute_F0

	compute_F0 = (1.d0/2.d0) * Log((1/(1 - r_H/r)) * ((g_tphi ** 2 - g_tt * g_phiphi)/(g_phiphi)))

end function compute_F0

function transformation_to_BL_coordinates(r, R_H_BL, a)

	implicit none

	double precision :: R_H_BL, a, r
	double precision :: transformation_to_BL_coordinates

	transformation_to_BL_coordinates = r + (((a) ** 2) / (R_H_BL))

end function transformation_to_BL_coordinates



function lapse_function(g_tt, g_tphi, g_phiphi)

	implicit none

	double precision :: g_tt, g_tphi, g_phiphi
	double precision :: lapse_function

	if (g_phiphi == 0.0d0 .and. g_tphi == 0.0d0) then
		if (g_tt > 0.0d0) error stop "Invalid metric on the axis"
		lapse_function = Sqrt(-g_tt)
		return
	end if

	lapse_function = Sqrt((g_tphi **2 - g_tt*g_phiphi)/(g_phiphi))

end function lapse_function


function shift_vector_phi_con(g_tphi, g_phiphi)

	implicit none

	double precision :: g_tphi, g_phiphi
	double precision :: shift_vector_phi_con

	if (g_phiphi == 0.0d0) then
		if (g_tphi /= 0.0d0) error stop "Invalid metric on the axis"
		shift_vector_phi_con = 0.0d0
		return
	end if

	shift_vector_phi_con = g_tphi/g_phiphi

end function shift_vector_phi_con

function lorentz_factor(lapse_function, u_t_con)

	implicit none

	double precision :: lapse_function, u_t_con
	double precision :: lorentz_factor

	lorentz_factor = lapse_function * u_t_con

end function lorentz_factor

function v_phi_con(u_phi_con, lorentz_factor, shift_vector_phi_con, lapse_function)

	implicit none

	double precision :: lapse_function, u_phi_con, lorentz_factor, shift_vector_phi_con
	double precision :: v_phi_con

	v_phi_con = u_phi_con / lorentz_factor + shift_vector_phi_con / lapse_function

end function v_phi_con

function v_phi_cov(u_phi, lorentz_factor)

	implicit none

	double precision :: u_phi, lorentz_factor
	double precision :: v_phi_cov

	v_phi_cov = u_phi / lorentz_factor

end function v_phi_cov

function xi(density, specific_enthalpy, lorentz_factor)

	implicit none

	double precision :: density, specific_enthalpy, lorentz_factor
	double precision :: xi

	xi = density * specific_enthalpy * (lorentz_factor**2)

end function xi

function B_phi_con(lapse_function, magnetic_pressure, g_tt, g_tphi, g_phiphi, l, u_t)

	implicit none

	double precision :: lapse_function, magnetic_pressure, g_tt, g_tphi, g_phiphi, l, u_t
	double precision :: B_phi_con

	B_phi_con = lapse_function * Sqrt((2*magnetic_pressure)/(g_phiphi + 2 * l * g_tphi + (l**2) * g_tt)) * (1.d0/u_t)

end function B_phi_con

function four_vector_b_phi_con(magnetic_pressure, g_tt, g_tphi, g_phiphi, l)

	implicit none

	double precision :: magnetic_pressure, g_tt, g_tphi, g_phiphi, l
	double precision :: four_vector_b_phi_con

	four_vector_b_phi_con = Sqrt((2*magnetic_pressure)/(g_phiphi + 2 * l * g_tphi + (l**2) * g_tt))


end function four_vector_b_phi_con


function four_vector_b_0_con(b_four_phi_con, l)

	implicit none

	double precision :: b_four_phi_con, l
	double precision :: four_vector_b_0_con

	four_vector_b_0_con = l * b_four_phi_con


end function four_vector_b_0_con

function r_to_compactified(r, rh)
	
	implicit none

	double precision :: r, rh
	double precision :: r_to_compactified

	r_to_compactified = Sqrt(r**2 - rh**2)/(1+Sqrt(r**2 - rh**2))

end function r_to_compactified

double precision function compactified_to_r(x, r_H)

    implicit none

    double precision, intent(in) :: x, r_H

    compactified_to_r = sqrt((x / (1.0d0 - x))**2 + r_H**2)

end function compactified_to_r


double precision function stable_log1p(x) result(value)
  implicit none
  double precision, intent(in) :: x
  double precision :: y
  y=1d0+x
  if (y<=0d0) error stop 'log1p outside its physical domain'
  if (y==1d0) then
    value=x
  else
    value=log(y)*(x/(y-1d0))
  end if
end function stable_log1p

double precision function stable_expm1(x) result(value)
  implicit none
  double precision, intent(in) :: x
  if (abs(x)<1d-5) then
    value=x*(1d0+x*(.5d0+x*(1d0/6d0+x*(1d0/24d0+x/120d0))))
  else
    value=exp(x)-1d0
  end if
end function stable_expm1
