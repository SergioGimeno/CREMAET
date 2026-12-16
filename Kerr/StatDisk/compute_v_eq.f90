module global

	implicit none

	double precision, parameter :: pi = 4.d0 * ATAN(1.d0)

end module global

program compute_disk

	use global

	implicit none

	integer :: length, x_length
	double precision :: theta, x, F1, F2, F0, W, phi, a, a_star
	double precision :: r_H, W_H, M_H, J_H, M_ADM, J_ADM, M_SF, J_SF, m
	double precision :: rho_c, gamma, q, mag_beta_c, r_int, K, alpha, a_par
	double precision, dimension(:), allocatable :: theta_array
	double precision, dimension(:), allocatable :: x_array
	double precision, dimension(:), allocatable :: F1_array
	double precision, dimension(:), allocatable :: F2_array
	double precision, dimension(:), allocatable :: F0_array
	double precision, dimension(:), allocatable :: phi_array
	double precision, dimension(:), allocatable :: W_array
	double precision, dimension(:), allocatable :: r_coord_array
	double precision, dimension(:), allocatable :: r_cart_array
	double precision, dimension(:), allocatable :: z_cart_array
	double precision, dimension(:), allocatable :: perimeteral_coordinate_array
	double precision, dimension(:), allocatable :: peri_r_cart_array
	double precision, dimension(:), allocatable :: peri_z_cart_array

	double precision :: compute_M_ADM_from_data, compute_J_ADM_from_data
	double precision :: v_H, a_eq, M_ADM_from_data, J_ADM_from_data
	double precision :: r_max, r_int_max, r_center, peri_r_center, peri_r_max

	open(unit=1, file="new_initial_data.dat", status="old")
	open(unit=2, file="metric_parameters.dat", status="old")
	open(unit=4, file="full_metric_length.dat", status="old")
	open(unit=5, file="r_int_max_r_center.txt", status="old")
	open(unit=8, file="perimeteral_r_center.dat", status="old")
	read(4, *) length, x_length
	if (length <= 0 .or. x_length <= 0) error stop "Grid dimensions must be positive"
	if (mod(length, x_length) /= 0) error stop "Grid dimensions do not form rectangular blocks"
	if (x_length < 16) error stop "Too few metric nodes for the ADM diagnostics"
	read(5, *) r_int_max, r_center
	read(8, *) peri_r_center

	r_max = 30 * r_center
	peri_r_max = 30 * peri_r_center

	allocate(theta_array(1:length))
	allocate(x_array(1:length))
	allocate(F1_array(1:length))
	allocate(F2_array(1:length))
	allocate(F0_array(1:length))
	allocate(phi_array(1:length))
	allocate(W_array(1:length))
	allocate(r_coord_array(1:length))
	allocate(r_cart_array(1:length))
	allocate(z_cart_array(1:length))
	allocate(perimeteral_coordinate_array(1:length))
	allocate(peri_r_cart_array(1:length))
	allocate(peri_z_cart_array(1:length))

	read(2, *) r_H, W_H, M_H, J_H, M_ADM, J_ADM, M_SF, J_SF, m

	call read_data(length, theta_array, x_array, F1_array, F2_array, F0_array, phi_array, W_array)

	v_H = Sqrt(Exp(2 * F2_array(length - x_length + 1)) * (r_H ** 2) * &
		(Sin(theta_array(length - x_length + 1)) ** 2)) * W_array(length - x_length + 1)

	a_eq = (2*v_H)/(1 + v_H**2)

	M_ADM_from_data = compute_M_ADM_from_data(r_H, x_array(length - 15), theta_array(length - 15), &
	F0_array(length - 15), F2_array(length - 15), W_array(length - 15))
	J_ADM_from_data = compute_J_ADM_from_data(r_H, x_array(length - 15), F2_array(length - 15), W_array(length - 15))

	! print *, "    Velocity of the horizon = ", v_H, "Equivalent spin parameter = ", a_eq
	open(unit=99, file="v_H_a_eq_M_J_ADM_data.dat")
	write(99, *) v_H, a_eq, M_ADM_from_data, J_ADM_from_data
	close(99)

	call fill_r_coord_array(length, x_array, r_coord_array, r_H)
	call compute_cartesian_coordinates(length, r_cart_array, z_cart_array, r_coord_array, theta_array)
	call compute_perimeteral_coordinate(length, r_coord_array, perimeteral_coordinate_array, F2_array, theta_array)
	call compute_peri_cartesian_coordinates(length, peri_r_cart_array, peri_z_cart_array, &
	perimeteral_coordinate_array, theta_array)
	open(unit=7, file="phi_distr.dat")
	call write_phi_to_file(length, r_cart_array, z_cart_array, phi_array, r_coord_array, r_max)
	close(7)
	open(unit=89, file="perimeteral_phi_distr.dat")
	call write_peri_phi_to_file(length, peri_r_cart_array, peri_z_cart_array, &
	phi_array, perimeteral_coordinate_array, peri_r_max)
	close(89)


	close(1)
	close(2)
	close(4)
	close(5)
	close(8)

end program compute_disk

subroutine write_peri_phi_to_file(full_length, peri_r_cart_array, peri_z_cart_array, &
	phi_array, perimeteral_coordinate_array, peri_r_max)

	implicit none

	integer :: full_length, full_length_index
	double precision, dimension(1:full_length) :: peri_r_cart_array
	double precision, dimension(1:full_length) :: peri_z_cart_array
	double precision, dimension(1:full_length) :: perimeteral_coordinate_array
	double precision, dimension(1:full_length) :: phi_array
	double precision :: current_r_cart, current_z_cart, current_phi, current_r_coord, peri_r_max

	do full_length_index = 1, full_length, 1
		
		current_r_cart = peri_r_cart_array(full_length_index)
		current_z_cart = peri_z_cart_array(full_length_index)
		current_phi = phi_array(full_length_index)
		current_r_coord = perimeteral_coordinate_array(full_length_index)

		if (current_phi == current_phi) then

			if (abs(current_phi) <= 1.0d-10) then

				current_phi = 0.d0

			end if

			if (current_r_coord <= peri_r_max) then

				write(89, *) current_r_cart, -current_z_cart, current_phi

			else

			end if

		else 

		end if

	end do

end subroutine write_peri_phi_to_file

subroutine write_phi_to_file(full_length, r_cart_array, z_cart_array, phi_array, r_coord_array, r_max)

	implicit none

	integer :: full_length, full_length_index
	double precision, dimension(1:full_length) :: r_cart_array
	double precision, dimension(1:full_length) :: z_cart_array
	double precision, dimension(1:full_length) :: r_coord_array
	double precision, dimension(1:full_length) :: phi_array
	double precision :: current_r_cart, current_z_cart, current_phi, r_max, current_r_coord

	do full_length_index = 1, full_length, 1
		
		current_r_cart = r_cart_array(full_length_index)
		current_z_cart = z_cart_array(full_length_index)
		current_phi = phi_array(full_length_index)
		current_r_coord = r_coord_array(full_length_index)

		if (current_phi == current_phi) then

			if (abs(current_phi) <= 1.0d-10) then

				current_phi = 0.d0

			end if

			if (current_r_coord <= r_max) then

				if (current_phi /= 0.d0) then

					write(7, *) current_r_cart, -current_z_cart, current_phi

				else

				end if

			else

			end if

		else 

		end if

	end do

end subroutine write_phi_to_file

subroutine compute_peri_cartesian_coordinates(full_length, peri_r_cart_array, peri_z_cart_array, &
	perimeteral_coordinate_array, theta_array)

	use, intrinsic :: ieee_arithmetic, only: ieee_is_finite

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

		if (ieee_is_finite(current_perimeteral_r)) then
			current_peri_r_cart = current_perimeteral_r * Sin(current_theta)
			current_peri_z_cart = current_perimeteral_r * Cos(current_theta)
		else
			! Extended coordinates of the excluded x=1 endpoint; avoid infinity*0 on the axis.
			current_peri_r_cart = current_perimeteral_r
			current_peri_z_cart = current_perimeteral_r
			if (current_theta == 0.0d0) current_peri_r_cart = 0.0d0
			if (current_theta == acos(-1.0d0)/2.0d0) current_peri_z_cart = 0.0d0
		end if

		peri_r_cart_array(full_length_index) = current_peri_r_cart
		peri_z_cart_array(full_length_index) = current_peri_z_cart

	end do

end subroutine compute_peri_cartesian_coordinates

subroutine compute_cartesian_coordinates(length, r_cart_array, z_cart_array, r_coord_array, theta_array)

	use, intrinsic :: ieee_arithmetic, only: ieee_is_finite

	implicit none

	integer :: length, length_index
	double precision, dimension(1:length) :: r_cart_array
	double precision, dimension(1:length) :: z_cart_array
	double precision, dimension(1:length) :: r_coord_array
	double precision, dimension(1:length) :: theta_array
	double precision :: current_r_cart, current_z_cart
	double precision :: current_r, current_theta

	do length_index = 1, length, 1

		current_r = r_coord_array(length_index)
		current_theta = theta_array(length_index)

		if (ieee_is_finite(current_r)) then
			current_r_cart = current_r * Sin(current_theta)
			current_z_cart = current_r * Cos(current_theta)
		else
			! Extended coordinates of the excluded x=1 endpoint; avoid infinity*0 on the axis.
			current_r_cart = current_r
			current_z_cart = current_r
			if (current_theta == 0.0d0) current_r_cart = 0.0d0
			if (current_theta == acos(-1.0d0)/2.0d0) current_z_cart = 0.0d0
		end if

		r_cart_array(length_index) = current_r_cart
		z_cart_array(length_index) = current_z_cart

	end do

end subroutine compute_cartesian_coordinates

subroutine compute_perimeteral_coordinate(full_length, r_coord_array, perimeteral_coordinate_array, F2_array, theta_array)

	use global

	implicit none

	integer :: full_length, full_length_index
	double precision, dimension(1:full_length) :: perimeteral_coordinate_array
	double precision, dimension(1:full_length) :: r_coord_array
	double precision, dimension(1:full_length) :: F2_array
	double precision, dimension(1:full_length) :: theta_array
	double precision :: current_perimeteral_coordinate, current_r_coord, current_F2, current_theta

	do full_length_index = 1, full_length

		current_F2 = F2_array(full_length_index)
		current_theta = theta_array(full_length_index)
		current_r_coord = r_coord_array(full_length_index)

		current_perimeteral_coordinate = Exp(current_F2) * current_r_coord

		perimeteral_coordinate_array(full_length_index) = current_perimeteral_coordinate

	end do
	
end subroutine compute_perimeteral_coordinate

subroutine read_data(length, theta_array, x_array, F1_array, F2_array, F0_array, phi_array, W_array)

	implicit none

	integer :: length, length_index
	double precision :: theta, x, F1, F2, F0, phi, W
	double precision, dimension(1:length) :: theta_array
	double precision, dimension(1:length) :: x_array
	double precision, dimension(1:length) :: F1_array
	double precision, dimension(1:length) :: F2_array
	double precision, dimension(1:length) :: F0_array
	double precision, dimension(1:length) :: phi_array
	double precision, dimension(1:length) :: W_array

	do length_index = 1, length, 1

		read(1, *) x, theta, F1, F2, F0, phi, W
		theta_array(length_index) = theta
		x_array(length_index) = x
		F1_array(length_index) = F1
		F2_array(length_index) = F2
		F0_array(length_index) = F0
		phi_array(length_index) = phi
		W_array(length_index) = W
			
	end do

end subroutine read_data

subroutine fill_r_coord_array(length, x_array, r_coord_array, r_H)

	use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_positive_inf

	implicit none

	integer :: length, length_index
	double precision, dimension(1:length) :: r_coord_array
	double precision, dimension(1:length) :: x_array
	double precision :: r_H
	double precision :: current_r_coord, current_x

	do length_index = 1, length, 1

		current_x = x_array(length_index)

		if (current_x == 1.0d0) then
			current_r_coord = ieee_value(0.0d0, ieee_positive_inf)
		else
			current_r_coord = Sqrt(((current_x) / (1 - current_x)) ** 2 + r_H ** 2)
		end if
		r_coord_array(length_index) = current_r_coord

	end do

end subroutine fill_r_coord_array

function compute_M_ADM_from_data(r_H, x_value, theta_value, F0_value, F2_value, W_value)

	implicit none

	double precision :: r_H, x_value, theta_value, F0_value, F2_value, W_value
	double precision :: compute_M_ADM_from_data
	double precision :: current_N, r_value, exp2F0, exp2F2

	exp2F0 = Exp(2 * F0_value)
	exp2F2 = Exp(2 * F2_value)

	r_value = Sqrt(((x_value)/(1 - x_value)) ** 2 + (r_H) ** 2)

	current_N = 1 - ((r_H)/(r_value))

	compute_M_ADM_from_data = ((- exp2F0 * current_N + exp2F2 * (r_value ** 2) * &
		(W_value ** 2) * (Sin(theta_value) ** 2)) + 1) * (r_value / 2)

end function compute_M_ADM_from_data

function compute_J_ADM_from_data(r_H, x_value, F2_value, W_value)

	implicit none

	double precision :: x_value, F2_value, W_value
	double precision :: compute_J_ADM_from_data
	double precision :: r_value, exp2F2, r_H

	exp2F2 = Exp(2 * F2_value)

	r_value = Sqrt(((x_value)/(1 - x_value)) ** 2 + (r_H) ** 2)

	compute_J_ADM_from_data = -(- exp2F2 * (r_value ** 2) * &
		(W_value)) * (r_value / 2)

end function compute_J_ADM_from_data
