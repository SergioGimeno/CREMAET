module global

	implicit none

	double precision, parameter :: pi = ACOS(-1.0d0)

end module global

program compute_kerr_metric

	use global
	use, intrinsic :: ieee_arithmetic, only: ieee_is_finite

	implicit none

	integer, parameter :: default_x_length = 251, default_theta_length = 30
	integer :: length, x_length, theta_length, ios
	double precision :: M, J, a, a_star
	double precision :: r_h, r_kerr_h, r_h_new_coord, ct_func, ct, W
	double precision, dimension (:), allocatable :: x_array
	double precision, dimension (:), allocatable :: theta_array
	double precision, dimension (:), allocatable :: F1_array
	double precision, dimension (:), allocatable :: F2_array
	double precision, dimension (:), allocatable :: F0_array
	double precision, dimension (:), allocatable :: W_array
	double precision, dimension (:), allocatable :: r_array

	x_length = default_x_length
	theta_length = default_theta_length
	select case (command_argument_count())
	case (0)
		! Keep the original resolution when no arguments are supplied.
	case (2)
		x_length = grid_size_argument(1)
		theta_length = grid_size_argument(2)
	case default
		error stop "Usage: ./create_metric_input [x_length theta_length]"
	end select
	if (x_length < 10 .or. theta_length < 4) &
		error stop "Kerr grid requires x_length >= 10 and theta_length >= 4"
	if (x_length > huge(length)/theta_length) error stop "Too many Kerr metric grid points"
	length = x_length * theta_length

	open(unit=1, file="first_metric_parameters.dat", status="old", action="read")
	read(1, *, iostat=ios) M, J
	if (ios /= 0) error stop "Expected M and J in first_metric_parameters.dat"
	close(1)
	if (.not. all(ieee_is_finite([M, J]))) error stop "Non-finite Kerr parameters"
	if (M <= 0.0d0) error stop "Kerr mass must be positive"

	a = J / M
	a_star = a / M

	if (.not. ieee_is_finite(a_star)) error stop "Non-finite Kerr spin"
	if (abs(a_star) >= 1.0d0) error stop "This generator requires subextremal Kerr: abs(J) < M**2"
	r_h = 2d0*M*Sqrt((1d0-a_star)*(1d0+a_star))

	allocate(x_array(length), theta_array(length), F1_array(length), F2_array(length), &
		F0_array(length), W_array(length), r_array(length), stat=ios)
	if (ios /= 0) error stop "Could not allocate the Kerr metric grid"

	ct = ct_func(M, r_h, a)

	print *, ct, r_h

	call compute_x_array(length, x_length, theta_length, x_array)
	call compute_r_array(length, x_array, r_array, r_h, a)
	call compute_theta_array(length, x_length, theta_length, theta_array)
	call compute_F1_array(length, r_array, theta_array, F1_array, r_h, ct)
	call compute_F2_array(length, r_array, theta_array, F1_array, F2_array, r_h, ct)
	call compute_F0_array(length, F2_array, F0_array)
	call compute_W_array(length, r_array, W_array, F1_array, F2_array, r_h, ct, a)

	W = W_array(1)

	open(unit=2, file="initial_metric_data.dat", status="replace", action="write")
	open(unit=4, file="metric_parameters.dat", status="replace", action="write")
	call print_new_metric_to_file(length, x_array, theta_array, F1_array, F2_array, F0_array, W_array)
	call print_initial_parameters(r_h, W, M, J)

	close(2)
	close(4)

contains

	integer function grid_size_argument(index_arg) result(n)
		integer, intent(in) :: index_arg
		character(len=64) :: arg
		integer :: status

		call get_command_argument(index_arg, arg, status=status)
		if (status /= 0) error stop "Could not read a Kerr grid dimension"
		arg = adjustl(arg)
		if (len_trim(arg) == 0 .or. verify(trim(arg), "0123456789") /= 0) &
			error stop "Kerr grid dimensions must be positive integers"
		read(arg, *, iostat=status) n
		if (status /= 0) error stop "Kerr grid dimension is outside the integer range"
	end function grid_size_argument

end program compute_kerr_metric

subroutine print_initial_parameters(r_h, W, M, J)

	implicit none

	double precision :: r_h, W, M, J

	write(4, *) r_h, W, M, J, M, J, 0, 0, 1

end subroutine print_initial_parameters


subroutine print_new_metric_to_file(length, x_array, theta_array, F1_array, F2_array, F0_array, W_array)

	implicit none

	integer :: length, length_index
	double precision, dimension(1:length) :: x_array
	double precision, dimension(1:length) :: theta_array
	double precision, dimension(1:length) :: W_array
	double precision, dimension(1:length) :: F1_array
	double precision, dimension(1:length) :: F2_array
	double precision, dimension(1:length) :: F0_array
	double precision :: current_x, current_theta, current_F1, current_F2, current_F0, current_W

	do length_index = 1, length, 1

		current_x = x_array(length_index)
		current_theta = theta_array(length_index)
		current_F1 = F1_array(length_index)
		current_F2 = F2_array(length_index)
		current_F0 = F0_array(length_index)
		current_W = W_array(length_index)

		write(2, *) current_x, current_theta, current_F1, current_F2, current_F0, 0.0d0, current_W
		
	end do

end subroutine print_new_metric_to_file

subroutine compute_W_array(length, r_array, W_array, F1_array, F2_array, r_h, ct, a)

	implicit none

	integer :: length, length_index
	double precision, dimension(1:length) :: r_array
	double precision, dimension(1:length) :: W_array
	double precision, dimension(1:length) :: F1_array
	double precision, dimension(1:length) :: F2_array
	double precision :: current_r, current_W, current_F1, ct, r_h, current_F2, a
	double precision :: W

	do length_index = 1, length, 1

		current_r = r_array(length_index)
		current_F1 = F1_array(length_index)
		current_F2 = F2_array(length_index)
		if (a >= 0) then
			current_W = W(current_F1, current_F2, ct, current_r, r_h)
		else
			current_W = -W(current_F1, current_F2, ct, current_r, r_h)
		end if

		W_array(length_index) = current_W

	end do


end subroutine compute_W_array

subroutine compute_F0_array(length, F2_array, F0_array)

	implicit none

	integer :: length, length_index
	double precision, dimension(1:length) :: F0_array
	double precision, dimension(1:length) :: F2_array
	double precision :: current_F0, current_F2
	double precision :: F0

	do length_index = 1, length, 1

		current_F2 = F2_array(length_index)
		current_F0 = F0(current_F2)

		F0_array(length_index) = current_F0

	end do


end subroutine compute_F0_array

subroutine compute_F2_array(length, r_array, theta_array, F1_array, F2_array, r_h, ct)

	implicit none

	integer :: length, length_index
	double precision, dimension(1:length) :: r_array
	double precision, dimension(1:length) :: theta_array
	double precision, dimension(1:length) :: F1_array
	double precision, dimension(1:length) :: F2_array
	double precision :: current_r, current_theta, current_F1, ct, r_h, current_F2
	double precision :: expF2

	do length_index = 1, length, 1

		current_r = r_array(length_index)
		current_theta = theta_array(length_index)
		current_F1 = F1_array(length_index)
		current_F2 = (1.d0/2.d0) * Log(expF2(current_F1, ct, current_r, r_h, current_theta))

		F2_array(length_index) = current_F2

	end do


end subroutine compute_F2_array

subroutine compute_F1_array(length, r_array, theta_array, F1_array, r_h, ct)

	implicit none

	integer :: length, length_index
	double precision, dimension(1:length) :: r_array
	double precision, dimension(1:length) :: theta_array
	double precision, dimension(1:length) :: F1_array
	double precision :: current_r, current_theta, current_F1, ct, r_h
	double precision :: expF1

	do length_index = 1, length, 1

		current_r = r_array(length_index)
		current_theta = theta_array(length_index)
		current_F1 = (1.d0/2.d0) * Log(expF1(ct, current_r, r_h, current_theta))

		F1_array(length_index) = current_F1
		
	end do


end subroutine compute_F1_array

subroutine compute_theta_array(length, x_length, theta_length, theta_array)

	use global

	implicit none

	integer :: x_index, theta_index, x_length, theta_length, length, index
	double precision, dimension(1:length) :: theta_array
	double precision :: initial_theta, current_theta

	initial_theta = 0.d0
	current_theta = initial_theta
	index = 1

	do theta_index = 1, theta_length, 1

		do x_index = 1, x_length, 1

			theta_array(index) = current_theta

			index = index + 1
			
		end do

		current_theta = (pi / 2) * theta_index / (theta_length - 1)
		
	end do

end subroutine compute_theta_array

subroutine compute_r_array(length, x_array, r_array, r_h, a)

	use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_positive_inf

	implicit none

	integer :: length, length_index
	double precision, dimension(1:length) :: x_array
	double precision, dimension(1:length) :: r_array
	double precision :: current_x, current_r, r_h, a

	do length_index = 1, length, 1

		current_x = x_array(length_index)
		if (current_x == 1.0d0) then
			current_r = ieee_value(0.0d0, ieee_positive_inf)
		else
			current_r = Sqrt(r_h ** 2 + (current_x / (1 - current_x)) ** 2)
		end if
		r_array(length_index) = current_r
		
	end do

end subroutine compute_r_array

subroutine compute_x_array(length, x_length, theta_length, x_array)

	implicit none

	integer :: x_index, theta_index, x_length, theta_length, length, index
	double precision, dimension(1:length) :: x_array
	double precision :: initial_x, current_x

	initial_x = 0.d0
	index = 1

	do theta_index = 1, theta_length, 1

		current_x = initial_x

		do x_index = 1, x_length, 1

			x_array(index) = current_x
			current_x = dble(x_index) / dble(x_length - 1)
			
			index = index + 1
			
		end do
		
	end do

end subroutine compute_x_array

function ct_func(M, r_h, a)

	implicit none

	double precision :: M, r_h, a
	double precision :: ct_func

	ct_func = -a*(a/(M+r_h/2d0))

end function ct_func

function r_h_new_coord(r_kerr_h, a)

	implicit none

	double precision :: r_kerr_h, a
	double precision :: r_h_new_coord

	r_h_new_coord =  r_kerr_h - (a ** 2)/(r_kerr_h)

end function r_h_new_coord

function r_kerr_h(M, a)

	implicit none

	double precision :: M, a
	double precision :: r_kerr_h

	r_kerr_h = M + M*Sqrt((1d0-a/M)*(1d0+a/M))

end function r_kerr_h

function expF1(ct, r, r_h, theta)

	implicit none

	double precision :: ct, r, r_h, theta
	double precision :: expF1

	expF1 = (1 - ct/r)**2 + (ct*(ct - r_h)*Cos(theta)**2)/r**2

end function expF1

function expF2(F1, ct, r, r_h, theta)

	implicit none

	double precision :: ct, r, r_h, theta, F1
	double precision :: expF2

	expF2 = (((1 - ct/r)**2 + (ct*(ct - r_h))/r**2)**2 + &
		(ct*(-ct + r_h)*(1 - r_h/r)*Sin(theta)**2)/r**2)/Exp(2*F1)

end function expF2

function F0(F2)

	implicit none

	double precision :: F2
	double precision :: F0

	F0 = - F2

end function F0

function W(F1, F2, ct, r, r_h)

	implicit none

	double precision :: F1, F2, ct, r, r_h
	double precision :: W

	W = ((1 - ct/r)*Sqrt(ct*(ct - r_h))*(-2*ct + r_h))/(Exp(2*(F1 + F2))*r**3)

end function W
