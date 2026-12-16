module global

	implicit none

	double precision, parameter :: pi = 4.d0 * ATAN(1.d0)

end module global

program compute_disk

	use global

	implicit none

	integer :: full_length, x_length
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
	double precision, dimension(:), allocatable :: Ttphi_mixed_array
	double precision, dimension(:), allocatable :: Total_energy_density_array
	double precision, dimension(:), allocatable :: differential_SF_mass_array

	double precision :: w_phi, mu
	double precision :: r_int_max, r_center, peri_r_center, r_max, peri_r_max
	double precision :: Total_energy_density_function, r_max_computations

	open(unit=1, file="new_initial_data.dat", status="old")
	open(unit=2, file="metric_parameters.dat", status="old")
	open(unit=3, file="full_metric_length.dat", status="old")
	open(unit = 4, file="field_Total_energy_density.dat")
	open(unit = 5, file="field_Total_energy_density_peri.dat")
!   open(unit = 40, file="field_Total_angular_momentum_density.dat")
!   open(unit = 7, file="field_Total_angular_momentum_density_peri.dat")
	open(unit=8, file="r_int_max_r_center.txt", status="old")
	open(unit=9, file="perimeteral_r_center.dat", status="old")
	open(unit = 50, file="radial_field_Total_energy_density.dat")
	open(unit = 51, file="radial_field_Total_energy_density_peri.dat")
	open(unit = 52, file="total_SF_mass_integrand.dat")

	read(3, *) full_length, x_length
	if (full_length <= 0 .or. x_length <= 0) error stop "Grid dimensions must be positive"
	if (mod(full_length, x_length) /= 0) error stop "Grid dimensions do not form rectangular blocks"
	read(8, *) r_int_max, r_center
	read(9, *) peri_r_center

	open(unit=100, file="r_max_computations.dat")
	read(100,*) r_max_computations
	close(100)

	r_max = 30 * r_center
	peri_r_max = 30 * peri_r_center

	allocate(theta_array(1:full_length))
	allocate(x_array(1:full_length))
	allocate(F1_array(1:full_length))
	allocate(F2_array(1:full_length))
	allocate(F0_array(1:full_length))
	allocate(phi_array(1:full_length))
	allocate(W_array(1:full_length))
	allocate(r_coord_array(1:full_length))
	allocate(r_cart_array(1:full_length))
	allocate(z_cart_array(1:full_length))
	allocate(perimeteral_coordinate_array(1:full_length))
	allocate(peri_r_cart_array(1:full_length))
	allocate(peri_z_cart_array(1:full_length))
	allocate(Ttphi_mixed_array(1:full_length))
	allocate(Total_energy_density_array(1:full_length))
	allocate(differential_SF_mass_array(1:full_length))

	read(2, *) r_H, W_H, M_H, J_H, M_ADM, J_ADM, M_SF, J_SF, m

	w_phi = W_H * m
	mu = 1.d+0
	! print *, mu

	call read_data(full_length, theta_array, x_array, F1_array, F2_array, F0_array, phi_array, W_array)

	call fill_r_coord_array(full_length, x_array, r_coord_array, r_H)
	call compute_cartesian_coordinates(full_length, r_cart_array, z_cart_array, r_coord_array, theta_array)
	call compute_perimeteral_coordinate(full_length, r_coord_array, perimeteral_coordinate_array, F2_array, theta_array)
	call compute_peri_cartesian_coordinates(full_length, peri_r_cart_array, peri_z_cart_array, &
	perimeteral_coordinate_array, theta_array)

	! print *, F0_array(full_length - 800)
	! print *, w_phi
	! print *, W_array(full_length - 800)
	! print *, phi_array(full_length - 800)
	! print *, r_coord_array(full_length - 800)
	! print *, r_H
	! print *, m
	! print *, mu

	! print *, Total_energy_density_function(F0_array(full_length - 800), w, W_array(full_length - 800), &
		! phi_array(full_length - 800), r_coord_array(full_length - 800), r_H, m, mu)

!   call compute_Ttphi_array(full_length, Ttphi_mixed_array, F0_array, W_array, &
!   r_coord_array, phi_array, w_phi, m, mu, r_H)
	call compute_Total_energy_dens_array(full_length, Total_energy_density_array, F0_array, W_array, &
	r_coord_array, phi_array, w_phi, m, mu, r_H, x_length, x_array, theta_array, W_H)

	call write_total_energy_density_to_file(full_length, r_cart_array, z_cart_array, &
	Total_energy_density_array, r_max, theta_array)
	call write_peri_total_energy_density_to_file(full_length, peri_r_cart_array, peri_z_cart_array, &
	Total_energy_density_array, peri_r_max, theta_array)
	call compute_SF_total_mass(full_length, r_coord_array, theta_array, r_H, F0_array, F1_array, F2_array, &
	differential_SF_mass_array, Total_energy_density_array)
	call write_differential_SF_mass_array_to_file(full_length, r_coord_array, theta_array, &
	differential_SF_mass_array, r_max_computations)
!   call write_total_ang_mom_density_to_file(full_length, r_cart_array, z_cart_array, &
!   Ttphi_mixed_array, r_max)
!   call write_peri_total_ang_mom_density_to_file(full_length, peri_r_cart_array, peri_z_cart_array, &
!   Ttphi_mixed_array, peri_r_max)

	close(1)
	close(2)
	close(3)
	close(4)
	close(5)
!   close(40)
!   close(7)
	close(8)
	close(9)
	close(50)
	close(51)
	close(52)

end program compute_disk

subroutine write_differential_SF_mass_array_to_file(full_length, r_coord_array, theta_array, &
	differential_SF_mass_array, r_max_computations)

	use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
	implicit none

	integer full_length, full_length_index
	double precision, dimension(1:full_length) :: r_coord_array
	double precision, dimension(1:full_length) :: theta_array
	double precision, dimension(1:full_length) :: differential_SF_mass_array
	double precision :: current_r_coord, current_theta, current_differential_SF_mass, mirror_theta
	double precision :: r_max_computations, actual_r_max

	! Integrate the scalar on its own complete finite grid, independently of
	! the fluid plotting/integration radius. The infinity endpoint is excluded.

	do full_length_index = 1, full_length, 1

		current_theta = theta_array(full_length_index)
		current_r_coord = r_coord_array(full_length_index)

		if (.not.ieee_is_finite(current_r_coord)) then

		else
			current_differential_SF_mass = differential_SF_mass_array(full_length_index)
			write(52, *) current_r_coord, current_theta, current_differential_SF_mass

		end if

	end do

end subroutine write_differential_SF_mass_array_to_file

subroutine compute_SF_total_mass(full_length, r_coord_array, theta_array, r_H, F0_array, F1_array, F2_array, &
	differential_SF_mass_array, Total_energy_density_array)

	use, intrinsic :: ieee_arithmetic, only: ieee_is_finite

	implicit none

	integer :: full_length, full_length_index
	double precision, dimension(1:full_length) :: r_coord_array
	double precision, dimension(1:full_length) :: theta_array
	double precision, dimension(1:full_length) :: F0_array
	double precision, dimension(1:full_length) :: F1_array
	double precision, dimension(1:full_length) :: F2_array
	double precision, dimension(1:full_length) :: Total_energy_density_array
	double precision, dimension(1:full_length) :: differential_SF_mass_array
	double precision :: volume_element
	double precision :: r_H
	double precision :: current_r, current_theta
	double precision :: current_F0, current_F1, current_F2, current_W, current_volume_element
	double precision :: current_Total_energy_density
	double precision :: current_differential_SF_mass, threshold

	current_differential_SF_mass = 0.d0
	threshold = 1.0d-15

	do full_length_index = 1, full_length, 1

		current_differential_SF_mass = 0.d0
		current_r = r_coord_array(full_length_index)
		current_theta = theta_array(full_length_index)

		if (current_theta < 1.0d-10 .or. .not. ieee_is_finite(current_r)) then

			current_differential_SF_mass = 0.d0

		else
			current_F0 = F0_array(full_length_index)
			current_F1 = F1_array(full_length_index)
			current_F2 = F2_array(full_length_index)
			current_Total_energy_density = Total_energy_density_array(full_length_index)
			current_volume_element = volume_element(current_F0, current_F1, current_F2, &
				current_r, current_theta)

			current_differential_SF_mass = current_Total_energy_density * current_volume_element

		end if

	differential_SF_mass_array(full_length_index) = current_differential_SF_mass

	end do

end subroutine compute_SF_total_mass

subroutine write_total_energy_density_to_file(full_length, r_cart_array, z_cart_array, &
	Total_energy_density_array, r_max, theta_array)

	use global

	implicit none

	integer :: full_length, full_length_index
	double precision, dimension(1:full_length) :: r_cart_array
	double precision, dimension(1:full_length) :: z_cart_array
	double precision, dimension(1:full_length) :: theta_array
	double precision, dimension(1:full_length) :: Total_energy_density_array
	double precision :: current_r_cart, current_z_cart, current_Total_energy_density, r_max, current_theta

	do full_length_index = 1, full_length, 1
		
		current_r_cart = r_cart_array(full_length_index)
		current_z_cart = z_cart_array(full_length_index)
		current_Total_energy_density = Total_energy_density_array(full_length_index)
		current_theta = theta_array(full_length_index)

		if (current_Total_energy_density == current_Total_energy_density) then

			if (current_r_cart <= 1.0d-8) then

				current_r_cart = 0.d0

			end if

			if (current_z_cart <= 1.0d-8) then

				current_z_cart = 0.d0

			end if

			if (abs(current_Total_energy_density) <= 1.0d-12) then

				current_Total_energy_density = 0.d0

			end if


			if (current_theta >= ((pi/2.d0) - 0.001d0)) then

				write(50, *) current_r_cart, current_Total_energy_density

			else

			end if

			if (Sqrt(current_r_cart ** 2 + current_z_cart ** 2 ) <= r_max) then

				if (current_z_cart > 0.d0) then

					write(4, *) current_r_cart, -current_z_cart, current_Total_energy_density

				else

				end if

			else

			end if

		else 

		end if

	end do

end subroutine write_total_energy_density_to_file

subroutine write_peri_total_energy_density_to_file(full_length, peri_r_cart_array, peri_z_cart_array, &
	Total_energy_density_array, peri_r_max, theta_array)

	use global

	implicit none

	integer :: full_length, full_length_index
	double precision, dimension(1:full_length) :: peri_r_cart_array
	double precision, dimension(1:full_length) :: peri_z_cart_array
	double precision, dimension(1:full_length) :: theta_array
	double precision, dimension(1:full_length) :: Total_energy_density_array
	double precision :: current_peri_r_cart, current_peri_z_cart, current_Total_energy_density, peri_r_max
	double precision :: current_theta

	do full_length_index = 1, full_length, 1
		
		current_peri_r_cart = peri_r_cart_array(full_length_index)
		current_peri_z_cart = peri_z_cart_array(full_length_index)
		current_Total_energy_density = Total_energy_density_array(full_length_index)
		current_theta = theta_array(full_length_index)

		if (current_Total_energy_density == current_Total_energy_density) then

			if (current_peri_r_cart <= 1.0d-8) then

				current_peri_r_cart = 0.d0

			end if

			if (current_theta >= ((pi/2.d0) - 0.001d0)) then

				write(51, *) current_peri_r_cart, current_Total_energy_density

			else

			end if

			if (current_peri_z_cart <= 1.0d-8) then

				current_peri_z_cart = 0.d0

			end if

			if (abs(current_Total_energy_density) <= 1.0d-12) then

				current_Total_energy_density = 0.d0

			end if

			if (Sqrt(current_peri_r_cart ** 2 + current_peri_z_cart ** 2 ) <= peri_r_max) then

				write(5, *) current_peri_r_cart, -current_peri_z_cart, current_Total_energy_density


			else

			end if

		else 

		end if

	end do

end subroutine write_peri_total_energy_density_to_file

! subroutine write_total_ang_mom_density_to_file(full_length, r_cart_array, z_cart_array, &
!   Ttphi_mixed_array, r_max)

!   implicit none

!   integer :: full_length, full_length_index
!   double precision, dimension(1:full_length) :: r_cart_array
!   double precision, dimension(1:full_length) :: z_cart_array
!   double precision, dimension(1:full_length) :: Ttphi_mixed_array
!   double precision :: current_r_cart, current_z_cart, current_Total_ang_mom_density, r_max

!   do full_length_index = 1, full_length, 1
		
!       current_r_cart = r_cart_array(full_length_index)
!       current_z_cart = z_cart_array(full_length_index)
!       current_Total_ang_mom_density = Ttphi_mixed_array(full_length_index)

!       if (current_Total_ang_mom_density == current_Total_ang_mom_density) then

!           if (Sqrt(current_r_cart ** 2 + current_z_cart ** 2 ) <= r_max) then

!               write(6, *) current_r_cart, current_z_cart, current_Total_ang_mom_density

!           else

!           end if

!       else 

!       end if

!   end do

! end subroutine write_total_ang_mom_density_to_file

! subroutine write_peri_total_ang_mom_density_to_file(full_length, peri_r_cart_array, peri_z_cart_array, &
!   Ttphi_mixed_array, peri_r_max)

!   implicit none

!   integer :: full_length, full_length_index
!   double precision, dimension(1:full_length) :: peri_r_cart_array
!   double precision, dimension(1:full_length) :: peri_z_cart_array
!   double precision, dimension(1:full_length) :: Ttphi_mixed_array
!   double precision :: current_peri_r_cart, current_peri_z_cart, current_Total_ang_mom_density, peri_r_max

!   do full_length_index = 1, full_length, 1
		
!       current_peri_r_cart = peri_r_cart_array(full_length_index)
!       current_peri_z_cart = peri_z_cart_array(full_length_index)
!       current_Total_ang_mom_density = Ttphi_mixed_array(full_length_index)

!       if (current_Total_ang_mom_density == current_Total_ang_mom_density) then

!           if (Sqrt(current_peri_r_cart ** 2 + current_peri_z_cart ** 2 ) <= peri_r_max) then

!               write(7, *) current_peri_r_cart, current_peri_z_cart, current_Total_ang_mom_density

!           else

!           end if

!       else 

!       end if

!   end do

! end subroutine write_peri_total_ang_mom_density_to_file

subroutine compute_Total_energy_dens_array(full_length,energy,F0,W,r,phi,w_phi,m,mu,r_H, &
    x_length,x,theta,W_H)
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  integer :: full_length,x_length,first,j,k,i,lu
  double precision :: energy(full_length),F0(full_length),W(full_length),r(full_length),phi(full_length)
  double precision :: x(full_length),theta(full_length),w_phi,m,mu,r_H,W_H
  double precision :: n(4),z(4),delta(4),scale,u,ratio,ratio3,factor,Total_energy_density_function
  if (x_length<4) error stop 'Scalar horizon limit requires four radial nodes'
  open(newunit=lu,file='scalar_horizon_checks.dat',status='replace')
  do first=1,full_length,x_length
    if (abs(W(first)-W_H)>1d-10*max(1d0,abs(W_H))) &
      error stop 'Scalar synchronization disagrees with the supplied horizon frequency'
    do j=1,4
      u=x(first+j-1)/(1d0-x(first+j-1))
      n(j)=u*u/(r(first+j-1)*(r(first+j-1)+r_H))
    end do
    scale=n(4)
    if (scale<=0d0.or..not.ieee_is_finite(scale)) error stop 'Invalid scalar horizon stencil'
    z=n/scale
    delta=W(first:first+3)-W(first)
    ratio=0d0
    ratio3=0d0
    do k=2,4
      factor=1d0
      do i=2,4
        if (i/=k) factor=factor*(-z(i))/(z(k)-z(i))
      end do
      ratio=ratio-m*delta(k)*factor/(z(k)*scale)
    end do
    do k=2,3
      factor=1d0
      do i=2,3
        if (i/=k) factor=factor*(-z(i))/(z(k)-z(i))
      end do
      ratio3=ratio3-m*delta(k)*factor/(z(k)*scale)
    end do
    write(lu,*) theta(first),ratio,abs(ratio-ratio3),W(first)-W_H
    energy(first)=2d0*(2d0*w_phi*exp(-2d0*F0(first))*ratio-mu*mu)*phi(first)**2
    do j=first+1,first+x_length-1
      if (.not.ieee_is_finite(r(j))) then
        energy(j)=0d0
      else
        energy(j)=Total_energy_density_function(F0(j),w_phi,W(j),phi(j),r(j),r_H,m,mu)
      end if
    end do
  end do
  close(lu)
  if (.not.all(ieee_is_finite(energy))) error stop 'Non-finite scalar energy density'
end subroutine compute_Total_energy_dens_array

! subroutine compute_Ttphi_array(full_length, Ttphi_mixed_array, F0_array, W_array, &
!   r_coord_array, phi_array, w_phi, m, mu, r_H)

!   implicit none

!   integer :: full_length, full_length_index
!   double precision, dimension(1:full_length) :: Ttphi_mixed_array
!   double precision, dimension(1:full_length) :: F0_array
!   double precision, dimension(1:full_length) :: W_array
!   double precision, dimension(1:full_length) :: r_coord_array
!   double precision, dimension(1:full_length) :: phi_array
!   double precision :: w_phi, m, mu, r_H
!   double precision :: current_Ttphi_dens, current_F0, current_W, current_r, current_phi
!   double precision :: Ttphi_mixed_function

!   do full_length_index = 1, full_length, 1

!       current_F0 = F0_array(full_length_index)
!       current_W = W_array(full_length_index)
!       current_r = r_coord_array(full_length_index)
!       current_phi = phi_array(full_length_index)

!       if (current_r == r_H) then

!           Ttphi_mixed_array(full_length_index) = 0.

!       else

!           current_Ttphi_dens =  Ttphi_mixed_function(current_F0, w_phi, current_W, current_phi, current_r, r_H, m)
!           Ttphi_mixed_array(full_length_index) = current_Ttphi_dens

!       end if

!   end do

! end subroutine compute_Ttphi_array

subroutine write_peri_phi_to_file(full_length, peri_r_cart_array, peri_z_cart_array, &
	phi_array, perimeteral_coordinate_array, peri_r_max)

	implicit none

	integer :: full_length, full_length_index
	double precision, dimension(1:full_length) :: peri_r_cart_array
	double precision, dimension(1:full_length) :: peri_z_cart_array
	double precision, dimension(1:full_length) :: perimeteral_coordinate_array
	double precision, dimension(1:full_length) :: phi_array
	double precision :: current_r_cart, current_z_cart, current_phi, r_max, current_r_coord, peri_r_max

	do full_length_index = 1, full_length, 1
		
		current_r_cart = peri_r_cart_array(full_length_index)
		current_z_cart = peri_z_cart_array(full_length_index)
		current_phi = phi_array(full_length_index)
		current_r_coord = perimeteral_coordinate_array(full_length_index)

		if (current_phi == current_phi) then

			if (current_phi /= 0.d0) then

				if (current_r_coord <= peri_r_max) then

					write(8, *) current_r_cart, -current_z_cart, current_phi

				else

				end if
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

			if (current_phi /= 0.d0) then

				if (current_r_coord <= r_max) then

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

function Total_energy_density_function(F0, w_phi, W, phi, r, r_H, m, mu)

	implicit none

	double precision Total_energy_density_function
	double precision :: F0, w_phi, W, phi, r, r_H, m, mu

	Total_energy_density_function = 2*((2*w_phi* (Exp(-2*F0) * (w_phi- m*W))/(1.d0-r_H/r)) - mu**2)*(phi**2)

end function Total_energy_density_function

function volume_element(F0, F1, F2, r, theta)

	implicit none

	double precision :: F0, F1, F2, r, theta
	double precision :: volume_element

	volume_element = Sqrt(Exp(2*F0 + 4*F1 + 2*F2) * (r ** 4) * (Sin(theta) ** 2))

end function volume_element

! function Ttphi_mixed_function(F0, w_phi, W, phi, r, r_H, m)

!   implicit none

!   double precision :: Ttphi_mixed_function
!   double precision :: F0, w_phi, W, phi, r, r_H, m

!   Ttphi_mixed_function = ((2 * Exp(- 2 * F0) * m * (w_phi - m * W)) / (1. - (r_H / r))) * (phi ** 2)

! end function Ttphi_mixed_function

