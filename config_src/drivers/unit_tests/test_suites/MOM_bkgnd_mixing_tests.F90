! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the background diapycnal diffusivity and viscosity profiles.
!!
!! The profiles are tested through calculate_bkgnd_mixing, using a row of columns that are placed at
!! chosen latitudes and longitudes, with all unit-conversion factors set to 1 so that internal units
!! are numerically MKS.  The expected values are the published formulas:
!!  - Henyey et al. (1986) latitudinal scaling, as simplified here, of the surface diffusivity
!!      Kd(lat) = Kd * |sin(lat)| acosh(N0_2Omega / |sin(lat)|) / (sin(30 deg) acosh(N0_2Omega / sin(30 deg)))
!!    which is 1 at 30 degrees, bounded below by Kd_min and returned to Kd_min poleward of Henyey_max_lat;
!!  - the CM2M-like tanh dependence Kd * (1 + scale * 0.5 * tanh((|lat| - 35) / 5)), bounded below by Kd_min;
!!  - Bryan and Lewis (1979) profile Kd(z) = c1 + (c2 / pi) atan(c3 (z - c4)), evaluated at interfaces;
!!  - the horizontally varying background of Danabasoglu et al. (2012).
module MOM_bkgnd_mixing_tests

use MOM_bkgnd_mixing, only : bkgnd_mixing_cs, calculate_bkgnd_mixing
use MOM_unit_scaling, only : unit_scale_type, unit_no_scaling_init
use MOM_variables, only : ocean_grid_type, thermo_var_ptrs
use MOM_verticalGrid, only : verticalGrid_type
use testdrive, only : check, error_type, new_unittest, unittest_type
use MOM_testdrive_utils, only : check_real, check_real_array, collect_error

implicit none ; private

public :: collect_tests

real, parameter :: pi = 4.0 * atan(1.0) !< The ratio of the circumference of a circle to its diameter [nondim]
real, parameter :: deg_to_rad = pi / 180.0 !< Conversion from degrees to radians [radian degree-1]
real, parameter :: Kd0 = 1.0e-4 !< The interior background diffusivity used in the tests [m2 s-1]
real, parameter :: Kd_min0 = 1.0e-6 !< The minimum diffusivity used in the tests [m2 s-1]
real, parameter :: rtol = 1.0e-12 !< Relative tolerance for formulas that are evaluated with different but
                                  !! mathematically equal expressions; the error is a few roundings of
                                  !! transcendental functions, i.e. a few times 1e-16, with some margin.

!> Everything needed to call calculate_bkgnd_mixing for a row of columns
type :: fixture
  type(ocean_grid_type) :: G !< The grid
  type(verticalGrid_type) :: GV !< The vertical grid
  type(unit_scale_type), pointer :: US => null() !< Unit scaling, with all factors 1
  type(thermo_var_ptrs) :: tv !< The thermodynamic variables, which are not used
  type(bkgnd_mixing_cs), pointer :: CS => null() !< The control structure
  real, allocatable :: h(:,:,:) !< Layer thicknesses [m]
  real, allocatable :: N2(:,:) !< Squared buoyancy frequency [s-2]
  real, allocatable :: Kd_lay(:,:) !< Diffusivity in layers [m2 s-1]
  real, allocatable :: Kd_int(:,:) !< Diffusivity at interfaces [m2 s-1]
  real, allocatable :: Kv(:,:) !< Viscosity at interfaces [m2 s-1]
  integer :: ni !< Number of columns
  integer :: nz !< Number of layers
end type fixture

contains

!> Collect the background mixing tests.
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("constant diffusivity", test_constant), &
    new_unittest("Henyey scaling is 1 at 30 degrees", test_henyey_30), &
    new_unittest("Henyey scaling matches published formula", test_henyey_formula), &
    new_unittest("Henyey scaling is hemispherically symmetric", test_henyey_symmetric), &
    new_unittest("Henyey scaling increases with latitude", test_henyey_monotonic), &
    new_unittest("Henyey scaling is floored at Kd_min", test_henyey_floor), &
    new_unittest("Henyey scaling returns to Kd_min poleward of max latitude", test_henyey_max_lat), &
    new_unittest("Henyey scaling depends on N0_2Omega", test_henyey_n0), &
    new_unittest("tanh latitude function matches formula", test_tanh_formula), &
    new_unittest("tanh latitude function is symmetric and floored", test_tanh_symmetric_floor), &
    new_unittest("mixed layer diffusivity profile", test_mixed_layer), &
    new_unittest("no mixed layer structure when Kd equals Kd_tot_ml", test_no_mixed_layer), &
    new_unittest("Bryan-Lewis profile matches published formula", test_bl_formula), &
    new_unittest("Bryan-Lewis profile is monotonic and bounded", test_bl_monotonic), &
    new_unittest("Bryan-Lewis layer values average interfaces", test_bl_layers), &
    new_unittest("horizontally varying background formula", test_horiz_formula), &
    new_unittest("horizontally varying background Banda Sea", test_horiz_banda), &
    new_unittest("horizontally varying background is uniform in depth", test_horiz_uniform) ]
end subroutine collect_tests

!> Set up a fixture for a row of ni columns of nz layers of the given thickness.
subroutine setup(fx, ni, h)
  type(fixture), intent(inout) :: fx !< The fixture being set up
  integer, intent(in) :: ni !< Number of columns
  real, intent(in) :: h(:) !< Layer thicknesses [m]
  ! Local variables
  integer :: nz, i

  nz = size(h)
  fx%ni = ni ; fx%nz = nz
  fx%G%isd = 1 ; fx%G%ied = ni ; fx%G%jsd = 1 ; fx%G%jed = 1
  fx%G%isc = 1 ; fx%G%iec = ni ; fx%G%jsc = 1 ; fx%G%jec = 1
  allocate(fx%G%geoLatT(ni,1), source=0.0)
  allocate(fx%G%geoLonT(ni,1), source=0.0)
  fx%GV%ke = nz
  fx%GV%Boussinesq = .true.
  fx%GV%H_to_Z = 1.0
  fx%GV%m2_s_to_HZ_T = 1.0
  fx%GV%H_subroundoff = 1.0e-20
  nullify(fx%US) ; call unit_no_scaling_init(fx%US)
  allocate(fx%h(ni,1,nz), fx%N2(ni,nz), source=0.0)
  do i=1,ni ; fx%h(i,1,:) = h(:) ; enddo
  allocate(fx%Kd_lay(ni,nz), fx%Kd_int(ni,nz+1), fx%Kv(ni,nz+1), source=0.0)

  ! These are the values that bkgnd_mixing_init gives when none of the optional schemes is selected.
  allocate(fx%CS)
  fx%CS%Kd = Kd0 ; fx%CS%Kd_min = Kd_min0 ; fx%CS%Kd_tot_ml = Kd0
  fx%CS%Hmix = 0.0 ; fx%CS%omega = 7.2921e-5 ; fx%CS%N0_2Omega = 20.0 ; fx%CS%Henyey_max_lat = 95.0
  fx%CS%prandtl_bkgnd = 1.0 ; fx%CS%Kd_tanh_lat_scale = 0.0
  fx%CS%Bryan_Lewis_c1 = 0.0 ; fx%CS%Bryan_Lewis_c2 = 0.0 ; fx%CS%Bryan_Lewis_c3 = 0.0 ; fx%CS%Bryan_Lewis_c4 = 0.0
  fx%CS%bckgrnd_vdc1 = 0.16e-4 ; fx%CS%bckgrnd_vdc_eq = 0.01e-4
  fx%CS%bckgrnd_vdc_psim = 0.13e-4 ; fx%CS%bckgrnd_vdc_Banda = 1.0e-4
  fx%CS%Kd_tanh_lat_fn = .false. ; fx%CS%Bryan_Lewis_diffusivity = .false.
  fx%CS%horiz_varying_background = .false. ; fx%CS%Henyey_IGW_background = .false.
  fx%CS%physical_OBL_scheme = .true. ; fx%CS%debug = .false.
end subroutine setup

!> Release the memory in a fixture.
subroutine teardown(fx)
  type(fixture), intent(inout) :: fx !< The fixture being cleaned up

  deallocate(fx%G%geoLatT, fx%G%geoLonT, fx%h, fx%N2, fx%Kd_lay, fx%Kd_int, fx%Kv, fx%CS, fx%US)
end subroutine teardown

!> Calculate the background mixing for a fixture.
subroutine run(fx)
  type(fixture), intent(inout) :: fx !< The fixture being used

  call calculate_bkgnd_mixing(fx%h, fx%tv, fx%N2, fx%Kd_lay, fx%Kd_int, fx%Kv, 1, fx%G, fx%GV, fx%US, fx%CS)
end subroutine run

!> The Henyey et al. scaling factor for a latitude, as in the published formula [nondim].
real function henyey_factor(lat, N0_2Omega)
  real, intent(in) :: lat !< Latitude [degrees_N]
  real, intent(in) :: N0_2Omega !< Ratio of the buoyancy frequency to twice the rotation rate [nondim]
  real :: s ! The absolute value of the sine of latitude [nondim]
  real :: s30 ! The sine of 30 degrees [nondim]

  s = abs(sin(lat * deg_to_rad)) ; s30 = sin(30.0 * deg_to_rad)
  henyey_factor = (s * acosh(N0_2Omega / s)) / (s30 * acosh(N0_2Omega / s30))
end function henyey_factor

!> Without any of the optional schemes the diffusivity is constant and the viscosity is Prandtl times that.
subroutine test_constant(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(fixture) :: fx ! The test columns
  integer :: k

  call setup(fx, 2, (/ 10.0, 20.0, 30.0 /))
  fx%CS%prandtl_bkgnd = 2.5
  fx%G%geoLatT(:,1) = (/ 10.0, -70.0 /)
  call run(fx)
  call check_real_array(err, fx%Kd_lay(1,:), (/ Kd0, Kd0, Kd0 /), more="layer diffusivity, column 1", thr=0.0)
  call collect_error(error, err)
  call check_real_array(err, fx%Kd_lay(2,:), (/ Kd0, Kd0, Kd0 /), more="layer diffusivity, column 2", thr=0.0)
  call collect_error(error, err)
  call check_real_array(err, fx%Kd_int(1,:), (/ 0.0, Kd0, Kd0, 0.0 /), more="interface diffusivity", thr=0.0)
  call collect_error(error, err)
  call check_real_array(err, fx%Kv(1,:), (/ 0.0, 2.5*Kd0, 2.5*Kd0, 0.0 /), more="viscosity is Prandtl * Kd", thr=0.0)
  call collect_error(error, err)
  do k=1,4
    call check_real(err, fx%Kv(2,k), 2.5 * fx%Kd_int(2,k), more="Kv = Pr Kd", thr=0.0) ; call collect_error(error, err)
  enddo
  call teardown(fx)
end subroutine test_constant

!> At 30 degrees latitude the Henyey scaling is exactly 1, as sin(30 deg) acosh(N/sin(30 deg)) is the
!! normalisation.
subroutine test_henyey_30(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(fixture) :: fx ! The test columns

  call setup(fx, 2, (/ 10.0, 20.0 /))
  fx%CS%Henyey_IGW_background = .true.
  fx%G%geoLatT(:,1) = (/ 30.0, -30.0 /)
  call run(fx)
  call check_real(err, fx%Kd_lay(1,1), Kd0, more="30N", thr=rtol*Kd0) ; call collect_error(error, err)
  call check_real(err, fx%Kd_lay(2,2), Kd0, more="30S", thr=rtol*Kd0) ; call collect_error(error, err)
  call check_real(err, fx%Kd_int(1,2), Kd0, more="30N interface", thr=rtol*Kd0) ; call collect_error(error, err)
  call teardown(fx)
end subroutine test_henyey_30

!> Compare against the published |sin| acosh(N0/|sin|) latitude dependence at several latitudes.
subroutine test_henyey_formula(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(fixture) :: fx ! The test columns
  real :: lats(6) ! Latitudes to test [degrees_N]
  character(len=40) :: label ! A label for failure messages
  integer :: i

  lats = (/ 5.0, 12.0, 20.0, 45.0, 60.0, 90.0 /)
  call setup(fx, 6, (/ 10.0, 20.0 /))
  fx%CS%Henyey_IGW_background = .true.
  fx%G%geoLatT(:,1) = lats
  call run(fx)
  do i=1,6
    write(label, '("latitude ",f5.1)') lats(i)
    call check_real(err, fx%Kd_lay(i,1), Kd0 * henyey_factor(lats(i), 20.0), more=trim(label), &
                    thr=rtol*Kd0*henyey_factor(lats(i), 20.0))
    call collect_error(error, err)
  enddo
  ! The value at 90 degrees is Kd * acosh(N0) / (0.5 acosh(2 N0)) = 1.68 Kd for N0 = 20.
  call check_real(err, fx%Kd_lay(6,1) / Kd0, acosh(20.0) / (0.5 * acosh(40.0)), more="pole", thr=rtol)
  call collect_error(error, err)
  call teardown(fx)
end subroutine test_henyey_formula

!> The scaling depends only on the absolute value of the latitude.
subroutine test_henyey_symmetric(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(fixture) :: fx ! The test columns

  call setup(fx, 4, (/ 10.0, 20.0 /))
  fx%CS%Henyey_IGW_background = .true.
  fx%G%geoLatT(:,1) = (/ 17.0, -17.0, 64.0, -64.0 /)
  call run(fx)
  call check_real(err, fx%Kd_lay(1,1), fx%Kd_lay(2,1), more="17N vs 17S", thr=0.0) ; call collect_error(error, err)
  call check_real(err, fx%Kd_lay(3,1), fx%Kd_lay(4,1), more="64N vs 64S", thr=0.0) ; call collect_error(error, err)
  call teardown(fx)
end subroutine test_henyey_symmetric

!> With N0/(2 Omega) = 20 the scaling increases with latitude, from the equator to the pole.
subroutine test_henyey_monotonic(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(fixture) :: fx ! The test columns
  character(len=40) :: label ! A label for failure messages
  integer :: i

  call setup(fx, 8, (/ 10.0, 20.0 /))
  fx%CS%Henyey_IGW_background = .true.
  fx%CS%Kd_min = 0.0
  fx%G%geoLatT(:,1) = (/ 1.0, 3.0, 8.0, 15.0, 30.0, 50.0, 75.0, 90.0 /)
  call run(fx)
  do i=1,7
    write(label, '("column ",i0," below column ",i0)') i, i+1
    call check(err, fx%Kd_lay(i,1) < fx%Kd_lay(i+1,1), .true., more=trim(label)) ; call collect_error(error, err)
  enddo
  call teardown(fx)
end subroutine test_henyey_monotonic

!> At the equator the scaling is zero, so the diffusivity is the floor Kd_min, as it is within a
!! small distance of the equator where the scaling is less than Kd_min / Kd.
subroutine test_henyey_floor(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(fixture) :: fx ! The test columns

  call setup(fx, 3, (/ 10.0, 20.0 /))
  fx%CS%Henyey_IGW_background = .true.
  fx%G%geoLatT(:,1) = (/ 0.0, 0.001, 0.2 /)
  call run(fx)
  call check_real(err, fx%Kd_lay(1,1), Kd_min0, more="equator", thr=0.0) ; call collect_error(error, err)
  ! The scaling at 0.001 degrees is about 1e-4, which is below Kd_min / Kd = 1e-2.
  call check(err, henyey_factor(0.001, 20.0) < Kd_min0 / Kd0, .true., more="test latitude is below the floor")
  call collect_error(error, err)
  call check_real(err, fx%Kd_lay(2,1), Kd_min0, more="0.001 degrees", thr=0.0) ; call collect_error(error, err)
  ! Further from the equator the scaling is above the floor, and the floor is not applied.
  call check_real(err, fx%Kd_lay(3,1), Kd0 * henyey_factor(0.2, 20.0), more="0.2 degrees", &
                  thr=rtol*Kd0*henyey_factor(0.2, 20.0))
  call collect_error(error, err)
  call check(err, fx%Kd_lay(3,1) > Kd_min0, .true., more="0.2 degrees is above the floor")
  call collect_error(error, err)
  call teardown(fx)
end subroutine test_henyey_floor

!> Poleward of Henyey_max_lat the diffusivity returns to the minimum.
subroutine test_henyey_max_lat(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(fixture) :: fx ! The test columns

  call setup(fx, 4, (/ 10.0, 20.0 /))
  fx%CS%Henyey_IGW_background = .true.
  fx%CS%Henyey_max_lat = 60.0
  fx%G%geoLatT(:,1) = (/ 59.0, 60.0, 61.0, -80.0 /)
  call run(fx)
  call check_real(err, fx%Kd_lay(1,1), Kd0 * henyey_factor(59.0, 20.0), more="inside", &
                  thr=rtol*Kd0*henyey_factor(59.0, 20.0))
  call collect_error(error, err)
  call check_real(err, fx%Kd_lay(2,1), Kd0 * henyey_factor(60.0, 20.0), more="at the maximum latitude", &
                  thr=rtol*Kd0*henyey_factor(60.0, 20.0))
  call collect_error(error, err)
  call check_real(err, fx%Kd_lay(3,1), Kd_min0, more="outside", thr=0.0) ; call collect_error(error, err)
  call check_real(err, fx%Kd_lay(4,1), Kd_min0, more="outside, southern hemisphere", thr=0.0)
  call collect_error(error, err)
  call teardown(fx)
end subroutine test_henyey_max_lat

!> The normalisation is at 30 degrees for any N0/(2 Omega), so the scaling there stays 1, while the
!! polar value changes.
subroutine test_henyey_n0(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(fixture) :: fx ! The test columns

  call setup(fx, 2, (/ 10.0, 20.0 /))
  fx%CS%Henyey_IGW_background = .true.
  fx%CS%N0_2Omega = 5.0
  fx%G%geoLatT(:,1) = (/ 30.0, 90.0 /)
  call run(fx)
  call check_real(err, fx%Kd_lay(1,1), Kd0, more="30N, N0_2Omega=5", thr=rtol*Kd0) ; call collect_error(error, err)
  call check_real(err, fx%Kd_lay(2,1), Kd0 * acosh(5.0) / (0.5 * acosh(10.0)), more="90N, N0_2Omega=5", &
                  thr=rtol*Kd0*henyey_factor(90.0, 5.0))
  call collect_error(error, err)
  call teardown(fx)
end subroutine test_henyey_n0

!> Compare with Kd (1 + scale 0.5 tanh((|lat| - 35) / 5)).
subroutine test_tanh_formula(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(fixture) :: fx ! The test columns
  real :: lats(5) ! Latitudes to test [degrees_N]
  character(len=40) :: label ! A label for failure messages
  integer :: i

  lats = (/ 0.0, 20.0, 35.0, 45.0, 80.0 /)
  call setup(fx, 5, (/ 10.0, 20.0 /))
  fx%CS%Kd_tanh_lat_fn = .true. ; fx%CS%Kd_tanh_lat_scale = 0.4
  fx%G%geoLatT(:,1) = lats
  call run(fx)
  do i=1,5
    write(label, '("latitude ",f5.1)') lats(i)
    call check_real(err, fx%Kd_lay(i,1), Kd0 * (1.0 + 0.4 * 0.5 * tanh((lats(i) - 35.0) / 5.0)), &
                    more=trim(label), thr=rtol*Kd0)
    call collect_error(error, err)
  enddo
  ! The transition latitude is 35 degrees, where the diffusivity is exactly Kd.
  call check_real(err, fx%Kd_lay(3,1), Kd0, more="35 degrees", thr=rtol*Kd0) ; call collect_error(error, err)
  call teardown(fx)
end subroutine test_tanh_formula

!> The tanh function depends on |lat| and is floored by Kd_min, which matters for large negative scale.
subroutine test_tanh_symmetric_floor(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(fixture) :: fx ! The test columns

  call setup(fx, 3, (/ 10.0, 20.0 /))
  fx%CS%Kd_tanh_lat_fn = .true. ; fx%CS%Kd_tanh_lat_scale = 0.4
  fx%G%geoLatT(:,1) = (/ 50.0, -50.0, 0.0 /)
  call run(fx)
  call check_real(err, fx%Kd_lay(1,1), fx%Kd_lay(2,1), more="50N vs 50S", thr=0.0) ; call collect_error(error, err)
  ! With scale = -2 the diffusivity at high latitude is Kd (1 - tanh(11)) = 5e-10 Kd, which is below the floor.
  fx%CS%Kd_tanh_lat_scale = -2.0
  fx%G%geoLatT(:,1) = (/ 90.0, -90.0, 35.0 /)
  call run(fx)
  call check_real(err, fx%Kd_lay(1,1), Kd_min0, more="floored at 90N", thr=0.0) ; call collect_error(error, err)
  call check_real(err, fx%Kd_lay(2,1), Kd_min0, more="floored at 90S", thr=0.0) ; call collect_error(error, err)
  call check_real(err, fx%Kd_lay(3,1), Kd0, more="not floored at 35N", thr=rtol*Kd0) ; call collect_error(error, err)
  call teardown(fx)
end subroutine test_tanh_symmetric_floor

!> Without a physical boundary layer scheme the diffusivity is Kd_tot_ml in layers whose centers are
!! within Hmix of the surface, Kd_sfc below 2 Hmix and linear in depth in between.
subroutine test_mixed_layer(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(fixture) :: fx ! The test columns
  real :: Kml, expected(6) ! The mixed layer diffusivity and the expected layer values [m2 s-1]
  integer :: k

  call setup(fx, 1, (/ 10.0, 10.0, 10.0, 10.0, 10.0, 10.0 /))
  Kml = 5.0e-3
  fx%CS%physical_OBL_scheme = .false. ; fx%CS%Kd_tot_ml = Kml ; fx%CS%Hmix = 25.0
  call run(fx)
  ! Layer centers are at 5, 15, 25, 35, 45 and 55 m.
  expected(1:3) = Kml
  expected(4) = Kml + (Kd0 - Kml) * (35.0 - 25.0) / 25.0
  expected(5) = Kml + (Kd0 - Kml) * (45.0 - 25.0) / 25.0
  expected(6) = Kd0
  call check_real_array(err, fx%Kd_lay(1,:), expected, more="layer diffusivities", thr=1.0e-15)
  ! The tolerance is a few roundings of values of order 5e-3 (1e-18), with margin.
  call collect_error(error, err)
  call check(err, all(fx%Kd_lay(1,1:3) >= fx%Kd_lay(1,2:4)), .true., more="decreases with depth towards Kd")
  call collect_error(error, err)
  do k=2,6
    call check_real(err, fx%Kd_int(1,k), 0.5 * (expected(k-1) + expected(k)), more="interface is the mean of layers", &
                    thr=1.0e-15)
    call collect_error(error, err)
  enddo
  call check_real(err, fx%Kd_int(1,1), 0.0, more="top interface", thr=0.0) ; call collect_error(error, err)
  call check_real(err, fx%Kd_int(1,7), 0.0, more="bottom interface", thr=0.0) ; call collect_error(error, err)
  call teardown(fx)
end subroutine test_mixed_layer

!> The mixed layer structure is skipped if Kd_tot_ml equals Kd.
subroutine test_no_mixed_layer(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(fixture) :: fx ! The test columns

  call setup(fx, 1, (/ 10.0, 10.0, 10.0 /))
  fx%CS%physical_OBL_scheme = .false. ; fx%CS%Hmix = 25.0
  call run(fx)
  call check_real_array(err, fx%Kd_lay(1,:), (/ Kd0, Kd0, Kd0 /), more="Kd_tot_ml = Kd", thr=0.0)
  call collect_error(error, err)
  call teardown(fx)
end subroutine test_no_mixed_layer

!> Evaluate the Bryan and Lewis (1979) profile at depth z [m2 s-1].
real function bl_profile(c1, c2, c3, c4, z)
  real, intent(in) :: c1 !< Diffusivity at z = c4 [m2 s-1]
  real, intent(in) :: c2 !< Amplitude of the variation [m2 s-1]
  real, intent(in) :: c3 !< Inverse length scale of the transition [m-1]
  real, intent(in) :: c4 !< The depth of the center of the transition [m]
  real, intent(in) :: z  !< Depth [m]

  bl_profile = c1 + (c2 / pi) * atan(c3 * (z - c4))
end function bl_profile

!> Set up the Bryan-Lewis parameters of CVMix's documented example.
subroutine set_bl(fx)
  type(fixture), intent(inout) :: fx !< The fixture being used

  fx%CS%Bryan_Lewis_diffusivity = .true.
  fx%CS%Bryan_Lewis_c1 = 8.0e-5 ; fx%CS%Bryan_Lewis_c2 = 1.05e-4
  fx%CS%Bryan_Lewis_c3 = 4.5e-3 ; fx%CS%Bryan_Lewis_c4 = 2500.0
  fx%CS%Kd = 0.0 ; fx%CS%prandtl_bkgnd = 3.0
end subroutine set_bl

!> The interface diffusivities are c1 + (c2/pi) atan(c3 (z - c4)) at the interface depths.
subroutine test_bl_formula(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(fixture) :: fx ! The test columns
  real :: z(5) ! The interface depths [m]
  integer :: k

  call setup(fx, 1, (/ 100.0, 900.0, 1500.0, 2500.0 /))
  call set_bl(fx)
  z = (/ 0.0, 100.0, 1000.0, 2500.0, 5000.0 /)
  call run(fx)
  do k=1,5
    call check_real(err, fx%Kd_int(1,k), bl_profile(8.0e-5, 1.05e-4, 4.5e-3, 2500.0, z(k)), &
                    more="interface depth "//depth_label(z(k)), thr=1.0e-18)
    ! The tolerance is a few roundings of values of order 1e-4 (1e-20), with margin.
    call collect_error(error, err)
    call check_real(err, fx%Kv(1,k), 3.0 * bl_profile(8.0e-5, 1.05e-4, 4.5e-3, 2500.0, z(k)), &
                    more="viscosity at interface depth "//depth_label(z(k)), thr=1.0e-18)
    call collect_error(error, err)
  enddo
  ! At the depth c4 the arctangent vanishes, so the diffusivity is exactly c1.
  call check_real(err, fx%Kd_int(1,4), 8.0e-5, more="at z = c4", thr=1.0e-18) ; call collect_error(error, err)
  call teardown(fx)
end subroutine test_bl_formula

!> A short label for a depth, used in failure messages.
function depth_label(z) result(label)
  real, intent(in) :: z !< Depth [m]
  character(len=16) :: label !< The label

  write(label, '(f8.1," m")') z
end function depth_label

!> With c2 > 0 and c3 > 0 the diffusivity increases with depth, and it stays within c1 +/- c2/2.
subroutine test_bl_monotonic(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(fixture) :: fx ! The test columns
  integer :: k

  call setup(fx, 1, (/ 50.0, 200.0, 750.0, 1500.0, 2500.0, 3000.0 /))
  call set_bl(fx)
  call run(fx)
  do k=1,6
    call check(err, fx%Kd_int(1,k+1) > fx%Kd_int(1,k), .true., more="increases across layer "//achar(48+k))
    call collect_error(error, err)
  enddo
  do k=1,7
    call check(err, fx%Kd_int(1,k) > 8.0e-5 - 0.5 * 1.05e-4, .true., more="above c1 - c2/2 at interface "//achar(48+k))
    call collect_error(error, err)
    call check(err, fx%Kd_int(1,k) < 8.0e-5 + 0.5 * 1.05e-4, .true., more="below c1 + c2/2 at interface "//achar(48+k))
    call collect_error(error, err)
  enddo
  ! Reversing the sign of c2 reverses the direction of the profile.
  fx%CS%Bryan_Lewis_c2 = -1.05e-4
  call run(fx)
  call check(err, all(fx%Kd_int(1,2:7) < fx%Kd_int(1,1:6)), .true., more="negative c2 decreases with depth")
  call collect_error(error, err)
  call teardown(fx)
end subroutine test_bl_monotonic

!> The layer diffusivity is the constant background plus the mean of the diffusivity at the
!! interfaces above and below.
subroutine test_bl_layers(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(fixture) :: fx ! The test columns
  integer :: k

  call setup(fx, 1, (/ 100.0, 900.0, 1500.0, 2500.0 /))
  call set_bl(fx)
  fx%CS%Kd = 2.0e-6
  call run(fx)
  do k=1,4
    call check_real(err, fx%Kd_lay(1,k), 2.0e-6 + 0.5 * (fx%Kd_int(1,k) + fx%Kd_int(1,k+1)), &
                    more="layer "//achar(48+k), thr=1.0e-18)
    call collect_error(error, err)
  enddo
  call teardown(fx)
end subroutine test_bl_layers

!> The horizontally varying background of Danabasoglu et al. is the sum of the equatorial value, the
!! two Gaussian bumps at 28.9 degrees (scaled by psim) and the Ledwell value, which goes as
!! (lat/10)**2 within 10 degrees of the equator.
subroutine test_horiz_formula(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(fixture) :: fx ! The test columns
  real :: lats(5) ! Latitudes to test [degrees_N]
  real :: expected ! The expected diffusivity [m2 s-1]
  real :: vdc1, eq, psim ! The parameters [m2 s-1]
  character(len=40) :: label ! A label for failure messages
  integer :: i

  call setup(fx, 5, (/ 10.0, 20.0 /))
  fx%CS%horiz_varying_background = .true. ; fx%CS%Kd = 0.0 ; fx%CS%prandtl_bkgnd = 2.0
  vdc1 = fx%CS%bckgrnd_vdc1 ; eq = fx%CS%bckgrnd_vdc_eq ; psim = fx%CS%bckgrnd_vdc_psim
  lats = (/ 0.0, 5.0, 28.9, -28.9, 60.0 /)
  fx%G%geoLatT(:,1) = lats ; fx%G%geoLonT(:,1) = 200.0 ! Well away from the Banda Sea
  call run(fx)
  do i=1,5
    expected = (eq + psim * exp(-(0.4 * (lats(i) - 28.9))**2)) + psim * exp(-(0.4 * (lats(i) + 28.9))**2)
    if (abs(lats(i)) < 10.0) then ; expected = expected + vdc1 * (lats(i) / 10.0)**2
    else ; expected = expected + vdc1 ; endif
    write(label, '("latitude ",f5.1)') lats(i)
    call check_real(err, fx%Kd_int(i,1), expected, more=trim(label), thr=1.0e-18) ; call collect_error(error, err)
  enddo
  ! At the equator only the equatorial value remains, up to the tails of the Gaussians (exp(-133)).
  call check_real(err, fx%Kd_int(1,1), eq, more="equator is the Gregg value", thr=1.0e-18)
  call collect_error(error, err)
  ! At 28.9 degrees the northern bump is at its maximum.
  call check_real(err, fx%Kd_int(3,1), (eq + psim) + vdc1, more="PSI maximum", thr=1.0e-18)
  call collect_error(error, err)
  ! The result is symmetric about the equator away from the Banda Sea.
  call check_real(err, fx%Kd_int(3,1), fx%Kd_int(4,1), more="28.9N vs 28.9S", thr=1.0e-18)
  call collect_error(error, err)
  call teardown(fx)
end subroutine test_horiz_formula

!> The Banda Sea boxes are set to the Banda value, with the documented open and closed bounds.
subroutine test_horiz_banda(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(fixture) :: fx ! The test columns
  real :: banda ! The Banda Sea diffusivity [m2 s-1]

  call setup(fx, 8, (/ 10.0, 20.0 /))
  fx%CS%horiz_varying_background = .true. ; fx%CS%Kd = 0.0
  banda = fx%CS%bckgrnd_vdc_Banda
  ! Columns: north Banda, middle Banda, south Banda, outside in longitude, outside in latitude,
  ! longitude wrapped, latitude on the open edge of the north box, longitude on the open edge of the middle box.
  fx%G%geoLatT(:,1) = (/ -2.0, -5.0, -7.5, -2.0, 0.0, -2.0, -1.0, -4.0 /)
  fx%G%geoLonT(:,1) = (/ 120.0, 120.0, 120.0, 50.0, 120.0, -240.0, 120.0, 140.0 /)
  call run(fx)
  call check(err, fx%Kd_int(1,1) == banda, .true., more="north Banda Sea") ; call collect_error(error, err)
  call check(err, fx%Kd_int(2,1) == banda, .true., more="middle Banda Sea") ; call collect_error(error, err)
  call check(err, fx%Kd_int(3,1) == banda, .true., more="south Banda Sea") ; call collect_error(error, err)
  call check(err, fx%Kd_int(4,1) /= banda, .true., more="outside in longitude") ; call collect_error(error, err)
  call check(err, fx%Kd_int(5,1) /= banda, .true., more="outside in latitude") ; call collect_error(error, err)
  call check(err, fx%Kd_int(6,1) == banda, .true., more="longitude -240 is 120E") ; call collect_error(error, err)
  call check(err, fx%Kd_int(7,1) /= banda, .true., more="latitude -1 is excluded from the north Banda Sea")
  call collect_error(error, err)
  ! At latitude -4 and longitude 140, the middle Banda Sea box (lon < 140) excludes the point.
  call check(err, fx%Kd_int(8,1) /= banda, .true., more="longitude 140 is excluded from the middle Banda Sea")
  call collect_error(error, err)
  call teardown(fx)
end subroutine test_horiz_banda

!> The horizontally varying background does not vary with depth, and the viscosity is the Prandtl
!! number times the diffusivity.
subroutine test_horiz_uniform(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(fixture) :: fx ! The test columns
  integer :: k

  call setup(fx, 2, (/ 10.0, 20.0, 30.0 /))
  fx%CS%horiz_varying_background = .true. ; fx%CS%Kd = 0.0 ; fx%CS%prandtl_bkgnd = 2.0
  fx%G%geoLatT(:,1) = (/ 15.0, -40.0 /) ; fx%G%geoLonT(:,1) = 10.0
  call run(fx)
  do k=2,4
    call check_real(err, fx%Kd_int(1,k), fx%Kd_int(1,1), more="uniform in depth, column 1", thr=0.0)
    call collect_error(error, err)
    call check_real(err, fx%Kd_int(2,k), fx%Kd_int(2,1), more="uniform in depth, column 2", thr=0.0)
    call collect_error(error, err)
  enddo
  do k=1,4
    call check_real(err, fx%Kv(1,k), 2.0 * fx%Kd_int(1,k), more="Kv = Pr Kd", thr=0.0) ; call collect_error(error, err)
  enddo
  do k=1,3
    call check_real(err, fx%Kd_lay(2,k), fx%Kd_int(2,1), more="layer = interface value", thr=0.0)
    call collect_error(error, err)
  enddo
  call teardown(fx)
end subroutine test_horiz_uniform

end module MOM_bkgnd_mixing_tests
