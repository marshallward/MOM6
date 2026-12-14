! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the calculation of self-attraction and loading (SAL) in MOM_self_attr_load.
!!
!! The tests use the shared grid of the test fixture, which the driver sets to be a global spherical grid of
!! 96 x 48 cells.  The scalar approximation multiplies the sea surface height anomaly by a constant.  The
!! spherical harmonics method multiplies each harmonic of degree n by (3/(2n+1)) (rho_ocean/rho_earth) (1 + k_n - h_n)
!! for the sea surface height, or by (3/(2n+1)) (1 + k_n - h_n) / (rho_earth g) for the bottom pressure anomaly,
!! in which h_n and k_n are the load Love numbers.  The expected values use harmonics of degree 1 and 2, which the
!! transform returns to within the error of the midpoint rule in latitude (see MOM_spherical_harmonics_tests), and
!! the Love numbers from get_love_numbers.  The inputs and outputs are compared in MKS units, so that a run with
!! dimensional rescaling tests the consistency of the units.
module MOM_self_attr_load_tests

use MOM_grid, only : ocean_grid_type
use MOM_io, only : create_MOM_file, MOM_write_field, MOM_field, MOM_infra_file, vardesc, var_desc
use MOM_load_love_numbers, only : get_love_numbers
use MOM_self_attr_load, only : SAL_CS, SAL_init, SAL_end, calc_SAL, scalar_SAL_sensitivity
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, remove_files
use MOM_variables, only : thermo_var_ptrs
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

real, parameter :: PI = 4.0 * atan(1.0) !< 3.14159... [nondim]
real, parameter :: DEG = PI / 180.0 !< Converts degrees to radians [rad degree-1]
real, parameter :: rhoE_param = 5500.0 !< The density of the solid earth in the tests [kg m-3]
character(len=*), parameter :: pbot_file = "sal_pbot.nc" !< The reference bottom pressure file

contains

!> Collect the self-attraction and loading tests.
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("scalar approximation", test_scalar), &
    new_unittest("scalar approximation with iterated tides", test_scalar_prev), &
    new_unittest("no method gives no SAL", test_none), &
    new_unittest("scalar approximation with bottom pressure anomaly", test_scalar_bpa), &
    new_unittest("spherical harmonics with sea surface height", test_sht), &
    new_unittest("spherical harmonics with bottom pressure anomaly", test_sht_bpa) ]
end subroutine collect_tests

!> The test field of anomalies [m], a sum of harmonics of degree 1 and 2, which are the real harmonics
!! of the module with the given amplitudes (without normalization): P_1,0 ~ sin(lat), P_1,1 ~ cos(lat)cos(lon),
!! P_2,0 ~ (3 sin(lat)**2 - 1)/2.
subroutine harmonic_field(G, a10, a11, a20, eta)
  type(ocean_grid_type), intent(in)  :: G   !< The grid
  real,                  intent(in)  :: a10 !< The amplitude of the degree 1, order 0 harmonic [A]
  real,                  intent(in)  :: a11 !< The amplitude of the degree 1, order 1 harmonic [A]
  real,                  intent(in)  :: a20 !< The amplitude of the degree 2, order 0 harmonic [A]
  real,                  intent(out) :: eta(G%isd:G%ied,G%jsd:G%jed) !< The field [A]
  integer :: i, j
  real :: s, c, lon ! The sine and cosine of latitude and the longitude [nondim], [rad]

  eta(:,:) = 0.0
  do j=G%jsd,G%jed ; do i=G%isd,G%ied
    s = sin(G%geoLatT(i,j)*DEG) ; c = cos(G%geoLatT(i,j)*DEG) ; lon = G%geoLonT(i,j)*DEG
    eta(i,j) = a10*s + a11*c*cos(lon) + a20*(0.5*(3.0*s**2 - 1.0))
  enddo ; enddo
end subroutine harmonic_field

!> The scaling of a harmonic of degree n for the sea surface height [nondim], from the Love numbers
real function love_ssh(n, rhoW)
  integer, intent(in) :: n    !< The degree [nondim]
  real,    intent(in) :: rhoW !< The density of sea water [kg m-3]
  real :: h(0:2), l(0:2), k(0:2) ! The Love numbers [nondim]
  call get_love_numbers(2, h, l, k)
  love_ssh = (3.0 / real(2*n+1)) * (rhoW / rhoE_param) * (1.0 + k(n) - h(n))
end function love_ssh

!> The scaling of a harmonic of degree n for the bottom pressure anomaly [m Pa-1], from the Love numbers
real function love_bpa(n, g_Earth)
  integer, intent(in) :: n       !< The degree [nondim]
  real,    intent(in) :: g_Earth !< The gravitational acceleration [m s-2]
  real :: h(0:2), l(0:2), k(0:2) ! The Love numbers [nondim]
  call get_love_numbers(2, h, l, k)
  love_bpa = (3.0 / real(2*n+1)) * (1.0 + k(n) - h(n)) / (rhoE_param * g_Earth)
end function love_bpa

!> The scalar approximation multiplies the anomaly of the sea surface height by the scalar value.
subroutine test_scalar(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(SAL_CS) :: CS ! The SAL control structure
  type(thermo_var_ptrs) :: tv ! An empty thermodynamic state
  real, allocatable :: h(:,:,:), eta(:,:), eta_sal(:,:) ! Thicknesses [H], SSH [Z] and SAL [Z]
  real :: sens ! The sensitivity of SAL to the SSH [nondim]
  integer :: i, j

  call test_fixture_init(fx, "sal_scalar", [character(len=40) :: 'CALCULATE_SAL = True', &
      'SAL_SCALAR_APPROX = True', 'SAL_SCALAR_VALUE = 0.1'])
  allocate(h(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), eta(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
  allocate(eta_sal(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
  h(:,:,:) = 10.0 * fx%GV%m_to_H
  call SAL_init(h, tv, fx%G, fx%GV, fx%US, fx%PF, CS)
  call harmonic_field(fx%G, 1.0, 0.5, -0.3, eta)
  eta(:,:) = eta(:,:) * fx%US%m_to_Z
  call calc_SAL(eta, eta_sal, fx%G, CS)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real(error, eta_sal(i,j) * fx%US%Z_to_m, 0.1 * eta(i,j) * fx%US%Z_to_m, thr=1.0e-14, &
                    more="scalar SAL")
  enddo ; enddo
  call scalar_SAL_sensitivity(CS, sens)
  call check_real(error, sens, 0.1, thr=1.0e-14, more="scalar SAL sensitivity")
  call SAL_end(CS)
  call test_fixture_end(fx)
end subroutine test_scalar

!> With the tides from the previous iteration, the scalar and the iteration both contribute to the sensitivity, and
!! with the iteration alone the sensitivity is the scalar value.
subroutine test_scalar_prev(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(SAL_CS) :: CS ! The SAL control structure
  type(thermo_var_ptrs) :: tv ! An empty thermodynamic state
  real, allocatable :: h(:,:,:), eta(:,:), eta_sal(:,:) ! Thicknesses [H], SSH [Z] and SAL [Z]
  real :: sens ! The sensitivity of SAL to the SSH [nondim]
  integer :: i, j, n

  do n=1,2
    call test_fixture_init(fx, "sal_scalar_prev", [character(len=40) :: 'CALCULATE_SAL = True', &
        'USE_PREVIOUS_TIDES = True', 'SAL_SCALAR_APPROX = '//merge('True ', 'False', n == 1), 'SAL_SCALAR_VALUE = 0.1'])
    allocate(h(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), eta(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
    allocate(eta_sal(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
    h(:,:,:) = 10.0 * fx%GV%m_to_H
    call SAL_init(h, tv, fx%G, fx%GV, fx%US, fx%PF, CS)
    call harmonic_field(fx%G, 1.0, 0.5, -0.3, eta)
    eta(:,:) = eta(:,:) * fx%US%m_to_Z
    call calc_SAL(eta, eta_sal, fx%G, CS)
    call scalar_SAL_sensitivity(CS, sens)
    call check_real(error, sens, merge(0.2, 0.1, n == 1), thr=1.0e-14, &
                    more="sensitivity with previous tides, case "//merge("1", "2", n == 1))
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      call check_real(error, eta_sal(i,j) * fx%US%Z_to_m, merge(0.2, 0.1, n == 1) * eta(i,j) * fx%US%Z_to_m, &
                      thr=1.0e-14, more="SAL with previous tides")
    enddo ; enddo
    call SAL_end(CS)
    call test_fixture_end(fx)
    deallocate(h, eta, eta_sal)
  enddo
end subroutine test_scalar_prev

!> With no method of calculating SAL, the SAL is zero.
subroutine test_none(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(SAL_CS) :: CS ! The SAL control structure
  type(thermo_var_ptrs) :: tv ! An empty thermodynamic state
  real, allocatable :: h(:,:,:), eta(:,:), eta_sal(:,:) ! Thicknesses [H], SSH [Z] and SAL [Z]
  real :: sens ! The sensitivity of SAL to the SSH [nondim]

  call test_fixture_init(fx, "sal_none", [character(len=40) :: 'CALCULATE_SAL = True'])
  allocate(h(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), eta(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
  allocate(eta_sal(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
  h(:,:,:) = 10.0 * fx%GV%m_to_H
  call SAL_init(h, tv, fx%G, fx%GV, fx%US, fx%PF, CS)
  call harmonic_field(fx%G, 1.0, 0.5, -0.3, eta)
  eta_sal(:,:) = 1.0
  call calc_SAL(eta, eta_sal, fx%G, CS)
  call check_real(error, maxval(abs(eta_sal(fx%G%isc:fx%G%iec, fx%G%jsc:fx%G%jec))), 0.0, thr=0.0, more="no SAL")
  call scalar_SAL_sensitivity(CS, sens)
  call check_real(error, sens, 0.0, thr=0.0, more="no SAL sensitivity")
  call SAL_end(CS)
  call test_fixture_end(fx)
end subroutine test_none

!> Write a reference bottom pressure file of a field on the model grid
subroutine write_pbot(fx, p)
  type(test_fixture_type), intent(in) :: fx !< The test fixture
  real,                    intent(in) :: p(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed) !< The pressure [Pa]
  type(vardesc) :: vars(1) ! The description of the variable
  type(MOM_field) :: fields(1) ! The field in the file
  type(MOM_infra_file) :: io ! The I/O handle of the file
  real, allocatable :: b(:,:) ! A copy of the pressure [Pa]

  vars(1) = var_desc("pbot", units="Pa", longname="Reference bottom pressure", hor_grid='h', z_grid='1', t_grid='1')
  call remove_files([character(len=40) :: pbot_file])
  call create_MOM_file(io, pbot_file, vars, 1, fields, G=fx%G)
  b = p ; call MOM_write_field(io, fields(1), fx%G%Domain, b)
  call io%close()
end subroutine write_pbot

!> The scalar approximation with the bottom pressure anomaly converts the anomaly to height with the density of the
!! ocean and gravity, after subtracting the reference bottom pressure that is read from a file.
subroutine test_scalar_bpa(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(SAL_CS) :: CS ! The SAL control structure
  type(thermo_var_ptrs) :: tv ! An empty thermodynamic state
  real, allocatable :: h(:,:,:), p_ref(:,:), p_anom(:,:), eta(:,:), eta_sal(:,:) ! Thicknesses [H], reference
                           ! pressure [Pa], pressure anomaly [Pa], bottom pressure [R L2 T-2] and SAL [Z]
  real :: expect ! The expected SAL [m]
  real :: g_mks ! The gravitational acceleration [m s-2]
  integer :: i, j

  call remove_files([character(len=40) :: pbot_file])
  call test_fixture_init(fx, "sal_scalar_bpa", [character(len=40) :: 'CALCULATE_SAL = True', 'SAL_USE_BPA = True', &
      'SAL_SCALAR_APPROX = True', 'SAL_SCALAR_VALUE = 0.1', 'REF_PBOT_FILE = "'//pbot_file//'"', &
      'RHO_OCEAN_SAL = 1030.0'])
  allocate(h(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), p_ref(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
  allocate(p_anom(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), eta(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
  allocate(eta_sal(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
  h(:,:,:) = 10.0 * fx%GV%m_to_H
  g_mks = fx%GV%g_Earth * fx%US%L_to_m**2 * fx%US%m_to_Z * fx%US%s_to_T**2 ! [m s-2]
  call harmonic_field(fx%G, 1.0e4, 5.0e3, -3.0e3, p_anom)
  call harmonic_field(fx%G, 2.0e3, -1.0e3, 0.0, p_ref)
  p_ref(:,:) = 4.0e7 + p_ref(:,:)
  call write_pbot(fx, p_ref)
  call SAL_init(h, tv, fx%G, fx%GV, fx%US, fx%PF, CS)
  eta(:,:) = (p_ref(:,:) + p_anom(:,:)) * fx%US%Pa_to_RL2_T2
  call calc_SAL(eta, eta_sal, fx%G, CS)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    expect = (0.1 / (1030.0 * g_mks)) * p_anom(i,j)
    call check_real(error, eta_sal(i,j) * fx%US%Z_to_m, expect, thr=1.0e-9, rel=.true., more="scalar SAL from pressure")
  enddo ; enddo
  call SAL_end(CS)
  call test_fixture_end(fx)
  call remove_files([character(len=40) :: pbot_file])
end subroutine test_scalar_bpa

!> The spherical harmonic method scales each harmonic of the sea surface height by the factors from the Love numbers.
subroutine test_sht(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(SAL_CS) :: CS ! The SAL control structure
  type(thermo_var_ptrs) :: tv ! An empty thermodynamic state
  real, allocatable :: h(:,:,:), eta(:,:), eta_sal(:,:), expect(:,:) ! Thicknesses [H], SSH [Z], SAL [Z] and the
                           ! expected SAL [m]
  real :: rhoW ! The density of sea water [kg m-3]
  integer :: i, j

  call test_fixture_init(fx, "sal_sht", [character(len=40) :: 'CALCULATE_SAL = True', 'SAL_HARMONICS = True', &
      'SAL_HARMONICS_DEGREE = 4', 'RHO_SOLID_EARTH = 5500.0', 'RHO_OCEAN_SAL = 1030.0'])
  allocate(h(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), eta(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
  allocate(eta_sal(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), expect(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
  h(:,:,:) = 10.0 * fx%GV%m_to_H
  rhoW = 1030.0
  call SAL_init(h, tv, fx%G, fx%GV, fx%US, fx%PF, CS)

  call harmonic_field(fx%G, 1.0, 0.5, -0.3, eta)
  expect(:,:) = 0.0
  call harmonic_field(fx%G, love_ssh(1, rhoW)*1.0, love_ssh(1, rhoW)*0.5, love_ssh(2, rhoW)*(-0.3), expect)
  eta(:,:) = eta(:,:) * fx%US%m_to_Z
  call calc_SAL(eta, eta_sal, fx%G, CS, tmp_scale=fx%US%Z_to_m)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real(error, eta_sal(i,j) * fx%US%Z_to_m, expect(i,j), thr=2.0e-2*maxval(abs(expect)), &
                    more="spherical harmonics SAL of the sea surface height")
  enddo ; enddo
  ! The halos are filled.
  call check_real(error, eta_sal(fx%G%isc-1, fx%G%jsc) * fx%US%Z_to_m, expect(fx%G%isc-1, fx%G%jsc), &
                  thr=2.0e-2*maxval(abs(expect)), more="the halos of the SAL are filled")
  call SAL_end(CS)
  call test_fixture_end(fx)
end subroutine test_sht

!> The spherical harmonic method with the bottom pressure anomaly.
subroutine test_sht_bpa(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(SAL_CS) :: CS ! The SAL control structure
  type(thermo_var_ptrs) :: tv ! An empty thermodynamic state
  real, allocatable :: h(:,:,:), p_ref(:,:), p_anom(:,:), eta(:,:), eta_sal(:,:), expect(:,:) ! Thicknesses [H],
                           ! reference pressure [Pa], anomaly [Pa], bottom pressure, SAL [Z] and expected SAL [m]
  real :: g_mks ! The gravitational acceleration [m s-2]
  integer :: i, j

  call remove_files([character(len=40) :: pbot_file])
  call test_fixture_init(fx, "sal_sht_bpa", [character(len=40) :: 'CALCULATE_SAL = True', 'SAL_HARMONICS = True', &
      'SAL_USE_BPA = True', 'REF_PBOT_FILE = "'//pbot_file//'"', &
      'SAL_HARMONICS_DEGREE = 4', 'RHO_SOLID_EARTH = 5500.0'])
  allocate(h(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), p_ref(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
  allocate(p_anom(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), eta(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
  allocate(eta_sal(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), expect(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
  h(:,:,:) = 10.0 * fx%GV%m_to_H
  g_mks = fx%GV%g_Earth * fx%US%L_to_m**2 * fx%US%m_to_Z * fx%US%s_to_T**2 ! [m s-2]
  ! The reference bottom pressure, which is read from a file.  (The option SAL_REF_PBOT_CONFIG = "init" is not tested
  ! because find_col_mass in MOM_interface_heights.F90 evaluates associated(p_surf) when p_surf is absent, which
  ! stops the program when SAL_init calls it.)
  call harmonic_field(fx%G, 2.0e3, -1.0e3, 0.0, p_ref)
  p_ref(:,:) = 4.0e7 + p_ref(:,:)
  call write_pbot(fx, p_ref)
  call SAL_init(h, tv, fx%G, fx%GV, fx%US, fx%PF, CS)

  call harmonic_field(fx%G, 1.0e4, 5.0e3, -3.0e3, p_anom)
  call harmonic_field(fx%G, love_bpa(1, g_mks)*1.0e4, love_bpa(1, g_mks)*5.0e3, love_bpa(2, g_mks)*(-3.0e3), expect)
  eta(:,:) = (p_ref(:,:) + p_anom(:,:)) * fx%US%Pa_to_RL2_T2
  call calc_SAL(eta, eta_sal, fx%G, CS)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real(error, eta_sal(i,j) * fx%US%Z_to_m, expect(i,j), thr=2.0e-2*maxval(abs(expect)), &
                    more="spherical harmonics SAL of the bottom pressure anomaly")
  enddo ; enddo
  call SAL_end(CS)
  call test_fixture_end(fx)
  call remove_files([character(len=40) :: pbot_file])
end subroutine test_sht_bpa

end module MOM_self_attr_load_tests
