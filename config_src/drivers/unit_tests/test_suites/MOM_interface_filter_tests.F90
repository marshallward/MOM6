! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the interface height filter, which smooths the interface heights with along-layer transports.
!!
!! The tests run on the shared grid of the test fixture, which a driver sets to a 6 x 8 x 5 Cartesian beta-plane with
!! cells that are 100 km in x and 125 km in y and 3 halo points, so that the isotropic and anisotropic forms of the
!! filter differ.  The grid is periodic in x, with walls to the south and north.  The layers are 200 m thick before
!! the interface heights K=2 to 5 are perturbed by a pattern that is an eigenfunction of the discrete Laplacian that
!! the filter applies, cos(2 pi n i / ni) cos(m pi (j + 1/2) / nj), which is periodic in x and is its own mirror image
!! about the walls, so that no mass is moved through the walls.  The halo points hold the same pattern.
!!
!! One pass of the filter changes the interface heights by de = -c e, where for a mode with the discrete eigenvalues
!! lx = 4 sin(pi n / ni)**2 and ly = 4 sin(m pi / (2 nj))**2 of the second differences in x and y, the coefficient
!! is c = 0.125 s (lx + ly) for the anisotropic filter and, for the isotropic filter,
!! c = 0.25 s (lx / dx**2 + ly / dy**2) / (1 / dx**2 + 1 / dy**2).  Here s = min((dt / tau)**(1 / p), CFL) is the
!! strength of each of the p = INTERFACE_FILTER_ORDER / 2 passes, and the passes multiply the change in the interface
!! heights by c each time, so that the mode is multiplied by 1 - c**p.  The mode of the highest wave number in both
!! directions is multiplied by 1 - dt / tau, which is the meaning of the timescale.  The transports of the first
!! pass are the streamfunction Psi(K) = Lsm2 dy (e(i) - e(i+1)) / dx at interfaces K=2 to nz, with the transports
!! of the layers uhD(k) = Psi(k) - Psi(k+1) and zero at the top and bottom.  All of the expected values are in MKS
!! units and are compared with results that are converted to MKS units, so that a run with dimensional rescaling
!! tests dimensional consistency.
module MOM_interface_filter_tests

use MOM_diag_mediator, only : enable_averaging, disable_averaging
use MOM_interface_filter, only : interface_filter, interface_filter_init, interface_filter_end, interface_filter_CS
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real
use MOM_variables, only : thermo_var_ptrs, cont_diag_ptrs
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, collect_diag_tests, collect_nonbous_tests

real, parameter :: pi = 4.0 * atan(1.0)  !< The ratio of the circumference of a circle to its diameter [nondim]
real, parameter :: dz_m = 200.0          !< The unperturbed thickness of each layer [m]
real, parameter :: depth_m = 1000.0      !< The depth of the flat bottom of the fixture grid [m]
real, parameter :: dt_s = 1000.0         !< The time step of the tests [s]
real, parameter :: uh_start = 1.0e10     !< The accumulated transport at the start of the tests [m3 or kg]

!> The model state, the control structures and the perturbation of a test
type :: if_state
  type(interface_filter_CS) :: CS         !< The interface filter control structure
  type(thermo_var_ptrs) :: tv             !< The thermodynamic state, which only has the specific volume
  type(cont_diag_ptrs) :: CDp             !< The continuity equation diagnostics
  real, allocatable :: h(:,:,:)           !< Layer thicknesses [H ~> m or kg m-2]
  real, allocatable :: h0(:,:,:)          !< The layer thicknesses before the filter [H ~> m or kg m-2]
  real, allocatable :: uhtr(:,:,:)        !< Accumulated zonal mass transport [H L2 ~> m3 or kg]
  real, allocatable :: vhtr(:,:,:)        !< Accumulated meridional mass transport [H L2 ~> m3 or kg]
  real :: amp(4) = 0.0                    !< The amplitudes of the perturbations of the interfaces K=2 to 5 [m]
  integer :: n = 1                        !< The zonal wave number of the single mode pattern [nondim]
  integer :: m = 1                        !< The meridional mode number of the single mode pattern [nondim]
  logical :: multi = .false.              !< If true, the pattern has three modes instead of one
  real :: hconv                           !< The factor that converts thicknesses to MKS units [m H-1 or kg m-2 H-1]
end type if_state

contains

!> Collect the tests of the interface height filter
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("nothing is done when the filter is off", test_off), &
    new_unittest("flat interfaces have no transport", test_flat), &
    new_unittest("modes decay at the documented rate for each order, form and limit", test_decay), &
    new_unittest("transports of the first pass, accumulation and layer changes", test_transports), &
    new_unittest("volume is conserved and interface variance decreases", test_conservation), &
    new_unittest("the limiter keeps the layers thick", test_limiter), &
    new_unittest("debugging checksums do not change the results", test_debug), &
    new_unittest("the end routine releases the diagnostics of the transports", test_end) ]
end subroutine collect_tests

!> Collect the test that has to be run with a non-Boussinesq model
subroutine collect_nonbous_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("non-Boussinesq mass transports", test_nonbous) ]
end subroutine collect_nonbous_tests

!> Collect the test of the diagnostics, which has to be run by a driver that requests the diagnostics
subroutine collect_diag_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("diagnostics are registered, posted and do not change the results", test_diagnostics) ]
end subroutine collect_diag_tests

! ----------------------------------------------------------------------------------------------------------------
!  Helpers
! ----------------------------------------------------------------------------------------------------------------

!> The text of an integer
function int_str(n) result(s)
  integer, intent(in) :: n !< The integer
  character(len=:), allocatable :: s !< Its text
  character(len=16) :: buf

  write(buf, '(i0)') n
  s = trim(buf)
end function int_str

!> The text of a real number as a parameter value
function real_str(x) result(s)
  real, intent(in) :: x !< The number [nondim]
  character(len=:), allocatable :: s !< Its text
  character(len=32) :: buf

  write(buf, '(es16.8)') x
  s = trim(adjustl(buf))
end function real_str

!> The number of cells in the zonal direction of the computational domain
integer function n_i(fx)
  type(test_fixture_type), intent(in) :: fx !< The model setup

  n_i = fx%G%iec - fx%G%isc + 1
end function n_i

!> The number of cells in the meridional direction of the computational domain
integer function n_j(fx)
  type(test_fixture_type), intent(in) :: fx !< The model setup

  n_j = fx%G%jec - fx%G%jsc + 1
end function n_j

!> The grid spacings of the (uniform) grid in MKS units
subroutine grid_mks(fx, dxm, dym)
  type(test_fixture_type), intent(in)  :: fx  !< The model setup
  real,                    intent(out) :: dxm !< The zonal grid spacing [m]
  real,                    intent(out) :: dym !< The meridional grid spacing [m]

  dxm = fx%G%dxT(fx%G%isc,fx%G%jsc) * fx%US%L_to_m
  dym = fx%G%dyT(fx%G%isc,fx%G%jsc) * fx%US%L_to_m
end subroutine grid_mks

!> The pattern of the perturbations at a tracer point, which is periodic in x and symmetric about the walls [nondim]
real function pattern(fx, st, i, j)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(if_state),          intent(in) :: st !< The state
  integer,                 intent(in) :: i  !< The i-index of the tracer point
  integer,                 intent(in) :: j  !< The j-index of the tracer point
  real :: x, y ! The zonal and meridional phases [nondim]

  x = 2.0*pi*real(i - fx%G%isc) / real(n_i(fx))
  y = pi*(real(j - fx%G%jsc) + 0.5) / real(n_j(fx))
  if (st%multi) then
    pattern = 0.6*cos(x + 0.4)*cos(y) + 0.3*cos(2.0*x)*cos(3.0*y) + 0.2*cos(3.0*x)*cos(2.0*y)
  else
    pattern = cos(real(st%n)*x) * cos(real(st%m)*y)
  endif
end function pattern

!> The density of a layer in kg m-3, which gives the thickness in a model that is not Boussinesq
real function rho_layer(fx, k)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  integer,                 intent(in) :: k  !< The layer index

  rho_layer = fx%GV%Rlay(k) * fx%US%R_to_kg_m3
end function rho_layer

!> The height of interface K in a column with the layer thicknesses h, in meters
real function eta_m(fx, st, h, K, i, j)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(if_state),          intent(in) :: st !< The state
  real,                    intent(in) :: h(fx%G%isd:,fx%G%jsd:,:) !< Layer thicknesses [H ~> m or kg m-2]
  integer,                 intent(in) :: K  !< The interface index
  integer,                 intent(in) :: i  !< The i-index of the tracer point
  integer,                 intent(in) :: j  !< The j-index of the tracer point
  integer :: k2

  eta_m = -depth_m
  do k2=fx%GV%ke,K,-1
    if (fx%GV%Boussinesq) then
      eta_m = eta_m + h(i,j,k2) * st%hconv
    else
      eta_m = eta_m + (h(i,j,k2) * st%hconv) / rho_layer(fx, k2)
    endif
  enddo
end function eta_m

!> The unperturbed height of interface K, in meters
real function eta0_m(K)
  integer, intent(in) :: K !< The interface index

  eta0_m = -depth_m + real(6 - K) * dz_m
end function eta0_m

!> The perturbed height of interface K, in meters
real function eta_start_m(fx, st, K, i, j)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(if_state),          intent(in) :: st !< The state
  integer,                 intent(in) :: K  !< The interface index
  integer,                 intent(in) :: i  !< The i-index of the tracer point
  integer,                 intent(in) :: j  !< The j-index of the tracer point

  eta_start_m = eta0_m(K)
  if ((K >= 2) .and. (K <= fx%GV%ke)) eta_start_m = eta_start_m + st%amp(K-1) * pattern(fx, st, i, j)
end function eta_start_m

!> Set the layer thicknesses, the accumulated transports and the thermodynamics for a perturbation
subroutine set_state(fx, st, amp, n, m, multi)
  type(test_fixture_type), intent(inout) :: fx  !< The model setup
  type(if_state),          intent(inout) :: st  !< The state
  real,                    intent(in)    :: amp(4) !< The amplitudes of the perturbations of the interfaces K=2 to 5 [m]
  integer,                 intent(in)    :: n   !< The zonal wave number of the single mode pattern [nondim]
  integer,                 intent(in)    :: m   !< The meridional mode number of the single mode pattern [nondim]
  logical,                 intent(in)    :: multi !< If true, use the pattern of three modes
  integer :: i, j, k, isd, ied, jsd, jed, nz

  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed ; nz = fx%GV%ke
  st%amp = amp ; st%n = n ; st%m = m ; st%multi = multi
  ! The shared vertical grid does not have a maximum depth, and the shared grid has no bathymetry in the halo rows.
  fx%GV%max_depth = depth_m * fx%US%m_to_Z
  fx%G%bathyT(:,:) = depth_m * fx%US%m_to_Z
  if (fx%GV%Boussinesq) then
    st%hconv = fx%GV%H_to_m
  else
    st%hconv = fx%GV%H_to_kg_m2
  endif
  if (allocated(st%h)) deallocate(st%h, st%h0, st%uhtr, st%vhtr)
  if (allocated(st%tv%SpV_avg)) deallocate(st%tv%SpV_avg)
  allocate(st%h(isd:ied,jsd:jed,nz), st%h0(isd:ied,jsd:jed,nz))
  allocate(st%uhtr(fx%G%IsdB:fx%G%IedB,jsd:jed,nz), source=uh_start/(st%hconv*fx%US%L_to_m**2))
  allocate(st%vhtr(isd:ied,fx%G%JsdB:fx%G%JedB,nz), source=-0.5*uh_start/(st%hconv*fx%US%L_to_m**2))
  do k=1,nz ; do j=jsd,jed ; do i=isd,ied
    if (fx%GV%Boussinesq) then
      st%h(i,j,k) = (eta_start_m(fx, st, k, i, j) - eta_start_m(fx, st, k+1, i, j)) * fx%GV%m_to_H
    else
      ! The thickness is the mass per unit area, which is the density times the height of the layer
      st%h(i,j,k) = (rho_layer(fx, k) * (eta_start_m(fx, st, k, i, j) - eta_start_m(fx, st, k+1, i, j))) / &
                    fx%GV%H_to_kg_m2
    endif
  enddo ; enddo ; enddo
  st%h0 = st%h
  if (.not.fx%GV%Boussinesq) then
    allocate(st%tv%SpV_avg(isd:ied,jsd:jed,nz))
    do k=1,nz ; st%tv%SpV_avg(:,:,k) = 1.0 / (rho_layer(fx, k) * fx%US%kg_m3_to_R) ; enddo
    st%tv%valid_SpV_halo = min(fx%G%ied - fx%G%iec, fx%G%jed - fx%G%jec)
  endif
end subroutine set_state

!> Set up a test: open its parameters, set the state and initialize the filter
subroutine setup(fx, st, name, lines, amp, n, m, multi)
  type(test_fixture_type), target, intent(inout) :: fx   !< The model setup
  type(if_state), target,  intent(inout) :: st   !< The state and control structure
  character(len=*),        intent(in)    :: name !< The name of the test
  character(len=*),        intent(in)    :: lines(:) !< The parameter lines of the test
  real,                    intent(in)    :: amp(4) !< The amplitudes of the interface perturbations [m]
  integer,                 intent(in)    :: n    !< The zonal wave number of the single mode pattern [nondim]
  integer,                 intent(in)    :: m    !< The meridional mode number of the single mode pattern [nondim]
  logical, optional,       intent(in)    :: multi !< If true, use the pattern of three modes

  call test_fixture_init(fx, name, lines)
  call set_state(fx, st, amp, n, m, present(multi))
  if (present(multi)) call set_state(fx, st, amp, n, m, multi)
  call interface_filter_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, st%CDp, st%CS)
  if (.not.associated(st%CDp%uh_smooth)) &
    allocate(st%CDp%uh_smooth(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,fx%GV%ke), source=0.0)
  if (.not.associated(st%CDp%vh_smooth)) &
    allocate(st%CDp%vh_smooth(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,fx%GV%ke), source=0.0)
end subroutine setup

!> Release the control structure and the fixture
subroutine finish(fx, st)
  type(test_fixture_type), intent(inout) :: fx !< The model setup
  type(if_state),          intent(inout) :: st !< The state and control structure

  call interface_filter_end(st%CS, st%CDp)
  call test_fixture_end(fx)
end subroutine finish

!> Apply the filter once with the time step of the tests
subroutine run_filter(fx, st)
  type(test_fixture_type), intent(in)    :: fx !< The model setup
  type(if_state),          intent(inout) :: st !< The state and control structure

  call interface_filter(st%h, st%uhtr, st%vhtr, st%tv, dt_s*fx%US%s_to_T, fx%G, fx%GV, fx%US, st%CDp, st%CS)
end subroutine run_filter

!> The parameter lines for the filter, with the timescale given as the ratio of the time step to it
function filter_lines(order, rdt, cfl, iso) result(lines)
  integer, intent(in) :: order !< The order of the filter, INTERFACE_FILTER_ORDER [nondim]
  real,    intent(in) :: rdt   !< The time step divided by the timescale of the filter [nondim]
  real,    intent(in) :: cfl   !< The limit on the strength of each pass, INTERFACE_FILTER_MAX_CFL [nondim]
  logical, intent(in) :: iso   !< If true, the filter is isotropic
  character(len=60), allocatable :: lines(:) !< The lines of MOM_input text

  lines = [ character(len=60) :: 'INTERFACE_FILTER_TIME = '//real_str(dt_s/rdt), &
            'INTERFACE_FILTER_ORDER = '//int_str(order), 'INTERFACE_FILTER_MAX_CFL = '//real_str(cfl), &
            'INTERFACE_FILTER_ISOTROPIC = '//merge("True ", "False", iso) ]
end function filter_lines

!> The coefficient c of the change of a mode in one pass of the filter, de = -c e, in the pass strength s
real function pass_coef(fx, s, n, m, iso)
  type(test_fixture_type), intent(in) :: fx  !< The model setup
  real,                    intent(in) :: s   !< The strength of a pass [nondim]
  integer,                 intent(in) :: n   !< The zonal wave number of the mode [nondim]
  integer,                 intent(in) :: m   !< The meridional mode number of the mode [nondim]
  logical,                 intent(in) :: iso !< If true, the filter is isotropic
  real :: lx, ly, dxm, dym ! The eigenvalues of the second differences [nondim] and the grid spacings [m]

  call grid_mks(fx, dxm, dym)
  lx = 4.0*sin(pi*real(n)/real(n_i(fx)))**2
  ly = 4.0*sin(0.5*pi*real(m)/real(n_j(fx)))**2
  if (iso) then
    pass_coef = 0.25*s*(lx/dxm**2 + ly/dym**2) / (1.0/dxm**2 + 1.0/dym**2)
  else
    pass_coef = 0.125*s*(lx + ly)
  endif
end function pass_coef

!> The largest difference between the heights of the interfaces and those of the unperturbed layers, or the largest
!! difference from expected heights when a factor is given, in meters
real function eta_error(fx, st, factor)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(if_state),          intent(in) :: st !< The state with the result
  real,          optional, intent(in) :: factor !< The factor that multiplies the perturbation of each interface
                                         !! to give its expected height [nondim]
  real :: expected ! The expected interface height [m]
  integer :: i, j, K

  eta_error = 0.0
  do K=1,fx%GV%ke+1 ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    if (present(factor)) then
      expected = eta0_m(K) + factor * (eta_start_m(fx, st, K, i, j) - eta0_m(K))
    else
      expected = eta0_m(K)
    endif
    eta_error = max(eta_error, abs(eta_m(fx, st, st%h, K, i, j) - expected))
  enddo ; enddo ; enddo
end function eta_error

!> The volume (or mass) of each layer of the computational domain, in m3 (or kg)
subroutine layer_volumes(fx, st, h, vol)
  type(test_fixture_type), intent(in)  :: fx  !< The model setup
  type(if_state),          intent(in)  :: st  !< The state
  real,                    intent(in)  :: h(fx%G%isd:,fx%G%jsd:,:) !< Layer thicknesses [H ~> m or kg m-2]
  real,                    intent(out) :: vol(fx%GV%ke) !< The volume of each layer [m3 or kg]
  integer :: i, j, k

  vol(:) = 0.0
  do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    vol(k) = vol(k) + (h(i,j,k) * st%hconv) * (fx%G%areaT(i,j) * fx%US%L_to_m**2)
  enddo ; enddo ; enddo
end subroutine layer_volumes

! ----------------------------------------------------------------------------------------------------------------
!  Tests
! ----------------------------------------------------------------------------------------------------------------

!> Nothing is changed if the timescale is not positive, the order is 0 or the limit on the strength is not positive
subroutine test_off(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(if_state), target :: st
  integer :: icase

  do icase=1,3
    if (icase == 1) call setup(fx, st, "ifilt_off1", [character(len=60) :: 'INTERFACE_FILTER_TIME = 0.0'], &
                               [8.0, 6.0, 4.0, 2.0], 1, 1)
    if (icase == 2) call setup(fx, st, "ifilt_off2", [ character(len=60) :: filter_lines(0, 0.1, 0.8, .true.) ], &
                               [8.0, 6.0, 4.0, 2.0], 1, 1)
    if (icase == 3) call setup(fx, st, "ifilt_off3", [ character(len=60) :: filter_lines(2, 0.1, -1.0, .true.) ], &
                               [8.0, 6.0, 4.0, 2.0], 1, 1)
    call run_filter(fx, st)
    call check_real(error, maxval(abs(st%h - st%h0)), 0.0, thr=0.0, &
        more="off case "//int_str(icase)//": h is unchanged")
    call check_real(error, maxval(abs(st%uhtr - uh_start/(st%hconv*fx%US%L_to_m**2))), 0.0, thr=0.0, &
                    more="off case "//int_str(icase)//": uhtr is unchanged")
    call check_real(error, maxval(abs(st%vhtr + 0.5*uh_start/(st%hconv*fx%US%L_to_m**2))), 0.0, thr=0.0, &
                    more="off case "//int_str(icase)//": vhtr is unchanged")
    call finish(fx, st)
  enddo
end subroutine test_off

!> Flat interfaces have no slopes, so there is no transport
subroutine test_flat(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(if_state), target :: st
  integer :: order

  do order=2,6,2
    call setup(fx, st, "ifilt_flat"//int_str(order), [ character(len=60) :: filter_lines(order, 0.3, 0.8, .true.) ], &
               [0.0, 0.0, 0.0, 0.0], 1, 1)
    call run_filter(fx, st)
    call check_real(error, maxval(abs(st%h - st%h0)), 0.0, thr=0.0, more="order "//int_str(order)//": h is unchanged")
    call check_real(error, maxval(abs(st%uhtr - uh_start/(st%hconv*fx%US%L_to_m**2))), 0.0, thr=0.0, &
                    more="order "//int_str(order)//": no zonal transport")
    call check_real(error, maxval(abs(st%vhtr + 0.5*uh_start/(st%hconv*fx%US%L_to_m**2))), 0.0, thr=0.0, &
                    more="order "//int_str(order)//": no meridional transport")
    call finish(fx, st)
  enddo
end subroutine test_flat

!> A mode of the interface heights is multiplied by 1 - c**p, where p is half of the order of the filter
subroutine test_decay(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(if_state), target :: st
  ! The order, the ratio of the time step to the timescale, the limit on the strength of a pass, whether the filter
  ! is isotropic, and the wave numbers of the mode, of each case
  integer, parameter :: ncase = 12
  integer, parameter :: order(ncase) = [2, 2, 2, 2, 4, 4, 6, 6, 2, 4, 6, 4]
  real,    parameter :: rdt(ncase) = [0.1, 0.1, 0.4, 0.4, 0.1, 0.3, 0.1, 0.05, 10.0, 10.0, 10.0, 0.5]
  real,    parameter :: cfl(ncase) = [0.8, 0.8, 0.8, 0.8, 0.8, 0.8, 0.8, 0.8, 0.5, 0.5, 0.5, 0.8]
  logical, parameter :: iso(ncase) = [.true., .false., .true., .true., .true., .false., .true., .false., .true., &
                                      .false., .true., .true.]
  integer, parameter :: nn(ncase) = [1, 1, 3, 0, 1, 2, 1, 3, 1, 2, 1, 3]
  integer, parameter :: mm(ncase) = [1, 1, 0, 2, 1, 1, 2, 1, 1, 1, 1, 7]
  real :: s, c ! The strength of a pass and its coefficient [nondim]
  integer :: icase

  do icase=1,ncase
    call setup(fx, st, "ifilt_decay"//int_str(icase), &
               [ character(len=60) :: filter_lines(order(icase), rdt(icase), cfl(icase), iso(icase)) ], &
               [8.0, 6.0, 4.0, 2.0], nn(icase), mm(icase))
    call check(error, fx%GV%ke, 5, more="the test grid has 5 layers")
    s = min(rdt(icase)**(1.0/real(order(icase)/2)), cfl(icase))
    c = pass_coef(fx, s, nn(icase), mm(icase), iso(icase))
    call run_filter(fx, st)
    call check_real(error, eta_error(fx, st, 1.0 - c**(order(icase)/2)), 0.0, thr=1.0e-9, &
                    more="case "//int_str(icase)//": the mode decays by 1 - c**p")
    call check(error, maxval(abs(st%amp)) * c**(order(icase)/2) > 1.0e-5, .true., &
               more="case "//int_str(icase)//": the filter changes the interface heights by enough to be seen")
    call finish(fx, st)
  enddo
end subroutine test_decay

!> The transports of the first pass of the order 2 filter, for the isotropic and the anisotropic forms
subroutine test_transports(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(if_state), target :: st
  real, allocatable :: uhD(:,:,:), vhD(:,:,:), uhe(:,:,:), vhe(:,:,:) ! The transports of the layers, from the filter
                      ! and expected, in MKS units [m3]
  real :: lsm2_u, lsm2_v, sfn(6), dxm, dym, rdt_s, s ! The squared lengths [m2], the streamfunction [m3], the grid
                      ! spacings [m], the ratio of the time step to the timescale and the strength of the pass [nondim]
  real :: du, scale, err, derr ! The change in a layer thickness [m], and the sizes of transports and errors [m3]
  integer :: i, j, k, K2, ic, nz

  rdt_s = 0.2
  nz = 5
  do ic=1,2
    call setup(fx, st, "ifilt_tr"//int_str(ic), [ character(len=60) :: filter_lines(2, rdt_s, 0.8, ic == 1) ], &
               [8.0, 6.0, 4.0, 2.0], 1, 2, multi=.true.)
    call grid_mks(fx, dxm, dym)
    s = min(rdt_s, 0.8)
    allocate(uhD(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,nz), source=0.0)
    allocate(vhD(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,nz), source=0.0)
    allocate(uhe(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,nz), source=0.0)
    allocate(vhe(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,nz), source=0.0)
    if (ic == 1) then
      lsm2_u = 0.25*s / (1.0/dxm**2 + 1.0/dym**2) ; lsm2_v = lsm2_u
    else
      lsm2_u = 0.125*s*dxm**2 ; lsm2_v = 0.125*s*dym**2
    endif
    ! The streamfunction at the interfaces K=2 to nz is zero at the top and bottom
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc-1,fx%G%iec
      sfn(:) = 0.0
      do K2=2,nz
        sfn(K2) = lsm2_u * dym * (eta_m(fx, st, st%h0, K2, i, j) - eta_m(fx, st, st%h0, K2, i+1, j)) / dxm
      enddo
      do k=1,nz ; uhe(i,j,k) = sfn(k) - sfn(k+1) ; enddo
    enddo ; enddo
    do j=fx%G%jsc-1,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      sfn(:) = 0.0
      do K2=2,nz
        sfn(K2) = lsm2_v * dxm * (eta_m(fx, st, st%h0, K2, i, j) - eta_m(fx, st, st%h0, K2, i, j+1)) / dym
      enddo
      do k=1,nz ; vhe(i,j,k) = sfn(k) - sfn(k+1) ; enddo
    enddo ; enddo
    call run_filter(fx, st)
    uhD(:,:,:) = (st%uhtr - uh_start/(st%hconv*fx%US%L_to_m**2)) * (st%hconv*fx%US%L_to_m**2)
    vhD(:,:,:) = (st%vhtr + 0.5*uh_start/(st%hconv*fx%US%L_to_m**2)) * (st%hconv*fx%US%L_to_m**2)
    ! The accumulated transports are 1e10 m3 plus a transport of 1e8 m3 or more, so a tolerance for roundoff is
    ! 1e10 * 2e-16 = 2e-6 m3 plus the small relative error in the expected transport.
    err = 0.0 ; scale = 0.0
    do k=1,nz ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc-1,fx%G%iec
      err = max(err, abs(uhD(i,j,k) - uhe(i,j,k))) ; scale = max(scale, abs(uhe(i,j,k)))
    enddo ; enddo ; enddo
    call check_real(error, err, 0.0, thr=1.0e-9*scale+1.0e-5, more="form "//int_str(ic)//": zonal transports")
    call check(error, scale > 1.0e8, .true., more="form "//int_str(ic)//": there are zonal transports to check")
    err = 0.0 ; scale = 0.0
    do k=1,nz ; do j=fx%G%jsc-1,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      err = max(err, abs(vhD(i,j,k) - vhe(i,j,k))) ; scale = max(scale, abs(vhe(i,j,k)))
    enddo ; enddo ; enddo
    call check_real(error, err, 0.0, thr=1.0e-9*scale+1.0e-5, more="form "//int_str(ic)//": meridional transports")
    call check(error, scale > 1.0e8, .true., more="form "//int_str(ic)//": there are meridional transports to check")
    ! The periodic points on the western and eastern edges of the domain are the same face
    call check_real(error, &
        maxval(abs(st%uhtr(fx%G%isc-1,fx%G%jsc:fx%G%jec,:) - st%uhtr(fx%G%iec,fx%G%jsc:fx%G%jec,:))) &
                    * (st%hconv*fx%US%L_to_m**2), 0.0, thr=1.0e-6, more="form "//int_str(ic)//": periodic faces agree")
    ! The thickness changes are the convergence of the transports
    err = 0.0 ; derr = 0.0
    do k=1,nz ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      du = (st%h(i,j,k) - st%h0(i,j,k)) * st%hconv * (fx%G%areaT(i,j) * fx%US%L_to_m**2)
      err = max(err, abs(du + ((uhD(i,j,k) - uhD(i-1,j,k)) + (vhD(i,j,k) - vhD(i,j-1,k)))))
      derr = max(derr, abs(du))
    enddo ; enddo ; enddo
    call check_real(error, err, 0.0, thr=1.0e-9*scale+1.0e-5, more="form "//int_str(ic)//": dh is minus the divergence")
    call check(error, derr > 1.0e7, .true., more="form "//int_str(ic)//": the thicknesses change")
    ! The transports that the diagnostics store are the transports divided by the time step
    call check_real(error, maxval(abs(st%CDp%uh_smooth(fx%G%isc-1:fx%G%iec,fx%G%jsc:fx%G%jec,:) * &
                    (dt_s*fx%US%s_to_T) - (uhD(fx%G%isc-1:fx%G%iec,fx%G%jsc:fx%G%jec,:) / &
                    (st%hconv*fx%US%L_to_m**2)))) * (st%hconv*fx%US%L_to_m**2), 0.0, thr=1.0e-9*scale+1.0e-5, &
                    more="form "//int_str(ic)//": uh_smooth is the transport over the time step")
    call check_real(error, maxval(abs(st%CDp%vh_smooth(fx%G%isc:fx%G%iec,fx%G%jsc-1:fx%G%jec,:) * &
                    (dt_s*fx%US%s_to_T) - (vhD(fx%G%isc:fx%G%iec,fx%G%jsc-1:fx%G%jec,:) / &
                    (st%hconv*fx%US%L_to_m**2)))) * (st%hconv*fx%US%L_to_m**2), 0.0, thr=1.0e-9*scale+1.0e-5, &
                    more="form "//int_str(ic)//": vh_smooth is the transport over the time step")
    deallocate(uhD, vhD, uhe, vhe)
    call finish(fx, st)
  enddo
end subroutine test_transports

!> The filter conserves the volume of each layer and the thickness of each column, and it reduces the variance of
!! each interface height, for a pattern that has several modes
subroutine test_conservation(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(if_state), target :: st
  real :: vol0(5), vol1(5), colerr, var0, var1, mean, wall ! Layer volumes [m3], the largest change of the
                      ! thickness of a column [m], the variance of an interface height before and after [m2], its
                      ! mean [m] and the largest transport through a wall [m3]
  integer :: order, i, j, K, n

  do order=2,6,2
    call setup(fx, st, "ifilt_cons"//int_str(order), [ character(len=60) :: filter_lines(order, 0.5, 0.8, .false.) ], &
               [30.0, 50.0, 40.0, 20.0], 1, 1, multi=.true.)
    call layer_volumes(fx, st, st%h0, vol0)
    call run_filter(fx, st)
    call layer_volumes(fx, st, st%h, vol1)
    call check_real(error, maxval(abs(vol1 - vol0) / vol0), 0.0, thr=1.0e-13, &
                    more="order "//int_str(order)//": the volume of each layer is conserved")
    colerr = 0.0
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      colerr = max(colerr, abs(sum(st%h(i,j,:) - st%h0(i,j,:)) * st%hconv))
    enddo ; enddo
    call check_real(error, colerr, 0.0, thr=1.0e-10, more="order "//int_str(order)//": column thickness is conserved")
    wall = max(maxval(abs(st%vhtr(fx%G%isc:fx%G%iec,fx%G%jsc-1,:) + 0.5*uh_start/(st%hconv*fx%US%L_to_m**2))), &
               maxval(abs(st%vhtr(fx%G%isc:fx%G%iec,fx%G%jec,:) + 0.5*uh_start/(st%hconv*fx%US%L_to_m**2))))
    call check_real(error, wall * (st%hconv*fx%US%L_to_m**2), 0.0, thr=1.0e-4, &
                    more="order "//int_str(order)//": no transport through the walls")
    do K=2,5
      mean = 0.0 ; var0 = 0.0 ; var1 = 0.0
      n = n_i(fx) * n_j(fx)
      do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
        mean = mean + eta_m(fx, st, st%h0, K, i, j) / real(n)
      enddo ; enddo
      do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
        var0 = var0 + (eta_m(fx, st, st%h0, K, i, j) - mean)**2
        var1 = var1 + (eta_m(fx, st, st%h, K, i, j) - mean)**2
      enddo ; enddo
      call check(error, var1 < 0.99*var0, .true., &
                 more="order "//int_str(order)//": the variance of interface "//int_str(K)//" decreases")
    enddo
    call finish(fx, st)
  enddo
end subroutine test_conservation

!> The limit on the transports keeps the layers thick, and conserves volume, when the filter is unstable without it
subroutine test_limiter(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(if_state), target :: st
  real :: vol0(5), vol1(5), c ! Layer volumes [m3 or kg] and the coefficient of a pass of the unlimited filter [nondim]
  integer :: order

  do order=2,4,2
    ! The strength of each pass is the limit of 50 and the layers are as thin as 24 m, so the transports that the
    ! slopes give are well beyond what the cells can supply.
    call setup(fx, st, "ifilt_limit"//int_str(order), [ character(len=60) :: filter_lines(order, 2500.0, 50.0, &
        .true.) ], &
               [60.0, 100.0, 60.0, 100.0], 1, 1, multi=.true.)
    call layer_volumes(fx, st, st%h0, vol0)
    c = pass_coef(fx, 50.0, 1, 1, .true.)
    call check(error, c > 1.0, .true., more="order "//int_str(order)//": the filter without the limiter is unstable")
    call run_filter(fx, st)
    call layer_volumes(fx, st, st%h, vol1)
    call check(error, minval(st%h(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:)) >= fx%GV%Angstrom_H, .true., &
               more="order "//int_str(order)//": layers are not thinner than the minimum thickness")
    call check_real(error, maxval(abs(vol1 - vol0) / vol0), 0.0, thr=1.0e-13, &
                    more="order "//int_str(order)//": the limited filter conserves layer volumes")
    call check(error, maxval(abs(st%h - st%h0)) * st%hconv > 1.0, .true., &
               more="order "//int_str(order)//": the limited filter moves mass")
    call finish(fx, st)
  enddo
end subroutine test_limiter

!> The debugging checksums are only written, and do not change the results
subroutine test_debug(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(if_state), target :: st
  real, allocatable :: h1(:,:,:), uh1(:,:,:) ! The result without the checksums [H ~> m or kg m-2], [H L2 ~> m3 or kg]
  integer :: ic

  do ic=1,2
    call setup(fx, st, "ifilt_debug"//int_str(ic), [ character(len=60) :: filter_lines(4, 0.2, 0.8, .true.), &
               'DEBUG = '//merge("True ", "False", ic == 2) ], [8.0, 6.0, 4.0, 2.0], 1, 1, multi=.true.)
    call run_filter(fx, st)
    if (ic == 1) then
      h1 = st%h ; uh1 = st%uhtr
      call check(error, maxval(abs(st%h - st%h0)) > 0.0, .true., more="the filter changes the thicknesses")
    else
      call check_real(error, maxval(abs(st%h - h1)) + maxval(abs(st%uhtr - uh1)), 0.0, thr=0.0, &
                      more="debugging does not change the results")
    endif
    call finish(fx, st)
  enddo
end subroutine test_debug

!> The end routine releases the arrays that store the transports for diagnostics
subroutine test_end(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(if_state), target :: st

  call setup(fx, st, "ifilt_end", [ character(len=60) :: filter_lines(2, 0.2, 0.8, .true.) ], &
             [8.0, 6.0, 4.0, 2.0], 1, 1)
  call check(error, associated(st%CDp%uh_smooth) .and. associated(st%CDp%vh_smooth), .true., &
             more="the transports are stored before the end")
  call finish(fx, st)
  call check(error, associated(st%CDp%uh_smooth) .or. associated(st%CDp%vh_smooth), .false., &
             more="the transports are released by the end")
end subroutine test_end

!> The transports of a model that is not Boussinesq, in which the layer thicknesses are mass per unit area and the
!! streamfunction is multiplied by the density that is averaged to the interface
subroutine test_nonbous(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(if_state), target :: st
  real :: lsm2_u, lsm2_v, sfn(6), dxm, dym, s, rho, m1, m2, v1, v2 ! The squared lengths [m2], the streamfunction [kg],
                      ! the grid spacings [m], the strength of the pass [nondim], and the density and the mass and
                      ! volume of the two layers beside an interface [kg m-3], [kg m-2], [m]
  real :: var0, var1, mean ! The variance of an interface height before and after the filter [m2] and its mean [m]
  real :: err, scale, vol0(5), vol1(5), uhD, vhD ! The error and size of the transports [kg], layer masses [kg] and
                      ! the transports of the layers [kg]
  integer :: i, j, k, K2, nz

  nz = 5
  call setup(fx, st, "ifilt_nonbous", [ character(len=60) :: filter_lines(2, 0.2, 0.8, .true.) ], &
             [8.0, 6.0, 4.0, 2.0], 1, 2, multi=.true.)
  call check(error, fx%GV%Boussinesq, .false., more="the model is not Boussinesq")
  call grid_mks(fx, dxm, dym)
  s = 0.2
  lsm2_u = 0.25*s / (1.0/dxm**2 + 1.0/dym**2) ; lsm2_v = lsm2_u
  call layer_volumes(fx, st, st%h0, vol0)
  call run_filter(fx, st)
  call layer_volumes(fx, st, st%h, vol1)
  err = 0.0 ; scale = 0.0
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc-1,fx%G%iec
    sfn(:) = 0.0
    do K2=2,nz
      ! The density is the mass of the four layers beside the interface divided by their volume
      m1 = (st%h0(i,j,K2) + st%h0(i,j,K2-1) + st%h0(i+1,j,K2) + st%h0(i+1,j,K2-1)) * st%hconv
      v1 = ((st%h0(i,j,K2) + st%h0(i+1,j,K2)) * st%hconv) / rho_layer(fx, K2) + &
           ((st%h0(i,j,K2-1) + st%h0(i+1,j,K2-1)) * st%hconv) / rho_layer(fx, K2-1)
      rho = m1 / v1
      sfn(K2) = lsm2_u * dym * ((eta_m(fx, st, st%h0, K2, i, j) - eta_m(fx, st, st%h0, K2, i+1, j)) / dxm) * rho
    enddo
    do k=1,nz
      uhD = (st%uhtr(i,j,k) - uh_start/(st%hconv*fx%US%L_to_m**2)) * (st%hconv*fx%US%L_to_m**2)
      err = max(err, abs(uhD - (sfn(k) - sfn(k+1)))) ; scale = max(scale, abs(sfn(k) - sfn(k+1)))
    enddo
  enddo ; enddo
  call check_real(error, err, 0.0, thr=1.0e-8*scale+1.0e-4, more="zonal mass transports")
  call check(error, scale > 1.0e8, .true., more="there are mass transports to check")
  err = 0.0 ; scale = 0.0
  do j=fx%G%jsc-1,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    sfn(:) = 0.0
    do K2=2,nz
      m2 = (st%h0(i,j,K2) + st%h0(i,j,K2-1) + st%h0(i,j+1,K2) + st%h0(i,j+1,K2-1)) * st%hconv
      v2 = ((st%h0(i,j,K2) + st%h0(i,j+1,K2)) * st%hconv) / rho_layer(fx, K2) + &
           ((st%h0(i,j,K2-1) + st%h0(i,j+1,K2-1)) * st%hconv) / rho_layer(fx, K2-1)
      rho = m2 / v2
      sfn(K2) = lsm2_v * dxm * ((eta_m(fx, st, st%h0, K2, i, j) - eta_m(fx, st, st%h0, K2, i, j+1)) / dym) * rho
    enddo
    do k=1,nz
      vhD = (st%vhtr(i,j,k) + 0.5*uh_start/(st%hconv*fx%US%L_to_m**2)) * (st%hconv*fx%US%L_to_m**2)
      err = max(err, abs(vhD - (sfn(k) - sfn(k+1)))) ; scale = max(scale, abs(sfn(k) - sfn(k+1)))
    enddo
  enddo ; enddo
  call check_real(error, err, 0.0, thr=1.0e-8*scale+1.0e-4, more="meridional mass transports")
  call check_real(error, maxval(abs(vol1 - vol0) / vol0), 0.0, thr=1.0e-13, more="the mass of each layer is conserved")
  call finish(fx, st)

  ! The order 4 filter uses the specific volume to turn the mass transports into changes of interface heights.  The
  ! variance of the interface heights decreases and the mass of each layer is conserved.
  call setup(fx, st, "ifilt_nonbous4", [ character(len=60) :: filter_lines(4, 0.2, 0.8, .true.) ], &
             [8.0, 6.0, 4.0, 2.0], 1, 2, multi=.true.)
  call layer_volumes(fx, st, st%h0, vol0)
  call run_filter(fx, st)
  call layer_volumes(fx, st, st%h, vol1)
  call check_real(error, maxval(abs(vol1 - vol0) / vol0), 0.0, thr=1.0e-13, &
      more="order 4: the mass of each layer is conserved")
  do K2=2,nz
    var0 = 0.0 ; var1 = 0.0
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      mean = eta0_m(K2)
      var0 = var0 + (eta_m(fx, st, st%h0, K2, i, j) - mean)**2
      var1 = var1 + (eta_m(fx, st, st%h, K2, i, j) - mean)**2
    enddo ; enddo
    call check(error, var1 < 0.999*var0, .true., more="order 4: the variance of interface "//int_str(K2)//" decreases")
  enddo
  call finish(fx, st)
end subroutine test_nonbous

!> The diagnostics are registered, posted and do not change the results.  The module registers the diagnostic of the
!! squared smoothing length at v-points under the name of that at u-points, so FMS stops if that is requested.
subroutine test_diagnostics(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(if_state), target :: st
  real, allocatable :: h1(:,:,:), uh1(:,:,:), vh1(:,:,:) ! The results with the diagnostics [H ~> m or kg m-2],
                      ! [H L2 ~> m3 or kg]
  integer :: ipass

  call setup(fx, st, "ifilt_diags", [ character(len=60) :: filter_lines(4, 0.2, 0.8, .true.) ], &
             [8.0, 6.0, 4.0, 2.0], 1, 1, multi=.true.)
  do ipass=1,2
    if (ipass == 2) then
      call set_ids_off(st%CS)
      st%h = st%h0 ; st%uhtr = uh_start/(st%hconv*fx%US%L_to_m**2) ; st%vhtr = -0.5*uh_start/(st%hconv*fx%US%L_to_m**2)
    endif
    call enable_averaging(dt_s*fx%US%s_to_T, fx%Time, fx%diag)
    call run_filter(fx, st)
    call disable_averaging(fx%diag)
    if (ipass == 1) then
      h1 = st%h ; uh1 = st%uhtr ; vh1 = st%vhtr
      call check(error, maxval(abs(st%h - st%h0)) > 0.0, .true., more="the filter changes the thicknesses")
    endif
  enddo
  call check_real(error, maxval(abs(st%h - h1)) + maxval(abs(st%uhtr - uh1)) + maxval(abs(st%vhtr - vh1)), 0.0, &
                  thr=0.0, more="the diagnostics do not change the results")
  call finish(fx, st)
end subroutine test_diagnostics

!> Turn off all of the diagnostics of the filter
subroutine set_ids_off(CS)
  type(interface_filter_CS), intent(inout) :: CS !< The interface filter control structure

  CS%id_uh_sm = -1 ; CS%id_vh_sm = -1 ; CS%id_L2_u = -1 ; CS%id_L2_v = -1 ; CS%id_sfn_x = -1 ; CS%id_sfn_y = -1
end subroutine set_ids_off

end module MOM_interface_filter_tests
