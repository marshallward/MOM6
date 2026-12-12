! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the Zanna and Bolton (2020) closure for the momentum equations: the stress that is calculated from the
!! velocity gradients, its smoothing, the sharpening of the velocity gradients, the attenuation of Klower (2018), the
!! divergence of the stress and the neural network form of the stress.
!!
!! The tests run on the shared grid of the test fixture, which a driver sets to a 6 x 8 x 5 Cartesian beta-plane
!! with 100 km square cells and 3 halo points.  The grid is periodic in x, with walls to the south and north.  The
!! closure uses the horizontal tension sh_xx at tracer points and the shearing strain sh_xy and the vorticity at
!! corner points that the horizontal viscosity calculates, so the tests provide these directly, either as uniform
!! values or as smooth patterns that are periodic in x.  With kappa = -ZB_SCALING * (the area of the cell) the stress
!! is, from the documentation of the module, at tracer points
!!   Txx = kappa (-vort sh_xy + (vort**2 + sh_xy**2 + sh_xx**2) / 2)  and
!!   Tyy = kappa (+vort sh_xy + (vort**2 + sh_xy**2 + sh_xx**2) / 2),
!! where vort and sh_xy are averaged to the tracer point, and at corner points Txy = kappa vort sh_xx, with sh_xx
!! averaged to the corner point.  ZB_TRACE_MODE removes the terms with the squares, or those with the products, and
!! ZB_SCHEME 1 uses the area-weighted average of the products at the corners rather than the product of the averages.
!! Because the stress is quadratic in the gradients, it is zero when the gradients are zero, it is quadratic in
!! their amplitude and linear in ZB_SCALING; and for gradients that are uniform in space the divergence of the
!! stress is zero, except in the rows next to the walls, where the stress is cut off by the land mask.  All of the
!! expected values are in MKS units and are compared with results that are converted to MKS units, so that a run with
!! dimensional rescaling tests dimensional consistency.
module MOM_Zanna_Bolton_tests

use MOM_ANN, only : ANN_allocate, set_layer
use MOM_diag_mediator, only : enable_averaging, disable_averaging
use MOM_Zanna_Bolton, only : ZB2020_CS, ZB2020_init, ZB2020_end, ZB2020_lateral_stress
use MOM_Zanna_Bolton, only : ZB2020_copy_gradient_and_thickness, filter_3D
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, collect_diag_tests

real, parameter :: pi = 4.0 * atan(1.0)  !< The ratio of the circumference of a circle to its diameter [nondim]
real, parameter :: h_m = 100.0           !< The thickness of each layer [m]
real, parameter :: cell_m = 1.0e5        !< The width of the grid cells in both directions [m]

!> The model state, the control structure and the velocity gradients of a test
type :: zb_state
  type(ZB2020_CS) :: CS                   !< The Zanna-Bolton control structure
  logical :: use_zb = .false.             !< True if the closure is used
  real, allocatable :: u(:,:,:)           !< Zonal velocity [L T-1 ~> m s-1]
  real, allocatable :: v(:,:,:)           !< Meridional velocity [L T-1 ~> m s-1]
  real, allocatable :: h(:,:,:)           !< Layer thicknesses [H ~> m or kg m-2]
  real, allocatable :: diffu(:,:,:)       !< Zonal acceleration from viscosity [L T-2 ~> m s-2]
  real, allocatable :: diffv(:,:,:)       !< Meridional acceleration from viscosity [L T-2 ~> m s-2]
  real, allocatable :: sxx(:,:,:)         !< Horizontal tension at tracer points [T-1 ~> s-1]
  real, allocatable :: sxy(:,:,:)         !< Horizontal shearing strain at corners [T-1 ~> s-1]
  real, allocatable :: vort(:,:,:)        !< Vertical vorticity at corners [T-1 ~> s-1]
  real, allocatable :: hq(:,:,:)          !< Thickness at corners [H ~> m or kg m-2]
  real, allocatable :: dx2h(:,:)          !< dx**2 at tracer points [L2 ~> m2]
  real, allocatable :: dy2h(:,:)          !< dy**2 at tracer points [L2 ~> m2]
  real, allocatable :: dx2q(:,:)          !< dx**2 at corner points [L2 ~> m2]
  real, allocatable :: dy2q(:,:)          !< dy**2 at corner points [L2 ~> m2]
  integer :: kind = 1                     !< The form of the gradients, 1 for uniform and 2 for a smooth pattern
  real :: a = 0.0                         !< The uniform horizontal tension [s-1]
  real :: b = 0.0                         !< The uniform shearing strain [s-1]
  real :: c = 0.0                         !< The uniform vorticity [s-1]
  real :: gscale = 1.0                    !< A factor that multiplies the gradients of all layers [nondim]
  real :: amp = 1.0                       !< The value of ZB_SCALING [nondim]
end type zb_state

contains

!> Collect the tests of the Zanna-Bolton closure
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("the closure is only used when it is turned on", test_init), &
    new_unittest("copied gradients are masked by land", test_copy), &
    new_unittest("zero gradients give zero stress and leave the acceleration alone", test_zero), &
    new_unittest("uniform gradients give the documented stress and no divergence", test_uniform), &
    new_unittest("stress of smooth gradients for each trace mode and scheme", test_stress_forms), &
    new_unittest("stress is linear in the scaling and quadratic in the gradients", test_scaling), &
    new_unittest("acceleration is the thickness-weighted divergence of the stress", test_divergence), &
    new_unittest("Klower attenuation of the stress", test_klower), &
    new_unittest("one pass of the box filter in a marching halo", test_filter3d), &
    new_unittest("smoothing of the stress with passes and marching halos", test_stress_smooth), &
    new_unittest("sharpening of the velocity gradients", test_sharpen), &
    new_unittest("stress from a neural network", test_ann) ]
end subroutine collect_tests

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

!> The factor that multiplies the gradients in layer k, which differs between the layers [nondim]
real function layer_factor(k)
  integer, intent(in) :: k !< The layer index

  layer_factor = 1.0 + 0.25*real(k-1)
end function layer_factor

!> The horizontal tension at a tracer point before any masking, in s-1, of layer k
real function f_xx(fx, st, i, j, k)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(zb_state),          intent(in) :: st !< The state
  integer,                 intent(in) :: i  !< The i-index of the tracer point
  integer,                 intent(in) :: j  !< The j-index of the tracer point
  integer,                 intent(in) :: k  !< The layer index
  real :: x, y ! The zonal and meridional phases [nondim]

  x = 2.0*pi*real(i - fx%G%isc) / real(n_i(fx))
  y = pi*(real(j - fx%G%jsc) + 0.5) / real(n_j(fx))
  if (st%kind == 1) then
    f_xx = st%a
  else
    f_xx = 1.0e-5 * (0.5 + 0.8*cos(x + 0.3)*cos(y) + 0.3*cos(2.0*x)*cos(2.0*y))
  endif
  f_xx = (st%gscale * layer_factor(k)) * f_xx
end function f_xx

!> The horizontal shearing strain at a corner point before any masking, in s-1, of layer k
real function f_xy(fx, st, i, j, k)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(zb_state),          intent(in) :: st !< The state
  integer,                 intent(in) :: i  !< The i-index of the corner point
  integer,                 intent(in) :: j  !< The j-index of the corner point
  integer,                 intent(in) :: k  !< The layer index
  real :: x, y ! The zonal and meridional phases [nondim]

  x = 2.0*pi*(real(i - fx%G%isc) + 0.5) / real(n_i(fx))
  y = pi*real(j - fx%G%jsc + 1) / real(n_j(fx))
  if (st%kind == 1) then
    f_xy = st%b
  else
    f_xy = 1.0e-5 * (-0.4 + 0.7*sin(x)*cos(y - 0.2) + 0.3*cos(2.0*x + 0.4)*sin(2.0*y))
  endif
  f_xy = (st%gscale * layer_factor(k)) * f_xy
end function f_xy

!> The vertical vorticity at a corner point before any masking, in s-1, of layer k
real function f_vort(fx, st, i, j, k)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(zb_state),          intent(in) :: st !< The state
  integer,                 intent(in) :: i  !< The i-index of the corner point
  integer,                 intent(in) :: j  !< The j-index of the corner point
  integer,                 intent(in) :: k  !< The layer index
  real :: x, y ! The zonal and meridional phases [nondim]

  x = 2.0*pi*(real(i - fx%G%isc) + 0.5) / real(n_i(fx))
  y = pi*real(j - fx%G%jsc + 1) / real(n_j(fx))
  if (st%kind == 1) then
    f_vort = st%c
  else
    f_vort = 1.0e-5 * (0.6 + 0.5*cos(2.0*x + 1.0)*sin(y) - 0.2*cos(x)*cos(3.0*y))
  endif
  f_vort = (st%gscale * layer_factor(k)) * f_vort
end function f_vort

!> The thickness at a tracer point, in meters
real function f_h(fx, i, j)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  integer,                 intent(in) :: i  !< The i-index of the tracer point
  integer,                 intent(in) :: j  !< The j-index of the tracer point
  real :: x, y ! The zonal and meridional phases [nondim]

  x = 2.0*pi*real(i - fx%G%isc) / real(n_i(fx))
  y = pi*(real(j - fx%G%jsc) + 0.5) / real(n_j(fx))
  f_h = h_m * (1.0 + 0.3*cos(x)*cos(y))
end function f_h

!> The thickness at a corner point, in meters
real function f_hq(fx, i, j)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  integer,                 intent(in) :: i  !< The i-index of the corner point
  integer,                 intent(in) :: j  !< The j-index of the corner point
  real :: x, y ! The zonal and meridional phases [nondim]

  x = 2.0*pi*(real(i - fx%G%isc) + 0.5) / real(n_i(fx))
  y = pi*real(j - fx%G%jsc + 1) / real(n_j(fx))
  f_hq = h_m * (1.0 + 0.2*cos(x + 0.5)*sin(y))
end function f_hq

!> The horizontal tension at a tracer point with the land mask applied, in s-1
real function g_xx(fx, st, i, j, k)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(zb_state),          intent(in) :: st !< The state
  integer,                 intent(in) :: i  !< The i-index of the tracer point
  integer,                 intent(in) :: j  !< The j-index of the tracer point
  integer,                 intent(in) :: k  !< The layer index

  g_xx = f_xx(fx, st, i, j, k) * fx%G%mask2dT(i,j)
end function g_xx

!> The horizontal shearing strain at a corner point with the land mask applied, in s-1
real function g_xy(fx, st, i, j, k)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(zb_state),          intent(in) :: st !< The state
  integer,                 intent(in) :: i  !< The i-index of the corner point
  integer,                 intent(in) :: j  !< The j-index of the corner point
  integer,                 intent(in) :: k  !< The layer index

  g_xy = f_xy(fx, st, i, j, k) * fx%G%mask2dBu(i,j)
end function g_xy

!> The vertical vorticity at a corner point with the land mask applied, in s-1
real function g_vort(fx, st, i, j, k)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(zb_state),          intent(in) :: st !< The state
  integer,                 intent(in) :: i  !< The i-index of the corner point
  integer,                 intent(in) :: j  !< The j-index of the corner point
  integer,                 intent(in) :: k  !< The layer index

  g_vort = f_vort(fx, st, i, j, k) * fx%G%mask2dBu(i,j)
end function g_vort

!> The expected stress at a tracer point in m2 s-2, for the trace mode ztype and the scheme zcons, from the gradients
!! that were copied to the closure
subroutine expect_txx(fx, st, i, j, k, ztype, zcons, Txx, Tyy)
  type(test_fixture_type), intent(in)  :: fx    !< The model setup
  type(zb_state),          intent(in)  :: st    !< The state
  integer,                 intent(in)  :: i     !< The i-index of the tracer point
  integer,                 intent(in)  :: j     !< The j-index of the tracer point
  integer,                 intent(in)  :: k     !< The layer index
  integer,                 intent(in)  :: ztype !< ZB_TRACE_MODE [nondim]
  integer,                 intent(in)  :: zcons !< ZB_SCHEME [nondim]
  real,                    intent(out) :: Txx   !< The xx stress [m2 s-2]
  real,                    intent(out) :: Tyy   !< The yy stress [m2 s-2]
  real :: vort_h, sh_h, vs, sum_sq, kappa ! The vorticity and shearing strain at the tracer point [s-1], their
                          ! product [s-2], half the sum of squares [s-2] and the scale factor [m2]

  vort_h = 0.25 * ((g_vort(fx,st,i-1,j-1,k) + g_vort(fx,st,i,j,k)) + (g_vort(fx,st,i-1,j,k) + g_vort(fx,st,i,j-1,k)))
  sh_h = 0.25 * ((g_xy(fx,st,i-1,j-1,k) + g_xy(fx,st,i,j,k)) + (g_xy(fx,st,i-1,j,k) + g_xy(fx,st,i,j-1,k)))
  sum_sq = 0.0
  if (ztype /= 1) sum_sq = 0.5 * ((vort_h**2 + sh_h**2) + g_xx(fx,st,i,j,k)**2)
  vs = 0.0
  if ((ztype /= 2) .and. (zcons == 0)) vs = vort_h * sh_h
  if ((ztype /= 2) .and. (zcons == 1)) then
    vs = 0.25 * (((fx%G%areaBu(i-1,j-1) * g_vort(fx,st,i-1,j-1,k)) * g_xy(fx,st,i-1,j-1,k) + &
                  (fx%G%areaBu(i,j) * g_vort(fx,st,i,j,k)) * g_xy(fx,st,i,j,k)) + &
                 ((fx%G%areaBu(i-1,j) * g_vort(fx,st,i-1,j,k)) * g_xy(fx,st,i-1,j,k) + &
                  (fx%G%areaBu(i,j-1) * g_vort(fx,st,i,j-1,k)) * g_xy(fx,st,i,j-1,k))) * fx%G%IareaT(i,j)
  endif
  kappa = -st%amp * (fx%G%areaT(i,j) * fx%US%L_to_m**2) * fx%G%mask2dT(i,j)
  Txx = kappa * (-vs + sum_sq)
  Tyy = kappa * (vs + sum_sq)
end subroutine expect_txx

!> The expected off-diagonal stress at a corner point in m2 s-2, for the trace mode ztype
real function expect_txy(fx, st, i, j, k, ztype)
  type(test_fixture_type), intent(in) :: fx    !< The model setup
  type(zb_state),          intent(in) :: st    !< The state
  integer,                 intent(in) :: i     !< The i-index of the corner point
  integer,                 intent(in) :: j     !< The j-index of the corner point
  integer,                 intent(in) :: k     !< The layer index
  integer,                 intent(in) :: ztype !< ZB_TRACE_MODE [nondim]
  real :: sh_xx_q, kappa ! The tension at the corner [s-1] and the scale factor [m2]

  expect_txy = 0.0
  if (ztype /= 2) then
    sh_xx_q = 0.25 * ((g_xx(fx,st,i+1,j+1,k) + g_xx(fx,st,i,j,k)) + (g_xx(fx,st,i+1,j,k) + g_xx(fx,st,i,j+1,k)))
    kappa = -st%amp * (fx%G%areaBu(i,j) * fx%US%L_to_m**2) * fx%G%mask2dBu(i,j)
    expect_txy = kappa * (g_vort(fx,st,i,j,k) * sh_xx_q)
  endif
end function expect_txy

!> Set up a test: open its parameters, initialize the closure and allocate the state
subroutine zb_setup(fx, st, name, lines)
  type(test_fixture_type), target, intent(inout) :: fx   !< The model setup
  type(zb_state),          intent(inout) :: st   !< The state, which is allocated here
  character(len=*),        intent(in)    :: name !< The name of the test, used for its parameter file
  character(len=*),        intent(in)    :: lines(:) !< Lines of MOM_input text for the test
  integer :: isd, ied, jsd, jed, IsdB, IedB, JsdB, JedB, nz, i, j

  call test_fixture_init(fx, name, [ character(len=60) :: 'USE_ZB2020 = True', lines ])
  call ZB2020_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, st%CS, st%use_zb)
  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed
  IsdB = fx%G%IsdB ; IedB = fx%G%IedB ; JsdB = fx%G%JsdB ; JedB = fx%G%JedB ; nz = fx%GV%ke
  if (allocated(st%u)) deallocate(st%u, st%v, st%h, st%diffu, st%diffv, st%sxx, st%sxy, st%vort, st%hq, &
                                  st%dx2h, st%dy2h, st%dx2q, st%dy2q)
  allocate(st%u(IsdB:IedB,jsd:jed,nz), source=0.0)
  allocate(st%v(isd:ied,JsdB:JedB,nz), source=0.0)
  allocate(st%h(isd:ied,jsd:jed,nz), source=h_m*fx%GV%m_to_H)
  allocate(st%diffu(IsdB:IedB,jsd:jed,nz), source=0.0)
  allocate(st%diffv(isd:ied,JsdB:JedB,nz), source=0.0)
  allocate(st%sxx(isd:ied,jsd:jed,nz), source=0.0)
  allocate(st%sxy(IsdB:IedB,JsdB:JedB,nz), source=0.0)
  allocate(st%vort(IsdB:IedB,JsdB:JedB,nz), source=0.0)
  allocate(st%hq(IsdB:IedB,JsdB:JedB,nz), source=h_m*fx%GV%m_to_H)
  allocate(st%dx2h(isd:ied,jsd:jed), st%dy2h(isd:ied,jsd:jed))
  allocate(st%dx2q(IsdB:IedB,JsdB:JedB), st%dy2q(IsdB:IedB,JsdB:JedB))
  do j=jsd,jed ; do i=isd,ied
    st%dx2h(i,j) = fx%G%dxT(i,j)**2 ; st%dy2h(i,j) = fx%G%dyT(i,j)**2
  enddo ; enddo
  do j=JsdB,JedB ; do i=IsdB,IedB
    st%dx2q(i,j) = fx%G%dxBu(i,j)**2 ; st%dy2q(i,j) = fx%G%dyBu(i,j)**2
  enddo ; enddo
  st%amp = 1.0 ; st%gscale = 1.0
end subroutine zb_setup

!> Release the closure and the fixture
subroutine zb_finish(fx, st)
  type(test_fixture_type), intent(inout) :: fx !< The model setup
  type(zb_state),          intent(inout) :: st !< The state
  type(zb_state) :: blank ! A state with nothing allocated, which is copied over the state to release it

  call ZB2020_end(st%CS)
  call test_fixture_end(fx)
  ! The control structure is initialized afresh by the next test, which a group pass in it does not allow
  st = blank
end subroutine zb_finish

!> Set the gradients and thicknesses of all of the layers from the functions of the test, in the internal units,
!! at all points including the halos, without any masking
subroutine fill_fields(fx, st, smooth_h)
  type(test_fixture_type), intent(in)    :: fx !< The model setup
  type(zb_state),          intent(inout) :: st !< The state
  logical,                 intent(in)    :: smooth_h !< If true, the thicknesses vary in space
  integer :: i, j, k

  do k=1,fx%GV%ke
    do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
      st%sxx(i,j,k) = f_xx(fx, st, i, j, k) * fx%US%T_to_s
      if (smooth_h) st%h(i,j,k) = f_h(fx, i, j) * fx%GV%m_to_H
    enddo ; enddo
    do j=fx%G%JsdB,fx%G%JedB ; do i=fx%G%IsdB,fx%G%IedB
      st%sxy(i,j,k) = f_xy(fx, st, i, j, k) * fx%US%T_to_s
      st%vort(i,j,k) = f_vort(fx, st, i, j, k) * fx%US%T_to_s
      if (smooth_h) st%hq(i,j,k) = f_hq(fx, i, j) * fx%GV%m_to_H
    enddo ; enddo
  enddo
end subroutine fill_fields

!> Copy the gradients to the closure and apply it, adding to the accelerations
subroutine zb_run(fx, st)
  type(test_fixture_type), intent(inout) :: fx !< The model setup
  type(zb_state),          intent(inout) :: st !< The state
  integer :: k

  do k=1,fx%GV%ke
    call ZB2020_copy_gradient_and_thickness(st%sxx(:,:,k), st%sxy(:,:,k), st%vort(:,:,k), st%hq(:,:,k), &
                                            fx%G, fx%GV, st%CS, k)
  enddo
  call ZB2020_lateral_stress(st%u, st%v, st%h, st%diffu, st%diffv, fx%G, fx%GV, st%CS, &
                             st%dx2h, st%dy2h, st%dx2q, st%dy2q)
end subroutine zb_run

!> The largest difference between the stress at tracer points of the closure and the expected stress, in m2 s-2, and
!! the largest expected value, over the rows j1 to j2 of the domain (counting the southern row as 1)
subroutine cmp_stress_h(fx, st, ztype, zcons, j1, j2, err, scale)
  type(test_fixture_type), intent(in)  :: fx    !< The model setup
  type(zb_state),          intent(in)  :: st    !< The state with the result
  integer,                 intent(in)  :: ztype !< ZB_TRACE_MODE [nondim]
  integer,                 intent(in)  :: zcons !< ZB_SCHEME [nondim]
  integer,                 intent(in)  :: j1    !< The first row to compare
  integer,                 intent(in)  :: j2    !< The last row to compare
  real,                    intent(out) :: err   !< The largest difference of Txx or Tyy [m2 s-2]
  real,                    intent(out) :: scale !< The largest expected Txx or Tyy [m2 s-2]
  real :: Txx, Tyy ! The expected stress [m2 s-2]
  integer :: i, j, k

  err = 0.0 ; scale = 0.0
  do k=1,fx%GV%ke ; do j=fx%G%jsc+j1-1,fx%G%jsc+j2-1 ; do i=fx%G%isc,fx%G%iec
    call expect_txx(fx, st, i, j, k, ztype, zcons, Txx, Tyy)
    err = max(err, abs(st%CS%Txx(i,j,k) * fx%US%L_T_to_m_s**2 - Txx), abs(st%CS%Tyy(i,j,k) * fx%US%L_T_to_m_s**2 - Tyy))
    scale = max(scale, abs(Txx), abs(Tyy))
  enddo ; enddo ; enddo
end subroutine cmp_stress_h

!> The largest difference between the off-diagonal stress of the closure and the expected stress, in m2 s-2, and the
!! largest expected value, over all of the corner points of the domain
subroutine cmp_stress_q(fx, st, ztype, err, scale)
  type(test_fixture_type), intent(in)  :: fx    !< The model setup
  type(zb_state),          intent(in)  :: st    !< The state with the result
  integer,                 intent(in)  :: ztype !< ZB_TRACE_MODE [nondim]
  real,                    intent(out) :: err   !< The largest difference of Txy [m2 s-2]
  real,                    intent(out) :: scale !< The largest expected Txy [m2 s-2]
  real :: Txy ! The expected stress [m2 s-2]
  integer :: i, j, k

  err = 0.0 ; scale = 0.0
  do k=1,fx%GV%ke ; do j=fx%G%JscB,fx%G%JecB ; do i=fx%G%IscB,fx%G%IecB
    Txy = expect_txy(fx, st, i, j, k, ztype)
    err = max(err, abs(st%CS%Txy(i,j,k) * fx%US%L_T_to_m_s**2 - Txy))
    scale = max(scale, abs(Txy))
  enddo ; enddo ; enddo
end subroutine cmp_stress_q

! ----------------------------------------------------------------------------------------------------------------
!  Tests
! ----------------------------------------------------------------------------------------------------------------

!> The closure is only used if USE_ZB2020 is true, and the default is not to use it
subroutine test_init(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(zb_state) :: st

  call test_fixture_init(fx, "zb_off", [ character(len=60) :: 'USE_ZB2020 = False' ])
  call ZB2020_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, st%CS, st%use_zb)
  call check(error, st%use_zb, .false., more="the closure is off when USE_ZB2020 is false")
  call check(error, allocated(st%CS%Txx), .false., more="nothing is allocated when the closure is off")
  call test_fixture_end(fx)
  call test_fixture_init(fx, "zb_default", [ character(len=60) :: 'DEBUG = False' ])
  call ZB2020_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, st%CS, st%use_zb)
  call check(error, st%use_zb, .false., more="the closure is off by default")
  call test_fixture_end(fx)
  call zb_setup(fx, st, "zb_on", [ character(len=60) :: 'ZB_SCALING = 2.5' ])
  call check(error, st%use_zb, .true., more="the closure is on when USE_ZB2020 is true")
  call check(error, allocated(st%CS%Txx) .and. allocated(st%CS%Txy) .and. allocated(st%CS%sh_xx) .and. &
             allocated(st%CS%kappa_h), .true., more="the arrays are allocated when the closure is on")
  call check(error, allocated(st%CS%c_diss) .or. allocated(st%CS%maskw_h), .false., &
             more="no attenuation or filter arrays without Klower or filters")
  call check_real(error, st%CS%kappa_h(fx%G%isc,fx%G%jsc+1) * fx%US%L_to_m**2, -2.5 * (cell_m**2), thr=1.0e-3, &
                  more="kappa is minus the scaling times the area")
  call check_real(error, st%CS%kappa_h(fx%G%isc,fx%G%jsc-1), 0.0, thr=0.0, more="kappa is zero in the land halo")
  call check_real(error, st%CS%kappa_q(fx%G%isc,fx%G%jsc-1), 0.0, thr=0.0, more="kappa is zero on the wall")
  call zb_finish(fx, st)
end subroutine test_init

!> The gradients that are copied to the closure are masked by land, and the thicknesses are copied
subroutine test_copy(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(zb_state) :: st
  real :: err_xx, err_xy, err_vort, err_hq ! The largest differences from the masked gradients [s-1] and [m]
  integer :: i, j, k, n_masked

  call zb_setup(fx, st, "zb_copy", [ character(len=60) :: 'ZB_SCALING = 1.0' ])
  st%kind = 2
  call fill_fields(fx, st, .true.)
  call zb_run(fx, st)
  err_xx = 0.0 ; err_xy = 0.0 ; err_vort = 0.0 ; err_hq = 0.0 ; n_masked = 0
  do k=1,fx%GV%ke
    do j=fx%G%JscB-1,fx%G%jec+2 ; do i=fx%G%IscB-1,fx%G%iec+2
      err_xx = max(err_xx, abs(st%CS%sh_xx(i,j,k) * fx%US%s_to_T - g_xx(fx, st, i, j, k)))
      if (fx%G%mask2dT(i,j) == 0.0) n_masked = n_masked + 1
    enddo ; enddo
    do j=fx%G%jsc-2,fx%G%JecB+1 ; do i=fx%G%isc-2,fx%G%IecB+1
      err_xy = max(err_xy, abs(st%CS%sh_xy(i,j,k) * fx%US%s_to_T - g_xy(fx, st, i, j, k)))
      err_vort = max(err_vort, abs(st%CS%vort_xy(i,j,k) * fx%US%s_to_T - g_vort(fx, st, i, j, k)))
    enddo ; enddo
    do j=fx%G%jsc-1,fx%G%JecB ; do i=fx%G%isc-1,fx%G%IecB
      err_hq = max(err_hq, abs(st%CS%hq(i,j,k) * fx%GV%H_to_m - f_hq(fx, i, j)))
    enddo ; enddo
  enddo
  call check_real(error, err_xx, 0.0, thr=1.0e-18, more="the tension is the masked input")
  call check_real(error, err_xy, 0.0, thr=1.0e-18, more="the shearing strain is the masked input")
  call check_real(error, err_vort, 0.0, thr=1.0e-18, more="the vorticity is the masked input")
  call check_real(error, err_hq, 0.0, thr=1.0e-9, more="the thickness at corners is the input")
  call check(error, n_masked > 0, .true., more="some of the copied points are land, so the masking was tested")
  call check_real(error, st%CS%sh_xx(fx%G%isc,fx%G%jsc-1,1), 0.0, thr=0.0, more="no tension in the land halo")
  call check(error, abs(f_xx(fx, st, fx%G%isc, fx%G%jsc-1, 1)) > 0.0, .true., &
      more="the input in the land halo is not zero")
  call zb_finish(fx, st)
end subroutine test_copy

!> Zero gradients (which a uniform flow and a flow at rest have) give zero stress and no change of the acceleration
subroutine test_zero(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(zb_state) :: st

  call zb_setup(fx, st, "zb_zero", [ character(len=60) :: 'ZB_SCALING = 1.0' ])
  st%kind = 1 ; st%a = 0.0 ; st%b = 0.0 ; st%c = 0.0
  call fill_fields(fx, st, .true.)
  st%diffu(:,:,:) = 3.0e-4 * (1.0 / fx%US%L_T2_to_m_s2) ; st%diffv(:,:,:) = -2.0e-4 * (1.0 / fx%US%L_T2_to_m_s2)
  call zb_run(fx, st)
  call check_real(error, maxval(abs(st%CS%Txx)) + maxval(abs(st%CS%Tyy)) + maxval(abs(st%CS%Txy)), 0.0, thr=0.0, &
                  more="the stress is zero")
  call check_real(error, maxval(abs(st%diffu * fx%US%L_T2_to_m_s2 - 3.0e-4)), 0.0, thr=1.0e-18, &
                  more="the zonal acceleration is not changed")
  call check_real(error, maxval(abs(st%diffv * fx%US%L_T2_to_m_s2 + 2.0e-4)), 0.0, thr=1.0e-18, &
                  more="the meridional acceleration is not changed")
  call zb_finish(fx, st)
end subroutine test_zero

!> Uniform gradients give the stress that the documentation of the module gives, and the divergence only where the
!! walls cut off the stress
subroutine test_uniform(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(zb_state) :: st
  ! The uniform tension, shearing strain and vorticity of each case [s-1], and the trace mode and scheme
  integer, parameter :: ncase = 8
  real, parameter :: a(ncase) = [1.0e-5, 1.0e-5, 1.0e-5, 1.0e-5, 0.0, 0.0, 0.7e-5, 1.2e-5]
  real, parameter :: b(ncase) = [-0.7e-5, -0.7e-5, -0.7e-5, -0.7e-5, 0.0, 0.0, 0.9e-5, 0.0]
  real, parameter :: c(ncase) = [2.0e-5, 2.0e-5, 2.0e-5, 2.0e-5, 3.0e-5, 3.0e-5, 0.0, -1.5e-5]
  integer, parameter :: ztype(ncase) = [0, 1, 2, 0, 0, 1, 0, 0]
  integer, parameter :: zcons(ncase) = [1, 1, 1, 0, 1, 1, 1, 0]
  real :: kap, vs, ss, Txx, Tyy, Txy, dxm, err, scale ! The value of kappa [m2], the product and the half sum of
                   ! squares of the gradients [s-2], the expected stress [m2 s-2], the grid spacing [m], and the
                   ! error and size of accelerations [m s-2]
  integer :: ic, i, j, k

  dxm = cell_m
  do ic=1,ncase
    call zb_setup(fx, st, "zb_uniform"//int_str(ic), [ character(len=60) :: 'ZB_SCALING = 1.3', &
                  'ZB_TRACE_MODE = '//int_str(ztype(ic)), 'ZB_SCHEME = '//int_str(zcons(ic)) ])
    st%kind = 1 ; st%a = a(ic) ; st%b = b(ic) ; st%c = c(ic) ; st%amp = 1.3
    call fill_fields(fx, st, .false.)
    call zb_run(fx, st)
    ! In the rows that are not next to the walls, the stress is that of the documentation of the module
    kap = -1.3 * dxm**2
    vs = c(ic) * b(ic) ; ss = 0.5 * (c(ic)**2 + b(ic)**2 + a(ic)**2)
    if (ztype(ic) == 1) ss = 0.0
    if (ztype(ic) == 2) vs = 0.0
    Txx = kap * (-vs + ss) ; Tyy = kap * (vs + ss) ; Txy = kap * c(ic) * a(ic)
    if (ztype(ic) == 2) Txy = 0.0
    err = 0.0 ; scale = abs(Txx) + abs(Tyy) + abs(Txy)
    do k=1,fx%GV%ke ; do j=fx%G%jsc+1,fx%G%jec-1 ; do i=fx%G%isc,fx%G%iec
      err = max(err, abs(st%CS%Txx(i,j,k) * fx%US%L_T_to_m_s**2 - Txx * layer_factor(k)**2), &
                     abs(st%CS%Tyy(i,j,k) * fx%US%L_T_to_m_s**2 - Tyy * layer_factor(k)**2))
    enddo ; enddo ; enddo
    call check_real(error, err, 0.0, thr=1.0e-12*scale*layer_factor(fx%GV%ke)**2, &
                    more="case "//int_str(ic)//": the diagonal stress is kappa (-vort sh_xy + (...)/2)")
    err = 0.0
    do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec-1 ; do i=fx%G%IscB,fx%G%IecB
      err = max(err, abs(st%CS%Txy(i,j,k) * fx%US%L_T_to_m_s**2 - Txy * layer_factor(k)**2))
    enddo ; enddo ; enddo
    call check_real(error, err, 0.0, thr=1.0e-12*scale*layer_factor(fx%GV%ke)**2, &
                    more="case "//int_str(ic)//": the off-diagonal stress is kappa vort sh_xx")
    call check_real(error, abs(st%CS%Txy(fx%G%isc,fx%G%jsc-1,1)) + abs(st%CS%Txy(fx%G%isc,fx%G%jec,1)), 0.0, &
                    thr=0.0, more="case "//int_str(ic)//": no off-diagonal stress on the walls")
    ! The divergence of a uniform stress is zero, except where the wall cuts off the stress at one side of the point
    err = 0.0
    do k=1,fx%GV%ke
      do j=fx%G%jsc+1,fx%G%jec-1 ; do i=fx%G%IscB,fx%G%IecB
        err = max(err, abs(st%diffu(i,j,k)) * fx%US%L_T2_to_m_s2)
      enddo ; enddo
      do j=fx%G%jsc+1,fx%G%jec-2 ; do i=fx%G%isc,fx%G%iec
        err = max(err, abs(st%diffv(i,j,k)) * fx%US%L_T2_to_m_s2)
      enddo ; enddo
    enddo
    call check_real(error, err, 0.0, thr=1.0e-14, more="case "//int_str(ic)//": no divergence of a uniform stress")
    ! Next to the walls the stress has the value of the interior at one side and none at the other
    k = 2
    err = 0.0 ; scale = 0.0
    do i=fx%G%IscB,fx%G%IecB
      err = max(err, abs(st%diffu(i,fx%G%jsc,k) * fx%US%L_T2_to_m_s2 - (Txy * layer_factor(k)**2) / dxm), &
                     abs(st%diffu(i,fx%G%jec,k) * fx%US%L_T2_to_m_s2 + (Txy * layer_factor(k)**2) / dxm))
    enddo
    scale = abs(Txy) / dxm
    call check_real(error, err, 0.0, thr=1.0e-10*scale+1.0e-16, &
                    more="case "//int_str(ic)//": the divergence next to the walls is minus or plus Txy over dx")
    if (ztype(ic) /= 2 .and. a(ic)*c(ic) /= 0.0) call check(error, scale > 1.0e-7, .true., &
                    more="case "//int_str(ic)//": there is a divergence at the walls to check")
    call zb_finish(fx, st)
  enddo
end subroutine test_uniform

!> The stress of smooth gradients, for each trace mode and scheme, with the thickness and the rows next to walls
subroutine test_stress_forms(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(zb_state) :: st
  integer, parameter :: ncase = 6
  integer, parameter :: ztype(ncase) = [0, 0, 1, 1, 2, 2]
  integer, parameter :: zcons(ncase) = [0, 1, 0, 1, 0, 1]
  real :: err, scale, err0, scale0, diff_schemes ! The error and size of the stress [m2 s-2], and the largest
                   ! difference between the stress of the two schemes [m2 s-2]
  real :: T0xx, T0yy, T1xx, T1yy ! The expected stress for the two schemes [m2 s-2]
  integer :: ic, i, j, k

  do ic=1,ncase
    call zb_setup(fx, st, "zb_forms"//int_str(ic), [ character(len=60) :: 'ZB_SCALING = 0.8', &
                  'ZB_TRACE_MODE = '//int_str(ztype(ic)), 'ZB_SCHEME = '//int_str(zcons(ic)) ])
    st%kind = 2 ; st%amp = 0.8
    call fill_fields(fx, st, .true.)
    call zb_run(fx, st)
    call cmp_stress_h(fx, st, ztype(ic), zcons(ic), 1, n_j(fx), err, scale)
    call check_real(error, err, 0.0, thr=1.0e-12*scale, more="case "//int_str(ic)//": diagonal stress")
    call check(error, scale > 1.0e-3, .true., more="case "//int_str(ic)//": there is stress to check")
    call cmp_stress_q(fx, st, ztype(ic), err0, scale0)
    call check_real(error, err0, 0.0, thr=1.0e-12*max(scale0, scale), &
        more="case "//int_str(ic)//": off-diagonal stress")
    if (ztype(ic) == 2) then
      call check_real(error, scale0, 0.0, thr=0.0, more="case "//int_str(ic)//": trace-only has no Txy")
      call check_real(error, maxval(abs(st%CS%Txx - st%CS%Tyy)), 0.0, thr=0.0, &
                      more="case "//int_str(ic)//": trace-only has Txx = Tyy")
    endif
    ! The two schemes differ in the product of the vorticity and shearing strain, so the stress differs by it
    if (zcons(ic) == 1 .and. ztype(ic) /= 2) then
      diff_schemes = 0.0
      do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
        call expect_txx(fx, st, i, j, k, ztype(ic), 0, T0xx, T0yy)
        call expect_txx(fx, st, i, j, k, ztype(ic), 1, T1xx, T1yy)
        diff_schemes = max(diff_schemes, abs(T0xx - T1xx))
      enddo ; enddo ; enddo
      call check(error, diff_schemes > 1.0e-9*scale, .true., more="case "//int_str(ic)//": the schemes differ")
    endif
    call zb_finish(fx, st)
  enddo
end subroutine test_stress_forms

!> The stress is linear in ZB_SCALING and quadratic in the gradients, and so is the acceleration
subroutine test_scaling(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(zb_state) :: st
  real, allocatable :: u1(:,:,:), v1(:,:,:), t1(:,:,:), t2(:,:,:), t3(:,:,:) ! The acceleration and stress of the
                   ! reference case [m s-2], [m2 s-2]
  real :: err, scale ! The error and size of the acceleration [m s-2]
  character(len=40) :: lab ! A label for failures
  integer :: ic

  do ic=1,3
    call zb_setup(fx, st, "zb_scaling"//int_str(ic), [ character(len=60) :: &
                  'ZB_SCALING = '//real_str(merge(2.5, 1.0, ic == 2))])
    st%kind = 2 ; st%amp = merge(2.5, 1.0, ic == 2)
    st%gscale = merge(3.0, 1.0, ic == 3)
    call fill_fields(fx, st, .true.)
    call zb_run(fx, st)
    if (ic == 1) then
      u1 = st%diffu * fx%US%L_T2_to_m_s2 ; v1 = st%diffv * fx%US%L_T2_to_m_s2
      t1 = st%CS%Txx * fx%US%L_T_to_m_s**2 ; t2 = st%CS%Tyy * fx%US%L_T_to_m_s**2 ; t3 = st%CS%Txy * fx%US%L_T_to_m_s**2
      call check(error, maxval(abs(u1)) > 1.0e-7, .true., more="there is an acceleration to scale")
    else
      scale = merge(2.5, 9.0, ic == 2)
      lab = "gradients 3 times give 9 times"
      if (ic == 2) lab = "ZB_SCALING 2.5 gives 2.5 times"
      err = maxval(abs(st%diffu * fx%US%L_T2_to_m_s2 - scale * u1)) + &
          maxval(abs(st%diffv * fx%US%L_T2_to_m_s2 - scale * v1))
      call check_real(error, err, 0.0, thr=1.0e-12*scale*maxval(abs(u1)), &
                      more=trim(lab)//" the acceleration")
      err = maxval(abs(st%CS%Txx * fx%US%L_T_to_m_s**2 - scale * t1)) + &
          maxval(abs(st%CS%Tyy * fx%US%L_T_to_m_s**2 - scale * t2)) &
          + maxval(abs(st%CS%Txy * fx%US%L_T_to_m_s**2 - scale * t3))
      call check_real(error, err, 0.0, thr=1.0e-12*scale*maxval(abs(t1)), &
                      more=trim(lab)//" the stress")
    endif
    call zb_finish(fx, st)
  enddo
end subroutine test_scaling

!> The acceleration is the divergence of the thickness-weighted stress, divided by the thickness, which is added to
!! the existing acceleration, with and without the Klower attenuation
subroutine test_divergence(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(zb_state) :: st
  real, allocatable :: fu(:,:,:), fv(:,:,:) ! The expected accelerations [m s-2]
  real :: err, scale, hu, hv, cc1, cc2, Mxx1, Mxx0, Mxy1, Mxy0, Myy1, Myy0 ! The error and size of the acceleration
                   ! [m s-2], the thicknesses at u and v-points [m], the attenuation [nondim] and the thickness
                   ! weighted stress at the faces of a cell [m3 s-2]
  integer :: ic, i, j, k

  do ic=1,2
    call zb_setup(fx, st, "zb_div"//int_str(ic), [ character(len=60) :: 'ZB_SCALING = 1.0', &
                  'ZB_KLOWER_R_DISS = '//merge("1.0 ", "-1.0", ic == 2), 'ZB_KLOWER_SHEAR = 1' ])
    st%kind = 2
    call fill_fields(fx, st, .true.)
    st%diffu(:,:,:) = 1.0e-5 * (1.0 / fx%US%L_T2_to_m_s2) ; st%diffv(:,:,:) = -1.0e-5 * (1.0 / fx%US%L_T2_to_m_s2)
    call zb_run(fx, st)
    allocate(fu(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,fx%GV%ke), source=0.0)
    allocate(fv(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,fx%GV%ke), source=0.0)
    ! The thickness-weighted stress at the faces, M = T h (times the attenuation), in m3 s-2 with the
    ! factor of the grid spacing taken out, as dx = dy = L and the metric terms cancel.
    do k=1,fx%GV%ke
      do j=fx%G%jsc,fx%G%jec ; do i=fx%G%IscB,fx%G%IecB
        hu = 0.5 * (fx%G%mask2dT(i,j)*f_h(fx,i,j) + fx%G%mask2dT(i+1,j)*f_h(fx,i+1,j))
        cc1 = 1.0 ; cc2 = 1.0
        if (ic == 2) then ; cc1 = st%CS%c_diss(i+1,j,k) ; cc2 = st%CS%c_diss(i,j,k) ; endif
        Mxx1 = ((st%CS%Txx(i+1,j,k) * cc1) * f_h(fx,i+1,j)) * fx%US%L_T_to_m_s**2
        Mxx0 = ((st%CS%Txx(i,j,k) * cc2) * f_h(fx,i,j)) * fx%US%L_T_to_m_s**2
        Mxy1 = (st%CS%Txy(i,j,k) * f_hq(fx,i,j)) * fx%US%L_T_to_m_s**2
        Mxy0 = (st%CS%Txy(i,j-1,k) * f_hq(fx,i,j-1)) * fx%US%L_T_to_m_s**2
        if (ic == 2) then
          Mxy1 = Mxy1 * (0.25 * ((st%CS%c_diss(i,j,k) + st%CS%c_diss(i+1,j+1,k)) + &
                                 (st%CS%c_diss(i,j+1,k) + st%CS%c_diss(i+1,j,k))))
          Mxy0 = Mxy0 * (0.25 * ((st%CS%c_diss(i,j-1,k) + st%CS%c_diss(i+1,j,k)) + &
                                 (st%CS%c_diss(i,j,k) + st%CS%c_diss(i+1,j-1,k))))
        endif
        fu(i,j,k) = 1.0e-5 + ((Mxx1 - Mxx0) + (Mxy1 - Mxy0)) / (cell_m * hu)
      enddo ; enddo
      do j=fx%G%JscB,fx%G%JecB ; do i=fx%G%isc,fx%G%iec
        hv = 0.5 * (fx%G%mask2dT(i,j)*f_h(fx,i,j) + fx%G%mask2dT(i,j+1)*f_h(fx,i,j+1))
        cc1 = 1.0 ; cc2 = 1.0
        if (ic == 2) then ; cc1 = st%CS%c_diss(i,j+1,k) ; cc2 = st%CS%c_diss(i,j,k) ; endif
        Myy1 = ((st%CS%Tyy(i,j+1,k) * cc1) * f_h(fx,i,j+1)) * fx%US%L_T_to_m_s**2
        Myy0 = ((st%CS%Tyy(i,j,k) * cc2) * f_h(fx,i,j)) * fx%US%L_T_to_m_s**2
        Mxy1 = (st%CS%Txy(i,j,k) * f_hq(fx,i,j)) * fx%US%L_T_to_m_s**2
        Mxy0 = (st%CS%Txy(i-1,j,k) * f_hq(fx,i-1,j)) * fx%US%L_T_to_m_s**2
        if (ic == 2) then
          Mxy1 = Mxy1 * (0.25 * ((st%CS%c_diss(i,j,k) + st%CS%c_diss(i+1,j+1,k)) + &
                                 (st%CS%c_diss(i,j+1,k) + st%CS%c_diss(i+1,j,k))))
          Mxy0 = Mxy0 * (0.25 * ((st%CS%c_diss(i-1,j,k) + st%CS%c_diss(i,j+1,k)) + &
                                 (st%CS%c_diss(i-1,j+1,k) + st%CS%c_diss(i,j,k))))
        endif
        fv(i,j,k) = -1.0e-5 + ((Myy1 - Myy0) + (Mxy1 - Mxy0)) / (cell_m * hv)
      enddo ; enddo
    enddo
    err = 0.0 ; scale = 0.0
    do k=1,fx%GV%ke
      do j=fx%G%jsc,fx%G%jec ; do i=fx%G%IscB,fx%G%IecB
        err = max(err, abs(st%diffu(i,j,k) * fx%US%L_T2_to_m_s2 - fu(i,j,k)))
        scale = max(scale, abs(fu(i,j,k) - 1.0e-5))
      enddo ; enddo
    enddo
    call check_real(error, err, 0.0, thr=1.0e-9*scale, more="case "//int_str(ic)//": zonal acceleration")
    call check(error, scale > 1.0e-8, .true., more="case "//int_str(ic)//": there is a zonal acceleration to check")
    err = 0.0 ; scale = 0.0
    do k=1,fx%GV%ke
      do j=fx%G%JscB+1,fx%G%JecB-1 ; do i=fx%G%isc,fx%G%iec
        err = max(err, abs(st%diffv(i,j,k) * fx%US%L_T2_to_m_s2 - fv(i,j,k)))
        scale = max(scale, abs(fv(i,j,k) + 1.0e-5))
      enddo ; enddo
    enddo
    call check_real(error, err, 0.0, thr=1.0e-9*scale, more="case "//int_str(ic)//": meridional acceleration")
    call check(error, scale > 1.0e-8, .true., &
        more="case "//int_str(ic)//": there is a meridional acceleration to check")
    ! The meridional velocity points on the walls have no area and are not changed
    call check_real(error, maxval(abs(st%diffv(fx%G%isc:fx%G%iec,fx%G%JscB,:) * fx%US%L_T2_to_m_s2 + 1.0e-5)) + &
                    maxval(abs(st%diffv(fx%G%isc:fx%G%iec,fx%G%JecB,:) * fx%US%L_T2_to_m_s2 + 1.0e-5)), 0.0, &
                    thr=1.0e-18, more="case "//int_str(ic)//": the acceleration is not changed on the walls")
    deallocate(fu, fv)
    call zb_finish(fx, st)
  enddo
end subroutine test_divergence

!> The attenuation 1 / (1 + shear / (f R_diss)), with the two forms of the shear
subroutine test_klower(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(zb_state) :: st
  integer, parameter :: ncase = 4
  real, parameter :: rdiss(ncase) = [1.0, 1.0, 0.5, -1.0]
  integer, parameter :: kshear(ncase) = [0, 1, 1, 1]
  real :: f, shear, expected, err, cmin, cmax ! The Coriolis parameter [s-1], the shear [s-1], the expected
                   ! attenuation and its error, and the smallest and largest attenuation [nondim]
  integer :: ic, i, j, k

  do ic=1,ncase
    call zb_setup(fx, st, "zb_klower"//int_str(ic), [ character(len=60) :: 'ZB_SCALING = 1.0', &
                  'ZB_KLOWER_R_DISS = '//real_str(rdiss(ic)), 'ZB_KLOWER_SHEAR = '//int_str(kshear(ic)) ])
    call check(error, allocated(st%CS%c_diss), rdiss(ic) > 0.0, more="case "//int_str(ic)//": c_diss is allocated")
    st%kind = 2
    call fill_fields(fx, st, .true.)
    call zb_run(fx, st)
    if (rdiss(ic) > 0.0) then
      err = 0.0 ; cmin = 1.0 ; cmax = 0.0
      do k=1,fx%GV%ke ; do j=fx%G%jsc-1,fx%G%jec+1 ; do i=fx%G%isc-1,fx%G%iec+1
        f = abs(0.25 * ((fx%G%CoriolisBu(i,j) + fx%G%CoriolisBu(i-1,j-1)) + &
                        (fx%G%CoriolisBu(i-1,j) + fx%G%CoriolisBu(i,j-1)))) * fx%US%s_to_T
        shear = g_xx(fx, st, i, j, k)**2 + 0.25 * (((g_xy(fx,st,i-1,j-1,k)**2 + g_xy(fx,st,i,j,k)**2) + &
                                                    (g_xy(fx,st,i-1,j,k)**2 + g_xy(fx,st,i,j-1,k)**2)))
        if (kshear(ic) == 1) shear = shear + 0.25 * (((g_vort(fx,st,i-1,j-1,k)**2 + g_vort(fx,st,i,j,k)**2) + &
                                                      (g_vort(fx,st,i-1,j,k)**2 + g_vort(fx,st,i,j-1,k)**2)))
        expected = 1.0 / (1.0 + sqrt(shear) / (f * rdiss(ic)))
        err = max(err, abs(st%CS%c_diss(i,j,k) - expected))
        if ((j >= fx%G%jsc) .and. (j <= fx%G%jec)) then
          cmin = min(cmin, st%CS%c_diss(i,j,k)) ; cmax = max(cmax, st%CS%c_diss(i,j,k))
        endif
      enddo ; enddo ; enddo
      call check_real(error, err, 0.0, thr=1.0e-12, more="case "//int_str(ic)//": c_diss is 1 / (1 + shear / (f R))")
      call check(error, cmax < 1.0 .and. cmin > 0.0 .and. cmax - cmin > 1.0e-3, .true., &
                 more="case "//int_str(ic)//": the attenuation is between 0 and 1 and varies")
    endif
    call zb_finish(fx, st)
  enddo
end subroutine test_klower

!> One or more passes of the box filter, whose kernel is [1 2 1] x [1 2 1] / 16, multiply a mode of the form
!! cos(2 pi n i / ni) cos(m pi (j + 1/2) / nj) by cos(pi n / ni)**2 cos(m pi / (2 nj))**2 each time, whichever direction
!! is filtered first.  A land point is set to zero, and the number of iterations and the halo are updated.
subroutine test_filter3d(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(zb_state) :: st
  real, allocatable :: x(:,:,:), maskw(:,:) ! The field to filter [nondim] and the mask divided by 16 [nondim]
  real :: fac, err, expected, xi, yj ! The factor of one pass, the error and the expected value [nondim], phases
  integer, parameter :: nn_c(6) = [1, 2, 1, 3, 0, 1] !< The zonal wave numbers of the cases [nondim]
  integer, parameter :: mm_c(6) = [1, 1, 2, 0, 3, 1] !< The meridional mode numbers of the cases [nondim]
  integer, parameter :: halo_c(6) = [3, 3, 3, 2, 3, 1] !< The halo that is available in each case [nondim]
  integer, parameter :: rem_c(6) = [2, 1, 3, 2, 1, 3] !< The number of iterations that are asked for [nondim]
  integer :: icase, i, j, k, nn, mm, cur_halo, remaining, ncase_halo
  logical :: dir

  call zb_setup(fx, st, "zb_filter3d", [ character(len=60) :: 'ZB_SCALING = 1.0' ])
  allocate(x(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,fx%GV%ke), maskw(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed))
  maskw(:,:) = 1.0 / 16.0
  ! The case is the zonal wave number, the meridional mode number, the direction of the first pass, the available halo
  ! and the number of iterations that are asked for
  do icase=1,6
    nn = nn_c(icase) ; mm = mm_c(icase) ; dir = (mod(icase, 2) == 0)
    cur_halo = halo_c(icase) ; remaining = rem_c(icase)
    ncase_halo = min(cur_halo, remaining)
    do k=1,fx%GV%ke ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
      xi = 2.0*pi*real(nn*(i - fx%G%isc)) / real(n_i(fx))
      yj = pi*real(mm)*(real(j - fx%G%jsc) + 0.5) / real(n_j(fx))
      x(i,j,k) = cos(xi) * cos(yj) * real(k)
    enddo ; enddo ; enddo
    call filter_3D(x, maskw, fx%G%isd, fx%G%ied, fx%G%jsd, fx%G%jed, fx%G%isc, fx%G%iec, fx%G%jsc, fx%G%jec, &
                   fx%GV%ke, cur_halo, remaining, dir)
    fac = (cos(pi*real(nn)/real(n_i(fx))) * cos(0.5*pi*real(mm)/real(n_j(fx))))**2
    err = 0.0
    do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      xi = 2.0*pi*real(nn*(i - fx%G%isc)) / real(n_i(fx))
      yj = pi*real(mm)*(real(j - fx%G%jsc) + 0.5) / real(n_j(fx))
      expected = (fac**ncase_halo) * cos(xi) * cos(yj) * real(k)
      err = max(err, abs(x(i,j,k) - expected))
    enddo ; enddo ; enddo
    call check_real(error, err, 0.0, thr=1.0e-13, &
        more="case "//int_str(icase)//": the mode is multiplied by the factor")
    call check(error, cur_halo, halo_c(icase) - ncase_halo, &
               more="case "//int_str(icase)//": the available halo is reduced by the iterations")
    call check(error, remaining, rem_c(icase) - ncase_halo, &
               more="case "//int_str(icase)//": the remaining iterations are reduced")
    call check(error, abs(fac) < 0.99 .and. nn + mm > 0, .true., &
        more="case "//int_str(icase)//": the filter damps the mode")
  enddo
  ! A land point is set to zero by the filter, and its neighbors still see its value
  do k=1,fx%GV%ke ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    x(i,j,k) = cos(2.0*pi*real(i - fx%G%isc) / real(n_i(fx))) * cos(pi*(real(j - fx%G%jsc) + 0.5) / real(n_j(fx)))
  enddo ; enddo ; enddo
  maskw(fx%G%isc+1,fx%G%jsc+2) = 0.0
  cur_halo = 1 ; remaining = 1
  call filter_3D(x, maskw, fx%G%isd, fx%G%ied, fx%G%jsd, fx%G%jed, fx%G%isc, fx%G%iec, fx%G%jsc, fx%G%jec, &
                 fx%GV%ke, cur_halo, remaining, .true.)
  fac = (cos(pi/real(n_i(fx))) * cos(0.5*pi/real(n_j(fx))))**2
  call check_real(error, x(fx%G%isc+1,fx%G%jsc+2,1), 0.0, thr=0.0, more="the land point is zero")
  call check_real(error, x(fx%G%isc+2,fx%G%jsc+2,1), fac * cos(2.0*pi*2.0 / real(n_i(fx))) * &
                  cos(pi*(2.5) / real(n_j(fx))), thr=1.0e-13, &
                      more="the neighbors of a land point are filtered as usual")
  ! With no iterations left or no halo, nothing is done
  cur_halo = 0 ; remaining = 2
  x(:,:,:) = 1.0 ; x(fx%G%isc,fx%G%jsc,1) = 5.0
  call filter_3D(x, maskw, fx%G%isd, fx%G%ied, fx%G%jsd, fx%G%jed, fx%G%isc, fx%G%iec, fx%G%jsc, fx%G%jec, &
                 fx%GV%ke, cur_halo, remaining, .true.)
  call check_real(error, x(fx%G%isc,fx%G%jsc,1), 5.0, thr=0.0, more="no halo available: nothing is filtered")
  call check(error, remaining, 2, more="no halo available: the iterations remain")
  deallocate(x, maskw)
  call zb_finish(fx, st)
end subroutine test_filter3d

!> Apply the kernel [1 2 1] x [1 2 1] / 16 to a field that is periodic in x, in the rows r1 to r2, with the mask,
!! and with zero beyond the rows -1 and nj+1
subroutine ref_smooth(ni, nj, r1, r2, mk, x)
  integer, intent(in)    :: ni !< The number of points in x [nondim]
  integer, intent(in)    :: nj !< The number of rows between the walls [nondim]
  integer, intent(in)    :: r1 !< The first row that is filtered [nondim]
  integer, intent(in)    :: r2 !< The last row that is filtered [nondim]
  real,    intent(in)    :: mk(ni,-1:nj+1) !< The mask [nondim]
  real,    intent(inout) :: x(ni,-1:nj+1) !< The field, which is replaced by the filtered field [arbitrary]
  real :: y(ni,-1:nj+1) ! The filtered field [arbitrary]
  integer :: i, j, di, dj
  real, parameter :: w(-1:1) = [1.0, 2.0, 1.0] ! The weights of the kernel in each direction [nondim]

  y(:,:) = x(:,:)
  do j=r1,r2 ; do i=1,ni
    y(i,j) = 0.0
    do dj=-1,1 ; do di=-1,1
      y(i,j) = y(i,j) + (w(di)*w(dj)) * x(modulo(i-1+di, ni)+1, j+dj)
    enddo ; enddo
    y(i,j) = (y(i,j) / 16.0) * mk(i,j)
  enddo ; enddo
  x(:,:) = y(:,:)
end subroutine ref_smooth

!> The stress that is smoothed with a number of passes is the stress smoothed with the box kernel, for the
!! marching halos of one pass or more
subroutine test_stress_smooth(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(zb_state) :: st
  integer, parameter :: ncase = 5
  integer, parameter :: npass(ncase) = [1, 2, 3, 3, 3]
  integer, parameter :: march(ncase) = [4, 4, 1, 2, 4]
  real, allocatable :: Aq(:,:,:), Ah(:,:,:), Bh(:,:,:), mh(:,:), mq(:,:), r(:,:) ! The unsmoothed stress, the
                   ! smoothed stress, the masks and a reference field, over the domain and one row beyond each wall
  real :: err, scale, chg ! The error and size of the stress and the change by smoothing [m2 s-2]
  integer :: ic, i, j, k, ni, nj, ip, f, iq

  do ic=0,ncase
    call zb_setup(fx, st, "zb_smooth"//int_str(ic), [ character(len=60) :: 'ZB_SCALING = 1.0', &
                  'STRESS_SMOOTH_PASS = '//int_str(merge(0, npass(max(ic,1)), ic == 0)), &
                  'ZB_MARCHING_HALO = '//int_str(march(max(ic,1))) ])
    ni = n_i(fx) ; nj = n_j(fx)
    st%kind = 2
    call fill_fields(fx, st, .true.)
    call zb_run(fx, st)
    if (ic == 0) then
      allocate(Aq(ni,-1:nj+1,3), source=0.0)
      allocate(mh(ni,-1:nj+1), mq(ni,-1:nj+1), source=0.0)
      do j=0,nj+1 ; do i=1,ni
        mh(i,j) = fx%G%mask2dT(fx%G%isc+i-1,fx%G%jsc+j-1)
      enddo ; enddo
      do j=0,nj ; do i=1,ni
        mq(i,j) = fx%G%mask2dBu(fx%G%isc+i-1,fx%G%jsc+j-1)
      enddo ; enddo
      ! The corner at the eastern face of the last cell is the same as the western face of the first cell
      do k=1,2
        do j=0,nj+1 ; do i=1,ni
          Aq(i,j,k) = merge(st%CS%Txx(fx%G%isc+i-1,fx%G%jsc+j-1,2), st%CS%Tyy(fx%G%isc+i-1,fx%G%jsc+j-1,2), k == 1)
        enddo ; enddo
      enddo
      do j=0,nj ; do i=1,ni
        Aq(i,j,3) = st%CS%Txy(fx%G%isc+i-1,fx%G%jsc+j-1,2)
      enddo ; enddo
      call check(error, maxval(abs(Aq(:,:,3))) > 0.0, .true., more="the unsmoothed Txy is not zero")
    else
      allocate(r(ni,-1:nj+1))
      err = 0.0 ; scale = 0.0 ; chg = 0.0
      do f=1,3
        r(:,:) = Aq(:,:,f)
        do ip=1,npass(ic)
          if (f < 3) call ref_smooth(ni, nj, 1, nj, mh, r)
          if (f == 3) call ref_smooth(ni, nj, 0, nj, mq, r)
        enddo
        chg = max(chg, maxval(abs(Aq(:,:,f) - r(:,:))))
        do j=merge(0, 1, f == 3),nj ; do i=1,ni
          iq = fx%G%isc + i - 1
          if (f == 1) err = max(err, abs(st%CS%Txx(iq,fx%G%jsc+j-1,2) - r(i,j)))
          if (f == 2) err = max(err, abs(st%CS%Tyy(iq,fx%G%jsc+j-1,2) - r(i,j)))
          if (f == 3) err = max(err, abs(st%CS%Txy(iq,fx%G%jsc+j-1,2) - r(i,j)))
          scale = max(scale, abs(r(i,j)))
        enddo ; enddo
      enddo
      call check_real(error, err * fx%US%L_T_to_m_s**2, 0.0, thr=1.0e-11*scale*fx%US%L_T_to_m_s**2, &
                      more="case "//int_str(ic)//": smoothed stress is the stress smoothed with the kernel")
      call check(error, chg > 1.0e-3*scale, .true., &
                 more="case "//int_str(ic)//": smoothing changes the stress")
      deallocate(r)
    endif
    call zb_finish(fx, st)
  enddo
  deallocate(Aq, mh, mq)
end subroutine test_stress_smooth

!> The sharpened velocity gradients are the gradients minus the smoothed gradients, and the stress is calculated from
!! them; uniform gradients are not changed by smoothing away from the walls, so they have no sharpened gradients or
!! stress there
subroutine test_sharpen(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(zb_state) :: st
  integer, parameter :: ncase = 3
  integer, parameter :: npass(ncase) = [1, 2, 2]
  integer, parameter :: march(ncase) = [4, 4, 1]
  real, allocatable :: r(:,:), mh(:,:), mq(:,:) ! The reference field and the masks [nondim]
  real :: err, scale, vh, sh, Txx, Tyy ! The error and size of the gradients [s-1], and the value of the vorticity
                   ! and shearing strain at a tracer point [s-1] and the stress that they give [m2 s-2]
  integer :: ic, i, j, k, ni, nj, f, ip, jj

  do ic=1,ncase+1
    call zb_setup(fx, st, "zb_sharp"//int_str(ic), [ character(len=60) :: 'ZB_SCALING = 1.0', 'ZB_SCHEME = 0', &
                  'VG_SHARP_PASS = '//int_str(npass(min(ic,ncase))), &
                      'ZB_MARCHING_HALO = '//int_str(march(min(ic,ncase))) ])
    ni = n_i(fx) ; nj = n_j(fx)
    allocate(r(ni,-1:nj+1), mh(ni,-1:nj+1), mq(ni,-1:nj+1), source=0.0)
    do j=0,nj+1 ; do i=1,ni
      mh(i,j) = fx%G%mask2dT(fx%G%isc+i-1,fx%G%jsc+j-1)
    enddo ; enddo
    do j=0,nj ; do i=1,ni
      mq(i,j) = fx%G%mask2dBu(fx%G%isc+i-1,fx%G%jsc+j-1)
    enddo ; enddo
    if (ic <= ncase) then
      st%kind = 2
      call fill_fields(fx, st, .true.)
      call zb_run(fx, st)
      k = 3
      err = 0.0 ; scale = 0.0
      do f=1,3
        ! The input to the sharpening is the masked gradient
        do j=-1,nj+1 ; do i=1,ni
          jj = fx%G%jsc + j - 1
          if (f == 1) r(i,j) = g_xx(fx, st, fx%G%isc+i-1, jj, k) * merge(1.0, 0.0, (j >= 0) .and. (j <= nj+1))
          if (f == 2) r(i,j) = g_xy(fx, st, fx%G%isc+i-1, jj, k) * merge(1.0, 0.0, (j >= 0) .and. (j <= nj))
          if (f == 3) r(i,j) = g_vort(fx, st, fx%G%isc+i-1, jj, k) * merge(1.0, 0.0, (j >= 0) .and. (j <= nj))
        enddo ; enddo
        scale = max(scale, maxval(abs(r)))
        call copy_field(r, mh, mq, ni, nj, f, npass(ic))
        do j=merge(0, 1, f > 1),nj ; do i=1,ni
          if (f == 1) err = max(err, abs(st%CS%sh_xx(fx%G%isc+i-1,fx%G%jsc+j-1,k) * fx%US%s_to_T - r(i,j)))
          if (f == 2) err = max(err, abs(st%CS%sh_xy(fx%G%isc+i-1,fx%G%jsc+j-1,k) * fx%US%s_to_T - r(i,j)))
          if (f == 3) err = max(err, abs(st%CS%vort_xy(fx%G%isc+i-1,fx%G%jsc+j-1,k) * fx%US%s_to_T - r(i,j)))
        enddo ; enddo
      enddo
      call check_real(error, err, 0.0, thr=1.0e-10*scale, &
          more="case "//int_str(ic)//": gradients minus smoothed gradients")
      ! The stress is calculated from the sharpened gradients (scheme 0, with the product of the averages)
      err = 0.0 ; scale = 0.0
      do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
        vh = 0.25 * ((st%CS%vort_xy(i-1,j-1,k) + st%CS%vort_xy(i,j,k)) + (st%CS%vort_xy(i-1,j,k) + &
            st%CS%vort_xy(i,j-1,k)))
        sh = 0.25 * ((st%CS%sh_xy(i-1,j-1,k) + st%CS%sh_xy(i,j,k)) + (st%CS%sh_xy(i-1,j,k) + st%CS%sh_xy(i,j-1,k)))
        Txx = -(fx%G%areaT(i,j) * fx%G%mask2dT(i,j)) * (-vh*sh + 0.5*((vh**2 + sh**2) + st%CS%sh_xx(i,j,k)**2))
        Tyy = -(fx%G%areaT(i,j) * fx%G%mask2dT(i,j)) * (vh*sh + 0.5*((vh**2 + sh**2) + st%CS%sh_xx(i,j,k)**2))
        err = max(err, abs(st%CS%Txx(i,j,k) - Txx), abs(st%CS%Tyy(i,j,k) - Tyy))
        scale = max(scale, abs(Txx))
      enddo ; enddo
      call check_real(error, err * fx%US%L_T_to_m_s**2, 0.0, thr=1.0e-11*scale*fx%US%L_T_to_m_s**2, &
                      more="case "//int_str(ic)//": the stress is calculated from the sharpened gradients")
    else
      ! Uniform gradients: smoothing leaves them alone away from the walls, so sharpening leaves nothing
      st%kind = 1 ; st%a = 1.0e-5 ; st%b = -0.7e-5 ; st%c = 2.0e-5
      call fill_fields(fx, st, .false.)
      call zb_run(fx, st)
      err = 0.0 ; scale = 0.0
      do k=1,fx%GV%ke ; do j=fx%G%jsc+3,fx%G%jec-3 ; do i=fx%G%isc,fx%G%iec
        err = max(err, abs(st%CS%Txx(i,j,k)), abs(st%CS%Tyy(i,j,k)), abs(st%CS%Txy(i,j,k)), abs(st%CS%sh_xx(i,j,k)))
      enddo ; enddo ; enddo
      call check_real(error, err * fx%US%L_T_to_m_s**2, 0.0, thr=1.0e-9, &
                      more="uniform gradients: nothing is left after sharpening away from the walls")
      call check(error, abs(st%CS%sh_xx(fx%G%isc,fx%G%jsc,1)) * fx%US%s_to_T > 1.0e-6, .true., &
                 more="uniform gradients: the sharpened gradient next to the wall is not zero")
    endif
    deallocate(r, mh, mq)
    call zb_finish(fx, st)
  enddo
end subroutine test_sharpen

!> Replace a field with the field minus its smoothed field, with npass passes of the kernel, for the field of
!! tracer points (f=1) or corner points (f>1)
subroutine copy_field(r, mh, mq, ni, nj, f, npass)
  integer, intent(in)    :: ni !< The number of points in x [nondim]
  integer, intent(in)    :: nj !< The number of rows between the walls [nondim]
  real,    intent(inout) :: r(ni,-1:nj+1) !< The field, which is replaced by the sharpened field [arbitrary]
  real,    intent(in)    :: mh(ni,-1:nj+1) !< The mask of tracer points [nondim]
  real,    intent(in)    :: mq(ni,-1:nj+1) !< The mask of corner points [nondim]
  integer, intent(in)    :: f !< 1 for a field at tracer points, 2 or 3 for a field at corner points
  integer, intent(in)    :: npass !< The number of passes of the filter [nondim]
  real :: x(ni,-1:nj+1) ! The smoothed field [arbitrary]
  integer :: ip

  x(:,:) = r(:,:)
  do ip=1,npass
    if (f == 1) call ref_smooth(ni, nj, 1, nj, mh, x)
    if (f > 1) call ref_smooth(ni, nj, 0, nj, mq, x)
  enddo
  r(:,:) = r(:,:) - x(:,:)
end subroutine copy_field

!> The stress from a neural network that has one linear layer, which picks the shearing strain, the tension and the
!! vorticity at the center of the stencil: the network gives the gradients over their norm (the root of the sum of the
!! squares over the stencil of 3 x 3 points), and the stress is the network output times the norm squared and kappa
subroutine test_ann(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(zb_state) :: st
  real :: w(3,27) ! The weights of the network [nondim]
  real :: sq(-1:1,-1:1), vh, sh, nrm, kap, Txx, Tyy, Txy, err, scale ! The squared gradients [s-2] at the points of
                   ! the stencil, the vorticity and shearing strain at a tracer point [s-1], the norm [s-1], the
                   ! scale factor [m2], the expected stress and the error and size of the stress [m2 s-2]
  real :: Txyc(0:1,0:1) ! The off-diagonal stress at the tracer points that are around a corner [m2 s-2]
  integer :: i, j, k, di, dj, ii, jj, ci, cj

  call zb_setup(fx, st, "zb_ann", [ character(len=60) :: 'ZB_SCALING = 1.0', 'ZB_SCHEME = 0' ])
  ! The network is created in place of the one that is read from a file
  w(:,:) = 0.0 ; w(1,5) = 1.0 ; w(2,14) = 1.0 ; w(3,23) = 1.0
  call ANN_allocate(st%CS%ann_Tall, 2, [27, 3])
  call set_layer(st%CS%ann_Tall, 1, w, [0.0, 0.0, 0.0], .false.)
  st%CS%use_ann = .true.
  st%kind = 2
  call fill_fields(fx, st, .true.)
  call zb_run(fx, st)
  k = 2
  err = 0.0 ; scale = 0.0
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    do dj=-1,1 ; do di=-1,1
      ii = i + di ; jj = j + dj
      vh = 0.25 * ((g_vort(fx,st,ii-1,jj-1,k) + g_vort(fx,st,ii,jj,k)) + (g_vort(fx,st,ii-1,jj,k) + &
          g_vort(fx,st,ii,jj-1,k)))
      sh = 0.25 * ((g_xy(fx,st,ii-1,jj-1,k) + g_xy(fx,st,ii,jj,k)) + (g_xy(fx,st,ii-1,jj,k) + g_xy(fx,st,ii,jj-1,k)))
      sq(di,dj) = ((g_xx(fx,st,ii,jj,k)**2 + sh**2) + vh**2) * fx%G%mask2dT(ii,jj)
    enddo ; enddo
    nrm = sqrt(sum(sq))
    vh = 0.25 * ((g_vort(fx,st,i-1,j-1,k) + g_vort(fx,st,i,j,k)) + (g_vort(fx,st,i-1,j,k) + g_vort(fx,st,i,j-1,k)))
    kap = -(fx%G%areaT(i,j) * fx%US%L_to_m**2) * fx%G%mask2dT(i,j)
    ! The second output is the tension and the third is the vorticity, which are Txx and Tyy
    Txx = kap * nrm * g_xx(fx, st, i, j, k) ; Tyy = kap * nrm * vh
    err = max(err, abs(st%CS%Txx(i,j,k) * fx%US%L_T_to_m_s**2 - Txx), abs(st%CS%Tyy(i,j,k) * fx%US%L_T_to_m_s**2 - Tyy))
    scale = max(scale, abs(Txx), abs(Tyy))
  enddo ; enddo
  call check_real(error, err, 0.0, thr=1.0e-9*scale, &
      more="the diagonal stress is kappa |grad V| times the network output")
  call check(error, scale > 1.0e-3, .true., more="there is a stress from the network to check")
  ! The off-diagonal stress is the average of the stress at the four tracer points around the corner
  err = 0.0 ; scale = 0.0
  do j=fx%G%JscB,fx%G%JecB ; do i=fx%G%IscB,fx%G%IecB
    do cj=0,1 ; do ci=0,1
      ii = i + ci ; jj = j + cj
      do dj=-1,1 ; do di=-1,1
        vh = 0.25 * ((g_vort(fx,st,ii+di-1,jj+dj-1,k) + g_vort(fx,st,ii+di,jj+dj,k)) + &
                     (g_vort(fx,st,ii+di-1,jj+dj,k) + g_vort(fx,st,ii+di,jj+dj-1,k)))
        sh = 0.25 * ((g_xy(fx,st,ii+di-1,jj+dj-1,k) + g_xy(fx,st,ii+di,jj+dj,k)) + &
                     (g_xy(fx,st,ii+di-1,jj+dj,k) + g_xy(fx,st,ii+di,jj+dj-1,k)))
        sq(di,dj) = ((g_xx(fx,st,ii+di,jj+dj,k)**2 + sh**2) + vh**2) * fx%G%mask2dT(ii+di,jj+dj)
      enddo ; enddo
      nrm = sqrt(sum(sq))
      sh = 0.25 * ((g_xy(fx,st,ii-1,jj-1,k) + g_xy(fx,st,ii,jj,k)) + (g_xy(fx,st,ii-1,jj,k) + g_xy(fx,st,ii,jj-1,k)))
      Txyc(ci,cj) = -(fx%G%areaT(ii,jj) * fx%US%L_to_m**2) * fx%G%mask2dT(ii,jj) * nrm * sh
    enddo ; enddo
    Txy = 0.25 * ((Txyc(1,1) + Txyc(0,0)) + (Txyc(1,0) + Txyc(0,1))) * fx%G%mask2dBu(i,j)
    err = max(err, abs(st%CS%Txy(i,j,k) * fx%US%L_T_to_m_s**2 - Txy))
    scale = max(scale, abs(Txy))
  enddo ; enddo
  call check_real(error, err, 0.0, thr=1.0e-9*scale, &
      more="the off-diagonal stress is the average of the four neighbors")
  call check(error, scale > 1.0e-3, .true., more="there is an off-diagonal stress from the network to check")
  call zb_finish(fx, st)
end subroutine test_ann

!> The diagnostics are registered, posted and do not change the results
subroutine test_diagnostics(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(zb_state) :: st
  real, allocatable :: u1(:,:,:), v1(:,:,:), t1(:,:,:), t3(:,:,:) ! The results with the diagnostics [L T-2 ~> m s-2],
                   ! [L2 T-2 ~> m2 s-2]
  integer :: ipass

  call zb_setup(fx, st, "zb_diags", [ character(len=60) :: 'ZB_SCALING = 1.0', 'ZB_KLOWER_R_DISS = 1.0' ])
  call check(error, st%CS%id_ZB2020u > 0 .and. st%CS%id_ZB2020v > 0 .and. st%CS%id_KE_ZB2020 > 0, .true., &
             more="the accelerations and the energy source are registered")
  call check(error, st%CS%id_Txx > 0 .and. st%CS%id_Tyy > 0 .and. st%CS%id_Txy > 0 .and. st%CS%id_cdiss > 0, .true., &
             more="the stress and the attenuation are registered")
  st%kind = 2
  call fill_fields(fx, st, .true.)
  st%u(:,:,:) = 0.1 * fx%US%m_s_to_L_T ; st%v(:,:,:) = -0.05 * fx%US%m_s_to_L_T
  do ipass=1,2
    if (ipass == 2) then
      st%CS%id_ZB2020u = -1 ; st%CS%id_ZB2020v = -1 ; st%CS%id_KE_ZB2020 = -1
      st%CS%id_Txx = -1 ; st%CS%id_Tyy = -1 ; st%CS%id_Txy = -1 ; st%CS%id_cdiss = -1
      st%diffu(:,:,:) = 0.0 ; st%diffv(:,:,:) = 0.0
    endif
    call enable_averaging(1.0*fx%US%s_to_T, fx%Time, fx%diag)
    call zb_run(fx, st)
    call disable_averaging(fx%diag)
    if (ipass == 1) then
      u1 = st%diffu ; v1 = st%diffv ; t1 = st%CS%Txx ; t3 = st%CS%Txy
      call check(error, maxval(abs(u1)) > 0.0, .true., more="there is an acceleration")
    endif
  enddo
  call check_real(error, maxval(abs(st%diffu - u1)) + maxval(abs(st%diffv - v1)) + maxval(abs(st%CS%Txx - t1)) + &
                  maxval(abs(st%CS%Txy - t3)), 0.0, thr=0.0, more="the diagnostics do not change the results")
  call zb_finish(fx, st)
end subroutine test_diagnostics

end module MOM_Zanna_Bolton_tests
