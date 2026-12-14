! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the diagnostics of horizontal boundary diffusion of tracers.
!!
!! The diagnostics of horizontal boundary diffusion are registered for each tracer by the tracer registry, and
!! posted by hor_bnd_diffusion when their ids are positive.  The driver that runs this test requests all of them
!! for the two tracers of the test state.  FMS stops a program that registers a requested diagnostic twice, so the
!! driver has a single test.  The diagnostics are not written anywhere that the test reads back, so it checks
!! that the ids are registered and that the tracers after a step agree with the explicit diffusion that the tests
!! without diagnostics check, and do not depend on whether the diagnostics are requested, by turning the ids off
!! for a second step from the same state.
module MOM_hor_bnd_diffusion_diags_tests

use MOM_diag_mediator, only : enable_averaging, disable_averaging
use MOM_hor_bnd_diffusion, only : hor_bnd_diffusion
use MOM_hor_bnd_diffusion_init_tests, only : hbd_state, setup_state, set_coefficients, expected_tracer
use MOM_hor_bnd_diffusion_init_tests, only : layer_weights, end_state
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real_array
use MOM_tracer_registry, only : register_tracer_diagnostics
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

contains

!> Collect the test of the horizontal boundary diffusion diagnostics
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("horizontal boundary diffusion diagnostics", test_diags) ]
end subroutine collect_tests

!> The tracer diagnostics of horizontal boundary diffusion are registered with positive ids for each tracer, and
!! posting them does not change the diffused tracers.
subroutine test_diags(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(hbd_state), target :: st ! The state
  real, allocatable :: t1_0(:,:,:), t2_0(:,:,:) ! The initial tracers [conc]
  real, allocatable :: t1_exp(:,:,:), t2_exp(:,:,:) ! The expected tracers after a step [conc]
  real, allocatable :: t1_on(:,:,:), t2_on(:,:,:) ! The tracers after a step with diagnostics [conc]
  real :: w(5), wx(0:4,5), wy(5) ! The weights of the fluxes in the layers, at u-points and v-points [nondim]
  real, parameter :: hbl = 250.0 ! The boundary layer depth [m]
  real, parameter :: rx = 0.1, ry = 0.15 ! The zonal and meridional diffusion numbers [nondim]
  logical :: used ! True if the module is used
  integer :: m, k

  call test_fixture_init(fx, "hbd_diags", [character(len=60) :: 'USE_HORIZONTAL_BOUNDARY_DIFFUSION = True', &
                                           'APPLY_LIMITER = False'])
  call setup_state(fx, st, used, hbl)
  call check(error, used, .true., more="horizontal boundary diffusion is used")
  call set_coefficients(fx, st, rx, ry)
  do m=1,2 ; st%Reg%Tr(m)%registry_diags = .true. ; enddo
  call register_tracer_diagnostics(st%Reg, st%h, fx%Time, fx%diag, fx%G, fx%GV, fx%US, use_ALE=.false., &
                                   use_KPP=.false.)
  do m=1,2
    call check(error, st%Reg%Tr(m)%id_hbd_dfx > 0, more="hbd_diffx is registered")
    call check(error, st%Reg%Tr(m)%id_hbd_dfy > 0, more="hbd_diffy is registered")
    call check(error, st%Reg%Tr(m)%id_hbd_dfx_2d > 0, more="hbd_diffx_2d is registered")
    call check(error, st%Reg%Tr(m)%id_hbd_dfy_2d > 0, more="hbd_diffy_2d is registered")
    call check(error, st%Reg%Tr(m)%id_hbdxy_cont > 0, more="hbdxy_cont_tendency is registered")
    call check(error, st%Reg%Tr(m)%id_hbdxy_cont_2d > 0, more="hbdxy_cont_tendency_2d is registered")
    call check(error, st%Reg%Tr(m)%id_hbdxy_conc > 0, more="hbdxy_conc_tendency is registered")
  enddo

  t1_0 = st%tr1 ; t2_0 = st%tr2
  allocate(t1_exp, mold=t1_0) ; allocate(t2_exp, mold=t1_0)
  call layer_weights(hbl, w)
  do k=1,5 ; wx(:,k) = w(k) ; enddo
  wx(0,:) = 0.0 ; wx(4,:) = 0.0
  wy(:) = w(:)
  call expected_tracer(fx, t1_0, wx, wy, rx, ry, t1_exp)
  call expected_tracer(fx, t2_0, wx, wy, rx, ry, t2_exp)

  call enable_averaging(1.0, fx%Time, fx%diag)
  call hor_bnd_diffusion(fx%G, fx%GV, fx%US, st%h, st%Coef_x, st%Coef_y, 1.0 * fx%US%s_to_T, st%Reg, st%visc, st%CS)
  t1_on = st%tr1 ; t2_on = st%tr2
  call check_real_array(error, domain_values(fx, t1_on), &
                        domain_values(fx, t1_exp), thr=1.0e-9, &
                        more="first tracer agrees with explicit diffusion, with diagnostics")
  call check_real_array(error, domain_values(fx, t2_on), &
                        domain_values(fx, t2_exp), thr=1.0e-9, &
                        more="second tracer agrees with explicit diffusion, with diagnostics")

  do m=1,2
    st%Reg%Tr(m)%id_hbd_dfx = -1 ; st%Reg%Tr(m)%id_hbd_dfy = -1 ; st%Reg%Tr(m)%id_hbd_dfx_2d = -1
    st%Reg%Tr(m)%id_hbd_dfy_2d = -1 ; st%Reg%Tr(m)%id_hbdxy_cont = -1 ; st%Reg%Tr(m)%id_hbdxy_cont_2d = -1
    st%Reg%Tr(m)%id_hbdxy_conc = -1
  enddo
  st%tr1(:,:,:) = t1_0(:,:,:) ; st%tr2(:,:,:) = t2_0(:,:,:)
  call hor_bnd_diffusion(fx%G, fx%GV, fx%US, st%h, st%Coef_x, st%Coef_y, 1.0 * fx%US%s_to_T, st%Reg, st%visc, st%CS)
  call disable_averaging(fx%diag)
  call check_real_array(error, domain_values(fx, st%tr1), &
                        domain_values(fx, t1_on), thr=0.0, &
                        more="first tracer is unchanged by the diagnostics")
  call check_real_array(error, domain_values(fx, st%tr2), &
                        domain_values(fx, t2_on), thr=0.0, &
                        more="second tracer is unchanged by the diagnostics")
  call end_state(fx, st)
  call test_fixture_end(fx)
end subroutine test_diags

!> The values of an array in the computational domain, as a rank-1 array
function domain_values(fx, a) result(v)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  real, intent(in) :: a(:,:,:) !< An array on the data domain [conc]
  real, allocatable :: v(:) !< The values in the computational domain [conc]
  integer :: i0, j0 ! The offsets from the indices of the array to those of the grid

  i0 = fx%G%isd - 1 ; j0 = fx%G%jsd - 1
  v = reshape(a(fx%G%isc-i0:fx%G%iec-i0, fx%G%jsc-j0:fx%G%jec-j0, :), &
              [size(a,3) * (fx%G%iec - fx%G%isc + 1) * (fx%G%jec - fx%G%jsc + 1)])
end function domain_values

end module MOM_hor_bnd_diffusion_diags_tests
