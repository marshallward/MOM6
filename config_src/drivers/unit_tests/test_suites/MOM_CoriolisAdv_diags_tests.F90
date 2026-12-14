! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the diagnostics of the Coriolis and advection terms.
!!
!! The driver that runs this test requests every diagnostic that CoriolisAdv_init registers.  They are posted when
!! averaging is enabled, which the test does.  FMS stops a program that registers a requested diagnostic twice, so
!! the driver has a single test, and a second driver tests the form of the vortex force diagnostics of the other
!! schemes.  The posted values are not read back, but the acceleration diagnostics that the routine stores for its
!! caller are: the gradient of kinetic energy diagnostics must be the kinetic energy terms of the accelerations, and
!! with no planetary vorticity the diagnostics of the vortex force by the relative vorticity must be the rest of the
!! accelerations.  The Stokes drift is included in the vorticity so that its diagnostic branches run as well.
module MOM_CoriolisAdv_diags_tests

use MOM_CoriolisAdv, only : CoriolisAdv_end
use MOM_CoriolisAdv_tests, only : cor_state, init_cor, fill_fields, run_cor
use MOM_diag_mediator, only : enable_averaging, disable_averaging
use MOM_test_fixture, only : test_fixture_type, test_fixture_end, shared_grid_copy
use MOM_test_fixture, only : save_shared_grid, restore_shared_grid, set_test_fplane
use MOM_testdrive_utils, only : check, check_real
use MOM_wave_interface, only : wave_parameters_CS
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, diag_scheme, diag_no_slip

logical :: diag_no_slip = .false. !< If true, the no-slip boundary condition is used, which a driver may change
character(len=30) :: diag_scheme = 'SADOURNY75_ENERGY' !< The Coriolis scheme of the test, which a driver may change
real, parameter :: dt_s = 1800.0 !< The time step used for the test [s]

contains

!> Collect the test of the Coriolis diagnostics
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("Coriolis and advection diagnostics", test_diags) ]
end subroutine collect_tests

!> The diagnostics are registered, which allocates the acceleration diagnostics, and posting them gives the
!! kinetic energy and relative vorticity terms that are consistent with the accelerations.
subroutine test_diags(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(test_fixture_type), target :: fx ! The model setup
  type(cor_state), target :: st ! The state
  type(shared_grid_copy) :: gcopy ! A copy of the shared grid, to restore after the Coriolis parameter is set
  real :: err, scale ! The largest error and the scale of the accelerations [L T-2 ~> m s-2]
  integer :: i, j, k

  call init_cor(fx, st, "cor_diags", [character(len=60) :: 'CORIOLIS_SCHEME = '//trim(diag_scheme), &
                'NOSLIP = '//merge('True ', 'False', diag_no_slip)])
  call check(error, associated(st%AD%gradKEu) .and. associated(st%AD%gradKEv), &
             more="the gradient of kinetic energy diagnostics are allocated")
  call check(error, associated(st%AD%rv_x_u) .and. associated(st%AD%rv_x_v), &
             more="the relative vorticity vortex force diagnostics are allocated")
  call check(error, associated(st%AD%diag_hu) .and. associated(st%AD%diag_hv), &
             more="the thickness diagnostics are allocated")
  call check(error, associated(st%AD%diag_hfrac_u) .and. associated(st%AD%diag_hfrac_v), &
             more="the thickness fraction diagnostics are allocated")
  call save_shared_grid(fx, gcopy)
  call set_test_fplane(fx, 0.0 * fx%US%T_to_s)
  call fill_fields(fx, st, 2, 2, 2)
  st%AD%diag_hu(:,:,:) = 20.0 * fx%GV%m_to_H ; st%AD%diag_hv(:,:,:) = 20.0 * fx%GV%m_to_H
  st%AD%diag_hfrac_u(:,:,:) = 0.5 ; st%AD%diag_hfrac_v(:,:,:) = 0.5
  allocate(st%Waves)
  st%Waves%Stokes_VF = .true. ; st%Waves%Passive_Stokes_VF = .false.
  allocate(st%Waves%us_x(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,fx%GV%ke), source=0.0)
  allocate(st%Waves%us_y(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,fx%GV%ke), source=0.0)
  st%Waves%us_x(:,:,:) = 0.3 * st%u(:,:,:) ; st%Waves%us_y(:,:,:) = 0.3 * st%v(:,:,:)
  call enable_averaging(dt_s*fx%US%s_to_T, fx%Time, fx%diag)
  call run_cor(fx, st)
  call disable_averaging(fx%diag)

  ! With no planetary vorticity, the acceleration is the vortex force of the relative vorticity and the kinetic
  ! energy gradient, as the diagnostics give them.
  err = 0.0 ; scale = 0.0
  do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%IscB,fx%G%IecB
    err = max(err, abs(st%CAu(i,j,k) - (st%AD%gradKEu(i,j,k) + st%AD%rv_x_v(i,j,k))))
    scale = max(scale, abs(st%CAu(i,j,k)))
  enddo ; enddo ; enddo
  call check_real(error, err / scale, 0.0, thr=1.0e-12, more="CAu is the sum of gradKEu and rv_x_v when f = 0")
  err = 0.0 ; scale = 0.0
  do k=1,fx%GV%ke ; do j=fx%G%JscB,fx%G%JecB ; do i=fx%G%isc,fx%G%iec
    err = max(err, abs(st%CAv(i,j,k) - (st%AD%gradKEv(i,j,k) + st%AD%rv_x_u(i,j,k))))
    scale = max(scale, abs(st%CAv(i,j,k)))
  enddo ; enddo ; enddo
  call check_real(error, err / scale, 0.0, thr=1.0e-12, more="CAv is the sum of gradKEv and rv_x_u when f = 0")
  call check(error, maxval(abs(st%AD%gradKEu)) > 0.0, more="the zonal kinetic energy gradient is not zero")

  deallocate(st%Waves)
  call restore_shared_grid(fx, gcopy)
  call CoriolisAdv_end(st%CS)
  call test_fixture_end(fx)
end subroutine test_diags

end module MOM_CoriolisAdv_diags_tests
