! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the diagnostics of neutral diffusion of a tracer.
!!
!! The diagnostics of neutral diffusion are registered by the tracer registry for each tracer that uses it, and
!! posted by neutral_diffusion when their ids are positive.  The driver that runs this test requests all of them
!! for the tracer "tr".  FMS stops a program that registers a requested diagnostic twice, so the driver has a
!! single test.  The diagnostics are not written anywhere that the test reads back, so it checks that the ids
!! are registered and that the tracer after a step of diffusion agrees with the analytic change for an anomaly on
!! flat neutral surfaces, which is that of the tests without diagnostics, and does not depend on whether the
!! diagnostics are requested, by turning the ids off for a second step from the same state.
!!
!! The diagnostics id_uhEff_2d and id_vhEff_2d of the control structure of neutral diffusion are never registered
!! by the module, so the blocks that post them are not reachable and are not tested.
module MOM_neutral_diffusion_diags_tests

use MOM_diag_mediator, only : enable_averaging, disable_averaging
use MOM_neutral_diffusion_3d_tests, only : ndiff_case_type, case_init, case_step, case_end, set_state
use MOM_neutral_diffusion_3d_tests, only : bump_change, domain_values
use MOM_testdrive_utils, only : check, check_real_array
use MOM_tracer_registry, only : register_tracer_diagnostics
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, collect_tests_vstruct

contains

!> Collect the test of the neutral diffusion diagnostics
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("neutral diffusion diagnostics", test_diags) ]
end subroutine collect_tests

!> Collect the test of the diagnostics with a diffusivity that has a vertical structure
subroutine collect_tests_vstruct(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("neutral diffusion diagnostics with vertical structure", test_diags_vstruct) ]
end subroutine collect_tests_vstruct

!> The tracer diagnostics of neutral diffusion are registered with positive ids, and posting them does not
!! change the diffused tracer.
subroutine test_diags(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call run_diags(error, .false.)
end subroutine test_diags

!> The same test with the vertical structure of the diffusivity, which has its own way of summing the transports for
!! the two-dimensional diagnostics.
subroutine test_diags_vstruct(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call run_diags(error, .true.)
end subroutine test_diags_vstruct

!> Run the test of the diagnostics, with a uniform diffusivity or one with a vertical structure
subroutine run_diags(error, vstruct)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  logical, intent(in) :: vstruct !< If true, the diffusivity has a vertical structure
  type(ndiff_case_type), target :: nc ! The test case
  real, allocatable :: tr0(:,:,:), tr_on(:,:,:) ! The initial tracer and the tracer after a step with diagnostics [conc]
  real, allocatable :: expected(:,:,:) ! The expected tracer [conc]
  logical :: ok ! The value returned by neutral_diffusion_init
  integer :: kb ! The layer of the anomaly

  kb = 2
  call case_init(nc, "ndiff_diags", 1, [character(len=60) :: merge('KHTR_USE_EBT_STRUCT = True ', &
                 'KHTR_USE_EBT_STRUCT = False', vstruct)], ok)
  call check(error, allocated(nc%CS%Coef_h), vstruct, more="the diffusivity has the vertical structure that is asked")
  call check(error, ok, .true., more="neutral diffusion is used")
  nc%Reg%Tr(1)%registry_diags = .true.
  call register_tracer_diagnostics(nc%Reg, nc%h, nc%fx%Time, nc%fx%diag, nc%fx%G, nc%fx%GV, nc%fx%US, &
                                   use_ALE=.false., use_KPP=.false.)
  call check(error, nc%Reg%Tr(1)%id_dfx_2d > 0, more="tr_diffx_2d is registered")
  call check(error, nc%Reg%Tr(1)%id_dfy_2d > 0, more="tr_diffy_2d is registered")
  call check(error, nc%Reg%Tr(1)%id_dfxy_cont > 0, more="tr_dfxy_cont_tendency is registered")
  call check(error, nc%Reg%Tr(1)%id_dfxy_cont_2d > 0, more="tr_dfxy_cont_tendency_2d is registered")
  call check(error, nc%Reg%Tr(1)%id_dfxy_conc > 0, more="tr_dfxy_conc_tendency is registered")

  call set_state(nc, 2, 1)
  nc%tr(nc%fx%G%isc+1, nc%fx%G%jsc+1, kb) = 1.0
  tr0 = nc%tr
  expected = nc%tr + bump_change(nc, kb, [kb, kb, kb, kb])
  call enable_averaging(1000.0, nc%fx%Time, nc%fx%diag)
  call case_step(nc)
  tr_on = nc%tr
  call check_real_array(error, domain_values(nc, tr_on), domain_values(nc, expected), thr=1.0e-12, &
                        more="tracer after diffusing an anomaly along flat surfaces, with diagnostics")

  nc%Reg%Tr(1)%id_dfx_2d = -1 ; nc%Reg%Tr(1)%id_dfy_2d = -1 ; nc%Reg%Tr(1)%id_dfxy_cont = -1
  nc%Reg%Tr(1)%id_dfxy_cont_2d = -1 ; nc%Reg%Tr(1)%id_dfxy_conc = -1
  nc%tr(:,:,:) = tr0(:,:,:)
  call case_step(nc)
  call disable_averaging(nc%fx%diag)
  call check_real_array(error, domain_values(nc, nc%tr), domain_values(nc, tr_on), thr=0.0, &
                        more="tracer is unchanged by the diagnostics")
  call case_end(nc)
end subroutine run_diags

end module MOM_neutral_diffusion_diags_tests
