! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the diagnostics of the horizontal viscosity.
!!
!! The drivers that run these tests request the diagnostics that the module registers, so that their registration
!! and posting are exercised.  FMS stops a program that registers a requested diagnostic twice, so each driver
!! has a single test, and the module is initialized once.  There is a collection of tests for each of the
!! configurations that register different sets of diagnostics: Laplacian and biharmonic Smagorinsky viscosities
!! with the acceleration diagnostics, the Leith+E viscosity, and the MEKE backscatter with its kill switch.
!! Averaging is enabled so that the diagnostics are sent to the diagnostic manager, which the test does not read back,
!! so the tests check that the ids are registered, that the results do not depend on whether the diagnostics are
!! requested (by turning the ids off for a second run), and that the acceleration is still that of the viscosity.
module MOM_hor_visc_diags_tests

use MOM_diag_mediator, only : enable_averaging, disable_averaging
use MOM_hor_visc, only : hor_visc_CS, horizontal_viscosity
use MOM_hor_visc_tests, only : hv_state, hv_setup, hv_run, hv_finish, set_random_flow
use MOM_test_fixture, only : test_fixture_type
use MOM_testdrive_utils, only : check, check_real
use MOM_variables, only : accel_diag_ptrs
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, collect_leithy_tests, collect_ebt_tests

real, parameter :: avg_s = 900.0 !< The averaging interval [s]

contains

!> Collect the test of the diagnostics of the Smagorinsky viscosities with the acceleration diagnostics
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("Smagorinsky viscosity diagnostics", test_smag_diags) ]
end subroutine collect_tests

!> Collect the test of the diagnostics of the Leith+E viscosity
subroutine collect_leithy_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("Leith+E viscosity diagnostics", test_leithy_diags) ]
end subroutine collect_leithy_tests

!> Collect the test of the diagnostics of the MEKE backscatter
subroutine collect_ebt_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("MEKE backscatter diagnostics", test_ebt_diags) ]
end subroutine collect_ebt_tests

!> Run the viscosity twice, with the diagnostics that are requested and without them, and compare the results, which
!! have to be bitwise identical, and have to be nonzero.  The ids to turn off are those that the caller names in
!! the control structure before the second run, by the routine that is passed.
subroutine run_twice(error, fx, st, ADp, disable, label)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  type(test_fixture_type), intent(inout) :: fx   !< The model setup
  type(hv_state),          intent(inout) :: st   !< The state
  type(accel_diag_ptrs),   intent(in)    :: ADp  !< The acceleration diagnostics
  interface
    subroutine disable(CS)
      import :: hor_visc_CS
      type(hor_visc_CS), intent(inout) :: CS !< The control structure whose diagnostics are turned off
    end subroutine disable
  end interface
  character(len=*),        intent(in)    :: label !< A label for failure messages
  real, allocatable :: u1(:,:,:), v1(:,:,:), s1(:,:)
  integer :: ipass

  call set_random_flow(fx, st, .true.)
  do ipass=1,2
    if (ipass == 2) call disable(st%CS)
    call enable_averaging(avg_s, fx%Time, fx%diag)
    call hv_run(fx, st, ADp=ADp)
    call disable_averaging(fx%diag)
    if (ipass == 1) then
      allocate(u1, source=st%diffu) ; allocate(v1, source=st%diffv)
      if (allocated(st%MEKE%mom_src)) then
        allocate(s1, source=st%MEKE%mom_src)
      else
        allocate(s1(1,1), source=0.0)
      endif
    endif
  enddo
  call check_real(error, maxval(abs(st%diffu - u1)), 0.0, thr=0.0, more=label//": diffu is unchanged by diagnostics")
  call check_real(error, maxval(abs(st%diffv - v1)), 0.0, thr=0.0, more=label//": diffv is unchanged by diagnostics")
  if (allocated(st%MEKE%mom_src)) &
    call check_real(error, maxval(abs(st%MEKE%mom_src - s1)), 0.0, thr=0.0, &
                    more=label//": the frictional work is unchanged by diagnostics")
  call check(error, maxval(abs(u1)) > 0.0, .true., more=label//": there is an acceleration to compare")
end subroutine run_twice

!> Allocate the acceleration diagnostics that the viscosity fills and set them to nonzero values
subroutine set_adp(fx, ADp)
  type(test_fixture_type), intent(in)    :: fx  !< The model setup
  type(accel_diag_ptrs),   intent(inout) :: ADp !< The acceleration diagnostics, whose arrays that the viscosity
                                                !! allocated are set to nonzero values

  if (associated(ADp%diag_hfrac_u)) ADp%diag_hfrac_u(:,:,:) = 0.2
  if (associated(ADp%diag_hfrac_v)) ADp%diag_hfrac_v(:,:,:) = 0.2
  if (associated(ADp%diag_hu)) ADp%diag_hu(:,:,:) = 100.0 * fx%GV%m_to_H
  if (associated(ADp%diag_hv)) ADp%diag_hv(:,:,:) = 100.0 * fx%GV%m_to_H
  if (associated(ADp%visc_rem_u)) ADp%visc_rem_u(:,:,:) = 0.7
  if (associated(ADp%visc_rem_v)) ADp%visc_rem_v(:,:,:) = 0.7
end subroutine set_adp

!> Turn off the diagnostics of the Smagorinsky configuration
subroutine disable_smag(CS)
  type(hor_visc_CS), intent(inout) :: CS !< The control structure whose diagnostics are turned off

  CS%id_normstress = -1 ; CS%id_shearstress = -1 ; CS%id_diffu = -1 ; CS%id_diffv = -1
  CS%id_hf_diffu_2d = -1 ; CS%id_hf_diffv_2d = -1 ; CS%id_h_diffu = -1 ; CS%id_h_diffv = -1
  CS%id_intz_diffu_2d = -1 ; CS%id_intz_diffv_2d = -1 ; CS%id_diffu_visc_rem = -1 ; CS%id_diffv_visc_rem = -1
  CS%id_Ah_h = -1 ; CS%id_Ah_q = -1 ; CS%id_grid_Re_Ah = -1 ; CS%id_Kh_h = -1 ; CS%id_Kh_q = -1
  CS%id_grid_Re_Kh = -1 ; CS%id_vort_xy_q = -1 ; CS%id_div_xx_h = -1 ; CS%id_sh_xy_q = -1 ; CS%id_sh_xx_h = -1
  CS%id_FrictWork = -1 ; CS%id_FrictWorkIntz = -1 ; CS%id_FrictWork_bh = -1 ; CS%id_FrictWorkIntz_bh = -1
end subroutine disable_smag

!> Turn off the diagnostics of the Leith+E configuration
subroutine disable_leithy(CS)
  type(hor_visc_CS), intent(inout) :: CS !< The control structure whose diagnostics are turned off

  CS%id_Ah_h = -1 ; CS%id_Ah_q = -1 ; CS%id_Kh_h = -1 ; CS%id_Kh_q = -1 ; CS%id_BS_coeff_h = -1
  CS%id_BS_coeff_q = -1 ; CS%id_FrictWork = -1 ; CS%id_vort_xy_q = -1
end subroutine disable_leithy

!> Turn off the diagnostics of the MEKE backscatter configuration
subroutine disable_ebt(CS)
  type(hor_visc_CS), intent(inout) :: CS !< The control structure whose diagnostics are turned off

  CS%id_visc_limit_h = -1 ; CS%id_visc_limit_q = -1 ; CS%id_visc_limit_h_frac = -1 ; CS%id_visc_limit_q_frac = -1
  CS%id_visc_limit_h_flag = -1 ; CS%id_visc_limit_q_flag = -1 ; CS%id_BS_coeff_h = -1 ; CS%id_BS_coeff_q = -1
  CS%id_Ah_h = -1 ; CS%id_Ah_q = -1 ; CS%id_Kh_h = -1 ; CS%id_Kh_q = -1
end subroutine disable_ebt

!> Laplacian and biharmonic Smagorinsky viscosities register and post all of the viscosity diagnostics
subroutine test_smag_diags(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(hv_state), target :: st
  type(accel_diag_ptrs) :: ADp

  call hv_setup(fx, st, "hv_diags_smag", [character(len=60) :: 'LAPLACIAN = True', 'BIHARMONIC = True', &
                'SMAGORINSKY_KH = True', 'SMAG_LAP_CONST = 0.15', 'SMAGORINSKY_AH = True', 'SMAG_BI_CONST = 0.06', &
                'KH = 1.0e3', 'AH = 1.0e12'], ADp)
  associate (CS => st%CS)
  call check(error, CS%id_normstress > 0 .and. CS%id_shearstress > 0 .and. CS%id_diffu > 0 .and. CS%id_diffv > 0, &
             .true., more="stresses and accelerations are registered")
  call check(error, CS%id_hf_diffu_2d > 0 .and. CS%id_hf_diffv_2d > 0 .and. CS%id_h_diffu > 0 .and. &
             CS%id_h_diffv > 0, .true., more="thickness-weighted accelerations are registered")
  call check(error, CS%id_intz_diffu_2d > 0 .and. CS%id_intz_diffv_2d > 0 .and. CS%id_diffu_visc_rem > 0 .and. &
             CS%id_diffv_visc_rem > 0, .true., more="vertically summed accelerations are registered")
  call check(error, CS%id_Ah_h > 0 .and. CS%id_Ah_q > 0 .and. CS%id_grid_Re_Ah > 0, .true., &
             more="biharmonic viscosities are registered")
  call check(error, CS%id_Kh_h > 0 .and. CS%id_Kh_q > 0 .and. CS%id_grid_Re_Kh > 0, .true., &
             more="Laplacian viscosities are registered")
  call check(error, CS%id_vort_xy_q > 0 .and. CS%id_div_xx_h > 0 .and. CS%id_sh_xy_q > 0 .and. CS%id_sh_xx_h > 0, &
             .true., more="strains are registered")
  call check(error, CS%id_FrictWork > 0 .and. CS%id_FrictWorkIntz > 0 .and. CS%id_FrictWork_bh > 0 .and. &
             CS%id_FrictWorkIntz_bh > 0, .true., more="frictional work is registered")
  call check(error, associated(ADp%diag_hfrac_u) .and. associated(ADp%diag_hv) .and. associated(ADp%visc_rem_v), &
             .true., more="the acceleration diagnostics are allocated")
  end associate
  call set_adp(fx, ADp)
  call run_twice(error, fx, st, ADp, disable_smag, "Smagorinsky")
  call hv_finish(fx, st)
end subroutine test_smag_diags

!> The Leith+E viscosity registers its backscatter coefficients
subroutine test_leithy_diags(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(hv_state), target :: st
  type(accel_diag_ptrs) :: ADp

  call hv_setup(fx, st, "hv_diags_leithy", [character(len=60) :: 'LAPLACIAN = True', 'BIHARMONIC = True', &
                'USE_LEITHY = True', 'LEITH_BI_CONST = 1.0', 'AH = 1.0e5'], ADp)
  associate (CS => st%CS)
  call check(error, CS%id_BS_coeff_h > 0 .and. CS%id_BS_coeff_q > 0, .true., &
             more="backscatter coefficients are registered")
  call check(error, CS%id_Ah_h > 0 .and. CS%id_Kh_q > 0 .and. CS%id_vort_xy_q > 0, .true., &
             more="viscosities and vorticity are registered")
  end associate
  call run_twice(error, fx, st, ADp, disable_leithy, "Leith+E")
  call hv_finish(fx, st)
end subroutine test_leithy_diags

!> The MEKE backscatter registers the diagnostics of its kill switch
subroutine test_ebt_diags(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(hv_state), target :: st
  type(accel_diag_ptrs) :: ADp

  call hv_setup(fx, st, "hv_diags_ebt", [character(len=60) :: 'LAPLACIAN = True', 'BIHARMONIC = True', &
                'USE_MEKE = True', 'EY24_EBT_BS = True', 'KH = 1.0e3', 'AH = 1.0e16', 'KILL_SWITCH_COEF = 0.5', &
                'KILL_SWITCH_TIMESCALE = 100.0'], ADp)
  associate (CS => st%CS)
  call check(error, CS%id_visc_limit_h > 0 .and. CS%id_visc_limit_q > 0 .and. CS%id_visc_limit_h_frac > 0 .and. &
             CS%id_visc_limit_q_frac > 0 .and. CS%id_visc_limit_h_flag > 0 .and. CS%id_visc_limit_q_flag > 0, &
             .true., more="kill switch diagnostics are registered")
  call check(error, CS%id_BS_coeff_h > 0 .and. CS%id_BS_coeff_q > 0, .true., &
             more="backscatter coefficients are registered")
  end associate
  allocate(st%MEKE%Ku(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=-4.0e2*fx%US%m_to_L**2*fx%US%T_to_s)
  call run_twice(error, fx, st, ADp, disable_ebt, "MEKE backscatter")
  call hv_finish(fx, st)
end subroutine test_ebt_diags

end module MOM_hor_visc_diags_tests
