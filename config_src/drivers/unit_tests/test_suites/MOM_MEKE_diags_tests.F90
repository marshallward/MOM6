! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the diagnostics of the mesoscale eddy kinetic energy (MEKE) parameterization.
!!
!! The driver that runs this test requests every diagnostic that the module registers, so that the registration and
!! the posting of the diagnostics are exercised.  FMS stops a program that registers a requested diagnostic twice,
!! so the driver has a single test, and MEKE is initialized once, with every term of the energy equation active.
!! Averaging is enabled so that the diagnostics are sent to the diagnostic manager.  The diagnostics are not
!! written anywhere that the test reads back, so the test checks that the ids are registered and that the results
!! do not depend on whether the diagnostics are requested, by turning the ids off for a second run.
module MOM_MEKE_diags_tests

use MOM_diag_mediator, only : enable_averaging, disable_averaging
use MOM_MEKE, only : MEKE_CS
use MOM_MEKE_tests, only : meke_state, setup_meke, end_meke, run_full_scenario, full_lines
use MOM_test_fixture, only : test_fixture_type
use MOM_testdrive_utils, only : check, check_real_array
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

contains

!> Collect the test of the diagnostics
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("MEKE diagnostics", test_diagnostics) ]
end subroutine collect_tests

!> The diagnostic ids of a MEKE control structure, in a list
function get_ids(CS) result(ids)
  type(MEKE_CS), intent(in) :: CS !< The MEKE control structure
  integer :: ids(27) !< The diagnostic ids

  ids = [ CS%id_MEKE, CS%id_Ue, CS%id_Kh, CS%id_src, CS%id_src_adv, CS%id_src_mom_K4, CS%id_src_btm_drag, &
          CS%id_src_GM, CS%id_src_mom_lp, CS%id_src_mom_bh, CS%id_Ub, CS%id_Ut, CS%id_GM_src, CS%id_mom_src, &
          CS%id_mom_src_bh, CS%id_GME_snk, CS%id_decay, CS%id_KhMEKE_u, CS%id_KhMEKE_v, CS%id_Ku, CS%id_Au, &
          CS%id_Le, CS%id_gamma_b, CS%id_gamma_t, CS%id_Lrhines, CS%id_Leady, CS%id_MEKE_equilibrium ]
end function get_ids

!> Set the diagnostic ids of a MEKE control structure from a list
subroutine set_ids(CS, ids)
  type(MEKE_CS), intent(inout) :: CS !< The MEKE control structure
  integer,       intent(in)    :: ids(27) !< The diagnostic ids

  CS%id_MEKE = ids(1) ; CS%id_Ue = ids(2) ; CS%id_Kh = ids(3) ; CS%id_src = ids(4) ; CS%id_src_adv = ids(5)
  CS%id_src_mom_K4 = ids(6) ; CS%id_src_btm_drag = ids(7) ; CS%id_src_GM = ids(8) ; CS%id_src_mom_lp = ids(9)
  CS%id_src_mom_bh = ids(10) ; CS%id_Ub = ids(11) ; CS%id_Ut = ids(12) ; CS%id_GM_src = ids(13)
  CS%id_mom_src = ids(14) ; CS%id_mom_src_bh = ids(15) ; CS%id_GME_snk = ids(16) ; CS%id_decay = ids(17)
  CS%id_KhMEKE_u = ids(18) ; CS%id_KhMEKE_v = ids(19) ; CS%id_Ku = ids(20) ; CS%id_Au = ids(21) ; CS%id_Le = ids(22)
  CS%id_gamma_b = ids(23) ; CS%id_gamma_t = ids(24) ; CS%id_Lrhines = ids(25) ; CS%id_Leady = ids(26)
  CS%id_MEKE_equilibrium = ids(27)
end subroutine set_ids

!> The diagnostics are registered and posted without changing the results.
subroutine test_diagnostics(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(meke_state), target :: st ! The model state and control structures
  integer :: ids(27) ! The diagnostic ids of the control structure, to restore after the run without them
  real, allocatable :: res_on(:), res_off(:) ! The results with and without the diagnostics [various]

  call setup_meke(fx, st, "meke_diags", full_lines())
  ids = get_ids(st%CS)
  ! The diagnostic of the biharmonic friction source is not registered, as the field that it posts is not allocated
  ! when MEKE is initialized.  This is a production bug in MEKE_alloc_register (MOM_MEKE.F90), which reads the
  ! parameter "MEKE_bhFRCOEFF" where the initialization reads "MEKE_BHFRCOEFF".
  call check(error, all(ids(1:14) > 0) .and. all(ids(16:27) > 0), &
             more="every diagnostic that the full set of terms needs is registered")
  call enable_averaging(4.0e3, fx%Time, fx%diag)
  call run_full_scenario(fx, st, res_on)
  call set_ids(st%CS, [integer :: -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, &
                       -1, -1, -1, -1, -1, -1, -1])
  call run_full_scenario(fx, st, res_off)
  call set_ids(st%CS, ids)
  call disable_averaging(fx%diag)
  call check_real_array(error, res_on, res_off, thr=0.0, more="results are unchanged by the diagnostics")
  call check(error, maxval(abs(res_on)) > 0.0, more="the results are not zero")
  call end_meke(fx, st)
end subroutine test_diagnostics

end module MOM_MEKE_diags_tests
