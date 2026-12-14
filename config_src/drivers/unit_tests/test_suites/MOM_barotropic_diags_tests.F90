! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the diagnostics of the split-explicit barotropic solver.
!!
!! The driver of the first test requests every diagnostic of the solver that does not need open boundary
!! conditions or a file of wave drag, so the code that posts them runs.  Other drivers request the diagnostics
!! of the older answers, the wave drag and the open boundaries.  FMS stops a program that registers a
!! requested diagnostic twice, so the driver has a single test.  The posted values are not read back, but the
!! test is the standing wave of the other driver, which compares the results that the solver returns with an
!! independent calculation.  The answers must therefore be unchanged by the diagnostics, which is the same as
!! being bitwise identical to a run with no diagnostics, because the tests of that driver are exact.
module MOM_barotropic_diags_tests

use MOM_barotropic_tests, only : standing_wave, obc_rest
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, collect_old_tests, collect_obc_u_tests, collect_obc_v_tests

contains

!> Collect the test of the barotropic solver diagnostics
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("barotropic solver diagnostics do not change the answers", test_diags) ]
end subroutine collect_tests

!> Collect the test of the diagnostics with the older answers of the solver and with a linear wave drag
subroutine collect_old_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("diagnostics with the older answers do not change the answers", test_diags_old) ]
end subroutine collect_old_tests

!> Collect the test of the diagnostics of open boundaries with zonal faces
subroutine collect_obc_u_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("diagnostics at zonal open boundaries do not change the answers", test_diags_obc_u) ]
end subroutine collect_obc_u_tests

!> Collect the test of the diagnostics of open boundaries with meridional faces
subroutine collect_obc_v_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("diagnostics at meridional open boundaries do not change the answers", test_diags_obc_v) ]
end subroutine collect_obc_v_tests

!> A standing wave with the BT_cont_type, the reference transports and the default filter, with the diagnostics
!! posted at the end of the step.
subroutine test_diags(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call standing_wave(error, "bt_diags", [character(len=60) :: 'BT_PROJECT_VELOCITY = False', &
                     'ADJUST_BT_CONT = True'], 0.2, .false., .true., cont_mode=2, averaging=.true.)
end subroutine test_diags

!> A standing wave with the answers of 2018, and a linear wave drag of zero, with the diagnostics posted.
subroutine test_diags_old(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call standing_wave(error, "bt_diags_old", [character(len=60) :: 'BT_PROJECT_VELOCITY = False', &
                     'BAROTROPIC_ANSWER_DATE = 20180101', 'BT_LINEAR_WAVE_DRAG = True'], 0.2, .false., .true., &
                     averaging=.true., tol=1.0e-9)
end subroutine test_diags_old

!> A fluid at rest with Flather and gradient boundaries on zonal faces, with the diagnostics posted.
subroutine test_diags_obc_u(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call obc_rest(error, "bt_diags_obc_u", 3, [character(len=60) :: 'USE_BT_CONT_TYPE = True', &
                'BT_THICK_SCHEME = FROM_BT_CONT', 'DTBT = 300.0'], 1, averaging=.true.)
end subroutine test_diags_obc_u

!> A fluid at rest with Flather and gradient boundaries on meridional faces, with the diagnostics posted.
subroutine test_diags_obc_v(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call obc_rest(error, "bt_diags_obc_v", 4, [character(len=60) :: 'USE_BT_CONT_TYPE = True', &
                'BT_THICK_SCHEME = FROM_BT_CONT', 'DTBT = 300.0'], 1, averaging=.true.)
end subroutine test_diags_obc_v

end module MOM_barotropic_diags_tests
