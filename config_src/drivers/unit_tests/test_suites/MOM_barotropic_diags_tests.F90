! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the diagnostics of the split-explicit barotropic solver.
!!
!! The driver that runs this test requests every diagnostic of the solver that does not need open boundary
!! conditions or a file of wave drag, so the code that posts them runs.  FMS stops a program that registers a
!! requested diagnostic twice, so the driver has a single test.  The posted values are not read back, but the
!! test is the standing wave of the other driver, which compares the results that the solver returns with an
!! independent calculation.  The answers must therefore be unchanged by the diagnostics, which is the same as
!! being bitwise identical to a run with no diagnostics, because the tests of that driver are exact.
module MOM_barotropic_diags_tests

use MOM_barotropic_tests, only : standing_wave
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

contains

!> Collect the test of the barotropic solver diagnostics
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("barotropic solver diagnostics do not change the answers", test_diags) ]
end subroutine collect_tests

!> A standing wave with the BT_cont_type, the reference transports and the default filter, with the diagnostics
!! posted at the end of the step.
subroutine test_diags(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call standing_wave(error, "bt_diags", [character(len=60) :: 'BT_PROJECT_VELOCITY = False', &
                     'ADJUST_BT_CONT = True'], 0.2, .false., .true., cont_mode=2, averaging=.true.)
end subroutine test_diags

end module MOM_barotropic_diags_tests
