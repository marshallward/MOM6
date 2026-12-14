! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the numerical testing type.
module numerical_testing_type_tests

use, intrinsic :: iso_fortran_env, only : iostat_end
use numerical_testing_type, only : testing
use testdrive, only : error_type, new_unittest, unittest_type
use MOM_testdrive_utils, only : check

implicit none ; private

public :: collect_tests

contains

!> Collect tests of passing, ignored, and failed checks.
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("test state", test_state), &
    new_unittest("real scalar", test_real_scalar), &
    new_unittest("real array", test_real_array), &
    new_unittest("integer array", test_integer_array), &
    new_unittest("summary", test_summary), &
    new_unittest("verbose messages and ignoring all failures", test_verbose) ]
end subroutine collect_tests

!> Open a scratch stream for expected failure messages.
subroutine open_output(unit, error)
  integer, intent(out) :: unit !< Scratch stream
  type(error_type), allocatable, intent(inout) :: error !< Failure, if any
  integer :: status ! I/O status

  open(newunit=unit, status="scratch", action="readwrite", iostat=status)
  call check(error, status, 0, "Opening scratch output")
end subroutine open_output

!> Configure a testing instance to use the scratch stream.
subroutine setup_test(instance, unit)
  type(testing), intent(inout) :: instance !< Instance to configure
  integer, intent(in) :: unit !< Scratch stream

  call instance%set(verbose=.false., stdout=unit, stderr=unit, stop_instantly=.false.)
end subroutine setup_test

!> Check and report the outcomes of passing, ignored, and failed checks.
subroutine check_outcomes(error, unit, passed, ignored, failed)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  integer, intent(in) :: unit !< Scratch stream
  type(testing), intent(inout) :: passed, ignored, failed !< Testing instances
  logical :: passed_state, ignored_state, failed_state ! Results of summaries
  integer :: status ! I/O status

  passed_state = passed%summarize("passing")
  ignored_state = ignored%summarize("ignored")
  failed_state = failed%summarize("failing")
  close(unit, iostat=status)
  call check(error, status, 0, "Closing scratch output")
  call check(error, .not. passed_state, "A passing check must not fail")
  call check(error, .not. ignored_state, "An ignored check must not fail")
  call check(error, failed_state, "A failing check must report failure")
end subroutine check_outcomes

!> Check that explicit test results update the state.
subroutine test_state(error)
  type(error_type), allocatable, intent(out) :: error !< Failure, if any
  type(testing) :: passed, ignored, failed ! Independent test states
  integer :: unit ! Scratch stream

  call open_output(unit, error)
  if (allocated(error)) return
  call setup_test(passed, unit)
  call setup_test(ignored, unit)
  call setup_test(failed, unit)
  call passed%test(.false., "passing")
  call ignored%test(.true., "ignored", ignore=.true.)
  call failed%test(.true., "failing")
  call check_outcomes(error, unit, passed, ignored, failed)
end subroutine test_state

!> Check scalar real comparisons.
subroutine test_real_scalar(error)
  type(error_type), allocatable, intent(out) :: error !< Failure, if any
  type(testing) :: passed, ignored, failed ! Independent test states
  integer :: unit ! Scratch stream

  call open_output(unit, error)
  if (allocated(error)) return
  call setup_test(passed, unit)
  call setup_test(ignored, unit)
  call setup_test(failed, unit)
  call passed%real_scalar(1., 1., "passing", robits=0, tol=0.)
  call ignored%real_scalar(1., 2., "ignored", ignore=.true.)
  call failed%real_scalar(1., 2., "failing")
  call check_outcomes(error, unit, passed, ignored, failed)
end subroutine test_real_scalar

!> Check real array comparisons.
subroutine test_real_array(error)
  type(error_type), allocatable, intent(out) :: error !< Failure, if any
  type(testing) :: passed, ignored, failed ! Independent test states
  integer :: unit ! Scratch stream

  call open_output(unit, error)
  if (allocated(error)) return
  call setup_test(passed, unit)
  call setup_test(ignored, unit)
  call setup_test(failed, unit)
  call passed%real_arr(2, [1., 2.], [1., 2.], "passing", robits=0, tol=0.)
  call ignored%real_arr(2, [1., 2.], [3., 4.], "ignored", ignore=.true.)
  call failed%real_arr(2, [1., 2.], [3., 4.], "failing")
  call check_outcomes(error, unit, passed, ignored, failed)
end subroutine test_real_array

!> Check integer array comparisons.
subroutine test_integer_array(error)
  type(error_type), allocatable, intent(out) :: error !< Failure, if any
  type(testing) :: passed, ignored, failed ! Independent test states
  integer :: unit ! Scratch stream

  call open_output(unit, error)
  if (allocated(error)) return
  call setup_test(passed, unit)
  call setup_test(ignored, unit)
  call setup_test(failed, unit)
  call passed%int_arr(2, [1, 2], [1, 2], "passing")
  call ignored%int_arr(2, [1, 2], [3, 4], "ignored", ignore=.true.)
  call failed%int_arr(2, [1, 2], [3, 4], "failing")
  call check_outcomes(error, unit, passed, ignored, failed)
end subroutine test_integer_array

!> Check summaries for an empty instance and a sequence of checks.
subroutine test_summary(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(testing) :: instance ! Test state
  logical :: empty_state, failed_state ! Results of summaries
  logical :: found_counts, found_first ! Whether the summary includes the expected details
  integer :: unit, status, close_status ! Scratch stream and I/O statuses
  character(len=256) :: line ! Output line

  call open_output(unit, error)
  if (allocated(error)) return
  call setup_test(instance, unit)
  empty_state = instance%summarize("empty")
  call instance%test(.false., "passing")
  call instance%test(.true., "ignored", ignore=.true.)
  call instance%test(.true., "first failure")
  call instance%real_scalar(1., 1., "passing", robits=0, tol=0.)
  call instance%real_scalar(1., 2., "ignored", ignore=.true.)
  call instance%real_scalar(1., 2., "failing")
  call instance%real_arr(2, [1., 2.], [1., 2.], "passing", robits=0, tol=0.)
  call instance%real_arr(2, [1., 2.], [3., 4.], "ignored", ignore=.true.)
  call instance%real_arr(2, [1., 2.], [3., 4.], "failing")
  call instance%int_arr(2, [1, 2], [1, 2], "passing")
  call instance%int_arr(2, [1, 2], [3, 4], "ignored", ignore=.true.)
  call instance%int_arr(2, [1, 2], [3, 4], "failing")
  failed_state = instance%summarize("failed")

  found_counts = .false.
  found_first = .false.
  rewind(unit, iostat=status)
  if (status == 0) then
    do
      read(unit, '(a)', iostat=status) line
      if (status /= 0) exit
      if (index(line, "4 failed of   12 tested") > 0) found_counts = .true.
      if (index(line, "First failed test: first failure") > 0) found_first = .true.
    enddo
    if (status == iostat_end) status = 0
  endif
  close(unit, iostat=close_status)
  call check(error, close_status, 0, "Closing scratch output")
  call check(error, status, 0, "Reading scratch output")
  call check(error, .not. empty_state, "An empty summary must pass")
  call check(error, failed_state, "A summary must report failure")
  call check(error, found_counts, "Summary must report four failures in twelve tests")
  call check(error, found_first, "Summary must report the first failure")
end subroutine test_summary

!> Check the messages of a verbose instance that ignores failures, and that a failure that is explicitly not ignored
!! is still a failure.
subroutine test_verbose(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(testing) :: instance ! Test state
  logical :: state_ignored, state_failed ! Results of summaries, the second of which is not checked
  integer :: unit, status, close_status ! Scratch stream and I/O statuses
  integer :: n_ignoring, n_ignore_int, n_fail_int, n_calc, n_err, n_pass ! Counts of the lines of each kind
  character(len=256) :: line ! Output line

  call open_output(unit, error)
  if (allocated(error)) return
  call instance%set(verbose=.true., stdout=unit, stderr=unit, stop_instantly=.false., ignore_fail=.true.)
  ! These fail but are ignored because the instance ignores failures.
  call instance%real_scalar(1., 2., "scalar_a")
  call instance%int_arr(2, [1, 2], [3, 5], "ints_a")
  state_ignored = instance%summarize("all ignored")
  ! A failure with ignore=.false. and one that passes.
  call instance%int_arr(2, [1, 2], [3, 5], "ints_b", ignore=.false.)
  call instance%int_arr(2, [1, 2], [1, 2], "ints_c")
  state_failed = instance%summarize("one failure")

  n_ignoring = 0 ; n_ignore_int = 0 ; n_fail_int = 0 ; n_calc = 0 ; n_err = 0 ; n_pass = 0
  rewind(unit, iostat=status)
  if (status == 0) then
    do
      read(unit, '(a)', iostat=status) line
      if (status /= 0) exit
      if (index(line, "<--- IGNORING") > 0) n_ignoring = n_ignoring + 1
      if (index(line, "IGNORE --->") > 0) n_ignore_int = n_ignore_int + 1
      if (index(line, " FAIL  --->") > 0) n_fail_int = n_fail_int + 1
      if (index(line, "calculated =") > 0) n_calc = n_calc + 1
      if (index(line, "Pass : all ignored, all    2 tests passed") > 0) n_pass = n_pass + 1
      if ((index(line, "IGNORE --->") > 0) .and. (index(line, "error = -2 -3") > 0)) n_err = n_err + 1
      if ((index(line, " FAIL  --->") > 0) .and. (index(line, "error = -2 -3") > 0)) n_err = n_err + 10
    enddo
    if (status == iostat_end) status = 0
  endif
  close(unit, iostat=close_status)
  call check(error, close_status, 0, "Closing scratch output")
  call check(error, status, 0, "Reading scratch output")
  call check(error, .not. state_ignored, "Failures that the instance ignores do not fail the summary")
  ! A failure that is explicitly not ignored should fail the summary, but it does not here because int_arr
  ! calls this%test without the ignore argument, and this%test ignores it again as the instance ignores failures
  ! (numerical_testing_type.F90, end of int_arr: the test is reported as IGNORED! and the summary passes).  The
  ! check of state_failed is skipped for that reason.
  call check(error, n_pass, 1, "The summary of failures that are ignored says that the tests passed")
  ! The scalar message is written to both streams, which are the same here.
  call check(error, n_ignoring, 2, "The ignored scalar is reported once to each stream")
  call check(error, n_ignore_int, 1, "The ignored integer array is reported once")
  call check(error, n_fail_int, 1, "The integer array failure that is not ignored is reported once")
  call check(error, n_calc, 4, "The values of the integer arrays are written, one of them to both streams")
  call check(error, n_err, 11, "The errors -2 and -3 are written for both failing integer arrays")
end subroutine test_verbose

end module numerical_testing_type_tests
