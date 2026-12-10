! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Helpers shared by the test-drive unit test suites.
module MOM_testdrive_utils

use, intrinsic :: iso_fortran_env, only : error_unit, output_unit
use, intrinsic :: ieee_arithmetic, only : ieee_is_nan
use testdrive, only : check, collect_interface, error_type, get_argument, run_selected, run_testsuite
use testdrive, only : test_failed, to_string, unittest_type

implicit none ; private

public :: collect_error, run_unit_test_driver, check_real, check_real_array

contains

!> Run a test-drive suite from a unit test driver program.
!!
!! With no command-line argument every test in the suite is run.  With a test name as the first
!! argument only that test is run, so that a harness such as CTest can register each test
!! separately.  With --list the names of the tests are written to stdout, one per line.
!! Test reports go to stdout.  If any test fails, or the named test does not exist, a summary is
!! written to stderr and the program stops with status 1.
subroutine run_unit_test_driver(collect, program_name)
  procedure(collect_interface) :: collect !< Collects the tests in the suite
  character(len=*), intent(in) :: program_name !< The name of the driver program, used in messages
  ! Local variables
  type(unittest_type), allocatable :: tests(:) ! The tests in the suite
  character(len=:), allocatable :: arg ! The first command-line argument, if present
  integer :: status ! The number of failed tests, or negative if the named test does not exist
  integer :: n ! The index of a test

  status = 0
  call get_argument(1, arg)

  if (.not.allocated(arg)) then
    call run_testsuite(collect, output_unit, status, parallel=.false.)
  elseif (arg == "--list") then
    call collect(tests)
    do n = 1, size(tests)
      write(output_unit, '(a)') tests(n)%name
    enddo
  else
    call run_selected(collect, arg, output_unit, status)
    if (status < 0) then
      write(error_unit, '(a)') program_name//": there is no test named '"//arg//"'"
      stop 1
    endif
  endif

  if (status > 0) then
    write(error_unit, '(i0,a)') status, " test(s) failed in "//program_name
    stop 1
  endif
end subroutine run_unit_test_driver

!> Add the result of one check to the accumulated error for a test, so that a test runs all of
!! its checks and reports every failure rather than stopping at the first one.
subroutine collect_error(error, check_error)
  type(error_type), allocatable, intent(inout) :: error       !< Accumulated failures for the test
  type(error_type), allocatable, intent(inout) :: check_error !< Result of the latest check,
                                                              !! deallocated on return
  ! Local variables
  type(error_type) :: passed ! A default-initialized error, used only for its success code

  if (.not.allocated(check_error)) return

  if (.not.allocated(error)) then
    call move_alloc(check_error, error)
    return
  endif

  error%message = error%message // new_line("a") // repeat(" ", 11) // check_error%message
  ! Mark this failure as handled, as otherwise test-drive stops the run when it is deallocated.
  check_error%stat = passed%stat
  deallocate(check_error)
end subroutine collect_error

!> Check that a real value matches the expected value to within a tolerance.
!!
!! Unlike the check() from test-drive, this fails if the value being tested is a NaN, whereas
!! test-drive's comparison of a NaN against a threshold never fails.
subroutine check_real(error, actual, expected, more, thr, rel)
  type(error_type), allocatable, intent(out) :: error !< Failure, if any
  real,                       intent(in)  :: actual   !< The value being tested [A]
  real,                       intent(in)  :: expected !< The expected value [A]
  character(len=*), optional, intent(in)  :: more     !< Context added to any failure message
  real,             optional, intent(in)  :: thr      !< The tolerance for differences, by default
                                                      !! epsilon of the expected value [A] or
                                                      !! [nondim] if rel is true
  logical,          optional, intent(in)  :: rel      !< If true, thr is a relative tolerance

  if (ieee_is_nan(actual)) then
    call test_failed(error, "NaN found where a real value was expected", &
                     "expected "//to_string(expected), more)
    return
  endif
  call check(error, actual, expected, more=more, thr=thr, rel=rel)
end subroutine check_real

!> Check that every element of a real array matches the expected values to within an absolute
!! tolerance.  Any NaN in the tested array is a failure.  The failure message gives the number of
!! mismatched elements and the values at the first of them.
subroutine check_real_array(error, actual, expected, more, thr)
  type(error_type), allocatable, intent(out) :: error   !< Failure, if any
  real,                       intent(in)  :: actual(:)   !< The values being tested [A]
  real,                       intent(in)  :: expected(:) !< The expected values [A]
  character(len=*), optional, intent(in)  :: more       !< Context added to any failure message
  real,             optional, intent(in)  :: thr        !< The absolute tolerance for differences,
                                                        !! by default 0 [A]
  ! Local variables
  real :: tol ! The tolerance for differences [A]
  integer :: n, n_bad, first_bad ! An index, the number of mismatches, and the first mismatch

  if (size(actual) /= size(expected)) then
    call test_failed(error, "Array size mismatch", "expected "//to_string(size(expected))// &
                     " elements but got "//to_string(size(actual)), more)
    return
  endif

  tol = 0.0 ; if (present(thr)) tol = thr
  n_bad = 0 ; first_bad = 0
  do n = 1, size(actual)
    if (ieee_is_nan(actual(n)) .or. (abs(actual(n) - expected(n)) > tol)) then
      n_bad = n_bad + 1
      if (first_bad == 0) first_bad = n
    endif
  enddo

  if (n_bad > 0) call test_failed(error, "Real array mismatch", &
      to_string(n_bad)//" of "//to_string(size(actual))//" elements differ; the first is element "// &
      to_string(first_bad)//", expected "//to_string(expected(first_bad))//" but got "// &
      to_string(actual(first_bad)), more)
end subroutine check_real_array

end module MOM_testdrive_utils
