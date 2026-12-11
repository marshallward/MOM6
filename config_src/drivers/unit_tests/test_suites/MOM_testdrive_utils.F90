! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Helpers shared by the test-drive unit test suites.
module MOM_testdrive_utils

use, intrinsic :: iso_fortran_env, only : error_unit, output_unit, int32, int64
use, intrinsic :: ieee_arithmetic, only : ieee_is_nan
use testdrive, only : td_check => check, collect_interface, error_type, get_argument, run_selected
use testdrive, only : run_testsuite, test_failed, to_string, unittest_type

implicit none ; private

public :: collect_error, run_unit_test_driver, check, check_real, check_real_array, check_int_array, fail
public :: check_ulp_accuracy

integer, parameter :: realquad = selected_real_kind(p=30, r=300)
  !< Potential real128 precision kind.  If unavailable, this will be negative.
integer, parameter :: realq = merge(realquad, kind(1.), realquad >= 0.)
  !< Real128 if it is available, or otherwise the default real kind

!> Check a condition or compare a value against the expected value, with the same arguments as the
!! check() from test-drive.  Unlike test-drive's check(), a failure is added to any failures
!! already recorded in error, so that a test runs all of its checks and reports every failure.
!! All of the checks and fail() in this module accumulate their failures in this way.
interface check
  module procedure check_true, check_logical, check_int32, check_int64, check_string, check_float
end interface check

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

!> Record a failure, adding it to any failures already recorded.
subroutine fail(error, message, more, and_more)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  character(len=*),           intent(in) :: message  !< The failure message
  character(len=*), optional, intent(in) :: more     !< Another line of the failure message
  character(len=*), optional, intent(in) :: and_more !< Another line of the failure message
  ! Local variables
  type(error_type), allocatable :: err ! The new failure

  call test_failed(err, message, more, and_more)
  call collect_error(error, err)
end subroutine fail

!> Check that a logical expression is true.
subroutine check_true(error, expression, message, more)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  logical,                    intent(in) :: expression !< The condition being tested
  character(len=*), optional, intent(in) :: message    !< A message to use in place of the default
  character(len=*), optional, intent(in) :: more       !< Context added to any failure message
  ! Local variables
  type(error_type), allocatable :: err ! The result of this check

  call td_check(err, expression, message, more)
  call collect_error(error, err)
end subroutine check_true

!> Check that a logical value matches the expected value.
subroutine check_logical(error, actual, expected, message, more)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  logical,                    intent(in) :: actual   !< The value being tested
  logical,                    intent(in) :: expected !< The expected value
  character(len=*), optional, intent(in) :: message  !< A message to use in place of the default
  character(len=*), optional, intent(in) :: more     !< Context added to any failure message
  ! Local variables
  type(error_type), allocatable :: err ! The result of this check

  call td_check(err, actual, expected, message, more)
  call collect_error(error, err)
end subroutine check_logical

!> Check that a 32-bit integer matches the expected value.
subroutine check_int32(error, actual, expected, message, more)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  integer(kind=int32),        intent(in) :: actual   !< The value being tested
  integer(kind=int32),        intent(in) :: expected !< The expected value
  character(len=*), optional, intent(in) :: message  !< A message to use in place of the default
  character(len=*), optional, intent(in) :: more     !< Context added to any failure message
  ! Local variables
  type(error_type), allocatable :: err ! The result of this check

  call td_check(err, actual, expected, message, more)
  call collect_error(error, err)
end subroutine check_int32

!> Check that a 64-bit integer matches the expected value.
subroutine check_int64(error, actual, expected, message, more)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  integer(kind=int64),        intent(in) :: actual   !< The value being tested
  integer(kind=int64),        intent(in) :: expected !< The expected value
  character(len=*), optional, intent(in) :: message  !< A message to use in place of the default
  character(len=*), optional, intent(in) :: more     !< Context added to any failure message
  ! Local variables
  type(error_type), allocatable :: err ! The result of this check

  call td_check(err, actual, expected, message, more)
  call collect_error(error, err)
end subroutine check_int64

!> Check that a string matches the expected string.
subroutine check_string(error, actual, expected, message, more)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  character(len=*),           intent(in) :: actual   !< The string being tested
  character(len=*),           intent(in) :: expected !< The expected string
  character(len=*), optional, intent(in) :: message  !< A message to use in place of the default
  character(len=*), optional, intent(in) :: more     !< Context added to any failure message
  ! Local variables
  type(error_type), allocatable :: err ! The result of this check

  call td_check(err, actual, expected, message, more)
  call collect_error(error, err)
end subroutine check_string

!> Check that a real value matches the expected value to within a tolerance, using test-drive's
!! comparison, which never fails for a NaN compared against a tolerance.  Use check_real() to
!! also fail on a NaN.
subroutine check_float(error, actual, expected, message, more, thr, rel)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  real,                       intent(in) :: actual   !< The value being tested [A]
  real,                       intent(in) :: expected !< The expected value [A]
  character(len=*), optional, intent(in) :: message  !< A message to use in place of the default
  character(len=*), optional, intent(in) :: more     !< Context added to any failure message
  real,             optional, intent(in) :: thr      !< The tolerance for differences, by default
                                                     !! epsilon of the expected value [A] or
                                                     !! [nondim] if rel is true
  logical,          optional, intent(in) :: rel      !< If true, thr is a relative tolerance
  ! Local variables
  type(error_type), allocatable :: err ! The result of this check

  call td_check(err, actual, expected, message, more, thr, rel)
  call collect_error(error, err)
end subroutine check_float

!> Check that a real value matches the expected value to within a tolerance.
!!
!! Unlike the check() from test-drive, this fails if the value being tested is a NaN, whereas
!! test-drive's comparison of a NaN against a threshold never fails.
subroutine check_real(error, actual, expected, more, thr, rel)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  real,                       intent(in)  :: actual   !< The value being tested [A]
  real,                       intent(in)  :: expected !< The expected value [A]
  character(len=*), optional, intent(in)  :: more     !< Context added to any failure message
  real,             optional, intent(in)  :: thr      !< The tolerance for differences, by default
                                                      !! epsilon of the expected value [A] or
                                                      !! [nondim] if rel is true
  logical,          optional, intent(in)  :: rel      !< If true, thr is a relative tolerance

  if (ieee_is_nan(actual)) then
    call fail(error, "NaN found where a real value was expected", "expected "//to_string(expected), more)
  else
    call check_float(error, actual, expected, more=more, thr=thr, rel=rel)
  endif
end subroutine check_real

!> Check that every element of a real array matches the expected values to within an absolute
!! tolerance.  Any NaN in the tested array is a failure.  The failure message gives the number of
!! mismatched elements and the values at the first of them.
subroutine check_real_array(error, actual, expected, more, thr)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  real,                       intent(in)  :: actual(:)   !< The values being tested [A]
  real,                       intent(in)  :: expected(:) !< The expected values [A]
  character(len=*), optional, intent(in)  :: more       !< Context added to any failure message
  real,             optional, intent(in)  :: thr        !< The absolute tolerance for differences,
                                                        !! by default 0 [A]
  ! Local variables
  real :: tol ! The tolerance for differences [A]
  integer :: n, n_bad, first_bad ! An index, the number of mismatches, and the first mismatch

  if (size(actual) /= size(expected)) then
    call fail(error, "Array size mismatch", "expected "//to_string(size(expected))// &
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

  if (n_bad > 0) call fail(error, "Real array mismatch", &
      to_string(n_bad)//" of "//to_string(size(actual))//" elements differ; the first is element "// &
      to_string(first_bad)//", expected "//to_string(expected(first_bad))//" but got "// &
      to_string(actual(first_bad)), more)
end subroutine check_real_array

!> Check that every element of an integer array matches the expected values.  The failure message
!! gives the number of mismatched elements and the values at the first of them.
subroutine check_int_array(error, actual, expected, more)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  integer,                    intent(in) :: actual(:)   !< The values being tested
  integer,                    intent(in) :: expected(:) !< The expected values
  character(len=*), optional, intent(in) :: more        !< Context added to any failure message
  ! Local variables
  integer :: n, n_bad, first_bad ! An index, the number of mismatches, and the first mismatch

  if (size(actual) /= size(expected)) then
    call fail(error, "Integer array size mismatch", "expected "//to_string(size(expected))// &
              " elements but got "//to_string(size(actual)), more)
    return
  endif

  n_bad = 0 ; first_bad = 0
  do n = 1, size(actual)
    if (actual(n) /= expected(n)) then
      n_bad = n_bad + 1
      if (first_bad == 0) first_bad = n
    endif
  enddo

  if (n_bad > 0) call fail(error, "Integer array mismatch", &
      to_string(n_bad)//" of "//to_string(size(actual))//" elements differ; the first is element "// &
      to_string(first_bad)//", expected "//to_string(expected(first_bad))//" but got "// &
      to_string(actual(first_bad)), more)
end subroutine check_int_array

!> Compute the function accuracy relative to a real128-precision reference.
!! Absolute, relative, and ULP error is computed, as well as the number of
!! points above 0.5 and 1 ULP.  An error is raised if any point exceeds the
!! optionally prescribed maximum ULP tolerance.
subroutine check_ulp_accuracy(error, x, val, ref, max_ulp_tol)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any

  real, intent(in) :: x(:)
    !< Input grid [nondim]
  real, intent(in) :: val(:)
    !< Results [nondim]
  real(kind=realq), intent(in) :: ref(:)
    !< Quad reference [nondim]
  real, optional, intent(in) :: max_ulp_tol
    !< ULP tolerance [nondim]

  real(kind=realq) :: err, rel_err, ulp_err
    ! Absolute, relative, and ULP errors [nondim]

  real :: max_abs_err, max_rel_err, max_ulp
    ! Maximum absolute, relative, and ULP errors [nondim]
  real :: sum_abs_err, sum_rel_err, sum_sq_err
    ! Sums of absolute, relative, and squared errors [nondim]
  real :: x_max_abs, x_max_rel, x_max_ulp
    ! Inputs at maximum absolute, relative, and ULP errors [nondim]
  real :: ulp_val
    ! Reference spacing [nondim]

  integer :: count_exact, count_half_ulp, count_one_ulp
  integer :: i, npts

  npts = size(x)

  ! Initialize statistics
  max_abs_err = 0.
  max_rel_err = 0.
  max_ulp = 0.
  sum_abs_err = 0.
  sum_rel_err = 0.
  sum_sq_err = 0.
  count_exact = 0
  count_half_ulp = 0
  count_one_ulp = 0

  do i = 1, npts
    ! Absolute error
    err = abs(real(val(i), realq) - ref(i))

    sum_abs_err = sum_abs_err + err
    sum_sq_err = sum_sq_err + err * err

    ! Update max error
    if (err > max_abs_err) then
      max_abs_err = err
      x_max_abs = x(i)
    endif

    ! Relative error

    if (ref(i) /= 0.) then
      rel_err = err / abs(ref(i))

      sum_rel_err = sum_rel_err + rel_err

      if (rel_err > max_rel_err) then
        max_rel_err = rel_err
        x_max_rel = x(i)
      endif
    endif

    ! Report error relative to ULP

    ulp_val = spacing(real(ref(i)))
    ulp_err = abs(val(i) - ref(i)) / ulp_val

    if (ulp_err > max_ulp) then
      max_ulp = ulp_err
      x_max_ulp = x(i)
    endif

    if (ulp_err < 0.5) count_exact = count_exact + 1
    if (ulp_err >= 0.5) count_half_ulp = count_half_ulp + 1
    if (ulp_err >= 1.0) count_one_ulp = count_one_ulp + 1
  enddo

  print '(2x,"Tested ", i0, " points")', npts

  ! NOTE: Floats use t25 assuming a positive sign as blank
  print '(2x,"max abs err:", t25, ES12.5, " at input = ", ES14.5E3)', &
      max_abs_err, x_max_abs
  print '(2x,"max rel err:", t25, ES12.5, " at input = ", ES14.5E3)', &
      max_rel_err, x_max_rel
  print '(2x,"max ULP err (vs quad):", t26, f12.10, " at input = ", ES14.5E3)', &
      max_ulp, x_max_ulp
  print '(2x,"mean abs err:", t25, ES12.5)', sum_abs_err / npts
  print '(2x,"mean rel err:", t25, ES12.5)', sum_rel_err / npts
  print '(2x,"RMS err:", t25, ES12.5)', sqrt(sum_sq_err / npts)

  print '(2x,"correct (<0.5 ULP):", t25, i0, 1x, "(", f6.2, "%)")', &
      count_exact, 100. * count_exact / npts
  print '(2x,"above 0.5 ULP:", t26, i0, 1x, "(", f6.2, "%)")', &
      count_half_ulp, 100. * count_half_ulp / npts
  print '(2x,"above 1 ULP:", t26, i0, 1x, "(", f6.2, "%)")', &
      count_one_ulp, 100. * count_one_ulp / npts

  if (present(max_ulp_tol)) then
    call check(error, max_ulp < max_ulp_tol, "Max ULP error exceeds tolerance")
  endif
end subroutine check_ulp_accuracy

end module MOM_testdrive_utils
