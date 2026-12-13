! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Helpers shared by the test-drive unit test suites.
module MOM_testdrive_utils

use, intrinsic :: iso_fortran_env, only : error_unit, output_unit, int32, int64
use, intrinsic :: ieee_arithmetic, only : ieee_is_nan
use MOM_error_handler, only : MOM_error, FATAL
use netcdf, only : NF90_NOERR, nf90_strerror
use testdrive, only : td_check => check, collect_interface, error_type, get_argument, run_selected
use testdrive, only : run_testsuite, test_failed, to_string, unittest_type

implicit none ; private

public :: collect_error, run_unit_test_driver, check, check_real, check_real_array, check_int_array, fail
public :: check_ulp_accuracy, set_failure_hook, to_string, remove_file, remove_files, nc_check
public :: default_rel_tol

integer, parameter :: realquad = selected_real_kind(p=30, r=300)
  !< Potential real128 precision kind.  If unavailable, this will be negative.
integer, parameter :: realq = merge(realquad, kind(1.), realquad >= 0.)
  !< Real128 if it is available, or otherwise the default real kind

!> Check a condition or compare a value against the expected value, with the same arguments as the
!! check() from test-drive.  Unlike test-drive's check(), a failure is added to any failures
!! already recorded in error, so that a test runs all of its checks and reports every failure.
!! All of the checks and fail() in this module accumulate their failures in this way.  A comparison
!! of real values also differs from test-drive's: without a tolerance it is relative, to within
!! default_rel_tol, and a NaN in either value always fails.
interface check
  module procedure check_true, check_logical, check_int32, check_int64, check_string, check_float
end interface check

!> The relative tolerance of a comparison of real values for which no tolerance is given [nondim].
!! This allows for a few units in the last place of rounding differences, and so for differences in
!! the order of operations, but does not allow a value of 0 to differ from 0.
real, parameter :: default_rel_tol = 4.0 * epsilon(1.0)

!> The interface of a routine that is called before a driver stops because a test has failed
abstract interface
  subroutine failure_hook_interface()
  end subroutine failure_hook_interface
end interface

!> A routine called before a driver stops because a test has failed, such as one that stops MPI and FMS
procedure(failure_hook_interface), pointer :: failure_hook => NULL()

contains

!> Set a routine that is called before a driver stops because a test has failed, so that the program can
!! release what it has started, such as MPI and FMS.
subroutine set_failure_hook(hook)
  procedure(failure_hook_interface) :: hook !< The routine to call before stopping

  failure_hook => hook
end subroutine set_failure_hook

!> Call the failure hook, if there is one, and stop with status 1.
subroutine stop_failed()
  if (associated(failure_hook)) call failure_hook()
  stop 1
end subroutine stop_failed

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
      call stop_failed()
    endif
  endif

  if (status > 0) then
    write(error_unit, '(i0,a)') status, " test(s) failed in "//program_name
    call stop_failed()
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

!> Check that a real value matches the expected value to within a tolerance, which is absolute if
!! thr is given and rel is not true, and otherwise relative to the expected value.  With no
!! tolerance the values must agree to within default_rel_tol.  A NaN in either value fails.
subroutine check_float(error, actual, expected, message, more, thr, rel)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  real,                       intent(in) :: actual   !< The value being tested [A]
  real,                       intent(in) :: expected !< The expected value [A]
  character(len=*), optional, intent(in) :: message  !< A message to use in place of the default
  character(len=*), optional, intent(in) :: more     !< Context added to any failure message
  real,             optional, intent(in) :: thr      !< The tolerance for differences [A], or [nondim] if
                                                     !! rel is true.  By default the tolerance is relative,
                                                     !! default_rel_tol, so a value of 0 must be exact.
  logical,          optional, intent(in) :: rel      !< If true, thr is relative to the expected value
  ! Local variables
  real :: tol    ! The largest difference that passes [A]
  real :: diff   ! The difference between the actual and expected values [A]
  logical :: relative ! True if the tolerance is relative to the expected value

  if (present(thr)) then
    tol = thr
    relative = .false. ; if (present(rel)) relative = rel
  else
    tol = default_rel_tol
    relative = .true.
  endif
  if (relative) tol = tol * abs(expected)
  diff = abs(actual - expected)

  ! A NaN in either value fails, as any comparison with a NaN is false.
  if (.not.(diff <= tol)) then
    if (present(message)) then
      call fail(error, message, more)
    else
      call fail(error, "Floating point value mismatch", "expected "//to_string(expected)//" but got "// &
                to_string(actual)//" (difference "//to_string(diff)//", tolerance "//to_string(tol)//")", more)
    endif
  endif
end subroutine check_float

!> Check that a real value matches the expected value to within a tolerance, with a failure message
!! that says so if the value being tested is a NaN.
subroutine check_real(error, actual, expected, more, thr, rel)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  real,                       intent(in)  :: actual   !< The value being tested [A]
  real,                       intent(in)  :: expected !< The expected value [A]
  character(len=*), optional, intent(in)  :: more     !< Context added to any failure message
  real,             optional, intent(in)  :: thr      !< The tolerance for differences [A], or [nondim]
                                                      !! if rel is true.  By default the tolerance is
                                                      !! relative, default_rel_tol.
  logical,          optional, intent(in)  :: rel      !< If true, thr is relative to the expected value

  if (ieee_is_nan(actual)) then
    call fail(error, "NaN found where a real value was expected", "expected "//to_string(expected), more)
  else
    call check_float(error, actual, expected, more=more, thr=thr, rel=rel)
  endif
end subroutine check_real

!> Check that every element of a real array matches the expected values to within an absolute
!! tolerance.  Any NaN in either array is a failure.  The failure message gives the number of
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
    if (.not.(abs(actual(n) - expected(n)) <= tol)) then  ! This is true for a NaN in either array.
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
  x_max_abs = 0. ; x_max_rel = 0. ; x_max_ulp = 0.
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
    ! A NaN result is as wrong as a result can be.
    if (ieee_is_nan(val(i))) ulp_err = huge(1.0)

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
  print '(2x,"max ULP err (vs quad):", t25, ES12.5, " at input = ", ES14.5E3)', &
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
    if (.not.(max_ulp < max_ulp_tol)) &
      call fail(error, "Max ULP error exceeds tolerance", "the error is "//to_string(max_ulp)// &
                " ULP at input "//to_string(x_max_ulp)//", but the tolerance is "//to_string(max_ulp_tol))
  endif
end subroutine check_ulp_accuracy

!> Delete a file if it exists, as tests do with the files that they write, both before they write them
!! (FMS does not overwrite an existing netCDF file) and once they are done with them.
subroutine remove_file(filename)
  character(len=*), intent(in) :: filename !< The name of the file to delete
  ! Local variables
  logical :: there ! True if the file exists
  integer :: unit, ios ! A file unit and the status of opening the file

  inquire(file=trim(filename), exist=there)
  if (there) then
    open(newunit=unit, file=trim(filename), status='old', iostat=ios)
    if (ios == 0) close(unit, status='delete')
  endif
end subroutine remove_file

!> Delete each of a list of files that exists.
subroutine remove_files(filenames)
  character(len=*), intent(in) :: filenames(:) !< The names of the files to delete
  ! Local variables
  integer :: n ! A file index

  do n=1,size(filenames) ; call remove_file(filenames(n)) ; enddo
end subroutine remove_files

!> Stop with a fatal error if a netCDF call that writes or reads a test file has failed.
subroutine nc_check(status, context)
  integer,                    intent(in) :: status  !< The status that a netCDF call returned
  character(len=*), optional, intent(in) :: context !< What was being done, such as the file name

  if (status /= NF90_NOERR) then
    if (present(context)) then
      call MOM_error(FATAL, "Unit test netCDF error ("//trim(context)//"): "//trim(nf90_strerror(status)))
    else
      call MOM_error(FATAL, "Unit test netCDF error: "//trim(nf90_strerror(status)))
    endif
  endif
end subroutine nc_check

end module MOM_testdrive_utils
