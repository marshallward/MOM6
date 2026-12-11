! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Test-drive unit tests for MOM_intrinsic_functions
module MOM_intrinsic_functions_tests

use, intrinsic :: ieee_arithmetic, only : ieee_value
use, intrinsic :: ieee_arithmetic, only : ieee_signaling_nan
use, intrinsic :: ieee_arithmetic, only : ieee_positive_inf, ieee_negative_inf
use, intrinsic :: ieee_arithmetic, only : ieee_quiet_nan
use, intrinsic :: ieee_exceptions, only : ieee_set_flag, ieee_get_flag
use, intrinsic :: ieee_exceptions, only : ieee_support_flag
use, intrinsic :: ieee_exceptions, only : ieee_all
use, intrinsic :: ieee_exceptions, only : ieee_invalid, ieee_overflow
use, intrinsic :: ieee_exceptions, only : ieee_underflow, ieee_inexact
use, intrinsic :: ieee_exceptions, only : ieee_divide_by_zero

use testdrive, only : check, error_type, new_unittest, skip_test, unittest_type
use MOM_testdrive_utils, only : check_real, collect_error
use MOM_intrinsic_functions, only : cuberoot, exp_repro, log_repro
use MOM_exp_repro_tests, only : collect_exp_repro_tests
use MOM_log_repro_tests, only : collect_log_repro_tests

implicit none ; private

public :: collect_tests

real, parameter :: log_huge = 709.78271289338397
  !< log(huge()) [nondim]
real, parameter :: log_tiny = -708.39641853226408
  !< log(tiny()) [nondim]

contains

!> Collect all of the tests of the functions in MOM_intrinsic_functions
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests
  ! Local variables
  type(unittest_type), allocatable :: exp_tests(:) ! The exp_repro tests
  type(unittest_type), allocatable :: log_tests(:) ! The log_repro tests
  type(unittest_type), allocatable :: other_tests(:) ! The tests of cuberoot and of exp_repro with log_repro

  call collect_exp_repro_tests(exp_tests)
  call collect_log_repro_tests(log_tests)
  other_tests = [ &
    new_unittest("test_cuberoot_values", test_cuberoot_values), &
    new_unittest("test_cuberoot_sweep", test_cuberoot_sweep), &
    new_unittest("test_exp_log_inverse_property", test_exp_log_inverse_property), &
    new_unittest("test_ieee_flags_summary", test_ieee_flags_summary) ]
  tests = [exp_tests, log_tests, other_tests]
end subroutine collect_tests

!> True if the platform supports querying all of the IEEE exception flags used by these tests
logical function ieee_flags_supported()
  ieee_flags_supported = ieee_support_flag(ieee_overflow) &
      .and. ieee_support_flag(ieee_underflow) &
      .and. ieee_support_flag(ieee_inexact) &
      .and. ieee_support_flag(ieee_invalid) &
      .and. ieee_support_flag(ieee_divide_by_zero)
end function ieee_flags_supported

!> Check that the cube of cuberoot(val) closely matches val for a set of hand-picked values.
subroutine test_cuberoot_values(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: check_err ! The result of a single check
  real :: vals(10) ! Values to test, in arbitrary units [A]
  integer :: n

  vals = [1.2345678901234e9, -9.8765432109876e-21, 64.0, -0.5000000000001, 0.0, 1.0, 0.125, 0.965, &
          1.0 - epsilon(1.0), 1.0 - 0.5*epsilon(1.0)]
  do n = 1, size(vals)
    call check_real(check_err, vals(n) - cuberoot(vals(n))**3, 0., thr=2.0e-15*abs(vals(n)), &
                    more="val - cuberoot(val)**3 for val = "//real_string(vals(n)))
    call collect_error(error, check_err)
  enddo
end subroutine test_cuberoot_values

!> Check that the cube of cuberoot(val) closely matches val over a sweep of values spanning
!! many orders of magnitude and both signs.
subroutine test_cuberoot_sweep(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: check_err ! The result of a single check
  real :: testval  ! A test value for self-consistency testing [A]
  integer :: n

  testval = 1.0e-99
  do n = -160, 160
    call check_real(check_err, testval - cuberoot(testval)**3, 0., thr=2.0e-15*abs(testval), &
                    more="val - cuberoot(val)**3 for val = "//real_string(testval))
    call collect_error(error, check_err)
    testval = (-2.908 * (1.414213562373 + 1.2345678901234e-5*n)) * testval
  enddo
end subroutine test_cuberoot_sweep

!> Return a string with a real value to full precision
function real_string(val) result(str)
  real, intent(in) :: val !< The value to write [A]
  character(len=24) :: str !< The value as a string

  write(str, '(ES22.15)') val
end function real_string


!> Test the inverse property: log(exp(x)) = x
!!
!! This property test verifies that log_repro and exp_repro are consistent
!! over a moderate range, within floating-point tolerance.
subroutine test_exp_log_inverse_property(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: check_err ! The result of a single check

  integer, parameter :: npts = 1000
  real, parameter :: tol = 1.e-13
    ! Error tolerance [nondim]

  real :: x
    ! Test input [nondim]
  real :: log_exp_x
    ! Round-trip result [nondim]
  real :: err, max_err
    ! Error and maximum [nondim]
  real :: x_max
    ! Input at maximum error [nondim]
  integer :: i
  real :: seed
    ! Pseudo-random seed [nondim]

  max_err = 0.

  ! Use a simple deterministic sequence for reproducibility.
  seed = 0.975318642

  do i = 1, npts
    ! Generate pseudo-random values in a moderate range.
    seed = mod(seed * 1103515245. + 12345., 2.**31)
    x = (seed / 2.**31) * 20. - 10.

    log_exp_x = log_repro(exp_repro(x))

    if (x /= 0.) then
      err = abs(log_exp_x - x) / abs(x)
    else
      err = abs(log_exp_x - x)
    endif

    if (err > max_err) then
      max_err = err
      x_max = x
    endif
  enddo

  print '("Tested ", i0, " random x values")', npts
  print '("max rel err in log(exp(x)) vs x:", t52, ES12.5)', max_err
  print '("  at x = ", f10.6)', x_max

  call check(check_err, max_err < tol, "exp_repro/log_repro inverse property test failed")
  call collect_error(error, check_err)
end subroutine test_exp_log_inverse_property


!> Print a summary table of IEEE exception flags for various inputs
!!
!! This is informational only - it shows which flags are raised by exp(),
!! exp_repro(), log(), and log_repro() for different input categories. Not
!! enforced by assertions.
subroutine test_ieee_flags_summary(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real, volatile :: x
    ! Input [nondim]
  real, volatile :: val_intrinsic, val_repro
    ! Intrinsic and reproducible results [nondim]
  logical :: flags_intrinsic(5), flags_repro(5)
  logical :: flags_log_intrinsic(5), flags_log_repro(5)
  character(len=5) :: flag_str_intrinsic, flag_str_repro
  character(len=5) :: flag_str_log_intrinsic, flag_str_log_repro
  integer :: i

  ! Test cases: name, input value
  character(len=20) :: test_names(12)
  real :: test_values(12)
    ! Test inputs [nondim]

  if (.not.ieee_flags_supported()) then
    call skip_test(error, "IEEE exception flags are not supported on this platform.")
    return
  endif

  ! Define test cases
  test_names(1) = "exact (0)"
  test_values(1) = 0.

  test_names(2) = "normal"
  test_values(2) = 0.33

  test_names(3) = "overflow"
  test_values(3) = 1000.

  test_names(4) = "underflow"
  test_values(4) = -1000.

  test_names(5) = "near overflow"
  test_values(5) = 709.78

  test_names(6) = "near underflow"
  test_values(6) = -708.39

  test_names(7) = "largest float"
  test_values(7) = log_huge

  test_names(8) = "smallest normal"
  test_values(8) = log_tiny

  test_names(9) = "+Inf"
  test_values(9) = ieee_value(0., ieee_positive_inf)

  test_names(10) = "-Inf"
  test_values(10) = ieee_value(0., ieee_negative_inf)

  test_names(11) = "NaN"
  test_values(11) = ieee_value(0., ieee_quiet_nan)

  test_names(12) = "sNaN"
  test_values(12) = ieee_value(0., ieee_signaling_nan)

  print '(/, "IEEE flags summary:", 1x, "exp()", 3x, "exp_repro", 3x, "log()", 3x, "log_repro")'
  print '(a18, 2x, "IOUXZ", 3x, "IOUXZ", 7x, "IOUXZ", 3x, "IOUXZ")', ""

  do i = 1, 12
    x = test_values(i)

    ! Test intrinsic exp()
    call ieee_set_flag(ieee_all, .false.)
    val_intrinsic = exp(x)
    call get_flag_string(flags_intrinsic, flag_str_intrinsic)

    ! Test exp_repro()
    call ieee_set_flag(ieee_all, .false.)
    val_repro = exp_repro(x)
    call get_flag_string(flags_repro, flag_str_repro)

    ! Test intrinsic log()
    call ieee_set_flag(ieee_all, .false.)
    val_intrinsic = log(x)
    call get_flag_string(flags_log_intrinsic, flag_str_log_intrinsic)

    ! Test log_repro()
    call ieee_set_flag(ieee_all, .false.)
    val_repro = log_repro(x)
    call get_flag_string(flags_log_repro, flag_str_log_repro)

    print '(a18, ": ", a5, 3x, a5, 7x, a5, 3x, a5)', &
        trim(test_names(i)), flag_str_intrinsic, flag_str_repro, &
        flag_str_log_intrinsic, flag_str_log_repro
  enddo

contains
  subroutine get_flag_string(flags, str)
    logical, intent(out) :: flags(5)
    character(len=5), intent(out) :: str

    call ieee_get_flag(ieee_invalid, flags(1))
    call ieee_get_flag(ieee_overflow, flags(2))
    call ieee_get_flag(ieee_underflow, flags(3))
    call ieee_get_flag(ieee_inexact, flags(4))
    call ieee_get_flag(ieee_divide_by_zero, flags(5))

    str(1:1) = merge('I', '.', flags(1))
    str(2:2) = merge('O', '.', flags(2))
    str(3:3) = merge('U', '.', flags(3))
    str(4:4) = merge('X', '.', flags(4))
    str(5:5) = merge('Z', '.', flags(5))
  end subroutine get_flag_string
end subroutine test_ieee_flags_summary

end module MOM_intrinsic_functions_tests
