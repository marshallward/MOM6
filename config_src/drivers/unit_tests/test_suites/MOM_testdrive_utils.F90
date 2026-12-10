! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Helpers shared by the test-drive unit test suites.
module MOM_testdrive_utils

use, intrinsic :: iso_fortran_env, only : error_unit, output_unit
use testdrive, only : collect_interface, error_type, get_argument, run_selected, run_testsuite
use testdrive, only : unittest_type

implicit none ; private

public :: collect_error, run_unit_test_driver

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

end module MOM_testdrive_utils
