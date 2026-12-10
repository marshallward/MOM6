! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Helpers shared by the test-drive unit test suites.
module MOM_testdrive_utils

use testdrive, only : error_type

implicit none ; private

public :: collect_error

contains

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
