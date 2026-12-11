! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the dynamically growing diagnostic buffers.
module MOM_diag_buffers_tests

use MOM_diag_buffers, only : diag_buffer_2d, diag_buffer_3d
use testdrive, only : check, error_type, new_unittest, unittest_type
use MOM_testdrive_utils, only : check_real_array, collect_error

implicit none ; private

public :: collect_tests

contains

!> Collect the diagnostic buffer tests.
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("2d buffer is empty when new", test_new_2d), &
    new_unittest("2d buffer growth", test_grow_2d), &
    new_unittest("2d buffer fill value", test_fill_value_2d), &
    new_unittest("2d buffer store", test_store_2d), &
    new_unittest("2d buffer reuse", test_reuse_2d), &
    new_unittest("3d buffer is empty when new", test_new_3d), &
    new_unittest("3d buffer growth", test_grow_3d), &
    new_unittest("3d buffer fill value", test_fill_value_3d), &
    new_unittest("3d buffer store", test_store_3d), &
    new_unittest("3d buffer reuse", test_reuse_3d) ]
end subroutine collect_tests

!> Ensure properties of a newly initialized 2d buffer.
subroutine test_new_2d(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(diag_buffer_2d) :: buffer ! The buffer being tested

  call check(err, .not.allocated(buffer%buffer), "new buffer has no allocated buffer")
  call collect_error(error, err)
  call check(err, .not.allocated(buffer%ids), "new buffer has no allocated ids")
  call collect_error(error, err)
  call check(err, buffer%length == 0, "new buffer has zero length")
  call collect_error(error, err)
end subroutine test_new_2d

!> Test the growing of a 2d buffer.
subroutine test_grow_2d(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(diag_buffer_2d) :: buffer ! The buffer being tested
  integer, parameter :: is=1, ie=2, js=3, je=6 ! The horizontal extents of the buffer
  integer :: i ! A loop index
  character(len=24) :: label ! A description of the check

  call buffer%set_horizontal_extents(is=is, ie=ie, js=js, je=je)
  ! Grow the buffer 3 times
  do i=1,3
    call buffer%grow()
    write(label, '(a,i0)') "grow step ", i
    call check(err, buffer%length == i, trim(label)//": length")
    call collect_error(error, err)
    call check(err, lbound(buffer%buffer(i)%field, 1) == is, trim(label)//": lbound i")
    call collect_error(error, err)
    call check(err, ubound(buffer%buffer(i)%field, 1) == ie, trim(label)//": ubound i")
    call collect_error(error, err)
    call check(err, lbound(buffer%buffer(i)%field, 2) == js, trim(label)//": lbound j")
    call collect_error(error, err)
    call check(err, ubound(buffer%buffer(i)%field, 2) == je, trim(label)//": ubound j")
    call collect_error(error, err)
  enddo
end subroutine test_grow_2d

!> Test that growing a new 2d buffer fills the array with a set fill value.
subroutine test_fill_value_2d(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(diag_buffer_2d) :: buffer ! The buffer being tested
  integer, parameter :: is=1, ie=2, js=3, je=6 ! The horizontal extents of the buffer
  real, parameter :: fill_value = -123.456 ! An arbitrary fill value [arbitrary]
  integer :: n ! A loop index

  call buffer%set_horizontal_extents(is=is, ie=ie, js=js, je=je)
  call buffer%set_fill_value(fill_value)
  call buffer%grow()
  call check_real_array(err, reshape(buffer%buffer(1)%field, [size(buffer%buffer(1)%field)]), &
                        [(fill_value, n=1,size(buffer%buffer(1)%field))], more="2d fill value", thr=0.)
  call collect_error(error, err)
end subroutine test_fill_value_2d

!> Test storing a 2d buffer based on a unique id.
subroutine test_store_2d(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(diag_buffer_2d) :: buffer ! The buffer being tested
  integer, parameter :: is=1, ie=2, js=3, je=6, nlen=3 ! The horizontal extents and number of buffers
  integer :: i, slot ! A loop index and a slot in the buffer
  real, dimension(nlen,is:ie,js:je) :: test_2d ! A test array [arbitrary]
  character(len=24) :: label ! A description of the check

  call random_number(test_2d)
  call buffer%set_horizontal_extents(is=is, ie=ie, js=js, je=je)

  do i=1,nlen
    call buffer%store(test_2d(i,:,:), i*3)
    slot = buffer%find_buffer_slot(i*3)
    write(label, '(a,i0)') "stored array ", i
    call check_real_array(err, reshape(buffer%buffer(slot)%field(:,:), [size(test_2d(i,:,:))]), &
                          reshape(test_2d(i,:,:), [size(test_2d(i,:,:))]), more=trim(label), thr=0.)
    call collect_error(error, err)
  enddo
end subroutine test_store_2d

!> Test the reuse of a 2d buffer.  Fill it first like test_store_2d.  Then loop through again, but
!! use the slots of the buffer in the following order: 2, 1, 3.
subroutine test_reuse_2d(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(diag_buffer_2d) :: buffer ! The buffer being tested
  integer, parameter :: is=1, ie=2, js=3, je=6, nlen=3 ! The horizontal extents and number of buffers
  integer :: i, new_i, new_id ! A loop index, a reused slot, and the id stored in that slot
  real, dimension(nlen, is:ie, js:je) :: test_2d_first, test_2d_second ! Two test arrays [arbitrary]
  integer, parameter :: reorder(3) = [2,1,3] ! The order in which slots are reused
  character(len=24) :: label ! A description of the check

  call random_number(test_2d_first)
  call random_number(test_2d_second)

  call buffer%set_horizontal_extents(is=is, ie=ie, js=js, je=je)

  do i=1,nlen
    call buffer%store(test_2d_first(i,:,:), id=i*3)
  enddo

  do i=1,nlen
    new_i = reorder(i)
    ! id and new_id are multiplied by primes to make sure they are unique
    new_id = i*7
    call buffer%mark_available(id=reorder(i)*3)
    call buffer%store(test_2d_second(i,:,:), id=new_id)
    write(label, '(a,i0)') "reused slot for id ", new_id
    call check(err, buffer%find_buffer_slot(new_id) == new_i, trim(label))
    call collect_error(error, err)
    test_2d_first(new_i,:,:) = test_2d_second(i,:,:)
  enddo
  call check(err, size(buffer%ids) == 3, "number of ids after reuse")
  call collect_error(error, err)
  if (size(buffer%ids) == 3) then
    call check(err, all(buffer%ids == [14, 7, 21]), "ids after reuse")
    call collect_error(error, err)
  endif
  do i=1,nlen
    write(label, '(a,i0)') "data in slot ", i
    call check_real_array(err, reshape(buffer%buffer(i)%field(:,:), [size(test_2d_first(i,:,:))]), &
                          reshape(test_2d_first(i,:,:), [size(test_2d_first(i,:,:))]), more=trim(label), thr=0.)
    call collect_error(error, err)
  enddo
end subroutine test_reuse_2d

!> Ensure properties of a newly initialized 3d buffer.
subroutine test_new_3d(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(diag_buffer_3d) :: buffer ! The buffer being tested

  call check(err, .not.allocated(buffer%buffer), "new buffer has no allocated buffer")
  call collect_error(error, err)
  call check(err, .not.allocated(buffer%ids), "new buffer has no allocated ids")
  call collect_error(error, err)
  call check(err, buffer%length == 0, "new buffer has zero length")
  call collect_error(error, err)
end subroutine test_new_3d

!> Test the growing of a 3d buffer.
subroutine test_grow_3d(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(diag_buffer_3d) :: buffer ! The buffer being tested
  integer, parameter :: is=1, ie=2, js=3, je=6, ks=1, ke=10 ! The extents of the buffer
  integer :: i ! A loop index
  character(len=24) :: label ! A description of the check

  call buffer%set_horizontal_extents(is=is, ie=ie, js=js, je=je)
  call buffer%set_vertical_extent(ks=ks, ke=ke)
  ! Grow the buffer 3 times
  do i=1,3
    call buffer%grow()
    write(label, '(a,i0)') "grow step ", i
    call check(err, buffer%length == i, trim(label)//": length")
    call collect_error(error, err)
    call check(err, lbound(buffer%buffer(i)%field, 1) == is, trim(label)//": lbound i")
    call collect_error(error, err)
    call check(err, ubound(buffer%buffer(i)%field, 1) == ie, trim(label)//": ubound i")
    call collect_error(error, err)
    call check(err, lbound(buffer%buffer(i)%field, 2) == js, trim(label)//": lbound j")
    call collect_error(error, err)
    call check(err, ubound(buffer%buffer(i)%field, 2) == je, trim(label)//": ubound j")
    call collect_error(error, err)
    call check(err, lbound(buffer%buffer(i)%field, 3) == ks, trim(label)//": lbound k")
    call collect_error(error, err)
    call check(err, ubound(buffer%buffer(i)%field, 3) == ke, trim(label)//": ubound k")
    call collect_error(error, err)
  enddo
end subroutine test_grow_3d

!> Test that growing a new 3d buffer fills the array with a set fill value.
subroutine test_fill_value_3d(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(diag_buffer_3d) :: buffer ! The buffer being tested
  integer, parameter :: is=1, ie=2, js=3, je=6, ks=1, ke=10 ! The extents of the buffer
  real, parameter :: fill_value = -123.456 ! An arbitrary fill value [arbitrary]
  integer :: n ! A loop index

  call buffer%set_horizontal_extents(is=is, ie=ie, js=js, je=je)
  call buffer%set_vertical_extent(ks=ks, ke=ke)
  call buffer%set_fill_value(fill_value)
  call buffer%grow()
  call check_real_array(err, reshape(buffer%buffer(1)%field, [size(buffer%buffer(1)%field)]), &
                        [(fill_value, n=1,size(buffer%buffer(1)%field))], more="3d fill value", thr=0.)
  call collect_error(error, err)
end subroutine test_fill_value_3d

!> Test storing a 3d buffer based on a unique id.
subroutine test_store_3d(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(diag_buffer_3d) :: buffer ! The buffer being tested
  integer, parameter :: is=1, ie=2, js=3, je=6, ks=1, ke=10, nlen=3 ! The extents and number of buffers
  integer :: i, slot ! A loop index and a slot in the buffer
  real, dimension(nlen,is:ie,js:je,ks:ke) :: test_3d ! A test array [arbitrary]
  character(len=24) :: label ! A description of the check

  call random_number(test_3d)
  call buffer%set_horizontal_extents(is=is, ie=ie, js=js, je=je)
  call buffer%set_vertical_extent(ks=ks, ke=ke)

  do i=1,nlen
    call buffer%store(test_3d(i,:,:,:), i*3)
    slot = buffer%find_buffer_slot(i*3)
    write(label, '(a,i0)') "stored array ", i
    call check_real_array(err, reshape(buffer%buffer(slot)%field(:,:,:), [size(test_3d(i,:,:,:))]), &
                          reshape(test_3d(i,:,:,:), [size(test_3d(i,:,:,:))]), more=trim(label), thr=0.)
    call collect_error(error, err)
  enddo
end subroutine test_store_3d

!> Test the reuse of a 3d buffer.  Fill it first like test_store_3d.  Then loop through again, but
!! use the slots of the buffer in the following order: 2, 1, 3.
subroutine test_reuse_3d(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(diag_buffer_3d) :: buffer ! The buffer being tested
  integer, parameter :: is=1, ie=2, js=3, je=6, ks=1, ke=10, nlen=3 ! The extents and number of buffers
  integer :: i, new_i, new_id ! A loop index, a reused slot, and the id stored in that slot
  real, dimension(nlen, is:ie, js:je, ks:ke) :: test_3d_first, test_3d_second ! Two test arrays [arbitrary]
  integer, parameter :: reorder(3) = [2,1,3] ! The order in which slots are reused
  character(len=24) :: label ! A description of the check

  call random_number(test_3d_first)
  call random_number(test_3d_second)

  call buffer%set_horizontal_extents(is=is, ie=ie, js=js, je=je)
  call buffer%set_vertical_extent(ks=ks, ke=ke)

  do i=1,nlen
    call buffer%store(test_3d_first(i,:,:,:), id=i*3)
  enddo

  do i=1,nlen
    new_i = reorder(i)
    ! id and new_id are multiplied by primes to make sure they are unique
    new_id = i*7
    call buffer%mark_available(id=reorder(i)*3)
    call buffer%store(test_3d_second(i,:,:,:), id=new_id)
    write(label, '(a,i0)') "reused slot for id ", new_id
    call check(err, buffer%find_buffer_slot(new_id) == new_i, trim(label))
    call collect_error(error, err)
    test_3d_first(new_i,:,:,:) = test_3d_second(i,:,:,:)
  enddo
  call check(err, size(buffer%ids) == 3, "number of ids after reuse")
  call collect_error(error, err)
  if (size(buffer%ids) == 3) then
    call check(err, all(buffer%ids == [14, 7, 21]), "ids after reuse")
    call collect_error(error, err)
  endif
  do i=1,nlen
    write(label, '(a,i0)') "data in slot ", i
    call check_real_array(err, reshape(buffer%buffer(i)%field(:,:,:), [size(test_3d_first(i,:,:,:))]), &
                          reshape(test_3d_first(i,:,:,:), [size(test_3d_first(i,:,:,:))]), more=trim(label), thr=0.)
    call collect_error(error, err)
  enddo
end subroutine test_reuse_3d

end module MOM_diag_buffers_tests
