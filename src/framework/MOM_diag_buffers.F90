!> Provides buffers that can dynamically grow as needed. These are primarily intended for the
!! diagnostics which need to store intermediate or partial states of state variables
module MOM_diag_buffers

! This file is part of MOM6. See LICENSE.md for the license.

implicit none ; private

type, abstract :: buffer_base
end type buffer_base

!> Holds a 2d field
type, extends(buffer_base) :: buffer_2d
  real, dimension(:,:), allocatable :: field !< The actual 2d field to be stored [arbitrary]
end type buffer_2d

!> Holds a 3d field
type, extends(buffer_base) :: buffer_3d
  real, dimension(:,:,:), allocatable :: field !< The actual 3d field to be stored [arbitrary]
end type buffer_3d

!> The base class for the diagnostic buffers in this module
type, abstract :: diag_buffer_base ; private
  integer :: is !< The start slot of the array i-direction
  integer :: js !< The start slot of the array j-direction
  integer :: ie !< The end slot of the array i-direction
  integer :: je !< The end slot of the array j-direction
  real :: fill_value = 0. !< Set the fill value to use when growing the buffer [arbitrary]

#ifdef MOM6_UNIT_TEST
  ! These are exposed only for the unit tests in config_src/drivers/unit_tests.
  integer, public, allocatable, dimension(:) :: ids  !< List of diagnostic ids whose slot corresponds to the row
                                                     !! in the buffer
  integer, public :: length = 0 !< The number of slots in the buffer
#else
  integer, allocatable, dimension(:) :: ids  !< List of diagnostic ids whose slot corresponds to the row in the buffer
  integer :: length = 0 !< The number of slots in the buffer
#endif

  contains

  procedure(a_grow), deferred :: grow !< Increase the size of the buffer
  procedure, public :: set_fill_value !< Set the fill value to use when growing the buffer
  procedure, public :: check_capacity_by_id !< Check the size size of the buffer and increase if necessary
  procedure, public :: set_horizontal_extents !< Define the horizontal extents of the arrays
  procedure, public :: mark_available !< Mark that a slot in the buffer can be reused
  procedure, public :: grow_ids !< Increase the size of the vector storing diagnostic ids
  procedure, public :: find_buffer_slot !< Find the slot corresponding to a specific diagnostic id
end type diag_buffer_base

!> Dynamically growing buffer for 2D arrays.
type, extends(diag_buffer_base), public :: diag_buffer_2d ; private
  type(buffer_2d), public, dimension(:), allocatable :: buffer !< The actual 2D buffer which will dynamically grow

  contains

  procedure, public :: grow => grow_2d !< Increase the size of the buffer
  procedure, public :: store => store_2d !< Store a field in the buffer, increasing as necessary
  procedure, public :: set_extents_from_array => set_extents_from_array_2d !< Set extents from array bounds
end type diag_buffer_2d

!> Dynamically growing buffer for 3D arrays.
type, extends(diag_buffer_base), public :: diag_buffer_3d ; private
  type(buffer_3d), public, dimension(:), allocatable :: buffer !< The actual 2D buffer which will dynamically grow
  integer :: ks !< The start slot in the k-dimension
  integer :: ke !< The last slot in the k-dimension

  contains

  procedure, public :: set_vertical_extent !< Set the vertical extents of the buffer
  procedure, public :: grow => grow_3d !< Increase the size of the buffer
  procedure, public :: store => store_3d !< Store a field in the buffer, increasing as necessary
  procedure, public :: set_extents_from_array => set_extents_from_array_3d !< Set extents from array bounds
end type diag_buffer_3d

contains

!> Signature for the grow methods on n-dimension diagnostic buffer types
subroutine a_grow(this)
  class(diag_buffer_base), intent(inout) :: this !< The diagnostic buffer
end subroutine

!> Set the fill value to use when growing the buffer
subroutine set_fill_value(this, fill_value)
  class(diag_buffer_base), intent(inout) :: this !< The diagnostic buffer
  real,                    intent(in)    :: fill_value !< The fill value to use when growing the buffer [arbitrary]

  this%fill_value = fill_value
end subroutine set_fill_value

!> Mark a slot in the buffer as unused based on a diagnostic id. For example,
!! the data in that slot has already been consumed and can thus be overwritten
subroutine mark_available(this, id)
  class(diag_buffer_base), intent(inout) :: this !< The diagnostic buffer
  integer,                 intent(in)    :: id   !< The diagnostic id
  integer :: slot

  slot = this%find_buffer_slot(id)
  this%ids(slot) = 0
end subroutine mark_available

!> Return the slot of the buffer corresponding to the diagnostic id
pure function find_buffer_slot(this, id) result(slot)
  class(diag_buffer_base), intent(in) :: this !< The diagnostic buffer
  integer, intent(in) :: id !< The diagnostic id

  integer, dimension(1) :: temp
  integer :: slot !< The slot in the buffer corresponding to the diagnostic id

  if (allocated(this%ids)) then
    !NOTE: Alternatively could do slot = SUM(findloc(...))
    temp = findloc(this%ids(:), id)
    slot = temp(1)
  else
    slot = 0
  endif

end function find_buffer_slot

!> Grow the ids array by one
subroutine grow_ids(this)
  class(diag_buffer_base), intent(inout) :: this !< This buffer

  integer, allocatable, dimension(:) :: temp
  integer :: n

  n = this%length

  allocate(temp(n+1))
  if (n>0) temp(1:n) = this%ids(:)
  call move_alloc(temp, this%ids)
end subroutine grow_ids

!> Check whether the id already has a slot reserved. If not, find a new empty slot and if
!! need be, grow the buffer.
impure function check_capacity_by_id(this, id) result(slot)
  class(diag_buffer_base), intent(inout) :: this !< This 2d buffer
  integer,                 intent(in)    :: id   !< The diagnostic id
  integer :: slot

  slot = this%find_buffer_slot(id)
  if (slot==0) then
    ! Check to see if there is an open slot
    if (allocated(this%ids)) slot = this%find_buffer_slot(0)
    ! If slot is still 0, then the buffer must grow
    if (slot==0) then
      call this%grow()
      slot = this%length
    endif
    this%ids(slot) = id
  endif
end function check_capacity_by_id

!> Set the horizontal extents of the buffer
subroutine set_horizontal_extents(this, is, ie, js, je)
  class(diag_buffer_base), intent(inout) :: this !< The diagnostic buffer
  integer,               intent(in)    :: is !< The start slot of the array i-direction
  integer,               intent(in)    :: ie !< The end slot of the array i-direction
  integer,               intent(in)    :: js !< The start slot of the array j-direction
  integer,               intent(in)    :: je !< The end slot of the array j-direction

  this%is = is ; this%ie = ie ; this%js = js ; this%je = je
end subroutine set_horizontal_extents

!> Set the vertical extent of the buffer
subroutine set_vertical_extent(this, ks, ke)
  class(diag_buffer_3d), intent(inout) :: this !< The diagnostic buffer
  integer,               intent(in)    :: ks !< The start slot of the array k-direction
  integer,               intent(in)    :: ke !< The end slot of the array k-direction

  this%ks = ks ; this%ke = ke
end subroutine set_vertical_extent

!> Set the extents of a 2D buffer from the bounds of a 2D array
subroutine set_extents_from_array_2d(this, array, fill_value_in)
  class(diag_buffer_2d), intent(inout) :: this !< The diagnostic buffer
  real, dimension(:,:), intent(in)     :: array !< The array whose bounds define the buffer extents [arbitrary]
  real, optional,       intent(in)     :: fill_value_in !< Optional fill value [arbitrary]

  call this%set_horizontal_extents(lbound(array,1), ubound(array,1), &
                                   lbound(array,2), ubound(array,2))
  if (present(fill_value_in)) call this%set_fill_value(fill_value_in)
end subroutine set_extents_from_array_2d

!> Set the extents of a 3D buffer from the bounds of a 3D array
subroutine set_extents_from_array_3d(this, array, fill_value_in)
  class(diag_buffer_3d), intent(inout) :: this !< The diagnostic buffer
  real, dimension(:,:,:), intent(in)   :: array !< The array whose bounds define the buffer extents [arbitrary]
  real, optional,         intent(in)   :: fill_value_in !< Optional fill value [arbitrary]

  call this%set_horizontal_extents(lbound(array,1), ubound(array,1), &
                                   lbound(array,2), ubound(array,2))
  call this%set_vertical_extent(lbound(array,3), ubound(array,3))
  if (present(fill_value_in)) call this%set_fill_value(fill_value_in)
end subroutine set_extents_from_array_3d

!> Grow a 2d diagnostic buffer
subroutine grow_2d(this)
  class(diag_buffer_2d), intent(inout) :: this

  integer :: i, n
  integer :: is, ie, js, je
  type(buffer_2d), dimension(:), allocatable :: new_buffer

  ! Grow the ID array
  call this%grow_ids()

  is = this%is ; ie = this%ie ; js = this%js ; je = this%je
  n = this%length

  allocate(new_buffer(n+1))
  do i=1,n
    allocate(new_buffer(i)%field(is:ie,js:je))
    new_buffer(i)%field(:,:) = this%buffer(i)%field(:,:)
  enddo
  allocate(new_buffer(n+1)%field(is:ie,js:je), source=this%fill_value)
  call move_alloc(new_buffer, this%buffer)
  this%length = n+1

end subroutine grow_2d

!> Store a 2D array into this buffer
subroutine store_2d(this, data, id)
  class(diag_buffer_2d), intent(inout) :: this !< This 2d buffer
  real, dimension(:,:),  intent(in)    :: data !< The data to be stored in the buffer [arbitrary]
  integer,               intent(in)    :: id !< The diagnostic id

  integer :: slot

  slot = this%check_capacity_by_id(id)
  this%buffer(slot)%field(:,:) = data(:,:)
end subroutine store_2d

!> Grow a 2d diagnostic buffer
subroutine grow_3d(this)
  class(diag_buffer_3d), intent(inout) :: this

  integer :: i, n
  integer :: is, ie, js, je, ks, ke
  type(buffer_3d), dimension(:), allocatable :: new_buffer

  ! Grow the ID array
  call this%grow_ids()

  is = this%is ; ie = this%ie ; js = this%js ; je = this%je ; ks = this%ks ; ke = this%ke
  n = this%length

  allocate(new_buffer(n+1))
  do i=1,n
    allocate(new_buffer(i)%field(is:ie,js:je,ks:ke))
    new_buffer(i)%field(:,:,:) = this%buffer(i)%field(:,:,:)
  enddo
  allocate(new_buffer(n+1)%field(is:ie,js:je,ks:ke), source=this%fill_value)
  call move_alloc(new_buffer, this%buffer)
  this%length = n+1

end subroutine grow_3d

!> Store a 3d array into this buffer
subroutine store_3d(this, data, id)
  class(diag_buffer_3d),  intent(inout) :: this !< This 3d buffer
  real, dimension(:,:,:), intent(in)    :: data !< The data to be stored in the buffer [arbitrary]
  integer,                intent(in)    :: id !< The diagnostic id

  integer :: slot

  ! Find the first slot in the ids array that is 0, i.e. this is a portion of the buffer that can be reused
  slot = this%check_capacity_by_id(id)
  this%buffer(slot)%field(:,:,:) = data(:,:,:)
end subroutine store_3d

end module MOM_diag_buffers

