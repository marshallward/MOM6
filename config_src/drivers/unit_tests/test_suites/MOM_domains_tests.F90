! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the domain decomposition, the halo updates and the layout selection in MOM_domains.
!!
!! The halo update tests use the shared grid, which has a single PE, is periodic in x and has walls in y.  Each
!! test fills the computational domain of an array with a value that identifies the global point, with
!! a sentinel value in the halos, calls an update and compares every point of the array with the expected result:
!! the x halos have the values of the periodic interior points, and the y halos, which are not periodic, are not
!! changed.  Domains are also set up from parameter files, and the routines that select a layout and write a mask
!! table are tested with simple inputs.
module MOM_domains_tests

use MOM_domains, only : MOM_domain_type, MOM_domains_init, MOM_define_layout, clone_MOM_domain
use MOM_domains, only : deallocate_MOM_domain, get_domain_extent, get_global_shape, same_domain
use MOM_domains, only : pass_var, pass_vector, fill_symmetric_edges, pass_var_start, pass_var_complete
use MOM_domains, only : pass_vector_start, pass_vector_complete, create_group_pass, do_group_pass
use MOM_domains, only : start_group_pass, complete_group_pass, group_pass_type
use MOM_domains, only : AGRID, BGRID_NE, CGRID_NE, CORNER, SCALAR_PAIR, To_East, To_West, To_All
use MOM_domains, only : determine_land_blocks, write_auto_mask_file, auto_determine_io_layout
use MOM_file_parser, only : param_file_type, open_param_file, close_param_file
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_int_array, remove_file, remove_files
use netcdf, only : nf90_create, nf90_def_dim, nf90_def_var, nf90_enddef, nf90_put_var, nf90_close, nf90_clobber
use netcdf, only : nf90_double
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

real, parameter :: sentinel = -1.0 !< The value of points that are not set by a halo update [nondim]

!> The indices of the computational domain of the shared grid
type :: extent_type
  integer :: isc !< The first i-index of the computational domain
  integer :: iec !< The last i-index of the computational domain
  integer :: jsc !< The first j-index of the computational domain
  integer :: jec !< The last j-index of the computational domain
end type extent_type

contains

!> Collect the tests of the domains
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
      new_unittest("scalar halo updates", test_scalar_halos), &
      new_unittest("vector halo updates", test_vector_halos), &
      new_unittest("non-blocking halo updates", test_nonblocking), &
      new_unittest("group halo updates", test_group_passes), &
      new_unittest("symmetric edges", test_symmetric_edges), &
      new_unittest("layout selection", test_define_layout), &
      new_unittest("domains from parameters", test_domains_init), &
      new_unittest("domain with a mask table", test_mask_table), &
      new_unittest("land blocks", test_land_blocks), &
      new_unittest("mask table file", test_mask_file), &
      new_unittest("IO layout selection", test_io_layout), &
      new_unittest("automatic mask table", test_auto_mask_table) ]
end subroutine collect_tests

!> The value that identifies a point of the periodic interior of an array [nondim]
real function point_value(i, j, k, ex)
  integer, intent(in) :: i !< The i-index of the point, which can be in the halo
  integer, intent(in) :: j !< The j-index of the point
  integer, intent(in) :: k !< The level
  type(extent_type), intent(in) :: ex !< The computational domain
  integer :: iw ! The i-index wrapped into the computational domain

  iw = ex%isc + modulo(i - ex%isc, ex%iec - ex%isc + 1)
  point_value = (1000.0 * real(iw)) + (10.0 * real(j)) + real(k)
end function point_value

!> Set the points of the computational domain of an array to their identifying values and all others to the sentinel
subroutine fill_array(lbi, lbj, a, ex)
  integer, intent(in) :: lbi !< The lower i-bound of the array
  integer, intent(in) :: lbj !< The lower j-bound of the array
  real, intent(out) :: a(lbi:,lbj:,:) !< The array to fill [nondim]
  type(extent_type), intent(in) :: ex !< The computational domain
  integer :: i, j, k

  a(:,:,:) = sentinel
  do k=1,size(a, 3) ; do j=ex%jsc,ex%jec ; do i=ex%isc,ex%iec
    a(i, j, k) = point_value(i, j, k, ex)
  enddo ; enddo ; enddo
end subroutine fill_array

!> Return the number of points of an array that differ from the expected result of a halo update, in which the points
!! with i-indices from fi0 to fi1 in rows of the computational domain have the values of the periodic interior points
!! and all other points in the halos have the sentinel value.
integer function count_bad(lbi, lbj, a, ex, fi0, fi1, skip_i)
  integer, intent(in) :: lbi !< The lower i-bound of the array
  integer, intent(in) :: lbj !< The lower j-bound of the array
  real, intent(in) :: a(lbi:,lbj:,:) !< The array to check [nondim]
  type(extent_type), intent(in) :: ex !< The computational domain
  integer, intent(in) :: fi0 !< The first i-index that is filled
  integer, intent(in) :: fi1 !< The last i-index that is filled
  integer, optional, intent(in) :: skip_i !< An i-index of the symmetric edge, which is not filled by a halo update
  real :: want ! The expected value [nondim]
  integer :: i, j, k

  count_bad = 0
  do k=1,size(a, 3) ; do j=lbj,lbj+size(a, 2)-1 ; do i=lbi,lbi+size(a, 1)-1
    want = sentinel
    if ((j >= ex%jsc) .and. (j <= ex%jec)) then
      if (((i >= fi0) .and. (i <= fi1)) .or. ((i >= ex%isc) .and. (i <= ex%iec))) &
        want = point_value(i, j, k, ex)
    endif
    if (present(skip_i)) then ; if (i == skip_i) want = sentinel ; endif
    if (a(i,j,k) /= want) count_bad = count_bad + 1
  enddo ; enddo ; enddo
end function count_bad

!> Return the number of points of a two-dimensional array that differ from the expected result of a halo update
integer function count_bad_2d(lbi, lbj, a, ex, fi0, fi1, skip_i)
  integer, intent(in) :: lbi !< The lower i-bound of the array
  integer, intent(in) :: lbj !< The lower j-bound of the array
  real, intent(in) :: a(lbi:,lbj:) !< The array to check [nondim]
  type(extent_type), intent(in) :: ex !< The computational domain
  integer, intent(in) :: fi0 !< The first i-index that is filled
  integer, intent(in) :: fi1 !< The last i-index that is filled
  integer, optional, intent(in) :: skip_i !< An i-index of the symmetric edge, which is not filled by a halo update

  count_bad_2d = count_bad(lbi, lbj, reshape(a, [size(a, 1), size(a, 2), 1]), ex, fi0, fi1, skip_i)
end function count_bad_2d

!> Set the computational domain of a 2-d array to the identifying values and all other points to the sentinel
subroutine fill_array_2d(lbi, lbj, a, ex)
  integer, intent(in) :: lbi !< The lower i-bound of the array
  integer, intent(in) :: lbj !< The lower j-bound of the array
  real, intent(out) :: a(lbi:,lbj:) !< The array to fill [nondim]
  type(extent_type), intent(in) :: ex !< The computational domain
  integer :: i, j

  a(:,:) = sentinel
  do j=ex%jsc,ex%jec ; do i=ex%isc,ex%iec
    a(i, j) = point_value(i, j, 1, ex)
  enddo ; enddo
end subroutine fill_array_2d

!> Scalar halo updates for points at tracer and corner locations, in 2-d and 3-d, for all directions, and with
!! a reduced halo width
subroutine test_scalar_halos(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(extent_type) :: ex ! The computational domain
  real, allocatable :: h2(:,:,:), h3(:,:,:), q2(:,:,:) ! Arrays at tracer and corner points [nondim]
  integer :: isd, ied, jsd, jed, IsdB, IedB, JsdB, JedB

  call test_fixture_init(fx, "domains_scalar")
  ex = extent_type(fx%G%isc, fx%G%iec, fx%G%jsc, fx%G%jec)
  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed
  IsdB = fx%G%IsdB ; IedB = fx%G%IedB ; JsdB = fx%G%JsdB ; JedB = fx%G%JedB
  allocate(h2(isd:ied,jsd:jed,1), h3(isd:ied,jsd:jed,3), q2(IsdB:IedB,JsdB:JedB,1))

  call fill_array(isd, jsd, h2, ex)
  call pass_var(h2(:,:,1), fx%G%Domain)
  call check(error, count_bad(isd, jsd, h2, ex, isd, ied), 0, more="2-d halo update at tracer points")

  call fill_array(isd, jsd, h3, ex)
  call pass_var(h3, fx%G%Domain)
  call check(error, count_bad(isd, jsd, h3, ex, isd, ied), 0, more="3-d halo update at tracer points")

  call fill_array(isd, jsd, h3, ex)
  call pass_var(h3, fx%G%Domain, To_East)
  call check(error, count_bad(isd, jsd, h3, ex, isd, ex%iec), 0, more="update to the east fills the west halo")

  call fill_array(isd, jsd, h3, ex)
  call pass_var(h3, fx%G%Domain, To_West)
  call check(error, count_bad(isd, jsd, h3, ex, ex%isc, ied), 0, more="update to the west fills the east halo")

  call fill_array(isd, jsd, h3, ex)
  call pass_var(h3, fx%G%Domain, To_All, halo=1)
  call check(error, count_bad(isd, jsd, h3, ex, ex%isc-1, ex%iec+1), 0, more="update of a halo that is one point wide")

  call fill_array(isd, jsd, h2, ex)
  call pass_var(h2(:,:,1), fx%G%Domain, complete=.true.)
  call check(error, count_bad(isd, jsd, h2, ex, isd, ied), 0, more="update with complete=.true.")

  call fill_array(IsdB, JsdB, q2, ex)
  call pass_var(q2(:,:,1), fx%G%Domain, position=CORNER)
  call check(error, count_bad(IsdB, JsdB, q2, ex, IsdB, IedB, ex%isc-1), 0, more="2-d halo update at corner points")

  deallocate(h2, h3, q2)
  call test_fixture_end(fx)
end subroutine test_scalar_halos

!> Vector halo updates for each staggering, in 2-d and 3-d, for all directions and for paired scalars
subroutine test_vector_halos(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(extent_type) :: ex ! The computational domain
  real, allocatable :: u2(:,:,:), v2(:,:,:), u3(:,:,:), v3(:,:,:) ! Components of vectors [nondim]
  real, allocatable :: a2(:,:,:), b2(:,:,:), q2(:,:,:), r2(:,:,:) ! Components at tracer and corner points [nondim]
  integer :: isd, ied, jsd, jed, IsdB, IedB, JsdB, JedB

  call test_fixture_init(fx, "domains_vector")
  ex = extent_type(fx%G%isc, fx%G%iec, fx%G%jsc, fx%G%jec)
  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed
  IsdB = fx%G%IsdB ; IedB = fx%G%IedB ; JsdB = fx%G%JsdB ; JedB = fx%G%JedB
  allocate(u2(IsdB:IedB,jsd:jed,1), v2(isd:ied,JsdB:JedB,1), u3(IsdB:IedB,jsd:jed,3), v3(isd:ied,JsdB:JedB,3))
  allocate(a2(isd:ied,jsd:jed,1), b2(isd:ied,jsd:jed,1), q2(IsdB:IedB,JsdB:JedB,1), r2(IsdB:IedB,JsdB:JedB,1))

  call fill_array(IsdB, jsd, u2, ex) ; call fill_array(isd, JsdB, v2, ex)
  call pass_vector(u2(:,:,1), v2(:,:,1), fx%G%Domain)
  call check(error, count_bad(IsdB, jsd, u2, ex, IsdB, IedB, ex%isc-1), 0, more="2-d C-grid vector, u component")
  call check(error, count_bad(isd, JsdB, v2, ex, isd, ied), 0, more="2-d C-grid vector, v component")

  call fill_array(IsdB, jsd, u3, ex) ; call fill_array(isd, JsdB, v3, ex)
  call pass_vector(u3, v3, fx%G%Domain, stagger=CGRID_NE)
  call check(error, count_bad(IsdB, jsd, u3, ex, IsdB, IedB, ex%isc-1), 0, more="3-d C-grid vector, u component")
  call check(error, count_bad(isd, JsdB, v3, ex, isd, ied), 0, more="3-d C-grid vector, v component")

  call fill_array(IsdB, jsd, u3, ex) ; call fill_array(isd, JsdB, v3, ex)
  call pass_vector(u3, v3, fx%G%Domain, To_East, CGRID_NE)
  call check(error, count_bad(IsdB, jsd, u3, ex, IsdB, ex%iec, ex%isc-1), 0, more="C-grid vector to the east, u")
  call check(error, count_bad(isd, JsdB, v3, ex, isd, ex%iec), 0, more="C-grid vector to the east, v")

  call fill_array(IsdB, jsd, u3, ex) ; call fill_array(isd, JsdB, v3, ex)
  call pass_vector(u3, v3, fx%G%Domain, To_All+SCALAR_PAIR, CGRID_NE)
  call check(error, count_bad(IsdB, jsd, u3, ex, IsdB, IedB, ex%isc-1), 0, more="C-grid scalar pair, u component")
  call check(error, count_bad(isd, JsdB, v3, ex, isd, ied), 0, more="C-grid scalar pair, v component")

  call fill_array(IsdB, JsdB, q2, ex) ; call fill_array(IsdB, JsdB, r2, ex)
  call pass_vector(q2(:,:,1), r2(:,:,1), fx%G%Domain, stagger=BGRID_NE)
  call check(error, count_bad(IsdB, JsdB, q2, ex, IsdB, IedB, ex%isc-1), 0, more="B-grid vector, u component")
  call check(error, count_bad(IsdB, JsdB, r2, ex, IsdB, IedB, ex%isc-1), 0, more="B-grid vector, v component")

  call fill_array(isd, jsd, a2, ex) ; call fill_array(isd, jsd, b2, ex)
  call pass_vector(a2(:,:,1), b2(:,:,1), fx%G%Domain, stagger=AGRID)
  call check(error, count_bad(isd, jsd, a2, ex, isd, ied), 0, more="A-grid vector, u component")
  call check(error, count_bad(isd, jsd, b2, ex, isd, ied), 0, more="A-grid vector, v component")

  deallocate(u2, v2, u3, v3, a2, b2, q2, r2)
  call test_fixture_end(fx)
end subroutine test_vector_halos

!> Starting and completing halo updates separately gives the same result as a single call
subroutine test_nonblocking(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(extent_type) :: ex ! The computational domain
  real, allocatable :: h2(:,:,:), h3(:,:,:), u2(:,:,:), v2(:,:,:), u3(:,:,:), v3(:,:,:) ! Test arrays [nondim]
  integer :: id ! The handle of an update that is in progress
  integer :: isd, ied, jsd, jed, IsdB, IedB, JsdB, JedB

  call test_fixture_init(fx, "domains_nonblocking")
  ex = extent_type(fx%G%isc, fx%G%iec, fx%G%jsc, fx%G%jec)
  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed
  IsdB = fx%G%IsdB ; IedB = fx%G%IedB ; JsdB = fx%G%JsdB ; JedB = fx%G%JedB
  allocate(h2(isd:ied,jsd:jed,1), h3(isd:ied,jsd:jed,3))
  allocate(u2(IsdB:IedB,jsd:jed,1), v2(isd:ied,JsdB:JedB,1), u3(IsdB:IedB,jsd:jed,3), v3(isd:ied,JsdB:JedB,3))

  call fill_array(isd, jsd, h2, ex)
  id = pass_var_start(h2(:,:,1), fx%G%Domain)
  call pass_var_complete(id, h2(:,:,1), fx%G%Domain)
  call check(error, count_bad(isd, jsd, h2, ex, isd, ied), 0, more="2-d non-blocking update")

  call fill_array(isd, jsd, h3, ex)
  id = pass_var_start(h3, fx%G%Domain)
  call pass_var_complete(id, h3, fx%G%Domain)
  call check(error, count_bad(isd, jsd, h3, ex, isd, ied), 0, more="3-d non-blocking update")

  call fill_array(isd, jsd, h3, ex)
  id = pass_var_start(h3, fx%G%Domain, To_West, halo=1)
  call pass_var_complete(id, h3, fx%G%Domain, To_West, halo=1)
  call check(error, count_bad(isd, jsd, h3, ex, ex%isc, ex%iec+1), 0, more="3-d non-blocking update, 1 point west")

  call fill_array(IsdB, jsd, u2, ex) ; call fill_array(isd, JsdB, v2, ex)
  id = pass_vector_start(u2(:,:,1), v2(:,:,1), fx%G%Domain)
  call pass_vector_complete(id, u2(:,:,1), v2(:,:,1), fx%G%Domain)
  call check(error, count_bad(IsdB, jsd, u2, ex, IsdB, IedB, ex%isc-1), 0, more="2-d non-blocking vector, u component")
  call check(error, count_bad(isd, JsdB, v2, ex, isd, ied), 0, more="2-d non-blocking vector, v component")

  call fill_array(IsdB, jsd, u3, ex) ; call fill_array(isd, JsdB, v3, ex)
  id = pass_vector_start(u3, v3, fx%G%Domain)
  call pass_vector_complete(id, u3, v3, fx%G%Domain)
  call check(error, count_bad(IsdB, jsd, u3, ex, IsdB, IedB, ex%isc-1), 0, more="3-d non-blocking vector, u component")
  call check(error, count_bad(isd, JsdB, v3, ex, isd, ied), 0, more="3-d non-blocking vector, v component")

  deallocate(h2, h3, u2, v2, u3, v3)
  call test_fixture_end(fx)
end subroutine test_nonblocking

!> Updates of groups of arrays, with a single call and with starting and completing the update separately
subroutine test_group_passes(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(extent_type) :: ex ! The computational domain
  type(group_pass_type) :: group_a, group_b, group_c, group_d ! The groups of arrays that are updated together
  real, allocatable :: h2(:,:), h3(:,:,:), h3b(:,:,:), u3(:,:,:), v3(:,:,:) ! Test arrays [nondim]
  real, allocatable :: q2(:,:), u2(:,:), v2(:,:) ! More test arrays [nondim]
  integer :: isd, ied, jsd, jed, IsdB, IedB, JsdB, JedB

  call test_fixture_init(fx, "domains_group")
  ex = extent_type(fx%G%isc, fx%G%iec, fx%G%jsc, fx%G%jec)
  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed
  IsdB = fx%G%IsdB ; IedB = fx%G%IedB ; JsdB = fx%G%JsdB ; JedB = fx%G%JedB
  allocate(h2(isd:ied,jsd:jed), h3(isd:ied,jsd:jed,3), h3b(isd:ied,jsd:jed,3), q2(IsdB:IedB,JsdB:JedB))
  allocate(u3(IsdB:IedB,jsd:jed,3), v3(isd:ied,JsdB:JedB,3), u2(IsdB:IedB,jsd:jed), v2(isd:ied,JsdB:JedB))

  ! Groups of 3-d scalars and of a 3-d vector, updated with one call each.  All the arrays in a group have the same
  ! number of levels.
  call create_group_pass(group_a, h3b, fx%G%Domain)
  call create_group_pass(group_a, h3, fx%G%Domain)
  call create_group_pass(group_c, u3, v3, fx%G%Domain)
  call fill_array(isd, jsd, h3b, ex) ; call fill_array(isd, jsd, h3, ex)
  call fill_array(IsdB, jsd, u3, ex) ; call fill_array(isd, JsdB, v3, ex)
  call do_group_pass(group_a, fx%G%Domain)
  call do_group_pass(group_c, fx%G%Domain)
  call check(error, count_bad(isd, jsd, h3b, ex, isd, ied), 0, more="first 3-d scalar in a group")
  call check(error, count_bad(isd, jsd, h3, ex, isd, ied), 0, more="second 3-d scalar in a group")
  call check(error, count_bad(IsdB, jsd, u3, ex, IsdB, IedB, ex%isc-1), 0, more="u component in a group")
  call check(error, count_bad(isd, JsdB, v3, ex, isd, ied), 0, more="v component in a group")

  ! The same group is used again with new values.
  call fill_array(isd, jsd, h3b, ex) ; call fill_array(isd, jsd, h3, ex)
  call fill_array(IsdB, jsd, u3, ex) ; call fill_array(isd, JsdB, v3, ex)
  call do_group_pass(group_a, fx%G%Domain)
  call do_group_pass(group_c, fx%G%Domain)
  call check(error, count_bad(isd, jsd, h3b, ex, isd, ied), 0, more="3-d scalar in a group that is used again")
  call check(error, count_bad(IsdB, jsd, u3, ex, IsdB, IedB, ex%isc-1), 0, more="u in a group that is used again")

  ! A group with a 2-d vector, started and completed separately, and a group of corner points
  call create_group_pass(group_b, u2, v2, fx%G%Domain)
  call create_group_pass(group_b, h2, fx%G%Domain)
  call fill_array_2d(IsdB, jsd, u2, ex) ; call fill_array_2d(isd, JsdB, v2, ex) ; call fill_array_2d(IsdB, JsdB, q2, ex)
  call fill_array_2d(isd, jsd, h2, ex)
  call create_group_pass(group_d, q2, fx%G%Domain, position=CORNER)
  call start_group_pass(group_b, fx%G%Domain)
  call complete_group_pass(group_b, fx%G%Domain)
  call do_group_pass(group_d, fx%G%Domain)
  call check(error, count_bad_2d(IsdB, jsd, u2, ex, IsdB, IedB, ex%isc-1), 0, more="2-d u component in a started group")
  call check(error, count_bad_2d(isd, JsdB, v2, ex, isd, ied), 0, more="2-d v component in a started group")
  call check(error, count_bad_2d(IsdB, JsdB, q2, ex, IsdB, IedB, ex%isc-1), 0, more="corner points in a group")
  call check(error, count_bad_2d(isd, jsd, h2, ex, isd, ied), 0, more="2-d scalar in a started group")

  deallocate(h2, h3, h3b, u3, v3, q2, u2, v2)
  call test_fixture_end(fx)
end subroutine test_group_passes

!> The edges of symmetric arrays are filled from the periodic neighbor in x and are zero at the wall in y, and arrays
!! in domains that do not use symmetric memory are not changed.
subroutine test_symmetric_edges(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(extent_type) :: ex ! The computational domain
  type(MOM_domain_type), pointer :: dom_ns => NULL() ! A domain without symmetric memory
  real, allocatable :: u2(:,:), v2(:,:), u0(:,:), v0(:,:) ! Components of vectors and copies [nondim]
  integer :: i, j, n_u, n_v ! Indices, and the numbers of points with unexpected values
  integer :: isd, ied, jsd, jed, IsdB, IedB, JsdB, JedB

  call test_fixture_init(fx, "domains_edges")
  ex = extent_type(fx%G%isc, fx%G%iec, fx%G%jsc, fx%G%jec)
  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed
  IsdB = fx%G%IsdB ; IedB = fx%G%IedB ; JsdB = fx%G%JsdB ; JedB = fx%G%JedB
  allocate(u2(IsdB:IedB,jsd:jed), v2(isd:ied,JsdB:JedB), u0(IsdB:IedB,jsd:jed), v0(isd:ied,JsdB:JedB))

  call fill_array_2d(IsdB, jsd, u2, ex) ; call fill_array_2d(isd, JsdB, v2, ex)
  u0(:,:) = u2(:,:) ; v0(:,:) = v2(:,:)
  call fill_symmetric_edges(u2, v2, fx%G%Domain)
  ! The western edge of u is the eastern edge of the periodic neighbor, and the southern edge of v is a wall.
  n_u = 0 ; n_v = 0
  do j=jsd,jed ; do i=IsdB,IedB
    if ((i == ex%isc-1) .and. (j >= ex%jsc) .and. (j <= ex%jec)) then
      if (u2(i,j) /= point_value(ex%iec, j, 1, ex)) n_u = n_u + 1
    else
      if (u2(i,j) /= u0(i,j)) n_u = n_u + 1
    endif
  enddo ; enddo
  do j=JsdB,JedB ; do i=isd,ied
    if ((j == ex%jsc-1) .and. (i >= ex%isc) .and. (i <= ex%iec)) then
      if (v2(i,j) /= 0.0) n_v = n_v + 1
    else
      if (v2(i,j) /= v0(i,j)) n_v = n_v + 1
    endif
  enddo ; enddo
  call check(error, n_u, 0, more="symmetric edge of the u component")
  call check(error, n_v, 0, more="symmetric edge of the v component")

  call fill_array_2d(IsdB, jsd, u2, ex) ; call fill_array_2d(isd, JsdB, v2, ex)
  call fill_symmetric_edges(u2, v2, fx%G%Domain, scalar=.true.)
  call check(error, u2(ex%isc-1,ex%jsc), point_value(ex%iec, ex%jsc, 1, ex), more="edge of a scalar pair")

  ! A staggering that has no edges to fill does nothing.
  call fill_array_2d(IsdB, jsd, u2, ex) ; call fill_array_2d(isd, JsdB, v2, ex)
  u0(:,:) = u2(:,:) ; v0(:,:) = v2(:,:)
  call fill_symmetric_edges(u2, v2, fx%G%Domain, stagger=AGRID)
  call check(error, count(u2 /= u0) + count(v2 /= v0), 0, more="A-grid has no edges to fill")

  ! A domain that is not symmetric has no edges to fill.
  call clone_MOM_domain(fx%G%Domain, dom_ns, symmetric=.false.)
  call fill_symmetric_edges(u2, v2, dom_ns)
  call check(error, count(u2 /= u0) + count(v2 /= v0), 0, more="domain without symmetric memory")
  call check(error, dom_ns%symmetric, .false., more="the clone of the domain is not symmetric")
  call check(error, same_domain(fx%G%Domain%mpp_domain, dom_ns%mpp_domain), .true., &
             more="the clone of the domain has the same decomposition")
  call deallocate_MOM_domain(dom_ns)

  deallocate(u2, v2, u0, v0)
  call test_fixture_end(fx)
end subroutine test_symmetric_edges

!> The layout follows the aspect ratio of the domain, with a number of divisions in x that divides the number of PEs
subroutine test_define_layout(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  integer, parameter :: ncase = 8 ! The number of test cases
  integer, parameter :: n_global(2,ncase) = reshape([360, 180,  4, 3,  100, 100,  100, 100, &
                                                     10, 100,  1000, 10,  100, 200,  5, 50], [2, ncase])
  integer, parameter :: ndivs(ncase) = [12, 1, 7, 6, 4, 16, 8, 1] ! The numbers of PEs in the cases
  integer, parameter :: want(2,ncase) = reshape([4, 3,  1, 1,  1, 7,  2, 3, &
                                                 1, 4,  16, 1,  2, 4,  1, 1], [2, ncase])
  integer :: n, layout(2) ! A case index and the layout
  character(len=40) :: label ! A label for the case

  do n=1,ncase
    write(label, '("layout of ",i0," PEs for ",i0,"x",i0," points")') ndivs(n), n_global(1,n), n_global(2,n)
    call MOM_define_layout(n_global(:,n), ndivs(n), layout)
    call check_int_array(error, layout, want(:,n), more=trim(label))
  enddo
end subroutine test_define_layout

!> Write a parameter file with the given lines and open it
subroutine open_params(name, lines, PF)
  character(len=*), intent(in) :: name !< The file name
  character(len=*), intent(in) :: lines(:) !< The lines of the file
  type(param_file_type), intent(out) :: PF !< The parameter file that is opened
  integer :: unit, n ! A file unit and a line index

  open(newunit=unit, file=name, status='replace', action='write')
  do n=1,size(lines) ; write(unit, '(a)') trim(lines(n)) ; enddo
  write(unit, '(a)') 'DOCUMENT_FILE = ""'
  close(unit)
  call open_param_file(name, PF)
  call remove_file(name) ! The parameters were read when the file was opened
end subroutine open_params

!> Domains set up from parameters have the sizes, halos, layout and memory model that are requested
subroutine test_domains_init(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup, used to start the infrastructure
  type(param_file_type) :: PF ! The parameters of a test
  type(MOM_domain_type), pointer :: dom => NULL() ! The domain that is set up
  integer :: ni, nj ! The global sizes of a domain
  integer :: isc, iec, jsc, jec, isd, ied, jsd, jed ! The indices of a domain
  integer :: min_halo(2) ! The smallest halo sizes

  call test_fixture_init(fx, "domains_init")

  ! Dynamic memory, a layout from the number of PEs, and halos with different widths in x and y
  call open_params("domains_init_a", [character(len=60) :: 'NIGLOBAL = 8', 'NJGLOBAL = 6', 'NIHALO = 3', &
                   'NJHALO = 1', 'REENTRANT_Y = True', 'TOPO_CONFIG = "flat"'], PF)
  call MOM_domains_init(dom, PF, symmetric=.true.)
  call close_param_file(PF)
  call get_global_shape(dom, ni, nj)
  call get_domain_extent(dom, isc, iec, jsc, jec, isd, ied, jsd, jed)
  call check(error, ni, 8, more="global size in x")
  call check(error, nj, 6, more="global size in y")
  call check(error, (iec - isc) + 1, 8, more="compute size in x for one PE")
  call check(error, (jec - jsc) + 1, 6, more="compute size in y for one PE")
  call check(error, isc - isd, 3, more="western halo width")
  call check(error, ied - iec, 3, more="eastern halo width")
  call check(error, jsc - jsd, 1, more="southern halo width")
  call check(error, jed - jec, 1, more="northern halo width")
  call check_int_array(error, dom%layout, [1, 1], more="layout for one PE")
  call check(error, dom%symmetric, .true., more="symmetric memory")
  call deallocate_MOM_domain(dom)

  ! A domain that is not symmetric, with default halos from the arguments that are raised by min_halo, and a layout
  ! that sets only the number of divisions in x.
  min_halo = [5, 1]
  call open_params("domains_init_b", [character(len=60) :: 'NIGLOBAL = 8', 'NJGLOBAL = 6', 'LAYOUT = 1, 0', &
                   'TOPO_CONFIG = "flat"', 'TRIPOLAR_N = True', 'REENTRANT_Y = False'], PF)
  call MOM_domains_init(dom, PF, symmetric=.false., NIHALO=2, NJHALO=2, min_halo=min_halo)
  call close_param_file(PF)
  call check_int_array(error, min_halo, [5, 2], more="the halo sizes that are returned in min_halo")
  call get_domain_extent(dom, isc, iec, jsc, jec, isd, ied, jsd, jed)
  call check(error, isc - isd, 5, more="halo width raised by min_halo")
  call check(error, jsc - jsd, 2, more="halo width from the argument")
  call check(error, dom%symmetric, .false., more="memory that is not symmetric")
  call check_int_array(error, dom%layout, [1, 1], more="layout with only the x-divisions set")
  call deallocate_MOM_domain(dom)

  ! Static memory sizes that are given as arguments, with the layout set by the number of PEs in x and y
  call open_params("domains_init_c", [character(len=60) :: 'NIHALO = 2', 'NJHALO = 2', 'TOPO_CONFIG = "flat"'], PF)
  call MOM_domains_init(dom, PF, static_memory=.true., NIHALO=2, NJHALO=2, NIGLOBAL=8, NJGLOBAL=6, &
                        NIPROC=1, NJPROC=1, include_name="MOM_memory_test.h")
  call close_param_file(PF)
  call get_global_shape(dom, ni, nj)
  call check(error, ni, 8, more="static global size in x")
  call check(error, nj, 6, more="static global size in y")
  call check_int_array(error, dom%layout, [1, 1], more="static layout")
  call deallocate_MOM_domain(dom)

  ! A parameter suffix selects other halo and layout parameters, and the domain is named
  call open_params("domains_init_d", [character(len=60) :: 'NIGLOBAL = 8', 'NJGLOBAL = 6', 'NIHALO = 4', &
                   'NIHALO_X = 1', 'NJHALO_X = 2', 'LAYOUT_X = 1, 1', 'NIPROC_X = 1', 'NJPROC_X = 1', &
                   'TOPO_CONFIG = "flat"'], PF)
  call MOM_domains_init(dom, PF, domain_name="SIS_test", param_suffix="_X")
  call close_param_file(PF)
  call get_domain_extent(dom, isc, iec, jsc, jec, isd, ied, jsd, jed)
  call check(error, isc - isd, 1, more="halo width from the suffixed parameter")
  call check(error, jsc - jsd, 2, more="halo width in y from the suffixed parameter")
  call check(error, trim(dom%name), "SIS_test", more="name of the domain")
  call deallocate_MOM_domain(dom)

  ! The numbers of PEs in x and y can be set separately from the layout, and the IO layout is read.
  call open_params("domains_init_e", [character(len=60) :: 'NIGLOBAL = 8', 'NJGLOBAL = 6', 'NIPROC = 1', &
                   'NJPROC = 1', 'LAYOUT = 0, 1', 'IO_LAYOUT = 1, 1', 'TOPO_CONFIG = "flat"', &
                   'NONBLOCKING_UPDATES = True', 'THIN_HALO_UPDATES = False'], PF)
  call MOM_domains_init(dom, PF)
  call close_param_file(PF)
  call check_int_array(error, dom%layout, [1, 1], more="layout from PE counts")
  call check_int_array(error, dom%io_layout, [1, 1], more="IO layout")
  call check(error, dom%nonblocking_updates, .true., more="non-blocking updates are on")
  call check(error, dom%thin_halo_updates, .false., more="thin halo updates are off")
  call deallocate_MOM_domain(dom)

  call test_fixture_end(fx)
end subroutine test_domains_init

!> A domain that is set up with a mask table that masks no PEs, with an unmasked copy of the domain
subroutine test_mask_table(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup, used to start the infrastructure
  type(param_file_type) :: PF ! The parameters of a test
  type(MOM_domain_type), pointer :: dom => NULL(), dom_unmasked => NULL() ! The domains that are set up
  integer :: unit ! A file unit
  integer :: ni, nj ! The global sizes of a domain

  call test_fixture_init(fx, "domains_mask")
  open(newunit=unit, file="domains_test_mask_table", status='replace', action='write')
  write(unit, '(a)') '0'
  write(unit, '(a)') '1,1'
  close(unit)
  call open_params("domains_init_f", [character(len=60) :: 'NIGLOBAL = 8', 'NJGLOBAL = 6', &
                   'MASKTABLE = "domains_test_mask_table"', 'TOPO_CONFIG = "flat"'], PF)
  call MOM_domains_init(dom, PF, MOM_dom_unmasked=dom_unmasked)
  call close_param_file(PF)
  call get_global_shape(dom, ni, nj)
  call check(error, ni, 8, more="global size in x with a mask table")
  call check(error, associated(dom%maskmap), .true., more="the domain has a mask map")
  call check(error, associated(dom_unmasked), .true., more="the unmasked domain is set up")
  call get_global_shape(dom_unmasked, ni, nj)
  call check(error, nj, 6, more="global size in y of the unmasked domain")
  call deallocate_MOM_domain(dom_unmasked)
  call deallocate_MOM_domain(dom)
  call remove_file("domains_test_mask_table")
  call test_fixture_end(fx)
end subroutine test_mask_table

!> Blocks that contain only land, including the buffer points around each block, are found and listed in order
subroutine test_land_blocks(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  integer, parameter :: nx = 8, ny = 4, ibuf = 2, jbuf = 2 ! The sizes of the domain and its buffers
  integer :: mask(nx+2*ibuf, ny+2*jbuf) ! The ocean mask with buffer points
  integer :: table(4,2) ! The i- and j-indices of the masked blocks
  integer :: n ! The number of masked blocks

  mask(:,:) = 1
  call determine_land_blocks(mask, nx, ny, 2, 2, ibuf, jbuf, n)
  call check(error, n, 0, more="no land blocks in an ocean domain")

  ! Land in the first x-block and the last y-block, including all points that its buffers can reach
  mask(1:8, 3:8) = 0
  call determine_land_blocks(mask, nx, ny, 2, 2, ibuf, jbuf, n)
  call check(error, n, 1, more="one land block")
  table(:,:) = 0
  call determine_land_blocks(mask, nx, ny, 2, 2, ibuf, jbuf, n, table(1:1,:))
  call check_int_array(error, table(1,:), [1, 2], more="indices of the land block")

  mask(:,:) = 0
  call determine_land_blocks(mask, nx, ny, 2, 2, ibuf, jbuf, n, table)
  call check(error, n, 4, more="all blocks are land")
  call check_int_array(error, table(:,1), [1, 1, 2, 2], more="i-indices of the land blocks")
  call check_int_array(error, table(:,2), [1, 2, 1, 2], more="j-indices of the land blocks")

  ! One point of ocean in the corner keeps the block that has it and the blocks that its buffers reach.
  mask(nx+2*ibuf, ny+2*jbuf) = 1
  table(:,:) = 0
  call determine_land_blocks(mask, nx, ny, 2, 2, ibuf, jbuf, n, table)
  call check(error, n, 3, more="three land blocks around an ocean point")
  call check_int_array(error, table(1:3,1), [1, 1, 2], more="i-indices of the land blocks with an ocean point")
  call check_int_array(error, table(1:3,2), [1, 2, 1], more="j-indices of the land blocks with an ocean point")
end subroutine test_land_blocks

!> The mask table file has the number of masked blocks, the layout, and the masked blocks that are eliminated, where
!! only enough blocks are eliminated to leave the requested number of PEs.
subroutine test_mask_file(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  character(len=20) :: lines(4) ! The lines of a file
  integer :: unit, n, ios ! A file unit, a line index and an I/O status

  call remove_files(["domains_auto_mask_a", "domains_auto_mask_b"])
  call write_auto_mask_file(reshape([1, 1], [1, 2]), [2, 2], 3, "domains_auto_mask_a")
  lines(:) = ""
  open(newunit=unit, file="domains_auto_mask_a", status='old', action='read')
  do n=1,4
    read(unit, '(a)', iostat=ios) lines(n)
    if (ios /= 0) exit
  enddo
  close(unit)
  call check(error, trim(lines(1)), "1", more="number of masked blocks in a file with one")
  call check(error, trim(lines(2)), "2,2", more="layout in a file with one masked block")
  call check(error, trim(lines(3)), "1,1", more="the masked block in a file with one")
  call check(error, trim(lines(4)), "", more="no more lines in a file with one masked block")

  ! The table can list more blocks than the number that are eliminated.
  call write_auto_mask_file(reshape([1, 3, 2, 1], [2, 2]), [3, 2], 4, "domains_auto_mask_b")
  lines(:) = ""
  open(newunit=unit, file="domains_auto_mask_b", status='old', action='read')
  do n=1,4
    read(unit, '(a)', iostat=ios) lines(n)
    if (ios /= 0) exit
  enddo
  close(unit)
  call check(error, trim(lines(1)), "2", more="number of masked blocks in a file with two")
  call check(error, trim(lines(2)), "3,2", more="layout in a file with two masked blocks")
  call check(error, trim(lines(3)), "1,2", more="the first masked block in a file with two")
  call check(error, trim(lines(4)), "3,1", more="the second masked block in a file with two")
  call remove_files(["domains_auto_mask_a", "domains_auto_mask_b"])
end subroutine test_mask_file

!> The IO layout is the factorization of the number of IO PEs that is closest to the aspect ratio of the layout
!! among those that divide it.
subroutine test_io_layout(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  integer, parameter :: ncase = 5 ! The number of test cases
  integer, parameter :: cases(3,ncase) = reshape([4, 2, 2,  2, 4, 2,  3, 3, 1,  6, 4, 4,  8, 2, 4], [3, ncase])
    ! The number of divisions in x and y of the layout and the number of IO PEs for each case
  integer, parameter :: want(2,ncase) = reshape([2, 1,  1, 2,  1, 1,  2, 2,  4, 1], [2, ncase])
  integer :: n ! A case index
  character(len=40) :: label ! A label for the case

  do n=1,ncase
    write(label, '("IO layout of a ",i0,"x",i0," layout with ",i0," IO PEs")') cases(1,n), cases(2,n), cases(3,n)
    call check_int_array(error, auto_determine_io_layout(cases(1,n), cases(2,n), cases(3,n)), want(:,n), &
                         more=trim(label))
  enddo
end subroutine test_io_layout

!> With the automatic mask table, the layout of the domain and the mask table are found from the topography in a file.
!! The ocean covers the western part of a domain of 16 by 4 points, and the points to the east of it, with the
!! buffer points of two points around each block, are land, so that the eastern half of a layout of two blocks in
!! x is eliminated and a single PE can run the domain.  The layout of three blocks eliminates one block too, but
!! leaves two PEs and so is not used.
subroutine test_auto_mask_table(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup, used to start the infrastructure
  type(param_file_type) :: PF ! The parameters of a test
  type(MOM_domain_type), pointer :: dom => NULL() ! The domain that is set up
  real :: depth(16,4) ! The topography in the file [m]
  character(len=20) :: lines(4) ! The lines of the mask table
  integer :: ncid, dx, dy, vd, ierr, i, unit, n, ios, isc, iec, jsc, jec, isd, ied, jsd, jed, ni, nj

  call remove_files(["domains_auto_topo.nc ", "domains_auto_table  "])
  call test_fixture_init(fx, "domains_auto")
  depth(:,:) = 0.0 ; depth(1:6,:) = 100.0
  ierr = nf90_create("domains_auto_topo.nc", nf90_clobber, ncid)
  ierr = nf90_def_dim(ncid, "nx", 16, dx) ; ierr = nf90_def_dim(ncid, "ny", 4, dy)
  ierr = nf90_def_var(ncid, "depth", nf90_double, [dx, dy], vd)
  ierr = nf90_enddef(ncid)
  ierr = nf90_put_var(ncid, vd, depth)
  ierr = nf90_close(ncid)

  call open_params("domains_auto_a", [character(len=60) :: 'NIGLOBAL = 16', 'NJGLOBAL = 4', 'AUTO_MASKTABLE = True', &
                   'TOPO_CONFIG = "file"', 'TOPO_FILE = "domains_auto_topo.nc"', 'MASKTABLE = "domains_auto_table"', &
                   'REENTRANT_X = False'], PF)
  call MOM_domains_init(dom, PF)
  call close_param_file(PF)
  call get_global_shape(dom, ni, nj)
  call get_domain_extent(dom, isc, iec, jsc, jec, isd, ied, jsd, jed)
  call check(error, ni, 16, more="global size in x with the automatic mask table")
  call check_int_array(error, dom%layout, [2, 1], more="layout found for the automatic mask table")
  call check(error, (iec - isc) + 1, 8, more="the PE that is left has the western block")
  call check_int_array(error, dom%io_layout, [1, 1], more="IO layout when no IO PEs are asked for")
  call deallocate_MOM_domain(dom)
  lines(:) = ""
  open(newunit=unit, file="domains_auto_table", status='old', action='read')
  do n=1,4
    read(unit, '(a)', iostat=ios) lines(n)
    if (ios /= 0) exit
  enddo
  close(unit)
  call check(error, trim(lines(1)), "1", more="one block is masked in the automatic mask table")
  call check(error, trim(lines(2)), "2,1", more="layout in the automatic mask table")
  call check(error, trim(lines(3)), "2,1", more="the eastern block is masked in the automatic mask table")
  call check(error, trim(lines(4)), "", more="no more lines in the automatic mask table")

  ! The IO layout is also found from the layout, by a factor or by a target number of IO PEs
  call open_params("domains_auto_b", [character(len=60) :: 'NIGLOBAL = 16', 'NJGLOBAL = 4', 'AUTO_MASKTABLE = True', &
                   'TOPO_CONFIG = "file"', 'TOPO_FILE = "domains_auto_topo.nc"', 'MASKTABLE = "domains_auto_table"', &
                   'REENTRANT_X = False', 'AUTO_IO_LAYOUT_FAC = 2'], PF)
  call MOM_domains_init(dom, PF)
  call close_param_file(PF)
  call check_int_array(error, dom%io_layout, [1, 1], more="IO layout from a factor of 2")
  call deallocate_MOM_domain(dom)

  call open_params("domains_auto_c", [character(len=60) :: 'NIGLOBAL = 16', 'NJGLOBAL = 4', 'AUTO_MASKTABLE = True', &
                   'TOPO_CONFIG = "file"', 'TOPO_FILE = "domains_auto_topo.nc"', 'MASKTABLE = "domains_auto_table"', &
                   'REENTRANT_X = False', 'TARGET_IO_PES = 2'], PF)
  call MOM_domains_init(dom, PF)
  call close_param_file(PF)
  call check_int_array(error, dom%io_layout, auto_determine_io_layout(2, 1, 2), more="IO layout from 2 IO PEs")
  call deallocate_MOM_domain(dom)

  ! A domain that is periodic in y has the same land block, as the land is the same in every row
  call open_params("domains_auto_d", [character(len=60) :: 'NIGLOBAL = 16', 'NJGLOBAL = 4', 'AUTO_MASKTABLE = True', &
                   'TOPO_CONFIG = "file"', 'TOPO_FILE = "domains_auto_topo.nc"', 'MASKTABLE = "domains_auto_table"', &
                   'REENTRANT_X = False', 'REENTRANT_Y = True'], PF)
  call MOM_domains_init(dom, PF)
  call close_param_file(PF)
  call check_int_array(error, dom%layout, [2, 1], more="layout for a domain that is periodic in y")
  call deallocate_MOM_domain(dom)
  call test_fixture_end(fx)
  call remove_files(["domains_auto_topo.nc ", "domains_auto_table  "])
end subroutine test_auto_mask_table

end module MOM_domains_tests
