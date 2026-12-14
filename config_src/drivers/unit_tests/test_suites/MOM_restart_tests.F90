! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the restart registry of MOM_restart: registering fields of every rank, saving them to restart files,
!! restoring them with a second registry, and the queries about which fields and files are there.
!!
!! The fields are filled with numbers of the form 0.125*(i + 7*j + 31*k) + offset, which are exactly representable, and
!! are held in internal units that are rescaled when the driver sets rescaling powers.  They are registered with the
!! conversion factors from their internal units to MKS units, which are powers of two, so that the restart file holds
!! the same values in MKS units whatever the scaling, and a field that is restored must be the same as the one that
!! was saved, bit for bit.  The contents of the files are checked with the netCDF library, independent of the readers
!! of the model.
module MOM_restart_tests

use MOM_checksums, only : field_checksum
use MOM_error_handler, only : MOM_set_verbosity, MOM_get_verbosity
use MOM_grid, only : ocean_grid_type
use MOM_io, only : vardesc, var_desc, axis_info, set_axis_info, delete_axis_info, read_attribute, file_exists
use MOM_domains, only : AGRID, BGRID_NE
use MOM_io, only : CENTER, CORNER, EAST_FACE, NORTH_FACE
use MOM_io_tests, only : fv, fill2, fill3, nbad2, nbad3, crange, flat2, flat3
use MOM_io_tests, only : read_raw, check_var, check_att, is_neg_zero, remove_files
use MOM_restart, only : MOM_restart_CS, restart_init, restart_end, restore_state, register_restart_field
use MOM_restart, only : register_restart_pair, save_restart, query_initialized, set_initialized
use MOM_restart, only : only_read_from_restarts, restart_registry_lock, restart_init_end, restart_files_exist
use MOM_restart, only : determine_is_new_run, is_new_run, copy_restart_var, copy_restart_vector
use MOM_restart, only : register_restart_field_as_obsolete
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, check_real_array, check_int_array, fail
use MOM_time_manager, only : time_type, set_time, time_type_to_real, set_date
use MOM_time_manager, only : set_calendar_type, get_calendar_type, NOLEAP
use netcdf, only : nf90_open, nf90_close, nf90_inq_varid, nf90_put_var, nf90_write, nf90_noerr
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

!> The arrays that are registered for restarts in the tests, all with the target attribute
type :: rst_fields
  real, allocatable :: a2(:,:)     !< A field at tracer points [Z ~> m]
  real, allocatable :: q2(:,:)     !< A field at corner points [nondim]
  real, allocatable :: u2(:,:)     !< A field at u-points [L T-1 ~> m s-1]
  real, allocatable :: v2(:,:)     !< A field at v-points [L T-1 ~> m s-1]
  real, allocatable :: h3(:,:,:)   !< A layer field at tracer points [H ~> m or kg m-2]
  real, allocatable :: w3(:,:,:)   !< A field at the interfaces [nondim]
  real, allocatable :: u3(:,:,:)   !< A layer field at u-points [L T-1 ~> m s-1]
  real, allocatable :: v3(:,:,:)   !< A layer field at v-points [L T-1 ~> m s-1]
  real, allocatable :: e3(:,:,:)   !< A field with an extra axis of size 2 [nondim]
  real, allocatable :: t4(:,:,:,:) !< A field with extra axes of sizes 2 and 3 [nondim]
  real, allocatable :: prof(:)     !< A profile in the layers [Z ~> m]
  real :: s0                       !< A scalar [T ~> s]
end type rst_fields

contains

!> Collect the tests of the restarts
subroutine collect_tests(testsuite)
  type(unittest_type), allocatable, intent(out) :: testsuite(:) !< The tests

  testsuite = [ &
      new_unittest("save and restore fields of every rank", test_roundtrip), &
      new_unittest("save and restore with the indexing rotated by a half turn", test_rotated), &
      new_unittest("registry: locking, obsolete fields and unknown names", test_registry), &
      new_unittest("restart files: existence, new runs, several files and explicit names", test_files), &
      new_unittest("read a variable from the restart files without a registry", test_only_read), &
      new_unittest("checksums in the files and the options that change them", test_checksums), &
      new_unittest("copy restart variables and vectors", test_copy), &
      new_unittest("fields that are not mandatory and files with extra fields", test_optional), &
      new_unittest("time-stamped file names, replaced names and unsigned zeros", test_names_and_parallel), &
      new_unittest("initialized flags set and queried with arrays that are not registered", test_pointer_flags), &
      new_unittest("time stamps of far years and verbose output", test_far_years_and_pes), &
      new_unittest("restart files written by the PEs separately", test_parallel_files), &
      new_unittest("a pair of 4-d fields", test_pair_4d) &
      ]
end subroutine collect_tests

!> Allocate the arrays of a set of fields with the sizes of the grid, and set them to zero
subroutine alloc_fields(F, G, nk)
  type(rst_fields),      intent(inout) :: F  !< The fields
  type(ocean_grid_type), intent(in)    :: G  !< The ocean's grid structure
  integer,               intent(in)    :: nk !< The number of layers

  allocate(F%a2(G%isd:G%ied, G%jsd:G%jed), source=0.0)
  allocate(F%q2(G%IsdB:G%IedB, G%JsdB:G%JedB), source=0.0)
  allocate(F%u2(G%IsdB:G%IedB, G%jsd:G%jed), source=0.0)
  allocate(F%v2(G%isd:G%ied, G%JsdB:G%JedB), source=0.0)
  allocate(F%h3(G%isd:G%ied, G%jsd:G%jed, nk), source=0.0)
  allocate(F%w3(G%isd:G%ied, G%jsd:G%jed, nk+1), source=0.0)
  allocate(F%u3(G%IsdB:G%IedB, G%jsd:G%jed, nk), source=0.0)
  allocate(F%v3(G%isd:G%ied, G%JsdB:G%JedB, nk), source=0.0)
  allocate(F%e3(G%isd:G%ied, G%jsd:G%jed, 2), source=0.0)
  allocate(F%t4(G%isd:G%ied, G%jsd:G%jed, 2, 3), source=0.0)
  allocate(F%prof(nk), source=0.0)
  F%s0 = 0.0
end subroutine alloc_fields

!> The value of a 4-d array of the tests [a]
real function fv4(i, j, k, m, off)
  integer, intent(in) :: i   !< The zonal index
  integer, intent(in) :: j   !< The meridional index
  integer, intent(in) :: k   !< The index on the first extra axis
  integer, intent(in) :: m   !< The index on the second extra axis
  real,    intent(in) :: off !< An offset [a]

  fv4 = fv(i, j, k, off + 16.0*real(m))
end function fv4

!> Set the fields to the patterns, in internal units
subroutine fill_fields(F, fx, off)
  type(rst_fields),        intent(inout) :: F   !< The fields
  type(test_fixture_type), intent(in)    :: fx  !< The model setup, with the unit scaling
  real,                    intent(in)    :: off !< An offset that distinguishes one set from another [a]
  integer :: i, j, k, m

  call fill2(F%a2, off, fx%US%m_to_Z)
  call fill2(F%q2, off + 1.0, 1.0)
  call fill2(F%u2, off + 2.0, fx%US%m_s_to_L_T)
  call fill2(F%v2, off + 3.0, fx%US%m_s_to_L_T)
  call fill3(F%h3, off + 4.0, 1.0 / fx%GV%H_to_MKS)
  call fill3(F%w3, off + 5.0, 1.0)
  call fill3(F%u3, off + 6.0, fx%US%m_s_to_L_T)
  call fill3(F%v3, off + 7.0, fx%US%m_s_to_L_T)
  call fill3(F%e3, off + 8.0, 1.0)
  do m=1,3 ; do k=1,2 ; do j=lbound(F%t4,2),ubound(F%t4,2) ; do i=lbound(F%t4,1),ubound(F%t4,1)
    F%t4(i,j,k,m) = fv4(i, j, k, m, off + 9.0)
  enddo ; enddo ; enddo ; enddo
  do k=1,size(F%prof) ; F%prof(k) = fx%US%m_to_Z * (0.25*real(k) + off) ; enddo
  F%s0 = fx%US%s_to_T * (7.0 + off)
end subroutine fill_fields

!> Register all of the fields for restarts
subroutine register_fields(F, CS, fx, mandatory)
  type(rst_fields), target, intent(inout) :: F    !< The fields
  type(MOM_restart_CS),     intent(inout) :: CS   !< The restart control structure
  type(test_fixture_type),  intent(in)    :: fx   !< The model setup, with the unit scaling
  logical,                  intent(in)    :: mandatory !< If true, the fields must be found when restoring
  type(axis_info) :: ex(2)
  type(vardesc) :: vu, vv, vu3, vv3

  call set_axis_info(ex(1), "cat", ax_size=2, units="1", longname="Category")
  call set_axis_info(ex(2), "band", ax_size=3, units="1", longname="Band")
  call register_restart_field(F%a2, "a2d", mandatory, CS, longname="A tracer-point field", units="m", &
                              conversion=fx%US%Z_to_m, hor_grid='h', z_grid='1')
  call register_restart_field(F%q2, "q2d", mandatory, CS, units="1", hor_grid='q', z_grid='1')
  vu = var_desc("u2d", units="m s-1", longname="A u-point field", hor_grid='u', z_grid='1')
  vv = var_desc("v2d", units="m s-1", longname="A v-point field", hor_grid='v', z_grid='1')
  call register_restart_pair(F%u2, F%v2, vu, vv, mandatory, CS, conversion=fx%US%L_T_to_m_s)
  call register_restart_field(F%h3, "h3d", mandatory, CS, units="m", conversion=fx%GV%H_to_MKS)
  call register_restart_field(F%w3, "w3d", mandatory, CS, units="1", z_grid='i')
  vu3 = var_desc("u3d", units="m s-1", hor_grid='u', z_grid='L')
  vv3 = var_desc("v3d", units="m s-1", hor_grid='v', z_grid='L')
  call register_restart_pair(F%u3, F%v3, vu3, vv3, mandatory, CS, conversion=fx%US%L_T_to_m_s)
  call register_restart_field(F%prof, "prof", mandatory, CS, units="m", conversion=fx%US%Z_to_m)
  call register_restart_field(F%s0, "s0d", mandatory, CS, units="s", conversion=fx%US%T_to_s)
  ! save_restart only passes the extra axes of the last field of a file on to the file, so the fields with extra
  ! axes are registered last, with the field that has both of the axes at the very end.
  call register_restart_field(F%e3, "e3d", mandatory, CS, units="1", extra_axes=ex(1:1))
  call register_restart_field(F%t4, "t4d", mandatory, CS, units="1", extra_axes=ex)
  call delete_axis_info(ex)
end subroutine register_fields

!> The number of points of the compute domain at which two 2-d arrays differ
integer function nd2(a, b, r)
  real, allocatable, intent(in) :: a(:,:) !< The first array [A ~> a]
  real, allocatable, intent(in) :: b(:,:) !< The second array, of the same shape and bounds [A ~> a]
  integer, intent(in) :: r(4)   !< The first and last indices in i and then j of the compute domain

  nd2 = count(a(r(1):r(2),r(3):r(4)) /= b(r(1):r(2),r(3):r(4)))
end function nd2

!> The number of points of the compute domain at which two 3-d arrays differ
integer function nd3(a, b, r)
  real, allocatable, intent(in) :: a(:,:,:) !< The first array [A ~> a]
  real, allocatable, intent(in) :: b(:,:,:) !< The second array, of the same shape and bounds [A ~> a]
  integer, intent(in) :: r(4)     !< The first and last indices in i and then j of the compute domain

  nd3 = count(a(r(1):r(2),r(3):r(4),:) /= b(r(1):r(2),r(3):r(4),:))
end function nd3

!> The number of values, of all of the fields, that differ in the compute domain between two sets of fields
integer function ndiff_fields(F, H, G)
  type(rst_fields),      intent(in) :: F !< The first set of fields
  type(rst_fields),      intent(in) :: H !< The second set of fields
  type(ocean_grid_type), intent(in) :: G !< The ocean's grid structure
  integer :: rh(4), ru(4), rv(4), rq(4), i, j, k, m

  rh = crange(G, CENTER) ; ru = crange(G, EAST_FACE) ; rv = crange(G, NORTH_FACE) ; rq = crange(G, CORNER)
  ndiff_fields = nd2(F%a2, H%a2, rh) + nd2(F%q2, H%q2, rq) + nd2(F%u2, H%u2, ru) + nd2(F%v2, H%v2, rv) &
               + nd3(F%h3, H%h3, rh) + nd3(F%w3, H%w3, rh) + nd3(F%u3, H%u3, ru) + nd3(F%v3, H%v3, rv) &
               + nd3(F%e3, H%e3, rh) + count(F%prof /= H%prof)
  do m=1,3 ; do k=1,2 ; do j=rh(3),rh(4) ; do i=rh(1),rh(2)
    if (F%t4(i,j,k,m) /= H%t4(i,j,k,m)) ndiff_fields = ndiff_fields + 1
  enddo ; enddo ; enddo ; enddo
  if (F%s0 /= H%s0) ndiff_fields = ndiff_fields + 1
end function ndiff_fields

!> Test saving fields of every rank to a restart file and restoring them with another registry
subroutine test_roundtrip(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(ocean_grid_type), pointer :: G => NULL()
  type(MOM_restart_CS), pointer :: CS1 => NULL(), CS2 => NULL()
  type(rst_fields), target :: F1, F2
  type(time_type) :: t_save, t_read
  character(len=*), parameter :: fn = "rst_roundtrip.nc"
  real, allocatable :: expect(:)
  integer :: nk, rh(4), ru(4), rv(4), rq(4), nfiles, k, m
  logical :: ok

  call test_fixture_init(fx, "rst_roundtrip", [character(len=60) :: 'RESTARTFILE = rst_roundtrip'])
  call remove_files([character(len=40) :: "rst_roundtrip.nc"])
  G => fx%G ; nk = fx%GV%ke
  rh = crange(G, CENTER) ; ru = crange(G, EAST_FACE) ; rv = crange(G, NORTH_FACE) ; rq = crange(G, CORNER)
  call alloc_fields(F1, G, nk) ; call alloc_fields(F2, G, nk)
  call fill_fields(F1, fx, 0.0)

  call restart_init(fx%PF, CS1)
  call check(error, associated(CS1), .true., more="restart_init allocates the control structure")
  call register_fields(F1, CS1, fx, .true.)
  call check(error, restart_files_exist('r', './', G, CS1), .false., more="no restart files before saving")
  t_save = set_time(43200, 3)
  call save_restart('./', t_save, G, CS1, GV=fx%GV, num_rest_files=nfiles)
  call check(error, nfiles, 1, more="number of restart files written")
  call check(error, file_exists(fn), .true., more="the restart file is written with the name root and .nc")
  call check(error, restart_files_exist('r', './', G, CS1), .true., more="restart files exist after saving")

  ! The file holds the fields in MKS units, with the vertical axes of the grid and the time of the save
  call check_var(error, fn, "a2d", [4, 3, 1], flat2(rh, 0.0))
  call check_var(error, fn, "q2d", [5, 4, 1], flat2(rq, 1.0))
  call check_var(error, fn, "u2d", [5, 3, 1], flat2(ru, 2.0))
  call check_var(error, fn, "v2d", [4, 4, 1], flat2(rv, 3.0))
  call check_var(error, fn, "h3d", [4, 3, nk, 1], flat3(rh, nk, 4.0))
  call check_var(error, fn, "w3d", [4, 3, nk+1, 1], flat3(rh, nk+1, 5.0))
  call check_var(error, fn, "u3d", [5, 3, nk, 1], flat3(ru, nk, 6.0))
  call check_var(error, fn, "v3d", [4, 4, nk, 1], flat3(rv, nk, 7.0))
  call check_var(error, fn, "e3d", [4, 3, 2, 1], flat3(rh, 2, 8.0))
  allocate(expect(0))
  do m=1,3 ; expect = [expect, flat3(rh, 2, 9.0 + 16.0*real(m))] ; enddo
  call check_var(error, fn, "t4d", [4, 3, 2, 3, 1], expect)
  deallocate(expect) ; allocate(expect(nk)) ; expect(:) = 0.25*real([(k, k=1,nk)])
  call check_var(error, fn, "prof", [nk, 1], expect)
  call check_var(error, fn, "s0d", [1], [7.0])
  call check_var(error, fn, "Time", [1], [3.5])
  call check_var(error, fn, "Layer", [nk], fx%GV%sLayer(1:nk))
  call check_att(error, fn, "units", "m s-1", varname="u2d")
  call check_att(error, fn, "long_name", "A tracer-point field", varname="a2d")

  ! A second registry restores the fields into arrays that start at zero
  call restart_init(fx%PF, CS2)
  call register_fields(F2, CS2, fx, .true.)
  call check(error, query_initialized("a2d", CS2), .false., more="a field is not initialized before restoring")
  call restore_state('r', './', t_read, G, CS2)
  call check(error, ndiff_fields(F1, F2, G), 0, more="every restored value equals the saved one, bitwise")
  call check_real(error, time_type_to_real(t_read), 302400.0, more="the restored time [s]", thr=0.0)
  call check(error, query_initialized("a2d", CS2), .true., more="a restored field is initialized, by name")
  call check(error, query_initialized(F2%h3, CS2), .true., more="a restored 3-d field is initialized, by array")
  call check(error, query_initialized(F2%prof, CS2), .true., more="a restored profile is initialized, by array")
  call check(error, query_initialized(F2%s0, CS2), .true., more="a restored scalar is initialized, by array")
  call check(error, query_initialized(F2%t4, CS2), .true., more="a restored 4-d field is initialized, by array")
  call check(error, query_initialized(F2%a2, CS2), .true., more="a restored 2-d field is initialized, by array")
  call check(error, query_initialized(F2%a2, "a2d", CS2), .true., more="initialized, by array and name")
  call check(error, query_initialized(F2%h3, "h3d", CS2), .true., more="3-d initialized, by array and name")
  call check(error, query_initialized(F2%t4, "t4d", CS2), .true., more="4-d initialized, by array and name")
  call check(error, query_initialized(F2%prof, "prof", CS2), .true., more="1-d initialized, by array and name")
  call check(error, query_initialized(F2%s0, "s0d", CS2), .true., more="0-d initialized, by array and name")
  call check(error, query_initialized("not_a_field", CS2), .false., more="an unknown field is not initialized")

  call restart_end(CS1) ; call restart_end(CS2)
  call check(error, associated(CS1) .or. associated(CS2), .false., &
             more="restart_end deallocates the control structures")
  call test_fixture_end(fx)
end subroutine test_roundtrip


!> Check the checksum that a restart file holds for a field against the one of the values that it is expected to have
subroutine check_checksum(error, fn, name, vals)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  character(len=*), intent(in) :: fn      !< The name of the file
  character(len=*), intent(in) :: name    !< The name of the variable
  real,             intent(in) :: vals(:,:,:) !< The values that the variable is expected to hold, in MKS units [a]
  character(len=:), allocatable :: val
  character(len=16) :: want
  logical :: found

  call read_attribute(fn, "checksum", val, varname=name, found=found)
  write(want, '(Z16)') field_checksum(vals)
  call check(error, found, .true., more="the checksum of "//trim(name)//" is in "//trim(fn))
  if (found) call check(error, trim(adjustl(val)), trim(adjustl(want)), &
                        more="the checksum of "//trim(name)//" in "//trim(fn)//" is that of its values")
end subroutine check_checksum

!> Test the indexing that is rotated by two quarter turns, in which the file holds the rotated fields
!! and the vectors change sign
subroutine test_rotated(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(ocean_grid_type), pointer :: G => NULL()
  type(MOM_restart_CS), pointer :: CS1 => NULL(), CS2 => NULL()
  type(rst_fields), target :: F1, F2
  type(time_type) :: t_read
  character(len=*), parameter :: fn = "rst_rotated.nc"
  integer :: nk, rh(4), ru(4), rv(4), i, j, k, n
  real, allocatable :: want(:)

  call test_fixture_init(fx, "rst_rotated", [character(len=60) :: 'RESTARTFILE = rst_rotated', &
                         'ROTATE_INDEX = True', 'INDEX_TURNS = 2'])
  call remove_files([character(len=40) :: "rst_rotated.nc"])
  G => fx%G ; nk = fx%GV%ke
  rh = crange(G, CENTER) ; ru = crange(G, EAST_FACE) ; rv = crange(G, NORTH_FACE)
  call alloc_fields(F1, G, nk) ; call alloc_fields(F2, G, nk)
  call fill_fields(F1, fx, 0.0)
  call restart_init(fx%PF, CS1)
  call register_fields(F1, CS1, fx, .true.)
  call save_restart('./', set_time(0, 2), G, CS1, GV=fx%GV)

  ! A half turn of the arrays sends the point i to isd + ied - i, and the same in j.  The points of a staggered
  ! array are sent to those of the same array, as the arrays have the same bounds.  The components of vectors
  ! change sign, and scalars do not.
  allocate(want(12)) ; n = 0
  do j=rh(3),rh(4) ; do i=rh(1),rh(2)
    n = n + 1 ; want(n) = fv(G%isd + G%ied - i, G%jsd + G%jed - j, 0, 0.0)
  enddo ; enddo
  call check_var(error, fn, "a2d", [4, 3, 1], want)
  deallocate(want) ; allocate(want(15)) ; n = 0
  do j=ru(3),ru(4) ; do i=ru(1),ru(2)
    n = n + 1 ; want(n) = -fv(G%IsdB + G%IedB - i, G%jsd + G%jed - j, 0, 2.0)
  enddo ; enddo
  call check_var(error, fn, "u2d", [5, 3, 1], want)
  deallocate(want) ; allocate(want(16)) ; n = 0
  do j=rv(3),rv(4) ; do i=rv(1),rv(2)
    n = n + 1 ; want(n) = -fv(G%isd + G%ied - i, G%JsdB + G%JedB - j, 0, 3.0)
  enddo ; enddo
  call check_var(error, fn, "v2d", [4, 4, 1], want)
  deallocate(want) ; allocate(want(12*nk)) ; n = 0
  do k=1,nk ; do j=rh(3),rh(4) ; do i=rh(1),rh(2)
    n = n + 1 ; want(n) = fv(G%isd + G%ied - i, G%jsd + G%jed - j, k, 4.0)
  enddo ; enddo ; enddo
  call check_var(error, fn, "h3d", [4, 3, nk, 1], want)

  call restart_init(fx%PF, CS2)
  call register_fields(F2, CS2, fx, .true.)
  call restore_state('r', './', t_read, G, CS2)
  call check(error, ndiff_fields(F1, F2, G), 0, more="restored values equal the saved ones after a half turn, bitwise")
  call check_real(error, time_type_to_real(t_read), 172800.0, more="the restored time [s]", thr=0.0)
  call restart_end(CS1) ; call restart_end(CS2)
  call test_fixture_end(fx)
end subroutine test_rotated

!> Test the registry: the lock, restart_init_end, obsolete fields, unknown names and a second call to restart_init
subroutine test_registry(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(MOM_restart_CS), pointer :: CS => NULL(), CS_same => NULL(), CS_empty => NULL()
  real, target :: x(2,2), y(2,2), z0
  real, target :: c1(3), c2(2,2,2)
  logical :: before_set

  call test_fixture_init(fx, "rst_registry", [character(len=60) :: 'RESTARTFILE = rst_registry'])
  x(:,:) = 1.0 ; y(:,:) = 2.0 ; z0 = 3.0

  call restart_init(fx%PF, CS)
  CS_same => CS
  call restart_init(fx%PF, CS)
  call check(error, associated(CS, CS_same), .true., &
             more="a second restart_init leaves the control structure as it was")
  call register_restart_field(x, "x", .false., CS)
  call register_restart_field(y, "y", .false., CS, longname="Y", units="m", t_grid='1', hor_grid='h', z_grid='1')
  call register_restart_field(z0, "z0", .false., CS, t_grid='1')

  call check(error, query_initialized("x", CS), .false., more="x is not initialized when registered")
  call check(error, query_initialized(x, CS), .false., more="x is not initialized when registered, by array")
  call set_initialized("x", CS)
  call check(error, query_initialized("x", CS), .true., more="x is initialized by name after set_initialized")
  call check(error, query_initialized(x, CS), .true., more="x is initialized by array after set_initialized by name")
  call check(error, query_initialized(y, CS), .false., more="y is still not initialized")
  call set_initialized(y, "y", CS)
  call check(error, query_initialized(y, "y", CS), .true., more="y is initialized by array and name")
  call set_initialized(z0, "z0", CS)
  call check(error, query_initialized(z0, CS), .true., more="the scalar is initialized by array")
  call set_initialized("no_such_field", CS)
  call check(error, query_initialized("no_such_field", CS), .false., more="an unknown name is not initialized")
  before_set = query_initialized(c1, "x", CS)
  call check(error, before_set, .true., more="a field that is not registered by array is looked up by name")
  before_set = query_initialized(c2, "nobody", CS)
  call check(error, before_set, .false., more="an unknown name and array are not initialized")

  ! Fields can be registered again after the registry is locked and then unlocked
  call restart_registry_lock(CS)
  call restart_registry_lock(CS, unlocked=.true.)
  call register_restart_field(c1, "c1", .false., CS, hor_grid='1', z_grid='1', units="1")
  call check(error, query_initialized("c1", CS), .false., more="a field registered after unlocking is not initialized")
  call register_restart_field_as_obsolete("old_name", "new_name", CS)

  ! restart_init_end locks the registry, and removes one with no fields
  call restart_init_end(CS)
  call check(error, associated(CS), .true., more="a registry with fields is kept by restart_init_end")
  call restart_init(fx%PF, CS_empty)
  call restart_init_end(CS_empty)
  call check(error, associated(CS_empty), .false., more="a registry with no fields is removed by restart_init_end")
  call restart_end(CS)
  call test_fixture_end(fx)
end subroutine test_registry

!> Test restart_files_exist, determine_is_new_run, is_new_run, and restoring from several files and from
!! files that are named explicitly
subroutine test_files(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(ocean_grid_type), pointer :: G => NULL()
  type(MOM_restart_CS), pointer :: CSa => NULL(), CSb => NULL(), CSr => NULL(), CSn => NULL()
  type(rst_fields), target :: Fa, Fb, Fr
  type(time_type) :: t_read
  integer :: nk, rh(4)
  logical :: new_run

  call remove_files([character(len=40) :: "rst_files.nc", "rst_files_1.nc"])
  call test_fixture_init(fx, "rst_files")
  G => fx%G ; nk = fx%GV%ke ; rh = crange(G, CENTER)
  call alloc_fields(Fa, G, nk) ; call alloc_fields(Fb, G, nk) ; call alloc_fields(Fr, G, nk)
  call fill_fields(Fa, fx, 0.0) ; call fill_fields(Fb, fx, 32.0)

  ! Whether this is a new run follows from the name of the restart file and whether files exist
  call restart_init(fx%PF, CSn, restart_root="rst_files_none")
  new_run = determine_is_new_run("n", "./", G, CSn)
  call check(error, new_run, .true., more="the name n is a new run")
  call check(error, is_new_run(CSn), .true., more="is_new_run returns the result of determine_is_new_run")
  new_run = determine_is_new_run("", "./", G, CSn)
  call check(error, new_run, .true., more="a blank name is a new run")
  new_run = determine_is_new_run("F", "./", G, CSn)
  call check(error, new_run, .true., more="the name F is a new run if there are no restart files")
  new_run = determine_is_new_run("r", "./", G, CSn)
  call check(error, new_run, .false., more="the name r is not a new run")
  call check(error, is_new_run(CSn), .false., more="is_new_run returns the latest result")
  new_run = determine_is_new_run("some_file.nc", "./", G, CSn)
  call check(error, new_run, .false., more="a file name is not a new run")
  call check(error, restart_files_exist('r', './', G, CSn), .false., more="no restart files exist before saving")
  call check(error, restart_files_exist('F', './', G, CSn), .false., more="no restart files exist before saving with F")
  call restart_end(CSn)

  ! Two files, the second with the numbered suffix of the first.  The second is saved a day later.
  call restart_init(fx%PF, CSa, restart_root="rst_files")
  call register_restart_field(Fa%a2, "a2d", .true., CSa, units="m", conversion=fx%US%Z_to_m, hor_grid='h', z_grid='1')
  call register_restart_field(Fa%s0, "s0d", .true., CSa, units="s", conversion=fx%US%T_to_s)
  call save_restart('./', set_time(43200, 3), G, CSa)
  call restart_init(fx%PF, CSb, restart_root="rst_files_1")
  call register_restart_field(Fb%h3, "h3d", .true., CSb, units="m", conversion=fx%GV%H_to_MKS)
  call save_restart('./', set_time(43200, 4), G, CSb, GV=fx%GV)
  call check(error, file_exists("rst_files.nc"), .true., more="the first restart file exists")
  call check(error, file_exists("rst_files_1.nc"), .true., more="the second restart file exists")

  call restart_init(fx%PF, CSr, restart_root="rst_files")
  call check(error, restart_files_exist('r', './', G, CSr), .true., more="restart files exist after saving")
  call check(error, restart_files_exist('F', './', G, CSr), .true., more="restart files exist after saving, with F")
  call check(error, restart_files_exist('rst_files_1.nc', './', G, CSr), .true., more="an explicit file exists")
  call check(error, restart_files_exist('rst_files_1', './', G, CSr), .true., &
             more="an explicit file exists without .nc")
  call check(error, restart_files_exist('rst_files_missing', './', G, CSr), .false., &
             more="an explicit file that is not there")
  new_run = determine_is_new_run("F", "./", G, CSr)
  call check(error, new_run, .false., more="the name F is not a new run if there are restart files")
  call register_restart_field(Fr%a2, "a2d", .true., CSr, units="m", conversion=fx%US%Z_to_m, hor_grid='h', z_grid='1')
  call register_restart_field(Fr%s0, "s0d", .true., CSr, units="s", conversion=fx%US%T_to_s)
  call register_restart_field(Fr%h3, "h3d", .true., CSr, units="m", conversion=fx%GV%H_to_MKS)
  call restore_state('F', './', t_read, G, CSr)
  call check(error, nd2(Fr%a2, Fa%a2, rh) + nd3(Fr%h3, Fb%h3, rh), 0, more="fields restored from two files, bitwise")
  call check(error, Fr%s0 == Fa%s0, .true., more="the scalar restored from the first file")
  call check_real(error, time_type_to_real(t_read), 302400.0, more="the time is that of the first file [s]", thr=0.0)
  call check(error, query_initialized("h3d", CSr), .true., more="the field of the second file is initialized")

  ! The same fields from files named explicitly, in the other order
  Fr%a2(:,:) = 0.0 ; Fr%h3(:,:,:) = 0.0 ; Fr%s0 = 0.0
  call restart_end(CSr)
  call restart_init(fx%PF, CSr, restart_root="rst_files")
  call register_restart_field(Fr%a2, "a2d", .true., CSr, units="m", conversion=fx%US%Z_to_m, hor_grid='h', z_grid='1')
  call register_restart_field(Fr%s0, "s0d", .true., CSr, units="s", conversion=fx%US%T_to_s)
  call register_restart_field(Fr%h3, "h3d", .true., CSr, units="m", conversion=fx%GV%H_to_MKS)
  call restore_state('rst_files_1.nc rst_files', './', t_read, G, CSr)
  call check(error, nd2(Fr%a2, Fa%a2, rh) + nd3(Fr%h3, Fb%h3, rh), 0, more="fields restored from named files, bitwise")
  call check_real(error, time_type_to_real(t_read), 388800.0, &
             more="the time is that of the first named file [s]", thr=0.0)
  call restart_end(CSr) ; call restart_end(CSa) ; call restart_end(CSb)
  call test_fixture_end(fx)
end subroutine test_files

!> Test reading single variables from the restart files, with and without a name for the files
subroutine test_only_read(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(ocean_grid_type), pointer :: G => NULL()
  type(MOM_restart_CS), pointer :: CS => NULL(), CSr => NULL()
  type(rst_fields), target :: F1, F2
  real, allocatable :: a2(:,:), h3(:,:,:), t4(:,:,:,:), u3(:,:,:), v3(:,:,:), q2(:,:)
  real, allocatable, target :: bq3(:,:,:) ! A field at corners that is saved for the pairs at corners [nondim]
  real, allocatable :: pa(:,:,:), pb(:,:,:) ! A pair that is read [nondim]
  integer :: nk, rh(4), ru(4), rv(4), rq(4), i, j, k, m, nbad
  logical :: ok

  call test_fixture_init(fx, "rst_only", [character(len=60) :: 'RESTARTFILE = rst_only'])
  call remove_files([character(len=40) :: "rst_only.nc"])
  G => fx%G ; nk = fx%GV%ke ; rh = crange(G, CENTER) ; ru = crange(G, EAST_FACE) ; rv = crange(G, NORTH_FACE)
  call alloc_fields(F1, G, nk) ; call alloc_fields(F2, G, nk)
  call fill_fields(F1, fx, 0.0)
  allocate(bq3(G%IsdB:G%IedB, G%JsdB:G%JedB, nk), source=0.0) ; call fill3(bq3, 20.0, 1.0)
  rq = crange(G, CORNER)
  call restart_init(fx%PF, CS)
  call register_restart_field(bq3, "bq3d", .true., CS, units="1", hor_grid='q', z_grid='L')
  call register_fields(F1, CS, fx, .true.)
  call save_restart('./', set_time(0, 1), G, CS, GV=fx%GV)
  call restart_init(fx%PF, CSr)

  allocate(a2, mold=F1%a2) ; allocate(h3, mold=F1%h3) ; allocate(t4, mold=F1%t4)
  a2(:,:) = 0.0 ; h3(:,:,:) = 0.0 ; t4(:,:,:,:) = 0.0
  call only_read_from_restarts("a2d", a2, G, CSr, directory="./", success=ok, scale=fx%US%m_to_Z)
  call check(error, ok, .true., more="a 2-d variable is found in the restart file")
  call check(error, nbad2(a2, rh, 0.0, fx%US%m_to_Z), 0, more="a 2-d variable read from the restart files, bitwise")
  call only_read_from_restarts("h3d", h3, G, CSr, directory="./", filename="rst_only.nc", success=ok, &
                               scale=2.0)
  call check(error, ok, .true., more="a 3-d variable is found in a named file")
  call check(error, nbad3(h3, rh, 4.0, 2.0), 0, more="a 3-d variable read from a named file with a scale of 2")
  call only_read_from_restarts("t4d", t4, G, CSr, directory="./", success=ok)
  call check(error, ok, .true., more="a 4-d variable is found in the restart file")
  nbad = 0
  do m=1,3 ; do k=1,2 ; do j=rh(3),rh(4) ; do i=rh(1),rh(2)
    if (t4(i,j,k,m) /= fv4(i, j, k, m, 9.0)) nbad = nbad + 1
  enddo ; enddo ; enddo ; enddo
  call check(error, nbad, 0, more="a 4-d variable read from the restart files, bitwise")
  allocate(q2(G%IsdB:G%IedB, G%JsdB:G%JedB)) ; q2(:,:) = 0.0
  call only_read_from_restarts("q2d", q2, G, CSr, position=CORNER, directory="./", success=ok)
  call check(error, nbad2(q2, crange(G, CORNER), 1.0, 1.0), 0, more="a variable at corners read at its position")

  ! A pair of velocity components, at the points of the C-grid by default
  allocate(u3(G%IsdB:G%IedB, G%jsd:G%jed, nk), v3(G%isd:G%ied, G%JsdB:G%JedB, nk)) ; u3(:,:,:) = 0.0 ; v3(:,:,:) = 0.0
  call only_read_from_restarts(u3, v3, "u3d", "v3d", G, CSr, directory="./", success=ok)
  call check(error, ok, .true., more="a pair of variables is found")
  call check(error, nbad3(u3, ru, 6.0, 1.0) + nbad3(v3, rv, 7.0, 1.0), 0, more="a pair of velocity components, bitwise")

  ! The same variable read as a pair at the tracer points and at the corners, with the codes of the staggering
  allocate(pa(G%isd:G%ied, G%jsd:G%jed, nk), source=0.0) ; allocate(pb, source=pa)
  call only_read_from_restarts(pa, pb, "h3d", "h3d", G, CSr, stagger=AGRID, directory="./", success=ok)
  call check(error, ok, .true., more="a pair at tracer points is found")
  call check(error, nbad3(pa, rh, 4.0, 1.0) + nbad3(pb, rh, 4.0, 1.0), 0, more="a pair read at tracer points, bitwise")
  deallocate(pa, pb) ; allocate(pa(G%IsdB:G%IedB, G%JsdB:G%JedB, nk), source=0.0) ; allocate(pb, source=pa)
  call only_read_from_restarts(pa, pb, "bq3d", "bq3d", G, CSr, stagger=BGRID_NE, directory="./", success=ok)
  call check(error, ok, .true., more="a pair at corners is found")
  call check(error, nbad3(pa, rq, 20.0, 1.0) + nbad3(pb, rq, 20.0, 1.0), 0, more="a pair read at corners, bitwise")


  ! What is not there is not found, and the array is left as it was
  a2(:,:) = -5.0
  call only_read_from_restarts("not_there", a2, G, CSr, directory="./", success=ok)
  call check(error, ok, .false., more="a variable that is not in the file is not found")
  call check_real(error, a2(rh(1),rh(3)), -5.0, more="the array of a variable that is not found is unchanged", thr=0.0)
  call only_read_from_restarts("a2d", a2, G, CSr, directory="./no_such_directory/", success=ok)
  call check(error, ok, .false., more="a variable is not found in a directory with no files")
  call only_read_from_restarts("a2d", a2, G, CSr, directory="./", filename="rst_no_such_file.nc", success=ok)
  call check(error, ok, .false., more="a variable is not found in a file that is not there")
  call only_read_from_restarts(u3, v3, "u3d", "not_there", G, CSr, directory="./", success=ok)
  call check(error, ok, .false., more="a pair is not found if one of them is not in the file")
  call restart_end(CS) ; call restart_end(CSr)
  call test_fixture_end(fx)
end subroutine test_only_read

!> Test the checksums that are stored in the files, the option that takes in the edge points of staggered fields
!! and the option that does not require the checksums to match
subroutine test_checksums(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(ocean_grid_type), pointer :: G => NULL()
  type(MOM_restart_CS), pointer :: CS => NULL(), CSr => NULL()
  real, allocatable, target :: a2(:,:), v2(:,:), h3(:,:,:), a2r(:,:), v2r(:,:), h3r(:,:,:)
  real, allocatable :: vm(:,:), am(:,:), hm(:,:,:)
  type(time_type) :: t_read
  character(len=16) :: want
  character(len=:), allocatable :: val
  character(len=*), parameter :: fa = "rst_chk_a.nc", fb = "rst_chk_b.nc", fc = "rst_chk_c.nc"
  integer :: nk, rh(4), rv(4), i, j, k, ncid, vid, ierr, j0
  logical :: found

  call test_fixture_init(fx, "rst_chk_a", [character(len=60) :: 'RESTARTFILE = rst_chk_a'])
  call remove_files([character(len=40) :: &
    "rst_chk_a.nc", &
    "rst_chk_b.nc", &
    "rst_chk_c.nc"])
  G => fx%G ; nk = fx%GV%ke ; rh = crange(G, CENTER) ; rv = crange(G, NORTH_FACE)
  allocate(a2(G%isd:G%ied, G%jsd:G%jed), v2(G%isd:G%ied, G%JsdB:G%JedB), h3(G%isd:G%ied, G%jsd:G%jed, nk))
  call fill2(a2, 0.0, fx%US%m_to_Z) ; call fill2(v2, 3.0, fx%US%m_s_to_L_T) ; call fill3(h3, 4.0, 1.0 / fx%GV%H_to_MKS)
  ! The checksums sum over the 1-based indices from jsc-jsd+1 to jec-jsd+1 of the array that is registered, which for a
  ! v-point array that starts at JsdB is the rows j0 to j0+2 here, and with symmetric checksums also the row before.
  j0 = G%JsdB + (G%jsc - G%jsd)
  allocate(am(4,3), hm(4,3,nk), vm(4,3))
  do j=1,3 ; do i=1,4
    am(i,j) = fv(rh(1)+i-1, rh(3)+j-1, 0, 0.0) ; vm(i,j) = fv(rh(1)+i-1, j0+j-1, 0, 3.0)
    do k=1,nk ; hm(i,j,k) = fv(rh(1)+i-1, rh(3)+j-1, k, 4.0) ; enddo
  enddo ; enddo

  call restart_init(fx%PF, CS)
  call register_restart_field(a2, "a2d", .true., CS, units="m", conversion=fx%US%Z_to_m, hor_grid='h', z_grid='1')
  call register_restart_field(v2, "v2d", .true., CS, units="m s-1", &
             conversion=fx%US%L_T_to_m_s, hor_grid='v', z_grid='1')
  call register_restart_field(h3, "h3d", .true., CS, units="m", conversion=fx%GV%H_to_MKS)
  call save_restart('./', set_time(0, 1), G, CS, GV=fx%GV)
  call restart_end(CS)
  write(want, '(Z16)') field_checksum(am)
  call read_attribute(fa, "checksum", val, varname="a2d", found=found)
  call check(error, found .and. (trim(adjustl(val)) == trim(adjustl(want))), .true., &
             more="stored checksum of a 2-d field")
  write(want, '(Z16)') field_checksum(hm)
  call read_attribute(fa, "checksum", val, varname="h3d", found=found)
  call check(error, found .and. (trim(adjustl(val)) == trim(adjustl(want))), .true., &
             more="stored checksum of a 3-d field")
  write(want, '(Z16)') field_checksum(vm)
  call read_attribute(fa, "checksum", val, varname="v2d", found=found)
  call check(error, found .and. (trim(adjustl(val)) == trim(adjustl(want))), .true., &
             more="stored checksum of a v-point field covers the rows from jsc-jsd+1")
  call test_fixture_end(fx)

  ! With symmetric checksums the southern edge of a field at v-points, which is not reentrant, is also included
  call test_fixture_init(fx, "rst_chk_b", [character(len=60) :: 'RESTARTFILE = rst_chk_b', &
                         'RESTART_SYMMETRIC_CHECKSUMS = True'])
  call restart_init(fx%PF, CS)
  call register_restart_field(a2, "a2d", .true., CS, units="m", conversion=fx%US%Z_to_m, hor_grid='h', z_grid='1')
  call register_restart_field(v2, "v2d", .true., CS, units="m s-1", &
             conversion=fx%US%L_T_to_m_s, hor_grid='v', z_grid='1')
  call save_restart('./', set_time(0, 1), G, CS, GV=fx%GV)
  call restart_end(CS)
  deallocate(vm) ; allocate(vm(4,4))
  do j=1,4 ; do i=1,4 ; vm(i,j) = fv(rh(1)+i-1, j0+j-2, 0, 3.0) ; enddo ; enddo
  write(want, '(Z16)') field_checksum(vm)
  call read_attribute(fb, "checksum", val, varname="v2d", found=found)
  call check(error, found .and. (trim(adjustl(val)) == trim(adjustl(want))), .true., &
             more="with symmetric checksums the stored checksum of a v-point field includes the southern edge")
  write(want, '(Z16)') field_checksum(am)
  call read_attribute(fb, "checksum", val, varname="a2d", found=found)
  call check(error, found .and. (trim(adjustl(val)) == trim(adjustl(want))), .true., &
             more="with symmetric checksums the checksum of a tracer-point field is unchanged")
  call test_fixture_end(fx)

  ! A value in the file is changed, which is not noticed if the checksums are not required
  call test_fixture_init(fx, "rst_chk_c", [character(len=60) :: 'RESTARTFILE = rst_chk_c', &
                         'RESTART_CHECKSUMS_REQUIRED = False'])
  call restart_init(fx%PF, CS)
  call register_restart_field(a2, "a2d", .true., CS, units="m", conversion=fx%US%Z_to_m, hor_grid='h', z_grid='1')
  call save_restart('./', set_time(0, 1), G, CS, GV=fx%GV)
  call restart_end(CS)
  ierr = nf90_open(fc, nf90_write, ncid)
  ierr = nf90_inq_varid(ncid, "a2d", vid)
  ierr = nf90_put_var(ncid, vid, [999.0], start=[2, 2, 1], count=[1, 1, 1])
  ierr = nf90_close(ncid)
  allocate(a2r, mold=a2) ; a2r(:,:) = 0.0
  call restart_init(fx%PF, CSr)
  call register_restart_field(a2r, "a2d", .true., CSr, units="m", conversion=fx%US%Z_to_m, hor_grid='h', z_grid='1')
  call restore_state('r', './', t_read, G, CSr)
  call check_real(error, a2r(rh(1)+1, rh(3)+1), 999.0*fx%US%m_to_Z, &
             more="the changed value is read when checksums are not required", &
                  thr=0.0)
  call check_real(error, a2r(rh(1), rh(3)), a2(rh(1), rh(3)), more="a value that is not changed is read", thr=0.0)
  call restart_end(CSr)
  call test_fixture_end(fx)
end subroutine test_checksums

!> Test copying restart variables and vectors, without and with the indexing rotated by a half turn
subroutine test_copy(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call copy_case(error, 0)
  if (.not.allocated(error)) call copy_case(error, 2)
end subroutine test_copy

!> Test copying restart variables and vectors, with the indexing rotated by the given number of half turns
subroutine copy_case(error, turn)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  integer,          intent(in)    :: turn  !< The number of quarter turns of the indexing, 0 or 2
  type(test_fixture_type), target :: fx
  type(ocean_grid_type), pointer :: G => NULL()
  type(MOM_restart_CS), pointer :: CS => NULL()
  type(rst_fields), target :: F
  real, allocatable :: c3(:,:,:), cu(:,:,:), cv(:,:,:)
  integer :: nk, rh(4), ru(4), rv(4), i, j, k, nbad

  block
    call test_fixture_init(fx, "rst_copy", [character(len=60) :: 'RESTARTFILE = rst_copy', &
                           'ROTATE_INDEX = '//merge('True ', 'False', turn == 2), 'INDEX_TURNS = 2'])
    G => fx%G ; nk = fx%GV%ke
    rh = crange(G, CENTER) ; ru = crange(G, EAST_FACE) ; rv = crange(G, NORTH_FACE)
    call alloc_fields(F, G, nk) ; call fill_fields(F, fx, 0.0)
    allocate(c3, mold=F%h3) ; allocate(cu, mold=F%u3) ; allocate(cv, mold=F%v3)
    call restart_init(fx%PF, CS)
    call register_fields(F, CS, fx, .true.)

    ! Nothing is copied from a field that is not initialized
    c3(:,:,:) = -1.0
    call copy_restart_var(c3, "h3d", CS)
    call check_real(error, c3(rh(1),rh(3),1), -1.0, more="a field that is not initialized is not copied", thr=0.0)
    call set_initialized("h3d", CS) ; call set_initialized("u3d", CS) ; call set_initialized("v3d", CS)
    call copy_restart_var(c3, "h3d", CS)
    call check(error, count(c3 /= F%h3), 0, more="a field is copied as it is registered")
    c3(:,:,:) = -1.0
    call copy_restart_var(c3, "unknown_field", CS)
    call check_real(error, c3(rh(1),rh(3),1), -1.0, more="a field that is not registered is not copied", thr=0.0)
    cu(:,:,:) = 0.0 ; cv(:,:,:) = 0.0
    call copy_restart_vector(cu, cv, "u3d", "v3d", CS)
    call check(error, count(cu /= F%u3) + count(cv /= F%v3), 0, more="a vector is copied as it is registered")
    cu(:,:,:) = -1.0 ; cv(:,:,:) = -1.0
    call copy_restart_vector(cu, cv, "u3d", "unknown_field", CS)
    call check_real(error, cu(ru(1),ru(3),1), -1.0, more="a vector with an unknown component is not copied", thr=0.0)

    if (turn == 2) then
      ! Unrotated copies are rotated by a half turn, which changes the sign of the components of a vector
      c3(:,:,:) = 0.0
      call copy_restart_var(c3, "h3d", CS, unrotate=.true.)
      nbad = 0
      do k=1,nk ; do j=G%jsd,G%jed ; do i=G%isd,G%ied
        if (c3(i,j,k) /= F%h3(G%isd+G%ied-i, G%jsd+G%jed-j, k)) nbad = nbad + 1
      enddo ; enddo ; enddo
      call check(error, nbad, 0, more="a field is rotated by a half turn when it is copied unrotated")
      cu(:,:,:) = 0.0 ; cv(:,:,:) = 0.0
      call copy_restart_vector(cu, cv, "u3d", "v3d", CS, unrotate=.true.)
      nbad = 0
      do k=1,nk ; do j=G%jsd,G%jed ; do i=G%IsdB,G%IedB
        if (cu(i,j,k) /= -F%u3(G%IsdB+G%IedB-i, G%jsd+G%jed-j, k)) nbad = nbad + 1
      enddo ; enddo ; enddo
      do k=1,nk ; do j=G%JsdB,G%JedB ; do i=G%isd,G%ied
        if (cv(i,j,k) /= -F%v3(G%isd+G%ied-i, G%JsdB+G%JedB-j, k)) nbad = nbad + 1
      enddo ; enddo ; enddo
      call check(error, nbad, 0, more="a vector is rotated by a half turn, with its sign, when it is copied unrotated")
      cu(:,:,:) = 0.0 ; cv(:,:,:) = 0.0
      call copy_restart_vector(cu, cv, "u3d", "v3d", CS, unrotate=.true., scalar_pair=.true.)
      nbad = 0
      do k=1,nk ; do j=G%jsd,G%jed ; do i=G%IsdB,G%IedB
        if (cu(i,j,k) /= F%u3(G%IsdB+G%IedB-i, G%jsd+G%jed-j, k)) nbad = nbad + 1
      enddo ; enddo ; enddo
      call check(error, nbad, 0, more="a pair of scalars is rotated by a half turn without a change of sign")
    endif
    deallocate(c3, cu, cv)
    call restart_end(CS)
    call test_fixture_end(fx)
  end block
end subroutine copy_case

!> Test fields that are not mandatory, files with fields that are not registered and obsolete fields
subroutine test_optional(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(ocean_grid_type), pointer :: G => NULL()
  type(MOM_restart_CS), pointer :: CS => NULL(), CSr => NULL()
  type(rst_fields), target :: F1, F2
  real, allocatable, target :: extra(:,:)
  type(time_type) :: t_read
  integer :: nk, rh(4)

  call test_fixture_init(fx, "rst_optional", [character(len=60) :: 'RESTARTFILE = rst_optional'])
  call remove_files([character(len=40) :: "rst_optional.nc"])
  G => fx%G ; nk = fx%GV%ke ; rh = crange(G, CENTER)
  call alloc_fields(F1, G, nk) ; call alloc_fields(F2, G, nk)
  call fill_fields(F1, fx, 0.0)
  call restart_init(fx%PF, CS)
  call register_fields(F1, CS, fx, .true.)
  call save_restart('./', set_time(0, 1), G, CS, GV=fx%GV)

  ! Only some of the fields of the file are registered, and an additional one that is not mandatory is not in the file
  allocate(extra(G%isd:G%ied, G%jsd:G%jed)) ; extra(:,:) = -7.0
  call restart_init(fx%PF, CSr)
  call register_restart_field(F2%a2, "a2d", .true., CSr, units="m", conversion=fx%US%Z_to_m, hor_grid='h', z_grid='1')
  call register_restart_field(F2%h3, "h3d", .true., CSr, units="m", conversion=fx%GV%H_to_MKS)
  call register_restart_field(extra, "not_in_file", .false., CSr, units="1", hor_grid='h', z_grid='1')
  call register_restart_field_as_obsolete("a_retired_field", "a2d", CSr)
  call restore_state('r', './', t_read, G, CSr)
  call check(error, nd2(F2%a2, F1%a2, rh) + nd3(F2%h3, F1%h3, rh), 0, &
             more="the registered fields are restored, bitwise")
  call check(error, query_initialized("a2d", CSr), .true., more="a registered field of the file is initialized")
  call check(error, query_initialized("not_in_file", CSr), .false., &
             more="a field that is not mandatory and not in the file")
  call check_real(error, extra(rh(1),rh(3)), -7.0, more="a field that is not in the file is not changed", thr=0.0)
  call check_real(error, F2%s0, 0.0, more="a field that is in the file but not registered is not read", thr=0.0)
  call restart_end(CS) ; call restart_end(CSr)
  call test_fixture_end(fx)
end subroutine test_optional

!> Test file names with the time of the save, a replaced file name
!! and the removal of negative zeros
subroutine test_names_and_parallel(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(ocean_grid_type), pointer :: G => NULL()
  type(MOM_restart_CS), pointer :: CS => NULL(), CSr => NULL()
  type(rst_fields), target :: F1, F2
  type(time_type) :: t_save, t_read
  real, allocatable :: vals(:)
  integer :: nk, rh(4), nfiles, cal, i
  integer, allocatable :: dims(:)

  call test_fixture_init(fx, "rst_names", [character(len=60) :: 'RESTARTFILE = rst_names'])
  call remove_files([character(len=40) :: &
    "rst_names.nc", &
    "rst_names_Y2001_D064_S21600.nc", &
    "rst_names_other.nc", &
    "rst_zeros.nc"])
  G => fx%G ; nk = fx%GV%ke ; rh = crange(G, CENTER)
  call alloc_fields(F1, G, nk) ; call alloc_fields(F2, G, nk)
  call fill_fields(F1, fx, 0.0)
  call restart_init(fx%PF, CS)
  call register_fields(F1, CS, fx, .true.)

  ! The name has the year, the day in the year and the second in the day of the time of the save: 5 March 2001, 06:00
  cal = get_calendar_type()
  call set_calendar_type(NOLEAP)
  t_save = set_date(2001, 3, 5, 6, 0, 0)
  call save_restart('./', t_save, G, CS, GV=fx%GV, time_stamped=.true., num_rest_files=nfiles)
  call check(error, nfiles, 1, more="one file is written with a time stamp")
  call check(error, file_exists("rst_names_Y2001_D064_S21600.nc"), .true., more="the time-stamped file is written")
  call check(error, file_exists("rst_names.nc"), .false., more="a time-stamped save does not write the plain file name")
  call save_restart('./', t_save, G, CS, GV=fx%GV, filename="rst_names_other")
  call check(error, file_exists("rst_names_other.nc"), .true., more="a file name that replaces the root is used")

  call restart_init(fx%PF, CSr)
  call register_fields(F2, CSr, fx, .true.)
  call restore_state('rst_names_Y2001_D064_S21600', './', t_read, G, CSr)
  call check(error, ndiff_fields(F1, F2, G), 0, more="restored from a time-stamped file, bitwise")
  call check_real(error, time_type_to_real(t_read), time_type_to_real(t_save), &
                  more="the restored time is that of the save [s]", thr=0.0)
  call set_calendar_type(cal)
  call restart_end(CS) ; call restart_end(CSr)
  call test_fixture_end(fx)

  ! Negative zeros are only written as zeros without a sign if RESTART_UNSIGNED_ZEROS is set
  call test_fixture_init(fx, "rst_zeros", [character(len=60) :: 'RESTARTFILE = rst_zeros', &
                         'RESTART_UNSIGNED_ZEROS = True'])
  F1%a2(rh(1),rh(3)) = sign(0.0, -1.0) ; F1%a2(rh(1)+1,rh(3)) = 2.0
  call restart_init(fx%PF, CS)
  call register_restart_field(F1%a2, "a2d", .true., CS, units="m", hor_grid='h', z_grid='1')
  call save_restart('./', set_time(0, 1), G, CS, GV=fx%GV)
  call read_raw("rst_zeros.nc", "a2d", vals, dims)
  call check(error, count([(is_neg_zero(vals(i)), i=1,size(vals))]), 0, &
             more="no negative zeros in the file with RESTART_UNSIGNED_ZEROS")
  call restart_end(CS)
  call test_fixture_end(fx)
end subroutine test_names_and_parallel

!> The initialized flag of a field is found by the array that is registered, and for an array that is not the one that
!! was registered, which is looked for in vain, by the name of the field.  Setting the flag does the same.
subroutine test_pointer_flags(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(ocean_grid_type), pointer :: G => NULL()
  type(MOM_restart_CS), pointer :: CS => NULL()
  type(rst_fields), target :: F, O
  integer :: nk

  call test_fixture_init(fx, "rst_pointer", [character(len=60) :: 'RESTARTFILE = rst_pointer'])
  G => fx%G ; nk = fx%GV%ke
  call alloc_fields(F, G, nk) ; call alloc_fields(O, G, nk)
  call restart_init(fx%PF, CS)
  call register_fields(F, CS, fx, .false.)

  ! Arrays that are registered: the flag is set with the array, and then also seen by name
  call check(error, query_initialized(F%prof, "prof", CS), .false., more="a profile is not initialized to start with")
  call set_initialized(F%prof, "prof", CS)
  call check(error, query_initialized(F%prof, "prof", CS), .true., more="a profile that is set by array is initialized")
  call check(error, query_initialized("prof", CS), .true., more="a profile that is set by array is initialized by name")
  call check(error, query_initialized("a2d", CS), .false., more="another field is not changed")

  ! Arrays that are not the ones that were registered: the name is used
  call set_initialized(O%s0, "s0d", CS)
  call check(error, query_initialized("s0d", CS), .true., more="a scalar is set by name when its array is not found")
  call check(error, query_initialized(O%s0, "s0d", CS), .true., &
             more="a scalar is queried by name when its array is not found")
  call set_initialized(O%a2, "a2d", CS)
  call check(error, query_initialized("a2d", CS), .true., more="a 2-d field is set by name when its array is not found")
  call set_initialized(O%h3, "h3d", CS)
  call check(error, query_initialized("h3d", CS), .true., more="a 3-d field is set by name when its array is not found")
  call set_initialized(O%t4, "t4d", CS)
  call check(error, query_initialized("t4d", CS), .true., more="a 4-d field is set by name when its array is not found")
  call set_initialized(F%t4, "t4d", CS)
  call check(error, query_initialized(F%t4, "t4d", CS), .true., more="a 4-d field is set by its own array")
  call set_initialized(O%prof, "prof", CS)
  call check(error, query_initialized(O%prof, "prof", CS), .true., &
             more="a profile is queried by name when its array is not found")
  call check(error, query_initialized(O%h3, "w3d", CS), .false., &
             more="a field that is queried by name is not initialized")
  call check(error, query_initialized(O%a2, "q2d", CS), .false., &
             more="a 2-d field that is queried by name is not initialized")
  call check(error, query_initialized(O%t4, "u2d", CS), .false., &
             more="a 4-d field that is queried by name is not initialized")
  call check(error, query_initialized(O%prof, "u3d", CS), .false., &
             more="a profile that is queried by name is not initialized")
  call check(error, query_initialized(O%s0, "v3d", CS), .false., &
             more="a scalar that is queried by name is not initialized")
  call restart_end(CS)
  call test_fixture_end(fx)
end subroutine test_pointer_flags

!> File names with the years that need more than four digits, the report of the checksum ranges of the fields that
!! is made when the verbosity is high.
subroutine test_far_years_and_pes(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(ocean_grid_type), pointer :: G => NULL()
  type(MOM_restart_CS), pointer :: CS => NULL(), CSr => NULL()
  type(rst_fields), target :: F1, F2
  type(time_type) :: t_read
  integer :: nk, cal, verb, nfiles

  call test_fixture_init(fx, "rst_years", [character(len=60) :: 'RESTARTFILE = rst_years'])
  call remove_files([character(len=40) :: "rst_years_Y12345_D001_S00000.nc", &
                     "rst_years_Y0000123456_D001_S00000.nc"])
  G => fx%G ; nk = fx%GV%ke
  call alloc_fields(F1, G, nk) ; call alloc_fields(F2, G, nk)
  call fill_fields(F1, fx, 0.0)
  call restart_init(fx%PF, CS)
  call register_fields(F1, CS, fx, .true.)

  cal = get_calendar_type()
  call set_calendar_type(NOLEAP)
  verb = MOM_get_verbosity()
  call MOM_set_verbosity(7)
  call save_restart('./', set_date(12345, 1, 1, 0, 0, 0), G, CS, GV=fx%GV, time_stamped=.true., num_rest_files=nfiles)
  call MOM_set_verbosity(verb)
  call check(error, file_exists("rst_years_Y12345_D001_S00000.nc"), .true., more="the file of a year with five digits")
  call save_restart('./', set_date(123456, 1, 1, 0, 0, 0), G, CS, GV=fx%GV, time_stamped=.true.)
  call check(error, file_exists("rst_years_Y0000123456_D001_S00000.nc"), .true., &
             more="the file of a year with six digits has ten digits")
  call restart_init(fx%PF, CSr)
  call register_fields(F2, CSr, fx, .true.)
  call restore_state("rst_years_Y12345_D001_S00000", './', t_read, G, CSr)
  call check(error, ndiff_fields(F1, F2, G), 0, more="a file of a year with five digits is restored, bitwise")
  call set_calendar_type(cal)
  call restart_end(CS) ; call restart_end(CSr)
  call remove_files([character(len=40) :: "rst_years_Y12345_D001_S00000.nc", &
                     "rst_years_Y0000123456_D001_S00000.nc"])
  call test_fixture_end(fx)
end subroutine test_far_years_and_pes

!> Restart files written with the layout of the IO PEs are found and restored.  With one PE the file has the usual
!! name with the number of the PE, and the contents are those of the fields.
subroutine test_parallel_files(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(ocean_grid_type), pointer :: G => NULL()
  type(MOM_restart_CS), pointer :: CS => NULL(), CSr => NULL()
  type(rst_fields), target :: F1, F2
  type(time_type) :: t_read
  integer :: nk

  call test_fixture_init(fx, "rst_parallel", [character(len=60) :: 'RESTARTFILE = rst_parallel', &
                         'PARALLEL_RESTARTFILES = True'])
  call remove_files([character(len=40) :: "rst_parallel.nc"])
  G => fx%G ; nk = fx%GV%ke
  call alloc_fields(F1, G, nk) ; call alloc_fields(F2, G, nk)
  call fill_fields(F1, fx, 0.0)
  call restart_init(fx%PF, CS)
  call register_fields(F1, CS, fx, .true.)
  call save_restart('./', set_time(0, 4), G, CS, GV=fx%GV)
  call check(error, restart_files_exist('r', './', G, CS), .true., more="restart files of each PE are found")
  call restart_init(fx%PF, CSr)
  call register_fields(F2, CSr, fx, .true.)
  call restore_state('r', './', t_read, G, CSr)
  call check(error, ndiff_fields(F1, F2, G), 0, more="fields saved in files of each PE are restored, bitwise")
  call restart_end(CS) ; call restart_end(CSr)
  call remove_files([character(len=40) :: "rst_parallel.nc"])
  call test_fixture_end(fx)
end subroutine test_parallel_files

!> Test saving and restoring a pair of vector components that have extra axes
subroutine test_pair_4d(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(ocean_grid_type), pointer :: G => NULL()
  type(MOM_restart_CS), pointer :: CS1 => NULL(), CS2 => NULL()
  real, allocatable, target :: u4(:,:,:,:), v4(:,:,:,:), u4r(:,:,:,:), v4r(:,:,:,:) ! The pairs [L T-1 ~> m s-1]
  real, allocatable :: expect(:) ! The values expected in the file [m s-1]
  type(axis_info) :: ex(2)
  type(vardesc) :: vu, vv
  type(time_type) :: t_read
  character(len=32) :: dims(4) ! The names of the dimensions
  character(len=*), parameter :: fn = "rst_pair4.nc"
  integer :: ru(4), rv(4), i, j, k, m, nbad

  call test_fixture_init(fx, "rst_pair4", [character(len=60) :: 'RESTARTFILE = rst_pair4'])
  call remove_files([character(len=40) :: fn])
  G => fx%G ; ru = crange(G, EAST_FACE) ; rv = crange(G, NORTH_FACE)
  allocate(u4(G%IsdB:G%IedB, G%jsd:G%jed, 2, 3), source=0.0)
  allocate(v4(G%isd:G%ied, G%JsdB:G%JedB, 2, 3), source=0.0)
  allocate(u4r, mold=u4) ; allocate(v4r, mold=v4) ; u4r(:,:,:,:) = 0.0 ; v4r(:,:,:,:) = 0.0
  do m=1,3 ; do k=1,2
    do j=G%jsd,G%jed ; do i=G%IsdB,G%IedB ; u4(i,j,k,m) = fv4(i, j, k, m, 30.0) * fx%US%m_s_to_L_T ; enddo ; enddo
    do j=G%JsdB,G%JedB ; do i=G%isd,G%ied ; v4(i,j,k,m) = fv4(i, j, k, m, 40.0) * fx%US%m_s_to_L_T ; enddo ; enddo
  enddo ; enddo
  call set_axis_info(ex(1), "cat", ax_size=2, units="1", longname="Category")
  call set_axis_info(ex(2), "band", ax_size=3, units="1", longname="Band")
  dims = [character(len=32) :: "", "", "cat", "band"]
  vu = var_desc("u4d", units="m s-1", longname="A u-point field", hor_grid='u', z_grid='1', dim_names=dims, &
                extra_axes=ex)
  vv = var_desc("v4d", units="m s-1", longname="A v-point field", hor_grid='v', z_grid='1', dim_names=dims, &
                extra_axes=ex)

  call restart_init(fx%PF, CS1)
  call register_restart_pair(u4, v4, vu, vv, .true., CS1, conversion=fx%US%L_T_to_m_s)
  call save_restart('./', set_time(0, 2), G, CS1)
  call check(error, file_exists(fn), .true., more="the restart file of the 4-d pair is written")
  allocate(expect(0))
  do m=1,3 ; expect = [expect, flat3(ru, 2, 30.0 + 16.0*real(m))] ; enddo
  call check_var(error, fn, "u4d", [5, 3, 2, 3, 1], expect)
  deallocate(expect) ; allocate(expect(0))
  do m=1,3 ; expect = [expect, flat3(rv, 2, 40.0 + 16.0*real(m))] ; enddo
  call check_var(error, fn, "v4d", [4, 4, 2, 3, 1], expect)
  call check_att(error, fn, "units", "m s-1", varname="u4d")

  call restart_init(fx%PF, CS2)
  call register_restart_pair(u4r, v4r, vu, vv, .true., CS2, conversion=fx%US%L_T_to_m_s)
  call restore_state('r', './', t_read, G, CS2)
  nbad = 0
  do m=1,3 ; do k=1,2
    do j=ru(3),ru(4) ; do i=ru(1),ru(2) ; if (u4r(i,j,k,m) /= u4(i,j,k,m)) nbad = nbad + 1 ; enddo ; enddo
    do j=rv(3),rv(4) ; do i=rv(1),rv(2) ; if (v4r(i,j,k,m) /= v4(i,j,k,m)) nbad = nbad + 1 ; enddo ; enddo
  enddo ; enddo
  call check(error, nbad, 0, more="the restored 4-d pair equals the saved one, bitwise")
  call check(error, query_initialized("u4d", CS2) .and. query_initialized("v4d", CS2), .true., &
             more="both of the 4-d pair are initialized")
  call delete_axis_info(ex)
  call restart_end(CS1) ; call restart_end(CS2)
  call remove_files([character(len=40) :: fn])
  call test_fixture_end(fx)
end subroutine test_pair_4d

end module MOM_restart_tests
