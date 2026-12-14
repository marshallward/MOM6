! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Further tests of the file input and output of MOM_io: reading with quarter turns of the arrays, vectors, the
!! legacy file and field types with 0-d and 4-d fields, extra axes, netCDF identifiers of files that are already
!! open, global attributes of several types, and the appendix that is inserted into file names of ensemble members.
!!
!! The patterns in the files are those of MOM_io_tests (exactly representable numbers that depend on the indices), so
!! that what is read back is compared bit for bit with what is expected.  A half turn of an array reverses the order of
!! its points in both directions, which is an expected result that does not depend on the rotation routines.
module MOM_io_more_tests

use MOM_ensemble_manager_infra, only : ensemble_manager_init
use fms2_io_mod, only : nullify_filename_appendix
use MOM_grid, only : ocean_grid_type
use MOM_io, only : MOM_infra_file, MOM_netcdf_file, MOM_field, vardesc, axis_info, attribute_info, fieldtype, file_type
use MOM_io, only : var_desc, set_axis_info, delete_axis_info, create_MOM_file, create_file, reopen_file
use MOM_io, only : MOM_write_field, MOM_read_data, MOM_read_vector, read_variable, read_attribute, get_var_sizes
use MOM_io, only : read_netCDF_data, insert_ensemble_appendix, get_filename_appendix, close_file, file_exists
use MOM_io, only : CENTER, EAST_FACE, NORTH_FACE, CORNER
use MOM_io, only : APPEND_FILE, OVERWRITE_FILE, READONLY_FILE, WRITEONLY_FILE
use MOM_netcdf, only : netcdf_file_type, netcdf_axis, netcdf_field, open_netcdf_file, close_netcdf_file
use MOM_netcdf, only : flush_netcdf_file, register_netcdf_axis, register_netcdf_field, write_netcdf_field
use MOM_netcdf, only : write_netcdf_axis, write_netcdf_attribute, get_netcdf_size, get_netcdf_fields
use MOM_netcdf, only : get_netcdf_filename, read_netcdf_field
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, check_real_array, check_int_array, fail
use MOM_io_tests, only : remove_files, fv, fill2, fill3, crange, flat2, flat3, read_raw, check_var, check_att
use MOM_domains, only : CGRID_NE
use netcdf, only : nf90_create, nf90_def_dim, nf90_def_var, nf90_put_att, nf90_enddef, nf90_put_var, nf90_close
use netcdf, only : nf90_open, nf90_clobber, nf90_global, nf90_int, nf90_int64, nf90_double, nf90_nowrite
use netcdf, only : nf90_netcdf4, nf90_unlimited, nf90_char
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

contains

!> Collect the tests of the file input and output
subroutine collect_tests(testsuite)
  type(unittest_type), allocatable, intent(out) :: testsuite(:) !< The tests

  testsuite = [ &
      new_unittest("reads with a half turn of the arrays", test_turned_reads), &
      new_unittest("legacy 0-d, 1-d and 4-d fields and extra axes", test_legacy_more), &
      new_unittest("variables of files that are already open", test_open_ncid), &
      new_unittest("global attributes of several types", test_global_atts), &
      new_unittest("warnings for unrecognized grids", test_warnings), &
      new_unittest("ensemble appendix of file names", test_ensemble_appendix), &
      new_unittest("native netCDF calls on files of each rank", test_netcdf_direct), &
      new_unittest("conversion of fields of each rank by both file types", test_conversion_writes) &
      ]
end subroutine collect_tests

!> The number of points of the compute domain of a 2-d array that differ from the pattern with the order of the
!! points reversed in both directions over the compute domain and multiplied by a sign
integer function nbad_rev2(a, r, off, sgn)
  real, allocatable, intent(in) :: a(:,:) !< The array that was read [a]
  integer, intent(in) :: r(4) !< The first and last indices in i and then j of the compute domain
  real, intent(in) :: off    !< The offset of the pattern [a]
  real, intent(in) :: sgn    !< The sign that the values are expected to have [nondim]
  integer :: i, j

  nbad_rev2 = 0
  do j=r(3),r(4) ; do i=r(1),r(2)
    if (a(i,j) /= sgn * fv(r(1)+r(2)-i, r(3)+r(4)-j, 0, off)) nbad_rev2 = nbad_rev2 + 1
  enddo ; enddo
end function nbad_rev2

!> The number of points of the compute domain of a 3-d array that differ from the pattern with the order of the
!! points reversed in both horizontal directions over the compute domain and multiplied by a sign
integer function nbad_rev3(a, r, off, sgn)
  real, allocatable, intent(in) :: a(:,:,:) !< The array that was read [a]
  integer, intent(in) :: r(4)  !< The first and last indices in i and then j of the compute domain
  real, intent(in) :: off      !< The offset of the pattern [a]
  real, intent(in) :: sgn      !< The sign that the values are expected to have [nondim]
  integer :: i, j, k

  nbad_rev3 = 0
  do k=1,size(a,3) ; do j=r(3),r(4) ; do i=r(1),r(2)
    if (a(i,j,k) /= sgn * fv(r(1)+r(2)-i, r(3)+r(4)-j, k, off)) nbad_rev3 = nbad_rev3 + 1
  enddo ; enddo ; enddo
end function nbad_rev3

!> Read fields with a half turn of the arrays: tracer-point fields with read_netCDF_data, and vectors on the C grid
!! with MOM_read_vector, which negate the components of a vector but not those of a pair of scalars.
subroutine test_turned_reads(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(ocean_grid_type), pointer :: G => NULL()
  type(MOM_infra_file) :: file
  type(vardesc) :: vars(6)
  type(MOM_field) :: flds(6)
  real, allocatable :: h3(:,:,:), want(:), h2(:,:), u2(:,:), v2(:,:), u3(:,:,:), v3(:,:,:)
  real, allocatable :: ru2(:,:), rv2(:,:), ru3(:,:,:), rv3(:,:,:)
  real, allocatable :: got2(:,:), reg2(:,:), reg3(:,:,:)
  character(len=*), parameter :: fn = "iomore_turn.nc"
  integer :: rh(4), ru(4), rv(4), nk, k

  call remove_files([character(len=40) :: "iomore_turn.nc"])
  call test_fixture_init(fx, "iomore_turn")
  G => fx%G ; nk = fx%GV%ke
  rh = crange(G, CENTER) ; ru = crange(G, EAST_FACE) ; rv = crange(G, NORTH_FACE)
  vars(1) = var_desc("fh", hor_grid='h', z_grid='1', fixed=.true.)
  vars(2) = var_desc("fu", hor_grid='u', z_grid='1', fixed=.true.)
  vars(3) = var_desc("fv", hor_grid='v', z_grid='1', fixed=.true.)
  vars(4) = var_desc("u3", hor_grid='u', z_grid='L', fixed=.true.)
  vars(5) = var_desc("v3", hor_grid='v', z_grid='L', fixed=.true.)
  vars(6) = var_desc("h3", hor_grid='h', z_grid='L', fixed=.true.)
  allocate(h3(G%isd:G%ied, G%jsd:G%jed, nk), source=0.0) ; call fill3(h3, 6.0, 1.0)
  allocate(h2(G%isd:G%ied, G%jsd:G%jed), u2(G%IsdB:G%IedB, G%jsd:G%jed), v2(G%isd:G%ied, G%JsdB:G%JedB))
  allocate(u3(G%IsdB:G%IedB, G%jsd:G%jed, nk), v3(G%isd:G%ied, G%JsdB:G%JedB, nk))
  call fill2(h2, 1.0, 1.0) ; call fill2(u2, 2.0, 1.0) ; call fill2(v2, 3.0, 1.0)
  call fill3(u3, 4.0, 1.0) ; call fill3(v3, 5.0, 1.0)

  call create_MOM_file(file, fn, vars, 6, flds, G=G, GV=fx%GV)
  call MOM_write_field(file, flds(6), G%Domain, h3)
  call MOM_write_field(file, flds(1), G%Domain, h2)
  call MOM_write_field(file, flds(2), G%Domain, u2)
  call MOM_write_field(file, flds(3), G%Domain, v2)
  call MOM_write_field(file, flds(4), G%Domain, u3)
  call MOM_write_field(file, flds(5), G%Domain, v3)
  call file%close()
  call check_var(error, fn, "fh", [4, 3], flat2(rh, 1.0))

  ! A tracer-point field read with read_netCDF_data and a half turn is the field with the points reversed
  allocate(got2, mold=h2) ; got2(:,:) = 0.0
  call read_netCDF_data(fn, "fh", got2, G%Domain, turns=2)
  call check(error, nbad_rev2(got2, rh, 1.0, 1.0), 0, more="read_netCDF_data with a half turn reverses the points")
  got2(:,:) = 0.0
  call read_netCDF_data(fn, "fh", got2, G%Domain, turns=2, rescale=0.5)
  call check(error, nbad_rev2(got2, rh, 1.0, 0.5), 0, more="read_netCDF_data with a half turn and a rescale of 0.5")
  got2(:,:) = 0.0
  call read_netCDF_data(fn, "fh", got2, G%Domain, turns=4)
  call check(error, nbad_rev2(got2, rh, 1.0, 1.0) > 0, .true., more="four turns leave the array as it is in the file")
  call check_real(error, got2(G%isc,G%jsc), fv(G%isc, G%jsc, 0, 1.0), thr=0.0, more="four turns: first point")

  ! A region of a field read on the domain with a half turn is the region with its points reversed
  allocate(reg2(4,3)) ; reg2(:,:) = 0.0
  call MOM_read_data(fn, "fh", reg2, [1,1,1,1], [4,3,1,1], MOM_Domain=G%Domain, turns=2)
  call check_real_array(error, reshape(reg2, [12]), reverse_layer(rh, 0, 1.0, 1.0), &
                        more="2-d region read with a half turn reverses the points of the region")
  allocate(reg3(4,3,nk)) ; reg3(:,:,:) = 0.0
  call MOM_read_data(fn, "h3", reg3, [1,1,1,1], [4,3,nk,1], MOM_Domain=G%Domain, turns=2)
  allocate(want(0))
  do k=1,nk ; want = [want, reverse_layer(rh, k, 6.0, 1.0)] ; enddo
  call check_real_array(error, reshape(reg3, [12*nk]), want, &
                        more="3-d region read with a half turn reverses the points of each layer")

  ! A vector is rotated with a change of sign, and a pair of scalars without one
  allocate(ru2, mold=u2) ; allocate(rv2, mold=v2) ; ru2(:,:) = 0.0 ; rv2(:,:) = 0.0
  call MOM_read_vector(fn, "fu", "fv", ru2, rv2, G%Domain, scalar_pair=.false., turns=2)
  call check(error, nbad_rev2(ru2, ru, 2.0, -1.0) + nbad_rev2(rv2, rv, 3.0, -1.0), 0, &
             more="2-d vector read with a half turn is reversed and negated")
  ru2(:,:) = 0.0 ; rv2(:,:) = 0.0
  call MOM_read_vector(fn, "fu", "fv", ru2, rv2, G%Domain, scalar_pair=.true., turns=2, scale=2.0)
  call check(error, nbad_rev2(ru2, ru, 2.0, 2.0) + nbad_rev2(rv2, rv, 3.0, 2.0), 0, &
             more="2-d pair of scalars read with a half turn and a scale is reversed and not negated")
  allocate(ru3, mold=u3) ; allocate(rv3, mold=v3) ; ru3(:,:,:) = 0.0 ; rv3(:,:,:) = 0.0
  call MOM_read_vector(fn, "u3", "v3", ru3, rv3, G%Domain, scalar_pair=.false., turns=2)
  call check(error, nbad_rev3(ru3, ru, 4.0, -1.0) + nbad_rev3(rv3, rv, 5.0, -1.0), 0, &
             more="3-d vector read with a half turn is reversed and negated")
  ru3(:,:,:) = 0.0 ; rv3(:,:,:) = 0.0
  call MOM_read_vector(fn, "u3", "v3", ru3, rv3, G%Domain, scalar_pair=.true., turns=2, stagger=CGRID_NE)
  call check(error, nbad_rev3(ru3, ru, 4.0, 1.0) + nbad_rev3(rv3, rv, 5.0, 1.0), 0, &
             more="3-d pair of scalars read with a half turn is reversed and not negated")
  call test_fixture_end(fx)
  call remove_files([character(len=40) :: "iomore_turn.nc"])
end subroutine test_turned_reads

!> The legacy file and field types with scalar, profile and 4-d fields, with the scaling, fill values and signed zeros
!! of the legacy writes, a time axis without values and a file that is reopened when it does not exist.
subroutine test_legacy_more(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(ocean_grid_type), pointer :: G => NULL()
  type(file_type) :: ft
  type(fieldtype) :: lf(5), lr(2)
  type(vardesc) :: vars(5), rvar(1)
  type(axis_info) :: ex(1)
  real, allocatable :: a4(:,:,:,:), prof(:), want(:), vals(:)
  integer, allocatable :: dims(:)
  real :: s0
  character(len=*), parameter :: fn = "iomore_legacy.nc"
  integer :: rh(4), nk, m, i, j, k, nd, sz(8)

  call remove_files([character(len=40) :: "iomore_legacy.nc", "iomore_legacy4.nc", "iomore_reopen.nc"])
  call test_fixture_init(fx, "iomore_legacy")
  G => fx%G ; nk = fx%GV%ke ; rh = crange(G, CENTER)
  call set_axis_info(ex(1), "ens", ax_size=2, units="1", longname="Ensemble member", cartesian="T")
  vars(1) = var_desc("s0d", units="W", hor_grid='1', z_grid='1')
  vars(2) = var_desc("s1d", units="W", hor_grid='1', z_grid='1')
  vars(3) = var_desc("prof", units="K", hor_grid='1', z_grid='L')
  call create_file(ft, fn, vars, 3, lf, G=G, GV=fx%GV)

  ! Scalars: scaled, with a fill value that is not scaled, and with the negative zero removed
  s0 = 3.0
  call MOM_write_field(ft, lf(1), s0, 1.0, scale=4.0, fill_value=-999.0, zero_zeros=.true.)
  s0 = -999.0
  call MOM_write_field(ft, lf(2), s0, 1.0, scale=4.0, fill_value=-999.0)
  allocate(prof(nk))
  prof(:) = 0.5 * real([(k, k=1,nk)]) ; prof(2) = -999.0 ; prof(nk) = sign(0.0, -1.0)
  call MOM_write_field(ft, lf(3), prof, 1.0, scale=2.0, fill_value=-999.0, zero_zeros=.true.)
  call close_file(ft)
  call check_var(error, fn, "s0d", [1], [12.0])
  call check_var(error, fn, "s1d", [1], [-999.0])
  want = 2.0 * 0.5 * real([(k, k=1,nk)]) ; want(2) = -999.0 ; want(nk) = 0.0
  call check_var(error, fn, "prof", [nk, 1], want)
  call read_raw(fn, "prof", vals, dims)
  call check(error, is_neg_zero_value(vals(nk)), .false., more="the negative zero of the profile is a plain zero")

  ! 4-d fields on an axis of the file without values, plain and with a scale, a half turn and plain zeros
  vars(4) = var_desc("a4d", units="m", hor_grid='h', dim_names=[character(len=32) :: "", "", "", "ens"], &
                     fixed=.true., z_grid='L')
  vars(5) = var_desc("a4s", units="m", hor_grid='h', dim_names=[character(len=32) :: "", "", "", "ens"], &
                     fixed=.true., z_grid='L')
  call create_file(ft, "iomore_legacy4.nc", vars(4:5), 2, lf(4:5), G=G, GV=fx%GV, extra_axes=ex)
  call delete_axis_info(ex)
  allocate(a4(G%isd:G%ied, G%jsd:G%jed, nk, 2))
  do m=1,2 ; do k=1,nk ; do j=G%jsd,G%jed ; do i=G%isd,G%ied
    a4(i,j,k,m) = fv(i, j, k, 16.0*real(m))
  enddo ; enddo ; enddo ; enddo
  call MOM_write_field(ft, lf(4), G%Domain, a4, 1.0)
  call MOM_write_field(ft, lf(5), G%Domain, a4, 1.0, scale=0.5, turns=2, zero_zeros=.true.)
  call close_file(ft)

  deallocate(want) ; allocate(want(0))
  do m=1,2 ; want = [want, flat3(rh, nk, 16.0*real(m))] ; enddo
  call check_var(error, "iomore_legacy4.nc", "a4d", [4, 3, nk, 2], want)
  ! With a half turn of the whole arrays, the points of each layer and of each level are reversed
  deallocate(want) ; allocate(want(0))
  do m=1,2 ; do k=1,nk
    want = [want, reverse_layer(rh, k, 16.0*real(m), 0.5)]
  enddo ; enddo
  call check_var(error, "iomore_legacy4.nc", "a4s", [4, 3, nk, 2], want)
  call get_var_sizes("iomore_legacy4.nc", "a4d", nd, sz)
  call check(error, nd, 4, more="the legacy 4-d field has four dimensions")
  call check(error, sz(4), 2, more="the extra axis without values has the length that was written")

  ! Reopening a legacy file that does not exist creates it
  rvar(1) = var_desc("r0d", units="W", hor_grid='1', z_grid='1')
  call check(error, file_exists("iomore_reopen.nc"), .false., more="the file to reopen does not exist yet")
  call reopen_file(ft, "iomore_reopen.nc", rvar, 1, lr, G=G, GV=fx%GV)
  call MOM_write_field(ft, lr(2), 5.5, 1.0)
  call close_file(ft)
  call check_var(error, "iomore_reopen.nc", "r0d", [1], [5.5])
  call test_fixture_end(fx)
  call remove_files([character(len=40) :: "iomore_legacy.nc", "iomore_legacy4.nc", "iomore_reopen.nc"])
end subroutine test_legacy_more

!> True if a number is a zero with its sign bit set
logical function is_neg_zero_value(x)
  real, intent(in) :: x !< The number being tested [a]

  is_neg_zero_value = (x == 0.0) .and. (sign(1.0, x) < 0.0)
end function is_neg_zero_value

!> The values of one layer of a pattern with the order of the points reversed over a data domain of the grid,
!! multiplied by a scale, in the order of a netCDF variable.  The rows and columns of the halos are not in the file
!! so the points of the compute domain come from the reversed positions, which are those of the compute domain.
function reverse_layer(r, k, off, sc) result(v)
  integer, intent(in) :: r(4) !< The first and last indices in i and then j of the compute domain
  integer, intent(in) :: k    !< The layer [nondim]
  real,    intent(in) :: off  !< The offset of the pattern [a]
  real,    intent(in) :: sc   !< The factor that the values are multiplied by [nondim]
  real, allocatable :: v(:)   !< The values, with i varying fastest [a]
  integer :: i, j, n

  allocate(v((r(2)-r(1)+1)*(r(4)-r(3)+1)))
  n = 0
  do j=r(3),r(4) ; do i=r(1),r(2)
    n = n + 1 ; v(n) = sc * fv(r(1)+r(2)-i, r(3)+r(4)-j, k, off)
  enddo ; enddo
end function reverse_layer

!> Variables and attributes of a file that is opened by the caller, whose netCDF identifier is passed in
subroutine test_open_ncid(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  character(len=*), parameter :: fn = "iomore_ncid.nc"
  integer :: ncid, dx, dy, dz, dt, vs, v1, vi0, vi1, v2, v3, ierr, i, j, k, nd, sz(8)
  real :: x1(5), x2(5,4), x3(5,4,3), got0, g1(5), g2(5,4)
  real, allocatable :: g3(:,:,:)
  integer :: iscal, iv(5)
  character(len=:), allocatable :: str
  character(len=24) :: dn(4)
  logical :: found

  call remove_files([character(len=40) :: "iomore_ncid.nc"])
  call test_fixture_init(fx, "iomore_ncid")
  do i=1,5 ; x1(i) = 0.5*real(i) ; enddo
  do j=1,4 ; do i=1,5 ; x2(i,j) = fv(i, j, 0, 0.0) ; enddo ; enddo
  do k=1,3 ; do j=1,4 ; do i=1,5 ; x3(i,j,k) = fv(i, j, k, 0.0) ; enddo ; enddo ; enddo

  ierr = nf90_create(fn, ior(nf90_clobber, nf90_netcdf4), ncid)
  ierr = nf90_def_dim(ncid, "xdim", 5, dx)
  ierr = nf90_def_dim(ncid, "ydim", 4, dy)
  ierr = nf90_def_dim(ncid, "zdim", 3, dz)
  ierr = nf90_def_dim(ncid, "Time", nf90_unlimited, dt)
  ierr = nf90_def_var(ncid, "scal", nf90_double, vs)
  ierr = nf90_def_var(ncid, "prof", nf90_double, [dx], v1)
  ierr = nf90_def_var(ncid, "iscal", nf90_int, vi0)
  ierr = nf90_def_var(ncid, "ivec", nf90_int, [dx], vi1)
  ierr = nf90_def_var(ncid, "Field2", nf90_double, [dx, dy], v2)
  ierr = nf90_def_var(ncid, "stat3", nf90_double, [dx, dy, dz], v3)
  ierr = nf90_put_att(ncid, vs, "units", "m s-1")
  ierr = nf90_put_att(ncid, vs, "empty", "")
  ierr = nf90_enddef(ncid)
  ierr = nf90_put_var(ncid, vs, 2.25_8)
  ierr = nf90_put_var(ncid, v1, x1)
  ierr = nf90_put_var(ncid, vi0, 17)
  ierr = nf90_put_var(ncid, vi1, [3, 1, 4, 1, 5])
  ierr = nf90_put_var(ncid, v2, x2)
  ierr = nf90_put_var(ncid, v3, x3)
  ierr = nf90_close(ncid)

  ! The file is opened here, and the routines are told its identifier, so that they leave it open for the next
  ierr = nf90_open(fn, nf90_nowrite, ncid)
  call check(error, ierr, 0, more="the file is opened with the netCDF library")
  call read_variable(fn, "scal", got0, ncid_in=ncid)
  call check_real(error, got0, 2.25, more="scalar read with an open file", thr=0.0)
  call read_variable(fn, "scal", got0, ncid_in=ncid, scale=2.0)
  call check_real(error, got0, 4.5, more="scalar read with an open file and a scale", thr=0.0)
  call read_variable(fn, "prof", g1, ncid_in=ncid, scale=4.0)
  call check_real_array(error, g1, 4.0*x1, more="1-d array read with an open file and a scale")
  call read_variable(fn, "iscal", iscal, ncid_in=ncid)
  call check(error, iscal, 17, more="integer scalar read with an open file")
  call read_variable(fn, "ivec", iv, ncid_in=ncid)
  call check_int_array(error, iv, [3, 1, 4, 1, 5], more="integer array read with an open file")
  call read_variable(fn, "Field2", g2, ncid_in=ncid)
  call check_real_array(error, reshape(g2, [20]), reshape(x2, [20]), more="2-d array read with an open file")
  g2(:,:) = 0.0
  call read_variable(fn, "Field2", g2(1:3,1:2), start=[2,2], nread=[3,2], ncid_in=ncid)
  call check_real_array(error, reshape(g2(1:3,1:2), [6]), reshape(x2(2:4,2:3), [6]), &
                        more="2-d region read with an open file")
  allocate(g3(5,4,3))
  call read_variable(fn, "stat3", g3, ncid_in=ncid)
  call check_real_array(error, reshape(g3, [60]), reshape(x3, [60]), more="3-d array read with an open file")
  g3(:,:,:) = 0.0
  call read_variable(fn, "stat3", g3(:,:,1:1), start=[1,1,2], nread=[5,4,1], ncid_in=ncid)
  call check_real_array(error, reshape(g3(:,:,1), [20]), reshape(x3(:,:,2), [20]), &
                        more="one level of a 3-d array read with an open file")
  call get_var_sizes(fn, "Field2", nd, sz, ncid_in=ncid, dim_names=dn)
  call check(error, nd, 2, more="number of dimensions found with an open file")
  call check_int_array(error, sz(1:2), [5, 4], more="sizes found with an open file")
  call get_var_sizes("iomore_no_such_file.nc", "scal", nd, sz)
  call check(error, nd, -1, more="a variable of a file that is not there has -1 dimensions")
  call read_attribute(fn, "units", str, varname="scal", found=found, ncid_in=ncid)
  call check(error, str, "m s-1", more="character attribute read with an open file")
  ierr = nf90_close(ncid)

  ! An empty attribute is found and is an empty string, and an attribute that is not there is not found, and every PE
  ! can read.  The string reader is not called here without the found argument: it evaluates found when it is not
  ! present (MOM_io.F90, read_attribute_str, "if (do_read .and. found)"), which stops the program.
  call read_attribute(fn, "empty", str, varname="scal", found=found)
  call check(error, found, .true., more="an empty character attribute is found")
  call check(error, len_trim(str), 0, more="an empty character attribute is empty")
  call read_attribute(fn, "nothing", str, varname="scal", found=found, all_read=.true.)
  call check(error, found, .false., more="an attribute that is not there is not found when all PEs read")
  call read_attribute(fn, "units", str, varname="scal", found=found, all_read=.true.)
  call check(error, found, .true., more="a character attribute is found when all PEs read")
  call check(error, str, "m s-1", more="a character attribute is read by all PEs")
  call test_fixture_end(fx)
  call remove_files([character(len=40) :: "iomore_ncid.nc"])
end subroutine test_open_ncid

!> Global attributes that are integers of 64 bits and reals
subroutine test_global_atts(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  character(len=*), parameter :: fn = "iomore_atts.nc"
  integer :: ncid, vs, ierr, ival
  integer(kind=8) :: i64
  real(kind=8) :: r8
  logical :: found

  call remove_files([character(len=40) :: "iomore_atts.nc"])
  call test_fixture_init(fx, "iomore_atts")
  ierr = nf90_create(fn, ior(nf90_clobber, nf90_netcdf4), ncid)
  ierr = nf90_def_var(ncid, "scal", nf90_double, vs)
  ierr = nf90_put_att(ncid, nf90_global, "g64", 123456789012_8)
  ierr = nf90_put_att(ncid, nf90_global, "greal", 2.5_8)
  ierr = nf90_put_att(ncid, nf90_global, "gint", 11)
  ierr = nf90_put_att(ncid, vs, "v64", -5_8)
  ierr = nf90_put_att(ncid, vs, "vreal", -0.375_8)
  ierr = nf90_enddef(ncid)
  ierr = nf90_put_var(ncid, vs, 1.0_8)
  ierr = nf90_close(ncid)

  call read_attribute(fn, "g64", i64, found=found)
  call check(error, found .and. (i64 == 123456789012_8), .true., more="a 64-bit integer global attribute")
  call read_attribute(fn, "greal", r8, found=found)
  call check(error, found .and. (r8 == 2.5_8), .true., more="a real global attribute")
  call read_attribute(fn, "gint", ival, found=found)
  call check(error, found .and. (ival == 11), .true., more="a 32-bit integer global attribute")
  call read_attribute(fn, "v64", i64, varname="scal", found=found)
  call check(error, found .and. (i64 == -5_8), .true., more="a negative 64-bit integer variable attribute")
  call read_attribute(fn, "vreal", r8, varname="scal", found=found)
  call check(error, found .and. (r8 == -0.375_8), .true., more="a negative real variable attribute")
  call read_attribute(fn, "g64", i64, all_read=.true.)
  call check(error, i64 == 123456789012_8, .true., more="a 64-bit integer global attribute read by all PEs")
  call read_attribute(fn, "greal", r8, all_read=.true.)
  call check(error, r8 == 2.5_8, .true., more="a real global attribute read by all PEs")
  call read_attribute(fn, "nothing", r8, found=found)
  call check(error, found, .false., more="a real global attribute that is not there")
  call read_attribute(fn, "nothing", i64, found=found)
  call check(error, found, .false., more="a 64-bit integer global attribute that is not there")
  call test_fixture_end(fx)
  call remove_files([character(len=40) :: "iomore_atts.nc"])
end subroutine test_global_atts

!> Variables whose time grid or position is not recognized only produce warnings, and are still created, with
!! no time axis for an unrecognized time grid.
subroutine test_warnings(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(ocean_grid_type), pointer :: G => NULL()
  type(MOM_infra_file) :: file
  type(vardesc) :: vars(2)
  type(MOM_field) :: flds(2)
  real, allocatable :: h2(:,:)
  character(len=*), parameter :: fn = "iomore_warn.nc"
  integer :: rh(4), nd, sz(8)

  call remove_files([character(len=40) :: "iomore_warn.nc"])
  call test_fixture_init(fx, "iomore_warn")
  G => fx%G ; rh = crange(G, CENTER)
  vars(1) = var_desc("badt", hor_grid='h', z_grid='1', t_grid='x')
  vars(2) = var_desc("badpos", hor_grid='h', z_grid='1', fixed=.true.)
  vars(2)%position = 99
  call create_MOM_file(file, fn, vars, 2, flds, G=G, GV=fx%GV)
  allocate(h2(G%isd:G%ied, G%jsd:G%jed))
  call fill2(h2, 3.0, 1.0)
  call MOM_write_field(file, flds(1), G%Domain, h2)
  call file%close()
  call check_var(error, fn, "badt", [4, 3], flat2(rh, 3.0))
  call get_var_sizes(fn, "badpos", nd, sz)
  call check(error, nd >= 0, .true., more="a variable at an unrecognized position is still in the file")
  call test_fixture_end(fx)
  call remove_files([character(len=40) :: "iomore_warn.nc"])
end subroutine test_warnings

!> The ensemble appendix is inserted before the extension of a file name, or after a given string
subroutine test_ensemble_appendix(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  character(len=32) :: app
  character(len=60) :: s

  call ensemble_manager_init(ensemble_suffix=".ens07")
  call get_filename_appendix(app)
  call check(error, trim(app), ".ens07", more="the appendix that was set")
  s = "MOM.res.nc"
  call insert_ensemble_appendix(s, "MOM")
  call check(error, trim(s), "MOM.ens07.res.nc", more="the appendix goes after the given string")
  s = "MOM.res.nc"
  call insert_ensemble_appendix(s)
  call check(error, trim(s), "MOM.res.ens07.nc", more="the appendix goes before the extension at the end")
  s = "restart_file"
  call insert_ensemble_appendix(s)
  call check(error, trim(s), "restart_file.ens07", more="the appendix goes at the end of a name with no extension")
  s = "a.res.b.res.nc"
  call insert_ensemble_appendix(s, ".res")
  call check(error, trim(s), "a.res.b.res.ens07.nc", more="the appendix goes after the last occurrence")
  call nullify_filename_appendix()
  call get_filename_appendix(app)
  call check(error, len_trim(app), 0, more="the appendix is cleared")
end subroutine test_ensemble_appendix

!> The calls of the netCDF interface in their original form: files made with each mode, axes with a sense, fields of
!! each rank with and without a time, the description of a file, and the read of part of a field
subroutine test_netcdf_direct(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  character(len=*), parameter :: fn = "iomore_nc.nc" ! The name of the file that is written
  type(netcdf_file_type) :: nc
  type(netcdf_axis) :: ax, ay, az, an, at
  type(netcdf_field) :: f0, f1, f2, f3, f4, g2
  type(netcdf_axis), allocatable :: axes(:)
  type(netcdf_field), allocatable :: flds(:)
  real :: a4(2,3,2,2), a3(2,3,2), a2(2,3), a1(2), got2(2,2)
  real, allocatable :: vals(:)
  real, parameter :: fill_d = 9.969209968386869e36 ! The default netCDF fill value of doubles [a]
  integer :: nd, nv, nt, i, j

  call remove_files([character(len=40) :: fn])
  call open_netcdf_file(nc, fn, WRITEONLY_FILE)
  call check(error, get_netcdf_filename(nc), fn, more="the name of the file that is written")
  ax = register_netcdf_axis(nc, "xq", units="m", longname="x points", points=[1.0, 2.0], cartesian="X")
  ay = register_netcdf_axis(nc, "yq", units="m", longname="y points", points=[1.0, 2.0, 3.0], cartesian="Y")
  az = register_netcdf_axis(nc, "zq", units="m", longname="depth", points=[10.0, 20.0], cartesian="Z", sense=-1)
  an = register_netcdf_axis(nc, "nq", points=[1.0, 2.0])
  at = register_netcdf_axis(nc, "tq", units="days", longname="time", cartesian="T")
  f0 = register_netcdf_field(nc, "s0", [at], longname="scalar", units="K")
  f1 = register_netcdf_field(nc, "p1", [ax, at], longname="profile", units="K")
  f2 = register_netcdf_field(nc, "p2", [ax, ay, at], longname="map", units="K")
  f3 = register_netcdf_field(nc, "p3", [ax, ay, az, at], longname="volume", units="K")
  f4 = register_netcdf_field(nc, "p4", [ax, ay, az, an, at], longname="box", units="K")
  g2 = register_netcdf_field(nc, "fixed2", [ax, ay], longname="fixed map", units="m")
  call write_netcdf_attribute(nc, "title", "a test of the direct calls")
  do j=1,3 ; do i=1,2 ; a2(i,j) = real(10*i + j) ; enddo ; enddo
  a3(:,:,1) = a2 ; a3(:,:,2) = a2 + 100.0
  a4(:,:,:,1) = a3 ; a4(:,:,:,2) = a3 + 1000.0
  a1 = [3.0, 4.0]
  call write_netcdf_axis(nc, ax)
  call write_netcdf_axis(nc, ay)
  call write_netcdf_field(nc, g2, a2)
  call write_netcdf_field(nc, f0, 6.5, time=1.5)
  call write_netcdf_field(nc, f1, a1, time=1.5)
  call write_netcdf_field(nc, f2, a2, time=1.5)
  call write_netcdf_field(nc, f3, a3, time=1.5)
  call write_netcdf_field(nc, f4, a4, time=1.5)
  call write_netcdf_field(nc, f1, a1 + 1.0, time=2.5)
  call flush_netcdf_file(nc)
  call get_netcdf_size(nc, ndims=nd, nvars=nv, nsteps=nt)
  call check(error, nt, 2, more="two time levels are written")
  call check(error, nd, 5, more="the file has five dimensions")
  call close_netcdf_file(nc)

  call check_var(error, fn, "fixed2", [2, 3], reshape(a2, [6]))
  call check_var(error, fn, "p1", [2, 2], [3.0, 4.0, 4.0, 5.0])
  call check_var(error, fn, "p2", [2, 3, 2], [reshape(a2, [6]), (fill_d, i=1,6)]) ! The second time level is not written
  call check_var(error, fn, "p3", [2, 3, 2, 2], [reshape(a3, [12]), (fill_d, i=1,12)])
  call check_var(error, fn, "tq", [2], [1.5, 2.5])
  call check_att(error, fn, "positive", "down", varname="zq")
  call check_att(error, fn, "units", "days", varname="tq")
  call check_att(error, fn, "title", "a test of the direct calls")

  ! A part of a field is read after the file is opened to be read, and its fields and axes are listed
  call open_netcdf_file(nc, fn, READONLY_FILE)
  call get_netcdf_fields(nc, axes, flds)
  call check(error, size(axes), 5, more="the number of axes that are listed")
  call check(error, size(flds), 6, more="the number of fields that are listed, which are not axes")
  do i=1,size(flds)
    if (trim(flds(i)%label) == "fixed2") then
      call read_netcdf_field(nc, flds(i), got2, bounds=reshape([1, 2, 2, 3], [2, 2]))
      call check_real_array(error, reshape(got2, [4]), [a2(1,2), a2(2,2), a2(1,3), a2(2,3)], &
                            more="a part of a field that is read with bounds")
    endif
  enddo
  call close_netcdf_file(nc)

  ! An existing file is appended to, with a new time level
  call open_netcdf_file(nc, fn, APPEND_FILE)
  deallocate(axes, flds)
  call get_netcdf_fields(nc, axes, flds)
  do i=1,size(flds)
    if (trim(flds(i)%label) == "p1") call write_netcdf_field(nc, flds(i), a1 + 2.0, time=3.5)
  enddo
  call close_netcdf_file(nc)
  call check_var(error, fn, "p1", [2, 3], [3.0, 4.0, 4.0, 5.0, 5.0, 6.0])
  call check_var(error, fn, "tq", [3], [1.5, 2.5, 3.5])

  ! A file that exists is overwritten
  call open_netcdf_file(nc, fn, OVERWRITE_FILE)
  ax = register_netcdf_axis(nc, "xq", points=[1.0, 2.0])
  f1 = register_netcdf_field(nc, "p1", [ax], longname="profile", units="K")
  call write_netcdf_field(nc, f1, [7.0, 8.0])
  call close_netcdf_file(nc)
  call check_var(error, fn, "p1", [2], [7.0, 8.0])
  call remove_files([character(len=40) :: fn])
end subroutine test_netcdf_direct

!> The conversion factor of a field is applied when 1-d, 3-d and 4-d fields are written by either type of file
subroutine test_conversion_writes(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(MOM_infra_file) :: fi
  type(MOM_netcdf_file) :: fn
  type(MOM_field) :: fld(3)
  type(vardesc) :: vars(3)
  type(axis_info) :: ex(1)
  real, allocatable :: a4(:,:,:,:), a3(:,:,:), prof(:), want(:)
  integer :: rh(4), nk, m, k, j, i, ifile
  character(len=20) :: names(2) = [character(len=20) :: "iomore_conv_infra.nc", "iomore_conv_nc.nc"]

  call remove_files(names)
  call test_fixture_init(fx, "iomore_conv")
  nk = fx%GV%ke ; rh = crange(fx%G, CENTER)
  call set_axis_info(ex(1), "ens", ax_size=2, ax_data=[1.0, 2.0], units="1", longname="Ensemble member", cartesian="N")
  vars(1) = var_desc("c4", units="m", hor_grid='h', z_grid='L', conversion=3.0, fixed=.true., &
                     dim_names=[character(len=32) :: "", "", "", "ens"])
  vars(2) = var_desc("c3", units="m", hor_grid='h', z_grid='L', conversion=2.0, fixed=.true.)
  vars(3) = var_desc("c1", units="K", hor_grid='1', z_grid='L', conversion=4.0, fixed=.true.)
  allocate(a4(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, nk, 2), a3(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, nk), prof(nk))
  a4(:,:,:,:) = 0.0 ; a3(:,:,:) = 0.0
  do k=1,nk
    prof(k) = 0.25 * real(k)
    do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
      a3(i,j,k) = fv(i, j, k, 8.0)
      do m=1,2 ; a4(i,j,k,m) = fv(i, j, k, 16.0*real(m)) ; enddo
    enddo ; enddo
  enddo

  do ifile=1,2
    if (ifile == 1) then
      call create_MOM_file(fi, trim(names(1)), vars, 3, fld, G=fx%G, GV=fx%GV, extra_axes=ex)
      call fi%write_field(fld(1), fx%G%Domain, a4)
      call fi%write_field(fld(2), fx%G%Domain, a3)
      call fi%write_field(fld(3), prof)
      call fi%close()
    else
      call create_MOM_file(fn, trim(names(2)), vars, 3, fld, G=fx%G, GV=fx%GV, extra_axes=ex)
      ! The native netCDF type writes arrays of the compute domain
      call fn%write_field(fld(1), fx%G%Domain, a4(fx%G%isc:fx%G%iec, fx%G%jsc:fx%G%jec, :, :))
      call fn%write_field(fld(2), fx%G%Domain, a3(fx%G%isc:fx%G%iec, fx%G%jsc:fx%G%jec, :))
      call fn%write_field(fld(3), prof)
      call fn%close()
    endif
    want = [real ::]
    do m=1,2 ; want = [want, 3.0 * flat3(rh, nk, 16.0*real(m))] ; enddo
    call check_var(error, trim(names(ifile)), "c4", [4, 3, nk, 2], want)
    call check_var(error, trim(names(ifile)), "c3", [4, 3, nk], 2.0 * flat3(rh, nk, 8.0))
    call check_var(error, trim(names(ifile)), "c1", [nk], 4.0 * prof)
  enddo
  call delete_axis_info(ex)
  call test_fixture_end(fx)
  call remove_files(names)
end subroutine test_conversion_writes

end module MOM_io_more_tests
