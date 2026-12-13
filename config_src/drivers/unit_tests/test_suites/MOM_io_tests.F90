! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the file input and output of MOM_io: the variable descriptions, writing fields to netCDF files through the
!! infrastructure (FMS) and the native netCDF file types, reading them back with the model's readers, and reading
!! variables and attributes of files that are written here by the netCDF library itself.
!!
!! Values are numbers of the form 0.125*(i + 7*j + 31*k) + offset, where i, j and k are indices, which are exactly
!! representable, so that a value that is written and read back must come back bit for bit.  Fields are held in
!! internal units, which are rescaled when the driver sets rescaling powers, and are written with the unscale argument
!! so that the files hold the same values in MKS units.  The factors are powers of two, so those values are exact too.
!! The contents of the files are checked with the netCDF library, independent of the readers of the model.
module MOM_io_tests

use MOM_grid, only : ocean_grid_type
use MOM_io, only : MOM_infra_file, MOM_netcdf_file, MOM_field, vardesc, axis_info, attribute_info, fieldtype, file_type
use MOM_io, only : var_desc, modify_vardesc, query_vardesc, position_from_horgrid, cmor_long_std
use MOM_io, only : set_axis_info, get_axis_info, delete_axis_info, set_attribute_info, delete_attribute_info
use MOM_io, only : create_MOM_file, reopen_MOM_file, create_file, reopen_file, MOM_write_field, MOM_read_data
use MOM_io, only : MOM_read_vector, read_variable, read_attribute, get_var_sizes, num_timelevels, field_size
use MOM_io, only : field_exists, file_exists, verify_variable_units, read_netCDF_data, get_var_axes_info
use MOM_io, only : ensembler, get_filename_appendix, insert_ensemble_appendix, slasher, MOM_io_init
use MOM_io, only : open_ASCII_file, close_file, write_version_number, stdout_if_root
use MOM_io, only : CENTER, CORNER, EAST_FACE, NORTH_FACE, WRITEONLY_FILE, READONLY_FILE, APPEND_FILE
use MOM_io, only : get_file_info, get_file_fields, get_file_times, open_file, SINGLE_FILE, MULTIPLE, NETCDF_FILE
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, check_real_array, check_int_array, fail
use MOM_domains, only : AGRID, BGRID_NE, CGRID_NE
use iso_fortran_env, only : int64
use netcdf, only : nf90_create, nf90_def_dim, nf90_def_var, nf90_put_att, nf90_enddef, nf90_put_var, nf90_close
use netcdf, only : nf90_open, nf90_inq_varid, nf90_inquire_variable, nf90_inquire_dimension, nf90_get_var
use netcdf, only : nf90_noerr, nf90_nowrite, nf90_clobber, nf90_global, nf90_int, nf90_int64, nf90_double
use netcdf, only : nf90_unlimited, nf90_netcdf4
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests
! These helpers are also used by the tests of the restarts
public :: remove_files, fv, fill2, fill3, nbad2, nbad3, crange, flat2, flat3
public :: read_raw, check_var, check_att, is_neg_zero

contains

!> Delete the named files if they exist, so that a test can be run again in the same directory
subroutine remove_files(names)
  character(len=*), intent(in) :: names(:) !< The names of the files to remove
  integer :: n, u, ios
  logical :: there

  do n=1,size(names)
    inquire(file=trim(names(n)), exist=there)
    if (there) then
      open(newunit=u, file=trim(names(n)), status='old', iostat=ios)
      if (ios == 0) close(u, status='delete')
    endif
  enddo
end subroutine remove_files

!> Collect the tests of the file input and output
subroutine collect_tests(testsuite)
  type(unittest_type), allocatable, intent(out) :: testsuite(:) !< The tests

  testsuite = [ &
      new_unittest("variable descriptions", test_vardesc), &
      new_unittest("axis and attribute descriptions", test_axis_attribute_info), &
      new_unittest("names, ensemble members and text files", test_names_and_text), &
      new_unittest("reading files made with the netCDF library", test_read_raw), &
      new_unittest("write and read 2-d, 3-d, 1-d and scalar fields", test_infra_roundtrip), &
      new_unittest("scaling, conversion, fill values and signed zeros", test_scaling), &
      new_unittest("4-d fields, extra axes, global attributes and time axis", test_extra_axes), &
      new_unittest("reopen a file to add a time level", test_reopen), &
      new_unittest("legacy file and field types", test_legacy), &
      new_unittest("native netCDF files", test_netcdf_file), &
      new_unittest("vectors", test_vectors), &
      new_unittest("half-turn rotation of fields", test_turns) &
      ]
end subroutine collect_tests

!> A value of the pattern that the tests write [a]
real function fv(i, j, k, off)
  integer, intent(in) :: i   !< The zonal index
  integer, intent(in) :: j   !< The meridional index
  integer, intent(in) :: k   !< The vertical index
  real,    intent(in) :: off !< An offset that distinguishes one field or time level from another [a]

  fv = 0.125 * real(i + 7*j + 31*k) + off
end function fv

!> Fill a 2-d array, including its halos, with the pattern times a factor
subroutine fill2(a, off, sc)
  real, allocatable, intent(inout) :: a(:,:) !< The array to fill [A ~> a]
  real,              intent(in)    :: off    !< The offset of the pattern [a]
  real,              intent(in)    :: sc     !< A factor to convert the pattern to the units of the array [A a-1 ~> 1]
  integer :: i, j

  do j=lbound(a,2),ubound(a,2) ; do i=lbound(a,1),ubound(a,1)
    a(i,j) = sc * fv(i, j, 0, off)
  enddo ; enddo
end subroutine fill2

!> Fill a 3-d array, including its halos, with the pattern times a factor
subroutine fill3(a, off, sc)
  real, allocatable, intent(inout) :: a(:,:,:) !< The array to fill [A ~> a]
  real,              intent(in)    :: off      !< The offset of the pattern [a]
  real,              intent(in)    :: sc       !< A factor to convert the pattern to the units of the array [A a-1 ~> 1]
  integer :: i, j, k

  do k=lbound(a,3),ubound(a,3) ; do j=lbound(a,2),ubound(a,2) ; do i=lbound(a,1),ubound(a,1)
    a(i,j,k) = sc * fv(i, j, k, off)
  enddo ; enddo ; enddo
end subroutine fill3

!> The number of points of the compute domain of a 2-d array that differ from the pattern times a factor
integer function nbad2(a, r, off, sc)
  real, allocatable, intent(in) :: a(:,:) !< The array that was read [A ~> a]
  integer,           intent(in) :: r(4)   !< The first and last indices in i and then j of the compute domain
  real,              intent(in) :: off    !< The offset of the pattern [a]
  real,              intent(in) :: sc     !< A factor to convert the pattern to the units of the array [A a-1 ~> 1]
  integer :: i, j

  nbad2 = 0
  do j=r(3),r(4) ; do i=r(1),r(2)
    if (a(i,j) /= sc * fv(i, j, 0, off)) nbad2 = nbad2 + 1
  enddo ; enddo
end function nbad2

!> The number of points of the compute domain of a 3-d array that differ from the pattern times a factor
integer function nbad3(a, r, off, sc)
  real, allocatable, intent(in) :: a(:,:,:) !< The array that was read [A ~> a]
  integer,           intent(in) :: r(4)     !< The first and last indices in i and then j of the compute domain
  real,              intent(in) :: off      !< The offset of the pattern [a]
  real,              intent(in) :: sc       !< A factor to convert the pattern to the units of the array [A a-1 ~> 1]
  integer :: i, j, k

  nbad3 = 0
  do k=lbound(a,3),ubound(a,3) ; do j=r(3),r(4) ; do i=r(1),r(2)
    if (a(i,j,k) /= sc * fv(i, j, k, off)) nbad3 = nbad3 + 1
  enddo ; enddo ; enddo
end function nbad3

!> The indices of the compute domain of the points of a grid position
function crange(G, pos) result(r)
  type(ocean_grid_type), intent(in) :: G   !< The ocean's grid structure
  integer,               intent(in) :: pos !< The horizontal position: CENTER, EAST_FACE, NORTH_FACE or CORNER
  integer :: r(4) !< The first and last indices in i and then j of the compute domain

  select case (pos)
    case (EAST_FACE)  ; r = [G%IscB, G%IecB, G%jsc, G%jec]
    case (NORTH_FACE) ; r = [G%isc, G%iec, G%JscB, G%JecB]
    case (CORNER)     ; r = [G%IscB, G%IecB, G%JscB, G%JecB]
    case default      ; r = [G%isc, G%iec, G%jsc, G%jec]
  end select
end function crange

!> The values of a 2-d pattern in the order of a netCDF variable, for one time level
function flat2(r, off) result(v)
  integer, intent(in) :: r(4) !< The first and last indices in i and then j
  real,    intent(in) :: off  !< The offset of the pattern [a]
  real, allocatable :: v(:)   !< The values, with i varying fastest [a]
  integer :: i, j, n

  allocate(v((r(2)-r(1)+1)*(r(4)-r(3)+1)))
  n = 0
  do j=r(3),r(4) ; do i=r(1),r(2)
    n = n + 1 ; v(n) = fv(i, j, 0, off)
  enddo ; enddo
end function flat2

!> The values of a 3-d pattern in the order of a netCDF variable, for one time level
function flat3(r, nk, off) result(v)
  integer, intent(in) :: r(4) !< The first and last indices in i and then j
  integer, intent(in) :: nk   !< The number of vertical levels
  real,    intent(in) :: off  !< The offset of the pattern [a]
  real, allocatable :: v(:)   !< The values, with i varying fastest [a]
  integer :: i, j, k, n

  allocate(v((r(2)-r(1)+1)*(r(4)-r(3)+1)*nk))
  n = 0
  do k=1,nk ; do j=r(3),r(4) ; do i=r(1),r(2)
    n = n + 1 ; v(n) = fv(i, j, k, off)
  enddo ; enddo ; enddo
end function flat3

!> True if a number is a zero with its sign bit set
logical function is_neg_zero(x)
  real, intent(in) :: x !< The number being tested [a]

  is_neg_zero = (x == 0.0) .and. btest(transfer(x, 1_int64), 63)
end function is_neg_zero

!> Read a variable of a file with the netCDF library, returning its values in the order of the file and its sizes.
!! If the variable cannot be read, dims is empty.
subroutine read_raw(filename, name, values, dims)
  character(len=*),     intent(in)  :: filename  !< The name of the file
  character(len=*),     intent(in)  :: name      !< The name of the variable
  real,    allocatable, intent(out) :: values(:) !< The values in the order of the file [a]
  integer, allocatable, intent(out) :: dims(:)   !< The sizes of the dimensions of the variable
  integer :: ncid, vid, nd, d, n, ierr, dimids(8) ! A file, variable, the number of dimensions, a dimension,
                                                  ! the number of values, an error and the dimensions of the variable

  allocate(values(0), dims(0))
  ierr = nf90_open(filename, nf90_nowrite, ncid)
  if (ierr /= nf90_noerr) return
  ierr = nf90_inq_varid(ncid, name, vid)
  if (ierr == nf90_noerr) ierr = nf90_inquire_variable(ncid, vid, ndims=nd, dimids=dimids)
  if (ierr == nf90_noerr) then
    deallocate(dims) ; allocate(dims(nd))
    n = 1
    do d=1,nd
      ierr = nf90_inquire_dimension(ncid, dimids(d), len=dims(d))
      n = n * dims(d)
    enddo
    deallocate(values) ; allocate(values(n), source=0.0)
    if (nd == 0) then
      ierr = nf90_get_var(ncid, vid, values)
    else
      ierr = nf90_get_var(ncid, vid, values, start=[(1, d=1,nd)], count=dims)
    endif
    if (ierr /= nf90_noerr) then
      deallocate(dims) ; allocate(dims(0))
    endif
  endif
  ierr = nf90_close(ncid)
end subroutine read_raw

!> Check that a variable in a file has the expected sizes and values, bit for bit
subroutine check_var(error, filename, name, dims, expected)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  character(len=*), intent(in) :: filename    !< The name of the file
  character(len=*), intent(in) :: name        !< The name of the variable
  integer,          intent(in) :: dims(:)     !< The expected sizes of the dimensions of the variable
  real,             intent(in) :: expected(:) !< The expected values in the order of the file [a]
  real, allocatable :: values(:)
  integer, allocatable :: got(:)

  call read_raw(filename, name, values, got)
  if (size(got) /= size(dims)) then
    call fail(error, "Variable "//trim(name)//" in "//trim(filename)//" is missing or has the wrong rank")
    return
  endif
  call check_int_array(error, got, dims, more="sizes of "//trim(name)//" in "//trim(filename))
  if (size(values) == size(expected)) &
    call check_real_array(error, values, expected, more="values of "//trim(name)//" in "//trim(filename))
end subroutine check_var

!> Check that a character attribute of a file is as expected
subroutine check_att(error, filename, att, expected, varname)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  character(len=*), intent(in) :: filename !< The name of the file
  character(len=*), intent(in) :: att      !< The name of the attribute
  character(len=*), intent(in) :: expected !< The expected value
  character(len=*), optional, intent(in) :: varname !< The variable of the attribute, or global if absent
  character(len=:), allocatable :: val
  logical :: found

  if (present(varname)) then
    call read_attribute(filename, att, val, varname=varname, found=found)
  else
    call read_attribute(filename, att, val, found=found)
  endif
  call check(error, found, .true., more="attribute "//trim(att)//" is found in "//trim(filename))
  if (found) call check(error, val, expected, more="attribute "//trim(att)//" in "//trim(filename))
end subroutine check_att

!> Test creating, modifying and querying the description of a variable
subroutine test_vardesc(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(vardesc) :: vd, vf, vp
  type(axis_info) :: ax(2), qax(5)
  character(len=64) :: name, cname
  character(len=48) :: units
  character(len=240) :: longname
  character(len=8) :: hg, zg, tg
  character(len=32) :: dn(5)
  real :: conv
  integer :: pos

  ! The defaults are those of a tracer at tracer points: 3-d on layers and varying in time
  vd = var_desc("temp", units="degC", longname="Temperature")
  call query_vardesc(vd, name=name, units=units, longname=longname, hor_grid=hg, z_grid=zg, t_grid=tg, &
                     conversion=conv, position=pos)
  call check(error, trim(name), "temp", more="var_desc name")
  call check(error, trim(units), "degC", more="var_desc units")
  call check(error, trim(longname), "Temperature", more="var_desc longname")
  call check(error, trim(hg), "h", more="default horizontal grid")
  call check(error, trim(zg), "L", more="default vertical grid is the layers")
  call check(error, trim(tg), "s", more="default time grid is a snapshot")
  call check(error, pos, CENTER, more="default position is the tracer points")
  call check_real(error, conv, 1.0, more="default conversion factor", thr=0.0)

  ! Fixed fields do not vary in time, and names for the dimensions replace the vertical grid
  vf = var_desc("fixed", hor_grid='u', z_grid='1', fixed=.true., conversion=0.25, cmor_field_name="cmor_f", &
                cmor_units="cu", cmor_longname="Cmor Long Name")
  call query_vardesc(vf, t_grid=tg, position=pos, hor_grid=hg, conversion=conv, cmor_field_name=cname)
  call check(error, trim(tg), "1", more="fixed variable has no time axis")
  call check(error, pos, EAST_FACE, more="position of a u-point variable")
  call check_real(error, conv, 0.25, more="conversion factor that is set", thr=0.0)
  call check(error, trim(cname), "cmor_f", more="CMOR field name")
  call query_vardesc(vf, cmor_units=units, cmor_longname=longname)
  call check(error, trim(units), "cu", more="CMOR units")
  call check(error, trim(longname), "Cmor Long Name", more="CMOR long name")
  call check(error, cmor_long_std(trim(longname)), "cmor_long_name", more="CMOR standard name from the long name")

  vp = var_desc("named", dim_names=[character(len=32) :: "", "", "tracer"], units="1")
  call query_vardesc(vp, z_grid=zg, dim_names=dn)
  call check(error, trim(zg), "1", more="giving dimension names turns off the vertical grid")
  call check(error, trim(dn(3)), "tracer", more="dimension name that is set")
  call check(error, len_trim(dn(1)), 0, more="dimension name that is not set")

  ! Modify every kind of element
  call modify_vardesc(vd, name="salt", units="ppt", longname="Salinity", position=CORNER, z_grid='i', t_grid='p12', &
                      cmor_field_name="so", cmor_units="g kg-1", cmor_longname="Sea Water Salinity", conversion=2.0)
  call query_vardesc(vd, name=name, units=units, longname=longname, hor_grid=hg, z_grid=zg, t_grid=tg, &
                     conversion=conv, position=pos, cmor_field_name=cname)
  call check(error, trim(name)//" "//trim(units)//" "//trim(longname), "salt ppt Salinity", more="modified text")
  call check(error, trim(hg), "Bu", more="a position of CORNER sets the horizontal grid to Bu")
  call check(error, pos, CORNER, more="modified position")
  call check(error, trim(zg)//" "//trim(tg)//" "//trim(cname), "i p12 so", more="modified grids and CMOR name")
  call check_real(error, conv, 2.0, more="modified conversion", thr=0.0)
  call modify_vardesc(vd, hor_grid='Cv')
  call query_vardesc(vd, position=pos)
  call check(error, pos, NORTH_FACE, more="a horizontal grid of Cv sets the position to NORTH_FACE")
  call modify_vardesc(vd, position=0)
  call query_vardesc(vd, hor_grid=hg)
  call check(error, trim(hg), "1", more="a position of 0 sets the horizontal grid to 1")
  call modify_vardesc(vd, position=EAST_FACE)
  call query_vardesc(vd, hor_grid=hg)
  call check(error, trim(hg), "Cu", more="a position of EAST_FACE sets the horizontal grid to Cu")
  call modify_vardesc(vd, position=NORTH_FACE)
  call query_vardesc(vd, hor_grid=hg)
  call check(error, trim(hg), "Cv", more="a position of NORTH_FACE sets the horizontal grid to Cv")
  call modify_vardesc(vd, position=CENTER)
  call query_vardesc(vd, hor_grid=hg)
  call check(error, trim(hg), "T", more="a position of CENTER sets the horizontal grid to T")

  ! Extra axes are stored, and the unused ones are returned as unit-size placeholders
  call set_axis_info(ax(1), "ens", ax_size=3, units="1")
  call set_axis_info(ax(2), "band", ax_size=7)
  vd = var_desc("withaxes", dim_names=[character(len=32) :: "", "", "ens", "band"], extra_axes=ax)
  call query_vardesc(vd, extra_axes=qax)
  call check(error, qax(1)%ax_size, 3, more="size of the first extra axis")
  call check(error, qax(2)%ax_size, 7, more="size of the second extra axis")
  call check(error, trim(qax(2)%name), "band", more="name of the second extra axis")
  call check(error, qax(3)%ax_size, 1, more="an unused extra axis has one point")
  call check(error, trim(qax(3)%name), "dummy3", more="an unused extra axis has a placeholder name")
  call delete_axis_info(ax)

  ! The horizontal grids and their positions
  call check(error, position_from_horgrid('h'), CENTER, more="h is CENTER")
  call check(error, position_from_horgrid('q'), CORNER, more="q is CORNER")
  call check(error, position_from_horgrid('u'), EAST_FACE, more="u is EAST_FACE")
  call check(error, position_from_horgrid('v'), NORTH_FACE, more="v is NORTH_FACE")
  call check(error, position_from_horgrid('T'), CENTER, more="T is CENTER")
  call check(error, position_from_horgrid('Bu'), CORNER, more="Bu is CORNER")
  call check(error, position_from_horgrid('Cu'), EAST_FACE, more="Cu is EAST_FACE")
  call check(error, position_from_horgrid('Cv'), NORTH_FACE, more="Cv is NORTH_FACE")
  call check(error, position_from_horgrid('1'), 0, more="1 is no horizontal position")
  call check(error, position_from_horgrid('xyz'), -1, more="an unknown grid gives the bad-value flag")
end subroutine test_vardesc

!> Test the descriptions of axes and of global attributes
subroutine test_axis_attribute_info(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(axis_info) :: a(3)
  type(attribute_info) :: atts(2)
  character(len=32) :: name
  character(len=48) :: units
  character(len=256) :: longname
  character(len=8) :: cart
  integer :: n
  real, allocatable :: d(:)

  call set_axis_info(a(1), "depth", units="m", longname="Depth below the surface", ax_data=[1.0, 2.5, 4.0], &
                     cartesian="Z", sense=-1)
  call set_axis_info(a(2), "index", ax_size=4)
  call get_axis_info(a(1), name=name, longname=longname, units=units, cartesian=cart, ax_size=n, ax_data=d)
  call check(error, trim(name)//"|"//trim(units)//"|"//trim(longname)//"|"//trim(cart), &
             "depth|m|Depth below the surface|Z", more="axis name, units, long name and direction")
  call check(error, n, 3, more="axis size taken from the data")
  call check(error, a(1)%sense, -1, more="axis sense")
  call check_real_array(error, d, [1.0, 2.5, 4.0], more="axis data")
  call get_axis_info(a(2), name=name, longname=longname, cartesian=cart, ax_size=n)
  call check(error, trim(longname)//"|"//trim(cart), "index|N", more="defaults of an axis with a size only")
  call check(error, n, 4, more="axis size that is set")
  call check(error, allocated(a(2)%ax_data), .false., more="no data when only a size is given")

  call delete_axis_info(a)
  call check(error, a(1)%ax_size, 0, more="size of a deleted axis")
  call check(error, allocated(a(1)%ax_data), .false., more="data of a deleted axis")
  call check(error, trim(a(1)%name), "", more="name of a deleted axis")

  call set_attribute_info(atts(1), "title", "A title")
  call set_attribute_info(atts(2), "source", "unit test")
  ! The components of the attributes are private, so what is stored is checked in the files that are written with them
  call delete_attribute_info(atts)
end subroutine test_axis_attribute_info

!> Test the helpers for names, the ensemble appendix and text files
subroutine test_names_and_text(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  character(len=40) :: s
  character(len=32) :: app
  character(len=80) :: line
  character(len=400) :: text
  integer :: u, ios

  call remove_files([character(len=40) :: &
    "plain.nc", &
    "io_names_text.txt", &
    "io_names_missing.txt"])
  call test_fixture_init(fx, "io_names")
  call MOM_io_init(fx%PF)

  call check(error, trim(slasher("")), "./", more="a blank directory becomes the current directory")
  call check(error, trim(slasher("dir")), "dir/", more="a slash is added to a directory")
  call check(error, trim(slasher("dir/")), "dir/", more="a directory with a slash is unchanged")

  call check(error, trim(ensembler("MOM%E.res", 7)), "MOM7.res", more="%E is replaced by the ensemble number")
  call check(error, trim(ensembler("MOM%4E.res   ", 7)), "MOM0007.res", &
             more="%4E is zero padded to 4 digits, in a name with room for them")
  call check(error, trim(ensembler("a%E_%2E", 12)), "a12_12", more="every code in a name is replaced")
  call check(error, trim(ensembler("plain.nc", 7)), "plain.nc", more="a name without a code is unchanged")
  call check(error, trim(ensembler("MOM%E.res")), "MOM1.res", more="the default ensemble number is one")

  call get_filename_appendix(app)
  call check(error, len_trim(app), 0, more="there is no filename appendix without an ensemble")
  s = "MOM.res.nc"
  call insert_ensemble_appendix(s, "MOM")
  call check(error, trim(s), "MOM.res.nc", more="a file name is unchanged without an appendix")

  call check(error, stdout_if_root() > 0, .true., more="the root PE writes to standard output")

  ! A text file is written, found and read back
  call open_ASCII_file(u, "io_names_text.txt", action=WRITEONLY_FILE)
  write(u, '(a)') "first line"
  call write_version_number("MOM_io_tests version", tag="a tag", unit=u)
  call close_file(u)
  call check(error, file_exists("io_names_text.txt"), .true., more="the text file exists")
  call check(error, file_exists("io_names_missing.txt"), .false., more="a file that was not written does not exist")
  ! The file is appended to by a second opening
  call open_ASCII_file(u, "io_names_text.txt", action=APPEND_FILE)
  write(u, '(a)') "last line"
  call close_file(u)
  call open_ASCII_file(u, "io_names_text.txt", action=READONLY_FILE)
  text = ""
  do
    read(u, '(a)', iostat=ios) line
    if (ios /= 0) exit
    text = trim(text)//"|"//trim(line)
  enddo
  call close_file(u)
  call check(error, text(1:11), "|first line", more="the first line of the text file")
  call check(error, index(text, "MOM_io_tests version") > 0, .true., more="the version is in the file")
  call check(error, index(text, "a tag") > index(text, "MOM_io_tests version"), .true., &
             more="the tag follows the version")
  call check(error, index(text, "last line") > index(text, "a tag"), .true., &
             more="an appended line follows the earlier ones")
  call test_fixture_end(fx)
  call remove_files([character(len=40) :: "plain.nc", "io_names_text.txt", "io_names_missing.txt"])
end subroutine test_names_and_text

!> Test reading variables and attributes of a file that is made with the netCDF library
subroutine test_read_raw(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  character(len=*), parameter :: fn = "io_raw.nc"
  integer :: ncid, dx, dy, dt, vscal, v1, vi0, vi1, v2, v3, vs3, v3t, vnone, vts, vti, ierr, i, j, k, t
  real :: x1(5), x2(5,4), x3(5,4,3), sc, got0, g1(5), g2(5,4)
  real, allocatable :: g3(:,:,:), r2(:,:), r3(:,:,:)
  integer :: nd, sz(8), iscal, iv(5), nt
  integer(kind=8) :: i64
  real(kind=8) :: r8
  character(len=:), allocatable :: str
  character(len=24) :: dnames(4)
  character(len=100) :: msg
  logical :: bad, found, there
  integer :: dz

  call remove_files([character(len=40) :: "io_raw.nc"])
  call test_fixture_init(fx, "io_raw")
  do i=1,5 ; x1(i) = 0.5*real(i) ; enddo
  do j=1,4 ; do i=1,5 ; x2(i,j) = fv(i, j, 0, 0.0) ; enddo ; enddo
  do k=1,3 ; do j=1,4 ; do i=1,5 ; x3(i,j,k) = fv(i, j, k, 0.0) ; enddo ; enddo ; enddo

  ierr = nf90_create(fn, ior(nf90_clobber, nf90_netcdf4), ncid)
  ierr = nf90_def_dim(ncid, "xdim", 5, dx)
  ierr = nf90_def_dim(ncid, "ydim", 4, dy)
  ierr = nf90_def_dim(ncid, "zdim", 3, dz)
  ierr = nf90_def_dim(ncid, "Time", nf90_unlimited, dt)
  ierr = nf90_def_var(ncid, "scal", nf90_double, vscal)
  ierr = nf90_def_var(ncid, "prof", nf90_double, [dx], v1)
  ierr = nf90_def_var(ncid, "iscal", nf90_int, vi0)
  ierr = nf90_def_var(ncid, "ivec", nf90_int, [dx], vi1)
  ierr = nf90_def_var(ncid, "Field2", nf90_double, [dx, dy], v2)
  ierr = nf90_def_var(ncid, "field3", nf90_double, [dx, dy, dz, dt], v3)
  ierr = nf90_def_var(ncid, "stat3", nf90_double, [dx, dy, dz], vs3)
  ierr = nf90_def_var(ncid, "ts", nf90_double, [dx, dt], v3t)
  ierr = nf90_def_var(ncid, "noatt", nf90_double, vnone)
  ierr = nf90_def_var(ncid, "tscal", nf90_double, [dt], vts)
  ierr = nf90_def_var(ncid, "tint", nf90_int, [dt], vti)
  ierr = nf90_put_att(ncid, vscal, "units", "m s-1")
  ierr = nf90_put_att(ncid, vscal, "scale_note", "ok")
  ierr = nf90_put_att(ncid, vscal, "ival", 42)
  ierr = nf90_put_att(ncid, vscal, "i64val", 9876543210_8)
  ierr = nf90_put_att(ncid, vscal, "rval", 0.1875_8)
  ierr = nf90_put_att(ncid, v2, "units", "kg m-3")
  ierr = nf90_put_att(ncid, nf90_global, "title", "A global title")
  ierr = nf90_put_att(ncid, nf90_global, "gint", 7)
  ierr = nf90_enddef(ncid)
  ierr = nf90_put_var(ncid, vscal, 2.25_8)
  ierr = nf90_put_var(ncid, v1, x1)
  ierr = nf90_put_var(ncid, vi0, 17)
  ierr = nf90_put_var(ncid, vi1, [3, 1, 4, 1, 5])
  ierr = nf90_put_var(ncid, v2, x2)
  ierr = nf90_put_var(ncid, vs3, x3)
  do t=1,2
    ierr = nf90_put_var(ncid, vts, 0.5 + real(t), start=[t])
    ierr = nf90_put_var(ncid, vti, 10 + t, start=[t])
    ierr = nf90_put_var(ncid, v3, x3 + real(t), start=[1,1,1,t], count=[5,4,3,1])
    ierr = nf90_put_var(ncid, v3t, 10.0*real(t) + x1, start=[1,t], count=[5,1])
  enddo
  ierr = nf90_close(ncid)

  ! Sizes of variables
  call get_var_sizes(fn, "Field2", nd, sz)
  call check(error, nd, 2, more="number of dimensions of a 2-d variable")
  call check_int_array(error, sz(1:3), [5, 4, 0], more="sizes of a 2-d variable, with 0 for extra values")
  call get_var_sizes(fn, "field3", nd, sz, dim_names=dnames)
  call check(error, nd, 4, more="number of dimensions of a variable with a time axis")
  call check_int_array(error, sz(1:4), [5, 4, 3, 2], more="sizes of a variable with a time axis")
  call check(error, trim(dnames(3))//" "//trim(dnames(4)), "zdim Time", more="dimension names of a variable")
  call get_var_sizes(fn, "FIELD2", nd, sz, match_case=.false.)
  call check(error, nd, 2, more="a variable is found without matching the case of its name")
  call get_var_sizes(fn, "nothing", nd, sz)
  call check(error, nd, -1, more="a variable that is not in the file has -1 dimensions")
  call field_size(fn, "field3", sz(1:4), ndims=nd)
  call check(error, nd, 4, more="field_size number of dimensions")
  call check_int_array(error, sz(1:4), [5, 4, 3, 2], more="field_size of a 4-d variable")
  call field_size(fn, "prof", sz(1:4), field_found=found, ndims=nd)
  call check(error, found, .true., more="field_size finds a variable")
  call field_size(fn, "nothing", sz(1:4), field_found=found, ndims=nd)
  call check(error, found, .false., more="field_size does not find a variable that is not there")
  call field_size(fn, "Field2", sz(1:4), field_found=found)
  call check(error, found, .true., more="field_size without ndims finds a variable")
  call check_int_array(error, sz(1:2), [5, 4], more="field_size without ndims reports the sizes of the dimensions")

  ! Time levels
  call check(error, num_timelevels(fn, "field3"), 2, more="time levels of a variable with a time axis")
  call check(error, num_timelevels(fn, "field3", min_dims=4), 2, more="time levels with min_dims met")
  call check(error, num_timelevels(fn, "Field2", min_dims=3), 0, &
             more="no time levels when a variable has min_dims-1 dimensions")
  call check(error, num_timelevels(fn, "nothing"), -1, more="time levels of a variable that is not there")
  call check(error, num_timelevels(fn, "scal", min_dims=3), -1, more="too few dimensions for min_dims gives -1")

  ! Existence
  call check(error, field_exists(fn, "prof", no_domain=.true.), .true., more="a variable is in the file")
  call check(error, field_exists(fn, "prof", MOM_Domain=fx%G%Domain), .true., &
             more="a variable is in the file, with a domain")
  call check(error, field_exists(fn, "nothing", no_domain=.true.), .false., more="a variable that is not in the file")
  call check(error, field_exists("io_no_such_file.nc", "prof", no_domain=.true.), .false., &
             more="a file that is not there")

  ! Real values
  call read_variable(fn, "scal", got0)
  call check_real(error, got0, 2.25, more="scalar read with read_variable", thr=0.0)
  call read_variable(fn, "scal", got0, scale=4.0)
  call check_real(error, got0, 9.0, more="scalar read with read_variable and a scale", thr=0.0)
  call read_variable(fn, "prof", g1, scale=2.0)
  call check_real_array(error, g1, 2.0*x1, more="1-d array read with read_variable and a scale")
  call read_variable(fn, "prof", g1)
  call check_real_array(error, g1, x1, more="1-d array read with read_variable")
  call read_variable(fn, "Field2", g2)
  call check_real_array(error, reshape(g2, [20]), reshape(x2, [20]), more="2-d array read with read_variable")
  call read_variable(fn, "Field2", g2(1:5,1:2), start=[1,2], nread=[5,2])
  call check_real_array(error, reshape(g2(1:5,1:2), [10]), reshape(x2(:,2:3), [10]), &
                        more="2-d region read with start and nread")
  allocate(g3(5,4,3))
  call read_variable(fn, "stat3", g3)
  call check_real_array(error, reshape(g3, [60]), reshape(x3, [60]), more="3-d array read with read_variable")
  g3(:,:,:) = 0.0
  call read_variable(fn, "stat3", g3(:,:,1:1), start=[1,1,2], nread=[5,4,1])
  call check_real_array(error, reshape(g3(:,:,1), [20]), reshape(x3(:,:,2), [20]), more="one level of a 3-d array")

  ! Integers, scalar and array
  call read_variable(fn, "iscal", iscal)
  call check(error, iscal, 17, more="integer scalar read with read_variable")
  call read_variable(fn, "ivec", iv)
  call check_int_array(error, iv, [3, 1, 4, 1, 5], more="integer array read with read_variable")
  iscal = 0 ; iv(:) = 0
  call MOM_read_data(fn, "tint", iscal, timelevel=2)
  call check(error, iscal, 12, more="integer scalar at the second time level read with MOM_read_data")
  call MOM_read_data(fn, "ivec", iv)
  call check_int_array(error, iv, [3, 1, 4, 1, 5], more="integer array read with MOM_read_data")

  ! Regions of arrays in files without a domain decomposition
  allocate(r2(3,2), r3(3,2,2)) ; r2(:,:) = 0.0 ; r3(:,:,:) = 0.0
  call MOM_read_data(fn, "Field2", r2, [2,2,1,1], [3,2,1,1], no_domain=.true., scale=2.0)
  call check_real_array(error, reshape(r2, [6]), 2.0*reshape(x2(2:4,2:3), [6]), more="2-d region with a scale")
  call MOM_read_data(fn, "stat3", r3, [2,2,2,1], [3,2,2,1], no_domain=.true.)
  call check_real_array(error, reshape(r3, [12]), reshape(x3(2:4,2:3,2:3), [12]), more="3-d region")
  call MOM_read_data(fn, "stat3", r3, [2,2,2,1], [3,2,2,1], no_domain=.true., scale=0.5)
  call check_real_array(error, reshape(r3, [12]), 0.5*reshape(x3(2:4,2:3,2:3), [12]), more="3-d region with a scale")

  ! Real values with MOM_read_data
  got0 = 0.0
  call MOM_read_data(fn, "tscal", got0, timelevel=2, scale=0.5)
  call check_real(error, got0, 1.25, &
             more="scalar at the second time level read with MOM_read_data and a scale", thr=0.0)
  g1(:) = 0.0
  call MOM_read_data(fn, "prof", g1, scale=8.0)
  call check_real_array(error, g1, 8.0*x1, more="1-d array read with MOM_read_data and a scale")
  g1(:) = 0.0
  call MOM_read_data(fn, "ts", g1, timelevel=2)
  call check_real_array(error, g1, 20.0 + x1, more="a 1-d series at the second time level")
  g1(:) = 0.0
  call MOM_read_data(fn, "ts", g1, timelevel=1, scale=2.0)
  call check_real_array(error, g1, 2.0*(10.0 + x1), more="a 1-d series at the first time level with a scale")

  ! Attributes
  call check_att(error, fn, "units", "m s-1", varname="scal")
  call check_att(error, fn, "title", "A global title")
  call read_attribute(fn, "nothing", str, varname="scal", found=found)
  call check(error, found, .false., more="a character attribute that is not there")
  call read_attribute(fn, "ival", ierr, varname="scal", found=found)
  call check(error, found .and. (ierr == 42), .true., more="a 32-bit integer attribute of a variable")
  call read_attribute(fn, "gint", ierr, found=found)
  call check(error, found .and. (ierr == 7), .true., more="a 32-bit integer global attribute")
  call read_attribute(fn, "i64val", i64, varname="scal", found=found)
  call check(error, found .and. (i64 == 9876543210_8), .true., more="a 64-bit integer attribute")
  call read_attribute(fn, "rval", r8, varname="scal", found=found)
  call check(error, found .and. (r8 == 0.1875_8), .true., more="a real attribute")
  call read_attribute(fn, "rval", r8, varname="noatt", found=found)
  call check(error, found, .false., more="a real attribute that is not there")
  call read_attribute(fn, "ival", ierr, varname="noatt", found=found)
  call check(error, found, .false., more="an integer attribute that is not there")
  call read_attribute(fn, "i64val", i64, varname="noatt", found=found)
  call check(error, found, .false., more="a 64-bit attribute that is not there")

  ! Units
  call verify_variable_units(fn, "scal", "m s-1", msg, bad)
  call check(error, bad, .false., more="units that match")
  call verify_variable_units(fn, "scal", "kg", msg, bad, alt_units="m s-1")
  call check(error, bad, .false., more="units that match the alternative")
  call verify_variable_units(fn, "scal", "kg", msg, bad)
  call check(error, bad, .true., more="units that do not match")
  call check(error, index(msg, "Units incorrect") > 0, .true., more="message for units that do not match")
  call verify_variable_units(fn, "prof", "m", msg, bad)
  call check(error, bad .and. (index(msg, "Attribute not found") > 0), .true., more="a variable with no units")
  call verify_variable_units(fn, "nothing", "m", msg, bad)
  call check(error, bad .and. (index(msg, "Var not found") > 0), .true., more="a variable that is not there")
  call verify_variable_units("io_no_such_file.nc", "scal", "m", msg, bad)
  call check(error, bad .and. (index(msg, "File not found") > 0), .true., more="a file that is not there")
  call test_fixture_end(fx)
  call remove_files([character(len=40) :: "io_raw.nc"])
end subroutine test_read_raw

!> Create a file with the descriptions of variables on the grid of a fixture
subroutine make_file(file, fn, vars, flds, fx, extra_axes, global_atts, timeunit)
  type(MOM_infra_file),   intent(inout) :: file    !< The file that is created
  character(len=*),       intent(in)    :: fn      !< The name of the file
  type(vardesc),          intent(in)    :: vars(:) !< The variables of the file
  type(MOM_field),        intent(inout) :: flds(:) !< The fields that are registered
  type(test_fixture_type), intent(in)   :: fx      !< The model setup
  type(axis_info),      optional, intent(in) :: extra_axes(:)  !< Axes in addition to those of the grid
  type(attribute_info), optional, intent(in) :: global_atts(:) !< Global attributes
  real,                 optional, intent(in) :: timeunit !< The length of the unit of time [s]

  call create_MOM_file(file, fn, vars, size(vars), flds, G=fx%G, GV=fx%GV, extra_axes=extra_axes, &
                       global_atts=global_atts, timeunit=timeunit)
end subroutine make_file

!> Test writing 2-d, 3-d, 1-d and scalar fields to a file and reading them back, with two time levels
subroutine test_infra_roundtrip(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(ocean_grid_type), pointer :: G => NULL()
  type(MOM_infra_file) :: file
  type(vardesc) :: vars(8)
  type(MOM_field) :: flds(8)
  type(axis_info) :: ai(4)
  real, allocatable :: h2(:,:), u2(:,:), v2(:,:), q2(:,:), h3(:,:,:), w3(:,:,:), prof(:), tmp(:)
  real, allocatable :: a2(:,:), b2(:,:), a3(:,:,:), expect(:)
  real :: off(2), tst(2), s0, x0, sc, sc_in
  character(len=*), parameter :: fn = "io_roundtrip.nc"
  character(len=64) :: dn(5)
  character(len=100) :: msg
  integer :: t, k, nk, sz(8), nd, rh(4), ru(4), rv(4), rq(4), i
  logical :: bad

  call remove_files([character(len=40) :: "io_roundtrip.nc"])
  call test_fixture_init(fx, "io_roundtrip")
  G => fx%G ; nk = fx%GV%ke
  sc = fx%US%m_to_L ; sc_in = fx%US%L_to_m
  rh = crange(G, CENTER) ; ru = crange(G, EAST_FACE) ; rv = crange(G, NORTH_FACE) ; rq = crange(G, CORNER)
  off = [0.0, 64.0] ; tst = [1.0, 2.5]

  vars(1) = var_desc("h2d", units="m", longname="A tracer-point field", hor_grid='h', z_grid='1')
  vars(2) = var_desc("u2d", units="m s-1", longname="A u-point field", hor_grid='u', z_grid='1')
  vars(3) = var_desc("v2d", units="m s-1", longname="A v-point field", hor_grid='v', z_grid='1')
  vars(4) = var_desc("q2d", units="s-1", longname="A corner field", hor_grid='q', z_grid='1')
  vars(5) = var_desc("h3d", units="kg m-3", longname="A layer field", hor_grid='h', z_grid='L')
  vars(6) = var_desc("w3d", units="m", longname="An interface field", hor_grid='h', z_grid='i')
  vars(7) = var_desc("prof", units="K", longname="A profile", hor_grid='1', z_grid='L')
  vars(8) = var_desc("s0d", units="W", longname="A scalar", hor_grid='1', z_grid='1')

  allocate(h2(G%isd:G%ied, G%jsd:G%jed), u2(G%IsdB:G%IedB, G%jsd:G%jed))
  allocate(v2(G%isd:G%ied, G%JsdB:G%JedB), q2(G%IsdB:G%IedB, G%JsdB:G%JedB))
  allocate(h3(G%isd:G%ied, G%jsd:G%jed, nk), w3(G%isd:G%ied, G%jsd:G%jed, nk+1), prof(nk))

  call make_file(file, fn, vars, flds, fx)
  do t=1,2
    call fill2(h2, off(t), sc) ; call fill2(u2, off(t) + 1.0, sc) ; call fill2(v2, off(t) + 2.0, sc)
    call fill2(q2, off(t) + 3.0, sc) ; call fill3(h3, off(t) + 4.0, sc) ; call fill3(w3, off(t) + 5.0, sc)
    do k=1,nk ; prof(k) = sc * (0.25*real(k) + off(t)) ; enddo
    s0 = sc * (7.0 + off(t))
    call MOM_write_field(file, flds(1), G%Domain, h2, tst(t), unscale=sc_in)
    call MOM_write_field(file, flds(2), G%Domain, u2, tst(t), unscale=sc_in)
    call MOM_write_field(file, flds(3), G%Domain, v2, tst(t), unscale=sc_in)
    call MOM_write_field(file, flds(4), G%Domain, q2, tst(t), unscale=sc_in)
    call MOM_write_field(file, flds(5), G%Domain, h3, tst(t), unscale=sc_in)
    call MOM_write_field(file, flds(6), G%Domain, w3, tst(t), unscale=sc_in)
    call MOM_write_field(file, flds(7), prof, tst(t), unscale=sc_in)
    call MOM_write_field(file, flds(8), s0, tst(t), unscale=sc_in)
  enddo
  call file%close()
  call check(error, file_exists(fn), .true., more="the file that was written exists")

  ! The contents of the file, in MKS units, as the netCDF library sees them
  call check_var(error, fn, "h2d", [4, 3, 2], [flat2(rh, off(1)), flat2(rh, off(2))])
  call check_var(error, fn, "u2d", [5, 3, 2], [flat2(ru, off(1)+1.0), flat2(ru, off(2)+1.0)])
  call check_var(error, fn, "v2d", [4, 4, 2], [flat2(rv, off(1)+2.0), flat2(rv, off(2)+2.0)])
  call check_var(error, fn, "q2d", [5, 4, 2], [flat2(rq, off(1)+3.0), flat2(rq, off(2)+3.0)])
  call check_var(error, fn, "h3d", [4, 3, nk, 2], [flat3(rh, nk, off(1)+4.0), flat3(rh, nk, off(2)+4.0)])
  call check_var(error, fn, "w3d", [4, 3, nk+1, 2], [flat3(rh, nk+1, off(1)+5.0), flat3(rh, nk+1, off(2)+5.0)])
  allocate(expect(2*nk))
  do t=1,2 ; do k=1,nk ; expect((t-1)*nk + k) = 0.25*real(k) + off(t) ; enddo ; enddo
  call check_var(error, fn, "prof", [nk, 2], expect)
  call check_var(error, fn, "s0d", [2], [7.0 + off(1), 7.0 + off(2)])

  ! The coordinates of the axes
  call check_var(error, fn, "Time", [2], tst)
  call check_var(error, fn, "lath", [3], G%gridLatT(G%jsg:G%jeg))
  call check_var(error, fn, "lonh", [4], G%gridLonT(G%isg:G%ieg))
  call check_var(error, fn, "latq", [4], G%gridLatB(G%JsgB:G%JegB))
  call check_var(error, fn, "lonq", [5], G%gridLonB(G%IsgB:G%IegB))
  call check_var(error, fn, "Layer", [nk], fx%GV%sLayer(1:nk))
  call check_var(error, fn, "Interface", [nk+1], fx%GV%sInterface(1:nk+1))

  ! Metadata of variables and axes
  call check_att(error, fn, "long_name", "A u-point field", varname="u2d")
  call check_att(error, fn, "units", "kg m-3", varname="h3d")
  call check_att(error, fn, "units", "days", varname="Time")
  call check_att(error, fn, "cartesian_axis", "T", varname="Time")
  call check_att(error, fn, "cartesian_axis", "X", varname="lonq")
  call check_att(error, fn, "cartesian_axis", "Y", varname="lath")
  call check_att(error, fn, "cartesian_axis", "Z", varname="Layer")
  call verify_variable_units(fn, "u2d", "m s-1", msg, bad)
  call check(error, bad, .false., more="units of u2d")
  call verify_variable_units(fn, "u2d", "m", msg, bad)
  call check(error, bad, .true., more="wrong units of u2d are reported")

  ! Sizes and time levels
  call get_var_sizes(fn, "h3d", nd, sz, dim_names=dn)
  call check(error, nd, 4, more="dimensions of a 3-d field with time")
  call check_int_array(error, sz(1:4), [4, 3, nk, 2], more="sizes of a 3-d field with time")
  call check(error, trim(dn(1))//" "//trim(dn(2))//" "//trim(dn(3))//" "//trim(dn(4)), "lonh lath Layer Time", &
             more="dimension names of a 3-d field")
  call field_size(fn, "u2d", sz(1:4), ndims=nd)
  call check(error, nd, 3, more="field_size dimensions of u2d")
  call check_int_array(error, sz(1:3), [5, 3, 2], more="field_size of u2d")
  call check(error, num_timelevels(fn, "h2d"), 2, more="time levels of h2d")
  call check(error, num_timelevels(fn, "s0d"), 2, more="time levels of the scalar")
  call check(error, num_timelevels(fn, "h3d", min_dims=4), 2, more="time levels of h3d")
  call check(error, field_exists(fn, "h2d", MOM_Domain=G%Domain), .true., more="h2d exists in the file")
  call check(error, field_exists(fn, "q2dd", MOM_Domain=G%Domain), .false., &
             more="a field that is not written does not exist")

  ! Axes of a variable, as they are returned for reading
  call get_var_axes_info(fn, "h3d", ai)
  call check(error, trim(ai(1)%name)//" "//trim(ai(2)%name)//" "//trim(ai(3)%name), "lonh lath Layer", &
             more="axis names from get_var_axes_info")
  call check_int_array(error, [ai(1)%ax_size, ai(2)%ax_size, ai(3)%ax_size], [4, 3, nk], &
                       more="axis sizes from get_var_axes_info")
  call check_real_array(error, ai(3)%ax_data, fx%GV%sLayer(1:nk), more="layer coordinate from get_var_axes_info")
  call check_real_array(error, ai(1)%ax_data, G%gridLonT(G%isg:G%ieg), more="longitudes from get_var_axes_info")

  ! Read back, at each time level, in internal units
  allocate(a2, mold=h2) ; allocate(a3, mold=h3)
  do t=1,2
    a2(:,:) = 0.0
    call MOM_read_data(fn, "h2d", a2, G%Domain, timelevel=t, scale=sc)
    call check(error, nbad2(a2, rh, off(t), sc), 0, more="h2d read back at a time level, bitwise")
  enddo
  deallocate(a2) ; allocate(a2(G%IsdB:G%IedB, G%jsd:G%jed)) ; a2(:,:) = 0.0
  call MOM_read_data(fn, "u2d", a2, G%Domain, timelevel=2, position=EAST_FACE, scale=sc)
  call check(error, nbad2(a2, ru, off(2)+1.0, sc), 0, more="u2d read back at u-points, bitwise")
  deallocate(a2) ; allocate(a2(G%isd:G%ied, G%JsdB:G%JedB)) ; a2(:,:) = 0.0
  call MOM_read_data(fn, "v2d", a2, G%Domain, timelevel=1, position=NORTH_FACE, scale=sc)
  call check(error, nbad2(a2, rv, off(1)+2.0, sc), 0, more="v2d read back at v-points, bitwise")
  deallocate(a2) ; allocate(a2(G%IsdB:G%IedB, G%JsdB:G%JedB)) ; a2(:,:) = 0.0
  call MOM_read_data(fn, "q2d", a2, G%Domain, timelevel=2, position=CORNER, scale=sc)
  call check(error, nbad2(a2, rq, off(2)+3.0, sc), 0, more="q2d read back at corners, bitwise")
  a3(:,:,:) = 0.0
  call MOM_read_data(fn, "h3d", a3, G%Domain, timelevel=2, scale=sc)
  call check(error, nbad3(a3, rh, off(2)+4.0, sc), 0, more="h3d read back, bitwise")
  call MOM_read_data(fn, "h3d", a3, G%Domain, timelevel=1, scale=2.0)
  call check(error, nbad3(a3, rh, off(1)+4.0, 2.0), 0, more="h3d read back with a scale of 2")
  deallocate(a3) ; allocate(a3(G%isd:G%ied, G%jsd:G%jed, nk+1)) ; a3(:,:,:) = 0.0
  call MOM_read_data(fn, "w3d", a3, G%Domain, timelevel=1, scale=sc)
  call check(error, nbad3(a3, rh, off(1)+5.0, sc), 0, more="w3d read back on interfaces, bitwise")

  allocate(tmp(nk)) ; tmp(:) = 0.0
  call MOM_read_data(fn, "prof", tmp, timelevel=2, scale=sc)
  do k=1,nk ; expect(k) = sc * (0.25*real(k) + off(2)) ; enddo
  call check_real_array(error, tmp, expect(1:nk), more="profile at the second time level, bitwise")
  x0 = 0.0
  call MOM_read_data(fn, "s0d", x0, timelevel=2, scale=sc)
  call check_real(error, x0, sc*(7.0 + off(2)), more="scalar at the second time level", thr=0.0)

  ! The raw readers see the file in MKS units and in the order of the file
  allocate(b2(4,3)) ; b2(:,:) = 0.0
  call read_variable(fn, "h2d", b2, start=[1,1,2], nread=[4,3,1])
  call check_real_array(error, reshape(b2, [12]), flat2(rh, off(2)), &
             more="h2d at the second time level with read_variable")
  call read_variable(fn, "Layer", tmp)
  call check_real_array(error, tmp, fx%GV%sLayer(1:nk), more="layer axis with read_variable")
  call test_fixture_end(fx)
  call remove_files([character(len=40) :: "io_roundtrip.nc"])
end subroutine test_infra_roundtrip

!> Test the scaling that is applied when writing, the conversion factor of the variable, fill values and signed zeros
subroutine test_scaling(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(ocean_grid_type), pointer :: G => NULL()
  type(MOM_infra_file) :: file
  type(vardesc) :: vars(6)
  type(MOM_field) :: flds(6)
  real, allocatable :: a(:,:), b(:,:), c(:,:), prof(:), got(:,:)
  real, allocatable :: want(:), vals(:)
  integer, allocatable :: dims(:)
  real :: s0, z
  character(len=*), parameter :: fn = "io_scaling.nc"
  integer :: rh(4), i, j, nk, nneg

  call remove_files([character(len=40) :: "io_scaling.nc"])
  call test_fixture_init(fx, "io_scaling")
  G => fx%G ; nk = fx%GV%ke ; rh = crange(G, CENTER)
  vars(1) = var_desc("conv2d", hor_grid='h', z_grid='1', conversion=2.0)
  vars(2) = var_desc("both2d", hor_grid='h', z_grid='1')
  vars(3) = var_desc("zeros", hor_grid='h', z_grid='1')
  vars(4) = var_desc("negzeros", hor_grid='h', z_grid='1')
  vars(5) = var_desc("prof", hor_grid='1', z_grid='L')
  vars(6) = var_desc("s0d", hor_grid='1', z_grid='1')
  allocate(a(G%isd:G%ied, G%jsd:G%jed), b(G%isd:G%ied, G%jsd:G%jed), c(G%isd:G%ied, G%jsd:G%jed), prof(nk))
  call fill2(a, 0.0, 1.0)

  call make_file(file, fn, vars, flds, fx)
  ! A variable with a conversion factor of 2 and a scale of 4 in the call is multiplied by 8 in all
  b(:,:) = a(:,:)
  call MOM_write_field(file, flds(1), G%Domain, b, 1.0, scale=4.0)
  ! When both are given, unscale takes precedence over scale
  b(:,:) = a(:,:)
  call MOM_write_field(file, flds(2), G%Domain, b, 1.0, scale=2.0, unscale=0.5)
  ! Negative zeros are only converted to plain zeros when asked for
  c(:,:) = 0.0 ; c(G%isc,G%jsc) = sign(0.0, -1.0) ; c(G%iec,G%jec) = 3.0 ; c(G%isc+1,G%jsc) = sign(0.0, -1.0)
  call check(error, is_neg_zero(c(G%isc,G%jsc)), .true., more="the array that is written has a negative zero")
  b(:,:) = c(:,:)
  call MOM_write_field(file, flds(3), G%Domain, b, 1.0, zero_zeros=.true.)
  b(:,:) = c(:,:)
  call MOM_write_field(file, flds(4), G%Domain, b, 1.0)
  ! The scale of a profile and a scalar leaves the fill value unscaled, and a profile can also drop negative zeros
  prof(:) = 0.5*real([(i, i=1,nk)]) ; prof(3) = -999.0 ; prof(nk) = sign(0.0, -1.0)
  call MOM_write_field(file, flds(5), prof, 1.0, scale=8.0, fill_value=-999.0, zero_zeros=.true.)
  s0 = -999.0
  call MOM_write_field(file, flds(6), s0, 1.0, scale=8.0, fill_value=-999.0)
  call file%close()

  call check_var(error, fn, "conv2d", [4, 3, 1], 8.0 * flat2(rh, 0.0))
  call check_var(error, fn, "both2d", [4, 3, 1], 0.5 * flat2(rh, 0.0))
  want = 0.0 * flat2(rh, 0.0) ; want(12) = 3.0
  call check_var(error, fn, "zeros", [4, 3, 1], want)
  call read_raw(fn, "zeros", vals, dims)
  nneg = count([(is_neg_zero(vals(i)), i=1,size(vals))])
  call check(error, nneg, 0, more="number of negative zeros in the field written with zero_zeros")
  call read_raw(fn, "negzeros", vals, dims)
  nneg = count([(is_neg_zero(vals(i)), i=1,size(vals))])
  call check(error, nneg, 2, more="negative zeros are kept when zero_zeros is not given")
  deallocate(want) ; allocate(want(nk)) ; want(:) = 8.0 * 0.5 * real([(i, i=1,nk)]) ; want(3) = -999.0 ; want(nk) = 0.0
  call check_var(error, fn, "prof", [nk, 1], want)
  call read_raw(fn, "prof", vals, dims)
  call check(error, is_neg_zero(vals(nk)), .false., more="the last element of the profile is a plain zero")
  call check_var(error, fn, "s0d", [1], [-999.0])

  ! Reading with a scale gives the scaled values, and unscaling by the inverse restores the written field
  allocate(got, mold=a)
  got(:,:) = 0.0
  call MOM_read_data(fn, "conv2d", got, G%Domain, timelevel=1, scale=0.125)
  call check(error, nbad2(got, rh, 0.0, 1.0), 0, more="field written with scale 4 and conversion 2 is restored by 1/8")
  got(:,:) = 0.0
  call MOM_read_data(fn, "both2d", got, G%Domain, timelevel=1, scale=2.0)
  call check(error, nbad2(got, rh, 0.0, 1.0), 0, more="field written with unscale 0.5 is restored by 2")
  call test_fixture_end(fx)
  call remove_files([character(len=40) :: "io_scaling.nc"])
end subroutine test_scaling

!> Test 4-d fields, extra axes, global attributes, the units of the time axis and periodic axes
subroutine test_extra_axes(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(ocean_grid_type), pointer :: G => NULL()
  type(MOM_infra_file) :: file
  type(vardesc) :: vars(3), tvar(1)
  type(MOM_field) :: flds(3), tfld(1)
  type(axis_info) :: ex(2)
  type(attribute_info) :: atts(2)
  real, allocatable :: a4(:,:,:,:), b3(:,:,:), g4(:,:,:,:), g3(:,:,:), expect(:)
  real :: units(6)
  character(len=12) :: unames(6)
  character(len=*), parameter :: fn = "io_extra.nc"
  character(len=64) :: dn(5)
  integer :: rh(4), nk, m, i, j, k, nd, sz(8), nbad

  call remove_files([character(len=40) :: "io_extra.nc", "io_extra_time.nc"])
  call test_fixture_init(fx, "io_extra")
  tvar(1) = var_desc("tf2d", hor_grid='h', z_grid='1')
  G => fx%G ; nk = fx%GV%ke ; rh = crange(G, CENTER)
  call set_axis_info(ex(1), "tracer", ax_size=2, units="1", longname="Tracer index")
  call set_axis_info(ex(2), "band", ax_data=[0.5, 1.5, 2.5], units="um", longname="Wavelength band", cartesian="N")
  call set_attribute_info(atts(1), "title", "Extra axes")
  call set_attribute_info(atts(2), "source", "MOM_io_tests")
  vars(1) = var_desc("t4d", hor_grid='h', z_grid='L', dim_names=[character(len=32) :: "", "", "", "tracer"])
  vars(2) = var_desc("b3d", hor_grid='h', dim_names=[character(len=32) :: "", "", "band"], units="W m-2")
  vars(3) = var_desc("per2d", hor_grid='h', z_grid='1', t_grid='p4')

  allocate(a4(G%isd:G%ied, G%jsd:G%jed, nk, 2), b3(G%isd:G%ied, G%jsd:G%jed, 3))
  do m=1,2 ; do k=1,nk ; do j=G%jsd,G%jed ; do i=G%isd,G%ied
    a4(i,j,k,m) = fv(i, j, k, 16.0*real(m))
  enddo ; enddo ; enddo ; enddo
  do k=1,3 ; do j=G%jsd,G%jed ; do i=G%isd,G%ied
    b3(i,j,k) = fv(i, j, k, 100.0)
  enddo ; enddo ; enddo

  call make_file(file, fn, vars, flds, fx, extra_axes=ex, global_atts=atts)
  call MOM_write_field(file, flds(1), G%Domain, a4, 3.0)
  call MOM_write_field(file, flds(2), G%Domain, b3, 3.0)
  call file%close()
  call delete_axis_info(ex) ; call delete_attribute_info(atts)

  allocate(expect(0))
  do m=1,2 ; expect = [expect, flat3(rh, nk, 16.0*real(m))] ; enddo
  call check_var(error, fn, "t4d", [4, 3, nk, 2, 1], expect)
  call check_var(error, fn, "b3d", [4, 3, 3, 1], flat3(rh, 3, 100.0))
  call check_var(error, fn, "tracer", [2], [1.0, 2.0])
  call check_var(error, fn, "band", [3], [0.5, 1.5, 2.5])
  call check_var(error, fn, "Period", [4], [1.0, 2.0, 3.0, 4.0])
  call check_att(error, fn, "title", "Extra axes")
  call check_att(error, fn, "source", "MOM_io_tests")
  call check_att(error, fn, "long_name", "Tracer index", varname="tracer")
  call check_att(error, fn, "units", "um", varname="band")
  call check_att(error, fn, "units", "W m-2", varname="b3d")
  call get_var_sizes(fn, "t4d", nd, sz, dim_names=dn)
  call check(error, nd, 5, more="dimensions of a 4-d field with time")
  call check(error, trim(dn(3))//" "//trim(dn(4))//" "//trim(dn(5)), "Layer tracer Time", &
             more="dimension names of the 4-d field")
  call get_var_sizes(fn, "per2d", nd, sz)
  call check(error, nd, 3, more="dimensions of a field on a periodic axis")
  call check_int_array(error, sz(1:3), [4, 3, 4], more="sizes of a field on a periodic axis")

  ! Read the fields back, one with a 4-d reader
  allocate(g4, mold=a4) ; g4(:,:,:,:) = 0.0
  call MOM_read_data(fn, "t4d", g4, G%Domain, timelevel=1)
  nbad = 0
  do m=1,2 ; do k=1,nk ; do j=G%jsc,G%jec ; do i=G%isc,G%iec
    if (g4(i,j,k,m) /= a4(i,j,k,m)) nbad = nbad + 1
  enddo ; enddo ; enddo ; enddo
  call check(error, nbad, 0, more="4-d field read back, bitwise")
  allocate(g3, mold=b3) ; g3(:,:,:) = 0.0
  call MOM_read_data(fn, "b3d", g3, G%Domain, timelevel=1, scale=2.0)
  call check(error, nbad3(g3, rh, 100.0, 2.0), 0, more="3-d field on a band axis read back with a scale of 2")

  ! The units of the time axis follow from the length of its unit of time
  units = [1.0, 3600.0, 86400.0, 3.1536e7, 600.0, -1.0]
  unames = [character(len=12) :: "seconds", "hours", "days", "years", "6.00E+02 s", "days"]
  do m=1,6
    call make_file(file, "io_extra_time.nc", tvar, tfld, fx, timeunit=units(m))
    call file%close()
    call check_att(error, "io_extra_time.nc", "units", trim(unames(m)), varname="Time")
  enddo
  call test_fixture_end(fx)
  call remove_files([character(len=40) :: "io_extra.nc", "io_extra_time.nc"])
end subroutine test_extra_axes

!> Test reopening a file to add a time level, and creating one that does not exist.  Reopening an existing file
!! is only done here with the native netCDF file type, as the file type of the infrastructure needs a domain to open
!! a file, which reopen_MOM_file does not give it, so that it stops with a fatal error.
subroutine test_reopen(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(ocean_grid_type), pointer :: G => NULL()
  type(MOM_infra_file) :: file
  type(MOM_netcdf_file) :: nc
  type(vardesc) :: vars(2)
  type(MOM_field) :: flds(2)
  real, allocatable :: h2(:,:), got(:,:), c2(:,:)
  character(len=*), parameter :: fn = "io_reopen.nc"
  integer :: rh(4), nv, nt, i, j
  real :: sc, s0

  call remove_files([character(len=40) :: "io_reopen.nc", "io_reopen_new.nc"])
  call test_fixture_init(fx, "io_reopen")
  G => fx%G ; rh = crange(G, CENTER) ; sc = fx%US%m_to_L
  vars(1) = var_desc("h2d", units="m", hor_grid='h', z_grid='1')
  vars(2) = var_desc("s0d", units="W", hor_grid='1', z_grid='1')
  allocate(h2(G%isd:G%ied, G%jsd:G%jed))

  ! A file that does not exist is created
  call check(error, file_exists("io_reopen_new.nc"), .false., more="the file does not exist before it is reopened")
  call reopen_MOM_file(file, "io_reopen_new.nc", vars, 2, flds, G=G, GV=fx%GV)
  call fill2(h2, 0.0, sc) ; s0 = sc * 3.0
  call MOM_write_field(file, flds(1), G%Domain, h2, 1.0, unscale=fx%US%L_to_m)
  call MOM_write_field(file, flds(2), s0, 1.0, unscale=fx%US%L_to_m)
  call file%close()
  call check(error, file_exists("io_reopen_new.nc"), .true., more="reopening a file that does not exist creates it")
  call check(error, num_timelevels("io_reopen_new.nc", "h2d"), 1, more="time levels of the file that is created")
  call check_var(error, "io_reopen_new.nc", "h2d", [4, 3, 1], flat2(rh, 0.0))

  ! An existing file written with the native netCDF type gets a second time level
  allocate(c2(4,3))
  do j=1,3 ; do i=1,4 ; c2(i,j) = fv(rh(1)+i-1, rh(3)+j-1, 0, 0.0) ; enddo ; enddo
  call create_MOM_file(nc, fn, vars, 2, flds, G=G, GV=fx%GV)
  call nc%write_field(flds(1), G%Domain, c2, tstamp=1.0)
  call nc%write_field(flds(2), 3.0, tstamp=1.0)
  call nc%close()
  do j=1,3 ; do i=1,4 ; c2(i,j) = fv(rh(1)+i-1, rh(3)+j-1, 0, 64.0) ; enddo ; enddo
  call reopen_MOM_file(nc, fn, vars, 2, flds, G=G, GV=fx%GV)
  call check(error, nc%file_is_open(), .true., more="the existing file is open after reopening")
  call nc%get_file_info(nvar=nv, ntime=nt)
  call check(error, nv, 2, more="variables in the reopened file")
  call check(error, nt, 1, more="time levels in the reopened file before writing")
  call nc%write_field(flds(1), G%Domain, c2, tstamp=2.0)
  call nc%write_field(flds(2), 67.0, tstamp=2.0)
  call nc%close()

  call check(error, num_timelevels(fn, "h2d"), 2, more="time levels after appending")
  call check_var(error, fn, "h2d", [4, 3, 2], [flat2(rh, 0.0), flat2(rh, 64.0)])
  call check_var(error, fn, "s0d", [2], [3.0, 67.0])
  call check_var(error, fn, "Time", [2], [1.0, 2.0])
  allocate(got, mold=h2) ; got(:,:) = 0.0
  call MOM_read_data(fn, "h2d", got, G%Domain, timelevel=2, scale=sc)
  call check(error, nbad2(got, rh, 64.0, sc), 0, more="the appended time level reads back, bitwise")
  call MOM_read_data(fn, "h2d", got, G%Domain, timelevel=1, scale=sc)
  call check(error, nbad2(got, rh, 0.0, sc), 0, more="the first time level is intact after appending")
  call test_fixture_end(fx)
  call remove_files([character(len=40) :: "io_reopen.nc", "io_reopen_new.nc"])
end subroutine test_reopen

!> Test the legacy file and field types, which are still in use by other components
subroutine test_legacy(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(ocean_grid_type), pointer :: G => NULL()
  type(file_type) :: ft
  type(fieldtype) :: lf(3), lg(3)
  type(vardesc) :: vars(3)
  real, allocatable :: h2(:,:), h3(:,:,:), prof(:), got(:,:), g3(:,:,:), times(:)
  character(len=*), parameter :: fn = "io_legacy.nc"
  integer :: rh(4), nk, nv, nt, k
  real :: sc

  call remove_files([character(len=40) :: "io_legacy.nc", "io_legacy2.nc"])
  call test_fixture_init(fx, "io_legacy")
  G => fx%G ; nk = fx%GV%ke ; rh = crange(G, CENTER) ; sc = fx%US%m_to_L
  vars(1) = var_desc("h2d", units="m", hor_grid='h', z_grid='1')
  vars(2) = var_desc("h3d", units="m", hor_grid='h', z_grid='L')
  vars(3) = var_desc("prof", units="K", hor_grid='1', z_grid='L')
  allocate(h2(G%isd:G%ied, G%jsd:G%jed), h3(G%isd:G%ied, G%jsd:G%jed, nk), prof(nk))
  call fill2(h2, 0.0, sc) ; call fill3(h3, 8.0, sc)
  do k=1,nk ; prof(k) = sc * 0.25 * real(k) ; enddo

  call create_file(ft, fn, vars, 3, lf, G=G, GV=fx%GV)
  call MOM_write_field(ft, lf(1), G%Domain, h2, 1.0, unscale=fx%US%L_to_m)
  call MOM_write_field(ft, lf(2), G%Domain, h3, 1.0, unscale=fx%US%L_to_m)
  call MOM_write_field(ft, lf(3), prof, 1.0, unscale=fx%US%L_to_m)
  call close_file(ft)

  call check_var(error, fn, "h2d", [4, 3, 1], flat2(rh, 0.0))
  call check_var(error, fn, "h3d", [4, 3, nk, 1], flat3(rh, nk, 8.0))
  call check_var(error, fn, "prof", [nk, 1], 0.25*real([(k, k=1,nk)]))
  call fill2(h2, 2.0, sc) ; call fill3(h3, 10.0, sc)

  ! A second file is written with the scale argument of the legacy writes, and a time that is not 1
  call create_file(ft, "io_legacy2.nc", vars, 3, lg, G=G, GV=fx%GV)
  call MOM_write_field(ft, lg(1), G%Domain, h2, 2.0, scale=fx%US%L_to_m)
  call MOM_write_field(ft, lg(2), G%Domain, h3, 2.0, scale=fx%US%L_to_m, zero_zeros=.true.)
  call MOM_write_field(ft, lg(3), prof, 2.0, scale=fx%US%L_to_m)
  call close_file(ft)
  call check_var(error, "io_legacy2.nc", "h2d", [4, 3, 1], flat2(rh, 2.0))
  call check_var(error, "io_legacy2.nc", "h3d", [4, 3, nk, 1], flat3(rh, nk, 10.0))
  call check_var(error, "io_legacy2.nc", "Time", [1], [2.0])

  ! The file is described with the legacy interface
  call open_file(ft, fn, READONLY_FILE, MOM_domain=G%Domain)
  call get_file_info(ft, nvar=nv, ntime=nt)
  call get_file_times(ft, times, nt)
  call close_file(ft)
  call check(error, nt, 1, more="time levels of the legacy file")
  call check(error, nv, 7, more="variables of the legacy file, which include its 4 axes")
  call check_real_array(error, times, [1.0], more="times of the legacy file")
  allocate(got, mold=h2) ; got(:,:) = 0.0
  call MOM_read_data(fn, "h2d", got, G%Domain, timelevel=1, scale=sc)
  call fill2(h2, 0.0, sc)
  call check(error, nbad2(got, rh, 0.0, sc), 0, more="legacy file read back, bitwise")
  allocate(g3, mold=h3) ; g3(:,:,:) = 0.0
  call MOM_read_data(fn, "h3d", g3, G%Domain, timelevel=1, scale=sc)
  call check(error, nbad3(g3, rh, 8.0, sc), 0, more="legacy 3-d field read back, bitwise")
  call test_fixture_end(fx)
  call remove_files([character(len=40) :: "io_legacy.nc", "io_legacy2.nc"])
end subroutine test_legacy

!> Test files written and read with the native netCDF interface
subroutine test_netcdf_file(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(ocean_grid_type), pointer :: G => NULL()
  type(MOM_netcdf_file) :: nc
  type(vardesc) :: vars(5)
  type(MOM_field) :: flds(5), rf(8)
  real, allocatable :: h2(:,:), h3(:,:,:), prof(:), got(:,:), c2(:,:), expect(:)
  real :: s0
  character(len=*), parameter :: fn = "io_nc.nc"
  integer :: rh(4), nk, nv, nt, nd, k, i, j

  call remove_files([character(len=40) :: "io_nc.nc"])
  call test_fixture_init(fx, "io_nc")
  G => fx%G ; nk = fx%GV%ke ; rh = crange(G, CENTER)
  vars(1) = var_desc("h2d", units="m", hor_grid='h', z_grid='1', conversion=2.0)
  vars(2) = var_desc("fixed2d", units="m", hor_grid='h', z_grid='1', fixed=.true.)
  vars(3) = var_desc("h3d", units="m", hor_grid='h', z_grid='L')
  vars(4) = var_desc("prof", units="K", hor_grid='1', z_grid='L', conversion=4.0)
  vars(5) = var_desc("s0d", units="W", hor_grid='1', z_grid='1')
  allocate(h2(4,3), h3(4,3,nk), prof(nk), c2(4,3))
  do j=1,3 ; do i=1,4
    h2(i,j) = fv(rh(1)+i-1, rh(3)+j-1, 0, 0.0) ; c2(i,j) = fv(rh(1)+i-1, rh(3)+j-1, 0, 32.0)
  enddo ; enddo
  do k=1,nk ; do j=1,3 ; do i=1,4 ; h3(i,j,k) = fv(rh(1)+i-1, rh(3)+j-1, k, 8.0) ; enddo ; enddo ; enddo
  do k=1,nk ; prof(k) = 0.25*real(k) ; enddo
  s0 = 5.5

  call create_MOM_file(nc, fn, vars, 5, flds, G=G, GV=fx%GV)
  call check(error, nc%file_is_open(), .true., more="the native netCDF file is open")
  call nc%write_field(flds(1), G%Domain, h2, tstamp=1.0)
  call nc%write_field(flds(2), G%Domain, c2)
  call nc%write_field(flds(3), G%Domain, h3, tstamp=1.0)
  call nc%write_field(flds(4), prof, tstamp=1.0)
  call nc%write_field(flds(5), s0, tstamp=1.0)
  call nc%flush()
  call nc%close()
  call check(error, nc%file_is_open(), .false., more="the native netCDF file is closed")

  ! The field conversion factor is applied by the file type
  call check_var(error, fn, "h2d", [4, 3, 1], 2.0 * flat2(rh, 0.0))
  call check_var(error, fn, "fixed2d", [4, 3], flat2(rh, 32.0))
  call check_var(error, fn, "h3d", [4, 3, nk, 1], flat3(rh, nk, 8.0))
  allocate(expect(nk)) ; expect(:) = 4.0 * 0.25 * real([(k, k=1,nk)])
  call check_var(error, fn, "prof", [nk, 1], expect)
  call check_var(error, fn, "s0d", [1], [5.5])
  call check_var(error, fn, "Time", [1], [1.0])
  call check_var(error, fn, "Layer", [nk], fx%GV%sLayer(1:nk))
  call check_var(error, fn, "lath", [3], G%gridLatT(G%jsg:G%jeg))
  call check_att(error, fn, "units", "m", varname="h3d")

  ! It is described and read with the native netCDF file type
  call nc%open(fn, READONLY_FILE, MOM_domain=G%Domain)
  call nc%get_file_info(ndim=nd, nvar=nv, ntime=nt)
  call check(error, nt, 1, more="time levels of the native netCDF file")
  call check(error, nv, 5, more="variables of the native netCDF file, which do not include the axes")
  call nc%get_file_fields(rf(1:nv))
  call check(error, trim(rf(1)%label), "h2d", more="label of the first field of the native netCDF file")
  call nc%close()

  allocate(got(G%isd:G%ied, G%jsd:G%jed)) ; got(:,:) = -1.0
  call read_netCDF_data(fn, "fixed2d", got, G%Domain)
  call check(error, nbad2(got, rh, 32.0, 1.0), 0, more="a field read with read_netCDF_data on the data domain, bitwise")
  call check_real(error, got(G%isd,G%jsd), -1.0, more="halo points are not changed by read_netCDF_data", thr=0.0)
  call read_netCDF_data(fn, "fixed2d", got, G%Domain, rescale=0.5)
  call check(error, nbad2(got, rh, 32.0, 0.5), 0, more="a field read with read_netCDF_data and a rescale of 0.5")
  c2(:,:) = 0.0
  call read_netCDF_data(fn, "fixed2d", c2, G%Domain)
  call check_real_array(error, reshape(c2, [12]), flat2(rh, 32.0), more="a field read on the compute domain")
  call test_fixture_end(fx)
  call remove_files([character(len=40) :: "io_nc.nc"])
end subroutine test_netcdf_file

!> Test reading pairs of vector components on each of the grid staggerings
subroutine test_vectors(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(ocean_grid_type), pointer :: G => NULL()
  type(MOM_infra_file) :: file
  type(vardesc) :: vars(8)
  type(MOM_field) :: flds(8)
  real, allocatable :: ua(:,:), va(:,:), ub(:,:), vb(:,:), uc(:,:), vc(:,:), u3(:,:,:), v3(:,:,:)
  real, allocatable :: ru2(:,:), rv2(:,:), ru3(:,:,:), rv3(:,:,:)
  character(len=*), parameter :: fn = "io_vectors.nc"
  integer :: rh(4), ru(4), rv(4), rq(4), nk
  real :: sc

  call remove_files([character(len=40) :: "io_vectors.nc"])
  call test_fixture_init(fx, "io_vectors")
  G => fx%G ; nk = fx%GV%ke ; sc = fx%US%m_to_L
  rh = crange(G, CENTER) ; ru = crange(G, EAST_FACE) ; rv = crange(G, NORTH_FACE) ; rq = crange(G, CORNER)
  vars(1) = var_desc("ua", hor_grid='h', z_grid='1') ; vars(2) = var_desc("va", hor_grid='h', z_grid='1')
  vars(3) = var_desc("ub", hor_grid='q', z_grid='1') ; vars(4) = var_desc("vb", hor_grid='q', z_grid='1')
  vars(5) = var_desc("uc", hor_grid='u', z_grid='1') ; vars(6) = var_desc("vc", hor_grid='v', z_grid='1')
  vars(7) = var_desc("u3", hor_grid='u', z_grid='L') ; vars(8) = var_desc("v3", hor_grid='v', z_grid='L')
  allocate(ua(G%isd:G%ied, G%jsd:G%jed)) ; allocate(va, mold=ua)
  allocate(ub(G%IsdB:G%IedB, G%JsdB:G%JedB)) ; allocate(vb, mold=ub)
  allocate(uc(G%IsdB:G%IedB, G%jsd:G%jed), vc(G%isd:G%ied, G%JsdB:G%JedB))
  allocate(u3(G%IsdB:G%IedB, G%jsd:G%jed, nk), v3(G%isd:G%ied, G%JsdB:G%JedB, nk))
  call fill2(ua, 1.0, 1.0) ; call fill2(va, 2.0, 1.0) ; call fill2(ub, 3.0, 1.0) ; call fill2(vb, 4.0, 1.0)
  call fill2(uc, 5.0, 1.0) ; call fill2(vc, 6.0, 1.0) ; call fill3(u3, 7.0, 1.0) ; call fill3(v3, 8.0, 1.0)

  call make_file(file, fn, vars, flds, fx)
  call MOM_write_field(file, flds(1), G%Domain, ua, 1.0) ; call MOM_write_field(file, flds(2), G%Domain, va, 1.0)
  call MOM_write_field(file, flds(3), G%Domain, ub, 1.0) ; call MOM_write_field(file, flds(4), G%Domain, vb, 1.0)
  call MOM_write_field(file, flds(5), G%Domain, uc, 1.0) ; call MOM_write_field(file, flds(6), G%Domain, vc, 1.0)
  call MOM_write_field(file, flds(7), G%Domain, u3, 1.0) ; call MOM_write_field(file, flds(8), G%Domain, v3, 1.0)
  call file%close()

  allocate(ru2, mold=uc) ; allocate(rv2, mold=vc)
  ru2(:,:) = 0.0 ; rv2(:,:) = 0.0
  call MOM_read_vector(fn, "uc", "vc", ru2, rv2, G%Domain, timelevel=1, scale=sc)
  call check(error, nbad2(ru2, ru, 5.0, sc) + nbad2(rv2, rv, 6.0, sc), 0, more="C-grid vector read by default, bitwise")
  ru2(:,:) = 0.0 ; rv2(:,:) = 0.0
  call MOM_read_vector(fn, "uc", "vc", ru2, rv2, G%Domain, timelevel=1, stagger=CGRID_NE, scalar_pair=.true.)
  call check(error, nbad2(ru2, ru, 5.0, 1.0) + nbad2(rv2, rv, 6.0, 1.0), 0, more="C-grid pair of scalars read")
  allocate(ru3, mold=u3) ; allocate(rv3, mold=v3) ; ru3(:,:,:) = 0.0 ; rv3(:,:,:) = 0.0
  call MOM_read_vector(fn, "u3", "v3", ru3, rv3, G%Domain, timelevel=1, scale=sc)
  call check(error, nbad3(ru3, ru, 7.0, sc) + nbad3(rv3, rv, 8.0, sc), 0, more="3-d C-grid vector read, bitwise")
  ru3(:,:,:) = 0.0 ; rv3(:,:,:) = 0.0
  call MOM_read_vector(fn, "u3", "v3", ru3, rv3, G%Domain, timelevel=1, stagger=CGRID_NE, scale=4.0)
  call check(error, nbad3(ru3, ru, 7.0, 4.0) + nbad3(rv3, rv, 8.0, 4.0), 0, &
             more="3-d C-grid vector read with a scale of 4")
  deallocate(ru2, rv2) ; allocate(ru2, mold=ua) ; allocate(rv2, mold=va)
  ru2(:,:) = 0.0 ; rv2(:,:) = 0.0
  call MOM_read_vector(fn, "ua", "va", ru2, rv2, G%Domain, timelevel=1, stagger=AGRID)
  call check(error, nbad2(ru2, rh, 1.0, 1.0) + nbad2(rv2, rh, 2.0, 1.0), 0, more="A-grid vector read")
  deallocate(ru2, rv2) ; allocate(ru2, mold=ub) ; allocate(rv2, mold=vb)
  ru2(:,:) = 0.0 ; rv2(:,:) = 0.0
  call MOM_read_vector(fn, "ub", "vb", ru2, rv2, G%Domain, timelevel=1, stagger=BGRID_NE, scale=2.0)
  call check(error, nbad2(ru2, rq, 3.0, 2.0) + nbad2(rv2, rq, 4.0, 2.0), 0, more="B-grid vector read with a scale of 2")
  call test_fixture_end(fx)
  call remove_files([character(len=40) :: "io_vectors.nc"])
end subroutine test_vectors

!> Test writing and reading with a half turn of the arrays, which keeps the shape of the grid
subroutine test_turns(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(ocean_grid_type), pointer :: G => NULL()
  type(MOM_infra_file) :: file
  type(vardesc) :: vars(2)
  type(MOM_field) :: flds(2)
  real, allocatable :: h2(:,:), h3(:,:,:), got2(:,:), got3(:,:,:), want(:)
  character(len=*), parameter :: fn = "io_turns.nc"
  integer :: rh(4), nk, i, j, k, n

  call remove_files([character(len=40) :: "io_turns.nc"])
  call test_fixture_init(fx, "io_turns")
  G => fx%G ; nk = fx%GV%ke ; rh = crange(G, CENTER)
  vars(1) = var_desc("h2d", hor_grid='h', z_grid='1') ; vars(2) = var_desc("h3d", hor_grid='h', z_grid='L')
  allocate(h2(G%isd:G%ied, G%jsd:G%jed), h3(G%isd:G%ied, G%jsd:G%jed, nk))
  call fill2(h2, 0.0, 1.0) ; call fill3(h3, 8.0, 1.0)
  call make_file(file, fn, vars, flds, fx)
  call MOM_write_field(file, flds(1), G%Domain, h2, 1.0, turns=2)
  call MOM_write_field(file, flds(2), G%Domain, h3, 1.0, turns=2)
  call file%close()

  ! A half turn of the whole array maps the point i to isd + ied - i, and likewise in j and for the layers in k
  allocate(want(12)) ; n = 0
  do j=rh(3),rh(4) ; do i=rh(1),rh(2)
    n = n + 1 ; want(n) = fv(G%isd + G%ied - i, G%jsd + G%jed - j, 0, 0.0)
  enddo ; enddo
  call check_var(error, fn, "h2d", [4, 3, 1], want)
  deallocate(want) ; allocate(want(12*nk)) ; n = 0
  do k=1,nk ; do j=rh(3),rh(4) ; do i=rh(1),rh(2)
    n = n + 1 ; want(n) = fv(G%isd + G%ied - i, G%jsd + G%jed - j, k, 8.0)
  enddo ; enddo ; enddo
  call check_var(error, fn, "h3d", [4, 3, nk, 1], want)

  ! Reading with the same turns restores the array, and reading with none gives the file as it is
  allocate(got2, mold=h2) ; got2(:,:) = 0.0
  call MOM_read_data(fn, "h2d", got2, G%Domain, timelevel=1, turns=2)
  call check(error, nbad2(got2, rh, 0.0, 1.0), 0, more="2-d field read with a half turn restores the written field")
  allocate(got3, mold=h3) ; got3(:,:,:) = 0.0
  call MOM_read_data(fn, "h3d", got3, G%Domain, timelevel=1, turns=2)
  call check(error, nbad3(got3, rh, 8.0, 1.0), 0, more="3-d field read with a half turn restores the written field")
  got2(:,:) = 0.0
  call MOM_read_data(fn, "h2d", got2, G%Domain, timelevel=1)
  call check(error, nbad2(got2, rh, 0.0, 1.0) > 0, .true., more="reading without turns gives the rotated array")
  call check_real(error, got2(G%isc,G%jsc), fv(G%isd+G%ied-G%isc, G%jsd+G%jed-G%jsc, 0, 0.0), &
                  more="first point of the array that is read without turns", thr=0.0)
  call test_fixture_end(fx)
  call remove_files([character(len=40) :: "io_turns.nc"])
end subroutine test_turns

end module MOM_io_tests
