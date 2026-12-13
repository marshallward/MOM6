! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Small netCDF input files for the unit tests of the routines that initialize the model state from files.
!!
!! The files are written with the netCDF library directly, because the tests need control over the axes and over
!! the attributes of the variables (the missing value, the interface values of a depth axis and the sign
!! convention of the depths) that the model's own file routines do not provide.
module MOM_init_test_files

use MOM_error_handler, only : MOM_error, FATAL
use netcdf, only : nf90_create, nf90_def_dim, nf90_def_var, nf90_put_att, nf90_enddef, nf90_put_var, nf90_close
use netcdf, only : nf90_strerror, NF90_CLOBBER, NF90_DOUBLE, NF90_NOERR, NF90_UNLIMITED

implicit none ; private

public :: write_lonlatz_file, write_lonlat_file, write_profile_file

contains

!> Write a file with 3-d variables on a longitude, latitude and depth grid.  The depth axis can have an "edges"
!! attribute that names the interfaces between the cells, and the variables have a missing value.
subroutine write_lonlatz_file(filename, lon, lat, z, names, data, missing, z_edges, positive_up, with_time)
  character(len=*), intent(in) :: filename !< The name of the file to write
  real,             intent(in) :: lon(:)   !< The longitudes of the data [degrees_E]
  real,             intent(in) :: lat(:)   !< The latitudes of the data [degrees_N]
  real,             intent(in) :: z(:)     !< The depths of the levels, positive down unless positive_up is true [m]
  character(len=*), intent(in) :: names(:) !< The names of the variables
  real,             intent(in) :: data(:,:,:,:) !< The values of the variables, indexed by longitude, latitude,
                                           !! level and variable [A]
  real,             intent(in) :: missing  !< The missing value of the variables [A]
  real, optional,   intent(in) :: z_edges(:) !< The depths of the interfaces of the levels, which are named by the
                                           !! "edges" attribute of the depth axis [m]
  logical, optional, intent(in) :: positive_up !< If true, the depth axis is labeled as positive up
  logical, optional, intent(in) :: with_time !< If true, the variables have a time axis with a single record at
                                           !! time 0, as is needed to read them as time-varying fields
  ! Local variables
  integer :: ncid, dim_x, dim_y, dim_z, dim_zi, dim_t ! The file and dimension identifiers
  integer :: var_x, var_y, var_z, var_zi, var_t ! The axis variable identifiers
  logical :: use_time ! True if there is a time axis
  integer :: var_f(size(names)) ! The identifiers of the variables
  integer :: n ! A variable index

  use_time = .false. ; if (present(with_time)) use_time = with_time
  call nc_check(nf90_create(filename, NF90_CLOBBER, ncid))
  call nc_check(nf90_def_dim(ncid, "lon", size(lon), dim_x))
  call nc_check(nf90_def_dim(ncid, "lat", size(lat), dim_y))
  call nc_check(nf90_def_dim(ncid, "z", size(z), dim_z))
  if (use_time) then
    call nc_check(nf90_def_dim(ncid, "Time", NF90_UNLIMITED, dim_t))
    call nc_check(nf90_def_var(ncid, "Time", NF90_DOUBLE, [dim_t], var_t))
    call nc_check(nf90_put_att(ncid, var_t, "cartesian_axis", "T"))
    call nc_check(nf90_put_att(ncid, var_t, "units", "days since 2001-01-01 00:00:00"))
    call nc_check(nf90_put_att(ncid, var_t, "calendar", "gregorian"))
  endif
  call nc_check(nf90_def_var(ncid, "lon", NF90_DOUBLE, [dim_x], var_x))
  call nc_check(nf90_put_att(ncid, var_x, "cartesian_axis", "X"))
  call nc_check(nf90_put_att(ncid, var_x, "units", "degrees_E"))
  call nc_check(nf90_def_var(ncid, "lat", NF90_DOUBLE, [dim_y], var_y))
  call nc_check(nf90_put_att(ncid, var_y, "cartesian_axis", "Y"))
  call nc_check(nf90_put_att(ncid, var_y, "units", "degrees_N"))
  call nc_check(nf90_def_var(ncid, "z", NF90_DOUBLE, [dim_z], var_z))
  call nc_check(nf90_put_att(ncid, var_z, "cartesian_axis", "Z"))
  call nc_check(nf90_put_att(ncid, var_z, "units", "m"))
  if (present(positive_up)) then
    if (positive_up) then
      call nc_check(nf90_put_att(ncid, var_z, "positive", "up"))
    else
      call nc_check(nf90_put_att(ncid, var_z, "positive", "down"))
    endif
  else
    call nc_check(nf90_put_att(ncid, var_z, "positive", "down"))
  endif
  if (present(z_edges)) then
    call nc_check(nf90_def_dim(ncid, "zi", size(z_edges), dim_zi))
    call nc_check(nf90_def_var(ncid, "zi", NF90_DOUBLE, [dim_zi], var_zi))
    call nc_check(nf90_put_att(ncid, var_zi, "units", "m"))
    call nc_check(nf90_put_att(ncid, var_z, "edges", "zi"))
  endif
  do n=1,size(names)
    if (use_time) then
      call nc_check(nf90_def_var(ncid, trim(names(n)), NF90_DOUBLE, [dim_x, dim_y, dim_z, dim_t], var_f(n)))
    else
      call nc_check(nf90_def_var(ncid, trim(names(n)), NF90_DOUBLE, [dim_x, dim_y, dim_z], var_f(n)))
    endif
    call nc_check(nf90_put_att(ncid, var_f(n), "units", "various"))
    call nc_check(nf90_put_att(ncid, var_f(n), "_FillValue", missing))
    call nc_check(nf90_put_att(ncid, var_f(n), "missing_value", missing))
  enddo
  call nc_check(nf90_enddef(ncid))
  call nc_check(nf90_put_var(ncid, var_x, lon))
  call nc_check(nf90_put_var(ncid, var_y, lat))
  call nc_check(nf90_put_var(ncid, var_z, z))
  if (present(z_edges)) call nc_check(nf90_put_var(ncid, var_zi, z_edges))
  if (use_time) call nc_check(nf90_put_var(ncid, var_t, [0.0]))
  do n=1,size(names)
    if (use_time) then
      call nc_check(nf90_put_var(ncid, var_f(n), reshape(data(:,:,:,n), [size(lon), size(lat), size(z), 1])))
    else
      call nc_check(nf90_put_var(ncid, var_f(n), data(:,:,:,n)))
    endif
  enddo
  call nc_check(nf90_close(ncid))
end subroutine write_lonlatz_file

!> Write a file with 2-d variables on a longitude and latitude grid.
subroutine write_lonlat_file(filename, lon, lat, names, data)
  character(len=*), intent(in) :: filename !< The name of the file to write
  real,             intent(in) :: lon(:)   !< The longitudes of the data [degrees_E]
  real,             intent(in) :: lat(:)   !< The latitudes of the data [degrees_N]
  character(len=*), intent(in) :: names(:) !< The names of the variables
  real,             intent(in) :: data(:,:,:) !< The values of the variables, indexed by longitude, latitude
                                           !! and variable [A]
  ! Local variables
  integer :: ncid, dim_x, dim_y, var_x, var_y ! The file, dimension and axis variable identifiers
  integer :: var_f(size(names)) ! The identifiers of the variables
  integer :: n ! A variable index

  call nc_check(nf90_create(filename, NF90_CLOBBER, ncid))
  call nc_check(nf90_def_dim(ncid, "lon", size(lon), dim_x))
  call nc_check(nf90_def_dim(ncid, "lat", size(lat), dim_y))
  call nc_check(nf90_def_var(ncid, "lon", NF90_DOUBLE, [dim_x], var_x))
  call nc_check(nf90_put_att(ncid, var_x, "cartesian_axis", "X"))
  call nc_check(nf90_put_att(ncid, var_x, "units", "degrees_E"))
  call nc_check(nf90_def_var(ncid, "lat", NF90_DOUBLE, [dim_y], var_y))
  call nc_check(nf90_put_att(ncid, var_y, "cartesian_axis", "Y"))
  call nc_check(nf90_put_att(ncid, var_y, "units", "degrees_N"))
  do n=1,size(names)
    call nc_check(nf90_def_var(ncid, trim(names(n)), NF90_DOUBLE, [dim_x, dim_y], var_f(n)))
    call nc_check(nf90_put_att(ncid, var_f(n), "units", "various"))
  enddo
  call nc_check(nf90_enddef(ncid))
  call nc_check(nf90_put_var(ncid, var_x, lon))
  call nc_check(nf90_put_var(ncid, var_y, lat))
  do n=1,size(names)
    call nc_check(nf90_put_var(ncid, var_f(n), data(:,:,n)))
  enddo
  call nc_check(nf90_close(ncid))
end subroutine write_lonlat_file

!> Write a file with 1-d variables that are all on the same axis, such as profiles or lists of interface depths.
subroutine write_profile_file(filename, axis, names, data)
  character(len=*), intent(in) :: filename !< The name of the file to write
  real,             intent(in) :: axis(:)  !< The values on the axis of the variables [m]
  character(len=*), intent(in) :: names(:) !< The names of the variables
  real,             intent(in) :: data(:,:) !< The values of the variables, indexed by axis position and
                                           !! variable [A]
  ! Local variables
  integer :: ncid, dim_z, var_z ! The file, dimension and axis variable identifiers
  integer :: var_f(size(names)) ! The identifiers of the variables
  integer :: n ! A variable index

  call nc_check(nf90_create(filename, NF90_CLOBBER, ncid))
  call nc_check(nf90_def_dim(ncid, "z", size(axis), dim_z))
  call nc_check(nf90_def_var(ncid, "z", NF90_DOUBLE, [dim_z], var_z))
  call nc_check(nf90_put_att(ncid, var_z, "cartesian_axis", "Z"))
  call nc_check(nf90_put_att(ncid, var_z, "units", "m"))
  do n=1,size(names)
    call nc_check(nf90_def_var(ncid, trim(names(n)), NF90_DOUBLE, [dim_z], var_f(n)))
    call nc_check(nf90_put_att(ncid, var_f(n), "units", "various"))
  enddo
  call nc_check(nf90_enddef(ncid))
  call nc_check(nf90_put_var(ncid, var_z, axis))
  do n=1,size(names)
    call nc_check(nf90_put_var(ncid, var_f(n), data(:,n)))
  enddo
  call nc_check(nf90_close(ncid))
end subroutine write_profile_file

!> Stop with a message if a netCDF call has failed
subroutine nc_check(status)
  integer, intent(in) :: status !< The status that a netCDF call returned

  if (status /= NF90_NOERR) call MOM_error(FATAL, "MOM_init_test_files: netCDF error: "//trim(nf90_strerror(status)))
end subroutine nc_check

end module MOM_init_test_files
