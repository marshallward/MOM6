! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Helpers for the unit tests of the grid and fixed-field initialization, which act on a dynamic horizontal
!! grid that is separate from the shared grid of the test fixture.
module MOM_init_test_utils

use MOM_domains, only : clone_MOM_domain, deallocate_MOM_domain
use MOM_dyn_horgrid, only : dyn_horgrid_type, create_dyn_horgrid, destroy_dyn_horgrid
use MOM_error_handler, only : MOM_error, FATAL
use MOM_fixed_initialization, only : MOM_initialize_fixed
use MOM_open_boundary, only : ocean_OBC_type
use MOM_test_fixture, only : test_fixture_type
use netcdf, only : nf90_strerror, NF90_NOERR, nf90_create, nf90_def_dim, nf90_def_var, nf90_put_att
use netcdf, only : nf90_put_var, nf90_enddef, nf90_close, NF90_CLOBBER, NF90_DOUBLE

implicit none ; private

public :: build_dyn_grid, release_dyn_grid, nc_check, write_h_file

contains

!> Create a dynamic horizontal grid on the horizontal index space and domain of the shared grid of a test fixture,
!! and set it up from the parameters of that test as the model does at startup, so it is not the shared grid.
subroutine build_dyn_grid(fx, dG, bathymetry_at_vel, fixed, OBC)
  type(test_fixture_type),        intent(in) :: fx !< The model setup, whose parameters are used
  type(dyn_horgrid_type), pointer            :: dG !< The new dynamic horizontal grid
  logical,              optional, intent(in) :: bathymetry_at_vel !< If true, allocate the bathymetry at
                                                   !! velocity points
  logical,              optional, intent(in) :: fixed !< If false, only allocate the grid and do not call
                                                   !! MOM_initialize_fixed.  The default is true.
  type(ocean_OBC_type), optional, pointer    :: OBC !< If present, the open boundary structure that is set
                                                   !! up from the parameters of the test, which is otherwise
                                                   !! not kept
  ! Local variables
  type(ocean_OBC_type), pointer :: OBC_local => NULL() ! The open boundaries, if not returned

  dG => NULL()
  call create_dyn_horgrid(dG, fx%G%HI, bathymetry_at_vel)
  call clone_MOM_domain(fx%G%Domain, dG%Domain)
  if (present(fixed)) then ; if (.not.fixed) return ; endif
  if (present(OBC)) then
    call MOM_initialize_fixed(dG, fx%US, OBC, fx%PF)
  else
    call MOM_initialize_fixed(dG, fx%US, OBC_local, fx%PF)
  endif
end subroutine build_dyn_grid

!> Deallocate a dynamic horizontal grid made by build_dyn_grid
subroutine release_dyn_grid(dG)
  type(dyn_horgrid_type), pointer :: dG !< The dynamic horizontal grid to deallocate

  call deallocate_MOM_domain(dG%Domain)
  call destroy_dyn_horgrid(dG)
end subroutine release_dyn_grid

!> Stop with a message if a netCDF call has failed
subroutine nc_check(status)
  integer, intent(in) :: status !< The status that a netCDF call returned

  if (status /= NF90_NOERR) call MOM_error(FATAL, "MOM_init_test_utils: netCDF error: "//trim(nf90_strerror(status)))
end subroutine nc_check

!> Write a field at tracer points on the 4 x 3 global grid to a netCDF file
subroutine write_h_file(filename, varname, a)
  character(len=*), intent(in) :: filename !< The name of the file
  character(len=*), intent(in) :: varname  !< The name of the field in the file
  real,             intent(in) :: a(:,:)   !< The field to write [various]
  ! Local variables
  integer :: ncid, dim_x, dim_y, var_x, var_y, var_f ! NetCDF identifiers
  integer :: i, j ! Loop indices

  call nc_check(nf90_create(filename, NF90_CLOBBER, ncid))
  call nc_check(nf90_def_dim(ncid, "lon", size(a,1), dim_x))
  call nc_check(nf90_def_dim(ncid, "lat", size(a,2), dim_y))
  call nc_check(nf90_def_var(ncid, "lon", NF90_DOUBLE, [dim_x], var_x))
  call nc_check(nf90_put_att(ncid, var_x, "cartesian_axis", "X"))
  call nc_check(nf90_put_att(ncid, var_x, "units", "degrees_E"))
  call nc_check(nf90_def_var(ncid, "lat", NF90_DOUBLE, [dim_y], var_y))
  call nc_check(nf90_put_att(ncid, var_y, "cartesian_axis", "Y"))
  call nc_check(nf90_put_att(ncid, var_y, "units", "degrees_N"))
  call nc_check(nf90_def_var(ncid, varname, NF90_DOUBLE, [dim_x, dim_y], var_f))
  call nc_check(nf90_enddef(ncid))
  call nc_check(nf90_put_var(ncid, var_x, [(real(i), i=1,size(a,1))]))
  call nc_check(nf90_put_var(ncid, var_y, [(real(j), j=1,size(a,2))]))
  call nc_check(nf90_put_var(ncid, var_f, a))
  call nc_check(nf90_close(ncid))
end subroutine write_h_file

end module MOM_init_test_utils
