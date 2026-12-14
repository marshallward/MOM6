! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Helpers for the unit tests of the grid and fixed-field initialization, which act on a dynamic horizontal
!! grid that is separate from the shared grid of the test fixture.
module MOM_init_test_utils

use MOM_domains, only : clone_MOM_domain, deallocate_MOM_domain
use MOM_dyn_horgrid, only : dyn_horgrid_type, create_dyn_horgrid, destroy_dyn_horgrid
use MOM_fixed_initialization, only : MOM_initialize_fixed
use MOM_init_test_files, only : write_lonlat_file
use MOM_open_boundary, only : ocean_OBC_type
use MOM_test_fixture, only : test_fixture_type
use MOM_testdrive_utils, only : nc_check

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

!> Write a field at tracer points on the 4 x 3 global grid to a netCDF file, on axes whose values are the indices
subroutine write_h_file(filename, varname, a)
  character(len=*), intent(in) :: filename !< The name of the file
  character(len=*), intent(in) :: varname  !< The name of the field in the file
  real,             intent(in) :: a(:,:)   !< The field to write [various]
  ! Local variables
  real :: data(size(a,1),size(a,2),1) ! The field in the form that write_lonlat_file takes [various]
  integer :: i, j ! Loop indices

  data(:,:,1) = a(:,:)
  call write_lonlat_file(filename, [(real(i), i=1,size(a,1))], [(real(j), j=1,size(a,2))], &
                         [character(len=len_trim(varname)) :: trim(varname)], data)
end subroutine write_h_file

end module MOM_init_test_utils
