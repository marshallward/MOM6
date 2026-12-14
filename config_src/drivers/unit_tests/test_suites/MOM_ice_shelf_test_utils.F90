! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Helpers shared by the unit tests of the ice shelf code in src/ice_shelf.
module MOM_ice_shelf_test_utils

use MOM_io, only : create_MOM_file, MOM_write_field, MOM_field, MOM_infra_file, vardesc, var_desc, SINGLE_FILE
use MOM_test_fixture, only : test_fixture_type
use MOM_testdrive_utils, only : remove_file

implicit none ; private

public :: write_shelf_input_nml, write_T_file, write_TB_file

contains

!> Write an input.nml that tells the model to start a new run (input_filename = 'n'), which the ice shelf code reads
!! to decide whether to initialize the shelf or to restore it from a restart file, and allows many diagnostic
!! axes.  A driver calls this before test_infra_init, which only writes an empty input.nml if there is none.
subroutine write_shelf_input_nml(input_filename, restart_dir)
  character(len=*), optional, intent(in) :: input_filename !< The value of input_filename, which is 'n' (a new run) by
                                                           !! default and 'r' to restart from restart_dir.
  character(len=*), optional, intent(in) :: restart_dir !< If present, the directory from which restart files are read
                                                        !! and into which they are written.
  integer :: unit, ios ! A file unit and an I/O status

  open(newunit=unit, file='input.nml', status='replace', action='write', iostat=ios)
  if (ios == 0) then
    write(unit, '(a)') '&MOM_input_nml'
    if (present(input_filename)) then
      write(unit, '(a)') "  input_filename = '"//trim(input_filename)//"'"
    else
      write(unit, '(a)') "  input_filename = 'n'"
    endif
    if (present(restart_dir)) then
      write(unit, '(a)') "  restart_input_dir = '"//trim(restart_dir)//"'"
      write(unit, '(a)') "  restart_output_dir = '"//trim(restart_dir)//"'"
    endif
    write(unit, '(a)') '/'
    ! Each shelf that is initialized registers diagnostic axes, so that many more are needed than by default.
    write(unit, '(a)') '&diag_manager_nml'
    write(unit, '(a)') '  max_axes = 1000'
    write(unit, '(a)') '/'
    close(unit)
  endif
end subroutine write_shelf_input_nml

!> Write fields at tracer points to a netCDF file on the horizontal grid of the fixture.  Any existing file is deleted.
subroutine write_T_file(fx, filename, varnames, data)
  type(test_fixture_type), intent(in) :: fx       !< The model setup
  character(len=*),        intent(in) :: filename !< The name of the file
  character(len=*),        intent(in) :: varnames(:) !< The names of the variables
  real,                    intent(in) :: data(fx%G%isd:,fx%G%jsd:,:) !< The fields on the data domain [A]
  ! Local variables
  type(MOM_infra_file) :: io ! The file
  type(vardesc), allocatable :: vars(:) ! Descriptions of the fields
  type(MOM_field), allocatable :: fields(:) ! The fields in the file
  real, allocatable :: a(:,:) ! A copy of a field to write [A]
  integer :: n ! A field index

  call remove_file(filename)
  allocate(vars(size(varnames)), fields(size(varnames)))
  do n=1,size(varnames)
    vars(n) = var_desc(trim(varnames(n)), "none", "A field for the unit tests", z_grid='1', t_grid='1')
  enddo
  call create_MOM_file(io, filename, vars, size(varnames), fields, SINGLE_FILE, G=fx%G)
  do n=1,size(varnames)
    a = data(:,:,n)
    call MOM_write_field(io, fields(n), fx%G%Domain, a)
  enddo
  call io%close()
end subroutine write_T_file

!> Write fields at tracer points and at the corner (B-grid) points to a netCDF file on the horizontal grid of the
!! fixture.  Any existing file is deleted.
subroutine write_TB_file(fx, filename, tnames, tdata, bnames, bdata)
  type(test_fixture_type), intent(in) :: fx       !< The model setup
  character(len=*),        intent(in) :: filename !< The name of the file
  character(len=*),        intent(in) :: tnames(:) !< The names of the variables at tracer points
  real,                    intent(in) :: tdata(fx%G%isd:,fx%G%jsd:,:) !< The fields at tracer points [A]
  character(len=*),        intent(in) :: bnames(:) !< The names of the variables at corner points
  real,                    intent(in) :: bdata(fx%G%IsdB:,fx%G%JsdB:,:) !< The fields at corner points [A]
  ! Local variables
  type(MOM_infra_file) :: io ! The file
  type(vardesc), allocatable :: vars(:) ! Descriptions of the fields
  type(MOM_field), allocatable :: fields(:) ! The fields in the file
  real, allocatable :: a(:,:) ! A copy of a field to write [A]
  integer :: n, nt, nb ! A field index and the numbers of fields at tracer and corner points

  call remove_file(filename)
  nt = size(tnames) ; nb = size(bnames)
  allocate(vars(nt+nb), fields(nt+nb))
  do n=1,nt
    vars(n) = var_desc(trim(tnames(n)), "none", "A field for the unit tests", z_grid='1', t_grid='1')
  enddo
  do n=1,nb
    vars(nt+n) = var_desc(trim(bnames(n)), "none", "A field for the unit tests", hor_grid='Bu', z_grid='1', t_grid='1')
  enddo
  call create_MOM_file(io, filename, vars, nt+nb, fields, SINGLE_FILE, G=fx%G)
  do n=1,nt
    a = tdata(:,:,n)
    call MOM_write_field(io, fields(n), fx%G%Domain, a)
  enddo
  do n=1,nb
    a = bdata(:,:,n)
    call MOM_write_field(io, fields(nt+n), fx%G%Domain, a)
  enddo
  call io%close()
end subroutine write_TB_file

end module MOM_ice_shelf_test_utils
