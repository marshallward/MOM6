! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Helpers for the unit tests of the offline tracer transport, which writes the input files that the offline
!! code reads: a file of time-summed mass transports, a file of snapshot layer thicknesses, a file of time-mean
!! fields and a file of surface fields, each with several time levels.
module MOM_offline_test_utils

use MOM_io, only : MOM_infra_file, MOM_field, vardesc, var_desc, create_MOM_file, MOM_write_field
use MOM_test_fixture, only : test_fixture_type

implicit none ; private

public :: write_offline_files, remove_files, flux_pattern

real, parameter :: pi = 4.0 * atan(1.0) !< The ratio of the circumference of a circle to its diameter [nondim]

contains

!> Delete files, if they exist, so that a test can write them again when the program is run a second time in the
!! same directory
subroutine remove_files(names)
  character(len=*), intent(in) :: names(:) !< The names of the files to remove
  ! Local variables
  integer :: n, u, ios ! A file index, a file unit and the status of opening the file
  logical :: there ! True if the file exists

  do n=1,size(names)
    inquire(file=trim(names(n)), exist=there)
    if (there) then
      open(newunit=u, file=trim(names(n)), status='old', iostat=ios)
      if (ios == 0) close(u, status='delete')
    endif
  enddo
end subroutine remove_files

!> Write the four input files of the offline tracer transport, named <prefix>_sum.nc, <prefix>_snap.nc,
!! <prefix>_mean.nc and <prefix>_surf.nc, each with the given number of time levels.  The arrays are in MKS
!! units with the extents of the data domain of the grid, and the transports are in kg.
subroutine write_offline_files(fx, prefix, h, uh, vh, temp, salt, Kd, mout, min_in, mld, swv, swn)
  type(test_fixture_type), intent(in) :: fx      !< The model setup
  character(len=*),        intent(in) :: prefix  !< The start of the names of the files
  real, intent(in) :: h(fx%G%isd:,fx%G%jsd:,:,:)      !< Snapshot layer thicknesses at the end of the interval [m]
  real, intent(in) :: uh(fx%G%IsdB:,fx%G%jsd:,:,:)    !< Time-summed zonal mass transport [kg]
  real, intent(in) :: vh(fx%G%isd:,fx%G%JsdB:,:,:)    !< Time-summed meridional mass transport [kg]
  real, intent(in) :: temp(fx%G%isd:,fx%G%jsd:,:,:)      !< Mean temperature [degC]
  real, intent(in) :: salt(fx%G%isd:,fx%G%jsd:,:,:)      !< Mean salinity [ppt]
  real, intent(in) :: Kd(fx%G%isd:,fx%G%jsd:,:,:)     !< Mean diapycnal diffusivity at interfaces [m2 s-1]
  real, intent(in) :: mout(fx%G%isd:,fx%G%jsd:,:)     !< Time-summed mass flux out of the ocean [kg m-2]
  real, intent(in) :: min_in(fx%G%isd:,fx%G%jsd:,:)   !< Time-summed mass flux into the ocean [kg m-2]
  real, intent(in) :: mld(fx%G%isd:,fx%G%jsd:,:)      !< Mean mixed layer depth [m]
  real, intent(in) :: swv(fx%G%isd:,fx%G%jsd:,:)      !< Mean visible shortwave radiation [W m-2]
  real, intent(in) :: swn(fx%G%isd:,fx%G%jsd:,:)      !< Mean near-infrared shortwave radiation [W m-2]
  ! Local variables
  type(MOM_infra_file) :: file ! The file being written
  type(vardesc) :: vars(5) ! The variables of the file
  type(MOM_field) :: flds(5) ! The fields of the file
  real, allocatable :: a(:,:,:) ! A copy of a field that can be modified by the writing routine
  integer :: nt, it

  nt = size(h, 4)
  call remove_files([character(len=100) :: trim(prefix)//"_sum.nc", trim(prefix)//"_snap.nc", &
                     trim(prefix)//"_mean.nc", trim(prefix)//"_surf.nc"])

  vars(1) = var_desc("uhtr_sum", units="kg", longname="Zonal mass transport", hor_grid='u', z_grid='L')
  vars(2) = var_desc("vhtr_sum", units="kg", longname="Meridional mass transport", hor_grid='v', z_grid='L')
  call create_MOM_file(file, trim(prefix)//"_sum.nc", vars, 2, flds, G=fx%G, GV=fx%GV)
  do it=1,nt
    a = uh(:,:,:,it) ; call MOM_write_field(file, flds(1), fx%G%Domain, a, real(it))
    a = vh(:,:,:,it) ; call MOM_write_field(file, flds(2), fx%G%Domain, a, real(it))
  enddo
  call file%close()

  ! The snapshot file has the transports too, because the routine that reads all of the time levels at the start
  ! of a run looks for them there
  vars(1) = var_desc("h_end", units="m", longname="Layer thickness", hor_grid='h', z_grid='L')
  vars(2) = var_desc("uhtr_sum", units="kg", longname="Zonal mass transport", hor_grid='u', z_grid='L')
  vars(3) = var_desc("vhtr_sum", units="kg", longname="Meridional mass transport", hor_grid='v', z_grid='L')
  call create_MOM_file(file, trim(prefix)//"_snap.nc", vars, 3, flds, G=fx%G, GV=fx%GV)
  do it=1,nt
    a = h(:,:,:,it) ; call MOM_write_field(file, flds(1), fx%G%Domain, a, real(it))
    a = uh(:,:,:,it) ; call MOM_write_field(file, flds(2), fx%G%Domain, a, real(it))
    a = vh(:,:,:,it) ; call MOM_write_field(file, flds(3), fx%G%Domain, a, real(it))
  enddo
  call file%close()

  vars(1) = var_desc("temp", units="degC", longname="Temperature", hor_grid='h', z_grid='L')
  vars(2) = var_desc("salt", units="ppt", longname="Salinity", hor_grid='h', z_grid='L')
  vars(3) = var_desc("Kd_interface", units="m2 s-1", longname="Diffusivity", hor_grid='h', z_grid='i')
  vars(4) = var_desc("sw_vis", units="W m-2", longname="Visible shortwave", hor_grid='h', z_grid='1')
  vars(5) = var_desc("sw_nir", units="W m-2", longname="Near-infrared shortwave", hor_grid='h', z_grid='1')
  call create_MOM_file(file, trim(prefix)//"_mean.nc", vars, 5, flds, G=fx%G, GV=fx%GV)
  do it=1,nt
    a = temp(:,:,:,it) ; call MOM_write_field(file, flds(1), fx%G%Domain, a, real(it))
    a = salt(:,:,:,it) ; call MOM_write_field(file, flds(2), fx%G%Domain, a, real(it))
    a = Kd(:,:,:,it) ; call MOM_write_field(file, flds(3), fx%G%Domain, a, real(it))
    call write_2d(flds(4), swv(:,:,it), real(it))
    call write_2d(flds(5), swn(:,:,it), real(it))
  enddo
  call file%close()

  vars(1) = var_desc("massout_flux_sum", units="kg m-2", longname="Mass out", hor_grid='h', z_grid='1')
  vars(2) = var_desc("massin_flux_sum", units="kg m-2", longname="Mass in", hor_grid='h', z_grid='1')
  vars(3) = var_desc("ePBL_h_ML", units="m", longname="Mixed layer depth", hor_grid='h', z_grid='1')
  call create_MOM_file(file, trim(prefix)//"_surf.nc", vars, 3, flds, G=fx%G, GV=fx%GV)
  do it=1,nt
    call write_2d(flds(1), mout(:,:,it), real(it))
    call write_2d(flds(2), min_in(:,:,it), real(it))
    call write_2d(flds(3), mld(:,:,it), real(it))
  enddo
  call file%close()

contains

  !> Write a 2-d field at the current time level of the file that is being written
  subroutine write_2d(fld, x, tstamp)
    type(MOM_field), intent(in) :: fld      !< The description of the field
    real,            intent(in) :: x(:,:)   !< The values of the field [various]
    real,            intent(in) :: tstamp   !< The time of this level [days]
    real, allocatable :: b(:,:) ! A copy of the field that can be modified by the writing routine

    b = x
    call MOM_write_field(file, fld, fx%G%Domain, b, tstamp)
  end subroutine write_2d
end subroutine write_offline_files

!> The smooth pattern, between -1.2 and 1.2, that the divergent test fluxes follow.  It is periodic in x, so that
!! the face at the eastern edge of the domain has the value of the face at the western edge, and it is exactly zero
!! through the meridional faces on the southern and northern walls.
real function flux_pattern(fx, I, j, kind)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  integer,                 intent(in) :: I  !< The i-index of the face or cell
  integer,                 intent(in) :: j  !< The j-index of the face or cell
  integer,                 intent(in) :: kind !< 1 for a zonal face, 2 for a meridional face
  integer :: ni, nj

  ni = fx%G%iec - fx%G%isc + 1 ; nj = fx%G%jec - fx%G%jsc + 1
  if (kind == 1) then
    flux_pattern = sin(2.0*pi*real(modulo(I - (fx%G%isc-1), ni)) / real(ni) + 0.3) * &
                   (1.0 + 0.2*cos(pi*real(j - fx%G%jsc)/real(nj)))
  else
    ! J is the index of the face, so the faces on the southern wall (jsc-1) and northern wall (jec) are zero
    if (j <= fx%G%jsc-1 .or. j >= fx%G%jec) then
      flux_pattern = 0.0
    else
      flux_pattern = sin(2.0*pi*real(modulo(I - fx%G%isc, ni)) / real(ni) + 0.7) * &
                     sin(pi*real(j - (fx%G%jsc-1)) / real(nj))
    endif
  endif
end function flux_pattern

end module MOM_offline_test_utils
