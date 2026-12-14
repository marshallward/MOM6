! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the units that the vertical grid gives to the fluxes of tracers.
!!
!! A flux of a tracer through a surface is the transport of the fluid, in m3 s-1 if the fluid is Boussinesq and
!! kg s-1 if it is not, times the concentration, so that for tracer units like degC it is degC m3 s-1 or degC kg s-1.
!! A concentration per unit volume (units like kg m-3) multiplied by a volume transport has units of the tracer
!! per second, and per unit mass multiplied by a mass transport, but the other pairs get the conversion factor
!! of a density, per cubic meter and kilogram or the reverse.
module MOM_verticalGrid_tests

use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_test_fixture, only : shared_grid_copy, save_shared_grid, restore_shared_grid
use MOM_testdrive_utils, only : check
use MOM_verticalGrid, only : get_tr_flux_units
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

contains

!> Collect all the tests in this suite
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("units of tracer fluxes depend on the form of the fluid", test_flux_units) ]
end subroutine collect_tests

!> The units of tracer fluxes for a Boussinesq and a non-Boussinesq fluid, for each of the three ways of giving the
!! units of the tracer: its units, its units per unit volume or its units per unit mass.
subroutine test_flux_units(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(shared_grid_copy) :: gcopy ! The copy of the shared grids that is restored at the end

  call test_fixture_init(fx, "verticalGrid_flux_units")
  call save_shared_grid(fx, gcopy)
  fx%GV%Boussinesq = .true.
  call check(error, trim(get_tr_flux_units(fx%GV, tr_units="degC")), "degC m3 s-1", &
             more="tracer units in a Boussinesq fluid")
  call check(error, trim(get_tr_flux_units(fx%GV, tr_vol_conc_units="kg m-3")), "kg m-3 s-1", &
             more="volume concentration units in a Boussinesq fluid")
  call check(error, trim(get_tr_flux_units(fx%GV, tr_mass_conc_units="ppt")), "ppt kg-1 m3 s-1", &
             more="mass concentration units in a Boussinesq fluid")
  fx%GV%Boussinesq = .false.
  call check(error, trim(get_tr_flux_units(fx%GV, tr_units="degC")), "degC kg s-1", &
             more="tracer units in a non-Boussinesq fluid")
  call check(error, trim(get_tr_flux_units(fx%GV, tr_vol_conc_units="kg m-3")), "kg m-3 m-3 kg s-1", &
             more="volume concentration units in a non-Boussinesq fluid")
  call check(error, trim(get_tr_flux_units(fx%GV, tr_mass_conc_units="ppt")), "ppt s-1", &
             more="mass concentration units in a non-Boussinesq fluid")
  call restore_shared_grid(fx, gcopy)
  call test_fixture_end(fx)
end subroutine test_flux_units

end module MOM_verticalGrid_tests
