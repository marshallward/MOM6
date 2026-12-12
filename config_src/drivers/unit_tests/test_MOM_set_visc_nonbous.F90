! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit tests of the boundary layer viscosities in MOM_set_viscosity with the fully non-Boussinesq
!! equations, on a 6 x 8 grid with 3 halo points and a uniform Coriolis parameter.
program test_MOM_set_visc_nonbous

use MOM_set_visc_tests, only : collect_nonbous_tests
use MOM_test_fixture, only : set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call test_infra_init()
call set_test_grid_params([character(len=40) :: 'NIGLOBAL = 6', 'NJGLOBAL = 8', 'NIHALO = 3', 'NJHALO = 3', &
                          'LENLON = 600.0', 'LENLAT = 800.0', 'F_0 = 1.0e-4', 'BETA = 0.0', 'BOUSSINESQ = False', &
                          'SEMI_BOUSSINESQ = False'])
call run_unit_test_driver(collect_nonbous_tests, "test_MOM_set_visc_nonbous")
call test_infra_end()

end program test_MOM_set_visc_nonbous
