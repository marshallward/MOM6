! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the isopycnal height diffusion of a semi-Boussinesq model.
program test_MOM_thickness_diffuse_semibous

use MOM_thickness_diffuse_tests, only : collect_nonbous_tests
use MOM_test_fixture, only : set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call test_infra_init()
call set_test_grid_params([character(len=40) :: 'NIGLOBAL = 6', 'NJGLOBAL = 6', 'NIHALO = 3', 'NJHALO = 3', &
                          'LENLON = 600.0', 'LENLAT = 600.0', 'F_0 = 1.0e-4', 'BETA = 1.0e-11', &
                          'COORD_CONFIG = "layer_ref"', 'BOUSSINESQ = False', 'SEMI_BOUSSINESQ = True'])
call run_unit_test_driver(collect_nonbous_tests, "test_MOM_thickness_diffuse_semibous")
call test_infra_end()

end program test_MOM_thickness_diffuse_semibous
