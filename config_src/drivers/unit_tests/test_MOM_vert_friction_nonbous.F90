! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit tests of the vertical viscosity, on a beta-plane with 100 km cells, with the fully
!! non-Boussinesq equations and dimensional rescaling.
program test_MOM_vert_friction_nonbous

use MOM_vert_friction_tests, only : collect_tests
use MOM_test_fixture, only : set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call test_infra_init()
call set_test_grid_params([character(len=40) :: 'F_0 = 1.0e-4', 'BETA = 1.0e-11', 'BOUSSINESQ = False', &
                          'SEMI_BOUSSINESQ = False', 'Z_RESCALE_POWER = 11', 'L_RESCALE_POWER = -7', &
                          'T_RESCALE_POWER = 5', 'H_RESCALE_POWER = -3', 'R_RESCALE_POWER = 4'])
call run_unit_test_driver(collect_tests, "test_MOM_vert_friction_nonbous")
call test_infra_end()

end program test_MOM_vert_friction_nonbous
