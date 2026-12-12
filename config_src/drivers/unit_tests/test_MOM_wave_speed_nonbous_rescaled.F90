! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit tests of the baroclinic wave speed calculations with the fully non-Boussinesq equations
!! and dimensional rescaling.
program test_MOM_wave_speed_nonbous_rescaled

use MOM_wave_speed_nonbous_tests, only : collect_tests
use MOM_test_fixture, only : set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call test_infra_init()
call set_test_grid_params([character(len=40) :: 'BOUSSINESQ = False', 'SEMI_BOUSSINESQ = False', &
                          'Z_RESCALE_POWER = 11', 'L_RESCALE_POWER = -7', 'T_RESCALE_POWER = 5', &
                          'H_RESCALE_POWER = -3', 'R_RESCALE_POWER = 4', 'Q_RESCALE_POWER = 0', &
                          'C_RESCALE_POWER = 2', 'S_RESCALE_POWER = -1'])
call run_unit_test_driver(collect_tests, "test_MOM_wave_speed_nonbous_rescaled")
call test_infra_end()

end program test_MOM_wave_speed_nonbous_rescaled
