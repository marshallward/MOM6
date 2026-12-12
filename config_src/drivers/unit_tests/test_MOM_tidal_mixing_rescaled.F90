! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of MOM_tidal_mixing with dimensional rescaling.
program test_MOM_tidal_mixing_rescaled

use MOM_tidal_mixing_tests, only : collect_tests => collect_tests
use MOM_test_fixture, only : set_test_grid_params, set_test_diagnostics, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_grid_params([character(len=40) :: 'Z_RESCALE_POWER = 11', 'L_RESCALE_POWER = -7', 'T_RESCALE_POWER = 5', &
    'H_RESCALE_POWER = -3', 'R_RESCALE_POWER = 4', 'SOUTHLAT = -150.0'])
call test_infra_init()
call run_unit_test_driver(collect_tests, "test_MOM_tidal_mixing_rescaled")
call test_infra_end()

end program test_MOM_tidal_mixing_rescaled
