! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the tidal forcing unit tests that need a grid and parameter file, on a spherical grid at
!! realistic latitudes and longitudes and with dimensional rescaling, so that the tests check that the results
!! in MKS units do not depend on the units used internally.
program test_MOM_tidal_forcing_init_rescaled

use MOM_tidal_forcing_init_tests, only : collect_tests
use MOM_test_fixture, only : set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call test_infra_init()
call set_test_grid_params([character(len=40) :: 'GRID_CONFIG = "spherical"', 'AXIS_UNITS = "degrees"', &
                          'SOUTHLAT = 10.0', 'LENLAT = 36.0', 'WESTLON = -25.0', 'LENLON = 80.0', &
                          'Z_RESCALE_POWER = 11', 'L_RESCALE_POWER = -7', 'T_RESCALE_POWER = 5', &
                          'H_RESCALE_POWER = -3', 'R_RESCALE_POWER = 4'])
call run_unit_test_driver(collect_tests, "test_MOM_tidal_forcing_init_rescaled")
call test_infra_end()

end program test_MOM_tidal_forcing_init_rescaled
