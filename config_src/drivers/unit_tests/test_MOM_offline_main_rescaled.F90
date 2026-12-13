! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit tests of the offline tracer transport with dimensional rescaling, on an 8 x 6
!! spherical grid that covers 360 degrees of
!! longitude and 60 degrees of latitude, with 4 halo points.
program test_MOM_offline_main_rescaled

use MOM_offline_main_tests, only : collect_tests
use MOM_test_fixture, only : set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call test_infra_init()
call set_test_grid_params([character(len=40) :: 'NIGLOBAL = 8', 'NJGLOBAL = 6', 'NIHALO = 4', 'NJHALO = 4', &
                          'GRID_CONFIG = "spherical"', 'AXIS_UNITS = "degrees"', 'SOUTHLAT = -30.0', &
                          'LENLAT = 60.0', 'WESTLON = 0.0', 'LENLON = 360.0', 'Z_RESCALE_POWER = 11', &
                          'L_RESCALE_POWER = -7', 'T_RESCALE_POWER = 5', 'H_RESCALE_POWER = -3', &
                          'R_RESCALE_POWER = 4', 'Q_RESCALE_POWER = 3', 'C_RESCALE_POWER = 2', &
                          'S_RESCALE_POWER = 1'])
call run_unit_test_driver(collect_tests, "test_MOM_offline_main_rescaled")
call test_infra_end()

end program test_MOM_offline_main_rescaled
