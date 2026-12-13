! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit tests of the horizontal regridding of data from files, on a spherical grid with
!! dimensional rescaling, so that the results in MKS units do not depend on the units.
program test_MOM_horizontal_regridding_rescaled

use MOM_horizontal_regridding_tests, only : collect_tests
use MOM_test_fixture, only : set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call test_infra_init()
call set_test_grid_params([character(len=40) :: 'GRID_CONFIG = "spherical"', 'AXIS_UNITS = "degrees"', &
                          'SOUTHLAT = 10.0', 'LENLAT = 30.0', 'WESTLON = 0.0', 'LENLON = 40.0', &
                          'Z_RESCALE_POWER = 11', 'L_RESCALE_POWER = -7', 'T_RESCALE_POWER = 5', &
                          'H_RESCALE_POWER = -3', 'R_RESCALE_POWER = 4', 'C_RESCALE_POWER = 2', &
                          'S_RESCALE_POWER = 3'])
call run_unit_test_driver(collect_tests, "test_MOM_horizontal_regridding_rescaled")
call test_infra_end()

end program test_MOM_horizontal_regridding_rescaled
