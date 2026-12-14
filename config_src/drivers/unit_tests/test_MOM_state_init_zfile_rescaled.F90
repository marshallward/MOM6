! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit tests of the initial state of the model from depth-space files, on a spherical grid with
!! dimensional rescaling, so that the results in MKS units do not depend on the units.
program test_MOM_state_init_zfile_rescaled

use MOM_state_initialization_tests, only : collect_z_tests
use MOM_test_fixture, only : set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call test_infra_init()
call set_test_grid_params([character(len=25) :: 'GRID_CONFIG = "spherical"', 'AXIS_UNITS = "degrees"', &
                           'SOUTHLAT = 10.0', 'LENLAT = 30.0', 'WESTLON = 0.0', 'LENLON = 40.0'], rescaled=.true.)
call run_unit_test_driver(collect_z_tests, "test_MOM_state_init_zfile_rescaled")
call test_infra_end()

end program test_MOM_state_init_zfile_rescaled
