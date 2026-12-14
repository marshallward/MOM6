! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the tests of the open boundary data of the idealized configurations in src/user, on an 8 x 6 grid
!! in meters with 4 halo points and a constant Coriolis parameter.
program test_MOM_user_OBC_meters

use MOM_user_OBC_tests, only : collect_tests => collect_tests_meters
use MOM_test_fixture, only : set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call test_infra_init()
call set_test_grid_params([character(len=40) :: 'NIGLOBAL = 8', 'NJGLOBAL = 6', 'NIHALO = 4', 'NJHALO = 4', &
                          'LENLON = 800.0e3', 'LENLAT = 600.0e3', 'AXIS_UNITS = m', 'F_0 = 1.0e-4', 'BETA = 0.0'])
call run_unit_test_driver(collect_tests, "test_MOM_user_OBC_meters")
call test_infra_end()

end program test_MOM_user_OBC_meters
