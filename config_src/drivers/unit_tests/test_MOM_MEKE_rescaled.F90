! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit tests of the mesoscale eddy kinetic energy with dimensional rescaling, on an 8 x 8
!! beta-plane grid with 100 km cells and 3 halo points.
program test_MOM_MEKE_rescaled

use MOM_MEKE_tests, only : collect_tests
use MOM_test_fixture, only : set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call test_infra_init()
call set_test_grid_params([character(len=40) :: 'NIGLOBAL = 8', 'NJGLOBAL = 8', 'NIHALO = 3', 'NJHALO = 3', &
                          'LENLON = 800.0', 'LENLAT = 800.0', 'F_0 = 1.0e-4', 'BETA = 1.0e-11', &
                          'Z_RESCALE_POWER = 11', 'L_RESCALE_POWER = -7', 'T_RESCALE_POWER = 5', &
                          'H_RESCALE_POWER = -3', 'R_RESCALE_POWER = 4'])
call run_unit_test_driver(collect_tests, "test_MOM_MEKE_rescaled")
call test_infra_end()

end program test_MOM_MEKE_rescaled
