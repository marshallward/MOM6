! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the tests of the thermodynamic and mechanical coupling of the ice shelf model, with dimensional
!! rescaling, so that the tests check that the results in MKS units do not depend on the units used internally.
program test_MOM_ice_shelf_rescaled

use MOM_ice_shelf_test_utils, only : write_shelf_input_nml
use MOM_ice_shelf_tests, only : collect_tests
use MOM_test_fixture, only : set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call write_shelf_input_nml()
call test_infra_init()
call set_test_grid_params([character(len=40) :: 'Z_RESCALE_POWER = 11', 'L_RESCALE_POWER = -7', &
                          'T_RESCALE_POWER = 5', 'H_RESCALE_POWER = -3', 'R_RESCALE_POWER = 4', &
                          'S_RESCALE_POWER = 2', 'C_RESCALE_POWER = 3', 'Q_RESCALE_POWER = 7'])
call run_unit_test_driver(collect_tests, "test_MOM_ice_shelf_rescaled")
call test_infra_end()

end program test_MOM_ice_shelf_rescaled
