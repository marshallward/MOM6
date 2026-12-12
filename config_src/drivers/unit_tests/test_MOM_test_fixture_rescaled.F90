! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit tests of the small model setup used by other unit tests, with dimensional
!! rescaling of the grid, so that the tests check that the results do not depend on the units.
program test_MOM_test_fixture_rescaled

use MOM_test_fixture, only : set_test_diagnostics, set_test_grid_params, test_infra_end, test_infra_init
use MOM_test_fixture_tests, only : collect_tests
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_diagnostics([character(len=40) :: 'ocean_model:fixture_test_field'])
call test_infra_init()
call set_test_grid_params([character(len=40) :: 'Z_RESCALE_POWER = 11', 'L_RESCALE_POWER = -7', &
                          'T_RESCALE_POWER = 5', 'H_RESCALE_POWER = -3'])
call run_unit_test_driver(collect_tests, "test_MOM_test_fixture_rescaled")
call test_infra_end()

end program test_MOM_test_fixture_rescaled
