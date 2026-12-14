! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit tests of the internal tide energy input in MOM_internal_tide_input.
program test_MOM_int_tide_input

use MOM_int_tide_input_tests, only : collect_tests
use MOM_test_fixture, only : set_test_grid_params, set_test_diagnostics, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

! The default grid is used.
call test_infra_init()
call run_unit_test_driver(collect_tests, "test_MOM_int_tide_input")
call test_infra_end()

end program test_MOM_int_tide_input
