! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the tests of the initialization of the ice shelf thickness, boundaries, flow and properties.
program test_MOM_ice_shelf_initialize

use MOM_ice_shelf_initialize_tests, only : collect_tests
use MOM_test_fixture, only : test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call test_infra_init()
call run_unit_test_driver(collect_tests, "test_MOM_ice_shelf_initialize")
call test_infra_end()

end program test_MOM_ice_shelf_initialize
