! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the tests of the ice shelf model that need more elaborate set-ups.
program test_MOM_ice_shelf_more

use MOM_ice_shelf_test_utils, only : write_shelf_input_nml
use MOM_ice_shelf_more_tests, only : collect_tests
use MOM_test_fixture, only : test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call write_shelf_input_nml()
call test_infra_init()
call run_unit_test_driver(collect_tests, "test_MOM_ice_shelf_more")
call test_infra_end()

end program test_MOM_ice_shelf_more
