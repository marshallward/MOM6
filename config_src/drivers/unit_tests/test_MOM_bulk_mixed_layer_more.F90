! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for further unit tests of the options of the bulk mixed layer
program test_MOM_bulk_mixed_layer_more

use MOM_bulk_mixed_layer_more_tests, only : collect_tests
use MOM_test_fixture, only : test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call test_infra_init()
call run_unit_test_driver(collect_tests, "test_MOM_bulk_mixed_layer_more")
call test_infra_end()

end program test_MOM_bulk_mixed_layer_more
