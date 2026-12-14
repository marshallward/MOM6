! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the test of the diagnostics mediator of the ice shelf with the diagnostics written as checksums.
program test_MOM_IS_diag_mediator_chksum

use MOM_IS_diag_mediator_tests, only : collect_chksum_tests
use MOM_ice_shelf_test_utils, only : write_shelf_input_nml
use MOM_test_fixture, only : test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call write_shelf_input_nml()
call test_infra_init()
call run_unit_test_driver(collect_chksum_tests, "test_MOM_IS_diag_mediator_chksum")
call test_infra_end()

end program test_MOM_IS_diag_mediator_chksum
