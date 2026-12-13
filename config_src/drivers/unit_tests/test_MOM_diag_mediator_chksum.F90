! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the diagnostics mediator with diagnostics that are written as checksums, and with index axes
program test_MOM_diag_mediator_chksum

use MOM_diag_mediator_chksum_tests, only : collect_tests
use MOM_diag_mediator_remap_tests, only : set_remap_grid_params
use MOM_test_fixture, only : test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call test_infra_init()
call set_remap_grid_params([character(len=40) :: 'DIAG_AS_CHKSUM = True', 'USE_INDEX_DIAGNOSTIC_AXES = True'])
call run_unit_test_driver(collect_tests, "test_MOM_diag_mediator_chksum")
call test_infra_end()

end program test_MOM_diag_mediator_chksum
