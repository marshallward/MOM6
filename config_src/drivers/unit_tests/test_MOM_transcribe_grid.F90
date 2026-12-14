! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit tests of the copies between the dynamic horizontal grid and the ocean grid.
program test_MOM_transcribe_grid

use MOM_test_fixture, only : test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver
use MOM_transcribe_grid_tests, only : collect_tests

implicit none

call test_infra_init()
call run_unit_test_driver(collect_tests, "test_MOM_transcribe_grid")
call test_infra_end()

end program test_MOM_transcribe_grid
