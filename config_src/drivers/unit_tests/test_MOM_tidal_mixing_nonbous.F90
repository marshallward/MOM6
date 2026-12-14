! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of MOM_tidal_mixing with the fully non-Boussinesq equations.
program test_MOM_tidal_mixing_nonbous

use MOM_tidal_mixing_tests, only : collect_tests => collect_nonbous_tests
use MOM_test_fixture, only : set_test_grid_params, set_test_diagnostics, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_grid_params([character(len=40) :: 'BOUSSINESQ = False', 'SEMI_BOUSSINESQ = False'])
call test_infra_init()
call run_unit_test_driver(collect_tests, "test_MOM_tidal_mixing_nonbous")
call test_infra_end()

end program test_MOM_tidal_mixing_nonbous
