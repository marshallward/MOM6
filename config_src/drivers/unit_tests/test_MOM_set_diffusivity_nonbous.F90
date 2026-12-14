! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit tests of the initialization and 3-d driver of the diapycnal diffusivity
!! parameterizations in MOM_set_diffusivity_nonbous.
program test_MOM_set_diffusivity_nonbous

use MOM_set_diffusivity_tests, only : collect_nonbous_tests
use MOM_test_fixture, only : set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_grid_params([character(len=40) :: 'F_0 = 1.0e-4', 'BOUSSINESQ = False', 'SEMI_BOUSSINESQ = False'])
call test_infra_init()
call run_unit_test_driver(collect_nonbous_tests, "test_MOM_set_diffusivity_nonbous")
call test_infra_end()

end program test_MOM_set_diffusivity_nonbous
