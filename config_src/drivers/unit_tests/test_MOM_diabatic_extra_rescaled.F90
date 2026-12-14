! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit tests of the diabatic driver with the sponge and double diffusion of the layered mode
!! with rescaled units
program test_MOM_diabatic_extra_rescaled

use MOM_diabatic_extra_tests, only : collect_tests
use MOM_test_fixture, only : set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_grid_params([character(len=40) :: 'F_0 = 1.0e-4', 'COORD_CONFIG = "layer_ref"'], rescaled=.true.)
call test_infra_init()
call run_unit_test_driver(collect_tests, "test_MOM_diabatic_extra_rescaled")
call test_infra_end()

end program test_MOM_diabatic_extra_rescaled
