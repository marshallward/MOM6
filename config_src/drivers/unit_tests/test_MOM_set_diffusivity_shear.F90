! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the diapycnal diffusivity driver in MOM_set_diffusivity with kappa-shear mixing
!! at tracer points.  The kappa-shear initialization can only be done once in a program, so this is separate from
!! the other tests of the diffusivity driver.
program test_MOM_set_diffusivity_shear

use MOM_set_diffusivity_tests, only : collect_tests => collect_shear_tests
use MOM_test_fixture, only : set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_grid_params([character(len=40) :: 'F_0 = 1.0e-4', 'USE_JACKSON_PARAM = True', 'VERTEX_SHEAR = False'])
call test_infra_init()
call run_unit_test_driver(collect_tests, "test_MOM_set_diffusivity_shear")
call test_infra_end()

end program test_MOM_set_diffusivity_shear
