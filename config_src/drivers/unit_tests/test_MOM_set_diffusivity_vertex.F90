! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the diapycnal diffusivity driver in MOM_set_diffusivity with kappa-shear mixing
!! at vertices, with dimensional rescaling of the grid, so that the test checks that the results in MKS units
!! do not depend on the units.
program test_MOM_set_diffusivity_vertex

use MOM_set_diffusivity_tests, only : collect_tests => collect_shear_tests
use MOM_test_fixture, only : set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_grid_params([character(len=40) :: 'F_0 = 1.0e-4', 'USE_JACKSON_PARAM = True', 'VERTEX_SHEAR = True', &
                          'Z_RESCALE_POWER = 11', 'L_RESCALE_POWER = -7', 'T_RESCALE_POWER = 5', &
                          'H_RESCALE_POWER = -3', 'R_RESCALE_POWER = 4'])
call test_infra_init()
call run_unit_test_driver(collect_tests, "test_MOM_set_diffusivity_vertex")
call test_infra_end()

end program test_MOM_set_diffusivity_vertex
