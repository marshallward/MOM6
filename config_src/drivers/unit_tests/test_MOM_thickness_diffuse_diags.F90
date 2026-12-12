! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the diagnostics of the isopycnal height diffusion, which requests all of them.
program test_MOM_thickness_diffuse_diags

use MOM_thickness_diffuse_tests, only : collect_diag_tests
use MOM_test_fixture, only : set_test_diagnostics, set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_diagnostics([character(len=60) :: 'ocean_model:uhGM', 'ocean_model:vhGM', 'ocean_model:GMwork', &
    'ocean_model:KHTH_u', 'ocean_model:KHTH_v', 'ocean_model:KHTH_t', 'ocean_model:KHTH_u1', &
    'ocean_model:KHTH_v1', 'ocean_model:KHTH_t1', 'ocean_model:neutral_slope_x', 'ocean_model:neutral_slope_y', &
    'ocean_model:GM_sfn_x', 'ocean_model:GM_sfn_y', 'ocean_model:GM_sfn_unlim_x', 'ocean_model:GM_sfn_unlim_y'])
call test_infra_init()
call set_test_grid_params([character(len=40) :: 'NIGLOBAL = 6', 'NJGLOBAL = 6', 'NIHALO = 3', 'NJHALO = 3', &
                          'LENLON = 600.0', 'LENLAT = 600.0', 'F_0 = 1.0e-4', 'BETA = 1.0e-11', &
                          'COORD_CONFIG = "layer_ref"'])
call run_unit_test_driver(collect_diag_tests, "test_MOM_thickness_diffuse_diags")
call test_infra_end()

end program test_MOM_thickness_diffuse_diags
