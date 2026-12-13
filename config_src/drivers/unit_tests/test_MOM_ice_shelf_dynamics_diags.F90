! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the diagnostics of the dynamics of the ice shelf, on a grid of 8 by 3 cells.
program test_MOM_ice_shelf_dynamics_diags

use MOM_ice_shelf_dynamics_tests, only : collect_diag_tests
use MOM_ice_shelf_test_utils, only : write_shelf_input_nml
use MOM_test_fixture, only : set_test_diagnostics, set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call write_shelf_input_nml()
call set_test_diagnostics([character(len=60) :: 'ice_shelf_model:u_shelf', 'ice_shelf_model:v_shelf', &
    'ice_shelf_model:shelf_speed', 'ice_shelf_model:taudx_shelf', 'ice_shelf_model:taudy_shelf', &
    'ice_shelf_model:taud_shelf', 'ice_shelf_model:sx_shelf', 'ice_shelf_model:sy_shelf', &
    'ice_shelf_model:surf_slope_mag_shelf', 'ice_shelf_model:u_mask', 'ice_shelf_model:v_mask', &
    'ice_shelf_model:ice_ground_frac', 'ice_shelf_model:float_cond', 'ice_shelf_model:col_thick', &
    'ice_shelf_model:ice_visc', 'ice_shelf_model:taub_beta', 'ice_shelf_model:OD_av', 'ice_shelf_model:duHdx', &
    'ice_shelf_model:dvHdy', 'ice_shelf_model:fluxdiv', 'ice_shelf_model:strainrate_xx', &
    'ice_shelf_model:strainrate_yy', 'ice_shelf_model:strainrate_xy', 'ice_shelf_model:pstrainrate_1', &
    'ice_shelf_model:pstrainrate_2', 'ice_shelf_model:devstress_xx', 'ice_shelf_model:devstress_yy', &
    'ice_shelf_model:devstress_xy', 'ice_shelf_model:pdevstress_1', 'ice_shelf_model:pdevstress_2'])
call test_infra_init()
call set_test_grid_params([character(len=40) :: 'NIGLOBAL = 8', 'LENLON = 800.0'])
call run_unit_test_driver(collect_diag_tests, "test_MOM_ice_shelf_dynamics_diags")
call test_infra_end()

end program test_MOM_ice_shelf_dynamics_diags
