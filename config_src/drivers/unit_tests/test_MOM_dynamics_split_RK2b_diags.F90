! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the diagnostics of the split RK2b stepper, on an 8 x 6 grid with 4 halo points.
program test_MOM_dynamics_split_RK2b_diags

use MOM_dynamics_tests, only : collect_split_RK2b_diag_tests
use MOM_test_fixture, only : set_test_diagnostics, set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_diagnostics([character(len=60) :: 'ocean_model:uh', 'ocean_model:vh', 'ocean_model:CAu', &
    'ocean_model:CAv', 'ocean_model:PFu', 'ocean_model:PFv', 'ocean_model:ueffA', 'ocean_model:veffA', &
    'ocean_model:deta_dt', 'ocean_model:uav', 'ocean_model:vav', 'ocean_model:u_BT_accel', 'ocean_model:v_BT_accel', &
    'ocean_model:hf_PFu_2d', 'ocean_model:hf_PFv_2d', 'ocean_model:h_PFu', 'ocean_model:h_PFv', &
    'ocean_model:intz_PFu_2d', 'ocean_model:intz_PFv_2d', 'ocean_model:hf_CAu_2d', 'ocean_model:hf_CAv_2d', &
    'ocean_model:h_CAu', 'ocean_model:h_CAv', 'ocean_model:intz_CAu_2d', 'ocean_model:intz_CAv_2d', &
    'ocean_model:hf_u_BT_accel_2d', 'ocean_model:hf_v_BT_accel_2d', 'ocean_model:h_u_BT_accel', &
    'ocean_model:h_v_BT_accel', 'ocean_model:intz_u_BT_accel_2d', 'ocean_model:intz_v_BT_accel_2d', &
    'ocean_model:PFu_visc_rem', 'ocean_model:PFv_visc_rem', 'ocean_model:CAu_visc_rem', &
    'ocean_model:CAv_visc_rem', 'ocean_model:u_BT_accel_visc_rem', 'ocean_model:v_BT_accel_visc_rem'])
call test_infra_init()
call set_test_grid_params([character(len=40) :: 'NIGLOBAL = 8', 'NJGLOBAL = 6', 'NIHALO = 4', 'NJHALO = 4', &
                          'LENLON = 800.0', 'LENLAT = 600.0'])
call run_unit_test_driver(collect_split_RK2b_diag_tests, "test_MOM_dynamics_split_RK2b_diags")
call test_infra_end()

end program test_MOM_dynamics_split_RK2b_diags
