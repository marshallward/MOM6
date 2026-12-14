! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the diagnostics of the barotropic solver.
program test_MOM_barotropic_diags

use MOM_barotropic_diags_tests, only : collect_tests
use MOM_test_fixture, only : set_test_diagnostics, set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_diagnostics([character(len=60) :: 'ocean_model:PFuBT', 'ocean_model:PFvBT', &
    'ocean_model:etaPF_anom', 'ocean_model:CoruBT', 'ocean_model:CorvBT', 'ocean_model:u_accel_bt', &
    'ocean_model:v_accel_bt', 'ocean_model:ubtforce', 'ocean_model:vbtforce', 'ocean_model:ubt_dt', &
    'ocean_model:vbt_dt', 'ocean_model:eta_bt', 'ocean_model:ubt', 'ocean_model:vbt', 'ocean_model:eta_st', &
    'ocean_model:ubt_st', 'ocean_model:vbt_st', 'ocean_model:ubtav', 'ocean_model:vbtav', &
    'ocean_model:eta_cor', 'ocean_model:visc_rem_u', 'ocean_model:visc_rem_v', 'ocean_model:bt_rem_u', &
    'ocean_model:bt_rem_v', 'ocean_model:gtot_n', 'ocean_model:gtot_s', 'ocean_model:gtot_e', &
    'ocean_model:gtot_w', 'ocean_model:eta_hifreq', 'ocean_model:ubt_hifreq', 'ocean_model:vbt_hifreq', &
    'ocean_model:eta_pred_hifreq', 'ocean_model:etaPF_hifreq', 'ocean_model:uhbt_hifreq', &
    'ocean_model:vhbt_hifreq', 'ocean_model:frhatu', 'ocean_model:frhatv', 'ocean_model:frhatu1', &
    'ocean_model:frhatv1', 'ocean_model:uhbt', 'ocean_model:vhbt', 'ocean_model:BTC_FA_u_EE', &
    'ocean_model:BTC_FA_u_E0', 'ocean_model:BTC_FA_u_WW', 'ocean_model:BTC_FA_u_W0', &
    'ocean_model:BTC_ubt_EE', 'ocean_model:BTC_ubt_WW', 'ocean_model:BTC_FA_v_NN', 'ocean_model:BTC_FA_v_N0', &
    'ocean_model:BTC_FA_v_SS', 'ocean_model:BTC_FA_v_S0', 'ocean_model:BTC_vbt_NN', 'ocean_model:BTC_vbt_SS', &
    'ocean_model:uhbt0', 'ocean_model:vhbt0', 'ocean_model:BTC_FA_u_rat0', 'ocean_model:BTC_FA_v_rat0', &
    'ocean_model:BTC_FA_h_rat0'])
call test_infra_init()
call set_test_grid_params([character(len=40) :: 'NIGLOBAL = 8', 'NJGLOBAL = 6', 'NIHALO = 4', 'NJHALO = 4', &
                          'LENLON = 800.0', 'LENLAT = 600.0'])
call run_unit_test_driver(collect_tests, "test_MOM_barotropic_diags")
call test_infra_end()

end program test_MOM_barotropic_diags
