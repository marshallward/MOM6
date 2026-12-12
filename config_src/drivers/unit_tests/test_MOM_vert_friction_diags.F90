! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the diagnostics of the vertical viscosity, which requests them.
program test_MOM_vert_friction_diags

use MOM_vert_friction_diags_tests, only : collect_tests
use MOM_test_fixture, only : set_test_diagnostics, set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_diagnostics([character(len=60) :: 'ocean_model:Kv_slow', 'ocean_model:Kv_u', 'ocean_model:Kv_v', &
    'ocean_model:Kv_gl90_u', 'ocean_model:Kv_gl90_v', 'ocean_model:au_visc', 'ocean_model:av_visc', &
    'ocean_model:au_gl90_visc', 'ocean_model:av_gl90_visc', 'ocean_model:Hu_visc', 'ocean_model:Hv_visc', &
    'ocean_model:HMLu_visc', 'ocean_model:HMLv_visc', 'ocean_model:uE_h', 'ocean_model:vE_h', &
    'ocean_model:uInc_h', 'ocean_model:vInc_h', 'ocean_model:uStk', 'ocean_model:vStk', &
    'ocean_model:Omega_tau2s', 'ocean_model:Omega_tau2w', 'ocean_model:uStk0', 'ocean_model:vStk0', &
    'ocean_model:du_dt_visc', 'ocean_model:dv_dt_visc', 'ocean_model:GLwork', 'ocean_model:du_dt_visc_gl90', &
    'ocean_model:dv_dt_visc_gl90', 'ocean_model:du_dt_str', 'ocean_model:dv_dt_str', 'ocean_model:taux_bot', &
    'ocean_model:tauy_bot', 'ocean_model:hf_du_dt_visc_2d', 'ocean_model:hf_dv_dt_visc_2d', &
    'ocean_model:h_du_dt_visc', 'ocean_model:h_dv_dt_visc', 'ocean_model:h_du_dt_str', 'ocean_model:h_dv_dt_str', &
    'ocean_model:du_dt_str_visc_rem', 'ocean_model:dv_dt_str_visc_rem'])
call test_infra_init()
call set_test_grid_params([character(len=40) :: 'F_0 = 1.0e-4', 'BETA = 1.0e-11'])
call run_unit_test_driver(collect_tests, "test_MOM_vert_friction_diags")
call test_infra_end()

end program test_MOM_vert_friction_diags
