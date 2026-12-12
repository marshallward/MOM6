! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the diagnostics of the MOM_diagnostics module, which requests all of them, on a
!! beta-plane with 100 km cells, with dimensional rescaling so that the diagnostics in MKS units are checked not to
!! depend on the units.
program test_MOM_diagnostics_diags_rescaled

use MOM_diagnostics_diags_tests, only : collect_tests
use MOM_test_fixture, only : set_test_diagnostics, set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_diagnostics([character(len=60) :: &
    'ocean_model:masscello', 'ocean_model:masso', 'ocean_model:thkcello', 'ocean_model:h_pre_sync', &
    'ocean_model:volcello', 'ocean_model:tob', 'ocean_model:sob', 'ocean_model:tosq', 'ocean_model:sosq', &
    'ocean_model:temp_layer_ave', 'ocean_model:salt_layer_ave', 'ocean_model:thetaoga', 'ocean_model:soga', &
    'ocean_model:sst_global', 'ocean_model:sss_global', 'ocean_model:temp_int', 'ocean_model:salt_int', &
    'ocean_model:absscint', 'ocean_model:pfscint', 'ocean_model:scint', 'ocean_model:chcint', &
    'ocean_model:phcint', 'ocean_model:t20d', 'ocean_model:t17d', 'ocean_model:u', 'ocean_model:v', &
    'ocean_model:usq', 'ocean_model:vsq', 'ocean_model:uv', 'ocean_model:h', 'ocean_model:e', 'ocean_model:e_D', &
    'ocean_model:Rml', 'ocean_model:Rho_cv', 'ocean_model:rhopot0', 'ocean_model:rhopot2', &
    'ocean_model:rhoinsitu', 'ocean_model:drho_dT', 'ocean_model:drho_dS', 'ocean_model:dudt', &
    'ocean_model:dvdt', 'ocean_model:dhdt', 'ocean_model:hf_dudt_2d', 'ocean_model:hf_dvdt_2d', &
    'ocean_model:h_du_dt', 'ocean_model:h_dv_dt', 'ocean_model:h_rho', 'ocean_model:uh_rho', &
    'ocean_model:vh_rho', 'ocean_model:uhGM_rho', 'ocean_model:vhGM_rho', 'ocean_model:KE', &
    'ocean_model:dKE_dt', 'ocean_model:PE_to_KE', 'ocean_model:KE_SAL', 'ocean_model:KE_tides', &
    'ocean_model:KE_BT', 'ocean_model:PE_to_KE_btbc', 'ocean_model:KE_Coradv_btbc', 'ocean_model:KE_BTPF', &
    'ocean_model:KE_BTCF', 'ocean_model:KE_BTWD', 'ocean_model:KE_Coradv', 'ocean_model:KE_adv', &
    'ocean_model:KE_visc', 'ocean_model:KE_visc_gl90', 'ocean_model:KE_stress', 'ocean_model:KE_horvisc', &
    'ocean_model:KE_dia', 'ocean_model:cg1', 'ocean_model:Rd1', 'ocean_model:CFL_cg1', 'ocean_model:CFL_cg1_x', &
    'ocean_model:CFL_cg1_y', 'ocean_model:cg_ebt', 'ocean_model:Rd_ebt', 'ocean_model:p_ebt', &
    'ocean_model:mass_wt', 'ocean_model:col_mass', 'ocean_model:col_height', 'ocean_model:pbo', 'ocean_model:bsl', &
    'ocean_model:volo', 'ocean_model:zos', 'ocean_model:zossq', 'ocean_model:SSH', 'ocean_model:ssh_ga', &
    'ocean_model:SSU', 'ocean_model:SSV', 'ocean_model:speed', 'ocean_model:ssu_east', 'ocean_model:ssv_north', &
    'ocean_model:SST', 'ocean_model:SST_sq', 'ocean_model:SSS', 'ocean_model:SSS_sq', 'ocean_model:frazil', &
    'ocean_model:salt_deficit', 'ocean_model:Heat_PmE', 'ocean_model:internal_heat', &
    'ocean_model:uhtr', 'ocean_model:vhtr', 'ocean_model:umo', 'ocean_model:vmo', 'ocean_model:umo_2d', &
    'ocean_model:vmo_2d', 'ocean_model:dynamics_h', 'ocean_model:dynamics_h_tendency', &
    'ocean_model:geolat', 'ocean_model:geolon', 'ocean_model:geolat_c', 'ocean_model:geolon_c', &
    'ocean_model:geolat_v', 'ocean_model:geolon_v', 'ocean_model:geolat_u', 'ocean_model:geolon_u', &
    'ocean_model:area_t', 'ocean_model:area_u', 'ocean_model:area_v', 'ocean_model:area_q', &
    'ocean_model:depth_ocean', 'ocean_model:wet', 'ocean_model:wet_c', 'ocean_model:wet_u', 'ocean_model:wet_v', &
    'ocean_model:Coriolis', 'ocean_model:dxt', 'ocean_model:dyt', 'ocean_model:dxCu', 'ocean_model:dyCu', &
    'ocean_model:dxCv', 'ocean_model:dyCv', 'ocean_model:dyCuo', 'ocean_model:dxCvo', 'ocean_model:sin_rot', &
    'ocean_model:cos_rot', 'ocean_model:area_t_percent', 'ocean_model:Rho_0', 'ocean_model:C_p'])
call test_infra_init()
call set_test_grid_params([character(len=40) :: 'F_0 = 1.0e-4', 'BETA = 1.0e-11', 'Z_RESCALE_POWER = 11', &
    'L_RESCALE_POWER = -7', 'T_RESCALE_POWER = 5', 'H_RESCALE_POWER = -3', 'R_RESCALE_POWER = 4', &
    'Q_RESCALE_POWER = -5'])
call run_unit_test_driver(collect_tests, "test_MOM_diagnostics_diags_rescaled")
call test_infra_end()

end program test_MOM_diagnostics_diags_rescaled
