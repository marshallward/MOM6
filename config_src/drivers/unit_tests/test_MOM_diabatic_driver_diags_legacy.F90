! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the diagnostics of the legacy diabatic driver.
program test_MOM_diabatic_driver_diags_legacy

use MOM_diabatic_driver_tests, only : collect_tests => collect_diag_legacy_tests
use MOM_test_fixture, only : set_test_diagnostics, set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_grid_params([character(len=40) :: 'F_0 = 1.0e-4'])
call set_test_diagnostics([character(len=60) :: 'ocean_model:ea_t', 'ocean_model:eb_t', 'ocean_model:ea_s', &
    'ocean_model:eb_s', 'ocean_model:ea', 'ocean_model:eb', 'ocean_model:Tflx_dia_diff', &
    'ocean_model:Sflx_dia_diff', 'ocean_model:N2_diabatic', 'ocean_model:N2_temp_diabatic', &
    'ocean_model:N2_salt_diabatic', 'ocean_model:MLD_003', 'ocean_model:mlotstsq', 'ocean_model:MLD_0125', &
    'ocean_model:MLD_EN1', 'ocean_model:MLD_EN2', 'ocean_model:MLD_EN3', 'ocean_model:BMLD_EN1', &
    'ocean_model:BMLD_EN2', 'ocean_model:BMLD_EN3', 'ocean_model:subML_N2', 'ocean_model:MLD_user', &
    'ocean_model:MLD_003_refZ', 'ocean_model:MLD_003_refRho', 'ocean_model:u_predia', 'ocean_model:v_predia', &
    'ocean_model:h_predia', 'ocean_model:e_predia', 'ocean_model:temp_predia', 'ocean_model:salt_predia', &
    'ocean_model:Kd_interface', 'ocean_model:Kd_ePBL', 'ocean_model:Kd_heat', 'ocean_model:Kd_salt', &
    'ocean_model:diabatic_diff_h', 'ocean_model:diabatic_diff_temp_tendency', &
    'ocean_model:diabatic_diff_saln_tendency', 'ocean_model:diabatic_heat_tendency', &
    'ocean_model:diabatic_salt_tendency', 'ocean_model:diabatic_heat_tendency_2d', &
    'ocean_model:diabatic_salt_tendency_2d', 'ocean_model:boundary_forcing_h', &
    'ocean_model:boundary_forcing_h_tendency', 'ocean_model:boundary_forcing_temp_tendency', &
    'ocean_model:boundary_forcing_saln_tendency', 'ocean_model:boundary_forcing_heat_tendency', &
    'ocean_model:boundary_forcing_salt_tendency', 'ocean_model:boundary_forcing_heat_tendency_2d', &
    'ocean_model:boundary_forcing_salt_tendency_2d', 'ocean_model:frazil_h', 'ocean_model:frazil_temp_tendency', &
    'ocean_model:frazil_heat_tendency', 'ocean_model:frazil_heat_tendency_2d', 'ocean_model:Bflx_dia_diff', &
    'ocean_model:Bflx_dia_diff_dz', 'ocean_model:Bflx_dia_diff_idz', 'ocean_model:Bflx_dia_diff_ePBL', &
    'ocean_model:Bflx_dia_diff_bkgnd', 'ocean_model:Bflx_salt_dia_diff', 'ocean_model:Bflx_temp_dia_diff'])
call test_infra_init()
call run_unit_test_driver(collect_tests, "test_MOM_diabatic_driver_diags_legacy")
call test_infra_end()

end program test_MOM_diabatic_driver_diags_legacy
