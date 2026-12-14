! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the diagnostics of the work done by diapycnal diffusivities.
program test_MOM_diagnose_KdWork_diags

use MOM_diagnose_KdWork_diags_tests, only : collect_tests
use MOM_test_fixture, only : set_test_diagnostics, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_diagnostics([character(len=60) :: &
    'ocean_model:Bflx_dia_diff', 'ocean_model:Bflx_dia_diff_BBL', &
    'ocean_model:Bflx_dia_diff_Froude', 'ocean_model:Bflx_dia_diff_KS', &
    'ocean_model:Bflx_dia_diff_Niku', 'ocean_model:Bflx_dia_diff_bkgnd', &
    'ocean_model:Bflx_dia_diff_ddiff_heat', 'ocean_model:Bflx_dia_diff_ddiff_salt', &
    'ocean_model:Bflx_dia_diff_dz', 'ocean_model:Bflx_dia_diff_dz_BBL', &
    'ocean_model:Bflx_dia_diff_dz_Froude', 'ocean_model:Bflx_dia_diff_dz_KS', &
    'ocean_model:Bflx_dia_diff_dz_Niku', 'ocean_model:Bflx_dia_diff_dz_bkgnd', &
    'ocean_model:Bflx_dia_diff_dz_ddiff_heat', 'ocean_model:Bflx_dia_diff_dz_ddiff_salt', &
    'ocean_model:Bflx_dia_diff_dz_ePBL', 'ocean_model:Bflx_dia_diff_dz_itidal', &
    'ocean_model:Bflx_dia_diff_dz_itides', 'ocean_model:Bflx_dia_diff_dz_leak', &
    'ocean_model:Bflx_dia_diff_dz_lowmode', 'ocean_model:Bflx_dia_diff_dz_quad', &
    'ocean_model:Bflx_dia_diff_dz_slope', 'ocean_model:Bflx_dia_diff_ePBL', &
    'ocean_model:Bflx_dia_diff_idV', 'ocean_model:Bflx_dia_diff_idV_BBL', &
    'ocean_model:Bflx_dia_diff_idV_Froude', 'ocean_model:Bflx_dia_diff_idV_KS', &
    'ocean_model:Bflx_dia_diff_idV_Niku', 'ocean_model:Bflx_dia_diff_idV_bkgnd', &
    'ocean_model:Bflx_dia_diff_idV_ddiff_heat', 'ocean_model:Bflx_dia_diff_idV_ddiff_salt', &
    'ocean_model:Bflx_dia_diff_idV_ePBL', 'ocean_model:Bflx_dia_diff_idV_itidal', &
    'ocean_model:Bflx_dia_diff_idV_itides', 'ocean_model:Bflx_dia_diff_idV_leak', &
    'ocean_model:Bflx_dia_diff_idV_lowmode', 'ocean_model:Bflx_dia_diff_idV_quad', &
    'ocean_model:Bflx_dia_diff_idV_slope', 'ocean_model:Bflx_dia_diff_idz', &
    'ocean_model:Bflx_dia_diff_idz_BBL', 'ocean_model:Bflx_dia_diff_idz_Froude', &
    'ocean_model:Bflx_dia_diff_idz_KS', 'ocean_model:Bflx_dia_diff_idz_Niku', &
    'ocean_model:Bflx_dia_diff_idz_bkgnd', 'ocean_model:Bflx_dia_diff_idz_ddiff_heat', &
    'ocean_model:Bflx_dia_diff_idz_ddiff_salt', 'ocean_model:Bflx_dia_diff_idz_ePBL', &
    'ocean_model:Bflx_dia_diff_idz_itidal', 'ocean_model:Bflx_dia_diff_idz_itides', &
    'ocean_model:Bflx_dia_diff_idz_leak', 'ocean_model:Bflx_dia_diff_idz_lowmode', &
    'ocean_model:Bflx_dia_diff_idz_quad', 'ocean_model:Bflx_dia_diff_idz_slope', &
    'ocean_model:Bflx_dia_diff_itidal', 'ocean_model:Bflx_dia_diff_itides', &
    'ocean_model:Bflx_dia_diff_leak', 'ocean_model:Bflx_dia_diff_lowmode', &
    'ocean_model:Bflx_dia_diff_quad', 'ocean_model:Bflx_dia_diff_slope', &
    'ocean_model:Bflx_salt_dia_diff', 'ocean_model:Bflx_salt_dia_diff_dz', &
    'ocean_model:Bflx_salt_dia_diff_idV', 'ocean_model:Bflx_salt_dia_diff_idz', &
    'ocean_model:Bflx_temp_dia_diff', 'ocean_model:Bflx_temp_dia_diff_dz', &
    'ocean_model:Bflx_temp_dia_diff_idV', 'ocean_model:Bflx_temp_dia_diff_idz'])
call test_infra_init()
call run_unit_test_driver(collect_tests, "test_MOM_diagnose_KdWork_diags")
call test_infra_end()

end program test_MOM_diagnose_KdWork_diags
