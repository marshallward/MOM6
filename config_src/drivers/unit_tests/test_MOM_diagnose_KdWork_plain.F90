! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the diagnostics of the work done by diapycnal diffusivities at the interfaces.
program test_MOM_diagnose_KdWork_plain

use MOM_diagnose_KdWork_diags_tests, only : collect_plain_tests
use MOM_test_fixture, only : set_test_diagnostics, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_diagnostics([character(len=60) :: &
    'ocean_model:Bflx_dia_diff', 'ocean_model:Bflx_salt_dia_diff', 'ocean_model:Bflx_temp_dia_diff', &
    'ocean_model:Bflx_dia_diff_BBL', 'ocean_model:Bflx_dia_diff_ePBL', 'ocean_model:Bflx_dia_diff_KS', &
    'ocean_model:Bflx_dia_diff_bkgnd', 'ocean_model:Bflx_dia_diff_ddiff_heat', &
    'ocean_model:Bflx_dia_diff_ddiff_salt', 'ocean_model:Bflx_dia_diff_leak', &
    'ocean_model:Bflx_dia_diff_quad', 'ocean_model:Bflx_dia_diff_itidal', &
    'ocean_model:Bflx_dia_diff_Froude', 'ocean_model:Bflx_dia_diff_slope', &
    'ocean_model:Bflx_dia_diff_lowmode', 'ocean_model:Bflx_dia_diff_Niku', &
    'ocean_model:Bflx_dia_diff_itides'])
call test_infra_init()
call run_unit_test_driver(collect_plain_tests, "test_MOM_diagnose_KdWork_plain")
call test_infra_end()

end program test_MOM_diagnose_KdWork_plain
