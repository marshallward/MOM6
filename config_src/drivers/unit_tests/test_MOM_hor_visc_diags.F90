! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the diagnostics of the viscosities of the Smagorinsky viscosities, which requests them.
program test_MOM_hor_visc_diags

use MOM_hor_visc_diags_tests, only : collect_tests
use MOM_test_fixture, only : set_test_diagnostics, set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_diagnostics([character(len=60) :: 'ocean_model:NoSt', 'ocean_model:ShSt', 'ocean_model:diffu', &
    'ocean_model:diffv', 'ocean_model:hf_diffu_2d', 'ocean_model:hf_diffv_2d', 'ocean_model:h_diffu', &
    'ocean_model:h_diffv', 'ocean_model:intz_diffu_2d', 'ocean_model:intz_diffv_2d', 'ocean_model:diffu_visc_rem', &
    'ocean_model:diffv_visc_rem', 'ocean_model:Ahh', 'ocean_model:Ahq', 'ocean_model:grid_Re_Ah', 'ocean_model:Khh', &
    'ocean_model:Khq', 'ocean_model:grid_Re_Kh', 'ocean_model:vort_xy_q', 'ocean_model:div_xx_h', &
    'ocean_model:sh_xy_q', 'ocean_model:sh_xx_h', 'ocean_model:FrictWork', 'ocean_model:FrictWorkIntz', &
    'ocean_model:FrictWork_bh', 'ocean_model:FrictWorkIntz_bh'])
call test_infra_init()
call set_test_grid_params([character(len=40) :: 'NIGLOBAL = 6', 'NJGLOBAL = 8', 'NIHALO = 3', 'NJHALO = 3', &
                          'LENLON = 600.0', 'LENLAT = 800.0', 'F_0 = 1.0e-4', 'BETA = 1.0e-11'])
call run_unit_test_driver(collect_tests, "test_MOM_hor_visc_diags")
call test_infra_end()

end program test_MOM_hor_visc_diags
