! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the diagnostics of the energetic PBL parameterization.
program test_MOM_energetic_PBL_diags

use MOM_energetic_PBL_diags_tests, only : collect_tests
use MOM_test_fixture, only : set_test_diagnostics, set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_diagnostics([character(len=60) :: &
    'ocean_model:Kd_ePBL_col_by_col', 'ocean_model:ePBL_h_ML', 'ocean_model:h_ML', 'ocean_model:ePBL_ustar', &
    'ocean_model:ePBL_bflx', 'ocean_model:ePBL_TKE_wind', 'ocean_model:ePBL_TKE_MKE', &
    'ocean_model:ePBL_TKE_conv', 'ocean_model:ePBL_TKE_forcing', 'ocean_model:ePBL_TKE_mixing', &
    'ocean_model:ePBL_TKE_mech_decay', 'ocean_model:ePBL_TKE_conv_decay', 'ocean_model:Mixing_Length', &
    'ocean_model:Velocity_Scale', 'ocean_model:MSTAR', 'ocean_model:Kd_ePBL_BBL', &
    'ocean_model:BBL_Mixing_Length', 'ocean_model:BBL_Velocity_Scale', 'ocean_model:h_BBL', &
    'ocean_model:ePBL_ustar_BBL', 'ocean_model:BBL_decay_scale', 'ocean_model:ePBL_BBL_TKE', &
    'ocean_model:ePBL_BBL_TKE_mixing', 'ocean_model:ePBL_BBL_TKE_decay', 'ocean_model:MSTAR_BBL', &
    'ocean_model:LA', 'ocean_model:LA_MOD', 'ocean_model:MSTAR_LT', 'ocean_model:ePBL_opt_diff_Kd_ePBL', &
    'ocean_model:ePBL_opt_maxdiff_Kd_ePBL', 'ocean_model:ePBL_opt_diff_h_ML'])
call test_infra_init()
call set_test_grid_params([character(len=40) :: 'F_0 = 1.0e-4'])
call run_unit_test_driver(collect_tests, "test_MOM_energetic_PBL_diags")
call test_infra_end()

end program test_MOM_energetic_PBL_diags
