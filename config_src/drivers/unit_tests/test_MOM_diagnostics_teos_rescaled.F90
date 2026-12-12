! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the diagnostics of the MOM_diagnostics module for a non-Boussinesq model
!! with the TEOS10 equation of state,
!! on a beta-plane with 100 km cells, with dimensional rescaling.
program test_MOM_diagnostics_teos_rescaled

use MOM_diagnostics_diags_tests, only : collect_tests => collect_teos_tests
use MOM_test_fixture, only : set_test_diagnostics, set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_diagnostics([character(len=60) :: &
    'ocean_model:masscello', 'ocean_model:masso', 'ocean_model:thkcello', 'ocean_model:volcello', &
    'ocean_model:temp', 'ocean_model:salt', 'ocean_model:tob', 'ocean_model:sob', 'ocean_model:tosq', &
    'ocean_model:sosq', 'ocean_model:temp_layer_ave', 'ocean_model:contemp_layer_ave', &
    'ocean_model:salt_layer_ave', 'ocean_model:abssalt_layer_ave', 'ocean_model:thetaoga', &
    'ocean_model:bigthetaoga', 'ocean_model:soga', 'ocean_model:abssoga', 'ocean_model:sst_global', &
    'ocean_model:sscont_global', 'ocean_model:sss_global', 'ocean_model:ssabss_global', 'ocean_model:temp_int', &
    'ocean_model:salt_int', 'ocean_model:absscint', 'ocean_model:pfscint', 'ocean_model:scint', &
    'ocean_model:chcint', 'ocean_model:phcint', 'ocean_model:rhopot0', 'ocean_model:rhopot2', &
    'ocean_model:rhoinsitu', 'ocean_model:drho_dT', 'ocean_model:drho_dS', 'ocean_model:mass_wt', &
    'ocean_model:col_mass', 'ocean_model:pbo', 'ocean_model:SST', 'ocean_model:conSST', 'ocean_model:SSS', &
    'ocean_model:absSSS', 'ocean_model:SST_sq', 'ocean_model:SSS_sq'])
call test_infra_init()
call set_test_grid_params([character(len=40) :: 'F_0 = 1.0e-4', 'BETA = 1.0e-11', 'BOUSSINESQ = False', &
    'SEMI_BOUSSINESQ = False', &
    'Z_RESCALE_POWER = 11', 'L_RESCALE_POWER = -7', 'T_RESCALE_POWER = 5', 'H_RESCALE_POWER = -3', &
    'R_RESCALE_POWER = 4', 'Q_RESCALE_POWER = -5'])
call run_unit_test_driver(collect_tests, "test_MOM_diagnostics_teos_rescaled")
call test_infra_end()

end program test_MOM_diagnostics_teos_rescaled
