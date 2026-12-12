! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the diagnostics of the MOM_diagnostics module for a non-Boussinesq model with
!! the careful integrals for the layer thicknesses, on a beta-plane with 100 km cells, with dimensional rescaling.
program test_MOM_diagnostics_accurate_rescaled

use MOM_diagnostics_diags_tests, only : collect_tests => collect_accurate_tests
use MOM_test_fixture, only : set_test_diagnostics, set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_diagnostics([character(len=60) :: &
    'ocean_model:masscello', 'ocean_model:masso', 'ocean_model:thkcello', 'ocean_model:volcello', &
    'ocean_model:e', 'ocean_model:e_D', 'ocean_model:t20d', 'ocean_model:t17d', 'ocean_model:temp_int', &
    'ocean_model:salt_int', 'ocean_model:mass_wt', 'ocean_model:col_mass', 'ocean_model:col_height', &
    'ocean_model:pbo'])
call test_infra_init()
call set_test_grid_params([character(len=40) :: 'F_0 = 1.0e-4', 'BETA = 1.0e-11', 'BOUSSINESQ = False', &
    'SEMI_BOUSSINESQ = False', &
    'Z_RESCALE_POWER = 11', 'L_RESCALE_POWER = -7', 'T_RESCALE_POWER = 5', 'H_RESCALE_POWER = -3', &
    'R_RESCALE_POWER = 4', 'Q_RESCALE_POWER = -5'])
call run_unit_test_driver(collect_tests, "test_MOM_diagnostics_accurate_rescaled")
call test_infra_end()

end program test_MOM_diagnostics_accurate_rescaled
