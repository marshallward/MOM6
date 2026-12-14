! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for further unit tests of the diabatic driver in layered mode, which request the diagnostics of the
!! entrainment and the diapycnal accelerations.
program test_MOM_diabatic_layered_more_diags_rescaled

use MOM_diabatic_layered_more_tests, only : collect_tests => collect_diag_tests
use MOM_test_fixture, only : set_test_diagnostics, set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_grid_params([character(len=40) :: 'F_0 = 1.0e-4', 'COORD_CONFIG = "layer_ref"'], rescaled=.true.)
call set_test_diagnostics([character(len=60) :: 'ocean_model:wd', 'ocean_model:dudt_dia', 'ocean_model:dvdt_dia', &
    'ocean_model:hf_dudt_dia_2d', 'ocean_model:hf_dvdt_dia_2d', 'ocean_model:Tflx_dia_diff', &
    'ocean_model:Tflx_dia_adv', 'ocean_model:Sflx_dia_diff', 'ocean_model:Sflx_dia_adv', &
    'ocean_model:Kd_interface', 'ocean_model:Kd_heat', 'ocean_model:Kd_salt', 'ocean_model:ea', 'ocean_model:eb', &
    'ocean_model:N2_diabatic', 'ocean_model:Bflx_dia_diff', 'ocean_model:diabatic_diff_temp_tendency', &
    'ocean_model:boundary_forcing_temp_tendency'])
call test_infra_init()
call run_unit_test_driver(collect_tests, "test_MOM_diabatic_layered_more_diags_rescaled")
call test_infra_end()

end program test_MOM_diabatic_layered_more_diags_rescaled
