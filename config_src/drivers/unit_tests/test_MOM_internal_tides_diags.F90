! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the diagnostics of the internal tides, on an 8 x 8 grid with 4 halo points.
program test_MOM_internal_tides_diags

use MOM_internal_tides_tests, only : collect_diag_tests
use MOM_test_fixture, only : set_test_diagnostics, set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_diagnostics([character(len=60) :: 'ocean_model:ITide_tot_En', 'ocean_model:ITide_tot_leak_loss', &
    'ocean_model:ITide_tot_quad_loss', 'ocean_model:ITide_tot_itidal_loss', 'ocean_model:ITide_tot_Froude_loss', &
    'ocean_model:ITide_tot_residual_loss', 'ocean_model:ITide_tot_allprocesses_loss', &
    'ocean_model:cn1', 'ocean_model:cn_mode1', 'ocean_model:TKE_itidal_input_freq1', &
    'ocean_model:Itide_En_freq1_mode1', 'ocean_model:Itide_En_ang_freq1_mode1', &
    'ocean_model:Itide_wavedrag_loss_freq1_mode1', 'ocean_model:Itide_leak_loss_freq1_mode1', &
    'ocean_model:Itide_quad_loss_freq1_mode1', 'ocean_model:Itide_froude_loss_freq1_mode1', &
    'ocean_model:Itide_residual_loss_freq1_mode1', 'ocean_model:Itide_allprocesses_loss_freq1_mode1', &
    'ocean_model:Itide_wavedrag_loss_ang_freq1_mode1', 'ocean_model:Itide_Ub_freq1_mode1', &
    'ocean_model:Itide_cp_freq1_mode1', 'ocean_model:ITide_drag_freq1_mode1', &
    'ocean_model:Itide_Ustruct_mode1', 'ocean_model:Itide_Wstruct_mode1', 'ocean_model:Itide_int_w2_mode1', &
    'ocean_model:Itide_int_U2_mode1', 'ocean_model:Itide_int_N2w2_mode1', 'ocean_model:refl_angle', &
    'ocean_model:refl_pref', 'ocean_model:trans', 'ocean_model:residual', &
    'ocean_model:land_mask'])
call test_infra_init()
call set_test_grid_params([character(len=40) :: 'NIGLOBAL = 8', 'NJGLOBAL = 8', 'NIHALO = 4', 'NJHALO = 4', &
                          'LENLON = 800.0', 'LENLAT = 800.0'])
call run_unit_test_driver(collect_diag_tests, "test_MOM_internal_tides_diags")
call test_infra_end()

end program test_MOM_internal_tides_diags
