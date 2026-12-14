! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the diagnostics of the bulk mixed layer.
program test_MOM_bulk_mixed_layer_diags_one_buffer_nonbous

use MOM_bulk_mixed_layer_diags_tests, only : collect_tests_one_buffer_nonbous
use MOM_test_fixture, only : set_test_diagnostics, set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_diagnostics([character(len=60) :: 'ocean_model:h_ML', 'ocean_model:TKE_wind', &
    'ocean_model:TKE_RiBulk', 'ocean_model:TKE_conv', 'ocean_model:TKE_pen_SW', 'ocean_model:TKE_mixing', &
    'ocean_model:TKE_mech_decay', 'ocean_model:TKE_conv_decay', 'ocean_model:TKE_conv_s2', &
    'ocean_model:PE_detrain', 'ocean_model:PE_detrain2', 'ocean_model:h_miss_ML', 'ocean_model:Hs_used', &
    'ocean_model:Hs_max', 'ocean_model:Hs_min'])
call test_infra_init()
call set_test_grid_params([character(len=40) :: 'COORD_CONFIG = "layer_ref"'])
call run_unit_test_driver(collect_tests_one_buffer_nonbous, "test_MOM_bulk_mixed_layer_diags_one_buffer_nonbous")
call test_infra_end()

end program test_MOM_bulk_mixed_layer_diags_one_buffer_nonbous
