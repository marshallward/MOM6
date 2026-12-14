! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the scalar diagnostics of the ice sheet.
program test_MOM_ice_shelf_scalars_rescaled

use MOM_ice_shelf_test_utils, only : write_shelf_input_nml
use MOM_ice_shelf_tests, only : collect_scalar_tests
use MOM_test_fixture, only : set_test_diagnostics, set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call write_shelf_input_nml()
call set_test_diagnostics([character(len=60) :: &
    'ice_shelf_model:int_vaf', 'ice_shelf_model:int_a', 'ice_shelf_model:int_a_ground', &
    'ice_shelf_model:int_a_float', 'ice_shelf_model:int_b', 'ice_shelf_model:int_b_melt', &
    'ice_shelf_model:int_b_accum', 'ice_shelf_model:tot_area', 'ice_shelf_model:tot_area_float', &
    'ice_shelf_model:tot_area_ground', 'ice_shelf_model:int_vafdot', 'ice_shelf_model:int_adot', &
    'ice_shelf_model:int_adot_ground', 'ice_shelf_model:int_adot_float', 'ice_shelf_model:int_bdot', &
    'ice_shelf_model:int_bdot_melt', 'ice_shelf_model:int_bdot_accum', 'ice_shelf_model:int_vaf_A', &
    'ice_shelf_model:int_a_A', 'ice_shelf_model:int_a_ground_A', 'ice_shelf_model:int_a_float_A', &
    'ice_shelf_model:int_b_A', 'ice_shelf_model:int_b_melt_A', 'ice_shelf_model:int_b_accum_A', &
    'ice_shelf_model:tot_area_A', 'ice_shelf_model:tot_area_float_A', 'ice_shelf_model:tot_area_ground_A', &
    'ice_shelf_model:int_vafdot_A', 'ice_shelf_model:int_adot_A', 'ice_shelf_model:int_adot_ground_A', &
    'ice_shelf_model:int_adot_float_A', 'ice_shelf_model:int_bdot_A', 'ice_shelf_model:int_bdot_melt_A', &
    'ice_shelf_model:int_bdot_accum_A', 'ice_shelf_model:int_vaf_G', 'ice_shelf_model:int_a_G', &
    'ice_shelf_model:int_a_ground_G', 'ice_shelf_model:int_a_float_G', 'ice_shelf_model:int_b_G', &
    'ice_shelf_model:int_b_melt_G', 'ice_shelf_model:int_b_accum_G', 'ice_shelf_model:tot_area_G', &
    'ice_shelf_model:tot_area_float_G', 'ice_shelf_model:tot_area_ground_G', 'ice_shelf_model:int_vafdot_G', &
    'ice_shelf_model:int_adot_G', 'ice_shelf_model:int_adot_ground_G', 'ice_shelf_model:int_adot_float_G', &
    'ice_shelf_model:int_bdot_G', 'ice_shelf_model:int_bdot_melt_G', 'ice_shelf_model:int_bdot_accum_G', &
    'ice_shelf_model:h_shelf', 'ice_shelf_model:dhdt_shelf', 'ice_shelf_model:sfc_mass_flux', &
    'ice_shelf_model:area_shelf_h'])
call test_infra_init()
call set_test_grid_params(rescaled=.true.)
call run_unit_test_driver(collect_scalar_tests, "test_MOM_ice_shelf_scalars_rescaled")
call test_infra_end()

end program test_MOM_ice_shelf_scalars_rescaled
