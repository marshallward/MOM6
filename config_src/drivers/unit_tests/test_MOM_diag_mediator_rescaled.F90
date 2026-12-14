! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit tests of the diagnostics mediator with dimensional rescaling, which checks that the
!! diagnostics that are written are in MKS units whatever the units of the model.
!!
!! The driver requests all of the diagnostics that the tests register, apart from the ones that are named
!! "unrequested", which the tests use to check what is returned for a diagnostic that is not in the diag_table.
program test_MOM_diag_mediator_rescaled

use MOM_diag_mediator_tests, only : collect_tests
use MOM_test_fixture, only : set_test_diagnostics, set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_diagnostics([character(len=60) :: &
    'ocean_model:dmr_TL', 'ocean_model:dmr_TL_xyave', 'ocean_model:dmr_TL_c', 'ocean_model:dmr_TL_c_xyave', &
    'ocean_model:dmr_BL', 'ocean_model:dmr_CuL', 'ocean_model:dmr_CvL', 'ocean_model:dmr_Ti', &
    'ocean_model:dmr_Bi', 'ocean_model:dmr_Cui', 'ocean_model:dmr_Cvi', 'ocean_model:dmr_T1', &
    'ocean_model:dmr_B1', 'ocean_model:dmr_Cu1', 'ocean_model:dmr_Cv1', 'ocean_model:dmr_ZL', &
    'ocean_model:dmr_scalar', 'ocean_model:dmr_scalar_c', 'ocean_model:dmr_scalar_axes', &
    'ocean_model:dmr_scalar_alias_only_c', 'ocean_model:dmr_static_alias_only_c', &
    'ocean_model:dmr_static', 'ocean_model:dmr_static_c', 'ocean_model:dmr_obsolete', &
    'ocean_model:volcello', &
    'ocean_model:dmr_area_t', 'ocean_model:dmr_area_q', 'ocean_model:dmr_with_measures_TL', &
    'ocean_model:dmr_with_measures_B1', 'ocean_model:dmr_with_measures_BL', &
    'ocean_model:dmo_TL', 'ocean_model:dmo_TL_xyave', 'ocean_model:dmo_BL', 'ocean_model:dmo_CuL', &
    'ocean_model:dmo_CvL', 'ocean_model:dmo_Ti', 'ocean_model:dmo_Bi', 'ocean_model:dmo_Cui', &
    'ocean_model:dmo_Cvi', 'ocean_model:dmo_T1', 'ocean_model:dmo_T1c', 'ocean_model:dmo_B1', &
    'ocean_model:dmo_Cu1', 'ocean_model:dmo_Cv1', 'ocean_model:dmo_ZL', 'ocean_model:dmo_scalar', &
    'ocean_model:dmo_scalar_c', 'ocean_model:dmo_static', 'ocean_model:dmo_noop', 'ocean_model:dmo_conv', &
    'ocean_model:dmo_conv_c', 'ocean_model:dmo_mask3', 'ocean_model:dmo_mask2', 'ocean_model:dmo_piece', &
    'ocean_model:dmo_vext', 'ocean_model:dmo_pu', 'ocean_model:dmo_pv', 'ocean_model:dmo_psu', &
    'ocean_model:dmo_psv', 'ocean_model:dmo_custom', 'ocean_model:dmo_static1', &
    'ocean_model:dmo_TLc', 'ocean_model:dmo_BLc', 'ocean_model:dmo_CuLc', 'ocean_model:dmo_CvLc', &
    'ocean_model:dmo_B1c', 'ocean_model:dmo_Cu1c', 'ocean_model:dmo_Cv1c', &
    'ocean_model:dmo_point', 'ocean_model:dmo_vfalse', 'ocean_model:dmo_zpoint'])
call test_infra_init()
call set_test_grid_params(rescaled=.true.)
call run_unit_test_driver(collect_tests, "test_MOM_diag_mediator_rescaled")
call test_infra_end()

end program test_MOM_diag_mediator_rescaled
