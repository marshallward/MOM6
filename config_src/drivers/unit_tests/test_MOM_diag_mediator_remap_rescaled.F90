! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the diagnostics mediator with diagnostics on other vertical coordinates, with dimensional rescaling
program test_MOM_diag_mediator_remap_rescaled

use MOM_diag_mediator_remap_tests, only : collect_tests, set_remap_grid_params, set_remap_requests
use MOM_test_fixture, only : set_test_diagnostics, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

! Remapped diagnostics are registered in the modules ocean_model_z and ocean_model_sigma, and are requested
! there so that they are written.
call set_remap_requests(remap=.true., dsamp=.false.)
call set_test_diagnostics([character(len=60) :: &
    'ocean_model:areacello', 'ocean_model:areacello_bu', 'ocean_model:volcello', &
    'ocean_model_z:dz_TLc', 'ocean_model_z:dz_TLp', 'ocean_model_z:dz_Ti', 'ocean_model_z:dz_CuL', &
    'ocean_model_z:dz_CvL', 'ocean_model_z:dz_ext', 'ocean_model_z:dz_alt', &
    'ocean_model_z:dz_BL', 'ocean_model_z:dz_Bi', &
    'ocean_model_z:dz_extB', &
    'ocean_model_z:dz_Cui', 'ocean_model_z:dz_Cvi', 'ocean_model_z:dz_extu', &
    'ocean_model_z:dz_extv', 'ocean_model_z:dz_TLp_xyave', 'ocean_model_z:dz_CuL_xyave', 'ocean_model_z:dz_CvL_xyave', &
    'ocean_model_z:dz_extu_xyave', 'ocean_model_z:dz_extv_xyave', &
    'ocean_model_z:dz_Ti_xyave', 'ocean_model_z:dz_Cui_xyave', 'ocean_model_z:dz_Cvi_xyave', &
    'ocean_model_z:dz_ext_xyave', 'ocean_model_sigma:ds_TLp', &
    'ocean_model_sigma:ds_Ti', 'ocean_model_sigma:ds_ext'])
call test_infra_init()
call set_remap_grid_params([character(len=40) :: 'Z_RESCALE_POWER = 11', 'L_RESCALE_POWER = -7', &
                           'T_RESCALE_POWER = 5', 'H_RESCALE_POWER = -3', 'R_RESCALE_POWER = 4'])
call run_unit_test_driver(collect_tests, "test_MOM_diag_mediator_remap_rescaled")
call test_infra_end()

end program test_MOM_diag_mediator_remap_rescaled
