! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the diagnostics of the  mixed-layer restratification.
program test_MOM_mixed_layer_restrat_diags_bodner_nonbous

use MOM_mixed_layer_restrat_diags_tests, only : collect_bodner_nonbous_tests
use MOM_test_fixture, only : set_test_diagnostics, set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_diagnostics([character(len=60) :: 'ocean_model:uhml', 'ocean_model:vhml', 'ocean_model:MLD_restrat', &
    'ocean_model:ML_buoy_restrat', 'ocean_model:udml_restrat', 'ocean_model:vdml_restrat', &
    'ocean_model:BLD_restrat', 'ocean_model:uml_restrat', 'ocean_model:vml_restrat', &
    'ocean_model:MLE_wpup', 'ocean_model:MLE_ustar', 'ocean_model:MLE_bflux', &
    'ocean_model:lf_bodner'])
call test_infra_init()
call set_test_grid_params([character(len=40) :: 'F_0 = 1.0e-4', 'BETA = 1.0e-11'])
call run_unit_test_driver(collect_bodner_nonbous_tests, "test_MOM_mixed_layer_restrat_diags_bodner_nonbous")
call test_infra_end()

end program test_MOM_mixed_layer_restrat_diags_bodner_nonbous
