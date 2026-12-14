! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the diagnostics of the diapycnal diffusivity driver in MOM_set_diffusivity.
program test_MOM_set_diffusivity_diags

use MOM_set_diffusivity_tests, only : collect_tests => collect_diag_tests
use MOM_test_fixture, only : set_test_diagnostics, set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_grid_params([character(len=40) :: 'F_0 = 1.0e-4'])
call set_test_diagnostics([character(len=60) :: 'ocean_model:Kd_BBL', 'ocean_model:Kd_bkgnd', &
                           'ocean_model:Kv_bkgnd', 'ocean_model:Kd_layer', 'ocean_model:KT_extra', &
                           'ocean_model:KS_extra', 'ocean_model:Kd_user'])
call test_infra_init()
call run_unit_test_driver(collect_tests, "test_MOM_set_diffusivity_diags")
call test_infra_end()

end program test_MOM_set_diffusivity_diags
