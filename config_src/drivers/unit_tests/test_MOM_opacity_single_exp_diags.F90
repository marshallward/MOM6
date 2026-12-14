! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the diagnostics of the shortwave opacity with a single exponential.
program test_MOM_opacity_single_exp_diags

use MOM_opacity_diags_tests, only : collect_single_exp_tests
use MOM_test_fixture, only : set_test_diagnostics, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_diagnostics([character(len=60) :: 'ocean_model:SW_pen', 'ocean_model:SW_vis_pen', &
    'ocean_model:opac_1'])
call test_infra_init()
call run_unit_test_driver(collect_single_exp_tests, "test_MOM_opacity_single_exp_diags")
call test_infra_end()

end program test_MOM_opacity_single_exp_diags
