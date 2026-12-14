! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the diagnostics of neutral diffusion with a diffusivity that has a vertical structure.
program test_MOM_neutral_diffusion_diags_vstruct

use MOM_neutral_diffusion_diags_tests, only : collect_tests => collect_tests_vstruct
use MOM_test_fixture, only : set_test_diagnostics, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_diagnostics([character(len=60) :: 'ocean_model:tr_diffx_2d', 'ocean_model:tr_diffy_2d', &
    'ocean_model:tr_dfxy_cont_tendency', 'ocean_model:tr_dfxy_cont_tendency_2d', &
    'ocean_model:tr_dfxy_conc_tendency'])
call test_infra_init()
call run_unit_test_driver(collect_tests, "test_MOM_neutral_diffusion_diags_vstruct")
call test_infra_end()

end program test_MOM_neutral_diffusion_diags_vstruct
