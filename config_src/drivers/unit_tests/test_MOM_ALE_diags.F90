! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the diagnostics of the ALE module.
program test_MOM_ALE_diags

use MOM_ALE_diags_tests, only : collect_tests
use MOM_test_fixture, only : set_test_diagnostics, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_diagnostics([character(len=60) :: 'ocean_model:e_preale', 'ocean_model:dzRegrid', &
    'ocean_model:vert_remap_h', 'ocean_model:vert_remap_h_tendency', 'ocean_model:ale_u2', 'ocean_model:ale_v2', &
    'ocean_model:T_tendency_vert_remap', 'ocean_model:Th_tendency_vert_remap', &
    'ocean_model:Th_tendency_vert_remap_2d'])
call test_infra_init()
call run_unit_test_driver(collect_tests, "test_MOM_ALE_diags")
call test_infra_end()

end program test_MOM_ALE_diags
