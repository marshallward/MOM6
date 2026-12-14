! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the diagnostics of the lateral diffusion of tracers with a constant diffusivity that is
!! limited by the diffusive CFL number.
program test_MOM_tracer_hor_diff_const_diags

use MOM_tracer_hor_diff_tests, only : collect_diag_const_tests
use MOM_test_fixture, only : set_test_grid_params, set_test_diagnostics, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_diagnostics([character(len=60) :: 'ocean_model:KHTR_u', 'ocean_model:KHTR_v', &
    'ocean_model:KHTR_h', 'ocean_model:KHDT_x', 'ocean_model:KHDT_y', 'ocean_model:CFL_lateral_diff'])
call test_infra_init()
call set_test_grid_params([character(len=40) :: 'NIGLOBAL = 8', 'NJGLOBAL = 6', 'NIHALO = 4', 'NJHALO = 4', &
                          'LENLON = 800.0', 'LENLAT = 600.0'])
call run_unit_test_driver(collect_diag_const_tests, "test_MOM_tracer_hor_diff_const_diags")
call test_infra_end()

end program test_MOM_tracer_hor_diff_const_diags
