! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the diagnostics of the unsplit RK2 stepper, on an 8 x 6 grid with 4 halo points.
program test_MOM_dynamics_unsplit_RK2_diags

use MOM_dynamics_tests, only : collect_unsplit_RK2_diag_tests
use MOM_test_fixture, only : set_test_diagnostics, set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_diagnostics([character(len=60) :: 'ocean_model:uh', 'ocean_model:vh', 'ocean_model:CAu', &
    'ocean_model:CAv', 'ocean_model:PFu', 'ocean_model:PFv', 'ocean_model:ueffA', 'ocean_model:veffA'])
call test_infra_init()
call set_test_grid_params([character(len=40) :: 'NIGLOBAL = 8', 'NJGLOBAL = 6', 'NIHALO = 4', 'NJHALO = 4', &
                          'LENLON = 800.0', 'LENLAT = 600.0'])
call run_unit_test_driver(collect_unsplit_RK2_diag_tests, "test_MOM_dynamics_unsplit_RK2_diags")
call test_infra_end()

end program test_MOM_dynamics_unsplit_RK2_diags
