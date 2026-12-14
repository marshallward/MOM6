! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the diagnostics of the barotropic solver with the older answers and a wave drag.
program test_MOM_barotropic_diags_old

use MOM_barotropic_diags_tests, only : collect_tests => collect_old_tests
use MOM_test_fixture, only : set_test_diagnostics, set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_diagnostics([character(len=60) :: 'ocean_model:PFuBT', 'ocean_model:PFvBT', 'ocean_model:etaPF_anom', &
    'ocean_model:WaveDraguBT', 'ocean_model:WaveDragvBT', 'ocean_model:CoruBT', 'ocean_model:CorvBT'])
call test_infra_init()
call set_test_grid_params([character(len=40) :: 'NIGLOBAL = 8', 'NJGLOBAL = 6', 'NIHALO = 4', 'NJHALO = 4', &
                          'LENLON = 800.0', 'LENLAT = 600.0'])
call run_unit_test_driver(collect_tests, "test_MOM_barotropic_diags_old")
call test_infra_end()

end program test_MOM_barotropic_diags_old
