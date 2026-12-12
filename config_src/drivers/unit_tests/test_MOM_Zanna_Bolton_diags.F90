! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the diagnostics of the Zanna-Bolton closure, which requests all of them.
program test_MOM_Zanna_Bolton_diags

use MOM_Zanna_Bolton_tests, only : collect_diag_tests
use MOM_test_fixture, only : set_test_diagnostics, set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_diagnostics([character(len=60) :: 'ocean_model:ZB2020u', 'ocean_model:ZB2020v', &
    'ocean_model:KE_ZB2020', 'ocean_model:Txx', 'ocean_model:Tyy', 'ocean_model:Txy', 'ocean_model:c_diss'])
call test_infra_init()
call set_test_grid_params([character(len=40) :: 'NIGLOBAL = 6', 'NJGLOBAL = 8', 'NIHALO = 3', 'NJHALO = 3', &
                          'LENLON = 600.0', 'LENLAT = 800.0', 'F_0 = 1.0e-4', 'BETA = 1.0e-11'])
call run_unit_test_driver(collect_diag_tests, "test_MOM_Zanna_Bolton_diags")
call test_infra_end()

end program test_MOM_Zanna_Bolton_diags
