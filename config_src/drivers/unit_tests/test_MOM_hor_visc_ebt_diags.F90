! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the diagnostics of the horizontal viscosity of the MEKE backscatter, which requests them.
program test_MOM_hor_visc_ebt_diags

use MOM_hor_visc_diags_tests, only : collect_ebt_tests
use MOM_test_fixture, only : set_test_diagnostics, set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_diagnostics([character(len=60) :: 'ocean_model:visc_limit_h', 'ocean_model:visc_limit_q', &
    'ocean_model:visc_limit_h_frac', 'ocean_model:visc_limit_q_frac', 'ocean_model:visc_limit_h_flag', &
    'ocean_model:visc_limit_q_flag', 'ocean_model:BS_coeff_h', 'ocean_model:BS_coeff_q', 'ocean_model:Ahh', &
    'ocean_model:Ahq', 'ocean_model:Khh', 'ocean_model:Khq'])
call test_infra_init()
call set_test_grid_params([character(len=40) :: 'NIGLOBAL = 6', 'NJGLOBAL = 8', 'NIHALO = 3', 'NJHALO = 3', &
                          'LENLON = 600.0', 'LENLAT = 800.0', 'F_0 = 1.0e-4', 'BETA = 1.0e-11'])
call run_unit_test_driver(collect_ebt_tests, "test_MOM_hor_visc_ebt_diags")
call test_infra_end()

end program test_MOM_hor_visc_ebt_diags
