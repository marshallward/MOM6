! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the diagnostics of the variable mixing coefficients, which requests all of them.
program test_MOM_lateral_mixing_coeffs_diags

use MOM_lateral_mixing_coeffs_tests, only : collect_diag_tests
use MOM_test_fixture, only : set_test_diagnostics, set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_diagnostics([character(len=60) :: 'ocean_model:SN_u', 'ocean_model:SN_v', 'ocean_model:L2u', &
    'ocean_model:L2v', 'ocean_model:Res_fn', 'ocean_model:N2_u', 'ocean_model:N2_v', 'ocean_model:S2_u', &
    'ocean_model:S2_v', 'ocean_model:dzu_Visbeck', 'ocean_model:dzv_Visbeck', 'ocean_model:dzSxN', &
    'ocean_model:dzSyN', 'ocean_model:Rd_dx', 'ocean_model:KH_u_QG', 'ocean_model:KH_v_QG', &
    'ocean_model:sqg_struct', 'ocean_model:BS_struct', 'ocean_model:khth_struct', 'ocean_model:khtr_struct', &
    'ocean_model:kdgl90_struct'])
call test_infra_init()
call set_test_grid_params([character(len=40) :: 'NIGLOBAL = 6', 'NJGLOBAL = 6', 'NIHALO = 3', 'NJHALO = 3', &
                          'LENLON = 600.0', 'LENLAT = 600.0', 'F_0 = 1.0e-4', 'BETA = 1.0e-11'])
call run_unit_test_driver(collect_diag_tests, "test_MOM_lateral_mixing_coeffs_diags")
call test_infra_end()

end program test_MOM_lateral_mixing_coeffs_diags
