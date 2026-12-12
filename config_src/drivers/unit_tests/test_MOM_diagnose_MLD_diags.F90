! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the diagnostics of the mixed layer depth diagnostics.
program test_MOM_diagnose_MLD_diags

use MOM_diagnose_MLD_diags_tests, only : collect_tests
use MOM_test_fixture, only : set_test_diagnostics, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_diagnostics([character(len=60) :: 'ocean_model:MLD_t', 'ocean_model:N2_t', &
    'ocean_model:MLD_sq_t', 'ocean_model:ref_z_t', 'ocean_model:ref_rho_t', 'ocean_model:MLD_e1_t', &
    'ocean_model:MLD_e2_t', 'ocean_model:MLD_e3_t'])
call test_infra_init()
call run_unit_test_driver(collect_tests, "test_MOM_diagnose_MLD_diags")
call test_infra_end()

end program test_MOM_diagnose_MLD_diags
