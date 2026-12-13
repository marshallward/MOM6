! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the diagnostics of the incremental update of data assimilation.
program test_MOM_oda_incupd_diags

use MOM_oda_incupd_tests, only : collect_diag_tests
use MOM_test_fixture, only : set_test_diagnostics, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_diagnostics([character(len=60) :: 'ocean_model:u_oda_inc', 'ocean_model:v_oda_inc', &
                           'ocean_model:h_oda_inc', 'ocean_model:T_oda_inc', 'ocean_model:S_oda_inc'])
call test_infra_init()
call run_unit_test_driver(collect_diag_tests, "test_MOM_oda_incupd_diags")
call test_infra_end()

end program test_MOM_oda_incupd_diags
