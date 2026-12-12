! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the diagnostics of the auxiliary diabatic routines.
program test_MOM_diabatic_aux_diags

use MOM_diabatic_aux_tests, only : collect_diag_tests
use MOM_test_fixture, only : set_test_diagnostics, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_diagnostics([character(len=60) :: 'ocean_model:created_H', 'ocean_model:Brine_Salt_Increment', &
    'ocean_model:rsdoabsorb', 'ocean_model:rsdo', 'ocean_model:nonpenSW'])
call test_infra_init()
call run_unit_test_driver(collect_diag_tests, "test_MOM_diabatic_aux_diags")
call test_infra_end()

end program test_MOM_diabatic_aux_diags
