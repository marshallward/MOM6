! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the diagnostics of the stochastic equation of state.
program test_MOM_stoch_eos_diags

use MOM_stoch_eos_tests, only : collect_diag_tests
use MOM_test_fixture, only : set_test_diagnostics, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_diagnostics([character(len=60) :: 'ocean_model:tvar_sgs', 'ocean_model:stoch_eos', &
                           'ocean_model:stoch_phi'])
call test_infra_init()
call run_unit_test_driver(collect_diag_tests, "test_MOM_stoch_eos_diags")
call test_infra_end()

end program test_MOM_stoch_eos_diags
