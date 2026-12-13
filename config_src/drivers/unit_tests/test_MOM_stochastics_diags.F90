! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the diagnostics of the stochastics interface.
program test_MOM_stochastics_diags

use MOM_stochastics_tests, only : collect_diag_tests
use MOM_test_fixture, only : set_test_diagnostics, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_diagnostics([character(len=60) :: 'ocean_model:skeb_taper_u', 'ocean_model:skeb_taper_v', &
                           'ocean_model:skeb_pattern', 'ocean_model:skebu', 'ocean_model:skebv', &
                           'ocean_model:skeb_amp', 'ocean_model:psi'])
call test_infra_init()
call run_unit_test_driver(collect_diag_tests, "test_MOM_stochastics_diags")
call test_infra_end()

end program test_MOM_stochastics_diags
