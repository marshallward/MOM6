! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the diagnostics of the internal tide energy input in MOM_internal_tide_input.
program test_MOM_int_tide_input_diags

use MOM_int_tide_input_tests, only : collect_tests => collect_diag_tests
use MOM_test_fixture, only : set_test_grid_params, set_test_diagnostics, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_diagnostics([character(len=60) :: 'ocean_model:TKE_itidal_itide_freq1', &
    'ocean_model:TKE_itidal_itide_freq2', 'ocean_model:Nb_itide', 'ocean_model:N2_b_itide'])
call test_infra_init()
call run_unit_test_driver(collect_tests, "test_MOM_int_tide_input_diags")
call test_infra_end()

end program test_MOM_int_tide_input_diags
