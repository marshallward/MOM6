! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of MOM_tidal_mixing diagnostics of the CVMix Schmittner scheme.
program test_MOM_tidal_mixing_diags_schmittner

use MOM_tidal_mixing_tests, only : collect_tests => collect_schmittner_diag_tests
use MOM_test_fixture, only : set_test_grid_params, set_test_diagnostics, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_grid_params([character(len=40) :: 'SOUTHLAT = -150.0'])
call set_test_diagnostics([character(len=60) :: 'ocean_model:Schmittner_coeff', 'ocean_model:tidal_qe_md', &
    'ocean_model:N2_int', 'ocean_model:vert_dep', 'ocean_model:Kd_itides'])
call test_infra_init()
call run_unit_test_driver(collect_tests, "test_MOM_tidal_mixing_diags_schmittner")
call test_infra_end()

end program test_MOM_tidal_mixing_diags_schmittner
