! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of MOM_tidal_mixing diagnostics.
program test_MOM_tidal_mixing_diags

use MOM_tidal_mixing_tests, only : collect_tests => collect_diag_tests
use MOM_test_fixture, only : set_test_grid_params, set_test_diagnostics, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

! TKE_leewave is not requested, as posting it fails because its array only has the computational domain.
call set_test_diagnostics([character(len=60) :: 'ocean_model:Kd_itides', 'ocean_model:TKE_itidal', 'ocean_model:Nb', &
    'ocean_model:Fl_itides', 'ocean_model:Kd_lowmode', 'ocean_model:Fl_lowmode', 'ocean_model:Polzin_decay_scale', &
    'ocean_model:Polzin_decay_scale_scaled', 'ocean_model:N2_b', 'ocean_model:N2_meanz', 'ocean_model:Kd_Itidal_Work', &
    'ocean_model:Kd_Nikurashin_Work', 'ocean_model:Kd_Lowmode_Work', &
    'ocean_model:Kd_Nikurashin'])
call test_infra_init()
call run_unit_test_driver(collect_tests, "test_MOM_tidal_mixing_diags")
call test_infra_end()

end program test_MOM_tidal_mixing_diags
