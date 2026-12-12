! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the diagnostics of the surface wave interface.
program test_MOM_wave_interface_diags

use MOM_wave_interface_tests, only : collect_diag_tests
use MOM_test_fixture, only : set_test_diagnostics, set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_diagnostics([character(len=60) :: 'ocean_model:surface_stokes_x', 'ocean_model:surface_stokes_y', &
    'ocean_model:3d_stokes_x', 'ocean_model:3d_stokes_y', 'ocean_model:dudt_Stokes', 'ocean_model:dvdt_Stokes', &
    'ocean_model:3d_stokes_x_from_ddt', 'ocean_model:3d_stokes_y_from_ddt', 'ocean_model:PFu_Stokes', &
    'ocean_model:PFv_Stokes', 'ocean_model:P_deltaStokes_i', 'ocean_model:P_deltaStokes_L'])
call test_infra_init()
call set_test_grid_params([character(len=40) :: 'F_0 = 1.5e-3'])
call run_unit_test_driver(collect_diag_tests, "test_MOM_wave_interface_diags")
call test_infra_end()

end program test_MOM_wave_interface_diags
