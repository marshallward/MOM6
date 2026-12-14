! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the diagnostics of the Coriolis and advection terms, with the no-slip
!! boundary condition, which also sets the vorticity of the Stokes drift at the boundaries.
program test_MOM_CoriolisAdv_diags_noslip

use MOM_CoriolisAdv_diags_tests, only : collect_tests, diag_no_slip
use MOM_test_fixture, only : set_test_diagnostics, set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_diagnostics([character(len=60) :: 'ocean_model:RV', 'ocean_model:PV', 'ocean_model:gKEu', &
    'ocean_model:gKEv', 'ocean_model:rvxu', 'ocean_model:rvxv', 'ocean_model:CAu_Stokes', 'ocean_model:CAv_Stokes', &
    'ocean_model:hf_gKEu_2d', 'ocean_model:hf_gKEv_2d', 'ocean_model:h_gKEu', 'ocean_model:h_gKEv', &
    'ocean_model:intz_gKEu_2d', 'ocean_model:intz_gKEv_2d', 'ocean_model:hf_rvxu_2d', 'ocean_model:hf_rvxv_2d', &
    'ocean_model:h_rvxu', 'ocean_model:h_rvxv', 'ocean_model:intz_rvxu_2d', 'ocean_model:intz_rvxv_2d'])
call test_infra_init()
diag_no_slip = .true.
call set_test_grid_params([character(len=40) :: 'NIGLOBAL = 8', 'NJGLOBAL = 6', 'NIHALO = 4', 'NJHALO = 4', &
                          'LENLON = 800.0', 'LENLAT = 600.0', 'F_0 = 1.0e-4', 'BETA = 1.0e-11'])
call run_unit_test_driver(collect_tests, "test_MOM_CoriolisAdv_diags_noslip")
call test_infra_end()

end program test_MOM_CoriolisAdv_diags_noslip
