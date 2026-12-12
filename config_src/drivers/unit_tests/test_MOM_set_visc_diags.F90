! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the diagnostics of the boundary layer viscosities, which requests them.
program test_MOM_set_visc_diags

use MOM_set_visc_diags_tests, only : collect_tests
use MOM_test_fixture, only : set_test_diagnostics, set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_diagnostics([character(len=60) :: 'ocean_model:bbl_thick_u', 'ocean_model:kv_bbl_u', &
    'ocean_model:bbl_u', 'ocean_model:bbl_thick_v', 'ocean_model:kv_bbl_v', 'ocean_model:bbl_v', &
    'ocean_model:Rayleigh_u', 'ocean_model:Rayleigh_v', 'ocean_model:nkml_visc_u', 'ocean_model:nkml_visc_v'])
call test_infra_init()
call set_test_grid_params([character(len=40) :: 'NIGLOBAL = 6', 'NJGLOBAL = 8', 'NIHALO = 3', 'NJHALO = 3', &
                          'LENLON = 600.0', 'LENLAT = 800.0', 'F_0 = 1.0e-4', 'BETA = 0.0'])
call run_unit_test_driver(collect_tests, "test_MOM_set_visc_diags")
call test_infra_end()

end program test_MOM_set_visc_diags
