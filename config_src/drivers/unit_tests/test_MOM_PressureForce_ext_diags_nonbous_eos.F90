! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the tidal and self-attraction and loading diagnostics of the finite volume pressure force, variant 6
program test_MOM_PressureForce_ext_diags_nonbous_eos

use MOM_PressureForce_ext_diags_tests, only : collect_tests, set_variant
use MOM_test_fixture, only : set_test_diagnostics, set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_diagnostics([character(len=60) :: 'ocean_model:MassWt_u', 'ocean_model:MassWt_v', &
    'ocean_model:e_sal', 'ocean_model:SAL_u', 'ocean_model:SAL_v', 'ocean_model:e_tidal', &
    'ocean_model:e_tide_eq', 'ocean_model:e_tide_sal', 'ocean_model:tides_u', 'ocean_model:tides_v'])
call test_infra_init()
call set_test_grid_params([character(len=40) :: 'NIGLOBAL = 8', 'NJGLOBAL = 6', 'NIHALO = 4', 'NJHALO = 4', &
                          'LENLON = 800.0', 'LENLAT = 600.0', 'COORD_CONFIG = "layer_ref"', &
                          'BOUSSINESQ = False', 'SEMI_BOUSSINESQ = False'])
call set_variant(6)
call run_unit_test_driver(collect_tests, "test_MOM_PressureForce_ext_diags_nonbous_eos")
call test_infra_end()

end program test_MOM_PressureForce_ext_diags_nonbous_eos
