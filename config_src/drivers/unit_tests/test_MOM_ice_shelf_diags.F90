! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the diagnostics of the thermodynamics of the ice shelf.
program test_MOM_ice_shelf_diags

use MOM_ice_shelf_test_utils, only : write_shelf_input_nml
use MOM_ice_shelf_tests, only : collect_diag_tests
use MOM_test_fixture, only : set_test_diagnostics, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call write_shelf_input_nml()
call set_test_diagnostics([character(len=60) :: 'ice_shelf_model:area_shelf_h', 'ice_shelf_model:shelf_mass', &
    'ice_shelf_model:h_shelf', 'ice_shelf_model:dhdt_shelf', 'ice_shelf_model:mass_flux', 'ice_shelf_model:melt', &
    'ice_shelf_model:thermal_driving', 'ice_shelf_model:haline_driving', 'ice_shelf_model:sbdry', &
    'ice_shelf_model:u_ml', 'ice_shelf_model:v_ml', 'ice_shelf_model:exch_vel_s', 'ice_shelf_model:exch_vel_t', &
    'ice_shelf_model:tfreeze', 'ice_shelf_model:tflux_shelf', 'ice_shelf_model:ustar_shelf', &
    'ice_shelf_model:frazil'])
call test_infra_init()
call run_unit_test_driver(collect_diag_tests, "test_MOM_ice_shelf_diags")
call test_infra_end()

end program test_MOM_ice_shelf_diags
