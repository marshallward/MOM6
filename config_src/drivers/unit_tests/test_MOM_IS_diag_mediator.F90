! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the tests of the diagnostics mediator of the ice shelf.
!!
!! The driver requests all of the diagnostics that the tests register, apart from the ones that are named
!! "unrequested", which the tests use to check what is returned for a diagnostic that is not in the diag_table.
program test_MOM_IS_diag_mediator

use MOM_IS_diag_mediator_tests, only : collect_tests
use MOM_ice_shelf_test_utils, only : write_shelf_input_nml
use MOM_test_fixture, only : set_test_diagnostics, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call write_shelf_input_nml()
call set_test_diagnostics([character(len=60) :: &
    'ice_shelf_model:isdm_area_t', 'ice_shelf_model:isdm_area_q', 'ice_shelf_model:isdm_T', &
    'ice_shelf_model:isdm_B', 'ice_shelf_model:isdm_Cu', 'ice_shelf_model:isdm_Cv', 'ice_shelf_model:isdm_Tc', &
    'ice_shelf_model:isdm_Tc_cmor', 'ice_shelf_model:isdm_conv', 'ice_shelf_model:isdm_mask', &
    'ice_shelf_model:isdm_noop', 'ice_shelf_model:isdm_cm', 'ice_shelf_model:isdm_sum', &
    'ice_shelf_model:isdm_nomethods', 'ice_shelf_model:isdm_scalar', 'ice_shelf_model:isdm_scalar_c', &
    'ice_shelf_model:isdm_scalar_ax', 'ice_shelf_model:isdm_static', 'ice_shelf_model:isdm_static_c', &
    'ice_shelf_model:isdm_static_plain', 'ice_shelf_model:isdm_obsolete', 'ice_shelf_model:isdm_Bc', &
    'ice_shelf_model:isdm_miss', 'ice_shelf_model:isdm_custom', 'ice_shelf_model:isdm_static_mask', &
    'ice_shelf_model:isdm_scalar_xc', 'ice_shelf_model:isdm_static_xc'])
call test_infra_init()
call run_unit_test_driver(collect_tests, "test_MOM_IS_diag_mediator")
call test_infra_end()

end program test_MOM_IS_diag_mediator
