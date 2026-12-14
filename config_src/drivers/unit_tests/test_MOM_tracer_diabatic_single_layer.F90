! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the tracer diabatic routines in a column with a single layer.
program test_MOM_tracer_diabatic_single_layer

use MOM_tracer_diabatic_tests, only : collect_single_layer_tests
use MOM_test_fixture, only : set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call test_infra_init()
call set_test_grid_params([character(len=40) :: 'NK = 1'])
call run_unit_test_driver(collect_single_layer_tests, "test_MOM_tracer_diabatic_single_layer")
call test_infra_end()

end program test_MOM_tracer_diabatic_single_layer
