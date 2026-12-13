! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit tests of the regularization of the layers in isopycnal mode with dimensional
!! rescaling, which check that the results in MKS units do not depend on the units.
program test_MOM_regularize_layers_rescaled

use MOM_regularize_layers_tests, only : collect_tests
use MOM_test_fixture, only : set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call test_infra_init()
call set_test_grid_params([character(len=26) :: 'COORD_CONFIG = "layer_ref"'], rescaled=.true.)
call run_unit_test_driver(collect_tests, "test_MOM_regularize_layers_rescaled")
call test_infra_end()

end program test_MOM_regularize_layers_rescaled
