! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit tests of the wrappers of the CVMix interior mixing schemes in a model that is not Boussinesq.
program test_MOM_CVMix_interior_nonbous

use MOM_CVMix_interior_tests, only : collect_tests => collect_nonbous_tests
use MOM_test_fixture, only : set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call test_infra_init()
call set_test_grid_params([character(len=40) :: 'COORD_CONFIG = "layer_ref"', 'BOUSSINESQ = False', &
                          'SEMI_BOUSSINESQ = False'])
call run_unit_test_driver(collect_tests, "test_MOM_CVMix_interior_nonbous")
call test_infra_end()

end program test_MOM_CVMix_interior_nonbous
