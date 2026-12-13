! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit tests of the passive tracer packages, with dimensional rescaling, so that the tests check
!! that the results do not depend on the units.
!! The latitude of the south edge of the grid is -150 km, as the tracers of the NeverWorld2 configuration need it.
program test_MOM_tracer_packages_rescaled

use MOM_tracer_packages_tests, only : collect_tests
use MOM_test_fixture, only : set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call test_infra_init()
call set_test_grid_params([character(len=40) :: 'SOUTHLAT = -150.0', 'Z_RESCALE_POWER = 11', &
                          'L_RESCALE_POWER = -7', 'T_RESCALE_POWER = 5', 'H_RESCALE_POWER = -3', &
                          'R_RESCALE_POWER = 4'])
call run_unit_test_driver(collect_tests, "test_MOM_tracer_packages_rescaled")
call test_infra_end()

end program test_MOM_tracer_packages_rescaled
