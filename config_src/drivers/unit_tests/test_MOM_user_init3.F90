! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the tests of the initial conditions, sponges and coordinates of the Rossby front, baroclinic zone,
!! circle OBC, soliton, adjustment, SCM CVMix, BFB and RGC configurations in src/user.
program test_MOM_user_init3

use MOM_user_init3_tests, only : collect_tests
use MOM_test_fixture, only : set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call test_infra_init()
call set_test_grid_params([character(len=40) :: 'WESTLON = -200.0', 'SOUTHLAT = -150.0'])
call run_unit_test_driver(collect_tests, "test_MOM_user_init3")
call test_infra_end()

end program test_MOM_user_init3
