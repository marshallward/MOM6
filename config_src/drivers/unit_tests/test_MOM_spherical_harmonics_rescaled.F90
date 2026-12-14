! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit tests of the spherical harmonic transforms, on a global grid with dimensional rescaling.
program test_MOM_spherical_harmonics_rescaled

use MOM_spherical_harmonics_tests, only : collect_tests
use MOM_test_fixture, only : set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call test_infra_init()
call set_test_grid_params([character(len=25) :: 'NIGLOBAL = 96', 'NJGLOBAL = 48', 'GRID_CONFIG = "spherical"', &
                           'AXIS_UNITS = "degrees"', 'SOUTHLAT = -90.0', 'LENLAT = 180.0', 'WESTLON = 0.0', &
                           'LENLON = 360.0', rescaled=.true.])
call run_unit_test_driver(collect_tests, "test_MOM_spherical_harmonics_rescaled")
call test_infra_end()

end program test_MOM_spherical_harmonics_rescaled
