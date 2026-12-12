! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit tests of the surface wave interface with the Stokes drift of surface bands from a file,
!! with dimensional rescaling of the grid,
!! by data override, which reads its data table once and so needs a program of its own.
program test_MOM_wave_interface_dataover_rescaled

use MOM_wave_interface_tests, only : collect_dataover_tests
use MOM_test_fixture, only : set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call test_infra_init()
call set_test_grid_params([character(len=40) :: 'F_0 = 1.5e-3', 'Z_RESCALE_POWER = 11', 'L_RESCALE_POWER = -7', &
                          'T_RESCALE_POWER = 5', 'H_RESCALE_POWER = -3', 'R_RESCALE_POWER = 4'])
call run_unit_test_driver(collect_dataover_tests, "test_MOM_wave_interface_dataover_rescaled")
call test_infra_end()

end program test_MOM_wave_interface_dataover_rescaled
