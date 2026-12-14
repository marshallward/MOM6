! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit tests of the WENO schemes of the Coriolis terms, on an 8 x 10 beta-plane grid with 4 halo
!! points, which is tall enough that the stencils of all of the orders are open away from the walls.
program test_MOM_CoriolisAdv_weno

use MOM_CoriolisAdv_tests, only : collect_weno_tests
use MOM_test_fixture, only : set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call test_infra_init()
call set_test_grid_params([character(len=40) :: 'NIGLOBAL = 8', 'NJGLOBAL = 10', 'NIHALO = 4', 'NJHALO = 4', &
                          'LENLON = 800.0', 'LENLAT = 1000.0', 'F_0 = 1.0e-4', 'BETA = 1.0e-11'])
call run_unit_test_driver(collect_weno_tests, "test_MOM_CoriolisAdv_weno")
call test_infra_end()

end program test_MOM_CoriolisAdv_weno
