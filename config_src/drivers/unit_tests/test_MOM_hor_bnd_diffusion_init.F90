! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit tests of the initialization and driver of the near-boundary horizontal diffusion of
!! tracers on the model grid.
program test_MOM_hor_bnd_diffusion_init

use MOM_hor_bnd_diffusion_init_tests, only : collect_tests
use MOM_test_fixture, only : test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call test_infra_init()
call run_unit_test_driver(collect_tests, "test_MOM_hor_bnd_diffusion_init")
call test_infra_end()

end program test_MOM_hor_bnd_diffusion_init
