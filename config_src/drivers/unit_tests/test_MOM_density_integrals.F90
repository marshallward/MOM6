! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit tests of the finite-volume pressure gradient integrals in MOM_density_integrals
program test_MOM_density_integrals

use MOM_error_handler, only : set_skip_mpi
use MOM_density_integrals_tests, only : collect_tests
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_skip_mpi(.true.) ! This unit test is not expecting MPI to be used

call run_unit_test_driver(collect_tests, "test_MOM_density_integrals")

end program test_MOM_density_integrals
