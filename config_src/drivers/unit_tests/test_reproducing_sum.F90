! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the reproducing sum unit tests.
!!
!! This sets up the infrastructure (FMS and the MPI domain) that the tests need, so unlike most of the unit
!! tests it does not call set_skip_mpi.  It can be run on any number of PEs.
program test_reproducing_sum

use MOM_reproducing_sum_tests, only : collect_tests, reproducing_sum_tests_init, reproducing_sum_tests_end
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call reproducing_sum_tests_init()

call run_unit_test_driver(collect_tests, "test_reproducing_sum")

call reproducing_sum_tests_end()

end program test_reproducing_sum
