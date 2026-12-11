! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the mixed-layer restratification unit tests.
program test_MOM_mixedlayer_restrat

use MOM_error_handler, only : set_skip_mpi
use MOM_mixed_layer_restrat_tests, only : collect_tests
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_skip_mpi(.true.) ! This unit tests is not expecting MPI to be used

call run_unit_test_driver(collect_tests, "test_MOM_mixedlayer_restrat")

end program test_MOM_mixedlayer_restrat
