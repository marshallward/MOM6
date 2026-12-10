! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the mixed-layer restratification unit tests.
program test_MOM_mixedlayer_restrat

use, intrinsic :: iso_fortran_env, only : error_unit, output_unit
use MOM_error_handler, only : set_skip_mpi
use MOM_mixed_layer_restrat_tests, only : collect_tests
use testdrive, only : run_testsuite

implicit none

integer :: status ! Number of failed tests

call set_skip_mpi(.true.) ! This unit tests is not expecting MPI to be used

status = 0
call run_testsuite(collect_tests, output_unit, status, parallel=.false.)
if (status > 0) then
  write(error_unit, '(i0,a)') status, " test(s) failed in test_MOM_mixedlayer_restrat"
  stop 1
endif

end program test_MOM_mixedlayer_restrat
