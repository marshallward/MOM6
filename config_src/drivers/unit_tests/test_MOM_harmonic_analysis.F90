! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the MOM_harmonic_analysis unit tests.
program test_MOM_harmonic_analysis

use MOM_domains, only : MOM_infra_init, MOM_infra_end
use MOM_error_handler, only : set_skip_mpi
use MOM_harmonic_analysis_tests, only : collect_tests
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

integer :: io_unit ! i/o unit for creating input.nml

call set_skip_mpi(.true.) ! This unit test is not expecting MPI to be used

! The FMS infrastructure, which the time manager requires, needs the file "input.nml" to exist, but an empty
! input.nml is sufficient.
open(newunit=io_unit, file="input.nml", status="replace", action="write")
close(io_unit)

call MOM_infra_init()

call run_unit_test_driver(collect_tests, "test_MOM_harmonic_analysis")

call MOM_infra_end()

end program test_MOM_harmonic_analysis
