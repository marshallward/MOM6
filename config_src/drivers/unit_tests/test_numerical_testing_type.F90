! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the numerical testing type unit tests.
program test_numerical_testing_type

use numerical_testing_type_tests, only : collect_tests
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call run_unit_test_driver(collect_tests, "test_numerical_testing_type")

end program test_numerical_testing_type
