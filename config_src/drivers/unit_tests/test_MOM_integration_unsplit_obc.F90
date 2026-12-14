! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the integration tests of the top-level model interface, in the `unsplit` configuration.
program test_MOM_integration_unsplit_obc

use MOM_integration_tests, only : collect_unsplit_obc_tests, integration_end
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call run_unit_test_driver(collect_unsplit_obc_tests, "test_MOM_integration_unsplit_obc")
call integration_end()

end program test_MOM_integration_unsplit_obc
