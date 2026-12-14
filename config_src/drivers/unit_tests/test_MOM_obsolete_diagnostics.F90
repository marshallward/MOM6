! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit tests of the search for obsolete diagnostics, with three obsolete diagnostics requested.
program test_MOM_obsolete_diagnostics

use MOM_obsolete_diagnostics_tests, only : collect_tests
use MOM_test_fixture, only : set_test_diagnostics, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_diagnostics([character(len=60) :: 'ocean_model:PmE', 'ocean_model:KPP_dTdt', &
                           'ocean_model:latent_fprec'])
call test_infra_init()
call run_unit_test_driver(collect_tests, "test_MOM_obsolete_diagnostics")
call test_infra_end()

end program test_MOM_obsolete_diagnostics
