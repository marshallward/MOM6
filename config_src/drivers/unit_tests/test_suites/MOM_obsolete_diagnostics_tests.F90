! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the search of the diag_table for obsolete diagnostics in the MOM_obsolete_diagnostics module.
!!
!! The driver of these tests requests three obsolete diagnostics, PmE, KPP_dTdt and latent_fprec, and not the other
!! obsolete diagnostics.  The module only writes warnings or a fatal error, so the test checks that the search
!! returns with the fatal error switched off, and that the names that were not requested are not found.
module MOM_obsolete_diagnostics_tests

use MOM_diag_mediator, only : found_in_diagtable
use MOM_obsolete_diagnostics, only : register_obsolete_diagnostics
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

contains

!> Collect the tests of the search for obsolete diagnostics
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("obsolete diagnostics in the diag_table are found and are not fatal if allowed", test_obsolete) ]
end subroutine collect_tests

!> Check that the module returns with the fatal error off and that the other obsolete names are not in the diag_table
subroutine test_obsolete(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  character(len=24) :: names(16) ! The obsolete diagnostics
  logical :: requested(16) ! True for the obsolete diagnostics that the driver requests
  integer :: n

  names = [character(len=24) :: 'Net_Heat', 'PmE', 'froz_precip', 'liq_precip', 'virt_precip', 'froz_runoff', &
           'liq_runoff', 'calving_heat_content', 'precip_heat_content', 'evap_heat_content', &
           'runoff_heat_content', 'latent_fprec', 'latent_calve', 'heat_rest', 'KPP_dTdt', 'KPP_dSdt']
  requested(:) = .false.
  requested(2) = .true. ; requested(12) = .true. ; requested(15) = .true.

  call test_fixture_init(fx, "obsolete_diags", [character(len=60) :: 'OBSOLETE_DIAGNOSTIC_IS_FATAL = False'])
  ! With the fatal error switched off, the module only warns for the three entries that it finds, so that it
  ! returns to this test.  A name that is in the diag_table cannot be registered a second time, so only the names that
  ! are not in the table are queried afterwards.
  call register_obsolete_diagnostics(fx%PF, fx%diag)
  do n=1,size(names)
    if (.not.requested(n)) &
      call check(error, found_in_diagtable(fx%diag, trim(names(n))), .false., &
                 more="the obsolete diagnostic "//trim(names(n))//" is not in the diag_table")
  enddo
  call test_fixture_end(fx)
end subroutine test_obsolete

end module MOM_obsolete_diagnostics_tests
