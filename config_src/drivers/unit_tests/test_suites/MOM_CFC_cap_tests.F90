! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the CFC cap tracer package.
module MOM_CFC_cap_tests

use MOM_CFC_cap, only : comp_CFC_schmidt, get_solubility
use testdrive, only : error_type, new_unittest, unittest_type
use MOM_testdrive_utils, only : check_real, collect_error

implicit none ; private

public :: collect_tests

contains

!> Collect the CFC cap tests.
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("schmidt number calculation", test_schmidt), &
    new_unittest("solubility at 1 degC and 10 ppt", test_solubility_cold), &
    new_unittest("solubility at 20 degC and 35 ppt", test_solubility_warm) ]
end subroutine collect_tests

!> Check the Schmidt numbers against Table 1 in Wanninkhof (2014); doi:10.4319/lom.2014.12.351
subroutine test_schmidt(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real :: sc_11, sc_12 ! Schmidt numbers of CFC11 and CFC12 [nondim]

  call comp_CFC_schmidt(20.0, sc_11, sc_12)
  call check_real(err, sc_11, 1179.0, more="CFC11 Schmidt number at 20 degC", thr=0.5)
  call collect_error(error, err)
  call check_real(err, sc_12, 1188.0, more="CFC12 Schmidt number at 20 degC", thr=0.5)
  call collect_error(error, err)
end subroutine test_schmidt

!> Check the CFC solubility function for SST = 1.0 C and SSS = 10 psu.
subroutine test_solubility_cold(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real :: alpha_11, alpha_12 ! Solubilities of CFC11 and CFC12 [mol kg-1 atm-1]
  real :: ta  ! A test value of temperature [hectoKelvin]
  real :: sal ! A test value of salinity [ppt]

  ta = max(0.01, (1.0 + 273.15) * 0.01) ; sal = 10.
  call get_solubility(alpha_11, alpha_12, ta, sal, 1.0)
  call check_real(err, alpha_11, 3.238e-2, more="CFC11 solubility at 1 degC, 10 ppt", thr=5.0e-6)
  call collect_error(error, err)
  call check_real(err, alpha_12, 7.943e-3, more="CFC12 solubility at 1 degC, 10 ppt", thr=5.0e-6)
  call collect_error(error, err)
end subroutine test_solubility_cold

!> Check the CFC solubility function for SST = 20.0 C and SSS = 35 psu.
subroutine test_solubility_warm(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real :: alpha_11, alpha_12 ! Solubilities of CFC11 and CFC12 [mol kg-1 atm-1]
  real :: ta  ! A test value of temperature [hectoKelvin]
  real :: sal ! A test value of salinity [ppt]

  ta = max(0.01, (20.0 + 273.15) * 0.01) ; sal = 35.
  call get_solubility(alpha_11, alpha_12, ta, sal, 1.0)
  call check_real(err, alpha_11, 8.8145e-3, more="CFC11 solubility at 20 degC, 35 ppt", thr=5.0e-8)
  call collect_error(error, err)
  call check_real(err, alpha_12, 2.4462e-3, more="CFC12 solubility at 20 degC, 35 ppt", thr=5.0e-8)
  call collect_error(error, err)
end subroutine test_solubility_warm

end module MOM_CFC_cap_tests
