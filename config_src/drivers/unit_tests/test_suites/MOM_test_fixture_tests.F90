! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Unit tests of the small model setup that other unit tests use
module MOM_test_fixture_tests

use testdrive, only : error_type, new_unittest, unittest_type
use MOM_testdrive_utils, only : check, check_real
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_file_parser, only : get_param
use MOM_diag_mediator, only : register_diag_field, post_data

implicit none ; private

public :: collect_tests

contains

!> Collect the tests of the test fixture
subroutine collect_tests(testsuite)
  type(unittest_type), allocatable, intent(out) :: testsuite(:) !< The tests

  testsuite = [ &
      new_unittest("default grid", test_default_grid), &
      new_unittest("test parameters", test_overrides), &
      new_unittest("physical values", test_rescaling), &
      new_unittest("requested diagnostics", test_diagnostics) &
      ]
end subroutine collect_tests

!> The default fixture is a flat 4 x 3 x 5 Cartesian grid, 1000 m deep, with 100 km cells
subroutine test_default_grid(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  integer :: i, j ! Grid indices

  call test_fixture_init(fx, "default_grid")
  call check(error, fx%G%iec - fx%G%isc + 1, 4, more="computational domain i-size")
  call check(error, fx%G%jec - fx%G%jsc + 1, 3, more="computational domain j-size")
  call check(error, fx%GV%ke, 5, more="number of layers")
  do j = fx%G%jsc, fx%G%jec ; do i = fx%G%isc, fx%G%iec
    call check_real(error, fx%G%bathyT(i,j) * fx%US%Z_to_m, 1000.0, more="flat bottom depth [m]")
    call check_real(error, fx%G%dxT(i,j) * fx%US%L_to_m, 1.0e5, more="zonal cell width [m]")
    call check_real(error, fx%G%dyT(i,j) * fx%US%L_to_m, 1.0e5, more="meridional cell width [m]")
    call check_real(error, fx%G%mask2dT(i,j), 1.0, more="land mask")
  enddo ; enddo
  call test_fixture_end(fx)
end subroutine test_default_grid

!> Parameters given by a test are in its parameter file, together with the grid parameters
subroutine test_overrides(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  real :: kd ! A parameter read back from the file [m2 s-1]
  integer :: nk ! The number of layers in the parameter file

  call test_fixture_init(fx, "overrides", [character(len=40) :: 'KD = 2.5e-5'])
  call get_param(fx%PF, "MOM_test_fixture_tests", "KD", kd, units="m2 s-1", default=0.0, do_not_log=.true.)
  call check_real(error, kd, 2.5e-5, more="a test-specific parameter")
  call get_param(fx%PF, "MOM_test_fixture_tests", "NK", nk, default=0, do_not_log=.true.)
  call check(error, nk, fx%GV%ke, more="the grid parameters are in the test's parameter file")
  call test_fixture_end(fx)
end subroutine test_overrides

!> Physical values found from the grid do not depend on the dimensional rescaling, which is set by
!! the driver
subroutine test_rescaling(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup

  call test_fixture_init(fx, "rescaling")
  call check_real(error, fx%G%bathyT(fx%G%isc,fx%G%jsc) * fx%US%Z_to_m, 1000.0, more="depth [m]")
  call check_real(error, fx%G%areaT(fx%G%isc,fx%G%jsc) * fx%US%L_to_m**2, 1.0e10, more="cell area [m2]")
  if (fx%GV%Boussinesq) &
    call check_real(error, fx%GV%H_to_Z * fx%US%Z_to_m, fx%GV%H_to_m, rel=.true., &
                    more="thickness units are consistent with the depth units")
  call test_fixture_end(fx)
end subroutine test_rescaling

!> A diagnostic requested by the driver is registered with a positive id, and one that is not
!! requested is not registered
subroutine test_diagnostics(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  real, allocatable :: field(:,:) ! A field to post [arbitrary]
  integer :: id, id_other ! Diagnostic ids

  call test_fixture_init(fx, "diagnostics")
  allocate(field(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=1.0)
  id = register_diag_field('ocean_model', 'fixture_test_field', fx%diag%axesT1, fx%Time, &
                           'A field requested by the test driver', 'nondim')
  call check(error, id > 0, more="a requested diagnostic has a positive id")
  if (id > 0) call post_data(id, field, fx%diag)
  id_other = register_diag_field('ocean_model', 'fixture_unrequested_field', fx%diag%axesT1, fx%Time, &
                                 'A field that is not requested', 'nondim')
  call check(error, id_other <= 0, more="a diagnostic that is not requested has no positive id")
  call test_fixture_end(fx)
end subroutine test_diagnostics

end module MOM_test_fixture_tests
