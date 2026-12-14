! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the wrappers of the coupler types for the case with no boundary conditions, which is the only case that a
!! unit test can set up without a field table of the coupler: the wrappers must pass such types through without
!! initializing them, and without failing.
module MOM_coupler_types_tests

use MOM_coupler_types, only : coupler_1d_bc_type, coupler_2d_bc_type, coupler_3d_bc_type
use MOM_coupler_types, only : coupler_type_spawn, coupler_type_destructor, coupler_type_initialized
use MOM_coupler_types, only : coupler_type_copy_data, coupler_type_increment_data, coupler_type_rescale_data
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

contains

!> Collect the tests of the coupler types
subroutine collect_tests(testsuite)
  type(unittest_type), allocatable, intent(out) :: testsuite(:) !< The tests

  testsuite = [ &
      new_unittest("coupler types without boundary conditions", test_empty_types) &
      ]
end subroutine collect_tests

!> The wrappers of the operations on coupler types that have no boundary conditions
subroutine test_empty_types(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(coupler_1d_bc_type) :: c1
  type(coupler_2d_bc_type) :: a2, b2
  type(coupler_3d_bc_type) :: a3, b3
  integer :: idim(4), jdim(4), kdim(4), u

  call test_fixture_init(fx, "coupler_empty")
  idim = [fx%G%isd, fx%G%isc, fx%G%iec, fx%G%ied]
  jdim = [fx%G%jsd, fx%G%jsc, fx%G%jec, fx%G%jed]
  kdim = [1, 1, fx%GV%ke, fx%GV%ke]
  call check(error, coupler_type_initialized(c1), .false., more="a 1-d coupler type is not initialized at first")
  call check(error, coupler_type_initialized(a2), .false., more="a 2-d coupler type is not initialized at first")
  call check(error, coupler_type_initialized(a3), .false., more="a 3-d coupler type is not initialized at first")

  call coupler_type_spawn(c1, b2, idim, jdim, as_needed=.true.)
  call check(error, coupler_type_initialized(b2), .false., more="a 2-d type spawned from a 1-d type that is not set")
  call coupler_type_spawn(a2, b2, idim, jdim, suffix="_a", as_needed=.true.)
  call check(error, coupler_type_initialized(b2), .false., more="a 2-d type spawned from a 2-d type that is not set")
  call coupler_type_spawn(a3, b2, idim, jdim, as_needed=.true.)
  call check(error, coupler_type_initialized(b2), .false., more="a 2-d type spawned from a 3-d type that is not set")
  call coupler_type_spawn(c1, b3, idim, jdim, kdim, as_needed=.true.)
  call check(error, coupler_type_initialized(b3), .false., more="a 3-d type spawned from a 1-d type that is not set")
  call coupler_type_spawn(a2, b3, idim, jdim, kdim, as_needed=.true.)
  call check(error, coupler_type_initialized(b3), .false., more="a 3-d type spawned from a 2-d type that is not set")
  call coupler_type_spawn(a3, b3, idim, jdim, kdim, as_needed=.true.)
  call check(error, coupler_type_initialized(b3), .false., more="a 3-d type spawned from a 3-d type that is not set")

  call coupler_type_copy_data(a2, b2)
  call coupler_type_copy_data(a3, b3)
  call coupler_type_copy_data(a2, b3)
  call coupler_type_increment_data(a2, b2)
  call coupler_type_increment_data(a3, b3)
  call coupler_type_rescale_data(a2, 2.0)
  call coupler_type_rescale_data(a3, 2.0)
  call check(error, coupler_type_initialized(a2) .or. coupler_type_initialized(a3), .false., &
             more="types without boundary conditions are not initialized by operations on them")
  call coupler_type_destructor(c1)
  call coupler_type_destructor(a2)
  call check(error, coupler_type_initialized(a2), .false., more="a destroyed 2-d type is not initialized")
  call test_fixture_end(fx)
end subroutine test_empty_types

end module MOM_coupler_types_tests
