! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Test of the diagnostic of the regularization of the near-surface layers, the maximum thickness deficit ratio on the
!! faces around each column.  The module is initialized once with the diagnostic requested and run on columns that
!! differ strongly, with the diagnostic on and off, and the results must be bitwise identical.
module MOM_regularize_layers_diags_tests

use MOM_diag_mediator, only : enable_averaging, disable_averaging
use MOM_entrain_diffusive_tests, only : ed_state, set_up_state, clean_up_state, set_bulk, restore_bulk
use MOM_entrain_diffusive_tests, only : set_layer_density, dt_s
use MOM_regularize_layers, only : regularize_layers_CS
use MOM_regularize_layers_tests, only : init_reg, set_up_columns, run_reg
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

contains

!> Collect the test of the diagnostic
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("the deficit ratio diagnostic does not change the layers", test_diags) ]
end subroutine collect_tests

!> Run the regularization with and without the diagnostic
subroutine test_diags(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(regularize_layers_CS) :: CS ! The control structure
  type(ed_state), target :: st ! The state
  real, allocatable :: h0(:,:,:), h_on(:,:,:), T_on(:,:,:), ea_on(:,:,:), eb_on(:,:,:) ! States to compare
  integer :: id_save ! The saved diagnostic id
  integer :: nkml_s, nkmb_s ! The saved numbers of layers

  call test_fixture_init(fx, "reg_diags", [character(len=60) :: 'EQN_OF_STATE = "LINEAR"', 'RHO_T0_S0 = 1037.0', &
      'DRHO_DT = -0.2', 'DRHO_DS = 0.8', 'RHO_0 = 1035.0', 'REGULARIZE_SURFACE_LAYERS = True'])
  call set_bulk(fx, 2, 3, nkml_s, nkmb_s)
  call init_reg(fx, CS)
  call check(error, CS%id_def_rat > 0, .true., more="the deficit ratio diagnostic is registered")
  id_save = CS%id_def_rat
  call set_up_state(fx, st, 0.0)
  call set_layer_density(fx, st, 1, 1034.0) ; call set_layer_density(fx, st, 2, 1034.2)
  call set_layer_density(fx, st, 3, 1034.5)
  call set_up_columns(fx, st, 3, [26.0, 1.0, 26.0, 26.0])
  allocate(h0, mold=st%h) ; h0(:,:,:) = st%h(:,:,:)
  allocate(h_on, mold=st%h) ; allocate(T_on, mold=st%tv%T) ; allocate(ea_on, mold=st%ea) ; allocate(eb_on, mold=st%eb)

  call enable_averaging(dt_s*fx%US%s_to_T, fx%Time, fx%diag)
  call run_reg(fx, st, CS)
  call disable_averaging(fx%diag)
  h_on(:,:,:) = st%h(:,:,:) ; T_on(:,:,:) = st%tv%T(:,:,:) ; ea_on(:,:,:) = st%ea(:,:,:) ; eb_on(:,:,:) = st%eb(:,:,:)
  call check(error, maxval(abs(h_on - h0)) > 0.0, .true., more="the columns were regularized")

  CS%id_def_rat = -1
  st%h(:,:,:) = h0(:,:,:)
  call run_reg(fx, st, CS)
  call check_real(error, maxval(abs(st%h - h_on)), 0.0, thr=0.0, more="thicknesses do not depend on the diagnostic")
  call check_real(error, maxval(abs(st%tv%T - T_on)), 0.0, thr=0.0, more="temperatures do not depend on the diagnostic")
  call check_real(error, maxval(abs(st%ea - ea_on)) + maxval(abs(st%eb - eb_on)), 0.0, thr=0.0, &
                  more="entrainments do not depend on the diagnostic")
  CS%id_def_rat = id_save

  call restore_bulk(fx, nkml_s, nkmb_s)
  call clean_up_state(st)
  call test_fixture_end(fx)
end subroutine test_diags

end module MOM_regularize_layers_diags_tests
