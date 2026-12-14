! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the regularization of the near-surface layers in isopycnal mode: the initialization and the
!! restructuring of the mixed and buffer layers where their thicknesses vary too much horizontally.
!!
!! The restructuring only acts with a bulk mixed layer, which the shared vertical grid of the test fixture does not
!! have, so the tests that need one set the numbers of mixed layers (two) and of mixed and buffer layers (two or
!! three) in the shared vertical grid, and restore them at their end.  A bulk mixed layer of a single layer is
!! not tested.  The state is the one of the entrainment tests:
!! flat 100 m deep columns with five layers, a linear equation of state, interior layers (3 to 5) at their
!! target densities of 1036, 1036.5 and 1037 kg m-3 and lighter mixed and buffer layers.  The columns differ in the
!! thickness of the mixed and buffer layers, with the interior layers taking up the rest of the depth.
!!
!! The restructuring moves water vertically within each column, so each column conserves its mass, heat and salt,
!! and the new thicknesses follow from the entrainments that are returned in ea and eb as
!! h + ea(k) - eb(k-1) + eb(k) - ea(k+1).
module MOM_regularize_layers_tests

use, intrinsic :: ieee_arithmetic, only : ieee_is_nan
use MOM_entrain_diffusive_tests, only : ed_state, set_up_state, clean_up_state, set_bulk, restore_bulk
use MOM_entrain_diffusive_tests, only : set_layer_density, new_thickness, dt_s
use MOM_regularize_layers, only : regularize_layers_CS, regularize_layers_init, regularize_layers
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, check_real_array
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

#include <MOM_memory.h>

public :: collect_tests, init_reg, set_up_columns, set_columns, run_reg

character(len=60), parameter :: base_lines(6) = [ character(len=60) :: 'EQN_OF_STATE = "LINEAR"', &
    'RHO_T0_S0 = 1037.0', 'DRHO_DT = -0.2', 'DRHO_DS = 0.8', 'RHO_0 = 1035.0', &
    'REGULARIZE_SURFACE_LAYERS = True' ] !< The parameters used by most of the tests

contains

!> Collect the tests of the regularization
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("init defaults", test_init_defaults), &
    new_unittest("init reads parameters", test_init_params), &
    new_unittest("no regularization does nothing", test_off), &
    new_unittest("regularization without a bulk mixed layer does nothing", test_no_bulk), &
    new_unittest("regular layers are not changed", test_regular), &
    new_unittest("irregular layers are regularized and conserve", test_irregular), &
    new_unittest("strongly irregular layers detrain into the interior", test_detrain), &
    new_unittest("interior layers are exhausted or detrain completely", test_scenarios), &
    new_unittest("the older answers for the entrainment", test_old_answers), &
    new_unittest("two mixed layers and no buffer layers", test_two_layers) ]
end subroutine collect_tests

! ----------------------------------------------------------------------------------------------------------------
!  Helpers
! ----------------------------------------------------------------------------------------------------------------

!> Initialize the control structure for a test
subroutine init_reg(fx, CS)
  type(test_fixture_type), target, intent(inout) :: fx !< The model setup, with the parameters of the test
  type(regularize_layers_CS),      intent(inout) :: CS !< The control structure

  call regularize_layers_init(fx%Time, fx%G, fx%GV, fx%PF, fx%diag, CS)
end subroutine init_reg

!> Run the regularization on the state
subroutine run_reg(fx, st, CS)
  type(test_fixture_type),    intent(inout) :: fx !< The model setup
  type(ed_state),             intent(inout) :: st !< The state
  type(regularize_layers_CS), intent(in)    :: CS !< The control structure

  st%ea(:,:,:) = 0.0 ; st%eb(:,:,:) = 0.0
  call regularize_layers(st%h, st%tv, dt_s*fx%US%s_to_T, st%ea, st%eb, fx%G, fx%GV, fx%US, CS)
end subroutine run_reg

!> Set the thicknesses so that the mixed and buffer layers (1 to nkmb) have the thicknesses h_ml(i) in the columns i
!! (counted from the first computational column, repeating if there are more columns), in m, and the interior layers
!! share the rest of the depth of 100 m, in the ratio 1 : 2 : 2 in layers 3 to 5 for nkmb=2.  The state of the layers
!! is set with set_up_bulk_state before.
subroutine set_up_columns(fx, st, nkmb, h_ml)
  type(test_fixture_type), intent(in)    :: fx !< The model setup
  type(ed_state),          intent(inout) :: st !< The state, whose thicknesses are set
  integer,                 intent(in)    :: nkmb !< The number of mixed and buffer layers
  real,                    intent(in)    :: h_ml(:) !< The thickness of each mixed or buffer layer in the
                                                    !! columns [m]
  integer :: i, j, k, n, nz
  real :: h_int ! The thickness of the interior layers [m]

  nz = fx%GV%ke
  do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    n = 1 + modulo(i - fx%G%isc, size(h_ml))
    do k=1,nkmb ; st%h(i,j,k) = h_ml(n) * fx%GV%m_to_H ; enddo
    h_int = 100.0 - nkmb * h_ml(n)
    do k=nkmb+1,nz ; st%h(i,j,k) = (h_int / real(nz-nkmb)) * fx%GV%m_to_H ; enddo
  enddo ; enddo
end subroutine set_up_columns

!> Set the thickness of every layer of the columns i = 1, 2, ... from the first computational column, repeating if
!! there are more columns than given, from h_col(k,n) [m] for layer k of column n.  The columns should be 100 m deep.
subroutine set_columns(fx, st, h_col)
  type(test_fixture_type), intent(in)    :: fx !< The model setup
  type(ed_state),          intent(inout) :: st !< The state, whose thicknesses are set
  real,                    intent(in)    :: h_col(:,:) !< The thickness of each layer in each column [m]
  integer :: i, j, k, n

  do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    n = 1 + modulo(i - fx%G%isc, size(h_col, 2))
    do k=1,fx%GV%ke ; st%h(i,j,k) = h_col(k,n) * fx%GV%m_to_H ; enddo
  enddo ; enddo
end subroutine set_columns

!> The mass, the heat and the salt (thickness times temperature or salinity) of a column in code units, and the
!! depth of the bottom of the mixed and buffer layers [H ~> m or kg m-2]
subroutine column_totals(fx, st, i, j, nkmb, hsum, hT, hS, h_ml)
  type(test_fixture_type), intent(in)  :: fx !< The model setup
  type(ed_state),          intent(in)  :: st !< The state
  integer,                 intent(in)  :: i  !< The i-index of the column
  integer,                 intent(in)  :: j  !< The j-index of the column
  integer,                 intent(in)  :: nkmb !< The number of mixed and buffer layers
  real,                    intent(out) :: hsum !< The column thickness [H ~> m or kg m-2]
  real,                    intent(out) :: hT !< The column integral of temperature [C H ~> degC m or degC kg m-2]
  real,                    intent(out) :: hS !< The column integral of salinity [S H ~> ppt m or ppt kg m-2]
  real,                    intent(out) :: h_ml !< The thickness of the mixed and buffer layers [H ~> m or kg m-2]
  integer :: k

  hsum = 0.0 ; hT = 0.0 ; hS = 0.0 ; h_ml = 0.0
  do k=1,fx%GV%ke
    hsum = hsum + st%h(i,j,k) ; hT = hT + st%h(i,j,k)*st%tv%T(i,j,k) ; hS = hS + st%h(i,j,k)*st%tv%S(i,j,k)
    if (k <= nkmb) h_ml = h_ml + st%h(i,j,k)
  enddo
end subroutine column_totals

!> Check that every column conserves its mass, heat and salt, that the thicknesses follow from the entrainments
!! and are not negative, and return the spread of the thickness of the mixed and buffer layers over the columns
!! before and after, from the saved thicknesses h0 and temperatures and salinities T0 and S0.
subroutine check_conservation(error, fx, st, h0, T0, S0, nkmb, label, spread_before, spread_after)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures
  type(test_fixture_type),       intent(in)    :: fx    !< The model setup
  type(ed_state),                intent(inout) :: st    !< The state after the regularization
  real, dimension(:,:,:),        intent(in)    :: h0    !< The thicknesses before [H ~> m or kg m-2], indexed from 1
  real, dimension(:,:,:),        intent(in)    :: T0    !< The temperatures before [C ~> degC], indexed from 1
  real, dimension(:,:,:),        intent(in)    :: S0    !< The salinities before [S ~> ppt], indexed from 1
  integer,                       intent(in)    :: nkmb  !< The number of mixed and buffer layers
  character(len=*),              intent(in)    :: label !< A description of the case
  real,                          intent(out)   :: spread_before !< The range of thickness of the mixed and buffer
                                                        !! layers over the columns before [H ~> m or kg m-2]
  real,                          intent(out)   :: spread_after !< The same range after [H ~> m or kg m-2]
  ! Local variables
  type(ed_state) :: before ! The state before the regularization
  real :: m0, hT0, hS0, hml0, m1, hT1, hS1, hml1 ! Column totals before and after
  real :: err_m, err_T, err_S, err_h, hnew, hmin ! The largest errors and the smallest new thickness
  real :: ml_min0, ml_max0, ml_min1, ml_max1 ! The smallest and largest thickness of the mixed and buffer layers
  integer :: i, j, k, nz, isd, jsd

  nz = fx%GV%ke ; isd = fx%G%isd ; jsd = fx%G%jsd
  allocate(before%h(isd:fx%G%ied,jsd:fx%G%jed,nz), before%tv%T(isd:fx%G%ied,jsd:fx%G%jed,nz), &
           before%tv%S(isd:fx%G%ied,jsd:fx%G%jed,nz))
  before%h(:,:,:) = h0(:,:,:) ; before%tv%T(:,:,:) = T0(:,:,:) ; before%tv%S(:,:,:) = S0(:,:,:)
  err_m = 0.0 ; err_T = 0.0 ; err_S = 0.0 ; err_h = 0.0 ; hmin = huge(hmin)
  ml_min0 = huge(hmin) ; ml_max0 = -huge(hmin) ; ml_min1 = huge(hmin) ; ml_max1 = -huge(hmin)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call column_totals(fx, before, i, j, nkmb, m0, hT0, hS0, hml0)
    call column_totals(fx, st, i, j, nkmb, m1, hT1, hS1, hml1)
    err_m = max(err_m, abs(m1 - m0)) ; err_T = max(err_T, abs(hT1 - hT0)) ; err_S = max(err_S, abs(hS1 - hS0))
    ml_min0 = min(ml_min0, hml0) ; ml_max0 = max(ml_max0, hml0)
    ml_min1 = min(ml_min1, hml1) ; ml_max1 = max(ml_max1, hml1)
    do k=1,nz
      hnew = before%h(i,j,k) + st%ea(i,j,k) + st%eb(i,j,k)
      if (k > 1) hnew = hnew - st%eb(i,j,k-1)
      if (k < nz) hnew = hnew - st%ea(i,j,k+1)
      err_h = max(err_h, abs(hnew - st%h(i,j,k)))
      hmin = min(hmin, st%h(i,j,k))
    enddo
  enddo ; enddo
  call check_real(error, err_m * fx%GV%H_to_m, 0.0, thr=1.0e-10, more=label//": column mass is conserved [m]")
  call check_real(error, err_T * fx%GV%H_to_m * fx%US%C_to_degC, 0.0, thr=1.0e-9, &
                  more=label//": column heat is conserved [degC m]")
  call check_real(error, err_S * fx%GV%H_to_m * fx%US%S_to_ppt, 0.0, thr=1.0e-9, &
                  more=label//": column salt is conserved [ppt m]")
  call check_real(error, err_h * fx%GV%H_to_m, 0.0, thr=1.0e-10, &
                  more=label//": the thickness change follows from ea and eb [m]")
  call check(error, hmin >= 0.0, .true., more=label//": no layer has negative thickness")
  call check(error, any(ieee_is_nan(st%tv%T(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:))), .false., &
             more=label//": temperatures are not NaN")
  call check(error, any(ieee_is_nan(st%tv%S(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:))), .false., &
             more=label//": salinities are not NaN")
  call check(error, minval(st%h(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,1)) > 0.0, .true., &
             more=label//": the top layer is not emptied")
  call check(error, minval(st%ea(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:)) >= -1.0e-12 * fx%GV%m_to_H, .true., &
             more=label//": entrainments from above are not negative")
  spread_before = ml_max0 - ml_min0 ; spread_after = ml_max1 - ml_min1
end subroutine check_conservation

! ----------------------------------------------------------------------------------------------------------------
!  Initialization
! ----------------------------------------------------------------------------------------------------------------

!> The defaults: no regularization of the surface layers, with the thresholds that follow from the default deficit
!! tolerance of 0.5 as tol2 = 0.2 + 0.8 tol1 = 0.6, tol3 = 0.3 + 0.7 tol1 = 0.65 and tol4 = 0.5 + 0.5 tol1 = 0.75.
subroutine test_init_defaults(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(regularize_layers_CS) :: CS ! The control structure

  call test_fixture_init(fx, "reg_defaults")
  call init_reg(fx, CS)
  call check(error, CS%initialized, .true., more="the control structure is marked as initialized")
  call check(error, CS%regularize_surface_layers, .false., more="no regularization by default")
  call check_real(error, CS%h_def_tol1, 0.5, more="default REG_SFC_DEFICIT_TOLERANCE")
  call check_real(error, CS%h_def_tol2, 0.6, more="h_def_tol2 = 0.2 + 0.8 tol1", thr=1.0e-15)
  call check_real(error, CS%h_def_tol3, 0.65, more="h_def_tol3 = 0.3 + 0.7 tol1", thr=1.0e-15)
  call check_real(error, CS%h_def_tol4, 0.75, more="h_def_tol4 = 0.5 + 0.5 tol1", thr=1.0e-15)
  call check_real(error, CS%Hmix_min, 0.0, more="default HMIX_MIN")
  call check(error, CS%debug, .false., more="no debugging by default")
  call test_fixture_end(fx)
end subroutine test_init_defaults

!> Parameters in the file are read and the ones that are lengths are rescaled
subroutine test_init_params(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(regularize_layers_CS) :: CS ! The control structure

  call test_fixture_init(fx, "reg_params", [character(len=60) :: 'REGULARIZE_SURFACE_LAYERS = True', &
      'REGULARIZE_SURFACE_DETRAIN = False', 'REG_SFC_DENSE_MATCH_TOLERANCE = 0.4', 'REG_SFC_SUFFICIENT_ADJ = 0.7', &
      'REGULARIZE_LAYERS_ANSWER_DATE = 20180101', 'HMIX_MIN = 12.5', 'REG_SFC_DEFICIT_TOLERANCE = 0.3', 'DEBUG = True'])
  call init_reg(fx, CS)
  call check(error, CS%regularize_surface_layers, .true., more="REGULARIZE_SURFACE_LAYERS is read")
  call check(error, CS%reg_sfc_detrain, .false., more="REGULARIZE_SURFACE_DETRAIN is read")
  call check_real(error, CS%density_match_tol, 0.4, more="REG_SFC_DENSE_MATCH_TOLERANCE is read")
  call check_real(error, CS%sufficient_adjustment, 0.7, more="REG_SFC_SUFFICIENT_ADJ is read")
  if (fx%GV%Boussinesq) then
    call check(error, CS%answer_date, 20180101, more="REGULARIZE_LAYERS_ANSWER_DATE is read")
  else
    call check(error, CS%answer_date, 20230701, more="the answer date is at least 20230701 without Boussinesq")
  endif
  call check_real(error, CS%Hmix_min * fx%GV%H_to_m, 12.5, rel=.true., thr=1.0e-12, more="HMIX_MIN is read [m]")
  call check_real(error, CS%h_def_tol1, 0.3, more="REG_SFC_DEFICIT_TOLERANCE is read")
  call check_real(error, CS%h_def_tol2, 0.2 + 0.8*0.3, more="h_def_tol2 follows from the tolerance", thr=1.0e-15)
  call check_real(error, CS%h_def_tol3, 0.3 + 0.7*0.3, more="h_def_tol3 follows from the tolerance", thr=1.0e-15)
  call check_real(error, CS%h_def_tol4, 0.5 + 0.5*0.3, more="h_def_tol4 follows from the tolerance", thr=1.0e-15)
  call check(error, CS%debug, .true., more="DEBUG is read")
  call test_fixture_end(fx)
end subroutine test_init_params

! ----------------------------------------------------------------------------------------------------------------
!  Regularization
! ----------------------------------------------------------------------------------------------------------------

!> With REGULARIZE_SURFACE_LAYERS false nothing is changed, even for columns that differ strongly
subroutine test_off(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(regularize_layers_CS) :: CS ! The control structure
  type(ed_state), target :: st ! The state
  real, allocatable :: h0(:,:,:) ! The initial thicknesses [H ~> m or kg m-2]
  integer :: nkml_s, nkmb_s ! The saved numbers of layers

  call test_fixture_init(fx, "reg_off", [character(len=60) :: 'REGULARIZE_SURFACE_LAYERS = False'])
  call set_bulk(fx, 2, 3, nkml_s, nkmb_s)
  call init_reg(fx, CS)
  call set_up_state(fx, st, 0.0)
  call set_layer_density(fx, st, 1, 1034.0) ; call set_layer_density(fx, st, 2, 1034.2)
  call set_layer_density(fx, st, 3, 1034.5)
  call set_up_columns(fx, st, 3, [30.0, 1.0, 30.0, 1.0])
  allocate(h0, mold=st%h) ; h0(:,:,:) = st%h(:,:,:)
  call run_reg(fx, st, CS)
  call check_real(error, maxval(abs(st%h - h0)), 0.0, more="thicknesses are unchanged")
  call check_real(error, maxval(abs(st%ea)) + maxval(abs(st%eb)), 0.0, more="no entrainment is added")
  call restore_bulk(fx, nkml_s, nkmb_s)
  call clean_up_state(st)
  call test_fixture_end(fx)
end subroutine test_off

!> Without a bulk mixed layer in the vertical grid the regularization returns without doing anything
subroutine test_no_bulk(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(regularize_layers_CS) :: CS ! The control structure
  type(ed_state), target :: st ! The state
  real, allocatable :: h0(:,:,:) ! The initial thicknesses [H ~> m or kg m-2]

  call test_fixture_init(fx, "reg_nobulk", base_lines)
  call init_reg(fx, CS)
  call set_up_state(fx, st, 0.0)
  call set_up_columns(fx, st, 3, [30.0, 1.0, 30.0, 1.0])
  allocate(h0, mold=st%h) ; h0(:,:,:) = st%h(:,:,:)
  call run_reg(fx, st, CS)
  call check(error, CS%regularize_surface_layers, .true., more="regularization is on")
  call check_real(error, maxval(abs(st%h - h0)), 0.0, more="thicknesses are unchanged without mixed layers")
  call check_real(error, maxval(abs(st%ea)) + maxval(abs(st%eb)), 0.0, more="no entrainment is added")
  call clean_up_state(st)
  call test_fixture_end(fx)
end subroutine test_no_bulk

!> Columns that are all the same, or that differ by less than the tolerance, are not changed
subroutine test_regular(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(regularize_layers_CS) :: CS ! The control structure
  type(ed_state), target :: st ! The state
  real, allocatable :: h0(:,:,:) ! The initial thicknesses [H ~> m or kg m-2]
  integer :: nkml_s, nkmb_s ! The saved numbers of layers
  integer :: n ! A case index

  call test_fixture_init(fx, "reg_regular", base_lines)
  call set_bulk(fx, 2, 3, nkml_s, nkmb_s)
  call init_reg(fx, CS)
  call set_up_state(fx, st, 0.0)
  call set_layer_density(fx, st, 1, 1034.0) ; call set_layer_density(fx, st, 2, 1034.2)
  call set_layer_density(fx, st, 3, 1034.5)
  allocate(h0, mold=st%h)
  do n=1,2
    if (n == 1) call set_up_columns(fx, st, 3, [10.0, 10.0, 10.0, 10.0])
    if (n == 2) call set_up_columns(fx, st, 3, [10.0, 11.0, 12.0, 11.0])
    h0(:,:,:) = st%h(:,:,:)
    call run_reg(fx, st, CS)
    call check_real(error, maxval(abs(st%h - h0)), 0.0, more="regular columns are not changed")
    call check_real(error, maxval(abs(st%ea)) + maxval(abs(st%eb)), 0.0, more="no entrainment for regular columns")
  enddo
  call restore_bulk(fx, nkml_s, nkmb_s)
  call clean_up_state(st)
  call test_fixture_end(fx)
end subroutine test_regular

!> Columns whose mixed and buffer layers differ strongly are restructured: the thin columns deepen their mixed layers
!! by entraining from the interior, the mass, heat and salt of each column are conserved, and the horizontal
!! variation of the depth of the mixed and buffer layers falls.  DEBUG is on, so the module checks too.
subroutine test_irregular(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(regularize_layers_CS) :: CS ! The control structure
  type(ed_state), target :: st ! The state
  real, allocatable :: h0(:,:,:), T0(:,:,:), S0(:,:,:) ! The state before
  real :: spread0, spread1 ! The spread of the thickness of the mixed and buffer layers before and after
  integer :: nkml_s, nkmb_s ! The saved numbers of layers
  integer :: i

  call test_fixture_init(fx, "reg_irregular", [character(len=60) :: base_lines, 'DEBUG = True'])
  call set_bulk(fx, 2, 3, nkml_s, nkmb_s)
  call init_reg(fx, CS)
  call set_up_state(fx, st, 0.0)
  call set_layer_density(fx, st, 1, 1034.0) ; call set_layer_density(fx, st, 2, 1034.2)
  call set_layer_density(fx, st, 3, 1034.5)
  call set_up_columns(fx, st, 3, [26.0, 1.0, 26.0, 26.0])
  allocate(h0, mold=st%h) ; allocate(T0, mold=st%tv%T) ; allocate(S0, mold=st%tv%S)
  h0(:,:,:) = st%h(:,:,:) ; T0(:,:,:) = st%tv%T(:,:,:) ; S0(:,:,:) = st%tv%S(:,:,:)
  call run_reg(fx, st, CS)
  call check_conservation(error, fx, st, h0, T0, S0, 3, "irregular layers", spread0, spread1)
  call check(error, spread1 < spread0, .true., more="the horizontal variation of the mixed layer depth falls")
  i = fx%G%isc + 1
  call check(error, sum(st%h(i,fx%G%jsc,1:3)) > sum(h0(i,fx%G%jsc,1:3)), .true., &
             more="the thin mixed layer column entrains from the interior")
  call check(error, st%eb(i,fx%G%jsc,3) > 0.0, .true., more="water is entrained upward across the base of layer 3")
  call restore_bulk(fx, nkml_s, nkmb_s)
  call clean_up_state(st)
  call test_fixture_end(fx)
end subroutine test_irregular

!> Where the mixed and buffer layers are much too thick and the density of the buffer layer matches an interior layer,
!! the buffer layer detrains into that interior layer.  The conservation holds as before.
subroutine test_detrain(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(regularize_layers_CS) :: CS ! The control structure
  type(ed_state), target :: st ! The state
  real, allocatable :: h0(:,:,:), T0(:,:,:), S0(:,:,:) ! The state before
  real :: spread0, spread1 ! The spread of the thickness of the mixed and buffer layers before and after
  integer :: nkml_s, nkmb_s ! The saved numbers of layers
  integer :: n ! A case index

  call test_fixture_init(fx, "reg_detrain", [character(len=60) :: base_lines, 'DEBUG = True'])
  call set_bulk(fx, 2, 3, nkml_s, nkmb_s)
  call init_reg(fx, CS)
  call set_up_state(fx, st, 0.0)
  allocate(h0, mold=st%h) ; allocate(T0, mold=st%tv%T) ; allocate(S0, mold=st%tv%S)
  do n=1,3
    call set_layer_density(fx, st, 1, 1034.0) ; call set_layer_density(fx, st, 2, 1034.2)
    ! The buffer layer has the density of interior layer 4 in the first case and of layer 5 in the second, and is
    ! lighter than layer 4 by 0.5 kg m-3 in the third.
    call set_layer_density(fx, st, 3, merge(1036.5, merge(1037.0, 1036.0, n==2), n==1))
    call set_up_columns(fx, st, 3, [30.0, 1.0, 30.0, 20.0])
    h0(:,:,:) = st%h(:,:,:) ; T0(:,:,:) = st%tv%T(:,:,:) ; S0(:,:,:) = st%tv%S(:,:,:)
    call run_reg(fx, st, CS)
    call check_conservation(error, fx, st, h0, T0, S0, 3, "detraining layers", spread0, spread1)
    call check(error, spread1 <= spread0, .true., more="the variation of the mixed layer depth does not grow")
  enddo
  call restore_bulk(fx, nkml_s, nkmb_s)
  call clean_up_state(st)
  call test_fixture_end(fx)
end subroutine test_detrain

!> Scenarios with thin interior layers under thin mixed layers, which the entrainment from the interior exhausts, and
!! with thick mixed layers over thin interior layers, which detrain completely or partly into the interior, for buffer
!! layers with the densities of the different interior layers.  Each must conserve the column properties.
subroutine test_scenarios(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(regularize_layers_CS) :: CS ! The control structure
  type(ed_state), target :: st ! The state
  real, allocatable :: h0(:,:,:), T0(:,:,:), S0(:,:,:) ! The state before
  real :: spread0, spread1 ! The spread of the thickness of the mixed and buffer layers before and after
  real :: cols(5,4) ! The thicknesses of the layers in four columns [m]
  integer :: nkml_s, nkmb_s ! The saved numbers of layers
  integer :: n, m ! Scenario and density indices
  character(len=40) :: label ! A description of the case

  call test_fixture_init(fx, "reg_scenarios", [character(len=60) :: base_lines, 'DEBUG = True'])
  call set_bulk(fx, 2, 3, nkml_s, nkmb_s)
  call init_reg(fx, CS)
  call set_up_state(fx, st, 0.0)
  allocate(h0, mold=st%h) ; allocate(T0, mold=st%tv%T) ; allocate(S0, mold=st%tv%S)
  do n=1,10
    select case (n)
      case (1)  ! Thin mixed layers over thin interior layers, next to deep mixed layers.
        cols = reshape([ 1.0, 1.0, 1.0, 0.5, 96.5,   30.0, 30.0, 30.0, 5.0, 5.0, &
                         1.0, 1.0, 1.0, 0.5, 96.5,   30.0, 30.0, 30.0, 5.0, 5.0 ], [5, 4])
      case (2)  ! Deep mixed layers over thin interior layers, next to thin mixed layers.
        cols = reshape([ 30.0, 25.0, 5.0, 0.5, 39.5,   1.0, 1.0, 1.0, 48.0, 49.0, &
                         30.0, 25.0, 5.0, 0.5, 39.5,   1.0, 1.0, 1.0, 48.0, 49.0 ], [5, 4])
      case (3)  ! A thin buffer layer under a deep mixed layer.
        cols = reshape([ 50.0, 30.0, 0.3, 4.0, 15.7,   1.0, 1.0, 1.0, 48.5, 48.5, &
                         50.0, 30.0, 0.3, 4.0, 15.7,   1.0, 1.0, 1.0, 48.5, 48.5 ], [5, 4])
      case (4)  ! Gradual change across the columns.
        cols = reshape([ 5.0, 5.0, 5.0, 42.5, 42.5,   20.0, 20.0, 20.0, 20.0, 20.0, &
                         30.0, 25.0, 15.0, 15.0, 15.0, 20.0, 20.0, 20.0, 20.0, 20.0 ], [5, 4])
      case (5)  ! A deep mixed layer over all of the interior layers.
        cols = reshape([ 40.0, 30.0, 29.0, 0.5, 0.5,   1.0, 1.0, 1.0, 48.0, 49.0, &
                         40.0, 30.0, 29.0, 0.5, 0.5,   1.0, 1.0, 1.0, 48.0, 49.0 ], [5, 4])
      case (6)  ! A thin buffer layer under a deep mixed layer, over thin interior layers.
        cols = reshape([ 40.0, 40.0, 0.2, 10.0, 9.8,   1.0, 1.0, 1.0, 48.0, 49.0, &
                         40.0, 40.0, 0.2, 10.0, 9.8,   1.0, 1.0, 1.0, 48.0, 49.0 ], [5, 4])
      case (7)  ! The same with a still thinner buffer layer and a much thinner top interior layer.
        cols = reshape([ 45.0, 45.0, 0.01, 5.0, 4.99,  1.0, 1.0, 1.0, 20.0, 77.0, &
                         45.0, 45.0, 0.01, 5.0, 4.99,  1.0, 1.0, 1.0, 20.0, 77.0 ], [5, 4])
      case (8)  ! A thick buffer layer that must detrain into a thin interior layer next to deep ones.
        cols = reshape([ 5.0, 5.0, 60.0, 0.5, 29.5,    1.0, 1.0, 1.0, 48.0, 49.0, &
                         5.0, 5.0, 60.0, 0.5, 29.5,    1.0, 1.0, 1.0, 48.0, 49.0 ], [5, 4])
      case (9)  ! As scenario 2, with shallower columns in the middle row (changed below).
        cols = reshape([ 30.0, 25.0, 5.0, 0.5, 39.5,   1.0, 1.0, 1.0, 48.0, 49.0, &
                         30.0, 25.0, 5.0, 0.5, 39.5,   1.0, 1.0, 1.0, 48.0, 49.0 ], [5, 4])
      case (10) ! As scenario 1, with shallower columns in the middle row (changed below).
        cols = reshape([ 1.0, 1.0, 1.0, 0.5, 96.5,   30.0, 30.0, 30.0, 5.0, 5.0, &
                         1.0, 1.0, 1.0, 0.5, 96.5,   30.0, 30.0, 30.0, 5.0, 5.0 ], [5, 4])
    end select
    do m=1,3
      call set_layer_density(fx, st, 1, 1034.0) ; call set_layer_density(fx, st, 2, 1034.2)
      call set_layer_density(fx, st, 3, merge(1036.5, merge(1037.0, 1036.0, m==2), m==1))
      call set_columns(fx, st, cols)
      ! The depth of the middle row of columns differs, which is how topography appears in the layer thicknesses.
      if (n >= 9) st%h(:,fx%G%jsc+1,:) = 0.5 * st%h(:,fx%G%jsc+1,:)
      h0(:,:,:) = st%h(:,:,:) ; T0(:,:,:) = st%tv%T(:,:,:) ; S0(:,:,:) = st%tv%S(:,:,:)
      call run_reg(fx, st, CS)
      write(label, '("scenario ",i1," density ",i1)') n, m
      call check_conservation(error, fx, st, h0, T0, S0, 3, trim(label), spread0, spread1)
    enddo
  enddo
  call restore_bulk(fx, nkml_s, nkmb_s)
  call clean_up_state(st)
  call test_fixture_end(fx)
end subroutine test_scenarios

!> The answers from before 2019 differ from the newer ones only in the bookkeeping of the interface depth, so the
!! conservation properties hold for both, and the older and newer thicknesses differ by at most a small amount
subroutine test_old_answers(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(regularize_layers_CS) :: CS ! The control structure
  type(ed_state), target :: st ! The state
  real, allocatable :: h0(:,:,:), T0(:,:,:), S0(:,:,:) ! The state before
  real :: spread0, spread1 ! The spread of the thickness of the mixed and buffer layers before and after
  integer :: nkml_s, nkmb_s ! The saved numbers of layers

  call test_fixture_init(fx, "reg_old", [character(len=60) :: base_lines, 'REGULARIZE_LAYERS_ANSWER_DATE = 20180101'])
  call set_bulk(fx, 2, 3, nkml_s, nkmb_s)
  call init_reg(fx, CS)
  call set_up_state(fx, st, 0.0)
  call set_layer_density(fx, st, 1, 1034.0) ; call set_layer_density(fx, st, 2, 1034.2)
  call set_layer_density(fx, st, 3, 1034.5)
  call set_up_columns(fx, st, 3, [26.0, 1.0, 26.0, 26.0])
  allocate(h0, mold=st%h) ; allocate(T0, mold=st%tv%T) ; allocate(S0, mold=st%tv%S)
  h0(:,:,:) = st%h(:,:,:) ; T0(:,:,:) = st%tv%T(:,:,:) ; S0(:,:,:) = st%tv%S(:,:,:)
  call run_reg(fx, st, CS)
  call check_conservation(error, fx, st, h0, T0, S0, 3, "old answers", spread0, spread1)
  call check(error, spread1 < spread0, .true., more="the horizontal variation of the mixed layer depth falls")
  call restore_bulk(fx, nkml_s, nkmb_s)
  call clean_up_state(st)
  call test_fixture_end(fx)
end subroutine test_old_answers

!> Two mixed layers and no buffer layers, which makes the bottom mixed layer the one at the base
subroutine test_two_layers(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(regularize_layers_CS) :: CS ! The control structure
  type(ed_state), target :: st ! The state
  real, allocatable :: h0(:,:,:), T0(:,:,:), S0(:,:,:) ! The state before
  real :: spread0, spread1 ! The spread of the thickness of the mixed and buffer layers before and after
  integer :: nkml_s, nkmb_s ! The saved numbers of layers
  integer :: n ! A case index

  call test_fixture_init(fx, "reg_two", [character(len=60) :: base_lines, 'DEBUG = True'])
  call set_bulk(fx, 2, 2, nkml_s, nkmb_s)
  call init_reg(fx, CS)
  call set_up_state(fx, st, 0.0)
  allocate(h0, mold=st%h) ; allocate(T0, mold=st%tv%T) ; allocate(S0, mold=st%tv%S)
  do n=1,2
    call set_layer_density(fx, st, 1, 1034.0)
    call set_layer_density(fx, st, 2, merge(1034.6, 1036.0, n==1))
    call set_up_columns(fx, st, 2, merge([40.0, 1.0, 40.0, 40.0], [45.0, 1.0, 45.0, 1.0], n==1))
    h0(:,:,:) = st%h(:,:,:) ; T0(:,:,:) = st%tv%T(:,:,:) ; S0(:,:,:) = st%tv%S(:,:,:)
    call run_reg(fx, st, CS)
    call check_conservation(error, fx, st, h0, T0, S0, 2, "two mixed layers", spread0, spread1)
    call check(error, spread1 < spread0, .true., more="the horizontal variation of the mixed layer depth falls")
  enddo
  call restore_bulk(fx, nkml_s, nkmb_s)
  call clean_up_state(st)
  call test_fixture_end(fx)
end subroutine test_two_layers

end module MOM_regularize_layers_tests
