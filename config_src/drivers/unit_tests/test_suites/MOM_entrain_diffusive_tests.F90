! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the diapycnal entrainment of the isopycnal (layered) mode: the initialization and the entrainment
!! rates ea and eb of entrainment_diffusive without a bulk mixed layer.
!!
!! The tests use the shared grid of the test fixture with the layer densities of COORD_CONFIG = "layer_ref", which
!! gives evenly spaced target densities Rlay = 1035, 1035.5, ..., 1037 kg m-3.  The thermodynamic state has
!! a linear equation of state, rho = 1037 - 2 + 0.8 S at T = 10 degC, with salinities that put each layer exactly at
!! its target density, so that the correction of the layer densities has nothing to do, unless a test perturbs them.
!!
!! Without a bulk mixed layer and a density correction the entrainment is set by the diffusive flux F through each
!! layer (ea(k+1) = r(k+1) F(k+1), eb(k) = F(k), where r = dsp1_ds is the ratio of the density differences across the
!! interfaces below and above a layer).  The converged flux obeys the quadratic relation F(k) hnew(k) = dtKd(k)
!! (1 + 1/r(k)) / 2, in which hnew is the layer thickness after the entrainment and dtKd is the diffusivity times the
!! time step; this is derived from the update formula for F in the routine and is used to check the results.
module MOM_entrain_diffusive_tests

use MOM_entrain_diffusive, only : entrain_diffusive_CS, entrain_diffusive_init, entrainment_diffusive
use MOM_EOS, only : EOS_type, EOS_init
use MOM_forcing_type, only : forcing
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, check_real_array, fail
use MOM_variables, only : thermo_var_ptrs
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

#include <MOM_memory.h>

public :: collect_tests, ed_state, set_up_state, clean_up_state, init_ed, run_ed, new_thickness, col_spread
public :: Kd_mks_ref, dt_s, base_lines, set_bulk, restore_bulk, set_up_bulk_state, set_layer_density

real, parameter :: dt_s = 1800.0     !< The time step used for the tests [s]
real, parameter :: layer_m = 20.0    !< The thickness of each layer, in m or the equivalent in kg m-2 [m]
real, parameter :: Kd_mks_ref = 1.0e-3 !< The reference diapycnal diffusivity [m2 s-1]
real, parameter :: T_ref = 10.0      !< The uniform temperature [degC]
real, parameter :: R_top = 1035.0    !< The density of a layer with a salinity of zero at T_ref [kg m-3]
character(len=60), parameter :: base_lines(8) = [ character(len=60) :: 'EQN_OF_STATE = "LINEAR"', &
    'RHO_T0_S0 = 1037.0', 'DRHO_DT = -0.2', 'DRHO_DS = 0.8', 'DT = 1800.0', 'MAX_ENT_IT = 50', &
    'TOLERANCE_ENT = 1.0e-9', 'RHO_0 = 1035.0'] !< The parameters used by most of the tests

!> The model state that the routines work on
type :: ed_state
  real, allocatable :: h(:,:,:)      !< Layer thicknesses [H ~> m or kg m-2]
  real, allocatable :: ea(:,:,:)     !< Entrainment from above [H ~> m or kg m-2]
  real, allocatable :: eb(:,:,:)     !< Entrainment from below [H ~> m or kg m-2]
  real, allocatable :: Kd_lay(:,:,:) !< Layer diffusivities [H Z T-1 ~> m2 s-1 or kg m-1 s-1]
  real, allocatable :: Kd_int(:,:,:) !< Interface diffusivities [H Z T-1 ~> m2 s-1 or kg m-1 s-1]
  integer, allocatable :: kb(:,:)    !< The index of the lightest layer denser than the buffer layer
  type(thermo_var_ptrs) :: tv        !< The thermodynamic state with an equation of state
  type(thermo_var_ptrs) :: tv0       !< A thermodynamic state with nothing in it
  type(EOS_type) :: EOS              !< The equation of state
  type(forcing) :: fluxes            !< The surface forcing, with no fields
end type ed_state

contains

!> Collect the tests of the entrainment
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("init defaults", test_init_defaults), &
    new_unittest("init reads parameters", test_init_params), &
    new_unittest("zero diffusivity gives no entrainment", test_zero_kd), &
    new_unittest("uniform diffusivity entrainment obeys the flux relation", test_uniform_kd), &
    new_unittest("entrainment is linear in a small diffusivity", test_linear_small_kd), &
    new_unittest("a consistent state gives the same entrainment with and without T and S", test_consistent_tv), &
    new_unittest("density correction moves layers toward their target densities", test_density_correction), &
    new_unittest("large diffusivity is limited and keeps layers positive", test_large_kd), &
    new_unittest("surface buoyancy loss entrains the second layer from the first", test_buoy_loss), &
    new_unittest("surface buoyancy gain entrains the first layer from the second", test_buoy_gain), &
    new_unittest("uneven stratification obeys the flux relation", test_uneven_stratification), &
    new_unittest("land columns do not entrain", test_land_and_vanished), &
    new_unittest("a specific volume of 1/Rho0 changes nothing", test_spv_avg), &
    new_unittest("a surface buoyancy loss that exceeds the water column", test_buoy_loss_large), &
    new_unittest("few iterations still keep layers positive", test_few_iterations), &
    new_unittest("bulk mixed layer with no diffusivity", test_bulk_zero_kd), &
    new_unittest("bulk mixed layer with a diffusivity entrains the top interior layer", test_bulk_kd), &
    new_unittest("bulk mixed layer with two buffer layers", test_bulk_two_buffer), &
    new_unittest("bulk mixed layer entrains a thin interior layer", test_bulk_thin_layer), &
    new_unittest("bulk mixed layer with a large diffusivity", test_bulk_large_kd), &
    new_unittest("bulk mixed layer density correction", test_bulk_correction), &
    new_unittest("bulk mixed layer sweep of states keeps the entrainment valid", test_bulk_sweep), &
    new_unittest("bulk mixed layer fine sweep of states keeps the entrainment valid", test_bulk_fine_sweep) ]
end subroutine collect_tests

! ----------------------------------------------------------------------------------------------------------------
!  Helpers
! ----------------------------------------------------------------------------------------------------------------

!> Allocate the model state with uniform layers that are layer_m thick, a uniform diffusivity of Kd_mks [m2 s-1], and
!! temperatures and salinities that put every layer at its target density Rlay.
subroutine set_up_state(fx, st, Kd_mks)
  type(test_fixture_type), intent(in)  :: fx !< The model setup, with the parameters of the test
  type(ed_state), target,  intent(out) :: st !< The state, which is allocated here
  real,                    intent(in)  :: Kd_mks !< The diapycnal diffusivity [m2 s-1]
  ! Local variables
  integer :: k, isd, ied, jsd, jed, nz

  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed ; nz = fx%GV%ke
  call EOS_init(fx%PF, st%EOS, fx%US)
  allocate(st%h(isd:ied,jsd:jed,nz), source=layer_m*fx%GV%m_to_H)
  allocate(st%ea(isd:ied,jsd:jed,nz), source=0.0)
  allocate(st%eb(isd:ied,jsd:jed,nz), source=0.0)
  allocate(st%Kd_lay(isd:ied,jsd:jed,nz), source=Kd_mks*fx%GV%m2_s_to_HZ_T)
  allocate(st%Kd_int(isd:ied,jsd:jed,nz+1), source=Kd_mks*fx%GV%m2_s_to_HZ_T)
  allocate(st%kb(isd:ied,jsd:jed), source=0)
  allocate(st%tv%T(isd:ied,jsd:jed,nz), source=T_ref*fx%US%degC_to_C)
  allocate(st%tv%S(isd:ied,jsd:jed,nz), source=0.0)
  call set_salinity(fx, st)
  st%tv%eqn_of_state => st%EOS
  st%tv%P_Ref = 0.0
end subroutine set_up_state

!> Set the salinity of every layer so that its density at T_ref is its target density Rlay.  With the linear
!! equation of state of the tests, rho = 1037 - 0.2*T_ref + 0.8*S, so S = (Rlay - (1037 - 0.2*T_ref)) / 0.8.
subroutine set_salinity(fx, st)
  type(test_fixture_type), intent(in)    :: fx !< The model setup
  type(ed_state),          intent(inout) :: st !< The state, whose salinity is set
  integer :: k

  do k=1,fx%GV%ke
    st%tv%S(:,:,k) = (((fx%GV%Rlay(k)*fx%US%R_to_kg_m3) - (1037.0 - 0.2*T_ref)) / 0.8) * fx%US%ppt_to_S
  enddo
end subroutine set_salinity

!> Release the arrays of the state that are pointed to by its thermodynamic variables
subroutine clean_up_state(st)
  type(ed_state), intent(inout) :: st !< The state

  deallocate(st%tv%T, st%tv%S)
end subroutine clean_up_state

!> Initialize the control structure for a test
subroutine init_ed(fx, CS)
  type(test_fixture_type), target, intent(inout) :: fx !< The model setup, with the parameters of the test
  type(entrain_diffusive_CS),      intent(inout) :: CS !< The control structure

  call entrain_diffusive_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS, just_read_params=.false.)
end subroutine init_ed

!> Run the entrainment, with or without the temperature and salinity
subroutine run_ed(fx, st, CS, use_tv)
  type(test_fixture_type),    intent(in)    :: fx !< The model setup
  type(ed_state),             intent(inout) :: st !< The state
  type(entrain_diffusive_CS), intent(in)    :: CS !< The control structure
  logical,                    intent(in)    :: use_tv !< If true, pass the temperature, salinity and equation of state

  st%ea(:,:,:) = 0.0 ; st%eb(:,:,:) = 0.0
  if (use_tv) then
    call entrainment_diffusive(st%h, st%tv, st%fluxes, dt_s*fx%US%s_to_T, fx%G, fx%GV, fx%US, CS, st%ea, st%eb, &
                               st%kb, st%Kd_lay, st%Kd_int)
  else
    call entrainment_diffusive(st%h, st%tv0, st%fluxes, dt_s*fx%US%s_to_T, fx%G, fx%GV, fx%US, CS, st%ea, st%eb, &
                               st%kb, st%Kd_lay, st%Kd_int)
  endif
end subroutine run_ed

!> The thickness of layer k in the column (i,j) after the entrainment, ea(k) - eb(k-1) + eb(k) - ea(k+1), in which
!! nothing enters the top of the first layer or the bottom of the last [H ~> m or kg m-2]
real function new_thickness(st, i, j, k, nz)
  type(ed_state), intent(in) :: st !< The state
  integer,        intent(in) :: i  !< The i-index of the column
  integer,        intent(in) :: j  !< The j-index of the column
  integer,        intent(in) :: k  !< The layer
  integer,        intent(in) :: nz !< The number of layers

  new_thickness = st%h(i,j,k) + st%ea(i,j,k) + st%eb(i,j,k)
  if (k > 1) new_thickness = new_thickness - st%eb(i,j,k-1)
  if (k < nz) new_thickness = new_thickness - st%ea(i,j,k+1)
end function new_thickness

!> The largest difference from the value in the first computational column over the computational domain of a field
!! at layer k [A]
real function col_spread(G, x, k)
  use MOM_grid, only : ocean_grid_type
  type(ocean_grid_type),                intent(in) :: G !< The ocean's grid
  real, dimension(G%isd:,G%jsd:,:),     intent(in) :: x !< The field [A]
  integer,                              intent(in) :: k !< The layer
  integer :: i, j

  col_spread = 0.0
  do j=G%jsc,G%jec ; do i=G%isc,G%iec
    col_spread = max(col_spread, abs(x(i,j,k) - x(G%isc,G%jsc,k)))
  enddo ; enddo
end function col_spread

!> The ratio of the target density differences below and above layer k, ds_dsp1 = (R(k) - R(k-1)) / (R(k+1) - R(k)),
!! which is a function of the layer densities alone [nondim]
real function ds_dsp1(fx, k)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  integer,                 intent(in) :: k  !< The layer

  ds_dsp1 = (fx%GV%Rlay(k) - fx%GV%Rlay(k-1)) / (fx%GV%Rlay(k+1) - fx%GV%Rlay(k))
end function ds_dsp1

!> Check the thickness change, the signs and the end conditions of the entrainment in every column, and that the
!! column is uniform if it should be.  The total thickness of every column is conserved because the entrainment from
!! above into the first layer and from below into the last layer vanish.
subroutine check_entrainment_basics(error, fx, st, label)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures
  type(test_fixture_type),       intent(in)    :: fx    !< The model setup
  type(ed_state),                intent(in)    :: st    !< The state, after the entrainment
  character(len=*),              intent(in)    :: label !< A description of the case
  ! Local variables
  real :: hsum, hnew_sum, ea_min, eb_min, ea_top, eb_bot, h_min ! Column sum, minima and end values [H ~> m or kg m-2]
  integer :: i, j, k, nz

  nz = fx%GV%ke
  hsum = 0.0 ; hnew_sum = 0.0 ; ea_min = 0.0 ; eb_min = 0.0 ; ea_top = 0.0 ; eb_bot = 0.0 ; h_min = huge(h_min)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    ea_top = max(ea_top, abs(st%ea(i,j,1))) ; eb_bot = max(eb_bot, abs(st%eb(i,j,nz)))
    do k=1,nz
      ea_min = min(ea_min, st%ea(i,j,k)) ; eb_min = min(eb_min, st%eb(i,j,k))
      h_min = min(h_min, new_thickness(st, i, j, k, nz))
      hsum = hsum + st%h(i,j,k) ; hnew_sum = hnew_sum + new_thickness(st, i, j, k, nz)
    enddo
  enddo ; enddo
  call check(error, ea_min >= 0.0, .true., more=label//": entrainment from above is never negative")
  call check(error, eb_min >= 0.0, .true., more=label//": entrainment from below is never negative")
  call check_real(error, ea_top, 0.0, more=label//": nothing entrains into the first layer from above")
  call check_real(error, eb_bot, 0.0, more=label//": nothing entrains into the last layer from below")
  call check_real(error, hnew_sum * fx%GV%H_to_m, hsum * fx%GV%H_to_m, rel=.true., thr=1.0e-12, &
                  more=label//": the total thickness is conserved [m]")
  call check(error, h_min >= 0.0, .true., more=label//": no layer is left with negative thickness")
end subroutine check_entrainment_basics

! ----------------------------------------------------------------------------------------------------------------
!  Initialization
! ----------------------------------------------------------------------------------------------------------------

!> The defaults of the parameters that the initialization reads: five iterations, the default tolerance from the
!! minimum thickness and the diffusivity, a ceiling of 1e4 m on the buffer layer entrainment, and no bulk mixed layer.
subroutine test_init_defaults(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(entrain_diffusive_CS) :: CS ! The control structure
  real :: tol_expect ! The expected default tolerance [H ~> m or kg m-2]

  call test_fixture_init(fx, "ed_defaults", [character(len=60) :: 'DT = 1800.0', 'KD = 1.0e-4'])
  call init_ed(fx, CS)
  ! The default is 100 Angstrom or 1e-4 sqrt(dt Kd) in m, whichever is larger; with dt = 1800 s and Kd = 1e-4 m2 s-1
  ! the second is 1e-4 sqrt(0.18) = 4.24e-5 m, much more than 100 times the default Angstrom thickness.
  tol_expect = 1.0e-4 * sqrt(1800.0 * 1.0e-4) * fx%GV%m_to_H
  call check(error, CS%initialized, .true., more="the control structure is marked as initialized")
  call check(error, associated(CS%diag), .true., more="the diagnostic handle is stored")
  call check(error, CS%bulkmixedlayer, .false., more="no bulk mixed layer without mixed layers in the grid")
  call check(error, CS%max_ent_it, 5, more="default MAX_ENT_IT")
  call check_real(error, CS%Tolerance_Ent, tol_expect, rel=.true., thr=1.0e-12, more="default TOLERANCE_ENT")
  call check_real(error, CS%max_Ent * fx%GV%H_to_m, 1.0e4, rel=.true., thr=1.0e-12, &
                  more="default ENTRAIN_DIFFUSIVE_MAX_ENT [m]")
  call check_real(error, CS%Rho_sig_off * fx%US%R_to_kg_m3, 1000.0, rel=.true., thr=1.0e-12, &
                  more="the offset between potential density and sigma [kg m-3]")
  call test_fixture_end(fx)
end subroutine test_init_defaults

!> Parameters that are set in the file are used, and the length parameters are rescaled from m
subroutine test_init_params(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(entrain_diffusive_CS) :: CS ! The control structure

  call test_fixture_init(fx, "ed_params", [character(len=60) :: 'DT = 900.0', 'MAX_ENT_IT = 9', &
      'TOLERANCE_ENT = 2.5e-3', 'ENTRAIN_DIFFUSIVE_MAX_ENT = 300.0'])
  call init_ed(fx, CS)
  call check(error, CS%max_ent_it, 9, more="MAX_ENT_IT is read")
  call check_real(error, CS%Tolerance_Ent * fx%GV%H_to_m, 2.5e-3, rel=.true., thr=1.0e-12, &
                  more="TOLERANCE_ENT is read and rescaled [m]")
  call check_real(error, CS%max_Ent * fx%GV%H_to_m, 300.0, rel=.true., thr=1.0e-12, &
                  more="ENTRAIN_DIFFUSIVE_MAX_ENT is read and rescaled [m]")
  call test_fixture_end(fx)
end subroutine test_init_params

! ----------------------------------------------------------------------------------------------------------------
!  Entrainment without surface forcing
! ----------------------------------------------------------------------------------------------------------------

!> With no diffusivity nothing mixes, so ea and eb vanish, with or without the temperature and salinity, and kb is 1
!! throughout because there is no bulk mixed layer.
subroutine test_zero_kd(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(entrain_diffusive_CS) :: CS ! The control structure
  type(ed_state), target :: st ! The state
  integer :: nz, ntv ! The number of layers and a counter of passes

  call test_fixture_init(fx, "ed_zero", base_lines)
  call init_ed(fx, CS)
  call set_up_state(fx, st, 0.0)
  nz = fx%GV%ke
  do ntv=1,2
    call run_ed(fx, st, CS, use_tv=(ntv==2))
    call check_real(error, maxval(abs(st%ea(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:))) * fx%GV%H_to_m, 0.0, &
                    more="Kd = 0 gives no entrainment from above")
    call check_real(error, maxval(abs(st%eb(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:))) * fx%GV%H_to_m, 0.0, &
                    more="Kd = 0 gives no entrainment from below")
    call check(error, minval(st%kb(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec)), 1, more="kb is 1 without a mixed layer")
    call check(error, maxval(st%kb(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec)), 1, more="kb is 1 everywhere")
  enddo
  call clean_up_state(st)
  call test_fixture_end(fx)
end subroutine test_zero_kd

!> A uniform diffusivity in uniformly stratified layers.  Without T and S the interior layers satisfy F hnew = dtKd
!! (1 + ds_dsp1) / 2 = dtKd, with F = eb(k), and ea(k+1) = eb(k+1) because the density differences are all equal.
subroutine test_uniform_kd(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(entrain_diffusive_CS) :: CS ! The control structure
  type(ed_state), target :: st ! The state
  real :: dtKd, F_hnew ! The diffusivity times the time step and the product of flux and new thickness [H2]
  real :: ea_ratio, spread ! The largest relative difference of ea from eb in layers 3 to nz-1 and the spread of
                           ! the entrainment over columns [nondim] and [m]
  integer :: k, nz

  call test_fixture_init(fx, "ed_uniform", base_lines)
  call init_ed(fx, CS)
  call set_up_state(fx, st, Kd_mks_ref)
  nz = fx%GV%ke
  call run_ed(fx, st, CS, use_tv=.false.)
  call check_entrainment_basics(error, fx, st, "uniform Kd")

  dtKd = (fx%GV%Z_to_H * ((dt_s*fx%US%s_to_T) * (Kd_mks_ref*fx%GV%m2_s_to_HZ_T)))
  ! The Boussinesq version of this is dt Kd = 1800 * 1e-3 = 1.8 m2.
  do k=2,nz-1
    F_hnew = st%eb(fx%G%isc,fx%G%jsc,k) * new_thickness(st, fx%G%isc, fx%G%jsc, k, nz)
    call check_real(error, F_hnew / dtKd, 1.0, rel=.true., thr=1.0e-6, &
                    more="F hnew = dt Kd for an interior layer with uniform stratification")
  enddo
  ea_ratio = 0.0
  do k=3,nz-1
    ea_ratio = max(ea_ratio, abs(st%ea(fx%G%isc,fx%G%jsc,k) - st%eb(fx%G%isc,fx%G%jsc,k)) / &
                             st%eb(fx%G%isc,fx%G%jsc,k))
  enddo
  call check_real(error, ea_ratio, 0.0, thr=1.0e-12, more="ea(k) = eb(k) for evenly spaced densities")
  call check_real(error, st%ea(fx%G%isc,fx%G%jsc,2) / st%eb(fx%G%isc,fx%G%jsc,2), 1.0, rel=.true., thr=1.0e-12, &
                  more="ea(2) = eb(2) with no surface flux")
  call check_real(error, st%eb(fx%G%isc,fx%G%jsc,1), 0.0, more="no entrainment from layer 2 into layer 1")
  call check(error, st%eb(fx%G%isc,fx%G%jsc,nz-1) > 0.0, .true., more="the layer above the bottom layer entrains")
  spread = 0.0
  do k=1,nz
    spread = max(spread, col_spread(fx%G, st%eb, k), col_spread(fx%G, st%ea, k))
  enddo
  call check_real(error, spread * fx%GV%H_to_m, 0.0, more="all columns are the same [m]")
  call clean_up_state(st)
  call test_fixture_end(fx)
end subroutine test_uniform_kd

!> For a diffusivity so small that a layer's entrainment is far below its thickness, the entrainment is
!! the forward flux F = dtKd (1 + ds_dsp1) / (2 h), which is linear in Kd, so that multiplying Kd by 4 multiplies
!! it by 4.
subroutine test_linear_small_kd(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(entrain_diffusive_CS) :: CS ! The control structure
  type(ed_state), target :: st ! The state
  real :: eb_small, eb_4 ! The entrainment from below in layer 3 for two diffusivities [H ~> m or kg m-2]
  real :: eb_fwd ! The forward estimate dtKd/h [H ~> m or kg m-2]
  integer :: nz

  call test_fixture_init(fx, "ed_linear", base_lines)
  call init_ed(fx, CS)
  call set_up_state(fx, st, 1.0e-7)
  nz = fx%GV%ke
  call run_ed(fx, st, CS, use_tv=.false.)
  eb_small = st%eb(fx%G%isc,fx%G%jsc,3)
  st%Kd_lay(:,:,:) = 4.0e-7 * fx%GV%m2_s_to_HZ_T ; st%Kd_int(:,:,:) = spread(st%Kd_lay(:,:,1), 3, size(st%Kd_int, 3))
  call run_ed(fx, st, CS, use_tv=.false.)
  eb_4 = st%eb(fx%G%isc,fx%G%jsc,3)
  eb_fwd = (fx%GV%Z_to_H * ((dt_s*fx%US%s_to_T) * (1.0e-7*fx%GV%m2_s_to_HZ_T))) / (layer_m*fx%GV%m_to_H)
  call check_real(error, eb_4 / eb_small, 4.0, rel=.true., thr=1.0e-3, more="eb scales linearly with a small Kd")
  call check_real(error, eb_small / eb_fwd, 1.0, rel=.true., thr=1.0e-3, &
                  more="eb is dt Kd / h for a small diffusivity")
  call clean_up_state(st)
  call test_fixture_end(fx)
end subroutine test_linear_small_kd

!> When every layer is at its target density the correction to the layer densities is zero, so including T and S
!! changes nothing beyond the roundoff of the densities.
subroutine test_consistent_tv(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(entrain_diffusive_CS) :: CS ! The control structure
  type(ed_state), target :: st ! The state
  real, allocatable :: ea0(:,:,:), eb0(:,:,:) ! The entrainment without T and S [H ~> m or kg m-2]
  integer :: nz

  call test_fixture_init(fx, "ed_consistent", base_lines)
  call init_ed(fx, CS)
  call set_up_state(fx, st, Kd_mks_ref)
  nz = fx%GV%ke
  call run_ed(fx, st, CS, use_tv=.false.)
  allocate(ea0, mold=st%ea) ; allocate(eb0, mold=st%eb)
  ea0(:,:,:) = st%ea(:,:,:) ; eb0(:,:,:) = st%eb(:,:,:)
  call run_ed(fx, st, CS, use_tv=.true.)
  call check_real_array(error, [st%ea(fx%G%isc:fx%G%iec,fx%G%jsc,:)] * fx%GV%H_to_m, &
                        [ea0(fx%G%isc:fx%G%iec,fx%G%jsc,:)] * fx%GV%H_to_m, thr=1.0e-9, &
                        more="ea with consistent T and S matches ea without [m]")
  call check_real_array(error, [st%eb(fx%G%isc:fx%G%iec,fx%G%jsc,:)] * fx%GV%H_to_m, &
                        [eb0(fx%G%isc:fx%G%iec,fx%G%jsc,:)] * fx%GV%H_to_m, thr=1.0e-9, &
                        more="eb with consistent T and S matches eb without [m]")
  call check_entrainment_basics(error, fx, st, "consistent T and S")
  call clean_up_state(st)
  call test_fixture_end(fx)
end subroutine test_consistent_tv

!> A layer that is lighter than its target density entrains denser water from below (eb up, ea down), by an amount
!! that is limited to the layer's own thickness and the neighboring layers; a heavier layer does the opposite.
subroutine test_density_correction(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(entrain_diffusive_CS) :: CS ! The control structure
  type(ed_state), target :: st ! The state
  real, allocatable :: ea0(:,:,:), eb0(:,:,:) ! The entrainment without a correction [H ~> m or kg m-2]
  integer :: i, j, nz

  call test_fixture_init(fx, "ed_correct", base_lines)
  call init_ed(fx, CS)
  call set_up_state(fx, st, Kd_mks_ref)
  nz = fx%GV%ke
  call run_ed(fx, st, CS, use_tv=.false.)
  allocate(ea0, mold=st%ea) ; allocate(eb0, mold=st%eb)
  ea0(:,:,:) = st%ea(:,:,:) ; eb0(:,:,:) = st%eb(:,:,:)

  ! Make layer 3 lighter than its target by 0.05 kg m-3, which is 10% of the density spacing, by lowering its
  ! salinity by 0.05/0.8 ppt, and layer 2 heavier than its target by raising the salinity by the same amount.
  st%tv%S(:,:,3) = st%tv%S(:,:,3) - (0.05 / 0.8) * fx%US%ppt_to_S
  st%tv%S(:,:,2) = st%tv%S(:,:,2) + (0.05 / 0.8) * fx%US%ppt_to_S
  call run_ed(fx, st, CS, use_tv=.true.)
  i = fx%G%isc ; j = fx%G%jsc
  call check(error, st%eb(i,j,3) > eb0(i,j,3), .true., more="a light layer entrains more from below")
  call check(error, st%ea(i,j,3) < ea0(i,j,3), .true., more="a light layer entrains less from above")
  call check(error, st%eb(i,j,2) < eb0(i,j,2), .true., more="a heavy layer entrains less from below")
  call check(error, st%ea(i,j,2) > ea0(i,j,2), .true., more="a heavy layer entrains more from above")
  ! The correction F_cor moves eb up by F_cor and ea down by dsp1_ds F_cor = F_cor with equal density spacing.
  call check_real(error, (st%eb(i,j,3) - eb0(i,j,3)) * fx%GV%H_to_m, (ea0(i,j,3) - st%ea(i,j,3)) * fx%GV%H_to_m, &
                  rel=.true., thr=1.0e-9, more="eb and ea change by the same amount in the correction [m]")
  call check_entrainment_basics(error, fx, st, "density correction")
  call clean_up_state(st)
  call test_fixture_end(fx)
end subroutine test_density_correction

!> A diffusivity so large that the diffusive flux hits the maximum that keeps the layers above Angstrom: the
!! entrainment saturates, the layers remain positive and the column mass is conserved.
subroutine test_large_kd(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(entrain_diffusive_CS) :: CS ! The control structure
  type(ed_state), target :: st ! The state
  real :: eb_mod, eb_huge ! The entrainment from below in layer 3 for a large and a huge diffusivity [m]

  call test_fixture_init(fx, "ed_large", base_lines)
  call init_ed(fx, CS)
  call set_up_state(fx, st, 10.0)
  call run_ed(fx, st, CS, use_tv=.false.)
  call check_entrainment_basics(error, fx, st, "large Kd")
  eb_mod = st%eb(fx%G%isc,fx%G%jsc,3) * fx%GV%H_to_m
  st%Kd_lay(:,:,:) = 1.0e4 * fx%GV%m2_s_to_HZ_T ; st%Kd_int(:,:,:) = spread(st%Kd_lay(:,:,1), 3, size(st%Kd_int, 3))
  call run_ed(fx, st, CS, use_tv=.false.)
  call check_entrainment_basics(error, fx, st, "huge Kd")
  eb_huge = st%eb(fx%G%isc,fx%G%jsc,3) * fx%GV%H_to_m
  call check(error, eb_huge < 5.0*layer_m, .true., more="the entrainment of a huge Kd is bounded by the mass")
  call check(error, eb_huge >= eb_mod, .true., more="more diffusivity does not entrain less")
  ! The same with the density correction active.
  call run_ed(fx, st, CS, use_tv=.true.)
  call check_entrainment_basics(error, fx, st, "huge Kd with T and S")
  call clean_up_state(st)
  call test_fixture_end(fx)
end subroutine test_large_kd

! ----------------------------------------------------------------------------------------------------------------
!  Surface buoyancy flux
! ----------------------------------------------------------------------------------------------------------------

!> The magnitude of the entrainment that the surface buoyancy flux gives [H ~> m or kg m-2], which is dt B / g'(2)
!! in thickness (or times the mean density of layers 1 and 2 for mass) for a flux B [m2 s-3]
real function buoy_entrainment(fx, buoy_mks)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  real,                    intent(in) :: buoy_mks !< The surface buoyancy flux [m2 s-3]
  real :: gp2_mks, dz_m ! The reduced gravity across the interface below the top layer [m s-2] and the entrained
                        ! thickness of water [m]

  gp2_mks = fx%GV%g_prime(2) * (fx%US%L_to_m**2 * fx%US%m_to_Z * fx%US%s_to_T**2)
  dz_m = (dt_s * buoy_mks) / gp2_mks
  if (fx%GV%Boussinesq) then
    buoy_entrainment = dz_m * fx%GV%m_to_H
  else
    buoy_entrainment = (dz_m * 0.5 * (fx%GV%Rlay(1) + fx%GV%Rlay(2)) * fx%US%R_to_kg_m3) * fx%GV%kg_m2_to_H
  endif
end function buoy_entrainment

!> With no diffusivity, a buoyancy loss at the surface (a negative buoyancy flux) makes layer 2 entrain
!! dt |B| / g'(2) from layer 1 and nothing else moves, so layer 1 thins and layer 2 thickens by that amount.
subroutine test_buoy_loss(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(entrain_diffusive_CS) :: CS ! The control structure
  type(ed_state), target :: st ! The state
  real :: expect ! The expected entrainment [H ~> m or kg m-2]
  integer :: i, j

  call test_fixture_init(fx, "ed_buoy_loss", base_lines)
  call init_ed(fx, CS)
  call set_up_state(fx, st, 0.0)
  allocate(st%fluxes%buoy(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=-1.0e-7 * fx%US%m_to_L**2 * fx%US%T_to_s**3)
  expect = buoy_entrainment(fx, 1.0e-7)
  call run_ed(fx, st, CS, use_tv=.false.)
  i = fx%G%isc ; j = fx%G%jsc
  call check_real(error, st%ea(i,j,2) * fx%GV%H_to_m, abs(expect) * fx%GV%H_to_m, rel=.true., thr=1.0e-9, &
                  more="a buoyancy loss entrains layer 2 from layer 1 by dt B / g' [m]")
  call check_real(error, st%eb(i,j,1), 0.0, more="no upward entrainment into layer 1 with a buoyancy loss")
  call check_real(error, maxval(abs(st%ea(i,j,3:))) + maxval(abs(st%eb(i,j,2:))), 0.0, &
                  more="no other entrainment without diffusivity")
  call check_real(error, (new_thickness(st, i, j, 1, fx%GV%ke) - st%h(i,j,1)) * fx%GV%H_to_m, &
                  -abs(expect) * fx%GV%H_to_m, rel=.true., thr=1.0e-9, more="layer 1 loses the entrained water [m]")
  call check_entrainment_basics(error, fx, st, "buoyancy loss")
  deallocate(st%fluxes%buoy)
  call clean_up_state(st)
  call test_fixture_end(fx)
end subroutine test_buoy_loss

!> With no diffusivity, a buoyancy gain at the surface makes layer 1 entrain dt B / g'(2) from layer 2
subroutine test_buoy_gain(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(entrain_diffusive_CS) :: CS ! The control structure
  type(ed_state), target :: st ! The state
  real :: expect ! The expected entrainment [H ~> m or kg m-2]
  integer :: i, j

  call test_fixture_init(fx, "ed_buoy_gain", base_lines)
  call init_ed(fx, CS)
  call set_up_state(fx, st, 0.0)
  allocate(st%fluxes%buoy(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=1.0e-7 * fx%US%m_to_L**2 * fx%US%T_to_s**3)
  expect = buoy_entrainment(fx, 1.0e-7)
  call run_ed(fx, st, CS, use_tv=.false.)
  i = fx%G%isc ; j = fx%G%jsc
  call check_real(error, st%eb(i,j,1) * fx%GV%H_to_m, expect * fx%GV%H_to_m, rel=.true., thr=1.0e-9, &
                  more="a buoyancy gain entrains layer 1 from layer 2 by dt B / g' [m]")
  call check_real(error, st%ea(i,j,2), 0.0, more="layer 2 does not entrain from layer 1 with a buoyancy gain")
  call check_real(error, (new_thickness(st, i, j, 1, fx%GV%ke) - st%h(i,j,1)) * fx%GV%H_to_m, &
                  expect * fx%GV%H_to_m, rel=.true., thr=1.0e-9, more="layer 1 gains the entrained water [m]")
  call check_entrainment_basics(error, fx, st, "buoyancy gain")
  deallocate(st%fluxes%buoy)
  call clean_up_state(st)
  call test_fixture_end(fx)
end subroutine test_buoy_gain

! ----------------------------------------------------------------------------------------------------------------
!  Uneven stratification and masks
! ----------------------------------------------------------------------------------------------------------------

!> With layer densities that are unevenly spaced, ea(k+1) = dsp1_ds(k+1) eb(k+1) in the interior, and the flux
!! relation F hnew = dtKd (1 + ds_dsp1) / 2 holds.  The layer densities and reduced gravities of the shared vertical
!! grid are changed for this test and restored at its end.
subroutine test_uneven_stratification(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(entrain_diffusive_CS) :: CS ! The control structure
  type(ed_state), target :: st ! The state
  real :: Rlay_save(5), gprime_save(6) ! The saved layer densities and reduced gravities for restoring
  real :: dR(5) ! The new layer density increments [kg m-3]
  real :: dtKd, F_hnew, r ! The diffusivity times the time step [H2], the product of flux and thickness [H2]
                          ! and the density difference ratio dsp1_ds [nondim]
  integer :: k, nz, i, j
  real :: g_mks ! The gravitational acceleration [m s-2]

  call test_fixture_init(fx, "ed_uneven", base_lines)
  nz = fx%GV%ke
  Rlay_save(:) = fx%GV%Rlay(1:nz) ; gprime_save(:) = fx%GV%g_prime(1:nz+1)
  dR(:) = [0.0, 0.3, 0.6, 1.0, 1.7]
  g_mks = fx%GV%g_Earth * (fx%US%L_to_m**2 * fx%US%m_to_Z * fx%US%s_to_T**2)
  do k=2,nz
    fx%GV%Rlay(k) = fx%GV%Rlay(k-1) + dR(k) * fx%US%kg_m3_to_R
    if (fx%GV%Boussinesq .or. fx%GV%semi_Boussinesq) then
      fx%GV%g_prime(k) = (dR(k) * g_mks / (fx%GV%Rho0*fx%US%R_to_kg_m3)) * (fx%US%m_s_to_L_T**2 * fx%US%Z_to_m)
    else
      fx%GV%g_prime(k) = (2.0*g_mks * (dR(k) / ((fx%GV%Rlay(k)+fx%GV%Rlay(k-1)) * fx%US%R_to_kg_m3))) * &
                         (fx%US%m_s_to_L_T**2 * fx%US%Z_to_m)
    endif
  enddo
  call init_ed(fx, CS)
  call set_up_state(fx, st, Kd_mks_ref)
  call run_ed(fx, st, CS, use_tv=.false.)
  call check_entrainment_basics(error, fx, st, "uneven stratification")
  i = fx%G%isc ; j = fx%G%jsc
  dtKd = (fx%GV%Z_to_H * ((dt_s*fx%US%s_to_T) * (Kd_mks_ref*fx%GV%m2_s_to_HZ_T)))
  do k=2,nz-1
    F_hnew = st%eb(i,j,k) * new_thickness(st, i, j, k, nz)
    call check_real(error, F_hnew / (0.5 * dtKd * (1.0 + ds_dsp1(fx, k))), 1.0, rel=.true., thr=1.0e-6, &
                    more="F hnew = dtKd (1 + ds_dsp1) / 2 for uneven stratification")
  enddo
  do k=3,nz-1
    r = 1.0 / ds_dsp1(fx, k)
    call check_real(error, st%ea(i,j,k) / st%eb(i,j,k), r, rel=.true., thr=1.0e-9, &
                    more="ea(k) = dsp1_ds(k) eb(k) for uneven stratification")
  enddo
  ! The same with the density correction active, for a state in which every layer is at its new target density.
  call set_salinity(fx, st)
  call run_ed(fx, st, CS, use_tv=.true.)
  call check_entrainment_basics(error, fx, st, "uneven stratification with T and S")
  fx%GV%Rlay(1:nz) = Rlay_save(:) ; fx%GV%g_prime(1:nz+1) = gprime_save(:)
  call clean_up_state(st)
  call test_fixture_end(fx)
end subroutine test_uneven_stratification

!> A column that is land is left alone while its neighbors entrain.  The land mask of the shared grid is changed for
!! this test and restored at its end.
subroutine test_land_and_vanished(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(entrain_diffusive_CS) :: CS ! The control structure
  type(ed_state), target :: st ! The state
  real :: mask_save ! The saved value of the mask in the land column [nondim]
  integer :: i, j, nz

  call test_fixture_init(fx, "ed_land", base_lines)
  call init_ed(fx, CS)
  call set_up_state(fx, st, Kd_mks_ref)
  nz = fx%GV%ke
  i = fx%G%isc ; j = fx%G%jsc
  mask_save = fx%G%mask2dT(i,j)
  fx%G%mask2dT(i,j) = 0.0
  call run_ed(fx, st, CS, use_tv=.false.)
  call check_real(error, (maxval(abs(st%ea(i,j,:))) + maxval(abs(st%eb(i,j,:)))) * fx%GV%H_to_m, 0.0, &
                  more="a land column does not entrain [m]")
  call check(error, st%eb(i+1,j,3) > 0.0, .true., more="the neighboring ocean column does entrain")
  fx%G%mask2dT(i,j) = mask_save
  call clean_up_state(st)
  call test_fixture_end(fx)
end subroutine test_land_and_vanished

!> When the specific volume of the layers is given and is 1 / Rho0, the diffusivities are converted to thickness
!! units with a factor that is 1, so the results are the same as without the specific volume.  This is the path
!! that the model takes when it is not Boussinesq.
subroutine test_spv_avg(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(entrain_diffusive_CS) :: CS ! The control structure
  type(ed_state), target :: st ! The state
  real, allocatable :: ea0(:,:,:), eb0(:,:,:) ! The entrainment without the specific volume [H ~> m or kg m-2]

  call test_fixture_init(fx, "ed_spv", base_lines)
  call init_ed(fx, CS)
  call set_up_state(fx, st, Kd_mks_ref)
  call run_ed(fx, st, CS, use_tv=.true.)
  allocate(ea0, mold=st%ea) ; allocate(eb0, mold=st%eb)
  ea0(:,:,:) = st%ea(:,:,:) ; eb0(:,:,:) = st%eb(:,:,:)
  allocate(st%tv%SpV_avg(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,fx%GV%ke), source=1.0/fx%GV%Rho0)
  call run_ed(fx, st, CS, use_tv=.true.)
  call check_real_array(error, [st%ea(fx%G%isc:fx%G%iec,fx%G%jsc,:)] * fx%GV%H_to_m, &
                        [ea0(fx%G%isc:fx%G%iec,fx%G%jsc,:)] * fx%GV%H_to_m, thr=1.0e-9, &
                        more="ea with a specific volume of 1/Rho0 matches ea without [m]")
  call check_real_array(error, [st%eb(fx%G%isc:fx%G%iec,fx%G%jsc,:)] * fx%GV%H_to_m, &
                        [eb0(fx%G%isc:fx%G%iec,fx%G%jsc,:)] * fx%GV%H_to_m, thr=1.0e-9, &
                        more="eb with a specific volume of 1/Rho0 matches eb without [m]")
  deallocate(st%tv%SpV_avg)
  call clean_up_state(st)
  call test_fixture_end(fx)
end subroutine test_spv_avg

!> A buoyancy loss that would entrain more than the whole water column is limited, with the layers kept positive
subroutine test_buoy_loss_large(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(entrain_diffusive_CS) :: CS ! The control structure
  type(ed_state), target :: st ! The state
  real :: unlimited ! The entrainment without limits [H ~> m or kg m-2]

  call test_fixture_init(fx, "ed_buoy_large", base_lines)
  call init_ed(fx, CS)
  call set_up_state(fx, st, 0.0)
  allocate(st%fluxes%buoy(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=-1.0e-3 * fx%US%m_to_L**2 * fx%US%T_to_s**3)
  unlimited = buoy_entrainment(fx, 1.0e-3)
  call run_ed(fx, st, CS, use_tv=.false.)
  call check_entrainment_basics(error, fx, st, "buoyancy loss that is too large")
  call check(error, unlimited > 5.0*layer_m*fx%GV%m_to_H, .true., more="the buoyancy loss exceeds the water column")
  call check(error, st%ea(fx%G%isc,fx%G%jsc,2) < unlimited, .true., more="the entrainment is limited")
  call run_ed(fx, st, CS, use_tv=.true.)
  call check_entrainment_basics(error, fx, st, "buoyancy loss that is too large with T and S")
  deallocate(st%fluxes%buoy)
  call clean_up_state(st)
  call test_fixture_end(fx)
end subroutine test_buoy_loss_large

!> With only one or two iterations allowed the fluxes are limited by the final clipping, so that the layers stay
!! positive and the column mass is conserved, with and without a bulk mixed layer
subroutine test_few_iterations(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(entrain_diffusive_CS) :: CS ! The control structure
  type(ed_state), target :: st ! The state
  integer :: nkml_s, nkmb_s ! The saved numbers of layers
  integer :: n, m ! Loop counters over the number of iterations and the kind of mixed layer

  call test_fixture_init(fx, "ed_few_it", base_lines)
  do m=0,1
    if (m == 1) call set_bulk(fx, 1, 2, nkml_s, nkmb_s)
    call init_ed(fx, CS)
    if (m == 0) then
      call set_up_state(fx, st, 1.0)
    else
      call set_up_bulk_state(fx, st, 1.0, 2)
    endif
    st%h(:,:,3) = 2.0 * fx%GV%m_to_H ; st%h(:,:,4) = 1.0 * fx%GV%m_to_H
    do n=1,2
      CS%max_ent_it = n
      call run_ed(fx, st, CS, use_tv=.true.)
      call check_entrainment_basics(error, fx, st, "few iterations")
    enddo
    call clean_up_state(st)
    if (m == 1) call restore_bulk(fx, nkml_s, nkmb_s)
  enddo
  call test_fixture_end(fx)
end subroutine test_few_iterations

! ----------------------------------------------------------------------------------------------------------------
!  Bulk mixed layer
! ----------------------------------------------------------------------------------------------------------------

!> Set the number of mixed layers, and of mixed and buffer layers, in the shared vertical grid, which makes the module
!! treat the top layers as a bulk mixed layer, after saving the values that are there.  The vertical grid is shared,
!! so a test that calls this must restore the saved values with restore_bulk at its end.
subroutine set_bulk(fx, nkml, nkmb, save_nkml, save_nkmb)
  type(test_fixture_type), intent(inout) :: fx !< The model setup
  integer,                 intent(in)    :: nkml !< The number of mixed layers
  integer,                 intent(in)    :: nkmb !< The number of mixed and buffer layers
  integer,                 intent(out)   :: save_nkml !< The previous number of mixed layers
  integer,                 intent(out)   :: save_nkmb !< The previous number of mixed and buffer layers

  save_nkml = fx%GV%nkml ; save_nkmb = fx%GV%nk_rho_varies
  fx%GV%nkml = nkml ; fx%GV%nk_rho_varies = nkmb
end subroutine set_bulk

!> Restore the numbers of mixed and buffer layers in the shared vertical grid
subroutine restore_bulk(fx, save_nkml, save_nkmb)
  type(test_fixture_type), intent(inout) :: fx !< The model setup
  integer,                 intent(in)    :: save_nkml !< The number of mixed layers to restore
  integer,                 intent(in)    :: save_nkmb !< The number of mixed and buffer layers to restore

  fx%GV%nkml = save_nkml ; fx%GV%nk_rho_varies = save_nkmb
end subroutine restore_bulk

!> Set the salinity of layer k in every column so that the density of the layer at T_ref is rho_mks [kg m-3]
subroutine set_layer_density(fx, st, k, rho_mks)
  type(test_fixture_type), intent(in)    :: fx !< The model setup
  type(ed_state),          intent(inout) :: st !< The state, whose salinity is set
  integer,                 intent(in)    :: k  !< The layer
  real,                    intent(in)    :: rho_mks !< The density at T_ref [kg m-3]

  st%tv%S(:,:,k) = ((rho_mks - (1037.0 - 0.2*T_ref)) / 0.8) * fx%US%ppt_to_S
end subroutine set_layer_density

!> Set up a state for the bulk mixed layer tests: the mixed and buffer layers are lighter than the interior layers,
!! at 1034.0 kg m-3 for layer 1 and 1034.5 kg m-3 for the others, with interior layers at their target densities
!! of 1036, 1036.5 and 1037 kg m-3 for layers 3 to 5.
subroutine set_up_bulk_state(fx, st, Kd_mks, nkmb)
  type(test_fixture_type), intent(in)  :: fx !< The model setup
  type(ed_state), target,  intent(out) :: st !< The state, which is allocated here
  real,                    intent(in)  :: Kd_mks !< The diapycnal diffusivity [m2 s-1]
  integer,                 intent(in)  :: nkmb !< The number of mixed and buffer layers
  integer :: k

  call set_up_state(fx, st, Kd_mks)
  call set_layer_density(fx, st, 1, 1034.0)
  do k=2,nkmb ; call set_layer_density(fx, st, k, 1034.5) ; enddo
end subroutine set_up_bulk_state

!> Check the properties that must hold for any bulk mixed layer entrainment: the basics of check_entrainment_basics,
!! the same result in every column, and kb in its allowed range.
subroutine check_bulk_basics(error, fx, st, nkmb, label)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures
  type(test_fixture_type),       intent(in)    :: fx    !< The model setup
  type(ed_state),                intent(in)    :: st    !< The state, after the entrainment
  integer,                       intent(in)    :: nkmb  !< The number of mixed and buffer layers
  character(len=*),              intent(in)    :: label !< A description of the case
  real :: spread ! The spread of the entrainment over columns [H ~> m or kg m-2]
  integer :: k

  call check_entrainment_basics(error, fx, st, label)
  spread = 0.0
  do k=1,fx%GV%ke
    spread = max(spread, col_spread(fx%G, st%eb, k), col_spread(fx%G, st%ea, k))
  enddo
  call check_real(error, spread * fx%GV%H_to_m, 0.0, more=label//": all columns are the same [m]")
  call check(error, minval(st%kb(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec)) > nkmb, .true., &
             more=label//": kb is below the buffer layers")
end subroutine check_bulk_basics

!> With no diffusivity there is no mixing, so nothing entrains, and kb is the first interior layer
subroutine test_bulk_zero_kd(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(entrain_diffusive_CS) :: CS ! The control structure
  type(ed_state), target :: st ! The state
  integer :: nkml_s, nkmb_s ! The saved numbers of layers

  call test_fixture_init(fx, "ed_bulk_zero", base_lines)
  call set_bulk(fx, 1, 2, nkml_s, nkmb_s)
  call init_ed(fx, CS)
  call set_up_bulk_state(fx, st, 0.0, 2)
  call run_ed(fx, st, CS, use_tv=.true.)
  call check(error, CS%bulkmixedlayer, .true., more="the module uses a bulk mixed layer")
  call check_bulk_basics(error, fx, st, 2, "bulk, Kd = 0")
  call check_real(error, (maxval(abs(st%ea(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:))) + &
                          maxval(abs(st%eb(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:)))) * fx%GV%H_to_m, 0.0, &
                  more="no entrainment without diffusivity [m]")
  call check(error, st%kb(fx%G%isc,fx%G%jsc), 3, more="kb is the first interior layer")
  call restore_bulk(fx, nkml_s, nkmb_s)
  call clean_up_state(st)
  call test_fixture_end(fx)
end subroutine test_bulk_zero_kd

!> With a diffusivity the top interior layer, kb, entrains from the buffer layer above it (ea(kb) > 0) and the lower
!! interior layers entrain from both sides, which moves water downward and upward in the column
subroutine test_bulk_kd(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(entrain_diffusive_CS) :: CS ! The control structure
  type(ed_state), target :: st ! The state
  integer :: nkml_s, nkmb_s ! The saved numbers of layers
  integer :: i, j

  call test_fixture_init(fx, "ed_bulk_kd", base_lines)
  call set_bulk(fx, 1, 2, nkml_s, nkmb_s)
  call init_ed(fx, CS)
  call set_up_bulk_state(fx, st, Kd_mks_ref, 2)
  call run_ed(fx, st, CS, use_tv=.true.)
  i = fx%G%isc ; j = fx%G%jsc
  call check_bulk_basics(error, fx, st, 2, "bulk, Kd")
  call check(error, st%kb(i,j), 3, more="kb is the first interior layer")
  call check(error, st%ea(i,j,3) > 0.0, .true., more="the first interior layer entrains from the buffer layer")
  call check(error, st%eb(i,j,4) > 0.0, .true., more="the second interior layer entrains from below")
  call check_real(error, st%ea(i,j,1), 0.0, more="no entrainment into the mixed layer from above")
  call restore_bulk(fx, nkml_s, nkmb_s)
  call clean_up_state(st)
  call test_fixture_end(fx)
end subroutine test_bulk_kd

!> A bulk mixed layer of one mixed and two buffer layers, with and without a mixed layer that is much lighter
subroutine test_bulk_two_buffer(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(entrain_diffusive_CS) :: CS ! The control structure
  type(ed_state), target :: st ! The state
  integer :: nkml_s, nkmb_s ! The saved numbers of layers
  integer :: i, j

  call test_fixture_init(fx, "ed_bulk_two", base_lines)
  call set_bulk(fx, 1, 3, nkml_s, nkmb_s)
  call init_ed(fx, CS)
  call set_up_bulk_state(fx, st, Kd_mks_ref, 3)
  call run_ed(fx, st, CS, use_tv=.true.)
  i = fx%G%isc ; j = fx%G%jsc
  call check_bulk_basics(error, fx, st, 3, "bulk with two buffer layers")
  call check(error, st%kb(i,j), 4, more="kb is the first interior layer")
  call check(error, st%ea(i,j,2) >= 0.0, .true., more="the first buffer layer entrains from above")
  call check(error, st%ea(i,j,4) > 0.0, .true., more="the first interior layer entrains from the buffer layers")
  ! A much larger diffusivity across the buffer layers, to exercise the limits on entrainment between them.
  st%Kd_int(:,:,2:3) = 1.0e3 * fx%GV%m2_s_to_HZ_T ; st%Kd_lay(:,:,2:3) = 1.0e3 * fx%GV%m2_s_to_HZ_T
  call run_ed(fx, st, CS, use_tv=.true.)
  call check_bulk_basics(error, fx, st, 3, "bulk with two buffer layers and strong mixing")
  call restore_bulk(fx, nkml_s, nkmb_s)
  call clean_up_state(st)
  call test_fixture_end(fx)
end subroutine test_bulk_two_buffer

!> A thin interior layer just below the buffer layer, which is lighter than the buffer layer will be after mixing, is
!! entrained into the buffer layer, so that kb moves down by one layer
subroutine test_bulk_thin_layer(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(entrain_diffusive_CS) :: CS ! The control structure
  type(ed_state), target :: st ! The state
  integer :: nkml_s, nkmb_s ! The saved numbers of layers
  integer :: i, j

  call test_fixture_init(fx, "ed_bulk_thin", base_lines)
  call set_bulk(fx, 1, 2, nkml_s, nkmb_s)
  call init_ed(fx, CS)
  call set_up_bulk_state(fx, st, Kd_mks_ref, 2)
  ! The buffer layer is denser than the target density of layer 3 (1036), and layer 3 is very thin: it is entrained.
  call set_layer_density(fx, st, 2, 1036.3)
  st%h(:,:,3) = 0.01 * fx%GV%m_to_H
  call run_ed(fx, st, CS, use_tv=.true.)
  i = fx%G%isc ; j = fx%G%jsc
  call check(error, st%kb(i,j), 4, more="kb moves below the entrained thin layer")
  call check_bulk_basics(error, fx, st, 2, "bulk with a thin interior layer")
  call restore_bulk(fx, nkml_s, nkmb_s)
  call clean_up_state(st)
  call test_fixture_end(fx)
end subroutine test_bulk_thin_layer

!> A very large diffusivity with a bulk mixed layer, with no iterations allowed, and with thin interior layers,
!! exercises the limits on the fluxes
subroutine test_bulk_large_kd(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(entrain_diffusive_CS) :: CS ! The control structure
  type(ed_state), target :: st ! The state
  integer :: nkml_s, nkmb_s ! The saved numbers of layers
  integer :: n

  call test_fixture_init(fx, "ed_bulk_large", base_lines)
  call set_bulk(fx, 1, 2, nkml_s, nkmb_s)
  call init_ed(fx, CS)
  call set_up_bulk_state(fx, st, 1.0, 2)
  do n=1,4
    select case (n)
      case (1) ; st%Kd_lay(:,:,:) = 1.0 * fx%GV%m2_s_to_HZ_T
      case (2) ; st%Kd_lay(:,:,:) = 100.0 * fx%GV%m2_s_to_HZ_T
      case (3) ; st%Kd_lay(:,:,:) = 1.0e4 * fx%GV%m2_s_to_HZ_T
      case (4)
        st%Kd_lay(:,:,:) = 10.0 * fx%GV%m2_s_to_HZ_T
        st%h(:,:,4) = 0.5 * fx%GV%m_to_H ; st%h(:,:,5) = 0.5 * fx%GV%m_to_H
    end select
    st%Kd_int(:,:,:) = spread(st%Kd_lay(:,:,1), 3, size(st%Kd_int, 3))
    call run_ed(fx, st, CS, use_tv=.true.)
    call check_entrainment_basics(error, fx, st, "bulk with a large Kd")
  enddo
  call restore_bulk(fx, nkml_s, nkmb_s)
  call clean_up_state(st)
  call test_fixture_end(fx)
end subroutine test_bulk_large_kd

!> With a bulk mixed layer, a layer below the first interior layer that is lighter than its target density entrains
!! more from below, and so does the first interior layer
subroutine test_bulk_correction(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(entrain_diffusive_CS) :: CS ! The control structure
  type(ed_state), target :: st ! The state
  real, allocatable :: eb0(:,:,:) ! The entrainment from below without a correction [H ~> m or kg m-2]
  integer :: nkml_s, nkmb_s ! The saved numbers of layers
  integer :: i, j, n

  call test_fixture_init(fx, "ed_bulk_corr", base_lines)
  call set_bulk(fx, 1, 2, nkml_s, nkmb_s)
  call init_ed(fx, CS)
  call set_up_bulk_state(fx, st, Kd_mks_ref, 2)
  call run_ed(fx, st, CS, use_tv=.true.)
  allocate(eb0, mold=st%eb) ; eb0(:,:,:) = st%eb(:,:,:)
  i = fx%G%isc ; j = fx%G%jsc
  ! Layer 4 lighter than its target by 0.05 kg m-3.
  call set_layer_density(fx, st, 4, 1036.45)
  call run_ed(fx, st, CS, use_tv=.true.)
  call check_bulk_basics(error, fx, st, 2, "bulk with a light interior layer")
  call check(error, st%eb(i,j,4) > eb0(i,j,4), .true., more="a light layer entrains more from below")
  ! The first interior layer too light, and too heavy.
  do n=1,2
    call set_layer_density(fx, st, 4, 1036.5)
    call set_layer_density(fx, st, 3, merge(1035.9, 1036.1, n==1))
    call run_ed(fx, st, CS, use_tv=.true.)
    call check_bulk_basics(error, fx, st, 2, "bulk with a layer kb that is off its target density")
  enddo
  call restore_bulk(fx, nkml_s, nkmb_s)
  call clean_up_state(st)
  call test_fixture_end(fx)
end subroutine test_bulk_correction

!> A sweep over mixed layer and interior densities, diffusivities and interior thicknesses, with one and two buffer
!! layers, in which the entrainment must always be nonnegative, conserve the column mass and keep the layers positive.
!! The states range from stable to ones in which the mixed layer is denser than the first interior layers.
subroutine test_bulk_sweep(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(entrain_diffusive_CS) :: CS ! The control structure
  type(ed_state), target :: st ! The state
  real, parameter :: rho_ml(4) = [1034.0, 1035.8, 1036.3, 1037.2] ! Densities of the buffer layers [kg m-3]
  real, parameter :: Kd_list(4) = [1.0e-5, 1.0e-3, 1.0e-1, 1.0e1] ! Diffusivities [m2 s-1]
  real, parameter :: h_list(3) = [20.0, 1.0, 0.05] ! Thicknesses of interior layers [m]
  integer :: nkml_s, nkmb_s ! The saved numbers of layers
  integer :: nkmb, ir, ik, ih ! The number of mixed and buffer layers and loop indices
  character(len=80) :: label ! A description of the case

  call test_fixture_init(fx, "ed_bulk_sweep", base_lines)
  do nkmb=2,3
    call set_bulk(fx, 1, nkmb, nkml_s, nkmb_s)
    call init_ed(fx, CS)
    call set_up_bulk_state(fx, st, Kd_mks_ref, nkmb)
    do ir=1,size(rho_ml) ; do ik=1,size(Kd_list) ; do ih=1,size(h_list)
      call set_layer_density(fx, st, 1, rho_ml(ir) - 0.3)
      call set_layer_density(fx, st, 2, rho_ml(ir))
      if (nkmb == 3) call set_layer_density(fx, st, 3, rho_ml(ir) + 0.1)
      st%h(:,:,:) = layer_m * fx%GV%m_to_H
      st%h(:,:,nkmb+1:) = h_list(ih) * fx%GV%m_to_H
      st%Kd_lay(:,:,:) = Kd_list(ik) * fx%GV%m2_s_to_HZ_T ; st%Kd_int(:,:,:) = Kd_list(ik) * fx%GV%m2_s_to_HZ_T
      call run_ed(fx, st, CS, use_tv=.true.)
      write(label, '("bulk sweep nkmb=",i1," rho=",i1," Kd=",i1," h=",i1)') nkmb, ir, ik, ih
      call check_entrainment_basics(error, fx, st, trim(label))
    enddo ; enddo ; enddo
    call clean_up_state(st)
    call restore_bulk(fx, nkml_s, nkmb_s)
  enddo
  call test_fixture_end(fx)
end subroutine test_bulk_sweep

!> A finer sweep of the density of the buffer layers, the thickness of the top interior layer and the diffusivity,
!! which includes states in which the entrainment that is allowed by the density of the interior layers has a maximum
!! inside its range, so that the iteration that brackets and then refines that maximum is used.
subroutine test_bulk_fine_sweep(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(entrain_diffusive_CS) :: CS ! The control structure
  type(ed_state), target :: st ! The state
  real :: rho_b ! The density of the lower buffer layer [kg m-3]
  real :: Kd_mks, h_int ! The diffusivity [m2 s-1] and the thickness of the top interior layer [m]
  integer :: nkml_s, nkmb_s ! The saved numbers of layers
  integer :: ir, ik, ih ! Loop indices
  character(len=80) :: label ! A description of the case

  call test_fixture_init(fx, "ed_bulk_fine", base_lines)
  call set_bulk(fx, 1, 2, nkml_s, nkmb_s)
  call init_ed(fx, CS)
  call set_up_bulk_state(fx, st, Kd_mks_ref, 2)
  do ir=0,30 ; do ik=-6,2 ; do ih=0,6
    rho_b = 1034.0 + 0.12*real(ir)
    Kd_mks = 10.0**real(ik) ; h_int = 0.02 * 3.0**real(ih)
    call set_layer_density(fx, st, 1, rho_b - 0.2)
    call set_layer_density(fx, st, 2, rho_b)
    st%h(:,:,:) = layer_m * fx%GV%m_to_H
    st%h(:,:,3) = h_int * fx%GV%m_to_H
    st%Kd_lay(:,:,:) = Kd_mks * fx%GV%m2_s_to_HZ_T ; st%Kd_int(:,:,:) = Kd_mks * fx%GV%m2_s_to_HZ_T
    call run_ed(fx, st, CS, use_tv=.true.)
    write(label, '("bulk fine sweep rho=",i2," Kd=",i2," h=",i1)') ir, ik, ih
    call check_entrainment_basics(error, fx, st, trim(label))
  enddo ; enddo ; enddo
  call clean_up_state(st)
  call restore_bulk(fx, nkml_s, nkmb_s)
  call test_fixture_end(fx)
end subroutine test_bulk_fine_sweep

end module MOM_entrain_diffusive_tests
