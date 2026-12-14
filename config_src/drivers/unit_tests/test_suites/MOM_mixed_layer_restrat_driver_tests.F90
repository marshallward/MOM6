! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the initialization, restart registration and 3-d drivers of the mixed-layer restratification
!! parameterization, which are run with the shared grid of the test fixture.
!!
!! The tests use a flat 4 x 3 x 5 Cartesian grid with 100 km cells and an f-plane (plus a weak beta-plane)
!! Coriolis parameter, a linear equation of state, rho = 1000 - 0.2 T + 0.8 S, and five layers that are each
!! 20 m thick.  The top layers of each column have a density that varies in the zonal direction as
!! rho = 1025 + drho*i**2 (so that the stream function, and hence the thickness tendency, varies from face to
!! face), and any layers below them are 1 kg m-3 denser.  There are no meridional gradients, so there are no
!! meridional transports.  Expected values are worked out in MKS units from the formulas that are documented in
!! the module (Fox-Kemper et al., 2008, 2011; Bodner et al., 2023; Zhang et al., 2023), from the exposed
!! shape functions mu() and xi(), or from limiting cases, and are compared with results converted to MKS
!! units, so that a run with dimensional rescaling tests dimensional consistency.
module MOM_mixed_layer_restrat_driver_tests

use MOM_EOS, only : EOS_type, EOS_init
use MOM_forcing_type, only : mech_forcing
use MOM_grid, only : ocean_grid_type
use MOM_lateral_mixing_coeffs, only : VarMix_CS
use MOM_mixed_layer_restrat, only : mixedlayer_restrat_CS, mixedlayer_restrat_init
use MOM_mixed_layer_restrat, only : mixedlayer_restrat_register_restarts, mixedlayer_restrat
use MOM_mixed_layer_restrat, only : mu, xi, detect_mld, growth_time, get_restrat_scheme
use MOM_init_test_files, only : write_lonlatz_file
use MOM_io, only : create_MOM_file, MOM_write_field, MOM_field, MOM_infra_file, vardesc, var_desc, SINGLE_FILE
use MOM_restart, only : MOM_restart_CS, restart_init, restart_end, set_initialized
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_test_fixture, only : shared_grid_copy, save_shared_grid, restore_shared_grid
use MOM_testdrive_utils, only : check, check_real, remove_files, to_string
use MOM_time_manager, only : set_calendar_type, get_calendar_type, GREGORIAN
use MOM_variables, only : thermo_var_ptrs
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

#include <MOM_memory.h>

public :: collect_tests

! These are shared with the tests of the diagnostics of the same module.
public :: mle_state, init_restrat, set_up_state, run_restrat, mks_flux, fk_psi, bodner_psi, zhang_psi, layer_shape
public :: rho_diff, zhang_dxi, set_strain
public :: dt_s, layer_m, coef_fk, ustar_m_s, rel_tol, base_lines, register_only, set_non_boussinesq

type(shared_grid_copy) :: saved_grids !< The copy of the shared grids made while the model is non-Boussinesq
real, parameter :: dt_s = 900.0     !< The time step used for the tests [s]
real, parameter :: layer_m = 20.0   !< The thickness of each layer [m]
real, parameter :: rho_a = 1025.0   !< The density at the top of the columns, before the zonal variations [kg m-3]
real, parameter :: coef_fk = 0.01   !< The Fox-Kemper restratification coefficient used in the tests [nondim]
real, parameter :: ustar_m_s = 0.01 !< The friction velocity used in the tests [m s-1]
real, parameter :: rel_tol = 1.0e-8 !< The relative tolerance for comparisons with the MKS formulas, which are not
                                    !! written in the same order as the model's expressions and where the density
                                    !! differences are taken between numbers of about 1000 [nondim]
character(len=60), parameter :: base_lines(5) = [ character(len=60) :: 'MIXEDLAYER_RESTRAT = True', &
    'EQN_OF_STATE = "LINEAR"', 'RHO_T0_S0 = 1000.0', 'DRHO_DT = -0.2', 'DRHO_DS = 0.8'] !< The parameters that
                       !! all of the tests of the 3-d drivers use

!> The model state that the drivers use
type :: mle_state
  real, allocatable :: h(:,:,:)    !< Layer thicknesses [H ~> m or kg m-2]
  real, allocatable :: u(:,:,:)    !< Zonal velocity [L T-1 ~> m s-1]
  real, allocatable :: v(:,:,:)    !< Meridional velocity [L T-1 ~> m s-1]
  real, allocatable :: uhtr(:,:,:) !< Accumulated zonal mass transport [H L2 ~> m3 or kg]
  real, allocatable :: vhtr(:,:,:) !< Accumulated meridional mass transport [H L2 ~> m3 or kg]
  real, allocatable :: T(:,:,:)    !< Temperature [C ~> degC]
  real, allocatable :: S(:,:,:)    !< Salinity [S ~> ppt]
  real, allocatable :: ustar(:,:)  !< Friction velocity [Z T-1 ~> m s-1]
  real, allocatable :: rho(:,:,:)  !< The density of each layer, from the linear equation of state [kg m-3]
  real, allocatable :: varT(:,:,:) !< Subgrid temperature variance, for the Stanley parameterization [C2 ~> degC2]
  real, pointer :: h_MLD(:,:) => NULL() !< Mixed layer thickness from the PBL [H ~> m or kg m-2]
  real, pointer :: BLD(:,:)   => NULL() !< Boundary layer depth from the PBL [Z ~> m]
  real, pointer :: bflux(:,:) => NULL() !< Surface buoyancy flux from the PBL [Z2 T-3 ~> m2 s-3]
  real, pointer :: Lam2(:,:)  => NULL() !< The inverse square of the Langmuir number [nondim]
  type(thermo_var_ptrs) :: tv           !< The thermodynamic state
  type(mech_forcing) :: forces          !< The mechanical forcing
  type(EOS_type) :: EOS                 !< The equation of state
  type(VarMix_CS) :: VarMix             !< The variable mixing structure, for the resolution function
end type mle_state

contains

!> Collect the tests of the mixed-layer restratification initialization and drivers
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("init with MIXEDLAYER_RESTRAT false", test_init_off), &
    new_unittest("init with default Fox-Kemper parameters", test_init_defaults), &
    new_unittest("init reads and rescales the Fox-Kemper parameters", test_init_overrides), &
    new_unittest("init answer date defaults and growth time", test_init_answer_date), &
    new_unittest("init selects the restratification scheme", test_init_scheme), &
    new_unittest("init with the Bodner scheme", test_init_bodner), &
    new_unittest("init with the Zhang scheme and restart status", test_init_zhang), &
    new_unittest("init with a bulk mixed layer ignores the ALE-only schemes", test_init_nkml), &
    new_unittest("restart registration follows the options", test_register_restarts), &
    new_unittest("detect_mld finds the density jump", test_detect_mld), &
    new_unittest("growth_time limits", test_growth_time), &
    new_unittest("Fox-Kemper with uniform density does nothing", test_om4_uniform), &
    new_unittest("Fox-Kemper transports of a two-layer mixed layer", test_om4_two_layer), &
    new_unittest("Fox-Kemper scales with the coefficient and the square of the MLD", test_om4_scaling), &
    new_unittest("Fox-Kemper with a detected mixed layer depth", test_om4_detected), &
    new_unittest("Fox-Kemper is limited by the thickness that is available", test_om4_cfl), &
    new_unittest("Fox-Kemper with a frontal length scale", test_om4_front_length), &
    new_unittest("Fox-Kemper growth time options", test_om4_growth_time), &
    new_unittest("Fox-Kemper with filtered mixed layer depths", test_om4_filters), &
    new_unittest("bulk mixed layer restratification", test_bml), &
    new_unittest("Bodner restratification", test_bodner), &
    new_unittest("Bodner restratification with a detected MLD and wave enhancement", test_bodner_options), &
    new_unittest("Bodner running means of the depths", test_bodner_filters), &
    new_unittest("Bodner with fields read from files", test_bodner_files), &
    new_unittest("Bodner transports are zero on closed faces", test_bodner_closed), &
    new_unittest("semi-Boussinesq mode agrees with Boussinesq mode", test_semi_boussinesq), &
    new_unittest("Zhang restratification", test_zhang), &
    new_unittest("meridional transports follow the same formulas", test_meridional), &
    new_unittest("restratification without the Boussinesq approximation", test_non_boussinesq), &
    new_unittest("Stanley parameterization with no variance changes nothing", test_stanley), &
    new_unittest("debugging checksums do not change results", test_debug) ]
end subroutine collect_tests

! ----------------------------------------------------------------------------------------------------------------
!  Helpers
! ----------------------------------------------------------------------------------------------------------------

!> Set up the restart structure, register the restart fields and initialize the control structure.
subroutine init_restrat(fx, CS, restart_CS, used)
  type(test_fixture_type),        intent(inout) :: fx !< The model setup, with the parameters of the test
  type(mixedlayer_restrat_CS),    intent(out)   :: CS !< The control structure
  type(MOM_restart_CS),           pointer       :: restart_CS !< The restart control structure, allocated here
  logical,                        intent(out)   :: used !< True if the module is used

  call register_only(fx, CS, restart_CS)
  used = mixedlayer_restrat_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS, restart_CS)
end subroutine init_restrat

!> Allocate the model state, with layers that are each layer_m thick, the friction velocity ustar_m_s, and a density
!! of rho_a + drho*i**2 (or j**2 if merid is true) in the top nuni layers and 1 kg m-3 more than that in the layers
!! below.
subroutine set_up_state(fx, st, nuni, drho, mld_m, merid)
  type(test_fixture_type), intent(in)    :: fx    !< The model setup
  type(mle_state), target, intent(out)   :: st    !< The state, which is allocated here
  integer,                 intent(in)    :: nuni  !< The number of layers at the top with a uniform density
  real,                    intent(in)    :: drho  !< The coefficient of the zonal density variation [kg m-3]
  real,                    intent(in)    :: mld_m !< The mixed layer depth from the PBL [m]
  logical,       optional, intent(in)    :: merid !< If true, the density varies with j instead of i
  ! Local variables
  real :: rho_k   ! The density of the layer [kg m-3]
  logical :: zonal ! If true, the density varies in the zonal direction
  integer :: i, j, k, isd, ied, jsd, jed, IsdB, IedB, JsdB, JedB, nz

  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed
  IsdB = fx%G%IsdB ; IedB = fx%G%IedB ; JsdB = fx%G%JsdB ; JedB = fx%G%JedB ; nz = fx%GV%ke
  zonal = .true. ; if (present(merid)) zonal = .not.merid
  call EOS_init(fx%PF, st%EOS, fx%US)
  allocate(st%h(isd:ied,jsd:jed,nz), source=layer_m*fx%GV%m_to_H)
  allocate(st%u(IsdB:IedB,jsd:jed,nz), source=0.0)
  allocate(st%v(isd:ied,JsdB:JedB,nz), source=0.0)
  allocate(st%uhtr(IsdB:IedB,jsd:jed,nz), source=0.0)
  allocate(st%vhtr(isd:ied,JsdB:JedB,nz), source=0.0)
  allocate(st%T(isd:ied,jsd:jed,nz), source=0.0)
  allocate(st%S(isd:ied,jsd:jed,nz), source=35.0*fx%US%ppt_to_S)
  allocate(st%rho(isd:ied,jsd:jed,nz), source=0.0)
  allocate(st%ustar(isd:ied,jsd:jed), source=ustar_m_s*fx%US%m_to_Z*fx%US%T_to_s)
  allocate(st%h_MLD(isd:ied,jsd:jed), source=mld_m*fx%GV%m_to_H)
  allocate(st%BLD(isd:ied,jsd:jed), source=mld_m*fx%US%m_to_Z)
  do k=1,nz ; do j=jsd,jed ; do i=isd,ied
    if (zonal) then
      rho_k = rho_a + drho * real(i)**2
    else
      rho_k = rho_a + drho * real(j)**2
    endif
    if (k > nuni) rho_k = rho_k + 1.0
    ! The linear equation of state is rho = 1000 - 0.2 T + 0.8 S, with S = 35 ppt, so T = (1028 - rho) / 0.2.
    st%T(i,j,k) = ((1028.0 - rho_k) / 0.2) * fx%US%degC_to_C
    st%rho(i,j,k) = 1000.0 - 0.2*(st%T(i,j,k)*fx%US%C_to_degC) + 0.8*35.0
  enddo ; enddo ; enddo
  st%tv%eqn_of_state => st%EOS
  st%tv%T => st%T ; st%tv%S => st%S
  st%forces%ustar => st%ustar
end subroutine set_up_state

!> Call the driver of the restratification parameterization with the state.
subroutine run_restrat(fx, st, CS, dt)
  type(test_fixture_type),     intent(inout) :: fx !< The model setup
  type(mle_state),             intent(inout) :: st !< The state
  type(mixedlayer_restrat_CS), intent(inout) :: CS !< The control structure
  real,                        intent(in)    :: dt !< The time step [s]

  call mixedlayer_restrat(st%h, st%u, st%v, st%uhtr, st%vhtr, st%tv, st%forces, dt*fx%US%s_to_T, st%BLD, &
                          st%h_MLD, st%bflux, st%VarMix, fx%G, fx%GV, fx%US, CS, st%Lam2)
end subroutine run_restrat

!> The gravitational acceleration divided by the Boussinesq reference density [m4 s-2 kg-1]
real function g_over_rho0(fx)
  type(test_fixture_type), intent(in) :: fx !< The model setup

  g_over_rho0 = (fx%GV%g_Earth_Z_T2 * (fx%US%Z_to_m * fx%US%s_to_T**2)) / (fx%GV%Rho0 * fx%US%R_to_kg_m3)
end function g_over_rho0

!> Convert an accumulated transport [H L2 ~> m3 or kg] to a mean volume transport over the time step in MKS units
real function mks_flux(fx, x, dt)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  real,                    intent(in) :: x  !< An accumulated transport [H L2 ~> m3]
  real,          optional, intent(in) :: dt !< The time step, by default dt_s [s]

  mks_flux = x * (fx%GV%H_to_m * fx%US%L_to_m**2) / dt_s
  if (present(dt)) mks_flux = x * (fx%GV%H_to_m * fx%US%L_to_m**2) / dt
end function mks_flux

!> The difference in buoyancy of the mixed layers on two sides of a face, in MKS units, as the model defines it for
!! the general coordinate code.  With the Boussinesq approximation the buoyancy is -g rho / rho0, otherwise it is
!! g rho0 / rho with an effective reference density rho0 that is the ratio of the units of thickness and mass.
real function dbuoy(fx, rho_a, rho_b)
  type(test_fixture_type), intent(in) :: fx    !< The model setup
  real,                    intent(in) :: rho_a !< The density on the side of the face with the lower index [kg m-3]
  real,                    intent(in) :: rho_b !< The density on the side of the face with the higher index [kg m-3]
  ! Local variables
  real :: g, rho0_eff ! The gravitational acceleration [m s-2] and the effective reference density [kg m-3]

  g = fx%GV%g_Earth_Z_T2 * (fx%US%Z_to_m * fx%US%s_to_T**2)
  if (fx%GV%Boussinesq) then
    dbuoy = -g_over_rho0(fx) * (rho_b - rho_a)
  else
    rho0_eff = (fx%GV%H_to_RZ * (fx%US%R_to_kg_m3 * fx%US%Z_to_m)) / fx%GV%H_to_m
    dbuoy = (g * rho0_eff) * (1.0/rho_b - 1.0/rho_a)
  endif
end function dbuoy

!> The Coriolis parameter averaged to a face, in MKS units, as in the model, for a zonal (dir=1) or meridional
!! (dir=2) face
real function absf_face(fx, dir, i, j)
  type(test_fixture_type), intent(in) :: fx  !< The model setup
  integer,                 intent(in) :: dir !< 1 for the zonal face to the east of i,j and 2 for the meridional face
                                             !! to the north of i,j
  integer,                 intent(in) :: i   !< The i-index of the face
  integer,                 intent(in) :: j   !< The j-index of the face

  if (dir == 1) then
    absf_face = 0.5*(abs(fx%G%CoriolisBu(i,j-1)) + abs(fx%G%CoriolisBu(i,j))) * fx%US%s_to_T
  else
    absf_face = 0.5*(abs(fx%G%CoriolisBu(i-1,j)) + abs(fx%G%CoriolisBu(i,j))) * fx%US%s_to_T
  endif
end function absf_face

!> The Fox-Kemper stream function amplitude at a face in MKS units, from the expressions
!! timescale = coef * (f + 2 m) / (16 (f**2 + m**2)), with the mixing rate m = pi**2 kappa / h**2 and the peak
!! viscosity kappa = vonKar u* (h u*) / (f h + 4 u*), and psi = timescale (dy/dx) h**2 d(b)/dI, where b is the buoyancy
!! of the mixed layer.  The stream function is negative when the density of the east (north) side is greater than that
!! of the west (south) side, because the buoyancy is minus the density times g / rho0.
real function fk_psi(fx, CS, dir, I, j, coef, hvel, ustar, rho_a, rho_b)
  type(test_fixture_type),     intent(in) :: fx    !< The model setup
  type(mixedlayer_restrat_CS), intent(in) :: CS    !< The control structure
  integer,                     intent(in) :: dir   !< 1 for a zonal face and 2 for a meridional face
  integer,                     intent(in) :: I     !< The i-index of the face
  integer,                     intent(in) :: j     !< The j-index of the face
  real,                        intent(in) :: coef  !< The restratification coefficient [nondim]
  real,                        intent(in) :: hvel  !< The thickness of the mixed layer [m]
  real,                        intent(in) :: ustar !< The friction velocity [m s-1]
  real,                        intent(in) :: rho_a !< The mixed layer density at the lower index side [kg m-3]
  real,                        intent(in) :: rho_b !< The mixed layer density at the higher index side [kg m-3]
  ! Local variables
  real :: absf, u_s, mixrate, timescale, geom ! The Coriolis parameter [s-1], friction velocity [m s-1], mixing rate
                                              ! [s-1], growth timescale [s] and ratio of the face length to the spacing

  absf = absf_face(fx, dir, i, j)
  u_s = max(CS%ustar_min * fx%GV%H_to_m * fx%US%s_to_T, ustar)
  mixrate = (CS%vonKar * 9.8696) * u_s**2 / (absf*hvel**2 + 4.0*hvel*u_s)
  timescale = coef * 0.0625 * (absf + 2.0*mixrate) / (absf**2 + mixrate**2)
  if (dir == 1) then
    geom = fx%G%dyCu(I,j) * fx%G%IdxCu_OBCmask(I,j)
  else
    geom = fx%G%dxCv(I,j) * fx%G%IdyCv_OBCmask(I,j)
  endif
  fk_psi = (timescale * geom) * dbuoy(fx, rho_a, rho_b) * hvel**2
end function fk_psi

!> The change in mu() across a layer of a mixed layer, for the layers of the column at the face, where the layers
!! each have the thickness hk [m] and the mixed layer is mld [m] thick.
subroutine layer_shape(nz, hk, mld, tail, a)
  integer, intent(in)  :: nz    !< The number of layers
  real,    intent(in)  :: hk    !< The thickness of each layer [m]
  real,    intent(in)  :: mld   !< The thickness of the mixed layer [m]
  real,    intent(in)  :: tail  !< The fraction by which the mixed layer is extended, MLE_TAIL_DH [nondim]
  real,    intent(out) :: a(nz) !< The change in mu(z/MLD) across each layer, upper minus lower [nondim]
  real :: zpa, zpb ! The positions of the top and bottom of the layer, normalized by the mixed layer depth [nondim]
  integer :: k

  zpa = 0.0
  do k=1,nz
    zpb = zpa - hk / mld
    a(k) = mu(zpa, tail) - mu(zpb, tail)
    zpa = zpb
  enddo
end subroutine layer_shape

! ----------------------------------------------------------------------------------------------------------------
!  Initialization and restart registration
! ----------------------------------------------------------------------------------------------------------------

!> Check that nothing is set up when MIXEDLAYER_RESTRAT is false
subroutine test_init_off(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(mixedlayer_restrat_CS), target :: CS
  type(MOM_restart_CS), pointer :: restart_CS
  logical :: used

  call test_fixture_init(fx, "mlr_off", [character(len=60) :: 'MIXEDLAYER_RESTRAT = False', &
                                           'MLE_MLD_DECAY_TIME = 3600.0'])
  call init_restrat(fx, CS, restart_CS, used)
  call check(error, used, .false., more="MIXEDLAYER_RESTRAT = False is not used")
  call check(error, CS%initialized, .false., more="the control structure is not initialized when not used")
  call check(error, allocated(CS%MLD_filtered), .false., more="no restart fields are allocated when not used")
  call restart_end(restart_CS)
  call test_fixture_end(fx)
end subroutine test_init_off

!> Check the defaults of the Fox-Kemper scheme
subroutine test_init_defaults(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(mixedlayer_restrat_CS), target :: CS
  type(MOM_restart_CS), pointer :: restart_CS
  logical :: used

  call test_fixture_init(fx, "mlr_defaults", [character(len=60) :: 'MIXEDLAYER_RESTRAT = True'])
  call init_restrat(fx, CS, restart_CS, used)
  call check(error, used, .true., more="MIXEDLAYER_RESTRAT = True is used")
  call check(error, CS%initialized, .true., more="the control structure is initialized")
  call check(error, trim(CS%restrat_scheme), "FOX-KEMPER", more="default RESTRAT_SCHEME")
  call check(error, CS%use_Bodner .or. CS%use_Zhang23, .false., more="neither Bodner nor Zhang by default")
  call check_real(error, CS%ml_restrat_coef, 0.0, more="default FOX_KEMPER_ML_RESTRAT_COEF", thr=0.0)
  call check_real(error, CS%ml_restrat_coef2, 0.0, more="default FOX_KEMPER_ML_RESTRAT_COEF2", thr=0.0)
  call check_real(error, CS%vonKar, 0.41, more="default VON_KARMAN_CONST", thr=0.0)
  call check_real(error, CS%front_length, 0.0, more="default MLE_FRONT_LENGTH", thr=0.0)
  call check(error, CS%fl_from_file, .false., more="default MLE_FRONT_LENGTH_FROM_FILE")
  call check(error, CS%MLE_use_PBL_MLD, .false., more="default MLE_USE_PBL_MLD")
  call check_real(error, CS%MLE_density_diff*fx%US%R_to_kg_m3, 0.03, more="default MLE_DENSITY_DIFF [kg m-3]", &
                  thr=1.0e-12, rel=.true.)
  call check_real(error, CS%MLE_MLD_decay_time, 0.0, more="default MLE_MLD_DECAY_TIME", thr=0.0)
  call check_real(error, CS%MLE_MLD_decay_time2, 0.0, more="default MLE_MLD_DECAY_TIME2", thr=0.0)
  call check_real(error, CS%MLE_tail_dh, 0.0, more="default MLE_TAIL_DH", thr=0.0)
  call check_real(error, CS%MLE_MLD_stretch, 1.0, more="default MLE_MLD_STRETCH", thr=0.0)
  call check_real(error, CS%Kv_restrat, 0.0, more="default KV_RESTRAT", thr=0.0)
  call check(error, CS%answer_date, 20261231, more="default ML_RESTRAT_ANSWER_DATE")
  call check(error, CS%use_growth_time, .false., more="growth_time() is not used by default")
  ! The default minimum friction velocity is 2e-4 omega times the Angstrom thickness (plus a negligible value).
  call check_real(error, CS%ustar_min * fx%GV%H_to_m * fx%US%s_to_T, &
                  (2.0e-4 * 7.2921e-5) * ((fx%GV%Angstrom_Z + fx%GV%dZ_subroundoff) * fx%US%Z_to_m), &
                  more="default RESTRAT_USTAR_MIN [m s-1]", thr=1.0e-12, rel=.true.)
  call check(error, allocated(CS%MLD_filtered), .false., more="no filtered MLD is registered by default")
  call restart_end(restart_CS)
  call test_fixture_end(fx)
end subroutine test_init_defaults

!> Check that every Fox-Kemper parameter is read, and rescaled to the internal units.
subroutine test_init_overrides(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(mixedlayer_restrat_CS), target :: CS
  type(MOM_restart_CS), pointer :: restart_CS
  logical :: used

  call test_fixture_init(fx, "mlr_overrides", [character(len=60) :: 'MIXEDLAYER_RESTRAT = True', &
      'FOX_KEMPER_ML_RESTRAT_COEF = 0.8', 'FOX_KEMPER_ML_RESTRAT_COEF2 = 0.3', 'MLE_FRONT_LENGTH = 5000.0', &
      'MLE_USE_PBL_MLD = False', 'MLE_MLD_DECAY_TIME = 86400.0', 'MLE_MLD_DECAY_TIME2 = 864000.0', &
      'MLE_DENSITY_DIFF = 0.05', 'MLE_TAIL_DH = 0.1', 'MLE_MLD_STRETCH = 1.2', 'KV_RESTRAT = 1.0e-4', &
      'VON_KARMAN_CONST = 0.4', 'RESTRAT_USTAR_MIN = 1.0e-3', 'MLE%ML_RESTRAT_ANSWER_DATE = 20240101'])
  call init_restrat(fx, CS, restart_CS, used)
  call check(error, used, .true., more="the module is used")
  call check_real(error, CS%ml_restrat_coef, 0.8, more="FOX_KEMPER_ML_RESTRAT_COEF", thr=0.0)
  call check_real(error, CS%ml_restrat_coef2, 0.3, more="FOX_KEMPER_ML_RESTRAT_COEF2", thr=0.0)
  call check_real(error, CS%front_length * fx%US%L_to_m, 5000.0, more="MLE_FRONT_LENGTH [m]", thr=1.0e-12, rel=.true.)
  call check(error, CS%MLE_use_PBL_MLD, .false., more="MLE_USE_PBL_MLD")
  call check_real(error, CS%MLE_MLD_decay_time * fx%US%T_to_s, 86400.0, more="MLE_MLD_DECAY_TIME [s]", &
                  thr=1.0e-12, rel=.true.)
  call check_real(error, CS%MLE_MLD_decay_time2 * fx%US%T_to_s, 864000.0, more="MLE_MLD_DECAY_TIME2 [s]", &
                  thr=1.0e-12, rel=.true.)
  call check_real(error, CS%MLE_density_diff * fx%US%R_to_kg_m3, 0.05, more="MLE_DENSITY_DIFF [kg m-3]", &
                  thr=1.0e-12, rel=.true.)
  call check_real(error, CS%MLE_tail_dh, 0.1, more="MLE_TAIL_DH", thr=0.0)
  call check_real(error, CS%MLE_MLD_stretch, 1.2, more="MLE_MLD_STRETCH", thr=0.0)
  call check_real(error, CS%Kv_restrat * (fx%GV%H_to_m**2 * fx%US%s_to_T), 1.0e-4, more="KV_RESTRAT [m2 s-1]", &
                  thr=1.0e-12, rel=.true.)
  call check_real(error, CS%vonKar, 0.4, more="VON_KARMAN_CONST", thr=0.0)
  call check_real(error, CS%ustar_min * fx%GV%H_to_m * fx%US%s_to_T, 1.0e-3, more="RESTRAT_USTAR_MIN [m s-1]", &
                  thr=1.0e-12, rel=.true.)
  call check(error, CS%answer_date, 20240101, more="ML_RESTRAT_ANSWER_DATE")
  call check(error, CS%use_growth_time, .true., more="a positive KV_RESTRAT turns on growth_time()")
  call check(error, allocated(CS%MLD_filtered), .true., more="MLE_MLD_DECAY_TIME registers MLD_filtered")
  call check(error, allocated(CS%MLD_filtered_slow), .true., more="MLE_MLD_DECAY_TIME2 registers MLD_filtered_slow")
  call check(error, allocated(CS%wpup_filtered), .false., more="no momentum flux is registered for Fox-Kemper")
  call restart_end(restart_CS)
  call test_fixture_end(fx)
end subroutine test_init_overrides

!> Check how the answer date defaults to DEFAULT_ANSWER_DATE and switches on the growth time
subroutine test_init_answer_date(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(mixedlayer_restrat_CS), target :: CS
  type(MOM_restart_CS), pointer :: restart_CS
  logical :: used

  call test_fixture_init(fx, "mlr_date1", [character(len=60) :: 'MIXEDLAYER_RESTRAT = True', &
                                             'DEFAULT_ANSWER_DATE = 20230101'])
  call init_restrat(fx, CS, restart_CS, used)
  call check(error, CS%answer_date, 20230101, more="the answer date follows DEFAULT_ANSWER_DATE")
  call check(error, CS%use_growth_time, .false., more="an early answer date does not use growth_time()")
  call restart_end(restart_CS)
  call test_fixture_end(fx)

  call test_fixture_init(fx, "mlr_date2", [character(len=60) :: 'MIXEDLAYER_RESTRAT = True', &
                                             'MLE%ML_RESTRAT_ANSWER_DATE = 20270101'])
  call init_restrat(fx, CS, restart_CS, used)
  call check(error, CS%answer_date, 20270101, more="a date after 2026 is not limited")
  call check(error, CS%use_growth_time, .true., more="an answer date after 20261231 uses growth_time()")
  call restart_end(restart_CS)
  call test_fixture_end(fx)
end subroutine test_init_answer_date

!> Check how RESTRAT_SCHEME and the deprecated MLE%USE_BODNER23 select the scheme
subroutine test_init_scheme(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  character(len=32) :: scheme ! The selected scheme
  logical :: use_Bodner, use_Zhang23 ! True if the scheme is selected

  call test_fixture_init(fx, "mlr_scheme1", [character(len=60) :: 'RESTRAT_SCHEME = bodner23'])
  call get_restrat_scheme(fx%PF, "test", scheme, use_Bodner, use_Zhang23, log_params=.true.)
  call check(error, trim(scheme), "BODNER23", more="a lower case scheme name is converted to upper case")
  call check(error, use_Bodner, .true., more="BODNER23 selects Bodner")
  call check(error, use_Zhang23, .false., more="BODNER23 does not select Zhang")
  call test_fixture_end(fx)

  call test_fixture_init(fx, "mlr_scheme2", [character(len=60) :: 'RESTRAT_SCHEME = ZHANG23'])
  call get_restrat_scheme(fx%PF, "test", scheme, use_Bodner, use_Zhang23, log_params=.true.)
  call check(error, trim(scheme), "ZHANG23", more="the Zhang scheme name")
  call check(error, use_Bodner, .false., more="ZHANG23 does not select Bodner")
  call check(error, use_Zhang23, .true., more="ZHANG23 selects Zhang")
  call test_fixture_end(fx)

  call test_fixture_init(fx, "mlr_scheme3", [character(len=60) :: 'MLE%USE_BODNER23 = True'])
  call get_restrat_scheme(fx%PF, "test", scheme, use_Bodner, use_Zhang23, log_params=.true.)
  call check(error, trim(scheme), "BODNER23", more="the deprecated MLE%USE_BODNER23 = True selects BODNER23")
  call check(error, use_Bodner, .true., more="the deprecated flag selects Bodner")
  call test_fixture_end(fx)

  call test_fixture_init(fx, "mlr_scheme4", [character(len=60) :: 'MLE%USE_BODNER23 = False'])
  call get_restrat_scheme(fx%PF, "test", scheme, use_Bodner, use_Zhang23, log_params=.true.)
  call check(error, trim(scheme), "FOX-KEMPER", more="MLE%USE_BODNER23 = False leaves the default")
  call check(error, use_Bodner .or. use_Zhang23, .false., more="the deprecated flag false selects neither")
  call test_fixture_end(fx)

  call test_fixture_init(fx, "mlr_scheme5", [character(len=60) :: 'MLE%USE_BODNER23 = True', &
                                               'RESTRAT_SCHEME = BODNER23'])
  call get_restrat_scheme(fx%PF, "test", scheme, use_Bodner, use_Zhang23, log_params=.false.)
  call check(error, use_Bodner, .true., more="the deprecated flag may agree with RESTRAT_SCHEME")
  call test_fixture_end(fx)
end subroutine test_init_scheme

!> Check the Bodner parameters, and the restart fields that go with the scheme
subroutine test_init_bodner(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(mixedlayer_restrat_CS), target :: CS
  type(MOM_restart_CS), pointer :: restart_CS
  logical :: used

  call test_fixture_init(fx, "mlr_bodner", [character(len=60) :: 'MIXEDLAYER_RESTRAT = True', &
      'RESTRAT_SCHEME = BODNER23', 'MLE%CR = 0.1', 'MLE%BODNER_NSTAR = 0.07', 'MLE%BODNER_MSTAR = 0.4', &
      'MLE%BLD_GROWING_TFILTER = 100.0', 'MLE%BLD_DECAYING_TFILTER = 200.0', 'MLE%MLD_GROWING_TFILTER = 300.0', &
      'MLE%MLD_DECAYING_TFILTER = 400.0', 'MLE%MIN_WSTAR2 = 1.0e-10', 'MLE%WAVE_ENHANCED_USTAR = True', &
      'MLE%TAIL_DH = 0.05', 'MLE_USE_PBL_MLD = True'])
  call init_restrat(fx, CS, restart_CS, used)
  call check(error, used, .true., more="the module is used")
  call check(error, CS%use_Bodner, .true., more="RESTRAT_SCHEME = BODNER23 selects Bodner")
  call check_real(error, CS%Cr, 0.1, more="MLE%CR", thr=0.0)
  call check_real(error, CS%nstar, 0.07, more="MLE%BODNER_NSTAR", thr=0.0)
  call check_real(error, CS%mstar, 0.4, more="MLE%BODNER_MSTAR", thr=0.0)
  call check_real(error, CS%BLD_growing_Tfilt * fx%US%T_to_s, 100.0, more="MLE%BLD_GROWING_TFILTER [s]", &
                  thr=1.0e-12, rel=.true.)
  call check_real(error, CS%BLD_decaying_Tfilt * fx%US%T_to_s, 200.0, more="MLE%BLD_DECAYING_TFILTER [s]", &
                  thr=1.0e-12, rel=.true.)
  call check_real(error, CS%MLD_growing_Tfilt * fx%US%T_to_s, 300.0, more="MLE%MLD_GROWING_TFILTER [s]", &
                  thr=1.0e-12, rel=.true.)
  call check_real(error, CS%MLD_decaying_Tfilt * fx%US%T_to_s, 400.0, more="MLE%MLD_DECAYING_TFILTER [s]", &
                  thr=1.0e-12, rel=.true.)
  call check_real(error, CS%min_wstar2 * (fx%US%Z_to_m * fx%US%s_to_T)**2, 1.0e-10, more="MLE%MIN_WSTAR2 [m2 s-2]", &
                  thr=1.0e-12, rel=.true.)
  call check(error, CS%wave_enhanced_ustar, .true., more="MLE%WAVE_ENHANCED_USTAR")
  call check_real(error, CS%MLE_tail_dh, 0.05, more="MLE%TAIL_DH", thr=0.0)
  call check(error, CS%MLE_use_PBL_MLD, .true., more="MLE_USE_PBL_MLD")
  call check(error, CS%Bodner_detect_MLD, .false., more="default BODNER_DETECT_MLD")
  call check(error, allocated(CS%Cr_space), .true., more="the spatially varying Cr is allocated")
  if (allocated(CS%Cr_space)) call check_real(error, CS%Cr_space(fx%G%isc,fx%G%jsc), 0.1, &
                                              more="the spatially varying Cr is set to CR", thr=0.0)
  call check(error, allocated(CS%MLD_filtered) .and. allocated(CS%MLD_filtered_slow) .and. &
                    allocated(CS%wpup_filtered), .true., more="Bodner registers its three filtered fields")
  call restart_end(restart_CS)
  call test_fixture_end(fx)

  call test_fixture_init(fx, "mlr_bodner2", [character(len=60) :: 'MIXEDLAYER_RESTRAT = True', &
      'RESTRAT_SCHEME = BODNER23', 'MLE%CR = 0.1', 'BODNER_DETECT_MLD = True', 'MLE_DENSITY_DIFF = 0.04', &
      'MLE_MLD_STRETCH = 0.9'])
  call init_restrat(fx, CS, restart_CS, used)
  call check(error, CS%Bodner_detect_MLD, .true., more="BODNER_DETECT_MLD")
  call check(error, CS%MLE_use_PBL_MLD, .false., more="no PBL mixed layer depth with BODNER_DETECT_MLD")
  call check_real(error, CS%MLE_density_diff * fx%US%R_to_kg_m3, 0.04, more="Bodner MLE_DENSITY_DIFF [kg m-3]", &
                  thr=1.0e-12, rel=.true.)
  call check_real(error, CS%MLE_MLD_stretch, 0.9, more="Bodner MLE_MLD_STRETCH", thr=0.0)
  call restart_end(restart_CS)
  call test_fixture_end(fx)
end subroutine test_init_bodner

!> Check the Zhang parameters, the registration of its filtered fields and the restart status of the running means
subroutine test_init_zhang(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(mixedlayer_restrat_CS), target :: CS
  type(MOM_restart_CS), pointer :: restart_CS
  logical :: used
  character(len=60), allocatable :: lines(:)

  lines = [ character(len=60) :: 'MIXEDLAYER_RESTRAT = True', 'RESTRAT_SCHEME = ZHANG23', &
      'ZHANG23%C_Z = 0.5', 'ZHANG23%B_Z = 3.0', 'ZHANG23%F_MIN = 2.0e-5', 'ZHANG23%MIN_OCEAN_DEPTH = 80.0', &
      'ZHANG23%MLD_DECAY_TIME = 3600.0', 'ZHANG23%MSR_DECAY_TIME = 7200.0', 'MLE_USE_PBL_MLD = False', &
      'MLE_DENSITY_DIFF = 0.02', 'MLE_MLD_STRETCH = 1.1' ]
  call test_fixture_init(fx, "mlr_zhang", lines)
  call init_restrat(fx, CS, restart_CS, used)
  call check(error, used, .true., more="the module is used")
  call check(error, CS%use_Zhang23, .true., more="RESTRAT_SCHEME = ZHANG23 selects Zhang")
  call check_real(error, CS%C_z, 0.5, more="ZHANG23%C_Z", thr=0.0)
  call check_real(error, CS%B_z * fx%US%T_to_s / fx%US%L_to_m, 3.0, more="ZHANG23%B_Z [s m-1]", &
                  thr=1.0e-12, rel=.true.)
  call check_real(error, CS%Zhang23_f_min * fx%US%s_to_T, 2.0e-5, more="ZHANG23%F_MIN [s-1]", &
                  thr=1.0e-12, rel=.true.)
  call check_real(error, CS%Zhang23_min_depth * fx%US%Z_to_m, 80.0, more="ZHANG23%MIN_OCEAN_DEPTH [m]", &
                  thr=1.0e-12, rel=.true.)
  call check_real(error, CS%Zhang23_MLD_decay_time * fx%US%T_to_s, 3600.0, more="ZHANG23%MLD_DECAY_TIME [s]", &
                  thr=1.0e-12, rel=.true.)
  call check_real(error, CS%Zhang23_MSR_decay_time * fx%US%T_to_s, 7200.0, more="ZHANG23%MSR_DECAY_TIME [s]", &
                  thr=1.0e-12, rel=.true.)
  call check_real(error, CS%MLE_density_diff * fx%US%R_to_kg_m3, 0.02, more="Zhang MLE_DENSITY_DIFF [kg m-3]", &
                  thr=1.0e-12, rel=.true.)
  call check_real(error, CS%MLE_MLD_stretch, 1.1, more="Zhang MLE_MLD_STRETCH", thr=0.0)
  call check(error, allocated(CS%MLD_filtered) .and. allocated(CS%MSR_filtered), .true., &
             more="the Zhang running means are registered")
  call check(error, allocated(CS%MLD_filtered_slow) .or. allocated(CS%wpup_filtered), .false., &
             more="no Bodner or slow fields are registered for Zhang")
  call check(error, CS%Zhang23_MLD_filt_set .or. CS%Zhang23_MSR_filt_set, .false., &
             more="the running means are not set when they have not been read from a restart")
  call restart_end(restart_CS)
  call test_fixture_end(fx)

  ! When the running means have been read from a restart file they are not reset by the first call.
  call test_fixture_init(fx, "mlr_zhang2", lines)
  call register_only(fx, CS, restart_CS)
  call set_initialized(CS%MLD_filtered, "Zhang23_MLD_filtered", restart_CS)
  used = mixedlayer_restrat_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS, restart_CS)
  call check(error, CS%Zhang23_MLD_filt_set, .true., more="a restart-initialized MLD running mean is flagged as set")
  call check(error, CS%Zhang23_MSR_filt_set, .false., more="the other running mean is not flagged")
  call restart_end(restart_CS)
  call test_fixture_end(fx)

  call test_fixture_init(fx, "mlr_zhang3", [character(len=60) :: 'MIXEDLAYER_RESTRAT = True', &
      'RESTRAT_SCHEME = ZHANG23', 'ZHANG23%C_Z = 0.5', 'MLE_USE_PBL_MLD = True'])
  call init_restrat(fx, CS, restart_CS, used)
  call check(error, allocated(CS%MLD_filtered) .or. allocated(CS%MSR_filtered), .false., &
             more="no running means are registered without decay times")
  call check_real(error, CS%B_z * fx%US%T_to_s / fx%US%L_to_m, 4.0, more="default ZHANG23%B_Z [s m-1]", &
                  thr=1.0e-12, rel=.true.)
  call check_real(error, CS%Zhang23_min_depth * fx%US%Z_to_m, 50.0, more="default ZHANG23%MIN_OCEAN_DEPTH [m]", &
                  thr=1.0e-12, rel=.true.)
  call restart_end(restart_CS)
  call test_fixture_end(fx)
end subroutine test_init_zhang

!> Check that the Bodner and Zhang schemes are turned off when the model has a bulk mixed layer
subroutine test_init_nkml(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(mixedlayer_restrat_CS), target :: CS
  type(MOM_restart_CS), pointer :: restart_CS
  logical :: used
  integer :: nkml_orig ! The original number of mixed layers

  nkml_orig = -1
  call test_fixture_init(fx, "mlr_nkml", [character(len=60) :: 'MIXEDLAYER_RESTRAT = True', &
      'RESTRAT_SCHEME = BODNER23', 'MLE%CR = 0.1', 'MLE_USE_PBL_MLD = True', 'FOX_KEMPER_ML_RESTRAT_COEF = 0.7'])
  nkml_orig = fx%GV%nkml
  fx%GV%nkml = 2
  call init_restrat(fx, CS, restart_CS, used)
  fx%GV%nkml = nkml_orig
  call check(error, used, .true., more="the module is used with a bulk mixed layer")
  call check(error, CS%use_Bodner, .false., more="Bodner is turned off by a bulk mixed layer")
  call check(error, allocated(CS%wpup_filtered), .false., more="no Bodner fields are registered for a bulk mixed layer")
  call check_real(error, CS%ml_restrat_coef, 0.7, more="the Fox-Kemper coefficient is still read", thr=0.0)
  call restart_end(restart_CS)
  call test_fixture_end(fx)
end subroutine test_init_nkml

!> Check which restart fields are allocated for the different options
subroutine test_register_restarts(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(mixedlayer_restrat_CS), target :: CS
  type(MOM_restart_CS), pointer :: restart_CS

  ! Fox-Kemper with only the fast filter has only the filtered MLD.
  call test_fixture_init(fx, "mlr_reg1", [character(len=60) :: 'MIXEDLAYER_RESTRAT = True', &
                                            'MLE_MLD_DECAY_TIME = 3600.0'])
  call register_only(fx, CS, restart_CS)
  call check(error, allocated(CS%MLD_filtered), .true., more="a fast MLD filter registers MLD_filtered")
  call check(error, allocated(CS%MLD_filtered_slow) .or. allocated(CS%wpup_filtered) .or. allocated(CS%MSR_filtered), &
             .false., more="a fast MLD filter registers nothing else")
  if (allocated(CS%MLD_filtered)) then
    call check(error, lbound(CS%MLD_filtered, 1), fx%G%isd, more="MLD_filtered has the data domain lower i bound")
    call check(error, ubound(CS%MLD_filtered, 2), fx%G%jed, more="MLD_filtered has the data domain upper j bound")
  endif
  call restart_end(restart_CS)
  call test_fixture_end(fx)

  ! Only the slow filter also registers the fast filter's field.
  call test_fixture_init(fx, "mlr_reg2", [character(len=60) :: 'MIXEDLAYER_RESTRAT = True', &
                                            'MLE_MLD_DECAY_TIME2 = 3600.0'])
  call register_only(fx, CS, restart_CS)
  call check(error, allocated(CS%MLD_filtered) .and. allocated(CS%MLD_filtered_slow), .true., &
             more="a slow MLD filter registers both filtered MLDs")
  call restart_end(restart_CS)
  call test_fixture_end(fx)

  ! A bulk mixed layer does not use the Bodner fields.
  call test_fixture_init(fx, "mlr_reg3", [character(len=60) :: 'MIXEDLAYER_RESTRAT = True', &
                                            'RESTRAT_SCHEME = BODNER23'])
  fx%GV%nkml = 2
  call register_only(fx, CS, restart_CS)
  fx%GV%nkml = 0
  call check(error, allocated(CS%MLD_filtered) .or. allocated(CS%wpup_filtered), .false., &
             more="a bulk mixed layer registers no Bodner fields")
  call restart_end(restart_CS)
  call test_fixture_end(fx)

  ! A model without the parameterization registers nothing.
  call test_fixture_init(fx, "mlr_reg4", [character(len=60) :: 'MIXEDLAYER_RESTRAT = False', &
                                            'MLE_MLD_DECAY_TIME = 3600.0'])
  call register_only(fx, CS, restart_CS)
  call check(error, allocated(CS%MLD_filtered), .false., more="no fields are registered when not used")
  call restart_end(restart_CS)
  call test_fixture_end(fx)
end subroutine test_register_restarts

!> Register the restart fields without initializing the module
subroutine register_only(fx, CS, restart_CS)
  type(test_fixture_type),     intent(inout) :: fx !< The model setup, with the parameters of the test
  type(mixedlayer_restrat_CS), intent(out)   :: CS !< The control structure
  type(MOM_restart_CS),        pointer       :: restart_CS !< The restart control structure, allocated here

  nullify(restart_CS) ; call restart_init(fx%PF, restart_CS)
  call mixedlayer_restrat_register_restarts(fx%G%HI, fx%GV, fx%US, fx%PF, CS, restart_CS)
end subroutine register_only

! ----------------------------------------------------------------------------------------------------------------
!  Helper functions
! ----------------------------------------------------------------------------------------------------------------

!> Check the detection of the mixed layer depth from a density difference
subroutine test_detect_mld(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(mixedlayer_restrat_CS), target :: CS
  type(MOM_restart_CS), pointer :: restart_CS
  type(mle_state), target :: st
  real, allocatable :: mld(:,:) ! The detected mixed layer depth [H ~> m or kg m-2]
  logical :: used
  integer :: i, j

  call test_fixture_init(fx, "mlr_detect", [character(len=60) :: base_lines, 'MLE_USE_PBL_MLD = False', &
                                              'MLE_DENSITY_DIFF = 0.03', 'MLE_MLD_STRETCH = 1.0'])
  call init_restrat(fx, CS, restart_CS, used)
  call set_up_state(fx, st, 2, 1.0, 40.0)
  allocate(mld(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=-1.0)
  call detect_mld(st%h, st%tv, mld, fx%G, fx%GV, CS)
  ! The density difference from the surface is 0 at the center of layer 2 (30 m) and 1 kg m-3 at the center of layer 3
  ! (50 m), so the 0.03 kg m-3 threshold is crossed 3% of the way between them, at 30 + 0.03*20 = 30.6 m.
  call check_real(error, mld(fx%G%isc,fx%G%jsc) * fx%GV%H_to_m, 30.6, more="MLD from the density jump [m]", &
                  thr=rel_tol, rel=.true.)
  call check_real(error, mld(fx%G%iec,fx%G%jec) * fx%GV%H_to_m, 30.6, more="MLD from the density jump, other column", &
                  thr=rel_tol, rel=.true.)
  call check_real(error, mld(fx%G%isc-1,fx%G%jsc-1) * fx%GV%H_to_m, 30.6, more="MLD in the halo", &
                  thr=rel_tol, rel=.true.)

  ! The stretch factor multiplies the MLD that has been found.
  CS%MLE_MLD_stretch = 2.0
  call detect_mld(st%h, st%tv, mld, fx%G, fx%GV, CS)
  call check_real(error, mld(fx%G%isc,fx%G%jsc) * fx%GV%H_to_m, 61.2, more="MLD with a stretch of 2 [m]", &
                  thr=rel_tol, rel=.true.)
  CS%MLE_MLD_stretch = 1.0

  ! When the density never exceeds the threshold the mixed layer is taken to reach the center of the bottom layer.
  do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    st%T(i,j,3:5) = st%T(i,j,1)
  enddo ; enddo
  call detect_mld(st%h, st%tv, mld, fx%G, fx%GV, CS)
  call check_real(error, mld(fx%G%isc,fx%G%jsc) * fx%GV%H_to_m, 90.0, more="MLD of a uniform column [m]", &
                  thr=rel_tol, rel=.true.)
  call restart_end(restart_CS)
  call test_fixture_end(fx)
end subroutine test_detect_mld

!> Check the limits of the growth time of the restratification
subroutine test_growth_time(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: f, h, u, vk, coef, m, tau ! The Coriolis parameter [s-1], boundary layer thickness [m], friction
                                    ! velocity [m s-1], von Karman constant, coefficient [nondim], mixing rate [s-1]
                                    ! and timescale [s]
  real :: Kv, Kv_eff ! A laminar viscosity [m2 s-1] and an effective viscosity [m2 s-1]

  f = 1.0e-4 ; h = 40.0 ; u = 0.01 ; vk = 0.41 ; coef = 2.0
  ! Without a laminar viscosity the timescale is the Fox-Kemper expression in terms of the momentum mixing rate.
  m = (9.8696*vk) * u**2 / (f*h**2 + 4.0*h*u)
  tau = coef * 0.0625 * (f + 2.0*m) / (f**2 + m**2)
  call check_real(error, growth_time(u, h, f, vk, 0.0, coef), tau, more="growth_time without viscosity", &
                  thr=1.0e-12, rel=.true.)
  ! The timescale is proportional to the coefficient.
  call check_real(error, growth_time(u, h, f, vk, 0.0, 3.0*coef), 3.0*tau, &
                  more="growth_time scales with the coefficient", &
                  thr=1.0e-12, rel=.true.)
  ! With no turbulence and no laminar viscosity the mixing rate vanishes and the timescale is coef / (16 f).
  call check_real(error, growth_time(0.0, h, f, vk, 0.0, coef), coef/(16.0*f), more="growth_time with no mixing", &
                  thr=1.0e-12, rel=.true.)
  ! A negligible laminar viscosity does not change the answer.
  call check_real(error, growth_time(u, h, f, vk, 1.0e-30, coef), tau, more="growth_time with a tiny viscosity", &
                  thr=rel_tol, rel=.true.)
  ! A laminar viscosity that dominates sets the mixing rate pi**2 Kv / h**2, much greater than f, so that the
  ! timescale is coef / (8 m).
  Kv = 1.0e3
  m = 9.8696*Kv / h**2
  call check_real(error, growth_time(u, h, f, vk, Kv, coef), coef / (8.0*m), &
                  more="growth_time with a large viscosity", &
                  thr=1.0e-2, rel=.true.)
  ! Without rotation the timescale is coef h**2 / (8 Kv_eff) with Kv_eff = pi**2 (Kv + vonKar h u / 4).
  Kv = 1.0e-2
  Kv_eff = 9.8696 * (Kv + 0.25*vk*h*u)
  call check_real(error, growth_time(u, h, 0.0, vk, Kv, coef), coef*h**2 / (8.0*Kv_eff), &
                  more="growth_time without rotation", thr=1.0e-12, rel=.true.)
end subroutine test_growth_time

! ----------------------------------------------------------------------------------------------------------------
!  Fox-Kemper et al. in general coordinates
! ----------------------------------------------------------------------------------------------------------------

!> Check that there is no restratification without horizontal density gradients
subroutine test_om4_uniform(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(mixedlayer_restrat_CS), target :: CS
  type(MOM_restart_CS), pointer :: restart_CS
  type(mle_state), target :: st
  real, allocatable :: h0(:,:,:) ! The thicknesses before the call [H ~> m or kg m-2]
  logical :: used

  call test_fixture_init(fx, "mlr_om4_uniform", [character(len=60) :: base_lines, &
      'MLE_USE_PBL_MLD = True', &
                                                  'FOX_KEMPER_ML_RESTRAT_COEF = 0.01'])
  call init_restrat(fx, CS, restart_CS, used)
  call set_up_state(fx, st, 2, 0.0, 40.0)
  allocate(h0, mold=st%h) ; h0(:,:,:) = st%h(:,:,:)
  call run_restrat(fx, st, CS, dt_s)
  call check_real(error, maxval(abs(st%uhtr)), 0.0, more="no zonal transport with uniform density", thr=0.0)
  call check_real(error, maxval(abs(st%vhtr)), 0.0, more="no meridional transport with uniform density", thr=0.0)
  call check_real(error, maxval(abs(st%h - h0)), 0.0, more="no thickness change with uniform density", thr=0.0)
  call restart_end(restart_CS)
  call test_fixture_end(fx)
end subroutine test_om4_uniform

!> Check the transports of a mixed layer that is two layers thick, where the stream function is simply plus and minus
!! its amplitude in the two layers, with the amplitude given by the Fox-Kemper expression.
subroutine test_om4_two_layer(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(mixedlayer_restrat_CS), target :: CS
  type(MOM_restart_CS), pointer :: restart_CS
  type(mle_state), target :: st
  real, allocatable :: h0(:,:,:) ! The thicknesses before the call [H ~> m or kg m-2]
  real :: psi, flux1, flux2 ! The expected stream function amplitude and the transports in the top two layers [m3 s-1]
  real :: dh_exp ! The expected change in thickness [m]
  integer :: i, j
  logical :: used

  call test_fixture_init(fx, "mlr_om4_two", [character(len=60) :: base_lines, &
      'MLE_USE_PBL_MLD = True', 'FOX_KEMPER_ML_RESTRAT_COEF = 0.01'])
  call init_restrat(fx, CS, restart_CS, used)
  call set_up_state(fx, st, 2, 1.0, 40.0)
  allocate(h0, mold=st%h) ; h0(:,:,:) = st%h(:,:,:)
  call run_restrat(fx, st, CS, dt_s)

  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc-1,fx%G%iec
    psi = fk_psi(fx, CS, 1, i, j, coef_fk, 40.0, ustar_m_s, st%rho(i,j,1), st%rho(i+1,j,1))
    ! With two equal layers in the mixed layer, mu(0) = 0, mu(-1/2) = 1 and mu(-1) = 0, so the upper layer has
    ! transport -psi, the lower layer +psi, and the layers below the mixed layer have none.
    flux1 = mks_flux(fx, st%uhtr(i,j,1)) ; flux2 = mks_flux(fx, st%uhtr(i,j,2))
    call check_real(error, flux1, -psi, more="upper mixed layer transport is minus the stream function", &
                    thr=rel_tol, rel=.true.)
    call check_real(error, flux2, psi, more="lower mixed layer transport is plus the stream function", &
                    thr=rel_tol, rel=.true.)
    call check(error, flux1 * rho_diff(st, 1, i, j) > 0.0, .true., &
               more="light water moves over dense water, toward the dense side in the top layer")
    call check_real(error, maxval(abs(st%uhtr(i,j,3:5))), 0.0, more="no transport below the mixed layer", thr=0.0)
    call check_real(error, flux1 + flux2, 0.0, more="no net transport in a column", &
                    thr=rel_tol*max(abs(flux1), 1.0e-30))
  enddo ; enddo
  call check_real(error, maxval(abs(st%vhtr)), 0.0, more="no meridional transport without meridional gradients", &
                  thr=0.0)

  ! The thickness changes are the convergence of the transports, are equal and opposite in the two layers,
  ! and do not change the thickness below the mixed layer.
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    dh_exp = -dt_s * fx%G%IareaT(i,j) * fx%US%m_to_L**2 * (mks_flux(fx, st%uhtr(i,j,1)) - &
                                                           mks_flux(fx, st%uhtr(i-1,j,1)))
    call check_real(error, (st%h(i,j,1) - h0(i,j,1)) * fx%GV%H_to_m, dh_exp, more="upper layer thickness tendency", &
                    thr=1.0e-8, rel=.true.)
    call check_real(error, (st%h(i,j,1) - h0(i,j,1)) + (st%h(i,j,2) - h0(i,j,2)), 0.0, &
                    more="thickness is only exchanged between the mixed layer sublayers", &
                    thr=1.0e-10*abs(st%h(i,j,1) - h0(i,j,1)))
    call check_real(error, maxval(abs(st%h(i,j,3:5) - h0(i,j,3:5))), 0.0, &
                    more="no thickness change below the mixed layer", thr=0.0)
  enddo ; enddo
  call restart_end(restart_CS)
  call test_fixture_end(fx)
end subroutine test_om4_two_layer

!> The density difference across the face to the east or north of i,j in the top layer [kg m-3]
real function rho_diff(st, dir, i, j)
  type(mle_state), intent(in) :: st  !< The state
  integer,         intent(in) :: dir !< 1 for the zonal face east of i,j, 2 for the meridional face north
  integer,         intent(in) :: i   !< The i-index of the face
  integer,         intent(in) :: j   !< The j-index of the face

  if (dir == 1) then
    rho_diff = st%rho(i+1,j,1) - st%rho(i,j,1)
  else
    rho_diff = st%rho(i,j+1,1) - st%rho(i,j,1)
  endif
end function rho_diff

!> Check that the transports scale linearly with the coefficient, and with the square of the mixed layer depth
!! when the timescale does not depend on the depth.
subroutine test_om4_scaling(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(mixedlayer_restrat_CS), target :: CS
  type(MOM_restart_CS), pointer :: restart_CS
  type(mle_state), target :: st1, st2
  real :: a40(5), a80(5) ! The shape of the transports for a mixed layer of 40 m and 80 m [nondim]
  real :: f1, f2 ! The transports in the top layer [m3 s-1]
  integer :: i, j
  logical :: used

  ! Doubling the coefficient doubles the transports.
  call test_fixture_init(fx, "mlr_om4_coef1", [character(len=60) :: base_lines, &
      'MLE_USE_PBL_MLD = True', 'FOX_KEMPER_ML_RESTRAT_COEF = 0.01'])
  call init_restrat(fx, CS, restart_CS, used)
  call set_up_state(fx, st1, 4, 1.0, 80.0)
  call run_restrat(fx, st1, CS, dt_s)
  call restart_end(restart_CS) ; call test_fixture_end(fx)
  call test_fixture_init(fx, "mlr_om4_coef2", [character(len=60) :: base_lines, &
      'MLE_USE_PBL_MLD = True', 'FOX_KEMPER_ML_RESTRAT_COEF = 0.02'])
  call init_restrat(fx, CS, restart_CS, used)
  call set_up_state(fx, st2, 4, 1.0, 80.0)
  call run_restrat(fx, st2, CS, dt_s)
  i = fx%G%isc + 1 ; j = fx%G%jsc
  call check_real(error, mks_flux(fx, st2%uhtr(i,j,2)), 2.0 * mks_flux(fx, st1%uhtr(i,j,2)), &
                  more="transport is proportional to FOX_KEMPER_ML_RESTRAT_COEF", thr=1.0e-12, rel=.true.)
  call check(error, abs(mks_flux(fx, st1%uhtr(i,j,2))) > 0.0, .true., more="there is a transport to compare")
  call restart_end(restart_CS) ; call test_fixture_end(fx)

  ! With no friction velocity the growth timescale is coef / (16 f), which does not depend on the depth, so the
  ! stream function varies as the square of the depth of a mixed layer of uniform density.  The mixed layers of 40 m
  ! and 80 m have 2 and 4 layers, which give top layer transports of -psi and psi * (mu(0) - mu(-1/4)), respectively.
  call test_fixture_init(fx, "mlr_om4_depth", [character(len=60) :: base_lines, &
      'MLE_USE_PBL_MLD = True', 'FOX_KEMPER_ML_RESTRAT_COEF = 0.01'])
  call init_restrat(fx, CS, restart_CS, used)
  call set_up_state(fx, st1, 4, 1.0, 40.0)
  call set_up_state(fx, st2, 4, 1.0, 80.0)
  st1%ustar(:,:) = 0.0 ; st2%ustar(:,:) = 0.0
  call run_restrat(fx, st1, CS, dt_s) ; call run_restrat(fx, st2, CS, dt_s)
  call layer_shape(5, layer_m, 40.0, 0.0, a40) ; call layer_shape(5, layer_m, 80.0, 0.0, a80)
  f1 = mks_flux(fx, st1%uhtr(i,j,1)) / a40(1) ; f2 = mks_flux(fx, st2%uhtr(i,j,1)) / a80(1)
  call check_real(error, f2, 4.0 * f1, more="the stream function varies as the square of the MLD", &
                  thr=rel_tol, rel=.true.)
  ! The stream function itself is coef dy/dx h**2 (db/dx) / (16 f).
  call check_real(error, f2, fk_psi(fx, CS, 1, i, j, coef_fk, 80.0, 0.0, st2%rho(i,j,1), st2%rho(i+1,j,1)), &
                  more="the stream function with no friction velocity", thr=rel_tol, rel=.true.)
  call check_real(error, mks_flux(fx, st2%uhtr(i,j,1)) / mks_flux(fx, st2%uhtr(i,j,4)), a80(1) / a80(4), &
                  more="the vertical structure of the transport for a four-layer mixed layer", thr=rel_tol, rel=.true.)
  call restart_end(restart_CS) ; call test_fixture_end(fx)
end subroutine test_om4_scaling

!> Check the transports when the mixed layer depth is detected from the density
subroutine test_om4_detected(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(mixedlayer_restrat_CS), target :: CS
  type(MOM_restart_CS), pointer :: restart_CS
  type(mle_state), target :: st
  real :: a(5), psi, flux ! The shape of the transport [nondim], the stream function and a transport [m3 s-1]
  integer :: i, j, k
  logical :: used

  call test_fixture_init(fx, "mlr_om4_detect", [character(len=60) :: base_lines, 'MLE_USE_PBL_MLD = False', &
      'MLE_DENSITY_DIFF = 0.03', 'MLE_TAIL_DH = 0.0', 'FOX_KEMPER_ML_RESTRAT_COEF = 0.01'])
  call init_restrat(fx, CS, restart_CS, used)
  call set_up_state(fx, st, 2, 1.0, 40.0)
  call run_restrat(fx, st, CS, dt_s)
  i = fx%G%isc + 1 ; j = fx%G%jsc
  ! The mixed layer is 30.6 m thick (see test_detect_mld), so the transport profile is mu(0) - mu(-20/30.6) in the top
  ! layer and what remains of the profile in the second layer, and zero below.
  psi = fk_psi(fx, CS, 1, i, j, coef_fk, 30.6, ustar_m_s, st%rho(i,j,1), st%rho(i+1,j,1))
  call layer_shape(5, layer_m, 30.6, 0.0, a)
  do k=1,5
    flux = mks_flux(fx, st%uhtr(i,j,k))
    call check_real(error, flux, a(k) * psi, more="transport profile of a detected mixed layer", &
                    thr=1.0e-8*abs(psi), rel=.false.)
  enddo
  call check_real(error, maxval(abs(st%uhtr(i,j,3:5))), 0.0, more="no transport below a detected mixed layer", thr=0.0)
  call check_real(error, sum(st%uhtr(i,j,:)), 0.0, more="no net transport in a column with a detected mixed layer", &
                  thr=1.0e-10*maxval(abs(st%uhtr(i,j,:))))
  call restart_end(restart_CS) ; call test_fixture_end(fx)
end subroutine test_om4_detected

!> Check that the transports are limited to the volume that is available in the layers upstream
subroutine test_om4_cfl(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(mixedlayer_restrat_CS), target :: CS
  type(MOM_restart_CS), pointer :: restart_CS
  type(mle_state), target :: st
  real :: avail ! The volume available in the upper layer, divided by the time step [m3 s-1]
  real :: flux1, flux2, sgn ! The transports of the upper two layers [m3 s-1] and the expected sign [nondim]
  real, parameter :: dt_cfl = 1.0e6 ! A long time step, so that the limit is reached [s]
  integer :: i, j, n
  logical :: used

  call test_fixture_init(fx, "mlr_om4_cfl", [character(len=60) :: base_lines, &
      'MLE_USE_PBL_MLD = True', 'FOX_KEMPER_ML_RESTRAT_COEF = 100.0'])
  call init_restrat(fx, CS, restart_CS, used)
  call set_up_state(fx, st, 2, 1.0, 40.0)
  call run_restrat(fx, st, CS, dt_cfl)
  i = fx%G%isc + 1 ; j = fx%G%jsc
  ! The stream function is limited so that a layer gives no more than a quarter of its volume in a time step.  The
  ! dense side is to the east, so the upper layer (with transport -psi, which is positive) takes water from the west.
  avail = 0.25 * (fx%G%areaT(i,j) * fx%US%L_to_m**2) * (layer_m - fx%GV%Angstrom_H*fx%GV%H_to_m) / dt_cfl
  call check_real(error, mks_flux(fx, st%uhtr(i,j,1), dt_cfl), avail, &
                  more="the transport is limited by the available volume", thr=rel_tol, rel=.true.)
  call check_real(error, mks_flux(fx, st%uhtr(i,j,2), dt_cfl), -avail, &
                  more="the limited transport keeps its vertical structure", &
                  thr=rel_tol, rel=.true.)
  call check(error, minval(st%h) > 0.0, .true., more="thicknesses stay positive with a very strong gradient")
  call restart_end(restart_CS) ; call test_fixture_end(fx)

  ! A second application, for the slowly varying MLD, is limited so that the two together do not exceed what is
  ! available, so the transports are the same as with the first alone.
  call test_fixture_init(fx, "mlr_om4_cfl2", [character(len=60) :: base_lines, &
      'MLE_USE_PBL_MLD = True', 'FOX_KEMPER_ML_RESTRAT_COEF = 100.0', 'FOX_KEMPER_ML_RESTRAT_COEF2 = 100.0', &
      'MLE_MLD_DECAY_TIME2 = 1000.0'])
  call init_restrat(fx, CS, restart_CS, used)
  call set_up_state(fx, st, 2, 1.0, 40.0)
  call run_restrat(fx, st, CS, dt_cfl)
  call check_real(error, mks_flux(fx, st%uhtr(i,j,1), dt_cfl), avail, &
                  more="two applications together are limited by the available volume", &
                  thr=rel_tol, rel=.true.)
  call check_real(error, mks_flux(fx, st%uhtr(i,j,2), dt_cfl), -avail, &
                  more="two applications together keep the vertical structure", thr=rel_tol, rel=.true.)
  call check(error, minval(st%h) > 0.0, .true., more="thicknesses stay positive with two strong applications")
  call restart_end(restart_CS) ; call test_fixture_end(fx)

  ! The same limits apply when the dense side is to the west, and across meridional faces to the south and north, where
  ! the transport of the upper layer is toward the dense side.
  do n=1,3
    call test_fixture_init(fx, "mlr_om4_cfl3", [character(len=60) :: base_lines, &
        'MLE_USE_PBL_MLD = True', 'FOX_KEMPER_ML_RESTRAT_COEF = 100.0', 'FOX_KEMPER_ML_RESTRAT_COEF2 = 100.0', &
        'MLE_MLD_DECAY_TIME2 = 1000.0'])
    call init_restrat(fx, CS, restart_CS, used)
    call set_up_state(fx, st, 2, merge(-1.0, 1.0, n /= 2), 40.0, merid=(n > 1))
    call run_restrat(fx, st, CS, dt_cfl)
    if (n == 1) then
      flux1 = mks_flux(fx, st%uhtr(i,j,1), dt_cfl) ; flux2 = mks_flux(fx, st%uhtr(i,j,2), dt_cfl)
    else
      flux1 = mks_flux(fx, st%vhtr(i,j,1), dt_cfl) ; flux2 = mks_flux(fx, st%vhtr(i,j,2), dt_cfl)
    endif
    ! The sign of the upper layer transport is that of the density difference across the face.
    sgn = merge(-1.0, 1.0, n == 1) ; if (n == 3) sgn = -1.0
    call check_real(error, flux1, sgn * avail, more="two limited applications, upper layer, case "//to_string(n), &
                    thr=rel_tol, rel=.true.)
    call check_real(error, flux2, -sgn * avail, more="two limited applications, lower layer, case "//to_string(n), &
                    thr=rel_tol, rel=.true.)
    call check(error, minval(st%h) > 0.0, .true., more="thicknesses stay positive, case "//to_string(n))
    call restart_end(restart_CS) ; call test_fixture_end(fx)
  enddo
end subroutine test_om4_cfl

!> Check the upscaling of the buoyancy gradients with a frontal length scale
subroutine test_om4_front_length(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(mixedlayer_restrat_CS), target :: CS
  type(MOM_restart_CS), pointer :: restart_CS
  type(mle_state), target :: st0, st1
  real :: fac ! The upscaling factor of the transports [nondim]
  integer :: i, j
  integer :: cal_save ! The calendar type before the test
  real, allocatable :: fl_data(:,:,:,:) ! The front length written to the file [m]
  logical :: used

  call test_fixture_init(fx, "mlr_om4_fl0", [character(len=60) :: base_lines, &
      'MLE_USE_PBL_MLD = True', 'FOX_KEMPER_ML_RESTRAT_COEF = 0.01'])
  call init_restrat(fx, CS, restart_CS, used)
  call set_up_state(fx, st0, 2, 1.0, 40.0)
  call run_restrat(fx, st0, CS, dt_s)
  call restart_end(restart_CS) ; call test_fixture_end(fx)

  call test_fixture_init(fx, "mlr_om4_fl1", [character(len=60) :: base_lines, &
      'MLE_USE_PBL_MLD = True', 'FOX_KEMPER_ML_RESTRAT_COEF = 0.01', &
                                               'MLE_FRONT_LENGTH = 10000.0'])
  call init_restrat(fx, CS, restart_CS, used)
  call set_up_state(fx, st1, 2, 1.0, 40.0)
  allocate(st1%VarMix%Rd_dx_h(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.5)
  call run_restrat(fx, st1, CS, dt_s)
  i = fx%G%isc + 1 ; j = fx%G%jsc
  ! The factor is min(ds, Ld) / Lf, with ds = sqrt((dx**2 + dy**2)/2) and Ld/ds = Rd_dx = 1/2 so that it is
  ! (ds / 10 km) * 0.5.
  fac = (sqrt(0.5*(fx%G%dxCu(i,j)**2 + fx%G%dyCu(i,j)**2)) * fx%US%L_to_m / 1.0e4) * 0.5
  call check_real(error, fac, 5.0, more="the expected upscaling factor for 100 km cells", thr=rel_tol, rel=.true.)
  call check_real(error, mks_flux(fx, st1%uhtr(i,j,1)), fac * mks_flux(fx, st0%uhtr(i,j,1)), &
                  more="MLE_FRONT_LENGTH upscales the transport by the resolution function", thr=rel_tol, rel=.true.)
  call restart_end(restart_CS) ; call test_fixture_end(fx)

  ! A front length that is read from a file is used in place of the constant one, and the length at a face is the
  ! average of the two cells.
  call remove_files([ character(len=40) :: "MOM_mlr_driver_tests_fl.nc" ])
  cal_save = get_calendar_type()
  call set_calendar_type(GREGORIAN)
  call test_fixture_init(fx, "mlr_om4_flf", [character(len=60) :: base_lines, &
      'MLE_USE_PBL_MLD = True', 'FOX_KEMPER_ML_RESTRAT_COEF = 0.01', 'MLE_FRONT_LENGTH = 0.0', &
      'MLE_FRONT_LENGTH_FROM_FILE = True', 'MLE_FL_FILE = MOM_mlr_driver_tests_fl.nc', 'FL_VARNAME = fl'])
  allocate(fl_data(fx%G%iec-fx%G%isc+1, fx%G%jec-fx%G%jsc+1, 1, 1))
  do i=1,size(fl_data, 1) ; fl_data(i,:,1,1) = 1.0e4 * real(i) ; enddo
  call write_lonlatz_file("MOM_mlr_driver_tests_fl.nc", [(real(i), i=1,size(fl_data, 1))], &
                          [(real(j), j=1,size(fl_data, 2))], [0.0], [character(len=8) :: "fl"], fl_data, -1.0e34, &
                          with_time=.true.)
  call init_restrat(fx, CS, restart_CS, used)
  call set_up_state(fx, st1, 2, 1.0, 40.0)
  allocate(st1%VarMix%Rd_dx_h(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.5)
  call run_restrat(fx, st1, CS, dt_s)
  ! The front length is 1e4 m at i = isc and 2e4 m at isc+1, so the face between them has min(ds, Ld) / Lf with
  ! Lf = 1.5e4 m.
  i = fx%G%isc ; j = fx%G%jsc
  fac = (sqrt(0.5*(fx%G%dxCu(i,j)**2 + fx%G%dyCu(i,j)**2)) * fx%US%L_to_m / 1.5e4) * 0.5
  call check_real(error, mks_flux(fx, st1%uhtr(i,j,1)), fac * mks_flux(fx, st0%uhtr(i,j,1)), &
                  more="MLE_FRONT_LENGTH_FROM_FILE upscales with the front length of the file", &
                  thr=rel_tol, rel=.true.)
  call restart_end(restart_CS) ; call test_fixture_end(fx)
  call set_calendar_type(cal_save)
  call remove_files([ character(len=40) :: "MOM_mlr_driver_tests_fl.nc" ])
end subroutine test_om4_front_length

!> Check the options that select the formulation of the growth timescale
subroutine test_om4_growth_time(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(mixedlayer_restrat_CS), target :: CS
  type(MOM_restart_CS), pointer :: restart_CS
  type(mle_state), target :: st0, st1, st2
  real :: tau, psi_ratio ! A growth timescale [s] and the ratio of the timescales with and without viscosity [nondim]
  integer :: i, j
  logical :: used

  call test_fixture_init(fx, "mlr_om4_gt0", [character(len=60) :: base_lines, &
      'MLE_USE_PBL_MLD = True', 'FOX_KEMPER_ML_RESTRAT_COEF = 0.01'])
  call init_restrat(fx, CS, restart_CS, used)
  call set_up_state(fx, st0, 2, 1.0, 40.0)
  call run_restrat(fx, st0, CS, dt_s)
  call restart_end(restart_CS) ; call test_fixture_end(fx)

  ! A late answer date uses growth_time(), which only differs from the original expression by roundoff.
  call test_fixture_init(fx, "mlr_om4_gt1", [character(len=60) :: base_lines, &
      'MLE_USE_PBL_MLD = True', 'FOX_KEMPER_ML_RESTRAT_COEF = 0.01', &
                                               'MLE%ML_RESTRAT_ANSWER_DATE = 20270101'])
  call init_restrat(fx, CS, restart_CS, used)
  call set_up_state(fx, st1, 2, 1.0, 40.0)
  call run_restrat(fx, st1, CS, dt_s)
  i = fx%G%isc + 1 ; j = fx%G%jsc
  call check_real(error, mks_flux(fx, st1%uhtr(i,j,1)), mks_flux(fx, st0%uhtr(i,j,1)), &
                  more="growth_time() agrees with the original timescale", thr=rel_tol, rel=.true.)
  call restart_end(restart_CS) ; call test_fixture_end(fx)

  ! A laminar viscosity speeds up the growth of the instability, so reduces the timescale, as growth_time() says.
  call test_fixture_init(fx, "mlr_om4_gt2", [character(len=60) :: base_lines, &
      'MLE_USE_PBL_MLD = True', 'FOX_KEMPER_ML_RESTRAT_COEF = 0.01', &
                                               'KV_RESTRAT = 0.5'])
  call init_restrat(fx, CS, restart_CS, used)
  call set_up_state(fx, st2, 2, 1.0, 40.0)
  call run_restrat(fx, st2, CS, dt_s)
  tau = growth_time(ustar_m_s * (fx%US%m_to_Z * fx%GV%Z_to_H * fx%US%T_to_s), 40.0 * fx%GV%m_to_H, &
                    0.5*(abs(fx%G%CoriolisBu(i,j-1)) + abs(fx%G%CoriolisBu(i,j))), CS%vonKar, CS%Kv_restrat, &
                    coef_fk) * fx%US%T_to_s
  psi_ratio = mks_flux(fx, st2%uhtr(i,j,1)) / mks_flux(fx, st0%uhtr(i,j,1))
  call check_real(error, psi_ratio, tau / (fk_timescale(fx, CS, i, j, 40.0, ustar_m_s)), &
                  more="the timescale with KV_RESTRAT is the one from growth_time()", thr=rel_tol, rel=.true.)
  call check(error, psi_ratio < 1.0, .true., more="a laminar viscosity shortens the timescale")
  call restart_end(restart_CS) ; call test_fixture_end(fx)
end subroutine test_om4_growth_time

!> The growth timescale of the Fox-Kemper scheme without a laminar viscosity [s], for the unit coefficient
real function fk_timescale(fx, CS, I, j, hvel, ustar)
  type(test_fixture_type),     intent(in) :: fx    !< The model setup
  type(mixedlayer_restrat_CS), intent(in) :: CS    !< The control structure
  integer,                     intent(in) :: I     !< The i-index of the face
  integer,                     intent(in) :: j     !< The j-index of the face
  real,                        intent(in) :: hvel  !< The thickness of the mixed layer [m]
  real,                        intent(in) :: ustar !< The friction velocity [m s-1]
  ! Local variables
  real :: absf, mixrate ! The Coriolis parameter and the momentum mixing rate [s-1]

  absf = 0.5*(abs(fx%G%CoriolisBu(I,j-1)) + abs(fx%G%CoriolisBu(I,j))) * fx%US%s_to_T
  mixrate = (CS%vonKar * 9.8696) * ustar**2 / (absf*hvel**2 + 4.0*hvel*ustar)
  fk_timescale = coef_fk * 0.0625 * (absf + 2.0*mixrate) / (absf**2 + mixrate**2)
end function fk_timescale

!> Check the running-mean filters on the mixed layer depth
subroutine test_om4_filters(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(mixedlayer_restrat_CS), target :: CS
  type(MOM_restart_CS), pointer :: restart_CS
  type(mle_state), target :: st, st_ref
  real :: aFac, bFac ! The weights of the old running mean and of the new value [nondim]
  real :: tau ! The decay time of the filter [s]
  integer :: i, j
  logical :: used

  tau = 86400.0
  call test_fixture_init(fx, "mlr_om4_filt", [character(len=60) :: base_lines, &
      'MLE_USE_PBL_MLD = True', 'FOX_KEMPER_ML_RESTRAT_COEF = 0.01', &
      'FOX_KEMPER_ML_RESTRAT_COEF2 = 0.01', 'MLE_MLD_DECAY_TIME = 86400.0', 'MLE_MLD_DECAY_TIME2 = 864000.0'])
  call init_restrat(fx, CS, restart_CS, used)
  call set_up_state(fx, st, 4, 1.0, 80.0)
  i = fx%G%isc + 1 ; j = fx%G%jsc
  call run_restrat(fx, st, CS, dt_s)
  ! The running means start from zero, but a deeper MLD resets them instantly, so both are the 80 m MLD.
  call check_real(error, CS%MLD_filtered(i,j) * fx%GV%H_to_m, 80.0, &
                  more="a deepening MLD resets the filtered MLD [m]", &
                  thr=1.0e-12, rel=.true.)
  call check_real(error, CS%MLD_filtered_slow(i,j) * fx%GV%H_to_m, 80.0, &
                  more="a deepening MLD resets the slow filtered MLD [m]", thr=1.0e-12, rel=.true.)

  ! With both applications at the same MLD and both coefficients equal, the transports are those of the sum.
  call set_up_state(fx, st_ref, 4, 1.0, 80.0)
  CS%ml_restrat_coef = 2.0*coef_fk ; CS%ml_restrat_coef2 = 0.0
  CS%MLE_MLD_decay_time = 0.0 ; CS%MLE_MLD_decay_time2 = 0.0
  call run_restrat(fx, st_ref, CS, dt_s)
  call check_real(error, mks_flux(fx, st%uhtr(i,j,1)), mks_flux(fx, st_ref%uhtr(i,j,1)), &
                  more="two applications with equal MLD and coefficients equal one with twice the coefficient", &
                  thr=rel_tol, rel=.true.)

  ! A shallower MLD is followed by the running mean with the decay time.
  CS%MLE_MLD_decay_time = tau * fx%US%s_to_T ; CS%MLE_MLD_decay_time2 = 10.0*tau * fx%US%s_to_T
  st%h_MLD(:,:) = 40.0 * fx%GV%m_to_H
  st%h(:,:,:) = layer_m * fx%GV%m_to_H
  call run_restrat(fx, st, CS, dt_s)
  aFac = tau / (dt_s + tau) ; bFac = dt_s / (dt_s + tau)
  call check_real(error, CS%MLD_filtered(i,j) * fx%GV%H_to_m, bFac*40.0 + aFac*80.0, &
                  more="the filtered MLD follows the running mean when the MLD shoals [m]", thr=1.0e-12, rel=.true.)
  aFac = 10.0*tau / (dt_s + 10.0*tau) ; bFac = dt_s / (dt_s + 10.0*tau)
  call check_real(error, CS%MLD_filtered_slow(i,j) * fx%GV%H_to_m, &
                  bFac*(CS%MLD_filtered(i,j) * fx%GV%H_to_m) + aFac*80.0, &
                  more="the slow filtered MLD follows the running mean of the filtered MLD [m]", &
                  thr=1.0e-12, rel=.true.)
  call restart_end(restart_CS) ; call test_fixture_end(fx)
end subroutine test_om4_filters

! ----------------------------------------------------------------------------------------------------------------
!  Bulk mixed layer
! ----------------------------------------------------------------------------------------------------------------

!> Check the restratification of a two-layer bulk mixed layer, and that the dispatcher selects it
subroutine test_bml(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(mixedlayer_restrat_CS), target :: CS
  type(MOM_restart_CS), pointer :: restart_CS
  type(mle_state), target :: st
  real :: psi ! The expected stream function amplitude [m3 s-1]
  integer :: i, j
  logical :: used

  call test_fixture_init(fx, "mlr_bml", [character(len=60) :: base_lines, &
      'MLE_USE_PBL_MLD = True', 'FOX_KEMPER_ML_RESTRAT_COEF = 0.01'])
  fx%GV%nkml = 2
  call init_restrat(fx, CS, restart_CS, used)
  call set_up_state(fx, st, 2, 1.0, 40.0)
  call run_restrat(fx, st, CS, dt_s)
  fx%GV%nkml = 0
  i = fx%G%isc + 1 ; j = fx%G%jsc
  ! The mixed layer is 40 m thick; with a(k) = (hx2 / (htot_w+htot_e)) (2 - 4 (z_top + hx2/2) / (htot_w+htot_e)) the
  ! two layers have 0.5 and -0.5 of the amplitude uDml.  The bulk mixed layer code uses the density with the
  ! opposite sign to the general code, so that uDml is -psi and the upper layer moves toward the dense side.
  psi = fk_psi(fx, CS, 1, i, j, coef_fk, 40.0, ustar_m_s, st%rho(i,j,1), st%rho(i+1,j,1))
  call check_real(error, mks_flux(fx, st%uhtr(i,j,1)), -0.5 * psi, &
                  more="upper layer transport of the bulk mixed layer", thr=rel_tol, rel=.true.)
  call check_real(error, mks_flux(fx, st%uhtr(i,j,2)), 0.5 * psi, &
                  more="lower layer transport of the bulk mixed layer", thr=rel_tol, rel=.true.)
  call check_real(error, maxval(abs(st%uhtr(i,j,3:5))), 0.0, more="no transport below the bulk mixed layer", thr=0.0)
  call check(error, mks_flux(fx, st%uhtr(i,j,1)) * rho_diff(st, 1, i, j) > 0.0, .true., &
             more="the upper layer moves toward the dense side")
  call check_real(error, maxval(abs(st%vhtr)), 0.0, more="no meridional bulk mixed layer transport", thr=0.0)
  call restart_end(restart_CS) ; call test_fixture_end(fx)

  ! Without a restratification coefficient the routine returns without doing anything.
  call test_fixture_init(fx, "mlr_bml0", base_lines)
  fx%GV%nkml = 2
  call init_restrat(fx, CS, restart_CS, used)
  call set_up_state(fx, st, 2, 1.0, 40.0)
  call run_restrat(fx, st, CS, dt_s)
  fx%GV%nkml = 0
  call check_real(error, maxval(abs(st%uhtr)), 0.0, more="no bulk mixed layer transport with a zero coefficient", &
                  thr=0.0)
  call restart_end(restart_CS) ; call test_fixture_end(fx)

  ! With uniform density there is nothing to do, and with a late answer date the growth timescale function gives the
  ! same transports as the original expression, to roundoff.
  call test_fixture_init(fx, "mlr_bml_uni", [character(len=60) :: base_lines, &
      'MLE_USE_PBL_MLD = True', 'FOX_KEMPER_ML_RESTRAT_COEF = 0.01'])
  fx%GV%nkml = 2
  call init_restrat(fx, CS, restart_CS, used)
  call set_up_state(fx, st, 2, 0.0, 40.0)
  call run_restrat(fx, st, CS, dt_s)
  fx%GV%nkml = 0
  call check_real(error, maxval(abs(st%uhtr)), 0.0, more="no bulk mixed layer transport with uniform density", &
                  thr=0.0)
  call restart_end(restart_CS) ; call test_fixture_end(fx)

  call test_fixture_init(fx, "mlr_bml_gt", [character(len=60) :: base_lines, &
      'MLE_USE_PBL_MLD = True', 'FOX_KEMPER_ML_RESTRAT_COEF = 0.01', 'MLE%ML_RESTRAT_ANSWER_DATE = 20270101'])
  fx%GV%nkml = 2
  call init_restrat(fx, CS, restart_CS, used)
  call set_up_state(fx, st, 2, 1.0, 40.0)
  call run_restrat(fx, st, CS, dt_s)
  fx%GV%nkml = 0
  call check_real(error, mks_flux(fx, st%uhtr(i,j,1)), -0.5 * psi, &
                  more="bulk mixed layer transport with growth_time()", thr=rel_tol, rel=.true.)
  call restart_end(restart_CS) ; call test_fixture_end(fx)
end subroutine test_bml

! ----------------------------------------------------------------------------------------------------------------
!  Bodner et al.
! ----------------------------------------------------------------------------------------------------------------

!> The MKS stream function amplitude of the Bodner et al. scheme at a face, in terms of the mixed layer
!! depth, the friction velocity and the surface buoyancy flux, from psi = Cr ds dy f h (H**2) (db/dx) / w'u', where
!! w'u' = max((mstar u*^3 + nstar w*^3)^(2/3), min_wstar2) and w*^3 = max(0, -B0) BLD.  The momentum flux is divided
!! by the factor wp_fac, which is 1 unless the model is not Boussinesq and has the specific volume.
real function bodner_psi(fx, CS, dir, I, j, hbig, hsmall, ustar, bflux, bld, rho_a, rho_b, enhance, wp_fac, cr)
  type(test_fixture_type),     intent(in) :: fx     !< The model setup
  type(mixedlayer_restrat_CS), intent(in) :: CS     !< The control structure
  integer,                     intent(in) :: dir    !< 1 for a zonal face and 2 for a meridional face
  integer,                     intent(in) :: I      !< The i-index of the face
  integer,                     intent(in) :: j      !< The j-index of the face
  real,                        intent(in) :: hbig   !< The mixed layer depth [m]
  real,                        intent(in) :: hsmall !< The boundary layer depth in thickness units [m]
  real,                        intent(in) :: ustar  !< The friction velocity [m s-1]
  real,                        intent(in) :: bflux  !< The surface buoyancy flux [m2 s-3]
  real,                        intent(in) :: bld    !< The boundary layer depth used for the convective velocity [m]
  real,                        intent(in) :: rho_a  !< The mixed layer density at the lower index side [kg m-3]
  real,                        intent(in) :: rho_b  !< The mixed layer density at the higher index side [kg m-3]
  real,                        intent(in) :: enhance !< The factor by which the friction velocity is enhanced
                                                    !! by waves [nondim]
  real,              optional, intent(in) :: wp_fac !< A factor that divides the momentum flux [nondim]
  real,              optional, intent(in) :: cr     !< The efficiency coefficient at the face, by default CS%Cr [nondim]
  ! Local variables
  real :: absf, wpup, grd_b, ds ! The Coriolis parameter [s-1], momentum flux [m2 s-2], buoyancy gradient [s-2]
                                ! and combination of grid spacings [m2]
  real :: Cr_f ! The efficiency coefficient at the face [nondim]

  absf = absf_face(fx, dir, i, j)
  wpup = max((CS%mstar * (enhance*ustar)**3 + CS%nstar * (max(0.0, -bflux) * bld))**(2.0/3.0), &
             CS%min_wstar2 * (fx%US%Z_to_m * fx%US%s_to_T)**2)
  if (present(wp_fac)) wpup = wpup * wp_fac
  if (dir == 1) then
    grd_b = dbuoy(fx, rho_a, rho_b) * (fx%G%IdxCu(I,j) * fx%US%m_to_L)
    ds = sqrt(0.5*(fx%G%dxCu(I,j)**2 + fx%G%dyCu(I,j)**2)) * fx%G%dyCu(I,j) * fx%US%L_to_m**2
  else
    grd_b = dbuoy(fx, rho_a, rho_b) * (fx%G%IdyCv(I,j) * fx%US%m_to_L)
    ds = sqrt(0.5*(fx%G%dxCv(I,j)**2 + fx%G%dyCv(I,j)**2)) * fx%G%dxCv(I,j) * fx%US%L_to_m**2
  endif
  Cr_f = CS%Cr ; if (present(cr)) Cr_f = cr
  bodner_psi = (((Cr_f * ds) * (absf * hsmall)) * (hbig**2 * grd_b)) / wpup
end function bodner_psi

!> Check the Bodner et al. stream function against its formula
subroutine test_bodner(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(mixedlayer_restrat_CS), target :: CS
  type(MOM_restart_CS), pointer :: restart_CS
  type(mle_state), target :: st, st_c
  real :: psi, psi_c, a(5) ! The stream function amplitudes without and with convection [m3 s-1] and the shape [nondim]
  real :: B0 ! The surface buoyancy flux [m2 s-3]
  integer :: i, j, k
  logical :: used

  B0 = -1.0e-7
  call test_fixture_init(fx, "mlr_bodner_run", [character(len=60) :: base_lines, &
      'MLE_USE_PBL_MLD = True', 'RESTRAT_SCHEME = BODNER23', &
                                                  'MLE%CR = 0.1'])
  call init_restrat(fx, CS, restart_CS, used)
  call set_up_state(fx, st, 2, 0.1, 40.0)
  allocate(st%bflux(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.0)
  call run_restrat(fx, st, CS, dt_s)
  i = fx%G%isc + 1 ; j = fx%G%jsc
  ! With no surface buoyancy flux the momentum flux is mstar**(2/3) u*^2.
  psi = bodner_psi(fx, CS, 1, i, j, 40.0, 40.0, ustar_m_s, 0.0, 40.0, st%rho(i,j,1), st%rho(i+1,j,1), 1.0)
  call layer_shape(5, layer_m, 40.0, 0.0, a)
  do k=1,5
    call check_real(error, mks_flux(fx, st%uhtr(i,j,k)), a(k) * psi, &
                    more="Bodner transport profile", thr=1.0e-8*abs(psi))
  enddo
  call check(error, abs(psi) > 0.0, .true., more="the Bodner stream function is not zero")
  call check(error, mks_flux(fx, st%uhtr(i,j,1)) * rho_diff(st, 1, i, j) > 0.0, .true., &
             more="the Bodner upper layer moves toward the dense side")
  call check_real(error, sum(st%uhtr(i,j,:)), 0.0, more="Bodner has no net transport in a column", &
                  thr=1.0e-10*maxval(abs(st%uhtr(i,j,:))))
  call check_real(error, CS%MLD_filtered(i,j) * fx%GV%H_to_m, 40.0, more="the Bodner BLD running mean [m]", &
                  thr=1.0e-12, rel=.true.)
  call check_real(error, CS%MLD_filtered_slow(i,j) * fx%GV%H_to_m, 40.0, more="the Bodner MLD running mean [m]", &
                  thr=1.0e-12, rel=.true.)
  call check_real(error, CS%wpup_filtered(i,j) * (fx%US%L_to_m * fx%GV%H_to_m * fx%US%s_to_T**2), &
                  (CS%mstar * ustar_m_s**3)**(2.0/3.0), more="the Bodner momentum flux running mean [m2 s-2]", &
                  thr=rel_tol, rel=.true.)
  call restart_end(restart_CS) ; call test_fixture_end(fx)

  ! A convective surface buoyancy flux increases the momentum flux and so reduces the stream function.
  call test_fixture_init(fx, "mlr_bodner_conv", [character(len=60) :: base_lines, &
      'MLE_USE_PBL_MLD = True', 'RESTRAT_SCHEME = BODNER23', &
                                                   'MLE%CR = 0.1'])
  call init_restrat(fx, CS, restart_CS, used)
  call set_up_state(fx, st_c, 2, 0.1, 40.0)
  allocate(st_c%bflux(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=B0*fx%US%m_to_Z**2*fx%US%T_to_s**3)
  call run_restrat(fx, st_c, CS, dt_s)
  psi_c = bodner_psi(fx, CS, 1, i, j, 40.0, 40.0, ustar_m_s, B0, 40.0, st_c%rho(i,j,1), st_c%rho(i+1,j,1), 1.0)
  call check_real(error, mks_flux(fx, st_c%uhtr(i,j,1)), a(1) * psi_c, &
                  more="Bodner transport with a convective buoyancy flux", thr=1.0e-8*abs(psi_c))
  call check(error, abs(psi_c) < abs(psi), .true., more="convection reduces the Bodner stream function")
  call restart_end(restart_CS) ; call test_fixture_end(fx)

  ! An answer date before 2024-02 uses the rescaling of the fractional power that agrees to roundoff.
  call test_fixture_init(fx, "mlr_bodner_old", [character(len=60) :: base_lines, &
      'MLE_USE_PBL_MLD = True', 'RESTRAT_SCHEME = BODNER23', &
                                                  'MLE%CR = 0.1', 'MLE%ML_RESTRAT_ANSWER_DATE = 20230101'])
  call init_restrat(fx, CS, restart_CS, used)
  call set_up_state(fx, st, 2, 0.1, 40.0)
  allocate(st%bflux(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=B0*fx%US%m_to_Z**2*fx%US%T_to_s**3)
  call run_restrat(fx, st, CS, dt_s)
  call check_real(error, mks_flux(fx, st%uhtr(i,j,1)), mks_flux(fx, st_c%uhtr(i,j,1)), &
                  more="the old answer date agrees with the new one to roundoff", thr=rel_tol, rel=.true.)
  call restart_end(restart_CS) ; call test_fixture_end(fx)
end subroutine test_bodner

!> Check the running means of the Bodner et al. boundary layer depth and mixed layer depth, which use the time scale
!! for growth when the signal is deeper than the mean and the time scale for decay when it is shallower.
subroutine test_bodner_filters(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(mixedlayer_restrat_CS), target :: CS
  type(MOM_restart_CS), pointer :: restart_CS
  type(mle_state), target :: st
  real :: a1, b1, a2, b2, little_h, big_H ! Weights of the old running mean and new value for the two filters [nondim]
                                          ! and the expected boundary layer and mixed layer depths [m]
  integer :: i, j
  logical :: used

  call test_fixture_init(fx, "mlr_bodner_filt", [character(len=60) :: base_lines, &
      'MLE_USE_PBL_MLD = True', 'RESTRAT_SCHEME = BODNER23', 'MLE%CR = 0.1', 'MLE%BLD_DECAYING_TFILTER = 3600.0', &
      'MLE%MLD_DECAYING_TFILTER = 36000.0'])
  call init_restrat(fx, CS, restart_CS, used)
  call set_up_state(fx, st, 4, 0.1, 80.0)
  allocate(st%bflux(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.0)
  call run_restrat(fx, st, CS, dt_s)
  i = fx%G%isc + 1 ; j = fx%G%jsc
  call check_real(error, CS%MLD_filtered(i,j) * fx%GV%H_to_m, 80.0, &
                  more="a deepening BLD resets its running mean instantly [m]", thr=1.0e-12, rel=.true.)
  call check_real(error, CS%MLD_filtered_slow(i,j) * fx%GV%H_to_m, 80.0, &
                  more="a deepening MLD resets its running mean instantly [m]", thr=1.0e-12, rel=.true.)
  ! A shallower BLD is averaged with the decay time scales.
  st%h_MLD(:,:) = 40.0 * fx%GV%m_to_H
  call run_restrat(fx, st, CS, dt_s)
  a1 = 3600.0 / (dt_s + 3600.0) ; b1 = dt_s / (dt_s + 3600.0)
  little_h = a1*80.0 + b1*40.0
  a2 = 36000.0 / (dt_s + 36000.0) ; b2 = dt_s / (dt_s + 36000.0)
  big_H = a2*80.0 + b2*little_h
  call check_real(error, CS%MLD_filtered(i,j) * fx%GV%H_to_m, little_h, &
                  more="a shoaling BLD follows the decay time scale [m]", thr=1.0e-9, rel=.true.)
  call check_real(error, CS%MLD_filtered_slow(i,j) * fx%GV%H_to_m, big_H, &
                  more="a shoaling MLD follows the decay time scale [m]", thr=1.0e-9, rel=.true.)
  call restart_end(restart_CS) ; call test_fixture_end(fx)
end subroutine test_bodner_filters

!> Check the Bodner et al. scheme with a detected mixed layer depth and with wave enhancement of the friction velocity
subroutine test_bodner_options(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(mixedlayer_restrat_CS), target :: CS
  type(MOM_restart_CS), pointer :: restart_CS
  type(mle_state), target :: st, st_w, st_l
  real :: psi, E_eq, E_l ! The expected stream function [m3 s-1] and the wave enhancement factors [nondim]
  real :: a(5) ! The shape of the transport [nondim]
  integer :: i, j
  logical :: used

  ! The mixed layer depth that sets the stream function is detected from the density, as 30.6 m.
  call test_fixture_init(fx, "mlr_bodner_det", [character(len=60) :: base_lines, 'RESTRAT_SCHEME = BODNER23', &
      'MLE%CR = 0.1', 'MLE_USE_PBL_MLD = False', 'BODNER_DETECT_MLD = True', 'MLE_DENSITY_DIFF = 0.03'])
  call init_restrat(fx, CS, restart_CS, used)
  call set_up_state(fx, st, 2, 0.1, 40.0)
  allocate(st%bflux(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.0)
  call run_restrat(fx, st, CS, dt_s)
  i = fx%G%isc + 1 ; j = fx%G%jsc
  psi = bodner_psi(fx, CS, 1, i, j, 30.6, 40.0, ustar_m_s, 0.0, 40.0, st%rho(i,j,1), st%rho(i+1,j,1), 1.0)
  call layer_shape(5, layer_m, 30.6, 0.0, a)
  call check_real(error, mks_flux(fx, st%uhtr(i,j,1)), a(1) * psi, more="Bodner with a detected mixed layer depth", &
                  thr=1.0e-8*abs(psi))
  call check_real(error, CS%MLD_filtered_slow(i,j) * fx%GV%H_to_m, 30.6, more="the detected MLD is the big H [m]", &
                  thr=rel_tol, rel=.true.)
  call restart_end(restart_CS) ; call test_fixture_end(fx)

  ! With the wave enhancement the friction velocity is increased by sqrt(1 + 0.104 La**-2 + 0.00118 La**-4), with
  ! La**-2 = 11 for equilibrium waves when no Langmuir number is given.
  call test_fixture_init(fx, "mlr_bodner_wave", [character(len=60) :: base_lines, &
      'MLE_USE_PBL_MLD = True', 'RESTRAT_SCHEME = BODNER23', &
      'MLE%CR = 0.1', 'MLE%WAVE_ENHANCED_USTAR = True'])
  call init_restrat(fx, CS, restart_CS, used)
  call set_up_state(fx, st_w, 2, 0.1, 40.0)
  allocate(st_w%bflux(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.0)
  call run_restrat(fx, st_w, CS, dt_s)
  E_eq = sqrt(1.0 + 11.0*0.104 + 11.0**2*0.00118)
  psi = bodner_psi(fx, CS, 1, i, j, 40.0, 40.0, ustar_m_s, 0.0, 40.0, st_w%rho(i,j,1), st_w%rho(i+1,j,1), E_eq)
  call layer_shape(5, layer_m, 40.0, 0.0, a)
  call check_real(error, mks_flux(fx, st_w%uhtr(i,j,1)), a(1) * psi, more="Bodner with equilibrium wave enhancement", &
                  thr=1.0e-8*abs(psi))
  call restart_end(restart_CS) ; call test_fixture_end(fx)

  ! A Langmuir number that is given is used in place of the equilibrium value.
  call test_fixture_init(fx, "mlr_bodner_lam", [character(len=60) :: base_lines, &
      'MLE_USE_PBL_MLD = True', 'RESTRAT_SCHEME = BODNER23', &
      'MLE%CR = 0.1', 'MLE%WAVE_ENHANCED_USTAR = True'])
  call init_restrat(fx, CS, restart_CS, used)
  call set_up_state(fx, st_l, 2, 0.1, 40.0)
  allocate(st_l%bflux(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.0)
  allocate(st_l%Lam2(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=4.0)
  call run_restrat(fx, st_l, CS, dt_s)
  E_l = sqrt(1.0 + 4.0*0.104 + 4.0**2*0.00118)
  psi = bodner_psi(fx, CS, 1, i, j, 40.0, 40.0, ustar_m_s, 0.0, 40.0, st_l%rho(i,j,1), st_l%rho(i+1,j,1), E_l)
  call check_real(error, mks_flux(fx, st_l%uhtr(i,j,1)), a(1) * psi, more="Bodner with a given Langmuir number", &
                  thr=1.0e-8*abs(psi))
  call check(error, abs(mks_flux(fx, st_l%uhtr(i,j,1))) > abs(mks_flux(fx, st_w%uhtr(i,j,1))), .true., &
             more="weaker wave enhancement gives a stronger stream function")
  call restart_end(restart_CS) ; call test_fixture_end(fx)
end subroutine test_bodner_options

! ----------------------------------------------------------------------------------------------------------------
!  Zhang et al.
! ----------------------------------------------------------------------------------------------------------------

!> The MKS stream function amplitude of the Zhang et al. scheme at a face, from psi = C B ds (MSR/f)**2 (db/dx) h**2 dy,
!! where the mixed layer depth h is that at the face, and the Coriolis parameter is limited below by f_min.
real function zhang_psi(fx, dir, I, j, msr, cz, bz, fmin, hmld, rho_a, rho_b)
  type(test_fixture_type), intent(in) :: fx    !< The model setup
  integer,                 intent(in) :: dir   !< 1 for a zonal face and 2 for a meridional face
  integer,                 intent(in) :: I     !< The i-index of the face
  integer,                 intent(in) :: j     !< The j-index of the face
  real,                    intent(in) :: msr   !< The magnitude of the mixed-layer averaged strain rate [s-1]
  real,                    intent(in) :: cz    !< The efficiency coefficient C_Z [nondim]
  real,                    intent(in) :: bz    !< The tunable parameter B_Z [s m-1]
  real,                    intent(in) :: fmin  !< The lower bound on the Coriolis parameter [s-1]
  real,                    intent(in) :: hmld  !< The mixed layer depth at the face [m]
  real,                    intent(in) :: rho_a !< The mixed layer density at the lower index side [kg m-3]
  real,                    intent(in) :: rho_b !< The mixed layer density at the higher index side [kg m-3]
  ! Local variables
  real :: absf, grd_b, ds, len ! The Coriolis parameter [s-1], buoyancy gradient [s-2], grid scale [m] and
                               ! length of the face [m]

  absf = max(absf_face(fx, dir, i, j), fmin)
  if (dir == 1) then
    grd_b = dbuoy(fx, rho_a, rho_b) * (fx%G%IdxCu(I,j) * fx%US%m_to_L)
    ds = sqrt(0.5*(fx%G%dxCu(I,j)**2 + fx%G%dyCu(I,j)**2)) * fx%US%L_to_m
    len = fx%G%dyCu(I,j) * fx%US%L_to_m
  else
    grd_b = dbuoy(fx, rho_a, rho_b) * (fx%G%IdyCv(I,j) * fx%US%m_to_L)
    ds = sqrt(0.5*(fx%G%dxCv(I,j)**2 + fx%G%dyCv(I,j)**2)) * fx%US%L_to_m
    len = fx%G%dxCv(I,j) * fx%US%L_to_m
  endif
  zhang_psi = ((cz * bz) * ds) * (msr/absf)**2 * grd_b * hmld**2 * len
end function zhang_psi

!> The changes in the structure function xi across each of the five 20 m layers of a column that is 100 m deep, for a
!! mixed layer depth scale that is scale, as the model does it, with the structure function switched off below the
!! layer above the deepest one.
subroutine zhang_dxi(scale, dxi)
  real, intent(in)  :: scale  !< The depth scale of the structure function, the smaller of the mixed layer depth and
                              !! 0.4 times the depth of the column [m]
  real, intent(out) :: dxi(5) !< The change in xi across each layer, upper minus lower [nondim]
  real :: z_h ! The depth of the top of the layer divided by the scale [nondim]
  integer :: k

  z_h = 0.0
  do k=1,5
    dxi(k) = xi(z_h, k >= 5) - xi(z_h - layer_m/scale, k >= 4)
    z_h = z_h - layer_m/scale
  enddo
end subroutine zhang_dxi

!> Set a zonal velocity with a uniform strain rate du/dx = alpha, or a meridional velocity with dv/dy = alpha.
subroutine set_strain(fx, st, alpha, dir)
  type(test_fixture_type), intent(in)    :: fx    !< The model setup
  type(mle_state),         intent(inout) :: st    !< The state
  real,                    intent(in)    :: alpha !< The rate of strain [s-1]
  integer,                 intent(in)    :: dir   !< 1 to set u, 2 to set v
  integer :: i, j, k

  do k=1,fx%GV%ke
    if (dir == 1) then
      do j=fx%G%jsd,fx%G%jed ; do i=fx%G%IsdB,fx%G%IedB
        st%u(i,j,k) = (alpha * real(i) * (fx%G%dxCu(i,j) * fx%US%L_to_m)) * fx%US%m_s_to_L_T
      enddo ; enddo
    else
      do j=fx%G%JsdB,fx%G%JedB ; do i=fx%G%isd,fx%G%ied
        st%v(i,j,k) = (alpha * real(j) * (fx%G%dyCv(i,j) * fx%US%L_to_m)) * fx%US%m_s_to_L_T
      enddo ; enddo
    endif
  enddo
end subroutine set_strain

!> Check the Zhang et al. stream function, driven by a uniform strain rate
subroutine test_zhang(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(mixedlayer_restrat_CS), target :: CS
  type(MOM_restart_CS), pointer :: restart_CS
  type(mle_state), target :: st, st0
  real :: alpha, psi, dxi(5) ! The strain rate [s-1], stream function [m3 s-1], and the structure function changes
  integer :: i, j, k
  logical :: used

  alpha = 1.0e-5
  call test_fixture_init(fx, "mlr_zhang_run", [character(len=60) :: base_lines, &
      'MLE_USE_PBL_MLD = True', 'RESTRAT_SCHEME = ZHANG23', &
      'ZHANG23%C_Z = 1.0', 'ZHANG23%B_Z = 4.0'])
  call init_restrat(fx, CS, restart_CS, used)
  call set_up_state(fx, st, 2, 1.0, 40.0)
  call set_up_state(fx, st0, 2, 1.0, 40.0)
  ! The zonal velocity increases linearly with i, so du/dx = alpha everywhere and the shear strain is zero.
  call set_strain(fx, st, alpha, 1)
  call run_restrat(fx, st, CS, dt_s)
  call run_restrat(fx, st0, CS, dt_s)
  i = fx%G%isc + 1 ; j = fx%G%jsc
  ! With no flow there is no strain and so no restratification.
  call check_real(error, maxval(abs(st0%uhtr)), 0.0, more="no Zhang transport without strain", thr=0.0)
  ! The stream function is C B (MSR/f)**2 ds (db/dx) h**2 dy, with MSR = |du/dx - dv/dy| = alpha.
  psi = zhang_psi(fx, 1, i, j, alpha, 1.0, 4.0, 1.27e-5, 40.0, st%rho(i,j,1), st%rho(i+1,j,1))
  ! The mixed layer of 40 m in a column of 100 m has a structure scale of 40 m (limited to 0.4 of the depth), so that
  ! xi(z) has gone to zero at 2.5 scale depths, the bottom of the column.  The structure function is switched
  ! off (reach_bottom) below the layer above the deepest one, so layer k starts with the switch for k >= 5 and
  ! ends with it for k >= 4, as in the model (kb = 5).
  call zhang_dxi(40.0, dxi)
  call check(error, abs(psi) > 0.0, .true., more="the Zhang stream function is not zero")
  do k=1,5
    call check_real(error, mks_flux(fx, st%uhtr(i,j,k)), dxi(k) * psi, more="Zhang transport profile", &
                    thr=1.0e-8*abs(psi))
  enddo
  call check_real(error, sum(st%uhtr(i,j,:)), 0.0, more="Zhang has no net transport in a column", &
                  thr=1.0e-10*maxval(abs(st%uhtr(i,j,:))))
  call check(error, mks_flux(fx, st%uhtr(i,j,1)) * rho_diff(st, 1, i, j) > 0.0, .true., &
             more="the Zhang upper layer moves toward the dense side")
  call check_real(error, maxval(abs(st%vhtr)), 0.0, more="no meridional Zhang transport", thr=0.0)
  call restart_end(restart_CS) ; call test_fixture_end(fx)

  ! A mixed layer of 60 m is limited to 0.4 of the column depth, 40 m, for the structure function, but not for the
  ! stream function amplitude.
  call test_fixture_init(fx, "mlr_zhang_deep", [character(len=60) :: base_lines, &
      'MLE_USE_PBL_MLD = True', 'RESTRAT_SCHEME = ZHANG23', 'ZHANG23%C_Z = 1.0'])
  call init_restrat(fx, CS, restart_CS, used)
  call set_up_state(fx, st, 3, 1.0, 60.0)
  call set_strain(fx, st, alpha, 1)
  call run_restrat(fx, st, CS, dt_s)
  psi = zhang_psi(fx, 1, i, j, alpha, 1.0, 4.0, 1.27e-5, 60.0, st%rho(i,j,1), st%rho(i+1,j,1))
  call check_real(error, mks_flux(fx, st%uhtr(i,j,1)), dxi(1) * psi, more="Zhang transport with a deep mixed layer", &
                  thr=1.0e-8*abs(psi))
  call restart_end(restart_CS) ; call test_fixture_end(fx)

  ! A detected mixed layer depth of 30.6 m sets the amplitude and the structure scale.
  call test_fixture_init(fx, "mlr_zhang_det", [character(len=60) :: base_lines, &
      'MLE_USE_PBL_MLD = False', 'MLE_DENSITY_DIFF = 0.03', 'RESTRAT_SCHEME = ZHANG23', 'ZHANG23%C_Z = 1.0'])
  call init_restrat(fx, CS, restart_CS, used)
  call set_up_state(fx, st, 2, 1.0, 40.0)
  call set_strain(fx, st, alpha, 1)
  call run_restrat(fx, st, CS, dt_s)
  psi = zhang_psi(fx, 1, i, j, alpha, 1.0, 4.0, 1.27e-5, 30.6, st%rho(i,j,1), st%rho(i+1,j,1))
  call zhang_dxi(30.6, dxi)
  do k=1,5
    call check_real(error, mks_flux(fx, st%uhtr(i,j,k)), dxi(k) * psi, more="Zhang transport with a detected MLD", &
                    thr=1.0e-8*abs(psi))
  enddo
  call restart_end(restart_CS) ; call test_fixture_end(fx)

  ! There is no restratification where the ocean is shallower than ZHANG23%MIN_OCEAN_DEPTH.
  call test_fixture_init(fx, "mlr_zhang_shallow", [character(len=60) :: base_lines, &
      'MLE_USE_PBL_MLD = True', 'RESTRAT_SCHEME = ZHANG23', 'ZHANG23%C_Z = 1.0', 'ZHANG23%MIN_OCEAN_DEPTH = 2000.0'])
  call init_restrat(fx, CS, restart_CS, used)
  call set_up_state(fx, st, 2, 1.0, 40.0)
  call set_strain(fx, st, alpha, 1)
  call run_restrat(fx, st, CS, dt_s)
  call check_real(error, maxval(abs(st%uhtr)), 0.0, more="no Zhang transport in shallow water", thr=0.0)
  call restart_end(restart_CS) ; call test_fixture_end(fx)

  ! The filtered MLD and strain rate are set from the first values when they have not been read from a restart file,
  ! and are then a running mean.
  call test_fixture_init(fx, "mlr_zhang_filt", [character(len=60) :: base_lines, &
      'MLE_USE_PBL_MLD = True', 'RESTRAT_SCHEME = ZHANG23', &
      'ZHANG23%C_Z = 1.0', 'ZHANG23%MLD_DECAY_TIME = 86400.0', 'ZHANG23%MSR_DECAY_TIME = 86400.0'])
  call init_restrat(fx, CS, restart_CS, used)
  call set_up_state(fx, st, 2, 1.0, 40.0)
  call set_strain(fx, st, alpha, 1)
  call run_restrat(fx, st, CS, dt_s)
  call check(error, CS%Zhang23_MLD_filt_set .and. CS%Zhang23_MSR_filt_set, .true., &
             more="the running means are flagged as set after the first call")
  call check_real(error, CS%MLD_filtered(i,j) * fx%GV%H_to_m, 40.0, &
                  more="the Zhang MLD running mean starts from the MLD [m]", &
                  thr=1.0e-12, rel=.true.)
  call check_real(error, CS%MSR_filtered(i,j) * fx%US%s_to_T, alpha, &
                  more="the Zhang strain running mean starts from the strain rate [s-1]", thr=rel_tol, rel=.true.)
  call restart_end(restart_CS) ; call test_fixture_end(fx)
end subroutine test_zhang

! ----------------------------------------------------------------------------------------------------------------
!  Other directions and options
! ----------------------------------------------------------------------------------------------------------------

!> Check the transports across meridional faces, for a density that varies with latitude, which are the same functions
!! as the zonal transports with the Coriolis parameter and the grid spacings of the meridional face.
subroutine test_meridional(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(mixedlayer_restrat_CS), target :: CS
  type(MOM_restart_CS), pointer :: restart_CS
  type(mle_state), target :: st
  real :: psi, a(5), dxi(5), alpha ! The stream function [m3 s-1], the transport shapes [nondim] and the strain [s-1]
  integer :: i, j, k
  logical :: used

  alpha = 1.0e-5
  ! Fox-Kemper, with the general coordinate code.
  call test_fixture_init(fx, "mlr_merid_om4", [character(len=60) :: base_lines, &
      'MLE_USE_PBL_MLD = True', 'FOX_KEMPER_ML_RESTRAT_COEF = 0.01'])
  call init_restrat(fx, CS, restart_CS, used)
  call set_up_state(fx, st, 2, 1.0, 40.0, merid=.true.)
  call run_restrat(fx, st, CS, dt_s)
  do j=fx%G%jsc-1,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    psi = fk_psi(fx, CS, 2, i, j, coef_fk, 40.0, ustar_m_s, st%rho(i,j,1), st%rho(i,j+1,1))
    call check_real(error, mks_flux(fx, st%vhtr(i,j,1)), -psi, more="meridional upper layer transport", &
                    thr=rel_tol, rel=.true.)
    call check_real(error, mks_flux(fx, st%vhtr(i,j,2)), psi, more="meridional lower layer transport", &
                    thr=rel_tol, rel=.true.)
    call check_real(error, maxval(abs(st%vhtr(i,j,3:5))), 0.0, more="no meridional transport below the mixed layer", &
                    thr=0.0)
  enddo ; enddo
  call check_real(error, maxval(abs(st%uhtr)), 0.0, more="no zonal transport without zonal gradients", thr=0.0)
  call check(error, maxval(abs(st%vhtr)) > 0.0, .true., more="there is meridional transport to compare")
  call restart_end(restart_CS) ; call test_fixture_end(fx)

  ! The bulk mixed layer.
  call test_fixture_init(fx, "mlr_merid_bml", [character(len=60) :: base_lines, &
      'MLE_USE_PBL_MLD = True', 'FOX_KEMPER_ML_RESTRAT_COEF = 0.01'])
  fx%GV%nkml = 2
  call init_restrat(fx, CS, restart_CS, used)
  call set_up_state(fx, st, 2, 1.0, 40.0, merid=.true.)
  call run_restrat(fx, st, CS, dt_s)
  fx%GV%nkml = 0
  do j=fx%G%jsc-1,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    psi = fk_psi(fx, CS, 2, i, j, coef_fk, 40.0, ustar_m_s, st%rho(i,j,1), st%rho(i,j+1,1))
    call check_real(error, mks_flux(fx, st%vhtr(i,j,1)), -0.5*psi, more="meridional bulk mixed layer upper transport", &
                    thr=rel_tol, rel=.true.)
    call check_real(error, mks_flux(fx, st%vhtr(i,j,2)), 0.5*psi, more="meridional bulk mixed layer lower transport", &
                    thr=rel_tol, rel=.true.)
  enddo ; enddo
  call restart_end(restart_CS) ; call test_fixture_end(fx)

  ! Bodner et al.
  call test_fixture_init(fx, "mlr_merid_bod", [character(len=60) :: base_lines, &
      'MLE_USE_PBL_MLD = True', 'RESTRAT_SCHEME = BODNER23', 'MLE%CR = 0.1'])
  call init_restrat(fx, CS, restart_CS, used)
  call set_up_state(fx, st, 2, 0.1, 40.0, merid=.true.)
  allocate(st%bflux(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.0)
  call run_restrat(fx, st, CS, dt_s)
  call layer_shape(5, layer_m, 40.0, 0.0, a)
  do j=fx%G%jsc,fx%G%jec-1 ; do i=fx%G%isc,fx%G%iec
    psi = bodner_psi(fx, CS, 2, i, j, 40.0, 40.0, ustar_m_s, 0.0, 40.0, st%rho(i,j,1), st%rho(i,j+1,1), 1.0)
    do k=1,5
      call check_real(error, mks_flux(fx, st%vhtr(i,j,k)), a(k)*psi, more="meridional Bodner transport profile", &
                      thr=1.0e-8*abs(psi))
    enddo
  enddo ; enddo
  call check_real(error, maxval(abs(st%uhtr)), 0.0, more="no zonal Bodner transport without zonal gradients", thr=0.0)
  call restart_end(restart_CS) ; call test_fixture_end(fx)

  ! Zhang et al., with a meridional strain rate.
  call test_fixture_init(fx, "mlr_merid_zh", [character(len=60) :: base_lines, &
      'MLE_USE_PBL_MLD = True', 'RESTRAT_SCHEME = ZHANG23', 'ZHANG23%C_Z = 1.0'])
  call init_restrat(fx, CS, restart_CS, used)
  call set_up_state(fx, st, 2, 1.0, 40.0, merid=.true.)
  call set_strain(fx, st, alpha, 2)
  call run_restrat(fx, st, CS, dt_s)
  call zhang_dxi(40.0, dxi)
  do j=fx%G%jsc,fx%G%jec-1 ; do i=fx%G%isc,fx%G%iec
    psi = zhang_psi(fx, 2, i, j, alpha, 1.0, 4.0, 1.27e-5, 40.0, st%rho(i,j,1), st%rho(i,j+1,1))
    do k=1,5
      call check_real(error, mks_flux(fx, st%vhtr(i,j,k)), dxi(k)*psi, more="meridional Zhang transport profile", &
                      thr=1.0e-8*abs(psi))
    enddo
  enddo ; enddo
  call check(error, maxval(abs(st%vhtr)) > 0.0, .true., more="there is meridional Zhang transport to compare")
  call restart_end(restart_CS) ; call test_fixture_end(fx)
end subroutine test_meridional

!> Check the transports when the model is not Boussinesq, where the buoyancy is calculated from the specific volume
!! instead of the density.
subroutine test_non_boussinesq(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(mixedlayer_restrat_CS), target :: CS
  type(MOM_restart_CS), pointer :: restart_CS
  type(mle_state), target :: st
  real :: psi, a(5), dxi(5), alpha ! The stream function [m3 s-1], the transport shapes [nondim] and the strain [s-1]
  real :: wp_fac ! The factor by which the specific volume changes the momentum flux [nondim]
  integer :: i, j, k
  logical :: used

  alpha = 1.0e-5
  call test_fixture_init(fx, "mlr_nb_om4", [character(len=60) :: base_lines, &
      'MLE_USE_PBL_MLD = True', 'FOX_KEMPER_ML_RESTRAT_COEF = 0.01'])
  call init_restrat(fx, CS, restart_CS, used)
  call set_up_state(fx, st, 2, 1.0, 40.0)
  call set_non_boussinesq(fx, .true.)
  call run_restrat(fx, st, CS, dt_s)
  call set_non_boussinesq(fx, .false.)
  i = fx%G%isc + 1 ; j = fx%G%jsc
  call set_non_boussinesq(fx, .true.)
  psi = fk_psi(fx, CS, 1, i, j, coef_fk, 40.0, ustar_m_s, st%rho(i,j,1), st%rho(i+1,j,1))
  call set_non_boussinesq(fx, .false.)
  call check_real(error, mks_flux(fx, st%uhtr(i,j,1)), -psi, more="non-Boussinesq Fox-Kemper upper layer transport", &
                  thr=rel_tol, rel=.true.)
  call check_real(error, mks_flux(fx, st%uhtr(i,j,2)), psi, more="non-Boussinesq Fox-Kemper lower layer transport", &
                  thr=rel_tol, rel=.true.)
  call restart_end(restart_CS) ; call test_fixture_end(fx)

  call test_fixture_init(fx, "mlr_nb_bml", [character(len=60) :: base_lines, &
      'MLE_USE_PBL_MLD = True', 'FOX_KEMPER_ML_RESTRAT_COEF = 0.01'])
  fx%GV%nkml = 2
  call init_restrat(fx, CS, restart_CS, used)
  call set_up_state(fx, st, 2, 1.0, 40.0)
  call set_non_boussinesq(fx, .true.)
  call run_restrat(fx, st, CS, dt_s)
  psi = fk_psi(fx, CS, 1, i, j, coef_fk, 40.0, ustar_m_s, st%rho(i,j,1), st%rho(i+1,j,1))
  call set_non_boussinesq(fx, .false.)
  fx%GV%nkml = 0
  call check_real(error, mks_flux(fx, st%uhtr(i,j,1)), -0.5*psi, &
                  more="non-Boussinesq bulk mixed layer upper layer transport", thr=rel_tol, rel=.true.)
  call restart_end(restart_CS) ; call test_fixture_end(fx)

  ! Bodner et al., without and with the specific volume that the momentum flux is divided by.
  call test_fixture_init(fx, "mlr_nb_bod", [character(len=60) :: base_lines, &
      'MLE_USE_PBL_MLD = True', 'RESTRAT_SCHEME = BODNER23', 'MLE%CR = 0.1'])
  call init_restrat(fx, CS, restart_CS, used)
  call set_up_state(fx, st, 2, 0.1, 40.0)
  allocate(st%bflux(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.0)
  call set_non_boussinesq(fx, .true.)
  call run_restrat(fx, st, CS, dt_s)
  psi = bodner_psi(fx, CS, 1, i, j, 40.0, 40.0, ustar_m_s, 0.0, 40.0, st%rho(i,j,1), st%rho(i+1,j,1), 1.0)
  call set_non_boussinesq(fx, .false.)
  call layer_shape(5, layer_m, 40.0, 0.0, a)
  do k=1,5
    call check_real(error, mks_flux(fx, st%uhtr(i,j,k)), a(k)*psi, more="non-Boussinesq Bodner transport profile", &
                    thr=1.0e-8*abs(psi))
  enddo
  call restart_end(restart_CS) ; call test_fixture_end(fx)

  call test_fixture_init(fx, "mlr_nb_bod2", [character(len=60) :: base_lines, &
      'MLE_USE_PBL_MLD = True', 'RESTRAT_SCHEME = BODNER23', 'MLE%CR = 0.1'])
  call init_restrat(fx, CS, restart_CS, used)
  call set_up_state(fx, st, 2, 0.1, 40.0)
  allocate(st%bflux(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.0)
  ! A specific volume of 1/1030 m3 kg-1, as the inverse of a density in the units of the model.
  allocate(st%tv%SpV_avg(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), &
           source=(1.0/1030.0) * fx%US%R_to_kg_m3)
  call set_non_boussinesq(fx, .true.)
  call run_restrat(fx, st, CS, dt_s)
  wp_fac = (fx%GV%RZ_to_H / st%tv%SpV_avg(i,j,1)) / fx%GV%Z_to_H
  psi = bodner_psi(fx, CS, 1, i, j, 40.0, 40.0, ustar_m_s, 0.0, 40.0, st%rho(i,j,1), st%rho(i+1,j,1), 1.0, wp_fac)
  call set_non_boussinesq(fx, .false.)
  do k=1,5
    call check_real(error, mks_flux(fx, st%uhtr(i,j,k)), a(k)*psi, &
                    more="non-Boussinesq Bodner transport profile with the specific volume", thr=1.0e-8*abs(psi))
  enddo
  call restart_end(restart_CS) ; call test_fixture_end(fx)

  ! Zhang et al.
  call test_fixture_init(fx, "mlr_nb_zh", [character(len=60) :: base_lines, &
      'MLE_USE_PBL_MLD = True', 'RESTRAT_SCHEME = ZHANG23', 'ZHANG23%C_Z = 1.0'])
  call init_restrat(fx, CS, restart_CS, used)
  call set_up_state(fx, st, 2, 1.0, 40.0)
  call set_strain(fx, st, alpha, 1)
  call set_non_boussinesq(fx, .true.)
  call run_restrat(fx, st, CS, dt_s)
  psi = zhang_psi(fx, 1, i, j, alpha, 1.0, 4.0, 1.27e-5, 40.0, st%rho(i,j,1), st%rho(i+1,j,1))
  call set_non_boussinesq(fx, .false.)
  call zhang_dxi(40.0, dxi)
  do k=1,5
    call check_real(error, mks_flux(fx, st%uhtr(i,j,k)), dxi(k)*psi, more="non-Boussinesq Zhang transport profile", &
                    thr=1.0e-8*abs(psi))
  enddo
  call restart_end(restart_CS) ; call test_fixture_end(fx)
end subroutine test_non_boussinesq

!> Switch the vertical grid between the Boussinesq approximation and non-Boussinesq mode, which changes the way that
!! the parameterization finds the buoyancy of the mixed layer, but not the units of thickness.
subroutine set_non_boussinesq(fx, non_bous, semi)
  type(test_fixture_type), intent(inout) :: fx       !< The model setup
  logical,                 intent(in)    :: non_bous !< If true, make the model non-Boussinesq
  logical,       optional, intent(in)    :: semi     !< If present and true, make the model semi-Boussinesq

  if (non_bous) then
    call save_shared_grid(fx, saved_grids)
    fx%GV%Boussinesq = .false. ; fx%GV%semi_Boussinesq = .false.
    if (present(semi)) fx%GV%semi_Boussinesq = semi
  else
    call restore_shared_grid(fx, saved_grids)
  endif
end subroutine set_non_boussinesq

!> Run one of the schemes in a fresh fixture, with the state used for the tests, and return the final state.
!! The kinds are 1: Fox-Kemper with the PBL mixed layer depth, 2: Fox-Kemper with a detected mixed layer depth,
!! 3: Bodner with the PBL, 4: Bodner with a detected mixed layer, 5: Zhang with the PBL, 6: Zhang with a
!! detected MLD and 7: Fox-Kemper with a bulk mixed layer.
subroutine run_case(name, kind, extra, st, stanley, semi)
  character(len=*),        intent(in)  :: name   !< A unique name for the test
  integer,                 intent(in)  :: kind   !< The scheme to run
  character(len=*),        intent(in)  :: extra(:) !< Further lines of MOM_input text
  type(mle_state), target, intent(out) :: st     !< The final state
  logical,       optional, intent(in)  :: stanley !< If true, use the Stanley parameterization with zero variance
  logical,       optional, intent(in)  :: semi    !< If true, run in semi-Boussinesq mode
  ! Local variables
  type(test_fixture_type), target :: fx
  type(mixedlayer_restrat_CS), target :: CS
  type(MOM_restart_CS), pointer :: restart_CS
  character(len=60), allocatable :: lines(:)
  logical :: used

  select case (kind)
    case (1) ; lines = [character(len=60) :: base_lines, 'MLE_USE_PBL_MLD = True', &
                        'FOX_KEMPER_ML_RESTRAT_COEF = 0.01']
    case (2) ; lines = [character(len=60) :: base_lines, 'MLE_USE_PBL_MLD = False', 'MLE_DENSITY_DIFF = 0.03', &
                        'FOX_KEMPER_ML_RESTRAT_COEF = 0.01']
    case (3) ; lines = [character(len=60) :: base_lines, 'MLE_USE_PBL_MLD = True', 'RESTRAT_SCHEME = BODNER23', &
                        'MLE%CR = 0.1']
    case (4) ; lines = [character(len=60) :: base_lines, 'MLE_USE_PBL_MLD = False', 'BODNER_DETECT_MLD = True', &
                        'RESTRAT_SCHEME = BODNER23', 'MLE%CR = 0.1']
    case (5) ; lines = [character(len=60) :: base_lines, 'MLE_USE_PBL_MLD = True', 'RESTRAT_SCHEME = ZHANG23', &
                        'ZHANG23%C_Z = 1.0']
    case (6) ; lines = [character(len=60) :: base_lines, 'MLE_USE_PBL_MLD = False', 'MLE_DENSITY_DIFF = 0.03', &
                        'RESTRAT_SCHEME = ZHANG23', 'ZHANG23%C_Z = 1.0']
    case default ; lines = [character(len=60) :: base_lines, 'MLE_USE_PBL_MLD = True', &
                        'FOX_KEMPER_ML_RESTRAT_COEF = 0.01']
  end select
  lines = [ lines, [character(len=60) :: extra] ]
  call test_fixture_init(fx, name, lines)
  if (kind == 7) fx%GV%nkml = 2
  call init_restrat(fx, CS, restart_CS, used)
  call set_up_state(fx, st, 2, 0.1, 40.0)
  if ((kind == 3) .or. (kind == 4)) &
    allocate(st%bflux(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=-1.0e-7*fx%US%m_to_Z**2*fx%US%T_to_s**3)
  if ((kind == 5) .or. (kind == 6)) call set_strain(fx, st, 1.0e-5, 1)
  if (present(stanley)) then
    if (stanley) then
      allocate(st%varT(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=0.0)
      st%tv%varT => st%varT
    endif
  endif
  if (present(semi)) then
    if (semi) call set_non_boussinesq(fx, .true., .true.)
  endif
  call run_restrat(fx, st, CS, dt_s)
  if (present(semi)) then
    if (semi) call set_non_boussinesq(fx, .false.)
  endif
  fx%GV%nkml = 0
  call restart_end(restart_CS) ; call test_fixture_end(fx)
end subroutine run_case

!> Check that the Stanley parameterization of the subgrid variance, which does nothing with a linear equation of state
!! and no variance, gives the same answers as the plain calculation of the density.
subroutine test_stanley(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(mle_state), target :: st_a, st_b
  integer :: kind

  do kind=1,6
    call run_case("mlr_stan_a", kind, [character(len=60) :: 'STOCH_EOS = False'], st_a)
    call run_case("mlr_stan_b", kind, [character(len=60) :: 'STOCH_EOS = True', 'USE_STANLEY_ML = True'], st_b, &
                  stanley=.true.)
    call check(error, maxval(abs(st_a%uhtr)) > 0.0, .true., more="there is a transport to compare for each scheme")
    call check_real(error, maxval(abs(st_b%uhtr - st_a%uhtr)), 0.0, more="Stanley with no variance, zonal transports", &
                    thr=1.0e-12*maxval(abs(st_a%uhtr)))
    call check_real(error, maxval(abs(st_b%h - st_a%h)), 0.0, more="Stanley with no variance, thicknesses", &
                    thr=1.0e-12*maxval(abs(st_a%h)))
  enddo
end subroutine test_stanley

!> Check that the debugging checksums that are calculated with DEBUG = True do not change the results.
subroutine test_debug(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(mle_state), target :: st_a, st_b
  character(len=60), allocatable :: extra(:) ! Parameters that turn on the filters, which have their own checksums
  integer :: kind

  do kind=1,6
    select case (kind)
      case (1, 2) ; extra = [character(len=60) :: 'MLE_MLD_DECAY_TIME = 3600.0', 'MLE_MLD_DECAY_TIME2 = 7200.0', &
                             'FOX_KEMPER_ML_RESTRAT_COEF2 = 0.01']
      case (5, 6) ; extra = [character(len=60) :: 'ZHANG23%MLD_DECAY_TIME = 3600.0', 'ZHANG23%MSR_DECAY_TIME = 3600.0']
      case default ; extra = [character(len=60) ::]
    end select
    call run_case("mlr_dbg_a", kind, extra, st_a)
    call run_case("mlr_dbg_b", kind, [ extra, [character(len=60) :: 'DEBUG = True'] ], st_b)
    call check(error, maxval(abs(st_a%uhtr)) > 0.0, .true., more="there is a transport to compare for each scheme")
    call check_real(error, maxval(abs(st_b%uhtr - st_a%uhtr)), 0.0, more="debugging does not change transports", &
                    thr=0.0)
    call check_real(error, maxval(abs(st_b%h - st_a%h)), 0.0, more="debugging does not change thicknesses", thr=0.0)
  enddo
end subroutine test_debug

!> Check that semi-Boussinesq mode, which finds the buoyancy in the same way as Boussinesq mode but with the
!! reference density in the denominator that is the one for converting thickness to mass, gives the same answers.
subroutine test_semi_boussinesq(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(mle_state), target :: st_a, st_b
  integer :: kind

  do kind=1,7
    call run_case("mlr_semi_a", kind, [character(len=60) ::], st_a)
    call run_case("mlr_semi_b", kind, [character(len=60) ::], st_b, semi=.true.)
    call check(error, maxval(abs(st_a%uhtr)) > 0.0, .true., more="there is a transport to compare for each scheme")
    call check_real(error, maxval(abs(st_b%uhtr - st_a%uhtr)), 0.0, more="semi-Boussinesq transports", &
                    thr=1.0e-10*maxval(abs(st_a%uhtr)))
  enddo
end subroutine test_semi_boussinesq

!> Write a field that varies from point to point to a netCDF file.
subroutine write_field_file(fx, filename, varname, units, base, di, dj, with_time)
  type(test_fixture_type), intent(in) :: fx       !< The model setup
  character(len=*),        intent(in) :: filename !< The name of the file
  character(len=*),        intent(in) :: varname  !< The name of the variable
  character(len=*),        intent(in) :: units    !< The units of the variable
  real,                    intent(in) :: base     !< The value at the first point of the computational domain [A]
  real,                    intent(in) :: di       !< The change in the value for each point in the i-direction [A]
  real,                    intent(in) :: dj       !< The change in the value for each point in the j-direction [A]
  logical,       optional, intent(in) :: with_time !< If true, the file has a time axis with one record
  ! Local variables
  type(MOM_infra_file) :: io ! The file
  type(vardesc) :: vars(1) ! A description of the field
  type(MOM_field) :: fields(1) ! The field in the file
  real, allocatable :: a(:,:) ! The field to write [A]
  integer :: i, j

  vars(1) = var_desc(varname, units, "A field for the unit tests", z_grid='1', t_grid='1')
  if (present(with_time)) then ; if (with_time) &
    vars(1) = var_desc(varname, units, "A field for the unit tests", z_grid='1', t_grid='s')
  endif
  call create_MOM_file(io, filename, vars, 1, fields, SINGLE_FILE, G=fx%G)
  allocate(a(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.0)
  do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    a(i,j) = base + di*real(i - fx%G%isc) + dj*real(j - fx%G%jsc)
  enddo ; enddo
  if (present(with_time)) then
    if (with_time) then
      call MOM_write_field(io, fields(1), fx%G%Domain, a, 0.0)
    else
      call MOM_write_field(io, fields(1), fx%G%Domain, a)
    endif
  else
    call MOM_write_field(io, fields(1), fx%G%Domain, a)
  endif
  call io%close()
end subroutine write_field_file

!> Check the use of a spatially varying Cr and a spatially varying MLD filter time scale that are read from files.
subroutine test_bodner_files(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(mixedlayer_restrat_CS), target :: CS
  type(MOM_restart_CS), pointer :: restart_CS
  type(mle_state), target :: st
  real :: cr_f, psi, a(5) ! The efficiency coefficient at a face [nondim], the stream function [m3 s-1] and shape
  real :: tf, aw, bw, little_h ! The filter time [s], its weights and the expected boundary layer depth [m]
  integer :: i, j, k
  logical :: used
  character(len=40), parameter :: files(3) = [ character(len=40) :: "MOM_mlr_driver_tests_cr_a.nc", &
      "MOM_mlr_driver_tests_cr_b.nc", "MOM_mlr_driver_tests_tf.nc" ] ! The files that the test writes

  call remove_files(files)

  ! Cr is read from a file when MLE%CR is zero.
  call test_fixture_init(fx, "mlr_bod_cr_a", [character(len=60) :: base_lines, &
      'MLE_USE_PBL_MLD = True', 'RESTRAT_SCHEME = BODNER23', 'MLE%USE_CR_GRID = True', &
      'MLE%CR_FILE = MOM_mlr_driver_tests_cr_a.nc', &
      'MLE%CR_VAR = Cr'])
  call write_field_file(fx, "MOM_mlr_driver_tests_cr_a.nc", "Cr", "nondim", 0.05, 0.01, 0.005)
  call init_restrat(fx, CS, restart_CS, used)
  call set_up_state(fx, st, 2, 0.1, 40.0)
  allocate(st%bflux(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.0)
  call run_restrat(fx, st, CS, dt_s)
  call layer_shape(5, layer_m, 40.0, 0.0, a)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec-1
    call check_real(error, CS%Cr_space(i,j), 0.05 + 0.01*real(i-fx%G%isc) + 0.005*real(j-fx%G%jsc), &
                    more="Cr read from a file", thr=1.0e-12, rel=.true.)
    cr_f = 0.05 + 0.01*(real(i-fx%G%isc) + 0.5) + 0.005*real(j-fx%G%jsc)
    psi = bodner_psi(fx, CS, 1, i, j, 40.0, 40.0, ustar_m_s, 0.0, 40.0, st%rho(i,j,1), st%rho(i+1,j,1), 1.0, cr=cr_f)
    do k=1,5
      call check_real(error, mks_flux(fx, st%uhtr(i,j,k)), a(k)*psi, more="Bodner transport with Cr from a file", &
                      thr=1.0e-8*abs(psi))
    enddo
  enddo ; enddo
  call restart_end(restart_CS) ; call test_fixture_end(fx)

  ! When MLE%CR is positive the file only sets a mask, by which Cr is scaled.
  call test_fixture_init(fx, "mlr_bod_cr_b", [character(len=60) :: base_lines, &
      'MLE_USE_PBL_MLD = True', 'RESTRAT_SCHEME = BODNER23', 'MLE%CR = 0.2', 'MLE%USE_CR_GRID = True', &
      'MLE%CR_FILE = MOM_mlr_driver_tests_cr_b.nc', 'MLE%CR_VAR = mask'])
  call write_field_file(fx, "MOM_mlr_driver_tests_cr_b.nc", "mask", "nondim", 1.0, -0.25, 0.0)
  call init_restrat(fx, CS, restart_CS, used)
  call set_up_state(fx, st, 2, 0.1, 40.0)
  allocate(st%bflux(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.0)
  call run_restrat(fx, st, CS, dt_s)
  i = fx%G%isc ; j = fx%G%jsc
  call check_real(error, CS%Cr_space(i+1,j), 0.2*0.75, more="the Cr file is a mask scaled by Cr", &
                  thr=1.0e-12, rel=.true.)
  cr_f = 0.2 * (1.0 - 0.25*0.5)
  psi = bodner_psi(fx, CS, 1, i, j, 40.0, 40.0, ustar_m_s, 0.0, 40.0, st%rho(i,j,1), st%rho(i+1,j,1), 1.0, cr=cr_f)
  call check_real(error, mks_flux(fx, st%uhtr(i,j,1)), a(1)*psi, more="Bodner transport with a Cr mask", &
                  thr=1.0e-8*abs(psi))
  call restart_end(restart_CS) ; call test_fixture_end(fx)

  ! The MLD filter time scale is read from a file, and used when the MLD shoals.
  call test_fixture_init(fx, "mlr_bod_tf", [character(len=60) :: base_lines, &
      'MLE_USE_PBL_MLD = True', 'RESTRAT_SCHEME = BODNER23', 'MLE%CR = 0.1', 'MLE%USE_MLD_GRID = True', &
      'MLE%MLD_TFILT_FILE = MOM_mlr_driver_tests_tf.nc', 'MLE%MLD_TFILT_VAR = tf'])
  call write_field_file(fx, "MOM_mlr_driver_tests_tf.nc", "tf", "s", 3600.0, 1800.0, 0.0)
  call init_restrat(fx, CS, restart_CS, used)
  call set_up_state(fx, st, 4, 0.1, 80.0)
  allocate(st%bflux(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.0)
  call run_restrat(fx, st, CS, dt_s)
  st%h_MLD(:,:) = 40.0 * fx%GV%m_to_H
  call run_restrat(fx, st, CS, dt_s)
  little_h = 40.0
  do i=fx%G%isc,fx%G%iec
    tf = 3600.0 + 1800.0*real(i - fx%G%isc)
    aw = tf / (dt_s + tf) ; bw = dt_s / (dt_s + tf)
    call check_real(error, CS%MLD_filtered_slow(i,fx%G%jsc) * fx%GV%H_to_m, aw*80.0 + bw*little_h, &
                    more="the MLD filter time from a file [m]", thr=1.0e-9, rel=.true.)
  enddo
  call restart_end(restart_CS) ; call test_fixture_end(fx)
  call remove_files(files)
end subroutine test_bodner_files

!> Check that there is no Bodner transport across a face that is closed, as at a land boundary or an open boundary.
subroutine test_bodner_closed(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(mixedlayer_restrat_CS), target :: CS
  type(MOM_restart_CS), pointer :: restart_CS
  type(mle_state), target :: st
  real :: psi, a(5) ! The stream function [m3 s-1] and the transport shape [nondim]
  real :: mask_u, mask_v ! The saved masks of the faces that are closed [nondim]
  integer :: i, j, k
  logical :: used

  call test_fixture_init(fx, "mlr_bod_closed", [character(len=60) :: base_lines, &
      'MLE_USE_PBL_MLD = True', 'RESTRAT_SCHEME = BODNER23', 'MLE%CR = 0.1'])
  call init_restrat(fx, CS, restart_CS, used)
  call set_up_state(fx, st, 2, 0.1, 40.0, merid=.true.)
  allocate(st%bflux(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.0)
  i = fx%G%isc + 1 ; j = fx%G%jsc + 1
  mask_u = fx%G%OBCmaskCu(i,j) ; mask_v = fx%G%OBCmaskCv(i,j)
  fx%G%OBCmaskCu(i,j) = 0.0 ; fx%G%OBCmaskCv(i,j) = 0.0
  call run_restrat(fx, st, CS, dt_s)
  fx%G%OBCmaskCu(i,j) = mask_u ; fx%G%OBCmaskCv(i,j) = mask_v
  call check_real(error, maxval(abs(st%vhtr(i,j,:))), 0.0, more="no transport across a closed meridional face", thr=0.0)
  call layer_shape(5, layer_m, 40.0, 0.0, a)
  psi = bodner_psi(fx, CS, 2, i, j-1, 40.0, 40.0, ustar_m_s, 0.0, 40.0, st%rho(i,j-1,1), st%rho(i,j,1), 1.0)
  do k=1,5
    call check_real(error, mks_flux(fx, st%vhtr(i,j-1,k)), a(k)*psi, more="transport across an open face next to it", &
                    thr=1.0e-8*abs(psi))
  enddo
  call restart_end(restart_CS) ; call test_fixture_end(fx)
end subroutine test_bodner_closed

end module MOM_mixed_layer_restrat_driver_tests
