! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the auxiliary diabatic routines: the initialization, frazil formation, salinity adjustment, the
!! double-diffusion and entrainment tridiagonal solvers, the interpolation of velocities to tracer points, the
!! penetrating shortwave setup and the application of the surface boundary fluxes.
!!
!! The tests use the shared grid of the test fixture (flat 4 x 3 x 5 Cartesian, Boussinesq) with a linear equation of
!! state, rho = 1000 - 0.2 T + 0.8 S, a linear freezing point, T_f = -0.054 S, and layers that are each 20 m thick.
!! The expected values come from conservation laws (column heat, salt and mass), limiting cases (zero diffusivity,
!! infinite diffusivity, uniform fields), hand calculations in MKS units, and the exponential absorption of
!! shortwave radiation.  They are compared with results converted to MKS units, so that a run with dimensional
!! rescaling tests dimensional consistency.
module MOM_diabatic_aux_tests

use MOM_diabatic_aux, only : diabatic_aux_CS, diabatic_aux_init, diabatic_aux_end, make_frazil, adjust_salt
use MOM_diabatic_aux, only : differential_diffuse_T_S, triDiagTS, triDiagTS_Eulerian, find_uv_at_h
use MOM_diabatic_aux, only : set_pen_shortwave, applyBoundaryFluxesInOut
use MOM_EOS, only : EOS_type, EOS_init
use MOM_forcing_type, only : forcing, allocate_forcing_type, deallocate_forcing_type
use MOM_diag_mediator, only : enable_averaging, disable_averaging
use MOM_opacity, only : opacity_CS, optics_type, opacity_init, opacity_end, optics_nbands
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real
use MOM_tracer_flow_control, only : tracer_flow_control_CS
use MOM_variables, only : thermo_var_ptrs
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

#include <MOM_memory.h>

public :: collect_tests, collect_diag_tests

real, parameter :: dt_s = 1800.0     !< The time step used for the tests [s]
real, parameter :: layer_m = 20.0    !< The thickness of each layer [m]
real, parameter :: Cp_mks = 3992.0   !< The heat capacity used for the tests [J kg-1 degC-1]
real, parameter :: S_ref = 35.0      !< The salinity used for the tests [ppt]
real, parameter :: Tfreeze_slope = -0.054 !< The derivative of the freezing point with salinity [degC ppt-1]
real, parameter :: rel_tol = 1.0e-10 !< The relative tolerance for comparisons that agree to roundoff [nondim]
character(len=60), parameter :: eos_lines(8) = [ character(len=60) :: 'EQN_OF_STATE = "LINEAR"', &
    'RHO_T0_S0 = 1000.0', 'DRHO_DT = -0.2', 'DRHO_DS = 0.8', 'TFREEZE_FORM = "LINEAR"', &
    'DTFREEZE_DS = -0.054', 'DTFREEZE_DP = 0.0', 'TFREEZE_S0_P0 = 0.0'] !< The parameters of the linear equation of
                       !! state and freezing point that the tests use

real, pointer :: no_MLD(:,:) => NULL() !< A null mixed layer thickness, which is always passed to the routine that
                       !! applies the fluxes.  Without it, applyBoundaryFluxesInOut in
                       !! src/parameterizations/vertical/MOM_diabatic_aux.F90 (line 854) evaluates
                       !! associated(MLD_h) on an argument that is not present, even when the brine plume is not
                       !! used, as Fortran does not short-circuit "CS%do_brine_plume .and. .not.associated(MLD_h)"

!> The model state that the routines work on
type :: dia_state
  real, allocatable :: h(:,:,:)    !< Layer thicknesses [H ~> m or kg m-2]
  type(thermo_var_ptrs) :: tv      !< The thermodynamic state
  type(EOS_type) :: EOS            !< The equation of state
end type dia_state

!> Everything that a test of the boundary fluxes needs
type :: flux_setup
  type(dia_state) :: st                   !< The state
  type(forcing) :: fluxes                 !< The surface fluxes
  type(diabatic_aux_CS), pointer :: CS => NULL() !< The control structure
  type(optics_type) :: optics             !< The optical properties
  type(opacity_CS) :: OCS                 !< The control structure of the opacity module
end type flux_setup

character(len=60), parameter :: optics_lines(5) = [ character(len=60) :: 'VAR_PEN_SW = False', &
    'EXP_OPACITY_SCHEME = "SINGLE_EXP"', 'PEN_SW_SCALE = 30.0', 'PEN_SW_FRAC = 0.6', 'PEN_SW_NBANDS = 1'] !< The
                       !! parameters of the penetrating shortwave radiation that the tests of the fluxes use

contains

!> Collect the test of the diagnostics of the auxiliary diabatic routines
subroutine collect_diag_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("diagnostics of the boundary fluxes", test_flux_diags) ]
end subroutine collect_diag_tests

!> Collect the tests of the auxiliary diabatic routines
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("init with default parameters, and end", test_init_defaults), &
    new_unittest("init reads and rescales the parameters", test_init_overrides), &
    new_unittest("make_frazil warms cold water to freezing and conserves energy", test_frazil), &
    new_unittest("make_frazil reclaims earlier frazil only when asked to", test_frazil_reclaim), &
    new_unittest("make_frazil with a pressure dependent freezing point and a halo", test_frazil_pressure), &
    new_unittest("differential_diffuse_T_S conserves heat and salt and has the diffusive limits", test_diffuse), &
    new_unittest("differential_diffuse_T_S agrees with explicit diffusion for weak mixing", test_diffuse_explicit), &
    new_unittest("adjust_salt restores the minimum salinity and records the deficit", test_adjust_salt), &
    new_unittest("tridiagonal solvers conserve heat and salt and agree with each other", test_tridiag), &
    new_unittest("find_uv_at_h of uniform and linear velocities", test_uv_at_h), &
    new_unittest("find_uv_at_h with vertical mixing conserves the transport", test_uv_at_h_mixing), &
    new_unittest("boundary fluxes: heating of the top layer", test_fluxes_heat), &
    new_unittest("boundary fluxes: heating of a thin top layer spills into the next", test_fluxes_thin_top), &
    new_unittest("boundary fluxes: precipitation and evaporation", test_fluxes_water), &
    new_unittest("boundary fluxes: evaporation limits and grounding", test_fluxes_cfl), &
    new_unittest("boundary fluxes: groundings are reported and recorded", test_fluxes_grounding), &
    new_unittest("boundary fluxes: salt fluxes and the extraction limit", test_fluxes_salt), &
    new_unittest("boundary fluxes: runoff and calving with their own heat content", test_fluxes_runoff), &
    new_unittest("boundary fluxes: penetrating shortwave radiation and set_pen_shortwave", test_fluxes_pen_sw), &
    new_unittest("boundary fluxes: mixing energy of heating and precipitation", test_fluxes_energetics), &
    new_unittest("boundary fluxes: river mixing energy", test_fluxes_rivermix), &
    new_unittest("boundary fluxes: buoyancy flux", test_fluxes_buoyancy), &
    new_unittest("boundary fluxes: brine plume", test_fluxes_brine) ]
end subroutine collect_tests

! ----------------------------------------------------------------------------------------------------------------
!  Helpers
! ----------------------------------------------------------------------------------------------------------------

!> Allocate the model state with uniform layers that are layer_m thick, temperatures that fall from 12 degC at the
!! top by 2 degC per layer, and a uniform salinity of S_ref.
subroutine set_up_state(fx, st)
  type(test_fixture_type), intent(in)  :: fx !< The model setup, with the parameters of the test
  type(dia_state), target, intent(out) :: st !< The state, which is allocated here
  ! Local variables
  integer :: k, isd, ied, jsd, jed, nz

  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed ; nz = fx%GV%ke
  call EOS_init(fx%PF, st%EOS, fx%US)
  allocate(st%h(isd:ied,jsd:jed,nz), source=layer_m*fx%GV%m_to_H)
  allocate(st%tv%T(isd:ied,jsd:jed,nz), source=0.0)
  allocate(st%tv%S(isd:ied,jsd:jed,nz), source=S_ref*fx%US%ppt_to_S)
  allocate(st%tv%frazil(isd:ied,jsd:jed), source=0.0)
  allocate(st%tv%salt_deficit(isd:ied,jsd:jed), source=0.0)
  allocate(st%tv%TempxPmE(isd:ied,jsd:jed), source=0.0)
  allocate(st%tv%internal_heat(isd:ied,jsd:jed), source=0.0)
  do k=1,nz ; st%tv%T(:,:,k) = (14.0 - 2.0*real(k)) * fx%US%degC_to_C ; enddo
  st%tv%eqn_of_state => st%EOS
  st%tv%C_p = Cp_mks * fx%US%J_kg_to_Q * fx%US%C_to_degC
  st%tv%min_salinity = 0.01 * fx%US%ppt_to_S
  st%tv%frazil_was_reset = .true.
end subroutine set_up_state

!> Release the arrays of the state that are pointed to by its thermodynamic variables
subroutine clean_up_state(st)
  type(dia_state), intent(inout) :: st !< The state

  deallocate(st%tv%T, st%tv%S, st%tv%frazil, st%tv%salt_deficit, st%tv%TempxPmE, st%tv%internal_heat)
  if (associated(st%tv%p_surf)) deallocate(st%tv%p_surf)
end subroutine clean_up_state

!> The heat content of a column of the state per unit area [Q R Z ~> J m-2] relative to 0 degC
real function col_heat(fx, st, i, j)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(dia_state),         intent(in) :: st !< The state
  integer,                 intent(in) :: i  !< The i-index of the column
  integer,                 intent(in) :: j  !< The j-index of the column
  integer :: k

  col_heat = 0.0
  do k=1,fx%GV%ke ; col_heat = col_heat + st%tv%C_p * (fx%GV%H_to_RZ * st%h(i,j,k) * st%tv%T(i,j,k)) ; enddo
end function col_heat

!> The mass of a column of the state per unit area [R Z ~> kg m-2]
real function col_mass(fx, st, i, j)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(dia_state),         intent(in) :: st !< The state
  integer,                 intent(in) :: i  !< The i-index of the column
  integer,                 intent(in) :: j  !< The j-index of the column

  col_mass = fx%GV%H_to_RZ * sum(st%h(i,j,:))
end function col_mass

!> The salt content of a column of the state [S H ~> ppt m or ppt kg m-2]
real function col_salt(fx, st, i, j)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(dia_state),         intent(in) :: st !< The state
  integer,                 intent(in) :: i  !< The i-index of the column
  integer,                 intent(in) :: j  !< The j-index of the column

  col_salt = sum(st%h(i,j,:) * st%tv%S(i,j,:))
end function col_salt

!> The Boussinesq reference density in MKS units [kg m-3]
real function rho0_mks(fx)
  type(test_fixture_type), intent(in) :: fx !< The model setup

  rho0_mks = fx%GV%Rho0 * fx%US%R_to_kg_m3
end function rho0_mks

!> The gravitational acceleration in MKS units [m s-2]
real function g_mks(fx)
  type(test_fixture_type), intent(in) :: fx !< The model setup

  g_mks = fx%GV%g_Earth_Z_T2 * (fx%US%Z_to_m * fx%US%s_to_T**2)
end function g_mks

!> Initialize the auxiliary diabatic control structure for a test
subroutine init_aux(fx, CS, ePBL)
  type(test_fixture_type), target, intent(inout) :: fx !< The model setup, with the parameters of the test
  type(diabatic_aux_CS),   pointer               :: CS !< The control structure, which is allocated here
  logical,       optional, intent(in)            :: ePBL !< If true, initialize as though ePBL is used

  nullify(CS)
  call diabatic_aux_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS, .true., present(ePBL))
end subroutine init_aux

! ----------------------------------------------------------------------------------------------------------------
!  Initialization
! ----------------------------------------------------------------------------------------------------------------

!> With no parameters set, the control structure takes the documented defaults and the diagnostics are not requested.
subroutine test_init_defaults(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(diabatic_aux_CS), pointer :: CS ! The control structure

  call test_fixture_init(fx, "diaaux_init_defaults")
  call init_aux(fx, CS)
  call check(error, associated(CS), more="the control structure is allocated")
  call check(error, CS%reclaim_frazil, more="RECLAIM_FRAZIL is true by default")
  call check(error, .not.CS%pressure_dependent_frazil, more="PRESSURE_DEPENDENT_FRAZIL is false by default")
  call check_real(error, CS%dSalt_frac_max, 0.9999, thr=1.0e-15, more="SALT_EXTRACTION_LIMIT default")
  call check(error, .not.CS%do_rivermix, more="DO_RIVERMIX is false without ePBL")
  call check(error, .not.CS%ignore_fluxes_over_land, more="IGNORE_FLUXES_OVER_LAND is false without ePBL")
  call check(error, .not.CS%use_river_heat_content, more="USE_RIVER_HEAT_CONTENT is false by default")
  call check(error, .not.CS%use_calving_heat_content, more="USE_CALVING_HEAT_CONTENT is false by default")
  call check(error, .not.CS%do_brine_plume, more="DO_BRINE_PLUME is false by default")
  call check(error, .not.CS%var_pen_sw, more="VAR_PEN_SW is false by default")
  call check(error, CS%brine_plume_n == 5, more="BRINE_PLUME_EXPONENT default")
  call check_real(error, CS%plume_strength, 1.0, thr=0.0, more="BRINE_PLUME_FRACTION default")
  call check_real(error, CS%plume_mld_fac, 1.0, thr=0.0, more="BRINE_PLUME_MLD_FAC default")
  call check(error, .not.CS%check_salt_bp, more="CHECK_SALT_BRINE_PLUME is false by default")
  call check(error, (CS%id_createdH <= 0) .and. (CS%id_brine_input <= 0) .and. (CS%id_penSW_diag <= 0) .and. &
                    (CS%id_penSWflux_diag <= 0) .and. (CS%id_nonpenSW_diag <= 0), &
             more="no diagnostics are requested")
  call diabatic_aux_end(CS)
  call check(error, .not.associated(CS), more="diabatic_aux_end deallocates the control structure")
  call test_fixture_end(fx)
end subroutine test_init_defaults

!> The parameters that are set are read, rescaled and limited as documented, a second call to the initialization
!! leaves the control structure alone, and the ePBL-only parameters are ignored without ePBL.
subroutine test_init_overrides(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(diabatic_aux_CS), pointer :: CS ! The control structure

  call test_fixture_init(fx, "diaaux_init_overrides", [character(len=60) :: 'RECLAIM_FRAZIL = False', &
      'SALT_EXTRACTION_LIMIT = 2.0', 'PRESSURE_DEPENDENT_FRAZIL = True', 'IGNORE_FLUXES_OVER_LAND = True', &
      'DO_RIVERMIX = True', 'RIVERMIX_DEPTH = 12.5', 'USE_RIVER_HEAT_CONTENT = True', &
      'USE_CALVING_HEAT_CONTENT = True', 'DO_BRINE_PLUME = True', 'BRINE_PLUME_EXPONENT = 3', &
      'BRINE_PLUME_FRACTION = 0.4', 'BRINE_PLUME_MLD_FAC = 1.5', 'CHECK_SALT_BRINE_PLUME = True', &
      'CHECK_SALT_BRINE_PLUME_THRESHOLD = 1.0e-9', 'VAR_PEN_SW = True', 'CHL_FROM_FILE = False'])
  call init_aux(fx, CS, ePBL=.true.)
  call check(error, .not.CS%reclaim_frazil, more="RECLAIM_FRAZIL is read")
  call check_real(error, CS%dSalt_frac_max, 1.0, thr=0.0, more="SALT_EXTRACTION_LIMIT is capped at 1")
  call check(error, CS%pressure_dependent_frazil, more="PRESSURE_DEPENDENT_FRAZIL is read")
  call check(error, CS%ignore_fluxes_over_land, more="IGNORE_FLUXES_OVER_LAND is read with ePBL")
  call check(error, CS%do_rivermix, more="DO_RIVERMIX is read with ePBL")
  call check_real(error, CS%rivermix_depth * fx%US%Z_to_m, 12.5, thr=1.0e-12, more="RIVERMIX_DEPTH [m]")
  call check(error, CS%use_river_heat_content .and. CS%use_calving_heat_content, &
             more="USE_RIVER_HEAT_CONTENT and USE_CALVING_HEAT_CONTENT are read")
  call check(error, CS%do_brine_plume .and. (CS%brine_plume_n == 3), more="brine plume parameters are read")
  call check_real(error, CS%plume_strength, 0.4, thr=1.0e-15, more="BRINE_PLUME_FRACTION")
  call check_real(error, CS%plume_mld_fac, 1.5, thr=1.0e-15, more="BRINE_PLUME_MLD_FAC")
  call check(error, CS%check_salt_bp, more="CHECK_SALT_BRINE_PLUME is read")
  call check_real(error, CS%check_salt_threshold, 1.0e-9, thr=1.0e-20, more="CHECK_SALT_BRINE_PLUME_THRESHOLD")
  call check(error, CS%var_pen_sw .and. .not.CS%chl_from_file, more="VAR_PEN_SW and CHL_FROM_FILE are read")
  call check(error, CS%id_chl <= 0, more="the chlorophyll diagnostic is not requested")
  ! A second initialization of an associated control structure warns and changes nothing.
  call diabatic_aux_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS, .true., .false.)
  call check(error, CS%do_rivermix .and. .not.CS%reclaim_frazil, &
             more="a second call to the initialization does not change the control structure")
  call diabatic_aux_end(CS)
  call test_fixture_end(fx)

  ! Without ePBL the ePBL-only parameters are ignored, and the heat content options are read.
  call test_fixture_init(fx, "diaaux_init_noepbl", [character(len=60) :: 'IGNORE_FLUXES_OVER_LAND = True', &
      'DO_RIVERMIX = True', 'RIVERMIX_DEPTH = 12.5'])
  call init_aux(fx, CS)
  call check(error, .not.CS%ignore_fluxes_over_land .and. .not.CS%do_rivermix, &
             more="IGNORE_FLUXES_OVER_LAND and DO_RIVERMIX are ignored without ePBL")
  call check_real(error, CS%rivermix_depth, 0.0, thr=0.0, more="RIVERMIX_DEPTH is zero without ePBL")
  call diabatic_aux_end(CS)
  call test_fixture_end(fx)
end subroutine test_init_overrides

! ----------------------------------------------------------------------------------------------------------------
!  Frazil
! ----------------------------------------------------------------------------------------------------------------

!> Frazil forms only where the water is below the freezing point, which is -0.054 S = -1.89 degC here.  Water that
!! is colder than that is warmed to the freezing point by taking the heat from the layers above, if they are warm
!! enough, and otherwise the heat is recorded as frazil.  In all cases the column heat content minus the frazil is
!! unchanged, and land points and layers that are too thin to be cooled are treated as documented.
subroutine test_frazil(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dia_state), target :: st ! The state
  type(diabatic_aux_CS), pointer :: CS ! The control structure
  real :: Tf ! The freezing point [degC]
  real :: heat0(4,3) ! The heat contents before the call [Q R Z ~> J m-2]
  real :: frazil_mks ! The expected frazil [J m-2]
  real :: mask_save(3) ! The T mask of the column that is masked [nondim]
  integer :: i, j, k, is, js

  call test_fixture_init(fx, "diaaux_frazil", eos_lines)
  call init_aux(fx, CS)
  call set_up_state(fx, st)
  is = fx%G%isc ; js = fx%G%jsc
  Tf = Tfreeze_slope * S_ref
  st%tv%T(:,:,:) = 5.0 * fx%US%degC_to_C
  ! Column 2: only the bottom layer is cold.  Column 3: every layer is cold.  Column 4: land, with cold water.
  st%tv%T(is+1,js,5) = -3.0 * fx%US%degC_to_C
  st%tv%T(is+2,js,:) = -3.0 * fx%US%degC_to_C
  st%tv%T(is+3,js,:) = -3.0 * fx%US%degC_to_C
  ! Row 2: every layer is cold, and the third layer has no thickness, so it is not cooled but takes no heat.
  st%tv%T(is:is+3,js+1,:) = -3.0 * fx%US%degC_to_C
  st%h(is:is+3,js+1,3) = 0.0
  do j=js,js+1 ; do i=is,is+3 ; heat0(i-is+1,j-js+1) = col_heat(fx, st, i, j) ; enddo ; enddo
  do j=js,js+1 ; mask_save(j-js+1) = fx%G%mask2dT(is+3,j) ; fx%G%mask2dT(is+3,j) = 0.0 ; enddo

  call make_frazil(st%h, st%tv, fx%G, fx%GV, fx%US, CS)
  do j=js,js+1 ; fx%G%mask2dT(is+3,j) = mask_save(j-js+1) ; enddo

  do i=is,is+2
    do j=js,js+1
      call check_real(error, col_heat(fx, st, i, j) - st%tv%frazil(i,j), heat0(i-is+1,j-js+1), &
                      thr=rel_tol*abs(heat0(i-is+1,j-js+1)) + 1.0e-6*fx%US%J_kg_to_Q*fx%US%R_to_kg_m3*fx%US%m_to_Z, &
                      more="column heat minus frazil is unchanged")
    enddo
  enddo
  call check_real(error, st%tv%frazil(is,js), 0.0, thr=0.0, more="no frazil where the water is warm")
  call check_real(error, st%tv%T(is,js,3) * fx%US%C_to_degC, 5.0, thr=1.0e-13, more="warm water is unchanged")
  ! In column 2 the bottom layer is warmed to the freezing point by cooling the layer above by the 1.11 degC deficit.
  call check_real(error, st%tv%T(is+1,js,5) * fx%US%C_to_degC, Tf, thr=1.0e-12, more="cold bottom layer is at Tf")
  call check_real(error, st%tv%T(is+1,js,4) * fx%US%C_to_degC, 5.0 - (Tf + 3.0), thr=1.0e-12, &
                  more="the layer above takes the heat needed")
  call check_real(error, st%tv%frazil(is+1,js), 0.0, thr=1.0e-6 * fx%US%J_kg_to_Q * fx%US%R_to_kg_m3 * fx%US%m_to_Z, &
                  more="no frazil is left when the layers above absorb the heat")
  ! In column 3 every layer is cold, so all of the heat is frazil.
  frazil_mks = Cp_mks * rho0_mks(fx) * (5.0*layer_m) * (Tf + 3.0)
  call check_real(error, st%tv%frazil(is+2,js) * (fx%US%Q_to_J_kg * fx%US%R_to_kg_m3 * fx%US%Z_to_m), frazil_mks, &
                  thr=1.0e-10*frazil_mks, more="frazil of a column that is entirely cold [J m-2]")
  do k=1,5
    call check_real(error, st%tv%T(is+2,js,k) * fx%US%C_to_degC, Tf, thr=1.0e-12, more="cold layers are at Tf")
  enddo
  ! The massless layer in row 2 is left at the freezing point and contributes nothing to the frazil.
  frazil_mks = Cp_mks * rho0_mks(fx) * (4.0*layer_m) * (Tf + 3.0)
  call check_real(error, st%tv%frazil(is,js+1) * (fx%US%Q_to_J_kg * fx%US%R_to_kg_m3 * fx%US%Z_to_m), frazil_mks, &
                  thr=1.0e-10*frazil_mks, more="frazil with a massless layer [J m-2]")
  call check_real(error, st%tv%T(is,js+1,3) * fx%US%C_to_degC, Tf, thr=1.0e-12, more="massless layer is at Tf")
  ! Land points are not changed.
  call check_real(error, st%tv%T(is+3,js,2) * fx%US%C_to_degC, -3.0, thr=0.0, more="land temperature is unchanged")
  call check_real(error, st%tv%frazil(is+3,js), 0.0, thr=0.0, more="no frazil over land")
  call check(error, .not.st%tv%frazil_was_reset, more="make_frazil marks the frazil as accumulated")
  call clean_up_state(st)
  call diabatic_aux_end(CS)
  call test_fixture_end(fx)
end subroutine test_frazil

!> Frazil that was formed earlier is used to cool a warm surface layer when RECLAIM_FRAZIL is true: all of it if
!! the layer has enough heat above freezing, and otherwise the layer is cooled to the freezing point and the
!! remainder is kept.  If RECLAIM_FRAZIL is false the frazil and temperatures are left alone.
subroutine test_frazil_reclaim(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dia_state), target :: st ! The state
  type(diabatic_aux_CS), pointer :: CS ! The control structure
  real :: Tf, hc ! The freezing point [degC] and the heat capacity of the top layer [Q R Z C-1 ~> J m-2 degC-1]
  real :: avail ! The heat that the surface layer can give up while staying above freezing [Q R Z ~> J m-2]
  integer :: is, js

  call test_fixture_init(fx, "diaaux_frazil_reclaim", eos_lines)
  call init_aux(fx, CS)
  call set_up_state(fx, st)
  is = fx%G%isc ; js = fx%G%jsc
  Tf = Tfreeze_slope * S_ref
  st%tv%T(:,:,:) = 5.0 * fx%US%degC_to_C
  hc = (st%tv%C_p * fx%GV%H_to_RZ) * st%h(is,js,1)
  avail = hc * ((5.0 - Tf) * fx%US%degC_to_C)
  st%tv%frazil(is,js) = 0.5 * avail ; st%tv%frazil(is+1,js) = 2.0 * avail
  call make_frazil(st%h, st%tv, fx%G, fx%GV, fx%US, CS)
  call check_real(error, st%tv%T(is,js,1) * fx%US%C_to_degC, 5.0 - 0.5*(5.0 - Tf), thr=1.0e-12, &
                  more="half of the available heat is reclaimed from the surface layer")
  call check_real(error, st%tv%frazil(is,js), 0.0, thr=1.0e-12*avail, more="all of the frazil is reclaimed")
  call check_real(error, st%tv%T(is+1,js,1) * fx%US%C_to_degC, Tf, thr=1.0e-12, &
                  more="the surface layer is cooled to freezing when there is more frazil than it can absorb")
  call check_real(error, st%tv%frazil(is+1,js), avail, thr=1.0e-10*avail, more="the remaining frazil is kept")
  call clean_up_state(st)
  call diabatic_aux_end(CS)
  call test_fixture_end(fx)

  call test_fixture_init(fx, "diaaux_frazil_noreclaim", [ eos_lines, [ character(len=60) :: &
      'RECLAIM_FRAZIL = False' ] ])
  call init_aux(fx, CS)
  call set_up_state(fx, st)
  st%tv%T(:,:,:) = 5.0 * fx%US%degC_to_C
  st%tv%frazil(is,js) = 0.5 * avail
  call make_frazil(st%h, st%tv, fx%G, fx%GV, fx%US, CS)
  call check_real(error, st%tv%T(is,js,1) * fx%US%C_to_degC, 5.0, thr=1.0e-13, &
                  more="the surface is not cooled with RECLAIM_FRAZIL false")
  call check_real(error, st%tv%frazil(is,js), 0.5*avail, thr=0.0, more="frazil is kept with RECLAIM_FRAZIL false")
  call clean_up_state(st)
  call diabatic_aux_end(CS)
  call test_fixture_end(fx)
end subroutine test_frazil_reclaim

!> With a pressure dependent freezing point the temperature that cold water is warmed to depends on the pressure at
!! the middle of the layer, including the surface pressure.  This also exercises the halo argument.
subroutine test_frazil_pressure(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dia_state), target :: st ! The state
  type(diabatic_aux_CS), pointer :: CS ! The control structure
  real, allocatable :: p_surf(:,:) ! The surface pressure [R L2 T-2 ~> Pa]
  real :: p_mid ! The pressure at the middle of the top layer [Pa]
  real :: Tf ! The freezing point [degC]
  integer :: is, js

  call test_fixture_init(fx, "diaaux_frazil_pressure", [ character(len=60) :: &
      'EQN_OF_STATE = "LINEAR"', 'RHO_T0_S0 = 1000.0', 'DRHO_DT = -0.2', 'DRHO_DS = 0.8', &
      'TFREEZE_FORM = "LINEAR"', 'DTFREEZE_DS = -0.054', 'DTFREEZE_DP = -7.5e-8', 'TFREEZE_S0_P0 = 0.0', &
      'PRESSURE_DEPENDENT_FRAZIL = True' ])
  call init_aux(fx, CS)
  call set_up_state(fx, st)
  is = fx%G%isc ; js = fx%G%jsc
  allocate(p_surf(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=5.0e6*fx%US%Pa_to_RL2_T2)
  st%tv%T(:,:,:) = 5.0 * fx%US%degC_to_C
  st%tv%T(is,js,1) = -5.0 * fx%US%degC_to_C
  call make_frazil(st%h, st%tv, fx%G, fx%GV, fx%US, CS, p_surf=p_surf, halo=1)
  p_mid = 5.0e6 + 0.5 * g_mks(fx) * rho0_mks(fx) * layer_m
  Tf = Tfreeze_slope * S_ref - 7.5e-8 * p_mid
  call check_real(error, st%tv%T(is,js,1) * fx%US%C_to_degC, Tf, thr=1.0e-12, &
                  more="cold surface water is warmed to the freezing point at the mid-layer pressure")
  call check(error, st%tv%frazil(is,js) > 0.0, more="frazil is formed")
  call check_real(error, st%tv%T(is+1,js,1) * fx%US%C_to_degC, 5.0, thr=1.0e-13, more="warm water is unchanged")
  call clean_up_state(st)
  call diabatic_aux_end(CS)
  call test_fixture_end(fx)
end subroutine test_frazil_pressure

! ----------------------------------------------------------------------------------------------------------------
!  Diffusion, salt adjustment and tridiagonal solvers
! ----------------------------------------------------------------------------------------------------------------

!> Set the temperature and salinity to profiles that differ from layer to layer
subroutine set_profiles(fx, st)
  type(test_fixture_type), intent(in)    :: fx !< The model setup
  type(dia_state),         intent(inout) :: st !< The state, which has its temperature and salinity set
  integer :: k

  do k=1,fx%GV%ke
    st%tv%T(:,:,k) = (20.0 - 3.0*real(k) + 0.5*real(k)**2) * fx%US%degC_to_C
    st%tv%S(:,:,k) = (34.0 + 0.2*real(k)) * fx%US%ppt_to_S
  enddo
end subroutine set_profiles

!> Double diffusion with the same diffusivity for temperature and salinity, or with only one of them, conserves the
!! column heat and salt, leaves the other property alone, stays within the range of the initial values, and for
!! a huge diffusivity makes the column uniform at its thickness-weighted mean.
subroutine test_diffuse(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dia_state), target :: st ! The state
  real, allocatable :: T0(:,:,:), S0(:,:,:), T1(:,:,:), S1(:,:,:), Kd_T(:,:,:), Kd_S(:,:,:)
                         ! The initial and final temperature [C ~> degC] and salinity [S ~> ppt], and the
                         ! diffusivities [H Z T-1 ~> m2 s-1 or kg m-1 s-1]
  real :: dt ! The time step [T ~> s]
  real :: mean_T, mean_S ! Thickness-weighted means [C ~> degC], [S ~> ppt]
  integer :: i, j, k, is, js, nz

  call test_fixture_init(fx, "diaaux_diffuse", eos_lines)
  call set_up_state(fx, st)
  is = fx%G%isc ; js = fx%G%jsc ; nz = fx%GV%ke
  call set_profiles(fx, st)
  allocate(Kd_T(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, nz+1), source=0.0)
  allocate(Kd_S(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, nz+1), source=0.0)
  dt = dt_s * fx%US%s_to_T
  T0 = st%tv%T ; S0 = st%tv%S

  ! Moderate diffusion of both properties, with different diffusivities
  Kd_T(:,:,:) = 5.0e-3 * fx%GV%m2_s_to_HZ_T ; Kd_S(:,:,:) = 1.0e-3 * fx%GV%m2_s_to_HZ_T
  T1 = T0 ; S1 = S0
  call differential_diffuse_T_S(st%h, T1, S1, Kd_T, Kd_S, st%tv, dt, fx%G, fx%GV)
  do j=js,fx%G%jec ; do i=is,fx%G%iec
    call check_real(error, sum(st%h(i,j,:)*T1(i,j,:)), sum(st%h(i,j,:)*T0(i,j,:)), &
                    thr=rel_tol*sum(st%h(i,j,:)*T0(i,j,:)), more="column heat is conserved by double diffusion")
    call check_real(error, sum(st%h(i,j,:)*S1(i,j,:)), sum(st%h(i,j,:)*S0(i,j,:)), &
                    thr=rel_tol*sum(st%h(i,j,:)*S0(i,j,:)), more="column salt is conserved by double diffusion")
  enddo ; enddo
  call check(error, (maxval(T1(is,js,:)) <= maxval(T0(is,js,:))*(1.0+1.0e-12)) .and. &
                    (minval(T1(is,js,:)) >= minval(T0(is,js,:))*(1.0-1.0e-12)), &
             more="diffusion does not create new temperature extrema")
  call check(error, abs(T1(is,js,1) - T0(is,js,1)) > 1.0e-6*abs(T0(is,js,1)), more="diffusion changes the profile")

  ! No diffusion of salinity leaves it unchanged, while the temperature still changes.
  Kd_S(:,:,:) = 0.0
  T1 = T0 ; S1 = S0
  call differential_diffuse_T_S(st%h, T1, S1, Kd_T, Kd_S, st%tv, dt, fx%G, fx%GV)
  do k=1,nz
    call check_real(error, S1(is,js,k) * fx%US%S_to_ppt, S0(is,js,k) * fx%US%S_to_ppt, thr=1.0e-12*S_ref, &
                    more="salinity is unchanged without salinity diffusion")
  enddo
  call check(error, abs(T1(is,js,2) - T0(is,js,2)) > 1.0e-6*abs(T0(is,js,2)), &
             more="temperature still diffuses without salinity diffusion")

  ! An enormous diffusivity mixes both properties through the column.
  Kd_T(:,:,:) = 1.0e12 * fx%GV%m2_s_to_HZ_T ; Kd_S(:,:,:) = 1.0e12 * fx%GV%m2_s_to_HZ_T
  T1 = T0 ; S1 = S0
  call differential_diffuse_T_S(st%h, T1, S1, Kd_T, Kd_S, st%tv, dt, fx%G, fx%GV)
  mean_T = sum(st%h(is,js,:)*T0(is,js,:)) / sum(st%h(is,js,:))
  mean_S = sum(st%h(is,js,:)*S0(is,js,:)) / sum(st%h(is,js,:))
  do k=1,nz
    call check_real(error, T1(is,js,k) * fx%US%C_to_degC, mean_T * fx%US%C_to_degC, thr=1.0e-8, &
                    more="a huge diffusivity makes the temperature uniform at its mean")
    call check_real(error, S1(is,js,k) * fx%US%S_to_ppt, mean_S * fx%US%S_to_ppt, thr=1.0e-8, &
                    more="a huge diffusivity makes the salinity uniform at its mean")
  enddo
  call clean_up_state(st)
  call test_fixture_end(fx)
end subroutine test_diffuse

!> For a weak diffusivity the implicit solution is the explicit one to first order in the mixing: the change of a
!! layer is the divergence of the diffusive flux, with T = k**2/2 degC giving a second difference of 1 degC.
subroutine test_diffuse_explicit(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dia_state), target :: st ! The state
  real, allocatable :: T1(:,:,:), S1(:,:,:), Kd_T(:,:,:), Kd_S(:,:,:)
                         ! The final temperature [C ~> degC] and salinity [S ~> ppt], and the
                         ! diffusivities [H Z T-1 ~> m2 s-1 or kg m-1 s-1]
  real :: dT_mks ! The expected temperature change [degC]
  integer :: k, is, js, nz

  call test_fixture_init(fx, "diaaux_diffuse_explicit", eos_lines)
  call set_up_state(fx, st)
  is = fx%G%isc ; js = fx%G%jsc ; nz = fx%GV%ke
  do k=1,nz
    st%tv%T(:,:,k) = 0.5 * real(k)**2 * fx%US%degC_to_C
    st%tv%S(:,:,k) = (35.0 - 0.25 * real(k)**2) * fx%US%ppt_to_S
  enddo
  allocate(Kd_T(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, nz+1), source=1.0e-4*fx%GV%m2_s_to_HZ_T)
  allocate(Kd_S(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, nz+1), source=2.0e-4*fx%GV%m2_s_to_HZ_T)
  T1 = st%tv%T ; S1 = st%tv%S
  call differential_diffuse_T_S(st%h, T1, S1, Kd_T, Kd_S, st%tv, 100.0*fx%US%s_to_T, fx%G, fx%GV)
  ! dT = Kd dt / dz**2 * (second difference) = 1e-4 * 100 / 20**2 * 1 degC
  dT_mks = 1.0e-4 * 100.0 / layer_m**2
  call check_real(error, (T1(is,js,3) - st%tv%T(is,js,3)) * fx%US%C_to_degC, dT_mks, thr=1.0e-3*dT_mks, &
                  more="temperature change of an interior layer is the explicit diffusion tendency [degC]")
  call check_real(error, (S1(is,js,3) - st%tv%S(is,js,3)) * fx%US%S_to_ppt, -2.0*dT_mks*0.5, thr=1.0e-3*dT_mks, &
                  more="salinity change of an interior layer is the explicit diffusion tendency [ppt]")
  call clean_up_state(st)
  call test_fixture_end(fx)
end subroutine test_diffuse_explicit

!> Where the salinity is below the minimum, salt is moved down from the layers above (which are not changed if
!! they have enough) and any salt that cannot be found in the column is recorded as a deficit, so that the change in
!! the column salt equals the change in the deficit.  Land points and layers that are too thin are skipped.
subroutine test_adjust_salt(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dia_state), target :: st ! The state
  type(diabatic_aux_CS), pointer :: CS ! The control structure
  real :: salt0(4) ! The column salt before the call [S H ~> ppt m or ppt kg m-2]
  real :: Smin ! The minimum salinity [ppt]
  integer :: i, is, js

  call test_fixture_init(fx, "diaaux_adjust_salt", eos_lines)
  call init_aux(fx, CS)
  call set_up_state(fx, st)
  is = fx%G%isc ; js = fx%G%jsc
  Smin = 0.01
  ! Column 2: the bottom layer has no salt.  Column 3: no layer has any salt.  Column 4: the bottom layer is massless.
  st%tv%S(is+1,js,5) = 0.0
  st%tv%S(is+2,js,:) = 0.0
  st%tv%S(is+3,js,5) = 0.0 ; st%h(is+3,js,5) = 0.0
  do i=is,is+3 ; salt0(i-is+1) = col_salt(fx, st, i, js) ; enddo
  call adjust_salt(st%h, st%tv, fx%G, fx%GV, CS)
  do i=is,is+3
    call check_real(error, fx%GV%H_to_RZ * (col_salt(fx, st, i, js) - salt0(i-is+1)), st%tv%salt_deficit(i,js), &
                    thr=1.0e-10 * fx%GV%H_to_RZ * abs(salt0(i-is+1)), &
                    more="the change in column salt is the salt deficit")
  enddo
  call check_real(error, st%tv%S(is,js,1) * fx%US%S_to_ppt, S_ref, thr=0.0, &
                    more="salinity above the minimum is unchanged")
  call check_real(error, st%tv%salt_deficit(is,js), 0.0, thr=0.0, more="no deficit without low salinity")
  call check_real(error, st%tv%S(is+1,js,5) * fx%US%S_to_ppt, Smin, thr=1.0e-13, more="bottom layer is at the minimum")
  call check_real(error, st%tv%S(is+1,js,4) * fx%US%S_to_ppt, S_ref - Smin, thr=1.0e-12, &
                  more="the layer above gives up the salt that was needed (equal thicknesses)")
  call check_real(error, st%tv%salt_deficit(is+1,js), 0.0, thr=0.0, more="no deficit when the layer above has enough")
  ! With no salt anywhere, every layer is at the minimum and the deficit is rho0 * 100 m * 0.01 ppt.
  call check_real(error, st%tv%S(is+2,js,3) * fx%US%S_to_ppt, Smin, thr=1.0e-13, more="all layers at the minimum")
  call check_real(error, st%tv%salt_deficit(is+2,js) * (fx%US%S_to_ppt * fx%US%R_to_kg_m3 * fx%US%Z_to_m), &
                  rho0_mks(fx) * (5.0*layer_m) * Smin, thr=1.0e-10 * rho0_mks(fx) * 100.0 * Smin, &
                  more="deficit of a column with no salt [ppt kg m-2]")
  call check_real(error, st%tv%S(is+3,js,5) * fx%US%S_to_ppt, Smin, thr=1.0e-13, &
                  more="a massless layer is brought to the minimum")
  call check_real(error, st%tv%salt_deficit(is+3,js), 0.0, thr=0.0, more="a massless layer adds no deficit")
  call clean_up_state(st)
  call diabatic_aux_end(CS)
  call test_fixture_end(fx)
end subroutine test_adjust_salt


!> The tridiagonal solvers for entrainment and for mixing across interfaces conserve the heat and salt of a column
!! when the exchange between layers is symmetric, do nothing without exchange, become uniform for a huge exchange,
!! and agree with each other when they are given the same exchanges.
subroutine test_tridiag(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dia_state), target :: st ! The state
  real, allocatable :: ea(:,:,:), eb(:,:,:), ent(:,:,:) ! Entrainment from above and below, and the mixing across
                         ! each interface [H ~> m or kg m-2]
  real, allocatable :: T0(:,:,:), S0(:,:,:), T1(:,:,:), S1(:,:,:), T2(:,:,:), S2(:,:,:)
                         ! The initial temperature [C ~> degC] and salinity [S ~> ppt], and the results from
                         ! the entrainment solver and the interface mixing solver
  real :: e_k ! The exchange across an interface [H ~> m or kg m-2]
  real :: mean_T ! The thickness-weighted mean temperature [C ~> degC]
  integer :: i, j, k, is, ie, js, je, nz

  call test_fixture_init(fx, "diaaux_tridiag", eos_lines)
  call set_up_state(fx, st)
  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec ; nz = fx%GV%ke
  call set_profiles(fx, st)
  T0 = st%tv%T ; S0 = st%tv%S
  allocate(ea(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, nz), source=0.0)
  allocate(eb(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, nz), source=0.0)
  allocate(ent(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, nz+1), source=0.0)
  do k=1,nz-1
    e_k = (2.0 + real(k)) * fx%GV%m_to_H
    ea(:,:,k+1) = e_k ; eb(:,:,k) = e_k ; ent(:,:,k+1) = e_k
  enddo

  T1 = T0 ; S1 = S0 ; T2 = T0 ; S2 = S0
  call triDiagTS(fx%G, fx%GV, is, ie, js, je, st%h, ea, eb, T1, S1)
  call triDiagTS_Eulerian(fx%G, fx%GV, is, ie, js, je, st%h, ent, T2, S2)
  do j=js,je ; do i=is,ie
    call check_real(error, sum(st%h(i,j,:)*T1(i,j,:)), sum(st%h(i,j,:)*T0(i,j,:)), &
                    thr=rel_tol*sum(st%h(i,j,:)*T0(i,j,:)), more="triDiagTS conserves heat")
    call check_real(error, sum(st%h(i,j,:)*S1(i,j,:)), sum(st%h(i,j,:)*S0(i,j,:)), &
                    thr=rel_tol*sum(st%h(i,j,:)*S0(i,j,:)), more="triDiagTS conserves salt")
    call check_real(error, sum(st%h(i,j,:)*T2(i,j,:)), sum(st%h(i,j,:)*T0(i,j,:)), &
                    thr=rel_tol*sum(st%h(i,j,:)*T0(i,j,:)), more="triDiagTS_Eulerian conserves heat")
    call check_real(error, sum(st%h(i,j,:)*S2(i,j,:)), sum(st%h(i,j,:)*S0(i,j,:)), &
                    thr=rel_tol*sum(st%h(i,j,:)*S0(i,j,:)), more="triDiagTS_Eulerian conserves salt")
  enddo ; enddo
  do k=1,nz
    call check_real(error, T2(is,js,k) * fx%US%C_to_degC, T1(is,js,k) * fx%US%C_to_degC, thr=1.0e-12, &
                    more="the two solvers agree for symmetric exchanges (temperature)")
    call check_real(error, S2(is,js,k) * fx%US%S_to_ppt, S1(is,js,k) * fx%US%S_to_ppt, thr=1.0e-12, &
                    more="the two solvers agree for symmetric exchanges (salinity)")
  enddo
  call check(error, abs(T1(is,js,1) - T0(is,js,1)) > 1.0e-3*abs(T0(is,js,1)), more="the exchange changes the profile")

  ! Without any exchange the profiles are unchanged.
  ea(:,:,:) = 0.0 ; eb(:,:,:) = 0.0 ; ent(:,:,:) = 0.0
  T1 = T0 ; S1 = S0 ; T2 = T0 ; S2 = S0
  call triDiagTS(fx%G, fx%GV, is, ie, js, je, st%h, ea, eb, T1, S1)
  call triDiagTS_Eulerian(fx%G, fx%GV, is, ie, js, je, st%h, ent, T2, S2)
  do k=1,nz
    call check_real(error, T1(is,js,k) * fx%US%C_to_degC, T0(is,js,k) * fx%US%C_to_degC, thr=1.0e-12, &
                    more="triDiagTS without exchange does nothing")
    call check_real(error, S2(is,js,k) * fx%US%S_to_ppt, S0(is,js,k) * fx%US%S_to_ppt, thr=1.0e-12, &
                    more="triDiagTS_Eulerian without exchange does nothing")
  enddo

  ! A huge exchange makes the column uniform at its mean.
  do k=1,nz-1
    ea(:,:,k+1) = 1.0e12 * fx%GV%m_to_H ; eb(:,:,k) = 1.0e12 * fx%GV%m_to_H ; ent(:,:,k+1) = 1.0e12 * fx%GV%m_to_H
  enddo
  T1 = T0 ; S1 = S0 ; T2 = T0 ; S2 = S0
  call triDiagTS(fx%G, fx%GV, is, ie, js, je, st%h, ea, eb, T1, S1)
  call triDiagTS_Eulerian(fx%G, fx%GV, is, ie, js, je, st%h, ent, T2, S2)
  mean_T = sum(st%h(is,js,:)*T0(is,js,:)) / sum(st%h(is,js,:))
  do k=1,nz
    call check_real(error, T1(is,js,k) * fx%US%C_to_degC, mean_T * fx%US%C_to_degC, thr=1.0e-8, &
                    more="triDiagTS with a huge exchange gives the mean temperature")
    call check_real(error, T2(is,js,k) * fx%US%C_to_degC, mean_T * fx%US%C_to_degC, thr=1.0e-8, &
                    more="triDiagTS_Eulerian with a huge exchange gives the mean temperature")
  enddo
  call clean_up_state(st)
  call test_fixture_end(fx)
end subroutine test_tridiag

! ----------------------------------------------------------------------------------------------------------------
!  Velocities at tracer points
! ----------------------------------------------------------------------------------------------------------------

!> The weight of a uniform velocity at a tracer point whose two faces have the given masks: 1 if both faces are open,
!! and 1/sqrt(2) at a coast where only one face is open, where the weights are set by the factor of
!! sqrt(0.5 * sum_area / area) that the routine uses.
real function face_weight(mask_a, mask_b)
  real, intent(in) :: mask_a !< The mask of the first face [nondim]
  real, intent(in) :: mask_b !< The mask of the second face [nondim]

  face_weight = 0.0
  if ((mask_a > 0.0) .and. (mask_b > 0.0)) then
    face_weight = 1.0
  elseif ((mask_a > 0.0) .or. (mask_b > 0.0)) then
    face_weight = sqrt(0.5)
  endif
end function face_weight

!> Uniform velocities have the same values at the tracer points, whether or not there is vertical mixing, and
!! velocities that are linear in the face index are averaged over the two faces of each cell.
subroutine test_uv_at_h(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dia_state), target :: st ! The state
  real, allocatable :: u(:,:,:), v(:,:,:) ! The velocities on the faces [L T-1 ~> m s-1]
  real, allocatable :: u_h(:,:,:), v_h(:,:,:) ! The velocities at tracer points [L T-1 ~> m s-1]
  real, allocatable :: ea(:,:,:), eb(:,:,:) ! Entrainment from above and below [H ~> m or kg m-2]
  integer :: i, j, k, is, ie, js, je, nz

  call test_fixture_init(fx, "diaaux_uv_at_h", eos_lines)
  call set_up_state(fx, st)
  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec ; nz = fx%GV%ke
  allocate(u(fx%G%IsdB:fx%G%IedB, fx%G%jsd:fx%G%jed, nz), source=0.3*fx%US%m_s_to_L_T)
  allocate(v(fx%G%isd:fx%G%ied, fx%G%JsdB:fx%G%JedB, nz), source=-0.2*fx%US%m_s_to_L_T)
  allocate(u_h(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, nz), source=0.0)
  allocate(v_h(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, nz), source=0.0)
  allocate(ea(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, nz), source=0.0)
  allocate(eb(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, nz), source=0.0)

  call find_uv_at_h(u, v, st%h, u_h, v_h, fx%G, fx%GV, fx%US)
  do k=1,nz ; do j=js,je ; do i=is,ie
    call check_real(error, u_h(i,j,k) * fx%US%L_T_to_m_s, 0.3 * face_weight(fx%G%mask2dCu(i-1,j), fx%G%mask2dCu(i,j)), &
                    thr=1.0e-13, more="uniform u at h points")
    call check_real(error, v_h(i,j,k) * fx%US%L_T_to_m_s, -0.2 * face_weight(fx%G%mask2dCv(i,j-1), &
                                                                     fx%G%mask2dCv(i,j)), &
                    thr=1.0e-13, more="uniform v at h points")
  enddo ; enddo ; enddo
  call check(error, any(fx%G%mask2dCu(is:ie-1,js) > 0.0), more="the grid has open u faces")
  u_h(:,:,:) = 0.0 ; v_h(:,:,:) = 0.0
  call find_uv_at_h(u, v, st%h, u_h, v_h, fx%G, fx%GV, fx%US, ea, eb)
  do k=1,nz
    call check_real(error, u_h(is+1,js,k) * fx%US%L_T_to_m_s, 0.3, thr=1.0e-12, more="uniform u with zero entrainment")
    call check_real(error, v_h(is,js+1,k) * fx%US%L_T_to_m_s, -0.2, thr=1.0e-12, more="uniform v with zero entrainment")
  enddo
  u_h(:,:,:) = 0.0 ; v_h(:,:,:) = 0.0
  call find_uv_at_h(u, v, st%h, u_h, v_h, fx%G, fx%GV, fx%US, zero_mix=.true.)
  do k=1,nz
    call check_real(error, u_h(is+1,js,k) * fx%US%L_T_to_m_s, 0.3, thr=1.0e-12, more="uniform u with zero_mix")
    call check_real(error, v_h(is,js+1,k) * fx%US%L_T_to_m_s, -0.2, thr=1.0e-12, more="uniform v with zero_mix")
  enddo

  ! Velocities that increase by 0.1 m s-1 per i-index and 0.05 m s-1 per j-index
  do k=1,nz ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%IsdB,fx%G%IedB
    u(i,j,k) = 0.1 * real(i) * fx%US%m_s_to_L_T
  enddo ; enddo ; enddo
  do k=1,nz ; do j=fx%G%JsdB,fx%G%JedB ; do i=fx%G%isd,fx%G%ied
    v(i,j,k) = 0.05 * real(j) * fx%US%m_s_to_L_T
  enddo ; enddo ; enddo
  call find_uv_at_h(u, v, st%h, u_h, v_h, fx%G, fx%GV, fx%US)
  do j=js,je ; do i=is,ie
    ! Where both faces are open this is the mean of the two faces, which are at i-1 and i
    if ((fx%G%mask2dCu(i-1,j) > 0.0) .and. (fx%G%mask2dCu(i,j) > 0.0)) &
      call check_real(error, u_h(i,j,2) * fx%US%L_T_to_m_s, 0.1 * (real(i) - 0.5), thr=1.0e-13, &
                      more="u at h points is the mean of the two faces")
    if ((fx%G%mask2dCv(i,j-1) > 0.0) .and. (fx%G%mask2dCv(i,j) > 0.0)) &
      call check_real(error, v_h(i,j,2) * fx%US%L_T_to_m_s, 0.05 * (real(j) - 0.5), thr=1.0e-13, &
                      more="v at h points is the mean of the two faces")
  enddo ; enddo
  call clean_up_state(st)
  call test_fixture_end(fx)
end subroutine test_uv_at_h

!> With symmetric exchange between layers, the thickness-weighted sum of the velocities at tracer points is the
!! same as without exchange, while a profile that varies with depth is smoothed, and a uniform profile stays uniform.
subroutine test_uv_at_h_mixing(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dia_state), target :: st ! The state
  real, allocatable :: u(:,:,:), v(:,:,:) ! The velocities on the faces [L T-1 ~> m s-1]
  real, allocatable :: u_h(:,:,:), v_h(:,:,:) ! The velocities at tracer points [L T-1 ~> m s-1]
  real, allocatable :: u_0(:,:,:), v_0(:,:,:) ! The velocities at tracer points without mixing [L T-1 ~> m s-1]
  real, allocatable :: ea(:,:,:), eb(:,:,:) ! Entrainment from above and below [H ~> m or kg m-2]
  real :: e_k ! The exchange across an interface [H ~> m or kg m-2]
  integer :: i, j, k, is, ie, js, je, nz

  call test_fixture_init(fx, "diaaux_uv_at_h_mix", eos_lines)
  call set_up_state(fx, st)
  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec ; nz = fx%GV%ke
  allocate(u(fx%G%IsdB:fx%G%IedB, fx%G%jsd:fx%G%jed, nz), source=0.0)
  allocate(v(fx%G%isd:fx%G%ied, fx%G%JsdB:fx%G%JedB, nz), source=0.0)
  allocate(u_h(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, nz), source=0.0)
  allocate(v_h(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, nz), source=0.0)
  allocate(u_0(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, nz), source=0.0)
  allocate(v_0(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, nz), source=0.0)
  allocate(ea(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, nz), source=0.0)
  allocate(eb(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, nz), source=0.0)
  do k=1,nz-1
    e_k = (3.0 + real(k)) * fx%GV%m_to_H
    ea(:,:,k+1) = e_k ; eb(:,:,k) = e_k
  enddo
  do k=1,nz
    u(:,:,k) = (0.1*real(k) + 0.01*real(k)**2) * fx%US%m_s_to_L_T
    v(:,:,k) = (-0.2 + 0.05*real(k)) * fx%US%m_s_to_L_T
  enddo
  call find_uv_at_h(u, v, st%h, u_0, v_0, fx%G, fx%GV, fx%US)
  call find_uv_at_h(u, v, st%h, u_h, v_h, fx%G, fx%GV, fx%US, ea, eb)
  do j=js,je ; do i=is,ie
    call check_real(error, sum(st%h(i,j,:)*u_h(i,j,:)), sum(st%h(i,j,:)*u_0(i,j,:)), &
                    thr=rel_tol*abs(sum(st%h(i,j,:)*u_0(i,j,:))), more="vertical mixing conserves the u transport")
    call check_real(error, sum(st%h(i,j,:)*v_h(i,j,:)), sum(st%h(i,j,:)*v_0(i,j,:)), &
                    thr=rel_tol*abs(sum(st%h(i,j,:)*v_0(i,j,:))), more="vertical mixing conserves the v transport")
  enddo ; enddo
  call check(error, abs(u_h(is,js,1) - u_0(is,js,1)) > 1.0e-3*abs(u_0(is,js,1)), more="vertical mixing smooths u")
  call check(error, abs(u_h(is,js,nz) - u_0(is,js,nz)) > 1.0e-3*abs(u_0(is,js,nz)), &
                    more="vertical mixing smooths u at depth")
  call clean_up_state(st)
  call test_fixture_end(fx)
end subroutine test_uv_at_h_mixing

! ----------------------------------------------------------------------------------------------------------------
!  Surface fluxes
! ----------------------------------------------------------------------------------------------------------------

!> Set up the state, fluxes, control structure and optics for a test of the boundary fluxes, with no forcing
subroutine set_up_fluxes(fx, fs, ePBL)
  type(test_fixture_type), target, intent(inout) :: fx !< The model setup, with the parameters of the test
  type(flux_setup), target, intent(inout) :: fs !< The setup, which is allocated here
  logical,       optional, intent(in)    :: ePBL !< If true, initialize as though ePBL is used

  call set_up_state(fx, fs%st)
  call allocate_forcing_type(fx%G, fs%fluxes, water=.true., heat=.true., salt=.true.)
  if (present(ePBL)) then
    call init_aux(fx, fs%CS, ePBL=ePBL)
  else
    call init_aux(fx, fs%CS)
  endif
  call opacity_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, fs%OCS, fs%optics)
end subroutine set_up_fluxes

!> Release the memory of a setup for the boundary fluxes
subroutine tear_down_fluxes(fs)
  type(flux_setup), intent(inout) :: fs !< The setup

  call clean_up_state(fs%st)
  call deallocate_forcing_type(fs%fluxes)
  call diabatic_aux_end(fs%CS)
  call opacity_end(fs%OCS, fs%optics)
end subroutine tear_down_fluxes

!> Apply the surface fluxes of a setup for one time step of dt_s, with no optional outputs
subroutine apply_fluxes(fx, fs, nsw, aggregate, evap_cfl, min_depth)
  type(test_fixture_type), intent(in)    :: fx !< The model setup
  type(flux_setup), target, intent(inout) :: fs !< The setup
  integer,                 intent(in)    :: nsw !< The number of bands of penetrating shortwave radiation
  logical,                 intent(in)    :: aggregate !< If true, aggregate the water fluxes
  real,                    intent(in)    :: evap_cfl !< The largest fraction of a layer that can be evaporated [nondim]
  real,                    intent(in)    :: min_depth !< The smallest depth over which fluxes are applied [m]
  type(optics_type), pointer :: optics_p ! A pointer to the optics

  optics_p => fs%optics
  call applyBoundaryFluxesInOut(fs%CS, fx%G, fx%GV, fx%US, dt_s*fx%US%s_to_T, fs%fluxes, optics_p, nsw, fs%st%h, &
                                fs%st%tv, aggregate, evap_cfl, min_depth*fx%GV%m_to_H, MLD_h=no_MLD)
end subroutine apply_fluxes

!> The surface heat flux of 100 W m-2 times the time step, divided by the heat capacity of a column of the Boussinesq
!! reference density [degC m]
real function heating_degC_m(fx, Q_W_m2)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  real,                    intent(in) :: Q_W_m2 !< The surface heat flux [W m-2]

  heating_degC_m = Q_W_m2 * dt_s / (Cp_mks * rho0_mks(fx))
end function heating_degC_m

!> Heating of the top layer by a surface heat flux with no penetrating shortwave radiation warms only that layer, by
!! the flux times the time step divided by its heat capacity.  Zero fluxes change nothing.
subroutine test_fluxes_heat(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(flux_setup), target :: fs ! The state, fluxes and control structure
  real, allocatable :: T0(:,:,:) ! The initial temperature [C ~> degC]
  real :: heat0 ! The initial heat content of a column [Q R Z ~> J m-2]
  integer :: i, j, k, is, js

  call test_fixture_init(fx, "diaaux_flux_heat", [ eos_lines, optics_lines ])
  call set_up_fluxes(fx, fs)
  is = fx%G%isc ; js = fx%G%jsc
  T0 = fs%st%tv%T

  call apply_fluxes(fx, fs, 0, .false., 0.1, 0.001)
  do k=1,fx%GV%ke
    call check_real(error, fs%st%tv%T(is,js,k) * fx%US%C_to_degC, T0(is,js,k) * fx%US%C_to_degC, thr=1.0e-12, &
                    more="zero fluxes leave the temperature unchanged")
    call check_real(error, fs%st%h(is,js,k) * fx%GV%H_to_m, layer_m, thr=1.0e-13, &
                    more="zero fluxes leave the thickness unchanged")
  enddo

  fs%fluxes%lw(:,:) = 80.0 * fx%US%W_m2_to_QRZ_T
  fs%fluxes%sens(:,:) = 15.0 * fx%US%W_m2_to_QRZ_T
  fs%fluxes%latent(:,:) = 5.0 * fx%US%W_m2_to_QRZ_T
  heat0 = col_heat(fx, fs%st, is, js)
  call apply_fluxes(fx, fs, 0, .false., 0.1, 0.001)
  call check_real(error, (fs%st%tv%T(is,js,1) - T0(is,js,1)) * fx%US%C_to_degC, heating_degC_m(fx, 100.0) / layer_m, &
                  thr=1.0e-12, more="the top layer warms by the surface flux over its heat capacity [degC]")
  do k=2,fx%GV%ke ; do j=js,fx%G%jec ; do i=is,fx%G%iec
    call check_real(error, fs%st%tv%T(i,j,k) * fx%US%C_to_degC, T0(i,j,k) * fx%US%C_to_degC, thr=1.0e-12, &
                    more="layers below the top are not heated without penetrating shortwave")
  enddo ; enddo ; enddo
  call check_real(error, col_heat(fx, fs%st, is, js) - heat0, &
                  100.0 * fx%US%W_m2_to_QRZ_T * (dt_s * fx%US%s_to_T), thr=1.0e-10 * abs(100.0*fx%US%W_m2_to_QRZ_T), &
                  more="the column heat increases by the surface flux times the time step")
  call check_real(error, fs%fluxes%netMassOut(is,js), 0.0, thr=0.0, more="no mass leaves the ocean")
  call check_real(error, fs%st%h(is,js,1) * fx%GV%H_to_m, layer_m, thr=1.0e-13, more="heating does not change h")
  call tear_down_fluxes(fs)
  call test_fixture_end(fx)
end subroutine test_fluxes_heat

!> If the top layer is thinner than the minimum forcing depth, only the fraction h / minimum_depth of the heating
!! goes into it and the rest is applied to the next layer.
subroutine test_fluxes_thin_top(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(flux_setup), target :: fs ! The state, fluxes and control structure
  real, allocatable :: T0(:,:,:) ! The initial temperature [C ~> degC]
  integer :: is, js

  call test_fixture_init(fx, "diaaux_flux_thin", [ eos_lines, optics_lines ])
  call set_up_fluxes(fx, fs)
  is = fx%G%isc ; js = fx%G%jsc
  fs%st%h(:,:,1) = 0.5 * fx%GV%m_to_H
  T0 = fs%st%tv%T
  fs%fluxes%lw(:,:) = 100.0 * fx%US%W_m2_to_QRZ_T
  call apply_fluxes(fx, fs, 0, .false., 0.1, 1.0)
  ! The first layer, which is half as thick as the 1 m minimum depth, receives half of the heating.
  call check_real(error, (fs%st%tv%T(is,js,1) - T0(is,js,1)) * fx%US%C_to_degC, 0.5 * heating_degC_m(fx, 100.0) / 0.5, &
                  thr=1.0e-12, more="the thin top layer receives its share of the heating [degC]")
  call check_real(error, (fs%st%tv%T(is,js,2) - T0(is,js,2)) * fx%US%C_to_degC, &
                  0.5 * heating_degC_m(fx, 100.0) / layer_m, thr=1.0e-12, &
                  more="the second layer receives the rest of the heating [degC]")
  call check_real(error, (fs%st%tv%T(is,js,3) - T0(is,js,3)) * fx%US%C_to_degC, 0.0, thr=1.0e-12, &
                  more="the third layer is not heated")
  call tear_down_fluxes(fs)
  call test_fixture_end(fx)
end subroutine test_fluxes_thin_top

!> Precipitation, condensation and runoff enter the top layer at its temperature and dilute its salinity, and
!! evaporation removes water from the top layer at its temperature and concentrates its salt.  In each case the
!! column mass changes by the net water flux times the time step and the column salt is unchanged.  Treating the
!! water fluxes in aggregate gives the same result.
subroutine test_fluxes_water(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(flux_setup), target :: fs ! The state, fluxes and control structure
  real :: dh_P ! The thickness of water that is added in column 1 [m]
  real :: dh_E ! The thickness of water that is removed in column 2 [m]
  real :: salt0(4), mass0(4) ! The column salt [S H ~> ppt m or ppt kg m-2] and mass [R Z ~> kg m-2]
  real, allocatable :: h_sep(:,:,:), T_sep(:,:,:), S_sep(:,:,:)
                         ! The thicknesses, temperatures and salinities from treating the water separately
  real :: S_exp ! The expected salinity [ppt]
  integer :: i, k, is, js

  call test_fixture_init(fx, "diaaux_flux_water", [ eos_lines, optics_lines ])
  call set_up_fluxes(fx, fs)
  is = fx%G%isc ; js = fx%G%jsc
  ! Column 1 has precipitation (liquid, frozen and virtual).  Column 2 has evaporation.  Column 3 has both.
  fs%fluxes%lprec(is,:) = 0.10 * fx%US%kg_m3_to_R * fx%US%m_to_Z * fx%US%T_to_s
  fs%fluxes%fprec(is,:) = 0.04 * fx%US%kg_m3_to_R * fx%US%m_to_Z * fx%US%T_to_s
  fs%fluxes%vprec(is,:) = 0.02 * fx%US%kg_m3_to_R * fx%US%m_to_Z * fx%US%T_to_s
  fs%fluxes%evap(is+1,:) = -0.16 * fx%US%kg_m3_to_R * fx%US%m_to_Z * fx%US%T_to_s
  fs%fluxes%lprec(is+2,:) = 0.10 * fx%US%kg_m3_to_R * fx%US%m_to_Z * fx%US%T_to_s
  fs%fluxes%evap(is+2,:) = -0.04 * fx%US%kg_m3_to_R * fx%US%m_to_Z * fx%US%T_to_s
  do i=is,is+3 ; salt0(i-is+1) = col_salt(fx, fs%st, i, js) ; mass0(i-is+1) = col_mass(fx, fs%st, i, js) ; enddo
  h_sep = fs%st%h
  dh_P = 0.16 * dt_s / rho0_mks(fx) ; dh_E = 0.16 * dt_s / rho0_mks(fx)

  call apply_fluxes(fx, fs, 0, .false., 0.1, 0.001)
  call check_real(error, fs%st%h(is,js,1) * fx%GV%H_to_m, layer_m + dh_P, thr=1.0e-12, &
                  more="precipitation thickens the top layer by P dt / rho0 [m]")
  call check_real(error, fs%st%h(is+1,js,1) * fx%GV%H_to_m, layer_m - dh_E, thr=1.0e-12, &
                  more="evaporation thins the top layer by E dt / rho0 [m]")
  call check_real(error, fs%st%h(is+2,js,1) * fx%GV%H_to_m, layer_m + 0.06 * dt_s / rho0_mks(fx), thr=1.0e-12, &
                  more="net precipitation and evaporation thicken the top layer by the net [m]")
  call check_real(error, fs%st%h(is+3,js,1) * fx%GV%H_to_m, layer_m, thr=1.0e-13, more="no water flux, no change")
  do i=is,is+3
    call check_real(error, col_mass(fx, fs%st, i, js) - mass0(i-is+1), &
                    fs%st%h(i,js,1) * fx%GV%H_to_RZ - layer_m * fx%GV%m_to_H * fx%GV%H_to_RZ, thr=1.0e-10*mass0(1), &
                    more="only the top layer changes thickness")
    call check_real(error, col_salt(fx, fs%st, i, js), salt0(i-is+1), thr=rel_tol*salt0(i-is+1), &
                    more="water fluxes conserve the column salt")
  enddo
  S_exp = S_ref * layer_m / (layer_m + dh_P)
  call check_real(error, fs%st%tv%S(is,js,1) * fx%US%S_to_ppt, S_exp, thr=1.0e-11, &
                  more="precipitation dilutes the surface salinity [ppt]")
  S_exp = S_ref * layer_m / (layer_m - dh_E)
  call check_real(error, fs%st%tv%S(is+1,js,1) * fx%US%S_to_ppt, S_exp, thr=1.0e-11, &
                  more="evaporation concentrates the surface salinity [ppt]")
  do i=is,is+2
    call check_real(error, fs%st%tv%T(i,js,1) * fx%US%C_to_degC, 12.0, thr=1.0e-11, &
                    more="water enters and leaves at the surface temperature [degC]")
    do k=2,fx%GV%ke
      call check_real(error, fs%st%tv%S(i,js,k) * fx%US%S_to_ppt, S_ref, thr=1.0e-13, &
                        more="deeper layers are untouched")
    enddo
  enddo
  call check_real(error, fs%st%tv%TempxPmE(is,js) * (fx%US%C_to_degC * fx%US%R_to_kg_m3 * fx%US%Z_to_m), &
                  12.0 * 0.16 * dt_s, thr=1.0e-9 * 12.0 * 0.16 * dt_s, &
                  more="TempxPmE accumulates the temperature times the water added [degC kg m-2]")
  call check_real(error, fs%st%tv%TempxPmE(is+1,js) * (fx%US%C_to_degC * fx%US%R_to_kg_m3 * fx%US%Z_to_m), &
                  -12.0 * 0.16 * dt_s, thr=1.0e-9 * 12.0 * 0.16 * dt_s, &
                  more="TempxPmE accumulates the temperature times the water removed [degC kg m-2]")
  call check_real(error, fs%fluxes%netMassOut(is+1,js) * fx%GV%H_to_m, -dh_E, thr=1.0e-12, &
                  more="the mass leaving the ocean is recorded in the fluxes [m]")
  call check_real(error, fs%fluxes%netMassIn(is,js) * fx%GV%H_to_m, dh_P, thr=1.0e-12, &
                  more="the mass entering the ocean is recorded in the fluxes [m]")
  T_sep = fs%st%tv%T ; S_sep = fs%st%tv%S ; h_sep = fs%st%h
  call tear_down_fluxes(fs)
  call test_fixture_end(fx)

  ! Aggregating the water fluxes gives the same result for these fluxes, which have one sign in each column
  ! or can be combined without changing the state.
  call test_fixture_init(fx, "diaaux_flux_water_agg", [ eos_lines, optics_lines ])
  call set_up_fluxes(fx, fs)
  fs%fluxes%lprec(is,:) = 0.10 * fx%US%kg_m3_to_R * fx%US%m_to_Z * fx%US%T_to_s
  fs%fluxes%fprec(is,:) = 0.04 * fx%US%kg_m3_to_R * fx%US%m_to_Z * fx%US%T_to_s
  fs%fluxes%vprec(is,:) = 0.02 * fx%US%kg_m3_to_R * fx%US%m_to_Z * fx%US%T_to_s
  fs%fluxes%evap(is+1,:) = -0.16 * fx%US%kg_m3_to_R * fx%US%m_to_Z * fx%US%T_to_s
  fs%fluxes%lprec(is+2,:) = 0.10 * fx%US%kg_m3_to_R * fx%US%m_to_Z * fx%US%T_to_s
  fs%fluxes%evap(is+2,:) = -0.04 * fx%US%kg_m3_to_R * fx%US%m_to_Z * fx%US%T_to_s
  call apply_fluxes(fx, fs, 0, .true., 0.1, 0.001)
  do i=is,is+3 ; do k=1,fx%GV%ke
    call check_real(error, fs%st%h(i,js,k) * fx%GV%H_to_m, h_sep(i,js,k) * fx%GV%H_to_m, thr=1.0e-11, &
                    more="aggregated water fluxes give the same thicknesses [m]")
    call check_real(error, fs%st%tv%S(i,js,k) * fx%US%S_to_ppt, S_sep(i,js,k) * fx%US%S_to_ppt, thr=1.0e-11, &
                    more="aggregated water fluxes give the same salinities [ppt]")
    call check_real(error, fs%st%tv%T(i,js,k) * fx%US%C_to_degC, T_sep(i,js,k) * fx%US%C_to_degC, thr=1.0e-11, &
                    more="aggregated water fluxes give the same temperatures [degC]")
  enddo ; enddo
  call tear_down_fluxes(fs)
  call test_fixture_end(fx)
end subroutine test_fluxes_water

!> Evaporation that would remove more than the CFL limit of a layer takes the rest from the layers below, and when
!! even all of the layers cannot supply it the surplus is dropped (the "mass created" warning, which is silenced
!! here as it is with ePBL).  Fluxes over land are ignored when IGNORE_FLUXES_OVER_LAND is true.
subroutine test_fluxes_cfl(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(flux_setup), target :: fs ! The state, fluxes and control structure
  real :: expected_h(5) ! The expected layer thicknesses of the first column [m]
  real :: removed ! The thickness removed from the first column [m]
  real :: mask_save ! The land mask that is restored [nondim]
  integer :: k, is, js

  call test_fixture_init(fx, "diaaux_flux_cfl", [ eos_lines, optics_lines, [ character(len=60) :: &
      'IGNORE_FLUXES_OVER_LAND = True' ] ])
  call set_up_fluxes(fx, fs, ePBL=.true.)
  is = fx%G%isc ; js = fx%G%jsc
  ! Column 1 loses 5 m, column 2 would lose 15 m, which is more than the 10 m that the layers can supply at a CFL
  ! limit of 0.1, and column 3 is land.
  fs%fluxes%evap(is,:) = -5.0 * rho0_mks(fx) / dt_s * fx%US%kg_m3_to_R * fx%US%m_to_Z * fx%US%T_to_s
  fs%fluxes%evap(is+1,:) = -15.0 * rho0_mks(fx) / dt_s * fx%US%kg_m3_to_R * fx%US%m_to_Z * fx%US%T_to_s
  fs%fluxes%evap(is+2,:) = -5.0 * rho0_mks(fx) / dt_s * fx%US%kg_m3_to_R * fx%US%m_to_Z * fx%US%T_to_s
  mask_save = fx%G%mask2dT(is+2,js) ; fx%G%mask2dT(is+2,js) = 0.0
  call apply_fluxes(fx, fs, 0, .false., 0.1, 0.001)
  fx%G%mask2dT(is+2,js) = mask_save

  ! A CFL limit of 0.1 removes 2 m, 2 m and 1 m from the top three layers.
  expected_h(:) = [18.0, 18.0, 19.0, 20.0, 20.0]
  do k=1,5
    call check_real(error, fs%st%h(is,js,k) * fx%GV%H_to_m, expected_h(k), thr=1.0e-11, &
                    more="evaporation is limited to the CFL fraction of each layer [m]")
    call check_real(error, fs%st%tv%S(is,js,k) * fx%US%S_to_ppt, S_ref * layer_m / expected_h(k), thr=1.0e-10, &
                    more="the salt is conserved layer by layer [ppt]")
    call check_real(error, fs%st%h(is+1,js,k) * fx%GV%H_to_m, 18.0, thr=1.0e-11, &
                    more="when the layers cannot supply the evaporation each loses its limit [m]")
    call check_real(error, fs%st%h(is+2,js,k) * fx%GV%H_to_m, layer_m, thr=1.0e-13, &
                    more="land points are not changed")
  enddo
  removed = 2.0*12.0 + 2.0*10.0 + 1.0*8.0
  call check_real(error, fs%st%tv%TempxPmE(is,js) * (fx%US%C_to_degC * fx%US%R_to_kg_m3 * fx%US%Z_to_m), &
                  -removed * rho0_mks(fx), thr=1.0e-9*removed*rho0_mks(fx), &
                  more="TempxPmE records the temperature of each layer that loses water [degC kg m-2]")
  call check_real(error, fs%fluxes%netMassOut(is+2,js), 0.0, thr=0.0, more="no mass is recorded over land")
  call tear_down_fluxes(fs)
  call test_fixture_end(fx)
end subroutine test_fluxes_cfl

!> When fluxes over land are not ignored, evaporation that exceeds what the layers can supply in every column is
!! reported as a number of groundings (more of them than the five that are listed in the warnings).  The layers lose
!! their CFL limit, and the surplus that was not removed is recorded as the mass created in each column.
subroutine test_fluxes_grounding(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(flux_setup), target :: fs ! The state, fluxes and control structure
  integer :: i, j, k, is, ie, js, je

  call test_fixture_init(fx, "diaaux_flux_ground", [ eos_lines, optics_lines ])
  call set_up_fluxes(fx, fs, ePBL=.true.)
  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
  call check(error, (ie-is+1)*(je-js+1) > 5, more="the grid has more columns than the listed groundings")
  call check(error, .not.fs%CS%ignore_fluxes_over_land, more="fluxes over land are not ignored")
  fs%fluxes%evap(:,:) = -15.0 * rho0_mks(fx) / dt_s * fx%US%kg_m3_to_R * fx%US%m_to_Z * fx%US%T_to_s
  call apply_fluxes(fx, fs, 0, .false., 0.1, 0.001)
  do j=js,je ; do i=is,ie
    do k=1,5
      call check_real(error, fs%st%h(i,j,k) * fx%GV%H_to_m, 18.0, thr=1.0e-11, &
                      more="each layer loses its CFL limit when the layers cannot supply the evaporation [m]")
    enddo
  enddo ; enddo
  if (fs%CS%id_createdH > 0) then
    call check_real(error, fs%CS%createdH(is,js) * fx%GV%H_to_m * fx%US%s_to_T, 5.0 / dt_s, thr=1.0e-9/dt_s, &
                    more="the surplus of 5 m is recorded as created mass [m s-1]")
    call check_real(error, fs%CS%createdH(ie,je) * fx%GV%H_to_m * fx%US%s_to_T, 5.0 / dt_s, thr=1.0e-9/dt_s, &
                    more="the surplus is recorded in the last column [m s-1]")
  endif
  call tear_down_fluxes(fs)
  call test_fixture_end(fx)
end subroutine test_fluxes_grounding

!> A salt flux into the ocean raises the salinity of the top layer by the flux over the layer thickness.  A flux
!! that removes salt cannot remove more than SALT_EXTRACTION_LIMIT of the salt of a layer, and what is left is taken
!! from the layers below.
subroutine test_fluxes_salt(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(flux_setup), target :: fs ! The state, fluxes and control structure
  real :: F_neg ! The salt flux that removes 1.4 times the salt of the top layer [R Z T-1 ~> kg m-2 s-1]
  real :: salt0 ! The initial salt of the first column [S H ~> ppt m or ppt kg m-2]
  integer :: k, is, js

  call test_fixture_init(fx, "diaaux_flux_salt", [ eos_lines, optics_lines, [ character(len=60) :: &
      'SALT_EXTRACTION_LIMIT = 0.5' ] ])
  call set_up_fluxes(fx, fs)
  is = fx%G%isc ; js = fx%G%jsc
  salt0 = col_salt(fx, fs%st, is, js)
  fs%fluxes%salt_flux(is,:) = 1.0e-4 * fx%US%kg_m3_to_R * fx%US%m_to_Z * fx%US%T_to_s
  F_neg = -1.4 * (fs%st%h(is,js,1) * fs%st%tv%S(is,js,1)) / &
          ((1000.0 * fx%US%ppt_to_S) * (dt_s * fx%US%s_to_T) * fx%GV%RZ_to_H)
  fs%fluxes%salt_flux(is+1,:) = F_neg
  call apply_fluxes(fx, fs, 0, .false., 0.1, 0.001)
  call check_real(error, (fs%st%tv%S(is,js,1) - S_ref * fx%US%ppt_to_S) * fx%US%S_to_ppt, &
                  1000.0 * 1.0e-4 * dt_s / (rho0_mks(fx) * layer_m), thr=1.0e-11, &
                  more="a salt flux raises the salinity of the top layer by F dt / (rho0 h) [ppt]")
  do k=2,fx%GV%ke
    call check_real(error, fs%st%tv%S(is,js,k) * fx%US%S_to_ppt, S_ref, thr=1.0e-13, &
                    more="deeper layers do not change with a salt input")
  enddo
  call check_real(error, (col_salt(fx, fs%st, is, js) - salt0) * fx%US%S_to_ppt * fx%GV%H_to_m, &
                  1000.0 * 1.0e-4 * dt_s / rho0_mks(fx), thr=1.0e-11, &
                  more="the column salt increases by the salt flux times the time step [ppt m]")
  call check_real(error, fs%st%tv%S(is+1,js,1) * fx%US%S_to_ppt, 0.5 * S_ref, thr=1.0e-10, &
                  more="the top layer loses at most half of its salt")
  call check_real(error, fs%st%tv%S(is+1,js,2) * fx%US%S_to_ppt, 0.5 * S_ref, thr=1.0e-10, &
                  more="the second layer loses half of its salt")
  call check_real(error, fs%st%tv%S(is+1,js,3) * fx%US%S_to_ppt, 0.6 * S_ref, thr=1.0e-10, &
                  more="the third layer loses the remainder (0.4 of its salt)")
  call check_real(error, fs%st%tv%S(is+1,js,4) * fx%US%S_to_ppt, S_ref, thr=1.0e-12, &
                    more="the fourth layer is unchanged")
  call tear_down_fluxes(fs)
  call test_fixture_end(fx)
end subroutine test_fluxes_salt

!> Runoff and calving that come with their own heat content enter at that temperature, so the top layer ends at the
!! mass-weighted mean of its own temperature and those of the runoff and calving.
subroutine test_fluxes_runoff(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(flux_setup), target :: fs ! The state, fluxes and control structure
  real :: dh_l, dh_f ! The thickness of the liquid runoff and calving [m]
  real :: unit_flux ! A conversion from kg m-2 s-1 to the internal flux units [R Z T-1 kg-1 m2 s]
  integer :: is, js

  call test_fixture_init(fx, "diaaux_flux_runoff", [ eos_lines, optics_lines, [ character(len=60) :: &
      'USE_RIVER_HEAT_CONTENT = True', 'USE_CALVING_HEAT_CONTENT = True' ] ])
  call set_up_fluxes(fx, fs)
  is = fx%G%isc ; js = fx%G%jsc
  unit_flux = fx%US%kg_m3_to_R * fx%US%m_to_Z * fx%US%T_to_s
  fs%fluxes%lrunoff(:,:) = 0.2 * unit_flux ; fs%fluxes%frunoff(:,:) = 0.1 * unit_flux
  ! The runoff is at 2 degC and the calving is at -10 degC.
  fs%fluxes%heat_content_lrunoff(:,:) = fs%fluxes%lrunoff(:,:) * fs%st%tv%C_p * (2.0 * fx%US%degC_to_C)
  fs%fluxes%heat_content_frunoff(:,:) = fs%fluxes%frunoff(:,:) * fs%st%tv%C_p * (-10.0 * fx%US%degC_to_C)
  dh_l = 0.2 * dt_s / rho0_mks(fx) ; dh_f = 0.1 * dt_s / rho0_mks(fx)
  call apply_fluxes(fx, fs, 0, .false., 0.1, 0.001)
  call check_real(error, fs%st%h(is,js,1) * fx%GV%H_to_m, layer_m + dh_l + dh_f, thr=1.0e-11, &
                  more="runoff and calving thicken the top layer [m]")
  call check_real(error, fs%st%tv%T(is,js,1) * fx%US%C_to_degC, &
                  (layer_m*12.0 + dh_l*2.0 + dh_f*(-10.0)) / (layer_m + dh_l + dh_f), thr=1.0e-10, &
                  more="the top layer is the mean of its water and the runoff and calving [degC]")
  call check_real(error, fs%st%tv%T(is,js,2) * fx%US%C_to_degC, 10.0, thr=1.0e-12, more="the second layer is unchanged")
  call tear_down_fluxes(fs)
  call test_fixture_end(fx)
end subroutine test_fluxes_runoff

!> The shortwave radiation that penetrates is absorbed exponentially, with a scale of 30 m here, layer by layer,
!! and what reaches the bottom is spread uniformly over the thick layers.  The nonpenetrating part and the other
!! heat fluxes warm the top layer.  The temperature does not depend on whether the mixing energy is requested, and
!! the energy requirement of the top layer is that of the documented expressions.
subroutine test_fluxes_pen_sw(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(flux_setup), target :: fs ! The state, fluxes and control structure
  type(tracer_flow_control_CS), pointer :: tfc => NULL() ! No tracer flow control structure is needed
  type(optics_type), pointer :: optics_p ! A pointer to the optics
  real, allocatable :: T0(:,:,:), T_noe(:,:,:), cTKE(:,:,:), dSV_dT(:,:,:), dSV_dS(:,:,:)
                         ! The initial temperature [C ~> degC], the temperature without the energetics calculation
                         ! [C ~> degC], and the energetics [R Z3 T-2 ~> J m-2] and specific volume derivatives
  real :: pen, nonpen ! The penetrating and non-penetrating heating [degC m]
  real :: L_pen, z_top, z_bot, dT_exp, rho1, dSVdT_mks, od, TKE_exp, heat0
  integer :: k, is, js, nsw

  call test_fixture_init(fx, "diaaux_flux_pensw", [ eos_lines, optics_lines ])
  call set_up_fluxes(fx, fs)
  is = fx%G%isc ; js = fx%G%jsc
  fs%fluxes%sw(:,:) = 200.0 * fx%US%W_m2_to_QRZ_T
  fs%fluxes%lw(:,:) = -50.0 * fx%US%W_m2_to_QRZ_T
  optics_p => fs%optics
  call set_pen_shortwave(optics_p, fs%fluxes, fx%G, fx%GV, fx%US, fs%CS, fs%OCS, tfc)
  nsw = optics_nbands(optics_p)
  call check(error, nsw == 1, more="there is one band of penetrating shortwave radiation")
  call check_real(error, fs%optics%sw_pen_band(1,is,js) * fx%US%QRZ_T_to_W_m2, 0.6 * 200.0, thr=1.0e-10, &
                  more="set_pen_shortwave sets the penetrating flux to PEN_SW_FRAC times the total [W m-2]")
  T0 = fs%st%tv%T ; heat0 = col_heat(fx, fs%st, is, js)
  allocate(cTKE(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=0.0)
  allocate(dSV_dT(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=0.0)
  allocate(dSV_dS(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=0.0)
  call applyBoundaryFluxesInOut(fs%CS, fx%G, fx%GV, fx%US, dt_s*fx%US%s_to_T, fs%fluxes, optics_p, nsw, fs%st%h, &
                                fs%st%tv, .false., 0.1, 0.001*fx%GV%m_to_H, cTKE, dSV_dT, dSV_dS, MLD_h=no_MLD)
  T_noe = fs%st%tv%T

  L_pen = 30.0
  pen = heating_degC_m(fx, 0.6*200.0) ; nonpen = heating_degC_m(fx, 0.4*200.0 - 50.0)
  do k=1,fx%GV%ke
    z_top = real(k-1) * layer_m ; z_bot = real(k) * layer_m
    dT_exp = pen * (exp(-z_top/L_pen) - exp(-z_bot/L_pen)) / layer_m + pen * exp(-5.0*layer_m/L_pen) / (5.0*layer_m)
    if (k == 1) dT_exp = dT_exp + nonpen / layer_m
    call check_real(error, (fs%st%tv%T(is,js,k) - T0(is,js,k)) * fx%US%C_to_degC, dT_exp, thr=1.0e-10, &
                    more="layer heating follows the exponential absorption of shortwave radiation [degC]")
  enddo
  call check_real(error, col_heat(fx, fs%st, is, js) - heat0, &
                  (200.0 - 50.0) * fx%US%W_m2_to_QRZ_T * (dt_s * fx%US%s_to_T), &
                  thr=1.0e-9 * 150.0 * fx%US%W_m2_to_QRZ_T, more="all of the shortwave and other heat is absorbed")

  ! The specific volume derivatives of the linear equation of state are -d(rho)/dT / rho**2 and -d(rho)/dS / rho**2.
  rho1 = 1000.0 - 0.2*(T0(is,js,1)*fx%US%C_to_degC) + 0.8*S_ref
  dSVdT_mks = 0.2 / rho1**2
  call check_real(error, dSV_dT(is,js,1) * (fx%US%kg_m3_to_R * fx%US%degC_to_C), dSVdT_mks, &
                  thr=1.0e-10*dSVdT_mks, more="dSV_dT from the linear equation of state [m3 kg-1 degC-1]")
  call check_real(error, dSV_dS(is,js,1) * (fx%US%kg_m3_to_R * fx%US%ppt_to_S), -0.8 / rho1**2, &
                  thr=1.0e-10*0.8/rho1**2, more="dSV_dS from the linear equation of state [m3 kg-1 ppt-1]")
  ! The mixing energy of the top layer has the non-penetrating heating applied at the surface and the penetrating
  ! heating spread with an exponential profile, each lowering the energy by a multiple of heat * dSV_dT * h * g.
  od = layer_m / L_pen
  TKE_exp = -0.5 * g_mks(fx) * rho0_mks(fx)**2 * layer_m * dSVdT_mks * &
            (nonpen + pen * (1.0 - exp(-od)) * (od*(1.0 + exp(-od)) - 2.0*(1.0 - exp(-od))) / (od*(1.0 - exp(-od))))
  call check_real(error, cTKE(is,js,1) * (fx%US%R_to_kg_m3 * fx%US%Z_to_m**3 * fx%US%s_to_T**2), TKE_exp, &
                  thr=1.0e-9*abs(TKE_exp), more="mixing energy of the top layer [J m-2]")

  ! Without the energetics, the temperatures are the same.
  fs%st%tv%T(:,:,:) = T0(:,:,:)
  fs%st%h(:,:,:) = layer_m * fx%GV%m_to_H
  call applyBoundaryFluxesInOut(fs%CS, fx%G, fx%GV, fx%US, dt_s*fx%US%s_to_T, fs%fluxes, optics_p, nsw, fs%st%h, &
                                fs%st%tv, .false., 0.1, 0.001*fx%GV%m_to_H, MLD_h=no_MLD)
  do k=1,fx%GV%ke
    call check_real(error, fs%st%tv%T(is,js,k) * fx%US%C_to_degC, T_noe(is,js,k) * fx%US%C_to_degC, thr=1.0e-12, &
                    more="the energetics calculation does not change the temperature [degC]")
  enddo
  ! Without a shortwave field there is no forcing at all.
  deallocate(fs%fluxes%sw) ; nullify(fs%fluxes%sw)
  T0 = fs%st%tv%T
  call apply_fluxes(fx, fs, nsw, .false., 0.1, 0.001)
  call check_real(error, fs%st%tv%T(is,js,1) * fx%US%C_to_degC, T0(is,js,1) * fx%US%C_to_degC, thr=0.0, &
                  more="nothing is applied when the shortwave flux is not associated")
  call tear_down_fluxes(fs)
  call test_fixture_end(fx)
end subroutine test_fluxes_pen_sw

!> The energy needed to mix heat and fresh water that are added at the surface through the top layer is
!! -0.5 h g (dT dSV_dT + dS dSV_dS) with the changes in T and S that the fluxes make, for a layer that is h thick.
subroutine test_fluxes_energetics(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(flux_setup), target :: fs ! The state, fluxes and control structure
  type(optics_type), pointer :: optics_p ! A pointer to the optics
  real, allocatable :: cTKE(:,:,:), dSV_dT(:,:,:), dSV_dS(:,:,:)
                         ! The energetics [R Z3 T-2 ~> J m-2] and specific volume derivatives
  real :: rho1, dSVdT, dSVdS, dh, TKE_exp, gH2
  integer :: k, is, js

  call test_fixture_init(fx, "diaaux_flux_energetics", [ eos_lines, optics_lines ])
  call set_up_fluxes(fx, fs)
  is = fx%G%isc ; js = fx%G%jsc
  fs%fluxes%lw(:,:) = 100.0 * fx%US%W_m2_to_QRZ_T
  fs%fluxes%lprec(:,:) = 0.1 * fx%US%kg_m3_to_R * fx%US%m_to_Z * fx%US%T_to_s
  allocate(cTKE(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=1.0)
  allocate(dSV_dT(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=0.0)
  allocate(dSV_dS(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=0.0)
  optics_p => fs%optics
  allocate(fs%st%tv%p_surf(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.0)
  call applyBoundaryFluxesInOut(fs%CS, fx%G, fx%GV, fx%US, dt_s*fx%US%s_to_T, fs%fluxes, optics_p, 0, fs%st%h, &
                                fs%st%tv, .false., 0.1, 0.001*fx%GV%m_to_H, cTKE, dSV_dT, dSV_dS, MLD_h=no_MLD)
  rho1 = 1000.0 - 0.2*12.0 + 0.8*S_ref
  dSVdT = 0.2 / rho1**2 ; dSVdS = -0.8 / rho1**2
  dh = 0.1 * dt_s / rho0_mks(fx)
  gH2 = g_mks(fx) * rho0_mks(fx)**2
  ! Fresh water added to the top layer (at the temperature of the layer and with no salt) and then heating of the
  ! layer with its new thickness.
  TKE_exp = 0.5 * gH2 * (layer_m * dh) * (S_ref * dSVdS) - &
            0.5 * gH2 * (layer_m + dh) * heating_degC_m(fx, 100.0) * dSVdT
  call check_real(error, cTKE(is,js,1) * (fx%US%R_to_kg_m3 * fx%US%Z_to_m**3 * fx%US%s_to_T**2), TKE_exp, &
                  thr=1.0e-9*abs(TKE_exp), more="mixing energy of heating and precipitation in the top layer [J m-2]")
  do k=2,fx%GV%ke
    call check_real(error, cTKE(is,js,k), 0.0, thr=0.0, more="no mixing energy is needed below the top layer")
  enddo
  call check_real(error, dSV_dT(is,js,3) * (fx%US%kg_m3_to_R * fx%US%degC_to_C), &
                  0.2 / (1000.0 - 0.2*8.0 + 0.8*S_ref)**2, thr=1.0e-10 * 0.2 / rho1**2, &
                  more="dSV_dT of the third layer [m3 kg-1 degC-1]")
  call tear_down_fluxes(fs)
  call test_fixture_end(fx)
end subroutine test_fluxes_energetics

!> Where there is river runoff and DO_RIVERMIX is true, the energy for mixing the runoff down to RIVERMIX_DEPTH is
!! added to the energy requirement of the top layer.
subroutine test_fluxes_rivermix(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(flux_setup), target :: fs ! The state, fluxes and control structure
  type(optics_type), pointer :: optics_p ! A pointer to the optics
  real, allocatable :: cTKE(:,:,:), dSV_dT(:,:,:), dSV_dS(:,:,:)
                         ! The energetics [R Z3 T-2 ~> J m-2] and specific volume derivatives
  real :: rho1, dSVdS, dh, river, mass, runoff
  integer :: is, js

  call test_fixture_init(fx, "diaaux_flux_rivermix", [ eos_lines, optics_lines, [ character(len=60) :: &
      'DO_RIVERMIX = True', 'RIVERMIX_DEPTH = 10.0' ] ])
  call set_up_fluxes(fx, fs, ePBL=.true.)
  is = fx%G%isc ; js = fx%G%jsc
  runoff = 0.02
  fs%fluxes%lrunoff(:,:) = runoff * fx%US%kg_m3_to_R * fx%US%m_to_Z * fx%US%T_to_s
  allocate(cTKE(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=1.0)
  allocate(dSV_dT(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=0.0)
  allocate(dSV_dS(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=0.0)
  optics_p => fs%optics
  call applyBoundaryFluxesInOut(fs%CS, fx%G, fx%GV, fx%US, dt_s*fx%US%s_to_T, fs%fluxes, optics_p, 0, fs%st%h, &
                                fs%st%tv, .false., 0.1, 0.001*fx%GV%m_to_H, cTKE, dSV_dT, dSV_dS, MLD_h=no_MLD)
  rho1 = 1000.0 - 0.2*12.0 + 0.8*S_ref
  dSVdS = -0.8 / rho1**2
  dh = runoff * dt_s / rho0_mks(fx)
  ! The mixing energy of the runoff is -0.5 * depth * dt * g * rho0 * dSV_dS * runoff * S, and the energy to mix
  ! the water that is added to the layer is as for any water that is added at the surface, here with no heating.
  river = -0.5 * 10.0 * dt_s * g_mks(fx) * rho0_mks(fx) * dSVdS * runoff * S_ref
  mass = 0.5 * g_mks(fx) * rho0_mks(fx)**2 * (layer_m * dh) * (S_ref * dSVdS)
  call check_real(error, cTKE(is,js,1) * (fx%US%R_to_kg_m3 * fx%US%Z_to_m**3 * fx%US%s_to_T**2), river + mass, &
                  thr=1.0e-9*abs(river + mass), more="river mixing energy and the energy of the added water [J m-2]")
  call check(error, river > 0.0, more="the river mixing energy is positive")
  call tear_down_fluxes(fs)
  call test_fixture_end(fx)
end subroutine test_fluxes_rivermix

!> The surface buoyancy flux of heating and fresh water in a Boussinesq model is
!! (g/rho0) (dRho/dS S P / rho0 ... ) as for a linear equation of state: the heat flux Q gives
!! -(g/rho0) (dRho/dT) Q / (rho0 Cp) and a freshwater flux P gives (g/rho0) (dRho/dS) S P / rho0.
subroutine test_fluxes_buoyancy(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(flux_setup), target :: fs ! The state, fluxes and control structure
  type(optics_type), pointer :: optics_p ! A pointer to the optics
  real, allocatable :: B(:,:) ! The surface buoyancy flux [Z2 T-3 ~> m2 s-3]
  real :: B_exp, S1, dh
  integer :: is, js

  call test_fixture_init(fx, "diaaux_flux_buoyancy", [ eos_lines, optics_lines ])
  call set_up_fluxes(fx, fs)
  is = fx%G%isc ; js = fx%G%jsc
  fs%fluxes%lw(:,:) = 100.0 * fx%US%W_m2_to_QRZ_T
  fs%fluxes%lprec(:,:) = 0.1 * fx%US%kg_m3_to_R * fx%US%m_to_Z * fx%US%T_to_s
  allocate(B(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=-1.0)
  allocate(fs%st%tv%p_surf(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.0)
  optics_p => fs%optics
  call applyBoundaryFluxesInOut(fs%CS, fx%G, fx%GV, fx%US, dt_s*fx%US%s_to_T, fs%fluxes, optics_p, 0, fs%st%h, &
                                fs%st%tv, .false., 0.1, 0.001*fx%GV%m_to_H, SkinBuoyFlux=B, MLD_h=no_MLD)
  dh = 0.1 * dt_s / rho0_mks(fx)
  S1 = S_ref * layer_m / (layer_m + dh)
  B_exp = (g_mks(fx) / rho0_mks(fx)) * (0.8 * S1 * 0.1 / rho0_mks(fx) + 0.2 * 100.0 / (rho0_mks(fx) * Cp_mks))
  call check_real(error, B(is,js) * (fx%US%Z_to_m**2 * fx%US%s_to_T**3), B_exp, thr=1.0e-9*B_exp, &
                  more="surface buoyancy flux of heating and precipitation [m2 s-3]")
  call check(error, B_exp > 0.0, more="heating and fresh water make the buoyancy flux positive (stabilizing)")
  call tear_down_fluxes(fs)
  call test_fixture_end(fx)
end subroutine test_fluxes_buoyancy

!> The salt that is rejected as brine is not added at the surface but is distributed over the layers with a profile
!! that goes as the (n+1)th power of depth within the plume depth (here the mixed layer depth), and the rest goes into
!! the layer below the plume.  The salt of the column then increases by the salt flux times the time step.
subroutine test_fluxes_brine(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(flux_setup), target :: fs ! The state, fluxes and control structure
  type(optics_type), pointer :: optics_p ! A pointer to the optics
  real, pointer :: MLD(:,:) => NULL() ! The mixed layer thickness [H ~> m or kg m-2]
  real :: added ! The salt added to a column [ppt m]
  real :: salt0(3) ! The initial salt content of the columns [S H ~> ppt m or ppt kg m-2]
  real :: f1, f2, f3 ! The fractions of the salt that go into each of the first three layers [nondim]
  integer :: i, is, js

  call test_fixture_init(fx, "diaaux_flux_brine", [ eos_lines, optics_lines, [ character(len=60) :: &
      'DO_BRINE_PLUME = True', 'CHECK_SALT_BRINE_PLUME = True', 'CHECK_SALT_BRINE_PLUME_THRESHOLD = 1.0e-12' ] ])
  call set_up_fluxes(fx, fs)
  is = fx%G%isc ; js = fx%G%jsc
  allocate(fs%fluxes%salt_left_behind(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.0)
  allocate(MLD(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=45.0*fx%GV%m_to_H)
  ! Column 1 rejects brine into a mixed layer that is 45 m deep, column 2 into a mixed layer with no depth (so the
  ! plume depth is the minimum forcing depth), and column 3 rejects nothing.
  fs%fluxes%salt_left_behind(is:is+1,:) = 1.0e-4 * fx%US%kg_m3_to_R * fx%US%m_to_Z * fx%US%T_to_s
  fs%fluxes%salt_flux(is:is+1,:) = fs%fluxes%salt_left_behind(is:is+1,:)
  MLD(is+1,:) = 0.0
  do i=is,is+2 ; salt0(i-is+1) = col_salt(fx, fs%st, i, js) ; enddo
  optics_p => fs%optics
  call applyBoundaryFluxesInOut(fs%CS, fx%G, fx%GV, fx%US, dt_s*fx%US%s_to_T, fs%fluxes, optics_p, 0, fs%st%h, &
                                fs%st%tv, .false., 0.1, 0.001*fx%GV%m_to_H, MLD_h=MLD)
  added = 1000.0 * 1.0e-4 * dt_s / rho0_mks(fx)
  do i=is,is+1
    call check_real(error, (col_salt(fx, fs%st, i, js) - salt0(i-is+1)) * fx%US%S_to_ppt * fx%GV%H_to_m, added, &
                    thr=1.0e-10*added, more="the column salt increases by the rejected salt [ppt m]")
  enddo
  call check_real(error, (col_salt(fx, fs%st, is+2, js) - salt0(3)), 0.0, thr=1.0e-10*salt0(3), &
                  more="a column with no rejected salt keeps its salt")
  f1 = (20.0/45.0)**6 ; f2 = (40.0/45.0)**6 - f1 ; f3 = 1.0 - (40.0/45.0)**6
  call check_real(error, (fs%st%tv%S(is,js,1) - S_ref*fx%US%ppt_to_S) * fx%US%S_to_ppt, added * f1 / layer_m, &
                  thr=1.0e-10*added, more="brine in the first layer follows the plume profile [ppt]")
  call check_real(error, (fs%st%tv%S(is,js,2) - S_ref*fx%US%ppt_to_S) * fx%US%S_to_ppt, added * f2 / layer_m, &
                  thr=1.0e-10*added, more="brine in the second layer follows the plume profile [ppt]")
  call check_real(error, (fs%st%tv%S(is,js,3) - S_ref*fx%US%ppt_to_S) * fx%US%S_to_ppt, added * f3 / layer_m, &
                  thr=1.0e-10*added, more="the rest of the brine goes into the layer that spans the plume depth [ppt]")
  call check_real(error, (fs%st%tv%S(is,js,4) - S_ref*fx%US%ppt_to_S) * fx%US%S_to_ppt, 0.0, thr=1.0e-12, &
                  more="no brine goes below the plume depth")
  call check_real(error, (fs%st%tv%S(is+1,js,1) - S_ref*fx%US%ppt_to_S) * fx%US%S_to_ppt, added / layer_m, &
                  thr=1.0e-10*added, more="with no mixed layer all of the brine goes into the top layer [ppt]")
  call tear_down_fluxes(fs)
  call test_fixture_end(fx)
end subroutine test_fluxes_brine

!> The diagnostics of the shortwave heating, brine plume and mass creation are registered, and are those that
!! follow from the fluxes.  The heating of the layers by penetrating shortwave radiation is the exponential absorption
!! of 0.6 of the 200 W m-2 shortwave flux with a scale of 30 m, with what reaches the bottom spread uniformly, and the
!! flux at the top of each layer is the sum of the heating of the layers below it.  The non-penetrating heating is
!! 0.4 of the shortwave flux (the longwave flux is not included).  The distribution of the brine over the layers has a
!! sum that is the rejected salt, and the ratio of the amounts in the first two layers is that of the profile of
!! the plume, (20/45)**6 to (40/45)**6 - (20/45)**6.  The temperatures and salinities do not depend on the diagnostics.
subroutine test_flux_diags(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(flux_setup), target :: fs ! The state, fluxes and control structure
  type(optics_type), pointer :: optics_p ! A pointer to the optics
  type(tracer_flow_control_CS), pointer :: tfc => NULL() ! No tracer flow control structure is needed
  real, pointer :: MLD(:,:) => NULL() ! The mixed layer thickness [H ~> m or kg m-2]
  real, allocatable :: T0(:,:,:), S0(:,:,:), T_on(:,:,:), S_on(:,:,:) ! The initial and final temperatures [C ~> degC]
                         ! and salinities [S ~> ppt]
  real :: absorb(5), flux, e_top, e_bot, salt0, f1, f2 ! The absorbed heat [W m-2], flux at a layer top [W m-2],
                         ! absorption profile values [nondim], and initial salt content [S H ~> ppt m] and brine
                         ! fractions [nondim]
  integer :: k, is, js

  call test_fixture_init(fx, "diaaux_diags", [ eos_lines, optics_lines, [ character(len=60) :: &
      'DO_BRINE_PLUME = True' ] ])
  call set_up_fluxes(fx, fs)
  is = fx%G%isc ; js = fx%G%jsc
  call check(error, fs%CS%id_penSW_diag > 0, more="rsdoabsorb is registered")
  call check(error, fs%CS%id_penSWflux_diag > 0, more="rsdo is registered")
  call check(error, fs%CS%id_nonpenSW_diag > 0, more="nonpenSW is registered")
  call check(error, fs%CS%id_createdH > 0, more="created_H is registered")
  call check(error, fs%CS%id_brine_input > 0, more="the brine salt increment is registered")
  fs%fluxes%sw(:,:) = 200.0 * fx%US%W_m2_to_QRZ_T
  fs%fluxes%lw(:,:) = -50.0 * fx%US%W_m2_to_QRZ_T
  allocate(fs%fluxes%salt_left_behind(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.0)
  fs%fluxes%salt_left_behind(:,:) = 1.0e-4 * fx%US%kg_m3_to_R * fx%US%m_to_Z * fx%US%T_to_s
  fs%fluxes%salt_flux(:,:) = fs%fluxes%salt_left_behind(:,:)
  allocate(MLD(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=45.0*fx%GV%m_to_H)
  optics_p => fs%optics
  call set_pen_shortwave(optics_p, fs%fluxes, fx%G, fx%GV, fx%US, fs%CS, fs%OCS, tfc)
  T0 = fs%st%tv%T ; S0 = fs%st%tv%S ; salt0 = col_salt(fx, fs%st, is, js)

  call enable_averaging(dt_s*fx%US%s_to_T, fx%Time, fx%diag)
  call applyBoundaryFluxesInOut(fs%CS, fx%G, fx%GV, fx%US, dt_s*fx%US%s_to_T, fs%fluxes, optics_p, 1, fs%st%h, &
                                fs%st%tv, .false., 0.1, 0.001*fx%GV%m_to_H, MLD_h=MLD)
  T_on = fs%st%tv%T ; S_on = fs%st%tv%S
  do k=1,5
    e_top = exp(-real(k-1)*layer_m/30.0) ; e_bot = exp(-real(k)*layer_m/30.0)
    absorb(k) = 0.6 * 200.0 * ((e_top - e_bot) + exp(-5.0*layer_m/30.0) / 5.0)
  enddo
  do k=1,5
    call check_real(error, fs%CS%penSW_diag(is,js,k) * fx%US%QRZ_T_to_W_m2, absorb(k), thr=1.0e-9, rel=.true., &
                    more="the penetrating shortwave heating of a layer [W m-2]")
    flux = sum(absorb(k:5))
    call check_real(error, fs%CS%penSWflux_diag(is,js,k) * fx%US%QRZ_T_to_W_m2, flux, thr=1.0e-9, rel=.true., &
                    more="the penetrating shortwave flux at the top of a layer [W m-2]")
  enddo
  call check_real(error, fs%CS%penSWflux_diag(is,js,1) * fx%US%QRZ_T_to_W_m2, 0.6 * 200.0, thr=1.0e-9, rel=.true., &
                  more="the penetrating flux at the surface is that of the optics [W m-2]")
  call check_real(error, fs%CS%penSWflux_diag(is,js,6), 0.0, thr=0.0, more="no shortwave penetrates the bottom")
  call check_real(error, fs%CS%nonpenSW_diag(is,js) * fx%US%QRZ_T_to_W_m2, 0.4 * 200.0, thr=1.0e-9, rel=.true., &
                  more="the non-penetrating shortwave flux [W m-2]")
  call check_real(error, fs%CS%createdH(is,js), 0.0, thr=0.0, more="no mass is created to avoid grounding")
  call check_real(error, sum(fs%CS%brine_input(is,js,:)) * (dt_s*fx%US%s_to_T), &
                  col_salt(fx, fs%st, is, js) - salt0, &
                  thr=1.0e-9, rel=.true., more="the brine input sums to the salt change")
  f1 = (20.0/45.0)**6 ; f2 = (40.0/45.0)**6 - f1
  call check_real(error, fs%CS%brine_input(is,js,1) * f2, fs%CS%brine_input(is,js,2) * f1, thr=1.0e-9, rel=.true., &
                  more="the brine in the first two layers is in the ratio of the plume profile")
  call disable_averaging(fx%diag)

  ! The same calculation with the diagnostics off
  fs%CS%id_penSW_diag = -1 ; fs%CS%id_penSWflux_diag = -1 ; fs%CS%id_nonpenSW_diag = -1
  fs%CS%id_createdH = -1 ; fs%CS%id_brine_input = -1
  fs%st%tv%T(:,:,:) = T0(:,:,:) ; fs%st%tv%S(:,:,:) = S0(:,:,:) ; fs%st%h(:,:,:) = layer_m * fx%GV%m_to_H
  call applyBoundaryFluxesInOut(fs%CS, fx%G, fx%GV, fx%US, dt_s*fx%US%s_to_T, fs%fluxes, optics_p, 1, fs%st%h, &
                                fs%st%tv, .false., 0.1, 0.001*fx%GV%m_to_H, MLD_h=MLD)
  call check_real(error, sum(abs(fs%st%tv%T - T_on)), 0.0, thr=0.0, &
                    more="the temperatures do not depend on the diagnostics")
  call check_real(error, sum(abs(fs%st%tv%S - S_on)), 0.0, thr=0.0, &
                    more="the salinities do not depend on the diagnostics")
  call tear_down_fluxes(fs)
  call test_fixture_end(fx)
end subroutine test_flux_diags

end module MOM_diabatic_aux_tests
