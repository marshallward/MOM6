! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the diabatic driver in ALE mode: its initialization, the adiabatic driver, and the
!! column physics that a time step applies (geothermal heating, frazil formation, diffusivities, the
!! boundary layer scheme, surface fluxes and the implicit vertical diffusion of temperature and salinity).
!!
!! The tests use the shared grid of the test fixture (flat 4 x 3 x 5 Cartesian, Boussinesq, with the Coriolis
!! parameter of 1e-4 s-1 that the drivers request with F_0), a linear equation of state,
!! rho = 1000 - 0.2 T + 0.8 S, a linear freezing point, T_f = -0.054 S, and layers that are 100 m thick with a
!! temperature that falls by 2 degC per layer, which is statically stable.  The expected values come from
!! conservation of the heat, salt and mass of each column, limiting cases (zero forcing and zero diffusivity),
!! a hand solution of the implicit diffusion equations, the horizontal symmetry of the setup, and the agreement of
!! the driver with the column routines that it calls.  Inputs are set in MKS units and results are compared in MKS
!! units, so that running the suite with dimensional rescaling tests dimensional consistency.
module MOM_diabatic_driver_tests

use MOM_diabatic_driver, only : diabatic, diabatic_driver_init, diabatic_driver_end, diabatic_CS
use MOM_diabatic_driver, only : register_diabatic_restarts
use MOM_diabatic_driver, only : adiabatic, adiabatic_driver_init, extract_diabatic_member
use MOM_diabatic_aux, only : diabatic_aux_CS
use MOM_energetic_PBL, only : energetic_PBL_CS
use MOM_EOS, only : EOS_type, EOS_init
use MOM_forcing_type, only : forcing, allocate_forcing_type, deallocate_forcing_type
use MOM_open_boundary, only : ocean_OBC_type
use MOM_set_diffusivity, only : set_diffusivity
use MOM_restart, only : MOM_restart_CS
use MOM_opacity, only : opacity_CS, optics_type
use MOM_stochastics, only : stochastic_CS
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, check_real_array, fail
use MOM_time_manager, only : time_type, set_time
use MOM_tracer_flow_control, only : tracer_flow_control_CS
use MOM_tracer_types, only : tracer_type
use MOM_variables, only : thermo_var_ptrs, vertvisc_type, accel_diag_ptrs, cont_diag_ptrs
use MOM_wave_interface, only : wave_parameters_CS
use MOM_sponge, only : sponge_CS, initialize_sponge, set_up_sponge_field, set_up_sponge_ML_density, sponge_end
use MOM_ALE_sponge, only : ALE_sponge_CS, initialize_ALE_sponge, set_up_ALE_sponge_field, ALE_sponge_end
use MOM_oda_incupd, only : oda_incupd_CS
use MOM_internal_tides, only : int_tide_CS
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, collect_diag_tests, collect_diag_legacy_tests
! These are shared with the tests of the layered mode.
public :: dia_case, begin, finish, step, col_heat, col_salt, col_depth, rho0_mks, dt_s, Cp_mks

real, parameter :: dt_s = 900.0     !< The time step used for the tests [s]
real, parameter :: dz_m = 100.0     !< The thickness of each layer [m]
real, parameter :: Cp_mks = 3992.0  !< The heat capacity used for the tests [J kg-1 degC-1]
real, parameter :: S_ref = 35.0     !< The salinity of the tests [ppt]
real, parameter :: T_top = 20.0     !< The temperature of the top layer [degC]
real, parameter :: dT_dk = 2.0      !< The decrease of the temperature per layer [degC]
real, parameter :: dT_scn = 0.001  !< The decrease of the temperature per layer in the scenario [degC]
real, parameter :: Tf_slope = -0.054 !< The derivative of the freezing point with salinity [degC ppt-1]
character(len=60), parameter :: base_lines(16) = [ character(len=60) :: &
    'EQN_OF_STATE = "LINEAR"', 'RHO_T0_S0 = 1000.0', 'DRHO_DT = -0.2', 'DRHO_DS = 0.8', &
    'TFREEZE_FORM = "LINEAR"', 'DTFREEZE_DS = -0.054', 'DTFREEZE_DP = 0.0', 'TFREEZE_S0_P0 = 0.0', &
    'KV = 1.0e-4', 'KD = 0.0', 'VAR_PEN_SW = False', 'EXP_OPACITY_SCHEME = "SINGLE_EXP"', 'PEN_SW_SCALE = 30.0', &
    'PEN_SW_FRAC = 0.6', 'DT = 900.0', 'HMIX_FIXED = 20.0'] !< The parameters every test starts from

!> The model state and structures that a test of the diabatic driver uses
type :: dia_case
  type(diabatic_CS), pointer :: CS => NULL()         !< The control structure of the diabatic driver
  type(tracer_flow_control_CS), pointer :: tfc => NULL() !< The tracer flow control structure, with no packages
  type(stochastic_CS), pointer :: stoch => NULL()    !< The stochastic physics structure, with nothing active
  type(sponge_CS), pointer :: sponge => NULL()       !< No sponge
  type(ALE_sponge_CS), pointer :: ALE_sponge => NULL() !< No ALE sponge
  type(oda_incupd_CS), pointer :: oda => NULL()      !< No incremental update
  type(int_tide_CS), pointer :: int_tide => NULL()   !< No internal tides
  type(ocean_OBC_type), pointer :: OBC => NULL()     !< No open boundaries
  type(wave_parameters_CS), pointer :: Waves => NULL() !< No surface waves
  type(MOM_restart_CS), pointer :: restart => NULL() !< No restart structure
  type(accel_diag_ptrs) :: ADp                       !< The acceleration diagnostics
  type(cont_diag_ptrs) :: CDp                        !< The continuity diagnostics
  type(EOS_type) :: EOS                              !< The equation of state
  type(thermo_var_ptrs) :: tv                        !< The thermodynamic state
  type(tracer_type) :: trT, trS                      !< The temperature and salinity tracers, which have no content
  type(forcing) :: fluxes                            !< The surface forcing
  type(vertvisc_type) :: visc                        !< The viscosities and boundary layer properties
  real, allocatable :: h(:,:,:)    !< Layer thicknesses [H ~> m or kg m-2]
  real, allocatable :: u(:,:,:)    !< Zonal velocity [L T-1 ~> m s-1]
  real, allocatable :: v(:,:,:)    !< Meridional velocity [L T-1 ~> m s-1]
  real, allocatable :: T(:,:,:)    !< Temperature [C ~> degC]
  real, allocatable :: S(:,:,:)    !< Salinity [S ~> ppt]
  real, allocatable :: BLD(:,:)    !< The boundary layer depth [Z ~> m]
  real, allocatable :: sp_rate(:,:) !< The inverse restoring time of the sponge [T-1 ~> s-1]
  real, allocatable :: sp_h(:,:,:)  !< The thicknesses of the sponge target layers [H ~> m or kg m-2]
  real, allocatable :: sp_T(:,:,:)  !< The temperature target of the sponge [C ~> degC]
  real, allocatable :: sp_eta(:,:,:) !< The interface heights of the layered sponge target [Z ~> m]
  real, allocatable :: sp_rho(:,:)  !< The target potential density of the layered sponge mixed layer [R ~> kg m-3]
  integer :: save_nkml = -1        !< The number of mixed layers of the shared grid to restore, if it was changed
  integer :: save_nkmb = -1        !< The number of mixed and buffer layers of the shared grid to restore
end type dia_case

!> The results of a column of a scenario in MKS units
type :: scenario_result
  real :: T(5)    !< Temperature [degC]
  real :: S(5)    !< Salinity [ppt]
  real :: h(5)    !< Layer thicknesses [m]
  real :: Kv(6)   !< Shear viscosity [m2 s-1]
  real :: BLD     !< Boundary layer depth [m]
  real :: frazil  !< Frazil heat [J m-2]
  real :: spread  !< The largest difference between any interior column and the first one in T, S and h
end type scenario_result

contains

!> Collect the tests of the diabatic driver
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("init with default parameters and extract_diabatic_member", test_init_defaults), &
    new_unittest("init reads parameters and the adiabatic driver", test_init_overrides), &
    new_unittest("zero forcing and zero diffusivity leave the state unchanged", test_zero), &
    new_unittest("surface heat flux heats the top layer and conserves heat", test_heat_flux), &
    new_unittest("water and salt fluxes conserve salt and change the mass", test_water_salt), &
    new_unittest("background diffusivity matches the implicit diffusion solution", test_background), &
    new_unittest("geothermal heating warms the bottom layer", test_geothermal), &
    new_unittest("frazil formation warms water below freezing and conserves heat", test_frazil), &
    new_unittest("energetic PBL mixes the surface layers and conserves heat", test_epbl), &
    new_unittest("convection mixes statically unstable water", test_convection), &
    new_unittest("KPP mixes the surface layers and conserves heat", test_kpp), &
    new_unittest("the legacy driver agrees with the standard driver", test_legacy), &
    new_unittest("debugging output does not change the results", test_debug), &
    new_unittest("ePBL viscosity scales with the Prandtl number and the modes agree without shear", test_epbl_modes), &
    new_unittest("stochastic perturbations of the tendencies scale the changes", test_sppt), &
    new_unittest("KPP in the legacy driver agrees and Langmuir enhancement of 1 changes nothing", test_kpp_legacy), &
    new_unittest("double diffusion uses the diffusivities of the diffusivity driver", test_double_diffusion), &
    new_unittest("tracer mixing in massless layers changes no T or S", test_tracer_mixing), &
    new_unittest("a sponge relaxes the temperature to its target", test_sponge) ]
end subroutine collect_tests

!> Collect the single test of the diagnostics of the diabatic driver.  FMS stops if a requested diagnostic is
!! registered twice, so this is in a program of its own, with one initialization of the module.
subroutine collect_diag_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("diagnostics of the diabatic driver", test_diagnostics) ]
end subroutine collect_diag_tests

!> Collect the single test of the diagnostics of the legacy diabatic driver, in a program of its own
subroutine collect_diag_legacy_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("diagnostics of the legacy diabatic driver", test_diagnostics_legacy) ]
end subroutine collect_diag_legacy_tests

!> The parameter lines for a test: the defaults in base_lines, unless the same parameter is in the list of the test,
!! and then the parameters of the test.
function with_defaults(params) result(lines)
  character(len=*), intent(in) :: params(:) !< The parameters of the test in MOM_input format
  character(len=60), allocatable :: lines(:) !< All of the parameters
  integer :: n, m, nkeep ! Loop indices and the number of default lines that are kept
  logical :: keep(size(base_lines)) ! True for the default lines that the test does not set

  do n=1,size(base_lines)
    keep(n) = .true.
    do m=1,size(params)
      if (params(m)(1:index(params(m), '=')) == base_lines(n)(1:index(base_lines(n), '='))) keep(n) = .false.
    enddo
  enddo
  nkeep = count(keep)
  allocate(lines(nkeep + size(params)))
  lines(1:nkeep) = pack(base_lines, keep)
  lines(nkeep+1:) = params(:)
end function with_defaults

!> Set up the parameters, the control structure and the arrays of the state for a test, with a uniform salinity
!! of 35 ppt, no velocity and a stable temperature profile.
subroutine begin(fx, c, name, params, ALE, lamult, sponge, nkml, nkbl, layer_sponge, ml_dens)
  type(test_fixture_type), target, intent(inout) :: fx !< The model setup, which gets the parameters of the test
  type(dia_case), target,  intent(inout) :: c      !< The state and structures of the test
  character(len=*),        intent(in)    :: name   !< The name of the test
  character(len=*),        intent(in)    :: params(:) !< Parameters of the test, in MOM_input format
  logical,       optional, intent(in)    :: ALE    !< If false, do not use the ALE algorithm, which is true by default
  logical,       optional, intent(in)    :: lamult !< If true, the forcing has a Langmuir enhancement factor
  logical,       optional, intent(in)    :: sponge !< If true, set up a sponge that restores temperature to 10 degC
                                                     !! with a time scale of 3600 s
  integer,       optional, intent(in)    :: nkml   !< If present, the number of mixed layers, which the shared grid has
                                                   !! until finish
  integer,       optional, intent(in)    :: nkbl   !< The number of buffer layers, 1 by default
  logical,       optional, intent(in)    :: layer_sponge !< If true, set up a sponge of the layered mode that restores
                                                   !! the temperature to 10 degC with a time scale of 3600 s and the
                                                   !! interface heights to the initial ones
  real,          optional, intent(in)    :: ml_dens !< If present with layer_sponge, the target potential density of
                                                   !! the mixed layer of the layered sponge [kg m-3]
  integer :: isd, ied, jsd, jed, nz, k
  logical :: use_ALE

  use_ALE = .true. ; if (present(ALE)) use_ALE = ALE
  call test_fixture_init(fx, name, with_defaults(params))
  if (present(nkml)) then
    c%save_nkml = fx%GV%nkml ; c%save_nkmb = fx%GV%nk_rho_varies
    fx%GV%nkml = nkml ; fx%GV%nk_rho_varies = nkml + 1
    if (present(nkbl)) fx%GV%nk_rho_varies = nkml + nkbl
  endif
  call EOS_init(fx%PF, c%EOS, fx%US)
  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed ; nz = fx%GV%ke
  allocate(c%h(isd:ied,jsd:jed,nz), c%T(isd:ied,jsd:jed,nz), c%S(isd:ied,jsd:jed,nz), source=0.0)
  allocate(c%u(fx%G%IsdB:fx%G%IedB,jsd:jed,nz), source=0.0)
  allocate(c%v(isd:ied,fx%G%JsdB:fx%G%JedB,nz), source=0.0)
  allocate(c%BLD(isd:ied,jsd:jed), source=0.0)
  do k=1,nz
    c%h(:,:,k) = dz_m * fx%GV%m_to_H
    c%T(:,:,k) = (T_top - dT_dk * real(k-1)) * fx%US%degC_to_C
    c%S(:,:,k) = S_ref * fx%US%ppt_to_S
  enddo
  if (present(layer_sponge)) then ; if (layer_sponge) then
    allocate(c%sp_rate(isd:ied,jsd:jed), source=1.0 / 3600.0 * fx%US%T_to_s)
    allocate(c%sp_T(isd:ied,jsd:jed,nz), source=10.0 * fx%US%degC_to_C)
    allocate(c%sp_eta(isd:ied,jsd:jed,nz+1))
    do k=1,nz+1 ; c%sp_eta(:,:,k) = -(dz_m * real(k-1)) * fx%US%m_to_Z ; enddo
    call initialize_sponge(c%sp_rate, c%sp_eta, fx%G, fx%PF, c%sponge, fx%GV)
    call set_up_sponge_field(c%sp_T, c%T, fx%G, fx%GV, nz, c%sponge)
    if (present(ml_dens)) then
      allocate(c%sp_rho(isd:ied,jsd:jed), source=ml_dens * fx%US%kg_m3_to_R)
      call set_up_sponge_ML_density(c%sp_rho, fx%G, c%sponge)
    endif
  endif ; endif
  c%tv%eqn_of_state => c%EOS
  c%tv%T => c%T ; c%tv%S => c%S ; c%tv%tr_T => c%trT ; c%tv%tr_S => c%trS
  c%tv%C_p = Cp_mks * fx%US%J_kg_to_Q * fx%US%C_to_degC
  c%tv%min_salinity = 0.01 * fx%US%ppt_to_S
  allocate(c%tv%frazil(isd:ied,jsd:jed), c%tv%salt_deficit(isd:ied,jsd:jed), c%tv%TempxPmE(isd:ied,jsd:jed), &
           c%tv%internal_heat(isd:ied,jsd:jed), source=0.0)
  c%tv%frazil_was_reset = .true.
  call allocate_forcing_type(fx%G, c%fluxes, water=.true., heat=.true., ustar=.true., salt=.true., press=.true., &
                             lamult=lamult)
  allocate(c%visc%ustar_BBL(isd:ied,jsd:jed), c%visc%BBL_meanKE_loss(isd:ied,jsd:jed), &
           c%visc%BBL_meanKE_loss_sqrtCd(isd:ied,jsd:jed), source=0.0)
  allocate(c%visc%Kv_slow(isd:ied,jsd:jed,nz+1), c%visc%Kv_shear(isd:ied,jsd:jed,nz+1), &
           c%visc%Kd_shear(isd:ied,jsd:jed,nz+1), source=0.0)
  allocate(c%visc%MLD(isd:ied,jsd:jed), c%visc%h_ML(isd:ied,jsd:jed), c%visc%sfc_buoy_flx(isd:ied,jsd:jed), &
           source=0.0)
  if (present(lamult)) then ; if (lamult) c%fluxes%lamult(:,:) = 1.0 ; endif
  if (present(sponge)) then ; if (sponge) then
    allocate(c%sp_rate(isd:ied,jsd:jed), source=1.0 / 3600.0 * fx%US%T_to_s)
    allocate(c%sp_h(isd:ied,jsd:jed,nz), source=dz_m * fx%GV%m_to_H)
    allocate(c%sp_T(isd:ied,jsd:jed,nz), source=10.0 * fx%US%degC_to_C)
    call initialize_ALE_sponge(c%sp_rate, fx%G, fx%GV, fx%PF, c%ALE_sponge, c%sp_h, nz)
    call set_up_ALE_sponge_field(c%sp_T, fx%G, fx%GV, c%T, c%ALE_sponge, "temp")
  endif ; endif
  allocate(c%tfc) ; allocate(c%stoch) ; c%stoch%do_sppt = .false. ; c%stoch%pert_epbl = .false.
  nullify(c%CS)
  call register_diabatic_restarts(fx%G, fx%GV, fx%US, fx%PF, c%int_tide, c%restart, c%CS)
  call diabatic_driver_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, use_ALE, fx%diag, c%ADp, c%CDp, c%CS, c%tfc, &
                            c%sponge, c%ALE_sponge, c%oda, c%int_tide)
end subroutine begin

!> Release the structures of a test
subroutine finish(fx, c)
  type(test_fixture_type), intent(inout) :: fx !< The model setup
  type(dia_case),          intent(inout) :: c  !< The state and structures of the test

  call diabatic_driver_end(c%CS)
  deallocate(c%CS)
  if (associated(c%ALE_sponge)) then ; call ALE_sponge_end(c%ALE_sponge) ; endif
  if (associated(c%sponge)) then ; call sponge_end(c%sponge) ; endif
  call deallocate_forcing_type(c%fluxes)
  deallocate(c%visc%ustar_BBL, c%visc%BBL_meanKE_loss, c%visc%BBL_meanKE_loss_sqrtCd, c%visc%Kv_slow, &
             c%visc%Kv_shear, c%visc%Kd_shear, c%visc%MLD, c%visc%h_ML, c%visc%sfc_buoy_flx)
  deallocate(c%tv%frazil, c%tv%salt_deficit, c%tv%TempxPmE, c%tv%internal_heat)
  deallocate(c%h, c%u, c%v, c%T, c%S, c%BLD, c%tfc, c%stoch)
  if (allocated(c%sp_rate)) deallocate(c%sp_rate, c%sp_T)
  if (allocated(c%sp_h)) deallocate(c%sp_h)
  if (allocated(c%sp_eta)) deallocate(c%sp_eta)
  if (allocated(c%sp_rho)) deallocate(c%sp_rho)
  if (c%save_nkml >= 0) then ; fx%GV%nkml = c%save_nkml ; fx%GV%nk_rho_varies = c%save_nkmb ; endif
  call test_fixture_end(fx)
end subroutine finish

!> Apply one time step of the diabatic driver
subroutine step(fx, c)
  type(test_fixture_type), intent(inout) :: fx !< The model setup
  type(dia_case),          intent(inout) :: c  !< The state and structures of the test

  call diabatic(c%u, c%v, c%h, c%tv, c%BLD, c%fluxes, c%visc, c%ADp, c%CDp, dt_s*fx%US%s_to_T, &
                set_time(3600), fx%G, fx%GV, fx%US, c%CS, c%stoch, c%OBC, c%Waves)
end subroutine step

!> The heat content of a column per unit area, relative to 0 degC [J m-2]
real function col_heat(fx, c, i, j)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(dia_case),          intent(in) :: c  !< The state and structures of the test
  integer,                 intent(in) :: i  !< The i-index of the column
  integer,                 intent(in) :: j  !< The j-index of the column

  col_heat = (fx%GV%Rho0 * fx%US%R_to_kg_m3) * Cp_mks * &
             sum((c%h(i,j,:) * fx%GV%H_to_m) * (c%T(i,j,:) * fx%US%C_to_degC))
end function col_heat

!> The salt content of a column per unit area [ppt m]
real function col_salt(fx, c, i, j)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(dia_case),          intent(in) :: c  !< The state and structures of the test
  integer,                 intent(in) :: i  !< The i-index of the column
  integer,                 intent(in) :: j  !< The j-index of the column

  col_salt = sum((c%h(i,j,:) * fx%GV%H_to_m) * (c%S(i,j,:) * fx%US%S_to_ppt))
end function col_salt

!> The depth of a column [m]
real function col_depth(fx, c, i, j)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(dia_case),          intent(in) :: c  !< The state and structures of the test
  integer,                 intent(in) :: i  !< The i-index of the column
  integer,                 intent(in) :: j  !< The j-index of the column

  col_depth = sum(c%h(i,j,:)) * fx%GV%H_to_m
end function col_depth

!> The Boussinesq reference density [kg m-3]
real function rho0_mks(fx)
  type(test_fixture_type), intent(in) :: fx !< The model setup

  rho0_mks = fx%GV%Rho0 * fx%US%R_to_kg_m3
end function rho0_mks

!> Solve the implicit vertical diffusion of a tracer in a column that the driver uses: the tracer is
!! diffused with the interface coupling e(K) = dt Kd(K) / (0.5 (dz(k-1) + dz(k))), so that
!! h(k) (T(k) - T0(k)) = e(k) (T(k-1) - T(k)) - e(k+1) (T(k) - T(k+1)).  This is solved by Gaussian elimination.
function implicit_diffusion(h, Kd, dt, T0) result(T)
  real, intent(in) :: h(:)  !< The layer thicknesses [m]
  real, intent(in) :: Kd(:) !< The diffusivities at the interfaces, with the first and last ignored [m2 s-1]
  real, intent(in) :: dt    !< The time step [s]
  real, intent(in) :: T0(:) !< The initial tracer concentration [conc]
  real :: T(size(h)) !< The final tracer concentration [conc]
  real :: e(size(h)+1) ! The coupling across each interface [m]
  real :: a(size(h)), b(size(h)), cc(size(h)), d(size(h)) ! The sub-diagonal, diagonal, super-diagonal and right
                       ! hand side of the tridiagonal system [m]
  real :: w ! The elimination factor [nondim]
  integer :: k, n

  n = size(h)
  e(:) = 0.0
  do k=2,n ; e(k) = dt * Kd(k) / (0.5 * (h(k-1) + h(k))) ; enddo
  do k=1,n
    a(k) = -e(k) ; cc(k) = -e(k+1) ; b(k) = h(k) + e(k) + e(k+1) ; d(k) = h(k) * T0(k)
  enddo
  do k=2,n
    w = a(k) / b(k-1)
    b(k) = b(k) - w * cc(k-1) ; d(k) = d(k) - w * d(k-1)
  enddo
  T(n) = d(n) / b(n)
  do k=n-1,1,-1 ; T(k) = (d(k) - cc(k) * T(k+1)) / b(k) ; enddo
end function implicit_diffusion

!> The parameters that are read by the initialization have their default values, and the module
!! hands out pointers to its members.
subroutine test_init_defaults(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dia_case), target :: c ! The state and structures of the test
  type(diabatic_aux_CS), pointer :: aux ! A pointer to the auxiliary diabatic control structure
  type(energetic_PBL_CS), pointer :: ePBL ! A pointer to the ePBL control structure
  type(opacity_CS), pointer :: opa ! A pointer to the opacity control structure
  type(optics_type), pointer :: optics ! A pointer to the optics
  real :: cfl, mfd ! The evaporation limit [nondim] and the minimum forcing depth [H ~> m or kg m-2]
  integer :: halo ! The halo size [nondim]
  logical :: kpp ! True if KPP is used

  call begin(fx, c, "dia_init_defaults", [character(len=60) ::])
  call check(error, c%CS%initialized, .true., more="the control structure is marked as initialized")
  call check(error, c%CS%useALEalgorithm, .true., more="the ALE algorithm is used")
  call check(error, c%CS%use_legacy_diabatic, .false., more="the legacy diabatic driver is off by default")
  call check(error, c%CS%use_bulkmixedlayer, .false., more="there is no bulk mixed layer without mixed layers")
  call check(error, c%CS%use_energetic_PBL, .false., more="default ENERGETICS_SFC_PBL")
  call check(error, c%CS%ePBL_is_additive, .true., more="default EPBL_IS_ADDITIVE")
  call check_real(error, c%CS%ePBL_Prandtl, 1.0, more="default PRANDTL_EPBL", thr=1.0e-14)
  call check(error, c%CS%use_KPP, .false., more="default USE_KPP")
  call check(error, c%CS%useKPP, .false., more="KPP is not initialized by default")
  call check(error, c%CS%use_sponge, .false., more="default SPONGE")
  call check(error, c%CS%use_geothermal, .false., more="default DO_GEOTHERMAL")
  call check(error, c%CS%use_int_tides, .false., more="default INTERNAL_TIDES")
  call check(error, c%CS%aggregate_FW_forcing, .true., more="default AGGREGATE_FW_FORCING")
  call check(error, c%CS%massless_match_targets, .true., more="default MASSLESS_MATCH_TARGETS")
  call check(error, c%CS%debug, .false., more="default DEBUG")
  call check(error, c%CS%debugConservation, .false., more="default DEBUG_CONSERVATION")
  call check(error, c%CS%tracer_tridiag, .false., more="default TRACER_TRIDIAG")
  call check(error, c%CS%mix_boundary_tracers, .true., more="default MIX_BOUNDARY_TRACERS")
  call check(error, c%CS%mix_boundary_tracer_ALE, .false., more="default MIX_BOUNDARY_TRACER_ALE")
  call check_real(error, c%CS%evap_CFL_limit, 0.8, more="default EVAP_CFL_LIMIT", thr=1.0e-14)
  call check_real(error, c%CS%minimum_forcing_depth * fx%GV%H_to_m, 0.001, more="default MINIMUM_FORCING_DEPTH [m]", &
                  thr=1.0e-15)
  call check_real(error, c%CS%Kd_min_tr, 0.0, more="default KD_MIN_TR is 0.1 KD, which is zero here", thr=0.0)
  call check_real(error, c%CS%Kd_BBL_tr, 0.0, more="default KD_BBL_TR", thr=0.0)
  call check_real(error, c%CS%MLDdensityDifference * fx%US%R_to_kg_m3, 0.1, more="default DIAG_MLD_DENSITY_DIFF", &
                  thr=1.0e-14)
  call check_real(error, c%CS%dz_subML_N2 * fx%US%Z_to_m, 50.0, more="default DIAG_DEPTH_SUBML_N2 [m]", thr=1.0e-13)
  call check_real(error, c%CS%MLD_En_vals(2) * fx%US%RZ3_T3_to_W_m2 * fx%US%T_to_s, 2500.0, rel=.true., &
                  more="default MLD_EN_VALS [J m-2]", thr=1.0e-12)
  call check(error, associated(c%CS%optics), .true., more="the optics are allocated for the shortwave bands")
  call check(error, associated(c%CS%diabatic_aux_CSp), .true., more="the auxiliary module is initialized")
  call check(error, associated(c%CS%set_diff_CSp), .true., more="the diffusivity module is initialized")
  call check(error, c%CS%halo_TS_diff, 0, more="no tracer halo is needed without vertex shear")
  call check(error, c%CS%halo_diabatic, 0, more="no halo is needed by the diabatic calculations")
  call check(error, associated(c%CS%tracer_flow_CSp, c%tfc), .true., more="the tracer flow structure is stored")

  nullify(aux) ; nullify(ePBL) ; nullify(opa) ; nullify(optics)
  call extract_diabatic_member(c%CS, opacity_CSp=opa, optics_CSp=optics, evap_CFL_limit=cfl, &
                               minimum_forcing_depth=mfd, energetic_PBL_CSp=ePBL, diabatic_aux_CSp=aux, &
                               diabatic_halo=halo, use_KPP=kpp)
  call check(error, associated(optics, c%CS%optics), .true., more="the optics are returned")
  call check(error, associated(aux, c%CS%diabatic_aux_CSp), .true., more="the auxiliary structure is returned")
  call check(error, associated(ePBL), .false., more="no ePBL structure is returned when ePBL is not used")
  call check_real(error, cfl, 0.8, more="the evaporation limit is returned", thr=1.0e-14)
  call check_real(error, mfd, c%CS%minimum_forcing_depth, more="the minimum forcing depth is returned", thr=0.0)
  call check(error, halo, 0, more="the diabatic halo is returned")
  call check(error, kpp, .false., more="use_KPP is returned")
  call finish(fx, c)
end subroutine test_init_defaults

!> Parameters that are set in the parameter file are read with their scaling, and the choices that
!! depend on them are made.  The adiabatic driver warns about, or rejects, inconsistent choices and leaves
!! the tracers alone.
subroutine test_init_overrides(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dia_case), target :: c ! The state and structures of the test
  type(energetic_PBL_CS), pointer :: ePBL ! A pointer to the ePBL control structure
  type(diabatic_CS), pointer :: ad, first ! A control structure from the adiabatic driver and the first one
  real, allocatable :: h0(:,:,:), T0(:,:,:) ! The initial thickness [H ~> m] and temperature [C ~> degC]

  call begin(fx, c, "dia_init_overrides", [character(len=60) :: &
      'USE_LEGACY_DIABATIC_DRIVER = True', 'ENERGETICS_SFC_PBL = True', 'EPBL_IS_ADDITIVE = False', &
      'PRANDTL_EPBL = 2.0', 'AGGREGATE_FW_FORCING = False', 'MASSLESS_MATCH_TARGETS = False', &
      'DEBUG = True', 'DEBUG_CONSERVATION = True', 'DEBUG_ENERGY_REQ = True', 'TRACER_TRIDIAG = True', &
      'MIX_BOUNDARY_TRACER_ALE = True', 'KD_MIN_TR = 3.0e-6', 'KD_BBL_TR = 4.0e-6', &
      'MINIMUM_FORCING_DEPTH = 0.5', 'EVAP_CFL_LIMIT = 0.6', 'DIAG_MLD_DENSITY_DIFF = 0.2', &
      'DIAG_DEPTH_SUBML_N2 = 30.0', 'DO_BRINE_PLUME = True', 'BRINE_PLUME_MLD_DEF = "MLD_003"', &
      'DO_GEOTHERMAL = True', 'GEOTHERMAL_SCALE = 0.1'])
  call check(error, c%CS%use_legacy_diabatic, .true., more="USE_LEGACY_DIABATIC_DRIVER")
  call check(error, c%CS%use_energetic_PBL, .true., more="ENERGETICS_SFC_PBL")
  call check(error, c%CS%ePBL_is_additive, .false., more="EPBL_IS_ADDITIVE")
  call check_real(error, c%CS%ePBL_Prandtl, 2.0, more="PRANDTL_EPBL", thr=1.0e-14)
  call check(error, c%CS%aggregate_FW_forcing, .false., more="AGGREGATE_FW_FORCING")
  call check(error, c%CS%massless_match_targets, .false., more="MASSLESS_MATCH_TARGETS")
  call check(error, c%CS%debug, .true., more="DEBUG")
  call check(error, c%CS%debugConservation, .true., more="DEBUG_CONSERVATION")
  call check(error, c%CS%debug_energy_req, .true., more="DEBUG_ENERGY_REQ")
  call check(error, associated(c%CS%diapyc_en_rec_CSp), .true., more="the energy requirement test is initialized")
  call check(error, c%CS%tracer_tridiag, .true., more="TRACER_TRIDIAG")
  call check(error, c%CS%mix_boundary_tracer_ALE, .true., more="MIX_BOUNDARY_TRACER_ALE")
  call check_real(error, c%CS%Kd_min_tr * fx%GV%HZ_T_to_m2_s, 3.0e-6, more="KD_MIN_TR [m2 s-1]", thr=1.0e-18)
  call check_real(error, c%CS%Kd_BBL_tr * (fx%GV%H_to_m**2 * fx%US%s_to_T), 4.0e-6, &
      more="KD_BBL_TR, which has units of [H2 T-1], in m2 s-1", thr=1.0e-18)
  call check_real(error, c%CS%minimum_forcing_depth * fx%GV%H_to_m, 0.5, more="MINIMUM_FORCING_DEPTH [m]", &
                  thr=1.0e-14)
  call check_real(error, c%CS%evap_CFL_limit, 0.6, more="EVAP_CFL_LIMIT", thr=1.0e-14)
  call check_real(error, c%CS%MLDdensityDifference * fx%US%R_to_kg_m3, 0.2, more="DIAG_MLD_DENSITY_DIFF", &
                  thr=1.0e-14)
  call check_real(error, c%CS%dz_subML_N2 * fx%US%Z_to_m, 30.0, more="DIAG_DEPTH_SUBML_N2 [m]", thr=1.0e-13)
  call check(error, c%CS%MLD_param_003, .true., more="the brine plume uses the 0.03 mixed layer depth")
  call check(error, c%CS%use_geothermal, .true., more="DO_GEOTHERMAL")
  nullify(ePBL)
  call extract_diabatic_member(c%CS, energetic_PBL_CSp=ePBL)
  call check(error, associated(ePBL), .true., more="the ePBL structure is returned when ePBL is used")
  call finish(fx, c)

  ! The other choices of the mixing depth for the brine plume
  call begin(fx, c, "dia_init_brine_en1", [character(len=60) :: 'DO_BRINE_PLUME = True'])
  call check(error, c%CS%MLD_param_EN1, .true., more="the default brine plume depth is the energy-based one")
  call finish(fx, c)
  call begin(fx, c, "dia_init_brine_epbl", [character(len=60) :: 'DO_BRINE_PLUME = True', &
      'BRINE_PLUME_MLD_DEF = "H_ePBL"', 'ENERGETICS_SFC_PBL = True'])
  call check(error, c%CS%MLD_param_ePBL, .true., more="the brine plume can use the ePBL depth")
  call finish(fx, c)

  ! Without the ALE algorithm, the layered-mode diagnostics and the entrainment module are set up.
  call begin(fx, c, "dia_init_layered", [character(len=60) ::], ALE=.false.)
  call check(error, c%CS%useALEalgorithm, .false., more="the ALE algorithm can be turned off")
  call finish(fx, c)

  ! The adiabatic driver sets up just the diagnostics and the tracers, and the adiabatic routine changes
  ! neither the thicknesses nor the temperature when there are no tracers.
  call begin(fx, c, "dia_adiabatic", [character(len=60) ::])
  h0 = c%h ; T0 = c%T ; nullify(ad)
  call adiabatic_driver_init(fx%Time, fx%G, fx%PF, fx%diag, ad, c%tfc)
  call check(error, associated(ad), .true., more="the adiabatic driver allocates a control structure")
  call check(error, associated(ad%tracer_flow_CSp, c%tfc), .true., more="the adiabatic driver stores the tracer flow")
  call check(error, associated(ad%diag, fx%diag), .true., more="the adiabatic driver stores the diagnostics")
  call adiabatic(c%h, c%tv, c%fluxes, dt_s*fx%US%s_to_T, fx%G, fx%GV, fx%US, ad)
  call check_real(error, maxval(abs(c%h - h0)), 0.0, thr=0.0, more="the adiabatic routine does not change h")
  call check_real(error, maxval(abs(c%T - T0)), 0.0, thr=0.0, more="the adiabatic routine does not change T")
  ! A second call with an associated control structure only warns and leaves it alone, in the adiabatic driver
  ! and in the registration of the restarts.
  call adiabatic_driver_init(fx%Time, fx%G, fx%PF, fx%diag, ad, c%tfc)
  call check(error, associated(ad%tracer_flow_CSp, c%tfc), .true., more="a second adiabatic init leaves ad alone")
  deallocate(ad)
  first => c%CS
  call register_diabatic_restarts(fx%G, fx%GV, fx%US, fx%PF, c%int_tide, c%restart, c%CS)
  call check(error, associated(c%CS, first), .true., more="a second registration leaves the control structure alone")
  call finish(fx, c)
end subroutine test_init_overrides

!> With no forcing and no diffusivity there is nothing to change the state: the temperature, salinity and
!! thickness are exactly as they were.  The boundary layer depth and the stress-driven viscosity outputs are finite.
subroutine test_zero(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dia_case), target :: c ! The state and structures of the test
  real, allocatable :: T0(:,:,:), S0(:,:,:), h0(:,:,:) ! The initial state [C ~> degC], [S ~> ppt], [H ~> m]

  call begin(fx, c, "dia_zero", [character(len=60) ::])
  T0 = c%T ; S0 = c%S ; h0 = c%h
  call step(fx, c)
  call check_real(error, maxval(abs(c%T - T0)) * fx%US%C_to_degC, 0.0, thr=0.0, &
                  more="the temperature is unchanged without forcing or diffusivity [degC]")
  call check_real(error, maxval(abs(c%S - S0)) * fx%US%S_to_ppt, 0.0, thr=0.0, &
                  more="the salinity is unchanged without forcing or diffusivity [ppt]")
  call check_real(error, maxval(abs(c%h - h0)) * fx%GV%H_to_m, 0.0, thr=0.0, &
                  more="the thicknesses are unchanged by the ALE diabatic driver [m]")
  call check_real(error, maxval(abs(c%tv%frazil)), 0.0, thr=0.0, more="no frazil forms in warm water")
  call finish(fx, c)
end subroutine test_zero

!> A heat flux through the surface of 100 W m-2 warms the top layer by the flux times the time step over the
!! heat capacity of the layer, and does not change the layers below it with no diffusivity.  All columns
!! (including the halo columns that the driver does not work on) have the same state, and no mass or salt is added.
subroutine test_heat_flux(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dia_case), target :: c ! The state and structures of the test
  real, allocatable :: T0(:,:,:) ! The initial temperature [C ~> degC]
  real :: heat0, salt0 ! The initial heat [J m-2] and salt [ppt m] of the column
  integer :: i, j, k, is, js

  call begin(fx, c, "dia_heat_flux", [character(len=60) ::])
  is = fx%G%isc ; js = fx%G%jsc
  c%fluxes%lw(:,:) = 80.0 * fx%US%W_m2_to_QRZ_T
  c%fluxes%sens(:,:) = 15.0 * fx%US%W_m2_to_QRZ_T
  c%fluxes%latent(:,:) = 5.0 * fx%US%W_m2_to_QRZ_T
  T0 = c%T ; heat0 = col_heat(fx, c, is, js) ; salt0 = col_salt(fx, c, is, js)
  call step(fx, c)
  call check_real(error, (c%T(is,js,1) - T0(is,js,1)) * fx%US%C_to_degC, &
                  100.0 * dt_s / (Cp_mks * rho0_mks(fx) * dz_m), thr=1.0e-12, &
                  more="the top layer warms by the flux times the time step over its heat capacity [degC]")
  do k=2,fx%GV%ke
    call check_real(error, (c%T(is,js,k) - T0(is,js,k)) * fx%US%C_to_degC, 0.0, thr=1.0e-13, &
                    more="layers below the top are unchanged without diffusivity [degC]")
  enddo
  call check_real(error, col_heat(fx, c, is, js) - heat0, 100.0 * dt_s, thr=1.0e-9 * 100.0 * dt_s, &
                  more="the heat of the column changes by the flux times the time step [J m-2]")
  call check_real(error, col_salt(fx, c, is, js), salt0, thr=1.0e-12 * salt0, more="the salt is unchanged [ppt m]")
  call check_real(error, col_depth(fx, c, is, js), 5.0*dz_m, thr=1.0e-12*5.0*dz_m, more="the depth is unchanged [m]")
  do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    if ((i >= fx%G%isc) .and. (i <= fx%G%iec) .and. (j >= fx%G%jsc) .and. (j <= fx%G%jec)) then
      call check_real_array(error, c%T(i,j,:) * fx%US%C_to_degC, c%T(is,js,:) * fx%US%C_to_degC, thr=1.0e-13, &
                            more="a horizontally uniform state stays uniform [degC]")
    endif
  enddo ; enddo
  call finish(fx, c)
end subroutine test_heat_flux

!> Precipitation of 0.1 kg m-2 s-1 and a salt flux of 1e-4 kg m-2 s-1 into the top layer, with no heat content in
!! the precipitation.  Rain thickens the top layer by P dt / rho0 and the salt is conserved by dilution, so the
!! salt content of the column is only changed by the salt flux, 1e-3 ppt m of salt per kg m-2 s-1 [(ppt m) / 1].
!! With no heat content in the water, the heat of the column is unchanged.
subroutine test_water_salt(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dia_case), target :: c ! The state and structures of the test
  real :: heat0, salt0, depth0 ! The initial heat [J m-2], salt [ppt m] and depth [m] of the column
  real :: flux ! The water flux [kg m-2 s-1]
  integer :: is, js

  call begin(fx, c, "dia_water_salt", [character(len=60) ::])
  is = fx%G%isc ; js = fx%G%jsc
  flux = 0.1
  c%fluxes%lprec(:,:) = flux * fx%US%kg_m3_to_R * fx%US%m_to_Z * fx%US%T_to_s
  heat0 = col_heat(fx, c, is, js) ; salt0 = col_salt(fx, c, is, js) ; depth0 = col_depth(fx, c, is, js)
  call step(fx, c)
  call check_real(error, col_depth(fx, c, is, js) - depth0, flux * dt_s / rho0_mks(fx), thr=1.0e-13, &
                  more="rain thickens the column by P dt / rho0 [m]")
  call check_real(error, col_salt(fx, c, is, js), salt0, thr=1.0e-12 * salt0, &
                  more="rain does not change the salt of the column [ppt m]")
  call check_real(error, col_heat(fx, c, is, js) - heat0, &
                  rho0_mks(fx) * Cp_mks * (flux * dt_s / rho0_mks(fx)) * T_top, thr=1.0e-9 * abs(heat0), &
                  more="rain arrives at the temperature of the top layer, adding its heat content [J m-2]")
  call check_real(error, c%T(is,js,1) * fx%US%C_to_degC, T_top, thr=1.0e-12, &
                  more="rain with no heat content leaves the top temperature unchanged [degC]")
  call check(error, c%S(is,js,1) < S_ref * fx%US%ppt_to_S, .true., more="rain freshens the top layer")
  call check_real(error, c%S(is,js,1) * fx%US%S_to_ppt, S_ref * dz_m / (dz_m + flux * dt_s / rho0_mks(fx)), &
                  thr=1.0e-10, more="the salinity of the top layer is diluted by the added water [ppt]")
  call finish(fx, c)

  call begin(fx, c, "dia_salt_flux", [character(len=60) ::])
  c%fluxes%salt_flux(:,:) = 1.0e-4 * fx%US%kg_m3_to_R * fx%US%m_to_Z * fx%US%T_to_s
  salt0 = col_salt(fx, c, is, js) ; depth0 = col_depth(fx, c, is, js)
  call step(fx, c)
  call check_real(error, col_salt(fx, c, is, js) - salt0, 1.0e-4 * dt_s / rho0_mks(fx) * 1000.0, thr=1.0e-12, &
                  more="a salt flux of F adds F dt / rho0 times 1000 ppt m of salt to the column")
  call check_real(error, col_depth(fx, c, is, js), depth0, thr=1.0e-12 * depth0, &
                  more="a salt flux does not change the depth [m]")
  call finish(fx, c)
end subroutine test_water_salt

!> A uniform background diffusivity of 1e-3 m2 s-1 spreads heat between layers.  The result is that of the
!! implicit solution of the diffusion equation, which is found here by Gaussian elimination, in each column, and
!! the heat and salt of each column are conserved.  A uniform salinity stays uniform.
subroutine test_background(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dia_case), target :: c ! The state and structures of the test
  real :: h_m(5), Kd(6), T0(5) ! The thicknesses [m], diffusivities [m2 s-1] and initial temperature [degC]
  real :: heat0, var0, var1 ! The initial heat [J m-2], and the variances of the initial and final temperature
  integer :: i, j, k, is, js

  call begin(fx, c, "dia_background", [character(len=60) :: 'KD = 1.0e-3', 'KD_MIN = 1.0e-3'])
  is = fx%G%isc ; js = fx%G%jsc
  h_m(:) = dz_m ; Kd(:) = 1.0e-3
  do k=1,5 ; T0(k) = c%T(is,js,k) * fx%US%C_to_degC ; enddo
  heat0 = col_heat(fx, c, is, js)
  call step(fx, c)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real_array(error, c%T(i,j,:) * fx%US%C_to_degC, implicit_diffusion(h_m, Kd, dt_s, T0), thr=1.0e-10, &
                          more="the temperature is the implicit diffusion solution [degC]")
    call check_real_array(error, c%S(i,j,:) * fx%US%S_to_ppt, [(S_ref, k=1,5)], thr=1.0e-12, &
                          more="a uniform salinity stays uniform [ppt]")
  enddo ; enddo
  call check_real(error, col_heat(fx, c, is, js), heat0, thr=1.0e-10 * heat0, &
                  more="diffusion conserves the heat of the column [J m-2]")
  var0 = sum((T0 - sum(T0)/5.0)**2)
  var1 = sum((c%T(is,js,:) * fx%US%C_to_degC - sum(c%T(is,js,:) * fx%US%C_to_degC)/5.0)**2)
  call check(error, var1 < var0, .true., more="diffusion reduces the variance of the temperature")
  call finish(fx, c)
end subroutine test_background

!> Geothermal heating of 0.1 W m-2 heats the bottom layer, which is thicker than GEOTHERMAL_THICKNESS, by
!! the flux times the time step over the heat capacity of the layer, and no other layer.  The internal heat
!! that is recorded is the heat input.
subroutine test_geothermal(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dia_case), target :: c ! The state and structures of the test
  real, allocatable :: T0(:,:,:) ! The initial temperature [C ~> degC]
  real :: heat0 ! The initial heat of the column [J m-2]
  integer :: k, is, js

  call begin(fx, c, "dia_geothermal", [character(len=60) :: 'DO_GEOTHERMAL = True', 'GEOTHERMAL_SCALE = 0.1'])
  is = fx%G%isc ; js = fx%G%jsc
  call check(error, c%CS%use_geothermal, .true., more="geothermal heating is used")
  T0 = c%T ; heat0 = col_heat(fx, c, is, js)
  call step(fx, c)
  call check_real(error, (c%T(is,js,5) - T0(is,js,5)) * fx%US%C_to_degC, 0.1 * dt_s / (Cp_mks * rho0_mks(fx) * dz_m), &
                  thr=1.0e-13, more="the bottom layer is warmed by the flux times the time step over its heat [degC]")
  do k=1,4
    call check_real(error, (c%T(is,js,k) - T0(is,js,k)) * fx%US%C_to_degC, 0.0, thr=1.0e-13, &
                    more="the layers above the bottom are not heated by geothermal heating [degC]")
  enddo
  call check_real(error, col_heat(fx, c, is, js) - heat0, 0.1 * dt_s, thr=1.0e-9 * 0.1 * dt_s, &
                  more="the column gains the geothermal flux times the time step [J m-2]")
  call finish(fx, c)
end subroutine test_geothermal

!> Water that is colder than the freezing point, -1.89 degC at 35 ppt, is warmed to it, with the heat that this
!! needs recorded as frazil.  With all of the water at -3 degC, each layer is brought to freezing and the frazil heat is
!! the heat capacity of the column times the 1.11 degC temperature change.  With only the bottom layer too cold, the
!! warm water above it is cooled by the heat that is needed (the heat of the column is conserved) and no frazil is left.
subroutine test_frazil(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dia_case), target :: c ! The state and structures of the test
  real :: Tf, heat0 ! The freezing point [degC] and the initial heat of the column [J m-2]
  integer :: k, is, js

  call begin(fx, c, "dia_frazil", [character(len=60) ::])
  is = fx%G%isc ; js = fx%G%jsc
  Tf = Tf_slope * S_ref
  c%T(:,:,:) = -3.0 * fx%US%degC_to_C
  call step(fx, c)
  do k=1,5
    call check_real(error, c%T(is,js,k) * fx%US%C_to_degC, Tf, thr=1.0e-12, &
        more="supercooled water is warmed to freezing [degC]")
  enddo
  call check_real(error, c%tv%frazil(is,js) * (fx%US%Q_to_J_kg * fx%US%RZ_to_kg_m2), &
                  rho0_mks(fx) * Cp_mks * 5.0 * dz_m * (Tf + 3.0), thr=1.0e-9 * rho0_mks(fx) * Cp_mks * 5.0 * dz_m, &
                  more="the frazil is the heat that warms the column to freezing [J m-2]")
  call finish(fx, c)

  ! With a surface pressure for the freezing point, which does not depend on pressure with this equation of state
  call begin(fx, c, "dia_frazil_bottom", [character(len=60) ::])
  allocate(c%fluxes%p_surf_full(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=5.0e5 * fx%US%kg_m3_to_R * &
           fx%US%m_s_to_L_T**2)
  c%T(:,:,5) = -3.0 * fx%US%degC_to_C
  heat0 = col_heat(fx, c, is, js)
  call step(fx, c)
  call check_real(error, c%T(is,js,5) * fx%US%C_to_degC, Tf, thr=1.0e-12, &
      more="the cold bottom layer is warmed to freezing [degC]")
  call check_real(error, c%T(is,js,4) * fx%US%C_to_degC, (T_top - 3.0*dT_dk) - (Tf + 3.0), thr=1.0e-12, &
                  more="the layer above is cooled by the heat that warms the bottom layer [degC]")
  call check_real(error, col_heat(fx, c, is, js), heat0, thr=1.0e-10 * abs(heat0), &
                  more="heat is conserved when the frazil heat is taken from the warm water above [J m-2]")
  call check_real(error, c%tv%frazil(is,js), 0.0, thr=0.0, more="no frazil remains when the water above is warm")
  call finish(fx, c)
end subroutine test_frazil

!> The ePBL scheme with a wind stress that has a friction velocity of 0.01 m s-1 and a surface cooling of 100 W m-2
!! mixes the upper layers more than the background diffusivity of KD = 1e-5 m2 s-1 alone, so the top two layers
!! are closer in temperature, and the heat of the column is that of the surface flux.  The boundary layer depth is
!! that of the ePBL module, within [h(1), the depth], and it is copied to the viscosity structure.
subroutine test_epbl(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dia_case), target :: c, c0 ! The state and structures of the test and of the reference without ePBL
  type(test_fixture_type), target :: fx0 ! The model setup of the reference
  real :: heat0 ! The initial heat of the column [J m-2]
  real :: gap, gap0 ! The temperature differences of the top two layers with and without ePBL [degC]
  integer :: is, js

  call begin(fx, c, "dia_epbl", [character(len=60) :: 'ENERGETICS_SFC_PBL = True', 'KD = 1.0e-5', &
                                 'KD_MIN = 1.0e-5'])
  is = fx%G%isc ; js = fx%G%jsc
  c%fluxes%ustar(:,:) = 0.01 * (fx%US%m_to_Z * fx%US%T_to_s)
  c%fluxes%ustar_gustless(:,:) = c%fluxes%ustar(:,:)
  c%fluxes%tau_mag(:,:) = rho0_mks(fx) * 0.01**2 * (fx%US%kg_m3_to_R * fx%US%m_to_Z**2 * fx%US%T_to_s**2)
  c%fluxes%lw(:,:) = -100.0 * fx%US%W_m2_to_QRZ_T
  heat0 = col_heat(fx, c, is, js)
  call step(fx, c)
  call check_real(error, col_heat(fx, c, is, js) - heat0, -100.0 * dt_s, thr=1.0e-8 * 100.0 * dt_s, &
                  more="the heat of the column changes by the surface flux times the time step [J m-2]")
  ! The boundary layer depth starts at 0, and ePBL gives at least the thickness of the top layer.
  call check(error, c%BLD(is,js) * fx%US%Z_to_m >= dz_m * (1.0 - 1.0e-12), .true., &
      more="the boundary layer depth is at least the top layer thickness")
  call check(error, c%BLD(is,js) * fx%US%Z_to_m <= 5.0*dz_m, .true., &
      more="the boundary layer depth is within the depth")
  call check_real(error, c%visc%MLD(is,js), c%BLD(is,js), thr=0.0, more="the mixed layer depth is copied to visc")
  gap = (c%T(is,js,1) - c%T(is,js,2)) * fx%US%C_to_degC
  call finish(fx, c)

  call begin(fx0, c0, "dia_epbl_ref", [character(len=60) :: 'KD = 1.0e-5', 'KD_MIN = 1.0e-5'])
  c0%fluxes%lw(:,:) = -100.0 * fx0%US%W_m2_to_QRZ_T
  call step(fx0, c0)
  gap0 = (c0%T(is,js,1) - c0%T(is,js,2)) * fx0%US%C_to_degC
  call check(error, gap < gap0, .true., more="ePBL mixes the top two layers more than the background diffusivity")
  call finish(fx0, c0)
end subroutine test_epbl

!> Convective mixing: with the top two layers statically unstable (the colder, denser water on top), the
!! CVMix convection scheme adds a diffusivity of 1 m2 s-1 at the unstable interface, and the temperature of
!! each column is the implicit solution with that diffusivity, which also conserves heat.
subroutine test_convection(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dia_case), target :: c ! The state and structures of the test
  real :: h_m(5), Kd(6), T0(5) ! The thicknesses [m], diffusivities [m2 s-1] and initial temperature [degC]
  real :: heat0 ! The initial heat of the column [J m-2]
  integer :: k, is, js

  call begin(fx, c, "dia_convection", [character(len=60) :: 'USE_CVMix_CONVECTION = True'])
  is = fx%G%isc ; js = fx%G%jsc
  call check(error, c%CS%use_CVMix_conv, .true., more="CVMix convection is used")
  c%T(:,:,1) = 10.0 * fx%US%degC_to_C ; c%T(:,:,2) = 14.0 * fx%US%degC_to_C
  h_m(:) = dz_m ; Kd(:) = 0.0 ; Kd(2:3) = 1.0
  do k=1,5 ; T0(k) = c%T(is,js,k) * fx%US%C_to_degC ; enddo
  heat0 = col_heat(fx, c, is, js)
  call step(fx, c)
  call check_real_array(error, c%T(is,js,:) * fx%US%C_to_degC, implicit_diffusion(h_m, Kd, dt_s, T0), thr=1.0e-9, &
                        more="convection adds a diffusivity of KD_CONV at the unstable interface [degC]")
  call check_real(error, col_heat(fx, c, is, js), heat0, thr=1.0e-10 * abs(heat0), &
                  more="convective mixing conserves heat [J m-2]")
  call finish(fx, c)

  call begin(fx, c, "dia_convection_leg", [character(len=60) :: 'USE_CVMix_CONVECTION = True', &
                                           'USE_LEGACY_DIABATIC_DRIVER = True'])
  c%T(:,:,1) = 10.0 * fx%US%degC_to_C ; c%T(:,:,2) = 14.0 * fx%US%degC_to_C
  call step(fx, c)
  call check_real_array(error, c%T(is,js,:) * fx%US%C_to_degC, implicit_diffusion(h_m, Kd, dt_s, T0), thr=1.0e-9, &
                        more="the legacy driver also adds the convective diffusivity [degC]")
  call finish(fx, c)
end subroutine test_convection

!> KPP with a surface cooling of 100 W m-2 and a friction velocity of 0.01 m s-1 mixes the top two layers
!! more than the background diffusivity of KD = 1e-5 m2 s-1 alone, the heat of the column is that of the surface flux
!! (the non-local transport only redistributes it) and the boundary layer depth is copied to the viscosity structure.
subroutine test_kpp(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dia_case), target :: c ! The state and structures of the test
  real :: heat0, gap, gap0 ! The initial heat of the column [J m-2] and the temperature differences between the top
                           ! two layers with and without KPP [degC]
  integer :: is, js

  call begin(fx, c, "dia_kpp", [character(len=60) :: 'USE_KPP = True', 'KD = 1.0e-5', 'KD_MIN = 1.0e-5'])
  is = fx%G%isc ; js = fx%G%jsc
  call check(error, c%CS%useKPP, .true., more="KPP is used")
  call check(error, c%CS%use_KPP, .true., more="USE_KPP")
  c%fluxes%ustar(:,:) = 0.01 * (fx%US%m_to_Z * fx%US%T_to_s)
  c%fluxes%ustar_gustless(:,:) = c%fluxes%ustar(:,:)
  c%fluxes%tau_mag(:,:) = rho0_mks(fx) * 0.01**2 * (fx%US%kg_m3_to_R * fx%US%m_to_Z**2 * fx%US%T_to_s**2)
  c%fluxes%lw(:,:) = -100.0 * fx%US%W_m2_to_QRZ_T
  heat0 = col_heat(fx, c, is, js)
  call step(fx, c)
  call check_real(error, col_heat(fx, c, is, js) - heat0, -100.0 * dt_s, thr=1.0e-8 * 100.0 * dt_s, &
                  more="the heat of the column changes by the surface flux times the time step [J m-2]")
  call check(error, c%BLD(is,js) > 0.0, .true., more="the boundary layer depth is positive")
  call check_real(error, c%visc%MLD(is,js), c%BLD(is,js), thr=0.0, more="the boundary layer depth is copied to visc")
  gap = (c%T(is,js,1) - c%T(is,js,2)) * fx%US%C_to_degC
  call finish(fx, c)

  call begin(fx, c, "dia_kpp_ref", [character(len=60) :: 'KD = 1.0e-5', 'KD_MIN = 1.0e-5'])
  c%fluxes%lw(:,:) = -100.0 * fx%US%W_m2_to_QRZ_T
  call step(fx, c)
  gap0 = (c%T(is,js,1) - c%T(is,js,2)) * fx%US%C_to_degC
  call check(error, gap < gap0, .true., more="KPP mixes the top two layers more than the background diffusivity")
  call finish(fx, c)
end subroutine test_kpp

!> Set the state and the forcing of the scenario: a nearly uniform stratification, with a net surface cooling, rain and
!! a salt flux, a wind with a friction velocity of 0.05 m s-1 and some penetrating shortwave radiation.
subroutine set_scenario(fx, c)
  type(test_fixture_type), intent(in)    :: fx !< The model setup
  type(dia_case),          intent(inout) :: c  !< The state and structures of the test
  integer :: k

  do k=1,5 ; c%T(:,:,k) = (T_top - dT_scn * real(k-1)) * fx%US%degC_to_C ; enddo
  c%fluxes%ustar(:,:) = 0.05 * (fx%US%m_to_Z * fx%US%T_to_s)
  c%fluxes%ustar_gustless(:,:) = c%fluxes%ustar(:,:)
  c%fluxes%tau_mag(:,:) = rho0_mks(fx) * 0.05**2 * (fx%US%kg_m3_to_R * fx%US%m_to_Z**2 * fx%US%T_to_s**2)
  c%fluxes%lw(:,:) = -600.0 * fx%US%W_m2_to_QRZ_T
  c%fluxes%sw(:,:) = 100.0 * fx%US%W_m2_to_QRZ_T
  c%fluxes%lprec(:,:) = 1.0e-4 * fx%US%kg_m3_to_R * fx%US%m_to_Z * fx%US%T_to_s
  c%fluxes%salt_flux(:,:) = 2.0e-6 * fx%US%kg_m3_to_R * fx%US%m_to_Z * fx%US%T_to_s
end subroutine set_scenario

!> Run a scenario with surface cooling, shortwave heating, rain, a salt flux, wind, geothermal heating and ePBL,
!! on a horizontally uniform state, for one time step, with the given parameters in addition to those that set up
!! the scenario, and return the results of the first interior column.
subroutine run_scenario(name, params, res, sppt_wt, epbl, lamult)
  character(len=*), intent(in)  :: name      !< The name of the test
  character(len=*), intent(in)  :: params(:) !< Parameters in addition to those of the scenario
  type(scenario_result), intent(out) :: res  !< The results
  real,   optional, intent(in)  :: sppt_wt   !< If present, the uniform stochastic weight of the tendencies [nondim]
  logical, optional, intent(in) :: epbl      !< If false, ePBL is not used, which is true by default
  logical, optional, intent(in) :: lamult    !< If true, the forcing has a Langmuir enhancement factor
  type(test_fixture_type), target :: fx ! The model setup
  type(dia_case), target :: c ! The state and structures of the test
  integer :: i, j, k, is, js
  logical :: use_ePBL

  use_ePBL = .true. ; if (present(epbl)) use_ePBL = epbl
  call begin(fx, c, name, [character(len=60) :: 'KD = 1.0e-5', 'KD_MIN = 1.0e-5', &
                           'DO_GEOTHERMAL = True', 'GEOTHERMAL_SCALE = 0.05', 'PEN_SW_NBANDS = 1', &
                           'ENERGETICS_SFC_PBL = '//merge('True ', 'False', use_ePBL), params], lamult=lamult)
  is = fx%G%isc ; js = fx%G%jsc
  call set_scenario(fx, c)
  if (present(sppt_wt)) then
    c%stoch%do_sppt = .true.
    allocate(c%stoch%sppt_wts(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=sppt_wt)
  endif
  call step(fx, c)
  res%T(:) = c%T(is,js,:) * fx%US%C_to_degC ; res%S(:) = c%S(is,js,:) * fx%US%S_to_ppt
  res%h(:) = c%h(is,js,:) * fx%GV%H_to_m ; res%Kv(:) = c%visc%Kv_shear(is,js,:) * fx%GV%HZ_T_to_m2_s
  res%BLD = c%BLD(is,js) * fx%US%Z_to_m
  res%frazil = c%tv%frazil(is,js) * (fx%US%Q_to_J_kg * fx%US%RZ_to_kg_m2)
  res%spread = 0.0
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    res%spread = max(res%spread, maxval(abs(c%T(i,j,:) - c%T(is,js,:))) * fx%US%C_to_degC, &
                     maxval(abs(c%S(i,j,:) - c%S(is,js,:))) * fx%US%S_to_ppt, &
                     maxval(abs(c%h(i,j,:) - c%h(is,js,:))) * fx%GV%H_to_m)
  enddo ; enddo
  if (present(sppt_wt)) deallocate(c%stoch%sppt_wts)
  call finish(fx, c)
end subroutine run_scenario

!> The results of the legacy driver, USE_LEGACY_DIABATIC_DRIVER, are those of the standard driver, as the
!! two differ only in their organization.
subroutine test_legacy(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(scenario_result) :: std, leg ! The results of the two drivers

  call run_scenario("dia_scn_std", [character(len=60) ::], std)
  call run_scenario("dia_scn_legacy", [character(len=60) :: 'USE_LEGACY_DIABATIC_DRIVER = True'], leg)
  call check_real_array(error, leg%T, std%T, thr=1.0e-10, more="the legacy driver gives the same temperature [degC]")
  call check_real_array(error, leg%S, std%S, thr=1.0e-10, more="the legacy driver gives the same salinity [ppt]")
  call check_real_array(error, leg%h, std%h, thr=1.0e-10, more="the legacy driver gives the same thicknesses [m]")
  call check_real(error, leg%BLD, std%BLD, thr=1.0e-10, &
      more="the legacy driver gives the same boundary layer depth [m]")
  call check_real(error, std%spread, 0.0, thr=1.0e-12, more="the scenario stays horizontally uniform")
  call check(error, std%T(1) /= 20.0, .true., more="the scenario changes the state")
  call run_scenario("dia_scn_std_noepbl", [character(len=60) ::], std, epbl=.false.)
  call run_scenario("dia_scn_leg_noepbl", [character(len=60) :: 'USE_LEGACY_DIABATIC_DRIVER = True'], leg, epbl=.false.)
  call check_real_array(error, leg%T, std%T, thr=1.0e-12, more="without ePBL the legacy temperature agrees [degC]")
  call check_real_array(error, leg%S, std%S, thr=1.0e-12, more="without ePBL the legacy salinity agrees [ppt]")
end subroutine test_legacy

!> The debugging checksums and the conservation statistics do not change the results, with bitwise identical state.
subroutine test_debug(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(scenario_result) :: std, dbg ! The results without and with the debugging output

  call run_scenario("dia_scn_nodbg", [character(len=60) ::], std)
  call run_scenario("dia_scn_dbg", [character(len=60) :: 'DEBUG = True', 'DEBUG_CONSERVATION = True'], dbg)
  call check_real_array(error, dbg%T, std%T, thr=0.0, more="debugging does not change the temperature")
  call check_real_array(error, dbg%S, std%S, thr=0.0, more="debugging does not change the salinity")
  call check_real_array(error, dbg%h, std%h, thr=0.0, more="debugging does not change the thicknesses")
  call run_scenario("dia_scn_nodbg_leg", [character(len=60) :: 'USE_LEGACY_DIABATIC_DRIVER = True'], std)
  call run_scenario("dia_scn_dbg_leg", [character(len=60) :: 'USE_LEGACY_DIABATIC_DRIVER = True', 'DEBUG = True', &
                                        'DEBUG_CONSERVATION = True'], dbg)
  call check_real_array(error, dbg%T, std%T, thr=0.0, more="legacy debugging does not change the temperature")
  call check_real_array(error, dbg%S, std%S, thr=0.0, more="legacy debugging does not change the salinity")
end subroutine test_debug

!> The ePBL viscosity is the Prandtl number times the ePBL diffusivity, which does not depend on the Prandtl number,
!! so doubling PRANDTL_EPBL doubles the viscosity and does not change the state.  Without any shear-driven diffusivity
!! or viscosity, adding the ePBL diffusivity and taking the larger of the two (EPBL_IS_ADDITIVE = False) agree.
subroutine test_epbl_modes(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(scenario_result) :: add1, add2, larger ! The results with Prandtl numbers of 1 and 2, and the larger-of mode

  call run_scenario("dia_epbl_pr1", [character(len=60) :: 'PRANDTL_EPBL = 1.0'], add1)
  call run_scenario("dia_epbl_pr2", [character(len=60) :: 'PRANDTL_EPBL = 2.0'], add2)
  call run_scenario("dia_epbl_max", [character(len=60) :: 'EPBL_IS_ADDITIVE = False'], larger)
  call check(error, maxval(add1%Kv) > 0.0, .true., more="ePBL gives a viscosity")
  call check_real_array(error, add2%Kv, 2.0 * add1%Kv, thr=1.0e-14 * maxval(add2%Kv), &
                        more="the viscosity is the Prandtl number times the diffusivity [m2 s-1]")
  call check_real_array(error, add2%T, add1%T, thr=0.0, more="the Prandtl number does not change the temperature")
  call check_real_array(error, larger%Kv, add1%Kv, thr=1.0e-14 * maxval(add1%Kv), &
                        more="the modes give the same viscosity without shear [m2 s-1]")
  call check_real_array(error, larger%T, add1%T, thr=1.0e-12, &
                        more="the modes give the same temperature without shear [degC]")
  call run_scenario("dia_epbl_pr1_leg", [character(len=60) :: 'USE_LEGACY_DIABATIC_DRIVER = True'], add2)
  call run_scenario("dia_epbl_max_leg", [character(len=60) :: 'EPBL_IS_ADDITIVE = False', &
                                         'USE_LEGACY_DIABATIC_DRIVER = True'], larger)
  call check_real_array(error, larger%Kv, add2%Kv, thr=1.0e-14 * maxval(add2%Kv), &
                        more="the legacy modes give the same viscosity without shear [m2 s-1]")
  call check_real_array(error, larger%T, add2%T, thr=1.0e-12, &
                        more="the legacy modes give the same temperature without shear [degC]")
end subroutine test_epbl_modes

!> The stochastic perturbation of the diabatic tendencies: the changes of the thickness, temperature and salinity
!! over the time step are multiplied by the weight (which is 1 for the usual result and 0 for no change, bounded by
!! the freezing point and zero salinity), for a uniform weight.
subroutine test_sppt(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(scenario_result) :: std, one, zero, half ! The results without perturbation and with weights of 1, 0 and 0.5
  real :: T0(5) ! The initial temperature [degC]
  integer :: k

  call run_scenario("dia_sppt_none", [character(len=60) ::], std)
  call run_scenario("dia_sppt_one", [character(len=60) ::], one, sppt_wt=1.0)
  call run_scenario("dia_sppt_zero", [character(len=60) ::], zero, sppt_wt=0.0)
  call run_scenario("dia_sppt_half", [character(len=60) ::], half, sppt_wt=0.5)
  do k=1,5 ; T0(k) = T_top - dT_scn * real(k-1) ; enddo
  call check_real_array(error, one%T, std%T, thr=1.0e-12, more="a weight of 1 gives the unperturbed temperature [degC]")
  call check_real_array(error, one%S, std%S, thr=1.0e-12, more="a weight of 1 gives the unperturbed salinity [ppt]")
  call check_real_array(error, one%h, std%h, thr=1.0e-12, more="a weight of 1 gives the unperturbed thicknesses [m]")
  call check_real_array(error, zero%T, T0, thr=1.0e-12, more="a weight of 0 gives no temperature change [degC]")
  call check_real_array(error, zero%S, [(S_ref, k=1,5)], thr=1.0e-12, &
      more="a weight of 0 gives no salinity change [ppt]")
  call check_real_array(error, zero%h, [(dz_m, k=1,5)], thr=1.0e-10, more="a weight of 0 gives no thickness change [m]")
  call check_real_array(error, half%T, 0.5 * (std%T + T0), thr=1.0e-12, &
                        more="a weight of 0.5 halves the temperature change [degC]")
  call check_real_array(error, half%h, 0.5 * (std%h + dz_m), thr=1.0e-12, &
                        more="a weight of 0.5 halves the thickness change [m]")
end subroutine test_sppt

!> Set all of the diagnostic handles of the control structure to be unavailable, as if they were not requested
subroutine disable_diagnostics(CS)
  type(diabatic_CS), intent(inout) :: CS !< The control structure of the diabatic driver

  CS%id_ea = -1 ; CS%id_eb = -1 ; CS%id_ea_t = -1 ; CS%id_eb_t = -1 ; CS%id_ea_s = -1 ; CS%id_eb_s = -1
  CS%id_Kd_heat = -1 ; CS%id_Kd_salt = -1 ; CS%id_Kd_int = -1 ; CS%id_Kd_ePBL = -1
  CS%id_Tdif = -1 ; CS%id_Sdif = -1 ; CS%id_Tadv = -1 ; CS%id_Sadv = -1
  CS%id_N2_dd = -1 ; CS%id_N2_salt_dd = -1 ; CS%id_N2_temp_dd = -1
  CS%id_MLD_003 = -1 ; CS%id_MLD_0125 = -1 ; CS%id_MLD_user = -1 ; CS%id_mlotstsq = -1
  CS%id_MLD_003_zr = -1 ; CS%id_MLD_003_rr = -1
  CS%id_MLD_EN1 = -1 ; CS%id_MLD_EN2 = -1 ; CS%id_MLD_EN3 = -1 ; CS%id_subMLN2 = -1
  CS%id_BMLD_EN1 = -1 ; CS%id_BMLD_EN2 = -1 ; CS%id_BMLD_EN3 = -1
  CS%id_u_predia = -1 ; CS%id_v_predia = -1 ; CS%id_h_predia = -1
  CS%id_T_predia = -1 ; CS%id_S_predia = -1 ; CS%id_e_predia = -1
  CS%id_diabatic_diff_temp_tend = -1 ; CS%id_diabatic_diff_saln_tend = -1
  CS%id_diabatic_diff_heat_tend = -1 ; CS%id_diabatic_diff_salt_tend = -1
  CS%id_diabatic_diff_heat_tend_2d = -1 ; CS%id_diabatic_diff_salt_tend_2d = -1 ; CS%id_diabatic_diff_h = -1
  CS%id_boundary_forcing_h = -1 ; CS%id_boundary_forcing_h_tendency = -1
  CS%id_boundary_forcing_temp_tend = -1 ; CS%id_boundary_forcing_saln_tend = -1
  CS%id_boundary_forcing_heat_tend = -1 ; CS%id_boundary_forcing_salt_tend = -1
  CS%id_boundary_forcing_heat_tend_2d = -1 ; CS%id_boundary_forcing_salt_tend_2d = -1
  CS%id_frazil_h = -1 ; CS%id_frazil_temp_tend = -1 ; CS%id_frazil_heat_tend = -1 ; CS%id_frazil_heat_tend_2d = -1
  CS%diabatic_diff_tendency_diag = .false. ; CS%boundary_forcing_tendency_diag = .false.
  CS%frazil_tendency_diag = .false. ; CS%Use_KdWork_diag = .false. ; CS%Use_N2_diag = .false.
end subroutine disable_diagnostics

!> Set the initial state and the forcing for the test of the diagnostics: the scenario, a salt flux that is partly left
!! behind by sea ice formation, and a column with a layer that is colder than the freezing point.
subroutine set_diag_scenario(fx, c)
  type(test_fixture_type), intent(in)    :: fx !< The model setup
  type(dia_case),          intent(inout) :: c  !< The state and structures of the test

  call set_scenario(fx, c)
  c%S(:,:,:) = S_ref * fx%US%ppt_to_S ; c%h(:,:,:) = dz_m * fx%GV%m_to_H
  c%fluxes%salt_left_behind(:,:) = 1.0e-6 * fx%US%kg_m3_to_R * fx%US%m_to_Z * fx%US%T_to_s
  c%fluxes%salt_flux(:,:) = c%fluxes%salt_left_behind(:,:)
  c%T(fx%G%isc+1,fx%G%jsc,:) = -3.0 * fx%US%degC_to_C
  c%tv%frazil(:,:) = 0.0 ; c%tv%internal_heat(:,:) = 0.0 ; c%tv%salt_deficit(:,:) = 0.0
end subroutine set_diag_scenario

!> The diagnostics of the diabatic driver, which the program that runs this test requests, are registered, and a time
!! step with them gives exactly the result of the same step without them.  The state has a column that is colder than
!! the freezing point, so that frazil forms, and the scenario of surface fluxes, geothermal heating and ePBL.
subroutine test_diagnostics_case(error, legacy)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  logical,                       intent(in)  :: legacy !< If true, use the legacy diabatic driver
  type(test_fixture_type), target :: fx ! The model setup
  type(dia_case), target :: c ! The state and structures of the test
  real, allocatable :: T1(:,:,:), S1(:,:,:), h1(:,:,:) ! The results with the diagnostics
  real, allocatable, target :: MLD_param(:,:), hML_param(:,:) ! The brine plume depths [Z ~> m], [H ~> m]
  integer :: is, js

  if (legacy) then
    ! The legacy driver is run with KPP instead of ePBL and the brine plume uses the 0.03 kg m-3 mixed layer depth.
    call begin(fx, c, "dia_diags_legacy", [character(len=60) :: &
        'USE_KPP = True', 'KD = 1.0e-5', 'KD_MIN = 1.0e-5', 'DO_GEOTHERMAL = True', &
        'GEOTHERMAL_SCALE = 0.05', 'DO_BRINE_PLUME = True', 'BRINE_PLUME_MLD_DEF = "MLD_003"', &
        'USE_LEGACY_DIABATIC_DRIVER = True'], lamult=.true.)
  else
    call begin(fx, c, "dia_diags", [character(len=60) :: &
        'ENERGETICS_SFC_PBL = True', 'KD = 1.0e-5', 'KD_MIN = 1.0e-5', 'DO_GEOTHERMAL = True', &
        'GEOTHERMAL_SCALE = 0.05', 'DO_BRINE_PLUME = True', 'DOUBLE_DIFFUSION = True'])
  endif
  is = fx%G%isc ; js = fx%G%jsc
  call check(error, c%CS%id_ea_t > 0, .true., more="ea_t is requested")
  call check(error, c%CS%id_Kd_heat > 0, .true., more="Kd_heat is requested")
  call check(error, c%CS%id_Kd_ePBL > 0, .not.legacy, more="Kd_ePBL is requested with ePBL only")
  call check(error, c%CS%id_MLD_003 > 0, .true., more="MLD_003 is requested")
  call check(error, c%CS%id_MLD_EN1 > 0, .true., more="MLD_EN1 is requested")
  call check(error, c%CS%id_BMLD_EN1 > 0, .true., more="BMLD_EN1 is requested")
  call check(error, c%CS%id_N2_dd > 0, .true., more="N2_diabatic is requested")
  call check(error, c%CS%id_frazil_heat_tend_2d > 0, .true., more="frazil_heat_tendency_2d is requested")
  call check(error, c%CS%id_diabatic_diff_heat_tend > 0, .true., more="the diffusive heat tendency is requested")
  call check(error, c%CS%id_boundary_forcing_heat_tend > 0, .true., &
      more="the boundary forcing heat tendency is requested")
  call check(error, c%CS%diabatic_diff_tendency_diag, .true., more="the diffusion tendency diagnostics are on")
  call check(error, c%CS%boundary_forcing_tendency_diag, .true., more="the boundary tendency diagnostics are on")
  call check(error, c%CS%frazil_tendency_diag, .true., more="the frazil diagnostics are on")
  call check(error, c%CS%Use_KdWork_diag, .true., more="the work diagnostics are on")
  call check(error, c%CS%Use_N2_diag, .true., more="the stratification diagnostics are on")
  call check(error, c%CS%MLD_param_EN1, .not.legacy, more="the brine plume depth is the energy-based depth")
  call check(error, c%CS%MLD_param_003, legacy, more="the brine plume depth is the density-based depth")
  allocate(MLD_param(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), hML_param(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), &
           source=0.0)
  c%visc%MLD_param => MLD_param ; c%visc%h_ML_param => hML_param
  if (legacy) allocate(c%tv%p_surf(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.0)
  allocate(c%fluxes%salt_left_behind(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.0)
  call set_diag_scenario(fx, c)
  call step(fx, c)
  T1 = c%T ; S1 = c%S ; h1 = c%h
  ! The whole column of this point is supercooled by 3 K, so the frazil heat is that of warming it to the freezing
  ! point, as in test_frazil, with the boundary and geothermal heating of the scenario adding 2e-4 of that.
  call check_real(error, c%tv%frazil(is+1,js) * (fx%US%Q_to_J_kg * fx%US%RZ_to_kg_m2), &
                  rho0_mks(fx) * Cp_mks * 5.0 * dz_m * (Tf_slope * S_ref + 3.0), &
                  thr=1.0e-3 * rho0_mks(fx) * Cp_mks * 5.0 * dz_m * (Tf_slope * S_ref + 3.0), &
                  more="frazil heat forms in the supercooled column [J m-2]")
  call check(error, c%BLD(is,js) > 0.0, .true., more="the boundary layer depth is set")
  call check(error, MLD_param(is,js) > 0.0, .true., more="the mixed layer depth for the brine plume is set")

  ! The same step without the diagnostics, from the same state.  ePBL starts its iteration for the boundary layer depth
  ! from the depth of the previous step, and the brine plume uses the mixed layer depth of the previous step, so
  ! those are reset.
  call disable_diagnostics(c%CS)
  c%CS%ePBL%ML_depth(:,:) = 0.0 ; MLD_param(:,:) = 0.0 ; hML_param(:,:) = 0.0
  call set_diag_scenario(fx, c)
  call step(fx, c)
  call check_real(error, maxval(abs(c%T(is:fx%G%iec,js:fx%G%jec,:) - T1(is:fx%G%iec,js:fx%G%jec,:))), 0.0, thr=0.0, &
                  more="the temperature does not depend on the diagnostics")
  call check_real(error, maxval(abs(c%S(is:fx%G%iec,js:fx%G%jec,:) - S1(is:fx%G%iec,js:fx%G%jec,:))), 0.0, thr=0.0, &
                  more="the salinity does not depend on the diagnostics")
  call check_real(error, maxval(abs(c%h(is:fx%G%iec,js:fx%G%jec,:) - h1(is:fx%G%iec,js:fx%G%jec,:))), 0.0, thr=0.0, &
                  more="the thicknesses do not depend on the diagnostics")
  nullify(c%visc%MLD_param) ; nullify(c%visc%h_ML_param)
  deallocate(MLD_param, hML_param, c%fluxes%salt_left_behind) ; nullify(c%fluxes%salt_left_behind)
  if (associated(c%tv%p_surf)) deallocate(c%tv%p_surf)
  nullify(c%tv%p_surf)
  call finish(fx, c)
end subroutine test_diagnostics_case

!> The diagnostics of the standard driver
subroutine test_diagnostics(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call test_diagnostics_case(error, .false.)
end subroutine test_diagnostics

!> The diagnostics of the legacy driver
subroutine test_diagnostics_legacy(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call test_diagnostics_case(error, .true.)
end subroutine test_diagnostics_legacy

!> KPP in the legacy driver gives the same result as in the standard driver, to roundoff, in the debugging mode (which
!! gives bitwise identical results), and with a Langmuir enhancement factor of 1.
subroutine test_kpp_legacy(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(scenario_result) :: std, leg, dbg, lam ! The results of the standard, legacy, debugging and Langmuir runs

  call run_scenario("dia_kpp_std", [character(len=60) :: 'USE_KPP = True'], std, epbl=.false.)
  call run_scenario("dia_kpp_leg", [character(len=60) :: 'USE_KPP = True', 'USE_LEGACY_DIABATIC_DRIVER = True'], &
                    leg, epbl=.false.)
  call check_real_array(error, leg%T, std%T, thr=1.0e-10, more="KPP in the legacy driver gives the same temperature")
  call check_real_array(error, leg%S, std%S, thr=1.0e-10, more="KPP in the legacy driver gives the same salinity")
  call check_real(error, leg%BLD, std%BLD, thr=1.0e-10, more="KPP in the legacy driver gives the same depth [m]")
  call check(error, std%BLD > 0.0, .true., more="KPP sets the boundary layer depth")
  call run_scenario("dia_kpp_dbg", [character(len=60) :: 'USE_KPP = True', 'DEBUG = True', &
                                  'DEBUG_CONSERVATION = True'], &
                    dbg, epbl=.false.)
  call check_real_array(error, dbg%T, std%T, thr=0.0, more="debugging does not change the temperature with KPP")
  call run_scenario("dia_kpp_dbg_leg", [character(len=60) :: 'USE_KPP = True', 'DEBUG = True', &
                    'USE_LEGACY_DIABATIC_DRIVER = True', 'TRACER_TRIDIAG = True'], dbg, epbl=.false.)
  call check_real_array(error, dbg%T, leg%T, thr=1.0e-10, more="the tracer tridiagonal solver agrees with the other")
  call run_scenario("dia_kpp_lam", [character(len=60) :: 'USE_KPP = True'], lam, epbl=.false., lamult=.true.)
  call check_real_array(error, lam%T, std%T, thr=1.0e-10, more="a Langmuir enhancement factor of 1 changes nothing")
  call run_scenario("dia_kpp_lam_leg", [character(len=60) :: 'USE_KPP = True', 'USE_LEGACY_DIABATIC_DRIVER = True'], &
                    lam, epbl=.false., lamult=.true.)
  call check_real_array(error, lam%T, leg%T, thr=1.0e-10, &
      more="a legacy Langmuir enhancement factor of 1 changes nothing")
end subroutine test_kpp_legacy

!> With double diffusion the salt and heat diffusivities are those of the diffusivity driver, which adds to the
!! background value for salt fingering, so that the temperature and salinity of each column are the implicit
!! diffusion solutions with those diffusivities.  The state is warm and salty above cold and fresh water, with a
!! density ratio of 1.25, in the regime of salt fingers, and is statically stable.  The legacy driver conserves heat
!! and salt, and also makes the salinity more uniform than diffusion with the background diffusivity alone.
subroutine test_double_diffusion(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dia_case), target :: c ! The state and structures of the test
  real, allocatable :: u_h(:,:,:), v_h(:,:,:), Kd(:,:,:), KdT(:,:,:), KdS(:,:,:) ! Velocities at tracer points
                         ! [L T-1 ~> m s-1] and diffusivities [H Z T-1 ~> m2 s-1]
  real :: h_m(5), KdT_m(6), KdS_m(6), T0(5), S0(5) ! The thicknesses [m], diffusivities [m2 s-1], initial
                         ! temperature [degC] and salinity [ppt]
  real :: heat0, salt0, S_dd, S_bg ! The initial heat [J m-2] and salt [ppt m] of a column and the salinity
                         ! differences between the top two layers with and without double diffusion [ppt]
  integer :: k, is, js

  call begin(fx, c, "dia_ddiff", [character(len=60) :: 'DOUBLE_DIFFUSION = True'])
  is = fx%G%isc ; js = fx%G%jsc
  call check(error, c%CS%double_diffuse, .true., more="double diffusion is used")
  do k=1,5
    c%T(:,:,k) = (T_top - dT_dk * real(k-1)) * fx%US%degC_to_C
    c%S(:,:,k) = (S_ref - 0.4 * real(k-1)) * fx%US%ppt_to_S
  enddo
  allocate(u_h, v_h, mold=c%h)
  allocate(Kd(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,6), KdT(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,6), &
           KdS(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,6), source=0.0)
  u_h(:,:,:) = 0.0 ; v_h(:,:,:) = 0.0
  call set_diffusivity(c%u, c%v, c%h, u_h, v_h, c%tv, c%fluxes, c%CS%optics, c%visc, dt_s*fx%US%s_to_T, Kd, &
                       fx%G, fx%GV, fx%US, c%CS%set_diff_CSp, c%CS%VBF, Kd_extra_T=KdT, Kd_extra_S=KdS)
  h_m(:) = dz_m
  KdT_m(:) = (Kd(is,js,:) + KdT(is,js,:)) * fx%GV%HZ_T_to_m2_s
  KdS_m(:) = (Kd(is,js,:) + KdS(is,js,:)) * fx%GV%HZ_T_to_m2_s
  do k=1,5 ; T0(k) = c%T(is,js,k) * fx%US%C_to_degC ; S0(k) = c%S(is,js,k) * fx%US%S_to_ppt ; enddo
  call check(error, maxval(KdS_m) > maxval(KdT_m), .true., more="salt fingers diffuse salt faster than heat")
  call check(error, maxval(KdS_m) > 1.0e-5, .true., more="salt fingers add to the background diffusivity")
  call step(fx, c)
  call check_real_array(error, c%T(is,js,:) * fx%US%C_to_degC, implicit_diffusion(h_m, KdT_m, dt_s, T0), thr=1.0e-10, &
                        more="the temperature is the implicit diffusion solution with its diffusivity [degC]")
  call check_real_array(error, c%S(is,js,:) * fx%US%S_to_ppt, implicit_diffusion(h_m, KdS_m, dt_s, S0), thr=1.0e-10, &
                        more="the salinity is the implicit diffusion solution with its diffusivity [ppt]")
  S_dd = (c%S(is,js,1) - c%S(is,js,2)) * fx%US%S_to_ppt
  deallocate(u_h, v_h, Kd, KdT, KdS)
  call finish(fx, c)

  call begin(fx, c, "dia_ddiff_ref", [character(len=60) ::])
  do k=1,5
    c%T(:,:,k) = (T_top - dT_dk * real(k-1)) * fx%US%degC_to_C
    c%S(:,:,k) = (S_ref - 0.4 * real(k-1)) * fx%US%ppt_to_S
  enddo
  call step(fx, c)
  S_bg = (c%S(is,js,1) - c%S(is,js,2)) * fx%US%S_to_ppt
  call check(error, S_dd < S_bg, .true., more="double diffusion mixes the salinity more than the background")
  call finish(fx, c)

  call begin(fx, c, "dia_ddiff_leg", [character(len=60) :: 'DOUBLE_DIFFUSION = True', &
                                      'USE_LEGACY_DIABATIC_DRIVER = True'])
  do k=1,5
    c%T(:,:,k) = (T_top - dT_dk * real(k-1)) * fx%US%degC_to_C
    c%S(:,:,k) = (S_ref - 0.4 * real(k-1)) * fx%US%ppt_to_S
  enddo
  heat0 = col_heat(fx, c, is, js) ; salt0 = col_salt(fx, c, is, js)
  call step(fx, c)
  call check_real(error, col_heat(fx, c, is, js), heat0, thr=1.0e-10 * heat0, &
                  more="the legacy driver conserves heat with double diffusion [J m-2]")
  call check_real(error, col_salt(fx, c, is, js), salt0, thr=1.0e-10 * salt0, &
                  more="the legacy driver conserves salt with double diffusion [ppt m]")
  call check(error, (c%S(is,js,1) - c%S(is,js,2)) * fx%US%S_to_ppt < S_bg, .true., &
             more="double diffusion in the legacy driver mixes the salinity more than the background")
  call finish(fx, c)
end subroutine test_double_diffusion

!> Mixing of passive tracers in massless layers (MIX_BOUNDARY_TRACER_ALE), with a bottom boundary layer diffusivity
!! for tracers, and the test of the energy requirement of mixing (DEBUG_ENERGY_REQ), only change what
!! is given to the tracer packages and what is written, so the temperature, salinity and thicknesses are
!! exactly those without them.
subroutine test_tracer_mixing(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(scenario_result) :: std, mix, req ! The results without and with the options

  call run_scenario("dia_trmix_ref", [character(len=60) ::], std)
  call run_scenario("dia_trmix", [character(len=60) :: 'MIX_BOUNDARY_TRACER_ALE = True', 'KD_MIN_TR = 1.0e-5', &
                                  'KD_BBL_TR = 1.0e-4'], mix)
  call check_real_array(error, mix%T, std%T, thr=0.0, more="tracer mixing does not change the temperature")
  call check_real_array(error, mix%S, std%S, thr=0.0, more="tracer mixing does not change the salinity")
  call run_scenario("dia_trmix_leg", [character(len=60) :: 'MIX_BOUNDARY_TRACER_ALE = True', 'KD_MIN_TR = 1.0e-5', &
                                      'KD_BBL_TR = 1.0e-4', 'USE_LEGACY_DIABATIC_DRIVER = True'], mix)
  call check_real_array(error, mix%S, std%S, thr=1.0e-10, more="legacy tracer mixing does not change the salinity")
  ! A diffusive thickness in the bottom boundary layer that is deeper than the bottom layer
  call run_scenario("dia_trmix_bbl", [character(len=60) :: 'MIX_BOUNDARY_TRACER_ALE = True', 'KD_MIN_TR = 1.0e-5', &
                                      'KD_BBL_TR = 20.0'], mix)
  call check_real_array(error, mix%S, std%S, thr=0.0, more="a deep tracer boundary layer does not change the salinity")
  call run_scenario("dia_trmix_bbl_leg", [character(len=60) :: 'KD_MIN_TR = 1.0e-5', 'KD_BBL_TR = 20.0', &
                                          'MIX_BOUNDARY_TRACER_ALE = True', 'USE_LEGACY_DIABATIC_DRIVER = True'], mix)
  call check_real_array(error, mix%S, std%S, thr=1.0e-10, more="legacy deep tracer boundary layer leaves S alone")
  call run_scenario("dia_trmix_dd", [character(len=60) :: 'MIX_BOUNDARY_TRACERS = False', 'DOUBLE_DIFFUSION = True', &
                                      'USE_LEGACY_DIABATIC_DRIVER = True'], mix)
  call run_scenario("dia_trmix_dd_ale", [character(len=60) :: 'MIX_BOUNDARY_TRACERS = False', &
                                      'DOUBLE_DIFFUSION = True'], &
                    req)
  call check_real_array(error, mix%S, req%S, thr=1.0e-8, &
      more="the drivers agree with double diffusion and no tracer mixing")
  call run_scenario("dia_req", [character(len=60) :: 'DEBUG_ENERGY_REQ = True'], req)
  call check_real_array(error, req%T, std%T, thr=0.0, more="the energy requirement test does not change T")
  call check_real_array(error, req%S, std%S, thr=0.0, more="the energy requirement test does not change S")
end subroutine test_tracer_mixing

!> A sponge that relaxes the temperature to 10 degC with a time scale of 3600 s changes the temperature of each
!! layer of a column that has no other changes to (T + d 10) / (1 + d), with d = dt / 3600 s, and does not change
!! the salinity, in both the standard and the legacy drivers.
subroutine test_sponge(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dia_case), target :: c ! The state and structures of the test
  real :: T0(5), d ! The initial temperature [degC] and the damping per time step [nondim]
  integer :: k, n, is, js

  d = dt_s / 3600.0
  do n=1,2
    call begin(fx, c, "dia_sponge"//char(48+n), [character(len=60) :: 'SPONGE = True', 'ODA_INCUPD = True', &
               'USE_LEGACY_DIABATIC_DRIVER = '//merge('True ', 'False', n == 2), &
               'DEBUG = '//merge('True ', 'False', n == 2)], sponge=.true.)
    is = fx%G%isc ; js = fx%G%jsc
    call check(error, c%CS%use_sponge, .true., more="SPONGE")
    call check(error, c%CS%use_oda_incupd, .true., more="ODA_INCUPD")
    call check(error, associated(c%CS%ALE_sponge_CSp, c%ALE_sponge), .true., more="the sponge is stored")
    do k=1,5 ; T0(k) = c%T(is,js,k) * fx%US%C_to_degC ; enddo
    call step(fx, c)
    call check_real_array(error, c%T(is,js,:) * fx%US%C_to_degC, (T0 + 10.0 * d) / (1.0 + d), thr=1.0e-10, &
                          more="the sponge relaxes the temperature to its target [degC]")
    call check_real_array(error, c%S(is,js,:) * fx%US%S_to_ppt, [(S_ref, k=1,5)], thr=1.0e-12, &
                          more="the sponge does not change the salinity [ppt]")
    call finish(fx, c)
  enddo
end subroutine test_sponge

end module MOM_diabatic_driver_tests
