! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the CVMix K-Profile Parameterization (KPP) wrapper: its initialization, the boundary layer depth,
!! the diffusivities and non-local transport, and the application of the non-local transport to a tracer.
!!
!! The tests use the shared grid of the test fixture (a flat 4 x 3 x 5 Cartesian grid with a uniform Coriolis
!! parameter from F_0), a linear equation of state, rho = 1000 - 0.2 T + 0.8 S, and horizontally uniform columns
!! of five 10 m layers with a uniform temperature gradient, so that the buoyancy frequency is uniform and the
!! bulk Richardson number of the column can be found by hand.  Most of the expected values come from an
!! independent implementation of the equations of Large et al. (1994) for this column in the functions
!! expected_bld, expected_K and expected_nlt below, using linear interpolation of the bulk Richardson number,
!! which gives the boundary layer depth in closed form.  Forcing and results are in MKS units and are converted
!! with the unit scaling and the vertical grid of the fixture, so that running the suite with dimensional
!! rescaling tests dimensional consistency.
module MOM_CVMix_KPP_tests

use MOM_CVMix_KPP, only : KPP_CS, register_KPP_restarts, KPP_init, KPP_compute_BLD, KPP_calculate, KPP_end
use MOM_CVMix_KPP, only : KPP_NonLocalTransport, KPP_NonLocalTransport_temp, KPP_NonLocalTransport_saln
use MOM_CVMix_KPP, only : KPP_get_BLD
use MOM_diag_mediator, only : register_diag_field
use MOM_EOS, only : EOS_type, EOS_init
use MOM_restart, only : MOM_restart_CS
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
use MOM_testdrive_utils, only : check, check_real, check_real_array, to_string
use MOM_tracer_types, only : tracer_type
use MOM_variables, only : thermo_var_ptrs
use MOM_wave_interface, only : wave_parameters_CS
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, collect_diag_tests

integer, parameter :: nz = 5 !< The number of layers in the fixture grid
real, parameter :: dz_m = 10.0 !< The thickness of each layer [m]
real, parameter :: g_mks = 9.80 !< The default gravitational acceleration [m s-2]
real, parameter :: Rho0_mks = 1035.0 !< The default Boussinesq reference density of the fixture [kg m-3]
real, parameter :: kappa = 0.4 !< The default von Karman constant [nondim]
real, parameter :: dt_s = 3600.0 !< The time step used for the non-local transport [s]
real, parameter :: surf_ext = 0.1 !< The default fraction of the boundary layer in the surface layer [nondim]
character(len=60), parameter :: eos_lines(1) = [ character(len=60) :: 'EQN_OF_STATE = "LINEAR"' ] !< The
                       !! parameters of the equation of state for tests that use it
real, parameter :: sqrt17 = sqrt(17.0) !< The square root of 17, which sets the constants of the scalar velocity
                       !! scale in KPP [nondim]

!> The thermodynamic state of a test, which the thermo_var_ptrs points to
type :: column_state
  type(EOS_type) :: EOS !< The equation of state
  type(thermo_var_ptrs) :: tv !< The thermodynamic state
  real, allocatable :: T3(:,:,:) !< Temperature, which tv points to [C ~> degC]
  real, allocatable :: S3(:,:,:) !< Salinity, which tv points to [S ~> ppt]
end type column_state

!> The results of the diffusivity calculation, in MKS units
type :: calc_result
  real, allocatable :: Kt(:,:,:) !< The heat diffusivity at interfaces [m2 s-1]
  real, allocatable :: Ks(:,:,:) !< The salt diffusivity at interfaces [m2 s-1]
  real, allocatable :: Kv(:,:,:) !< The viscosity at interfaces [m2 s-1]
  real, allocatable :: NLTt(:,:,:) !< The non-local transport of heat at interfaces [nondim]
  real, allocatable :: NLTs(:,:,:) !< The non-local transport of salt at interfaces [nondim]
end type calc_result

contains

!> Collect the tests of the KPP wrapper
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("constants of the test column are those of the fixture", test_constants), &
    new_unittest("init with USE_KPP false does nothing", test_init_unused), &
    new_unittest("init defaults are the documented values", test_init_defaults), &
    new_unittest("init reads and rescales the parameters", test_init_overrides), &
    new_unittest("no forcing in a stable column gives the top layer and no diffusivity", test_no_forcing), &
    new_unittest("boundary layer depth follows the bulk Richardson criterion in closed form", test_bld_closed_form), &
    new_unittest("boundary layer deepens with ustar, cooling and Ri_crit but not with heating", test_bld_monotonic), &
    new_unittest("resolved shear and the minimum unresolved shear change the boundary layer depth", test_bld_shear), &
    new_unittest("interpolation types keep the depth between the bracketing layer centers", test_bld_interp), &
    new_unittest("Ekman and Monin-Obukhov limits and the minimum depth apply", test_bld_limits), &
    new_unittest("a well mixed column fills the column except with the bounds bug", test_bld_mixed), &
    new_unittest("a fixed boundary layer depth is used, no shallower than the top layer", test_bld_fixed), &
    new_unittest("neutral diffusivity profile is K = h w sigma (1-sigma)^2 with enhanced diffusion", test_profile), &
    new_unittest("diffusivity and viscosity profiles under cooling and heating use the velocity scales", &
        test_profile_buoyancy), &
    new_unittest("diffusivity vanishes at the base of the boundary layer without enhancement", test_profile_base), &
    new_unittest("non-local transport shapes follow their formulas", test_nlt_shapes), &
    new_unittest("shortwave methods choose the surface buoyancy flux", test_sw_methods), &
    new_unittest("matching the interior diffusivity is continuous at the base of the boundary layer", test_matching), &
    new_unittest("additive, replacing, zero and passive modes change only the output diffusivity", test_modes), &
    new_unittest("the non-local tendency of a tracer only redistributes the surface flux", test_nlt_tracer), &
    new_unittest("the non-local transport options of tracers", test_nlt_options), &
    new_unittest("smoothing the boundary layer depth applies the 1-1-4-1-1 filter", test_smoothing), &
    new_unittest("uniform columns give identical results and land is skipped", test_uniform_and_land), &
    new_unittest("a vanished layer is inflated with the zero thickness work-around", test_vanished_layer), &
    new_unittest("KPP_get_BLD converts the depth and KPP_end releases the control structure", test_get_bld_end), &
    new_unittest("debugging output does not change the results", test_debug), &
    new_unittest("ParabolicNonLocal gives a unit non-local coefficient", test_nlt_parabolic), &
    new_unittest("init maps the nonlocal shape and shortwave options", test_init_options), &
    new_unittest("init reads the Langmuir options", test_init_langmuir) ]
end subroutine collect_tests

!> Collect the test of the diagnostics of the KPP wrapper.  The diagnostics are requested by the driver, and FMS stops
!! if a diagnostic is registered twice, so there is a single test, which is in a program of its own.
subroutine collect_diag_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("diagnostics are registered, filled and posted", test_diagnostics) ]
end subroutine collect_diag_tests

!> The result of the "wind-driven" equation for the scalar or momentum velocity scale, 1/phi, of Large et al.
!! (1994) for the stability parameter zeta [nondim].
real function phi_inv(zeta, momentum)
  real,    intent(in) :: zeta !< The stability parameter, zeta = sigma h kappa B / ustar^3 [nondim]
  logical, intent(in) :: momentum !< If true, give the momentum function, otherwise the scalar function
  ! Local variables
  real :: zeta_m, zeta_s ! The limits of the quarter and half power laws, as CVMix defaults [nondim]
  real :: a_m, c_m, a_s, c_s ! The coefficients of the convective limit [nondim]

  zeta_m = -0.2 ; zeta_s = -1.0
  a_m = ((1.0 - 16.0*zeta_m)**(-0.25)) * (1.0 - 4.0*zeta_m) ; c_m = ((1.0 - 16.0*zeta_m)**(-0.25)) * 12.0
  a_s = sqrt17 * (1.0 + 8.0*zeta_s) ; c_s = 24.0 * sqrt17
  if (zeta >= 0.0) then
    phi_inv = 1.0 / (1.0 + 5.0*zeta)
  elseif (momentum) then
    if (zeta >= zeta_m) then ; phi_inv = (1.0 - 16.0*zeta)**0.25
    else ; phi_inv = (a_m - c_m*zeta)**(1.0/3.0) ; endif
  else
    if (zeta >= zeta_s) then ; phi_inv = sqrt(1.0 - 16.0*zeta)
    else ; phi_inv = (a_s - c_s*zeta)**(1.0/3.0) ; endif
  endif
end function phi_inv

!> The turbulent velocity scale, kappa ustar / phi, at a fractional depth sigma in a boundary layer of depth OBL,
!! when the surface layer extent is surf_ext and the surface buoyancy flux is B [m s-1].
real function wscale(ustar, B, sigma, OBL, momentum)
  real,    intent(in) :: ustar !< The friction velocity [m s-1]
  real,    intent(in) :: B     !< The surface buoyancy flux [m2 s-3]
  real,    intent(in) :: sigma !< The fractional depth in the boundary layer [nondim]
  real,    intent(in) :: OBL   !< The boundary layer depth [m]
  logical, intent(in) :: momentum !< If true, find the momentum velocity scale, otherwise the scalar one

  wscale = 0.0
  if (ustar > 0.0) wscale = kappa * ustar * phi_inv(min(surf_ext, sigma) * OBL * B * kappa / ustar**3, momentum)
end function wscale

!> The bulk Richardson number criterion boundary layer depth [m] of the uniform column, with a temperature that
!! drops by dTdk per layer and zero buoyancy flux below the surface, using linear interpolation of the bulk
!! Richardson number between layer centers.  The unresolved shear is that of Large et al. (1994), with the
!! Danabasoglu et al. (2006) coefficient.  The layer thicknesses are 10 m.
real function expected_bld(ustar, B, dTdk, uvel, Ri_crit, Vt2_min, f_cor, ekman, mon_obuk, min_obl)
  real,           intent(in) :: ustar !< The friction velocity [m s-1]
  real,           intent(in) :: B     !< The surface buoyancy flux [m2 s-3]
  real,           intent(in) :: dTdk  !< The temperature drop per layer [degC]
  real, optional, intent(in) :: uvel(nz) !< The zonal velocity in each layer [m s-1]
  real, optional, intent(in) :: Ri_crit !< The critical bulk Richardson number, by default 0.3 [nondim]
  real, optional, intent(in) :: Vt2_min !< The minimum unresolved shear, by default 1e-10 [m2 s-2]
  real, optional, intent(in) :: f_cor !< The Coriolis parameter, needed for the Ekman limit [s-1]
  logical, optional, intent(in) :: ekman !< If true, limit the depth to the Ekman depth
  logical, optional, intent(in) :: mon_obuk !< If true, limit the depth to the Monin-Obukhov depth
  real,           intent(in), optional :: min_obl !< The minimum boundary layer depth [m]
  ! Local variables
  real :: gr, Ric, vtmin, N(nz+1), Ri(nz), d(nz), ws, Cv, Vtc, dU2, Vt2, db, limit, u(nz), c_s
  integer :: k, m

  Ric = 0.3 ; if (present(Ri_crit)) Ric = Ri_crit
  vtmin = 1.0e-10 ; if (present(Vt2_min)) vtmin = Vt2_min
  u(:) = 0.0 ; if (present(uvel)) u(:) = uvel(:)
  gr = g_mks / Rho0_mks
  N(:) = 0.0 ; if (dTdk > 0.0) N(2:nz) = sqrt(gr * 0.2 * dTdk / dz_m)
  c_s = 24.0 * sqrt17
  Vtc = sqrt(0.2 / (c_s * surf_ext)) / (kappa**2)
  do k=1,nz
    d(k) = dz_m * (real(k) - 0.5)
    ws = wscale(ustar, B, 1.0, d(k), .false.)
    if (N(k+1) < 0.002) then ; Cv = 2.1 - 200.0*N(k+1) ; else ; Cv = 1.7 ; endif
    Vt2 = max(vtmin, Cv * Vtc * d(k) * N(k+1) * ws / Ric)
    dU2 = (u(k) - u(1))**2
    db = gr * 0.2 * dTdk * real(k-1)
    Ri(k) = (1.0 - 0.5*surf_ext) * d(k) * db / (dU2 + Vt2)
  enddo
  limit = d(nz)
  if (present(ekman)) then ; if (ekman .and. (B > 0.0) .and. present(f_cor)) &
    limit = min(limit, 0.7 * ustar / abs(f_cor))
  endif
  if (present(mon_obuk)) then ; if (mon_obuk .and. (B > 0.0)) limit = min(limit, ustar**3 / (B * kappa)) ; endif
  m = nz + 1
  do k=1,nz ; if (Ri(k) > Ric) then ; m = k ; exit ; endif ; enddo
  if (m == nz + 1) then
    expected_bld = limit
  elseif (m == 1) then
    expected_bld = d(1)
  else
    expected_bld = d(m-1) + (Ric - Ri(m-1)) / (Ri(m) - Ri(m-1)) * dz_m
    if (m == 2) expected_bld = max(expected_bld, d(1))
    expected_bld = min(expected_bld, limit)
  endif
  if (present(min_obl)) expected_bld = max(expected_bld, min_obl)
  ! The depth is no shallower than the top layer, and no deeper than the bottom of the column
  expected_bld = min(max(expected_bld, dz_m), dz_m * real(nz))
end function expected_bld

!> The index (plus a fraction) of the layer that contains the boundary layer base, in the way that CVMix reports
!! it: the layer index plus 0.25 if the depth is above the layer center, or plus 0.75 otherwise.
real function expected_kobl(OBL)
  real, intent(in) :: OBL !< The boundary layer depth [m]
  integer :: kw

  expected_kobl = real(nz) + 0.75
  do kw=1,nz
    if (OBL < dz_m * real(kw)) then
      if (OBL < dz_m * (real(kw) - 0.5)) then ; expected_kobl = real(kw) + 0.25
      else ; expected_kobl = real(kw) + 0.75 ; endif
      exit
    endif
  enddo
end function expected_kobl

!> The diffusivity or viscosity at interfaces in a boundary layer of depth OBL, using the simple shape function
!! sigma (1 - sigma)^2, with no interior diffusivity, and with the enhanced diffusion of the interface below the
!! boundary layer, when asked for.
function expected_K(OBL, ustar, B, momentum, enhance) result(K)
  real,    intent(in) :: OBL   !< The boundary layer depth [m]
  real,    intent(in) :: ustar !< The friction velocity [m s-1]
  real,    intent(in) :: B     !< The surface buoyancy flux [m2 s-3]
  logical, intent(in) :: momentum !< If true, find the viscosity, otherwise the scalar diffusivity
  logical, intent(in) :: enhance !< If true, apply the enhanced diffusion of Large et al. (1994) appendix D
  real :: K(nz+1) !< The diffusivity at interfaces [m2 s-1]
  ! Local variables
  real :: kobl, sig, delta, K_top, K_old
  integer :: kw, kwup, ktup

  K(:) = 0.0
  kobl = expected_kobl(OBL) ; kwup = floor(kobl) ; ktup = nint(kobl) - 1
  do kw=2,kwup
    sig = dz_m * real(kw-1) / OBL
    K(kw) = OBL * wscale(ustar, B, sig, OBL, momentum) * sig * (1.0 - sig)**2
  enddo
  sig = dz_m * (real(ktup) - 0.5) / OBL
  K_top = OBL * wscale(ustar, B, sig, OBL, momentum) * sig * (1.0 - sig)**2
  delta = (OBL - dz_m * (real(ktup) - 0.5)) / dz_m
  if (enhance) then
    if (ktup == kwup) then
      K(ktup+1) = delta * ((1.0 - delta)**2 * K_top)
    else
      K_old = K(ktup+1)
      K(ktup+1) = delta * ((1.0 - delta)**2 * K_top + delta**2 * K_old)
    endif
  endif
end function expected_K

!> The CVMix non-local transport at interfaces, Cs G(sigma) with the cubic G = sigma (1-sigma)^2 for heat and salt
!! of the simple shape, in a boundary layer of depth OBL, with the enhanced diffusion rescaling if asked for.  There
!! is no non-local transport in a stably stratified boundary layer.
function expected_nlt(OBL, ustar, B, enhance) result(nlt)
  real,    intent(in) :: OBL   !< The boundary layer depth [m]
  real,    intent(in) :: ustar !< The friction velocity [m s-1]
  real,    intent(in) :: B     !< The surface buoyancy flux [m2 s-3]
  logical, intent(in) :: enhance !< If true, apply the enhanced diffusion rescaling
  real :: nlt(nz+1) !< The non-local transport at interfaces [nondim]
  ! Local variables
  real :: kobl, sig, cs, Kb(nz+1), Ke(nz+1)
  integer :: kw, kwup, ktup

  nlt(:) = 0.0
  if (B > 0.0) return
  cs = 10.0 * kappa * (kappa * surf_ext * 24.0 * sqrt17)**(1.0/3.0)
  kobl = expected_kobl(OBL) ; kwup = floor(kobl) ; ktup = nint(kobl) - 1
  do kw=2,kwup
    sig = dz_m * real(kw-1) / OBL
    nlt(kw) = cs * sig * (1.0 - sig)**2
  enddo
  if (enhance .and. (ktup == kwup - 1)) then
    Kb = expected_K(OBL, ustar, B, .false., .false.)
    Ke = expected_K(OBL, ustar, B, .false., .true.)
    if (Kb(ktup+1) /= 0.0) then ; nlt(ktup+1) = nlt(ktup+1) * Ke(ktup+1) / Kb(ktup+1)
    else ; nlt(ktup+1) = 0.0 ; endif
  endif
end function expected_nlt

!> Check that a value matches the expected value to a relative tolerance of 1e-12, for values that are
!! only changed by unit conversions.
subroutine check_rel(error, actual, expected, more)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  real,             intent(in) :: actual   !< The value being tested [A]
  real,             intent(in) :: expected !< The expected value [A]
  character(len=*), intent(in) :: more     !< Context added to any failure message

  call check_real(error, actual, expected, more=more, thr=1.0e-12, rel=.true.)
end subroutine check_rel

!> Check that every interface value matches the expected profile to a relative tolerance of tol of the largest
!! expected value, plus a tiny absolute tolerance, which accounts for the expected values that are exactly zero.
subroutine check_profile(error, actual, expected, more, tol)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  real,             intent(in) :: actual(:)   !< The values being tested [A]
  real,             intent(in) :: expected(:) !< The expected values [A]
  character(len=*), intent(in) :: more        !< Context added to any failure message
  real,             intent(in) :: tol         !< The tolerance relative to the largest expected value [nondim]

  call check_real_array(error, actual, expected, more=more, thr=tol*maxval(abs(expected)) + 1.0e-30)
end subroutine check_profile

!> Set up the parameters of a test, the KPP control structure and the thermodynamic state, with a temperature
!! that decreases by dTdk per layer from 20 degC and a uniform salinity of 35 ppt.  The parameters in the KPP
!! block are given by the test, and the KPP is used.
subroutine setup(fx, name, kpp_lines, CS, st, dTdk, passive, used, extra_lines)
  type(test_fixture_type), target, intent(inout) :: fx !< The model setup
  character(len=*),        intent(in)  :: name !< A name for the test
  character(len=*),        intent(in)  :: kpp_lines(:) !< The lines of the KPP parameter block
  type(KPP_CS), pointer                :: CS   !< The KPP control structure
  type(column_state), target, intent(inout) :: st !< The thermodynamic state
  real,                    intent(in)  :: dTdk !< The temperature decrease per layer [degC]
  logical,       optional, intent(out) :: passive !< The passive mode of KPP
  logical,       optional, intent(out) :: used !< The result of KPP_init
  character(len=*), optional, intent(in) :: extra_lines(:) !< Lines outside the KPP block
  ! Local variables
  type(MOM_restart_CS), pointer :: restart_CSp => NULL() ! The restart structure, which is not used
  character(len=80), allocatable :: lines(:) ! The parameters of the test
  logical :: use_kpp ! The result of KPP_init
  logical :: pass ! The passive mode of KPP
  integer :: k

  lines = [ character(len=80) :: 'USE_KPP = True', eos_lines, 'KPP%', kpp_lines, '%KPP' ]
  if (present(extra_lines)) lines = [ character(len=80) :: lines, extra_lines ]
  call test_fixture_init(fx, name, lines)
  nullify(CS)
  call register_KPP_restarts(fx%G, fx%PF, restart_CSp, CS)
  use_kpp = KPP_init(fx%PF, fx%G, fx%GV, fx%US, fx%diag, fx%Time, CS, pass)
  if (present(passive)) passive = pass
  if (present(used)) used = use_kpp
  call EOS_init(fx%PF, st%EOS, fx%US)
  if (allocated(st%T3)) deallocate(st%T3)
  if (allocated(st%S3)) deallocate(st%S3)
  allocate(st%T3(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, nz), source=0.0)
  allocate(st%S3(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, nz), source=0.0)
  do k=1,nz
    st%T3(:,:,k) = (20.0 - dTdk * real(k-1)) * fx%US%degC_to_C
    st%S3(:,:,k) = 35.0 * fx%US%ppt_to_S
  enddo
  st%tv%eqn_of_state => st%EOS
  st%tv%T => st%T3 ; st%tv%S => st%S3
end subroutine setup

!> Run the boundary layer depth calculation on every column, with uniform velocities by layer in the x-direction,
!! and return the depth of the boundary layer in MKS units.
subroutine run_bld(fx, CS, st, ustar, bf, BLD, uvel)
  type(test_fixture_type), intent(inout) :: fx !< The model setup
  type(KPP_CS), pointer                  :: CS !< The KPP control structure
  type(column_state), intent(inout)      :: st !< The thermodynamic state
  real, intent(in)  :: ustar(:,:)  !< The friction velocity, on the grid with halos [m s-1]
  real, intent(in)  :: bf(:,:,:)   !< The buoyancy flux at interfaces, on the grid with halos [m2 s-3]
  real, allocatable, intent(out) :: BLD(:,:) !< The boundary layer depth [m]
  real, optional, intent(in) :: uvel(nz) !< The zonal velocity in each layer [m s-1]
  ! Local variables
  type(wave_parameters_CS), pointer :: Waves => NULL() ! No waves
  real, allocatable :: h3(:,:,:), u3(:,:,:), v3(:,:,:), us(:,:), bf3(:,:,:), bld_z(:,:)
  integer :: isd, ied, jsd, jed, k

  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed
  allocate(h3(isd:ied,jsd:jed,nz), source=dz_m * fx%GV%m_to_H)
  allocate(u3(fx%G%IsdB:fx%G%IedB,jsd:jed,nz), source=0.0)
  allocate(v3(isd:ied,fx%G%JsdB:fx%G%JedB,nz), source=0.0)
  if (present(uvel)) then ; do k=1,nz ; u3(:,:,k) = uvel(k) * fx%US%m_s_to_L_T ; enddo ; endif
  allocate(us(isd:ied,jsd:jed), source=0.0) ; us(:,:) = ustar(:,:) * (fx%US%m_to_Z * fx%US%T_to_s)
  allocate(bf3(isd:ied,jsd:jed,nz+1), source=0.0)
  bf3(:,:,:) = bf(:,:,:) * (fx%US%m_to_L**2 * fx%US%T_to_s**3)
  call KPP_compute_BLD(CS, fx%G, fx%GV, fx%US, h3, st%T3, st%S3, u3, v3, st%tv, us, bf3, Waves)
  allocate(BLD(isd:ied,jsd:jed), bld_z(isd:ied,jsd:jed), source=0.0)
  call KPP_get_BLD(CS, bld_z, fx%G, fx%US, 1.0)
  BLD(:,:) = bld_z(:,:)
end subroutine run_bld

!> Run the diffusivity calculation on every column, after the boundary layer depth has been found, with initial
!! diffusivities and a viscosity of the given values, and return the results in MKS units.
subroutine run_calc(fx, CS, st, ustar, bf, res, K0, h_in)
  type(test_fixture_type), intent(inout) :: fx !< The model setup
  type(KPP_CS), pointer                  :: CS !< The KPP control structure
  type(column_state), intent(inout)      :: st !< The thermodynamic state
  real, intent(in)  :: ustar(:,:)  !< The friction velocity, on the grid with halos [m s-1]
  real, intent(in)  :: bf(:,:,:)   !< The buoyancy flux at interfaces, on the grid with halos [m2 s-3]
  type(calc_result), intent(out) :: res !< The diffusivities and non-local transport in MKS units
  real, optional, intent(in) :: K0 !< The initial diffusivity and viscosity [m2 s-1]
  real, optional, intent(in) :: h_in(nz) !< The layer thicknesses, if they are not uniform [m]
  ! Local variables
  type(wave_parameters_CS), pointer :: Waves => NULL() ! No waves
  real, allocatable :: h3(:,:,:), us(:,:), bf3(:,:,:), Kt(:,:,:), Ks(:,:,:), Kv(:,:,:), nt(:,:,:), ns(:,:,:)
  integer :: isd, ied, jsd, jed, k

  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed
  allocate(h3(isd:ied,jsd:jed,nz), source=dz_m * fx%GV%m_to_H)
  if (present(h_in)) then ; do k=1,nz ; h3(:,:,k) = h_in(k) * fx%GV%m_to_H ; enddo ; endif
  allocate(us(isd:ied,jsd:jed), source=0.0) ; us(:,:) = ustar(:,:) * (fx%US%m_to_Z * fx%US%T_to_s)
  allocate(bf3(isd:ied,jsd:jed,nz+1), source=0.0)
  bf3(:,:,:) = bf(:,:,:) * (fx%US%m_to_L**2 * fx%US%T_to_s**3)
  allocate(Kt(isd:ied,jsd:jed,nz+1), Ks(isd:ied,jsd:jed,nz+1), Kv(isd:ied,jsd:jed,nz+1), source=0.0)
  if (present(K0)) then
    Kt(:,:,:) = K0 * fx%GV%m2_s_to_HZ_T ; Ks(:,:,:) = Kt(:,:,:) ; Kv(:,:,:) = Kt(:,:,:)
  endif
  allocate(nt(isd:ied,jsd:jed,nz+1), ns(isd:ied,jsd:jed,nz+1), source=0.0)
  call KPP_calculate(CS, fx%G, fx%GV, fx%US, h3, st%tv, us, bf3, Kt, Ks, Kv, nt, ns, Waves)
  allocate(res%Kt, res%Ks, res%Kv, res%NLTt, res%NLTs, mold=Kt)
  res%Kt(:,:,:) = Kt(:,:,:) * fx%GV%HZ_T_to_m2_s
  res%Ks(:,:,:) = Ks(:,:,:) * fx%GV%HZ_T_to_m2_s
  res%Kv(:,:,:) = Kv(:,:,:) * fx%GV%HZ_T_to_m2_s
  res%NLTt(:,:,:) = nt(:,:,:) ; res%NLTs(:,:,:) = ns(:,:,:)
end subroutine run_calc

!> Allocate a uniform ustar and buoyancy flux, with the flux at the surface interface only (no penetration).
subroutine uniform_forcing(fx, ustar_val, B_val, ustar, bf)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  real, intent(in) :: ustar_val !< The friction velocity [m s-1]
  real, intent(in) :: B_val !< The surface buoyancy flux [m2 s-3]
  real, allocatable, intent(out) :: ustar(:,:) !< The friction velocity on the grid with halos [m s-1]
  real, allocatable, intent(out) :: bf(:,:,:) !< The buoyancy flux at interfaces on the grid with halos [m2 s-3]

  allocate(ustar(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=ustar_val)
  allocate(bf(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, nz+1), source=0.0)
  bf(:,:,1) = B_val
end subroutine uniform_forcing

!> The Coriolis parameter that KPP uses at the first computational point, as the four-point mean of the
!! values at the corners [s-1].
real function f_cor_mks(fx)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  integer :: i, j

  i = fx%G%isc ; j = fx%G%jsc
  f_cor_mks = 0.25 * ((fx%G%CoriolisBu(i,j) + fx%G%CoriolisBu(i-1,j-1)) + &
                      (fx%G%CoriolisBu(i-1,j) + fx%G%CoriolisBu(i,j-1))) * fx%US%s_to_T
end function f_cor_mks

!> The constants that the other tests assume for the fixture are those of the fixture
subroutine test_constants(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup

  call test_fixture_init(fx, "kpp_constants")
  call check_rel(error, fx%GV%Rho0 * fx%US%R_to_kg_m3, Rho0_mks, "Boussinesq reference density [kg m-3]")
  call check_rel(error, fx%GV%g_Earth * (fx%US%L_to_m**2 * (fx%US%m_to_Z * fx%US%s_to_T**2)), g_mks, &
                 "gravitational acceleration [m s-2]")
  call check(error, fx%GV%Boussinesq, more="the fixture is Boussinesq")
  call check(error, fx%GV%ke, nz, more="number of layers")
  call test_fixture_end(fx)
end subroutine test_constants

!> With USE_KPP false, the initialization does nothing and returns false
subroutine test_init_unused(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(MOM_restart_CS), pointer :: restart_CSp => NULL() ! The restart structure, which is not used
  type(KPP_CS), pointer :: CS => NULL() ! The KPP control structure
  logical :: used ! The result of the initialization

  call test_fixture_init(fx, "kpp_unused", [character(len=60) :: 'USE_KPP = False'])
  call register_KPP_restarts(fx%G, fx%PF, restart_CSp, CS)
  call check(error, .not.associated(CS), more="no control structure is allocated when KPP is not used")
  used = KPP_init(fx%PF, fx%G, fx%GV, fx%US, fx%diag, fx%Time, CS)
  call check(error, .not.used, more="KPP_init returns false when KPP is not used")
  call KPP_end(CS)
  call check(error, .not.associated(CS), more="ending an unused KPP does nothing")
  call test_fixture_end(fx)
end subroutine test_init_unused

!> The defaults of the parameters that the control structure holds
subroutine test_init_defaults(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(column_state), target :: st ! The thermodynamic state
  type(KPP_CS), pointer :: CS => NULL() ! The KPP control structure
  logical :: used, passive ! The results of the initialization

  call setup(fx, "kpp_defaults", [character(len=60) :: ''], CS, st, 0.0, passive=passive, used=used)
  call check(error, used, more="KPP is used")
  call check(error, .not.passive, more="passive mode is off")
  call check(error, CS%applyNonLocalTrans, more="non-local transport is applied when not passive")
  call check(error, CS%n_smooth, 0, more="no smoothing")
  call check_rel(error, CS%Ri_crit, 0.3, "critical bulk Richardson number")
  call check_rel(error, CS%vonKarman, 0.4, "von Karman constant")
  call check(error, CS%enhance_diffusion, more="enhanced diffusion")
  call check(error, trim(CS%interpType), "quadratic", more="interpolation of the bulk Richardson number")
  call check(error, trim(CS%interpType2), "LMD94", more="interpolation of the diffusivity at the boundary layer base")
  call check(error, .not.CS%StokesMOST, more="no Stokes similarity theory")
  call check(error, .not.CS%computeEkman, more="no Ekman limit")
  call check(error, .not.CS%computeMoninObukhov, more="no Monin-Obukhov limit")
  call check_rel(error, CS%cs, 98.96, "velocity scale function parameter")
  call check_rel(error, CS%cs2, 6.32739901508, "non-local term parameter")
  call check_real(error, CS%deepOBLoffset * fx%US%Z_to_m, 0.0, more="deep OBL offset [m]")
  call check(error, .not.CS%fixedOBLdepth, more="the depth is not fixed")
  call check_rel(error, CS%fixedOBLdepth_value * fx%US%Z_to_m, 30.0, "fixed depth value [m]")
  call check_rel(error, CS%surf_layer_ext, 0.1, "surface layer extent")
  call check_real(error, CS%minOBLdepth * fx%US%Z_to_m, 0.0, more="minimum depth [m]")
  call check_rel(error, CS%minVtsqr * fx%US%L_T_to_m_s**2, 1.0e-10, "minimum unresolved shear [m2 s-2]")
  call check(error, CS%NLT_shape, 0, more="the non-local shape is that of CVMix")
  call check(error, trim(CS%MatchTechnique), "SimpleShapes", more="matching technique")
  call check(error, .not.CS%KPPzeroDiffusivity, more="the diffusivity is not zeroed")
  call check(error, CS%KPPisAdditive, more="the diffusivity is additive")
  call check(error, CS%SW_METHOD, 1, more="shortwave is that absorbed in the boundary layer")
  call check_real(error, CS%min_thickness * fx%US%Z_to_m, 0.0, more="work-around thickness [m]")
  call check(error, .not.CS%LT_K_Enhancement, more="no Langmuir enhancement of the diffusivity")
  call check(error, .not.CS%LT_Vt2_Enhancement, more="no Langmuir enhancement of the unresolved shear")
  call check(error, .not.CS%Stokes_Mixing, more="no Stokes mixing")
  call check_rel(error, CS%KPP_CVt2, 1.6, "convection entrainment parameter")
  call check_rel(error, CS%KPP_ER_Cb, 0.96, "entrainment rule buoyancy weight")
  call check_rel(error, CS%KPP_ER_Cs, 0.038, "entrainment rule Stokes weight")
  call check_rel(error, CS%KPP_ER_Cu, 0.023, "entrainment rule shear weight")
  call check(error, .not.CS%OBL_depth_bounds_bug, more="no bounds bug")
  call check(error, CS%answer_date, 99991231, more="answer date")
  call check_rel(error, CS%La_min, 0.05, "minimum Langmuir number")
  call check(error, .not.CS%debug, more="no debugging")
  call KPP_end(CS)
  call test_fixture_end(fx)
end subroutine test_init_defaults

!> Parameters that are given are read, and those with dimensions are rescaled from MKS units
subroutine test_init_overrides(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(column_state), target :: st ! The thermodynamic state
  type(KPP_CS), pointer :: CS => NULL() ! The KPP control structure
  logical :: passive ! The passive mode

  call setup(fx, "kpp_overrides", [character(len=60) :: 'PASSIVE = True', 'N_SMOOTH = 2', &
      'DEEPEN_ONLY_VIA_SMOOTHING = True', 'RI_CRIT = 0.45', 'VON_KARMAN = 0.41', 'ENHANCE_DIFFUSION = False', &
      'INTERP_TYPE = "linear"', 'INTERP_TYPE2 = "linear"', 'COMPUTE_EKMAN = True', 'COMPUTE_MONIN_OBUKHOV = True', &
      'CS = 90.0', 'CS2 = 5.0', 'DEEP_OBL_OFFSET = 3.0', 'FIXED_OBLDEPTH = True', 'FIXED_OBLDEPTH_VALUE = 17.0', &
      'SURF_LAYER_EXTENT = 0.2', 'MINIMUM_OBL_DEPTH = 2.5', 'MINIMUM_VT2 = 1.0e-8', &
          'MATCH_TECHNIQUE = "MatchGradient"', &
      'KPP_ZERO_DIFFUSIVITY = True', 'KPP_IS_ADDITIVE = False', 'CVMix_ZERO_H_WORK_AROUND = 0.01', &
      'KPP_CVt2 = 1.7', 'KPP_ER_Cb = 0.9', 'KPP_ER_Cs = 0.03', 'KPP_ER_Cu = 0.02', 'KPP_OBL_DEPTH_BOUNDS_BUG = True', &
      'ANSWER_DATE = 20240101', 'STOKES_MIXING = False'], CS, st, 0.0, passive=passive)
  call check(error, passive, more="passive mode is returned")
  call check(error, CS%passiveMode, more="passive mode is set")
  call check(error, .not.CS%applyNonLocalTrans, more="non-local transport is not applied when passive")
  call check(error, CS%n_smooth, 2, more="smoothing passes")
  call check(error, CS%deepen_only, more="deepen only")
  call check_rel(error, CS%Ri_crit, 0.45, "critical bulk Richardson number")
  call check_rel(error, CS%vonKarman, 0.41, "von Karman constant")
  call check(error, .not.CS%enhance_diffusion, more="no enhanced diffusion")
  call check(error, trim(CS%interpType), "linear", more="interpolation of the bulk Richardson number")
  call check(error, trim(CS%interpType2), "linear", more="interpolation of the diffusivity at the base")
  call check(error, CS%computeEkman .and. CS%computeMoninObukhov, more="Ekman and Monin-Obukhov limits")
  call check_rel(error, CS%cs, 90.0, "velocity scale function parameter")
  call check_rel(error, CS%cs2, 5.0, "non-local term parameter")
  call check_rel(error, CS%deepOBLoffset * fx%US%Z_to_m, 3.0, "deep OBL offset [m]")
  call check(error, CS%fixedOBLdepth, more="fixed depth")
  call check_rel(error, CS%fixedOBLdepth_value * fx%US%Z_to_m, 17.0, "fixed depth value [m]")
  call check_rel(error, CS%surf_layer_ext, 0.2, "surface layer extent")
  call check_rel(error, CS%minOBLdepth * fx%US%Z_to_m, 2.5, "minimum depth [m]")
  call check_rel(error, CS%minVtsqr * fx%US%L_T_to_m_s**2, 1.0e-8, "minimum unresolved shear [m2 s-2]")
  call check(error, trim(CS%MatchTechnique), "MatchGradient", more="matching technique")
  call check(error, CS%KPPzeroDiffusivity, more="the diffusivity is zeroed")
  call check(error, .not.CS%KPPisAdditive, more="the diffusivity replaces")
  call check_rel(error, CS%min_thickness * fx%US%Z_to_m, 0.01, "work-around thickness [m]")
  call check_rel(error, CS%KPP_CVt2, 1.7, "convection entrainment parameter")
  call check_rel(error, CS%KPP_ER_Cb, 0.9, "entrainment rule buoyancy weight")
  call check_rel(error, CS%KPP_ER_Cs, 0.03, "entrainment rule Stokes weight")
  call check_rel(error, CS%KPP_ER_Cu, 0.02, "entrainment rule shear weight")
  call check(error, CS%OBL_depth_bounds_bug, more="bounds bug")
  call check(error, CS%answer_date, 20240101, more="answer date")
  call KPP_end(CS)
  call test_fixture_end(fx)
end subroutine test_init_overrides

!> Each of the options for the non-local shape, the matching technique and the shortwave method is read
subroutine test_init_options(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(column_state), target :: st ! The thermodynamic state
  type(KPP_CS), pointer :: CS => NULL() ! The KPP control structure
  character(len=12), parameter :: shapes(5) = [ character(len=12) :: 'CVMix', 'LINEAR', 'PARABOLIC', 'CUBIC', &
                                                                     'CUBIC_LMD' ] ! The non-local shapes
  character(len=8), parameter :: methods(3) = [ character(len=8) :: 'ALL_SW', 'MXL_SW', 'LV1_SW' ] ! Shortwave methods
  character(len=20), parameter :: matches(4) = [ character(len=20) :: 'SimpleShapes', 'MatchGradient', 'MatchBoth', &
                                                                      'ParabolicNonLocal' ] ! Matching techniques
  integer :: n

  do n=1,size(shapes)
    call setup(fx, "kpp_shape_"//trim(shapes(n)), [ character(len=60) :: 'NLT_SHAPE = "'//trim(shapes(n))//'"' ], &
               CS, st, 0.0)
    call check(error, CS%NLT_shape, n-1, more="non-local shape "//trim(shapes(n)))
    call KPP_end(CS) ; call test_fixture_end(fx)
  enddo
  do n=1,size(methods)
    call setup(fx, "kpp_sw_"//trim(methods(n)), &
        [ character(len=60) :: 'KPP_SHORTWAVE_METHOD = "'//trim(methods(n))//'"' ], &
               CS, st, 0.0)
    call check(error, CS%SW_METHOD, n-1, more="shortwave method "//trim(methods(n)))
    call KPP_end(CS) ; call test_fixture_end(fx)
  enddo
  do n=1,size(matches)
    call setup(fx, "kpp_match_"//trim(matches(n)), &
        [ character(len=60) :: 'MATCH_TECHNIQUE = "'//trim(matches(n))//'"' ], &
               CS, st, 0.0)
    call check(error, trim(CS%MatchTechnique), trim(matches(n)), more="matching technique "//trim(matches(n)))
    call KPP_end(CS) ; call test_fixture_end(fx)
  enddo
end subroutine test_init_options

!> The Langmuir turbulence parameters are read only when their options are on, and the options select methods
subroutine test_init_langmuir(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(column_state), target :: st ! The thermodynamic state
  type(KPP_CS), pointer :: CS => NULL() ! The KPP control structure

  call setup(fx, "kpp_lt_k_const", [character(len=60) :: 'USE_KPP_LT_K = True', 'KPP_K_ENH_FAC = 1.5', &
      'KPP_LT_MLD_GUESS_MIN = 2.0'], CS, st, 0.0)
  call check(error, CS%LT_K_Enhancement, more="enhancement of the diffusivity")
  call check(error, CS%LT_K_Shape, 1, more="constant shape by default")
  call check(error, CS%LT_K_Method, 1, more="constant method by default")
  call check_rel(error, CS%KPP_K_ENH_FAC, 1.5, "constant enhancement factor")
  call check_rel(error, CS%MLD_guess_min * fx%US%Z_to_m, 2.0, "minimum mixed layer depth guess [m]")
  call KPP_end(CS) ; call test_fixture_end(fx)

  call setup(fx, "kpp_lt_k_vr12", [character(len=60) :: 'USE_KPP_LT_K = True', 'KPP_LT_K_SHAPE = "SCALED"', &
      'KPP_LT_K_METHOD = "VR12"'], CS, st, 0.0)
  call check(error, CS%LT_K_Shape, 2, more="scaled shape")
  call check(error, CS%LT_K_Method, 2, more="VR12 method")
  call check_rel(error, CS%MLD_guess_min * fx%US%Z_to_m, 1.0, "default minimum mixed layer depth guess [m]")
  call KPP_end(CS) ; call test_fixture_end(fx)

  call setup(fx, "kpp_lt_k_rw16", [character(len=60) :: 'USE_KPP_LT_K = True', 'KPP_LT_K_METHOD = "RW16"'], CS, st, 0.0)
  call check(error, CS%LT_K_Method, 3, more="RW16 method")
  call KPP_end(CS) ; call test_fixture_end(fx)

  call setup(fx, "kpp_lt_vt2_const", [character(len=60) :: 'USE_KPP_LT_VT2 = True', 'KPP_VT2_ENH_FAC = 2.5'], &
             CS, st, 0.0)
  call check(error, CS%LT_Vt2_Enhancement, more="enhancement of the unresolved shear")
  call check(error, CS%LT_VT2_Method, 1, more="constant method by default")
  call check_rel(error, CS%KPP_VT2_ENH_FAC, 2.5, "constant enhancement factor")
  call KPP_end(CS) ; call test_fixture_end(fx)

  call setup(fx, "kpp_lt_vt2_vr12", [character(len=60) :: 'USE_KPP_LT_VT2 = True', 'KPP_LT_VT2_METHOD = "VR12"'], &
             CS, st, 0.0)
  call check(error, CS%LT_VT2_Method, 2, more="VR12 method")
  call KPP_end(CS) ; call test_fixture_end(fx)

  call setup(fx, "kpp_lt_vt2_rw16", [character(len=60) :: 'USE_KPP_LT_VT2 = True', 'KPP_LT_VT2_METHOD = "RW16"'], &
             CS, st, 0.0)
  call check(error, CS%LT_VT2_Method, 3, more="RW16 method")
  call KPP_end(CS) ; call test_fixture_end(fx)

  call setup(fx, "kpp_lt_vt2_lf17", [character(len=60) :: 'USE_KPP_LT_VT2 = True', 'KPP_LT_VT2_METHOD = "LF17"'], &
             CS, st, 0.0)
  call check(error, CS%LT_VT2_Method, 4, more="LF17 method")
  call KPP_end(CS) ; call test_fixture_end(fx)
end subroutine test_init_langmuir

!> With no wind and no buoyancy forcing in a stable column, there is no turbulence: the boundary layer is the
!! top layer and KPP adds no diffusivity or viscosity below it.
subroutine test_no_forcing(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(column_state), target :: st ! The thermodynamic state
  type(KPP_CS), pointer :: CS => NULL() ! The KPP control structure
  type(calc_result) :: res ! The diffusivities
  real, allocatable :: ustar(:,:), bf(:,:,:), BLD(:,:) ! ustar [m s-1], buoyancy flux [m2 s-3], depth [m]
  integer :: i, j

  call setup(fx, "kpp_noforce", [character(len=60) :: 'INTERP_TYPE = "linear"'], CS, st, 0.01)
  call uniform_forcing(fx, 0.0, 0.0, ustar, bf)
  call run_bld(fx, CS, st, ustar, bf, BLD)
  call run_calc(fx, CS, st, ustar, bf, res)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_rel(error, BLD(i,j), dz_m, "boundary layer is the top layer [m]")
    call check_real_array(error, res%Kt(i,j,:), [0., 0., 0., 0., 0., 0.], more="no heat diffusivity")
    call check_real_array(error, res%Ks(i,j,:), [0., 0., 0., 0., 0., 0.], more="no salt diffusivity")
    call check_real_array(error, res%Kv(i,j,:), [0., 0., 0., 0., 0., 0.], more="no viscosity")
    call check_real_array(error, res%NLTt(i,j,:), [0., 0., 0., 0., 0., 0.], more="no non-local transport")
  enddo ; enddo
  call KPP_end(CS) ; call test_fixture_end(fx)
end subroutine test_no_forcing

!> The depth where the bulk Richardson number reaches the critical value, in closed form for a column in which the
!! bulk Richardson number is linear in depth, and the unresolved shear that sets it is that of the documentation.
subroutine test_bld_closed_form(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(column_state), target :: st ! The thermodynamic state
  type(KPP_CS), pointer :: CS => NULL() ! The KPP control structure
  real, allocatable :: ustar(:,:), bf(:,:,:), BLD(:,:) ! ustar [m s-1], buoyancy flux [m2 s-3], depth [m]
  real :: us(3), gr, N, Cv, Vtc, A, bld_hand
  integer :: n_us

  call setup(fx, "kpp_closed", [character(len=60) :: 'INTERP_TYPE = "linear"'], CS, st, 0.01)
  ! With no buoyancy flux, w_s = kappa ustar and Vt^2 = Cv Vtc d N w_s / Ri_crit.  The buoyancy difference from
  ! the surface layer is g/rho0 0.2 dTdk (k-1), so Ri_b(k) = a (k-1) with the depth d_k cancelling, and the depth
  ! at which Ri_b = Ri_crit is 10 (1 + Ri_crit ustar / A) - 5 m, with A set by the column.
  gr = g_mks / Rho0_mks
  N = sqrt(gr * 0.2 * 0.01 / dz_m)
  Cv = 2.1 - 200.0 * N
  Vtc = sqrt(0.2 / (24.0 * sqrt17 * surf_ext)) / kappa**2
  A = 0.95 * gr * 0.2 * 0.01 * 0.3 / (Cv * Vtc * N * kappa)
  us = [0.015, 0.03, 0.05]
  do n_us=1,3
    call uniform_forcing(fx, us(n_us), 0.0, ustar, bf)
    call run_bld(fx, CS, st, ustar, bf, BLD)
    bld_hand = dz_m * (1.0 + 0.3 * us(n_us) / A) - 0.5 * dz_m
    call check_real(error, BLD(fx%G%isc,fx%G%jsc), bld_hand, more="boundary layer depth from the closed form [m]", &
                    thr=1.0e-6, rel=.true.)
    call check_real(error, BLD(fx%G%isc,fx%G%jsc), expected_bld(us(n_us), 0.0, 0.01), &
                    more="boundary layer depth from the column emulation [m]", thr=1.0e-6, rel=.true.)
    call check_real(error, CS%kOBL(fx%G%isc,fx%G%jsc), expected_kobl(bld_hand), &
                    more="fractional level of the base", thr=1.0e-12, rel=.true.)
  enddo
  call KPP_end(CS) ; call test_fixture_end(fx)
end subroutine test_bld_closed_form

!> The boundary layer deepens with the friction velocity and with surface cooling, and does not deepen with surface
!! heating, and is deeper for a larger critical bulk Richardson number when shear is present.
subroutine test_bld_monotonic(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(column_state), target :: st ! The thermodynamic state
  type(KPP_CS), pointer :: CS => NULL() ! The KPP control structure
  real, allocatable :: ustar(:,:), bf(:,:,:), BLD(:,:) ! ustar [m s-1], buoyancy flux [m2 s-3], depth [m]
  real :: us(3), Bs(5), b_prev, b_now, bld_e
  integer :: n

  call setup(fx, "kpp_monotonic", [character(len=60) :: 'INTERP_TYPE = "linear"'], CS, st, 0.01)
  us = [0.02, 0.03, 0.04]
  b_prev = 0.0
  do n=1,3
    call uniform_forcing(fx, us(n), 0.0, ustar, bf)
    call run_bld(fx, CS, st, ustar, bf, BLD)
    b_now = BLD(fx%G%isc,fx%G%jsc)
    call check(error, b_now > b_prev, more="boundary layer deepens with ustar")
    b_prev = b_now
  enddo
  ! Surface buoyancy fluxes: strong cooling to heating (positive buoyancy flux is stabilizing)
  Bs = [-5.0e-6, -2.0e-6, 0.0, 1.0e-6, 1.0e-4]
  b_prev = huge(1.0)
  do n=1,5
    call uniform_forcing(fx, 0.03, Bs(n), ustar, bf)
    call run_bld(fx, CS, st, ustar, bf, BLD)
    b_now = BLD(fx%G%isc,fx%G%jsc)
    bld_e = expected_bld(0.03, Bs(n), 0.01)
    call check_real(error, b_now, bld_e, more="boundary layer depth with buoyancy flux against the emulation [m]", &
                    thr=1.0e-6, rel=.true.)
    call check(error, b_now <= b_prev, more="boundary layer is shallower with more stabilizing buoyancy flux")
    b_prev = b_now
  enddo
  call check(error, expected_bld(0.03, -5.0e-6, 0.01) > expected_bld(0.03, 1.0e-4, 0.01) + 1.0, &
             more="the emulation separates cooling from heating in this column")
  call KPP_end(CS) ; call test_fixture_end(fx)
end subroutine test_bld_monotonic

!> Resolved shear reduces the bulk Richardson number so that the boundary layer is deeper, and a critical value
!! that is larger gives a deeper layer when the resolved shear matters.  A large minimum unresolved shear makes the
!! boundary layer deeper by lowering the bulk Richardson number.
subroutine test_bld_shear(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(column_state), target :: st ! The thermodynamic state
  type(KPP_CS), pointer :: CS => NULL() ! The KPP control structure
  real, allocatable :: ustar(:,:), bf(:,:,:), BLD(:,:) ! ustar [m s-1], buoyancy flux [m2 s-3], depth [m]
  real :: uvel(nz), bld_0, bld_s
  integer :: k

  do k=1,nz ; uvel(k) = 0.005 * real(k-1) ; enddo
  call setup(fx, "kpp_shear03", [character(len=60) :: 'INTERP_TYPE = "linear"'], CS, st, 0.01)
  call uniform_forcing(fx, 0.03, 0.0, ustar, bf)
  call run_bld(fx, CS, st, ustar, bf, BLD)
  bld_0 = BLD(fx%G%isc,fx%G%jsc)
  call run_bld(fx, CS, st, ustar, bf, BLD, uvel=uvel)
  bld_s = BLD(fx%G%isc,fx%G%jsc)
  call check_real(error, bld_s, expected_bld(0.03, 0.0, 0.01, uvel=uvel), &
                  more="depth with resolved shear against the emulation [m]", thr=1.0e-6, rel=.true.)
  call check(error, bld_s > bld_0 + 0.5, more="resolved shear deepens the boundary layer")
  call KPP_end(CS) ; call test_fixture_end(fx)

  call setup(fx, "kpp_shear06", [character(len=60) :: 'INTERP_TYPE = "linear"', 'RI_CRIT = 0.6'], CS, st, 0.01)
  call run_bld(fx, CS, st, ustar, bf, BLD, uvel=uvel)
  call check_real(error, BLD(fx%G%isc,fx%G%jsc), expected_bld(0.03, 0.0, 0.01, uvel=uvel, Ri_crit=0.6), &
                  more="depth with Ri_crit=0.6 against the emulation [m]", thr=1.0e-6, rel=.true.)
  call check(error, BLD(fx%G%isc,fx%G%jsc) > bld_s + 0.1, more="a larger critical Richardson number is deeper")
  call KPP_end(CS) ; call test_fixture_end(fx)

  call setup(fx, "kpp_vt2min", [character(len=60) :: 'INTERP_TYPE = "linear"', 'MINIMUM_VT2 = 2.0e-3'], CS, st, 0.01)
  call run_bld(fx, CS, st, ustar, bf, BLD)
  call check_real(error, BLD(fx%G%isc,fx%G%jsc), expected_bld(0.03, 0.0, 0.01, Vt2_min=2.0e-3), &
                  more="depth with a large minimum unresolved shear against the emulation [m]", thr=1.0e-6, rel=.true.)
  call check(error, BLD(fx%G%isc,fx%G%jsc) > bld_0 + 0.5, more="a large minimum unresolved shear deepens the layer")
  call KPP_end(CS) ; call test_fixture_end(fx)
end subroutine test_bld_shear

!> Quadratic and cubic interpolation of the bulk Richardson number give a depth within the pair of layer centers
!! that bracket the critical value, as linear interpolation does.
subroutine test_bld_interp(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(column_state), target :: st ! The thermodynamic state
  type(KPP_CS), pointer :: CS => NULL() ! The KPP control structure
  real, allocatable :: ustar(:,:), bf(:,:,:), BLD(:,:) ! ustar [m s-1], buoyancy flux [m2 s-3], depth [m]
  real :: b_lin, b_int
  character(len=10) :: types(3)
  integer :: n, kc

  types = [ character(len=10) :: 'linear', 'quadratic', 'cubic' ]
  do n=1,3
    call setup(fx, "kpp_interp_"//trim(types(n)), [character(len=60) :: 'INTERP_TYPE = "'//trim(types(n))//'"'], &
               CS, st, 0.01)
    call uniform_forcing(fx, 0.05, 0.0, ustar, bf)
    call run_bld(fx, CS, st, ustar, bf, BLD)
    b_int = BLD(fx%G%isc,fx%G%jsc)
    if (n == 1) b_lin = b_int
    ! The linear estimate is between the centers of layers 3 and 4, where Ri_b crosses the critical value
    kc = 3
    call check(error, (b_int >= dz_m * (real(kc) - 0.5)) .and. (b_int <= dz_m * (real(kc) + 0.5)), &
               more="depth is between the centers of layers 3 and 4 for "//trim(types(n))//" interpolation")
    if (n > 1) call check(error, abs(b_int - b_lin) < 2.5, &
               more=trim(types(n))//" interpolation is near the linear estimate")
    call KPP_end(CS) ; call test_fixture_end(fx)
  enddo
end subroutine test_bld_interp

!> The Ekman and Monin-Obukhov limits are applied in stable conditions, and the minimum depth is applied
subroutine test_bld_limits(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(column_state), target :: st ! The thermodynamic state
  type(KPP_CS), pointer :: CS => NULL() ! The KPP control structure
  real, allocatable :: ustar(:,:), bf(:,:,:), BLD(:,:) ! ustar [m s-1], buoyancy flux [m2 s-3], depth [m]
  real :: f, b_free, b_lim

  f = 0.0
  call setup(fx, "kpp_limit_free", [character(len=60) :: 'INTERP_TYPE = "linear"'], CS, st, 0.01)
  f = f_cor_mks(fx)
  call check(error, f > 0.0, more="the grid has a Coriolis parameter")
  call uniform_forcing(fx, 0.05, 1.0e-7, ustar, bf)
  call run_bld(fx, CS, st, ustar, bf, BLD)
  b_free = BLD(fx%G%isc,fx%G%jsc)
  call check_real(error, b_free, expected_bld(0.05, 1.0e-7, 0.01), more="the unlimited depth [m]", &
                  thr=1.0e-6, rel=.true.)
  call KPP_end(CS) ; call test_fixture_end(fx)

  ! The Ekman depth is 0.7 ustar / f, which is shallower than the free depth for the grid's Coriolis parameter
  call setup(fx, "kpp_limit_ekman", [character(len=60) :: 'INTERP_TYPE = "linear"', 'COMPUTE_EKMAN = True'], CS, st, &
      0.01)
  call run_bld(fx, CS, st, ustar, bf, BLD)
  b_lim = BLD(fx%G%isc,fx%G%jsc)
  call check_real(error, b_lim, expected_bld(0.05, 1.0e-7, 0.01, f_cor=f, ekman=.true.), &
                  more="the Ekman-limited depth [m]", thr=1.0e-6, rel=.true.)
  call check(error, b_lim < b_free - 1.0, more="the Ekman limit is shallower than the free depth")
  call check_real(error, b_lim, max(dz_m, 0.7 * 0.05 / f), more="the Ekman depth, 0.7 ustar / f [m]", &
                  thr=1.0e-6, rel=.true.)
  call KPP_end(CS) ; call test_fixture_end(fx)

  ! The Monin-Obukhov depth is ustar^3 / (kappa B) for stable forcing
  call setup(fx, "kpp_limit_mo", [character(len=60) :: 'INTERP_TYPE = "linear"', 'COMPUTE_MONIN_OBUKHOV = True'], &
             CS, st, 0.01)
  call uniform_forcing(fx, 0.04, 1.0e-5, ustar, bf)
  call run_bld(fx, CS, st, ustar, bf, BLD)
  call check_real(error, BLD(fx%G%isc,fx%G%jsc), expected_bld(0.04, 1.0e-5, 0.01, mon_obuk=.true.), &
                  more="the Monin-Obukhov limited depth [m]", thr=1.0e-6, rel=.true.)
  call check_real(error, BLD(fx%G%isc,fx%G%jsc), max(dz_m, 0.04**3 / (1.0e-5 * kappa)), &
                  more="the Monin-Obukhov depth, ustar^3 / (kappa B) [m]", thr=1.0e-6, rel=.true.)
  call KPP_end(CS) ; call test_fixture_end(fx)

  ! A minimum depth deeper than the top layer
  call setup(fx, "kpp_limit_min", [character(len=60) :: 'INTERP_TYPE = "linear"', 'MINIMUM_OBL_DEPTH = 22.0'], &
             CS, st, 0.01)
  call uniform_forcing(fx, 0.0, 0.0, ustar, bf)
  call run_bld(fx, CS, st, ustar, bf, BLD)
  call check_real(error, BLD(fx%G%isc,fx%G%jsc), 22.0, more="the minimum depth [m]", thr=1.0e-12, rel=.true.)
  call KPP_end(CS) ; call test_fixture_end(fx)
end subroutine test_bld_limits

!> In a column with no stratification the bulk Richardson number is zero and the boundary layer reaches the
!! bottom limit, the center of the bottom layer, which is not limited by the bottom offset.  With the bounds bug the
!! limit is relative to the top of the bottom layer, and the offset applies.
subroutine test_bld_mixed(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(column_state), target :: st ! The thermodynamic state
  type(KPP_CS), pointer :: CS => NULL() ! The KPP control structure
  real, allocatable :: ustar(:,:), bf(:,:,:), BLD(:,:) ! ustar [m s-1], buoyancy flux [m2 s-3], depth [m]

  call setup(fx, "kpp_mixed", [character(len=60) :: 'INTERP_TYPE = "linear"'], CS, st, 0.0)
  call uniform_forcing(fx, 0.02, 0.0, ustar, bf)
  call run_bld(fx, CS, st, ustar, bf, BLD)
  call check_rel(error, BLD(fx%G%isc,fx%G%jsc), 45.0, "the depth reaches the center of the bottom layer [m]")
  call KPP_end(CS) ; call test_fixture_end(fx)

  call setup(fx, "kpp_mixed_offset", [character(len=60) :: 'INTERP_TYPE = "linear"', 'DEEP_OBL_OFFSET = 3.0'], &
             CS, st, 0.0)
  call run_bld(fx, CS, st, ustar, bf, BLD)
  call check_rel(error, BLD(fx%G%isc,fx%G%jsc), 45.0, &
      "an offset of 3 m does not reach the center of the bottom layer [m]")
  call KPP_end(CS) ; call test_fixture_end(fx)

  call setup(fx, "kpp_mixed_bug", [character(len=60) :: 'INTERP_TYPE = "linear"', &
                                   'KPP_OBL_DEPTH_BOUNDS_BUG = True'], CS, st, 0.0)
  call run_bld(fx, CS, st, ustar, bf, BLD)
  call check_rel(error, BLD(fx%G%isc,fx%G%jsc), 40.0, &
      "with the bounds bug the depth is limited to the top of the bottom layer [m]")
  call KPP_end(CS) ; call test_fixture_end(fx)

  call setup(fx, "kpp_mixed_bug_offset", [character(len=60) :: 'INTERP_TYPE = "linear"', &
                                   'KPP_OBL_DEPTH_BOUNDS_BUG = True', 'DEEP_OBL_OFFSET = 3.0'], CS, st, 0.0)
  call run_bld(fx, CS, st, ustar, bf, BLD)
  call check_rel(error, BLD(fx%G%isc,fx%G%jsc), 37.0, "with the bounds bug an offset of 3 m is subtracted [m]")
  call KPP_end(CS) ; call test_fixture_end(fx)
end subroutine test_bld_mixed

!> The boundary layer depth can be fixed for testing, and is no shallower than the top layer
subroutine test_bld_fixed(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(column_state), target :: st ! The thermodynamic state
  type(KPP_CS), pointer :: CS => NULL() ! The KPP control structure
  real, allocatable :: ustar(:,:), bf(:,:,:), BLD(:,:) ! ustar [m s-1], buoyancy flux [m2 s-3], depth [m]

  call setup(fx, "kpp_fixed", [character(len=60) :: 'FIXED_OBLDEPTH = True', 'FIXED_OBLDEPTH_VALUE = 23.5'], CS, st, &
      0.01)
  call uniform_forcing(fx, 0.02, 0.0, ustar, bf)
  call run_bld(fx, CS, st, ustar, bf, BLD)
  call check_rel(error, BLD(fx%G%isc,fx%G%jsc), 23.5, "the fixed depth [m]")
  call check_rel(error, CS%kOBL(fx%G%isc,fx%G%jsc), expected_kobl(23.5), "the level of the fixed depth")
  call KPP_end(CS) ; call test_fixture_end(fx)

  call setup(fx, "kpp_fixed_thin", [character(len=60) :: 'FIXED_OBLDEPTH = True', 'FIXED_OBLDEPTH_VALUE = 4.0'], &
             CS, st, 0.01)
  call run_bld(fx, CS, st, ustar, bf, BLD)
  call check_rel(error, BLD(fx%G%isc,fx%G%jsc), dz_m, "a fixed depth shallower than the top layer is the top layer [m]")
  call KPP_end(CS) ; call test_fixture_end(fx)
end subroutine test_bld_fixed

!> The neutral diffusivity and viscosity are h kappa ustar sigma (1-sigma)^2 at interfaces inside the boundary layer,
!! with the enhanced diffusion at the interface just below it, and zero deeper.  Both cases of the enhancement, with
!! the base above and below the layer center, are tested, and a case with no enhancement.
subroutine test_profile(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(column_state), target :: st ! The thermodynamic state
  type(KPP_CS), pointer :: CS => NULL() ! The KPP control structure
  type(calc_result) :: res ! The diffusivities
  real, allocatable :: ustar(:,:), bf(:,:,:), BLD(:,:) ! ustar [m s-1], buoyancy flux [m2 s-3], depth [m]
  real :: depths(3), K1(nz+1), us
  integer :: n, i, j

  us = 0.05
  depths = [22.0, 29.8, 36.0]
  do n=1,3
    call setup(fx, "kpp_profile", [character(len=60) :: 'FIXED_OBLDEPTH = True', &
        'FIXED_OBLDEPTH_VALUE = '//trim(real_string(depths(n)))], CS, st, 0.01)
    call uniform_forcing(fx, us, 0.0, ustar, bf)
    call run_bld(fx, CS, st, ustar, bf, BLD)
    call run_calc(fx, CS, st, ustar, bf, res)
    K1 = expected_K(depths(n), us, 0.0, .false., .true.)
    call check(error, maxval(K1) > 0.0, more="the expected profile is nonzero")
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      call check_profile(error, res%Kt(i,j,:), K1, "heat diffusivity at a depth of "//trim(real_string(depths(n))), &
          1.0e-9)
      call check_profile(error, res%Ks(i,j,:), K1, "salt diffusivity at a depth of "//trim(real_string(depths(n))), &
          1.0e-9)
      call check_profile(error, res%Kv(i,j,:), K1, "viscosity at a depth of "//trim(real_string(depths(n))), 1.0e-9)
    enddo ; enddo
    call check_real(error, res%Kt(fx%G%isc,fx%G%jsc,1), 0.0, more="no diffusivity at the surface", thr=1.0e-30)
    call check_real(error, res%Kt(fx%G%isc,fx%G%jsc,nz+1), 0.0, more="no diffusivity at the bottom", thr=1.0e-30)
    call KPP_end(CS) ; call test_fixture_end(fx)
  enddo

  call setup(fx, "kpp_profile_noenh", [character(len=60) :: 'FIXED_OBLDEPTH = True', &
      'FIXED_OBLDEPTH_VALUE = 22.0', 'ENHANCE_DIFFUSION = False'], CS, st, 0.01)
  call run_bld(fx, CS, st, ustar, bf, BLD)
  call run_calc(fx, CS, st, ustar, bf, res)
  K1 = expected_K(22.0, us, 0.0, .false., .false.)
  call check_profile(error, res%Kt(fx%G%isc,fx%G%jsc,:), K1, "heat diffusivity without enhancement", 1.0e-9)
  call KPP_end(CS) ; call test_fixture_end(fx)
end subroutine test_profile

!> A decimal string for a real value, for building parameter lines.
function real_string(x) result(s)
  real, intent(in) :: x !< The value [nondim]
  character(len=24) :: s !< The decimal string

  write(s, '(es16.8)') x
  s = adjustl(s)
end function real_string

!> Under cooling the scalar velocity scale grows, and the scalar and momentum scales follow the stability
!! functions, including the convective limits of both.  Under heating the scales shrink and there is no
!! non-local transport.
subroutine test_profile_buoyancy(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(column_state), target :: st ! The thermodynamic state
  type(KPP_CS), pointer :: CS => NULL() ! The KPP control structure
  type(calc_result) :: res ! The diffusivities
  real, allocatable :: ustar(:,:), bf(:,:,:), BLD(:,:) ! ustar [m s-1], buoyancy flux [m2 s-3], depth [m]
  real :: Bs(5), K_t(nz+1), K_v(nz+1), nlt(nz+1), us
  integer :: n, i, j

  us = 0.05
  ! Surface fluxes for which zeta = 0.1 h B kappa / ustar^3 (h = 29.8 m) is -0.095, -0.95, -2.9 and +0.95
  Bs = [-1.0e-5, -1.0e-4, -3.0e-4, 1.0e-4, 0.0]
  do n=1,4
    call setup(fx, "kpp_buoy", [character(len=60) :: 'FIXED_OBLDEPTH = True', 'FIXED_OBLDEPTH_VALUE = 29.8'], &
               CS, st, 0.01)
    call uniform_forcing(fx, us, Bs(n), ustar, bf)
    call run_bld(fx, CS, st, ustar, bf, BLD)
    call run_calc(fx, CS, st, ustar, bf, res)
    K_t = expected_K(29.8, us, Bs(n), .false., .true.)
    K_v = expected_K(29.8, us, Bs(n), .true., .true.)
    nlt = expected_nlt(29.8, us, Bs(n), .true.)
    i = fx%G%isc ; j = fx%G%jsc
    call check_profile(error, res%Kt(i,j,:), K_t, "heat diffusivity with buoyancy flux "//trim(real_string(Bs(n))), &
        1.0e-9)
    call check_profile(error, res%Ks(i,j,:), K_t, "salt diffusivity with buoyancy flux "//trim(real_string(Bs(n))), &
        1.0e-9)
    call check_profile(error, res%Kv(i,j,:), K_v, "viscosity with buoyancy flux "//trim(real_string(Bs(n))), 1.0e-9)
    call check_profile(error, res%NLTt(i,j,:), nlt, "heat non-local transport with flux "//trim(real_string(Bs(n))), &
        1.0e-9)
    call check_profile(error, res%NLTs(i,j,:), nlt, "salt non-local transport with flux "//trim(real_string(Bs(n))), &
        1.0e-9)
    if (n <= 3) call check(error, maxval(nlt) > 0.0, more="there is non-local transport in an unstable layer")
    if (n == 4) call check_real(error, maxval(abs(res%NLTt(i,j,:))), 0.0, more="no non-local transport when stable", &
                                thr=1.0e-30)
    if (n <= 3) call check(error, K_v(3) /= K_t(3), more="viscosity and diffusivity differ when unstable")
    call KPP_end(CS) ; call test_fixture_end(fx)
  enddo
end subroutine test_profile_buoyancy

!> When the boundary layer base is exactly at an interface, the diffusivity of the simple shape function vanishes
!! there, because sigma = 1, and the interface below also has none when there is no enhanced diffusion.
subroutine test_profile_base(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(column_state), target :: st ! The thermodynamic state
  type(KPP_CS), pointer :: CS => NULL() ! The KPP control structure
  type(calc_result) :: res ! The diffusivities
  real, allocatable :: ustar(:,:), bf(:,:,:), BLD(:,:) ! ustar [m s-1], buoyancy flux [m2 s-3], depth [m]
  integer :: i, j

  call setup(fx, "kpp_base", [character(len=60) :: 'FIXED_OBLDEPTH = True', 'FIXED_OBLDEPTH_VALUE = 30.0', &
      'ENHANCE_DIFFUSION = False'], CS, st, 0.01)
  call uniform_forcing(fx, 0.05, 0.0, ustar, bf)
  call run_bld(fx, CS, st, ustar, bf, BLD)
  call run_calc(fx, CS, st, ustar, bf, res)
  i = fx%G%isc ; j = fx%G%jsc
  call check_real(error, res%Kt(i,j,4), 0.0, more="diffusivity at sigma = 1 [m2 s-1]", thr=1.0e-12 * res%Kt(i,j,3))
  call check_real(error, res%Kt(i,j,5), 0.0, more="no diffusivity below the base [m2 s-1]", thr=1.0e-30)
  call check(error, res%Kt(i,j,3) > 0.0, more="there is diffusivity inside the boundary layer")
  call check(error, res%Kt(i,j,2) > 0.0, more="there is diffusivity inside the boundary layer at the first interface")
  ! The peak of sigma (1-sigma)^2 is at sigma = 1/3 where it is 4/27: no diffusivity exceeds h w 4/27
  call check(error, maxval(res%Kt(i,j,:)) <= 30.0 * kappa * 0.05 * 4.0/27.0 * (1.0 + 1.0e-12), &
             more="the diffusivity does not exceed h w 4/27")
  call KPP_end(CS) ; call test_fixture_end(fx)
end subroutine test_profile_base

!> The non-local transport shapes of MOM6 replace the CVMix shape when there is surface cooling, and are 1-sigma,
!! (1-sigma)^2, (1-sigma)^2 (1+2 sigma) and the original shape of Large et al. (1994), Cs sigma (1-sigma)^2.
!! They are left as CVMix computes them when the surface buoyancy flux is not negative.
subroutine test_nlt_shapes(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(column_state), target :: st ! The thermodynamic state
  type(KPP_CS), pointer :: CS => NULL() ! The KPP control structure
  type(calc_result) :: res ! The diffusivities
  real, allocatable :: ustar(:,:), bf(:,:,:), BLD(:,:) ! ustar [m s-1], buoyancy flux [m2 s-3], depth [m]
  character(len=10) :: shapes(4)
  real :: expect(nz+1), sig, cs2
  integer :: n, k, i, j

  shapes = [ character(len=10) :: 'LINEAR', 'PARABOLIC', 'CUBIC', 'CUBIC_LMD' ]
  cs2 = 6.32739901508
  i = 0 ; j = 0
  do n=1,4
    call setup(fx, "kpp_nlt_"//trim(shapes(n)), [character(len=60) :: 'FIXED_OBLDEPTH = True', &
        'FIXED_OBLDEPTH_VALUE = 29.8', 'NLT_SHAPE = "'//trim(shapes(n))//'"'], CS, st, 0.01)
    i = fx%G%isc ; j = fx%G%jsc
    call uniform_forcing(fx, 0.05, -1.0e-5, ustar, bf)
    call run_bld(fx, CS, st, ustar, bf, BLD)
    call run_calc(fx, CS, st, ustar, bf, res)
    expect(:) = 0.0
    do k=2,nz
      sig = min(1.0, dz_m * real(k-1) / 29.8)
      select case (n)
        case (1) ; expect(k) = 1.0 - sig
        case (2) ; expect(k) = (1.0 - sig)**2
        case (3) ; expect(k) = (1.0 - sig)**2 * (1.0 + 2.0*sig)
        case (4) ; expect(k) = cs2 * sig * (1.0 - sig)**2
      end select
    enddo
    call check_profile(error, res%NLTt(i,j,:), expect, "heat non-local shape "//trim(shapes(n)), 1.0e-12)
    call check_profile(error, res%NLTs(i,j,:), expect, "salt non-local shape "//trim(shapes(n)), 1.0e-12)
    ! The shape functions are for the unstable column only: heating leaves the CVMix result, which is zero
    call uniform_forcing(fx, 0.05, 1.0e-5, ustar, bf)
    call run_calc(fx, CS, st, ustar, bf, res)
    call check_real(error, maxval(abs(res%NLTt(i,j,:))), 0.0, more="no non-local transport when stable", thr=1.0e-30)
    call KPP_end(CS) ; call test_fixture_end(fx)
  enddo

end subroutine test_nlt_shapes

!> With ParabolicNonLocal the non-local transport is (1-sigma)^2 with a unit coefficient and the diffusivity keeps the
!! simple shape.  This test is last in the suite, because KPP_init keeps the unit coefficient (in a saved local
!! variable) in later calls.
subroutine test_nlt_parabolic(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(column_state), target :: st ! The thermodynamic state
  type(KPP_CS), pointer :: CS => NULL() ! The KPP control structure
  type(calc_result) :: res ! The diffusivities
  real, allocatable :: ustar(:,:), bf(:,:,:), BLD(:,:) ! ustar [m s-1], buoyancy flux [m2 s-3], depth [m]
  real :: expect(nz+1) ! The expected diffusivities at interfaces [m2 s-1]
  integer :: k, i, j

  call setup(fx, "kpp_nlt_parab", [character(len=60) :: 'FIXED_OBLDEPTH = True', 'FIXED_OBLDEPTH_VALUE = 29.8', &
      'MATCH_TECHNIQUE = "ParabolicNonLocal"'], CS, st, 0.01)
  i = fx%G%isc ; j = fx%G%jsc
  call uniform_forcing(fx, 0.05, -1.0e-5, ustar, bf)
  call run_bld(fx, CS, st, ustar, bf, BLD)
  call run_calc(fx, CS, st, ustar, bf, res)
  expect(:) = 0.0
  do k=2,3 ; expect(k) = (1.0 - dz_m * real(k-1) / 29.8)**2 ; enddo
  call check_profile(error, res%NLTt(i,j,:), expect, "ParabolicNonLocal heat non-local shape, (1-sigma)^2", 1.0e-12)
  call check_profile(error, res%Kt(i,j,:), expected_K(29.8, 0.05, -1.0e-5, .false., .true.), &
                     "the gradient term uses the simple shape with ParabolicNonLocal", 1.0e-9)
  call KPP_end(CS) ; call test_fixture_end(fx)
end subroutine test_nlt_parabolic

!> Writing the checksums of the inputs and outputs, with DEBUG, does not change the results.
subroutine test_debug(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(column_state), target :: st ! The thermodynamic state
  type(KPP_CS), pointer :: CS => NULL() ! The KPP control structure
  type(calc_result) :: res, res_debug ! The diffusivities without and with debugging
  real, allocatable :: ustar(:,:), bf(:,:,:), BLD(:,:), BLD_debug(:,:)
  integer :: i, j

  call setup(fx, "kpp_nodebug", [character(len=60) :: 'INTERP_TYPE = "linear"'], CS, st, 0.01)
  call uniform_forcing(fx, 0.05, -1.0e-5, ustar, bf)
  call run_bld(fx, CS, st, ustar, bf, BLD)
  call run_calc(fx, CS, st, ustar, bf, res, K0=1.0e-5)
  call KPP_end(CS) ; call test_fixture_end(fx)
  call setup(fx, "kpp_debug", [character(len=60) :: 'INTERP_TYPE = "linear"'], CS, st, 0.01, &
             extra_lines=[character(len=60) :: 'DEBUG = True'])
  call check(error, CS%debug, .true., more="DEBUG is read")
  call run_bld(fx, CS, st, ustar, bf, BLD_debug)
  call run_calc(fx, CS, st, ustar, bf, res_debug, K0=1.0e-5)
  i = fx%G%isc ; j = fx%G%jsc
  call check_real(error, BLD_debug(i,j), BLD(i,j), more="depth with debugging [m]", thr=0.0)
  call check_real_array(error, res_debug%Kt(i,j,:), res%Kt(i,j,:), more="heat diffusivity with debugging", thr=0.0)
  call check_real_array(error, res_debug%Kv(i,j,:), res%Kv(i,j,:), more="viscosity with debugging", thr=0.0)
  call KPP_end(CS) ; call test_fixture_end(fx)
end subroutine test_debug

!> The three shortwave methods choose the surface buoyancy flux, from the whole surface flux, the flux less what
!! is absorbed below the boundary layer, or the flux less what is absorbed below the top layer.
subroutine test_sw_methods(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(column_state), target :: st ! The thermodynamic state
  type(KPP_CS), pointer :: CS => NULL() ! The KPP control structure
  type(calc_result) :: res ! The diffusivities
  real, allocatable :: ustar(:,:), bf(:,:,:), BLD(:,:) ! ustar [m s-1], buoyancy flux [m2 s-3], depth [m]
  character(len=8) :: methods(3)
  real :: B_use(3), K_t(nz+1)
  integer :: n, i, j

  methods = [ character(len=8) :: 'ALL_SW', 'MXL_SW', 'LV1_SW' ]
  ! The base is at level 3.75, so the flux at interface 4 is subtracted by MXL_SW, and that at interface 2 by LV1_SW
  B_use = [-4.0e-5, -4.0e-5 + 2.0e-5, -4.0e-5 + 3.0e-5]
  do n=1,3
    call setup(fx, "kpp_sw_"//trim(methods(n)), [character(len=60) :: 'FIXED_OBLDEPTH = True', &
        'FIXED_OBLDEPTH_VALUE = 29.8', 'KPP_SHORTWAVE_METHOD = "'//trim(methods(n))//'"'], CS, st, 0.01)
    i = fx%G%isc ; j = fx%G%jsc
    call uniform_forcing(fx, 0.05, 0.0, ustar, bf)
    bf(:,:,1) = -4.0e-5 ; bf(:,:,2) = -3.0e-5 ; bf(:,:,3) = -2.5e-5 ; bf(:,:,4) = -2.0e-5
    bf(:,:,5) = 0.0 ; bf(:,:,6) = 0.0
    call run_bld(fx, CS, st, ustar, bf, BLD)
    call run_calc(fx, CS, st, ustar, bf, res)
    K_t = expected_K(29.8, 0.05, B_use(n), .false., .true.)
    call check_profile(error, res%Kt(i,j,:), K_t, "heat diffusivity with shortwave method "//trim(methods(n)), 1.0e-9)
    call KPP_end(CS) ; call test_fixture_end(fx)
  enddo
end subroutine test_sw_methods

!> With MatchBoth and a uniform interior diffusivity K0, the boundary layer diffusivity is continuous with the
!! interior one, K = K0 at sigma = 1 with a vanishing slope, and so K = K0 wherever the diffusivity is replaced.
subroutine test_matching(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(column_state), target :: st ! The thermodynamic state
  type(KPP_CS), pointer :: CS => NULL() ! The KPP control structure
  type(calc_result) :: res ! The diffusivities
  real, allocatable :: ustar(:,:), bf(:,:,:), BLD(:,:) ! ustar [m s-1], buoyancy flux [m2 s-3], depth [m]
  real :: K0, G1, w, sig, K_e(nz+1)
  integer :: i, j, kw

  K0 = 2.0e-3
  call setup(fx, "kpp_matchboth", [character(len=60) :: 'FIXED_OBLDEPTH = True', 'FIXED_OBLDEPTH_VALUE = 30.0', &
      'ENHANCE_DIFFUSION = False', 'MATCH_TECHNIQUE = "MatchBoth"', 'KPP_IS_ADDITIVE = False'], CS, st, 0.01)
  i = fx%G%isc ; j = fx%G%jsc
  call uniform_forcing(fx, 0.05, 0.0, ustar, bf)
  call run_bld(fx, CS, st, ustar, bf, BLD)
  call run_calc(fx, CS, st, ustar, bf, res, K0=K0)
  ! G(1) = K0 / (h w) and G'(1) = 0, so G = sigma + (3 G(1) - 2) sigma^2 + (1 - 2 G(1)) sigma^3
  w = kappa * 0.05
  G1 = K0 / (30.0 * w)
  K_e(:) = K0
  do kw=2,4
    sig = dz_m * real(kw-1) / 30.0
    K_e(kw) = 30.0 * w * (sig + (3.0*G1 - 2.0) * sig**2 + (1.0 - 2.0*G1) * sig**3)
  enddo
  call check_real(error, res%Kt(i,j,4), K0, more="diffusivity at the base equals the interior value", &
                  thr=1.0e-9, rel=.true.)
  call check_profile(error, res%Kt(i,j,:), K_e, "matched heat diffusivity", 1.0e-9)
  call check_profile(error, res%Kv(i,j,:), K_e, "matched viscosity", 1.0e-9)
  call check_real(error, res%Kt(i,j,5), K0, more="interior value below the base", thr=1.0e-12, rel=.true.)
  call KPP_end(CS) ; call test_fixture_end(fx)

  ! MatchGradient uses the simple shape with the CVMix cubic shape for the non-local term: the same K as with no
  ! matching
  call setup(fx, "kpp_matchgrad", [character(len=60) :: 'FIXED_OBLDEPTH = True', 'FIXED_OBLDEPTH_VALUE = 30.0', &
      'ENHANCE_DIFFUSION = False', 'MATCH_TECHNIQUE = "MatchGradient"'], CS, st, 0.01)
  call run_bld(fx, CS, st, ustar, bf, BLD)
  call run_calc(fx, CS, st, ustar, bf, res)
  call check_real(error, res%Kt(i,j,4), 0.0, more="MatchGradient with no interior diffusivity vanishes at the base", &
                  thr=1.0e-9 * res%Kt(i,j,3))
  call check(error, res%Kt(i,j,3) > 0.0, more="MatchGradient has diffusivity inside the boundary layer")
  call KPP_end(CS) ; call test_fixture_end(fx)
end subroutine test_matching

!> KPP_IS_ADDITIVE adds the KPP diffusivity to that of the input, and otherwise replaces it where KPP has
!! a diffusivity.  Zeroing the KPP diffusivity leaves the input, and in passive mode the output is unchanged.
subroutine test_modes(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(column_state), target :: st ! The thermodynamic state
  type(KPP_CS), pointer :: CS => NULL() ! The KPP control structure
  type(calc_result) :: res ! The diffusivities
  real, allocatable :: ustar(:,:), bf(:,:,:), BLD(:,:) ! ustar [m s-1], buoyancy flux [m2 s-3], depth [m]
  real :: K0, K_e(nz+1), K_in(nz+1) ! The input and expected diffusivities [m2 s-1]
  integer :: i, j
  character(len=60) :: fixed(2)

  K0 = 1.0e-4
  fixed = [ character(len=40) :: 'FIXED_OBLDEPTH = True', 'FIXED_OBLDEPTH_VALUE = 22.0' ]
  K_e = expected_K(22.0, 0.05, 0.0, .false., .true.)
  K_in(:) = K0

  call setup(fx, "kpp_mode_add", fixed, CS, st, 0.01)
  i = fx%G%isc ; j = fx%G%jsc
  call uniform_forcing(fx, 0.05, 0.0, ustar, bf)
  call run_bld(fx, CS, st, ustar, bf, BLD)
  call run_calc(fx, CS, st, ustar, bf, res, K0=K0)
  call check_profile(error, res%Kt(i,j,:), K_in + K_e, "additive diffusivity", 1.0e-9)
  call check_profile(error, res%Kv(i,j,:), K_in + K_e, "additive viscosity", 1.0e-9)
  call KPP_end(CS) ; call test_fixture_end(fx)

  call setup(fx, "kpp_mode_replace", [character(len=60) :: fixed, 'KPP_IS_ADDITIVE = False'], CS, st, 0.01)
  call run_bld(fx, CS, st, ustar, bf, BLD)
  call run_calc(fx, CS, st, ustar, bf, res, K0=K0)
  call check_profile(error, res%Kt(i,j,:), merge(K_e, K_in, K_e /= 0.0), "replacing diffusivity", 1.0e-9)
  call check_profile(error, res%Ks(i,j,:), merge(K_e, K_in, K_e /= 0.0), "replacing salt diffusivity", 1.0e-9)
  call check_profile(error, res%Kv(i,j,:), merge(K_e, K_in, K_e /= 0.0), "replacing viscosity", 1.0e-9)
  call KPP_end(CS) ; call test_fixture_end(fx)

  call setup(fx, "kpp_mode_zero", [character(len=60) :: fixed, 'KPP_ZERO_DIFFUSIVITY = True'], CS, st, 0.01)
  call run_bld(fx, CS, st, ustar, bf, BLD)
  call uniform_forcing(fx, 0.05, -1.0e-4, ustar, bf)
  call run_calc(fx, CS, st, ustar, bf, res, K0=K0)
  call check_profile(error, res%Kt(i,j,:), K_in, "zeroed KPP diffusivity leaves the input", 1.0e-12)
  call check_profile(error, res%Kv(i,j,:), K_in, "zeroed KPP viscosity leaves the input", 1.0e-12)
  call check(error, maxval(res%NLTt(i,j,:)) > 0.0, more="the non-local transport is still computed when zeroed")
  call KPP_end(CS) ; call test_fixture_end(fx)

  call setup(fx, "kpp_mode_passive", [character(len=60) :: fixed, 'PASSIVE = True'], CS, st, 0.01)
  call uniform_forcing(fx, 0.05, 0.0, ustar, bf)
  call run_bld(fx, CS, st, ustar, bf, BLD)
  call run_calc(fx, CS, st, ustar, bf, res, K0=K0)
  call check_profile(error, res%Kt(i,j,:), K_in, "passive mode leaves the diffusivity", 1.0e-12)
  call check_profile(error, res%Kv(i,j,:), K_in, "passive mode leaves the viscosity", 1.0e-12)
  call check_real(error, BLD(i,j), 22.0, more="passive mode still finds the boundary layer depth", thr=1.0e-12, &
      rel=.true.)
  call KPP_end(CS) ; call test_fixture_end(fx)
end subroutine test_modes

!> The non-local tendency of a tracer is (NLT(k) - NLT(k+1)) F / h, which sums over the column to F (NLT(1) -
!> NLT(bottom))
!! times the time step: zero when the transport vanishes at the surface, as it does for KPP, so that the transport only
!! redistributes the tracer.  A transport that is 1 at the surface gives the whole flux.
subroutine test_nlt_tracer(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(column_state), target :: st ! The thermodynamic state
  type(KPP_CS), pointer :: CS => NULL() ! The KPP control structure
  type(calc_result) :: res ! The diffusivities
  type(tracer_type), pointer :: tr => NULL() ! A tracer with no diagnostics
  real, allocatable :: ustar(:,:), bf(:,:,:), BLD(:,:), h3(:,:,:), nlt(:,:,:), flux(:,:), scalar(:,:,:), s0(:,:,:)
  real :: expect, tot, tend(nz) ! The expected and total tracer change and the tracer change in each layer [ppt]
  integer :: i, j, k, isd, ied, jsd, jed

  call setup(fx, "kpp_nlt_tracer", [character(len=60) :: 'FIXED_OBLDEPTH = True', 'FIXED_OBLDEPTH_VALUE = 29.8'], &
             CS, st, 0.01)
  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed
  i = fx%G%isc ; j = fx%G%jsc
  call uniform_forcing(fx, 0.05, -1.0e-5, ustar, bf)
  call run_bld(fx, CS, st, ustar, bf, BLD)
  call run_calc(fx, CS, st, ustar, bf, res)
  allocate(tr)
  allocate(h3(isd:ied,jsd:jed,nz), source=dz_m * fx%GV%m_to_H)
  allocate(nlt(isd:ied,jsd:jed,nz+1), source=0.0)
  do k=1,nz+1 ; nlt(:,:,k) = res%NLTs(:,:,k) ; enddo
  allocate(flux(isd:ied,jsd:jed), source=2.0e-5 * fx%GV%m_to_H * fx%US%T_to_s)  ! A salt flux of 2e-5 ppt m s-1
  flux(:,:) = flux(:,:) * fx%US%ppt_to_S
  allocate(scalar(isd:ied,jsd:jed,nz), s0(isd:ied,jsd:jed,nz), source=0.0)
  scalar(:,:,:) = 35.0 * fx%US%ppt_to_S ; s0(:,:,:) = scalar(:,:,:)
  ! The non-local tendency of a column
  call KPP_NonLocalTransport_saln(CS, fx%G, fx%GV, h3, nlt, flux, dt_s * fx%US%s_to_T, tr, scalar)
  tot = 0.0
  do k=1,nz
    tend(k) = (scalar(i,j,k) - s0(i,j,k)) * (fx%US%S_to_ppt)
    expect = (res%NLTs(i,j,k) - res%NLTs(i,j,k+1)) / dz_m * 2.0e-5 * dt_s
    call check_real(error, tend(k), expect, more="tracer change in layer "//to_string(k)//" [ppt]", &
                    thr=1.0e-9*abs(2.0e-5*dt_s*maxval(res%NLTs(i,j,:))/dz_m) + 1.0e-30)
    tot = tot + tend(k) * dz_m
  enddo
  call check_real(error, tot, 0.0, more="the column integral of the non-local change is zero [ppt m]", &
                  thr=1.0e-12 * 2.0e-5 * dt_s)
  call check(error, tend(1) * 2.0e-5 < 0.0, more="the top layer loses the flux that is moved down")
  call check(error, any(tend(2:nz) * 2.0e-5 > 0.0), more="deeper layers gain it")
  call check_real(error, res%NLTs(i,j,1), 0.0, more="the non-local transport is zero at the surface", thr=1.0e-30)
  ! The temperature version has the same form, and ignores C_p
  scalar(:,:,:) = 20.0 * fx%US%degC_to_C
  flux(:,:) = 1.0e-5 * fx%GV%m_to_H * fx%US%T_to_s * fx%US%degC_to_C
  nlt(:,:,:) = 0.0 ; nlt(:,:,1) = 1.0 ; nlt(:,:,2) = 0.5
  s0(:,:,:) = scalar(:,:,:)
  call KPP_NonLocalTransport_temp(CS, fx%G, fx%GV, h3, nlt, flux, dt_s * fx%US%s_to_T, tr, scalar, 4000.0)
  ! With a transport of 1 at the surface the column integral is the whole flux
  tot = 0.0
  do k=1,nz ; tot = tot + (scalar(i,j,k) - s0(i,j,k)) * fx%US%C_to_degC * dz_m ; enddo
  call check_real(error, tot, 1.0e-5 * dt_s, more="a unit transport at the surface applies the whole flux [degC m]", &
                  thr=1.0e-9 * 1.0e-5 * dt_s)
  call check_real(error, (scalar(i,j,1) - s0(i,j,1)) * fx%US%C_to_degC, 1.0e-5 * dt_s * 0.5 / dz_m, &
                  more="top layer change with transport falling from 1 to 0.5 [degC]", &
                      thr=1.0e-9 * 1.0e-5 * dt_s / dz_m)
  call KPP_end(CS) ; call test_fixture_end(fx)
end subroutine test_nlt_tracer

!> The non-local transport routine on a generic tracer scales the flux, and applies nothing if the non-local
!! transport is not applied, and the generic routine and the specific ones agree.
subroutine test_nlt_options(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(column_state), target :: st ! The thermodynamic state
  type(KPP_CS), pointer :: CS => NULL() ! The KPP control structure
  type(tracer_type), pointer :: tr => NULL() ! A tracer with no diagnostics
  real, allocatable :: h3(:,:,:), nlt(:,:,:), flux(:,:), a(:,:,:), b(:,:,:), c(:,:,:)
  integer :: i, j, k, isd, ied, jsd, jed

  call setup(fx, "kpp_nlt_opt", [character(len=60) :: 'FIXED_OBLDEPTH = True'], CS, st, 0.01)
  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed
  i = fx%G%isc ; j = fx%G%jsc
  allocate(tr)
  allocate(h3(isd:ied,jsd:jed,nz), source=dz_m * fx%GV%m_to_H)
  allocate(nlt(isd:ied,jsd:jed,nz+1), source=0.0)
  do k=1,nz+1 ; nlt(:,:,k) = max(0.0, 0.3 * real(4-k)) ; enddo
  allocate(flux(isd:ied,jsd:jed), source=1.0)
  allocate(a(isd:ied,jsd:jed,nz), b(isd:ied,jsd:jed,nz), c(isd:ied,jsd:jed,nz), source=7.0)
  call KPP_NonLocalTransport(CS, fx%G, fx%GV, h3, nlt, flux, 2.0, fx%diag, tr, a)
  call KPP_NonLocalTransport(CS, fx%G, fx%GV, h3, nlt, flux, 2.0, fx%diag, tr, b, flux_scale=0.25)
  call KPP_NonLocalTransport(CS, fx%G, fx%GV, h3, nlt, flux, 2.0, fx%diag, tr, c, flux_scale=0.0)
  call check_real(error, (b(i,j,1) - 7.0) * 4.0, a(i,j,1) - 7.0, more="a flux scale of 1/4 scales the change", &
                  thr=1.0e-12 * abs(a(i,j,1) - 7.0))
  call check_real(error, c(i,j,2), 7.0, more="a zero flux scale gives no change", thr=1.0e-30)
  ! Layer 1 loses (0.9 - 0.6) and layer 4 gains (0 - 0.3 -> -0.3 is the drop): the change is (NLT(k) - NLT(k+1)) F dt
  ! / h
  call check_real(error, a(i,j,1) - 7.0, (nlt(i,j,1) - nlt(i,j,2)) * 2.0 / (dz_m * fx%GV%m_to_H), &
                  more="the change in layer 1", thr=1.0e-9)
  call KPP_end(CS) ; call test_fixture_end(fx)

  ! When the non-local transport is only diagnostic (not applied) the tracer is unchanged
  call setup(fx, "kpp_nlt_noapply", [character(len=60) :: 'APPLY_NONLOCAL_TRANSPORT = False'], CS, st, 0.01)
  a(:,:,:) = 7.0
  call KPP_NonLocalTransport(CS, fx%G, fx%GV, h3, nlt, flux, 2.0, fx%diag, tr, a)
  call check_real_array(error, [maxval(abs(a - 7.0))], [0.0], more="the transport is not applied", thr=1.0e-30)
  call KPP_end(CS) ; call test_fixture_end(fx)
end subroutine test_nlt_options

!> Smoothing the boundary layer depth applies the 1-1-4-1-1 filter, with zero weight for land neighbors, N_SMOOTH
!! times, and DEEPEN_ONLY_VIA_SMOOTHING keeps depths that smoothing would make shallower.
subroutine test_smoothing(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(column_state), target :: st ! The thermodynamic state
  type(KPP_CS), pointer :: CS => NULL() ! The KPP control structure
  real, allocatable :: ustar(:,:), bf(:,:,:), B0(:,:), B1(:,:), B2(:,:)
  real, allocatable :: prev(:,:), expect(:,:), B1s1(:,:)
  integer :: i, j, s, isc, iec, jsc, jec, iw, ie
  real :: ww, we, ws, wn, wc

  ! Unsmoothed depths, which differ from column to column through the friction velocity
  call setup(fx, "kpp_smooth0", [character(len=60) :: 'INTERP_TYPE = "linear"'], CS, st, 0.01)
  isc = fx%G%isc ; iec = fx%G%iec ; jsc = fx%G%jsc ; jec = fx%G%jec
  call uniform_forcing(fx, 0.03, 0.0, ustar, bf)
  do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    ustar(i,j) = 0.02 + 0.01 * real(i - isc) + 0.003 * real(j - jsc)
  enddo ; enddo
  call run_bld(fx, CS, st, ustar, bf, B0)
  call check(error, maxval(B0(isc:iec,jsc:jec)) - minval(B0(isc:iec,jsc:jec)) > 3.0, &
             more="the unsmoothed depths vary between columns")
  call KPP_end(CS) ; call test_fixture_end(fx)

  allocate(prev, source=B0) ; allocate(expect, source=B0)
  do s=1,2
    call setup(fx, "kpp_smooth"//to_string(s), [character(len=60) :: 'INTERP_TYPE = "linear"', &
        'N_SMOOTH = '//to_string(s)], CS, st, 0.01)
    call run_bld(fx, CS, st, ustar, bf, B1)
    ! The stencil is applied s times, with zero weight for the points outside the domain, where the mask is zero
    prev(:,:) = B0(:,:)
    block
      integer :: pass
      do pass=1,s
        expect(:,:) = prev(:,:)
        do j=jsc,jec ; do i=isc,iec
          ww = 0.125 * fx%G%mask2dT(i-1,j) ; we = 0.125 * fx%G%mask2dT(i+1,j)
          ws = 0.125 * fx%G%mask2dT(i,j-1) ; wn = 0.125 * fx%G%mask2dT(i,j+1)
          wc = 1.0 - (ww + we + ws + wn)
          ! The domain of the fixture is periodic in x, so the neighbors across the edge are on the other side
          iw = i - 1 ; if (i == isc) iw = iec
          ie = i + 1 ; if (i == iec) ie = isc
          expect(i,j) = wc * prev(i,j) + ww * prev(iw,j) + we * prev(ie,j) + ws * prev(i,j-1) + wn * prev(i,j+1)
          expect(i,j) = min(expect(i,j), 50.0)
        enddo ; enddo
        prev(:,:) = expect(:,:)
      enddo
    end block
    do j=jsc,jec ; do i=isc,iec
      call check_real(error, B1(i,j), expect(i,j), more="smoothed depth after "//to_string(s)//" passes [m]", &
                      thr=1.0e-10, rel=.true.)
      call check_real(error, CS%kOBL(i,j), expected_kobl(B1(i,j)), more="the level is found for the smoothed depth", &
                      thr=1.0e-12, rel=.true.)
    enddo ; enddo
    if (s == 1) then ; allocate(B1s1, mold=B1) ; B1s1(:,:) = B1(:,:) ; endif
    call KPP_end(CS) ; call test_fixture_end(fx)
  enddo

  ! The answer date before 20240501 orders the sum differently but gives the same result to rounding
  call setup(fx, "kpp_smooth_old", [character(len=60) :: 'INTERP_TYPE = "linear"', 'N_SMOOTH = 1', &
      'ANSWER_DATE = 20230101'], CS, st, 0.01)
  call run_bld(fx, CS, st, ustar, bf, B2)
  call check_real(error, maxval(abs(B2(isc:iec,jsc:jec) - B1s1(isc:iec,jsc:jec))), 0.0, &
                  more="old answer date smoothing agrees to rounding [m]", thr=1.0e-12 * 50.0)
  call KPP_end(CS) ; call test_fixture_end(fx)

  ! Deepen only: the smoothed depth is not shallower than the unsmoothed one
  call setup(fx, "kpp_smooth_deepen", [character(len=60) :: 'INTERP_TYPE = "linear"', 'N_SMOOTH = 1', &
      'DEEPEN_ONLY_VIA_SMOOTHING = True'], CS, st, 0.01)
  call run_bld(fx, CS, st, ustar, bf, B2)
  do j=jsc,jec ; do i=isc,iec
    call check(error, B2(i,j) >= B0(i,j) * (1.0 - 1.0e-12), more="deepen only never makes the depth shallower")
  enddo ; enddo
  call check(error, any(B2(isc:iec,jsc:jec) > B0(isc:iec,jsc:jec) + 1.0e-3), more="some depths are made deeper")
  call KPP_end(CS) ; call test_fixture_end(fx)
end subroutine test_smoothing

!> Identical columns give identical results, and a land point is skipped, leaving its initial diffusivities
subroutine test_uniform_and_land(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(column_state), target :: st ! The thermodynamic state
  type(KPP_CS), pointer :: CS => NULL() ! The KPP control structure
  type(calc_result) :: res ! The diffusivities
  real, allocatable :: ustar(:,:), bf(:,:,:), BLD(:,:) ! ustar [m s-1], buoyancy flux [m2 s-3], depth [m]
  real :: mask_save ! The saved mask of a point that is made land [nondim]
  integer :: i, j, il, jl

  call setup(fx, "kpp_uniform", [character(len=60) :: 'INTERP_TYPE = "linear"'], CS, st, 0.01)
  call uniform_forcing(fx, 0.04, -1.0e-5, ustar, bf)
  call run_bld(fx, CS, st, ustar, bf, BLD)
  call run_calc(fx, CS, st, ustar, bf, res, K0=1.0e-5)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real(error, BLD(i,j), BLD(fx%G%isc,fx%G%jsc), more="uniform depth [m]", thr=1.0e-14, rel=.true.)
    call check_real_array(error, res%Kt(i,j,:), res%Kt(fx%G%isc,fx%G%jsc,:), more="uniform heat diffusivity", &
        thr=1.0e-14)
    call check_real_array(error, res%Kv(i,j,:), res%Kv(fx%G%isc,fx%G%jsc,:), more="uniform viscosity", thr=1.0e-14)
    call check_real_array(error, res%NLTt(i,j,:), res%NLTt(fx%G%isc,fx%G%jsc,:), more="uniform transport", thr=1.0e-14)
  enddo ; enddo

  ! A land point: the depth is not found and the diffusivities keep their input
  il = fx%G%isc + 1 ; jl = fx%G%jsc + 1
  mask_save = fx%G%mask2dT(il,jl)
  fx%G%mask2dT(il,jl) = 0.0
  CS%OBLdepth(il,jl) = -1.0 ! A marker that the land point is not touched, in the units of the model
  call run_bld(fx, CS, st, ustar, bf, BLD)
  call run_calc(fx, CS, st, ustar, bf, res, K0=1.0e-5)
  fx%G%mask2dT(il,jl) = mask_save
  call check_real(error, BLD(il,jl), -1.0 * fx%US%Z_to_m, more="the depth at a land point is not changed [m]", &
      thr=1.0e-30)
  call check_real_array(error, res%Kt(il,jl,:), [(1.0e-5, i=1,nz+1)], more="the input diffusivity at the land point", &
                        thr=1.0e-20)
  call check_real(error, BLD(il-1,jl), BLD(fx%G%isc,fx%G%jsc), more="neighbors of the land point are unchanged [m]", &
                  thr=1.0e-14, rel=.true.)
  call KPP_end(CS) ; call test_fixture_end(fx)
end subroutine test_uniform_and_land

!> A layer of zero thickness has its thickness inflated by the work-around, which takes the extra thickness from
!! the layer below so the column depth is unchanged.  The diffusivity stays finite and non-negative either way.
subroutine test_vanished_layer(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(column_state), target :: st ! The thermodynamic state
  type(KPP_CS), pointer :: CS => NULL() ! The KPP control structure
  type(calc_result) :: res ! The diffusivities
  real, allocatable :: ustar(:,:), bf(:,:,:), BLD(:,:) ! ustar [m s-1], buoyancy flux [m2 s-3], depth [m]
  type(calc_result) :: res2 ! The diffusivities of the case with the work-around
  real :: hcol(nz), hcol2(nz) ! The layer thicknesses of the column with a vanished layer, and of the column that the
                             ! work-around is equivalent to [m]
  integer :: i, j, n

  hcol = [10.0, 10.0, 0.0, 10.0, 10.0]
  do n=1,2
    call setup(fx, "kpp_vanish"//to_string(n), [character(len=60) :: 'FIXED_OBLDEPTH = True', &
        'FIXED_OBLDEPTH_VALUE = 25.0', 'CVMix_ZERO_H_WORK_AROUND = '//merge('0.5', '0.0', n == 2)], CS, st, 0.01)
    i = fx%G%isc ; j = fx%G%jsc
    call uniform_forcing(fx, 0.05, -1.0e-5, ustar, bf)
    call run_bld(fx, CS, st, ustar, bf, BLD)
    call run_calc(fx, CS, st, ustar, bf, res, h_in=hcol)
    call check(error, all(res%Kt(i,j,:) >= 0.0) .and. all(res%Kt(i,j,:) < 1.0), &
               more="finite non-negative diffusivity with a vanished layer, case "//to_string(n))
    call check(error, all(res%Kv(i,j,:) >= 0.0) .and. all(res%Kv(i,j,:) < 1.0), &
               more="finite non-negative viscosity with a vanished layer, case "//to_string(n))
    call check(error, res%Kt(i,j,3) > 0.0, more="diffusivity inside the boundary layer with a vanished layer")
    if (n == 2) res2 = res
    call KPP_end(CS) ; call test_fixture_end(fx)
  enddo

  ! With a work-around of 0.5 m, the vanished layer is inflated to 0.5 m and the extra is taken from the layer below,
  ! so the result is that of the column with the layers 10, 10, 0.5, 9.5 and 10 m, with no work-around.
  hcol2 = [10.0, 10.0, 0.5, 9.5, 10.0]
  call setup(fx, "kpp_vanish_ref", [character(len=60) :: 'FIXED_OBLDEPTH = True', &
      'FIXED_OBLDEPTH_VALUE = 25.0'], CS, st, 0.01)
  call uniform_forcing(fx, 0.05, -1.0e-5, ustar, bf)
  call run_bld(fx, CS, st, ustar, bf, BLD)
  call run_calc(fx, CS, st, ustar, bf, res, h_in=hcol2)
  call check_real_array(error, res2%Kt(i,j,:), res%Kt(i,j,:), thr=1.0e-12 * maxval(abs(res%Kt(i,j,:))), &
                        more="the work-around gives the heat diffusivity of the inflated column [m2 s-1]")
  call check_real_array(error, res2%Kv(i,j,:), res%Kv(i,j,:), thr=1.0e-12 * maxval(abs(res%Kv(i,j,:))), &
                        more="the work-around gives the viscosity of the inflated column [m2 s-1]")
  call KPP_end(CS) ; call test_fixture_end(fx)
end subroutine test_vanished_layer

!> KPP_get_BLD returns the depth the module found, in the units of Z or in the units asked for, and KPP_end deallocates
subroutine test_get_bld_end(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(column_state), target :: st ! The thermodynamic state
  type(KPP_CS), pointer :: CS => NULL() ! The KPP control structure
  real, allocatable :: ustar(:,:), bf(:,:,:), BLD(:,:), b_z(:,:), b_cm(:,:)
  integer :: i, j

  call setup(fx, "kpp_getbld", [character(len=60) :: 'FIXED_OBLDEPTH = True', 'FIXED_OBLDEPTH_VALUE = 23.0'], CS, st, &
      0.01)
  i = fx%G%isc ; j = fx%G%jsc
  call uniform_forcing(fx, 0.05, 0.0, ustar, bf)
  call run_bld(fx, CS, st, ustar, bf, BLD)
  allocate(b_z(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), b_cm(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=0.0)
  call KPP_get_BLD(CS, b_z, fx%G, fx%US)
  call check_real(error, b_z(i,j) * fx%US%Z_to_m, 23.0, more="the depth in Z units [m]", thr=1.0e-12, rel=.true.)
  call check_real(error, b_z(i,j), CS%OBLdepth(i,j), more="the depth is that of the control structure", thr=0.0)
  call KPP_get_BLD(CS, b_cm, fx%G, fx%US, 100.0)
  call check_real(error, b_cm(i,j), 2300.0, more="the depth in cm", thr=1.0e-12, rel=.true.)
  call KPP_end(CS)
  call check(error, .not.associated(CS), more="the control structure is deallocated")
  call test_fixture_end(fx)
end subroutine test_get_bld_end

!> With the diagnostics requested, the KPP diagnostics have positive ids, and the arrays that are posted are filled
!! with the values that are found from the state, and the diagnostics of tracers are posted.
subroutine test_diagnostics(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(column_state), target :: st ! The thermodynamic state
  type(KPP_CS), pointer :: CS => NULL() ! The KPP control structure
  type(calc_result) :: res ! The diffusivities
  type(tracer_type), pointer :: tr => NULL() ! A tracer with diagnostics
  real, allocatable :: ustar(:,:), bf(:,:,:), BLD(:,:), h3(:,:,:), nlt(:,:,:), flux(:,:), scalar(:,:,:)
  real :: N2_expect, drho_expect
  integer :: i, j, k, isd, ied, jsd, jed

  call setup(fx, "kpp_diags", [character(len=60) :: 'N_SMOOTH = 1', 'INTERP_TYPE = "linear"'], CS, st, 0.01)
  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed
  i = fx%G%isc ; j = fx%G%jsc
  call check(error, all([CS%id_OBLdepth, CS%id_OBLdepth_original, CS%id_BulkRi, CS%id_N, CS%id_N2, CS%id_Ws, &
                         CS%id_Vt2, CS%id_BulkUz2, CS%id_BulkDrho, CS%id_uStar, CS%id_buoyFlux, CS%id_Sigma, &
                         CS%id_Kv_KPP, CS%id_Kt_KPP, CS%id_Ks_KPP, CS%id_Tsurf, CS%id_Ssurf, CS%id_Usurf, &
                         CS%id_Vsurf, CS%id_Kd_in, CS%id_NLTt, CS%id_NLTs, CS%id_EnhK, CS%id_EnhVt2, &
                         CS%id_La_SL] > 0), more="every requested KPP diagnostic has a positive id")
  call uniform_forcing(fx, 0.05, -1.0e-5, ustar, bf)
  call run_bld(fx, CS, st, ustar, bf, BLD)
  call run_calc(fx, CS, st, ustar, bf, res, K0=1.0e-5)
  ! The surface layer is the top layer, as the surface layer extent is a tenth of a depth of at least 10 m
  call check_real(error, CS%Tsurf(i,j) * fx%US%C_to_degC, 20.0, more="surface temperature [degC]", thr=1.0e-12)
  call check_real(error, CS%Ssurf(i,j) * fx%US%S_to_ppt, 35.0, more="surface salinity [ppt]", thr=1.0e-12)
  call check_real(error, CS%Usurf(i,j), 0.0, more="surface zonal velocity [m s-1]", thr=1.0e-30)
  call check_real(error, CS%Vsurf(i,j), 0.0, more="surface meridional velocity [m s-1]", thr=1.0e-30)
  call check_real(error, CS%OBLdepth_original(i,j) * fx%US%Z_to_m, expected_bld(0.05, -1.0e-5, 0.01), &
                  more="the depth before smoothing is the closed form value [m]", thr=1.0e-6, rel=.true.)
  ! The smoothing of a uniform field changes nothing
  call check_real(error, CS%OBLdepth(i,j), CS%OBLdepth_original(i,j), more="smoothing a uniform depth [Z]", &
                  thr=1.0e-12, rel=.true.)
  do k=1,nz
    drho_expect = 0.2 * 0.01 * real(k-1)
    call check_real(error, CS%dRho(i,j,k) * fx%US%R_to_kg_m3, drho_expect, &
                    more="density difference from the surface layer in layer "//to_string(k)//" [kg m-3]", &
                    thr=1.0e-9)
  enddo
  do k=2,nz
    N2_expect = g_mks * 0.2 * 0.01 / (Rho0_mks * dz_m)
    call check_real(error, CS%N2(i,j,k) * fx%US%s_to_T**2, N2_expect, &
                    more="buoyancy frequency squared at interface "//to_string(k)//" [s-2]", &
                    thr=1.0e-9 * N2_expect)
    call check_real(error, CS%N(i,j,k) * fx%US%s_to_T, sqrt(max(CS%N2(i,j,k) * fx%US%s_to_T**2, 0.0)), &
                    more="buoyancy frequency at interface "//to_string(k)//" [s-1]", thr=1.0e-9 * sqrt(N2_expect))
  enddo
  do k=1,nz+1
    call check_real(error, CS%sigma(i,j,k), (real(k-1) * dz_m) / BLD(i,j), &
                    more="sigma at interface "//to_string(k)//" [nondim]", thr=1.0e-9)
  enddo
  call check_real(error, CS%Kt_KPP(i,j,2) * fx%US%Z2_T_to_m2_s, res%Kt(i,j,2) - 1.0e-5, &
      more="posted heat diffusivity, without the input [m2 s-1]", &
                  thr=1.0e-9 * res%Kt(i,j,2))
  call check_real(error, CS%Kv_KPP(i,j,2) * fx%US%Z2_T_to_m2_s, res%Kv(i,j,2) - 1.0e-5, &
      more="posted viscosity, without the input [m2 s-1]", &
                  thr=1.0e-9 * res%Kv(i,j,2))
  do k=1,nz
    call check(error, ieee_is_finite(CS%BulkRi(i,j,k)), more="the bulk Richardson number is finite, layer "// &
               to_string(k))
    call check(error, ieee_is_finite(CS%Vt2(i,j,k)) .and. (CS%Vt2(i,j,k) > 0.0), &
               more="unresolved shear is finite and positive in the stratified column, layer "//to_string(k))
    call check(error, ieee_is_finite(CS%Ws(i,j,k)) .and. (CS%Ws(i,j,k) > 0.0), &
               more="the scalar velocity scale is finite and positive, layer "//to_string(k))
  enddo
  ! Inside the boundary layer (layers 1 to 4), the velocity scale of the scalar is that of a uniform friction velocity
  ! and buoyancy flux, the unresolved shear Vt2 is proportional to the depth of the middle of the layer (1, 3, 5
  ! and 7 times the value of the top layer, for layers of 10 m), and the density difference from the surface is also
  ! proportional to depth, so the bulk Richardson number is uniform.
  do k=2,4
    call check_real(error, CS%Ws(i,j,k), CS%Ws(i,j,1), rel=.true., thr=1.0e-9, &
                    more="the scalar velocity scale is uniform in the boundary layer, layer "//to_string(k))
    call check_real(error, CS%Vt2(i,j,k), real(2*k-1) * CS%Vt2(i,j,1), rel=.true., thr=1.0e-9, &
                    more="unresolved shear is proportional to depth in the boundary layer, layer "//to_string(k))
    call check_real(error, CS%BulkRi(i,j,k), CS%BulkRi(i,j,1), rel=.true., thr=1.0e-9, &
                    more="the bulk Richardson number is uniform in the boundary layer, layer "//to_string(k))
  enddo

  ! Tracer diagnostics are posted with the non-local transport
  allocate(tr)
  tr%id_net_surfflux = register_diag_field('ocean_model', 'kpp_test_surfflux', fx%diag%axesT1, fx%Time, &
                                           'Net surface flux of a test tracer', 'ppt m s-1')
  tr%id_NLT_tendency = register_diag_field('ocean_model', 'kpp_test_tendency', fx%diag%axesTL, fx%Time, &
                                           'Non-local tendency of a test tracer', 'ppt s-1')
  tr%id_NLT_budget = register_diag_field('ocean_model', 'kpp_test_budget', fx%diag%axesTL, fx%Time, &
                                         'Non-local budget of a test tracer', 'ppt m s-1')
  call check(error, all([tr%id_net_surfflux, tr%id_NLT_tendency, tr%id_NLT_budget] > 0), &
             more="the tracer diagnostics have positive ids")
  allocate(h3(isd:ied,jsd:jed,nz), source=dz_m * fx%GV%m_to_H)
  allocate(nlt(isd:ied,jsd:jed,nz+1), source=0.0)
  do k=1,nz+1 ; nlt(:,:,k) = res%NLTs(:,:,k) ; enddo
  allocate(flux(isd:ied,jsd:jed), source=2.0e-5 * fx%GV%m_to_H * fx%US%T_to_s * fx%US%ppt_to_S)
  allocate(scalar(isd:ied,jsd:jed,nz), source=35.0 * fx%US%ppt_to_S)
  call KPP_NonLocalTransport_saln(CS, fx%G, fx%GV, h3, nlt, flux, dt_s * fx%US%s_to_T, tr, scalar)
  call check_real(error, (scalar(i,j,1) - 35.0 * fx%US%ppt_to_S) * fx%US%S_to_ppt, &
                  (res%NLTs(i,j,1) - res%NLTs(i,j,2)) / dz_m * 2.0e-5 * dt_s, &
                  more="top layer change with the tracer diagnostics [ppt]", thr=1.0e-9 * 2.0e-5 * dt_s)
  call KPP_end(CS) ; call test_fixture_end(fx)
end subroutine test_diagnostics

end module MOM_CVMix_KPP_tests
