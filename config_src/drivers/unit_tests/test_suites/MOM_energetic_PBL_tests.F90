! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the energetically consistent planetary boundary layer (ePBL) parameterization of
!! Reichl and Hallberg (2018), "A simplified energetics based planetary boundary layer (ePBL)
!! approach for ocean climate simulations", Ocean Modelling 132, 112-129.
!!
!! The tests cover the grid-free helper routines: the mstar closures (find_mstar) and the Langmuir
!! enhancement of mstar, the potential energy change of mixing across a single interface (find_PE_chg
!! and find_Kd_from_PE_chg), the TKE-decay adjustment factor (exp_decay_TKE_adjust), and the
!! column solver ePBL_column on idealised single columns.
!!
!! All unit scaling factors are 1, so internal units are the same as MKS units and the comments
!! below use MKS units.  The energetic_PBL_CS control structure is filled directly with the
!! documented defaults of energetic_PBL_init, rather than by calling it.
module MOM_energetic_PBL_tests

use MOM_energetic_PBL, only : energetic_PBL_CS, ePBL_column_diags
use MOM_energetic_PBL, only : find_mstar, find_PE_chg, find_Kd_from_PE_chg, exp_decay_TKE_adjust, ePBL_column
use MOM_energetic_PBL, only : Use_Fixed_mstar, mstar_from_Ekman, mstar_from_RH18
use MOM_energetic_PBL, only : No_Langmuir, Langmuir_rescale, Langmuir_add, wT_from_cRoot_TKE
use MOM_grid,          only : ocean_grid_type
use MOM_unit_scaling,  only : unit_scale_type, unit_no_scaling_init
use MOM_verticalGrid,  only : verticalGrid_type
use MOM_wave_interface, only : wave_parameters_CS
use testdrive,         only : check, error_type, new_unittest, unittest_type
use MOM_testdrive_utils, only : check_real, check_real_array, collect_error
use, intrinsic :: ieee_arithmetic, only : ieee_is_finite

implicit none ; private

public :: collect_tests

real, parameter :: Rho0 = 1000.0 !< The Boussinesq reference density [kg m-3]
real, parameter :: g_Earth = 9.8 !< The gravitational acceleration [m s-2]
real, parameter :: alpha_T = 2.0e-4 !< The thermal expansion coefficient of the linear EOS [degC-1]
real, parameter :: beta_S = 7.6e-4 !< The haline contraction coefficient of the linear EOS [ppt-1]
real, parameter :: C_Ek_default = 0.085 !< Default of MSTAR2_COEF2, the Ekman rotation limit coefficient [nondim]
real, parameter :: C_stab_default = 0.3 !< Default of MSTAR2_COEF1, the stabilizing coefficient [nondim]

!> The state of a two-layer column used to test the potential energy calculations
type :: two_layer_type
  real :: h_a, h_b !< The layer thicknesses [m]
  real :: T_a, T_b !< The layer temperatures [degC]
  real :: S_a, S_b !< The layer salinities [ppt]
  real :: cT_a, cT_b !< The factors dT_to_dPE_a and dT_to_dPE_b relating a layer's temperature change to the
                     !! column potential energy [J m-2 degC-1]
  real :: cS_a, cS_b !< The factors dS_to_dPE_a and dS_to_dPE_b relating a layer's salinity change to the
                     !! column potential energy [J m-2 ppt-1]
  real :: hT_a, hT_b !< The factors mass dSpV/dT in the two layers [m degC-1]
  real :: hS_a, hS_b !< The factors mass dSpV/dS in the two layers [m ppt-1]
end type two_layer_type

!> The result of a single-column ePBL solution
type :: column_result_type
  real :: Kd(21)       !< The interface diffusivities [m2 s-1]
  real :: mixvel(21)   !< The mixing velocity scale [m s-1]
  real :: mixlen(21)   !< The mixing length scale [m]
  real :: MLD          !< The diagnosed mixed layer depth [m]
  type(ePBL_column_diags) :: eCD !< The column energy diagnostics
end type column_result_type

contains

!> Collect the unit tests for the ePBL module
subroutine collect_tests(testsuite)
  type(unittest_type), allocatable, intent(out) :: testsuite(:) !< The collection of tests

  testsuite = [ &
    new_unittest("mstar: constant scheme returns the constant for surface and bottom layers", test_mstar_constant), &
    new_unittest("mstar: OM4 rotation (Ekman) limit is C_Ek ln(u*/(f h))", test_mstar_ekman_rotation), &
    new_unittest("mstar: OM4 stabilizing limit and the mstar cap", test_mstar_ekman_stabilizing), &
    new_unittest("mstar: OM4 saturates at the Obukhov limit 1.25 when rotation vanishes", test_mstar_ekman_obukhov), &
    new_unittest("mstar: convective reduction of mstar follows its closed form", test_mstar_convective_reduction), &
    new_unittest("mstar: old and new answer dates agree for OM4 and RH18", test_mstar_answer_dates), &
    new_unittest("mstar: RH18 neutral, rotating and stabilizing values", test_mstar_rh18_values), &
    new_unittest("mstar: bounded, finite and monotonic in boundary layer depth", test_mstar_sweeps), &
    new_unittest("Langmuir: no enhancement without Langmuir scheme or at huge La", test_langmuir_none), &
    new_unittest("Langmuir: rescaling matches 1+c La^p, is capped, and grows as La falls", test_langmuir_rescale), &
    new_unittest("Langmuir: additive form matches c La^p and mstar_LT is the full change", test_langmuir_additive), &
    new_unittest("Langmuir: modified Langmuir number follows its documented linear form", test_langmuir_modified_la), &
    new_unittest("PE change: matches two-layer implicit diffusion and physical limit", test_pe_chg_analytic), &
    new_unittest("PE change: zero without contrast, positive for stable and negative for unstable", test_pe_chg_sign), &
    new_unittest("PE change: saturating dependence on diffusivity and incremental additivity", test_pe_chg_scaling), &
    new_unittest("PE change: derivative outputs match finite differences", test_pe_chg_derivatives), &
    new_unittest("PE change: column height correction applies only to a falling column", test_pe_chg_colht), &
    new_unittest("Kd from PE change: is consistent with find_PE_chg in both regimes", test_kd_from_pe), &
    new_unittest("TKE decay adjustment: equal-layer closed form, limits and monotonicity", test_exp_decay_adjust), &
    new_unittest("TKE decay adjustment: continuous across its series-expansion branches", test_exp_decay_continuity), &
    new_unittest("ePBL column: no forcing gives no mixing", test_column_unforced), &
    new_unittest("ePBL column: wind mixing is bounded and deepens with ustar", test_column_wind), &
    new_unittest("ePBL column: surface cooling deepens the boundary layer", test_column_cooling), &
    new_unittest("ePBL column: original and incremental PE calculations agree", test_column_pe_forms) &
  ]
end subroutine collect_tests

!> Set a control structure to the defaults documented in energetic_PBL_init (CONSTANT mstar,
!! cube-root-TKE velocity scale, the current answer date, and no Langmuir turbulence).
subroutine set_default_CS(CS)
  type(energetic_PBL_CS), intent(out) :: CS !< The control structure to fill

  CS%VonKar = 0.41 ; CS%omega = 7.2921e-5 ; CS%omega_frac = 0.0
  CS%nstar = 0.2
  CS%Use_MLD_iteration = .true. ; CS%MLD_iteration_guess = .false. ; CS%MLD_bisection = .false.
  CS%MLD_iter_bug = .false. ; CS%max_MLD_its = 20
  CS%MixLenExponent = 2.0 ; CS%MKE_to_TKE_effic = 0.0 ; CS%direct_calc = .false.
  CS%ustar_min = 0.0 ; CS%Ekman_scale_coef = 1.0 ; CS%transLay_scale = 0.1
  CS%MLD_tol = 1.0 ; CS%min_mix_len = 0.0
  CS%wT_scheme = wT_from_cRoot_TKE ; CS%wstar_ustar_coef = 1.0
  CS%vstar_surf_fac = 1.2 ; CS%vstar_scale_fac = 1.0
  CS%mstar_scheme = Use_Fixed_mstar ; CS%BBL_mstar_scheme = Use_Fixed_mstar
  CS%mstar_cap = -1.0 ; CS%TKE_decay = 2.5 ; CS%fixed_mstar = 1.2 ; CS%BBL_fixed_mstar = 1.2
  CS%C_Ek = C_Ek_default ; CS%mstar_coef = C_stab_default
  CS%RH18_mstar_cN1 = 0.275 ; CS%RH18_mstar_cN2 = 8.0 ; CS%RH18_mstar_cN3 = -5.0
  CS%RH18_mstar_cS1 = 0.2 ; CS%RH18_mstar_cS2 = 0.4
  CS%mstar_convect_coef = 0.0
  CS%Use_LT = .false. ; CS%LT_enhance_form = No_Langmuir
  CS%LT_enhance_coef = 0.447 ; CS%LT_enhance_exp = -1.33
  CS%LaC_MLD_Ek = -0.87 ; CS%LaC_MLD_Ob_stab = 0.0 ; CS%LaC_Ek_Ob_stab = 0.95
  CS%LaC_MLD_Ob_un = 0.0 ; CS%LaC_Ek_Ob_un = 0.95 ; CS%Max_Enhance_M = 5.0
  CS%eqdisc = .false. ; CS%eqdisc_v0 = .false. ; CS%eqdisc_v0h = .false.
  CS%TKE_diagnostics = .true. ; CS%debug = .false. ; CS%options_diff = 0
  CS%answer_date = 99991231 ; CS%orig_PE_calc = .true.
end subroutine set_default_CS

!> Return the mstar that find_mstar gives for a surface boundary layer
real function mstar_of(CS, US, B, ustar, BLD, absf)
  type(energetic_PBL_CS), intent(in) :: CS !< The ePBL control structure
  type(unit_scale_type),  intent(in) :: US !< A dimensional unit scaling type
  real, intent(in) :: B     !< The buoyancy flux [m2 s-3]
  real, intent(in) :: ustar !< The friction velocity [m s-1]
  real, intent(in) :: BLD   !< The boundary layer depth [m]
  real, intent(in) :: absf  !< The absolute value of the Coriolis parameter [s-1]

  call find_mstar(CS, US, B, ustar, BLD, absf, .false., mstar_of)
end function mstar_of

! ----------------------------------------------------------------------------------------------------
! find_mstar
! ----------------------------------------------------------------------------------------------------

!> With the CONSTANT scheme mstar is the MSTAR (surface) or MSTAR_BBL (bottom) constant, independent of the
!! forcing and of the cap, whenever the convective reduction is off (MSTAR_CONV_ADJ = 0, the default).
subroutine test_mstar_constant(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(energetic_PBL_CS) :: CS ! The control structure
  type(unit_scale_type), pointer :: US !  Unit scaling, all 1
  real :: mstar ! The returned value of mstar [nondim]
  real :: B(3) ! Buoyancy fluxes used [m2 s-3]
  integer :: n

  US => NULL() ; call unit_no_scaling_init(US)
  call set_default_CS(CS)
  CS%fixed_mstar = 1.7 ; CS%BBL_fixed_mstar = 0.6 ; CS%mstar_cap = 0.1 ! The cap must not matter here
  B = [-1.0e-6, 0.0, 1.0e-7]
  do n=1,3
    call find_mstar(CS, US, B(n), 0.01, 25.0, 1.0e-4, .false., mstar)
    call check_real(err, mstar, 1.7, more="surface constant mstar, B="//trim(real_str(B(n))), thr=1.0e-14)
    call collect_error(error, err)
    call find_mstar(CS, US, B(n), 0.01, 25.0, 1.0e-4, .true., mstar)
    call check_real(err, mstar, 0.6, more="bottom constant mstar, B="//trim(real_str(B(n))), thr=1.0e-14)
    call collect_error(error, err)
  enddo
end subroutine test_mstar_constant

!> In the OM4 closure with no buoyancy flux and no convective reduction, mstar = C_Ek ln(u*/(f h)) when
!! u* > f h (the Ekman-limited regime) and 0 when u* < f h (Reichl and Hallberg 2018, rotation limit).
subroutine test_mstar_ekman_rotation(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(energetic_PBL_CS) :: CS ! The control structure
  type(unit_scale_type), pointer :: US !  Unit scaling, all 1
  real :: mstar ! The returned value of mstar [nondim]

  US => NULL() ; call unit_no_scaling_init(US)
  call set_default_CS(CS)
  CS%mstar_scheme = mstar_from_Ekman

  ! u*/(f h) = 0.01/(1e-4 * 10) = 10
  mstar = mstar_of(CS, US, 0.0, 0.01, 10.0, 1.0e-4)
  call check_real(err, mstar, C_Ek_default * log(10.0), more="u*/(f h)=10", thr=1.0e-12)
  call collect_error(error, err)
  ! u*/(f h) = 0.01/(1e-4 * 5) = 20, so the result is C_Ek ln(20)
  mstar = mstar_of(CS, US, 0.0, 0.01, 5.0, 1.0e-4)
  call check_real(err, mstar, C_Ek_default * log(20.0), more="u*/(f h)=20", thr=1.0e-12)
  call collect_error(error, err)
  ! Doubling u* at fixed f h adds C_Ek ln 2
  mstar = mstar_of(CS, US, 0.0, 0.02, 10.0, 1.0e-4) - mstar_of(CS, US, 0.0, 0.01, 10.0, 1.0e-4)
  call check_real(err, mstar, C_Ek_default * log(2.0), more="doubling u*", thr=1.0e-12)
  call collect_error(error, err)
  ! u*/(f h) = 0.01/(1e-4*1000) = 0.1 < 1: the boundary layer is deeper than the Ekman depth, so no mixing
  mstar = mstar_of(CS, US, 0.0, 0.01, 1000.0, 1.0e-4)
  call check_real(err, mstar, 0.0, more="u*/(f h)=0.1", thr=1.0e-14)
  call collect_error(error, err)
end subroutine test_mstar_ekman_rotation

!> The stabilizing limit is C_stab sqrt(B/(u*^2 f)) for B > 0, taken when it exceeds the rotation limit,
!! and a positive MSTAR_CAP bounds the final answer.
subroutine test_mstar_ekman_stabilizing(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(energetic_PBL_CS) :: CS ! The control structure
  type(unit_scale_type), pointer :: US !  Unit scaling, all 1
  real :: mstar ! The returned value of mstar [nondim]

  US => NULL() ; call unit_no_scaling_init(US)
  call set_default_CS(CS)
  CS%mstar_scheme = mstar_from_Ekman

  ! B/(u*^2 f) = 1e-7 / (1e-4 * 1e-4) = 10, and u* < f h so the rotation limit is 0.
  mstar = mstar_of(CS, US, 1.0e-7, 0.01, 1000.0, 1.0e-4)
  call check_real(err, mstar, C_stab_default * sqrt(10.0), more="stabilizing limit", thr=1.0e-12)
  call collect_error(error, err)
  ! Quadrupling B doubles the stabilizing limit
  mstar = mstar_of(CS, US, 4.0e-7, 0.01, 1000.0, 1.0e-4)
  call check_real(err, mstar, 2.0 * C_stab_default * sqrt(10.0), more="4x buoyancy flux", thr=1.0e-12)
  call collect_error(error, err)
  ! The larger of the stabilizing and rotation limits applies: here the rotation limit is 0.085 ln(10) = 0.196
  ! but the stabilizing limit is 0.3*sqrt(10)=0.95
  mstar = mstar_of(CS, US, 1.0e-7, 0.01, 10.0, 1.0e-4)
  call check_real(err, mstar, C_stab_default * sqrt(10.0), more="stabilizing exceeds rotation", thr=1.0e-12)
  call collect_error(error, err)
  ! A cap smaller than the result is applied
  CS%mstar_cap = 0.5
  mstar = mstar_of(CS, US, 1.0e-7, 0.01, 1000.0, 1.0e-4)
  call check_real(err, mstar, 0.5, more="capped", thr=1.0e-14)
  call collect_error(error, err)
  ! A cap larger than the result has no effect
  CS%mstar_cap = 5.0
  mstar = mstar_of(CS, US, 1.0e-7, 0.01, 1000.0, 1.0e-4)
  call check_real(err, mstar, C_stab_default * sqrt(10.0), more="loose cap", thr=1.0e-12)
  call collect_error(error, err)
end subroutine test_mstar_ekman_stabilizing

!> The rotation-limited term is capped at 1.25 (about 0.5/von Karman, the Obukhov limit), which is what is
!! approached when rotation is negligible.
subroutine test_mstar_ekman_obukhov(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(energetic_PBL_CS) :: CS ! The control structure
  type(unit_scale_type), pointer :: US !  Unit scaling, all 1
  real :: mstar ! The returned value of mstar [nondim]

  US => NULL() ; call unit_no_scaling_init(US)
  call set_default_CS(CS)
  CS%mstar_scheme = mstar_from_Ekman

  ! u*/(f h) = 0.01 / (1e-12 * 25) = 4e8; 0.085 ln(4e8) = 1.68 > 1.25
  mstar = mstar_of(CS, US, 0.0, 0.01, 25.0, 1.0e-12)
  call check_real(err, mstar, 1.25, more="f -> 0", thr=1.0e-12)
  call collect_error(error, err)
  ! A tiny boundary layer with a normal Coriolis parameter is also at the limit
  mstar = mstar_of(CS, US, 0.0, 0.01, 1.0e-6, 1.0e-4)
  call check_real(err, mstar, 1.25, more="h -> 0", thr=1.0e-12)
  call collect_error(error, err)
  ! A cap below 1.25 applies to this limit too
  CS%mstar_cap = 1.0
  mstar = mstar_of(CS, US, 0.0, 0.01, 25.0, 1.0e-12)
  call check_real(err, mstar, 1.0, more="capped f -> 0", thr=1.0e-14)
  call collect_error(error, err)
end subroutine test_mstar_ekman_obukhov

!> A destabilizing buoyancy flux multiplies mstar by 1 - c T1/(T1+T2) with T1 = h |B| and T2 = 2 mstar u*^3
!! (the MSTAR_CONV_ADJ coefficient c), so there is no reduction without convection and the maximum
!! reduction is the factor 1-c for vigorous convection.
subroutine test_mstar_convective_reduction(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(energetic_PBL_CS) :: CS ! The control structure
  type(unit_scale_type), pointer :: US !  Unit scaling, all 1
  real :: mstar0 ! The mstar without convective reduction [nondim]
  real :: mstar  ! The returned value of mstar [nondim]
  real :: T1, T2 ! The convective and mechanical terms [m3 s-3]
  real :: ustar  ! The friction velocity [m s-1]
  real :: BLD    ! The boundary layer depth [m]
  real :: Bf     ! The buoyancy flux [m2 s-3]

  US => NULL() ; call unit_no_scaling_init(US)
  call set_default_CS(CS)
  CS%mstar_scheme = mstar_from_Ekman
  CS%mstar_convect_coef = 0.5
  ustar = 0.01 ; BLD = 10.0
  mstar0 = C_Ek_default * log(10.0) ! The value without buoyancy flux, from the rotation limit

  Bf = -1.0e-6
  T1 = BLD * (-Bf) ; T2 = 2.0 * mstar0 * ustar**3
  mstar = mstar_of(CS, US, Bf, ustar, BLD, 1.0e-4)
  call check_real(err, mstar, mstar0 * (1.0 - 0.5 * (T1 / (T1 + T2))), more="B=-1e-6", thr=1.0e-12)
  call collect_error(error, err)
  ! Strong convection approaches the factor 1 - c
  mstar = mstar_of(CS, US, -1.0e3, ustar, BLD, 1.0e-4)
  call check_real(err, mstar, 0.5 * mstar0, more="strong convection", thr=1.0e-6, rel=.true.)
  call collect_error(error, err)
  ! No reduction for stabilizing or zero buoyancy flux (the stabilizing limit is zero when B=0 so use B=0 only)
  mstar = mstar_of(CS, US, 0.0, ustar, BLD, 1.0e-4)
  call check_real(err, mstar, mstar0, more="B=0", thr=1.0e-12)
  call collect_error(error, err)
  ! The reduction also applies to the constant scheme
  CS%mstar_scheme = Use_Fixed_mstar ; CS%fixed_mstar = 1.2
  T2 = 2.0 * 1.2 * ustar**3
  mstar = mstar_of(CS, US, Bf, ustar, BLD, 1.0e-4)
  call check_real(err, mstar, 1.2 * (1.0 - 0.5 * (T1 / (T1 + T2))), more="constant scheme, B=-1e-6", thr=1.0e-12)
  call collect_error(error, err)
  ! The reduction is monotonic in the strength of convection
  mstar0 = mstar_of(CS, US, -1.0e-7, ustar, BLD, 1.0e-4)
  mstar = mstar_of(CS, US, -1.0e-5, ustar, BLD, 1.0e-4)
  call check(err, mstar < mstar0, more="stronger convection reduces mstar more")
  call collect_error(error, err)
end subroutine test_mstar_convective_reduction

!> The answer dates before 20190101 use slightly different (offset) expressions for the same closures, and they
!! agree with the current ones to the size of the offsets.
subroutine test_mstar_answer_dates(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(energetic_PBL_CS) :: CS_old, CS_new ! The control structures for old and new answer dates
  type(unit_scale_type), pointer :: US !  Unit scaling, all 1
  real :: m_old, m_new ! mstar with the old and new expressions [nondim]
  integer :: scheme, n
  real :: Bs(3) ! Buoyancy fluxes [m2 s-3]
  real :: BLDs(3) ! Boundary layer depths [m]
  integer :: m

  US => NULL() ; call unit_no_scaling_init(US)
  Bs = [-1.0e-7, 0.0, 1.0e-7] ; BLDs = [5.0, 30.0, 200.0]
  do n=1,2
    scheme = mstar_from_Ekman ; if (n==2) scheme = mstar_from_RH18
    call set_default_CS(CS_old) ; call set_default_CS(CS_new)
    CS_old%mstar_scheme = scheme ; CS_new%mstar_scheme = scheme
    CS_old%answer_date = 20180101 ; CS_new%answer_date = 20240101
    do m=1,3
      m_old = mstar_of(CS_old, US, Bs(m), 0.01, BLDs(m), 1.0e-4)
      m_new = mstar_of(CS_new, US, Bs(m), 0.01, BLDs(m), 1.0e-4)
      ! The old forms add 1e-10 s-1 to f, which changes the result by less than 1e-6 of its size here.
      ! (The convective reduction, which also has an offset, is tested separately and is off here.)
      call check_real(err, m_old, m_new, thr=2.0e-5, rel=.true., &
                      more="old vs new answer date, scheme and case: "//digit(scheme)//digit(m))
      call collect_error(error, err)
    enddo
  enddo
end subroutine test_mstar_answer_dates

!> RH18 closure: mstar = N + S, with N = c1 w/(1+w), w = c2 exp(c3 h f/u*) and S = s1 (B^2 h/(u*^5 f))^s2.
!! With the published coefficients (0.275, 8, -5, 0.2, 0.4) the non-rotating, neutral limit is 0.275*8/9.
subroutine test_mstar_rh18_values(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(energetic_PBL_CS) :: CS ! The control structure
  type(unit_scale_type), pointer :: US !  Unit scaling, all 1
  real :: mstar ! The returned value of mstar [nondim]
  real :: w     ! The exponential term [nondim]
  real :: Bf    ! A buoyancy flux [m2 s-3]

  US => NULL() ; call unit_no_scaling_init(US)
  call set_default_CS(CS)
  CS%mstar_scheme = mstar_from_RH18

  ! Neutral and h f/u* -> 0 : N = 0.275 * 8/9
  mstar = mstar_of(CS, US, 0.0, 0.01, 1.0e-9, 1.0e-4)
  call check_real(err, mstar, 0.275 * 8.0 / 9.0, more="neutral, h->0", thr=1.0e-9)
  call collect_error(error, err)
  ! Neutral with h f/u* = 10*1e-4/0.01 = 0.1: w = 8 exp(-0.5), written in the 1 - 1/(1+w) form
  w = 8.0 * exp(-0.5)
  mstar = mstar_of(CS, US, 0.0, 0.01, 10.0, 1.0e-4)
  call check_real(err, mstar, 0.275 * (1.0 - 1.0 / (1.0 + w)), more="neutral, h f/u*=0.1", thr=1.0e-12)
  call collect_error(error, err)
  ! Strongly rotation limited (h f/u* = 1000): no mechanical mixing
  mstar = mstar_of(CS, US, 0.0, 0.01, 1.0e5, 1.0e-4)
  call check_real(err, mstar, 0.0, more="h f/u*=1000", thr=1.0e-12)
  call collect_error(error, err)
  ! Stabilizing: B^2 h/(u*^5 f) = 1 gives S = 0.2.  Here h=10, u*^5 f = 1e-14 so B^2 = 1e-15.
  Bf = sqrt(1.0e-15)
  mstar = mstar_of(CS, US, Bf, 0.01, 10.0, 1.0e-4)
  call check_real(err, mstar, 0.275 * (1.0 - 1.0 / (1.0 + w)) + 0.2, more="stabilizing S=0.2", thr=1.0e-9)
  call collect_error(error, err)
  ! With exponent 1/2, B^2 h/(u*^5 f) = 4 gives S = 0.2 * 2
  CS%RH18_mstar_cS2 = 0.5
  Bf = 2.0 * sqrt(1.0e-15)
  mstar = mstar_of(CS, US, Bf, 0.01, 10.0, 1.0e-4)
  call check_real(err, mstar, 0.275 * (1.0 - 1.0 / (1.0 + w)) + 0.4, more="stabilizing exponent 0.5", thr=1.0e-9)
  call collect_error(error, err)
  ! Destabilizing flux has no stabilizing term (and no convective reduction at the default coefficient 0)
  CS%RH18_mstar_cS2 = 0.4
  mstar = mstar_of(CS, US, -1.0e-6, 0.01, 10.0, 1.0e-4)
  call check_real(err, mstar, 0.275 * (1.0 - 1.0 / (1.0 + w)), more="destabilizing", thr=1.0e-12)
  call collect_error(error, err)
end subroutine test_mstar_rh18_values

!> Over a range of forcing, mstar is finite and non-negative, respects MSTAR_CAP, and in the absence of a
!! buoyancy flux decreases (weakly) as the boundary layer deepens.
subroutine test_mstar_sweeps(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(energetic_PBL_CS) :: CS ! The control structure
  type(unit_scale_type), pointer :: US !  Unit scaling, all 1
  real :: mstar, mstar_prev ! The returned value of mstar and the value for the previous depth [nondim]
  real, parameter :: ustars(3) = [1.0e-3, 1.0e-2, 0.1] ! Friction velocities [m s-1]
  real, parameter :: fs(3) = [1.0e-6, 1.0e-5, 1.0e-4] ! Coriolis parameters [s-1]
  real, parameter :: Bs(4) = [-1.0e-6, 0.0, 1.0e-9, 1.0e-6] ! Buoyancy fluxes [m2 s-3]
  integer :: scheme, iu, jf, kb, n, nbad_nan, nbad_neg, nbad_cap, nbad_mono
  real :: BLD ! The boundary layer depth [m]

  US => NULL() ; call unit_no_scaling_init(US)
  nbad_nan = 0 ; nbad_neg = 0 ; nbad_cap = 0 ; nbad_mono = 0
  do scheme=mstar_from_Ekman, mstar_from_RH18
    call set_default_CS(CS)
    CS%mstar_scheme = scheme ; CS%mstar_cap = 0.8 ; CS%mstar_convect_coef = 0.3
    do iu=1,3 ; do jf=1,3 ; do kb=1,4
      mstar_prev = huge(1.0)
      do n=0,12
        BLD = 2.0**n ! 1 m to 4096 m
        mstar = mstar_of(CS, US, Bs(kb), ustars(iu), BLD, fs(jf))
        if (.not.ieee_is_finite(mstar)) nbad_nan = nbad_nan + 1
        if (mstar < 0.0) nbad_neg = nbad_neg + 1
        if (scheme==mstar_from_Ekman) then
          if (mstar > 0.8) nbad_cap = nbad_cap + 1
        endif
        ! With no buoyancy flux the mechanical mstar cannot grow as the layer deepens
        if (Bs(kb) == 0.0) then
          if (mstar > mstar_prev * (1.0 + 1.0e-12)) nbad_mono = nbad_mono + 1
          mstar_prev = mstar
        endif
      enddo
    enddo ; enddo ; enddo
  enddo
  call check(err, nbad_nan, 0, more="number of non-finite mstar values")
  call collect_error(error, err)
  call check(err, nbad_neg, 0, more="number of negative mstar values")
  call collect_error(error, err)
  call check(err, nbad_cap, 0, more="number of OM4 values above MSTAR_CAP")
  call collect_error(error, err)
  call check(err, nbad_mono, 0, more="number of increases of neutral mstar with depth")
  call collect_error(error, err)
end subroutine test_mstar_sweeps

!> Return a one-character digit string for a small non-negative integer
function digit(n) result(s)
  integer, intent(in) :: n !< The integer, between 0 and 9
  character(len=1) :: s    !< The digit
  write(s, '(I1)') n
end function digit

! ----------------------------------------------------------------------------------------------------
! Langmuir enhancement of mstar
! ----------------------------------------------------------------------------------------------------

!> Without a Langmuir scheme, or with La -> infinity, mstar is not enhanced.
subroutine test_langmuir_none(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(energetic_PBL_CS) :: CS ! The control structure
  type(unit_scale_type), pointer :: US !  Unit scaling, all 1
  real :: mstar0, mstar, mstar_LT, LAmod ! mstar without and with Langmuir effects, its Langmuir part [nondim],
                                          ! and the modified Langmuir number [nondim]

  US => NULL() ; call unit_no_scaling_init(US)
  call set_default_CS(CS)
  mstar0 = mstar_of(CS, US, 0.0, 0.01, 10.0, 1.0e-4)

  ! No Langmuir turbulence (the default form): the Langmuir number is ignored
  call find_mstar(CS, US, 0.0, 0.01, 10.0, 1.0e-4, .false., mstar, Langmuir_Number=0.2, mstar_LT=mstar_LT, &
                  Convect_Langmuir_Number=LAmod)
  call check_real(err, mstar, mstar0, more="no Langmuir scheme", thr=1.0e-14)
  call collect_error(error, err)
  call check_real(err, mstar_LT, 0.0, more="no Langmuir scheme, mstar_LT", thr=1.0e-14)
  call collect_error(error, err)

  ! Enhancement tends to 1 as La -> infinity, for the multiplicative form
  CS%LT_enhance_form = Langmuir_rescale
  call find_mstar(CS, US, 0.0, 0.01, 10.0, 1.0e-4, .false., mstar, Langmuir_Number=1.0e6, mstar_LT=mstar_LT, &
                  Convect_Langmuir_Number=LAmod)
  ! 0.447 * (1e6*0.913)^-1.33 is about 5e-9, so the tolerance 1e-7 is ample.
  call check_real(err, mstar / mstar0, 1.0, more="La=1e6, rescale", thr=1.0e-7)
  call collect_error(error, err)
  ! and the additive form adds nothing
  CS%LT_enhance_form = Langmuir_add
  call find_mstar(CS, US, 0.0, 0.01, 10.0, 1.0e-4, .false., mstar, Langmuir_Number=1.0e6, mstar_LT=mstar_LT, &
                  Convect_Langmuir_Number=LAmod)
  call check_real(err, mstar - mstar0, 0.0, more="La=1e6, add", thr=1.0e-7)
  call collect_error(error, err)

  ! The bottom boundary layer never uses Langmuir turbulence
  CS%LT_enhance_form = Langmuir_rescale
  call find_mstar(CS, US, 0.0, 0.01, 10.0, 1.0e-4, .true., mstar, Langmuir_Number=0.1)
  call check_real(err, mstar, CS%BBL_fixed_mstar, more="bottom layer ignores La", thr=1.0e-14)
  call collect_error(error, err)
end subroutine test_langmuir_none

!> For LT_ENHANCE_FORM = RESCALE, mstar is multiplied by min(Max_Enhance_M, 1 + c La^p), which with c=0.447 and
!! p=-1.33 increases monotonically as the Langmuir number decreases, until it reaches the cap of 5.
subroutine test_langmuir_rescale(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(energetic_PBL_CS) :: CS ! The control structure
  type(unit_scale_type), pointer :: US !  Unit scaling, all 1
  real :: mstar0, mstar, mstar_LT, LAmod ! Values of mstar without and with Langmuir effects [nondim], its
                                          ! Langmuir part [nondim], and the modified Langmuir number [nondim]
  real :: enh, enh_prev ! The enhancement factor and its value for the previous La [nondim]
  real, parameter :: las(7) = [3.0, 1.0, 0.5, 0.3, 0.2, 0.1, 0.02] ! Langmuir numbers, decreasing [nondim]
  integer :: n

  US => NULL() ; call unit_no_scaling_init(US)
  call set_default_CS(CS)
  CS%LT_enhance_form = Langmuir_rescale
  CS%LaC_MLD_Ek = 0.0 ! So that the modified Langmuir number is just La when B = 0
  mstar0 = mstar_of(CS, US, 0.0, 0.01, 10.0, 1.0e-4)

  enh_prev = 1.0
  do n=1,7
    call find_mstar(CS, US, 0.0, 0.01, 10.0, 1.0e-4, .false., mstar, Langmuir_Number=las(n), mstar_LT=mstar_LT, &
                    Convect_Langmuir_Number=LAmod)
    enh = min(5.0, 1.0 + 0.447 * las(n)**(-1.33))
    call check_real(err, mstar, mstar0 * enh, more="La="//trim(real_str(las(n))), thr=1.0e-12, rel=.true.)
    call collect_error(error, err)
    call check_real(err, mstar_LT, (enh - 1.0) * mstar0, more="mstar_LT, La="//trim(real_str(las(n))), &
                    thr=1.0e-12, rel=.true.)
    call collect_error(error, err)
    call check_real(err, LAmod, las(n), more="LAmod, La="//trim(real_str(las(n))), thr=1.0e-12, rel=.true.)
    call collect_error(error, err)
    call check(err, mstar / mstar0 >= enh_prev, more="enhancement does not decrease as La falls, La="// &
                    trim(real_str(las(n))))
    call collect_error(error, err)
    enh_prev = mstar / mstar0
  enddo
  ! The smallest La is above the cap
  call check_real(err, enh_prev, 5.0, more="capped at Max_Enhance_M", thr=1.0e-12)
  call collect_error(error, err)
  ! Enhancement of exactly 1 + 0.447 at La = 1
  call find_mstar(CS, US, 0.0, 0.01, 10.0, 1.0e-4, .false., mstar, Langmuir_Number=1.0, mstar_LT=mstar_LT, &
                  Convect_Langmuir_Number=LAmod)
  call check_real(err, mstar / mstar0, 1.447, more="La=1", thr=1.0e-12)
  call collect_error(error, err)
end subroutine test_langmuir_rescale

!> For LT_ENHANCE_FORM = ADDITIVE, mstar gains c La^p, and in either form mstar_LT is the whole change in mstar.
subroutine test_langmuir_additive(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(energetic_PBL_CS) :: CS ! The control structure
  type(unit_scale_type), pointer :: US !  Unit scaling, all 1
  real :: mstar0, mstar, mstar_LT, LAmod ! mstar without and with Langmuir effects, its Langmuir part and the
                                       ! modified Langmuir number [nondim]
  integer :: form

  US => NULL() ; call unit_no_scaling_init(US)
  call set_default_CS(CS)
  CS%LaC_MLD_Ek = 0.0
  CS%LT_enhance_form = Langmuir_add
  mstar0 = mstar_of(CS, US, 0.0, 0.01, 10.0, 1.0e-4)
  call find_mstar(CS, US, 0.0, 0.01, 10.0, 1.0e-4, .false., mstar, Langmuir_Number=0.4, mstar_LT=mstar_LT, &
                  Convect_Langmuir_Number=LAmod)
  call check_real(err, mstar, mstar0 + 0.447 * 0.4**(-1.33), more="additive", thr=1.0e-12, rel=.true.)
  call collect_error(error, err)
  call check_real(err, mstar_LT, 0.447 * 0.4**(-1.33), more="additive mstar_LT", thr=1.0e-12, rel=.true.)
  call collect_error(error, err)

  ! A different exponent and coefficient: the term is c La^p, so doubling La scales it by 2^p
  CS%LT_enhance_coef = 0.3 ; CS%LT_enhance_exp = -2.0
  call find_mstar(CS, US, 0.0, 0.01, 10.0, 1.0e-4, .false., mstar, Langmuir_Number=0.5, mstar_LT=mstar_LT, &
                  Convect_Langmuir_Number=LAmod)
  call check_real(err, mstar_LT, 0.3 * 4.0, more="c=0.3, p=-2, La=0.5", thr=1.0e-12, rel=.true.)
  call collect_error(error, err)

  ! In both forms mstar_out = mstar_in + mstar_LT
  do form=Langmuir_rescale, Langmuir_add
    CS%LT_enhance_form = form
    call find_mstar(CS, US, 0.0, 0.01, 10.0, 1.0e-4, .false., mstar, Langmuir_Number=0.7, mstar_LT=mstar_LT, &
                  Convect_Langmuir_Number=LAmod)
    call check_real(err, mstar, mstar0 + mstar_LT, more="mstar = mstar0 + mstar_LT, form "//digit(form), &
                    thr=1.0e-12, rel=.true.)
    call collect_error(error, err)
  enddo
end subroutine test_langmuir_additive

!> The modified Langmuir number is La (1 + max(-0.5, a1 h/L_Ek) + a4 L_Ek/L_Ob(stable) + a5 L_Ek/L_Ob(unstable)
!! + a2 h/L_Ob(stable) + a3 h/L_Ob(unstable)), with the Ekman depth u*/f, and the Obukhov depth u*^3/(kappa B).
subroutine test_langmuir_modified_la(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(energetic_PBL_CS) :: CS, CS_old ! The control structures, for the current and old answer dates
  type(unit_scale_type), pointer :: US !  Unit scaling, all 1
  real :: mstar, mstar_LT, LAmod, LAmod_old ! mstar and its Langmuir part [nondim], and the modified Langmuir
                                            ! number with the current and old answer dates [nondim]
  real :: La ! The Langmuir number [nondim]
  real :: Ek_Ob, h_Ob ! The ratios of Ekman and boundary layer depths to the Obukhov depth [nondim]

  US => NULL() ; call unit_no_scaling_init(US)
  call set_default_CS(CS)
  CS%LT_enhance_form = Langmuir_rescale
  La = 0.4

  ! Neutral: only the h/L_Ekman term acts.  h f/u* = 10 * 1e-4 / 0.01 = 0.1 gives 1 - 0.87*0.1.
  call find_mstar(CS, US, 0.0, 0.01, 10.0, 1.0e-4, .false., mstar, Langmuir_Number=La, mstar_LT=mstar_LT, &
                  Convect_Langmuir_Number=LAmod)
  call check_real(err, LAmod, La * (1.0 - 0.087), more="h f/u*=0.1", thr=1.0e-12, rel=.true.)
  call collect_error(error, err)
  ! The term is bounded below by -0.5: h f/u* = 1e4*1e-4/0.01 = 100 would give 1 - 87.
  call find_mstar(CS, US, 0.0, 0.01, 1.0e4, 1.0e-4, .false., mstar, Langmuir_Number=La, mstar_LT=mstar_LT, &
                  Convect_Langmuir_Number=LAmod)
  call check_real(err, LAmod, 0.5 * La, more="clamped at -0.5", thr=1.0e-12, rel=.true.)
  call collect_error(error, err)

  ! Stabilizing and destabilizing forcing use different coefficients.  With B = +-1e-7, kappa=0.41, u*=0.01,
  ! f=1e-4, h=10: L_Ek/L_Ob = kappa B/(f u*^2) = 4.1 and h/L_Ob = h kappa B/u*^3 = 0.41.
  CS%LaC_MLD_Ek = 0.0
  CS%LaC_Ek_Ob_stab = 0.95 ; CS%LaC_Ek_Ob_un = 0.3
  CS%LaC_MLD_Ob_stab = 0.1 ; CS%LaC_MLD_Ob_un = 0.2
  Ek_Ob = 0.41 * 1.0e-7 / (1.0e-4 * 0.01**2) ; h_Ob = 10.0 * 0.41 * 1.0e-7 / 0.01**3
  call find_mstar(CS, US, 1.0e-7, 0.01, 10.0, 1.0e-4, .false., mstar, Langmuir_Number=La, mstar_LT=mstar_LT, &
                  Convect_Langmuir_Number=LAmod)
  call check_real(err, LAmod, La * (1.0 + (0.95 * Ek_Ob + 0.1 * h_Ob)), more="stabilizing", thr=1.0e-9, rel=.true.)
  call collect_error(error, err)
  call find_mstar(CS, US, -1.0e-7, 0.01, 10.0, 1.0e-4, .false., mstar, Langmuir_Number=La, mstar_LT=mstar_LT, &
                  Convect_Langmuir_Number=LAmod)
  call check_real(err, LAmod, La * (1.0 + (0.3 * Ek_Ob + 0.2 * h_Ob)), more="destabilizing", thr=1.0e-9, rel=.true.)
  call collect_error(error, err)

  ! The expressions for answer dates before 20190101 differ only by small offsets.
  CS_old = CS ; CS_old%answer_date = 20180101
  call find_mstar(CS_old, US, 1.0e-7, 0.01, 10.0, 1.0e-4, .false., mstar, Langmuir_Number=La, mstar_LT=mstar_LT, &
                  Convect_Langmuir_Number=LAmod_old)
  call find_mstar(CS, US, 1.0e-7, 0.01, 10.0, 1.0e-4, .false., mstar, Langmuir_Number=La, mstar_LT=mstar_LT, &
                  Convect_Langmuir_Number=LAmod)
  ! The old form adds 1e-10 to f in a ratio with f = 1e-4, a relative change of 1e-6 in L_Ek.
  call check_real(err, LAmod_old, LAmod, more="old vs new answer date", thr=1.0e-5, rel=.true.)
  call collect_error(error, err)
end subroutine test_langmuir_modified_la

! ----------------------------------------------------------------------------------------------------
! find_PE_chg and find_Kd_from_PE_chg
! ----------------------------------------------------------------------------------------------------


!> Set up a two-layer column with a linear equation of state, with the layer factors that ePBL_column derives from
!! the equation of state: factor = (mass * layer-mean pressure) dSpV/dT and similar.
function make_two_layer(h_a, h_b, T_a, T_b, S_a, S_b) result(col)
  real, intent(in) :: h_a !< The upper layer thickness [m]
  real, intent(in) :: h_b !< The lower layer thickness [m]
  real, intent(in) :: T_a !< The upper layer temperature [degC]
  real, intent(in) :: T_b !< The lower layer temperature [degC]
  real, intent(in) :: S_a !< The upper layer salinity [ppt]
  real, intent(in) :: S_b !< The lower layer salinity [ppt]
  type(two_layer_type) :: col !< The column description

  real :: m_a, m_b ! The layer masses [kg m-2]
  real :: P_a, P_b ! The layer mean pressures [Pa]
  real :: dSpV_dT, dSpV_dS ! The partial derivatives of specific volume [m3 kg-1 degC-1], [m3 kg-1 ppt-1]

  col%h_a = h_a ; col%h_b = h_b ; col%T_a = T_a ; col%T_b = T_b ; col%S_a = S_a ; col%S_b = S_b
  dSpV_dT = alpha_T / Rho0 ; dSpV_dS = -beta_S / Rho0 ! SpV = (1 + alpha T - beta S) / Rho0
  m_a = Rho0 * h_a ; m_b = Rho0 * h_b
  P_a = 0.5 * g_Earth * m_a ; P_b = g_Earth * (m_a + 0.5 * m_b)
  col%cT_a = m_a * P_a * dSpV_dT ; col%cT_b = m_b * P_b * dSpV_dT
  col%cS_a = m_a * P_a * dSpV_dS ; col%cS_b = m_b * P_b * dSpV_dS
  col%hT_a = m_a * dSpV_dT ; col%hT_b = m_b * dSpV_dT
  col%hS_a = m_a * dSpV_dS ; col%hS_b = m_b * dSpV_dS
end function make_two_layer

!> Call find_PE_chg for a two-layer column with no previously applied diffusivity.
subroutine pe_of(col, Kddt_h, PE_chg, pres_Z, Kddt_h0, dPEc_dKd, dPE_max, dPEc_dKd_0, PE_ColHt_cor, hT_b_in)
  type(two_layer_type), intent(in) :: col !< The column
  real, intent(in) :: Kddt_h !< The diffusivity increment times the time step over the thickness [m]
  real, intent(out) :: PE_chg !< The potential energy change [J m-2]
  real, optional, intent(in) :: pres_Z !< The interface pressure, default 0 [Pa]
  real, optional, intent(in) :: Kddt_h0 !< The previous value of Kddt_h, default 0 [m]
  real, optional, intent(out) :: dPEc_dKd !< The derivative of PE_chg with Kddt_h [J m-3]
  real, optional, intent(out) :: dPE_max !< The limit of PE_chg for large Kddt_h [J m-2]
  real, optional, intent(out) :: dPEc_dKd_0 !< The derivative of PE_chg with Kddt_h for Kddt_h = 0 [J m-3]
  real, optional, intent(out) :: PE_ColHt_cor !< The column height correction to PE_chg [J m-2]
  real, optional, intent(in) :: hT_b_in !< An alternate value of dT_to_dColHt_b, default col%hT_b [m degC-1]

  real :: p, K0, hTb ! Local versions of optional inputs.

  p = 0.0 ; if (present(pres_Z)) p = pres_Z
  K0 = 0.0 ; if (present(Kddt_h0)) K0 = Kddt_h0
  hTb = col%hT_b ; if (present(hT_b_in)) hTb = hT_b_in
  call find_PE_chg(K0, Kddt_h, col%h_a, col%h_b, col%h_a*col%T_a, col%h_a*col%S_a, col%h_b*col%T_b, col%h_b*col%S_b, &
                   col%cT_a, col%cS_a, col%cT_b, col%cS_b, p, col%hT_a, col%hS_a, hTb, col%hS_b, &
                   PE_chg, dPEc_dKd=dPEc_dKd, dPE_max=dPE_max, dPEc_dKd_0=dPEc_dKd_0, PE_ColHt_cor=PE_ColHt_cor)
end subroutine pe_of

!> The potential energy change from implicit diffusion with Kddt_h across the interface between two layers,
!! worked out directly from the layer equations h_a (T_a' - T_a) = Kddt_h (T_b' - T_a') and
!! h_b (T_b' - T_b) = -Kddt_h (T_b' - T_a'), which give T_b' - T_a' = (T_b - T_a)/(1 + Kddt_h (1/h_a + 1/h_b)),
!! and likewise for salinity, followed by the sum of the layer factors times the layer changes.
real function two_layer_pe(col, Kddt_h)
  type(two_layer_type), intent(in) :: col !< The column
  real, intent(in) :: Kddt_h !< The diffusivity increment times the time step over the thickness [m]

  real :: DT, DS ! The final differences between the lower and upper layers [degC], [ppt]
  real :: dT_a, dT_b, dS_a, dS_b ! The changes in the layers' temperature [degC] and salinity [ppt]

  DT = (col%T_b - col%T_a) / (1.0 + Kddt_h * (1.0/col%h_a + 1.0/col%h_b))
  DS = (col%S_b - col%S_a) / (1.0 + Kddt_h * (1.0/col%h_a + 1.0/col%h_b))
  dT_a = Kddt_h * DT / col%h_a ; dT_b = -Kddt_h * DT / col%h_b
  dS_a = Kddt_h * DS / col%h_a ; dS_b = -Kddt_h * DS / col%h_b
  two_layer_pe = (col%cT_a * dT_a + col%cT_b * dT_b) + (col%cS_a * dS_a + col%cS_b * dS_b)
end function two_layer_pe

!> The PE change matches the energy change worked out from the implicit two-layer diffusion solution, and for
!! two equal layers mixed to uniformity it is g m^2 alpha (T_a - T_b) / 2, which is the textbook potential
!! energy of mixing, g h^2 (rho_b - rho_a) / 2 per unit area, for a linear equation of state.
subroutine test_pe_chg_analytic(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(two_layer_type) :: col ! The two-layer column
  real :: PE, dPE_max ! The potential energy change and its large-diffusivity limit [J m-2]
  real :: Kddt_h(4) ! The diffusivity increments times the time step over the thickness [m]
  real :: m ! A layer mass [kg m-2]
  integer :: n

  Kddt_h = [0.0, 0.5, 3.0, 40.0]

  ! Unequal layers with both temperature and salinity contrasts (stable: warm and salty ... on top overall)
  col = make_two_layer(10.0, 25.0, 18.0, 12.0, 35.0, 34.5)
  do n=1,4
    call pe_of(col, Kddt_h(n), PE)
    call check_real(err, PE, two_layer_pe(col, Kddt_h(n)), thr=1.0e-10, rel=.true., &
                    more="unequal layers, Kddt_h="//trim(real_str(Kddt_h(n))))
    call collect_error(error, err)
  enddo

  ! Equal layers, temperature only, complete mixing
  col = make_two_layer(20.0, 20.0, 15.0, 5.0, 35.0, 35.0)
  m = Rho0 * 20.0
  call pe_of(col, 1.0, PE, dPE_max=dPE_max)
  call check_real(err, dPE_max, 0.5 * g_Earth * m**2 * (alpha_T / Rho0) * (15.0 - 5.0), thr=1.0e-10, rel=.true., &
                  more="complete mixing of two equal layers")
  call collect_error(error, err)
  ! A huge diffusivity approaches the same limit
  call pe_of(col, 1.0e12, PE)
  call check_real(err, PE, dPE_max, thr=1.0e-9, rel=.true., more="Kddt_h=1e12")
  call collect_error(error, err)
end subroutine test_pe_chg_analytic

!> Mixing a stable contrast raises the potential energy, mixing an unstable one lowers it (and so releases
!! energy), and there is no change without a contrast in temperature and salinity.
subroutine test_pe_chg_sign(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(two_layer_type) :: col ! The two-layer column
  real :: PE ! The potential energy change [J m-2]
  real :: PE_mirror ! The potential energy change with the temperatures exchanged [J m-2]

  ! No contrast (exactly representable inputs so that the cancellation is exact)
  col = make_two_layer(10.0, 20.0, 12.5, 12.5, 35.0, 35.0)
  call pe_of(col, 3.0, PE)
  call check_real(err, PE, 0.0, more="no contrast", thr=1.0e-9)
  call collect_error(error, err)

  ! Warm over cold, same salinity: stable
  col = make_two_layer(10.0, 20.0, 20.0, 10.0, 35.0, 35.0)
  call pe_of(col, 3.0, PE)
  call check(err, PE > 0.0, more="stable column should gain potential energy")
  call collect_error(error, err)
  ! Fresh over salty: stable, so also positive
  col = make_two_layer(10.0, 20.0, 10.0, 10.0, 34.0, 35.0)
  call pe_of(col, 3.0, PE)
  call check(err, PE > 0.0, more="fresh over salty should gain potential energy")
  call collect_error(error, err)

  ! Cold over warm: unstable.  For equal layers the PE change is exactly antisymmetric under swapping the
  ! temperatures, since the layer factors are unchanged.
  col = make_two_layer(15.0, 15.0, 20.0, 10.0, 35.0, 35.0)
  call pe_of(col, 3.0, PE)
  col = make_two_layer(15.0, 15.0, 10.0, 20.0, 35.0, 35.0)
  call pe_of(col, 3.0, PE_mirror)
  call check(err, PE_mirror < 0.0, more="unstable column should lose potential energy")
  call collect_error(error, err)
  call check_real(err, PE_mirror, -PE, more="antisymmetry under exchange of T", thr=1.0e-12, rel=.true.)
  call collect_error(error, err)
end subroutine test_pe_chg_sign

!> PE_chg(Kddt_h) = core Kddt_h/(B (B + Kddt_h (h_a+h_b))) with B = h_a h_b: it vanishes at 0, rises
!! monotonically to dPE_max = core/(B (h_a + h_b)), is half of that at Kddt_h = B/(h_a+h_b), is linear in the
!! energy factors, and the changes for successive increments of Kddt_h add up.
subroutine test_pe_chg_scaling(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(two_layer_type) :: col, col2 ! The two-layer columns
  real :: PE, PE_prev, dPE_max, PE1, PE2, PEtot, PE_half ! Potential energy changes [J m-2]
  real :: K ! A diffusivity increment times the time step over the thickness [m]
  real :: B ! The product of the layer thicknesses [m2]
  integer :: n

  col = make_two_layer(10.0, 30.0, 18.0, 12.0, 35.0, 34.7)
  B = 10.0 * 30.0
  call pe_of(col, 0.0, PE, dPE_max=dPE_max)
  call check_real(err, PE, 0.0, more="PE_chg(0)", thr=1.0e-12)
  call collect_error(error, err)

  PE_prev = 0.0
  do n=-3,5
    K = 10.0**n
    call pe_of(col, K, PE)
    call check(err, (PE > PE_prev) .and. (PE < dPE_max), &
               more="PE_chg increases monotonically below dPE_max, Kddt_h="//trim(real_str(K)))
    call collect_error(error, err)
    PE_prev = PE
  enddo

  ! Half of the saturation value at Kddt_h = B/(h_a+h_b)
  call pe_of(col, B / 40.0, PE_half)
  call check_real(err, PE_half, 0.5 * dPE_max, more="half saturation", thr=1.0e-12, rel=.true.)
  call collect_error(error, err)

  ! Doubling the energy factors (with the same contrast) doubles the potential energy change
  col2 = col
  col2%cT_a = 2.0 * col%cT_a ; col2%cT_b = 2.0 * col%cT_b ; col2%cS_a = 2.0 * col%cS_a ; col2%cS_b = 2.0 * col%cS_b
  call pe_of(col, 2.0, PE1) ; call pe_of(col2, 2.0, PE2)
  call check_real(err, PE2, 2.0 * PE1, more="linearity in the energy factors", thr=1.0e-12, rel=.true.)
  call collect_error(error, err)

  ! The change for a total of 5 m equals that for 2 m plus the increment from 2 m to 5 m (Kddt_h0 = 2 m)
  call pe_of(col, 5.0, PEtot)
  call pe_of(col, 2.0, PE1)
  call pe_of(col, 3.0, PE2, Kddt_h0=2.0)
  call check_real(err, PE1 + PE2, PEtot, more="incremental additivity", thr=1.0e-12, rel=.true.)
  call collect_error(error, err)
end subroutine test_pe_chg_scaling

!> The derivative outputs agree with centred finite differences of PE_chg, dPEc_dKd_0 is the derivative at 0
!! and also the small-Kddt_h slope, dPE_max is the large-Kddt_h limit, and the derivative is positive for a
!! stable column.
subroutine test_pe_chg_derivatives(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(two_layer_type) :: col ! The two-layer column
  real :: PE, PEp, PEm, PEs, dPEc_dKd, dPEc_dKd_0, dPE_max, dPEc_at_0 ! PE changes [J m-2] and derivatives [J m-3]
  real :: K, dK ! A diffusivity increment and a finite-difference step [m]
  integer :: n
  real, parameter :: Ks(3) = [0.0, 1.0, 7.0] ! Values of Kddt_h to test at [m]

  col = make_two_layer(10.0, 30.0, 18.0, 12.0, 35.0, 34.7)
  do n=1,3
    K = Ks(n)
    dK = 1.0e-3 ! Small relative to the scale of B/(h_a+h_b) = 7.5 m, so the centred difference has an error of
                ! about (dK/7.5)^2 ~ 2e-8 of the derivative; the round-off error is about 1e-9 of it.
    call pe_of(col, K, PE, dPEc_dKd=dPEc_dKd)
    if (n == 1) then
      call pe_of(col, dK, PEp)
      call pe_of(col, 0.0, PEm)
      call check_real(err, dPEc_dKd, (PEp - PEm) / dK, more="one-sided at Kddt_h=0", thr=1.0e-3, rel=.true.)
    else
      call pe_of(col, K+dK, PEp) ; call pe_of(col, K-dK, PEm)
      call check_real(err, dPEc_dKd, (PEp - PEm) / (2.0*dK), more="Kddt_h="//trim(real_str(K)), thr=1.0e-6, rel=.true.)
    endif
    call collect_error(error, err)
    call check(err, dPEc_dKd > 0.0, more="derivative positive for a stable column")
    call collect_error(error, err)
  enddo

  call pe_of(col, 0.0, PE, dPEc_dKd=dPEc_at_0, dPEc_dKd_0=dPEc_dKd_0, dPE_max=dPE_max)
  call check_real(err, dPEc_dKd_0, dPEc_at_0, more="dPEc_dKd_0 = dPEc_dKd(0)", thr=1.0e-14, rel=.true.)
  call collect_error(error, err)
  call pe_of(col, 1.0e-8, PEs)
  call check_real(err, dPEc_dKd_0, PEs / 1.0e-8, more="slope at small Kddt_h", thr=1.0e-6, rel=.true.)
  call collect_error(error, err)
  call pe_of(col, 1.0e12, PEs)
  call check_real(err, dPE_max, PEs, more="dPE_max at huge Kddt_h", thr=1.0e-9, rel=.true.)
  call collect_error(error, err)
  ! The derivative also holds with a nonzero previous diffusivity
  call pe_of(col, 2.0, PE, Kddt_h0=3.0, dPEc_dKd=dPEc_dKd)
  call pe_of(col, 2.0+1.0e-3, PEp, Kddt_h0=3.0) ; call pe_of(col, 2.0-1.0e-3, PEm, Kddt_h0=3.0)
  call check_real(err, dPEc_dKd, (PEp - PEm) / 2.0e-3, more="with Kddt_h0=3", thr=1.0e-6, rel=.true.)
  call collect_error(error, err)
end subroutine test_pe_chg_derivatives

!> When mixing would lower the column height (ColHt_chg < 0) the energy radiated as gravity waves,
!! pres_Z |ColHt_chg|, is added to PE_chg and reported in PE_ColHt_cor, but a rising column adds nothing.
subroutine test_pe_chg_colht(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(two_layer_type) :: col ! The two-layer column
  real :: PE0, PE1, cor ! Potential energy changes without and with the correction, and the correction [J m-2]
  real :: dT_c ! The core temperature term [degC m2]
  real :: ColHt_chg ! The change in the column height [m]
  real :: K, B ! The diffusivity increment times the time step over the thickness [m], and h_a h_b [m2]
  real :: pres ! An interface pressure [Pa]

  pres = 2.0e5
  K = 3.0
  col = make_two_layer(10.0, 30.0, 18.0, 12.0, 35.0, 35.0)
  B = col%h_a * col%h_b
  ! With a linear equation of state the height change from mixing vanishes in the Boussinesq column
  call pe_of(col, K, PE0, pres_Z=pres, PE_ColHt_cor=cor)
  call check_real(err, cor, 0.0, more="no height change, linear EOS", thr=1.0e-6)
  call collect_error(error, err)

  ! Make the lower layer's height factor 0.3x as large: ColHt_core = (h_b hT_a - 0.3 h_a hT_b) dT_c, which
  ! is negative for dT_c < 0 because h_b hT_a = h_a hT_b.  Then ColHt_chg = ColHt_core K/(B (B + K (h_a+h_b))).
  dT_c = B * (col%T_b - col%T_a) ! the a/b layer temperature contrast times h_a h_b, with S terms zero
  ColHt_chg = (col%h_b * col%hT_a * dT_c - col%h_a * (0.3*col%hT_b) * dT_c) * K / (B * (B + K * (col%h_a + col%h_b)))
  call check(err, ColHt_chg < 0.0, more="test setup: the column height should fall")
  call collect_error(error, err)
  call pe_of(col, K, PE0, pres_Z=0.0, hT_b_in=0.3*col%hT_b)
  call pe_of(col, K, PE1, pres_Z=pres, hT_b_in=0.3*col%hT_b, PE_ColHt_cor=cor)
  call check_real(err, cor, -pres * ColHt_chg, more="PE_ColHt_cor", thr=1.0e-10, rel=.true.)
  call collect_error(error, err)
  call check_real(err, PE1 - PE0, cor, more="PE_chg shifted by the correction", thr=1.0e-9, rel=.true.)
  call collect_error(error, err)

  ! With a lower layer height factor 3x as large the column height rises, which gives no correction
  call pe_of(col, K, PE0, pres_Z=0.0, hT_b_in=3.0*col%hT_b)
  call pe_of(col, K, PE1, pres_Z=pres, hT_b_in=3.0*col%hT_b, PE_ColHt_cor=cor)
  call check_real(err, cor, 0.0, more="rising column: no correction", thr=1.0e-14)
  call collect_error(error, err)
  call check_real(err, PE1, PE0, more="rising column: PE_chg unchanged", thr=1.0e-14)
  call collect_error(error, err)
end subroutine test_pe_chg_colht

!> find_Kd_from_PE_chg returns the full allowed increase dKd_max when enough energy is available, and otherwise
!! the diffusivity for which find_PE_chg returns exactly the available energy.
subroutine test_kd_from_pe(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(two_layer_type) :: col ! The two-layer column
  real :: Kd_add, PE_chg, dPE_max, frac, PE_full, PE_check, PE_dmax ! The new diffusivity [m2 s-1], energy changes
                                                                    ! [J m-2] and the energy fraction [nondim]
  real :: Kd_prev, dKd_max, dt_h ! The previous and maximum added diffusivities [m2 s-1] and the time step over
                                 ! the layer thickness [s m-1]
  integer :: n

  col = make_two_layer(10.0, 30.0, 18.0, 12.0, 35.0, 34.7)
  Kd_prev = 0.02 ; dKd_max = 0.5 ; dt_h = 40.0 ! so Kddt_h0 = 0.8 m and the maximum increment is 20 m

  ! The energy needed for the maximum permitted increment
  call pe_of(col, dKd_max * dt_h, PE_full, Kddt_h0=Kd_prev * dt_h)

  ! Plenty of energy
  call find_Kd_from_PE_chg(Kd_prev, dKd_max, dt_h, 10.0*PE_full, col%h_a, col%h_b, col%h_a*col%T_a, col%h_a*col%S_a, &
                           col%h_b*col%T_b, col%h_b*col%S_b, col%cT_a, col%cS_a, col%cT_b, col%cS_b, 0.0, &
                           col%hT_a, col%hS_a, col%hT_b, col%hS_b, Kd_add, PE_chg, dPE_max=dPE_max, &
                           frac_dKd_max_PE=frac)
  call check_real(err, Kd_add, dKd_max, more="ample energy: Kd_add", thr=1.0e-14, rel=.true.)
  call collect_error(error, err)
  call check_real(err, PE_chg, PE_full, more="ample energy: PE_chg", thr=1.0e-12, rel=.true.)
  call collect_error(error, err)
  call check_real(err, frac, 1.0, more="ample energy: frac", thr=1.0e-14)
  call collect_error(error, err)
  ! The limit for infinite diffusivity is the same as that of find_PE_chg for an increment from Kd_prev
  call pe_of(col, 1.0e12, PE_check, Kddt_h0=Kd_prev * dt_h, dPE_max=PE_dmax)
  call check_real(err, dPE_max, PE_dmax, more="dPE_max", thr=1.0e-12, rel=.true.)
  call collect_error(error, err)

  ! Limited energy: a fraction of that needed
  do n=1,3
    call find_Kd_from_PE_chg(Kd_prev, dKd_max, dt_h, 0.25 * real(n) * PE_full, col%h_a, col%h_b, col%h_a*col%T_a, &
                             col%h_a*col%S_a, col%h_b*col%T_b, col%h_b*col%S_b, col%cT_a, col%cS_a, col%cT_b, &
                             col%cS_b, 0.0, col%hT_a, col%hS_a, col%hT_b, col%hS_b, Kd_add, PE_chg, &
                             frac_dKd_max_PE=frac)
    call check_real(err, PE_chg, 0.25 * real(n) * PE_full, more="limited energy: PE_chg", thr=1.0e-12, rel=.true.)
    call collect_error(error, err)
    call check(err, (Kd_add > 0.0) .and. (Kd_add < dKd_max), more="limited energy: Kd_add below dKd_max")
    call collect_error(error, err)
    call pe_of(col, Kd_add * dt_h, PE_check, Kddt_h0=Kd_prev * dt_h)
    call check_real(err, PE_check, PE_chg, more="find_PE_chg at Kd_add reproduces the energy", thr=1.0e-9, rel=.true.)
    call collect_error(error, err)
    call check_real(err, frac, 0.25 * real(n), more="limited energy: fraction supplied", thr=1.0e-9, rel=.true.)
    call collect_error(error, err)
  enddo

  ! An unstable column releases energy, so the maximum increment is always used
  col = make_two_layer(10.0, 30.0, 10.0, 18.0, 35.0, 35.0)
  call find_Kd_from_PE_chg(Kd_prev, dKd_max, dt_h, 1.0, col%h_a, col%h_b, col%h_a*col%T_a, col%h_a*col%S_a, &
                           col%h_b*col%T_b, col%h_b*col%S_b, col%cT_a, col%cS_a, col%cT_b, col%cS_b, 0.0, &
                           col%hT_a, col%hS_a, col%hT_b, col%hS_b, Kd_add, PE_chg)
  call check_real(err, Kd_add, dKd_max, more="unstable: Kd_add", thr=1.0e-14, rel=.true.)
  call collect_error(error, err)
  call check(err, PE_chg < 0.0, more="unstable: energy is released")
  call collect_error(error, err)
end subroutine test_kd_from_pe

! ----------------------------------------------------------------------------------------------------
! exp_decay_TKE_adjust
! ----------------------------------------------------------------------------------------------------

!> With h_a = h_b = h and k = h/L, the adjustment factor is (k/2)^2 / sinh^2(k/2), which is the
!! ratio of the averaged-over-decay-profile TKE to the energy, it is 1 as k -> 0, it is at least 1e-30, it
!! grows with the boundary-side thickness and shrinks with the opposite-side thickness.
subroutine test_exp_decay_adjust(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real :: f, f_prev ! The adjustment factor and its previous value [nondim]
  integer :: n

  ! Equal layers with k = 1, 4 and 0.5
  f = exp_decay_TKE_adjust(2.0, 2.0, 0.5) ! k = 1
  call check_real(err, f, (0.5 / sinh(0.5))**2, more="k=1", thr=1.0e-12, rel=.true.)
  call collect_error(error, err)
  f = exp_decay_TKE_adjust(8.0, 8.0, 0.5) ! k = 4
  call check_real(err, f, (2.0 / sinh(2.0))**2, more="k=4", thr=1.0e-12, rel=.true.)
  call collect_error(error, err)
  f = exp_decay_TKE_adjust(0.5, 0.5, 1.0) ! k = 0.5
  call check_real(err, f, (0.25 / sinh(0.25))**2, more="k=0.5", thr=1.0e-12, rel=.true.)
  call collect_error(error, err)

  ! No decay: the factor is 1
  f = exp_decay_TKE_adjust(3.0, 7.0, 0.0)
  call check_real(err, f, 1.0, more="Idecay=0", thr=1.0e-14)
  call collect_error(error, err)
  ! The factor is invariant to the sign of Idecay (it uses the absolute values)
  call check_real(err, exp_decay_TKE_adjust(3.0, 7.0, -0.3), exp_decay_TKE_adjust(3.0, 7.0, 0.3), &
                  more="sign of Idecay", thr=1.0e-14, rel=.true.)
  call collect_error(error, err)
  ! Very thick layer on the far side: floored at 1e-30
  f = exp_decay_TKE_adjust(1.0, 1.0e4, 1.0)
  call check_real(err, f, 1.0e-30, more="floor", thr=1.0e-40)
  call collect_error(error, err)

  ! Monotonic: increasing in hb, decreasing in ha
  f_prev = 0.0
  do n=0,8
    f = exp_decay_TKE_adjust(0.1 * 2.0**n, 1.0, 1.0)
    call check(err, f > f_prev, more="increasing with hb, n="//digit(n))
    call collect_error(error, err)
    f_prev = f
  enddo
  f_prev = huge(1.0)
  do n=0,8
    f = exp_decay_TKE_adjust(1.0, 0.1 * 2.0**n, 1.0)
    call check(err, f < f_prev, more="decreasing with ha, n="//digit(n))
    call collect_error(error, err)
    f_prev = f
  enddo
  ! For ha >> 1/Idecay the factor is about 0.5 (kb+ka) ka exp(-ka)
  f = exp_decay_TKE_adjust(5.0, 40.0, 1.0)
  call check_real(err, f, 0.5 * (45.0) * 40.0 * exp(-40.0), more="large ha asymptote", thr=1.0e-6, rel=.true.)
  call collect_error(error, err)
end subroutine test_exp_decay_adjust

!> The function switches between series expansions and the full expression near 2.2e-4 of either
!! decay thickness.  The values on both sides of each switch should agree.
subroutine test_exp_decay_continuity(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real :: f_lo, f_hi ! The factor just below and just above a switch [nondim]
  real, parameter :: k_sw = 2.2e-4 ! The location of the switches in k = h/L [nondim]
  real, parameter :: d = 1.0e-9 ! The offset from the switch [nondim]

  ! Across khb = k_sw with kha fixed (both above and below its own switch)
  f_lo = exp_decay_TKE_adjust(k_sw*(1.0-d), 0.5, 1.0) ; f_hi = exp_decay_TKE_adjust(k_sw*(1.0+d), 0.5, 1.0)
  ! The series are accurate to about 1e-8 relative here, limited by cancellation in exp(-k) - (1 - k).
  call check_real(err, f_lo, f_hi, more="across khb=2.2e-4, kha=0.5", thr=1.0e-6, rel=.true.)
  call collect_error(error, err)
  f_lo = exp_decay_TKE_adjust(k_sw*(1.0-d), 1.0e-5, 1.0) ; f_hi = exp_decay_TKE_adjust(k_sw*(1.0+d), 1.0e-5, 1.0)
  call check_real(err, f_lo, f_hi, more="across khb=2.2e-4, kha=1e-5", thr=1.0e-6, rel=.true.)
  call collect_error(error, err)
  ! Across kha = k_sw with khb fixed
  f_lo = exp_decay_TKE_adjust(0.5, k_sw*(1.0-d), 1.0) ; f_hi = exp_decay_TKE_adjust(0.5, k_sw*(1.0+d), 1.0)
  call check_real(err, f_lo, f_hi, more="across kha=2.2e-4, khb=0.5", thr=1.0e-6, rel=.true.)
  call collect_error(error, err)
  f_lo = exp_decay_TKE_adjust(1.0e-5, k_sw*(1.0-d), 1.0) ; f_hi = exp_decay_TKE_adjust(1.0e-5, k_sw*(1.0+d), 1.0)
  call check_real(err, f_lo, f_hi, more="across kha=2.2e-4, khb=1e-5", thr=1.0e-6, rel=.true.)
  call collect_error(error, err)
  ! Across the overflow guard at kha = 77.0739 the factor is already about 1e-30 on both sides
  f_lo = exp_decay_TKE_adjust(1.0, 77.07, 1.0) ; f_hi = exp_decay_TKE_adjust(1.0, 77.08, 1.0)
  call check_real(err, f_lo, 1.0e-30, more="below the guard: near the floor", thr=1.0e-30)
  call collect_error(error, err)
  call check_real(err, f_hi, 1.0e-30, more="above the guard: the floor", thr=1.0e-40)
  call collect_error(error, err)
end subroutine test_exp_decay_continuity

! ----------------------------------------------------------------------------------------------------
! ePBL_column
! ----------------------------------------------------------------------------------------------------


!> Run ePBL_column on a 20-layer, 100 m deep column of 5 m layers with a surface temperature of 20 degC
!! decreasing by dTdz per layer, uniform salinity, and a linear equation of state, with no velocity shear.
subroutine run_column(CS, ustar, Bflux, TKE_conv, dTdk, res)
  type(energetic_PBL_CS), intent(in) :: CS !< The ePBL control structure
  real, intent(in) :: ustar    !< The friction velocity [m s-1]
  real, intent(in) :: Bflux    !< The surface buoyancy flux, negative for destabilizing [m2 s-3]
  real, intent(in) :: TKE_conv !< The TKE forcing of the top layer, the energy released by mixing the surface
                               !! cooling over it [J m-2]
  real, intent(in) :: dTdk     !< The temperature decrease per layer [degC]
  type(column_result_type), intent(out) :: res !< The solution

  integer, parameter :: nz = 20 ! The number of layers
  type(verticalGrid_type) :: GV ! The vertical grid, filled with just what the column solver uses
  type(unit_scale_type), pointer :: US !  Unit scaling, all 1
  type(ocean_grid_type) :: G ! A grid, which is only passed through (and used with Langmuir turbulence)
  type(wave_parameters_CS), pointer :: Waves => NULL() ! No wave information
  real, dimension(nz) :: h, dz, u, v, T0, S0, dSV_dT, dSV_dS, TKE_forcing ! Column state in MKS units
  real, dimension(nz+1) :: SpV_dt ! Specific volume over the time step [m3 kg-1 s-1]
  real, parameter :: dt = 3600.0 ! The time step [s]
  real, parameter :: absf = 1.0e-4 ! The Coriolis parameter [s-1]
  real :: MLD_io ! The mixed layer depth guess and result [m]
  integer :: k

  US => NULL() ; call unit_no_scaling_init(US)
  GV%ke = nz ; GV%Boussinesq = .true. ; GV%Rho0 = Rho0
  GV%H_to_RZ = Rho0 ; GV%g_Earth_Z_T2 = g_Earth ; GV%H_to_Z = 1.0 ; GV%Z_to_H = 1.0
  GV%H_subroundoff = 1.0e-20 ; GV%dZ_subroundoff = 1.0e-20

  do k=1,nz
    h(k) = 5.0 ; dz(k) = 5.0 ; u(k) = 0.0 ; v(k) = 0.0
    T0(k) = 20.0 - dTdk * real(k-1) ; S0(k) = 35.0
    dSV_dT(k) = alpha_T / Rho0 ; dSV_dS(k) = -beta_S / Rho0
    TKE_forcing(k) = 0.0
  enddo
  TKE_forcing(1) = TKE_conv
  do k=1,nz+1 ; SpV_dt(k) = 1.0 / (dt * Rho0) ; enddo

  MLD_io = -1.0
  res%eCD%dTKE_wind = 0.0
  call ePBL_column(h, dz, u, v, T0, S0, dSV_dT, dSV_dS, SpV_dt, TKE_forcing, Bflux, absf, ustar, ustar, &
                   dt * Rho0 * ustar**3, dt, MLD_io, res%Kd, res%mixvel, res%mixlen, GV, US, CS, res%eCD, &
                   Waves, G, 1, 1)
  res%MLD = MLD_io
end subroutine run_column

!> Without wind stress or buoyancy forcing there is no energy to drive mixing, so the diffusivity vanishes.
subroutine test_column_unforced(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(energetic_PBL_CS) :: CS ! The control structure
  type(column_result_type) :: res ! The column solution
  integer :: k, nbad

  call set_default_CS(CS)
  call run_column(CS, 1.0e-6, 0.0, 0.0, 0.1, res)
  ! mstar u*^3 with u* = 1e-6 gives 1.2e-18 W m-2 times Rho0, which is far below anything that matters.
  nbad = 0
  do k=1,21
    if (.not.(ieee_is_finite(res%Kd(k)) .and. (res%Kd(k) >= 0.0) .and. (res%Kd(k) < 1.0e-9))) nbad = nbad + 1
  enddo
  call check(err, nbad, 0, more="number of interfaces with non-negligible or invalid diffusivity")
  call collect_error(error, err)

  ! Exactly zero forcing in a stratified column mixes nothing
  CS%ustar_min = 0.0
  call run_column(CS, 0.0, 0.0, 0.0, 0.1, res)
  call check_real_array(err, res%Kd, spread(0.0, 1, 21), more="zero ustar: Kd", thr=1.0e-30)
  call collect_error(error, err)
  ! The top and bottom interfaces never mix
  call check_real(err, res%Kd(1), 0.0, more="surface interface", thr=1.0e-30)
  call collect_error(error, err)
  call check_real(err, res%Kd(21), 0.0, more="bottom interface", thr=1.0e-30)
  call collect_error(error, err)
end subroutine test_column_unforced

!> Wind-driven mixing in a stratified column has finite non-negative diffusivities that vanish at the boundaries,
!! uses no more than the available energy, and the boundary layer deepens with u*.
subroutine test_column_wind(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(energetic_PBL_CS) :: CS ! The control structure
  type(column_result_type) :: res(4) ! The column solutions for increasing u*
  real, parameter :: ustars(4) = [0.003, 0.006, 0.012, 0.024] ! Friction velocities [m s-1]
  integer :: n, k, nbad
  real :: avail ! The energy per unit time available from the wind [W m-2]

  call set_default_CS(CS)
  do n=1,4
    call run_column(CS, ustars(n), 0.0, 0.0, 0.1, res(n))
    nbad = 0
    do k=1,21
      if (.not.(ieee_is_finite(res(n)%Kd(k)) .and. (res(n)%Kd(k) >= 0.0))) nbad = nbad + 1
    enddo
    call check(err, nbad, 0, more="invalid diffusivities, ustar="//trim(real_str(ustars(n))))
    call collect_error(error, err)
    call check_real(err, res(n)%Kd(1), 0.0, more="surface interface Kd, ustar="//trim(real_str(ustars(n))), &
                    thr=1.0e-30)
    call collect_error(error, err)
    call check_real(err, res(n)%Kd(21), 0.0, more="bottom interface Kd, ustar="//trim(real_str(ustars(n))), &
                    thr=1.0e-30)
    call collect_error(error, err)
    call check(err, (res(n)%MLD >= 5.0) .and. (res(n)%MLD <= 100.0 + 1.0e-9), &
               more="boundary layer depth within the water column, ustar="//trim(real_str(ustars(n))))
    call collect_error(error, err)
    call check(err, res(n)%Kd(2) > 0.0, more="the first interior interface is mixed, ustar="//trim(real_str(ustars(n))))
    call collect_error(error, err)
    ! The energy used for mixing (-dTKE_mixing, in W m-2) cannot exceed the wind energy, mstar Rho0 u*^3.
    avail = res(n)%eCD%dTKE_wind
    call check(err, -res(n)%eCD%dTKE_mixing <= avail * (1.0 + 1.0e-9), &
               more="energy used does not exceed the energy supplied, ustar="//trim(real_str(ustars(n))))
    call collect_error(error, err)
    call check_real(err, avail, 1.2 * Rho0 * ustars(n)**3, more="wind energy is mstar rho0 u*^3", &
                    thr=1.0e-9, rel=.true.)
    call collect_error(error, err)
  enddo
  do n=2,4
    call check(err, res(n)%MLD >= res(n-1)%MLD, &
               more="boundary layer does not get shallower for stronger wind, ustar="//trim(real_str(ustars(n))))
    call collect_error(error, err)
  enddo
  call check(err, res(4)%MLD > res(1)%MLD, more="boundary layer is deeper for 8x stronger wind")
  call collect_error(error, err)
  ! The diffusivity at the first interior interface increases with u* too
  call check(err, res(4)%Kd(2) > res(1)%Kd(2), more="Kd increases with u*")
  call collect_error(error, err)
end subroutine test_column_wind

!> Surface cooling releases potential energy, which with the same wind drives deeper mixing.
subroutine test_column_cooling(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(energetic_PBL_CS) :: CS ! The control structure
  type(column_result_type) :: calm, cool, cooler ! The solutions with no cooling and with two cooling rates
  real :: Q_heat ! The surface heat loss [W m-2]
  real :: Bflux, E ! The buoyancy flux [m2 s-3] and the energy released over the time step in the first layer [J m-2]
  integer :: k, nbad

  call set_default_CS(CS)
  ! A heat loss Q gives a destabilizing buoyancy flux g alpha Q/(rho cp) and, over a step of 3600 s, a convective
  ! energy release of about rho0 |B| dt h_1/2 in the top 5 m layer.
  Q_heat = 200.0 ; Bflux = -g_Earth * alpha_T * Q_heat / 4.0e6
  E = Rho0 * abs(Bflux) * 3600.0 * 2.5
  call run_column(CS, 0.006, 0.0, 0.0, 0.1, calm)
  call run_column(CS, 0.006, Bflux, E, 0.1, cool)
  call run_column(CS, 0.006, 4.0 * Bflux, 4.0 * E, 0.1, cooler)

  call check(err, cool%MLD > calm%MLD, more="cooling deepens the boundary layer")
  call collect_error(error, err)
  call check(err, cooler%MLD >= cool%MLD, more="more cooling does not make the boundary layer shallower")
  call collect_error(error, err)
  nbad = 0
  do k=1,21
    if (.not.(ieee_is_finite(cool%Kd(k)) .and. (cool%Kd(k) >= 0.0))) nbad = nbad + 1
    if (.not.(ieee_is_finite(cooler%Kd(k)) .and. (cooler%Kd(k) >= 0.0))) nbad = nbad + 1
  enddo
  call check(err, nbad, 0, more="invalid diffusivities with cooling")
  call collect_error(error, err)
  call check(err, sum(cool%Kd) > sum(calm%Kd), more="column-summed Kd is larger with cooling")
  call collect_error(error, err)
  ! The diagnosed energy used for mixing is bounded by the energy supplied by wind and convection
  call check(err, -cool%eCD%dTKE_mixing <= (cool%eCD%dTKE_wind + cool%eCD%dTKE_forcing) * (1.0 + 1.0e-9), &
             more="energy used does not exceed the energy supplied (wind plus convection)")
  call collect_error(error, err)
end subroutine test_column_cooling

!> The two potential energy formulations (EPBL_ORIGINAL_PE_CALC true or false) are algebraically equivalent
!! and give the same diffusivities and boundary layer depth, up to the tolerance of the iteration.
subroutine test_column_pe_forms(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(energetic_PBL_CS) :: CS_orig, CS_new ! The control structures for the two formulations
  type(column_result_type) :: r_orig, r_new ! The two solutions
  real :: Bflux, E ! The buoyancy flux [m2 s-3] and the convective energy release [J m-2]

  call set_default_CS(CS_orig) ; call set_default_CS(CS_new)
  CS_orig%orig_PE_calc = .true. ; CS_new%orig_PE_calc = .false.
  Bflux = -3.0e-8 ; E = Rho0 * abs(Bflux) * 3600.0 * 2.5
  call run_column(CS_orig, 0.008, Bflux, E, 0.1, r_orig)
  call run_column(CS_new, 0.008, Bflux, E, 0.1, r_new)
  ! The inner iterations on Kd stop when the step is 1e-9 of Kd, and the outer MLD iteration is
  ! deterministic, so the two forms agree to far better than 1e-6.
  call check_real_array(err, r_new%Kd, r_orig%Kd, more="Kd, new vs original PE calculation", thr=1.0e-6)
  call collect_error(error, err)
  call check_real(err, r_new%MLD, r_orig%MLD, more="MLD, new vs original PE calculation", thr=1.0e-6)
  call collect_error(error, err)
end subroutine test_column_pe_forms

!> A short text version of a real, for labels
function real_str(x) result(s)
  real, intent(in) :: x !< The number to write
  character(len=24) :: s !< The text, with trailing spaces
  write(s, '(ES12.4)') x
  s = adjustl(s)
end function real_str

end module MOM_energetic_PBL_tests
