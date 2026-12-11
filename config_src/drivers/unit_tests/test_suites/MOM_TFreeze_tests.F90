! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the seawater freezing point expressions in MOM_TFreeze and their use via calculate_TFreeze
!! in MOM_EOS.
!!
!! The linear expression is checked against exact values, the Millero (1978) expression against the
!! published check values and an independent evaluation of its terms, and the TEOS-10 expressions
!! against the Gibbs SeaWater (GSW) library and its documented polynomial fit accuracy.  Properties
!! that every form must satisfy (monotonicity, consistency of the scalar and array interfaces, and
!! leaving elements outside of the requested index range alone) are checked for all four forms, and the
!! dimensional rescaling and the salinity and temperature conversions in calculate_TFreeze are checked
!! with the options that EOS_set_test_options provides.
module MOM_TFreeze_tests

use MOM_EOS, only : EOS_type, EOS_manual_init, EOS_set_test_options, calculate_TFreeze
use MOM_EOS, only : TFREEZE_LINEAR, TFREEZE_MILLERO, TFREEZE_TEOS10, TFREEZE_TEOSPOLY
use MOM_TFreeze, only : calculate_TFreeze_linear, calculate_TFreeze_Millero
use MOM_TFreeze, only : calculate_TFreeze_teos10, calculate_TFreeze_TEOS_poly
use gsw_mod_toolbox, only : gsw_ct_freezing_exact, gsw_ct_freezing_poly, gsw_t_freezing_exact
use gsw_mod_toolbox, only : gsw_ct_from_t, gsw_pt_from_t, gsw_sr_from_sp, gsw_sp_from_sr, gsw_ct_from_pt
use testdrive, only : check, error_type, new_unittest, unittest_type
use MOM_testdrive_utils, only : check_real, check_real_array, collect_error

implicit none ; private

public :: collect_tests

integer, parameter :: nS = 8 !< The number of salinities in the test grid [nondim]
integer, parameter :: nP = 6 !< The number of pressures in the test grid [nondim]
integer, parameter :: nG = nS*nP !< The number of points in the test grid [nondim]
!> The salinities of the test grid, which span the range of open-ocean and sea-ice-affected seawater [ppt]
real, parameter :: S_vals(nS) = (/ 0.0, 2.5, 10.0, 20.0, 30.0, 35.0, 38.0, 40.0 /)
!> The pressures of the test grid, which span the sea surface to 10000 dbar [Pa]
real, parameter :: p_vals(nP) = (/ 0.0, 1.0e6, 5.0e6, 2.0e7, 5.0e7, 1.0e8 /)

real, parameter :: lin_T0 = 0.0125  !< The freezing point at S=0 and p=0 used for the linear expression [degC]
real, parameter :: lin_dS = -0.0575 !< The salinity derivative used for the linear expression [degC ppt-1]
real, parameter :: lin_dp = -7.5e-8 !< The pressure derivative used for the linear expression [degC Pa-1]
real, parameter :: sentinel = -777.0 !< A value that marks elements that must not be modified [degC]

!> The names of the freezing point expressions, in the order of form_ids
character(len=10), parameter :: form_names(4) = (/ "LINEAR    ", "MILLERO_78", "TEOS10    ", "TEOS_POLY " /)

contains

!> Collect the freezing point tests.
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("linear: exact values from the coefficients", test_linear_exact), &
    new_unittest("linear: increments are exactly the coefficients", test_linear_increments), &
    new_unittest("Millero: published check values", test_millero_published), &
    new_unittest("Millero: independent evaluation of the terms and the pressure term", test_millero_terms), &
    new_unittest("Millero: potential temperature pressure term against GSW", test_millero_potential_vs_gsw), &
    new_unittest("TEOS10: agrees with GSW conservative temperature freezing point", test_teos10_vs_gsw), &
    new_unittest("TEOS10: negative salinity is skipped as a missing value", test_teos10_missing), &
    new_unittest("TEOS_POLY: agrees with the GSW polynomial", test_poly_vs_gsw_poly), &
    new_unittest("TEOS_POLY: within the documented fit error of TEOS10", test_poly_fit_accuracy), &
    new_unittest("all forms: freezing point at S=0 and p=0", test_zero_point), &
    new_unittest("all forms: freezing point decreases with salinity and pressure", test_monotonic), &
    new_unittest("all forms: scalar and array interfaces agree and respect the index range", test_interfaces), &
    new_unittest("calculate_TFreeze: scalar, 1-d and array interfaces agree with the forms", test_eos_interfaces), &
    new_unittest("calculate_TFreeze: elements outside the index range are not modified", test_eos_range), &
    new_unittest("calculate_TFreeze: dimensional rescaling", test_eos_rescaling), &
    new_unittest("calculate_TFreeze: conservative temperature and absolute salinity", test_eos_conT_absS), &
    new_unittest("calculate_TFreeze: salinity and temperature conversion flags", test_eos_conversion_flags) ]
end subroutine collect_tests

!> Fill the salinities and pressures of the test grid, with salinity varying fastest.
subroutine fill_grid(S, p)
  real, intent(out) :: S(nG) !< Salinities [ppt]
  real, intent(out) :: p(nG) !< Pressures [Pa]

  integer :: i, k ! Indices of the salinity and pressure
  do k=1,nP ; do i=1,nS
    S(i + (k-1)*nS) = S_vals(i)
    p(i + (k-1)*nS) = p_vals(k)
  enddo ; enddo
end subroutine fill_grid

!> Return the label for a check at a given point.
function pt_label(name, what, S, p) result(label)
  character(len=*), intent(in) :: name !< The name of the freezing point expression
  character(len=*), intent(in) :: what !< The quantity being checked
  real,             intent(in) :: S    !< Salinity [ppt]
  real,             intent(in) :: p    !< Pressure [Pa]
  character(len=:), allocatable :: label !< The label

  character(len=120) :: buf ! A buffer for the formatted label
  write(buf, '(a," ",a," at S=",f7.3,", p=",es10.3)') trim(name), what, S, p
  label = trim(buf)
end function pt_label

!> Calculate the freezing point of one of the four forms for a range of an array.
subroutine tf_array(form, S, p, T, start, npts)
  integer,            intent(in)    :: form  !< The enumerated form of the freezing point expression
  real, dimension(:), intent(in)    :: S     !< Salinity [ppt]
  real, dimension(:), intent(in)    :: p     !< Pressure [Pa]
  real, dimension(:), intent(inout) :: T     !< The freezing point [degC]
  integer,            intent(in)    :: start !< The first index to work on
  integer,            intent(in)    :: npts  !< The number of values to calculate

  select case (form)
    case (TFREEZE_LINEAR) ; call calculate_TFreeze_linear(S, p, T, start, npts, lin_T0, lin_dS, lin_dp)
    case (TFREEZE_MILLERO) ; call calculate_TFreeze_Millero(S, p, T, start, npts)
    case (TFREEZE_TEOS10) ; call calculate_TFreeze_teos10(S, p, T, start, npts)
    case (TFREEZE_TEOSPOLY) ; call calculate_TFreeze_TEOS_poly(S, p, T, start, npts)
  end select
end subroutine tf_array

!> Calculate the freezing point of one of the four forms for scalar arguments.
real function tf_scalar(form, S, p)
  integer, intent(in) :: form !< The enumerated form of the freezing point expression
  real,    intent(in) :: S    !< Salinity [ppt]
  real,    intent(in) :: p    !< Pressure [Pa]

  select case (form)
    case (TFREEZE_LINEAR) ; call calculate_TFreeze_linear(S, p, tf_scalar, lin_T0, lin_dS, lin_dp)
    case (TFREEZE_MILLERO) ; call calculate_TFreeze_Millero(S, p, tf_scalar)
    case (TFREEZE_TEOS10) ; call calculate_TFreeze_teos10(S, p, tf_scalar)
    case (TFREEZE_TEOSPOLY) ; call calculate_TFreeze_TEOS_poly(S, p, tf_scalar)
  end select
end function tf_scalar

!> Return the enumerated form of the freezing point expression with index n.
integer function form_id(n)
  integer, intent(in) :: n !< The index of the expression in form_names

  select case (n)
    case (1) ; form_id = TFREEZE_LINEAR
    case (2) ; form_id = TFREEZE_MILLERO
    case (3) ; form_id = TFREEZE_TEOS10
    case default ; form_id = TFREEZE_TEOSPOLY
  end select
end function form_id

!> Set up an equation of state structure with the given freezing point form.
subroutine init_EOS(EOS, form)
  type(EOS_type), intent(inout) :: EOS  !< The equation of state structure to set up
  integer,        intent(in)    :: form !< The enumerated form of the freezing point expression

  call EOS_manual_init(EOS, form_of_TFreeze=form, TFr_S0_P0=lin_T0, dTFr_dS=lin_dS, dTFr_dp=lin_dp)
end subroutine init_EOS

!> The linear expression gives exactly TFr_S0_P0 + dTFr_dS*S + dTFr_dp*p.
subroutine test_linear_exact(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  type(error_type), allocatable :: err ! The result of a single check
  real :: S(nG), p(nG) ! The salinity [ppt] and pressure [Pa] of the grid
  real :: T(nG)        ! The freezing point [degC]
  real :: Ts           ! The scalar freezing point [degC]
  ! The coefficients are exactly representable in decimal to a few ulp, so the sum of the three terms
  ! (each of magnitude up to ~10 degC) is exact to a few ulp of 10 degC.
  real, parameter :: tol = 8.0 * 10.0 * epsilon(1.0)
  integer :: n

  call fill_grid(S, p)
  call calculate_TFreeze_linear(S, p, T, 1, nG, lin_T0, lin_dS, lin_dp)
  do n=1,nG
    call check_real(err, T(n), lin_T0 + (lin_dS*S(n) + lin_dp*p(n)), thr=tol, &
                    more=pt_label("LINEAR", "array", S(n), p(n)))
    call collect_error(error, err)
  enddo

  ! A hand-evaluated value: 0.0125 - 0.0575*30 - 7.5e-8*2e7 = 0.0125 - 1.725 - 1.5
  call calculate_TFreeze_linear(30.0, 2.0e7, Ts, lin_T0, lin_dS, lin_dp)
  call check_real(err, Ts, -3.2125, thr=tol, more="LINEAR scalar at S=30, p=2e7")
  call collect_error(error, err)

  ! At S=0 and p=0 the result is the constant term.
  call calculate_TFreeze_linear(0.0, 0.0, Ts, lin_T0, lin_dS, lin_dp)
  call check_real(err, Ts, lin_T0, thr=0.0, more="LINEAR scalar at S=0, p=0")
  call collect_error(error, err)
end subroutine test_linear_exact

!> A change of salinity or pressure changes the linear expression by exactly the coefficient times the change.
subroutine test_linear_increments(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  type(error_type), allocatable :: err ! The result of a single check
  real :: T0, T1 ! Freezing points [degC]
  ! The differences of values of magnitude up to ~5 degC are exact to a few ulp of 5 degC.
  real, parameter :: tol = 8.0 * 5.0 * epsilon(1.0)
  integer :: i

  do i=1,nS-1
    call calculate_TFreeze_linear(S_vals(i), 1.0e7, T0, lin_T0, lin_dS, lin_dp)
    call calculate_TFreeze_linear(S_vals(i+1), 1.0e7, T1, lin_T0, lin_dS, lin_dp)
    call check_real(err, T1 - T0, lin_dS * (S_vals(i+1) - S_vals(i)), thr=tol, more="LINEAR salinity increment")
    call collect_error(error, err)
  enddo
  do i=1,nP-1
    call calculate_TFreeze_linear(20.0, p_vals(i), T0, lin_T0, lin_dS, lin_dp)
    call calculate_TFreeze_linear(20.0, p_vals(i+1), T1, lin_T0, lin_dS, lin_dp)
    call check_real(err, T1 - T0, lin_dp * (p_vals(i+1) - p_vals(i)), thr=tol, more="LINEAR pressure increment")
    call collect_error(error, err)
  enddo
end subroutine test_linear_increments

!> The Millero (1978) expression reproduces the published freezing point values.
!!
!! The values are from UNESCO (1983), "Algorithms for computation of fundamental properties of seawater"
!! (Fofonoff and Millard, UNESCO Tech. Pap. in Mar. Sci. 44), Eq. 29 and its check value: the freezing
!! temperature at S=40 and p=500 dbar is -2.588567 degC.  That formula has an in-situ pressure term of
!! -7.53e-8 Pa-1 whereas MOM_TFreeze uses -7.75e-8 Pa-1 to give a potential temperature, so the in-situ
!! check value is adjusted by (7.53 - 7.75)e-8 * p.  The freezing point at S=35 and p=0 is -1.922 degC.
subroutine test_millero_published(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  type(error_type), allocatable :: err ! The result of a single check
  real :: T ! The freezing point [degC]
  ! The published values are given to 1e-6 degC (the UNESCO value) and to 1e-3 degC (-1.922), and the
  ! UNESCO value was computed from the same coefficients, so the first has an uncertainty of 1e-5
  ! (it is ~5e-6 different from the sum of the terms evaluated here) and the second a rounding of 5e-4.
  real, parameter :: tol_unesco = 1.0e-5
  real, parameter :: tol_round3 = 5.0e-4

  call calculate_TFreeze_Millero(40.0, 5.0e6, T)
  call check_real(err, T, -2.588567 + (7.53e-8 - 7.75e-8)*5.0e6, thr=tol_unesco, &
                  more="MILLERO_78 at S=40, p=500 dbar (UNESCO check value, adjusted to potential temperature)")
  call collect_error(error, err)

  call calculate_TFreeze_Millero(35.0, 0.0, T)
  call check_real(err, T, -1.922, thr=tol_round3, more="MILLERO_78 at S=35, p=0 (published -1.922)")
  call collect_error(error, err)
end subroutine test_millero_published

!> The Millero expression equals its terms evaluated with powers instead of a Horner form, and its pressure
!! dependence is exactly linear.
subroutine test_millero_terms(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  type(error_type), allocatable :: err ! The result of a single check
  real :: S(nG), p(nG) ! The salinity [ppt] and pressure [Pa] of the grid
  real :: T(nG), T0(nG) ! The freezing point at the grid pressure and at p=0 [degC]
  real :: Ts ! The scalar freezing point [degC]
  real :: expected ! The expected freezing point [degC]
  ! The terms have magnitude up to ~10 degC, and the two evaluations differ in order of operations, so the
  ! difference is bounded by a few tens of ulp of 10 degC.
  real, parameter :: tol = 64.0 * 10.0 * epsilon(1.0)
  integer :: n

  call fill_grid(S, p)
  call calculate_TFreeze_Millero(S, p, T, 1, nG)
  call calculate_TFreeze_Millero(S, 0.0*p, T0, 1, nG)
  do n=1,nG
    expected = (-0.0575 * S(n) + 1.710523e-3 * S(n)**1.5) - 2.154996e-4 * S(n)**2 - 7.75e-8 * p(n)
    call check_real(err, T(n), expected, thr=tol, more=pt_label("MILLERO_78", "terms", S(n), p(n)))
    call collect_error(error, err)
    ! The change due to pressure is exactly the pressure coefficient times the pressure.
    call check_real(err, T(n) - T0(n), -7.75e-8 * p(n), thr=tol, &
                    more=pt_label("MILLERO_78", "pressure term", S(n), p(n)))
    call collect_error(error, err)
  enddo

  ! The sqrt(S) term is not evaluated for negative salinities, so they give a finite value: S*(cS1 + cS2*S).
  call calculate_TFreeze_Millero(-1.0, 0.0, Ts)
  call check_real(err, Ts, -1.0 * (-0.0575 - 2.154996e-4 * (-1.0)), thr=tol, more="MILLERO_78 at S=-1, p=0")
  call collect_error(error, err)
end subroutine test_millero_terms

!> The potential temperature pressure coefficient of the Millero expression is correct at 35 PSU and 500 dbar.
!!
!! The documentation of calculate_TFreeze_Millero states that the pressure coefficient is correct for potential
!! temperature at the freezing point at 35 PSU and 5e6 Pa.  Here the potential temperature at the freezing
!! point is found from the GSW library (the exact in-situ freezing temperature of seawater with the absolute
!! salinity of 35 PSU, converted to potential temperature).
subroutine test_millero_potential_vs_gsw(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  type(error_type), allocatable :: err ! The result of a single check
  real :: SA ! The absolute salinity of 35 PSU [g kg-1]
  real :: t_fr ! The in-situ freezing temperature [degC]
  real :: pt_fr ! The potential temperature at the freezing point [degC]
  real :: T ! The Millero freezing point [degC]
  ! The Millero (1978) fit and the TEOS-10 Gibbs function differ by up to a few mK, and the potential
  ! temperature differs from the in-situ temperature by ~0.07 degC at 500 dbar, so agreement within
  ! 3 mK confirms the potential temperature coefficient, whereas the in-situ coefficient 7.53e-8 would
  ! be 1.1 mK different and the omission of the correction altogether ~70 mK different.
  real, parameter :: tol = 3.0e-3

  SA = gsw_sr_from_sp(35.0)
  t_fr = gsw_t_freezing_exact(SA, 500.0, 0.0)
  pt_fr = gsw_pt_from_t(SA, t_fr, 500.0, 0.0)
  call calculate_TFreeze_Millero(35.0, 5.0e6, T)
  call check_real(err, T, pt_fr, thr=tol, more="MILLERO_78 against GSW potential temperature at S=35, p=500 dbar")
  call collect_error(error, err)
end subroutine test_millero_potential_vs_gsw

!> The TEOS10 expression is the conservative temperature of the exact GSW freezing point.
subroutine test_teos10_vs_gsw(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  type(error_type), allocatable :: err ! The result of a single check
  real :: S(nG), p(nG) ! The salinity [ppt] and pressure [Pa] of the grid
  real :: T(nG) ! The freezing point [degC]
  real :: Ts ! The scalar freezing point [degC]
  real :: t_fr ! The in-situ freezing temperature [degC]
  ! The routine and the direct GSW call evaluate the same function of the same arguments.
  real, parameter :: tol_same = 1.0e-13
  ! The exact GSW freezing point is the solution of an iterative (Newton-Raphson) problem that is converged
  ! to ~1e-12 K, and the conversion of the in-situ freezing temperature to conservative temperature adds
  ! a similar error.
  real, parameter :: tol_iter = 1.0e-9
  integer :: n

  call fill_grid(S, p)
  call calculate_TFreeze_teos10(S, p, T, 1, nG)
  do n=1,nG
    call check_real(err, T(n), gsw_ct_freezing_exact(S(n), p(n)*1.0e-4, 0.0), thr=tol_same, &
                    more=pt_label("TEOS10", "against gsw_ct_freezing_exact", S(n), p(n)))
    call collect_error(error, err)
    ! The result is a conservative temperature: converting the exact in-situ freezing temperature to
    ! conservative temperature gives the same value.
    t_fr = gsw_t_freezing_exact(S(n), p(n)*1.0e-4, 0.0)
    call check_real(err, T(n), gsw_ct_from_t(S(n), t_fr, p(n)*1.0e-4), thr=tol_iter, &
                    more=pt_label("TEOS10", "against gsw_ct_from_t of the in-situ freezing point", S(n), p(n)))
    call collect_error(error, err)
  enddo

  ! The scalar form with a hand-picked point: absolute salinity of 35 g kg-1 at 1000 dbar.
  call calculate_TFreeze_teos10(35.0, 1.0e7, Ts)
  call check_real(err, Ts, gsw_ct_freezing_exact(35.0, 1000.0, 0.0), thr=tol_same, &
                  more="TEOS10 scalar at S=35, p=1000 dbar")
  call collect_error(error, err)
end subroutine test_teos10_vs_gsw

!> A negative salinity (below -1e-10) is treated as a missing value and leaves the output unchanged.
subroutine test_teos10_missing(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  type(error_type), allocatable :: err ! The result of a single check
  real :: S(3), p(3), T(3) ! The salinity [ppt], pressure [Pa] and freezing point [degC]

  S = (/ 35.0, -1.0, 0.0 /) ; p = (/ 1.0e6, 1.0e6, 1.0e6 /) ; T = sentinel
  call calculate_TFreeze_teos10(S, p, T, 1, 3)
  call check_real(err, T(2), sentinel, thr=0.0, more="TEOS10 freezing point at S=-1 should be unchanged")
  call collect_error(error, err)
  call check_real(err, T(1), gsw_ct_freezing_exact(35.0, 100.0, 0.0), thr=1.0e-13, &
                  more="TEOS10 at S=35 beside a missing value")
  call collect_error(error, err)
  call check_real(err, T(3), gsw_ct_freezing_exact(0.0, 100.0, 0.0), thr=1.0e-13, &
                  more="TEOS10 at S=0 beside a missing value")
  call collect_error(error, err)
end subroutine test_teos10_missing

!> The TEOS_POLY expression is a rescaled and refactored version of the GSW polynomial.
subroutine test_poly_vs_gsw_poly(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  type(error_type), allocatable :: err ! The result of a single check
  real :: S(nG), p(nG) ! The salinity [ppt] and pressure [Pa] of the grid
  real :: T(nG) ! The freezing point [degC]
  ! The polynomials have the same coefficients (to within the rounding of the rescaled constants) but
  ! different groupings, with terms of magnitude up to ~10 degC, so they agree to a few hundred ulp.
  real, parameter :: tol = 500.0 * 10.0 * epsilon(1.0)
  integer :: n

  call fill_grid(S, p)
  call calculate_TFreeze_TEOS_poly(S, p, T, 1, nG)
  do n=1,nG
    call check_real(err, T(n), gsw_ct_freezing_poly(S(n), p(n)*1.0e-4, 0.0), thr=tol, &
                    more=pt_label("TEOS_POLY", "against gsw_ct_freezing_poly", S(n), p(n)))
    call collect_error(error, err)
  enddo
end subroutine test_poly_vs_gsw_poly

!> The polynomial fit differs from the exact TEOS-10 freezing point by no more than its documented error.
!!
!! The header of gsw_ct_freezing_poly states that the error of the fit ranges between -5e-4 K and 6e-4 K
!! when compared with the conservative temperature of the exact freezing temperature (McDougall et al.,
!! 2014, Ocean Sci. 10, and the TEOS-10 GSW manual).  At the greatest pressure of the grid (10000 dbar),
!! the fit is observed to differ from the exact value by up to -5.9e-4 K (at S=2.5), slightly outside the
!! documented range, so there only a looser bound of 1e-3 K is checked.
subroutine test_poly_fit_accuracy(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  type(error_type), allocatable :: err ! The result of a single check
  real :: S(nG), p(nG) ! The salinity [ppt] and pressure [Pa] of the grid
  real :: Tpoly(nG), Texact(nG) ! The freezing points of the two forms [degC]
  real :: diff ! The polynomial minus the exact freezing point [degC]
  ! The documented range of the fit error [degC] and a margin for the roundoff of both evaluations.
  real, parameter :: err_lo = -5.0e-4, err_hi = 6.0e-4, margin = 1.0e-9
  real, parameter :: err_deep = 1.0e-3 ! The bound on the magnitude of the fit error at 10000 dbar [degC]
  integer :: n

  call fill_grid(S, p)
  call calculate_TFreeze_TEOS_poly(S, p, Tpoly, 1, nG)
  call calculate_TFreeze_teos10(S, p, Texact, 1, nG)
  do n=1,nG
    diff = Tpoly(n) - Texact(n)
    if (p(n) < 0.9e8) then
      call check(err, (diff >= err_lo - margin) .and. (diff <= err_hi + margin), &
                 more=pt_label("TEOS_POLY", "minus TEOS10 outside [-5e-4, 6e-4]", S(n), p(n)))
    else
      call check(err, abs(diff) <= err_deep, &
                 more=pt_label("TEOS_POLY", "minus TEOS10 greater than 1e-3", S(n), p(n)))
    endif
    call collect_error(error, err)
  enddo
end subroutine test_poly_fit_accuracy

!> The freezing points at S=0 and p=0.
subroutine test_zero_point(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  type(error_type), allocatable :: err ! The result of a single check
  real :: T ! The freezing point [degC]
  ! The freezing point of pure water at the sea surface is ~0 degC; for conservative temperature the
  ! value is ~0.018 degC, because the conservative temperature of pure water at 0 degC is ~0.018 degC.
  real, parameter :: TF00 = 0.017947064327968736 ! The constant term of the polynomial (c0 of GSW) [degC]

  T = tf_scalar(TFREEZE_LINEAR, 0.0, 0.0)
  call check_real(err, T, lin_T0, thr=0.0, more="LINEAR at S=0, p=0")
  call collect_error(error, err)

  T = tf_scalar(TFREEZE_MILLERO, 0.0, 0.0)
  call check_real(err, T, 0.0, thr=0.0, more="MILLERO_78 at S=0, p=0")
  call collect_error(error, err)

  T = tf_scalar(TFREEZE_TEOSPOLY, 0.0, 0.0)
  call check_real(err, T, TF00, thr=0.0, more="TEOS_POLY at S=0, p=0")
  call collect_error(error, err)

  T = tf_scalar(TFREEZE_TEOS10, 0.0, 0.0)
  call check_real(err, T, TF00, thr=6.0e-4 + 1.0e-9, more="TEOS10 at S=0, p=0 within the fit error of TEOS_POLY")
  call collect_error(error, err)
  call check_real(err, T, gsw_ct_freezing_exact(0.0, 0.0, 0.0), thr=1.0e-13, more="TEOS10 at S=0, p=0 against GSW")
  call collect_error(error, err)
end subroutine test_zero_point

!> Every form decreases with increasing salinity and with increasing pressure.
subroutine test_monotonic(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  type(error_type), allocatable :: err ! The result of a single check
  real :: T(nG) ! The freezing point on the grid [degC]
  real :: S(nG), p(nG) ! The salinity [ppt] and pressure [Pa] of the grid
  integer :: f, i, k, n ! Indices of the form, salinity and pressure, and a grid point

  call fill_grid(S, p)
  do f=1,4
    call tf_array(form_id(f), S, p, T, 1, nG)
    do k=1,nP ; do i=1,nS-1
      n = i + (k-1)*nS
      call check(err, T(n+1) < T(n), more=pt_label(form_names(f), "does not decrease with salinity", S(n), p(n)))
      call collect_error(error, err)
    enddo ; enddo
    do k=1,nP-1 ; do i=1,nS
      n = i + (k-1)*nS
      call check(err, T(n+nS) < T(n), more=pt_label(form_names(f), "does not decrease with pressure", S(n), p(n)))
      call collect_error(error, err)
    enddo ; enddo
  enddo
end subroutine test_monotonic

!> For every form the scalar and array interfaces are bitwise identical, and the array interface only modifies
!! the elements of the index range.
subroutine test_interfaces(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  type(error_type), allocatable :: err ! The result of a single check
  real :: S(nG), p(nG) ! The salinity [ppt] and pressure [Pa] of the grid
  real :: Tfull(nG), Tsub(nG) ! The freezing points for the full array and for a sub-range [degC]
  real :: expected(nG) ! The expected freezing points [degC]
  integer, parameter :: i0 = 10, np = 20 ! The start and the number of points in the sub-range [nondim]
  integer :: f, n

  call fill_grid(S, p)
  do f=1,4
    Tfull(:) = sentinel
    call tf_array(form_id(f), S, p, Tfull, 1, nG)
    do n=1,nG
      expected(n) = tf_scalar(form_id(f), S(n), p(n))
    enddo
    call check_real_array(err, Tfull, expected, thr=0.0, more=trim(form_names(f))//" array against scalar")
    call collect_error(error, err)

    Tsub(:) = sentinel
    call tf_array(form_id(f), S, p, Tsub, i0, np)
    expected(:) = sentinel ; expected(i0:i0+np-1) = Tfull(i0:i0+np-1)
    call check_real_array(err, Tsub, expected, thr=0.0, &
                          more=trim(form_names(f))//" sub-range 10:29 (elements outside must be unchanged)")
    call collect_error(error, err)

    ! A zero-length range changes nothing.
    Tsub(:) = sentinel
    call tf_array(form_id(f), S, p, Tsub, 5, 0)
    call check_real_array(err, Tsub, 0.0*Tsub + sentinel, thr=0.0, more=trim(form_names(f))//" zero-length range")
    call collect_error(error, err)
  enddo
end subroutine test_interfaces

!> The calculate_TFreeze scalar, 1-d and array interfaces give the result of the underlying form.
subroutine test_eos_interfaces(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  type(error_type), allocatable :: err ! The result of a single check
  type(EOS_type) :: EOS ! The equation of state structure
  real :: S(nG), p(nG) ! The salinity [ppt] and pressure [Pa] of the grid
  real :: expected(nG) ! The expected freezing points [degC]
  real :: T1(nG), Ta(nG) ! The freezing points from the 1-d and array interfaces [degC]
  real :: Ts(nG) ! The freezing points from the scalar interface [degC]
  integer :: f, n

  call fill_grid(S, p)
  do f=1,4
    call init_EOS(EOS, form_id(f))
    call tf_array(form_id(f), S, p, expected, 1, nG)
    T1(:) = sentinel ; Ta(:) = sentinel
    call calculate_TFreeze(S, p, T1, EOS)
    call calculate_TFreeze(S, p, Ta, 1, nG, EOS)
    do n=1,nG
      call calculate_TFreeze(S(n), p(n), Ts(n), EOS)
    enddo
    call check_real_array(err, T1, expected, thr=0.0, more=trim(form_names(f))//" calculate_TFreeze 1-d")
    call collect_error(error, err)
    call check_real_array(err, Ta, expected, thr=0.0, more=trim(form_names(f))//" calculate_TFreeze array")
    call collect_error(error, err)
    call check_real_array(err, Ts, expected, thr=0.0, more=trim(form_names(f))//" calculate_TFreeze scalar")
    call collect_error(error, err)
  enddo
end subroutine test_eos_interfaces

!> calculate_TFreeze only modifies the elements within the requested range.
subroutine test_eos_range(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  type(error_type), allocatable :: err ! The result of a single check
  type(EOS_type) :: EOS ! The equation of state structure
  real :: S(nG), p(nG) ! The salinity [ppt] and pressure [Pa] of the grid
  real :: Tfull(nG), T1(nG), Ta(nG) ! The freezing points [degC]
  real :: expected(nG) ! The expected freezing points [degC]
  integer, parameter :: i0 = 10, i1 = 29 ! The first and last indices of the range [nondim]
  integer :: f

  call fill_grid(S, p)
  do f=1,4
    call init_EOS(EOS, form_id(f))
    call tf_array(form_id(f), S, p, Tfull, 1, nG)
    expected(:) = sentinel ; expected(i0:i1) = Tfull(i0:i1)
    T1(:) = sentinel ; Ta(:) = sentinel
    call calculate_TFreeze(S, p, T1, EOS, dom=(/ i0, i1 /))
    call calculate_TFreeze(S, p, Ta, i0, i1-i0+1, EOS)
    call check_real_array(err, T1, expected, thr=0.0, more=trim(form_names(f))//" calculate_TFreeze 1-d with dom")
    call collect_error(error, err)
    call check_real_array(err, Ta, expected, thr=0.0, &
                          more=trim(form_names(f))//" calculate_TFreeze array with start, npts")
    call collect_error(error, err)
  enddo
end subroutine test_eos_range

!> calculate_TFreeze with dimensionally rescaled arguments gives correspondingly rescaled results.
!!
!! The factors are powers of two so that the rescaling is exact: a model pressure of p/4 is p Pa,
!! a model salinity of 2*S is S ppt, and a model temperature is 8 times the temperature in degC.
subroutine test_eos_rescaling(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  type(error_type), allocatable :: err ! The result of a single check
  type(EOS_type) :: EOS ! The equation of state structure
  real :: S(nG), p(nG) ! The salinity [ppt] and pressure [Pa] of the grid
  real :: S_model(nG), p_model(nG) ! The salinity [S ~> ppt] and pressure [R L2 T-2 ~> Pa] of the grid
  real :: expected(nG) ! The expected freezing points [degC]
  real :: expected_model(nG) ! The expected freezing points [C ~> degC]
  real :: T1(nG), Ta(nG), Ts(nG), Tp(nG) ! The freezing points from the different interfaces [C ~> degC]
  integer :: f, n

  call fill_grid(S, p)
  S_model(:) = 2.0 * S(:) ; p_model(:) = 0.25 * p(:)
  do f=1,4
    call init_EOS(EOS, form_id(f))
    call EOS_set_test_options(EOS, RL2_T2_to_Pa=4.0, S_to_ppt=0.5, degC_to_C=8.0)
    call tf_array(form_id(f), S, p, expected, 1, nG)
    expected_model(:) = 8.0 * expected(:)

    T1(:) = sentinel
    call calculate_TFreeze(S_model, p_model, T1, EOS)
    call check_real_array(err, T1, expected_model, thr=0.0, more=trim(form_names(f))//" rescaled 1-d interface")
    call collect_error(error, err)

    do n=1,nG
      call calculate_TFreeze(S_model(n), p_model(n), Ts(n), EOS, scale_from_EOS=.true.)
      ! With only the pressure scale given, salinity and temperature are in ppt and degC.
      call calculate_TFreeze(S(n), p_model(n), Tp(n), EOS, pres_scale=4.0)
    enddo
    call check_real_array(err, Ts, expected_model, thr=0.0, &
                          more=trim(form_names(f))//" rescaled scalar, scale_from_EOS")
    call collect_error(error, err)
    call check_real_array(err, Tp, expected, thr=0.0, more=trim(form_names(f))//" scalar with pres_scale")
    call collect_error(error, err)

    ! The array interface takes salinity in ppt and returns degC, with only the pressure rescaled.
    Ta(:) = sentinel
    call calculate_TFreeze(S, p_model, Ta, 1, nG, EOS, pres_scale=4.0)
    call check_real_array(err, Ta, expected, thr=0.0, more=trim(form_names(f))//" array with pres_scale")
    call collect_error(error, err)
  enddo
end subroutine test_eos_rescaling

!> With conservative temperature and absolute salinity, the freezing point expression is evaluated with practical
!! salinity and the result is converted from potential to conservative temperature.
subroutine test_eos_conT_absS(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  type(error_type), allocatable :: err ! The result of a single check
  type(EOS_type) :: EOS ! The equation of state structure
  real :: S(nG), p(nG) ! The absolute salinity [ppt] and pressure [Pa] of the grid
  real :: SP(nG) ! The practical salinity [ppt]
  real :: Tpot(nG) ! The freezing potential temperature [degC]
  real :: expected(nG) ! The expected conservative temperature freezing point [degC]
  real :: T1(nG), Ta(nG), Ts(nG) ! The freezing points from the different interfaces [degC]
  integer :: f, n

  call fill_grid(S, p)
  do n=1,nG ; SP(n) = gsw_sp_from_sr(S(n)) ; enddo
  do f=1,2 ! The expressions that are defined in terms of practical salinity and potential temperature
    call init_EOS(EOS, form_id(f))
    call EOS_set_test_options(EOS, use_conT_absS=.true.)
    call tf_array(form_id(f), SP, p, Tpot, 1, nG)
    do n=1,nG ; expected(n) = gsw_ct_from_pt(S(n), Tpot(n)) ; enddo

    T1(:) = sentinel ; Ta(:) = sentinel
    call calculate_TFreeze(S, p, T1, EOS)
    call calculate_TFreeze(S, p, Ta, 1, nG, EOS)
    do n=1,nG ; call calculate_TFreeze(S(n), p(n), Ts(n), EOS) ; enddo
    call check_real_array(err, T1, expected, thr=0.0, more=trim(form_names(f))//" conT_absS 1-d")
    call collect_error(error, err)
    call check_real_array(err, Ta, expected, thr=0.0, more=trim(form_names(f))//" conT_absS array")
    call collect_error(error, err)
    call check_real_array(err, Ts, expected, thr=0.0, more=trim(form_names(f))//" conT_absS scalar")
    call collect_error(error, err)
  enddo
end subroutine test_eos_conT_absS

!> The flags that say whether the freezing point expression uses practical salinity and gives potential
!! temperature control the conversions when conservative temperature and absolute salinity are in use.
subroutine test_eos_conversion_flags(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  type(error_type), allocatable :: err ! The result of a single check
  type(EOS_type) :: EOS ! The equation of state structure
  real :: S(nG), p(nG) ! The absolute salinity [ppt] and pressure [Pa] of the grid
  real :: expected(nG) ! The expected freezing points [degC]
  real :: T1(nG), Ts(nG) ! The freezing points from the 1-d and scalar interfaces [degC]
  integer :: n

  call fill_grid(S, p)

  ! TEOS10 is defined in terms of absolute salinity and gives a conservative temperature, so with both
  ! flags false the result is the GSW freezing point directly.
  call init_EOS(EOS, TFREEZE_TEOS10)
  call EOS_set_test_options(EOS, use_conT_absS=.true., TFreeze_S_is_pracS=.false., TFreeze_T_is_potT=.false.)
  do n=1,nG ; expected(n) = gsw_ct_freezing_exact(S(n), p(n)*1.0e-4, 0.0) ; enddo
  call calculate_TFreeze(S, p, T1, EOS)
  do n=1,nG ; call calculate_TFreeze(S(n), p(n), Ts(n), EOS) ; enddo
  call check_real_array(err, T1, expected, thr=1.0e-13, more="TEOS10 with absolute salinity and conservative T, 1-d")
  call collect_error(error, err)
  call check_real_array(err, Ts, expected, thr=1.0e-13, more="TEOS10 with absolute salinity and conservative T, scalar")
  call collect_error(error, err)

  ! The linear expression with the salinity conversion but not the temperature conversion.
  call init_EOS(EOS, TFREEZE_LINEAR)
  call EOS_set_test_options(EOS, use_conT_absS=.true., TFreeze_S_is_pracS=.true., TFreeze_T_is_potT=.false.)
  do n=1,nG ; expected(n) = tf_scalar(TFREEZE_LINEAR, gsw_sp_from_sr(S(n)), p(n)) ; enddo
  call calculate_TFreeze(S, p, T1, EOS)
  do n=1,nG ; call calculate_TFreeze(S(n), p(n), Ts(n), EOS) ; enddo
  call check_real_array(err, T1, expected, thr=0.0, more="LINEAR with salinity conversion only, 1-d")
  call collect_error(error, err)
  call check_real_array(err, Ts, expected, thr=0.0, more="LINEAR with salinity conversion only, scalar")
  call collect_error(error, err)

  ! The linear expression with the temperature conversion but not the salinity conversion.
  call EOS_set_test_options(EOS, TFreeze_S_is_pracS=.false., TFreeze_T_is_potT=.true.)
  do n=1,nG ; expected(n) = gsw_ct_from_pt(S(n), tf_scalar(TFREEZE_LINEAR, S(n), p(n))) ; enddo
  call calculate_TFreeze(S, p, T1, EOS)
  do n=1,nG ; call calculate_TFreeze(S(n), p(n), Ts(n), EOS) ; enddo
  call check_real_array(err, T1, expected, thr=0.0, more="LINEAR with temperature conversion only, 1-d")
  call collect_error(error, err)
  call check_real_array(err, Ts, expected, thr=0.0, more="LINEAR with temperature conversion only, scalar")
  call collect_error(error, err)
end subroutine test_eos_conversion_flags

end module MOM_TFreeze_tests
