! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the equations of state and the freezing point expressions.
module MOM_EOS_tests

use MOM_EOS, only : EOS_type, EOS_manual_init
use MOM_EOS, only : EOS_LINEAR, EOS_UNESCO, EOS_WRIGHT, EOS_WRIGHT_FULL, EOS_WRIGHT_REDUCED
use MOM_EOS, only : EOS_TEOS10, EOS_ROQUET_RHO, EOS_ROQUET_SPV, EOS_JACKETT06
use MOM_EOS, only : TFREEZE_LINEAR, TFREEZE_MILLERO, TFREEZE_TEOS10, TFREEZE_TEOSPOLY
use MOM_EOS, only : abs_saln_to_prac_saln, prac_saln_to_abs_saln
use MOM_EOS, only : cons_temp_to_pot_temp, pot_temp_to_cons_temp
use MOM_EOS, only : average_specific_vol, calculate_compress, calculate_density, calculate_density_derivs
use MOM_EOS, only : calculate_density_second_derivs, calculate_spec_vol, calculate_specific_vol_derivs
use MOM_EOS, only : calculate_TFreeze
use testdrive, only : check, error_type, new_unittest, unittest_type
use MOM_testdrive_utils, only : check_real, collect_error

implicit none ; private

public :: collect_tests

! Note that EOS_manual_init does not set the unit conversion factors in the EOS_type, so they all
! have their default values of 1 in these tests, and are omitted from the expressions below.

contains

!> Collect the equation of state tests.
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("TEOS10 variable conversions", test_TS_conversion), &
    new_unittest("unesco consistency", test_unesco), &
    new_unittest("wright_full consistency", test_wright_full), &
    new_unittest("wright_reduced consistency", test_wright_reduced), &
    new_unittest("wright consistency", test_wright), &
    new_unittest("roquet_rho consistency", test_roquet_rho), &
    new_unittest("roquet_spv consistency", test_roquet_spv), &
    new_unittest("jackett06 consistency", test_jackett06), &
    new_unittest("teos10 consistency", test_teos10), &
    new_unittest("roquet_rho consistency at Roquet check point", test_roquet_rho_check_point), &
    new_unittest("roquet_spv consistency at Roquet check point", test_roquet_spv_check_point), &
    new_unittest("linear consistency", test_linear), &
    new_unittest("linear freezing point", test_TFr_linear), &
    new_unittest("millero_78 freezing point", test_TFr_millero), &
    new_unittest("teos10 freezing point", test_TFr_teos10), &
    new_unittest("teos_poly freezing point", test_TFr_teos_poly) ]
end subroutine collect_tests

!> Check the conversions between absolute and practical salinity and between conservative and
!! potential temperature.
subroutine test_TS_conversion(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(EOS_type) :: EOS ! The equation of state structure
  real :: Sabs(1)  ! Absolute or reference salinity [g kg-1]
  real :: Sprac(1) ! Practical salinity [PSU]
  real :: Stest(1) ! A converted salinity [ppt]
  real :: Tcons(1) ! Conservative temperature [degC]
  real :: Tpot(1)  ! Potential temperature [degC]
  real :: Ttest(1) ! A converted temperature [degC]
  real :: Stol     ! Roundoff error on a typical value of salinities [ppt]
  real :: Ttol     ! Roundoff error on a typical value of temperatures [degC]

  call EOS_manual_init(EOS, form_of_EOS=EOS_TEOS10)

  Tcons(1) = 9.989811727177308 ; Sabs(1) = 35.16504 ; Tpot(1) = 10.0 ; Sprac(1) = 35.0
  Ttol = 2.0 * 400.0*epsilon(Ttol)
  Stol = 35.0 * 400.0*epsilon(Stol)

  call abs_saln_to_prac_saln(Sabs, Stest, EOS)
  call check_real(err, Stest(1), Sprac(1), more="MOM6 Sprac", thr=Stol)
  call collect_error(error, err)

  call prac_saln_to_abs_saln(Sprac, Stest, EOS)
  call check_real(err, Stest(1), Sabs(1), more="MOM6 Sabs", thr=Stol)
  call collect_error(error, err)

  call cons_temp_to_pot_temp(Tcons, Sabs, Ttest, EOS)
  call check_real(err, Ttest(1), Tpot(1), more="MOM6 Tpot", thr=Ttol)
  call collect_error(error, err)

  call pot_temp_to_cons_temp(Tpot, Sabs, Ttest, EOS)
  call check_real(err, Ttest(1), Tcons(1), more="MOM6 Tcons", thr=Ttol)
  call collect_error(error, err)
end subroutine test_TS_conversion

!> Check the UNESCO equation of state.
subroutine test_unesco(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(EOS_type) :: EOS ! The equation of state structure

  call EOS_manual_init(EOS, form_of_EOS=EOS_UNESCO)
  call check_EOS_consistency(error, 25.0, 35.0, 1.0e7, EOS, "UNESCO", rho_check=1027.54345796120)
end subroutine test_unesco

!> Check the full Wright equation of state.
subroutine test_wright_full(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(EOS_type) :: EOS ! The equation of state structure

  call EOS_manual_init(EOS, form_of_EOS=EOS_WRIGHT_FULL)
  call check_EOS_consistency(error, 25.0, 35.0, 1.0e7, EOS, "WRIGHT_FULL", &
                             rho_check=1027.55177447616, avg_Sv_check=.true.)
end subroutine test_wright_full

!> Check the reduced range Wright equation of state.
!!
!! A check at 25 degC, 15 ppt and 1e7 Pa was deliberately left out of the legacy tests because it is
!! outside of the fit range for WRIGHT_REDUCED and it results in expected warnings.
subroutine test_wright_reduced(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(EOS_type) :: EOS ! The equation of state structure

  call EOS_manual_init(EOS, form_of_EOS=EOS_WRIGHT_REDUCED)
  call check_EOS_consistency(error, 25.0, 35.0, 1.0e7, EOS, "WRIGHT_REDUCED", &
                             rho_check=1027.54303596346, avg_Sv_check=.true.)
end subroutine test_wright_reduced

!> Check the original (buggy) Wright equation of state.
subroutine test_wright(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(EOS_type) :: EOS ! The equation of state structure

  call EOS_manual_init(EOS, form_of_EOS=EOS_WRIGHT)
  call check_EOS_consistency(error, 25.0, 35.0, 1.0e7, EOS, "WRIGHT", &
                             rho_check=1027.54303596346, avg_Sv_check=.true.)
end subroutine test_wright

!> Check the Roquet et al. (2015) density-based equation of state.
subroutine test_roquet_rho(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(EOS_type) :: EOS ! The equation of state structure

  call EOS_manual_init(EOS, form_of_EOS=EOS_ROQUET_RHO)
  call check_EOS_consistency(error, 25.0, 35.0, 1.0e7, EOS, "ROQUET_RHO", rho_check=1027.42385663668)
end subroutine test_roquet_rho

!> Check the Roquet et al. (2015) specific volume based equation of state.
subroutine test_roquet_spv(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(EOS_type) :: EOS ! The equation of state structure

  call EOS_manual_init(EOS, form_of_EOS=EOS_ROQUET_SPV)
  call check_EOS_consistency(error, 25.0, 35.0, 1.0e7, EOS, "ROQUET_SPV", rho_check=1027.42387475199)
end subroutine test_roquet_spv

!> Check the Jackett et al. (2006) equation of state.
subroutine test_jackett06(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(EOS_type) :: EOS ! The equation of state structure

  call EOS_manual_init(EOS, form_of_EOS=EOS_JACKETT06)
  call check_EOS_consistency(error, 25.0, 35.0, 1.0e7, EOS, "JACKETT06", rho_check=1027.539690758425)
end subroutine test_jackett06

!> Check the TEOS10 equation of state.
!!
!! The TEOS10 equation of state is not passing the self consistency tests for dho_dS_dp due
!! to a bug (a missing division by the square root of offset-salinity) on line 111 of
!! pkg/GSW-Fortan/toolbox/gsw_specvol_second_derivatives.f90.  This bug has been highlighted in an
!! issue posted to the TEOS-10/GSW-Fortran page at github.com/TEOS-10/GSW-Fortran/issues/26, and
!! it will be corrected by github.com/mom-ocean/GSW-Fortran/pull/1 , so the second derivatives
!! are not checked here.
subroutine test_teos10(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(EOS_type) :: EOS ! The equation of state structure

  call EOS_manual_init(EOS, form_of_EOS=EOS_TEOS10)
  call check_EOS_consistency(error, 25.0, 35.0, 1.0e7, EOS, "TEOS10", skip_2nd=.true., &
                             rho_check=1027.42355961492)
end subroutine test_teos10

!> Check the Roquet et al. (2015) density-based equation of state at their published check point.
!!
!! The corresponding check value published by Roquet et al. (2015) is 1027.45140 [kg m-3].
subroutine test_roquet_rho_check_point(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(EOS_type) :: EOS ! The equation of state structure

  call EOS_manual_init(EOS, form_of_EOS=EOS_ROQUET_RHO)
  call check_EOS_consistency(error, 10.0, 30.0, 1.0e7, EOS, "ROQUET_RHO", rho_check=1027.45140117152)
end subroutine test_roquet_rho_check_point

!> Check the Roquet et al. (2015) specific volume based equation of state at their published check point.
!!
!! The corresponding check value here published by Roquet et al. (2015) is 9.732819628e-04 [m3 kg-1],
!! but the order of arithmetic there was not completely specified with parentheses.
subroutine test_roquet_spv_check_point(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(EOS_type) :: EOS ! The equation of state structure

  call EOS_manual_init(EOS, form_of_EOS=EOS_ROQUET_SPV)
  call check_EOS_consistency(error, 10.0, 30.0, 1.0e7, EOS, "ROQUET_SPV", spv_check=9.73282046614623e-04)
end subroutine test_roquet_spv_check_point

!> Check the linear equation of state.
subroutine test_linear(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(EOS_type) :: EOS ! The equation of state structure

  call EOS_manual_init(EOS, form_of_EOS=EOS_LINEAR, Rho_T0_S0=1000.0, drho_dT=-0.2, dRho_dS=0.8, dRho_dp=5.0e-7)
  call check_EOS_consistency(error, 25.0, 35.0, 1.0e7, EOS, "LINEAR", rho_check=1028.0, avg_Sv_check=.true.)
end subroutine test_linear

!> Check the linear freezing point expression.
subroutine test_TFr_linear(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(EOS_type) :: EOS ! The equation of state structure

  call EOS_manual_init(EOS, form_of_TFreeze=TFREEZE_LINEAR, TFr_S0_P0=0.0, dTFr_dS=-0.054, dTFr_dP=-7.6e-8)
  call check_TFr_consistency(error, 35.0, 1.0e7, EOS, "LINEAR", TFr_check=-2.65)
end subroutine test_TFr_linear

!> Check the Millero (1978) freezing point expression.
subroutine test_TFr_millero(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(EOS_type) :: EOS ! The equation of state structure

  call EOS_manual_init(EOS, form_of_TFreeze=TFREEZE_MILLERO)
  call check_TFr_consistency(error, 35.0, 1.0e7, EOS, "MILLERO_78", TFr_check=-2.69730134114106)
end subroutine test_TFr_millero

!> Check the TEOS10 freezing point expression.
subroutine test_TFr_teos10(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(EOS_type) :: EOS ! The equation of state structure

  call EOS_manual_init(EOS, form_of_TFreeze=TFREEZE_TEOS10)
  call check_TFr_consistency(error, 35.0, 1.0e7, EOS, "TEOS10", TFr_check=-2.69099996992861)
end subroutine test_TFr_teos10

!> Check the TEOS10 polynomial freezing point expression.
subroutine test_TFr_teos_poly(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(EOS_type) :: EOS ! The equation of state structure

  call EOS_manual_init(EOS, form_of_TFreeze=TFREEZE_TEOSPOLY)
  call check_TFr_consistency(error, 35.0, 1.0e7, EOS, "TEOS_POLY", TFr_check=-2.691165259327735)
end subroutine test_TFr_teos_poly

!> Check that the freezing point at a test point agrees with a check value.
subroutine check_TFr_consistency(error, S_test, p_test, EOS, EOS_name, TFr_check)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures
  real,             intent(in) :: S_test   !< Salinity or absolute salinity [ppt]
  real,             intent(in) :: p_test   !< Pressure [Pa]
  type(EOS_type),   intent(in) :: EOS      !< Equation of state structure
  character(len=*), intent(in) :: EOS_name !< A name used in error messages to describe the EoS
  real,             intent(in) :: TFr_check  !< A check value for the freezing point [degC]

  ! Local variables
  type(error_type), allocatable :: err ! The result of a single check
  real :: S(1)      ! The salinity at the test point [ppt]
  real :: p(1)      ! The pressure at the test point [Pa]
  real :: TFr(1)    ! The freezing point at the test point [degC]
  real :: TFr_tol   ! Roundoff error on a typical value of TFreeze [degC]

  S(1) = S_test ; p(1) = p_test
  ! TEOS 10 requires a tolerance that is ~20 times larger than other freezing point
  ! expressions because it lacks parentheses.
  TFr_tol = 2.0 * 400.0*epsilon(TFr_tol)

  call calculate_TFreeze(S, p, TFr, EOS)
  call check_real(err, TFr(1), TFr_check, more=trim(EOS_name)//" TFr", thr=TFr_tol)
  call collect_error(error, err)
end subroutine check_TFr_consistency

!> Test an equation of state for self-consistency and consistency with check values.
!!
!! Every check is run and every failure is added to error.
subroutine check_EOS_consistency(error, T_test, S_test, p_test, EOS, EOS_name, &
                                 rho_check, spv_check, skip_2nd, avg_Sv_check)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures
  real,             intent(in) :: T_test   !< Potential temperature or conservative temperature [degC]
  real,             intent(in) :: S_test   !< Salinity or absolute salinity [ppt]
  real,             intent(in) :: p_test   !< Pressure [Pa]
  type(EOS_type),   intent(in) :: EOS      !< Equation of state structure
  character(len=*), intent(in) :: EOS_name !< A name used in error messages to describe the EoS
  real,    optional, intent(in) :: rho_check  !< A check value for the density [kg m-3]
  real,    optional, intent(in) :: spv_check  !< A check value for the specific volume [m3 kg-1]
  logical, optional, intent(in) :: skip_2nd   !< If present and true, do not check the 2nd derivatives.
  logical, optional, intent(in) :: avg_Sv_check !< If present and true, compare analytical and numerical
                                              !! quadrature estimates of the layer-averaged specific volume.

  ! Local variables
  type(error_type), allocatable :: err ! The result of a single check
  real, dimension(-3:3,-3:3,-3:3) :: T ! Temperatures at the test value and perturbed points [degC]
  real, dimension(-3:3,-3:3,-3:3) :: S ! Salinities at the test value and perturbed points [ppt]
  real, dimension(-3:3,-3:3,-3:3) :: P ! Pressures at the test value and perturbed points [Pa]
  real, dimension(-3:3,-3:3,-3:3,2) :: rho ! Densities relative to rho_ref at the test value and
                                       ! perturbed points [kg m-3]
  real, dimension(-3:3,-3:3,-3:3,2) :: spv ! Specific volumes relative to spv_ref at the test value and
                                       ! perturbed points [m3 kg-1]
  real :: dT        ! Magnitude of temperature perturbations [degC]
  real :: dS        ! Magnitude of salinity perturbations [ppt]
  real :: dp        ! Magnitude of pressure perturbations [Pa]
  real :: rho_ref   ! A reference density that is extracted for greater accuracy [kg m-3]
  real :: spv_ref   ! A reference specific volume that is extracted for greater accuracy [m3 kg-1]
  real :: rho_nooff ! Density with no reference offset [kg m-3]
  real :: spv_nooff ! Specific volume with no reference offset [m3 kg-1]
  real :: drho_dT   ! The partial derivative of density with potential temperature [kg m-3 degC-1]
  real :: drho_dS   ! The partial derivative of density with salinity [kg m-3 ppt-1]
  real :: drho_dp   ! The partial derivative of density with pressure (also the
                    ! inverse of the square of sound speed) [s2 m-2]
  real :: dSV_dT(1) ! The partial derivative of specific volume with potential temperature [m3 kg-1 degC-1]
  real :: dSV_dS(1) ! The partial derivative of specific volume with salinity [m3 kg-1 ppt-1]
  real :: SpV_avg_a(1) ! The pressure-averaged specific volume determined analytically [m3 kg-1]
  real :: SpV_avg_q(1) ! The pressure-averaged specific volume determined via quadrature [m3 kg-1]
  real :: drho_dS_dS ! Second derivative of density with respect to S [kg m-3 ppt-2]
  real :: drho_dS_dT ! Second derivative of density with respect to T and S [kg m-3 ppt-1 degC-1]
  real :: drho_dT_dT ! Second derivative of density with respect to T [kg m-3 degC-2]
  real :: drho_dS_dP ! Second derivative of density with respect to salinity and pressure [s2 m-2 ppt-1]
  real :: drho_dT_dP ! Second derivative of density with respect to temperature and pressure [s2 m-2 degC-1]

  real :: drho_dT_fd(2) ! Two finite difference estimates of the partial derivative of density
                        ! with potential temperature [kg m-3 degC-1]
  real :: drho_dS_fd(2) ! Two finite difference estimates of the partial derivative of density
                        ! with salinity [kg m-3 ppt-1]
  real :: drho_dp_fd(2) ! Two finite difference estimates of the partial derivative of density
                        ! with pressure (also the inverse of the square of sound speed) [s2 m-2]
  real :: dSV_dT_fd(2)  ! Two finite difference estimates of the partial derivative of
                        ! specific volume with potential temperature [m3 kg-1 degC-1]
  real :: dSV_dS_fd(2)  ! Two finite difference estimates of the partial derivative of
                        ! specific volume with salinity [m3 kg-1 ppt-1]
  real :: drho_dS_dS_fd(2)  ! Two finite difference estimates of the second derivative of
                            ! density with respect to salinity [kg m-3 ppt-2]
  real :: drho_dS_dT_fd(2)  ! Two finite difference estimates of the second derivative of density
                            ! with respect to temperature and salinity [kg m-3 ppt-1 degC-1]
  real :: drho_dT_dT_fd(2)  ! Two finite difference estimates of the second derivative of
                            ! density with respect to temperature [kg m-3 degC-2]
  real :: drho_dS_dP_fd(2)  ! Two finite difference estimates of the second derivative of density
                            ! with respect to salinity and pressure [s2 m-2 ppt-1]
  real :: drho_dT_dP_fd(2)  ! Two finite difference estimates of the second derivative of density
                            ! with respect to temperature and pressure [s2 m-2 degC-1]
  real :: rho_tmp    ! A temporary copy of the situ density [kg m-3]
  real :: tol        ! The nondimensional tolerance from roundoff [nondim]
  real :: r_tol      ! Roundoff error on a typical value of density anomaly [kg m-3]
  real :: sv_tol     ! Roundoff error on a typical value of specific volume anomaly [m3 kg-1]
  real :: tol_here   ! The tolerance for each check, in various units [various]
  real :: count_fac  ! A factor in the roundoff estimates based on the factors in the numerator and
                     ! denominator in the finite difference derivative expression [nondim]
  real :: count_fac2 ! A factor in the roundoff estimates based on the factors in the numerator and
                     ! denominator in the finite difference second derivative expression [nondim]
  character(len=300) :: mesg ! A message describing the result of a check
  type(EOS_type) :: EOS_tmp ! A copy of the equation of state structure
  logical :: test_OK ! True if a particular test is consistent.
  logical :: test_2nd  ! If true, do tests on the 2nd derivative calculations
  logical :: test_avg_Sv ! If true, compare numerical and analytical estimates of the vertically
                     ! averaged specific volume
  integer :: order   ! The order of accuracy of the centered finite difference estimates (2, 4 or 6).
  integer :: i, j, k, n

  test_2nd = .true. ; if (present(skip_2nd)) test_2nd = .not.skip_2nd
  test_avg_Sv = .false. ; if (present(avg_Sv_check)) test_avg_Sv = avg_Sv_check

  dT = 0.1     ! Temperature perturbations [degC]
  dS = 0.5     ! Salinity perturbations [ppt]
  dp = 10.0e4  ! Pressure perturbations [Pa]

  r_tol = 50.0 * 10.*epsilon(r_tol)
  sv_tol = 5.0e-5 * 10.*epsilon(sv_tol)
  rho_ref = 1000.0
  spv_ref = 1.0 / rho_ref

  order = 4  ! This should be 2, 4 or 6.

  do n=1,2
    ! Calculate density values with a wide enough stencil to estimate first and second derivatives
    ! with up to 6th order accuracy.  Doing this twice with different sizes of perturbations allows
    ! the evaluation of whether the finite differences are converging to the calculated values at a
    ! rate that is consistent with the order of accuracy of the finite difference forms, and hence
    ! the consistency of the calculated values.
    do k=-3,3 ; do j=-3,3 ; do i=-3,3
      T(i,j,k) = T_test + n*dT*i
      S(i,j,k) = S_test + n*dS*j
      p(i,j,k) = p_test + n*dp*k
    enddo ; enddo ; enddo
    do k=-3,3 ; do j=-3,3
      call calculate_density(T(:,j,k), S(:,j,k), p(:,j,k), rho(:,j,k,n), EOS, rho_ref=rho_ref)
      call calculate_spec_vol(T(:,j,k), S(:,j,k), p(:,j,k), spv(:,j,k,n), EOS, spv_ref=spv_ref)
    enddo ; enddo

    drho_dT_fd(n) = first_deriv(rho(:,0,0,n), n*dT, order)
    drho_dS_fd(n) = first_deriv(rho(0,:,0,n), n*dS, order)
    drho_dp_fd(n) = first_deriv(rho(0,0,:,n), n*dp, order)
    dSV_dT_fd(n) = first_deriv(spv(:,0,0,n), n*dT, order)
    dSV_dS_fd(n) = first_deriv(spv(0,:,0,n), n*dS, order)
    if (test_2nd) then
      drho_dT_dT_fd(n) = second_deriv(rho(:,0,0,n), n*dT, order)
      drho_dS_dS_fd(n) = second_deriv(rho(0,:,0,n), n*dS, order)
      drho_dS_dT_fd(n) = derivs_2d(rho(:,:,0,n), n**2*dT*dS, order)
      drho_dT_dP_fd(n) = derivs_2d(rho(:,0,:,n), n**2*dT*dP, order)
      drho_dS_dP_fd(n) = derivs_2d(rho(0,:,:,n), n**2*dS*dP, order)
    endif
  enddo

  call calculate_density_derivs(T(0,0,0), S(0,0,0), p(0,0,0), drho_dT, drho_dS, EOS)
  ! The first indices here are "0:0" because there is no scalar form of calculate_specific_vol_derivs.
  call calculate_specific_vol_derivs(T(0:0,0,0), S(0:0,0,0), p(0:0,0,0), dSV_dT, dSV_dS, EOS)
  if (test_2nd) &
    call calculate_density_second_derivs(T(0,0,0), S(0,0,0), p(0,0,0), &
                                       drho_dS_dS, drho_dS_dT, drho_dT_dT, drho_dS_dP, drho_dT_dP, EOS)
  call calculate_compress(T(0,0,0), S(0,0,0), p(0,0,0), rho_tmp, drho_dp, EOS)

  if (test_avg_Sv) then
    EOS_tmp = EOS
    call EOS_manual_init(EOS_tmp, EOS_quadrature=.false.)
    call average_specific_vol(T(0:0,0,0), S(0:0,0,0), p(0:0,0,0), p(0:0,0,0), SpV_avg_a, EOS_tmp)
    call EOS_manual_init(EOS_tmp, EOS_quadrature=.true.)
    call average_specific_vol(T(0:0,0,0), S(0:0,0,0), p(0:0,0,0), p(0:0,0,0), SpV_avg_q, EOS_tmp)
  endif

  tol = 1000.0*epsilon(tol)

  ! Check that the density agrees with the provided check value
  if (present(rho_check)) then
    test_OK = (abs(rho_check - (rho_ref + rho(0,0,0,1))) < tol*(rho_ref + rho(0,0,0,1)))
    write(mesg, '(a," rho: ",ES24.16," vs. ",ES24.16,", diff=",ES12.4,", tol=",ES12.4)') trim(EOS_name), &
          rho_ref+rho(0,0,0,1), rho_check, rho_ref+rho(0,0,0,1)-rho_check, tol*rho(0,0,0,1)
    call check(err, test_OK, "Density disagrees with its check value", more=trim(mesg))
    call collect_error(error, err)
  endif

  ! Check that the specific volume agrees with the provided check value or the inverse of density
  if (present(spv_check)) then
    test_OK = (abs(spv_check - (spv_ref + spv(0,0,0,1))) < tol*abs(spv_ref + spv(0,0,0,1)))
    write(mesg, '(a," spv: ",ES24.16," vs. ",ES24.16,", diff=",ES12.4,", tol=",ES12.4)') trim(EOS_name), &
          spv_ref+spv(0,0,0,1), spv_check, spv_ref+spv(0,0,0,1)-spv_check, tol*spv(0,0,0,1)
    call check(err, test_OK, "Specific volume disagrees with its check value", more=trim(mesg))
    call collect_error(error, err)
  else
    test_OK = (abs((rho_ref+rho(0,0,0,1)) * (spv_ref + spv(0,0,0,1)) - 1.0) < tol)
    write(mesg, '(a," rho and 1/spv: ",ES16.8," and ",ES16.8,", ratio - 1 = ",ES16.8)') trim(EOS_name), &
          rho_ref+rho(0,0,0,1), 1.0/(spv_ref + spv(0,0,0,1)), &
          (rho_ref+rho(0,0,0,1)) * (spv_ref + spv(0,0,0,1)) - 1.0
    call check(err, test_OK, "Density and the inverse of specific volume disagree", more=trim(mesg))
    call collect_error(error, err)
  endif

  ! Check that the densities are consistent when the reference value is extracted
  call calculate_density(T(0,0,0), S(0,0,0), p(0,0,0), rho_nooff, EOS)
  test_OK = (abs(rho_nooff - (rho_ref + rho(0,0,0,1))) < tol*rho_nooff)
  write(mesg, '(a," rho with and without a reference value: ",ES24.16," vs. ",ES24.16,", tol=",ES12.4)') &
        trim(EOS_name), rho_ref+rho(0,0,0,1), rho_nooff, tol*rho_nooff
  call check(err, test_OK, "Density with and without a reference value disagree", more=trim(mesg))
  call collect_error(error, err)

  ! Check that the specific volumes are consistent when the reference value is extracted.
  ! The tolerance here is scaled by the density, as it was in the legacy test.
  call calculate_spec_vol(T(0,0,0), S(0,0,0), p(0,0,0), spv_nooff, EOS)
  test_OK = (abs(spv_nooff - (spv_ref + spv(0,0,0,1))) < tol*rho_nooff)
  write(mesg, '(a," spv with and without a reference value: ",ES24.16," vs. ",ES24.16,", tol=",ES12.4)') &
        trim(EOS_name), spv_ref+spv(0,0,0,1), spv_nooff, tol*rho_nooff
  call check(err, test_OK, "Specific volume with and without a reference value disagree", more=trim(mesg))
  call collect_error(error, err)

  ! Account for the factors of terms in the numerator and denominator when estimating roundoff
  if (order == 6) then
    count_fac = 110.0/60.0 ; count_fac2 = 1088.0/180.0
  elseif (order == 4) then ! Use values appropriate for 4th order schemes.
    count_fac = 18.0/12.0 ; count_fac2 = 64.0/12.0
  else ! Use values appropriate for 2nd order schemes.
    count_fac = 2.0/2.0 ; count_fac2 = 4.0
  endif

  ! Check for the rate of convergence expected with a 4th or 6th order accurate discretization
  ! with a 20% margin of error and a tolerance for contributions from roundoff.
  tol_here = tol*abs(drho_dT) + count_fac*r_tol/dT
  call check_FD(error, drho_dT, drho_dT_fd, tol_here, trim(EOS_name)//" drho_dT", order)
  tol_here = tol*abs(drho_dS) + count_fac*r_tol/dS
  call check_FD(error, drho_dS, drho_dS_fd, tol_here, trim(EOS_name)//" drho_dS", order)
  tol_here = tol*abs(drho_dp) + count_fac*r_tol/dp
  call check_FD(error, drho_dp, drho_dp_fd, tol_here, trim(EOS_name)//" drho_dp", order)
  tol_here = tol*abs(dSV_dT(1)) + count_fac*sv_tol/dT
  call check_FD(error, dSV_dT(1), dSV_dT_fd, tol_here, trim(EOS_name)//" dSV_dT", order)
  tol_here = tol*abs(dSV_dS(1)) + count_fac*sv_tol/dS
  call check_FD(error, dSV_dS(1), dSV_dS_fd, tol_here, trim(EOS_name)//" dSV_dS", order)
  if (test_2nd) then
    tol_here = tol*abs(drho_dT_dT) + count_fac2*r_tol/dT**2
    call check_FD(error, drho_dT_dT, drho_dT_dT_fd, tol_here, trim(EOS_name)//" drho_dT_dT", order)
    ! The curvature in salinity is relatively weak, so looser tolerances are needed for some forms of EOS?
    tol_here = 10.0*(tol*abs(drho_dS_dS) + count_fac2*r_tol/dS**2)
    call check_FD(error, drho_dS_dS, drho_dS_dS_fd, tol_here, trim(EOS_name)//" drho_dS_dS", order)
    tol_here = tol*abs(drho_dS_dT) + count_fac**2*r_tol/(dS*dT)
    call check_FD(error, drho_dS_dT, drho_dS_dT_fd, tol_here, trim(EOS_name)//" drho_dS_dT", order)
    tol_here = tol*abs(drho_dT_dP) + count_fac**2*r_tol/(dT*dp)
    call check_FD(error, drho_dT_dP, drho_dT_dP_fd, tol_here, trim(EOS_name)//" drho_dT_dP", order)
    tol_here = tol*abs(drho_dS_dP) + count_fac**2*r_tol/(dS*dp)
    call check_FD(error, drho_dS_dP, drho_dS_dP_fd, tol_here, trim(EOS_name)//" drho_dS_dP", order)
  endif

  if (test_avg_Sv) then
    tol_here = 0.5*tol*(abs(SpV_avg_a(1)) + abs(SpV_avg_q(1)))
    test_OK = (abs(SpV_avg_a(1) - SpV_avg_q(1)) < tol_here)
    write(mesg, '(a," SpV_avg: ",ES24.16," and ",ES24.16," differ by ",ES16.8," (",ES10.2,"), tol=",ES16.8)') &
      trim(EOS_name), SpV_avg_a(1), SpV_avg_q(1), SpV_avg_a(1) - SpV_avg_q(1), &
      2.0*(SpV_avg_a(1) - SpV_avg_q(1)) / (abs(SpV_avg_a(1)) + abs(SpV_avg_q(1)) + tiny(SpV_avg_a(1))), &
      tol_here
    call check(err, test_OK, "Analytic and quadrature layer-averaged specific volumes disagree", more=trim(mesg))
    call collect_error(error, err)
  endif

end subroutine check_EOS_consistency

!> Check for the rate of convergence expected with a finite difference discretization
!! with a 20% margin of error and a tolerance for contributions from roundoff.  Any failure is
!! added to error.  A NaN in any argument is a failure.
subroutine check_FD(error, val, val_fd, tol, field_name, order)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures
  real, intent(in) :: val       !< The derivative being checked, in arbitrary units [A]
  real, intent(in) :: val_fd(2) !< Two finite difference estimates of val taken with a spacing
                                !! in parameter space and twice this spacing, in the same
                                !! arbitrary units as val [A]
  real, intent(in) :: tol       !< An estimated tolerance due to roundoff, in the same arbitrary units as val [A]
  character(len=*), intent(in) :: field_name !< A name used to describe the field in error messages
  integer, intent(in) :: order  !< The order of accuracy of the centered finite difference estimates (2, 4 or 6)

  ! Local variables
  type(error_type), allocatable :: err ! The result of a single check
  character(len=300) :: mesg ! A message describing the result of the check
  logical :: test_OK ! True if the finite difference estimate is consistent with val

  test_OK = ( abs(val_fd(1) - val) < (1.2*abs(val_fd(2) - val)/2**order + abs(tol)) )

  write(mesg, '(a,": ",ES24.16," and ",ES24.16," differ by ",ES16.8," (",ES10.2,"), tol=",ES16.8)') &
        trim(field_name), val, val_fd(1), val - val_fd(1), &
        2.0*(val - val_fd(1)) / (abs(val) + abs(val_fd(1)) + tiny(val)), &
        (1.2*abs(val_fd(2) - val)/2**order + abs(tol))
  call check(err, test_OK, "Finite difference estimate is inconsistent with the calculated value", &
             more=trim(mesg))
  call collect_error(error, err)
end subroutine check_FD

!> Return a finite difference estimate of the first derivative of a field in arbitrary units [A B-1]
real function first_deriv(R, dx, order)
  real,    intent(in) :: R(-3:3) !< The field whose derivative is being taken, in arbitrary units [A]
  real,    intent(in) :: dx      !< The spacing in parameter space, in different arbitrary units [B]
  integer, intent(in) :: order   !< The order of accuracy of the centered finite difference estimates (2, 4 or 6)

  if (order == 6) then  ! Find a 6th order accurate first derivative on a regular grid.
    first_deriv = (45.0*(R(1)-R(-1)) + (-9.0*(R(2)-R(-2)) + (R(3)-R(-3))) ) / (60.0 * dx)
  elseif (order == 4) then  ! Find a 4th order accurate first derivative on a regular grid.
    first_deriv = (8.0*(R(1)-R(-1)) - (R(2)-R(-2)) ) / (12.0 * dx)
  else  ! Find a 2nd order accurate first derivative on a regular grid.
    first_deriv = (R(1)-R(-1)) / (2.0 * dx)
  endif
end function first_deriv

!> Return a finite difference estimate of the second derivative of a field in arbitrary units [A B-2]
real function second_deriv(R, dx, order)
  real,    intent(in) :: R(-3:3) !< The field whose derivative is being taken, in arbitrary units [A]
  real,    intent(in) :: dx      !< The spacing in parameter space, in different arbitrary units [B]
  integer, intent(in) :: order   !< The order of accuracy of the centered finite difference estimates (2, 4 or 6)

  if (order == 6) then  ! Find a 6th order accurate second derivative on a regular grid.
    second_deriv = ( -490.0*R(0) + (270.0*(R(1)+R(-1)) + (-27.0*(R(2)+R(-2)) + 2.0*(R(3)+R(-3))) )) / (180.0 * dx**2)
  elseif (order == 4) then   ! Find a 4th order accurate second derivative on a regular grid.
    second_deriv = ( -30.0*R(0) + (16.0*(R(1)+R(-1)) - (R(2)+R(-2))) ) / (12.0 * dx**2)
  else  ! Find a 2nd order accurate second derivative on a regular grid.
    second_deriv = ( -2.0*R(0) + (R(1)+R(-1)) ) / dx**2
  endif
end function second_deriv

!> Return a finite difference estimate of the second derivative with respect to two different
!! parameters of a field in arbitrary units [A B-1 C-1]
real function derivs_2d(R, dxdy, order)
  real,    intent(in) :: R(-3:3,-3:3) !< The field whose derivative is being taken in arbitrary units [A]
  real,    intent(in) :: dxdy   !< The spacing in two directions in parameter space in different arbitrary units [B C]
  integer, intent(in) :: order  !< The order of accuracy of the centered finite difference estimates (2, 4 or 6)

  real :: dRdx(-3:3)  ! The first derivative in one direction times the grid spacing in that direction [A]
  integer :: i

  do i=-3,3
    dRdx(i) = first_deriv(R(:,i), 1.0, order)
  enddo
  derivs_2d = first_deriv(dRdx, dxdy, order)

end function derivs_2d

end module MOM_EOS_tests
