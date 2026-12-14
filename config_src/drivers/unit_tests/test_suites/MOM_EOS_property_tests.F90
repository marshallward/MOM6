! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Property tests for the equations of state, applied to every available form of the equation of
!! state.
!!
!! These tests check mathematical relationships that any equation of state must satisfy:
!! analytic first and second derivatives against finite differences of the density or of the
!! first derivatives, specific volume against the inverse of density, the consistency of the
!! scalar, 1-d array and index-range interfaces, and the analytic layer integrals of density and
!! specific volume against Gauss-Legendre quadrature of point values.
module MOM_EOS_property_tests

use MOM_EOS, only : EOS_type, EOS_manual_init, list_of_EOS, get_EOS_name
use MOM_EOS, only : EOS_set_test_options
use MOM_EOS_base_type, only : EOS_base
use MOM_EOS_Wright_full, only : Wright_full_EOS
use MOM_EOS_TEOS10, only : TEOS10_EOS
use MOM_EOS, only : EOS_LINEAR, EOS_ROQUET_RHO, EOS_WRIGHT, EOS_WRIGHT_FULL, EOS_WRIGHT_REDUCED, EOS_TEOS10
use MOM_EOS, only : calculate_density, calculate_density_elem, calculate_density_derivs
use MOM_EOS, only : calculate_density_second_derivs, calculate_spec_vol, calculate_specific_vol_derivs
use MOM_EOS, only : calculate_compress, average_specific_vol, analytic_int_density_dz, analytic_int_specific_vol_dp
use MOM_EOS, only : query_compressible, EOS_quadrature, EOS_fit_range, EOS_domain
use MOM_hor_index, only : hor_index_type
use testdrive, only : error_type, new_unittest, unittest_type
use MOM_testdrive_utils, only : check, check_real, to_string

implicit none ; private

public :: collect_tests

! Note that EOS_manual_init does not set the unit conversion factors in the EOS_type, so they all
! have their default values of 1 in these tests, and the units below are all MKS.

integer, parameter :: n_test_pts = 3 !< The number of (T, S, p) points used to test the equations of state [nondim]
!> Potential or conservative temperatures of the test points, all inside the fit range of every
!! equation of state [degC]
real, parameter :: T_pts(n_test_pts) = (/ 3.0, 15.0, 25.0 /) ! [degC]
!> Salinities or absolute salinities of the test points [ppt]
real, parameter :: S_pts(n_test_pts) = (/ 35.0, 34.0, 36.0 /) ! [ppt]
!> Pressures of the test points [Pa]
real, parameter :: p_pts(n_test_pts) = (/ 2.0e7, 5.0e6, 4.0e7 /) ! [Pa]

real, parameter :: rho_ref0 = 1000.0 !< The reference density used in anomaly calculations [kg m-3]
real, parameter :: dT_fd = 0.1       !< The temperature spacing of finite difference stencils [degC]
real, parameter :: dS_fd = 0.25      !< The salinity spacing of finite difference stencils [ppt]
real, parameter :: dp_fd = 1.0e6     !< The pressure spacing of finite difference stencils [Pa]

!> The relative size of the truncation error that is allowed in a 4th-order centered finite
!! difference estimate of a derivative [nondim].  The truncation error is (h**4/30) * f^(5), and
!! for h/L = 0.1/30 (temperature, with L the scale over which the equations of state vary),
!! 0.25/35 (salinity) and 1e6/4e9 (pressure) it is at most ~1e-9 of the derivative being estimated
!! (the largest observed values, for the salinity curvature, are ~1e-9), so this tolerance has a
!! margin of about two orders of magnitude.
real, parameter :: fd_trunc = 1.0e-7 ! The relative truncation tolerance [nondim]
!> The roundoff error of an evaluation of a density anomaly relative to rho_ref0 [kg m-3];
!! 16 ulp of 1000 kg m-3, which allows for the evaluation of the polynomials and the
!! cancellation against the reference density.
real, parameter :: rho_round = 16.0 * epsilon(1.0) * rho_ref0 ! The density roundoff [kg m-3]
!> The relative roundoff error of an evaluation of an analytic first derivative [nondim]; this is
!! 1000 ulp, which allows for the cancellations in the many-term fits.
real, parameter :: deriv_round = 1000.0 * epsilon(1.0) ! The relative derivative roundoff [nondim]

contains

!> Collect the equation of state property tests.
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("all EOS: drho_dT, drho_dS and drho_dp vs finite differences", test_first_derivs_fd), &
    new_unittest("all EOS: second derivatives vs finite differences of first derivatives", test_second_derivs_fd), &
    new_unittest("all EOS: specific volume is the inverse of density", test_spv_vs_rho), &
    new_unittest("all EOS: specific volume derivatives vs -drho/rho^2", test_spv_derivs), &
    new_unittest("all EOS: calculate_compress is consistent with density and drho_dp", test_compress), &
    new_unittest("all EOS: scalar, 1-d and index-range interfaces are bitwise identical", test_interfaces), &
    new_unittest("all EOS: reference density and specific volume offsets", test_reference_offsets), &
    new_unittest("all EOS: physically plausible density, sound speed and signs", test_physical_sanity), &
    new_unittest("all EOS: fit range and query functions", test_queries), &
    new_unittest("linear EOS: exact density and derivatives", test_linear_exact), &
    new_unittest("realistic EOS agree with each other", test_cross_eos_agreement), &
    new_unittest("analytic int_density_dz vs Gauss-Legendre quadrature", test_int_density_dz), &
    new_unittest("analytic int_spec_vol_dp vs Gauss-Legendre quadrature", test_int_spec_vol_dp), &
    new_unittest("Wright int_density_dz horizontal integrals and mass weighting", test_int_density_dz_horiz), &
    new_unittest("Wright int_spec_vol_dp horizontal integrals and mass weighting", test_int_spec_vol_dp_horiz), &
    new_unittest("linear int_spec_vol_dp horizontal integrals and mass weighting", test_linear_spec_vol_horiz), &
    new_unittest("all EOS: type-bound function and scalar forms", test_type_bound_forms), &
    new_unittest("Wright integrals: height of zero pressure shift invariance", test_int_density_dz_z0p), &
    new_unittest("Wright integrals: dimensional rescaling", test_int_rescaled), &
    new_unittest("all EOS: dimensional rescaling of point values", test_point_rescaled) ]
end subroutine collect_tests

!> Initialize an equation of state of a given form, using fixed coefficients if it is linear.
subroutine init_EOS(EOS, id)
  type(EOS_type), intent(inout) :: EOS !< The equation of state structure to set up
  integer,        intent(in)    :: id  !< The enumerated form of the equation of state

  call EOS_manual_init(EOS, form_of_EOS=id, EOS_quadrature=.false., &
                       Rho_T0_S0=1000.0, drho_dT=-0.25, dRho_dS=0.75, dRho_dp=5.0e-7)
end subroutine init_EOS

!> A label that describes an equation of state and test point, for use in failure messages.
function pt_label(id, T, S, p, what) result(label)
  integer,          intent(in) :: id   !< The enumerated form of the equation of state
  real,             intent(in) :: T    !< Temperature [degC]
  real,             intent(in) :: S    !< Salinity [ppt]
  real,             intent(in) :: p    !< Pressure [Pa]
  character(len=*), intent(in) :: what !< The quantity being checked
  character(len=:), allocatable :: label !< The label

  character(len=120) :: buf ! A buffer for the formatted label

  write(buf, '(a," ",a," at T=",f6.2,", S=",f6.2,", p=",es10.3)') trim(get_EOS_name(id)), what, T, S, p
  label = trim(buf)
end function pt_label

!> Fourth-order centered finite difference estimate of the first derivative of a function from
!! its values at five equally spaced points.
real function fd4(f, h)
  real, intent(in) :: f(-2:2) !< The function at 5 equally spaced points centered on the test point [A]
  real, intent(in) :: h       !< The spacing of the points [B]

  fd4 = ((f(-2) - f(2)) + 8.0*(f(1) - f(-1))) / (12.0*h)
end function fd4

!> Evaluate the density anomaly and its first derivatives on a 5-point stencil along one of the
!! three directions (1=T, 2=S, 3=p) away from a central point.
!!
!! The values are 1: rho - rho_ref0 [kg m-3], 2: drho_dT [kg m-3 degC-1], 3: drho_dS [kg m-3 ppt-1]
!! and 4: drho_dp [s2 m-2].
subroutine stencil(EOS, T0, S0, p0, dir, h, vals)
  type(EOS_type), intent(in)  :: EOS  !< The equation of state structure
  real,           intent(in)  :: T0   !< The central temperature [degC]
  real,           intent(in)  :: S0   !< The central salinity [ppt]
  real,           intent(in)  :: p0   !< The central pressure [Pa]
  integer,        intent(in)  :: dir  !< The direction of the stencil: 1=T, 2=S, 3=p
  real,           intent(in)  :: h    !< The spacing of the stencil in the units of the direction [various]
  real,           intent(out) :: vals(4,-2:2) !< The density anomaly and its first derivatives [various]

  real :: T, S, p, rho_tmp ! The perturbed temperature [degC], salinity [ppt], pressure [Pa] and a density [kg m-3]
  integer :: k

  do k=-2,2
    T = T0 ; S = S0 ; p = p0
    if (dir == 1) T = T0 + k*h
    if (dir == 2) S = S0 + k*h
    if (dir == 3) p = p0 + k*h
    call calculate_density(T, S, p, vals(1,k), EOS, rho_ref=rho_ref0)
    call calculate_density_derivs(T, S, p, vals(2,k), vals(3,k), EOS)
    call calculate_compress(T, S, p, rho_tmp, vals(4,k), EOS)
  enddo
end subroutine stencil

!> Check that the analytic first derivatives of density agree with centered finite differences.
!!
!! Tolerance: the truncation error of the 4th-order stencil is bounded by fd_trunc times the
!! derivative, and the roundoff error of the stencil is 1.5 times (the sum of the weights (1 + 8 + 8
!! + 1)/12 = 1.5) the roundoff error of a single density anomaly divided by the spacing.
subroutine test_first_derivs_fd(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(EOS_type) :: EOS ! The equation of state structure
  real :: vals(4,-2:2) ! The density anomaly and its derivatives on a stencil [various]
  real :: tol ! The tolerance for a check [various]
  integer :: n, ip

  do n=1,size(list_of_EOS) ; do ip=1,n_test_pts
    call init_EOS(EOS, list_of_EOS(n))

    call stencil(EOS, T_pts(ip), S_pts(ip), p_pts(ip), 1, dT_fd, vals)
    tol = fd_trunc*abs(vals(2,0)) + 1.5*rho_round/dT_fd
    call check_real(error, fd4(vals(1,:), dT_fd), vals(2,0), thr=tol, &
          more=pt_label(list_of_EOS(n), T_pts(ip), S_pts(ip), p_pts(ip), "drho_dT vs finite difference"))

    call stencil(EOS, T_pts(ip), S_pts(ip), p_pts(ip), 2, dS_fd, vals)
    tol = fd_trunc*abs(vals(3,0)) + 1.5*rho_round/dS_fd
    call check_real(error, fd4(vals(1,:), dS_fd), vals(3,0), thr=tol, &
          more=pt_label(list_of_EOS(n), T_pts(ip), S_pts(ip), p_pts(ip), "drho_dS vs finite difference"))

    call stencil(EOS, T_pts(ip), S_pts(ip), p_pts(ip), 3, dp_fd, vals)
    tol = fd_trunc*abs(vals(4,0)) + 1.5*rho_round/dp_fd
    call check_real(error, fd4(vals(1,:), dp_fd), vals(4,0), thr=tol, &
          more=pt_label(list_of_EOS(n), T_pts(ip), S_pts(ip), p_pts(ip), "drho_dp vs finite difference"))
  enddo ; enddo
end subroutine test_first_derivs_fd

!> Check that every analytic second derivative of density agrees with finite differences of the
!! first derivatives, using two different (independent) first derivatives for each mixed derivative
!! so that the symmetry of the Hessian is also verified.
!!
!! Tolerance: as for the first derivatives, but the roundoff in the stencil is that of the first
!! derivative (deriv_round times the largest magnitude on the stencil) divided by the spacing.
subroutine test_second_derivs_fd(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(EOS_type) :: EOS ! The equation of state structure
  real :: vT(4,-2:2), vS(4,-2:2), vP(4,-2:2) ! The density anomaly [kg m-3] and its derivatives on stencils
                      ! in T, S and p [various]
  real :: d_SS, d_ST, d_TT, d_SP, d_TP ! The second derivatives of density [various]
  real :: T, S, p ! The test point [degC], [ppt], [Pa]
  integer :: n, ip

  do n=1,size(list_of_EOS) ; do ip=1,n_test_pts
    T = T_pts(ip) ; S = S_pts(ip) ; p = p_pts(ip)
    call init_EOS(EOS, list_of_EOS(n))
    call calculate_density_second_derivs(T, S, p, d_SS, d_ST, d_TT, d_SP, d_TP, EOS)
    call stencil(EOS, T, S, p, 1, dT_fd, vT)
    call stencil(EOS, T, S, p, 2, dS_fd, vS)
    call stencil(EOS, T, S, p, 3, dp_fd, vP)

    call check_fd_second(error, d_TT, fd4(vT(2,:), dT_fd), dT_fd, vT(2,:), &
                         pt_label(list_of_EOS(n), T, S, p, "drho_dT_dT vs FD in T of drho_dT"))
    call check_fd_second(error, d_SS, fd4(vS(3,:), dS_fd), dS_fd, vS(3,:), &
                         pt_label(list_of_EOS(n), T, S, p, "drho_dS_dS vs FD in S of drho_dS"))
    call check_fd_second(error, d_ST, fd4(vT(3,:), dT_fd), dT_fd, vT(3,:), &
                         pt_label(list_of_EOS(n), T, S, p, "drho_dS_dT vs FD in T of drho_dS"))
    call check_fd_second(error, d_ST, fd4(vS(2,:), dS_fd), dS_fd, vS(2,:), &
                         pt_label(list_of_EOS(n), T, S, p, "drho_dS_dT vs FD in S of drho_dT"))
    call check_fd_second(error, d_TP, fd4(vT(4,:), dT_fd), dT_fd, vT(4,:), &
                         pt_label(list_of_EOS(n), T, S, p, "drho_dT_dP vs FD in T of drho_dp"))
    call check_fd_second(error, d_TP, fd4(vP(2,:), dp_fd), dp_fd, vP(2,:), &
                         pt_label(list_of_EOS(n), T, S, p, "drho_dT_dP vs FD in p of drho_dT"))
    ! The GSW-Fortran second derivative of TEOS10 specific volume with respect to S and p is missing
    ! a division by the square root of the offset salinity (github.com/TEOS-10/GSW-Fortran/issues/26),
    ! so drho_dS_dP is not checked for TEOS10, as in the legacy tests.
    if (list_of_EOS(n) /= EOS_TEOS10) then
      call check_fd_second(error, d_SP, fd4(vS(4,:), dS_fd), dS_fd, vS(4,:), &
                           pt_label(list_of_EOS(n), T, S, p, "drho_dS_dP vs FD in S of drho_dp"))
      call check_fd_second(error, d_SP, fd4(vP(3,:), dp_fd), dp_fd, vP(3,:), &
                           pt_label(list_of_EOS(n), T, S, p, "drho_dS_dP vs FD in p of drho_dS"))
    endif
  enddo ; enddo
end subroutine test_second_derivs_fd

!> Check one second derivative against a finite difference estimate of it
subroutine check_fd_second(error, d2, d2_fd, h, first_derivs, label)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures
  real,             intent(in) :: d2    !< The analytic second derivative [A]
  real,             intent(in) :: d2_fd !< The finite difference estimate of the second derivative [A]
  real,             intent(in) :: h     !< The spacing of the finite difference stencil [B]
  real,             intent(in) :: first_derivs(-2:2) !< The first derivatives on the stencil [A B]
  character(len=*), intent(in) :: label !< A description of the check

  real :: tol ! The tolerance for the check [A]

  tol = fd_trunc*abs(d2) + 1.5*deriv_round*maxval(abs(first_derivs))/h
  call check_real(error, d2_fd, d2, thr=tol, more=label)
end subroutine check_fd_second

!> Check that specific volume is the inverse of density.
!!
!! The tolerance of 1000 ulp is that of the existing consistency tests, as the two quantities
!! are evaluated from different expressions for several of the equations of state.
subroutine test_spv_vs_rho(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(EOS_type) :: EOS ! The equation of state structure
  real :: rho, spv ! The density [kg m-3] and specific volume [m3 kg-1]
  integer :: n, ip

  do n=1,size(list_of_EOS) ; do ip=1,n_test_pts
    call init_EOS(EOS, list_of_EOS(n))
    call calculate_density(T_pts(ip), S_pts(ip), p_pts(ip), rho, EOS)
    call calculate_spec_vol(T_pts(ip), S_pts(ip), p_pts(ip), spv, EOS)
    call check_real(error, rho*spv, 1.0, thr=1000.0*epsilon(1.0), &
          more=pt_label(list_of_EOS(n), T_pts(ip), S_pts(ip), p_pts(ip), "rho * specific_volume"))
  enddo ; enddo
end subroutine test_spv_vs_rho

!> Check that the derivatives of specific volume are -(1/rho^2) times those of density.
!!
!! The tolerance of 1e-12 of the derivative (~4500 ulp, with observed differences of ~1e-15)
!! covers the different algebraic forms used, as the specific-volume based equations of state work
!! from derivatives of specific volume and the others from density.
subroutine test_spv_derivs(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(EOS_type) :: EOS ! The equation of state structure
  real :: rho, drho_dT, drho_dS ! The density [kg m-3] and its derivatives [kg m-3 degC-1], [kg m-3 ppt-1]
  real :: dSV_dT(1), dSV_dS(1) ! The derivatives of specific volume [m3 kg-1 degC-1], [m3 kg-1 ppt-1]
  real :: T(1), S(1), p(1) ! The test point in arrays [degC], [ppt], [Pa]
  real :: expect ! The expected value [A]
  integer :: n, ip

  do n=1,size(list_of_EOS) ; do ip=1,n_test_pts
    call init_EOS(EOS, list_of_EOS(n))
    T(1) = T_pts(ip) ; S(1) = S_pts(ip) ; p(1) = p_pts(ip)
    call calculate_density(T(1), S(1), p(1), rho, EOS)
    call calculate_density_derivs(T(1), S(1), p(1), drho_dT, drho_dS, EOS)
    call calculate_specific_vol_derivs(T, S, p, dSV_dT, dSV_dS, EOS)

    expect = -drho_dT / rho**2
    call check_real(error, dSV_dT(1), expect, thr=1.0e-12*abs(expect), &
          more=pt_label(list_of_EOS(n), T(1), S(1), p(1), "dSV_dT vs -drho_dT/rho^2"))
    expect = -drho_dS / rho**2
    call check_real(error, dSV_dS(1), expect, thr=1.0e-12*abs(expect), &
          more=pt_label(list_of_EOS(n), T(1), S(1), p(1), "dSV_dS vs -drho_dS/rho^2"))
  enddo ; enddo
end subroutine test_spv_derivs

!> Check that calculate_compress returns the same density as calculate_density and a drho_dp that
!! is the pressure derivative of density, via a finite difference estimate.
!!
!! The tolerances on density are 1000 ulp as the code paths for the two are different for some
!! equations of state.
subroutine test_compress(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(EOS_type) :: EOS ! The equation of state structure
  real :: rho, rho_c, drho_dp ! The density from calculate_density and calculate_compress [kg m-3] and
                              ! the compressibility from calculate_compress [s2 m-2]
  real :: vals(4,-2:2) ! The density anomaly and its derivatives on a stencil in pressure [various]
  real :: tol ! The tolerance for a check [various]
  integer :: n, ip

  do n=1,size(list_of_EOS) ; do ip=1,n_test_pts
    call init_EOS(EOS, list_of_EOS(n))
    call calculate_density(T_pts(ip), S_pts(ip), p_pts(ip), rho, EOS)
    call calculate_compress(T_pts(ip), S_pts(ip), p_pts(ip), rho_c, drho_dp, EOS)
    call check_real(error, rho_c, rho, thr=1000.0*epsilon(1.0)*rho, &
          more=pt_label(list_of_EOS(n), T_pts(ip), S_pts(ip), p_pts(ip), "compress density vs density"))

    call stencil(EOS, T_pts(ip), S_pts(ip), p_pts(ip), 3, dp_fd, vals)
    tol = fd_trunc*abs(drho_dp) + 1.5*rho_round/dp_fd
    call check_real(error, fd4(vals(1,:), dp_fd), drho_dp, thr=tol, &
          more=pt_label(list_of_EOS(n), T_pts(ip), S_pts(ip), p_pts(ip), "compress drho_dp vs finite difference"))
  enddo ; enddo
end subroutine test_compress

!> Check that the scalar, 1-d array and index-range versions of each routine in MOM_EOS return
!! bitwise identical results (the tolerance is zero).
subroutine test_interfaces(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(EOS_type) :: EOS ! The equation of state structure
  integer, parameter :: np = 5 ! The size of the test arrays [nondim]
  real, parameter :: sentinel = -987.0 ! A value that marks array elements that are not set [various]
  real :: T(np), S(np), p(np) ! The test points [degC], [ppt], [Pa]
  real :: rho(np), spv(np), drdT(np), drdS(np), dsT(np), dsS(np) ! 1-d results (full arrays) [various]
  real :: rhoD(np), spvD(np), drdTD(np), drdSD(np), dsTD(np), dsSD(np) ! 1-d results with a dom [various]
  real :: d2(5,np), d2D(5,np) ! The five second derivatives for full arrays and with dom [various]
  real :: cr(np), cdp(np), crD(np), cdpD(np) ! Compress results for full arrays and with dom [various]
  real :: r1, s1, a1, b1, c1, d1, e1, f1 ! Scalar results [various]
  integer :: dom(2) ! The index range used [nondim]
  integer :: n, k
  character(len=120) :: lab ! A label

  dom = (/ 2, 4 /)
  T = (/ T_pts(1), T_pts(2), T_pts(3), 8.0, 20.0 /)
  S = (/ S_pts(1), S_pts(2), S_pts(3), 33.0, 35.5 /)
  p = (/ p_pts(1), p_pts(2), p_pts(3), 1.0e6, 3.0e7 /)

  do n=1,size(list_of_EOS)
    call init_EOS(EOS, list_of_EOS(n))
    rho = 0.0 ; spv = 0.0 ; drdT = 0.0 ; drdS = 0.0 ; dsT = 0.0 ; dsS = 0.0 ; cr = 0.0 ; cdp = 0.0
    d2 = 0.0
    rhoD = sentinel ; spvD = sentinel ; drdTD = sentinel ; drdSD = sentinel ; dsTD = sentinel ; dsSD = sentinel
    crD = sentinel ; cdpD = sentinel ; d2D = sentinel

    call calculate_density(T, S, p, rho, EOS)
    call calculate_spec_vol(T, S, p, spv, EOS)
    call calculate_density_derivs(T, S, p, drdT, drdS, EOS)
    call calculate_specific_vol_derivs(T, S, p, dsT, dsS, EOS)
    call calculate_density_second_derivs(T, S, p, d2(1,:), d2(2,:), d2(3,:), d2(4,:), d2(5,:), EOS)
    call calculate_compress(T, S, p, cr, cdp, EOS)

    call calculate_density(T, S, p, rhoD, EOS, dom=dom)
    call calculate_spec_vol(T, S, p, spvD, EOS, dom=dom)
    call calculate_density_derivs(T, S, p, drdTD, drdSD, EOS, dom=dom)
    call calculate_specific_vol_derivs(T, S, p, dsTD, dsSD, EOS, dom=dom)
    call calculate_density_second_derivs(T, S, p, d2D(1,:), d2D(2,:), d2D(3,:), d2D(4,:), d2D(5,:), EOS, dom=dom)
    call calculate_compress(T, S, p, crD, cdpD, EOS, dom=dom)

    ! The scalar, array and domain interfaces evaluate the same expressions, so they agree to the default relative
    ! tolerance of a few ulp, which allows a compiler to evaluate a vector loop in another order.
    do k=1,np
      call calculate_density(T(k), S(k), p(k), r1, EOS)
      call calculate_spec_vol(T(k), S(k), p(k), s1, EOS)
      call calculate_density_derivs(T(k), S(k), p(k), a1, b1, EOS)
      call calculate_compress(T(k), S(k), p(k), c1, d1, EOS)
      write(lab, '(a," scalar vs array, point ",i0)') trim(get_EOS_name(list_of_EOS(n))), k
      call check_real(error, rho(k), r1, more=trim(lab)//" density")
      call check_real(error, spv(k), s1, more=trim(lab)//" spec_vol")
      call check_real(error, drdT(k), a1, more=trim(lab)//" drho_dT")
      call check_real(error, drdS(k), b1, more=trim(lab)//" drho_dS")
      call check_real(error, cr(k), c1, more=trim(lab)//" compress rho")
      call check_real(error, cdp(k), d1, more=trim(lab)//" compress drho_dp")
      call calculate_density_second_derivs(T(k), S(k), p(k), a1, b1, c1, e1, f1, EOS)
      call check_real(error, d2(1,k), a1, more=trim(lab)//" drho_dS_dS")
      call check_real(error, d2(2,k), b1, more=trim(lab)//" drho_dS_dT")
      call check_real(error, d2(3,k), c1, more=trim(lab)//" drho_dT_dT")
      call check_real(error, d2(4,k), e1, more=trim(lab)//" drho_dS_dP")
      call check_real(error, d2(5,k), f1, more=trim(lab)//" drho_dT_dP")
      ! The elemental density function must also match
      call check_real(error, calculate_density_elem(EOS, T(k), S(k), p(k)), r1, &
                      more=trim(lab)//" elemental density")

      ! With dom, points inside the range are identical to the full-array values and points outside
      ! the range are untouched.
      write(lab, '(a," dom=[2,4] vs full array, point ",i0)') trim(get_EOS_name(list_of_EOS(n))), k
      if ((k >= dom(1)) .and. (k <= dom(2))) then
        call check_real(error, rhoD(k), rho(k), more=trim(lab)//" density")
        call check_real(error, spvD(k), spv(k), more=trim(lab)//" spec_vol")
        call check_real(error, drdTD(k), drdT(k), more=trim(lab)//" drho_dT")
        call check_real(error, drdSD(k), drdS(k), more=trim(lab)//" drho_dS")
        call check_real(error, dsTD(k), dsT(k), more=trim(lab)//" dSV_dT")
        call check_real(error, dsSD(k), dsS(k), more=trim(lab)//" dSV_dS")
        call check_real(error, crD(k), cr(k), more=trim(lab)//" compress rho")
        call check_real(error, cdpD(k), cdp(k), more=trim(lab)//" compress drho_dp")
        call check_real(error, d2D(1,k), d2(1,k), more=trim(lab)//" drho_dS_dS")
        call check_real(error, d2D(5,k), d2(5,k), more=trim(lab)//" drho_dT_dP")
      else
        call check_real(error, rhoD(k), sentinel, more=trim(lab)//" density untouched")
        call check_real(error, spvD(k), sentinel, more=trim(lab)//" spec_vol untouched")
        call check_real(error, drdTD(k), sentinel, more=trim(lab)//" drho_dT untouched")
        call check_real(error, cdpD(k), sentinel, more=trim(lab)//" compress drho_dp untouched")
        call check_real(error, d2D(3,k), sentinel, more=trim(lab)//" drho_dT_dT untouched")
      endif
    enddo
  enddo
end subroutine test_interfaces

!> Check that density(rho_ref) = density - rho_ref and spec_vol(spv_ref) = spec_vol - spv_ref.
!!
!! The tolerance of 1000 ulp of the full density is that of the existing consistency tests, since
!! the anomaly may be evaluated with a different order of operations than the full density.  For
!! specific volume the tolerance is 1000 ulp of the specific volume.
subroutine test_reference_offsets(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(EOS_type) :: EOS ! The equation of state structure
  real :: rho, rho_a, spv, spv_a ! Full and anomaly versions of density [kg m-3] and specific volume [m3 kg-1]
  real :: spv_ref ! The reference specific volume [m3 kg-1]
  integer :: n, ip

  spv_ref = 1.0 / 1027.0
  do n=1,size(list_of_EOS) ; do ip=1,n_test_pts
    call init_EOS(EOS, list_of_EOS(n))
    call calculate_density(T_pts(ip), S_pts(ip), p_pts(ip), rho, EOS)
    call calculate_density(T_pts(ip), S_pts(ip), p_pts(ip), rho_a, EOS, rho_ref=1027.0)
    call check_real(error, rho_a, rho - 1027.0, thr=1000.0*epsilon(1.0)*rho, &
          more=pt_label(list_of_EOS(n), T_pts(ip), S_pts(ip), p_pts(ip), "density(rho_ref) vs density - rho_ref"))
    call calculate_spec_vol(T_pts(ip), S_pts(ip), p_pts(ip), spv, EOS)
    call calculate_spec_vol(T_pts(ip), S_pts(ip), p_pts(ip), spv_a, EOS, spv_ref=spv_ref)
    call check_real(error, spv_a, spv - spv_ref, thr=1000.0*epsilon(1.0)*spv, &
          more=pt_label(list_of_EOS(n), T_pts(ip), S_pts(ip), p_pts(ip), "spec_vol(spv_ref) vs spec_vol - spv_ref"))
  enddo ; enddo
end subroutine test_reference_offsets

!> Check that the densities, sound speeds and signs of the derivatives are physically plausible.
!!
!! At these open-ocean points, density is between 1020 and 1060 kg m-3, the sound speed
!! 1/sqrt(drho_dp) is between 1400 and 1700 m s-1 (the sound speed is
!! ~1600 m s-1 at 25 degC and 4000 dbar), increasing salinity increases density (the
!! haline contraction is positive) and the density increases with pressure.  Temperature
!! expansion is only checked to be negative at the warmest point (25 degC) where it is always
!! negative; at 3 degC it is small and its sign depends on the form of the equation of state and
!! the pressure.
subroutine test_physical_sanity(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(EOS_type) :: EOS ! The equation of state structure
  real :: rho, drho_dT, drho_dS, drho_dp ! The density and its derivatives [kg m-3], [kg m-3 degC-1],
                                         ! [kg m-3 ppt-1], [s2 m-2]
  integer :: n, ip

  do n=1,size(list_of_EOS) ; do ip=1,n_test_pts
    call init_EOS(EOS, list_of_EOS(n))
    call calculate_density_derivs(T_pts(ip), S_pts(ip), p_pts(ip), drho_dT, drho_dS, EOS)
    call calculate_compress(T_pts(ip), S_pts(ip), p_pts(ip), rho, drho_dp, EOS)
    call check(error, (rho > 1020.0) .and. (rho < 1060.0), "density out of range", &
               more=pt_label(list_of_EOS(n), T_pts(ip), S_pts(ip), p_pts(ip), "density"))
    call check(error, (drho_dp > 0.0) .and. (1.0/sqrt(drho_dp) > 1400.0) .and. (1.0/sqrt(drho_dp) < 1700.0), &
               "sound speed out of range", &
               more=pt_label(list_of_EOS(n), T_pts(ip), S_pts(ip), p_pts(ip), "1/sqrt(drho_dp)"))
    call check(error, drho_dS > 0.0, "drho_dS is not positive", &
               more=pt_label(list_of_EOS(n), T_pts(ip), S_pts(ip), p_pts(ip), "drho_dS"))
    if (T_pts(ip) > 20.0) then
      call check(error, drho_dT < 0.0, "drho_dT is not negative", &
                 more=pt_label(list_of_EOS(n), T_pts(ip), S_pts(ip), p_pts(ip), "drho_dT"))
    endif
  enddo ; enddo
end subroutine test_physical_sanity

!> Check the query functions and the fit ranges.
subroutine test_queries(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(EOS_type) :: EOS ! The equation of state structure
  type(hor_index_type) :: HI ! A horizontal index type with only the index bounds set
  character(len=16) :: expected_name(9) ! The names of the EOS, in the order of list_of_EOS
  real :: Tmin, Tmax, Smin, Smax, pmin, pmax ! The fit ranges [degC], [ppt], [Pa]
  integer :: dom(2) ! The EOS index domain [nondim]
  integer :: n, ip

  expected_name = (/ "LINEAR        ", "UNESCO        ", "WRIGHT        ", "WRIGHT_FULL   ", "WRIGHT_REDUCED", &
                     "TEOS10        ", "ROQUET_RHO    ", "ROQUET_SPV    ", "JACKETT_06    " /)

  do n=1,size(list_of_EOS)
    call init_EOS(EOS, list_of_EOS(n))
    call check(error, trim(get_EOS_name(list_of_EOS(n))) == trim(expected_name(n)), "Wrong EOS name", &
               more="got "//trim(get_EOS_name(list_of_EOS(n)))//", expected "//trim(expected_name(n)))
    call check(error, query_compressible(EOS), "EOS should be compressible by default", &
               more=trim(expected_name(n)))
    call check(error, .not.EOS_quadrature(EOS), "EOS_quadrature should be false as set", more=trim(expected_name(n)))

    call EOS_fit_range(EOS, Tmin, Tmax, Smin, Smax, pmin, pmax)
    call check(error, (Tmin < Tmax) .and. (Smin < Smax) .and. (pmin < pmax), "Empty fit range", &
               more=trim(expected_name(n)))
    do ip=1,n_test_pts
      call check(error, (T_pts(ip) >= Tmin) .and. (T_pts(ip) <= Tmax) .and. (S_pts(ip) >= Smin) .and. &
                      (S_pts(ip) <= Smax) .and. (p_pts(ip) >= pmin) .and. (p_pts(ip) <= pmax), &
                 "Test point outside of the fit range", &
                 more=pt_label(list_of_EOS(n), T_pts(ip), S_pts(ip), p_pts(ip), "fit range"))
    enddo
  enddo

  call init_EOS(EOS, EOS_WRIGHT_FULL)
  call EOS_manual_init(EOS, Compressible=.false., EOS_quadrature=.true.)
  call check(error, .not.query_compressible(EOS), "Compressible=.false. is not reported", more="query_compressible")
  call check(error, EOS_quadrature(EOS), "EOS_quadrature=.true. is not reported", more="EOS_quadrature")

  ! EOS_domain: HI%isc - (HI%isd-1) - halo etc.
  HI%isd = 1 ; HI%isc = 4 ; HI%iec = 9 ; HI%ied = 12
  dom = EOS_domain(HI)
  call check(error, dom(1) == 4, "EOS_domain start index", more="EOS_domain(HI)")
  call check(error, dom(2) == 9, "EOS_domain end index", more="EOS_domain(HI)")
  dom = EOS_domain(HI, halo=2)
  call check(error, (dom(1) == 2) .and. (dom(2) == 11), "EOS_domain with a halo of 2 should be [2,11]", &
             more="EOS_domain(HI, halo=2)")
end subroutine test_queries

!> Check the linear equation of state against its exact analytic form.
!!
!! With R0, a, b and c for Rho_T0_S0, dRho_dT, dRho_dS and dRho_dp, rho = R0 + a*T + b*S + c*p.  The
!! derivatives are the coefficients and are returned exactly, all second derivatives are exactly
!! zero, and the density is a sum of products that is accurate to a few ulp.
subroutine test_linear_exact(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(EOS_type) :: EOS ! The equation of state structure
  real, parameter :: R0 = 1000.0, a = -0.25, b = 0.75, c = 5.0e-7 ! The density at (0,0,0) [kg m-3] and the
                           ! derivatives with T [kg m-3 degC-1], S [kg m-3 ppt-1] and p [s2 m-2]
  real :: rho, rho_exact, drho_dT, drho_dS, drho_dp, rho_c ! Calculated and expected values [various]
  real :: dSS, dST, dTT, dSP, dTP ! Second derivatives [various]
  real :: dSV_dT(1), dSV_dS(1) ! Specific volume derivatives [m3 kg-1 degC-1], [m3 kg-1 ppt-1]
  integer :: ip

  call init_EOS(EOS, EOS_LINEAR)
  do ip=1,n_test_pts
    rho_exact = ((R0 + a*T_pts(ip)) + b*S_pts(ip)) + c*p_pts(ip)
    call calculate_density(T_pts(ip), S_pts(ip), p_pts(ip), rho, EOS)
    call check_real(error, rho, rho_exact, thr=4.0*epsilon(1.0)*rho_exact, &
                    more=pt_label(EOS_LINEAR, T_pts(ip), S_pts(ip), p_pts(ip), "density"))
    call calculate_density_derivs(T_pts(ip), S_pts(ip), p_pts(ip), drho_dT, drho_dS, EOS)
    call check_real(error, drho_dT, a, thr=0.0, more="linear drho_dT")
    call check_real(error, drho_dS, b, thr=0.0, more="linear drho_dS")
    call calculate_compress(T_pts(ip), S_pts(ip), p_pts(ip), rho_c, drho_dp, EOS)
    call check_real(error, drho_dp, c, thr=0.0, more="linear drho_dp")
    call calculate_density_second_derivs(T_pts(ip), S_pts(ip), p_pts(ip), dSS, dST, dTT, dSP, dTP, EOS)
    call check_real(error, dSS, 0.0, thr=0.0, more="linear drho_dS_dS")
    call check_real(error, dST, 0.0, thr=0.0, more="linear drho_dS_dT")
    call check_real(error, dTT, 0.0, thr=0.0, more="linear drho_dT_dT")
    call check_real(error, dSP, 0.0, thr=0.0, more="linear drho_dS_dP")
    call check_real(error, dTP, 0.0, thr=0.0, more="linear drho_dT_dP")
    call calculate_specific_vol_derivs((/ T_pts(ip) /), (/ S_pts(ip) /), (/ p_pts(ip) /), dSV_dT, dSV_dS, EOS)
    call check_real(error, dSV_dT(1), -a/rho_exact**2, thr=4.0*epsilon(1.0)*abs(a/rho_exact**2), &
                    more="linear dSV_dT")
    call check_real(error, dSV_dS(1), -b/rho_exact**2, thr=4.0*epsilon(1.0)*abs(b/rho_exact**2), &
                    more="linear dSV_dS")
  enddo
end subroutine test_linear_exact

!> Check that the realistic equations of state agree with each other.
!!
!! All of the non-linear equations of state are fits to the same seawater properties (UNESCO and
!! Jackett et al. use potential temperature, the others conservative temperature, which differs
!! from it by up to ~0.1 degC in the open ocean, which is up to ~0.03 kg m-3 in density), so they
!! should agree to within 1 kg m-3 at these points, and the two Roquet et al. (2015) forms, which
!! are fits to the same data in density and specific volume, should agree to within 1e-5 of the
!! density.  The Roquet pair and the two reduced/original Wright forms should be closer still.
subroutine test_cross_eos_agreement(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(EOS_type) :: EOS ! The equation of state structure
  real :: rho(size(list_of_EOS)) ! The densities from each EOS at a point [kg m-3]
  real :: ref ! The density of the UNESCO EOS at a point [kg m-3]
  integer :: n, ip, i_unesco, i_rr, i_rs, i_w, i_wr

  i_unesco = 2 ; i_w = 3 ; i_wr = 5 ; i_rr = 7 ; i_rs = 8
  do ip=1,n_test_pts
    do n=1,size(list_of_EOS)
      call init_EOS(EOS, list_of_EOS(n))
      call calculate_density(T_pts(ip), S_pts(ip), p_pts(ip), rho(n), EOS)
    enddo
    ref = rho(i_unesco)
    do n=1,size(list_of_EOS)
      if (list_of_EOS(n) == EOS_LINEAR) cycle
      call check_real(error, rho(n), ref, thr=1.0, &
            more=pt_label(list_of_EOS(n), T_pts(ip), S_pts(ip), p_pts(ip), "density vs UNESCO"))
    enddo
    call check_real(error, rho(i_rr), rho(i_rs), thr=1.0e-5*rho(i_rr), &
          more=pt_label(EOS_ROQUET_RHO, T_pts(ip), S_pts(ip), p_pts(ip), "density vs ROQUET_SPV"))
    call check_real(error, rho(i_w), rho(i_wr), thr=1000.0*epsilon(1.0)*rho(i_w), &
          more=pt_label(EOS_WRIGHT, T_pts(ip), S_pts(ip), p_pts(ip), "density vs WRIGHT_REDUCED"))
  enddo
end subroutine test_cross_eos_agreement

!> Set up a small horizontal index type that has a computational domain of 2x2 points inside a data
!! domain of 4x4 points, with symmetric memory for the vertex indices.
subroutine small_HI(HI)
  type(hor_index_type), intent(out) :: HI !< The horizontal index type

  HI%isd = 1 ; HI%isc = 2 ; HI%iec = 3 ; HI%ied = 4
  HI%jsd = 1 ; HI%jsc = 2 ; HI%jec = 3 ; HI%jed = 4
  HI%IsdB = 0 ; HI%IscB = 1 ; HI%IecB = 3 ; HI%IedB = 4
  HI%JsdB = 0 ; HI%JscB = 1 ; HI%JecB = 3 ; HI%JedB = 4
end subroutine small_HI

!> Return the nodes and weights of 5-point Gauss-Legendre quadrature over [a, b].
!! The rule is exact for polynomials of degree up to 9, and the equations of state are smooth over
!! the ~200 m or ~2e6 Pa layers used here (the scale for changes is ~1e9 Pa), so the quadrature
!! error is far below roundoff.
subroutine gl5_nodes(a, b, x, w)
  real, intent(in)  :: a    !< The start of the interval [A]
  real, intent(in)  :: b    !< The end of the interval [A]
  real, intent(out) :: x(5) !< The quadrature nodes in [a,b] [A]
  real, intent(out) :: w(5) !< The quadrature weights, which sum to b-a [A]

  real, parameter :: xn(5) = (/ -0.906179845938663992797626878299, -0.538469310105683091036314420700, 0.0, &
                                 0.538469310105683091036314420700,  0.906179845938663992797626878299 /) ! The
                                 ! nodes on [-1,1] [nondim]
  real, parameter :: wn(5) = (/ 0.236926885056189087514264040720, 0.478628670499366468041291514836, &
                                0.568888888888888888888888888889, 0.478628670499366468041291514836, &
                                0.236926885056189087514264040720 /) ! The weights on [-1,1] [nondim]

  x(:) = (0.5*(a+b)) + (0.5*(b-a))*xn(:)
  w(:) = (0.5*(b-a))*wn(:)
end subroutine gl5_nodes

!> Check the analytic integrals of density over the layer against quadrature.
!!
!! The Boussinesq integrals are dpa = g*Int_zb^zt (rho - rho_ref) dz and
!! intz_dpa = Int_zb^zt (Int_z^zt g (rho - rho_ref) dz') dz, with the pressure p = -rho_0 g z.
!! The routines are called through a hand-filled hor_index_type.  The tolerance is 1e-13 times the
!! scale g*rho_0*dz (or g*rho_0*dz**2 for intz_dpa), ~450 ulp, which allows for the cancellation of
!! the large rho_ref term in the analytic forms (the observed differences are below 1e-15).
!! The linear and the three Wright equations of state are the ones with analytic integrals.
subroutine test_int_density_dz(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(EOS_type) :: EOS ! The equation of state structure
  type(hor_index_type) :: HI ! The horizontal index type
  integer, parameter :: ids(4) = (/ EOS_LINEAR, EOS_WRIGHT, EOS_WRIGHT_FULL, EOS_WRIGHT_REDUCED /) ! The forms
                           ! of EOS that have analytic integrals
  real, dimension(4,4) :: T, S, z_t, z_b ! Temperature [degC], salinity [ppt], and the layer top and bottom
                           ! [m] in each column
  real, dimension(4,4) :: dpa, intz_dpa ! The analytic integrals [Pa] and [Pa m]
  real :: dpa_q, intz_q ! The quadrature estimates [Pa], [Pa m]
  real, parameter :: G_e = 9.8 ! The gravitational acceleration [m s-2]
  real, parameter :: rho_0 = 1035.0 ! The density used to calculate the pressure [kg m-3]
  real, parameter :: rho_ref = 1030.0 ! The reference density subtracted from the density [kg m-3]
  real :: xo(5), wo(5), xi(5), wi(5) ! Outer and inner quadrature nodes [m] and weights [m]
  real :: tol ! The tolerance for the checks [various]
  integer :: n, i, j, a, b

  call small_HI(HI)
  do j=1,4 ; do i=1,4
    T(i,j) = 4.0 + 3.0*i + 0.5*j ; S(i,j) = 33.0 + 0.4*i - 0.2*j
    z_t(i,j) = -(50.0 + 100.0*j + 10.0*i) ; z_b(i,j) = z_t(i,j) - (200.0 + 25.0*i)
  enddo ; enddo

  do n=1,size(ids)
    call init_EOS(EOS, ids(n))
    dpa(:,:) = 0.0 ; intz_dpa(:,:) = 0.0
    call analytic_int_density_dz(T, S, z_t, z_b, rho_ref, rho_0, G_e, HI, EOS, dpa, intz_dpa)
    do j=1,4 ; do i=1,4
      call gl5_nodes(z_b(i,j), z_t(i,j), xo, wo)
      dpa_q = 0.0 ; intz_q = 0.0
      do a=1,5
        dpa_q = dpa_q + wo(a) * G_e * rho_anom_z(EOS, T(i,j), S(i,j), xo(a))
        call gl5_nodes(xo(a), z_t(i,j), xi, wi)
        do b=1,5
          intz_q = intz_q + wo(a) * wi(b) * G_e * rho_anom_z(EOS, T(i,j), S(i,j), xi(b))
        enddo
      enddo
      tol = 1.0e-13 * G_e * rho_0 * (z_t(i,j) - z_b(i,j))
      call check_real(error, dpa(i,j), dpa_q, thr=tol, &
                      more=trim(get_EOS_name(ids(n)))//" analytic dpa vs quadrature")
      tol = 1.0e-13 * G_e * rho_0 * (z_t(i,j) - z_b(i,j))**2
      call check_real(error, intz_dpa(i,j), intz_q, thr=tol, &
                      more=trim(get_EOS_name(ids(n)))//" analytic intz_dpa vs quadrature")
    enddo ; enddo
  enddo

contains

  !> The density anomaly relative to rho_ref at a height z, where the pressure is -rho_0*G_e*z [kg m-3]
  real function rho_anom_z(EOS, T, S, z)
    type(EOS_type), intent(in) :: EOS !< The equation of state structure
    real,           intent(in) :: T   !< Temperature [degC]
    real,           intent(in) :: S   !< Salinity [ppt]
    real,           intent(in) :: z   !< Height [m]

    real :: rho ! The density anomaly [kg m-3]

    call calculate_density(T, S, -rho_0*G_e*z, rho, EOS, rho_ref=rho_ref)
    rho_anom_z = rho
  end function rho_anom_z
end subroutine test_int_density_dz

!> Check the analytic integrals of specific volume over the layer against quadrature.
!!
!! The non-Boussinesq integrals are dza = Int_pt^pb (alpha - alpha_ref) dp and
!! intp_dza = Int_pt^pb (Int_p^pb (alpha - alpha_ref) dp') dp.  The tolerance is 1e-13 of the scale
!! alpha*dp (or alpha*dp**2), as for the Boussinesq integrals.
subroutine test_int_spec_vol_dp(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(EOS_type) :: EOS ! The equation of state structure
  type(hor_index_type) :: HI ! The horizontal index type
  integer, parameter :: ids(4) = (/ EOS_LINEAR, EOS_WRIGHT, EOS_WRIGHT_FULL, EOS_WRIGHT_REDUCED /) ! The forms
                           ! of EOS that have analytic integrals
  real, dimension(4,4) :: T, S, p_t, p_b ! Temperature [degC], salinity [ppt], and the pressures at the layer
                           ! top and bottom [Pa] in each column
  real, dimension(4,4) :: dza, intp_dza ! The analytic integrals [m2 s-2] and [Pa m2 s-2]
  real :: dza_q, intp_q ! The quadrature estimates [m2 s-2], [Pa m2 s-2]
  real, parameter :: alpha_ref = 1.0/1030.0 ! The reference specific volume [m3 kg-1]
  real :: xo(5), wo(5), xi(5), wi(5) ! Outer and inner quadrature nodes [Pa] and weights [Pa]
  real :: tol ! The tolerance for the checks [various]
  integer :: n, i, j, a, b

  call small_HI(HI)
  do j=1,4 ; do i=1,4
    T(i,j) = 4.0 + 3.0*i + 0.5*j ; S(i,j) = 33.0 + 0.4*i - 0.2*j
    p_t(i,j) = 5.0e5 + 1.0e6*j + 1.0e5*i ; p_b(i,j) = p_t(i,j) + 2.0e6 + 2.5e5*i
  enddo ; enddo

  do n=1,size(ids)
    call init_EOS(EOS, ids(n))
    dza(:,:) = 0.0 ; intp_dza(:,:) = 0.0
    call analytic_int_specific_vol_dp(T, S, p_t, p_b, alpha_ref, HI, EOS, dza, intp_dza)
    ! The specific volume integrals are only set on the computational domain.
    do j=HI%jsc,HI%jec ; do i=HI%isc,HI%iec
      call gl5_nodes(p_t(i,j), p_b(i,j), xo, wo)
      dza_q = 0.0 ; intp_q = 0.0
      do a=1,5
        dza_q = dza_q + wo(a) * alpha_anom_p(EOS, T(i,j), S(i,j), xo(a))
        call gl5_nodes(xo(a), p_b(i,j), xi, wi)
        do b=1,5
          intp_q = intp_q + wo(a) * wi(b) * alpha_anom_p(EOS, T(i,j), S(i,j), xi(b))
        enddo
      enddo
      tol = 1.0e-13 * alpha_ref * (p_b(i,j) - p_t(i,j))
      call check_real(error, dza(i,j), dza_q, thr=tol, &
                      more=trim(get_EOS_name(ids(n)))//" analytic dza vs quadrature")
      tol = 1.0e-13 * alpha_ref * (p_b(i,j) - p_t(i,j))**2
      call check_real(error, intp_dza(i,j), intp_q, thr=tol, &
                      more=trim(get_EOS_name(ids(n)))//" analytic intp_dza vs quadrature")
    enddo ; enddo
  enddo

contains

  !> The specific volume anomaly relative to alpha_ref at pressure p [m3 kg-1]
  real function alpha_anom_p(EOS, T, S, p)
    type(EOS_type), intent(in) :: EOS !< The equation of state structure
    real,           intent(in) :: T   !< Temperature [degC]
    real,           intent(in) :: S   !< Salinity [ppt]
    real,           intent(in) :: p   !< Pressure [Pa]

    real :: spv ! The specific volume anomaly [m3 kg-1]

    call calculate_spec_vol(T, S, p, spv, EOS, spv_ref=alpha_ref)
    alpha_anom_p = spv
  end function alpha_anom_p
end subroutine test_int_spec_vol_dp

!> Fill the fields that are used to test the horizontal integrals.  The temperature is uniform so that the
!! Wright expressions, which are linear in salinity, can be evaluated exactly at interpolated salinities.
subroutine set_horiz_fields(T, S, z_t, z_b, p_t, p_b)
  real, dimension(4,4), intent(out) :: T   !< Temperature [degC]
  real, dimension(4,4), intent(out) :: S   !< Salinity [ppt]
  real, dimension(4,4), intent(out) :: z_t !< Layer top height [m]
  real, dimension(4,4), intent(out) :: z_b !< Layer bottom height [m]
  real, dimension(4,4), intent(out) :: p_t !< Layer top pressure [Pa]
  real, dimension(4,4), intent(out) :: p_b !< Layer bottom pressure [Pa]
  integer :: i, j

  do j=1,4 ; do i=1,4
    T(i,j) = 12.0 ; S(i,j) = 33.0 + (0.6*i + 0.45*j)
    z_t(i,j) = -(120.0 + (20.0*i + 15.0*j)) ; z_b(i,j) = z_t(i,j) - (180.0 + (30.0*i - 12.0*j))
    p_t(i,j) = 5.0e5 + (1.0e6*j + 1.2e5*i) ; p_b(i,j) = p_t(i,j) + (2.0e6 + (2.5e5*i - 1.0e5*j))
  enddo ; enddo
end subroutine set_horiz_fields

!> Return the thickness-weighting factors for the temperature and salinity interpolation in the horizontal
!! integrals, from the raw measure of the hydrostatic inconsistency [A], the layer thicknesses and the
!! neglible thickness [A].
subroutine horiz_weights(hWght0, hL0, hR0, h_neglect, wLL, wLR, wRL, wRR)
  real, intent(in)  :: hWght0    !< The raw measure of the inconsistency [A]
  real, intent(in)  :: hL0       !< The thickness of the left column [A]
  real, intent(in)  :: hR0       !< The thickness of the right column [A]
  real, intent(in)  :: h_neglect !< A negligible thickness [A]
  real, intent(out) :: wLL !< The weight of the left column at the left edge [nondim]
  real, intent(out) :: wLR !< The weight of the right column at the left edge [nondim]
  real, intent(out) :: wRL !< The weight of the left column at the right edge [nondim]
  real, intent(out) :: wRR !< The weight of the right column at the right edge [nondim]

  real :: hW, hL, hR, iDenom ! The weight measure, thicknesses [A] and the inverse of a denominator [A-2]

  hW = hWght0
  if (hW > 0.) then
    hL = hL0 + h_neglect ; hR = hR0 + h_neglect
    hW = hW * ((hL-hR)/(hL+hR))**2
    iDenom = 1.0 / ((hW*(hR + hL)) + (hL*hR))
    wLL = ((hW*hL) + (hR*hL)) * iDenom ; wLR = (hW*hR) * iDenom
    wRR = ((hW*hR) + (hR*hL)) * iDenom ; wRL = (hW*hL) * iDenom
  else
    wLL = 1.0 ; wLR = 0.0 ; wRR = 1.0 ; wRL = 0.0
  endif
end subroutine horiz_weights

!> The Boussinesq pressure anomaly integral across a layer of a single column [Pa].
function dpa_single(EOS, T, S, zt, zb, rho_ref, rho_0, G_e) result(dpa1)
  type(EOS_type), intent(in) :: EOS    !< The equation of state structure
  real,           intent(in) :: T      !< Temperature [degC]
  real,           intent(in) :: S      !< Salinity [ppt]
  real,           intent(in) :: zt     !< Layer top height [m]
  real,           intent(in) :: zb     !< Layer bottom height [m]
  real,           intent(in) :: rho_ref !< The reference density [kg m-3]
  real,           intent(in) :: rho_0  !< The Boussinesq density [kg m-3]
  real,           intent(in) :: G_e    !< The gravitational acceleration [m s-2]
  real :: dpa1 !< The pressure anomaly integral [Pa]

  type(hor_index_type) :: HI
  real, dimension(4,4) :: Ta, Sa, zta, zba, dpa ! Uniform fields [degC], [ppt], [m], [m], [Pa]

  call small_HI(HI)
  Ta(:,:) = T ; Sa(:,:) = S ; zta(:,:) = zt ; zba(:,:) = zb ; dpa(:,:) = 0.0
  call analytic_int_density_dz(Ta, Sa, zta, zba, rho_ref, rho_0, G_e, HI, EOS, dpa)
  dpa1 = dpa(2,2)
end function dpa_single

!> The specific volume geopotential anomaly integral across a layer of a single column [m2 s-2].
function dza_single(EOS, T, S, pt, pb, alpha_ref) result(dza1)
  type(EOS_type), intent(in) :: EOS !< The equation of state structure
  real,           intent(in) :: T   !< Temperature [degC]
  real,           intent(in) :: S   !< Salinity [ppt]
  real,           intent(in) :: pt  !< Layer top pressure [Pa]
  real,           intent(in) :: pb  !< Layer bottom pressure [Pa]
  real,           intent(in) :: alpha_ref !< The reference specific volume [m3 kg-1]
  real :: dza1 !< The geopotential anomaly integral [m2 s-2]

  type(hor_index_type) :: HI
  real, dimension(4,4) :: Ta, Sa, pta, pba, dza ! Uniform fields [degC], [ppt], [Pa], [Pa], [m2 s-2]

  call small_HI(HI)
  Ta(:,:) = T ; Sa(:,:) = S ; pta(:,:) = pt ; pba(:,:) = pb ; dza(:,:) = 0.0
  call analytic_int_specific_vol_dp(Ta, Sa, pta, pba, alpha_ref, HI, EOS, dza)
  dza1 = dza(2,2)
end function dza_single

!> Check the horizontal integrals of the Wright density integrals, including the mass weighted interpolation.
!!
!! Temperature is uniform and the Wright expressions are linear in salinity at fixed temperature, so the integrand
!! at each interior point of Boole's rule is the layer integral of a single column at the interpolated salinity,
!! layer top and layer bottom.  The expected values are Boole's rule applied to single-column integrals, with
!! interpolation weights calculated here from the definition of the mass weighting.
subroutine test_int_density_dz_horiz(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(EOS_type) :: EOS ! The equation of state structure
  type(hor_index_type) :: HI ! The horizontal index type
  integer, parameter :: ids(3) = (/ EOS_WRIGHT, EOS_WRIGHT_FULL, EOS_WRIGHT_REDUCED /) ! The Wright forms
  real, dimension(4,4) :: T, S, z_t, z_b, p_t, p_b ! The fields [degC], [ppt], [m], [m], [Pa], [Pa]
  real, dimension(4,4) :: dpa, intz_dpa, bathyT, SSH ! The integrals [Pa], [Pa m], depth of bathymetry and
                           ! sea surface height [m]
  real, dimension(0:4,4) :: intx_dpa ! The x integrals [Pa]
  real, dimension(4,0:4) :: inty_dpa ! The y integrals [Pa]
  real, parameter :: G_e = 9.8 ! The gravitational acceleration [m s-2]
  real, parameter :: rho_0 = 1035.0 ! The density used to calculate the pressure [kg m-3]
  real, parameter :: rho_ref = 1030.0 ! The reference density [kg m-3]
  real, parameter :: dz_neglect = 1.0e-3 ! A negligible thickness [m]
  real :: expect ! The expected integral [Pa]
  real :: hW ! The raw mass weighting measure [m]
  real :: tol ! The tolerance [Pa]
  integer :: n, mw, i, j

  call small_HI(HI)
  call set_horiz_fields(T, S, z_t, z_b, p_t, p_b)
  do j=1,4 ; do i=1,4 ; bathyT(i,j) = 5.0*i ; SSH(i,j) = -700.0 + 3.0*j ; enddo ; enddo

  do n=1,size(ids) ; do mw=0,3
    call EOS_manual_init(EOS, form_of_EOS=ids(n), EOS_quadrature=.false.)
    dpa(:,:) = 0.0 ; intz_dpa(:,:) = 0.0 ; intx_dpa(:,:) = 0.0 ; inty_dpa(:,:) = 0.0
    call analytic_int_density_dz(T, S, z_t, z_b, rho_ref, rho_0, G_e, HI, EOS, dpa, intz_dpa, intx_dpa, inty_dpa, &
                                 bathyT=bathyT, SSH=SSH, dz_neglect=dz_neglect, MassWghtInterp=mw)
    do j=HI%jsc,HI%jec ; do i=HI%IscB,HI%IecB
      hW = 0.0
      if (btest(mw,0)) hW = max(0., -bathyT(i,j)-z_t(i+1,j), -bathyT(i+1,j)-z_t(i,j))
      if (btest(mw,1)) hW = max(hW, z_b(i+1,j)-SSH(i,j), z_b(i,j)-SSH(i+1,j))
      expect = boole_dpa(S(i,j), S(i+1,j), z_t(i,j), z_t(i+1,j), z_b(i,j), z_b(i+1,j), hW)
      tol = 1.0e-12 * G_e * rho_0 * (z_t(i,j) - z_b(i,j))
      call check_real(error, intx_dpa(i,j), expect, thr=tol, &
                      more=trim(get_EOS_name(ids(n)))//" intx_dpa mass weighting "//to_string(mw))
    enddo ; enddo
    do j=HI%JscB,HI%JecB ; do i=HI%isc,HI%iec
      hW = 0.0
      if (btest(mw,0)) hW = max(0., -bathyT(i,j)-z_t(i,j+1), -bathyT(i,j+1)-z_t(i,j))
      if (btest(mw,1)) hW = max(hW, z_b(i,j+1)-SSH(i,j), z_b(i,j)-SSH(i,j+1))
      expect = boole_dpa(S(i,j), S(i,j+1), z_t(i,j), z_t(i,j+1), z_b(i,j), z_b(i,j+1), hW)
      tol = 1.0e-12 * G_e * rho_0 * (z_t(i,j) - z_b(i,j))
      call check_real(error, inty_dpa(i,j), expect, thr=tol, &
                      more=trim(get_EOS_name(ids(n)))//" inty_dpa mass weighting "//to_string(mw))
    enddo ; enddo
  enddo ; enddo

contains

  !> Boole's rule applied to the single-column integrals at the interpolated salinities and layer edges [Pa]
  real function boole_dpa(S_L, S_R, zt_L, zt_R, zb_L, zb_R, hW)
    real, intent(in) :: S_L  !< Salinity of the left column [ppt]
    real, intent(in) :: S_R  !< Salinity of the right column [ppt]
    real, intent(in) :: zt_L !< Layer top of the left column [m]
    real, intent(in) :: zt_R !< Layer top of the right column [m]
    real, intent(in) :: zb_L !< Layer bottom of the left column [m]
    real, intent(in) :: zb_R !< Layer bottom of the right column [m]
    real, intent(in) :: hW   !< The raw mass weighting measure [m]

    real :: wLL, wLR, wRL, wRR ! Weights [nondim]
    real :: wt_L, wt_R, wtT_L, wtT_R ! Linear weights and tracer weights [nondim]
    real :: v(5) ! The integrals at the five points [Pa]
    integer :: m

    call horiz_weights(hW, zt_L-zb_L, zt_R-zb_R, dz_neglect, wLL, wLR, wRL, wRR)
    v(1) = dpa_single(EOS, 12.0, S_L, zt_L, zb_L, rho_ref, rho_0, G_e)
    v(5) = dpa_single(EOS, 12.0, S_R, zt_R, zb_R, rho_ref, rho_0, G_e)
    do m=2,4
      wt_L = 0.25*real(5-m) ; wt_R = 1.0 - wt_L
      wtT_L = (wt_L*wLL) + (wt_R*wRL) ; wtT_R = (wt_L*wLR) + (wt_R*wRR)
      v(m) = dpa_single(EOS, 12.0, (wtT_L*S_L) + (wtT_R*S_R), (wt_L*zt_L) + (wt_R*zt_R), &
                        (wt_L*zb_L) + (wt_R*zb_R), rho_ref, rho_0, G_e)
    enddo
    boole_dpa = (7.0*(v(1)+v(5)) + 32.0*(v(2)+v(4)) + 12.0*v(3)) / 90.0
  end function boole_dpa
end subroutine test_int_density_dz_horiz

!> Check the horizontal integrals of the Wright specific volume integrals, including the mass weighted
!! interpolation, as for the density integrals.
!!
!! The y integrals do not use the mass weights in the Wright forms (MOM_EOS_Wright*.F90, inty_dza: the
!! interpolation uses wt_L and wt_R where the x integrals use wtT_L and wtT_R), so the y integrals are
!! only checked here without mass weighting.
subroutine test_int_spec_vol_dp_horiz(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(EOS_type) :: EOS ! The equation of state structure
  type(hor_index_type) :: HI ! The horizontal index type
  integer, parameter :: ids(3) = (/ EOS_WRIGHT, EOS_WRIGHT_FULL, EOS_WRIGHT_REDUCED /) ! The Wright forms
  real, dimension(4,4) :: T, S, z_t, z_b, p_t, p_b ! The fields [degC], [ppt], [m], [m], [Pa], [Pa]
  real, dimension(4,4) :: dza, intp_dza, bathyP, P_surf ! The integrals [m2 s-2], [Pa m2 s-2], bathymetric and
                           ! surface pressures [Pa]
  real, dimension(0:4,4) :: intx_dza ! The x integrals [m2 s-2]
  real, dimension(4,0:4) :: inty_dza ! The y integrals [m2 s-2]
  real, parameter :: alpha_ref = 1.0/1030.0 ! The reference specific volume [m3 kg-1]
  real, parameter :: dP_neglect = 1.0 ! A negligible pressure thickness [Pa]
  real :: expect ! The expected integral [m2 s-2]
  real :: hW ! The raw mass weighting measure [Pa]
  real :: tol ! The tolerance [m2 s-2]
  integer :: n, mw, i, j

  call small_HI(HI)
  call set_horiz_fields(T, S, z_t, z_b, p_t, p_b)
  do j=1,4 ; do i=1,4 ; bathyP(i,j) = 1.0e5*i ; P_surf(i,j) = 7.0e6 - 1.0e5*j ; enddo ; enddo

  do n=1,size(ids) ; do mw=0,3
    call EOS_manual_init(EOS, form_of_EOS=ids(n), EOS_quadrature=.false.)
    dza(:,:) = 0.0 ; intp_dza(:,:) = 0.0 ; intx_dza(:,:) = 0.0 ; inty_dza(:,:) = 0.0
    call analytic_int_specific_vol_dp(T, S, p_t, p_b, alpha_ref, HI, EOS, dza, intp_dza, intx_dza, inty_dza, &
                                      bathyP=bathyP, P_surf=P_surf, dP_tiny=dP_neglect, MassWghtInterp=mw)
    do j=HI%jsc,HI%jec ; do i=HI%IscB,HI%IecB
      hW = 0.0
      if (btest(mw,0)) hW = max(0., p_t(i+1,j)-bathyP(i,j), p_t(i,j)-bathyP(i+1,j))
      if (btest(mw,1)) hW = max(hW, P_surf(i,j)-p_b(i+1,j), P_surf(i+1,j)-p_b(i,j))
      expect = boole_dza(S(i,j), S(i+1,j), p_t(i,j), p_t(i+1,j), p_b(i,j), p_b(i+1,j), hW)
      tol = 1.0e-12 * alpha_ref * (p_b(i,j) - p_t(i,j))
      call check_real(error, intx_dza(i,j), expect, thr=tol, &
                      more=trim(get_EOS_name(ids(n)))//" intx_dza mass weighting "//to_string(mw))
    enddo ; enddo
    ! The y integrals are checked without mass weighting only (see the description of this test).
    if (mw == 0) then ; do j=HI%JscB,HI%JecB ; do i=HI%isc,HI%iec
      hW = 0.0
      if (btest(mw,0)) hW = max(0., p_t(i,j+1)-bathyP(i,j), p_t(i,j)-bathyP(i,j+1))
      if (btest(mw,1)) hW = max(hW, P_surf(i,j)-p_b(i,j+1), P_surf(i,j+1)-p_b(i,j))
      expect = boole_dza(S(i,j), S(i,j+1), p_t(i,j), p_t(i,j+1), p_b(i,j), p_b(i,j+1), hW)
      tol = 1.0e-12 * alpha_ref * (p_b(i,j) - p_t(i,j))
      call check_real(error, inty_dza(i,j), expect, thr=tol, &
                      more=trim(get_EOS_name(ids(n)))//" inty_dza, no mass weighting")
    enddo ; enddo ; endif
  enddo ; enddo

contains

  !> Boole's rule applied to the single-column integrals at the interpolated salinities and layer edges [m2 s-2]
  real function boole_dza(S_L, S_R, pt_L, pt_R, pb_L, pb_R, hW)
    real, intent(in) :: S_L  !< Salinity of the left column [ppt]
    real, intent(in) :: S_R  !< Salinity of the right column [ppt]
    real, intent(in) :: pt_L !< Layer top pressure of the left column [Pa]
    real, intent(in) :: pt_R !< Layer top pressure of the right column [Pa]
    real, intent(in) :: pb_L !< Layer bottom pressure of the left column [Pa]
    real, intent(in) :: pb_R !< Layer bottom pressure of the right column [Pa]
    real, intent(in) :: hW   !< The raw mass weighting measure [Pa]

    real :: wLL, wLR, wRL, wRR ! Weights [nondim]
    real :: wt_L, wt_R, wtT_L, wtT_R ! Linear weights and tracer weights [nondim]
    real :: v(5) ! The integrals at the five points [m2 s-2]
    integer :: m

    call horiz_weights(hW, pb_L-pt_L, pb_R-pt_R, dP_neglect, wLL, wLR, wRL, wRR)
    v(1) = dza_single(EOS, 12.0, S_L, pt_L, pb_L, alpha_ref)
    v(5) = dza_single(EOS, 12.0, S_R, pt_R, pb_R, alpha_ref)
    do m=2,4
      wt_L = 0.25*real(5-m) ; wt_R = 1.0 - wt_L
      wtT_L = (wt_L*wLL) + (wt_R*wRL) ; wtT_R = (wt_L*wLR) + (wt_R*wRR)
      v(m) = dza_single(EOS, 12.0, (wtT_L*S_L) + (wtT_R*S_R), (wt_L*pt_L) + (wt_R*pt_R), &
                        (wt_L*pb_L) + (wt_R*pb_R), alpha_ref)
    enddo
    boole_dza = (7.0*(v(1)+v(5)) + 32.0*(v(2)+v(4)) + 12.0*v(3)) / 90.0
  end function boole_dza
end subroutine test_int_spec_vol_dp_horiz

!> Check the horizontal specific volume integrals of the linear equation of state, including the mass weighted
!! interpolation in both directions.  The expected values are Boole's rule applied to the point integrals
!! alpha_anom * dp, where alpha_anom is evaluated at the interpolated temperature, salinity and layer mean pressure
!! (or, when there is no mass weighting, Simpson-like weights of the end values), written out here from the
!! definition of the linear density.
subroutine test_linear_spec_vol_horiz(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(EOS_type) :: EOS ! The equation of state structure
  type(hor_index_type) :: HI ! The horizontal index type
  real, dimension(4,4) :: T, S, z_t, z_b, p_t, p_b ! The fields [degC], [ppt], [m], [m], [Pa], [Pa]
  real, dimension(4,4) :: dza, intp_dza, bathyP, P_surf ! The integrals [m2 s-2], [Pa m2 s-2], bathymetric and
                           ! surface pressures [Pa]
  real, dimension(0:4,4) :: intx_dza ! The x integrals [m2 s-2]
  real, dimension(4,0:4) :: inty_dza ! The y integrals [m2 s-2]
  real, parameter :: alpha_ref = 1.0/1030.0 ! The reference specific volume [m3 kg-1]
  real, parameter :: dP_neglect = 1.0 ! A negligible pressure thickness [Pa]
  real :: expect ! The expected integral [m2 s-2]
  real :: hW ! The raw mass weighting measure [Pa]
  real :: tol ! The tolerance [m2 s-2]
  integer :: mw, i, j

  call small_HI(HI)
  call set_horiz_fields(T, S, z_t, z_b, p_t, p_b)
  do j=1,4 ; do i=1,4
    T(i,j) = 6.0 + (1.3*i - 0.7*j)
    bathyP(i,j) = 1.0e5*i ; P_surf(i,j) = 7.0e6 - 1.0e5*j
  enddo ; enddo

  do mw=0,3
    call init_EOS(EOS, EOS_LINEAR)
    dza(:,:) = 0.0 ; intp_dza(:,:) = 0.0 ; intx_dza(:,:) = 0.0 ; inty_dza(:,:) = 0.0
    call analytic_int_specific_vol_dp(T, S, p_t, p_b, alpha_ref, HI, EOS, dza, intp_dza, intx_dza, inty_dza, &
                                      bathyP=bathyP, P_surf=P_surf, dP_tiny=dP_neglect, MassWghtInterp=mw)
    do j=HI%jsc,HI%jec ; do i=HI%IscB,HI%IecB
      hW = 0.0
      if (btest(mw,0)) hW = max(0., p_t(i+1,j)-bathyP(i,j), p_t(i,j)-bathyP(i+1,j))
      if (btest(mw,1)) hW = max(hW, P_surf(i,j)-p_b(i+1,j), P_surf(i+1,j)-p_b(i,j))
      expect = boole(T(i,j), T(i+1,j), S(i,j), S(i+1,j), p_t(i,j), p_t(i+1,j), p_b(i,j), p_b(i+1,j), &
                     dza(i,j), dza(i+1,j), hW)
      tol = 1.0e-11 * alpha_ref * (p_b(i,j) - p_t(i,j))
      call check_real(error, intx_dza(i,j), expect, thr=tol, more="linear intx_dza mass weighting "//to_string(mw))
    enddo ; enddo
    do j=HI%JscB,HI%JecB ; do i=HI%isc,HI%iec
      hW = 0.0
      if (btest(mw,0)) hW = max(0., p_t(i,j+1)-bathyP(i,j), p_t(i,j)-bathyP(i,j+1))
      if (btest(mw,1)) hW = max(hW, P_surf(i,j)-p_b(i,j+1), P_surf(i,j+1)-p_b(i,j))
      expect = boole(T(i,j), T(i,j+1), S(i,j), S(i,j+1), p_t(i,j), p_t(i,j+1), p_b(i,j), p_b(i,j+1), &
                     dza(i,j), dza(i,j+1), hW)
      tol = 1.0e-11 * alpha_ref * (p_b(i,j) - p_t(i,j))
      call check_real(error, inty_dza(i,j), expect, thr=tol, more="linear inty_dza mass weighting "//to_string(mw))
    enddo ; enddo
  enddo

contains

  !> The geopotential anomaly integral across a layer at one point, for the linear EOS of init_EOS [m2 s-2]
  real function point_int(T0, S0, pt, pb)
    real, intent(in) :: T0 !< Temperature [degC]
    real, intent(in) :: S0 !< Salinity [ppt]
    real, intent(in) :: pt !< Layer top pressure [Pa]
    real, intent(in) :: pb !< Layer bottom pressure [Pa]
    real :: drho ! The density anomaly from the density at T=S=p=0 [kg m-3]

    drho = ((-0.25*T0) + (0.75*S0)) + (5.0e-7 * (0.5*(pt + pb)))
    point_int = (((1.0 - (1000.0*alpha_ref)) - (drho*alpha_ref)) / (1000.0 + drho)) * (pb - pt)
  end function point_int

  !> The expected integral between two columns [m2 s-2]
  real function boole(T_L, T_R, S_L, S_R, pt_L, pt_R, pb_L, pb_R, dza_L, dza_R, hW)
    real, intent(in) :: T_L  !< Temperature of the left column [degC]
    real, intent(in) :: T_R  !< Temperature of the right column [degC]
    real, intent(in) :: S_L  !< Salinity of the left column [ppt]
    real, intent(in) :: S_R  !< Salinity of the right column [ppt]
    real, intent(in) :: pt_L !< Layer top pressure of the left column [Pa]
    real, intent(in) :: pt_R !< Layer top pressure of the right column [Pa]
    real, intent(in) :: pb_L !< Layer bottom pressure of the left column [Pa]
    real, intent(in) :: pb_R !< Layer bottom pressure of the right column [Pa]
    real, intent(in) :: dza_L !< The integral at the left column [m2 s-2]
    real, intent(in) :: dza_R !< The integral at the right column [m2 s-2]
    real, intent(in) :: hW   !< The raw mass weighting measure [Pa]

    real :: wLL, wLR, wRL, wRR ! Weights [nondim]
    real :: wt_L, wt_R, wtT_L, wtT_R ! Linear weights and tracer weights [nondim]
    real :: v(5) ! The integrals at the five points [m2 s-2]
    integer :: m

    if (hW <= 0.0) then
      ! Without the mass weighting the integral is a weighted mean of the point values at the two columns, using
      ! the midpoint form of the integrands.
      boole = ((2.0*(point_int(T_L, S_L, pt_L, pb_L) + point_int(T_R, S_R, pt_R, pb_R))) + &
               ((((pb_L - pt_L) * ((1.0 - (1000.0*alpha_ref)) - (alpha_ref*aa_drho(T_R, S_R, pt_R, pb_R))) / &
                  (1000.0 + aa_drho(T_R, S_R, pt_R, pb_R))) + &
                 ((pb_R - pt_R) * ((1.0 - (1000.0*alpha_ref)) - (alpha_ref*aa_drho(T_L, S_L, pt_L, pb_L))) / &
                  (1000.0 + aa_drho(T_L, S_L, pt_L, pb_L)))))) / 6.0
    else
      call horiz_weights(hW, pb_L-pt_L, pb_R-pt_R, dP_neglect, wLL, wLR, wRL, wRR)
      v(1) = dza_L ; v(5) = dza_R
      do m=2,4
        wt_L = 0.25*real(5-m) ; wt_R = 1.0 - wt_L
        wtT_L = (wt_L*wLL) + (wt_R*wRL) ; wtT_R = (wt_L*wLR) + (wt_R*wRR)
        v(m) = point_int((wtT_L*T_L) + (wtT_R*T_R), (wtT_L*S_L) + (wtT_R*S_R), &
                         (wt_L*pt_L) + (wt_R*pt_R), (wt_L*pb_L) + (wt_R*pb_R))
      enddo
      boole = (7.0*(v(1)+v(5)) + 32.0*(v(2)+v(4)) + 12.0*v(3)) / 90.0
    endif
  end function boole

  !> The density anomaly from the density at T=S=p=0 at a point [kg m-3]
  real function aa_drho(T0, S0, pt, pb)
    real, intent(in) :: T0 !< Temperature [degC]
    real, intent(in) :: S0 !< Salinity [ppt]
    real, intent(in) :: pt !< Layer top pressure [Pa]
    real, intent(in) :: pb !< Layer bottom pressure [Pa]

    aa_drho = ((-0.25*T0) + (0.75*S0)) + (5.0e-7 * (0.5*(pt + pb)))
  end function aa_drho
end subroutine test_linear_spec_vol_horiz

!> Check that the type-bound functions and scalar subroutines of the base equation of state type, which the
!! extended types inherit, return the same values as the generic interfaces, with and without a reference.
!! They are applied directly to a Wright_full_EOS and a TEOS10_EOS, whose components EOS_type keeps private.
subroutine test_type_bound_forms(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(EOS_type) :: EOS ! The equation of state structure
  type(Wright_full_EOS) :: wr ! The Wright full-range equation of state
  type(TEOS10_EOS) :: te ! The TEOS-10 equation of state
  real :: rho, rho_a, spv, spv_a ! Values from the generic interfaces [kg m-3], [kg m-3], [m3 kg-1], [m3 kg-1]
  real :: spv_ref ! The reference specific volume [m3 kg-1]
  integer :: n, ip

  spv_ref = 1.0 / 1027.0
  do n=1,2 ; do ip=1,n_test_pts
    if (n == 1) call init_EOS(EOS, EOS_WRIGHT_FULL)
    if (n == 2) call init_EOS(EOS, EOS_TEOS10)
    call calculate_density(T_pts(ip), S_pts(ip), p_pts(ip), rho, EOS)
    call calculate_density(T_pts(ip), S_pts(ip), p_pts(ip), rho_a, EOS, rho_ref=1027.0)
    call calculate_spec_vol(T_pts(ip), S_pts(ip), p_pts(ip), spv, EOS)
    call calculate_spec_vol(T_pts(ip), S_pts(ip), p_pts(ip), spv_a, EOS, spv_ref=spv_ref)
    if (n == 1) then
      call check_forms(wr)
    else
      call check_forms(te)
    endif
  enddo ; enddo

contains

  !> Check the inherited forms of one equation of state against the generic values at the current point
  subroutine check_forms(eos_t)
    class(EOS_base), intent(in) :: eos_t !< The equation of state to check
    real :: r1, r2 ! Values from the type-bound scalar subroutines [kg m-3] or [m3 kg-1]
    character(len=40) :: nm ! The name of the equation of state

    if (n == 1) then ; nm = "Wright full" ; else ; nm = "TEOS10" ; endif
    call check_real(error, eos_t%density_fn(T_pts(ip), S_pts(ip), p_pts(ip)), rho, thr=0.0, &
          more=trim(nm)//" density_fn "//to_string(ip))
    call check_real(error, eos_t%density_fn(T_pts(ip), S_pts(ip), p_pts(ip), rho_ref=1027.0), rho_a, thr=0.0, &
          more=trim(nm)//" density_fn with a reference "//to_string(ip))
    call check_real(error, eos_t%spec_vol_fn(T_pts(ip), S_pts(ip), p_pts(ip)), spv, thr=0.0, &
          more=trim(nm)//" spec_vol_fn "//to_string(ip))
    call check_real(error, eos_t%spec_vol_fn(T_pts(ip), S_pts(ip), p_pts(ip), spv_ref=spv_ref), spv_a, thr=0.0, &
          more=trim(nm)//" spec_vol_fn with a reference "//to_string(ip))
    call eos_t%calculate_density_scalar(T_pts(ip), S_pts(ip), p_pts(ip), r1)
    call eos_t%calculate_density_scalar(T_pts(ip), S_pts(ip), p_pts(ip), r2, rho_ref=1027.0)
    call check_real(error, r1, rho, thr=0.0, more=trim(nm)//" calculate_density_scalar "//to_string(ip))
    call check_real(error, r2, rho_a, thr=0.0, more=trim(nm)//" calculate_density_scalar with a reference "// &
                    to_string(ip))
    call eos_t%calculate_spec_vol_scalar(T_pts(ip), S_pts(ip), p_pts(ip), r1)
    call eos_t%calculate_spec_vol_scalar(T_pts(ip), S_pts(ip), p_pts(ip), r2, spv_ref=spv_ref)
    call check_real(error, r1, spv, thr=0.0, more=trim(nm)//" calculate_spec_vol_scalar "//to_string(ip))
    call check_real(error, r2, spv_a, thr=0.0, more=trim(nm)//" calculate_spec_vol_scalar with a reference "// &
                    to_string(ip))
  end subroutine check_forms
end subroutine test_type_bound_forms

!> Check that the Boussinesq integrals are unchanged when all heights and the height at which the
!! pressure is zero (Z_0p) are shifted by the same amount, which is a change of the origin of the height.
subroutine test_int_density_dz_z0p(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(EOS_type) :: EOS ! The equation of state structure
  type(hor_index_type) :: HI ! The horizontal index type
  integer, parameter :: ids(3) = (/ EOS_WRIGHT, EOS_WRIGHT_FULL, EOS_WRIGHT_REDUCED /) ! The Wright forms
  real, dimension(4,4) :: T, S, z_t, z_b, p_t, p_b ! The fields [degC], [ppt], [m], [m], [Pa], [Pa]
  real, dimension(4,4) :: zt2, zb2, Z_0p ! Shifted layer top and bottom heights, and the height of zero pressure [m]
  real, dimension(4,4) :: dpa, intz, dpa2, intz2 ! The integrals [Pa], [Pa m]
  real, dimension(0:4,4) :: intx, intx2 ! The x integrals [Pa]
  real, dimension(4,0:4) :: inty, inty2 ! The y integrals [Pa]
  real, parameter :: G_e = 9.8 ! The gravitational acceleration [m s-2]
  real, parameter :: rho_0 = 1035.0 ! The density used to calculate the pressure [kg m-3]
  real, parameter :: rho_ref = 1030.0 ! The reference density [kg m-3]
  real :: tol ! The tolerance [Pa]
  integer :: n, i, j

  call small_HI(HI)
  call set_horiz_fields(T, S, z_t, z_b, p_t, p_b)
  do j=1,4 ; do i=1,4
    T(i,j) = 8.0 + 1.5*i - 0.5*j  ! Make the temperature vary too.
    Z_0p(i,j) = 40.0 + (7.0*i - 3.0*j)
    zt2(i,j) = z_t(i,j) + Z_0p(i,j) ; zb2(i,j) = z_b(i,j) + Z_0p(i,j)
  enddo ; enddo

  do n=1,size(ids)
    call EOS_manual_init(EOS, form_of_EOS=ids(n), EOS_quadrature=.false.)
    dpa(:,:) = 0.0 ; intz(:,:) = 0.0 ; intx(:,:) = 0.0 ; inty(:,:) = 0.0
    dpa2(:,:) = 0.0 ; intz2(:,:) = 0.0 ; intx2(:,:) = 0.0 ; inty2(:,:) = 0.0
    call analytic_int_density_dz(T, S, z_t, z_b, rho_ref, rho_0, G_e, HI, EOS, dpa, intz, intx, inty)
    call analytic_int_density_dz(T, S, zt2, zb2, rho_ref, rho_0, G_e, HI, EOS, dpa2, intz2, intx2, inty2, Z_0p=Z_0p)
    do j=HI%jsc,HI%jec ; do i=HI%isc,HI%iec
      tol = 1.0e-12 * G_e * rho_0 * (z_t(i,j) - z_b(i,j))
      call check_real(error, dpa2(i,j), dpa(i,j), thr=tol, more=trim(get_EOS_name(ids(n)))//" dpa with Z_0p")
      call check_real(error, intz2(i,j), intz(i,j), thr=tol*(z_t(i,j) - z_b(i,j)), &
                      more=trim(get_EOS_name(ids(n)))//" intz_dpa with Z_0p")
    enddo ; enddo
    do j=HI%jsc,HI%jec ; do i=HI%IscB,HI%IecB
      tol = 1.0e-12 * G_e * rho_0 * (z_t(i,j) - z_b(i,j))
      call check_real(error, intx2(i,j), intx(i,j), thr=tol, more=trim(get_EOS_name(ids(n)))//" intx_dpa with Z_0p")
    enddo ; enddo
    do j=HI%JscB,HI%JecB ; do i=HI%isc,HI%iec
      tol = 1.0e-12 * G_e * rho_0 * (z_t(i,j) - z_b(i,j))
      call check_real(error, inty2(i,j), inty(i,j), thr=tol, more=trim(get_EOS_name(ids(n)))//" inty_dpa with Z_0p")
    enddo ; enddo
  enddo
end subroutine test_int_density_dz_z0p

!> Check that the Wright integrals respond to dimensional rescaling of the pressure, temperature and salinity
!! (EOS_set_test_options) as expected: with pressures in units that are a factor ps smaller than Pa and
!! G_e smaller by the same factor, the pressure anomaly integrals are smaller by ps, and
!! the geopotential anomaly integrals dza, intx_dza and inty_dza are smaller by ps (intp_dza by ps**2).
subroutine test_int_rescaled(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(EOS_type) :: EOS, EOSs ! The equation of state structures without and with rescaling
  type(hor_index_type) :: HI ! The horizontal index type
  integer, parameter :: ids(3) = (/ EOS_WRIGHT, EOS_WRIGHT_FULL, EOS_WRIGHT_REDUCED /) ! The Wright forms
  real, dimension(4,4) :: T, S, z_t, z_b, p_t, p_b ! The fields [degC], [ppt], [m], [m], [Pa], [Pa]
  real, dimension(4,4) :: Ts, Ss, pts, pbs, bathyP, P_surf, bathyPs, P_surfs ! Rescaled fields and mass
                           ! weighting pressures [various]
  real, dimension(4,4) :: bathyT, SSH, Z_0p ! Bathymetry depth, sea surface height and the height of
                           ! zero pressure [m]
  real, dimension(4,4) :: dpa, intz, dpas, intzs, dza, intp, dzas, intps ! The integrals
  real, dimension(0:4,4) :: intx, intxs, ixa, ixas ! The x integrals
  real, dimension(4,0:4) :: inty, intys, iya, iyas ! The y integrals
  real, parameter :: G_e = 9.8 ! The gravitational acceleration [m s-2]
  real, parameter :: rho_0 = 1035.0 ! The density used to calculate the pressure [kg m-3]
  real, parameter :: rho_ref = 1030.0 ! The reference density [kg m-3]
  real, parameter :: alpha_ref = 1.0/1030.0 ! The reference specific volume [m3 kg-1]
  real, parameter :: ps = 4.0 ! The ratio of Pa to the rescaled pressure units [Pa T2 R-1 L-2]
  real, parameter :: s_ppt = 0.5 ! The ratio of ppt to the rescaled salinity units [ppt S-1]
  real, parameter :: degC_C = 8.0 ! The ratio of rescaled temperature units to degC [C degC-1]
  real :: tol ! The tolerance [various]
  integer :: n, i, j

  call small_HI(HI)
  call set_horiz_fields(T, S, z_t, z_b, p_t, p_b)
  do j=1,4 ; do i=1,4
    T(i,j) = 8.0 + 1.5*i - 0.5*j
    bathyT(i,j) = 5.0*i ; SSH(i,j) = -700.0 + 3.0*j ; Z_0p(i,j) = 0.0
    bathyP(i,j) = 1.0e5*i ; P_surf(i,j) = 7.0e6 - 1.0e5*j
  enddo ; enddo
  Ts(:,:) = T(:,:) * degC_C ; Ss(:,:) = S(:,:) / s_ppt
  pts(:,:) = p_t(:,:) / ps ; pbs(:,:) = p_b(:,:) / ps ; bathyPs(:,:) = bathyP(:,:) / ps
  P_surfs(:,:) = P_surf(:,:) / ps

  do n=1,size(ids)
    call EOS_manual_init(EOS, form_of_EOS=ids(n), EOS_quadrature=.false.)
    call EOS_manual_init(EOSs, form_of_EOS=ids(n), EOS_quadrature=.false.)
    call EOS_set_test_options(EOSs, RL2_T2_to_Pa=ps, S_to_ppt=s_ppt, degC_to_C=degC_C)

    dpa(:,:) = 0.0 ; intz(:,:) = 0.0 ; intx(:,:) = 0.0 ; inty(:,:) = 0.0
    dpas(:,:) = 0.0 ; intzs(:,:) = 0.0 ; intxs(:,:) = 0.0 ; intys(:,:) = 0.0
    call analytic_int_density_dz(T, S, z_t, z_b, rho_ref, rho_0, G_e, HI, EOS, dpa, intz, intx, inty, &
                                 bathyT=bathyT, SSH=SSH, dz_neglect=1.0e-3, MassWghtInterp=3)
    call analytic_int_density_dz(Ts, Ss, z_t, z_b, rho_ref, rho_0, G_e/ps, HI, EOSs, dpas, intzs, intxs, intys, &
                                 bathyT=bathyT, SSH=SSH, dz_neglect=1.0e-3, MassWghtInterp=3, Z_0p=Z_0p)
    do j=HI%jsc,HI%jec ; do i=HI%isc,HI%iec
      tol = 1.0e-12 * G_e * rho_0 * (z_t(i,j) - z_b(i,j))
      call check_real(error, dpas(i,j)*ps, dpa(i,j), thr=tol, more=trim(get_EOS_name(ids(n)))//" rescaled dpa")
      call check_real(error, intzs(i,j)*ps, intz(i,j), thr=tol*(z_t(i,j) - z_b(i,j)), &
                      more=trim(get_EOS_name(ids(n)))//" rescaled intz_dpa")
    enddo ; enddo
    do j=HI%jsc,HI%jec ; do i=HI%IscB,HI%IecB
      tol = 1.0e-12 * G_e * rho_0 * (z_t(i,j) - z_b(i,j))
      call check_real(error, intxs(i,j)*ps, intx(i,j), thr=tol, more=trim(get_EOS_name(ids(n)))//" rescaled intx_dpa")
    enddo ; enddo
    do j=HI%JscB,HI%JecB ; do i=HI%isc,HI%iec
      tol = 1.0e-12 * G_e * rho_0 * (z_t(i,j) - z_b(i,j))
      call check_real(error, intys(i,j)*ps, inty(i,j), thr=tol, more=trim(get_EOS_name(ids(n)))//" rescaled inty_dpa")
    enddo ; enddo

    dza(:,:) = 0.0 ; intp(:,:) = 0.0 ; ixa(:,:) = 0.0 ; iya(:,:) = 0.0
    dzas(:,:) = 0.0 ; intps(:,:) = 0.0 ; ixas(:,:) = 0.0 ; iyas(:,:) = 0.0
    call analytic_int_specific_vol_dp(T, S, p_t, p_b, alpha_ref, HI, EOS, dza, intp, ixa, iya, &
                                      bathyP=bathyP, P_surf=P_surf, dP_tiny=1.0, MassWghtInterp=3)
    call analytic_int_specific_vol_dp(Ts, Ss, pts, pbs, alpha_ref, HI, EOSs, dzas, intps, ixas, iyas, &
                                      bathyP=bathyPs, P_surf=P_surfs, dP_tiny=1.0/ps, MassWghtInterp=3)
    do j=HI%jsc,HI%jec ; do i=HI%isc,HI%iec
      tol = 1.0e-12 * alpha_ref * (p_b(i,j) - p_t(i,j))
      call check_real(error, dzas(i,j)*ps, dza(i,j), thr=tol, more=trim(get_EOS_name(ids(n)))//" rescaled dza")
      call check_real(error, intps(i,j)*ps**2, intp(i,j), thr=tol*(p_b(i,j) - p_t(i,j)), &
                      more=trim(get_EOS_name(ids(n)))//" rescaled intp_dza")
    enddo ; enddo
    do j=HI%jsc,HI%jec ; do i=HI%IscB,HI%IecB
      tol = 1.0e-12 * alpha_ref * (p_b(i,j) - p_t(i,j))
      call check_real(error, ixas(i,j)*ps, ixa(i,j), thr=tol, more=trim(get_EOS_name(ids(n)))//" rescaled intx_dza")
    enddo ; enddo
    do j=HI%JscB,HI%JecB ; do i=HI%isc,HI%iec
      tol = 1.0e-12 * alpha_ref * (p_b(i,j) - p_t(i,j))
      call check_real(error, iyas(i,j)*ps, iya(i,j), thr=tol, more=trim(get_EOS_name(ids(n)))//" rescaled inty_dza")
    enddo ; enddo
  enddo
end subroutine test_int_rescaled

!> Compare an array of values with the expected values, with a relative tolerance.
subroutine cmp_arr(error, got, expected, rtol, label)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  real,             intent(in) :: got(:)      !< The values from the rescaled equation of state [various]
  real,             intent(in) :: expected(:) !< The expected values [various]
  real,             intent(in) :: rtol        !< The relative tolerance [nondim]
  character(len=*), intent(in) :: label       !< A label for failure messages
  integer :: k

  do k=1,size(got)
    call check_real(error, got(k), expected(k), thr=rtol*abs(expected(k)), more=label//", point "//to_string(k))
  enddo
end subroutine cmp_arr

!> With rescaled units for temperature, salinity, pressure, density and velocity (EOS_set_test_options), every
!! equation of state gives the values that follow from the unscaled values by the conversion factors: densities and
!! the compressibility, the first and second derivatives, and the specific volume and its derivatives, through the
!! scalar and 1-d forms, with the reference values, the variances of the Stanley form, the optional scale factor, and
!! the average specific volume of the forms that have analytic averages.  The units are R = 1.5 kg m-3, C = degC / 8,
!! S = 2 ppt and a pressure unit of 6 Pa, so that R L2 T-2 = (1.5 kg m-3) (2 m s-1)**2.
subroutine test_point_rescaled(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(EOS_type) :: E0, Es ! The equations of state without and with rescaling
  real, parameter :: degC_C = 8.0 ! The ratio of the rescaled temperature unit to degC [C degC-1]
  real, parameter :: s_ppt = 0.5  ! The ratio of ppt to the rescaled salinity unit [ppt S-1]
  real, parameter :: r_kg = 1.5   ! The ratio of the rescaled density unit to kg m-3 [kg m-3 R-1]
  real, parameter :: c_vel = 2.0  ! The ratio of the rescaled velocity unit to m s-1 [m T s-1 L-1]
  real, parameter :: sc = 3.0     ! The optional scale factor [various]
  real, parameter :: rtol = 1.0e-11 ! The relative tolerance [nondim]
  real, parameter :: ps = r_kg * c_vel**2 ! The ratio of the rescaled pressure unit to Pa [Pa T2 R-1 L-2]
  real :: T(3), S(3), p(3), dp(3), Ts(3), Ss(3), pss(3), dps(3) ! The points in MKS and rescaled units
  real :: Tv(3), TSc(3), Sv(3), Tvs(3), TScs(3), Svs(3) ! The variances in MKS and rescaled units
  real :: a(3,12), b(3,12) ! Results without and with rescaling [various]
  real :: s1, s2, s3, s4, s5 ! Scalar results [various]
  real :: r1, r2, r3, r4, r5, r6, r7, r8 ! Scalar results with rescaling [various]
  integer :: n, k, id
  character(len=60) :: nm ! The name of the equation of state

  T = T_pts ; S = S_pts ; p = p_pts ; dp = 0.5 * p_pts
  Ts = T * degC_C ; Ss = S / s_ppt ; pss = p / ps ; dps = dp / ps
  Tv = [0.04, 0.09, 0.01] ; TSc = [0.002, -0.003, 0.001] ; Sv = [0.01, 0.02, 0.015]
  Tvs = Tv * degC_C**2 ; TScs = TSc * degC_C / s_ppt ; Svs = Sv / s_ppt**2

  do n=1,size(list_of_EOS)
    id = list_of_EOS(n) ; nm = trim(get_EOS_name(id))
    call init_EOS(E0, id) ; call init_EOS(Es, id)
    call EOS_set_test_options(Es, RL2_T2_to_Pa=ps, S_to_ppt=s_ppt, degC_to_C=degC_C, R_to_kg_m3=r_kg, L_T_to_m_s=c_vel)
    a(:,:) = 0.0 ; b(:,:) = 0.0

    call calculate_density(T, S, p, a(:,1), E0)
    call calculate_density(Ts, Ss, pss, b(:,1), Es)
    call cmp_arr(error, b(:,1), a(:,1) / r_kg, rtol, trim(nm)//" rescaled density")
    call calculate_density(T, S, p, a(:,2), E0, rho_ref=rho_ref0, scale=sc)
    call calculate_density(Ts, Ss, pss, b(:,2), Es, rho_ref=rho_ref0 / r_kg, scale=sc)
    call cmp_arr(error, b(:,2), (1.0 / r_kg) * a(:,2), rtol, trim(nm)//" rescaled density anomaly with scale")
    do k=1,3
      call calculate_density(T(k), S(k), p(k), s1, E0, rho_ref=rho_ref0, scale=sc)
      call calculate_density(Ts(k), Ss(k), pss(k), s2, Es, rho_ref=rho_ref0 / r_kg, scale=sc)
      call check_real(error, s2, (1.0 / r_kg) * s1, thr=rtol*abs(s1), more=trim(nm)//" rescaled scalar density")
    enddo
    call calculate_density(T, S, p, Tv, TSc, Sv, a(:,3), E0, rho_ref=rho_ref0, scale=sc)
    call calculate_density(Ts, Ss, pss, Tvs, TScs, Svs, b(:,3), Es, rho_ref=rho_ref0 / r_kg, scale=sc)
    call cmp_arr(error, b(:,3), (1.0 / r_kg) * a(:,3), rtol, trim(nm)//" rescaled Stanley density with scale")
    call calculate_density(T(2), S(2), p(2), Tv(2), TSc(2), Sv(2), s3, E0, rho_ref=rho_ref0, scale=sc)
    call calculate_density(Ts(2), Ss(2), pss(2), Tvs(2), TScs(2), Svs(2), s4, Es, rho_ref=rho_ref0 / r_kg, scale=sc)
    call check_real(error, s4, (1.0 / r_kg) * s3, thr=rtol*abs(s3), more=trim(nm)//" rescaled scalar Stanley density")

    call calculate_spec_vol(T, S, p, a(:,4), E0)
    call calculate_spec_vol(Ts, Ss, pss, b(:,4), Es)
    call cmp_arr(error, b(:,4), a(:,4) * r_kg, rtol, trim(nm)//" rescaled specific volume")
    call calculate_spec_vol(T, S, p, a(:,5), E0, spv_ref=1.0/rho_ref0, scale=sc)
    call calculate_spec_vol(Ts, Ss, pss, b(:,5), Es, spv_ref=r_kg/rho_ref0, scale=sc)
    call cmp_arr(error, b(:,5), r_kg * a(:,5), rtol, trim(nm)//" rescaled specific volume anomaly with scale")
    do k=1,3
      call calculate_spec_vol(T(k), S(k), p(k), s1, E0, spv_ref=1.0/rho_ref0, scale=sc)
      call calculate_spec_vol(Ts(k), Ss(k), pss(k), s2, Es, spv_ref=r_kg/rho_ref0, scale=sc)
      call check_real(error, s2, r_kg * s1, thr=rtol*abs(s1), more=trim(nm)//" rescaled scalar specific volume")
    enddo

    call calculate_density_derivs(T, S, p, a(:,6), a(:,7), E0, scale=sc)
    call calculate_density_derivs(Ts, Ss, pss, b(:,6), b(:,7), Es, scale=sc)
    call cmp_arr(error, b(:,6), (1.0 / (r_kg * degC_C)) * a(:,6), rtol, trim(nm)//" rescaled drho_dT with scale")
    call cmp_arr(error, b(:,7), (s_ppt / r_kg) * a(:,7), rtol, trim(nm)//" rescaled drho_dS with scale")
    call calculate_density_derivs(T(3), S(3), p(3), s1, s2, E0, scale=sc)
    call calculate_density_derivs(Ts(3), Ss(3), pss(3), s3, s4, Es, scale=sc)
    call check_real(error, s3, (1.0 / (r_kg * degC_C)) * s1, thr=rtol*abs(s1), &
                    more=trim(nm)//" rescaled scalar drho_dT")
    call check_real(error, s4, (s_ppt / r_kg) * s2, thr=rtol*abs(s2), more=trim(nm)//" rescaled scalar drho_dS")

    call calculate_specific_vol_derivs(T, S, p, a(:,8), a(:,9), E0, scale=sc)
    call calculate_specific_vol_derivs(Ts, Ss, pss, b(:,8), b(:,9), Es, scale=sc)
    call cmp_arr(error, b(:,8), (r_kg / degC_C) * a(:,8), rtol, trim(nm)//" rescaled dSV_dT with scale")
    call cmp_arr(error, b(:,9), (r_kg * s_ppt) * a(:,9), rtol, trim(nm)//" rescaled dSV_dS with scale")

    call calculate_density_second_derivs(T(2), S(2), p(2), s1, s2, s3, s4, s5, E0)
    call calculate_density_second_derivs(Ts(2), Ss(2), pss(2), r1, r2, r3, r4, r5, Es)
    call check_real(error, r1, (s_ppt**2 / r_kg) * s1, thr=rtol*abs(s1), more=trim(nm)//" rescaled d2rho_dS2")
    call check_real(error, r2, (s_ppt / (r_kg * degC_C)) * s2, thr=rtol*abs(s2), more=trim(nm)//" rescaled d2rho_dSdT")
    call check_real(error, r3, (1.0 / (r_kg * degC_C**2)) * s3, thr=rtol*abs(s3), more=trim(nm)//" rescaled d2rho_dT2")
    call check_real(error, r4, (s_ppt * ps / r_kg) * s4, thr=rtol*abs(s4), more=trim(nm)//" rescaled d2rho_dSdP")
    call check_real(error, r5, (ps / (r_kg * degC_C)) * s5, thr=rtol*abs(s5), more=trim(nm)//" rescaled d2rho_dTdP")
    call calculate_density_second_derivs(T, S, p, a(:,1), a(:,2), a(:,3), a(:,4), a(:,5), E0)
    call calculate_density_second_derivs(Ts, Ss, pss, b(:,1), b(:,2), b(:,3), b(:,4), b(:,5), Es)
    call cmp_arr(error, b(:,1), (s_ppt**2 / r_kg) * a(:,1), rtol, trim(nm)//" rescaled 1-d d2rho_dS2")
    call cmp_arr(error, b(:,2), (s_ppt / (r_kg * degC_C)) * a(:,2), rtol, trim(nm)//" rescaled 1-d d2rho_dSdT")
    call cmp_arr(error, b(:,3), (1.0 / (r_kg * degC_C**2)) * a(:,3), rtol, trim(nm)//" rescaled 1-d d2rho_dT2")
    call cmp_arr(error, b(:,4), (s_ppt * ps / r_kg) * a(:,4), rtol, trim(nm)//" rescaled 1-d d2rho_dSdP")
    call cmp_arr(error, b(:,5), (ps / (r_kg * degC_C)) * a(:,5), rtol, trim(nm)//" rescaled 1-d d2rho_dTdP")

    call calculate_compress(T, S, p, a(:,10), a(:,11), E0)
    call calculate_compress(Ts, Ss, pss, b(:,10), b(:,11), Es)
    call cmp_arr(error, b(:,10), a(:,10) / r_kg, rtol, trim(nm)//" rescaled compress density")
    call cmp_arr(error, b(:,11), c_vel**2 * a(:,11), rtol, trim(nm)//" rescaled compressibility")
    call calculate_compress(T(1), S(1), p(1), s1, s2, E0)
    call calculate_compress(Ts(1), Ss(1), pss(1), s3, s4, Es)
    call check_real(error, s3, s1 / r_kg, thr=rtol*abs(s1), more=trim(nm)//" rescaled scalar compress density")
    call check_real(error, s4, c_vel**2 * s2, thr=rtol*abs(s2), more=trim(nm)//" rescaled scalar compressibility")

    if ((id == EOS_LINEAR) .or. (id == EOS_WRIGHT) .or. (id == EOS_WRIGHT_FULL) .or. (id == EOS_WRIGHT_REDUCED)) then
      call average_specific_vol(T, S, p, dp, a(:,12), E0, scale=sc)
      call average_specific_vol(Ts, Ss, pss, dps, b(:,12), Es, scale=sc)
      call cmp_arr(error, b(:,12), r_kg * a(:,12), rtol, trim(nm)//" rescaled average specific volume")
    endif
  enddo
end subroutine test_point_rescaled

end module MOM_EOS_property_tests
