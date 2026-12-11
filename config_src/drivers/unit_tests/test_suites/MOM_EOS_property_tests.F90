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
use MOM_EOS, only : EOS_LINEAR, EOS_ROQUET_RHO, EOS_WRIGHT, EOS_WRIGHT_FULL, EOS_WRIGHT_REDUCED, EOS_TEOS10
use MOM_EOS, only : calculate_density, calculate_density_elem, calculate_density_derivs
use MOM_EOS, only : calculate_density_second_derivs, calculate_spec_vol, calculate_specific_vol_derivs
use MOM_EOS, only : calculate_compress, analytic_int_density_dz, analytic_int_specific_vol_dp
use MOM_EOS, only : query_compressible, EOS_quadrature, EOS_fit_range, EOS_domain
use MOM_hor_index, only : hor_index_type
use testdrive, only : check, error_type, new_unittest, unittest_type
use MOM_testdrive_utils, only : check_real, collect_error

implicit none ; private

public :: collect_tests

! Note that EOS_manual_init does not set the unit conversion factors in the EOS_type, so they all
! have their default values of 1 in these tests, and the units below are all MKS.

integer, parameter :: n_test_pts = 3 !< The number of (T, S, p) points used to test the equations of state [nondim]
!> Potential or conservative temperatures of the test points, all inside the fit range of every
!! equation of state [degC]
real, parameter :: T_pts(n_test_pts) = (/ 3.0, 15.0, 25.0 /)
!> Salinities or absolute salinities of the test points [ppt]
real, parameter :: S_pts(n_test_pts) = (/ 35.0, 34.0, 36.0 /)
!> Pressures of the test points [Pa]
real, parameter :: p_pts(n_test_pts) = (/ 2.0e7, 5.0e6, 4.0e7 /)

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
real, parameter :: fd_trunc = 1.0e-7
!> The roundoff error of an evaluation of a density anomaly relative to rho_ref0 [kg m-3];
!! 16 ulp of 1000 kg m-3, which allows for the evaluation of the polynomials and the
!! cancellation against the reference density.
real, parameter :: rho_round = 16.0 * epsilon(1.0) * rho_ref0
!> The relative roundoff error of an evaluation of an analytic first derivative [nondim]; this is
!! 1000 ulp, which allows for the cancellations in the many-term fits.
real, parameter :: deriv_round = 1000.0 * epsilon(1.0)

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
    new_unittest("analytic int_spec_vol_dp vs Gauss-Legendre quadrature", test_int_spec_vol_dp) ]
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
  type(error_type), allocatable :: err ! The result of a single check
  type(EOS_type) :: EOS ! The equation of state structure
  real :: vals(4,-2:2) ! The density anomaly and its derivatives on a stencil [various]
  real :: tol ! The tolerance for a check [various]
  integer :: n, ip

  do n=1,size(list_of_EOS) ; do ip=1,n_test_pts
    call init_EOS(EOS, list_of_EOS(n))

    call stencil(EOS, T_pts(ip), S_pts(ip), p_pts(ip), 1, dT_fd, vals)
    tol = fd_trunc*abs(vals(2,0)) + 1.5*rho_round/dT_fd
    call check_real(err, fd4(vals(1,:), dT_fd), vals(2,0), thr=tol, &
          more=pt_label(list_of_EOS(n), T_pts(ip), S_pts(ip), p_pts(ip), "drho_dT vs finite difference"))
    call collect_error(error, err)

    call stencil(EOS, T_pts(ip), S_pts(ip), p_pts(ip), 2, dS_fd, vals)
    tol = fd_trunc*abs(vals(3,0)) + 1.5*rho_round/dS_fd
    call check_real(err, fd4(vals(1,:), dS_fd), vals(3,0), thr=tol, &
          more=pt_label(list_of_EOS(n), T_pts(ip), S_pts(ip), p_pts(ip), "drho_dS vs finite difference"))
    call collect_error(error, err)

    call stencil(EOS, T_pts(ip), S_pts(ip), p_pts(ip), 3, dp_fd, vals)
    tol = fd_trunc*abs(vals(4,0)) + 1.5*rho_round/dp_fd
    call check_real(err, fd4(vals(1,:), dp_fd), vals(4,0), thr=tol, &
          more=pt_label(list_of_EOS(n), T_pts(ip), S_pts(ip), p_pts(ip), "drho_dp vs finite difference"))
    call collect_error(error, err)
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
  type(error_type), allocatable :: err ! The result of a single check
  type(EOS_type) :: EOS ! The equation of state structure
  real :: vT(4,-2:2), vS(4,-2:2), vP(4,-2:2) ! The density anomaly and its derivatives on stencils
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

  type(error_type), allocatable :: err ! The result of a single check
  real :: tol ! The tolerance for the check [A]

  tol = fd_trunc*abs(d2) + 1.5*deriv_round*maxval(abs(first_derivs))/h
  call check_real(err, d2_fd, d2, thr=tol, more=label)
  call collect_error(error, err)
end subroutine check_fd_second

!> Check that specific volume is the inverse of density.
!!
!! The tolerance of 1000 ulp is that of the existing consistency tests, as the two quantities
!! are evaluated from different expressions for several of the equations of state.
subroutine test_spv_vs_rho(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(EOS_type) :: EOS ! The equation of state structure
  real :: rho, spv ! The density [kg m-3] and specific volume [m3 kg-1]
  integer :: n, ip

  do n=1,size(list_of_EOS) ; do ip=1,n_test_pts
    call init_EOS(EOS, list_of_EOS(n))
    call calculate_density(T_pts(ip), S_pts(ip), p_pts(ip), rho, EOS)
    call calculate_spec_vol(T_pts(ip), S_pts(ip), p_pts(ip), spv, EOS)
    call check_real(err, rho*spv, 1.0, thr=1000.0*epsilon(1.0), &
          more=pt_label(list_of_EOS(n), T_pts(ip), S_pts(ip), p_pts(ip), "rho * specific_volume"))
    call collect_error(error, err)
  enddo ; enddo
end subroutine test_spv_vs_rho

!> Check that the derivatives of specific volume are -(1/rho^2) times those of density.
!!
!! The tolerance of 1e-12 of the derivative (~4500 ulp, with observed differences of ~1e-15)
!! covers the different algebraic forms used, as the specific-volume based equations of state work
!! from derivatives of specific volume and the others from density.
subroutine test_spv_derivs(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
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
    call check_real(err, dSV_dT(1), expect, thr=1.0e-12*abs(expect), &
          more=pt_label(list_of_EOS(n), T(1), S(1), p(1), "dSV_dT vs -drho_dT/rho^2"))
    call collect_error(error, err)
    expect = -drho_dS / rho**2
    call check_real(err, dSV_dS(1), expect, thr=1.0e-12*abs(expect), &
          more=pt_label(list_of_EOS(n), T(1), S(1), p(1), "dSV_dS vs -drho_dS/rho^2"))
    call collect_error(error, err)
  enddo ; enddo
end subroutine test_spv_derivs

!> Check that calculate_compress returns the same density as calculate_density and a drho_dp that
!! is the pressure derivative of density, via a finite difference estimate.
!!
!! The tolerances on density are 1000 ulp as the code paths for the two are different for some
!! equations of state.
subroutine test_compress(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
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
    call check_real(err, rho_c, rho, thr=1000.0*epsilon(1.0)*rho, &
          more=pt_label(list_of_EOS(n), T_pts(ip), S_pts(ip), p_pts(ip), "compress density vs density"))
    call collect_error(error, err)

    call stencil(EOS, T_pts(ip), S_pts(ip), p_pts(ip), 3, dp_fd, vals)
    tol = fd_trunc*abs(drho_dp) + 1.5*rho_round/dp_fd
    call check_real(err, fd4(vals(1,:), dp_fd), drho_dp, thr=tol, &
          more=pt_label(list_of_EOS(n), T_pts(ip), S_pts(ip), p_pts(ip), "compress drho_dp vs finite difference"))
    call collect_error(error, err)
  enddo ; enddo
end subroutine test_compress

!> Check that the scalar, 1-d array and index-range versions of each routine in MOM_EOS return
!! bitwise identical results (the tolerance is zero).
subroutine test_interfaces(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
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

    do k=1,np
      call calculate_density(T(k), S(k), p(k), r1, EOS)
      call calculate_spec_vol(T(k), S(k), p(k), s1, EOS)
      call calculate_density_derivs(T(k), S(k), p(k), a1, b1, EOS)
      call calculate_compress(T(k), S(k), p(k), c1, d1, EOS)
      write(lab, '(a," scalar vs array, point ",i0)') trim(get_EOS_name(list_of_EOS(n))), k
      call check_real(err, rho(k), r1, thr=0.0, more=trim(lab)//" density") ; call collect_error(error, err)
      call check_real(err, spv(k), s1, thr=0.0, more=trim(lab)//" spec_vol") ; call collect_error(error, err)
      call check_real(err, drdT(k), a1, thr=0.0, more=trim(lab)//" drho_dT") ; call collect_error(error, err)
      call check_real(err, drdS(k), b1, thr=0.0, more=trim(lab)//" drho_dS") ; call collect_error(error, err)
      call check_real(err, cr(k), c1, thr=0.0, more=trim(lab)//" compress rho") ; call collect_error(error, err)
      call check_real(err, cdp(k), d1, thr=0.0, more=trim(lab)//" compress drho_dp") ; call collect_error(error, err)
      call calculate_density_second_derivs(T(k), S(k), p(k), a1, b1, c1, e1, f1, EOS)
      call check_real(err, d2(1,k), a1, thr=0.0, more=trim(lab)//" drho_dS_dS") ; call collect_error(error, err)
      call check_real(err, d2(2,k), b1, thr=0.0, more=trim(lab)//" drho_dS_dT") ; call collect_error(error, err)
      call check_real(err, d2(3,k), c1, thr=0.0, more=trim(lab)//" drho_dT_dT") ; call collect_error(error, err)
      call check_real(err, d2(4,k), e1, thr=0.0, more=trim(lab)//" drho_dS_dP") ; call collect_error(error, err)
      call check_real(err, d2(5,k), f1, thr=0.0, more=trim(lab)//" drho_dT_dP") ; call collect_error(error, err)
      ! The elemental density function must also match
      call check_real(err, calculate_density_elem(EOS, T(k), S(k), p(k)), r1, thr=0.0, &
                      more=trim(lab)//" elemental density") ; call collect_error(error, err)

      ! With dom, points inside the range are identical to the full-array values and points outside
      ! the range are untouched.
      write(lab, '(a," dom=[2,4] vs full array, point ",i0)') trim(get_EOS_name(list_of_EOS(n))), k
      if ((k >= dom(1)) .and. (k <= dom(2))) then
        call check_real(err, rhoD(k), rho(k), thr=0.0, more=trim(lab)//" density") ; call collect_error(error, err)
        call check_real(err, spvD(k), spv(k), thr=0.0, more=trim(lab)//" spec_vol") ; call collect_error(error, err)
        call check_real(err, drdTD(k), drdT(k), thr=0.0, more=trim(lab)//" drho_dT") ; call collect_error(error, err)
        call check_real(err, drdSD(k), drdS(k), thr=0.0, more=trim(lab)//" drho_dS") ; call collect_error(error, err)
        call check_real(err, dsTD(k), dsT(k), thr=0.0, more=trim(lab)//" dSV_dT") ; call collect_error(error, err)
        call check_real(err, dsSD(k), dsS(k), thr=0.0, more=trim(lab)//" dSV_dS") ; call collect_error(error, err)
        call check_real(err, crD(k), cr(k), thr=0.0, more=trim(lab)//" compress rho") ; call collect_error(error, err)
        call check_real(err, cdpD(k), cdp(k), thr=0.0, more=trim(lab)//" compress drho_dp")
        call collect_error(error, err)
        call check_real(err, d2D(1,k), d2(1,k), thr=0.0, more=trim(lab)//" drho_dS_dS") ; call collect_error(error, err)
        call check_real(err, d2D(5,k), d2(5,k), thr=0.0, more=trim(lab)//" drho_dT_dP") ; call collect_error(error, err)
      else
        call check_real(err, rhoD(k), sentinel, thr=0.0, more=trim(lab)//" density untouched")
        call collect_error(error, err)
        call check_real(err, spvD(k), sentinel, thr=0.0, more=trim(lab)//" spec_vol untouched")
        call collect_error(error, err)
        call check_real(err, drdTD(k), sentinel, thr=0.0, more=trim(lab)//" drho_dT untouched")
        call collect_error(error, err)
        call check_real(err, cdpD(k), sentinel, thr=0.0, more=trim(lab)//" compress drho_dp untouched")
        call collect_error(error, err)
        call check_real(err, d2D(3,k), sentinel, thr=0.0, more=trim(lab)//" drho_dT_dT untouched")
        call collect_error(error, err)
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
  type(error_type), allocatable :: err ! The result of a single check
  type(EOS_type) :: EOS ! The equation of state structure
  real :: rho, rho_a, spv, spv_a ! Full and anomaly versions of density [kg m-3] and specific volume [m3 kg-1]
  real :: spv_ref ! The reference specific volume [m3 kg-1]
  integer :: n, ip

  spv_ref = 1.0 / 1027.0
  do n=1,size(list_of_EOS) ; do ip=1,n_test_pts
    call init_EOS(EOS, list_of_EOS(n))
    call calculate_density(T_pts(ip), S_pts(ip), p_pts(ip), rho, EOS)
    call calculate_density(T_pts(ip), S_pts(ip), p_pts(ip), rho_a, EOS, rho_ref=1027.0)
    call check_real(err, rho_a, rho - 1027.0, thr=1000.0*epsilon(1.0)*rho, &
          more=pt_label(list_of_EOS(n), T_pts(ip), S_pts(ip), p_pts(ip), "density(rho_ref) vs density - rho_ref"))
    call collect_error(error, err)
    call calculate_spec_vol(T_pts(ip), S_pts(ip), p_pts(ip), spv, EOS)
    call calculate_spec_vol(T_pts(ip), S_pts(ip), p_pts(ip), spv_a, EOS, spv_ref=spv_ref)
    call check_real(err, spv_a, spv - spv_ref, thr=1000.0*epsilon(1.0)*spv, &
          more=pt_label(list_of_EOS(n), T_pts(ip), S_pts(ip), p_pts(ip), "spec_vol(spv_ref) vs spec_vol - spv_ref"))
    call collect_error(error, err)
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
  type(error_type), allocatable :: err ! The result of a single check
  type(EOS_type) :: EOS ! The equation of state structure
  real :: rho, drho_dT, drho_dS, drho_dp ! The density and its derivatives [kg m-3], [kg m-3 degC-1],
                                         ! [kg m-3 ppt-1], [s2 m-2]
  integer :: n, ip

  do n=1,size(list_of_EOS) ; do ip=1,n_test_pts
    call init_EOS(EOS, list_of_EOS(n))
    call calculate_density_derivs(T_pts(ip), S_pts(ip), p_pts(ip), drho_dT, drho_dS, EOS)
    call calculate_compress(T_pts(ip), S_pts(ip), p_pts(ip), rho, drho_dp, EOS)
    call check(err, (rho > 1020.0) .and. (rho < 1060.0), "density out of range", &
               more=pt_label(list_of_EOS(n), T_pts(ip), S_pts(ip), p_pts(ip), "density"))
    call collect_error(error, err)
    call check(err, (drho_dp > 0.0) .and. (1.0/sqrt(drho_dp) > 1400.0) .and. (1.0/sqrt(drho_dp) < 1700.0), &
               "sound speed out of range", &
               more=pt_label(list_of_EOS(n), T_pts(ip), S_pts(ip), p_pts(ip), "1/sqrt(drho_dp)"))
    call collect_error(error, err)
    call check(err, drho_dS > 0.0, "drho_dS is not positive", &
               more=pt_label(list_of_EOS(n), T_pts(ip), S_pts(ip), p_pts(ip), "drho_dS"))
    call collect_error(error, err)
    if (T_pts(ip) > 20.0) then
      call check(err, drho_dT < 0.0, "drho_dT is not negative", &
                 more=pt_label(list_of_EOS(n), T_pts(ip), S_pts(ip), p_pts(ip), "drho_dT"))
      call collect_error(error, err)
    endif
  enddo ; enddo
end subroutine test_physical_sanity

!> Check the query functions and the fit ranges.
subroutine test_queries(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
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
    call check(err, trim(get_EOS_name(list_of_EOS(n))) == trim(expected_name(n)), "Wrong EOS name", &
               more="got "//trim(get_EOS_name(list_of_EOS(n)))//", expected "//trim(expected_name(n)))
    call collect_error(error, err)
    call check(err, query_compressible(EOS), "EOS should be compressible by default", &
               more=trim(expected_name(n)))
    call collect_error(error, err)
    call check(err, .not.EOS_quadrature(EOS), "EOS_quadrature should be false as set", more=trim(expected_name(n)))
    call collect_error(error, err)

    call EOS_fit_range(EOS, Tmin, Tmax, Smin, Smax, pmin, pmax)
    call check(err, (Tmin < Tmax) .and. (Smin < Smax) .and. (pmin < pmax), "Empty fit range", &
               more=trim(expected_name(n)))
    call collect_error(error, err)
    do ip=1,n_test_pts
      call check(err, (T_pts(ip) >= Tmin) .and. (T_pts(ip) <= Tmax) .and. (S_pts(ip) >= Smin) .and. &
                      (S_pts(ip) <= Smax) .and. (p_pts(ip) >= pmin) .and. (p_pts(ip) <= pmax), &
                 "Test point outside of the fit range", &
                 more=pt_label(list_of_EOS(n), T_pts(ip), S_pts(ip), p_pts(ip), "fit range"))
      call collect_error(error, err)
    enddo
  enddo

  call init_EOS(EOS, EOS_WRIGHT_FULL)
  call EOS_manual_init(EOS, Compressible=.false., EOS_quadrature=.true.)
  call check(err, .not.query_compressible(EOS), "Compressible=.false. is not reported", more="query_compressible")
  call collect_error(error, err)
  call check(err, EOS_quadrature(EOS), "EOS_quadrature=.true. is not reported", more="EOS_quadrature")
  call collect_error(error, err)

  ! EOS_domain: HI%isc - (HI%isd-1) - halo etc.
  HI%isd = 1 ; HI%isc = 4 ; HI%iec = 9 ; HI%ied = 12
  dom = EOS_domain(HI)
  call check(err, dom(1) == 4, "EOS_domain start index", more="EOS_domain(HI)")
  call collect_error(error, err)
  call check(err, dom(2) == 9, "EOS_domain end index", more="EOS_domain(HI)")
  call collect_error(error, err)
  dom = EOS_domain(HI, halo=2)
  call check(err, (dom(1) == 2) .and. (dom(2) == 11), "EOS_domain with a halo of 2 should be [2,11]", &
             more="EOS_domain(HI, halo=2)")
  call collect_error(error, err)
end subroutine test_queries

!> Check the linear equation of state against its exact analytic form.
!!
!! With R0, a, b and c for Rho_T0_S0, dRho_dT, dRho_dS and dRho_dp, rho = R0 + a*T + b*S + c*p.  The
!! derivatives are the coefficients and are returned exactly, all second derivatives are exactly
!! zero, and the density is a sum of products that is accurate to a few ulp.
subroutine test_linear_exact(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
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
    call check_real(err, rho, rho_exact, thr=4.0*epsilon(1.0)*rho_exact, &
                    more=pt_label(EOS_LINEAR, T_pts(ip), S_pts(ip), p_pts(ip), "density"))
    call collect_error(error, err)
    call calculate_density_derivs(T_pts(ip), S_pts(ip), p_pts(ip), drho_dT, drho_dS, EOS)
    call check_real(err, drho_dT, a, thr=0.0, more="linear drho_dT") ; call collect_error(error, err)
    call check_real(err, drho_dS, b, thr=0.0, more="linear drho_dS") ; call collect_error(error, err)
    call calculate_compress(T_pts(ip), S_pts(ip), p_pts(ip), rho_c, drho_dp, EOS)
    call check_real(err, drho_dp, c, thr=0.0, more="linear drho_dp") ; call collect_error(error, err)
    call calculate_density_second_derivs(T_pts(ip), S_pts(ip), p_pts(ip), dSS, dST, dTT, dSP, dTP, EOS)
    call check_real(err, dSS, 0.0, thr=0.0, more="linear drho_dS_dS") ; call collect_error(error, err)
    call check_real(err, dST, 0.0, thr=0.0, more="linear drho_dS_dT") ; call collect_error(error, err)
    call check_real(err, dTT, 0.0, thr=0.0, more="linear drho_dT_dT") ; call collect_error(error, err)
    call check_real(err, dSP, 0.0, thr=0.0, more="linear drho_dS_dP") ; call collect_error(error, err)
    call check_real(err, dTP, 0.0, thr=0.0, more="linear drho_dT_dP") ; call collect_error(error, err)
    call calculate_specific_vol_derivs((/ T_pts(ip) /), (/ S_pts(ip) /), (/ p_pts(ip) /), dSV_dT, dSV_dS, EOS)
    call check_real(err, dSV_dT(1), -a/rho_exact**2, thr=4.0*epsilon(1.0)*abs(a/rho_exact**2), &
                    more="linear dSV_dT") ; call collect_error(error, err)
    call check_real(err, dSV_dS(1), -b/rho_exact**2, thr=4.0*epsilon(1.0)*abs(b/rho_exact**2), &
                    more="linear dSV_dS") ; call collect_error(error, err)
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
  type(error_type), allocatable :: err ! The result of a single check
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
      call check_real(err, rho(n), ref, thr=1.0, &
            more=pt_label(list_of_EOS(n), T_pts(ip), S_pts(ip), p_pts(ip), "density vs UNESCO"))
      call collect_error(error, err)
    enddo
    call check_real(err, rho(i_rr), rho(i_rs), thr=1.0e-5*rho(i_rr), &
          more=pt_label(EOS_ROQUET_RHO, T_pts(ip), S_pts(ip), p_pts(ip), "density vs ROQUET_SPV"))
    call collect_error(error, err)
    call check_real(err, rho(i_w), rho(i_wr), thr=1000.0*epsilon(1.0)*rho(i_w), &
          more=pt_label(EOS_WRIGHT, T_pts(ip), S_pts(ip), p_pts(ip), "density vs WRIGHT_REDUCED"))
    call collect_error(error, err)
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
  type(error_type), allocatable :: err ! The result of a single check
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
      call check_real(err, dpa(i,j), dpa_q, thr=tol, &
                      more=trim(get_EOS_name(ids(n)))//" analytic dpa vs quadrature")
      call collect_error(error, err)
      tol = 1.0e-13 * G_e * rho_0 * (z_t(i,j) - z_b(i,j))**2
      call check_real(err, intz_dpa(i,j), intz_q, thr=tol, &
                      more=trim(get_EOS_name(ids(n)))//" analytic intz_dpa vs quadrature")
      call collect_error(error, err)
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
  type(error_type), allocatable :: err ! The result of a single check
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
      call check_real(err, dza(i,j), dza_q, thr=tol, &
                      more=trim(get_EOS_name(ids(n)))//" analytic dza vs quadrature")
      call collect_error(error, err)
      tol = 1.0e-13 * alpha_ref * (p_b(i,j) - p_t(i,j))**2
      call check_real(err, intp_dza(i,j), intp_q, thr=tol, &
                      more=trim(get_EOS_name(ids(n)))//" analytic intp_dza vs quadrature")
      call collect_error(error, err)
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

end module MOM_EOS_property_tests
