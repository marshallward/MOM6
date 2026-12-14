! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the bracketed Newton-bisection eigenvalue solver used in the baroclinic wave speed code.
module MOM_wave_speed_tests

use MOM_wave_speed, only : tridiag_det, bracketed_newton_step, tdma6
use testdrive, only : error_type, new_unittest, unittest_type
use MOM_testdrive_utils, only : check, check_real

implicit none ; private

public :: collect_tests

contains

!> Collect the wave speed solver tests.
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("bracketed newton step edge cases", test_newton_step_edge_cases), &
    new_unittest("uniform stratification modes", test_uniform_stratification_modes), &
    new_unittest("near extremum column convergence", test_near_extremum_column), &
    new_unittest("tridiagonal solver with a lambda that is an exact pole", test_tdma6_exact_pole), &
    new_unittest("determinant rescaling leaves the ratio of det to ddet", test_det_rescaling) ]
end subroutine collect_tests

!> Check the edge cases of a single bracketed Newton-bisection step.
subroutine test_newton_step_edge_cases(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: lam_n ! Eigenvalue estimate [s2 m-2]
  real :: dlam ! Eigenvalue update increment [s2 m-2]
  real :: xl_b, xr_b ! Active bracket endpoints [s2 m-2]
  real :: tol_num ! Floating-point comparison tolerance [s2 m-2]
  real :: big_val ! Large finite value near sqrt(huge) to test overflow safety [A]

  tol_num = 100.0 * epsilon(1.0)

  ! 1a. ddet == 0.0 (exact local extremum): must bisect cleanly without NaN
  xl_b = 1.0 ; xr_b = 1.5 ; lam_n = 1.0
  call bracketed_newton_step(lam_n, -1.0, 0.0, .false., 1, xl_b, xr_b, dlam)
  call check_real(error, lam_n, 1.25, more="1a (ddet==0) lam_n", thr=tol_num)
  call check_real(error, dlam, 0.25, more="1a (ddet==0) dlam", thr=tol_num)

  ! 1b. det == 0.0 (exact root, even with ddet == 0.0): must keep lam_n and return dlam == 0
  xl_b = 1.0 ; xr_b = 1.5 ; lam_n = 1.2
  call bracketed_newton_step(lam_n, 0.0, 0.0, .false., 1, xl_b, xr_b, dlam)
  call check_real(error, lam_n, 1.2, more="1b (det==0) lam_n", thr=tol_num)
  call check_real(error, dlam, 0.0, more="1b (det==0) dlam", thr=0.)
  call check_real(error, xl_b, lam_n, more="1b (det==0) xl_b", thr=0.)
  call check_real(error, xr_b, lam_n, more="1b (det==0) xr_b", thr=0.)

  ! 1c. Right overshoot (Newton step +2.0 exceeds xr_b=1.5): must fall back to bisection
  xl_b = 1.0 ; xr_b = 1.5 ; lam_n = 1.0
  call bracketed_newton_step(lam_n, -1.0, 0.5, .false., 1, xl_b, xr_b, dlam)
  call check_real(error, lam_n, 1.25, more="1c (right overshoot) lam_n", thr=tol_num)

  ! 1d. Wrong-sign derivative (Newton step -0.5 exits left of xl_b=1.0): must bisect
  xl_b = 1.0 ; xr_b = 1.5 ; lam_n = 1.0
  call bracketed_newton_step(lam_n, -1.0, -2.0, .false., 1, xl_b, xr_b, dlam)
  call check_real(error, lam_n, 1.25, more="1d (left exit) lam_n", thr=tol_num)

  ! 1e. Well-behaved interior Newton step: must match exact Newton update lam_n - det/ddet
  xl_b = 1.0 ; xr_b = 1.5 ; lam_n = 1.0
  call bracketed_newton_step(lam_n, -0.2, 1.0, .false., 1, xl_b, xr_b, dlam)
  call check_real(error, lam_n, 1.2, more="1e (interior Newton) lam_n", thr=tol_num)
  call check_real(error, dlam, 0.2, more="1e (interior Newton) dlam", thr=tol_num)

  ! 1f. Large rescaled det/ddet where det*ddet would overflow: sign test must not overflow
  big_val = sqrt(huge(1.0))
  xl_b = 1.0 ; xr_b = 1.5 ; lam_n = 1.0
  call bracketed_newton_step(lam_n, -10.0 * big_val, 100.0 * big_val, .false., 1, xl_b, xr_b, dlam)
  call check_real(error, lam_n, 1.1, more="1f (overflow safety) lam_n", thr=tol_num)

  ! 1g. Active bracket shrinking on itt > 1 (both right and left shrink cases)
  xl_b = 1.0 ; xr_b = 1.5 ; lam_n = 1.3
  call bracketed_newton_step(lam_n, 0.1, 1.0, .false., 2, xl_b, xr_b, dlam)
  call check_real(error, xr_b, 1.3, more="1g-right xr_b", thr=tol_num)
  call check_real(error, lam_n, 1.2, more="1g-right lam_n", thr=tol_num)
  xl_b = 1.0 ; xr_b = 1.5 ; lam_n = 1.2
  call bracketed_newton_step(lam_n, -0.1, 1.0, .false., 2, xl_b, xr_b, dlam)
  call check_real(error, xl_b, 1.2, more="1g-left xl_b", thr=tol_num)
  call check_real(error, lam_n, 1.3, more="1g-left lam_n", thr=tol_num)
end subroutine test_newton_step_edge_cases

!> Check that the solver finds the analytical eigenvalues of modes 2 to 4 for uniform stratification.
subroutine test_uniform_stratification_modes(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  integer, parameter :: kc_unif = 10   ! Number of layers for uniform-stratification test
  integer, parameter :: max_itt = 30   ! Maximum root-finding iterations
  real, parameter :: tol_solve = 0.001 ! Fractional eigenvalue tolerance [nondim]
  real, parameter :: c2_scale = 1.0 / (4096.0 * 4096.0) ! Row scaling factor [nondim]
  real :: Igu_u(kc_unif), Igl_u(kc_unif) ! Tridiagonal off-diagonals for uniform test [s2 m-2]
  real :: lam_1              ! Mode-1 eigenvalue [s2 m-2]
  real :: lam_n              ! Mode-n eigenvalue estimate [s2 m-2]
  real :: lam_true           ! Analytical eigenvalue [s2 m-2]
  real :: lam_prev           ! Previous mode eigenvalue for ordering check [s2 m-2]
  real :: dlam               ! Eigenvalue update increment [s2 m-2]
  real :: xl_b, xr_b         ! Active bracket endpoints [s2 m-2]
  real :: xbl, xbr           ! Initial bracket endpoints [s2 m-2]
  real :: det, ddet          ! Determinant and derivative in dynamically rescaled units [A]
  real :: det_l, ddet_l      ! Determinant and derivative at the left check point in rescaled units [A]
  real :: pi                 ! Pi [nondim]
  logical :: det_bl_pos      ! True if det(xbl) > 0
  character(len=16) :: mode_label ! A label for the mode being tested
  integer :: m, itt

  pi = 4.0 * atan(1.0)
  Igu_u(:) = 1.0
  Igl_u(:) = 1.0
  lam_1 = 2.0 * (1.0 - cos(pi / real(kc_unif)))
  lam_prev = lam_1
  do m=2,4
    write(mode_label, '("mode ",i0)') m
    lam_true = 2.0 * (1.0 - cos((real(m) * pi) / real(kc_unif)))
    xbl = lam_true - (0.15 * lam_1)
    xbr = lam_true + (0.25 * lam_1)
    call tridiag_det(Igu_u, Igl_u, 2, kc_unif, xbl, det_l, ddet_l, row_scale=c2_scale)
    det_bl_pos = (det_l > 0.0)
    xl_b = xbl ; xr_b = xbr ; lam_n = xbl
    do itt=1,max_itt
      call tridiag_det(Igu_u, Igl_u, 2, kc_unif, lam_n, det, ddet, row_scale=c2_scale)
      call bracketed_newton_step(lam_n, det, ddet, det_bl_pos, itt, xl_b, xr_b, dlam)
      if (abs(dlam) < tol_solve * lam_1) exit
    enddo
    call check_real(error, lam_n, lam_true, more=trim(mode_label)//" eigenvalue", thr=tol_solve * lam_1)
    call check(error, lam_n > lam_prev, more=trim(mode_label)//" eigenvalue exceeds that of the previous mode")
    call check(error, (lam_n >= xbl) .and. (lam_n <= xbr), &
               more=trim(mode_label)//" eigenvalue is within the initial bracket")
    lam_prev = lam_n
  enddo
end subroutine test_uniform_stratification_modes

!> Check the convergence of the solver for a near-extremum 49-layer column where the legacy Newton
!! iteration diverges.
subroutine test_near_extremum_column(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  integer, parameter :: kc_path = 49   ! Number of layers for near-extremum column test
  integer, parameter :: max_itt = 30   ! Maximum root-finding iterations
  real, parameter :: tol_solve = 0.001 ! Fractional eigenvalue tolerance [nondim]
  real, parameter :: c2_scale = 1.0 / (4096.0 * 4096.0) ! Row scaling factor [nondim]
  real :: Igu_p(kc_path), Igl_p(kc_path) ! Tridiagonal off-diagonals for pathological test [s2 m-2]
  real :: Hc(kc_path)        ! Layer thicknesses for pathological test [m]
  real :: z_int(kc_path+1)   ! Interface depths for pathological test [m]
  real :: gprime(kc_path)    ! Interface reduced gravities for pathological test [m s-2]
  real :: speed2_tot         ! Initial overestimate of mode-1 wave speed squared [m2 s-2]
  real :: lam_1              ! Mode-1 eigenvalue [s2 m-2]
  real :: lam_n              ! Mode-n eigenvalue estimate [s2 m-2]
  real :: lam_old            ! Legacy unsafeguarded Newton eigenvalue estimate [s2 m-2]
  real :: dlam               ! Eigenvalue update increment [s2 m-2]
  real :: xl_b, xr_b         ! Active bracket endpoints [s2 m-2]
  real :: xbl, xbr           ! Initial bracket endpoints [s2 m-2]
  real :: lam_lo, lam_hi     ! Bisection endpoints for locating det extremum [s2 m-2]
  real :: lam_mid, lam_min   ! Midpoint and located local extremum of det [s2 m-2]
  real :: det, ddet          ! Determinant and derivative in dynamically rescaled units [A]
  real :: det_l, det_r       ! Determinant at left/right check points in rescaled units [A]
  real :: ddet_l             ! Derivative of determinant at left check point in rescaled units [A]
  real :: arg                ! Nondimensional Gaussian depth argument [nondim]
  real :: N2_val             ! Buoyancy frequency squared [s-2]
  real :: eps_list(4)        ! Relative offsets past local minimum [nondim]
  logical :: det_bl_pos      ! True if det(xbl) > 0
  character(len=16) :: eps_label ! A label for the offset being tested
  integer :: k, itt, ieps

  Hc(1) = 200.0
  do k=2,kc_path
    Hc(k) = 90.0
  enddo
  z_int(1) = 0.0
  do k=1,kc_path
    z_int(k+1) = z_int(k) + Hc(k)
  enddo
  Igu_p(:) = 0.0
  Igl_p(:) = 0.0
  gprime(:) = 0.0
  speed2_tot = 0.0
  do k=2,kc_path
    arg = (z_int(k) - 500.0) / 300.0
    N2_val = 3.0e-7 + (5.0e-6 * exp(-(arg * arg)))
    gprime(k) = N2_val * (0.5 * (Hc(k-1) + Hc(k)))
    Igl_p(k) = 1.0 / (gprime(k) * Hc(k))
    Igu_p(k) = 1.0 / (gprime(k) * Hc(k-1))
    speed2_tot = speed2_tot + (gprime(k) * (Hc(k-1) + Hc(k)))
  enddo

  ! Solve for mode 1 using the safeguarded mode-1 iteration
  lam_1 = 1.0 / speed2_tot
  do itt=1,max_itt
    call tridiag_det(Igu_p, Igl_p, 2, kc_path, lam_1, det, ddet, row_scale=c2_scale)
    if ((ddet >= 0.0) .or. (-det > -0.5 * lam_1 * ddet)) then
      lam_1 = 0.5 * lam_1
      dlam = -lam_1
    else
      dlam = - det / ddet
      lam_1 = lam_1 + dlam
    endif
    if (abs(dlam) < tol_solve * lam_1) exit
  enddo

  ! Locate local minimum of det between lam_1 and lam_2 where ddet crosses 0 from - to +
  lam_lo = 1.1 * lam_1
  lam_hi = 2.5 * lam_1
  do itt=1,60
    lam_mid = 0.5 * (lam_lo + lam_hi)
    call tridiag_det(Igu_p, Igl_p, 2, kc_path, lam_mid, det, ddet, row_scale=c2_scale)
    if (ddet < 0.0) then
      lam_lo = lam_mid
    else
      lam_hi = lam_mid
    endif
  enddo
  lam_min = lam_hi
  xbr = 3.5 * lam_1

  eps_list = (/ 0.015228, 1.0e-3, 1.0e-6, 1.0e-9 /)
  do ieps=1,4
    write(eps_label, '("ieps=",i0)') ieps
    xbl = lam_min + (eps_list(ieps) * lam_1)
    call tridiag_det(Igu_p, Igl_p, 2, kc_path, xbl, det_l, ddet_l, row_scale=c2_scale)
    det_bl_pos = (det_l > 0.0)

    ! Confirm the legacy unsafeguarded Newton loop escapes the bracket at eps=1e-6
    if (ieps == 3) then
      lam_old = xbl
      do itt=1,max_itt
        call tridiag_det(Igu_p, Igl_p, 2, kc_path, lam_old, det, ddet, row_scale=c2_scale)
        if (ddet == 0.0) exit
        dlam = - det / ddet
        lam_old = lam_old + dlam
        if (abs(dlam) < tol_solve * lam_1) exit
      enddo
      call check(error, .not.((lam_old >= xbl) .and. (lam_old <= xbr)), &
                 more="legacy Newton iteration escapes the bracket at "//trim(eps_label))
    endif

    ! Run safeguarded Newton-bisection
    xl_b = xbl ; xr_b = xbr ; lam_n = xbl
    do itt=1,max_itt
      call tridiag_det(Igu_p, Igl_p, 2, kc_path, lam_n, det, ddet, row_scale=c2_scale)
      call bracketed_newton_step(lam_n, det, ddet, det_bl_pos, itt, xl_b, xr_b, dlam)
      if (abs(dlam) < tol_solve * lam_1) exit
    enddo

    ! Verify convergence, bracket containment, ordering (c2 < c1), and root sign change
    call tridiag_det(Igu_p, Igl_p, 2, kc_path, lam_n - (tol_solve * lam_1), det_l, ddet_l, row_scale=c2_scale)
    call tridiag_det(Igu_p, Igl_p, 2, kc_path, lam_n + (tol_solve * lam_1), det_r, ddet_l, row_scale=c2_scale)
    call check(error, abs(dlam) < tol_solve * lam_1, more="final step is converged, "//trim(eps_label))
    call check(error, (lam_n >= xbl) .and. (lam_n <= xbr), more="eigenvalue is within the bracket, "//trim(eps_label))
    call check(error, lam_n > lam_1, more="eigenvalue exceeds the mode-1 eigenvalue, "//trim(eps_label))
    call check(error, .not.((det_l /= 0.0) .and. (det_r /= 0.0) .and. ((det_l > 0.0) .eqv. (det_r > 0.0))), &
               more="determinant changes sign across the root, "//trim(eps_label))
  enddo
end subroutine test_near_extremum_column

!> Check that the Thomas algorithm in tdma6 perturbs a scalar that makes a pivot exactly zero, and then solves
!! the system for the perturbed scalar, by comparing with the solution of the 2 x 2 system by Cramer's rule.
subroutine test_tdma6_exact_pole(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: a(2), c(2)   ! The lower and upper diagonals [s2 m-2]
  real :: y(2)         ! The right hand side on entry and the solution on exit [m2 s-2]
  real :: lam_use      ! The perturbed value of lam [s2 m-2]
  real :: det_m        ! The determinant of the matrix [s4 m-4]
  real :: x1, x2       ! The expected solution [m2 s-2]

  ! In the first case the second pivot, (a2+c2) - lam - a2*c1/((a1+c1) - lam) = 4 - 1 - 3*2/2, is exactly zero
  a = [1., 3.] ; c = [2., 1.]
  y = [1., 2.]
  call tdma6(2, a, c, 1.0, y)
  lam_use = (1. + 1.e-5) * 1.0
  ! The matrix is [ (a1+c1)-lam, -c1 ; -a2, (a2+c2)-lam ]
  det_m = (((a(1)+c(1)) - lam_use) * ((a(2)+c(2)) - lam_use)) - (c(1) * a(2))
  x1 = ((1. * ((a(2)+c(2)) - lam_use)) + (c(1) * 2.)) / det_m
  x2 = ((((a(1)+c(1)) - lam_use) * 2.) + (a(2) * 1.)) / det_m
  call check_real(error, y(1), x1, thr=1.0e-8*abs(x1), more="tdma6 exact pole in row 2, x1")
  call check_real(error, y(2), x2, thr=1.0e-8*abs(x2), more="tdma6 exact pole in row 2, x2")

  ! In the second case the first pivot, (a1+c1) - lam, is exactly zero
  a = [1., 3.] ; c = [2., 1.]
  y = [1., 2.]
  call tdma6(2, a, c, 3.0, y)
  lam_use = (1. + 1.e-5) * 3.0
  det_m = (((a(1)+c(1)) - lam_use) * ((a(2)+c(2)) - lam_use)) - (c(1) * a(2))
  x1 = ((1. * ((a(2)+c(2)) - lam_use)) + (c(1) * 2.)) / det_m
  x2 = ((((a(1)+c(1)) - lam_use) * 2.) + (a(2) * 1.)) / det_m
  call check_real(error, y(1), x1, thr=1.0e-8*abs(x1), more="tdma6 exact pole in row 1, x1")
  call check_real(error, y(2), x2, thr=1.0e-8*abs(x2), more="tdma6 exact pole in row 1, x2")
end subroutine test_tdma6_exact_pole

!> Check that the dynamic rescaling of the determinant in tridiag_det, which is triggered by determinants that
!! are larger or smaller than 2**40, leaves the ratio det/ddet that is used by the Newton iteration unchanged.
!! For a diagonal matrix with n equal diagonal elements d, det/ddet = -d/n.
subroutine test_det_rescaling(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: a(8), c(8)    ! The off-diagonals, which are zero [s2 m-2]
  real :: det, ddet     ! The determinant and its derivative in rescaled units [various]
  real :: d             ! The diagonal element [s2 m-2]
  integer :: ie

  a(:) = 0. ; c(:) = 0.
  do ie=1,2
    d = merge(4096., 1./4096., ie == 1)
    call tridiag_det(a, c, 1, 6, -d, det, ddet, 1.0)
    call check_real(error, det/ddet, -d/6., thr=1.0e-12*d, more="det/ddet is unchanged by rescaling, "// &
                    merge("large", "small", ie == 1))
    call check(error, (abs(det) < 1.0e12) .and. (abs(det) > 1.0e-12), more="the determinant is rescaled, "// &
               merge("large", "small", ie == 1))
  enddo
end subroutine test_det_rescaling

end module MOM_wave_speed_tests
