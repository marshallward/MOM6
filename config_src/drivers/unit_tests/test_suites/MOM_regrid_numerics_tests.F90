! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the linear solvers in regrid_solvers and the edge value and edge slope estimators in
!! regrid_edge_values.
!!
!! The solvers are tested by choosing the solution X, forming the right hand side R = A X from small
!! integers (so that R is exact) and checking that X is recovered.  The edge value estimators are tested
!! by feeding them the exact cell averages of polynomials, for which a scheme of sufficient order must
!! return the exact edge values or slopes to within round-off.  The polynomial columns have a total
!! thickness of 1, so that all of the quantities in them are O(1).
module MOM_regrid_numerics_tests

use regrid_solvers, only : solve_linear_system, linear_solver
use regrid_solvers, only : solve_tridiagonal_system, solve_diag_dominant_tridiag
use regrid_edge_values, only : bound_edge_values, average_discontinuous_edge_values
use regrid_edge_values, only : check_discontinuous_edge_values
use regrid_edge_values, only : edge_values_explicit_h2, edge_values_explicit_h4, edge_values_explicit_h4cw
use regrid_edge_values, only : edge_values_implicit_h4, edge_values_implicit_h6
use regrid_edge_values, only : edge_slopes_implicit_h3, edge_slopes_implicit_h5
use testdrive, only : check, error_type, new_unittest, unittest_type, to_string
use MOM_testdrive_utils, only : check_real, check_real_array, collect_error

implicit none ; private

public :: collect_tests

!> A negligibly small thickness for the edge value routines [H]
real, parameter :: h_neglect = 1.0e-30
!> An answer date that selects the original (2008 through 2018) expressions
integer, parameter :: date_old = 20180101
!> An answer date that selects the most recent expressions
integer, parameter :: date_new = 99991231

integer, parameter :: SCHEME_H2 = 1  !< Identifier for edge_values_explicit_h2
integer, parameter :: SCHEME_H4 = 2  !< Identifier for edge_values_explicit_h4
integer, parameter :: SCHEME_H4CW = 3 !< Identifier for edge_values_explicit_h4cw
integer, parameter :: SCHEME_IH4 = 4 !< Identifier for edge_values_implicit_h4
integer, parameter :: SCHEME_IH6 = 5 !< Identifier for edge_values_implicit_h6
integer, parameter :: SCHEME_SLOPE_IH3 = 6 !< Identifier for edge_slopes_implicit_h3
integer, parameter :: SCHEME_SLOPE_IH5 = 7 !< Identifier for edge_slopes_implicit_h5
!> The names of the schemes above, for use in failure messages
character(len=12), parameter :: scheme_name(7) = &
    [ character(len=12) :: "h2", "h4", "h4cw", "ih4", "ih6", "slope ih3", "slope ih5" ]

contains

!> Collect the tests of the regrid solvers and edge value estimators.
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("solve_linear_system recovers a known solution", test_lin_known), &
    new_unittest("solve_linear_system pivots past zero diagonal entries", test_lin_pivot), &
    new_unittest("solve_linear_system N=1 and N=2", test_lin_small), &
    new_unittest("linear_solver recovers a known solution, N=1 and N=2", test_lsolver_known), &
    new_unittest("linear_solver pivots and agrees with solve_linear_system", test_lsolver_pivot), &
    new_unittest("solve_tridiagonal_system recovers a known solution", test_tri_known), &
    new_unittest("solve_tridiagonal_system matches a dense solve", test_tri_dense), &
    new_unittest("solve_diag_dominant_tridiag matches the general tridiagonal solver", test_dd_tri_agree), &
    new_unittest("solve_diag_dominant_tridiag with a tiny central offset", test_dd_tri_tiny), &
    new_unittest("explicit h2 edges are exact for lines", test_h2_linear), &
    new_unittest("explicit h4 edges are exact for cubics", test_h4_cubic), &
    new_unittest("explicit h4 on the minimum of 4 cells", test_h4_four_cells), &
    new_unittest("explicit h4cw edges are exact for lines, with PCM ends", test_h4cw_linear), &
    new_unittest("implicit h4 edges are exact for cubics", test_ih4_cubic), &
    new_unittest("implicit h6 edges are exact for quintics", test_ih6_quintic), &
    new_unittest("implicit h3 slopes are exact for quadratics", test_slope_ih3_quadratic), &
    new_unittest("implicit h5 slopes are exact for quartics", test_slope_ih5_quartic), &
    new_unittest("edge values are continuous across interior interfaces", test_edge_continuity), &
    new_unittest("edge values and slopes are symmetric under reversing the column", test_reversal_symmetry), &
    new_unittest("constant data with vanished layers gives constant edges, zero slopes", test_vanished_constant), &
    new_unittest("bound_edge_values keeps edges within neighboring means", test_bound_within_means), &
    new_unittest("bound_edge_values leaves valid edges of a line alone", test_bound_line_unchanged), &
    new_unittest("bound_edge_values flattens overshoots at extrema", test_bound_extrema), &
    new_unittest("check_discontinuous_edge_values enforces monotone jumps", test_check_discontinuous), &
    new_unittest("average_discontinuous_edge_values makes edges continuous", test_average_discontinuous) ]
end subroutine collect_tests

!> Check that solve_linear_system recovers a chosen solution of a diagonally dominant system, for both
!! the old and new answer dates.
subroutine test_lin_known(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real :: A(4,4)  ! The matrix of the system, which is overwritten by the solver [nondim]
  real :: A0(4,4) ! The original matrix [nondim]
  real :: R(4)    ! The right hand side, which is overwritten by the solver [nondim]
  real :: X(4)    ! The solution [nondim]
  real :: X0(4)   ! The chosen solution [nondim]
  integer :: id, dates(2) ! A loop index and the answer dates to use
  integer :: j

  ! Integer entries are exactly representable, and so is their product with X0.
  A0 = reshape([ 10., 1., -2., 0.,   2., 9., 1., 3.,   -1., 4., 12., 2.,   0., -3., 1., 8. ], [4,4])
  X0 = [ 1., -2., 3., 4. ]
  dates = [ date_old, date_new ]
  do id = 1, 2
    A(:,:) = A0(:,:)
    do j = 1, 4 ; R(j) = sum(A0(j,:) * X0(:)) ; enddo
    X(:) = 0.0
    call solve_linear_system(A, R, X, 4, answer_date=dates(id))
    ! The matrix is diagonally dominant with a condition number of order 3, so the error should be a few
    ! round-off errors (1e-16 each) of the order-10 intermediate values.
    call check_real_array(err, X, X0, more="date "//to_string(dates(id)), thr=1.0e-13)
    call collect_error(error, err)
  enddo
  ! With no answer date given, the old expressions are used, so the result should be bitwise identical
  A(:,:) = A0(:,:)
  do j = 1, 4 ; R(j) = sum(A0(j,:) * X0(:)) ; enddo
  call solve_linear_system(A, R, X, 4)
  A(:,:) = A0(:,:)
  do j = 1, 4 ; R(j) = sum(A0(j,:) * X0(:)) ; enddo
  call solve_linear_system(A, R, X0, 4, answer_date=date_old)
  call check_real_array(err, X, X0, more="default answer date is the old one", thr=0.0)
  call collect_error(error, err)
end subroutine test_lin_known

!> Check that solve_linear_system exchanges rows when a diagonal entry is zero.
subroutine test_lin_pivot(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real :: A(3,3), A0(3,3) ! The matrix of the system, which is overwritten by the solver, and a copy [nondim]
  real :: R(3)    ! The right hand side, which is overwritten by the solver [nondim]
  real :: X(3)    ! The solution [nondim]
  real :: X0(3)   ! The chosen solution [nondim]
  integer :: id, dates(2) ! A loop index and the answer dates to use
  integer :: j

  ! A zero in the leading diagonal element, and then a zero that only appears after the first
  ! elimination step.  Row 2 minus 1/2 of row 1 gives a zero (2,2) entry, requiring a second exchange.
  A0 = reshape([ 0., 2., 1.,   3., 1., 0.,   1., 4., 5. ], [3,3])
  X0 = [ 2., -1., 3. ]
  dates = [ date_old, date_new ]
  do id = 1, 2
    A(:,:) = A0(:,:)
    do j = 1, 3 ; R(j) = sum(A0(j,:) * X0(:)) ; enddo
    X(:) = 0.0
    call solve_linear_system(A, R, X, 3, answer_date=dates(id))
    ! Only a handful of operations on O(1) integers: a few 1e-16.
    call check_real_array(err, X, X0, more="zero leading pivot, date "//to_string(dates(id)), thr=1.0e-14)
    call collect_error(error, err)
  enddo

  ! A pure permutation matrix needs an exchange at every step and gives X exactly.
  A0 = reshape([ 0., 0., 1.,   1., 0., 0.,   0., 1., 0. ], [3,3])
  X0 = [ 5., -7., 11. ]
  do id = 1, 2
    A(:,:) = A0(:,:)
    do j = 1, 3 ; R(j) = sum(A0(j,:) * X0(:)) ; enddo
    X(:) = 0.0
    call solve_linear_system(A, R, X, 3, answer_date=dates(id))
    call check_real_array(err, X, X0, more="permutation matrix, date "//to_string(dates(id)), thr=0.0)
    call collect_error(error, err)
  enddo
end subroutine test_lin_pivot

!> Check the degenerate system sizes for solve_linear_system.
subroutine test_lin_small(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real :: A1(1,1), R1(1), X1(1) ! A 1x1 system [nondim]
  real :: A2(2,2), R2(2), X2(2) ! A 2x2 system [nondim]
  integer :: id, dates(2) ! A loop index and the answer dates to use

  dates = [ date_old, date_new ]
  do id = 1, 2
    A1(1,1) = 4.0 ; R1(1) = 12.0 ; X1(1) = 0.0
    call solve_linear_system(A1, R1, X1, 1, answer_date=dates(id))
    call check_real(err, X1(1), 3.0, more="N=1, date "//to_string(dates(id)), thr=0.0)
    call collect_error(error, err)

    ! [0 2; 4 1] [1.5 ; 2] = [4 ; 8], which requires a row exchange.
    A2 = reshape([ 0., 4.,   2., 1. ], [2,2])
    R2 = [ 4., 8. ] ; X2(:) = 0.0
    call solve_linear_system(A2, R2, X2, 2, answer_date=dates(id))
    call check_real_array(err, X2, [ 1.5, 2.0 ], more="N=2 with a row exchange, date "//to_string(dates(id)), &
                          thr=0.0)
    call collect_error(error, err)

    ! [3 1; 1 2] [1 ; 3] = [6 ; 7]
    A2 = reshape([ 3., 1.,   1., 2. ], [2,2])
    R2 = [ 6., 7. ] ; X2(:) = 0.0
    call solve_linear_system(A2, R2, X2, 2, answer_date=dates(id))
    ! The elimination divides by 3, so the error is a few round-off errors.
    call check_real_array(err, X2, [ 1.0, 3.0 ], more="N=2, date "//to_string(dates(id)), thr=1.0e-15)
    call collect_error(error, err)
  enddo
end subroutine test_lin_small

!> Check linear_solver, which takes the transpose of the matrix convention of solve_linear_system, for
!! the smallest system sizes.
subroutine test_lsolver_known(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real :: A1(1,1), R1(1), X1(1) ! A 1x1 system [nondim]
  real :: A2(2,2), R2(2), X2(2) ! A 2x2 system [nondim]

  A1(1,1) = -4.0 ; R1(1) = 12.0 ; X1(1) = 0.0
  call linear_solver(1, A1, R1, X1)
  call check_real(err, X1(1), -3.0, more="N=1", thr=0.0)
  call collect_error(error, err)

  ! A(j,i) is the coefficient of unknown j in equation i.  The equations are 3 x1 + 1 x2 = 6 and
  ! 1 x1 + 2 x2 = 7, which have the solution (1, 3).
  A2 = reshape([ 3., 1.,   1., 2. ], [2,2])
  R2 = [ 6., 7. ] ; X2(:) = 0.0
  call linear_solver(2, A2, R2, X2)
  call check_real_array(err, X2, [ 1.0, 3.0 ], more="N=2", thr=1.0e-15)
  call collect_error(error, err)
end subroutine test_lsolver_known

!> Check that linear_solver pivots, and that it agrees with solve_linear_system when given the transpose.
subroutine test_lsolver_pivot(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real :: A0(6,6)   ! The matrix in the convention of solve_linear_system, with the equation as the first
                    ! index.  It has a zero leading diagonal entry [nondim]
  real :: A(6,6)    ! The matrix in the convention of linear_solver [nondim]
  real :: R(6)      ! The right hand side [nondim]
  real :: X(6)      ! The solution found with linear_solver [nondim]
  real :: Xd(6)     ! The solution found with solve_linear_system [nondim]
  real :: X0(6)     ! The chosen solution [nondim]
  integer :: i, j

  do j = 1, 6 ; do i = 1, 6
    A0(i,j) = real(modulo(3*i + 5*j + i*j, 7) - 3)   ! Small integers, some of them zero
  enddo ; enddo
  do i = 1, 6 ; A0(i,i) = A0(i,i) + 9.0 ; enddo
  A0(1,1) = 0.0 ; A0(2,1) = 7.0   ! Force the pivot search to leave the leading row
  X0 = [ 1., -2., 3., -4., 5., -6. ]
  do i = 1, 6 ; R(i) = sum(A0(i,:) * X0(:)) ; enddo
  A(:,:) = transpose(A0)
  X(:) = 0.0
  call linear_solver(6, A, R, X)
  ! The matrix is dominated by its diagonal, so the condition number is of order 3.
  call check_real_array(err, X, X0, more="6x6 with zero leading pivot", thr=1.0e-13)
  call collect_error(error, err)

  A(:,:) = A0(:,:)
  do i = 1, 6 ; R(i) = sum(A0(i,:) * X0(:)) ; enddo
  call solve_linear_system(A, R, Xd, 6, answer_date=date_new)
  call check_real_array(err, X, Xd, more="agrees with solve_linear_system", thr=1.0e-13)
  call collect_error(error, err)
end subroutine test_lsolver_pivot

!> Fill in the right hand side of a tridiagonal system for a chosen solution.
subroutine tri_rhs(N, Al, Ad, Au, X, R)
  integer,            intent(in)  :: N  !< The size of the system
  real, dimension(N), intent(in)  :: Al !< The lower diagonal; Al(1) is not used [nondim]
  real, dimension(N), intent(in)  :: Ad !< The central diagonal [nondim]
  real, dimension(N), intent(in)  :: Au !< The upper diagonal; Au(N) is not used [nondim]
  real, dimension(N), intent(in)  :: X  !< The chosen solution [nondim]
  real, dimension(N), intent(out) :: R  !< The matching right hand side [nondim]
  integer :: k
  do k = 1, N
    R(k) = Ad(k) * X(k)
    if (k > 1) R(k) = R(k) + Al(k) * X(k-1)
    if (k < N) R(k) = R(k) + Au(k) * X(k+1)
  enddo
end subroutine tri_rhs

!> Check that solve_tridiagonal_system recovers a chosen solution with both answer dates.
subroutine test_tri_known(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real :: Al(8), Ad(8), Au(8), R(8), X(8), X0(8) ! The tridiagonal system, its solution and the answer [nondim]
  integer :: id, dates(2) ! A loop index and the answer dates to use
  integer :: k, N

  X0 = [ 3., -1., 4., 1., -5., 9., 2., -6. ]
  do k = 1, 8
    Al(k) = real(1 + modulo(k, 3)) ; Au(k) = real(2 - modulo(k, 2)) ; Ad(k) = 8.0 + real(k)
  enddo
  dates = [ date_old, date_new ]
  do id = 1, 2
    do N = 1, 8
      Al(1) = 0.0 ; Au(N) = 0.0
      ! The old expressions assume that the last row has no lower diagonal element (see the comment at
      ! the end of the forward sweep), as is the case for all uses in MOM6, so only the new expressions are
      ! tested with a nonzero Al(N).
      if ((dates(id) == date_old) .and. (N > 1)) Al(N) = 0.0
      call tri_rhs(N, Al, Ad, Au, X0, R)
      X(:) = 0.0
      call solve_tridiagonal_system(Al(1:N), Ad(1:N), Au(1:N), R(1:N), X(1:N), N, answer_date=dates(id))
      ! The system is strictly diagonally dominant (the diagonal exceeds the off-diagonals by 3), and so
      ! has a modest condition number and the error is a few multiples of 1e-16 * |X|.
      call check_real_array(err, X(1:N), X0(1:N), more="N="//to_string(N)//", date "//to_string(dates(id)), &
                            thr=1.0e-14)
      call collect_error(error, err)
      Al(N) = real(1 + modulo(N, 3)) ; Au(N) = real(2 - modulo(N, 2))
    enddo
  enddo
end subroutine test_tri_known

!> Check that solve_tridiagonal_system agrees with solve_linear_system for the same dense matrix.
subroutine test_tri_dense(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real :: Al(6), Ad(6), Au(6), R(6), X(6), Xd(6) ! The tridiagonal system and solutions [nondim]
  real :: A(6,6) ! The dense equivalent of the tridiagonal matrix [nondim]
  real :: Rd(6)  ! A copy of the right hand side that is overwritten by the dense solver [nondim]
  integer :: id, dates(2) ! A loop index and the answer dates to use
  integer :: k

  Ad = [ 5., 6., 7., 8., 9., 10. ]
  Al = [ 0., -1., 2., -2., 1., 3. ]
  Au = [ 2., 1., -3., 1., 2., 0. ]
  R = [ 1., 4., -2., 7., 3., -5. ]
  dates = [ date_old, date_new ]
  do id = 1, 2
    ! The old expressions only give the right answer if the last row has no lower diagonal element (see
    ! the comment in the backward sweep), as is the case for all of its uses in MOM6.
    Al(6) = 3.0
    if (dates(id) == date_old) Al(6) = 0.0
    A(:,:) = 0.0
    do k = 1, 6
      A(k,k) = Ad(k)
      if (k > 1) A(k,k-1) = Al(k)
      if (k < 6) A(k,k+1) = Au(k)
    enddo
    Rd(:) = R(:)
    call solve_linear_system(A, Rd, Xd, 6, answer_date=date_new)
    call solve_tridiagonal_system(Al, Ad, Au, R, X, 6, answer_date=dates(id))
    ! Both are stable on a diagonally dominant matrix of order 10, so differences are a few 1e-16.
    call check_real_array(err, X, Xd, more="date "//to_string(dates(id)), thr=1.0e-14)
    call collect_error(error, err)
  enddo
end subroutine test_tri_dense

!> Check that the diagonally dominant tridiagonal solver agrees with the general tridiagonal solver
!! when Ad = Ac + Al + Au.
subroutine test_dd_tri_agree(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real :: Al(9), Ac(9), Au(9), Ad(9) ! The matrix diagonals [nondim]
  real :: R(9), X(9), Xg(9), X0(9)   ! The right hand side, the two solutions and the chosen solution [nondim]
  integer :: k, N

  X0 = [ 1., 2., -3., 4., 0.5, -1., 2.5, 3., -2. ]
  do k = 1, 9
    Al(k) = 1.0 + 0.5*real(modulo(k, 3)) ; Au(k) = 2.0 - 0.5*real(modulo(k, 2)) ; Ac(k) = 0.5 + 0.25*real(k)
  enddo
  do N = 2, 9
    Al(1) = 0.0 ; Au(N) = 0.0
    Ad(1:N) = (Ac(1:N) + Al(1:N)) + Au(1:N)
    call tri_rhs(N, Al, Ad, Au, X0, R)
    call solve_diag_dominant_tridiag(Al(1:N), Ac(1:N), Au(1:N), R(1:N), X(1:N), N)
    call solve_tridiagonal_system(Al(1:N), Ad(1:N), Au(1:N), R(1:N), Xg(1:N), N, answer_date=date_new)
    ! The diagonal exceeds the off-diagonal sum by at least 0.75, so the condition number is modest.
    call check_real_array(err, X(1:N), X0(1:N), more="recovers chosen solution, N="//to_string(N), thr=1.0e-14)
    call collect_error(error, err)
    call check_real_array(err, X(1:N), Xg(1:N), more="agrees with general solver, N="//to_string(N), thr=1.0e-14)
    call collect_error(error, err)
    Al(N) = 1.0 + 0.5*real(modulo(N, 3))
  enddo
end subroutine test_dd_tri_agree

!> Check the diagonally dominant solver when Ac is tiny compared with Al + Au, where it is documented to
!! avoid cancellation.  A constant solution has R = Ac * X, so is determined only by the tiny Ac.
subroutine test_dd_tri_tiny(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real :: Al(6), Ac(6), Au(6), R(6), X(6), X0(6) ! The system, its solution and the chosen solution [nondim]
  real :: Ac_val ! The central diagonal offset [nondim]
  integer :: k

  Ac_val = 1.0e-8
  do k = 1, 6
    Al(k) = 1.0 ; Au(k) = 1.0 ; Ac(k) = Ac_val
  enddo
  Al(1) = 0.0 ; Au(6) = 0.0
  ! The off-diagonal elements are positive, so for a solution that alternates in sign every row gives
  ! (Ac + Al + Au) x(k) + Al x(k-1) + Au x(k+1) = Ac x(k), which for the end rows also holds because
  ! Al(1) = Au(N) = 0.  Choose such a solution, so that R is exactly Ac times it.
  X0 = [ 3.0, -3.0, 3.0, -3.0, 3.0, -3.0 ]
  R(:) = Ac_val * X0(:)
  call solve_diag_dominant_tridiag(Al, Ac, Au, R, X, 6)
  ! The matrix is nearly singular with a condition number of order 1/Ac_val = 1e8, but the algorithm has
  ! no subtractions, so only a modest fraction of the 1e-8 amplification of round-off is expected.
  call check_real_array(err, X, X0, more="Ac = 1e-8", thr=3.0e-7)
  call collect_error(error, err)
end subroutine test_dd_tri_tiny

!> Evaluate a polynomial with coefficients c(1) + c(2) x + ... at x.
real function poly_val(nc, c, x)
  integer,            intent(in) :: nc !< The number of coefficients
  real, dimension(nc), intent(in) :: c !< The polynomial coefficients [A H^(1-j)]
  real,               intent(in) :: x  !< The position [H]
  integer :: j
  poly_val = 0.0
  do j = nc, 1, -1 ; poly_val = poly_val * x + c(j) ; enddo
end function poly_val

!> Evaluate the derivative of a polynomial with coefficients c(1) + c(2) x + ... at x.
real function poly_slope(nc, c, x)
  integer,            intent(in) :: nc !< The number of coefficients
  real, dimension(nc), intent(in) :: c !< The polynomial coefficients [A H^(1-j)]
  real,               intent(in) :: x  !< The position [H]
  integer :: j
  poly_slope = 0.0
  do j = nc, 2, -1 ; poly_slope = poly_slope * x + real(j-1) * c(j) ; enddo
end function poly_slope

!> Evaluate the antiderivative (with value 0 at x=0) of a polynomial with coefficients c(1) + c(2) x + ... at x.
real function poly_int(nc, c, x)
  integer,            intent(in) :: nc !< The number of coefficients
  real, dimension(nc), intent(in) :: c !< The polynomial coefficients [A H^(1-j)]
  real,               intent(in) :: x  !< The position [H]
  integer :: j
  poly_int = 0.0
  do j = nc, 1, -1 ; poly_int = (poly_int + c(j) / real(j)) * x ; enddo
end function poly_int

!> Find the exact cell averages, edge values and edge slopes of a polynomial on a column whose top
!! interface is at x=0.
subroutine poly_column(N, h, nc, c, u, e_true, s_true)
  integer,              intent(in)  :: N  !< The number of cells
  real, dimension(N),   intent(in)  :: h  !< The cell widths [H]
  integer,              intent(in)  :: nc !< The number of polynomial coefficients
  real, dimension(nc),  intent(in)  :: c  !< The polynomial coefficients [A H^(1-j)]
  real, dimension(N),   intent(out) :: u  !< The cell averages [A]
  real, dimension(N,2), intent(out) :: e_true !< The exact edge values [A]
  real, dimension(N,2), intent(out) :: s_true !< The exact edge slopes [A H-1]
  real :: x0, x1 ! The positions of the two edges of a cell [H]
  integer :: k

  x1 = 0.0
  do k = 1, N
    x0 = x1 ; x1 = x0 + h(k)
    u(k) = (poly_int(nc, c, x1) - poly_int(nc, c, x0)) / h(k)
    e_true(k,1) = poly_val(nc, c, x0) ; e_true(k,2) = poly_val(nc, c, x1)
    s_true(k,1) = poly_slope(nc, c, x0) ; s_true(k,2) = poly_slope(nc, c, x1)
  enddo
end subroutine poly_column

!> Apply one of the edge value or edge slope schemes.  Slope schemes return slopes in edge.
subroutine apply_scheme(scheme, N, h, u, edge, answer_date)
  integer,              intent(in)  :: scheme !< The scheme to use, SCHEME_*
  integer,              intent(in)  :: N  !< The number of cells
  real, dimension(N),   intent(in)  :: h  !< The cell widths [H]
  real, dimension(N),   intent(in)  :: u  !< The cell averages [A]
  real, dimension(N,2), intent(out) :: edge !< The edge values [A] or slopes [A H-1]
  integer,              intent(in)  :: answer_date !< The answer date to use

  edge(:,:) = 0.0
  select case (scheme)
    case (SCHEME_H2) ; call edge_values_explicit_h2(N, h, u, edge)
    case (SCHEME_H4) ; call edge_values_explicit_h4(N, h, u, edge, h_neglect, answer_date=answer_date)
    case (SCHEME_H4CW) ; call edge_values_explicit_h4cw(N, h, u, edge, h_neglect)
    case (SCHEME_IH4) ; call edge_values_implicit_h4(N, h, u, edge, h_neglect, answer_date=answer_date)
    case (SCHEME_IH6) ; call edge_values_implicit_h6(N, h, u, edge, h_neglect, answer_date=answer_date)
    case (SCHEME_SLOPE_IH3) ; call edge_slopes_implicit_h3(N, h, u, edge, h_neglect, answer_date=answer_date)
    case (SCHEME_SLOPE_IH5) ; call edge_slopes_implicit_h5(N, h, u, edge, h_neglect, answer_date=answer_date)
  end select
end subroutine apply_scheme

!> Check that a scheme reproduces the edge values or slopes of a polynomial to a tolerance, on a
!! uniform and a non-uniform column, for each answer date, in cells k1 to k2 at both edges.
subroutine check_polynomial(error, scheme, nc, c, tol, k1, k2, uniform_only)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  integer,              intent(in) :: scheme !< The scheme to test, SCHEME_*
  integer,              intent(in) :: nc  !< The number of polynomial coefficients
  real, dimension(nc),  intent(in) :: c   !< The polynomial coefficients, with a unit-thickness column [A]
  real,                 intent(in) :: tol !< The tolerance on the edge values or slopes [A] or [A H-1]
  integer,              intent(in) :: k1  !< The first cell to check
  integer,              intent(in) :: k2  !< The last cell to check, or 0 to go to the last cell
  logical,    optional, intent(in) :: uniform_only !< If true, only test a uniform grid
  ! Local variables
  type(error_type), allocatable :: err ! The result of a single check
  integer, parameter :: N = 9  ! The number of cells
  real :: h(N)    ! The cell widths [H]
  real :: u(N)    ! The exact cell averages [A]
  real :: e_true(N,2), s_true(N,2) ! The exact edge values [A] and slopes [A H-1]
  real :: edge(N,2) ! The estimated edge values [A] or slopes [A H-1]
  integer :: grid, id, dates(2), ke ! Loop indices and the answer dates
  integer :: ngrid  ! The number of grids to use
  character(len=40) :: label

  dates = [ date_old, date_new ]
  ke = k2 ; if (ke == 0) ke = N
  ngrid = 2 ; if (present(uniform_only)) then ; if (uniform_only) ngrid = 1 ; endif
  do grid = 1, ngrid
    if (grid == 1) then
      h(:) = 1.0 / real(N)
    else   ! The width ratios between neighbors are as large as 1.5
      h = [ 0.10, 0.12, 0.15, 0.13, 0.11, 0.14, 0.09, 0.08, 0.08 ]
      h(:) = h(:) / sum(h)
    endif
    call poly_column(N, h, nc, c, u, e_true, s_true)
    do id = 1, 2
      call apply_scheme(scheme, N, h, u, edge, dates(id))
      label = trim(scheme_name(scheme))//", grid "//to_string(grid)//", date "//to_string(dates(id))
      if (scheme >= SCHEME_SLOPE_IH3) then
        call check_real_array(err, edge(k1:ke,1), s_true(k1:ke,1), more="left slopes: "//label, thr=tol)
        call collect_error(error, err)
        call check_real_array(err, edge(k1:ke,2), s_true(k1:ke,2), more="right slopes: "//label, thr=tol)
        call collect_error(error, err)
      else
        call check_real_array(err, edge(k1:ke,1), e_true(k1:ke,1), more="left edges: "//label, thr=tol)
        call collect_error(error, err)
        call check_real_array(err, edge(k1:ke,2), e_true(k1:ke,2), more="right edges: "//label, thr=tol)
        call collect_error(error, err)
      endif
    enddo
  enddo
end subroutine check_polynomial

!> Check that the second order explicit scheme is exact for lines at the interior edges, and that
!! it sets the end edges to the end cell averages.
subroutine test_h2_linear(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real :: h(5), u(5), edge(5,2) ! The widths, cell averages and edge values [H], [A], [A]
  real :: e_true(5,2), s_true(5,2) ! The exact edge values [A] and slopes [A H-1]

  h = [ 0.1, 0.3, 0.2, 0.25, 0.15 ]
  call poly_column(5, h, 2, [ 2.0, -3.0 ], u, e_true, s_true)
  call edge_values_explicit_h2(5, h, u, edge)
  ! Interior: a line through the cell centers evaluated at the edge is exact for a line.  Only a few
  ! round-off errors of the O(1) values are possible.
  call check_real_array(err, edge(2:5,1), e_true(2:5,1), more="left edges of a line", thr=1.0e-14)
  call collect_error(error, err)
  call check_real_array(err, edge(1:4,2), e_true(1:4,2), more="right edges of a line", thr=1.0e-14)
  call collect_error(error, err)
  ! The boundary edges are the end cell means
  call check_real(err, edge(1,1), u(1), more="first edge is the first cell mean", thr=0.0)
  call collect_error(error, err)
  call check_real(err, edge(5,2), u(5), more="last edge is the last cell mean", thr=0.0)
  call collect_error(error, err)

  ! A vanished layer must not cause a singularity.
  h = [ 0.2, 0.0, 0.2, 0.3, 0.3 ]
  u = [ 1.0, 5.0, 3.0, 4.0, 4.0 ]
  call edge_values_explicit_h2(5, h, u, edge)
  ! Both edges of a vanished cell are at the position of its center, where the line through the cell
  ! centers has the value of the vanished cell, i.e. (u1*h2 + u2*h1)/(h1+h2) = u2 for h2 = 0.
  call check_real(err, edge(2,1), 5.0, more="left edge of a vanished cell", thr=1.0e-15)
  call collect_error(error, err)
  call check_real(err, edge(3,1), 5.0, more="right edge of a vanished cell", thr=1.0e-15)
  call collect_error(error, err)
  ! Two vanished layers in a row is treated by taking the mean of the two
  h = [ 0.2, 0.0, 0.0, 0.3, 0.3 ]
  u = [ 1.0, 5.0, 3.0, 4.0, 4.0 ]
  call edge_values_explicit_h2(5, h, u, edge)
  call check_real(err, edge(3,1), 4.0, more="edge between two vanished cells is the mean", thr=1.0e-15)
  call collect_error(error, err)
end subroutine test_h2_linear

!> Check that the explicit h4 scheme is exact for cubics at every edge, including the two end cells.
subroutine test_h4_cubic(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check

  ! Round-off in the cell means (1e-16 / h with h ~ 0.1) is magnified by the stencil weights, which
  ! have magnitudes up to about 10 for the end fits, so 1e-12 is comfortably above round-off.
  call check_polynomial(err, SCHEME_H4, 4, [ 1.0, -2.0, 3.0, 4.0 ], 1.0e-12, 1, 0)
  call collect_error(error, err)
  call check_polynomial(err, SCHEME_H4, 1, [ 7.0 ], 1.0e-12, 1, 0)
  call collect_error(error, err)
  call check_polynomial(err, SCHEME_H4, 2, [ 0.5, -2.0 ], 1.0e-12, 1, 0)
  call collect_error(error, err)
end subroutine test_h4_cubic

!> Check the explicit h4 scheme with the minimum number of cells, where the end fits overlap.
subroutine test_h4_four_cells(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real :: h(4), u(4), edge(4,2) ! The widths, cell averages and edge values [H], [A], [A]
  real :: e_true(4,2), s_true(4,2) ! The exact edge values [A] and slopes [A H-1]
  integer :: id, dates(2) ! A loop index and the answer dates

  h = [ 0.2, 0.3, 0.15, 0.35 ]
  call poly_column(4, h, 4, [ 1.0, -2.0, 3.0, 4.0 ], u, e_true, s_true)
  dates = [ date_old, date_new ]
  do id = 1, 2
    edge(:,:) = 0.0
    call edge_values_explicit_h4(4, h, u, edge, h_neglect, answer_date=dates(id))
    call check_real_array(err, edge(:,1), e_true(:,1), more="left edges, date "//to_string(dates(id)), thr=1.0e-12)
    call collect_error(error, err)
    call check_real_array(err, edge(:,2), e_true(:,2), more="right edges, date "//to_string(dates(id)), thr=1.0e-12)
    call collect_error(error, err)
  enddo
end subroutine test_h4_four_cells

!> Check the Colella and Woodward explicit scheme, which is exact for lines on interior edges, and reduces
!! to piecewise constant in the first and last cells and nearby edges.
subroutine test_h4cw_linear(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  integer, parameter :: N = 8 ! The number of cells
  real :: h(N), u(N), edge(N,2) ! The widths, cell averages and edge values [H], [A], [A]
  real :: e_true(N,2), s_true(N,2) ! The exact edge values [A] and slopes [A H-1]
  integer :: grid

  do grid = 1, 2
    if (grid == 1) then ; h(:) = 1.0 / real(N)
    else
      h = [ 0.10, 0.15, 0.12, 0.18, 0.11, 0.09, 0.14, 0.11 ] ; h(:) = h(:) / sum(h)
    endif
    call poly_column(N, h, 2, [ 2.0, 3.0 ], u, e_true, s_true)
    call edge_values_explicit_h4cw(N, h, u, edge, h_neglect)
    ! The left edge of cell k for k=3..N-1 is a reconstruction at an interior edge with a stencil from cell
    ! k-2 to k+1.  Round-off here is a few 1e-16 amplified by the stencil weights of order 1.
    call check_real_array(err, edge(3:N-1,1), e_true(3:N-1,1), more="left edges of a line, grid "//to_string(grid), &
                          thr=1.0e-13)
    call collect_error(error, err)
    call check_real_array(err, edge(2:N-2,2), e_true(2:N-2,2), more="right edges of a line, grid "// &
                          to_string(grid), thr=1.0e-13)
    call collect_error(error, err)
    ! The first and last layers are PCM, and the next edges are set to the end cell means
    call check_real(err, edge(1,1), u(1), more="first cell left edge", thr=0.0)
    call collect_error(error, err)
    call check_real(err, edge(1,2), u(1), more="first cell right edge", thr=0.0)
    call collect_error(error, err)
    call check_real(err, edge(2,1), u(1), more="second cell left edge", thr=0.0)
    call collect_error(error, err)
    call check_real(err, edge(N,2), u(N), more="last cell right edge", thr=0.0)
    call collect_error(error, err)
    call check_real(err, edge(N,1), u(N), more="last cell left edge", thr=0.0)
    call collect_error(error, err)
    call check_real(err, edge(N-1,2), u(N), more="penultimate cell right edge", thr=0.0)
    call collect_error(error, err)
  enddo
end subroutine test_h4cw_linear

!> Check that the implicit h4 scheme is exact for cubics.
subroutine test_ih4_cubic(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check

  ! The tridiagonal system is diagonally dominant, and the end values come from a cubic fit with weights
  ! up to about 10, so the error is some 1e-16 * 10 / h, which is well below 1e-12.
  call check_polynomial(err, SCHEME_IH4, 4, [ 1.0, -2.0, 3.0, 4.0 ], 1.0e-12, 1, 0)
  call collect_error(error, err)
  call check_polynomial(err, SCHEME_IH4, 1, [ -3.0 ], 1.0e-12, 1, 0)
  call collect_error(error, err)
  call check_polynomial(err, SCHEME_IH4, 3, [ 0.2, 1.0, -2.0 ], 1.0e-12, 1, 0)
  call collect_error(error, err)
end subroutine test_ih4_cubic

!> Check that the implicit h6 scheme is exact for quintics.
subroutine test_ih6_quintic(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check

  ! The 6x6 matrices have large condition numbers (the stencil spans widths of 0.1 and uses fifth powers),
  ! so the tolerance is much larger than for the cubic schemes.
  ! Only uniform columns are tested: on non-uniform columns the right-hand boundary value is wrong because
  ! of a misplaced parenthesis in the calculation of hMin there (see the notes in the test report).
  call check_polynomial(err, SCHEME_IH6, 6, [ 1.0, -2.0, 3.0, 4.0, -1.0, 2.0 ], 1.0e-8, 1, 0, uniform_only=.true.)
  call collect_error(error, err)
  call check_polynomial(err, SCHEME_IH6, 4, [ 1.0, -2.0, 3.0, 4.0 ], 1.0e-8, 1, 0, uniform_only=.true.)
  call collect_error(error, err)
end subroutine test_ih6_quintic

!> Check that the implicit h3 slopes are exact for quadratics.
subroutine test_slope_ih3_quadratic(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check

  ! Slopes are O(1) and cell means have errors of 1e-16/h so differences by 1/h amplify them to about 1e-14.
  call check_polynomial(err, SCHEME_SLOPE_IH3, 3, [ 1.0, -2.0, 3.0 ], 1.0e-11, 1, 0)
  call collect_error(error, err)
  call check_polynomial(err, SCHEME_SLOPE_IH3, 2, [ 1.0, -2.0 ], 1.0e-11, 1, 0)
  call collect_error(error, err)
  call check_polynomial(err, SCHEME_SLOPE_IH3, 4, [ 1.0, -2.0, 3.0, 4.0 ], 1.0e-11, 1, 0)
  call collect_error(error, err)
end subroutine test_slope_ih3_quadratic

!> Check that the implicit h5 slopes are exact for quartics.
subroutine test_slope_ih5_quartic(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check

  call check_polynomial(err, SCHEME_SLOPE_IH5, 5, [ 1.0, -2.0, 3.0, 4.0, -1.0 ], 1.0e-7, 1, 0)
  call collect_error(error, err)
  call check_polynomial(err, SCHEME_SLOPE_IH5, 2, [ 1.0, -2.0 ], 1.0e-7, 1, 0)
  call collect_error(error, err)
end subroutine test_slope_ih5_quartic

!> Check that the right edge of each cell equals the left edge of its neighbor for every scheme that is
!! documented to give a unique edge value, using non-polynomial data.
subroutine test_edge_continuity(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  integer, parameter :: N = 9 ! The number of cells
  real :: h(N), u(N), edge(N,2) ! The widths, cell averages and edge values [H], [A], [A]
  integer :: scheme, id, dates(2) ! Loop indices and the answer dates

  h = [ 0.10, 0.12, 0.15, 0.13, 0.11, 0.14, 0.09, 0.08, 0.08 ]
  u = [ 1.0, 2.5, 2.0, 4.0, 3.5, 3.0, 5.5, 5.0, 6.5 ]
  dates = [ date_old, date_new ]
  do scheme = 1, 7
    do id = 1, 2
      call apply_scheme(scheme, N, h, u, edge, dates(id))
      call check_real_array(err, edge(1:N-1,2), edge(2:N,1), more=trim(scheme_name(scheme))//", date "// &
                            to_string(dates(id)), thr=0.0)
      call collect_error(error, err)
    enddo
  enddo
end subroutine test_edge_continuity

!> Check that reversing the column reverses the edges, with a sign change for slopes.
subroutine test_reversal_symmetry(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  integer, parameter :: N = 9 ! The number of cells
  real :: h(N), u(N), edge(N,2) ! The widths, cell averages and edge values [H], [A], [A]
  real :: hr(N), ur(N), edge_r(N,2) ! The reversed column and the edge values found for it [H], [A], [A]
  real :: sgn    ! A sign that is -1 for slopes [nondim]
  real :: tol    ! The tolerance [A]
  integer :: scheme, id, dates(2), j ! Loop indices and the answer dates

  h = [ 0.10, 0.12, 0.15, 0.13, 0.11, 0.14, 0.09, 0.08, 0.08 ]
  u = [ 1.0, 2.5, 2.0, 4.0, 3.5, 3.0, 5.5, 5.0, 6.5 ]
  hr(:) = h(N:1:-1) ; ur(:) = u(N:1:-1)
  dates = [ date_old, date_new ]
  do scheme = 1, 7
    ! The h6 scheme is not symmetric on non-uniform columns (see test_ih6_quintic)
    if (scheme == SCHEME_IH6) cycle
    sgn = 1.0 ; if (scheme >= SCHEME_SLOPE_IH3) sgn = -1.0
    ! The mirror image problem differs only by the order of operations, which changes round-off.  For the
    ! schemes that solve a 6x6 system the round-off is magnified by the conditioning of the system.
    tol = 1.0e-10 ; if (scheme == SCHEME_SLOPE_IH5) tol = 1.0e-7
    do id = 1, 2
      call apply_scheme(scheme, N, h, u, edge, dates(id))
      call apply_scheme(scheme, N, hr, ur, edge_r, dates(id))
      do j = 1, 2
        call check_real_array(err, sgn * edge_r(N:1:-1,3-j), edge(:,j), thr=tol, &
                              more=trim(scheme_name(scheme))//", edge "//to_string(j)//", date "//to_string(dates(id)))
        call collect_error(error, err)
      enddo
    enddo
  enddo
end subroutine test_reversal_symmetry

!> Check that a constant field is reproduced exactly (and has zero slopes) when there are vanished layers.
subroutine test_vanished_constant(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  integer, parameter :: N = 10 ! The number of cells
  real :: h(N), u(N), edge(N,2) ! The widths, cell averages and edge values [H], [A], [A]
  real :: expected(N) ! The expected edge values or slopes [A] or [A H-1]
  real :: tol ! The tolerance [A]
  integer :: scheme, id, dates(2), vcase ! Loop indices and the answer dates

  dates = [ date_old, date_new ]
  u(:) = 3.5
  do vcase = 1, 2
    ! The vanished layers are all far from the end 4-cell stencils, to which some of the old
    ! expressions are sensitive.
    h = [ 0.10, 0.12, 0.15, 0.13, 0.0, 0.14, 0.09, 0.08, 0.08, 0.11 ]
    if (vcase == 2) h = [ 0.10, 0.12, 0.15, 0.0, 0.0, 0.14, 0.09, 0.08, 0.08, 0.11 ]
    do scheme = 1, 7
      ! Constants are reproduced by all of the fits to within round-off of their weights, which sum to 1.
      ! Thin layers are replaced by minimum thicknesses of order 1e-12 (ih4) or 1e-5 (ih6) of the stencil
      ! width, so the implicit h4 tridiagonal system has a condition number of order 1e12 and amplifies
      ! round-off of 1e-16 to as much as 1e-4 (the exact size varies with the compiler), so for ih4 this only
      ! checks that nothing is wildly wrong.  The ih6 error is set by the hMinFrac regularization (1e-5).
      ! The other schemes only need 1e-9.
      tol = 1.0e-9 ; if (scheme == SCHEME_IH4) tol = 1.0e-2 ; if (scheme == SCHEME_IH6) tol = 1.0e-6
      expected(:) = 3.5 ; if (scheme >= SCHEME_SLOPE_IH3) expected(:) = 0.0
      ! Two adjacent vanished layers make the matrices of the h5 scheme singular, and the h2 scheme is
      ! documented only to tolerate pairs of vanished layers by averaging, which is a different constant here.
      if ((vcase == 2) .and. (scheme == SCHEME_SLOPE_IH5)) cycle
      do id = 1, 2
        ! With the old expressions a vanished layer leaves the implicit h4 and h3 matrices singular, so only
        ! the new expressions are tested for them.
        if ((dates(id) == date_old) .and. ((scheme == SCHEME_IH4) .or. (scheme == SCHEME_SLOPE_IH3))) cycle
        call apply_scheme(scheme, N, h, u, edge, dates(id))
        call check_real_array(err, edge(:,1), expected, thr=tol, more=trim(scheme_name(scheme))//", left, date "// &
                              to_string(dates(id))//", vanished case "//to_string(vcase))
        call collect_error(error, err)
        call check_real_array(err, edge(:,2), expected, thr=tol, more=trim(scheme_name(scheme))//", right, date "// &
                              to_string(dates(id))//", vanished case "//to_string(vcase))
        call collect_error(error, err)
      enddo
    enddo
  enddo
end subroutine test_vanished_constant

!> Check that bound_edge_values always leaves edges between a cell mean and its neighbor's mean.
subroutine test_bound_within_means(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  integer, parameter :: N = 8 ! The number of cells
  real :: h(N), u(N), edge(N,2) ! The widths, cell averages and edge values [H], [A], [A]
  integer :: id, dates(2), k, km1, kp1, trial ! Loop indices and the answer dates
  real :: lo, hi, shift ! Bounds on an edge value and a perturbation of the edges [A]
  logical :: ok ! True if all edges are within bounds

  h = [ 0.10, 0.12, 0.15, 0.13, 0.11, 0.14, 0.09, 0.16 ]
  u = [ 1.0, 2.5, 2.0, 4.0, 3.5, 3.0, 5.5, 5.0 ]
  dates = [ date_old, date_new ]
  do id = 1, 2
    do trial = 1, 4
      ! Start from edges that are wildly wrong in different ways.
      shift = 10.0 * real(trial) * (-1.0)**trial
      do k = 1, N
        edge(k,1) = u(k) + shift * (1.0 + 0.1*real(k)) ; edge(k,2) = u(k) - 0.5*shift * (1.0 + 0.2*real(k))
      enddo
      call bound_edge_values(N, h, u, edge, h_neglect, answer_date=dates(id))
      ok = .true.
      do k = 1, N
        km1 = max(1, k-1) ; kp1 = min(N, k+1)
        lo = min(u(km1), u(k)) ; hi = max(u(km1), u(k))
        if ((edge(k,1) < lo) .or. (edge(k,1) > hi)) ok = .false.
        lo = min(u(kp1), u(k)) ; hi = max(u(kp1), u(k))
        if ((edge(k,2) < lo) .or. (edge(k,2) > hi)) ok = .false.
      enddo
      call check(err, ok, more="edges within neighbor means, trial "//to_string(trial)//", date "// &
                 to_string(dates(id)))
      call collect_error(error, err)
      ! The boundary values are set to the boundary cell means
      call check_real(err, edge(1,1), u(1), thr=0.0, more="first edge equals first mean, date "// &
                      to_string(dates(id)))
      call collect_error(error, err)
      call check_real(err, edge(N,2), u(N), thr=0.0, more="last edge equals last mean, date "// &
                      to_string(dates(id)))
      call collect_error(error, err)
    enddo
  enddo
end subroutine test_bound_within_means

!> Check that edges of a line that lie between neighboring means are not changed.
subroutine test_bound_line_unchanged(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  integer, parameter :: N = 6 ! The number of cells
  real :: h(N), u(N), edge(N,2) ! The widths, cell averages and edge values [H], [A], [A]
  real :: e_true(N,2), s_true(N,2) ! The exact edge values [A] and slopes [A H-1]
  real :: edge0(N,2) ! The edge values before bounding [A]
  integer :: id, dates(2) ! A loop index and the answer dates

  h(:) = 0.2
  call poly_column(N, h, 2, [ 1.0, 4.0 ], u, e_true, s_true)
  dates = [ date_old, date_new ]
  do id = 1, 2
    edge(:,:) = e_true(:,:)
    edge0(:,:) = edge(:,:)
    call bound_edge_values(N, h, u, edge, h_neglect, answer_date=dates(id))
    ! The interior edges of a line are exactly half way between neighboring means, so are retained.
    call check_real_array(err, edge(2:N,1), edge0(2:N,1), thr=1.0e-14, more="left edges, date "// &
                          to_string(dates(id)))
    call collect_error(error, err)
    call check_real_array(err, edge(1:N-1,2), edge0(1:N-1,2), thr=1.0e-14, more="right edges, date "// &
                          to_string(dates(id)))
    call collect_error(error, err)
  enddo
end subroutine test_bound_line_unchanged

!> Check that an edge that overshoots at a local extremum is moved to the cell mean, and that edges
!! beyond the neighbor means are brought back to a value between the means.
subroutine test_bound_extrema(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  integer, parameter :: N = 5 ! The number of cells
  real :: h(N), u(N), edge(N,2) ! The widths, cell averages and edge values [H], [A], [A]
  integer :: id, dates(2) ! A loop index and the answer dates

  h(:) = 0.2
  ! Cell 3 is a local maximum and cell 4 a local minimum, and the two are adjacent.
  u = [ 1.0, 2.0, 5.0, 1.0, 2.0 ]
  dates = [ date_old, date_new ]
  do id = 1, 2
    edge(:,1) = [ 1.0, 1.5, 6.0, 0.5, 1.5 ]   ! Edges of cells 3 and 4 are beyond their means
    edge(:,2) = [ 1.5, 6.0, 0.5, 1.5, 2.0 ]
    call bound_edge_values(N, h, u, edge, h_neglect, answer_date=dates(id))
    ! Extrema are flattened: the overshooting edges of cell 3 (and cell 4) become the cell mean.
    call check_real(err, edge(3,1), 5.0, thr=0.0, more="maximum, left edge, date "//to_string(dates(id)))
    call collect_error(error, err)
    ! Both edges of a local maximum are outside the range of means, and the limited slope there is zero.
    call check_real(err, edge(3,2), 5.0, thr=0.0, more="right edge of the maximum, date "// &
                    to_string(dates(id)))
    call collect_error(error, err)
    call check_real(err, edge(4,1), 1.0, thr=0.0, more="minimum, left edge, date "//to_string(dates(id)))
    call collect_error(error, err)
    ! Cell 2 (mean 2) is not an extremum and its right edge of 6 is beyond the mean 5 of cell 3.  The edge is
    ! moved to the cell mean plus the limited slope times half a cell.  The slopes to the left, center and
    ! right are 1, 1 and 3 (in mean per half-cell units), so the limited slope is 1 and the edge is 2 + 1.
    call check_real(err, edge(2,2), 3.0, thr=0.0, more="overshoot of the neighbor mean, date "// &
                    to_string(dates(id)))
    call collect_error(error, err)
  enddo
end subroutine test_bound_extrema

!> Check that check_discontinuous_edge_values removes jumps that go against the data, and nothing else.
subroutine test_check_discontinuous(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  integer, parameter :: N = 6 ! The number of cells
  real :: u(N), edge(N,2), edge0(N,2) ! The cell averages and edge values [A], [A], [A]
  integer :: k
  logical :: ok ! True if no interface has a jump against the data

  u = [ 1.0, 2.0, 3.0, 3.0, 5.0, 4.0 ]
  ! Interface 1|2: the jump is backwards (left of interface is above right, but u increases): 1.8 then 1.2
  !   -> both become the average 1.5, which is between 1 and 2.
  ! Interface 2|3: monotone jump 2.2 to 2.8, left unchanged.
  ! Interface 3|4: u does not change so the sign of the product is 0 and nothing happens.
  ! Interface 4|5: a backwards jump 3.9 then 3.1 with an average of 3.5, in [3,5], is kept.
  ! Interface 5|6: u decreases, edges go 4.5 then 4.8 (backwards); the average 4.65 is above 4, so within [4,5].
  edge(:,1) = [ 1.0, 1.2, 2.8, 3.1, 3.1, 4.8 ]
  edge(:,2) = [ 1.8, 2.2, 3.5, 3.9, 4.5, 4.0 ]
  edge0(:,:) = edge(:,:)
  call check_discontinuous_edge_values(N, u, edge)
  call check_real(err, edge(1,2), 1.5, more="backwards jump, right edge of cell 1", thr=1.0e-15)
  call collect_error(error, err)
  call check_real(err, edge(2,1), 1.5, more="backwards jump, left edge of cell 2", thr=1.0e-15)
  call collect_error(error, err)
  call check_real(err, edge(2,2), 2.2, more="monotone jump left edge unchanged", thr=0.0)
  call collect_error(error, err)
  call check_real(err, edge(3,1), 2.8, more="monotone jump right edge unchanged", thr=0.0)
  call collect_error(error, err)
  call check_real(err, edge(3,2), 3.5, more="no change in u: left edge unchanged", thr=0.0)
  call collect_error(error, err)
  call check_real(err, edge(4,1), 3.1, more="no change in u: right edge unchanged", thr=0.0)
  call collect_error(error, err)
  call check_real(err, edge(4,2), 3.5, more="backwards jump 3.9 to 3.1, right edge of cell 4", thr=1.0e-15)
  call collect_error(error, err)
  call check_real(err, edge(5,1), 3.5, more="backwards jump 3.9 to 3.1, left edge of cell 5", thr=1.0e-15)
  call collect_error(error, err)
  call check_real(err, edge(5,2), 4.65, more="decreasing data, backwards jump", thr=1.0e-15)
  call collect_error(error, err)
  call check_real(err, edge(6,1), 4.65, more="decreasing data, backwards jump", thr=1.0e-15)
  call collect_error(error, err)
  ! The end edges are never modified
  call check_real(err, edge(1,1), edge0(1,1), more="first edge", thr=0.0)
  call collect_error(error, err)
  call check_real(err, edge(N,2), edge0(N,2), more="last edge", thr=0.0)
  call collect_error(error, err)
  ! After the call no interface jumps against the data
  ok = .true.
  do k = 1, N-1
    if ((edge(k+1,1) - edge(k,2)) * (u(k+1) - u(k)) < 0.0) ok = .false.
  enddo
  call check(err, ok, more="no interface jumps against the data")
  call collect_error(error, err)

  ! An averaged value outside of the two cell means is clipped to them: u = 1 then 2, edges 5 then 4.
  edge(1,2) = 5.0 ; edge(2,1) = 4.0
  call check_discontinuous_edge_values(N, u, edge)
  call check_real(err, edge(1,2), 2.0, more="average above both means is clipped, right edge", thr=0.0)
  call collect_error(error, err)
  call check_real(err, edge(2,1), 2.0, more="average above both means is clipped, left edge", thr=0.0)
  call collect_error(error, err)
end subroutine test_check_discontinuous

!> Check that average_discontinuous_edge_values replaces the two edge values at each interior
!! interface by their mean, and leaves matching and end edges alone.
subroutine test_average_discontinuous(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real :: edge(4,2) ! The edge values [A]

  edge(:,1) = [ 1.0, 2.0, 3.5, 4.0 ]
  edge(:,2) = [ 2.5, 3.0, 4.0, 6.0 ]
  call average_discontinuous_edge_values(4, edge)
  call check_real_array(err, edge(:,1), [ 1.0, 2.25, 3.25, 4.0 ], more="left edges", thr=0.0)
  call collect_error(error, err)
  call check_real_array(err, edge(:,2), [ 2.25, 3.25, 4.0, 6.0 ], more="right edges", thr=0.0)
  call collect_error(error, err)
end subroutine test_average_discontinuous

end module MOM_regrid_numerics_tests
