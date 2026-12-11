! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the high-order reconstruction kernels (P1M, P3M and PQM), the polynomial helper
!! functions and the density-target interpolation in regrid_interp.
!!
!! The piecewise polynomials are stored in the coefficients of the local cell coordinate xi, which
!! runs from 0 at the left edge of a cell to 1 at its right edge, so that
!! u(xi) = coef(1) + coef(2)*xi + coef(3)*xi^2 + ...  The mean of such a cell is sum(coef(i)/i).
module MOM_ALE_reconstruction_tests

use polynomial_functions, only : evaluation_polynomial, first_derivative_polynomial, integration_polynomial
use P1M_functions, only : P1M_interpolation, P1M_boundary_extrapolation
use P3M_functions, only : P3M_interpolation, P3M_boundary_extrapolation
use P3M_functions, only : build_cubic_interpolant, is_cubic_monotonic, monotonize_cubic
use PQM_functions, only : PQM_reconstruction, PQM_boundary_extrapolation, PQM_boundary_extrapolation_v1
use regrid_edge_values, only : edge_values_explicit_h2, edge_values_implicit_h4, edge_slopes_implicit_h3
use regrid_interp, only : interp_CS_type, set_interp_scheme, set_interp_extrap, set_interp_answer_date
use regrid_interp, only : regridding_set_ppolys, build_and_interpolate_grid, DEGREE_MAX
use testdrive, only : check, error_type, new_unittest, unittest_type
use MOM_testdrive_utils, only : check_real, check_real_array, collect_error

implicit none ; private

public :: collect_tests

!> The number of cells in the standard test column
integer, parameter :: nz = 10
!> The widths of the cells in the standard, mildly non-uniform, test column [H]
real, parameter :: h_std(nz) = [1.0, 1.2, 0.9, 1.1, 1.3, 1.0, 0.8, 1.2, 1.1, 0.9]
!> A negligibly small width used in the reconstructions [H]
real, parameter :: h_neglect = 1.0e-30
!> The answer dates that select the older (2018) and the newer expressions, and the default
integer, parameter :: dates(3) = [20180101, 20190101, 99991231]
!> The number of interpolation schemes that can be selected in regrid_interp
integer, parameter :: n_scheme = 11
!> The names of the interpolation schemes that can be selected in regrid_interp
character(len=10), parameter :: scheme_names(n_scheme) = &
    ["P1M_H2     ", "P1M_H4     ", "P1M_IH2    ", "PLM        ", "PPM_CW     ", "PPM_H4     ", &
     "PPM_IH4    ", "P3M_IH4IH3 ", "P3M_IH6IH5 ", "PQM_IH4IH3 ", "PQM_IH6IH5 "]
!> The polynomial degree each scheme should return when there are enough cells
integer, parameter :: scheme_degree(n_scheme) = [1, 1, 1, 1, 2, 2, 2, 3, 3, 4, 4]
!> The number of cells that each scheme needs to use its high-order form rather than P1M_H2
integer, parameter :: scheme_ncell(n_scheme) = [1, 4, 4, 1, 4, 4, 4, 4, 6, 4, 6]
!> The reference density of the profiles used for the regridding tests [A]
real, parameter :: rho0 = 1020.0
!> The density gradient of the linear profile used for the regridding tests [A H-1]
real, parameter :: drho_dz = 0.4

contains

!> Collect the high-order reconstruction tests.
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("polynomial evaluation", test_poly_eval), &
    new_unittest("polynomial first derivative", test_poly_deriv), &
    new_unittest("polynomial integration", test_poly_integral), &
    new_unittest("P1M reproduces linear profiles", test_p1m_linear), &
    new_unittest("P1M monotone, bounded and continuous", test_p1m_monotone), &
    new_unittest("P1M boundary extrapolation", test_p1m_extrap), &
    new_unittest("PQM reproduces quartics", test_pqm_quartic), &
    new_unittest("PQM leaves constant data unchanged", test_pqm_constant), &
    new_unittest("PQM conserves means and is monotone and bounded", test_pqm_limited), &
    new_unittest("PQM flattens local extrema", test_pqm_extrema), &
    new_unittest("PQM boundary extrapolation", test_pqm_extrap), &
    new_unittest("PQM boundary extrapolation v1", test_pqm_extrap_v1), &
    new_unittest("build_cubic_interpolant Hermite properties", test_build_cubic), &
    new_unittest("is_cubic_monotonic", test_is_cubic_monotonic), &
    new_unittest("monotonize_cubic", test_monotonize_cubic), &
    new_unittest("P3M reproduces cubics", test_p3m_cubic), &
    new_unittest("P3M leaves constant data unchanged", test_p3m_constant), &
    new_unittest("P3M is monotone and bounded", test_p3m_monotone), &
    new_unittest("P3M boundary extrapolation of linear data", test_p3m_extrap_linear), &
    new_unittest("P3M boundary extrapolation clamps inconsistent edges", test_p3m_extrap_clamp), &
    new_unittest("regridding_set_ppolys degrees", test_set_ppolys_degree), &
    new_unittest("regridding_set_ppolys scheme names are case-insensitive", test_scheme_case), &
    new_unittest("regridding_set_ppolys conserves means", test_set_ppolys_mean), &
    new_unittest("interpolation to target values in a linear profile", test_grid_linear), &
    new_unittest("interpolation to target values in a smooth profile", test_grid_smooth), &
    new_unittest("interpolation to out-of-range and discontinuous targets", test_grid_ranges), &
    new_unittest("interpolation answer dates agree", test_grid_answer_dates) ]
end subroutine collect_tests

!> Set up the interface positions of a column from the cell widths
subroutine interfaces_from_widths(n, h, x)
  integer,          intent(in)  :: n    !< The number of cells
  real,             intent(in)  :: h(n) !< The cell widths [H]
  real,             intent(out) :: x(n+1) !< The interface positions, starting from 0 [H]
  integer :: k ! A cell index

  x(1) = 0.0
  do k=1,n ; x(k+1) = x(k) + h(k) ; enddo
end subroutine interfaces_from_widths

!> Get the exact cell means, edge values and edge slopes of the polynomial p(x) = sum_j p_j x^(j-1)
subroutine exact_poly_cells(n, x, p, np, u, edge, slope)
  integer, intent(in)  :: n         !< The number of cells
  real,    intent(in)  :: x(n+1)    !< The interface positions [H]
  integer, intent(in)  :: np        !< The number of polynomial coefficients
  real,    intent(in)  :: p(np)     !< The polynomial coefficients [A H-(j-1)]
  real,    intent(out) :: u(n)      !< The exact cell means [A]
  real,    intent(out) :: edge(n,2) !< The exact edge values [A]
  real,    intent(out) :: slope(n,2) !< The exact edge slopes [A H-1]
  integer :: k ! A cell index

  do k=1,n
    u(k) = integration_polynomial(x(k), x(k+1), p, np-1) / (x(k+1) - x(k))
    edge(k,1) = evaluation_polynomial(p, np, x(k))
    edge(k,2) = evaluation_polynomial(p, np, x(k+1))
    slope(k,1) = first_derivative_polynomial(p, np, x(k))
    slope(k,2) = first_derivative_polynomial(p, np, x(k+1))
  enddo
end subroutine exact_poly_cells

!> Estimate the edge values and slopes with the implicit fourth and third order schemes
subroutine implicit_edges(n, h, u, edge, slope, answer_date)
  integer, intent(in)  :: n         !< The number of cells
  real,    intent(in)  :: h(n)      !< The cell widths [H]
  real,    intent(in)  :: u(n)      !< The cell means [A]
  real,    intent(out) :: edge(n,2) !< The edge values [A]
  real,    intent(out) :: slope(n,2) !< The edge slopes [A H-1]
  integer, optional, intent(in) :: answer_date !< The vintage of the expressions to use

  edge(:,:) = 0.0 ; slope(:,:) = 0.0
  call edge_values_implicit_h4(n, h, u, edge, h_neglect, answer_date=answer_date)
  call edge_slopes_implicit_h3(n, h, u, slope, h_neglect, answer_date=answer_date)
end subroutine implicit_edges

!> Compare the polynomial in cells k1 to k2 with a known polynomial, at several points per cell
subroutine check_vs_poly(error, label, n, x, p, np, coef, deg, k1, k2, tol)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures
  character(len=*), intent(in) :: label       !< A label for failure messages
  integer,          intent(in) :: n           !< The number of cells
  real,             intent(in) :: x(n+1)      !< The interface positions [H]
  integer,          intent(in) :: np          !< The number of coefficients in the reference polynomial
  real,             intent(in) :: p(np)       !< The reference polynomial coefficients [A H-(j-1)]
  real,             intent(in) :: coef(:,:)   !< The cell polynomial coefficients [A]
  integer,          intent(in) :: deg         !< The degree of the cell polynomials
  integer,          intent(in) :: k1          !< The first cell to check
  integer,          intent(in) :: k2          !< The last cell to check
  real,             intent(in) :: tol         !< The largest acceptable difference [A]
  ! Local variables
  type(error_type), allocatable :: err ! The result of a single check
  real :: xi    ! The position within a cell [nondim]
  real :: diff, worst ! The difference at a point and the worst difference so far [A]
  integer :: k, m, k_worst ! A cell index, a sample index and the cell with the worst difference

  worst = 0.0 ; k_worst = 0
  do k=k1,k2 ; do m=0,4
    xi = 0.25 * real(m)
    diff = abs(evaluation_polynomial(coef(k,:), deg+1, xi) - &
               evaluation_polynomial(p, np, x(k) + xi*(x(k+1)-x(k))))
    if (.not.(diff <= worst)) then ; worst = diff ; k_worst = k ; endif ! This also catches NaNs.
  enddo ; enddo
  call check_real(err, worst, 0.0, more=label//": polynomial differs in cell "//int_str(k_worst), thr=tol)
  call collect_error(error, err)
end subroutine check_vs_poly

!> Check that the polynomial in each cell has the cell mean to round-off
subroutine check_means(error, label, n, u, coef, deg, tol)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures
  character(len=*), intent(in) :: label     !< A label for failure messages
  integer,          intent(in) :: n         !< The number of cells
  real,             intent(in) :: u(n)      !< The cell means [A]
  real,             intent(in) :: coef(:,:) !< The cell polynomial coefficients [A]
  integer,          intent(in) :: deg       !< The degree of the cell polynomials
  real,             intent(in) :: tol       !< The largest acceptable difference [A]
  ! Local variables
  type(error_type), allocatable :: err ! The result of a single check
  real    :: mean   ! The mean of the polynomial in a cell [A]
  real    :: worst  ! The largest difference between the mean of the polynomial and u [A]
  integer :: k, i, k_worst ! A cell index, a coefficient index and the cell with the worst difference

  worst = 0.0 ; k_worst = 0
  do k=1,n
    mean = 0.0
    do i=1,deg+1 ; mean = mean + coef(k,i) / real(i) ; enddo
    if (.not.(abs(mean-u(k)) <= worst)) then ; worst = abs(mean-u(k)) ; k_worst = k ; endif
  enddo
  call check_real(err, worst, 0.0, more=label//": cell mean differs in cell "//int_str(k_worst), thr=tol)
  call collect_error(error, err)
end subroutine check_means

!> Check that the polynomials are bounded by the means of the neighboring cells and, optionally,
!! that they never decrease through the column.  Sampled at 21 points in every cell.
subroutine check_bounded(error, label, n, u, coef, deg, increasing, tol, skip_bounds)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures
  character(len=*), intent(in) :: label     !< A label for failure messages
  integer,          intent(in) :: n         !< The number of cells
  real,             intent(in) :: u(n)      !< The cell means [A]
  real,             intent(in) :: coef(:,:) !< The cell polynomial coefficients [A]
  integer,          intent(in) :: deg       !< The degree of the cell polynomials
  logical,          intent(in) :: increasing !< If true, also check that the values never decrease
  real,             intent(in) :: tol       !< The allowed violation, to allow for round-off [A]
  logical, optional, intent(in) :: skip_bounds !< If true, do not check the bounds by the neighboring means
  ! Local variables
  type(error_type), allocatable :: err ! The result of a single check
  real :: lo, hi    ! The smallest and largest of the means in the cell and its neighbors [A]
  real :: v, v_prev ! The value at this and the previous sample point [A]
  real :: over, drop ! The worst excursion beyond the neighboring means and the worst decrease [A]
  integer :: k, m, k_over, k_drop ! A cell index, a sample index and the cells with the worst violations

  over = 0.0 ; drop = 0.0 ; k_over = 0 ; k_drop = 0
  v_prev = -huge(v_prev)
  do k=1,n
    lo = min(u(max(k-1,1)), u(k), u(min(k+1,n)))
    hi = max(u(max(k-1,1)), u(k), u(min(k+1,n)))
    do m=0,20
      v = evaluation_polynomial(coef(k,:), deg+1, 0.05*real(m))
      if (.not.(max(lo-v, v-hi) <= over)) then ; over = max(lo-v, v-hi) ; k_over = k ; endif
      if (increasing .and. (.not.(v_prev-v <= drop))) then ; drop = v_prev-v ; k_drop = k ; endif
      v_prev = v
    enddo
  enddo
  if (.not.present(skip_bounds)) then ; call check_real(err, max(over,0.0), 0.0, &
                        more=label//": value outside neighboring means in cell "//int_str(k_over), thr=tol)
    call collect_error(error, err)
  elseif (.not.skip_bounds) then ; call check_real(err, max(over,0.0), 0.0, &
                        more=label//": value outside neighboring means in cell "//int_str(k_over), thr=tol)
    call collect_error(error, err)
  endif
  if (increasing) then
    call check_real(err, max(drop,0.0), 0.0, more=label//": profile decreases in cell "//int_str(k_drop), thr=tol)
    call collect_error(error, err)
  endif
end subroutine check_bounded

!> A short string for an integer
function int_str(i) result(s)
  integer, intent(in) :: i !< The integer
  character(len=12)   :: s !< The string
  write(s, '(i0)') i
end function int_str

! ---------------------------------------------------------------------------------------------------
! polynomial_functions
! ---------------------------------------------------------------------------------------------------

!> Evaluate polynomials at points where the answer is known by hand
subroutine test_poly_eval(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real, parameter :: c(4) = [1.0, 2.0, 3.0, 4.0] ! 1 + 2x + 3x^2 + 4x^3 [A]

  ! 1 + 2*2 + 3*4 + 4*8 = 49
  call check_real(err, evaluation_polynomial(c, 4, 2.0), 49.0, more="p(2) of 1+2x+3x^2+4x^3", thr=1.0e-13)
  call collect_error(error, err)
  call check_real(err, evaluation_polynomial(c, 4, 0.0), 1.0, more="p(0) is the first coefficient", thr=0.0)
  call collect_error(error, err)
  ! Only the first ncoef coefficients are used: 1 + 2*2 = 5
  call check_real(err, evaluation_polynomial(c, 2, 2.0), 5.0, more="p(2) truncated to 2 coefficients", thr=1.0e-13)
  call collect_error(error, err)
  ! 1 - 2 + 3 - 4 = -2
  call check_real(err, evaluation_polynomial(c, 4, -1.0), -2.0, more="p(-1)", thr=1.0e-13)
  call collect_error(error, err)
  call check_real(err, evaluation_polynomial(c, 0, 3.0), 0.0, more="empty polynomial", thr=0.0)
  call collect_error(error, err)
end subroutine test_poly_eval

!> Differentiate polynomials, by hand and by finite differences
subroutine test_poly_deriv(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real, parameter :: c(5) = [1.0, -2.0, 0.5, 0.25, -0.1] ! A quartic [A]
  real :: fd   ! The centered finite difference estimate of the derivative [A H-1]
  real :: dx   ! The finite difference step [H]
  real :: x    ! The position of the test [H]
  integer :: m ! An index of the positions

  ! d/dx (1 + 2x + 3x^2 + 4x^3) = 2 + 6x + 12x^2, which is 62 at x=2
  call check_real(err, first_derivative_polynomial([1.0, 2.0, 3.0, 4.0], 4, 2.0), 62.0, &
                  more="derivative of 1+2x+3x^2+4x^3 at 2", thr=1.0e-12)
  call collect_error(error, err)
  call check_real(err, first_derivative_polynomial([7.0, 0.0, 0.0], 3, 5.0), 0.0, &
                  more="derivative of a constant", thr=0.0)
  call collect_error(error, err)
  call check_real(err, first_derivative_polynomial([7.0, 3.0], 2, 11.0), 3.0, &
                  more="derivative of a linear function", thr=0.0)
  call collect_error(error, err)

  ! A centered difference of a quartic has an error of dx^2 p'''/6 ~ 1e-8 for dx=1e-4, and
  ! a round-off error of about 1e-16*|p|/dx ~ 1e-12, so 1e-7 is a safe tolerance.
  dx = 1.0e-4
  do m=-2,3
    x = 0.7 * real(m)
    fd = (evaluation_polynomial(c, 5, x+dx) - evaluation_polynomial(c, 5, x-dx)) / (2.0*dx)
    call check_real(err, first_derivative_polynomial(c, 5, x), fd, &
                    more="derivative vs finite difference at x="//real_str(x), thr=1.0e-7)
    call collect_error(error, err)
  enddo
end subroutine test_poly_deriv

!> A short string for a real
function real_str(r) result(s)
  real, intent(in) :: r !< The real number
  character(len=24)   :: s !< The string
  write(s, '(es12.4)') r
end function real_str

!> Integrate polynomials, by hand and via the fundamental theorem of calculus
subroutine test_poly_integral(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real, parameter :: c(4) = [1.0, 2.0, 3.0, 4.0] ! 1 + 2x + 3x^2 + 4x^3 [A]
  real :: dx   ! The step used for the derivative of the integral [H]
  real :: x    ! The position of the test [H]
  real :: fd   ! The finite difference derivative of the integral [A]
  integer :: m ! An index of the positions

  ! The antiderivative is x + x^2 + x^3 + x^4, which is 30 at 2 and 120 at 3
  call check_real(err, integration_polynomial(0.0, 2.0, c, 3), 30.0, more="integral over 0 to 2", thr=1.0e-12)
  call collect_error(error, err)
  call check_real(err, integration_polynomial(1.0, 3.0, c, 3), 116.0, more="integral over 1 to 3", thr=1.0e-12)
  call collect_error(error, err)
  call check_real(err, integration_polynomial(2.0, 0.0, c, 3), -30.0, more="reversed limits", thr=1.0e-12)
  call collect_error(error, err)
  call check_real(err, integration_polynomial(1.5, 1.5, c, 3), 0.0, more="empty interval", thr=0.0)
  call collect_error(error, err)
  ! npoly is the degree, so that npoly=1 uses only the first two coefficients: 2 + 4 = 6
  call check_real(err, integration_polynomial(0.0, 2.0, c, 1), 6.0, more="integral truncated to degree 1", &
                  thr=1.0e-13)
  call collect_error(error, err)

  ! d/dx of the integral from 0 to x is the polynomial itself.  The centered difference error is
  ! about dx^2 p''/6 = dx^2 (1 + 4x) ~ 5e-8 for dx=1e-4, and round-off is ~1e-16*|I|/dx ~ 1e-10.
  dx = 1.0e-4
  do m=0,3
    x = 0.4 + 0.5 * real(m)
    fd = (integration_polynomial(0.0, x+dx, c, 3) - integration_polynomial(0.0, x-dx, c, 3)) / (2.0*dx)
    call check_real(err, fd, evaluation_polynomial(c, 4, x), more="d/dx of the integral at x="//real_str(x), &
                    thr=1.0e-6)
    call collect_error(error, err)
  enddo
end subroutine test_poly_integral

! ---------------------------------------------------------------------------------------------------
! P1M
! ---------------------------------------------------------------------------------------------------

!> P1M gives back a linear profile, away from the boundary cells whose outer edge values are the cell means
subroutine test_p1m_linear(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real :: x(nz+1)       ! The interface positions [H]
  real :: u(nz)         ! The cell means [A]
  real :: e_exact(nz,2), s_exact(nz,2) ! The exact edge values [A] and slopes [A H-1] (unused)
  real :: edge(nz,2)    ! The edge values [A]
  real :: coef(nz,5)    ! The polynomial coefficients [A]
  real, parameter :: p(2) = [2.0, 0.7] ! The linear profile 2 + 0.7x [A], [A H-1]
  integer :: id, k      ! Indices of the answer date and cell

  call interfaces_from_widths(nz, h_std, x)
  call exact_poly_cells(nz, x, p, 2, u, e_exact, s_exact)

  do id=1,size(dates)
    edge(:,:) = 0.0 ; coef(:,:) = 0.0
    call edge_values_explicit_h2(nz, h_std, u, edge)
    call P1M_interpolation(nz, h_std, u, edge, coef, h_neglect, answer_date=dates(id))
    call check_vs_poly(error, "P1M interior, date "//int_str(dates(id)), nz, x, p, 2, coef, 1, 2, nz-1, 1.0e-13)
    ! Without extrapolation the outer edge value of a boundary cell is its mean.
    call check_real(err, coef(1,1), u(1), more="P1M left edge of cell 1 is its mean", thr=0.0)
    call collect_error(error, err)
    call check_real(err, coef(nz,1)+coef(nz,2), u(nz), more="P1M right edge of the last cell is its mean", thr=0.0)
    call collect_error(error, err)
  enddo

  ! Continuity of the edge values through the column
  do k=1,nz-1
    call check_real(err, edge(k,2), edge(k+1,1), more="P1M edge value continuity at interface "//int_str(k+1), &
                    thr=0.0)
    call collect_error(error, err)
  enddo
end subroutine test_p1m_linear

!> P1M with limited edges is monotone, bounded and conserves the mean in cells with equal-spaced edges
subroutine test_p1m_monotone(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real :: x(nz+1)       ! The interface positions [H]
  real :: edge(nz,2)    ! The edge values [A]
  real :: coef(nz,5)    ! The polynomial coefficients [A]
  real :: u_step(nz)    ! Monotone step-like cell means [A]
  real :: u_const(nz)   ! Constant cell means [A]
  integer :: id, k      ! Indices of the answer date and cell

  u_step = [0.0, 0.0, 0.1, 1.0, 5.0, 9.0, 9.9, 10.0, 10.0, 10.0]
  u_const(:) = 3.7
  call interfaces_from_widths(nz, h_std, x)

  do id=1,size(dates)
    edge(:,:) = 0.0 ; coef(:,:) = 0.0
    call edge_values_explicit_h2(nz, h_std, u_step, edge)
    call P1M_interpolation(nz, h_std, u_step, edge, coef, h_neglect, answer_date=dates(id))
    call check_bounded(error, "P1M step data, date "//int_str(dates(id)), nz, u_step, coef, 1, .true., 1.0e-13)
    do k=1,nz-1
      call check_real(err, coef(k,1)+coef(k,2), coef(k+1,1), more="P1M continuity at interface "//int_str(k+1), &
                      thr=1.0e-13)
      call collect_error(error, err)
    enddo

    ! Constant data stay constant.
    edge(:,:) = 0.0 ; coef(:,:) = 0.0
    call edge_values_explicit_h2(nz, h_std, u_const, edge)
    call P1M_interpolation(nz, h_std, u_const, edge, coef, h_neglect, answer_date=dates(id))
    call check_real_array(err, coef(:,1), u_const, more="P1M constant data, constant coefficient", thr=0.0)
    call collect_error(error, err)
    call check_real_array(err, coef(:,2), 0.0*u_const, more="P1M constant data, slope coefficient", thr=0.0)
    call collect_error(error, err)
  enddo
end subroutine test_p1m_monotone

!> P1M boundary extrapolation extends a linear profile into the boundary cells
subroutine test_p1m_extrap(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real :: x(nz+1)       ! The interface positions [H]
  real :: u(nz)         ! The cell means [A]
  real :: e_exact(nz,2), s_exact(nz,2) ! The exact edge values [A] and slopes [A H-1] (unused)
  real :: edge(nz,2)    ! The edge values [A]
  real :: coef(nz,5)    ! The polynomial coefficients [A]
  real, parameter :: p(2) = [2.0, -0.7] ! The decreasing linear profile 2 - 0.7x [A], [A H-1]
  real, parameter :: q(2) = [2.0, 0.7]  ! The increasing linear profile 2 + 0.7x [A], [A H-1]
  real :: pp(2)         ! The profile being tested [A], [A H-1]
  integer :: n          ! The index of the profile

  call interfaces_from_widths(nz, h_std, x)
  do n=1,2
    if (n == 1) then ; pp = p ; else ; pp = q ; endif
    call exact_poly_cells(nz, x, pp, 2, u, e_exact, s_exact)
    edge(:,:) = 0.0 ; coef(:,:) = 0.0
    call edge_values_explicit_h2(nz, h_std, u, edge)
    call P1M_interpolation(nz, h_std, u, edge, coef, h_neglect)
    call P1M_boundary_extrapolation(nz, h_std, u, edge, coef)
    call check_vs_poly(error, "P1M extrapolated linear profile "//int_str(n), nz, x, pp, 2, coef, 1, 1, nz, 1.0e-13)
    call check_means(error, "P1M extrapolated linear profile "//int_str(n), nz, u, coef, 1, 1.0e-13)
    call check_real(err, edge(1,1), e_exact(1,1), more="P1M extrapolated outer edge value, cell 1", thr=1.0e-13)
    call collect_error(error, err)
    call check_real(err, edge(nz,2), e_exact(nz,2), more="P1M extrapolated outer edge value, last cell", thr=1.0e-13)
    call collect_error(error, err)
  enddo
end subroutine test_p1m_extrap

! ---------------------------------------------------------------------------------------------------
! PQM
! ---------------------------------------------------------------------------------------------------

!> PQM reproduces a monotonic quartic exactly in the interior cells when it is given exact edge data
subroutine test_pqm_quartic(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real :: x(nz+1)       ! The interface positions [H]
  real :: u(nz)         ! The cell means [A]
  real :: edge(nz,2), slope(nz,2) ! The edge values [A] and slopes [A H-1]
  real :: coef(nz,5)    ! The polynomial coefficients [A]
  ! A monotonically increasing quartic [A], [A H-1], ...
  real, parameter :: p(5) = [1.0, 0.8, 0.15, 0.02, 0.003]
  integer :: id         ! Index of the answer date

  call interfaces_from_widths(nz, h_std, x)
  call exact_poly_cells(nz, x, p, 5, u, edge, slope)

  ! The limiter must not alter exact data of a monotonic profile, so the quartic is recovered.
  ! The tolerance is a few hundred ulps of the profile, which is of order 100.
  do id=0,size(dates)
    coef(:,:) = 0.0
    if (id == 0) then
      call PQM_reconstruction(nz, h_std, u, edge, slope, coef, h_neglect)
    else
      call PQM_reconstruction(nz, h_std, u, edge, slope, coef, h_neglect, answer_date=dates(id))
    endif
    call check_vs_poly(error, "PQM quartic, date index "//int_str(id), nz, x, p, 5, coef, 4, 2, nz-1, 1.0e-11)
    call check_means(error, "PQM quartic, date index "//int_str(id), nz, u, coef, 4, 1.0e-12)
    ! The boundary cells are reconstructed as constants.
    call check_real(err, coef(1,1), u(1), more="PQM boundary cell 1 constant", thr=0.0)
    call collect_error(error, err)
    ! The quartic coefficients are 30u - 12u - 18u and similar, which leave round-off of a few ulps of 30u.
    call check_real(err, sum(abs(coef(nz,2:5))), 0.0, more="PQM last boundary cell is constant", thr=1.0e-11)
    call collect_error(error, err)
  enddo
end subroutine test_pqm_quartic

!> PQM leaves constant data constant
subroutine test_pqm_constant(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real :: u(nz)         ! The cell means [A]
  real :: edge(nz,2), slope(nz,2) ! The edge values [A] and slopes [A H-1]
  real :: coef(nz,5)    ! The polynomial coefficients [A]
  integer :: id         ! Index of the answer date

  u(:) = 3.7
  do id=1,size(dates)
    edge(:,:) = 3.7 ; slope(:,:) = 0.0 ; coef(:,:) = 1.0
    call PQM_reconstruction(nz, h_std, u, edge, slope, coef, h_neglect, answer_date=dates(id))
    call check_real_array(err, coef(:,1), u, more="PQM constant data, constant coefficient", thr=0.0)
    call collect_error(error, err)
    ! The coefficients are 30u - 12u - 18u and similar, which leave round-off of a few ulps of 30u.
    call check_real(err, sum(abs(coef(:,2:5))), 0.0, more="PQM constant data, higher coefficients", thr=1.0e-11)
    call collect_error(error, err)
  enddo
end subroutine test_pqm_constant

!> The limited PQM profile conserves the mean of each cell and is monotone and bounded for step-like data
subroutine test_pqm_limited(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: u_step(nz)    ! Monotone step-like cell means [A]
  real :: u_two(nz)     ! Cell means of a profile with two steps [A]
  real :: edge(nz,2), slope(nz,2) ! The edge values [A] and slopes [A H-1]
  real :: coef(nz,5)    ! The polynomial coefficients [A]
  integer :: id         ! Index of the answer date

  u_step = [0.0, 0.0, 0.1, 1.0, 5.0, 9.0, 9.9, 10.0, 10.0, 10.0]
  u_two = [0.0, 0.0, 0.0, 6.0, 6.0, 6.0, 6.0, 9.0, 9.0, 9.0]

  do id=1,size(dates)
    call implicit_edges(nz, h_std, u_step, edge, slope, dates(id))
    call PQM_reconstruction(nz, h_std, u_step, edge, slope, coef, h_neglect, answer_date=dates(id))
    ! The mean is built into the quartic coefficients, so only round-off (a few ulps of the
    ! largest coefficient, which are of order 100) can enter.
    call check_means(error, "PQM step data, date "//int_str(dates(id)), nz, u_step, coef, 4, 1.0e-12)
    call check_bounded(error, "PQM step data, date "//int_str(dates(id)), nz, u_step, coef, 4, .true., 1.0e-12)

    call implicit_edges(nz, h_std, u_two, edge, slope, dates(id))
    call PQM_reconstruction(nz, h_std, u_two, edge, slope, coef, h_neglect, answer_date=dates(id))
    call check_means(error, "PQM two-step data, date "//int_str(dates(id)), nz, u_two, coef, 4, 1.0e-12)
    call check_bounded(error, "PQM two-step data, date "//int_str(dates(id)), nz, u_two, coef, 4, .true., 1.0e-12)
  enddo
end subroutine test_pqm_limited

!> The PQM limiter flattens cells that are local extrema of the cell means
subroutine test_pqm_extrema(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real :: u(nz)         ! The cell means, with extrema in cells 3, 5 and 8 [A]
  real :: edge(nz,2), slope(nz,2) ! The edge values [A] and slopes [A H-1]
  real :: coef(nz,5)    ! The polynomial coefficients [A]
  integer :: k          ! A cell index

  u = [1.0, 2.0, 5.0, 3.0, 2.0, 2.5, 4.0, 6.0, 1.0, 1.0]
  call implicit_edges(nz, h_std, u, edge, slope)
  call PQM_reconstruction(nz, h_std, u, edge, slope, coef, h_neglect)
  do k=2,nz-1
    if (((u(k)-u(k-1))*(u(k+1)-u(k)) < 0.0)) then
      call check_real(err, coef(k,1), u(k), more="PQM extremum cell "//int_str(k)//" is flat", thr=1.0e-14)
      call collect_error(error, err)
      call check_real(err, sum(abs(coef(k,2:5))), 0.0, more="PQM extremum cell "//int_str(k)//" is flat", thr=1.0e-13)
      call collect_error(error, err)
    endif
  enddo
  call check_bounded(error, "PQM data with extrema", nz, u, coef, 4, .false., 1.0e-12)
  call check_means(error, "PQM data with extrema", nz, u, coef, 4, 1.0e-12)
end subroutine test_pqm_extrema

!> PQM_boundary_extrapolation makes a parabola in each boundary cell, with the edge value of its neighbor
subroutine test_pqm_extrap(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real :: x(nz+1)       ! The interface positions [H]
  real :: u(nz)         ! The cell means [A]
  real :: edge(nz,2), slope(nz,2) ! The edge values [A] and slopes [A H-1]
  real :: e0(nz,2)      ! The edge values before extrapolation [A]
  real :: coef(nz,5)    ! The polynomial coefficients [A]
  real :: p(3)          ! The profile being tested [A], [A H-1], [A H-2]
  real :: u_s(nz)       ! Step-like cell means [A]
  integer :: n          ! The index of the profile

  call interfaces_from_widths(nz, h_std, x)
  do n=1,3
    select case (n)
      case (1) ; p = [2.0, 0.7, 0.0]      ! A linear profile
      case (2) ; p = [2.0, 0.7, 0.03]     ! A mildly curved, monotonic profile
      case default ; p = [20.0, -1.1, 0.04] ! A mildly curved, decreasing profile
    end select
    call exact_poly_cells(nz, x, p, 3, u, edge, slope)
    call PQM_reconstruction(nz, h_std, u, edge, slope, coef, h_neglect)
    e0(:,:) = edge(:,:)
    call PQM_boundary_extrapolation(nz, h_std, u, edge, coef)
    ! A parabola with exact neighbors is recovered in the boundary cells, so is the whole profile.
    call check_vs_poly(error, "PQM extrapolated quadratic "//int_str(n), nz, x, p, 3, coef, 4, 1, nz, 1.0e-11)
    call check_means(error, "PQM extrapolated quadratic "//int_str(n), nz, u, coef, 4, 1.0e-12)
    call check_real(err, sum(abs(coef(1,4:5))) + sum(abs(coef(nz,4:5))), 0.0, &
                    more="PQM boundary cells are parabolas, profile "//int_str(n), thr=0.0)
    call collect_error(error, err)
    ! The inner edge of the boundary cells is that of the neighbor
    call check_real(err, edge(1,2), e0(2,1), more="PQM left boundary cell right edge, profile "//int_str(n), &
                    thr=0.0)
    call collect_error(error, err)
    call check_real(err, edge(nz,1), e0(nz-1,2), more="PQM right boundary cell left edge, profile "//int_str(n), &
                    thr=0.0)
    call collect_error(error, err)
  enddo

  ! For arbitrary monotone data, the means are still conserved and the inner edges are those of the neighbors.
  u_s = [0.0, 0.0, 0.1, 1.0, 5.0, 9.0, 9.9, 10.0, 10.0, 10.0]
  call implicit_edges(nz, h_std, u_s, edge, slope)
  call PQM_reconstruction(nz, h_std, u_s, edge, slope, coef, h_neglect)
  e0(:,:) = edge(:,:)
  call PQM_boundary_extrapolation(nz, h_std, u_s, edge, coef)
  call check_means(error, "PQM extrapolated step data", nz, u_s, coef, 4, 1.0e-12)
  call check_real(err, edge(1,2), e0(2,1), more="PQM left boundary cell right edge, step data", thr=0.0)
  call collect_error(error, err)
  call check_real(err, edge(nz,1), e0(nz-1,2), more="PQM right boundary cell left edge, step data", thr=0.0)
  call collect_error(error, err)
end subroutine test_pqm_extrap

!> PQM_boundary_extrapolation_v1 reproduces linear profiles, conserves means and gives continuous profiles
subroutine test_pqm_extrap_v1(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real :: x(nz+1)       ! The interface positions [H]
  real :: u(nz)         ! The cell means [A]
  real :: edge(nz,2), slope(nz,2) ! The edge values [A] and slopes [A H-1]
  real :: coef(nz,5)    ! The polynomial coefficients [A]
  real :: p(2)          ! The linear profile [A], [A H-1]
  real :: u_t(nz)       ! The cell means of a smooth, monotone profile [A]
  integer :: n, k       ! The index of the profile and of a cell

  call interfaces_from_widths(nz, h_std, x)
  do n=1,2
    if (n == 1) then ; p = [2.0, 0.7] ; else ; p = [20.0, -1.3] ; endif
    call exact_poly_cells(nz, x, p, 2, u, edge, slope)
    call PQM_reconstruction(nz, h_std, u, edge, slope, coef, h_neglect)
    call PQM_boundary_extrapolation_v1(nz, h_std, u, edge, slope, coef, h_neglect)
    call check_vs_poly(error, "PQM v1 extrapolated linear profile "//int_str(n), nz, x, p, 2, coef, 4, 1, nz, 1.0e-11)
  enddo

  ! A smooth monotone profile, the cell means of 5 + 4*tanh((x-5.5)/2)
  do k=1,nz
    u_t(k) = 5.0 + 4.0*2.0*(log(cosh((x(k+1)-5.5)/2.0)) - log(cosh((x(k)-5.5)/2.0))) / h_std(k)
  enddo
  call implicit_edges(nz, h_std, u_t, edge, slope)
  call PQM_reconstruction(nz, h_std, u_t, edge, slope, coef, h_neglect)
  call PQM_boundary_extrapolation_v1(nz, h_std, u_t, edge, slope, coef, h_neglect)
  call check_means(error, "PQM v1 extrapolated smooth profile", nz, u_t, coef, 4, 1.0e-12)
  ! The profile in the boundary cell joins continuously to its neighbor
  call check_real(err, sum(coef(1,:)), coef(2,1), more="PQM v1 continuity at interface 2", thr=1.0e-12)
  call collect_error(error, err)
  call check_real(err, coef(nz,1), sum(coef(nz-1,:)), more="PQM v1 continuity at the last interior interface", &
                  thr=1.0e-12)
  call collect_error(error, err)
  ! and the monotone profile remains monotone through the boundary cells, although the extrapolated
  ! values in the boundary cells need not be bounded by the neighboring means.
  call check_bounded(error, "PQM v1 extrapolated smooth profile", nz, u_t, coef, 4, .true., 1.0e-12, &
                     skip_bounds=.true.)
end subroutine test_pqm_extrap_v1

! ---------------------------------------------------------------------------------------------------
! P3M
! ---------------------------------------------------------------------------------------------------

!> The cubic built from edge values and edge slopes satisfies the Hermite conditions
subroutine test_build_cubic(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real :: h(3)          ! Cell widths [H]
  real :: edge(3,2)     ! Edge values [A]
  real :: slope(3,2)    ! Edge slopes [A H-1]
  real :: coef(3,4)     ! Cubic coefficients [A]
  real :: mean          ! The mean of the cubic [A]
  integer :: k          ! A cell index

  h = [1.0, 2.5, 0.4]
  edge(:,1) = [1.0, -2.0, 7.0] ; edge(:,2) = [3.0, 4.5, 7.0]
  slope(:,1) = [0.5, 2.0, -1.0] ; slope(:,2) = [-1.5, 0.0, 3.0]
  coef(:,:) = 0.0
  do k=1,3
    call build_cubic_interpolant(h, k, edge, slope, coef)
    call check_real(err, evaluation_polynomial(coef(k,:), 4, 0.0), edge(k,1), &
                    more="cubic left edge value, cell "//int_str(k), thr=1.0e-14)
    call collect_error(error, err)
    call check_real(err, evaluation_polynomial(coef(k,:), 4, 1.0), edge(k,2), &
                    more="cubic right edge value, cell "//int_str(k), thr=1.0e-14)
    call collect_error(error, err)
    call check_real(err, first_derivative_polynomial(coef(k,:), 4, 0.0), h(k)*slope(k,1), &
                    more="cubic left edge slope, cell "//int_str(k), thr=1.0e-14)
    call collect_error(error, err)
    call check_real(err, first_derivative_polynomial(coef(k,:), 4, 1.0), h(k)*slope(k,2), &
                    more="cubic right edge slope, cell "//int_str(k), thr=1.0e-14)
    call collect_error(error, err)
    ! The mean of a cubic Hermite interpolant is (u_l+u_r)/2 + h*(s_l-s_r)/12
    mean = 0.5*(edge(k,1)+edge(k,2)) + h(k)*(slope(k,1)-slope(k,2))/12.0
    call check_real(err, integration_polynomial(0.0, 1.0, coef(k,:), 3), mean, &
                    more="cubic mean, cell "//int_str(k), thr=1.0e-14)
    call collect_error(error, err)
  enddo
  ! A hand-computed case: edges 0 and 1 with zero slopes is the smoothstep 3 xi^2 - 2 xi^3.
  edge(1,:) = [0.0, 1.0] ; slope(1,:) = 0.0
  call build_cubic_interpolant(h, 1, edge, slope, coef)
  call check_real_array(err, coef(1,:), [0.0, 0.0, 3.0, -2.0], more="smoothstep coefficients", thr=0.0)
  call collect_error(error, err)
end subroutine test_build_cubic

!> Check which cubics are reported as monotonic
subroutine test_is_cubic_monotonic(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real :: c(5,4) ! The coefficients of five cubics, one in each row [A]

  c(1,:) = [0.0, 1.0, 0.0, 0.0]   ! xi: linear
  c(2,:) = [0.0, 0.0, 0.0, 1.0]   ! xi^3: derivative 3 xi^2 has a double root at 0
  c(3,:) = [0.0, 2.0, -3.0, 2.0]  ! derivative 2 - 6 xi + 6 xi^2 has no real roots (minimum 0.5)
  c(4,:) = [0.0, 1.0, -3.0, 2.0]  ! derivative 1 - 6 xi + 6 xi^2 has roots at 0.211 and 0.789
  c(5,:) = [0.0, 1.0, -1.5, 1.0]  ! derivative 1 - 3 xi + 3 xi^2 has no real roots

  call check(err, is_cubic_monotonic(c, 1), more="linear")
  call collect_error(error, err)
  call check(err, is_cubic_monotonic(c, 2), more="xi^3")
  call collect_error(error, err)
  call check(err, is_cubic_monotonic(c, 3), more="cubic with a positive minimum slope")
  call collect_error(error, err)
  call check(err, .not.is_cubic_monotonic(c, 4), more="cubic with an interior maximum and minimum")
  call collect_error(error, err)
  call check(err, is_cubic_monotonic(c, 5), more="cubic with no stationary points")
  call collect_error(error, err)
end subroutine test_is_cubic_monotonic

!> Monotonizing a cubic only changes the edge slopes, in the documented way, and gives a monotonic cubic
subroutine test_monotonize_cubic(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real :: u1_l, u1_r    ! The edge slopes [A H-1]
  real :: coef(1,4)     ! The cubic coefficients [A]
  real :: edge(1,2)     ! The edge values [A]
  real :: slope(1,2)    ! The edge slopes [A H-1]
  real :: h(1)          ! The cell width [H]

  h(1) = 1.0 ; edge(1,:) = [0.0, 1.0]
  ! The unit-width cubic from 0 to 1 with edge slopes of 4 has an interior inflexion point at 0.5
  ! with a negative slope there, so it is not monotonic.
  slope(1,:) = [4.0, 4.0]
  call build_cubic_interpolant(h, 1, edge, slope, coef)
  call check(err, .not.is_cubic_monotonic(coef, 1), more="the unmodified cubic is not monotonic")
  call collect_error(error, err)

  ! Collapse the inflexion point onto the left edge (sigma_l < sigma_r).  Both trial slopes are
  ! negative so the cubic becomes xi^3, with slopes 0 and 3.
  u1_l = 4.0 ; u1_r = 4.0
  call monotonize_cubic(1.0, 0.0, 1.0, 1.2, 1.8, 1.5, u1_l, u1_r)
  call check_real(err, u1_l, 0.0, more="left collapse, left slope", thr=1.0e-14)
  call collect_error(error, err)
  call check_real(err, u1_r, 3.0, more="left collapse, right slope", thr=1.0e-14)
  call collect_error(error, err)
  slope(1,:) = [u1_l, u1_r]
  call build_cubic_interpolant(h, 1, edge, slope, coef)
  call check(err, is_cubic_monotonic(coef, 1), more="left collapse gives a monotonic cubic")
  call collect_error(error, err)
  call check_real_array(err, coef(1,:), [0.0, 0.0, 0.0, 1.0], more="left collapse gives xi^3", thr=1.0e-14)
  call collect_error(error, err)

  ! The mirror image collapses onto the right edge (sigma_l > sigma_r) giving 1 - (1-xi)^3.
  u1_l = 4.0 ; u1_r = 4.0
  call monotonize_cubic(1.0, 0.0, 1.0, 1.8, 1.2, 1.5, u1_l, u1_r)
  call check_real(err, u1_l, 3.0, more="right collapse, left slope", thr=1.0e-14)
  call collect_error(error, err)
  call check_real(err, u1_r, 0.0, more="right collapse, right slope", thr=1.0e-14)
  call collect_error(error, err)

  ! Only the left trial slope is negative: the right slope takes its trial value 3d-2*u1_l
  ! and the slopes are tied by u1_l + u1_r/2 = 1.5 d.
  u1_l = 0.5 ; u1_r = 4.0
  call monotonize_cubic(1.0, 0.0, 1.0, 1.0, 2.0, 1.5, u1_l, u1_r)
  call check_real(err, u1_l, 0.5, more="one negative trial slope (left), left slope", thr=1.0e-14)
  call collect_error(error, err)
  call check_real(err, u1_r, 2.0, more="one negative trial slope (left), right slope", thr=1.0e-14)
  call collect_error(error, err)

  ! Only the right trial slope is negative when collapsing to the left: the left slope takes its
  ! trial value 1.5 d - u1_r/2 = 0.05 and the right slope is 3 d - 2 u1_l = 2.9.  (The inflexion
  ! point of the original cubic is at 0.51 with a slope there of -0.027.)
  u1_l = 3.2 ; u1_r = 2.9
  call monotonize_cubic(1.0, 0.0, 1.0, 1.0, 2.0, 1.5, u1_l, u1_r)
  call check_real(err, u1_l, 0.05, more="one negative trial slope (right), left slope", thr=1.0e-14)
  call collect_error(error, err)
  call check_real(err, u1_r, 2.9, more="one negative trial slope (right), right slope", thr=1.0e-14)
  call collect_error(error, err)

  ! The mirror image, collapsing to the right
  u1_l = 2.9 ; u1_r = 3.2
  call monotonize_cubic(1.0, 0.0, 1.0, 2.0, 1.0, 1.5, u1_l, u1_r)
  call check_real(err, u1_l, 2.9, more="one negative trial slope (mirror), left slope", thr=1.0e-14)
  call collect_error(error, err)
  call check_real(err, u1_r, 0.05, more="one negative trial slope (mirror), right slope", thr=1.0e-14)
  call collect_error(error, err)

  ! Slopes with the wrong sign relative to the limited slope are set to zero.
  u1_l = -1.0 ; u1_r = 1.0
  call monotonize_cubic(1.0, 0.0, 1.0, 1.0, 1.0, 1.5, u1_l, u1_r)
  call check_real(err, u1_l, 0.0, more="wrong-signed slope is zeroed", thr=0.0)
  call collect_error(error, err)
  call check_real(err, u1_r, 1.0, more="consistent slope is kept", thr=1.0e-14)
  call collect_error(error, err)

  ! A cubic that is already monotonic is not modified
  u1_l = 0.5 ; u1_r = 0.5
  call monotonize_cubic(2.0, 0.0, 1.0, 1.0, 1.0, 0.5, u1_l, u1_r)
  call check_real(err, u1_l, 0.5, more="monotonic cubic keeps its left slope", thr=0.0)
  call collect_error(error, err)
  call check_real(err, u1_r, 0.5, more="monotonic cubic keeps its right slope", thr=0.0)
  call collect_error(error, err)
end subroutine test_monotonize_cubic

!> P3M reproduces a monotonic cubic in the interior cells when it is given exact edge data
subroutine test_p3m_cubic(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real :: x(nz+1)       ! The interface positions [H]
  real :: u(nz)         ! The cell means [A]
  real :: edge(nz,2), slope(nz,2) ! The edge values [A] and slopes [A H-1]
  real :: e0(nz,2)      ! The edge values given to the reconstruction [A]
  real :: coef(nz,5)    ! The polynomial coefficients [A]
  real, parameter :: p(4) = [1.0, 0.8, 0.15, 0.02] ! A monotonically increasing cubic
  integer :: id         ! Index of the answer date

  call interfaces_from_widths(nz, h_std, x)
  do id=0,size(dates)
    call exact_poly_cells(nz, x, p, 4, u, edge, slope)
    e0(:,:) = edge(:,:)
    coef(:,:) = 0.0
    if (id == 0) then
      call P3M_interpolation(nz, h_std, u, edge, slope, coef, h_neglect)
    else
      call P3M_interpolation(nz, h_std, u, edge, slope, coef, h_neglect, answer_date=dates(id))
    endif
    ! The tolerance is a few hundred ulps of the profile, which is of order 40.
    call check_vs_poly(error, "P3M cubic, date index "//int_str(id), nz, x, p, 4, coef, 3, 2, nz-1, 1.0e-11)
    call check_means(error, "P3M cubic interior, date index "//int_str(id), nz-2, u(2:nz-1), coef(2:nz-1,:), 3, &
                     1.0e-12)
    ! The edge values of interior cells are not changed by the limiter, because the data is monotonic
    call check_real_array(err, edge(2:nz-1,1), e0(2:nz-1,1), more="P3M interior left edge values", thr=0.0)
    call collect_error(error, err)
    call check_real_array(err, edge(2:nz-1,2), e0(2:nz-1,2), more="P3M interior right edge values", thr=0.0)
    call collect_error(error, err)
  enddo
end subroutine test_p3m_cubic

!> P3M leaves constant data constant
subroutine test_p3m_constant(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real :: u(nz)         ! The cell means [A]
  real :: edge(nz,2), slope(nz,2) ! The edge values [A] and slopes [A H-1]
  real :: coef(nz,5)    ! The polynomial coefficients [A]
  integer :: id         ! Index of the answer date

  u(:) = 3.7
  do id=1,size(dates)
    edge(:,:) = 3.7 ; slope(:,:) = 0.0 ; coef(:,:) = 0.0
    call P3M_interpolation(nz, h_std, u, edge, slope, coef, h_neglect, answer_date=dates(id))
    call check_real_array(err, coef(:,1), u, more="P3M constant data, constant coefficient", thr=0.0)
    call collect_error(error, err)
    call check_real(err, sum(abs(coef(:,2:4))), 0.0, more="P3M constant data, higher coefficients", thr=0.0)
    call collect_error(error, err)
  enddo
end subroutine test_p3m_constant

!> The limited P3M profile is monotone, with edge values bounded by neighboring cell means
subroutine test_p3m_monotone(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real :: u_step(nz)    ! Monotone step-like cell means [A]
  real :: u_two(nz)     ! Cell means of a profile with two steps [A]
  real :: edge(nz,2), slope(nz,2) ! The edge values [A] and slopes [A H-1]
  real :: coef(nz,5)    ! The polynomial coefficients [A]
  integer :: id, k, n   ! Indices of the answer date, cell and profile
  real :: u(nz)         ! The cell means being tested [A]

  u_step = [0.0, 0.0, 0.1, 1.0, 5.0, 9.0, 9.9, 10.0, 10.0, 10.0]
  u_two = [0.0, 0.0, 0.0, 6.0, 6.0, 6.0, 6.0, 9.0, 9.0, 9.0]

  do n=1,2
    if (n == 1) then ; u = u_step ; else ; u = u_two ; endif
    do id=1,size(dates)
      call implicit_edges(nz, h_std, u, edge, slope, dates(id))
      coef(:,:) = 0.0
      call P3M_interpolation(nz, h_std, u, edge, slope, coef, h_neglect, answer_date=dates(id))
      call check_bounded(error, "P3M profile "//int_str(n)//", date "//int_str(dates(id)), nz, u, coef, 3, .true., &
                         1.0e-12)
      do k=1,nz-1  ! The edge values are continuous
        call check_real(err, edge(k,2), edge(k+1,1), more="P3M edge value continuity at interface "// &
                        int_str(k+1)//", profile "//int_str(n), thr=0.0)
        call collect_error(error, err)
      enddo
    enddo
  enddo
end subroutine test_p3m_monotone

!> P3M_boundary_extrapolation reproduces a linear profile in the boundary cells
subroutine test_p3m_extrap_linear(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: x(nz+1)       ! The interface positions [H]
  real :: u(nz)         ! The cell means [A]
  real :: e_exact(nz,2), s_exact(nz,2) ! The exact edge values [A] and slopes [A H-1] (unused)
  real :: edge(nz,2), slope(nz,2) ! The edge values [A] and slopes [A H-1]
  real :: coef(nz,5)    ! The polynomial coefficients [A]
  real :: p(2)          ! The linear profile [A], [A H-1]
  integer :: n          ! The index of the profile

  call interfaces_from_widths(nz, h_std, x)
  do n=1,2
    if (n == 1) then ; p = [2.0, 0.7] ; else ; p = [20.0, -1.3] ; endif
    call exact_poly_cells(nz, x, p, 2, u, e_exact, s_exact)
    call implicit_edges(nz, h_std, u, edge, slope)
    coef(:,:) = 0.0
    call P3M_interpolation(nz, h_std, u, edge, slope, coef, h_neglect)
    call P3M_boundary_extrapolation(nz, h_std, u, edge, slope, coef, h_neglect)
    call check_vs_poly(error, "P3M extrapolated linear profile "//int_str(n), nz, x, p, 2, coef, 3, 1, nz, 1.0e-11)
    call check_means(error, "P3M extrapolated linear profile "//int_str(n), nz, u, coef, 3, 1.0e-12)
  enddo
end subroutine test_p3m_extrap_linear

!> P3M_boundary_extrapolation makes the boundary cell constant when the extrapolated edge values are inconsistent
subroutine test_p3m_extrap_clamp(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real :: h(4), u(4)    ! The cell widths [H] and means [A]
  real :: edge(4,2), slope(4,2) ! The edge values [A] and slopes [A H-1]
  real :: coef(4,4)     ! The polynomial coefficients [A]

  h = 1.0 ; u = [1.0, 2.0, 3.0, 4.0]
  edge(:,:) = 0.0 ; slope(:,:) = 0.0 ; coef(:,:) = 0.0
  ! Left boundary: the neighbor has left edge value 1 and slope 1.5 (so coef(2,2)=1.5).  The
  ! parabola through the mean of 1, edge value 1 and slope 1.5 has a left edge value of
  ! 3*1 + 0.5*1.5 - 2*1 = 1.75, above the right one, while the profile increases, so the
  ! edge values are inconsistent and the cell becomes constant, equal to the right edge value.
  edge(2,1) = 1.0 ; coef(2,2) = 1.5
  ! Right boundary: by the mirror argument, with the left edge value of 4 and slope 1.5 from the neighbor.
  edge(3,2) = 4.0 ; coef(3,2) = 1.5
  call P3M_boundary_extrapolation(4, h, u, edge, slope, coef, 0.0)
  call check_real_array(err, edge(1,:), [1.0, 1.0], more="left boundary edge values", thr=0.0)
  call collect_error(error, err)
  call check_real_array(err, slope(1,:), [0.0, 0.0], more="left boundary slopes", thr=0.0)
  call collect_error(error, err)
  call check_real_array(err, coef(1,:), [1.0, 0.0, 0.0, 0.0], more="left boundary cubic", thr=0.0)
  call collect_error(error, err)
  call check_real_array(err, edge(4,:), [4.0, 4.0], more="right boundary edge values", thr=0.0)
  call collect_error(error, err)
  call check_real_array(err, slope(4,:), [0.0, 0.0], more="right boundary slopes", thr=0.0)
  call collect_error(error, err)
  call check_real_array(err, coef(4,:), [4.0, 0.0, 0.0, 0.0], more="right boundary cubic", thr=0.0)
  call collect_error(error, err)
end subroutine test_p3m_extrap_clamp

! ---------------------------------------------------------------------------------------------------
! regrid_interp
! ---------------------------------------------------------------------------------------------------

!> Set up an interpolation control structure
subroutine setup_cs(CS, scheme, extrap, answer_date)
  type(interp_CS_type), intent(out) :: CS !< The control structure to set up
  character(len=*),     intent(in)  :: scheme !< The name of the interpolation scheme
  logical,              intent(in)  :: extrap !< True to use boundary extrapolation
  integer,    optional, intent(in)  :: answer_date !< The vintage of the expressions to use

  call set_interp_scheme(CS, scheme)
  call set_interp_extrap(CS, extrap)
  if (present(answer_date)) call set_interp_answer_date(CS, answer_date)
end subroutine setup_cs

!> The mean density of each cell of a linear profile rho0 + drho_dz*x [A]
subroutine linear_profile(n, x, rho)
  integer, intent(in)  :: n       !< The number of cells
  real,    intent(in)  :: x(n+1)  !< The interface positions [H]
  real,    intent(out) :: rho(n)  !< The mean density of the cells [A]
  integer :: k ! A cell index

  do k=1,n ; rho(k) = rho0 + drho_dz * 0.5*(x(k) + x(k+1)) ; enddo
end subroutine linear_profile

!> The mean density of each cell of the profile rho0 + 3 tanh((x-xc)/2), with xc in the middle of the column [A]
subroutine smooth_profile(n, x, rho)
  integer, intent(in)  :: n       !< The number of cells
  real,    intent(in)  :: x(n+1)  !< The interface positions [H]
  real,    intent(out) :: rho(n)  !< The mean density of the cell [A]
  real :: xc ! The center of the column [H]
  integer :: k ! A cell index

  xc = 0.5*x(n+1)
  do k=1,n
    rho(k) = rho0 + 3.0*2.0*(log(cosh((x(k+1)-xc)/2.0)) - log(cosh((x(k)-xc)/2.0))) / (x(k+1)-x(k))
  enddo
end subroutine smooth_profile

!> Each scheme returns the polynomial degree that is documented, falling back on P1M when there are too few cells
subroutine test_set_ppolys_degree(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(interp_CS_type) :: CS  ! The interpolation control structure
  real :: x(nz+1), rho(nz) ! The interface positions [H] and densities [A]
  real :: edge(nz,2), slope(nz,2) ! The edge values [A] and slopes [A H-1]
  real :: coef(nz,DEGREE_MAX+1) ! The polynomial coefficients [A]
  integer :: degree     ! The degree of the polynomials
  integer :: is, ex, n  ! Indices of the scheme, the extrapolation choice and the number of cells
  integer :: n_try(3)   ! The numbers of cells to try

  call interfaces_from_widths(nz, h_std, x)
  call smooth_profile(nz, x, rho)
  n_try = [nz, 5, 3]
  do is=1,n_scheme ; do ex=0,1 ; do n=1,3
    call setup_cs(CS, trim(scheme_names(is)), (ex==1))
    degree = -1
    call regridding_set_ppolys(CS, rho(1:n_try(n)), n_try(n), h_std(1:n_try(n)), edge(1:n_try(n),:), &
                               slope(1:n_try(n),:), coef(1:n_try(n),:), degree, h_neglect)
    if (n_try(n) >= scheme_ncell(is)) then
      call check(err, degree, scheme_degree(is), more=trim(scheme_names(is))//" degree with "// &
                 trim(int_str(n_try(n)))//" cells")
    else
      call check(err, degree, 1, more=trim(scheme_names(is))//" falls back to P1M with "// &
                 trim(int_str(n_try(n)))//" cells")
    endif
    call collect_error(error, err)
  enddo ; enddo ; enddo
end subroutine test_set_ppolys_degree

!> The scheme names are not case sensitive
subroutine test_scheme_case(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(interp_CS_type) :: CS1, CS2 ! The interpolation control structures
  real :: x(nz+1), rho(nz) ! The interface positions [H] and densities [A]
  real :: edge(nz,2,2), slope(nz,2,2) ! The edge values [A] and slopes [A H-1] for the two spellings
  real :: coef(nz,DEGREE_MAX+1,2) ! The polynomial coefficients [A]
  integer :: degree(2)  ! The degree of the polynomials
  integer :: is         ! Index of the scheme
  character(len=10) :: lower ! The scheme name in lower case
  integer :: i          ! A character index

  call interfaces_from_widths(nz, h_std, x)
  call smooth_profile(nz, x, rho)
  do is=1,n_scheme
    lower = scheme_names(is)
    do i=1,len(lower)
      if ((lower(i:i) >= "A") .and. (lower(i:i) <= "Z")) lower(i:i) = achar(iachar(lower(i:i)) + 32)
    enddo
    call setup_cs(CS1, trim(scheme_names(is)), .false.)
    call setup_cs(CS2, trim(lower), .false.)
    call regridding_set_ppolys(CS1, rho, nz, h_std, edge(:,:,1), slope(:,:,1), coef(:,:,1), degree(1), h_neglect)
    call regridding_set_ppolys(CS2, rho, nz, h_std, edge(:,:,2), slope(:,:,2), coef(:,:,2), degree(2), h_neglect)
    call check(err, degree(2), degree(1), more="degree of "//trim(lower))
    call collect_error(error, err)
    call check_real_array(err, reshape(coef(:,:,2), [nz*(DEGREE_MAX+1)]), reshape(coef(:,:,1), [nz*(DEGREE_MAX+1)]), &
                          more="coefficients of "//trim(lower), thr=0.0)
    call collect_error(error, err)
  enddo
end subroutine test_scheme_case

!> The schemes that are built to conserve the cell mean do so, with and without extrapolation
subroutine test_set_ppolys_mean(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(interp_CS_type) :: CS  ! The interpolation control structure
  real :: x(nz+1), rho(nz) ! The interface positions [H] and densities [A]
  real :: edge(nz,2), slope(nz,2) ! The edge values [A] and slopes [A H-1]
  real :: coef(nz,DEGREE_MAX+1) ! The polynomial coefficients [A]
  integer :: degree     ! The degree of the polynomials
  integer :: is, ex, id ! Indices of the scheme, the extrapolation choice and the answer date

  call interfaces_from_widths(nz, h_std, x)
  call smooth_profile(nz, x, rho)
  do is=1,n_scheme
    ! P1M schemes have linear cells whose mean is the mean of the edge values, and the P3M schemes
    ! build the cubic from edge data only, so only the PLM, PPM and PQM schemes are built on the mean.
    if (index(scheme_names(is), "PLM") + index(scheme_names(is), "PPM") + index(scheme_names(is), "PQM") == 0) cycle
    do ex=0,1 ; do id=1,size(dates)
      call setup_cs(CS, trim(scheme_names(is)), (ex==1), dates(id))
      call regridding_set_ppolys(CS, rho, nz, h_std, edge, slope, coef, degree, h_neglect)
      ! The expected differences are round-off of a few ulps of the density of order 1000.
      call check_means(error, trim(scheme_names(is))//", extrapolation "//int_str(ex)//", date "// &
                       int_str(dates(id)), nz, rho, coef, degree, 1.0e-10)
    enddo ; enddo
  enddo
end subroutine test_set_ppolys_mean

!> Find the target densities in a linear profile, which must be exact for every scheme
!!
!! Two of the schemes are not exact for a linear profile everywhere.  PPM_CW deliberately uses piecewise
!! constant edge values in the two cells next to each boundary, so only its other cells are checked.
!! The implicit sixth order edge values (used by P3M_IH6IH5 and PQM_IH6IH5) are exact for linear data
!! only on uniform grids, so a uniform grid is used for them.
subroutine test_grid_linear(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(interp_CS_type) :: CS  ! The interpolation control structure
  integer, parameter :: n0 = 8 ! The number of source cells
  real :: x0(n0+1), h0(n0), rho(n0) ! The interface positions [H], widths [H] and densities [A]
  real :: target_rho(n0+1) ! The target densities [A]
  real :: x1(n0+1), h1(n0)  ! The new interface positions [H] and widths [H]
  real :: x_expect(n0+1)    ! The expected interface positions [H]
  integer :: is, ex, id, k  ! Indices of the scheme, the extrapolation choice, answer date and interface

  do is=1,n_scheme ; do ex=0,1 ; do id=1,size(dates)
    h0 = h_std(1:n0)
    if (index(scheme_names(is), "IH6") > 0) h0(:) = 1.1
    call interfaces_from_widths(n0, h0, x0)
    call linear_profile(n0, x0, rho)
    call setup_cs(CS, trim(scheme_names(is)), (ex==1), dates(id))
    ! Target densities a quarter of the cell above each interface, so that the new interfaces fall in
    ! the middle of the cells.  The extrapolation is needed to be exact in the boundary cells.
    target_rho(:) = 0.0 ; x_expect(:) = 0.0
    x_expect(1) = x0(1) ; x_expect(n0+1) = x0(n0+1)
    do k=2,n0
      x_expect(k) = x0(k) - 0.25*h0(k-1)
      target_rho(k) = rho0 + drho_dz*x_expect(k)
    enddo
    if (ex == 0) then
      ! Without extrapolation the first cell has a constant boundary edge value, so the first
      ! interface is placed on the interface between the first two cells.
      x_expect(2) = x0(2) ; target_rho(2) = rho0 + drho_dz*x0(2)
    endif
    h1(:) = -1.0 ; x1(:) = -1.0
    call build_and_interpolate_grid(CS, rho, n0, h0, x0, target_rho, n0, h1, x1, h_neglect)
    do k=1,n0+1
      if ((scheme_names(is) == "PPM_CW") .and. ((k < 4) .or. (k > n0-1)) .and. (k > 1) .and. (k < n0+1)) cycle
      call check_real(err, x1(k), x_expect(k), more=trim(scheme_names(is))//", extrapolation "//int_str(ex)// &
                      ", date "//int_str(dates(id))//": interface "//int_str(k), thr=1.0e-8)
      call collect_error(error, err)
    enddo
  enddo ; enddo ; enddo
end subroutine test_grid_linear

!> Interfaces found for a smooth profile are ordered, fill the column, and have the target density
subroutine test_grid_smooth(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(interp_CS_type) :: CS  ! The interpolation control structure
  integer, parameter :: n1 = 6 ! The number of target cells
  real :: x0(nz+1), rho(nz) ! The interface positions [H] and densities [A]
  real :: target_rho(n1+1)  ! The target densities [A]
  real :: x1(n1+1), h1(n1)  ! The new interface positions [H] and widths [H]
  real :: edge(nz,2), slope(nz,2) ! The edge values [A] and slopes [A H-1]
  real :: coef(nz,DEGREE_MAX+1) ! The polynomial coefficients [A]
  real :: xi, rho_found ! The position in the cell [nondim] and the density at the new interface [A]
  integer :: degree     ! The degree of the polynomials
  integer :: is, ex, k, j ! Indices of the scheme, the extrapolation choice, interface and source cell

  call interfaces_from_widths(nz, h_std, x0)
  call smooth_profile(nz, x0, rho)
  ! Target values spanning the range of densities, but at the same distance from the extremes
  do k=1,n1+1
    target_rho(k) = (rho0-2.5) + 5.0*real(k-1)/real(n1)
  enddo

  do is=1,n_scheme ; do ex=0,1
    call setup_cs(CS, trim(scheme_names(is)), (ex==1))
    h1(:) = -1.0 ; x1(:) = -1.0
    call build_and_interpolate_grid(CS, rho, nz, h_std, x0, target_rho, n1, h1, x1, h_neglect)
    call regridding_set_ppolys(CS, rho, nz, h_std, edge, slope, coef, degree, h_neglect)

    call check_real(err, x1(1), x0(1), more=trim(scheme_names(is))//": top interface", thr=0.0)
    call collect_error(error, err)
    call check_real(err, x1(n1+1), x0(nz+1), more=trim(scheme_names(is))//": bottom interface", thr=0.0)
    call collect_error(error, err)
    call check_real(err, sum(h1), x0(nz+1) - x0(1), more=trim(scheme_names(is))//": total thickness", thr=1.0e-13)
    call collect_error(error, err)
    do k=1,n1
      call check(err, h1(k) >= 0.0, more=trim(scheme_names(is))//", extrapolation "//int_str(ex)// &
                 ": negative thickness in layer "//int_str(k))
      call collect_error(error, err)
      call check_real(err, h1(k), x1(k+1)-x1(k), more=trim(scheme_names(is))//": thickness of layer "//int_str(k), &
                      thr=1.0e-13)
      call collect_error(error, err)
    enddo

    ! The density of the polynomial at each new interface is the target.  Newton-Raphson stops
    ! when the step is under 1e-12 of a cell, which is 1e-11 of the density change across a cell (~3).
    do k=2,n1
      do j=1,nz
        if ((x1(k) >= x0(j)) .and. (x1(k) <= x0(j+1))) exit
      enddo
      j = min(j, nz)
      if (min(x1(k)-x0(j), x0(j+1)-x1(k)) < 1.0e-6) cycle ! The interface is on a cell edge, where the
                                                           ! polynomials may be discontinuous.
      xi = (x1(k) - x0(j)) / h_std(j)
      rho_found = evaluation_polynomial(coef(j,:), degree+1, xi)
      call check_real(err, rho_found, target_rho(k), more=trim(scheme_names(is))//", extrapolation "// &
                      int_str(ex)//": density at new interface "//int_str(k), thr=1.0e-9)
      call collect_error(error, err)
    enddo
  enddo ; enddo
end subroutine test_grid_smooth

!> Out-of-range targets give vanished layers and targets in a jump of a discontinuous profile give the interface
subroutine test_grid_ranges(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(interp_CS_type) :: CS  ! The interpolation control structure
  real :: x0(nz+1), rho(nz) ! The interface positions [H] and densities [A]
  real :: hh(nz)            ! The cell widths [H]
  real :: target_rho(5)     ! The target densities [A]
  real :: x1(5), h1(4)      ! The new interface positions [H] and widths [H]
  real :: t2(3), x2(3), h2(2) ! The target densities [A], new interfaces [H] and thicknesses [H]
  real :: u6(6), x6(7)      ! The densities [A] and interface positions [H] of a six-layer step profile
  integer :: is, ex         ! Indices of the scheme and the extrapolation choice

  do is=1,n_scheme ; do ex=0,1
    ! A uniform grid is used for the sixth order schemes, which are exact for linear data only then.
    hh(:) = h_std ; if (index(scheme_names(is), "IH6") > 0) hh(:) = 1.1
    call interfaces_from_widths(nz, hh, x0)
    call linear_profile(nz, x0, rho)
    call setup_cs(CS, trim(scheme_names(is)), (ex==1))
    ! Targets below, within and above the range of densities in the column.
    target_rho = [rho0, rho0-10.0, rho0 + drho_dz*0.5*x0(nz+1), rho0 + drho_dz*x0(nz+1) + 10.0, rho0+1000.0]
    call build_and_interpolate_grid(CS, rho, nz, hh, x0, target_rho, 4, h1, x1, h_neglect)
    call check_real(err, x1(2), x0(1), more=trim(scheme_names(is))//": target above the lightest density", thr=0.0)
    call collect_error(error, err)
    call check_real(err, x1(3), 0.5*x0(nz+1), more=trim(scheme_names(is))//": target in mid-column", thr=1.0e-8)
    call collect_error(error, err)
    call check_real(err, x1(4), x0(nz+1), more=trim(scheme_names(is))//": target below the densest density", thr=0.0)
    call collect_error(error, err)
    call check_real(err, h1(1), 0.0, more=trim(scheme_names(is))//": the top layer vanishes", thr=0.0)
    call collect_error(error, err)
    call check_real(err, h1(4), 0.0, more=trim(scheme_names(is))//": the bottom layer vanishes", thr=0.0)
    call collect_error(error, err)
  enddo ; enddo

  ! PLM data with a step between the third and fourth cells are discontinuous there, and a target
  ! density in the jump is placed at the interface.
  u6 = [1.0, 1.0, 1.0, 5.0, 5.0, 5.0]
  call interfaces_from_widths(6, h_std(1:6), x6)
  call setup_cs(CS, "PLM", .false.)
  t2 = [0.0, 3.0, 9.0]
  call build_and_interpolate_grid(CS, u6, 6, h_std(1:6), x6, t2, 2, h2, x2, h_neglect)
  call check_real(err, x2(2), x6(4), more="target in the jump of a discontinuous PLM profile", thr=0.0)
  call collect_error(error, err)
  call check_real(err, h2(1)+h2(2), x6(7), more="thicknesses of the two layers add up to the column", thr=1.0e-13)
  call collect_error(error, err)
end subroutine test_grid_ranges

!> The older and newer expressions for the edge values and the root finding agree to round-off
subroutine test_grid_answer_dates(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(interp_CS_type) :: CS  ! The interpolation control structure
  integer, parameter :: n1 = 6 ! The number of target cells
  real :: x0(nz+1), rho(nz) ! The interface positions [H] and densities [A]
  real :: target_rho(n1+1)  ! The target densities [A]
  real :: x1(n1+1,size(dates)), h1(n1)  ! The new interface positions [H] and widths [H]
  integer :: is, ex, id, k  ! Indices of the scheme, the extrapolation choice, answer date and interface

  call interfaces_from_widths(nz, h_std, x0)
  call smooth_profile(nz, x0, rho)
  do k=1,n1+1
    target_rho(k) = (rho0-2.5) + 5.0*real(k-1)/real(n1)
  enddo
  do is=1,n_scheme ; do ex=0,1
    do id=1,size(dates)
      call setup_cs(CS, trim(scheme_names(is)), (ex==1), dates(id))
      call build_and_interpolate_grid(CS, rho, nz, h_std, x0, target_rho, n1, h1, x1(:,id), h_neglect)
    enddo
    ! The expressions differ by round-off in the edge values, which the Newton-Raphson iteration
    ! (converged to 1e-12 of a cell) maps into the interface positions, so 1e-9 is a safe tolerance.
    do id=2,size(dates)
      call check_real_array(err, x1(:,id), x1(:,1), more=trim(scheme_names(is))//", extrapolation "//int_str(ex)// &
                            ": answer date "//int_str(dates(id))//" vs 20180101", thr=1.0e-9)
      call collect_error(error, err)
    enddo
  enddo ; enddo
end subroutine test_grid_answer_dates

end module MOM_ALE_reconstruction_tests
