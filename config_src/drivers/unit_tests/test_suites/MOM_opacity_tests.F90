! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the grid-independent parts of the shortwave opacity code: the Morel (1988) / Morel and
!! Antoine (1994) opacity and penetrating fraction, the Ohlmann (2003) lookup tables and the optics_type
!! accessors.
!!
!! The control structure is populated directly with the default coefficients that opacity_init would
!! use, with the unit scaling factors set to 1, so the "internal" opacity units [Z-1 ~> m-1] are
!! numerically m-1 in every check below, and chlorophyll is in mg m-3.
module MOM_opacity_tests

use MOM_opacity, only : opacity_CS, optics_type, opacity_morel, SW_pen_frac_morel, init_ohlmann_table
use MOM_opacity, only : lookup_ohlmann_swpen, lookup_ohlmann_opacity, optics_nbands, extract_optics_fields
use testdrive, only : check, error_type, new_unittest, unittest_type
use MOM_testdrive_utils, only : check_real, check_real_array, collect_error

implicit none ; private

public :: collect_tests

!> The Morel and Antoine (1994) extinction length coefficients, the defaults of OPACITY_VALUES_MOREL [m]
real, parameter :: morel_ext(6) = [7.925, -6.644, 3.662, -1.815, -0.218, 0.502]
!> The Morel and Antoine (1994) penetrating fraction coefficients, the defaults of SW_PEN_FRAC_COEFS_MOREL [nondim]
real, parameter :: morel_pen(6) = [0.321, 0.008, 0.132, 0.038, -0.017, -0.007]

!> Chlorophyll values at the nodes of Ohlmann (2003) Table 1a [mg m-3]
real, parameter :: tab_chl(31) = [ &
  .001, .005, .01, .02, .03, .05, .10, .15, .20, .25, .30, .35, .40, .45, .50, .60, .70, .80, .90, 1.00, &
  1.50, 2.00, 2.50, 3.00, 4.00, 5.00, 6.00, 7.00, 8.00, 9.00, 10.00 ]
!> Table 1a coefficient for band 1 [nondim]
real, parameter :: tab_a1(31) = [ &
  0.4421, 0.4451, 0.4488, 0.4563, 0.4622, 0.4715, 0.4877, 0.4993, 0.5084, 0.5159, 0.5223, 0.5278, &
  0.5326, 0.5369, 0.5408, 0.5474, 0.5529, 0.5576, 0.5615, 0.5649, 0.5757, 0.5802, 0.5808, 0.5788, &
  0.56965, 0.55638, 0.54091, 0.52442, 0.50766, 0.49110, 0.47505 ]
!> Table 1a coefficient for band 2 [nondim]
real, parameter :: tab_a2(31) = [ &
  0.2981, 0.2963, 0.2940, 0.2894, 0.2858, 0.2800, 0.2703, 0.2628, 0.2571, 0.2523, 0.2481, 0.2444, &
  0.2411, 0.2382, 0.2356, 0.2309, 0.2269, 0.2235, 0.2206, 0.2181, 0.2106, 0.2089, 0.2113, 0.2167, &
  0.23357, 0.25504, 0.27829, 0.30274, 0.32698, 0.35056, 0.37303 ]
!> Table 1a decay scale for band 1 [m-1]
real, parameter :: tab_b1(31) = [ &
  0.0287, 0.0301, 0.0319, 0.0355, 0.0384, 0.0434, 0.0532, 0.0612, 0.0681, 0.0743, 0.0800, 0.0853, &
  0.0902, 0.0949, 0.0993, 0.1077, 0.1154, 0.1227, 0.1294, 0.1359, 0.1640, 0.1876, 0.2082, 0.2264, &
  0.25808, 0.28498, 0.30844, 0.32932, 0.34817, 0.36540, 0.38132 ]
!> Table 1a decay scale for band 2 [m-1]
real, parameter :: tab_b2(31) = [ &
  0.3192, 0.3243, 0.3306, 0.3433, 0.3537, 0.3705, 0.4031, 0.4262, 0.4456, 0.4621, 0.4763, 0.4889, &
  0.4999, 0.5100, 0.5191, 0.5347, 0.5477, 0.5588, 0.5682, 0.5764, 0.6042, 0.6206, 0.6324, 0.6425, &
  0.66172, 0.68144, 0.70086, 0.72144, 0.74178, 0.76190, 0.78155 ]

contains

!> Collect the opacity tests.
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("Morel opacity matches the published polynomial", test_morel_opacity_formula), &
    new_unittest("Morel opacity at chlorophyll 1 mg m-3 is 1/7.925", test_morel_opacity_chl1), &
    new_unittest("Morel opacity increases with chlorophyll", test_morel_opacity_monotone), &
    new_unittest("Morel opacity clamps chlorophyll to 0.02-60", test_morel_opacity_clamp), &
    new_unittest("Morel opacity scales inversely with the coefficients", test_morel_opacity_scaling), &
    new_unittest("Morel penetrating fraction matches the published polynomial", test_morel_pen_formula), &
    new_unittest("Morel penetrating fraction is in (0,1) and decreases above 1 mg m-3", test_morel_pen_range), &
    new_unittest("Morel penetrating fraction clamps chlorophyll to 0.02-60", test_morel_pen_clamp), &
    new_unittest("Ohlmann lookup returns Table 1a entries at nodes", test_ohlmann_nodes), &
    new_unittest("Ohlmann lookup is nearest-neighbour within table resolution", test_ohlmann_between), &
    new_unittest("Ohlmann lookup is clamped outside the table", test_ohlmann_clamp), &
    new_unittest("Ohlmann opacity is positive and increases with chlorophyll", test_ohlmann_monotone), &
    new_unittest("Ohlmann swpen coefficients are in (0,1) and sum below 1", test_ohlmann_swpen_range), &
    new_unittest("Ohlmann table parameters are consistent", test_ohlmann_table_params), &
    new_unittest("optics_nbands and extract_optics_fields return nbands", test_optics_nbands) ]
end subroutine collect_tests

!> Set up a control structure with the default Morel (1988) coefficients, times a scaling factor.
subroutine set_morel_cs(CS, scale)
  type(opacity_CS), intent(inout) :: CS !< The control structure to fill
  real, intent(in) :: scale !< A factor multiplying the extinction length coefficients [nondim]

  allocate(CS%opacity_coef(6,2), CS%sw_pen_frac_coef(6))
  CS%opacity_coef(:,1) = scale * morel_ext
  CS%opacity_coef(:,2) = scale * morel_ext
  CS%sw_pen_frac_coef(:) = morel_pen
end subroutine set_morel_cs

!> Independent evaluation of a degree-5 polynomial in x by Horner's rule [A]
real function horner(c, x)
  real, intent(in) :: c(6) !< Coefficients, constant term first [A]
  real, intent(in) :: x    !< The argument [nondim]
  integer :: n
  horner = 0.0
  do n=6,1,-1 ; horner = horner*x + c(n) ; enddo
end function horner

!> The Morel opacity must equal 1/(polynomial in log10 chl), at several chlorophyll values.
subroutine test_morel_opacity_formula(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(opacity_CS) :: CS ! The control structure
  real :: chl(5) ! Chlorophyll concentrations [mg m-3]
  integer :: n

  chl = [0.03, 0.1, 1.0, 10.0, 50.0]
  call set_morel_cs(CS, 1.0)
  do n=1,5
    ! The only difference from the expected value is the order of the floating point arithmetic.
    call check_real(err, opacity_morel(chl(n), CS), 1.0 / horner(morel_ext, log10(chl(n))), &
                    more="opacity_morel [m-1] at chl [mg m-3] = "//real_str(chl(n)), thr=1.0e-12, rel=.true.)
    call collect_error(error, err)
  enddo
end subroutine test_morel_opacity_formula

!> At chl = 1 mg m-3, log10(chl) = 0 so only the first coefficient contributes.
subroutine test_morel_opacity_chl1(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(opacity_CS) :: CS ! The control structure

  call set_morel_cs(CS, 1.0)
  call check_real(err, opacity_morel(1.0, CS), 1.0/7.925, more="opacity_morel(1.0) [m-1]", thr=1.0e-14, rel=.true.)
  call collect_error(error, err)
end subroutine test_morel_opacity_chl1

!> The blue opacity increases (e-folding length decreases) with chlorophyll from 0.02 to 20 mg m-3.
!! (The published fifth-order polynomial turns over at about 30 mg m-3, near the end of its 0.02-60 range.)
subroutine test_morel_opacity_monotone(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(opacity_CS) :: CS ! The control structure
  real :: chl, op, op_prev ! Chlorophyll [mg m-3] and the current and previous opacities [m-1]
  integer :: n

  call set_morel_cs(CS, 1.0)
  op_prev = 0.0
  do n=0,30
    chl = 0.02 * (20.0/0.02)**(real(n)/30.0)
    op = opacity_morel(chl, CS)
    call check(err, (op > op_prev) .and. (op > 0.0), "opacity_morel [m-1] = "//real_str(op)// &
               " is not larger than the value "//real_str(op_prev)//" at lower chl, chl [mg m-3] = "//real_str(chl))
    call collect_error(error, err)
    op_prev = op
  enddo
end subroutine test_morel_opacity_monotone

!> Chlorophyll outside 0.02-60 mg m-3 is limited to that range.
subroutine test_morel_opacity_clamp(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(opacity_CS) :: CS ! The control structure

  call set_morel_cs(CS, 1.0)
  call check_real(err, opacity_morel(0.0, CS), opacity_morel(0.02, CS), more="chl=0 [m-1]", thr=0.0)
  call collect_error(error, err)
  call check_real(err, opacity_morel(1.0e-4, CS), opacity_morel(0.02, CS), more="chl=1e-4 [m-1]", thr=0.0)
  call collect_error(error, err)
  call check_real(err, opacity_morel(1.0e3, CS), opacity_morel(60.0, CS), more="chl=1e3 [m-1]", thr=0.0)
  call collect_error(error, err)
end subroutine test_morel_opacity_clamp

!> Doubling all extinction length coefficients halves the opacity.
subroutine test_morel_opacity_scaling(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(opacity_CS) :: CS1, CS2 ! The control structures with coefficients differing by a factor of 2
  real :: chl(4) ! Chlorophyll concentrations [mg m-3]
  integer :: n

  chl = [0.01, 0.1, 1.0, 10.0]
  call set_morel_cs(CS1, 1.0) ; call set_morel_cs(CS2, 2.0)
  do n=1,4
    ! Multiplying by 2 is exact in binary floating point, so the results agree to rounding.
    call check_real(err, opacity_morel(chl(n), CS2), 0.5*opacity_morel(chl(n), CS1), &
                    more="scaled opacity [m-1] at chl [mg m-3] = "//real_str(chl(n)), thr=1.0e-14, rel=.true.)
    call collect_error(error, err)
  enddo
end subroutine test_morel_opacity_scaling

!> The penetrating fraction is one minus the published polynomial in log10 chl.
subroutine test_morel_pen_formula(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(opacity_CS) :: CS ! The control structure
  real :: chl(5) ! Chlorophyll concentrations [mg m-3]
  integer :: n

  chl = [0.03, 0.1, 1.0, 10.0, 50.0]
  call set_morel_cs(CS, 1.0)
  do n=1,5
    call check_real(err, SW_pen_frac_morel(chl(n), CS), 1.0 - horner(morel_pen, log10(chl(n))), &
                    more="SW_pen_frac_morel [nondim] at chl [mg m-3] = "//real_str(chl(n)), thr=1.0e-13)
    call collect_error(error, err)
  enddo
  ! At chl = 1 mg m-3 the polynomial reduces to its constant term.
  call check_real(err, SW_pen_frac_morel(1.0, CS), 1.0 - 0.321, more="SW_pen_frac_morel(1.0) [nondim]", thr=1.0e-14)
  call collect_error(error, err)
end subroutine test_morel_pen_formula

!> The penetrating fraction lies between 0 and 1 over the whole range, and falls as chlorophyll increases
!! above 1 mg m-3.  (The published polynomial is not monotonic at lower chlorophyll: it peaks near 1 mg m-3.)
subroutine test_morel_pen_range(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(opacity_CS) :: CS ! The control structure
  real :: chl, f, f_prev ! Chlorophyll [mg m-3] and the current and previous penetrating fractions [nondim]
  integer :: n

  call set_morel_cs(CS, 1.0)
  f_prev = 1.0
  do n=0,30
    chl = 0.02 * (60.0/0.02)**(real(n)/30.0)
    f = SW_pen_frac_morel(chl, CS)
    call check(err, (f > 0.0) .and. (f < 1.0), "SW_pen_frac_morel [nondim] = "//real_str(f)// &
               " is outside (0,1) at chl [mg m-3] = "//real_str(chl))
    call collect_error(error, err)
    if (chl <= 1.0) f_prev = 1.0
    call check(err, (f <= f_prev), "SW_pen_frac_morel [nondim] = "//real_str(f)// &
               " exceeds the previous value "//real_str(f_prev)//" at chl [mg m-3] = "//real_str(chl))
    call collect_error(error, err)
    f_prev = f
  enddo
end subroutine test_morel_pen_range

!> Chlorophyll outside 0.02-60 mg m-3 is limited to that range.
subroutine test_morel_pen_clamp(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(opacity_CS) :: CS ! The control structure

  call set_morel_cs(CS, 1.0)
  call check_real(err, SW_pen_frac_morel(0.0, CS), SW_pen_frac_morel(0.02, CS), more="chl=0 [nondim]", thr=0.0)
  call collect_error(error, err)
  call check_real(err, SW_pen_frac_morel(1.0e3, CS), SW_pen_frac_morel(60.0, CS), more="chl=1e3 [nondim]", thr=0.0)
  call collect_error(error, err)
end subroutine test_morel_pen_clamp

!> At each tabulated chlorophyll value, the lookup returns the Table 1a entry.
subroutine test_ohlmann_nodes(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(optics_type) :: optics ! The optics type holding the lookup tables
  real :: A(2), B(2) ! Band coefficients [nondim] and decay scales [m-1]
  integer :: n

  call init_ohlmann_table(optics)
  do n=1,31
    A = lookup_ohlmann_swpen(tab_chl(n), optics)
    B = lookup_ohlmann_opacity(tab_chl(n), optics)
    ! The lookup is nearest-neighbour in a 401-point table in log10(chl), which was interpolated linearly in
    ! chl from Table 1a.  The nearest table point is within half a table step (0.005 decades, or 1.2% in chl)
    ! of the node, and no coefficient changes by more than about 0.45 times the relative change in chl
    ! (a 0.5% change in the value), so a 2.5% relative tolerance has a safe margin.
    call check_real(err, A(1), tab_a1(n), more="a1 at chl [mg m-3] = "//real_str(tab_chl(n)), thr=2.5e-2, rel=.true.)
    call collect_error(error, err)
    call check_real(err, A(2), tab_a2(n), more="a2 at chl [mg m-3] = "//real_str(tab_chl(n)), thr=2.5e-2, rel=.true.)
    call collect_error(error, err)
    call check_real(err, B(1), tab_b1(n), more="b1 at chl [mg m-3] = "//real_str(tab_chl(n)), thr=2.5e-2, rel=.true.)
    call collect_error(error, err)
    call check_real(err, B(2), tab_b2(n), more="b2 at chl [mg m-3] = "//real_str(tab_chl(n)), thr=2.5e-2, rel=.true.)
    call collect_error(error, err)
  enddo
  ! The end points of the table are exact, as they are on lookup nodes.
  A = lookup_ohlmann_swpen(tab_chl(1), optics)
  call check_real(err, A(1), tab_a1(1), more="a1 at the lowest table node", thr=1.0e-12)
  call collect_error(error, err)
  A = lookup_ohlmann_swpen(tab_chl(31), optics)
  call check_real(err, A(2), tab_a2(31), more="a2 at the highest table node", thr=1.0e-12)
  call collect_error(error, err)
end subroutine test_ohlmann_nodes

!> Between table nodes the lookup returns a value in the range spanned by the bracketing Table 1a entries,
!! and at the midpoint of an interval (in chl) is near the linear interpolant.
subroutine test_ohlmann_between(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(optics_type) :: optics ! The optics type holding the lookup tables
  real :: A(2), B(2) ! Band coefficients [nondim] and decay scales [m-1]
  real :: chl ! Chlorophyll at the middle of a Table 1a interval [mg m-3]
  integer :: n

  call init_ohlmann_table(optics)
  do n=1,30
    chl = 0.5 * (tab_chl(n) + tab_chl(n+1))
    A = lookup_ohlmann_swpen(chl, optics)
    B = lookup_ohlmann_opacity(chl, optics)
    ! The table is linear in chl between nodes, but the lookup takes the nearest of the table points, which
    ! are within 1.2% in chl of the requested value.  This shifts the result by at most about 0.5%, so the
    ! tolerance of 1.5% is generous.
    call check_real(err, A(1), 0.5*tab_a1(n) + 0.5*tab_a1(n+1), thr=1.5e-2, rel=.true., &
                    more="a1 at midpoint chl [mg m-3] = "//real_str(chl))
    call collect_error(error, err)
    call check_real(err, A(2), 0.5*tab_a2(n) + 0.5*tab_a2(n+1), thr=1.5e-2, rel=.true., &
                    more="a2 at midpoint chl [mg m-3] = "//real_str(chl))
    call collect_error(error, err)
    call check_real(err, B(1), 0.5*tab_b1(n) + 0.5*tab_b1(n+1), thr=1.5e-2, rel=.true., &
                    more="b1 at midpoint chl [mg m-3] = "//real_str(chl))
    call collect_error(error, err)
    call check_real(err, B(2), 0.5*tab_b2(n) + 0.5*tab_b2(n+1), thr=1.5e-2, rel=.true., &
                    more="b2 at midpoint chl [mg m-3] = "//real_str(chl))
    call collect_error(error, err)
  enddo
end subroutine test_ohlmann_between

!> Chlorophyll below 0.001 or above 10 mg m-3 returns the end values of the table.
subroutine test_ohlmann_clamp(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(optics_type) :: optics ! The optics type holding the lookup tables
  real :: A_lo(2), A_hi(2), B_lo(2), B_hi(2) ! Band coefficients [nondim] and decay scales [m-1] at the ends

  call init_ohlmann_table(optics)
  A_lo = lookup_ohlmann_swpen(0.001, optics) ; B_lo = lookup_ohlmann_opacity(0.001, optics)
  A_hi = lookup_ohlmann_swpen(10.0, optics) ; B_hi = lookup_ohlmann_opacity(10.0, optics)

  call check_real_array(err, lookup_ohlmann_swpen(1.0e-6, optics), A_lo, more="swpen at chl=1e-6", thr=0.0)
  call collect_error(error, err)
  call check_real_array(err, lookup_ohlmann_swpen(0.0, optics), A_lo, more="swpen at chl=0", thr=0.0)
  call collect_error(error, err)
  call check_real_array(err, lookup_ohlmann_swpen(-1.0, optics), A_lo, more="swpen at chl=-1", thr=0.0)
  call collect_error(error, err)
  call check_real_array(err, lookup_ohlmann_opacity(1.0e-6, optics), B_lo, more="opacity at chl=1e-6", thr=0.0)
  call collect_error(error, err)
  call check_real_array(err, lookup_ohlmann_swpen(100.0, optics), A_hi, more="swpen at chl=100", thr=0.0)
  call collect_error(error, err)
  call check_real_array(err, lookup_ohlmann_opacity(100.0, optics), B_hi, more="opacity at chl=100", thr=0.0)
  call collect_error(error, err)
  call check_real_array(err, lookup_ohlmann_opacity(1.0e5, optics), B_hi, more="opacity at chl=1e5", thr=0.0)
  call collect_error(error, err)
end subroutine test_ohlmann_clamp

!> The decay scales are positive and increase with chlorophyll.
subroutine test_ohlmann_monotone(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(optics_type) :: optics ! The optics type holding the lookup tables
  real :: B(2), B_prev(2) ! Decay scales [m-1] at this and the previous chlorophyll
  real :: chl ! Chlorophyll [mg m-3]
  integer :: n

  call init_ohlmann_table(optics)
  B_prev = 0.0
  do n=0,60
    chl = 0.001 * (10.0/0.001)**(real(n)/60.0)
    B = lookup_ohlmann_opacity(chl, optics)
    call check(err, all(B > B_prev), "Ohlmann opacities [m-1] "//real_str(B(1))//", "//real_str(B(2))// &
               " are not positive and increasing from "//real_str(B_prev(1))//", "//real_str(B_prev(2))// &
               " at chl [mg m-3] = "//real_str(chl))
    call collect_error(error, err)
    B_prev = B
  enddo
  ! The red-band-like second band is always more strongly attenuated than the first.
  B = lookup_ohlmann_opacity(0.3, optics)
  call check(err, B(2) > B(1), "band 2 decay scale should exceed band 1 at chl = 0.3")
  call collect_error(error, err)
end subroutine test_ohlmann_monotone

!> The two band fractions are positive and their sum is less than 1 (the remainder is absorbed at the surface).
subroutine test_ohlmann_swpen_range(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(optics_type) :: optics ! The optics type holding the lookup tables
  real :: A(2) ! Band coefficients [nondim]
  real :: chl ! Chlorophyll [mg m-3]
  integer :: n

  call init_ohlmann_table(optics)
  do n=0,60
    chl = 0.001 * (10.0/0.001)**(real(n)/60.0)
    A = lookup_ohlmann_swpen(chl, optics)
    call check(err, all(A > 0.0) .and. (sum(A) < 1.0), "Ohlmann band fractions "//real_str(A(1))//", "// &
               real_str(A(2))//" [nondim] are not positive with sum below 1 at chl [mg m-3] = "//real_str(chl))
    call collect_error(error, err)
  enddo
end subroutine test_ohlmann_swpen_range

!> The table geometry stored by init_ohlmann_table is consistent with the 401 nodes spanning 0.001-10 mg m-3.
subroutine test_ohlmann_table_params(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(optics_type) :: optics ! The optics type holding the lookup tables

  call init_ohlmann_table(optics)
  call check_real(err, optics%chl_min, 0.001, more="chl_min [mg m-3]", thr=1.0e-15)
  call collect_error(error, err)
  call check_real(err, optics%log10chl_min, -3.0, more="log10chl_min", thr=1.0e-14)
  call collect_error(error, err)
  call check_real(err, optics%log10chl_max, 1.0, more="log10chl_max", thr=1.0e-14)
  call collect_error(error, err)
  call check_real(err, optics%dlog10chl, 4.0/400.0, more="dlog10chl", thr=1.0e-14)
  call collect_error(error, err)
  call check(err, size(optics%a1_lut) == 401, "a1_lut size")
  call collect_error(error, err)
  call check(err, (size(optics%a2_lut) == 401) .and. (size(optics%b1_lut) == 401) .and. &
             (size(optics%b2_lut) == 401), "a2/b1/b2 table sizes")
  call collect_error(error, err)
end subroutine test_ohlmann_table_params

!> optics_nbands and extract_optics_fields return the number of bands that was set.
subroutine test_optics_nbands(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(optics_type), pointer :: optics => NULL() ! An optics structure
  type(optics_type), target :: optics_t ! The target of the optics pointer
  integer :: nb ! The number of bands returned

  call check(err, optics_nbands(optics) == 0, "optics_nbands of an unassociated pointer should be 0")
  call collect_error(error, err)
  optics_t%nbands = 3
  optics => optics_t
  call check(err, optics_nbands(optics) == 3, "optics_nbands should be 3")
  call collect_error(error, err)
  nb = -1
  call extract_optics_fields(optics_t, nbands=nb)
  call check(err, nb == 3, "extract_optics_fields nbands should be 3")
  call collect_error(error, err)
  optics_t%nbands = 0
  call extract_optics_fields(optics_t, nbands=nb)
  call check(err, nb == 0, "extract_optics_fields nbands should be 0")
  call collect_error(error, err)
  nb = 7
  call extract_optics_fields(optics_t)
  call check(err, nb == 7, "extract_optics_fields without nbands must not modify anything")
  call collect_error(error, err)
end subroutine test_optics_nbands

!> A short text representation of a real number for failure messages.
function real_str(x) result(s)
  real, intent(in) :: x !< The number [A]
  character(len=:), allocatable :: s !< The text
  character(len=24) :: buf
  write(buf, '(es14.6)') x
  s = trim(adjustl(buf))
end function real_str

end module MOM_opacity_tests
