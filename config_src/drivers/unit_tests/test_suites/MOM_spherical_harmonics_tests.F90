! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the spherical harmonic transforms in MOM_spherical_harmonics.
!!
!! The tests use the shared grid of the test fixture, which the driver sets to be a global spherical grid of 96 x 48
!! cells of 3.75 degrees.  The expected values are the real spherical harmonics with the normalization of the
!! module (the integral of the square of each harmonic over the sphere is 1 and there is no Condon-Shortley phase),
!! which are
!!   Y_00 = sqrt(1/(4 pi)),  Y_10 = sqrt(3/(4 pi)) cos(t),  Y_11 = sqrt(3/(8 pi)) sin(t) {cos,sin}(lon),
!!   Y_20 = sqrt(5/(16 pi)) (3 cos(t)**2 - 1),  Y_21 = sqrt(15/(8 pi)) sin(t) cos(t) {cos,sin}(lon),
!!   Y_22 = sqrt(15/(32 pi)) sin(t)**2 {cos,sin}(2 lon),
!! where t is the colatitude.  The inverse transform is a sum of these harmonics, with weight 2 for order m > 0, so it
!! is checked pointwise to roundoff.  The forward transform is a sum over the cells of the grid, so it is checked
!! against the exact integrals with the tolerance of the midpoint rule in latitude (the rule is exact in longitude
!! for these orders, as is the sum of the areas of the cells).
module MOM_spherical_harmonics_tests

use MOM_spherical_harmonics, only : spherical_harmonics_init, spherical_harmonics_end, order2index, calc_lmax
use MOM_spherical_harmonics, only : spherical_harmonics_forward, spherical_harmonics_inverse, sht_CS
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, check_real_array, to_string
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

real, parameter :: PI = 4.0 * atan(1.0) !< 3.14159... [nondim]
real, parameter :: DEG = PI / 180.0 !< Converts degrees to radians [rad degree-1]
integer, parameter :: Nd = 4 !< The maximum degree of the transforms in the tests [nondim]
integer, parameter :: Lm = 15 !< The number of harmonics for degree Nd, (Nd+1)*(Nd+2)/2 [nondim]
integer, parameter :: Lm2 = 6 !< The number of harmonics for degree 2 [nondim]
!> The relative size of the error of the midpoint rule in latitude for the products of two harmonics of degree up to 4,
!! for cells of 3.75 degrees [nondim].  The error of the rule is (dlat**2/24) times the second derivative of the
!! integrand, which is at most ~(2*4)**2 = 64 times the integrand, so it is ~ (0.065**2/24)*64 ~ 1e-2 at worst.
real, parameter :: rule_tol = 1.0e-2

contains

!> Collect the spherical harmonics tests.
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("number and index of the harmonics", test_indices), &
    new_unittest("inverse transform of low degree harmonics", test_inverse_known), &
    new_unittest("forward transform of low degree harmonics", test_forward_known), &
    new_unittest("forward transform of the constant", test_forward_constant), &
    new_unittest("round trip of a band-limited field", test_round_trip), &
    new_unittest("reduced degree transforms", test_reduced_degree), &
    new_unittest("reproducing sums and rescaling", test_reproducing) ]
end subroutine collect_tests

!> The index of the harmonic of degree n and order m, when the maximum degree is Nmax [nondim]
integer function idx(n, m, Nmax)
  integer, intent(in) :: n    !< The degree [nondim]
  integer, intent(in) :: m    !< The order [nondim]
  integer, intent(in) :: Nmax !< The maximum degree [nondim]
  idx = order2index(m, Nmax) + (n - m)
end function idx

!> Check the number of harmonics and the order of their indices: the harmonics are stored for each order m in
!! turn, with degree n=m,...,Nd, so the index of order m+1 follows that of order m by Nd+1-m.
subroutine test_indices(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  integer :: Nmax, m, n_count

  do Nmax=0,6
    call check(error, calc_lmax(Nmax), ((Nmax+1)*(Nmax+2))/2, more="number of harmonics for degree "//to_string(Nmax))
    call check(error, order2index(0, Nmax), 1, more="first index for degree "//to_string(Nmax))
    n_count = 0
    do m=0,Nmax
      call check(error, order2index(m, Nmax), n_count + 1, &
                 more="index of order "//to_string(m)//" for degree "//to_string(Nmax))
      n_count = n_count + (Nmax + 1 - m)
    enddo
    call check(error, n_count, calc_lmax(Nmax), more="sum of harmonics over orders for degree "//to_string(Nmax))
  enddo
end subroutine test_indices

!> The inverse transform of a single unit coefficient is the corresponding harmonic, times 2 for m>0.
subroutine test_inverse_known(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(sht_CS) :: sht ! The spherical harmonics control structure
  real, allocatable :: var(:,:), expect(:,:) ! The harmonic from the transform and its exact value [nondim]
  real :: Re(Lm), Im(Lm) ! The coefficients [nondim]
  real :: ct, st, lon ! The cosine and sine of colatitude and the longitude [nondim], [rad]
  integer :: i, j, c

  call test_fixture_init(fx, "sht_inverse", [character(len=40) :: "SAL_HARMONICS_DEGREE = 4"])
  call spherical_harmonics_init(fx%G, fx%PF, sht)
  allocate(var(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), expect(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))

  do c=1,8
    Re(:) = 0.0 ; Im(:) = 0.0 ; expect(:,:) = 0.0
    select case (c)
      case (1) ; Re(idx(0,0,Nd)) = 1.0
      case (2) ; Re(idx(1,0,Nd)) = 1.0
      case (3) ; Re(idx(1,1,Nd)) = 1.0
      case (4) ; Im(idx(1,1,Nd)) = 1.0
      case (5) ; Re(idx(2,0,Nd)) = 1.0
      case (6) ; Re(idx(2,1,Nd)) = 1.0
      case (7) ; Im(idx(2,1,Nd)) = 1.0
      case (8) ; Im(idx(2,2,Nd)) = 1.0
    end select
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      ct = sin(fx%G%geoLatT(i,j) * DEG) ; st = cos(fx%G%geoLatT(i,j) * DEG) ; lon = fx%G%geoLonT(i,j) * DEG
      select case (c)
        case (1) ; expect(i,j) = sqrt(1.0/(4.0*PI))
        case (2) ; expect(i,j) = sqrt(3.0/(4.0*PI)) * ct
        case (3) ; expect(i,j) = 2.0 * sqrt(3.0/(8.0*PI)) * st * cos(lon)
        case (4) ; expect(i,j) = 2.0 * sqrt(3.0/(8.0*PI)) * st * sin(lon)
        case (5) ; expect(i,j) = sqrt(5.0/(16.0*PI)) * (3.0*ct**2 - 1.0)
        case (6) ; expect(i,j) = 2.0 * sqrt(15.0/(8.0*PI)) * st * ct * cos(lon)
        case (7) ; expect(i,j) = 2.0 * sqrt(15.0/(8.0*PI)) * st * ct * sin(lon)
        case (8) ; expect(i,j) = 2.0 * sqrt(15.0/(32.0*PI)) * st**2 * sin(2.0*lon)
      end select
    enddo ; enddo
    call spherical_harmonics_inverse(fx%G, sht, Re, Im, var)
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      call check_real(error, var(i,j), expect(i,j), thr=1.0e-13, more="inverse of unit harmonic "//to_string(c))
    enddo ; enddo
  enddo

  call spherical_harmonics_end(sht)
  call test_fixture_end(fx)
end subroutine test_inverse_known

!> The forward transform of a function is the integral over the sphere of its product with each normalized harmonic
!! (cosine and sine factors without the factor of 2 of the inverse transform), which is evaluated here analytically.
subroutine test_forward_known(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(sht_CS) :: sht ! The spherical harmonics control structure
  real, allocatable :: var(:,:) ! The field to transform [nondim]
  real :: Re(Lm), Im(Lm) ! The coefficients [nondim]
  real :: ct, st, lon ! The cosine and sine of colatitude and the longitude [nondim], [rad]
  integer :: i, j, c

  call test_fixture_init(fx, "sht_forward", [character(len=40) :: "SAL_HARMONICS_DEGREE = 4"])
  call spherical_harmonics_init(fx%G, fx%PF, sht)
  allocate(var(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
  var(:,:) = 0.0

  do c=1,6
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      ct = sin(fx%G%geoLatT(i,j) * DEG) ; st = cos(fx%G%geoLatT(i,j) * DEG) ; lon = fx%G%geoLonT(i,j) * DEG
      select case (c)
        case (1) ; var(i,j) = ct                          ! Y_10 / sqrt(3/(4 pi))
        case (2) ; var(i,j) = st * cos(lon)               ! Y_11 (cosine) / sqrt(3/(8 pi))
        case (3) ; var(i,j) = st * sin(lon)               ! Y_11 (sine) / sqrt(3/(8 pi))
        case (4) ; var(i,j) = 3.0*ct**2 - 1.0             ! Y_20 / sqrt(5/(16 pi))
        case (5) ; var(i,j) = st * ct * cos(lon)          ! Y_21 (cosine) / sqrt(15/(8 pi))
        case (6) ; var(i,j) = st**2 * sin(2.0*lon)        ! Y_22 (sine) / sqrt(15/(32 pi))
      end select
    enddo ; enddo
    call spherical_harmonics_forward(fx%G, sht, var, Re, Im)
    select case (c)
      case (1)
        ! The integral of cos(t)**2 over the sphere is 4 pi / 3
        call check_real(error, Re(idx(1,0,Nd)), sqrt(3.0/(4.0*PI)) * (4.0*PI/3.0), rel=.true., thr=rule_tol, &
                        more="forward S_10 of cos(colatitude)")
      case (2)
        call check_real(error, Re(idx(1,1,Nd)), sqrt(3.0/(8.0*PI)) * (4.0*PI/3.0), rel=.true., thr=rule_tol, &
                        more="forward S_11 cosine of sin(colatitude)*cos(lon)")
        call check_real(error, Im(idx(1,1,Nd)), 0.0, thr=1.0e-12, more="forward S_11 sine of a cosine")
      case (3)
        call check_real(error, Im(idx(1,1,Nd)), sqrt(3.0/(8.0*PI)) * (4.0*PI/3.0), rel=.true., thr=rule_tol, &
                        more="forward S_11 sine of sin(colatitude)*sin(lon)")
        call check_real(error, Re(idx(1,1,Nd)), 0.0, thr=1.0e-12, more="forward S_11 cosine of a sine")
      case (4)
        ! The integral of (3 cos(t)**2 - 1)**2 over the sphere is 4 pi * 4/5
        call check_real(error, Re(idx(2,0,Nd)), sqrt(5.0/(16.0*PI)) * (4.0*PI*0.8), rel=.true., thr=rule_tol, &
                        more="forward S_20")
      case (5)
        ! The integral of (sin(t) cos(t) cos(lon))**2 over the sphere is (4/15) * pi
        call check_real(error, Re(idx(2,1,Nd)), sqrt(15.0/(8.0*PI)) * (4.0*PI/15.0), rel=.true., thr=rule_tol, &
                        more="forward S_21 cosine")
      case (6)
        ! The integral of (sin(t)**2 sin(2 lon))**2 over the sphere is (16/15) * pi
        call check_real(error, Im(idx(2,2,Nd)), sqrt(15.0/(32.0*PI)) * (16.0*PI/15.0), rel=.true., thr=rule_tol, &
                        more="forward S_22 sine")
    end select
    ! The coefficients of the other harmonics that are orthogonal to the field are small, and the
    ! imaginary part of the m=0 modes is exactly zero because sin(0)=0.
    call check_real_array(error, Im(1:idx(Nd,0,Nd)), [(0.0, i=1,idx(Nd,0,Nd))], thr=1.0e-12, &
                          more="the sine coefficients of order 0 are zero")
  enddo

  call spherical_harmonics_end(sht)
  call test_fixture_end(fx)
end subroutine test_forward_known

!> The forward transform of a constant field c is c*sqrt(4 pi) in the (0,0) harmonic, since the areas of the cells
!! add to the area of the sphere, and the other harmonics are orthogonal to it.
subroutine test_forward_constant(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(sht_CS) :: sht ! The spherical harmonics control structure
  real, allocatable :: var(:,:) ! The field to transform [nondim]
  real :: Re(Lm), Im(Lm) ! The coefficients [nondim]
  integer :: l

  call test_fixture_init(fx, "sht_constant", [character(len=40) :: "SAL_HARMONICS_DEGREE = 4"])
  call spherical_harmonics_init(fx%G, fx%PF, sht)
  allocate(var(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
  var(:,:) = 3.0

  call spherical_harmonics_forward(fx%G, sht, var, Re, Im)
  call check_real(error, Re(1), 3.0 * sqrt(4.0*PI), rel=.true., thr=3.0e-4, more="S_00 of a constant")
  do l=2,Lm
    ! Odd degrees cancel by symmetry, and even degrees are small because of the midpoint rule.
    call check_real(error, Re(l), 0.0, thr=rule_tol, more="orthogonality of a constant to harmonic "//to_string(l))
    call check_real(error, Im(l), 0.0, thr=1.0e-12, more="sine coefficient of a constant, harmonic "//to_string(l))
  enddo

  call spherical_harmonics_end(sht)
  call test_fixture_end(fx)
end subroutine test_forward_constant

!> A field built by the inverse transform from arbitrary coefficients of degree up to Nd is returned
!! to those coefficients by the forward transform, to the accuracy of the midpoint rule: the harmonics
!! are orthonormal for the weighted sum.
subroutine test_round_trip(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(sht_CS) :: sht ! The spherical harmonics control structure
  real, allocatable :: var(:,:) ! The field [nondim]
  real :: Re(Lm), Im(Lm) ! The coefficients to invert [nondim]
  real :: Re2(Lm), Im2(Lm) ! The coefficients of the forward transform [nondim]
  integer :: l, m, n

  call test_fixture_init(fx, "sht_roundtrip", [character(len=40) :: "SAL_HARMONICS_DEGREE = 4"])
  call spherical_harmonics_init(fx%G, fx%PF, sht)
  allocate(var(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))

  do m=0,Nd ; do n=m,Nd
    l = idx(n, m, Nd)
    Re(l) = 1.0 / real(1 + n + 2*m) ; Im(l) = 0.5 / real(2 + n)
    if (m == 0) Im(l) = 0.0
  enddo ; enddo
  call spherical_harmonics_inverse(fx%G, sht, Re, Im, var)
  call spherical_harmonics_forward(fx%G, sht, var, Re2, Im2)
  ! The weight of 2 of the inverse transform for m>0 cancels the factor 1/2 of the integral of cos(m lon)**2.
  do m=0,Nd ; do n=m,Nd
    l = idx(n, m, Nd)
    call check_real(error, Re2(l), Re(l), thr=rule_tol, &
                    more="round trip cosine coefficient n="//to_string(n)//" m="//to_string(m))
    call check_real(error, Im2(l), Im(l), thr=rule_tol, &
                    more="round trip sine coefficient n="//to_string(n)//" m="//to_string(m))
  enddo ; enddo

  call spherical_harmonics_end(sht)
  call test_fixture_end(fx)
end subroutine test_round_trip

!> Transforms to a degree below the maximum degree of the module use the same harmonics, stored with a
!! different index.
subroutine test_reduced_degree(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(sht_CS) :: sht ! The spherical harmonics control structure
  real, allocatable :: var(:,:), var_r(:,:), var_p(:,:) ! The field, its inverse transform to degree 2 and
                                          ! the inverse transform of the degree 2 coefficients to degree Nd [nondim]
  real :: Re(Lm), Im(Lm) ! The coefficients of the transform to degree Nd [nondim]
  real :: Re2(Lm2), Im2(Lm2) ! The coefficients of the transform to degree 2 [nondim]
  real :: Re_p(Lm), Im_p(Lm) ! The coefficients with those above degree 2 removed [nondim]
  integer :: i, j, m, n

  call test_fixture_init(fx, "sht_reduced", [character(len=40) :: "SAL_HARMONICS_DEGREE = 4"])
  call spherical_harmonics_init(fx%G, fx%PF, sht)
  allocate(var(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), var_r(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
  allocate(var_p(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
  var(:,:) = 0.0
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    var(i,j) = 2.0 + sin(fx%G%geoLatT(i,j)*DEG) + cos(fx%G%geoLatT(i,j)*DEG)**2 * cos(2.0*fx%G%geoLonT(i,j)*DEG) &
               + 0.3 * cos(fx%G%geoLatT(i,j)*DEG)**4 * sin(4.0*fx%G%geoLonT(i,j)*DEG)
  enddo ; enddo

  call spherical_harmonics_forward(fx%G, sht, var, Re, Im)
  call spherical_harmonics_forward(fx%G, sht, var, Re2, Im2, Nd=2)
  Re_p(:) = 0.0 ; Im_p(:) = 0.0
  do m=0,2 ; do n=m,2
    call check_real(error, Re2(idx(n,m,2)), Re(idx(n,m,Nd)), thr=1.0e-12, &
                    more="degree 2 cosine coefficient n="//to_string(n)//" m="//to_string(m))
    call check_real(error, Im2(idx(n,m,2)), Im(idx(n,m,Nd)), thr=1.0e-12, &
                    more="degree 2 sine coefficient n="//to_string(n)//" m="//to_string(m))
    Re_p(idx(n,m,Nd)) = Re(idx(n,m,Nd)) ; Im_p(idx(n,m,Nd)) = Im(idx(n,m,Nd))
  enddo ; enddo

  ! The inverse to degree 2 of the degree 2 coefficients is the inverse to degree Nd with the others set to 0.
  call spherical_harmonics_inverse(fx%G, sht, Re2, Im2, var_r, Nd=2)
  call spherical_harmonics_inverse(fx%G, sht, Re_p, Im_p, var_p)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real(error, var_r(i,j), var_p(i,j), thr=1.0e-12, more="inverse transform to degree 2")
  enddo ; enddo

  call spherical_harmonics_end(sht)
  call test_fixture_end(fx)
end subroutine test_reduced_degree

!> The forward transform with reproducing sums agrees with the simple sums to roundoff, and with the units of the
!! field rescaled, the coefficients are in the same units.
subroutine test_reproducing(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx, fxr ! The test fixtures, with simple and reproducing sums
  type(sht_CS) :: sht, shtr ! The spherical harmonics control structures
  real, allocatable :: var(:,:), var_s(:,:) ! The field [a] and the field in units 4 times smaller [A]
  real :: Re(Lm), Im(Lm) ! The coefficients with simple sums [a]
  real :: Rer(Lm), Imr(Lm) ! The coefficients with reproducing sums [a]
  real :: Res(Lm), Ims(Lm) ! The coefficients with reproducing sums, rescaled [A]
  real, parameter :: sc = 4.0 ! The ratio of the units of var_s to the units of var [A a-1]
  integer :: i, j

  call test_fixture_init(fx, "sht_simple", [character(len=40) :: "SAL_HARMONICS_DEGREE = 4"])
  call test_fixture_init(fxr, "sht_repro", [character(len=40) :: "SAL_HARMONICS_DEGREE = 4", &
                                            "SHT_REPRODUCING_SUM = True"])
  call spherical_harmonics_init(fx%G, fx%PF, sht)
  call spherical_harmonics_init(fxr%G, fxr%PF, shtr)
  allocate(var(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), var_s(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
  var(:,:) = 0.0
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    var(i,j) = 1.5 + sin(fx%G%geoLatT(i,j)*DEG) * cos(fx%G%geoLonT(i,j)*DEG) &
               + 0.4 * cos(fx%G%geoLatT(i,j)*DEG)**2 * sin(3.0*fx%G%geoLonT(i,j)*DEG)
  enddo ; enddo
  var_s(:,:) = sc * var(:,:)

  call spherical_harmonics_forward(fx%G, sht, var, Re, Im)
  call spherical_harmonics_forward(fxr%G, shtr, var, Rer, Imr)
  call spherical_harmonics_forward(fxr%G, shtr, var_s, Res, Ims, tmp_scale=1.0/sc)
  call check_real_array(error, Rer, Re, thr=1.0e-10, more="reproducing and simple cosine coefficients")
  call check_real_array(error, Imr, Im, thr=1.0e-10, more="reproducing and simple sine coefficients")
  call check_real_array(error, Res, sc * Rer, thr=1.0e-10, more="rescaled reproducing cosine coefficients")
  call check_real_array(error, Ims, sc * Imr, thr=1.0e-10, more="rescaled reproducing sine coefficients")

  call spherical_harmonics_end(sht)
  call spherical_harmonics_end(shtr)
  call test_fixture_end(fx)
  call test_fixture_end(fxr)
end subroutine test_reproducing

end module MOM_spherical_harmonics_tests
