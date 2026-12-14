! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the extended fixed point sums of MOM_coms: the sums of 1-d, 2-d and 3-d arrays with the options to
!! return error codes instead of stopping, to skip the overflow checks, to sum on one PE or to undo a scaling, the
!! sums by layer, the non-reproducing sums that return extended fixed point values, and the arithmetic on extended
!! fixed point numbers.
!!
!! The values that are summed are multiples of 1/8 of modest size, so that every sum is exact and equals the
!! sum that is worked out here by hand in an order that differs from the order of the sums of the module.
module MOM_coms_more_tests

use MOM_coms, only : reproducing_sum, reproducing_sum_EFP, EFP_type, EFP_to_real, real_to_EFP, EFP_real_diff
use MOM_coms, only : EFP_sum_across_PEs, EFP_plus, EFP_minus, query_EFP_overflow_error, reset_EFP_overflow_error
use MOM_coms, only : operator(+), operator(-), assignment(=)
use MOM_testdrive_utils, only : check, check_real, check_real_array
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use iso_fortran_env, only : int64
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

contains

!> Collect the tests of the sums
subroutine collect_tests(testsuite)
  type(unittest_type), allocatable, intent(out) :: testsuite(:) !< The tests

  testsuite = [ &
      new_unittest("extended fixed point sums of 1-d arrays", test_efp_1d), &
      new_unittest("extended fixed point sums of 2-d arrays", test_efp_2d), &
      new_unittest("sums of 2-d arrays that are not reproducing", test_sum_2d_plain), &
      new_unittest("sums of 3-d arrays, by layer and with error codes", test_sum_3d), &
      new_unittest("conversion and arithmetic of extended fixed point numbers", test_efp_arithmetic) &
      ]
end subroutine collect_tests

!> A quiet NaN, created without arithmetic [nondim]
real function nan_value()
  nan_value = transfer(9221120237041090560_int64, 1.0)
end function nan_value

!> Sums of 1-d arrays in extended fixed point format, which can be scaled, skip the check for overflow,
!! be done on one PE and report errors with a code
subroutine test_efp_1d(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(EFP_type) :: e
  real :: a(5) ! The values that are summed [a]
  real :: big(2) ! Values that are too large to be summed [a]
  integer :: err ! An error code [nondim]

  call test_fixture_init(fx, "coms_efp_1d")
  a = [1.5, 2.25, -0.75, 1024.0, 0.125]
  ! The sum 1027.125 does not depend on the order of the terms
  e = reproducing_sum_EFP(a)
  call check_real(error, EFP_to_real(e), 1027.125, more="sum of a 1-d array", thr=0.0)
  e = reproducing_sum_EFP(a(5:1:-1))
  call check_real(error, EFP_to_real(e), 1027.125, more="sum of a 1-d array in the opposite order", thr=0.0)
  e = reproducing_sum_EFP(a, overflow_check=.false.)
  call check_real(error, EFP_to_real(e), 1027.125, more="sum of a 1-d array without checking for overflow", thr=0.0)
  e = reproducing_sum_EFP(a, only_on_PE=.true.)
  call check_real(error, EFP_to_real(e), 1027.125, more="sum of a 1-d array on one PE", thr=0.0)
  e = reproducing_sum_EFP(a, unscale=0.5)
  call check_real(error, EFP_to_real(e), 513.5625, more="sum of a 1-d array with the scaling undone by 0.5", thr=0.0)
  e = reproducing_sum_EFP(a, overflow_check=.false., unscale=4.0)
  call check_real(error, EFP_to_real(e), 4108.5, &
                  more="sum of a 1-d array with the scaling undone by 4, without checking for overflow", thr=0.0)

  ! With an error code, nothing stops and the result is zero for a sum that fails
  e = reproducing_sum_EFP(a, err=err)
  call check(error, err, 0, more="no error code for a sum that works")
  call check_real(error, EFP_to_real(e), 1027.125, more="sum of a 1-d array with an error code", thr=0.0)
  e = reproducing_sum_EFP([1.0, nan_value()], err=err)
  call check(error, iand(err, 4) /= 0, .true., more="a NaN in a 1-d array is reported with the code 4")
  call check_real(error, EFP_to_real(e), 0.0, more="the sum of a 1-d array with a NaN is zero", thr=0.0)
  big = [1.0e50, 1.0]
  e = reproducing_sum_EFP(big, err=err)
  call check(error, (err /= 0) .and. (iand(err, 4) == 0), .true., &
             more="an overflow in the sum of a 1-d array is reported")
  call check_real(error, EFP_to_real(e), 0.0, more="the sum of a 1-d array that overflows is zero", thr=0.0)
  call test_fixture_end(fx)
end subroutine test_efp_1d

!> Sums of 2-d arrays in extended fixed point format over sub-arrays, with options and error codes
subroutine test_efp_2d(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(EFP_type) :: e
  real :: a(4,3) ! The values that are summed [a]
  real :: s_all, s_sub ! The sums of all the values and of those of the sub-array [a]
  integer :: i, j, err

  call test_fixture_init(fx, "coms_efp_2d")
  s_all = 0.0 ; s_sub = 0.0
  do j=1,3 ; do i=1,4
    a(i,j) = 0.125 * real(i + 7*j) - 1.0
  enddo ; enddo
  do i=1,4 ; do j=1,3 ; s_all = s_all + a(i,j) ; enddo ; enddo
  do j=2,3 ; do i=2,3 ; s_sub = s_sub + a(i,j) ; enddo ; enddo

  e = reproducing_sum_EFP(a)
  call check_real(error, EFP_to_real(e), s_all, more="sum of a 2-d array", thr=0.0)
  e = reproducing_sum_EFP(a, isr=2, ier=3, jsr=2, jer=3)
  call check_real(error, EFP_to_real(e), s_sub, more="sum of a part of a 2-d array", thr=0.0)
  e = reproducing_sum_EFP(a, overflow_check=.false.)
  call check_real(error, EFP_to_real(e), s_all, more="sum of a 2-d array without checking for overflow", thr=0.0)
  e = reproducing_sum_EFP(a, overflow_check=.false., unscale=0.25, err=err)
  call check(error, err, 0, more="no error code for a 2-d sum that works")
  call check_real(error, EFP_to_real(e), 0.25*s_all, more="2-d sum without the check and with a scale", thr=0.0)
  a(2,2) = nan_value()
  e = reproducing_sum_EFP(a, err=err)
  call check(error, iand(err, 4) /= 0, .true., more="a NaN in a 2-d array is reported with the code 4")
  call check_real(error, EFP_to_real(e), 0.0, more="the sum of a 2-d array with a NaN is zero", thr=0.0)
  a(2,2) = 1.0e50
  e = reproducing_sum_EFP(a, err=err)
  call check(error, (err /= 0) .and. (iand(err, 4) == 0), .true., &
             more="an overflow in the sum of a 2-d array is reported")
  e = reproducing_sum_EFP(a, err=err)
  call check_real(error, EFP_to_real(e), 0.0, more="the sum of a 2-d array that overflows is zero", thr=0.0)
  call test_fixture_end(fx)
end subroutine test_efp_2d

!> Sums of 2-d arrays that are not done in a reproducing way, which can also return the extended fixed point value
subroutine test_sum_2d_plain(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(EFP_type) :: e
  real :: a(3,3), s ! The values that are summed, and their sum [a]
  integer :: i, j, err

  call test_fixture_init(fx, "coms_plain_2d")
  s = 0.0
  do j=1,3 ; do i=1,3
    a(i,j) = 0.5 * real(i - j) + 0.125 * real(i*j)
  enddo ; enddo
  do j=1,3 ; do i=1,3 ; s = s + a(i,j) ; enddo ; enddo

  call check_real(error, reproducing_sum(a, reproducing=.false.), s, more="non-reproducing sum", thr=0.0)
  call check_real(error, reproducing_sum(a, reproducing=.false., only_on_PE=.true.), s, &
                  more="non-reproducing sum on one PE", thr=0.0)
  call check_real(error, reproducing_sum(a, reproducing=.false., unscale=2.0), s, &
                  more="non-reproducing sum with a scale is returned in the units of the array", thr=0.0)
  call check_real(error, reproducing_sum(a, reproducing=.false., EFP_sum=e, err=err), s, &
                  more="non-reproducing sum with the extended fixed point value", thr=0.0)
  call check_real(error, EFP_to_real(e), s, more="the extended fixed point value of a non-reproducing sum", thr=0.0)
  call check(error, err, 0, more="no error code for a non-reproducing sum that works")
  call check_real(error, reproducing_sum(a, reproducing=.false., EFP_sum=e), s, &
                  more="non-reproducing sum with the extended fixed point value and no error code", thr=0.0)
  a(2,2) = 1.0e50
  s = reproducing_sum(a, reproducing=.false., EFP_sum=e, err=err)
  call check(error, (err /= 0) .and. (iand(err, 4) == 0), .true., &
             more="an overflow in a non-reproducing sum is reported")
  a(2,2) = nan_value()
  s = reproducing_sum(a, reproducing=.false., EFP_sum=e, err=err)
  call check(error, iand(err, 4) /= 0, .true., more="a NaN in a non-reproducing sum is reported with the code 4")
  call test_fixture_end(fx)
end subroutine test_sum_2d_plain

!> Sums of 3-d arrays: by layer, with the layer sums in extended fixed point format, and with error codes
subroutine test_sum_3d(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(EFP_type) :: e, el(3)
  real :: a(3,2,3) ! The values that are summed [a]
  real :: layer(3) ! The sums of the layers [a]
  real :: sums(3) ! The sums of the layers that the routine returns [a]
  real :: s ! The sum of all of the values [a]
  integer :: i, j, k, err

  call test_fixture_init(fx, "coms_sum_3d")
  layer(:) = 0.0
  do k=1,3 ; do j=1,2 ; do i=1,3
    a(i,j,k) = 0.125 * real(i + 3*j + 11*k) - 2.0
  enddo ; enddo ; enddo
  do k=1,3 ; do j=1,2 ; do i=1,3 ; layer(k) = layer(k) + a(i,j,k) ; enddo ; enddo ; enddo
  s = layer(1) + layer(2) + layer(3)

  call check_real(error, reproducing_sum(a), s, more="sum of a 3-d array", thr=0.0)
  call check_real(error, reproducing_sum(a, unscale=2.0), s, &
                  more="sum of a 3-d array with a scale is returned in the units of the array", thr=0.0)
  call check_real(error, reproducing_sum(a, unscale=2.0, EFP_sum=e), s, &
                  more="sum of a 3-d array with a scale and the extended fixed point sum", thr=0.0)
  call check_real(error, EFP_to_real(e), 2.0*s, &
             more="the extended fixed point sum of a 3-d array holds the unscaled sum", &
                  thr=0.0)
  call check_real(error, reproducing_sum(a, isr=2, ier=3, jsr=1, jer=1), &
                  sum(a(2:3,1,:)), more="sum of a part of a 3-d array", thr=0.0)
  call check_real(error, reproducing_sum(a, sums=sums, EFP_sum=e, EFP_lay_sums=el), s, &
                  more="sum of a 3-d array with the sums of its layers", thr=0.0)
  call check_real_array(error, sums, layer, more="the sums of the layers", thr=0.0)
  call check_real(error, EFP_to_real(e), s, more="the extended fixed point sum of a 3-d array with layer sums", thr=0.0)
  call check_real(error, EFP_to_real(el(2)), layer(2), more="the extended fixed point sum of one layer", thr=0.0)
  call check_real(error, reproducing_sum(a, sums=sums, unscale=0.5, err=err), s, &
                  more="sum of a 3-d array with the sums of its layers and a scale", thr=0.0)
  call check_real_array(error, sums, layer, more="the sums of the layers with a scale", thr=0.0)
  call check(error, err, 0, more="no error code for a sum of layers that works")
  call check_real(error, reproducing_sum(a, EFP_lay_sums=el, only_on_PE=.true.), s, &
                  more="sum of a 3-d array on one PE with the extended fixed point sums of the layers", thr=0.0)
  call check_real(error, EFP_to_real(el(3)), layer(3), more="the extended fixed point sum of the last layer", thr=0.0)
  call check_real(error, reproducing_sum(a, err=err), s, more="sum of a 3-d array with an error code", thr=0.0)
  call check(error, err, 0, more="no error code for a 3-d sum that works")

  ! Errors are reported with codes, and the sums that fail are zero
  a(2,1,2) = nan_value()
  s = reproducing_sum(a, err=err)
  call check(error, iand(err, 4) /= 0, .true., more="a NaN in a 3-d array is reported with the code 4")
  call check_real(error, s, 0.0, more="the sum of a 3-d array with a NaN is zero", thr=0.0)
  s = reproducing_sum(a, sums=sums, err=err)
  call check(error, iand(err, 4) /= 0, .true., more="a NaN in a 3-d array with layer sums is reported with the code 4")
  call check_real_array(error, sums, [0.0, 0.0, 0.0], more="the layer sums with a NaN are zero", thr=0.0)
  a(2,1,2) = 1.0e50
  s = reproducing_sum(a, err=err)
  call check(error, (err /= 0) .and. (iand(err, 4) == 0), .true., &
             more="an overflow in the sum of a 3-d array is reported")
  s = reproducing_sum(a, sums=sums, err=err)
  call check(error, (err /= 0) .and. (iand(err, 4) == 0), .true., more="an overflow with layer sums is reported")
  call test_fixture_end(fx)
end subroutine test_sum_3d

!> Conversion of reals to extended fixed point numbers and their arithmetic, the sums across PEs and the flag for
!! overflows that the module keeps
subroutine test_efp_arithmetic(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(EFP_type) :: x, y, z, list(2)
  logical :: over, isnan, errs(2)
  integer :: err

  call test_fixture_init(fx, "coms_efp_arith")
  x = real_to_EFP(5.5) ; y = real_to_EFP(2.25)
  call check_real(error, EFP_real_diff(x, y), 3.25, more="the difference of two extended fixed point numbers", thr=0.0)
  z = x - y
  call check_real(error, EFP_to_real(z), 3.25, more="the difference as an operator", thr=0.0)
  z = x + y
  call check_real(error, EFP_to_real(z), 7.75, more="the sum as an operator", thr=0.0)
  z = EFP_plus(x, y) ; call check_real(error, EFP_to_real(z), 7.75, more="the sum as a function", thr=0.0)
  z = EFP_minus(y, x) ; call check_real(error, EFP_to_real(z), -3.25, more="the difference as a function", thr=0.0)
  call check_real(error, EFP_real_diff(y, x), -3.25, more="the difference of two numbers is antisymmetric", thr=0.0)

  ! Values that cannot be represented are flagged and not stopped on when the flags are asked for
  over = .false. ; isnan = .false.
  z = real_to_EFP(nan_value(), overflow=over, is_NaN=isnan)
  call check(error, isnan, .true., more="a NaN is flagged by real_to_EFP")
  over = .false. ; isnan = .false.
  z = real_to_EFP(1.0e50, overflow=over, is_NaN=isnan)
  call check(error, over, .true., more="a value that is too large is flagged by real_to_EFP")
  call check(error, isnan, .false., more="a value that is too large is not a NaN")
  over = .false.
  z = real_to_EFP(3.0, overflow=over)
  call check(error, over, .false., more="a value that can be represented is not flagged")
  call check_real(error, EFP_to_real(z), 3.0, more="a value that is converted and converted back", thr=0.0)

  ! The module's flag for overflows is set by sums across PEs of values that are too large, and can be reset
  call reset_EFP_overflow_error()
  call check(error, query_EFP_overflow_error(), .false., more="the overflow flag is reset")
  list(1) = real_to_EFP(1.25) ; list(2) = real_to_EFP(-0.5)
  call EFP_sum_across_PEs(list, 2, errors=errs)
  call check(error, any(errs), .false., more="no errors in the sums of a list across PEs")
  call check_real(error, EFP_to_real(list(1)), 1.25*real(num_pes_here()), &
                  more="the first sum of a list across PEs", thr=0.0)
  call check_real(error, EFP_to_real(list(2)), -0.5*real(num_pes_here()), &
                  more="the second sum of a list across PEs", thr=0.0)
  x = real_to_EFP(0.75)
  call EFP_sum_across_PEs(x, error=over)
  call check(error, over, .false., more="no error in the sum of a value across PEs")
  call check_real(error, EFP_to_real(x), 0.75*real(num_pes_here()), more="the sum of a value across PEs", thr=0.0)
  err = 0
  call check(error, err, 0, more="the error code is unchanged by the sums that work")
  call check(error, query_EFP_overflow_error(), .false., more="the overflow flag is not set by sums that work")
  call test_fixture_end(fx)
end subroutine test_efp_arithmetic

!> The number of PEs [nondim]
integer function num_pes_here()
  use MOM_coms, only : num_PEs
  num_pes_here = num_PEs()
end function num_pes_here

end module MOM_coms_more_tests
