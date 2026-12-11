! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the tools that check the uniqueness of dimensional scaling factors.
!!
!! Only the paths that do not write messages are tested: non_unique_scales is always called with
!! silent=.true., and check_scaling_uniqueness, which writes at verbosity 3 and above, is not called.
module MOM_unique_scales_tests

use MOM_unique_scales, only : scales_to_powers, encode_dim_powers, non_unique_scales, int_array_msg
use testdrive, only : check, error_type, new_unittest, unittest_type
use MOM_testdrive_utils, only : collect_error

implicit none ; private

public :: collect_tests

contains

!> Collect the unique-scaling tests.
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("scales_to_powers exact powers of two", test_powers_exact), &
    new_unittest("scales_to_powers sign and zero", test_powers_sign_zero), &
    new_unittest("scales_to_powers non powers", test_powers_nonexact), &
    new_unittest("scales_to_powers tolerance", test_powers_tolerance), &
    new_unittest("encode_dim_powers simple descriptors", test_encode_simple), &
    new_unittest("encode_dim_powers repeated and unknown", test_encode_repeat_unknown), &
    new_unittest("encode_dim_powers without a marker", test_encode_no_marker), &
    new_unittest("encode_dim_powers after an equals sign", test_encode_equals), &
    new_unittest("non_unique_scales of a unique set", test_unique_set), &
    new_unittest("non_unique_scales of colliding pairs", test_collision_pair), &
    new_unittest("non_unique_scales of three-way collision", test_collision_triple), &
    new_unittest("non_unique_scales with too few scales", test_too_few_scales), &
    new_unittest("non_unique_scales merges equivalent combinations", test_merged_combinations), &
    new_unittest("non_unique_scales saturates", test_cost_saturation), &
    new_unittest("int_array_msg formatting", test_int_array_msg) ]
end subroutine collect_tests

!> Exact powers of two are returned as their exponents.
subroutine test_powers_exact(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  integer :: p(7) ! Powers of two found
  integer :: n ! A loop index
  character(len=2) :: lbl ! Label of the element

  call scales_to_powers([1.0, 2.0, 0.5, 1024.0, 0.25, 2.0**30, 2.0**(-20)], p)
  call check(err, p(1), 0, more='scale 1')
  call collect_error(error, err)
  call check(err, p(2), 1, more='scale 2')
  call collect_error(error, err)
  call check(err, p(3), -1, more='scale 0.5')
  call collect_error(error, err)
  call check(err, p(4), 10, more='scale 1024')
  call collect_error(error, err)
  call check(err, p(5), -2, more='scale 0.25')
  call collect_error(error, err)
  call check(err, p(6), 30, more='scale 2^30')
  call collect_error(error, err)
  call check(err, p(7), -20, more='scale 2^-20')
  call collect_error(error, err)

  ! 2^n for a range of n round-trips.
  do n = -40, 40, 7
    call scales_to_powers([2.0**n], p(1:1))
    write(lbl, '(I2)') n
    call check(err, p(1), n, more='round trip of 2^'//lbl)
    call collect_error(error, err)
  enddo
end subroutine test_powers_exact

!> The sign of a scale is ignored, and a zero scale returns 0.
subroutine test_powers_sign_zero(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  integer :: p(3) ! Powers of two found

  call scales_to_powers([-8.0, -0.125, 0.0], p)
  call check(err, p(1), 3, more='scale -8')
  call collect_error(error, err)
  call check(err, p(2), -3, more='scale -0.125')
  call collect_error(error, err)
  call check(err, p(3), 0, more='scale 0')
  call collect_error(error, err)
end subroutine test_powers_sign_zero

!> Scales that are not powers of two return 0.
subroutine test_powers_nonexact(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  integer :: p(5) ! Powers of two found

  call scales_to_powers([3.0, 10.0, 0.1, 1.5, 1.0e3], p)
  call check(err, all(p == 0), .true., more='3, 10, 0.1, 1.5 and 1000 are not powers of 2')
  call collect_error(error, err)
end subroutine test_powers_nonexact

!> A scale within a relative 1e-8 of a power of two is accepted, but 1e-3 away is not (the
!! code tolerance is 1e-6 in the base 2 logarithm).
subroutine test_powers_tolerance(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  integer :: p(4) ! Powers of two found

  call scales_to_powers([4.0*(1.0 + 1.0e-8), 4.0*(1.0 - 1.0e-8), 4.0*(1.0 + 1.0e-3), 0.5*(1.0 - 1.0e-3)], p)
  call check(err, p(1), 2, more='4*(1+1e-8)')
  call collect_error(error, err)
  call check(err, p(2), 2, more='4*(1-1e-8)')
  call collect_error(error, err)
  call check(err, p(3), 0, more='4*(1+1e-3)')
  call collect_error(error, err)
  call check(err, p(4), 0, more='0.5*(1-1e-3)')
  call collect_error(error, err)
end subroutine test_powers_tolerance

!> Check the parsing of typical MOM6 unit descriptors.
subroutine test_encode_simple(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  character(len=2), parameter :: key(4) = [character(len=2) :: "Z", "L", "T", "R"] ! Dimension names
  integer :: dp(4) ! The powers of each dimension in the key

  call encode_dim_powers("[Z T-1 ~> m s-1]", key, dp)
  call check(err, int_array_msg(dp), "1 0 -1 0", more='[Z T-1 ~> m s-1]')
  call collect_error(error, err)
  call encode_dim_powers("[L2 T-2 ~> m2 s-2]", key, dp)
  call check(err, int_array_msg(dp), "0 2 -2 0", more='[L2 T-2 ~> m2 s-2]')
  call collect_error(error, err)
  call encode_dim_powers("[R L2 Z T-2 ~> J m-2]", key, dp)
  call check(err, int_array_msg(dp), "1 2 -2 1", more='[R L2 Z T-2 ~> J m-2]')
  call collect_error(error, err)
  call encode_dim_powers("[R-1 Z3 ~> m3 kg-1]", key, dp)
  call check(err, int_array_msg(dp), "3 0 0 -1", more='[R-1 Z3 ~> m3 kg-1]')
  call collect_error(error, err)
  call encode_dim_powers("[L-12 T10 ~> m-12 s10]", key, dp)
  call check(err, int_array_msg(dp), "0 -12 10 0", more='two-digit exponents')
  call collect_error(error, err)
end subroutine test_encode_simple

!> Repeated dimensions accumulate their powers, and names that are not in the key are ignored.
subroutine test_encode_repeat_unknown(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  character(len=2), parameter :: key(3) = [character(len=2) :: "Z", "L", "T"] ! Dimension names
  integer :: dp(3) ! The powers of each dimension in the key

  call encode_dim_powers("[L L2 T-1 ~> m3 s-1]", key, dp)
  call check(err, int_array_msg(dp), "0 3 -1", more='repeated L')
  call collect_error(error, err)
  call encode_dim_powers("[L Q2 H-1 T ~> m]", key, dp)
  call check(err, int_array_msg(dp), "0 1 1", more='unknown names Q and H')
  call collect_error(error, err)
  call encode_dim_powers("[Z L-1 Z-1 ~> m]", key, dp)
  call check(err, int_array_msg(dp), "0 -1 0", more='cancelling powers of Z')
  call collect_error(error, err)
end subroutine test_encode_repeat_unknown

!> A descriptor without "~>" encodes to all zeros, even if it contains key names.
subroutine test_encode_no_marker(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  character(len=2), parameter :: key(3) = [character(len=2) :: "Z", "L", "T"] ! Dimension names
  integer :: dp(3) ! The powers of each dimension in the key

  dp(:) = 5
  call encode_dim_powers("[Z L T]", key, dp)
  call check(err, int_array_msg(dp), "0 0 0", more='no ~> in descriptor')
  call collect_error(error, err)
  dp(:) = 5
  call encode_dim_powers("", key, dp)
  call check(err, int_array_msg(dp), "0 0 0", more='empty descriptor')
  call collect_error(error, err)
  dp(:) = 5
  call encode_dim_powers("[ ~> m]", key, dp)
  call check(err, int_array_msg(dp), "0 0 0", more='descriptor with no dimensions')
  call collect_error(error, err)
end subroutine test_encode_no_marker

!> Text before the last "=" within the brackets is not parsed, and the leading bracket is optional.
subroutine test_encode_equals(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  character(len=2), parameter :: key(3) = [character(len=2) :: "Z", "L", "T"] ! Dimension names
  integer :: dp(3) ! The powers of each dimension in the key

  call encode_dim_powers("[Z3 = L T-1 ~> m s-1]", key, dp)
  call check(err, int_array_msg(dp), "0 1 -1", more='text before = is skipped')
  call collect_error(error, err)
  call encode_dim_powers("Z2 T-1 ~> m2 s-1", key, dp)
  call check(err, int_array_msg(dp), "2 0 -1", more='no leading bracket')
  call collect_error(error, err)
end subroutine test_encode_equals

!> A set of combinations that all scale differently has no overlap cost.
subroutine test_unique_set(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  character(len=8), parameter :: descs(3) = [character(len=8) :: "L", "T", "Z"] ! Descriptions of the combinations
  integer :: list(3,3) ! The powers of Z, L and T in each combination
  integer :: wts(3) ! The weight of each combination

  ! Columns are the combinations: L = (0,1,0), T = (0,0,1), Z = (1,0,0) in the order (Z, L, T).
  list = reshape([0, 1, 0,  0, 0, 1,  1, 0, 0], [3, 3])
  wts = [2, 3, 5]
  ! For scales (Z, L, T) = (1, 2, 4) the net powers are Z: 1, L: 2 and T: 4, which are all different.
  call check(err, non_unique_scales([1, 2, 4], list, descs, wts, silent=.true.), 0, more='scales 1 2 4')
  call collect_error(error, err)
  ! Zero scales for some dimensions are not rescaled, which is fine so long as the others differ.
  call check(err, non_unique_scales([0, 1, 2], list, descs, wts, silent=.true.), 0, more='scales 0 1 2')
  call collect_error(error, err)
end subroutine test_unique_set

!> Two combinations that rescale by the same total power have a cost of the product of their weights.
subroutine test_collision_pair(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  character(len=8), parameter :: descs(2) = [character(len=8) :: "L", "T"] ! Descriptions of the combinations
  integer :: list(2,2) ! The powers of L and T in each combination
  integer :: wts(2) ! The weight of each combination

  list = reshape([1, 0,  0, 1], [2, 2])
  wts = [3, 5]
  call check(err, non_unique_scales([1, 1], list, descs, wts, silent=.true.), 15, more='L and T both scale by 2^1')
  call collect_error(error, err)
  call check(err, non_unique_scales([-3, -3], list, descs, wts, silent=.true.), 15, more='L and T both scale by 2^-3')
  call collect_error(error, err)
  call check(err, non_unique_scales([1, 2], list, descs, wts, silent=.true.), 0, more='L and T by 2^1 and 2^2')
  call collect_error(error, err)

  ! The combination "L2" with scale 2^1 gives 2^2, which collides with T at scale 2^2, and the cost is symmetric.
  list = reshape([2, 0,  0, 1], [2, 2])
  call check(err, non_unique_scales([1, 2], list, descs, wts, silent=.true.), 15, more='L2 and T at 2^1 and 2^2')
  call collect_error(error, err)
  wts = [5, 3]
  call check(err, non_unique_scales([1, 2], list, descs, wts, silent=.true.), 15, more='swapped weights')
  call collect_error(error, err)
end subroutine test_collision_pair

!> Three mutually colliding combinations have a cost that is the sum over the three pairs.
subroutine test_collision_triple(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  character(len=8), parameter :: descs(3) = [character(len=8) :: "Z", "L", "T"] ! Descriptions of the combinations
  integer :: list(3,3) ! The powers of Z, L and T in each combination
  integer :: wts(3) ! The weight of each combination

  list = reshape([1, 0, 0,  0, 1, 0,  0, 0, 1], [3, 3])
  wts = [2, 3, 5]
  call check(err, non_unique_scales([1, 1, 1], list, descs, wts, silent=.true.), 2*3 + 2*5 + 3*5, &
             more='three-way collision')
  call collect_error(error, err)
  ! With T moved to another power, only the Z-L pair collides.
  call check(err, non_unique_scales([1, 1, 2], list, descs, wts, silent=.true.), 2*3, more='Z-L collision only')
  call collect_error(error, err)
end subroutine test_collision_triple

!> With fewer than two nonzero scales, the routine returns its -9999 sentinel and does not evaluate overlaps.
subroutine test_too_few_scales(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  character(len=8), parameter :: descs(2) = [character(len=8) :: "L", "T"] ! Descriptions of the combinations
  integer :: list(2,2) ! The powers of L and T in each combination
  integer :: wts(2) ! The weight of each combination

  list = reshape([1, 0,  0, 1], [2, 2])
  wts = [3, 5]
  call check(err, non_unique_scales([0, 0], list, descs, wts, silent=.true.), -9999, more='no scaling')
  call collect_error(error, err)
  call check(err, non_unique_scales([2, 0], list, descs, wts, silent=.true.), -9999, more='one scaling')
  call collect_error(error, err)
end subroutine test_too_few_scales

!> Combinations with identical powers, or that differ only in unscaled dimensions, are merged and do
!! not count as collisions.
subroutine test_merged_combinations(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  character(len=8), parameter :: descs(3) = [character(len=8) :: "A", "B", "C"] ! Descriptions of the combinations
  integer :: list(3,3) ! The powers of Z, L and T in each combination
  integer :: wts(3) ! The weight of each combination

  wts = [2, 3, 7]
  ! A and B are the same combination, and C differs from them.
  list = reshape([1, 0, 0,  1, 0, 0,  0, 1, 0], [3, 3])
  call check(err, non_unique_scales([1, 2, 0], list, descs, wts, silent=.true.), 0, more='identical combinations')
  call collect_error(error, err)
  ! A and B differ only in the unscaled dimension T (scale 0), so they merge and are not counted against
  ! each other, even though both rescale as 2^1.  C = L rescales as 2^2.
  list = reshape([1, 0, 0,  1, 0, 4,  0, 1, 0], [3, 3])
  call check(err, non_unique_scales([1, 2, 0], list, descs, wts, silent=.true.), 0, more='differ only in unscaled T')
  call collect_error(error, err)
  ! C is the same combination as A, so all three merge.
  list = reshape([1, 0, 0,  1, 0, 4,  1, 0, 0], [3, 3])
  call check(err, non_unique_scales([1, 2, 0], list, descs, wts, silent=.true.), 0, more='all three merge')
  call collect_error(error, err)
  ! With T also scaled by 2^4, combinations that differ in a scaled dimension do not merge.  Here A = Z
  ! rescales as 1, B = Z T as 1 + 4 = 5, and C = Z^5 as 5, so B and C collide with a cost of 3*7.
  list = reshape([1, 0, 0,  1, 0, 1,  5, 0, 0], [3, 3])
  call check(err, non_unique_scales([1, 2, 4], list, descs, wts, silent=.true.), 3*7, more='B and C collide at 5')
  call collect_error(error, err)
end subroutine test_merged_combinations

!> The overlap cost is limited to 99999999.
subroutine test_cost_saturation(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  character(len=8), parameter :: descs(2) = [character(len=8) :: "L", "T"] ! Descriptions of the combinations
  integer :: list(2,2) ! The powers of L and T in each combination
  integer :: wts(2) ! The weight of each combination

  list = reshape([1, 0,  0, 1], [2, 2])
  wts = [10000, 10000]
  call check(err, non_unique_scales([1, 1], list, descs, wts, silent=.true.), 99999999, more='weights 1e4 and 1e4')
  call collect_error(error, err)
  wts = [9999, 10001]
  call check(err, non_unique_scales([1, 1], list, descs, wts, silent=.true.), 99999999, more='product 99999999')
  call collect_error(error, err)
  wts = [9000, 10000]
  call check(err, non_unique_scales([1, 1], list, descs, wts, silent=.true.), 90000000, more='product 9e7')
  call collect_error(error, err)
end subroutine test_cost_saturation

!> Check the formatting of integer arrays as space-separated strings.
subroutine test_int_array_msg(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  integer :: empty(0) ! An empty array

  call check(err, trim(int_array_msg([1, -2, 30])), "1 -2 30", more='[1 -2 30]')
  call collect_error(error, err)
  call check(err, trim(int_array_msg([7])), "7", more='single element')
  call collect_error(error, err)
  call check(err, trim(int_array_msg([0, 0, 0, 0])), "0 0 0 0", more='zeros')
  call collect_error(error, err)
  call check(err, trim(int_array_msg([-2147483647, 2147483647])), "-2147483647 2147483647", more='extreme values')
  call collect_error(error, err)
  ! The result is padded to 16 characters per element.
  call check(err, len(int_array_msg([1, 2, 3])), 48, more='length of result for three elements')
  call collect_error(error, err)
  call check(err, len(int_array_msg(empty)), 0, more='length of result for no elements')
  call collect_error(error, err)
end subroutine test_int_array_msg

end module MOM_unique_scales_tests
