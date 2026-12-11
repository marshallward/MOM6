! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the MurmurHash3 implementation.
!!
!! The module implements MurmurHash3_x86_32 (Austin Appleby, https://github.com/aappleby/smhasher) for
!! inputs that are a whole number of 32-bit words.  The key is an array of int32 words, which are the
!! 4-byte blocks of the reference algorithm, so on a little-endian machine the byte string "abcd" is the
!! single word z'64636261'.  The length mixed into the hash is 4*size(key) bytes.  Reals and 64-bit
!! integers are converted to int32 words with transfer(), so a 64-bit item is two words, the low-order
!! word first.  The reference vectors below are therefore applicable only to byte strings whose length
!! is a multiple of 4, and they assume a little-endian processor.
module MOM_murmur_hash_tests

use, intrinsic :: iso_fortran_env, only : int32, int64, real32, real64
use MOM_murmur_hash, only : murmur_hash
use testdrive, only : check, error_type, new_unittest, unittest_type
use MOM_testdrive_utils, only : collect_error

implicit none ; private

public :: collect_tests

contains

!> Collect the MurmurHash3 tests.
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("empty key reference vectors", test_empty_vectors), &
    new_unittest("one word reference vectors", test_one_word_vectors), &
    new_unittest("two word reference vector", test_two_word_vector), &
    new_unittest("int64 is two little-endian words", test_i64_words), &
    new_unittest("real32 hashes its bit pattern", test_r32_bits), &
    new_unittest("real64 hashes its bit pattern", test_r64_bits), &
    new_unittest("real32 and real64 are consistent", test_r32_r64_consistency), &
    new_unittest("rank independence of arrays", test_rank_independence), &
    new_unittest("deterministic", test_determinism), &
    new_unittest("default seed is zero", test_default_seed), &
    new_unittest("seed changes the hash", test_seed_sensitivity), &
    new_unittest("any element change alters the hash", test_element_sensitivity), &
    new_unittest("hash is order sensitive", test_order_sensitivity), &
    new_unittest("hash depends on the length", test_length_sensitivity), &
    new_unittest("signed zeros hash differently", test_signed_zero), &
    new_unittest("NaN payloads are hashed as bits", test_nan_bits) ]
end subroutine collect_tests

!> Check the published MurmurHash3_x86_32 vectors for an empty input.
!!
!! Source: the SMHasher/MurmurHash3 test vectors that are widely reproduced in other implementations
!! (e.g. the Apache Commons Codec and Python mmh3 test suites): hash("", seed=0) = 0x00000000,
!! hash("", seed=1) = 0x514E28B7, hash("", seed=0xffffffff) = 0x81F16F39.  An empty key has no
!! blocks and no tail, so these exercise only the seed handling and the finalization mix.
subroutine test_empty_vectors(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  integer(int32) :: empty(0) ! A key with no words

  call check(err, murmur_hash(empty, seed=0_int32), 0_int32, more='empty key, seed 0')
  call collect_error(error, err)
  call check(err, murmur_hash(empty, seed=1_int32), int(z'514E28B7', kind=int32), more='empty key, seed 1')
  call collect_error(error, err)
  call check(err, murmur_hash(empty, seed=-1_int32), int(z'81F16F39', kind=int32), &
             more='empty key, seed 0xffffffff')
  call collect_error(error, err)
end subroutine test_empty_vectors

!> Check published MurmurHash3_x86_32 vectors for 4-byte strings, which are one word each.
!!
!! "aaaa" and "abcd" with seed 0x9747b28c, giving 0x5A97808A and 0xF0478627, are from the widely used
!! public MurmurHash3 test vectors (Peter Scott's / Wikipedia-listed Murmur3 test cases, reproduced
!! in many ports).  "test" with seed 0 is 0xBA6BD213 (also a common mmh3 vector).  The key words are
!! "aaaa" = 0x61616161, "abcd" = 0x64636261 and "test" = 0x74736574 (little-endian byte order).  The
!! four zero bytes (one word of 0) with seed 0 give 0x2362F9DE.  All of these were also confirmed with an
!! independent transcription of the reference algorithm.
subroutine test_one_word_vectors(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  integer(int32), parameter :: seed = int(z'9747B28C', kind=int32) ! The seed in the published vectors

  call check(err, murmur_hash([int(z'61616161', kind=int32)], seed=seed), int(z'5A97808A', kind=int32), &
             more='"aaaa", seed 0x9747b28c')
  call collect_error(error, err)
  call check(err, murmur_hash([int(z'64636261', kind=int32)], seed=seed), int(z'F0478627', kind=int32), &
             more='"abcd", seed 0x9747b28c')
  call collect_error(error, err)
  call check(err, murmur_hash([int(z'74736574', kind=int32)], seed=0_int32), int(z'BA6BD213', kind=int32), &
             more='"test", seed 0')
  call collect_error(error, err)
  call check(err, murmur_hash([0_int32], seed=0_int32), int(z'2362F9DE', kind=int32), &
             more='four zero bytes, seed 0')
  call collect_error(error, err)
end subroutine test_one_word_vectors

!> Check the MurmurHash3_x86_32 value of the 8-byte string "abcdefgh" with seed 0, 0x49DDCCC4.
!! This value is not a literature vector.  It was computed with an independent transcription of the
!! reference algorithm (Python), and tests the block loop for more than one block.
subroutine test_two_word_vector(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check

  call check(err, murmur_hash([int(z'64636261', kind=int32), int(z'68676665', kind=int32)]), &
             int(z'49DDCCC4', kind=int32), more='"abcdefgh", seed 0')
  call collect_error(error, err)
end subroutine test_two_word_vector

!> A 64-bit integer is hashed as two int32 words with the low-order word first.
subroutine test_i64_words(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  integer(int64) :: k(2) ! Test keys
  integer(int32) :: w(4) ! The same data as words

  ! The string "abcdefgh" is the little-endian 64-bit integer z'6867666564636261'.
  k(1) = int(z'6867666564636261', kind=int64)
  call check(err, murmur_hash(k(1:1)), int(z'49DDCCC4', kind=int32), more='int64 "abcdefgh"')
  call collect_error(error, err)

  k(2) = -5_int64
  w(1:2) = transfer(k(1), w(1:2))
  w(3:4) = transfer(k(2), w(3:4))
  call check(err, murmur_hash(k), murmur_hash(w), more='int64 pair vs four words')
  call collect_error(error, err)
  call check(err, murmur_hash(k, seed=17_int32), murmur_hash(w, seed=17_int32), &
             more='int64 pair vs four words, seed 17')
  call collect_error(error, err)
end subroutine test_i64_words

!> A 32-bit real is hashed as the integer with the same bit pattern.
subroutine test_r32_bits(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real(real32) :: x ! A test value [arbitrary]

  ! 0.0 has the bit pattern 0, so is the "four zero bytes" vector.
  x = 0.0_real32
  call check(err, murmur_hash(x), int(z'2362F9DE', kind=int32), more='real32 0.0')
  call collect_error(error, err)
  ! 1.0 is z'3F800000'; its hash was computed with an independent transcription of the reference algorithm.
  x = 1.0_real32
  call check(err, murmur_hash(x), murmur_hash([int(z'3F800000', kind=int32)]), more='real32 1.0 vs bits')
  call collect_error(error, err)
  call check(err, murmur_hash(x), int(z'E597B0D0', kind=int32), more='real32 1.0 reference value')
  call collect_error(error, err)
  call check(err, murmur_hash([1.0_real32, 2.0_real32]), &
             murmur_hash([int(z'3F800000', kind=int32), int(z'40000000', kind=int32)]), more='real32 [1,2] vs bits')
  call collect_error(error, err)
end subroutine test_r32_bits

!> A 64-bit real is hashed as two int32 words, the low-order word first.
subroutine test_r64_bits(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check

  ! 1.0_real64 is z'3FF0000000000000', so the words are 0 (low) then z'3FF00000'.  The reference value
  ! was computed with an independent transcription of the reference algorithm.
  call check(err, murmur_hash(1.0_real64), murmur_hash([0_int32, int(z'3FF00000', kind=int32)]), &
             more='real64 1.0 vs bits')
  call collect_error(error, err)
  call check(err, murmur_hash(1.0_real64), int(z'F783608F', kind=int32), more='real64 1.0 reference value')
  call collect_error(error, err)
  call check(err, murmur_hash(0.0_real64), murmur_hash([0_int32, 0_int32]), more='real64 0.0 vs two zero words')
  call collect_error(error, err)
  call check(err, murmur_hash([1.0_real64, 2.0_real64]), int(z'DC8D878B', kind=int32), &
             more='real64 [1,2] reference value')
  call collect_error(error, err)
end subroutine test_r64_bits

!> The real32 and real64 interfaces agree when they see the same 32-bit words.
subroutine test_r32_r64_consistency(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real(real64) :: x(3) ! Test values [arbitrary]
  real(real32) :: xs(6) ! The same data as 32-bit reals [arbitrary]

  x = [1.5_real64, -2.25e10_real64, 3.0e-5_real64]
  xs = transfer(x, xs)
  call check(err, murmur_hash(x), murmur_hash(xs), more='real64 array vs its real32 bit view')
  call collect_error(error, err)
  call check(err, murmur_hash(x(2)), murmur_hash(xs(3:4)), more='real64 scalar vs its real32 bit view')
  call collect_error(error, err)
  ! The same number held in the two precisions has different bits, so should hash differently.
  call check(err, murmur_hash(1.0_real32) /= murmur_hash(1.0_real64), .true., more='1.0 in real32 vs real64')
  call collect_error(error, err)
end subroutine test_r32_r64_consistency

!> Arrays of any rank hash the same as the 1d array of their elements in memory order.
subroutine test_rank_independence(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real(real32) :: a32(24) ! 1d 32-bit data [arbitrary]
  real(real64) :: a64(24) ! 1d 64-bit data [arbitrary]
  real(real64) :: a2(4,6) ! 2d 64-bit data [arbitrary]
  integer :: i ! A loop index

  do i = 1, 24
    a32(i) = real(i * i, real32) / 7.0_real32 - 3.0_real32
    a64(i) = real(i * i, real64) / 7.0_real64 - 3.0_real64
  enddo

  call check(err, murmur_hash(reshape(a32, [4, 6])), murmur_hash(a32), more='real32 2d')
  call collect_error(error, err)
  call check(err, murmur_hash(reshape(a32, [2, 3, 4])), murmur_hash(a32), more='real32 3d')
  call collect_error(error, err)
  call check(err, murmur_hash(reshape(a32, [2, 3, 2, 2])), murmur_hash(a32), more='real32 4d')
  call collect_error(error, err)
  call check(err, murmur_hash(reshape(a64, [4, 6])), murmur_hash(a64), more='real64 2d')
  call collect_error(error, err)
  call check(err, murmur_hash(reshape(a64, [2, 3, 4])), murmur_hash(a64), more='real64 3d')
  call collect_error(error, err)
  call check(err, murmur_hash(reshape(a64, [2, 3, 2, 2])), murmur_hash(a64), more='real64 4d')
  call collect_error(error, err)
  ! A non-contiguous section is hashed as its elements in column-major order.
  a2 = reshape(a64, [4, 6])
  call check(err, murmur_hash(a2(2:3, 2:5)), &
             murmur_hash([a64(6), a64(7), a64(10), a64(11), a64(14), a64(15), a64(18), a64(19)]), &
             more='real64 2d section')
  call collect_error(error, err)
end subroutine test_rank_independence

!> Repeated calls with the same data give the same hash.
subroutine test_determinism(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real(real64) :: a(5) ! Test data [arbitrary]

  a = [0.1_real64, 0.2_real64, 0.3_real64, 4.0e8_real64, -5.0e-8_real64]
  call check(err, murmur_hash(a, seed=3_int32), murmur_hash(a, seed=3_int32), more='repeat call with a seed')
  call collect_error(error, err)
  call check(err, murmur_hash(a), murmur_hash(a), more='repeat call without a seed')
  call collect_error(error, err)
end subroutine test_determinism

!> Omitting the seed is the same as a seed of zero.
subroutine test_default_seed(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real(real64) :: a(3) ! Test data [arbitrary]

  a = [0.1_real64, 0.2_real64, 0.3_real64]
  call check(err, murmur_hash(a), murmur_hash(a, seed=0_int32), more='real64 default seed')
  call collect_error(error, err)
  call check(err, murmur_hash([7_int32, 9_int32]), murmur_hash([7_int32, 9_int32], seed=0_int32), &
             more='int32 default seed')
  call collect_error(error, err)
end subroutine test_default_seed

!> Different seeds give different hashes of the same data.
subroutine test_seed_sensitivity(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  integer(int32) :: seeds(5) ! Seeds to try
  integer(int32) :: h(5) ! The hash for each seed
  integer :: i, j ! Loop indices

  seeds = [0_int32, 1_int32, 2_int32, -1_int32, int(z'9747B28C', kind=int32)]
  do i = 1, 5
    h(i) = murmur_hash([1.0_real64, 2.0_real64, 3.0_real64], seed=seeds(i))
  enddo
  do i = 2, 5 ; do j = 1, i-1
    call check(err, h(i) /= h(j), .true., more='seeds differ but hash is the same for seed indices '// &
               char(48+i)//' and '//char(48+j))
    call collect_error(error, err)
  enddo ; enddo
end subroutine test_seed_sensitivity

!> Changing a single element, whatever its position, changes the hash.
subroutine test_element_sensitivity(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real(real64) :: a(8) ! Test data [arbitrary]
  real(real64) :: b(8) ! Modified copy of a [arbitrary]
  integer :: i ! A loop index
  character(len=2) :: lbl ! A label for the modified element

  a = [(real(i, real64) * 0.125_real64, i=1,8)]
  do i = 1, 8
    b = a
    ! Change the least-significant mantissa bit of one element.
    b(i) = nearest(a(i), 1.0_real64)
    write(lbl, '(I2)') i
    call check(err, murmur_hash(b) /= murmur_hash(a), .true., more='one-ulp change of element '//lbl//' unnoticed')
    call collect_error(error, err)
  enddo
end subroutine test_element_sensitivity

!> The hash depends on the order of the elements.
subroutine test_order_sensitivity(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check

  call check(err, murmur_hash([1.0_real64, 2.0_real64]) /= murmur_hash([2.0_real64, 1.0_real64]), .true., &
             more='swapped real64 pair')
  call collect_error(error, err)
  call check(err, murmur_hash([1_int32, 2_int32, 3_int32]) /= murmur_hash([3_int32, 2_int32, 1_int32]), .true., &
             more='reversed int32 triple')
  call collect_error(error, err)
end subroutine test_order_sensitivity

!> Arrays that differ only by trailing zero words hash differently, because the length is mixed in.
subroutine test_length_sensitivity(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  integer(int32) :: empty(0) ! A key with no words

  call check(err, murmur_hash([0_int32]) /= murmur_hash(empty), .true., more='one zero word vs empty')
  call collect_error(error, err)
  call check(err, murmur_hash([0_int32, 0_int32]) /= murmur_hash([0_int32]), .true., more='two zero words vs one')
  call collect_error(error, err)
  call check(err, murmur_hash([0_int32, 0_int32, 0_int32]) /= murmur_hash([0_int32, 0_int32]), .true., &
             more='three zero words vs two')
  call collect_error(error, err)
end subroutine test_length_sensitivity

!> Reals are hashed by their bit patterns, so +0.0 and -0.0, which compare equal, hash differently.
!! This documents the behavior of the implementation, which hashes bits and not values.
subroutine test_signed_zero(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real(real32) :: z32p, z32n ! Positive and negative zero [arbitrary]
  real(real64) :: z64p, z64n ! Positive and negative zero [arbitrary]

  ! The bit patterns are constructed explicitly so that a compiler cannot fold -0.0 into 0.0.
  z32p = transfer(0_int32, z32p)
  z32n = transfer(int(z'80000000', kind=int32), z32n)
  z64p = transfer(0_int64, z64p)
  z64n = transfer(ishft(1_int64, 63), z64n)

  call check(err, murmur_hash(z32p) /= murmur_hash(z32n), .true., more='real32 +0 vs -0')
  call collect_error(error, err)
  call check(err, murmur_hash(z64p) /= murmur_hash(z64n), .true., more='real64 +0 vs -0')
  call collect_error(error, err)
  ! The reference values, from the equivalent word keys, show that it is the sign bit that is hashed.
  call check(err, murmur_hash(z32n), murmur_hash([int(z'80000000', kind=int32)]), more='real32 -0 vs sign-bit word')
  call collect_error(error, err)
  call check(err, murmur_hash(z64n), murmur_hash([0_int32, int(z'80000000', kind=int32)]), &
             more='real64 -0 vs sign-bit words')
  call collect_error(error, err)
end subroutine test_signed_zero

!> NaNs are hashed by their bit patterns, so NaNs with different payloads hash differently, and the
!! same NaN hashes the same each time.  Only quiet NaNs are used, to avoid floating point traps.
subroutine test_nan_bits(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real(real32) :: n1, n2 ! Quiet NaNs with different payloads [arbitrary]
  real(real64) :: m1, m2 ! Quiet NaNs with different payloads [arbitrary]

  n1 = transfer(int(z'7FC00000', kind=int32), n1)
  n2 = transfer(int(z'7FC00001', kind=int32), n2)
  m1 = transfer(int(z'7FF8000000000000', kind=int64), m1)
  m2 = transfer(int(z'7FF8000000000001', kind=int64), m2)

  call check(err, murmur_hash(n1) /= murmur_hash(n2), .true., more='real32 NaN payloads')
  call collect_error(error, err)
  call check(err, murmur_hash(n1), murmur_hash([int(z'7FC00000', kind=int32)]), more='real32 NaN vs bits')
  call collect_error(error, err)
  call check(err, murmur_hash(n1), murmur_hash(n1), more='real32 NaN repeat')
  call collect_error(error, err)
  call check(err, murmur_hash(m1) /= murmur_hash(m2), .true., more='real64 NaN payloads')
  call collect_error(error, err)
  call check(err, murmur_hash(m1), murmur_hash([0_int32, int(z'7FF80000', kind=int32)]), more='real64 NaN vs bits')
  call collect_error(error, err)
end subroutine test_nan_bits

end module MOM_murmur_hash_tests
