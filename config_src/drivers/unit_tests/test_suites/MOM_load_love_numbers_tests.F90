! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the stored load Love numbers.
module MOM_load_love_numbers_tests

use MOM_load_love_numbers, only : get_love_numbers, lmax, h_CM, l_CM, k_CM
use testdrive, only : check, error_type, new_unittest, skip_test, unittest_type
use MOM_testdrive_utils, only : check_real, check_real_array, collect_error

use, intrinsic :: iso_fortran_env, only : int64

implicit none ; private

public :: collect_tests

contains

!> Collect the load Love number tests.
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("stored table checksums", test_checksums), &
    new_unittest("get_love_numbers returns stored values", test_stored_values), &
    new_unittest("degree 1 numbers in the CF frame", test_degree_1) ]
end subroutine collect_tests

!> Check the stored Love numbers for all degrees bitwise against reference checksums.
subroutine test_checksums(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  ! Reference checksums of the bit patterns of the stored Love numbers in the CM frame
  integer(kind=int64), parameter :: h_chksum = 8923640887951479_int64
  integer(kind=int64), parameter :: l_chksum = 4497336149065008_int64
  integer(kind=int64), parameter :: k_chksum = 8913297571643176_int64

  ! The checksums are of 8-byte bit patterns, so skip the test otherwise.
  if (storage_size(h_CM) /= 64) then
    call skip_test(error, "The checksums assume 8-byte reals.")
    return
  endif

  call check(err, chksum(h_CM) == h_chksum, "h_CM checksum "//i8_string(chksum(h_CM))// &
             ", reference "//i8_string(h_chksum))
  call collect_error(error, err)
  call check(err, chksum(l_CM) == l_chksum, "l_CM checksum "//i8_string(chksum(l_CM))// &
             ", reference "//i8_string(l_chksum))
  call collect_error(error, err)
  call check(err, chksum(k_CM) == k_chksum, "k_CM checksum "//i8_string(chksum(k_CM))// &
             ", reference "//i8_string(k_chksum))
  call collect_error(error, err)
end subroutine test_checksums

!> Check that get_love_numbers returns the stored values exactly for all degrees but 1.
subroutine test_stored_values(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real, dimension(0:lmax) :: h_love, l_love, k_love ! Load Love numbers in the CF frame [nondim]

  call get_love_numbers(lmax, h_love, l_love, k_love)

  call check_real_array(err, h_love(0:0), h_CM(0:0), more="h_love at degree 0", thr=0.)
  call collect_error(error, err)
  call check_real_array(err, h_love(2:), h_CM(2:), more="h_love at degrees 2 and above", thr=0.)
  call collect_error(error, err)
  call check_real_array(err, l_love(0:0), l_CM(0:0), more="l_love at degree 0", thr=0.)
  call collect_error(error, err)
  call check_real_array(err, l_love(2:), l_CM(2:), more="l_love at degrees 2 and above", thr=0.)
  call collect_error(error, err)
  call check_real_array(err, k_love(0:0), k_CM(0:0), more="k_love at degree 0", thr=0.)
  call collect_error(error, err)
  call check_real_array(err, k_love(2:), k_CM(2:), more="k_love at degrees 2 and above", thr=0.)
  call collect_error(error, err)
end subroutine test_stored_values

!> Check the degree 1 numbers converted to the CF frame within a round-off tolerance.
subroutine test_degree_1(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real, dimension(0:lmax) :: h_love, l_love, k_love ! Load Love numbers in the CF frame [nondim]
  ! Reference degree 1 Love numbers in the CF frame [nondim]
  real, parameter :: h1_ref = -0.25986397620000001, l1_ref = 0.12993198810000001, k1_ref = 0.026013781799999913
  real :: tol ! Tolerance for the degree 1 Love numbers, which depend on compiler arithmetic [nondim]

  call get_love_numbers(lmax, h_love, l_love, k_love)

  tol = 4.0 * epsilon(tol)
  call check_real(err, h_love(1), h1_ref, more="h_love(1)", thr=tol)
  call collect_error(error, err)
  call check_real(err, l_love(1), l1_ref, more="l_love(1)", thr=tol)
  call collect_error(error, err)
  call check_real(err, k_love(1), k1_ref, more="k_love(1)", thr=tol)
  call collect_error(error, err)
end subroutine test_degree_1

!> Returns the checksum of the bit patterns of an array of Love numbers.
integer(kind=int64) function chksum(love)
  real, dimension(0:lmax), intent(in) :: love !< Love numbers for degrees 0 to lmax [nondim]
  ! Local variables
  integer(kind=int64) :: bits ! The bit pattern of a Love number
  integer :: n ! A degree

  chksum = 0
  do n=0,lmax
    bits = transfer(love(n), bits)
    chksum = chksum + int(n+1, kind=int64) * (ibits(bits, 0, 32) + 2_int64 * ibits(bits, 32, 32))
  enddo
end function chksum

!> Returns the decimal representation of a 64-bit integer.
function i8_string(val) result(str)
  integer(kind=int64), intent(in) :: val !< The integer to convert
  character(len=:), allocatable :: str   !< The decimal representation of val
  character(len=24) :: buf ! A buffer for the formatted integer

  write(buf, '(i0)') val
  str = trim(buf)
end function i8_string

end module MOM_load_love_numbers_tests
