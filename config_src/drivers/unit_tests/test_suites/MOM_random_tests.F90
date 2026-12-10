! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the gridded pseudo-random number generator.
module MOM_random_tests

use MOM_hor_index, only : hor_index_type
use MOM_random, only : PRNG, random_0d_constructor, random_01, random_norm
use MOM_random, only : random_2d_constructor, random_2d_01, random_2d_norm
use MOM_random, only : seed_from_index, seed_from_time
use MOM_time_manager, only : time_type, set_date, set_calendar_type, JULIAN
use testdrive, only : check, error_type, new_unittest, unittest_type
use MOM_testdrive_utils, only : check_real, collect_error

implicit none ; private

public :: collect_tests

contains

!> Collect the pseudo-random number generator tests.
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("time based seeds", test_time_seeds), &
    new_unittest("prng reproducibility", test_prng_sequence), &
    new_unittest("index based seeds", test_index_seeds), &
    new_unittest("statistical distributions", test_statistics) ]
end subroutine collect_tests

!> Check the seeds that are derived from the model time.
subroutine test_time_seeds(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(time_type) :: Time ! Model time

  call set_calendar_type(JULIAN)
  Time = set_date(1903, 11, 21, 13, 47, 29)
  call check(err, seed_from_time(Time), 212584341, more="time seed 1903/11/21 13:47:29")
  call collect_error(error, err)
  Time = set_date(1903, 11, 22, 13, 47, 29)
  call check(err, seed_from_time(Time), 212584342, more="time seed 1903/11/22 13:47:29")
  call collect_error(error, err)
  Time = set_date(1903, 11, 21, 13, 47, 30)
  call check(err, seed_from_time(Time), 212596634, more="time seed 1903/11/21 13:47:30")
  call collect_error(error, err)
end subroutine test_time_seeds

!> Check the values and reproducibility of the scalar generator.
subroutine test_prng_sequence(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(PRNG) :: test_rng ! Generator
  type(time_type) :: Time ! Model time
  real :: r1, r2 ! Some random numbers [nondim]

  call set_calendar_type(JULIAN)
  Time = set_date(1903, 11, 21, 13, 47, 30)

  ! Generate a random number, r1
  call random_0d_constructor(test_rng, Time, 1)
  r1 = random_01(test_rng)
  call check_real(err, r1, 4.75310122e-2, more="first call", thr=1.e-9)
  call collect_error(error, err)

  ! Check that we get a different number, r2, on a second call
  r2 = random_01(test_rng)
  call check_real(err, r2, 2.71289742e-1, more="consecutive test", thr=1.e-9)
  call collect_error(error, err)

  ! Check that we can reproduce r1 by resetting the seed
  call random_0d_constructor(test_rng, Time, 1)
  r2 = random_01(test_rng)
  call check_real(err, r2, r1, more="reproduce test", thr=0.)
  call collect_error(error, err)

  ! Check that we get a different number, r2, with a different seed but same date
  call random_0d_constructor(test_rng, Time, 2)
  r2 = random_01(test_rng)
  call check_real(err, r2, 7.15508473e-1, more="different seed test", thr=1.e-9)
  call collect_error(error, err)

  ! Check that we get a different number, r2, for a different date but same seed
  Time = set_date(1903, 11, 21, 13, 0, 29)
  call random_0d_constructor(test_rng, Time, 1)
  r2 = random_01(test_rng)
  call check_real(err, r2, 9.56667163e-1, more="different date test", thr=1.e-9)
  call collect_error(error, err)
end subroutine test_prng_sequence

!> Check the seeds that are derived from the grid indices, including in the halos.
subroutine test_index_seeds(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(hor_index_type) :: HI ! A fake horizontal index type for a decomposed domain
  integer, parameter :: ni = 6 ! The number of columns in the fake domain
  integer, parameter :: nj = 9 ! The number of rows in the fake domain
  integer :: i, j ! Seeds

  call fake_hor_index(HI, ni, nj)

  i = seed_from_index(HI, 1, 1)
  call check(err, i, 1, more="seed from index (1,1)")
  call collect_error(error, err)
  j = seed_from_index(HI, ni+1, 1)
  call check(err, j, i, more="seed from index (n+1,1)")
  call collect_error(error, err)
  i = seed_from_index(HI, ni, 1)
  call check(err, i, 6, more="seed from index (n,1)")
  call collect_error(error, err)
  j = seed_from_index(HI, 0, 1)
  call check(err, j, i, more="seed from index (0,1)")
  call collect_error(error, err)
  i = seed_from_index(HI, 1, nj)
  call check(err, i, 49, more="seed from index (1,n)")
  call collect_error(error, err)
  j = seed_from_index(HI, ni, nj+1)
  call check(err, j, i, more="seed from index (n,n+1)")
  call collect_error(error, err)
  i = seed_from_index(HI, ni, nj)
  call check(err, i, 54, more="seed from index (n,n)")
  call collect_error(error, err)
  j = seed_from_index(HI, 1, nj+1)
  call check(err, j, i, more="seed from index (1,n+1)")
  call collect_error(error, err)
end subroutine test_index_seeds

!> Check the statistics of large samples from the scalar and 2d uniform and normal generators.
!!
!! These are statistical rather than exact tests, and so could fail for different sample sizes
!! or seeds but happen to pass here.  They continue the random sequence from one generator in
!! sequence, so they must be kept together and in this order.
subroutine test_statistics(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(PRNG) :: test_rng ! Generator
  type(time_type) :: Time ! Model time
  real :: r1, r2, r3 ! Some random numbers and re-used work variables [nondim]
  real :: mean, var, ar1, std ! Some statistics [nondim]
  integer, parameter :: n_samples = 800 ! The number of samples from the scalar generators
  integer, parameter :: ni = 6 ! The number of columns in the fake domain
  integer, parameter :: nj = 9 ! The number of rows in the fake domain
  integer :: i ! A loop index
  type(hor_index_type) :: HI ! A fake horizontal index type for a decomposed domain
  real, allocatable :: r2d(:,:) ! Random numbers [nondim]

  call set_calendar_type(JULIAN)
  call fake_hor_index(HI, ni, nj)

  ! Initialize the generator in the same way as in the last test of the scalar generator
  Time = set_date(1903, 11, 21, 13, 0, 29)
  call random_0d_constructor(test_rng, Time, 1)
  r2 = random_01(test_rng)

  ! Check statistics of large samples for uniform generator
  mean = 0. ; var = 0. ; ar1 = 0. ; r2 = 0.
  do i = 1, n_samples
    r1 = random_01(test_rng) - 0.5
    mean = mean + r1
    var = var + r1**2
    ar1 = ar1 + r1*r2
    r2 = r1 ! Keep copy of last value
  enddo
  mean = mean / real(n_samples) ! Expected mean is 0
  var = var / real(n_samples) ! Expected variance is 1/12
  ar1 = ar1 / real(n_samples-1) ! Autocovariance
  std = sqrt(var) ! Expected std is sqrt(1/12)
  r2 = mean*sqrt(real(12*n_samples)) ! Normalized error in mean
  r3 = std*sqrt(12.) ! Normalized standard deviation
  r1 = ( ar1 * sqrt(real(n_samples-1)) ) / var
  call check_real(err, r2, 0., more="n>>1, mean within 2 sigma [uniform]", thr=2.)
  call collect_error(error, err)
  call check_real(err, r3, 1., more="n>>1, std ~ 1/sqrt(12) [uniform]", thr=1./sqrt(real(n_samples)))
  call collect_error(error, err)
  call check_real(err, r1, 0., more="n>>1, AR1 < std/sqrt(n) [uniform]", thr=2.)
  call collect_error(error, err)

  ! Check statistics of large samples for normal generator
  mean = 0. ; var = 0. ; ar1 = 0. ; r2 = 0.
  do i = 1, n_samples
    r1 = random_norm(test_rng)
    mean = mean + r1
    var = var + r1**2
    ar1 = ar1 + r1*r2
    r2 = r1 ! Keep copy of last value for AR calculation
  enddo
  mean = mean / real(n_samples)
  var = var / real(n_samples)
  ar1 = ar1 / real(n_samples)
  std = sqrt(var)
  r2 = mean*sqrt(real(n_samples)) ! Normalized error in mean
  r3 = std ! Normalized standard deviation
  r1 = ( ar1 * sqrt(real(n_samples-1)) ) / var
  call check_real(err, r2, 0., more="n>>1, mean within 2 sigma [norm]", thr=2.)
  call collect_error(error, err)
  call check_real(err, r3, 1., more="n>>1, std ~ 1 [norm]", thr=1./sqrt(real(n_samples)))
  call collect_error(error, err)
  call check_real(err, r1, 0., more="n>>1, AR1 < std/sqrt(n) [norm]", thr=2.)
  call collect_error(error, err)

  ! Check 2d random number generator 0..1
  allocate( r2d(HI%isd:HI%ied,HI%jsd:HI%jed) )
  call random_2d_constructor(test_rng, HI, Time, 123)
  r2d(:,:) = -999. ! Use -999. to detect unset values
  call random_2d_01(test_rng, HI, r2d)
  call check(err, .not.any(abs(r2d(:,:)+999.)<=0.), more="2d all values set")
  call collect_error(error, err)
  r1 = minval(r2d)
  r2 = maxval(r2d)
  call check(err, r1>=0., more="2d all set")
  call collect_error(error, err)
  call check(err, r2<=1., more="2d all valid")
  call collect_error(error, err)
  mean = sum( r2d(1:ni,1:nj) - 0.5 )/real(ni*nj)
  var = sum( (r2d(1:ni,1:nj) - 0.5 - mean)**2 )/real(ni*nj)
  std = sqrt(var)
  r2 = mean*sqrt(real(12*ni*nj)) ! Normalized error in mean
  r3 = std*sqrt(12.) ! Normalized standard deviation
  call check_real(err, r2, 0., more="2d, mean within 2 sigma [uniform]", thr=2.)
  call collect_error(error, err)
  call check_real(err, r3, 1., more="2d, std ~ 1/sqrt(12) [uniform]", thr=1./sqrt(real(ni*nj)))
  call collect_error(error, err)

  ! Check 2d normal random number generator
  call random_2d_norm(test_rng, HI, r2d)
  mean = sum( r2d(1:ni,1:nj) )/real(ni*nj)
  var = sum( r2d(1:ni,1:nj)**2 )/real(ni*nj)
  std = sqrt(var)
  r2 = mean*sqrt(real(ni*nj)) ! Normalized error in mean
  r3 = std ! Normalized standard deviation
  call check_real(err, r2, 0., more="2d, mean within 2 sigma [norm]", thr=2.)
  call collect_error(error, err)
  call check_real(err, r3, 1., more="2d, std ~ 1/sqrt(12) [norm]", thr=1./sqrt(real(ni*nj)))
  call collect_error(error, err)

  deallocate(r2d)
end subroutine test_statistics

!> Fake being on a decomposed domain with a one-point halo, so that seeds depend only on global indices.
subroutine fake_hor_index(HI, ni, nj)
  type(hor_index_type), intent(out) :: HI !< The fake horizontal index type
  integer,              intent(in)  :: ni !< The number of columns in the global domain
  integer,              intent(in)  :: nj !< The number of rows in the global domain

  HI%isd = 0
  HI%ied = ni+1
  HI%jsd = 0
  HI%jed = nj+1
  HI%niglobal = ni
  HI%njglobal = nj
  HI%idg_offset = 0
  HI%jdg_offset = 0
end subroutine fake_hor_index

end module MOM_random_tests
