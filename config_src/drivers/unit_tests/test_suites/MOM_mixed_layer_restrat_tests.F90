! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the mixed-layer restratification parameterization.
module MOM_mixed_layer_restrat_tests

use MOM_mixed_layer_restrat, only : mu, xi, rmean2ts
use testdrive, only : error_type, new_unittest, unittest_type
use MOM_testdrive_utils, only : check_real, collect_error

implicit none ; private

public :: collect_tests

contains

!> Collect the mixed-layer restratification tests.
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("mu shape function", test_mu), &
    new_unittest("xi structure function", test_xi), &
    new_unittest("rmean2ts running mean", test_rmean2ts) ]
end subroutine collect_tests

!> Check the stream function shape function mu(z).
subroutine test_mu(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check

  call check_real(err, mu(3., 0.), 0., more="mu(3)=0", thr=0.)
  call collect_error(error, err)
  call check_real(err, mu(0., 0.), 0., more="mu(0)=0", thr=0.)
  call collect_error(error, err)
  call check_real(err, mu(-0.25, 0.), 0.7946428571428572, more="mu(-0.25)=0.7946...", thr=epsilon(1.))
  call collect_error(error, err)
  call check_real(err, mu(-0.5, 0.), 1., more="mu(-0.5)=1", thr=0.)
  call collect_error(error, err)
  call check_real(err, mu(-0.75, 0.), 0.7946428571428572, more="mu(-0.75)=0.7946...", thr=epsilon(1.))
  call collect_error(error, err)
  call check_real(err, mu(-1., 0.), 0., more="mu(-1)=0", thr=0.)
  call collect_error(error, err)
  call check_real(err, mu(-3., 0.), 0., more="mu(-3)=0", thr=0.)
  call collect_error(error, err)
  call check_real(err, mu(-0.5, 0.5), 1., more="mu(-0.5,0.5)=1", thr=0.)
  call collect_error(error, err)
  call check_real(err, mu(-1., 0.5), 0.25, more="mu(-1,0.5)=0.25", thr=0.)
  call collect_error(error, err)
  call check_real(err, mu(-1.5, 0.5), 0., more="mu(-1.5,0.5)=0", thr=0.)
  call collect_error(error, err)
end subroutine test_mu

!> Check the Zhang et al. (2023) structure function xi(z).
subroutine test_xi(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check

  call check_real(err, xi(0., .false.), 0., more="xi(0)=0", thr=0.)
  call collect_error(error, err)
  call check_real(err, xi(-0.75, .false.), 1., more="xi(-0.75)=1", thr=4.*epsilon(1.))
  call collect_error(error, err)
  call check_real(err, xi(-3., .false.), 0., more="xi(-3)=0", thr=0.)
  call collect_error(error, err)
  call check_real(err, xi(-0.75, .true.), 0., more="xi(-0.75,reach_bottom)=0", thr=0.)
  call collect_error(error, err)
end subroutine test_xi

!> Check the two time-scale running mean function.
subroutine test_rmean2ts(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check

  call check_real(err, rmean2ts(3., 2., 0., 0., 3.), 3., more="rmean2ts(3,2,0,0,3)=3", thr=0.)
  call collect_error(error, err)
  call check_real(err, rmean2ts(1., 2., 0., 0., 3.), 1., more="rmean2ts(1,2,0,0,3)=1", thr=0.)
  call collect_error(error, err)
  call check_real(err, rmean2ts(4., 0., 3., 0., 1.), 1., more="rmean2ts(4,0,3,0,1)=1", thr=0.)
  call collect_error(error, err)
  call check_real(err, rmean2ts(0., 4., 0., 3., 1.), 3., more="rmean2ts(0,4,0,3,1)=3", thr=0.)
  call collect_error(error, err)
end subroutine test_rmean2ts

end module MOM_mixed_layer_restrat_tests
