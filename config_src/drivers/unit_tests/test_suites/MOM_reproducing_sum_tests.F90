! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the reproducing sums in MOM_coms.
!!
!! The tests share a distributed domain, which is set up (along with FMS and MPI) by
!! reproducing_sum_tests_init() and torn down by reproducing_sum_tests_end(), both of which must be
!! called by the driver program, before and after the tests are run respectively.
module MOM_reproducing_sum_tests

use MOM_coms, only : PE_here, root_PE, num_PEs, reproducing_sum, sum_across_PEs
use MOM_domains, only : MOM_domain_type, create_MOM_domain, MOM_infra_init, MOM_infra_end
use MOM_domains, only : MOM_define_layout
use MOM_error_handler, only : MOM_set_verbosity
use MOM_hor_index, only : hor_index_type, hor_index_init
use testdrive, only : check, error_type, new_unittest, unittest_type, to_string
use MOM_testdrive_utils, only : check_real

implicit none ; private

public :: collect_tests, reproducing_sum_tests_init, reproducing_sum_tests_end

integer, parameter :: n_global(2) = (/200, 300/) !< Global i-, j- dimensions of domain (h-points)
integer, parameter :: n_repeat = 100 !< Number of times to repeat the reordering and summing

type(MOM_domain_type), pointer :: Domain => NULL() !< Ocean model domain shared by the tests
type(hor_index_type) :: HI !< A hor_index_type for array extents, shared by the tests

contains

!> Collect the reproducing sum tests.
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("round off error estimate", test_error_estimate), &
    new_unittest("standard vs reproducing sum", test_standard_vs_reproducing), &
    new_unittest("fast vs reproducing sum", test_fast_vs_reproducing), &
    new_unittest("exact sum of integers", test_exact_integer_sum), &
    new_unittest("reordered integers", test_reordered_integers), &
    new_unittest("reordered random numbers", test_reordered_random) ]
end subroutine collect_tests

!> Initialize FMS and MPI and create the domain used by the tests.
subroutine reproducing_sum_tests_init()
  integer :: io_unit ! i/o unit for creating input.nml (sigh)
  integer :: layout(2) ! PE count in i-, j- directions

  ! FMS requires the file "input.nml" to exist ...
  open(newunit=io_unit, file="input.nml", status="replace", action="write")
  close(io_unit) ! ... but an empty input.nml is sufficient

  call MOM_infra_init()
  call MOM_set_verbosity(2)

  ! Setup distributed domain
  call MOM_define_layout(n_global, num_PEs(), layout)
  call create_MOM_domain(Domain, n_global, (/2,2/), (/.false.,.false./), .false., layout)
  call hor_index_init(Domain, HI)
end subroutine reproducing_sum_tests_init

!> Remove the "input.nml" file created to boot FMS and shut down the infrastructure.
subroutine reproducing_sum_tests_end()
  integer :: io_unit ! i/o unit for deleting input.nml

  if (PE_here() == root_PE()) then ! Can only delete the file once (i.e. on root PE)
    open(newunit=io_unit, file="input.nml", status="replace", action="write")
    close(io_unit, status="delete") ! we could leave this in place but that would be untidy
  endif

  call MOM_infra_end()
end subroutine reproducing_sum_tests_end

!> Check that the estimate of the likely round off error does not exceed the bound on the error.
subroutine test_error_estimate(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: tot_std ! Sum via standard summation [A]
  real :: error_bound ! Maximum possible accumulated round off error [A]
  real :: likely_error ! Likely round off error from a random walk of round off errors [A]

  call spatial_sum_errors(tot_std, error_bound, likely_error)
  call check(error, likely_error <= error_bound, .true., &
             more="likely error "//to_string(likely_error)//" exceeds error bound "//to_string(error_bound))
end subroutine test_error_estimate

!> Check that the standard and reproducing sums differ only by round off, if at all.
subroutine test_standard_vs_reproducing(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real, allocatable :: array(:,:) ! An array with values to sum over [A]
  real :: tot_std, tot_R ! Sums via different methods [A]
  real :: error_bound ! Maximum possible accumulated round off error [A]
  real :: likely_error ! Likely round off error from a random walk of round off errors [A]

  call spatial_sum_errors(tot_std, error_bound, likely_error, array)
  tot_std = reproducing_sum(array, HI%isc, HI%iec, HI%jsc, HI%jec, reproducing=.false.)
  tot_R = reproducing_sum(array, HI%isc, HI%iec, HI%jsc, HI%jec)
  call check_real(error, tot_std, tot_R, thr=likely_error, &
                  more="standard sum "//to_string(tot_std)//" vs reproducing sum "//to_string(tot_R)// &
                       ", difference "//to_string(tot_std - tot_R)//", relative "// &
                       to_string((tot_std - tot_R) / tot_R))
end subroutine test_standard_vs_reproducing

!> Check that the fast and checked reproducing sums are identical, unless too many values are summed.
subroutine test_fast_vs_reproducing(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real, allocatable :: array(:,:) ! An array with values to sum over [A]
  real :: tot_std, tot_R, tot_fastR ! Sums via different methods [A]
  real :: error_bound, likely_error ! Round off error estimates, unused here [A]

  call spatial_sum_errors(tot_std, error_bound, likely_error, array)
  tot_R = reproducing_sum(array, HI%isc, HI%iec, HI%jsc, HI%jec)
  tot_fastR = reproducing_sum(array, HI%isc, HI%iec, HI%jsc, HI%jec, overflow_check=.false.)
  call check_real(error, tot_fastR, tot_R, thr=0.0, &
                  more="fast reproducing sum "//to_string(tot_fastR)//" vs reproducing sum "//to_string(tot_R)// &
                       ", difference "//to_string(tot_fastR - tot_R)//", relative "// &
                       to_string((tot_fastR - tot_R) / tot_R))
end subroutine test_fast_vs_reproducing

!> Check that the reproducing sum gives the exact answer for the values 1, 2, ..., N.
subroutine test_exact_integer_sum(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real, allocatable :: array(:,:) ! An array with values to sum over [A]
  real :: tot_R ! The reproducing sum [A]
  real :: tot_exact ! The analytic sum [A]
  integer :: N ! The total number of points

  allocate( array(HI%isd:HI%ied,HI%jsd:HI%jed), source=0. )
  call fill_with_integers(array)
  N = n_global(1) * n_global(2)
  tot_exact = 0.5 * real(N) * real(N + 1)
  tot_R = reproducing_sum(array, HI%isc, HI%iec, HI%jsc, HI%jec)
  call check_real(error, tot_R, tot_exact, thr=0.0, &
                  more="sum_k=1^N k = "//to_string(tot_R)//" but N(N+1)/2 = "//to_string(tot_exact))
end subroutine test_exact_integer_sum

!> Check that the sum of the values 1, 2, ..., N is unchanged by repeated random reordering.
subroutine test_reordered_integers(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real, allocatable :: array(:,:) ! An array with values to sum over [A]
  real :: tot_R ! The reproducing sum [A]
  real :: tot_exact ! The analytic sum [A]
  real :: max_diff ! The largest difference from the analytic sum over all reorderings [A]
  integer :: N ! The total number of points
  integer :: n_rep ! Loop counter

  allocate( array(HI%isd:HI%ied,HI%jsd:HI%jed), source=0. )
  call fill_with_integers(array)
  N = n_global(1) * n_global(2)
  tot_exact = 0.5 * real(N) * real(N + 1)
  max_diff = 0.
  do n_rep = 1, n_repeat
    call randomly_swap_elements(array)
    tot_R = reproducing_sum(array, HI%isc, HI%iec, HI%jsc, HI%jec)
    max_diff = max(max_diff, abs(tot_R - tot_exact))
  enddo
  call check_real(error, max_diff, 0.0, thr=0.0, &
                  more="reordering changed sum by up to "//to_string(max_diff)//" from "//to_string(tot_exact)// &
                       " in "//to_string(n_repeat)//" reorderings")
end subroutine test_reordered_integers

!> Check that the sum of random numbers is unchanged by repeated random reordering.
subroutine test_reordered_random(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real, allocatable :: array(:,:) ! An array with values to sum over [A]
  real :: tot_R ! The reproducing sum [A]
  real :: tot_ref ! The reproducing sum before any reordering, used as the true value [A]
  real :: max_diff ! The largest difference from the reference sum over all reorderings [A]
  integer :: n_rep ! Loop counter

  allocate( array(HI%isd:HI%ied,HI%jsd:HI%jed), source=0. )
  call random_number( array ) ! This will also fill the halos but they will be ignored
  tot_ref = reproducing_sum(array, HI%isc, HI%iec, HI%jsc, HI%jec)
  max_diff = 0.
  do n_rep = 1, n_repeat
    call randomly_swap_elements(array)
    tot_R = reproducing_sum(array, HI%isc, HI%iec, HI%jsc, HI%jec)
    max_diff = max(max_diff, abs(tot_R - tot_ref))
  enddo
  call check_real(error, max_diff, 0.0, thr=0.0, &
                  more="reordering changed sum by up to "//to_string(max_diff)//" from "//to_string(tot_ref)// &
                       " in "//to_string(n_repeat)//" reorderings")
end subroutine test_reordered_random

!> Generate spatial data and estimate the round off errors in its standard sum.
subroutine spatial_sum_errors(tot_std, error_bound, likely_error, array)
  real, intent(out) :: tot_std !< The standard sum over all PEs [A]
  real, intent(out) :: error_bound !< Maximum possible accumulated round off error [A]
  real, intent(out) :: likely_error !< Likely error from a random walk of round off errors [A]
  real, allocatable, optional, intent(out) :: array(:,:) !< The values that were summed [A]
  ! Local variables
  real, allocatable :: a(:,:) ! An array with values to sum over [A]
  integer :: i, j ! Spatial indices

  allocate( a(HI%isd:HI%ied,HI%jsd:HI%jed), source=0. )
  call generate_array_of_values(a)

  ! This estimates the maximum possible accumulated round off error, and likely error
  ! from a random walk of round off errors
  error_bound = 0.
  tot_std = 0.
  do j = HI%jsc, HI%jec ; do i = HI%isc, HI%iec
    ! Actual round off error for adding tot_std + a(i,j)
    error_bound = error_bound + max( abs(tot_std), abs(a(i,j)) ) * epsilon(error_bound)
    tot_std = tot_std + a(i,j)
  enddo ; enddo
  call sum_across_PEs( error_bound )
  call sum_across_PEs( tot_std )
  likely_error = tot_std * epsilon(tot_std) * sqrt( real( n_global(1) * n_global(2) ) )

  if (present(array)) call move_alloc(a, array)
end subroutine spatial_sum_errors

!> Fill an array with the values 1, 2, ..., Ni*Nj, numbered by global position
subroutine fill_with_integers(array)
  real, intent(inout) :: array(HI%isd:HI%ied,HI%jsd:HI%jed) !< Array of values [A]
  ! Local variables
  integer :: i, j, ig, jg ! Spatial indices

  do j = HI%jsc, HI%jec ; do i = HI%isc, HI%iec
    jg = j + HI%jdg_offset - 1 ! 0 .. Nj-1
    ig = i + HI%idg_offset - 1 ! 0 .. Ni-1
    array(i,j) = 1 + ig + n_global(1) * jg
  enddo ; enddo
end subroutine fill_with_integers

!> Randomly swap elements within the computational domain of an array
subroutine randomly_swap_elements(array)
  real, intent(inout) :: array(HI%isd:HI%ied,HI%jsd:HI%jed) !< Array of values to play with [A]
  ! Local variables
  integer :: n_swaps ! Number of swaps to perform
  integer :: i0, j0, i1, j1, iter ! Indices and counter
  real :: r(4) ! Random numbers [nondim]
  real :: v ! Value being swapped [A]

  n_swaps = ( HI%iec - HI%isc ) * ( HI%jec - HI%jsc )
  do iter = 1, n_swaps
    do
      call random_number( r ) ! Random numbers 0..1
      i0 = HI%isc + int( r(1) * real( HI%iec - HI%isc ) )
      j0 = HI%jsc + int( r(2) * real( HI%jec - HI%jsc ) )
      i1 = HI%isc + int( r(3) * real( HI%iec - HI%isc ) )
      j1 = HI%jsc + int( r(4) * real( HI%jec - HI%jsc ) )
      if (i0 /= i1 .and. j0 /= j1) exit ! Repeat dice roll if points are the same
    enddo
    v = array(i0,j0)
    array(i0,j0) = array(i1,j1)
    array(i1,j1) = v
  enddo
end subroutine randomly_swap_elements

!> Generate some "spatial" data, reminiscent of benchmark topography
subroutine generate_array_of_values(D)
  real, intent(out) :: D(HI%isd:HI%ied,HI%jsd:HI%jed) !< Ocean bottom depth [m]
  ! Local variables
  real :: PI ! 3.1415926... calculated as 4*atan(1) [nondim]
  real :: x ! A fractional position in the x-direction [nondim]
  real :: y ! A fractional position in the y-direction [nondim]
  integer :: i, j ! Loop indices

  PI = 4.0*atan(1.0)

  !  Calculate the depth of the bottom.
  do concurrent( j=HI%jsc:HI%jec, i=HI%isc:HI%iec )
    x = real( i + HI%idg_offset ) / real( n_global(1) )
    y = real( j + HI%idg_offset ) / real( n_global(2) )
    D(i,j) = -3000.0  * ( y*(1.0 + 0.6*cos(4.0*PI*x)) &
                          + 0.75*exp(-6.0*y) &
                          + 0.05*cos(10.0*PI*x) - 0.7 )
    if (D(i,j) > 3000.0) D(i,j) = 3000.0
    if (D(i,j) < 1.) D(i,j) = 0.
  enddo

end subroutine generate_array_of_values

end module MOM_reproducing_sum_tests
