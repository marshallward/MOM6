! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the registration and initialization of the streaming band-pass filters in MOM_streaming_filter,
!! with the fixture.
!!
!! The filters are registered on the shared grid of the fixture and their parameters are read from a parameter
!! file, with the restart registry that the registration requires.  The control structure is compared in MKS
!! units, so that running the suite with dimensional rescaling tests that the frequencies are rescaled as
!! documented, and the first step of a filter that was set up this way is compared with the recurrence of
!! the filter that is written by hand in MOM_streaming_filter_tests.
module MOM_streaming_filter_init_tests

use MOM_restart, only : MOM_restart_CS, restart_init, restart_end, set_initialized
use MOM_streaming_filter, only : Filt_register, Filt_init, Filt_accum, Filter_CS
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, check_real_array, check_int_array
use MOM_time_manager, only : set_time
use MOM_tidal_forcing, only : tidal_frequency
use testdrive, only : error_type, new_unittest, unittest_type, to_string

implicit none ; private

public :: collect_tests, collect_lookup_tests

contains

!> Collect the tests that do not depend on the way the frequencies of tidal constituents are looked up.
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("registration on each grid", test_register), &
    new_unittest("filter parameters are read and rescaled", test_params), &
    new_unittest("first step of an initialized filter", test_first_step), &
    new_unittest("filters with state from a restart keep it", test_restarted_state) ]
end subroutine collect_tests

!> Collect the test of the frequencies of the filters that are looked up from the names of the tidal constituents.
!! These are in s-1 and are not converted to the internal units of time, so the test can only be used
!! without dimensional rescaling.
subroutine collect_lookup_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("filter frequencies that are looked up", test_lookup) ]
end subroutine collect_lookup_tests

!> Registration of nf filters on the grid location 'h', 'u' or 'v' sets the bounds of the arrays to the bounds
!! of the data domain at that location, which is one larger at the lower side of velocity points on the
!! symmetric grid of the fixture, and the arrays start at zero.
subroutine test_register(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(MOM_restart_CS), pointer :: restart_CS ! The restart registry
  type(Filter_CS) :: CS ! The control structure of the filters
  character(len=1) :: grids(3) ! The grid locations
  integer :: expected(4, 3) ! The expected bounds is, ie, js, je of each grid
  integer :: n

  call test_fixture_init(fx, "filter_register")
  nullify(restart_CS)
  call restart_init(fx%PF, restart_CS, restart_root="filter_register")
  grids = ["h", "u", "v"]
  expected(:,1) = [fx%G%isd, fx%G%ied, fx%G%jsd, fx%G%jed]
  expected(:,2) = [fx%G%IsdB, fx%G%IedB, fx%G%jsd, fx%G%jed]
  expected(:,3) = [fx%G%isd, fx%G%ied, fx%G%JsdB, fx%G%JedB]
  do n=1,3
    call Filt_register(2, "var"//grids(n), grids(n), fx%G%HI, CS, restart_CS)
    call check(error, CS%nf, 2, more="number of filters on grid "//grids(n))
    call check(error, trim(CS%key), "var"//grids(n), more="key on grid "//grids(n))
    call check_int_array(error, [CS%is, CS%ie, CS%js, CS%je], expected(:,n), more="bounds on grid "//grids(n))
    call check_int_array(error, [size(CS%s1,1), size(CS%s1,2), size(CS%s1,3)], &
                         [expected(2,n)-expected(1,n)+1, expected(4,n)-expected(3,n)+1, 2], &
                         more="size of the dummy variable on grid "//grids(n))
    call check_int_array(error, [lbound(CS%u1,1), lbound(CS%u1,2), ubound(CS%u1,1), ubound(CS%u1,2)], &
                         [expected(1,n), expected(3,n), expected(2,n), expected(4,n)], &
                         more="bounds of the output on grid "//grids(n))
    call check_real(error, maxval(abs(CS%s1)) + maxval(abs(CS%u1)), 0.0, thr=0.0, &
                    more="the state is zero on grid "//grids(n))
    deallocate(CS%s1, CS%u1)
  enddo
  call restart_end(restart_CS)
  call test_fixture_end(fx)
end subroutine test_register

!> Set up filters with the parameters of a test on an h-point grid, with the restart registry.
subroutine begin(fx, CS, restart_CS, name, params, nf)
  type(test_fixture_type),       intent(inout) :: fx      !< The model setup
  type(Filter_CS),               intent(out)   :: CS      !< The control structure of the filters
  type(MOM_restart_CS), pointer                :: restart_CS !< The restart registry
  character(len=*),              intent(in)    :: name    !< The name of the test
  character(len=*),              intent(in)    :: params(:) !< The parameters of the test
  integer,                       intent(in)    :: nf      !< The number of filters

  call test_fixture_init(fx, name, params)
  nullify(restart_CS)
  call restart_init(fx%PF, restart_CS, restart_root=name)
  call Filt_register(nf, "ssh", "h", fx%G%HI, CS, restart_CS)
  call Filt_init(fx%PF, fx%US, CS, restart_CS)
end subroutine begin

!> The names, target frequencies in rad s-1 and bandwidths are read for each filter, and the frequencies are
!! in units of inverse time.
subroutine test_params(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(MOM_restart_CS), pointer :: restart_CS ! The restart registry
  type(Filter_CS) :: CS ! The control structure of the filters

  call begin(fx, CS, restart_CS, "filter_params", [character(len=60) :: 'FILTER_NAMES = "AA BB"', &
             'FILTER_AA_OMEGA = 1.5e-4', 'FILTER_AA_ALPHA = 0.25', 'FILTER_BB_OMEGA = 7.0e-5', &
             'FILTER_BB_ALPHA = 0.5'], 2)
  call check(error, CS%filter_names(1) == "AA" .and. CS%filter_names(2) == "BB", .true., more="filter names")
  call check_real(error, CS%filter_omega(1) * fx%US%s_to_T, 1.5e-4, rel=.true., thr=1.0e-12, &
                  more="FILTER_AA_OMEGA [rad s-1]")
  call check_real(error, CS%filter_omega(2) * fx%US%s_to_T, 7.0e-5, rel=.true., thr=1.0e-12, &
                  more="FILTER_BB_OMEGA [rad s-1]")
  call check_real_array(error, CS%filter_alpha, [0.25, 0.5], more="filter bandwidths")
  call check_real(error, CS%old_time, -1.0, more="the filters have not been stepped")
  call restart_end(restart_CS)
  call test_fixture_end(fx)
end subroutine test_params

!> The first step of a filter has the state s1 and u1 equal to zero, so with time step dt and an input u, c1 = w dt,
!! s1 = c1 u1 = 0 and u1 = c1 alpha u, where w is the frequency of the filter that was read.  The first call
!! only sets the time of the filter, so there is no change until the next call.
subroutine test_first_step(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(MOM_restart_CS), pointer :: restart_CS ! The restart registry
  type(Filter_CS), target :: CS ! The control structure of the filters
  real, allocatable :: u(:,:) ! The input field [A]
  real, dimension(:,:,:), pointer :: u1 ! The output of the filters [A]
  real :: w, alpha, dt ! The frequency [rad s-1], bandwidth [nondim] and time step [s]
  integer :: i, j

  call begin(fx, CS, restart_CS, "filter_step", [character(len=60) :: 'FILTER_NAMES = "AA BB"', &
             'FILTER_AA_OMEGA = 1.5e-4', 'FILTER_AA_ALPHA = 0.25', 'FILTER_BB_OMEGA = 7.0e-5', &
             'FILTER_BB_ALPHA = 0.5'], 2)
  allocate(u(CS%is:CS%ie,CS%js:CS%je))
  do j=CS%js,CS%je ; do i=CS%is,CS%ie ; u(i,j) = 1.0 + (0.5 * i) - (0.25 * j) ; enddo ; enddo
  dt = 600.0
  nullify(u1)
  call Filt_accum(u, u1, set_time(0), fx%US, CS)
  call check_real(error, maxval(abs(u1)), 0.0, thr=0.0, more="no change at the first call")
  call Filt_accum(u, u1, set_time(nint(dt)), fx%US, CS)
  call check(error, associated(u1, CS%u1), .true., more="the output is the state of the filters")
  w = 1.5e-4 ; alpha = 0.25
  call check_real_array(error, [u1(CS%is,CS%js,1), u1(CS%ie,CS%je,1)], &
                        [w * dt * alpha * u(CS%is,CS%js), w * dt * alpha * u(CS%ie,CS%je)], &
                        thr=1.0e-12, more="the first filter after one step")
  w = 7.0e-5 ; alpha = 0.5
  call check_real_array(error, [u1(CS%is,CS%js,2), u1(CS%ie,CS%je,2)], &
                        [w * dt * alpha * u(CS%is,CS%js), w * dt * alpha * u(CS%ie,CS%je)], &
                        thr=1.0e-12, more="the second filter after one step")
  call check_real(error, maxval(abs(CS%s1)), 0.0, thr=0.0, more="s1 is zero after the first step, as u1 was zero")
  call restart_end(restart_CS)
  call test_fixture_end(fx)
end subroutine test_first_step

!> A filter whose state variables are marked as initialized, as when they are found in a restart file, keeps its state
!! s1 and u1, and the first step follows the filter equations from that state:
!! s1 = c1 u1 + s1 and u1 = -c1 (s1 - alpha u) + c2 u1 with c1 = w dt and c2 = 1 - alpha c1.
subroutine test_restarted_state(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(MOM_restart_CS), pointer :: restart_CS ! The restart registry
  type(Filter_CS), target :: CS ! The control structure of the filters
  real, allocatable :: u(:,:) ! The input field [A]
  real, dimension(:,:,:), pointer :: u1 ! The output of the filters [A]
  real :: w(2), alpha(2) ! The frequencies [rad s-1] and bandwidths [nondim]
  real :: s0, u0, c1, c2, s_new, u_new ! The initial state, coefficients and the expected new state [A], [nondim]
  real :: dt ! The time step [s]
  integer :: i, j, k

  call test_fixture_init(fx, "filter_restart", [character(len=60) :: 'FILTER_NAMES = "AA BB"', &
             'FILTER_AA_OMEGA = 1.5e-4', 'FILTER_AA_ALPHA = 0.25', 'FILTER_BB_OMEGA = 7.0e-5', &
             'FILTER_BB_ALPHA = 0.5'])
  nullify(restart_CS)
  call restart_init(fx%PF, restart_CS, restart_root="filter_restart")
  call Filt_register(2, "ssh", "h", fx%G%HI, CS, restart_CS)
  do k=1,2 ; do j=CS%js,CS%je ; do i=CS%is,CS%ie
    CS%s1(i,j,k) = 0.3 + (0.01 * i) + (0.1 * k) ; CS%u1(i,j,k) = 0.7 - (0.02 * j) + (0.05 * k)
  enddo ; enddo ; enddo
  call set_initialized("Filter_ssh_s1", restart_CS)
  call set_initialized("Filter_ssh_u1", restart_CS)
  call Filt_init(fx%PF, fx%US, CS, restart_CS)
  allocate(u(CS%is:CS%ie,CS%js:CS%je))
  do j=CS%js,CS%je ; do i=CS%is,CS%ie ; u(i,j) = 1.0 + (0.5 * i) - (0.25 * j) ; enddo ; enddo
  dt = 600.0 ; w = [1.5e-4, 7.0e-5] ; alpha = [0.25, 0.5]
  nullify(u1)
  call Filt_accum(u, u1, set_time(0), fx%US, CS)
  call check_real(error, CS%s1(CS%is,CS%js,1), 0.3 + (0.01 * CS%is) + 0.1, thr=0.0, more="s1 kept by Filt_init")
  call Filt_accum(u, u1, set_time(nint(dt)), fx%US, CS)
  do k=1,2 ; do j=CS%js,CS%je,2 ; do i=CS%is,CS%ie,2
    s0 = 0.3 + (0.01 * i) + (0.1 * k) ; u0 = 0.7 - (0.02 * j) + (0.05 * k)
    c1 = w(k) * dt ; c2 = 1.0 - (alpha(k) * c1)
    s_new = (c1 * u0) + s0
    u_new = (-c1 * (s_new - (alpha(k) * u(i,j)))) + (c2 * u0)
    call check_real(error, CS%s1(i,j,k), s_new, thr=1.0e-13, more="s1 after one step from a restart state, filter "// &
                    to_string(k))
    call check_real(error, u1(i,j,k), u_new, thr=1.0e-13, more="u1 after one step from a restart state, filter "// &
                    to_string(k))
  enddo ; enddo ; enddo
  call restart_end(restart_CS)
  call test_fixture_end(fx)
end subroutine test_restarted_state

!> If the target frequency is not given, it is that of the tidal constituent with the name of the filter.
subroutine test_lookup(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(MOM_restart_CS), pointer :: restart_CS ! The restart registry
  type(Filter_CS) :: CS ! The control structure of the filters

  call begin(fx, CS, restart_CS, "filter_lookup", [character(len=60) :: 'FILTER_NAMES = "M2 K1"', &
             'FILTER_M2_ALPHA = 0.3', 'FILTER_K1_ALPHA = 0.4'], 2)
  call check_real_array(error, CS%filter_omega * fx%US%s_to_T, [tidal_frequency("M2"), tidal_frequency("K1")], &
                        thr=1.0e-12 * tidal_frequency("M2"), more="looked-up frequencies [rad s-1]")
  ! The frequencies are also compared with the published periods of the M2 and K1 tides, 12.4206012 h and
  ! 23.9344697 h (the sidereal day), which are independent of tidal_frequency, whose constants are
  ! tabulated to about 7 digits.
  call check_real_array(error, CS%filter_omega * fx%US%s_to_T, [1.40518903e-4, 7.29211582e-5], &
                        thr=1.0e-6 * 1.40518903e-4, &
                        more="looked-up frequencies against the periods of M2 and K1 [rad s-1]")
  call restart_end(restart_CS)
  call test_fixture_end(fx)
end subroutine test_lookup

end module MOM_streaming_filter_init_tests
