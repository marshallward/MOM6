! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the stochastic equation of state, MOM_stoch_eos.
!!
!! The module is off unless it is asked for, and then leaves no trace.  With only the Stanley coefficient, the
!! variance of the subgrid temperature is the coefficient times the square of the temperature differences across a
!! cell, reduced by the ratio of the thinnest to the thickest of the layers around the cell, which is zero next to a
!! wall, so a linear temperature field gives a variance that can be written down.  With the stochastic scheme the
!! pattern starts as the amplitude times the Gaussian random numbers that the same generator gives for the same time
!! and seed, is advanced as an AR(1) process whose correlation depends on the speed, and multiplies the variance by
!! exp(a * pattern).
module MOM_stoch_eos_tests

use MOM_diag_mediator, only : enable_averaging, disable_averaging
use MOM_hor_index, only : hor_index_type
use MOM_random, only : PRNG, random_2d_constructor, random_2d_norm
use MOM_restart, only : MOM_restart_CS, restart_init, restart_end, determine_is_new_run
use MOM_stoch_eos, only : MOM_stoch_eos_CS, MOM_stoch_eos_init, MOM_stoch_eos_run, stoch_EOS_register_restarts
use MOM_stoch_eos, only : post_stoch_EOS_diags, MOM_calc_varT
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, to_string
use MOM_time_manager, only : set_time, set_calendar_type, GREGORIAN
use MOM_variables, only : thermo_var_ptrs
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, collect_diag_tests

real, parameter :: amplitude = 0.624499 !< The amplitude of the pattern that is built into the module [nondim]
real, parameter :: tfac = 0.27 !< The decorrelation time factor that is built into the module [nondim]
real, parameter :: ti = 0.4 !< The temperature change from cell to cell in x [degC]
real, parameter :: tj = 0.3 !< The temperature change from cell to cell in y [degC]

contains

!> Collect the tests of the stochastic equation of state
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("off by default", test_off), &
    new_unittest("temperature variance of a linear temperature", test_var_linear), &
    new_unittest("temperature variance is limited by thin layers", test_var_thin), &
    new_unittest("stochastic pattern", test_stoch) ]
end subroutine collect_tests

!> Collect the test of the diagnostics of the stochastic equation of state
subroutine collect_diag_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("stochastic equation of state diagnostics", test_stoch_diags) ]
end subroutine collect_diag_tests

!> Initialize the module with the given parameter lines, and give back the control structure and restart structure
subroutine setup(fx, CS, restart_CS, name, lines, used)
  type(test_fixture_type), intent(inout) :: fx !< The test fixture
  type(MOM_stoch_eos_CS), intent(inout) :: CS !< The control structure
  type(MOM_restart_CS), pointer :: restart_CS !< The restart structure
  character(len=*), intent(in) :: name !< A name for the test
  character(len=*), intent(in) :: lines(:) !< Parameter lines
  logical, intent(out) :: used !< True if the module is in use
  logical :: new_run

  call set_calendar_type(GREGORIAN) ! The random numbers depend on the date.
  call test_fixture_init(fx, name, lines)
  call restart_init(fx%PF, restart_CS)
  call stoch_EOS_register_restarts(fx%G%HI, fx%PF, CS, restart_CS)
  new_run = determine_is_new_run("n", "./", fx%G, restart_CS)
  used = MOM_stoch_eos_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS, restart_CS)
end subroutine setup

!> Without the coefficient or the stochastic switch, the module is not used and does nothing
subroutine test_off(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(MOM_stoch_eos_CS) :: CS ! The control structure
  type(MOM_restart_CS), pointer :: restart_CS => NULL() ! The restart structure
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable :: h(:,:,:), u(:,:,:), v(:,:,:) ! Thicknesses and velocities
  logical :: used

  call setup(fx, CS, restart_CS, "stoch_eos_off", [character(len=40) :: "STOCH_EOS = False"], used)
  associate (G => fx%G, GV => fx%GV, US => fx%US)
    call check(error, .not.used, .true., more="the module is not in use by default")
    call check(error, .not.allocated(CS%pattern), .true., more="no pattern is registered by default")
    allocate(h(G%isd:G%ied,G%jsd:G%jed,GV%ke), source=GV%m_to_H)
    allocate(u(G%IsdB:G%IedB,G%jsd:G%jed,GV%ke), source=1.0)
    allocate(v(G%isd:G%ied,G%JsdB:G%JedB,GV%ke), source=1.0)
    call MOM_calc_varT(G, GV, US, h, tv, CS, 100.0 * US%s_to_T)
    call check(error, .not.associated(tv%varT), .true., more="no variance is calculated without the coefficient")
    call MOM_stoch_eos_run(G, u, v, 100.0 * US%s_to_T, fx%Time, CS)
    call check(error, .not.allocated(CS%rgauss), .true., more="the pattern is not advanced without the module")
  end associate
  call restart_end(restart_CS)
  call test_fixture_end(fx)
end subroutine test_off

!> Fill the temperature, salinity and thicknesses of a test
subroutine fill_state(fx, tv, h, thin_i)
  type(test_fixture_type), intent(in) :: fx !< The test fixture
  type(thermo_var_ptrs), intent(inout) :: tv !< The thermodynamic state
  real, allocatable, intent(out) :: h(:,:,:) !< The layer thicknesses [H ~> m or kg m-2]
  integer, optional, intent(in) :: thin_i !< If present, the column with half the thickness in the middle row
  integer :: i, j, k

  associate (G => fx%G, GV => fx%GV, US => fx%US)
    allocate(h(G%isd:G%ied,G%jsd:G%jed,GV%ke), source=(100.0 * GV%m_to_H))
    allocate(tv%T(G%isd:G%ied,G%jsd:G%jed,GV%ke), tv%S(G%isd:G%ied,G%jsd:G%jed,GV%ke))
    do k=1,GV%ke ; do j=G%jsd,G%jed ; do i=G%isd,G%ied
      tv%T(i,j,k) = (10.0 + ti * real(i) + tj * real(j)) * US%degC_to_C
      tv%S(i,j,k) = 35.0 * US%ppt_to_S
    enddo ; enddo ; enddo
    if (present(thin_i)) then
      do k=1,GV%ke ; h(thin_i,G%jsd:G%jed,k) = 50.0 * GV%m_to_H ; enddo
    endif
  end associate
end subroutine fill_state

!> A linear temperature field has an exactly known variance
subroutine test_var_linear(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(MOM_stoch_eos_CS) :: CS ! The control structure
  type(MOM_restart_CS), pointer :: restart_CS => NULL() ! The restart structure
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable :: h(:,:,:) ! The layer thicknesses [H ~> m or kg m-2]
  real :: err_mid, err_wall, expect ! The errors of the middle and wall rows [C2 ~> degC2] and the expected value
  integer :: i, j, k
  logical :: used

  call setup(fx, CS, restart_CS, "stoch_eos_linear", [character(len=40) :: "STANLEY_COEFF = 0.5"], used)
  associate (G => fx%G, GV => fx%GV, US => fx%US)
    call check(error, used, .true., more="the module is in use with the Stanley coefficient")
    call check(error, allocated(CS%pattern), .true., more="the pattern is registered for restarts")
    call check(error, .not.CS%use_stoch_eos, .true., more="the stochastic part is off")
    call check_real(error, CS%stanley_coeff, 0.5, thr=0.0, more="the coefficient is read")
    call fill_state(fx, tv, h)
    call MOM_calc_varT(G, GV, US, h, tv, CS, 100.0 * US%s_to_T)
    call check(error, associated(tv%varT), .true., more="the variance is allocated")
    ! In the middle row, the central differences in x and y are the changes across a cell, and no neighbor is land.
    expect = 0.5 * ((ti**2) + (tj**2)) * (US%degC_to_C**2)
    err_mid = 0.0 ; err_wall = 0.0
    do k=1,GV%ke
      j = G%jsc + 1
      do i=G%isc,G%iec ; err_mid = max(err_mid, abs(tv%varT(i,j,k) - expect)) ; enddo
      do j=G%jsc,G%jec,2 ; do i=G%isc,G%iec ; err_wall = max(err_wall, abs(tv%varT(i,j,k))) ; enddo ; enddo
    enddo
    call check_real(error, err_mid, 0.0, thr=1.0e-12 * expect, more="the variance is the coefficient times the "//&
                    "squared temperature differences in the middle row")
    call check_real(error, err_wall, 0.0, thr=0.0, more="the variance vanishes in the rows next to the walls")
  end associate
  deallocate(tv%varT, tv%T, tv%S, h)
  call restart_end(restart_CS)
  call test_fixture_end(fx)
end subroutine test_var_linear

!> The variance is reduced by the ratio of the thinnest to the thickest layers around a cell
subroutine test_var_thin(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(MOM_stoch_eos_CS) :: CS ! The control structure
  type(MOM_restart_CS), pointer :: restart_CS => NULL() ! The restart structure
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable :: h(:,:,:) ! The layer thicknesses [H ~> m or kg m-2]
  real :: full, err ! The variance without thin layers and the largest error [C2 ~> degC2]
  integer :: i, j, k, it
  logical :: used

  call setup(fx, CS, restart_CS, "stoch_eos_thin", [character(len=40) :: "STANLEY_COEFF = 2.0"], used)
  associate (G => fx%G, GV => fx%GV, US => fx%US)
    it = G%isc + 2
    call fill_state(fx, tv, h, thin_i=it)
    call MOM_calc_varT(G, GV, US, h, tv, CS, 100.0 * US%s_to_T)
    full = 2.0 * ((ti**2) + (tj**2)) * (US%degC_to_C**2)
    ! The cells next to the thin column, and the thin column, have half the variance, and the others are as before.
    err = 0.0 ; j = G%jsc + 1
    do k=1,GV%ke
      do i=G%isc,G%iec
        if (abs(i - it) <= 1) then
          err = max(err, abs(tv%varT(i,j,k) - 0.5 * full))
        else
          err = max(err, abs(tv%varT(i,j,k) - full))
        endif
      enddo
    enddo
    call check_real(error, err, 0.0, thr=1.0e-6 * full, more="the variance is reduced by the thickness ratio")
  end associate
  deallocate(tv%varT, tv%T, tv%S, h)
  call restart_end(restart_CS)
  call test_fixture_end(fx)
end subroutine test_var_thin

!> The pattern of the stochastic equation of state starts from the random numbers, is advanced with a correlation
!! that depends on the speed, and multiplies the variance.
subroutine stoch_checks(error, post)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  logical, intent(in) :: post !< If true, post the diagnostics

  type(test_fixture_type) :: fx ! The test fixture
  type(MOM_stoch_eos_CS) :: CS ! The control structure
  type(MOM_restart_CS), pointer :: restart_CS => NULL() ! The restart structure
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  type(PRNG) :: rn ! An independent generator of random numbers
  real, allocatable :: h(:,:,:), u(:,:,:), v(:,:,:), g1(:,:), g2(:,:), var0(:,:,:) ! The state, and random numbers
  real :: dt, u0, phi, expect, err_pat, err_phi, err_var, a_st ! The step [T ~> s], speed [L T-1 ~> m s-1], and errors
  real :: l2inv ! The inverse square of the grid scale [L-2 ~> m-2]
  integer :: i, j, k, seed
  logical :: used

  seed = 7
  call setup(fx, CS, restart_CS, "stoch_eos_stoch", [character(len=40) :: "STOCH_EOS = True", &
             "STANLEY_COEFF = 0.5", "STANLEY_A = 0.8", "SEED_STOCH_EOS = 7"], used)
  associate (G => fx%G, GV => fx%GV, US => fx%US)
    a_st = 0.8
    call check(error, used, .true., more="the module is in use with STOCH_EOS")
    call check(error, CS%use_stoch_eos, .true., more="the stochastic part is on")
    allocate(g1(G%isd:G%ied,G%jsd:G%jed), g2(G%isd:G%ied,G%jsd:G%jed))
    call random_2d_constructor(rn, G%HI, fx%Time, seed)
    call random_2d_norm(rn, G%HI, g1)
    err_pat = 0.0
    do j=G%jsc,G%jec ; do i=G%isc,G%iec
      err_pat = max(err_pat, abs(CS%pattern(i,j) - amplitude * g1(i,j)))
    enddo ; enddo
    call check_real(error, err_pat, 0.0, thr=1.0e-14, more="the pattern starts as the amplitude times the random "//&
                    "numbers")
    call check(error, maxval(abs(CS%pattern(G%isc:G%iec,G%jsc:G%jec))) > 0.0, .true., more="the pattern is not zero")
    call check_real(error, CS%l2_inv(G%isc,G%jsc) * (G%dxT(G%isc,G%jsc)**2 + G%dyT(G%isc,G%jsc)**2), 1.0, &
                    thr=1.0e-14, more="l2_inv is the inverse of the squared grid scale")

    ! Advance the pattern with a uniform zonal flow of 2 m/s over 10 hours, at a later time.
    allocate(u(G%IsdB:G%IedB,G%jsd:G%jed,GV%ke), source=(2.0 * US%m_s_to_L_T))
    allocate(v(G%isd:G%ied,G%JsdB:G%JedB,GV%ke), source=0.0)
    dt = 36000.0 * US%s_to_T ; u0 = 2.0 * US%m_s_to_L_T
    err_phi = 0.0 ; err_pat = 0.0
    g1(:,:) = CS%pattern(:,:)
    call MOM_stoch_eos_run(G, u, v, dt, set_time(3600), CS)
    call random_2d_constructor(rn, G%HI, set_time(3600), seed)
    call random_2d_norm(rn, G%HI, g2)
    do j=G%jsc,G%jec ; do i=G%isc,G%iec
      l2inv = 1.0 / ((G%dxT(i,j)**2) + (G%dyT(i,j)**2))
      phi = exp(-(dt * tfac) * (u0 * sqrt(l2inv)))
      expect = phi * g1(i,j) + amplitude * sqrt(1.0 - phi**2) * g2(i,j)
      err_phi = max(err_phi, abs(CS%phi(i,j) - phi))
      err_pat = max(err_pat, abs(CS%pattern(i,j) - expect))
    enddo ; enddo
    call check_real(error, err_phi, 0.0, thr=1.0e-14, more="the correlation is exp(-dt*tfac*speed/scale)")
    call check_real(error, err_pat, 0.0, thr=1.0e-14, more="the pattern is advanced as an AR(1) process")
    call check(error, CS%phi(G%isc,G%jsc) < 1.0 .and. CS%phi(G%isc,G%jsc) > 0.5, .true., &
               more="the correlation is between 0.5 and 1 for this speed")

    ! The variance of the stochastic case is the variance of the case without the scheme, times exp(a*pattern).
    call fill_state(fx, tv, h)
    call MOM_calc_varT(G, GV, US, h, tv, CS, 100.0 * US%s_to_T)
    allocate(var0(G%isd:G%ied,G%jsd:G%jed,GV%ke), source=0.0)
    CS%use_stoch_eos = .false.
    deallocate(tv%varT) ; nullify(tv%varT)
    call MOM_calc_varT(G, GV, US, h, tv, CS, 100.0 * US%s_to_T)
    var0(:,:,:) = tv%varT(:,:,:)
    CS%use_stoch_eos = .true.
    deallocate(tv%varT) ; nullify(tv%varT)
    call MOM_calc_varT(G, GV, US, h, tv, CS, 100.0 * US%s_to_T)
    err_var = 0.0
    do k=1,GV%ke ; do j=G%jsc,G%jec ; do i=G%isc,G%iec
      err_var = max(err_var, abs(tv%varT(i,j,k) - exp(a_st * CS%pattern(i,j)) * var0(i,j,k)))
    enddo ; enddo ; enddo
    call check_real(error, err_var, 0.0, thr=1.0e-14 * maxval(var0), more="the variance is multiplied by "//&
                    "exp(a*pattern)")
    call check(error, maxval(var0(G%isc:G%iec,G%jsc:G%jec,:)) > 0.0, .true., more="the variance is not zero")
    if (post) then
      call enable_averaging(1.0, fx%Time, fx%diag)
      call post_stoch_EOS_diags(CS, tv, fx%diag)
      call disable_averaging(fx%diag)
    endif
    ! A velocity of zero leaves the pattern unchanged, whatever the random numbers.
    u(:,:,:) = 0.0
    g1(:,:) = CS%pattern(:,:)
    call MOM_stoch_eos_run(G, u, v, dt, set_time(7200), CS)
    call check_real(error, maxval(abs(CS%pattern(G%isc:G%iec,G%jsc:G%jec) - g1(G%isc:G%iec,G%jsc:G%jec))), 0.0, &
                    thr=1.0e-14, more="the pattern does not change without flow")
    call check_real(error, minval(CS%phi(G%isc:G%iec,G%jsc:G%jec)), 1.0, thr=0.0, &
                    more="the correlation is one without flow")
  end associate
  deallocate(tv%varT, tv%T, tv%S, h, u, v, g1, g2, var0)
  call restart_end(restart_CS)
  call test_fixture_end(fx)
end subroutine stoch_checks

!> The stochastic pattern
subroutine test_stoch(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call stoch_checks(error, .false.)
end subroutine test_stoch

!> The stochastic pattern with diagnostics requested and posted
subroutine test_stoch_diags(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call stoch_checks(error, .true.)
end subroutine test_stoch_diags

end module MOM_stoch_eos_tests
