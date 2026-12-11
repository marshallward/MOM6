! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the streaming band-pass filter in MOM_streaming_filter.
!!
!! Filt_accum advances, with a time step dt (the interval between calls), the ODEs of Xu and Zaron (2024),
!!
!!     ds/dt = w * u1,        du1/dt = -w * (s - alpha * u) - alpha * w * u1,
!!
!! (written as c1 = w*dt, c2 = 1 - alpha*c1 in the code), driven by the model field u.  In the Laplace domain this is
!! the band-pass filter H(s) = alpha*w*s / (s^2 + alpha*w*s + w^2), with unit gain and zero phase at s = i*w, zero
!! gain at zero frequency and at infinite frequency, and with H(i*Omega) = H(i*w^2/Omega) in magnitude.
!! The time-stepped scheme is a linear, time-invariant recurrence for the state (s, u1), so its steady-state response
!! to a sinusoid is known exactly in closed form for the discrete steps, and the tests compare with that as well as
!! with the continuous H.  Only the control structure is filled in by hand: Filt_register and Filt_init depend on the
!! restart and parameter file machinery and are not exercised.
module MOM_streaming_filter_tests

use MOM_streaming_filter, only : Filt_accum, Filter_CS
use MOM_time_manager, only : time_type, set_time
use MOM_unit_scaling, only : unit_scale_type, unit_no_scaling_init, unit_scaling_end
use MOM_testdrive_utils, only : check_real, check_real_array, collect_error
use testdrive, only : check, error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

integer, parameter :: ni = 2 !< The number of points in the first dimension of the test fields
integer, parameter :: nj = 3 !< The number of points in the second dimension of the test fields
real, parameter :: pi = 4.0 * atan(1.0) !< The ratio of the circumference to the diameter of a circle [nondim]
real, parameter :: w_f = 2.0 * pi / 1000.0 !< The filter target frequency, for a period of 1000 s [rad s-1]
real, parameter :: alpha0 = 0.5 !< The bandwidth parameter of the filters in most tests [nondim]
integer, parameter :: n_spin = 60000 !< The number of steps of a steady-state run.  The decay rate of the transients
                                     !! is alpha*w/2 = 1.6e-3 s-1, so this is e^-96 of the initial transient.
integer, parameter :: n_win = 8000 !< The number of steps at the end of the run used to measure the response, a
                                   !! multiple of each of the test periods 250, 500, 1000 and 2000 [steps].
real, parameter :: eps = 1.0e-9 !< The tolerance for comparisons with exact discrete expressions [nondim].  The
                                !! transient is e^-96 and the lock-in sums 8000 terms (~1e-13 rounding).

contains

!> Collect the filter tests.
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("first two steps match the hand recurrence", test_first_steps), &
    new_unittest("repeated call at the same time does not step", test_same_time), &
    new_unittest("unit gain and zero phase at the target frequency", test_target_gain), &
    new_unittest("s1 is the quadrature of u1 at the target", test_quadrature), &
    new_unittest("constant input is rejected", test_constant), &
    new_unittest("steady state matches the exact discrete transfer function", test_discrete_transfer), &
    new_unittest("steady state approximates the continuous transfer function", test_continuous_transfer), &
    new_unittest("far-off frequencies are attenuated", test_attenuation), &
    new_unittest("gain is symmetric under Omega -> w^2/Omega", test_gain_symmetry), &
    new_unittest("larger alpha gives a wider band", test_bandwidth), &
    new_unittest("superposition", test_superposition), &
    new_unittest("time invariance", test_time_invariance), &
    new_unittest("points are filtered independently and linearly", test_pointwise_linear), &
    new_unittest("filters in one structure are independent", test_filters_independent), &
    new_unittest("output pointer refers to the filter state", test_pointer) ]
end subroutine collect_tests

!> Set up a control structure for nf filters on a 2 by 3 grid with all state variables zero.
subroutine setup_filter(CS, om, alpha)
  type(Filter_CS), intent(out) :: CS !< The filter control structure
  real, intent(in) :: om(:) !< The target frequencies [rad s-1]
  real, intent(in) :: alpha(:) !< The bandwidth parameters [nondim]

  CS%nf = size(om)
  CS%is = 1 ; CS%ie = ni ; CS%js = 1 ; CS%je = nj
  allocate(CS%filter_omega(CS%nf), source=om)
  allocate(CS%filter_alpha(CS%nf), source=alpha)
  allocate(CS%s1(ni,nj,CS%nf), source=0.0)
  allocate(CS%u1(ni,nj,CS%nf), source=0.0)
end subroutine setup_filter

!> Step the filter n=0..N times, one second apart, with input u(n,:,:), and return the output of filter k at
!! point (1,1) and (ni,nj) in y(n,1:2) and the state s1 in ys(n,1:2).
subroutine run_filter(CS, US, u, k, y, ys)
  type(Filter_CS), target, intent(inout) :: CS !< The filter control structure
  type(unit_scale_type), intent(in) :: US !< A dimensional unit scaling type
  real, intent(in) :: u(0:,:,:) !< The input field at each step [A]
  integer, intent(in) :: k !< The filter whose output is returned
  real, intent(out) :: y(0:,:) !< The filtered field at the two points [A]
  real, optional, intent(out) :: ys(0:,:) !< The dummy variable at the two points [A]
  ! Local variables
  real, dimension(:,:,:), pointer :: u1 => NULL() ! The filter output [A]
  integer :: n

  do n=0,ubound(u,1)
    call Filt_accum(u(n,:,:), u1, set_time(n), US, CS)
    y(n,1) = u1(1,1,k) ; y(n,2) = u1(ni,nj,k)
    if (present(ys)) then ; ys(n,1) = CS%s1(1,1,k) ; ys(n,2) = CS%s1(ni,nj,k) ; endif
  enddo
end subroutine run_filter

!> The spatial pattern of the test input [nondim]
real function pat(i, j)
  integer, intent(in) :: i !< First index
  integer, intent(in) :: j !< Second index
  pat = 1.0 + (0.5 * i) + (0.25 * j)
end function pat

!> Drive a filter of target frequency w_f and bandwidth alpha with cos(2 pi n / period) until steady state and
!! return the complex amplitudes (relative to cos) of u1 and s1 measured by lock-in over the final n_win steps.
subroutine measure(period, alpha, hu, hs)
  real, intent(in) :: period !< The period of the drive [steps]
  real, intent(in) :: alpha !< The filter bandwidth parameter [nondim]
  complex(kind=kind(1.0)), intent(out) :: hu !< The complex amplitude of u1 per unit input amplitude [nondim]
  complex(kind=kind(1.0)), intent(out) :: hs !< The complex amplitude of s1 per unit input amplitude [nondim]
  ! Local variables
  type(Filter_CS) :: CS
  type(unit_scale_type), pointer :: US => NULL()
  real, allocatable :: u(:,:,:), y(:,:), ys(:,:)
  real :: th, ru, iu, rs, is_ ! The drive phase increment [rad] and the lock-in sums [A]
  integer :: n, i, j

  call unit_no_scaling_init(US)
  call setup_filter(CS, (/w_f/), (/alpha/))
  allocate(u(0:n_spin,ni,nj), y(0:n_spin,2), ys(0:n_spin,2))
  th = 2.0 * pi / period
  do n=0,n_spin ; do j=1,nj ; do i=1,ni ; u(n,i,j) = cos(th * n) ; enddo ; enddo ; enddo
  call run_filter(CS, US, u, 1, y, ys)
  ru = 0.0 ; iu = 0.0 ; rs = 0.0 ; is_ = 0.0
  do n=n_spin-n_win+1,n_spin
    ru = ru + (y(n,1) * cos(th * n)) ; iu = iu - (y(n,1) * sin(th * n))
    rs = rs + (ys(n,1) * cos(th * n)) ; is_ = is_ - (ys(n,1) * sin(th * n))
  enddo
  hu = cmplx(2.0 * ru / n_win, 2.0 * iu / n_win, kind=kind(1.0))
  hs = cmplx(2.0 * rs / n_win, 2.0 * is_ / n_win, kind=kind(1.0))
  call unit_scaling_end(US)
end subroutine measure

!> The continuous band-pass transfer function H(i*Omega) for target frequency w and bandwidth alpha [nondim]
function h_cont(Omega, w, alpha) result(h)
  real, intent(in) :: Omega !< The drive frequency [rad s-1]
  real, intent(in) :: w !< The target frequency [rad s-1]
  real, intent(in) :: alpha !< The bandwidth parameter [nondim]
  complex(kind=kind(1.0)) :: h
  h = cmplx(0.0, alpha * w * Omega, kind=kind(1.0)) / cmplx((w * w) - (Omega * Omega), alpha * w * Omega, &
                                                            kind=kind(1.0))
end function h_cont

!> The exact discrete transfer functions of u1 and s1 for the time step of 1 s, for the input cos(theta n) applied at
!! step n and the state advanced by Filt_accum as s <- s + c1*u1 ; u1 <- -c1*(s - alpha*u) + c2*u1.
subroutine h_disc(theta, w, alpha, hu, hs)
  real, intent(in) :: theta !< The drive phase per step [rad]
  real, intent(in) :: w !< The target frequency [rad s-1]
  real, intent(in) :: alpha !< The bandwidth parameter [nondim]
  complex(kind=kind(1.0)), intent(out) :: hu !< The transfer function of u1 [nondim]
  complex(kind=kind(1.0)), intent(out) :: hs !< The transfer function of s1 [nondim]
  ! Local variables
  complex(kind=kind(1.0)) :: z, det
  real :: c1, c2 ! The filter coefficients for a step of 1 s [nondim]

  c1 = w ; c2 = 1.0 - (alpha * c1)
  z = cmplx(cos(theta), sin(theta), kind=kind(1.0))
  ! The recurrence x_n = A x_{n-1} + B u_n, with A = [[1, c1], [-c1, c2-c1^2]] and B = (0, alpha*c1), has the
  ! steady state X = z (zI - A)^-1 B for u_n = z^n.
  det = ((z - 1.0) * (z - c2 + (c1 * c1))) + (c1 * c1)
  hu = z * alpha * c1 * (z - 1.0) / det
  hs = z * alpha * c1 * c1 / det
end subroutine h_disc

!> From zero state the first call only records the time; then each step follows the hand-derived recurrence.
subroutine test_first_steps(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(Filter_CS), target :: CS ! The filter
  type(unit_scale_type), pointer :: US => NULL() ! A dimensional unit scaling type
  real, dimension(:,:,:), pointer :: u1 => NULL() ! The output [A]
  real :: u(ni,nj), c1, c2, s_1, u_1, s_2, u_2 ! The input [A] and hand computed values
  real :: w, al ! The filter frequency [rad s-1] and bandwidth [nondim]

  call unit_no_scaling_init(US)
  w = 0.01 ; al = 0.7
  call setup_filter(CS, (/w, 3.0 * w/), (/al, 0.2/))
  u = 4.0
  call Filt_accum(u, u1, set_time(10), US, CS)
  call check_real(err, maxval(abs(CS%u1)) + maxval(abs(CS%s1)), 0.0, more="first call must not step", thr=0.0)
  call collect_error(error, err)
  ! Step 1 of filter 1, dt = 5 s: s = 0, u1 = -c1 (0 - al u) = al c1 u
  call Filt_accum(u, u1, set_time(15), US, CS)
  c1 = w * 5.0 ; c2 = 1.0 - (al * c1)
  s_1 = 0.0 ; u_1 = al * c1 * 4.0
  call check_real(err, CS%s1(1,1,1), s_1, more="s1 after step 1", thr=0.0) ; call collect_error(error, err)
  call check_real(err, u1(2,3,1), u_1, more="u1 after step 1", thr=1.0e-15) ; call collect_error(error, err)
  ! Step 2, dt = 2 s, with a different input
  u = -1.0
  call Filt_accum(u, u1, set_time(17), US, CS)
  c1 = w * 2.0 ; c2 = 1.0 - (al * c1)
  s_2 = (c1 * u_1) + s_1
  u_2 = (-c1 * (s_2 - (al * -1.0))) + (c2 * u_1)
  call check_real(err, CS%s1(1,2,1), s_2, more="s1 after step 2", thr=1.0e-15) ; call collect_error(error, err)
  call check_real(err, u1(1,2,1), u_2, more="u1 after step 2", thr=1.0e-15) ; call collect_error(error, err)
  ! The second filter used its own frequency and bandwidth
  c1 = 3.0 * w * 5.0 ; u_1 = 0.2 * c1 * 4.0 ! Filter 2 after step 1
  c1 = 3.0 * w * 2.0 ; c2 = 1.0 - (0.2 * c1)
  s_2 = c1 * u_1
  u_2 = (-c1 * (s_2 - (0.2 * -1.0))) + (c2 * u_1)
  call check_real(err, CS%s1(1,1,2), s_2, more="filter 2 s1 after step 2", thr=1.0e-15) ; call collect_error(error, err)
  call check_real(err, u1(1,1,2), u_2, more="filter 2 u1 after step 2", thr=1.0e-15) ; call collect_error(error, err)
  call unit_scaling_end(US)
end subroutine test_first_steps

!> Calling again with the same time does not advance the state, even if the input changes.
subroutine test_same_time(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(Filter_CS), target :: CS ! The filter
  type(unit_scale_type), pointer :: US => NULL() ! A dimensional unit scaling type
  real, dimension(:,:,:), pointer :: u1 => NULL() ! The output [A]
  real :: u(ni,nj), before(ni,nj,1) ! The input and the saved output [A]

  call unit_no_scaling_init(US)
  call setup_filter(CS, (/w_f/), (/alpha0/))
  u = 1.0
  call Filt_accum(u, u1, set_time(0), US, CS)
  call Filt_accum(u, u1, set_time(1), US, CS)
  call Filt_accum(u, u1, set_time(2), US, CS)
  before = CS%u1
  u = 17.0
  call Filt_accum(u, u1, set_time(2), US, CS)
  call check_real_array(err, reshape(CS%u1, (/ni*nj/)), reshape(before, (/ni*nj/)), more="u1 at the same time", &
                        thr=0.0)
  call collect_error(error, err)
  call unit_scaling_end(US)
end subroutine test_same_time

!> At the target frequency the steady-state gain is 1 with no phase shift, to within the O(w*dt) error of the scheme.
subroutine test_target_gain(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  complex(kind=kind(1.0)) :: hu, hs ! The measured amplitudes [nondim]

  call measure(1000.0, alpha0, hu, hs)
  ! The first-order scheme with c1 = w*dt = 6.3e-3 changes the gain and phase by a few times c1.
  call check_real(err, abs(hu), 1.0, more="gain at the target", thr=2.0e-2) ; call collect_error(error, err)
  call check_real(err, aimag(log(hu)), 0.0, more="phase at the target [rad]", thr=2.0e-2)
  call collect_error(error, err)
end subroutine test_target_gain

!> s1 is the imaginary complement of u1: at the target it is the integral of w*u1, i.e. sin if u1 is cos.
subroutine test_quadrature(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  complex(kind=kind(1.0)) :: hu, hs ! The measured amplitudes [nondim]

  call measure(1000.0, alpha0, hu, hs)
  ! sin(theta n) has the lock-in amplitude -i relative to cos; the tolerance is the scheme error (see above).
  call check_real(err, real(hs), 0.0, more="in-phase part of s1", thr=2.0e-2) ; call collect_error(error, err)
  call check_real(err, aimag(hs), -1.0, more="quadrature part of s1", thr=2.0e-2) ; call collect_error(error, err)
end subroutine test_quadrature

!> A constant input gives zero filtered output, and s1 tends to alpha times the constant.
subroutine test_constant(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(Filter_CS), target :: CS ! The filter
  type(unit_scale_type), pointer :: US => NULL() ! A dimensional unit scaling type
  real, allocatable :: u(:,:,:), y(:,:), ys(:,:)

  call unit_no_scaling_init(US)
  call setup_filter(CS, (/w_f/), (/alpha0/))
  allocate(u(0:n_spin,ni,nj), y(0:n_spin,2), ys(0:n_spin,2))
  u = 3.0
  call run_filter(CS, US, u, 1, y, ys)
  ! The e-folding time of the transient is 2/(alpha w) = 640 s, and e^-90 is far below round-off.
  call check_real(err, y(n_spin,1), 0.0, more="u1 for a constant input", thr=1.0e-12) ; call collect_error(error, err)
  call check_real(err, ys(n_spin,1), alpha0 * 3.0, more="s1 for a constant input of 3", thr=1.0e-12)
  call collect_error(error, err)
  call unit_scaling_end(US)
end subroutine test_constant

!> The steady-state responses at several frequencies agree with the exact discrete expressions.
subroutine test_discrete_transfer(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  complex(kind=kind(1.0)) :: hu, hs, eu, es ! The measured and expected amplitudes [nondim]
  real :: periods(4) ! The test periods [steps]
  integer :: p
  character(len=40) :: lbl

  periods = (/250.0, 500.0, 1000.0, 2000.0/)
  do p=1,4
    call measure(periods(p), alpha0, hu, hs)
    call h_disc(2.0 * pi / periods(p), w_f, alpha0, eu, es)
    write(lbl,'(a,f6.0)') "period ", periods(p)
    call check_real(err, real(hu), real(eu), more=trim(lbl)//" Re u1", thr=eps) ; call collect_error(error, err)
    call check_real(err, aimag(hu), aimag(eu), more=trim(lbl)//" Im u1", thr=eps) ; call collect_error(error, err)
    call check_real(err, real(hs), real(es), more=trim(lbl)//" Re s1", thr=eps) ; call collect_error(error, err)
    call check_real(err, aimag(hs), aimag(es), more=trim(lbl)//" Im s1", thr=eps) ; call collect_error(error, err)
  enddo
end subroutine test_discrete_transfer

!> The steady-state responses approximate the continuous transfer function for w*dt << 1.
subroutine test_continuous_transfer(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  complex(kind=kind(1.0)) :: hu, hs, hc ! The measured and continuous amplitudes [nondim]
  real :: periods(4) ! The test periods [steps]
  integer :: p
  character(len=40) :: lbl

  periods = (/250.0, 500.0, 1000.0, 2000.0/)
  do p=1,4
    call measure(periods(p), alpha0, hu, hs)
    hc = h_cont(2.0 * pi / periods(p), w_f, alpha0)
    write(lbl,'(a,f6.0)') "period ", periods(p)
    ! The scheme is first order in w*dt = 6.3e-3 for a drive at up to 4 times the filter frequency, so the
    ! error is bounded by about 4 * (4 w dt), taken here as 0.1 for a generous margin.
    call check_real(err, abs(hu - hc), 0.0, more=trim(lbl)//" |H_disc - H_cont|", thr=0.1)
  call collect_error(error, err)
  enddo
end subroutine test_continuous_transfer

!> Frequencies well away from the target are attenuated.
subroutine test_attenuation(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  complex(kind=kind(1.0)) :: hu, hs ! The measured amplitudes [nondim]
  real :: g4, g2, g05 ! The gains at 4, 2 and 0.5 times the target frequency [nondim]

  call measure(250.0, alpha0, hu, hs) ; g4 = abs(hu)
  call measure(500.0, alpha0, hu, hs) ; g2 = abs(hu)
  call measure(2000.0, alpha0, hu, hs) ; g05 = abs(hu)
  ! With alpha = 0.5 the continuous gains are 0.132 (4w), 0.316 (2w) and 0.316 (w/2), the bounds leave 15% margin.
  call check(err, g4 < 0.15, "gain at 4 w is not below 0.15") ; call collect_error(error, err)
  call check(err, g2 < 0.37, "gain at 2 w is not below 0.37") ; call collect_error(error, err)
  call check(err, g05 < 0.37, "gain at w/2 is not below 0.37") ; call collect_error(error, err)
  call check(err, g4 < g2, "gain should fall further from the target") ; call collect_error(error, err)
end subroutine test_attenuation

!> The continuous gain obeys |H(Omega)| = |H(w^2 / Omega)|; the discrete scheme obeys it approximately.
subroutine test_gain_symmetry(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  complex(kind=kind(1.0)) :: hu, hs ! The measured amplitudes [nondim]
  real :: g2, g05 ! The gains at 2 and 0.5 times the target frequency [nondim]

  call measure(500.0, alpha0, hu, hs) ; g2 = abs(hu)
  call measure(2000.0, alpha0, hu, hs) ; g05 = abs(hu)
  ! The two differ by the O(w*dt) error of the scheme at these frequencies, ~1e-2 of the gain.
  call check_real(err, g2, g05, more="gain at 2w vs w/2", thr=2.0e-2) ; call collect_error(error, err)
end subroutine test_gain_symmetry

!> A larger alpha widens the band, so the gain away from the target is larger.
subroutine test_bandwidth(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  complex(kind=kind(1.0)) :: hu, hs ! The measured amplitudes [nondim]
  real :: g(3) ! The gains for alpha = 0.25, 0.5 and 1 [nondim]

  call measure(500.0, 0.25, hu, hs) ; g(1) = abs(hu)
  call measure(500.0, 0.5, hu, hs) ; g(2) = abs(hu)
  call measure(500.0, 1.0, hu, hs) ; g(3) = abs(hu)
  call check(err, (g(1) < g(2)) .and. (g(2) < g(3)), "gain at 2w should increase with alpha")
  call collect_error(error, err)
  ! The continuous gains are alpha*2/sqrt(9 + 4 alpha^2) for Omega = 2 w.
  call check_real(err, g(3), 2.0 / sqrt(13.0), more="gain at 2w for alpha = 1", thr=0.05)
  call collect_error(error, err)
  call check_real(err, g(1), 0.5 / sqrt(9.25), more="gain at 2w for alpha = 0.25", thr=0.05)
  call collect_error(error, err)
end subroutine test_bandwidth

!> The response to a sum of inputs is the sum of the responses.
subroutine test_superposition(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(Filter_CS) :: CS1, CS2, CS3 ! The filters
  type(unit_scale_type), pointer :: US => NULL() ! A dimensional unit scaling type
  real, allocatable :: u1(:,:,:), u2(:,:,:), u3(:,:,:), y1(:,:), y2(:,:), y3(:,:)
  integer, parameter :: nn = 5000 ! The number of steps
  integer :: n

  call unit_no_scaling_init(US)
  allocate(u1(0:nn,ni,nj), u2(0:nn,ni,nj), u3(0:nn,ni,nj), y1(0:nn,2), y2(0:nn,2), y3(0:nn,2))
  do n=0,nn
    u1(n,:,:) = cos(2.0 * pi * n / 400.0) + 0.3
    u2(n,:,:) = sin(2.0 * pi * n / 1000.0) * exp(-real(n) / 3000.0)
    u3(n,:,:) = (2.0 * u1(n,:,:)) - (3.0 * u2(n,:,:))
  enddo
  call setup_filter(CS1, (/w_f/), (/alpha0/)) ; call setup_filter(CS2, (/w_f/), (/alpha0/))
  call setup_filter(CS3, (/w_f/), (/alpha0/))
  call run_filter(CS1, US, u1, 1, y1) ; call run_filter(CS2, US, u2, 1, y2) ; call run_filter(CS3, US, u3, 1, y3)
  ! The recurrence is linear, so the two sides differ only by round-off (~1e-16 per step, bounded growth).
  call check_real(err, maxval(abs(y3 - ((2.0 * y1) - (3.0 * y2)))), 0.0, more="max |u1(sum) - sum of u1|", thr=1.0e-13)
  call collect_error(error, err)
  call check(err, maxval(abs(y3)) > 0.05, "the test signal should produce a non-trivial output")
  call collect_error(error, err)
  call unit_scaling_end(US)
end subroutine test_superposition

!> Delaying the input by m steps delays the output by m steps.
subroutine test_time_invariance(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(Filter_CS) :: CS1, CS2 ! The filters
  type(unit_scale_type), pointer :: US => NULL() ! A dimensional unit scaling type
  real, allocatable :: u1(:,:,:), u2(:,:,:), y1(:,:), y2(:,:)
  integer, parameter :: nn = 4000, m = 137 ! The number of steps and the delay [steps]
  integer :: n

  call unit_no_scaling_init(US)
  allocate(u1(0:nn,ni,nj), u2(0:nn,ni,nj), y1(0:nn,2), y2(0:nn,2))
  u1 = 0.0 ; u2 = 0.0
  ! The first call at n=0 does not step, so the input starts at n=1.
  do n=1,nn-m ; u1(n,:,:) = cos(2.0 * pi * n / 300.0) + (0.001 * n) ; enddo
  do n=1,nn-m ; u2(n+m,:,:) = u1(n,:,:) ; enddo
  call setup_filter(CS1, (/w_f/), (/alpha0/)) ; call setup_filter(CS2, (/w_f/), (/alpha0/))
  call run_filter(CS1, US, u1, 1, y1) ; call run_filter(CS2, US, u2, 1, y2)
  ! Zero input from zero state leaves the state exactly zero, after which the operations are identical.
  call check_real(err, maxval(abs(y2(0:m,:))), 0.0, more="output before the delayed input starts", thr=0.0)
  call collect_error(error, err)
  call check_real(err, maxval(abs(y2(m+1:nn,:) - y1(1:nn-m,:))), 0.0, more="max |delayed - original|", thr=1.0e-14)
  call collect_error(error, err)
  call unit_scaling_end(US)
end subroutine test_time_invariance

!> The filter acts independently at each point, and scaling a point's input scales its output.
subroutine test_pointwise_linear(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(Filter_CS) :: CS ! The filter
  type(unit_scale_type), pointer :: US => NULL() ! A dimensional unit scaling type
  real, allocatable :: u(:,:,:), y(:,:), yref(:,:)
  integer, parameter :: nn = 3000 ! The number of steps
  integer :: n, i, j

  call unit_no_scaling_init(US)
  allocate(u(0:nn,ni,nj), y(0:nn,2), yref(0:nn,2))
  do n=0,nn ; do j=1,nj ; do i=1,ni
    u(n,i,j) = pat(i,j) * (cos(2.0 * pi * n / 700.0) + 0.5)
  enddo ; enddo ; enddo
  call setup_filter(CS, (/w_f/), (/alpha0/))
  call run_filter(CS, US, u, 1, y)
  ! Run again with unit pattern, and compare with the (1,1) and (ni,nj) results scaled by their patterns.
  do n=0,nn ; u(n,:,:) = cos(2.0 * pi * n / 700.0) + 0.5 ; enddo
  call setup_filter(CS, (/w_f/), (/alpha0/))
  call run_filter(CS, US, u, 1, yref)
  call check_real(err, maxval(abs(y(:,1) - (pat(1,1) * yref(:,1)))), 0.0, more="point (1,1)", thr=1.0e-14)
  call collect_error(error, err)
  call check_real(err, maxval(abs(y(:,2) - (pat(ni,nj) * yref(:,2)))), 0.0, more="point (ni,nj)", thr=1.0e-14)
  call collect_error(error, err)
  call unit_scaling_end(US)
end subroutine test_pointwise_linear

!> Each filter in a structure with several filters evolves exactly as it would on its own.
subroutine test_filters_independent(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(Filter_CS) :: CS2, CSa, CSb ! The filters
  type(unit_scale_type), pointer :: US => NULL() ! A dimensional unit scaling type
  real, allocatable :: u(:,:,:), y2a(:,:), y2b(:,:), ya(:,:), yb(:,:)
  integer, parameter :: nn = 3000 ! The number of steps
  integer :: n

  call unit_no_scaling_init(US)
  allocate(u(0:nn,ni,nj), y2a(0:nn,2), y2b(0:nn,2), ya(0:nn,2), yb(0:nn,2))
  do n=0,nn ; u(n,:,:) = cos(2.0 * pi * n / 700.0) + (0.2 * sin(2.0 * pi * n / 90.0)) ; enddo
  call setup_filter(CS2, (/w_f, 2.5 * w_f/), (/alpha0, 0.9/))
  call run_filter(CS2, US, u, 1, y2a)
  call setup_filter(CS2, (/w_f, 2.5 * w_f/), (/alpha0, 0.9/))
  call run_filter(CS2, US, u, 2, y2b)
  call setup_filter(CSa, (/w_f/), (/alpha0/)) ; call run_filter(CSa, US, u, 1, ya)
  call setup_filter(CSb, (/2.5 * w_f/), (/0.9/)) ; call run_filter(CSb, US, u, 1, yb)
  call check_real(err, maxval(abs(y2a - ya)), 0.0, more="filter 1 alone vs together", thr=0.0)
  call collect_error(error, err)
  call check_real(err, maxval(abs(y2b - yb)), 0.0, more="filter 2 alone vs together", thr=0.0)
  call collect_error(error, err)
  call check(err, maxval(abs(y2a - y2b)) > 1.0e-3, "the two filters should give different outputs")
  call collect_error(error, err)
  call unit_scaling_end(US)
end subroutine test_filters_independent

!> Filt_accum returns a pointer to the filter output held in the control structure.
subroutine test_pointer(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(Filter_CS), target :: CS ! The filter
  type(unit_scale_type), pointer :: US => NULL() ! A dimensional unit scaling type
  real, dimension(:,:,:), pointer :: u1 => NULL() ! The output [A]
  real :: u(ni,nj) ! The input [A]

  call unit_no_scaling_init(US)
  call setup_filter(CS, (/w_f/), (/alpha0/))
  u = 1.0
  call Filt_accum(u, u1, set_time(0), US, CS)
  call Filt_accum(u, u1, set_time(3), US, CS)
  call check(err, associated(u1, CS%u1), "u1 is not associated with the filter state") ; call collect_error(error, err)
  call check_real(err, u1(1,1,1), CS%u1(1,1,1), more="values", thr=0.0) ; call collect_error(error, err)
  call unit_scaling_end(US)
end subroutine test_pointer

end module MOM_streaming_filter_tests
