! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the online least-squares harmonic analysis in MOM_harmonic_analysis.
!!
!! HA_accum accumulates the normal equations (F'F) x = F'd of a least-squares fit of the series d(t) to the basis
!! {1, fn_k cos(w_k t + p_k + u_k), fn_k sin(w_k t + p_k + u_k)}, and HA_solver solves them by Cholesky
!! decomposition.  The tests exercise these two routines directly on synthetic signals made from the same basis,
!! for which the least-squares solution is the exact set of coefficients, so no output file or grid is needed.
!! The accumulation stops short of HA_write because the end of the analysis window is placed far beyond the data.
module MOM_harmonic_analysis_tests

use MOM_grid, only : ocean_grid_type
use MOM_harmonic_analysis, only : HA_accum, HA_register, HA_solver, harmonic_analysis_CS, HA_type
use MOM_time_manager, only : time_type, set_time
use MOM_tidal_forcing, only : tidal_frequency
use MOM_unit_scaling, only : unit_scale_type, unit_no_scaling_init, unit_scaling_end
use MOM_testdrive_utils, only : check_real, check_real_array, collect_error
use testdrive, only : check, error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

real, parameter :: pi = 4.0 * atan(1.0) !< The ratio of the circumference to the diameter of a circle [nondim]
real, parameter :: hour = 3600.0 !< The number of seconds in an hour [s]
real, parameter :: day = 86400.0 !< The number of seconds in a day [s]
integer, parameter :: ni = 2 !< The number of points in the first dimension of the test fields
integer, parameter :: nj = 3 !< The number of points in the second dimension of the test fields
real, parameter :: fit_tol = 1.0e-8 !< Tolerance on recovered coefficients of order 1 [A].  The error comes from
                                    !! round-off in the accumulated sums of ~1500 products of trigonometric
                                    !! functions whose arguments are up to ~1e3 rad (relative error ~1e-13),
                                    !! amplified by the condition number (~1e3) of the normal equations.

contains

!> Collect the harmonic analysis tests.
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("solver recovers a known SPD system", test_solver_spd), &
    new_unittest("solver uses only the lower triangle", test_solver_lower_only), &
    new_unittest("solver identity and diagonal systems", test_solver_diagonal), &
    new_unittest("register adds a field to the list", test_register), &
    new_unittest("FtF is orthogonal over whole periods", test_ftf_orthogonal), &
    new_unittest("FtF matches direct sums", test_ftf_direct), &
    new_unittest("fit recovers mean and constituents exactly", test_fit_exact), &
    new_unittest("constant field has no harmonics", test_constant), &
    new_unittest("fit with phase offsets and nodal factors", test_fit_nodal), &
    new_unittest("fit is independent of the analysis window", test_window_independent), &
    new_unittest("time shift rotates the coefficients", test_time_shift), &
    new_unittest("fit is linear in the data", test_linearity), &
    new_unittest("unfitted distant constituent has small effect", test_unfitted_far), &
    new_unittest("unfitted near constituent has larger effect", test_unfitted_near), &
    new_unittest("samples outside the window are ignored", test_window_ignored), &
    new_unittest("unregistered key is ignored", test_unregistered_key) ]
end subroutine collect_tests

!> Set up a control structure for nc constituents with the given frequencies, phases and nodal factors, with
!! the analysis window from t=0 to far in the future and the reference time at t=0.
subroutine setup_cs(CS, om, ph, fn, un, US)
  type(harmonic_analysis_CS), intent(out) :: CS !< The control structure to set up
  real, intent(in) :: om(:) !< Constituent frequencies [rad s-1]
  real, intent(in) :: ph(:) !< Constituent phases at t=0 [rad]
  real, intent(in) :: fn(:) !< Nodal amplitude factors [nondim]
  real, intent(in) :: un(:) !< Nodal phase shifts [rad]
  type(unit_scale_type), intent(in) :: US !< A dimensional unit scaling type
  ! Local variables
  integer :: nc ! The number of constituents

  nc = size(om)
  CS%nc = nc ; CS%length = 0
  CS%HAready = .true.
  allocate(CS%freq(nc), source=om)
  allocate(CS%phase0(nc), source=ph)
  allocate(CS%tide_fn(nc), source=fn)
  allocate(CS%tide_un(nc), source=un)
  allocate(CS%const_name(nc)) ; CS%const_name(:) = "XX"
  CS%US = US
  CS%time_ref = set_time(0)
  CS%time_start = set_time(0)
  CS%time_end = set_time(2000000000) ! Far beyond any data so HA_write is never reached
  allocate(CS%list) ; nullify(CS%list%next)
  call HA_register("ssh", "h", CS)
end subroutine setup_cs

!> The value of the synthetic signal at time t, built from the same basis as the least-squares fit.
real function signal(CS, t, m, a, b, xom, xamp)
  type(harmonic_analysis_CS), intent(in) :: CS !< The control structure with the constituent properties
  real, intent(in) :: t !< Time since the reference time [s]
  real, intent(in) :: m !< The mean [A]
  real, intent(in) :: a(:) !< The cosine coefficients [A]
  real, intent(in) :: b(:) !< The sine coefficients [A]
  real, optional, intent(in) :: xom !< Frequency of an extra unfitted cosine constituent [rad s-1]
  real, optional, intent(in) :: xamp !< Amplitude of the extra constituent [A]
  ! Local variables
  real :: arg ! The argument of the trigonometric functions [rad]
  integer :: k ! A constituent index

  signal = m
  do k=1,CS%nc
    arg = (CS%freq(k) * t) + (CS%phase0(k) + CS%tide_un(k))
    signal = signal + CS%tide_fn(k) * ((a(k) * cos(arg)) + (b(k) * sin(arg)))
  enddo
  if (present(xom)) signal = signal + (xamp * cos(xom * t))
end function signal

!> Feed nt samples of ssh(i,j,t) = pattern(i,j) * signal(t - tshift), at interval dtime starting at t0, to HA_accum
!! and return the fitted coefficients and the reference field.
subroutine accumulate(CS, G, t0, dtime, nt, m, a, b, x, ref, tshift, xom, xamp, scalef)
  type(harmonic_analysis_CS), intent(inout) :: CS !< The control structure
  type(ocean_grid_type), intent(in) :: G !< The (unused) grid
  real, intent(in) :: t0 !< The time of the first sample [s]
  real, intent(in) :: dtime !< The sampling interval [s]
  integer, intent(in) :: nt !< The number of samples
  real, intent(in) :: m !< The mean [A]
  real, intent(in) :: a(:) !< The cosine coefficients [A]
  real, intent(in) :: b(:) !< The sine coefficients [A]
  real, allocatable, intent(out) :: x(:,:,:) !< The fitted coefficients [A]
  real, allocatable, intent(out) :: ref(:,:) !< The reference field, the first sample [A]
  real, optional, intent(in) :: tshift !< A delay applied to the signal [s]
  real, optional, intent(in) :: xom !< Frequency of an extra unfitted constituent [rad s-1]
  real, optional, intent(in) :: xamp !< Amplitude of the extra constituent [A]
  real, optional, intent(in) :: scalef !< A factor multiplying the whole field [nondim]
  ! Local variables
  real :: data(ni,nj) ! The field passed to the accumulator [A]
  real :: pattern(ni,nj) ! The spatial pattern multiplying the signal [nondim]
  real :: t, sig, delay, sf ! A time [s], the signal value [A], the delay [s], the scale factor [nondim]
  integer :: i, j, n
  type(HA_type), pointer :: ha1 ! The accumulator of the field

  delay = 0.0 ; if (present(tshift)) delay = tshift
  sf = 1.0 ; if (present(scalef)) sf = scalef
  do j=1,nj ; do i=1,ni ; pattern(i,j) = 1.0 + (0.5 * i) + (0.25 * j) ; enddo ; enddo
  do n=0,nt-1
    t = t0 + (n * dtime)
    if (present(xom)) then
      sig = signal(CS, t - delay, m, a, b, xom, xamp)
    else
      sig = signal(CS, t - delay, m, a, b)
    endif
    data(:,:) = sf * pattern(:,:) * sig
    call HA_accum("ssh", data, set_time(nint(t)), G, CS)
  enddo
  ha1 => CS%list%this
  allocate(x(ni,nj,(2*CS%nc)+1))
  call HA_solver(ha1, CS%nc, ha1%FtF, x)
  allocate(ref(ni,nj)) ; ref(:,:) = ha1%ref(:,:)
end subroutine accumulate

!> Return the normal pattern(i,j) used by accumulate
real function pat(i, j)
  integer, intent(in) :: i !< First index
  integer, intent(in) :: j !< Second index
  pat = 1.0 + (0.5 * i) + (0.25 * j)
end function pat

!> Check that the fitted coefficients x equal pattern * (m, a, b), where the mean is checked after the reference
!! field is added back as HA_write does.
subroutine check_coeffs(error, x, ref, m, a, b, tol, label)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures
  real, intent(in) :: x(:,:,:) !< The fitted coefficients [A]
  real, intent(in) :: ref(:,:) !< The reference field [A]
  real, intent(in) :: m !< The expected mean [A]
  real, intent(in) :: a(:) !< The expected cosine coefficients [A]
  real, intent(in) :: b(:) !< The expected sine coefficients [A]
  real, intent(in) :: tol !< The tolerance [A]
  character(len=*), intent(in) :: label !< A label for failure messages
  ! Local variables
  type(error_type), allocatable :: err ! The result of a single check
  integer :: i, j, k
  character(len=40) :: pt

  do j=1,nj ; do i=1,ni
    write(pt,'(a,i0,a,i0)') " point ", i, ",", j
    call check_real(err, x(i,j,1) + ref(i,j), pat(i,j) * m, more=label//pt//" mean", thr=tol)
    call collect_error(error, err)
    do k=1,size(a)
      call check_real(err, x(i,j,2*k), pat(i,j) * a(k), more=label//pt//" cos coefficient", thr=tol)
      call collect_error(error, err)
      call check_real(err, x(i,j,(2*k)+1), pat(i,j) * b(k), more=label//pt//" sin coefficient", thr=tol)
      call collect_error(error, err)
    enddo
  enddo ; enddo
end subroutine check_coeffs

!> A synthetic set of four principal constituents (M2, S2, K1, O1) with zero phases and no nodal terms.
subroutine four_constituents(CS, US)
  type(harmonic_analysis_CS), intent(out) :: CS !< The control structure
  type(unit_scale_type), intent(in) :: US !< A dimensional unit scaling type

  call setup_cs(CS, (/tidal_frequency("M2"), tidal_frequency("S2"), tidal_frequency("K1"), tidal_frequency("O1")/), &
                (/0.0, 0.0, 0.0, 0.0/), (/1.0, 1.0, 1.0, 1.0/), (/0.0, 0.0, 0.0, 0.0/), US)
end subroutine four_constituents

!> Cholesky solution of FtF x = FtSSH for an FtF = M'M built from a known matrix, with a known solution.
subroutine test_solver_spd(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(HA_type), pointer :: ha1 ! A field with the bounds and right hand side
  real :: M(7,5), FtF(5,5) ! A matrix of full column rank and F'F [nondim]
  real :: xt(5), x(2,2,5) ! The true solution and the solved one [A]
  integer :: i, j, k, nc

  nc = 2
  do j=1,5 ; do i=1,7 ; M(i,j) = cos(real((3*i) + (7*j))) + merge(2.0, 0.0, i == j) ; enddo ; enddo
  FtF = matmul(transpose(M), M)
  allocate(ha1)
  ha1%is = 1 ; ha1%ie = 2 ; ha1%js = 1 ; ha1%je = 2
  allocate(ha1%FtSSH(2,2,5))
  do j=1,2 ; do i=1,2
    do k=1,5 ; xt(k) = real(k) * (1.0 + (0.1 * i) - (0.2 * j)) ; enddo
    do k=1,5 ; ha1%FtSSH(i,j,k) = sum(FtF(k,:) * xt(:)) ; enddo
    ! Solve this point's own system by checking after the solve below
  enddo ; enddo
  call HA_solver(ha1, nc, FtF, x)
  do j=1,2 ; do i=1,2
    do k=1,5 ; xt(k) = real(k) * (1.0 + (0.1 * i) - (0.2 * j)) ; enddo
    ! The condition number of FtF is of order 1e2, and the round-off of the solve is ~1e-15 of the values (~10).
    call check_real_array(err, x(i,j,:), xt, more="SPD solution", thr=1.0e-11)
    call collect_error(error, err)
  enddo ; enddo
  deallocate(ha1%FtSSH) ; deallocate(ha1)
end subroutine test_solver_spd

!> Only the diagonal and the entries below it of FtF are read, as documented for HA_accum.
subroutine test_solver_lower_only(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(HA_type), pointer :: ha1 ! A field with the bounds and right hand side
  real :: FtF(3,3), FtFg(3,3) ! A symmetric positive definite matrix and a copy with a garbage upper triangle
  real :: xt(3), x(1,1,3) ! The true and solved solutions [A]
  integer :: k

  FtF = reshape((/4.0, 1.0, 0.5,  1.0, 3.0, -0.25,  0.5, -0.25, 2.0/), (/3,3/))
  FtFg = FtF
  FtFg(1,2) = 1.0e30 ; FtFg(1,3) = -7.0e29 ; FtFg(2,3) = 3.0e31
  xt = (/1.5, -2.0, 0.75/)
  allocate(ha1)
  ha1%is = 1 ; ha1%ie = 1 ; ha1%js = 1 ; ha1%je = 1
  allocate(ha1%FtSSH(1,1,3))
  do k=1,3 ; ha1%FtSSH(1,1,k) = sum(FtF(k,:) * xt(:)) ; enddo
  call HA_solver(ha1, 1, FtFg, x)
  ! Exact arithmetic is only perturbed by round-off of a few times 1e-16 for this well conditioned matrix.
  call check_real_array(err, x(1,1,:), xt, more="solution with garbage in the upper triangle", thr=1.0e-13)
  call collect_error(error, err)
  deallocate(ha1%FtSSH) ; deallocate(ha1)
end subroutine test_solver_lower_only

!> The identity matrix returns the right hand side and a diagonal one divides by the diagonal.
subroutine test_solver_diagonal(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(HA_type), pointer :: ha1 ! A field with the bounds and right hand side
  real :: FtF(5,5), x(2,1,5) ! The matrix and the solution [A]
  integer :: k

  allocate(ha1)
  ha1%is = 1 ; ha1%ie = 2 ; ha1%js = 1 ; ha1%je = 1
  allocate(ha1%FtSSH(2,1,5))
  do k=1,5 ; ha1%FtSSH(1,1,k) = real(k) - 3.0 ; ha1%FtSSH(2,1,k) = 0.1 * k ; enddo
  FtF = 0.0 ; do k=1,5 ; FtF(k,k) = 1.0 ; enddo
  call HA_solver(ha1, 2, FtF, x)
  call check_real_array(err, x(1,1,:), ha1%FtSSH(1,1,:), more="identity, point 1", thr=0.0)
  call collect_error(error, err)
  call check_real_array(err, x(2,1,:), ha1%FtSSH(2,1,:), more="identity, point 2", thr=0.0)
  call collect_error(error, err)

  do k=1,5 ; FtF(k,k) = real(k * k) ; enddo
  call HA_solver(ha1, 2, FtF, x)
  do k=1,5
    ! sqrt(k^2)^2 differs from k^2 by at most a couple of ulp, so the quotient is accurate to ~1e-15 relative.
    call check_real(err, x(1,1,k), (real(k) - 3.0) / real(k * k), more="diagonal system, point 1", thr=1.0e-14)
    call collect_error(error, err)
    call check_real(err, x(2,1,k), (0.1 * k) / real(k * k), more="diagonal system, point 2", thr=1.0e-14)
    call collect_error(error, err)
  enddo
  deallocate(ha1%FtSSH) ; deallocate(ha1)
end subroutine test_solver_diagonal

!> Registering a field makes it the head of the list and increments the field count.
subroutine test_register(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(harmonic_analysis_CS) :: CS ! The control structure
  type(unit_scale_type), pointer :: US => NULL() ! A dimensional unit scaling type

  call unit_no_scaling_init(US)
  call setup_cs(CS, (/1.0e-4/), (/0.0/), (/1.0/), (/0.0/), US)
  call check(err, CS%length, 1) ; call collect_error(error, err)
  call check(err, trim(CS%list%this%key) == "ssh") ; call collect_error(error, err)
  call check(err, CS%list%this%grid == "h") ; call collect_error(error, err)
  call HA_register("ubt", "u", CS)
  call check(err, CS%length, 2) ; call collect_error(error, err)
  call check(err, trim(CS%list%this%key) == "ubt") ; call collect_error(error, err)
  call check(err, trim(CS%list%next%this%key) == "ssh") ; call collect_error(error, err)
  CS%HAready = .false.
  call HA_register("vbt", "v", CS)
  call check(err, CS%length, 2) ; call collect_error(error, err) ! No registration if the analysis is not ready
  call unit_scaling_end(US)
end subroutine test_register

!> Over a whole number of periods of one constituent the basis functions 1, cos and sin are orthogonal and
!! the squared norms of cos and sin are N/2.
subroutine test_ftf_orthogonal(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(harmonic_analysis_CS) :: CS ! The control structure
  type(ocean_grid_type) :: G ! The unused grid
  type(unit_scale_type), pointer :: US => NULL() ! A dimensional unit scaling type
  real, allocatable :: x(:,:,:), ref(:,:) ! Fitted coefficients and reference [A]
  integer :: nt ! The number of samples

  call unit_no_scaling_init(US)
  ! A 12 hour period sampled hourly gives 12 samples per period; 8 periods give 96 samples.
  call setup_cs(CS, (/2.0 * pi / (12.0 * hour)/), (/0.0/), (/1.0/), (/0.0/), US)
  nt = 96
  call accumulate(CS, G, 0.0, hour, nt, 1.0, (/1.0/), (/1.0/), x, ref)
  ! The sums of sines and cosines over whole periods vanish to ~1e-15 per term.
  call check_real(err, CS%list%this%FtF(1,1), real(nt), more="FtF(1,1) = N", thr=0.0)
  call collect_error(error, err)
  call check_real(err, CS%list%this%FtF(2,1), 0.0, more="sum cos", thr=1.0e-12) ; call collect_error(error, err)
  call check_real(err, CS%list%this%FtF(3,1), 0.0, more="sum sin", thr=1.0e-12) ; call collect_error(error, err)
  call check_real(err, CS%list%this%FtF(2,2), real(nt) / 2.0, more="sum cos^2", thr=1.0e-12)
  call collect_error(error, err)
  call check_real(err, CS%list%this%FtF(3,3), real(nt) / 2.0, more="sum sin^2", thr=1.0e-12)
  call collect_error(error, err)
  call check_real(err, CS%list%this%FtF(3,2), 0.0, more="sum sin*cos", thr=1.0e-12)
  call collect_error(error, err)
  call unit_scaling_end(US)
end subroutine test_ftf_orthogonal

!> The accumulated FtF equals the lower triangle of the sums of products computed independently.  (The upper
!! triangle is not used by the solver, and the cos-sin product of each constituent is accumulated above the diagonal
!! as well as below it, so only the lower triangle is checked.)
subroutine test_ftf_direct(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(harmonic_analysis_CS) :: CS ! The control structure
  type(ocean_grid_type) :: G ! The unused grid
  type(unit_scale_type), pointer :: US => NULL() ! A dimensional unit scaling type
  real, allocatable :: x(:,:,:), ref(:,:) ! Fitted coefficients and reference [A]
  real :: F(5), expected(5,5) ! One row of the basis functions and the expected FtF [nondim]
  real :: t, arg ! The time [s] and the argument [rad]
  integer :: n, nt, r, c, k
  character(len=40) :: lbl

  call unit_no_scaling_init(US)
  call setup_cs(CS, (/tidal_frequency("M2"), tidal_frequency("K1")/), (/0.3, -1.1/), (/0.95, 1.07/), &
                (/0.05, -0.2/), US)
  nt = 200
  call accumulate(CS, G, 5.0 * hour, 1.5 * hour, nt, 0.5, (/1.0, 0.5/), (/0.2, -0.4/), x, ref)
  expected = 0.0
  do n=0,nt-1
    t = (5.0 * hour) + (n * 1.5 * hour)
    F(1) = 1.0
    do k=1,2
      arg = (CS%freq(k) * t) + (CS%phase0(k) + CS%tide_un(k))
      F((2*k)) = CS%tide_fn(k) * cos(arg) ; F((2*k)+1) = CS%tide_fn(k) * sin(arg)
    enddo
    do r=1,5 ; do c=1,r ; expected(r,c) = expected(r,c) + (F(r) * F(c)) ; enddo ; enddo
  enddo
  do r=1,5 ; do c=1,r
    write(lbl,'(a,i0,a,i0,a)') "FtF(", r, ",", c, ")"
    ! The same products are summed, so the difference is only the rounding of the sum (~1e-14 of 200).
    call check_real(err, CS%list%this%FtF(r,c), expected(r,c), more=trim(lbl), thr=1.0e-11)
    call collect_error(error, err)
  enddo ; enddo
  call unit_scaling_end(US)
end subroutine test_ftf_direct

!> A signal made of a mean and cosines and sines at the fitted frequencies over many periods is recovered exactly.
subroutine test_fit_exact(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(harmonic_analysis_CS) :: CS ! The control structure
  type(ocean_grid_type) :: G ! The unused grid
  type(unit_scale_type), pointer :: US => NULL() ! A dimensional unit scaling type
  real, allocatable :: x(:,:,:), ref(:,:) ! Fitted coefficients and reference [A]
  real :: a(4), b(4) ! The coefficients [A]

  call unit_no_scaling_init(US)
  call four_constituents(CS, US)
  a = (/1.0, -0.4, 0.3, 0.12/) ; b = (/-0.5, 0.7, 0.25, -0.35/)
  ! 60 days sampled hourly
  call accumulate(CS, G, 0.0, hour, 1440, 2.5, a, b, x, ref)
  call check_coeffs(error, x, ref, 2.5, a, b, fit_tol, "M2,S2,K1,O1 + mean")
  call unit_scaling_end(US)
end subroutine test_fit_exact

!> A constant field has a zero fit of all constituents and a mean equal to the constant.
subroutine test_constant(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(harmonic_analysis_CS) :: CS ! The control structure
  type(ocean_grid_type) :: G ! The unused grid
  type(unit_scale_type), pointer :: US => NULL() ! A dimensional unit scaling type
  real, allocatable :: x(:,:,:), ref(:,:) ! Fitted coefficients and reference [A]
  real :: z(4) ! Zero coefficients [A]

  call unit_no_scaling_init(US)
  call four_constituents(CS, US)
  z = 0.0
  call accumulate(CS, G, 0.0, hour, 1440, 7.0, z, z, x, ref)
  ! The data minus the reference is exactly zero, so the fit is exactly zero.
  call check_coeffs(error, x, ref, 7.0, z, z, 0.0, "constant field")
  call unit_scaling_end(US)
end subroutine test_constant

!> Nonzero equilibrium phases and nodal amplitude and phase factors are part of the basis.
subroutine test_fit_nodal(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(harmonic_analysis_CS) :: CS ! The control structure
  type(ocean_grid_type) :: G ! The unused grid
  type(unit_scale_type), pointer :: US => NULL() ! A dimensional unit scaling type
  real, allocatable :: x(:,:,:), ref(:,:) ! Fitted coefficients and reference [A]
  real :: a(3), b(3) ! The coefficients [A]

  call unit_no_scaling_init(US)
  call setup_cs(CS, (/tidal_frequency("M2"), tidal_frequency("K1"), tidal_frequency("O1")/), &
                (/2.0, -0.7, 4.1/), (/0.963, 1.12, 1.05/), (/-0.036, 0.15, 0.19/), US)
  a = (/1.2, 0.3, -0.6/) ; b = (/0.4, -0.8, 0.5/)
  call accumulate(CS, G, 0.0, hour, 1440, -1.0, a, b, x, ref)
  call check_coeffs(error, x, ref, -1.0, a, b, fit_tol, "phases and nodal factors")
  call unit_scaling_end(US)
end subroutine test_fit_nodal

!> The recovered coefficients do not depend on when the analysis window starts, how long it is, or the sampling
!! interval, provided that the signal is in the span of the basis.
subroutine test_window_independent(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(harmonic_analysis_CS) :: CS ! The control structure
  type(ocean_grid_type) :: G ! The unused grid
  type(unit_scale_type), pointer :: US => NULL() ! A dimensional unit scaling type
  real, allocatable :: x(:,:,:), ref(:,:) ! Fitted coefficients and reference [A]
  real :: a(4), b(4) ! The coefficients [A]
  real :: t0(3), dts(3) ! The start times [s] and sampling intervals [s]
  integer :: nts(3), w
  character(len=40) :: lbl

  call unit_no_scaling_init(US)
  a = (/1.0, -0.4, 0.3, 0.12/) ; b = (/-0.5, 0.7, 0.25, -0.35/)
  t0 = (/0.0, 123.0 * day, 777.0 * day + 1800.0/) ; dts = (/hour, 2.0 * hour, 1800.0/)
  nts = (/1000, 700, 2500/)
  do w=1,3
    call four_constituents(CS, US)
    call accumulate(CS, G, t0(w), dts(w), nts(w), 0.75, a, b, x, ref)
    write(lbl,'(a,i0)') "window ", w
    ! Sample times reach 1e8 s (arguments ~1e4 rad, absolute error ~1e-12), so loosen the tolerance by 10.
    call check_coeffs(error, x, ref, 0.75, a, b, 10.0 * fit_tol, trim(lbl))
  enddo
  call unit_scaling_end(US)
end subroutine test_window_independent

!> A signal delayed by tau has the same amplitude and the coefficients of each constituent are rotated by w*tau.
subroutine test_time_shift(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(harmonic_analysis_CS) :: CS ! The control structure
  type(ocean_grid_type) :: G ! The unused grid
  type(unit_scale_type), pointer :: US => NULL() ! A dimensional unit scaling type
  real, allocatable :: x(:,:,:), ref(:,:) ! Fitted coefficients and reference [A]
  real :: a(4), b(4), a2(4), b2(4) ! The original and expected rotated coefficients [A]
  real :: tau, delta ! The delay [s] and the phase rotation [rad]
  integer :: k

  call unit_no_scaling_init(US)
  a = (/1.0, -0.4, 0.3, 0.12/) ; b = (/-0.5, 0.7, 0.25, -0.35/)
  tau = 3.7 * hour
  call four_constituents(CS, US)
  do k=1,4
    delta = CS%freq(k) * tau
    a2(k) = (a(k) * cos(delta)) - (b(k) * sin(delta))
    b2(k) = (a(k) * sin(delta)) + (b(k) * cos(delta))
  enddo
  call accumulate(CS, G, 0.0, hour, 1440, 0.0, a, b, x, ref, tshift=tau)
  call check_coeffs(error, x, ref, 0.0, a2, b2, fit_tol, "rotated coefficients")
  do k=1,4
    call check_real(err, hypot(x(1,1,2*k), x(1,1,(2*k)+1)) / pat(1,1), hypot(a(k), b(k)), &
                    more="amplitude is unchanged by a delay", thr=fit_tol)
    call collect_error(error, err)
  enddo
  call unit_scaling_end(US)
end subroutine test_time_shift

!> Fitting a linear combination of two signals gives the same combination of the fits.
subroutine test_linearity(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(harmonic_analysis_CS) :: CS1, CS2, CS3 ! The control structures
  type(ocean_grid_type) :: G ! The unused grid
  type(unit_scale_type), pointer :: US => NULL() ! A dimensional unit scaling type
  real, allocatable :: x1(:,:,:), x2(:,:,:), x3(:,:,:), r1(:,:), r2(:,:), r3(:,:) ! Fits and references [A]
  real :: a(4), b(4), a2(4), b2(4) ! Coefficients [A]
  real :: xom ! The frequency of an unfitted constituent [rad s-1]
  integer :: k

  call unit_no_scaling_init(US)
  a = (/1.0, -0.4, 0.3, 0.12/) ; b = (/-0.5, 0.7, 0.25, -0.35/)
  a2 = (/0.2, 0.9, -0.1, 0.6/) ; b2 = (/0.3, -0.2, 0.8, 0.1/)
  xom = tidal_frequency("N2") ! An unfitted constituent, so that the fits are least-squares fits to non-basis data
  call four_constituents(CS1, US) ; call four_constituents(CS2, US) ; call four_constituents(CS3, US)
  call accumulate(CS1, G, 0.0, hour, 800, 1.0, a, b, x1, r1, xom=xom, xamp=0.3)
  call accumulate(CS2, G, 0.0, hour, 800, -2.0, a2, b2, x2, r2, xom=xom, xamp=-0.5)
  ! 2.5 * (first field) - 1.5 * (second field), built from data scaled by the factors: the signal is linear in
  ! (m, a, b, xamp), so sum the signals with the combined parameters.
  call accumulate(CS3, G, 0.0, hour, 800, (2.5 * 1.0) + (-1.5 * -2.0), (2.5 * a) - (1.5 * a2), &
                  (2.5 * b) - (1.5 * b2), x3, r3, xom=xom, xamp=(2.5 * 0.3) - (1.5 * -0.5))
  ! The mean is x(:,:,1) + ref, and the reference is also linear in the data, so compare x(:,:,1) directly.
  do k=1,9
    ! Round-off of the accumulation and solve, amplified by the condition number (see fit_tol).
    call check_real_array(err, reshape(x3(:,:,k) - ((2.5 * x1(:,:,k)) - (1.5 * x2(:,:,k))), (/ni*nj/)), &
                          (/(0.0, k=1,ni*nj)/), more="linear combination of fits", thr=fit_tol)
    call collect_error(error, err)
  enddo
  call unit_scaling_end(US)
end subroutine test_linearity

!> An unfitted constituent far in frequency from all fitted ones has only a small effect on the fit.
subroutine test_unfitted_far(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(harmonic_analysis_CS) :: CS ! The control structure
  type(ocean_grid_type) :: G ! The unused grid
  type(unit_scale_type), pointer :: US => NULL() ! A dimensional unit scaling type
  real, allocatable :: x(:,:,:), ref(:,:) ! Fitted coefficients and reference [A]
  real :: a(4), b(4) ! The coefficients [A]
  real :: amp, errmax ! The unfitted amplitude and the largest coefficient error [A]
  integer :: i, j, k

  call unit_no_scaling_init(US)
  a = (/1.0, -0.4, 0.3, 0.12/) ; b = (/-0.5, 0.7, 0.25, -0.35/)
  amp = 0.5
  call four_constituents(CS, US)
  ! An M4 signal (twice the M2 frequency) is separated by at least 0.8e-4 rad/s from every fitted frequency, which
  ! is over 100 times the resolution 2*pi/T of the 60 day window, so its leakage into any coefficient is only
  ! a fraction of 1/(w T) ~ 1e-3 of its amplitude (measured: 1.6e-3).
  call accumulate(CS, G, 0.0, hour, 1440, 0.0, a, b, x, ref, xom=2.0 * tidal_frequency("M2"), xamp=amp)
  errmax = 0.0
  do k=2,9 ; do j=1,nj ; do i=1,ni
    errmax = max(errmax, abs(x(i,j,k) - (pat(i,j) * merge(a(k/2), b(k/2), mod(k,2) == 0))) / pat(i,j))
  enddo ; enddo ; enddo
  write(*,'(a,es10.3)') "  [far unfitted] max coefficient error / amplitude = ", errmax / amp
  call check(err, errmax < 0.005 * amp, "far unfitted constituent changed a coefficient by more than 0.5% of its " // &
             "amplitude") ; call collect_error(error, err)
  call unit_scaling_end(US)
end subroutine test_unfitted_far

!> An unfitted constituent close to a fitted one (N2 near M2) leaks far more than a distant one.
subroutine test_unfitted_near(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(harmonic_analysis_CS) :: CS ! The control structure
  type(ocean_grid_type) :: G ! The unused grid
  type(unit_scale_type), pointer :: US => NULL() ! A dimensional unit scaling type
  real, allocatable :: x(:,:,:), ref(:,:) ! Fitted coefficients and reference [A]
  real :: a(4), b(4) ! The coefficients [A]
  real :: amp, errnear, errfar ! The unfitted amplitude and the M2 coefficient errors [A]

  call unit_no_scaling_init(US)
  a = (/1.0, -0.4, 0.3, 0.12/) ; b = (/-0.5, 0.7, 0.25, -0.35/)
  amp = 0.5
  call four_constituents(CS, US)
  call accumulate(CS, G, 0.0, hour, 1440, 0.0, a, b, x, ref, xom=tidal_frequency("N2"), xamp=amp)
  errnear = hypot(x(1,1,2) - (pat(1,1) * a(1)), x(1,1,3) - (pat(1,1) * b(1))) / pat(1,1)
  call four_constituents(CS, US)
  call accumulate(CS, G, 0.0, hour, 1440, 0.0, a, b, x, ref, xom=2.0 * tidal_frequency("M2"), xamp=amp)
  errfar = hypot(x(1,1,2) - (pat(1,1) * a(1)), x(1,1,3) - (pat(1,1) * b(1))) / pat(1,1)
  write(*,'(a,2es10.3)') "  [N2 vs M4 unfitted] M2 error / amplitude = ", errnear / amp, errfar / amp
  call check(err, errnear > 10.0 * errfar, "N2 (unfitted, near M2) should perturb M2 more than 10 times as much as M4")
  call collect_error(error, err)
  call unit_scaling_end(US)
end subroutine test_unfitted_near

!> Samples before the start or after the end of the window, and when analysis is disabled, change nothing.
subroutine test_window_ignored(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(harmonic_analysis_CS) :: CS ! The control structure
  type(ocean_grid_type) :: G ! The unused grid
  type(unit_scale_type), pointer :: US => NULL() ! A dimensional unit scaling type
  real :: data(ni,nj) ! The field [A]
  real :: ftf11 ! The accumulated number of samples [nondim]

  call unit_no_scaling_init(US)
  call four_constituents(CS, US)
  CS%time_start = set_time(10 * 3600) ; CS%time_end = set_time(20 * 3600)
  data = 1.0
  call HA_accum("ssh", data, set_time(5 * 3600), G, CS)
  call check(err, .not.allocated(CS%list%this%FtF), "accumulated a sample before the window start")
  call collect_error(error, err)
  call HA_accum("ssh", data, set_time(10 * 3600), G, CS)
  call HA_accum("ssh", data, set_time(12 * 3600), G, CS)
  call HA_accum("ssh", data, set_time(14 * 3600), G, CS)
  ftf11 = CS%list%this%FtF(1,1)
  call check_real(err, ftf11, 3.0, more="three samples in the window", thr=0.0) ; call collect_error(error, err)
  call HA_accum("ssh", data, set_time(21 * 3600), G, CS) ! After the end
  call check_real(err, CS%list%this%FtF(1,1), 3.0, more="sample after the window", thr=0.0)
  call collect_error(error, err)
  CS%HAready = .false.
  call HA_accum("ssh", data, set_time(15 * 3600), G, CS)
  call check_real(err, CS%list%this%FtF(1,1), 3.0, more="analysis disabled", thr=0.0) ; call collect_error(error, err)
  call unit_scaling_end(US)
end subroutine test_window_ignored

!> A field whose key was not registered is not accumulated and does not disturb registered fields.
subroutine test_unregistered_key(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(harmonic_analysis_CS) :: CS ! The control structure
  type(ocean_grid_type) :: G ! The unused grid
  type(unit_scale_type), pointer :: US => NULL() ! A dimensional unit scaling type
  real :: data(ni,nj) ! The field [A]

  call unit_no_scaling_init(US)
  call four_constituents(CS, US)
  data = 1.0
  call HA_accum("bsl", data, set_time(3600), G, CS)
  call check(err, .not.allocated(CS%list%this%FtF), "accumulated an unregistered key")
  call collect_error(error, err)
  call HA_accum("ssh", data, set_time(3600), G, CS)
  call HA_accum("bsl", data, set_time(7200), G, CS)
  call check_real(err, CS%list%this%FtF(1,1), 1.0, more="only the registered field is accumulated", thr=0.0)
  call collect_error(error, err)
  call unit_scaling_end(US)
end subroutine test_unregistered_key

end module MOM_harmonic_analysis_tests
