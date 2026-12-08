! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Timing tests for reproducible exponential, logarithm, and degree trigonometry.
program time_MOM_intrinsic_functions

use, intrinsic :: iso_fortran_env, only : int64, real64
use MOM_intrinsic_functions, only : exp_repro, log_repro
use MOM_intrinsic_functions, only : sind_repro, cosd_repro, sincosd_repro

implicit none

integer, parameter :: npts = 100000
  !< Number of test points
integer, parameter :: niter = 200
  !< Number of timing iterations
real, parameter :: xmin = -10.
  !< Minimum x value [nondim]
real, parameter :: xmax = 10.
  !< Maximum x value [nondim]

real, allocatable :: x(:), x_log(:)
  ! Normal and log-distributed sample grids [nondim]
real, allocatable :: val(:)
  ! Function evaluations along sample grids [nondim]
integer(kind=int64) :: c1, c2
  ! Clock cycle measurements
integer(kind=int64) :: count_rate
  ! Clock cycles per second
real(kind=real64) :: t_cycle
  ! Nanoseconds per nominal clock cycle [wall-clock nanoseconds]
real(kind=real64) :: t_exp, t_exp_repro
  ! exp() evaluation time per loop iteration [wall-clock nanoseconds]
real(kind=real64) :: t_log, t_log_repro
  ! log() evaluation time per loop iteration [wall-clock nanoseconds]
real(kind=real64) :: t_scalar_baseline
  ! Scalar baseline time per iteration [wall-clock nanoseconds]
real(kind=real64) :: t_exp_scalar, t_exp_repro_scalar
  ! exp() evaluation time per scalar loop iteration [wall-clock nanoseconds]
real(kind=real64) :: t_log_scalar, t_log_repro_scalar
  ! exp() evaluation time per scalar loop iteration [wall-clock nanoseconds]
real :: I_npts
  ! Bit-reproducible 1/dx used in sample grid generation [nondim]
real, volatile :: scalar_x, scalar_val
  ! Unused summations, to preserve loops during optimization [nondim]
integer :: i, j

call system_clock(count_rate=count_rate)
t_cycle = 1e9 / real(count_rate, real64)

allocate(x(npts), x_log(npts), val(npts))
I_npts = 1. / (npts - 1)
do i = 1, npts
  x(i) = xmin + (i - 1) * ((xmax - xmin) * I_npts)
  x_log(i) = exp(x(i))
enddo

print '("=== MOM_intrinsic_functions timing ===")'
print '("npts = ", i0, ", niter = ", i0)', npts, niter
print '("x range: [", f6.1, ", ", f6.1, "]")', xmin, xmax
print '("log input range: [exp(", f6.1, "), exp(", f6.1, ")]")', xmin, xmax
print *

! Warm-up and time intrinsic exp()
do j = 1, 3
  val = exp(x)
  if (val(1) < 0.) val(1) = 0.
enddo
call system_clock(count=c1)
do j = 1, niter
  val = exp(x)
  if (val(1) < 0.) val(1) = 0.
enddo
call system_clock(count=c2)
t_exp = real(c2 - c1, real64) * t_cycle / (niter * npts)

print '("exp() time/elem:", t30, f8.2, " ns")', t_exp
print '("  sum (to prevent elision):", t30, ES12.5)', sum(val)

! Warm-up and time exp_repro()
do j = 1, 3
  val = exp_repro(x)
  if (val(1) < 0.) val(1) = 0.
enddo
call system_clock(count=c1)
do j = 1, niter
  val = exp_repro(x)
  if (val(1) < 0.) val(1) = 0.
enddo
call system_clock(count=c2)
t_exp_repro = real(c2 - c1, real64) * t_cycle / (niter * npts)

print '("exp_repro() time/elem:", t30, f8.2, " ns")', t_exp_repro
print '("  sum (to prevent elision):", t30, ES12.5)', sum(val)

print *
print '("slowdown factor:", t30, f8.2, "x")', t_exp_repro / t_exp

print *

! Warm-up and time intrinsic log()
do j = 1, 3
  val = log(x_log)
  if (val(1) > huge(val(1))) val(1) = 0.
enddo
call system_clock(count=c1)
do j = 1, niter
  val = log(x_log)
  if (val(1) > huge(val(1))) val(1) = 0.
enddo
call system_clock(count=c2)
t_log = real(c2 - c1, real64) * t_cycle / (niter * npts)

print '("log() time/elem:", t30, f8.2, " ns")', t_log
print '("  sum (to prevent elision):", t30, ES12.5)', sum(val)

! Warm-up and time log_repro()
do j = 1, 3
  val = log_repro(x_log)
  if (val(1) > huge(val(1))) val(1) = 0.
enddo
call system_clock(count=c1)
do j = 1, niter
  val = log_repro(x_log)
  if (val(1) > huge(val(1))) val(1) = 0.
enddo
call system_clock(count=c2)
t_log_repro = real(c2 - c1, real64) * t_cycle / (niter * npts)

print '("log_repro() time/elem:", t30, f8.2, " ns")', t_log_repro
print '("  sum (to prevent elision):", t30, ES12.5)', sum(val)

print *
print '("log slowdown factor:", t30, f8.2, "x")', t_log_repro / t_log

print *
print '("=== scalar loop-carried timing ===")'

! Warm-up and time a scalar dependency chain without exp().
! This gives an approximate loop overhead for interpreting the scalar timings.
do j = 1, 3
  scalar_x = 0.125
  do i = 1, npts
    scalar_val = 1. + scalar_x
    scalar_x = scalar_x + (1.e-7 * (scalar_val - 1.))
    if (scalar_x > 0.5) scalar_x = scalar_x - 1.
  enddo
enddo

call system_clock(count=c1)
do j = 1, niter
  scalar_x = 0.125
  do i = 1, npts
    scalar_val = 1. + scalar_x
    scalar_x = scalar_x + (1.e-7 * (scalar_val - 1.))
    if (scalar_x > 0.5) scalar_x = scalar_x - 1.
  enddo
enddo
call system_clock(count=c2)
t_scalar_baseline = real(c2 - c1, real64) * t_cycle / (niter * npts)

print '("baseline scalar time/call:", t30, f8.2, " ns")', t_scalar_baseline
print '("  final scalar value:", t30, ES12.5)', scalar_val

! Warm-up and time intrinsic exp() in a scalar loop with a carried dependency.
! This prevents the loop from being converted into independent vector lanes.
do j = 1, 3
  scalar_x = 0.125
  do i = 1, npts
    scalar_val = exp(scalar_x)
    scalar_x = scalar_x + (1.e-7 * (scalar_val - 1.))
    if (scalar_x > 0.5) scalar_x = scalar_x - 1.
  enddo
enddo

call system_clock(count=c1)
do j = 1, niter
  scalar_x = 0.125
  do i = 1, npts
    scalar_val = exp(scalar_x)
    scalar_x = scalar_x + (1.e-7 * (scalar_val - 1.))
    if (scalar_x > 0.5) scalar_x = scalar_x - 1.
  enddo
enddo
call system_clock(count=c2)
t_exp_scalar = real(c2 - c1, real64) * t_cycle / (niter * npts)

print '("exp() scalar time/call:", t30, f8.2, " ns")', t_exp_scalar
print '("  final scalar value:", t30, ES12.5)', scalar_val

! Warm-up and time exp_repro() in the same scalar loop pattern.
do j = 1, 3
  scalar_x = 0.125
  do i = 1, npts
    scalar_val = exp_repro(scalar_x)
    scalar_x = scalar_x + (1.e-7 * (scalar_val - 1.))
    if (scalar_x > 0.5) scalar_x = scalar_x - 1.
  enddo
enddo

call system_clock(count=c1)
do j = 1, niter
  scalar_x = 0.125
  do i = 1, npts
    scalar_val = exp_repro(scalar_x)
    scalar_x = scalar_x + (1.e-7 * (scalar_val - 1.))
    if (scalar_x > 0.5) scalar_x = scalar_x - 1.
  enddo
enddo
call system_clock(count=c2)
t_exp_repro_scalar = real(c2 - c1, real64) * t_cycle / (niter * npts)

print '("exp_repro() scalar time/call:", t30, f8.2, " ns")', t_exp_repro_scalar
print '("  final scalar value:", t30, ES12.5)', scalar_val

print *
print '("scalar slowdown factor:", t30, f8.2, "x")', &
    t_exp_repro_scalar / t_exp_scalar
print '("exp() minus baseline:", t30, f8.2, " ns")', &
    t_exp_scalar - t_scalar_baseline
print '("exp_repro() minus baseline:", t30, f8.2, " ns")', &
    t_exp_repro_scalar - t_scalar_baseline
print '("adjusted slowdown factor:", t30, f8.2, "x")', &
    (t_exp_repro_scalar - t_scalar_baseline) &
      / (t_exp_scalar - t_scalar_baseline)

print *
print '("=== scalar log loop-carried timing ===")'

! Warm-up and time intrinsic log() in a scalar loop with a carried dependency.
do j = 1, 3
  scalar_x = 1.125
  do i = 1, npts
    scalar_val = log(scalar_x)
    scalar_x = scalar_x + (1.e-7 * scalar_val)
    if (scalar_x > 1.5) scalar_x = scalar_x - 0.5
  enddo
enddo

call system_clock(count=c1)
do j = 1, niter
  scalar_x = 1.125
  do i = 1, npts
    scalar_val = log(scalar_x)
    scalar_x = scalar_x + (1.e-7 * scalar_val)
    if (scalar_x > 1.5) scalar_x = scalar_x - 0.5
  enddo
enddo
call system_clock(count=c2)
t_log_scalar = real(c2 - c1, real64) * t_cycle / (niter * npts)

print '("log() scalar time/call:", t30, f8.2, " ns")', t_log_scalar
print '("  final scalar value:", t30, ES12.5)', scalar_val

! Warm-up and time log_repro() in the same scalar loop pattern.
do j = 1, 3
  scalar_x = 1.125
  do i = 1, npts
    scalar_val = log_repro(scalar_x)
    scalar_x = scalar_x + (1.e-7 * scalar_val)
    if (scalar_x > 1.5) scalar_x = scalar_x - 0.5
  enddo
enddo

call system_clock(count=c1)
do j = 1, niter
  scalar_x = 1.125
  do i = 1, npts
    scalar_val = log_repro(scalar_x)
    scalar_x = scalar_x + (1.e-7 * scalar_val)
    if (scalar_x > 1.5) scalar_x = scalar_x - 0.5
  enddo
enddo
call system_clock(count=c2)
t_log_repro_scalar = real(c2 - c1, real64) * t_cycle / (niter * npts)

print '("log_repro() scalar time/call:", t30, f8.2, " ns")', t_log_repro_scalar
print '("  final scalar value:", t30, ES12.5)', scalar_val

print *
print '("log scalar slowdown factor:", t30, f8.2, "x")', &
    t_log_repro_scalar / t_log_scalar
print '("log() minus baseline:", t30, f8.2, " ns")', &
    t_log_scalar - t_scalar_baseline
print '("log_repro() minus baseline:", t30, f8.2, " ns")', &
    t_log_repro_scalar - t_scalar_baseline
print '("log adjusted slowdown factor:", t30, f8.2, "x")', &
    (t_log_repro_scalar - t_scalar_baseline) &
      / (t_log_scalar - t_scalar_baseline)

deallocate(x, x_log, val)

call time_degree_trig()

contains

!> Compare degree trig throughput and loop-carried scalar timings.
!! Intrinsic baselines include degree conversion. Paired timings are per
!! input angle (two outputs), and compilers may combine intrinsic sin/cos.
!! Scalar times include loop control, case dispatch, and volatile accesses.
subroutine time_degree_trig()
  real, parameter :: deg_to_rad = 0.017453292519943295769236907684886127
    !< Conversion factor [radians degrees-1]
  character(len=28), parameter :: labels(7) = [character(len=28) :: &
      "sin(degrees*pi/180)", "sind_repro", "cos(degrees*pi/180)", "cosd_repro", &
      "intrinsic sin + cos", "sind_repro + cosd_repro", "sincosd_repro"]
  real :: angles(npts) !< Degree grid spanning two turns [degrees]
  real :: sv(npts), cv(npts) !< Sine and cosine output arrays [nondim]
  real :: rad !< Converted scalar input [radians]
  real :: ss, cs !< Scalar function results [nondim]
  real, volatile :: angle !< Loop-carried scalar input [degrees]
  real, volatile :: sink_s, sink_c !< Observable outputs preventing dead-code elimination [nondim]
  real(kind=real64) :: array_time(7), scalar_time(7) !< Time per angle [wall-clock nanoseconds]
  integer(kind=int64) :: start, finish
  integer :: mode, iteration, point

  do point=1,npts
    angles(point) = -360. + real(point-1) * (720. / real(npts-1))
  enddo
  print *
  print '("=== degree trig timing: [-360,360] degrees ===")'
  print '("Intrinsic timings include degree conversion; pairs are timed per input angle.")'
  print '("Scalar timings include loop/dispatch overhead and volatile accesses.")'

  do mode=1,size(labels)
    ! First three iterations warm up; start the clock on the fourth.
    cv(:) = 0.
    do iteration=-2,niter
      if (iteration == 1) call system_clock(count=start)
      select case (mode)
      case (1)
        sv(:) = sin(angles(:) * deg_to_rad)
      case (2)
        sv(:) = sind_repro(angles(:))
      case (3)
        sv(:) = cos(angles(:) * deg_to_rad)
      case (4)
        sv(:) = cosd_repro(angles(:))
      case (5)
        do point=1,npts
          rad = angles(point) * deg_to_rad
          sv(point) = sin(rad)
          cv(point) = cos(rad)
        enddo
      case (6)
        sv(:) = sind_repro(angles(:))
        cv(:) = cosd_repro(angles(:))
      case (7)
        call sincosd_repro(angles(:), sv(:), cv(:))
      end select
      sink_s = sv(1 + modulo(iteration, npts))
      sink_c = cv(1 + modulo(iteration, npts))
    enddo
    call system_clock(count=finish)
    array_time(mode) = real(finish-start, real64) * t_cycle / (niter*npts)
    ! Print both output checksums outside the timed section.
    ss = 0.
    cs = 0.
    do point=1,npts
      ss = ss + sv(point)
      cs = cs + cv(point)
    enddo
    print '(a28,": array ns/angle=",f9.2," checksums=",2es14.5)', &
        labels(mode), array_time(mode), ss, cs

    do iteration=-2,niter
      if (iteration == 1) call system_clock(count=start)
      angle = 12.5
      do point=1,npts
        cs = 0.
        select case (mode)
        case (1)
          ss = sin(angle * deg_to_rad)
        case (2)
          ss = sind_repro(angle)
        case (3)
          ss = cos(angle * deg_to_rad)
        case (4)
          ss = cosd_repro(angle)
        case (5)
          rad = angle * deg_to_rad
          ss = sin(rad)
          cs = cos(rad)
        case (6)
          ss = sind_repro(angle)
          cs = cosd_repro(angle)
        case (7)
          call sincosd_repro(angle, ss, cs)
        end select
        sink_s = ss
        sink_c = cs
        ! Both outputs feed the next input, preventing independent vector lanes.
        ! Sweep the degree range rather than repeatedly hitting special angles.
        angle = angle + (0.01 + (0.001 * (sink_s + sink_c)))
        if (angle > 360.) angle = angle - 720.
      enddo
    enddo
    call system_clock(count=finish)
    scalar_time(mode) = real(finish-start, real64) * t_cycle / (niter*npts)
    print '(a28,": scalar ns/angle=",f8.2," final=",2es14.5)', &
        labels(mode), scalar_time(mode), sink_s, sink_c
  enddo

  print '("Degree trig ratios (array, scalar):")'
  print '("  sine repro/intrinsic:       ",2f9.2)', array_time(2)/array_time(1), scalar_time(2)/scalar_time(1)
  print '("  cosine repro/intrinsic:     ",2f9.2)', array_time(4)/array_time(3), scalar_time(4)/scalar_time(3)
  print '("  shared pair/intrinsic pair:",2f9.2)', array_time(7)/array_time(5), scalar_time(7)/scalar_time(5)
  print '("  separate/shared pair:      ",2f9.2)', array_time(6)/array_time(7), scalar_time(6)/scalar_time(7)
end subroutine time_degree_trig

end program time_MOM_intrinsic_functions
