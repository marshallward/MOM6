! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the grid-free astronomical and tidal-constituent routines of MOM_tidal_forcing.
module MOM_tidal_forcing_tests

use MOM_tidal_forcing, only : astro_longitudes, astro_longitudes_init, eq_phase, nodal_fu, tidal_frequency
use MOM_time_manager, only : time_type, set_date, set_calendar_type, GREGORIAN
use testdrive, only : check, error_type, new_unittest, unittest_type
use MOM_testdrive_utils, only : check_real, collect_error

implicit none ; private

public :: collect_tests

real, parameter :: PI = 4.0 * atan(1.0) !< 3.14159... [nondim]
real, parameter :: DEG = PI / 180.0 !< Converts degrees to radians [rad degree-1]
integer, parameter :: NC = 10 !< The number of constituents known to the routines
!> Constituent names
character(len=2), parameter :: names(NC) = [ "M2", "S2", "N2", "K2", "K1", "O1", "P1", "Q1", "MF", "MM" ]
!> Tidal species (number of cycles per lunar/solar day), which is the multiple of the solar day
!! frequency that is removed from the angular frequency to give the rate of change of eq_phase [nondim]
integer, parameter :: species(NC) = [ 2, 2, 2, 2, 1, 1, 1, 1, 0, 0 ]

contains

!> Collect the tidal forcing tests.
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("frequencies match published speeds", test_freq_published), &
    new_unittest("S2 and K2 frequency relations", test_freq_s2), &
    new_unittest("frequencies satisfy Doodson identities", test_freq_identities), &
    new_unittest("longitudes at 1900-01-01 epoch", test_long_epoch), &
    new_unittest("longitudes at J2000 vs Meeus", test_long_meeus), &
    new_unittest("longitude daily rates", test_long_rates), &
    new_unittest("longitudes are reduced modulo 2pi", test_long_reduced), &
    new_unittest("eq_phase Doodson combinations", test_eq_phase_doodson), &
    new_unittest("eq_phase at zero longitudes", test_eq_phase_zero), &
    new_unittest("eq_phase rate matches frequency", test_eq_phase_rate), &
    new_unittest("nodal f at N=0 and 180", test_nodal_f_nodes), &
    new_unittest("nodal u at N=0, 90, 180, 270", test_nodal_u), &
    new_unittest("nodal f and u are 2pi periodic", test_nodal_periodic), &
    new_unittest("nodal solar and shared constituents", test_nodal_shared), &
    new_unittest("nodal M2 vs Schureman inclination formula", test_nodal_schureman) ]
end subroutine collect_tests

!> Wrap an angle difference onto (-pi, pi]
real function wrap(a)
  real, intent(in) :: a !< An angle [rad]
  wrap = a - (2.0 * PI) * nint(a / (2.0 * PI))
end function wrap

!> Angular frequencies against standard published constituent speeds.
subroutine test_freq_published(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  ! Published speeds [rad s-1] from the standard IHO/Schureman tables, e.g. M2 28.9841042 deg/hr,
  ! K1 15.0410686 deg/hr, i.e. speed [deg/hr] * (pi/180) / 3600 (as in tide tables, and in Table I.4 of
  ! Kowalik and Luick, 2019).
  real :: pub(NC) ! Published speeds [deg hr-1]
  integer :: n
  pub = [ 28.9841042, 30.0, 28.4397295, 30.0821373, 15.0410686, 13.9430356, 14.9589314, 13.3986609, &
          1.0980331, 0.5443747 ]
  do n = 1, NC
    ! The code carries 5 to 7 significant digits (resolution up to 1e-10 rad/s), so the tolerance is
    ! 1e-10 rad s-1, i.e. about 7e-7 deg/hr
    call check_real(err, tidal_frequency(names(n)), pub(n) * (DEG / 3600.0), thr=1.0e-10, &
                    more="tidal_frequency("//names(n)//")")
    call collect_error(error, err)
  enddo
end subroutine test_freq_published

!> S2 is exactly one cycle per half solar day.
subroutine test_freq_s2(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  ! Code value is 1.4544410e-4, the rounded value of 2 pi / 43200 s (resolution 1e-11).
  call check_real(err, tidal_frequency("S2"), 2.0 * PI / 43200.0, thr=1.0e-10, more="S2 vs 2pi/43200")
  call collect_error(error, err)
  call check_real(err, tidal_frequency("K2"), 2.0 * tidal_frequency("K1"), thr=1.0e-10, more="K2 = 2 K1")
  call collect_error(error, err)
end subroutine test_freq_s2

!> Combinations of constituents following from their Doodson numbers.
subroutine test_freq_identities(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real :: M2, N2, K1, O1, Q1, MM ! Frequencies [rad s-1]
  real :: tol ! Tolerance [rad s-1] allowing for rounding of each term to 1e-10 or better
  tol = 1.5e-10
  M2 = tidal_frequency("M2") ; N2 = tidal_frequency("N2") ; K1 = tidal_frequency("K1")
  O1 = tidal_frequency("O1") ; Q1 = tidal_frequency("Q1") ; MM = tidal_frequency("MM")
  ! N2 = M2 - (s - p) = M2 - MM; Q1 = O1 - MM
  call check_real(err, N2, M2 - MM, thr=tol, more="N2 = M2 - MM")
  call collect_error(error, err)
  call check_real(err, Q1, O1 - MM, thr=tol, more="Q1 = O1 - MM")
  call collect_error(error, err)
  ! M2 = K1 + O1 (Doodson: 2 tau = (tau + s) + (tau - s))
  call check_real(err, M2, K1 + O1, thr=tol, more="M2 = K1 + O1")
  call collect_error(error, err)
  ! S2 = K1 + P1 (15 + h and 15 - h deg/hr)
  call check_real(err, tidal_frequency("S2"), K1 + tidal_frequency("P1"), thr=tol, more="S2 = K1 + P1")
  call collect_error(error, err)
  ! MF = 2 s = (S2 - M2) + 2 h = 2 K1 - M2, since S2 - M2 = 2 (s - h) and K1 = 15 + h deg/hr
  call check_real(err, tidal_frequency("MF"), 2.0 * K1 - M2, thr=tol, more="MF = 2 K1 - M2")
  call collect_error(error, err)
end subroutine test_freq_identities

!> Longitudes at the 1900-01-01 epoch equal the constant terms of the Schureman polynomials.
subroutine test_long_epoch(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(astro_longitudes) :: lon
  call set_calendar_type(GREGORIAN)
  call astro_longitudes_init(set_date(1900, 1, 1, 0, 0, 0), lon)
  ! Constant terms of Eq. I.71 of Kowalik and Luick (2019) / Schureman (1958), in degrees.
  call check_real(err, lon%s, 277.0248 * DEG, thr=1.0e-12, more="s at 1900-01-01")
  call collect_error(error, err)
  call check_real(err, lon%h, 280.1895 * DEG, thr=1.0e-12, more="h at 1900-01-01")
  call collect_error(error, err)
  call check_real(err, lon%p, 334.3853 * DEG, thr=1.0e-12, more="p at 1900-01-01")
  call collect_error(error, err)
  call check_real(err, lon%N, 259.1568 * DEG, thr=1.0e-12, more="N at 1900-01-01")
  call collect_error(error, err)
end subroutine test_long_epoch

!> Longitudes at J2000.0 (2000-01-01 12:00) agree with Meeus' independent mean elements.
subroutine test_long_meeus(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(astro_longitudes) :: lon
  real :: tol ! Tolerance [rad]
  call set_calendar_type(GREGORIAN)
  call astro_longitudes_init(set_date(2000, 1, 1, 12, 0, 0), lon)
  ! Meeus, Astronomical Algorithms (2nd ed.) Ch. 22 and 47 at J2000.0: Moon mean longitude 218.3165,
  ! Sun mean longitude 280.4665 (Ch. 25), perigee 83.3532, ascending node 125.0445 degrees. Schureman's
  ! older, differently fitted polynomials agree to ~0.012 degrees (moon), so use 0.02 degree tolerance.
  tol = 0.02 * DEG
  call check_real(err, wrap(lon%s - 218.3165 * DEG), 0.0, thr=tol, more="s at J2000")
  call collect_error(error, err)
  call check_real(err, wrap(lon%h - 280.4665 * DEG), 0.0, thr=tol, more="h at J2000")
  call collect_error(error, err)
  call check_real(err, wrap(lon%p - 83.3532 * DEG), 0.0, thr=tol, more="p at J2000")
  call collect_error(error, err)
  call check_real(err, wrap(lon%N - 125.0445 * DEG), 0.0, thr=tol, more="N at J2000")
  call collect_error(error, err)
end subroutine test_long_meeus

!> Advancing by a known interval shifts the longitudes by the published rates.
subroutine test_long_rates(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(astro_longitudes) :: l0, l1
  real :: tol ! Tolerance [rad]
  call set_calendar_type(GREGORIAN)
  call astro_longitudes_init(set_date(1990, 3, 1, 0, 0, 0), l0)
  call astro_longitudes_init(set_date(1990, 3, 2, 0, 0, 0), l1)
  ! Linear rates over one day [deg day-1], from the Schureman coefficients per Julian century / 36525:
  ! s 13.1763965, h 0.9856473, p 0.1114041, N -0.0529539. The quadratic terms contribute < 1e-9 deg/day
  ! at T ~ 0.9; the tolerance of 1e-6 deg also covers the rounding of the rates above.
  tol = 1.0e-6 * DEG
  call check_real(err, wrap(l1%s - l0%s), 13.1763965 * DEG, thr=tol, more="s daily rate")
  call collect_error(error, err)
  call check_real(err, wrap(l1%h - l0%h), 0.9856473 * DEG, thr=tol, more="h daily rate")
  call collect_error(error, err)
  call check_real(err, wrap(l1%p - l0%p), 0.1114041 * DEG, thr=tol, more="p daily rate")
  call collect_error(error, err)
  call check_real(err, wrap(l1%N - l0%N), -0.0529539 * DEG, thr=tol, more="N daily rate")
  call collect_error(error, err)
  ! Over 365 days the sun advances 365 * 0.9856473 = 359.7612 degrees, i.e. 360 degrees less 0.2388 degrees
  call astro_longitudes_init(set_date(1990, 1, 1, 0, 0, 0), l0)
  call astro_longitudes_init(set_date(1991, 1, 1, 0, 0, 0), l1)
  ! The tolerance of 1e-4 deg covers rate rounding (4e-5 deg) and the quadratic term (1e-5 deg)
  call check_real(err, wrap(l1%h - l0%h), (365.0 * 0.9856473 - 360.0) * DEG, thr=1.0e-4 * DEG, &
                  more="h over 365 days")
  call collect_error(error, err)
end subroutine test_long_rates

!> All longitudes are reduced to magnitude below 2 pi (s, h, p are in [0, 2 pi) for dates after 1900).  The node
!! longitude N decreases with time and, because of Fortran mod semantics, becomes negative after about 1913;
!! the code comment claiming [0, 2 pi) is therefore not strictly true for N, which is harmless for trigonometry.
subroutine test_long_reduced(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(astro_longitudes) :: lon
  integer :: y, bad
  call set_calendar_type(GREGORIAN)
  bad = 0
  do y = 1900, 2100, 7
    call astro_longitudes_init(set_date(y, 6, 15, 0, 0, 0), lon)
    if (lon%s < 0.0 .or. lon%s >= 2.0 * PI) bad = bad + 1
    if (lon%h < 0.0 .or. lon%h >= 2.0 * PI) bad = bad + 1
    if (lon%p < 0.0 .or. lon%p >= 2.0 * PI) bad = bad + 1
    if (abs(lon%N) >= 2.0 * PI) bad = bad + 1
  enddo
  call check(err, bad, 0, more="number of longitudes not reduced modulo 2pi")
  call collect_error(error, err)
end subroutine test_long_reduced

!> eq_phase equals the documented Doodson-number combinations (Kowalik and Luick Table I.4).
subroutine test_eq_phase_doodson(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(astro_longitudes) :: l
  real :: e(NC) ! Expected phases [rad]
  integer :: n
  ! Distinct values make each coefficient identifiable
  l%s = 1.0 ; l%h = 0.3 ; l%p = 0.07 ; l%N = 0.0
  e = [ 2.0 * (l%h - l%s), 0.0, (-3.0 * l%s + 2.0 * l%h) + l%p, 2.0 * l%h, &
        l%h + PI / 2.0, (-2.0 * l%s + l%h) - PI / 2.0, -l%h - PI / 2.0, &
        ((-3.0 * l%s + l%h) + l%p) - PI / 2.0, 2.0 * l%s, l%s - l%p ]
  do n = 1, NC
    call check_real(err, eq_phase(names(n), l), e(n), thr=1.0e-14, more="eq_phase("//names(n)//")")
    call collect_error(error, err)
  enddo
end subroutine test_eq_phase_doodson

!> With all longitudes zero only the +-90 degree offsets of the diurnal constituents remain.
subroutine test_eq_phase_zero(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(astro_longitudes) :: l
  integer :: n
  real :: e(NC) ! Expected phases [rad]
  l%s = 0.0 ; l%h = 0.0 ; l%p = 0.0 ; l%N = 0.0
  e = [ 0.0, 0.0, 0.0, 0.0, 0.5 * PI, -0.5 * PI, -0.5 * PI, -0.5 * PI, 0.0, 0.0 ]
  do n = 1, NC
    call check_real(err, eq_phase(names(n), l), e(n), thr=1.0e-14, more="eq_phase zero "//names(n))
    call collect_error(error, err)
  enddo
end subroutine test_eq_phase_zero

!> The rate of change of eq_phase is the constituent frequency minus species times the solar-day rate.
subroutine test_eq_phase_rate(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(astro_longitudes) :: l0, l1
  real :: dphi, expected ! Phase change over a day and its expected value [rad]
  integer :: n
  call set_calendar_type(GREGORIAN)
  call astro_longitudes_init(set_date(1995, 5, 5, 0, 0, 0), l0)
  call astro_longitudes_init(set_date(1995, 5, 6, 0, 0, 0), l1)
  do n = 1, NC
    dphi = wrap(eq_phase(names(n), l1) - eq_phase(names(n), l0))
    expected = wrap((tidal_frequency(names(n)) - real(species(n)) * (2.0 * PI / 86400.0)) * 86400.0)
    ! The frequencies are rounded to <=1e-10 rad/s, giving <= 1e-5 rad over 86400 s
    call check_real(err, dphi, expected, thr=2.0e-5, more="eq_phase daily change "//names(n))
    call collect_error(error, err)
  enddo
end subroutine test_eq_phase_rate

!> Amplitude factors at the nodes (Kowalik and Luick Table I.6: f = a + b cos N).
subroutine test_nodal_f_nodes(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real :: a(NC), b(NC) ! Constant and cos(N) coefficients [nondim]
  real :: f, u ! Nodal factor [nondim] and phase [rad]
  integer :: n
  a = [ 1.0, 1.0, 1.0, 1.024, 1.006, 1.009, 1.0, 1.009, 1.043, 1.0 ]
  b = [ -0.037, 0.0, -0.037, 0.286, 0.115, 0.187, 0.0, 0.187, 0.414, -0.130 ]
  do n = 1, NC
    call nodal_fu(names(n), 0.0, f, u)
    call check_real(err, f, a(n) + b(n), thr=1.0e-14, more="f at N=0 "//names(n))
  call collect_error(error, err)
    call nodal_fu(names(n), PI, f, u)
    call check_real(err, f, a(n) - b(n), thr=1.0e-14, more="f at N=180 "//names(n))
  call collect_error(error, err)
    call nodal_fu(names(n), 0.5 * PI, f, u)
    call check_real(err, f, a(n), thr=1.0e-14, more="f at N=90 "//names(n))
  call collect_error(error, err)
  enddo
end subroutine test_nodal_f_nodes

!> Phase corrections: zero at N=0 and 180, extreme at 90 and 270 with opposite signs.
subroutine test_nodal_u(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real :: amp(NC) ! Phase amplitude at N=90 [degrees] (Kowalik and Luick Table I.6)
  real :: f, u ! Nodal factor [nondim] and phase [rad]
  integer :: n
  amp = [ -2.1, 0.0, -2.1, -17.7, -8.9, 10.8, 0.0, 10.8, -23.7, 0.0 ]
  do n = 1, NC
    call nodal_fu(names(n), 0.0, f, u)
    call check_real(err, u, 0.0, thr=1.0e-14, more="u at N=0 "//names(n))
  call collect_error(error, err)
    call nodal_fu(names(n), PI, f, u)
    call check_real(err, u, 0.0, thr=1.0e-14, more="u at N=180 "//names(n))
  call collect_error(error, err)
    call nodal_fu(names(n), 0.5 * PI, f, u)
    call check_real(err, u, amp(n) * DEG, thr=1.0e-14, more="u at N=90 "//names(n))
  call collect_error(error, err)
    call nodal_fu(names(n), 1.5 * PI, f, u)
    call check_real(err, u, -amp(n) * DEG, thr=1.0e-14, more="u at N=270 "//names(n))
  call collect_error(error, err)
  enddo
end subroutine test_nodal_u

!> f and u are periodic in N with period 2 pi.
subroutine test_nodal_periodic(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real :: f0, u0, f1, u1 ! Nodal factors [nondim] and phases [rad]
  integer :: n, k
  do n = 1, NC
    do k = 0, 7
      call nodal_fu(names(n), 0.4 + 0.7 * real(k), f0, u0)
      call nodal_fu(names(n), (0.4 + 0.7 * real(k)) + 2.0 * PI, f1, u1)
      ! cos/sin of arguments differing by 2 pi agree to a few ulp (arguments below 10 rad)
      call check_real(err, f1, f0, thr=1.0e-14, more="f periodic "//names(n))
  call collect_error(error, err)
      call check_real(err, u1, u0, thr=1.0e-14, more="u periodic "//names(n))
  call collect_error(error, err)
    enddo
  enddo
end subroutine test_nodal_periodic

!> Solar constituents are unmodulated, and constituents sharing a nodal group are identical.
subroutine test_nodal_shared(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real :: f, u, f2, u2 ! Nodal factors [nondim] and phases [rad]
  integer :: k
  real :: N ! Node longitude [rad]
  do k = 0, 12
    N = 0.5 * real(k)
    call nodal_fu("S2", N, f, u)
    call check_real(err, f, 1.0, thr=0.0, more="S2 f")
  call collect_error(error, err)
    call check_real(err, u, 0.0, thr=0.0, more="S2 u")
  call collect_error(error, err)
    call nodal_fu("P1", N, f, u)
    call check_real(err, f, 1.0, thr=0.0, more="P1 f")
  call collect_error(error, err)
    call check_real(err, u, 0.0, thr=0.0, more="P1 u")
  call collect_error(error, err)
    call nodal_fu("M2", N, f, u) ; call nodal_fu("N2", N, f2, u2)
    call check_real(err, f2, f, thr=0.0, more="N2 f = M2 f")
  call collect_error(error, err)
    call check_real(err, u2, u, thr=0.0, more="N2 u = M2 u")
  call collect_error(error, err)
    call nodal_fu("O1", N, f, u) ; call nodal_fu("Q1", N, f2, u2)
    call check_real(err, f2, f, thr=0.0, more="Q1 f = O1 f")
  call collect_error(error, err)
    call check_real(err, u2, u, thr=0.0, more="Q1 u = O1 u")
  call collect_error(error, err)
    call nodal_fu("MM", N, f, u)
    call check_real(err, u, 0.0, thr=0.0, more="MM u")
  call collect_error(error, err)
  enddo
end subroutine test_nodal_shared

!> The linear fit for M2 reproduces Schureman's f = cos^4(I/2) / 0.9154 within the accuracy of the fit.
subroutine test_nodal_schureman(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real :: om, inc, N, I_lun, f, u, f_sch ! Obliquity, lunar orbit inclination [rad], node [rad],
                                          ! lunar inclination to equator [rad], and factors
  integer :: k
  om = 23.452 * DEG ; inc = 5.145 * DEG ! Schureman (1958) obliquity and lunar orbit inclination
  do k = 0, 11
    N = real(k) * (PI / 6.0)
    ! Schureman (1958) eq. 191 and 78: cos I = cos(om) cos(inc) - sin(om) sin(inc) cos(N)
    I_lun = acos((cos(om) * cos(inc)) - (sin(om) * sin(inc) * cos(N)))
    f_sch = cos(0.5 * I_lun)**4 / 0.9154
    call nodal_fu("M2", N, f, u)
    ! The linear-in-cos(N) fit in Table I.6 differs from the exact formula by up to ~1e-3
    call check_real(err, f, f_sch, thr=2.0e-3, more="M2 f vs Schureman at N [deg] = "//char(48 + k / 10) &
                    //char(48 + mod(k, 10)) //"*30")
    call collect_error(error, err)
  enddo
end subroutine test_nodal_schureman

end module MOM_tidal_forcing_tests
