! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the initialization of the tidal forcing and the calculation of the equilibrium tide on a grid.
!!
!! The equilibrium tide for a constituent with amplitude A, Love number factor L (here the product of the amplitude
!! and the Love number is the effective amplitude), angular frequency omega and phase phi at t = 0, is the traveling
!! wave
!!   eta = A L fn P_m(lat) cos(omega t + phi + u + m lon)
!! where m = 0, 1 or 2 is the tidal species, fn and u are the nodal modulation of its amplitude and phase,
!! and the latitude dependence is P_0 = 1/2 - 3/2 sin^2(lat), P_1 = sin(2 lat) and P_2 = cos^2(lat).  The code
!! forms this from the sum of a cosine and a sine structure function that depend on longitude, and the
!! tests here compare it against the traveling wave.  All checks are in MKS units, so that when the tests are
!! run with dimensional rescaling they check that unit conversions are consistent, and they use whatever
!! latitudes and longitudes the grid of the fixture has.
module MOM_tidal_forcing_init_tests

use MOM_grid, only : ocean_grid_type
use MOM_io, only : create_MOM_file, MOM_write_field, MOM_field, MOM_infra_file, vardesc, var_desc, SINGLE_FILE
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_tidal_forcing, only : tidal_forcing_CS, tidal_forcing_init, tidal_forcing_end
use MOM_tidal_forcing, only : calc_tidal_forcing, calc_tidal_forcing_legacy
use MOM_tidal_forcing, only : astro_longitudes, astro_longitudes_init, eq_phase, nodal_fu, tidal_frequency
use MOM_time_manager, only : time_type, set_date, set_time, set_calendar_type, GREGORIAN, operator(+)
use testdrive, only : error_type, new_unittest, unittest_type
use MOM_testdrive_utils, only : check, check_real, check_real_array

implicit none ; private

public :: collect_tests

real, parameter :: PI = 4.0 * atan(1.0) !< 3.14159... [nondim]
real, parameter :: DEG = PI / 180.0 !< Converts degrees to radians [rad degree-1]
integer, parameter :: NC = 10 !< The number of constituents known to the code
!> Constituent names, in the order in which the code includes them
character(len=2), parameter :: names(NC) = [ "M2", "S2", "N2", "K2", "K1", "O1", "P1", "Q1", "MF", "MM" ]
!> The tidal species m: the number of cycles per day, which multiplies the longitude in the phase, as given by the
!! spatial structure of each constituent
integer, parameter :: species(NC) = [ 2, 2, 2, 2, 1, 1, 1, 1, 0, 0 ]
!> The default amplitude of each constituent [m]
real, parameter :: amp_default(NC) = [ 0.242334, 0.112743, 0.046397, 0.030684, 0.141565, 0.100661, 0.046848, &
                                       0.019273, 0.042041, 0.022191 ]
!> The default Love number factor of each constituent [nondim]
real, parameter :: love_default(NC) = [ 0.693, 0.693, 0.693, 0.693, 0.736, 0.695, 0.706, 0.695, 0.693, 0.693 ]
real, parameter :: eta_tol = 1.0e-12 !< Tolerance for the equilibrium tide, which has a magnitude of up to
                                     !! 0.5 m, and is a few roundings of values up to a few radians [m]

!> The parameters of a single traveling wave
type :: wave
  integer :: m = 0      !< The tidal species, or the multiple of the longitude in the phase [nondim]
  real :: amp = 0.0     !< The amplitude, including the Love number and nodal factor [m]
  real :: omega = 0.0   !< The angular frequency [rad s-1]
  real :: phase = 0.0   !< The phase at t = 0, including the nodal phase [rad]
end type wave

contains

!> Collect the tidal forcing tests that need a grid.
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("tidal forcing off allocates nothing", test_tides_off), &
    new_unittest("initial values of the constituents", test_init_values), &
    new_unittest("each constituent is a traveling wave", test_each_constituent), &
    new_unittest("all constituents add up", test_all_constituents), &
    new_unittest("amplitude, frequency and phase can be set", test_overrides), &
    new_unittest("forcing is periodic and reverses after half a period", test_periodic), &
    new_unittest("reference date sets the time origin", test_ref_date), &
    new_unittest("equilibrium phase at the reference date", test_eq_phase), &
    new_unittest("nodal modulation", test_nodal), &
    new_unittest("legacy forcing combines SAL with the tide", test_legacy), &
    new_unittest("self-attraction and loading from files", test_sal_files), &
    new_unittest("tidal_forcing_end releases the structure functions", test_end) ]
end subroutine collect_tests

!> Start the tidal forcing of a test with the given constituents (an array of constituent names) and extra parameters.
subroutine init_tides(fx, name, constituents, extra, CS)
  type(test_fixture_type), target, intent(inout) :: fx !< The model setup
  character(len=*),        intent(in)    :: name  !< The name of the test
  character(len=2),        intent(in)    :: constituents(:) !< The constituents to turn on
  character(len=*),        intent(in)    :: extra(:) !< Additional parameter lines
  type(tidal_forcing_CS),  intent(inout) :: CS    !< The tidal forcing control structure
  ! Local variables
  character(len=80), allocatable :: lines(:) ! The parameter lines
  integer :: n

  call set_calendar_type(GREGORIAN)
  allocate(lines(1 + size(constituents)))
  lines(1) = 'TIDES = True'
  do n=1,size(constituents) ; lines(1+n) = 'TIDE_'//constituents(n)//' = True' ; enddo
  lines = [ lines, [ character(len=80) :: extra ] ]
  call test_fixture_init(fx, name, lines)
  call tidal_forcing_init(fx%Time, fx%G, fx%US, fx%PF, CS)
end subroutine init_tides

!> Release the tidal forcing of a test.  tidal_forcing_end does not deallocate the nodal factors, so these are
!! released here so that a control structure can be used again.
subroutine end_tides(CS)
  type(tidal_forcing_CS), intent(inout) :: CS !< The tidal forcing control structure

  call tidal_forcing_end(CS)
  if (allocated(CS%tide_fn)) deallocate(CS%tide_fn)
  if (allocated(CS%tide_un)) deallocate(CS%tide_un)
end subroutine end_tides

!> The equilibrium tide of a traveling wave at a latitude and longitude, at a time since the reference time
real function wave_eta(w, lat, lon, now)
  type(wave), intent(in) :: w   !< The wave
  real,       intent(in) :: lat !< The latitude [degrees_N]
  real,       intent(in) :: lon !< The longitude [degrees_E]
  real,       intent(in) :: now !< The time since the reference time [s]
  real :: lat_factor ! The latitude dependence of the equilibrium tide [nondim]

  select case (w%m)
    case (2) ; lat_factor = cos(lat*DEG)**2
    case (1) ; lat_factor = sin(2.0*lat*DEG)
    case default ; lat_factor = 0.5 - 1.5*sin(lat*DEG)**2
  end select
  wave_eta = w%amp * lat_factor * cos(w%omega*now + w%phase + real(w%m)*lon*DEG)
end function wave_eta

!> The default wave for constituent n
type(wave) function default_wave(n)
  integer, intent(in) :: n !< The index of the constituent

  default_wave%m = species(n)
  default_wave%amp = amp_default(n) * love_default(n)
  default_wave%omega = tidal_frequency(names(n))
  default_wave%phase = 0.0
end function default_wave

!> Calculate the equilibrium tide, and check that it is the sum of waves, with no SAL, at every point that is
!! calculated, which includes the points around the computational domain
subroutine check_waves(error, fx, CS, Time, waves, now, label)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  type(test_fixture_type), intent(in) :: fx     !< The model setup
  type(tidal_forcing_CS),  intent(in) :: CS     !< The tidal forcing control structure
  type(time_type),         intent(in) :: Time   !< The time at which to calculate the tide
  type(wave),              intent(in) :: waves(:) !< The waves that should be summed
  real,                    intent(in) :: now    !< The time since the reference time [s]
  character(len=*),        intent(in) :: label  !< A label for the failure messages
  ! Local variables
  real, allocatable :: e_eq(:,:), e_sal(:,:) ! The equilibrium tide and SAL from tidal forcing [Z ~> m]
  real :: expected ! The sum of the waves [m]
  integer :: i, j, n

  allocate(e_eq(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), e_sal(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=-9.0)
  call calc_tidal_forcing(Time, e_eq, e_sal, fx%G, fx%US, CS)
  do j=fx%G%JscB,fx%G%JecB+1 ; do i=fx%G%IscB,fx%G%IecB+1
    expected = 0.0
    do n=1,size(waves)
      expected = expected + wave_eta(waves(n), fx%G%geoLatT(i,j), fx%G%geoLonT(i,j), now)
    enddo
    call check_real(error, e_eq(i,j) * fx%US%Z_to_m, expected, thr=eta_tol, more=label//": equilibrium tide [m]")
    call check_real(error, e_sal(i,j) * fx%US%Z_to_m, 0.0, thr=0.0, more=label//": no SAL without SAL parameters [m]")
  enddo ; enddo
end subroutine check_waves

!> Without TIDES nothing is set up, and the parameter is the only one read.
subroutine test_tides_off(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(tidal_forcing_CS) :: CS ! The tidal forcing control structure
  real, allocatable :: e_eq(:,:), e_sal(:,:), e_in(:,:), e_tot(:,:) ! The tide and SAL fields [Z ~> m]

  call set_calendar_type(GREGORIAN)
  call test_fixture_init(fx, "tides_off", [character(len=40) :: 'TIDE_M2 = True'])
  call tidal_forcing_init(fx%Time, fx%G, fx%US, fx%PF, CS)
  call check(error, .not.allocated(CS%sin_struct), more="no structure functions without TIDES")
  call check(error, .not.allocated(CS%tide_fn), more="no nodal factors without TIDES")
  call check(error, CS%nc, 0, more="no constituents without TIDES")
  ! With no constituents, the forcing is zero everywhere, whatever the fields held before and whatever the
  ! self-attraction and loading that is given to the legacy form
  allocate(e_eq(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=7.0)
  allocate(e_sal(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=7.0)
  allocate(e_in(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=0.25)
  allocate(e_tot(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=7.0)
  call calc_tidal_forcing(fx%Time, e_eq, e_sal, fx%G, fx%US, CS)
  call check_real(error, maxval(abs(e_eq(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec))), 0.0, thr=0.0, &
                  more="equilibrium tide without constituents")
  call check_real(error, maxval(abs(e_sal(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec))), 0.0, thr=0.0, &
                  more="tidal SAL without constituents")
  e_eq(:,:) = 7.0 ; e_sal(:,:) = 7.0
  call calc_tidal_forcing_legacy(fx%Time, e_in, e_tot, e_eq, e_sal, fx%G, fx%US, CS)
  call check_real(error, maxval(abs(e_eq(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec))), 0.0, thr=0.0, &
                  more="legacy equilibrium tide without constituents")
  call check_real(error, maxval(abs(e_sal(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec))), 0.0, thr=0.0, &
                  more="legacy tidal SAL without constituents")
  call check_real(error, maxval(abs(e_tot(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec))), 0.0, thr=0.0, &
                  more="legacy total without constituents")
  call test_fixture_end(fx)
end subroutine test_tides_off

!> The constituents are set up in the order of the code, with their defaults and trivial nodal modulation, and
!! the structure functions are those of the three tidal species.
subroutine test_init_values(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(tidal_forcing_CS) :: CS ! The tidal forcing control structure
  real :: lat, lon ! A latitude and longitude [rad]
  integer :: i, j, c

  ! The order of the constituents is that of the code, not of the parameters.
  call init_tides(fx, "tides_init", ["MF", "K1", "M2"], [character(len=40) :: 'TIDE_USE_EQ_PHASE = False'], CS)
  call check(error, CS%nc, 3, more="number of constituents")
  call check(error, CS%const_name(1) == "M2", more="M2 comes first")
  call check(error, CS%const_name(2) == "K1", more="K1 comes second")
  call check(error, CS%const_name(3) == "MF", more="MF comes third")
  call check_real_array(error, real(CS%struct(1:3)), [2.0, 1.0, 3.0], thr=0.0, more="structure of each constituent")
  call check_real_array(error, CS%love_no(1:3), [0.693, 0.736, 0.693], thr=0.0, more="Love numbers")
  do c=1,3
    call check_real(error, CS%freq(c) * fx%US%s_to_T, tidal_frequency(CS%const_name(c)(1:2)), thr=1.0e-14, &
                    more="default frequency of "//trim(CS%const_name(c))//" [rad s-1]")
    call check_real(error, CS%phase0(c), 0.0, thr=0.0, more="default phase of "//trim(CS%const_name(c))//" [rad]")
    call check_real(error, CS%tide_fn(c), 1.0, thr=0.0, more="no nodal amplitude change by default")
    call check_real(error, CS%tide_un(c), 0.0, thr=0.0, more="no nodal phase change by default")
  enddo
  call check_real_array(error, CS%amp(1:3) * fx%US%Z_to_m, [0.242334, 0.141565, 0.042041], thr=1.0e-14, &
                        more="default amplitudes [m]")
  call check(error, allocated(CS%sin_struct) .and. allocated(CS%cos_struct), more="structure functions allocated")
  call check(error, .not.(allocated(CS%cosphasesal) .or. allocated(CS%amp_prev)), more="no SAL arrays without SAL")
  call check_real(error, CS%sal_scalar, 0.0, thr=0.0, more="no SAL scalar")
  do j=fx%G%jsc-1,fx%G%jec+1 ; do i=fx%G%isc-1,fx%G%iec+1
    lat = fx%G%geoLatT(i,j) * DEG ; lon = fx%G%geoLonT(i,j) * DEG
    call check_real(error, CS%cos_struct(i,j,1), sin(2.0*lat)*cos(lon), thr=1.0e-14, more="diurnal cosine structure")
    call check_real(error, CS%sin_struct(i,j,1), -sin(2.0*lat)*sin(lon), thr=1.0e-14, more="diurnal sine structure")
    call check_real(error, CS%cos_struct(i,j,2), cos(lat)**2*cos(2.0*lon), thr=1.0e-14, &
                    more="semidiurnal cosine structure")
    call check_real(error, CS%sin_struct(i,j,2), -cos(lat)**2*sin(2.0*lon), thr=1.0e-14, &
                    more="semidiurnal sine structure")
    call check_real(error, CS%cos_struct(i,j,3), 0.5 - 1.5*sin(lat)**2, thr=1.0e-14, &
                    more="long-period cosine structure")
    call check_real(error, CS%sin_struct(i,j,3), 0.0, thr=0.0, more="long-period sine structure")
  enddo ; enddo
  call end_tides(CS)
  call test_fixture_end(fx)
end subroutine test_init_values

!> Each constituent on its own gives the traveling wave with its species, default amplitude, Love number and frequency.
subroutine test_each_constituent(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(tidal_forcing_CS) :: CS ! The tidal forcing control structure
  integer :: n

  do n=1,NC
    call init_tides(fx, "tides_each", [names(n)], [character(len=40) :: 'TIDE_ADD_NODAL = False'], CS)
    ! The tide at the reference time (date 0001-01-01) has the phase of the longitude only.
    call check_waves(error, fx, CS, set_time(0), [default_wave(n)], 0.0, names(n)//" at the reference time")
    call check_waves(error, fx, CS, set_time(18000), [default_wave(n)], 18000.0, names(n)//" five hours later")
    call check_waves(error, fx, CS, set_time(3, 10), [default_wave(n)], 86400.0*10.0 + 3.0, &
                     names(n)//" ten days later")
    call end_tides(CS)
    call test_fixture_end(fx)
  enddo
end subroutine test_each_constituent

!> With all ten constituents the forcing is the sum of the ten waves, which is also the sum of the forcings of
!! the constituents on their own.
subroutine test_all_constituents(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(tidal_forcing_CS) :: CS ! The tidal forcing control structure
  type(wave) :: waves(NC) ! The waves of all of the constituents
  integer :: n

  do n=1,NC ; waves(n) = default_wave(n) ; enddo
  call init_tides(fx, "tides_all", names, [character(len=40) :: 'TIDE_ADD_NODAL = False'], CS)
  call check(error, CS%nc, NC, more="all of the constituents are used")
  call check_waves(error, fx, CS, set_time(54321), waves, 54321.0, "all constituents")
  call check_waves(error, fx, CS, set_time(0), waves, 0.0, "all constituents at the reference time")
  call end_tides(CS)
  call test_fixture_end(fx)

  ! Only the two solar constituents, which have the same species and slightly different frequencies.
  call init_tides(fx, "tides_two", ["S2", "K2"], [character(len=40) :: 'TIDE_ADD_NODAL = False'], CS)
  call check_waves(error, fx, CS, set_time(7200), [default_wave(2), default_wave(4)], 7200.0, "S2 and K2")
  call end_tides(CS)
  call test_fixture_end(fx)
end subroutine test_all_constituents

!> The amplitude, frequency and phase of a constituent can be set, with the amplitude multiplying the Love number.
subroutine test_overrides(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(tidal_forcing_CS) :: CS ! The tidal forcing control structure
  type(wave) :: w ! The wave that is expected

  call init_tides(fx, "tides_override", ["O1"], [character(len=60) :: 'TIDE_O1_AMP = 0.3', &
                  'TIDE_O1_FREQ = 1.0e-4', 'TIDE_O1_PHASE_T0 = 1.25'], CS)
  w = wave(1, 0.3 * 0.695, 1.0e-4, 1.25)
  call check_real(error, CS%amp(1) * fx%US%Z_to_m, 0.3, thr=1.0e-14, more="amplitude [m]")
  call check_real(error, CS%freq(1) * fx%US%s_to_T, 1.0e-4, thr=1.0e-17, more="frequency [rad s-1]")
  call check_real(error, CS%phase0(1), 1.25, thr=0.0, more="phase [rad]")
  call check_waves(error, fx, CS, set_time(12345), [w], 12345.0, "overridden O1")
  ! The forcing is linear in the amplitude.
  call end_tides(CS)
  call test_fixture_end(fx)

  call init_tides(fx, "tides_override2", ["O1"], [character(len=60) :: 'TIDE_O1_AMP = 0.6', &
                  'TIDE_O1_FREQ = 1.0e-4', 'TIDE_O1_PHASE_T0 = 1.25'], CS)
  w%amp = 2.0 * w%amp
  call check_waves(error, fx, CS, set_time(12345), [w], 12345.0, "O1 with twice the amplitude")
  call end_tides(CS)
  call test_fixture_end(fx)

  ! A zero amplitude has no forcing.
  call init_tides(fx, "tides_zero_amp", ["M2"], [character(len=60) :: 'TIDE_M2_AMP = 0.0'], CS)
  w = wave(2, 0.0, tidal_frequency("M2"), 0.0)
  call check_waves(error, fx, CS, set_time(4000), [w], 4000.0, "M2 with no amplitude")
  call end_tides(CS)
  call test_fixture_end(fx)
end subroutine test_overrides

!> A constituent with a period of 12 hours repeats after 12 hours, and reverses sign after 6 hours, as its time
!! dependence is cos(omega t + phase + m lon) and omega T = 2 pi.
subroutine test_periodic(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(tidal_forcing_CS) :: CS ! The tidal forcing control structure
  real, allocatable :: e0(:,:), e6(:,:), e12(:,:), e_sal(:,:) ! The tide at times 0, 6 hours and 12 hours later [Z ~> m]
  integer :: i, j, sp

  do sp=1,3
    if (sp == 1) call init_tides(fx, "tides_period", ["K1"], [character(len=60) :: &
                                 'TIDE_K1_FREQ = 1.4544410e-4', 'TIDE_K1_PHASE_T0 = 0.4'], CS)
    if (sp == 2) call init_tides(fx, "tides_period", ["M2"], [character(len=60) :: &
                                 'TIDE_M2_FREQ = 1.4544410e-4', 'TIDE_M2_PHASE_T0 = 0.4'], CS)
    if (sp == 3) call init_tides(fx, "tides_period", ["MF"], [character(len=60) :: &
                                 'TIDE_MF_FREQ = 1.4544410e-4', 'TIDE_MF_PHASE_T0 = 0.4'], CS)
    allocate(e0(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), e6(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), &
             e12(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), e_sal(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
    ! The frequency is 2 pi / 43200 s to the 8 digits of the input, so the period is 43200 s to within 1e-7 relative,
    ! and the tide is accurate to 1e-7 * 2 pi * 0.2 m or about 1e-7 m after one period.
    call calc_tidal_forcing(set_time(10000), e0, e_sal, fx%G, fx%US, CS)
    call calc_tidal_forcing(set_time(10000 + 21600), e6, e_sal, fx%G, fx%US, CS)
    call calc_tidal_forcing(set_time(10000 + 43200), e12, e_sal, fx%G, fx%US, CS)
    do j=fx%G%JscB,fx%G%JecB+1 ; do i=fx%G%IscB,fx%G%IecB+1
      call check_real(error, e12(i,j) * fx%US%Z_to_m, e0(i,j) * fx%US%Z_to_m, thr=1.0e-6, &
                      more="the tide repeats after one period [m]")
      call check_real(error, e6(i,j) * fx%US%Z_to_m, -e0(i,j) * fx%US%Z_to_m, thr=1.0e-6, &
                      more="the tide reverses after half a period [m]")
    enddo ; enddo
    deallocate(e0, e6, e12, e_sal)
    call end_tides(CS)
    call test_fixture_end(fx)
  enddo
end subroutine test_periodic

!> A reference date makes the tide at that date have only the phase set by the parameter and the longitude, and the
!! tide a day later has advanced by the frequency times a day.
subroutine test_ref_date(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(tidal_forcing_CS) :: CS ! The tidal forcing control structure
  type(time_type) :: t_ref ! The reference time
  type(wave) :: w ! The expected wave

  call init_tides(fx, "tides_ref", ["M2", "K1"], [character(len=60) :: 'TIDE_REF_DATE = 2000, 3, 15', &
                  'TIDE_M2_PHASE_T0 = 0.7', 'TIDE_K1_PHASE_T0 = -0.3'], CS)
  t_ref = set_date(2000, 3, 15, 0, 0, 0)
  call check_waves(error, fx, CS, t_ref, [wave(2, 0.242334*0.693, tidal_frequency("M2"), 0.7), &
                   wave(1, 0.141565*0.736, tidal_frequency("K1"), -0.3)], 0.0, "at the reference date")
  call check_waves(error, fx, CS, t_ref + set_time(0, 1), [wave(2, 0.242334*0.693, tidal_frequency("M2"), 0.7), &
                   wave(1, 0.141565*0.736, tidal_frequency("K1"), -0.3)], 86400.0, "one day after the reference date")
  call check_waves(error, fx, CS, set_date(2000, 3, 15, 12, 30, 0), &
                   [wave(2, 0.242334*0.693, tidal_frequency("M2"), 0.7), &
                    wave(1, 0.141565*0.736, tidal_frequency("K1"), -0.3)], 45000.0, "at 12:30 on the reference date")
  call end_tides(CS)
  call test_fixture_end(fx)
  ! A different reference date is the same wave as one with the phase advanced by the time difference.
  call init_tides(fx, "tides_ref2", ["M2"], [character(len=60) :: 'TIDE_REF_DATE = 2000, 3, 16', &
                  'TIDE_M2_PHASE_T0 = 0.7'], CS)
  w = wave(2, 0.242334*0.693, tidal_frequency("M2"), 0.7)
  call check_waves(error, fx, CS, set_date(2000, 3, 16, 3, 0, 0), [w], 10800.0, "a reference date one day later")
  call end_tides(CS)
  call test_fixture_end(fx)
end subroutine test_ref_date

!> With equilibrium phases the phase at the reference date is the equilibrium argument of each constituent
!! evaluated with the astronomical longitudes at that date, unless it is overridden.
subroutine test_eq_phase(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(tidal_forcing_CS) :: CS ! The tidal forcing control structure
  type(astro_longitudes) :: lons ! The astronomical longitudes at the reference date
  type(wave) :: waves(NC) ! The waves of all of the constituents
  integer :: n

  call set_calendar_type(GREGORIAN)
  call astro_longitudes_init(set_date(2010, 6, 21, 0, 0, 0), lons)
  call init_tides(fx, "tides_eq", names, [character(len=60) :: 'TIDE_REF_DATE = 2010, 6, 21', &
                  'TIDE_USE_EQ_PHASE = True', 'TIDE_O1_PHASE_T0 = 2.5'], CS)
  do n=1,NC
    waves(n) = default_wave(n)
    waves(n)%phase = eq_phase(names(n), lons)
    if (names(n) == "O1") waves(n)%phase = 2.5
    call check_real(error, CS%phase0(n), waves(n)%phase, thr=1.0e-14, more="phase of "//names(n)//" [rad]")
  enddo
  call check(error, CS%use_eq_phase, more="equilibrium phases are used")
  call check_waves(error, fx, CS, set_date(2010, 6, 21, 0, 0, 0), waves, 0.0, "equilibrium phases at the reference")
  call check_waves(error, fx, CS, set_date(2010, 6, 21, 9, 0, 0), waves, 32400.0, "equilibrium phases nine hours later")
  call end_tides(CS)
  call test_fixture_end(fx)
end subroutine test_eq_phase

!> With nodal modulation each constituent has its amplitude multiplied by fn and phase advanced by u, found from the
!! longitude of the lunar node at the nodal reference date, which defaults to the reference date of the tides.
subroutine test_nodal(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(tidal_forcing_CS) :: CS ! The tidal forcing control structure
  type(astro_longitudes) :: lons ! The astronomical longitudes at the nodal reference date
  type(wave) :: waves(NC) ! The waves of all of the constituents
  real :: fn, un ! The nodal modulation of a constituent [nondim] and [rad]
  integer :: n, pass

  call set_calendar_type(GREGORIAN)
  do pass=1,3
    select case (pass)
      case (1)  ! The nodal terms are found from the tidal reference date
        call astro_longitudes_init(set_date(2005, 9, 1, 0, 0, 0), lons)
        call init_tides(fx, "tides_nodal", names, [character(len=60) :: 'TIDE_REF_DATE = 2005, 9, 1', &
                        'TIDE_ADD_NODAL = True'], CS)
      case (2)  ! The nodal terms are found from their own reference date
        call astro_longitudes_init(set_date(2015, 1, 1, 0, 0, 0), lons)
        call init_tides(fx, "tides_nodal", names, [character(len=60) :: 'TIDE_REF_DATE = 2005, 9, 1', &
                        'TIDE_ADD_NODAL = True', 'TIDE_NODAL_REF_DATE = 2015, 1, 1'], CS)
      case default  ! The nodal terms use the longitudes that are found for the equilibrium phase
        call astro_longitudes_init(set_date(2005, 9, 1, 0, 0, 0), lons)
        call init_tides(fx, "tides_nodal", names, [character(len=60) :: 'TIDE_REF_DATE = 2005, 9, 1', &
                        'TIDE_ADD_NODAL = True', 'TIDE_USE_EQ_PHASE = True'], CS)
    end select
    do n=1,NC
      call nodal_fu(names(n), lons%N, fn, un)
      waves(n) = default_wave(n)
      waves(n)%amp = waves(n)%amp * fn
      waves(n)%phase = un
      if (pass == 3) waves(n)%phase = un + eq_phase(names(n), lons)
      call check_real(error, CS%tide_fn(n), fn, thr=1.0e-14, more="nodal amplitude factor of "//names(n))
      call check_real(error, CS%tide_un(n), un, thr=1.0e-14, more="nodal phase of "//names(n)//" [rad]")
    enddo
    ! The nodal factors differ from 1 for most constituents, and not for S2 and P1.
    call check(error, abs(CS%tide_fn(1) - 1.0) > 1.0e-3, more="M2 is modulated")
    call check_real(error, CS%tide_fn(2), 1.0, thr=0.0, more="S2 is not modulated")
    call check_real(error, CS%tide_fn(7), 1.0, thr=0.0, more="P1 is not modulated")
    call check_waves(error, fx, CS, set_date(2005, 9, 1, 6, 0, 0), waves, 21600.0, "nodal modulation")
    call end_tides(CS)
    call test_fixture_end(fx)
  enddo
end subroutine test_nodal

!> The legacy routine returns the same equilibrium tide, no SAL from the tides, and a total that adds the SAL
!! that is given to the equilibrium tide.
subroutine test_legacy(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(tidal_forcing_CS) :: CS ! The tidal forcing control structure
  real, allocatable :: e_eq(:,:), e_sal_new(:,:) ! The equilibrium tide and SAL from calc_tidal_forcing [Z ~> m]
  real, allocatable :: e_sal(:,:), e_total(:,:), e_eq_leg(:,:), e_sal_leg(:,:) ! The SAL that is given, the total and
                                    ! the equilibrium tide and SAL from the legacy routine [Z ~> m]
  integer :: i, j

  call init_tides(fx, "tides_legacy", ["M2", "K1", "MM"], [character(len=60) :: 'TIDE_REF_DATE = 2001, 1, 1'], CS)
  allocate(e_eq(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), e_sal_new(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), &
           e_total(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), e_eq_leg(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), &
           e_sal_leg(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), e_sal(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.0)
  do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    e_sal(i,j) = (0.03 + 0.01*real(i-fx%G%isc) - 0.02*real(j-fx%G%jsc)) * fx%US%m_to_Z
  enddo ; enddo
  call calc_tidal_forcing(set_date(2001, 1, 2, 7, 0, 0), e_eq, e_sal_new, fx%G, fx%US, CS)
  call calc_tidal_forcing_legacy(set_date(2001, 1, 2, 7, 0, 0), e_sal, e_total, e_eq_leg, e_sal_leg, fx%G, fx%US, CS)
  do j=fx%G%JscB,fx%G%JecB+1 ; do i=fx%G%IscB,fx%G%IecB+1
    call check_real(error, e_eq_leg(i,j) * fx%US%Z_to_m, e_eq(i,j) * fx%US%Z_to_m, thr=1.0e-14, &
                    more="legacy equilibrium tide equals the new one [m]")
    call check_real(error, e_sal_leg(i,j), 0.0, thr=0.0, more="legacy tidal SAL is zero without SAL parameters")
    call check_real(error, e_total(i,j) * fx%US%Z_to_m, (e_sal(i,j) + e_eq(i,j)) * fx%US%Z_to_m, thr=1.0e-14, &
                    more="legacy total is the SAL given plus the tide [m]")
  enddo ; enddo
  call end_tides(CS)
  call test_fixture_end(fx)
end subroutine test_legacy

!> Write the SAL and previous tide fields of M2 to a netCDF file, for the amplitude [m] and phase [degrees], which
!! vary from point to point.
subroutine write_sal_file(fx, filename)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  character(len=*),        intent(in) :: filename !< The name of the file
  ! Local variables
  type(MOM_infra_file) :: io ! The file
  type(vardesc) :: vars(4) ! Descriptions of the fields
  type(MOM_field) :: fields(4) ! The fields in the file
  real, allocatable :: a(:,:) ! A field to write [m or degrees]
  integer :: n, i, j

  vars(1) = var_desc("AMP_SAL_M2", "m", "SAL amplitude", z_grid='1', t_grid='1')
  vars(2) = var_desc("PHASE_SAL_M2", "degrees", "SAL phase", z_grid='1', t_grid='1')
  vars(3) = var_desc("AMP_PREV_M2", "m", "Previous amplitude", z_grid='1', t_grid='1')
  vars(4) = var_desc("PHASE_PREV_M2", "degrees", "Previous phase", z_grid='1', t_grid='1')
  call create_MOM_file(io, filename, vars, 4, fields, SINGLE_FILE, G=fx%G)
  allocate(a(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.0)
  do n=1,4
    do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
      a(i,j) = sal_file_value(n, i - fx%G%isc, j - fx%G%jsc)
    enddo ; enddo
    call MOM_write_field(io, fields(n), fx%G%Domain, a)
  enddo
  call io%close()
end subroutine write_sal_file

!> The values that are written to the SAL file: amplitudes [m] for fields 1 and 3 and phases [degrees] for 2 and 4
real function sal_file_value(n, i, j)
  integer, intent(in) :: n !< The index of the field
  integer, intent(in) :: i !< The i-index relative to the start of the computational domain
  integer, intent(in) :: j !< The j-index relative to the start of the computational domain

  select case (n)
    case (1) ; sal_file_value = 0.02 + 0.003*real(i) + 0.001*real(j)
    case (2) ; sal_file_value = 20.0 + 11.0*real(i) - 7.0*real(j)
    case (3) ; sal_file_value = 0.15 - 0.01*real(i) + 0.02*real(j)
    case default ; sal_file_value = -40.0 + 17.0*real(j) + 5.0*real(i)
  end select
end function sal_file_value

!> The self-attraction and loading of the tide, read from a file, is amp_sal cos(omega t + phase0 - phase_sal) per
!! constituent, and the SAL scale factor times the amplitude of the previous tide, cos(... - phase_prev),
!! is subtracted if the previous tides are used.  Both are included in the total of the legacy routine.
subroutine test_sal_files(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(tidal_forcing_CS) :: CS ! The tidal forcing control structure
  real, allocatable :: e_eq(:,:), e_sal(:,:), e_total(:,:), e_eq_leg(:,:), e_sal_leg(:,:), e_in(:,:) ! Fields [Z ~> m]
  real :: theta, expected_sal, expected_eq ! The phase [rad] and the expected SAL and equilibrium tide [m]
  real :: now ! The time since the reference time [s]
  integer :: pass, i, j
  logical :: use_file, use_prev

  call set_calendar_type(GREGORIAN)
  call test_fixture_init(fx, "tides_sal_file")
  call write_sal_file(fx, "tides_sal_input.nc")
  call test_fixture_end(fx)

  now = 3.0*3600.0
  do pass=1,3
    use_file = (pass /= 3) ; use_prev = (pass /= 2)
    call init_tides(fx, "tides_sal", ["M2"], [character(len=60) :: 'TIDAL_INPUT_FILE = "tides_sal_input.nc"', &
                    merge('TIDAL_SAL_FROM_FILE = True ', 'TIDAL_SAL_FROM_FILE = False', use_file), &
                    merge('USE_PREVIOUS_TIDES = True ', 'USE_PREVIOUS_TIDES = False', use_prev), &
                    'SAL_SCALAR_VALUE = 0.1', 'TIDE_M2_PHASE_T0 = 0.6'], CS)
    call check(error, allocated(CS%ampsal), use_file, more="SAL amplitude is read only from files if asked")
    call check(error, allocated(CS%amp_prev), use_prev, more="previous amplitude is read only if asked")
    allocate(e_eq(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), e_sal(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), &
             e_total(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), e_eq_leg(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), &
             e_sal_leg(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), e_in(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.0)
    do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
      e_in(i,j) = 0.01 * real(i + 2*j) * fx%US%m_to_Z
    enddo ; enddo
    call calc_tidal_forcing(set_time(10800), e_eq, e_sal, fx%G, fx%US, CS)
    call calc_tidal_forcing_legacy(set_time(10800), e_in, e_total, e_eq_leg, e_sal_leg, fx%G, fx%US, CS)
    theta = tidal_frequency("M2") * now + 0.6
    ! The SAL is only checked inside the computational domain, as the halos of the data that are read are not set.
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      expected_sal = 0.0
      if (use_file) expected_sal = expected_sal + sal_file_value(1, i-fx%G%isc, j-fx%G%jsc) * &
                                   cos(theta - sal_file_value(2, i-fx%G%isc, j-fx%G%jsc) * DEG)
      if (use_prev) expected_sal = expected_sal - 0.1 * sal_file_value(3, i-fx%G%isc, j-fx%G%jsc) * &
                                   cos(theta - sal_file_value(4, i-fx%G%isc, j-fx%G%jsc) * DEG)
      expected_eq = wave_eta(wave(2, 0.242334*0.693, tidal_frequency("M2"), 0.6), fx%G%geoLatT(i,j), &
                             fx%G%geoLonT(i,j), now)
      call check_real(error, e_sal(i,j) * fx%US%Z_to_m, expected_sal, thr=1.0e-10, &
                      more="tidal SAL from files: sum of amplitude times cosine of the phase difference [m]")
      call check_real(error, e_eq(i,j) * fx%US%Z_to_m, expected_eq, thr=eta_tol, &
                      more="the equilibrium tide is unchanged by SAL [m]")
      call check_real(error, e_sal_leg(i,j) * fx%US%Z_to_m, expected_sal, thr=1.0e-10, &
                      more="legacy tidal SAL is the same as the new [m]")
      call check_real(error, e_total(i,j) * fx%US%Z_to_m, (e_in(i,j) * fx%US%Z_to_m) + expected_eq + expected_sal, &
                      thr=1.0e-10, more="legacy total is the given SAL plus the tide and tidal SAL [m]")
    enddo ; enddo
    deallocate(e_eq, e_sal, e_total, e_eq_leg, e_sal_leg, e_in)
    call end_tides(CS)
    call test_fixture_end(fx)
  enddo
end subroutine test_sal_files

!> tidal_forcing_end deallocates the structure functions.
subroutine test_end(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(tidal_forcing_CS) :: CS ! The tidal forcing control structure

  call init_tides(fx, "tides_end", ["M2"], [character(len=40) :: 'TIDE_ADD_NODAL = False'], CS)
  call check(error, allocated(CS%sin_struct) .and. allocated(CS%cos_struct), more="structure functions are allocated")
  call tidal_forcing_end(CS)
  call check(error, .not.(allocated(CS%sin_struct) .or. allocated(CS%cos_struct)), &
             more="structure functions are released")
  call test_fixture_end(fx)
end subroutine test_end

end module MOM_tidal_forcing_init_tests
