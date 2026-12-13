! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the initialization of the online harmonic analysis in MOM_harmonic_analysis, with the fixture.
!!
!! The parameters are read from a parameter file, and the control structure is compared in MKS units, so that
!! running the suite with dimensional rescaling tests that the frequencies and the times are rescaled as
!! documented.  HA_write is not tested, because writing the file stops the program in this build.
module MOM_harmonic_analysis_init_tests

use MOM_harmonic_analysis, only : HA_init, harmonic_analysis_CS, HA_node
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, check_real_array, check_int_array
use MOM_tidal_forcing, only : astro_longitudes, astro_longitudes_init, eq_phase, nodal_fu, tidal_frequency
use MOM_time_manager, only : time_type, set_date, get_date, set_calendar_type, NOLEAP
use MOM_time_manager, only : time_to_real, operator(+), operator(-)
use testdrive, only : error_type, new_unittest, unittest_type, to_string

implicit none ; private

public :: collect_tests, collect_lookup_tests

real, parameter :: freq_M2 = 1.4051890e-4 !< The frequency of the M2 constituent that the tests give [rad s-1]
real, parameter :: freq_K1 = 0.7292117e-4 !< The frequency of the K1 constituent that the tests give [rad s-1]
real, parameter :: day = 86400.0 !< The number of seconds in a day [s]

contains

!> Collect the tests that do not depend on the way the frequencies of the constituents are looked up.
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("parameters are read and rescaled", test_parameters), &
    new_unittest("equilibrium phases and nodal modulation", test_phases), &
    new_unittest("analysis is skipped for an empty or reversed window", test_window), &
    new_unittest("fields are registered", test_fields) ]
end subroutine collect_tests

!> Collect the test of the frequencies that are looked up if they are not given.  The looked-up frequencies
!! are in s-1 and are not converted to the internal units of time (a production bug in
!! HA_init in src/diagnostics/MOM_harmonic_analysis.F90, around lines 186-205: the frequencies from the tidal
!! forcing module, in rad s-1, are stored in CS%freq [T-1] without the factor US%s_to_T), so that the test can
!! only be used without dimensional rescaling, and it checks CS%freq times US%s_to_T, which is the frequency in s-1
!! only when there is no rescaling.
subroutine collect_lookup_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("frequencies of constituents that are looked up", test_lookup) ]
end subroutine collect_lookup_tests

!> Set up the parameters and the time manager for a test and initialize the harmonic analysis with them.
subroutine begin(fx, CS, Time, name, params, nc)
  type(test_fixture_type),    intent(inout) :: fx     !< The model setup
  type(harmonic_analysis_CS), intent(out)   :: CS     !< The control structure of the harmonic analysis
  type(time_type),            intent(out)   :: Time   !< The model time of the start of the run
  character(len=*),           intent(in)    :: name   !< The name of the test
  character(len=*),           intent(in)    :: params(:) !< The parameters of the test
  integer,                    intent(in)    :: nc     !< The number of constituents

  call set_calendar_type(NOLEAP)
  call test_fixture_init(fx, name, params)
  Time = set_date(2000, 1, 1, 0, 0, 0)
  call HA_init(Time, fx%US, fx%PF, nc, CS)
end subroutine begin

!> The explicit frequencies and phases, the window in days, the output path and the fields to analyze are read,
!! and the window is set relative to the start of the run.  A negative start time is the length of the analysis.
subroutine test_parameters(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(harmonic_analysis_CS) :: CS ! The control structure
  type(time_type) :: Time ! The start of the run
  integer :: yr, mo, dy, hr, mn, sc ! The elements of a date

  call begin(fx, CS, Time, "ha_params", [character(len=60) :: 'HA_CONSTITUENTS = "M2 XX"', &
             'HA_M2_FREQ = 1.4051890e-4', 'HA_XX_FREQ = 3.0e-5', 'HA_XX_PHASE_T0 = 0.75', &
             'HA_START_TIME = -1.5', 'HA_END_TIME = 3.0', 'HA_PATH = "./out_"', 'HA_SSH = True', &
             'TIDE_REF_DATE = 2000, 1, 1'], 2)
  call check(error, CS%HAready, .true., more="analysis is ready")
  call check(error, CS%nc, 2, more="the number of constituents")
  call check(error, trim(CS%const_name(1)) == "M2" .and. trim(CS%const_name(2)) == "XX", .true., &
             more="the names of the constituents")
  call check_real(error, CS%freq(1) * fx%US%s_to_T, freq_M2, rel=.true., thr=1.0e-12, more="HA_M2_FREQ [rad s-1]")
  call check_real(error, CS%freq(2) * fx%US%s_to_T, 3.0e-5, rel=.true., thr=1.0e-12, more="HA_XX_FREQ [rad s-1]")
  call check_real(error, CS%phase0(1), 0.0, thr=0.0, more="default phase of M2")
  call check_real(error, CS%phase0(2), 0.75, more="HA_XX_PHASE_T0")
  call check_real_array(error, CS%tide_fn, [1.0, 1.0], more="no nodal modulation of amplitude")
  call check_real_array(error, CS%tide_un, [0.0, 0.0], more="no nodal modulation of phase")
  ! The analysis starts 1.5 days before the end, at 1.5 days.
  call check_real(error, time_to_real(CS%time_start - Time), 1.5 * day, rel=.true., thr=1.0e-12, &
                  more="start of the analysis [s]")
  call check_real(error, time_to_real(CS%time_end - Time), 3.0 * day, rel=.true., thr=1.0e-12, &
                  more="end of the analysis [s]")
  call get_date(CS%time_ref, yr, mo, dy, hr, mn, sc)
  call check_int_array(error, [yr, mo, dy, hr, mn, sc], [2000, 1, 1, 0, 0, 0], more="TIDE_REF_DATE")
  call check(error, trim(CS%path), "./out_", more="HA_PATH")
  call check(error, CS%length, 1, more="one field is registered")
  call test_fixture_end(fx)

  ! A start time before the beginning of the run is moved to the start of the run, and the default reference
  ! date is the first day of year 1.
  call begin(fx, CS, Time, "ha_params_start", [character(len=60) :: 'HA_CONSTITUENTS = "M2"', &
             'HA_START_TIME = -5.0', 'HA_END_TIME = 2.0'], 1)
  call check_real(error, time_to_real(CS%time_start - Time), 0.0, thr=0.0, &
        more="start of the analysis is not before the run")
  call get_date(CS%time_ref, yr, mo, dy, hr, mn, sc)
  call check_int_array(error, [yr, mo, dy, hr, mn, sc], [1, 1, 1, 0, 0, 0], more="default reference date")
  call check(error, trim(CS%path), "./", more="default HA_PATH")
  call check(error, CS%length, 0, more="no fields are registered by default")
  call test_fixture_end(fx)
end subroutine test_parameters

!> The equilibrium phase and the nodal modulation are those of the tidal forcing module for the reference
!! time, or for the time of the nodal reference date.  The values of the modulation are within a few percent of
!! 1 for M2, and the modulation is not applied to constituents if it is not requested.
subroutine test_phases(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(harmonic_analysis_CS) :: CS ! The control structure
  type(time_type) :: Time ! The start of the run
  type(astro_longitudes) :: lon_ref, lon_nodal ! The longitudes at the reference time and nodal reference time
  real :: fn, un ! The nodal modulation of amplitude [nondim] and phase [rad]
  integer :: n

  do n=1,3
    select case (n)
      case (1) ! The nodal longitude is that of the reference time
        call begin(fx, CS, Time, "ha_phase1", [character(len=60) :: 'HA_CONSTITUENTS = "M2 K1"', 'HA_END_TIME = 1.0', &
                   'TIDE_REF_DATE = 2000, 1, 1', 'TIDE_USE_EQ_PHASE = True', 'TIDE_ADD_NODAL = True'], 2)
      case (2) ! The nodal longitude is that of another date
        call begin(fx, CS, Time, "ha_phase2", [character(len=60) :: 'HA_CONSTITUENTS = "M2 K1"', 'HA_END_TIME = 1.0', &
                   'TIDE_REF_DATE = 2000, 1, 1', 'TIDE_USE_EQ_PHASE = True', 'TIDE_ADD_NODAL = True', &
                   'TIDE_NODAL_REF_DATE = 2010, 6, 1'], 2)
      case (3) ! The nodal longitude is that of the reference time, without equilibrium phases
        call begin(fx, CS, Time, "ha_phase3", [character(len=60) :: 'HA_CONSTITUENTS = "M2 K1"', 'HA_END_TIME = 1.0', &
                   'TIDE_REF_DATE = 2000, 1, 1', 'TIDE_ADD_NODAL = True'], 2)
    end select
    call astro_longitudes_init(set_date(2000, 1, 1, 0, 0, 0), lon_ref)
    lon_nodal = lon_ref
    if (n == 2) call astro_longitudes_init(set_date(2010, 6, 1, 0, 0, 0), lon_nodal)
    ! These are the functions of the tidal forcing module, which have their own tests.
    call nodal_fu("M2", lon_nodal%N, fn, un)
    call check_real(error, CS%tide_fn(1), fn, more="amplitude modulation of M2, case "//to_string(n))
    call check_real(error, CS%tide_un(1), un, more="phase modulation of M2, case "//to_string(n))
    call check(error, abs(CS%tide_fn(1) - 1.0) < 0.05 .and. abs(CS%tide_fn(1) - 1.0) > 0.0, .true., &
               more="the nodal modulation of M2 is a small change, case "//to_string(n))
    call nodal_fu("K1", lon_nodal%N, fn, un)
    call check_real(error, CS%tide_fn(2), fn, more="amplitude modulation of K1, case "//to_string(n))
    call check_real(error, CS%tide_un(2), un, more="phase modulation of K1, case "//to_string(n))
    if (n < 3) then
      call check_real(error, CS%phase0(1), eq_phase("M2", lon_ref), more="equilibrium phase of M2, case "//to_string(n))
      call check_real(error, CS%phase0(2), eq_phase("K1", lon_ref), more="equilibrium phase of K1, case "//to_string(n))
      call check(error, abs(CS%phase0(1)) > 0.0, .true., &
            more="the equilibrium phase of M2 is not zero, case "//to_string(n))
    else
      call check_real_array(error, CS%phase0, [0.0, 0.0], more="no equilibrium phase was requested")
    endif
    call test_fixture_end(fx)
  enddo
end subroutine test_phases

!> If the end of the window is not after the start of the run, or is not after the start of the window,
!! the analysis is not performed, and no fields are registered even if they are requested.
subroutine test_window(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(harmonic_analysis_CS) :: CS ! The control structure
  type(time_type) :: Time ! The start of the run

  call begin(fx, CS, Time, "ha_window_end", [character(len=60) :: 'HA_CONSTITUENTS = "M2"', 'HA_END_TIME = 0.0', &
             'HA_SSH = True'], 1)
  call check(error, CS%HAready, .false., more="no analysis if the end time is zero")
  call check(error, CS%length, 0, more="no field is registered if the end time is zero")
  call test_fixture_end(fx)
  call begin(fx, CS, Time, "ha_window_rev", [character(len=60) :: 'HA_CONSTITUENTS = "M2"', 'HA_START_TIME = 2.0', &
             'HA_END_TIME = 1.0', 'HA_SSH = True'], 1)
  call check(error, CS%HAready, .false., more="no analysis if the end is before the start")
  call check(error, CS%length, 0, more="no field is registered if the end is before the start")
  call test_fixture_end(fx)
  call begin(fx, CS, Time, "ha_window_eq", [character(len=60) :: 'HA_CONSTITUENTS = "M2"', 'HA_START_TIME = 1.0', &
             'HA_END_TIME = 1.0', 'HA_SSH = True'], 1)
  call check(error, CS%HAready, .false., more="no analysis if the end is the start")
  call test_fixture_end(fx)
end subroutine test_window

!> Each field that is requested is registered once, on its own grid, so all four fields are in the list, with the
!! last registered at the head, in front of the null field that starts the list.
subroutine test_fields(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(harmonic_analysis_CS) :: CS ! The control structure
  type(time_type) :: Time ! The start of the run
  type(HA_node), pointer :: node ! A node of the list of fields
  character(len=16) :: keys(5) ! The keys of the list, from the head
  character(len=1) :: grids(4) ! The grids of the registered fields
  integer :: n

  call begin(fx, CS, Time, "ha_fields", [character(len=60) :: 'HA_CONSTITUENTS = "M2"', 'HA_END_TIME = 1.0', &
             'HA_SSH = True', 'HA_BSL = True', 'HA_UBT = True', 'HA_VBT = True'], 1)
  call check(error, CS%length, 4, more="four fields are registered")
  node => CS%list ; keys(:) = "" ; grids(:) = ""
  do n=1,5
    keys(n) = node%this%key
    if (n <= 4) grids(n) = node%this%grid
    if (n < 5) node => node%next
  enddo
  call check(error, keys(1) == "vbt" .and. keys(2) == "ubt" .and. keys(3) == "bsl" .and. keys(4) == "ssh", .true., &
             more="the keys of the fields, last registered first")
  call check(error, trim(keys(5)), "none", more="the list ends with the null field")
  call check(error, grids(1) == "v" .and. grids(2) == "u" .and. grids(3) == "h" .and. grids(4) == "h", .true., &
             more="the grids of the fields")
  call test_fixture_end(fx)
end subroutine test_fields

!> The frequencies of the constituents that are not given are those of the tidal forcing module, and the
!! frequencies of compound constituents are the multiples and sums of those, in rad s-1.
subroutine test_lookup(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(harmonic_analysis_CS) :: CS ! The control structure
  type(time_type) :: Time ! The start of the run
  real :: m2, s2, k1, n2 ! The frequencies of the main constituents [rad s-1]

  m2 = tidal_frequency("M2") ; s2 = tidal_frequency("S2") ; k1 = tidal_frequency("K1") ; n2 = tidal_frequency("N2")
  call begin(fx, CS, Time, "ha_lookup", [character(len=60) :: &
             'HA_CONSTITUENTS = "M2 O1 M4 M6 M8 S4 S6 MK3 MS4 MN4"', 'HA_END_TIME = 1.0'], 10)
  call check_real_array(error, CS%freq(1:3) * fx%US%s_to_T, [m2, tidal_frequency("O1"), 2.0 * m2], &
                        thr=1.0e-12 * m2, more="M2, O1 and M4")
  call check_real_array(error, CS%freq(4:6) * fx%US%s_to_T, [3.0 * m2, 4.0 * m2, 2.0 * s2], &
                        thr=1.0e-12 * m2, more="M6, M8 and S4")
  call check_real_array(error, CS%freq(7:10) * fx%US%s_to_T, [3.0 * s2, m2 + k1, m2 + s2, m2 + n2], &
                        thr=1.0e-12 * m2, more="S6, MK3, MS4 and MN4")
  call test_fixture_end(fx)
end subroutine test_lookup

end module MOM_harmonic_analysis_init_tests
