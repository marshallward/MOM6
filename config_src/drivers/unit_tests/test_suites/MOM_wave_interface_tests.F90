! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the surface wave interface: its initialization, the Stokes drift profiles and the Langmuir number
!! that they give, the empirical Li and Fox-Kemper (2017) and Donelan et al. (1985) wave models, and the
!! Stokes-Coriolis, Stokes mixing and Stokes pressure gradient terms.
!!
!! The tests use the shared grid of the test fixture, with horizontally uniform columns of five layers that are
!! 1, 2, 3, 4 and 10 m thick, so that layer averages can be found by hand.  A monochromatic band of surface Stokes
!! drift U0 and wavenumber k has the profile U0 exp(2 k z), whose average over a layer between depths z_top and
!! z_bot is U0 (exp(2 k z_top) - exp(2 k z_bot)) / (2 k (z_top - z_bot)).  The Langmuir number is
!! sqrt(u_star / u_stokes) of the surface-layer average of the Stokes drift, with the small background Stokes
!! drift in the denominator, bounded below by MIN_LANGMUIR.  Expected values are in MKS units and are converted
!! with the unit scaling of the fixture, so that running the suite with dimensional rescaling tests dimensional
!! consistency.
module MOM_wave_interface_tests

use MOM_diag_mediator, only : enable_averaging, disable_averaging
use MOM_forcing_type, only : mech_forcing
use MOM_restart, only : MOM_restart_CS, restart_init, restart_end
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, check_real_array, nc_check, remove_files
use MOM_time_manager, only : set_time, set_calendar_type, GREGORIAN
use MOM_wave_interface, only : wave_parameters_CS, MOM_wave_interface_init, query_wave_properties
use MOM_wave_interface, only : Update_Surface_Waves, Update_Stokes_Drift, get_Langmuir_Number, Stokes_PGF
use MOM_wave_interface, only : StokesMixing, CoriolisStokes, Waves_end, get_wave_method, waves_register_restarts
use MOM_wave_interface, only : get_StokesSL_LiFoxKemper, Get_SL_Average_Prof, Get_SL_Average_Band, DHH85_mid
use MOM_wave_interface, only : ust_2_u10_coare3p5, one_minus_exp_x, one_minus_exp
use netcdf, only : nf90_create, nf90_def_dim, nf90_def_var, nf90_put_att, nf90_enddef, nf90_put_var, nf90_close
use netcdf, only : NF90_CLOBBER, NF90_DOUBLE, NF90_UNLIMITED
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, collect_diag_tests, collect_dataover_tests

integer, parameter :: nz = 5 !< The number of layers in the fixture grid
real, parameter :: dz_m(nz) = [1.0, 2.0, 3.0, 4.0, 10.0] !< The layer thicknesses of the test columns [m]
real, parameter :: g_mks = 9.80 !< The gravitational acceleration of the fixture [m s-2]
real, parameter :: Rho0_mks = 1035.0 !< The Boussinesq reference density of the fixture [kg m-3]
real, parameter :: pi = 3.14159265358979323846 !< The ratio of the circumference of a circle to its diameter [nondim]
real, parameter :: ustar_mks = 0.01 !< The friction velocity used in the Langmuir number tests [m s-1]
real, parameter :: La_Stk_bg = 1.0e-10 !< The default background Stokes velocity in the Langmuir number [m s-1]
real, parameter :: La_min = 0.05 !< The default minimum Langmuir number [nondim]
real, parameter :: kw_file(2) = [0.05, 0.4] !< The wavenumbers of the bands of the data file [m-1]
real, parameter :: fr_file(2) = [0.1, 0.3] !< The frequencies of the bands of the data file [s-1]

contains

!> Collect the tests of the wave interface
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("no waves requested leaves the control structure untouched", test_init_unused), &
    new_unittest("init reads and rescales the options of each wave method", test_init_methods), &
    new_unittest("init reads the Stokes terms, the Langmuir number options and the DDT arrays", test_init_options), &
    new_unittest("the test profile decays as exp(4 pi z / wavelength) between layer midpoints", test_test_profile), &
    new_unittest("surface bands give the analytic layer averaged Stokes drift and Langmuir number", test_surfbands), &
    new_unittest("answer dates before 2023 average thick layers and use the midpoint in thin ones", test_old_dates), &
    new_unittest("frequency partitioned bands equal wavenumber bands with k = omega**2 / g", test_freq_mode), &
    new_unittest("the Langmuir number is sqrt(ustar / Stokes) with the documented limits", test_langmuir_limits), &
    new_unittest("misalignment between shear and waves increases the Langmuir number as documented", test_misalign), &
    new_unittest("the Langmuir number averages a profile over the averaging depth", test_la_profile), &
    new_unittest("Li and Fox-Kemper 2017 Stokes drift follows the documented formulas", test_lf17), &
    new_unittest("Li and Fox-Kemper 2017 answer dates agree and the wind speed solves the COARE relation", &
                 test_lf17_dates), &
    new_unittest("the Donelan et al. 1985 spectrum gives the Stokes drift of its integral", test_dhh85), &
    new_unittest("surface bands from the coupler forcing are interpolated to velocity points", test_coupler), &
    new_unittest("a horizontally uniform Stokes field gives no Stokes pressure gradient force", test_pgf_uniform), &
    new_unittest("the Stokes pressure gradient force matches the analytic pressure anomaly", test_pgf_analytic), &
    new_unittest("the Coriolis-Stokes acceleration is f cross the Stokes drift", test_coriolis_stokes), &
    new_unittest("Stokes mixing of a uniformly sheared Stokes drift changes only the boundary layers", &
                 test_stokes_mixing), &
    new_unittest("the Stokes drift tendency is updated only on dynamics steps", test_ddt), &
    new_unittest("the wave properties are queried and the control structure is freed", test_query_end), &
    new_unittest("the exponential helper functions are accurate for small arguments", test_helpers) ]
end subroutine collect_tests

!> Collect the test of the diagnostics of the wave interface
subroutine collect_diag_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("diagnostics are registered, filled and posted", test_diagnostics) ]
end subroutine collect_diag_tests

!> Collect the tests of the wave interface that read the Stokes drift of surface bands with data override.  The
!! data table of the data override is read once by a program, so these tests are in a program of their own.
subroutine collect_dataover_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("surface bands from a file by data override, in wavenumbers", test_dataover_wavenumber), &
    new_unittest("surface bands from a file by data override, in frequencies and homogenized", test_dataover_freq) ]
end subroutine collect_dataover_tests

!> Set up a test with the parameters of the wave interface, and initialize the wave control structure.  Waves
!! are used, and the lines that the test gives follow.
subroutine setup_waves(fx, name, lines, CS)
  type(test_fixture_type), target, intent(inout) :: fx !< The model setup
  character(len=*),        intent(in)  :: name  !< A name for the test
  character(len=*),        intent(in)  :: lines(:) !< The parameters of the test, as lines of MOM_input
  type(wave_parameters_CS), pointer    :: CS !< The wave control structure, which is allocated

  call test_fixture_init(fx, name, [ character(len=80) :: 'USE_WAVES = True', lines ])
  allocate(CS)
  call MOM_wave_interface_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, CS, fx%diag)
end subroutine setup_waves

!> Set up the wave interface with prescribed surface bands: 2 bands with wavenumbers of 0.05 and 0.4 m-1 and
!! Stokes drifts of (0.08, 0.04) m s-1 in x and (0.02, 0.01) m s-1 in y.
subroutine setup_bands(fx, name, CS, extra)
  type(test_fixture_type), target, intent(inout) :: fx !< The model setup
  character(len=*),        intent(in)  :: name  !< A name for the test
  type(wave_parameters_CS), pointer    :: CS !< The wave control structure, which is allocated
  character(len=*), optional, intent(in) :: extra(:) !< Further parameters of the test

  if (present(extra)) then
    call setup_waves(fx, name, [ character(len=80) :: 'WAVE_METHOD = "SURFACE_BANDS"', &
        'SURFBAND_SOURCE = "INPUT"', 'SURFBAND_NB = 2', 'SURFBAND_WAVENUMBERS = 0.05, 0.4', &
        'SURFBAND_STOKES_X = 0.08, 0.04', 'SURFBAND_STOKES_Y = 0.02, 0.01', extra ], CS)
  else
    call setup_waves(fx, name, [ character(len=80) :: 'WAVE_METHOD = "SURFACE_BANDS"', &
        'SURFBAND_SOURCE = "INPUT"', 'SURFBAND_NB = 2', 'SURFBAND_WAVENUMBERS = 0.05, 0.4', &
        'SURFBAND_STOKES_X = 0.08, 0.04', 'SURFBAND_STOKES_Y = 0.02, 0.01' ], CS)
  endif
end subroutine setup_bands

!> Release the control structure of a test and its fixture
subroutine finish(fx, CS)
  type(test_fixture_type), intent(inout) :: fx !< The model setup
  type(wave_parameters_CS), pointer :: CS !< The wave control structure, which is deallocated

  call Waves_end(CS)
  call test_fixture_end(fx)
end subroutine finish

!> Fill the layer thicknesses of the test columns [Z ~> m] and a uniform friction velocity [Z T-1 ~> m s-1]
subroutine columns(fx, dz, ustar, ustar_val)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  real, allocatable, intent(out) :: dz(:,:,:) !< The layer thicknesses [Z ~> m]
  real, allocatable, intent(out) :: ustar(:,:) !< The friction velocity [Z T-1 ~> m s-1]
  real, optional,    intent(in)  :: ustar_val !< The friction velocity [m s-1], ustar_mks by default
  integer :: k

  allocate(dz(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, nz))
  do k=1,nz ; dz(:,:,k) = dz_m(k) * fx%US%m_to_Z ; enddo
  allocate(ustar(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
  ustar(:,:) = ustar_mks * (fx%US%m_to_Z * fx%US%T_to_s)
  if (present(ustar_val)) ustar(:,:) = ustar_val * (fx%US%m_to_Z * fx%US%T_to_s)
end subroutine columns

!> The layer average of the profile U0 exp(2 k z) of a band [m s-1], with the layer top at depth -zt
real function band_avg(U0, kw, zt, thick)
  real, intent(in) :: U0    !< The surface Stokes drift of the band [m s-1]
  real, intent(in) :: kw    !< The wavenumber of the band [m-1]
  real, intent(in) :: zt    !< The depth of the layer top, positive downward [m]
  real, intent(in) :: thick !< The layer thickness [m]

  band_avg = U0 * (exp(-2.0*kw*zt) - exp(-2.0*kw*(zt+thick))) / (2.0 * kw * thick)
end function band_avg

!> The average of the Stokes drift of two bands over the top avg_depth [m] from their surface values [m s-1]
real function sl_avg_bands(U0, kw, avg_depth)
  real, intent(in) :: U0(2) !< The surface Stokes drift of the bands [m s-1]
  real, intent(in) :: kw(2) !< The wavenumbers of the bands [m-1]
  real, intent(in) :: avg_depth !< The depth to average over [m]
  integer :: b

  sl_avg_bands = 0.0
  do b=1,2 ; sl_avg_bands = sl_avg_bands + band_avg(U0(b), kw(b), 0.0, avg_depth) ; enddo
end function sl_avg_bands

!> Check that a value matches the expected value to a relative tolerance of 1e-12, for values that are only
!! changed by unit conversions and a few operations.
subroutine check_rel(error, actual, expected, more)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  real,             intent(in) :: actual   !< The value being tested [A]
  real,             intent(in) :: expected !< The expected value [A]
  character(len=*), intent(in) :: more     !< Context added to any failure message

  call check_real(error, actual, expected, more=more, thr=1.0e-12, rel=.true.)
end subroutine check_rel

!> Without USE_WAVES or USE_LA_LI2016, the initialization returns at once, but the statistical Langmuir number
!! option sets the LF17 method and its parameters without enabling the waves
subroutine test_init_unused(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(wave_parameters_CS), pointer :: CS => NULL() ! The wave control structure

  call test_fixture_init(fx, "waves_unused")
  allocate(CS)
  call MOM_wave_interface_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, CS, fx%diag)
  call check(error, CS%UseWaves, .false., more="waves are not used by default")
  call check(error, CS%WaveMethod, -99, more="no wave method is set")
  call check(error, get_wave_method(CS), "EMPTY", more="the null wave method has the name EMPTY")
  call check(error, allocated(CS%Us_x), .false., more="no Stokes drift is allocated")
  call Waves_end(CS)
  call check(error, associated(CS), .false., more="Waves_end frees the control structure")
  call check(error, get_wave_method(CS), "EMPTY", more="an unassociated control structure has no wave method")
  call test_fixture_end(fx)

  call test_fixture_init(fx, "waves_statistical", [ character(len=80) :: 'USE_LA_LI2016 = True', &
      'RHO_AIR = 1.3', 'VISCOSITY_AIR = 2.0e-6', 'VON_KARMAN_WAVES = 0.41', 'RHO_SFC_WAVES = 1025.0', &
      'WAVE_HEIGHT_SCALE_FACTOR = 0.03', 'CHARNOCK_MIN = 0.03', 'CHARNOCK_SLOPE_U10 = 0.002', &
      'CHARNOCK_0_WIND_INTERCEPT = -0.006', 'LA_DEPTH_RATIO = 0.1', 'LA_DEPTH_MIN = 0.5' ])
  allocate(CS)
  call MOM_wave_interface_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, CS, fx%diag)
  call check(error, CS%UseWaves, .false., more="USE_LA_LI2016 alone does not enable the waves")
  call check(error, CS%WaveMethod, 3, more="the statistical Langmuir number uses the LF17 method")
  call check(error, get_wave_method(CS), "LF17", more="LF17 name")
  call check_rel(error, CS%rho_air * fx%US%R_to_kg_m3, 1.3, "air density [kg m-3]")
  call check_rel(error, CS%nu_air / fx%US%m2_s_to_Z2_T, 2.0e-6, "air viscosity [m2 s-1]")
  call check_rel(error, CS%vonKar, 0.41, "von Karman constant")
  call check_rel(error, CS%rho_ocn * fx%US%R_to_kg_m3, 1025.0, "ocean surface density [kg m-3]")
  call check_rel(error, CS%SWH_from_u10sq / (fx%US%m_to_Z * fx%US%L_T_to_m_s**2), 0.03, &
                 "wave height factor [s2 m-1]")
  call check_rel(error, CS%Charnock_min, 0.03, "minimum Charnock coefficient")
  call check_rel(error, CS%Charnock_slope_U10 / fx%US%L_T_to_m_s, 0.002, "Charnock slope [s m-1]")
  call check_rel(error, CS%Charnock_intercept, -0.006, "Charnock intercept")
  call check_rel(error, CS%LA_FracHBL, 0.1, "averaging depth ratio")
  call check_rel(error, CS%LA_HBL_min * fx%US%Z_to_m, 0.5, "minimum averaging depth [m]")
  deallocate(CS)
  call test_fixture_end(fx)

  call test_fixture_init(fx, "waves_statistical_defaults", [ character(len=80) :: 'USE_LA_LI2016 = True' ])
  allocate(CS)
  call MOM_wave_interface_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, CS, fx%diag)
  call check_rel(error, CS%rho_air * fx%US%R_to_kg_m3, 1.225, "default air density [kg m-3]")
  call check_rel(error, CS%nu_air / fx%US%m2_s_to_Z2_T, 1.0e-6, "default air viscosity [m2 s-1]")
  call check_rel(error, CS%vonKar, 0.4, "default von Karman constant")
  call check_rel(error, CS%rho_ocn, fx%GV%Rho0, "default ocean surface density is RHO_0")
  call check_rel(error, CS%SWH_from_u10sq / (fx%US%m_to_Z * fx%US%L_T_to_m_s**2), 0.0246, &
                 "default wave height factor [s2 m-1]")
  call check_rel(error, CS%Charnock_min, 0.028, "default minimum Charnock coefficient")
  call check_rel(error, CS%Charnock_slope_U10 / fx%US%L_T_to_m_s, 0.0017, "default Charnock slope [s m-1]")
  call check_rel(error, CS%Charnock_intercept, -0.005, "default Charnock intercept")
  call check_rel(error, CS%LA_FracHBL, 0.04, "default averaging depth ratio")
  call check_rel(error, CS%LA_HBL_min * fx%US%Z_to_m, 0.1, "default minimum averaging depth [m]")
  deallocate(CS)
  call test_fixture_end(fx)
end subroutine test_init_unused

!> The options of each wave method are read, and the values with dimensions are rescaled
subroutine test_init_methods(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(wave_parameters_CS), pointer :: CS => NULL() ! The wave control structure
  real :: kw(3) ! The wavenumbers returned by the query [m-1]
  real :: kz(3) ! The wavenumbers returned by the query in rescaled units [Z-1 ~> m-1]
  integer :: nb

  call setup_waves(fx, "waves_testprof", [ character(len=80) :: 'WAVE_METHOD = "TEST_PROFILE"', &
      'TP_STKX_SURF = 0.2', 'TP_STKY_SURF = 0.05', 'TP_WVL = 30.0' ], CS)
  call check(error, CS%UseWaves, more="waves are used")
  call check(error, CS%WaveMethod, 0, more="test profile method")
  call check(error, get_wave_method(CS), "TEST_PROFILE", more="test profile name")
  call check_rel(error, CS%TP_STKX0 * fx%US%L_T_to_m_s, 0.2, "test profile zonal Stokes drift [m s-1]")
  call check_rel(error, CS%TP_STKY0 * fx%US%L_T_to_m_s, 0.05, "test profile meridional Stokes drift [m s-1]")
  call check_rel(error, CS%TP_WVL * fx%US%Z_to_m, 30.0, "test profile wavelength [m]")
  call check(error, allocated(CS%Us_x) .and. allocated(CS%Us_y), more="the Stokes drift profiles are allocated")
  call check(error, allocated(CS%La_turb) .and. allocated(CS%US0_x) .and. allocated(CS%US0_y), &
             more="the surface Stokes drift and Langmuir number are allocated")
  call check(error, allocated(CS%KvS), .false., more="there is no Stokes viscosity without Stokes mixing")
  call finish(fx, CS)

  call setup_waves(fx, "waves_testprof_defaults", [ character(len=80) :: 'WAVE_METHOD = "TEST_PROFILE"' ], CS)
  call check_rel(error, CS%TP_STKX0 * fx%US%L_T_to_m_s, 0.1, "default test profile zonal Stokes drift [m s-1]")
  call check_rel(error, CS%TP_STKY0 * fx%US%L_T_to_m_s + 1.0, 1.0, "default test profile meridional Stokes drift")
  call check_rel(error, CS%TP_WVL * fx%US%Z_to_m, 50.0, "default test profile wavelength [m]")
  call finish(fx, CS)

  call setup_bands(fx, "waves_bands_input", CS)
  call check(error, CS%WaveMethod, 1, more="surface bands method")
  call check(error, get_wave_method(CS), "SURFACE_BANDS", more="surface bands name")
  call check(error, CS%DataSource, 3, more="prescribed input source")
  call check(error, CS%PartitionMode, 0, more="wavenumber partition")
  call check(error, CS%NumBands, 2, more="number of bands")
  call check_rel(error, CS%WaveNum_Cen(1) * fx%US%m_to_Z, 0.05, "first wavenumber [m-1]")
  call check_rel(error, CS%WaveNum_Cen(2) * fx%US%m_to_Z, 0.4, "second wavenumber [m-1]")
  call check_rel(error, CS%PrescribedSurfStkX(1) * fx%US%L_T_to_m_s, 0.08, "first zonal Stokes drift [m s-1]")
  call check_rel(error, CS%PrescribedSurfStkX(2) * fx%US%L_T_to_m_s, 0.04, "second zonal Stokes drift [m s-1]")
  call check_rel(error, CS%PrescribedSurfStkY(1) * fx%US%L_T_to_m_s, 0.02, "first meridional Stokes drift [m s-1]")
  call check_rel(error, CS%PrescribedSurfStkY(2) * fx%US%L_T_to_m_s, 0.01, "second meridional Stokes drift [m s-1]")
  call check(error, size(CS%STKx0, 3), 2, more="surface Stokes drift has a layer for each band")
  call query_wave_properties(CS, NumBands=nb, Wavenumbers=kw)
  call check(error, nb, 2, more="queried number of bands")
  call check_rel(error, kw(1) * fx%US%m_to_Z, 0.05, "queried first wavenumber, rescaled units [m-1]")
  call query_wave_properties(CS, Wavenumbers=kw, US=fx%US)
  call check_real_array(error, kw(1:2), [0.05, 0.4], more="queried wavenumbers in MKS units [m-1]", thr=1.0e-12)
  call query_wave_properties(CS, Wavenumbers=kz)
  call check_rel(error, kz(2), CS%WaveNum_Cen(2), "queried wavenumber without scaling is the stored one")
  call finish(fx, CS)

  call setup_waves(fx, "waves_bands_defaults", [ character(len=80) :: 'WAVE_METHOD = "SURFACE_BANDS"', &
      'SURFBAND_SOURCE = "INPUT"' ], CS)
  call check(error, CS%NumBands, 1, more="one band by default")
  call check_rel(error, CS%WaveNum_Cen(1) * fx%US%m_to_Z, 0.12566, "default wavenumber [m-1]")
  call check_rel(error, CS%PrescribedSurfStkX(1) * fx%US%L_T_to_m_s, 0.15, "default zonal Stokes drift [m s-1]")
  call check_rel(error, CS%PrescribedSurfStkY(1) * fx%US%L_T_to_m_s + 1.0, 1.0, "default meridional Stokes drift")
  call check(error, CS%Homogenize_Surfbands, .false., more="no homogenization by default")
  call finish(fx, CS)

  call setup_waves(fx, "waves_bands_coupler", [ character(len=80) :: 'WAVE_METHOD = "SURFACE_BANDS"', &
      'SURFBAND_SOURCE = "COUPLER"', 'STK_BAND_COUPLER = 3', 'SURFBAND_WAVENUMBERS = 0.1, 0.2, 0.3' ], CS)
  call check(error, CS%DataSource, 2, more="coupler source")
  call check(error, CS%NumBands, 3, more="number of coupler bands")
  call check_rel(error, CS%WaveNum_Cen(3) * fx%US%m_to_Z, 0.3, "third coupler wavenumber [m-1]")
  call check(error, allocated(CS%UStk_Hb) .and. allocated(CS%VStk_Hb) .and. allocated(CS%Omega_w2x), &
             more="coupler bands are allocated")
  call check(error, size(CS%UStk_Hb, 3), 3, more="the band spectrum has a layer for each band")
  call finish(fx, CS)

  call setup_waves(fx, "waves_dhh85", [ character(len=80) :: 'WAVE_METHOD = "DHH85"', 'DHH85_AGE_FP = True', &
      'DHH85_AGE = 1.5', 'DHH85_WIND = 12.0', 'DHH85_MIN_WAVE_FREQ = 0.2', 'DHH85_MAX_WAVE_FREQ = 8.0', &
      'STATIC_DHH85 = True' ], CS)
  call check(error, CS%WaveMethod, 2, more="DHH85 method")
  call check(error, get_wave_method(CS), "DHH85", more="DHH85 name")
  call check(error, CS%WaveAgePeakFreq, more="wave age sets the peak frequency")
  call check(error, CS%StaticWaves, more="static waves")
  call check_rel(error, CS%WaveAge, 1.5, "wave age")
  call check_rel(error, CS%WaveWind * fx%US%L_T_to_m_s, 12.0, "wind speed [m s-1]")
  call check_rel(error, CS%omega_min / fx%US%T_to_s, 0.2, "minimum frequency [s-1]")
  call check_rel(error, CS%omega_max / fx%US%T_to_s, 8.0, "maximum frequency [s-1]")
  call finish(fx, CS)

  call setup_waves(fx, "waves_dhh85_defaults", [ character(len=80) :: 'WAVE_METHOD = "DHH85"' ], CS)
  call check(error, CS%WaveAgePeakFreq, .false., more="default peak frequency")
  call check_rel(error, CS%WaveAge, 1.2, "default wave age")
  call check_rel(error, CS%WaveWind * fx%US%L_T_to_m_s, 10.0, "default wind speed [m s-1]")
  call check_rel(error, CS%omega_min / fx%US%T_to_s, 0.1, "default minimum frequency [s-1]")
  call check_rel(error, CS%omega_max / fx%US%T_to_s, 10.0, "default maximum frequency [s-1]")
  call check(error, CS%StaticWaves, .false., more="default is to update the waves")
  call finish(fx, CS)

  call setup_waves(fx, "waves_lf17", [ character(len=80) :: 'WAVE_METHOD = "LF17"' ], CS)
  call check(error, CS%WaveMethod, 3, more="LF17 method")
  call check_rel(error, CS%vonKar, 0.4, "von Karman constant of the waves")
  call finish(fx, CS)

  call setup_waves(fx, "waves_efactor", [ character(len=80) :: 'WAVE_METHOD = "EFACTOR"' ], CS)
  call check(error, CS%WaveMethod, 4, more="EFACTOR method")
  call check(error, get_wave_method(CS), "EFACTOR", more="EFACTOR name")
  call finish(fx, CS)
end subroutine test_init_methods

!> The Stokes terms, the Langmuir number options and the arrays of the Stokes drift tendency are read
subroutine test_init_options(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(wave_parameters_CS), pointer :: CS => NULL() ! The wave control structure

  call setup_waves(fx, "waves_flags", [ character(len=80) :: 'WAVE_METHOD = "EFACTOR"', 'STOKES_VF = True', &
      'PASSIVE_STOKES_VF = True', 'STOKES_PGF = True', 'ROBUST_STOKES_PGF = False', 'PASSIVE_STOKES_PGF = True', &
      'STOKES_DDT = True', 'PASSIVE_STOKES_DDT = True', 'LA_MISALIGNMENT = True', 'MIN_LANGMUIR = 0.1', &
      'LANGMUIR_STOKES_BACKGROUND = 1.0e-6', 'LA_DEPTH_RATIO = 0.08', 'LA_DEPTH_MIN = 0.3', &
      'WAVE_INTERFACE_ANSWER_DATE = 20221231' ], CS)
  call check(error, CS%Stokes_VF, more="Stokes vortex force")
  call check(error, CS%Passive_Stokes_VF, more="passive Stokes vortex force")
  call check(error, CS%Stokes_PGF, more="Stokes pressure gradient force")
  call check(error, CS%robust_Stokes_PGF, .false., more="non-robust Stokes pressure gradient force")
  call check(error, CS%Passive_Stokes_PGF, more="passive Stokes pressure gradient force")
  call check(error, CS%Stokes_DDT, more="Stokes tendency")
  call check(error, CS%Passive_Stokes_DDT, more="passive Stokes tendency")
  call check(error, CS%LA_Misalignment, more="misalignment")
  call check_rel(error, CS%La_min, 0.1, "minimum Langmuir number")
  call check_rel(error, CS%La_Stk_backgnd * fx%US%L_T_to_m_s, 1.0e-6, "background Stokes drift [m s-1]")
  call check_rel(error, CS%LA_FracHBL, 0.08, "averaging depth ratio")
  call check_rel(error, CS%LA_HBL_min * fx%US%Z_to_m, 0.3, "minimum averaging depth [m]")
  call check(error, CS%answer_date, 20221231, more="answer date")
  call check(error, allocated(CS%ddt_Us_x) .and. allocated(CS%ddt_Us_y), more="tendencies are allocated")
  call check(error, allocated(CS%Us_x_from_ddt) .and. allocated(CS%Us_y_from_ddt), more="checks are allocated")
  call finish(fx, CS)

  call setup_waves(fx, "waves_flag_defaults", [ character(len=80) :: 'WAVE_METHOD = "EFACTOR"' ], CS)
  call check(error, CS%Stokes_VF .or. CS%Passive_Stokes_VF .or. CS%Stokes_PGF .or. CS%Stokes_DDT, .false., &
             more="the Stokes terms are off by default")
  call check(error, CS%robust_Stokes_PGF, more="robust Stokes pressure gradient force by default")
  call check(error, CS%LA_Misalignment, .false., more="no misalignment by default")
  call check_rel(error, CS%La_min, 0.05, "default minimum Langmuir number")
  call check_rel(error, CS%La_Stk_backgnd * fx%US%L_T_to_m_s, 1.0e-10, "default background Stokes drift [m s-1]")
  call check(error, CS%answer_date >= 20230103, more="the default answer date is the latest")
  call check(error, allocated(CS%ddt_Us_x), .false., more="no tendencies without STOKES_DDT")
  call finish(fx, CS)
end subroutine test_init_options

!> The Stokes drift of the test profile at the layer midpoint is U0 exp(-4 pi |z| / wavelength), and the Langmuir
!! number averages the profile over the top 0.1 m, which is within the top layer.
subroutine test_test_profile(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(wave_parameters_CS), pointer :: CS => NULL() ! The wave control structure
  real, allocatable :: dz(:,:,:), ustar(:,:) ! Thicknesses [Z ~> m] and friction velocity [Z T-1 ~> m s-1]
  real :: zmid, expect, La, avg
  integer :: i, j, k, I0

  call setup_waves(fx, "waves_testprof_update", [ character(len=80) :: 'WAVE_METHOD = "TEST_PROFILE"', &
      'TP_STKX_SURF = 0.2', 'TP_STKY_SURF = 0.05', 'TP_WVL = 30.0' ], CS)
  call columns(fx, dz, ustar)
  call Update_Surface_Waves(fx%G, fx%GV, fx%US, fx%Time, set_time(60), CS)
  call Update_Stokes_Drift(fx%G, fx%GV, fx%US, CS, dz, ustar, 60.0 * fx%US%s_to_T, .false.)
  do j=fx%G%jsc,fx%G%jec ; do I0=fx%G%iscB,fx%G%iecB
    zmid = 0.0
    do k=1,nz
      zmid = zmid - dz_m(k) * 0.5
      expect = 0.2 * exp(4.0 * pi * zmid / 30.0)
      call check_rel(error, CS%Us_x(I0,j,k) * fx%US%L_T_to_m_s, expect, &
          "zonal Stokes drift of the test profile [m s-1]")
      zmid = zmid - dz_m(k) * 0.5
    enddo
  enddo ; enddo
  do J=fx%G%jscB,fx%G%jecB ; do i=fx%G%isc,fx%G%iec
    zmid = 0.0
    do k=1,nz
      zmid = zmid - dz_m(k) * 0.5
      expect = 0.05 * exp(4.0 * pi * zmid / 30.0)
      call check_rel(error, CS%Us_y(i,J,k) * fx%US%L_T_to_m_s, expect, &
          "meridional Stokes drift of the test profile [m s-1]")
      zmid = zmid - dz_m(k) * 0.5
    enddo
  enddo ; enddo
  ! The surface layer average is of the top layer, which is the first layer value, as 0.04 * 1 m < 0.1 m
  avg = sqrt((0.2 * exp(4.0 * pi * (-0.5) / 30.0))**2 + (0.05 * exp(4.0 * pi * (-0.5) / 30.0))**2)
  expect = max(La_min, sqrt(ustar_mks / (avg + La_Stk_bg)))
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_rel(error, CS%La_turb(i,j), expect, "turbulent Langmuir number of the test profile")
  enddo ; enddo
  ! The same value comes from the direct call.
  call get_Langmuir_Number(La, fx%G, fx%GV, fx%US, dz(fx%G%isc,fx%G%jsc,1), ustar(fx%G%isc,fx%G%jsc), &
                           fx%G%isc, fx%G%jsc, dz(fx%G%isc,fx%G%jsc,:), CS)
  call check_rel(error, La, expect, "Langmuir number from the direct call")
  call finish(fx, CS)
end subroutine test_test_profile

!> Surface bands give the layer averaged Stokes drift of each band summed over the bands, the sum of the bands at
!! the surface, and the turbulent Langmuir number of the average over the top 0.1 m.
subroutine test_surfbands(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(wave_parameters_CS), pointer :: CS => NULL() ! The wave control structure
  real, allocatable :: dz(:,:,:), ustar(:,:) ! Thicknesses [Z ~> m] and friction velocity [Z T-1 ~> m s-1]
  real, parameter :: kw(2) = [0.05, 0.4] ! The wavenumbers of the bands [m-1]
  real, parameter :: ux(2) = [0.08, 0.04], uy(2) = [0.02, 0.01] ! The surface Stokes drifts of the bands [m s-1]
  real :: zt, ex, ey, avgx, avgy, expect, La
  integer :: i, j, k, b, I0

  call setup_bands(fx, "waves_surfbands", CS)
  call columns(fx, dz, ustar)
  call Update_Surface_Waves(fx%G, fx%GV, fx%US, fx%Time, set_time(60), CS)
  do b=1,2
    call check_rel(error, CS%STKx0(fx%G%isc,fx%G%jsc,b) * fx%US%L_T_to_m_s, ux(b), "surface band zonal Stokes drift")
    call check_rel(error, CS%STKy0(fx%G%isc,fx%G%jsc,b) * fx%US%L_T_to_m_s, uy(b), &
        "surface band meridional Stokes drift")
  enddo
  call Update_Stokes_Drift(fx%G, fx%GV, fx%US, CS, dz, ustar, 60.0 * fx%US%s_to_T, .false.)
  do j=fx%G%jsc,fx%G%jec ; do I0=fx%G%iscB,fx%G%iecB
    zt = 0.0
    do k=1,nz
      ex = 0.0
      do b=1,2 ; ex = ex + band_avg(ux(b), kw(b), zt, dz_m(k)) ; enddo
      call check_rel(error, CS%Us_x(I0,j,k) * fx%US%L_T_to_m_s, ex, "layer averaged zonal Stokes drift [m s-1]")
      zt = zt + dz_m(k)
    enddo
    call check_rel(error, CS%Us0_x(I0,j) * fx%US%L_T_to_m_s, sum(ux), "surface zonal Stokes drift is the band sum")
  enddo ; enddo
  do J=fx%G%jscB,fx%G%jecB ; do i=fx%G%isc,fx%G%iec
    zt = 0.0
    do k=1,nz
      ey = 0.0
      do b=1,2 ; ey = ey + band_avg(uy(b), kw(b), zt, dz_m(k)) ; enddo
      call check_rel(error, CS%Us_y(i,J,k) * fx%US%L_T_to_m_s, ey, "layer averaged meridional Stokes drift [m s-1]")
      zt = zt + dz_m(k)
    enddo
    call check_rel(error, CS%Us0_y(i,J) * fx%US%L_T_to_m_s, sum(uy), "surface meridional Stokes drift is the band sum")
  enddo ; enddo
  ! Langmuir number from the average over 0.1 m, as 0.04 * 1 m < 0.1 m
  avgx = sl_avg_bands(ux, kw, 0.1) ; avgy = sl_avg_bands(uy, kw, 0.1)
  expect = max(La_min, sqrt(ustar_mks / (sqrt(avgx**2 + avgy**2) + La_Stk_bg)))
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_rel(error, CS%La_turb(i,j), expect, "turbulent Langmuir number of the bands")
  enddo ; enddo
  ! A deeper boundary layer, averaged over 4 % of 100 m = 4 m, with the fraction in LA_DEPTH_RATIO
  call get_Langmuir_Number(La, fx%G, fx%GV, fx%US, 100.0 * fx%US%m_to_Z, ustar(fx%G%isc,fx%G%jsc), &
                           fx%G%isc, fx%G%jsc, dz(fx%G%isc,fx%G%jsc,:), CS)
  avgx = sl_avg_bands(ux, kw, 4.0) ; avgy = sl_avg_bands(uy, kw, 4.0)
  call check_rel(error, La, max(La_min, sqrt(ustar_mks / (sqrt(avgx**2 + avgy**2) + La_Stk_bg))), &
                 "Langmuir number averaged over 4 m")
  ! The Langmuir number grows as the Stokes drift is averaged over a greater depth
  call get_Langmuir_Number(La, fx%G, fx%GV, fx%US, 1000.0 * fx%US%m_to_Z, ustar(fx%G%isc,fx%G%jsc), &
                           fx%G%isc, fx%G%jsc, dz(fx%G%isc,fx%G%jsc,:), CS)
  avgx = sl_avg_bands(ux, kw, 40.0) ; avgy = sl_avg_bands(uy, kw, 40.0)
  call check_rel(error, La, max(La_min, sqrt(ustar_mks / (sqrt(avgx**2 + avgy**2) + La_Stk_bg))), &
                 "Langmuir number averaged over 40 m")
  call finish(fx, CS)
end subroutine test_surfbands

!> With an answer date before 2023, layers that are thicker than SURFBAND_MIN_THICK_AVG use the exact layer
!! average, and thinner layers use the value at the midpoint of the layer.
subroutine test_old_dates(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(wave_parameters_CS), pointer :: CS => NULL() ! The wave control structure
  real, allocatable :: dz(:,:,:), ustar(:,:) ! Thicknesses [Z ~> m] and friction velocity [Z T-1 ~> m s-1]
  real, parameter :: kw(2) = [0.05, 0.4] ! The wavenumbers of the bands [m-1]
  real, parameter :: ux(2) = [0.08, 0.04], uy(2) = [0.02, 0.01] ! The surface Stokes drifts of the bands [m s-1]
  real :: zt, ex, ey
  integer :: i, j, k, b

  call setup_bands(fx, "waves_old_dates", CS, [ character(len=80) :: 'WAVE_INTERFACE_ANSWER_DATE = 20221231', &
                                              'SURFBAND_MIN_THICK_AVG = 1.5' ])
  call check_rel(error, CS%Stokes_min_thick_avg * fx%US%Z_to_m, 1.5, "minimum thickness for the average [m]")
  call columns(fx, dz, ustar)
  call Update_Surface_Waves(fx%G, fx%GV, fx%US, fx%Time, set_time(60), CS)
  call Update_Stokes_Drift(fx%G, fx%GV, fx%US, CS, dz, ustar, 60.0 * fx%US%s_to_T, .false.)
  j = fx%G%jsc ; i = fx%G%iscB
  zt = 0.0
  do k=1,nz
    ex = 0.0 ; ey = 0.0
    do b=1,2
      if (dz_m(k) > 1.5) then
        ex = ex + band_avg(ux(b), kw(b), zt, dz_m(k))
        ey = ey + band_avg(uy(b), kw(b), zt, dz_m(k))
      else  ! The value at the midpoint
        ex = ex + ux(b) * exp(-2.0 * kw(b) * (zt + 0.5*dz_m(k)))
        ey = ey + uy(b) * exp(-2.0 * kw(b) * (zt + 0.5*dz_m(k)))
      endif
    enddo
    call check_rel(error, CS%Us_x(i,j,k) * fx%US%L_T_to_m_s, ex, "zonal Stokes drift with the older answers [m s-1]")
    call check_rel(error, CS%Us_y(fx%G%isc,fx%G%jscB,k) * fx%US%L_T_to_m_s, ey, &
                   "meridional Stokes drift with the older answers [m s-1]")
    zt = zt + dz_m(k)
  enddo
  ! The midpoint value of the thin top layer is not the average of the layer
  call check(error, abs(CS%Us_x(i,j,1) * fx%US%L_T_to_m_s - sum([(band_avg(ux(b), kw(b), 0.0, 1.0), b=1,2)])) > &
             1.0e-8, more="the midpoint value of a thin layer differs from the average")
  call finish(fx, CS)
end subroutine test_old_dates

!> Bands given by frequency use the wavenumber omega**2 / g, so setting the frequencies of the bands from the
!! wavenumbers gives the same profiles as the wavenumber bands, with both the older and the newer answers.
subroutine test_freq_mode(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(wave_parameters_CS), pointer :: CS => NULL() ! The wave control structure
  real, allocatable :: dz(:,:,:), ustar(:,:) ! Thicknesses [Z ~> m] and friction velocity [Z T-1 ~> m s-1]
  real, allocatable :: ref_x(:), ref_y(:) ! The wavenumber partitioned profiles [L T-1 ~> m s-1]
  integer :: i, j, k, pass
  character(len=80) :: dates(2)

  dates = [ character(len=80) :: 'WAVE_INTERFACE_ANSWER_DATE = 20221231', 'WAVE_INTERFACE_ANSWER_DATE = 20240101' ]
  do pass=1,2
    call setup_bands(fx, "waves_freq_mode", CS, [ dates(pass), 'SURFBAND_MIN_THICK_AVG = 1.5' ])
    call columns(fx, dz, ustar)
    call Update_Surface_Waves(fx%G, fx%GV, fx%US, fx%Time, set_time(60), CS)
    call Update_Stokes_Drift(fx%G, fx%GV, fx%US, CS, dz, ustar, 60.0 * fx%US%s_to_T, .false.)
    i = fx%G%iscB ; j = fx%G%jsc
    allocate(ref_x(nz), ref_y(nz))
    ref_x(:) = CS%Us_x(i,j,:) ; ref_y(:) = CS%Us_y(fx%G%isc,fx%G%jscB,:)
    CS%PartitionMode = 1
    allocate(CS%Freq_Cen(2))
    CS%Freq_Cen(:) = sqrt(CS%WaveNum_Cen(:) * CS%g_Earth)
    call Update_Stokes_Drift(fx%G, fx%GV, fx%US, CS, dz, ustar, 60.0 * fx%US%s_to_T, .false.)
    do k=1,nz
      call check_real(error, CS%Us_x(i,j,k), ref_x(k), more="zonal Stokes drift of frequency bands", thr=1.0e-11, &
                      rel=.true.)
      call check_real(error, CS%Us_y(fx%G%isc,fx%G%jscB,k), ref_y(k), &
          more="meridional Stokes drift of frequency bands", &
                      thr=1.0e-11, rel=.true.)
    enddo
    deallocate(ref_x, ref_y)
    call finish(fx, CS)
  enddo
end subroutine test_freq_mode

!> The Langmuir number is sqrt(ustar / Stokes), is bounded below by MIN_LANGMUIR, and is large but finite
!! where there is no Stokes drift or the friction velocity is tiny
subroutine test_langmuir_limits(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(wave_parameters_CS), pointer :: CS => NULL() ! The wave control structure
  real, allocatable :: dz(:,:,:), ustar(:,:) ! Thicknesses [Z ~> m] and friction velocity [Z T-1 ~> m s-1]
  real :: La, us, prev, u0
  integer :: i, j, n

  call setup_waves(fx, "waves_la_limits", [ character(len=80) :: 'WAVE_METHOD = "SURFACE_BANDS"', &
      'SURFBAND_SOURCE = "INPUT"', 'SURFBAND_NB = 1', 'SURFBAND_WAVENUMBERS = 0.1', &
      'SURFBAND_STOKES_X = 0.1', 'SURFBAND_STOKES_Y = 0.0' ], CS)
  call columns(fx, dz, ustar)
  i = fx%G%isc ; j = fx%G%jsc
  call Update_Surface_Waves(fx%G, fx%GV, fx%US, fx%Time, set_time(60), CS)
  ! With a 0.1 m s-1 drift of wavenumber 0.1 m-1, the average over 0.1 m is 0.1 (1 - exp(-0.02)) / 0.02
  u0 = 0.1 * (1.0 - exp(-0.02)) / 0.02
  call get_Langmuir_Number(La, fx%G, fx%GV, fx%US, 1.0 * fx%US%m_to_Z, 0.01 * fx%US%m_to_Z * fx%US%T_to_s, i, j, &
                           dz(i,j,:), CS)
  call check_rel(error, La, sqrt(0.01 / (u0 + La_Stk_bg)), "Langmuir number sqrt(ustar / Stokes)")
  ! La scales as the square root of the friction velocity, until it reaches the minimum
  prev = 0.0
  do n=1,6
    us = 1.0e-3 * 2.0**n
    call get_Langmuir_Number(La, fx%G, fx%GV, fx%US, 1.0 * fx%US%m_to_Z, us * fx%US%m_to_Z * fx%US%T_to_s, i, j, &
                             dz(i,j,:), CS)
    call check_rel(error, La, max(La_min, sqrt(us / (u0 + La_Stk_bg))), "Langmuir number for a range of ustar")
    call check(error, La >= prev, more="Langmuir number does not decrease with the friction velocity")
    prev = La
  enddo
  ! A tiny friction velocity, and none, are capped at the minimum Langmuir number
  call get_Langmuir_Number(La, fx%G, fx%GV, fx%US, 1.0 * fx%US%m_to_Z, 1.0e-12 * fx%US%m_to_Z * fx%US%T_to_s, i, j, &
                           dz(i,j,:), CS)
  call check_rel(error, La, La_min, "tiny friction velocity gives the minimum Langmuir number")
  call get_Langmuir_Number(La, fx%G, fx%GV, fx%US, 1.0 * fx%US%m_to_Z, 0.0, i, j, dz(i,j,:), CS)
  call check_rel(error, La, La_min, "no friction velocity gives the minimum Langmuir number")
  ! With no Stokes drift the background Stokes drift keeps the Langmuir number finite and large
  CS%STKx0(:,:,:) = 0.0
  call get_Langmuir_Number(La, fx%G, fx%GV, fx%US, 1.0 * fx%US%m_to_Z, 0.01 * fx%US%m_to_Z * fx%US%T_to_s, i, j, &
                           dz(i,j,:), CS)
  call check_rel(error, La, sqrt(0.01 / La_Stk_bg), "no Stokes drift gives sqrt(ustar / background)")
  call check(error, La < huge(La), more="no Stokes drift gives a finite Langmuir number")
  call finish(fx, CS)
end subroutine test_langmuir_limits

!> With LA_MISALIGNMENT, or the override argument, the Langmuir number is divided by the square root of the cosine
!! of the angle between the wave direction and the shear direction, which is bounded below by 1e-4 in the root.
!! The shear is taken between the surface layer and the first layer below the averaging depth.
subroutine test_misalign(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(wave_parameters_CS), pointer :: CS => NULL() ! The wave control structure
  real, allocatable :: dz(:,:,:), ustar(:,:) ! Thicknesses [Z ~> m] and friction velocity [Z T-1 ~> m s-1]
  real :: La0, La, uh(nz), vh(nz), shear
  integer :: i, j, k

  call setup_waves(fx, "waves_misalign", [ character(len=80) :: 'WAVE_METHOD = "SURFACE_BANDS"', &
      'SURFBAND_SOURCE = "INPUT"', 'SURFBAND_NB = 1', 'SURFBAND_WAVENUMBERS = 0.1', &
      'SURFBAND_STOKES_X = 0.1', 'SURFBAND_STOKES_Y = 0.0', 'LA_MISALIGNMENT = True' ], CS)
  call columns(fx, dz, ustar)
  i = fx%G%isc ; j = fx%G%jsc
  call Update_Surface_Waves(fx%G, fx%GV, fx%US, fx%Time, set_time(60), CS)
  ! A shear at 60 degrees from the x-axis between layers 1 and 2, which is the first below the averaging depth
  shear = 0.05
  do k=1,nz ; uh(k) = 0.4 - real(k-1) * shear ; vh(k) = 0.3 - real(k-1) * shear * sqrt(3.0) ; enddo
  uh(3:) = 0.0 ; vh(3:) = 0.0   ! These do not matter, as the shear is that of the first two layers.
  call get_Langmuir_Number(La0, fx%G, fx%GV, fx%US, 1.0 * fx%US%m_to_Z, ustar(i,j), i, j, dz(i,j,:), CS, &
                           U_H=uh * fx%US%m_s_to_L_T, V_H=vh * fx%US%m_s_to_L_T, Override_MA=.false.)
  call get_Langmuir_Number(La, fx%G, fx%GV, fx%US, 1.0 * fx%US%m_to_Z, ustar(i,j), i, j, dz(i,j,:), CS, &
                           U_H=uh * fx%US%m_s_to_L_T, V_H=vh * fx%US%m_s_to_L_T)
  call check_rel(error, La, La0 / sqrt(cos(pi / 3.0)), "60 degree misalignment multiplies La by 1/sqrt(cos 60)")
  call check(error, La > La0, more="misalignment increases the Langmuir number")
  ! Shear along the waves does not change La, and shear against them is bounded
  uh(1:2) = [0.4, 0.2] ; vh(1:2) = [0.3, 0.3]
  call get_Langmuir_Number(La, fx%G, fx%GV, fx%US, 1.0 * fx%US%m_to_Z, ustar(i,j), i, j, dz(i,j,:), CS, &
                           U_H=uh * fx%US%m_s_to_L_T, V_H=vh * fx%US%m_s_to_L_T)
  call check_rel(error, La, La0, "shear along the waves does not change La")
  uh(1:2) = [0.2, 0.4]
  call get_Langmuir_Number(La, fx%G, fx%GV, fx%US, 1.0 * fx%US%m_to_Z, ustar(i,j), i, j, dz(i,j,:), CS, &
                           U_H=uh * fx%US%m_s_to_L_T, V_H=vh * fx%US%m_s_to_L_T)
  call check_rel(error, La, La0 * 1.0e4, "shear against the waves is bounded by cos >= 1e-8")
  uh(1:2) = [0.4, 0.4] ; vh(1:2) = [0.3, 0.1]
  call get_Langmuir_Number(La, fx%G, fx%GV, fx%US, 1.0 * fx%US%m_to_Z, ustar(i,j), i, j, dz(i,j,:), CS, &
                           U_H=uh * fx%US%m_s_to_L_T, V_H=vh * fx%US%m_s_to_L_T)
  call check_rel(error, La, La0 * 1.0e4, "shear across the waves is bounded by cos >= 1e-8")
  ! The override turns misalignment off, so the Stokes drift of Update_Stokes_Drift needs no velocities
  call get_Langmuir_Number(La, fx%G, fx%GV, fx%US, 1.0 * fx%US%m_to_Z, ustar(i,j), i, j, dz(i,j,:), CS, &
                           Override_MA=.false.)
  call check_rel(error, La, La0, "the override turns misalignment off")
  ! With a deeper averaging depth (4 m for a 100 m boundary layer) the shear is taken to the third layer, the first
  ! with its center below 4 m.
  uh(:) = [0.4, 0.3, 0.2, 0.1, 0.0] ; vh(:) = [0.0, 1.0, 0.0, 0.0, 0.0]
  call get_Langmuir_Number(La0, fx%G, fx%GV, fx%US, 100.0 * fx%US%m_to_Z, ustar(i,j), i, j, dz(i,j,:), CS, &
                           Override_MA=.false.)
  call get_Langmuir_Number(La, fx%G, fx%GV, fx%US, 100.0 * fx%US%m_to_Z, ustar(i,j), i, j, dz(i,j,:), CS, &
                           U_H=uh * fx%US%m_s_to_L_T, V_H=vh * fx%US%m_s_to_L_T)
  ! The shear is (U1-U3, V1-V3) = (0.2, 0), along the waves.  Shear to layer 2 would be (0.1, -1.0).
  call check_rel(error, La, La0, "shear is between the first layer and the first center below the averaging depth")
  call finish(fx, CS)
end subroutine test_misalign

!> The Langmuir number from a profile of Stokes drift averages the profile over the averaging depth, with the
!! weights of the thicknesses of the layers or parts of layers that it covers.  The wave profile methods use this.
subroutine test_la_profile(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(wave_parameters_CS), pointer :: CS => NULL() ! The wave control structure
  real, allocatable :: dz(:,:,:), ustar(:,:) ! Thicknesses [Z ~> m] and friction velocity [Z T-1 ~> m s-1]
  real :: prof(nz), avg, La, expect
  real :: dz1(nz) ! The thicknesses [Z ~> m]
  real :: pr_in(nz) ! The profile [A]
  integer :: i, j, k

  call setup_waves(fx, "waves_la_profile", [ character(len=80) :: 'WAVE_METHOD = "TEST_PROFILE"', &
      'TP_STKX_SURF = 0.3', 'TP_STKY_SURF = 0.0', 'TP_WVL = 20.0' ], CS)
  call columns(fx, dz, ustar)
  call Update_Surface_Waves(fx%G, fx%GV, fx%US, fx%Time, set_time(60), CS)
  call Update_Stokes_Drift(fx%G, fx%GV, fx%US, CS, dz, ustar, 60.0 * fx%US%s_to_T, .false.)
  i = fx%G%isc ; j = fx%G%jsc
  do k=1,nz ; prof(k) = 0.3 * exp(4.0 * pi * (-sum(dz_m(1:k-1)) - 0.5*dz_m(k)) / 20.0) ; enddo
  ! Averaging depths of 1.6 m (HBL = 40 m, into the second layer), 3 m (exactly two layers), and 17 m (the column)
  call get_Langmuir_Number(La, fx%G, fx%GV, fx%US, 40.0 * fx%US%m_to_Z, ustar(i,j), i, j, dz(i,j,:), CS)
  avg = (prof(1) * 1.0 + prof(2) * 0.6) / 1.6
  call check_rel(error, La, max(La_min, sqrt(ustar_mks / (avg + La_Stk_bg))), "averaging depth in the second layer")
  call get_Langmuir_Number(La, fx%G, fx%GV, fx%US, 75.0 * fx%US%m_to_Z, ustar(i,j), i, j, dz(i,j,:), CS)
  avg = (prof(1) * 1.0 + prof(2) * 2.0) / 3.0
  call check_rel(error, La, max(La_min, sqrt(ustar_mks / (avg + La_Stk_bg))), "averaging depth of two layers")
  call get_Langmuir_Number(La, fx%G, fx%GV, fx%US, 1000.0 * fx%US%m_to_Z, ustar(i,j), i, j, dz(i,j,:), CS)
  ! Averaging depth of 40 m is deeper than the 20 m column: the column average
  avg = sum(prof * dz_m) / 20.0
  call check_rel(error, La, max(La_min, sqrt(ustar_mks / (avg + La_Stk_bg))), "averaging depth below the column")
  ! The averaging routine on its own, in the rescaled units
  dz1(:) = dz_m(:) * fx%US%m_to_Z
  pr_in(:) = prof(:)
  call Get_SL_Average_Prof(fx%GV, -1.6 * fx%US%m_to_Z, dz1, pr_in, avg)
  call check_rel(error, avg, (prof(1) * 1.0 + prof(2) * 0.6) / 1.6, "Get_SL_Average_Prof over 1.6 m")
  call Get_SL_Average_Prof(fx%GV, -3.0 * fx%US%m_to_Z, dz1, pr_in, avg)
  call check_rel(error, avg, (prof(1) * 1.0 + prof(2) * 2.0) / 3.0, "Get_SL_Average_Prof over two layers")
  call Get_SL_Average_Prof(fx%GV, -50.0 * fx%US%m_to_Z, dz1, pr_in, avg)
  call check_rel(error, avg, sum(prof * dz_m) / 20.0, "Get_SL_Average_Prof below the column")
  call Get_SL_Average_Prof(fx%GV, -2.5 * fx%US%m_to_Z, 0.0 * dz1, pr_in, avg)
  call check_real(error, avg, 0.0, &
      more="the average over a column with no thickness is zero, not undefined", thr=1.0e-30)
  pr_in(:) = 1.0
  call Get_SL_Average_Prof(fx%GV, -2.5 * fx%US%m_to_Z, dz1, pr_in, avg)
  call check_rel(error, avg, 1.0, "the average of a uniform profile is uniform")
  ! The band averaging routine, for one band with a wavenumber of 0.1 m-1 and a 2 m averaging depth
  expect = 0.2 * (1.0 - exp(-0.4)) / 0.4
  call Get_SL_Average_Band(fx%GV, -2.0 * fx%US%m_to_Z, 1, [0.1 / fx%US%m_to_Z], [0.2 * fx%US%m_s_to_L_T], avg)
  call check_rel(error, avg * fx%US%L_T_to_m_s, expect, "Get_SL_Average_Band for one band [m s-1]")
  call finish(fx, CS)
end subroutine test_la_profile

!> The helper functions are 1 - exp(-x) and (1 - exp(-x))/x, accurate for small x and exact otherwise
subroutine test_helpers(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: x
  integer :: n

  call check_real(error, one_minus_exp_x(0.0), 1.0, more="(1-exp(-x))/x at zero is 1", thr=1.0e-15)
  call check_real(error, one_minus_exp(0.0), 0.0, more="1-exp(-x) at zero is 0", thr=1.0e-30)
  do n=-8,2
    x = 10.0**n
    call check_real(error, one_minus_exp_x(x), (1.0 - exp(-x)) / x, more="(1-exp(-x))/x", thr=1.0e-7*max(1.0, 1.0/x), &
                    rel=.true.)
    call check_real(error, one_minus_exp(x), ref_omexp(x), more="1-exp(-x)", thr=1.0e-12, rel=.true.)
  enddo
  ! Inside the small argument branch, the Taylor series is accurate to the round-off of the quantity
  x = 1.0e-6
  call check_real(error, one_minus_exp_x(x), 1.0 - 0.5*x + x**2/6.0, more="Taylor series of (1-exp(-x))/x", &
                  thr=1.0e-15, rel=.true.)
  x = -1.0e-6
  call check_real(error, one_minus_exp(x), ref_omexp(-1.0e-6), more="1-exp(-x) for negative x", thr=1.0e-14, rel=.true.)
  ! Continuity at the switch between the series and the exact expression, at |x| = 2e-5
  call check_real(error, one_minus_exp_x(2.0e-5), one_minus_exp_x(2.0000001e-5), more="continuity at the switch", &
                  thr=1.0e-9, rel=.true.)
end subroutine test_helpers

!> The reference value of 1 - exp(-x), from its Taylor series for small x [nondim]
real function ref_omexp(x)
  real, intent(in) :: x !< The argument [nondim]

  if (abs(x) < 1.0e-2) then
    ref_omexp = x * (1.0 - x/2.0 * (1.0 - x/3.0 * (1.0 - x/4.0 * (1.0 - x/5.0 * (1.0 - x/6.0)))))
  else
    ref_omexp = 1.0 - exp(-x)
  endif
end function ref_omexp

!> The empirical Langmuir number of Li and Fox-Kemper (2017) from the friction velocity and boundary layer depth
subroutine test_lf17(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(wave_parameters_CS), pointer :: CS => NULL() ! The wave control structure
  real, allocatable :: dz(:,:,:), ustar(:,:) ! Thicknesses [Z ~> m] and friction velocity [Z T-1 ~> m s-1]
  real :: us_sl, La, u10, expect_us, expect_la, prev_la, hbl, uref
  integer :: i, j, n

  call setup_waves(fx, "waves_lf17_la", [ character(len=80) :: 'WAVE_METHOD = "LF17"' ], CS)
  call columns(fx, dz, ustar)
  i = fx%G%isc ; j = fx%G%jsc
  ! No friction velocity gives no Stokes drift and the largest value of the Langmuir number.
  call get_StokesSL_LiFoxKemper(0.0, 10.0 * fx%US%m_to_Z, fx%GV, fx%US, CS, us_sl, La)
  call check_rel(error, La, 1.0e8, "no friction velocity gives the large Langmuir number of 1e8")
  call check_real(error, us_sl, 0.0, more="no friction velocity gives no Stokes drift", thr=1.0e-30)
  ! The Langmuir number is sqrt(ustar / Stokes) with the surface layer average of the Stokes drift.
  do n=1,4
    hbl = 2.0 * 3.0**n  ! 6 to 162 m
    call get_StokesSL_LiFoxKemper(ustar_mks * fx%US%m_to_Z * fx%US%T_to_s, hbl * fx%US%m_to_Z, fx%GV, fx%US, CS, &
                                  us_sl, La)
    call check_rel(error, La, sqrt(ustar_mks / (us_sl * fx%US%L_T_to_m_s)), "LF17 La is sqrt(ustar / Stokes)")
    call lf17_reference(ustar_mks, hbl, g_mks, Rho0_mks, expect_us, expect_la, u10)
    call check_real(error, us_sl * fx%US%L_T_to_m_s, expect_us, more="LF17 surface layer Stokes drift [m s-1]", &
                    thr=5.0e-4, rel=.true.)
    call check_real(error, La, expect_la, more="LF17 Langmuir number", thr=5.0e-4, rel=.true.)
  enddo
  ! In the limit of a vanishing averaging depth, the surface layer Stokes drift is the surface Stokes drift
  ! 0.0162 U10 (up to 0.2 % from the fitted coefficients, as 0.715 + 0.302 + 0.1264 - 0.14184 = 1.00156).
  call get_StokesSL_LiFoxKemper(ustar_mks * fx%US%m_to_Z * fx%US%T_to_s, 1.0e-6 * fx%US%m_to_Z, fx%GV, fx%US, &
                                CS, us_sl, La)
  call lf17_reference(ustar_mks, 1.0e-6, g_mks, Rho0_mks, expect_us, expect_la, u10)
  call check_real(error, us_sl * fx%US%L_T_to_m_s, 0.0162 * u10 * 1.00156, more="LF17 limit of zero depth [m s-1]", &
                  thr=2.0e-3, rel=.true.)
  ! The Stokes drift averaged over the surface layer decreases with the depth of the layer
  prev_la = 0.0
  do n=0,6
    hbl = 0.5 * 2.0**n
    call get_StokesSL_LiFoxKemper(ustar_mks * fx%US%m_to_Z * fx%US%T_to_s, hbl * fx%US%m_to_Z, fx%GV, fx%US, CS, &
                                  us_sl, La)
    call check(error, La > prev_la, more="LF17 Langmuir number increases with the averaging depth")
    prev_la = La
  enddo
  ! The Stokes drift is proportional to the wind, which is nearly proportional to the friction velocity.
  uref = 0.0
  do n=1,4
    call get_StokesSL_LiFoxKemper(0.005 * real(n) * fx%US%m_to_Z * fx%US%T_to_s, 10.0 * fx%US%m_to_Z, fx%GV, fx%US, &
                                  CS, us_sl, La)
    call check(error, us_sl * fx%US%L_T_to_m_s > uref, more="LF17 Stokes drift increases with the friction velocity")
    uref = us_sl * fx%US%L_T_to_m_s
  enddo
  ! get_Langmuir_Number uses the surface layer, a fraction LA_DEPTH_RATIO of the boundary layer depth,
  ! and the waves need no allocated arrays.
  call get_Langmuir_Number(La, fx%G, fx%GV, fx%US, 100.0 * fx%US%m_to_Z, ustar(i,j), i, j, dz(i,j,:), CS)
  call get_StokesSL_LiFoxKemper(ustar(i,j), 4.0 * fx%US%m_to_Z, fx%GV, fx%US, CS, us_sl, expect_la)
  call check_rel(error, La, expect_la, "LF17 Langmuir number from get_Langmuir_Number uses 4 % of the depth")
  ! The Langmuir number from the Stokes drift update of a column
  call Update_Stokes_Drift(fx%G, fx%GV, fx%US, CS, dz, ustar, 60.0 * fx%US%s_to_T, .false.)
  call get_StokesSL_LiFoxKemper(ustar(i,j), 0.04 * dz(i,j,1), fx%GV, fx%US, CS, us_sl, expect_la)
  call check_rel(error, CS%La_turb(i,j), expect_la, "turbulent Langmuir number with LF17")
  call get_StokesSL_LiFoxKemper(ustar(i,j), 4.0 * fx%US%m_to_Z, fx%GV, fx%US, CS, us_sl, expect_la)
  ! The LF17 Langmuir number is not bounded by the minimum Langmuir number
  CS%La_min = 100.0
  call get_Langmuir_Number(La, fx%G, fx%GV, fx%US, 100.0 * fx%US%m_to_Z, ustar(i,j), i, j, dz(i,j,:), CS)
  call check_rel(error, La, expect_la, "LF17 Langmuir number is not limited by MIN_LANGMUIR")
  call finish(fx, CS)
end subroutine test_lf17

!> The 10 m wind speed [m s-1], and the Stokes drift and Langmuir number of the Li and Fox-Kemper (2017)
!! parameterization with the default coefficients, written in MKS units from the equations in the appendix of
!! Li et al. (2017), and iterating the COARE 3.5 relation between the wind and the friction velocity until
!! the wind speed is converged.
subroutine lf17_reference(ustar_w, hbl, g, rho_o, us_sl, La, u10)
  real, intent(in)  :: ustar_w !< The friction velocity of the water [m s-1]
  real, intent(in)  :: hbl     !< The averaging depth [m]
  real, intent(in)  :: g       !< The gravitational acceleration [m s-2]
  real, intent(in)  :: rho_o   !< The density of the water [kg m-3]
  real, intent(out) :: us_sl   !< The surface layer averaged Stokes drift [m s-1]
  real, intent(out) :: La      !< The Langmuir number [nondim]
  real, intent(out) :: u10     !< The 10 m wind speed [m s-1]
  ! Local variables
  real :: ua, alpha, z0, cd, uss, hm0, fp, fm, vst, kph, kst, r1, r2, r3, r4
  integer :: it

  ua = ustar_w * sqrt(rho_o / 1.225)
  u10 = ua * sqrt(1000.0)
  do it=1,200
    alpha = min(0.028, 0.0017 * u10 - 0.005)
    z0 = 0.11 * 1.0e-6 / ua + alpha * ua**2 / g
    cd = (0.4 / log(10.0 / z0))**2
    u10 = ua / sqrt(cd)
  enddo
  uss = 0.0162 * u10
  hm0 = 0.0246 * u10**2
  fp = 0.877 * g / (2.0 * pi * 1.075 * u10)
  fm = 1.296 * fp
  vst = 0.125 * pi * 0.667 * fm * hm0**2
  kph = 0.176 * uss / vst
  kst = kph * 2.56
  r1 = (0.151 / kph / hbl - 0.84) * (1.0 - exp(-2.0 * kph * hbl))
  r2 = -(0.84 + 0.0591 / kph / hbl) * sqrt(2.0 * pi * kph * hbl) * erfc(sqrt(2.0 * kph * hbl))
  r3 = (0.0632 / kst / hbl + 0.125) * (1.0 - exp(-2.0 * kst * hbl))
  r4 = (0.125 + 0.0946 / kst / hbl) * sqrt(2.0 * pi * kst * hbl) * erfc(sqrt(2.0 * kst * hbl))
  us_sl = uss * (0.715 + r1 + r2 + r3 + r4)
  La = sqrt(ustar_w / us_sl)
end subroutine lf17_reference

!> The answers before and after 2023-01-02 and 2023-01-03 use mathematically equivalent expressions, so that they
!! agree to round-off, and the wind speed that is found satisfies the COARE 3.5 relation to the 1e-3 tolerance of
!! its iteration
subroutine test_lf17_dates(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(wave_parameters_CS), pointer :: CS => NULL() ! The wave control structure
  real :: us_new, la_new, us_old, la_old, u10, ua, alpha, z0, cd, resid
  integer :: n

  call setup_waves(fx, "waves_lf17_old", [ character(len=80) :: 'WAVE_METHOD = "LF17"', &
      'WAVE_INTERFACE_ANSWER_DATE = 20221231' ], CS)
  call get_StokesSL_LiFoxKemper(ustar_mks * fx%US%m_to_Z * fx%US%T_to_s, 20.0 * fx%US%m_to_Z, fx%GV, fx%US, CS, &
                                us_old, la_old)
  call finish(fx, CS)
  call setup_waves(fx, "waves_lf17_new", [ character(len=80) :: 'WAVE_METHOD = "LF17"' ], CS)
  call get_StokesSL_LiFoxKemper(ustar_mks * fx%US%m_to_Z * fx%US%T_to_s, 20.0 * fx%US%m_to_Z, fx%GV, fx%US, CS, &
                                us_new, la_new)
  call check_real(error, us_new, us_old, more="LF17 Stokes drift with the old and new expressions", &
                  thr=1.0e-9, rel=.true.)
  call check_real(error, la_new, la_old, more="LF17 Langmuir number with the old and new expressions", &
                  thr=1.0e-9, rel=.true.)
  ! The wind speed solves the relation between the wind and the friction velocity
  do n=1,5
    ua = 0.002 * 2.0**n * sqrt(Rho0_mks / 1.225)  ! The friction velocity of the air for a water friction velocity
    call ust_2_u10_coare3p5(ua * fx%US%m_to_Z * fx%US%T_to_s, u10, fx%GV, fx%US, CS)
    u10 = u10 * fx%US%L_T_to_m_s
    alpha = min(0.028, 0.0017 * u10 - 0.005)
    z0 = 0.11 * 1.0e-6 / ua + alpha * ua**2 / g_mks
    cd = (0.4 / log(10.0 / z0))**2
    resid = u10 - ua / sqrt(cd)
    call check_real(error, resid / u10, 0.0, more="COARE 3.5 relation between the wind and the friction velocity", &
                    thr=5.0e-4)
    call check(error, u10 > 10.0 * ua, more="the wind speed is much larger than the air friction velocity")
  enddo
  call finish(fx, CS)
end subroutine test_lf17_dates

!> The Stokes drift of the Donelan et al. (1985) spectrum is the integral of the Stokes drift of each frequency,
!! 2 omega**3 S(omega) exp(2 omega**2 z / g) / g, over the frequencies, which decreases with depth.
subroutine test_dhh85(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(wave_parameters_CS), pointer :: CS => NULL() ! The wave control structure
  real, allocatable :: dz(:,:,:), ustar(:,:) ! Thicknesses [Z ~> m] and friction velocity [Z T-1 ~> m s-1]
  real :: us, ref, prev, zpt
  integer :: n, pass, i, j, k, I0
  character(len=80) :: lines(3, 3)

  lines(1,:) = [ character(len=80) :: 'WAVE_METHOD = "DHH85"', 'DHH85_WIND = 10.0', 'DHH85_AGE = 1.2' ]
  lines(2,:) = [ character(len=80) :: 'WAVE_METHOD = "DHH85"', 'DHH85_WIND = 14.0', 'DHH85_AGE_FP = True' ]
  lines(3,:) = [ character(len=80) :: 'WAVE_METHOD = "DHH85"', 'DHH85_AGE = 0.8', 'DHH85_MAX_WAVE_FREQ = 6.0' ]
  do pass=1,3
    call setup_waves(fx, "waves_dhh85_spec", lines(pass,:), CS)
    prev = huge(prev)
    do n=0,4
      zpt = -2.0 * real(n)
      call DHH85_mid(fx%GV, fx%US, CS, zpt * fx%US%m_to_Z, us)
      call dhh85_reference(CS%WaveWind * fx%US%L_T_to_m_s, CS%WaveAge, CS%WaveAgePeakFreq, &
                           CS%omega_min / fx%US%T_to_s, CS%omega_max / fx%US%T_to_s, g_mks, zpt, ref)
      call check_real(error, us * fx%US%L_T_to_m_s, ref, more="DHH85 Stokes drift [m s-1]", thr=1.0e-3, rel=.true.)
      call check(error, us * fx%US%L_T_to_m_s < prev, more="DHH85 Stokes drift decreases with depth")
      call check(error, us > 0.0, more="DHH85 Stokes drift is positive")
      prev = us * fx%US%L_T_to_m_s
    enddo
    call finish(fx, CS)
  enddo

  ! The profile in the model, in the x direction only, in the middle of the layers, and fixed in time if static
  call setup_waves(fx, "waves_dhh85_update", [ character(len=80) :: 'WAVE_METHOD = "DHH85"', &
      'STATIC_DHH85 = True' ], CS)
  CS%DHH85_is_set = .false.
  call columns(fx, dz, ustar)
  call Update_Stokes_Drift(fx%G, fx%GV, fx%US, CS, dz, ustar, 60.0 * fx%US%s_to_T, .false.)
  i = fx%G%isc ; j = fx%G%jsc ; I0 = fx%G%iscB
  zpt = 0.0
  do k=1,nz
    zpt = zpt - 0.5 * dz_m(k)
    call dhh85_reference(10.0, 1.2, .false., 0.1, 10.0, g_mks, zpt, ref)
    call check_real(error, CS%Us_x(I0,j,k) * fx%US%L_T_to_m_s, ref, more="DHH85 profile in the model [m s-1]", &
                    thr=1.0e-3, rel=.true.)
    call check_real(error, CS%Us_y(i,fx%G%jscB,k), 0.0, more="DHH85 has no meridional Stokes drift", thr=1.0e-30)
    zpt = zpt - 0.5 * dz_m(k)
  enddo
  call check(error, CS%DHH85_is_set, more="the static profile is marked as set")
  call get_Langmuir_Number(ref, fx%G, fx%GV, fx%US, 1.0 * fx%US%m_to_Z, ustar(i,j), i, j, dz(i,j,:), CS)
  call check(error, ref > La_min, more="DHH85 Langmuir number is above the minimum")
  ! Once set, a static profile is not updated
  CS%Us_x(:,:,:) = 7.0 * fx%US%m_s_to_L_T
  call Update_Stokes_Drift(fx%G, fx%GV, fx%US, CS, dz, ustar, 60.0 * fx%US%s_to_T, .false.)
  call check_rel(error, CS%Us_x(I0,j,3) * fx%US%L_T_to_m_s, 7.0, "a static DHH85 profile is not updated")
  CS%StaticWaves = .false.
  call Update_Stokes_Drift(fx%G, fx%GV, fx%US, CS, dz, ustar, 60.0 * fx%US%s_to_T, .false.)
  call check(error, CS%Us_x(I0,j,3) * fx%US%L_T_to_m_s < 1.0, more="a time dependent DHH85 profile is updated")
  call finish(fx, CS)
end subroutine test_dhh85

!> The Stokes drift of the Donelan et al. (1985) spectrum at depth zpt [m s-1], by midpoint quadrature in MKS units
!! over the frequencies in a much finer partition than the model uses.
subroutine dhh85_reference(wind, age, age_fp, wmin, wmax, g, zpt, us)
  real, intent(in)  :: wind  !< The wind speed [m s-1]
  real, intent(in)  :: age   !< The wave age [nondim]
  logical, intent(in) :: age_fp !< If true, the wave age sets the peak frequency
  real, intent(in)  :: wmin  !< The minimum frequency [s-1]
  real, intent(in)  :: wmax  !< The maximum frequency [s-1]
  real, intent(in)  :: g     !< The gravitational acceleration [m s-2]
  real, intent(in)  :: zpt   !< The depth, negative below the surface [m]
  real, intent(out) :: us    !< The Stokes drift [m s-1]
  ! Local variables
  real :: wp, a, s, c, d, w, dw, spec
  integer :: n, nw

  if (age_fp) then
    wp = g / (age * wind)
  else
    wp = 2.0 * pi * 0.13 * g / wind
  endif
  a = 0.006 * age**(-0.55)
  s = 0.08 * (1.0 + 4.0 * age**3)
  c = 1.7
  if (age < 1.0) c = c - 6.0 * log10(age)
  nw = 200000
  dw = (wmax - wmin) / real(nw)
  us = 0.0
  do n=1,nw
    w = wmin + (real(n) - 0.5) * dw
    d = exp(-0.5 * (w - wp)**2 / (s**2 * wp**2))
    spec = a * g**2 / (wp * w**4) * exp(-(wp / w)**4) * c**d
    us = us + 2.0 * spec * w**3 * exp(2.0 * w**2 * zpt / g) / g * dw
  enddo
end subroutine dhh85_reference

!> Surface bands that come from the coupler through the mechanical forcing are averaged to the velocity
!! points, the wavenumbers are taken from the forcing, and the profiles follow from these bands
subroutine test_coupler(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(wave_parameters_CS), pointer :: CS => NULL() ! The wave control structure
  type(mech_forcing) :: forces ! The forcing from the coupler
  real, allocatable :: dz(:,:,:), ustar(:,:) ! Thicknesses [Z ~> m] and friction velocity [Z T-1 ~> m s-1]
  real :: ex, zt, kw(2)
  integer :: i, j, k, b, I0, isd, ied, jsd, jed

  call setup_waves(fx, "waves_coupler", [ character(len=80) :: 'WAVE_METHOD = "SURFACE_BANDS"', &
      'SURFBAND_SOURCE = "COUPLER"', 'STK_BAND_COUPLER = 2' ], CS)
  call columns(fx, dz, ustar)
  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed
  kw = [0.05, 0.4]
  allocate(forces%stk_wavenumbers(2), source=0.0)
  allocate(forces%UStkb(isd:ied,jsd:jed,2), source=0.0)
  allocate(forces%VStkb(isd:ied,jsd:jed,2), source=0.0)
  allocate(forces%omega_w2x(isd:ied,jsd:jed), source=0.0)
  forces%stk_wavenumbers(:) = kw(:) / fx%US%m_to_Z
  do j=jsd,jed ; do i=isd,ied
    ! The Stokes drift of each band varies with the zonal index only
    forces%UStkb(i,j,1) = (0.05 + 0.01 * real(i)) * fx%US%m_s_to_L_T
    forces%UStkb(i,j,2) = (0.02 + 0.005 * real(i)) * fx%US%m_s_to_L_T
    forces%VStkb(i,j,1) = 0.03 * fx%US%m_s_to_L_T
    forces%VStkb(i,j,2) = (0.01 + 0.002 * real(j)) * fx%US%m_s_to_L_T
    forces%omega_w2x(i,j) = 0.1 * real(i+j)
  enddo ; enddo
  call Update_Surface_Waves(fx%G, fx%GV, fx%US, fx%Time, set_time(60), CS, forces)
  do b=1,2
    call check_rel(error, CS%WaveNum_Cen(b) * fx%US%m_to_Z, kw(b), "wavenumber from the coupler [m-1]")
  enddo
  do j=fx%G%jsc,fx%G%jec ; do I0=fx%G%iscB,fx%G%iecB
    call check_rel(error, CS%STKx0(I0,j,1) * fx%US%L_T_to_m_s, 0.05 + 0.01 * (real(I0) + 0.5), &
                   "zonal Stokes drift of band 1 at a velocity point [m s-1]")
    call check_rel(error, CS%STKx0(I0,j,2) * fx%US%L_T_to_m_s, 0.02 + 0.005 * (real(I0) + 0.5), &
                   "zonal Stokes drift of band 2 at a velocity point [m s-1]")
  enddo ; enddo
  do j=fx%G%jscB,fx%G%jecB ; do i=fx%G%isc,fx%G%iec
    call check_rel(error, CS%STKy0(i,j,1) * fx%US%L_T_to_m_s, 0.03, "meridional Stokes drift of band 1 [m s-1]")
    call check_rel(error, CS%STKy0(i,j,2) * fx%US%L_T_to_m_s, 0.01 + 0.002 * (real(j) + 0.5), &
                   "meridional Stokes drift of band 2 [m s-1]")
  enddo ; enddo
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_rel(error, CS%UStk_Hb(i,j,1) * fx%US%L_T_to_m_s, 0.05 + 0.01 * real(i), "h-point band spectrum")
    call check_rel(error, CS%Omega_w2x(i,j), 0.1 * real(i+j), "wind direction from the coupler")
  enddo ; enddo
  ! The profile at a velocity point follows from the bands there
  call Update_Stokes_Drift(fx%G, fx%GV, fx%US, CS, dz, ustar, 60.0 * fx%US%s_to_T, .false.)
  I0 = fx%G%iscB ; j = fx%G%jsc
  zt = 0.0
  do k=1,nz
    ex = band_avg(0.05 + 0.01 * (real(I0) + 0.5), kw(1), zt, dz_m(k)) + &
         band_avg(0.02 + 0.005 * (real(I0) + 0.5), kw(2), zt, dz_m(k))
    call check_rel(error, CS%Us_x(I0,j,k) * fx%US%L_T_to_m_s, ex, "layer averaged Stokes drift from the coupler")
    zt = zt + dz_m(k)
  enddo
  call finish(fx, CS)
  deallocate(forces%stk_wavenumbers, forces%UStkb, forces%VStkb, forces%omega_w2x)
end subroutine test_coupler

!> Set up the surface bands, wavenumber of 0.1 m-1, for the Stokes pressure gradient tests
subroutine setup_pgf(fx, name, CS, extra)
  type(test_fixture_type), target, intent(inout) :: fx !< The model setup
  character(len=*),        intent(in)  :: name  !< A name for the test
  type(wave_parameters_CS), pointer    :: CS !< The wave control structure, which is allocated
  character(len=*), optional, intent(in) :: extra !< A further parameter of the test

  if (present(extra)) then
    call setup_waves(fx, name, [ character(len=80) :: 'WAVE_METHOD = "SURFACE_BANDS"', &
        'SURFBAND_SOURCE = "INPUT"', 'SURFBAND_NB = 1', 'SURFBAND_WAVENUMBERS = 0.1', 'STOKES_PGF = True', extra ], CS)
  else
    call setup_waves(fx, name, [ character(len=80) :: 'WAVE_METHOD = "SURFACE_BANDS"', &
        'SURFBAND_SOURCE = "INPUT"', 'SURFBAND_NB = 1', 'SURFBAND_WAVENUMBERS = 0.1', 'STOKES_PGF = True' ], CS)
  endif
end subroutine setup_pgf

!> A horizontally uniform Stokes drift and Eulerian flow give the same pressure anomaly everywhere, so the
!! Stokes pressure gradient force is zero, with the robust and the original expressions.
subroutine test_pgf_uniform(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(wave_parameters_CS), pointer :: CS => NULL() ! The wave control structure
  real, allocatable :: dz(:,:,:), ustar(:,:) ! Thicknesses [Z ~> m] and friction velocity [Z T-1 ~> m s-1]
  real, allocatable :: u(:,:,:), v(:,:,:), pfu(:,:,:), pfv(:,:,:)
  integer :: pass

  do pass=1,2
    if (pass == 1) call setup_pgf(fx, "waves_pgf_uniform", CS)
    if (pass == 2) call setup_pgf(fx, "waves_pgf_uniform_orig", CS, 'ROBUST_STOKES_PGF = False')
    call columns(fx, dz, ustar)
    allocate(u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,nz), source=0.3 * fx%US%m_s_to_L_T)
    allocate(v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,nz), source=0.0)
    allocate(pfu(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,nz), source=1.0)
    allocate(pfv(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,nz), source=1.0)
    CS%STKx0(:,:,:) = 0.12 * fx%US%m_s_to_L_T
    CS%STKy0(:,:,:) = 0.0
    CS%Us_x(:,:,:) = 0.1 * fx%US%m_s_to_L_T
    CS%Us_y(:,:,:) = 0.0
    call Stokes_PGF(fx%G, fx%GV, fx%US, dz, u, v, pfu, pfv, CS)
    call check_real(error, maxval(abs(pfu)), 0.0, more="uniform Stokes drift gives no zonal force", thr=1.0e-30)
    call check_real(error, maxval(abs(pfv)), 0.0, more="uniform Stokes drift gives no meridional force", thr=1.0e-30)
    deallocate(u, v, pfu, pfv)
    call finish(fx, CS)
  enddo
end subroutine test_pgf_uniform

!> The Stokes-induced pressure anomaly of a band with surface Stokes drift (uS, vS) over an Eulerian flow (uE, vE)
!! is, at depth z below the surface, P(z) = A (1 - exp(2 k z)) + B (1 - exp(4 k z)) where A = uE uS + vE vS and
!! B = (uS**2 + vS**2) / 2 and z is negative.  The pressure anomaly of a layer is the pressure at its top plus
!! the layer average of A exp(2 k z) + B exp(4 k z).  This is given here in MKS units for a layer from depth zt
!! to zt + thick.
subroutine stokes_pressure(A, B, kw, zt, thick, p_lay)
  real, intent(in)  :: A     !< The product of the Eulerian velocity and the surface Stokes drift [m2 s-2]
  real, intent(in)  :: B     !< Half the square of the surface Stokes drift [m2 s-2]
  real, intent(in)  :: kw    !< The wavenumber [m-1]
  real, intent(in)  :: zt    !< The depth of the top of the layer, positive downward [m]
  real, intent(in)  :: thick !< The thickness of the layer [m]
  real, intent(out) :: p_lay !< The layer average pressure anomaly [m2 s-2]
  ! Local variables
  real :: p_top ! The pressure anomaly at the top of the layer [m2 s-2]

  p_top = A * (1.0 - exp(-2.0*kw*zt)) + B * (1.0 - exp(-4.0*kw*zt))
  p_lay = p_top + A * (exp(-2.0*kw*zt) - exp(-2.0*kw*(zt+thick))) / (2.0*kw*thick) + &
                  B * (exp(-4.0*kw*zt) - exp(-4.0*kw*(zt+thick))) / (4.0*kw*thick)
end subroutine stokes_pressure

!> The Stokes pressure gradient force is the difference of the layer pressure anomalies of the two
!! neighboring tracer points over their spacing, and matches the analytic anomaly for a band with a varying surface
!! Stokes drift, with both expressions, and with the walls to the north and south closing the meridional faces.
subroutine test_pgf_analytic(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(wave_parameters_CS), pointer :: CS => NULL() ! The wave control structure
  real, allocatable :: dz(:,:,:), ustar(:,:) ! Thicknesses [Z ~> m] and friction velocity [Z T-1 ~> m s-1]
  real, allocatable :: u(:,:,:), v(:,:,:), pfu(:,:,:), pfv(:,:,:)
  real, allocatable :: Sx(:), Sy(:) ! The surface Stokes drift on the faces [m s-1]
  real :: Sl, Sr, el, er, Pl, Pr, zt, expect, maxexp
  integer :: i, j, k, I0, J0, pass

  do pass=1,2
    if (pass == 1) call setup_pgf(fx, "waves_pgf_analytic", CS)
    if (pass == 2) call setup_pgf(fx, "waves_pgf_analytic_orig", CS, 'ROBUST_STOKES_PGF = False')
    call columns(fx, dz, ustar)
    allocate(u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,nz), source=0.0)
    allocate(v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,nz), source=0.0)
    allocate(pfu(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,nz), source=1.0)
    allocate(pfv(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,nz), source=1.0)
    CS%Us_x(:,:,:) = 0.0 ; CS%Us_y(:,:,:) = 0.0
    ! The zonal case: a surface Stokes drift that increases with the zonal index over a zonal Eulerian flow
    u(:,:,:) = 0.3 * fx%US%m_s_to_L_T
    allocate(Sx(fx%G%IsdB:fx%G%IedB))
    do I0=fx%G%IsdB,fx%G%IedB ; Sx(I0) = 0.1 * (1.0 + 0.2 * real(I0)) ; enddo
    do I0=fx%G%IsdB,fx%G%IedB ; CS%STKx0(I0,:,1) = Sx(I0) * fx%US%m_s_to_L_T ; enddo
    CS%STKy0(:,:,:) = 0.0
    call Stokes_PGF(fx%G, fx%GV, fx%US, dz, u, v, pfu, pfv, CS)
    maxexp = 0.0
    do j=fx%G%jsc,fx%G%jec ; do I0=fx%G%iscB,fx%G%iecB
      zt = 0.0
      do k=1,nz
        Sl = 0.5 * (Sx(I0-1) * fx%G%mask2dCu(I0-1,j) + Sx(I0) * fx%G%mask2dCu(I0,j))
        Sr = 0.5 * (Sx(I0) * fx%G%mask2dCu(I0,j) + Sx(I0+1) * fx%G%mask2dCu(I0+1,j))
        el = 0.5 * (0.3 * fx%G%mask2dCu(I0-1,j) + 0.3 * fx%G%mask2dCu(I0,j))
        er = 0.5 * (0.3 * fx%G%mask2dCu(I0,j) + 0.3 * fx%G%mask2dCu(I0+1,j))
        call stokes_pressure(el * Sl, 0.5 * Sl**2, 0.1, zt, dz_m(k), Pl)
        call stokes_pressure(er * Sr, 0.5 * Sr**2, 0.1, zt, dz_m(k), Pr)
        expect = 0.0
        if (fx%G%mask2dCu(I0,j) > 0.5) expect = (Pr - Pl) / (fx%G%dxCu(I0,j) * fx%US%L_to_m)
        maxexp = max(maxexp, abs(expect))
        call check_real(error, pfu(I0,j,k) * fx%US%L_T2_to_m_s2, expect, more="zonal Stokes pressure gradient force", &
                        thr=1.0e-9 * max(1.0e-9, abs(expect)))
        zt = zt + dz_m(k)
      enddo
    enddo ; enddo
    call check(error, maxexp > 1.0e-9, more="the zonal Stokes pressure gradient force is not zero")
    call check_real(error, maxval(abs(pfv)), 0.0, more="no meridional force from a zonal Stokes drift", thr=1.0e-30)
    ! The meridional case: a meridional Stokes drift that varies with the meridional index over a meridional flow
    u(:,:,:) = 0.0 ; v(:,:,:) = 0.2 * fx%US%m_s_to_L_T
    allocate(Sy(fx%G%JsdB:fx%G%JedB))
    do J0=fx%G%JsdB,fx%G%JedB ; Sy(J0) = 0.05 * (1.0 + 0.3 * real(J0)) ; enddo
    CS%STKx0(:,:,:) = 0.0
    do J0=fx%G%JsdB,fx%G%JedB ; CS%STKy0(:,J0,1) = Sy(J0) * fx%US%m_s_to_L_T ; enddo
    call Stokes_PGF(fx%G, fx%GV, fx%US, dz, u, v, pfu, pfv, CS)
    maxexp = 0.0
    do J0=fx%G%JscB,fx%G%JecB ; do i=fx%G%isc,fx%G%iec
      zt = 0.0
      do k=1,nz
        Sl = 0.5 * (Sy(J0-1) * fx%G%mask2dCv(i,J0-1) + Sy(J0) * fx%G%mask2dCv(i,J0))
        Sr = 0.5 * (Sy(J0) * fx%G%mask2dCv(i,J0) + Sy(J0+1) * fx%G%mask2dCv(i,J0+1))
        el = 0.5 * (0.2 * fx%G%mask2dCv(i,J0-1) + 0.2 * fx%G%mask2dCv(i,J0))
        er = 0.5 * (0.2 * fx%G%mask2dCv(i,J0) + 0.2 * fx%G%mask2dCv(i,J0+1))
        call stokes_pressure(el * Sl, 0.5 * Sl**2, 0.1, zt, dz_m(k), Pl)
        call stokes_pressure(er * Sr, 0.5 * Sr**2, 0.1, zt, dz_m(k), Pr)
        expect = 0.0
        if (fx%G%mask2dCv(i,J0) > 0.5) expect = (Pr - Pl) / (fx%G%dyCv(i,J0) * fx%US%L_to_m)
        maxexp = max(maxexp, abs(expect))
        call check_real(error, pfv(i,J0,k) * fx%US%L_T2_to_m_s2, expect, &
            more="meridional Stokes pressure gradient force", &
                        thr=1.0e-9 * max(1.0e-9, abs(expect)))
        zt = zt + dz_m(k)
      enddo
    enddo ; enddo
    call check(error, maxexp > 1.0e-9, more="the meridional Stokes pressure gradient force is not zero")
    call check_real(error, maxval(abs(pfu)), 0.0, more="no zonal force from a meridional Stokes drift", thr=1.0e-30)
    ! The force on the walls is zero, as the faces are closed
    call check_real(error, maxval(abs(pfv(:,fx%G%JscB,:))) + maxval(abs(pfv(:,fx%G%JecB,:))), 0.0, &
                    more="no force on closed faces", thr=1.0e-30)
    deallocate(u, v, pfu, pfv, Sx, Sy)
    call finish(fx, CS)
  enddo
end subroutine test_pgf_analytic

!> On an f-plane the Coriolis-Stokes acceleration is -f z-hat cross u_s: du/dt = f v_s and dv/dt = -f u_s, found
!! at velocity points from the Stokes drift of the neighboring points of the other component.
subroutine test_coriolis_stokes(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(wave_parameters_CS), pointer :: CS => NULL() ! The wave control structure
  real, allocatable :: h(:,:,:), u(:,:,:), v(:,:,:), u0(:,:,:), v0(:,:,:)
  real :: dt, fa, fb, expect, a1, b1, c1, a2, b2, c2, sc
  integer :: i, j, k, I0, J0

  call setup_waves(fx, "waves_coriolis_stokes", [ character(len=80) :: 'WAVE_METHOD = "EFACTOR"' ], CS)
  allocate(h(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,nz), source=1.0)
  allocate(u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,nz), source=0.1 * fx%US%m_s_to_L_T)
  allocate(v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,nz), source=-0.2 * fx%US%m_s_to_L_T)
  allocate(u0, source=u) ; allocate(v0, source=v)
  a1 = 0.10 ; b1 = 0.01 ; c1 = 0.02 ; a2 = 0.05 ; b2 = -0.01 ; c2 = 0.03
  do k=1,nz
    sc = 1.0 + 0.1 * real(k)
    do j=fx%G%jsd,fx%G%jed ; do I0=fx%G%IsdB,fx%G%IedB
      CS%Us_x(I0,j,k) = sc * (a1 + b1 * real(I0) + c1 * real(j)) * fx%US%m_s_to_L_T
    enddo ; enddo
    do J0=fx%G%JsdB,fx%G%JedB ; do i=fx%G%isd,fx%G%ied
      CS%Us_y(i,J0,k) = sc * (a2 + b2 * real(J0) + c2 * real(i)) * fx%US%m_s_to_L_T
    enddo ; enddo
  enddo
  dt = 600.0
  call check(error, fx%G%CoriolisBu(fx%G%iscB,fx%G%jscB) * fx%US%s_to_T > 1.0e-4, more="the Coriolis parameter is set")
  call CoriolisStokes(fx%G, fx%GV, dt * fx%US%s_to_T, h, u, v, CS)
  do k=1,nz
    sc = 1.0 + 0.1 * real(k)
    do j=fx%G%jsc,fx%G%jec ; do I0=fx%G%iscB,fx%G%iecB
      fa = fx%G%CoriolisBu(I0,j-1) * fx%US%s_to_T ; fb = fx%G%CoriolisBu(I0,j) * fx%US%s_to_T
      ! The meridional Stokes drift averaged to the u-point from the four surrounding points
      expect = dt * 0.5 * sc * ((a2 + b2 * real(j-1) + c2 * (real(I0) + 0.5)) * fa + &
                                (a2 + b2 * real(j)   + c2 * (real(I0) + 0.5)) * fb)
      call check_real(error, (u(I0,j,k) - u0(I0,j,k)) * fx%US%L_T_to_m_s, expect, &
          more="Coriolis-Stokes tendency of u", &
                      thr=1.0e-10, rel=.true.)
    enddo ; enddo
    do J0=fx%G%jscB,fx%G%jecB ; do i=fx%G%isc,fx%G%iec
      fa = fx%G%CoriolisBu(i-1,J0) * fx%US%s_to_T ; fb = fx%G%CoriolisBu(i,J0) * fx%US%s_to_T
      expect = -dt * 0.5 * sc * ((a1 + b1 * real(i-1) + c1 * (real(J0) + 0.5)) * fa + &
                                 (a1 + b1 * real(i)   + c1 * (real(J0) + 0.5)) * fb)
      call check_real(error, (v(i,J0,k) - v0(i,J0,k)) * fx%US%L_T_to_m_s, expect, &
          more="Coriolis-Stokes tendency of v", &
                      thr=1.0e-10, rel=.true.)
    enddo ; enddo
  enddo
  ! With no Stokes drift there is no change
  CS%Us_x(:,:,:) = 0.0 ; CS%Us_y(:,:,:) = 0.0
  u0(:,:,:) = u(:,:,:) ; v0(:,:,:) = v(:,:,:)
  call CoriolisStokes(fx%G, fx%GV, dt * fx%US%s_to_T, h, u, v, CS)
  call check_real(error, maxval(abs(u - u0)) + maxval(abs(v - v0)), 0.0, more="no Stokes drift gives no change", &
                  thr=1.0e-30)
  call finish(fx, CS)
end subroutine test_coriolis_stokes

!> The explicit mixing of Stokes drift moves momentum between layers with the flux K du_s/dz of the layer above and
!! below.  A uniform Stokes drift is not mixed, and without viscosity nothing changes.
subroutine test_stokes_mixing(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(wave_parameters_CS), pointer :: CS => NULL() ! The wave control structure
  real, allocatable :: h(:,:,:), dz(:,:,:), u(:,:,:), v(:,:,:), ustar(:,:)
  real :: us(nz), up, dn, expect, Kvm, dt
  integer :: i, j, k, I0, J0

  call setup_waves(fx, "waves_stokes_mixing", [ character(len=80) :: 'WAVE_METHOD = "EFACTOR"' ], CS)
  call columns(fx, dz, ustar)
  allocate(h(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,nz))
  do k=1,nz ; h(:,:,k) = dz_m(k) * fx%GV%m_to_H ; enddo
  allocate(u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,nz), source=0.0)
  allocate(v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,nz), source=0.0)
  allocate(CS%KvS(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,nz))
  Kvm = 0.02 ; dt = 100.0
  CS%KvS(:,:,:) = Kvm * fx%GV%m2_s_to_HZ_T
  ! A Stokes drift that varies in the vertical, and a different profile for the meridional drift
  us(:) = [0.20, 0.12, 0.07, 0.04, 0.02]
  do k=1,nz
    CS%Us_x(:,:,k) = us(k) * fx%US%m_s_to_L_T
    CS%Us_y(:,:,k) = 0.5 * us(nz+1-k) * fx%US%m_s_to_L_T
  enddo
  call StokesMixing(fx%G, fx%GV, dt * fx%US%s_to_T, h, dz, u, v, CS)
  I0 = fx%G%iscB ; j = fx%G%jsc
  do k=1,nz
    up = 0.0 ; dn = 0.0
    if (k > 1) up = Kvm * (us(k-1) - us(k)) / (0.5 * (dz_m(k) + dz_m(k-1)))
    if (k < nz-1) dn = Kvm * (us(k) - us(k+1)) / (0.5 * (dz_m(k) + dz_m(k+1)))
    expect = dt * (up - dn) / dz_m(k)
    call check_real(error, u(I0,j,k) * fx%US%L_T_to_m_s, expect, more="Stokes mixing of u", thr=1.0e-10, rel=.true.)
  enddo
  ! The top three layers exchange momentum between themselves with the same flux, so that the momentum of the three
  ! layers changes only by the flux through the base of the third layer.
  call check_real(error, sum(u(I0,j,1:3) * dz_m(1:3)) * fx%US%L_T_to_m_s, &
                  -dt * Kvm * (us(3) - us(4)) / (0.5 * (dz_m(3) + dz_m(4))), &
                  more="momentum of the top three layers changes only by the flux through their base", &
                  thr=1.0e-10, rel=.true.)
  i = fx%G%isc ; J0 = fx%G%jscB
  do k=1,nz
    up = 0.0 ; dn = 0.0
    if (k > 1) up = Kvm * 0.5 * (us(nz+2-k) - us(nz+1-k)) / (0.5 * (dz_m(k) + dz_m(k-1)))
    if (k < nz-1) dn = Kvm * 0.5 * (us(nz+1-k) - us(nz-k)) / (0.5 * (dz_m(k) + dz_m(k+1)))
    expect = dt * (up - dn) / dz_m(k)
    call check_real(error, v(i,J0,k) * fx%US%L_T_to_m_s, expect, more="Stokes mixing of v", thr=1.0e-10, rel=.true.)
  enddo
  call check(error, maxval(abs(u)) > 0.0, more="the Stokes mixing changes the velocity")
  ! A uniform Stokes drift is not mixed
  u(:,:,:) = 0.0 ; v(:,:,:) = 0.0
  CS%Us_x(:,:,:) = 0.1 * fx%US%m_s_to_L_T ; CS%Us_y(:,:,:) = -0.1 * fx%US%m_s_to_L_T
  call StokesMixing(fx%G, fx%GV, dt * fx%US%s_to_T, h, dz, u, v, CS)
  call check_real(error, maxval(abs(u)) + maxval(abs(v)), 0.0, more="a uniform Stokes drift is not mixed", thr=1.0e-30)
  ! With no viscosity nothing is mixed
  do k=1,nz ; CS%Us_x(:,:,k) = us(k) * fx%US%m_s_to_L_T ; enddo
  CS%KvS(:,:,:) = 0.0
  call StokesMixing(fx%G, fx%GV, dt * fx%US%s_to_T, h, dz, u, v, CS)
  call check_real(error, maxval(abs(u)) + maxval(abs(v)), 0.0, more="no Stokes viscosity gives no mixing", thr=1.0e-30)
  call finish(fx, CS)
end subroutine test_stokes_mixing

!> The tendency of the Stokes drift between dynamics steps is found only on dynamics steps, from the profile of the
!! previous dynamics step, which is registered for the restart files
subroutine test_ddt(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(wave_parameters_CS), pointer :: CS => NULL() ! The wave control structure
  type(MOM_restart_CS), pointer :: rcs => NULL() ! The restart control structure
  real, allocatable :: dz(:,:,:), ustar(:,:), us1(:,:,:)
  real :: dt
  integer :: k

  call test_fixture_init(fx, "waves_ddt", [ character(len=80) :: 'USE_WAVES = True', 'STOKES_DDT = True', &
      'WAVE_METHOD = "SURFACE_BANDS"', 'SURFBAND_SOURCE = "INPUT"', 'SURFBAND_NB = 1', &
      'SURFBAND_WAVENUMBERS = 0.1', 'SURFBAND_STOKES_X = 0.1', 'SURFBAND_STOKES_Y = 0.05' ])
  call restart_init(fx%PF, rcs)
  call waves_register_restarts(CS, fx%G%HI, fx%GV, fx%US, fx%PF, rcs)
  call check(error, allocated(CS%Us_x_prev) .and. allocated(CS%Us_y_prev), more="the previous profiles are allocated")
  call check(error, lbound(CS%Us_x_prev, 1), fx%G%IsdB, more="the previous profile has the bounds of the u grid")
  call check(error, size(CS%Us_y_prev, 3), nz, more="the previous profile has a layer for each layer")
  call MOM_wave_interface_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, CS, fx%diag)
  call columns(fx, dz, ustar)
  dt = 100.0 * fx%US%s_to_T
  call Update_Surface_Waves(fx%G, fx%GV, fx%US, fx%Time, set_time(60), CS)
  call Update_Stokes_Drift(fx%G, fx%GV, fx%US, CS, dz, ustar, dt, .false.)
  call check_real(error, maxval(abs(CS%ddt_Us_x)), 0.0, more="no tendency without a dynamics step", thr=1.0e-30)
  call check_real(error, maxval(abs(CS%Us_x_prev)), 0.0, &
      more="the previous profile is not updated off dynamics steps", &
                  thr=1.0e-30)
  allocate(us1, source=CS%Us_x)
  call Update_Stokes_Drift(fx%G, fx%GV, fx%US, CS, dz, ustar, dt, .true.)
  do k=1,nz
    call check_real(error, CS%ddt_Us_x(fx%G%iscB,fx%G%jsc,k) * fx%US%L_T2_to_m_s2, &
                    us1(fx%G%iscB,fx%G%jsc,k) * fx%US%L_T_to_m_s / 100.0, &
                        more="the first tendency is the drift over dt", &
                    thr=1.0e-12, rel=.true.)
    call check_real(error, CS%ddt_Us_y(fx%G%isc,fx%G%jscB,k) * fx%US%L_T2_to_m_s2, &
                    CS%Us_y(fx%G%isc,fx%G%jscB,k) * fx%US%L_T_to_m_s / 100.0, more="the first meridional tendency", &
                    thr=1.0e-12, rel=.true.)
  enddo
  call check_real_array(error, CS%Us_x_prev(fx%G%iscB,fx%G%jsc,:) * fx%US%L_T_to_m_s, &
                        CS%Us_x(fx%G%iscB,fx%G%jsc,:) * fx%US%L_T_to_m_s, &
                            more="the previous profile is the current one", &
                        thr=1.0e-30)
  ! Doubling the surface Stokes drift doubles the profile, so the tendency is the previous profile over dt
  CS%STKx0(:,:,:) = 2.0 * CS%STKx0(:,:,:) ; CS%STKy0(:,:,:) = 2.0 * CS%STKy0(:,:,:)
  call Update_Stokes_Drift(fx%G, fx%GV, fx%US, CS, dz, ustar, dt, .true.)
  do k=1,nz
    call check_real(error, CS%ddt_Us_x(fx%G%iscB,fx%G%jsc,k) * fx%US%L_T2_to_m_s2, &
                    us1(fx%G%iscB,fx%G%jsc,k) * fx%US%L_T_to_m_s / 100.0, &
                        more="the second tendency is the change over dt", &
                    thr=1.0e-12, rel=.true.)
  enddo
  call restart_end(rcs)
  call Waves_end(CS)
  call test_fixture_end(fx)
end subroutine test_ddt

!> The wave properties are queried by band, and Waves_end frees the control structure
subroutine test_query_end(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(wave_parameters_CS), pointer :: CS => NULL() ! The wave control structure
  integer :: nb
  real :: kw(4)

  call setup_bands(fx, "waves_query", CS)
  call query_wave_properties(CS)
  call query_wave_properties(CS, NumBands=nb)
  call check(error, nb, 2, more="number of bands")
  kw(:) = -1.0
  call query_wave_properties(CS, Wavenumbers=kw)
  call check_rel(error, kw(1) * fx%US%m_to_Z, 0.05, "first wavenumber")
  call check_real(error, kw(3), -1.0, more="only the bands are filled", thr=1.0e-30)
  allocate(CS%Freq_Cen(2)) ; allocate(CS%KvS(1,1,1))
  call Waves_end(CS)
  call check(error, associated(CS), .false., more="Waves_end frees the control structure")
  call test_fixture_end(fx)
end subroutine test_query_end

!> With the diagnostics requested, they are registered and posted by the Stokes drift update and the pressure
!! force, and the results do not change if the diagnostics are off.
subroutine test_diagnostics(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(wave_parameters_CS), pointer :: CS => NULL() ! The wave control structure
  type(MOM_restart_CS), pointer :: rcs => NULL() ! The restart control structure
  real, allocatable :: dz(:,:,:), ustar(:,:), u(:,:,:), v(:,:,:), pfu(:,:,:), pfv(:,:,:)
  real, allocatable :: us_on(:,:,:), la_on(:,:), pf_on(:,:,:), us_off(:,:,:), la_off(:,:), pf_off(:,:,:)
  real :: dt
  integer :: i, j

  call test_fixture_init(fx, "waves_diags", [ character(len=80) :: 'USE_WAVES = True', 'STOKES_DDT = True', &
      'STOKES_PGF = True', 'WAVE_METHOD = "SURFACE_BANDS"', 'SURFBAND_SOURCE = "INPUT"', 'SURFBAND_NB = 2', &
      'SURFBAND_WAVENUMBERS = 0.05, 0.4', 'SURFBAND_STOKES_X = 0.08, 0.04', 'SURFBAND_STOKES_Y = 0.02, 0.01' ])
  call restart_init(fx%PF, rcs)
  call waves_register_restarts(CS, fx%G%HI, fx%GV, fx%US, fx%PF, rcs)
  call MOM_wave_interface_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, CS, fx%diag)
  call check(error, CS%id_surfacestokes_x > 0 .and. CS%id_surfacestokes_y > 0, more="surface Stokes drift diagnostics")
  call check(error, CS%id_3dstokes_x > 0 .and. CS%id_3dstokes_y > 0, more="3d Stokes drift diagnostics")
  call check(error, CS%id_ddt_3dstokes_x > 0 .and. CS%id_ddt_3dstokes_y > 0, more="Stokes tendency diagnostics")
  call check(error, CS%id_3dstokes_x_from_ddt > 0 .and. CS%id_3dstokes_y_from_ddt > 0, more="Stokes check diagnostics")
  call check(error, CS%id_PFu_Stokes > 0 .and. CS%id_PFv_Stokes > 0, more="Stokes force diagnostics")
  call check(error, CS%id_P_deltaStokes_L > 0 .and. CS%id_P_deltaStokes_i > 0, more="Stokes pressure diagnostics")
  call columns(fx, dz, ustar)
  allocate(u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,nz), source=0.3 * fx%US%m_s_to_L_T)
  allocate(v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,nz), source=0.0)
  allocate(pfu(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,nz), source=0.0)
  allocate(pfv(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,nz), source=0.0)
  dt = 100.0 * fx%US%s_to_T
  call Update_Surface_Waves(fx%G, fx%GV, fx%US, fx%Time, set_time(60), CS)
  do j=fx%G%jsd,fx%G%jed ; do i=fx%G%IsdB,fx%G%IedB
    CS%STKx0(i,j,1) = 0.08 * (1.0 + 0.1 * real(i)) * fx%US%m_s_to_L_T
  enddo ; enddo
  call enable_averaging(100.0, fx%Time, fx%diag)
  call Update_Stokes_Drift(fx%G, fx%GV, fx%US, CS, dz, ustar, dt, .true.)
  call Stokes_PGF(fx%G, fx%GV, fx%US, dz, u, v, pfu, pfv, CS)
  allocate(us_on, source=CS%Us_x) ; allocate(la_on, source=CS%La_turb) ; allocate(pf_on, source=pfu)
  CS%id_surfacestokes_x = -1 ; CS%id_surfacestokes_y = -1 ; CS%id_3dstokes_x = -1 ; CS%id_3dstokes_y = -1
  CS%id_ddt_3dstokes_x = -1 ; CS%id_ddt_3dstokes_y = -1 ; CS%id_3dstokes_x_from_ddt = -1
  CS%id_3dstokes_y_from_ddt = -1 ; CS%id_PFu_Stokes = -1 ; CS%id_PFv_Stokes = -1 ; CS%id_P_deltaStokes_L = -1
  CS%id_P_deltaStokes_i = -1
  call Update_Stokes_Drift(fx%G, fx%GV, fx%US, CS, dz, ustar, dt, .true.)
  call Stokes_PGF(fx%G, fx%GV, fx%US, dz, u, v, pfu, pfv, CS)
  call disable_averaging(fx%diag)
  allocate(us_off, source=CS%Us_x) ; allocate(la_off, source=CS%La_turb) ; allocate(pf_off, source=pfu)
  call check_real(error, maxval(abs(us_on - us_off)), 0.0, more="Stokes drift is unchanged by the diagnostics", thr=0.0)
  call check_real(error, maxval(abs(la_on - la_off)), 0.0, &
      more="Langmuir number is unchanged by the diagnostics", thr=0.0)
  call check_real(error, maxval(abs(pf_on - pf_off)), 0.0, more="force is unchanged by the diagnostics", thr=0.0)
  call check(error, maxval(abs(pf_on)) > 0.0, more="the force is not zero")
  call restart_end(rcs)
  call Waves_end(CS)
  call test_fixture_end(fx)
end subroutine test_diagnostics

!> Delete the files that write_stokes_files writes, which are in the working directory
subroutine remove_stokes_files()
  call remove_files([character(len=40) :: "stokes_bands.nc", "bands_wavenumber.nc", "bands_frequency.nc", &
                     "INPUT/grid_spec.nc", "data_table"])
end subroutine remove_stokes_files

!> The surface Stokes drift of band b in the data file, in the x or y direction, at the tracer point of global
!! indices i and j [m s-1].  The point (2,2) has a land value, which is larger than the largest speed.
real function stokes_data(b, dir, i, j)
  integer, intent(in) :: b   !< The band, 1 or 2
  integer, intent(in) :: dir !< The direction, 1 for x and 2 for y
  integer, intent(in) :: i   !< The zonal index of the tracer point, 1 to 4
  integer, intent(in) :: j   !< The meridional index of the tracer point, 1 to 3

  if ((b == 1) .and. (dir == 1)) then
    stokes_data = 0.05 + 0.01 * real(i) + 0.002 * real(j)
  elseif ((b == 1) .and. (dir == 2)) then
    stokes_data = 0.02 + 0.003 * real(i) - 0.001 * real(j)
  elseif (dir == 1) then
    stokes_data = 0.03 + 0.004 * real(i)
  else
    stokes_data = 0.01 + 0.002 * real(j)
  endif
  if ((i == 2) .and. (j == 2) .and. (b == 1) .and. (dir == 1)) stokes_data = 99.0
end function stokes_data

!> Write the files of the surface Stokes drift by band and the data table that points to them.  The file
!! of the Stokes drift has the four fields Usx1, Usy1, Usx2 and Usy2 on the model grid.  The band file
!! has the wavenumbers, or the frequencies [s-1] of two bands.
subroutine write_stokes_files(fx)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  ! Local variables
  character(len=4), parameter :: name(4) = ["Usx1", "Usy1", "Usx2", "Usy2"] ! The names of the fields
  real :: a(4,3,1) ! The field to write [m s-1]
  integer :: ncid, dim_x, dim_y, dim_t, var_x, var_y, var_t, var_f(4) ! NetCDF identifiers
  integer :: dim_b, var_b ! NetCDF identifiers for the bands
  real :: ga(4,3), gb(4,3), va(5,4), vb(5,4) ! The longitude and latitude of the tracer points and vertices [degrees]
  integer :: dim_xc, dim_yc, var_xc, var_yc, var_g(4) ! NetCDF identifiers for the grid specification
  integer :: i, j, n, unit

  call nc_check(nf90_create("stokes_bands.nc", NF90_CLOBBER, ncid))
  call nc_check(nf90_def_dim(ncid, "lon", 4, dim_x)) ; call nc_check(nf90_def_dim(ncid, "lat", 3, dim_y))
  call nc_check(nf90_def_dim(ncid, "Time", NF90_UNLIMITED, dim_t))
  call nc_check(nf90_def_var(ncid, "lon", NF90_DOUBLE, [dim_x], var_x))
  call nc_check(nf90_put_att(ncid, var_x, "cartesian_axis", "X"))
  call nc_check(nf90_put_att(ncid, var_x, "units", "degrees_E"))
  call nc_check(nf90_def_var(ncid, "lat", NF90_DOUBLE, [dim_y], var_y))
  call nc_check(nf90_put_att(ncid, var_y, "cartesian_axis", "Y"))
  call nc_check(nf90_put_att(ncid, var_y, "units", "degrees_N"))
  call nc_check(nf90_def_var(ncid, "Time", NF90_DOUBLE, [dim_t], var_t))
  call nc_check(nf90_put_att(ncid, var_t, "cartesian_axis", "T"))
  call nc_check(nf90_put_att(ncid, var_t, "units", "days since 2001-01-01 00:00:00"))
  call nc_check(nf90_put_att(ncid, var_t, "calendar", "gregorian"))
  do n=1,4
    call nc_check(nf90_def_var(ncid, name(n), NF90_DOUBLE, [dim_x, dim_y, dim_t], var_f(n)))
    call nc_check(nf90_put_att(ncid, var_f(n), "units", "m s-1"))
  enddo
  call nc_check(nf90_enddef(ncid))
  call nc_check(nf90_put_var(ncid, var_x, [1.0, 2.0, 3.0, 4.0]))
  call nc_check(nf90_put_var(ncid, var_y, [1.0, 2.0, 3.0]))
  call nc_check(nf90_put_var(ncid, var_t, [0.0]))
  do n=1,4
    do j=1,3 ; do i=1,4
      a(i,j,1) = stokes_data((n+1)/2, 2 - modulo(n,2), i, j)
    enddo ; enddo
    call nc_check(nf90_put_var(ncid, var_f(n), a))
  enddo
  call nc_check(nf90_close(ncid))

  ! The wavenumbers of the bands, in a variable with the name of its dimension
  call nc_check(nf90_create("bands_wavenumber.nc", NF90_CLOBBER, ncid))
  call nc_check(nf90_def_dim(ncid, "wavenumber", 2, dim_b))
  call nc_check(nf90_def_var(ncid, "wavenumber", NF90_DOUBLE, [dim_b], var_b))
  call nc_check(nf90_enddef(ncid))
  call nc_check(nf90_put_var(ncid, var_b, [0.05, 0.4]))
  call nc_check(nf90_close(ncid))
  ! The frequencies of the bands, in the same way, so that the wavenumbers are omega**2 / g with omega = 2 pi f.
  call nc_check(nf90_create("bands_frequency.nc", NF90_CLOBBER, ncid))
  call nc_check(nf90_def_dim(ncid, "frequency", 2, dim_b))
  call nc_check(nf90_def_var(ncid, "frequency", NF90_DOUBLE, [dim_b], var_b))
  call nc_check(nf90_enddef(ncid))
  call nc_check(nf90_put_var(ncid, var_b, [0.1, 0.3]))
  call nc_check(nf90_close(ncid))

  ! The grid specification that data override needs, in the old format, with vertices on a 100 km grid
  call execute_command_line("mkdir -p INPUT")
  call nc_check(nf90_create("INPUT/grid_spec.nc", NF90_CLOBBER, ncid))
  call nc_check(nf90_def_dim(ncid, "grid_x_T", 4, dim_x)) ; call nc_check(nf90_def_dim(ncid, "grid_y_T", 3, dim_y))
  call nc_check(nf90_def_dim(ncid, "grid_x_C", 5, dim_xc)) ; call nc_check(nf90_def_dim(ncid, "grid_y_C", 4, dim_yc))
  call nc_check(nf90_def_var(ncid, "grid_x_T", NF90_DOUBLE, [dim_x], var_x))
  call nc_check(nf90_put_att(ncid, var_x, "cartesian_axis", "X"))
  call nc_check(nf90_def_var(ncid, "grid_y_T", NF90_DOUBLE, [dim_y], var_y))
  call nc_check(nf90_put_att(ncid, var_y, "cartesian_axis", "Y"))
  call nc_check(nf90_def_var(ncid, "grid_x_C", NF90_DOUBLE, [dim_xc], var_xc))
  call nc_check(nf90_put_att(ncid, var_xc, "cartesian_axis", "X"))
  call nc_check(nf90_def_var(ncid, "grid_y_C", NF90_DOUBLE, [dim_yc], var_yc))
  call nc_check(nf90_put_att(ncid, var_yc, "cartesian_axis", "Y"))
  call nc_check(nf90_def_var(ncid, "geolon_t", NF90_DOUBLE, [dim_x, dim_y], var_g(1)))
  call nc_check(nf90_def_var(ncid, "geolat_t", NF90_DOUBLE, [dim_x, dim_y], var_g(2)))
  call nc_check(nf90_def_var(ncid, "geolon_vert_t", NF90_DOUBLE, [dim_xc, dim_yc], var_g(3)))
  call nc_check(nf90_def_var(ncid, "geolat_vert_t", NF90_DOUBLE, [dim_xc, dim_yc], var_g(4)))
  call nc_check(nf90_enddef(ncid))
  call nc_check(nf90_put_var(ncid, var_x, [1.0, 2.0, 3.0, 4.0]))
  call nc_check(nf90_put_var(ncid, var_y, [1.0, 2.0, 3.0]))
  call nc_check(nf90_put_var(ncid, var_xc, [0.5, 1.5, 2.5, 3.5, 4.5]))
  call nc_check(nf90_put_var(ncid, var_yc, [0.5, 1.5, 2.5, 3.5]))
  do j=1,3 ; do i=1,4 ; ga(i,j) = real(i) ; gb(i,j) = real(j) ; enddo ; enddo
  call nc_check(nf90_put_var(ncid, var_g(1), ga)) ; call nc_check(nf90_put_var(ncid, var_g(2), gb))
  do j=1,4 ; do i=1,5 ; va(i,j) = real(i) - 0.5 ; vb(i,j) = real(j) - 0.5 ; enddo ; enddo
  call nc_check(nf90_put_var(ncid, var_g(3), va)) ; call nc_check(nf90_put_var(ncid, var_g(4), vb))
  call nc_check(nf90_close(ncid))

  open(newunit=unit, file="data_table", status="replace", action="write")
  do n=1,4
    write(unit, '(a)') '"OCN", "'//name(n)//'", "'//name(n)//'", "stokes_bands.nc", .true., 1.0'
  enddo
  close(unit)
end subroutine write_stokes_files

!> The Stokes drift of the bands from a file is read with data override: land values that are larger than
!! SURFBAND_OVERRIDE_LAND_SPEED are zeroed, and the values at tracer points are averaged to the velocity points.
subroutine test_dataover_wavenumber(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(wave_parameters_CS), pointer :: CS => NULL() ! The wave control structure
  real, allocatable :: dz(:,:,:), ustar(:,:) ! Thicknesses [Z ~> m] and friction velocity [Z T-1 ~> m s-1]
  real :: expect, tx(0:5,0:4), ty(0:5,0:4), zt, ex
  integer :: i, j, I0, b, k, iw, ig, jg

  call test_fixture_init(fx, "waves_dataover_wn", [ character(len=80) :: 'USE_WAVES = True', &
      'WAVE_METHOD = "SURFACE_BANDS"', 'SURFBAND_SOURCE = "DATAOVERRIDE"', &
      'SURFBAND_FILENAME = "bands_wavenumber.nc"', 'SURFBAND_OVERRIDE_LAND_SPEED = 10.0' ])
  call set_calendar_type(GREGORIAN)
  call remove_stokes_files()
  call write_stokes_files(fx)
  allocate(CS)
  call MOM_wave_interface_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, CS, fx%diag)
  call check(error, CS%DataSource, 1, more="data override source")
  call check(error, trim(CS%SurfBandFileName), "bands_wavenumber.nc", more="band file name")
  call check_rel(error, CS%land_speed * fx%US%L_T_to_m_s, 10.0, "land speed [m s-1]")
  call columns(fx, dz, ustar)
  call Update_Surface_Waves(fx%G, fx%GV, fx%US, fx%Time, set_time(60), CS)
  call check(error, CS%NumBands, 2, more="the number of bands is that of the file")
  call check(error, CS%PartitionMode, 0, more="the file has wavenumbers")
  call check_rel(error, CS%WaveNum_Cen(1) * fx%US%m_to_Z, 0.05, "first wavenumber from the file [m-1]")
  call check_rel(error, CS%WaveNum_Cen(2) * fx%US%m_to_Z, 0.4, "second wavenumber from the file [m-1]")
  do b=1,2
    ! The data at tracer points, with the zonal periodicity in the halo and land values removed
    tx(:,:) = 0.0 ; ty(:,:) = 0.0
    do j=1,3 ; do i=0,5
      iw = modulo(i-1, 4) + 1
      tx(i,j) = stokes_data(b, 1, iw, j) ; ty(i,j) = stokes_data(b, 2, iw, j)
      if ((abs(tx(i,j)) > 10.0) .or. (abs(ty(i,j)) > 10.0)) then ; tx(i,j) = 0.0 ; ty(i,j) = 0.0 ; endif
    enddo ; enddo
    do j=fx%G%jsc,fx%G%jec ; do I0=fx%G%iscB,fx%G%iecB
      ig = I0 - fx%G%isc + 1 ; jg = j - fx%G%jsc + 1  ! The indices in the global domain, from 0 to 4 and 1 to 3
      expect = 0.5 * (tx(ig,jg) + tx(ig+1,jg))
      call check_real(error, CS%STKx0(I0,j,b) * fx%US%L_T_to_m_s, expect, &
          more="zonal Stokes drift of a band from the file", &
                      thr=1.0e-12)
    enddo ; enddo
    do j=fx%G%jsc,fx%G%jsc+1 ; do i=fx%G%isc,fx%G%iec
      ig = i - fx%G%isc + 1 ; jg = j - fx%G%jsc + 1
      expect = 0.5 * (ty(ig,jg) + ty(ig,jg+1))
      call check_real(error, CS%STKy0(i,j,b) * fx%US%L_T_to_m_s, expect, &
          more="meridional Stokes drift of a band from the file", &
                      thr=1.0e-12)
    enddo ; enddo
  enddo
  ! The profiles follow from the bands
  call Update_Stokes_Drift(fx%G, fx%GV, fx%US, CS, dz, ustar, 60.0 * fx%US%s_to_T, .false.)
  I0 = fx%G%isc + 2 ; j = fx%G%jsc
  zt = 0.0
  do k=1,nz
    ex = 0.0
    do b=1,2
      ex = ex + band_avg(0.5 * (stokes_data(b,1,3,1) + stokes_data(b,1,4,1)), kw_file(b), zt, dz_m(k))
    enddo
    call check_rel(error, CS%Us_x(I0,j,k) * fx%US%L_T_to_m_s, ex, "layer averaged Stokes drift from the file")
    zt = zt + dz_m(k)
  enddo
  call finish(fx, CS)
  call remove_stokes_files()
end subroutine test_dataover_wavenumber

!> Bands given by frequency in the file have the wavenumbers (2 pi f)**2 / g, and with HOMOGENIZE_SURFBANDS the
!! Stokes drift of each band is the area mean of the file's values at every tracer point.
subroutine test_dataover_freq(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(wave_parameters_CS), pointer :: CS => NULL() ! The wave control structure
  real :: avgx, avgy, kb
  integer :: i, j, I0, b, n

  call test_fixture_init(fx, "waves_dataover_freq", [ character(len=80) :: 'USE_WAVES = True', &
      'WAVE_METHOD = "SURFACE_BANDS"', 'SURFBAND_SOURCE = "DATAOVERRIDE"', &
      'SURFBAND_FILENAME = "bands_frequency.nc"', 'HOMOGENIZE_SURFBANDS = True' ])
  call set_calendar_type(GREGORIAN)
  call remove_stokes_files()
  call write_stokes_files(fx)
  allocate(CS)
  call MOM_wave_interface_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, CS, fx%diag)
  call check(error, CS%Homogenize_Surfbands, more="homogenization")
  call Update_Surface_Waves(fx%G, fx%GV, fx%US, fx%Time, set_time(60), CS)
  call check(error, CS%PartitionMode, 1, more="the file has frequencies")
  call check(error, CS%NumBands, 2, more="the number of bands is that of the file")
  do b=1,2
    kb = (2.0 * pi * fr_file(b))**2 / g_mks
    call check_rel(error, CS%WaveNum_Cen(b) * fx%US%m_to_Z, kb, "wavenumber of a band of the file [m-1]")
    call check_rel(error, CS%Freq_Cen(b) / fx%US%T_to_s, 2.0 * pi * fr_file(b), "frequency of a band [s-1]")
  enddo
  do b=1,2
    avgx = 0.0 ; avgy = 0.0 ; n = 0
    do j=1,3 ; do i=1,4
      if (.not.((abs(stokes_data(b,1,i,j)) > 10.0) .or. (abs(stokes_data(b,2,i,j)) > 10.0))) then
        avgx = avgx + stokes_data(b,1,i,j) ; avgy = avgy + stokes_data(b,2,i,j)
      endif
      n = n + 1
    enddo ; enddo
    avgx = avgx / real(n) ; avgy = avgy / real(n)
    do j=fx%G%jsc,fx%G%jec ; do I0=fx%G%iscB,fx%G%iecB
      call check_real(error, CS%STKx0(I0,j,b) * fx%US%L_T_to_m_s, avgx, more="homogenized zonal Stokes drift", &
                      thr=1.0e-12)
    enddo ; enddo
    do j=fx%G%jsc,fx%G%jsc+1 ; do i=fx%G%isc,fx%G%iec
      call check_real(error, CS%STKy0(i,j,b) * fx%US%L_T_to_m_s, avgy, more="homogenized meridional Stokes drift", &
                      thr=1.0e-12)
    enddo ; enddo
  enddo
  call finish(fx, CS)
  call remove_stokes_files()
end subroutine test_dataover_freq

end module MOM_wave_interface_tests
