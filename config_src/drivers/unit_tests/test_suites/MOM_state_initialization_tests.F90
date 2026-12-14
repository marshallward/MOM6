! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the initial state of the model, MOM_initialize_state: the layer thicknesses, the temperature and
!! salinity, the velocities, the adjustments for the surface height, the surface pressure of ice and the ice
!! shelves, and the use of the vertical coordinate of the ALE module.
!!
!! The tests use the shared grid of the test fixture (flat 4 x 3 x 5 Cartesian, 1000 m deep) with a linear
!! equation of state, rho = 1000 - 0.2 T + 0.8 S [kg m-3], and run MOM_initialize_state as a new run, with the
!! options that each test sets in its parameters.  Input files are small netCDF files that the tests write on the
!! model's grid.  Each expected value is derived from the definition of the option that is used, for example
!! 200 m per layer for a uniform thickness, T = T_top - T_range (k - 1/2) / nz for the linear profile, and, for
!! trimming the top of the column to the weight of a surface load, that the thickness removed from the top of the
!! column holds the load.  All comparisons are in MKS units, so that a run with dimensional rescaling tests the
!! consistency of the units.
module MOM_state_initialization_tests

use MOM_ALE, only : ALE_CS, ALE_init, ALE_end
use netcdf, only : nf90_create, nf90_def_dim, nf90_def_var, nf90_put_att, nf90_enddef, nf90_put_var, nf90_close
use netcdf, only : NF90_CLOBBER, NF90_DOUBLE, NF90_UNLIMITED
use adjustment_initialization, only : adjustment_initialize_temperature_salinity
use baroclinic_zone_initialization, only : baroclinic_zone_init_temperature_salinity
use benchmark_initialization, only : benchmark_init_temperature_salinity
use dense_water_initialization, only : dense_water_initialize_TS
use DOME2d_initialization, only : DOME2d_initialize_temperature_salinity
use dumbbell_initialization, only : dumbbell_initialize_temperature_salinity
use ISOMIP_initialization, only : ISOMIP_initialize_temperature_salinity
use Phillips_initialization, only : Phillips_initialize_velocity
use Rossby_front_2d_initialization, only : Rossby_front_initialize_thickness, Rossby_front_initialize_velocity
use Rossby_front_2d_initialization, only : Rossby_front_initialize_temperature_salinity
use SCM_CVMix_tests, only : SCM_CVMix_tests_TS_init
use seamount_initialization, only : seamount_initialize_temperature_salinity
use sloshing_initialization, only : sloshing_initialize_temperature_salinity
use soliton_initialization, only : soliton_initialize_thickness, soliton_initialize_velocity
use MOM_init_test_files, only : write_lonlatz_file
use MOM_EOS, only : EOS_type, EOS_init, calculate_density
use MOM_ALE_sponge, only : ALE_sponge_CS, get_ALE_sponge_nz_data, get_ALE_sponge_thicknesses, apply_ALE_sponge
use MOM_ALE_sponge, only : ALE_sponge_end
use MOM_get_input, only : directories
use MOM_grid, only : ocean_grid_type
use MOM_io, only : create_MOM_file, MOM_write_field, MOM_field, MOM_infra_file, MOM_netCDF_file, MOM_read_data
use MOM_io, only : vardesc, var_desc, SINGLE_FILE, file_exists
use MOM_oda_incupd, only : oda_incupd_CS, apply_oda_incupd, oda_incupd_end
use MOM_open_boundary, only : ocean_OBC_type
use MOM_restart, only : MOM_restart_CS, restart_init, restart_end, determine_is_new_run
use MOM_state_initialization, only : MOM_initialize_state, initialize_user_OBCs
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_sponge, only : sponge_CS
use MOM_testdrive_utils, only : check, check_real, check_real_array, nc_check, to_string
use MOM_time_manager, only : time_type, set_calendar_type, GREGORIAN
use MOM_tracer_registry, only : tracer_registry_type
use MOM_variables, only : thermo_var_ptrs
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

#include <MOM_memory.h>

public :: collect_tests, collect_z_tests

character(len=*), parameter :: ale_lines(3) = [ character(len=100) :: &
    'REGRIDDING_COORDINATE_MODE = "ZSTAR"', 'ALE_COORDINATE_CONFIG = "PARAM"', &
    'ALE_RESOLUTION = 100., 150., 250., 300., 200.'] !< The parameters of the z* ALE coordinate
real, parameter :: missing = -1.0e20 !< The missing value of the files [various]
character(len=*), parameter :: zale_lines(3) = [ character(len=100) :: &
    'REGRIDDING_COORDINATE_MODE = "ZSTAR"', 'ALE_COORDINATE_CONFIG = "PARAM"', &
    'ALE_RESOLUTION = 200., 200., 200., 200., 200.'] !< A uniform z* grid
real, parameter :: dz_ale(5) = [100., 150., 250., 300., 200.] !< The thicknesses of the z* layers [m]

!> The model state that is initialized, and the structures that MOM_initialize_state needs
type :: init_state
  real, allocatable :: u(:,:,:)  !< Zonal velocity [L T-1 ~> m s-1]
  real, allocatable :: v(:,:,:)  !< Meridional velocity [L T-1 ~> m s-1]
  real, allocatable :: h(:,:,:)  !< Layer thicknesses [H ~> m or kg m-2]
  type(thermo_var_ptrs) :: tv    !< The thermodynamic state, with temperature and salinity
  type(EOS_type) :: EOS          !< The equation of state
  type(time_type) :: Time        !< The model time
  type(MOM_restart_CS), pointer :: restart_CS => NULL() !< The restart control structure of a new run
  type(directories) :: dirs      !< The directories, which are empty because the run is a new one
end type init_state

contains

!> Collect the tests of the initial state
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("uniform thicknesses, linear T and S, and uniform velocity", test_uniform_linear), &
    new_unittest("thicknesses from parameters, fitted temperature, and zero velocity", test_param_fit), &
    new_unittest("fitted salinity and a list of interface depths", test_list_fit_salinity), &
    new_unittest("thicknesses, T and S, and velocity from files", test_files), &
    new_unittest("thicknesses in units of mass from a file", test_mass_file), &
    new_unittest("interface heights from a file that fit the topography", test_eta_file_consistent), &
    new_unittest("interface heights from a file that are adjusted to the topography", test_eta_file_adjust), &
    new_unittest("T and S from a profile file", test_ts_profile), &
    new_unittest("thicknesses from the ALE coordinate and accelerated regridding", test_ale_coord), &
    new_unittest("the initial surface height depresses the column", test_depress_surface), &
    new_unittest("the surface pressure of ice trims the top of the column", test_trim_for_ice), &
    new_unittest("trimming with ALE edge values and remapping", test_trim_for_ice_ale), &
    new_unittest("the mass of an ice shelf displaces the top of the column", test_shelf_displacement), &
    new_unittest("the shelf displacement is found by iteration across two layers", test_shelf_iterate), &
    new_unittest("trimming for the surface pressure in non-Boussinesq mass units", test_trim_nonbous), &
    new_unittest("layers that are collapsed by the bottom or by the file are an Angstrom thick", test_collapse), &
    new_unittest("a circular velocity has no divergence", test_circular_velocity), &
    new_unittest("a layered sponge from a file", test_sponge_layered), &
    new_unittest("an ALE sponge from a file with velocity sponges", test_sponge_ale), &
    new_unittest("ALE sponges without velocities and with time interpolation", test_sponge_time_space), &
    new_unittest("the user OBC configurations that only set the time dependence", test_user_OBCs), &
    new_unittest("the idealized thickness configurations fill the water column", test_ideal_thickness), &
    new_unittest("the other thickness configurations fill the water column", test_more_thickness), &
    new_unittest("the temperature and salinity configurations of the test cases", test_more_ts), &
    new_unittest("the Rossby front and soliton configurations", test_front_soliton), &
    new_unittest("the Phillips velocity configuration", test_phillips_vel), &
    new_unittest("assimilation increments and full fields from a file", test_oda_incupd) &
    ]
end subroutine collect_tests

!> Collect the tests of the initial state from files on a latitude-longitude grid, which need a spherical grid
subroutine collect_z_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("T and S from a depth-space file remapped to a z* grid", test_zfile_ale), &
    new_unittest("T and S from a depth-space file with general remapping", test_zfile_general), &
    new_unittest("T and S from a depth-space file on isopycnal layers", test_zfile_isopycnal), &
    new_unittest("T and S from a depth-space file on the model grid", test_zfile_ongrid), &
    new_unittest("depth-space data with missing levels on a general z* grid", test_zfile_missing), &
    new_unittest("isopycnal layers with thickness adjustment, unstable and short columns", test_zfile_iso_more) &
    ]
end subroutine collect_z_tests

!> Open the fixture of a test with the parameters of the equation of state and the lines that the test gives
subroutine start_test(fx, name, extra)
  type(test_fixture_type), intent(inout) :: fx !< The test fixture, which this opens
  character(len=*),        intent(in)    :: name !< A name for the test
  character(len=*),        intent(in)    :: extra(:) !< Lines of parameter text for the test
  ! Local variables
  character(len=100), allocatable :: lines(:) ! The parameter lines
  integer :: m ! An index

  allocate(lines(4 + size(extra)))
  lines(1:4) = [ character(len=100) :: 'EQN_OF_STATE = "LINEAR"', 'RHO_T0_S0 = 1000.0', 'DRHO_DT = -0.2', &
                 'DRHO_DS = 0.8' ]
  do m=1,size(extra) ; lines(4+m) = extra(m) ; enddo
  call test_fixture_init(fx, name, lines)
end subroutine start_test

!> Allocate the state, set its values to sentinels, and call MOM_initialize_state for a new run
subroutine run_init(fx, st, ALE_CSp, frac_shelf_h, mass_shelf, sponge_CSp, ALE_sponge_CSp, oda_CSp)
  type(test_fixture_type), intent(inout) :: fx !< The test fixture
  type(init_state), target, intent(inout) :: st !< The state, which this initializes
  type(ALE_CS),            pointer       :: ALE_CSp !< The ALE control structure, or a null pointer
  real, optional, intent(in) :: frac_shelf_h(:,:) !< The fraction of the cell under an ice shelf [nondim]
  real, optional, intent(in) :: mass_shelf(:,:) !< The mass per unit area of an ice shelf [R Z ~> kg m-2]
  type(sponge_CS), optional, pointer :: sponge_CSp !< The layered sponge control structure, which is set up
  type(ALE_sponge_CS), optional, pointer :: ALE_sponge_CSp !< The ALE sponge control structure, which is set up
  type(oda_incupd_CS), optional, pointer :: oda_CSp !< The ODA increment control structure, which is set up
  ! Local variables
  type(tracer_registry_type), pointer :: tracer_Reg => NULL() ! The tracer registry, which is not used
  type(sponge_CS), pointer :: sp_CSp => NULL() ! The layered sponge control structure
  type(ALE_sponge_CS), pointer :: ALE_sp_CSp => NULL() ! The ALE sponge control structure
  type(oda_incupd_CS), pointer :: oda_incupd_CSp => NULL() ! The ODA increment control structure, not used
  type(ocean_OBC_type), pointer :: OBC => NULL() ! The open boundary conditions, which are not used
  logical :: new_run ! True if the run is a new one

  nullify(oda_incupd_CSp, sp_CSp, ALE_sp_CSp)
  associate(G => fx%G, GV => fx%GV, US => fx%US)
    allocate(st%u(G%IsdB:G%IedB, G%jsd:G%jed, GV%ke), source=-99.0)
    allocate(st%v(G%isd:G%ied, G%JsdB:G%JedB, GV%ke), source=-99.0)
    allocate(st%h(G%isd:G%ied, G%jsd:G%jed, GV%ke), source=0.0)
    allocate(st%tv%T(G%isd:G%ied, G%jsd:G%jed, GV%ke), source=-99.0)
    allocate(st%tv%S(G%isd:G%ied, G%jsd:G%jed, GV%ke), source=-99.0)
    call EOS_init(fx%PF, st%EOS, US)
    st%tv%eqn_of_state => st%EOS
    st%tv%P_Ref = 0.0
    call restart_init(fx%PF, st%restart_CS)
    new_run = determine_is_new_run("n", ".", G, st%restart_CS)
    st%Time = fx%Time
    if (present(mass_shelf)) then
      call MOM_initialize_state(st%u, st%v, st%h, st%tv, st%Time, G, GV, US, fx%PF, st%dirs, st%restart_CS, &
                                ALE_CSp, tracer_Reg, sp_CSp, ALE_sp_CSp, oda_incupd_CSp, OBC, &
                                frac_shelf_h=frac_shelf_h, mass_shelf=mass_shelf)
    else
      call MOM_initialize_state(st%u, st%v, st%h, st%tv, st%Time, G, GV, US, fx%PF, st%dirs, st%restart_CS, &
                                ALE_CSp, tracer_Reg, sp_CSp, ALE_sp_CSp, oda_incupd_CSp, OBC)
    endif
    if (present(sponge_CSp)) sponge_CSp => sp_CSp
    if (present(ALE_sponge_CSp)) ALE_sponge_CSp => ALE_sp_CSp
    if (present(oda_CSp)) oda_CSp => oda_incupd_CSp
  end associate
end subroutine run_init

!> Each of the idealized thickness configurations that need no more than the default parameters fills the water
!! column, so that its layer thicknesses add up to the depth of the ocean, and gives positive thicknesses.  The
!! configurations are called with the temperature and salinity of a linear profile and with zero velocity.
subroutine test_ideal_thickness(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(init_state) :: st ! The state
  type(ALE_CS), pointer :: ALE_CSp => NULL() ! No ALE
  character(len=20) :: cfg(3) ! The thickness configurations
  character(len=40) :: opt(3,2) ! The parameters that each configuration needs
  real :: htot ! The total thickness of a column [m]
  real :: eta_m ! The height of the sea surface above the rest height that the configuration gives [m]
  real :: xn ! The normalized distance from the center of the SSH anomaly [nondim]
  real, parameter :: pi = 4.0*atan(1.0) ! The ratio of the circumference of a circle to its diameter [nondim]
  integer :: i, j, k, n

  cfg = [character(len=20) :: "lock_exchange", "external_gwave", "sloshing"]
  opt(1,:) = [character(len=40) :: 'FRONT_DISPLACEMENT = 20.0', 'THERMOCLINE_THICKNESS = 10.0']
  opt(2,:) = [character(len=40) :: 'SSH_ANOMALY_HEIGHT = 0.5', 'SSH_ANOMALY_WIDTH = 100.0']
  opt(3,:) = [character(len=40) :: 'SLOSHING_IC_AMPLITUDE = 10.0', 'S_REF = 35.0']
  do n=1,size(cfg)
    call start_test(fx, "state_ideal_"//trim(cfg(n)), [character(len=100) :: &
        'THICKNESS_CONFIG = "'//trim(cfg(n))//'"', 'TS_CONFIG = "linear"', 'T_TOP = 20.0', 'T_RANGE = 10.0', &
        'S_TOP = 35.0', 'S_RANGE = 2.0', 'VELOCITY_CONFIG = "zero"', opt(n,1), opt(n,2)])
    call run_init(fx, st, ALE_CSp)
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      htot = 0.0
      do k=1,fx%GV%ke ; htot = htot + st%h(i,j,k) * fx%GV%H_to_m ; enddo
      eta_m = 0.0
      if (n == 2) then
        ! The cosine bell of the surface height is 0.5 m high and 100 km wide, around the middle of the domain
        xn = min(1.0, abs((fx%G%geoLonT(i,j) - fx%G%west_lon - 0.5*fx%G%len_lon) / 100.0))
        eta_m = 0.5 * 0.5 * (1.0 + cos(pi*xn))
      endif
      call check_real(error, htot, (fx%G%bathyT(i,j) * fx%US%Z_to_m) + eta_m, thr=1.0e-9, rel=.true., &
                      more="the thicknesses fill the column, "//trim(cfg(n)))
      call check(error, minval(st%h(i,j,:)) >= 0.0, .true., more="no negative thickness, "//trim(cfg(n)))
    enddo ; enddo
    call end_init(st)
    call test_fixture_end(fx)
  enddo
end subroutine test_ideal_thickness

!> The thickness configurations that are specific to the test cases of the model (benchmark, Neverworld, seamount,
!! dumbbell, Phillips, DOME, DOME2D, adjustment2d, ISOMIP, soliton and rossby_front) are reached through
!! MOM_initialize_state, and each fills the water column with positive thicknesses that add up to the depth of the
!! ocean, apart from the configurations that give a surface height anomaly, which add up to more than the depth.
subroutine test_more_thickness(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(init_state) :: st ! The state
  type(ALE_CS), pointer :: ALE_CSp => NULL() ! No ALE
  character(len=20) :: cfg(9) ! The thickness configurations
  character(len=60) :: opt(9,3) ! The parameters that each configuration needs
  real :: htot ! The total thickness of a column [m]
  real :: rlay_old(5) ! The previous layer densities [R ~> kg m-3]
  integer :: i, j, k, n, nk_old

  opt(:,:) = '! unused'
  opt(2,1) = 'INIT_THICKNESS_PROFILE = 100.0, 200.0, 300.0, 200.0, 200.0'
  opt(8,1:3) = [character(len=60) :: 'ADJUSTMENT_WIDTH = 400.0', 'DELTA_S_STRAT = 2.0', 'ADJUSTMENT_DELTAS = 1.0']
  opt(3,1:2) = [character(len=60) :: 'TS_RANGE_S_LIGHT = 33.0', 'TS_RANGE_S_DENSE = 35.0']
  opt(5,1:2) = [character(len=60) :: 'JET_WIDTH = 100.0', 'JET_HEIGHT = 100.0']
  cfg = [character(len=20) :: "benchmark", "Neverworld", "seamount", "dumbbell", "phillips", "DOME", "DOME2D", &
                               "adjustment2d", "ISOMIP"]
  do n=1,size(cfg)
    call start_test(fx, "state_more_"//trim(cfg(n)), [character(len=100) :: &
        'THICKNESS_CONFIG = "'//trim(cfg(n))//'"', 'TS_CONFIG = "linear"', 'T_TOP = 20.0', 'T_RANGE = 10.0', &
        'S_TOP = 35.0', 'S_RANGE = 2.0', 'VELOCITY_CONFIG = "zero"', opt(n,1), opt(n,2), opt(n,3)])
    rlay_old(:) = fx%GV%Rlay(:) ; nk_old = fx%GV%nk_rho_varies
    fx%GV%Rlay(:) = [1023.0, 1023.4, 1023.8, 1024.2, 1024.6] * fx%US%kg_m3_to_R ; fx%GV%nk_rho_varies = 0
    call run_init(fx, st, ALE_CSp)
    fx%GV%Rlay(:) = rlay_old(:) ; fx%GV%nk_rho_varies = nk_old
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      htot = 0.0
      do k=1,fx%GV%ke ; htot = htot + st%h(i,j,k) * fx%GV%H_to_m ; enddo
      call check_real(error, htot, fx%G%bathyT(i,j) * fx%US%Z_to_m, thr=1.0e-5, rel=.true., &
                      more="the thicknesses fill the column, "//trim(cfg(n)))
      call check(error, minval(st%h(i,j,:)) >= 0.0, .true., more="no negative thickness, "//trim(cfg(n)))
    enddo ; enddo
    call end_init(st)
    call test_fixture_end(fx)
  enddo
end subroutine test_more_thickness

!> The temperature and salinity configurations of the test cases, set in MOM_initialize_state on a uniform
!! thickness of 200 m per layer, are the fields that the routines of the configurations give when they are called
!! with these thicknesses.  The value of every point is changed from the sentinel of the initial state.
subroutine test_more_ts(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(init_state) :: st ! The state
  type(ALE_CS), pointer :: ALE_CSp => NULL() ! No ALE
  character(len=20) :: cfg(10) ! The configurations of temperature and salinity
  character(len=60) :: opt(10,3) ! The parameters that each configuration needs
  real, allocatable :: T(:,:,:) ! The temperature that the routine of the configuration gives [C ~> degC]
  real, allocatable :: S(:,:,:) ! The salinity that the routine of the configuration gives [S ~> ppt]
  real, allocatable :: dz(:,:,:) ! The layer thicknesses of the uniform configuration [Z ~> m]
  real, allocatable :: depth(:,:) ! The depth of the ocean [Z ~> m]
  real :: rlay_old(5) ! The previous layer densities [R ~> kg m-3]
  integer :: i, j, k, n, nk_old

  opt(:,:) = '! unused'
  opt(2,1:3) = [character(len=60) :: 'ADJUSTMENT_WIDTH = 400.0', 'DELTA_S_STRAT = 2.0', 'ADJUSTMENT_DELTAS = 1.0']
  opt(6,1:2) = [character(len=60) :: 'TS_RANGE_S_LIGHT = 33.0', 'TS_RANGE_S_DENSE = 35.0']
  cfg = [character(len=20) :: "DOME2D", "adjustment2d", "baroclinic_zone", "sloshing", "seamount", "dumbbell", &
                               "SCM_CVMix_tests", "dense", "benchmark", "ISOMIP"]
  do n=1,size(cfg)
    call start_test(fx, "state_more_ts_"//trim(cfg(n)), [character(len=100) :: &
        'THICKNESS_CONFIG = "uniform"', 'TS_CONFIG = "'//trim(cfg(n))//'"', 'VELOCITY_CONFIG = "zero"', &
        'SLOSHING_IC_AMPLITUDE = 10.0', 'S_REF = 35.0', 'T_REF = 10.0', 'USE_REGRIDDING = True', &
        'REGRIDDING_COORDINATE_MODE = "ZSTAR"', &
        opt(n,1), opt(n,2), opt(n,3)])
    allocate(T(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=-99.0)
    allocate(S(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=-99.0)
    allocate(dz(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=200.0*fx%US%m_to_Z)
    allocate(depth(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=1000.0*fx%US%m_to_Z)
    rlay_old(:) = fx%GV%Rlay(:) ; nk_old = fx%GV%nk_rho_varies
    fx%GV%Rlay(:) = [1023.0, 1023.4, 1023.8, 1024.2, 1024.6] * fx%US%kg_m3_to_R ; fx%GV%nk_rho_varies = 0
    call run_init(fx, st, ALE_CSp)
    select case (trim(cfg(n)))
      case ("DOME2D") ; call DOME2d_initialize_temperature_salinity(T, S, dz, fx%G, fx%GV, fx%US, fx%PF, .false.)
      case ("adjustment2d") ; call adjustment_initialize_temperature_salinity(T, S, dz, depth, fx%G, fx%GV, &
                                                                              fx%US, fx%PF, .false.)
      case ("baroclinic_zone") ; call baroclinic_zone_init_temperature_salinity(T, S, dz, depth, fx%G, fx%GV, &
                                                                                fx%US, fx%PF, .false.)
      case ("sloshing") ; call sloshing_initialize_temperature_salinity(T, S, dz, fx%G, fx%GV, fx%US, fx%PF, .false.)
      case ("seamount") ; call seamount_initialize_temperature_salinity(T, S, dz, fx%G, fx%GV, fx%US, fx%PF, .false.)
      case ("dumbbell") ; call dumbbell_initialize_temperature_salinity(T, S, dz, fx%G, fx%GV, fx%US, fx%PF, .false.)
      case ("SCM_CVMix_tests") ; call SCM_CVMix_tests_TS_init(T, S, dz, fx%G, fx%GV, fx%US, fx%PF, .false.)
      case ("dense") ; call dense_water_initialize_TS(fx%G, fx%GV, fx%US, fx%PF, T, S, dz, .false.)
      case ("benchmark") ; call benchmark_init_temperature_salinity(T, S, fx%G, fx%GV, fx%US, fx%PF, st%EOS, 0.0, &
                                                                     .false.)
      case ("ISOMIP") ; call ISOMIP_initialize_temperature_salinity(T, S, dz, depth, fx%G, fx%GV, fx%US, fx%PF, &
                                                                    st%EOS, .false.)
    end select
    fx%GV%Rlay(:) = rlay_old(:) ; fx%GV%nk_rho_varies = nk_old
    do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      call check_real(error, st%tv%T(i,j,k) * fx%US%C_to_degC, T(i,j,k) * fx%US%C_to_degC, thr=1.0e-12, &
                      more="temperature of "//trim(cfg(n)))
      call check_real(error, st%tv%S(i,j,k) * fx%US%S_to_ppt, S(i,j,k) * fx%US%S_to_ppt, thr=1.0e-12, &
                      more="salinity of "//trim(cfg(n)))
    enddo ; enddo ; enddo
    call check(error, minval(st%tv%T(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:)) > -90.0*fx%US%degC_to_C, .true., &
               more="every temperature is set, "//trim(cfg(n)))
    call check(error, minval(st%tv%S(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:)) > -90.0*fx%US%ppt_to_S, .true., &
               more="every salinity is set, "//trim(cfg(n)))
    call end_init(st)
    deallocate(T, S, dz, depth)
    call test_fixture_end(fx)
  enddo
end subroutine test_more_ts

!> Check that the velocities in the computational domain of an initialized state are the same as given arrays
subroutine check_uv_same(error, fx, st, u, v, more)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  type(test_fixture_type), intent(in) :: fx !< The test fixture
  type(init_state),        intent(in) :: st !< The initialized state
  real,                    intent(in) :: u(:,:,:) !< The expected zonal velocity [L T-1 ~> m s-1]
  real,                    intent(in) :: v(:,:,:) !< The expected meridional velocity [L T-1 ~> m s-1]
  character(len=*),        intent(in) :: more !< A label for the check
  ! Local variables
  integer :: i, j, k ! Loop indices

  do k=1,fx%GV%ke
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%IscB,fx%G%IecB
      call check_real(error, st%u(i,j,k) * fx%US%L_T_to_m_s, &
                      u(i-fx%G%IsdB+1,j-fx%G%jsd+1,k) * fx%US%L_T_to_m_s, thr=1.0e-12, more="u, "//more)
    enddo ; enddo
    do j=fx%G%JscB,fx%G%JecB ; do i=fx%G%isc,fx%G%iec
      call check_real(error, st%v(i,j,k) * fx%US%L_T_to_m_s, &
                      v(i-fx%G%isd+1,j-fx%G%JsdB+1,k) * fx%US%L_T_to_m_s, thr=1.0e-12, more="v, "//more)
    enddo ; enddo
  enddo
end subroutine check_uv_same

!> The Rossby front thicknesses, temperature and salinity, and velocities, set in MOM_initialize_state, are those
!! of the routines of the configuration, and the soliton thicknesses and velocities are those of its routines.
subroutine test_front_soliton(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(init_state) :: st ! The state
  type(ALE_CS), pointer :: ALE_CSp => NULL() ! No ALE
  real, allocatable :: h(:,:,:) ! The thicknesses of the routine of the configuration [H ~> m or kg m-2]
  real, allocatable :: dz(:,:,:) ! The thicknesses of the routine of the configuration [Z ~> m]
  real, allocatable :: T(:,:,:) ! The temperature of the routine of the configuration [C ~> degC]
  real, allocatable :: S(:,:,:) ! The salinity of the routine of the configuration [S ~> ppt]
  real, allocatable :: u(:,:,:) ! The zonal velocity of the routine of the configuration [L T-1 ~> m s-1]
  real, allocatable :: v(:,:,:) ! The meridional velocity of the routine of the configuration [L T-1 ~> m s-1]
  real, allocatable :: depth(:,:) ! The depth of the ocean [Z ~> m]
  real, allocatable :: f_old(:,:) ! The Coriolis parameter of the shared grid [T-1 ~> s-1]
  integer :: i, j, k

  call start_test(fx, "state_rossby", [character(len=100) :: 'THICKNESS_CONFIG = "rossby_front"', &
      'TS_CONFIG = "rossby_front"', 'VELOCITY_CONFIG = "rossby_front"', 'T_RANGE = 20.0', 'T_REF = 10.0', &
      'S_REF = 34.0'])
  allocate(h(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=-99.0)
  allocate(T, S, mold=h) ; T(:,:,:) = -99.0 ; S(:,:,:) = -99.0
  allocate(u(fx%G%IsdB:fx%G%IedB, fx%G%jsd:fx%G%jed, fx%GV%ke), source=-99.0)
  allocate(v(fx%G%isd:fx%G%ied, fx%G%JsdB:fx%G%JedB, fx%GV%ke), source=-99.0)
  f_old = fx%G%CoriolisBu(:,:) ; fx%G%CoriolisBu(:,:) = 1.0e-4 * fx%US%T_to_s
  call run_init(fx, st, ALE_CSp)
  call Rossby_front_initialize_thickness(h, fx%G, fx%GV, fx%US, fx%PF, .false.)
  do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real(error, st%h(i,j,k) * fx%GV%H_to_m, h(i,j,k) * fx%GV%H_to_m, thr=1.0e-12, more="Rossby h")
  enddo ; enddo ; enddo
  h(:,:,:) = st%h(:,:,:) ! The velocity needs the thicknesses in the halos, which MOM_initialize_state fills
  call Rossby_front_initialize_temperature_salinity(T, S, h, fx%G, fx%GV, fx%US, fx%PF, .false.)
  call Rossby_front_initialize_velocity(u, v, h, fx%G, fx%GV, fx%US, fx%PF, .false.)
  do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real(error, st%tv%T(i,j,k) * fx%US%C_to_degC, T(i,j,k) * fx%US%C_to_degC, thr=1.0e-12, more="Rossby T")
    call check_real(error, st%tv%S(i,j,k) * fx%US%S_to_ppt, S(i,j,k) * fx%US%S_to_ppt, thr=1.0e-12, more="Rossby S")
  enddo ; enddo ; enddo
  fx%G%CoriolisBu(:,:) = f_old(:,:)
  call check(error, maxval(abs(st%u(fx%G%IscB:fx%G%IecB,fx%G%jsc:fx%G%jec,:))) > 0.0, .true., &
             more="the Rossby front has a zonal flow")
  do k=1,fx%GV%ke
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%IscB,fx%G%IecB
      call check_real(error, st%u(i,j,k) * fx%US%L_T_to_m_s, u(i,j,k) * fx%US%L_T_to_m_s, thr=1.0e-12, &
                      more="Rossby u")
    enddo ; enddo
  enddo
  call end_init(st)
  deallocate(h, T, S, u, v)
  call test_fixture_end(fx)

  call start_test(fx, "state_soliton", [character(len=100) :: 'THICKNESS_CONFIG = "soliton"', &
      'TS_CONFIG = "linear"', 'T_TOP = 20.0', 'T_RANGE = 10.0', 'S_TOP = 35.0', 'S_RANGE = 2.0', &
      'VELOCITY_CONFIG = "soliton"', 'BETA = 1.0e-9'])
  allocate(dz(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=-99.0)
  allocate(depth(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=1000.0*fx%US%m_to_Z)
  allocate(u(fx%G%IsdB:fx%G%IedB, fx%G%jsd:fx%G%jed, fx%GV%ke), source=-99.0)
  allocate(v(fx%G%isd:fx%G%ied, fx%G%JsdB:fx%G%JedB, fx%GV%ke), source=-99.0)
  call run_init(fx, st, ALE_CSp)
  call soliton_initialize_thickness(dz, depth, fx%G, fx%GV, fx%US, fx%PF, .false.)
  call soliton_initialize_velocity(u, v, fx%G, fx%GV, fx%US, fx%PF, .false.)
  if (fx%GV%Boussinesq) then
    do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      call check_real(error, st%h(i,j,k) * fx%GV%H_to_m, dz(i,j,k) * fx%US%Z_to_m, thr=1.0e-12, more="soliton h")
    enddo ; enddo ; enddo
  endif
  call check_uv_same(error, fx, st, u, v, "soliton")
  call end_init(st)
  deallocate(dz, depth, u, v)
  call test_fixture_end(fx)
end subroutine test_front_soliton

!> The Phillips velocity configuration of MOM_initialize_state is the velocity of the Phillips routine.
subroutine test_phillips_vel(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(init_state) :: st ! The state
  type(ALE_CS), pointer :: ALE_CSp => NULL() ! No ALE
  real, allocatable :: u(:,:,:) ! The zonal velocity of the routine of the configuration [L T-1 ~> m s-1]
  real, allocatable :: v(:,:,:) ! The meridional velocity of the routine of the configuration [L T-1 ~> m s-1]

  call start_test(fx, "state_phillips_v", [character(len=100) :: 'THICKNESS_CONFIG = "uniform"', &
      'TS_CONFIG = "linear"', 'T_TOP = 20.0', 'T_RANGE = 10.0', 'S_TOP = 35.0', 'S_RANGE = 2.0', &
      'VELOCITY_CONFIG = "phillips"', 'JET_WIDTH = 100.0', 'JET_HEIGHT = 100.0', 'VELOCITY_IC_PERTURB_AMP = 0.002'])
  allocate(u(fx%G%IsdB:fx%G%IedB, fx%G%jsd:fx%G%jed, fx%GV%ke), source=-99.0)
  allocate(v(fx%G%isd:fx%G%ied, fx%G%JsdB:fx%G%JedB, fx%GV%ke), source=-99.0)
  call run_init(fx, st, ALE_CSp)
  call Phillips_initialize_velocity(u, v, fx%G, fx%GV, fx%US, fx%PF, .false.)
  call check_uv_same(error, fx, st, u, v, "Phillips")
  call check(error, maxval(abs(st%u(fx%G%IscB:fx%G%IecB,fx%G%jsc:fx%G%jec,:))) > 0.0, .true., &
             more="the Phillips perturbation is not zero")
  call end_init(st)
  deallocate(u, v)
  call test_fixture_end(fx)
end subroutine test_phillips_vel

!> The assimilation update with increments from a file adds the increments to the state in one step when the
!! update is a direct insertion, and with full fields from the file the state is replaced by the fields of the file.
!! The data have the same layers as the model, so the remapping to the layers of the data does not change them.
subroutine test_oda_incupd(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(init_state) :: st ! The state
  type(ALE_CS), pointer :: ALE_CSp => NULL() ! No ALE
  type(oda_incupd_CS), pointer :: oda_CSp => NULL() ! The control structure of the update
  real, allocatable :: a(:,:,:,:) ! The fields to write [various]
  real, allocatable :: au(:,:,:), av(:,:,:) ! The velocities to write [m s-1]
  real, allocatable :: T0(:,:,:), S0(:,:,:) ! The initial temperature [C ~> degC] and salinity [S ~> ppt]
  real, allocatable :: Tinc(:,:,:) ! The saved temperature increment [degC]
  real, allocatable :: hobs(:,:,:) ! The saved thicknesses of the observations [m]
  real :: dT, dS, du, dv ! The change of the fields, from the file for increments [degC], [ppt], [m s-1]
  logical :: inc ! True if the file holds increments
  integer :: i, j, k, n

  do n=1,2
    inc = (n == 1)
    call start_test(fx, "state_oda", [character(len=100) :: 'THICKNESS_CONFIG = "uniform"', &
        'TS_CONFIG = "linear"', 'T_TOP = 20.0', 'T_RANGE = 10.0', 'S_TOP = 35.0', 'S_RANGE = 2.0', &
        'VELOCITY_CONFIG = "zero"', 'ODA_INCUPD = True', 'ODA_INCUPD_FILE = "state_oda.nc"', 'DT = 100.0', &
        'ODA_INCUPD_NHOURS = 0.0', 'ODA_TEMPINC_VAR = "temp"', 'ODA_SALTINC_VAR = "salt"', &
        'ODA_INCUPD_UV = True', 'ODA_INCUPD_UV_FILE = "state_oda_uv.nc"', 'ODA_UINC_VAR = "u"', &
        'ODA_VINC_VAR = "v"', 'DEBUG = True', 'ODA_INCUPD_SAVE = True', &
        'ODA_INCUPD_OUTPUT_FILE = "state_oda_inc"', merge('ODA_INCUPD_INC = True ', 'ODA_INCUPD_INC = False', inc)])
    associate(G => fx%G, GV => fx%GV)
      allocate(a(G%isd:G%ied, G%jsd:G%jed, GV%ke, 3), source=0.0)
      a(:,:,:,1) = 200.0
      do k=1,GV%ke
        if (inc) then
          a(:,:,k,2) = 0.5 ; a(:,:,k,3) = -0.25
        else
          a(:,:,k,2) = 12.0 + real(k) ; a(:,:,k,3) = 33.0 + 0.1*real(k)
        endif
      enddo
      call write_grid_file(fx, "state_oda.nc", [character(len=8) :: "h", "temp", "salt"], 'h', 'L', a)
      allocate(au(G%IsdB:G%IedB, G%jsd:G%jed, GV%ke), source=0.3)
      allocate(av(G%isd:G%ied, G%JsdB:G%JedB, GV%ke), source=-0.2)
      call write_uv_file(fx, "state_oda_uv.nc", au, av)
      call remove_file("state_oda_inc.nc")
      call run_init(fx, st, ALE_CSp, oda_CSp=oda_CSp)
      call check(error, associated(oda_CSp), more="the update is set up")
      allocate(T0, source=st%tv%T) ; allocate(S0, source=st%tv%S)
      allocate(Tinc(G%isd:G%ied, G%jsd:G%jed, GV%ke), source=0.0)
      allocate(hobs(G%isd:G%ied, G%jsd:G%jed, GV%ke), source=0.0)
      if (inc) then
        call check(error, file_exists("state_oda_inc.nc"), .false., more="increments that are read are not saved")
      else
        call check(error, file_exists("state_oda_inc.nc"), more="the increments of full fields are saved")
        call MOM_read_data("state_oda_inc.nc", "T_inc", Tinc, G%Domain, timelevel=1)
        call MOM_read_data("state_oda_inc.nc", "h_obs", hobs, G%Domain, timelevel=1)
        do k=1,GV%ke ; do j=G%jsc,G%jec ; do i=G%isc,G%iec
          call check_real(error, Tinc(i,j,k), (12.0 + real(k)) - (T0(i,j,k) * fx%US%C_to_degC), thr=1.0e-9, &
                          more="the saved temperature increment is the file minus the initial temperature")
          ! initialize_oda_incupd_file in MOM_state_initialization.F90 reads the thicknesses with scale=US%m_to_Z
          ! but stores them in thickness units H, so the saved thicknesses are only right if Z and H are scaled
          ! alike.  The check is skipped when they are not.
          if (abs((fx%US%m_to_Z * fx%GV%H_to_MKS) - 1.0) < 1.0e-12) &
            call check_real(error, hobs(i,j,k), 200.0, thr=1.0e-9, more="the saved thicknesses are those of the file")
        enddo ; enddo ; enddo
      endif
      call apply_oda_incupd(st%h, st%tv, st%u, st%v, 100.0*fx%US%s_to_T, G, GV, fx%US, oda_CSp)
      do k=1,GV%ke ; do j=G%jsc,G%jec ; do i=G%isc,G%iec
        dT = 12.0 + real(k) - (T0(i,j,k) * fx%US%C_to_degC) ; dS = 33.0 + 0.1*real(k) - (S0(i,j,k) * fx%US%S_to_ppt)
        if (inc) then ; dT = 0.5 ; dS = -0.25 ; endif
        call check_real(error, (st%tv%T(i,j,k) - T0(i,j,k)) * fx%US%C_to_degC, dT, thr=1.0e-9, &
                        more="the temperature is changed by the increment")
        call check_real(error, (st%tv%S(i,j,k) - S0(i,j,k)) * fx%US%S_to_ppt, dS, thr=1.0e-9, &
                        more="the salinity is changed by the increment")
        call check_real(error, st%h(i,j,k) * GV%H_to_m, 200.0, thr=1.0e-9, more="the thicknesses are not changed")
      enddo ; enddo ; enddo
      du = 0.3 ; dv = -0.2
      do k=1,GV%ke
        do j=G%jsc,G%jec ; do i=G%IscB,G%IecB
          if (G%mask2dCu(i,j) > 0.0) call check_real(error, st%u(i,j,k) * fx%US%L_T_to_m_s, du, thr=1.0e-9, &
                                                     more="the zonal velocity is changed by the increment")
        enddo ; enddo
        do j=G%JscB,G%JecB ; do i=G%isc,G%iec
          if (G%mask2dCv(i,j) > 0.0) call check_real(error, st%v(i,j,k) * fx%US%L_T_to_m_s, dv, thr=1.0e-9, &
                                                     more="the meridional velocity is changed by the increment")
        enddo ; enddo
      enddo
    end associate
    call oda_incupd_end(oda_CSp)
    deallocate(a, au, av, T0, S0, Tinc, hobs)
    call remove_file("state_oda_inc.nc")
    call end_init(st)
    call test_fixture_end(fx)
  enddo
end subroutine test_oda_incupd

!> Release the state
subroutine end_init(st)
  type(init_state), intent(inout) :: st !< The state to release

  deallocate(st%u, st%v, st%h, st%tv%T, st%tv%S)
  call restart_end(st%restart_CS)
end subroutine end_init

!> Check the layer thicknesses of every column in the computational domain against a profile [m]
subroutine check_h_profile(error, fx, st, expect_m, more)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  type(test_fixture_type), intent(in) :: fx !< The test fixture
  type(init_state),        intent(in) :: st !< The initialized state
  real,                    intent(in) :: expect_m(:) !< The expected thicknesses of the layers [m]
  character(len=*),        intent(in) :: more !< A label for the check
  ! Local variables
  integer :: i, j, k ! Loop indices

  do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real(error, st%h(i,j,k) * fx%GV%H_to_m, expect_m(k), thr=1.0e-9, rel=.true., more=more)
  enddo ; enddo ; enddo
end subroutine check_h_profile

!> Check the temperature and salinity of every column in the computational domain against profiles
subroutine check_ts_profile(error, fx, st, T_degC, S_ppt, more)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  type(test_fixture_type), intent(in) :: fx !< The test fixture
  type(init_state),        intent(in) :: st !< The initialized state
  real,                    intent(in) :: T_degC(:) !< The expected temperatures of the layers [degC]
  real,                    intent(in) :: S_ppt(:) !< The expected salinities of the layers [ppt]
  character(len=*),        intent(in) :: more !< A label for the check
  ! Local variables
  integer :: i, j, k ! Loop indices

  do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real(error, st%tv%T(i,j,k) * fx%US%C_to_degC, T_degC(k), thr=1.0e-9, rel=.true., &
                    more="temperature, "//more)
    call check_real(error, st%tv%S(i,j,k) * fx%US%S_to_ppt, S_ppt(k), thr=1.0e-9, rel=.true., &
                    more="salinity, "//more)
  enddo ; enddo ; enddo
end subroutine check_ts_profile

!> Check the velocities in the computational domain against constant values [m s-1]
subroutine check_uv_const(error, fx, st, u_ms, v_ms, more)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  type(test_fixture_type), intent(in) :: fx !< The test fixture
  type(init_state),        intent(in) :: st !< The initialized state
  real,                    intent(in) :: u_ms !< The expected zonal velocity [m s-1]
  real,                    intent(in) :: v_ms !< The expected meridional velocity [m s-1]
  character(len=*),        intent(in) :: more !< A label for the check
  ! Local variables
  integer :: i, j, k ! Loop indices

  do k=1,fx%GV%ke
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%IscB,fx%G%IecB
      call check_real(error, st%u(i,j,k) * fx%US%L_T_to_m_s, u_ms, thr=1.0e-12, more="u, "//more)
    enddo ; enddo
    do j=fx%G%JscB,fx%G%JecB ; do i=fx%G%isc,fx%G%iec
      call check_real(error, st%v(i,j,k) * fx%US%L_T_to_m_s, v_ms, thr=1.0e-12, more="v, "//more)
    enddo ; enddo
  enddo
end subroutine check_uv_const

!> Delete a file from an earlier run if it exists, because FMS does not overwrite netCDF files
subroutine remove_file(filename)
  character(len=*), intent(in) :: filename !< The name of the file to delete
  ! Local variables
  logical :: exists ! True if the file exists
  integer :: unit ! A Fortran unit number

  inquire(file=trim(filename), exist=exists)
  if (exists) then
    open(newunit=unit, file=trim(filename), status='old')
    close(unit, status='delete')
  endif
end subroutine remove_file

!> Write fields on the model grid to a file.  Every field has the same horizontal grid and vertical axis.
subroutine write_grid_file(fx, filename, names, hor_grid, z_grid, a)
  type(test_fixture_type), intent(in) :: fx !< The test fixture
  character(len=*),        intent(in) :: filename !< The name of the file to write
  character(len=*),        intent(in) :: names(:) !< The names of the fields
  character(len=1),        intent(in) :: hor_grid !< The horizontal grid of the fields: h, u, or v
  character(len=*),        intent(in) :: z_grid !< The vertical axis of every field, or of each in
                                                 !! turn: L for layers, i for interfaces, or 1 for 2-d fields
  real,                    intent(in) :: a(:,:,:,:) !< The fields to write, by name, in units of the file [various]
  ! Local variables
  type(vardesc), allocatable :: vars(:) ! The descriptions of the variables
  type(MOM_field), allocatable :: fields(:) ! The fields in the file
  type(MOM_infra_file) :: io ! The I/O handle of the file
  real, allocatable :: b(:,:,:) ! A copy of one field to write [various]
  character(len=1) :: zg ! The vertical axis of a field
  integer :: n, nk

  allocate(vars(size(names)), fields(size(names)))
  do n=1,size(names)
    zg = z_grid(min(n, len(z_grid)):min(n, len(z_grid)))
    vars(n) = var_desc(trim(names(n)), "1", "A field for the unit tests", hor_grid=hor_grid, z_grid=zg, t_grid='1')
  enddo
  call remove_file(filename)
  call create_MOM_file(io, filename, vars, size(names), fields, SINGLE_FILE, G=fx%G, GV=fx%GV)
  do n=1,size(names)
    zg = z_grid(min(n, len(z_grid)):min(n, len(z_grid)))
    nk = 1 ; if (zg == 'L') nk = fx%GV%ke ; if (zg == 'i') nk = fx%GV%ke + 1
    b = a(:,:,1:nk,n)
    call MOM_write_field(io, fields(n), fx%G%Domain, b)
  enddo
  call io%close()
end subroutine write_grid_file

!> Write one-dimensional profiles that have a vertical axis of layers or of interfaces to a file
subroutine write_profile_file(fx, filename, names, z_grid, a)
  type(test_fixture_type), intent(in) :: fx !< The test fixture
  character(len=*),        intent(in) :: filename !< The name of the file to write
  character(len=*),        intent(in) :: names(:) !< The names of the profiles
  character(len=1),        intent(in) :: z_grid !< The vertical axis: L for layers or i for interfaces
  real,                    intent(in) :: a(:,:) !< The profiles to write, by name [various]
  ! Local variables
  type(vardesc), allocatable :: vars(:) ! The descriptions of the variables
  type(MOM_field), allocatable :: fields(:) ! The fields in the file
  type(MOM_netCDF_file) :: io ! The I/O handle of the file
  integer :: n

  allocate(vars(size(names)), fields(size(names)))
  do n=1,size(names)
    vars(n) = var_desc(trim(names(n)), "1", "A profile for the unit tests", z_grid=z_grid, hor_grid='1', t_grid='1')
  enddo
  call remove_file(filename)
  call create_MOM_file(io, filename, vars, size(names), fields, SINGLE_FILE, GV=fx%GV)
  do n=1,size(names)
    call MOM_write_field(io, fields(n), a(:,n))
  enddo
  call io%close()
end subroutine write_profile_file

!> The thickness that the file tests put in layer k of the column at i,j [m]
real function file_h(i, j, k, G)
  integer,               intent(in) :: i !< The i-index of the column
  integer,               intent(in) :: j !< The j-index of the column
  integer,               intent(in) :: k !< The index of the layer
  type(ocean_grid_type), intent(in) :: G !< The ocean grid

  file_h = 100.0 + 20.0*real(k) + 5.0*real(i - G%isc) + 3.0*real(j - G%jsc)
end function file_h

!> Temperatures and salinities, and velocities, that are different at every point of the grid, and layer [degC],
!! [ppt] and [m s-1]
real function file_ts(i, j, k, G, offset)
  integer,               intent(in) :: i !< The i-index of the column
  integer,               intent(in) :: j !< The j-index of the column
  integer,               intent(in) :: k !< The index of the layer
  type(ocean_grid_type), intent(in) :: G !< The ocean grid
  real,                  intent(in) :: offset !< An offset that distinguishes the fields [various]

  file_ts = offset + 1.5*real(k) + 0.25*real(i - G%isc) - 0.5*real(j - G%jsc)
end function file_ts

!> Uniform thicknesses divide the maximum depth into equal layers, and the linear profile of temperature and salinity
!! is T = T_top - T_range (k - 1/2) / nz, and similarly for S.  With T_top = 20, T_range = 10, S_top = 35, and
!! S_range = 2, the temperatures are 19, 17, 15, 13 and 11 degC and the salinities are 34.8, 34.4, 34.0, 33.6 and
!! 33.2 ppt.  The velocity is the constant that is asked for, and the thicknesses are also set in the halos.
subroutine test_uniform_linear(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(init_state) :: st ! The state
  type(ALE_CS), pointer :: ALE_CSp => NULL() ! No ALE
  integer :: i, j, k

  call start_test(fx, "state_uniform", [character(len=100) :: 'THICKNESS_CONFIG = "uniform"', &
      'TS_CONFIG = "linear"', 'T_TOP = 20.0', 'T_RANGE = 10.0', 'S_TOP = 35.0', 'S_RANGE = 2.0', &
      'VELOCITY_CONFIG = "uniform"', 'INITIAL_U_CONST = 0.3', 'INITIAL_V_CONST = -0.2'])
  call run_init(fx, st, ALE_CSp)
  call check_h_profile(error, fx, st, [200., 200., 200., 200., 200.], "200 m layers")
  call check_ts_profile(error, fx, st, [19., 17., 15., 13., 11.], [34.8, 34.4, 34.0, 33.6, 33.2], "linear profile")
  call check_uv_const(error, fx, st, 0.3, -0.2, "uniform velocity")
  do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isd,fx%G%ied
    call check_real(error, st%h(i,j,k) * fx%GV%H_to_m, 200.0, thr=1.0e-9, rel=.true., &
                    more="thicknesses in the halos in x are filled")
  enddo ; enddo ; enddo
  call end_init(st)
  call test_fixture_end(fx)
end subroutine test_uniform_linear

!> Thicknesses that are listed as parameters give interfaces that are the cumulative sums from the bottom of the
!! maximum depth, here 100, 200, 300, 200 and 200 m.  The temperatures that are fitted at the salinity of 35 ppt
!! have the layer densities that are asked for, so that rho(T, S) = Rlay with the linear equation of state, and the
!! zero velocity replaces the sentinel values.
subroutine test_param_fit(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(init_state) :: st ! The state
  type(ALE_CS), pointer :: ALE_CSp => NULL() ! No ALE
  real :: Rlay_save(5) ! The layer densities of the vertical grid that the test replaces [R ~> kg m-3]
  real :: rho ! The density of a layer [R ~> kg m-3]
  integer :: i, j, k

  call start_test(fx, "state_param_fit", [character(len=100) :: 'THICKNESS_CONFIG = "param"', &
      'THICKNESS_INIT_VALUES = 100., 200., 300., 200., 200.', 'TS_CONFIG = "fit"', 'T_REF = 10.0', &
      'S_REF = 35.0', 'VELOCITY_CONFIG = "zero"'])
  Rlay_save(:) = fx%GV%Rlay(:)
  do k=1,5 ; fx%GV%Rlay(k) = fx%US%kg_m3_to_R * (1022.0 + 1.0*real(k-1)) ; enddo
  call run_init(fx, st, ALE_CSp)
  call check_h_profile(error, fx, st, [100., 200., 300., 200., 200.], "thicknesses from parameters")
  call check_uv_const(error, fx, st, 0.0, 0.0, "zero velocity")
  do k=1,5 ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real(error, st%tv%S(i,j,k) * fx%US%S_to_ppt, 35.0, thr=1.0e-12, rel=.true., &
                    more="the salinity stays at its reference value")
    call calculate_density(st%tv%T(i,j,k), st%tv%S(i,j,k), 0.0, rho, st%EOS)
    call check_real(error, rho * fx%US%R_to_kg_m3, 1022.0 + 1.0*real(k-1), thr=1.0e-9, rel=.true., &
                    more="fitted temperatures give the target density")
  enddo ; enddo ; enddo
  fx%GV%Rlay(:) = Rlay_save(:)
  call end_init(st)
  call test_fixture_end(fx)
end subroutine test_param_fit

!> A list of the depths of the interfaces, which are positive downward in the file and are converted to the heights
!! of the interfaces, gives the layers 100, 200, 300, 200 and 200 m thick.  Fitting the salinity at T = 10 degC
!! gives rho = 1000 - 2 + 0.8 S equal to the density of the layer, so that S = (Rlay - 998) / 0.8.
subroutine test_list_fit_salinity(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(init_state) :: st ! The state
  type(ALE_CS), pointer :: ALE_CSp => NULL() ! No ALE
  real :: Rlay_save(5) ! The layer densities of the vertical grid that the test replaces [R ~> kg m-3]
  integer :: i, j, k

  call start_test(fx, "state_list_fit", [character(len=100) :: 'THICKNESS_CONFIG = "list"', &
      'INTERFACE_IC_FILE = "state_list.nc"', 'INTERFACE_IC_VAR = "zi"', 'TS_CONFIG = "fit"', 'T_REF = 10.0', &
      'FIT_SALINITY = True', 'VELOCITY_CONFIG = "zero"'])
  call write_profile_file(fx, "state_list.nc", [character(len=8) :: "zi"], 'i', &
                          reshape([0., 100., 300., 600., 800., 1000.], [6, 1]))
  Rlay_save(:) = fx%GV%Rlay(:)
  do k=1,5 ; fx%GV%Rlay(k) = fx%US%kg_m3_to_R * (1022.0 + 1.0*real(k-1)) ; enddo
  call run_init(fx, st, ALE_CSp)
  call check_h_profile(error, fx, st, [100., 200., 300., 200., 200.], "thicknesses from a list of depths")
  do k=1,5 ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real(error, st%tv%T(i,j,k) * fx%US%C_to_degC, 10.0, thr=1.0e-12, rel=.true., &
                    more="the temperature stays at its reference value")
    call check_real(error, st%tv%S(i,j,k) * fx%US%S_to_ppt, (1022.0 + 1.0*real(k-1) - 998.0) / 0.8, &
                    thr=1.0e-9, rel=.true., more="the fitted salinity gives the target density")
  enddo ; enddo ; enddo
  fx%GV%Rlay(:) = Rlay_save(:)
  call end_init(st)
  call test_fixture_end(fx)
end subroutine test_list_fit_salinity

!> Thicknesses, temperature, salinity and velocities that differ from point to point are read from files, and are
!! recovered at every point of the computational domain.
subroutine test_files(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(init_state) :: st ! The state
  type(ALE_CS), pointer :: ALE_CSp => NULL() ! No ALE
  real, allocatable :: a(:,:,:,:), au(:,:,:), av(:,:,:) ! Fields to write [various]
  integer :: i, j, k

  call start_test(fx, "state_files", [character(len=100) :: 'THICKNESS_CONFIG = "thickness_file"', &
      'THICKNESS_FILE = "state_h.nc"', 'TS_CONFIG = "file"', 'TS_FILE = "state_ts.nc"', 'TEMP_IC_VAR = "T"', &
      'SALT_IC_VAR = "S"', 'VELOCITY_CONFIG = "file"', 'VELOCITY_FILE = "state_uv.nc"'])
  associate(G => fx%G, GV => fx%GV)
    allocate(a(G%isd:G%ied, G%jsd:G%jed, GV%ke, 2))
    do k=1,GV%ke ; do j=G%jsd,G%jed ; do i=G%isd,G%ied
      a(i,j,k,1) = file_h(i, j, k, G)
    enddo ; enddo ; enddo
    call write_grid_file(fx, "state_h.nc", [character(len=8) :: "h"], 'h', 'L', a(:,:,:,1:1))
    do k=1,GV%ke ; do j=G%jsd,G%jed ; do i=G%isd,G%ied
      a(i,j,k,1) = file_ts(i, j, k, G, 5.0) ; a(i,j,k,2) = file_ts(i, j, k, G, 30.0)
    enddo ; enddo ; enddo
    call write_grid_file(fx, "state_ts.nc", [character(len=8) :: "T", "S"], 'h', 'L', a)
    allocate(au(G%IsdB:G%IedB, G%jsd:G%jed, GV%ke), av(G%isd:G%ied, G%JsdB:G%JedB, GV%ke))
    do k=1,GV%ke ; do j=G%jsd,G%jed ; do i=G%IsdB,G%IedB
      au(i,j,k) = file_ts(i, j, k, G, 0.1)
    enddo ; enddo ; enddo
    do k=1,GV%ke ; do j=G%JsdB,G%JedB ; do i=G%isd,G%ied
      av(i,j,k) = file_ts(i, j, k, G, -0.2)
    enddo ; enddo ; enddo
    call write_uv_file(fx, "state_uv.nc", au, av)
    call run_init(fx, st, ALE_CSp)
    do k=1,GV%ke ; do j=G%jsc,G%jec
      do i=G%isc,G%iec
        call check_real(error, st%h(i,j,k) * GV%H_to_m, file_h(i, j, k, G), thr=1.0e-9, rel=.true., &
                        more="thicknesses are read from the file")
        call check_real(error, st%tv%T(i,j,k) * fx%US%C_to_degC, file_ts(i, j, k, G, 5.0), thr=1.0e-9, rel=.true., &
                        more="temperatures are read from the file")
        call check_real(error, st%tv%S(i,j,k) * fx%US%S_to_ppt, file_ts(i, j, k, G, 30.0), thr=1.0e-9, rel=.true., &
                        more="salinities are read from the file")
      enddo
      do i=G%IscB,G%IecB
        call check_real(error, st%u(i,j,k) * fx%US%L_T_to_m_s, file_ts(i, j, k, G, 0.1), thr=1.0e-9, rel=.true., &
                        more="zonal velocities are read from the file")
      enddo
    enddo ; enddo
    do k=1,GV%ke ; do j=G%JscB,G%JecB ; do i=G%isc,G%iec
      call check_real(error, st%v(i,j,k) * fx%US%L_T_to_m_s, file_ts(i, j, k, G, -0.2), thr=1.0e-9, rel=.true., &
                      more="meridional velocities are read from the file")
    enddo ; enddo ; enddo
  end associate
  call end_init(st)
  call test_fixture_end(fx)
end subroutine test_files

!> Write the velocity components on the model grid to a file
subroutine write_uv_file(fx, filename, u, v)
  type(test_fixture_type), intent(in) :: fx !< The test fixture
  character(len=*),        intent(in) :: filename !< The name of the file to write
  real,                    intent(in) :: u(:,:,:) !< The zonal velocity to write [m s-1]
  real,                    intent(in) :: v(:,:,:) !< The meridional velocity to write [m s-1]
  ! Local variables
  type(vardesc) :: vars(2) ! The descriptions of the variables
  type(MOM_field) :: fields(2) ! The fields in the file
  type(MOM_infra_file) :: io ! The I/O handle of the file
  real, allocatable :: b(:,:,:) ! A copy of a field to write [m s-1]

  vars(1) = var_desc("u", "m s-1", "Zonal velocity", hor_grid='u', z_grid='L', t_grid='1')
  vars(2) = var_desc("v", "m s-1", "Meridional velocity", hor_grid='v', z_grid='L', t_grid='1')
  call remove_file(filename)
  call create_MOM_file(io, filename, vars, 2, fields, SINGLE_FILE, G=fx%G, GV=fx%GV)
  b = u ; call MOM_write_field(io, fields(1), fx%G%Domain, b)
  b = v ; call MOM_write_field(io, fields(2), fx%G%Domain, b)
  call io%close()
end subroutine write_uv_file

!> Thicknesses in units of mass per unit area are read from a file and rescaled, with the factor of 2 that the
!! parameters give, so that the mass per unit area of a layer is twice the value in the file.
subroutine test_mass_file(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(init_state) :: st ! The state
  type(ALE_CS), pointer :: ALE_CSp => NULL() ! No ALE
  real, allocatable :: a(:,:,:,:) ! The field to write [kg m-2]
  integer :: i, j, k

  call start_test(fx, "state_mass_file", [character(len=100) :: 'THICKNESS_CONFIG = "mass_file"', &
      'THICKNESS_FILE = "state_mass.nc"', 'THICKNESS_IC_VAR = "mass"', 'THICKNESS_IC_RESCALE = 2.0', &
      'TS_CONFIG = "linear"', 'T_TOP = 20.0', 'T_RANGE = 10.0', 'S_TOP = 35.0', 'S_RANGE = 2.0', &
      'VELOCITY_CONFIG = "zero"'])
  allocate(a(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke, 1))
  do k=1,fx%GV%ke ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    a(i,j,k,1) = 1000.0 * file_h(i, j, k, fx%G)
  enddo ; enddo ; enddo
  call write_grid_file(fx, "state_mass.nc", [character(len=8) :: "mass"], 'h', 'L', a)
  call run_init(fx, st, ALE_CSp)
  do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real(error, st%h(i,j,k) * fx%GV%H_to_kg_m2, 2.0 * 1000.0 * file_h(i, j, k, fx%G), &
                    thr=1.0e-9, rel=.true., more="the mass per unit area of a layer is rescaled")
  enddo ; enddo ; enddo
  call end_init(st)
  call test_fixture_end(fx)
end subroutine test_mass_file

!> The interface heights of the columns of the file, which are positive up [m].  The column with ic = 0 is
!! deeper than the topography (the bottom is at 1100 m), the column with ic = 1 is shallower than it (900 m), and
!! the other columns have the depth of the topography and an interior interface that moves with ic.
real function eta_file(ic, K)
  integer, intent(in) :: ic !< The index of the column along x, counted from 0
  integer, intent(in) :: K !< The index of the interface

  select case (ic)
    case (0) ; eta_file = -220.0*real(K-1)
    case (1) ; eta_file = -180.0*real(K-1)
    case default
      eta_file = -200.0*real(K-1)
      if (K == 3) eta_file = -400.0 + 20.0*real(ic)
  end select
end function eta_file

!> Write the interface heights of eta_file to a file
subroutine write_eta_file(fx, filename)
  type(test_fixture_type), intent(in) :: fx !< The test fixture
  character(len=*),        intent(in) :: filename !< The name of the file to write
  ! Local variables
  real, allocatable :: a(:,:,:,:) ! The interface heights to write [m]
  integer :: i, j, K

  allocate(a(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke+1, 1))
  do K=1,fx%GV%ke+1 ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    a(i,j,K,1) = eta_file(modulo(i - fx%G%isc, 4), K)
  enddo ; enddo ; enddo
  call write_grid_file(fx, filename, [character(len=8) :: "eta"], 'h', 'i', a)
end subroutine write_eta_file

!> Without the adjustment for the topography, the thicknesses are the differences between the interface heights of
!! the file, even for the columns where the bottom is not at the topography, which only gives a warning.
subroutine test_eta_file_consistent(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(init_state) :: st ! The state
  type(ALE_CS), pointer :: ALE_CSp => NULL() ! No ALE
  integer :: i, j, k

  call start_test(fx, "state_eta_file", [character(len=100) :: 'THICKNESS_CONFIG = "file"', &
      'THICKNESS_FILE = "state_eta.nc"', 'ADJUST_THICKNESS = False', 'TS_CONFIG = "linear"', 'T_TOP = 20.0', &
      'T_RANGE = 10.0', 'S_TOP = 35.0', 'S_RANGE = 2.0', 'VELOCITY_CONFIG = "zero"'])
  call write_eta_file(fx, "state_eta.nc")
  call run_init(fx, st, ALE_CSp)
  do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real(error, st%h(i,j,k) * fx%GV%H_to_m, &
                    eta_file(i - fx%G%isc, k) - eta_file(i - fx%G%isc, k+1), thr=1.0e-9, rel=.true., &
                    more="thicknesses are the differences of the interface heights")
  enddo ; enddo ; enddo
  call end_init(st)
  call test_fixture_end(fx)
end subroutine test_eta_file_consistent

!> With the adjustment, a column that is deeper than the topography (by more than the tolerance of 0.1 m) has its
!! bottom interface moved up to the topography, so that the bottom layer is 880 - 1000 = 120 m thick and the others
!! keep their 220 m, and a column that is shallower is dilated by 1000 / 900 so that every layer is 200 m thick.
!! The columns that fit the topography are unchanged.
subroutine test_eta_file_adjust(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(init_state) :: st ! The state
  type(ALE_CS), pointer :: ALE_CSp => NULL() ! No ALE
  integer :: i, j, k

  call start_test(fx, "state_eta_adjust", [character(len=100) :: 'THICKNESS_CONFIG = "file"', &
      'THICKNESS_FILE = "state_eta.nc"', 'ADJUST_THICKNESS = True', 'TS_CONFIG = "linear"', 'T_TOP = 20.0', &
      'T_RANGE = 10.0', 'S_TOP = 35.0', 'S_RANGE = 2.0', 'VELOCITY_CONFIG = "zero"'])
  call write_eta_file(fx, "state_eta.nc")
  call run_init(fx, st, ALE_CSp)
  do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    select case (i - fx%G%isc)
      case (0)
        call check_real(error, st%h(i,j,k) * fx%GV%H_to_m, merge(120.0, 220.0, k == 5), thr=1.0e-9, rel=.true., &
                        more="a column that is too deep is contracted at the bottom")
      case (1)
        call check_real(error, st%h(i,j,k) * fx%GV%H_to_m, 200.0, thr=1.0e-9, rel=.true., &
                        more="a column that is too shallow is dilated")
      case default
        call check_real(error, st%h(i,j,k) * fx%GV%H_to_m, &
                        eta_file(i - fx%G%isc, k) - eta_file(i - fx%G%isc, k+1), thr=1.0e-9, rel=.true., &
                        more="a column that fits the topography is unchanged")
    end select
  enddo ; enddo ; enddo
  call end_init(st)
  call test_fixture_end(fx)
end subroutine test_eta_file_adjust

!> The temperature and salinity profiles of a file are copied to every column.
subroutine test_ts_profile(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(init_state) :: st ! The state
  type(ALE_CS), pointer :: ALE_CSp => NULL() ! No ALE

  call start_test(fx, "state_ts_profile", [character(len=100) :: 'THICKNESS_CONFIG = "uniform"', &
      'TS_CONFIG = "TS_profile"', 'TS_FILE = "state_profile.nc"', 'VELOCITY_CONFIG = "zero"'])
  call write_profile_file(fx, "state_profile.nc", [character(len=8) :: "PTEMP", "SALT"], 'L', &
                          reshape([18., 16., 14., 12., 10., 34.5, 34.6, 34.7, 34.8, 34.9], [5, 2]))
  call run_init(fx, st, ALE_CSp)
  call check_ts_profile(error, fx, st, [18., 16., 14., 12., 10.], [34.5, 34.6, 34.7, 34.8, 34.9], &
                        "profiles of a file")
  call end_init(st)
  call test_fixture_end(fx)
end subroutine test_ts_profile

!> The ALE coordinate gives the thicknesses of the z* layers, which are 100, 150, 250, 300 and 200 m in a column
!! that is 1000 m deep.  Regridding that is accelerated at the initialization keeps a z* grid at those thicknesses.
subroutine test_ale_coord(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(init_state) :: st ! The state
  type(ALE_CS), pointer :: ALE_CSp => NULL() ! The ALE control structure

  call start_test(fx, "state_ale_coord", [character(len=100) :: ale_lines(1), ale_lines(2), ale_lines(3), &
      'THICKNESS_CONFIG = "coord"', &
      'TS_CONFIG = "linear"', 'T_TOP = 20.0', 'T_RANGE = 10.0', 'S_TOP = 35.0', 'S_RANGE = 2.0', &
      'VELOCITY_CONFIG = "zero"', 'REGRID_ACCELERATE_INIT = True', 'REGRID_ACCELERATE_ITERATIONS = 2', 'DT = 100.0', &
      'DEBUG = True'])
  call ALE_init(fx%PF, fx%G, fx%GV, fx%US, fx%G%max_depth, ALE_CSp)
  call run_init(fx, st, ALE_CSp)
  call check_h_profile(error, fx, st, dz_ale, "thicknesses of the z* coordinate")
  call check_ts_profile(error, fx, st, [19., 17., 15., 13., 11.], [34.8, 34.4, 34.0, 33.6, 33.2], &
                        "profile that is not changed by regridding z*")
  call end_init(st)
  call ALE_end(ALE_CSp)
  call test_fixture_end(fx)
end subroutine test_ale_coord

!> An initial surface height above the resting surface dilates the column, so that the total thickness is the depth
!! plus the height (1010 m for 10 m, with every layer 202 m), and a height below it removes the top of the column
!! (the top layer becomes 50 m thick at a height of -150 m, so that the total is 850 m).
subroutine test_depress_surface(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(init_state) :: st ! The state
  type(ALE_CS), pointer :: ALE_CSp => NULL() ! No ALE
  real, allocatable :: a(:,:,:,:) ! The surface height to write [m]
  integer :: i, j, k

  call start_test(fx, "state_depress", [character(len=100) :: 'THICKNESS_CONFIG = "uniform"', &
      'TS_CONFIG = "linear"', 'T_TOP = 20.0', 'T_RANGE = 10.0', 'S_TOP = 35.0', 'S_RANGE = 2.0', &
      'VELOCITY_CONFIG = "zero"', 'DEPRESS_INITIAL_SURFACE = True', 'SURFACE_HEIGHT_IC_FILE = "state_ssh.nc"', &
      'DEBUG = True'])
  allocate(a(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 1, 1), source=0.0)
  do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    if (modulo(i - fx%G%isc, 4) == 0) a(i,j,1,1) = 10.0
    if (modulo(i - fx%G%isc, 4) == 1) a(i,j,1,1) = -150.0
    ! A surface that is more than ten times the depth above the bottom, and one that is below the first layer
    if ((i - fx%G%isc == 2) .and. (j - fx%G%jsc == 1)) a(i,j,1,1) = 5.0e4
    if ((i - fx%G%isc == 2) .and. (j - fx%G%jsc == 2)) a(i,j,1,1) = -250.0
  enddo ; enddo
  call write_grid_file(fx, "state_ssh.nc", [character(len=8) :: "SSH"], 'h', '1', a)
  call run_init(fx, st, ALE_CSp)
  do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    if ((i - fx%G%isc == 2) .and. (j - fx%G%jsc == 1)) then
      call check_real(error, st%h(i,j,k) * fx%GV%H_to_m, 2000.0, thr=1.0e-9, rel=.true., &
                      more="the dilation of a column is limited to ten times its thickness")
      cycle
    endif
    if ((i - fx%G%isc == 2) .and. (j - fx%G%jsc == 2)) then
      if (k == 1) then
        call check_real(error, st%h(i,j,k) * fx%GV%H_to_m, 0.0, thr=1.0e-6, &
                        more="a layer that is above a lowered surface is vanished")
      else
        call check_real(error, st%h(i,j,k) * fx%GV%H_to_m, merge(150.0, 200.0, k == 2), thr=1.0e-9, rel=.true., &
                        more="the layer that holds a lowered surface loses its top")
      endif
      cycle
    endif
    select case (i - fx%G%isc)
      case (0) ; call check_real(error, st%h(i,j,k) * fx%GV%H_to_m, 202.0, thr=1.0e-9, rel=.true., &
                                 more="a column below a raised surface is dilated")
      case (1) ; call check_real(error, st%h(i,j,k) * fx%GV%H_to_m, merge(50.0, 200.0, k == 1), thr=1.0e-9, &
                                 rel=.true., more="a column below a lowered surface loses its top")
      case default ; call check_real(error, st%h(i,j,k) * fx%GV%H_to_m, 200.0, thr=1.0e-9, rel=.true., &
                                     more="a column at the resting surface is unchanged")
    end select
  enddo ; enddo ; enddo
  call end_init(st)
  call test_fixture_end(fx)
end subroutine test_depress_surface

!> The weight of the surface load of ice is held by the column that is removed from its top.  With the linear
!! profile, the densities of the top two layers are rho1 = 1000 - 0.2 * 19 + 0.8 * 34.8 and
!! rho2 = 1000 - 0.2 * 17 + 0.8 * 34.4 kg m-3.  A load that is g (200 rho1 + 50 rho2) removes the whole first
!! layer, except for the minimum thickness of 1 mm that is kept, and 50 m of the second layer, so that the water
!! that is left is 750 m thick: 1 mm in the top layer and 149.999 m in the second.  A column with no load is not
!! changed.
subroutine test_trim_for_ice(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(init_state) :: st ! The state
  type(ALE_CS), pointer :: ALE_CSp => NULL() ! No ALE

  call start_test(fx, "state_trim", [character(len=100) :: 'THICKNESS_CONFIG = "uniform"', &
      'TS_CONFIG = "linear"', 'T_TOP = 20.0', 'T_RANGE = 10.0', 'S_TOP = 35.0', 'S_RANGE = 2.0', &
      'VELOCITY_CONFIG = "zero"', 'TRIM_IC_FOR_P_SURF = True', 'SURFACE_PRESSURE_FILE = "state_p.nc"', &
      'SURFACE_PRESSURE_VAR = "p"'])
  call write_pressure_file(fx, "state_p.nc")
  call run_init(fx, st, ALE_CSp)
  call check_trimmed(error, fx, st, .false.)
  call end_init(st)
  call test_fixture_end(fx)
end subroutine test_trim_for_ice

!> If the mass of an ice shelf is that of 200 m of the top layer and 50 m of the second layer, the first guess of the
!! displacement, which uses the density of the top layer alone, is 4 kg m-2 off, and the iteration that moves the
!! top of the water by the residual finds the base of the shelf within the tolerance of 1 mm of the mass.  The top
!! layer then vanishes and the second layer is 150 m thick, to within the iterative error.
subroutine test_shelf_iterate(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(init_state) :: st ! The state
  type(ALE_CS), pointer :: ALE_CSp => NULL() ! No ALE
  real, allocatable :: frac(:,:), mass(:,:) ! The shelf fraction [nondim] and mass [R Z ~> kg m-2]
  real :: rho1, rho2 ! The densities of the top two layers [kg m-3]
  integer :: i, j, k

  call start_test(fx, "state_shelf_iter", [character(len=100) :: 'THICKNESS_CONFIG = "uniform"', &
      'TS_CONFIG = "linear"', 'T_TOP = 20.0', 'T_RANGE = 10.0', 'S_TOP = 35.0', 'S_RANGE = 2.0', &
      'VELOCITY_CONFIG = "zero"'])
  rho1 = 1000.0 - 0.2*19.0 + 0.8*34.8
  rho2 = 1000.0 - 0.2*17.0 + 0.8*34.4
  allocate(frac(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.0)
  allocate(mass(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.0)
  do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    if (modulo(i - fx%G%isc, 4) == 0) then
      frac(i,j) = 1.0
      mass(i,j) = (200.0*rho1 + 50.0*rho2) * (fx%US%kg_m3_to_R * fx%US%m_to_Z)
    endif
  enddo ; enddo
  call run_init(fx, st, ALE_CSp, frac_shelf_h=frac, mass_shelf=mass)
  do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    if (i == fx%G%isc) then
      if (k == 1) then
        call check_real(error, st%h(i,j,k) * fx%GV%H_to_m, 0.0, thr=1.0e-6, &
                        more="the top layer below a thick ice shelf vanishes")
      else
        call check_real(error, st%h(i,j,k) * fx%GV%H_to_m, merge(150.0, 200.0, k == 2), thr=1.0e-4, rel=.true., &
                        more="the second layer below an ice shelf is displaced to match its mass")
      endif
    else
      call check_real(error, st%h(i,j,k) * fx%GV%H_to_m, 200.0, thr=1.0e-9, rel=.true., &
                      more="the columns away from the ice shelf are unchanged")
    endif
  enddo ; enddo ; enddo
  call end_init(st)
  call test_fixture_end(fx)
end subroutine test_shelf_iterate

!> In mass units, the surface pressure of ice removes the mass that it divides by gravity from the top of the column,
!! layer by layer: the top layer is thinned to its minimum thickness and the rest of the mass is taken from the second
!! layer.  The columns without ice are unchanged.
subroutine test_trim_nonbous(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(init_state) :: st ! The state
  type(ALE_CS), pointer :: ALE_CSp => NULL() ! No ALE
  real :: mass_kg ! The mass per unit area of the ice [kg m-2]
  real :: dh2 ! The thickness that is removed from the second layer [m]
  real :: h0(5) ! The thicknesses of a column without ice [m]
  logical :: bous ! The saved Boussinesq flag
  logical :: semi ! The saved semi-Boussinesq flag
  integer :: i, j, k

  call start_test(fx, "state_trim_nb", [character(len=100) :: 'THICKNESS_CONFIG = "uniform"', &
      'TS_CONFIG = "linear"', 'T_TOP = 20.0', 'T_RANGE = 10.0', 'S_TOP = 35.0', 'S_RANGE = 2.0', &
      'VELOCITY_CONFIG = "zero"', 'TRIM_IC_FOR_P_SURF = True', 'SURFACE_PRESSURE_FILE = "state_p.nc"', &
      'SURFACE_PRESSURE_VAR = "p"'])
  call write_pressure_file(fx, "state_p.nc")
  bous = fx%GV%Boussinesq ; semi = fx%GV%semi_Boussinesq
  fx%GV%Boussinesq = .false. ; fx%GV%semi_Boussinesq = .false.
  call run_init(fx, st, ALE_CSp)
  fx%GV%Boussinesq = bous ; fx%GV%semi_Boussinesq = semi
  mass_kg = 200.0*(1000.0 - 0.2*19.0 + 0.8*34.8) + 50.0*(1000.0 - 0.2*17.0 + 0.8*34.4)
  do j=fx%G%jsc,fx%G%jec
    ! The thicknesses of the column without ice next to the one with it, which are not 200 m in units of mass
    do k=1,fx%GV%ke ; h0(k) = st%h(fx%G%isc+1,j,k) * fx%GV%H_to_m ; enddo
    ! The mass in thickness units, less the thickness that the first layer loses before it reaches its minimum of 1 mm
    dh2 = (mass_kg * (fx%US%kg_m3_to_R * fx%US%m_to_Z) * fx%GV%RZ_to_H * fx%GV%H_to_m) - (h0(1) - 0.001)
    do k=1,fx%GV%ke
      call check_real(error, st%h(fx%G%isc+2,j,k) * fx%GV%H_to_m, h0(k), thr=1.0e-9, rel=.true., &
                      more="the columns without ice are the same in mass units")
      select case (k)
        case (1) ; call check_real(error, st%h(fx%G%isc,j,k) * fx%GV%H_to_m, 0.001, thr=1.0e-9, rel=.true., &
                                   more="the top layer is thinned to its minimum below the ice, in mass units")
        case (2) ; call check_real(error, st%h(fx%G%isc,j,k) * fx%GV%H_to_m, h0(2) - dh2, thr=1.0e-9, rel=.true., &
                                   more="the rest of the mass of the ice is taken from the second layer")
        case default ; call check_real(error, st%h(fx%G%isc,j,k) * fx%GV%H_to_m, h0(k), thr=1.0e-9, rel=.true., &
                                       more="the layers below the ice are unchanged in mass units")
      end select
    enddo
  enddo
  call end_init(st)
  call test_fixture_end(fx)
end subroutine test_trim_nonbous

!> If the interfaces of a thickness configuration are deeper than the bottom of a column, the layers below the bottom
!! collapse to one Angstrom each and the top layer holds the whole column.  This is the case for a column that is
!! 50 m deep with the uniform, listed and parameter-based thickness configurations.  If the interface heights of a
!! file are not monotonic, with and without the adjustment to the topography, the layers whose top interface is not
!! above the one below it also collapse, so the thicknesses of the column of the file are 200, 200, 0, 0 and 600 m.
subroutine test_collapse(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(init_state) :: st ! The state
  type(ALE_CS), pointer :: ALE_CSp => NULL() ! No ALE
  character(len=40) :: cfg(3,3) ! The parameters of the thickness configurations
  character(len=20) :: names(6) ! The names of the cases
  real, allocatable :: a(:,:,:,:) ! The interface heights to write [m]
  real :: prof(6,1) ! The interface heights of the list [m]
  real :: prof_bad(6) ! The interface heights of a column of the file that is not monotonic [m]
  real :: h_bad(5) ! The thicknesses of the column that is not monotonic [m]
  real :: depth_old ! The original depth of the column that is made shallow [Z ~> m]
  real :: htot ! The total thickness of a column [m]
  integer :: i, j, k, n

  names = [character(len=20) :: "uniform", "list", "param", "file", "file adjusted", "unused"]
  cfg(:,:) = '! unused'
  cfg(1,1) = 'THICKNESS_CONFIG = "uniform"'
  cfg(2,:) = [character(len=40) :: 'THICKNESS_CONFIG = "list"', 'INTERFACE_IC_FILE = "state_collapse.nc"', &
                                    'INTERFACE_IC_VAR = "zi"']
  cfg(3,1:2) = [character(len=40) :: 'THICKNESS_CONFIG = "param"', &
                                    'THICKNESS_INIT_VALUES = 200., 200., 200., 200., 200.']
  prof(:,1) = [0.0, -200.0, -400.0, -600.0, -800.0, -1000.0]
  prof_bad(:) = [0.0, -200.0, -400.0, -500.0, -400.0, -1000.0]
  h_bad(:) = [200.0, 200.0, 0.0, 0.0, 600.0]
  do n=1,3
    call start_test(fx, "state_collapse", [character(len=100) :: cfg(n,1), cfg(n,2), cfg(n,3), &
        'TS_CONFIG = "linear"', 'T_TOP = 20.0', 'T_RANGE = 10.0', 'S_TOP = 35.0', 'S_RANGE = 2.0', &
        'VELOCITY_CONFIG = "zero"'])
    if (n == 2) call write_profile_file(fx, "state_collapse.nc", [character(len=8) :: "zi"], 'i', prof)
    depth_old = fx%G%bathyT(fx%G%isc,fx%G%jsc)
    fx%G%bathyT(fx%G%isc,fx%G%jsc) = 50.0 * fx%US%m_to_Z
    call run_init(fx, st, ALE_CSp)
    fx%G%bathyT(fx%G%isc,fx%G%jsc) = depth_old
    htot = 0.0
    do k=1,fx%GV%ke
      htot = htot + st%h(fx%G%isc,fx%G%jsc,k) * fx%GV%H_to_m
      if (k > 1) call check_real(error, st%h(fx%G%isc,fx%G%jsc,k) * fx%GV%H_to_m, 0.0, thr=1.0e-6, &
                                 more="the layers below the bottom collapse, "//trim(names(n)))
    enddo
    call check_real(error, htot, 50.0, thr=1.0e-9, rel=.true., more="the shallow column is filled, "//trim(names(n)))
    call check_real(error, st%h(fx%G%isc+1,fx%G%jsc,3) * fx%GV%H_to_m, 200.0, thr=1.0e-9, rel=.true., &
                    more="a deep column is as it is, "//trim(names(n)))
    call end_init(st)
    call test_fixture_end(fx)
  enddo
  call remove_file("state_collapse.nc")

  ! A list that starts with the first interface below the surface is shifted down to start at the surface
  call start_test(fx, "state_collapse_list", [character(len=100) :: 'THICKNESS_CONFIG = "list"', &
      'INTERFACE_IC_FILE = "state_collapse.nc"', 'INTERFACE_IC_VAR = "zi"', 'TS_CONFIG = "linear"', 'T_TOP = 20.0', &
      'T_RANGE = 10.0', 'S_TOP = 35.0', 'S_RANGE = 2.0', 'VELOCITY_CONFIG = "zero"'])
  prof(:,1) = [-200.0, -400.0, -600.0, -800.0, -1000.0, -1000.0]
  call write_profile_file(fx, "state_collapse.nc", [character(len=8) :: "zi"], 'i', prof)
  call run_init(fx, st, ALE_CSp)
  call check_h_profile(error, fx, st, [200., 200., 200., 200., 200.], "a list without the surface is shifted")
  call end_init(st)
  call test_fixture_end(fx)
  prof(:,1) = [0.0, -200.0, -400.0, -600.0, -800.0, -1000.0]

  do n=1,2
    call start_test(fx, "state_collapse_file", [character(len=100) :: 'THICKNESS_CONFIG = "file"', &
        'THICKNESS_FILE = "state_collapse.nc"', merge('ADJUST_THICKNESS = True ', 'ADJUST_THICKNESS = False', n == 2), &
        'TS_CONFIG = "linear"', 'T_TOP = 20.0', 'T_RANGE = 10.0', 'S_TOP = 35.0', 'S_RANGE = 2.0', &
        'VELOCITY_CONFIG = "zero"'])
    allocate(a(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke+1, 1))
    do k=1,fx%GV%ke+1 ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
      a(i,j,k,1) = prof(k,1)
      if (i - fx%G%isc == 2) a(i,j,k,1) = prof_bad(k)
      if ((i == fx%G%isc) .and. (j == fx%G%jsc)) a(i,j,k,1) = -500.0
    enddo ; enddo ; enddo
    call write_grid_file(fx, "state_collapse.nc", [character(len=8) :: "eta"], 'h', 'i', a)
    call run_init(fx, st, ALE_CSp)
    ! A column that has no height between its interfaces: the adjustment dilates it to fit the topography, and without
    ! the adjustment all its layers collapse.  The dilation divides by the sum of the collapsed layers, which is
    ! known to a few parts in 1e4 because it is the difference of two interface heights near 500 m.
    do k=1,fx%GV%ke
      call check_real(error, st%h(fx%G%isc,fx%G%jsc,k) * fx%GV%H_to_m, merge(100.0, 0.0, n == 2), &
                      thr=merge(1.0e-3, 1.0e-6, n == 2), rel=(n == 2), &
                      more="a column that is flat in the file, "//trim(names(3+n)))
    enddo
    do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec
      call check_real(error, st%h(fx%G%isc+2,j,k) * fx%GV%H_to_m, h_bad(k), thr=1.0e-6, &
                      more="layers that are inverted in the file collapse, "//trim(names(3+n)))
      call check_real(error, st%h(fx%G%isc+1,j,k) * fx%GV%H_to_m, 200.0, thr=1.0e-9, rel=.true., &
                      more="a column that is monotonic is as it is in the file, "//trim(names(3+n)))
    enddo ; enddo
    deallocate(a)
    call end_init(st)
    call test_fixture_end(fx)
  enddo
  call remove_file("state_collapse.nc")
end subroutine test_collapse

!> Write the surface pressure of ice to a file.  The column at the western edge of the domain has the load
!! that is g (200 rho1 + 50 rho2) [Pa] and the other columns have none.
subroutine write_pressure_file(fx, filename)
  type(test_fixture_type), intent(in) :: fx !< The test fixture
  character(len=*),        intent(in) :: filename !< The name of the file to write
  ! Local variables
  real, allocatable :: a(:,:,:,:) ! The pressure to write [Pa]
  real :: g_mks ! The gravitational acceleration [m s-2]
  real :: rho1, rho2 ! The densities of the top two layers [kg m-3]
  integer :: i, j

  g_mks = fx%GV%g_Earth * (fx%US%L_to_m**2 * (fx%US%m_to_Z * fx%US%s_to_T**2))
  rho1 = 1000.0 - 0.2*19.0 + 0.8*34.8
  rho2 = 1000.0 - 0.2*17.0 + 0.8*34.4
  allocate(a(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 1, 1), source=0.0)
  do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    if (modulo(i - fx%G%isc, 4) == 0) a(i,j,1,1) = g_mks * (200.0*rho1 + 50.0*rho2)
  enddo ; enddo
  call write_grid_file(fx, filename, [character(len=8) :: "p"], 'h', '1', a)
end subroutine write_pressure_file

!> Check the thicknesses of the columns that are trimmed for the load, and the temperatures that are kept, with a
!! looser tolerance for the thicknesses if the density within the layers is reconstructed
subroutine check_trimmed(error, fx, st, remapped)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  type(test_fixture_type), intent(in) :: fx !< The test fixture
  type(init_state),        intent(in) :: st !< The initialized state
  logical,                 intent(in) :: remapped !< If true, the temperatures of the top layers are remapped
  ! Local variables
  real :: expect(5) ! The expected thicknesses of the layers [m]
  integer :: i, j, k

  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    expect(:) = 200.0
    if (i == fx%G%isc) expect(:) = [0.001, 149.999, 200., 200., 200.]
    do k=1,5
      call check_real(error, st%h(i,j,k) * fx%GV%H_to_m, expect(k), thr=merge(1.0e-4, 1.0e-6, remapped), rel=.true., &
                      more="thicknesses of a column that is trimmed for a surface load")
    enddo
    do k=4,5
      call check_real(error, st%tv%T(i,j,k) * fx%US%C_to_degC, 19.0 - 2.0*real(k-1), thr=1.0e-9, rel=.true., &
                      more="temperatures of the layers below the trimmed part are unchanged")
    enddo
    if (.not.remapped .or. (i /= fx%G%isc)) then
      do k=1,3
        call check_real(error, st%tv%T(i,j,k) * fx%US%C_to_degC, 19.0 - 2.0*real(k-1), thr=1.0e-9, rel=.true., &
                        more="temperatures are unchanged where they are not remapped")
      enddo
    endif
  enddo ; enddo
end subroutine check_trimmed

!> Trimming with the edge values of the ALE reconstructions and with the temperature and salinity remapped
!! gives nearly the same thicknesses, to within 1e-4 of their values.  They differ only because the density that
!! holds the load varies linearly within the top layers, according to the reconstruction, rather than being uniform
!! in each layer, which moves the base of the removed column by a fraction of a millimetre.  This holds for the
!! older expressions of the remapping that precede 2019 and for the newer ones.
subroutine test_trim_for_ice_ale(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(init_state) :: st ! The state
  type(ALE_CS), pointer :: ALE_CSp => NULL() ! The ALE control structure
  character(len=40) :: date_line ! The line of parameter text for the vintage of the remapping
  integer :: n

  do n=1,2
    write(date_line, '("REMAPPING_ANSWER_DATE = ",I0)') merge(20180101, 20230701, n == 1)
    call start_test(fx, "state_trim_ale", [character(len=100) :: ale_lines(1), ale_lines(2), ale_lines(3), &
        'THICKNESS_CONFIG = "uniform"', &
        'TS_CONFIG = "linear"', 'T_TOP = 20.0', 'T_RANGE = 10.0', 'S_TOP = 35.0', 'S_RANGE = 2.0', &
        'VELOCITY_CONFIG = "zero"', 'TRIM_IC_FOR_P_SURF = True', 'SURFACE_PRESSURE_FILE = "state_p.nc"', &
        'SURFACE_PRESSURE_VAR = "p"', 'TRIMMING_USES_REMAPPING = True', date_line])
    call write_pressure_file(fx, "state_p.nc")
    call ALE_init(fx%PF, fx%G, fx%GV, fx%US, fx%G%max_depth, ALE_CSp)
    call run_init(fx, st, ALE_CSp)
    call check_trimmed(error, fx, st, .true.)
    call end_init(st)
    call ALE_end(ALE_CSp)
    call test_fixture_end(fx)
  enddo
end subroutine test_trim_for_ice_ale

!> An ice shelf with the mass per unit area of the top 100 m of water (100 rho1) displaces the top layer of 200 m
!! down to 100 m below the surface of the resting ocean, so that the thicknesses are 100, 200, 200, 200 and 200 m,
!! and a column with no shelf is unchanged.
subroutine test_shelf_displacement(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(init_state) :: st ! The state
  type(ALE_CS), pointer :: ALE_CSp => NULL() ! No ALE
  real, allocatable :: frac(:,:), mass(:,:) ! The shelf fraction [nondim] and mass [R Z ~> kg m-2]
  real :: rho1 ! The density of the top layer [kg m-3]
  integer :: i, j, k

  call start_test(fx, "state_shelf", [character(len=100) :: 'THICKNESS_CONFIG = "uniform"', &
      'TS_CONFIG = "linear"', 'T_TOP = 20.0', 'T_RANGE = 10.0', 'S_TOP = 35.0', 'S_RANGE = 2.0', &
      'VELOCITY_CONFIG = "zero"'])
  rho1 = 1000.0 - 0.2*19.0 + 0.8*34.8
  allocate(frac(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.0)
  allocate(mass(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.0)
  do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    if (modulo(i - fx%G%isc, 4) == 0) then
      frac(i,j) = 1.0
      mass(i,j) = (100.0 * rho1) * (fx%US%kg_m3_to_R * fx%US%m_to_Z)
    endif
  enddo ; enddo
  call run_init(fx, st, ALE_CSp, frac_shelf_h=frac, mass_shelf=mass)
  do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real(error, st%h(i,j,k) * fx%GV%H_to_m, merge(100.0, 200.0, (k == 1) .and. (i == fx%G%isc)), &
                    thr=1.0e-4, rel=.true., more="the top of a column below an ice shelf is displaced")
  enddo ; enddo ; enddo
  call end_init(st)
  call test_fixture_end(fx)
end subroutine test_shelf_displacement

!> The circular velocity comes from a streamfunction at the corners of the cells, so that the flow has no divergence
!! in any cell: the net flux of mass through the sides of a cell is zero.  At the corner of the cell in the middle of
!! the domain, x = 0, the nondimensional distances from the center of the domain of the corners of the first row are
!! r = 1 and 1/3 and the streamfunction is A (1 - cos(pi r)) / 2 with A = U L / pi for the amplitude U = 0.5 m s-1
!! and the length of the domain L = 400 km, which gives psi = A and A / 4.  The velocity across the first row of
!! cells there is then (A / 4 - A) / dy = -(3/4) (4 U / pi) = -3 U / pi.  The divergence is only checked in the
!! middle row of cells, because the grid metric dx_Cv of the fixture is zero on the closed walls in y, where the
!! circular velocity is then not finite.
subroutine test_circular_velocity(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(init_state) :: st ! The state
  type(ALE_CS), pointer :: ALE_CSp => NULL() ! No ALE
  real, parameter :: pi = 3.14159265358979323846 !< The ratio of the circumference of a circle to its diameter [nondim]
  real :: div ! The net flux out of a cell [m3 s-1] per layer thickness
  integer :: i, j, k

  call start_test(fx, "state_circular", [character(len=100) :: 'THICKNESS_CONFIG = "uniform"', &
      'TS_CONFIG = "linear"', 'T_TOP = 20.0', 'T_RANGE = 10.0', 'S_TOP = 35.0', 'S_RANGE = 2.0', &
      'VELOCITY_CONFIG = "circular"', 'CIRCULAR_MAX_U = 0.5'])
  call run_init(fx, st, ALE_CSp)
  associate(G => fx%G)
    k = 1
    j = G%jsc + 1  ! The only row of cells that is not next to a wall, where the metric dx_Cv of the fixture is zero
    do i=G%isc,G%iec
      div = (st%u(i,j,k) * G%dy_Cu(i,j) - st%u(i-1,j,k) * G%dy_Cu(i-1,j) &
           + st%v(i,j,k) * G%dx_Cv(i,j) - st%v(i,j-1,k) * G%dx_Cv(i,j-1)) * (fx%US%L_T_to_m_s * fx%US%L_to_m)
      call check_real(error, div, 0.0, thr=1.0e-6, more="the circular flow has no divergence")
    enddo
    call check_real(error, st%u(G%isc+1, G%jsc, 1) * fx%US%L_T_to_m_s, -3.0 * 0.5 / pi, thr=1.0e-9, rel=.true., &
                    more="the velocity across the first row of cells at the center of the domain")
  end associate
  call end_init(st)
  call test_fixture_end(fx)
end subroutine test_circular_velocity

!> Write a file of temperature and salinity on levels that are 100 m thick, with the centers at 50 m, 150 m,
!! and so on.  The temperature is T = 20 - 0.01 z degC and the salinity is S = 30 + 0.005 z ppt, with z the depth of
!! the center of the level, in m, so that the density of the linear equation of state is 1020 + 0.006 z kg m-3.
subroutine write_z_file(fx, filename, on_grid, n_valid, warm)
  type(test_fixture_type), intent(in) :: fx !< The test fixture
  character(len=*),        intent(in) :: filename !< The name of the file to write
  logical,                 intent(in) :: on_grid !< If true, the horizontal grid is that of the model
  integer, optional,       intent(in) :: n_valid !< The number of levels from the top that have data, which are
                                                  !! all of them by default
  integer, optional,       intent(in) :: warm(:) !< Levels where the temperature is raised by 10 degC, which
                                                  !! lowers the density below that of the level above
  ! Local variables
  real :: lon(6), lat(9) ! The longitudes and latitudes of the data [degrees_E] and [degrees_N]
  real :: z(10) ! The depths of the levels [m]
  real, allocatable :: data(:,:,:,:) ! The data in the file [degC] and [ppt]
  integer :: i, j, k

  z = [(100.0*real(k) - 50.0, k=1,10)]
  if (on_grid) then
    lon(1:4) = [5., 15., 25., 35.] ; lat(1:3) = [15., 25., 35.]
    allocate(data(4, 3, 10, 2))
    do k=1,10 ; do j=1,3 ; do i=1,4
      data(i,j,k,1) = 20.0 - 0.01*z(k) ; data(i,j,k,2) = 30.0 + 0.005*z(k)
    enddo ; enddo ; enddo
    call write_lonlatz_file(filename, lon(1:4), lat(1:3), z, [character(len=8) :: "temp", "salt"], data, missing)
  else
    lon = [(10.0*real(i-1) - 2.0, i=1,6)]
    lat = [(10.0*real(j-1) - 2.0, j=1,9)]
    allocate(data(6, 9, 10, 2))
    do k=1,10 ; do j=1,9 ; do i=1,6
      data(i,j,k,1) = 20.0 - 0.01*z(k) ; data(i,j,k,2) = 30.0 + 0.005*z(k)
    enddo ; enddo ; enddo
    if (present(n_valid)) data(:,:,n_valid+1:10,:) = missing
    if (present(warm)) then ; do k=1,size(warm) ; data(:,:,warm(k),1) = data(:,:,warm(k),1) + 10.0 ; enddo ; endif
    call write_lonlatz_file(filename, lon, lat, z, [character(len=8) :: "temp", "salt"], data, missing)
  endif
end subroutine write_z_file

!> Check that the layers of the model are 200 m thick and that T and S are the averages of the two levels of
!! the file that fill each layer, which are those of a profile that is linear in depth at the center of the layer:
!! T = 20 - 0.01 (200 k - 100) degC and S = 30 + 0.005 (200 k - 100) ppt.
subroutine check_z_state(error, fx, st, more)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  type(test_fixture_type), intent(in) :: fx !< The test fixture
  type(init_state),        intent(in) :: st !< The initialized state
  character(len=*),        intent(in) :: more !< A label for the check
  ! Local variables
  integer :: k

  call check_h_profile(error, fx, st, [200., 200., 200., 200., 200.], "thicknesses, "//more)
  call check_ts_profile(error, fx, st, [(20.0 - 0.01*(200.0*real(k) - 100.0), k=1,5)], &
                        [(30.0 + 0.005*(200.0*real(k) - 100.0), k=1,5)], more)
end subroutine check_z_state

!> If the levels of the file below 700 m have no data, the general remapping gives each missing level the value of the
!! last one that has data, so that T = 20 - 0.01 (650) = 13.5 degC and S = 30 + 0.005 (650) = 33.25 ppt are the values
!! of both of the layers below 600 m, and the layers above are the same as for a complete file.
subroutine test_zfile_missing(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(init_state) :: st ! The state
  type(ALE_CS), pointer :: ALE_CSp => NULL() ! No ALE

  call start_test(fx, "state_zfile_miss", [character(len=100) :: zale_lines(1), zale_lines(2), zale_lines(3), &
      'INIT_LAYERS_FROM_Z_FILE = True', 'TEMP_SALT_Z_INIT_FILE = "state_z.nc"', 'Z_INIT_FILE_PTEMP_VAR = "temp"', &
      'Z_INIT_FILE_SALT_VAR = "salt"', 'Z_INIT_ALE_REMAPPING = True', 'Z_INIT_REMAP_GENERAL = True', &
      'Z_INIT_REMAPPING_SCHEME = "PCM"', 'VELOCITY_CONFIG = "zero"'])
  call write_z_file(fx, "state_z.nc", .false., n_valid=7)
  call run_init(fx, st, ALE_CSp)
  call check_h_profile(error, fx, st, [200., 200., 200., 200., 200.], "thicknesses with missing levels")
  call check_ts_profile(error, fx, st, [19.0, 17.0, 15.0, 13.5, 13.5], [30.5, 31.5, 32.5, 33.25, 33.25], &
                        "the missing levels take the value of the last level that has data")
  call end_init(st)
  call test_fixture_end(fx)
end subroutine test_zfile_missing

!> The temperature and salinity of a file in depth space are remapped to a z* grid with layers of 200 m
subroutine test_zfile_ale(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(init_state) :: st ! The state
  type(ALE_CS), pointer :: ALE_CSp => NULL() ! No ALE

  call start_test(fx, "state_zfile_ale", [character(len=100) :: zale_lines(1), zale_lines(2), zale_lines(3), &
      'INIT_LAYERS_FROM_Z_FILE = True', 'TEMP_SALT_Z_INIT_FILE = "state_z.nc"', 'Z_INIT_FILE_PTEMP_VAR = "temp"', &
      'Z_INIT_FILE_SALT_VAR = "salt"', 'Z_INIT_ALE_REMAPPING = True', 'Z_INIT_REMAPPING_SCHEME = "PLM"', &
      'VELOCITY_CONFIG = "zero"'])
  call write_z_file(fx, "state_z.nc", .false.)
  call run_init(fx, st, ALE_CSp)
  call check_z_state(error, fx, st, "remapped from a depth-space file")
  call end_init(st)
  call test_fixture_end(fx)
end subroutine test_zfile_ale

!> The same remapping with the general algorithm, which builds the new grid from the thicknesses of the file
subroutine test_zfile_general(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(init_state) :: st ! The state
  type(ALE_CS), pointer :: ALE_CSp => NULL() ! No ALE

  call start_test(fx, "state_zfile_general", [character(len=100) :: zale_lines(1), zale_lines(2), zale_lines(3), &
      'INIT_LAYERS_FROM_Z_FILE = True', 'TEMP_SALT_Z_INIT_FILE = "state_z.nc"', 'Z_INIT_FILE_PTEMP_VAR = "temp"', &
      'Z_INIT_FILE_SALT_VAR = "salt"', 'Z_INIT_ALE_REMAPPING = True', 'Z_INIT_REMAP_GENERAL = True', &
      'Z_INIT_REMAPPING_SCHEME = "PCM"', 'VELOCITY_CONFIG = "zero"'])
  call write_z_file(fx, "state_z.nc", .false.)
  call run_init(fx, st, ALE_CSp)
  call check_z_state(error, fx, st, "remapped by the general algorithm")
  call end_init(st)
  call test_fixture_end(fx)
end subroutine test_zfile_general

!> The layers of target density are found with the adjustment of the thickness to the topography and the horizontal
!! homogenization, which leave the data of this file as they are because it is uniform and fits the topography, and
!! also from a column that has data at the top level only, which puts all the interfaces of the layers at the bottom
!! so that the top layer fills the column, and from a column where the temperature is raised at three levels so that
!! the density of the file is not monotonic.  In every case the layers fill the column and have the target density.
subroutine test_zfile_iso_more(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(init_state) :: st ! The state
  type(ALE_CS), pointer :: ALE_CSp => NULL() ! No ALE
  real :: Rlay_save(5) ! The layer densities of the vertical grid that the test replaces [R ~> kg m-3]
  real :: rho ! The density of a layer [R ~> kg m-3]
  real :: htot ! The total thickness of a column [m]
  character(len=40) :: extra(2) ! Parameters of a case
  character(len=20) :: names(3) ! The names of the cases
  integer :: i, j, k, n

  names = [character(len=20) :: "adjusted and homogenized", "one level", "unstable"]
  do n=1,3
    extra(:) = '! unused'
    if (n == 1) extra(:) = [character(len=40) :: 'ADJUST_THICKNESS = True', 'Z_INIT_HOMOGENIZE = True']
    call start_test(fx, "state_zfile_iso2", [character(len=100) :: &
        'INIT_LAYERS_FROM_Z_FILE = True', 'TEMP_SALT_Z_INIT_FILE = "state_z.nc"', 'Z_INIT_FILE_PTEMP_VAR = "temp"', &
        'Z_INIT_FILE_SALT_VAR = "salt"', 'FIT_TO_TARGET_DENSITY_IC = True', 'VELOCITY_CONFIG = "zero"', extra(1), &
        extra(2)])
    select case (n)
      case (1) ; call write_z_file(fx, "state_z.nc", .false.)
      case (2) ; call write_z_file(fx, "state_z.nc", .false., n_valid=1)
      case (3) ; call write_z_file(fx, "state_z.nc", .false., warm=[2, 5, 6])
    end select
    Rlay_save(:) = fx%GV%Rlay(:)
    do k=1,5 ; fx%GV%Rlay(k) = fx%US%kg_m3_to_R * (1020.6 + 1.2*real(k-1)) ; enddo
    call run_init(fx, st, ALE_CSp)
    fx%GV%Rlay(:) = Rlay_save(:)
    if (n == 1) call check_h_profile(error, fx, st, [200., 200., 200., 200., 200.], "layers of target density")
    if (n == 2) then
      do k=1,5
        call check_real(error, st%h(fx%G%isc,fx%G%jsc,k) * fx%GV%H_to_m, merge(1000.0, 0.0, k == 1), thr=1.0e-6, &
                        more="one layer fills a column that has data at the top level only")
      enddo
    endif
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      htot = 0.0
      do k=1,5
        htot = htot + st%h(i,j,k) * fx%GV%H_to_m
        call calculate_density(st%tv%T(i,j,k), st%tv%S(i,j,k), 0.0, rho, st%EOS)
        call check_real(error, rho * fx%US%R_to_kg_m3, 1020.6 + 1.2*real(k-1), thr=1.0e-9, rel=.true., &
                        more="the density of a layer is its target, "//trim(names(n)))
        call check(error, st%h(i,j,k) >= 0.0, .true., more="no negative thickness, "//trim(names(n)))
      enddo
      call check_real(error, htot, 1000.0, thr=1.0e-9, rel=.true., more="the layers fill the column, "//trim(names(n)))
      if (n == 1) then
        do k=1,5
          call check_real(error, st%tv%S(i,j,k) * fx%US%S_to_ppt, 30.0 + 0.005*(200.0*real(k) - 100.0), thr=1.0e-9, &
                          rel=.true., more="the salinity of a layer is the mean of the file, "//trim(names(n)))
        enddo
      endif
    enddo ; enddo
    call end_init(st)
    call test_fixture_end(fx)
  enddo
end subroutine test_zfile_iso_more

!> The layers are found from the target densities of the layers.  With densities of 1020 + 0.006 z in the file, and
!! the target densities of the layers, 1020.6 + 1.2 (k - 1), the interfaces are at the depths where the density
!! has the values that are half way between the target densities, 1021.2 + 1.2 (k - 1), which are z = 200, 400, 600
!! and 800 m, and the top and the bottom of the column, so that the layers are 200 m thick.  Then the temperature
!! is adjusted so that the density of every layer is its target, with the salinity of the file.
subroutine test_zfile_isopycnal(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(init_state) :: st ! The state
  type(ALE_CS), pointer :: ALE_CSp => NULL() ! No ALE
  real :: Rlay_save(5) ! The layer densities of the vertical grid that the test replaces [R ~> kg m-3]
  real :: rho ! The density of a layer [R ~> kg m-3]
  integer :: i, j, k

  call start_test(fx, "state_zfile_iso", [character(len=100) :: &
      'INIT_LAYERS_FROM_Z_FILE = True', 'TEMP_SALT_Z_INIT_FILE = "state_z.nc"', 'Z_INIT_FILE_PTEMP_VAR = "temp"', &
      'Z_INIT_FILE_SALT_VAR = "salt"', 'FIT_TO_TARGET_DENSITY_IC = True', 'VELOCITY_CONFIG = "zero"'])
  call write_z_file(fx, "state_z.nc", .false.)
  Rlay_save(:) = fx%GV%Rlay(:)
  do k=1,5 ; fx%GV%Rlay(k) = fx%US%kg_m3_to_R * (1020.6 + 1.2*real(k-1)) ; enddo
  call run_init(fx, st, ALE_CSp)
  call check_h_profile(error, fx, st, [200., 200., 200., 200., 200.], "layers of target density")
  do k=1,5 ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call calculate_density(st%tv%T(i,j,k), st%tv%S(i,j,k), 0.0, rho, st%EOS)
    call check_real(error, rho * fx%US%R_to_kg_m3, 1020.6 + 1.2*real(k-1), thr=1.0e-9, rel=.true., &
                    more="the density of a layer is its target")
    call check_real(error, st%tv%S(i,j,k) * fx%US%S_to_ppt, 30.0 + 0.005*(200.0*real(k) - 100.0), thr=1.0e-9, &
                    rel=.true., more="the salinity of a layer is the mean of the file")
  enddo ; enddo ; enddo
  fx%GV%Rlay(:) = Rlay_save(:)
  call end_init(st)
  call test_fixture_end(fx)
end subroutine test_zfile_isopycnal

!> A file on the horizontal grid of the model, which is read as it is, and remapped to the z* grid
subroutine test_zfile_ongrid(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(init_state) :: st ! The state
  type(ALE_CS), pointer :: ALE_CSp => NULL() ! No ALE

  call start_test(fx, "state_zfile_ongrid", [character(len=100) :: zale_lines(1), zale_lines(2), zale_lines(3), &
      'INIT_LAYERS_FROM_Z_FILE = True', 'TEMP_SALT_Z_INIT_FILE = "state_zg.nc"', 'Z_INIT_FILE_PTEMP_VAR = "temp"', &
      'Z_INIT_FILE_SALT_VAR = "salt"', 'Z_INIT_ALE_REMAPPING = True', 'TEMP_SALT_INIT_VERTICAL_REMAP_ONLY = True', &
      'VELOCITY_CONFIG = "zero"'])
  call write_z_file(fx, "state_zg.nc", .true.)
  call run_init(fx, st, ALE_CSp)
  call check_z_state(error, fx, st, "from a file on the model grid")
  call end_init(st)
  call test_fixture_end(fx)
end subroutine test_zfile_ongrid

!> Write the damping rate of the sponges, 1e-5 s-1 in the second column from the west and zero elsewhere, and the
!! state to which the sponges damp: interface heights (positive up, 200 m apart), temperature, and salinity.
subroutine write_sponge_files(fx, damp_file, state_file)
  type(test_fixture_type), intent(in) :: fx !< The test fixture
  character(len=*),        intent(in) :: damp_file !< The name of the file of damping rates
  character(len=*),        intent(in) :: state_file !< The name of the file of the state to damp toward
  ! Local variables
  real, allocatable :: a(:,:,:,:) ! The fields to write [various]
  integer :: i, j, k

  associate(G => fx%G, GV => fx%GV)
    allocate(a(G%isd:G%ied, G%jsd:G%jed, GV%ke+1, 3), source=0.0)
    do j=G%jsd,G%jed ; do i=G%isd,G%ied
      if (modulo(i - G%isc, 4) == 1) a(i,j,1,1) = 1.0e-5
    enddo ; enddo
    call write_grid_file(fx, damp_file, [character(len=8) :: "Idamp"], 'h', '1', a(:,:,:,1:1))
    do k=1,GV%ke+1 ; do j=G%jsd,G%jed ; do i=G%isd,G%ied
      a(i,j,k,1) = -200.0*real(k-1)
    enddo ; enddo ; enddo
    do k=1,GV%ke ; do j=G%jsd,G%jed ; do i=G%isd,G%ied
      a(i,j,k,2) = file_ts(i, j, k, G, 5.0) ; a(i,j,k,3) = file_ts(i, j, k, G, 30.0)
    enddo ; enddo ; enddo
    call write_grid_file(fx, state_file, [character(len=8) :: "ETA", "PTEMP", "SALT"], 'h', "iLL", a)
  end associate
end subroutine write_sponge_files

!> The layered sponge applies in the columns where the damping rate is positive, which are those of the second
!! column from the west, with the interface heights and the temperature and salinity of the file as its targets.
subroutine test_sponge_layered(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(init_state) :: st ! The state
  type(ALE_CS), pointer :: ALE_CSp => NULL() ! No ALE
  type(sponge_CS), pointer :: sponge_CSp => NULL() ! The layered sponge
  real :: depth_old ! The original depth of the column that is made shallow [Z ~> m]
  integer :: c, k, nkml_old

  call start_test(fx, "state_sponge", [character(len=100) :: 'THICKNESS_CONFIG = "uniform"', &
      'TS_CONFIG = "linear"', 'T_TOP = 20.0', 'T_RANGE = 10.0', 'S_TOP = 35.0', 'S_RANGE = 2.0', &
      'VELOCITY_CONFIG = "zero"', 'SPONGE = True', 'SPONGE_CONFIG = "file"', &
      'SPONGE_DAMPING_FILE = "state_damp.nc"', 'SPONGE_STATE_FILE = "state_sponge.nc"'])
  call write_sponge_files(fx, "state_damp.nc", "state_sponge.nc")
  ! The topography of one column is shallower than the interfaces of the file, so that its lowest layers collapse
  depth_old = fx%G%bathyT(fx%G%isc+1,fx%G%jsc)
  fx%G%bathyT(fx%G%isc+1,fx%G%jsc) = 100.0 * fx%US%m_to_Z
  nkml_old = fx%GV%nkml ; fx%GV%nkml = 1 ! A mixed layer needs the target density of the layer that it is in
  call run_init(fx, st, ALE_CSp, sponge_CSp=sponge_CSp)
  fx%GV%nkml = nkml_old
  fx%G%bathyT(fx%G%isc+1,fx%G%jsc) = depth_old
  call check(error, associated(sponge_CSp), more="the sponge is set up")
  if (associated(sponge_CSp)) then
    call check(error, sponge_CSp%num_col, 3, more="the sponge has one column for each row of the second column")
    call check(error, sponge_CSp%fldno, 2, more="temperature and salinity are damped")
    do c=1,min(sponge_CSp%num_col, 3)
      call check(error, sponge_CSp%col_i(c), fx%G%isc + 1, more="the sponge is in the second column")
      call check_real(error, sponge_CSp%Iresttime_col(c) * fx%US%s_to_T, 1.0e-5, thr=1.0e-12, rel=.true., &
                      more="the damping rate is converted from the file")
      call check_real(error, sponge_CSp%Rcv_ml_ref(c) * fx%US%R_to_kg_m3, 1000.0 - &
                      0.2*file_ts(sponge_CSp%col_i(c), sponge_CSp%col_j(c), 1, fx%G, 5.0) + &
                      0.8*file_ts(sponge_CSp%col_i(c), sponge_CSp%col_j(c), 1, fx%G, 30.0), thr=1.0e-9, rel=.true., &
                      more="the target density of the mixed layer is that of the top layer of the file")
      do k=1,6
        call check_real(error, sponge_CSp%Ref_eta(k,c) * fx%US%Z_to_m, &
                        merge(max(-200.0*real(k-1), -100.0), -200.0*real(k-1), sponge_CSp%col_j(c) == fx%G%jsc), &
                        thr=1.0e-6, more="the target interface heights are those of the file and the topography")
      enddo
      do k=1,5
        call check_real(error, sponge_CSp%Ref_val(1)%p(k,c) * fx%US%C_to_degC, &
                        file_ts(sponge_CSp%col_i(c), sponge_CSp%col_j(c), k, fx%G, 5.0), thr=1.0e-9, rel=.true., &
                        more="the target temperature is that of the file")
        call check_real(error, sponge_CSp%Ref_val(2)%p(k,c) * fx%US%S_to_ppt, &
                        file_ts(sponge_CSp%col_i(c), sponge_CSp%col_j(c), k, fx%G, 30.0), thr=1.0e-9, rel=.true., &
                        more="the target salinity is that of the file")
      enddo
    enddo
  endif
  call end_init(st)
  call test_fixture_end(fx)
end subroutine test_sponge_layered

!> Write the temperature, salinity and velocity targets of a time-interpolated sponge on the model grid to a netCDF
!! file with levels 200 m apart that are centered in the layers of the model, and one record of time.  With the
!! indices i and j of the computational domain and the level k, a = k + 0.1 (i - 1) + 0.2 (j - 1) is the base of
!! the fields: PTEMP = 10 + a, SALT = 30 + a, UVEL = 2 a, VVEL = -a.
subroutine write_ts_sponge_file(fx, filename)
  type(test_fixture_type), intent(in) :: fx       !< The test fixture
  character(len=*),        intent(in) :: filename !< The name of the file
  ! Local variables
  character(len=5), parameter :: name(4) = ["PTEMP", "SALT ", "UVEL ", "VVEL "] ! The names of the fields
  real :: offset(4) ! The offsets of the fields [various]
  real :: factor(4) ! The factors of the fields [various]
  real, allocatable :: a(:,:,:,:) ! The field to write [various]
  integer :: ncid, dim_x, dim_y, dim_z, dim_t, var_x, var_y, var_z, var_t, var_f(4) ! NetCDF identifiers
  integer :: i, j, k, n, ni, nj

  offset = [10.0, 30.0, 0.0, 0.0] ; factor = [1.0, 1.0, 2.0, -1.0]
  ni = fx%G%iec - fx%G%isc + 1 ; nj = fx%G%jec - fx%G%jsc + 1
  call remove_file(filename)
  call nc_check(nf90_create(filename, NF90_CLOBBER, ncid))
  call nc_check(nf90_def_dim(ncid, "lon", ni, dim_x)) ; call nc_check(nf90_def_dim(ncid, "lat", nj, dim_y))
  call nc_check(nf90_def_dim(ncid, "z", 5, dim_z)) ; call nc_check(nf90_def_dim(ncid, "Time", NF90_UNLIMITED, dim_t))
  call nc_check(nf90_def_var(ncid, "lon", NF90_DOUBLE, [dim_x], var_x))
  call nc_check(nf90_put_att(ncid, var_x, "cartesian_axis", "X"))
  call nc_check(nf90_put_att(ncid, var_x, "units", "degrees_E"))
  call nc_check(nf90_def_var(ncid, "lat", NF90_DOUBLE, [dim_y], var_y))
  call nc_check(nf90_put_att(ncid, var_y, "cartesian_axis", "Y"))
  call nc_check(nf90_put_att(ncid, var_y, "units", "degrees_N"))
  call nc_check(nf90_def_var(ncid, "z", NF90_DOUBLE, [dim_z], var_z))
  call nc_check(nf90_put_att(ncid, var_z, "cartesian_axis", "Z"))
  call nc_check(nf90_put_att(ncid, var_z, "units", "m"))
  call nc_check(nf90_put_att(ncid, var_z, "positive", "down"))
  call nc_check(nf90_def_var(ncid, "Time", NF90_DOUBLE, [dim_t], var_t))
  call nc_check(nf90_put_att(ncid, var_t, "cartesian_axis", "T"))
  call nc_check(nf90_put_att(ncid, var_t, "units", "days since 2001-01-01 00:00:00"))
  call nc_check(nf90_put_att(ncid, var_t, "calendar", "gregorian"))
  do n=1,4
    call nc_check(nf90_def_var(ncid, trim(name(n)), NF90_DOUBLE, [dim_x, dim_y, dim_z, dim_t], var_f(n)))
    call nc_check(nf90_put_att(ncid, var_f(n), "units", "m s-1"))
    call nc_check(nf90_put_att(ncid, var_f(n), "missing_value", -1.0e20))
  enddo
  call nc_check(nf90_enddef(ncid))
  call nc_check(nf90_put_var(ncid, var_x, 90.0 + [(real(i), i=1,ni)]))
  call nc_check(nf90_put_var(ncid, var_y, 10.0 + [(real(j), j=1,nj)]))
  call nc_check(nf90_put_var(ncid, var_z, [100.0, 300.0, 500.0, 700.0, 900.0]))
  call nc_check(nf90_put_var(ncid, var_t, [0.0]))
  allocate(a(ni, nj, 5, 1), source=0.0)
  do n=1,4
    do k=1,5 ; do j=1,nj ; do i=1,ni
      a(i,j,k,1) = offset(n) + factor(n) * (real(k) + 0.1*real(i - 1) + 0.2*real(j - 1))
    enddo ; enddo ; enddo
    call nc_check(nf90_put_var(ncid, var_f(n), a))
  enddo
  call nc_check(nf90_close(ncid))
end subroutine write_ts_sponge_file

!> The ALE sponge is set up without a sponge grid, so that its targets are read and interpolated in space and time
!! when it is applied, if INTERPOLATE_SPONGE_TIME_SPACE is true, with or without velocities, and with damping
!! rates for velocities that come from a separate file.  Without time interpolation and without velocities, the
!! sponge has no velocity points.  After a time step of 1e5 s with a damping rate of 1e-5 s-1 in the damped
!! column, which makes the product of the rate and the step 1, a field x relaxes to (x + target) / 2 in that column
!! and stays as it was elsewhere.  The velocity damping from the file is 4e-5 s-1 at the two u points that
!! flank the damped column, and 6e-5 s-1 at the v points between the first two rows.
subroutine test_sponge_time_space(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(init_state) :: st ! The state
  type(ALE_CS), pointer :: ALE_CSp => NULL() ! No ALE
  type(ALE_sponge_CS), pointer :: ALE_sponge_CSp => NULL() ! The ALE sponge
  real, allocatable :: T0(:,:,:), S0(:,:,:) ! The initial temperature [C ~> degC] and salinity [S ~> ppt]
  real, allocatable :: au(:,:,:), av(:,:,:) ! The damping rates of the velocities to write [s-1]
  real :: dt ! The time step [T ~> s]
  real :: damp ! The product of the damping rate and the time step [nondim]
  real :: a_k ! The base of the target fields, which are given in the file [various]
  real :: expect ! An expected value [various]
  character(len=60) :: sp_state, sp_interp, sp_uv, sp_uv_file, sp_uv_damp ! Lines of parameter text
  integer :: i, j, k, n, nbad_T, nbad_S, nbad_u, nbad_v, n_u, n_v

  call set_calendar_type(GREGORIAN)
  do n=1,3
    sp_state = 'SPONGE_STATE_FILE = "state_sponge.nc"' ; sp_interp = 'INTERPOLATE_SPONGE_TIME_SPACE = False'
    if (n > 1) then
      sp_state = 'SPONGE_STATE_FILE = "state_sponge_ts.nc"' ; sp_interp = 'INTERPOLATE_SPONGE_TIME_SPACE = True'
    endif
    sp_uv = 'SPONGE_UV = False' ; sp_uv_file = 'SPONGE_UV_STATE_FILE = "unused.nc"'
    sp_uv_damp = 'SPONGE_UV_DAMPING_FILE = "state_damp.nc"'
    if (n == 3) then
      sp_uv = 'SPONGE_UV = True' ; sp_uv_file = 'SPONGE_UV_STATE_FILE = "state_sponge_ts.nc"'
      sp_uv_damp = 'SPONGE_UV_DAMPING_FILE = "state_damp_uv.nc"'
    endif
    call start_test(fx, "state_sponge_ts", [character(len=100) :: 'THICKNESS_CONFIG = "uniform"', &
        'TS_CONFIG = "linear"', 'T_TOP = 20.0', 'T_RANGE = 10.0', 'S_TOP = 35.0', 'S_RANGE = 2.0', &
        'VELOCITY_CONFIG = "zero"', 'SPONGE = True', 'SPONGE_CONFIG = "file"', 'USE_REGRIDDING = True', &
        'SPONGE_DAMPING_FILE = "state_damp.nc"', sp_state, sp_interp, 'SPONGE_DATA_ONGRID = True', &
        'SPONGE_REMAPPING_SCHEME = "PCM"', sp_uv, sp_uv_file, 'SPONGE_U_VAR = "UVEL"', 'SPONGE_V_VAR = "VVEL"', &
        sp_uv_damp, 'SPONGE_IDAMP_U_var = "u"', 'SPONGE_IDAMP_V_var = "v"'])
    associate(G => fx%G, GV => fx%GV, US => fx%US)
      call write_sponge_files(fx, "state_damp.nc", "state_sponge.nc")
      call write_ts_sponge_file(fx, "state_sponge_ts.nc")
      allocate(au(G%IsdB:G%IedB, G%jsd:G%jed, GV%ke), source=0.0)
      allocate(av(G%isd:G%ied, G%JsdB:G%JedB, GV%ke), source=0.0)
      do j=G%jsc,G%jec ; do I=G%isc,G%isc+1 ; au(I,j,:) = 4.0e-5 ; enddo ; enddo
      do i=G%isc,G%iec ; av(i,G%jsc,:) = 6.0e-5 ; enddo
      call write_uv_file(fx, "state_damp_uv.nc", au, av)
      call run_init(fx, st, ALE_CSp, ALE_sponge_CSp=ALE_sponge_CSp)
      call check(error, associated(ALE_sponge_CSp), more="the ALE sponge is set up, case "//to_string(n))
      if (associated(ALE_sponge_CSp)) then
        call check(error, ALE_sponge_CSp%fldno, 2, more="temperature and salinity are damped, case "//to_string(n))
        call check(error, ALE_sponge_CSp%num_col, 3, more="the sponge has one column for each row, case "//to_string(n))
        call check(error, ALE_sponge_CSp%time_varying_sponges, n > 1, &
                   more="the sponge targets vary with time only if they are interpolated, case "//to_string(n))
        n_u = count(G%mask2dCu(G%isc:G%isc+1, G%jsc:G%jec) > 0.0)
        n_v = count(G%mask2dCv(G%isc:G%iec, G%jsc) > 0.0)
        select case (n)
          case (1) ; call check(error, ALE_sponge_CSp%num_col_u, 0, more="there are no u points without velocities")
          case (2) ; call check(error, ALE_sponge_CSp%num_col_v, 0, more="there are no v points without velocities")
          case (3)
            call check(error, ALE_sponge_CSp%num_col_u, n_u, more="the u points of the damping file")
            call check(error, ALE_sponge_CSp%num_col_v, n_v, more="the v points of the damping file")
            do i=1,min(ALE_sponge_CSp%num_col_u, n_u)
              call check_real(error, ALE_sponge_CSp%Iresttime_col_u(i) * US%s_to_T, 4.0e-5, thr=1.0e-12, rel=.true., &
                              more="the damping rate at u points is that of the damping file for velocities")
            enddo
            do i=1,min(ALE_sponge_CSp%num_col_v, n_v)
              call check_real(error, ALE_sponge_CSp%Iresttime_col_v(i) * US%s_to_T, 6.0e-5, thr=1.0e-12, rel=.true., &
                              more="the damping rate at v points is that of the damping file for velocities")
            enddo
        end select
        if (n > 1) then
          allocate(T0, source=st%tv%T) ; allocate(S0, source=st%tv%S)
          dt = 1.0e5 * US%s_to_T
          call apply_ALE_sponge(st%h, st%tv, dt, G, GV, US, ALE_sponge_CSp, fx%Time)
          nbad_T = 0 ; nbad_S = 0 ; nbad_u = 0 ; nbad_v = 0
          do k=1,GV%ke ; do j=G%jsc,G%jec ; do i=G%isc,G%iec
            damp = 0.0 ; if (modulo(i - G%isc, 4) == 1) damp = 1.0
            a_k = real(k) + 0.1*real(i - G%isc) + 0.2*real(j - G%jsc)
            expect = (T0(i,j,k)*US%C_to_degC + damp*(10.0 + a_k)) / (1.0 + damp)
            if (abs(st%tv%T(i,j,k)*US%C_to_degC - expect) > 1.0e-9) nbad_T = nbad_T + 1
            expect = (S0(i,j,k)*US%S_to_ppt + damp*(30.0 + a_k)) / (1.0 + damp)
            if (abs(st%tv%S(i,j,k)*US%S_to_ppt - expect) > 1.0e-9) nbad_S = nbad_S + 1
          enddo ; enddo ; enddo
          call check(error, nbad_T, 0, more="the temperature relaxes toward the file, case "//to_string(n))
          call check(error, nbad_S, 0, more="the salinity relaxes toward the file, case "//to_string(n))
          if (n == 3) then
            do k=1,GV%ke
              do j=G%jsc,G%jec ; do I=G%isc,G%isc+1
                if (G%mask2dCu(I,j) > 0.0) then
                  ! The target is the mean of 2 a at the tracer points on both sides of the face.
                  damp = 4.0e-5 * 1.0e5
                  expect = damp * (2.0 * (real(k) + 0.1*(real(I - G%isc) + 0.5) + 0.2*real(j - G%jsc))) / (1.0 + damp)
                  if (abs(st%u(I,j,k)*US%L_T_to_m_s - expect) > 1.0e-9) nbad_u = nbad_u + 1
                endif
              enddo ; enddo
              do i=G%isc,G%iec
                if (G%mask2dCv(i,G%jsc) > 0.0) then
                  damp = 6.0e-5 * 1.0e5
                  expect = -damp * (real(k) + 0.1*real(i - G%isc) + 0.2*0.5) / (1.0 + damp)
                  if (abs(st%v(i,G%jsc,k)*US%L_T_to_m_s - expect) > 1.0e-9) nbad_v = nbad_v + 1
                endif
              enddo
            enddo
            call check(error, nbad_u, 0, more="u relaxes toward the mean of the file at the two tracer points")
            call check(error, nbad_v, 0, more="v relaxes toward the mean of the file at the two tracer points")
            call check_real(error, maxval(abs(st%u(G%isc+2:G%iecB, G%jsc:G%jec, :))), 0.0, thr=0.0, &
                            more="u is not damped away from the sponge points")
          endif
          deallocate(T0, S0)
        endif
      endif
      deallocate(au, av)
    end associate
    call ALE_sponge_end(ALE_sponge_CSp)
    call end_init(st)
    call test_fixture_end(fx)
  enddo
  call remove_file("state_sponge_ts.nc") ; call remove_file("state_damp_uv.nc")
end subroutine test_sponge_time_space

!> The ALE sponge with velocities uses the thicknesses of the interfaces in the file, 200 m for each of the 5
!! layers of the data, the columns where the damping rate is positive, and the u and v points with the
!! average of the damping rate of the neighboring cells, for which the sponge is half as strong at the flanks.
subroutine test_sponge_ale(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(init_state) :: st ! The state
  type(ALE_CS), pointer :: ALE_CSp => NULL() ! No ALE
  type(ALE_sponge_CS), pointer :: ALE_sponge_CSp => NULL() ! The ALE sponge
  real, allocatable :: data_h(:,:,:) ! The thicknesses of the data layers [Z ~> m]
  logical, allocatable :: mask(:,:) ! True where the sponge applies
  real, allocatable :: au(:,:,:), av(:,:,:) ! Velocities to write [m s-1]
  real :: depth_old ! The original depth of the column that is made shallow [Z ~> m]
  integer :: c, k

  call start_test(fx, "state_sponge_ale", [character(len=100) :: 'THICKNESS_CONFIG = "uniform"', &
      'TS_CONFIG = "linear"', 'T_TOP = 20.0', 'T_RANGE = 10.0', 'S_TOP = 35.0', 'S_RANGE = 2.0', &
      'VELOCITY_CONFIG = "zero"', 'SPONGE = True', 'SPONGE_CONFIG = "file"', 'USE_REGRIDDING = True', &
      'SPONGE_DAMPING_FILE = "state_damp.nc"', 'SPONGE_STATE_FILE = "state_sponge.nc"', 'SPONGE_UV = True', &
      'SPONGE_UV_STATE_FILE = "state_sponge_uv.nc"', 'SPONGE_U_VAR = "u"', 'SPONGE_V_VAR = "v"'])
  call write_sponge_files(fx, "state_damp.nc", "state_sponge.nc")
  associate(G => fx%G, GV => fx%GV)
    allocate(au(G%IsdB:G%IedB, G%jsd:G%jed, GV%ke), av(G%isd:G%ied, G%JsdB:G%JedB, GV%ke))
    do k=1,GV%ke
      au(:,:,k) = real(k) ; av(:,:,k) = -real(k)
    enddo
    call write_uv_file(fx, "state_sponge_uv.nc", au, av)
  end associate
  depth_old = fx%G%bathyT(fx%G%isc+1,fx%G%jsc)
  fx%G%bathyT(fx%G%isc+1,fx%G%jsc) = 100.0 * fx%US%m_to_Z
  call run_init(fx, st, ALE_CSp, ALE_sponge_CSp=ALE_sponge_CSp)
  fx%G%bathyT(fx%G%isc+1,fx%G%jsc) = depth_old
  call check(error, associated(ALE_sponge_CSp), more="the ALE sponge is set up")
  if (associated(ALE_sponge_CSp)) then
    call check(error, get_ALE_sponge_nz_data(ALE_sponge_CSp), 5, more="the data have 5 layers")
    call check(error, ALE_sponge_CSp%num_col, 3, more="the sponge has one column for each row of the second column")
    call check(error, ALE_sponge_CSp%fldno, 2, more="temperature and salinity are damped")
    call check(error, ALE_sponge_CSp%num_col_u, 6, more="the u points on both sides of the damped column")
    allocate(mask(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
    call get_ALE_sponge_thicknesses(fx%G, fx%GV, data_h, mask, ALE_sponge_CSp, data_h_in_Z=.true.)
    call check(error, count(mask(fx%G%isc:fx%G%iec, fx%G%jsc:fx%G%jec)), 3, more="the mask of the sponge")
    do c=1,min(ALE_sponge_CSp%num_col, 3)
      call check(error, ALE_sponge_CSp%col_i(c), fx%G%isc + 1, more="the sponge is in the second column")
      do k=1,5
        call check_real(error, data_h(ALE_sponge_CSp%col_i(c), ALE_sponge_CSp%col_j(c), k) * fx%US%Z_to_m, &
                        merge(merge(100.0, 0.0, k == 1), 200.0, ALE_sponge_CSp%col_j(c) == fx%G%jsc), &
                        thr=1.0e-6, more="the thicknesses of the data layers, which collapse below the topography")
        call check_real(error, ALE_sponge_CSp%Ref_val(1)%p(k,c) * fx%US%C_to_degC, &
                        file_ts(ALE_sponge_CSp%col_i(c), ALE_sponge_CSp%col_j(c), k, fx%G, 5.0), thr=1.0e-9, &
                        rel=.true., more="the target temperature is that of the file")
      enddo
    enddo
    do c=1,min(ALE_sponge_CSp%num_col_u, 6)
      call check_real(error, ALE_sponge_CSp%Iresttime_col_u(c) * fx%US%s_to_T, 0.5e-5, thr=1.0e-12, rel=.true., &
                      more="the damping rate at u points is the average of its neighbors")
      do k=1,5
        call check_real(error, ALE_sponge_CSp%Ref_val_u%p(k,c) * fx%US%L_T_to_m_s, real(k), thr=1.0e-9, rel=.true., &
                        more="the target zonal velocity is that of the file")
      enddo
    enddo
    do c=1,ALE_sponge_CSp%num_col_v
      call check_real(error, ALE_sponge_CSp%Ref_val_v%p(1,c) * fx%US%L_T_to_m_s, -1.0, thr=1.0e-9, rel=.true., &
                      more="the target meridional velocity is that of the file")
    enddo
  endif
  call end_init(st)
  call test_fixture_end(fx)
end subroutine test_sponge_ale

!> The OBC_USER_CONFIG settings Kelvin, shelfwave and tidal_bay make the open boundary data depend on time, and "none"
!! and a null pointer to the boundary conditions leave them as they are.
subroutine test_user_OBCs(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(init_state) :: st ! The state
  type(ocean_OBC_type), pointer :: OBC => NULL() ! The open boundary conditions
  type(tracer_registry_type), pointer :: Reg => NULL() ! The tracer registry, which is not used
  character(len=12) :: config(4) ! The configurations of the user boundary conditions
  integer :: n

  config = [character(len=12) :: "none", "Kelvin", "shelfwave", "tidal_bay"]
  do n=1,4
    call start_test(fx, "state_user_OBC", [character(len=100) :: 'OBC_USER_CONFIG = "'//trim(config(n))//'"'])
    allocate(st%tv%T(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=0.0)
    allocate(OBC)
    call initialize_user_OBCs(st%tv, OBC, fx%G, fx%GV, fx%US, fx%PF, Reg)
    call check(error, OBC%update_OBC, n > 1, more="the data of "//trim(config(n))//" boundaries depend on time")
    deallocate(OBC, st%tv%T)
    nullify(OBC)
    call initialize_user_OBCs(st%tv, OBC, fx%G, fx%GV, fx%US, fx%PF, Reg)
    call check(error, associated(OBC), .false., more="there are no boundary conditions to set")
    call test_fixture_end(fx)
  enddo
end subroutine test_user_OBCs

end module MOM_state_initialization_tests
