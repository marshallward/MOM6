! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the internal tide ray tracing: initialization and restart registration, the propagation of the energy
!! in space, the refraction, reflection and turning of the rays, the loss terms and the diffusivities that follow
!! from them.
!!
!! The tests run on the shared grid of the test fixture, which a driver sets to an 8 x 8 x 5 Cartesian grid with
!! 100 km cells and 4 halo points.  The grid is zonally reentrant and has walls to the north and south, so the
!! total energy is conserved by the propagation, however it is distributed in angle.  The Coriolis parameter is
!! zero unless a test sets it, so the waves propagate at the full group speed, cn * sqrt(1 - f^2 / freq^2).  The
!! angular bin a is centered on the angle (a - 1) * 2 pi / nAngle counterclockwise from east, and the energy that
!! moves from a cell across a face in one step follows from the CFL number of the bin, so the expected results
!! are known in closed form for first-order upwind advection and are bounded by conservation and positivity for
!! the PPM scheme.  The expected values are calculated in MKS units and compared with results converted to MKS
!! units, so that a run with dimensional rescaling tests dimensional consistency.
module MOM_internal_tides_tests

use MOM_EOS, only : EOS_type, EOS_init
use MOM_forcing_type, only : forcing
use MOM_int_tide_input, only : int_tide_input_CS, int_tide_input_type, int_tide_input_init, int_tide_input_end
use MOM_int_tide_input, only : set_int_tide_input
use MOM_internal_tides, only : int_tide_CS, loop_bounds_type, internal_tides_init, internal_tides_end
use MOM_internal_tides, only : register_int_tide_restarts, propagate_int_tide
use MOM_internal_tides, only : get_lowmode_loss, get_lowmode_diffusivity
use MOM_internal_tides, only : sum_En, itidal_lowmode_loss, refract, PPM_angular_advect
use MOM_internal_tides, only : reflect, turning_latitude, teleport, correct_halo_rotation, correct_halo_rotation_2d
use MOM_restart, only : MOM_restart_CS, restart_init, restart_end
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_test_fixture, only : shared_grid_copy, save_shared_grid, restore_shared_grid
use MOM_testdrive_utils, only : check, check_real, check_real_array, check_int_array
use MOM_testdrive_utils, only : nc_check, remove_file, remove_files
use MOM_variables, only : thermo_var_ptrs
use MOM_wave_speed, only : wave_speed
use netcdf, only : nf90_create, nf90_def_dim, nf90_def_var, nf90_put_att, nf90_enddef, nf90_put_var, nf90_close
use netcdf, only : NF90_CLOBBER, NF90_DOUBLE
use testdrive, only : error_type, new_unittest, unittest_type, to_string

implicit none ; private

public :: collect_tests, collect_diag_tests, it_lines, write_h2

real, parameter :: pi = 4.0 * atan(1.0) !< The ratio of the circumference of a circle to its diameter [nondim]
real, parameter :: period_s = 44712.0   !< The period of the tidal frequency band, close to that of M2 [s]
real, parameter :: dx_m = 1.0e5         !< The grid spacing of the fixture grid [m]
real, parameter :: cg_m_s = 3.0         !< The uniform group speed that is used in the propagation tests [m s-1]
real, parameter :: dt_prop_s = 1.0e4    !< The time step of the propagation tests, so the CFL number of a
                                        !! wave traveling along an axis is 0.3 [s]
real, parameter :: nullangle = -999.9   !< The value of the reflection angle at points with no reflection [rad]
character(len=40), parameter :: written_files(6) = [ character(len=40) :: "internal_tides_h2.nc", &
    "internal_tides_angle.nc", "internal_tides_pref.nc", "internal_tides_trans.nc", "internal_tides_dbl.nc", &
    "internal_tides_decay.nc" ] !< The files that the tests write, of which the first is the roughness that every
                                !! test needs, which is removed when the test ends
character(len=80), parameter :: eos_lines(4) = [ character(len=80) :: 'EQN_OF_STATE = "LINEAR"', &
    'RHO_T0_S0 = 1000.', 'DRHO_DT = -0.2', 'DRHO_DS = 0.8' ] !< The parameters of the linear equation of
                       !! state, in which the density of a layer is 1000 - 0.2 T + 0.8 S [kg m-3]
character(len=80), parameter :: prop_lines(3) = [ character(len=80) :: 'UNIFORM_TEST_CG = 3.0', &
    'INTERNAL_TIDES_PROPAGATION = False', 'INTERNAL_TIDES_REFRACTION = False' ] !< Parameters that give a uniform
                       !! wave speed and turn off the propagation and refraction, to test the sources and sinks alone
character(len=80), parameter :: src_lines(5) = [ character(len=80) :: 'INTERNAL_TIDE_SOURCE_TEST = True', &
    'INTERNAL_TIDE_USE_GLOB_IJ = True', 'INTERNAL_TIDE_SOURCE_I = 4', 'INTERNAL_TIDE_SOURCE_J = 4', &
    'INTERNAL_TIDE_SOURCE_TLEN_DAYS = 1000' ] !< Parameters that give a source of 1 W m-2 at the global point (4, 4)

!> The model state and the control structures that a test uses
type :: it_state
  type(EOS_type) :: EOS                    !< The equation of state
  type(thermo_var_ptrs) :: tv              !< The thermodynamic state
  type(forcing) :: fluxes                  !< The surface fluxes, which are not used
  type(int_tide_CS), pointer :: CS => NULL()  !< The internal tide control structure
  type(MOM_restart_CS), pointer :: restart_CS => NULL() !< The restart control structure
  type(int_tide_input_CS), pointer :: in_CS => NULL()   !< The internal tide input control structure
  type(int_tide_input_type), pointer :: itide => NULL() !< The fields that are exchanged with the input
  real, allocatable :: T(:,:,:)            !< Temperature [C ~> degC]
  real, allocatable :: S(:,:,:)            !< Salinity [S ~> ppt]
  real, allocatable :: h(:,:,:)            !< Layer thicknesses [H ~> m or kg m-2]
  real, allocatable :: u(:,:,:)            !< Zonal velocity, which is zero [L T-1 ~> m s-1]
  real, allocatable :: v(:,:,:)            !< Meridional velocity, which is zero [L T-1 ~> m s-1]
  real, allocatable :: Nb(:,:)             !< The near-bottom buoyancy frequency, which the wave speed
                                           !! calculation sets [T-1 ~> s-1]
end type it_state

contains

!> Collect the tests of the internal tides
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("init with the default parameters", test_init_defaults), &
    new_unittest("init with other parameters, frequencies and modes", test_init_params), &
    new_unittest("init reads reflection, transmission and decay files", test_init_files), &
    new_unittest("restart registration follows the numbers of modes", test_register_restarts), &
    new_unittest("end deallocates the fields", test_end), &
    new_unittest("sum_En is the area integral of the energy", test_sum_En), &
    new_unittest("halo rotation shifts the angular bins", test_halo_rotation), &
    new_unittest("PPM advection in angle is exact for linear profiles", test_ppm_angular), &
    new_unittest("refraction on a beta plane follows the ray equations", test_refract), &
    new_unittest("refraction conserves energy and is positive with PPM", test_refract_ppm), &
    new_unittest("reflection from coasts moves energy between bins", test_reflect), &
    new_unittest("turning at the critical latitude", test_turning_latitude), &
    new_unittest("teleportation across lines of partial reflection", test_teleport), &
    new_unittest("wave drag on the roughness is implicit and uses the bottom velocity", test_lowmode_loss), &
    new_unittest("upwind propagation moves each angular bin as its CFL number says", test_upwind_all_angles), &
    new_unittest("upwind propagation in subcycles", test_subcycles), &
    new_unittest("PPM propagation conserves energy and moves its center", test_ppm_blob), &
    new_unittest("propagation conserves energy against the walls", test_walls), &
    new_unittest("energy that is slightly negative is removed on request", test_force_positive), &
    new_unittest("debugging sums do not change the propagation", test_debug_sums), &
    new_unittest("waves above the critical latitude are turned and get no energy", test_evanescent), &
    new_unittest("energy input from the source", test_forcing), &
    new_unittest("restart power rescales the saved energy", test_restart_power), &
    new_unittest("background and quadratic drag", test_decay_and_quad_drag), &
    new_unittest("wave drag and wave breaking from the modal velocities", test_wave_drag_froude), &
    new_unittest("energy budget with all of the losses", test_budget), &
    new_unittest("loss on slopes of partial reflection", test_slope_loss), &
    new_unittest("several frequencies and modes", test_multi_band), &
    new_unittest("low-mode diffusivities follow the lost energy", test_lowmode_diffusivity) ]
end subroutine collect_tests

!> Collect the test of the diagnostics of the internal tides, which a driver runs on its own because FMS stops a
!! program that registers a requested diagnostic twice
subroutine collect_diag_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("internal tide diagnostics", test_diagnostics) ]
end subroutine collect_diag_tests

! ----------------------------------------------------------------------------------------------------------------
!  Helpers
! ----------------------------------------------------------------------------------------------------------------

!> The lines of MOM_input text that every internal tide test needs, followed by any others
function it_lines(extra, nfreq, nangle, nmode, periods) result(lines)
  character(len=*), optional, intent(in) :: extra(:) !< Further lines of MOM_input text
  integer,          optional, intent(in) :: nfreq    !< The number of frequency bands, by default 1
  integer,          optional, intent(in) :: nangle   !< The number of angular bins, by default 24
  integer,          optional, intent(in) :: nmode    !< The number of vertical modes, by default 1
  character(len=*), optional, intent(in) :: periods  !< The tidal periods [s], by default 44712
  character(len=80), allocatable :: lines(:) !< The lines of MOM_input text
  ! Local variables
  integer :: nf, na, nm ! The numbers of bands, angles and modes

  nf = 1 ; na = 24 ; nm = 1
  if (present(nfreq)) nf = nfreq
  if (present(nangle)) na = nangle
  if (present(nmode)) nm = nmode
  lines = [ character(len=80) :: 'INTERNAL_TIDES = True', 'INTERNAL_TIDE_FREQS = '//to_string(nf), &
            'INTERNAL_TIDE_ANGLES = '//to_string(na), 'INTERNAL_TIDE_MODES = '//to_string(nm), &
            'H2_FILE = "internal_tides_h2.nc"' ]
  if (present(periods)) then
    lines = [ lines, [ character(len=80) :: 'TIDAL_PERIODS = "'//trim(periods)//'"' ] ]
  else
    lines = [ lines, [ character(len=80) :: 'TIDAL_PERIODS = '//to_string(period_s) ] ]
  endif
  if (present(extra)) lines = [ lines, [ character(len=80) :: extra ] ]
end function it_lines

!> Check that a value is within a relative tolerance of the expected value plus an absolute tolerance
subroutine check_near(error, actual, expected, more, rtol, atol)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  real,             intent(in) :: actual   !< The value being tested [A]
  real,             intent(in) :: expected !< The expected value [A]
  character(len=*), intent(in) :: more     !< Context added to any failure message
  real,             intent(in) :: rtol     !< The relative tolerance [nondim]
  real, optional,   intent(in) :: atol     !< The absolute tolerance, by default 0 [A]
  real :: a ! The absolute tolerance [A]

  a = 0.0 ; if (present(atol)) a = atol
  call check_real(error, actual, expected, more=more, thr=rtol*abs(expected) + a)
end subroutine check_near

!> Write a two-dimensional field on the global grid of the model to a netCDF file
subroutine write_field_file(filename, varname, a)
  character(len=*),        intent(in) :: filename !< The name of the file
  character(len=*),        intent(in) :: varname  !< The name of the field in the file
  real,                    intent(in) :: a(:,:)   !< The field, with the indices of the global domain [various]
  ! Local variables
  integer :: ncid, dim_x, dim_y, var_x, var_y, var_f ! NetCDF identifiers
  integer :: i, j ! Loop indices

  call remove_file(filename)
  call nc_check(nf90_create(filename, NF90_CLOBBER, ncid))
  call nc_check(nf90_def_dim(ncid, "lon", size(a,1), dim_x))
  call nc_check(nf90_def_dim(ncid, "lat", size(a,2), dim_y))
  call nc_check(nf90_def_var(ncid, "lon", NF90_DOUBLE, [dim_x], var_x))
  call nc_check(nf90_put_att(ncid, var_x, "cartesian_axis", "X"))
  call nc_check(nf90_put_att(ncid, var_x, "units", "degrees_E"))
  call nc_check(nf90_def_var(ncid, "lat", NF90_DOUBLE, [dim_y], var_y))
  call nc_check(nf90_put_att(ncid, var_y, "cartesian_axis", "Y"))
  call nc_check(nf90_put_att(ncid, var_y, "units", "degrees_N"))
  call nc_check(nf90_def_var(ncid, varname, NF90_DOUBLE, [dim_x, dim_y], var_f))
  call nc_check(nf90_enddef(ncid))
  call nc_check(nf90_put_var(ncid, var_x, 90.0 + [(real(i), i=1,size(a,1))]))
  call nc_check(nf90_put_var(ncid, var_y, 10.0 + [(real(j), j=1,size(a,2))]))
  call nc_check(nf90_put_var(ncid, var_f, a))
  call nc_check(nf90_close(ncid))
end subroutine write_field_file

!> Write the roughness file that every test needs, with a uniform roughness of h2 [m2]
subroutine write_h2(fx, h2)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  real,                    intent(in) :: h2 !< The squared roughness, which is uniform [m2]
  real, allocatable :: a(:,:) ! The global field [m2]

  allocate(a(fx%G%ieg-fx%G%isg+1, fx%G%jeg-fx%G%jsg+1), source=h2)
  call write_field_file("internal_tides_h2.nc", "h2", a)
end subroutine write_h2

!> The conversion from the internal energy density to J m-2 [J m-2 H-1 Z-2 T2 ~> 1]
real function J_per_int(fx)
  type(test_fixture_type), intent(in) :: fx !< The model setup

  J_per_int = fx%GV%H_to_kg_m2 * (fx%US%Z_to_m**2) * (fx%US%s_to_T**2)
end function J_per_int

!> The conversion from the internal energy loss rate to W m-2 [W m-2 H-1 Z-2 T3 ~> 1]
real function W_per_int(fx)
  type(test_fixture_type), intent(in) :: fx !< The model setup

  W_per_int = fx%GV%H_to_kg_m2 * (fx%US%Z_to_m**2) * (fx%US%s_to_T**3)
end function W_per_int

!> The local i-index of a global i-index
integer function lidx(fx, ig)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  integer,                 intent(in) :: ig !< The global index

  lidx = ig - fx%G%idg_offset
end function lidx

!> The local j-index of a global j-index
integer function ljdx(fx, jg)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  integer,                 intent(in) :: jg !< The global index

  ljdx = jg - fx%G%jdg_offset
end function ljdx

!> The area-integrated energy in the restart fields of the first mode and frequency [J]
real function total_energy(fx, st, fr, m)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(it_state),          intent(in) :: st !< The state
  integer,                 intent(in) :: fr !< The frequency band
  integer,                 intent(in) :: m  !< The mode
  integer :: i, j, a

  total_energy = 0.0
  do a=1,st%CS%nAngle ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    total_energy = total_energy + restart_En(st, i, j, a, fr, m) * fx%US%L_to_m**2 * fx%G%areaT(i,j) * J_per_int(fx)
  enddo ; enddo ; enddo
end function total_energy

!> The energy in the restart fields, which the internal tide step updates [H Z2 T-2 ~> m3 s-2 or J m-2]
real function restart_En(st, i, j, a, fr, m)
  type(it_state), intent(in) :: st !< The state
  integer,        intent(in) :: i  !< The i-index
  integer,        intent(in) :: j  !< The j-index
  integer,        intent(in) :: a  !< The angular bin
  integer,        intent(in) :: fr !< The frequency band
  integer,        intent(in) :: m  !< The mode

  select case (m)
    case (1) ; restart_En = st%CS%En_restart_mode1(i,j,a,fr)
    case (2) ; restart_En = st%CS%En_restart_mode2(i,j,a,fr)
    case (3) ; restart_En = st%CS%En_restart_mode3(i,j,a,fr)
    case (4) ; restart_En = st%CS%En_restart_mode4(i,j,a,fr)
    case default ; restart_En = st%CS%En_restart_mode5(i,j,a,fr)
  end select
end function restart_En

!> Set the energy in the restart fields, from which the internal tide step starts [J m-2]
subroutine set_restart_En(fx, st, i, j, a, fr, m, E_J)
  type(test_fixture_type), intent(in)    :: fx   !< The model setup
  type(it_state),          intent(inout) :: st   !< The state
  integer,                 intent(in)    :: i    !< The i-index
  integer,                 intent(in)    :: j    !< The j-index
  integer,                 intent(in)    :: a    !< The angular bin
  integer,                 intent(in)    :: fr   !< The frequency band
  integer,                 intent(in)    :: m    !< The mode
  real,                    intent(in)    :: E_J  !< The energy density [J m-2]
  real :: E ! The energy density [H Z2 T-2 ~> m3 s-2 or J m-2]

  E = E_J / J_per_int(fx)
  select case (m)
    case (1) ; st%CS%En_restart_mode1(i,j,a,fr) = E
    case (2) ; st%CS%En_restart_mode2(i,j,a,fr) = E
    case (3) ; st%CS%En_restart_mode3(i,j,a,fr) = E
    case (4) ; st%CS%En_restart_mode4(i,j,a,fr) = E
    case default ; st%CS%En_restart_mode5(i,j,a,fr) = E
  end select
end subroutine set_restart_En

!> Set the energy in all of the bins of the first frequency and mode, including the halos, to a uniform value
subroutine set_uniform_En(fx, st, E_J)
  type(test_fixture_type), intent(in)    :: fx   !< The model setup
  type(it_state),          intent(inout) :: st   !< The state
  real,                    intent(in)    :: E_J  !< The energy density in each bin [J m-2]

  st%CS%En_restart_mode1(:,:,:,:) = E_J / J_per_int(fx)
end subroutine set_uniform_En

!> Allocate the state, point its thermodynamics at an equation of state if requested and give it layers
!! of dz m thickness
subroutine init_state(fx, st, use_EOS, dz)
  type(test_fixture_type),  intent(inout) :: fx     !< The model setup, with the parameters of the test
  type(it_state), target,   intent(inout) :: st     !< The state to set up
  logical,                  intent(in)    :: use_EOS !< If true, point the thermodynamics at an equation of state
  real,                     intent(in)    :: dz     !< The thickness of each layer [m]
  integer :: isd, ied, jsd, jed, nz, k

  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed ; nz = fx%GV%ke
  allocate(st%T(isd:ied,jsd:jed,nz), source=0.0)
  allocate(st%S(isd:ied,jsd:jed,nz), source=0.0)
  allocate(st%h(isd:ied,jsd:jed,nz), source=dz * fx%GV%m_to_H)
  allocate(st%u(fx%G%IsdB:fx%G%IedB,jsd:jed,nz), source=0.0)
  allocate(st%v(isd:ied,fx%G%JsdB:fx%G%JedB,nz), source=0.0)
  allocate(st%Nb(isd:ied,jsd:jed), source=5.0e-3 * fx%US%T_to_s)
  if (use_EOS) then
    call EOS_init(fx%PF, st%EOS, fx%US)
    st%tv%eqn_of_state => st%EOS
    st%tv%T => st%T ; st%tv%S => st%S
    ! The temperature falls by 3.5 degC per layer, so the density rises by 0.7 kg m-3 per layer
    do k=1,nz ; st%T(:,:,k) = (20.0 - 3.5*real(k-1)) * fx%US%degC_to_C ; enddo
  endif
end subroutine init_state

!> Register the restart fields, initialize the internal tide control structure and, if requested, the input
subroutine init_tides(fx, st, with_input)
  type(test_fixture_type), target, intent(inout) :: fx !< The model setup, with the parameters of the test
  type(it_state),          intent(inout) :: st         !< The state, whose control structures are set up here
  logical,                 intent(in)    :: with_input !< If true, initialize the input control structure too

  nullify(st%CS) ; nullify(st%restart_CS)
  call restart_init(fx%PF, st%restart_CS)
  call register_int_tide_restarts(fx%G, fx%GV, fx%US, fx%PF, st%CS, st%restart_CS)
  call internal_tides_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, st%CS)
  if (with_input) call int_tide_input_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, st%in_CS, st%itide)
end subroutine init_tides

!> Release the control structures of a test
subroutine end_tides(fx, st)
  type(test_fixture_type), intent(inout) :: fx !< The model setup
  type(it_state),          intent(inout) :: st !< The state, whose control structures are released

  call internal_tides_end(st%CS)
  if (associated(st%in_CS)) call int_tide_input_end(st%in_CS)
  if (associated(st%itide)) deallocate(st%itide)
  call restart_end(st%restart_CS)
  call remove_file(written_files(1))
  if (allocated(st%T)) deallocate(st%T)
  if (allocated(st%S)) deallocate(st%S)
  if (allocated(st%h)) deallocate(st%h)
  if (allocated(st%u)) deallocate(st%u)
  if (allocated(st%v)) deallocate(st%v)
  if (allocated(st%Nb)) deallocate(st%Nb)
  call test_fixture_end(fx)
end subroutine end_tides

!> Open the parameters of a test, write the roughness file, set up the state and the internal tides
subroutine setup_test(fx, st, name, extra, use_EOS, nfreq, nangle, nmode, periods, h2)
  type(test_fixture_type), target, intent(inout) :: fx !< The model setup
  type(it_state),                  intent(inout) :: st !< The state and control structures
  character(len=*),                intent(in)    :: name !< The name of the test
  character(len=*),      optional, intent(in)    :: extra(:) !< Further lines of MOM_input text
  logical,               optional, intent(in)    :: use_EOS !< If true, use an equation of state, by default false
  integer,               optional, intent(in)    :: nfreq  !< The number of frequency bands
  integer,               optional, intent(in)    :: nangle !< The number of angular bins
  integer,               optional, intent(in)    :: nmode  !< The number of modes
  character(len=*),      optional, intent(in)    :: periods !< The tidal periods [s]
  real,                  optional, intent(in)    :: h2 !< The uniform squared roughness [m2], by default 400
  logical :: eos ! True if there is an equation of state
  real :: h2_m2 ! The squared roughness [m2]

  eos = .false. ; if (present(use_EOS)) eos = use_EOS
  h2_m2 = 400.0 ; if (present(h2)) h2_m2 = h2
  if (eos) then
    call test_fixture_init(fx, name, [ it_lines(extra, nfreq, nangle, nmode, periods), eos_lines ])
  else
    call test_fixture_init(fx, name, it_lines(extra, nfreq, nangle, nmode, periods))
  endif
  call write_h2(fx, h2_m2)
  call init_state(fx, st, eos, 200.0)
  call init_tides(fx, st, .true.)
end subroutine setup_test

!> Calculate the input of energy to the internal tides, which is the source in these tests
subroutine put_source(fx, st, dt_s)
  type(test_fixture_type), intent(inout) :: fx   !< The model setup
  type(it_state),          intent(inout) :: st   !< The state
  real,                    intent(in)    :: dt_s !< The time step [s]

  call set_int_tide_input(st%u, st%v, st%h, st%tv, st%fluxes, st%itide, dt_s*fx%US%s_to_T, fx%G, fx%GV, fx%US, st%in_CS)
end subroutine put_source

!> Advance the internal tides by one time step
subroutine do_step(fx, st, dt_s)
  type(test_fixture_type), intent(inout) :: fx   !< The model setup
  type(it_state),          intent(inout) :: st   !< The state
  real,                    intent(in)    :: dt_s !< The time step [s]
  real, allocatable :: Rho_bot(:,:) ! The bottom density, which is the reference density [R ~> kg m-3]

  allocate(Rho_bot(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=fx%GV%Rho0)
  call propagate_int_tide(st%h, st%tv, st%Nb, Rho_bot, dt_s*fx%US%s_to_T, fx%G, fx%GV, fx%US, st%in_CS, st%CS)
end subroutine do_step

!> Save the Coriolis parameters of the grid
subroutine save_coriolis(fx, fB, f2B)
  type(test_fixture_type),       intent(in)  :: fx  !< The model setup
  real, allocatable,             intent(out) :: fB(:,:)  !< The Coriolis parameter at corners [T-1 ~> s-1]
  real, allocatable,             intent(out) :: f2B(:,:) !< The squared Coriolis parameter at corners [T-2 ~> s-2]

  allocate(fB, source=fx%G%CoriolisBu)
  allocate(f2B, source=fx%G%Coriolis2Bu)
end subroutine save_coriolis

!> Restore the Coriolis parameters of the grid
subroutine restore_coriolis(fx, fB, f2B)
  type(test_fixture_type), intent(inout) :: fx  !< The model setup
  real,                    intent(in)    :: fB(:,:)  !< The Coriolis parameter at corners [T-1 ~> s-1]
  real,                    intent(in)    :: f2B(:,:) !< The squared Coriolis parameter at corners [T-2 ~> s-2]

  fx%G%CoriolisBu(:,:) = fB(:,:) ; fx%G%Coriolis2Bu(:,:) = f2B(:,:)
end subroutine restore_coriolis

!> The Coriolis parameter of the test planes at a corner, with a gradient in each direction [s-1]
real function f_plane(f0, beta, gamma, I, J)
  real,    intent(in) :: f0    !< The Coriolis parameter at the origin [s-1]
  real,    intent(in) :: beta  !< The meridional gradient of the Coriolis parameter [s-1 m-1]
  real,    intent(in) :: gamma !< The zonal gradient of the Coriolis parameter [s-1 m-1]
  integer, intent(in) :: I     !< The i-index of the corner
  integer, intent(in) :: J     !< The j-index of the corner

  f_plane = f0 + beta*dx_m*real(J) + gamma*dx_m*real(I)
end function f_plane

!> Set the Coriolis parameter of the grid to f0 + beta dy J + gamma dx I [s-1]
subroutine set_coriolis(fx, f0, beta, gamma)
  type(test_fixture_type), intent(inout) :: fx    !< The model setup
  real,                    intent(in)    :: f0    !< The Coriolis parameter at the origin [s-1]
  real,                    intent(in)    :: beta  !< The meridional gradient of the Coriolis parameter [s-1 m-1]
  real,                    intent(in)    :: gamma !< The zonal gradient of the Coriolis parameter [s-1 m-1]
  integer :: I, J

  do J=fx%G%JsdB,fx%G%JedB ; do I=fx%G%IsdB,fx%G%IedB
    fx%G%CoriolisBu(I,J) = f_plane(f0, beta, gamma, I, J) * fx%US%T_to_s
    fx%G%Coriolis2Bu(I,J) = fx%G%CoriolisBu(I,J)**2
  enddo ; enddo
end subroutine set_coriolis

!> The largest absolute difference between two arrays [A]
real function max_diff(a, b)
  real, intent(in) :: a(:,:,:) !< The first array [A]
  real, intent(in) :: b(:,:,:) !< The second array [A]

  max_diff = maxval(abs(a - b))
end function max_diff

!> The sinc-like average over a bin of the cosine of the angle of travel for the angular bin a
real function cgx_bin(a, na)
  integer, intent(in) :: a  !< The angular bin
  integer, intent(in) :: na !< The number of bins
  real :: dA ! The size of an angular bin [rad]

  dA = 2.0*pi / real(na)
  cgx_bin = (sin((real(a) - 0.5)*dA) - sin((real(a) - 1.5)*dA)) / dA
end function cgx_bin

!> The average over a bin of the sine of the angle of travel for the angular bin a
real function cgy_bin(a, na)
  integer, intent(in) :: a  !< The angular bin
  integer, intent(in) :: na !< The number of bins
  real :: dA ! The size of an angular bin [rad]

  dA = 2.0*pi / real(na)
  cgy_bin = -(cos((real(a) - 0.5)*dA) - cos((real(a) - 1.5)*dA)) / dA
end function cgy_bin

! ----------------------------------------------------------------------------------------------------------------
!  Initialization
! ----------------------------------------------------------------------------------------------------------------

!> The initialization reads the numbers of bins, the frequency, the loss parameters and the roughness.  The fixed
!! part of the wave drag is 0.5 * rho0 * kappa * h2 (in kg m-2), with h2 limited to a fraction of the squared depth.
subroutine test_init_defaults(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(it_state) :: st ! The model state and control structures
  real, allocatable :: h2(:,:) ! The squared roughness in the file [m2]
  real :: kappa     ! The topographic wavenumber [m-1]
  real :: conv      ! The conversion of the fixed part of the wave drag to kg m-2 [kg m-2 R-1 Z-4 H L2 ~> 1]
  real :: h2_lim    ! The squared roughness after it has been limited [m2]
  real :: depth_m   ! The depth of the ocean [m]
  integer :: i, j, ig, jg

  call test_fixture_init(fx, "it_init_default", it_lines())
  allocate(h2(fx%G%ieg-fx%G%isg+1, fx%G%jeg-fx%G%jsg+1), source=100.0)
  h2(1,1) = 1.0e6 ; h2(2,1) = -5.0
  call write_field_file("internal_tides_h2.nc", "h2", h2)
  call init_state(fx, st, .false., 200.0)
  call init_tides(fx, st, .false.)

  call check(error, st%CS%nAngle, 24, more="the default number of angles")
  call check(error, st%CS%nFreq, 1, more="the number of frequencies")
  call check(error, st%CS%nMode, 1, more="the number of modes")
  call check(error, size(st%CS%En, 3), 24, more="the angular size of the energy")
  call check(error, lbound(st%CS%En, 1), fx%G%isd, more="the energy is on the data domain")
  call check(error, ubound(st%CS%En, 2), fx%G%jed, more="the energy is on the data domain")
  call check_near(error, st%CS%frequency(1) * fx%US%s_to_T, 2.0*pi/period_s, "the frequency is 2 pi / period", 1.0e-13)
  call check_near(error, st%CS%fraction_tidal_input(1,1), 1.0, "the single mode gets all of the energy", 1.0e-14)
  call check(error, st%CS%apply_refraction, .true., more="refraction is on by default")
  call check(error, st%CS%apply_propagation, .true., more="propagation is on by default")
  call check(error, st%CS%turn_critical_lat, .true., more="turning at the critical latitude is on by default")
  call check(error, st%CS%reflect_critical_lat, .true., more="reflection at the critical latitude is the default")
  call check(error, st%CS%force_posit_En, .true., more="positive energy is forced by default")
  call check(error, st%CS%use_PPMang, .false., more="angular PPM is off by default")
  call check(error, st%CS%upwind_1st, .false., more="first-order upwind is off by default")
  call check(error, st%CS%apply_background_drag .or. st%CS%apply_bottom_drag .or. st%CS%apply_wave_drag .or. &
                    st%CS%apply_Froude_drag .or. st%CS%apply_residual_drag, .false., more="the losses are off")
  call check(error, st%CS%itides_adv_limiter, 1, more="the default limiter is minmod")
  call check_near(error, st%CS%q_itides, 0.3333, "the default local dissipation fraction", 1.0e-14)
  call check_near(error, st%CS%mixing_effic, 0.2, "the default mixing efficiency", 1.0e-14)
  call check_near(error, st%CS%cdrag, 0.003, "the default drag coefficient", 1.0e-14)
  call check_near(error, st%CS%dt_itides * fx%US%T_to_s, -1.0, "the default time step is negative", 1.0e-14)
  call check_near(error, st%CS%uniform_test_cg * fx%US%L_T_to_m_s, -1.0, "no uniform test speed", 1.0e-14)
  call check(error, st%CS%energized_angle, -1, more="no single energized angle")
  call check_near(error, st%CS%drag_min_depth * fx%GV%H_to_m, 1.0, "the minimum depth for drag is 1 m", 1.0e-12)
  call check_near(error, st%CS%Int_tide_decay_scale * fx%GV%H_to_m, 500.0, "the St Laurent decay scale", 1.0e-12)
  call check_near(error, st%CS%Int_tide_decay_scale_slope * fx%GV%H_to_m, 100.0, "the decay scale on slopes", 1.0e-12)
  call check_near(error, maxval(abs(st%CS%decay_rate_2d)), 0.0, "no decay by default", 0.0)

  conv = fx%US%R_to_kg_m3 * fx%US%Z_to_m**4 / (fx%GV%H_to_m * fx%US%L_to_m**2)
  kappa = 8.0e-4 * atan(1.0)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    ig = i + fx%G%idg_offset ; jg = j + fx%G%jdg_offset
    depth_m = (fx%G%meanSL(i,j) + fx%G%bathyT(i,j)) * fx%US%Z_to_m
    ! The squared roughness is limited to 0.01 of the squared depth, and cannot be negative
    h2_lim = max(min((0.1*depth_m)**2, h2(ig,jg)), 0.0)
    call check_near(error, st%CS%TKE_itidal_loss_fixed(i,j) * conv, 0.5*(fx%GV%Rho0*fx%US%R_to_kg_m3)*kappa*h2_lim, &
                    "the fixed part of the wave drag at ig="//to_string(ig)//" jg="//to_string(jg), 1.0e-12)
    call check_near(error, st%CS%refl_pref(i,j), 1.0, "reflection is total without a file", 0.0)
    call check_near(error, st%CS%refl_angle(i,j), nullangle, "no reflection angle without a file", 0.0)
    call check_near(error, st%CS%residual(i,j), 0.0, "no residual without a file", 0.0)
  enddo ; enddo
  call check(error, any(st%CS%refl_pref_logical) .or. any(st%CS%refl_dbl), .false., more="no partial reflection")
  call end_tides(fx, st)
end subroutine test_init_defaults

!> The parameters of the module that are set in the input are used, including the frequencies, the fractions of the
!! energy that go into each mode and the scales of the drags.
subroutine test_init_params(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(it_state) :: st ! The model state and control structures
  integer :: i, j

  call test_fixture_init(fx, "it_init_params", it_lines([character(len=80) :: &
      'INTERNAL_TIDE_DECAY_RATE = 2.0e-6', 'GAMMA_ITIDES = 0.25', 'DT_ITIDES = 1500.', &
      'INTERNAL_TIDES_REFRACTION = False', 'INTERNAL_TIDES_PROPAGATION = False', 'TURN_CRITICAL_LAT = False', &
      'REFLECT_CRITICAL_LAT = False', 'INTERNAL_TIDES_FORCE_POS_EN = False', 'INTERNAL_TIDES_UPDATE_KD = True', &
      'INTERNAL_TIDE_ADV_LIMITER = "POSITIVE"', 'USE_PPM_ANGULAR = True', 'INTERNAL_TIDE_UPWIND_1ST = True', &
      'INTERNAL_TIDE_SIMPLE_2ND_PPM = True', 'INTERNAL_TIDE_VOLUME_BASED_CFL = True', 'CDRAG = 0.01', &
      'ITIDES_MIXING_EFFIC = 0.1', 'INT_TIDE_DECAY_SCALE = 300.', 'INT_TIDE_DECAY_SCALE_SLOPES = 50.', &
      'INTERNAL_TIDE_DRAG_MIN_DEPTH = 5.', 'MAX_TKE_TO_KD = 10.', 'MINTHICK_TKE_TO_KD = 2.', &
      'INTERNAL_TIDE_ENERGIZED_ANGLE = 3', 'UNIFORM_TEST_CG = 2.5', 'EN_RESTART_POWER = 3', &
      'INTERNAL_TIDE_QUAD_DRAG = True', 'INTERNAL_TIDE_WAVE_DRAG = True', 'INTERNAL_TIDE_FROUDE_DRAG = True', &
      'INTERNAL_TIDE_BACKGROUND_DRAG = True', 'INTERNAL_TIDE_RESIDUAL_DRAG = True', &
      'INTERNAL_TIDES_ONLY_INIT_FORCING = True'], nfreq=2, nangle=8, nmode=2, periods="44712., 43200."))
  call write_h2(fx, 100.0)
  call init_state(fx, st, .false., 200.0)
  call init_tides(fx, st, .false.)

  call check(error, st%CS%nAngle, 8, more="the number of angles")
  call check(error, st%CS%nFreq, 2, more="the number of frequencies")
  call check(error, st%CS%nMode, 2, more="the number of modes")
  call check_int_array(error, shape(st%CS%En), [fx%G%ied, fx%G%jed, 8, 2, 2], more="the shape of the energy array")
  call check_near(error, st%CS%frequency(1) * fx%US%s_to_T, 2.0*pi/44712.0, "the first frequency", 1.0e-13)
  call check_near(error, st%CS%frequency(2) * fx%US%s_to_T, 2.0*pi/43200.0, "the second frequency", 1.0e-13)
  call check(error, st%CS%apply_refraction, .false., more="refraction is off")
  call check(error, st%CS%apply_propagation, .false., more="propagation is off")
  call check(error, st%CS%turn_critical_lat, .false., more="turning is off")
  call check(error, st%CS%reflect_critical_lat, .false., more="reflection at the critical latitude is off")
  call check(error, st%CS%force_posit_En, .false., more="positive energy is not forced")
  call check(error, st%CS%update_Kd, .true., more="the diffusivity is updated")
  call check(error, st%CS%itides_adv_limiter, 2, more="the positive limiter")
  call check(error, st%CS%use_PPMang, .true., more="angular PPM is on")
  call check(error, st%CS%upwind_1st, .true., more="first-order upwind is on")
  call check(error, st%CS%simple_2nd, .true., more="the simple second-order PPM is on")
  call check(error, st%CS%vol_CFL, .true., more="the volume-based CFL number is on")
  call check(error, st%CS%apply_bottom_drag .and. st%CS%apply_wave_drag .and. st%CS%apply_Froude_drag .and. &
                    st%CS%apply_background_drag .and. st%CS%apply_residual_drag, .true., more="all losses are on")
  call check_near(error, st%CS%q_itides, 0.25, "the local dissipation fraction", 1.0e-14)
  call check_near(error, st%CS%dt_itides * fx%US%T_to_s, 1500.0, "the time step", 1.0e-13)
  call check_near(error, st%CS%cdrag, 0.01, "the drag coefficient", 1.0e-14)
  call check_near(error, st%CS%mixing_effic, 0.1, "the mixing efficiency", 1.0e-14)
  call check_near(error, st%CS%drag_min_depth * fx%GV%H_to_m, 5.0, "the minimum depth for drag", 1.0e-12)
  call check_near(error, st%CS%Int_tide_decay_scale * fx%GV%H_to_m, 300.0, "the decay scale", 1.0e-12)
  call check_near(error, st%CS%Int_tide_decay_scale_slope * fx%GV%H_to_m, 50.0, "the decay scale on slopes", 1.0e-12)
  call check_near(error, st%CS%max_TKE_to_Kd / (fx%US%Z_to_m * fx%US%s_to_T**2), 10.0, "the limit on TKE_to_Kd", &
                  1.0e-12)
  call check_near(error, st%CS%min_thick_layer_Kd * fx%GV%H_to_m, 2.0, "the minimum layer thickness", 1.0e-12)
  call check(error, st%CS%energized_angle, 3, more="the energized angle")
  call check_near(error, st%CS%uniform_test_cg * fx%US%L_T_to_m_s, 2.5, "the uniform test speed", 1.0e-13)
  call check(error, st%CS%En_restart_power, 3, more="the restart power")
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_near(error, st%CS%decay_rate_2d(i,j,2,2) * fx%US%s_to_T, 2.0e-6, "the decay rate at i="//to_string(i), &
                    1.0e-13)
  enddo ; enddo
  call end_tides(fx, st)

  ! With the energy fractions for each frequency band set, they are read for the modes of each band.
  call test_fixture_init(fx, "it_init_frac", it_lines([character(len=80) :: &
      'ENERGY_FRACTION_PER_MODE = "0.7 0.3", "0.5 0.25"'], nfreq=2, nmode=2, periods="44712., 43200."))
  call write_h2(fx, 100.0)
  call init_state(fx, st, .false., 200.0)
  call init_tides(fx, st, .false.)
  call check_real_array(error, reshape(st%CS%fraction_tidal_input, [4]), [0.7, 0.5, 0.3, 0.25], thr=1.0e-14, &
                        more="the fractions of the energy of each frequency band that go into each mode")
  call end_tides(fx, st)
end subroutine test_init_params

!> The files of reflection angles, partial reflection, ridges and transmission are read and give the residual of the
!! partial reflection, with and without the bug that overestimates it, or move the residual to the reflection.
!! The decay rate is read from a file with a rate for each band and mode.
subroutine test_init_files(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(it_state) :: st ! The model state and control structures
  real, allocatable :: a(:,:) ! A field on the global grid [various]
  character(len=80) :: files(5) ! The lines that set the files
  integer :: ni, nj, i, j, n

  call test_fixture_init(fx, "it_init_files_a", it_lines())
  ni = fx%G%ieg - fx%G%isg + 1 ; nj = fx%G%jeg - fx%G%jsg + 1
  call test_fixture_end(fx)
  allocate(a(ni,nj), source=nullangle)
  a(3,4) = 0.5*pi ; a(5,5) = 0.25*pi ; a(6,2) = 1.0
  call write_field_file("internal_tides_angle.nc", "refl_angle", a)
  a(:,:) = 1.0 ; a(3,4) = 0.6 ; a(5,5) = 0.0 ; a(6,2) = 0.4
  call write_field_file("internal_tides_pref.nc", "refl_pref", a)
  a(:,:) = 0.0 ; a(3,4) = 0.1 ; a(6,2) = 0.25
  call write_field_file("internal_tides_trans.nc", "trans", a)
  a(:,:) = 0.0 ; a(6,2) = 1.0
  call write_field_file("internal_tides_dbl.nc", "refl_dbl", a)
  a(:,:) = 3.0e-6 ; a(2,2) = 7.0e-6
  call write_field_file("internal_tides_decay.nc", "decay_rate_freq1_mode1", a)
  files(:) = [ character(len=80) :: 'REFL_ANGLE_FILE = "internal_tides_angle.nc"', &
               'REFL_PREF_FILE = "internal_tides_pref.nc"', 'TRANS_FILE = "internal_tides_trans.nc"', &
               'REFL_DBL_FILE = "internal_tides_dbl.nc"', 'ITIDES_DECAY_FILE = "internal_tides_decay.nc"' ]

  do n=1,3
    select case (n)
      case (1) ; call test_fixture_init(fx, "it_init_files_1", it_lines([ files, [ character(len=80) :: &
                     'INTERNAL_TIDE_RESIDUAL_DRAG = True', 'USE_2D_INTERNAL_TIDE_DECAY_RATE = True'] ]))
      case (2) ; call test_fixture_init(fx, "it_init_files_2", it_lines([ files, [ character(len=80) :: &
                     'INTERNAL_TIDE_RESIDUAL_DRAG = True', 'INTTIDES_SLOPELOSS_BUG = False' ] ]))
      case default ; call test_fixture_init(fx, "it_init_files_3", it_lines(files))
    end select
    call write_h2(fx, 100.0)
    call init_state(fx, st, .false., 200.0)
    call init_tides(fx, st, .false.)
    i = (3 - fx%G%idg_offset) ; j = (4 - fx%G%jdg_offset)
    call check_near(error, st%CS%refl_angle(i,j), 0.5*pi, "the reflection angle, case "//to_string(n), 1.0e-13)
    call check_near(error, st%CS%refl_angle(i+1,j), nullangle, "no reflection angle, case "//to_string(n), 0.0)
    call check(error, st%CS%refl_pref_logical(i,j), .true., more="partial reflection at (3,4), case "//to_string(n))
    call check(error, st%CS%refl_pref_logical(5 - fx%G%idg_offset, 5 - fx%G%jdg_offset), .false., &
               more="zero reflection is not partial, case "//to_string(n))
    call check(error, st%CS%refl_dbl(6 - fx%G%idg_offset, 2 - fx%G%jdg_offset), .true., &
               more="the ridge cell, case "//to_string(n))
    call check(error, st%CS%refl_dbl(i,j), .false., more="a cell that is not a ridge, case "//to_string(n))
    call check_near(error, st%CS%trans(i,j), 0.1, "the transmission, case "//to_string(n), 1.0e-13)
    select case (n)
      case (1)
        ! The residual is 1 - (R - T) if the bug is recovered, which is the default, and the amounts of the
        ! reflection, 0.6, and the transmission, 0.1 leave 0.3.
        call check_near(error, st%CS%residual(i,j), 1.0 - (0.6 - 0.1), "the residual with the bug", 1.0e-13)
        call check_near(error, st%CS%residual(6 - fx%G%idg_offset, 2 - fx%G%jdg_offset), 1.0 - (0.4 - 0.25), &
                        "the residual of the other cell with the bug", 1.0e-13)
        call check_near(error, st%CS%refl_pref(i,j), 0.6, "reflection kept with residual loss", 1.0e-13)
        call check_near(error, st%CS%decay_rate_2d(2 - fx%G%idg_offset, 2 - fx%G%jdg_offset, 1, 1) * fx%US%s_to_T, &
                        7.0e-6, "the decay rate from the file", 1.0e-13)
        call check_near(error, st%CS%decay_rate_2d(i,j,1,1) * fx%US%s_to_T, 3.0e-6, "the uniform decay rate", 1.0e-13)
      case (2)
        call check_near(error, st%CS%residual(i,j), (1.0 - 0.6) - 0.1, "the residual without the bug", 1.0e-13)
        call check_near(error, st%CS%residual(6 - fx%G%idg_offset, 2 - fx%G%jdg_offset), (1.0 - 0.4) - 0.25, &
                        "the residual of the other cell without the bug", 1.0e-13)
      case default
        call check_near(error, st%CS%refl_pref(i,j), 1.0 - 0.1, "the transmission is taken from the reflection", &
                        1.0e-13)
        call check_near(error, st%CS%refl_pref(6 - fx%G%idg_offset, 2 - fx%G%jdg_offset), 1.0 - 0.25, &
                        "the transmission is taken from the reflection in the other cell", 1.0e-13)
        call check_near(error, st%CS%residual(i,j), 0.0, "no residual without residual drag", 0.0)
    end select
    call end_tides(fx, st)
  enddo
  call remove_files(written_files(2:))
end subroutine test_init_files

!> The restart fields are allocated for the modes that are used, and registering twice is ignored.
subroutine test_register_restarts(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(int_tide_CS), pointer :: CS => NULL() ! The internal tide control structure
  type(MOM_restart_CS), pointer :: restart_CS => NULL() ! The restart control structure
  integer :: n

  do n=1,3
    select case (n)
      case (1) ; call test_fixture_init(fx, "it_restart_1", it_lines(nmode=5, nfreq=2, nangle=8))
      case (2) ; call test_fixture_init(fx, "it_restart_2", it_lines())
      case default ; call test_fixture_init(fx, "it_restart_3", it_lines([character(len=80) :: &
                                                    'BOUSSINESQ = False', 'SEMI_BOUSSINESQ = False'], nmode=2))
    end select
    nullify(CS) ; nullify(restart_CS)
    call restart_init(fx%PF, restart_CS)
    call register_int_tide_restarts(fx%G, fx%GV, fx%US, fx%PF, CS, restart_CS)
    call check(error, associated(CS), .true., more="the control structure is allocated, case "//to_string(n))
    call check(error, allocated(CS%En_restart_mode1), .true., more="restart for mode 1, case "//to_string(n))
    call check(error, allocated(CS%En_restart_mode2), n /= 2, more="restart for mode 2, case "//to_string(n))
    call check(error, allocated(CS%En_restart_mode3), n == 1, more="restart for mode 3, case "//to_string(n))
    call check(error, allocated(CS%En_restart_mode4), n == 1, more="restart for mode 4, case "//to_string(n))
    call check(error, allocated(CS%En_restart_mode5), n == 1, more="restart for mode 5, case "//to_string(n))
    if (n == 1) then
      call check_int_array(error, shape(CS%En), [fx%G%ied, fx%G%jed, 8, 2, 5], more="the shape of the energy array")
      call check_int_array(error, shape(CS%En_restart_mode5), [fx%G%ied, fx%G%jed, 8, 2], &
                           more="the shape of a restart field")
      call check_near(error, maxval(abs(CS%En)), 0.0, "the energy starts at zero", 0.0)
    endif
    ! Registering again with the control structure in place leaves it alone, with a warning.
    call register_int_tide_restarts(fx%G, fx%GV, fx%US, fx%PF, CS, restart_CS)
    call check(error, associated(CS), .true., more="the control structure is kept when registered twice")
    call restart_end(restart_CS)
    call test_fixture_end(fx)
  enddo
end subroutine test_register_restarts

!> Ending the module deallocates its arrays.
subroutine test_end(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(it_state) :: st ! The model state and control structures

  call test_fixture_init(fx, "it_end", it_lines(nmode=2))
  call write_h2(fx, 100.0)
  call init_state(fx, st, .false., 200.0)
  call init_tides(fx, st, .true.)
  call check(error, allocated(st%CS%En) .and. allocated(st%CS%TKE_leak_loss) .and. allocated(st%CS%refl_angle) .and. &
                    allocated(st%CS%En_restart_mode2) .and. allocated(st%CS%id_cn) .and. allocated(st%CS%u_struct), &
             .true., more="the arrays are allocated before the end")
  call internal_tides_end(st%CS)
  call check(error, allocated(st%CS%En) .or. allocated(st%CS%TKE_leak_loss) .or. allocated(st%CS%refl_angle) .or. &
                    allocated(st%CS%En_restart_mode2) .or. allocated(st%CS%id_cn) .or. allocated(st%CS%u_struct) .or. &
                    allocated(st%CS%cp) .or. allocated(st%CS%frequency) .or. allocated(st%CS%tot_leak_loss) .or. &
                    allocated(st%CS%id_En_mode) .or. allocated(st%CS%decay_rate_2d) .or. allocated(st%CS%int_w2), &
             .false., more="the arrays are deallocated by the end")
  call int_tide_input_end(st%in_CS)
  call restart_end(st%restart_CS)
  call test_fixture_end(fx)
end subroutine test_end

! ----------------------------------------------------------------------------------------------------------------
!  Utilities: sums, halos and the angular advection
! ----------------------------------------------------------------------------------------------------------------

!> The energy sum is the integral over the area of the sum over the bins, in MKS units.
subroutine test_sum_En(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(it_state) :: st ! The model state and control structures
  real, allocatable :: En(:,:,:) ! The energy density in each bin [H Z2 T-2 ~> m3 s-2 or J m-2]
  integer :: a

  call setup_test(fx, st, "it_sum_En")
  allocate(En(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 24))
  do a=1,24 ; En(:,:,a) = (100.0*real(a)) / J_per_int(fx) ; enddo
  call sum_En(fx%G, fx%GV, fx%US, st%CS, En, "unit test")
  ! The 64 cells have an area of 1e10 m2, and the bins sum to 100 * (1 + ... + 24) = 30000 J m-2.  The sum is in J
  ! or, in the Boussinesq case, in J divided by the density, so m5 s-2.
  call check_near(error, st%CS%En_sum, 64.0 * 1.0e10 * 30000.0 * (fx%GV%H_to_mks / fx%GV%H_to_kg_m2), &
                  "the sum of the energy", 1.0e-12)
  call end_tides(fx, st)
end subroutine test_sum_En

!> Rotating the halo points moves the energy to bins that are 12, -6 or +6 bins away, depending on the test vector.
subroutine test_halo_rotation(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  real, allocatable :: En(:,:,:,:,:) ! The energy density [H Z2 T-2 ~> m3 s-2 or J m-2]
  real, allocatable :: En3(:,:,:) ! The energy density in one band and mode [H Z2 T-2 ~> m3 s-2 or J m-2]
  real, allocatable :: test(:,:,:) ! The test vector that is rotated by the halo updates [nondim]
  real :: expected(24) ! The expected energies in the bins [H Z2 T-2 ~> m3 s-2 or J m-2]
  integer :: i(4), j, a, s, n, iter

  call test_fixture_init(fx, "it_halo_rot")
  allocate(En(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 24, 1, 1), source=0.0)
  allocate(test(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 2))
  test(:,:,1) = 0.0 ; test(:,:,2) = 1.0
  j = fx%G%jsc + 2
  i = [fx%G%isc - 2, fx%G%isc - 1, fx%G%iec + 1, fx%G%iec + 2]
  ! Each of the first three points has a different rotation, and the last is not rotated.
  test(i(1),j,1) = 0.0 ; test(i(1),j,2) = -1.0 ! rotated by half a circle
  test(i(2),j,1) = 1.0 ; test(i(2),j,2) = 0.0  ! rotated back by a quarter circle
  test(i(3),j,1) = -1.0 ; test(i(3),j,2) = 0.0 ! rotated on by a quarter circle
  do n=1,4 ; do a=1,24 ; En(i(n),j,a,1,1) = real(a) + 100.0*real(n) ; enddo ; enddo
  allocate(En3(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 24), source=En(:,:,:,1,1))

  do iter=1,2
    if (iter == 1) then
      call correct_halo_rotation(En, test, fx%G, 24, 3)
      En3(:,:,:) = En(:,:,:,1,1)
    else
      En3(:,:,:) = 0.0
      do n=1,4 ; do a=1,24 ; En3(i(n),j,a) = real(a) + 100.0*real(n) ; enddo ; enddo
      call correct_halo_rotation_2d(En3, test, fx%G, 24, 3)
    endif
    do n=1,4
      select case (n)
        case (1) ; s = 12
        case (2) ; s = -6
        case (3) ; s = 6
        case default ; s = 0
      end select
      do a=1,24 ; expected(modulo(a - 1 + s, 24) + 1) = real(a) + 100.0*real(n) ; enddo
      call check_real_array(error, En3(i(n),j,:), expected, thr=0.0, &
                            more="the bins are shifted by "//to_string(s)//", version "//to_string(iter))
    enddo
  enddo
  call test_fixture_end(fx)
end subroutine test_halo_rotation

!> The PPM scheme in angle gives the exact flux of a linear profile, c * (E(A) + (E(A+1) - E(A)) * (1 - c) / 2)
!! for either sign of the CFL number c, and the upwind value at extrema.
subroutine test_ppm_angular(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: En2d(-1:26) ! The energy in the angular bins, with a halo of two [H Z2 T-2 ~> m3 s-2 or J m-2]
  real :: CFL(-1:26)  ! The CFL number at the edges of the bins [nondim]
  real :: Flux(0:24)  ! The energy that crosses the edges of the bins [H Z2 T-2 ~> m3 s-2 or J m-2]
  real :: expected(0:24) ! The expected fluxes [H Z2 T-2 ~> m3 s-2 or J m-2]
  real :: c ! The CFL number [nondim]
  integer :: a, k

  do k=1,2
    c = 0.4 ; if (k == 2) c = -0.3
    CFL(:) = c
    ! A linear profile, for which the flux is the integral of the profile over the distance that is swept.
    do a=-1,26 ; En2d(a) = 10.0 + 0.5*real(a) ; enddo
    call PPM_angular_advect(En2d, CFL, Flux, 24, 100.0, 2)
    do a=0,24 ; expected(a) = c * (10.0 + 0.5*(real(a) + 0.5 - 0.5*c)) ; enddo
    call check_real_array(error, Flux, expected, thr=1.0e-13, more="flux of a linear profile, CFL "//to_string(c))

    ! A single maximum is advected at the upwind value, with no new extrema from the parabola
    En2d(:) = 10.0 ; En2d(10) = 20.0
    call PPM_angular_advect(En2d, CFL, Flux, 24, 100.0, 2)
    expected(:) = 10.0 * c
    if (c > 0.0) then ; expected(10) = 20.0 * c ; else ; expected(9) = 20.0 * c ; endif
    call check_real_array(error, Flux, expected, thr=1.0e-13, more="flux at a maximum, CFL "//to_string(c))

    ! A smooth profile is advected without an overshoot of the values of the bins
    do a=-1,26 ; En2d(a) = 10.0 + 8.0*sin(0.2*real(a)) ; enddo
    call PPM_angular_advect(En2d, CFL, Flux, 24, 100.0, 2)
    call check(error, all(abs(Flux(1:23)) <= abs(c) * maxval(En2d)), .true., more="no overshoot, CFL "//to_string(c))
    call check(error, all(Flux(1:23) * c > 0.0), .true., more="flux has the sign of the CFL number, CFL "//to_string(c))
  enddo
end subroutine test_ppm_angular

!> The refraction of a spike of energy in one bin follows the ray equations, dk/dt = -(f df/dx + (w2 - f2) dlnc/dx) /
!! (w K), dl/dt = -(f df/dy + (w2 - f2) dlnc/dy) / (w K), which turn the waves at the rate
!! (cos A dl/dt - sin A dk/dt) / K.
!! With upwind advection in angle, the CFL number at the edge A between the bins A and A+1 gives the fraction of the
!! energy that moves up or down by a bin, with the signs of the CFL numbers at the two edges of the bin.
subroutine test_refract(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  real, allocatable :: En(:,:,:) ! The energy density [H Z2 T-2 ~> m3 s-2 or J m-2]
  real, allocatable :: En0(:,:,:) ! The initial energy density [H Z2 T-2 ~> m3 s-2 or J m-2]
  real, allocatable :: cn(:,:) ! The wave speed [L T-1 ~> m s-1]
  real, allocatable :: fB(:,:), f2B(:,:) ! The saved Coriolis parameters [T-1 ~> s-1] and [T-2 ~> s-2]
  real, allocatable :: expected(:,:,:) ! The expected energy density [H Z2 T-2 ~> m3 s-2 or J m-2]
  real :: omega, dt_s, cn0, f0, beta, gamma, eps ! Parameters in MKS units
  real :: cfl_hi, cfl_lo ! The CFL numbers at the edges of a bin [nondim]
  real :: E0 ! The energy of a spike [H Z2 T-2 ~> m3 s-2 or J m-2]
  integer :: ic(2), jc, ab(2) ! The cells and angular bins of the spikes
  integer :: k, n, a, i, j, up, dn

  call test_fixture_init(fx, "it_refract")
  call save_coriolis(fx, fB, f2B)
  omega = 2.0*pi/period_s ; dt_s = 1.0e5 ; cn0 = 3.0 ; f0 = 1.0e-4 ; beta = 2.0e-11 ; gamma = 5.0e-12 ; eps = 0.02
  call set_coriolis(fx, f0, beta, gamma)
  allocate(En(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 24), En0(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 24))
  allocate(expected(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 24), cn(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
  jc = fx%G%jsc + 3 ; ic(:) = [fx%G%isc + 3, fx%G%isc + 5] ; ab(:) = [4, 16] ; E0 = 2.0

  do k=1,2
    ! The second case has a wave speed that increases linearly with i, which adds a refraction by the speed gradient.
    do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
      cn(i,j) = cn0 * (1.0 + merge(eps*real(i), 0.0, k == 2)) * fx%US%m_s_to_L_T
    enddo ; enddo
    En0(:,:,:) = 0.0 ; expected(:,:,:) = 0.0
    do n=1,2 ; En0(ic(n),jc,ab(n)) = E0 ; enddo
    En(:,:,:) = En0(:,:,:)
    call refract(En, cn, omega*fx%US%T_to_s, dt_s*fx%US%s_to_T, fx%G, fx%US, 24, .false.)

    expected(:,:,:) = En0(:,:,:)
    do n=1,2
      cfl_hi = ray_cfl(ic(n), jc, ab(n), k == 2) ; cfl_lo = ray_cfl(ic(n), jc, ab(n) - 1, k == 2)
      up = modulo(ab(n), 24) + 1 ; dn = modulo(ab(n) - 2, 24) + 1
      expected(ic(n),jc,ab(n)) = E0 - E0*max(cfl_hi, 0.0) - E0*max(-cfl_lo, 0.0)
      expected(ic(n),jc,up) = E0*max(cfl_hi, 0.0)
      expected(ic(n),jc,dn) = E0*max(-cfl_lo, 0.0)
      call check(error, abs(cfl_hi) > 1.0e-3 .or. abs(cfl_lo) > 1.0e-3, .true., more="the test has refraction")
    enddo
    call check_near(error, max_diff(En, expected), 0.0, "the energy after refraction, case "//to_string(k), 0.0, &
                    1.0e-13*E0)
    call check_near(error, sum(En(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:)), 2.0*E0, "refraction conserves energy", &
                    1.0e-14)

    ! If the wave speed is zero, there is no refraction
    cn(ic(1),jc) = 0.0
    En(:,:,:) = En0(:,:,:)
    call refract(En, cn, omega*fx%US%T_to_s, dt_s*fx%US%s_to_T, fx%G, fx%US, 24, .false.)
    call check_near(error, maxval(abs(En(ic(1),jc,:) - En0(ic(1),jc,:))), 0.0, "no refraction without a wave speed", &
                    0.0, 1.0e-12)
  enddo

  ! On an f-plane with a flat bottom and a uniform wave speed there is no refraction.
  call set_coriolis(fx, f0, 0.0, 0.0)
  cn(:,:) = cn0 * fx%US%m_s_to_L_T
  En(:,:,:) = En0(:,:,:)
  call refract(En, cn, omega*fx%US%T_to_s, dt_s*fx%US%s_to_T, fx%G, fx%US, 24, .false.)
  call check_near(error, max_diff(En, En0), 0.0, "an f-plane has no refraction", 0.0)

  ! Waves that are above the critical latitude have no refraction either
  call set_coriolis(fx, 1.2*omega, 1.0e-11, 0.0)
  En(:,:,:) = En0(:,:,:)
  call refract(En, cn, omega*fx%US%T_to_s, dt_s*fx%US%s_to_T, fx%G, fx%US, 24, .false.)
  call check_near(error, max_diff(En, En0), 0.0, "no refraction of waves that are evanescent", 0.0)
  call restore_coriolis(fx, fB, f2B)
  call test_fixture_end(fx)

contains

  !> The CFL number of the refraction at the edge of the bin A with the bin A+1 at a tracer point, calculated from the
  !! Coriolis parameter at the corners of the cell, in MKS units
  real function ray_cfl(i, j, A, with_cn_gradient)
    integer, intent(in) :: i !< The i-index of the cell
    integer, intent(in) :: j !< The j-index of the cell
    integer, intent(in) :: A !< The index of the edge, from the bin A to the bin A+1
    logical, intent(in) :: with_cn_gradient !< If true, the wave speed increases with the i-index
    real :: fNE, fSW, fSE, fNW ! The Coriolis parameters at the corners of the cell [s-1]
    real :: f2, favg, dfdx, dfdy ! The mean squared and mean Coriolis parameters and their gradients [s-2, s-1, s-2]
    real :: cnl, dlnc_dx, Ikm, Dk, Dl, ang, dA ! The local wave speed [m s-1], its relative gradient [m-1], 1/K [m],
                                              ! the rates of change of the wavenumber [s-1] and the angle [rad]

    dA = 2.0*pi/24.0
    fNE = f_plane(f0, beta, gamma, i, j) ; fSW = f_plane(f0, beta, gamma, i-1, j-1)
    fSE = f_plane(f0, beta, gamma, i, j-1) ; fNW = f_plane(f0, beta, gamma, i-1, j)
    f2 = 0.25*(fNE**2 + fSW**2 + fSE**2 + fNW**2) ; favg = 0.25*(fNE + fSW + fSE + fNW)
    dfdx = 0.5*((fNE - fSW) + (fSE - fNW)) / dx_m ; dfdy = 0.5*((fNE - fSW) + (fNW - fSE)) / dx_m
    cnl = cn0 ; dlnc_dx = 0.0
    if (with_cn_gradient) then
      cnl = cn0*(1.0 + eps*real(i)) ; dlnc_dx = (eps*cn0) / (dx_m*cnl)
    endif
    Ikm = cnl / sqrt(omega**2 - f2)
    Dk = -(favg*dfdx + (omega**2 - f2)*dlnc_dx) * Ikm / omega
    Dl = -(favg*dfdy) * Ikm / omega
    ang = (real(A) - 0.5)*dA
    ray_cfl = (cos(ang)*Dl - sin(ang)*Dk) * dt_s / dA
  end function ray_cfl
end subroutine test_refract

!> With PPM in angle the refraction of a smooth distribution conserves the energy, keeps it positive and moves it
!! the same way as the upwind scheme does, and a lone spike is advected the same as with upwind advection.
subroutine test_refract_ppm(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  real, allocatable :: En(:,:,:) ! The energy density with PPM [H Z2 T-2 ~> m3 s-2 or J m-2]
  real, allocatable :: Eu(:,:,:) ! The energy density with upwind advection [H Z2 T-2 ~> m3 s-2 or J m-2]
  real, allocatable :: En0(:,:,:) ! The initial energy density [H Z2 T-2 ~> m3 s-2 or J m-2]
  real, allocatable :: cn(:,:) ! The wave speed [L T-1 ~> m s-1]
  real, allocatable :: fB(:,:), f2B(:,:) ! The saved Coriolis parameters [T-1 ~> s-1] and [T-2 ~> s-2]
  real :: omega, mean_ppm, mean_up ! The frequency [s-1] and the mean bin index weighted by energy [nondim]
  integer :: ic, jc, a

  call test_fixture_init(fx, "it_refract_ppm")
  call save_coriolis(fx, fB, f2B)
  omega = 2.0*pi/period_s
  call set_coriolis(fx, 1.0e-4, 2.0e-11, 5.0e-12)
  allocate(En(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 24), Eu(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 24))
  allocate(En0(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 24), cn(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
  cn(:,:) = 3.0 * fx%US%m_s_to_L_T
  ic = fx%G%isc + 3 ; jc = fx%G%jsc + 3
  En0(:,:,:) = 0.0
  do a=1,24
    ! A broad bump around the bin 4 in the first cell, with a lone spike in the bin 16 of the other cell
    En0(ic,jc,a) = max(0.0, 3.0 - abs(real(a) - 4.0))
  enddo
  En0(ic+2,jc,16) = 2.0
  En(:,:,:) = En0(:,:,:) ; Eu(:,:,:) = En0(:,:,:)
  call refract(En, cn, omega*fx%US%T_to_s, 1.0e5*fx%US%s_to_T, fx%G, fx%US, 24, .true.)
  call refract(Eu, cn, omega*fx%US%T_to_s, 1.0e5*fx%US%s_to_T, fx%G, fx%US, 24, .false.)
  call check_near(error, sum(En(ic,jc,:)), sum(En0(ic,jc,:)), "PPM refraction conserves energy", 1.0e-14)
  call check(error, minval(En) >= 0.0, .true., more="PPM refraction is positive")
  call check_near(error, max_diff(En(:,:,16:16), Eu(:,:,16:16)) + &
                         max_diff(En(ic+2:ic+2,jc:jc,:), Eu(ic+2:ic+2,jc:jc,:)), &
                  0.0, "PPM refraction of a lone spike is the same as upwind", 0.0, 1.0e-13)
  mean_ppm = sum([(real(a)*En(ic,jc,a), a=1,24)]) / sum(En(ic,jc,:))
  mean_up = sum([(real(a)*Eu(ic,jc,a), a=1,24)]) / sum(Eu(ic,jc,:))
  call check(error, (mean_ppm - 4.0) * (mean_up - 4.0) > 0.0, .true., &
             more="PPM and upwind move the energy the same way")
  call check_near(error, mean_ppm, mean_up, "PPM and upwind agree on the shift of the mean bin", 0.0, 0.02)
  call restore_coriolis(fx, fB, f2B)
  call test_fixture_end(fx)
end subroutine test_refract_ppm

! ----------------------------------------------------------------------------------------------------------------
!  Reflection, turning and teleportation
! ----------------------------------------------------------------------------------------------------------------

!> The reflection from a coast at an angle gives each ray bin a mirror image about the line of the coast, and the
!! partial reflection coefficient gives the fraction of the energy that is reflected.
subroutine test_reflect(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(it_state) :: st ! The model state and control structures
  type(loop_bounds_type) :: LB ! The bounds of the region that is updated
  real, allocatable :: En(:,:,:) ! The energy density [H Z2 T-2 ~> m3 s-2 or J m-2]
  real :: expected(24) ! The expected energies in the bins [H Z2 T-2 ~> m3 s-2 or J m-2]
  integer :: c1(2), c2(2), c3(2), c4(2), c5(2) ! The cells that are tested
  integer :: a

  call setup_test(fx, st, "it_reflect")
  allocate(En(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 24), source=0.0)
  LB = loop_bounds_type(fx%G%isc, fx%G%iec - 1, fx%G%jsc, fx%G%jec)
  c1 = [fx%G%isc + 1, fx%G%jsc + 1] ; c2 = [fx%G%isc + 3, fx%G%jsc + 1] ; c3 = [fx%G%isc + 5, fx%G%jsc + 1]
  c4 = [fx%G%iec, fx%G%jsc + 1] ; c5 = [fx%G%isc + 2, fx%G%jsc + 4]
  ! A coast at 90 degrees (north-south) with 60% reflection, a coast at 45 degrees with total reflection, a ridge at
  ! 90 degrees, a coast outside the region that is updated, and a cell with no coast.
  st%CS%refl_angle(c1(1),c1(2)) = 0.5*pi ; st%CS%refl_pref(c1(1),c1(2)) = 0.6
  st%CS%refl_angle(c2(1),c2(2)) = 0.25*pi ; st%CS%refl_pref(c2(1),c2(2)) = 1.0
  st%CS%refl_angle(c3(1),c3(2)) = 0.5*pi ; st%CS%refl_pref(c3(1),c3(2)) = 0.6 ; st%CS%refl_dbl(c3(1),c3(2)) = .true.
  st%CS%refl_angle(c4(1),c4(2)) = 0.5*pi ; st%CS%refl_pref(c4(1),c4(2)) = 0.6
  En(c1(1),c1(2),[13, 9, 1, 7, 19]) = [10.0, 4.0, 7.0, 3.0, 2.0]
  En(c2(1),c2(2),13) = 5.0 ; En(c2(1),c2(2),2) = 1.0 ; En(c2(1),c2(2),8) = 2.0
  En(c3(1),c3(2),[13, 9, 1]) = [10.0, 4.0, 7.0]
  En(c4(1),c4(2),13) = 10.0
  En(c5(1),c5(2),13) = 10.0
  call reflect(En, 24, st%CS, fx%G, LB)

  ! The bin 13 travels west and is reflected to the east, 1, and the bin 9 at 120 degrees is reflected to 60 degrees,
  ! the bin 5.  The east-going bin 1 and the bins that are parallel to the wall, 7 and 19, are not reflected.
  expected(:) = 0.0
  expected([13, 9, 1, 7, 19, 5]) = [4.0, 1.6, 13.0, 3.0, 2.0, 2.4]
  call check_real_array(error, En(c1(1),c1(2),:), expected, thr=1.0e-13, more="partial reflection from a coast")
  ! The wall at 45 degrees is the bin 4.  The bin 13 at 180 degrees is incident and goes to 2 * 45 - 180 = -90 degrees,
  ! the bin 19, and the bin 8 at 105 degrees goes to 2 * 45 - 105 = -15 degrees, the bin 24.  The bin 2 at 15 degrees
  ! is on the other side of the wall and stays.
  expected(:) = 0.0
  expected([19, 2, 24]) = [5.0, 1.0, 2.0]
  call check_real_array(error, En(c2(1),c2(2),:), expected, thr=1.0e-13, more="total reflection from a coast at 45")
  ! The reflection in a cell with the ridge flag conserves energy.
  call check_near(error, sum(En(c3(1),c3(2),:)), 21.0, "a ridge conserves energy", 1.0e-14)
  call check_near(error, En(c4(1),c4(2),13), 10.0, "no reflection outside of the loop bounds", 0.0)
  call check_near(error, En(c5(1),c5(2),13), 10.0, "no reflection without a coast", 0.0)
  call end_tides(fx, st)

end subroutine test_reflect

!> Waves at a latitude where f is larger than the frequency are turned.  With reflection, bins from 15 to 165 degrees
!! are mirrored about the east-west axis.  The bins are mirrored about the other direction at negative f.
subroutine test_turning_latitude(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(it_state) :: st ! The model state and control structures
  type(loop_bounds_type) :: LB ! The bounds of the region that is updated
  real, allocatable :: En(:,:,:), En0(:,:,:) ! The energy density [H Z2 T-2 ~> m3 s-2 or J m-2]
  real, allocatable :: fB(:,:), f2B(:,:) ! The saved Coriolis parameters [T-1 ~> s-1] and [T-2 ~> s-2]
  real :: freq2 ! The squared frequency [T-2 ~> s-2]
  real :: expected(24) ! The expected energies in the bins [H Z2 T-2 ~> m3 s-2 or J m-2]
  integer :: ig, jg, a, k, jlo, jhi

  call setup_test(fx, st, "it_turning")
  call save_coriolis(fx, fB, f2B)
  freq2 = (2.0*pi/(period_s*fx%US%s_to_T))**2
  allocate(En0(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 24), En(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 24))
  do a=1,24 ; En0(:,:,a) = real(a) ; enddo
  LB = loop_bounds_type(fx%G%isc, fx%G%iec, fx%G%jsc, fx%G%jec)
  jlo = fx%G%jsc + 3

  do k=1,3
    ! Above the row of corners jlo, f is 1.5 times the frequency, with the sign of f depending on the case
    fx%G%CoriolisBu(:,:) = 0.0 ; fx%G%Coriolis2Bu(:,:) = 0.0
    fx%G%CoriolisBu(:,jlo:) = sign(1.5*sqrt(freq2), merge(-1.0, 1.0, k == 3))
    fx%G%Coriolis2Bu(:,jlo:) = 2.25*freq2
    st%CS%reflect_critical_lat = (k /= 2)
    En(:,:,:) = En0(:,:,:)
    call turning_latitude(En, 24, freq2, st%CS, fx%G, LB)
    ! Points south of the critical latitude are not changed
    call check_near(error, max_diff(En(:,fx%G%jsc:jlo-1,:), En0(:,fx%G%jsc:jlo-1,:)), 0.0, &
                    "no turning where f is below the frequency, case "//to_string(k), 0.0)
    do jg=jlo,fx%G%jec
      if (k == 1) then
        ! The bins 2 to 12 are mirrored to 24 to 14, as 26 - a.
        expected(:) = En0(1,1,:)
        do a=2,12 ; expected(a) = 0.0 ; expected(26-a) = real(26-a) + real(a) ; enddo
      elseif (k == 3) then
        ! At negative f the wall is at 180 degrees, and the bins 14 to 24 are mirrored to 12 to 2.
        expected(:) = En0(1,1,:)
        do a=14,24 ; expected(a) = 0.0 ; expected(26-a) = real(26-a) + real(a) ; enddo
      else
        ! The rays turn parallel to the critical latitude, and all of the bins end up in bin 1 or in bin 13.
        expected(:) = En(fx%G%isc,jg,:)
        expected([2,3,4,5,6,7,8,9,10,11,12,14,15,16,17,18,19,20,21,22,23,24]) = 0.0
      endif
      ig = fx%G%isc + 2
      call check_real_array(error, En(ig,jg,:), expected, thr=1.0e-13, more="the bins at jg="//to_string(jg)// &
                            ", case "//to_string(k))
      if (k /= 2) call check_near(error, sum(En(ig,jg,:)), 300.0, "turning conserves energy, case "//to_string(k), &
                                  1.0e-14)
    enddo
  enddo
  call restore_coriolis(fx, fB, f2B)
  call end_tides(fx, st)
end subroutine test_turning_latitude

!> Energy that is incident on a line of partial reflection is moved to the neighboring ocean cell on the other side
!! of the wall, one cell along the normal to the wall.
subroutine test_teleport(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(it_state) :: st ! The model state and control structures
  type(loop_bounds_type) :: LB ! The bounds of the region that is updated
  real, allocatable :: En(:,:,:) ! The energy density [H Z2 T-2 ~> m3 s-2 or J m-2]
  integer :: c1(2), c2(2) ! The cells that are tested

  call setup_test(fx, st, "it_teleport")
  allocate(En(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 24), source=0.0)
  LB = loop_bounds_type(fx%G%isc, fx%G%iec, fx%G%jsc, fx%G%jec)
  c1 = [fx%G%isc + 3, fx%G%jsc + 3] ; c2 = [fx%G%isc + 6, fx%G%jsc + 3]
  st%CS%refl_angle(:,:) = 0.25*pi
  st%CS%refl_pref_logical(c1(1),c1(2)) = .true. ; st%CS%refl_pref_logical(c2(1),c2(2)) = .true.
  st%CS%refl_dbl(c2(1),c2(2)) = .true.
  En(c1(1),c1(2),13) = 5.0 ; En(c1(1),c1(2),1) = 2.0
  En(c2(1),c2(2),1) = 3.0 ; En(c2(1),c2(2),13) = 4.0
  call teleport(En, 24, st%CS, fx%G, LB)

  ! In the first cell, a wall at 45 degrees is incident on the energy of the bin 13, which goes to the cell that is
  ! up and to the left, along the normal direction of 135 degrees.  The bin 1 is not incident and stays.
  call check_near(error, En(c1(1),c1(2),13), 0.0, "incident energy leaves the cell", 0.0)
  call check_near(error, En(c1(1)-1,c1(2)+1,13), 5.0, "incident energy goes up and to the left", 0.0)
  call check_near(error, En(c1(1),c1(2),1), 2.0, "energy that is not incident stays", 0.0)
  ! In a ridge cell, the energy that is not incident on the wall is incident on its other side, and the normal
  ! is reversed, to the cell that is down and to the right.
  call check_near(error, En(c2(1)+1,c2(2)-1,1), 3.0, "a ridge teleports the other side's energy", 0.0)
  call check_near(error, En(c2(1)-1,c2(2)+1,13), 4.0, "a ridge teleports its incident energy", 0.0)
  call check_near(error, sum(En), 14.0, "teleportation conserves energy", 1.0e-14)
  call end_tides(fx, st)
end subroutine test_teleport

!> The loss to scattering at the bottom roughness uses the local energy, the bottom stratification and velocity, and is
!! implicit.  The energy in all of the bins of a point loses the same fraction, and the lost energy is
!! q * kappa h2 rho N Ub^2 / 2, whose rate is divided among the bins in proportion to the energy.
subroutine test_lowmode_loss(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(it_state) :: st ! The model state and control structures
  real, allocatable :: Nb(:,:), Rho_bot(:,:), fixed(:,:) ! The stratification [T-1 ~> s-1], density [R ~> kg m-3]
                          ! and the fixed part of the loss [R Z4 H-1 L-2 ~> kg m-2 or m]
  real, allocatable :: Ub(:,:,:,:) ! The bottom velocity [L T-1 ~> m s-1]
  real, allocatable :: En(:,:,:,:,:), loss(:,:,:,:,:), En0(:,:,:,:,:) ! The energy [H Z2 T-2 ~> m3 s-2 or J m-2]
                          ! and its loss rate [H Z2 T-3 ~> m3 s-3 or W m-2]
  real :: conv, q, Ltot, Etot, dt_s, expect ! Conversions and MKS values: the fixed term [kg m-2], q, the loss rate
                          ! [W m-2], the energy [J m-2], the time step [s]
  real :: N_s, U_m_s, fixed_mks ! The stratification [s-1], the velocity [m s-1] and the fixed term [kg m-2]
  integer :: a, i, j, k, ca(2), cb(2), cc(2), nbous

  call setup_test(fx, st, "it_lowmode", [character(len=80) :: 'GAMMA_ITIDES = 0.5'])
  allocate(Nb(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), Rho_bot(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
  allocate(fixed(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), Ub(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 1, 1))
  allocate(En(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 24, 1, 1), En0(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 24, 1, 1))
  allocate(loss(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 24, 1, 1))
  conv = fx%US%R_to_kg_m3 * fx%US%Z_to_m**4 / (fx%GV%H_to_m * fx%US%L_to_m**2)
  q = 0.5 ; dt_s = 1.0e4 ; N_s = 5.0e-3 ; U_m_s = 0.1 ; fixed_mks = 30.0
  Nb(:,:) = N_s * fx%US%T_to_s ; Ub(:,:,1,1) = U_m_s / fx%US%L_T_to_m_s ; fixed(:,:) = fixed_mks / conv
  Rho_bot(:,:) = fx%GV%Rho0
  ca = [fx%G%isc, fx%G%jsc] ; cb = [fx%G%isc + 1, fx%G%jsc] ; cc = [fx%G%isc + 2, fx%G%jsc]
  En0(:,:,:,:,:) = 0.0
  do a=1,24
    En0(ca(1),ca(2),a,1,1) = 10.0 * real(a) / J_per_int(fx)
    En0(cc(1),cc(2),a,1,1) = 10.0 * real(a) / J_per_int(fx)
  enddo
  Nb(cc(1),cc(2)) = -N_s * fx%US%T_to_s

  do nbous=1,2
    ! The energy is lost with the same rate in each bin: Ltot / Etot, from the total loss rate Ltot = q F N U^2.
    En(:,:,:,:,:) = En0(:,:,:,:,:)
    if (nbous == 2) then
      fx%GV%Boussinesq = .false. ; fx%GV%semi_Boussinesq = .false. ; Rho_bot(:,:) = 2.0 * fx%GV%Rho0
    endif
    call itidal_lowmode_loss(fx%G, fx%GV, fx%US, st%CS, Nb, Rho_bot, Ub, En, fixed, loss, dt_s*fx%US%s_to_T)
    if (nbous == 2) then
      fx%GV%Boussinesq = .true. ; fx%GV%semi_Boussinesq = .true.
    endif
    Etot = 10.0 * 300.0
    Ltot = q * fixed_mks * N_s * U_m_s**2 * real(nbous)
    do a=1,24
      expect = 10.0*real(a) / (1.0 + dt_s*Ltot/Etot)
      call check_near(error, En(ca(1),ca(2),a,1,1) * J_per_int(fx), expect, "the energy after the loss, bin "// &
                      to_string(a)//", case "//to_string(nbous), 1.0e-9)
      call check_near(error, loss(ca(1),ca(2),a,1,1) * W_per_int(fx), (10.0*real(a) - expect)/dt_s, &
                      "the loss rate, bin "//to_string(a)//", case "//to_string(nbous), 1.0e-9)
    enddo
    ! No loss without energy, outside the computational domain, or if the stratification is negative
    call check_near(error, maxval(abs(En(cb(1),cb(2),:,1,1))) + maxval(abs(loss(cb(1),cb(2),:,1,1))), 0.0, &
                    "no loss without energy", 0.0)
    call check_near(error, maxval(abs(En(cc(1),cc(2),:,1,1) - En0(cc(1),cc(2),:,1,1))), 0.0, &
                    "no loss with a negative stratification", 0.0)
    call check_near(error, maxval(abs(En(fx%G%isc-1,fx%G%jsc,:,1,1) - En0(fx%G%isc-1,fx%G%jsc,:,1,1))), 0.0, &
                    "no change outside of the computational domain", 0.0)
  enddo

  ! The halo points are also changed if a halo size is given
  En(:,:,:,:,:) = En0(:,:,:,:,:)
  En(fx%G%isc-1,fx%G%jsc,:,1,1) = En0(ca(1),ca(2),:,1,1)
  call itidal_lowmode_loss(fx%G, fx%GV, fx%US, st%CS, Nb, Rho_bot, Ub, En, fixed, loss, dt_s*fx%US%s_to_T, halo_size=1)
  call check_near(error, sum(En(fx%G%isc-1,fx%G%jsc,:,1,1)), sum(En(ca(1),ca(2),:,1,1)), &
                  "the loss in the halo of 1 is the same as inside", 1.0e-13)
  call end_tides(fx, st)
end subroutine test_lowmode_loss

! ----------------------------------------------------------------------------------------------------------------
!  Propagation
! ----------------------------------------------------------------------------------------------------------------

!> With first-order upwind advection, each angular bin that has a spike of energy in one cell is moved exactly by the
!! CFL numbers of its x and y group velocity components: px = cn dt <cos> / dx and py = cn dt <sin> / dx, where <cos>
!! is the average over the bin, so that a fraction (1 - |px|)(1 - |py|) stays in the cell and the rest goes to the
!! neighbors on the upwind side, as the x pass is followed by the y pass.  Refraction on an f-plane does nothing.
subroutine test_upwind_all_angles(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(it_state) :: st ! The model state and control structures
  real, allocatable :: expected(:,:,:) ! The expected energy density [J m-2]
  real, allocatable :: got(:,:,:) ! The energy density after the step [J m-2]
  real :: px, py, E0 ! The CFL numbers in x and y [nondim] and the energy of a spike [J m-2]
  integer :: ic, jc, a, io, jo

  call setup_test(fx, st, "it_upwind", [character(len=80) :: 'UNIFORM_TEST_CG = 3.0', &
                                        'INTERNAL_TIDE_UPWIND_1ST = True'])
  E0 = 1000.0 ; ic = fx%G%isc + 3 ; jc = fx%G%jsc + 3
  allocate(expected(fx%G%isc:fx%G%iec, fx%G%jsc:fx%G%jec, 24), source=0.0)
  allocate(got(fx%G%isc:fx%G%iec, fx%G%jsc:fx%G%jec, 24))
  st%CS%En_restart_mode1(:,:,:,:) = 0.0
  do a=1,24 ; call set_restart_En(fx, st, ic, jc, a, 1, 1, E0) ; enddo
  call do_step(fx, st, dt_prop_s)
  do a=1,24
    px = 0.3 * cgx_bin(a, 24) ; py = 0.3 * cgy_bin(a, 24)
    io = nint(sign(1.0, px)) ; jo = nint(sign(1.0, py))
    expected(ic,jc,a) = expected(ic,jc,a) + (1.0 - abs(px))*(1.0 - abs(py))*E0
    expected(ic+io,jc,a) = expected(ic+io,jc,a) + abs(px)*(1.0 - abs(py))*E0
    expected(ic,jc+jo,a) = expected(ic,jc+jo,a) + (1.0 - abs(px))*abs(py)*E0
    expected(ic+io,jc+jo,a) = expected(ic+io,jc+jo,a) + abs(px)*abs(py)*E0
  enddo
  got(:,:,:) = st%CS%En_restart_mode1(fx%G%isc:fx%G%iec, fx%G%jsc:fx%G%jec, :, 1) * J_per_int(fx)
  call check_near(error, max_diff(got, expected), 0.0, "the energy of every bin after the step", 0.0, 1.0e-12*E0)
  call check_near(error, total_energy(fx, st, 1, 1), 24.0*E0*1.0e10, "energy is conserved", 1.0e-13)
  call end_tides(fx, st)
end subroutine test_upwind_all_angles

!> With DT_ITIDES shorter than the time step, the propagation is subcycled, and the energy of a spike that travels
!! east is spread as the repeated upwind steps with the CFL number of the substep.
subroutine test_subcycles(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(it_state) :: st ! The model state and control structures
  real :: row(0:9), p ! A row of cells that are advected and the CFL number of a substep [nondim]
  integer :: ic, jc, n, i

  call setup_test(fx, st, "it_subcycle", [character(len=80) :: 'UNIFORM_TEST_CG = 3.0', &
                                          'INTERNAL_TIDE_UPWIND_1ST = True', 'DT_ITIDES = 2500.'])
  ic = fx%G%isc + 3 ; jc = fx%G%jsc + 3
  st%CS%En_restart_mode1(:,:,:,:) = 0.0
  call set_restart_En(fx, st, ic, jc, 1, 1, 1, 500.0)
  call do_step(fx, st, dt_prop_s)
  ! Four substeps of 2500 s each move the fraction p = 0.3 cgx / 4 across the face of a cell.
  p = 0.3 * cgx_bin(1, 24) / 4.0
  row(:) = 0.0 ; row(1) = 500.0
  do n=1,4
    do i=9,1,-1 ; row(i) = row(i) + p*row(i-1) - p*row(i) ; enddo
  enddo
  do i=0,3
    call check_near(error, st%CS%En_restart_mode1(ic+i-1,jc,1,1) * J_per_int(fx), row(i), &
                    "the energy "//to_string(i)//" cells downwind after the substeps", 1.0e-10, 1.0e-12)
  enddo
  call check_near(error, total_energy(fx, st, 1, 1), 500.0*1.0e10, "energy is conserved", 1.0e-13)
  call end_tides(fx, st)
end subroutine test_subcycles

!> One step of the default scheme, with PPM and minmod limiting, conserves the energy of an east-going blob, keeps it
!! positive and moves its center of mass by the CFL number.  The positive limiter and the simple second-order
!! reconstruction do the same.
subroutine test_ppm_blob(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(it_state) :: st ! The model state and control structures
  real :: profile(8) ! The energy of the blob in each of the columns [J m-2]
  real :: x0, x1, mass0, mass1, shift ! The centers of mass [nondim] and the masses [J m-2] before and after, and
                          ! the shift of the center of mass [nondim]
  real :: expected_shift ! The shift of the center of mass that is expected [nondim]
  integer :: n, i, j, ig, a

  profile(:) = [0.0, 0.0, 100.0, 200.0, 300.0, 200.0, 100.0, 0.0]
  expected_shift = 0.3 * cgx_bin(1, 24)
  do n=1,4
    select case (n)
      case (1) ; call setup_test(fx, st, "it_ppm_blob_1", [character(len=80) :: 'UNIFORM_TEST_CG = 3.0'])
      case (2) ; call setup_test(fx, st, "it_ppm_blob_2", [character(len=80) :: 'UNIFORM_TEST_CG = 3.0', &
                                                           'INTERNAL_TIDE_ADV_LIMITER = "POSITIVE"'])
      case (3) ; call setup_test(fx, st, "it_ppm_blob_3", [character(len=80) :: 'UNIFORM_TEST_CG = 3.0', &
                                                           'INTERNAL_TIDE_SIMPLE_2ND_PPM = True'])
      case default ; call setup_test(fx, st, "it_ppm_blob_4", [character(len=80) :: 'UNIFORM_TEST_CG = 3.0', &
                                          'INTERNAL_TIDE_VOLUME_BASED_CFL = True', 'USE_PPM_ANGULAR = True'])
    end select
    st%CS%En_restart_mode1(:,:,:,:) = 0.0
    do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isc,fx%G%iec
      ig = i + fx%G%idg_offset
      call set_restart_En(fx, st, i, j, 1, 1, 1, profile(ig))
    enddo ; enddo
    call do_step(fx, st, dt_prop_s)
    mass0 = 0.0 ; mass1 = 0.0 ; x0 = 0.0 ; x1 = 0.0
    j = fx%G%jsc + 2
    do i=fx%G%isc,fx%G%iec
      ig = i + fx%G%idg_offset
      mass0 = mass0 + profile(ig) ; x0 = x0 + real(ig)*profile(ig)
      mass1 = mass1 + st%CS%En_restart_mode1(i,j,1,1) * J_per_int(fx)
      x1 = x1 + real(ig)*st%CS%En_restart_mode1(i,j,1,1) * J_per_int(fx)
    enddo
    shift = x1/mass1 - x0/mass0
    call check_near(error, mass1, mass0, "the blob conserves energy, scheme "//to_string(n), 1.0e-13)
    call check(error, minval(st%CS%En_restart_mode1(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:,1)) >= 0.0, .true., &
               more="the blob stays positive, scheme "//to_string(n))
    call check_near(error, shift, expected_shift, "the center of mass moves by the CFL number, scheme "//to_string(n), &
                    0.0, 0.03)
    do a=2,24
      call check_near(error, maxval(abs(st%CS%En_restart_mode1(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,a,1))), 0.0, &
                      "no energy in other bins, scheme "//to_string(n), 0.0, 1.0e-6)
    enddo
    call end_tides(fx, st)
  enddo
end subroutine test_ppm_blob

!> A uniform field of northward-going waves is not changed in the interior, loses a fraction of the CFL number from
!! its southernmost row and gains it in its northernmost row at the first step, as the walls to the north and south
!! are closed, and keeps its total energy over many steps.  Waves going south do the opposite.
subroutine test_walls(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(it_state) :: st ! The model state and control structures
  real :: c, E0 ! The CFL number of the northward waves [nondim] and the energy in each bin [J m-2]
  integer :: k, n, a, i, jn, js

  call setup_test(fx, st, "it_walls", [character(len=80) :: 'UNIFORM_TEST_CG = 3.0'])
  E0 = 100.0 ; i = fx%G%isc + 2 ; js = fx%G%jsc ; jn = fx%G%jec
  do k=1,2
    a = merge(7, 19, k == 1) ! The bins that travel north and south
    st%CS%En_restart_mode1(:,:,:,:) = 0.0
    st%CS%En_restart_mode1(:,:,a,1) = E0 / J_per_int(fx)
    c = 0.3 * abs(cgy_bin(a, 24))
    call do_step(fx, st, dt_prop_s)
    call check_near(error, total_energy(fx, st, 1, 1), 64.0*1.0e10*E0, &
                    "one step conserves energy, bin "//to_string(a), 1.0e-13)
    call check_near(error, st%CS%En_restart_mode1(i,fx%G%jsc+3,a,1) * J_per_int(fx), E0, &
                    "the interior is unchanged, bin "//to_string(a), 1.0e-12)
    call check_near(error, st%CS%En_restart_mode1(i,js,a,1) * J_per_int(fx), merge(1.0 - c, 1.0 + c, k == 1) * E0, &
                    "the southernmost row after one step, bin "//to_string(a), 1.0e-12)
    call check_near(error, st%CS%En_restart_mode1(i,jn,a,1) * J_per_int(fx), merge(1.0 + c, 1.0 - c, k == 1) * E0, &
                    "the northernmost row after one step, bin "//to_string(a), 1.0e-12)
    do n=2,12 ; call do_step(fx, st, dt_prop_s) ; enddo
    call check_near(error, total_energy(fx, st, 1, 1), 64.0*1.0e10*E0, "12 steps conserve energy, bin "//to_string(a), &
                    1.0e-12)
    call check(error, minval(st%CS%En_restart_mode1(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:,1)) >= 0.0, .true., &
               more="the energy stays positive, bin "//to_string(a))
    ! The energy collects at the wall that the waves travel towards
    call check(error, st%CS%En_restart_mode1(i,merge(jn, js, k == 1),a,1) * J_per_int(fx) > 2.0*E0, .true., &
               more="the energy builds up at the far wall, bin "//to_string(a))
    call check(error, st%CS%En_restart_mode1(i,merge(js, jn, k == 1),a,1) * J_per_int(fx) < 0.5*E0, .true., &
               more="the energy is depleted at the near wall, bin "//to_string(a))
  enddo
  call end_tides(fx, st)
end subroutine test_walls

!> With INTERNAL_TIDES_FORCE_POS_EN the negative energy that roundoff can leave in a bin is set to zero in the
!! step, and without it the energy is left alone (no propagation, refraction or loss changes it here).
subroutine test_force_positive(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(it_state) :: st ! The model state and control structures
  integer :: k, ic, jc

  do k=1,2
    call setup_test(fx, st, "it_forcepos"//to_string(k), [ character(len=80) :: 'INTERNAL_TIDES_PROPAGATION = False', &
        'INTERNAL_TIDES_REFRACTION = False', 'INTERNAL_TIDES_FORCE_POS_EN = '//merge('True ', 'False', k == 1) ])
    ic = lidx(fx, 4) ; jc = ljdx(fx, 4)
    call set_uniform_En(fx, st, 10.0)
    call set_restart_En(fx, st, ic, jc, 3, 1, 1, -1.0e-3)
    call do_step(fx, st, dt_prop_s)
    if (k == 1) then
      call check_near(error, restart_En(st, ic, jc, 3, 1, 1) * J_per_int(fx), 0.0, "the negative energy is removed", &
                      0.0, 0.0)
    else
      call check_near(error, restart_En(st, ic, jc, 3, 1, 1) * J_per_int(fx), -1.0e-3, &
                      "the negative energy is kept without the option", 1.0e-12)
    endif
    call check_near(error, restart_En(st, ic, jc, 4, 1, 1) * J_per_int(fx), 10.0, "the neighboring bin is unchanged", &
                    1.0e-12)
    call check_near(error, restart_En(st, ic+1, jc, 3, 1, 1) * J_per_int(fx), 10.0, &
                    "the neighboring cell is unchanged", 1.0e-12)
    call end_tides(fx, st)
  enddo
end subroutine test_force_positive

!> The debugging option DEBUG only sums the energy and prints it, so the energy after a few steps of upwind
!! propagation is the same with and without it.
subroutine test_debug_sums(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(it_state) :: st ! The model state and control structures
  real, allocatable :: En0(:,:,:) ! The energy without the debugging option [H Z2 T-2 ~> m3 s-2 or J m-2]
  integer :: k, n

  do k=1,2
    call setup_test(fx, st, "it_debug"//to_string(k), [ character(len=80) :: 'UNIFORM_TEST_CG = 3.0', &
        'DEBUG = '//merge('True ', 'False', k == 2) ])
    st%CS%En_restart_mode1(:,:,:,:) = 0.0
    st%CS%En_restart_mode1(lidx(fx, 4),ljdx(fx, 4),7,1) = 100.0 / J_per_int(fx)
    st%CS%En_restart_mode1(lidx(fx, 4),ljdx(fx, 4),1,1) = 50.0 / J_per_int(fx)
    do n=1,3 ; call do_step(fx, st, dt_prop_s) ; enddo
    if (k == 1) then
      allocate(En0(size(st%CS%En_restart_mode1,1), size(st%CS%En_restart_mode1,2), size(st%CS%En_restart_mode1,3)))
      En0(:,:,:) = st%CS%En_restart_mode1(:,:,:,1)
      call check(error, maxval(abs(En0)) > 0.0, .true., more="the energy is not zero")
    else
      call check_near(error, maxval(abs(st%CS%En_restart_mode1(:,:,:,1) - En0(:,:,:))), 0.0, &
                      "debugging does not change the energy", 0.0, 0.0)
    endif
    call end_tides(fx, st)
  enddo
end subroutine test_debug_sums

!> Where f is larger than the tidal frequency the waves do not propagate, take no energy from the source, and are
!! turned by the critical latitude: the bins from 15 to 165 degrees are mirrored about the east-west axis for f > 0
!! and about the same axis, as seen from the other side, at f < 0.
subroutine test_evanescent(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(it_state) :: st ! The model state and control structures
  real, allocatable :: fB(:,:), f2B(:,:) ! The saved Coriolis parameters [T-1 ~> s-1] and [T-2 ~> s-2]
  real :: expected(24) ! The expected energy in each bin [J m-2]
  integer :: k, i, j, a

  call setup_test(fx, st, "it_evanescent", [ src_lines, [ character(len=80) :: 'UNIFORM_TEST_CG = 3.0' ] ])
  call save_coriolis(fx, fB, f2B)
  do k=1,2
    call set_coriolis(fx, merge(-1.0, 1.0, k == 2) * 1.5 * 2.0*pi/period_s, 0.0, 0.0)
    call set_uniform_En(fx, st, 10.0)
    call put_source(fx, st, 2000.0)
    call do_step(fx, st, 2000.0)
    expected(:) = 0.0
    if (k == 1) then
      expected([1, 13]) = 10.0 ; expected(14:24) = 20.0
    else
      expected([1, 13]) = 10.0 ; expected(2:12) = 20.0
    endif
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      call check_real_array(error, [(st%CS%En_restart_mode1(i,j,a,1) * J_per_int(fx), a=1,24)], expected, &
                            thr=1.0e-11, &
                            more="the bins at i="//to_string(i)//" j="//to_string(j)//", case "//to_string(k))
    enddo ; enddo
    call check_near(error, total_energy(fx, st, 1, 1), 64.0*1.0e10*240.0, "energy is conserved, case "//to_string(k), &
                    1.0e-13)
  enddo
  call restore_coriolis(fx, fB, f2B)
  call end_tides(fx, st)
end subroutine test_evanescent

! ----------------------------------------------------------------------------------------------------------------
!  Sources and losses
! ----------------------------------------------------------------------------------------------------------------

!> The input is spread over the bins, with the fraction 1 - q that is not dissipated locally, as dt (1 - q) TKE / 24
!! in each bin, or all in one bin if one angle is energized, can be limited to the first step, and goes into the bands
!! that are energized.
subroutine test_forcing(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(it_state) :: st ! The model state and control structures
  real :: q, dt_s ! The fraction that is dissipated locally [nondim] and the time step [s]
  integer :: ic, jc, a, n

  dt_s = 2000.0
  do n=1,4
    select case (n)
      case (1) ; call setup_test(fx, st, "it_force_1", [ prop_lines, src_lines ])
      case (2) ; call setup_test(fx, st, "it_force_2", [ prop_lines, src_lines, [ character(len=80) :: &
                                                         'INTERNAL_TIDE_ENERGIZED_ANGLE = 5' ] ])
      case (3) ; call setup_test(fx, st, "it_force_3", [ prop_lines, src_lines, [ character(len=80) :: &
                                                         'INTERNAL_TIDES_ONLY_INIT_FORCING = True' ] ])
      case default ; call setup_test(fx, st, "it_force_4", [ prop_lines, src_lines, [ character(len=80) :: &
                                                         'INTERNAL_TIDE_ENERGIZED_ANGLE = 99' ] ])
    end select
    ic = lidx(fx, 4) ; jc = ljdx(fx, 4) ; q = st%CS%q_itides
    st%CS%En_restart_mode1(:,:,:,:) = 0.0
    call put_source(fx, st, dt_s)
    call do_step(fx, st, dt_s)
    select case (n)
      case (1)
        do a=1,24
          call check_near(error, st%CS%En_restart_mode1(ic,jc,a,1) * J_per_int(fx), dt_s*(1.0 - q)/24.0, &
                          "the input to each bin, bin "//to_string(a), 1.0e-12)
        enddo
        call check_near(error, total_energy(fx, st, 1, 1), dt_s*(1.0 - q)*1.0e10, "the total input", 1.0e-12)
        call do_step(fx, st, dt_s)
        call check_near(error, total_energy(fx, st, 1, 1), 2.0*dt_s*(1.0 - q)*1.0e10, "the input of two steps", 1.0e-12)
      case (2)
        call check_near(error, st%CS%En_restart_mode1(ic,jc,5,1) * J_per_int(fx), dt_s*(1.0 - q), &
                        "all of the input goes to one bin", 1.0e-12)
        call check_near(error, total_energy(fx, st, 1, 1), dt_s*(1.0 - q)*1.0e10, "the total input to one bin", 1.0e-12)
      case (3)
        call do_step(fx, st, dt_s)
        call check_near(error, total_energy(fx, st, 1, 1), dt_s*(1.0 - q)*1.0e10, "the input only at the first step", &
                        1.0e-12)
      case default
        call check_near(error, total_energy(fx, st, 1, 1), 0.0, "no input to a bin that does not exist", 0.0)
    end select
    call end_tides(fx, st)
  enddo
end subroutine test_forcing

!> The restart fields hold the energy multiplied by 2**EN_RESTART_POWER, which is divided out of the energy that
!! the step starts with and put back at the end, so with no sources or sinks the restart is unchanged.
subroutine test_restart_power(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(it_state) :: st ! The model state and control structures

  call setup_test(fx, st, "it_restart_power", [ prop_lines, [ character(len=80) :: 'EN_RESTART_POWER = 2' ] ])
  call set_restart_En(fx, st, fx%G%isc + 1, fx%G%jsc + 1, 3, 1, 1, 80.0)
  call set_restart_En(fx, st, fx%G%isc + 2, fx%G%jsc + 2, 7, 1, 1, 8.0)
  call do_step(fx, st, 1000.0)
  call check_near(error, st%CS%En_restart_mode1(fx%G%isc+1,fx%G%jsc+1,3,1) * J_per_int(fx), 80.0, &
                  "the restart field is unchanged", 1.0e-14)
  call check_near(error, st%CS%En(fx%G%isc+2,fx%G%jsc+2,7,1,1) * J_per_int(fx), 2.0, &
                  "the energy is a quarter of the restart field", 1.0e-14)
  call end_tides(fx, st)
end subroutine test_restart_power

!> Background drag, which gives the implicit loss En / (1 + dt lambda), and quadratic drag, whose rate is
!! cd sqrt(u_tide^2 + E / D) / D from the tidal velocity and the energy of the mode, are applied to every bin the
!! same way and sum to the losses that are reported.  The quadratic drag is the same with the non-Boussinesq form.
subroutine test_decay_and_quad_drag(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(it_state) :: st ! The model state and control structures
  real, allocatable :: first(:,:,:) ! The energy after the step in the Boussinesq form [J m-2]
  real :: E0, lambda, dt_s, rho0, drag, E1, E2, leak, quad ! The initial energy [J m-2], rates [s-1], energies [J m-2]
                                                           ! and loss rates [W m-2]
  integer :: i, j, a, n

  call setup_test(fx, st, "it_decay_quad", [ prop_lines, [ character(len=80) :: &
      'INTERNAL_TIDE_BACKGROUND_DRAG = True', 'INTERNAL_TIDE_DECAY_RATE = 4.0e-6', 'INTERNAL_TIDE_QUAD_DRAG = True', &
      'CDRAG = 0.3', 'UTIDE = 0.04' ] ])
  E0 = 40.0 ; lambda = 4.0e-6 ; dt_s = 1.0e4 ; rho0 = fx%GV%Rho0 * fx%US%R_to_kg_m3
  allocate(first(fx%G%isc:fx%G%iec, fx%G%jsc:fx%G%jec, 24))
  ! The mode energy for the drag is that before the background drag, in m3 s-2: 24 E0 / rho0, over the depth of 1000 m
  drag = 0.3 * sqrt(0.04**2 + (24.0*E0/rho0)/1000.0) / 1000.0
  E1 = E0 / (1.0 + dt_s*lambda) ; E2 = E1 / (1.0 + dt_s*drag)
  leak = 24.0 * (E0 - E1) / dt_s ; quad = 24.0 * (E1 - E2) / dt_s

  do n=1,2
    call set_uniform_En(fx, st, E0)
    if (n == 2) then
      fx%GV%Boussinesq = .false. ; fx%GV%semi_Boussinesq = .false.
    endif
    call do_step(fx, st, dt_s)
    if (n == 2) then
      fx%GV%Boussinesq = .true. ; fx%GV%semi_Boussinesq = .true.
    endif
    do a=1,24
      call check_near(error, st%CS%En_restart_mode1(fx%G%isc+2,fx%G%jsc+3,a,1) * J_per_int(fx), E2, &
                      "the energy after the drags, bin "//to_string(a)//", case "//to_string(n), 1.0e-11)
    enddo
    i = fx%G%isc + 1 ; j = fx%G%jsc + 1
    call check_near(error, st%CS%tot_leak_loss(i,j) * W_per_int(fx), leak, "the loss to background drag, case "// &
                    to_string(n), 1.0e-11)
    call check_near(error, st%CS%tot_quad_loss(i,j) * W_per_int(fx), quad, "the loss to quadratic drag, case "// &
                    to_string(n), 1.0e-11)
    call check_near(error, st%CS%tot_allprocesses_loss(i,j) * W_per_int(fx), leak + quad, "the total loss, case "// &
                    to_string(n), 1.0e-11)
    call check_near(error, sum(st%CS%TKE_leak_loss(i,j,:,1,1)) * W_per_int(fx), leak, "the loss in the bins, case "// &
                    to_string(n), 1.0e-11)
    if (n == 1) first(:,:,:) = st%CS%En_restart_mode1(fx%G%isc:fx%G%iec, fx%G%jsc:fx%G%jec, :, 1)
    if (n == 2) call check_near(error, max_diff(first, st%CS%En_restart_mode1(fx%G%isc:fx%G%iec, &
                                fx%G%jsc:fx%G%jec, :, 1)), 0.0, "the non-Boussinesq form is the same", 0.0, &
                                1.0e-11 * E0 / J_per_int(fx))
  enddo
  call end_tides(fx, st)
end subroutine test_decay_and_quad_drag

!> The wave drag and wave breaking use the velocities of the mode, whose amplitude is found from the energy.  The
!! equations, in MKS units, are E = (rho/4) [ (U2/K2 + w2) + N2w2/w^2 ] W0^2 for waves at a frequency w with a
!! horizontal wavenumber K = w / cn and the integrals U2 of the horizontal and w2 of the vertical velocity structure
!! and N2w2 of the stratification times it, for a velocity of Ub = |u_bot| W0 / (sqrt(2) K) at the bottom, and a
!! velocity of Umax at its maximum.  The wave drag is an implicit loss with a rate of q F N Ub^2 / E and the
!! waves break if Umax / cn > 1, which gives En / Fr^2.
subroutine test_wave_drag_froude(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(it_state) :: st ! The model state and control structures
  real :: E0, dt_s, rho0, omega, cn, K, KE, PE, W0, Ub, Umax, Ltot, Fr2, expect, Nb_s ! The energy, time step, density,
                          ! frequency, wave speed, wavenumber, energies of the mode, velocity scales and the
                          ! loss rate in MKS units
  real :: U2, w2, N2w2, u_bot, u_max, fixed ! The integrals of the mode structure, and the roughness term in MKS units
  real :: conv ! The conversion of the roughness term to MKS units [kg m-2 R-1 Z-4 H L2 ~> 1]
  integer :: i, j, a, ig, n_break

  call setup_test(fx, st, "it_wave_froude", [ prop_lines(2:3), [ character(len=80) :: &
      'INTERNAL_TIDE_WAVE_DRAG = True', 'INTERNAL_TIDE_FROUDE_DRAG = True', 'GAMMA_ITIDES = 0.4' ] ], use_EOS=.true.)
  dt_s = 1.0e4 ; rho0 = fx%GV%Rho0 * fx%US%R_to_kg_m3 ; omega = 2.0*pi/period_s
  conv = fx%US%R_to_kg_m3 * fx%US%Z_to_m**4 / (fx%GV%H_to_m * fx%US%L_to_m**2)
  ! The energy is low in the west half of the domain and high in the east half
  do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    ig = i + fx%G%idg_offset
    do a=1,24 ; call set_restart_En(fx, st, i, j, a, 1, 1, merge(1.0, 2.0e5, ig <= 4)) ; enddo
  enddo ; enddo
  call do_step(fx, st, dt_s)

  n_break = 0
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    ig = i + fx%G%idg_offset
    E0 = merge(24.0, 24.0*2.0e5, ig <= 4)
    cn = st%CS%cp(i,j,1,1) * fx%US%L_T_to_m_s
    U2 = st%CS%int_U2(i,j,1) * fx%GV%H_to_m / fx%US%Z_to_m**2 ; w2 = st%CS%int_w2(i,j,1) * fx%GV%H_to_m
    N2w2 = st%CS%int_N2w2(i,j,1) * fx%GV%H_to_m * fx%US%s_to_T**2
    u_bot = st%CS%u_struct_bot(i,j,1) / fx%US%Z_to_m ; u_max = st%CS%u_struct_max(i,j,1) / fx%US%Z_to_m
    K = omega / cn
    KE = 0.25*rho0*(U2/K**2 + w2) ; PE = 0.25*rho0*N2w2/omega**2
    W0 = sqrt(E0 / (KE + PE))
    Ub = abs(W0 * u_bot / (sqrt(2.0)*K)) ; Umax = abs(W0 * u_max / (sqrt(2.0)*K))
    fixed = st%CS%TKE_itidal_loss_fixed(i,j) * conv
    Nb_s = st%Nb(i,j) * fx%US%s_to_T
    Ltot = st%CS%q_itides * fixed * Nb_s * Ub**2
    Fr2 = (Umax/cn)**2
    expect = (E0/24.0) / (1.0 + dt_s*Ltot/E0)
    if (Fr2 > 1.0) then ; expect = expect / Fr2 ; n_break = n_break + 1 ; endif
    do a=1,24,7
      call check_near(error, st%CS%En_restart_mode1(i,j,a,1) * J_per_int(fx), expect, "the energy at ig="// &
                      to_string(ig)//" j="//to_string(j)//", bin "//to_string(a), 1.0e-7)
    enddo
    call check_near(error, st%CS%tot_itidal_loss(i,j) * W_per_int(fx), &
                    24.0*(E0/24.0) / (1.0) * (1.0 - 1.0/(1.0 + dt_s*Ltot/E0)) / dt_s, &
                    "the loss to wave drag at ig="//to_string(ig)//" j="//to_string(j), 1.0e-7)
    call check_near(error, st%CS%cp(i,j,1,1) * fx%US%L_T_to_m_s, cn, "the phase speed is the wave speed at f = 0", &
                    1.0e-14)
  enddo ; enddo
  ! The wave breaking does not happen in the low energy half of the domain, and happens in the high energy half
  call check(error, n_break > 0, .true., more="some of the waves break")
  call check(error, n_break < 8*8, .true., more="some of the waves do not break")
  call end_tides(fx, st)
end subroutine test_wave_drag_froude

!> With all of the losses, a source and the debugging option, the energy that is put in minus the losses is the
!! change in the total energy.
subroutine test_budget(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(it_state) :: st ! The model state and control structures
  integer :: i, j, a, ig

  call setup_test(fx, st, "it_budget", [ src_lines, [ character(len=80) :: 'DEBUG = True', &
      'INTERNAL_TIDES_PROPAGATION = False', 'INTERNAL_TIDES_REFRACTION = False', &
      'INTERNAL_TIDE_WAVE_DRAG = True', 'INTERNAL_TIDE_FROUDE_DRAG = True', 'INTERNAL_TIDE_QUAD_DRAG = True', &
      'INTERNAL_TIDE_BACKGROUND_DRAG = True', 'INTERNAL_TIDE_RESIDUAL_DRAG = True', 'INTERNAL_TIDE_DECAY_RATE = 2e-6', &
      'CDRAG = 0.05', 'UTIDE = 0.03' ] ], use_EOS=.true.)
  do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    ig = i + fx%G%idg_offset
    do a=1,24 ; call set_restart_En(fx, st, i, j, a, 1, 1, merge(1.0, 2.0e5, ig <= 4)) ; enddo
  enddo ; enddo
  call put_source(fx, st, 1.0e4)
  call do_step(fx, st, 1.0e4)
  call check_near(error, st%CS%error_mode(1,1) / st%CS%En_ini_glo(1,1), 0.0, "the budget is closed", 0.0, 1.0e-10)
  call check(error, st%CS%En_ini_glo(1,1) > 0.0 .and. st%CS%TKE_input_glo_dt(1,1) > 0.0 .and. &
                    st%CS%TKE_leak_loss_glo_dt(1,1) > 0.0 .and. st%CS%TKE_quad_loss_glo_dt(1,1) > 0.0 .and. &
                    st%CS%TKE_itidal_loss_glo_dt(1,1) > 0.0 .and. st%CS%TKE_Froude_loss_glo_dt(1,1) > 0.0, .true., &
             more="each of the terms of the budget is used")
  call end_tides(fx, st)
end subroutine test_budget

!> At cells with partial reflection the energy that is lost on the slopes is the flux that crosses their faces times
!! the residual of the reflection and the transmission, so that for a uniform field of east-going waves of speed
!! cg cx the rate is 2 cg cx res / dx, and the energy is divided by 1 plus the rate times the time step.
subroutine test_slope_loss(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(it_state) :: st ! The model state and control structures
  real, allocatable :: a(:,:) ! A field on the global grid [various]
  real :: E0, rate ! The energy of the uniform field [J m-2] and the rate of the loss [s-1]
  integer :: c1(2), c2(2), c3(2) ! The cells with partial reflection and a cell without
  integer :: ni, nj

  call test_fixture_init(fx, "it_slope_size", it_lines())
  ni = fx%G%ieg - fx%G%isg + 1 ; nj = fx%G%jeg - fx%G%jsg + 1
  call test_fixture_end(fx)
  allocate(a(ni,nj), source=nullangle)
  a(4,4) = 0.5*pi ; a(6,6) = 0.5*pi
  call write_field_file("internal_tides_angle.nc", "refl_angle", a)
  a(:,:) = 1.0 ; a(4,4) = 0.6 ; a(6,6) = 0.7
  call write_field_file("internal_tides_pref.nc", "refl_pref", a)
  a(:,:) = 0.0 ; a(4,4) = 0.1 ; a(6,6) = 0.05
  call write_field_file("internal_tides_trans.nc", "trans", a)

  call setup_test(fx, st, "it_slope", [ character(len=80) :: 'UNIFORM_TEST_CG = 3.0', &
      'INTERNAL_TIDE_UPWIND_1ST = True', 'INTERNAL_TIDE_RESIDUAL_DRAG = True', 'INTTIDES_SLOPELOSS_BUG = False', &
      'REFL_ANGLE_FILE = "internal_tides_angle.nc"', 'REFL_PREF_FILE = "internal_tides_pref.nc"', &
      'TRANS_FILE = "internal_tides_trans.nc"' ])
  E0 = 100.0
  c1 = [lidx(fx, 4), ljdx(fx, 4)] ; c2 = [lidx(fx, 6), ljdx(fx, 6)] ; c3 = [lidx(fx, 2), ljdx(fx, 2)]
  st%CS%En_restart_mode1(:,:,:,:) = 0.0
  st%CS%En_restart_mode1(:,:,1,1) = E0 / J_per_int(fx)
  call do_step(fx, st, dt_prop_s)

  ! The east-going waves cross the two faces of a cell with the flux cg cx E dy and the area is dx dy, so the loss
  ! rate is the mass flux, with the residual of the reflection, 0.9 - 0.6 = 0.3 or 0.25 here.
  rate = 2.0 * cg_m_s * cgx_bin(1, 24) / dx_m
  call check_near(error, st%CS%En_restart_mode1(c1(1),c1(2),1,1) * J_per_int(fx), E0 / (1.0 + dt_prop_s*rate*0.3), &
                  "the energy after the loss at the first slope", 1.0e-6)
  call check_near(error, st%CS%En_restart_mode1(c2(1),c2(2),1,1) * J_per_int(fx), E0 / (1.0 + dt_prop_s*rate*0.25), &
                  "the energy after the loss at the second slope", 1.0e-6)
  call check_near(error, st%CS%En_restart_mode1(c3(1),c3(2),1,1) * J_per_int(fx), E0, "no loss away from slopes", &
                  1.0e-12)
  call check_near(error, st%CS%tot_residual_loss(c1(1),c1(2)) * W_per_int(fx), &
                  E0 * (1.0 - 1.0/(1.0 + dt_prop_s*rate*0.3)) / dt_prop_s, "the loss that is reported", 1.0e-6)
  call check_near(error, st%CS%tot_residual_loss(c3(1),c3(2)), 0.0, "no loss reported away from slopes", 0.0)
  call end_tides(fx, st)
  call remove_files(written_files(2:))
end subroutine test_slope_loss

!> With two frequency bands and five modes the input is shared out with the fractions of the bands, and each band and
!! mode is propagated on its own with its energy conserved.
subroutine test_multi_band(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(it_state) :: st ! The model state and control structures
  real :: q, dt_s, frac(2,5) ! The local dissipation fraction [nondim], the time step [s] and the fractions [nondim]
  integer :: ic, jc, fr, m

  call test_fixture_init(fx, "it_multi", it_lines([ src_lines, [ character(len=80) :: 'UNIFORM_TEST_CG = 3.0', &
      'INTERNAL_TIDE_UPWIND_1ST = True', &
      'ENERGY_FRACTION_PER_MODE = "0.7 0.3 0.2 0.1 0.05", "0.5 0.25 0.15 0.1 0.06"' ] ], nfreq=2, nmode=5, &
      periods="44712., 43200."))
  call write_h2(fx, 400.0)
  call init_state(fx, st, .false., 200.0)
  call init_tides(fx, st, .true.)
  dt_s = dt_prop_s ; q = st%CS%q_itides ; ic = lidx(fx, 4) ; jc = ljdx(fx, 4)
  frac(:,:) = reshape([0.7, 0.5, 0.3, 0.25, 0.2, 0.15, 0.1, 0.1, 0.05, 0.06], [2,5])
  call put_source(fx, st, dt_s)
  call do_step(fx, st, dt_s)
  do m=1,5 ; do fr=1,2
    call check_near(error, total_energy(fx, st, fr, m), dt_s*(1.0 - q)*frac(fr,m)*1.0e10, &
                    "the input to band "//to_string(fr)//", mode "//to_string(m), 1.0e-12)
  enddo ; enddo
  call end_tides(fx, st)
end subroutine test_multi_band

! ----------------------------------------------------------------------------------------------------------------
!  Diffusivities
! ----------------------------------------------------------------------------------------------------------------

!> The diffusivity from each loss mechanism in a layer is the mixing efficiency times the energy lost times the
!! conversion TKE_to_Kd (limited by MAX_TKE_TO_KD) times the profile of the mechanism times the layer thickness.  The
!! profiles are N2 for background drag, N for wave breaking, the St Laurent profile for wave drag and for the slopes
!! (with different scales) and a bottom layer for quadratic drag.  The diffusivities at interfaces are averages of those
!! of the layers on either side, and layers that are thinner than the limit have no diffusivity.  All the expected
!! values are calculated in MKS units.
subroutine test_lowmode_diffusivity(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(it_state) :: st ! The model state and control structures
  real, allocatable :: h(:,:,:)  ! Layer thicknesses [H ~> m or kg m-2]
  real, allocatable :: N2_lay(:,:), N2_int(:,:), TKE_to_Kd(:,:) ! Stratification [T-2 ~> s-2] and the conversion
                          ! from TKE to diffusivity [T2 Z-1 ~> s2 m-1]
  real, allocatable :: Kd(:,:,:) ! The interface diffusivity of each mechanism, in the order leak, quad, wave, Froude
                          ! and slope [H Z T-1 ~> m2 s-1]
  real, allocatable :: Kd_lay(:,:), Kd_int(:,:) ! Total diffusivities [H Z T-1 ~> m2 s-1]
  real, allocatable :: prof(:,:,:) ! The profiles, in the order leak, quad, wave, Froude and slope [H-1 ~> m-1]
  real, allocatable :: h_bot(:) ! The thickness of the bottom boundary layer [H ~> m or kg m-2]
  integer, allocatable :: k_bot(:) ! The top layer of the bottom boundary layer
  real :: dz(5), N2(5), t2k(5), tkeW(5) ! Layer thicknesses [m], N2 [s-2], TKE_to_Kd [s2 m-1], TKE losses [W m-2]
  real :: frac(5,5) ! The fraction of each profile that is in each layer [nondim]
  real :: lay_exp(5,5), int_exp(6,5) ! The expected diffusivities of each mechanism in layers and interfaces [m2 s-1]
  real :: eff, rho0, kdmax_mks, loss_conv, kd_conv, thick_lim ! The mixing efficiency [nondim], density [kg m-3],
                          ! a limit on the diffusivity [m2 s-1], and conversions from MKS to internal units
  real :: sum_lay(5), sum_int(6) ! The expected total diffusivities [m2 s-1]
  type(shared_grid_copy) :: gcopy ! The copy of the shared grids that is restored at the end
  integer :: i, j, k, m, n

  call setup_test(fx, st, "it_lowmode_kd", [character(len=80) :: 'INTERNAL_TIDE_BACKGROUND_DRAG = True', &
      'INTERNAL_TIDE_WAVE_DRAG = True', 'INTERNAL_TIDE_FROUDE_DRAG = True', 'INTERNAL_TIDE_QUAD_DRAG = True', &
      'INTERNAL_TIDE_RESIDUAL_DRAG = True', 'INTERNAL_TIDES_UPDATE_KD = True', 'MAX_TKE_TO_KD = 10.', &
      'MINTHICK_TKE_TO_KD = 1.', 'DEBUG = True', 'INT_TIDE_DECAY_SCALE = 300.', 'INT_TIDE_DECAY_SCALE_SLOPES = 100.', &
      'ITIDES_MIXING_EFFIC = 0.2'])
  allocate(h(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5), N2_lay(fx%G%isd:fx%G%ied, 5), N2_int(fx%G%isd:fx%G%ied, 6))
  allocate(TKE_to_Kd(fx%G%isd:fx%G%ied, 5), Kd(fx%G%isd:fx%G%ied, 6, 5), prof(fx%G%isd:fx%G%ied, 5, 5))
  allocate(Kd_lay(fx%G%isd:fx%G%ied, 5), Kd_int(fx%G%isd:fx%G%ied, 6))
  allocate(h_bot(fx%G%isd:fx%G%ied), k_bot(fx%G%isd:fx%G%ied))
  rho0 = fx%GV%Rho0 * fx%US%R_to_kg_m3 ; eff = 0.2
  dz = [100.0, 200.0, 300.0, 250.0, 150.0] ; N2 = [1.0, 2.0, 4.0, 3.0, 5.0] * 1.0e-5
  ! The conversion is above the limit of 10 s2 m-1 in the layers 2 and 4
  t2k = [5.0, 20.0, 5.0, 20.0, 5.0] ; tkeW = [1.0e-3, 2.0e-3, 3.0e-3, 4.0e-3, 5.0e-3] ! leak, quad, wave, Froude, slope
  kd_conv = fx%GV%m_to_H / fx%US%Z_to_m * fx%US%T_to_s ! from m2 s-1 to [H Z T-1]
  loss_conv = 1.0 / (rho0 * fx%GV%H_to_m * fx%US%Z_to_m**2 * fx%US%s_to_T**3) ! from W m-2 to [H Z2 T-3] in the
                                                                           ! Boussinesq case
  do k=1,5
    h(:,:,k) = dz(k) * fx%GV%m_to_H
    N2_lay(:,k) = N2(k) * fx%US%T_to_s**2 ; TKE_to_Kd(:,k) = t2k(k) * fx%US%Z_to_m * fx%US%s_to_T**2
  enddo
  N2_int(:,:) = 0.0
  h_bot(:) = 250.0 * fx%GV%m_to_H ; k_bot(:) = 4
  st%CS%tot_leak_loss(:,:) = tkeW(1) * loss_conv ; st%CS%tot_quad_loss(:,:) = tkeW(2) * loss_conv
  st%CS%tot_itidal_loss(:,:) = tkeW(3) * loss_conv ; st%CS%tot_Froude_loss(:,:) = tkeW(4) * loss_conv
  st%CS%tot_residual_loss(:,:) = tkeW(5) * loss_conv
  call profile_fractions(dz, N2, sum(dz), 300.0, 100.0, 250.0, frac)
  j = fx%G%jsc + 1

  do n=1,3
    ! Case 1 has no limit on the diffusivity, case 2 limits it to 0.01 m2 s-1, which some layers exceed, and in the
    ! case 3 the layers that are thinner than 150 m have no diffusivity.
    kdmax_mks = -1.0 ; thick_lim = 1.0
    if (n == 2) kdmax_mks = 0.01
    if (n == 3) thick_lim = 150.0
    st%CS%min_thick_layer_Kd = thick_lim * fx%GV%m_to_H
    lay_exp(:,:) = 0.0 ; int_exp(:,:) = 0.0
    do m=1,5 ; do k=1,5
      if (dz(k) >= thick_lim) lay_exp(k,m) = eff * (tkeW(m)/rho0) * min(t2k(k), 10.0) * frac(k,m)
    enddo ; enddo
    do m=1,5
      do k=1,6
        if (k > 1) int_exp(k,m) = 0.5*lay_exp(k-1,m)
        if (k < 6) int_exp(k,m) = int_exp(k,m) + 0.5*lay_exp(k,m)
      enddo
    enddo
    Kd_lay(:,:) = 0.0 ; Kd_int(:,:) = 0.0
    call get_lowmode_diffusivity(fx%G, fx%GV, h, st%tv, fx%US, h_bot, k_bot, j, N2_lay, N2_int, TKE_to_Kd, &
                                 kdmax_mks*kd_conv, st%CS, Kd(:,:,1), Kd(:,:,2), Kd(:,:,3), Kd(:,:,4), Kd(:,:,5), &
                                 Kd_lay, Kd_int, prof(:,:,1), prof(:,:,2), prof(:,:,3), prof(:,:,4), prof(:,:,5))
    i = fx%G%isc + 2
    do m=1,5
      call check_real_array(error, Kd(i,:,m) / kd_conv, int_exp(:,m), thr=1.0e-12*maxval(int_exp), &
                            more="the interface diffusivity of the mechanism "//to_string(m)//", case "//to_string(n))
      call check_real_array(error, prof(i,:,m) * fx%GV%m_to_H, frac(:,m) / dz, thr=1.0e-12/sum(dz), &
                            more="the profile of the mechanism "//to_string(m)//", case "//to_string(n))
      call check_near(error, sum(prof(i,:,m) * h(i,j,:)), 1.0, &
                      "the profile "//to_string(m)//" integrates to one, case "//to_string(n), 1.0e-12)
    enddo
    sum_lay(:) = 0.0 ; sum_int(:) = 0.0
    do m=1,5
      do k=1,5 ; sum_lay(k) = sum_lay(k) + merge(min(lay_exp(k,m), kdmax_mks), lay_exp(k,m), kdmax_mks >= 0.0) ; enddo
      do k=1,6 ; sum_int(k) = sum_int(k) + merge(min(int_exp(k,m), kdmax_mks), int_exp(k,m), kdmax_mks >= 0.0) ; enddo
    enddo
    call check_real_array(error, Kd_lay(i,:) / kd_conv, sum_lay, thr=1.0e-12*maxval(sum_lay), &
                          more="the total layer diffusivity, case "//to_string(n))
    if (kdmax_mks >= 0.0) then
      call check_real_array(error, Kd_int(i,:) / kd_conv, sum_int, thr=1.0e-12*maxval(sum_int), &
                            more="the total interface diffusivity, case "//to_string(n))
    else
      ! A production bug in get_lowmode_diffusivity (src/parameterizations/lateral/MOM_internal_tides.F90, lines
      ! 1891, 1906, 1921 and 1936): when there is no limit on the diffusivity
      ! the branches that should add the diffusivity of each mechanism to the total at the interfaces assign
      ! Kd_int(i,K) = Kd_int(i,K) instead, so that the total stays at its input value of 0.  This pins that value.
      call check_real_array(error, Kd_int(i,:), [0.0, 0.0, 0.0, 0.0, 0.0, 0.0], thr=0.0, &
                            more="the total interface diffusivity is not accumulated without a limit (bug), case "// &
                            to_string(n))
    endif
    ! The energy that is lost is what mixes the water column: the integral over depth of the layer diffusivity
    ! over TKE_to_Kd (without a limit) and the efficiency is the lost energy of the mechanisms that are not limited.
    if (n == 1) call check_near(error, sum(Kd_lay(i,:) / kd_conv), sum(sum_lay), "the sum over the layers", 1.0e-12)
  enddo
  ! Cells that are on land have no profile or diffusivity
  call save_shared_grid(fx, gcopy)
  fx%G%mask2dT(i,j) = 0.0
  call get_lowmode_diffusivity(fx%G, fx%GV, h, st%tv, fx%US, h_bot, k_bot, j, N2_lay, N2_int, TKE_to_Kd, &
                               -1.0, st%CS, Kd(:,:,1), Kd(:,:,2), Kd(:,:,3), Kd(:,:,4), Kd(:,:,5), &
                               Kd_lay, Kd_int, prof(:,:,1), prof(:,:,2), prof(:,:,3), prof(:,:,4), prof(:,:,5))
  call check_near(error, maxval(abs(prof(i,:,:))), 0.0, "no profiles on land", 0.0, 1.0e-300)
  call restore_shared_grid(fx, gcopy)
  call end_tides(fx, st)
end subroutine test_lowmode_diffusivity

!> The diagnostics that the driver requests are registered, and posting them, together with the use of the
!! equation of state for the mode structure, does not change the energy that the step ends with, so the energy is
!! the input of one step less the losses that the step reports.
subroutine test_diagnostics(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(it_state) :: st ! The model state and control structures
  real :: q, dt_s, E_in, E_end, loss ! The local dissipation fraction [nondim], the time step [s], and the energy input,
                          ! the energy at the end [J] and the energy loss [J]
  integer :: i, j

  call setup_test(fx, st, "it_diags", [ src_lines, [ character(len=80) :: &
      'INTERNAL_TIDES_PROPAGATION = False', 'INTERNAL_TIDES_REFRACTION = False', 'INTERNAL_TIDE_WAVE_DRAG = True', &
      'INTERNAL_TIDE_FROUDE_DRAG = True', 'INTERNAL_TIDE_QUAD_DRAG = True', 'INTERNAL_TIDE_BACKGROUND_DRAG = True', &
      'INTERNAL_TIDE_DECAY_RATE = 2e-6', 'INTERNAL_TIDE_RESIDUAL_DRAG = True', 'CDRAG = 0.05', 'UTIDE = 0.03' ] ], &
      use_EOS=.true.)
  call check(error, st%CS%id_tot_En > 0 .and. st%CS%id_tot_leak_loss > 0 .and. st%CS%id_tot_quad_loss > 0 .and. &
                    st%CS%id_tot_itidal_loss > 0 .and. st%CS%id_tot_Froude_loss > 0 .and. &
                    st%CS%id_tot_residual_loss > 0 .and. st%CS%id_tot_allprocesses_loss > 0, more="2-D diagnostics")
  call check(error, st%CS%id_En_mode(1,1) > 0 .and. st%CS%id_En_ang_mode(1,1) > 0 .and. &
                    st%CS%id_itidal_loss_mode(1,1) > 0 .and. st%CS%id_Ub_mode(1,1) > 0 .and. &
                    st%CS%id_cp_mode(1,1) > 0 .and. st%CS%id_itide_drag(1,1) > 0, more="diagnostics of the mode")
  call check(error, st%CS%id_Ustruct_mode(1) > 0 .and. st%CS%id_Wstruct_mode(1) > 0 .and. st%CS%id_int_w2_mode(1) > 0 &
                    .and. st%CS%id_int_U2_mode(1) > 0 .and. st%CS%id_int_N2w2_mode(1) > 0 .and. st%CS%id_cn(1) > 0, &
             more="diagnostics of the vertical structure")
  q = st%CS%q_itides ; dt_s = 1.0e4
  call put_source(fx, st, dt_s)
  call do_step(fx, st, dt_s)
  E_in = dt_s*(1.0 - q)*1.0e10
  E_end = total_energy(fx, st, 1, 1)
  loss = 0.0
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    loss = loss + dt_s * st%CS%tot_allprocesses_loss(i,j) * W_per_int(fx) * fx%G%areaT(i,j) * fx%US%L_to_m**2
  enddo ; enddo
  call check(error, loss > 0.0 .and. E_end > 0.0, more="the energy is lost and some remains")
  call check_near(error, E_end + loss, E_in, "the energy that remains plus the loss is the input", 1.0e-9)
  call end_tides(fx, st)
end subroutine test_diagnostics

!> The fractions of the water column integral of each of the vertical profiles that is in each layer, for the layers
!! of thickness dz [m] and squared buoyancy frequencies N2 [s-2]: background (N2), quadratic drag (bottom layer),
!! wave drag (St Laurent with scale hd), Froude (N) and slopes (St Laurent with scale hs), in this order.
subroutine profile_fractions(dz, N2, htot, hd, hs, hbbl, frac)
  real, intent(in)  :: dz(5)  !< The layer thicknesses [m]
  real, intent(in)  :: N2(5)  !< The squared buoyancy frequencies of the layers [s-2]
  real, intent(in)  :: htot   !< The total depth [m]
  real, intent(in)  :: hd     !< The decay scale for wave drag [m]
  real, intent(in)  :: hs     !< The decay scale for slopes [m]
  real, intent(in)  :: hbbl   !< The thickness of the bottom boundary layer [m]
  real, intent(out) :: frac(5,5) !< The fraction of each profile in each layer, for each profile [nondim]
  real :: z, remaining, s_d, s_s ! The depth of the center of a layer [m], the thickness of the bottom layer that is not
                                 ! yet used [m] and the sums of the St Laurent profiles [nondim]
  integer :: k

  ! Background drag, N2 profile
  frac(:,1) = N2 * dz / sum(N2 * dz)
  ! Quadratic drag, bottom boundary layer
  remaining = hbbl ; frac(:,2) = 0.0
  do k=5,1,-1
    frac(k,2) = min(dz(k), remaining) / hbbl ; remaining = remaining - min(dz(k), remaining)
  enddo
  ! Froude drag, N profile
  frac(:,4) = sqrt(N2) * dz / sum(sqrt(N2) * dz)
  ! St Laurent profiles, which are normalized
  z = 0.0 ; s_d = 0.0 ; s_s = 0.0
  do k=1,5
    z = z + 0.5*dz(k)
    frac(k,3) = exp(-(htot - z)/hd) * dz(k) ; frac(k,5) = exp(-(htot - z)/hs) * dz(k)
    z = z + 0.5*dz(k)
  enddo
  frac(:,3) = frac(:,3) / sum(frac(:,3)) ; frac(:,5) = frac(:,5) / sum(frac(:,5))
end subroutine profile_fractions

end module MOM_internal_tides_tests
