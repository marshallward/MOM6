! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the time steppers of the dynamical core: the unsplit RK3 scheme (MOM_dynamics_unsplit), the unsplit RK2
!! scheme (MOM_dynamics_unsplit_RK2) and the two split-explicit RK2 schemes (MOM_dynamics_split_RK2 and
!! MOM_dynamics_split_RK2b).
!!
!! Each stepper is set up with its own initialization routines, on the shared grid of the test fixture (8 x 6 x 5
!! cells of 100 km that are 1000 m deep, with periodic boundaries in x and walls to the north and south, set by the
!! driver) and with the components that the steppers call (continuity, Coriolis, pressure force, viscosities and, for
!! the split schemes, the barotropic solver) initialized from the same parameter file.  The thermodynamic state has no
!! equation of state, so the pressure force comes from the layer densities of the vertical grid.  The properties that
!! are checked do not depend on the details of the discretization, and are the same for all of the steppers:
!!  - A fluid at rest with flat interfaces and no forcing stays at rest, with unchanged thicknesses.
!!  - A uniform zonal wind stress on a resting fluid with no rotation, no horizontal gradients and no viscosity gives
!!    every column the velocity increment tau*dt/(rho0*h) in its top layer, and nothing below it.  With a vertical
!!    viscosity the layers below the top layer move, but the momentum of the whole column is still tau*dt/rho0.
!!  - The thickness equation is in flux form, so the volume of each layer is conserved to round-off, and the meridional
!!    velocity vanishes at the walls.
!!  - A state that is uniform in x stays uniform in x, with and without rotation.
!!  - The steppers agree with each other, to a loose tolerance, for a small internal wave over a short time.
!! All of the quantities that are checked are converted to MKS units, so a driver that runs the tests with dimensional
!! rescaling checks the dimensional consistency of the steppers.
module MOM_dynamics_tests

use MOM_ALE, only : ALE_CS
use MOM_domains, only : pass_var, pass_vector
use MOM_dynamics_split_RK2, only : MOM_dyn_split_RK2_CS, step_MOM_dyn_split_RK2
use MOM_dynamics_split_RK2, only : register_restarts_dyn_split_RK2, initialize_dyn_split_RK2, end_dyn_split_RK2
use MOM_dynamics_split_RK2b, only : MOM_dyn_split_RK2b_CS, step_MOM_dyn_split_RK2b
use MOM_dynamics_split_RK2b, only : register_restarts_dyn_split_RK2b, initialize_dyn_split_RK2b
use MOM_dynamics_split_RK2b, only : end_dyn_split_RK2b
use MOM_dynamics_unsplit, only : MOM_dyn_unsplit_CS, step_MOM_dyn_unsplit, register_restarts_dyn_unsplit
use MOM_dynamics_unsplit, only : initialize_dyn_unsplit, end_dyn_unsplit
use MOM_dynamics_unsplit_RK2, only : MOM_dyn_unsplit_RK2_CS, step_MOM_dyn_unsplit_RK2
use MOM_dynamics_unsplit_RK2, only : register_restarts_dyn_unsplit_RK2, initialize_dyn_unsplit_RK2
use MOM_dynamics_unsplit_RK2, only : end_dyn_unsplit_RK2
use MOM_forcing_type, only : mech_forcing
use MOM_get_input, only : directories
use MOM_grid, only : ocean_grid_type
use MOM_harmonic_analysis, only : harmonic_analysis_CS
use MOM_lateral_mixing_coeffs, only : VarMix_CS
use MOM_MEKE_types, only : MEKE_type
use MOM_open_boundary, only : ocean_OBC_type
use MOM_restart, only : MOM_restart_CS, restart_init, restart_end, determine_is_new_run
use MOM_set_visc, only : set_visc_init, set_visc_end, set_visc_CS
use MOM_stochastics, only : stochastic_CS
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real
use MOM_thickness_diffuse, only : thickness_diffuse_CS
use MOM_time_manager, only : set_calendar_type, GREGORIAN, set_time, time_type, operator(+)
use MOM_boundary_update, only : update_OBC_CS
use MOM_variables, only : thermo_var_ptrs, vertvisc_type, accel_diag_ptrs, cont_diag_ptrs, ocean_internal_state
use MOM_variables, only : porous_barrier_type
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

#include <MOM_memory.h>

public :: collect_unsplit_tests, collect_unsplit_RK2_tests, collect_split_RK2_tests, collect_split_RK2b_tests
public :: collect_compare_tests
public :: collect_unsplit_diag_tests, collect_unsplit_RK2_diag_tests, collect_split_RK2_diag_tests
public :: collect_split_RK2b_diag_tests

real, parameter :: dt_s = 300.0       !< The baroclinic time step of the tests [s]
real, parameter :: hm_uni = 200.0     !< The thickness of each of the five layers of the resting state [m]
real, parameter :: amp_rel = 0.02     !< The relative amplitude of the thickness perturbations [nondim]
real, parameter :: f_s1 = 1.0e-4      !< The Coriolis parameter of the tests on an f-plane [s-1]
real, parameter :: gp_m_s2 = 0.01     !< The reduced gravity at the interfaces between layers [m s-2]
real, parameter :: tau_pa = 0.1       !< The zonal wind stress of the wind tests [Pa]
!> The parameters that every test uses unless it sets them
character(len=40), parameter :: default_lines(5) = [ character(len=40) :: &
    'KV = 1.0e-3', 'HBBL = 10.0', 'HMIX_FIXED = 20.0', 'BOTTOMDRAGLAW = False', 'DT = 300.0' ]

!> The largest zonal velocity of test_volume for each stepper, as the steppers evolve the state, in MKS units [m s-1]
real, parameter :: ref_umax(4) = [0.90165435470605082, 0.90620699239853852, 0.87563454577997080, 0.89763855754586908]
!> The largest thickness change of test_volume for each stepper, as the steppers evolve the state [m]
real, parameter :: ref_hdev(4) = [4.6020061487253372, 4.3127612489838896, 4.2666239479647174, 4.2666239478035095]

integer :: cur_scheme = 1  !< The stepper that the tests of a driver use: 1 for unsplit, 2 for unsplit RK2, 3 for
                           !! split RK2 and 4 for split RK2b

!> The model state, control structures and arrays that a test of a stepper uses
type :: dyn_state
  integer :: scheme = 1                          !< The stepper: 1 unsplit, 2 unsplit RK2, 3 split RK2, 4 split RK2b
  type(MOM_dyn_unsplit_CS), pointer :: CS1 => NULL()     !< The control structure of the unsplit stepper
  type(MOM_dyn_unsplit_RK2_CS), pointer :: CS2 => NULL() !< The control structure of the unsplit RK2 stepper
  type(MOM_dyn_split_RK2_CS), pointer :: CS3 => NULL()   !< The control structure of the split RK2 stepper
  type(MOM_dyn_split_RK2b_CS), pointer :: CS4 => NULL()  !< The control structure of the split RK2b stepper
  type(MOM_restart_CS), pointer :: restart_CS => NULL()  !< The restart control structure
  type(set_visc_CS) :: svCS                      !< The control structure of the viscosity calculation
  type(vertvisc_type) :: visc                    !< The viscosities and boundary layer properties
  type(mech_forcing) :: forces                   !< The mechanical forcing
  type(thermo_var_ptrs) :: tv                    !< The thermodynamic state, which has no equation of state
  type(VarMix_CS) :: VarMix                      !< The variable mixing control structure, which is not used
  type(MEKE_type) :: MEKE                        !< The MEKE fields, which are not used
  type(stochastic_CS) :: STOCH                   !< The stochastic control structure, which is not used
  type(thickness_diffuse_CS) :: TD               !< The thickness diffusion control structure, which is not used
  type(porous_barrier_type) :: pbv               !< The porous barrier fractions, which are all one
  type(ocean_internal_state) :: MIS              !< The pointers to the model state
  type(accel_diag_ptrs) :: ADp                   !< The acceleration diagnostics
  type(cont_diag_ptrs) :: CDp                    !< The continuity diagnostics
  type(directories) :: dirs                      !< The directories, which are not used
  integer :: ntrunc = 0                          !< The number of velocity truncations
  type(ocean_OBC_type), pointer :: OBC => NULL() !< The open boundary conditions, of which there are none
  type(update_OBC_CS), pointer :: update_OBC_CSp => NULL() !< The open boundary updates, of which there are none
  type(ALE_CS), pointer :: ALE_CSp => NULL()     !< The ALE control structure, which is not used
  type(harmonic_analysis_CS), pointer :: HA_CSp => NULL() !< The harmonic analysis, which is not used
  real, pointer :: p_surf_begin(:,:) => NULL()   !< The surface pressure at the start of a step, which is not
                                                 !! associated [R L2 T-2 ~> Pa]
  real, pointer :: p_surf_end(:,:) => NULL()     !< The surface pressure at the end of a step, which is not
                                                 !! associated [R L2 T-2 ~> Pa]
  integer :: cont_stencil = 0                    !< The stencil of the continuity solver [nondim]
  integer :: dyn_h_stencil = 0                   !< The stencil of the thicknesses of the dynamics [nondim]
  logical :: calc_dtbt = .false.                 !< True if the barotropic time step is to be calculated
  logical :: started = .false.                   !< True if the stepper has been initialized
  integer :: nstep = 0                           !< The number of steps that have been taken
  real, allocatable :: Rlay_save(:)              !< The layer densities of the vertical grid, to restore [R ~> kg m-3]
  real, allocatable :: gp_save(:)                !< The reduced gravities of the vertical grid, to restore
                                                 !! [L2 Z-1 T-2 ~> m s-2]
  type(time_type) :: Time_local                  !< The model time at the end of the last step
  real, allocatable :: u(:,:,:)                  !< Zonal velocity [L T-1 ~> m s-1]
  real, allocatable :: v(:,:,:)                  !< Meridional velocity [L T-1 ~> m s-1]
  real, allocatable :: h(:,:,:)                  !< Layer thicknesses [H ~> m or kg m-2]
  real, allocatable :: uh(:,:,:)                 !< Zonal transports [H L2 T-1 ~> m3 s-1 or kg s-1]
  real, allocatable :: vh(:,:,:)                 !< Meridional transports [H L2 T-1 ~> m3 s-1 or kg s-1]
  real, allocatable :: uhtr(:,:,:)               !< Accumulated zonal transports [H L2 ~> m3 or kg]
  real, allocatable :: vhtr(:,:,:)               !< Accumulated meridional transports [H L2 ~> m3 or kg]
  real, allocatable :: eta(:,:)                  !< The free surface height from the initialization [H ~> m or kg m-2]
  real, allocatable :: eta_av(:,:)               !< The time-mean free surface height [H ~> m or kg m-2]
end type dyn_state

contains

!> Set the stepper that the tests of a driver use
subroutine set_scheme(n)
  integer, intent(in) :: n !< The stepper: 1 unsplit, 2 unsplit RK2, 3 split RK2, 4 split RK2b

  cur_scheme = n
end subroutine set_scheme

!> Collect the tests of the unsplit stepper
subroutine collect_unsplit_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  call set_scheme(1)
  call collect_tests(tests)
end subroutine collect_unsplit_tests

!> Collect the tests of the unsplit RK2 stepper
subroutine collect_unsplit_RK2_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  call set_scheme(2)
  call collect_tests(tests)
end subroutine collect_unsplit_RK2_tests

!> Collect the tests of the split RK2 stepper
subroutine collect_split_RK2_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  call set_scheme(3)
  call collect_tests(tests)
end subroutine collect_split_RK2_tests

!> Collect the tests of the split RK2b stepper
subroutine collect_split_RK2b_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  call set_scheme(4)
  call collect_tests(tests)
end subroutine collect_split_RK2b_tests

!> Collect the tests of the stepper that is selected by set_scheme
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("initialization and the state at the start", test_init), &
    new_unittest("a fluid at rest stays at rest", test_rest), &
    new_unittest("a wind stress accelerates the top layer of an inviscid column", test_wind), &
    new_unittest("a wind stress with viscosity gives the column the momentum of the stress", test_wind_visc), &
    new_unittest("layer volumes are conserved and the walls are closed", test_volume), &
    new_unittest("a state that is uniform in x stays uniform in x", test_zonal_symmetry), &
    new_unittest("a surface pressure gradient accelerates every layer", test_surface_pressure), &
    new_unittest("run time options do not change a column driven by wind", test_options) ]
end subroutine collect_tests

!> Collect the test of the diagnostics of the unsplit stepper
subroutine collect_unsplit_diag_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  call set_scheme(1)
  call collect_diag_tests(tests)
end subroutine collect_unsplit_diag_tests

!> Collect the test of the diagnostics of the unsplit RK2 stepper
subroutine collect_unsplit_RK2_diag_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  call set_scheme(2)
  call collect_diag_tests(tests)
end subroutine collect_unsplit_RK2_diag_tests

!> Collect the test of the diagnostics of the split RK2 stepper
subroutine collect_split_RK2_diag_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  call set_scheme(3)
  call collect_diag_tests(tests)
end subroutine collect_split_RK2_diag_tests

!> Collect the test of the diagnostics of the split RK2b stepper
subroutine collect_split_RK2b_diag_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  call set_scheme(4)
  call collect_diag_tests(tests)
end subroutine collect_split_RK2b_diag_tests

!> Collect the test of the diagnostics of the stepper that is selected by set_scheme
subroutine collect_diag_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("requested diagnostics do not change the evolved state", test_diags) ]
end subroutine collect_diag_tests

!> Collect the tests that compare the steppers with each other
subroutine collect_compare_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("the unsplit steppers agree for a small internal wave", test_compare_unsplit), &
    new_unittest("the split steppers agree with the unsplit stepper for a small internal wave", test_compare_split), &
    new_unittest("the split steppers agree for a wave with a barotropic part", test_compare_split_bt) ]
end subroutine collect_compare_tests

! ----------------------------------------------------------------------------------------------------------------
!  Helpers
! ----------------------------------------------------------------------------------------------------------------

!> Wrap a tracer point index into the computational domain, as the domain is periodic in x
integer function iw(G, i)
  type(ocean_grid_type), intent(in) :: G !< The grid
  integer,               intent(in) :: i !< An i-index, possibly in the halo

  iw = G%isc + modulo(i - G%isc, G%iec - G%isc + 1)
end function iw

!> Clamp a j-index to the computational domain, which gives a zero gradient in the halos beyond the walls
integer function jc(G, j)
  type(ocean_grid_type), intent(in) :: G !< The grid
  integer,               intent(in) :: j !< A j-index, possibly in the halo

  jc = min(max(j, G%jsc), G%jec)
end function jc

!> The thickness of a layer at a tracer point for a profile [m].  The profiles are 0, uniform; 1, an internal wave
!! in x, with the thicknesses of layers 1 and 2 changed in opposite directions, so the total depth is unchanged;
!! 2, an internal pattern in y that is uniform in x, which changes layers 1 and 2 in opposite directions; 3, the
!! internal wave of profile 1 and a barotropic wave in x that changes all of the layers by half as much in the same
!! direction.
real function h_prof(fx, kind, i, j, k)
  type(test_fixture_type), intent(in) :: fx   !< The model setup
  integer,                 intent(in) :: kind !< The profile
  integer,                 intent(in) :: i    !< The i-index
  integer,                 intent(in) :: j    !< The j-index
  integer,                 intent(in) :: k    !< The layer
  ! Local variables
  real :: pi2 ! Twice pi [nondim]
  real :: x, y ! The fractions of the domain from the western and southern edges [nondim]
  real :: sgn ! The sign of the change of layers 1 and 2, and zero below them [nondim]

  pi2 = 8.0 * atan(1.0)
  x = (real(iw(fx%G, i) - fx%G%isc) + 0.5) / real(fx%G%iec - fx%G%isc + 1)
  y = (real(jc(fx%G, j) - fx%G%jsc) + 0.5) / real(fx%G%jec - fx%G%jsc + 1)
  sgn = 0.0
  if (k == 1) sgn = 1.0
  if (k == 2) sgn = -1.0
  select case (kind)
    case (1) ; h_prof = hm_uni * (1.0 + sgn * amp_rel * cos(pi2 * x))
    case (2) ; h_prof = hm_uni * (1.0 + sgn * amp_rel * cos(0.5 * pi2 * y))
    case (3) ; h_prof = hm_uni * (1.0 + sgn * amp_rel * cos(pi2 * x) + 0.5 * amp_rel * cos(pi2 * x))
    case default ; h_prof = hm_uni
  end select
end function h_prof

!> Set the thicknesses of the state from a profile, in the halos as well as the computational domain
subroutine set_h(fx, st, kind)
  type(test_fixture_type), intent(in)    :: fx   !< The model setup
  type(dyn_state),         intent(inout) :: st   !< The state
  integer,                 intent(in)    :: kind !< The profile of h_prof
  integer :: i, j, k

  do k=1,fx%GV%ke ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    st%h(i,j,k) = h_prof(fx, kind, i, j, k) * fx%GV%m_to_H
  enddo ; enddo ; enddo
end subroutine set_h

!> Set the zonal velocity of the state to a wave in x, uniform with depth, with an amplitude in m s-1
subroutine set_u_wave(fx, st, amp)
  type(test_fixture_type), intent(in)    :: fx  !< The model setup
  type(dyn_state),         intent(inout) :: st  !< The state
  real,                    intent(in)    :: amp !< The amplitude of the velocity [m s-1]
  ! Local variables
  real :: x ! The fraction of the domain from the western edge to the face [nondim]
  integer :: i, j, k

  do k=1,fx%GV%ke ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%IsdB,fx%G%IedB
    x = real(iw(fx%G, i) - fx%G%isc + 1) / real(fx%G%iec - fx%G%isc + 1)
    st%u(i,j,k) = amp * cos(8.0 * atan(1.0) * x) * fx%US%m_s_to_L_T
  enddo ; enddo ; enddo
end subroutine set_u_wave

!> Set the Coriolis parameter on the grid to a constant [T-1 ~> s-1]
subroutine set_coriolis(G, f)
  type(ocean_grid_type), intent(inout) :: G !< The grid
  real,                  intent(in)    :: f !< The Coriolis parameter [T-1 ~> s-1]

  G%CoriolisBu(:,:) = f
  G%Coriolis2Bu(:,:) = f**2
end subroutine set_coriolis

!> True if any of the lines of MOM_input text sets the parameter with the given name
logical function sets_key(lines, key)
  character(len=*), intent(in) :: lines(:) !< Lines of MOM_input text
  character(len=*), intent(in) :: key      !< The name of a parameter, which is followed by " =" in a line
  integer :: n

  sets_key = .false.
  do n=1,size(lines)
    if (index(adjustl(lines(n)), trim(key)//' =') == 1) sets_key = .true.
  enddo
end function sets_key

!> Set up a test: open its parameters, register the viscosity calculation and allocate a resting state with uniform
!! layers of hm_uni.  The state can be changed before dyn_start initializes the stepper from it.
subroutine dyn_setup(fx, st, name, lines, scheme)
  type(test_fixture_type), target, intent(inout) :: fx     !< The model setup
  type(dyn_state),         target, intent(inout) :: st     !< The state, which is allocated here
  character(len=*),                intent(in)    :: name   !< The name of the test, used for its parameter file
  character(len=*),                intent(in)    :: lines(:) !< Lines of MOM_input text for the test
  integer,               optional, intent(in)    :: scheme !< The stepper, by default that of the driver
  ! Local variables
  character(len=100), allocatable :: all_lines(:) ! The lines of the test and the default lines it does not set
  logical :: new_run ! True if this is a new run, which it is
  integer :: n, isd, ied, jsd, jed, IsdB, IedB, JsdB, JedB, nz

  st%scheme = cur_scheme ; if (present(scheme)) st%scheme = scheme
  call set_calendar_type(GREGORIAN)
  allocate(all_lines(0))
  all_lines = [ character(len=100) :: lines ]
  do n=1,size(default_lines)
    if (.not.sets_key(lines, default_lines(n)(1:index(default_lines(n), ' ')-1))) &
      all_lines = [ all_lines, [ character(len=100) :: default_lines(n) ] ]
  enddo
  call test_fixture_init(fx, name, all_lines)
  ! The layers of the vertical grid all have the same density, so give them a reduced gravity at each interface.
  st%Rlay_save = fx%GV%Rlay ; st%gp_save = fx%GV%g_prime
  do n=2,fx%GV%ke
    fx%GV%g_prime(n) = gp_m_s2 * (fx%US%m_s_to_L_T**2 * fx%US%Z_to_m)
    fx%GV%Rlay(n) = fx%GV%Rlay(n-1) + fx%GV%g_prime(n) * (fx%GV%Rho0 / fx%GV%g_Earth)
  enddo
  call restart_init(fx%PF, st%restart_CS)
  new_run = determine_is_new_run('n', './', fx%G, st%restart_CS) ! This is a new run, not a restart
  nullify(st%OBC)
  call set_visc_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, st%visc, st%svCS, st%restart_CS, st%OBC)

  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed
  IsdB = fx%G%IsdB ; IedB = fx%G%IedB ; JsdB = fx%G%JsdB ; JedB = fx%G%JedB ; nz = fx%GV%ke
  allocate(st%u(IsdB:IedB,jsd:jed,nz), source=0.0)
  allocate(st%v(isd:ied,JsdB:JedB,nz), source=0.0)
  allocate(st%h(isd:ied,jsd:jed,nz), source=hm_uni*fx%GV%m_to_H)
  allocate(st%uh(IsdB:IedB,jsd:jed,nz), source=0.0)
  allocate(st%vh(isd:ied,JsdB:JedB,nz), source=0.0)
  allocate(st%uhtr(IsdB:IedB,jsd:jed,nz), source=0.0)
  allocate(st%vhtr(isd:ied,JsdB:JedB,nz), source=0.0)
  allocate(st%eta(isd:ied,jsd:jed), source=0.0)
  allocate(st%eta_av(isd:ied,jsd:jed), source=0.0)
  allocate(st%forces%taux(IsdB:IedB,jsd:jed), source=0.0)
  allocate(st%forces%tauy(isd:ied,JsdB:JedB), source=0.0)
  allocate(st%forces%ustar(isd:ied,jsd:jed), source=0.0)
  allocate(st%pbv%por_face_areaU(IsdB:IedB,jsd:jed,nz), source=1.0)
  allocate(st%pbv%por_face_areaV(isd:ied,JsdB:JedB,nz), source=1.0)
  allocate(st%pbv%por_layer_widthU(IsdB:IedB,jsd:jed,nz+1), source=1.0)
  allocate(st%pbv%por_layer_widthV(isd:ied,JsdB:JedB,nz+1), source=1.0)
  st%VarMix%use_variable_mixing = .false. ; st%VarMix%Resoln_scaled_Kh = .false.
  st%Time_local = fx%Time
  st%nstep = 0
end subroutine dyn_setup

!> Register the restart fields of the stepper and initialize it from the state, which is the starting point of the
!! time stepping, in the halos as well as the computational domain
subroutine dyn_start(fx, st)
  type(test_fixture_type), target, intent(inout) :: fx !< The model setup
  type(dyn_state),         target, intent(inout) :: st !< The state

  call pass_var(st%h, fx%G%Domain)
  call pass_vector(st%u, st%v, fx%G%Domain)
  select case (st%scheme)
    case (1)
      call register_restarts_dyn_unsplit(fx%G%HI, fx%GV, fx%PF, st%CS1)
      call initialize_dyn_unsplit(st%u, st%v, st%h, st%tv, fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, st%CS1, &
                                  st%ADp, st%CDp, st%MIS, st%OBC, st%update_OBC_CSp, st%ALE_CSp, st%svCS, st%visc, &
                                  st%dirs, st%ntrunc, st%cont_stencil, st%dyn_h_stencil)
    case (2)
      call register_restarts_dyn_unsplit_RK2(fx%G%HI, fx%GV, fx%PF, st%CS2)
      call initialize_dyn_unsplit_RK2(st%u, st%v, st%h, st%tv, fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, st%CS2, &
                                      st%ADp, st%CDp, st%MIS, st%OBC, st%update_OBC_CSp, st%ALE_CSp, st%svCS, &
                                      st%visc, st%dirs, st%ntrunc, st%cont_stencil, st%dyn_h_stencil)
    case (3)
      call register_restarts_dyn_split_RK2(fx%G%HI, fx%GV, fx%US, fx%PF, st%CS3, st%restart_CS, st%uh, st%vh)
      call initialize_dyn_split_RK2(st%u, st%v, st%h, st%tv, st%uh, st%vh, st%eta, fx%Time, fx%G, fx%GV, fx%US, &
                                    fx%PF, fx%diag, st%CS3, st%HA_CSp, st%restart_CS, dt_s*fx%US%s_to_T, st%ADp, &
                                    st%CDp, st%MIS, st%VarMix, st%MEKE, st%TD, st%OBC, st%update_OBC_CSp, &
                                    st%ALE_CSp, st%svCS, st%visc, st%dirs, st%ntrunc, st%pbv, st%calc_dtbt, &
                                    st%cont_stencil, st%dyn_h_stencil)
    case (4)
      call register_restarts_dyn_split_RK2b(fx%G%HI, fx%GV, fx%US, fx%PF, st%CS4, st%restart_CS, st%uh, st%vh)
      call initialize_dyn_split_RK2b(st%u, st%v, st%h, st%tv, st%uh, st%vh, st%eta, fx%Time, fx%G, fx%GV, fx%US, &
                                     fx%PF, fx%diag, st%CS4, st%HA_CSp, st%restart_CS, dt_s*fx%US%s_to_T, st%ADp, &
                                     st%CDp, st%MIS, st%VarMix, st%MEKE, st%TD, st%OBC, st%update_OBC_CSp, &
                                     st%ALE_CSp, st%svCS, st%visc, st%dirs, st%ntrunc, st%pbv, st%calc_dtbt, &
                                     st%cont_stencil, st%dyn_h_stencil)
  end select
  st%started = .true.
end subroutine dyn_start

!> Take a number of steps of the stepper, each of dt_s seconds
subroutine dyn_run(fx, st, nsteps)
  type(test_fixture_type), target, intent(inout) :: fx     !< The model setup
  type(dyn_state),         target, intent(inout) :: st     !< The state
  integer,                         intent(in)    :: nsteps !< The number of steps to take
  ! Local variables
  real :: dt ! The time step [T ~> s]
  integer :: n

  dt = dt_s * fx%US%s_to_T
  do n=1,nsteps
    st%nstep = st%nstep + 1
    st%Time_local = fx%Time + set_time(nint(real(st%nstep) * dt_s))
    select case (st%scheme)
      case (1)
        call step_MOM_dyn_unsplit(st%u, st%v, st%h, st%tv, st%visc, st%Time_local, dt, st%forces, st%p_surf_begin, &
                                  st%p_surf_end, st%uh, st%vh, st%uhtr, st%vhtr, st%eta_av, fx%G, fx%GV, fx%US, &
                                  st%CS1, st%VarMix, st%MEKE, st%pbv, st%STOCH)
      case (2)
        call step_MOM_dyn_unsplit_RK2(st%u, st%v, st%h, st%tv, st%visc, st%Time_local, dt, st%forces, &
                                      st%p_surf_begin, st%p_surf_end, st%uh, st%vh, st%uhtr, st%vhtr, st%eta_av, &
                                      fx%G, fx%GV, fx%US, st%CS2, st%VarMix, st%MEKE, st%pbv, st%STOCH)
      case (3)
        call step_MOM_dyn_split_RK2(st%u, st%v, st%h, st%tv, st%visc, st%Time_local, dt, st%forces, &
                                    st%p_surf_begin, st%p_surf_end, st%uh, st%vh, st%uhtr, st%vhtr, st%eta_av, &
                                    fx%G, fx%GV, fx%US, st%CS3, st%calc_dtbt, st%VarMix, st%MEKE, st%TD, st%pbv, &
                                    st%STOCH)
      case (4)
        call step_MOM_dyn_split_RK2b(st%u, st%v, st%h, st%tv, st%visc, st%Time_local, dt, st%forces, &
                                     st%p_surf_begin, st%p_surf_end, st%uh, st%vh, st%uhtr, st%vhtr, st%eta_av, &
                                     fx%G, fx%GV, fx%US, st%CS4, st%calc_dtbt, st%VarMix, st%MEKE, st%TD, st%pbv)
    end select
  enddo
end subroutine dyn_run

!> Release the stepper, the state and the parameters of a test
subroutine dyn_finish(fx, st)
  type(test_fixture_type), intent(inout) :: fx !< The model setup
  type(dyn_state),         intent(inout) :: st !< The state
  type(dyn_state) :: blank ! A state with nothing allocated, which is copied over the state to release it

  call set_coriolis(fx%G, 0.0) ! The shared grid has no rotation
  fx%GV%Rlay(:) = st%Rlay_save(:) ; fx%GV%g_prime(:) = st%gp_save(:)
  if (st%started) then
    select case (st%scheme)
      case (1) ; call end_dyn_unsplit(st%CS1)
      case (2) ; call end_dyn_unsplit_RK2(st%CS2)
      case (3) ; call end_dyn_split_RK2(st%CS3)
      case (4) ; call end_dyn_split_RK2b(st%CS4)
    end select
  endif
  call set_visc_end(st%visc, st%svCS)
  call restart_end(st%restart_CS)
  call test_fixture_end(fx)
  st = blank
end subroutine dyn_finish

!> The largest absolute value of the zonal velocity in the computational domain [m s-1]
real function umax_mks(fx, st)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(dyn_state),         intent(in) :: st !< The state
  integer :: i, j, k

  umax_mks = 0.0
  do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%IscB,fx%G%IecB
    umax_mks = max(umax_mks, abs(st%u(i,j,k)) * fx%US%L_T_to_m_s)
  enddo ; enddo ; enddo
end function umax_mks

!> The largest absolute value of the meridional velocity in the computational domain [m s-1]
real function vmax_mks(fx, st)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(dyn_state),         intent(in) :: st !< The state
  integer :: i, j, k

  vmax_mks = 0.0
  do k=1,fx%GV%ke ; do j=fx%G%JscB,fx%G%JecB ; do i=fx%G%isc,fx%G%iec
    vmax_mks = max(vmax_mks, abs(st%v(i,j,k)) * fx%US%L_T_to_m_s)
  enddo ; enddo ; enddo
end function vmax_mks

!> The largest difference of the layer thicknesses from the uniform thickness of the resting state [m]
real function hdev_mks(fx, st)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(dyn_state),         intent(in) :: st !< The state
  integer :: i, j, k

  hdev_mks = 0.0
  do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    hdev_mks = max(hdev_mks, abs(st%h(i,j,k) * fx%GV%H_to_m - hm_uni))
  enddo ; enddo ; enddo
end function hdev_mks

!> The volume of a layer of the state [m3]
real function layer_volume(fx, st, k)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(dyn_state),         intent(in) :: st !< The state
  integer,                 intent(in) :: k  !< The layer
  integer :: i, j

  layer_volume = 0.0
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    layer_volume = layer_volume + (st%h(i,j,k) * fx%GV%H_to_m) * (fx%G%areaT(i,j) * fx%US%L_to_m**2)
  enddo ; enddo
end function layer_volume

!> Set a uniform zonal wind stress [Pa] on the state
subroutine set_wind(fx, st, tau)
  type(test_fixture_type), intent(in)    :: fx  !< The model setup
  type(dyn_state),         intent(inout) :: st  !< The state
  real,                    intent(in)    :: tau !< The zonal stress [Pa]

  st%forces%taux(:,:) = tau * fx%US%Pa_to_RLZ_T2
  st%forces%tauy(:,:) = 0.0
  st%forces%ustar(:,:) = sqrt(abs(tau) / (fx%GV%Rho0 * fx%US%R_to_kg_m3)) * fx%US%m_s_to_L_T * fx%US%L_to_Z
end subroutine set_wind

! ----------------------------------------------------------------------------------------------------------------
!  Scenarios
! ----------------------------------------------------------------------------------------------------------------

!> Run a resting column under a uniform wind stress for one step, with the parameters of the lines, and return the
!! error of the velocity from the expected one and the largest meridional velocity.  With no viscosity the top layer
!! has the velocity tau*dt/(rho0*h) and the others none, and the thickness is unchanged because the flow is uniform
!! in x.  With a vertical viscosity the thickness-weighted sum of the velocities is tau*dt/rho0 instead.
subroutine wind_scenario(name, lines, visc_on, err_top, err_below, err_mom, v_err, h_err, err_bc)
  character(len=*),        intent(in)  :: name      !< The name of the test, used for its parameter file
  character(len=*),        intent(in)  :: lines(:)  !< Lines of MOM_input text for the test
  logical,                 intent(in)  :: visc_on   !< If true, the viscosity is not set to zero
  real,                    intent(out) :: err_top   !< The largest difference of the top layer velocity from
                                                    !! the expected one, relative to it [nondim]
  real,                    intent(out) :: err_below !< The largest velocity below the top layer, relative
                                                    !! to the expected velocity of the top layer [nondim]
  real,                    intent(out) :: err_mom   !< The largest difference of the column momentum from
                                                    !! tau*dt/rho0, relative to it [nondim]
  real,                    intent(out) :: v_err     !< The largest meridional velocity [m s-1]
  real,                    intent(out) :: h_err     !< The largest change of a thickness [m]
  real,                    intent(out) :: err_bc    !< The largest difference of the velocities relative to
                                                    !! their thickness-weighted mean from those that the
                                                    !! inviscid column would have, relative to the top
                                                    !! layer velocity change [nondim]
  ! Local variables
  type(test_fixture_type), target :: fx ! The model setup
  type(dyn_state), target :: st ! The state
  real :: du ! The expected velocity change in the top layer [m s-1]
  real :: mom ! The momentum per unit area of a column divided by the density [m2 s-1]
  real :: ubar ! The thickness-weighted mean velocity of a column [m s-1]
  real :: dz_tot ! The total thickness of a column [m]
  integer :: i, j, k

  call dyn_setup(fx, st, name, [ character(len=100) :: lines, merge('KV = 1.0e-3', 'KV = 0.0   ', visc_on) ])
  call dyn_start(fx, st)
  call set_wind(fx, st, tau_pa)
  call dyn_run(fx, st, 1)
  du = tau_pa * dt_s / ((fx%GV%Rho0 * fx%US%R_to_kg_m3) * hm_uni)
  err_top = 0.0 ; err_below = 0.0 ; err_mom = 0.0 ; err_bc = 0.0
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%IscB,fx%G%IecB
    err_top = max(err_top, abs(st%u(i,j,1) * fx%US%L_T_to_m_s - du) / du)
    do k=2,fx%GV%ke
      err_below = max(err_below, abs(st%u(i,j,k) * fx%US%L_T_to_m_s) / du)
    enddo
    mom = 0.0
    do k=1,fx%GV%ke
      mom = mom + (st%u(i,j,k) * fx%US%L_T_to_m_s) * (st%h(i,j,k) * fx%GV%H_to_m)
    enddo
    err_mom = max(err_mom, abs(mom - tau_pa * dt_s / (fx%GV%Rho0 * fx%US%R_to_kg_m3)) / &
                           (tau_pa * dt_s / (fx%GV%Rho0 * fx%US%R_to_kg_m3)))
    dz_tot = 0.0
    do k=1,fx%GV%ke ; dz_tot = dz_tot + st%h(i,j,k) * fx%GV%H_to_m ; enddo
    ubar = mom / dz_tot
    do k=1,fx%GV%ke
      err_bc = max(err_bc, abs((st%u(i,j,k) * fx%US%L_T_to_m_s - ubar) - &
                               du * (merge(1.0, 0.0, k==1) - (st%h(i,j,1) * fx%GV%H_to_m) / dz_tot)) / du)
    enddo
  enddo ; enddo
  v_err = vmax_mks(fx, st)
  h_err = hdev_mks(fx, st)
  call dyn_finish(fx, st)
end subroutine wind_scenario

! ----------------------------------------------------------------------------------------------------------------
!  Tests
! ----------------------------------------------------------------------------------------------------------------

!> Initialization sets the stencils, and the split steppers find the free surface height from the thicknesses
subroutine test_init(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dyn_state), target :: st ! The state
  integer :: i, j

  call dyn_setup(fx, st, "dyn_init", [ character(len=100) :: 'DEBUG = False' ])
  call dyn_start(fx, st)
  call check(error, st%cont_stencil >= 1, .true., more="the continuity solver has a stencil")
  call check(error, st%dyn_h_stencil >= st%cont_stencil, .true., &
             more="the stencil of the dynamics covers that of the continuity")
  if (st%scheme >= 3) then
    ! The layers fill the depth of the ocean, so the free surface of the Boussinesq equations is at z = 0.
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      call check_real(error, st%eta(i,j) * fx%GV%H_to_m, 0.0, thr=1.0e-9, more="free surface height from the layers")
    enddo ; enddo
    call check(error, st%calc_dtbt, .true., more="the barotropic time step is to be calculated")
  endif
  ! A second initialization of a control structure that is initialized is refused with a warning, without changes.
  call dyn_start_again(fx, st)
  call check(error, st%started, .true., more="the stepper is still set up after a second initialization")
  call dyn_finish(fx, st)
end subroutine test_init

!> Call the initialization routines of the stepper a second time, which they refuse
subroutine dyn_start_again(fx, st)
  type(test_fixture_type), target, intent(inout) :: fx !< The model setup
  type(dyn_state),         target, intent(inout) :: st !< The state

  select case (st%scheme)
    case (1)
      call register_restarts_dyn_unsplit(fx%G%HI, fx%GV, fx%PF, st%CS1)
      call initialize_dyn_unsplit(st%u, st%v, st%h, st%tv, fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, st%CS1, &
                                  st%ADp, st%CDp, st%MIS, st%OBC, st%update_OBC_CSp, st%ALE_CSp, st%svCS, st%visc, &
                                  st%dirs, st%ntrunc, st%cont_stencil, st%dyn_h_stencil)
    case (2)
      call register_restarts_dyn_unsplit_RK2(fx%G%HI, fx%GV, fx%PF, st%CS2)
      call initialize_dyn_unsplit_RK2(st%u, st%v, st%h, st%tv, fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, st%CS2, &
                                      st%ADp, st%CDp, st%MIS, st%OBC, st%update_OBC_CSp, st%ALE_CSp, st%svCS, &
                                      st%visc, st%dirs, st%ntrunc, st%cont_stencil, st%dyn_h_stencil)
    case (3)
      call register_restarts_dyn_split_RK2(fx%G%HI, fx%GV, fx%US, fx%PF, st%CS3, st%restart_CS, st%uh, st%vh)
      call initialize_dyn_split_RK2(st%u, st%v, st%h, st%tv, st%uh, st%vh, st%eta, fx%Time, fx%G, fx%GV, fx%US, &
                                    fx%PF, fx%diag, st%CS3, st%HA_CSp, st%restart_CS, dt_s*fx%US%s_to_T, st%ADp, &
                                    st%CDp, st%MIS, st%VarMix, st%MEKE, st%TD, st%OBC, st%update_OBC_CSp, &
                                    st%ALE_CSp, st%svCS, st%visc, st%dirs, st%ntrunc, st%pbv, st%calc_dtbt, &
                                    st%cont_stencil, st%dyn_h_stencil)
    case (4)
      call register_restarts_dyn_split_RK2b(fx%G%HI, fx%GV, fx%US, fx%PF, st%CS4, st%restart_CS, st%uh, st%vh)
      call initialize_dyn_split_RK2b(st%u, st%v, st%h, st%tv, st%uh, st%vh, st%eta, fx%Time, fx%G, fx%GV, fx%US, &
                                     fx%PF, fx%diag, st%CS4, st%HA_CSp, st%restart_CS, dt_s*fx%US%s_to_T, st%ADp, &
                                     st%CDp, st%MIS, st%VarMix, st%MEKE, st%TD, st%OBC, st%update_OBC_CSp, &
                                     st%ALE_CSp, st%svCS, st%visc, st%dirs, st%ntrunc, st%pbv, st%calc_dtbt, &
                                     st%cont_stencil, st%dyn_h_stencil)
  end select
end subroutine dyn_start_again

!> A fluid at rest with flat interfaces, no rotation and no forcing has no pressure force, so it stays at rest, and
!! the accumulated transports vanish.  The free surface is at z = 0 because the layers fill the depth.
subroutine test_rest(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dyn_state), target :: st ! The state
  integer :: i, j

  call dyn_setup(fx, st, "dyn_rest", [ character(len=100) :: 'DEBUG = False' ])
  call dyn_start(fx, st)
  call dyn_run(fx, st, 3)
  call check_real(error, umax_mks(fx, st), 0.0, thr=1.0e-14, more="zonal velocity of a fluid at rest")
  call check_real(error, vmax_mks(fx, st), 0.0, thr=1.0e-14, more="meridional velocity of a fluid at rest")
  call check_real(error, hdev_mks(fx, st), 0.0, thr=1.0e-9, more="thickness of a fluid at rest")
  call check_real(error, maxval(abs(st%uhtr(fx%G%IscB:fx%G%IecB,fx%G%jsc:fx%G%jec,:))) * fx%GV%H_to_m * &
                  fx%US%L_to_m**2, 0.0, thr=1.0e-6, more="accumulated zonal transport of a fluid at rest")
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real(error, st%eta_av(i,j) * fx%GV%H_to_m, 0.0, thr=1.0e-9, &
                    more="free surface height of a fluid at rest")
  enddo ; enddo
  call dyn_finish(fx, st)
end subroutine test_rest

!> With no viscosity, the wind stress changes the velocity of the top layer only, by tau*dt/(rho0*h), uniformly
!! in x and without a meridional velocity or a change of thickness.  The split RK2b stepper returns the baroclinic
!! velocities at the end of the step, but a mean over the step for the barotropic velocity (the vertical mean), so
!! for it only the velocities relative to the vertical mean, which are the same as those of the other steppers,
!! are compared, and the vertical mean is only required to be a positive fraction of its final value.
subroutine test_wind(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: err_top, err_below, err_mom, v_err, h_err, err_bc ! The errors of the scenario

  call wind_scenario("dyn_wind", [ character(len=100) :: 'DEBUG = False' ], .false., &
                     err_top, err_below, err_mom, v_err, h_err, err_bc)
  call check_real(error, err_bc, 0.0, thr=1.0e-6, more="baroclinic velocities from the wind stress")
  if (cur_scheme /= 4) then
    call check_real(error, err_top, 0.0, thr=1.0e-6, more="top layer velocity change from the wind stress")
    call check_real(error, err_below, 0.0, thr=1.0e-6, more="velocity below the top layer without viscosity")
    call check_real(error, err_mom, 0.0, thr=1.0e-6, more="momentum of the column without viscosity")
  else
    call check(error, (err_mom > 0.0) .and. (err_mom < 0.9), .true., more="time-mean momentum of the column is " // &
               "a fraction of the final momentum")
  endif
  call check_real(error, v_err, 0.0, thr=1.0e-12, more="meridional velocity from a zonal wind stress")
  call check_real(error, h_err, 0.0, thr=1.0e-6, more="thickness change from a uniform zonal flow")
end subroutine test_wind

!> With a vertical viscosity and no bottom drag, the layers below the top move too, but the stress is still the only
!! source of momentum, so the thickness-weighted sum of the velocities is tau*dt/rho0.  The viscosity is too weak to
!! mix the column in one step, so the top layer still has most of the momentum.  The split RK2b stepper returns a
!! time-mean vertical mean velocity, so there only the baroclinic velocities are checked.
subroutine test_wind_visc(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: err_top, err_below, err_mom, v_err, h_err, err_bc ! The errors of the scenario

  call wind_scenario("dyn_wind_visc", [ character(len=100) :: 'DEBUG = False' ], .true., &
                     err_top, err_below, err_mom, v_err, h_err, err_bc)
  if (cur_scheme /= 4) then
    call check_real(error, err_mom, 0.0, thr=1.0e-4, more="momentum of the column with viscosity")
    call check_real(error, err_top, 0.0, thr=1.0e-3, more="top layer velocity change with weak viscosity")
  else
    call check_real(error, err_bc, 0.0, thr=1.0e-3, more="baroclinic velocities with weak viscosity")
  endif
  call check(error, err_below > 0.0, .true., more="viscosity moves the layers below the top layer")
  call check_real(error, v_err, 0.0, thr=1.0e-12, more="meridional velocity from a zonal wind stress with viscosity")
end subroutine test_wind_visc

!> An internal wave and a barotropic wave, with a zonal flow, evolve over several steps.  The thickness equation is
!! in flux form, so the volume of every layer is conserved to round-off, and there is no flow through the walls.
subroutine test_volume(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dyn_state), target :: st ! The state
  real :: vol0(5) ! The initial volumes of the layers [m3]
  integer :: k, i

  call dyn_setup(fx, st, "dyn_volume", [ character(len=100) :: 'DEBUG = False' ])
  call set_h(fx, st, 3)
  call set_u_wave(fx, st, 0.02)
  do k=1,fx%GV%ke ; vol0(k) = layer_volume(fx, st, k) ; enddo
  call dyn_start(fx, st)
  call dyn_run(fx, st, 5)
  do k=1,fx%GV%ke
    call check_real(error, layer_volume(fx, st, k), vol0(k), thr=1.0e-11*vol0(k), &
                    more="volume of layer "//char(ichar('0') + k))
  enddo
  ! The reference values are those of the steppers in their current form, which dimensional rescaling must not change.
  call check_real(error, umax_mks(fx, st), ref_umax(st%scheme), thr=1.0e-6*ref_umax(st%scheme), &
                  more="largest zonal velocity of the evolved state")
  call check_real(error, hdev_mks(fx, st), ref_hdev(st%scheme), thr=1.0e-6*ref_hdev(st%scheme), &
                  more="largest thickness change of the evolved state")
  call check(error, umax_mks(fx, st) > 1.0e-4, .true., more="the flow is not trivially zero")
  call check(error, hdev_mks(fx, st) > 0.1, .true., more="the thicknesses have evolved")
  do i=fx%G%isc,fx%G%iec
    call check_real(error, maxval(abs(st%v(i,fx%G%jsc-1,:))), 0.0, thr=0.0, more="no flow through the southern wall")
    call check_real(error, maxval(abs(st%v(i,fx%G%jec,:))), 0.0, thr=0.0, more="no flow through the northern wall")
  enddo
  call dyn_finish(fx, st)
end subroutine test_volume

!> A state that is uniform in x, with an internal pattern in y, develops meridional flow, and with rotation zonal
!! flow, but all of the fields stay uniform in x because the equations are the same in every column of x.
subroutine test_zonal_symmetry(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dyn_state), target :: st ! The state
  real :: f ! The Coriolis parameter [s-1]
  real :: dev_h, dev_u, dev_v ! The largest deviations from uniformity in x of the thickness, and the velocities [m]
  integer :: n, i, j, k

  do n=1,2
    f = 0.0 ; if (n == 2) f = f_s1
    call dyn_setup(fx, st, "dyn_zonal", [ character(len=100) :: 'DEBUG = False' ])
    call set_coriolis(fx%G, f * fx%US%T_to_s)
    call set_h(fx, st, 2)
    call dyn_start(fx, st)
    call dyn_run(fx, st, 4)
    dev_h = 0.0 ; dev_u = 0.0 ; dev_v = 0.0
    do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec
      do i=fx%G%isc,fx%G%iec
        dev_h = max(dev_h, abs(st%h(i,j,k) - st%h(fx%G%isc,j,k)) * fx%GV%H_to_m)
        dev_u = max(dev_u, abs(st%u(i,j,k) - st%u(fx%G%isc,j,k)) * fx%US%L_T_to_m_s)
        dev_v = max(dev_v, abs(st%v(i,j,k) - st%v(fx%G%isc,j,k)) * fx%US%L_T_to_m_s)
      enddo
    enddo ; enddo
    call check_real(error, dev_h, 0.0, thr=1.0e-9, more="thickness is uniform in x, f = "//char(ichar('0') + n - 1))
    call check_real(error, dev_u, 0.0, thr=1.0e-12, &
                    more="zonal velocity is uniform in x, f = "//char(ichar('0') + n - 1))
    call check_real(error, dev_v, 0.0, thr=1.0e-12, more="meridional velocity is uniform in x, f = "// &
                    char(ichar('0') + n - 1))
    call check(error, vmax_mks(fx, st) > 1.0e-6, .true., more="the pattern in y drives a meridional flow")
    if (n == 1) call check_real(error, umax_mks(fx, st), 0.0, thr=1.0e-12, more="no zonal flow without rotation")
    if (n == 2) call check(error, umax_mks(fx, st) > 1.0e-8, .true., &
                           more="rotation turns the flow to the zonal direction")
    call dyn_finish(fx, st)
  enddo
end subroutine test_zonal_symmetry

!> A surface pressure that increases linearly to the north gives every layer the acceleration -(dp/dy)/rho0 of the
!! Boussinesq pressure force, so after a step the meridional velocity at the interior faces is that times the time step.
!! The free surface responds to the flow within the step, with a correction of the order of the squared Courant number
!! of the surface gravity waves (up to 0.1 for the unsplit steppers), so the comparison has a tolerance of 10%.  With a
!! pressure that grows by 50% during the step, the acceleration must be larger than with the pressure at the start,
!! but at most twice as large.
subroutine test_surface_pressure(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dyn_state), target :: st ! The state
  real, parameter :: slope = 1.0e-3 ! The meridional gradient of the surface pressure at the start of the step [Pa m-1]
  real :: dv ! The expected meridional velocity at the start pressure [m s-1]
  real :: vmean ! The mean meridional velocity at the interior faces [m s-1]
  real :: r1, r2 ! The ratios of the mean meridional velocity to the one at the pressure at the start [nondim]
  real :: vdev ! The largest difference in the meridional velocity from that at the first point of a row [m s-1]
  integer :: i, j, n, nface
  real :: ramp ! The factor by which the pressure grows during the step [nondim]

  do n=1,2
    ramp = 1.0 ; if (n == 2) ramp = 1.5
    call dyn_setup(fx, st, "dyn_psurf", [ character(len=100) :: 'DEBUG = False' ])
    allocate(st%p_surf_begin(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed))
    allocate(st%p_surf_end(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed))
    do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
      st%p_surf_begin(i,j) = slope * (real(j - fx%G%jsc) * (fx%G%dyT(i,j) * fx%US%L_to_m)) * fx%US%Pa_to_RL2_T2
      st%p_surf_end(i,j) = ramp * st%p_surf_begin(i,j)
    enddo ; enddo
    call dyn_start(fx, st)
    call dyn_run(fx, st, 1)
    dv = -slope * dt_s / (fx%GV%Rho0 * fx%US%R_to_kg_m3)
    vmean = 0.0 ; nface = 0
    do j=fx%G%jsc,fx%G%jec-1 ; do i=fx%G%isc,fx%G%iec
      vmean = vmean + st%v(i,j,3) * fx%US%L_T_to_m_s ; nface = nface + 1
    enddo ; enddo
    vmean = vmean / real(nface)
    if (n == 1) then
      r1 = vmean / dv
      if (st%scheme < 4) then
        call check_real(error, r1, 1.0, thr=0.1, more="meridional velocity from a surface pressure gradient")
      else
        ! The split RK2b stepper returns a velocity that is filtered over the step, not the final velocity.
        call check(error, (r1 > 0.8) .and. (r1 < 1.4), .true., &
                   more="filtered meridional velocity from a pressure gradient")
      endif
    else
      r2 = vmean / dv
      call check(error, (r2 > r1 + 0.1) .and. (r2 < 2.0), .true., &
                 more="meridional velocity is larger when the surface pressure grows during the step")
    endif
    call check_real(error, umax_mks(fx, st), 0.0, thr=1.0e-12, &
                    more="no zonal velocity from a meridional pressure gradient")
    vdev = 0.0
    do i=fx%G%isc,fx%G%iec
      vdev = max(vdev, abs(st%v(i,fx%G%jsc,3) - st%v(fx%G%isc,fx%G%jsc,3)) * fx%US%L_T_to_m_s)
    enddo
    call check_real(error, vdev, 0.0, thr=1.0e-12, more="the meridional velocity is uniform in x")
    deallocate(st%p_surf_begin, st%p_surf_end)
    call dyn_finish(fx, st)
  enddo
end subroutine test_surface_pressure

!> Options that do not change a column driven by wind: debugging output, and for each stepper its own parameters.
!! The expected response is the same as in test_wind.
subroutine test_options(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  character(len=60) :: opts(3,5) ! The options to test, with up to three lines for each
  character(len=60) :: lines(3) ! The lines of one set of options
  real :: err_top, err_below, err_mom, v_err, h_err, err_bc ! The errors of the scenario
  integer :: n

  opts(:,:) = ' '
  select case (cur_scheme)
    case (1)
      opts(1,1) = 'DEBUG = True'
      opts(1,2) = 'UNSPLIT_DT_VISC_BUG = True'
      opts(1,3) = 'CALCULATE_SAL = False'
      opts(1,4) = 'CORIOLIS_SCHEME = "WENOVI5TH_PV_ENSTRO"'
    case (2)
      opts(1,1) = 'DEBUG = True'
      opts(1,2) = 'UNSPLIT_DT_VISC_BUG = True'
      opts(1,3) = 'BE = 0.8'
      opts(2,3) = 'BEGW = 0.2'
      opts(1,4) = 'CORIOLIS_SCHEME = "WENOVI5TH_PV_ENSTRO"'
    case (3)
      opts(1,1) = 'BT_ADJ_CORR_MASS_SRC = True'
      opts(1,2) = 'STORE_CORIOLIS_ACCEL = False'
      opts(1,3) = 'SPLIT_BOTTOM_STRESS = True'
    case (4)
      opts(1,1) = 'BT_ADJ_CORR_MASS_SRC = True'
      opts(1,2) = 'BT_USE_LAYER_FLUXES = False'
      opts(1,3) = 'SPLIT_BOTTOM_STRESS = True'
  end select
  do n=1,5
    lines(:) = opts(:,n)
    if (all(len_trim(lines) == 0)) cycle
    call wind_scenario("dyn_options", [ character(len=100) :: pack(lines, len_trim(lines) > 0) ], .false., &
                       err_top, err_below, err_mom, v_err, h_err, err_bc)
    call check_real(error, err_bc, 0.0, thr=1.0e-6, more="baroclinic velocities, options set "//char(ichar('0') + n))
    if (cur_scheme /= 4) &
      call check_real(error, err_top, 0.0, thr=1.0e-6, more="top layer velocity change, options set "// &
                      char(ichar('0') + n))
    call check_real(error, v_err, 0.0, thr=1.0e-12, &
                    more="meridional velocity, options set "//char(ichar('0') + n))
  enddo
end subroutine test_options

!> With the diagnostics of the stepper requested by the driver (which are posted with averaging set by the stepper),
!! the stepper evolves the state of test_volume to the same reference values as it does without diagnostics, and
!! the volume of each layer is still conserved.
subroutine test_diags(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dyn_state), target :: st ! The state
  real :: vol0(5) ! The initial volumes of the layers [m3]
  integer :: k

  call dyn_setup(fx, st, "dyn_diags", [ character(len=100) :: 'DEBUG = False' ])
  call set_h(fx, st, 3)
  call set_u_wave(fx, st, 0.02)
  do k=1,fx%GV%ke ; vol0(k) = layer_volume(fx, st, k) ; enddo
  call dyn_start(fx, st)
  call dyn_run(fx, st, 5)
  call check_real(error, umax_mks(fx, st), ref_umax(st%scheme), thr=1.0e-6*ref_umax(st%scheme), &
                  more="largest zonal velocity with diagnostics")
  call check_real(error, hdev_mks(fx, st), ref_hdev(st%scheme), thr=1.0e-6*ref_hdev(st%scheme), &
                  more="largest thickness change with diagnostics")
  do k=1,fx%GV%ke
    call check_real(error, layer_volume(fx, st, k), vol0(k), thr=1.0e-11*vol0(k), &
                    more="volume of layer "//char(ichar('0') + k)//" with diagnostics")
  enddo
  call dyn_finish(fx, st)
end subroutine test_diags

!> Take steps of a stepper from a state with a profile of the thicknesses and return the velocities in MKS units
subroutine evolve(scheme, kind, nsteps, name, ua, va, ha)
  integer,          intent(in)  :: scheme !< The stepper
  integer,          intent(in)  :: kind   !< The profile of the thicknesses
  integer,          intent(in)  :: nsteps !< The number of steps
  character(len=*), intent(in)  :: name   !< A name for the test
  real, allocatable, intent(out) :: ua(:,:,:) !< The zonal velocity [m s-1]
  real, allocatable, intent(out) :: va(:,:,:) !< The meridional velocity [m s-1]
  real, allocatable, intent(out) :: ha(:,:,:) !< The layer thicknesses [m]
  type(test_fixture_type), target :: fx ! The model setup
  type(dyn_state), target :: st ! The state

  call dyn_setup(fx, st, name, [ character(len=100) :: 'DEBUG = False' ], scheme)
  call set_h(fx, st, kind)
  call dyn_start(fx, st)
  call dyn_run(fx, st, nsteps)
  allocate(ua(fx%G%IscB:fx%G%IecB,fx%G%jsc:fx%G%jec,fx%GV%ke))
  allocate(va(fx%G%isc:fx%G%iec,fx%G%JscB:fx%G%JecB,fx%GV%ke))
  allocate(ha(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,fx%GV%ke))
  ua(:,:,:) = st%u(fx%G%IscB:fx%G%IecB,fx%G%jsc:fx%G%jec,:) * fx%US%L_T_to_m_s
  va(:,:,:) = st%v(fx%G%isc:fx%G%iec,fx%G%JscB:fx%G%JecB,:) * fx%US%L_T_to_m_s
  ha(:,:,:) = st%h(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:) * fx%GV%H_to_m
  call dyn_finish(fx, st)
end subroutine evolve

!> Compare the results of two steppers for an internal wave, with a relative tolerance on the velocity and thickness
subroutine compare_two(error, sa, sb, kind, tol, label)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  integer,          intent(in) :: sa    !< The first stepper
  integer,          intent(in) :: sb    !< The second stepper
  integer,          intent(in) :: kind  !< The profile of the thicknesses
  real,             intent(in) :: tol   !< The tolerance of the differences relative to the largest velocity [nondim]
  character(len=*), intent(in) :: label !< A label for the checks
  real, allocatable :: ua(:,:,:), va(:,:,:), ha(:,:,:) ! The results of the first stepper [m s-1] and [m]
  real, allocatable :: ub(:,:,:), vb(:,:,:), hb(:,:,:) ! The results of the second stepper [m s-1] and [m]
  real :: umax ! The largest zonal velocity [m s-1]

  call evolve(sa, kind, 2, "dyn_cmp_a", ua, va, ha)
  call evolve(sb, kind, 2, "dyn_cmp_b", ub, vb, hb)
  umax = maxval(abs(ua))
  call check(error, umax > 1.0e-6, .true., more=label//": the wave has a velocity")
  call check_real(error, maxval(abs(ua - ub)) / umax, 0.0, thr=tol, more=label//": zonal velocities agree")
  call check_real(error, maxval(abs(ha - hb)), 0.0, thr=1.0e-3*hm_uni*amp_rel, more=label//": thicknesses agree")
end subroutine compare_two

!> The two unsplit steppers, the RK3 and RK2 schemes, agree to 2% for an internal wave over 2 steps
subroutine test_compare_unsplit(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call compare_two(error, 1, 2, 1, 0.02, "unsplit RK3 and RK2")
end subroutine test_compare_unsplit

!> The split steppers agree with the unsplit RK2 stepper, to 5%, for an internal wave over 2 steps, and the split RK2b
!! stepper agrees with the split RK2 stepper to 15% (the velocity that it returns is filtered over the step)
subroutine test_compare_split(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call compare_two(error, 2, 3, 1, 0.05, "unsplit RK2 and split RK2")
  call compare_two(error, 3, 4, 1, 0.15, "split RK2 and split RK2b")
end subroutine test_compare_split

!> The split steppers agree with each other for a wave with a barotropic part, which the barotropic solver handles
subroutine test_compare_split_bt(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call compare_two(error, 3, 4, 3, 0.2, "split RK2 and split RK2b with a barotropic wave")
end subroutine test_compare_split_bt

end module MOM_dynamics_tests
