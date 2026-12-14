! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the split-explicit barotropic solver.
!!
!! The tests run on the shared grid of the test fixture, which a driver sets to an 8 x 6 x 5 Cartesian grid with
!! 100 km cells, 4 halo points and a flat bottom 1000 m below the mean sea level, with no rotation unless a test
!! sets the Coriolis parameter itself.  The grid is periodic in x and has walls to the north and south.  The tests
!! fill the halos of the state in the same way as the continuity solver tests: zonally periodic and with a zero
!! gradient across the walls.
!!
!! Expected values come from limiting cases and exact properties of the scheme:
!!  - The stable time step follows from the discrete gravity wave and inertial frequencies of the grid, and
!!    is rescaled by the documented factors (the safety fraction, the enhancement of the gravity and the number
!!    of Coriolis terms).
!!  - The weights of the layers at velocity points sum to 1, and are proportional to the layer thicknesses (or to
!!    their harmonic means or the weights that are provided) so that uniform columns give equal fractions.
!!  - A fluid at rest with a flat sea surface stays at rest, a uniform acceleration with no rotation accelerates
!!    the barotropic velocity uniformly (reduced by the viscous remnant if there is one), and a uniform change in
!!    the sea surface height that is imposed as a mass source is applied exactly.
!!  - A standing wave in a periodic domain, with a sea surface height of A*cos(kx), evolves with the
!!    forward-backward time stepping like the 2 x 2 recurrence
!!    a(n+1) = a(n) - dt*D*K*U(n+1/2), U(n+1) = U(n) + dt*g*K*a(n+1), where K = 2*sin(k*dx/2)/dx is the discrete
!!    wave number.  The tests compare the sea surface height, the velocity and the transport that btstep returns
!!    with a time-stepping of this recurrence, for the different weightings of the old and new velocities that
!!    BEBT and BT_PROJECT_VELOCITY select, and for the filter weights of the final sea surface height.
!!  - The domain integrated volume is conserved, and a flow on an f-plane in geostrophic balance stays steady.
!!  - A BT_cont_type that describes uniform open face areas gives the same answers as the face areas from the
!!    bottom depth, and the functions that find the transports from the velocities and back again are inverses.
!! Quantities are compared in MKS units where that matters, so a run with dimensional rescaling tests dimensional
!! consistency.
module MOM_barotropic_tests

use MOM_barotropic, only : barotropic_CS, barotropic_init, barotropic_end, btstep, btcalc, bt_mass_source, set_dtbt
use MOM_barotropic, only : register_barotropic_restarts, barotropic_get_tav
use MOM_barotropic, only : local_BT_cont_u_type, local_BT_cont_v_type
use MOM_barotropic, only : find_uhbt, find_duhbt_du, uhbt_to_ubt, find_vhbt, find_dvhbt_dv, vhbt_to_vbt
use MOM_diag_mediator, only : enable_averaging, disable_averaging
use MOM_forcing_type, only : mech_forcing
use MOM_grid, only : ocean_grid_type
use MOM_open_boundary, only : ocean_OBC_type, OBC_DIRECTION_E, OBC_DIRECTION_W, OBC_DIRECTION_N, OBC_DIRECTION_S
use MOM_restart, only : MOM_restart_CS, restart_init, restart_end, set_initialized
use MOM_time_manager, only : set_calendar_type, GREGORIAN
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end, shared_grid_copy
use MOM_test_fixture, only : save_shared_grid, restore_shared_grid, set_test_fplane
use MOM_testdrive_utils, only : check, check_real
use MOM_self_attr_load, only : SAL_CS, SAL_init, SAL_end
use MOM_variables, only : BT_cont_type, accel_diag_ptrs, dealloc_BT_cont_type, thermo_var_ptrs
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

#include <MOM_memory.h>

public :: collect_tests, standing_wave
! These are shared with the tests of the options of the solver.
public :: bt_state, init_bt, start_bt, set_eta, step_bt, end_bt, build_bt_obc, free_bt_obc, fill_BT_cont
public :: obc_specified, obc_rest, geostrophic, area_sum, eta_ref, wave_number, iw, wave_recurrence, filter_weight
public :: dt_s, dtbt_s, amp_m, f_s1, average_with_filter

real, parameter :: dt_s = 3000.0      !< The baroclinic time step used for the tests [s]
real, parameter :: dtbt_s = 300.0     !< The barotropic time step used for the tests, which is 10 steps per dt [s]
real, parameter :: amp_m = 0.5        !< The amplitude of the sea surface height anomalies of the tests [m]
real, parameter :: f_s1 = 1.0e-4      !< The Coriolis parameter of the tests on an f-plane [s-1]

!> The model state and control structure that a test of the barotropic solver uses
type :: bt_state
  type(shared_grid_copy) :: gcopy       !< A copy of the shared grid, which is restored when the test ends
  type(barotropic_CS) :: CS                 !< The barotropic control structure
  type(MOM_restart_CS), pointer :: restart_CS => NULL() !< The restart control structure
  type(BT_cont_type), pointer :: BT_cont => NULL()      !< The barotropic continuity information
  type(ocean_OBC_type), pointer :: OBC => NULL()        !< The open boundary structure, which is not associated
  type(accel_diag_ptrs), pointer :: ADp => NULL()       !< The acceleration diagnostics, none of which are used
  type(mech_forcing) :: forces              !< The mechanical forcing, with wind stresses of zero
  real, pointer :: eta_PF_start(:,:) => NULL()  !< Not associated, so eta_PF is constant [H ~> m or kg m-2]
  real, pointer :: taux_bot(:,:) => NULL()      !< Not associated, so there is no extra bottom stress
                                                !! [R L Z T-2 ~> Pa]
  real, pointer :: tauy_bot(:,:) => NULL()      !< Not associated, so there is no extra bottom stress
                                                !! [R L Z T-2 ~> Pa]
  real, pointer :: uh0(:,:,:) => NULL()         !< Not associated, so there are no reference transports
                                                !! [H L2 T-1 ~> m3 s-1 or kg s-1]
  real, pointer :: vh0(:,:,:) => NULL()         !< Not associated [H L2 T-1 ~> m3 s-1 or kg s-1]
  real, pointer :: u_uh0(:,:,:) => NULL()       !< Not associated [L T-1 ~> m s-1]
  real, pointer :: v_vh0(:,:,:) => NULL()       !< Not associated [L T-1 ~> m s-1]
  logical :: calc_dtbt = .false.            !< True if barotropic_init requests a new time step calculation
  logical :: ready = .false.                !< True if the solver has been initialized
  logical :: use_sal = .false.              !< True if the solver is given a self-attraction and loading structure
  type(SAL_CS) :: SAL                       !< The self-attraction and loading control structure
  type(thermo_var_ptrs) :: tv               !< The thermodynamic variables, which are not used
  real, allocatable :: u(:,:,:)             !< Zonal velocity [L T-1 ~> m s-1]
  real, allocatable :: v(:,:,:)             !< Meridional velocity [L T-1 ~> m s-1]
  real, allocatable :: h(:,:,:)             !< Layer thicknesses [H ~> m or kg m-2]
  real, allocatable :: pbce(:,:,:)          !< Pressure anomalies due to the sea surface height
                                            !! [L2 H-1 T-2 ~> m s-2 or m4 kg-1 s-2]
  real, allocatable :: bc_u(:,:,:)          !< Zonal baroclinic accelerations [L T-2 ~> m s-2]
  real, allocatable :: bc_v(:,:,:)          !< Meridional baroclinic accelerations [L T-2 ~> m s-2]
  real, allocatable :: vr_u(:,:,:)          !< Viscous remnant at u points [nondim]
  real, allocatable :: vr_v(:,:,:)          !< Viscous remnant at v points [nondim]
  real, allocatable :: Ucor(:,:,:)          !< Zonal velocities used for the Coriolis terms [L T-1 ~> m s-1]
  real, allocatable :: Vcor(:,:,:)          !< Meridional velocities used for the Coriolis terms [L T-1 ~> m s-1]
  real, allocatable :: acc_u(:,:,:)         !< Zonal accelerations from the barotropic solver [L T-2 ~> m s-2]
  real, allocatable :: acc_v(:,:,:)         !< Meridional accelerations from the barotropic solver [L T-2 ~> m s-2]
  real, allocatable :: eta(:,:)             !< Initial sea surface height anomaly [H ~> m or kg m-2]
  real, allocatable :: eta_PF(:,:)          !< Sea surface height that the input pressure force used
                                            !! [H ~> m or kg m-2]
  real, allocatable :: eta_out(:,:)         !< Final sea surface height anomaly [H ~> m or kg m-2]
  real, allocatable :: etaav(:,:)           !< Time-averaged sea surface height [H ~> m or kg m-2]
  real, allocatable :: SpV(:,:)             !< Column average specific volume [R-1 ~> m3 kg-1]
  real, allocatable :: uhbtav(:,:)          !< Time-averaged zonal transport [H L2 T-1 ~> m3 s-1 or kg s-1]
  real, allocatable :: vhbtav(:,:)          !< Time-averaged meridional transport [H L2 T-1 ~> m3 s-1 or kg s-1]
end type bt_state

contains

!> Collect the tests of the barotropic solver
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("transports and velocities of the BT_cont functions", test_cont_functions), &
    new_unittest("the solver does nothing without split time stepping", test_split_off), &
    new_unittest("initialization sets the time step and the average velocities", test_init), &
    new_unittest("initial time step from a restart or the DTBT parameter", test_init_dtbt), &
    new_unittest("stable time step follows the wave speed", test_dtbt_formula), &
    new_unittest("layer weights at velocity points", test_btcalc), &
    new_unittest("mass source for the barotropic solver", test_mass_source), &
    new_unittest("mass source is bounded", test_mass_source_bound), &
    new_unittest("fluid at rest stays at rest", test_rest), &
    new_unittest("uniform acceleration with a viscous remnant", test_uniform_accel), &
    new_unittest("standing gravity wave follows the 2 x 2 recurrence", test_standing_wave), &
    new_unittest("standing gravity wave with BEBT and velocity projection", test_standing_wave_bebt), &
    new_unittest("filter weights of the final sea surface height", test_filter), &
    new_unittest("uniform BT_cont_type gives the same wave", test_standing_wave_cont), &
    new_unittest("wave with options that do not change it", test_standing_wave_options), &
    new_unittest("geostrophic flow on an f-plane is steady", test_geostrophic), &
    new_unittest("excessive velocities are clipped", test_clip), &
    new_unittest("specified transports through open boundaries", test_obc_specified), &
    new_unittest("Flather and gradient open boundaries keep a fluid at rest", test_obc_rest) ]
end subroutine collect_tests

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

!> The zonal wave number of the mode that fits once around the domain [L-1 ~> m-1]
real function wave_number(G)
  type(ocean_grid_type), intent(in) :: G !< The grid

  wave_number = 8.0 * atan(1.0) / (real(G%iec - G%isc + 1) * G%dxT(G%isc,G%jsc))
end function wave_number

!> The sea surface height anomaly of a test profile at a tracer point [H ~> m or kg m-2]
!!
!! The profiles are 0, zero; 1, a cosine wave in x that is uniform in y; 2, a bump in the middle of the domain that is
!! zero in the rows next to the walls; 3, uniform; and 4, a half cosine wave in y that is uniform in x.
real function eta_prof(fx, kind, i, j)
  type(test_fixture_type), intent(in) :: fx   !< The model setup
  integer,                 intent(in) :: kind !< The profile
  integer,                 intent(in) :: i    !< The i-index
  integer,                 intent(in) :: j    !< The j-index
  ! Local variables
  real :: em ! The sea surface height anomaly [m]
  real :: x, y ! The positions in cells from the western and southern edges of the computational domain [nondim]
  integer :: ni, nj ! The domain sizes

  ni = fx%G%iec - fx%G%isc + 1 ; nj = fx%G%jec - fx%G%jsc + 1
  x = real(iw(fx%G, i) - fx%G%isc) + 0.5 ; y = real(jc(fx%G, j) - fx%G%jsc) + 0.5
  select case (kind)
    case (1) ; em = amp_m * cos(wave_number(fx%G) * x * fx%G%dxT(fx%G%isc,fx%G%jsc))
    case (2)
      em = 0.0
      if ((y > 1.0) .and. (y < real(nj-1))) &
        em = amp_m * exp(-((x - 0.5*real(ni))**2 + (y - 0.5*real(nj))**2) / 2.0)
    case (3) ; em = amp_m
    case (4) ; em = amp_m * cos(4.0 * atan(1.0) * y / real(nj))
    case default ; em = 0.0
  end select
  eta_prof = em * fx%GV%m_to_H + eta_ref(fx)
end function eta_prof

!> The sea surface height anomaly of a fluid at rest [H ~> m or kg m-2], which is 0 in the Boussinesq equations, and
!! the column mass of the whole depth of the ocean in the non-Boussinesq equations, in which the solver keeps the mass
real function eta_ref(fx)
  type(test_fixture_type), intent(in) :: fx !< The model setup

  eta_ref = 0.0
  if (.not.fx%GV%Boussinesq) eta_ref = fx%G%bathyT(fx%G%isc,fx%G%jsc) * fx%GV%Z_to_H
end function eta_ref

!> Set up the model with the parameters of a test, register and initialize the barotropic solver, and allocate the
!! state, which is a fluid at rest with a flat sea surface, uniform layers that fill the depth and a pressure
!! anomaly coefficient of the gravitational acceleration in every layer.
subroutine init_bt(fx, st, name, lines, f_mks)
  type(test_fixture_type), target, intent(inout) :: fx !< The model setup
  type(bt_state),          intent(out)   :: st    !< The state
  character(len=*),        intent(in)    :: name  !< A name for the test
  character(len=*), optional, intent(in) :: lines(:) !< Lines of MOM_input text for the test
  real,             optional, intent(in) :: f_mks !< The Coriolis parameter, which is 0 by default [s-1]
  ! Local variables
  integer :: isd, ied, jsd, jed, IsdB, IedB, JsdB, JedB, nz, k

  call set_calendar_type(GREGORIAN) ! The barotropic initialization writes the date of the time step calculation
  call test_fixture_init(fx, name, lines)
  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed
  IsdB = fx%G%IsdB ; IedB = fx%G%IedB ; JsdB = fx%G%JsdB ; JedB = fx%G%JedB ; nz = fx%GV%ke
  call save_shared_grid(fx, st%gcopy) ! The Coriolis parameter is set, and the grid is restored by end_bt
  if (present(f_mks)) call set_test_fplane(fx, f_mks * fx%US%T_to_s)
  allocate(st%u(IsdB:IedB,jsd:jed,nz), source=0.0)
  allocate(st%v(isd:ied,JsdB:JedB,nz), source=0.0)
  allocate(st%h(isd:ied,jsd:jed,nz))
  do k=1,nz
    st%h(:,:,k) = fx%G%bathyT(:,:) * fx%GV%Z_to_H / real(nz)
  enddo
  allocate(st%pbce(isd:ied,jsd:jed,nz), source=fx%GV%g_Earth * fx%GV%H_to_Z)
  allocate(st%bc_u(IsdB:IedB,jsd:jed,nz), source=0.0)
  allocate(st%bc_v(isd:ied,JsdB:JedB,nz), source=0.0)
  allocate(st%vr_u(IsdB:IedB,jsd:jed,nz), source=1.0)
  allocate(st%vr_v(isd:ied,JsdB:JedB,nz), source=1.0)
  allocate(st%Ucor(IsdB:IedB,jsd:jed,nz), source=0.0)
  allocate(st%Vcor(isd:ied,JsdB:JedB,nz), source=0.0)
  allocate(st%acc_u(IsdB:IedB,jsd:jed,nz), source=0.0)
  allocate(st%acc_v(isd:ied,JsdB:JedB,nz), source=0.0)
  allocate(st%eta(isd:ied,jsd:jed), source=0.0)
  allocate(st%eta_PF(isd:ied,jsd:jed), source=0.0)
  allocate(st%eta_out(isd:ied,jsd:jed), source=0.0)
  allocate(st%etaav(isd:ied,jsd:jed), source=0.0)
  allocate(st%SpV(isd:ied,jsd:jed), source=1.0/fx%GV%Rho0)
  allocate(st%uhbtav(IsdB:IedB,jsd:jed), source=0.0)
  allocate(st%vhbtav(isd:ied,JsdB:JedB), source=0.0)
  allocate(st%forces%taux(IsdB:IedB,jsd:jed), source=0.0)
  allocate(st%forces%tauy(isd:ied,JsdB:JedB), source=0.0)
  allocate(st%ADp)

  call restart_init(fx%PF, st%restart_CS)
  call register_barotropic_restarts(fx%G%HI, fx%GV, fx%US, fx%PF, st%CS, st%restart_CS)
end subroutine init_bt

!> Initialize the barotropic solver with the state that init_bt set up
subroutine start_bt(fx, st)
  type(test_fixture_type), target, intent(inout) :: fx !< The model setup
  type(bt_state),          intent(inout) :: st    !< The state

  if (st%use_sal) then
    call SAL_init(st%h, st%tv, fx%G, fx%GV, fx%US, fx%PF, st%SAL)
    call barotropic_init(st%u, st%v, st%h, fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, st%CS, st%restart_CS, &
                         st%calc_dtbt, st%BT_cont, st%OBC, SAL_CSp=st%SAL)
  else
    call barotropic_init(st%u, st%v, st%h, fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, st%CS, st%restart_CS, &
                         st%calc_dtbt, st%BT_cont, st%OBC)
  endif
  st%ready = .true.
end subroutine start_bt

!> Set the sea surface height anomaly of the state from a profile, in all of the halos
subroutine set_eta(fx, st, kind)
  type(test_fixture_type), intent(in)    :: fx   !< The model setup
  type(bt_state),          intent(inout) :: st   !< The state
  integer,                 intent(in)    :: kind !< The profile of eta_prof
  integer :: i, j

  do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    st%eta(i,j) = eta_prof(fx, kind, i, j)
  enddo ; enddo
end subroutine set_eta

!> Take one baroclinic time step of the barotropic solver
subroutine step_bt(fx, st, dt_in, averaging)
  type(test_fixture_type), intent(inout) :: fx   !< The model setup
  type(bt_state),          intent(inout) :: st   !< The state
  real,          optional, intent(in)    :: dt_in !< The baroclinic time step, by default dt_s [s]
  logical,       optional, intent(in)    :: averaging !< If true, enable averaging for the diagnostics
  ! Local variables
  real :: dt ! The baroclinic time step [T ~> s]

  dt = dt_s * fx%US%s_to_T ; if (present(dt_in)) dt = dt_in * fx%US%s_to_T
  if (present(averaging)) then ; if (averaging) call enable_averaging(dt, fx%Time, fx%diag) ; endif
  call btstep(st%u, st%v, st%eta, dt, st%bc_u, st%bc_v, st%forces, st%pbce, st%eta_PF, st%Ucor, st%Vcor, &
              st%acc_u, st%acc_v, st%eta_out, st%uhbtav, st%vhbtav, fx%G, fx%GV, fx%US, st%CS, &
              st%vr_u, st%vr_v, st%SpV, st%ADp, st%OBC, st%BT_cont, st%eta_PF_start, &
              st%taux_bot, st%tauy_bot, st%uh0, st%vh0, st%u_uh0, st%v_vh0, st%etaav)
  if (present(averaging)) then ; if (averaging) call disable_averaging(fx%diag) ; endif
end subroutine step_bt

!> Release the barotropic solver and the test setup
subroutine end_bt(fx, st)
  type(test_fixture_type), intent(inout) :: fx !< The model setup
  type(bt_state),          intent(inout) :: st !< The state

  if (allocated(st%gcopy%G)) call restore_shared_grid(fx, st%gcopy)
  if (st%ready) call barotropic_end(st%CS)
  if (st%use_sal) call SAL_end(st%SAL)
  call dealloc_BT_cont_type(st%BT_cont)
  call restart_end(st%restart_CS)
  call test_fixture_end(fx)
  deallocate(st%forces%taux, st%forces%tauy, st%ADp)
end subroutine end_bt


!> Advance the standing wave recurrence of the barotropic scheme, for a zonal sea surface height of a*cos(kx) and a
!! zonal velocity of U*sin(kx), with the transports found from the old and new velocities as the solver does.
subroutine wave_recurrence(n_tot, nstep, dtbt, K, D, g, be, project, a, U, a_pred, aPF0, aPF1, dyn)
  integer, intent(in)  :: n_tot   !< The number of barotropic time steps
  integer, intent(in)  :: nstep   !< The number of barotropic time steps in a baroclinic step
  real,    intent(in)  :: dtbt    !< The barotropic time step [T ~> s]
  real,    intent(in)  :: K       !< The discrete wave number 2*sin(k*dx/2)/dx [L-1 ~> m-1]
  real,    intent(in)  :: D       !< The total thickness [H ~> m or kg m-2]
  real,    intent(in)  :: g       !< The pressure force coefficient [L2 H-1 T-2 ~> m s-2]
  real,    intent(in)  :: be      !< The weight of the new velocity in the barotropic transport [nondim]
  logical, intent(in)  :: project !< If true, the pressure force uses the old height and the transport is
                                  !! projected forward, as with BT_PROJECT_VELOCITY
  real,    intent(inout) :: a(0:) !< The amplitudes of the sea surface height at the ends of the steps, on input
                                  !! the first value is the initial amplitude [H ~> m or kg m-2]
  real,    intent(inout) :: U(0:) !< The amplitudes of the zonal velocity at the ends of the steps, on input
                                  !! the first value is the initial amplitude [L T-1 ~> m s-1]
  real,    intent(out) :: a_pred(:) !< The amplitudes of the sea surface height that the pressure force at each
                                  !! step used [H ~> m or kg m-2]
  real,    intent(in)  :: aPF0    !< The amplitude of the height that the input pressure force used at the start
                                  !! of the baroclinic step [H ~> m or kg m-2]
  real,    intent(in)  :: aPF1    !< The amplitude of the height that the input pressure force used at the end
                                  !! of the baroclinic step [H ~> m or kg m-2]
  real,    intent(in)  :: dyn     !< The coefficient of the dynamic surface pressure [L2 T-2 H-1 ~> m s-2]
  ! Local variables
  real :: trans ! The amplitude of the velocity used for the transport [L T-1 ~> m s-1]
  real :: a_div ! The amplitude of the predicted height [H ~> m or kg m-2]
  real :: aPF ! The amplitude of the height that the input pressure force used [H ~> m or kg m-2]
  integer :: n

  do n=1,n_tot
    aPF = aPF0 + (aPF1 - aPF0) * (real(n) / real(nstep))
    a_div = a(n-1) - dtbt * (D * K * U(n-1))
    if (project) then
      a_pred(n) = a(n-1)
      U(n) = U(n-1) + dtbt * (K * ((g * (a_pred(n) - aPF)) + (dyn * (a_div - a(n-1)))))
      trans = (1.0+be) * U(n) - be * U(n-1)
    else
      a_pred(n) = a_div
      U(n) = U(n-1) + dtbt * (K * ((g * (a_pred(n) - aPF)) + (dyn * (a_div - a(n-1)))))
      trans = be * U(n) + (1.0-be) * U(n-1)
    endif
    a(n) = a(n-1) - dtbt * (D * K * trans)
  enddo
end subroutine wave_recurrence

!> The weight of the time step n in the average of the filtered quantities, which is 1 within the filter half-width
!! of the end of the baroclinic step and ramps linearly to 0 over the next barotropic step [nondim]
real function filter_weight(n, nstep, dtbt, dt_filt)
  integer, intent(in) :: n       !< The barotropic time step
  integer, intent(in) :: nstep   !< The number of barotropic time steps in the baroclinic step
  real,    intent(in) :: dtbt    !< The barotropic time step [T ~> s]
  real,    intent(in) :: dt_filt !< The half-width of the filter [T ~> s]

  filter_weight = max(0.0, min(1.0, 1.0 + dt_filt/dtbt - real(abs(n-nstep))))
end function filter_weight

!> The domain integral of a field at tracer points, weighted by the cell areas [A m2]
real function area_sum(G, a)
  type(ocean_grid_type), intent(in) :: G !< The grid
  real,                  intent(in) :: a(G%isd:,G%jsd:) !< The field [A]
  integer :: i, j

  area_sum = 0.0
  do j=G%jsc,G%jec ; do i=G%isc,G%iec
    area_sum = area_sum + a(i,j) * G%areaT(i,j)
  enddo ; enddo
end function area_sum

! ----------------------------------------------------------------------------------------------------------------
!  Tests
! ----------------------------------------------------------------------------------------------------------------

!> The face area functions of the BT_cont_type give the transport from the velocity, and the velocity from the
!! transport, for flow that is weakly and strongly nonlinear.
subroutine test_cont_functions(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(local_BT_cont_u_type) :: bu ! A zonal face description
  type(local_BT_cont_v_type) :: bv ! A meridional face description
  real, parameter :: c13 = 1.0/3.0 ! One third [nondim]
  real :: u, du, uh, uh_p, uh_m ! A velocity [m s-1], a small change in it, and transports [m3 s-1]
  integer :: n

  ! The faces have areas of 100 near the middle of the range, which grow to 150 (from the east) and 200 (from the
  ! west) far from it, with the same speeds of 10 [m s-1] at which the face areas reach their far values.
  bu%FA_u_E0 = 100.0 ; bu%FA_u_EE = 150.0 ; bu%FA_u_W0 = 90.0 ; bu%FA_u_WW = 200.0
  bu%uBT_EE = -10.0 ; bu%uBT_WW = 10.0
  bu%uh_EE = bu%uBT_EE * (c13 * (2.0*bu%FA_u_E0 + bu%FA_u_EE))
  bu%uh_WW = bu%uBT_WW * (c13 * (2.0*bu%FA_u_W0 + bu%FA_u_WW))
  bu%uh_crvE = (c13 * (bu%FA_u_EE - bu%FA_u_E0)) / bu%uBT_EE**2
  bu%uh_crvW = (c13 * (bu%FA_u_WW - bu%FA_u_W0)) / bu%uBT_WW**2
  bv%FA_v_N0 = 100.0 ; bv%FA_v_NN = 150.0 ; bv%FA_v_S0 = 90.0 ; bv%FA_v_SS = 200.0
  bv%vBT_NN = -10.0 ; bv%vBT_SS = 10.0
  bv%vh_NN = bv%vBT_NN * (c13 * (2.0*bv%FA_v_N0 + bv%FA_v_NN))
  bv%vh_SS = bv%vBT_SS * (c13 * (2.0*bv%FA_v_S0 + bv%FA_v_SS))
  bv%vh_crvN = (c13 * (bv%FA_v_NN - bv%FA_v_N0)) / bv%vBT_NN**2
  bv%vh_crvS = (c13 * (bv%FA_v_SS - bv%FA_v_S0)) / bv%vBT_SS**2

  ! At the origin there is no transport, and the marginal face area is the mean of those on either side.
  call check_real(error, find_uhbt(0.0, bu), 0.0, more="zonal transport at zero velocity")
  call check_real(error, find_duhbt_du(0.0, bu), 95.0, more="zonal marginal area at zero velocity")
  call check_real(error, find_vhbt(0.0, bv), 0.0, more="meridional transport at zero velocity")
  call check_real(error, find_dvhbt_dv(0.0, bv), 95.0, more="meridional marginal area at zero velocity")

  ! The cubic that joins the faces gives the transport u*(FA0 + crv*u**2), and is continuous at the end speeds.
  call check_real(error, find_uhbt(5.0, bu), 5.0 * (90.0 + bu%uh_crvW * 25.0), rel=.true., thr=1.0e-14, &
                  more="zonal transport from the west, inside the range of the cubic")
  call check_real(error, find_uhbt(-5.0, bu), -5.0 * (100.0 + bu%uh_crvE * 25.0), rel=.true., thr=1.0e-14, &
                  more="zonal transport from the east, inside the range of the cubic")
  call check_real(error, find_uhbt(10.0, bu), bu%uh_WW, rel=.true., thr=1.0e-13, &
                  more="zonal transport is continuous at uBT_WW")
  call check_real(error, find_uhbt(-10.0, bu), bu%uh_EE, rel=.true., thr=1.0e-13, &
                  more="zonal transport is continuous at uBT_EE")
  call check_real(error, bu%uh_WW, 10.0 * (2.0*90.0 + 200.0) / 3.0, rel=.true., thr=1.0e-14, &
                  more="transport at uBT_WW is the integral of the quadratic face area")
  ! Beyond the end speeds the transport is linear, with the far face areas as the slopes.
  call check_real(error, find_uhbt(14.0, bu), bu%uh_WW + 4.0*200.0, rel=.true., thr=1.0e-14, &
                  more="zonal transport beyond uBT_WW")
  call check_real(error, find_uhbt(-12.0, bu), bu%uh_EE - 2.0*150.0, rel=.true., thr=1.0e-14, &
                  more="zonal transport beyond uBT_EE")
  call check_real(error, find_duhbt_du(14.0, bu), 200.0, more="zonal marginal area beyond uBT_WW")
  call check_real(error, find_duhbt_du(-12.0, bu), 150.0, more="zonal marginal area beyond uBT_EE")
  call check_real(error, find_vhbt(14.0, bv), bv%vh_SS + 4.0*200.0, rel=.true., thr=1.0e-14, &
                  more="meridional transport beyond vBT_SS")
  call check_real(error, find_vhbt(-12.0, bv), bv%vh_NN - 2.0*150.0, rel=.true., thr=1.0e-14, &
                  more="meridional transport beyond vBT_NN")
  call check_real(error, find_dvhbt_dv(14.0, bv), 200.0, more="meridional marginal area beyond vBT_SS")
  call check_real(error, find_dvhbt_dv(-12.0, bv), 150.0, more="meridional marginal area beyond vBT_NN")
  call check_real(error, find_vhbt(5.0, bv), find_uhbt(5.0, bu), rel=.true., thr=1.0e-14, &
                  more="zonal and meridional functions agree")
  call check_real(error, find_dvhbt_dv(-5.0, bv), find_duhbt_du(-5.0, bu), rel=.true., thr=1.0e-14, &
                  more="zonal and meridional marginal areas agree")

  ! The marginal face area is the derivative of the transport (centered differences are second order accurate).
  du = 1.0e-3
  do n=-14,14,4
    u = real(n) + 0.5
    uh_p = find_uhbt(u+du, bu) ; uh_m = find_uhbt(u-du, bu)
    call check_real(error, find_duhbt_du(u, bu), (uh_p - uh_m) / (2.0*du), rel=.true., thr=1.0e-6, &
                    more="zonal marginal area is the derivative of the transport")
    uh_p = find_vhbt(u+du, bv) ; uh_m = find_vhbt(u-du, bv)
    call check_real(error, find_dvhbt_dv(u, bv), (uh_p - uh_m) / (2.0*du), rel=.true., thr=1.0e-6, &
                    more="meridional marginal area is the derivative of the transport")
  enddo

  ! The velocity that gives a transport inverts the transport function, in each of the regions.
  call check_real(error, uhbt_to_ubt(0.0, bu), 0.0, more="zonal velocity for no transport")
  call check_real(error, vhbt_to_vbt(0.0, bv), 0.0, more="meridional velocity for no transport")
  do n=-20,20,3
    u = 0.7 * real(n)
    uh = find_uhbt(u, bu)
    call check_real(error, uhbt_to_ubt(uh, bu), u, rel=.true., thr=1.0e-8, more="zonal velocity inverts the transport")
    uh = find_vhbt(u, bv)
    call check_real(error, vhbt_to_vbt(uh, bv), u, rel=.true., thr=1.0e-8, &
                    more="meridional velocity inverts the transport")
  enddo
end subroutine test_cont_functions

!> With SPLIT = False the solver is not used, and its routines return without changing their results.
subroutine test_split_off(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(test_fixture_type), target :: fx ! The model setup
  type(bt_state) :: st ! The barotropic solver and its state

  call init_bt(fx, st, "bt_split_off", [character(len=60) :: 'SPLIT = False'])
  call start_bt(fx, st)
  call check(error, .not.st%calc_dtbt .or. st%calc_dtbt, "initialization returns", more="split off")
  st%eta_out(:,:) = -1.0 ; st%acc_u(:,:,:) = -2.0
  call btcalc(st%h, fx%G, fx%GV, st%CS)
  call bt_mass_source(st%h, st%eta, .true., fx%G, fx%GV, st%CS)
  call set_dtbt(fx%G, fx%GV, fx%US, st%CS, pbce=st%pbce)
  call step_bt(fx, st)
  call check_real(error, maxval(st%eta_out), -1.0, more="btstep leaves eta_out alone without split time stepping")
  call check_real(error, maxval(st%acc_u), -2.0, more="btstep leaves the accelerations alone without split stepping")
  st%ready = .false.
  call end_bt(fx, st)
end subroutine test_split_off

!> The initialization of the solver with the default parameters.
subroutine test_init(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(test_fixture_type), target :: fx ! The model setup
  type(bt_state) :: st ! The barotropic solver and its state
  real, allocatable :: ubtav(:,:), vbtav(:,:) ! The averaged barotropic velocities [L T-1 ~> m s-1]
  real :: gtot ! The estimate of the total reduced gravity [L2 H-1 T-2 ~> m s-2]
  real :: dtbt_max ! The expected maximum time step [T ~> s]
  real :: dx, dy, D ! The grid spacings and the depth [L], [L], [Z ~> m]
  integer :: i, j, k, isd, ied, jsd, jed, IsdB, IedB, JsdB, JedB

  call init_bt(fx, st, "bt_init", [character(len=60) :: 'USE_BT_CONT_TYPE = False', &
               'BT_THICK_SCHEME = ARITHMETIC'])
  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed
  IsdB = fx%G%IsdB ; IedB = fx%G%IedB ; JsdB = fx%G%JsdB ; JedB = fx%G%JedB
  ! A uniform flow in the layers is the same as the barotropic flow.
  do k=1,fx%GV%ke
    st%u(:,:,k) = 0.2 * fx%US%m_s_to_L_T ; st%v(:,:,k) = -0.1 * fx%US%m_s_to_L_T
  enddo
  call start_bt(fx, st)

  call check(error, st%calc_dtbt, "the time step is to be calculated when it is not in a restart", more="calc_dtbt")
  call check(error, .not.associated(st%BT_cont), "no BT_cont_type without USE_BT_CONT_TYPE", more="BT_cont")
  call check_real(error, sum(st%CS%frhatu(fx%G%isc,fx%G%jsc,:)), 1.0, rel=.true., thr=1.0e-12, &
                  more="layer fractions at a u point sum to 1")
  call check_real(error, minval(st%CS%frhatv(fx%G%isc:fx%G%iec,fx%G%jsc,:)), 1.0/real(fx%GV%ke), rel=.true., &
                  thr=1.0e-12, more="uniform layers have equal fractions at a v point")
  call check_real(error, st%CS%eta_cor(fx%G%isc,fx%G%jsc), 0.0, more="no initial correction to eta")
  call check_real(error, st%CS%bathyT(fx%G%isc,fx%G%jsc)*fx%US%Z_to_m, fx%G%bathyT(fx%G%isc,fx%G%jsc)*fx%US%Z_to_m, &
                  rel=.true., thr=1.0e-14, more="bottom depth copy in the barotropic structure")
  call check_real(error, st%CS%bathyT(fx%G%isc,fx%G%jsc)*fx%US%Z_to_m, 1000.0, rel=.true., thr=1.0e-12, &
                  more="depth of 1000 m")

  allocate(ubtav(IsdB:IedB,jsd:jed), source=0.0) ; allocate(vbtav(isd:ied,JsdB:JedB), source=0.0)
  call barotropic_get_tav(st%CS, ubtav, vbtav, fx%G, fx%US)
  call check_real(error, ubtav(fx%G%isc,fx%G%jsc)*fx%US%L_T_to_m_s, 0.2, rel=.true., thr=1.0e-12, &
                  more="initial barotropic zonal velocity of uniform flow")
  call check_real(error, vbtav(fx%G%isc,fx%G%jsc)*fx%US%L_T_to_m_s, -0.1, rel=.true., thr=1.0e-12, &
                  more="initial barotropic meridional velocity of uniform flow")
  call check_real(error, maxval(abs(ubtav(fx%G%isc-1:fx%G%iec,fx%G%jsc:fx%G%jec) - ubtav(fx%G%isc,fx%G%jsc))) * &
                  fx%US%L_T_to_m_s, 0.0, thr=1.0e-12, more="uniform initial zonal velocity everywhere")

  ! The initial time step is the fraction 0.98 of the largest stable step for the estimated gravity wave speed, with
  ! gtot the sum of the reduced gravities of the layers, for this grid in which the Coriolis parameter is 0.
  gtot = 0.0
  do k=1,fx%GV%ke ; gtot = gtot + fx%GV%H_to_Z * fx%GV%g_prime(k) ; enddo
  dx = fx%G%dxT(fx%G%isc,fx%G%jsc) ; dy = fx%G%dyT(fx%G%isc,fx%G%jsc) ; D = fx%G%bathyT(fx%G%isc,fx%G%jsc)
  ! The initialization allows for SSH_EXTRA, which is the smaller of 10 m and 5% of the maximum depth, so 10 m here.
  dtbt_max = sqrt(1.0 / (0.5 * (1.0 + 2.0*0.1) * &
                         (gtot * ((D + 10.0*fx%US%m_to_Z) * fx%GV%Z_to_H) * 2.0 * (1.0/dx**2 + 1.0/dy**2))))
  call check_real(error, st%CS%dtbt_max*fx%US%T_to_s, dtbt_max*fx%US%T_to_s, rel=.true., thr=1.0e-10, &
                  more="maximum stable barotropic time step from the layer reduced gravities")
  call check_real(error, st%CS%dtbt*fx%US%T_to_s, 0.98*dtbt_max*fx%US%T_to_s, rel=.true., thr=1.0e-10, &
                  more="barotropic time step is 98% of the maximum")
  call end_bt(fx, st)
end subroutine test_init

!> The DTBT parameter and the value that is in a restart file set the initial time step.
subroutine test_init_dtbt(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(test_fixture_type), target :: fx ! The model setup
  type(bt_state) :: st ! The barotropic solver and its state
  real :: dtbt_max ! The maximum stable time step [T ~> s]

  ! A positive DTBT is the time step itself.
  call init_bt(fx, st, "bt_dtbt_fixed", [character(len=60) :: 'USE_BT_CONT_TYPE = False', &
               'BT_THICK_SCHEME = ARITHMETIC', 'DTBT = 123.0'])
  call start_bt(fx, st)
  call check_real(error, st%CS%dtbt*fx%US%T_to_s, 123.0, rel=.true., thr=1.0e-12, more="a positive DTBT is used as is")
  call check(error, st%calc_dtbt, "the time step is calculated when DTBT is not in a restart", more="DTBT positive")
  dtbt_max = st%CS%dtbt_max
  call end_bt(fx, st)

  ! A negative DTBT is the fraction of the maximum time step.
  call init_bt(fx, st, "bt_dtbt_fraction", [character(len=60) :: 'USE_BT_CONT_TYPE = False', &
               'BT_THICK_SCHEME = ARITHMETIC', 'DTBT = -0.5'])
  call start_bt(fx, st)
  call check_real(error, st%CS%dtbt*fx%US%T_to_s, 0.5*dtbt_max*fx%US%T_to_s, rel=.true., thr=1.0e-12, &
                  more="a negative DTBT is the fraction of the maximum time step")
  call end_bt(fx, st)

  ! A time step that was read from a restart file is kept, and is only recalculated with the old bug.
  call init_bt(fx, st, "bt_dtbt_restart", [character(len=60) :: 'USE_BT_CONT_TYPE = False', &
               'BT_THICK_SCHEME = ARITHMETIC', 'DTBT_RESTART_BUG = False'])
  st%CS%dtbt = 77.0 * fx%US%s_to_T
  call set_initialized(st%CS%dtbt, "DTBT", st%restart_CS)
  call start_bt(fx, st)
  call check_real(error, st%CS%dtbt*fx%US%T_to_s, 77.0, rel=.true., thr=1.0e-12, more="time step from a restart")
  call check(error, .not.st%calc_dtbt, "the time step from a restart is not recalculated", more="no restart bug")
  call end_bt(fx, st)

  call init_bt(fx, st, "bt_dtbt_restart_bug", [character(len=60) :: 'USE_BT_CONT_TYPE = False', &
               'BT_THICK_SCHEME = ARITHMETIC', 'DTBT_RESTART_BUG = True'])
  st%CS%dtbt = 77.0 * fx%US%s_to_T
  call set_initialized(st%CS%dtbt, "DTBT", st%restart_CS)
  call start_bt(fx, st)
  call check_real(error, st%CS%dtbt*fx%US%T_to_s, 77.0, rel=.true., thr=1.0e-12, more="time step from a restart, bug")
  call check(error, st%calc_dtbt, "the time step from a restart is recalculated with the bug", more="restart bug")
  call end_bt(fx, st)
end subroutine test_init_dtbt

!> The stable time step from set_dtbt.
subroutine test_dtbt_formula(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(test_fixture_type), target :: fx ! The model setup
  type(bt_state) :: st ! The barotropic solver and its state
  real :: dx, D ! The grid spacing [L] and the depth [H ~> m or kg m-2]
  real :: g ! The gravitational acceleration [L2 H-1 T-2 ~> m s-2]
  real :: omega2 ! The squared wave frequency [T-2 ~> s-2]
  real :: f ! The Coriolis parameter [T-1 ~> s-1]
  real :: expected ! The expected maximum time step [T ~> s]

  call init_bt(fx, st, "bt_dtbt", [character(len=60) :: 'USE_BT_CONT_TYPE = False', &
               'BT_THICK_SCHEME = ARITHMETIC', 'BEBT = 0.2', 'G_BT_EXTRA = 0.5'], f_mks=f_s1)
  call start_bt(fx, st)
  dx = fx%G%dxT(fx%G%isc,fx%G%jsc) ; D = fx%G%bathyT(fx%G%isc,fx%G%jsc) * fx%GV%Z_to_H
  g = fx%GV%g_Earth * fx%GV%H_to_Z ; f = f_s1 * fx%US%T_to_s

  ! With a uniform depth, the gravity waves have a frequency squared of g*D*(2/dx**2 + 2/dy**2) = 4*g*D/dx**2 and the
  ! 4 Coriolis terms add 4*f**2.  The step is reduced by (1+2*BEBT)/2, and by the enhanced gravity.
  omega2 = 4.0 * g * D / dx**2 + 4.0 * f**2
  expected = sqrt(1.0 / (0.5 * (1.0 + 2.0*0.2) * omega2) / (1.0 + 0.5))
  call set_dtbt(fx%G, fx%GV, fx%US, st%CS, pbce=st%pbce)
  call check_real(error, st%CS%dtbt_max*fx%US%T_to_s, expected*fx%US%T_to_s, rel=.true., thr=1.0e-10, &
                  more="stable time step with pbce on an f-plane with an enhanced gravity")
  call check_real(error, st%CS%dtbt*fx%US%T_to_s, 0.98*expected*fx%US%T_to_s, rel=.true., thr=1.0e-10, &
                  more="barotropic time step with pbce")
  ! The estimate of the gravity from a single number gives the same, as the weights of the layers sum to 1.
  call set_dtbt(fx%G, fx%GV, fx%US, st%CS, gtot_est=g)
  call check_real(error, st%CS%dtbt_max*fx%US%T_to_s, expected*fx%US%T_to_s, rel=.true., thr=1.0e-10, &
                  more="stable time step with gtot_est")
  ! A larger gravity needs a smaller time step: the time scales with 1/sqrt(g) when the rotation is negligible.
  call set_dtbt(fx%G, fx%GV, fx%US, st%CS, gtot_est=4.0*g)
  omega2 = 16.0 * g * D / dx**2 + 4.0 * f**2
  call check_real(error, st%CS%dtbt_max*fx%US%T_to_s, &
                  fx%US%T_to_s*sqrt(1.0 / (0.5 * (1.0 + 2.0*0.2) * omega2) / (1.0 + 0.5)), rel=.true., thr=1.0e-10, &
                  more="stable time step with 4 times the gravity")
  ! An extra height that is allowed for the sea surface raises the depth that is used.
  call set_dtbt(fx%G, fx%GV, fx%US, st%CS, gtot_est=g, SSH_add=100.0*fx%US%m_to_Z)
  omega2 = 4.0 * g * (D + 100.0*fx%GV%m_to_H) / dx**2 + 4.0 * f**2
  call check_real(error, st%CS%dtbt_max*fx%US%T_to_s, &
                  fx%US%T_to_s*sqrt(1.0 / (0.5 * (1.0 + 2.0*0.2) * omega2) / (1.0 + 0.5)), rel=.true., thr=1.0e-10, &
                  more="stable time step with an extra sea surface height")
  call end_bt(fx, st)

  ! Without rotation or enhanced gravity the maximum step is dx / sqrt(2*g*D*(1+2*BEBT)) for BEBT = 0.1.
  call init_bt(fx, st, "bt_dtbt_norot", [character(len=60) :: 'USE_BT_CONT_TYPE = False', &
               'BT_THICK_SCHEME = ARITHMETIC'])
  call start_bt(fx, st)
  call set_dtbt(fx%G, fx%GV, fx%US, st%CS, pbce=st%pbce)
  call check_real(error, st%CS%dtbt_max*fx%US%T_to_s, dx*fx%US%L_to_m / sqrt(2.4*9.8*1000.0), rel=.true., &
                  thr=1.0e-3, more="stable time step dx/sqrt(2*g*D*1.2) for g of about 9.8 m s-2")
  call end_bt(fx, st)
end subroutine test_dtbt_formula

!> The fractions of the layers at velocity points.
subroutine test_btcalc(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(test_fixture_type), target :: fx ! The model setup
  type(bt_state) :: st ! The barotropic solver and its state
  real, allocatable :: hu(:,:,:), hv(:,:,:) ! Layer weights at velocity points [H ~> m or kg m-2]
  real :: hm(5) ! The layer thicknesses of a column [m]
  real :: b_sav ! The bottom depth of a point that is changed by the test [Z ~> m]
  real :: hb ! The thickness of a layer used to find the expected fraction [H ~> m or kg m-2]
  real :: frac(5), tot ! The expected fractions of the layers [nondim] and a total thickness [H ~> m or kg m-2]
  real :: wt ! The weight of the arithmetic mean in the hybrid thickness [nondim]
  integer :: i, j, k, is, js, iw1

  ! Arithmetic means: the layers are thicker to the east, and more so in the lower layers.
  call init_bt(fx, st, "bt_btcalc", [character(len=60) :: 'USE_BT_CONT_TYPE = False', &
               'BT_THICK_SCHEME = ARITHMETIC'])
  call start_bt(fx, st)
  is = fx%G%isc ; js = fx%G%jsc
  do k=1,fx%GV%ke ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    st%h(i,j,k) = 20.0 * real(k) * (1.0 + 0.05*real(k)*real(iw(fx%G, i) - is)) * fx%GV%m_to_H
  enddo ; enddo ; enddo
  call btcalc(st%h, fx%G, fx%GV, st%CS)
  i = is + 2 ; j = js + 1
  tot = 0.0
  do k=1,5 ; tot = tot + 0.5 * (st%h(i,j,k) + st%h(i+1,j,k)) ; enddo
  do k=1,5
    call check_real(error, st%CS%frhatu(i,j,k), 0.5 * (st%h(i,j,k) + st%h(i+1,j,k)) / tot, rel=.true., thr=1.0e-12, &
                    more="zonal fraction of an arithmetic mean thickness")
  enddo
  tot = 0.0
  do k=1,5 ; tot = tot + 0.5 * (st%h(i,j,k) + st%h(i,j+1,k)) ; enddo
  do k=1,5
    call check_real(error, st%CS%frhatv(i,j,k), 0.5 * (st%h(i,j,k) + st%h(i,j+1,k)) / tot, rel=.true., thr=1.0e-12, &
                    more="meridional fraction of an arithmetic mean thickness")
  enddo
  do j=js,fx%G%jec ; do i=is-1,fx%G%iec
    call check_real(error, sum(st%CS%frhatu(i,j,:)), fx%G%mask2dCu(i,j), rel=.true., thr=1.0e-12, &
                    more="zonal fractions sum to 1 at open points")
  enddo ; enddo
  do j=js-1,fx%G%jec ; do i=is,fx%G%iec
    call check_real(error, sum(st%CS%frhatv(i,j,:)), fx%G%mask2dCv(i,j), rel=.true., thr=1.0e-12, &
                    more="meridional fractions sum to 1 at open points")
  enddo ; enddo
  call end_bt(fx, st)

  ! Harmonic means: 2*h1*h2/(h1+h2), which weights the thin layers less than the arithmetic mean does.
  call init_bt(fx, st, "bt_btcalc_harm", [character(len=60) :: 'USE_BT_CONT_TYPE = False', &
               'BT_THICK_SCHEME = HARMONIC'])
  call start_bt(fx, st)
  do k=1,fx%GV%ke ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    st%h(i,j,k) = 20.0 * real(k) * (1.0 + 0.05*real(k)*real(iw(fx%G, i) - is)) * fx%GV%m_to_H
  enddo ; enddo ; enddo
  call btcalc(st%h, fx%G, fx%GV, st%CS)
  i = is + 2 ; j = js + 1
  tot = 0.0
  do k=1,5 ; tot = tot + 2.0 * st%h(i,j,k) * st%h(i+1,j,k) / (st%h(i,j,k) + st%h(i+1,j,k)) ; enddo
  do k=1,5
    call check_real(error, st%CS%frhatu(i,j,k), &
                    (2.0 * st%h(i,j,k) * st%h(i+1,j,k) / (st%h(i,j,k) + st%h(i+1,j,k))) / tot, rel=.true., &
                    thr=1.0e-12, more="zonal fraction of a harmonic mean thickness")
  enddo
  tot = 0.0
  do k=1,5 ; tot = tot + 2.0 * st%h(i,j,k) * st%h(i,j+1,k) / (st%h(i,j,k) + st%h(i,j+1,k)) ; enddo
  do k=1,5
    call check_real(error, st%CS%frhatv(i,j,k), &
                    (2.0 * st%h(i,j,k) * st%h(i,j+1,k) / (st%h(i,j,k) + st%h(i,j+1,k))) / tot, rel=.true., &
                    thr=1.0e-12, more="meridional fraction of a harmonic mean thickness")
  enddo
  call end_bt(fx, st)

  ! The hybrid scheme with the default bathymetry, which is flat, is the same as the arithmetic mean, and the
  ! default scheme (from the BT_cont_type) with may_use_default is also the hybrid scheme.
  call init_bt(fx, st, "bt_btcalc_hybrid", [character(len=60) :: 'USE_BT_CONT_TYPE = False', &
               'BT_THICK_SCHEME = HYBRID'])
  call start_bt(fx, st)
  do k=1,fx%GV%ke ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    st%h(i,j,k) = 20.0 * real(k) * (1.0 + 0.05*real(k)*real(iw(fx%G, i) - is)) * fx%GV%m_to_H
  enddo ; enddo ; enddo
  call btcalc(st%h, fx%G, fx%GV, st%CS)
  i = is + 2 ; j = js + 1
  tot = 0.0
  do k=1,5 ; tot = tot + 0.5 * (st%h(i,j,k) + st%h(i+1,j,k)) ; enddo
  do k=1,5
    call check_real(error, st%CS%frhatu(i,j,k), 0.5 * (st%h(i,j,k) + st%h(i+1,j,k)) / tot, rel=.true., thr=1.0e-12, &
                    more="hybrid fraction is the arithmetic mean over a flat bottom")
  enddo

  ! Over a bottom that slopes by 200 m between two columns of equal layers, the top 4 layers are above the
  ! shallower bottom and have arithmetic mean thicknesses, and the fifth straddles it, so it is a weighted mean of
  ! the arithmetic and harmonic means, in proportion to the thickness above the shallower bottom.
  i = is + 2 ; j = js + 1
  b_sav = fx%G%bathyT(i+1,j)
  fx%G%bathyT(i+1,j) = 800.0 * fx%US%m_to_Z
  hm(:) = 200.0
  do k=1,5
    st%h(i,j,k) = hm(k) * fx%GV%m_to_H ; st%h(i+1,j,k) = 0.8 * hm(k) * fx%GV%m_to_H
  enddo
  call btcalc(st%h, fx%G, fx%GV, st%CS)
  ! The interfaces at the u point are 0, -180, -360, -540, -720 and -900 m, and the shallower bottom is at -800 m.
  wt = (720.0 - 800.0 + 800.0 - 720.0 + 80.0) / 180.0 ! The part of the fifth layer above -800 m, 80 m, over 180 m
  hb = wt * (180.0 * fx%GV%m_to_H) + (1.0 - wt) * (2.0 * 200.0 * 160.0 / 360.0 * fx%GV%m_to_H)
  tot = 4.0 * 180.0 * fx%GV%m_to_H + hb
  frac(1:4) = 180.0 * fx%GV%m_to_H / tot ; frac(5) = hb / tot
  do k=1,5
    call check_real(error, st%CS%frhatu(i,j,k), frac(k), rel=.true., thr=1.0e-10, &
                    more="hybrid zonal fraction above, at and below the shallower bottom")
  enddo
  call check_real(error, sum(st%CS%frhatu(i,j,:)), 1.0, rel=.true., thr=1.0e-12, more="hybrid fractions sum to 1")
  ! A column that is entirely below the shallower bottom of the pair has the harmonic mean thicknesses.
  fx%G%bathyT(i+1,j) = 100.0 * fx%US%m_to_Z
  call btcalc(st%h, fx%G, fx%GV, st%CS)
  tot = 0.0
  do k=1,5 ; tot = tot + 2.0 * st%h(i,j,k) * st%h(i+1,j,k) / (st%h(i,j,k) + st%h(i+1,j,k)) ; enddo
  call check_real(error, st%CS%frhatu(i,j,3), (2.0 * st%h(i,j,3) * st%h(i+1,j,3) / &
                  (st%h(i,j,3) + st%h(i+1,j,3))) / tot, rel=.true., thr=1.0e-10, &
                  more="hybrid fraction is the harmonic mean for layers below the shallower bottom")
  fx%G%bathyT(i+1,j) = b_sav
  call end_bt(fx, st)

  ! The hybrid weights of the meridional direction follow in the same way, with the layers of a column.
  call init_bt(fx, st, "bt_btcalc_hybrid_v", [character(len=60) :: 'USE_BT_CONT_TYPE = False', &
               'BT_THICK_SCHEME = HYBRID'])
  call start_bt(fx, st)
  i = is + 2 ; j = js + 2
  b_sav = fx%G%bathyT(i,j+1)
  fx%G%bathyT(i,j+1) = 800.0 * fx%US%m_to_Z
  do k=1,5
    st%h(i,j,k) = 200.0 * fx%GV%m_to_H ; st%h(i,j+1,k) = 160.0 * fx%GV%m_to_H
  enddo
  call btcalc(st%h, fx%G, fx%GV, st%CS)
  call check_real(error, st%CS%frhatv(i,j,5), hb / tot * 0.0 + (wt * 180.0 + (1.0-wt) * 2.0*200.0*160.0/360.0) / &
                  (4.0*180.0 + wt * 180.0 + (1.0-wt) * 2.0*200.0*160.0/360.0), rel=.true., thr=1.0e-10, &
                  more="hybrid meridional fraction of the layer that straddles the shallower bottom")
  fx%G%bathyT(i,j+1) = b_sav
  call end_bt(fx, st)

  ! Specified weights at the velocity points are normalized, and the default scheme from the BT_cont_type
  ! needs them or the permission to use the hybrid scheme.
  call init_bt(fx, st, "bt_btcalc_given", [character(len=60) :: 'USE_BT_CONT_TYPE = True'])
  call start_bt(fx, st)
  allocate(hu(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,fx%GV%ke))
  allocate(hv(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,fx%GV%ke))
  do k=1,5 ; hu(:,:,k) = real(k) * 7.0 * fx%GV%m_to_H ; hv(:,:,k) = real(6-k) * 3.0 * fx%GV%m_to_H ; enddo
  call btcalc(st%h, fx%G, fx%GV, st%CS, h_u=hu, h_v=hv)
  do k=1,5
    call check_real(error, st%CS%frhatu(is+1,js+1,k), real(k)/15.0, rel=.true., thr=1.0e-12, &
                    more="zonal fractions from specified weights")
    call check_real(error, st%CS%frhatv(is+1,js+1,k), real(6-k)/15.0, rel=.true., thr=1.0e-12, &
                    more="meridional fractions from specified weights")
  enddo
  call btcalc(st%h, fx%G, fx%GV, st%CS, may_use_default=.true.)
  call check_real(error, st%CS%frhatu(is+1,js+1,2), 0.2, rel=.true., thr=1.0e-12, &
                  more="uniform layers give equal fractions with the default scheme")
  deallocate(hu, hv)
  call end_bt(fx, st)
end subroutine test_btcalc

!> The corrective mass source, which is the difference between the sea surface heights from the layer thicknesses
!! and from the barotropic solver.
subroutine test_mass_source(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(test_fixture_type), target :: fx ! The model setup
  type(bt_state) :: st ! The barotropic solver and its state
  integer :: i, j, k

  call init_bt(fx, st, "bt_mass_source", [character(len=60) :: 'USE_BT_CONT_TYPE = False', &
               'BT_THICK_SCHEME = ARITHMETIC'])
  call start_bt(fx, st)
  ! Layers that are 0.7 m too thick for the depth have a sea surface height of 0.7 m.
  do k=1,fx%GV%ke
    st%h(:,:,k) = (fx%G%bathyT(:,:) * fx%GV%Z_to_H + 0.7 * fx%GV%m_to_H) / real(fx%GV%ke)
  enddo
  call set_eta(fx, st, 3)
  call bt_mass_source(st%h, st%eta, .true., fx%G, fx%GV, st%CS)
  call check_real(error, st%CS%eta_cor(fx%G%isc+1,fx%G%jsc+1) * fx%GV%H_to_m, 0.2, rel=.true., thr=1.0e-10, &
                  more="correction is 0.7 m - 0.5 m")
  call bt_mass_source(st%h, st%eta, .false., fx%G, fx%GV, st%CS)
  call check_real(error, st%CS%eta_cor(fx%G%isc+1,fx%G%jsc+1) * fx%GV%H_to_m, 0.4, rel=.true., thr=1.0e-10, &
                  more="incremental correction adds to the previous one")
  call bt_mass_source(st%h, st%eta, .true., fx%G, fx%GV, st%CS)
  call check_real(error, st%CS%eta_cor(fx%G%isc+1,fx%G%jsc+1) * fx%GV%H_to_m, 0.2, rel=.true., thr=1.0e-10, &
                  more="setting the correction replaces it")
  ! A sea surface height that varies in space gives a correction that is the local difference.
  call set_eta(fx, st, 1)
  call bt_mass_source(st%h, st%eta, .true., fx%G, fx%GV, st%CS)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real(error, st%CS%eta_cor(i,j) * fx%GV%H_to_m, 0.7 - (st%eta(i,j) - eta_ref(fx)) * fx%GV%H_to_m, &
                    thr=1.0e-12, &
                    more="correction is the local difference between the heights")
  enddo ; enddo
  ! When the layers fit the depth and the sea surface height is flat there is no correction.
  do k=1,fx%GV%ke ; st%h(:,:,k) = fx%G%bathyT(:,:) * fx%GV%Z_to_H / real(fx%GV%ke) ; enddo
  call set_eta(fx, st, 0)
  call bt_mass_source(st%h, st%eta, .true., fx%G, fx%GV, st%CS)
  call check_real(error, maxval(abs(st%CS%eta_cor(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec))) * fx%GV%H_to_m, 0.0, &
                  thr=1.0e-12, more="no correction for consistent heights")
  call end_bt(fx, st)
end subroutine test_mass_source

!> A bound on the corrective mass source limits the rate at which it is applied.
subroutine test_mass_source_bound(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(test_fixture_type), target :: fx ! The model setup
  type(bt_state) :: st ! The barotropic solver and its state
  real :: bound ! The expected limit on the correction [H ~> m or kg m-2]
  integer :: i, j, k

  call init_bt(fx, st, "bt_mass_source_bound", [character(len=60) :: 'USE_BT_CONT_TYPE = False', &
               'BT_THICK_SCHEME = ARITHMETIC', 'BOUND_BT_CORRECTION = True', 'MAXVEL = 1.0e-6', &
               'DT_BT_FILTER = 0.0', 'DTBT = 300.0'])
  call start_bt(fx, st)
  do k=1,fx%GV%ke
    st%h(:,:,k) = (fx%G%bathyT(:,:) * fx%GV%Z_to_H + 0.7 * fx%GV%m_to_H) / real(fx%GV%ke)
  enddo
  call set_eta(fx, st, 0)
  call bt_mass_source(st%h, st%eta, .true., fx%G, fx%GV, st%CS)
  call check_real(error, st%CS%eta_cor(fx%G%isc+1,fx%G%jsc+1) * fx%GV%H_to_m, 0.7, rel=.true., thr=1.0e-10, &
                  more="correction before the bound")
  call step_bt(fx, st)
  ! The bound is the rate at which a velocity of a tenth of MAXVEL, through the 4 faces of a cell, changes the
  ! thickness, which is 0.1*maxvel*(2*dy*D + 2*dx*D)/(dx*dy) = 0.4*maxvel*D/dx in an interior cell of a flat bottom.
  bound = 0.1 * 1.0e-6 * fx%US%m_s_to_L_T * (4.0 * fx%G%bathyT(fx%G%isc+1,fx%G%jsc+1) * fx%GV%Z_to_H) / &
          fx%G%dxT(fx%G%isc+1,fx%G%jsc+1) * (dt_s * fx%US%s_to_T)
  call check_real(error, st%CS%eta_cor(fx%G%isc+1,fx%G%jsc+1), bound, rel=.true., thr=1.0e-10, &
                  more="correction is limited to the rate times the time step")
  call check(error, st%CS%eta_cor(fx%G%isc+1,fx%G%jsc+1) < 0.5*0.7*fx%GV%m_to_H, "the bound reduces the correction", &
             more="bound vs correction")
  ! A sink is bound in the same way, with the sign kept.
  do k=1,fx%GV%ke
    st%h(:,:,k) = (fx%G%bathyT(:,:) * fx%GV%Z_to_H - 0.7 * fx%GV%m_to_H) / real(fx%GV%ke)
  enddo
  call bt_mass_source(st%h, st%eta, .true., fx%G, fx%GV, st%CS)
  call step_bt(fx, st)
  call check_real(error, st%CS%eta_cor(fx%G%isc+1,fx%G%jsc+1), -bound, rel=.true., thr=1.0e-10, &
                  more="a sink is limited with its sign")
  call end_bt(fx, st)
end subroutine test_mass_source_bound

!> A fluid at rest with a flat sea surface stays at rest, and so does a uniform flow that is in the reference for the
!! Coriolis terms.
subroutine test_rest(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(test_fixture_type), target :: fx ! The model setup
  type(bt_state) :: st ! The barotropic solver and its state
  integer :: k, is, ie, js, je

  call init_bt(fx, st, "bt_rest", [character(len=60) :: 'USE_BT_CONT_TYPE = False', &
               'BT_THICK_SCHEME = ARITHMETIC'], f_mks=f_s1)
  call start_bt(fx, st)
  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
  call step_bt(fx, st)
  call check_real(error, maxval(abs(st%eta_out(is:ie,js:je))), 0.0, more="sea surface height stays flat")
  call check_real(error, maxval(abs(st%etaav(is:ie,js:je))), 0.0, more="time-averaged sea surface height stays flat")
  call check_real(error, maxval(abs(st%acc_u(is-1:ie,js:je,:))), 0.0, more="no zonal acceleration")
  call check_real(error, maxval(abs(st%acc_v(is:ie,js-1:je,:))), 0.0, more="no meridional acceleration")
  call check_real(error, maxval(abs(st%uhbtav(is-1:ie,js:je))), 0.0, more="no zonal transport")
  call check_real(error, maxval(abs(st%vhbtav(is:ie,js-1:je))), 0.0, more="no meridional transport")
  call end_bt(fx, st)

  ! The Coriolis terms that average the vorticity of three corners and use the thickness of the sea surface height
  ! keep a fluid at rest.
  call init_bt(fx, st, "bt_rest_unlin", [character(len=60) :: 'USE_BT_CONT_TYPE = False', &
               'BT_THICK_SCHEME = ARITHMETIC', 'SADOURNY = False', 'LINEARIZED_BT_CORIOLIS = False'], f_mks=f_s1)
  call start_bt(fx, st)
  call step_bt(fx, st)
  call check_real(error, maxval(abs(st%eta_out(is:ie,js:je))), 0.0, more="sea surface height stays flat")
  call check_real(error, maxval(abs(st%vhbtav(is:ie,js-1:je))), 0.0, more="no meridional transport")
  call end_bt(fx, st)

  ! A uniform zonal flow in periodic x, which is also the flow that the Coriolis terms were calculated from, is
  ! steady: the Coriolis acceleration from the change in the velocity vanishes with it.
  call init_bt(fx, st, "bt_rest_flow", [character(len=60) :: 'USE_BT_CONT_TYPE = False', &
               'BT_THICK_SCHEME = ARITHMETIC'], f_mks=f_s1)
  do k=1,fx%GV%ke
    st%u(:,:,k) = 0.3 * fx%US%m_s_to_L_T ; st%Ucor(:,:,k) = 0.3 * fx%US%m_s_to_L_T
  enddo
  call start_bt(fx, st)
  call step_bt(fx, st)
  call check_real(error, maxval(abs(st%eta_out(is:ie,js:je))), 0.0, thr=1.0e-14*fx%GV%m_to_H, &
                  more="sea surface height stays flat with a uniform flow")
  call check_real(error, maxval(abs(st%vhbtav(is:ie,js-1:je))) * fx%GV%H_to_m * fx%US%L_to_m**2 * fx%US%s_to_T, 0.0, &
                  thr=1.0e-8, more="no meridional transport with a uniform flow")
  call check_real(error, minval(st%uhbtav(is-1:ie,js+1:je-1)) / st%uhbtav(is,js+1), 1.0, thr=1.0e-12, &
                  more="uniform zonal transport")
  call end_bt(fx, st)
end subroutine test_rest

!> A uniform acceleration with no rotation accelerates the barotropic flow uniformly, so that the barotropic solver
!! contributes nothing to the layer accelerations.  A viscous remnant that is the same everywhere reduces the
!! velocity by a fixed fraction of the remaining velocity at each barotropic step.
subroutine test_uniform_accel(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(test_fixture_type), target :: fx ! The model setup
  type(bt_state) :: st ! The barotropic solver and its state
  character(len=60) :: params(4)
  real :: a ! The acceleration [L T-2 ~> m s-2]
  real :: dtbt, q, usum, be, dt_filt ! The barotropic time step [T ~> s], the remnant at each step [nondim], the
                  ! time-mean transport velocity [L T-1 ~> m s-1], the weight of the new velocity [nondim] and the
                  ! half-width of the filter [T ~> s]
  real :: rem ! The viscous remnant after a baroclinic step [nondim]
  integer :: is, js, mode, nstep

  nstep = nint(dt_s / dtbt_s)
  is = 0 ; js = 0
  do mode=1,4
    params(1:2) = [character(len=60) :: 'USE_BT_CONT_TYPE = False', 'BT_THICK_SCHEME = ARITHMETIC']
    params(3) = 'DTBT = 300.0'
    select case (mode)
      case (1) ; params(4) = 'DT_BT_FILTER = 0.0' ; rem = 1.0
      case (2) ; params(4) = 'DT_BT_FILTER = 0.0' ; rem = 0.5
      case (3) ; params(4) = 'BT_STRONG_DRAG = True' ; rem = 0.5
      case default ; params(4) = 'DT_BT_FILTER = 0.0' ; rem = 1.0
    end select
    call init_bt(fx, st, "bt_uniform_accel", params)
    call start_bt(fx, st)
    is = fx%G%isc ; js = fx%G%jsc
    a = 2.0e-4 / fx%US%L_T2_to_m_s2
    st%bc_u(:,:,:) = a
    call set_eta(fx, st, 0)
    if (mode == 4) then
      ! A bottom stress of 0.1 Pa, which the baroclinic solver has not applied to the lowest layer, decelerates the
      ! barotropic flow by the stress over the mass per unit area of the column.
      allocate(st%taux_bot(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed), source=0.1*fx%US%Pa_to_RLZ_T2)
      allocate(st%tauy_bot(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB), source=0.0)
      a = -0.1 * fx%US%Pa_to_RLZ_T2 * fx%GV%RZ_to_H / (fx%G%bathyT(is,js) * fx%GV%Z_to_H)
      st%bc_u(:,:,:) = 0.0
    endif
    st%vr_u(:,:,:) = rem ; st%vr_v(:,:,:) = rem
    call step_bt(fx, st)
    dtbt = dtbt_s * fx%US%s_to_T
    be = 0.1
    q = rem**(1.0/real(nstep))
    if (mode == 3) q = real(nstep) * rem / (1.0 + real(nstep-1) * rem)
    ! With the strong drag the filter has the default width, so find the time-average with its weights.
    dt_filt = 0.0 ; if (mode == 3) dt_filt = 0.125*dt_s*fx%US%s_to_T
    call average_with_filter(nstep, dtbt, dt_filt, a, q, be, usum)
    call check_real(error, st%CS%ubtav(is,js+1) * fx%US%L_T_to_m_s, usum * fx%US%L_T_to_m_s, rel=.true., &
                    thr=1.0e-10, more="time-mean barotropic velocity of a uniform acceleration")
    call check_real(error, st%CS%ubtav(is+3,js+2) / st%CS%ubtav(is,js+1), 1.0, thr=1.0e-12, &
                    more="uniform barotropic velocity")
    call check_real(error, st%uhbtav(is,js+1) * fx%GV%H_to_m * fx%US%L_to_m**2 * fx%US%s_to_T, &
                    usum * fx%US%L_T_to_m_s * 1000.0 * fx%G%dyCu(is,js+1) * fx%US%L_to_m, rel=.true., &
                    thr=1.0e-8, more="transport is the velocity times the depth and the width")
    call check_real(error, maxval(abs(st%eta_out(is:fx%G%iec,js:fx%G%jec) - eta_ref(fx))), 0.0, &
                    thr=1.0e-12*(1.0 + abs(eta_ref(fx))), &
                  more="a uniform zonal flow does not change the sea surface height")
    if (mode < 3) &
      call check_real(error, maxval(abs(st%acc_u(is-1:fx%G%iec,js:fx%G%jec,:))) * fx%US%L_T2_to_m_s2, 0.0, &
                      thr=1.0e-12, more="the barotropic solver adds no acceleration to a uniform forcing")
    if (mode == 4) deallocate(st%taux_bot, st%tauy_bot)
    call end_bt(fx, st)
  enddo
end subroutine test_uniform_accel

!> The time-mean of the transport velocity, with the weights of the default filter, of a uniform acceleration with
!! a constant remnant fraction at each step
subroutine average_with_filter(nstep, dtbt, dt_filt, a, q, be, ubtav, u_init)
  integer, intent(in)  :: nstep   !< The number of barotropic time steps in the baroclinic step
  real,    intent(in)  :: dtbt    !< The barotropic time step [T ~> s]
  real,    intent(in)  :: dt_filt !< The half-width of the filter [T ~> s]
  real,    intent(in)  :: a       !< The acceleration [L T-2 ~> m s-2]
  real,    intent(in)  :: q       !< The fraction of the velocity that remains at each step [nondim]
  real,    intent(in)  :: be      !< The weight of the new velocity in the projected transport [nondim]
  real,    intent(out) :: ubtav   !< The time-mean transport velocity [L T-1 ~> m s-1]
  real, optional, intent(in) :: u_init !< The initial velocity, by default 0 [L T-1 ~> m s-1]
  ! Local variables
  real :: wt_vel(nstep+10), wt_trans(nstep+11), u, uprev, trans, tot_trans ! The weights, the velocity and sums
  integer :: n, nf, nt

  nf = ceiling(dt_filt / dtbt) ; nt = nstep + nf
  do n=1,nt ; wt_vel(n) = filter_weight(n, nstep, dtbt, dt_filt) ; enddo
  wt_trans(nt+1) = 0.0
  do n=nt,1,-1 ; wt_trans(n) = wt_trans(n+1) + wt_vel(n) ; enddo
  tot_trans = sum(wt_trans(1:nt))
  u = 0.0 ; if (present(u_init)) u = u_init
  ubtav = 0.0
  do n=1,nt
    uprev = u
    u = q * (u + dtbt * a)
    trans = (1.0 + be) * u - be * uprev
    ubtav = ubtav + (wt_trans(n) / tot_trans) * trans
  enddo
end subroutine average_with_filter

!> The common part of the tests of a standing gravity wave in the zonal direction, which compares the solver
!! with the 2 x 2 recurrence
subroutine standing_wave(error, name, extra, be, project, filtered, cont_mode, tol, averaging, dyn_frac, dgeo_de, &
                         pf_amp, nonblocking)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  character(len=*), intent(in) :: name     !< A name for the test
  character(len=*), intent(in) :: extra(:) !< Lines of MOM_input text for the test
  real,             intent(in) :: be       !< The value of BEBT [nondim]
  logical,          intent(in) :: project  !< The value of BT_PROJECT_VELOCITY
  logical,          intent(in) :: filtered !< If true, the filter of the default width is used
  integer, optional, intent(in) :: cont_mode !< How the face areas are found: 0 (the default) from the depths,
                                  !! 1 from a BT_cont_type that describes uniform face areas, or 2 from this type
                                  !! with the reference transports that ADJUST_BT_CONT uses
  real,    optional, intent(in) :: tol   !< The relative tolerance of the comparisons, which is 1e-9 for the
                                  !! variants that follow the recurrence exactly [nondim]
  logical, optional, intent(in) :: averaging !< If true, the solver posts its diagnostics, which must not change
                                  !! the results
  real,    optional, intent(in) :: dyn_frac !< If present, the solver has a dynamic surface pressure under a rigid
                                  !! ice cover with a coefficient of this fraction of the gravitational
                                  !! acceleration, and the lines must turn on DYNAMIC_SURFACE_PRESSURE [nondim]
  real,    optional, intent(in) :: dgeo_de !< If present, the factor by which the geopotential responds to the sea
                                  !! surface height with the scalar self-attraction and loading in the lines [nondim]
  real,    optional, intent(in) :: pf_amp(2) !< If present, the amplitudes of the sea surface height that the pressure
                                  !! force of the baroclinic solver used at the start and end of the step [m]
  logical, optional, intent(in) :: nonblocking !< If true, the solver starts its halo updates and completes them
                                  !! later, which must not change the wave
  ! Local variables
  type(test_fixture_type), target :: fx ! The model setup
  type(bt_state) :: st ! The barotropic solver and its state
  real, allocatable :: a(:), U(:), a_pred(:) ! The amplitudes of the sea surface height [H ~> m or kg m-2] and
                  ! velocity [L T-1 ~> m s-1] at the ends of the steps, and the heights that the pressure force used
  real, allocatable :: wt_eta(:), wt_accel(:), wt_trans(:) ! The weights of the time steps [nondim]
  real :: dx, k0, K, D, g, dtbt, dt_filt ! The grid spacing [L], the wave numbers [L-1], the thickness [H], gravity
                  ! [L2 H-1 T-2], the barotropic time step [T] and the half width of the filter [T]
  real :: eta_exp, u_exp, uav_exp, etaav_exp, sum_eta, sum_acc, sum_tr, trans ! Expected values
  real :: xc, xf ! The positions of a tracer point and of the face to its east [L]
  real :: tl ! The relative tolerance of the comparisons [nondim]
  real :: dyn ! The coefficient of the dynamic surface pressure [L2 T-2 H-1 ~> m s-2]
  real :: pf0, pf1 ! The amplitudes of the sea surface height of the pressure force at the start and end [H ~> m]
  real :: gfac ! The factor that multiplies the gravitational acceleration [nondim]
  real :: e_ref ! The sea surface height of the fluid at rest [H ~> m or kg m-2]
  integer :: i, j, kk, n, nstep, nfilter, nt, is, ie, js, je, cm
  character(len=60), allocatable :: lines(:)

  cm = 0 ; if (present(cont_mode)) cm = cont_mode
  tl = 1.0e-9 ; if (present(tol)) tl = tol
  allocate(lines(size(extra)+4))
  lines(1:2) = [character(len=60) :: 'USE_BT_CONT_TYPE = False', 'BT_THICK_SCHEME = ARITHMETIC']
  if (cm > 0) lines(1:2) = [character(len=60) :: 'USE_BT_CONT_TYPE = True', 'BT_THICK_SCHEME = FROM_BT_CONT']
  lines(3) = 'DTBT = 300.0'
  write(lines(4), '("BEBT = ",F6.3)') be
  lines(5:) = extra
  call init_bt(fx, st, name, lines)
  gfac = 1.0 ; if (present(dgeo_de)) gfac = dgeo_de
  st%use_sal = present(dgeo_de)
  if (present(nonblocking)) fx%G%nonblocking_updates = nonblocking
  call start_bt(fx, st)
  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
  if (cm > 0) call fill_BT_cont(fx, st, cm == 2)
  dyn = 0.0
  if (present(dyn_frac)) then
    ! The dynamic pressure coefficient is the ice strength, which is the mean rigidity of the four faces of a cell
    ! over the square of the length scale and the time step, converted from a depth to a thickness.
    dyn = dyn_frac * fx%GV%g_Earth * fx%GV%H_to_Z
    allocate(st%forces%rigidity_ice_u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed))
    allocate(st%forces%rigidity_ice_v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB))
    st%forces%rigidity_ice_u(:,:) = dyn * (1.0e5*fx%US%m_to_L)**2 * (dtbt_s*fx%US%s_to_T) / (4.0 * fx%GV%H_to_Z)
    st%forces%rigidity_ice_v(:,:) = st%forces%rigidity_ice_u(1,1)
  endif
  call set_eta(fx, st, 1)
  pf0 = 0.0 ; pf1 = 0.0
  if (present(pf_amp)) then
    ! The pressure force at the start and end of the step used different sea surface heights.
    pf0 = pf_amp(1) * fx%GV%m_to_H ; pf1 = pf_amp(2) * fx%GV%m_to_H
    allocate(st%eta_PF_start(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed))
    do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
      st%eta_PF_start(i,j) = pf0 * cos(wave_number(fx%G) * (real(iw(fx%G,i) - is) + 0.5) * fx%G%dxT(is,js))
      st%eta_PF(i,j) = pf1 * cos(wave_number(fx%G) * (real(iw(fx%G,i) - is) + 0.5) * fx%G%dxT(is,js))
    enddo ; enddo
  endif
  call step_bt(fx, st, averaging=averaging)
  e_ref = eta_ref(fx)

  dx = fx%G%dxT(is,js) ; k0 = wave_number(fx%G) ; K = 2.0 * sin(0.5*k0*dx) / dx
  D = fx%G%bathyT(is,js) * fx%GV%Z_to_H ; g = fx%GV%g_Earth * fx%GV%H_to_Z
  nstep = nint(dt_s / dtbt_s) ; dtbt = dt_s * fx%US%s_to_T / real(nstep)
  nfilter = 0 ; dt_filt = 0.0
  if (filtered) then
    dt_filt = 0.125 * dt_s * fx%US%s_to_T ; nfilter = ceiling(dt_filt / dtbt)
  endif
  nt = nstep + nfilter
  allocate(a(0:nt), U(0:nt), a_pred(nt), wt_eta(nt), wt_accel(nt+1), wt_trans(nt+1))
  a(0) = amp_m * fx%GV%m_to_H ; U(0) = 0.0
  call wave_recurrence(nt, nstep, dtbt, K, D, gfac*g, be, project, a, U, a_pred, pf0, pf1, dyn)
  ! The weights of the time steps are those of the filter, and the time-means are accumulated from the ends.
  do n=1,nt ; wt_eta(n) = filter_weight(n, nstep, dtbt, dt_filt) ; enddo
  wt_accel(nt+1) = 0.0 ; wt_trans(nt+1) = 0.0
  do n=nt,1,-1 ; wt_accel(n) = wt_accel(n+1) + wt_eta(n) ; wt_trans(n) = wt_trans(n+1) + wt_eta(n) ; enddo
  eta_exp = 0.0 ; u_exp = 0.0 ; uav_exp = 0.0 ; etaav_exp = 0.0 ; sum_acc = 0.0
  do n=1,nt
    eta_exp = eta_exp + wt_eta(n) * a(n) / sum(wt_eta)
    u_exp = u_exp + wt_eta(n) * U(n) / sum(wt_eta)
    if (project) then
      trans = (1.0+be) * U(n) - be * U(n-1)
    else
      trans = be * U(n) + (1.0-be) * U(n-1)
    endif
    uav_exp = uav_exp + wt_trans(n) * trans / sum(wt_trans(1:nt))
    etaav_exp = etaav_exp + wt_accel(n) * a_pred(n) / sum(wt_accel(1:nt))
    sum_acc = sum_acc + wt_accel(n) * (U(n) - U(n-1)) / (dtbt * sum(wt_accel(1:nt)))
  enddo

  do j=js,je ; do i=is,ie
    xc = (real(i - is) + 0.5) * dx
    call check_real(error, (st%eta_out(i,j) - e_ref) * fx%GV%H_to_m, eta_exp * cos(k0*xc) * fx%GV%H_to_m, rel=.true., &
                    thr=tl, more="final sea surface height of the standing wave")
    call check_real(error, (st%etaav(i,j) - e_ref) * fx%GV%H_to_m, etaav_exp * cos(k0*xc) * fx%GV%H_to_m, rel=.true., &
                    thr=tl, more="time-mean sea surface height of the standing wave")
  enddo ; enddo
  do j=js,je ; do i=is-1,ie
    xf = real(i - is + 1) * dx
    call check_real(error, st%CS%ubtav(i,j) * fx%US%L_T_to_m_s, uav_exp * sin(k0*xf) * fx%US%L_T_to_m_s, &
                    thr=tl*abs(uav_exp)*fx%US%L_T_to_m_s, more="time-mean barotropic velocity of the standing wave")
    call check_real(error, st%uhbtav(i,j) * fx%GV%H_to_m * fx%US%L_to_m**2 * fx%US%s_to_T, &
                    uav_exp * sin(k0*xf) * D * fx%GV%H_to_m * fx%G%dy_Cu(i,j) * fx%US%L_to_m * fx%US%L_T_to_m_s, &
                    thr=10.0*tl*abs(uav_exp)*fx%US%L_T_to_m_s*1000.0*1.0e5, &
                    more="time-mean transport of the standing wave")
    do kk=1,fx%GV%ke
      call check_real(error, st%acc_u(i,j,kk) * fx%US%L_T2_to_m_s2, sum_acc * sin(k0*xf) * fx%US%L_T2_to_m_s2, &
                      thr=tl*abs(sum_acc)*fx%US%L_T2_to_m_s2, more="layer acceleration of the standing wave")
    enddo
  enddo ; enddo
  call check_real(error, maxval(abs(st%vhbtav(is:ie,js-1:je))), 0.0, thr=1.0e-8, &
                  more="no meridional transport of a zonal wave")
  ! The accelerations at the faces in the walls are not meaningful, so only the open faces are checked.
  call check_real(error, maxval(abs(st%acc_v(is:ie,js:je-1,:))) * fx%US%L_T2_to_m_s2, 0.0, thr=1.0e-12, &
                  more="no meridional acceleration of a zonal wave")
  call check(error, abs(eta_exp - a(0)) > 0.1*abs(a(0)), "the wave has changed substantially during the step", &
             more="wave amplitude change")
  ! The volume is conserved.
  call check_real(error, (area_sum(fx%G, st%eta_out - e_ref)) * fx%GV%H_to_m * fx%US%L_to_m**2, 0.0, &
                  thr=1.0e-8 * amp_m * fx%G%areaT(is,js) * fx%US%L_to_m**2, more="the mean sea surface height is 0")
  deallocate(a, U, a_pred, wt_eta, wt_accel, wt_trans, lines)
  if (associated(st%uh0)) deallocate(st%uh0, st%vh0, st%u_uh0, st%v_vh0)
  if (associated(st%forces%rigidity_ice_u)) deallocate(st%forces%rigidity_ice_u, st%forces%rigidity_ice_v)
  if (associated(st%eta_PF_start)) deallocate(st%eta_PF_start)
  if (present(nonblocking)) fx%G%nonblocking_updates = .false.
  call end_bt(fx, st)
end subroutine standing_wave

!> Fill the BT_cont_type with the uniform face areas that the bottom depths give for velocities that are much smaller
!! than the velocities at which the fit changes, and optionally the reference transports that match them, which are
!! linear in the velocities that are beyond the range of the fit, so that the curve fits of ADJUST_BT_CONT are extended
!! with no change to the transports.
subroutine fill_BT_cont(fx, st, with_uh0)
  type(test_fixture_type), intent(in)    :: fx   !< The model setup
  type(bt_state),          intent(inout) :: st   !< The state, with a BT_cont_type that has been allocated
  logical,                 intent(in)    :: with_uh0 !< If true, set up reference transports
  ! Local variables
  real :: Dh ! The total thickness [H ~> m or kg m-2]
  real :: u_ref ! The reference velocity beyond the range of the fit [L T-1 ~> m s-1]
  integer :: i, j, k

  Dh = fx%G%bathyT(fx%G%isc,fx%G%jsc) * fx%GV%Z_to_H
  u_ref = 0.05 / fx%US%L_T_to_m_s
  do j=fx%G%jsd,fx%G%jed ; do i=fx%G%IsdB,fx%G%IedB
    st%BT_cont%FA_u_EE(i,j) = fx%G%mask2dCu(i,j) * Dh * fx%G%dy_Cu(i,j)
    st%BT_cont%FA_u_E0(i,j) = st%BT_cont%FA_u_EE(i,j) ; st%BT_cont%FA_u_W0(i,j) = st%BT_cont%FA_u_EE(i,j)
    st%BT_cont%FA_u_WW(i,j) = st%BT_cont%FA_u_EE(i,j)
    st%BT_cont%uBT_EE(i,j) = -0.01 / fx%US%L_T_to_m_s ; st%BT_cont%uBT_WW(i,j) = 0.01 / fx%US%L_T_to_m_s
    do k=1,fx%GV%ke ; st%BT_cont%h_u(i,j,k) = Dh / real(fx%GV%ke) ; enddo
  enddo ; enddo
  do j=fx%G%JsdB,fx%G%JedB ; do i=fx%G%isd,fx%G%ied
    st%BT_cont%FA_v_NN(i,j) = fx%G%mask2dCv(i,j) * Dh * fx%G%dx_Cv(i,j)
    st%BT_cont%FA_v_N0(i,j) = st%BT_cont%FA_v_NN(i,j) ; st%BT_cont%FA_v_S0(i,j) = st%BT_cont%FA_v_NN(i,j)
    st%BT_cont%FA_v_SS(i,j) = st%BT_cont%FA_v_NN(i,j)
    st%BT_cont%vBT_NN(i,j) = -0.01 / fx%US%L_T_to_m_s ; st%BT_cont%vBT_SS(i,j) = 0.01 / fx%US%L_T_to_m_s
    do k=1,fx%GV%ke ; st%BT_cont%h_v(i,j,k) = Dh / real(fx%GV%ke) ; enddo
  enddo ; enddo
  if (with_uh0) then
    allocate(st%uh0(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,fx%GV%ke), source=0.0)
    allocate(st%vh0(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,fx%GV%ke), source=0.0)
    allocate(st%u_uh0(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,fx%GV%ke), source=0.0)
    allocate(st%v_vh0(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,fx%GV%ke), source=0.0)
    ! The velocities alternate in sign to extend both ends of the fits, and the transports are those of the fits.
    do k=1,fx%GV%ke ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%IsdB,fx%G%IedB
      st%u_uh0(i,j,k) = u_ref * (1.0 - 2.0*real(modulo(i,2)))
      st%uh0(i,j,k) = st%BT_cont%FA_u_EE(i,j) / real(fx%GV%ke) * st%u_uh0(i,j,k)
    enddo ; enddo ; enddo
    do k=1,fx%GV%ke ; do j=fx%G%JsdB,fx%G%JedB ; do i=fx%G%isd,fx%G%ied
      st%v_vh0(i,j,k) = u_ref * (1.0 - 2.0*real(modulo(j,2)))
      st%vh0(i,j,k) = st%BT_cont%FA_v_NN(i,j) / real(fx%GV%ke) * st%v_vh0(i,j,k)
    enddo ; enddo ; enddo
  endif
end subroutine fill_BT_cont

!> A standing gravity wave, stepped forward-backward with no filter and the default projection of the velocity.
subroutine test_standing_wave(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  ! With BEBT = 0 and no projection the scheme is the classic forward-backward scheme.
  call standing_wave(error, "bt_wave_fb", [character(len=60) :: 'DT_BT_FILTER = 0.0', &
                     'BT_PROJECT_VELOCITY = False'], 0.0, .false., .false.)
end subroutine test_standing_wave

!> Standing gravity waves with the other weightings of the velocities.
subroutine test_standing_wave_bebt(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call standing_wave(error, "bt_wave_bebt", [character(len=60) :: 'DT_BT_FILTER = 0.0', &
                     'BT_PROJECT_VELOCITY = False'], 0.2, .false., .false.)
  call standing_wave(error, "bt_wave_proj", [character(len=60) :: 'DT_BT_FILTER = 0.0', &
                     'BT_PROJECT_VELOCITY = True'], 0.2, .true., .false.)
end subroutine test_standing_wave_bebt

!> The final sea surface height and the time-means use the weights of the filter that ramp down linearly.
subroutine test_filter(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  ! The default filter has a half-width of an eighth of the baroclinic step, which is 1.25 barotropic steps, so the
  ! weights are 1/4, 1, 1, 1 and 1/4 around the end of the baroclinic step and 2 extra steps are taken.
  call standing_wave(error, "bt_wave_filter", [character(len=60) :: 'BT_PROJECT_VELOCITY = False'], &
                     0.2, .false., .true.)
  call standing_wave(error, "bt_wave_filter_proj", [character(len=60) :: 'BT_PROJECT_VELOCITY = True'], &
                     0.1, .true., .true.)
end subroutine test_filter

!> Uniform face areas from a BT_cont_type give the same wave as the face areas of the bottom depth, also when
!! the transports are integrated in time and when the curve fits are extended to the reference transports.
subroutine test_standing_wave_cont(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call standing_wave(error, "bt_wave_cont", [character(len=60) :: 'DT_BT_FILTER = 0.0', &
                     'BT_PROJECT_VELOCITY = False'], 0.2, .false., .false., 1)
  call standing_wave(error, "bt_wave_cont_int", [character(len=60) :: 'DT_BT_FILTER = 0.0', &
                     'BT_PROJECT_VELOCITY = False', 'INTEGRAL_BT_CONTINUITY = True'], 0.2, .false., .false., 1)
  call standing_wave(error, "bt_wave_cont_adj", [character(len=60) :: 'DT_BT_FILTER = 0.0', &
                     'BT_PROJECT_VELOCITY = False', 'ADJUST_BT_CONT = True'], 0.2, .false., .false., 2)
  call standing_wave(error, "bt_wave_cont_int_adj", [character(len=60) :: 'DT_BT_FILTER = 0.0', &
                     'BT_PROJECT_VELOCITY = True', 'INTEGRAL_BT_CONTINUITY = True', 'ADJUST_BT_CONT = True'], &
                     0.2, .true., .false., 2)
end subroutine test_standing_wave_cont


!> Options that change the work that the solver does but not the standing wave, or only by the small effect of the
!! sea surface height on the face areas.
subroutine test_standing_wave_options(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  ! The face areas that evolve with the sea surface height of 0.5 m in a depth of 1000 m differ by a part in 2000.
  call standing_wave(error, "bt_wave_nonlin", [character(len=60) :: 'DT_BT_FILTER = 0.0', &
                     'BT_PROJECT_VELOCITY = False', 'NONLINEAR_BT_CONTINUITY = True', &
                     'NONLIN_BT_CONT_UPDATE_PERIOD = 1'], 0.2, .false., .false., tol=3.0e-3)
  ! A velocity that has zero difference from its initial value, a clip velocity that does not limit
  ! anything, and the narrow halos do not change the wave.
  call standing_wave(error, "bt_wave_halos", [character(len=60) :: 'DT_BT_FILTER = 0.0', &
                     'GRADUAL_BT_ICS = True', 'CLIP_BT_VELOCITY = True', 'BT_USE_WIDE_HALOS = False', &
                     'BT_PROJECT_VELOCITY = False'], 0.2, .false., .false.)
  ! Under a rigid ice cover the change of the sea surface height in a step adds a pressure that is 3/10 of the
  ! surface pressure force, which makes the wave 15% faster.
  call standing_wave(error, "bt_wave_dyn", [character(len=60) :: 'DT_BT_FILTER = 0.0', 'BT_PROJECT_VELOCITY = False', &
                     'DYNAMIC_SURFACE_PRESSURE = True', 'ICE_LENGTH_DYN_PSURF = 100000.0'], &
                     0.2, .false., .false., dyn_frac=0.3)
  ! The non-Boussinesq equations use the column mass, with the same wave.
  call standing_wave(error, "bt_wave_nonbous", [character(len=60) :: 'DT_BT_FILTER = 0.0', &
                     'BT_PROJECT_VELOCITY = False', 'BOUSSINESQ = False'], 0.2, .false., .false.)
  ! A scalar self-attraction and loading of 0.1 reduces the geopotential response to the sea surface height by a
  ! tenth, or increases it by a tenth with the sign convention that the parameter BAROTROPIC_TIDAL_SAL_BUG retains.
  call standing_wave(error, "bt_wave_sal", [character(len=60) :: 'DT_BT_FILTER = 0.0', 'BT_PROJECT_VELOCITY = False', &
                     'CALCULATE_SAL = True', 'SAL_SCALAR_APPROX = True', 'SAL_SCALAR_VALUE = 0.1', &
                     'BAROTROPIC_TIDAL_SAL_BUG = False'], 0.2, .false., .false., dgeo_de=0.9)
  call standing_wave(error, "bt_wave_sal_bug", [character(len=60) :: 'DT_BT_FILTER = 0.0', &
                     'BT_PROJECT_VELOCITY = False', 'CALCULATE_SAL = True', 'SAL_SCALAR_APPROX = True', &
                     'SAL_SCALAR_VALUE = 0.1', 'BAROTROPIC_TIDAL_SAL_BUG = True'], 0.2, .false., .false., dgeo_de=1.1)
  ! The pressure force of the baroclinic solver changes from the start to the end of the step.
  call standing_wave(error, "bt_wave_pf", [character(len=60) :: 'DT_BT_FILTER = 0.0', 'BT_PROJECT_VELOCITY = False'], &
                     0.2, .false., .false., pf_amp=[0.1, 0.3])
  call standing_wave(error, "bt_wave_visc_rem", [character(len=60) :: 'DT_BT_FILTER = 0.0', &
                     'BT_USE_VISC_REM_U_UH0 = True', 'ADJUST_BT_CONT = True', 'BT_PROJECT_VELOCITY = False'], &
                     0.2, .false., .false., 2)
  ! Non-blocking halo updates, which start the halo updates and complete them after other work, do not change the
  ! waves: with the face areas from the depths, with a BT_cont_type, in the non-Boussinesq equations, and with the
  ! diagnostics posted.
  call standing_wave(error, "bt_wave_nonblock", [character(len=60) :: 'DT_BT_FILTER = 0.0', &
                     'BT_PROJECT_VELOCITY = False'], 0.2, .false., .false., nonblocking=.true.)
  call standing_wave(error, "bt_wave_nonblock_cont", [character(len=60) :: 'DT_BT_FILTER = 0.0', &
                     'BT_PROJECT_VELOCITY = False'], 0.2, .false., .false., 1, nonblocking=.true., averaging=.true.)
  call standing_wave(error, "bt_wave_nonblock_nb", [character(len=60) :: 'DT_BT_FILTER = 0.0', &
                     'BT_PROJECT_VELOCITY = False', 'BOUSSINESQ = False'], 0.2, .false., .false., nonblocking=.true.)
end subroutine test_standing_wave_options

!> A flow on an f-plane that is in geostrophic balance with a sea surface height that varies in y, which has a
!! zonal velocity that follows from u = -g/f d(eta)/dy at the meridional faces, stays steady.
subroutine test_geostrophic(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call geostrophic(error, "bt_geo", [character(len=60) :: 'BT_PROJECT_VELOCITY = False', 'SADOURNY = True'], &
                   1.0e-9, adp_out=.true.)
  ! The nonlinear potential vorticity includes the sea surface height in the depth, which perturbs the balance by
  ! a part in 2000, and the Sadourny form of the Coriolis terms has the same balance for a flow that is uniform in x.
  call geostrophic(error, "bt_geo_nonlin", [character(len=60) :: 'LINEARIZED_BT_CORIOLIS = False', &
                   'BT_PROJECT_VELOCITY = True', 'SADOURNY = True', 'DEBUG = True', 'DEBUG_BT = True'], 3.0e-3)
  call geostrophic(error, "bt_geo_sadourny", [character(len=60) :: 'SADOURNY = True'], 3.0e-3)
end subroutine test_geostrophic

!> Check that a geostrophically balanced flow stays steady.
subroutine geostrophic(error, name, extra, tol, adp_out)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  character(len=*), intent(in) :: name     !< A name for the test
  character(len=*), intent(in) :: extra(:) !< Lines of MOM_input text for the test
  real,             intent(in) :: tol      !< The relative tolerance [nondim]
  logical, optional, intent(in) :: adp_out !< If true, check the accelerations that are stored for the baroclinic
                                           !! solver and are due to the barotropic pressure force and Coriolis force
  ! Local variables
  type(test_fixture_type), target :: fx ! The model setup
  type(bt_state) :: st ! The barotropic solver and its state
  logical :: do_adp ! True if the diagnostic accelerations are checked
  real :: pgf, cor ! The expected pressure force and Coriolis accelerations [L T-2 ~> m s-2]
  real, allocatable :: u_geo(:) ! The balanced zonal velocity in each row [L T-1 ~> m s-1]
  real :: c ! The balanced zonal velocity at a meridional face [L T-1 ~> m s-1]
  real :: g, f ! The gravitational acceleration [L2 H-1 T-2 ~> m s-2] and the Coriolis parameter [T-1 ~> s-1]
  integer :: i, j, k, is, ie, js, je
  character(len=60), allocatable :: lines(:)

  allocate(lines(size(extra)+3))
  lines(1:3) = [character(len=60) :: 'USE_BT_CONT_TYPE = False', 'BT_THICK_SCHEME = ARITHMETIC', 'DTBT = 300.0']
  lines(4:) = extra
  call init_bt(fx, st, name, lines, f_mks=f_s1)
  call start_bt(fx, st)
  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
  do_adp = .false. ; if (present(adp_out)) do_adp = adp_out
  if (do_adp) then
    allocate(st%ADp%bt_pgf_u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,fx%GV%ke), source=0.0)
    allocate(st%ADp%bt_pgf_v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,fx%GV%ke), source=0.0)
    allocate(st%ADp%bt_cor_u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed), source=0.0)
    allocate(st%ADp%bt_cor_v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB), source=0.0)
    allocate(st%ADp%diag_hfrac_u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,fx%GV%ke), source=0.0)
    allocate(st%ADp%diag_hfrac_v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,fx%GV%ke), source=0.0)
    allocate(st%ADp%visc_rem_u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,fx%GV%ke), source=0.0)
    allocate(st%ADp%visc_rem_v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,fx%GV%ke), source=0.0)
  endif
  call set_eta(fx, st, 4)
  g = fx%GV%g_Earth * fx%GV%H_to_Z ; f = f_s1 * fx%US%T_to_s
  allocate(u_geo(js:je))
  ! The Coriolis term at a meridional face uses the mean of the zonal velocities in the rows to its south and north.
  u_geo(js) = 0.0
  do j=js,je-1
    c = -g * (st%eta(is,j+1) - st%eta(is,j)) / (f * fx%G%dyCv(is,j))
    if (j == js) u_geo(js) = c
    u_geo(j+1) = 2.0*c - u_geo(j)
  enddo
  do k=1,fx%GV%ke ; do j=js,je ; st%u(:,j,k) = u_geo(j) ; enddo ; enddo
  call step_bt(fx, st, averaging=do_adp)

  call check(error, maxval(abs(u_geo)) * fx%US%L_T_to_m_s > 0.01, "the balanced flow is not negligible", &
             more="geostrophic velocity magnitude")
  do j=js,je ; do i=is,ie
    call check_real(error, st%eta_out(i,j) * fx%GV%H_to_m, st%eta(i,j) * fx%GV%H_to_m, thr=tol*amp_m, &
                    more="the sea surface height of a geostrophic flow is steady")
  enddo ; enddo
  do j=js,je ; do i=is-1,ie
    call check_real(error, st%CS%ubtav(i,j) * fx%US%L_T_to_m_s, u_geo(j) * fx%US%L_T_to_m_s, &
                    thr=tol*maxval(abs(u_geo))*fx%US%L_T_to_m_s, more="the geostrophic velocity is steady")
  enddo ; enddo
  call check_real(error, maxval(abs(st%vhbtav(is:ie,js:je-1))) * fx%GV%H_to_m * fx%US%L_to_m**2 * fx%US%s_to_T, &
                  0.0, thr=tol*1.0e-3*maxval(abs(u_geo))*fx%US%L_T_to_m_s*1000.0*1.0e5, &
                  more="a geostrophic flow has no meridional transport")
  if (do_adp) then
    ! The pressure force of the sea surface tilt and the Coriolis force on the mean of the velocities in the rows
    ! to the south and north of a meridional face cancel, and pbce equals the barotropic gtot, so the whole of
    ! the pressure force acts on every layer.
    do j=js,je-1 ; do i=is,ie
      pgf = -g * (st%eta(i,j+1) - st%eta(i,j)) / fx%G%dyCv(i,j)
      cor = -f * 0.5 * (u_geo(j) + u_geo(j+1))
      call check_real(error, st%ADp%bt_cor_v(i,j) * fx%US%L_T2_to_m_s2, cor * fx%US%L_T2_to_m_s2, &
                      thr=tol*abs(cor)*fx%US%L_T2_to_m_s2, more="stored meridional Coriolis acceleration")
      do k=1,fx%GV%ke
        call check_real(error, st%ADp%bt_pgf_v(i,j,k) * fx%US%L_T2_to_m_s2, pgf * fx%US%L_T2_to_m_s2, &
                        thr=tol*abs(pgf)*fx%US%L_T2_to_m_s2, more="stored meridional pressure force acceleration")
      enddo
    enddo ; enddo
    call check_real(error, maxval(abs(st%ADp%bt_cor_u(is-1:ie,js:je))) * fx%US%L_T2_to_m_s2, 0.0, &
                    thr=tol*1.0e-4, more="no stored zonal Coriolis acceleration")
    call check_real(error, maxval(abs(st%ADp%bt_pgf_u(is-1:ie,js:je,:))) * fx%US%L_T2_to_m_s2, 0.0, &
                    thr=tol*1.0e-4, more="no stored zonal pressure force acceleration")
    call check_real(error, sum(st%ADp%diag_hfrac_u(is-1:ie,js:je,:)) / real(fx%GV%ke*(ie-is+2)*(je-js+1)), &
                    1.0/real(fx%GV%ke), thr=1.0e-12, more="stored layer fractions at u points")
    call check_real(error, minval(st%ADp%visc_rem_v(is:ie,js:je-1,:)), 1.0, thr=1.0e-12, &
                    more="stored viscous remnant at v points")
    deallocate(st%ADp%bt_pgf_u, st%ADp%bt_pgf_v, st%ADp%bt_cor_u, st%ADp%bt_cor_v, st%ADp%diag_hfrac_u, &
               st%ADp%diag_hfrac_v, st%ADp%visc_rem_u, st%ADp%visc_rem_v)
  endif
  deallocate(u_geo, lines)
  call end_bt(fx, st)
end subroutine geostrophic

!> Set up open boundary conditions on faces in the interior of the periodic domain.  Kind 1 has an eastern
!! boundary at face I = isc+2 with a specified transport of 3.0e6 m3 s-1 on each row, and a western boundary at
!! I = isc+5 with 1.0e6 m3 s-1.  Kind 2 has a northern boundary at J = jsc+1 with 3.0e6 m3 s-1 in each column and
!! a southern boundary at J = jsc+3 with 1.0e6 m3 s-1.  Kind 3 has an eastern Flather boundary at I = isc+2 and a
!! western boundary at I = isc+5 with a zero gradient, both with no flow and a sea surface height of 0 outside.
!! Kind 4 has the same, with a northern Flather boundary at J = jsc+1 and a southern boundary with a zero gradient
!! at J = jsc+3.  Kinds 5 and 6 are kinds 3 and 4 with the two boundaries exchanged, so that the western or southern
!! boundary is the Flather boundary and the eastern or northern boundary has the zero gradient.
subroutine build_bt_obc(fx, st, kind)
  type(test_fixture_type), intent(in)    :: fx   !< The model setup
  type(bt_state),          intent(inout) :: st   !< The state, whose OBC is allocated here
  integer,                 intent(in)    :: kind !< The set of boundaries that is built
  ! Local variables
  real :: trans_mks(2) ! The transports of the specified boundaries [m3 s-1]
  integer :: dir(2) ! The directions of the two boundaries
  integer :: n, i, j, k, f, G_isc, G_jsc

  trans_mks = [3.0e6, 1.0e6]
  select case (kind)
    case (1) ; dir = [OBC_DIRECTION_E, OBC_DIRECTION_W]
    case (2, 4, 6) ; dir = [OBC_DIRECTION_N, OBC_DIRECTION_S]
    case default ; dir = [OBC_DIRECTION_E, OBC_DIRECTION_W]
  end select
  G_isc = fx%G%isc ; G_jsc = fx%G%jsc
  allocate(st%OBC)
  st%OBC%OBC_pe = .true. ; st%OBC%number_of_segments = 2
  st%OBC%open_u_BCs_exist_globally = (kind == 3) .or. (kind == 5)
  st%OBC%open_v_BCs_exist_globally = (kind == 4) .or. (kind == 6)
  st%OBC%specified_u_BCs_exist_globally = (kind == 1) ; st%OBC%specified_v_BCs_exist_globally = (kind == 2)
  st%OBC%Flather_u_BCs_exist_globally = (kind == 3) .or. (kind == 5)
  st%OBC%Flather_v_BCs_exist_globally = (kind == 4) .or. (kind == 6)
  allocate(st%OBC%segment(2))
  allocate(st%OBC%segnum_u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed), source=0)
  allocate(st%OBC%segnum_v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB), source=0)
  do n=1,2
    associate (seg => st%OBC%segment(n))
      seg%on_pe = .true. ; seg%direction = dir(n) ; seg%specified = (kind < 3) ; seg%open = (kind >= 3)
      seg%Flather = (kind >= 3) .and. ((n == 1) .eqv. (kind < 5)) ; seg%gradient = (kind >= 3) .and. .not.seg%Flather
      seg%is_E_or_W = (kind == 1) .or. (kind == 3) .or. (kind == 5)
      seg%is_N_or_S = .not.seg%is_E_or_W
      if (seg%is_N_or_S) then
        f = G_jsc + 1 + 2*(n-1)
        seg%HI%JsdB = f ; seg%HI%JedB = f ; seg%HI%isd = fx%G%isc ; seg%HI%ied = fx%G%iec
        do i=fx%G%isc,fx%G%iec
          st%OBC%segnum_v(i,f) = n ; if (dir(n) == OBC_DIRECTION_S) st%OBC%segnum_v(i,f) = -n
        enddo
        allocate(seg%normal_vel(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,fx%GV%ke), source=0.0)
        allocate(seg%normal_trans(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,fx%GV%ke), source=0.0)
        do k=1,fx%GV%ke
          seg%normal_trans(:,:,k) = trans_mks(n) / real(fx%GV%ke) / (fx%GV%H_to_m * fx%US%L_to_m**2 * fx%US%s_to_T)
        enddo
        if ((kind == 4) .or. (kind == 6)) then
          allocate(seg%normal_vel_bt(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB), source=0.0)
          allocate(seg%SSH(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB), source=0.0)
        endif
      else
        f = G_isc + 2 + 3*(n-1)
        seg%HI%IsdB = f ; seg%HI%IedB = f ; seg%HI%jsd = fx%G%jsc ; seg%HI%jed = fx%G%jec
        do j=fx%G%jsc,fx%G%jec
          st%OBC%segnum_u(f,j) = n ; if (dir(n) == OBC_DIRECTION_W) st%OBC%segnum_u(f,j) = -n
        enddo
        allocate(seg%normal_vel(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,fx%GV%ke), source=0.0)
        allocate(seg%normal_trans(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,fx%GV%ke), source=0.0)
        do k=1,fx%GV%ke
          seg%normal_trans(:,:,k) = trans_mks(n) / real(fx%GV%ke) / (fx%GV%H_to_m * fx%US%L_to_m**2 * fx%US%s_to_T)
        enddo
        if ((kind == 3) .or. (kind == 5)) then
          allocate(seg%normal_vel_bt(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed), source=0.0)
          allocate(seg%SSH(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed), source=0.0)
        endif
      endif
    end associate
  enddo
end subroutine build_bt_obc

!> Release the arrays of the boundaries that build_bt_obc set up
subroutine free_bt_obc(st)
  type(bt_state), intent(inout) :: st !< The state, whose OBC is deallocated
  integer :: n

  do n=1,st%OBC%number_of_segments
    if (allocated(st%OBC%segment(n)%normal_vel)) deallocate(st%OBC%segment(n)%normal_vel)
    if (allocated(st%OBC%segment(n)%normal_trans)) deallocate(st%OBC%segment(n)%normal_trans)
    if (allocated(st%OBC%segment(n)%normal_vel_bt)) deallocate(st%OBC%segment(n)%normal_vel_bt)
    if (allocated(st%OBC%segment(n)%SSH)) deallocate(st%OBC%segment(n)%SSH)
  enddo
  deallocate(st%OBC%segment, st%OBC%segnum_u, st%OBC%segnum_v)
  deallocate(st%OBC)
end subroutine free_bt_obc

!> Boundaries with specified transports carry exactly those transports.  A boundary face is an edge of the
!! domain, so its transport changes only the cell on the interior side, and the other faces conserve the volume, so
!! the volume of the whole domain changes by the transport that crosses the boundaries in the time step.
subroutine test_obc_specified(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call obc_specified(error, "bt_obc_u", 1, [character(len=60) :: 'USE_BT_CONT_TYPE = False', &
                     'BT_THICK_SCHEME = ARITHMETIC'], 0)
  call obc_specified(error, "bt_obc_v", 2, [character(len=60) :: 'USE_BT_CONT_TYPE = False', &
                     'BT_THICK_SCHEME = ARITHMETIC'], 0)
  call obc_specified(error, "bt_obc_u_cont", 1, [character(len=60) :: 'USE_BT_CONT_TYPE = True', &
                     'BT_THICK_SCHEME = FROM_BT_CONT'], 1)
  call obc_specified(error, "bt_obc_v_cont", 2, [character(len=60) :: 'USE_BT_CONT_TYPE = True', &
                     'BT_THICK_SCHEME = FROM_BT_CONT', 'INTEGRAL_BT_CONTINUITY = True'], 1)
end subroutine test_obc_specified

!> Step the solver with a pair of boundaries with specified transports and check the transports and the volume.
subroutine obc_specified(error, name, kind, extra, cont_mode)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  character(len=*), intent(in) :: name     !< A name for the test
  integer,          intent(in) :: kind     !< The set of boundaries of build_bt_obc
  character(len=*), intent(in) :: extra(:) !< Lines of MOM_input text for the test
  integer,          intent(in) :: cont_mode !< 0 to use the depths for the face areas, or 1 to use a BT_cont_type
  ! Local variables
  type(test_fixture_type), target :: fx ! The model setup
  type(bt_state) :: st ! The barotropic solver and its state
  real :: vol ! The change in the volume of the domain [m3]
  real :: face_area ! The area of an open face [m2]
  integer :: i, j, is, ie, js, je
  character(len=60), allocatable :: lines(:)

  allocate(lines(size(extra)+4))
  lines(1:size(extra)) = extra
  lines(size(extra)+1:) = [character(len=60) :: 'DT_BT_FILTER = 0.0', 'DTBT = 300.0', 'BT_PROJECT_VELOCITY = False', &
                           'BEBT = 0.2']
  call init_bt(fx, st, name, lines)
  call build_bt_obc(fx, st, kind)
  call start_bt(fx, st)
  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
  if (cont_mode > 0) call fill_BT_cont(fx, st, .false.)
  call set_eta(fx, st, 0)
  call step_bt(fx, st)

  face_area = fx%G%bathyT(is,js) * fx%US%Z_to_m * fx%G%dy_Cu(is,js) * fx%US%L_to_m
  if (kind == 1) then
    do j=js,je
      call check_real(error, st%uhbtav(is+2,j) * fx%GV%H_to_m * fx%US%L_to_m**2 * fx%US%s_to_T, 3.0e6, rel=.true., &
                      thr=1.0e-9, more="specified transport at the eastern boundary")
      call check_real(error, st%uhbtav(is+5,j) * fx%GV%H_to_m * fx%US%L_to_m**2 * fx%US%s_to_T, 1.0e6, rel=.true., &
                      thr=1.0e-9, more="specified transport at the western boundary")
      call check_real(error, st%CS%ubtav(is+2,j) * fx%US%L_T_to_m_s, 3.0e6 / face_area, rel=.true., thr=1.0e-9, &
                      more="velocity at the eastern boundary is the transport over the face area")
    enddo
    vol = real(je-js+1) * (1.0e6 - 3.0e6) * dt_s
  else
    do i=is,ie
      call check_real(error, st%vhbtav(i,js+1) * fx%GV%H_to_m * fx%US%L_to_m**2 * fx%US%s_to_T, 3.0e6, rel=.true., &
                      thr=1.0e-9, more="specified transport at the northern boundary")
      call check_real(error, st%vhbtav(i,js+3) * fx%GV%H_to_m * fx%US%L_to_m**2 * fx%US%s_to_T, 1.0e6, rel=.true., &
                      thr=1.0e-9, more="specified transport at the southern boundary")
    enddo
    vol = real(ie-is+1) * (1.0e6 - 3.0e6) * dt_s
  endif
  call check_real(error, area_sum(fx%G, st%eta_out - eta_ref(fx)) * fx%GV%H_to_m * fx%US%L_to_m**2, vol, rel=.true., &
                  thr=1.0e-9, &
                  more="the volume of the domain changes by the transports through the boundaries")
  call free_bt_obc(st)
  nullify(st%OBC)
  deallocate(lines)
  call end_bt(fx, st)
end subroutine obc_specified

!> A fluid at rest with a quiescent exterior and a sea surface height of zero stays at rest with Flather and
!! zero-gradient boundaries.
subroutine test_obc_rest(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call obc_rest(error, "bt_obc_flather", 3, [character(len=60) :: 'USE_BT_CONT_TYPE = False', &
                'BT_THICK_SCHEME = ARITHMETIC', 'DTBT = 300.0'], 0)
end subroutine test_obc_rest

!> Step the solver with a pair of Flather and zero-gradient boundaries for a fluid at rest.
subroutine obc_rest(error, name, kind, extra, cont_mode, averaging)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  character(len=*), intent(in) :: name     !< A name for the test
  integer,          intent(in) :: kind     !< The set of boundaries of build_bt_obc, which is 3 or 4
  character(len=*), intent(in) :: extra(:) !< Lines of MOM_input text for the test
  integer,          intent(in) :: cont_mode !< 0 to use the depths for the face areas, or 1 to use a BT_cont_type
  logical, optional, intent(in) :: averaging !< If true, the solver posts its diagnostics
  ! Local variables
  type(test_fixture_type), target :: fx ! The model setup
  type(bt_state) :: st ! The barotropic solver and its state
  integer :: is, ie, js, je

  call init_bt(fx, st, name, extra)
  call build_bt_obc(fx, st, kind)
  call start_bt(fx, st)
  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
  if (cont_mode > 0) call fill_BT_cont(fx, st, .false.)
  call set_eta(fx, st, 0)
  call step_bt(fx, st, averaging=averaging)
  call check_real(error, maxval(abs(st%eta_out(is:ie,js:je) - eta_ref(fx))), 0.0, thr=1.0e-14*abs(eta_ref(fx)), &
                  more="sea surface height stays flat")
  call check_real(error, maxval(abs(st%uhbtav(is-1:ie,js:je))), 0.0, more="no zonal transport")
  call check_real(error, maxval(abs(st%vhbtav(is:ie,js-1:je))), 0.0, more="no meridional transport")
  call free_bt_obc(st)
  nullify(st%OBC)
  call end_bt(fx, st)
end subroutine obc_rest

!> A uniform zonal velocity that is beyond the CFL limit that CFL_TRUNCATE sets is reduced to 0.95 of that limit,
!! which is found with the baroclinic time step.
subroutine test_clip(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(test_fixture_type), target :: fx ! The model setup
  type(bt_state) :: st ! The barotropic solver and its state
  real :: cfac_u ! The fraction of the limit to which the zonal velocity is clipped [nondim]
  real :: sgn ! The sign of the velocity [nondim]
  real :: vlim ! The limit on the meridional velocity [m s-1]
  integer :: is, js, k, pass
  character(len=60) :: bug_line

  ! The zonal velocity is clipped to 0.95 of the limit, in either direction, by the bug that ASYMMETRIC_CLIP_BT_BUG
  ! retains, and to 0.9 of the limit without it, as the meridional velocity always is.
  do pass=1,4
    sgn = 1.0 ; if (modulo(pass,2) == 0) sgn = -1.0
    cfac_u = 0.95 ; bug_line = 'ASYMMETRIC_CLIP_BT_BUG = True'
    if (pass > 2) then ; cfac_u = 0.9 ; bug_line = 'ASYMMETRIC_CLIP_BT_BUG = False' ; endif
    call init_bt(fx, st, "bt_clip", [character(len=60) :: 'USE_BT_CONT_TYPE = False', &
                 'BT_THICK_SCHEME = ARITHMETIC', 'DTBT = 300.0', 'CLIP_BT_VELOCITY = True', 'CFL_TRUNCATE = 0.5', &
                 'DT_BT_FILTER = 0.0', bug_line])
    call start_bt(fx, st)
    is = fx%G%isc ; js = fx%G%jsc
    do k=1,fx%GV%ke
      st%u(:,:,k) = sgn * 200.0 / fx%US%L_T_to_m_s
      st%v(:,:,k) = sgn * 200.0 / fx%US%L_T_to_m_s
    enddo
    call step_bt(fx, st)
    ! The limit on the velocity is 0.5 cells per baroclinic step, because the solver passes its baroclinic time step to
    ! the truncation of the velocities in every barotropic step.
    call check_real(error, st%CS%ubtav(is,js+2) * fx%US%L_T_to_m_s, &
                    sgn * cfac_u * 0.5 * fx%G%dxCu(is,js+2) * fx%US%L_to_m / dt_s, rel=.true., thr=1.0e-9, &
                    more="the clipped zonal velocity")
    ! The meridional flow meets the walls, which slow it, so the clipped velocity is a bound for the mean over the step,
    ! which is reached at the start of the step: it is not exceeded, and is approached in the middle of the domain.
    vlim = 0.9 * 0.5 * (fx%G%areaT(is+2,js+1) / fx%G%dx_Cv(is+2,js+1)) * fx%US%L_to_m / dt_s
    call check(error, maxval(sgn * st%CS%vbtav(is:fx%G%iec,js:fx%G%jec-1)) * fx%US%L_T_to_m_s <= vlim*(1.0+1.0e-9), &
               more="the clipped meridional velocity does not exceed the limit")
    call check(error, maxval(sgn * st%CS%vbtav(is:fx%G%iec,js:fx%G%jec-1)) * fx%US%L_T_to_m_s >= 0.5*vlim, &
               more="the clipped meridional velocity is close to the limit")
    call end_bt(fx, st)
  enddo
end subroutine test_clip

end module MOM_barotropic_tests
