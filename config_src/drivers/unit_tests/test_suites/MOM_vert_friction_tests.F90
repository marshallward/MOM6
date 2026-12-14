! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the vertical viscosity: the coupling coefficients between layers (background, bottom boundary layer, mixed
!! layer, shear-driven, law-of-the-wall, ice shelf and GL90 contributions), the implicit solution for the velocities
!! and the viscous remnant, the velocity truncations and the ramping of the CFL truncation value.
!!
!! The implicit solve is written in terms of the thicknesses h_k and the coupling coefficients a_k across the
!! interfaces above each layer (with a_1 = 0 at the surface and a_(nz+1) the no-slip coupling to the sea floor),
!!    (h_k + dt (a_k + a_(k+1) + r_k)) u_k' - dt a_k u_(k-1)' - dt a_(k+1) u_(k+1)' = h_k u_k + [k = 1] dt tau / rho_0,
!! where r_k is a Rayleigh drag.  The tests set up the coupling coefficients by hand and compare the results with a
!! separate solution of this system written in MKS units, or they work out the coupling coefficients from their
!! definitions for layers of uniform thickness.  All expected values are in MKS units and are compared with results
!! converted to MKS units, so that a run with dimensional rescaling tests dimensional consistency.  The thicknesses
!! are given in meters and converted to the units of thickness of the model with GV%m_to_H, so that the tests apply
!! to both the Boussinesq and non-Boussinesq modes of the model.
module MOM_vert_friction_tests

use MOM_forcing_type, only : mech_forcing
use MOM_get_input, only : directories
use MOM_lateral_mixing_coeffs, only : VarMix_CS
use MOM_open_boundary, only : ocean_OBC_type
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, check_real_array, remove_files
use MOM_time_manager, only : set_time, time_type, set_calendar_type, NOLEAP
use MOM_variables, only : thermo_var_ptrs, vertvisc_type, accel_diag_ptrs, cont_diag_ptrs
use MOM_variables, only : ocean_internal_state
use MOM_vert_friction, only : vertvisc, vertvisc_remnant, vertvisc_coef, vertvisc_limit_vel, vertvisc_init
use MOM_vert_friction, only : vertvisc_end, updateCFLtruncationValue, vertvisc_CS
use MOM_vert_friction, only : find_coupling_coef, find_coupling_coef_gl90, vertFPmix
use MOM_wave_interface, only : wave_parameters_CS
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests
public :: vf_state, vf_setup, vf_finish, vf_fill, vf_coef, vf_run, vf_set_a, ref_solve, rho_ref, set_gprime
public :: lotw_ref, absf_u, absf_v, ref_hvel

real, parameter :: dt_s = 600.0    !< The time step of the viscosity calculation [s]
integer, parameter :: nzt = 5      !< The number of layers of the shared grid
real, parameter :: hm_uni = 200.0  !< The thickness of the layers in the uniform tests [m]
!> The parameters that every test uses unless it sets them
character(len=40), parameter :: default_lines(4) = [ character(len=40) :: &
    'KV = 1.0e-3', 'HBBL = 10.0', 'HMIX_FIXED = 20.0', 'BOTTOMDRAGLAW = False' ]

!> The model state, control structure and arrays that a test uses
type :: vf_state
  type(vertvisc_CS), pointer :: CS => NULL()   !< The vertical viscosity control structure
  type(ocean_internal_state) :: MIS            !< The pointers to the model state, which are not used
  type(accel_diag_ptrs) :: ADp                 !< The acceleration diagnostics
  type(cont_diag_ptrs) :: CDp                  !< The continuity diagnostics, which are not used
  type(directories) :: dirs                    !< The directories, which are not used
  integer, pointer :: ntrunc => NULL()         !< The number of velocity truncations
  type(mech_forcing) :: forces                 !< The mechanical forcing
  type(vertvisc_type) :: visc                  !< The viscosities and bottom drag
  type(thermo_var_ptrs) :: tv                  !< The thermodynamic state, which is empty
  type(VarMix_CS) :: VarMix                    !< The variable mixing coefficients, which are not used
  type(ocean_OBC_type), pointer :: OBC => NULL() !< The open boundary conditions, of which there are none
  real, allocatable :: u(:,:,:)                !< Zonal velocity [L T-1 ~> m s-1]
  real, allocatable :: v(:,:,:)                !< Meridional velocity [L T-1 ~> m s-1]
  real, allocatable :: h(:,:,:)                !< Layer thicknesses [H ~> m or kg m-2]
  real, allocatable :: dz(:,:,:)               !< Layer vertical extents [Z ~> m]
  real, allocatable :: taux_bot(:,:)           !< Zonal bottom stress [R L Z T-2 ~> Pa]
  real, allocatable :: tauy_bot(:,:)           !< Meridional bottom stress [R L Z T-2 ~> Pa]
end type vf_state

contains

!> Collect the tests of the vertical viscosity
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("parameters and defaults", test_init), &
    new_unittest("deprecated parameters and a second initialization", test_init_deprecated), &
    new_unittest("zero viscosity and no stress leave the velocities unchanged", test_zero), &
    new_unittest("uniform velocities are not changed without bottom drag", test_uniform), &
    new_unittest("implicit solve agrees with a tridiagonal solution in MKS units", test_solve), &
    new_unittest("two coupled layers agree with the closed form solution", test_two_layers), &
    new_unittest("momentum budget with wind stress, bottom drag and Rayleigh drag", test_momentum), &
    new_unittest("viscosity reduces the shear and strong viscosity mixes the column", test_shear), &
    new_unittest("viscous remnant is the response to a unit velocity", test_remnant), &
    new_unittest("coupling coefficients for uniform layers", test_coupling_uniform), &
    new_unittest("the same coefficients are found for u and v", test_uv_symmetry), &
    new_unittest("extra bottom boundary layer viscosity", test_extra_bbl), &
    new_unittest("bottom drag law coupling", test_bottom_drag), &
    new_unittest("bottom drag decelerates the lowest layer", test_bottom_decel), &
    new_unittest("surface mixed layer viscosity KV_ML_INVZ2", test_kv_ml), &
    new_unittest("shear-driven viscosities at tracer and corner points", test_kv_shear), &
    new_unittest("law of the wall floor and mixed layer coupling", test_lotw), &
    new_unittest("dynamic viscous mixed layer", test_dynamic_ml), &
    new_unittest("thicknesses at velocity points with upwinding", test_hvel_upwind), &
    new_unittest("ice shelf coupling", test_shelf), &
    new_unittest("direct stress over a mixed layer", test_direct_stress), &
    new_unittest("GL90 coupling coefficients", test_gl90_coef), &
    new_unittest("GL90 viscosity in the coupling coefficients", test_gl90_coupled), &
    new_unittest("velocity truncation and underflow", test_truncation), &
    new_unittest("ramping of the CFL truncation value", test_cfl_ramp), &
    new_unittest("nonlocal boundary layer stress increments", test_fpmix), &
    new_unittest("zero-gradient projection of thicknesses at open boundaries", test_obc), &
    new_unittest("columns with truncated velocities are written to files", test_trunc_file) ]
end subroutine collect_tests

! ----------------------------------------------------------------------------------------------------------------
!  Helpers
! ----------------------------------------------------------------------------------------------------------------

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

!> Set up a test: open its parameters, initialize the vertical viscosity and allocate the state.
subroutine vf_setup(fx, st, name, lines, fpmix, accel)
  type(test_fixture_type), intent(inout) :: fx    !< The model setup
  type(vf_state),          intent(inout) :: st    !< The state, which is allocated here
  character(len=*),        intent(in)    :: name  !< The name of the test, used for its parameter file
  character(len=*),        intent(in)    :: lines(:) !< Lines of MOM_input text for the test
  logical,       optional, intent(in)    :: fpmix !< If true, register the diagnostics of the nonlocal stress
  logical,       optional, intent(in)    :: accel !< If true, allocate the accelerations and transports that
                                                  !! are written out when velocities are truncated
  ! Local variables
  character(len=100), allocatable :: all_lines(:) ! The lines of the test and the default lines it does not set
  integer :: n, isd, ied, jsd, jed, IsdB, IedB, JsdB, JedB, nz

  allocate(all_lines(0))
  all_lines = [ character(len=100) :: lines ]
  do n=1,size(default_lines)
    if (.not.sets_key(lines, default_lines(n)(1:index(default_lines(n), ' ')-1))) &
      all_lines = [ all_lines, [ character(len=100) :: default_lines(n) ] ]
  enddo
  call test_fixture_init(fx, name, all_lines)
  allocate(st%ntrunc)
  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed
  IsdB = fx%G%IsdB ; IedB = fx%G%IedB ; JsdB = fx%G%JsdB ; JedB = fx%G%JedB ; nz = fx%GV%ke
  if (present(accel)) then ; if (accel) then
    allocate(st%MIS%u(IsdB:IedB,jsd:jed,nz), source=0.0) ; allocate(st%MIS%v(isd:ied,JsdB:JedB,nz), source=0.0)
    allocate(st%ADp%CAu(IsdB:IedB,jsd:jed,nz), st%ADp%PFu(IsdB:IedB,jsd:jed,nz), st%ADp%diffu(IsdB:IedB,jsd:jed,nz))
    allocate(st%ADp%CAv(isd:ied,JsdB:JedB,nz), st%ADp%PFv(isd:ied,JsdB:JedB,nz), st%ADp%diffv(isd:ied,JsdB:JedB,nz))
    st%ADp%CAu(:,:,:) = 1.0e-6 ; st%ADp%PFu(:,:,:) = 2.0e-6 ; st%ADp%diffu(:,:,:) = 3.0e-6
    st%ADp%CAv(:,:,:) = 1.0e-6 ; st%ADp%PFv(:,:,:) = 2.0e-6 ; st%ADp%diffv(:,:,:) = 3.0e-6
    allocate(st%CDp%uh(IsdB:IedB,jsd:jed,nz), source=1.0e3) ; allocate(st%CDp%vh(isd:ied,JsdB:JedB,nz), source=1.0e3)
  endif ; endif
  call vertvisc_init(st%MIS, fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, st%ADp, st%dirs, st%ntrunc, st%CS, &
                     fpmix=fpmix)
  allocate(st%u(IsdB:IedB,jsd:jed,nz), source=0.0)
  allocate(st%v(isd:ied,JsdB:JedB,nz), source=0.0)
  allocate(st%h(isd:ied,jsd:jed,nz), source=hm_uni*fx%GV%m_to_H)
  allocate(st%dz(isd:ied,jsd:jed,nz), source=hm_uni*fx%US%m_to_Z)
  allocate(st%taux_bot(IsdB:IedB,jsd:jed), source=0.0)
  allocate(st%tauy_bot(isd:ied,JsdB:JedB), source=0.0)
  allocate(st%forces%taux(IsdB:IedB,jsd:jed), source=0.0)
  allocate(st%forces%tauy(isd:ied,JsdB:JedB), source=0.0)
  allocate(st%forces%ustar(isd:ied,jsd:jed), source=0.0)
  st%VarMix%use_variable_mixing = .false.
end subroutine vf_setup

!> Release the vertical viscosity and the fixture
subroutine vf_finish(fx, st)
  type(test_fixture_type), intent(inout) :: fx !< The model setup
  type(vf_state),          intent(inout) :: st !< The state
  type(vf_state) :: blank ! A state with nothing allocated, which is copied over the state to release it

  call vertvisc_end(st%CS)
  deallocate(st%CS)
  deallocate(st%ntrunc)
  call test_fixture_end(fx)
  st = blank
end subroutine vf_finish

!> Set the layer thicknesses (in m, the same everywhere) and the velocities (in m s-1, the same everywhere)
subroutine vf_fill(fx, st, hm, uprof, vprof)
  type(test_fixture_type), intent(in)    :: fx    !< The model setup
  type(vf_state),          intent(inout) :: st    !< The state
  real,                    intent(in)    :: hm(:) !< The layer thicknesses [m]
  real,          optional, intent(in)    :: uprof(:) !< The zonal velocity in each layer [m s-1]
  real,          optional, intent(in)    :: vprof(:) !< The meridional velocity in each layer [m s-1]
  integer :: k

  do k=1,fx%GV%ke
    st%h(:,:,k) = hm(k) * fx%GV%m_to_H
    st%dz(:,:,k) = hm(k) * fx%US%m_to_Z
    if (present(uprof)) st%u(:,:,k) = uprof(k) * fx%US%m_s_to_L_T
    if (present(vprof)) st%v(:,:,k) = vprof(k) * fx%US%m_s_to_L_T
  enddo
end subroutine vf_fill

!> Find the coupling coefficients and effective thicknesses from the state
subroutine vf_coef(fx, st, dts)
  type(test_fixture_type), intent(in)    :: fx  !< The model setup
  type(vf_state),          intent(inout) :: st  !< The state
  real,                    intent(in)    :: dts !< The time step [s]

  call vertvisc_coef(st%u, st%v, st%h, st%dz, st%forces, st%visc, st%tv, dts*fx%US%s_to_T, fx%G, fx%GV, fx%US, &
                     st%CS, st%OBC, st%VarMix)
end subroutine vf_coef

!> Apply the vertical viscosity to the velocities in the state
subroutine vf_run(fx, st, dts, bot)
  type(test_fixture_type), intent(in)    :: fx  !< The model setup
  type(vf_state),          intent(inout) :: st  !< The state
  real,                    intent(in)    :: dts !< The time step [s]
  logical,       optional, intent(in)    :: bot !< If true, find the bottom stress

  if (present(bot)) then
    call vertvisc(st%u, st%v, st%h, st%forces, st%visc, dts*fx%US%s_to_T, st%OBC, st%ADp, st%CDp, fx%G, fx%GV, &
                  fx%US, st%CS, taux_bot=st%taux_bot, tauy_bot=st%tauy_bot)
  else
    call vertvisc(st%u, st%v, st%h, st%forces, st%visc, dts*fx%US%s_to_T, st%OBC, st%ADp, st%CDp, fx%G, fx%GV, &
                  fx%US, st%CS)
  endif
end subroutine vf_run

!> Set the coupling coefficients (in m s-1) and effective thicknesses (in m) at all of the velocity points
subroutine vf_set_a(fx, st, hm, am)
  type(test_fixture_type), intent(in)    :: fx    !< The model setup
  type(vf_state),          intent(inout) :: st    !< The state
  real,                    intent(in)    :: hm(:) !< The effective layer thicknesses [m]
  real,                    intent(in)    :: am(:) !< The coupling coefficients at the interfaces, with the
                                                  !! first being that at the surface [m s-1]
  integer :: k

  do k=1,fx%GV%ke
    st%CS%h_u(:,:,k) = hm(k) * fx%GV%m_to_H ; st%CS%h_v(:,:,k) = hm(k) * fx%GV%m_to_H
  enddo
  do k=1,fx%GV%ke+1
    st%CS%a_u(:,:,k) = am(k) * (fx%GV%m_to_H * fx%US%T_to_s)
    st%CS%a_v(:,:,k) = am(k) * (fx%GV%m_to_H * fx%US%T_to_s)
  enddo
end subroutine vf_set_a

!> The function that is 1 at the bottom and goes to 0 far above the bottom boundary layer
real function botfn(z)
  real, intent(in) :: z !< The height above the bottom divided by the boundary layer thickness [nondim]

  botfn = 1.0 / (1.0 + 0.09 * z**6)
end function botfn

!> Solve the implicit viscous system for a column in MKS units, with the surface stress F = dt tau / rho_0
subroutine ref_solve(hm, am, rm, dts, F, uold, unew)
  real, intent(in)  :: hm(:)   !< The layer thicknesses [m]
  real, intent(in)  :: am(:)   !< The coupling coefficients, with the surface value first [m s-1]
  real, intent(in)  :: rm(:)   !< The Rayleigh drag velocities [m s-1]
  real, intent(in)  :: dts     !< The time step [s]
  real, intent(in)  :: F       !< The surface stress times the time step over the density [m2 s-1 s]
  real, intent(in)  :: uold(:) !< The velocities before viscosity [m s-1]
  real, intent(out) :: unew(:) !< The velocities after viscosity [m s-1]
  real :: b(size(hm)), d(size(hm)), cp(size(hm)), dp(size(hm)) ! The diagonal, source and eliminated terms
  real :: sub, sup ! The sub- and super-diagonal elements of a row [m]
  integer :: k, n

  n = size(hm)
  do k=1,n
    b(k) = hm(k) + dts * (am(k) + am(k+1) + rm(k))
    d(k) = hm(k) * uold(k)
  enddo
  d(1) = d(1) + F
  cp(1) = -dts * am(2) / b(1) ; dp(1) = d(1) / b(1)
  do k=2,n
    sub = -dts * am(k) ; sup = -dts * am(k+1)
    cp(k) = sup / (b(k) - sub * cp(k-1))
    dp(k) = (d(k) - sub * dp(k-1)) / (b(k) - sub * cp(k-1))
  enddo
  unew(n) = dp(n)
  do k=n-1,1,-1
    unew(k) = dp(k) - cp(k) * unew(k+1)
  enddo
end subroutine ref_solve

!> The largest difference between the zonal velocities at the open u-points and the profile uexp, in MKS units
real function max_dev_u(fx, st, uexp)
  type(test_fixture_type), intent(in) :: fx      !< The model setup
  type(vf_state),          intent(in) :: st      !< The state
  real,                    intent(in) :: uexp(:) !< The expected velocity in each layer [m s-1]
  integer :: i, j, k

  max_dev_u = 0.0
  do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%IscB,fx%G%IecB
    if (fx%G%mask2dCu(i,j) > 0.5) max_dev_u = max(max_dev_u, abs(st%u(i,j,k)*fx%US%L_T_to_m_s - uexp(k)))
  enddo ; enddo ; enddo
end function max_dev_u

!> The largest difference between the meridional velocities at the open v-points and the profile vexp, in MKS units
real function max_dev_v(fx, st, vexp)
  type(test_fixture_type), intent(in) :: fx      !< The model setup
  type(vf_state),          intent(in) :: st      !< The state
  real,                    intent(in) :: vexp(:) !< The expected velocity in each layer [m s-1]
  integer :: i, j, k

  max_dev_v = 0.0
  do k=1,fx%GV%ke ; do j=fx%G%JscB,fx%G%JecB ; do i=fx%G%isc,fx%G%iec
    if (fx%G%mask2dCv(i,j) > 0.5) max_dev_v = max(max_dev_v, abs(st%v(i,j,k)*fx%US%L_T_to_m_s - vexp(k)))
  enddo ; enddo ; enddo
end function max_dev_v

!> The largest difference between the coupling coefficients at the open u-points in the interior and the
!! expected values, in MKS units, relative to the largest expected value
real function max_dev_au(fx, st, aexp)
  type(test_fixture_type), intent(in) :: fx      !< The model setup
  type(vf_state),          intent(in) :: st      !< The state
  real,                    intent(in) :: aexp(:) !< The expected coupling coefficients across each interface [m s-1]
  real :: scale ! The largest expected value [m s-1]
  integer :: i, j, k

  max_dev_au = 0.0 ; scale = maxval(abs(aexp))
  do k=1,fx%GV%ke+1 ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%IscB,fx%G%IecB
    if (fx%G%mask2dCu(i,j) > 0.5) &
      max_dev_au = max(max_dev_au, abs(st%CS%a_u(i,j,k)*(fx%US%s_to_T/fx%GV%m_to_H) - aexp(k)))
  enddo ; enddo ; enddo
  max_dev_au = max_dev_au / scale
end function max_dev_au

!> The same as max_dev_au for the coupling coefficients at the open v-points
real function max_dev_av(fx, st, aexp)
  type(test_fixture_type), intent(in) :: fx      !< The model setup
  type(vf_state),          intent(in) :: st      !< The state
  real,                    intent(in) :: aexp(:) !< The expected coupling coefficients across each interface [m s-1]
  real :: scale ! The largest expected value [m s-1]
  integer :: i, j, k

  max_dev_av = 0.0 ; scale = maxval(abs(aexp))
  do k=1,fx%GV%ke+1 ; do j=fx%G%JscB,fx%G%JecB ; do i=fx%G%isc,fx%G%iec
    if (fx%G%mask2dCv(i,j) > 0.5) &
      max_dev_av = max(max_dev_av, abs(st%CS%a_v(i,j,k)*(fx%US%s_to_T/fx%GV%m_to_H) - aexp(k)))
  enddo ; enddo ; enddo
  max_dev_av = max_dev_av / scale
end function max_dev_av

!> The reference density: the mass per unit area of a layer of 1 m of the model's fluid [kg m-3]
real function rho_ref(fx)
  type(test_fixture_type), intent(in) :: fx !< The model setup

  rho_ref = fx%GV%H_to_kg_m2 * fx%GV%m_to_H
end function rho_ref

!> The (positive) Coriolis parameter averaged to the corners above and below a u-point, in MKS units [s-1]
real function absf_u(fx, I, j)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  integer,                 intent(in) :: I  !< The i-index of the u-point
  integer,                 intent(in) :: j  !< The j-index of the u-point

  absf_u = 0.5 * (abs(fx%G%CoriolisBu(I,j-1)) + abs(fx%G%CoriolisBu(I,j))) * fx%US%s_to_T
end function absf_u

!> The (positive) Coriolis parameter averaged to the corners to either side of a v-point, in MKS units [s-1]
real function absf_v(fx, i, J)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  integer,                 intent(in) :: i  !< The i-index of the v-point
  integer,                 intent(in) :: J  !< The j-index of the v-point

  absf_v = 0.5 * (abs(fx%G%CoriolisBu(i-1,J)) + abs(fx%G%CoriolisBu(i,J))) * fx%US%s_to_T
end function absf_v

! ----------------------------------------------------------------------------------------------------------------
!  Tests
! ----------------------------------------------------------------------------------------------------------------

!> Test that the parameters are read with the right units and that the defaults are as documented
subroutine test_init(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx, fx2
  type(vf_state) :: st, st2
  logical :: bous

  call vf_setup(fx, st, "vf_init", [ character(len=60) :: 'KV = 2.5e-3', 'HBBL = 7.5', 'HMIX_FIXED = 30.0', &
      'KV_ML_INVZ2 = 0.4', 'KV_EXTRA_BBL = 0.02', 'CFL_TRUNCATE = 0.3', 'CFL_REPORT = 0.2', &
      'VEL_UNDERFLOW = 1.0e-9', 'HARMONIC_VISC = True', 'HARMONIC_BL_SCALE = 2.0', 'VON_KARMAN_CONST = 0.4', &
      'DIRECT_STRESS = True', 'HMIX_STRESS = 15.0', 'FIXED_DEPTH_LOTW_ML = True', 'LOTW_VISCOUS_ML_FLOOR = True', &
      'DYNAMIC_VISCOUS_ML = True', 'VERT_FRICTION_ANSWER_DATE = 20180101', 'CFL_TRUNCATE_RAMP_TIME = 100.0', &
      'CFL_TRUNCATE_START = 0.05', 'USE_GL90_IN_SSW = True', 'KD_GL90 = 2.0', 'HBBL_GL90 = 8.0', &
      'DEBUG = False'])
  bous = fx%GV%Boussinesq
  call check_real(error, st%CS%Kv * fx%GV%HZ_T_to_m2_s, 2.5e-3, rel=.true., thr=1.0e-12, more="KV in m2 s-1")
  call check_real(error, st%CS%Hbbl * fx%US%Z_to_m, 7.5, rel=.true., thr=1.0e-12, more="HBBL in m")
  call check_real(error, st%CS%Hmix * fx%US%Z_to_m, 30.0, rel=.true., thr=1.0e-12, more="HMIX_FIXED in m")
  call check_real(error, st%CS%Hmix_stress / fx%GV%m_to_H, 15.0, rel=.true., thr=1.0e-12, more="HMIX_STRESS in m")
  call check_real(error, st%CS%Kvml_invZ2 * fx%GV%HZ_T_to_m2_s, 0.4, rel=.true., thr=1.0e-12, more="KV_ML_INVZ2")
  call check_real(error, st%CS%Kv_extra_bbl * fx%GV%HZ_T_to_m2_s, 0.02, rel=.true., thr=1.0e-12, more="KV_EXTRA_BBL")
  call check_real(error, st%CS%CFL_trunc, 0.3, thr=1.0e-14, more="CFL_TRUNCATE")
  call check_real(error, st%CS%CFL_report, 0.2, thr=1.0e-14, more="CFL_REPORT")
  call check_real(error, st%CS%CFL_truncS, 0.05, thr=1.0e-14, more="CFL_TRUNCATE_START")
  call check_real(error, st%CS%CFL_truncE, 0.3, thr=1.0e-14, more="the final CFL truncation value")
  call check_real(error, st%CS%truncRampTime * fx%US%T_to_s, 100.0, rel=.true., thr=1.0e-12, &
                  more="CFL_TRUNCATE_RAMP_TIME in s")
  call check_real(error, st%CS%vel_underflow * fx%US%L_T_to_m_s, 1.0e-9, rel=.true., thr=1.0e-12, &
                  more="VEL_UNDERFLOW in m s-1")
  call check_real(error, st%CS%vonKar, 0.4, thr=1.0e-14, more="VON_KARMAN_CONST")
  call check_real(error, st%CS%Hbbl_gl90 * fx%US%Z_to_m, 8.0, rel=.true., thr=1.0e-12, more="HBBL_GL90 in m")
  call check_real(error, st%CS%kappa_gl90 / (fx%US%m_to_L * fx%US%Z_to_L * fx%GV%m_to_H * fx%US%T_to_s), 2.0, &
                  rel=.true., thr=1.0e-12, more="KD_GL90 in m2 s-1")
  call check(error, st%CS%harmonic_visc .and. st%CS%direct_stress .and. st%CS%fixed_LOTW_ML .and. &
             st%CS%apply_LOTW_floor .and. st%CS%dynamic_viscous_ML .and. st%CS%use_GL90_in_SSW .and. &
             .not.st%CS%bottomdraglaw, .true., more="the logical parameters")
  if (bous) call check(error, st%CS%answer_date, 20180101, more="VERT_FRICTION_ANSWER_DATE")
  if (.not.bous) call check(error, st%CS%answer_date, 20230701, &
       more="the answer date is at least 20230701 when not Boussinesq")
  call check(error, st%ntrunc, 0, more="the number of truncations starts at 0")
  call check(error, st%CS%initialized, .true., more="the control structure is initialized")
  call check(error, all(shape(st%CS%a_u) == [size(st%u,1), size(st%u,2), fx%GV%ke+1]), .true., more="a_u shape")
  call check(error, all(shape(st%CS%h_v) == [size(st%v,1), size(st%v,2), fx%GV%ke]), .true., more="h_v shape")
  call check(error, maxval(abs(st%CS%a_u)) + maxval(abs(st%CS%a_v)) + maxval(abs(st%CS%h_u)), 0.0, &
             more="the coupling coefficients and thicknesses start at zero")
  call vf_finish(fx, st)

  ! The defaults of the parameters that are not required
  call vf_setup(fx2, st2, "vf_init_defaults", [ character(len=60) :: 'KV = 1.0e-3' ])
  call check_real(error, st2%CS%CFL_trunc, 0.5, thr=1.0e-14, more="the default CFL_TRUNCATE")
  call check_real(error, st2%CS%CFL_report, 0.5, thr=1.0e-14, more="the default CFL_REPORT is CFL_TRUNCATE")
  call check_real(error, st2%CS%vonKar, 0.41, thr=1.0e-14, more="the default von Karman constant")
  call check_real(error, st2%CS%Kvml_invZ2, 0.0, thr=0.0, more="no mixed layer viscosity by default")
  call check_real(error, st2%CS%vel_underflow, 0.0, thr=0.0, more="no velocity underflow by default")
  call check_real(error, st2%CS%truncRampTime, 0.0, thr=0.0, more="no ramping of the CFL truncation by default")
  call check(error, st2%CS%answer_date, 99991231, more="the default answer date")
  call check(error, (.not.st2%CS%harmonic_visc) .and. (.not.st2%CS%direct_stress) .and. (.not.st2%CS%use_GL90_in_SSW) &
             .and. (.not.st2%CS%fixed_LOTW_ML), .true., more="the logical parameters are false by default")
  call vf_finish(fx2, st2)
end subroutine test_init

!> Test the deprecated KVML and KVBBL parameters and that a second initialization does nothing
subroutine test_init_deprecated(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(vf_state) :: st
  type(vertvisc_CS), pointer :: CS_before
  real :: Kv_before

  call vf_setup(fx, st, "vf_init_dep", [ character(len=60) :: 'KV = 1.0e-3', 'KVML = 0.3', 'KVBBL = 0.05' ])
  call check_real(error, st%CS%Kvml_invZ2 * fx%GV%HZ_T_to_m2_s, 0.3, rel=.true., thr=1.0e-12, &
                  more="KVML sets the mixed layer viscosity")
  call check_real(error, st%CS%Kv_extra_bbl * fx%GV%HZ_T_to_m2_s, 0.05 - 1.0e-3, rel=.true., thr=1.0e-10, &
                  more="KVBBL sets the extra bottom viscosity to KVBBL - KV")
  CS_before => st%CS
  Kv_before = st%CS%Kv
  call vertvisc_init(st%MIS, fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, st%ADp, st%dirs, st%ntrunc, st%CS)
  call check(error, associated(st%CS, CS_before), .true., more="a second initialization keeps the control structure")
  call check_real(error, st%CS%Kv, Kv_before, thr=0.0, more="a second initialization does not change it")
  call vf_finish(fx, st)
end subroutine test_init_deprecated

!> Test that velocities do not change without viscosity or stress
subroutine test_zero(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(vf_state) :: st
  real :: up(5), vp(5)

  up = [0.3, -0.2, 0.1, 0.4, -0.5] ; vp = [-0.1, 0.25, 0.35, -0.45, 0.05]
  call vf_setup(fx, st, "vf_zero", [ character(len=60) :: 'KV = 0.0' ])
  call vf_fill(fx, st, [200., 200., 200., 200., 200.], up, vp)
  call vf_coef(fx, st, dt_s)
  call check_real(error, maxval(abs(st%CS%a_u)) + maxval(abs(st%CS%a_v)), 0.0, thr=0.0, &
                  more="the coupling coefficients vanish with KV = 0")
  call vf_run(fx, st, dt_s)
  call check_real(error, max_dev_u(fx, st, up), 0.0, thr=1.0e-13, more="u is unchanged without viscosity or stress")
  call check_real(error, max_dev_v(fx, st, vp), 0.0, thr=1.0e-13, more="v is unchanged without viscosity or stress")
  call vf_finish(fx, st)
end subroutine test_zero

!> Test that a uniform velocity is not changed by viscosity when there is no bottom drag, and is when there is
subroutine test_uniform(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(vf_state) :: st
  real :: up(5), vp(5)

  up = 0.37 ; vp = -0.21
  call vf_setup(fx, st, "vf_uniform", [ character(len=60) :: 'KV = 1.0e-2' ])
  call vf_fill(fx, st, [100., 300., 50., 400., 150.], up, vp)
  call vf_coef(fx, st, dt_s)
  call check(error, minval(st%CS%a_u(fx%G%isc,fx%G%jsc,2:6)) > 0.0, .true., more="the viscous coupling is not zero")
  st%CS%a_u(:,:,6) = 0.0 ; st%CS%a_v(:,:,6) = 0.0
  call vf_run(fx, st, dt_s)
  call check_real(error, max_dev_u(fx, st, up), 0.0, thr=1.0e-12, more="uniform u is not changed")
  call check_real(error, max_dev_v(fx, st, vp), 0.0, thr=1.0e-12, more="uniform v is not changed")
  call vf_finish(fx, st)
end subroutine test_uniform

!> Test the implicit solve against a separate tridiagonal solution in MKS units
subroutine test_solve(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(vf_state) :: st
  real :: hm(5), am(6), rm(5), uo(5), vo(5), un(5), vn(5), tau_x, tau_y, F
  integer :: k

  hm = [50., 120., 300., 10., 80.] ; am = [0., 3.0e-3, 1.0e-3, 5.0e-3, 2.0e-4, 4.0e-3]
  rm = [0., 1.0e-4, 0., 2.0e-4, 5.0e-5]
  uo = [0.1, -0.2, 0.3, 0.05, -0.4] ; vo = [-0.3, 0.2, 0.1, -0.1, 0.25]
  tau_x = 0.1 ; tau_y = -0.05
  call vf_setup(fx, st, "vf_solve", [ character(len=60) :: 'KV = 1.0e-3' ])
  allocate(st%visc%Ray_u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,5), &
           st%visc%Ray_v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,5))
  do k=1,5
    st%visc%Ray_u(:,:,k) = rm(k) * (fx%GV%m_to_H * fx%US%T_to_s)
    st%visc%Ray_v(:,:,k) = rm(k) * (fx%GV%m_to_H * fx%US%T_to_s)
  enddo
  call vf_fill(fx, st, hm, uo, vo)
  call vf_set_a(fx, st, hm, am)
  st%forces%taux(:,:) = tau_x * fx%US%Pa_to_RLZ_T2 ; st%forces%tauy(:,:) = tau_y * fx%US%Pa_to_RLZ_T2
  call vf_run(fx, st, dt_s)
  F = dt_s * tau_x / rho_ref(fx)
  call ref_solve(hm, am, rm, dt_s, F, uo, un)
  call check_real(error, max_dev_u(fx, st, un), 0.0, thr=1.0e-11, more="u agrees with the tridiagonal solution")
  F = dt_s * tau_y / rho_ref(fx)
  call ref_solve(hm, am, rm, dt_s, F, vo, vn)
  call check_real(error, max_dev_v(fx, st, vn), 0.0, thr=1.0e-11, more="v agrees with the tridiagonal solution")
  call check(error, maxval(abs(un - uo)) > 1.0e-2, .true., more="the solution is not trivially the initial state")
  call vf_finish(fx, st)
end subroutine test_solve

!> Test two coupled layers against the closed form solution of a 2 x 2 system
subroutine test_two_layers(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(vf_state) :: st
  real :: hm(5), am(6), uo(5), ue(5), h1, h2, s, F, det
  real, parameter :: tau = 0.2, A = 2.0e-3

  hm = [100., 300., 200., 200., 200.] ; am = [0., A, 0., 0., 0., 0.]
  uo = [0.6, -0.1, 0.2, -0.3, 0.4]
  call vf_setup(fx, st, "vf_two", [ character(len=60) :: 'KV = 1.0e-3' ])
  call vf_fill(fx, st, hm, uo)
  call vf_set_a(fx, st, hm, am)
  st%forces%taux(:,:) = tau * fx%US%Pa_to_RLZ_T2
  call vf_run(fx, st, dt_s)
  ! With the coupling s = dt A across the one interface, the layers obey
  !   (h1 + s) u1 - s u2 = h1 u1o + F  and  -s u1 + (h2 + s) u2 = h2 u2o, which is solved by Cramer's rule.
  h1 = hm(1) ; h2 = hm(2) ; s = dt_s * A ; F = dt_s * tau / rho_ref(fx)
  det = (h1 + s) * (h2 + s) - s**2
  ue = uo
  ue(1) = ((h1*uo(1) + F) * (h2 + s) + s * h2 * uo(2)) / det
  ue(2) = ((h1 + s) * h2 * uo(2) + s * (h1*uo(1) + F)) / det
  call check_real(error, max_dev_u(fx, st, ue), 0.0, thr=1.0e-11, &
       more="the two coupled layers agree with Cramer's rule")
  call check_real(error, ue(3) - uo(3), 0.0, thr=0.0, more="(the uncoupled layers have no change)")
  call check_real(error, (h1*(ue(1)-uo(1)) + h2*(ue(2)-uo(2))), F, rel=.true., thr=1.0e-12, &
                  more="the momentum of the coupled layers changes by the stress")
  call vf_finish(fx, st)
end subroutine test_two_layers

!> Test the momentum budget with wind stress, bottom drag and Rayleigh drag: the change in the momentum of the column
!! equals the surface stress minus the bottom stress, which includes the Rayleigh drag
subroutine test_momentum(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(vf_state) :: st
  real, allocatable :: u0(:,:,:), v0(:,:,:)
  real :: up(5), vp(5), err_u, err_v, dm, scale
  integer :: i, j, k, pass
  real, parameter :: tau = 0.15

  up = [0.5, -0.3, 0.2, 0.1, 0.6] ; vp = [-0.2, 0.4, 0.3, -0.5, 0.1]
  call vf_setup(fx, st, "vf_mom", [ character(len=60) :: 'KV = 2.0e-2', 'KV_EXTRA_BBL = 0.05' ])
  allocate(u0, mold=st%u) ; allocate(v0, mold=st%v)
  scale = tau * fx%US%Pa_to_RLZ_T2
  do pass=1,2
    call vf_fill(fx, st, [100., 300., 50., 400., 150.], up, vp)
    st%forces%taux(:,:) = scale ; st%forces%tauy(:,:) = -0.5 * scale
    if (pass == 2) then
      allocate(st%visc%Ray_u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,5), source=1.0e-4*fx%GV%m_to_H*fx%US%T_to_s)
      allocate(st%visc%Ray_v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,5), source=1.0e-4*fx%GV%m_to_H*fx%US%T_to_s)
    endif
    call vf_coef(fx, st, dt_s)
    u0(:,:,:) = st%u(:,:,:) ; v0(:,:,:) = st%v(:,:,:)
    call vf_run(fx, st, dt_s, bot=.true.)
    err_u = 0.0 ; err_v = 0.0
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%IscB,fx%G%IecB ; if (fx%G%mask2dCu(i,j) > 0.5) then
      dm = 0.0
      do k=1,5 ; dm = dm + st%CS%h_u(i,j,k) * (st%u(i,j,k) - u0(i,j,k)) ; enddo
      err_u = max(err_u, abs(dm * fx%GV%H_to_RZ * fx%US%T_to_s / dt_s - (st%forces%taux(i,j) - st%taux_bot(i,j))))
    endif ; enddo ; enddo
    do j=fx%G%JscB,fx%G%JecB ; do i=fx%G%isc,fx%G%iec ; if (fx%G%mask2dCv(i,j) > 0.5) then
      dm = 0.0
      do k=1,5 ; dm = dm + st%CS%h_v(i,j,k) * (st%v(i,j,k) - v0(i,j,k)) ; enddo
      err_v = max(err_v, abs(dm * fx%GV%H_to_RZ * fx%US%T_to_s / dt_s - (st%forces%tauy(i,j) - st%tauy_bot(i,j))))
    endif ; enddo ; enddo
    call check_real(error, err_u / scale, 0.0, thr=1.0e-10, more="u momentum: change = surface stress - bottom stress")
    call check_real(error, err_v / scale, 0.0, thr=1.0e-10, more="v momentum: change = surface stress - bottom stress")
    call check(error, maxval(abs(st%taux_bot(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec))) > 0.1*scale, .true., &
               more="the bottom stress is not trivially zero")
  enddo
  call vf_finish(fx, st)
end subroutine test_momentum

!> Test that viscosity reduces the shear while conserving momentum, and that strong viscosity mixes the column
subroutine test_shear(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(vf_state) :: st
  real :: up(5), hm(5), sh0, sh1, p0, p1, mean
  integer :: k, i, j
  real, parameter :: amix = 1.0e9

  up = [0.45, -0.3, 0.2, 0.0, 0.5] ; hm = [100., 300., 50., 400., 150.]
  call vf_setup(fx, st, "vf_shear", [ character(len=60) :: 'KV = 5.0' ])
  call vf_fill(fx, st, hm, up, up)
  call vf_coef(fx, st, dt_s)
  st%CS%a_u(:,:,6) = 0.0 ; st%CS%a_v(:,:,6) = 0.0
  sh0 = 0.0 ; sh1 = 0.0 ; p0 = 0.0 ; p1 = 0.0
  do k=1,5 ; p0 = p0 + hm(k) * up(k) ; enddo
  do k=1,4 ; sh0 = sh0 + (up(k) - up(k+1))**2 ; enddo
  call vf_run(fx, st, dt_s)
  i = fx%G%isc ; j = fx%G%jsc
  do k=1,5 ; p1 = p1 + hm(k) * st%u(i,j,k) * fx%US%L_T_to_m_s ; enddo
  do k=1,4 ; sh1 = sh1 + ((st%u(i,j,k) - st%u(i,j,k+1)) * fx%US%L_T_to_m_s)**2 ; enddo
  call check(error, sh1 < 0.9 * sh0, .true., more="viscosity reduces the sum of the squared shears")
  call check_real(error, p1, p0, rel=.true., thr=1.0e-12, more="the momentum of the column is conserved")

  ! With a very large coupling every layer goes to the thickness weighted mean velocity.
  call vf_fill(fx, st, hm, up, up)
  call vf_set_a(fx, st, hm, [0., amix, amix, amix, amix, 0.])
  call vf_run(fx, st, dt_s)
  mean = p0 / sum(hm)
  call check_real(error, max_dev_u(fx, st, [(mean, k=1,5)]), 0.0, thr=1.0e-6, &
                  more="strong viscosity gives the thickness weighted mean velocity in u")
  call check_real(error, max_dev_v(fx, st, [(mean, k=1,5)]), 0.0, thr=1.0e-6, &
                  more="strong viscosity gives the thickness weighted mean velocity in v")
  call vf_finish(fx, st)
end subroutine test_shear

!> Test that the viscous remnant is the response of the velocity to a unit velocity with no stress, and its limits
subroutine test_remnant(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(vf_state) :: st
  real, allocatable :: ru(:,:,:), rv(:,:,:)
  real :: hm(5), am(6), rm(5), dev, bot_exp
  integer :: i, j, k
  real, parameter :: A = 4.0e-3

  hm = [50., 120., 300., 10., 80.] ; am = [0., 3.0e-3, 1.0e-3, 5.0e-3, 2.0e-4, 4.0e-3]
  rm = [0., 1.0e-4, 0., 2.0e-4, 5.0e-5]
  call vf_setup(fx, st, "vf_remnant", [ character(len=60) :: 'KV = 1.0e-3', 'DEBUG = True' ])
  allocate(ru, mold=st%u) ; allocate(rv, mold=st%v)
  allocate(st%visc%Ray_u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,5), &
           st%visc%Ray_v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,5))
  do k=1,5
    st%visc%Ray_u(:,:,k) = rm(k) * (fx%GV%m_to_H * fx%US%T_to_s)
    st%visc%Ray_v(:,:,k) = rm(k) * (fx%GV%m_to_H * fx%US%T_to_s)
  enddo
  call vf_fill(fx, st, hm, [(1.0, k=1,5)], [(1.0, k=1,5)])
  call vf_set_a(fx, st, hm, am)
  call vertvisc_remnant(st%visc, ru, rv, dt_s*fx%US%s_to_T, fx%G, fx%GV, fx%US, st%CS)
  call vf_run(fx, st, dt_s)
  dev = 0.0
  do k=1,5 ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%IscB,fx%G%IecB ; if (fx%G%mask2dCu(i,j) > 0.5) then
    dev = max(dev, abs(ru(i,j,k) - st%u(i,j,k)*fx%US%L_T_to_m_s))
  endif ; enddo ; enddo ; enddo
  call check_real(error, dev, 0.0, thr=1.0e-12, more="u remnant equals the solution for a unit u and no stress")
  dev = 0.0
  do k=1,5 ; do j=fx%G%JscB,fx%G%JecB ; do i=fx%G%isc,fx%G%iec ; if (fx%G%mask2dCv(i,j) > 0.5) then
    dev = max(dev, abs(rv(i,j,k) - st%v(i,j,k)*fx%US%L_T_to_m_s))
  endif ; enddo ; enddo ; enddo
  call check_real(error, dev, 0.0, thr=1.0e-12, more="v remnant equals the solution for a unit v and no stress")
  call check(error, (minval(ru(fx%G%isc,fx%G%jsc,:)) > 0.0) .and. (maxval(ru(fx%G%isc,fx%G%jsc,:)) <= 1.0), .true., &
             more="the remnant is between 0 and 1")

  ! Without viscosity or drag the whole of a barotropic acceleration remains in each layer.
  deallocate(st%visc%Ray_u, st%visc%Ray_v)
  call vf_set_a(fx, st, hm, [0., 0., 0., 0., 0., 0.])
  call vertvisc_remnant(st%visc, ru, rv, dt_s*fx%US%s_to_T, fx%G, fx%GV, fx%US, st%CS)
  call check_real(error, maxval(abs(ru(fx%G%isc,fx%G%jsc,:) - 1.0)), 0.0, thr=1.0e-14, more="remnant is 1 with no drag")

  ! With drag only on the bottom interface, only the bottom layer loses momentum, by a factor h / (h + dt a).
  call vf_set_a(fx, st, hm, [0., 0., 0., 0., 0., A])
  call vertvisc_remnant(st%visc, ru, rv, dt_s*fx%US%s_to_T, fx%G, fx%GV, fx%US, st%CS)
  bot_exp = hm(5) / (hm(5) + dt_s * A)
  call check_real(error, ru(fx%G%isc,fx%G%jsc,5), bot_exp, rel=.true., thr=1.0e-12, more="remnant of the bottom layer")
  call check_real(error, maxval(abs(ru(fx%G%isc,fx%G%jsc,1:4) - 1.0)), 0.0, thr=1.0e-13, &
                  more="remnant of the layers above the bottom drag")
  call vf_finish(fx, st)
end subroutine test_remnant

!> Test the coupling coefficients for layers of uniform thickness, which are Kv / dz between the layers and
!! Kv / (dz / 2) between the bottom layer and the sea floor
subroutine test_coupling_uniform(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(vf_state) :: st
  real :: aexp(6), kv, dzm
  integer :: i, j, k

  kv = 1.0e-3 ; dzm = hm_uni
  aexp = [0., kv/dzm, kv/dzm, kv/dzm, kv/dzm, kv/(0.5*dzm)]
  call vf_setup(fx, st, "vf_unicoef", [ character(len=60) :: 'KV = 1.0e-3' ])
  call vf_coef(fx, st, dt_s)
  call check_real(error, max_dev_au(fx, st, aexp), 0.0, thr=1.0e-9, more="u coupling coefficients Kv/dz and Kv/(dz/2)")
  call check_real(error, max_dev_av(fx, st, aexp), 0.0, thr=1.0e-9, more="v coupling coefficients Kv/dz and Kv/(dz/2)")
  i = fx%G%isc ; j = fx%G%jsc
  call check_real(error, maxval(abs(st%CS%h_u(i,j,:) / fx%GV%m_to_H - dzm)), 0.0, thr=1.0e-9, &
                  more="the thicknesses at u-points are the layer thicknesses")
  call check_real(error, st%CS%a_u(i,j,1), 0.0, thr=0.0, more="no coupling coefficient at the surface")
  k = fx%GV%ke
  call check(error, k, 5, more="the shared grid has 5 layers")
  call vf_finish(fx, st)
end subroutine test_coupling_uniform

!> Test that the same coupling coefficients are found for u and v in an isotropic setup with a bottom boundary layer
subroutine test_uv_symmetry(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(vf_state) :: st
  integer :: i, j

  call vf_setup(fx, st, "vf_uvsym", [ character(len=60) :: 'KV = 1.0e-3', 'KV_EXTRA_BBL = 0.01', 'HBBL = 120.0', &
                                       'KV_ML_INVZ2 = 0.05' ])
  call vf_fill(fx, st, [50., 150., 250., 350., 200.])
  call vf_coef(fx, st, dt_s)
  i = fx%G%isc ; j = fx%G%jsc
  call check_real_array(error, st%CS%a_u(i,j,:), st%CS%a_v(i,j,:), thr=1.0e-12*maxval(st%CS%a_u(i,j,:)), &
                        more="a_u and a_v agree")
  call check_real_array(error, st%CS%h_u(i,j,:), st%CS%h_v(i,j,:), thr=0.0, more="h_u and h_v agree")
  call vf_finish(fx, st)
end subroutine test_uv_symmetry

!> Test the simple extra viscosity in the bottom boundary layer, which adds Kv_extra * botfn to the viscosity
subroutine test_extra_bbl(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(vf_state) :: st
  real :: aexp(6), kv, kx, dzm, hbbl
  integer :: K

  kv = 1.0e-3 ; kx = 2.0e-2 ; dzm = hm_uni ; hbbl = 150.0
  call vf_setup(fx, st, "vf_xbbl", [ character(len=60) :: 'KV = 1.0e-3', 'KV_EXTRA_BBL = 2.0e-2', 'HBBL = 150.0' ])
  call vf_coef(fx, st, dt_s)
  ! The interface K is (nz + 1 - K) layers above the bottom.
  aexp(1) = 0.0
  do K=2,5 ; aexp(K) = (kv + kx * botfn(real(6-K) * dzm / hbbl)) / dzm ; enddo
  aexp(6) = (kv + kx) / (0.5 * dzm)
  call check_real(error, max_dev_au(fx, st, aexp), 0.0, thr=1.0e-9, more="u coupling with extra bottom viscosity")
  call check_real(error, max_dev_av(fx, st, aexp), 0.0, thr=1.0e-9, more="v coupling with extra bottom viscosity")
  call check(error, aexp(5) > 3.0*aexp(3), .true., more="the viscosity is enhanced near the bottom")
  call vf_finish(fx, st)
end subroutine test_extra_bbl

!> Test the coupling coefficients with a bottom drag law, which uses the boundary layer viscosity and thickness
subroutine test_bottom_drag(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(vf_state) :: st
  real :: aexp(6), kv, kb, dzm, bbl(2), b, hs
  integer :: K, n
  logical :: wide

  kv = 1.0e-3 ; kb = 5.0e-2 ; dzm = hm_uni ; bbl = [60.0, 300.0]
  call vf_setup(fx, st, "vf_bdl", [ character(len=60) :: 'KV = 1.0e-3', 'BOTTOMDRAGLAW = True' ])
  allocate(st%visc%kv_bbl_u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed), source=kb * fx%GV%m2_s_to_HZ_T)
  allocate(st%visc%kv_bbl_v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB), source=kb * fx%GV%m2_s_to_HZ_T)
  allocate(st%visc%bbl_thick_u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed))
  allocate(st%visc%bbl_thick_v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB))
  do n=1,2
    st%visc%bbl_thick_u(:,:) = bbl(n) * fx%US%m_to_Z ; st%visc%bbl_thick_v(:,:) = bbl(n) * fx%US%m_to_Z
    call vf_coef(fx, st, dt_s)
    wide = bbl(n) > dzm
    aexp(1) = 0.0
    do K=2,5
      b = botfn(real(6-K) * dzm / bbl(n))
      if (wide) then ; hs = dzm ; else ; hs = (1.0 - b) * dzm + b * bbl(n) ; endif
      aexp(K) = (kv + (kb - kv) * b) / hs
    enddo
    aexp(6) = kb / min(0.5*dzm, bbl(n))
    call check_real(error, max_dev_au(fx, st, aexp), 0.0, thr=1.0e-9, more="u coupling with a bottom drag law")
    call check_real(error, max_dev_av(fx, st, aexp), 0.0, thr=1.0e-9, more="v coupling with a bottom drag law")
  enddo
  call vf_finish(fx, st)
end subroutine test_bottom_drag

!> Test that a bottom drag law decelerates the lowest layer and that the solution agrees with the tridiagonal solver
subroutine test_bottom_decel(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(vf_state) :: st
  real :: hm(5), am(6), rm(5), un(5), uo(5)
  integer :: i, j, k
  logical :: monotone

  hm = hm_uni ; uo = 1.0 ; rm = 0.0
  call vf_setup(fx, st, "vf_decel", [ character(len=60) :: 'KV = 1.0e-3', 'BOTTOMDRAGLAW = True' ])
  allocate(st%visc%kv_bbl_u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed), source=5.0 * fx%GV%m2_s_to_HZ_T)
  allocate(st%visc%kv_bbl_v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB), source=5.0 * fx%GV%m2_s_to_HZ_T)
  allocate(st%visc%bbl_thick_u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed), source=60.0 * fx%US%m_to_Z)
  allocate(st%visc%bbl_thick_v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB), source=60.0 * fx%US%m_to_Z)
  call vf_fill(fx, st, hm, uo, uo)
  call vf_coef(fx, st, dt_s)
  i = fx%G%isc ; j = fx%G%jsc
  do k=1,6 ; am(k) = st%CS%a_u(i,j,k) * fx%US%s_to_T / fx%GV%m_to_H ; enddo
  call vf_run(fx, st, dt_s)
  call ref_solve(hm, am, rm, dt_s, 0.0, uo, un)
  call check_real(error, max_dev_u(fx, st, un), 0.0, thr=1.0e-11, &
       more="the solution with bottom drag is the tridiagonal one")
  monotone = .true.
  do k=1,4 ; if (st%u(i,j,k) < st%u(i,j,k+1)) monotone = .false. ; enddo
  call check(error, monotone, .true., more="the velocity decreases towards the sea floor")
  call check(error, st%u(i,j,5) * fx%US%L_T_to_m_s < 0.95, .true., more="the lowest layer is decelerated")
  call check(error, st%u(i,j,1) * fx%US%L_T_to_m_s > 0.5, .true., more="the top layer is not stopped")
  call vf_finish(fx, st)
end subroutine test_bottom_decel

!> Test the surface mixed layer viscosity Kv_ml_invZ2 / (z^2 (1 + 0.09 z^6)), with z the depth over Hmix
subroutine test_kv_ml(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(vf_state) :: st
  real :: aexp(6), kv, kml, dzm, hmix, zt
  integer :: K

  kv = 1.0e-4 ; kml = 0.1 ; dzm = hm_uni ; hmix = 100.0
  call vf_setup(fx, st, "vf_kvml", [ character(len=60) :: 'KV = 1.0e-4', 'KV_ML_INVZ2 = 0.1', 'HMIX_FIXED = 100.0' ])
  call vf_coef(fx, st, dt_s)
  aexp(1) = 0.0
  do K=2,5
    zt = real(K-1) * dzm / hmix
    aexp(K) = (kv + kml / (zt**2 * (1.0 + 0.09 * zt**6))) / dzm
  enddo
  aexp(6) = kv / (0.5 * dzm)
  call check_real(error, max_dev_au(fx, st, aexp), 0.0, thr=1.0e-9, more="u coupling with the mixed layer viscosity")
  call check_real(error, max_dev_av(fx, st, aexp), 0.0, thr=1.0e-9, more="v coupling with the mixed layer viscosity")
  call check(error, aexp(2) > 5.0*aexp(5), .true., more="the viscosity is enhanced near the surface")
  call vf_finish(fx, st)
end subroutine test_kv_ml

!> Test the shear-driven viscosities from tracer points and from corner points, which are averaged to the velocity
!! points
subroutine test_kv_shear(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(vf_state) :: st
  real :: err_u, err_v, kv, dzm, ex, ks_a, ks_b
  integer :: i, j, k, I2, J2
  real, parameter :: cH = 1.0e-3, cB = 2.0e-4

  kv = 1.0e-3 ; dzm = hm_uni
  call vf_setup(fx, st, "vf_kvshear", [ character(len=60) :: 'KV = 1.0e-3' ])
  allocate(st%visc%Kv_shear(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,6), source=0.0)
  allocate(st%visc%Kv_shear_Bu(fx%G%IsdB:fx%G%IedB,fx%G%JsdB:fx%G%JedB,6), source=0.0)
  do k=1,6
    do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
      st%visc%Kv_shear(i,j,k) = cH * real(k) * (1.0 + 0.1*real(i) + 0.03*real(j)) * fx%GV%m2_s_to_HZ_T
    enddo ; enddo
    do J2=fx%G%JsdB,fx%G%JedB ; do I2=fx%G%IsdB,fx%G%IedB
      st%visc%Kv_shear_Bu(I2,J2,k) = cB * real(k) * (1.0 + 0.05*real(I2) + 0.02*real(J2)) * fx%GV%m2_s_to_HZ_T
    enddo ; enddo
  enddo
  call vf_coef(fx, st, dt_s)
  err_u = 0.0 ; err_v = 0.0
  do k=2,5
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%IscB,fx%G%IecB ; if (fx%G%mask2dCu(i,j) > 0.5) then
      ks_a = cH * real(k) * (0.5 * ((1.0 + 0.1*real(i) + 0.03*real(j)) + (1.0 + 0.1*real(i+1) + 0.03*real(j))))
      ks_b = cB * real(k) * (0.5 * ((1.0 + 0.05*real(i) + 0.02*real(j-1)) + (1.0 + 0.05*real(i) + 0.02*real(j))))
      ex = (kv + ks_a + ks_b) / dzm
      err_u = max(err_u, abs(st%CS%a_u(i,j,k) * fx%US%s_to_T / fx%GV%m_to_H - ex) / ex)
    endif ; enddo ; enddo
    do j=fx%G%JscB,fx%G%JecB ; do i=fx%G%isc,fx%G%iec ; if (fx%G%mask2dCv(i,j) > 0.5) then
      ks_a = cH * real(k) * (0.5 * ((1.0 + 0.1*real(i) + 0.03*real(j)) + (1.0 + 0.1*real(i) + 0.03*real(j+1))))
      ks_b = cB * real(k) * (0.5 * ((1.0 + 0.05*real(i-1) + 0.02*real(j)) + (1.0 + 0.05*real(i) + 0.02*real(j))))
      ex = (kv + ks_a + ks_b) / dzm
      err_v = max(err_v, abs(st%CS%a_v(i,j,k) * fx%US%s_to_T / fx%GV%m_to_H - ex) / ex)
    endif ; enddo ; enddo
  enddo
  call check_real(error, err_u, 0.0, thr=1.0e-9, more="u coupling with shear viscosities from h-points and corners")
  call check_real(error, err_v, 0.0, thr=1.0e-9, more="v coupling with shear viscosities from h-points and corners")
  call vf_finish(fx, st)
end subroutine test_kv_shear

!> The mixed layer coupling coefficient and its law-of-the-wall floor at an interface, in MKS units
subroutine lotw_ref(zt, hml, absf, us, vk, dzsum, a_ml, a_floor)
  real, intent(in)  :: zt     !< The depth of the interface [m]
  real, intent(in)  :: hml    !< The mixed layer thickness [m]
  real, intent(in)  :: absf   !< The absolute value of the Coriolis parameter [s-1]
  real, intent(in)  :: us     !< The friction velocity [m s-1]
  real, intent(in)  :: vk     !< The von Karman constant [nondim]
  real, intent(in)  :: dzsum  !< The sum of the thicknesses of the layers on either side of the interface [m]
  real, intent(out) :: a_ml   !< The coupling from the mixed layer viscosity [m s-1]
  real, intent(out) :: a_floor !< The lower bound on the coupling from the law of the wall [m s-1]
  real :: temp1, den ! The product of the distances from the top and bottom of the layer [m2] and a denominator [m2 s-1]

  temp1 = zt * hml - zt**2
  den = absf * temp1 + hml * us
  a_ml = (vk * temp1 * us**2 / den) / (0.25 * dzsum)
  a_floor = (hml - zt) * vk * us**2 / den
end subroutine lotw_ref

!> Check the coupling coefficients in a mixed layer that is defined by the law of the wall, or by a dynamic mixed
!! layer thickness, against the expected viscosity and floor in MKS units
subroutine check_ml_coupling(error, name, extra, use_ml, use_floor, ustar, hml, nint, label, spv)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  character(len=*), intent(in) :: name  !< The name of the test
  character(len=*), intent(in) :: extra(:) !< The lines of parameters that select the mixed layer
  logical, intent(in) :: use_ml     !< True if the mixed layer viscosity is expected
  logical, intent(in) :: use_floor  !< True if the law of the wall floor is expected
  real,    intent(in) :: ustar      !< The friction velocity [m s-1]
  real,    intent(in) :: hml        !< The mixed layer thickness [m]
  integer, intent(in) :: nint       !< The number of interfaces in the mixed layer that change (K = 2 to nint)
  character(len=*), intent(in) :: label !< A label for failures
  logical, optional, intent(in) :: spv !< If true and the model is not Boussinesq, there is a specific volume
                                       !! that varies in the zonal direction
  type(test_fixture_type) :: fx
  type(vf_state) :: st
  real :: kv, dzm, zt, a_ml, a_floor, ex, err_u, err_v, base, absf, fac, S1, S2
  logical :: use_spv
  integer :: i, j, K
  real, parameter :: vk = 0.41

  kv = 1.0e-4 ; dzm = 40.0
  call vf_setup(fx, st, name, [ character(len=60) :: 'KV = 1.0e-4', 'HMIX_FIXED = 100.0', extra ])
  call vf_fill(fx, st, [(dzm, K=1,5)])
  st%forces%ustar(:,:) = ustar * (fx%US%m_to_Z * fx%US%T_to_s)
  if (nint > 3) then ! A dynamic mixed layer, which is 3.5 layers thick
    allocate(st%visc%nkml_visc_u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed), source=3.5)
    allocate(st%visc%nkml_visc_v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB), source=3.5)
  endif
  use_spv = .false. ; if (present(spv)) use_spv = spv .and. (.not.fx%GV%Boussinesq)
  if (use_spv) then
    allocate(st%tv%SpV_avg(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,5))
    do i=fx%G%isd,fx%G%ied ; st%tv%SpV_avg(i,:,:) = (1.0 + 0.01*real(i - fx%G%isc)) * fx%US%R_to_kg_m3 / 1030.0 ; enddo
  endif
  call vf_coef(fx, st, dt_s)
  err_u = 0.0 ; err_v = 0.0
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%IscB,fx%G%IecB ; if (fx%G%mask2dCu(i,j) > 0.5) then
    absf = absf_u(fx, i, j)
    fac = 1.0
    if (use_spv) then
      S1 = (1.0 + 0.01*real(i - fx%G%isc)) / 1030.0 ; S2 = (1.0 + 0.01*real(i + 1 - fx%G%isc)) / 1030.0
      fac = (2.0 / (S1 + S2)) / rho_ref(fx)
    endif
    do K=2,5
      base = kv / dzm
      ex = base
      if (K <= nint) then
        zt = real(K-1) * dzm
        call lotw_ref(zt, hml, absf, ustar, vk, 2.0*dzm, a_ml, a_floor)
        if (use_ml) ex = max(ex, a_ml * fac)
        if (use_floor) ex = max(ex, a_floor * fac)
      endif
      err_u = max(err_u, abs(st%CS%a_u(i,j,K) * fx%US%s_to_T / fx%GV%m_to_H - ex) / ex)
    enddo
  endif ; enddo ; enddo
  do j=fx%G%JscB,fx%G%JecB ; do i=fx%G%isc,fx%G%iec ; if (fx%G%mask2dCv(i,j) > 0.5) then
    absf = absf_v(fx, i, j)
    fac = 1.0
    if (use_spv) fac = (1030.0 / (1.0 + 0.01*real(i - fx%G%isc))) / rho_ref(fx)
    do K=2,5
      ex = kv / dzm
      if (K <= nint) then
        zt = real(K-1) * dzm
        call lotw_ref(zt, hml, absf, ustar, vk, 2.0*dzm, a_ml, a_floor)
        if (use_ml) ex = max(ex, a_ml * fac)
        if (use_floor) ex = max(ex, a_floor * fac)
      endif
      err_v = max(err_v, abs(st%CS%a_v(i,j,K) * fx%US%s_to_T / fx%GV%m_to_H - ex) / ex)
    enddo
  endif ; enddo ; enddo
  call check_real(error, err_u, 0.0, thr=1.0e-8, more=label//": u coupling coefficients")
  call check_real(error, err_v, 0.0, thr=1.0e-8, more=label//": v coupling coefficients")
  call check_real(error, st%CS%a_u(fx%G%isc,fx%G%jsc,6) * fx%US%s_to_T / fx%GV%m_to_H, kv / (0.5*dzm), rel=.true., &
                  thr=1.0e-9, more=label//": the bottom coupling is not changed by the surface layer")
  call vf_finish(fx, st)
end subroutine check_ml_coupling

!> Test the law of the wall floor and mixed layer viscosity near the surface
subroutine test_lotw(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  real :: a_ml, a_floor

  call lotw_ref(40.0, 100.0, 1.0e-4, 0.01, 0.41, 80.0, a_ml, a_floor)
  call check(error, (a_ml > 1.0e-3) .and. (a_floor > 1.0e-3), .true., more="the reference viscosity exceeds KV/dz here")
  call check_ml_coupling(error, "vf_lotw_floor", [ character(len=60) :: 'LOTW_VISCOUS_ML_FLOOR = True' ], &
                         .false., .true., 0.01, 100.0, 3, "law of the wall floor")
  call check_ml_coupling(error, "vf_lotw_ml", [ character(len=60) :: 'FIXED_DEPTH_LOTW_ML = True' ], &
                         .true., .false., 0.01, 100.0, 3, "law of the wall mixed layer")
  call check_ml_coupling(error, "vf_lotw_both", [ character(len=60) :: 'FIXED_DEPTH_LOTW_ML = True', &
                         'LOTW_VISCOUS_ML_FLOOR = True' ], .true., .true., 0.01, 100.0, 3, "mixed layer and floor")
  call check_ml_coupling(error, "vf_lotw_spv", [ character(len=60) :: 'FIXED_DEPTH_LOTW_ML = True', &
                         'LOTW_VISCOUS_ML_FLOOR = True' ], &
                         .true., .true., 0.01, 100.0, 3, "specific volume", spv=.true.)
  call check_ml_coupling(error, "vf_lotw_nostar", [ character(len=60) :: 'FIXED_DEPTH_LOTW_ML = True' ], &
                         .true., .false., 0.0, 100.0, 1, "no friction velocity")
end subroutine test_lotw

!> Test the mixed layer from a dynamic mixed layer depth, in layers
subroutine test_dynamic_ml(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  ! The mixed layer is 3.5 layers of 40 m, or 140 m thick, and the interfaces 2 to 4 are within it.
  call check_ml_coupling(error, "vf_dynml", [ character(len=60) :: 'DYNAMIC_VISCOUS_ML = True' ], &
                         .true., .false., 0.01, 140.0, 4, "dynamic mixed layer")
  call check_ml_coupling(error, "vf_dynml_floor", [ character(len=60) :: 'DYNAMIC_VISCOUS_ML = True', &
                         'LOTW_VISCOUS_ML_FLOOR = True' ], &
                         .true., .true., 0.01, 140.0, 4, "dynamic mixed layer and floor")
end subroutine test_dynamic_ml

!> The thicknesses at a velocity point that the viscosity uses for thicknesses that increase from the first to the
!! second
!! column, upwinded near the bottom, in MKS units, and the sum of the thicknesses found on the way
subroutine ref_hvel(hL, hR, usgn, harmonic, bl_scale, hbbl, hv)
  real,    intent(in)  :: hL(:)     !< The layer thicknesses in the first column [m]
  real,    intent(in)  :: hR(:)     !< The layer thicknesses in the second column [m]
  real,    intent(in)  :: usgn      !< The sign of the velocity [nondim]
  logical, intent(in)  :: harmonic  !< True if HARMONIC_VISC is true
  real,    intent(in)  :: bl_scale  !< The value of HARMONIC_BL_SCALE [nondim]
  real,    intent(in)  :: hbbl      !< The bottom boundary layer thickness [m]
  real,    intent(out) :: hv(:)     !< The thicknesses used at the velocity point [m]
  real :: harm, arith, zh, sumL, sumR, zi_next, b, wt, z2, I_val
  integer :: k

  I_val = 0.0 ; if (bl_scale > 0.0) I_val = 1.0 / bl_scale
  zh = 0.0 ; sumL = 0.0 ; sumR = 0.0 ; zi_next = 0.0
  do k=size(hv),1,-1
    harm = 2.0 * hL(k) * hR(k) / (hL(k) + hR(k)) ; arith = 0.5 * (hL(k) + hR(k))
    if (harmonic) then
      hv(k) = harm
      if (usgn * (hR(k) - hL(k)) < 0.0) then
        b = botfn(zi_next) ; hv(k) = (1.0 - b) * harm + b * arith
      endif
      zi_next = zi_next + harm / hbbl
    else
      sumL = sumL + hL(k) ; sumR = sumR + hR(k) ; zh = zh + harm
      hv(k) = arith
      if (usgn * (hR(k) - hL(k)) > 0.0) then
        if (zh / hbbl < bl_scale) then
          hv(k) = harm
        else
          wt = 1.0
          if (zh / hbbl < 2.0 * bl_scale) wt = max(0.0, min(1.0, zh / hbbl * I_val - 1.0))
          z2 = wt * max(zh, max(sumL, sumR)) / hbbl
          b = botfn(z2) ; hv(k) = (1.0 - b) * arith + b * harm
        endif
      endif
    endif
  enddo
end subroutine ref_hvel

!> Check the thicknesses at u-points and v-points for thicknesses that increase to the east and the north, which are
!! upwinded near the bottom
subroutine check_hvel(error, name, extra, harmonic, bl_scale, hbbl, label)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  character(len=*), intent(in) :: name  !< The name of the test
  character(len=*), intent(in) :: extra(:) !< The lines of parameters for the test
  logical, intent(in) :: harmonic   !< True if HARMONIC_VISC is true
  real,    intent(in) :: bl_scale   !< The value of HARMONIC_BL_SCALE [nondim]
  real,    intent(in) :: hbbl       !< The bottom boundary layer thickness [m]
  character(len=*), intent(in) :: label !< A label for failures
  type(test_fixture_type) :: fx
  type(vf_state) :: st
  real :: hL(5), hR(5), hv(5), usgn, err_u, err_v, sc
  integer :: i, j, k, n, ii, jj
  real, parameter :: u0 = 0.1

  call vf_setup(fx, st, name, [ character(len=60) :: 'KV = 1.0e-3', extra ])
  i = fx%G%isc ; j = fx%G%jsc
  do k=1,5
    do jj=fx%G%jsd,fx%G%jed ; do ii=fx%G%isd,fx%G%ied
      sc = (100.0 + 30.0*real(ii-i) + 30.0*real(jj-j)) * (1.0 + 0.1*real(k))
      st%h(ii,jj,k) = sc * fx%GV%m_to_H ; st%dz(ii,jj,k) = sc * fx%US%m_to_Z
    enddo ; enddo
    hL(k) = (100.0) * (1.0 + 0.1*real(k)) ; hR(k) = 130.0 * (1.0 + 0.1*real(k))
  enddo
  do n=1,2
    usgn = 1.0 ; if (n == 2) usgn = -1.0
    st%u(:,:,:) = usgn * u0 * fx%US%m_s_to_L_T ; st%v(:,:,:) = usgn * u0 * fx%US%m_s_to_L_T
    call vf_coef(fx, st, dt_s)
    call ref_hvel(hL, hR, usgn, harmonic, bl_scale, hbbl, hv)
    err_u = maxval(abs(st%CS%h_u(i,j,:) / fx%GV%m_to_H - hv(:))) / maxval(hv)
    err_v = maxval(abs(st%CS%h_v(i,j,:) / fx%GV%m_to_H - hv(:))) / maxval(hv)
    call check_real(error, err_u, 0.0, thr=1.0e-9, more=label//": thicknesses at u-points")
    call check_real(error, err_v, 0.0, thr=1.0e-9, more=label//": thicknesses at v-points")
  enddo
  call vf_finish(fx, st)
end subroutine check_hvel

!> Test the thicknesses at velocity points with the upwinding of the thicknesses near the bottom
subroutine test_hvel_upwind(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_hvel(error, "vf_hv_a", [ character(len=60) :: 'HBBL = 150.0' ], .false., 0.0, 150.0, "arithmetic")
  call check_hvel(error, "vf_hv_b", [ character(len=60) :: 'HBBL = 150.0', 'HARMONIC_BL_SCALE = 1.5' ], &
                  .false., 1.5, 150.0, "arithmetic with harmonic boundary layer")
  call check_hvel(error, "vf_hv_c", [ character(len=60) :: 'HBBL = 150.0', 'HARMONIC_VISC = True' ], &
                  .true., 0.0, 150.0, "harmonic")
end subroutine test_hvel_upwind

!> The GL90 coupling coefficient at an interface in MKS units
real function gl90_ref(f2, kappa, gp, z)
  real, intent(in) :: f2    !< The square of the Coriolis parameter [s-2]
  real, intent(in) :: kappa !< The GL90 diffusivity [m2 s-1]
  real, intent(in) :: gp    !< The reduced gravity at the interface [m s-2]
  real, intent(in) :: z     !< The height above the bottom over the GL90 boundary layer thickness [nondim]

  gl90_ref = (f2 * kappa / gp) * (1.0 - botfn(z))
end function gl90_ref

!> The square of the Coriolis parameter at a u-point or v-point as the GL90 scheme finds it, in MKS units [s-2]
real function f2_uv(fx, i, j, work_on_u)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  integer, intent(in) :: i !< The i-index of the u or v point
  integer, intent(in) :: j !< The j-index of the u or v point
  logical, intent(in) :: work_on_u !< True for a u-point and false for a v-point

  if (work_on_u) then
    f2_uv = 0.25 * (fx%G%CoriolisBu(i,j-1) + fx%G%CoriolisBu(i,j))**2 * fx%US%s_to_T**2
  else
    f2_uv = 0.25 * (fx%G%CoriolisBu(i-1,j) + fx%G%CoriolisBu(i,j))**2 * fx%US%s_to_T**2
  endif
end function f2_uv

!> Set the reduced gravities at the interfaces of the shared grid to those given in m s-2, returning the old values
subroutine set_gprime(fx, gp, old)
  type(test_fixture_type), intent(inout) :: fx !< The model setup
  real, intent(in)  :: gp(:)  !< The new reduced gravities at the interfaces [m s-2]
  real, intent(out) :: old(:) !< The previous reduced gravities [L2 Z-1 T-2 ~> m s-2]
  integer :: K

  do K=1,size(gp)
    old(K) = fx%GV%g_prime(K)
    fx%GV%g_prime(K) = gp(K) * (fx%US%m_s_to_L_T**2 * fx%US%Z_to_m)
  enddo
end subroutine set_gprime

!> Test the GL90 coupling coefficients for a constant diffusivity, a vertical structure, a spatially varying diffusivity
!! and the depth-independent viscosity
subroutine test_gl90_coef(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(vf_state) :: st
  real :: gp(6), gp_old(6), zi(6), ac(6), hv(5), ex(6), err, f2, kappa, alpha, fac
  integer :: i, j, K, n
  logical :: wu
  real, allocatable :: s3(:,:,:)

  kappa = 2000.0 ; alpha = 1.0e6
  gp = [0.0, 0.02, 0.015, 0.01, 0.03, 0.0] ; zi = [10.0, 5.0, 2.0, 1.0, 0.5, 0.0]
  call vf_setup(fx, st, "vf_gl90", [ character(len=60) :: 'KV = 1.0e-3', 'USE_GL90_IN_SSW = True', 'KD_GL90 = 2000.0' ])
  call set_gprime(fx, gp, gp_old)
  hv(:) = hm_uni * fx%US%m_to_Z
  i = fx%G%isc ; j = fx%G%jsc
  call check(error, f2_uv(fx, i, j, .true.) > 0.0, .true., more="the Coriolis parameter is not zero at the test point")
  ! Constant diffusivity: a = f^2 kappa / g' (1 - botfn)
  do n=1,2
    wu = (n == 1)
    call find_coupling_coef_gl90(ac, hv, i, j, zi, fx%G, fx%GV, st%CS, st%VarMix, wu)
    f2 = f2_uv(fx, i, j, wu)
    do K=1,6 ; ex(K) = 0.0 ; enddo
    do K=2,5 ; ex(K) = gl90_ref(f2, kappa, gp(K), zi(K)) ; enddo
    call check_real_array(error, ac(:) * fx%US%s_to_T / fx%GV%m_to_H, ex, thr=1.0e-9*maxval(ex), &
                          more="GL90 coefficients with a constant diffusivity")
    call check_real(error, ac(1) + ac(6), 0.0, thr=0.0, more="no GL90 coupling at the surface and the sea floor")
  enddo

  ! A vertical structure function of the diffusivity, averaged to the velocity point from the layers above the interface
  allocate(st%VarMix%kdgl90_struct(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,5))
  allocate(s3(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,5))
  do K=1,5 ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    s3(i,j,K) = 1.0 + 0.1*real(i) + 0.05*real(j) + 0.02*real(K)
  enddo ; enddo ; enddo
  st%VarMix%kdgl90_struct(:,:,:) = s3(:,:,:)
  st%VarMix%use_variable_mixing = .true.
  i = fx%G%isc ; j = fx%G%jsc
  do n=1,2
    wu = (n == 1)
    call find_coupling_coef_gl90(ac, hv, i, j, zi, fx%G, fx%GV, st%CS, st%VarMix, wu)
    f2 = f2_uv(fx, i, j, wu)
    do K=2,5
      if (wu) then
        fac = 0.5 * (s3(i,j,K-1) + s3(i+1,j,K-1))
      else
        fac = 0.5 * (s3(i,j,K-1) + s3(i,j+1,K-1))
      endif
      ex(K) = gl90_ref(f2, kappa, gp(K), zi(K)) * fac
    enddo
    err = maxval(abs(ac(2:5) * fx%US%s_to_T / fx%GV%m_to_H - ex(2:5))) / maxval(ex(2:5))
    call check_real(error, err, 0.0, thr=1.0e-9, more="GL90 coefficients with a vertical structure")
  enddo
  st%VarMix%use_variable_mixing = .false.

  ! A spatially varying diffusivity at tracer points, averaged to the velocity point
  st%CS%read_kappa_gl90 = .true.
  allocate(st%CS%kappa_gl90_2d(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed))
  do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    st%CS%kappa_gl90_2d(i,j) = st%CS%kappa_gl90 * (1.0 + 0.1*real(i - fx%G%isc) + 0.07*real(j - fx%G%jsc))
  enddo ; enddo
  i = fx%G%isc ; j = fx%G%jsc
  do n=1,2
    wu = (n == 1)
    call find_coupling_coef_gl90(ac, hv, i, j, zi, fx%G, fx%GV, st%CS, st%VarMix, wu)
    f2 = f2_uv(fx, i, j, wu)
    if (wu) then ; fac = 1.0 + 0.05 ; else ; fac = 1.0 + 0.035 ; endif
    do K=2,5 ; ex(K) = gl90_ref(f2, kappa, gp(K), zi(K)) * fac ; enddo
    err = maxval(abs(ac(2:5) * fx%US%s_to_T / fx%GV%m_to_H - ex(2:5))) / maxval(ex(2:5))
    call check_real(error, err, 0.0, thr=1.0e-9, more="GL90 coefficients with a spatially varying diffusivity")
  enddo
  st%CS%read_kappa_gl90 = .false.
  fx%GV%g_prime(1:6) = gp_old(1:6)
  call vf_finish(fx, st)

  ! The depth-independent viscosity alpha f^2, with the coupling 2 f^2 alpha / (dz_k + dz_(k-1)) for layers of
  ! equal thickness
  call vf_setup(fx, st, "vf_gl90_n2", [ character(len=60) :: 'KV = 1.0e-3', 'USE_GL90_IN_SSW = True', &
                'USE_GL90_N2 = True', 'alpha_GL90 = 1.0e6' ])
  hv(:) = hm_uni * fx%US%m_to_Z
  i = fx%G%isc ; j = fx%G%jsc
  do n=1,2
    wu = (n == 1)
    call find_coupling_coef_gl90(ac, hv, i, j, zi, fx%G, fx%GV, st%CS, st%VarMix, wu)
    f2 = f2_uv(fx, i, j, wu)
    ex(:) = 0.0
    do K=2,5 ; ex(K) = (2.0 * f2 * alpha / (2.0 * hm_uni)) * (1.0 - botfn(zi(K))) ; enddo
    call check_real_array(error, ac(:) * fx%US%s_to_T / fx%GV%m_to_H, ex, thr=1.0e-9*maxval(ex), &
                          more="GL90 coefficients with a depth-independent viscosity")
  enddo
  call vf_finish(fx, st)
end subroutine test_gl90_coef

!> Test that the GL90 viscosity adds to the coupling coefficients, and that the GL90 coefficients are kept separately
subroutine test_gl90_coupled(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(vf_state) :: st
  real :: gp(6), gp_old(6), aexp(6), agl(6), kv, dzm, f2, errg_u, errg_v
  integer :: i, j, K
  real, parameter :: kappa = 2000.0, hgl = 500.0

  kv = 1.0e-3 ; dzm = hm_uni
  gp = [0.0, 0.02, 0.015, 0.01, 0.03, 0.0]
  call vf_setup(fx, st, "vf_gl90c", [ character(len=60) :: 'KV = 1.0e-3', 'USE_GL90_IN_SSW = True', &
                'KD_GL90 = 2000.0', 'HBBL_GL90 = 500.0' ])
  call set_gprime(fx, gp, gp_old)
  call vf_coef(fx, st, dt_s)
  errg_u = 0.0 ; errg_v = 0.0
  i = fx%G%isc ; j = fx%G%jsc
  f2 = f2_uv(fx, i, j, .true.)
  agl = 0.0
  do K=2,5 ; agl(K) = gl90_ref(f2, kappa, gp(K), real(6-K) * dzm / hgl) ; enddo
  aexp = [0., kv/dzm, kv/dzm, kv/dzm, kv/dzm, kv/(0.5*dzm)] + agl
  call check_real(error, maxval(abs(st%CS%a_u(i,j,:) * fx%US%s_to_T / fx%GV%m_to_H - aexp)) / maxval(aexp), 0.0, &
                  thr=1.0e-9, more="u coupling is the viscous coupling plus the GL90 coupling")
  call check_real(error, maxval(abs(st%CS%a_u_gl90(i,j,:) * fx%US%s_to_T / fx%GV%m_to_H - agl)) / maxval(agl), 0.0, &
                  thr=1.0e-9, more="the GL90 part of u coupling")
  f2 = f2_uv(fx, i, j, .false.)
  do K=2,5 ; agl(K) = gl90_ref(f2, kappa, gp(K), real(6-K) * dzm / hgl) ; enddo
  aexp = [0., kv/dzm, kv/dzm, kv/dzm, kv/dzm, kv/(0.5*dzm)] + agl
  call check_real(error, maxval(abs(st%CS%a_v(i,j,:) * fx%US%s_to_T / fx%GV%m_to_H - aexp)) / maxval(aexp), 0.0, &
                  thr=1.0e-9, more="v coupling is the viscous coupling plus the GL90 coupling")
  call check_real(error, maxval(abs(st%CS%a_v_gl90(i,j,:) * fx%US%s_to_T / fx%GV%m_to_H - agl)) / maxval(agl), 0.0, &
                  thr=1.0e-9, more="the GL90 part of v coupling")
  call check(error, maxval(agl) > 0.1 * kv / dzm, .true., more="the GL90 coupling is not negligible in this test")
  fx%GV%g_prime(1:6) = gp_old(1:6)
  call vf_finish(fx, st)
end subroutine test_gl90_coupled

!> Check the coupling under ice shelves, which have a no-slip top boundary layer that is weighted by the fraction of
!! the cell that is covered, with or without the GL90 coupling
subroutine check_shelf(error, name, gl90, tbl, label)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  character(len=*), intent(in) :: name  !< The name of the test
  logical, intent(in) :: gl90   !< True if the GL90 coupling is included
  real,    intent(in) :: tbl    !< The thickness of the top boundary layer under the shelf [m]
  character(len=*), intent(in) :: label !< A label for failures
  type(test_fixture_type) :: fx
  type(vf_state) :: st
  real :: gp(6), gp_old(6), a_cpl(6), a_sh(6), agl(6), ex(6), kv, dzm, kt, zt, tp, hs, fr, f2, err_u, err_v
  real :: err_s, err_a1, u1, err_g
  integer :: i, j, K
  real, parameter :: kappa = 2000.0, hgl = 500.0

  kv = 1.0e-3 ; dzm = hm_uni ; kt = 5.0e-2
  gp = [0.0, 0.02, 0.015, 0.01, 0.03, 0.0]
  if (gl90) then
    call vf_setup(fx, st, name, [ character(len=60) :: 'KV = 1.0e-3', 'USE_GL90_IN_SSW = True', &
                  'KD_GL90 = 2000.0', 'HBBL_GL90 = 500.0' ])
  else
    call vf_setup(fx, st, name, [ character(len=60) :: 'KV = 1.0e-3' ])
  endif
  call set_gprime(fx, gp, gp_old)
  allocate(st%forces%frac_shelf_u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed), source=0.0)
  allocate(st%forces%frac_shelf_v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB), source=0.0)
  allocate(st%visc%tbl_thick_shelf_u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed), source=tbl*fx%US%m_to_Z)
  allocate(st%visc%tbl_thick_shelf_v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB), source=tbl*fx%US%m_to_Z)
  allocate(st%visc%Kv_tbl_shelf_u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed), source=kt*fx%GV%m2_s_to_HZ_T)
  allocate(st%visc%Kv_tbl_shelf_v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB), source=kt*fx%GV%m2_s_to_HZ_T)
  allocate(st%visc%taux_shelf(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed), source=0.0)
  allocate(st%visc%tauy_shelf(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB), source=0.0)
  do i=fx%G%IsdB,fx%G%IedB ; st%forces%frac_shelf_u(i,:) = max(0.0, min(1.0, 0.3 * real(i - fx%G%IscB))) ; enddo
  do j=fx%G%JsdB,fx%G%JedB ; st%forces%frac_shelf_v(:,j) = max(0.0, min(1.0, 0.3 * real(j - fx%G%JscB))) ; enddo
  call vf_fill(fx, st, [(dzm, K=1,5)], [0.1, 0.2, 0.3, 0.4, 0.5], [0.1, 0.2, 0.3, 0.4, 0.5])
  call vf_coef(fx, st, dt_s)

  ! The coupling without a shelf, and with the no-slip top boundary layer
  a_cpl = [0., kv/dzm, kv/dzm, kv/dzm, kv/dzm, kv/(0.5*dzm)]
  a_sh = a_cpl
  if (0.5*dzm > tbl) then ; a_sh(1) = kt / tbl ; else ; a_sh(1) = kt / (0.5*dzm) ; endif
  zt = 0.0
  do K=2,5
    zt = zt + dzm / tbl
    tp = botfn(zt)
    if (dzm > tbl) then ; hs = (1.0 - tp) * dzm + tp * tbl ; else ; hs = dzm ; endif
    a_sh(K) = a_cpl(K) + tp * kt / hs
  enddo
  err_u = 0.0 ; err_v = 0.0 ; err_a1 = 0.0 ; err_g = 0.0
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%IscB,fx%G%IecB ; if (fx%G%mask2dCu(i,j) > 0.5) then
    fr = st%forces%frac_shelf_u(i,j)
    f2 = f2_uv(fx, i, j, .true.)
    agl = 0.0
    if (gl90) then ; do K=2,5 ; agl(K) = gl90_ref(f2, kappa, gp(K), real(6-K) * dzm / hgl) ; enddo ; endif
    ex = fr * a_sh + (1.0 - fr) * a_cpl + agl
    err_u = max(err_u, maxval(abs(st%CS%a_u(i,j,:) * fx%US%s_to_T / fx%GV%m_to_H - ex)) / maxval(ex))
    if (gl90) err_g = max(err_g, maxval(abs(st%CS%a_u_gl90(i,j,:) * fx%US%s_to_T / fx%GV%m_to_H - agl)) / maxval(agl))
    if (fr > 0.0) err_a1 = max(err_a1, abs(st%CS%a1_shelf_u(i,j) * fx%US%s_to_T / fx%GV%m_to_H - a_sh(1)) / a_sh(1))
    if (fr == 0.0) err_a1 = max(err_a1, abs(st%CS%a1_shelf_u(i,j)))
  endif ; enddo ; enddo
  do j=fx%G%JscB,fx%G%JecB ; do i=fx%G%isc,fx%G%iec ; if (fx%G%mask2dCv(i,j) > 0.5) then
    fr = st%forces%frac_shelf_v(i,j)
    f2 = f2_uv(fx, i, j, .false.)
    agl = 0.0
    if (gl90) then ; do K=2,5 ; agl(K) = gl90_ref(f2, kappa, gp(K), real(6-K) * dzm / hgl) ; enddo ; endif
    ex = fr * a_sh + (1.0 - fr) * a_cpl + agl
    err_v = max(err_v, maxval(abs(st%CS%a_v(i,j,:) * fx%US%s_to_T / fx%GV%m_to_H - ex)) / maxval(ex))
    if (fr > 0.0) err_a1 = max(err_a1, abs(st%CS%a1_shelf_v(i,j) * fx%US%s_to_T / fx%GV%m_to_H - a_sh(1)) / a_sh(1))
  endif ; enddo ; enddo
  call check_real(error, err_u, 0.0, thr=1.0e-9, more=label//": u coupling under a partial ice shelf cover")
  call check_real(error, err_v, 0.0, thr=1.0e-9, more=label//": v coupling under a partial ice shelf cover")
  call check_real(error, err_g, 0.0, thr=1.0e-9, more=label//": GL90 coupling is not weighted by the shelf cover")
  call check_real(error, err_a1, 0.0, thr=1.0e-9, more=label//": the coupling at the top of the ice shelf is kept")
  call check(error, st%forces%frac_shelf_u(fx%G%isc,fx%G%jsc) > 0.0, .true., &
       more=label//": ice shelf at the test point")

  ! The stress on the ice shelf is -rho a1 u(1) after the viscous step, in Pa.
  call vf_run(fx, st, dt_s)
  err_s = 0.0
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%IscB,fx%G%IecB ; if (fx%G%mask2dCu(i,j) > 0.5) then
    u1 = st%u(i,j,1) * fx%US%L_T_to_m_s
    fr = st%forces%frac_shelf_u(i,j)
    if (fr > 0.0) err_s = max(err_s, abs(st%visc%taux_shelf(i,j) * fx%US%RLZ_T2_to_Pa + rho_ref(fx) * a_sh(1) * u1) &
                                     / abs(rho_ref(fx) * a_sh(1) * u1))
    if (fr == 0.0) err_s = max(err_s, abs(st%visc%taux_shelf(i,j)))
  endif ; enddo ; enddo
  call check_real(error, err_s, 0.0, thr=1.0e-9, more=label//": the stress under the ice shelf")
  fx%GV%g_prime(1:6) = gp_old(1:6)
  call vf_finish(fx, st)
end subroutine check_shelf

!> Check the thicknesses under an ice shelf, which are upwinded near the top of the ocean as well as near the bottom
subroutine check_shelf_hvel(error, name, usgn, label)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  character(len=*), intent(in) :: name  !< The name of the test
  real,             intent(in) :: usgn  !< The sign of the velocity [nondim]
  character(len=*), intent(in) :: label !< A label for failures
  type(test_fixture_type) :: fx
  type(vf_state) :: st
  real :: hL(5), hR(5), hv(5), hsh(5), harm, arith, zh, cL, cR, topL, topR, dist, z2, tp, sc, fr, err_u, err_v
  real, parameter :: tbl = 300.0
  integer :: i, j, k, ii, jj

  call vf_setup(fx, st, name, [ character(len=60) :: 'KV = 1.0e-3', 'HBBL = 150.0' ])
  allocate(st%forces%frac_shelf_u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed), source=0.5)
  allocate(st%forces%frac_shelf_v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB), source=0.5)
  allocate(st%visc%tbl_thick_shelf_u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed), source=tbl*fx%US%m_to_Z)
  allocate(st%visc%tbl_thick_shelf_v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB), source=tbl*fx%US%m_to_Z)
  allocate(st%visc%Kv_tbl_shelf_u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed), source=0.05*fx%GV%m2_s_to_HZ_T)
  allocate(st%visc%Kv_tbl_shelf_v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB), source=0.05*fx%GV%m2_s_to_HZ_T)
  i = fx%G%isc ; j = fx%G%jsc
  do k=1,5
    do jj=fx%G%jsd,fx%G%jed ; do ii=fx%G%isd,fx%G%ied
      sc = (100.0 + 30.0*real(ii-i) + 30.0*real(jj-j)) * (1.0 + 0.1*real(k))
      st%h(ii,jj,k) = sc * fx%GV%m_to_H ; st%dz(ii,jj,k) = sc * fx%US%m_to_Z
    enddo ; enddo
    hL(k) = (100.0) * (1.0 + 0.1*real(k)) ; hR(k) = 130.0 * (1.0 + 0.1*real(k))
  enddo
  st%u(:,:,:) = usgn * 0.1 * fx%US%m_s_to_L_T ; st%v(:,:,:) = usgn * 0.1 * fx%US%m_s_to_L_T
  call vf_coef(fx, st, dt_s)
  call ref_hvel(hL, hR, usgn, .false., 0.0, 150.0, hv)
  ! Under the shelf, the thicknesses are the smaller of those and the thicknesses upwinded from the top, with the
  ! distance
  ! from the top of the thinner column, if the velocity is from the thinner column.
  topL = sum(hL) ; topR = sum(hR)
  zh = 0.0 ; cL = 0.0 ; cR = 0.0
  do k=1,5
    harm = 2.0 * hL(k) * hR(k) / (hL(k) + hR(k)) ; arith = 0.5 * (hL(k) + hR(k))
    cL = cL + hL(k) ; cR = cR + hR(k) ; zh = zh + harm
    hsh(k) = hv(k)
    if (usgn * (hR(k) - hL(k)) > 0.0) then
      dist = min(topL, topR) - min(topL - cL, topR - cR)
      z2 = max(zh, dist) / tbl
      tp = 1.0 / (1.0 + 0.09 * z2**6)
      hsh(k) = min(hv(k), (1.0 - tp) * arith + tp * harm)
    endif
  enddo
  fr = 0.5
  hsh = fr * hsh + (1.0 - fr) * hv
  err_u = maxval(abs(st%CS%h_u(i,j,:) / fx%GV%m_to_H - hsh)) / maxval(hsh)
  err_v = maxval(abs(st%CS%h_v(i,j,:) / fx%GV%m_to_H - hsh)) / maxval(hsh)
  call check_real(error, err_u, 0.0, thr=1.0e-9, more=label//": thicknesses at u-points under a shelf")
  call check_real(error, err_v, 0.0, thr=1.0e-9, more=label//": thicknesses at v-points under a shelf")
  call vf_finish(fx, st)
end subroutine check_shelf_hvel

!> Test the coupling under ice shelves with and without the GL90 coupling, and with top boundary layers that are thinner
!! and thicker than the layers, and the thicknesses of layers under shelves
subroutine test_shelf(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_shelf(error, "vf_shelf_a", .true., 50.0, "thin boundary layer with GL90")
  call check_shelf(error, "vf_shelf_b", .false., 250.0, "thick boundary layer without GL90")
  call check_shelf_hvel(error, "vf_shelf_hp", 1.0, "velocity from the thinner column")
  call check_shelf_hvel(error, "vf_shelf_hn", -1.0, "velocity from the thicker column")
end subroutine test_shelf

!> Test that the wind stress can be applied as a body force over a depth HMIX_STRESS
subroutine test_direct_stress(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(vf_state) :: st
  real :: uo(5), ue(5), ve(5), du
  integer :: k
  real, parameter :: tau = 0.1, hmix = 300.0

  uo = [0.1, 0.2, -0.1, 0.0, 0.3]
  call vf_setup(fx, st, "vf_direct", [ character(len=60) :: 'KV = 0.0', 'DIRECT_STRESS = True', 'HMIX_STRESS = 300.0' ])
  call vf_fill(fx, st, [(hm_uni, k=1,5)], uo, uo)
  call vf_coef(fx, st, dt_s)
  st%forces%taux(:,:) = tau * fx%US%Pa_to_RLZ_T2 ; st%forces%tauy(:,:) = -tau * fx%US%Pa_to_RLZ_T2
  call vf_run(fx, st, dt_s)
  ! The stress is spread uniformly over the top 300 m, which is the whole of the first layer of 200 m and half of the
  ! second one of 200 m, giving a velocity change dt tau / (rho_0 Hmix) in the fully covered layers.
  du = dt_s * tau / (rho_ref(fx) * hmix)
  ue = uo ; ue(1) = uo(1) + du ; ue(2) = uo(2) + 0.5*du
  ve = uo ; ve(1) = uo(1) - du ; ve(2) = uo(2) - 0.5*du
  call check_real(error, max_dev_u(fx, st, ue), 0.0, thr=1.0e-12, more="the stress is applied as a body force on u")
  call check_real(error, max_dev_v(fx, st, ve), 0.0, thr=1.0e-12, more="the stress is applied as a body force on v")
  call vf_finish(fx, st)
end subroutine test_direct_stress

!> Test the velocity truncation to a CFL number of 0.9 CFL_TRUNCATE, the velocity underflow, and the count of
!! truncations
subroutine test_truncation(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(vf_state) :: st
  real :: up(5), ue(5), ve(5), vmax, vt
  integer :: ni, nj, i, j, k, n_open
  real, parameter :: dt_long = 1000.0

  call vf_setup(fx, st, "vf_trunc", [ character(len=60) :: 'KV = 1.0e-3', 'CFL_TRUNCATE = 0.5', &
                                       'VEL_UNDERFLOW = 1.0e-6' ])
  ni = fx%G%iec - fx%G%isc + 1 ; nj = fx%G%jec - fx%G%jsc + 1
  ! The limit is a CFL number of 0.5, at u = 0.5 dx / dt = 50 m s-1 for dx = 100 km and dt = 1000 s.  The faster
  ! flows are set to 0.9 of this limit, which is 45 m s-1.
  vmax = 0.5 * (fx%G%areaT(fx%G%isc,fx%G%jsc) / fx%G%dy_Cu(fx%G%isc,fx%G%jsc)) * fx%US%L_to_m / dt_long
  vt = 0.9 * vmax
  call check_real(error, vmax, 50.0, rel=.true., thr=1.0e-9, more="the velocity at the CFL limit")
  up = [49.0, 100.0, -100.0, 1.0e-7, 1.0e-5]
  call vf_fill(fx, st, [(hm_uni, k=1,5)], up, up)
  call vf_coef(fx, st, dt_long)
  call vertvisc_limit_vel(st%u, st%v, st%h, st%ADp, st%CDp, st%forces, st%visc, dt_long*fx%US%s_to_T, fx%G, fx%GV, &
                          fx%US, st%CS)
  ue = [49.0, vt, -vt, 0.0, 1.0e-5]
  call check_real(error, max_dev_u(fx, st, ue), 0.0, thr=1.0e-9, more="u is truncated at 0.9 of the CFL limit")
  call check_real(error, max_dev_v(fx, st, ue), 0.0, thr=1.0e-9, more="v is truncated at 0.9 of the CFL limit")
  ! Two layers are truncated at each point of the computational domain with a layer that has thickness, for each
  ! component.  This is every point for u, but the v-points on the walls have no thickness.
  n_open = 0
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    if (fx%G%mask2dCu(i,j) > 0.5) n_open = n_open + 2
    if (fx%G%mask2dCv(i,j) > 0.5) n_open = n_open + 2
  enddo ; enddo
  call check(error, n_open < 4 * ni * nj, .true., more="the walls remove some v-points from the count")
  call check(error, st%ntrunc, n_open, more="the number of truncations")
  call vf_finish(fx, st)
end subroutine test_truncation

!> Test the ramping of the CFL truncation value, which goes from CFL_TRUNCATE_START to CFL_TRUNCATE along an inverted
!! parabola over the ramp time once it is activated
subroutine test_cfl_ramp(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(vf_state) :: st
  type(time_type) :: t0, t1, t2

  call vf_setup(fx, st, "vf_ramp", [ character(len=60) :: 'KV = 1.0e-3', 'CFL_TRUNCATE = 0.5', &
                'CFL_TRUNCATE_START = 0.1', 'CFL_TRUNCATE_RAMP_TIME = 1000.0' ])
  t0 = set_time(0) ; t1 = set_time(500) ; t2 = set_time(1000)
  call updateCFLtruncationValue(t1, st%CS, fx%US)
  call check_real(error, st%CS%CFL_trunc, 0.5, thr=0.0, more="no change before the ramping is activated")
  call updateCFLtruncationValue(t0, st%CS, fx%US, activate=.true.)
  call check_real(error, st%CS%CFL_trunc, 0.1, thr=1.0e-14, more="the start value when the ramping is activated")
  call updateCFLtruncationValue(t1, st%CS, fx%US)
  ! Half way through the ramp, 1 - (1 - 1/2)^2 = 3/4 of the change has been made: 0.1 + 0.75 * 0.4 = 0.4.
  call check_real(error, st%CS%CFL_trunc, 0.4, thr=1.0e-14, more="the value half way through the ramp")
  call updateCFLtruncationValue(t2, st%CS, fx%US)
  call check_real(error, st%CS%CFL_trunc, 0.5, thr=1.0e-14, more="the end value at the end of the ramp")
  call check_real(error, st%CS%truncRampTime, 0.0, thr=0.0, more="the ramping is turned off at the end")
  call updateCFLtruncationValue(t0, st%CS, fx%US)
  call check_real(error, st%CS%CFL_trunc, 0.5, thr=0.0, more="the value is kept after the ramp")
  call vf_finish(fx, st)
end subroutine test_cfl_ramp

!> Test the nonlocal boundary layer stress increments of vertFPmix, which are spread over the boundary layer using
!! the shape function of the K-Profile Parameterization
subroutine test_fpmix(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(vf_state) :: st
  type(wave_parameters_CS), pointer :: Waves => NULL()
  real, allocatable :: hbl(:,:), uo(:,:,:), vo(:,:,:), ui(:,:,:), vi(:,:,:)
  real :: sig, dG(5), inc_u(5), inc_v(5), dev_u, dev_v, rho0, hb
  integer :: k, i, j
  real, parameter :: tau = 0.2, cemp = 0.8, a2 = -2.1637, a3 = 0.5831, sig_m = 0.35, G_m = 0.11

  call vf_setup(fx, st, "vf_fpmix", [ character(len=60) :: 'KV = 1.0e-3' ])
  call vf_fill(fx, st, [(hm_uni, k=1,5)], [(0.0, k=1,5)], [(0.0, k=1,5)])
  call vf_coef(fx, st, dt_s)
  allocate(hbl(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=350.0 * fx%GV%m_to_H)
  allocate(uo, mold=st%u) ; allocate(vo, mold=st%v) ; allocate(ui, mold=st%u) ; allocate(vi, mold=st%v)
  allocate(st%forces%omega_w2x(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=0.3)
  allocate(Waves)
  allocate(Waves%Us_x(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,5), source=0.05)
  allocate(Waves%Us_y(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,5), source=-0.02)
  allocate(Waves%WaveNum_Cen(2), source=0.05)
  allocate(Waves%UStk_Hb(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,2), source=0.1)
  allocate(Waves%VStk_Hb(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,2), source=0.05)
  Waves%NumBands = 2
  uo(:,:,:) = st%u(:,:,:) ; vo(:,:,:) = st%v(:,:,:)
  ui(:,:,:) = uo(:,:,:) ; vi(:,:,:) = vo(:,:,:)
  st%forces%taux(:,:) = tau * fx%US%Pa_to_RLZ_T2 ; st%forces%tauy(:,:) = -0.5 * tau * fx%US%Pa_to_RLZ_T2

  ! The layer centers are at 100 and 300 m, within the boundary layer of 350 m, and the one at 500 m is not.  The
  ! derivative of the shape function is 1 + sigma (2 a2 + 3 a3 sigma) above sigma = 0.35 and
  ! 2 G_m (sigma - 1) / (1 - 0.35)^2 below it.
  hb = 350.0
  do k=1,5
    sig = (real(k) - 0.5) * hm_uni / hb
    dG(k) = 0.0
    if (sig < sig_m) dG(k) = 1.0 + sig * (2.0*a2 + 3.0*a3*sig)
    if ((sig >= sig_m) .and. (sig < 1.0)) dG(k) = 2.0 * G_m * (sig - 1.0) / (1.0 - sig_m)**2
  enddo
  rho0 = fx%GV%Rho0 * fx%US%R_to_kg_m3
  inc_u = dt_s * cemp * (tau / rho0) * dG / hb
  inc_v = dt_s * cemp * (-0.5 * tau / rho0) * dG / hb
  call vertFPmix(ui, vi, uo, vo, hbl, st%h, st%forces, dt_s*fx%US%s_to_T, .false., cemp, fx%G, fx%GV, fx%US, st%CS, &
                 st%OBC, Waves)
  i = fx%G%isc ; j = fx%G%jsc
  dev_u = maxval(abs((ui(i,j,:) - uo(i,j,:)) * fx%US%L_T_to_m_s - inc_u))
  dev_v = maxval(abs((vi(i,j,:) - vo(i,j,:)) * fx%US%L_T_to_m_s - inc_v))
  call check_real(error, dev_u / maxval(abs(inc_u)), 0.0, thr=1.0e-9, more="u increments from the nonlocal stress")
  call check_real(error, dev_v / maxval(abs(inc_v)), 0.0, thr=1.0e-9, more="v increments from the nonlocal stress")
  call check(error, (inc_u(1) < 0.0) .and. (inc_u(2) < 0.0) .and. (dG(3) == 0.0), .true., &
             more="the increments are nonzero in the two layers in the boundary layer and zero below it")
  call check_real(error, abs(ui(i,j,3) - uo(i,j,3)) + abs(ui(i,j,4) - uo(i,j,4)) + abs(ui(i,j,5) - uo(i,j,5)), &
                  0.0, thr=0.0, &
                  more="no increment below the boundary layer")

  ! With no stress there are no increments, and with the diagnostics of the post-processing the velocities are the same.
  st%forces%taux(:,:) = 0.0 ; st%forces%tauy(:,:) = 0.0
  ui(:,:,:) = uo(:,:,:) ; vi(:,:,:) = vo(:,:,:)
  call vertFPmix(ui, vi, uo, vo, hbl, st%h, st%forces, dt_s*fx%US%s_to_T, .true., cemp, fx%G, fx%GV, fx%US, st%CS, &
                 st%OBC, Waves)
  call check_real(error, maxval(abs(ui - uo)) + maxval(abs(vi - vo)), 0.0, thr=0.0, &
       more="no increments without a stress")
  call vf_finish(fx, st)
end subroutine test_fpmix

!> The thicknesses and coupling coefficients that are expected between two columns for a given open boundary
!! condition, with the viscosities of the shear in each column (in MKS units)
subroutine obc_ref(sel, hL, hR, ksL, ksR, kv, hv, a)
  integer, intent(in)  :: sel    !< 1 if the boundary is at the east or north side so that the thicknesses of the
                                 !! first column are used, -1 for west or south so that those of the second column
                                 !! are used, or 0 for no boundary and the mean of the two [nondim]
  real,    intent(in)  :: hL(:)  !< The layer thicknesses in the west or south column [m]
  real,    intent(in)  :: hR(:)  !< The layer thicknesses in the east or north column [m]
  real,    intent(in)  :: ksL(:) !< The shear viscosities at the interfaces in the west or south column [m2 s-1]
  real,    intent(in)  :: ksR(:) !< The shear viscosities at the interfaces in the east or north column [m2 s-1]
  real,    intent(in)  :: kv     !< The background viscosity [m2 s-1]
  real,    intent(out) :: hv(:)  !< The thicknesses at the velocity point [m]
  real,    intent(out) :: a(:)   !< The coupling coefficients across the interfaces at the velocity point [m s-1]
  real :: ks(size(a))
  integer :: K, n

  n = size(hv)
  if (sel > 0) then ; hv = hL ; ks = ksL
  elseif (sel < 0) then ; hv = hR ; ks = ksR
  else ; hv = 0.5 * (hL + hR) ; ks = 0.5 * (ksL + ksR) ; endif
  a(1) = 0.0
  do K=2,n ; a(K) = (kv + ks(K)) / (0.5 * (hv(K) + hv(K-1))) ; enddo
  a(n+1) = kv / (0.5 * hv(n))
end subroutine obc_ref

!> Test that thicknesses and shear viscosities are projected outward across open boundaries with a zero-gradient
!! condition
subroutine test_obc(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(vf_state) :: st
  type(ocean_OBC_type), pointer :: OBC => NULL()
  real :: hL(5), hR(5), ksL(6), ksR(6), hv(5), a(6), err_a, err_h, kv, sc
  integer :: i, j, k, K2, sel, ii
  real, parameter :: ck = 1.0e-3

  kv = 1.0e-3
  call vf_setup(fx, st, "vf_obc", [ character(len=60) :: 'KV = 1.0e-3' ])
  do k=1,5
    do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
      sc = (100.0 + 30.0*real(i - fx%G%isc) + 20.0*real(j - fx%G%jsc)) * (1.0 + 0.1*real(k))
      st%h(i,j,k) = sc * fx%GV%m_to_H ; st%dz(i,j,k) = sc * fx%US%m_to_Z
    enddo ; enddo
  enddo
  allocate(st%visc%Kv_shear(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,6), source=0.0)
  do K2=1,6 ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    st%visc%Kv_shear(i,j,K2) = ck * real(K2) * (1.0 + 0.1*real(i - fx%G%isc) + 0.05*real(j - fx%G%jsc)) &
        * fx%GV%m2_s_to_HZ_T
  enddo ; enddo ; enddo
  allocate(OBC)
  OBC%u_E_OBCs_on_PE = .true. ; OBC%u_W_OBCs_on_PE = .true. ; OBC%v_N_OBCs_on_PE = .true. ; OBC%v_S_OBCs_on_PE = .true.
  allocate(OBC%segnum_u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed), source=0)
  allocate(OBC%segnum_v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB), source=0)
  OBC%segnum_u(fx%G%isc+1,:) = 1 ; OBC%segnum_u(fx%G%isc+2,:) = -1
  OBC%segnum_v(:,fx%G%jsc) = 1 ; OBC%segnum_v(:,fx%G%jsc+1) = -1
  st%OBC => OBC
  call vf_coef(fx, st, dt_s)
  err_a = 0.0 ; err_h = 0.0
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%IscB,fx%G%IecB ; if (fx%G%mask2dCu(i,j) > 0.5) then
    sel = 0 ; if (OBC%segnum_u(i,j) > 0) sel = 1 ; if (OBC%segnum_u(i,j) < 0) sel = -1
    do k=1,5
      hL(k) = (100.0 + 30.0*real(i - fx%G%isc) + 20.0*real(j - fx%G%jsc)) * (1.0 + 0.1*real(k))
      hR(k) = hL(k) + 30.0 * (1.0 + 0.1*real(k))
    enddo
    do K2=1,6
      ksL(K2) = ck * real(K2) * (1.0 + 0.1*real(i - fx%G%isc) + 0.05*real(j - fx%G%jsc))
      ksR(K2) = ksL(K2) + ck * real(K2) * 0.1
    enddo
    call obc_ref(sel, hL, hR, ksL, ksR, kv, hv, a)
    err_a = max(err_a, maxval(abs(st%CS%a_u(i,j,:) * fx%US%s_to_T / fx%GV%m_to_H - a)) / maxval(a))
    err_h = max(err_h, maxval(abs(st%CS%h_u(i,j,:) / fx%GV%m_to_H - hv)) / maxval(hv))
  endif ; enddo ; enddo
  call check_real(error, err_a, 0.0, thr=1.0e-9, more="u coupling with open boundaries on either side")
  call check_real(error, err_h, 0.0, thr=1.0e-9, more="u thicknesses with open boundaries on either side")
  err_a = 0.0 ; err_h = 0.0
  do j=fx%G%JscB,fx%G%JecB ; do i=fx%G%isc,fx%G%iec ; if (fx%G%mask2dCv(i,j) > 0.5) then
    sel = 0 ; if (OBC%segnum_v(i,j) > 0) sel = 1 ; if (OBC%segnum_v(i,j) < 0) sel = -1
    do k=1,5
      hL(k) = (100.0 + 30.0*real(i - fx%G%isc) + 20.0*real(j - fx%G%jsc)) * (1.0 + 0.1*real(k))
      hR(k) = hL(k) + 20.0 * (1.0 + 0.1*real(k))
    enddo
    do K2=1,6
      ksL(K2) = ck * real(K2) * (1.0 + 0.1*real(i - fx%G%isc) + 0.05*real(j - fx%G%jsc))
      ksR(K2) = ksL(K2) + ck * real(K2) * 0.05
    enddo
    call obc_ref(sel, hL, hR, ksL, ksR, kv, hv, a)
    err_a = max(err_a, maxval(abs(st%CS%a_v(i,j,:) * fx%US%s_to_T / fx%GV%m_to_H - a)) / maxval(a))
    err_h = max(err_h, maxval(abs(st%CS%h_v(i,j,:) / fx%GV%m_to_H - hv)) / maxval(hv))
  endif ; enddo ; enddo
  call check_real(error, err_a, 0.0, thr=1.0e-9, more="v coupling with open boundaries on either side")
  call check_real(error, err_h, 0.0, thr=1.0e-9, more="v thicknesses with open boundaries on either side")
  ii = fx%G%isc + 1
  call check(error, OBC%segnum_u(ii,fx%G%jsc) /= OBC%segnum_u(ii+1,fx%G%jsc), .true., more="the boundaries differ")
  ! The open boundary velocities are applied after the viscous step, but there are no segments here, so vertvisc runs.
  call vf_run(fx, st, dt_s)
  st%OBC => NULL()
  deallocate(OBC)
  call vf_finish(fx, st)
end subroutine test_obc

!> Test that the accelerations of columns with velocities that exceed the CFL report value are written to files,
!! and that the velocities are truncated in the same way as when they are not written
subroutine test_trunc_file(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(vf_state) :: st
  real :: up(5), ue(5), vmax, vt
  integer :: ni, nj, i, j, k, n_open
  logical :: exists_u, exists_v
  integer :: nlines_u, nlines_v ! The number of lines in the files of the truncated columns
  real, parameter :: dt_long = 1000.0

  ! The files are removed first so that a file left by an earlier run cannot be mistaken for new output.
  call remove_files([character(len=40) :: 'MOM_vert_friction_u_trunc.txt', 'MOM_vert_friction_v_trunc.txt'])
  call set_calendar_type(NOLEAP) ! The report of a truncation gives the date
  call vf_setup(fx, st, "vf_tfile", [ character(len=60) :: 'KV = 1.0e-3', 'CFL_TRUNCATE = 0.5', 'CFL_REPORT = 0.4', &
                'U_TRUNC_FILE = MOM_vert_friction_u_trunc.txt', 'V_TRUNC_FILE = MOM_vert_friction_v_trunc.txt' ], &
                accel=.true.)
  ni = fx%G%iec - fx%G%isc + 1 ; nj = fx%G%jec - fx%G%jsc + 1
  vmax = 0.5 * (fx%G%areaT(fx%G%isc,fx%G%jsc) / fx%G%dy_Cu(fx%G%isc,fx%G%jsc)) * fx%US%L_to_m / dt_long
  vt = 0.9 * vmax
  up = [10.0, 45.0, -100.0, 1.0e-7, 30.0]
  call vf_fill(fx, st, [(hm_uni, k=1,5)], up, up)
  call vf_coef(fx, st, dt_long)
  call vertvisc_limit_vel(st%u, st%v, st%h, st%ADp, st%CDp, st%forces, st%visc, dt_long*fx%US%s_to_T, fx%G, fx%GV, &
                          fx%US, st%CS)
  ue = [10.0, 45.0, -vt, 1.0e-7, 30.0]
  call check_real(error, max_dev_u(fx, st, ue), 0.0, thr=1.0e-9, &
       more="u is truncated the same way when columns are written")
  call check_real(error, max_dev_v(fx, st, ue), 0.0, thr=1.0e-9, &
       more="v is truncated the same way when columns are written")
  n_open = 0
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    if (fx%G%mask2dCu(i,j) > 0.5) n_open = n_open + 1
    if (fx%G%mask2dCv(i,j) > 0.5) n_open = n_open + 1
  enddo ; enddo
  call check(error, st%ntrunc, n_open, more="one layer is truncated at each point")
  call vf_finish(fx, st)
  inquire(file='MOM_vert_friction_u_trunc.txt', exist=exists_u)
  inquire(file='MOM_vert_friction_v_trunc.txt', exist=exists_v)
  call check(error, exists_u .and. exists_v, .true., more="the files of the columns with truncations are written")
  nlines_u = count_lines('MOM_vert_friction_u_trunc.txt') ; nlines_v = count_lines('MOM_vert_friction_v_trunc.txt')
  call check(error, nlines_u > 0, .true., more="the file of the u columns with truncations has contents")
  call check(error, nlines_v > 0, .true., more="the file of the v columns with truncations has contents")
  call remove_files([character(len=40) :: 'MOM_vert_friction_u_trunc.txt', 'MOM_vert_friction_v_trunc.txt'])
end subroutine test_trunc_file

!> Return the number of lines in a file, or 0 if it does not exist.
function count_lines(filename) result(n)
  character(len=*), intent(in) :: filename !< The name of the file
  integer :: n !< The number of lines in the file
  integer :: unit, ios
  logical :: exists

  n = 0
  inquire(file=filename, exist=exists)
  if (.not.exists) return
  open(newunit=unit, file=filename, status='old', action='read')
  do
    read(unit, '(a)', iostat=ios)
    if (ios /= 0) exit
    n = n + 1
  enddo
  close(unit)
end function count_lines

end module MOM_vert_friction_tests
