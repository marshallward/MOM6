! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the mesoscale eddy kinetic energy (MEKE) parameterization: its allocation and initialization, the
!! sources, the damping and the diffusion and advection terms of the prognostic equation for the energy, the
!! equilibrium values that the energy is initialized with, the mixing length scales and the mixing coefficients
!! that are derived from the energy.
!!
!! The tests run on the shared grid of the test fixture, which a driver sets to an 8 x 8 x 5 Cartesian beta-plane
!! with 100 km cells, 3 halo points and a flat bottom 1000 m deep.  The grid is zonally reentrant and has walls to
!! the north and south.  The layers are 200 m thick and there is no flow, so the column mass and the depth are
!! uniform.  The energy is E, per unit mass, with units of m2 s-2, and every source is a rate of change of E.  Each
!! test turns on the terms that it examines, so that the new value of E follows from a short calculation that is
!! written out in the test.  The expected values are calculated in MKS units and compared with results converted to
!! MKS units, so that a run with dimensional rescaling tests dimensional consistency.
module MOM_MEKE_tests

use MOM_database_comms, only : dbcomms_CS_type
use MOM_MEKE, only : MEKE_CS, MEKE_init, MEKE_alloc_register_restart, step_forward_MEKE, MEKE_end
use MOM_MEKE, only : vertical_average_interface
use MOM_MEKE_types, only : MEKE_type
use MOM_time_manager, only : set_calendar_type, GREGORIAN
use MOM_restart, only : MOM_restart_CS, restart_init, restart_end, set_initialized
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, check_real_array
use MOM_variables, only : thermo_var_ptrs, vertvisc_type
use netcdf, only : nf90_create, nf90_def_dim, nf90_def_var, nf90_put_att, nf90_enddef, nf90_put_var, nf90_close
use netcdf, only : nf90_strerror, NF90_CLOBBER, NF90_DOUBLE, NF90_NOERR, NF90_UNLIMITED
use MOM_error_handler, only : MOM_error, FATAL
use testdrive, only : error_type, new_unittest, unittest_type, to_string

implicit none ; private

public :: collect_tests
public :: meke_state, setup_meke, end_meke, do_step, run_full_scenario, nodamp_lines, full_lines

real, parameter :: dx_m = 1.0e5     !< The grid spacing of the fixture grid [m]
real, parameter :: area_m2 = 1.0e10 !< The area of a grid cell [m2]
real, parameter :: htot_m = 1000.0  !< The depth of the water column, and the sum of the layer thicknesses [m]
real, parameter :: dz_m = 200.0     !< The thickness of each layer [m]
real, parameter :: cdrag_m = 0.003  !< The default drag coefficient [nondim]
character(len=80), parameter :: nodamp_lines(4) = [ character(len=80) :: 'MEKE_COLD_START = True', &
    'MEKE_CB = 0.0', 'MEKE_VISC_DRAG = False', 'MEKE_ALPHA_GRID = 1.0' ] !< Parameters that turn off every
                       !! damping term and start MEKE from zero, so that only the terms that a test adds act

!> The model state and the control structures that a test uses
type :: meke_state
  type(MEKE_type) :: MEKE                  !< The MEKE fields
  type(MEKE_CS) :: CS                      !< The MEKE control structure
  type(MOM_restart_CS), pointer :: restart_CS => NULL() !< The restart control structure
  type(vertvisc_type) :: visc              !< The viscosities, of which only the bottom boundary layer is used
  type(thermo_var_ptrs) :: tv              !< The thermodynamic state, which is not used
  type(dbcomms_CS_type) :: dbcomms         !< The database communication, which is not used
  real, allocatable :: h(:,:,:)            !< Layer thicknesses [H ~> m or kg m-2]
  real, allocatable :: hu(:,:,:)           !< Accumulated zonal mass flux [H L2 ~> m3 or kg]
  real, allocatable :: hv(:,:,:)           !< Accumulated meridional mass flux [H L2 ~> m3 or kg]
  real, allocatable :: u(:,:,:)            !< Zonal velocity [L T-1 ~> m s-1]
  real, allocatable :: v(:,:,:)            !< Meridional velocity [L T-1 ~> m s-1]
  real, allocatable :: SN_u(:,:)           !< Eady growth rate at u-points [T-1 ~> s-1]
  real, allocatable :: SN_v(:,:)           !< Eady growth rate at v-points [T-1 ~> s-1]
  logical :: used = .false.                !< True if MEKE is used
  logical :: in_dynamics = .false.         !< True if MEKE is stepped with the dynamics
end type meke_state

contains

!> Collect the tests of the MEKE parameterization
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("allocation follows the parameters", test_allocation), &
    new_unittest("parameters are read and scaled", test_init_parameters), &
    new_unittest("no sources leave MEKE at zero", test_zero_state), &
    new_unittest("a background source grows MEKE linearly", test_background_source), &
    new_unittest("linear damping and positivity", test_linear_damping), &
    new_unittest("quadratic bottom drag", test_quadratic_drag), &
    new_unittest("drag from the bottom boundary layer", test_viscous_drag), &
    new_unittest("energy sources from GM, friction and GME", test_sources), &
    new_unittest("lateral diffusion", test_diffusion), &
    new_unittest("Strang splitting of damping and diffusion", test_strang), &
    new_unittest("biharmonic diffusion", test_biharmonic), &
    new_unittest("advection", test_advection), &
    new_unittest("mixing length blend", test_length_scales), &
    new_unittest("mixing length with topographic beta", test_topographic_beta), &
    new_unittest("diffusivity and viscosities from MEKE", test_mixing_coefficients), &
    new_unittest("equilibrium value of the energy", test_equilibrium), &
    new_unittest("alternative equilibrium and restoring", test_equilibrium_alt), &
    new_unittest("restarted MEKE is not reset", test_restarted), &
    new_unittest("depth from the bathymetry or the layer thicknesses", test_total_depth), &
    new_unittest("energy read from a file", test_eke_file), &
    new_unittest("thickness-weighted average over interfaces", test_vertical_average), &
    new_unittest("debugging checksums do not change results", test_debug) ]
end subroutine collect_tests

! ----------------------------------------------------------------------------------------------------------------
!  Helpers
! ----------------------------------------------------------------------------------------------------------------

!> Set up a test with the given parameter lines, initialize MEKE and allocate the model state
subroutine setup_meke(fx, st, name, lines, restarted, use_MEKE)
  type(test_fixture_type), target, intent(inout) :: fx    !< The model setup
  type(meke_state), target,        intent(out)   :: st    !< The model state and control structures
  character(len=*),                intent(in)    :: name  !< A name for the test
  character(len=*),                intent(in)    :: lines(:) !< Lines of MOM_input text for MEKE
  logical, optional,               intent(in)    :: restarted !< If true, MEKE is marked as read from a restart file
  logical, optional,               intent(in)    :: use_MEKE !< If false, MEKE is not used, by default true
  ! Local variables
  character(len=80) :: use_line ! The line of text that turns MEKE on or off
  integer :: isd, ied, jsd, jed, nz ! Array bounds

  use_line = 'USE_MEKE = True'
  if (present(use_MEKE)) then ; if (.not.use_MEKE) use_line = 'USE_MEKE = False' ; endif
  call test_fixture_init(fx, name, [ character(len=80) :: use_line, lines ])
  call restart_init(fx%PF, st%restart_CS)
  call MEKE_alloc_register_restart(fx%G%HI, fx%US, fx%PF, st%MEKE, st%restart_CS)
  if (present(restarted)) then ; if (restarted) call set_initialized("MEKE", st%restart_CS) ; endif
  st%used = MEKE_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, st%dbcomms, st%CS, st%MEKE, st%restart_CS, &
                      st%in_dynamics)
  if (.not.st%used) return

  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed ; nz = fx%GV%ke
  allocate(st%h(isd:ied,jsd:jed,nz), source=dz_m*fx%GV%m_to_H)
  allocate(st%hu(fx%G%IsdB:fx%G%IedB,jsd:jed,nz), source=0.0)
  allocate(st%hv(isd:ied,fx%G%JsdB:fx%G%JedB,nz), source=0.0)
  allocate(st%u(fx%G%IsdB:fx%G%IedB,jsd:jed,nz), source=0.0)
  allocate(st%v(isd:ied,fx%G%JsdB:fx%G%JedB,nz), source=0.0)
  allocate(st%SN_u(fx%G%IsdB:fx%G%IedB,jsd:jed), source=0.0)
  allocate(st%SN_v(isd:ied,fx%G%JsdB:fx%G%JedB), source=0.0)
  ! The bottom boundary layer has no thickness unless a test gives it one, so it produces no drag.
  allocate(st%visc%bbl_thick_u(fx%G%IsdB:fx%G%IedB,jsd:jed), source=0.0)
  allocate(st%visc%bbl_thick_v(isd:ied,fx%G%JsdB:fx%G%JedB), source=0.0)
  allocate(st%visc%Kv_bbl_u(fx%G%IsdB:fx%G%IedB,jsd:jed), source=0.0)
  allocate(st%visc%Kv_bbl_v(isd:ied,fx%G%JsdB:fx%G%JedB), source=0.0)
end subroutine setup_meke

!> Allocate the field of the biharmonic friction source if it is needed and is not allocated.  The allocation routine
!! looks for the parameter with the name MEKE_bhFRCOEFF, which does not match the name MEKE_BHFRCOEFF that
!! the initialization reads, so this field is never allocated by the routine.
subroutine ensure_bh(fx, st)
  type(test_fixture_type), intent(in)    :: fx !< The model setup
  type(meke_state),        intent(inout) :: st !< The model state and control structures

  if (.not.allocated(st%MEKE%mom_src_bh)) &
    allocate(st%MEKE%mom_src_bh(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=0.0)
end subroutine ensure_bh

!> Release the MEKE fields and the test setup
subroutine end_meke(fx, st)
  type(test_fixture_type), intent(inout) :: fx !< The model setup
  type(meke_state),        intent(inout) :: st !< The model state and control structures

  call MEKE_end(st%MEKE)
  call restart_end(st%restart_CS)
  call test_fixture_end(fx)
  if (allocated(st%h)) deallocate(st%h, st%hu, st%hv, st%u, st%v, st%SN_u, st%SN_v)
  if (allocated(st%visc%bbl_thick_u)) deallocate(st%visc%bbl_thick_u, st%visc%bbl_thick_v, st%visc%Kv_bbl_u, &
                                                 st%visc%Kv_bbl_v)
end subroutine end_meke

!> Step MEKE forward by dt_s seconds
subroutine do_step(fx, st, dt_s)
  type(test_fixture_type), intent(inout) :: fx   !< The model setup
  type(meke_state),        intent(inout) :: st   !< The model state and control structures
  real,                    intent(in)    :: dt_s !< The time step [s]

  call step_forward_MEKE(st%MEKE, st%h, st%SN_u, st%SN_v, st%visc, dt_s*fx%US%s_to_T, fx%G, fx%GV, fx%US, st%CS, &
                         st%hu, st%hv, st%u, st%v, st%tv, fx%Time)
end subroutine do_step

!> The energy of the interior points, in m2 s-2, with indices from 1
function get_E(fx, st) result(E)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(meke_state),        intent(in) :: st !< The model state and control structures
  real, allocatable :: E(:,:) !< The energy of the computational domain [m2 s-2]

  allocate(E(fx%G%iec-fx%G%isc+1, fx%G%jec-fx%G%jsc+1))
  E(:,:) = st%MEKE%MEKE(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec) / (fx%US%m_s_to_L_T**2)
end function get_E

!> Set the energy of the interior points from an array in m2 s-2 with indices from 1, and the halos to zero
subroutine set_E(fx, st, E)
  type(test_fixture_type), intent(in)    :: fx    !< The model setup
  type(meke_state),        intent(inout) :: st    !< The model state and control structures
  real,                    intent(in)    :: E(:,:) !< The energy [m2 s-2]

  st%MEKE%MEKE(:,:) = 0.0
  st%MEKE%MEKE(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec) = E(:,:) * (fx%US%m_s_to_L_T**2)
end subroutine set_E

!> A smooth pattern with no symmetries, for filling fields [nondim]
real function pat(i, j)
  integer, intent(in) :: i !< The first index
  integer, intent(in) :: j !< The second index

  pat = 1.0 + 0.4*sin(2.1*real(i) + 1.3*real(j)) + 0.2*cos(0.7*real(i) - 2.9*real(j))
end function pat

!> The number of points of the computational domain in x
integer function nx(fx)
  type(test_fixture_type), intent(in) :: fx !< The model setup

  nx = fx%G%iec - fx%G%isc + 1
end function nx

!> The number of points of the computational domain in y
integer function ny(fx)
  type(test_fixture_type), intent(in) :: fx !< The model setup

  ny = fx%G%jec - fx%G%jsc + 1
end function ny

!> Check that two fields of the interior agree to within a relative tolerance of the largest expected value
subroutine check_field(error, actual, expected, more, rtol)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  real,                          intent(in) :: actual(:,:)   !< The field being tested [A]
  real,                          intent(in) :: expected(:,:) !< The expected field [A]
  character(len=*),              intent(in) :: more          !< Context added to any failure message
  real,                          intent(in) :: rtol          !< The tolerance relative to the largest expected
                                                             !! magnitude [nondim]

  call check_real_array(error, pack(actual, .true.), pack(expected, .true.), more=more, &
                        thr=rtol*maxval(abs(expected)))
end subroutine check_field

!> Check that a value is within a relative tolerance of the expected value
subroutine check_near(error, actual, expected, more, rtol)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  real,             intent(in) :: actual   !< The value being tested [A]
  real,             intent(in) :: expected !< The expected value [A]
  character(len=*), intent(in) :: more     !< Context added to any failure message
  real,             intent(in) :: rtol     !< The relative tolerance [nondim]

  call check_real(error, actual, expected, more=more, thr=rtol*abs(expected))
end subroutine check_near

!> The text of a real number
function rs(x) result(s)
  real, intent(in) :: x !< The number
  character(len=:), allocatable :: s !< Its text
  character(len=32) :: buf

  write(buf, '(es24.16)') x
  s = trim(adjustl(buf))
end function rs

!> The mass of the water column [kg m-2]
real function mass_kg(fx)
  type(test_fixture_type), intent(in) :: fx !< The model setup

  mass_kg = real(fx%GV%ke) * dz_m * fx%GV%m_to_H * fx%GV%H_to_kg_m2
end function mass_kg

!> Set the Eady growth rate at every face [s-1]
subroutine set_SN(fx, st, SNu, SNv)
  type(test_fixture_type), intent(in)    :: fx  !< The model setup
  type(meke_state),        intent(inout) :: st  !< The model state and control structures
  real,                    intent(in)    :: SNu !< The Eady growth rate at u-points [s-1]
  real,                    intent(in)    :: SNv !< The Eady growth rate at v-points [s-1]

  st%SN_u(:,:) = SNu * fx%US%T_to_s ; st%SN_v(:,:) = SNv * fx%US%T_to_s
end subroutine set_SN

!> Set the flux of the layers so that the Courant number of a uniform flow along x and y is cx and cy, with
!! the transport at the walls to the north and south set to zero
subroutine set_transport(fx, st, cx, cy)
  type(test_fixture_type), intent(in)    :: fx !< The model setup
  type(meke_state),        intent(inout) :: st !< The model state and control structures
  real,                    intent(in)    :: cx !< The Courant number of the transport along x [nondim]
  real,                    intent(in)    :: cy !< The Courant number of the transport along y [nondim]
  integer :: i, j, k ! Loop indices

  do k=1,fx%GV%ke
    st%hu(:,:,k) = cx * st%h(fx%G%isd,fx%G%jsd,k) * fx%G%areaT(fx%G%isc,fx%G%jsc)
    st%hv(:,:,k) = cy * st%h(fx%G%isd,fx%G%jsd,k) * fx%G%areaT(fx%G%isc,fx%G%jsc)
    do i=fx%G%isd,fx%G%ied
      st%hv(i,fx%G%jsc-1,k) = 0.0 ; st%hv(i,fx%G%jec,k) = 0.0
    enddo
  enddo
end subroutine set_transport

!> The magnitude of the combined planetary and topographic vorticity gradient [s-1 m-1] at a point, as the module
!! describes it: the planetary gradient plus the weighted gradient of the depth, scaled by f / D
subroutine beta_expected(fx, i, j, c_beta, beta)
  type(test_fixture_type), intent(in)  :: fx     !< The model setup
  integer,                 intent(in)  :: i      !< The i-index of the point
  integer,                 intent(in)  :: j      !< The j-index of the point
  real,                    intent(in)  :: c_beta !< The weight of the topographic beta [nondim]
  real,                    intent(out) :: beta   !< The magnitude of the combined vorticity gradient [s-1 m-1]
  real :: f, D(-1:1,-1:1) ! The Coriolis parameter at the point [s-1] and the depths around it [m]
  real :: bx, by, dFdx, dFdy ! The topographic and planetary vorticity gradients [s-1 m-1]
  integer :: a, b ! Offsets

  do b=-1,1 ; do a=-1,1
    D(a,b) = max(fx%G%meanSL(i+a,j+b) + fx%G%bathyT(i+a,j+b), 0.0) * fx%US%Z_to_m
  enddo ; enddo
  f = 0.25 * ((fx%G%CoriolisBu(i,j) + fx%G%CoriolisBu(i-1,j-1)) + (fx%G%CoriolisBu(i-1,j) + fx%G%CoriolisBu(i,j-1)))
  f = f * fx%US%s_to_T
  bx = -c_beta * f * 0.5 * ((D(1,0) - D(0,0)) / (dx_m * max(D(1,0), D(0,0))) + &
                            (D(0,0) - D(-1,0)) / (dx_m * max(D(0,0), D(-1,0))))
  by = -c_beta * f * 0.5 * ((D(0,1) - D(0,0)) / (dx_m * max(D(0,1), D(0,0))) + &
                            (D(0,0) - D(0,-1)) / (dx_m * max(D(0,0), D(0,-1))))
  dFdx = fx%G%dF_dx(i,j) * fx%US%s_to_T * fx%US%m_to_L
  dFdy = fx%G%dF_dy(i,j) * fx%US%s_to_T * fx%US%m_to_L
  beta = sqrt((dFdx + bx)**2 + (dFdy + by)**2)
end subroutine beta_expected

!> The expected barotropic factor gamma_t^2 [nondim] for the deformation radius Rd_dx times the grid spacing, with
!! the parameter Ct and the minimum gamma2, for the depth of the fixture
real function gamma_t2(Ct, Rd_dx, gmin, cd)
  real, intent(in) :: Ct    !< The coefficient MEKE_CT [nondim]
  real, intent(in) :: Rd_dx !< The deformation radius over the grid spacing [nondim]
  real, intent(in) :: gmin  !< The minimum gamma^2 [nondim]
  real, intent(in) :: cd    !< The drag coefficient [nondim]

  gamma_t2 = 1.0
  if (Ct > 0.0) gamma_t2 = 1.0 / (1.0 + Ct * (Rd_dx * dx_m) / (htot_m / cd))**0.25
  gamma_t2 = max(gamma_t2, gmin)
end function gamma_t2

!> The mixing length [m] at a point of the interior for the given parameters, with the energy E0 [m2 s-2], the Eady
!! growth rate SN [s-1], the beta that is given [s-1 m-1], the deformation radius over the grid spacing and the
!! length scales weights.  The weights are, in order, deformation, Rhines, Eady, friction and grid, then the fixed
!! length in m.  If minimum is true the scales are combined with a minimum, bounded by lmax [m].
real function lmix_expected(weights, Lfixed, E0, SN, beta, Rd_dx, minimum, lmax)
  real, intent(in) :: weights(5) !< The weights of the deformation, Rhines, Eady, frictional and grid scales [nondim]
  real, intent(in) :: Lfixed     !< The fixed mixing length [m]
  real, intent(in) :: E0         !< The energy [m2 s-2]
  real, intent(in) :: SN         !< The Eady growth rate [s-1]
  real, intent(in) :: beta       !< The vorticity gradient [s-1 m-1]
  real, intent(in) :: Rd_dx      !< The deformation radius over the grid spacing [nondim]
  logical, intent(in) :: minimum !< If true, combine the scales with a minimum
  real, intent(in) :: lmax       !< The upper bound of the length in the minimum [m]
  real :: L(6), a(6), Ue, inv ! The scales [m], their weights [nondim], the eddy velocity [m s-1] and a sum [m-1]
  integer :: n

  Ue = sqrt(2.0 * E0)
  ! The order is deformation, Rhines, Eady, friction, grid, fixed
  L(1) = Rd_dx * dx_m ; L(2) = sqrt(Ue / max(beta, 1.0e-30)) ; L(3) = Ue / max(SN, 1.0e-15)
  L(4) = htot_m / cdrag_m ; L(5) = dx_m ; L(6) = Lfixed
  a(1:5) = weights ; a(6) = 1.0
  if (minimum) then
    lmix_expected = lmax
    do n=1,6
      if (a(n) * L(n) > 0.0) lmix_expected = min(lmix_expected, a(n) * L(n))
    enddo
  else
    inv = 0.0
    do n=1,6
      if (a(n) * L(n) > 0.0) inv = inv + 1.0 / (a(n) * L(n))
    enddo
    lmix_expected = 0.0
    if (inv > 0.0) lmix_expected = 1.0 / inv
  endif
end function lmix_expected

! ----------------------------------------------------------------------------------------------------------------
!  Tests
! ----------------------------------------------------------------------------------------------------------------

!> The fields that are allocated follow from the parameters that say which terms are used, and are released by
!! MEKE_end.
subroutine test_allocation(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(meke_state), target :: st ! The model state and control structures

  call setup_meke(fx, st, "meke_alloc_all", [ character(len=80) :: 'MEKE_GMCOEFF = 0.5', 'MEKE_FRCOEFF = 0.2', &
      'MEKE_GMECOEFF = 0.1', 'USE_KH_IN_MEKE = True', 'SQG_USE_MEKE = True', &
      'MEKE_VISCOSITY_COEFF_KU = 0.1', 'MEKE_VISCOSITY_COEFF_AU = 0.2', 'LAPLACIAN = True', 'BIHARMONIC = True' ])
  call check(error, st%used, .true., more="MEKE is used when USE_MEKE is true")
  call check(error, allocated(st%MEKE%MEKE) .and. allocated(st%MEKE%Rd_dx_h), .true., more="MEKE and Rd_dx_h")
  call check(error, allocated(st%MEKE%GM_src) .and. allocated(st%MEKE%GME_snk), .true., more="GM source and GME sink")
  call check(error, allocated(st%MEKE%mom_src), .true., more="momentum source")
  call check(error, allocated(st%MEKE%Kh) .and. allocated(st%MEKE%Ku) .and. allocated(st%MEKE%Au), .true., &
             more="diffusivity and viscosities")
  call check(error, allocated(st%MEKE%Le) .and. allocated(st%MEKE%Kh_diff), .true., more="length scale and Kh_diff")
  call check_real(error, maxval(abs(st%MEKE%MEKE)), 0.0, thr=0.0, more="MEKE starts at zero")
  call MEKE_end(st%MEKE)
  call check(error, allocated(st%MEKE%MEKE) .or. allocated(st%MEKE%GM_src) .or. allocated(st%MEKE%mom_src) .or. &
                    allocated(st%MEKE%mom_src_bh) .or. allocated(st%MEKE%GME_snk) .or. allocated(st%MEKE%Kh) .or. &
                    allocated(st%MEKE%Ku) .or. allocated(st%MEKE%Au) .or. allocated(st%MEKE%Le) .or. &
                    allocated(st%MEKE%Kh_diff) .or. allocated(st%MEKE%Rd_dx_h), .false., &
             more="MEKE_end releases every field")
  call end_meke(fx, st)

  call setup_meke(fx, st, "meke_alloc_min", [ character(len=80) :: 'MEKE_KHCOEFF = -1.0' ])
  call check(error, allocated(st%MEKE%MEKE) .and. allocated(st%MEKE%Rd_dx_h), .true., more="minimal MEKE fields")
  call check(error, allocated(st%MEKE%GM_src) .or. allocated(st%MEKE%GME_snk) .or. allocated(st%MEKE%mom_src) .or. &
                    allocated(st%MEKE%mom_src_bh) .or. allocated(st%MEKE%Kh) .or. allocated(st%MEKE%Ku) .or. &
                    allocated(st%MEKE%Au) .or. allocated(st%MEKE%Le) .or. allocated(st%MEKE%Kh_diff), .false., &
             more="no optional fields without the terms that need them")
  call end_meke(fx, st)

  call setup_meke(fx, st, "meke_alloc_fr", [ character(len=80) :: 'MEKE_FRCOEFF = 0.2' ])
  call check(error, allocated(st%MEKE%mom_src), .true., more="a friction source needs mom_src")
  call check(error, allocated(st%MEKE%mom_src_bh), .false., more="a Laplacian friction source needs no mom_src_bh")
  call end_meke(fx, st)

  call setup_meke(fx, st, "meke_alloc_gme", [ character(len=80) :: 'MEKE_GMECOEFF = 0.2' ])
  call check(error, allocated(st%MEKE%mom_src) .and. allocated(st%MEKE%GME_snk), .true., &
             more="a GME sink needs mom_src and GME_snk")
  call end_meke(fx, st)

  call setup_meke(fx, st, "meke_alloc_off", [ character(len=80) :: 'MEKE_GMCOEFF = 0.5' ], use_MEKE=.false.)
  call check(error, st%used, .false., more="MEKE is not used when USE_MEKE is false")
  call check(error, allocated(st%MEKE%MEKE) .or. allocated(st%MEKE%GM_src) .or. allocated(st%MEKE%Kh), .false., &
             more="nothing is allocated when MEKE is not used")
  call end_meke(fx, st)
end subroutine test_allocation

!> The parameters are read with their defaults, and are scaled to the internal units.
subroutine test_init_parameters(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(meke_state), target :: st ! The model state and control structures
  integer :: i, j

  call setup_meke(fx, st, "meke_defaults", [ character(len=80) :: 'MEKE_COLD_START = False' ])
  call check_real(error, st%CS%MEKE_damping, 0.0, more="default damping")
  call check_real(error, st%CS%MEKE_Cb, 25.0, more="default MEKE_CB")
  call check_real(error, st%CS%MEKE_Ct, 50.0, more="default MEKE_CT")
  call check_real(error, st%CS%MEKE_min_gamma, 1.0e-4, more="default MEKE_MIN_GAMMA2")
  call check_real(error, st%CS%MEKE_KhCoeff, 1.0, more="default MEKE_KHCOEFF")
  call check_real(error, st%CS%MEKE_GMcoeff, -1.0, more="GM source is off by default")
  call check(error, st%CS%MEKE_Kh < 0.0, more="no lateral diffusion by default")
  call check_near(error, st%CS%MEKE_Kh, -1.0 * fx%US%m_to_L**2 * fx%US%T_to_s, "the default diffusivity is scaled", &
                  1.0e-13)
  call check_near(error, st%CS%cdrag, cdrag_m * fx%US%L_to_m * fx%GV%m_to_H, &
                  "the drag coefficient defaults to CDRAG and has units of H L-1", 1.0e-13)
  call check(error, st%CS%visc_drag, .true., more="the bottom drag uses the viscosities by default")
  call check(error, st%CS%kh_flux_enabled, .false., more="no lateral fluxes by default")
  call check(error, st%CS%initialize, .true., more="MEKE is initialized to an equilibrium when not restarted")
  call check(error, st%in_dynamics, .true., more="MEKE is stepped with the dynamics by default")
  call check_real(error, st%MEKE%KhTh_fac, 0.0, more="default KhTh factor")
  call end_meke(fx, st)

  call setup_meke(fx, st, "meke_set", [ character(len=80) :: 'MEKE_DAMPING = 2.0e-6', 'MEKE_BGSRC = 3.0e-9', &
      'MEKE_KH = 20.0', 'MEKE_K4 = 3.0e9', 'MEKE_USCALE = 0.04', 'MEKE_FIXED_MIXING_LENGTH = 2.0e4', &
      'MEKE_KHTH_FAC = 0.7', 'MEKE_KHTR_FAC = 0.4', 'MEKE_BACKSCAT_RO_C = 2.0', 'MEKE_BACKSCAT_RO_POW = 3.0', &
      'MEKE_IN_DYNAMICS = False', 'MEKE_COLD_START = True', 'SQG_USE_MEKE = True', 'CDRAG = 0.005', &
      'MEKE_CDRAG = 0.01', 'MEKE_LSCALE_MAX_VAL = 3.0e6', 'MEKE_MIN_LSCALE = True' ])
  call check_near(error, st%CS%MEKE_damping, 2.0e-6 * fx%US%T_to_s, "damping has units of T-1", 1.0e-13)
  call check_near(error, st%CS%MEKE_BGsrc, 3.0e-9 * fx%US%m_to_L**2 * fx%US%T_to_s**3, &
                  "background source has units of L2 T-3", 1.0e-13)
  call check_near(error, st%CS%MEKE_Kh, 20.0 * fx%US%m_to_L**2 * fx%US%T_to_s, &
                  "diffusivity has units of L2 T-1", 1.0e-13)
  call check_near(error, st%CS%MEKE_K4, 3.0e9 * fx%US%m_to_L**4 * fx%US%T_to_s, &
                  "biharmonic diffusivity has units of L4 T-1", 1.0e-13)
  call check_near(error, st%CS%MEKE_Uscale, 0.04 * fx%US%m_s_to_L_T, "velocity scale", 1.0e-13)
  call check_near(error, st%CS%Lfixed, 2.0e4 * fx%US%m_to_L, "fixed mixing length", 1.0e-13)
  call check_near(error, st%CS%lscale_maxval, 3.0e6 * fx%US%m_to_L, "largest mixing length", 1.0e-13)
  call check_near(error, st%CS%cdrag, 0.01 * fx%US%L_to_m * fx%GV%m_to_H, &
                  "MEKE_CDRAG overrides CDRAG", 1.0e-13)
  call check_real(error, st%MEKE%KhTh_fac, 0.7, more="KhTh factor is stored in the MEKE type")
  call check_real(error, st%MEKE%KhTr_fac, 0.4, more="KhTr factor is stored in the MEKE type")
  call check_real(error, st%MEKE%backscatter_Ro_c, 2.0, more="Rossby number coefficient")
  call check_real(error, st%MEKE%backscatter_Ro_pow, 3.0, more="Rossby number power")
  call check(error, st%in_dynamics, .false., more="MEKE_IN_DYNAMICS = False")
  call check(error, st%CS%kh_flux_enabled, .true., more="a non-negative MEKE_KH turns on lateral fluxes")
  call check(error, st%CS%initialize, .false., more="a cold start does not solve for an equilibrium")
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_near(error, st%MEKE%Le(i,j), dx_m * fx%US%m_to_L, &
                    "the length scale starts as the grid spacing, "//to_string(i)//","//to_string(j), 1.0e-13)
  enddo ; enddo
  call end_meke(fx, st)

  call setup_meke(fx, st, "meke_advflag", [ character(len=80) :: 'MEKE_ADVECTION_FACTOR = 1.0' ])
  call check(error, st%CS%kh_flux_enabled, .true., more="advection turns on lateral fluxes")
  call end_meke(fx, st)
  call setup_meke(fx, st, "meke_facflag", [ character(len=80) :: 'MEKE_KHMEKE_FAC = 0.5' ])
  call check(error, st%CS%kh_flux_enabled, .true., more="a diffusivity factor turns on lateral fluxes")
  call end_meke(fx, st)

  call setup_meke(fx, st, "meke_restart_flag", [ character(len=80) :: 'SQG_USE_MEKE = True' ], restarted=.true.)
  call check(error, st%CS%initialize, .false., more="MEKE read from a restart file is not re-initialized")
  call end_meke(fx, st)
end subroutine test_init_parameters

!> With no source, MEKE stays zero and so do the diffusivity and the viscosities that follow from it.
subroutine test_zero_state(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(meke_state), target :: st ! The model state and control structures
  integer :: n

  call setup_meke(fx, st, "meke_zero", [ character(len=80) :: nodamp_lines, 'MEKE_GMCOEFF = 0.5', &
      'MEKE_FRCOEFF = 0.2', 'MEKE_BHFRCOEFF = 0.3', 'MEKE_GMECOEFF = 0.1', 'MEKE_VISCOSITY_COEFF_KU = 0.3', &
      'MEKE_VISCOSITY_COEFF_AU = 0.2', 'LAPLACIAN = True', 'BIHARMONIC = True' ])
  do n=1,3 ; call do_step(fx, st, 1.0e4) ; enddo
  call check_real(error, maxval(abs(st%MEKE%MEKE)), 0.0, thr=0.0, more="MEKE stays zero with no sources")
  call check_real(error, maxval(abs(st%MEKE%Kh)), 0.0, thr=0.0, more="the diffusivity is zero with no MEKE")
  call check_real(error, maxval(abs(st%MEKE%Ku)), 0.0, thr=0.0, more="the viscosity is zero with no MEKE")
  call check_real(error, maxval(abs(st%MEKE%Au)), 0.0, thr=0.0, more="the biharmonic viscosity is zero with no MEKE")
  call end_meke(fx, st)
end subroutine test_zero_state

!> A uniform background source S with no damping increases MEKE by S dt in each step, or by a times that when the
!! time evolution is accelerated by a factor a.
subroutine test_background_source(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(meke_state), target :: st ! The model state and control structures
  real :: S, dt, E0 ! The source [m2 s-3], the time step [s] and the initial energy [m2 s-2]
  real, allocatable :: E(:,:), Er(:,:), Eexp(:,:) ! The energy and its expected value [m2 s-2]
  integer :: n

  S = 1.0e-9 ; dt = 1.0e4 ; E0 = 0.01
  call setup_meke(fx, st, "meke_bgsrc", [ character(len=80) :: nodamp_lines, 'MEKE_BGSRC = '//rs(S) ])
  allocate(E(nx(fx),ny(fx)), source=E0) ; allocate(Eexp, mold=E) ; call set_E(fx, st, E)
  do n=1,3
    call do_step(fx, st, dt)
    Er = get_E(fx, st) ; Eexp = E0 + real(n)*S*dt
    call check_field(error, Er, Eexp, "background source after step "//to_string(n), 1.0e-13)
  enddo
  call end_meke(fx, st)

  call setup_meke(fx, st, "meke_dtscale", [ character(len=80) :: nodamp_lines, 'MEKE_BGSRC = '//rs(S), &
                                           'MEKE_DTSCALE = 2.5' ])
  E = E0 ; call set_E(fx, st, E)
  call do_step(fx, st, dt)
  Er = get_E(fx, st) ; Eexp = E0 + 2.5*S*dt
  call check_field(error, Er, Eexp, "the time step is accelerated by MEKE_DTSCALE", 1.0e-13)
  call end_meke(fx, st)
end subroutine test_background_source

!> Linear damping at a rate lambda is implicit, E -> (E + S dt) / (1 + lambda dt), and only acts on positive
!! energy.  MEKE_POSITIVE sets negative energy to zero.
subroutine test_linear_damping(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(meke_state), target :: st ! The model state and control structures
  real :: lam, S, dt ! The damping rate [s-1], the source [m2 s-3] and the time step [s]
  real, allocatable :: E(:,:), Er(:,:), E0(:,:), Eexp(:,:) ! The energy, the result, its initial value and its
                          ! expected value [m2 s-2]
  integer :: i, j, n

  lam = 2.0e-6 ; S = 1.0e-7 ; dt = 1.0e5
  call setup_meke(fx, st, "meke_damp", [ character(len=80) :: nodamp_lines, 'MEKE_DAMPING = '//rs(lam), &
                                       'MEKE_BGSRC = '//rs(S) ])
  allocate(E0(nx(fx),ny(fx)))
  do j=1,ny(fx) ; do i=1,nx(fx) ; E0(i,j) = 0.5*pat(i,j) ; enddo ; enddo
  call set_E(fx, st, E0)
  Eexp = E0
  do n=1,2
    call do_step(fx, st, dt)
    Eexp = (Eexp + S*dt) / (1.0 + lam*dt)
    Er = get_E(fx, st)
    call check_field(error, Er, Eexp, "implicit damping with a source, step "//to_string(n), 1.0e-13)
  enddo
  call end_meke(fx, st)

  call setup_meke(fx, st, "meke_damp_neg", [ character(len=80) :: nodamp_lines, 'MEKE_DAMPING = '//rs(lam) ])
  E0(:,:) = -0.1 ; E0(2,2) = 0.3
  call set_E(fx, st, E0)
  call do_step(fx, st, dt)
  Er = get_E(fx, st) ; Eexp = -0.1 ; Eexp(2,2) = 0.3 / (1.0 + lam*dt)
  call check_field(error, Er, Eexp, "negative energy is not damped, positive energy is", 1.0e-13)
  call end_meke(fx, st)

  call setup_meke(fx, st, "meke_positive", [ character(len=80) :: nodamp_lines, 'MEKE_POSITIVE = True' ])
  call set_E(fx, st, E0)
  call do_step(fx, st, dt)
  Er = get_E(fx, st) ; Eexp = 0.0 ; Eexp(2,2) = 0.3
  call check_field(error, Er, Eexp, "MEKE_POSITIVE removes negative energy", 1.0e-13)
  call end_meke(fx, st)
end subroutine test_linear_damping

!> Bottom drag damps MEKE at the rate gamma_b^2 Cd sqrt(2 gamma_b^2 E + Ub^2) / H, after the source has been added.
!! The ratio of bottom to column energy, gamma_b^2, is MEKE_CD_SCALE^2, bounded below by MEKE_MIN_GAMMA2, plus
!! (1 + Cb Ld / Lf)^(-4/5) when MEKE_CB is positive, where Lf = H / Cd and Ld is the deformation radius.
subroutine test_quadratic_drag(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(meke_state), target :: st ! The model state and control structures
  real :: S, dt, E0, Ub, Cd, lam, g2, Esrc, drag ! Source [m2 s-3], time step [s], energy [m2 s-2], background
                          ! velocity [m s-1], drag coefficient [nondim], damping [s-1], gamma_b^2 [nondim],
                          ! energy with the source [m2 s-2] and the drag rate [s-1]
  real, allocatable :: E(:,:), Er(:,:), Eexp(:,:) ! The energy and its expected value [m2 s-2]

  S = 2.0e-8 ; dt = 2.0e5 ; E0 = 0.02 ; Ub = 0.05 ; Cd = 0.004 ; lam = 1.0e-7
  call setup_meke(fx, st, "meke_drag", [ character(len=80) :: 'MEKE_COLD_START = True', 'MEKE_CB = 0.0', &
      'MEKE_VISC_DRAG = False', 'MEKE_CD_SCALE = 0.6', 'MEKE_USCALE = '//rs(Ub), 'CDRAG = '//rs(Cd), &
      'MEKE_DAMPING = '//rs(lam), 'MEKE_BGSRC = '//rs(S) ])
  allocate(E(nx(fx),ny(fx)), source=E0) ; allocate(Eexp, mold=E)
  call set_E(fx, st, E)
  call do_step(fx, st, dt)
  g2 = 0.6**2 ; Esrc = E0 + S*dt ; drag = Cd * sqrt(2.0*g2*Esrc + Ub**2) / htot_m
  Eexp = Esrc / (1.0 + dt*(lam + drag*g2))
  Er = get_E(fx, st)
  call check_field(error, Er, Eexp, "quadratic drag with the scale of bottom to column velocity", 1.0e-12)
  call end_meke(fx, st)

  call setup_meke(fx, st, "meke_drag_min", [ character(len=80) :: 'MEKE_COLD_START = True', 'MEKE_CB = 0.0', &
      'MEKE_VISC_DRAG = False', 'MEKE_CD_SCALE = 0.001', 'MEKE_USCALE = '//rs(Ub), 'CDRAG = '//rs(Cd), &
      'MEKE_BGSRC = '//rs(S) ])
  call set_E(fx, st, E)
  call do_step(fx, st, dt)
  g2 = 1.0e-4 ; drag = Cd * sqrt(2.0*g2*Esrc + Ub**2) / htot_m
  Eexp = Esrc / (1.0 + dt*drag*g2)
  Er = get_E(fx, st)
  call check_field(error, Er, Eexp, "gamma_b^2 is bounded below by MEKE_MIN_GAMMA2", 1.0e-12)
  call end_meke(fx, st)

  ! The projection onto the bottom depends on the deformation radius and the frictional arrest scale.
  call setup_meke(fx, st, "meke_drag_cb", [ character(len=80) :: 'MEKE_COLD_START = True', 'MEKE_CB = 25.0', &
      'MEKE_VISC_DRAG = False', 'MEKE_CD_SCALE = 0.1', 'CDRAG = '//rs(Cd), 'MEKE_BGSRC = '//rs(S) ])
  call set_E(fx, st, E)
  st%MEKE%Rd_dx_h(:,:) = 2.0
  call do_step(fx, st, dt)
  g2 = 0.1**2 + 1.0 / (1.0 + 25.0 * (2.0*dx_m) / (htot_m/Cd))**0.8
  drag = Cd * sqrt(2.0*g2*Esrc) / htot_m
  Eexp = Esrc / (1.0 + dt*drag*g2)
  Er = get_E(fx, st)
  call check_field(error, Er, Eexp, "gamma_b^2 includes the projection that depends on Ld / Lf", 1.0e-12)
  call end_meke(fx, st)
end subroutine test_quadratic_drag

!> The drag from the bottom boundary layer of the resolved flow adds Kv / h_bbl, averaged to cell centers from the
!! open faces, in quadrature to the drag from MEKE.
subroutine test_viscous_drag(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(meke_state), target :: st ! The model state and control structures
  real :: S, dt, Cd, wbbl, Esrc, drag, nopen ! Source [m2 s-3], time step [s], drag coefficient [nondim], piston
                          ! velocity [m s-1], energy with the source [m2 s-2], drag rate [s-1], open faces [nondim]
  real, allocatable :: E(:,:), Er(:,:), Eexp(:,:) ! The energy and its expected value [m2 s-2]
  integer :: i, j, ig, jg

  S = 1.0e-8 ; dt = 1.0e5 ; Cd = 0.003 ; wbbl = 2.0e-4
  call setup_meke(fx, st, "meke_visc_drag", [ character(len=80) :: 'MEKE_COLD_START = True', 'MEKE_CB = 0.0', &
      'MEKE_CD_SCALE = 1.0', 'MEKE_BGSRC = '//rs(S) ])
  st%visc%bbl_thick_u(:,:) = 10.0 * fx%US%m_to_Z ; st%visc%bbl_thick_v(:,:) = 10.0 * fx%US%m_to_Z
  ! The viscosity is wbbl times the thickness of the boundary layer.
  st%visc%Kv_bbl_u(:,:) = wbbl * 10.0 * fx%GV%m_to_H * fx%US%m_to_Z * fx%US%T_to_s
  st%visc%Kv_bbl_v(:,:) = wbbl * 10.0 * fx%GV%m_to_H * fx%US%m_to_Z * fx%US%T_to_s
  allocate(E(nx(fx),ny(fx)), source=0.0) ; allocate(Eexp(nx(fx),ny(fx)))
  call set_E(fx, st, E)
  call do_step(fx, st, dt)
  Esrc = S*dt
  do j=1,ny(fx) ; do i=1,nx(fx)
    ig = fx%G%isc + i - 1 ; jg = fx%G%jsc + j - 1
    nopen = 0.0
    if (fx%G%mask2dCu(ig-1,jg) > 0.0) nopen = nopen + 1.0
    if (fx%G%mask2dCu(ig,jg) > 0.0) nopen = nopen + 1.0
    if (fx%G%mask2dCv(ig,jg-1) > 0.0) nopen = nopen + 1.0
    if (fx%G%mask2dCv(ig,jg) > 0.0) nopen = nopen + 1.0
    drag = sqrt((0.25*nopen*wbbl)**2 + Cd**2 * (2.0*Esrc)) / htot_m
    Eexp(i,j) = Esrc / (1.0 + dt*drag)
  enddo ; enddo
  Er = get_E(fx, st)
  call check_field(error, Er, Eexp, "drag from the bottom boundary layer and MEKE, with closed faces at the walls", &
                   1.0e-12)
  call check(error, maxval(Eexp(:,2:ny(fx)-1)) < minval(Eexp(:,1)), more="the walls reduce the drag")
  call end_meke(fx, st)
end subroutine test_viscous_drag

!> The sources from the thickness diffusion (GM), the lateral friction (Laplacian and biharmonic) and GME are
!! efficiencies times the energy rates divided by the column mass.  The GM and GME terms enter with a minus sign,
!! as the model stores the conversion of potential energy (GM) and of MEKE (GME) as negative sources.
subroutine test_sources(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(meke_state), target :: st ! The model state and control structures
  real :: dt, gm, fr, bh, gme, S, M ! The time step [s], efficiencies [nondim], background source [m2 s-3] and mass
                          ! [kg m-2]
  real :: w_to_int ! The conversion of W m-2 to the internal units [R Z L2 T-3 W-1 m2 ~> 1]
  real, allocatable :: E(:,:), Er(:,:), Eexp(:,:), GMs(:,:), MS(:,:), BHs(:,:), GMEs(:,:) ! The energy [m2 s-2] and the
                          ! rates of the sources and sink, in W m-2
  integer :: i, j

  dt = 1.0e4 ; gm = 0.5 ; fr = 0.2 ; bh = 0.3 ; gme = 0.1 ; S = 1.0e-9
  call setup_meke(fx, st, "meke_sources", [ character(len=80) :: nodamp_lines, 'MEKE_GMCOEFF = '//rs(gm), &
      'MEKE_FRCOEFF = '//rs(fr), 'MEKE_BHFRCOEFF = '//rs(bh), 'MEKE_GMECOEFF = '//rs(gme), 'MEKE_BGSRC = '//rs(S) ])
  w_to_int = fx%US%W_m2_to_RZ3_T3 * fx%US%Z_to_L**2
  M = mass_kg(fx)
  allocate(GMs(nx(fx),ny(fx)), MS(nx(fx),ny(fx)), BHs(nx(fx),ny(fx)), &
           GMEs(nx(fx),ny(fx)))
  do j=1,ny(fx) ; do i=1,nx(fx)
    GMs(i,j) = -2.0e-3*pat(i,j) ; MS(i,j) = 1.0e-3*pat(j,i)
    BHs(i,j) = 4.0e-4*pat(i+j,j) ; GMEs(i,j) = 5.0e-4*pat(i,i+j)
  enddo ; enddo
  call ensure_bh(fx, st)
  st%MEKE%GM_src(:,:) = 0.0 ; st%MEKE%mom_src(:,:) = 0.0 ; st%MEKE%mom_src_bh(:,:) = 0.0 ; st%MEKE%GME_snk(:,:) = 0.0
  st%MEKE%GM_src(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec) = GMs * w_to_int
  st%MEKE%mom_src(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec) = MS * w_to_int
  st%MEKE%mom_src_bh(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec) = BHs * w_to_int
  st%MEKE%GME_snk(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec) = GMEs * w_to_int
  call do_step(fx, st, dt)
  ! The friction source is fr times the Laplacian part plus bh times the biharmonic part of the dissipation,
  ! and mom_src is the total, so the biharmonic part is counted with the weight (bh - fr).
  Eexp = dt * (S - fr*MS/M - (bh - fr)*BHs/M - gme*GMEs/M - gm*GMs/M)
  Er = get_E(fx, st)
  call check_field(error, Er, Eexp, "the sources add to the energy", 1.0e-12)
  call end_meke(fx, st)

  ! With only a biharmonic friction source, bh multiplies it without the Laplacian part.
  call setup_meke(fx, st, "meke_sources_bh", [ character(len=80) :: nodamp_lines, 'MEKE_BHFRCOEFF = '//rs(bh) ])
  call ensure_bh(fx, st)
  st%MEKE%mom_src_bh(:,:) = 0.0
  st%MEKE%mom_src_bh(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec) = BHs * w_to_int
  call do_step(fx, st, dt)
  Eexp = dt * (-bh*BHs/M)
  Er = get_E(fx, st)
  call check_field(error, Er, Eexp, "a biharmonic friction source alone", 1.0e-12)
  call end_meke(fx, st)

  ! The alternative form divides the GM source by the depth, with a lower bound on the depth.
  call setup_meke(fx, st, "meke_sources_alt", [ character(len=80) :: nodamp_lines, 'MEKE_GMCOEFF = '//rs(gm), &
      'MEKE_GM_SRC_ALT = True', 'MEKE_MIN_DEPTH_TOT = 2000.0' ])
  st%MEKE%GM_src(:,:) = 0.0
  st%MEKE%GM_src(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec) = GMs * w_to_int
  call do_step(fx, st, dt)
  Eexp = dt * (-gm*GMs / (M * 2000.0/htot_m))
  Er = get_E(fx, st)
  call check_field(error, Er, Eexp, "the GM source is spread over at least MEKE_MIN_DEPTH_TOT", 1.0e-12)
  call end_meke(fx, st)

  call setup_meke(fx, st, "meke_sources_alt2", [ character(len=80) :: nodamp_lines, 'MEKE_GMCOEFF = '//rs(gm), &
      'MEKE_GM_SRC_ALT = True', 'MEKE_MIN_DEPTH_TOT = 500.0' ])
  st%MEKE%GM_src(:,:) = 0.0
  st%MEKE%GM_src(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec) = GMs * w_to_int
  call do_step(fx, st, dt)
  Eexp = dt * (-gm*GMs / M)
  Er = get_E(fx, st)
  call check_field(error, Er, Eexp, "the GM source is spread over the water column when it is deep enough", 1.0e-12)
  call end_meke(fx, st)
end subroutine test_sources

!> Lateral diffusion with a diffusivity K moves the fraction r = K dt / dx^2 of the energy of a point to each of its
!! four neighbors in one step, and the integral of the energy is conserved.  The diffusivity is limited for
!! stability to dx^2 / (8 dt), which gives r = 1/8.  The diffusivity of the energy can include a multiple of the
!! diffusivity that is derived from MEKE, or of the thickness diffusivity.
subroutine test_diffusion(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(meke_state), target :: st ! The model state and control structures
  real :: K, dt, r, tot0 ! The diffusivity [m2 s-1], the time step [s], the diffusion number [nondim] and the integral
  real, allocatable :: E(:,:), Er(:,:), Eexp(:,:) ! The energy and its expected value [m2 s-2]
  integer :: a, b, n

  dt = 1.0e5 ; K = 2.0e3 ; r = dt*K/dx_m**2
  a = 3 ; b = 4
  call setup_meke(fx, st, "meke_diff", [ character(len=80) :: nodamp_lines, 'MEKE_KH = '//rs(K) ])
  allocate(E(nx(fx),ny(fx)), source=0.0) ; E(a,b) = 1.0 ; allocate(Eexp, mold=E)
  call set_E(fx, st, E)
  call do_step(fx, st, dt)
  Eexp = 0.0 ; Eexp(a,b) = 1.0 - 4.0*r ; Eexp(a+1,b) = r ; Eexp(a-1,b) = r ; Eexp(a,b+1) = r ; Eexp(a,b-1) = r
  Er = get_E(fx, st)
  call check_field(error, Er, Eexp, "a point spreads to its four neighbors", 1.0e-12)
  call end_meke(fx, st)

  ! The diffusivity is limited to dx^2 / (8 dt).
  call setup_meke(fx, st, "meke_diff_lim", [ character(len=80) :: nodamp_lines, 'MEKE_KH = 1.0e9' ])
  E(:,:) = 0.0 ; E(a,b) = 1.0
  call set_E(fx, st, E)
  call do_step(fx, st, dt)
  Eexp = 0.0 ; Eexp(a,b) = 0.5 ; Eexp(a+1,b) = 0.125 ; Eexp(a-1,b) = 0.125 ; Eexp(a,b+1) = 0.125 ; Eexp(a,b-1) = 0.125
  Er = get_E(fx, st)
  call check_field(error, Er, Eexp, "a large diffusivity is limited for stability", 1.0e-12)
  call end_meke(fx, st)

  ! The integral over the domain is conserved, with the walls to the north and south, including at the edges
  ! of the domain and across the periodic boundary.
  call setup_meke(fx, st, "meke_diff_cons", [ character(len=80) :: nodamp_lines, 'MEKE_KH = 1.0e3' ])
  do b=1,ny(fx) ; do a=1,nx(fx) ; E(a,b) = pat(a,b)**3 ; enddo ; enddo
  call set_E(fx, st, E)
  tot0 = sum(E)
  do n=1,5 ; call do_step(fx, st, dt) ; enddo
  Eexp = get_E(fx, st)
  call check_near(error, sum(Eexp), tot0, "the integral of the energy is conserved", 1.0e-13)
  call check(error, maxval(Eexp) < maxval(E) .and. minval(Eexp) > minval(E), &
             more="diffusion reduces the extremes of the energy")
  call end_meke(fx, st)

  ! A multiple of the diffusivity that is derived from MEKE is added to the diffusivity.
  call setup_meke(fx, st, "meke_diff_fac", [ character(len=80) :: nodamp_lines, 'MEKE_KHMEKE_FAC = 0.5' ])
  E(:,:) = 0.0 ; E(3,4) = 1.0
  call set_E(fx, st, E)
  st%MEKE%Kh(:,:) = 2.0*K * fx%US%m_to_L**2 * fx%US%T_to_s
  call do_step(fx, st, dt)
  Eexp = 0.0 ; Eexp(3,4) = 1.0 - 4.0*r ; Eexp(4,4) = r ; Eexp(2,4) = r ; Eexp(3,5) = r ; Eexp(3,3) = r
  Er = get_E(fx, st)
  call check_field(error, Er, Eexp, "half of the MEKE diffusivity diffuses the energy", 1.0e-12)
  call end_meke(fx, st)

  call setup_meke(fx, st, "meke_diff_fac2", [ character(len=80) :: nodamp_lines, 'MEKE_KHMEKE_FAC = 0.5', &
                                             'MEKE_KH = '//rs(K) ])
  call set_E(fx, st, E)
  st%MEKE%Kh(:,:) = 2.0*K * fx%US%m_to_L**2 * fx%US%T_to_s
  call do_step(fx, st, dt)
  Eexp = 0.0 ; Eexp(3,4) = 1.0 - 8.0*r ; Eexp(4,4) = 2.0*r ; Eexp(2,4) = 2.0*r ; Eexp(3,5) = 2.0*r ; Eexp(3,3) = 2.0*r
  Er = get_E(fx, st)
  call check_field(error, Er, Eexp, "the background and MEKE diffusivities add", 1.0e-12)
  call end_meke(fx, st)

  ! The thickness diffusivity, when it is provided, is used in place of the MEKE diffusivity.
  call setup_meke(fx, st, "meke_diff_khdiff", [ character(len=80) :: nodamp_lines, 'MEKE_KHMEKE_FAC = 0.5', &
                                               'USE_KH_IN_MEKE = True' ])
  call set_E(fx, st, E)
  st%MEKE%Kh(:,:) = 2.0*K * fx%US%m_to_L**2 * fx%US%T_to_s
  st%MEKE%Kh_diff(:,:) = 6.0*K * fx%US%m_to_L**2 * fx%US%T_to_s
  call do_step(fx, st, dt)
  Eexp = 0.0 ; Eexp(3,4) = 1.0 - 12.0*r ; Eexp(4,4) = 3.0*r ; Eexp(2,4) = 3.0*r ; Eexp(3,5) = 3.0*r ; Eexp(3,3) = 3.0*r
  Er = get_E(fx, st)
  call check_field(error, Er, Eexp, "the thickness diffusivity diffuses the energy when it is provided", 1.0e-12)
  call end_meke(fx, st)
end subroutine test_diffusion

!> With diffusion, the damping is applied in two half steps, before and after the diffusion, so that for a linear
!! damping rate lambda a point of unit energy has f^2 (1 - 4 r) at the point and f^2 r at its neighbors, where
!! f = 1 / (1 + lambda dt / 2).
subroutine test_strang(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(meke_state), target :: st ! The model state and control structures
  real :: K, dt, r, lam, f ! The diffusivity [m2 s-1], time step [s], diffusion number [nondim], the damping [s-1]
                           ! and the damping of a half step [nondim]
  real, allocatable :: E(:,:), Er(:,:), Eexp(:,:) ! The energy and its expected value [m2 s-2]

  dt = 1.0e5 ; K = 2.0e3 ; r = dt*K/dx_m**2 ; lam = 4.0e-6 ; f = 1.0 / (1.0 + 0.5*lam*dt)
  call setup_meke(fx, st, "meke_strang", [ character(len=80) :: nodamp_lines, 'MEKE_KH = '//rs(K), &
                                         'MEKE_DAMPING = '//rs(lam) ])
  allocate(E(nx(fx),ny(fx)), source=0.0) ; E(3,4) = 1.0 ; allocate(Eexp, mold=E)
  call set_E(fx, st, E)
  call do_step(fx, st, dt)
  Eexp = 0.0 ; Eexp(3,4) = f*f*(1.0 - 4.0*r) ; Eexp(4,4) = f*f*r ; Eexp(2,4) = f*f*r ; Eexp(3,5) = f*f*r
  Eexp(3,3) = f*f*r
  Er = get_E(fx, st)
  call check_field(error, Er, Eexp, "damping in two half steps around the diffusion", 1.0e-12)
  call end_meke(fx, st)
end subroutine test_strang

!> Biharmonic diffusion of a point of unit energy with the diffusivity K4 changes the energy by -r4 times the
!! discrete biharmonic operator, which has the weights 20 at the point, -8 at the four neighbors, 2 at the
!! diagonal neighbors and -1 at the points two away along the axes, where r4 = K4 dt / dx^4.  The diffusivity is
!! limited to 0.3 dx^4 / (64 dt).
subroutine test_biharmonic(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(meke_state), target :: st ! The model state and control structures
  real :: K4, dt, r4, K, r ! The biharmonic diffusivity [m4 s-1], time step [s], and diffusion number [nondim], and
                           ! the diffusivity [m2 s-1] and diffusion number [nondim] of the Laplacian
  real, allocatable :: E(:,:), Er(:,:), Eexp(:,:) ! The energy and its expected value [m2 s-2]
  integer :: a, b, n

  dt = 2.0e3 ; K4 = 2.0e14 ; r4 = dt*K4/dx_m**4 ; a = 4 ; b = 4
  call setup_meke(fx, st, "meke_bih", [ character(len=80) :: nodamp_lines, 'MEKE_K4 = '//rs(K4) ])
  allocate(E(nx(fx),ny(fx)), source=0.0) ; E(a,b) = 1.0 ; allocate(Eexp, mold=E)
  call set_E(fx, st, E)
  call do_step(fx, st, dt)
  call biharmonic_delta(Eexp, r4, a, b, 0.0)
  Er = get_E(fx, st)
  call check_field(error, Er, Eexp, "biharmonic diffusion of a point", 1.0e-12)
  call end_meke(fx, st)

  call setup_meke(fx, st, "meke_bih_lim", [ character(len=80) :: nodamp_lines, 'MEKE_K4 = 1.0e17' ])
  call set_E(fx, st, E)
  call do_step(fx, st, dt)
  call biharmonic_delta(Eexp, 0.3/64.0, a, b, 0.0)
  Er = get_E(fx, st)
  call check_field(error, Er, Eexp, "the biharmonic diffusivity is limited for stability", 1.0e-12)
  call end_meke(fx, st)

  ! The Laplacian and biharmonic changes are both calculated from the energy that follows the first damping, and add.
  K = 2.0e3 ; r = dt*K/dx_m**2
  call setup_meke(fx, st, "meke_bih_kh", [ character(len=80) :: nodamp_lines, 'MEKE_K4 = '//rs(K4), &
                                          'MEKE_KH = '//rs(K) ])
  call set_E(fx, st, E)
  call do_step(fx, st, dt)
  call biharmonic_delta(Eexp, r4, a, b, r)
  Er = get_E(fx, st)
  call check_field(error, Er, Eexp, "Laplacian and biharmonic diffusion add", 1.0e-12)
  call end_meke(fx, st)

  ! The integral is conserved, and a checkerboard is damped.
  call setup_meke(fx, st, "meke_bih_cons", [ character(len=80) :: nodamp_lines, 'MEKE_K4 = '//rs(K4) ])
  do b=1,ny(fx) ; do a=1,nx(fx) ; E(a,b) = pat(a,b)**2 ; enddo ; enddo
  call set_E(fx, st, E)
  do n=1,4 ; call do_step(fx, st, dt) ; enddo
  Eexp = get_E(fx, st)
  call check_near(error, sum(Eexp), sum(E), "the integral of the energy is conserved by biharmonic diffusion", &
                  1.0e-13)
  call end_meke(fx, st)
end subroutine test_biharmonic

!> The expected energy after the diffusion of a unit point at (a,b), by a Laplacian with the diffusion number r and a
!! biharmonic operator with the number r4
subroutine biharmonic_delta(Eexp, r4, a, b, r)
  real,    intent(inout) :: Eexp(:,:) !< The expected energy [m2 s-2]
  real,    intent(in) :: r4 !< The biharmonic diffusion number K4 dt / dx^4 [nondim]
  integer, intent(in) :: a  !< The i-index of the point
  integer, intent(in) :: b  !< The j-index of the point
  real,    intent(in) :: r  !< The diffusion number of a Laplacian that is also applied [nondim]

  Eexp(:,:) = 0.0
  Eexp(a,b) = 1.0 - 20.0*r4 - 4.0*r
  Eexp(a+1,b) = 8.0*r4 + r ; Eexp(a-1,b) = 8.0*r4 + r ; Eexp(a,b+1) = 8.0*r4 + r ; Eexp(a,b-1) = 8.0*r4 + r
  Eexp(a+1,b+1) = -2.0*r4 ; Eexp(a+1,b-1) = -2.0*r4 ; Eexp(a-1,b+1) = -2.0*r4 ; Eexp(a-1,b-1) = -2.0*r4
  Eexp(a+2,b) = -r4 ; Eexp(a-2,b) = -r4 ; Eexp(a,b+2) = -r4 ; Eexp(a,b-2) = -r4
end subroutine biharmonic_delta

!> Advection by the depth-integrated flow with the factor a moves the fraction a c of the energy of a point
!! downstream in one step, where c is the Courant number of the transport, by upwind differences.  The energy that
!! crosses the periodic boundary arrives on the other side.  With the bug that only the transport of the deepest layer
!! is used, the Courant number is that of the deepest layer.
subroutine test_advection(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(meke_state), target :: st ! The model state and control structures
  real :: dt, c, tot0 ! The time step [s], the Courant number [nondim] and the integral of the energy [m2 s-2]
  real, allocatable :: E(:,:), Er(:,:), Eexp(:,:) ! The energy and its expected value [m2 s-2]
  integer :: a, b, k, n

  dt = 1.0e4 ; c = 0.25
  call setup_meke(fx, st, "meke_adv", [ character(len=80) :: nodamp_lines, 'MEKE_ADVECTION_FACTOR = 1.0' ])
  allocate(E(nx(fx),ny(fx)), source=0.0) ; E(3,4) = 1.0 ; allocate(Eexp, mold=E)
  call set_E(fx, st, E)
  call set_transport(fx, st, c, 0.0)
  call do_step(fx, st, dt)
  Eexp = 0.0 ; Eexp(3,4) = 1.0 - c ; Eexp(4,4) = c
  Er = get_E(fx, st)
  call check_field(error, Er, Eexp, "eastward advection", 1.0e-12)

  E(:,:) = 0.0 ; E(3,4) = 1.0 ; call set_E(fx, st, E)
  call set_transport(fx, st, -c, 0.0)
  call do_step(fx, st, dt)
  Eexp = 0.0 ; Eexp(3,4) = 1.0 - c ; Eexp(2,4) = c
  Er = get_E(fx, st)
  call check_field(error, Er, Eexp, "westward advection", 1.0e-12)

  E(:,:) = 0.0 ; E(3,4) = 1.0 ; call set_E(fx, st, E)
  call set_transport(fx, st, 0.0, c)
  call do_step(fx, st, dt)
  Eexp = 0.0 ; Eexp(3,4) = 1.0 - c ; Eexp(3,5) = c
  Er = get_E(fx, st)
  call check_field(error, Er, Eexp, "northward advection", 1.0e-12)

  E(:,:) = 0.0 ; E(3,4) = 1.0 ; call set_E(fx, st, E)
  call set_transport(fx, st, 0.0, -c)
  call do_step(fx, st, dt)
  Eexp = 0.0 ; Eexp(3,4) = 1.0 - c ; Eexp(3,3) = c
  Er = get_E(fx, st)
  call check_field(error, Er, Eexp, "southward advection", 1.0e-12)

  ! The energy crosses the periodic boundary.
  a = nx(fx)
  E(:,:) = 0.0 ; E(a,4) = 1.0 ; call set_E(fx, st, E)
  call set_transport(fx, st, c, 0.0)
  call do_step(fx, st, dt)
  Eexp = 0.0 ; Eexp(a,4) = 1.0 - c ; Eexp(1,4) = c
  Er = get_E(fx, st)
  call check_field(error, Er, Eexp, "advection across the periodic boundary", 1.0e-12)
  call end_meke(fx, st)

  ! The advection factor scales the transport.
  call setup_meke(fx, st, "meke_adv_fac", [ character(len=80) :: nodamp_lines, 'MEKE_ADVECTION_FACTOR = 0.4' ])
  E(:,:) = 0.0 ; E(3,4) = 1.0 ; call set_E(fx, st, E)
  call set_transport(fx, st, c, c)
  call do_step(fx, st, dt)
  Eexp = 0.0 ; Eexp(3,4) = 1.0 - 0.8*c ; Eexp(4,4) = 0.4*c ; Eexp(3,5) = 0.4*c
  Er = get_E(fx, st)
  call check_field(error, Er, Eexp, "the advection factor scales the transport", 1.0e-12)
  call end_meke(fx, st)

  ! The integral of the energy is conserved by a flow that has no transport through the walls.
  call setup_meke(fx, st, "meke_adv_cons", [ character(len=80) :: nodamp_lines, 'MEKE_ADVECTION_FACTOR = 1.0' ])
  do b=1,ny(fx) ; do a=1,nx(fx) ; E(a,b) = pat(a,b)**2 ; enddo ; enddo
  call set_E(fx, st, E) ; tot0 = sum(E)
  call set_transport(fx, st, 0.2, -0.1)
  do n=1,5 ; call do_step(fx, st, dt) ; enddo
  Eexp = get_E(fx, st)
  call check_near(error, sum(Eexp), tot0, "advection conserves the integral of the energy", 1.0e-13)
  call end_meke(fx, st)

  ! The transport is the sum over the layers, unless the bug of using only the deepest layer is recovered.
  call setup_meke(fx, st, "meke_adv_sum", [ character(len=80) :: nodamp_lines, 'MEKE_ADVECTION_FACTOR = 1.0' ])
  E(:,:) = 0.0 ; E(3,4) = 1.0 ; call set_E(fx, st, E)
  do k=1,fx%GV%ke
    st%hu(:,:,k) = 0.05*real(k) * st%h(fx%G%isd,fx%G%jsd,k) * fx%G%areaT(fx%G%isc,fx%G%jsc)
  enddo
  call do_step(fx, st, dt)
  c = 0.05 * sum([(real(k), k=1,fx%GV%ke)]) / real(fx%GV%ke)
  Eexp = 0.0 ; Eexp(3,4) = 1.0 - c ; Eexp(4,4) = c
  Er = get_E(fx, st)
  call check_field(error, Er, Eexp, "the transport is summed over the layers", 1.0e-12)
  call end_meke(fx, st)

  call setup_meke(fx, st, "meke_adv_bug", [ character(len=80) :: nodamp_lines, 'MEKE_ADVECTION_FACTOR = 1.0', &
                                           'MEKE_ADVECTION_BUG = True' ])
  E(:,:) = 0.0 ; E(3,4) = 1.0 ; call set_E(fx, st, E)
  do k=1,fx%GV%ke
    st%hu(:,:,k) = 0.05*real(k) * st%h(fx%G%isd,fx%G%jsd,k) * fx%G%areaT(fx%G%isc,fx%G%jsc)
    st%hv(:,:,k) = 0.0
  enddo
  call do_step(fx, st, dt)
  c = 0.05 * real(fx%GV%ke) * (st%h(fx%G%isd,fx%G%jsd,fx%GV%ke) / sum(st%h(fx%G%isd,fx%G%jsd,:)))
  Eexp = 0.0 ; Eexp(3,4) = 1.0 - c ; Eexp(4,4) = c
  Er = get_E(fx, st)
  call check_field(error, Er, Eexp, "the bug uses only the transport of the deepest layer", 1.0e-12)
  call end_meke(fx, st)
end subroutine test_advection

!> Run a step of MEKE with a uniform energy of 0.04 m2 s-2, which gives an eddy velocity of sqrt(0.08) m s-1, and
!! return the mixing length that is stored in MEKE%Le, at a point away from the walls.  With MEKE_CT = 0 the
!! barotropic factor is one.  The length scale is that of the energy before the step.  If a slope is given, the depth
!! changes by that many meters from one cell to the next along x for the step.
real function le_case(fx, st, name, lines, Rd_dx, SN, slope, c_beta, beta)
  type(test_fixture_type), target, intent(inout) :: fx !< The model setup
  type(meke_state), target, intent(inout) :: st !< The model state and control structures
  character(len=*),        intent(in)    :: name !< A name for the case
  character(len=*),        intent(in)    :: lines(:) !< Lines of MOM_input text for the case
  real,                    intent(in)    :: Rd_dx !< The deformation radius over the grid spacing [nondim]
  real,                    intent(in)    :: SN !< The Eady growth rate [s-1]
  real,          optional, intent(in)    :: slope !< The change of the depth from one cell to the next [m]
  real,          optional, intent(in)    :: c_beta !< The weight of the topographic beta, for beta [nondim]
  real,          optional, intent(out)   :: beta !< The vorticity gradient that the case should use [s-1 m-1]
  real, allocatable :: E(:,:), bathy(:,:) ! The initial energy [m2 s-2] and the bathymetry to restore [Z ~> m]
  integer :: i, j

  call setup_meke(fx, st, name, [ character(len=80) :: nodamp_lines(1:2), 'SQG_USE_MEKE = True', &
                                  'MEKE_CT = 0.0', lines ])
  allocate(E(nx(fx),ny(fx)), source=0.04) ; call set_E(fx, st, E)
  st%MEKE%Rd_dx_h(:,:) = Rd_dx
  call set_SN(fx, st, SN, SN)
  if (present(slope)) then
    allocate(bathy, mold=fx%G%bathyT) ; bathy(:,:) = fx%G%bathyT(:,:)
    do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
      fx%G%bathyT(i,j) = (htot_m + slope*real(i - fx%G%isc)) * fx%US%m_to_Z
    enddo ; enddo
  endif
  call do_step(fx, st, 1.0)
  le_case = st%MEKE%Le(fx%G%isc+2,fx%G%jsc+3) * fx%US%L_to_m
  if (present(beta) .and. present(c_beta)) call beta_expected(fx, fx%G%isc+2, fx%G%jsc+3, c_beta, beta)
  if (present(slope)) fx%G%bathyT(:,:) = bathy(:,:)
  call end_meke(fx, st)
end function le_case

!> The mixing length is the harmonic mean, or the minimum, of the weighted deformation, Rhines, Eady, frictional and
!! grid scales and the fixed length.  For a single scale it is that scale times its weight.
subroutine test_length_scales(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(meke_state), target :: st ! The model state and control structures
  real :: E0, SN, Rd, beta, Ue, Lf, L ! The energy [m2 s-2], Eady growth rate [s-1], deformation radius over dx
                          ! [nondim], beta [s-1 m-1], eddy velocity [m s-1], friction scale [m] and a length [m]
  real :: w(5) ! The weights of the deformation, Rhines, Eady, frictional and grid scales [nondim]

  E0 = 0.04 ; SN = 2.0e-6 ; Rd = 1.5
  Ue = sqrt(2.0*E0) ; Lf = htot_m / cdrag_m

  ! Away from the walls, beta is the gradient of the Coriolis parameter
  L = le_case(fx, st, "le_deform", [ character(len=80) :: 'MEKE_ALPHA_DEFORM = 0.5' ], Rd, SN, c_beta=0.0, beta=beta)
  call check_near(error, L, 0.5*Rd*dx_m, "deformation scale alone", 1.0e-12)
  L = le_case(fx, st, "le_grid", [ character(len=80) :: 'MEKE_ALPHA_GRID = 0.7' ], Rd, SN)
  call check_near(error, L, 0.7*dx_m, "grid scale alone", 1.0e-12)
  L = le_case(fx, st, "le_rhines", [ character(len=80) :: 'MEKE_ALPHA_RHINES = 0.9' ], Rd, SN)
  call check_near(error, L, 0.9*sqrt(Ue/beta), "Rhines scale alone", 1.0e-12)
  L = le_case(fx, st, "le_eady", [ character(len=80) :: 'MEKE_ALPHA_EADY = 1.1' ], Rd, SN)
  call check_near(error, L, 1.1*Ue/SN, "Eady scale alone", 1.0e-12)
  L = le_case(fx, st, "le_frict", [ character(len=80) :: 'MEKE_ALPHA_FRICT = 0.2' ], Rd, SN)
  call check_near(error, L, 0.2*Lf, "frictional arrest scale alone", 1.0e-12)
  L = le_case(fx, st, "le_fixed", [ character(len=80) :: 'MEKE_FIXED_MIXING_LENGTH = 5.0e4' ], Rd, SN)
  call check_near(error, L, 5.0e4, "fixed length alone", 1.0e-12)
  L = le_case(fx, st, "le_none", [ character(len=80) :: 'MEKE_ALPHA_GRID = 0.0' ], Rd, SN)
  call check_real(error, L, 0.0, thr=0.0, more="no scales gives a zero length")

  w = [0.5, 0.9, 1.1, 0.2, 0.7]
  L = le_case(fx, st, "le_all", [ character(len=80) :: 'MEKE_ALPHA_DEFORM = 0.5', 'MEKE_ALPHA_RHINES = 0.9', &
      'MEKE_ALPHA_EADY = 1.1', 'MEKE_ALPHA_FRICT = 0.2', 'MEKE_ALPHA_GRID = 0.7', &
      'MEKE_FIXED_MIXING_LENGTH = 5.0e4' ], Rd, SN)
  call check_near(error, L, lmix_expected(w, 5.0e4, E0, SN, beta, Rd, .false., 1.0e7), &
                  "harmonic mean of all of the scales", 1.0e-12)
  call check(error, L < min(0.5*Rd*dx_m, 0.7*dx_m, 5.0e4), more="the harmonic mean is below each of the scales")
  L = le_case(fx, st, "le_all_min", [ character(len=80) :: 'MEKE_ALPHA_DEFORM = 0.5', &
      'MEKE_ALPHA_RHINES = 0.9', 'MEKE_ALPHA_EADY = 1.1', 'MEKE_ALPHA_FRICT = 0.2', 'MEKE_ALPHA_GRID = 0.7', &
      'MEKE_FIXED_MIXING_LENGTH = 5.0e4', 'MEKE_MIN_LSCALE = True' ], Rd, SN)
  call check_near(error, L, lmix_expected(w, 5.0e4, E0, SN, beta, Rd, .true., 1.0e7), &
                  "minimum of all of the scales", 1.0e-12)
  L = le_case(fx, st, "le_min_none", [ character(len=80) :: 'MEKE_ALPHA_GRID = 0.0', &
      'MEKE_MIN_LSCALE = True', 'MEKE_LSCALE_MAX_VAL = 3.0e6' ], Rd, SN)
  call check_near(error, L, 3.0e6, "the minimum with no scale is the largest length", 1.0e-12)
  L = le_case(fx, st, "le_min_cap", [ character(len=80) :: 'MEKE_ALPHA_GRID = 1.0', &
      'MEKE_MIN_LSCALE = True', 'MEKE_LSCALE_MAX_VAL = 1.0e4' ], Rd, SN)
  call check_near(error, L, 1.0e4, "the largest length bounds the minimum", 1.0e-12)

  ! The old formula uses the grid spacing, or the smaller of the deformation radius and the grid spacing.
  L = le_case(fx, st, "le_old", [ character(len=80) :: 'MEKE_OLD_LSCALE = True', &
      'MEKE_ALPHA_DEFORM = 0.5' ], Rd, SN)
  call check_near(error, L, dx_m, "the old length scale is the grid spacing", 1.0e-12)
  L = le_case(fx, st, "le_old_rd", [ character(len=80) :: 'MEKE_OLD_LSCALE = True', &
      'MEKE_RD_MAX_SCALE = True' ], 0.4, SN)
  call check_near(error, L, 0.4*dx_m, "the old length scale is bounded by the deformation radius", 1.0e-12)
  L = le_case(fx, st, "le_old_rd2", [ character(len=80) :: 'MEKE_OLD_LSCALE = True', &
      'MEKE_RD_MAX_SCALE = True' ], Rd, SN)
  call check_near(error, L, dx_m, "the old length scale is bounded by the grid spacing", 1.0e-12)

  ! The Eady scale is not used, and the Eady growth rate not needed, unless it is weighted.
  L = le_case(fx, st, "le_noeady", [ character(len=80) :: 'MEKE_ALPHA_DEFORM = 0.5' ], Rd, 0.0)
  call check_near(error, L, 0.5*Rd*dx_m, "no Eady growth rate is needed without the Eady scale", 1.0e-12)
  L = le_case(fx, st, "le_eady_zero", [ character(len=80) :: 'MEKE_ALPHA_EADY = 1.0' ], Rd, 0.0)
  call check_near(error, L, Ue / 1.0e-15, "the Eady time scale is bounded by 1e15 s", 1.0e-12)
end subroutine test_length_scales

!> The topographic beta, with the weight c_beta, is added to the planetary beta in the Rhines scale.  The depth varies
!! linearly along x, so that the gradient of ln(D) is s / D with the larger of the two depths in each difference,
!! and the vorticity gradient is the magnitude of the vector sum.
subroutine test_topographic_beta(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(meke_state), target :: st ! The model state and control structures
  real :: beta0, beta1, beta2, Ue, L, b ! The vorticity gradients [s-1 m-1], eddy velocity [m s-1] and length [m]
  integer :: sgn

  Ue = sqrt(2.0*0.04)
  do sgn=1,-1,-2
    L = le_case(fx, st, "le_topo0", [ character(len=80) :: 'MEKE_ALPHA_RHINES = 1.0' ], 1.0, 0.0, &
                slope=real(sgn)*10.0, c_beta=0.0, beta=beta0)
    call check_near(error, L, sqrt(Ue/beta0), "Rhines scale with no topographic beta", 1.0e-12)
    L = le_case(fx, st, "le_topo1", [ character(len=80) :: 'MEKE_ALPHA_RHINES = 1.0', &
        'MEKE_TOPOGRAPHIC_BETA = 1.0' ], 1.0, 0.0, slope=real(sgn)*10.0, c_beta=1.0, beta=beta1)
    call check_near(error, L, sqrt(Ue/beta1), "Rhines scale with topographic beta", 1.0e-12)
    L = le_case(fx, st, "le_topo2", [ character(len=80) :: 'MEKE_ALPHA_RHINES = 1.0', &
        'MEKE_TOPOGRAPHIC_BETA = 0.5' ], 1.0, 0.0, slope=real(sgn)*10.0, c_beta=0.5, beta=beta2)
    call check_near(error, L, sqrt(Ue/beta2), "Rhines scale with half of the topographic beta", 1.0e-12)
    b = abs(beta1 - beta0) / beta0
    call check(error, b > 0.05, more="the topography changes the vorticity gradient by a measurable amount")
    call check(error, beta2 > beta0 .and. beta2 < beta1, more="half of the weight is between none and all of it")
  enddo
end subroutine test_topographic_beta

!> The diffusivity from MEKE is the coefficient times the barotropic eddy velocity sqrt(2 gamma_t^2 E) and the mixing
!! length, and the viscosities are the coefficients times sqrt(2 E) and the length, or its cube.  The old formula
!! uses the grid spacing in place of the mixing length.
subroutine test_mixing_coefficients(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(meke_state), target :: st ! The model state and control structures
  real :: E0, Ue, g2, Kh0 ! The energy [m2 s-2], eddy velocity [m s-1], gamma_t^2 [nondim] and a diffusivity [m2 s-1]
  real, allocatable :: E(:,:) ! The energy [m2 s-2]
  real, allocatable :: Kh(:,:), Ku(:,:), Au(:,:) ! The diffusivity [m2 s-1] and viscosities [m2 s-1], [m4 s-1]
  real :: fKh, fKu, fAu ! The conversion to m2 s-1 and m4 s-1 [m2 s-1 L-2 T ~> 1], and [m4 s-1 L-4 T ~> 1]

  E0 = 0.04 ; Ue = sqrt(2.0*E0)
  call setup_meke(fx, st, "meke_mix", [ character(len=80) :: nodamp_lines, 'MEKE_KHCOEFF = 0.4', &
      'MEKE_VISCOSITY_COEFF_KU = -0.3', 'MEKE_VISCOSITY_COEFF_AU = 0.2', 'LAPLACIAN = True', 'BIHARMONIC = True' ])
  fKh = fx%US%L_to_m**2 * fx%US%s_to_T ; fKu = fKh ; fAu = fx%US%L_to_m**4 * fx%US%s_to_T
  allocate(E(nx(fx),ny(fx)), source=E0) ; call set_E(fx, st, E)
  st%MEKE%Rd_dx_h(:,:) = 0.5
  call do_step(fx, st, 1.0)
  g2 = gamma_t2(50.0, 0.5, 1.0e-4, cdrag_m)
  Kh = st%MEKE%Kh(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec) * fKh
  Ku = st%MEKE%Ku(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec) * fKu
  Au = st%MEKE%Au(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec) * fAu
  call check_field(error, Kh, spread(spread(0.4*sqrt(g2)*Ue*dx_m, 1, size(Kh,1)), 2, size(Kh,2)), &
                   "Kh = coefficient * sqrt(2 gamma_t^2 E) * length", 1.0e-12)
  call check_field(error, Ku, spread(spread(-0.3*Ue*dx_m, 1, size(Ku,1)), 2, size(Ku,2)), &
                   "Ku = coefficient * sqrt(2 E) * length, which can be negative", 1.0e-12)
  call check_field(error, Au, spread(spread(0.2*Ue*dx_m**3, 1, size(Au,1)), 2, size(Au,2)), &
                   "Au = coefficient * sqrt(2 E) * length^3", 1.0e-12)
  call check(error, g2 < 1.0 .and. g2 > 1.0e-4, more="the barotropic factor is between its bounds")
  call end_meke(fx, st)

  ! The old formula, with and without the bound by the deformation radius.
  call setup_meke(fx, st, "meke_mix_old", [ character(len=80) :: nodamp_lines, 'MEKE_KHCOEFF = 0.4', &
      'MEKE_OLD_LSCALE = True', 'MEKE_RD_MAX_SCALE = True' ])
  call set_E(fx, st, E) ; st%MEKE%Rd_dx_h(:,:) = 0.5
  call do_step(fx, st, 1.0)
  Kh = st%MEKE%Kh(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec) * fKh
  call check_field(error, Kh, spread(spread(0.4*sqrt(g2)*Ue*dx_m*0.5, 1, size(Kh,1)), 2, size(Kh,2)), &
                   "the old diffusivity is bounded by the deformation radius", 1.0e-12)
  call end_meke(fx, st)
  call setup_meke(fx, st, "meke_mix_old2", [ character(len=80) :: nodamp_lines, 'MEKE_KHCOEFF = 0.4', &
      'MEKE_OLD_LSCALE = True' ])
  call set_E(fx, st, E) ; st%MEKE%Rd_dx_h(:,:) = 0.5
  call do_step(fx, st, 1.0)
  Kh = st%MEKE%Kh(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec) * fKh
  call check_field(error, Kh, spread(spread(0.4*sqrt(g2)*Ue*dx_m, 1, size(Kh,1)), 2, size(Kh,2)), &
                   "the old diffusivity uses the grid spacing", 1.0e-12)
  call end_meke(fx, st)

  ! The GEOMETRIC form and a zero coefficient leave the diffusivity as it was.
  Kh0 = 7.0e3
  call setup_meke(fx, st, "meke_mix_geo", [ character(len=80) :: nodamp_lines, 'MEKE_GEOMETRIC = True' ])
  call set_E(fx, st, E) ; st%MEKE%Kh(:,:) = Kh0 * fx%US%m_to_L**2 * fx%US%T_to_s
  call do_step(fx, st, 1.0)
  Kh = st%MEKE%Kh(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec) * fKh
  call check_field(error, Kh, spread(spread(Kh0, 1, size(Kh,1)), 2, size(Kh,2)), &
                   "the GEOMETRIC form does not set the diffusivity", 1.0e-12)
  call end_meke(fx, st)
  call setup_meke(fx, st, "meke_mix_zero", [ character(len=80) :: nodamp_lines, 'MEKE_KHCOEFF = 0.0' ])
  call set_E(fx, st, E) ; st%MEKE%Kh(:,:) = Kh0 * fx%US%m_to_L**2 * fx%US%T_to_s
  call do_step(fx, st, 1.0)
  Kh = st%MEKE%Kh(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec) * fKh
  call check_field(error, Kh, spread(spread(Kh0, 1, size(Kh,1)), 2, size(Kh,2)), &
                   "a zero coefficient does not set the diffusivity", 1.0e-12)
  call end_meke(fx, st)
end subroutine test_mixing_coefficients

!> The equilibrium value of the energy, which initializes MEKE when it is not read from a restart file, balances the
!! source Kh SN^2 against the damping.  For a linear damping rate lambda and the grid scale as the mixing length,
!! Kh = c sqrt(2 E) dx and so sqrt(E) = c sqrt(2) dx SN^2 / lambda.  The Eady growth rate is the smallest of the four
!! faces of a cell.  It is calculated once, so the second step is just damped.
subroutine test_equilibrium(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(meke_state), target :: st ! The model state and control structures
  real :: SN, lam, dt, Eeq, Ub, Cd, g2, Kh, src, damp ! Eady growth rate [s-1], damping [s-1], time step [s],
                          ! the equilibrium [m2 s-2], background velocity [m s-1], drag coefficient [nondim], gamma_b^2
                          ! [nondim], the diffusivity [m2 s-1], the source [m2 s-3] and the damping [s-1]
  real, allocatable :: Er(:,:), Eexp(:,:) ! The energy and its expected value [m2 s-2]
  character(len=80), allocatable :: lines(:) ! Parameters

  SN = 1.0e-6 ; lam = 1.0e-6 ; dt = 1.0e5
  Eeq = 2.0 * (dx_m * SN**2 / lam)**2
  lines = [ character(len=80) :: 'MEKE_CB = 0.0', 'MEKE_CD_SCALE = 0.0', 'MEKE_MIN_GAMMA2 = 0.0', 'MEKE_CT = 0.0', &
            'MEKE_ALPHA_GRID = 1.0', 'MEKE_VISC_DRAG = False', 'MEKE_DAMPING = '//rs(lam) ]
  call setup_meke(fx, st, "meke_eq_lin", lines)
  call set_SN(fx, st, SN, SN)
  call do_step(fx, st, 0.0)
  Er = get_E(fx, st) ; allocate(Eexp, mold=Er) ; Eexp = Eeq
  call check_field(error, Er, Eexp, "equilibrium for linear damping", 1.0e-9)
  call check(error, st%CS%initialize, .false., more="the equilibrium is only calculated once")
  call end_meke(fx, st)

  call setup_meke(fx, st, "meke_eq_lin2", lines)
  call set_SN(fx, st, SN, SN)
  call do_step(fx, st, dt) ; call do_step(fx, st, dt)
  Er = get_E(fx, st) ; Eexp = Eeq / (1.0 + lam*dt)**2
  call check_field(error, Er, Eexp, "the equilibrium is damped by the two steps", 1.0e-9)
  call end_meke(fx, st)

  ! The smallest Eady growth rate of the four faces of a cell is used.  The equilibrium is proportional to the
  ! fourth power of the growth rate for a linear damping.
  call setup_meke(fx, st, "meke_eq_min", lines)
  call set_SN(fx, st, SN, SN)
  st%SN_u(fx%G%isc+2,fx%G%jsc+3) = 0.5*SN * fx%US%T_to_s
  call do_step(fx, st, 0.0)
  Er = get_E(fx, st) ; Eexp = Eeq ; Eexp(3,4) = Eeq/16.0 ; Eexp(4,4) = Eeq/16.0
  call check_field(error, Er, Eexp, "the smallest Eady growth rate of the faces sets the equilibrium", 1.0e-9)
  call end_meke(fx, st)

  ! The topographic beta is only used if the Rhines scale is, so it does not change this equilibrium, and neither
  ! does a slope of the bottom.
  call setup_meke(fx, st, "meke_eq_topo", [ lines, [ character(len=80) :: 'MEKE_TOPOGRAPHIC_BETA = 1.0' ] ])
  call set_SN(fx, st, SN, SN)
  call do_step(fx, st, 0.0)
  Er = get_E(fx, st) ; Eexp = Eeq
  call check_field(error, Er, Eexp, "topographic beta does not affect an equilibrium that has no Rhines scale", 1.0e-9)
  call end_meke(fx, st)

  call setup_meke(fx, st, "meke_eq_zero", lines)
  call do_step(fx, st, 0.0)
  Er = get_E(fx, st)
  call check_real(error, maxval(abs(Er)), 0.0, thr=0.0, more="no Eady growth gives no equilibrium energy")
  call end_meke(fx, st)

  ! With the quadratic drag the energy is the root of the balance of the source and the damping.
  Cd = 0.003 ; Ub = 0.02 ; g2 = 0.7**2
  call setup_meke(fx, st, "meke_eq_quad", [ character(len=80) :: 'MEKE_CB = 0.0', 'MEKE_CD_SCALE = 0.7', &
      'MEKE_MIN_GAMMA2 = 0.0001', 'MEKE_CT = 0.0', 'MEKE_ALPHA_GRID = 1.0', 'MEKE_VISC_DRAG = False', &
      'MEKE_DAMPING = 1.0e-7', 'MEKE_USCALE = '//rs(Ub) ])
  call set_SN(fx, st, SN, SN)
  call do_step(fx, st, 0.0)
  Er = get_E(fx, st)
  Kh = sqrt(2.0*Er(3,3)) * dx_m ; src = Kh * SN**2
  damp = 1.0e-7 + g2 * Cd * sqrt(2.0*g2*Er(3,3) + Ub**2) / htot_m
  call check(error, Er(3,3) > 0.0, more="the equilibrium energy is positive")
  call check_real(error, src - damp*Er(3,3), 0.0, thr=1.0e-9*src, more="source and damping balance at the equilibrium")
  call check_real(error, maxval(abs(Er - Er(3,3))), 0.0, thr=1.0e-12, more="the equilibrium is uniform")
  call end_meke(fx, st)
end subroutine test_equilibrium

!> The alternative equilibrium is (alpha SN D / Cd)^2, with the smallest Eady growth rate of the faces of the cell.
!! With restoring, the energy is nudged to this value at the rate 1 / timescale in each step.
subroutine test_equilibrium_alt(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(meke_state), target :: st ! The model state and control structures
  real :: SN, Eeq, tau, dt, E1 ! The Eady growth rate [s-1], the equilibrium [m2 s-2], the timescale and time step [s]
                               ! and the energy after one step [m2 s-2]
  real, allocatable :: E(:,:), Er(:,:), Eexp(:,:) ! The energy and its expected value [m2 s-2]

  SN = 1.0e-6 ; tau = 5.0e5 ; dt = 1.0e4
  Eeq = (0.05 * SN * htot_m / cdrag_m)**2
  call setup_meke(fx, st, "meke_eq_alt", [ character(len=80) :: 'MEKE_EQUILIBRIUM_ALT = True' ])
  call set_SN(fx, st, SN, SN)
  st%SN_v(fx%G%isc+1,fx%G%jsc+2) = 0.5*SN * fx%US%T_to_s
  call do_step(fx, st, 0.0)
  Er = get_E(fx, st) ; allocate(Eexp, mold=Er) ; Eexp = Eeq ; Eexp(2,3) = Eeq/4.0 ; Eexp(2,4) = Eeq/4.0
  call check_field(error, Er, Eexp, "alternative equilibrium", 1.0e-12)
  call end_meke(fx, st)

  call setup_meke(fx, st, "meke_eq_rest", [ character(len=80) :: nodamp_lines, 'MEKE_EQUILIBRIUM_RESTORING = True', &
                                          'MEKE_RESTORING_TIMESCALE = '//rs(tau) ])
  call set_SN(fx, st, SN, SN)
  call do_step(fx, st, dt)
  E1 = dt/tau * Eeq
  Er = get_E(fx, st) ; Eexp = E1
  call check_field(error, Er, Eexp, "restoring from zero", 1.0e-12)
  call do_step(fx, st, dt)
  Er = get_E(fx, st) ; Eexp = E1 + dt/tau * (Eeq - E1)
  call check_field(error, Er, Eexp, "restoring in a second step", 1.0e-12)
  call end_meke(fx, st)
end subroutine test_equilibrium_alt

!> MEKE that has been read from a restart file is not replaced by an equilibrium value, and a cold start keeps its
!! initial value.
subroutine test_restarted(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(meke_state), target :: st ! The model state and control structures
  real, allocatable :: E(:,:), Er(:,:), Eexp(:,:) ! The energy and its expected value [m2 s-2]

  call setup_meke(fx, st, "meke_restarted", [ character(len=80) :: 'MEKE_CB = 0.0', 'MEKE_ALPHA_GRID = 1.0', &
      'MEKE_VISC_DRAG = False' ], restarted=.true.)
  allocate(E(nx(fx),ny(fx)), source=0.3) ; call set_E(fx, st, E) ; allocate(Eexp, mold=E)
  call set_SN(fx, st, 1.0e-6, 1.0e-6)
  call do_step(fx, st, 1.0e4)
  Er = get_E(fx, st) ; Eexp = 0.3
  call check_field(error, Er, Eexp, "restarted energy without sources is unchanged", 1.0e-13)
  call end_meke(fx, st)
end subroutine test_restarted

!> The frictional arrest scale is the depth over the drag coefficient, where the depth is the bathymetric depth, or the
!! sum of the layer thicknesses when MEKE_FIXED_TOTAL_DEPTH is false.
subroutine test_total_depth(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(meke_state), target :: st ! The model state and control structures
  real :: L ! The mixing length [m]
  integer :: n

  do n=1,2
    call setup_meke(fx, st, "meke_depth", [ character(len=80) :: nodamp_lines(1:2), 'SQG_USE_MEKE = True', &
        'MEKE_ALPHA_FRICT = 1.0', merge('MEKE_FIXED_TOTAL_DEPTH = True ', 'MEKE_FIXED_TOTAL_DEPTH = False', n==1) ])
    st%h(:,:,:) = 0.5 * st%h(:,:,:)
    call do_step(fx, st, 1.0)
    L = st%MEKE%Le(fx%G%isc+2,fx%G%jsc+3) * fx%US%L_to_m
    if (n == 1) then
      call check_near(error, L, htot_m / cdrag_m, "the depth is the bathymetric depth", 1.0e-12)
    else
      call check_near(error, L, 0.5*htot_m / cdrag_m, "the depth is the sum of the layer thicknesses", 1.0e-12)
    endif
    call end_meke(fx, st)
  enddo
end subroutine test_total_depth

!> Stop with a message if a netCDF call has failed
subroutine nc_check(status)
  integer, intent(in) :: status !< The status that a netCDF call returned

  if (status /= NF90_NOERR) call MOM_error(FATAL, "MOM_MEKE_tests: netCDF error: "//trim(nf90_strerror(status)))
end subroutine nc_check

!> Write a two-dimensional field on the global grid of the model to a netCDF file
subroutine write_field_file(filename, varname, a)
  character(len=*),        intent(in) :: filename !< The name of the file
  character(len=*),        intent(in) :: varname  !< The name of the field in the file
  real,                    intent(in) :: a(:,:)   !< The field, with the indices of the global domain [various]
  integer :: ncid, dim_x, dim_y, dim_t, var_x, var_y, var_t, var_f ! NetCDF identifiers
  integer :: i, j ! Loop indices

  call nc_check(nf90_create(filename, NF90_CLOBBER, ncid))
  call nc_check(nf90_def_dim(ncid, "lon", size(a,1), dim_x))
  call nc_check(nf90_def_dim(ncid, "lat", size(a,2), dim_y))
  call nc_check(nf90_def_var(ncid, "lon", NF90_DOUBLE, [dim_x], var_x))
  call nc_check(nf90_put_att(ncid, var_x, "cartesian_axis", "X"))
  call nc_check(nf90_put_att(ncid, var_x, "units", "degrees_E"))
  call nc_check(nf90_def_var(ncid, "lat", NF90_DOUBLE, [dim_y], var_y))
  call nc_check(nf90_put_att(ncid, var_y, "cartesian_axis", "Y"))
  call nc_check(nf90_put_att(ncid, var_y, "units", "degrees_N"))
  call nc_check(nf90_def_dim(ncid, "time", NF90_UNLIMITED, dim_t))
  call nc_check(nf90_def_var(ncid, "time", NF90_DOUBLE, [dim_t], var_t))
  call nc_check(nf90_put_att(ncid, var_t, "cartesian_axis", "T"))
  call nc_check(nf90_put_att(ncid, var_t, "units", "days since 2001-01-01 00:00:00"))
  call nc_check(nf90_put_att(ncid, var_t, "calendar", "gregorian"))
  call nc_check(nf90_def_var(ncid, varname, NF90_DOUBLE, [dim_x, dim_y, dim_t], var_f))
  call nc_check(nf90_enddef(ncid))
  call nc_check(nf90_put_var(ncid, var_t, [0.0]))
  call nc_check(nf90_put_var(ncid, var_x, 90.0 + [(real(i), i=1,size(a,1))]))
  call nc_check(nf90_put_var(ncid, var_y, 10.0 + [(real(j), j=1,size(a,2))]))
  call nc_check(nf90_put_var(ncid, var_f, reshape(a, [size(a,1), size(a,2), 1])))
  call nc_check(nf90_close(ncid))
end subroutine write_field_file

!> With EKE_SOURCE = "file", the energy is read from a file in place of being stepped forward.
subroutine test_eke_file(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(meke_state), target :: st ! The model state and control structures
  real, allocatable :: data(:,:), Er(:,:), Eexp(:,:) ! The energy in the file, and the energy in the model [m2 s-2]
  integer :: i, j

  call set_calendar_type(GREGORIAN)
  call test_fixture_init(fx, "meke_file_probe")
  allocate(data(fx%G%ieg-fx%G%isg+1, fx%G%jeg-fx%G%jsg+1))
  do j=1,size(data,2) ; do i=1,size(data,1) ; data(i,j) = 0.01*pat(i,j) ; enddo ; enddo
  call test_fixture_end(fx)
  call write_field_file("meke_eke.nc", "eke", data)
  call setup_meke(fx, st, "meke_file", [ character(len=80) :: 'EKE_SOURCE = "file"', 'EKE_FILE = "meke_eke.nc"', &
                                         'EKE_VARIABLE = "eke"' ])
  call do_step(fx, st, 1.0e4)
  Er = get_E(fx, st) ; allocate(Eexp, mold=Er) ; Eexp = data(1:nx(fx),1:ny(fx))
  call check_field(error, Er, Eexp, "the energy is read from the file", 1.0e-12)
  call end_meke(fx, st)
end subroutine test_eke_file

!> The average of a quantity over the interior interfaces is weighted by the sum of the thicknesses of the layers on
!! either side of each interface, and the first value, which is at the top, is not used.
subroutine test_vertical_average(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: h(3), w(3) ! The layer thicknesses [H ~> m or kg m-2] and the quantity at the interfaces [arbitrary]

  h = [1.0, 2.0, 3.0] ; w = [100.0, 0.2, 0.4]
  ! The interior interfaces have the weights 1+2 = 3 and 2+3 = 5, out of a total of 8.
  call check_near(error, vertical_average_interface(h, w, 0.0), (0.2*3.0 + 0.4*5.0) / 8.0, &
                  "average weighted by thickness", 1.0e-14)
  call check_near(error, vertical_average_interface(h, w, 2.0), (0.2*3.0 + 0.4*5.0) / 10.0, &
                  "the vanishing thickness is added to the normalization", 1.0e-14)
  call check_near(error, vertical_average_interface(h, [100.0, 0.7, 0.7], 0.0), 0.7, &
                  "the average of a uniform quantity", 1.0e-14)
end subroutine test_vertical_average

!> A state with every term of the energy equation active, with patterns of values in the fields.
!! The state is stepped twice and the energy, diffusivity, viscosities and length scale are returned in MKS units.
subroutine run_full_scenario(fx, st, res)
  type(test_fixture_type), intent(inout) :: fx  !< The model setup
  type(meke_state),        intent(inout) :: st  !< The model state and control structures, after setup_meke
  real, allocatable,       intent(out)   :: res(:) !< The energy [m2 s-2], diffusivity [m2 s-1], viscosities
                                                 !! [m2 s-1], [m4 s-1] and length [m] of the computational domain
  real :: w_to_int ! The conversion of W m-2 to the internal units [R Z L2 T-3 W-1 m2 ~> 1]
  real, allocatable :: E(:,:) ! The initial energy [m2 s-2]
  integer :: i, j, ig, jg, k

  w_to_int = fx%US%W_m2_to_RZ3_T3 * fx%US%Z_to_L**2
  if (st%CS%MEKE_bhFrCoeff >= 0.0) call ensure_bh(fx, st)
  allocate(E(nx(fx),ny(fx)))
  do j=1,ny(fx) ; do i=1,nx(fx) ; E(i,j) = 0.03*pat(i,j) ; enddo ; enddo
  call set_E(fx, st, E)
  do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    if (allocated(st%MEKE%GM_src)) st%MEKE%GM_src(i,j) = -2.0e-3*pat(i,j) * w_to_int
    if (allocated(st%MEKE%mom_src)) st%MEKE%mom_src(i,j) = 1.0e-3*pat(j,i) * w_to_int
    if (allocated(st%MEKE%mom_src_bh)) st%MEKE%mom_src_bh(i,j) = 4.0e-4*pat(i+j,j) * w_to_int
    if (allocated(st%MEKE%GME_snk)) st%MEKE%GME_snk(i,j) = 5.0e-4*pat(i,i+j) * w_to_int
    st%MEKE%Rd_dx_h(i,j) = 0.5 + 0.3*pat(i,j)
    if (allocated(st%MEKE%Kh)) st%MEKE%Kh(i,j) = 2.0e3*pat(i,j) * fx%US%m_to_L**2 * fx%US%T_to_s
    if (allocated(st%MEKE%Kh_diff)) st%MEKE%Kh_diff(i,j) = 3.0e3*pat(j,i) * fx%US%m_to_L**2 * fx%US%T_to_s
  enddo ; enddo
  call set_SN(fx, st, 1.0e-6, 2.0e-6)
  call set_transport(fx, st, 0.1, -0.05)
  do k=1,fx%GV%ke
    do j=fx%G%jsd,fx%G%jed ; do i=fx%G%IsdB,fx%G%IedB
      st%u(i,j,k) = 0.1*pat(i,j) * fx%US%m_s_to_L_T
    enddo ; enddo
    do j=fx%G%JsdB,fx%G%JedB ; do i=fx%G%isd,fx%G%ied
      st%v(i,j,k) = 0.05*pat(j,i) * fx%US%m_s_to_L_T
    enddo ; enddo
  enddo
  st%visc%bbl_thick_u(:,:) = 10.0 * fx%US%m_to_Z ; st%visc%bbl_thick_v(:,:) = 10.0 * fx%US%m_to_Z
  st%visc%Kv_bbl_u(:,:) = 2.0e-3 * fx%GV%m_to_H * fx%US%m_to_Z * fx%US%T_to_s
  st%visc%Kv_bbl_v(:,:) = 2.0e-3 * fx%GV%m_to_H * fx%US%m_to_Z * fx%US%T_to_s
  call do_step(fx, st, 2.0e3) ; call do_step(fx, st, 2.0e3)
  ig = fx%G%isc ; jg = fx%G%jsc
  res = [ pack(st%MEKE%MEKE(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec), .true.) / (fx%US%m_s_to_L_T**2) ]
  if (allocated(st%MEKE%Kh)) res = [ res, pack(st%MEKE%Kh(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec), .true.) * &
                                          (fx%US%L_to_m**2 * fx%US%s_to_T) ]
  if (allocated(st%MEKE%Ku)) res = [ res, pack(st%MEKE%Ku(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec), .true.) * &
                                          (fx%US%L_to_m**2 * fx%US%s_to_T) ]
  if (allocated(st%MEKE%Au)) res = [ res, pack(st%MEKE%Au(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec), .true.) * &
                                          (fx%US%L_to_m**4 * fx%US%s_to_T) ]
  if (allocated(st%MEKE%Le)) res = [ res, pack(st%MEKE%Le(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec), .true.) * &
                                          fx%US%L_to_m ]
end subroutine run_full_scenario

!> The parameters of the scenario in which every term is active
function full_lines() result(lines)
  character(len=80), allocatable :: lines(:) !< Lines of MOM_input text

  lines = [ character(len=80) :: 'MEKE_GMCOEFF = 0.5', 'MEKE_FRCOEFF = 0.2', 'MEKE_BHFRCOEFF = 0.3', &
      'MEKE_GMECOEFF = 0.1', 'MEKE_BGSRC = 1.0e-9', 'MEKE_DAMPING = 1.0e-7', 'MEKE_KH = 500.0', 'MEKE_K4 = 1.0e12', &
      'MEKE_KHMEKE_FAC = 0.3', 'MEKE_ADVECTION_FACTOR = 1.0', 'MEKE_VISCOSITY_COEFF_KU = 0.3', &
      'MEKE_VISCOSITY_COEFF_AU = 0.2', 'LAPLACIAN = True', 'BIHARMONIC = True', 'SQG_USE_MEKE = True', &
      'USE_KH_IN_MEKE = True', 'MEKE_ALPHA_DEFORM = 1.0', 'MEKE_ALPHA_RHINES = 1.0', 'MEKE_ALPHA_EADY = 1.0', &
      'MEKE_ALPHA_FRICT = 1.0', 'MEKE_ALPHA_GRID = 1.0', 'MEKE_TOPOGRAPHIC_BETA = 1.0', 'MEKE_COLD_START = True', &
      'MEKE_EQUILIBRIUM_RESTORING = True' ]
end function full_lines

!> Turning on the debugging checksums does not change the results.
subroutine test_debug(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(meke_state), target :: st ! The model state and control structures
  real, allocatable :: res0(:), res1(:) ! The results without and with the checksums [various]
  integer :: npts ! The number of points in the domain

  call setup_meke(fx, st, "meke_nodebug", full_lines())
  npts = nx(fx) * ny(fx)
  call run_full_scenario(fx, st, res0)
  call end_meke(fx, st)
  call setup_meke(fx, st, "meke_debug", [ full_lines(), [ character(len=80) :: 'DEBUG = True' ] ])
  call check(error, st%CS%debug, .true., more="the debugging parameter is read")
  call run_full_scenario(fx, st, res1)
  call end_meke(fx, st)
  call check_real_array(error, res1, res0, thr=0.0, more="debugging checksums do not change the results")
  call check(error, maxval(abs(res0)) > 0.0 .and. size(res0) == 5*npts, &
             more="the results include the energy, diffusivity, viscosities and length")
end subroutine test_debug

end module MOM_MEKE_tests
