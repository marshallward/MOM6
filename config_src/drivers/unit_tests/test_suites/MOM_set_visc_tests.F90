! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the bottom boundary layer thickness and viscosity, the viscous surface boundary layers, and the
!! initialization and restart registration in MOM_set_viscosity.
!!
!! The tests run on the shared grid of the test fixture, which a driver sets to a 6 x 8 x 5 Cartesian grid with 100 km
!! cells, 3 halo points and a uniform Coriolis parameter of f = 1e-4 s-1.  The grid is periodic in x and has walls to
!! the south and north, so that the v-points at the southern and northern edges of the domain are closed.  The layers
!! are 100 m thick, and the bottom depth is 1000 m unless a test changes it, in which case it restores it.  The linear
!! equation of state, rho = 1000 - 0.2 T + 0.8 S, gives layers that are stratified by their temperature.
!!
!! The expected values come from the documented formulas of the bottom boundary layer.  With a quadratic drag law
!! the friction velocity is u* = sqrt(Cd) U_rms, where U_rms is the thickness-weighted mean of
!! sqrt(u**2 + v**2 + U_bg**2) over the bottom HBBL.  The stratification limited thickness h_N comes from the
!! Killworth and Edwards (1999) criterion that the density difference times the thickness of the mixed bottom
!! layer reaches 400 rho0 u*^2 / g, and for layers with a density that increases by dR from one to the next, each of
!! thickness H, entraining m layers takes dR H (m + 1) (m + 2) / 2.  The thickness of the layer is then
!! h = h_N / (1/2 + sqrt(1/4 + (2 f h_N / u*)**2)), bounded below by BBL_THICK_MIN, and the viscosity is
!! sqrt(Cd) u* h, bounded below by KV_BBL_MIN.  The expected values are in MKS units and are compared with results
!! converted from the units of the model, so that a run with dimensional rescaling tests dimensional consistency.
module MOM_set_visc_tests

use MOM_EOS, only : EOS_type, EOS_init
use MOM_EOS, only : calculate_density
use MOM_dyn_horgrid, only : destroy_dyn_horgrid
use MOM_forcing_type, only : mech_forcing
use MOM_io, only : create_MOM_file, MOM_write_field, MOM_field, MOM_infra_file, vardesc, var_desc, SINGLE_FILE
use MOM_open_boundary, only : ocean_OBC_type, open_boundary_end
use MOM_open_boundary_tests, only : begin_case, obc_case
use MOM_restart, only : MOM_restart_CS, restart_init, restart_end
use MOM_set_visc, only : set_viscous_BBL, set_viscous_ML, set_visc_init, set_visc_end, set_visc_register_restarts
use MOM_set_visc, only : set_u_at_v, set_v_at_u, set_visc_CS
use MOM_set_visc, only : find_L_open_uniform_slope, find_L_open_concave_trigonometric
use MOM_set_visc, only : find_L_open_concave_iterative, find_L_open_convex, test_L_open_concave
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, check_real_array, fail
use MOM_variables, only : thermo_var_ptrs, vertvisc_type, porous_barrier_type
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, collect_nonbous_tests
public :: sv_state, sv_setup, sv_finish, set_flow, set_strat, run_bbl, run_ml, set_forces, end_forces

real, parameter :: h_m = 100.0         !< The thickness of each layer [m]
real, parameter :: f_cor = 1.0e-4      !< The Coriolis parameter of the grid [s-1]
real, parameter :: cdrag = 0.003       !< The default quadratic drag coefficient [nondim]
real, parameter :: kv_ref = 1.0e-4     !< The background viscosity KV, which is the default KV_BBL_MIN [m2 s-1]
real, parameter :: drho_dT = -0.2      !< The derivative of density with temperature in the equation of state
                                       !! [kg m-3 degC-1]

!> The model state, control structure and arrays that a test uses
type :: sv_state
  type(set_visc_CS) :: CS               !< The control structure of the module
  type(MOM_restart_CS), pointer :: restart_CS => NULL() !< The restart control structure
  type(EOS_type) :: EOS                 !< The equation of state
  type(thermo_var_ptrs) :: tv           !< The thermodynamic state
  type(vertvisc_type) :: visc           !< The viscosities and boundary layer properties
  type(mech_forcing) :: forces          !< The mechanical forcing
  type(porous_barrier_type) :: pbv      !< The porous barrier fractions, which are all one
  type(ocean_OBC_type), pointer :: OBC => NULL() !< The open boundary conditions, which are not used
  real, allocatable :: u(:,:,:)         !< Zonal velocity [L T-1 ~> m s-1]
  real, allocatable :: v(:,:,:)         !< Meridional velocity [L T-1 ~> m s-1]
  real, allocatable :: h(:,:,:)         !< Layer thicknesses [H ~> m or kg m-2]
  real, allocatable :: T(:,:,:)         !< Temperature [C ~> degC]
  real, allocatable :: S(:,:,:)         !< Salinity [S ~> ppt]
  real, allocatable :: SpV(:,:,:)       !< Specific volume [R-1 ~> m3 kg-1]
  real, allocatable :: Rlay_save(:)     !< The layer densities of the vertical grid, to restore [R ~> kg m-3]
  real, allocatable :: bathy_save(:,:)  !< The bottom depths of the grid, to restore [Z ~> m]
  real, allocatable :: taux(:,:)        !< Zonal wind stress [R L Z T-2 ~> Pa]
  real, allocatable :: tauy(:,:)        !< Meridional wind stress [R L Z T-2 ~> Pa]
  real, allocatable :: ustar(:,:)       !< Friction velocity [Z T-1 ~> m s-1]
  real, allocatable :: frac_u(:,:)      !< Fractional ice shelf coverage at u-points [nondim]
  real, allocatable :: frac_v(:,:)      !< Fractional ice shelf coverage at v-points [nondim]
  real, allocatable :: p_surf(:,:)      !< Surface pressure [R L2 T-2 ~> Pa]
  real, allocatable :: tideamp(:,:)     !< The tidal amplitude that is read from a file [m s-1]
end type sv_state

contains

!> Collect the tests of the bottom and surface boundary layer viscosities
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("default parameters", test_init_defaults), &
    new_unittest("parameters are read and rescaled", test_init_overrides), &
    new_unittest("zero velocity gives the minimum thickness and viscosity", test_zero_flow), &
    new_unittest("unstratified quadratic drag gives the rotation limited thickness", test_unstratified), &
    new_unittest("linear drag does not depend on the velocity", test_linear_drag), &
    new_unittest("stratification limits the boundary layer thickness with an equation of state", test_stratified_eos), &
    new_unittest("stratification limits the boundary layer thickness with layer densities", test_stratified_rlay), &
    new_unittest("the near-bottom velocity is averaged over HBBL", test_hbbl_profile), &
    new_unittest("layer thicknesses at velocity points are biased upwind", test_upwind_thickness), &
    new_unittest("the minimum boundary layer thickness", test_bbl_thick_min), &
    new_unittest("correct bounds on the boundary layer thickness and viscosity", test_correct_bounds), &
    new_unittest("drag as a body force", test_body_force), &
    new_unittest("Richardson number mixing limits the thickness", test_rino_cap), &
    new_unittest("closed faces have no boundary layer", test_closed_faces), &
    new_unittest("no boundary layer without a bottom drag law", test_no_drag_law), &
    new_unittest("meridional velocity at u-points and zonal velocity at v-points", test_cross_velocity), &
    new_unittest("debugging output does not change the boundary layer", test_debug), &
    new_unittest("channel drag on a flat bottom is the drag without channels", test_channel_flat), &
    new_unittest("channel drag with corrected bounds on the viscosity", test_channel_correct_bounds), &
    new_unittest("channel drag at the walls treats land as shallow", test_channel_walls), &
    new_unittest("channel drag on a uniform slope", test_channel_slope), &
    new_unittest("channel drag on concave and convex bathymetry", test_channel_curved), &
    new_unittest("open widths for a uniformly sloping bottom", test_L_uniform), &
    new_unittest("open widths for concave bathymetry", test_L_concave), &
    new_unittest("open widths for convex bathymetry", test_L_convex), &
    new_unittest("nothing is done for the surface layer without a viscous mixed layer or ice shelves", test_ml_none), &
    new_unittest("viscous mixed layer from the bulk Richardson number with an equation of state", test_ml_dynamic), &
    new_unittest("viscous mixed layer from the bulk Richardson number with layer densities", test_ml_dynamic_rlay), &
    new_unittest("viscous mixed layer with turbulence decay and rotation", test_ml_decay), &
    new_unittest("top boundary layer under an ice shelf", test_ml_shelf), &
    new_unittest("restart fields that are registered", test_register_restarts), &
    new_unittest("spatially varying drag coefficient from a file", test_cdrag_map), &
    new_unittest("tidal background velocity from a file", test_tidal_bg), &
    new_unittest("bottom boundary layer with mixed and buffer layers", test_bbl_bulk_ml), &
    new_unittest("viscous mixed layer that includes the mixed layers of the vertical grid", test_ml_bulk), &
    new_unittest("bottom boundary layer with an open boundary uses the interior thicknesses", test_bbl_obc), &
    new_unittest("channel drag with an open boundary does not change distant points", test_channel_obc), &
    new_unittest("cross velocities with open boundaries use the interior side", test_cross_velocity_obc), &
    new_unittest("bottom boundary layer with an open boundary and layer densities", test_bbl_obc_rlay) ]
end subroutine collect_tests

!> Collect the tests that are run without the Boussinesq approximation, in which the layer thicknesses are masses per
!! unit area and the specific volume of the layers sets the heights
subroutine collect_nonbous_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("unstratified quadratic drag gives the rotation limited thickness", test_unstratified), &
    new_unittest("linear drag does not depend on the velocity", test_linear_drag), &
    new_unittest("stratification limits the boundary layer thickness with an equation of state", test_stratified_eos), &
    new_unittest("channel drag on a uniform slope", test_channel_slope), &
    new_unittest("viscous mixed layer from the bulk Richardson number with an equation of state", test_ml_dynamic), &
    new_unittest("top boundary layer under an ice shelf", test_ml_shelf), &
    new_unittest("viscous mixed layer that includes the mixed layers of the vertical grid", test_ml_bulk), &
    new_unittest("bottom boundary layer with an open boundary and layer densities", test_bbl_obc_rlay) ]
end subroutine collect_nonbous_tests

! ----------------------------------------------------------------------------------------------------------------
!  Helpers
! ----------------------------------------------------------------------------------------------------------------

!> Return true if one of the lines of MOM_input text sets the parameter with the given name
logical function sets_param(lines, name)
  character(len=*), intent(in) :: lines(:) !< Lines of MOM_input text
  character(len=*), intent(in) :: name     !< The name of the parameter
  integer :: n ! A line index

  sets_param = .false.
  do n=1,size(lines)
    if (index(adjustl(lines(n)), name//' =') == 1) sets_param = .true.
  enddo
end function sets_param

!> A string with an integer
function to_str(n) result(s)
  integer, intent(in) :: n !< An integer
  character(len=:), allocatable :: s !< The integer in a string
  character(len=12) :: buf ! A buffer for the number

  write(buf, '(i0)') n
  s = trim(buf)
end function to_str

!> Set up a test: open its parameters, initialize the module and allocate the state, with a uniform state without
!! velocity, layers of 100 m, a temperature of 10 degC and salinity of 35 ppt, and all of the porous barrier fractions
!! set to one.  HBBL and KV are set, to 150 m and 1e-4 m2 s-1, unless the test sets them.
subroutine sv_setup(fx, st, name, lines, eos, OBC)
  type(test_fixture_type), intent(inout) :: fx    !< The model setup
  type(sv_state), target,  intent(inout) :: st    !< The state, which is allocated here
  character(len=*),        intent(in)    :: name  !< The name of the test, used for its parameter file
  character(len=*),        intent(in)    :: lines(:) !< Lines of MOM_input text for the test
  logical, optional,       intent(in)    :: eos   !< If false, the thermodynamic state has no equation of state,
                                                  !! so the layer densities are used.  The default is true.
  type(ocean_OBC_type), optional, pointer :: OBC  !< The open boundaries.  If this is present, the fixture was opened
                                                  !! by the caller, with all of the parameters, which includes those
                                                  !! of the open boundaries and the defaults of this routine
  ! Local variables
  character(len=100), allocatable :: all_lines(:) ! The parameters of the test and its defaults
  integer :: isd, ied, jsd, jed, IsdB, IedB, JsdB, JedB, nz

  nullify(st%tv%eqn_of_state, st%tv%p_surf)
  allocate(all_lines(0))
  if (.not.present(OBC)) then
    if (.not.sets_param(lines, 'HBBL')) all_lines = [ all_lines, [ character(len=100) :: 'HBBL = 150.0' ] ]
    if (.not.sets_param(lines, 'KV')) all_lines = [ all_lines, [ character(len=100) :: 'KV = 1.0e-4' ] ]
    all_lines = [ all_lines, [ character(len=100) :: 'EQN_OF_STATE = "LINEAR"', lines ] ]
    call test_fixture_init(fx, name, all_lines)
  endif
  call EOS_init(fx%PF, st%EOS, fx%US)
  call restart_init(fx%PF, st%restart_CS)
  nullify(st%OBC)
  if (present(OBC)) st%OBC => OBC
  call set_visc_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, st%visc, st%CS, st%restart_CS, st%OBC)

  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed ; nz = fx%GV%ke
  IsdB = fx%G%IsdB ; IedB = fx%G%IedB ; JsdB = fx%G%JsdB ; JedB = fx%G%JedB
  allocate(st%u(IsdB:IedB,jsd:jed,nz), source=0.0)
  allocate(st%v(isd:ied,JsdB:JedB,nz), source=0.0)
  allocate(st%h(isd:ied,jsd:jed,nz), source=h_m*fx%GV%m_to_H)
  allocate(st%T(isd:ied,jsd:jed,nz), source=10.0*fx%US%degC_to_C)
  allocate(st%S(isd:ied,jsd:jed,nz), source=35.0*fx%US%ppt_to_S)
  allocate(st%pbv%por_face_areaU(IsdB:IedB,jsd:jed,nz), source=1.0)
  allocate(st%pbv%por_face_areaV(isd:ied,JsdB:JedB,nz), source=1.0)
  allocate(st%pbv%por_layer_widthU(IsdB:IedB,jsd:jed,nz+1), source=1.0)
  allocate(st%pbv%por_layer_widthV(isd:ied,JsdB:JedB,nz+1), source=1.0)
  st%tv%T => st%T ; st%tv%S => st%S
  st%tv%P_Ref = 2.0e7 * fx%US%kg_m3_to_R * fx%US%m_s_to_L_T**2
  if (.not.fx%GV%Boussinesq) then
    ! In non-Boussinesq mode the layer thicknesses are masses per unit area, and the specific volume of the
    ! layers, which gives their heights, is the inverse of the reference density, so that the layers are 100 m thick.
    allocate(st%tv%SpV_avg(isd:ied,jsd:jed,nz), source=1.0 / fx%GV%Rho0)
    st%tv%valid_SpV_halo = 3
  endif
  if (present(eos)) then ; if (.not.eos) return ; endif
  st%tv%eqn_of_state => st%EOS
end subroutine sv_setup

!> Release the module, the state and the parameters of a test
subroutine sv_finish(fx, st)
  type(test_fixture_type), intent(inout) :: fx !< The model setup
  type(sv_state),          intent(inout) :: st !< The state

  call set_visc_end(st%visc, st%CS)
  call restart_end(st%restart_CS)
  deallocate(st%u, st%v, st%h, st%T, st%S)
  if (allocated(st%tv%SpV_avg)) deallocate(st%tv%SpV_avg)
  deallocate(st%pbv%por_face_areaU, st%pbv%por_face_areaV, st%pbv%por_layer_widthU, st%pbv%por_layer_widthV)
  call test_fixture_end(fx)
end subroutine sv_finish

!> Set the velocity to uniform values, in MKS units, in every layer
subroutine set_flow(fx, st, ubar, vbar)
  type(test_fixture_type), intent(in)    :: fx   !< The model setup
  type(sv_state),          intent(inout) :: st   !< The state
  real,                    intent(in)    :: ubar !< The zonal velocity [m s-1]
  real,                    intent(in)    :: vbar !< The meridional velocity [m s-1]

  st%u(:,:,:) = ubar * fx%US%m_s_to_L_T
  st%v(:,:,:) = vbar * fx%US%m_s_to_L_T
end subroutine set_flow

!> Set the temperature of the layers so that each layer is colder, and so denser, than the one above by dT
!! with the linear equation of state, so the density increases by 0.2 dT from one layer to the next.
subroutine set_strat(fx, st, dT)
  type(test_fixture_type), intent(in)    :: fx !< The model setup
  type(sv_state),          intent(inout) :: st !< The state
  real,                    intent(in)    :: dT !< The temperature decrease from one layer to the next [degC]
  integer :: k ! A layer index

  do k=1,fx%GV%ke
    st%T(:,:,k) = (20.0 - dT * real(k-1)) * fx%US%degC_to_C
  enddo
end subroutine set_strat

!> Call the bottom boundary layer calculation
subroutine run_bbl(fx, st)
  type(test_fixture_type), intent(inout) :: fx !< The model setup
  type(sv_state),          intent(inout) :: st !< The state

  call set_viscous_BBL(st%u, st%v, st%h, st%tv, st%visc, fx%G, fx%GV, fx%US, st%CS, st%pbv)
end subroutine run_bbl

!> The reference density of the model [kg m-3]
real function rho0_mks(fx)
  type(test_fixture_type), intent(in) :: fx !< The model setup

  rho0_mks = fx%GV%Rho0 * fx%US%R_to_kg_m3
end function rho0_mks

!> The gravitational acceleration [m s-2]
real function g_mks(fx)
  type(test_fixture_type), intent(in) :: fx !< The model setup

  g_mks = fx%GV%g_Earth_Z_T2 * (fx%US%Z_to_m * fx%US%s_to_T**2)
end function g_mks

!> The square of the friction velocity at which the stratification limit is evaluated, which is
!! 400 rho0 u*^2 / g, in units of the product of a density and a thickness [kg m-2]
real function ustarsq_mks(fx, ustar)
  type(test_fixture_type), intent(in) :: fx    !< The model setup
  real,                    intent(in) :: ustar !< The friction velocity [m s-1]

  ustarsq_mks = 400.0 * rho0_mks(fx) * ustar**2 / g_mks(fx)
end function ustarsq_mks

!> The thickness of the bottom layer that is mixed by the stratification limit, with the layers of a column that
!! is stratified so that the density increases by the same amount from each layer to the next [m].  Entraining the
!! layer that is m layers above the bottom takes dR H (m + 1) (m + 2) / 2, so each layer is entrained in full,
!! until the next one needs more than the available energy, in which part of it is entrained, in proportion to the
!! square root of the ratio of the energy that is left to what the layer needs.
real function strat_thickness(dRH, nz, thresh)
  real,    intent(in) :: dRH    !< The density increase from layer to layer times the layer thickness [kg m-2]
  integer, intent(in) :: nz     !< The number of layers
  real,    intent(in) :: thresh !< The energy available, 400 rho0 u*^2 / g [kg m-2]
  real :: oldfn, Dfn ! The energy to entrain the layers so far, and the extra energy for another layer [kg m-2]
  integer :: m ! The number of layers that have been entrained

  strat_thickness = 0.0
  do m=0,nz-2
    oldfn = dRH * 0.5 * real(m * (m+1))
    if (oldfn >= thresh) return
    Dfn = dRH * real(m+1)
    if (oldfn + Dfn <= thresh) then
      strat_thickness = strat_thickness + h_m
    else
      strat_thickness = strat_thickness + h_m * sqrt((thresh - oldfn) / Dfn)
      return
    endif
  enddo
  ! Every layer but the top one has been entrained, and the top layer is included if the energy suffices.
  if (dRH * 0.5 * real((nz-1) * nz) < thresh) strat_thickness = strat_thickness + h_m
end function strat_thickness

!> The thickness of the bottom boundary layer from the stratification limited thickness and the friction velocity
!! [m], from h = h_N / (1/2 + sqrt(1/4 + (2 f h_N / u*)**2)), not less than the minimum thickness
real function bbl_formula(hN, ustar, bbl_min)
  real, intent(in) :: hN      !< The stratification limited thickness [m]
  real, intent(in) :: ustar   !< The friction velocity [m s-1]
  real, intent(in) :: bbl_min !< The minimum thickness [m]

  bbl_formula = max(bbl_min, hN / (0.5 + sqrt(0.25 + (2.0 * f_cor * hN / ustar)**2)))
end function bbl_formula

!> Check the thickness and viscosity of the bottom boundary layer at every open velocity point, which are expected
!! to be the same at all of them, and that they are zero at the closed meridional faces at the walls
subroutine check_bbl_uniform(error, fx, st, bbl, kv, label, rel)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  type(test_fixture_type), intent(in) :: fx    !< The model setup
  type(sv_state),          intent(in) :: st    !< The state
  real,                    intent(in) :: bbl   !< The expected thickness [m]
  real,                    intent(in) :: kv    !< The expected viscosity [m2 s-1]
  character(len=*),        intent(in) :: label !< A description of the case
  real,                    intent(in) :: rel   !< The tolerance relative to the expected values [nondim]
  integer :: i, j ! Horizontal indices

  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc-1,fx%G%iec
    call check_real(error, st%visc%bbl_thick_u(i,j) * fx%US%Z_to_m, bbl, thr=rel*bbl, &
                    more=label//": u-point thickness at "//to_str(i)//","//to_str(j))
    call check_real(error, st%visc%Kv_bbl_u(i,j) * fx%GV%HZ_T_to_m2_s, kv, thr=rel*kv, &
                    more=label//": u-point viscosity at "//to_str(i)//","//to_str(j))
  enddo ; enddo
  do j=fx%G%jsc,fx%G%jec-1 ; do i=fx%G%isc,fx%G%iec
    call check_real(error, st%visc%bbl_thick_v(i,j) * fx%US%Z_to_m, bbl, thr=rel*bbl, &
                    more=label//": v-point thickness at "//to_str(i)//","//to_str(j))
    call check_real(error, st%visc%Kv_bbl_v(i,j) * fx%GV%HZ_T_to_m2_s, kv, thr=rel*kv, &
                    more=label//": v-point viscosity at "//to_str(i)//","//to_str(j))
  enddo ; enddo
  do i=fx%G%isc,fx%G%iec
    call check_real(error, st%visc%bbl_thick_v(i,fx%G%jsc-1), 0.0, thr=0.0, &
                    more=label//": no thickness at the closed southern wall at "//to_str(i))
    call check_real(error, st%visc%Kv_bbl_v(i,fx%G%jec), 0.0, thr=0.0, &
                    more=label//": no viscosity at the closed northern wall at "//to_str(i))
  enddo
end subroutine check_bbl_uniform

! ----------------------------------------------------------------------------------------------------------------
!  Initialization
! ----------------------------------------------------------------------------------------------------------------

!> Check the default values of the parameters, in MKS units
subroutine test_init_defaults(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(sv_state), target :: st ! The state of the test

  call sv_setup(fx, st, "sv_defaults", [character(len=60) ::])
  call check(error, st%CS%initialized, .true., more="the control structure is marked as initialized")
  call check(error, associated(st%CS%diag), .true., more="the diagnostic handle is stored")
  call check(error, st%CS%bottomdraglaw, .true., more="default BOTTOMDRAGLAW")
  call check(error, st%CS%linear_drag, .false., more="default LINEAR_DRAG")
  call check(error, st%CS%Channel_drag, .false., more="default CHANNEL_DRAG")
  call check(error, st%CS%body_force_drag, .false., more="default DRAG_AS_BODY_FORCE")
  call check(error, st%CS%dynamic_viscous_ML, .false., more="default DYNAMIC_VISCOUS_ML")
  call check(error, st%CS%BBL_use_EOS, .true., more="BBL_USE_EOS follows USE_EOS")
  call check(error, st%CS%bottomdragmap, .false., more="default CDRAG_MAP")
  call check(error, st%CS%BBL_use_tidal_bg, .false., more="default BBL_USE_TIDAL_BG")
  call check(error, st%CS%correct_BBL_bounds, .false., more="default CORRECT_BBL_BOUNDS")
  call check(error, st%CS%RiNo_mix, .false., more="no Richardson number mixing without kappa shear")
  call check(error, st%CS%debug, .false., more="default DEBUG")
  call check(error, st%CS%answer_date, 20260703, more="default SET_VISC_ANSWER_DATE")
  call check_real(error, st%CS%cdrag, cdrag, more="default CDRAG")
  call check_real(error, st%CS%drag_bg_vel * fx%US%L_T_to_m_s, 0.0, more="default DRAG_BG_VEL [m s-1]")
  call check_real(error, st%CS%BBL_thick_min * fx%US%Z_to_m, 0.0, more="default BBL_THICK_MIN [m]")
  call check_real(error, st%CS%dz_bbl * fx%US%Z_to_m, 150.0, more="HBBL [m]")
  call check_real(error, st%CS%Hbbl * fx%GV%H_to_m, 150.0, more="HBBL in thickness units [m]")
  call check_real(error, st%CS%Htbl_shelf * fx%GV%H_to_m, 150.0, more="HTBL_SHELF follows HBBL [m]")
  call check_real(error, st%CS%Htbl_shelf_min * fx%US%Z_to_m, 0.0, more="HTBL_SHELF_MIN follows BBL_THICK_MIN [m]")
  call check_real(error, st%CS%Kv_BBL_min * fx%GV%HZ_T_to_m2_s, kv_ref, thr=1.0e-17, more="KV_BBL_MIN follows KV")
  call check_real(error, st%CS%Kv_TBL_min * fx%GV%HZ_T_to_m2_s, kv_ref, thr=1.0e-17, more="KV_TBL_MIN follows KV")
  call check_real(error, st%CS%Chan_drag_max_vol * fx%US%Z_to_m, -1.0, more="no limit on the channel drag volume")
  call check(error, allocated(st%visc%bbl_thick_u) .and. allocated(st%visc%bbl_thick_v), .true., &
             more="the thicknesses of the bottom boundary layer are allocated")
  call check(error, allocated(st%visc%Kv_bbl_u) .and. allocated(st%visc%Kv_bbl_v), .true., &
             more="the viscosities of the bottom boundary layer are allocated")
  call check(error, allocated(st%visc%ustar_BBL) .and. allocated(st%visc%BBL_meanKE_loss) .and. &
             allocated(st%visc%BBL_meanKE_loss_sqrtCd), .true., &
                 more="the friction velocity and energy loss are allocated")
  call check(error, allocated(st%visc%Ray_u) .or. allocated(st%visc%Ray_v), .false., &
             more="there is no Rayleigh drag without channel drag or a body force")
  call check(error, allocated(st%visc%nkml_visc_u) .or. allocated(st%visc%nkml_visc_v), .false., &
             more="there is no viscous mixed layer by default")
  call sv_finish(fx, st)
end subroutine test_init_defaults

!> Check that the parameters are read, with the scaling of their units
subroutine test_init_overrides(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(sv_state), target :: st ! The state of the test

  call sv_setup(fx, st, "sv_overrides", [character(len=60) :: &
      'HBBL = 80.0', 'CDRAG = 0.002', 'DRAG_BG_VEL = 0.05', 'BBL_THICK_MIN = 2.0', 'HTBL_SHELF = 30.0', &
      'HTBL_SHELF_MIN = 1.5', 'KV = 3.0e-4', 'KV_BBL_MIN = 5.0e-4', 'KV_TBL_MIN = 6.0e-4', &
      'CORRECT_BBL_BOUNDS = True', 'LINEAR_DRAG = True', 'BBL_USE_EOS = False', 'DEBUG = True', &
      'SET_VISC_ANSWER_DATE = 20190601', 'CHANNEL_DRAG = True', 'CHANNEL_DRAG_SHELFBREAK_DEPTH = 200.0', &
      'SMAG_CONST_CHANNEL = 0.2', 'TRIG_CHANNEL_DRAG_WIDTHS = False', 'CHANNEL_DRAG_MAX_BBL_THICK = 40.0', &
      'DYNAMIC_VISCOUS_ML = True', 'BULK_RI_ML_VISC = 0.6', 'TKE_DECAY_VISC = 1.5', 'ML_OMEGA_FRAC = 0.25', &
      'OMEGA = 6.0e-5'])
  call check_real(error, st%CS%dz_bbl * fx%US%Z_to_m, 80.0, more="HBBL [m]")
  call check_real(error, st%CS%Hbbl * fx%GV%H_to_m, 80.0, more="HBBL in thickness units [m]")
  call check_real(error, st%CS%cdrag, 0.002, more="CDRAG")
  call check_real(error, st%CS%drag_bg_vel * fx%US%L_T_to_m_s, 0.05, more="DRAG_BG_VEL [m s-1]")
  call check_real(error, st%CS%BBL_thick_min * fx%US%Z_to_m, 2.0, more="BBL_THICK_MIN [m]")
  call check_real(error, st%CS%Htbl_shelf * fx%GV%H_to_m, 30.0, more="HTBL_SHELF [m]")
  call check_real(error, st%CS%Htbl_shelf_min * fx%US%Z_to_m, 1.5, more="HTBL_SHELF_MIN [m]")
  call check_real(error, st%CS%Kv_BBL_min * fx%GV%HZ_T_to_m2_s, 5.0e-4, thr=1.0e-17, more="KV_BBL_MIN [m2 s-1]")
  call check_real(error, st%CS%Kv_TBL_min * fx%GV%HZ_T_to_m2_s, 6.0e-4, thr=1.0e-17, more="KV_TBL_MIN [m2 s-1]")
  call check(error, st%CS%correct_BBL_bounds, .true., more="CORRECT_BBL_BOUNDS")
  call check(error, st%CS%linear_drag, .true., more="LINEAR_DRAG")
  call check(error, st%CS%BBL_use_EOS, .false., more="BBL_USE_EOS")
  call check(error, st%CS%debug, .true., more="DEBUG")
  call check(error, st%CS%answer_date, 20190601, more="SET_VISC_ANSWER_DATE")
  call check(error, st%CS%Channel_drag, .true., more="CHANNEL_DRAG")
  call check_real(error, st%CS%c_Smag, 0.2, more="SMAG_CONST_CHANNEL")
  call check(error, st%CS%concave_trigonometric_L, .false., more="TRIG_CHANNEL_DRAG_WIDTHS")
  call check_real(error, st%CS%Chan_drag_max_vol * fx%US%Z_to_m, 40.0, more="CHANNEL_DRAG_MAX_BBL_THICK [m]")
  call check_real(error, st%CS%channel_break_depth * fx%US%Z_to_m, 200.0 - fx%G%Z_ref * fx%US%Z_to_m, &
                  more="the shelf break depth is relative to the reference depth [m]")
  call check(error, st%CS%dynamic_viscous_ML, .true., more="DYNAMIC_VISCOUS_ML")
  call check_real(error, st%CS%bulk_Ri_ML, 0.6, more="BULK_RI_ML_VISC")
  call check_real(error, st%CS%TKE_decay, 1.5, more="TKE_DECAY_VISC")
  call check_real(error, st%CS%omega_frac, 0.25, more="ML_OMEGA_FRAC")
  call check_real(error, st%CS%omega * fx%US%s_to_T, 6.0e-5, thr=1.0e-16, more="OMEGA [s-1]")
  call check_real(error, st%CS%ustar_min * fx%GV%H_to_m * fx%US%s_to_T, &
                  2.0e-4 * 6.0e-5 * (fx%GV%Angstrom_m + fx%GV%H_subroundoff * fx%GV%H_to_m), thr=1.0e-30, &
                  more="the minimum friction velocity is 2e-4 OMEGA times a tiny thickness [m s-1]")
  call check_real(error, st%CS%Chan_drag_max_vol * fx%US%Z_to_m, 40.0, more="channel drag volume is limited")
  call check(error, allocated(st%visc%Ray_u) .and. allocated(st%visc%Ray_v), .true., &
             more="Rayleigh drag is allocated with channel drag")
  call check(error, size(st%visc%Ray_u, 3), fx%GV%ke, more="Rayleigh drag has a value in each layer")
  call check(error, allocated(st%visc%nkml_visc_u) .and. allocated(st%visc%nkml_visc_v), .true., &
             more="the number of viscous mixed layers is allocated")
  call sv_finish(fx, st)
  call check(error, allocated(st%visc%bbl_thick_u) .or. allocated(st%visc%Kv_bbl_v) .or. allocated(st%visc%Ray_u) &
             .or. allocated(st%visc%nkml_visc_v) .or. allocated(st%visc%ustar_BBL), .false., &
             more="set_visc_end deallocates the arrays of the visc type")
end subroutine test_init_overrides

! ----------------------------------------------------------------------------------------------------------------
!  Bottom boundary layer with a uniform flow
! ----------------------------------------------------------------------------------------------------------------

!> With no velocity and no background velocity, the friction velocity is zero, so the boundary layer thickness is the
!! minimum thickness, BBL_THICK_MIN, and the viscosity is the minimum viscosity.  The closed meridional faces
!! at the walls are not set.
subroutine test_zero_flow(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(sv_state), target :: st ! The state of the test

  call sv_setup(fx, st, "sv_zero_flow", [character(len=60) :: 'BBL_THICK_MIN = 7.0'])
  call run_bbl(fx, st)
  call check_bbl_uniform(error, fx, st, 7.0, kv_ref, "zero flow", 1.0e-12)
  call sv_finish(fx, st)

  call sv_setup(fx, st, "sv_zero_flow0", [character(len=60) ::])
  call run_bbl(fx, st)
  call check_bbl_uniform(error, fx, st, 0.0, kv_ref, "zero flow and no minimum thickness", 0.0)
  call sv_finish(fx, st)
end subroutine test_zero_flow

!> In an unstratified column, the whole depth is the stratification limited layer.  For flow in the zonal direction,
!! the meridional direction and a diagonal flow, with a background velocity that is added in quadrature, the
!! friction velocity is the square root of the drag coefficient times the root mean square velocity, and the
!! thickness is the rotation limited one, which is less than u* / (2 f) and than the depth.  The viscosity is
!! cdrag U_rms times the thickness.  The same is found with an equation of state and with layer densities.
subroutine test_unstratified(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(sv_state), target :: st ! The state of the test
  real, parameter :: ubg = 0.02 ! The background velocity [m s-1]
  real :: uvel(3), vvel(3) ! The velocity components of the cases [m s-1]
  real :: ustar, bbl ! The expected friction velocity [m s-1] and boundary layer thickness [m]
  integer :: n, ieos ! A case and equation of state index

  uvel = [0.3, 0.0, 0.3] ; vvel = [0.0, 0.3, 0.4]
  do ieos=1,2
    call sv_setup(fx, st, "sv_unstrat"//to_str(ieos), [character(len=60) :: 'DRAG_BG_VEL = 0.02'], eos=(ieos==1))
    do n=1,3
      call set_flow(fx, st, uvel(n), vvel(n))
      call run_bbl(fx, st)
      ustar = sqrt(cdrag * (uvel(n)**2 + vvel(n)**2 + ubg**2))
      bbl = bbl_formula(5.0 * h_m, ustar, 0.0)
      call check_bbl_uniform(error, fx, st, bbl, ustar * sqrt(cdrag) * bbl, "unstratified case "//to_str(n) &
                             //" eos "//to_str(ieos), 1.0e-9)
      call check(error, bbl < ustar / (2.0 * f_cor), .true., &
                 more="the thickness is less than the rotation limit u*/(2f) for case "//to_str(n))
    enddo
    call sv_finish(fx, st)
  enddo
end subroutine test_unstratified

!> With a linear drag law the friction velocity is sqrt(Cd) U_bg whatever the velocity is, so the results are the same
!! for a flow of 0 and of 1 m/s, and the viscosity is Cd U_bg h.  This is so with and without an equation of state.
subroutine test_linear_drag(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(sv_state), target :: st ! The state of the test
  real, parameter :: ubg = 0.05 ! The background velocity [m s-1]
  real :: ustar, bbl ! The expected friction velocity [m s-1] and boundary layer thickness [m]
  integer :: n, ieos ! A flow case and an equation of state index
  real :: ubar ! The flow speed [m s-1]

  ustar = sqrt(cdrag) * ubg
  bbl = bbl_formula(5.0 * h_m, ustar, 0.0)
  do ieos=1,2
    call sv_setup(fx, st, "sv_linear"//to_str(ieos), [character(len=60) :: 'LINEAR_DRAG = True', &
                  'DRAG_BG_VEL = 0.05'], eos=(ieos==1))
    do n=1,2
      ubar = real(n-1)
      call set_flow(fx, st, ubar, 0.5*ubar)
      call run_bbl(fx, st)
      call check_bbl_uniform(error, fx, st, bbl, cdrag * ubg * bbl, "linear drag, flow "//to_str(n-1)// &
                             " eos "//to_str(ieos), 1.0e-9)
    enddo
    call sv_finish(fx, st)
  enddo
end subroutine test_linear_drag

!> In a column in which each layer is 0.5 degC colder than the one above, so that the density increases by 0.1 kg m-3
!! from layer to layer, the stratification limited thickness is found from the energy criterion, and the layer is
!! thinner than in the unstratified column.
subroutine test_stratified_eos(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(sv_state), target :: st ! The state of the test
  real, parameter :: ubg = 0.1, ubar = 0.5, dT = 0.5 ! The background and mean velocities [m s-1] and layer
                                                     ! temperature step [degC]
  real :: ustar, hN, bbl ! The expected friction velocity [m s-1], stratified thickness and boundary layer thickness [m]
  real :: thresh ! The energy available for mixing [kg m-2]

  call sv_setup(fx, st, "sv_strat_eos", [character(len=60) :: 'DRAG_BG_VEL = 0.1'])
  call set_strat(fx, st, dT)
  call set_flow(fx, st, ubar, 0.0)
  call run_bbl(fx, st)
  ustar = sqrt(cdrag * (ubar**2 + ubg**2))
  thresh = ustarsq_mks(fx, ustar)
  hN = strat_thickness(-drho_dT * dT * h_m, fx%GV%ke, thresh)
  bbl = bbl_formula(hN, ustar, 0.0)
  call check(error, (hN > 2.0 * h_m) .and. (hN < 3.0 * h_m), .true., &
      more="the case entrains two layers and part of a third")
  call check_bbl_uniform(error, fx, st, bbl, sqrt(cdrag) * ustar * bbl, "stratified with an equation of state", 1.0e-9)
  call check(error, bbl < bbl_formula(5.0 * h_m, ustar, 0.0), .true., more="stratification reduces the thickness")
  call sv_finish(fx, st)
end subroutine test_stratified_eos

!> The same stratified column as in the equation of state case, but using the layer target densities of the vertical
!! grid, which are changed for the test, give the same boundary layer thickness.
subroutine test_stratified_rlay(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(sv_state), target :: st ! The state of the test
  real, parameter :: ubg = 0.1, ubar = 0.5, dR = 0.1 ! The background and mean velocities [m s-1] and layer density
                                                     ! step [kg m-3]
  real :: ustar, hN, bbl ! The expected friction velocity [m s-1], stratified thickness and boundary layer thickness [m]
  integer :: k ! A layer index

  call sv_setup(fx, st, "sv_strat_rlay", [character(len=60) :: 'DRAG_BG_VEL = 0.1'], eos=.false.)
  allocate(st%Rlay_save(fx%GV%ke), source=fx%GV%Rlay(:))
  do k=1,fx%GV%ke
    fx%GV%Rlay(k) = (1030.0 + dR * real(k)) * fx%US%kg_m3_to_R
  enddo
  call set_flow(fx, st, ubar, 0.0)
  call run_bbl(fx, st)
  ustar = sqrt(cdrag * (ubar**2 + ubg**2))
  hN = strat_thickness(dR * h_m, fx%GV%ke, ustarsq_mks(fx, ustar))
  bbl = bbl_formula(hN, ustar, 0.0)
  call check_bbl_uniform(error, fx, st, bbl, sqrt(cdrag) * ustar * bbl, "stratified with layer densities", 1.0e-9)
  fx%GV%Rlay(:) = st%Rlay_save(:)
  deallocate(st%Rlay_save)
  call sv_finish(fx, st)
end subroutine test_stratified_rlay


!> The mean velocity magnitude that sets the friction velocity is a thickness weighted mean over the bottom HBBL.  In a
!! column in which the velocity is 0.4 m/s in the bottom layer, 0.2 m/s in the one above and 0.1 m/s above that, the
!! mean over 150 m is the mean of sqrt(u**2 + ubg**2) with weights of 100 m and 50 m, and over 50 m it is that of
!! the bottom layer alone, and over a thickness that exceeds the column it is the mean over all of the layers.
subroutine test_hbbl_profile(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(sv_state), target :: st ! The state of the test
  real, parameter :: ubg = 0.05 ! The background velocity [m s-1]
  real :: uprof(5) ! The velocity in each layer, from the top [m s-1]
  real :: hb(3) ! The values of HBBL [m]
  real :: mag(5) ! The velocity magnitude in each layer [m s-1]
  real :: wt, wtot, usum, ustar, bbl ! A layer weight, the total weight and weighted sum [m], friction velocity [m s-1]
                                     ! and thickness [m]
  integer :: n, k ! A case and layer index

  uprof = [0.1, 0.1, 0.1, 0.2, 0.4] ; hb = [50.0, 150.0, 1000.0]
  mag(:) = sqrt(uprof(:)**2 + ubg**2)
  do n=1,3
    call sv_setup(fx, st, "sv_hbbl"//to_str(n), [character(len=60) :: 'DRAG_BG_VEL = 0.05', &
                  'HBBL = '//to_str(int(hb(n)))//'.0'])
    do k=1,fx%GV%ke
      st%u(:,:,k) = uprof(k) * fx%US%m_s_to_L_T
    enddo
    call run_bbl(fx, st)
    wtot = 0.0 ; usum = 0.0
    do k=fx%GV%ke,1,-1
      wt = max(0.0, min(h_m, hb(n) - wtot))
      usum = usum + wt * mag(k) ; wtot = wtot + wt
    enddo
    ustar = sqrt(cdrag) * usum / wtot
    bbl = bbl_formula(5.0 * h_m, ustar, 0.0)
    call check_bbl_uniform(error, fx, st, bbl, sqrt(cdrag) * ustar * bbl, "HBBL = "//to_str(int(hb(n))), 1.0e-9)
    call sv_finish(fx, st)
  enddo
end subroutine test_hbbl_profile

!> If the flow is from a thin layer to a thick one, the thickness at the velocity point is the harmonic mean of the
!! thicknesses on either side, which is biased to the thinner layer, and otherwise it is the arithmetic mean.  In
!! columns that are alternately 100 m and 200 m thick, that is 133.3 m for a velocity that points from the thin to
!! the thick column and 150 m for a velocity that points from the thick to the thin one, so for an unstratified
!! column the thickness of the boundary layer is that of the formula with 5 of these thicknesses.  At v-points the
!! thicknesses to the south and the north are equal, so the thickness is that of the column.
subroutine test_upwind_thickness(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(sv_state), target :: st ! The state of the test
  real, parameter :: ubg = 0.02, ubar = 0.3 ! The background velocity and the speed of the flow [m s-1]
  real :: hl, hr, hv, ustar, bbl, hcol ! The thicknesses to the west and east [m], at the point [m], the friction
                                       ! velocity [m s-1], expected thickness [m] and column thickness [m]
  integer :: i, j, k, n ! Indices
  real :: sgn ! The direction of the flow [nondim]

  ustar = sqrt(cdrag * (ubar**2 + ubg**2))
  do n=1,2
    sgn = merge(1.0, -1.0, n==1)
    call sv_setup(fx, st, "sv_upwind"//to_str(n), [character(len=60) :: 'DRAG_BG_VEL = 0.02', 'HBBL = 2000.0'])
    do k=1,fx%GV%ke ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
      st%h(i,j,k) = merge(100.0, 200.0, mod(i,2)==0) * fx%GV%m_to_H
    enddo ; enddo ; enddo
    call set_flow(fx, st, sgn*ubar, 0.0)
    call run_bbl(fx, st)
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc-1,fx%G%iec
      hl = merge(100.0, 200.0, mod(i,2)==0) ; hr = merge(100.0, 200.0, mod(i+1,2)==0)
      if (sgn * (hr - hl) >= 0.0) then
        hv = 2.0 * hl * hr / (hl + hr)
      else
        hv = 0.5 * (hl + hr)
      endif
      bbl = bbl_formula(5.0 * hv, ustar, 0.0)
      call check_real(error, st%visc%bbl_thick_u(i,j) * fx%US%Z_to_m, bbl, thr=1.0e-9*bbl, &
                      more="upwind-biased thickness at u-point "//to_str(i)//","//to_str(j)//" flow "//to_str(n))
    enddo ; enddo
    do j=fx%G%jsc,fx%G%jec-1 ; do i=fx%G%isc,fx%G%iec
      hcol = merge(100.0, 200.0, mod(i,2)==0)
      bbl = bbl_formula(5.0 * hcol, ustar, 0.0)
      call check_real(error, st%visc%bbl_thick_v(i,j) * fx%US%Z_to_m, bbl, thr=1.0e-9*bbl, &
                      more="thickness at v-point "//to_str(i)//","//to_str(j)//" flow "//to_str(n))
    enddo ; enddo
    call sv_finish(fx, st)
  enddo
end subroutine test_upwind_thickness

!> BBL_THICK_MIN is a lower bound on the thickness whether or not there is a background velocity, which are separate
!! branches of the calculation.  A minimum above the natural thickness gives the minimum, and one below it does not
!! change the thickness.
subroutine test_bbl_thick_min(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(sv_state), target :: st ! The state of the test
  real :: ubg(2), bmin(2) ! The background velocity [m s-1] and the minimum thickness [m] in two cases
  real :: ustar, bbl ! The expected friction velocity [m s-1] and boundary layer thickness [m]
  integer :: n, m ! Case indices

  ubg = [0.0, 0.01] ; bmin = [100.0, 1.0]
  do n=1,2 ; do m=1,2
    call sv_setup(fx, st, "sv_bblmin"//to_str(n)//to_str(m), [character(len=60) :: &
                  'DRAG_BG_VEL = '//merge('0.0 ', '0.01', n==1), 'BBL_THICK_MIN = '//merge('100.0', '1.0  ', m==1)])
    call set_flow(fx, st, 0.3, 0.0)
    call run_bbl(fx, st)
    ustar = sqrt(cdrag * (0.3**2 + ubg(n)**2))
    bbl = bbl_formula(5.0 * h_m, ustar, bmin(m))
    call check(error, (m == 2) .eqv. (bbl > bmin(m)), .true., &
        more="the minimum is above the natural thickness only for m = 1")
    call check_bbl_uniform(error, fx, st, bbl, sqrt(cdrag) * ustar * bbl, "minimum thickness case "// &
                           to_str(n)//to_str(m), 1.0e-9)
    call sv_finish(fx, st)
  enddo ; enddo
end subroutine test_bbl_thick_min

!> With CORRECT_BBL_BOUNDS, if the stress implies a viscosity less than the minimum viscosity, then the viscosity is
!! set to the minimum and the thickness is made consistent with it, as KV_BBL_MIN / (sqrt(Cd) u*) = KV_BBL_MIN /
!! (Cd U_rms), and without a velocity it is the huge upper bound on the thickness, the radius of the Earth.  Without
!! the correction the thickness is the natural one, and the viscosity is the minimum.
subroutine test_correct_bounds(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(sv_state), target :: st ! The state of the test
  real :: ustar, bbl ! The expected friction velocity [m s-1] and boundary layer thickness [m]

  ustar = sqrt(cdrag) * 0.1
  call sv_setup(fx, st, "sv_correct1", [character(len=60) :: 'KV_BBL_MIN = 1.0', 'CORRECT_BBL_BOUNDS = True'])
  call set_flow(fx, st, 0.1, 0.0)
  call run_bbl(fx, st)
  call check_bbl_uniform(error, fx, st, 1.0 / (cdrag * 0.1), 1.0, "corrected bounds with a flow", 1.0e-9)
  call set_flow(fx, st, 0.0, 0.0)
  call run_bbl(fx, st)
  call check_bbl_uniform(error, fx, st, fx%G%Rad_Earth_L * fx%US%L_to_m, 1.0, "corrected bounds without a flow", 1.0e-9)
  call sv_finish(fx, st)

  call sv_setup(fx, st, "sv_correct2", [character(len=60) :: 'KV_BBL_MIN = 1.0'])
  call set_flow(fx, st, 0.1, 0.0)
  call run_bbl(fx, st)
  bbl = bbl_formula(5.0 * h_m, ustar, 0.0)
  call check_bbl_uniform(error, fx, st, bbl, 1.0, "uncorrected bounds", 1.0e-9)
  call check(error, sqrt(cdrag) * ustar * bbl < 1.0, .true., more="the natural viscosity is less than the minimum")
  call sv_finish(fx, st)

  call sv_setup(fx, st, "sv_correct3", [character(len=60) :: 'KV_BBL_MIN = 1.0e-5', 'CORRECT_BBL_BOUNDS = True'])
  call set_flow(fx, st, 0.1, 0.0)
  call run_bbl(fx, st)
  call check_bbl_uniform(error, fx, st, bbl, sqrt(cdrag) * ustar * bbl, "a natural viscosity above the minimum", 1.0e-9)
  call sv_finish(fx, st)
end subroutine test_correct_bounds

!> With the drag as a body force, the thickness is HBBL, the viscosity is the minimum viscosity and the drag is a
!! Rayleigh drag velocity applied over the bottom HBBL, which is Cd U_rms for the whole of the layers that are in
!! the drag layer, in proportion to the thickness of each in the bottom 150 m, 100 m for the bottom layer and 50 m
!! for the one above, so the sum of the drag velocities of the layers is Cd U_rms.
subroutine test_body_force(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(sv_state), target :: st ! The state of the test
  real, parameter :: ubg = 0.02 ! The background velocity [m s-1]
  real :: urms ! The root mean square velocity [m s-1]
  real :: ray(5) ! The expected Rayleigh drag velocity in each layer, from the top [m s-1]
  integer :: i, j, k ! Indices

  call sv_setup(fx, st, "sv_bodyforce", [character(len=60) :: 'DRAG_AS_BODY_FORCE = True', 'DRAG_BG_VEL = 0.02'])
  call check(error, allocated(st%visc%Ray_u) .and. allocated(st%visc%Ray_v), .true., &
      more="the Rayleigh drag is allocated")
  call set_flow(fx, st, 0.3, 0.4)
  call run_bbl(fx, st)
  urms = sqrt(0.3**2 + 0.4**2 + ubg**2)
  ray(:) = 0.0 ; ray(5) = cdrag * urms * (100.0 / 150.0) ; ray(4) = cdrag * urms * (50.0 / 150.0)
  call check_bbl_uniform(error, fx, st, 150.0, kv_ref, "body force", 1.0e-9)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc-1,fx%G%iec
    call check_real_array(error, [(st%visc%Ray_u(i,j,k) * fx%GV%H_to_m * fx%US%s_to_T, k=1,5)], ray, thr=1.0e-12, &
                          more="Rayleigh drag at u-point "//to_str(i)//","//to_str(j))
  enddo ; enddo
  do j=fx%G%jsc,fx%G%jec-1 ; do i=fx%G%isc,fx%G%iec
    call check_real_array(error, [(st%visc%Ray_v(i,j,k) * fx%GV%H_to_m * fx%US%s_to_T, k=1,5)], ray, thr=1.0e-12, &
                          more="Rayleigh drag at v-point "//to_str(i)//","//to_str(j))
  enddo ; enddo
  call check_real(error, sum(ray), cdrag * urms, thr=1.0e-12, more="the drag velocities add up to Cd U_rms")
  call sv_finish(fx, st)
end subroutine test_body_force

!> If the Richardson number dependent mixing of the kappa shear scheme is used, then it sets the vertical extent of the
!! mixing, and the thickness of the boundary layer is limited to half of HBBL, 75 m, which a strong flow in an
!! unstratified column exceeds.
subroutine test_rino_cap(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(sv_state), target :: st ! The state of the test
  real :: ustar ! The friction velocity [m s-1]

  call sv_setup(fx, st, "sv_rino", [character(len=60) :: 'USE_JACKSON_PARAM = True'])
  call check(error, st%CS%RiNo_mix, .true., more="kappa shear sets the Richardson number mixing flag")
  call set_flow(fx, st, 10.0, 0.0)
  call run_bbl(fx, st)
  ustar = sqrt(cdrag) * 10.0
  call check(error, bbl_formula(5.0 * h_m, ustar, 0.0) > 75.0, .true., more="the natural thickness exceeds 75 m")
  call check_bbl_uniform(error, fx, st, 75.0, sqrt(cdrag) * ustar * 75.0, "capped thickness", 1.0e-9)
  call set_flow(fx, st, 0.1, 0.0)
  call run_bbl(fx, st)
  ustar = sqrt(cdrag) * 0.1
  call check_bbl_uniform(error, fx, st, bbl_formula(5.0 * h_m, ustar, 0.0), sqrt(cdrag) * ustar * &
                         bbl_formula(5.0 * h_m, ustar, 0.0), "a thickness below the cap is unchanged", 1.0e-9)
  call sv_finish(fx, st)
end subroutine test_rino_cap

!> Velocity points on closed faces are skipped, so they keep their initial value of zero, and the other points do not
!! depend on them, in this case because the velocity is uniform and the neighbors of the closed points are open.
subroutine test_closed_faces(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(sv_state), target :: st ! The state of the test
  real :: ustar, bbl ! The friction velocity [m s-1] and boundary layer thickness [m]
  real :: mu_save, mv_save ! The saved masks of the grid [nondim]
  integer :: iu, ju, iv, jv ! The closed points

  call sv_setup(fx, st, "sv_closed", [character(len=60) :: 'DRAG_BG_VEL = 0.02'])
  call set_flow(fx, st, 0.3, 0.2)
  iu = fx%G%isc + 1 ; ju = fx%G%jsc + 2 ; iv = fx%G%isc + 3 ; jv = fx%G%jsc + 3
  mu_save = fx%G%mask2dCu(iu,ju) ; mv_save = fx%G%mask2dCv(iv,jv)
  fx%G%mask2dCu(iu,ju) = 0.0 ; fx%G%mask2dCv(iv,jv) = 0.0
  call run_bbl(fx, st)
  fx%G%mask2dCu(iu,ju) = mu_save ; fx%G%mask2dCv(iv,jv) = mv_save
  call check_real(error, st%visc%bbl_thick_u(iu,ju), 0.0, thr=0.0, more="no thickness at the closed u-point")
  call check_real(error, st%visc%Kv_bbl_u(iu,ju), 0.0, thr=0.0, more="no viscosity at the closed u-point")
  call check_real(error, st%visc%bbl_thick_v(iv,jv), 0.0, thr=0.0, more="no thickness at the closed v-point")
  call check_real(error, st%visc%Kv_bbl_v(iv,jv), 0.0, thr=0.0, more="no viscosity at the closed v-point")
  ustar = sqrt(cdrag * (0.3**2 + 0.2**2 + 0.02**2))
  bbl = bbl_formula(5.0 * h_m, ustar, 0.0)
  call check_real(error, st%visc%bbl_thick_u(iu+1,ju) * fx%US%Z_to_m, bbl, thr=1.0e-9*bbl, &
                  more="the neighboring u-point is set")
  call check_real(error, st%visc%bbl_thick_v(iv-1,jv) * fx%US%Z_to_m, bbl, thr=1.0e-9*bbl, &
                  more="the neighboring v-point is set")
  call sv_finish(fx, st)
end subroutine test_closed_faces

!> If BOTTOMDRAGLAW is false, nothing is allocated or calculated for the bottom boundary layer, and calling the
!! routine does not change anything.
subroutine test_no_drag_law(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(sv_state), target :: st ! The state of the test

  call sv_setup(fx, st, "sv_nodrag", [character(len=60) :: 'BOTTOMDRAGLAW = False'])
  call check(error, st%CS%bottomdraglaw, .false., more="BOTTOMDRAGLAW is false")
  call check(error, allocated(st%visc%bbl_thick_u) .or. allocated(st%visc%Kv_bbl_u) .or. allocated(st%visc%ustar_BBL), &
             .false., more="there are no boundary layer arrays")
  call set_flow(fx, st, 0.3, 0.0)
  call run_bbl(fx, st)
  call check(error, allocated(st%visc%bbl_thick_u), .false., more="the routine does not allocate anything")
  call sv_finish(fx, st)
end subroutine test_no_drag_law

!> The meridional velocity at a u-point is the average of the four surrounding v-points weighted by the masked
!! thickness of the two layers on either side of each of them, and the zonal velocity at a v-point is similarly
!! the weighted average of the four surrounding u-points.  The weights of closed points are zero, so if all of the
!! faces around a point are closed the velocity there is zero, and if a face is closed it is left out of the average.
subroutine test_cross_velocity(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(sv_state), target :: st ! The state of the test
  real, allocatable :: mask_u(:,:), mask_v(:,:) ! The masks of the velocity points [nondim]
  real :: w(4), vals(4), vexp ! Weights [m], velocities [m s-1] and expected average [m s-1]
  integer :: i, j, k ! Indices

  call sv_setup(fx, st, "sv_cross", [character(len=60) ::])
  allocate(mask_u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed), source=1.0)
  allocate(mask_v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB), source=1.0)
  k = 2 ; i = fx%G%isc + 2 ; j = fx%G%jsc + 3
  do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    st%h(i,j,k) = (50.0 + 10.0 * real(i) + 3.0 * real(j)) * fx%GV%m_to_H
  enddo ; enddo
  do j=fx%G%jsd,fx%G%jed ; do i=fx%G%IsdB,fx%G%IedB
    st%u(i,j,k) = (0.1 * real(i) + 0.03 * real(j)) * fx%US%m_s_to_L_T
  enddo ; enddo
  do j=fx%G%JsdB,fx%G%JedB ; do i=fx%G%isd,fx%G%ied
    st%v(i,j,k) = (0.05 * real(i) - 0.02 * real(j)) * fx%US%m_s_to_L_T
  enddo ; enddo
  i = fx%G%isc + 2 ; j = fx%G%jsc + 3

  ! v at the u-point (i,j): the v-points (i,j-1), (i+1,j-1), (i,j), (i+1,j) with the thicknesses of the two h-points
  ! to the south and the north of each
  w = [(hmean(st, fx, i, j-1)), (hmean(st, fx, i+1, j-1)), (hmean(st, fx, i, j)), (hmean(st, fx, i+1, j))]
  vals = [(0.05 * real(i) - 0.02 * real(j-1)), (0.05 * real(i+1) - 0.02 * real(j-1)), &
          (0.05 * real(i) - 0.02 * real(j)), (0.05 * real(i+1) - 0.02 * real(j))]
  vexp = sum(w * vals) / sum(w)
  call check_real(error, set_v_at_u(st%v, st%h, fx%G, fx%GV, i, j, k, mask_v, st%OBC) * fx%US%L_T_to_m_s, vexp, &
                  thr=1.0e-12, more="v at a u-point")
  mask_v(i+1,j-1) = 0.0 ; w(2) = 0.0
  vexp = sum(w * vals) / sum(w)
  call check_real(error, set_v_at_u(st%v, st%h, fx%G, fx%GV, i, j, k, mask_v, st%OBC) * fx%US%L_T_to_m_s, vexp, &
                  thr=1.0e-12, more="v at a u-point with a closed neighbor")
  mask_v(i,j-1:j) = 0.0 ; mask_v(i+1,j) = 0.0
  call check_real(error, set_v_at_u(st%v, st%h, fx%G, fx%GV, i, j, k, mask_v, st%OBC), 0.0, thr=0.0, &
                  more="v at a u-point surrounded by closed points")

  ! u at the v-point (i,j): the u-points (i-1,j), (i,j), (i-1,j+1), (i,j+1) with the thicknesses of the two h-points
  ! to the west and the east of each
  w = [(hmean_u(st, fx, i-1, j)), (hmean_u(st, fx, i, j)), (hmean_u(st, fx, i-1, j+1)), (hmean_u(st, fx, i, j+1))]
  vals = [(0.1 * real(i-1) + 0.03 * real(j)), (0.1 * real(i) + 0.03 * real(j)), &
          (0.1 * real(i-1) + 0.03 * real(j+1)), (0.1 * real(i) + 0.03 * real(j+1))]
  vexp = sum(w * vals) / sum(w)
  call check_real(error, set_u_at_v(st%u, st%h, fx%G, fx%GV, i, j, k, mask_u, st%OBC) * fx%US%L_T_to_m_s, vexp, &
                  thr=1.0e-12, more="u at a v-point")
  mask_u(i,j+1) = 0.0 ; w(4) = 0.0
  vexp = sum(w * vals) / sum(w)
  call check_real(error, set_u_at_v(st%u, st%h, fx%G, fx%GV, i, j, k, mask_u, st%OBC) * fx%US%L_T_to_m_s, vexp, &
                  thr=1.0e-12, more="u at a v-point with a closed neighbor")
  mask_u(i-1:i,j) = 0.0 ; mask_u(i-1,j+1) = 0.0
  call check_real(error, set_u_at_v(st%u, st%h, fx%G, fx%GV, i, j, k, mask_u, st%OBC), 0.0, thr=0.0, &
                  more="u at a v-point surrounded by closed points")
  deallocate(mask_u, mask_v)
  call sv_finish(fx, st)
end subroutine test_cross_velocity

!> The sum of the thicknesses of a layer in the tracer cells to the south and the north of a v-point, which is
!! the weight of that v-point [m]
real function hmean(st, fx, i, j)
  type(sv_state),          intent(in) :: st !< The state
  type(test_fixture_type), intent(in) :: fx !< The model setup
  integer,                 intent(in) :: i  !< The i-index of the v-point
  integer,                 intent(in) :: j  !< The j-index of the v-point, whose tracer cells are j and j+1

  hmean = (st%h(i,j,2) + st%h(i,j+1,2)) * fx%GV%H_to_m
end function hmean

!> The sum of the thicknesses of a layer in the tracer cells to the west and the east of a u-point, which is
!! the weight of that u-point [m]
real function hmean_u(st, fx, i, j)
  type(sv_state),          intent(in) :: st !< The state
  type(test_fixture_type), intent(in) :: fx !< The model setup
  integer,                 intent(in) :: i  !< The i-index of the u-point, whose tracer cells are i and i+1
  integer,                 intent(in) :: j  !< The j-index of the u-point

  hmean_u = (st%h(i,j,2) + st%h(i+1,j,2)) * fx%GV%H_to_m
end function hmean_u

!> Turning on the debugging checksums does not change the thicknesses and viscosities
subroutine test_debug(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(sv_state), target :: st ! The state of the test
  real :: ustar, bbl ! The expected friction velocity [m s-1] and boundary layer thickness [m]

  call sv_setup(fx, st, "sv_debug", [character(len=60) :: 'DEBUG = True', 'DRAG_BG_VEL = 0.02'])
  call set_flow(fx, st, 0.3, 0.0)
  call run_bbl(fx, st)
  ustar = sqrt(cdrag * (0.3**2 + 0.02**2))
  bbl = bbl_formula(5.0 * h_m, ustar, 0.0)
  call check_bbl_uniform(error, fx, st, bbl, sqrt(cdrag) * ustar * bbl, "debug", 1.0e-9)
  call sv_finish(fx, st)
end subroutine test_debug


! ----------------------------------------------------------------------------------------------------------------
!  Channel drag
! ----------------------------------------------------------------------------------------------------------------

!> Set the bottom depth of the shared grid to a profile that depends on the j-index, with an optional addition that
!! depends on the i-index, saving the depth that is there, which restore_bathy puts back
subroutine set_bathy(fx, st, prof, profi)
  type(test_fixture_type), intent(inout) :: fx   !< The model setup
  type(sv_state),          intent(inout) :: st   !< The state
  real,                    intent(in)    :: prof(fx%G%jsd:) !< The bottom depth in each row [m]
  real, optional,          intent(in)    :: profi(fx%G%isd:) !< An addition to the bottom depth in each column [m]
  integer :: i, j ! Horizontal indices

  allocate(st%bathy_save(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed))
  st%bathy_save(:,:) = fx%G%bathyT(:,:)
  do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    fx%G%bathyT(i,j) = prof(j) * fx%US%m_to_Z
    if (present(profi)) fx%G%bathyT(i,j) = (prof(j) + profi(i)) * fx%US%m_to_Z
  enddo ; enddo
end subroutine set_bathy

!> Restore the bottom depth that set_bathy replaced
subroutine restore_bathy(fx, st)
  type(test_fixture_type), intent(inout) :: fx !< The model setup
  type(sv_state),          intent(inout) :: st !< The state

  fx%G%bathyT(:,:) = st%bathy_save(:,:)
  deallocate(st%bathy_save)
end subroutine restore_bathy

!> The fraction of the full width of a velocity cell that is open at each interface, from the depths at the middle and
!! the two edges of the cell, given relative to the shelf break depth, with those of closed neighbors being zero.  This
!! follows the documented rules: the depth at an edge is the harmonic mean of the depths of the two points if both
!! are below the shelf break and otherwise the arithmetic mean of the shallower of each and the shelf break, the larger
!! of the edge depths is Dp, the curvature is 3 (Dp + Dm - 2 D) and the slope is Dp - Dm, and the cell is treated as
!! uniformly sloping if the curvature is less than 1% of the slope, and otherwise is concave or convex.
subroutine channel_L(fx, st, Dm_raw, D_raw, Dp_raw, volb, L)
  type(test_fixture_type), intent(in) :: fx     !< The model setup
  type(sv_state),          intent(in) :: st     !< The state
  real,                    intent(in) :: Dm_raw !< The depth of the previous velocity point relative to the shelf break,
                                                !! or zero if it is closed [m]
  real,                    intent(in) :: D_raw  !< The depth at the velocity point relative to the shelf break [m]
  real,                    intent(in) :: Dp_raw !< The depth of the next velocity point relative to the shelf break, or
                                                !! zero if it is closed [m]
  real,                    intent(in) :: volb(:) !< The volume below each interface [m]
  real,                    intent(out) :: L(:)  !< The open fraction at each interface [nondim]
  real :: Dp, Dm, crv, slope, tmp ! The edge depths [m], the curvature and slope [m]
  real :: vz(size(volb)) ! The volumes below the interfaces [Z ~> m]

  if ((D_raw > 0.0) .and. (Dp_raw > 0.0)) then
    Dp = 2.0 * D_raw * Dp_raw / (D_raw + Dp_raw)
  else
    Dp = 0.5 * (min(D_raw, 0.0) + min(Dp_raw, 0.0))
  endif
  if ((D_raw > 0.0) .and. (Dm_raw > 0.0)) then
    Dm = 2.0 * D_raw * Dm_raw / (D_raw + Dm_raw)
  else
    Dm = 0.5 * (min(D_raw, 0.0) + min(Dm_raw, 0.0))
  endif
  if (Dm > Dp) then ; tmp = Dp ; Dp = Dm ; Dm = tmp ; endif
  crv = 3.0 * (Dp + Dm - 2.0 * D_raw) ; slope = Dp - Dm
  if (abs(crv) < 1.0e-2 * slope) crv = 0.0
  vz(:) = volb(:) * fx%US%m_to_Z
  if (crv == 0.0) then
    call find_L_open_uniform_slope(vz, Dp * fx%US%m_to_Z, Dm * fx%US%m_to_Z, L, fx%GV)
  elseif (crv > 0.0) then
    if (st%CS%concave_trigonometric_L) then
      call find_L_open_concave_trigonometric(vz, D_raw * fx%US%m_to_Z, Dp * fx%US%m_to_Z, Dm * fx%US%m_to_Z, L, fx%GV)
    else
      call find_L_open_concave_iterative(vz, D_raw * fx%US%m_to_Z, Dp * fx%US%m_to_Z, Dm * fx%US%m_to_Z, L, fx%GV)
    endif
  else
    call find_L_open_convex(vz, D_raw * fx%US%m_to_Z, Dp * fx%US%m_to_Z, Dm * fx%US%m_to_Z, L, fx%GV, fx%US, st%CS)
  endif
end subroutine channel_L

!> The fraction of the drag that goes into the viscosity of the boundary layer, and the Rayleigh drag velocity that
!! acts on each layer, from the open fractions at the interfaces.  The drag on the part of a layer that is not open
!! to the next layer up is exerted on the layer, as a Rayleigh drag, except within the bottom boundary layer volume,
!! where a fraction (1 - V / V_bbl)**2 of what is exerted on the layer at a height V above the bottom is taken by the
!! viscosity of the boundary layer.  The Rayleigh drag velocity is the drag coefficient times the width that is open
!! at the bottom of the layer less that at the top, times the remainder, with a correction that comes from the
!! Smagorinsky viscosity of the flow across the narrowing of the channel, times the speed of the flow.
subroutine channel_response(L, volb, vol_bbl, hlay, width, csmag, urms, frac, ray)
  real, intent(in)  :: L(6)       !< The open fraction at each interface [nondim]
  real, intent(in)  :: volb(6)    !< The volume below each interface [m]
  real, intent(in)  :: vol_bbl    !< The volume of the bottom boundary layer in which the viscosity acts [m]
  real, intent(in)  :: hlay(5)    !< The thickness of each layer at the velocity point [m]
  real, intent(in)  :: width(5)   !< The width of the face of each layer [m]
  real, intent(in)  :: csmag      !< The Smagorinsky constant of the channel drag [nondim]
  real, intent(in)  :: urms       !< The root mean square speed [m s-1]
  real, intent(out) :: frac       !< The fraction of the drag that is expressed by the viscosity [nondim]
  real, intent(out) :: ray(5)     !< The Rayleigh drag velocity of each layer, from the top [m s-1]
  real :: bf, gam, r ! The viscous fraction of the drag on a layer, the relative narrowing and the drag [nondim], [m
                     ! s-1]
  integer :: k ! A layer index

  frac = 0.0
  do k=5,1,-1
    ray(k) = 0.0
    if (L(k) > L(k+1)) then
      bf = 0.0
      if (volb(k+1) < vol_bbl) then
        bf = (1.0 - volb(k+1) / vol_bbl)**2
        frac = frac + bf * (L(k) - L(k+1))
      endif
      gam = 1.0 - L(k+1) / L(k)
      r = cdrag * (L(k) - L(k+1)) * (1.0 - bf) * (12.0 * csmag * hlay(k)) / (12.0 * csmag * hlay(k) + &
          cdrag * gam * (1.0 - gam) * (1.0 - 1.5 * gam) * L(k)**2 * width(k))
      ray(k) = r * urms
    endif
  enddo
end subroutine channel_response

!> Check the viscosity and Rayleigh drag at one u-point
subroutine check_channel_u(error, fx, st, i, j, bbl, ustar, frac, ray, label)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  type(test_fixture_type), intent(in) :: fx    !< The model setup
  type(sv_state),          intent(in) :: st    !< The state
  integer,                 intent(in) :: i     !< The i-index of the u-point
  integer,                 intent(in) :: j     !< The j-index of the u-point
  real,                    intent(in) :: bbl   !< The thickness of the boundary layer [m]
  real,                    intent(in) :: ustar !< The friction velocity [m s-1]
  real,                    intent(in) :: frac  !< The viscous fraction of the drag [nondim]
  real,                    intent(in) :: ray(5) !< The expected Rayleigh drag velocity of each layer [m s-1]
  character(len=*),        intent(in) :: label !< A description of the case
  integer :: k ! A layer index

  call check_real(error, st%visc%bbl_thick_u(i,j) * fx%US%Z_to_m, bbl, thr=1.0e-9*bbl, &
                  more=label//": thickness at "//to_str(i)//","//to_str(j))
  call check_real(error, st%visc%Kv_bbl_u(i,j) * fx%GV%HZ_T_to_m2_s, max(kv_ref, sqrt(cdrag) * ustar * bbl * frac), &
                  thr=1.0e-9*max(kv_ref, sqrt(cdrag) * ustar * bbl), &
                      more=label//": viscosity at "//to_str(i)//","//to_str(j))
  call check_real_array(error, [(st%visc%Ray_u(i,j,k) * fx%GV%H_to_m * fx%US%s_to_T, k=1,5)], ray, &
      thr=1.0e-9*maxval(ray) + 1e-15, &
                       more=label//": Rayleigh drag at "//to_str(i)//","//to_str(j))
end subroutine check_channel_u

!> The thickness of the bottom boundary layer, the friction velocity and the root mean square speed for a flow
!! in an unstratified column of 500 m, for a uniform flow with a background velocity of 0.02 m/s
subroutine flow_properties(ubar, vbar, ustar, urms, bbl)
  real, intent(in)  :: ubar  !< The zonal velocity [m s-1]
  real, intent(in)  :: vbar  !< The meridional velocity [m s-1]
  real, intent(out) :: ustar !< The friction velocity [m s-1]
  real, intent(out) :: urms  !< The root mean square speed [m s-1]
  real, intent(out) :: bbl   !< The thickness of the boundary layer [m]

  urms = sqrt(ubar**2 + vbar**2 + 0.02**2)
  ustar = sqrt(cdrag) * urms
  bbl = bbl_formula(5.0 * h_m, ustar, 0.0)
end subroutine flow_properties

!> On a flat bottom that is below the shelf break at every point, the whole of the cell is open at every interface
!! except the bottom of the column, so the whole of the drag goes into the viscosity of the boundary layer, and there
!! is no
!! Rayleigh drag.  This is so at the v-points, and at the u-points that are not next to a wall, and gives the
!! viscosity of the bottom drag without channels.
subroutine test_channel_flat(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(sv_state), target :: st ! The state of the test
  real :: ustar, urms, bbl, ray(5) ! The expected friction velocity [m s-1], speed [m s-1], thickness [m], Rayleigh
                                   ! drag [m s-1]
  integer :: i, j, k ! Indices

  call sv_setup(fx, st, "sv_chan_flat", [character(len=60) :: 'CHANNEL_DRAG = True', 'DRAG_BG_VEL = 0.02'])
  call set_flow(fx, st, 0.3, 0.1)
  call run_bbl(fx, st)
  call flow_properties(0.3, 0.1, ustar, urms, bbl)
  ray(:) = 0.0
  do j=fx%G%jsc+1,fx%G%jec-1 ; do i=fx%G%isc-1,fx%G%iec
    call check_channel_u(error, fx, st, i, j, bbl, ustar, 1.0, ray, "flat bottom, u-point")
  enddo ; enddo
  do j=fx%G%jsc,fx%G%jec-1 ; do i=fx%G%isc,fx%G%iec
    call check_real(error, st%visc%bbl_thick_v(i,j) * fx%US%Z_to_m, bbl, thr=1.0e-9*bbl, &
                    more="flat bottom thickness at v-point "//to_str(i)//","//to_str(j))
    call check_real(error, st%visc%Kv_bbl_v(i,j) * fx%GV%HZ_T_to_m2_s, sqrt(cdrag) * ustar * bbl, &
                    thr=1.0e-9*sqrt(cdrag) * ustar * bbl, &
                        more="flat bottom viscosity at v-point "//to_str(i)//","//to_str(j))
    call check_real_array(error, [(st%visc%Ray_v(i,j,k) * fx%GV%H_to_m * fx%US%s_to_T, k=1,5)], ray, thr=1.0e-15, &
                         more="flat bottom Rayleigh drag at v-point "//to_str(i)//","//to_str(j))
  enddo ; enddo
  call sv_finish(fx, st)
end subroutine test_channel_flat

!> With channel drag on a flat bottom and CORRECT_BBL_BOUNDS, a stress that implies a viscosity less than KV_BBL_MIN
!! gives that viscosity with a thickness of KV_BBL_MIN / (Cd U_rms), and with no flow the thickness is the huge upper
!! bound, the radius of the Earth, as without channels.  With a small KV_BBL_MIN the natural thickness is kept.
subroutine test_channel_correct_bounds(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(sv_state), target :: st ! The state of the test
  real :: ray(5) ! The expected Rayleigh drag velocity [m s-1]
  real :: ustar, bbl ! The expected friction velocity [m s-1] and boundary layer thickness [m]
  integer :: i, j ! Indices

  ray(:) = 0.0
  call sv_setup(fx, st, "sv_chan_correct", [character(len=60) :: 'CHANNEL_DRAG = True', 'KV_BBL_MIN = 1.0', &
                'CORRECT_BBL_BOUNDS = True'])
  call set_flow(fx, st, 0.1, 0.0)
  call run_bbl(fx, st)
  do j=fx%G%jsc+1,fx%G%jec-1 ; do i=fx%G%isc-1,fx%G%iec
    call check_real(error, st%visc%bbl_thick_u(i,j) * fx%US%Z_to_m, 1.0 / (cdrag * 0.1), &
                    thr=1.0e-9/(cdrag * 0.1), more="corrected thickness with a flow at "//to_str(i)//","//to_str(j))
    call check_real(error, st%visc%Kv_bbl_u(i,j) * fx%GV%HZ_T_to_m2_s, 1.0, thr=1.0e-9, &
                    more="the viscosity is the minimum at "//to_str(i)//","//to_str(j))
  enddo ; enddo
  call set_flow(fx, st, 0.0, 0.0)
  call run_bbl(fx, st)
  do j=fx%G%jsc+1,fx%G%jec-1 ; do i=fx%G%isc-1,fx%G%iec
    call check_real(error, st%visc%bbl_thick_u(i,j) * fx%US%Z_to_m, fx%G%Rad_Earth_L * fx%US%L_to_m, &
                    thr=1.0e-9*fx%G%Rad_Earth_L * fx%US%L_to_m, &
                    more="the thickness is the upper bound without a flow at "//to_str(i)//","//to_str(j))
    call check_real(error, st%visc%Kv_bbl_u(i,j) * fx%GV%HZ_T_to_m2_s, 1.0, thr=1.0e-9, &
                    more="the viscosity is the minimum without a flow at "//to_str(i)//","//to_str(j))
  enddo ; enddo
  call sv_finish(fx, st)

  call sv_setup(fx, st, "sv_chan_correct2", [character(len=60) :: 'CHANNEL_DRAG = True', 'KV_BBL_MIN = 1.0e-5', &
                'CORRECT_BBL_BOUNDS = True'])
  call set_flow(fx, st, 0.1, 0.0)
  call run_bbl(fx, st)
  bbl = bbl_formula(5.0 * h_m, sqrt(cdrag) * 0.1, 0.0) ; ustar = sqrt(cdrag) * 0.1
  do j=fx%G%jsc+1,fx%G%jec-1 ; do i=fx%G%isc-1,fx%G%iec
    call check_channel_u(error, fx, st, i, j, bbl, ustar, 1.0, ray, "a natural viscosity above the minimum")
  enddo ; enddo
  call sv_finish(fx, st)
end subroutine test_channel_correct_bounds

!> Next to a wall the neighboring velocity point is closed, and counts as having zero depth, which is the shelf break
!! depth here, so in a flat basin of 1000 m the cell has a bottom that rises from 1000 m to the shelf break, which makes
!! it convex, with a slope of 1000 m.  The open fractions come from the convex solution.  On the northern side
!! the same shape is mirrored, so the same result is found.
subroutine test_channel_walls(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(sv_state), target :: st ! The state of the test
  real :: ustar, urms, bbl, ray(5), frac, L(6), volb(6) ! The expected friction velocity [m s-1], speed [m s-1],
                      ! thickness [m], Rayleigh drag [m s-1], viscous fraction, open fractions and volumes below [m]
  real :: hlay(5), width(5) ! The layer thicknesses and face widths [m]
  integer :: i, k ! Indices

  call sv_setup(fx, st, "sv_chan_walls", [character(len=60) :: 'CHANNEL_DRAG = True', 'DRAG_BG_VEL = 0.02'])
  call set_flow(fx, st, 0.3, 0.1)
  call run_bbl(fx, st)
  call flow_properties(0.3, 0.1, ustar, urms, bbl)
  volb = [500.0, 400.0, 300.0, 200.0, 100.0, 0.0]
  hlay(:) = h_m ; width(:) = fx%G%dy_Cu(fx%G%isc,fx%G%jsc) * fx%US%L_to_m
  call channel_L(fx, st, 0.0, 1000.0, 1000.0, volb, L)
  call check(error, all(L(1:5) < 1.0) .and. all(L(1:5) > L(2:6)), .true., &
             more="the cell next to the wall is never fully open and is wider higher up")
  call channel_response(L, volb, min(bbl, bbl), hlay, width, 0.15, urms, frac, ray)
  call check(error, frac < 1.0, .true., more="part of the drag is exerted as a Rayleigh drag next to the wall")
  call check(error, maxval(ray) > 0.0, .true., more="there is a Rayleigh drag next to the wall")
  do i=fx%G%isc-1,fx%G%iec
    call check_channel_u(error, fx, st, i, fx%G%jsc, bbl, ustar, frac, ray, "southern wall")
    call check_channel_u(error, fx, st, i, fx%G%jec, bbl, ustar, frac, ray, "northern wall")
  enddo
  call sv_finish(fx, st)
end subroutine test_channel_walls

!> On a bottom that slopes uniformly in the meridional direction, by 400 m from one cell to the next, with a shelf
!! break that is deeper than the basin so that depths are interpolated linearly, the u-points have a sloping
!! bottom and the v-points a flat one.  Each interface has an open fraction of sqrt(2 V / slope), where V is the
!! volume below it,
!! if that is less than half the slope, which is 0.707 for the interface 100 m above the bottom, and the cell is fully
!! open
!! above that.  The Rayleigh drag is that of the layer above the bottom layer, and depends on the volume in which the
!! viscosity acts, which
!! is the thickness of the boundary layer or the maximum volume CHANNEL_DRAG_MAX_BBL_THICK.  Porous barriers
!! reduce the open widths.
subroutine test_channel_slope(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(sv_state), target :: st ! The state of the test
  real :: prof(14) ! The bottom depth in each row [m]
  real :: ustar, urms, bbl, ray(5), frac, L(6), volb(6), vol ! The expected friction velocity [m s-1], speed [m s-1],
                      ! thickness [m], Rayleigh drag [m s-1], viscous fraction, open fractions, volumes below [m], and
                      ! the volume of the viscous layer [m]
  real :: hlay(5), width(5), ubar, kvv ! The layer thicknesses and face widths [m], the zonal speed [m s-1], the
                                       ! viscosity [m2 s-1]
  integer :: i, j, n ! Indices
  real, parameter :: umax(3) = [0.3, 1.0, 1.0], vmax(3) = [150.0, -1.0, 150.0] ! The speeds and volume limits of the
                                                                               ! cases

  volb = [500.0, 400.0, 300.0, 200.0, 100.0, 0.0]
  L = [1.0, 1.0, 1.0, 1.0, sqrt(2.0 * 100.0 / 400.0), 0.0]
  do n=1,3
    call sv_setup(fx, st, "sv_chan_slope"//to_str(n), [character(len=100) :: 'CHANNEL_DRAG = True', &
        'DRAG_BG_VEL = 0.02', &
                  'CHANNEL_DRAG_SHELFBREAK_DEPTH = 20000.0', merge('CHANNEL_DRAG_MAX_BBL_THICK = 150.0', &
                  'CHANNEL_DRAG_MAX_BBL_THICK = -1.0 ', n==3)])
    do j=fx%G%jsd,fx%G%jed
      prof(j) = 2000.0 + 400.0 * real(j - fx%G%jsc)
    enddo
    call set_bathy(fx, st, prof)
    ubar = umax(n)
    call set_flow(fx, st, ubar, 0.0)
    call run_bbl(fx, st)
    call flow_properties(ubar, 0.0, ustar, urms, bbl)
    vol = bbl ; if (vmax(n) >= 0.0) vol = min(bbl, vmax(n))
    hlay(:) = h_m ; width(:) = fx%G%dy_Cu(fx%G%isc,fx%G%jsc) * fx%US%L_to_m
    call channel_response(L, volb, vol, hlay, width, 0.15, urms, frac, ray)
    call check(error, (n == 1) .eqv. (bbl < 100.0), .true., more="the thickness is less than 100 m only in case 1")
    do j=fx%G%jsc+1,fx%G%jec-1 ; do i=fx%G%isc-1,fx%G%iec
      call check_channel_u(error, fx, st, i, j, bbl, ustar, frac, ray, "sloping bottom case "//to_str(n))
    enddo ; enddo
    kvv = sqrt(cdrag) * ustar * bbl
    do j=fx%G%jsc,fx%G%jec-1 ; do i=fx%G%isc,fx%G%iec
      call check_real(error, st%visc%Kv_bbl_v(i,j) * fx%GV%HZ_T_to_m2_s, kvv, thr=1.0e-9*kvv, &
                      more="viscosity at the v-points of a bottom that is flat in x, case "//to_str(n))
    enddo ; enddo
    call restore_bathy(fx, st)
    if (n == 1) then
      ! Porous barriers: half of the width is open at the bottom interface and half of the face area of layer 4.
      st%pbv%por_layer_widthU(:,:,5) = 0.5 ; st%pbv%por_face_areaU(:,:,4) = 0.5
      do j=fx%G%jsd,fx%G%jed
        prof(j) = 2000.0 + 400.0 * real(j - fx%G%jsc)
      enddo
      call set_bathy(fx, st, prof)
      call run_bbl(fx, st)
      L(5) = 0.5 * L(5) ; width(4) = 0.5 * width(4)
      call channel_response(L, volb, vol, hlay, width, 0.15, urms, frac, ray)
      call restore_bathy(fx, st)
      do j=fx%G%jsc+1,fx%G%jec-1
        call check_channel_u(error, fx, st, fx%G%isc, j, bbl, ustar, frac, ray, "sloping bottom with porous barriers")
      enddo
      L(5) = sqrt(2.0 * 100.0 / 400.0)
    endif
    call sv_finish(fx, st)
  enddo
end subroutine test_channel_slope

!> On a bottom that is a parabola in the meridional direction, the cells are concave or convex, and the open fractions
!! come from the iterative and trigonometric solutions for concave cells and the Newton iteration for convex ones.
!! The shelf break is below the bottom, so the depths are interpolated linearly.  The two solutions for concave
!! cells agree, and the viscosity and Rayleigh drag follow from the open fractions.  With DEBUG, the iterative
!! solution is compared with the trigonometric one.
subroutine test_channel_curved(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(sv_state), target :: st ! The state of the test
  real :: prof(14) ! The bottom depth in each row [m]
  real :: ustar, urms, bbl, ray(5), frac, L(6), volb(6) ! The expected friction velocity [m s-1], speed [m s-1],
                      ! thickness [m], Rayleigh drag [m s-1], viscous fraction, open fractions and volumes below [m]
  real :: hlay(5), width(5), curv(4), kv_save(2) ! The layer thicknesses and face widths [m], the second differences
                      ! of the bottom depth in the cases [m] and the viscosity of the first two cases [m2 s-1]
  real :: Dm_raw, D_raw, Dp_raw, brk ! The depths of the cell relative to the shelf break [m]
  integer :: i, j, n ! Indices
  character(len=60) :: lines(4) ! The parameters of a case

  volb = [500.0, 400.0, 300.0, 200.0, 100.0, 0.0]
  curv = [1200.0, 1200.0, -1200.0, 1200.0]
  brk = 20000.0
  do n=1,4
    lines(1) = 'CHANNEL_DRAG = True' ; lines(2) = 'DRAG_BG_VEL = 0.02'
    lines(3) = 'CHANNEL_DRAG_SHELFBREAK_DEPTH = 20000.0'
    lines(4) = merge('TRIG_CHANNEL_DRAG_WIDTHS = False', 'TRIG_CHANNEL_DRAG_WIDTHS = True ', (n == 2) .or. (n == 4))
    call sv_setup(fx, st, "sv_chan_curved"//to_str(n), [character(len=60) :: lines, merge('DEBUG = True ', &
        'DEBUG = False', n == 4)])
    do j=fx%G%jsd,fx%G%jed
      prof(j) = 3000.0 + 0.5 * curv(n) * real(j - 7)**2
    enddo
    call set_bathy(fx, st, prof)
    call set_flow(fx, st, 0.3, 0.1)
    call run_bbl(fx, st)
    call flow_properties(0.3, 0.1, ustar, urms, bbl)
    hlay(:) = h_m ; width(:) = fx%G%dy_Cu(fx%G%isc,fx%G%jsc) * fx%US%L_to_m
    do j=fx%G%jsc+1,fx%G%jec-1
      D_raw = prof(j) - brk ; Dp_raw = prof(j+1) - brk ; Dm_raw = prof(j-1) - brk
      call channel_L(fx, st, Dm_raw, D_raw, Dp_raw, volb, L)
      call channel_response(L, volb, bbl, hlay, width, 0.15, urms, frac, ray)
      call check(error, any(L(1:5) < 1.0), .true., more="the open fraction is less than one for the case "//to_str(n))
      call check_channel_u(error, fx, st, fx%G%isc, j, bbl, ustar, frac, ray, "curved bottom case "//to_str(n)// &
                           " row "//to_str(j))
      if (n <= 2) then
        if (j == fx%G%jsc + 3) kv_save(n) = st%visc%Kv_bbl_u(fx%G%isc,j)
      endif
    enddo
    call restore_bathy(fx, st)
    call sv_finish(fx, st)
  enddo
  call check_real(error, kv_save(1), kv_save(2), thr=1.0e-9*kv_save(1), &
                  more="the trigonometric and iterative solutions for concave cells give the same viscosity")
end subroutine test_channel_curved

! ----------------------------------------------------------------------------------------------------------------
!  Open widths of the cells
! ----------------------------------------------------------------------------------------------------------------

!> For a bottom that slopes uniformly across a cell by 400 m, the open fraction at an interface that is a volume V
!! above the bottom is sqrt(2 V / slope) until the volume is half of the slope, above which it is one, so that the
!! volume under the sloping bottom up to V is V = L**2 slope / 2.  With no slope the whole cell is open.  With a
!! slope of 1000 m the cell is fully open only at 500 m.
subroutine test_L_uniform(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(sv_state), target :: st ! The state of the test
  real :: volb(6), L(6) ! The volumes below the interfaces [Z ~> m] and the open fractions [nondim]
  real :: zc ! The conversion from m to Z [Z m-1]

  call sv_setup(fx, st, "sv_L_uniform", [character(len=60) ::])
  zc = fx%US%m_to_Z
  volb = [500.0, 400.0, 300.0, 200.0, 100.0, 0.0] * zc
  call find_L_open_uniform_slope(volb, 200.0 * zc, -200.0 * zc, L, fx%GV)
  call check_real_array(error, L, [1.0, 1.0, 1.0, 1.0, sqrt(0.5), 0.0], thr=1.0e-14, more="slope of 400 m")
  call find_L_open_uniform_slope(volb, 100.0 * zc, 100.0 * zc, L, fx%GV)
  call check_real_array(error, L, [1.0, 1.0, 1.0, 1.0, 1.0, 0.0], thr=0.0, more="no slope")
  call find_L_open_uniform_slope(volb, 1500.0 * zc, 500.0 * zc, L, fx%GV)
  call check_real_array(error, L, [1.0, sqrt(0.8), sqrt(0.6), sqrt(0.4), sqrt(0.2), 0.0], thr=1.0e-14, &
                        more="slope of 1000 m")
  call sv_finish(fx, st)
end subroutine test_L_uniform

!> The open fractions of a concave cell, with the depth D(x) = c x**2 + s x + D0 - c/12 across a cell from x = -1/2
!! to 1/2, are those for which the volume under the bottom up to the interface is that of the cubic expressions
!! for one open region, V = L**2 (s + c (1 - 4 L / 3)) / 2, or two, V = s**2 / (4 c) + c L**2 (3/4 - L / 2) / 3, with
!! the fraction one above the volume at which the whole cell is open.  The trigonometric and iterative solutions
!! agree, are between zero and one, and increase upward.  The routine that evaluates the volume error is checked by
!! hand for a known fraction.
subroutine test_L_concave(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(sv_state), target :: st ! The state of the test
  real :: sl(3), cv(3), dv(6) ! The slopes [m], curvatures [m] and volume steps [m] of the cases
  real :: volb(6), L(6), Li(6), err_t(6), err_i(6) ! The volumes below the interfaces [Z ~> m], the open fractions
                           ! from the two solutions [nondim], and their volume errors [Z ~> m]
  real :: zc, D0, Dp, Dm ! The conversion from m to Z [Z m-1], the mean depth and the edge depths [Z ~> m]
  integer :: n, m, k ! Indices

  call sv_setup(fx, st, "sv_L_concave", [character(len=60) ::])
  zc = fx%US%m_to_Z
  sl = [0.0, 200.0, 3000.0] ; cv = [1800.0, 1800.0, 1800.0] ; dv = [1.0, 10.0, 50.0, 100.0, 200.0, 500.0]
  D0 = 5000.0 * zc
  do n=1,3
    Dp = D0 + (0.5 * sl(n) + cv(n) / 6.0) * zc ; Dm = D0 + (-0.5 * sl(n) + cv(n) / 6.0) * zc
    do m=1,6
      do k=1,6
        volb(k) = real(6-k) * dv(m) * zc
      enddo
      call find_L_open_concave_trigonometric(volb, D0, Dp, Dm, L, fx%GV)
      call find_L_open_concave_iterative(volb, D0, Dp, Dm, Li, fx%GV)
      call test_L_open_concave(volb, D0, Dp, Dm, L, err_t, fx%GV)
      call test_L_open_concave(volb, D0, Dp, Dm, Li, err_i, fx%GV)
      call check_real_array(error, L, Li, thr=1.0e-8, more="trigonometric and iterative open fractions for slope "// &
                            to_str(int(sl(n)))//" and volume step "//to_str(int(dv(m))))
      call check_real_array(error, err_t * fx%US%Z_to_m, [0.0, 0.0, 0.0, 0.0, 0.0, 0.0], thr=1.0e-6, &
                            more="volume error of the trigonometric solution for slope "//to_str(int(sl(n)))// &
                            " and volume step "//to_str(int(dv(m))))
      call check_real_array(error, err_i * fx%US%Z_to_m, [0.0, 0.0, 0.0, 0.0, 0.0, 0.0], thr=1.0e-6, &
                            more="volume error of the iterative solution for slope "//to_str(int(sl(n)))// &
                            " and volume step "//to_str(int(dv(m))))
      call check(error, all(L >= 0.0) .and. all(L <= 1.0) .and. all(L(1:5) >= L(2:6)) .and. (L(6) == 0.0), .true., &
                 more="the open fractions are between zero and one and increase upward for slope "// &
                   to_str(int(sl(n))))
    enddo
  enddo
  ! By hand, with a slope of 0 and a curvature of 1800 m, an open fraction of 0.5 has two open regions, with a volume
  ! of crv/3 * L**2 * (3/4 - L/2) = 600 * 0.25 * 0.5 = 75 m, and the volume at which the whole cell is open is
  ! crv/12 = 150 m, so the errors for volumes of 100 m below fractions of 0.5 and 1 are -25 m and 50 m.  The error
  ! at the bottom interface, which is closed, is zero.
  Dp = D0 + 300.0 * zc ; Dm = D0 + 300.0 * zc
  volb = [100.0, 100.0, 100.0, 100.0, 100.0, 100.0] * zc
  call test_L_open_concave(volb, D0, Dp, Dm, [0.5, 0.5, 0.5, 1.0, 1.0, 1.0], err_t, fx%GV)
  call check_real_array(error, err_t * fx%US%Z_to_m, [-25.0, -25.0, -25.0, 50.0, 50.0, 0.0], thr=1.0e-10, &
                        more="volume error of known open fractions")
  call sv_finish(fx, st)
end subroutine test_L_concave

!> The open fractions of a convex cell, in which the bottom is shallowest at one edge, are those for which the volume
!! under the bottom is that of the cubic V = L**2 (s + c (1 - 4 L / 3)) / 2 with the curvature c < 0, or if the volume
!! is
!! so small that both edges of the open part are walls, V = -c L**3 / 6, up to the volume at which the whole cell
!! is open, s / 2 - c / 6.  This is so with the older and newer answer dates, which use a power and the cube root.
subroutine test_L_convex(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(sv_state), target :: st ! The state of the test
  real :: sl(3), cv(3), dv(6), dates(3) ! The slopes [m], curvatures [m], volume steps [m] and answer dates of the cases
  real :: volb(6), L(6), Lref(6) ! The volumes below the interfaces [Z ~> m] and the open fractions [nondim]
  real :: zc, D0, Dp, Dm, vol, Lk, vol_direct, vol_open ! The conversion from m to Z [Z m-1], the mean depth and
                           ! edge depths [Z ~> m], volume [m], fraction, and volumes at which the regime changes [m]
  integer :: n, m, k, q, save_date ! Indices

  call sv_setup(fx, st, "sv_L_convex", [character(len=60) ::])
  zc = fx%US%m_to_Z
  sl = [100.0, 1000.0, 0.0] ; cv = [-1800.0, -300.0, -900.0] ; dv = [1.0, 10.0, 50.0, 100.0, 200.0, 500.0]
  dates = [20180101.0, 20260703.0, 20270101.0]
  D0 = 5000.0 * zc
  save_date = st%CS%answer_date
  do q=1,3
    st%CS%answer_date = int(dates(q))
    do n=1,3
      Dp = D0 + (0.5 * sl(n) + cv(n) / 6.0) * zc ; Dm = D0 + (-0.5 * sl(n) + cv(n) / 6.0) * zc
      vol_open = 0.5 * sl(n) - cv(n) / 6.0
      vol_direct = 0.0
      if (sl(n) < -cv(n)) vol_direct = -cv(n) / 6.0 * (1.0 + sl(n) / cv(n))**3
      do m=1,6
        do k=1,6
          volb(k) = real(6-k) * dv(m) * zc
        enddo
        call find_L_open_convex(volb, D0, Dp, Dm, L, fx%GV, fx%US, st%CS)
        do k=1,6
          vol = volb(k) * fx%US%Z_to_m ; Lk = L(k)
          if (vol >= vol_open) then
            Lref(k) = 1.0
            call check_real(error, Lk, 1.0, thr=0.0, more="the cell is fully open above "//to_str(int(vol_open))//" m")
          elseif (vol <= vol_direct) then
            call check_real(error, -cv(n) / 6.0 * Lk**3, vol, thr=1.0e-9*max(vol, 1.0e-3), &
                            more="cubic in the direct regime for slope "//to_str(int(sl(n)))//" date "//to_str(q))
          else
            call check_real(error, 0.5 * Lk**2 * (sl(n) + cv(n) / 3.0 * (3.0 - 4.0 * Lk)), vol, thr=1.0e-6, &
                            more="cubic equation for slope "//to_str(int(sl(n)))//" volume step "// &
                            to_str(int(dv(m)))//" date "//to_str(q))
          endif
        enddo
        call check(error, all(L >= 0.0) .and. all(L <= 1.0) .and. all(L(1:5) >= L(2:6)) .and. (L(6) == 0.0), .true., &
                   more="the open fractions are between zero and one and increase upward for slope "// &
                   to_str(int(sl(n))))
      enddo
    enddo
  enddo
  st%CS%answer_date = save_date
  call sv_finish(fx, st)
end subroutine test_L_convex


! ----------------------------------------------------------------------------------------------------------------
!  Surface boundary layers
! ----------------------------------------------------------------------------------------------------------------

!> Set the mechanical forcing to uniform wind stresses [Pa] and friction velocity [m s-1], with a surface pressure of
!! zero, and with ice shelves that cover the u-points and v-points for which the coverage arrays are set
subroutine set_forces(fx, st, taux, tauy, ustar, shelf)
  type(test_fixture_type), intent(in)    :: fx    !< The model setup
  type(sv_state), target,  intent(inout) :: st    !< The state
  real,                    intent(in)    :: taux  !< The zonal wind stress [Pa]
  real,                    intent(in)    :: tauy  !< The meridional wind stress [Pa]
  real,                    intent(in)    :: ustar !< The friction velocity [m s-1]
  logical, optional,       intent(in)    :: shelf !< If true, the ice shelf coverage is set, to zero

  allocate(st%taux(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed), source=taux * fx%US%Pa_to_RLZ_T2)
  allocate(st%tauy(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB), source=tauy * fx%US%Pa_to_RLZ_T2)
  allocate(st%ustar(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=ustar * fx%US%m_to_Z * fx%US%T_to_s)
  allocate(st%p_surf(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=0.0)
  st%forces%taux => st%taux ; st%forces%tauy => st%tauy ; st%forces%ustar => st%ustar
  st%forces%p_surf => st%p_surf
  if (present(shelf)) then ; if (shelf) then
    allocate(st%frac_u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed), source=0.0)
    allocate(st%frac_v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB), source=0.0)
    st%forces%frac_shelf_u => st%frac_u ; st%forces%frac_shelf_v => st%frac_v
  endif ; endif
end subroutine set_forces

!> Free the forcing arrays
subroutine end_forces(st)
  type(sv_state), target, intent(inout) :: st !< The state

  deallocate(st%taux, st%tauy, st%ustar, st%p_surf)
  nullify(st%forces%taux, st%forces%tauy, st%forces%ustar, st%forces%p_surf)
  if (allocated(st%frac_u)) deallocate(st%frac_u, st%frac_v)
  nullify(st%forces%frac_shelf_u, st%forces%frac_shelf_v)
end subroutine end_forces

!> Call the calculation of the viscous surface layers with a time step of 3600 s
subroutine run_ml(fx, st)
  type(test_fixture_type), intent(inout) :: fx !< The model setup
  type(sv_state),          intent(inout) :: st !< The state

  call set_viscous_ML(st%u, st%v, st%h, st%tv, st%forces, st%visc, 3600.0 * fx%US%s_to_T, fx%G, fx%GV, fx%US, st%CS)
end subroutine run_ml

!> The number of layers in the viscous mixed layer found from the bulk Richardson criterion in a column in which the
!! velocity is uniform, so that the shear is that of the momentum that the wind stress adds in the time step, and the
!! density increases by dR from each layer to the next.  The mixed layer deepens through layer k if the bulk Richardson
!! number Ri_b exp(-h Idecay) times the squared momentum change is less than the squared mixed layer thickness h times
!! the reduced gravity times thickness g' h = (g / rho0) dR H k (k-1) / 2.  It extends exactly to the base of layer
!! k-1 if the criterion is met by the layer thickness h = (k-1) H, and into layer k by a fraction of its thickness
!! that follows from the criterion being met at the thickness h + f H, which is f = (sqrt(Ri_b Uh2 / g') - h) / H.
real function ml_expect(fx, dR, uh2, ri_b, idecay, nkml)
  type(test_fixture_type), intent(in) :: fx     !< The model setup
  real,                    intent(in) :: dR     !< The density increase from layer to layer [kg m-3]
  real,                    intent(in) :: uh2    !< The squared change in the momentum of the layer [m4 s-2]
  real,                    intent(in) :: ri_b   !< The bulk Richardson number [nondim]
  real,                    intent(in) :: idecay !< The inverse of the decay scale of the turbulence [m-1]
  integer, optional,       intent(in) :: nkml   !< The number of layers of the mixed layer of the vertical grid, which
                                                !! are always part of the viscous mixed layer.  The default is 0.
  real :: ri, gh, htot ! The bulk Richardson number with decay [nondim], g' h [m2 s-2] and the mixed layer thickness [m]
  integer :: k, k1 ! A layer index and the first layer at which the criterion is tested

  k1 = 2 ; if (present(nkml)) k1 = max(2, nkml+1)
  ml_expect = real(fx%GV%ke)
  do k=k1,fx%GV%ke
    htot = real(k-1) * h_m
    gh = (g_mks(fx) / rho0_mks(fx)) * dR * h_m * real(k * (k-1)) / 2.0
    if (gh <= 0.0) cycle
    ri = ri_b * exp(-htot * idecay)
    if (ri * uh2 <= htot**2 * gh) then
      ml_expect = real(k-1) ; return
    elseif (ri * uh2 <= (htot + h_m)**2 * gh) then
      ml_expect = real(k-1) + (sqrt(ri * uh2 / gh) - htot) / h_m ; return
    endif
  enddo
end function ml_expect

!> Check the number of layers in the viscous mixed layer at all of the velocity points, which are expected to be the
!! same, except at the closed meridional faces at the walls, where it is the number of layers of the mixed layer
!! of the vertical grid, which is zero here
subroutine check_nkml(error, fx, st, expected, label, wall)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  type(test_fixture_type), intent(in) :: fx       !< The model setup
  type(sv_state),          intent(in) :: st       !< The state
  real,                    intent(in) :: expected !< The expected number of layers at u-points [nondim]
  character(len=*),        intent(in) :: label    !< A description of the case
  real, optional,          intent(in) :: wall     !< The number of layers at the closed faces, by default 0 [nondim]
  real :: tol ! The relative tolerance [nondim].  Without the Boussinesq approximation the buoyancy is found from the
               ! specific volume derivatives at the in situ density, which is within 2% of the reference density.
  real :: wall_n ! The expected number of layers at the closed faces [nondim]
  integer :: i, j ! Horizontal indices

  tol = merge(1.0e-9, 0.03, fx%GV%Boussinesq)
  wall_n = 0.0 ; if (present(wall)) wall_n = wall
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc-1,fx%G%iec
    call check_real(error, st%visc%nkml_visc_u(i,j), expected, thr=tol*expected, &
                    more=label//": u-point "//to_str(i)//","//to_str(j))
  enddo ; enddo
  do j=fx%G%jsc,fx%G%jec-1 ; do i=fx%G%isc,fx%G%iec
    call check_real(error, st%visc%nkml_visc_v(i,j), expected, thr=tol*expected, &
                    more=label//": v-point "//to_str(i)//","//to_str(j))
  enddo ; enddo
  do i=fx%G%isc,fx%G%iec
    call check_real(error, st%visc%nkml_visc_v(i,fx%G%jsc-1), wall_n, thr=0.0, &
                    more=label//": southern wall "//to_str(i))
    call check_real(error, st%visc%nkml_visc_v(i,fx%G%jec), wall_n, thr=0.0, &
                    more=label//": northern wall "//to_str(i))
  enddo
end subroutine check_nkml

!> The routine returns without doing anything unless there is a dynamic viscous mixed layer or there are ice shelves
subroutine test_ml_none(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(sv_state), target :: st ! The state of the test

  call sv_setup(fx, st, "sv_ml_none", [character(len=60) ::])
  call run_ml(fx, st)
  call check(error, allocated(st%visc%nkml_visc_u) .or. allocated(st%visc%tbl_thick_shelf_u), .false., &
             more="no viscous surface layer arrays are allocated")
  call sv_finish(fx, st)
end subroutine test_ml_none

!> The viscous mixed layer in a uniformly stratified column, with a wind stress that has zonal and meridional
!! components, so that the squared momentum change is that of the magnitude of the stress, whether this is found at
!! u-points or v-points.  The wind stress is chosen to give a mixed layer that is a single layer, that has a part of a
!! second layer, a part of a third layer, or the whole column when there is no stratification.
subroutine test_ml_dynamic(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(sv_state), target :: st ! The state of the test
  real, parameter :: dR = 0.001 ! The density difference between layers [kg m-3]
  real :: m_target(5), dT(5), tau, uh2, expected ! The squared momentum change [m4 s-2], layer temperature step [degC],
                      ! stress magnitude [Pa], squared momentum change [m4 s-2] and expected layers
  real :: hand(5), g2 ! The expected layers by hand [nondim], and the reduced gravity times thickness at the
                      ! base of the second layer, (g / rho0) dR H [m2 s-2]
  integer :: n ! A case index

  m_target = [2.0, 20.0, 200.0, 1.0e5, 20.0] ; dT = [dR / 0.2, dR / 0.2, dR / 0.2, dR / 0.2, 0.0]
  call sv_setup(fx, st, "sv_ml_dyn", [character(len=60) :: 'DYNAMIC_VISCOUS_ML = True', 'BULK_RI_ML_VISC = 1.0'])
  ! The criterion is met within the first layer (a single layer) if the squared momentum is less than 100**2 g2, which
  ! is 9.5 here, and within the second layer if it is less than 200**2 g2, which is 38, with the thickness of the
  ! mixed layer, in layers, of 1 + (sqrt(M / g2) - 100) / 100 = 1.45 for 20 m4 s-2.  For 200 m4 s-2 there are
  ! 2 + (sqrt(M / (3 g2)) - 200) / 100, as g' is three times larger at the base of layer 3.
  g2 = (g_mks(fx) / rho0_mks(fx)) * dR * h_m
  hand = [1.0, 1.0 + (sqrt(20.0 / g2) - 100.0) / 100.0, 2.0 + (sqrt(200.0 / (3.0 * g2)) - 200.0) / 100.0, 5.0, 5.0]
  do n=1,5
    call set_strat(fx, st, dT(n))
    tau = sqrt(m_target(n)) * rho0_mks(fx) / 3600.0
    call set_forces(fx, st, 0.6 * tau, 0.8 * tau, 0.01)
    call run_ml(fx, st)
    uh2 = (3600.0 * tau / rho0_mks(fx))**2
    expected = ml_expect(fx, merge(dR, 0.0, n < 5), uh2, 1.0, 0.0)
    call check_real(error, expected, hand(n), thr=1.0e-9, more="the expected layers of case "//to_str(n)//" by hand")
    call check_nkml(error, fx, st, expected, "viscous mixed layer case "//to_str(n))
    call end_forces(st)
  enddo
  call check_real(error, ml_expect(fx, dR, 20.0, 1.0, 0.0), 1.0 + (sqrt(20.0 / ((g_mks(fx) / rho0_mks(fx)) * dR * &
                  h_m)) - h_m) / h_m, thr=1.0e-12, more="the second case is partway through the second layer")
  call sv_finish(fx, st)
end subroutine test_ml_dynamic

!> The same viscous mixed layers are found with layer densities in place of an equation of state
subroutine test_ml_dynamic_rlay(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(sv_state), target :: st ! The state of the test
  real, parameter :: dR = 0.001 ! The density difference between layers [kg m-3]
  real :: m_target(3), tau, uh2 ! The squared momentum changes of the cases [m4 s-2], stress [Pa] and squared momentum
                                ! [m4 s-2]
  integer :: n, k ! Case and layer indices

  m_target = [2.0, 20.0, 200.0]
  call sv_setup(fx, st, "sv_ml_rlay", [character(len=60) :: 'DYNAMIC_VISCOUS_ML = True', 'BULK_RI_ML_VISC = 1.0'], &
      eos=.false.)
  allocate(st%Rlay_save(fx%GV%ke), source=fx%GV%Rlay(:))
  do k=1,fx%GV%ke
    fx%GV%Rlay(k) = (1030.0 + dR * real(k)) * fx%US%kg_m3_to_R
  enddo
  do n=1,3
    tau = sqrt(m_target(n)) * rho0_mks(fx) / 3600.0
    call set_forces(fx, st, 0.6 * tau, 0.8 * tau, 0.01)
    call run_ml(fx, st)
    uh2 = (3600.0 * tau / rho0_mks(fx))**2
    call check_nkml(error, fx, st, ml_expect(fx, dR, uh2, 1.0, 0.0), "layer density mixed layer case "//to_str(n))
    call end_forces(st)
  enddo
  fx%GV%Rlay(:) = st%Rlay_save(:)
  deallocate(st%Rlay_save)
  call sv_finish(fx, st)
end subroutine test_ml_dynamic_rlay

!> The decay of the turbulent kinetic energy over a scale of the Ekman depth reduces the bulk Richardson number by
!! exp(-h f TKE_DECAY / u*), where f is the Coriolis parameter, or a blend of it with twice the rotation rate if
!! ML_OMEGA_FRAC is not zero, as sqrt((1 - of) f**2 + of 4 omega**2), which makes the mixed layer shallower.
subroutine test_ml_decay(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(sv_state), target :: st ! The state of the test
  real, parameter :: dR = 0.001, omega = 7.2921e-5, ustar = 0.01 ! Density step [kg m-3], rotation rate [s-1], u* [m
                                                                 ! s-1]
  real :: omf(3), absf, tau, uh2, e0, e1 ! The values of ML_OMEGA_FRAC, the effective Coriolis parameter [s-1], the
                      ! stress [Pa], squared momentum change [m4 s-2], and the mixed layer layers without and with decay
  integer :: n ! A case index

  omf = [0.0, 0.5, 1.0]
  do n=1,3
    call sv_setup(fx, st, "sv_ml_decay"//to_str(n), [character(len=60) :: 'DYNAMIC_VISCOUS_ML = True', &
                  'BULK_RI_ML_VISC = 1.0', 'TKE_DECAY_VISC = 1.0', 'ML_OMEGA_FRAC = '//merge('0.0', merge('0.5', &
                      '1.0', n==2), n==1)])
    tau = sqrt(1.0e3) * rho0_mks(fx) / 3600.0
    uh2 = (3600.0 * tau / rho0_mks(fx))**2
    call set_strat(fx, st, dR / 0.2)
    call set_forces(fx, st, 0.6 * tau, 0.8 * tau, ustar)
    call run_ml(fx, st)
    absf = sqrt((1.0 - omf(n)) * f_cor**2 + omf(n) * 4.0 * omega**2)
    e0 = ml_expect(fx, dR, uh2, 1.0, 0.0)
    e1 = ml_expect(fx, dR, uh2, 1.0, absf / ustar)
    call check(error, e1 < e0, .true., more="decay reduces the depth of the mixed layer for case "//to_str(n))
    call check_nkml(error, fx, st, e1, "mixed layer with decay, case "//to_str(n))
    call end_forces(st)
    call sv_finish(fx, st)
  enddo
end subroutine test_ml_decay

!> Under an ice shelf, the top boundary layer is found like the bottom layer but from the top, with the friction
!! velocity from the velocity over the top HTBL_SHELF, so the thickness and viscosity are those of the bottom
!! boundary layer formulas, using the minimum thickness HTBL_SHELF_MIN and the minimum viscosity KV_TBL_MIN, where the
!! shelf covers the velocity point, and zero elsewhere.  The velocity profile that is 0.4 m/s at the top and 0.2 m/s
!! below it is averaged over the top 150 m.
subroutine test_ml_shelf(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(sv_state), target :: st ! The state of the test
  real, parameter :: ubg = 0.05, dT = 0.5 ! The background velocity [m s-1] and the layer temperature step [degC]
  real :: uprof(5), mag(5) ! The velocity of the layers [m s-1] and its magnitude with the background velocity [m s-1]
  real :: ustar, hN, tbl, kv ! The friction velocity [m s-1], stratified thickness [m], expected layer thickness [m] and
                            ! viscosity [m2 s-1]
  integer :: i, j, k, n, ieos ! Indices

  uprof = [0.4, 0.2, 0.1, 0.1, 0.1] ; mag(:) = sqrt(uprof(:)**2 + ubg**2)
  do ieos=1,2
    call sv_setup(fx, st, "sv_shelf"//to_str(ieos), [character(len=60) :: 'DRAG_BG_VEL = 0.05', 'HTBL_SHELF = 150.0', &
                  'HTBL_SHELF_MIN = 3.0', 'KV_TBL_MIN = 2.0e-4'], eos=(ieos == 1))
    if (ieos == 2) then
      allocate(st%Rlay_save(fx%GV%ke), source=fx%GV%Rlay(:))
      do k=1,fx%GV%ke
        fx%GV%Rlay(k) = (1030.0 + 0.1 * real(k)) * fx%US%kg_m3_to_R
      enddo
    endif
    call set_strat(fx, st, dT)
    call set_forces(fx, st, 0.0, 0.0, 0.01, shelf=.true.)
    st%frac_u(fx%G%isc:fx%G%isc+2,fx%G%jsc:fx%G%jec) = 1.0 ; st%frac_u(fx%G%isc+2,fx%G%jsc+1) = 0.5
    st%frac_v(fx%G%isc+1:fx%G%isc+3,fx%G%jsc:fx%G%jec-1) = 1.0
    do k=1,fx%GV%ke
      st%u(:,:,k) = uprof(k) * fx%US%m_s_to_L_T
    enddo
    call run_ml(fx, st)
    ustar = sqrt(cdrag) * (100.0 * mag(1) + 50.0 * mag(2)) / 150.0
    hN = strat_thickness(0.2 * dT * h_m, fx%GV%ke, ustarsq_mks(fx, ustar))
    tbl = bbl_formula(hN, ustar, 3.0)
    kv = max(2.0e-4, sqrt(cdrag) * ustar * tbl)
    call check(error, (hN > h_m) .and. (hN < 2.0 * h_m), .true., more="the case entrains a layer and part of a second")
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc-1,fx%G%iec
      if (st%frac_u(i,j) > 0.0) then
        call check_real(error, st%visc%tbl_thick_shelf_u(i,j) * fx%US%Z_to_m, tbl, thr=1.0e-9*tbl, &
                        more="shelf layer thickness at the u-point "//to_str(i)//","//to_str(j))
        call check_real(error, st%visc%Kv_tbl_shelf_u(i,j) * fx%GV%HZ_T_to_m2_s, kv, thr=1.0e-9*kv, &
                        more="shelf layer viscosity at the u-point "//to_str(i)//","//to_str(j))
      else
        call check_real(error, st%visc%tbl_thick_shelf_u(i,j), 0.0, thr=0.0, &
                        more="no shelf layer at the u-point "//to_str(i)//","//to_str(j))
        call check_real(error, st%visc%Kv_tbl_shelf_u(i,j), 0.0, thr=0.0, &
                        more="no shelf layer viscosity at the u-point "//to_str(i)//","//to_str(j))
      endif
    enddo ; enddo
    ! At the v-points, the flow is zonal, so the zonal velocity is the average of the four u-points around it.
    do j=fx%G%jsc,fx%G%jec-1 ; do i=fx%G%isc,fx%G%iec
      if (st%frac_v(i,j) > 0.0) then
        call check_real(error, st%visc%tbl_thick_shelf_v(i,j) * fx%US%Z_to_m, tbl, thr=1.0e-9*tbl, &
                        more="shelf layer thickness at the v-point "//to_str(i)//","//to_str(j))
        call check_real(error, st%visc%Kv_tbl_shelf_v(i,j) * fx%GV%HZ_T_to_m2_s, kv, thr=1.0e-9*kv, &
                        more="shelf layer viscosity at the v-point "//to_str(i)//","//to_str(j))
      else
        call check_real(error, st%visc%tbl_thick_shelf_v(i,j), 0.0, thr=0.0, &
                        more="no shelf layer at the v-point "//to_str(i)//","//to_str(j))
      endif
    enddo ; enddo
    call end_forces(st)
    if (ieos == 2) then
      fx%GV%Rlay(:) = st%Rlay_save(:)
      deallocate(st%Rlay_save)
    endif
    call sv_finish(fx, st)
  enddo
end subroutine test_ml_shelf

! ----------------------------------------------------------------------------------------------------------------
!  Restart registration
! ----------------------------------------------------------------------------------------------------------------

!> Which of the fields of the visc type are allocated or associated after the registration of restart fields, which
!! depends on which parameterizations are used, as a string of letters
function registered(visc) result(s)
  type(vertvisc_type), intent(in) :: visc !< The viscosities
  character(len=:), allocatable :: s !< The letters of the fields that are present

  s = ''
  if (associated(visc%Kd_shear)) s = s//'D'
  if (associated(visc%Kv_shear)) s = s//'V'
  if (associated(visc%Kv_shear_Bu)) s = s//'B'
  if (associated(visc%TKE_turb)) s = s//'T'
  if (associated(visc%Kv_slow)) s = s//'S'
  if (associated(visc%MLD)) s = s//'M'
  if (associated(visc%h_ML)) s = s//'H'
  if (associated(visc%h_ML_param)) s = s//'P'
  if (associated(visc%MLD_param)) s = s//'Q'
  if (associated(visc%sfc_buoy_flx)) s = s//'F'
  if (associated(visc%Lam2)) s = s//'L'
  if (allocated(visc%taux_shelf)) s = s//'X'
end function registered

!> The fields that are registered for restarts depend on the schemes that are used: the shear-driven diffusivity
!! and viscosity with KPP, ePBL, kappa shear and the other shear-driven schemes, the viscosity at vertices for kappa
!! shear at the vertices, the slow viscosity of KPP, the mixed layer depth and thickness for the mixed layer
!! restratification and other schemes that use the mixed layer, and the shelf stresses.
subroutine test_register_restarts(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(sv_state), target :: st ! The state of the test
  type(vertvisc_type) :: visc ! The viscosities of a case
  type(MOM_restart_CS), pointer :: restart_CS => NULL() ! The restart control structure of a case
  character(len=60) :: lines(4, 13) ! The parameters of the cases
  character(len=12) :: expect(13) ! The expected fields of the cases
  logical :: shelf(13) ! True if the case has an ice shelf
  integer :: n, nl(13) ! A case index and the number of parameter lines of each case

  lines(:,:) = '' ; nl(:) = 1
  lines(1,1) = 'ADIABATIC = False' ; expect(1) = ''
  lines(1,2) = 'ENERGETICS_SFC_PBL = True' ; expect(2) = 'DV'
  lines(1,3) = 'USE_KPP = True' ; expect(3) = 'DVS'
  lines(1,4) = 'USE_JACKSON_PARAM = True' ; expect(4) = 'DVT'
  lines(1,5) = 'USE_JACKSON_PARAM = True' ; lines(2,5) = 'VERTEX_SHEAR = True' ; nl(5) = 2 ; expect(5) = 'DBT'
  lines(1,6) = 'MLE_USE_PBL_MLD = True' ; expect(6) = 'MHF'
  lines(1,7) = 'DO_BRINE_PLUME = True' ; expect(7) = 'HPQ'
  lines(1,8) = 'ADIABATIC = True' ; lines(2,8) = 'USE_JACKSON_PARAM = True' ; nl(8) = 2 ; expect(8) = ''
  lines(1,9) = 'HFREEZE = 10.0' ; expect(9) = 'H'
  lines(1,10) = 'USE_NEUTRAL_DIFFUSION = True' ; lines(2,10) = 'NDIFF_INTERIOR_ONLY = True'
  nl(10) = 2 ; expect(10) = 'H'
  lines(1,11) = 'USE_IDEAL_AGE_TRACER = True' ; expect(11) = 'H'
  lines(1,12) = 'USE_PP81 = True' ; expect(12) = 'DV'
  lines(1,13) = 'USE_CVMix_CONVECTION = True' ; expect(13) = 'DV'
  shelf(:) = .false. ; shelf(1) = .true. ; expect(1) = 'X'
  do n=1,13
    call test_fixture_init(fx, "sv_register"//to_str(n), [character(len=60) :: 'HBBL = 100.0', 'KV = 1.0e-4', &
                           lines(1:nl(n),n)])
    call restart_init(fx%PF, restart_CS)
    call set_visc_register_restarts(fx%G%HI, fx%G, fx%GV, fx%US, fx%PF, visc, restart_CS, shelf(n))
    call check(error, registered(visc), trim(expect(n)), more="restart fields registered for case "//to_str(n)//": "// &
               trim(lines(1,n)))
    if (shelf(n)) call check(error, allocated(visc%tauy_shelf), .true., &
        more="the shelf stresses are allocated together")
    call restart_end(restart_CS)
    if (associated(visc%Kd_shear)) deallocate(visc%Kd_shear)
    if (associated(visc%Kv_shear)) deallocate(visc%Kv_shear)
    if (associated(visc%Kv_shear_Bu)) deallocate(visc%Kv_shear_Bu)
    if (associated(visc%TKE_turb)) deallocate(visc%TKE_turb)
    if (associated(visc%Kv_slow)) deallocate(visc%Kv_slow)
    if (associated(visc%MLD)) deallocate(visc%MLD)
    if (associated(visc%h_ML)) deallocate(visc%h_ML)
    if (associated(visc%h_ML_param)) deallocate(visc%h_ML_param)
    if (associated(visc%MLD_param)) deallocate(visc%MLD_param)
    if (associated(visc%sfc_buoy_flx)) deallocate(visc%sfc_buoy_flx)
    if (allocated(visc%taux_shelf)) deallocate(visc%taux_shelf, visc%tauy_shelf)
    call test_fixture_end(fx)
  enddo
end subroutine test_register_restarts

! ----------------------------------------------------------------------------------------------------------------
!  Input files
! ----------------------------------------------------------------------------------------------------------------

!> Write a file with a field at tracer points that has the value base + di * ((i - isc) mod 6) + dj * (j - jsc), which
!! is periodic in the zonal direction as the domain is
subroutine write_field_file(fx, filename, varname, base, di, dj)
  type(test_fixture_type), intent(in) :: fx       !< The model setup
  character(len=*),        intent(in) :: filename !< The name of the file
  character(len=*),        intent(in) :: varname  !< The name of the variable
  real,                    intent(in) :: base     !< The value at the first point of the computational domain [A]
  real,                    intent(in) :: di       !< The change in the value for each point in the i-direction [A]
  real,                    intent(in) :: dj       !< The change in the value for each point in the j-direction [A]
  ! Local variables
  type(MOM_infra_file) :: io ! The file
  type(vardesc) :: vars(1) ! The description of the field
  type(MOM_field) :: fields(1) ! The field in the file
  real, allocatable :: a(:,:) ! The field to write [A]
  integer :: i, j

  vars(1) = var_desc(trim(varname), "1", "A field for the unit tests", z_grid='1', t_grid='1')
  call create_MOM_file(io, filename, vars, 1, fields, SINGLE_FILE, G=fx%G)
  allocate(a(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.0)
  do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    a(i,j) = base + di * real(modulo(i - fx%G%isc, 6)) + dj * real(j - fx%G%jsc)
  enddo ; enddo
  call MOM_write_field(io, fields(1), fx%G%Domain, a)
  call io%close()
end subroutine write_field_file

!> The value of the field written by write_field_file at a tracer point
real function field_value(fx, base, di, dj, i, j)
  type(test_fixture_type), intent(in) :: fx   !< The model setup
  real,                    intent(in) :: base !< The value at the first point of the computational domain [A]
  real,                    intent(in) :: di   !< The change in the value for each point in the i-direction [A]
  real,                    intent(in) :: dj   !< The change in the value for each point in the j-direction [A]
  integer,                 intent(in) :: i    !< The i-index of the point
  integer,                 intent(in) :: j    !< The j-index of the point

  field_value = base + di * real(modulo(i - fx%G%isc, 6)) + dj * real(j - fx%G%jsc)
end function field_value

!> A spatially varying scaling of the drag coefficient is read from a file at tracer points and averaged to the velocity
!! points, so that the drag coefficient at a u-point is the coefficient times the mean of the factors of the
!! two tracer points.  The friction velocity that sets the thickness of the boundary layer follows from the local drag
!! coefficient, as does the viscosity.  The scaling varies in the meridional direction only, because with a scaling
!! that varies zonally the viscosity of a point is found with the square root of the drag coefficient that was
!! set at the last point of the row in the calculation of the friction velocity, not the one at its own point, so
!! the viscosity can only be checked where the scaling is the same along a row.
subroutine test_cdrag_map(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(sv_state), target :: st ! The state of the test
  real :: cdu, cdv, ustar, bbl ! The drag coefficients at a u-point and v-point [nondim], friction velocity [m s-1] and
                               ! thickness [m]
  integer :: i, j ! Indices
  real, parameter :: ubar = 0.3, vbar = 0.1, ubg = 0.02 ! The speeds of the flow and the background velocity [m s-1]

  call test_fixture_init(fx, "sv_cdrag_file")
  call write_field_file(fx, "sv_cdrag.nc", "cdrag_scale", 1.0, 0.0, 0.05)
  call test_fixture_end(fx)
  call sv_setup(fx, st, "sv_cdrag", [character(len=60) :: 'CDRAG_MAP = True', 'CDRAG_FILE = "sv_cdrag.nc"', &
                'CDRAG_VAR = "cdrag_scale"', 'DRAG_BG_VEL = 0.02'])
  call check(error, st%CS%bottomdragmap, .true., more="CDRAG_MAP is set")
  call set_flow(fx, st, ubar, vbar)
  call run_bbl(fx, st)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc-1,fx%G%iec
    cdu = cdrag * 0.5 * (field_value(fx, 1.0, 0.0, 0.05, i, j) + field_value(fx, 1.0, 0.0, 0.05, i+1, j))
    call check_real(error, st%CS%cdrag_u(i,j), cdu, thr=1.0e-12, &
        more="drag coefficient at the u-point "//to_str(i)//","//to_str(j))
    ustar = sqrt(cdu * (ubar**2 + vbar**2 + ubg**2))
    bbl = bbl_formula(5.0 * h_m, ustar, 0.0)
    call check_real(error, st%visc%bbl_thick_u(i,j) * fx%US%Z_to_m, bbl, thr=1.0e-9*bbl, &
                    more="thickness at the u-point "//to_str(i)//","//to_str(j))
    call check_real(error, st%visc%Kv_bbl_u(i,j) * fx%GV%HZ_T_to_m2_s, sqrt(cdu) * ustar * bbl, &
                    thr=1.0e-9*sqrt(cdu) * ustar * bbl, more="viscosity at the u-point "//to_str(i)//","//to_str(j))
  enddo ; enddo
  do j=fx%G%jsc,fx%G%jec-1 ; do i=fx%G%isc,fx%G%iec
    cdv = cdrag * 0.5 * (field_value(fx, 1.0, 0.0, 0.05, i, j) + field_value(fx, 1.0, 0.0, 0.05, i, j+1))
    call check_real(error, st%CS%cdrag_v(i,j), cdv, thr=1.0e-12, &
        more="drag coefficient at the v-point "//to_str(i)//","//to_str(j))
    ustar = sqrt(cdv * (ubar**2 + vbar**2 + ubg**2))
    bbl = bbl_formula(5.0 * h_m, ustar, 0.0)
    call check_real(error, st%visc%bbl_thick_v(i,j) * fx%US%Z_to_m, bbl, thr=1.0e-9*bbl, &
                    more="thickness at the v-point "//to_str(i)//","//to_str(j))
    call check_real(error, st%visc%Kv_bbl_v(i,j) * fx%GV%HZ_T_to_m2_s, sqrt(cdv) * ustar * bbl, &
                    thr=1.0e-9*sqrt(cdv) * ustar * bbl, more="viscosity at the v-point "//to_str(i)//","//to_str(j))
  enddo ; enddo
  deallocate(st%CS%cdrag_u, st%CS%cdrag_v)
  call sv_finish(fx, st)
end subroutine test_cdrag_map

!> With BBL_USE_TIDAL_BG, the background velocity that is added in quadrature to the velocity is the root mean square
!! tidal amplitude read from a file, in place of DRAG_BG_VEL, so that at a velocity point the square of the background
!! velocity is the mean of the squared amplitudes of the two tracer points, times the factor TIDEAMP_FACTOR
!! squared, which is 1 by default.
subroutine test_tidal_bg(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(sv_state), target :: st ! The state of the test
  real :: u2bg, ustar, bbl, a1, a2 ! The squared background velocity [m2 s-2], friction velocity [m s-1], thickness
                                   ! [m] and
                                   ! the tidal amplitudes of two points [m s-1]
  integer :: i, j, n ! Indices
  real, parameter :: ubar = 0.3, vbar = 0.1 ! The speeds of the flow [m s-1]
  real, parameter :: fac(2) = [-1.0, 0.5] ! The values of TIDEAMP_FACTOR, negative for the default of one

  call test_fixture_init(fx, "sv_tideamp_file")
  call write_field_file(fx, "sv_tideamp.nc", "tideamp", 0.02, 0.005, 0.002)
  call test_fixture_end(fx)
  do n=1,2
    call sv_setup(fx, st, "sv_tideamp"//to_str(n), [character(len=60) :: 'BBL_USE_TIDAL_BG = True', &
                  'TIDEAMP_FILE = "sv_tideamp.nc"', 'TIDEAMP_VARNAME = "tideamp"', &
                  merge('TIDEAMP_FACTOR = -1.0', 'TIDEAMP_FACTOR = 0.5 ', n==1)])
    call set_flow(fx, st, ubar, vbar)
    call run_bbl(fx, st)
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc-1,fx%G%iec
      a1 = field_value(fx, 0.02, 0.005, 0.002, i, j) ; a2 = field_value(fx, 0.02, 0.005, 0.002, i+1, j)
      u2bg = 0.5 * (a1**2 + a2**2)
      if (n == 2) u2bg = fac(n)**2 * u2bg
      ustar = sqrt(cdrag * (ubar**2 + vbar**2 + u2bg))
      bbl = bbl_formula(5.0 * h_m, ustar, 0.0)
      call check_real(error, st%visc%bbl_thick_u(i,j) * fx%US%Z_to_m, bbl, thr=1.0e-9*bbl, &
                      more="thickness at the u-point "//to_str(i)//","//to_str(j)//" case "//to_str(n))
      call check_real(error, st%visc%Kv_bbl_u(i,j) * fx%GV%HZ_T_to_m2_s, sqrt(cdrag) * ustar * bbl, &
                      thr=1.0e-9*sqrt(cdrag) * ustar * bbl, more="viscosity at the u-point "//to_str(i)//","//to_str(j))
    enddo ; enddo
    do j=fx%G%jsc,fx%G%jec-1 ; do i=fx%G%isc,fx%G%iec
      a1 = field_value(fx, 0.02, 0.005, 0.002, i, j) ; a2 = field_value(fx, 0.02, 0.005, 0.002, i, j+1)
      u2bg = 0.5 * (a1**2 + a2**2)
      if (n == 2) u2bg = fac(n)**2 * u2bg
      ustar = sqrt(cdrag * (ubar**2 + vbar**2 + u2bg))
      bbl = bbl_formula(5.0 * h_m, ustar, 0.0)
      call check_real(error, st%visc%bbl_thick_v(i,j) * fx%US%Z_to_m, bbl, thr=1.0e-9*bbl, &
                      more="thickness at the v-point "//to_str(i)//","//to_str(j)//" case "//to_str(n))
    enddo ; enddo
    deallocate(st%CS%tideamp)
    call sv_finish(fx, st)
  enddo
end subroutine test_tidal_bg

!> Set the salinity of layer k of every column so that its density at the temperature of the layer is rho_mks, with a
!! linear equation of state whose density increases by 0.8 kg m-3 for each ppt of salinity
subroutine set_layer_density(fx, st, k, rho_mks)
  type(test_fixture_type), intent(in)    :: fx  !< The model setup
  type(sv_state),          intent(inout) :: st  !< The state
  integer,                 intent(in)    :: k   !< The layer
  real,                    intent(in)    :: rho_mks !< The density that the layer is to have [kg m-3]
  real :: rho0(1), p(1) ! The density of the layer with its present salinity [R ~> kg m-3] and the pressure
                    ! [R L2 T-2 ~> Pa]

  p(1) = st%tv%P_Ref
  call calculate_density(st%T(fx%G%isc,fx%G%jsc,k:k), st%S(fx%G%isc,fx%G%jsc,k:k), p, rho0, st%EOS)
  st%S(:,:,k) = st%S(:,:,k) + ((rho_mks - rho0(1)*fx%US%R_to_kg_m3) / 0.8) * fx%US%ppt_to_S
end subroutine set_layer_density

!> The bottom boundary layer of a column with mixed and buffer layers at the top, in which the stratification limit
!! uses the density of the mixed and buffer layers from the equation of state and the target densities of the layers
!! below them.  The energy to entrain the bottom layers is the same as without mixed layers when the densities
!! of the mixed and buffer layers are their target densities, so the thickness is the same, and the expected value
!! is the one of the stratified column.  Mixed layers that are much lighter than the layers below them cannot be
!! entrained by the energy available, so that only two and a part of a third layers are mixed.
subroutine test_bbl_bulk_ml(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(sv_state), target :: st ! The state of the test
  real, parameter :: ubg = 0.1, dR = 0.1 ! The background velocity [m s-1] and layer density step [kg m-3]
  real, allocatable :: Rlay_save(:) ! The layer densities of the vertical grid, to restore [R ~> kg m-3]
  real :: thresh(3), ubar, ustar, hN, bbl ! The energy available [kg m-2], the speed [m s-1], the friction velocity
                                          ! [m s-1], the stratified thickness and the layer thickness [m]
  integer :: n, k, nkml_save, nkmb_save ! A case index, a layer index and the saved numbers of layers

  thresh = [70.0, 70.0, 20.0]
  nkml_save = -1 ; nkmb_save = -1
  do n=1,3
    call sv_setup(fx, st, "sv_bbl_bulk"//to_str(n), [character(len=60) :: 'DRAG_BG_VEL = 0.1', 'BBL_USE_EOS = False'])
    if (n > 1) then
      nkml_save = fx%GV%nkml ; nkmb_save = fx%GV%nk_rho_varies
      fx%GV%nkml = 2 ; fx%GV%nk_rho_varies = 3
    endif
    allocate(Rlay_save(fx%GV%ke), source=fx%GV%Rlay(:))
    do k=1,fx%GV%ke
      fx%GV%Rlay(k) = (1030.0 + dR * real(k)) * fx%US%kg_m3_to_R
    enddo
    ! The densities of the mixed and buffer layers are the target ones, or much lighter
    do k=1,3
      call set_layer_density(fx, st, k, merge(1030.0 + dR * real(k), 1020.0, n < 3))
    enddo
    ! The energy available, 400 rho0 ustar**2 / g, sets the friction velocity
    ustar = sqrt(thresh(n) * g_mks(fx) / (400.0 * rho0_mks(fx)))
    ubar = sqrt(ustar**2 / cdrag - ubg**2)
    call set_flow(fx, st, ubar, 0.0)
    call run_bbl(fx, st)
    if (n < 3) then
      ! Layers 5, 4 and 3 are entrained at 10, 20 and 30 kg m-2 more each, and the energy covers 60 of the 70
      hN = strat_thickness(dR * h_m, fx%GV%ke, thresh(n))
      call check_real(error, hN, 350.0, thr=1.0e-9, more="the stratified thickness is three layers and a half")
    else
      ! The bottom layer takes 10 kg m-2 and the layer above it needs 20 kg m-2 more, of which half is available.
      hN = h_m * (1.0 + sqrt((thresh(n) - dR * h_m) / (2.0 * dR * h_m)))
      call check_real(error, hN, 100.0 * (1.0 + sqrt(0.5)), thr=1.0e-9, &
                      more="the stratified thickness with light mixed layers is a layer and part of another")
    endif
    bbl = bbl_formula(hN, ustar, 0.0)
    call check_bbl_uniform(error, fx, st, bbl, sqrt(cdrag) * ustar * bbl, "bulk mixed layer case "//to_str(n), 1.0e-9)
    fx%GV%Rlay(:) = Rlay_save(:)
    deallocate(Rlay_save)
    if (n > 1) then ; fx%GV%nkml = nkml_save ; fx%GV%nk_rho_varies = nkmb_save ; endif
    call sv_finish(fx, st)
  enddo
end subroutine test_bbl_bulk_ml

!> The viscous mixed layer always includes the nkml mixed layers of the vertical grid, so it is nkml layers where
!! the bulk Richardson criterion is met immediately below them, and otherwise it extends as it does without them
!! to the layer in which the criterion is met.  At the closed faces it is nkml layers.
subroutine test_ml_bulk(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(sv_state), target :: st ! The state of the test
  real, parameter :: dR = 0.001 ! The density difference between layers [kg m-3]
  real :: m_target(5), dT(5), tau, uh2, expected ! The squared momentum change [m4 s-2], layer temperature step [degC],
                      ! stress magnitude [Pa], squared momentum change [m4 s-2] and expected layers
  integer :: n, nkml_save, nkmb_save ! A case index and the saved numbers of layers

  m_target = [2.0, 20.0, 200.0, 1.0e5, 20.0] ; dT = [dR / 0.2, dR / 0.2, dR / 0.2, dR / 0.2, 0.0]
  call sv_setup(fx, st, "sv_ml_bulk", [character(len=60) :: 'DYNAMIC_VISCOUS_ML = True', 'BULK_RI_ML_VISC = 1.0'])
  nkml_save = fx%GV%nkml ; nkmb_save = fx%GV%nk_rho_varies
  fx%GV%nkml = 2 ; fx%GV%nk_rho_varies = 3
  do n=1,5
    call set_strat(fx, st, dT(n))
    tau = sqrt(m_target(n)) * rho0_mks(fx) / 3600.0
    call set_forces(fx, st, 0.6 * tau, 0.8 * tau, 0.01)
    call run_ml(fx, st)
    uh2 = (3600.0 * tau / rho0_mks(fx))**2
    expected = ml_expect(fx, merge(dR, 0.0, n < 5), uh2, 1.0, 0.0, nkml=2)
    call check(error, expected >= 2.0, .true., more="the viscous mixed layer is at least the mixed layers, case "// &
               to_str(n))
    call check_nkml(error, fx, st, expected, "viscous mixed layer with mixed layers, case "//to_str(n), wall=2.0)
    call end_forces(st)
  enddo
  ! The weakest stress is not enough to go beyond the two mixed layers, which are the minimum
  call check_real(error, ml_expect(fx, dR, 4.0e-3, 1.0, 0.0, nkml=2), 2.0, thr=0.0, &
                  more="a weak stress leaves the mixed layers of the vertical grid")
  fx%GV%nkml = nkml_save ; fx%GV%nk_rho_varies = nkmb_save
  call sv_finish(fx, st)
end subroutine test_ml_bulk

!> Set up a test with an open boundary, whose parameters are in the parameter file of the fixture with those of the
!! boundary layer calculation
subroutine begin_obc(fx, st, oc, name, lines, segments)
  type(test_fixture_type), intent(inout) :: fx !< The model setup
  type(sv_state), target,  intent(inout) :: st !< The state, which is allocated here
  type(obc_case),          intent(inout) :: oc !< The open boundary structure and copy of the grid
  character(len=*),        intent(in)    :: name !< The name of the test
  character(len=*),        intent(in)    :: lines(:) !< Lines of MOM_input text for the boundary layers
  character(len=*),        intent(in)    :: segments(:) !< Lines of MOM_input text for the open boundaries
  type(ocean_OBC_type), pointer :: OBC ! The open boundaries

  call begin_case(fx, name, [character(len=100) :: 'HBBL = 150.0', 'KV = 1.0e-4', 'EQN_OF_STATE = "LINEAR"', &
                             lines, segments], oc)
  OBC => oc%OBC
  call sv_setup(fx, st, name, [character(len=60) ::], OBC=OBC)
end subroutine begin_obc

!> Release a test with an open boundary
subroutine end_obc(fx, st, oc)
  type(test_fixture_type), intent(inout) :: fx !< The model setup
  type(sv_state),          intent(inout) :: st !< The state
  type(obc_case),          intent(inout) :: oc !< The open boundary structure and copy of the grid

  call sv_finish(fx, st)
  call open_boundary_end(oc%OBC)
  call destroy_dyn_horgrid(oc%dG)
end subroutine end_obc

!> At an open boundary the thicknesses and the properties of the layers at the velocity points are those of the
!! interior side, not the average of the two sides.  With columns that are 100 m thick to the west of an eastern
!! boundary and 200 m thick to the east of it, the boundary layer at the boundary is that of an unstratified
!! 500 m column.  Without the boundary the flow from the thin to the thick column uses the harmonic mean of the two
!! thicknesses, 133.3 m.  Points that are not on the boundary use the thickness of their columns.
subroutine test_bbl_obc(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(sv_state), target :: st ! The state of the test
  type(obc_case) :: oc ! The open boundary structure and the copy of the grid
  real :: ustar, urms, bbl_thin, bbl_thick, bbl_mean ! The friction velocity [m s-1], speed [m s-1] and expected
                                       ! boundary layer thicknesses [m]
  real :: tau, expected ! The wind stress [Pa] and the expected number of layers in the mixed layer [nondim]
  integer :: i, j, io ! Indices, and the offset of the global index of the boundary

  call begin_obc(fx, st, oc, "sv_obc_bbl", [character(len=100) :: 'DRAG_BG_VEL = 0.02', &
                 'DYNAMIC_VISCOUS_ML = True', 'BULK_RI_ML_VISC = 1.0'], &
                 [character(len=100) :: 'OBC_NUMBER_OF_SEGMENTS = 1', 'OBC_SEGMENT_001 = "I=3,J=0:N,SIMPLE"'])
  io = fx%G%isc - 1
  do j=fx%G%jsd,fx%G%jed ; do i=io+4,fx%G%ied
    st%h(i,j,:) = 2.0 * h_m * fx%GV%m_to_H
  enddo ; enddo
  call set_flow(fx, st, 0.3, 0.0)
  call flow_properties(0.3, 0.0, ustar, urms, bbl_thin)
  bbl_thick = bbl_formula(10.0 * h_m, ustar, 0.0)
  bbl_mean = bbl_formula(5.0 * (400.0 / 3.0), ustar, 0.0)
  call check(error, associated(st%CS%OBC), .true., more="the open boundaries are known to the module")
  call run_bbl(fx, st)
  do j=fx%G%jsc,fx%G%jec
    call check_real(error, st%visc%bbl_thick_u(io+3,j) * fx%US%Z_to_m, bbl_thin, thr=1.0e-9*bbl_thin, &
                    more="the boundary face has the thickness of the interior column, row "//to_str(j))
    call check_real(error, st%visc%bbl_thick_u(io+2,j) * fx%US%Z_to_m, bbl_thin, thr=1.0e-9*bbl_thin, &
                    more="the face to the west of the boundary has its own thickness, row "//to_str(j))
    call check_real(error, st%visc%bbl_thick_u(io+4,j) * fx%US%Z_to_m, bbl_thick, thr=1.0e-9*bbl_thick, &
                    more="the face to the east of the boundary has its own thickness, row "//to_str(j))
  enddo
  ! Without the open boundary the face is between a thin column and a thick one
  nullify(st%CS%OBC)
  call run_bbl(fx, st)
  do j=fx%G%jsc,fx%G%jec
    call check_real(error, st%visc%bbl_thick_u(io+3,j) * fx%US%Z_to_m, bbl_mean, thr=1.0e-9*bbl_mean, &
                    more="without the boundary the face uses the harmonic mean thickness, row "//to_str(j))
  enddo
  call check(error, bbl_mean > bbl_thin, .true., more="the harmonic mean thickness is larger than the interior one")

  ! The dynamic viscous mixed layer in the columns to the west of the boundary is that of the stratified column,
  ! where the open boundary only changes the masks that the ice shelf calculation uses
  nullify(st%CS%OBC) ; st%CS%OBC => st%OBC
  call set_strat(fx, st, 0.001 / 0.2)
  tau = sqrt(20.0) * rho0_mks(fx) / 3600.0
  call set_forces(fx, st, 0.6 * tau, 0.8 * tau, 0.01)
  call run_ml(fx, st)
  expected = ml_expect(fx, 0.001, (3600.0 * tau / rho0_mks(fx))**2, 1.0, 0.0)
  do j=fx%G%jsc,fx%G%jec ; do i=io+1,io+2
    call check_real(error, st%visc%nkml_visc_u(i,j), expected, thr=1.0e-9*expected, &
                    more="viscous mixed layer with an open boundary at "//to_str(i)//","//to_str(j))
  enddo ; enddo
  call end_forces(st)
  call end_obc(fx, st, oc)
end subroutine test_bbl_obc

!> At an open boundary the properties of the layers at the velocity point are those of the interior side also when the
!! stratification limit of the boundary layer uses the densities of the mixed and buffer layers, which is the case
!! with BBL_USE_EOS false, and, in non-Boussinesq mode, for the specific volumes.  With a column that is 100 m thick
!! to the interior side of the boundary and 200 m thick to the other, the boundary layer thickness at the boundary
!! is that of a state in which all columns are as thick as the interior one, and the thickness at the faces of the
!! thick columns is that of a state in which all columns are thick.  Without the boundary the thickness at the face is
!! different, as it is between a thin and a thick column.  This is done for a boundary on a zonal face with the
!! flow across it, with the interior to the west, and for a boundary on a meridional face with the interior to the
!! north.
subroutine test_bbl_obc_rlay(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(sv_state), target :: st ! The state of the test
  type(obc_case) :: oc ! The open boundary structure and the copy of the grid
  real, parameter :: dR = 0.1 ! The layer density step [kg m-3]
  real, allocatable :: Rlay_save(:) ! The layer densities of the vertical grid, to restore [R ~> kg m-3]
  real :: thin_ref, thick_ref, at_bdy, at_thin, at_thick, no_bdy ! The boundary layer thicknesses of the references
                                       ! and with the boundary at the boundary face, to its thin side, to its thick
                                       ! side and without the boundary [m]
  integer :: i, j, k, io, jo, nkml_save, nkmb_save, pass
  character(len=24) :: lab ! A label for the pass

  do pass=1,2
    lab = "zonal face" ; if (pass == 2) lab = "meridional face"
    if (pass == 1) then
      call begin_obc(fx, st, oc, "sv_obc_rlay1", [character(len=100) :: 'DRAG_BG_VEL = 0.1', 'BBL_USE_EOS = False'], &
                     [character(len=100) :: 'OBC_NUMBER_OF_SEGMENTS = 1', 'OBC_SEGMENT_001 = "I=3,J=0:N,SIMPLE"'])
    else
      call begin_obc(fx, st, oc, "sv_obc_rlay2", [character(len=100) :: 'DRAG_BG_VEL = 0.1', 'BBL_USE_EOS = False'], &
                     [character(len=100) :: 'OBC_NUMBER_OF_SEGMENTS = 1', 'OBC_SEGMENT_001 = "J=3,I=0:N,SIMPLE"'])
    endif
    io = fx%G%isc - 1 ; jo = fx%G%jsc - 1
    nkml_save = fx%GV%nkml ; nkmb_save = fx%GV%nk_rho_varies
    fx%GV%nkml = 2 ; fx%GV%nk_rho_varies = 3
    allocate(Rlay_save(fx%GV%ke), source=fx%GV%Rlay(:))
    do k=1,fx%GV%ke
      fx%GV%Rlay(k) = (1030.0 + dR * real(k)) * fx%US%kg_m3_to_R
    enddo
    do k=1,3
      call set_layer_density(fx, st, k, 1030.0 + dR * real(k))
    enddo
    if (pass == 1) then ; call set_flow(fx, st, 0.3, 0.0) ; else ; call set_flow(fx, st, 0.0, 0.3) ; endif

    ! The references have columns that are all thin or all thick, and no boundary
    nullify(st%CS%OBC)
    st%h(:,:,:) = h_m * fx%GV%m_to_H
    call run_bbl(fx, st)
    if (pass == 1) then
      thin_ref = st%visc%bbl_thick_u(io+3,fx%G%jsc) * fx%US%Z_to_m
    else
      thin_ref = st%visc%bbl_thick_v(fx%G%isc,jo+3) * fx%US%Z_to_m
    endif
    st%h(:,:,:) = 2.0 * h_m * fx%GV%m_to_H
    call run_bbl(fx, st)
    if (pass == 1) then
      thick_ref = st%visc%bbl_thick_u(io+3,fx%G%jsc) * fx%US%Z_to_m
    else
      thick_ref = st%visc%bbl_thick_v(fx%G%isc,jo+3) * fx%US%Z_to_m
    endif
    call check(error, thick_ref > thin_ref + 1.0e-6, .true., more=trim(lab)//": thicker columns have a thicker layer")

    ! Thin columns on one side of the boundary and thick columns on the other
    st%h(:,:,:) = h_m * fx%GV%m_to_H
    do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
      if ((pass == 1) .and. (i >= io+4)) st%h(i,j,:) = 2.0 * h_m * fx%GV%m_to_H
      if ((pass == 2) .and. (j <= jo+3)) st%h(i,j,:) = 2.0 * h_m * fx%GV%m_to_H
    enddo ; enddo
    st%CS%OBC => st%OBC
    call run_bbl(fx, st)
    if (pass == 1) then
      at_thin = st%visc%bbl_thick_u(io+2,fx%G%jsc) * fx%US%Z_to_m
      at_bdy = st%visc%bbl_thick_u(io+3,fx%G%jsc) * fx%US%Z_to_m
      at_thick = st%visc%bbl_thick_u(io+4,fx%G%jsc) * fx%US%Z_to_m
    else
      at_thin = st%visc%bbl_thick_v(fx%G%isc,jo+4) * fx%US%Z_to_m
      at_bdy = st%visc%bbl_thick_v(fx%G%isc,jo+3) * fx%US%Z_to_m
      at_thick = st%visc%bbl_thick_v(fx%G%isc,jo+2) * fx%US%Z_to_m
    endif
    call check_real(error, at_bdy, thin_ref, thr=1.0e-9*thin_ref, &
                    more=trim(lab)//": the boundary face has the thickness of the interior column [m]")
    call check_real(error, at_thin, thin_ref, thr=1.0e-9*thin_ref, &
                    more=trim(lab)//": the face between thin columns has their thickness [m]")
    call check_real(error, at_thick, thick_ref, thr=1.0e-9*thick_ref, &
                    more=trim(lab)//": the face between thick columns has their thickness [m]")
    nullify(st%CS%OBC)
    call run_bbl(fx, st)
    if (pass == 1) then
      no_bdy = st%visc%bbl_thick_u(io+3,fx%G%jsc) * fx%US%Z_to_m
    else
      no_bdy = st%visc%bbl_thick_v(fx%G%isc,jo+3) * fx%US%Z_to_m
    endif
    call check(error, abs(no_bdy - thin_ref) > 1.0e-6, .true., &
               more=trim(lab)//": without the boundary the face between thin and thick columns differs")
    st%CS%OBC => st%OBC
    fx%GV%Rlay(:) = Rlay_save(:) ; deallocate(Rlay_save)
    fx%GV%nkml = nkml_save ; fx%GV%nk_rho_varies = nkmb_save
    call end_obc(fx, st, oc)
  enddo
end subroutine test_bbl_obc_rlay

!> With channel drag and an open boundary, the depths at the boundary are projected from the interior and the points
!! next to the boundary are not used across it.  On a flat bottom the points that are not next to the boundary
!! or the walls have the thickness and viscosity of the drag without channels, and so do the points of the boundary
!! face, where the bottom is as deep as in the interior.
subroutine test_channel_obc(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(sv_state), target :: st ! The state of the test
  type(obc_case) :: oc ! The open boundary structure and the copy of the grid
  real :: ustar, urms, bbl ! The expected friction velocity [m s-1], speed [m s-1], thickness [m]
  integer :: i, j, io, jo, k ! Indices, and the offsets of the global indices of the boundaries

  call begin_obc(fx, st, oc, "sv_obc_chan", [character(len=100) :: 'CHANNEL_DRAG = True', 'DRAG_BG_VEL = 0.02'], &
                 [character(len=100) :: 'OBC_NUMBER_OF_SEGMENTS = 4', 'OBC_SEGMENT_001 = "I=3,J=0:N,SIMPLE"', &
                  'OBC_SEGMENT_002 = "J=4,I=4:N,SIMPLE"', 'OBC_SEGMENT_003 = "I=2,J=N:0,SIMPLE"', &
                  'OBC_SEGMENT_004 = "J=6,I=N:4,SIMPLE"'])
  io = fx%G%isc - 1 ; jo = fx%G%jsc - 1
  call set_flow(fx, st, 0.3, 0.1)
  call run_bbl(fx, st)
  call flow_properties(0.3, 0.1, ustar, urms, bbl)
  do j=jo+2,jo+3 ; do i=io+4,io+6
    call check_real(error, st%visc%bbl_thick_u(i,j) * fx%US%Z_to_m, bbl, thr=1.0e-9*bbl, &
                    more="channel drag away from the open boundaries, thickness at "//to_str(i)//","//to_str(j))
    call check_real(error, st%visc%Kv_bbl_u(i,j) * fx%GV%HZ_T_to_m2_s, sqrt(cdrag) * ustar * bbl, &
                    thr=1.0e-9*sqrt(cdrag) * ustar * bbl, &
                    more="channel drag away from the open boundaries, viscosity at "//to_str(i)//","//to_str(j))
    do k=1,fx%GV%ke
      call check_real(error, st%visc%Ray_u(i,j,k), 0.0, thr=0.0, &
                      more="no Rayleigh drag away from the open boundaries at "//to_str(i)//","//to_str(j))
    enddo
  enddo ; enddo
  do j=jo+2,jo+3 ; do i=io+4,io+6
    call check(error, st%visc%bbl_thick_v(i,j) > 0.0, .true., &
               more="the boundary layer at v-points is set, "//to_str(i)//","//to_str(j))
  enddo ; enddo
  call end_obc(fx, st, oc)
end subroutine test_channel_obc

!> The meridional velocity at a u-point and the zonal velocity at a v-point next to an open boundary count the
!! boundary points with twice the thickness of the interior cell and nothing from the other side.  A southern boundary
!! on the v-points of one row and an eastern boundary on the u-points of one column are used, with thicknesses and
!! velocities that vary, and the expected values are the weighted means, worked out by hand.
subroutine test_cross_velocity_obc(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(sv_state), target :: st ! The state of the test
  type(obc_case) :: oc ! The open boundary structure and the copy of the grid
  real, allocatable :: mask_u(:,:), mask_v(:,:) ! The masks of the velocity points [nondim]
  real :: w(4), vals(4), vexp ! Weights [m], velocities [m s-1] and expected average [m s-1]
  integer :: i, j, k, io, jo ! Indices and the offsets of the global indices of the boundaries

  call begin_obc(fx, st, oc, "sv_obc_cross", [character(len=100) ::], &
                 [character(len=100) :: 'OBC_NUMBER_OF_SEGMENTS = 2', 'OBC_SEGMENT_001 = "I=3,J=0:N,SIMPLE"', &
                  'OBC_SEGMENT_002 = "J=4,I=4:N,SIMPLE"'])
  allocate(mask_u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed), source=1.0)
  allocate(mask_v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB), source=1.0)
  io = fx%G%isc - 1 ; jo = fx%G%jsc - 1 ; k = 2
  do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    st%h(i,j,k) = (50.0 + 10.0 * real(i) + 3.0 * real(j)) * fx%GV%m_to_H
  enddo ; enddo
  do j=fx%G%jsd,fx%G%jed ; do i=fx%G%IsdB,fx%G%IedB
    st%u(i,j,k) = (0.1 * real(i) + 0.03 * real(j)) * fx%US%m_s_to_L_T
  enddo ; enddo
  do j=fx%G%JsdB,fx%G%JedB ; do i=fx%G%isd,fx%G%ied
    st%v(i,j,k) = (0.05 * real(i) - 0.02 * real(j)) * fx%US%m_s_to_L_T
  enddo ; enddo

  ! The u-point (i,j) is just north of the boundary, with the v-points of the boundary to its south.  The southern
  ! boundary faces use twice the thickness of the cell to their north, and the others the sum of the two cells.
  i = io + 5 ; j = jo + 5
  w = [2.0 * h2(st, fx, i, j), 2.0 * h2(st, fx, i+1, j), h2(st, fx, i, j) + h2(st, fx, i, j+1), &
       h2(st, fx, i+1, j) + h2(st, fx, i+1, j+1)]
  vals = [(0.05 * real(i) - 0.02 * real(j-1)), (0.05 * real(i+1) - 0.02 * real(j-1)), &
          (0.05 * real(i) - 0.02 * real(j)), (0.05 * real(i+1) - 0.02 * real(j))]
  vexp = (w(1) * vals(1) + w(2) * vals(2) + w(3) * vals(3) + w(4) * vals(4)) / sum(w)
  call check_real(error, set_v_at_u(st%v, st%h, fx%G, fx%GV, i, j, k, mask_v, st%OBC) * fx%US%L_T_to_m_s, vexp, &
                  thr=1.0e-12, more="v at a u-point north of a southern boundary")
  ! Closing the boundary face makes it count for nothing
  mask_v(i,j-1) = 0.0 ; w(1) = 0.0
  vexp = (w(1) * vals(1) + w(2) * vals(2) + w(3) * vals(3) + w(4) * vals(4)) / sum(w)
  call check_real(error, set_v_at_u(st%v, st%h, fx%G, fx%GV, i, j, k, mask_v, st%OBC) * fx%US%L_T_to_m_s, vexp, &
                  thr=1.0e-12, more="v at a u-point with a closed boundary face")

  ! The v-point (i,j) is just east of the eastern boundary with the u-points of the boundary to its west.  The boundary
  ! faces use twice the thickness of the cell to their west.
  i = io + 4 ; j = jo + 2
  w = [2.0 * st%h(i-1,j,k) * fx%GV%H_to_m, 2.0 * st%h(i-1,j+1,k) * fx%GV%H_to_m, &
       (st%h(i,j,k) + st%h(i+1,j,k)) * fx%GV%H_to_m, (st%h(i,j+1,k) + st%h(i+1,j+1,k)) * fx%GV%H_to_m]
  vals = [(0.1 * real(i-1) + 0.03 * real(j)), (0.1 * real(i-1) + 0.03 * real(j+1)), &
          (0.1 * real(i) + 0.03 * real(j)), (0.1 * real(i) + 0.03 * real(j+1))]
  vexp = (w(1) * vals(1) + w(2) * vals(2) + w(3) * vals(3) + w(4) * vals(4)) / sum(w)
  call check_real(error, set_u_at_v(st%u, st%h, fx%G, fx%GV, i, j, k, mask_u, st%OBC) * fx%US%L_T_to_m_s, vexp, &
                  thr=1.0e-12, more="u at a v-point east of an eastern boundary")
  ! Without the boundaries the weights of the boundary points are those of the sums of the cells on both sides
  nullify(st%CS%OBC)
  w(1) = (st%h(i-1,j,k) + st%h(i,j,k)) * fx%GV%H_to_m ; w(2) = (st%h(i-1,j+1,k) + st%h(i,j+1,k)) * fx%GV%H_to_m
  vexp = (w(1) * vals(1) + w(2) * vals(2) + w(3) * vals(3) + w(4) * vals(4)) / sum(w)
  call check_real(error, set_u_at_v(st%u, st%h, fx%G, fx%GV, i, j, k, mask_u, st%CS%OBC) * fx%US%L_T_to_m_s, vexp, &
                  thr=1.0e-12, more="u at a v-point with no open boundaries")
  call end_obc(fx, st, oc)
end subroutine test_cross_velocity_obc

!> The thickness of layer 2 in a tracer cell [m]
real function h2(st, fx, i, j)
  type(sv_state),          intent(in) :: st !< The state
  type(test_fixture_type), intent(in) :: fx !< The model setup
  integer,                 intent(in) :: i  !< The i-index of the cell
  integer,                 intent(in) :: j  !< The j-index of the cell

  h2 = st%h(i,j,2) * fx%GV%H_to_m
end function h2

end module MOM_set_visc_tests
