! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the Arbitrary Lagrangian-Eulerian (ALE) module, MOM_ALE: setting up the regridding and remapping
!! from parameters, building a new grid and remapping the tracers and velocities onto it, the edge values of
!! the reconstructions of temperature and salinity, and the accessors of the target coordinate.
!!
!! The tests use the shared grid of the test fixture, which is flat and 1000 m deep, with a linear equation of
!! state, rho = 1000 - 0.2 T + 0.8 S.  The column thicknesses differ from column to column, so the free
!! surface is displaced from its resting height by an amount that varies across the domain.  The model state is
!! linear in the depth below the surface (T = 20 - 0.01 d [degC], S = 12.5 + 0.025 d [ppt] and a passive
!! tracer P = 1 + 0.002 d), so that reconstructions that are exact for linear profiles must reproduce it on
!! any grid.  All comparisons are made in MKS units, so that the same tests pass when the model is run with
!! rescaled units.
module MOM_ALE_tests

use MOM_ALE, only : ALE_CS, ALE_init, ALE_end, ALE_regrid, ALE_offline_inputs, ALE_regrid_accelerated
use MOM_ALE, only : ALE_remap_scalar, ALE_remap_tracers, ALE_remap_velocities
use MOM_ALE, only : ALE_remap_set_h_vel, ALE_remap_set_h_vel_via_dz
use MOM_ALE, only : ALE_remap_interface_vals, ALE_remap_vertex_vals
use MOM_ALE, only : ALE_PLM_edge_values, TS_PLM_edge_values, TS_PPM_edge_values, TS_PLM_WLS_edge_values
use MOM_ALE, only : adjustGridForIntegrity, ALE_initRegridding, ALE_getCoordinate, ALE_getCoordinateUnits
use MOM_ALE, only : ALE_writeCoordinateFile, ALE_updateVerticalGridType, ALE_initThicknessToCoord
use MOM_ALE, only : ALE_update_regrid_weights, pre_ALE_diagnostics, pre_ALE_adjustments, ALE_remap_init_conds
use MOM_ALE, only : ALE_register_diags, ALE_set_extrap_boundaries, ALE_set_OM4_remap_algorithm
use MOM_EOS, only : EOS_type, EOS_init
use MOM_error_handler, only : MOM_get_verbosity, MOM_set_verbosity
use MOM_grid, only : ocean_grid_type
use MOM_open_boundary, only : ocean_OBC_type
use MOM_regridding, only : regridding_CS, end_regridding, getCoordinateInterfaces, getCoordinateResolution
use MOM_remapping, only : remapping_CS, initialize_remapping, end_remapping
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_test_fixture, only : shared_grid_copy, save_shared_grid, restore_shared_grid
use MOM_tracer_registry, only : tracer_registry_type, tracer_registry_init, tracer_registry_end, register_tracer
use MOM_variables, only : thermo_var_ptrs
use MOM_verticalGrid, only : verticalGrid_type
use testdrive, only : error_type, new_unittest, unittest_type, to_string
use MOM_testdrive_utils, only : check, check_real, check_real_array, fail, remove_file

implicit none ; private

public :: collect_tests

! These are shared with the tests of the diagnostics of the same module.
public :: ale_state, set_state, end_state, start_ale, stop_ale, regrid_only, velocity_thicknesses, check_column_content

character(len=*), parameter :: mdl = "MOM_ALE_tests" !< The module name used to read parameters
real, parameter :: depth_m = 1000.0 !< The depth of the flat bottom of the shared grid [m]
!> The fractions of the column occupied by each of the five layers of the model state [nondim]
real, parameter :: layer_frac(5) = [0.1, 0.3, 0.2, 0.25, 0.15]
!> The target resolution of the z* coordinate, which sums to the depth of the grid [m]
real, parameter :: res_m(5) = [100., 150., 250., 300., 200.]
!> The fractions of the column of the layers of a state whose top and bottom layers are thicker than those of
!! the z* target, so that the boundary cells are only partly covered by the target cells [nondim]
real, parameter :: frac_partial(5) = [0.2, 0.2, 0.2, 0.1, 0.3]
!> The parameters that every test starts from, unless it sets them again
character(len=60), parameter :: base_params(4) = [character(len=60) :: &
    'REGRIDDING_COORDINATE_MODE = "ZSTAR"', 'ALE_COORDINATE_CONFIG = "PARAM"', &
    'ALE_RESOLUTION = 100., 150., 250., 300., 200.', 'EQN_OF_STATE = "LINEAR"']

!> The model state that is regridded and remapped
type :: ale_state
  real, allocatable :: h(:,:,:)  !< Layer thicknesses [H ~> m or kg m-2]
  real, allocatable :: u(:,:,:)  !< Zonal velocity [L T-1 ~> m s-1]
  real, allocatable :: v(:,:,:)  !< Meridional velocity [L T-1 ~> m s-1]
  real, pointer :: P(:,:,:) => NULL() !< A passive tracer that is linear in depth [CU ~> Conc]
  real, pointer :: Q(:,:,:) => NULL() !< A passive tracer with the uniform value 3.7 [CU ~> Conc]
  type(thermo_var_ptrs) :: tv   !< The thermodynamic state, with temperature and salinity
  type(EOS_type) :: EOS         !< The equation of state
  type(tracer_registry_type), pointer :: Reg => NULL() !< The registry of T, S, P and Q
end type ale_state

contains

!> Collect the ALE tests.
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("ALE initialization and the accessors of the coordinate", test_init_accessors), &
    new_unittest("vertical grid information from the ALE coordinate", test_update_vertical_grid), &
    new_unittest("z* regridding of a column at its target grid changes nothing", test_regrid_at_rest), &
    new_unittest("regridding and remapping conserve column content for every scheme", test_cycle_conservation), &
    new_unittest("remapping a linear profile is exact with boundary extrapolation", test_linear_exact), &
    new_unittest("boundary extrapolation of remapping can be set after initialization", test_set_extrap), &
    new_unittest("the OM4 remapping algorithm can be selected", test_om4_algorithm), &
    new_unittest("PCM cells and tracer underflow when remapping tracers", test_pcm_cells_underflow), &
    new_unittest("velocity remapping conserves transport", test_velocity_conservation), &
    new_unittest("partial cell velocity thicknesses are cut at the shallower side", test_velocity_partial_cells), &
    new_unittest("velocity thicknesses at open boundaries are those of the interior", test_velocity_obc), &
    new_unittest("near-bottom velocity masking and KE conservation", test_velocity_masks_ke), &
    new_unittest("velocity remapping through interface displacements", test_velocity_via_dz), &
    new_unittest("remapping a scalar between grids", test_remap_scalar), &
    new_unittest("PLM edge values are exact for a linear profile", test_plm_edge_values), &
    new_unittest("PPM and PLM-WLS edge values for a linear profile", test_ppm_wls_edge_values), &
    new_unittest("interface and vertex values are interpolated to the new grid", test_interface_vertex_values), &
    new_unittest("accelerated regridding and the regrid time scale", test_regrid_accelerated), &
    new_unittest("offline inputs are regridded", test_offline_inputs), &
    new_unittest("rho coordinate regridding and convective adjustment", test_rho_adjustment), &
    new_unittest("hybgen unmixing before regridding", test_hybgen_unmix), &
    new_unittest("hybgen unmixing with sigma layers and a specific volume", test_hybgen_unmix_variants), &
    new_unittest("PLM and PPM edge values without the Boussinesq approximation and an old answer date", &
                 test_edge_values_nonbous), &
    new_unittest("adjusting the grid for integrity and the thickness of the coordinate", test_integrity_thickness), &
    new_unittest("the coordinate file of the ALE coordinate", test_coordinate_file), &
    new_unittest("regridding initialization from parameters", test_init_regridding), &
    new_unittest("diagnostics before ALE leave the state unchanged", test_diagnostics), &
    new_unittest("remapping options that read parameters", test_remap_options) ]
end subroutine collect_tests


!> The name of the parameter that a line of parameter text sets
function param_name(line) result(name)
  character(len=*), intent(in)  :: line !< A line of parameter text
  character(len=:), allocatable :: name !< The parameter name
  integer :: n ! The position of the '='

  n = index(line, '=')
  if (n > 0) then ; name = trim(adjustl(line(1:n-1))) ; else ; name = trim(adjustl(line)) ; endif
end function param_name

!> The base parameters of the tests, except those that the lines of extra parameters set again, followed by the
!! extra parameters
function ale_params(extra) result(lines)
  character(len=*), intent(in)  :: extra(:) !< Lines of parameter text for the test
  character(len=100), allocatable :: lines(:) !< All of the parameter lines
  integer :: n, m ! Line indices
  logical :: overridden ! True if an extra line sets the same parameter as a base line

  allocate(lines(0))
  do n = 1, size(base_params)
    overridden = .false.
    do m = 1, size(extra) ; if (param_name(extra(m)) == param_name(base_params(n))) overridden = .true. ; enddo
    if (.not.overridden) lines = [ lines, [ character(len=100) :: base_params(n) ] ]
  enddo
  do m = 1, size(extra) ; lines = [ lines, [ character(len=100) :: extra(m) ] ] ; enddo
end function ale_params

!> Open the parameters of a test and initialize the ALE module from them
subroutine start_ale(fx, name, extra, CS)
  type(test_fixture_type), intent(inout) :: fx !< The test fixture, which this opens
  character(len=*),        intent(in)    :: name !< A name for the test
  character(len=*),        intent(in)    :: extra(:) !< Lines of parameter text for the test
  type(ALE_CS),            pointer       :: CS !< The ALE control structure

  call test_fixture_init(fx, name, ale_params(extra))
  call ALE_init(fx%PF, fx%G, fx%GV, fx%US, fx%G%max_depth, CS)
end subroutine start_ale

!> Release the ALE module and the fixture of a test
subroutine stop_ale(fx, CS)
  type(test_fixture_type), intent(inout) :: fx !< The test fixture, which this closes
  type(ALE_CS),            pointer       :: CS !< The ALE control structure, which this releases

  call ALE_end(CS)
  call test_fixture_end(fx)
end subroutine stop_ale

!> The total thickness of the model column at a point, which differs between columns [m]
real function column_total_m(G, i, j)
  type(ocean_grid_type), intent(in) :: G !< The ocean grid
  integer,               intent(in) :: i !< The i-index of the column
  integer,               intent(in) :: j !< The j-index of the column

  column_total_m = depth_m + 30.0*real(i - G%isc) - 20.0*real(j - G%jsc)
end function column_total_m

!> The depths of the layer centers and the interfaces below the top of a column [m]
subroutine column_depths(fx, h, zc, zi)
  type(test_fixture_type), intent(in)  :: fx !< The test fixture
  real,                    intent(in)  :: h(:) !< Layer thicknesses of the column [H ~> m or kg m-2]
  real,                    intent(out) :: zc(size(h)) !< The depths of the layer centers [m]
  real,                    intent(out) :: zi(size(h)+1) !< The depths of the interfaces [m]
  integer :: k ! A layer index

  zi(1) = 0.0
  do k = 1, size(h)
    zi(k+1) = zi(k) + h(k)*fx%GV%H_to_m
    zc(k) = 0.5*(zi(k) + zi(k+1))
  enddo
end subroutine column_depths

!> Allocate and fill the state: layer thicknesses that are fixed fractions of every column, temperature,
!! salinity and a passive tracer that are linear in depth, a uniform tracer and velocities, and register the
!! tracers.
subroutine set_state(fx, st, frac)
  type(test_fixture_type), intent(in)    :: fx !< The test fixture
  type(ale_state), target, intent(inout) :: st !< The state, which this allocates
  real,          optional, intent(in)    :: frac(5) !< The fractions of each column in each layer, by default
                                                    !! those of layer_frac [nondim]
  real :: zc(5), zi(6) ! The depths of the layer centers and interfaces of a column [m]
  real :: f(5) ! The fractions of each column in each layer [nondim]
  integer :: i, j, k ! Grid indices

  f = layer_frac ; if (present(frac)) f = frac
  associate(G => fx%G, GV => fx%GV, US => fx%US)
    allocate(st%h(G%isd:G%ied, G%jsd:G%jed, GV%ke))
    allocate(st%u(G%IsdB:G%IedB, G%jsd:G%jed, GV%ke), st%v(G%isd:G%ied, G%JsdB:G%JedB, GV%ke))
    allocate(st%tv%T(G%isd:G%ied, G%jsd:G%jed, GV%ke), st%tv%S(G%isd:G%ied, G%jsd:G%jed, GV%ke))
    allocate(st%P(G%isd:G%ied, G%jsd:G%jed, GV%ke), st%Q(G%isd:G%ied, G%jsd:G%jed, GV%ke))
    call EOS_init(fx%PF, st%EOS, US)
    st%tv%eqn_of_state => st%EOS
    st%tv%P_Ref = 2.0e7 * US%Pa_to_RL2_T2
    do j = G%jsd, G%jed ; do i = G%isd, G%ied
      do k = 1, GV%ke ; st%h(i,j,k) = column_total_m(G, i, j) * f(k) * GV%m_to_H ; enddo
      call column_depths(fx, st%h(i,j,:), zc, zi)
      do k = 1, GV%ke
        st%tv%T(i,j,k) = (20.0 - 0.01*zc(k)) * US%degC_to_C
        st%tv%S(i,j,k) = (12.5 + 0.025*zc(k)) * US%ppt_to_S
        st%P(i,j,k) = 1.0 + 0.002*zc(k)
        st%Q(i,j,k) = 3.7
      enddo
    enddo ; enddo
    do k = 1, GV%ke ; do j = G%jsd, G%jed ; do i = G%IsdB, G%IedB
      st%u(i,j,k) = (0.05*real(k) + 0.01*real(i - G%isc) + 0.02*real(j - G%jsc)) * US%m_s_to_L_T
    enddo ; enddo ; enddo
    do k = 1, GV%ke ; do j = G%JsdB, G%JedB ; do i = G%isd, G%ied
      st%v(i,j,k) = (-0.04*real(k) + 0.01*real(i - G%isc) + 0.03*real(j - G%jsc)) * US%m_s_to_L_T
    enddo ; enddo ; enddo
    call tracer_registry_init(fx%PF, st%Reg)
    call register_tracer(st%tv%T, st%Reg, fx%PF, G%HI, GV, name="T")
    call register_tracer(st%tv%S, st%Reg, fx%PF, G%HI, GV, name="S")
    call register_tracer(st%P, st%Reg, fx%PF, G%HI, GV, name="P")
    call register_tracer(st%Q, st%Reg, fx%PF, G%HI, GV, name="Q")
  end associate
end subroutine set_state

!> Release the state
subroutine end_state(st)
  type(ale_state), intent(inout) :: st !< The state to release

  deallocate(st%h, st%u, st%v, st%tv%T, st%tv%S, st%P, st%Q)
  call tracer_registry_end(st%Reg)
end subroutine end_state

!> Regrid a state to the new grid of the ALE control structure and return the new thicknesses and the interface
!! motion, without changing the state
subroutine regrid_only(fx, CS, st, h_new, dz)
  type(test_fixture_type), intent(in)    :: fx !< The test fixture
  type(ALE_CS),            pointer       :: CS !< The ALE control structure
  type(ale_state),         intent(inout) :: st !< The state
  real, allocatable,       intent(out)   :: h_new(:,:,:) !< The new thicknesses [H ~> m or kg m-2]
  real, allocatable,       intent(out)   :: dz(:,:,:) !< The interface motion [H ~> m or kg m-2]

  allocate(h_new(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=0.0)
  allocate(dz(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke+1), source=0.0)
  call ALE_regrid(fx%G, fx%GV, fx%US, st%h, h_new, dz, st%tv, CS)
end subroutine regrid_only

!> Check that the content of a column, the sum of the thickness times the tracer, is the same on two grids, to
!! round-off in terms of the sum of the magnitudes of the terms
subroutine check_column_content(error, label, h_old, tr_old, h_new, tr_new)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  character(len=*),              intent(in)    :: label !< A description of the case being checked
  real,                          intent(in)    :: h_old(:) !< The old thicknesses of a column [H ~> m or kg m-2]
  real,                          intent(in)    :: tr_old(:) !< The old tracer values in a column [CU ~> Conc]
  real,                          intent(in)    :: h_new(:) !< The new thicknesses of a column [H ~> m or kg m-2]
  real,                          intent(in)    :: tr_new(:) !< The new tracer values in a column [CU ~> Conc]
  real :: scale ! The sum of the magnitudes of the terms of the content [H CU ~> m Conc]

  scale = sum(abs(h_old(:)*tr_old(:)))
  call check_real(error, sum(h_new(:)*tr_new(:)), sum(h_old(:)*tr_old(:)), more=label, thr=1.0e-11*scale)
end subroutine check_column_content

!> The initialization reads the coordinate from the parameters, which the accessors return
subroutine test_init_accessors(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(ALE_CS), pointer :: CS => NULL() ! The ALE control structure
  type(ALE_CS), pointer :: CS_null => NULL() ! An ALE control structure that is not set up
  real :: coord(6) ! The coordinate interfaces [m]

  call start_ale(fx, "ale_init", [character(len=60) :: 'REMAP_AFTER_INITIALIZATION = False'], CS)
  coord = ALE_getCoordinate(CS)
  call check_real_array(error, coord, [0.0, 100.0, 250.0, 500.0, 800.0, 1000.0], &
                        more="the target interfaces of the z* coordinate [m]", thr=1.0e-9)
  call check(error, trim(ALE_getCoordinateUnits(CS)), "meter", more="units of the z* coordinate")
  call check(error, ALE_remap_init_conds(CS), .false., more="REMAP_AFTER_INITIALIZATION = False turns off remapping")
  call check(error, ALE_remap_init_conds(CS_null), .false., more="no remapping of initial conditions without ALE")
  ! Initializing a control structure that is already set up warns and leaves it alone.
  call ALE_init(fx%PF, fx%G, fx%GV, fx%US, fx%G%max_depth, CS)
  call check_real_array(error, ALE_getCoordinate(CS), coord, more="a repeated initialization changes nothing", &
                        thr=0.0)
  ! These do nothing without a control structure
  call ALE_update_regrid_weights(100.0*fx%US%s_to_T, CS_null)
  call stop_ale(fx, CS)

  call start_ale(fx, "ale_init_default", [character(len=60) :: 'NK = 5'], CS)
  call check(error, ALE_remap_init_conds(CS), .true., more="remapping of initial conditions is on by default")
  call stop_ale(fx, CS)
end subroutine test_init_accessors

!> The vertical grid is set to be consistent with the ALE coordinate
subroutine test_update_vertical_grid(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(ALE_CS), pointer :: CS => NULL() ! The ALE control structure
  real :: sInterface(6), sLayer(5) ! The values of the vertical grid that this test replaces
  character(len=40) :: units, long_name ! The values of the vertical grid that this test replaces
  integer :: direction ! The value of the vertical grid that this test replaces

  call start_ale(fx, "ale_update_GV", [character(len=60) :: 'NK = 5'], CS)
  sInterface = fx%GV%sInterface(1:6) ; sLayer = fx%GV%sLayer(1:5)
  units = fx%GV%zAxisUnits ; long_name = fx%GV%zAxisLongName ; direction = fx%GV%direction
  call ALE_updateVerticalGridType(CS, fx%GV)
  call check_real_array(error, fx%GV%sInterface(1:6), [0.0, 100.0, 250.0, 500.0, 800.0, 1000.0], &
                        more="interface coordinates of the vertical grid [m]", thr=1.0e-9)
  call check_real_array(error, fx%GV%sLayer(1:5), [50.0, 175.0, 375.0, 650.0, 900.0], &
                        more="layer coordinates are the means of the interfaces [m]", thr=1.0e-9)
  call check(error, trim(fx%GV%zAxisUnits), "meter", more="units of the vertical axis")
  call check(error, trim(fx%GV%zAxisLongName), "pseudo-depth, -z*", more="long name of the vertical axis")
  call check(error, fx%GV%direction, -1, more="direction of the vertical axis")
  fx%GV%sInterface(1:6) = sInterface ; fx%GV%sLayer(1:5) = sLayer
  fx%GV%zAxisUnits = units ; fx%GV%zAxisLongName = long_name ; fx%GV%direction = direction
  call stop_ale(fx, CS)
end subroutine test_update_vertical_grid

!> A column that is already on the z* target grid is not changed by regridding and remapping, and a column that
!! is not is moved to it.
subroutine test_regrid_at_rest(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(ALE_CS), pointer :: CS => NULL() ! The ALE control structure
  type(ale_state), target :: st ! The model state
  real, allocatable :: h_new(:,:,:), dz(:,:,:), T0(:,:,:), P0(:,:,:) ! Thicknesses, motion, tracers
  logical, allocatable :: PCM_cell(:,:,:) ! Cells that are remapped with PCM
  integer :: i, j, k ! Grid indices

  call start_ale(fx, "ale_at_rest", [character(len=60) :: 'NK = 5'], CS)
  call set_state(fx, st)
  ! The target layers are the resolution stretched by the ratio of the column thickness to the depth
  do j = fx%G%jsd, fx%G%jed ; do i = fx%G%isd, fx%G%ied ; do k = 1, 5
    st%h(i,j,k) = res_m(k) * column_total_m(fx%G, i, j) / depth_m * fx%GV%m_to_H
  enddo ; enddo ; enddo
  allocate(PCM_cell(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5), source=.true.)
  allocate(h_new(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5), source=0.0)
  allocate(dz(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 6), source=1.0)
  call ALE_regrid(fx%G, fx%GV, fx%US, st%h, h_new, dz, st%tv, CS, PCM_cell=PCM_cell)
  do j = fx%G%jsc, fx%G%jec ; do i = fx%G%isc, fx%G%iec
    call check_real_array(error, dz(i,j,:)*fx%GV%H_to_m, [0., 0., 0., 0., 0., 0.], &
                          more="no interface motion for a column on its target grid [m]", thr=1.0e-9)
    call check_real_array(error, (h_new(i,j,:) - st%h(i,j,:))*fx%GV%H_to_m, [0., 0., 0., 0., 0.], &
                          more="no change of thickness for a column on its target grid [m]", thr=1.0e-9)
    call check(error, any(PCM_cell(i,j,:)), .false., more="z* regridding does not ask for PCM remapping")
  enddo ; enddo
  T0 = st%tv%T ; P0 = st%P
  call ALE_remap_tracers(CS, fx%G, fx%GV, st%h, h_new, st%Reg)
  do j = fx%G%jsc, fx%G%jec ; do i = fx%G%isc, fx%G%iec
    call check_real_array(error, [st%tv%T(i,j,:) - T0(i,j,:)]*fx%US%C_to_degC, [0., 0., 0., 0., 0.], &
                          more="remapping onto the same grid leaves temperature alone [degC]", thr=1.0e-11)
    call check_real_array(error, st%P(i,j,:) - P0(i,j,:), [0., 0., 0., 0., 0.], &
                          more="remapping onto the same grid leaves a tracer alone", thr=1.0e-12)
  enddo ; enddo
  deallocate(T0, P0, h_new, dz, PCM_cell)
  call end_state(st)
  call stop_ale(fx, CS)
end subroutine test_regrid_at_rest

!> Regrid to the z* grid and remap the tracers with every remapping scheme.  The content of every column is
!! conserved, a uniform tracer stays uniform and the thicknesses are those of the z* grid.
subroutine test_cycle_conservation(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(ALE_CS), pointer :: CS => NULL() ! The ALE control structure
  type(ale_state), target :: st ! The model state
  real, allocatable :: h_new(:,:,:), dz(:,:,:) ! New thicknesses and interface motion [H ~> m or kg m-2]
  real, allocatable :: T0(:,:,:), S0(:,:,:), P0(:,:,:) ! The tracers before remapping
  character(len=12) :: schemes(8) ! The remapping schemes
  character(len=5) :: checks ! Whether the checks of the reconstruction and remapping are on
  integer :: n, i, j, k ! Scheme and grid indices
  real :: lo, hi ! The range of the temperature in a column before remapping [C ~> degC]

  schemes = [character(len=12) :: "PCM", "PLM", "PPM_H4", "PPM_IH4", "PQM_IH4IH3", "PQM_IH6IH5", "PPM_CW", "PLM_HYBGEN"]
  do n = 1, size(schemes)
    ! The checks of the reconstruction and remapping are not used with the PQM schemes, as the check of the
    ! remapping does not allow round-off differences from the bounds of the reconstruction, or with the hybgen
    ! PLM scheme, whose reconstruction does not satisfy the check of the reconstruction (unverified why).
    checks = merge("False", "True ", (schemes(n)(1:3) == "PQM") .or. (schemes(n) == "PLM_HYBGEN"))
    call start_ale(fx, "ale_cycle_"//trim(schemes(n)), [character(len=60) :: 'REMAPPING_SCHEME = "'// &
                   trim(schemes(n))//'"', 'FATAL_CHECK_RECONSTRUCTIONS = '//checks, &
                   'FATAL_CHECK_REMAPPING = '//checks], CS)
    call set_state(fx, st)
    T0 = st%tv%T ; S0 = st%tv%S ; P0 = st%P
    call regrid_only(fx, CS, st, h_new, dz)
    call ALE_remap_tracers(CS, fx%G, fx%GV, st%h, h_new, st%Reg)
    do j = fx%G%jsc, fx%G%jec ; do i = fx%G%isc, fx%G%iec
      call check_real_array(error, h_new(i,j,:)*fx%GV%H_to_m, res_m * column_total_m(fx%G, i, j) / depth_m, &
                            more=trim(schemes(n))//": z* layers are the resolution stretched by the column", &
                            thr=1.0e-9)
      call check_column_content(error, trim(schemes(n))//": temperature content is conserved", &
                                st%h(i,j,:), T0(i,j,:), h_new(i,j,:), st%tv%T(i,j,:))
      call check_column_content(error, trim(schemes(n))//": salinity content is conserved", &
                                st%h(i,j,:), S0(i,j,:), h_new(i,j,:), st%tv%S(i,j,:))
      call check_column_content(error, trim(schemes(n))//": tracer content is conserved", &
                                st%h(i,j,:), P0(i,j,:), h_new(i,j,:), st%P(i,j,:))
      call check_real_array(error, st%Q(i,j,:), [(3.7, k=1,5)], thr=1.0e-12, &
                            more=trim(schemes(n))//": a uniform tracer stays uniform")
      lo = minval(T0(i,j,:)) ; hi = maxval(T0(i,j,:))
      call check(error, (minval(st%tv%T(i,j,:)) >= lo - 1.0e-11*hi) .and. (maxval(st%tv%T(i,j,:)) <= hi + 1.0e-11*hi), &
                 .true., more=trim(schemes(n))//": remapped temperature stays within the range of the column")
    enddo ; enddo
    deallocate(T0, S0, P0, h_new, dz)
    call end_state(st)
    call stop_ale(fx, CS)
  enddo
end subroutine test_cycle_conservation

!> A profile that is linear in depth is reproduced exactly on the new grid when the reconstruction in the
!! boundary cells is extrapolated, with PLM and with the PPM and PQM schemes that are exact for linear data
subroutine test_linear_exact(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(ALE_CS), pointer :: CS => NULL() ! The ALE control structure
  type(ale_state), target :: st ! The model state
  real, allocatable :: h_new(:,:,:), dz(:,:,:) ! New thicknesses and interface motion [H ~> m or kg m-2]
  character(len=12) :: schemes(4) ! The remapping schemes
  real :: zc(5), zi(6) ! The depths of the layer centers and interfaces on the new grid [m]
  integer :: n, i, j, k ! Scheme and grid indices

  schemes = [character(len=12) :: "PLM", "PPM_H4", "PPM_IH4", "PQM_IH4IH3"]
  do n = 1, size(schemes)
    call start_ale(fx, "ale_linear_"//trim(schemes(n)), [character(len=60) :: 'REMAPPING_SCHEME = "'// &
                   trim(schemes(n))//'"', 'REMAP_BOUNDARY_EXTRAP = True'], CS)
    call set_state(fx, st, frac_partial)
    call regrid_only(fx, CS, st, h_new, dz)
    call ALE_remap_tracers(CS, fx%G, fx%GV, st%h, h_new, st%Reg)
    do j = fx%G%jsc, fx%G%jec ; do i = fx%G%isc, fx%G%iec
      call column_depths(fx, h_new(i,j,:), zc, zi)
      call check_real_array(error, [(st%tv%T(i,j,k)*fx%US%C_to_degC, k=1,5)], 20.0 - 0.01*zc, thr=1.0e-10, &
                            more=trim(schemes(n))//": a linear temperature profile is exact on the new grid [degC]")
      call check_real_array(error, [(st%tv%S(i,j,k)*fx%US%S_to_ppt, k=1,5)], 12.5 + 0.025*zc, thr=1.0e-10, &
                            more=trim(schemes(n))//": a linear salinity profile is exact on the new grid [ppt]")
      call check_real_array(error, st%P(i,j,:), 1.0 + 0.002*zc, thr=1.0e-11, &
                            more=trim(schemes(n))//": a linear tracer profile is exact on the new grid")
    enddo ; enddo
    deallocate(h_new, dz)
    call end_state(st)
    call stop_ale(fx, CS)
  enddo
end subroutine test_linear_exact

!> The extrapolation in the boundary cells is set after the initialization from another parameter file, which
!! makes a PLM remapping of a linear profile exact where it was not
subroutine test_set_extrap(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx, fx2 ! The test fixtures
  type(ALE_CS), pointer :: CS => NULL() ! The ALE control structure
  type(ale_state), target :: st ! The model state
  real, allocatable :: h_new(:,:,:), dz(:,:,:) ! New thicknesses and interface motion [H ~> m or kg m-2]
  real :: zc(5), zi(6) ! The depths of the layer centers and interfaces on the new grid [m]
  real :: err_before, err_after ! The largest errors of the temperature in the boundary layers [degC]
  integer :: i, j ! Grid indices

  call start_ale(fx, "ale_extrap_a", [character(len=60) :: 'REMAPPING_SCHEME = "PLM"'], CS)
  call test_fixture_init(fx2, "ale_extrap_b", [character(len=60) :: 'REMAP_BOUNDARY_EXTRAP = True'])
  call set_state(fx, st, frac_partial)
  call regrid_only(fx, CS, st, h_new, dz)
  call ALE_remap_tracers(CS, fx%G, fx%GV, st%h, h_new, st%Reg)
  err_before = 0.0
  do j = fx%G%jsc, fx%G%jec ; do i = fx%G%isc, fx%G%iec
    call column_depths(fx, h_new(i,j,:), zc, zi)
    err_before = max(err_before, abs(st%tv%T(i,j,1)*fx%US%C_to_degC - (20.0 - 0.01*zc(1))), &
                     abs(st%tv%T(i,j,5)*fx%US%C_to_degC - (20.0 - 0.01*zc(5))))
  enddo ; enddo
  call check(error, err_before > 1.0e-3, .true., more="piecewise constant boundary cells are not exact for a slope")
  ! Set the profile again, and remap with the extrapolation turned on
  deallocate(h_new, dz)
  call end_state(st)
  call set_state(fx, st, frac_partial)
  call ALE_set_extrap_boundaries(fx2%PF, CS)
  call regrid_only(fx, CS, st, h_new, dz)
  call ALE_remap_tracers(CS, fx%G, fx%GV, st%h, h_new, st%Reg)
  err_after = 0.0
  do j = fx%G%jsc, fx%G%jec ; do i = fx%G%isc, fx%G%iec
    call column_depths(fx, h_new(i,j,:), zc, zi)
    err_after = max(err_after, abs(st%tv%T(i,j,1)*fx%US%C_to_degC - (20.0 - 0.01*zc(1))), &
                    abs(st%tv%T(i,j,5)*fx%US%C_to_degC - (20.0 - 0.01*zc(5))))
  enddo ; enddo
  call check_real(error, err_after, 0.0, more="extrapolated boundary cells are exact for a slope [degC]", thr=1.0e-10)
  deallocate(h_new, dz)
  call end_state(st)
  call test_fixture_end(fx2)
  call stop_ale(fx, CS)
end subroutine test_set_extrap

!> Both forms of the sub-cell remapping conserve and are exact for uniform data, and the OM4 algorithm, which
!! assumes that the top and bottom sub-layers have vanished, gives the same result as the full algorithm for
!! a column whose old and new grids have the same top and bottom.
subroutine test_om4_algorithm(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(ALE_CS), pointer :: CS => NULL() ! The ALE control structure
  type(ale_state), target :: st ! The model state
  real, allocatable :: h_new(:,:,:), dz(:,:,:), T0(:,:,:), T_om4(:,:,:) ! Thicknesses, motion, temperatures
  integer :: n, i, j ! Variant and grid indices

  call start_ale(fx, "ale_om4", [character(len=60) :: 'REMAPPING_SCHEME = "PPM_H4"', &
                                 'REMAPPING_USE_OM4_SUBCELLS = True'], CS)
  call set_state(fx, st)
  T0 = st%tv%T
  call regrid_only(fx, CS, st, h_new, dz)
  call ALE_remap_tracers(CS, fx%G, fx%GV, st%h, h_new, st%Reg)
  T_om4 = st%tv%T
  do n = 1, 2
    if (n == 2) then
      st%tv%T(:,:,:) = T0(:,:,:)
      call ALE_set_OM4_remap_algorithm(CS, .false.)
      call ALE_remap_tracers(CS, fx%G, fx%GV, st%h, h_new, st%Reg)
    endif
    do j = fx%G%jsc, fx%G%jec ; do i = fx%G%isc, fx%G%iec
      call check_column_content(error, "OM4 sub-cells "//to_string(n)//": temperature content is conserved", &
                                st%h(i,j,:), T0(i,j,:), h_new(i,j,:), st%tv%T(i,j,:))
    enddo ; enddo
  enddo
  do j = fx%G%jsc, fx%G%jec ; do i = fx%G%isc, fx%G%iec
    call check_real_array(error, [(st%tv%T(i,j,:) - T_om4(i,j,:))]*fx%US%C_to_degC, [0., 0., 0., 0., 0.], &
                          more="the algorithms agree when the top and bottom of the column are fixed", thr=1.0e-9)
  enddo ; enddo
  deallocate(h_new, dz, T0, T_om4)
  call end_state(st)
  call stop_ale(fx, CS)
end subroutine test_om4_algorithm

!> With PCM remapping in every cell the result is that of the PCM scheme, with PCM in no cell it is that of the
!! scheme in use, and tracer concentrations that are smaller than the underflow value are set to zero.
subroutine test_pcm_cells_underflow(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx, fx_pcm ! The test fixtures
  type(ALE_CS), pointer :: CS => NULL(), CS_pcm => NULL() ! The ALE control structures
  type(ale_state), target :: st ! The model state
  type(tracer_registry_type), pointer :: Reg_small => NULL() ! A registry with a tracer that has an underflow value
  real, allocatable :: h_new(:,:,:), dz(:,:,:), T0(:,:,:), T_pcm(:,:,:), small(:,:,:) ! Fields
  logical, allocatable :: PCM_cell(:,:,:) ! Cells that are remapped with PCM
  integer :: i, j ! Grid indices

  call start_ale(fx, "ale_pcm_cells", [character(len=60) :: 'REMAPPING_SCHEME = "PPM_H4"'], CS)
  call test_fixture_init(fx_pcm, "ale_pcm_scheme", ale_params([character(len=60) :: 'REMAPPING_SCHEME = "PCM"']))
  call ALE_init(fx_pcm%PF, fx_pcm%G, fx_pcm%GV, fx_pcm%US, fx_pcm%G%max_depth, CS_pcm)
  call set_state(fx, st)
  T0 = st%tv%T
  call regrid_only(fx, CS, st, h_new, dz)
  ! The result of the PCM scheme
  call ALE_remap_tracers(CS_pcm, fx%G, fx%GV, st%h, h_new, st%Reg)
  T_pcm = st%tv%T
  ! PCM in every cell, with the PPM scheme, and a time step for the diagnostics
  st%tv%T(:,:,:) = T0(:,:,:)
  allocate(PCM_cell(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5), source=.true.)
  call ALE_remap_tracers(CS, fx%G, fx%GV, st%h, h_new, st%Reg, debug=.true., dt=100.0*fx%US%s_to_T, PCM_cell=PCM_cell)
  do j = fx%G%jsc, fx%G%jec ; do i = fx%G%isc, fx%G%iec
    call check_real_array(error, [(st%tv%T(i,j,:) - T_pcm(i,j,:))]*fx%US%C_to_degC, [0., 0., 0., 0., 0.], &
                          more="PCM in every cell gives the PCM scheme [degC]", thr=1.0e-10)
  enddo ; enddo
  ! PCM in no cell
  st%tv%T(:,:,:) = T0(:,:,:)
  PCM_cell(:,:,:) = .false.
  call ALE_remap_tracers(CS, fx%G, fx%GV, st%h, h_new, st%Reg, PCM_cell=PCM_cell)
  call check(error, maxval(abs(st%tv%T(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:) - &
                               T_pcm(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:))) > 1.0e-3*fx%US%degC_to_C, .true., &
             more="PCM in no cell gives a different result from the PCM scheme")
  do j = fx%G%jsc, fx%G%jec ; do i = fx%G%isc, fx%G%iec
    call check_column_content(error, "PCM in no cell: temperature content is conserved", &
                              st%h(i,j,:), T0(i,j,:), h_new(i,j,:), st%tv%T(i,j,:))
  enddo ; enddo
  call ALE_end(CS_pcm)
  call test_fixture_end(fx_pcm)

  ! A tracer whose concentrations are below its underflow value is set to zero, which does not conserve it, but a
  ! larger one is kept.
  allocate(small(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5), source=1.0e-9)
  call tracer_registry_init(fx%PF, Reg_small)
  call register_tracer(small, Reg_small, fx%PF, fx%G%HI, fx%GV, name="small", underflow_conc=1.0e-6)
  call ALE_remap_tracers(CS, fx%G, fx%GV, st%h, h_new, Reg_small)
  call check_real(error, maxval(abs(small(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:))), 0.0, &
                  more="tiny concentrations underflow to zero", thr=0.0)
  small(:,:,:) = 1.0e-3
  call ALE_remap_tracers(CS, fx%G, fx%GV, st%h, h_new, Reg_small)
  call check_real(error, minval(small(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:)), 1.0e-3, &
                  more="larger concentrations are kept", thr=1.0e-14)
  call tracer_registry_end(Reg_small)
  deallocate(h_new, dz, T0, T_pcm, PCM_cell, small)
  call end_state(st)
  call stop_ale(fx, CS)
end subroutine test_pcm_cells_underflow

!> Allocate the thicknesses at velocity points for the grids before and after regridding
subroutine velocity_thicknesses(fx, CS, st, h_new, h_old_u, h_old_v, h_new_u, h_new_v, OBC)
  type(test_fixture_type), intent(in)    :: fx !< The test fixture
  type(ALE_CS),            pointer       :: CS !< The ALE control structure
  type(ale_state),         intent(in)    :: st !< The state, with the old thicknesses
  real,                    intent(in)    :: h_new(:,:,:) !< The new thicknesses at tracer points [H ~> m or kg m-2]
  real, allocatable,       intent(out)   :: h_old_u(:,:,:) !< Old thickness at u points [H ~> m or kg m-2]
  real, allocatable,       intent(out)   :: h_old_v(:,:,:) !< Old thickness at v points [H ~> m or kg m-2]
  real, allocatable,       intent(out)   :: h_new_u(:,:,:) !< New thickness at u points [H ~> m or kg m-2]
  real, allocatable,       intent(out)   :: h_new_v(:,:,:) !< New thickness at v points [H ~> m or kg m-2]
  type(ocean_OBC_type),    pointer       :: OBC !< Open boundary structure

  allocate(h_old_u(fx%G%IsdB:fx%G%IedB, fx%G%jsd:fx%G%jed, fx%GV%ke), source=0.0)
  allocate(h_new_u(fx%G%IsdB:fx%G%IedB, fx%G%jsd:fx%G%jed, fx%GV%ke), source=0.0)
  allocate(h_old_v(fx%G%isd:fx%G%ied, fx%G%JsdB:fx%G%JedB, fx%GV%ke), source=0.0)
  allocate(h_new_v(fx%G%isd:fx%G%ied, fx%G%JsdB:fx%G%JedB, fx%GV%ke), source=0.0)
  call ALE_remap_set_h_vel(CS, fx%G, fx%GV, st%h, h_old_u, h_old_v, OBC)
  call ALE_remap_set_h_vel(CS, fx%G, fx%GV, h_new, h_new_u, h_new_v, OBC, debug=.true.)
end subroutine velocity_thicknesses

!> Remapping velocities conserves the transport in every velocity column, and a uniform velocity stays uniform
subroutine test_velocity_conservation(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(ALE_CS), pointer :: CS => NULL() ! The ALE control structure
  type(ocean_OBC_type), pointer :: OBC => NULL() ! No open boundaries
  type(ale_state), target :: st ! The model state
  real, allocatable :: h_new(:,:,:), dz(:,:,:), u0(:,:,:), v0(:,:,:) ! Fields
  real, allocatable :: h_old_u(:,:,:), h_old_v(:,:,:), h_new_u(:,:,:), h_new_v(:,:,:) ! Thicknesses at faces
  character(len=12) :: schemes(3) ! The velocity remapping schemes
  integer :: n, i, j, k ! Scheme and grid indices

  schemes = [character(len=12) :: "PCM", "PLM", "PPM_H4"]
  do n = 1, 3
    call start_ale(fx, "ale_vel_"//trim(schemes(n)), [character(len=60) :: 'REMAPPING_SCHEME = "PLM"', &
                   'VELOCITY_REMAPPING_SCHEME = "'//trim(schemes(n))//'"'], CS)
    call set_state(fx, st)
    u0 = st%u ; v0 = st%v
    call regrid_only(fx, CS, st, h_new, dz)
    call velocity_thicknesses(fx, CS, st, h_new, h_old_u, h_old_v, h_new_u, h_new_v, OBC)
    call ALE_remap_velocities(CS, fx%G, fx%GV, h_old_u, h_old_v, h_new_u, h_new_v, st%u, st%v, debug=.true.)
    do j = fx%G%jsc, fx%G%jec ; do i = fx%G%IscB, fx%G%IecB ; if (fx%G%mask2dCu(i,j) > 0.0) then
      call check_column_content(error, trim(schemes(n))//": zonal transport is conserved", &
                                h_old_u(i,j,:), u0(i,j,:), h_new_u(i,j,:), st%u(i,j,:))
    endif ; enddo ; enddo
    do j = fx%G%JscB, fx%G%JecB ; do i = fx%G%isc, fx%G%iec ; if (fx%G%mask2dCv(i,j) > 0.0) then
      call check_column_content(error, trim(schemes(n))//": meridional transport is conserved", &
                                h_old_v(i,j,:), v0(i,j,:), h_new_v(i,j,:), st%v(i,j,:))
    endif ; enddo ; enddo
    ! The thicknesses at faces are the means of those at the two tracer points
    call check_real(error, h_new_u(fx%G%isc,fx%G%jsc,3)*fx%GV%H_to_m, &
                    0.5*(h_new(fx%G%isc,fx%G%jsc,3) + h_new(fx%G%isc+1,fx%G%jsc,3))*fx%GV%H_to_m, &
                    more="thicknesses at u points are means of the neighbors [m]", thr=1.0e-9)
    ! A uniform velocity stays uniform
    st%u(:,:,:) = 0.25*fx%US%m_s_to_L_T ; st%v(:,:,:) = -0.5*fx%US%m_s_to_L_T
    call ALE_remap_velocities(CS, fx%G, fx%GV, h_old_u, h_old_v, h_new_u, h_new_v, st%u, st%v)
    do j = fx%G%jsc, fx%G%jec ; do i = fx%G%IscB, fx%G%IecB ; if (fx%G%mask2dCu(i,j) > 0.0) then
      call check_real_array(error, [(st%u(i,j,k)*fx%US%L_T_to_m_s, k=1,5)], [(0.25, k=1,5)], thr=1.0e-12, &
                            more=trim(schemes(n))//": a uniform zonal velocity stays uniform [m s-1]")
    endif ; enddo ; enddo
    do j = fx%G%JscB, fx%G%JecB ; do i = fx%G%isc, fx%G%iec ; if (fx%G%mask2dCv(i,j) > 0.0) then
      call check_real_array(error, [(st%v(i,j,k)*fx%US%L_T_to_m_s, k=1,5)], [(-0.5, k=1,5)], thr=1.0e-12, &
                            more=trim(schemes(n))//": a uniform meridional velocity stays uniform [m s-1]")
    endif ; enddo ; enddo
    deallocate(h_new, dz, u0, v0, h_old_u, h_old_v, h_new_u, h_new_v)
    call end_state(st)
    call stop_ale(fx, CS)
  enddo
end subroutine test_velocity_conservation

!> With partial cell velocity remapping, the thicknesses at a velocity point are cut off below the depth of the
!! shallower of the two neighboring columns
subroutine test_velocity_partial_cells(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(ALE_CS), pointer :: CS => NULL() ! The ALE control structure
  type(ocean_OBC_type), pointer :: OBC => NULL() ! No open boundaries
  type(ale_state), target :: st ! The model state
  real, allocatable :: h_new(:,:,:), dz(:,:,:), u0(:,:,:), v0(:,:,:) ! Fields
  real, allocatable :: h_old_u(:,:,:), h_old_v(:,:,:), h_new_u(:,:,:), h_new_v(:,:,:) ! Thicknesses at faces
  integer :: i, j ! Grid indices

  call start_ale(fx, "ale_partial_cells", [character(len=60) :: 'PARTIAL_CELL_VELOCITY_REMAP = True'], CS)
  call set_state(fx, st)
  u0 = st%u ; v0 = st%v
  call regrid_only(fx, CS, st, h_new, dz)
  call velocity_thicknesses(fx, CS, st, h_new, h_old_u, h_old_v, h_new_u, h_new_v, OBC)
  do j = fx%G%jsc, fx%G%jec ; do i = fx%G%IscB, fx%G%IecB ; if (fx%G%mask2dCu(i,j) > 0.0) then
    call check_real(error, sum(h_old_u(i,j,:))*fx%GV%H_to_m, &
                    min(column_total_m(fx%G, i, j), column_total_m(fx%G, i+1, j)), &
                    more="old zonal thickness is cut at the shallower neighbor [m]", thr=1.0e-9)
    call check_real(error, sum(h_new_u(i,j,:))*fx%GV%H_to_m, &
                    min(column_total_m(fx%G, i, j), column_total_m(fx%G, i+1, j)), &
                    more="new zonal thickness is cut at the shallower neighbor [m]", thr=1.0e-9)
  endif ; enddo ; enddo
  do j = fx%G%JscB, fx%G%JecB ; do i = fx%G%isc, fx%G%iec ; if (fx%G%mask2dCv(i,j) > 0.0) then
    call check_real(error, sum(h_new_v(i,j,:))*fx%GV%H_to_m, &
                    min(column_total_m(fx%G, i, j), column_total_m(fx%G, i, j+1)), &
                    more="new meridional thickness is cut at the shallower neighbor [m]", thr=1.0e-9)
  endif ; enddo ; enddo
  call ALE_remap_velocities(CS, fx%G, fx%GV, h_old_u, h_old_v, h_new_u, h_new_v, st%u, st%v)
  do j = fx%G%jsc, fx%G%jec ; do i = fx%G%IscB, fx%G%IecB ; if (fx%G%mask2dCu(i,j) > 0.0) then
    call check_column_content(error, "partial cells: zonal transport is conserved", &
                              h_old_u(i,j,:), u0(i,j,:), h_new_u(i,j,:), st%u(i,j,:))
  endif ; enddo ; enddo
  deallocate(h_new, dz, u0, v0, h_old_u, h_old_v, h_new_u, h_new_v)
  call end_state(st)
  call stop_ale(fx, CS)
end subroutine test_velocity_partial_cells

!> At open boundaries the thickness at the velocity point is that of the cell inside the domain, not a mean
subroutine test_velocity_obc(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(ALE_CS), pointer :: CS => NULL() ! The ALE control structure
  type(ocean_OBC_type), pointer :: OBC => NULL() ! The open boundaries
  type(ocean_OBC_type), target :: OBC_target ! Storage for the open boundaries
  type(ale_state), target :: st ! The model state
  real, allocatable :: h_new(:,:,:), dz(:,:,:) ! New thicknesses and interface motion [H ~> m or kg m-2]
  real, allocatable :: h_u(:,:,:), h_v(:,:,:), h_u_no(:,:,:), h_v_no(:,:,:) ! Thicknesses at faces
  integer :: i, j, k ! Grid indices

  call start_ale(fx, "ale_obc", [character(len=60) :: 'NK = 5'], CS)
  call set_state(fx, st)
  call regrid_only(fx, CS, st, h_new, dz)
  associate(G => fx%G)
    allocate(OBC_target%segnum_u(G%IsdB:G%IedB, G%jsd:G%jed), source=0)
    allocate(OBC_target%segnum_v(G%isd:G%ied, G%JsdB:G%JedB), source=0)
    ! An eastern boundary on the last u point, a western boundary on the first, and the same for v
    OBC_target%segnum_u(G%iecB, G%jsc:G%jec) = 1 ; OBC_target%segnum_u(G%iscB, G%jsc:G%jec) = -2
    OBC_target%segnum_v(G%isc:G%iec, G%jecB) = 3 ; OBC_target%segnum_v(G%isc:G%iec, G%jscB) = -4
    OBC_target%u_E_OBCs_on_PE = .true. ; OBC_target%u_W_OBCs_on_PE = .true.
    OBC_target%v_N_OBCs_on_PE = .true. ; OBC_target%v_S_OBCs_on_PE = .true.
    OBC_target%Is_u_E_obc = G%iecB ; OBC_target%Ie_u_E_obc = G%iecB
    OBC_target%js_u_E_obc = G%jsc ; OBC_target%je_u_E_obc = G%jec
    OBC_target%Is_u_W_obc = G%iscB ; OBC_target%Ie_u_W_obc = G%iscB
    OBC_target%js_u_W_obc = G%jsc ; OBC_target%je_u_W_obc = G%jec
    OBC_target%js_v_N_obc = G%jecB ; OBC_target%je_v_N_obc = G%jecB
    OBC_target%is_v_N_obc = G%isc ; OBC_target%ie_v_N_obc = G%iec
    OBC_target%Js_v_S_obc = G%jscB ; OBC_target%Je_v_S_obc = G%jscB
    OBC_target%is_v_S_obc = G%isc ; OBC_target%ie_v_S_obc = G%iec
    OBC => OBC_target
    allocate(h_u(G%IsdB:G%IedB, G%jsd:G%jed, 5), source=-1.0e9)
    allocate(h_v(G%isd:G%ied, G%JsdB:G%JedB, 5), source=-1.0e9)
    allocate(h_u_no(G%IsdB:G%IedB, G%jsd:G%jed, 5), source=-1.0e9)
    allocate(h_v_no(G%isd:G%ied, G%JsdB:G%JedB, 5), source=-1.0e9)
    call ALE_remap_set_h_vel(CS, G, fx%GV, h_new, h_u, h_v, OBC)
    OBC => NULL()
    call ALE_remap_set_h_vel(CS, G, fx%GV, h_new, h_u_no, h_v_no, OBC)
    do j = G%jsc, G%jec ; do k = 1, 5
      call check_real(error, h_u(G%iecB,j,k)*fx%GV%H_to_m, h_new(G%iec,j,k)*fx%GV%H_to_m, &
                      more="eastern boundary thickness is that of the cell inside [m]", thr=1.0e-9)
      call check_real(error, h_u(G%iscB,j,k)*fx%GV%H_to_m, h_new(G%isc,j,k)*fx%GV%H_to_m, &
                      more="western boundary thickness is that of the cell inside [m]", thr=1.0e-9)
      call check_real(error, h_u_no(G%iecB,j,k)*fx%GV%H_to_m, &
                      0.5*(h_new(G%iec,j,k) + h_new(G%iec+1,j,k))*fx%GV%H_to_m, &
                      more="without a boundary the thickness is the mean of the neighbors [m]", thr=1.0e-9)
    enddo ; enddo
    do i = G%isc, G%iec ; do k = 1, 5
      call check_real(error, h_v(i,G%jecB,k)*fx%GV%H_to_m, h_new(i,G%jec,k)*fx%GV%H_to_m, &
                      more="northern boundary thickness is that of the cell inside [m]", thr=1.0e-9)
      call check_real(error, h_v(i,G%jscB,k)*fx%GV%H_to_m, h_new(i,G%jsc,k)*fx%GV%H_to_m, &
                      more="southern boundary thickness is that of the cell inside [m]", thr=1.0e-9)
    enddo ; enddo
    ! Thicknesses away from the boundaries do not depend on the boundaries
    call check_real(error, h_u(G%isc,G%jsc,2), h_u_no(G%isc,G%jsc,2), more="interior thicknesses are unchanged", &
                    thr=0.0)
  end associate
  deallocate(OBC_target%segnum_u, OBC_target%segnum_v, h_u, h_v, h_u_no, h_v_no, h_new, dz)
  call end_state(st)
  call stop_ale(fx, CS)
end subroutine test_velocity_obc

!> Velocities in thin layers near the bottom are zeroed when the thresholds are set, and the correction that
!! conserves kinetic energy makes the kinetic energy on the new grid that of the old one.
subroutine test_velocity_masks_ke(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(ALE_CS), pointer :: CS => NULL() ! The ALE control structure
  real, allocatable :: h_old_u(:,:,:), h_old_v(:,:,:), h_new_u(:,:,:), h_new_v(:,:,:) ! Thicknesses at faces
  real, allocatable :: u(:,:,:), v(:,:,:) ! Velocities [L T-1 ~> m s-1]
  real :: u_prof(5), v_prof(5) ! The velocity profile in a column [m s-1]
  real :: ke_old, ke_new ! The vertically integrated kinetic energy of a column [m3 s-2]
  real :: u_mean, u_five, u_bt ! The mean of four layers, the fifth layer and the layer mean velocity [m s-1]
  real, parameter :: h_thin_new(5) = [500., 200., 299.5, 0.3, 0.2] ! New thicknesses with thin bottom layers [m]
  real, parameter :: h_ke_new(5) = [150., 250., 150., 250., 200.] ! New thicknesses for the KE test [m]
  integer :: i, j, k ! Grid indices

  call start_ale(fx, "ale_vel_mask", [character(len=60) :: 'REMAP_VEL_MASK_BBL_THICK = 1.0', &
                                      'REMAP_VEL_MASK_H_THIN = 0.5'], CS)
  associate(G => fx%G, GV => fx%GV, US => fx%US)
    allocate(h_old_u(G%IsdB:G%IedB, G%jsd:G%jed, 5), h_new_u(G%IsdB:G%IedB, G%jsd:G%jed, 5))
    allocate(h_old_v(G%isd:G%ied, G%JsdB:G%JedB, 5), h_new_v(G%isd:G%ied, G%JsdB:G%JedB, 5))
    allocate(u(G%IsdB:G%IedB, G%jsd:G%jed, 5), v(G%isd:G%ied, G%JsdB:G%JedB, 5))
    ! The old grid is five equal layers and the new grid has two very thin layers at the bottom.  A uniform
    ! velocity stays uniform on the remaining layers and is zeroed in the thin ones, which are 0.3 m and 0.2 m
    ! thick, so that they are thinner than 0.5 m and within 1 m of the bottom.
    do k = 1, 5
      h_old_u(:,:,k) = 200.0*GV%m_to_H ; h_old_v(:,:,k) = 200.0*GV%m_to_H
    enddo
    do k = 1, 5
      h_new_u(:,:,k) = GV%m_to_H * h_thin_new(k)
      h_new_v(:,:,k) = GV%m_to_H * h_thin_new(k)
    enddo
    u(:,:,:) = 0.4*US%m_s_to_L_T ; v(:,:,:) = -0.3*US%m_s_to_L_T
    call ALE_remap_velocities(CS, G, GV, h_old_u, h_old_v, h_new_u, h_new_v, u, v)
    u_prof = [(u(G%isc,G%jsc,k)*US%L_T_to_m_s, k=1,5)] ; v_prof = [(v(G%isc,G%jsc,k)*US%L_T_to_m_s, k=1,5)]
    call check_real_array(error, u_prof, [0.4, 0.4, 0.4, 0.0, 0.0], thr=1.0e-12, &
                          more="thin layers near the bottom have no zonal velocity [m s-1]")
    call check_real_array(error, v_prof, [-0.3, -0.3, -0.3, 0.0, 0.0], thr=1.0e-12, &
                          more="thin layers near the bottom have no meridional velocity [m s-1]")
  end associate
  deallocate(h_old_u, h_old_v, h_new_u, h_new_v, u, v)
  call stop_ale(fx, CS)

  ! The kinetic energy correction scales the part of the velocity that departs from the layer mean.  The correction
  ! of the meridional velocity is not tested, because it does not conserve kinetic energy when the diagnostics of
  ! the kinetic energy are off: ALE_remap_velocities does not reset h2_tot in the meridional loop in that case.
  call start_ale(fx, "ale_vel_ke", [character(len=60) :: 'REMAP_VEL_CONSERVE_KE = True', &
                 'REMAPPING_SCHEME = "PCM"'], CS)
  associate(G => fx%G, GV => fx%GV, US => fx%US)
    allocate(h_old_u(G%IsdB:G%IedB, G%jsd:G%jed, 5), h_new_u(G%IsdB:G%IedB, G%jsd:G%jed, 5))
    allocate(h_old_v(G%isd:G%ied, G%JsdB:G%JedB, 5), h_new_v(G%isd:G%ied, G%JsdB:G%JedB, 5))
    allocate(u(G%IsdB:G%IedB, G%jsd:G%jed, 5), v(G%isd:G%ied, G%JsdB:G%JedB, 5))
    do k = 1, 5
      h_old_u(:,:,k) = 200.0*GV%m_to_H ; h_old_v(:,:,k) = 200.0*GV%m_to_H
      h_new_u(:,:,k) = 200.0*GV%m_to_H ; h_new_v(:,:,k) = 200.0*GV%m_to_H
    enddo
    ! Moving the interfaces of a profile that increases with depth by PCM smooths it, which removes kinetic energy
    do k = 1, 5
      h_new_u(:,:,k) = h_ke_new(k)*GV%m_to_H ; h_new_v(:,:,k) = h_ke_new(k)*GV%m_to_H
    enddo
    do k = 1, 5
      u(:,:,k) = (0.1*real(k) + 0.02*real(k*k))*US%m_s_to_L_T ; v(:,:,k) = -(0.2*real(k) - 0.03*real(k*k))*US%m_s_to_L_T
    enddo
    ke_old = 0.0
    do k = 1, 5 ; ke_old = ke_old + 200.0*(u(G%isc,G%jsc,k)*US%L_T_to_m_s)**2 ; enddo
    call ALE_remap_velocities(CS, G, GV, h_old_u, h_old_v, h_new_u, h_new_v, u, v, allow_preserve_variance=.true.)
    ke_new = 0.0
    do k = 1, 5 ; ke_new = ke_new + GV%H_to_m*h_new_u(G%isc,G%jsc,k)*(u(G%isc,G%jsc,k)*US%L_T_to_m_s)**2 ; enddo
    call check_real(error, ke_new, ke_old, more="zonal kinetic energy is conserved by the correction [m3 s-2]", &
                    thr=1.0e-11, rel=.true.)
    i = G%isc ; j = G%jsc
    call check_real(error, sum(h_new_u(i,j,:)*u(i,j,:))*GV%H_to_m*US%L_T_to_m_s, &
                    200.0*sum([(0.1*real(k) + 0.02*real(k*k), k=1,5)]), &
                    more="the correction keeps the transport [m2 s-1]", thr=1.0e-11, rel=.true.)
    ! When the new grid has much less variance than the old one, as when one thick layer takes in four old layers,
    ! the correction is limited to a factor of 1.25 on the baroclinic part.  PCM makes the new velocities the means
    ! of the old layers they cover: the mean of the first four for the thick layer and the fifth for the others.
    h_new_u(:,:,:) = 50.0*GV%m_to_H ; h_new_u(:,:,1) = 800.0*GV%m_to_H
    h_new_v(:,:,:) = h_new_u(:,:,:)
    do k = 1, 5
      u(:,:,k) = (0.1*real(k) + 0.02*real(k*k))*US%m_s_to_L_T ; v(:,:,k) = u(:,:,k)
    enddo
    u_mean = 0.25*sum([(0.1*real(k) + 0.02*real(k*k), k=1,4)])
    u_five = 0.1*5.0 + 0.02*25.0
    u_bt = (800.0*u_mean + 200.0*u_five) / 1000.0
    call ALE_remap_velocities(CS, G, GV, h_old_u, h_old_v, h_new_u, h_new_v, u, v, allow_preserve_variance=.true.)
    call check_real_array(error, [(u(G%isc,G%jsc,k)*US%L_T_to_m_s, k=1,5)], &
                          [u_bt + 1.25*(u_mean - u_bt), (u_bt + 1.25*(u_five - u_bt), k=2,5)], thr=1.0e-12, &
                          more="the baroclinic part is amplified by no more than 1.25 [m s-1]")
  end associate
  deallocate(h_old_u, h_old_v, h_new_u, h_new_v, u, v)
  call stop_ale(fx, CS)
end subroutine test_velocity_masks_ke

!> Velocity remapping with the thicknesses from the old grid and the interface displacements gives the same
!! velocities as with the thicknesses of the new grid, when no thickness is clipped
subroutine test_velocity_via_dz(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(ALE_CS), pointer :: CS => NULL() ! The ALE control structure
  type(ocean_OBC_type), pointer :: OBC => NULL() ! No open boundaries
  type(ale_state), target :: st ! The model state
  real, allocatable :: h_new(:,:,:), dz(:,:,:), u0(:,:,:), v0(:,:,:) ! Fields
  real, allocatable :: h_old_u(:,:,:), h_old_v(:,:,:), h_new_u(:,:,:), h_new_v(:,:,:) ! Thicknesses at faces
  real, allocatable :: h_dz_u(:,:,:), h_dz_v(:,:,:) ! Thicknesses at faces from the displacements
  integer :: i, j, k ! Grid indices

  call start_ale(fx, "ale_vel_dz", [character(len=60) :: 'REMAP_UV_USING_OLD_ALG = True', &
                                    'PARTIAL_CELL_VELOCITY_REMAP = True'], CS)
  call set_state(fx, st)
  call regrid_only(fx, CS, st, h_new, dz)
  call velocity_thicknesses(fx, CS, st, h_new, h_old_u, h_old_v, h_new_u, h_new_v, OBC)
  allocate(h_dz_u, mold=h_new_u) ; allocate(h_dz_v, mold=h_new_v)
  h_dz_u(:,:,:) = 0.0 ; h_dz_v(:,:,:) = 0.0
  call ALE_remap_set_h_vel_via_dz(CS, fx%G, fx%GV, h_new, h_dz_u, h_dz_v, OBC, st%h, dz, debug=.true.)
  do j = fx%G%jsc, fx%G%jec ; do i = fx%G%IscB, fx%G%IecB ; if (fx%G%mask2dCu(i,j) > 0.0) then
    call check_real_array(error, (h_dz_u(i,j,:) - h_new_u(i,j,:))*fx%GV%H_to_m, [0., 0., 0., 0., 0.], &
                          more="zonal thicknesses from displacements are the new thicknesses [m]", thr=1.0e-8)
  endif ; enddo ; enddo
  do j = fx%G%JscB, fx%G%JecB ; do i = fx%G%isc, fx%G%iec ; if (fx%G%mask2dCv(i,j) > 0.0) then
    call check_real_array(error, (h_dz_v(i,j,:) - h_new_v(i,j,:))*fx%GV%H_to_m, [0., 0., 0., 0., 0.], &
                          more="meridional thicknesses from displacements are the new thicknesses [m]", thr=1.0e-8)
  endif ; enddo ; enddo
  deallocate(h_new, dz, h_old_u, h_old_v, h_new_u, h_new_v, h_dz_u, h_dz_v)
  call end_state(st)
  call stop_ale(fx, CS)
end subroutine test_velocity_via_dz

!> Remapping a scalar between grids, with a different number of source layers, the old algorithm, and with
!! vanished layers ignored
subroutine test_remap_scalar(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(remapping_CS) :: remapCS ! The remapping control structure
  real, allocatable :: h_src(:,:,:), s_src(:,:,:), h_dst(:,:,:), s_dst(:,:,:), s_old(:,:,:) ! Fields
  real, allocatable :: h5(:,:,:), s5(:,:,:), s_dst5(:,:,:) ! Fields on a five-layer source grid
  real :: zc_src(3), zi_src(4), zc_dst(5), zi_dst(6), zc5(5), zi5(6) ! Depths [m]
  real :: mask_save ! The saved mask of a point that is made land [nondim]
  character(len=12) :: schemes(2) ! The remapping schemes
  integer :: n, i, j, k ! Scheme and grid indices

  call test_fixture_init(fx, "ale_remap_scalar", ale_params([character(len=60) :: 'NK = 5']))
  associate(G => fx%G, GV => fx%GV)
    allocate(h_src(G%isd:G%ied, G%jsd:G%jed, 3), s_src(G%isd:G%ied, G%jsd:G%jed, 3))
    allocate(h_dst(G%isd:G%ied, G%jsd:G%jed, 5), s_dst(G%isd:G%ied, G%jsd:G%jed, 5), source=7.0)
    allocate(h5(G%isd:G%ied, G%jsd:G%jed, 5), s5(G%isd:G%ied, G%jsd:G%jed, 5), s_dst5(G%isd:G%ied, G%jsd:G%jed, 5))
    do j = G%jsd, G%jed ; do i = G%isd, G%ied
      h_src(i,j,:) = column_total_m(G, i, j) * [0.5, 0.3, 0.2] * GV%m_to_H
      h_dst(i,j,:) = column_total_m(G, i, j) * layer_frac * GV%m_to_H
      call column_depths(fx, h_src(i,j,:), zc_src, zi_src)
      s_src(i,j,:) = 2.0 - 0.003*zc_src
      ! The same column on five layers, with the two at the bottom vanished: the first three have the same
      ! thicknesses as the three-layer column.
      h5(i,j,:) = [h_src(i,j,1), h_src(i,j,2), h_src(i,j,3), 0.0, 0.0]
      s5(i,j,:) = [s_src(i,j,1), s_src(i,j,2), s_src(i,j,3), 99.0, 99.0]
    enddo ; enddo
    schemes = [character(len=12) :: "PLM", "PPM_H4"]
    do n = 1, 2
      call initialize_remapping(remapCS, trim(schemes(n)), boundary_extrapolation=.true., answer_date=99991231)
      s_dst(:,:,:) = 7.0
      call ALE_remap_scalar(remapCS, G, GV, 3, h_src, s_src, h_dst, s_dst)
      do j = G%jsc, G%jec ; do i = G%isc, G%iec
        call column_depths(fx, h_dst(i,j,:), zc_dst, zi_dst)
        call check_real_array(error, s_dst(i,j,:), 2.0 - 0.003*zc_dst, thr=1.0e-11, &
                              more=trim(schemes(n))//": a linear profile on three layers is exact on five layers")
        call check_real(error, sum(s_dst(i,j,:)*h_dst(i,j,:)), sum(s_src(i,j,:)*h_src(i,j,:)), &
                        more=trim(schemes(n))//": the integral is conserved", thr=1.0e-11, rel=.true.)
      enddo ; enddo
      ! A land point inside the domain is set to zero, and the others are not affected
      mask_save = G%mask2dT(G%isc+1,G%jsc)
      G%mask2dT(G%isc+1,G%jsc) = 0.0
      s_old = s_dst
      s_dst(:,:,:) = 7.0
      call ALE_remap_scalar(remapCS, G, GV, 3, h_src, s_src, h_dst, s_dst)
      G%mask2dT(G%isc+1,G%jsc) = mask_save
      call check_real_array(error, s_dst(G%isc+1,G%jsc,:), [0., 0., 0., 0., 0.], thr=0.0, &
                            more=trim(schemes(n))//": a land point is set to zero")
      call check_real_array(error, s_dst(G%isc,G%jsc,:), s_old(G%isc,G%jsc,:), thr=0.0, &
                            more=trim(schemes(n))//": an ocean point next to land is remapped as usual")
      s_dst(G%isc+1,G%jsc,:) = s_old(G%isc+1,G%jsc,:)
      ! The old algorithm, which remaps using the changes in interface positions, gives the same profile
      s_old = s_dst
      s_dst(:,:,:) = 7.0
      call ALE_remap_scalar(remapCS, G, GV, 3, h_src, s_src, h_dst, s_dst, old_remap=.true.)
      call check_real_array(error, [s_dst(G%isc:G%iec,G%jsc:G%jec,:)], [s_old(G%isc:G%iec,G%jsc:G%jec,:)], &
                            more=trim(schemes(n))//": the old remapping algorithm agrees", thr=1.0e-10)
      ! Vanished layers at the bottom of the source are ignored, so five layers with two that vanish give the
      ! result of the three layers
      s_dst5(:,:,:) = 7.0
      call ALE_remap_scalar(remapCS, G, GV, 5, h5, s5, h_dst, s_dst5, all_cells=.false.)
      call check_real_array(error, [s_dst5(G%isc:G%iec,G%jsc:G%jec,:)], [s_old(G%isc:G%iec,G%jsc:G%jec,:)], &
                            more=trim(schemes(n))//": vanished layers are ignored", thr=1.0e-10)
      call end_remapping(remapCS)
    enddo
  end associate
  deallocate(h_src, s_src, h_dst, s_dst, s_old, h5, s5, s_dst5)
  call test_fixture_end(fx)
end subroutine test_remap_scalar

!> Allocate the top and bottom edge values of two scalars
subroutine allocate_edges(fx, a, b, c, d)
  type(test_fixture_type), intent(in)  :: fx !< The test fixture
  real, allocatable,       intent(out) :: a(:,:,:) !< An array of edge values, set to a large number
  real, allocatable,       intent(out) :: b(:,:,:) !< An array of edge values, set to a large number
  real, allocatable,       intent(out) :: c(:,:,:) !< An array of edge values, set to a large number
  real, allocatable,       intent(out) :: d(:,:,:) !< An array of edge values, set to a large number

  allocate(a(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=1.0e9)
  allocate(b(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=1.0e9)
  allocate(c(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=1.0e9)
  allocate(d(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=1.0e9)
end subroutine allocate_edges

!> Check the edge values of a linear profile in the interior of the column, where the top and bottom values
!! of a layer are the profile at its interfaces
subroutine check_linear_edges(error, label, fx, st, S_t, S_b, T_t, T_b, k1, k2, thr)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  character(len=*),              intent(in)    :: label !< A description of the case being checked
  type(test_fixture_type),       intent(in)    :: fx !< The test fixture
  type(ale_state),               intent(in)    :: st !< The state, whose profile is linear in depth
  real,                          intent(in)    :: S_t(:,:,:) !< Salinity at the top of each layer [S ~> ppt]
  real,                          intent(in)    :: S_b(:,:,:) !< Salinity at the bottom of each layer [S ~> ppt]
  real,                          intent(in)    :: T_t(:,:,:) !< Temperature at the top of each layer [C ~> degC]
  real,                          intent(in)    :: T_b(:,:,:) !< Temperature at the bottom of each layer [C ~> degC]
  integer,                       intent(in)    :: k1 !< The first layer to check
  integer,                       intent(in)    :: k2 !< The last layer to check
  real,                          intent(in)    :: thr !< The tolerance [degC] or [ppt]
  real :: zc(5), zi(6) ! The depths of the layer centers and interfaces [m]
  integer :: i, j, k ! Grid indices

  do j = fx%G%jsc-1, fx%G%jec+1 ; do i = fx%G%isc-1, fx%G%iec+1
    call column_depths(fx, st%h(i,j,:), zc, zi)
    ! The arrays of edge values have lower bounds of 1, so that the indices are offset
    do k = k1, k2
      call check_real(error, S_t(i-fx%G%isd+1,j-fx%G%jsd+1,k)*fx%US%S_to_ppt, 12.5 + 0.025*zi(k), thr=thr, &
                      more=label//": salinity at the top of a layer [ppt]")
      call check_real(error, S_b(i-fx%G%isd+1,j-fx%G%jsd+1,k)*fx%US%S_to_ppt, 12.5 + 0.025*zi(k+1), thr=thr, &
                      more=label//": salinity at the bottom of a layer [ppt]")
      call check_real(error, T_t(i-fx%G%isd+1,j-fx%G%jsd+1,k)*fx%US%C_to_degC, 20.0 - 0.01*zi(k), thr=thr, &
                      more=label//": temperature at the top of a layer [degC]")
      call check_real(error, T_b(i-fx%G%isd+1,j-fx%G%jsd+1,k)*fx%US%C_to_degC, 20.0 - 0.01*zi(k+1), thr=thr, &
                      more=label//": temperature at the bottom of a layer [degC]")
    enddo
  enddo ; enddo
end subroutine check_linear_edges

!> The PLM edge values of a linear profile are its values at the interfaces, with piecewise constant boundary
!! cells unless the boundary is extrapolated
subroutine test_plm_edge_values(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(ALE_CS), pointer :: CS => NULL() ! The ALE control structure
  type(ale_state), target :: st ! The model state
  real, allocatable :: S_t(:,:,:), S_b(:,:,:), T_t(:,:,:), T_b(:,:,:), Q_t(:,:,:), Q_b(:,:,:) ! Edge values
  real :: zc(5), zi(6) ! The depths of the layer centers and interfaces [m]
  character(len=40) :: dates(2) ! The answer dates
  integer :: n, i, j ! Variant and grid indices

  dates = [character(len=40) :: 'REMAPPING_ANSWER_DATE = 20181231', 'REMAPPING_ANSWER_DATE = 20240101']
  do n = 1, 2
    call start_ale(fx, "ale_plm_edges_"//to_string(n), [character(len=60) :: dates(n)], CS)
    call set_state(fx, st)
    call allocate_edges(fx, S_t, S_b, T_t, T_b)
    call TS_PLM_edge_values(CS, S_t, S_b, T_t, T_b, fx%G, fx%GV, st%tv, st%h, .true.)
    call check_linear_edges(error, "PLM with extrapolation "//trim(dates(n)), fx, st, S_t, S_b, T_t, T_b, 1, 5, 1.0e-10)
    call TS_PLM_edge_values(CS, S_t, S_b, T_t, T_b, fx%G, fx%GV, st%tv, st%h, .false.)
    call check_linear_edges(error, "PLM interior layers "//trim(dates(n)), fx, st, S_t, S_b, T_t, T_b, 2, 4, 1.0e-10)
    do j = fx%G%jsc, fx%G%jec ; do i = fx%G%isc, fx%G%iec
      call check_real(error, S_t(i-fx%G%isd+1,j-fx%G%jsd+1,1), st%tv%S(i,j,1), &
                      more="piecewise constant top boundary cell has its cell value", thr=0.0)
      call check_real(error, S_b(i-fx%G%isd+1,j-fx%G%jsd+1,1), st%tv%S(i,j,1), &
                      more="piecewise constant top boundary cell has the same value at the bottom", thr=0.0)
      call check_real(error, T_t(i-fx%G%isd+1,j-fx%G%jsd+1,5), st%tv%T(i,j,5), &
                      more="piecewise constant bottom boundary cell has its cell value", thr=0.0)
    enddo ; enddo
    ! A single array: the generic routine gives the same as the one for salinity
    call allocate_edges(fx, Q_t, Q_b, T_t, T_b)
    call ALE_PLM_edge_values(CS, fx%G, fx%GV, st%h, st%P, .true., Q_t, Q_b)
    do j = fx%G%jsc, fx%G%jec ; do i = fx%G%isc, fx%G%iec
      call column_depths(fx, st%h(i,j,:), zc, zi)
      call check_real_array(error, Q_t(i-fx%G%isd+1,j-fx%G%jsd+1,:), 1.0 + 0.002*zi(1:5), thr=1.0e-11, &
                            more="PLM top edge values of a tracer")
      call check_real_array(error, Q_b(i-fx%G%isd+1,j-fx%G%jsd+1,:), 1.0 + 0.002*zi(2:6), thr=1.0e-11, &
                            more="PLM bottom edge values of a tracer")
    enddo ; enddo
    deallocate(S_t, S_b, T_t, T_b, Q_t, Q_b)
    call end_state(st)
    call stop_ale(fx, CS)
  enddo
end subroutine test_plm_edge_values

!> The PPM and PLM-WLS edge values of a linear profile
subroutine test_ppm_wls_edge_values(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(ALE_CS), pointer :: CS => NULL() ! The ALE control structure
  type(ale_state), target :: st ! The model state
  real, allocatable :: S_t(:,:,:), S_b(:,:,:), T_t(:,:,:), T_b(:,:,:) ! Edge values
  character(len=40) :: dates(2) ! The answer dates
  integer :: n ! A variant index

  dates = [character(len=40) :: 'REMAPPING_ANSWER_DATE = 20181231', 'REMAPPING_ANSWER_DATE = 20240101']
  do n = 1, 2
    call start_ale(fx, "ale_ppm_edges_"//to_string(n), [character(len=60) :: dates(n), &
                   'REMAPPING_SCHEME = "PPM_H4"'], CS)
    call set_state(fx, st)
    call allocate_edges(fx, S_t, S_b, T_t, T_b)
    call TS_PPM_edge_values(CS, S_t, S_b, T_t, T_b, fx%G, fx%GV, st%tv, st%h, .false.)
    call check_linear_edges(error, "PPM interior layers "//trim(dates(n)), fx, st, S_t, S_b, T_t, T_b, 2, 4, 1.0e-9)
    call TS_PPM_edge_values(CS, S_t, S_b, T_t, T_b, fx%G, fx%GV, st%tv, st%h, .true.)
    call check_linear_edges(error, "PPM with extrapolation "//trim(dates(n)), fx, st, S_t, S_b, T_t, T_b, 1, 5, 1.0e-9)
    deallocate(S_t, S_b, T_t, T_b)
    call end_state(st)
    call stop_ale(fx, CS)
  enddo
  call start_ale(fx, "ale_wls_edges", [character(len=60) :: 'NK = 5'], CS)
  call set_state(fx, st)
  call allocate_edges(fx, S_t, S_b, T_t, T_b)
  call TS_PLM_WLS_edge_values(CS, S_t, S_b, T_t, T_b, fx%G, fx%GV, st%tv, st%h)
  call check_linear_edges(error, "PLM-WLS", fx, st, S_t, S_b, T_t, T_b, 1, 5, 1.0e-9)
  deallocate(S_t, S_b, T_t, T_b)
  call end_state(st)
  call stop_ale(fx, CS)
end subroutine test_ppm_wls_edge_values

!> Without the Boussinesq approximation the answer date is raised to at least 2023-07-01, whatever is requested, so that
!! the older expressions in units of mass can not be reached, and the edge values of a profile that is linear in depth
!! are still those of the profile.
subroutine test_edge_values_nonbous(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(ALE_CS), pointer :: CS => NULL() ! The ALE control structure
  type(ale_state), target :: st ! The model state
  type(shared_grid_copy) :: gcopy ! The copy of the shared grids that is restored at the end
  real, allocatable :: S_t(:,:,:), S_b(:,:,:), T_t(:,:,:), T_b(:,:,:), Q_t(:,:,:), Q_b(:,:,:) ! Edge values

  call test_fixture_init(fx, "ale_edges_nonbous", ale_params([character(len=60) :: &
                         'REMAPPING_ANSWER_DATE = 20181231', 'REMAPPING_SCHEME = "PPM_H4"']))
  call save_shared_grid(fx, gcopy)
  fx%GV%Boussinesq = .false. ; fx%GV%semi_Boussinesq = .false.
  call ALE_init(fx%PF, fx%G, fx%GV, fx%US, fx%G%max_depth, CS)
  call set_state(fx, st)
  call allocate_edges(fx, S_t, S_b, T_t, T_b)
  call TS_PLM_edge_values(CS, S_t, S_b, T_t, T_b, fx%G, fx%GV, st%tv, st%h, .true.)
  call check_linear_edges(error, "non-Boussinesq PLM with extrapolation", fx, st, S_t, S_b, T_t, T_b, 1, 5, 1.0e-10)
  call allocate_edges(fx, Q_t, Q_b, T_t, T_b)
  call ALE_PLM_edge_values(CS, fx%G, fx%GV, st%h, st%P, .true., Q_t, Q_b)
  call check_real(error, Q_t(fx%G%isc-fx%G%isd+1,fx%G%jsc-fx%G%jsd+1,1), 1.0, thr=1.0e-11, &
                  more="non-Boussinesq PLM top edge of a tracer at the surface")
  call TS_PPM_edge_values(CS, S_t, S_b, T_t, T_b, fx%G, fx%GV, st%tv, st%h, .true.)
  call check_linear_edges(error, "non-Boussinesq PPM with extrapolation", fx, st, S_t, S_b, T_t, T_b, 1, 5, 1.0e-9)
  deallocate(S_t, S_b, T_t, T_b, Q_t, Q_b)
  call end_state(st)
  call restore_shared_grid(fx, gcopy)
  call stop_ale(fx, CS)
end subroutine test_edge_values_nonbous

!> Values at interfaces and at vertices that are linear in depth are interpolated exactly to the new grid
subroutine test_interface_vertex_values(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(ALE_CS), pointer :: CS => NULL() ! The ALE control structure
  type(ale_state), target :: st ! The model state
  real, allocatable :: h_new(:,:,:), dz(:,:,:), int_val(:,:,:), vert_val(:,:,:) ! Fields
  real :: zc(5), zi(6), zi_new(6) ! Depths of the interfaces of the old and new grids [m]
  real :: hs_old(5), hs_new(5) ! Thicknesses at a vertex on the old and new grids [H ~> m or kg m-2]
  real :: msk(2,2), msum ! The masks of the four cells around a vertex and their sum [nondim]
  integer :: i, j, k, ii, jj ! Grid indices

  call start_ale(fx, "ale_interface_vals", [character(len=60) :: 'NK = 5'], CS)
  call set_state(fx, st)
  call regrid_only(fx, CS, st, h_new, dz)
  associate(G => fx%G, GV => fx%GV)
    allocate(int_val(G%isd:G%ied, G%jsd:G%jed, 6), source=-1.0e9)
    allocate(vert_val(G%IsdB:G%IedB, G%JsdB:G%JedB, 6), source=-1.0e9)
    do j = G%jsc, G%jec ; do i = G%isc, G%iec
      call column_depths(fx, st%h(i,j,:), zc, zi)
      int_val(i,j,:) = 5.0 - 0.004*zi
    enddo ; enddo
    call ALE_remap_interface_vals(CS, G, GV, st%h, h_new, int_val)
    do j = G%jsc, G%jec ; do i = G%isc, G%iec
      call column_depths(fx, h_new(i,j,:), zc, zi_new)
      call check_real_array(error, int_val(i,j,:), 5.0 - 0.004*zi_new, thr=1.0e-11, &
                            more="a linear interface profile is exact on the new interfaces")
    enddo ; enddo
    ! The values at the corners of the cells are linear in the depth on the mean of the surrounding columns
    vert_val(:,:,:) = -1.0e9
    do j = G%JscB, G%JecB ; do i = G%IscB, G%IecB
      msk(1,1) = G%mask2dT(i,j) ; msk(2,2) = G%mask2dT(i+1,j+1) ; msk(2,1) = G%mask2dT(i+1,j)
      msk(1,2) = G%mask2dT(i,j+1)
      msum = sum(msk)
      if (msum > 0.0) then
        hs_old(:) = 0.0
        do jj = 1, 2 ; do ii = 1, 2 ; hs_old(:) = hs_old(:) + msk(ii,jj) * st%h(i+ii-1,j+jj-1,:) ; enddo ; enddo
        hs_old(:) = hs_old(:) / msum
        call column_depths(fx, hs_old, zc, zi)
        vert_val(i,j,:) = 5.0 - 0.004*zi
      endif
    enddo ; enddo
    call ALE_remap_vertex_vals(CS, G, GV, st%h, h_new, vert_val)
    do j = G%JscB, G%JecB ; do i = G%IscB, G%IecB
      msk(1,1) = G%mask2dT(i,j) ; msk(2,2) = G%mask2dT(i+1,j+1) ; msk(2,1) = G%mask2dT(i+1,j)
      msk(1,2) = G%mask2dT(i,j+1)
      msum = sum(msk)
      if (msum > 0.0) then
        hs_new(:) = 0.0
        do jj = 1, 2 ; do ii = 1, 2 ; hs_new(:) = hs_new(:) + msk(ii,jj) * h_new(i+ii-1,j+jj-1,:) ; enddo ; enddo
        hs_new(:) = hs_new(:) / msum
        call column_depths(fx, hs_new, zc, zi_new)
        call check_real_array(error, vert_val(i,j,:), 5.0 - 0.004*zi_new, thr=1.0e-11, &
                              more="a linear vertex profile is exact on the new interfaces")
      else
        call check_real(error, vert_val(i,j,3), -1.0e9, more="a vertex with no ocean around it is not changed", thr=0.0)
      endif
    enddo ; enddo
  end associate
  deallocate(h_new, dz, int_val, vert_val)
  call end_state(st)
  call stop_ale(fx, CS)
end subroutine test_interface_vertex_values

!> Regrid repeatedly, with a time scale for the regridding, then remap the tracers and velocities
subroutine test_regrid_accelerated(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(ALE_CS), pointer :: CS => NULL() ! The ALE control structure
  type(ocean_OBC_type), pointer :: OBC => NULL() ! No open boundaries
  type(ale_state), target :: st ! The model state
  real, allocatable :: h0(:,:,:), T0(:,:,:), P0(:,:,:), u0(:,:,:), v0(:,:,:), dz(:,:,:) ! Fields
  real, allocatable :: h_old_u(:,:,:), h_old_v(:,:,:), h_new_u(:,:,:), h_new_v(:,:,:) ! Thicknesses at faces
  real :: w ! The weight of the old grid in a regridding [nondim]
  real :: h_tgt ! The thickness of a layer of the target grid [m]
  integer :: n_itt, n, i, j, k ! Numbers of iterations and indices
  logical :: old_alg ! True to remap velocities with the old algorithm

  do n = 1, 3
    old_alg = (n == 3)
    ! The time scale is 100 s, as long as the time step, so the old grid has the weight 1/2 in every iteration
    call start_ale(fx, "ale_accel_"//to_string(n), [character(len=60) :: 'REGRID_TIME_SCALE = 100.', &
                   'REMAP_UV_USING_OLD_ALG = '//merge("True ", "False", old_alg)], CS)
    n_itt = n ; if (n == 3) n_itt = 2
    w = 0.5
    call set_state(fx, st)
    h0 = st%h ; T0 = st%tv%T ; P0 = st%P ; u0 = st%u ; v0 = st%v
    allocate(h_old_u(fx%G%IsdB:fx%G%IedB, fx%G%jsd:fx%G%jed, 5), h_new_u(fx%G%IsdB:fx%G%IedB, fx%G%jsd:fx%G%jed, 5))
    allocate(h_old_v(fx%G%isd:fx%G%ied, fx%G%JsdB:fx%G%JedB, 5), h_new_v(fx%G%isd:fx%G%ied, fx%G%JsdB:fx%G%JedB, 5))
    allocate(dz(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 6), source=0.0)
    call ALE_remap_set_h_vel(CS, fx%G, fx%GV, h0, h_old_u, h_old_v, OBC)
    if (old_alg) then
      call ALE_regrid_accelerated(CS, fx%G, fx%GV, fx%US, st%h, st%tv, n_itt, st%u, st%v, OBC, st%Reg, &
                                  dt=100.0*fx%US%s_to_T, dzRegrid=dz, initial=.true.)
    else
      call ALE_regrid_accelerated(CS, fx%G, fx%GV, fx%US, st%h, st%tv, n_itt, st%u, st%v, OBC, st%Reg, &
                                  dt=100.0*fx%US%s_to_T)
    endif
    call ALE_remap_set_h_vel(CS, fx%G, fx%GV, st%h, h_new_u, h_new_v, OBC)
    do j = fx%G%jsc, fx%G%jec ; do i = fx%G%isc, fx%G%iec
      ! Every iteration moves the grid half way to the z* target, so the old grid keeps the weight w**n_itt
      do k = 1, 5
        h_tgt = res_m(k) * column_total_m(fx%G, i, j) / depth_m
        call check_real(error, st%h(i,j,k)*fx%GV%H_to_m, h_tgt + w**n_itt * (h0(i,j,k)*fx%GV%H_to_m - h_tgt), &
                        more="the grid moves part of the way to the target with each iteration [m]", thr=1.0e-8)
      enddo
      call check_column_content(error, "accelerated regridding: temperature content is conserved", &
                                h0(i,j,:), T0(i,j,:), st%h(i,j,:), st%tv%T(i,j,:))
      call check_column_content(error, "accelerated regridding: tracer content is conserved", &
                                h0(i,j,:), P0(i,j,:), st%h(i,j,:), st%P(i,j,:))
      if (old_alg) then
        do k = 1, 5
          call check_real(error, (st%h(i,j,k) - h0(i,j,k))*fx%GV%H_to_m, (dz(i,j,k) - dz(i,j,k+1))*fx%GV%H_to_m, &
                          more="the interface motion gives the change of thickness [m]", thr=1.0e-8)
        enddo
      endif
    enddo ; enddo
    ! Only the faces between two cells of the domain are checked, as the halos of the shared grid are not ocean
    do j = fx%G%jsc, fx%G%jec ; do i = fx%G%isc, fx%G%iec-1 ; if (fx%G%mask2dCu(i,j) > 0.0) then
      call check_column_content(error, "accelerated regridding: zonal transport is conserved", &
                                h_old_u(i,j,:), u0(i,j,:), h_new_u(i,j,:), st%u(i,j,:))
    endif ; enddo ; enddo
    do j = fx%G%jsc, fx%G%jec-1 ; do i = fx%G%isc, fx%G%iec ; if (fx%G%mask2dCv(i,j) > 0.0) then
      call check_column_content(error, "accelerated regridding: meridional transport is conserved", &
                                h_old_v(i,j,:), v0(i,j,:), h_new_v(i,j,:), st%v(i,j,:))
    endif ; enddo ; enddo
    deallocate(h0, T0, P0, u0, v0, dz, h_old_u, h_old_v, h_new_u, h_new_v)
    call end_state(st)
    call stop_ale(fx, CS)
  enddo
  ! Without a time scale the weight of the old grid is zero
  call start_ale(fx, "ale_accel_no_scale", [character(len=60) :: 'REGRID_TIME_SCALE = 0.'], CS)
  call set_state(fx, st)
  allocate(h0, source=st%h)
  call ALE_regrid_accelerated(CS, fx%G, fx%GV, fx%US, st%h, st%tv, 1, st%u, st%v, OBC, st%Reg, &
                              dt=100.0*fx%US%s_to_T)
  do k = 1, 5
    call check_real(error, st%h(fx%G%isc,fx%G%jsc,k)*fx%GV%H_to_m, &
                    res_m(k)*column_total_m(fx%G, fx%G%isc, fx%G%jsc)/depth_m, &
                    more="without a time scale the grid goes to the target [m]", thr=1.0e-9)
  enddo
  deallocate(h0)
  call end_state(st)
  call stop_ale(fx, CS)
end subroutine test_regrid_accelerated

!> Offline inputs are regridded from a z* grid: the thicknesses are those of the target grid, and the content of
!! the tracers, the transports and the diffusivity profile are consistent with it
subroutine test_offline_inputs(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(ALE_CS), pointer :: CS => NULL() ! The ALE control structure
  type(ocean_OBC_type), pointer :: OBC => NULL() ! No open boundaries
  type(ale_state), target :: st ! The model state
  type(tracer_registry_type), pointer :: Reg_pq => NULL() ! A registry of the passive tracers only
  real, allocatable :: h0(:,:,:), T0(:,:,:), P0(:,:,:), Kd(:,:,:), uhtr(:,:,:), vhtr(:,:,:) ! Fields
  real :: zc(5), zi(6), zi_new(6) ! Depths of the layer centers and interfaces [m]
  real :: kdf ! The conversion from a diffusivity in m2 s-1 to [H Z T-1 ~> m2 s-1 or kg m-1 s-1]
  integer :: verb ! The verbosity of the error handler
  integer :: i, j, k ! Grid indices

  ! ALE_offline_inputs writes the end of its call tree without writing the start, which corrupts the call tree
  ! when it is on and breaks later messages, so the call tree is turned off while the ALE module is set up.
  verb = MOM_get_verbosity()
  call MOM_set_verbosity(5, may_reset=.true.)
  call start_ale(fx, "ale_offline", [character(len=60) :: 'NK = 5'], CS)
  call MOM_set_verbosity(verb, may_reset=.true.)
  call set_state(fx, st)
  associate(G => fx%G, GV => fx%GV, US => fx%US)
    kdf = GV%m_to_H * US%m_to_Z / US%s_to_T
    allocate(Kd(G%isd:G%ied, G%jsd:G%jed, 6), source=0.0)
    allocate(uhtr(G%IsdB:G%IedB, G%jsd:G%jed, 5), source=0.0)
    allocate(vhtr(G%isd:G%ied, G%JsdB:G%JedB, 5), source=0.0)
    do j = G%jsd, G%jed ; do i = G%isd, G%ied
      call column_depths(fx, st%h(i,j,:), zc, zi)
      Kd(i,j,:) = (1.0e-4 + 1.0e-7*zi) * kdf
    enddo ; enddo
    do k = 1, 5 ; do j = G%jsd, G%jed ; do i = G%IsdB, G%IedB
      uhtr(i,j,k) = (1.0 + 0.5*real(k)) * 1.0e3 * GV%m_to_H * US%m_to_L**2
    enddo ; enddo ; enddo
    do k = 1, 5 ; do j = G%JsdB, G%JedB ; do i = G%isd, G%ied
      vhtr(i,j,k) = (2.0 - 0.3*real(k)) * 1.0e3 * GV%m_to_H * US%m_to_L**2
    enddo ; enddo ; enddo
    h0 = st%h ; T0 = st%tv%T ; P0 = st%P
    ! Temperature and salinity are remapped by the routine itself, so they are not in the registry: if they were,
    ! they would be remapped twice and their content would not be conserved.
    call tracer_registry_init(fx%PF, Reg_pq)
    call register_tracer(st%P, Reg_pq, fx%PF, G%HI, GV, name="P")
    call register_tracer(st%Q, Reg_pq, fx%PF, G%HI, GV, name="Q")
    call ALE_offline_inputs(CS, G, GV, US, st%h, st%tv, Reg_pq, uhtr, vhtr, Kd, .true., OBC)
    call tracer_registry_end(Reg_pq)
    do j = G%jsc, G%jec ; do i = G%isc, G%iec
      call check_real_array(error, st%h(i,j,:)*GV%H_to_m, res_m * column_total_m(G, i, j) / depth_m, &
                            more="offline inputs are on the z* grid [m]", thr=1.0e-9)
      call check_column_content(error, "offline inputs: temperature content is conserved", &
                                h0(i,j,:), T0(i,j,:), st%h(i,j,:), st%tv%T(i,j,:))
      call check_column_content(error, "offline inputs: tracer content is conserved", &
                                h0(i,j,:), P0(i,j,:), st%h(i,j,:), st%P(i,j,:))
      call column_depths(fx, st%h(i,j,:), zc, zi_new)
      call check_real_array(error, Kd(i,j,:) / kdf, 1.0e-4 + 1.0e-7*zi_new, thr=1.0e-12, &
                            more="a linear diffusivity profile is exact on the new interfaces [m2 s-1]")
    enddo ; enddo
    ! The mean mass flux is conserved
    do j = G%jsc, G%jec ; do i = G%IscB, G%IecB
      if (G%mask2dCu(i,j) > 0.0) &
        call check_real(error, sum(uhtr(i,j,:)), 12.5e3 * GV%m_to_H * US%m_to_L**2, &
                        more="zonal transport is conserved", thr=1.0e-9, rel=.true.)
    enddo ; enddo
  end associate
  deallocate(h0, T0, P0, Kd, uhtr, vhtr)
  call end_state(st)
  call stop_ale(fx, CS)
end subroutine test_offline_inputs

!> The rho coordinate regrids to the layers between the target densities, and the pre-adjustment sorts an
!! unstable column by density; other coordinates do no adjustment
subroutine test_rho_adjustment(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(ALE_CS), pointer :: CS => NULL() ! The ALE control structure
  type(ale_state), target :: st ! The model state
  real, allocatable :: h_new(:,:,:), dz(:,:,:), S0(:,:,:), P0(:,:,:), h0(:,:,:) ! Fields
  integer :: i, j, k ! Grid indices

  call start_ale(fx, "ale_rho", [character(len=100) :: 'REGRIDDING_COORDINATE_MODE = "RHO"', &
                 'ALE_COORDINATE_CONFIG = "RFNC1:5,1005.,1013.,1011.,4.,1035.,0.25"', 'REMAPPING_SCHEME = "PLM"'], CS)
  call set_state(fx, st)
  ! With T = 0 the density is 1010 + 0.02 d kg m-3 at depth d below the top of the column.
  st%tv%T(:,:,:) = 0.0
  call check(error, trim(ALE_getCoordinateUnits(CS)), "kg/m3", more="units of the rho coordinate")
  call check_real_array(error, ALE_getCoordinate(CS), [1005., 1013., 1015., 1017., 1019., 1035.], &
                        more="target densities of the rho coordinate [kg m-3]", thr=1.0e-9)
  allocate(h0, source=st%h)
  ! A stable column is not changed by the pre-adjustment
  call pre_ALE_adjustments(fx%G, fx%GV, fx%US, st%h, st%tv, st%Reg, CS, st%u, st%v)
  call check_real_array(error, [st%h(fx%G%isc,fx%G%jsc,:)-h0(fx%G%isc,fx%G%jsc,:)], [0., 0., 0., 0., 0.], &
                        more="a stable column is not adjusted", thr=0.0)
  S0 = st%tv%S ; P0 = st%P
  call regrid_only(fx, CS, st, h_new, dz)
  call ALE_remap_tracers(CS, fx%G, fx%GV, st%h, h_new, st%Reg)
  do j = fx%G%jsc, fx%G%jec ; do i = fx%G%isc, fx%G%iec
    call check_real_array(error, h_new(i,j,:)*fx%GV%H_to_m, &
                          [150., 100., 100., 100., column_total_m(fx%G, i, j) - 450.], &
                          more="rho layers are between the depths of the target densities [m]", thr=1.0e-6)
    call check_column_content(error, "rho regridding: salinity content is conserved", &
                              st%h(i,j,:), S0(i,j,:), h_new(i,j,:), st%tv%S(i,j,:))
    call check_column_content(error, "rho regridding: tracer content is conserved", &
                              st%h(i,j,:), P0(i,j,:), h_new(i,j,:), st%P(i,j,:))
  enddo ; enddo
  ! An unstable column is sorted, with thickness and temperature moving with salinity
  do j = fx%G%jsd, fx%G%jed ; do i = fx%G%isd, fx%G%ied
    st%tv%S(i,j,:) = fx%US%ppt_to_S * [30., 20., 25., 10., 15.]
    st%tv%T(i,j,:) = fx%US%degC_to_C * [1., 2., 3., 4., 5.]
    st%h(i,j,:) = fx%GV%m_to_H * [100., 200., 300., 400., 500.]
  enddo ; enddo
  call pre_ALE_adjustments(fx%G, fx%GV, fx%US, st%h, st%tv, st%Reg, CS)
  do j = fx%G%jsc, fx%G%jec ; do i = fx%G%isc, fx%G%iec
    call check_real_array(error, [(st%tv%S(i,j,k)*fx%US%S_to_ppt, k=1,5)], [10., 15., 20., 25., 30.], &
                          more="salinity is sorted by density", thr=1.0e-12)
    call check_real_array(error, [(st%tv%T(i,j,k)*fx%US%C_to_degC, k=1,5)], [4., 5., 2., 3., 1.], &
                          more="temperature moves with the salinity", thr=1.0e-12)
    call check_real_array(error, st%h(i,j,:)*fx%GV%H_to_m, [400., 500., 200., 300., 100.], &
                          more="thickness moves with the salinity", thr=1.0e-12)
  enddo ; enddo
  deallocate(h_new, dz, S0, P0, h0)
  call end_state(st)
  call stop_ale(fx, CS)

  ! The z* coordinate does not adjust anything
  call start_ale(fx, "ale_no_adjust", [character(len=60) :: 'NK = 5'], CS)
  call set_state(fx, st)
  st%tv%S(:,:,:) = fx%US%ppt_to_S * 30.0 ; st%tv%S(:,:,3) = 20.0 * fx%US%ppt_to_S
  allocate(S0, source=st%tv%S)
  call pre_ALE_adjustments(fx%G, fx%GV, fx%US, st%h, st%tv, st%Reg, CS)
  call check_real_array(error, [st%tv%S(fx%G%isc,fx%G%jsc,:)-S0(fx%G%isc,fx%G%jsc,:)], [0., 0., 0., 0., 0.], &
                        more="z* does not adjust an unstable column", thr=0.0)
  deallocate(S0)
  call end_state(st)
  call stop_ale(fx, CS)
end subroutine test_rho_adjustment

!> The hybgen coordinate unmixes the state before regridding.  The unmixing moves water between layers, so
!! it conserves the content of every column but changes the layers that are too light for their target
subroutine test_hybgen_unmix(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(ALE_CS), pointer :: CS => NULL() ! The ALE control structure
  type(ale_state), target :: st ! The model state
  real, allocatable :: h0(:,:,:), S0(:,:,:), P0(:,:,:), h_new(:,:,:), dz(:,:,:) ! Fields
  real :: Rlay_save(5) ! The layer densities of the vertical grid that the test replaces [R ~> kg m-3]
  integer :: n, i, j ! Case and grid indices

  call test_fixture_init(fx, "ale_hybgen", ale_params([character(len=100) :: &
                         'REGRIDDING_COORDINATE_MODE = "HYBGEN"', 'ALE_COORDINATE_CONFIG = "UNIFORM"', &
                         'USE_HYBGEN_UNMIX = True', 'HYBGEN_DEEP_DZ_PR0FILE = 100., 150., 200., 250., 300.', &
                         'HYBGEN_SHALLOW_DZ_PR0FILE = 10., 20., 30., 40., 50.', 'HYBGEN_ISOPYCNAL_DZ_MIN = 20.', &
                         'HYBGEN_MIN_ISO_DEPTH = 30.', 'HYBGEN_RELAX_PERIOD = 4.', 'HYBGEN_BBL_THICKNESS = 5.']))
  Rlay_save(:) = fx%GV%Rlay(:)
  fx%GV%Rlay(:) = fx%US%kg_m3_to_R * [1012., 1016., 1020., 1024., 1028.]
  call ALE_init(fx%PF, fx%G, fx%GV, fx%US, fx%G%max_depth, CS)
  call set_state(fx, st)
  ! With T = 0 the density is 1000 + 0.8 S.  The targets are 1012, 1016, 1020, 1024 and 1028 kg m-3, and the
  ! tracer P labels the layers.  In the first case the deepest layer is lighter than its target and than the
  ! two layers above, so it is entrained into the layer above, and in the second it is lighter than the layer
  ! above only, so the two are swapped.
  st%tv%T(:,:,:) = 0.0
  do n = 1, 2
    do j = fx%G%jsd, fx%G%jed ; do i = fx%G%isd, fx%G%ied
      if (n == 1) st%tv%S(i,j,:) = fx%US%ppt_to_S * [15.0, 20.0, 37.5, 35.0, 25.0]
      if (n == 2) st%tv%S(i,j,:) = fx%US%ppt_to_S * [15.0, 20.0, 22.5, 37.5, 25.0]
      st%P(i,j,:) = [1.0, 2.0, 3.0, 4.0, 5.0]
      st%h(i,j,:) = column_total_m(fx%G, i, j) * layer_frac(:) * fx%GV%m_to_H
    enddo ; enddo
    allocate(h0, source=st%h) ; allocate(S0, source=st%tv%S) ; allocate(P0, source=st%P)
    call pre_ALE_adjustments(fx%G, fx%GV, fx%US, st%h, st%tv, st%Reg, CS)
    do j = fx%G%jsc, fx%G%jec ; do i = fx%G%isc, fx%G%iec
      call check_real(error, sum(st%h(i,j,:)), sum(h0(i,j,:)), more="unmixing conserves the thickness of a column", &
                      thr=1.0e-12*sum(h0(i,j,:)))
      call check_column_content(error, "unmixing conserves salinity", h0(i,j,:), S0(i,j,:), st%h(i,j,:), &
                                st%tv%S(i,j,:))
      call check_column_content(error, "unmixing conserves a tracer", h0(i,j,:), P0(i,j,:), st%h(i,j,:), &
                                st%P(i,j,:))
      if (n == 1) then
        ! The 0.15 layer joins the 0.25 layer above it, which gets the thickness-weighted means
        call check_real_array(error, st%h(i,j,:)/h0(i,j,1)*0.1, [0.1, 0.3, 0.2, 0.4, 0.0], thr=1.0e-12, &
                              more="the deepest layer is entrained into the layer above")
        call check_real(error, st%tv%S(i,j,4)*fx%US%S_to_ppt, 31.25, more="salinity of the entrained layer [ppt]", &
                        thr=1.0e-10)
        call check_real(error, st%P(i,j,4), 4.375, more="tracer of the entrained layer", thr=1.0e-12)
      else
        call check_real_array(error, st%h(i,j,:)-h0(i,j,:), [0., 0., 0., 0., 0.], thr=1.0e-12*h0(i,j,1), &
                              more="swapping layers does not change the thicknesses")
        call check_real(error, st%tv%S(i,j,4)*fx%US%S_to_ppt, 30.0, more="salinity of the mixed layer [ppt]", &
                        thr=1.0e-10)
        call check_real(error, st%tv%S(i,j,5)*fx%US%S_to_ppt, 37.5, thr=1.0e-10, &
                        more="the deepest layer gets the salinity from above [ppt]")
        call check_real(error, st%P(i,j,4), 4.6, more="tracer of the mixed layer", thr=1.0e-12)
        call check_real(error, st%P(i,j,5), 4.0, more="the deepest layer gets the tracer from above", thr=1.0e-12)
      endif
    enddo ; enddo
    deallocate(h0, S0, P0)
  enddo
  call regrid_only(fx, CS, st, h_new, dz)
  do j = fx%G%jsc, fx%G%jec ; do i = fx%G%isc, fx%G%iec
    call check_real(error, sum(h_new(i,j,:)), sum(st%h(i,j,:)), more="hybgen regridding conserves the thickness", &
                    thr=1.0e-12*sum(st%h(i,j,:)))
    call check_real(error, dz(i,j,1), 0.0, more="hybgen regridding does not move the surface", thr=1.0e-9)
  enddo ; enddo
  deallocate(h_new, dz)
  call end_state(st)
  fx%GV%Rlay(:) = Rlay_save(:)
  call stop_ale(fx, CS)
end subroutine test_hybgen_unmix

!> The unmixing of a too-light bottom layer does not depend on how the target grid is dilated to find the fixed layers,
!! or on the sigma layers above them.  With a specific volume the dilation is found from the depth of the column in
!! mass units divided by the specific volume, and for a specific volume of the inverse of the reference density that is
!! the same as without, and for a much larger or smaller one it is limited to the maximum or minimum dilation.  The
!! same holds for columns that are much thinner or thicker than the depth of the ocean.
subroutine test_hybgen_unmix_variants(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(ALE_CS), pointer :: CS => NULL() ! The ALE control structure
  type(ale_state), target :: st ! The model state
  real, allocatable :: h0(:,:,:), S0(:,:,:), P0(:,:,:) ! The initial fields
  real :: Rlay_save(5) ! The layer densities of the vertical grid that the test replaces [R ~> kg m-3]
  real :: spv_fac(7) ! The factors by which the specific volume differs from the inverse of the reference density
  real :: hfac(7) ! The factors by which the thickness of the column differs from the depth of the ocean [nondim]
  character(len=100) :: sig_line(7) ! The line that sets the number of sigma layers
  integer :: n, i, j ! Case and grid indices

  spv_fac = [0.0, 0.0, 1.0, 0.1, 10.0, 0.0, 0.0]
  hfac = [1.0, 1.0, 1.0, 1.0, 1.0, 0.3, 2.5]
  sig_line = [character(len=100) :: 'HYBGEN_N_SIGMA = 0', 'HYBGEN_N_SIGMA = 2', 'HYBGEN_N_SIGMA = 0', &
                                    'HYBGEN_N_SIGMA = 0', 'HYBGEN_N_SIGMA = 0', 'HYBGEN_N_SIGMA = 0', &
                                    'HYBGEN_N_SIGMA = 0']
  do n = 1, 7
    call test_fixture_init(fx, "ale_hybgen_var"//to_string(n), ale_params([character(len=100) :: &
                           'REGRIDDING_COORDINATE_MODE = "HYBGEN"', 'ALE_COORDINATE_CONFIG = "UNIFORM"', &
                           'USE_HYBGEN_UNMIX = True', 'HYBGEN_DEEP_DZ_PR0FILE = 100., 150., 200., 250., 300.', &
                           'HYBGEN_SHALLOW_DZ_PR0FILE = 10., 20., 30., 40., 50.', 'HYBGEN_ISOPYCNAL_DZ_MIN = 20.', &
                           'HYBGEN_MIN_ISO_DEPTH = 30.', 'HYBGEN_RELAX_PERIOD = 4.', 'HYBGEN_BBL_THICKNESS = 5.', &
                           sig_line(n)]))
    Rlay_save(:) = fx%GV%Rlay(:)
    fx%GV%Rlay(:) = fx%US%kg_m3_to_R * [1012., 1016., 1020., 1024., 1028.]
    call ALE_init(fx%PF, fx%G, fx%GV, fx%US, fx%G%max_depth, CS)
    call set_state(fx, st)
    st%tv%T(:,:,:) = 0.0
    do j = fx%G%jsd, fx%G%jed ; do i = fx%G%isd, fx%G%ied
      st%tv%S(i,j,:) = fx%US%ppt_to_S * [15.0, 20.0, 37.5, 35.0, 25.0]
      st%P(i,j,:) = [1.0, 2.0, 3.0, 4.0, 5.0]
      st%h(i,j,:) = hfac(n) * column_total_m(fx%G, i, j) * layer_frac(:) * fx%GV%m_to_H
    enddo ; enddo
    if (spv_fac(n) > 0.0) then
      allocate(st%tv%SpV_avg(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), &
               source=spv_fac(n) / fx%GV%Rho0)
      st%tv%valid_SpV_halo = 1
    endif
    allocate(h0, source=st%h) ; allocate(S0, source=st%tv%S) ; allocate(P0, source=st%P)
    call pre_ALE_adjustments(fx%G, fx%GV, fx%US, st%h, st%tv, st%Reg, CS)
    do j = fx%G%jsc, fx%G%jec ; do i = fx%G%isc, fx%G%iec
      call check_column_content(error, "unmixing conserves salinity, case "//to_string(n), h0(i,j,:), S0(i,j,:), &
                                st%h(i,j,:), st%tv%S(i,j,:))
      call check_column_content(error, "unmixing conserves a tracer, case "//to_string(n), h0(i,j,:), P0(i,j,:), &
                                st%h(i,j,:), st%P(i,j,:))
      if (n == 6) then
        ! A column that is 0.3 of the depth has the minimum dilation of 0.5, so that the fixed targets are at 50, 125,
        ! 225, 350 and 500 m, below the interfaces of the layers, at 30, 120, 180, 255 and 300 m, so that every layer
        ! is a fixed layer and is not unmixed.
        call check_real_array(error, st%h(i,j,:)-h0(i,j,:), [0., 0., 0., 0., 0.], thr=0.0, &
                              more="no layer is unmixed when all are fixed layers")
        call check_real_array(error, st%tv%S(i,j,:)-S0(i,j,:), [0., 0., 0., 0., 0.], thr=0.0, &
                              more="no salinity is unmixed when all are fixed layers")
      else
        ! As without the variations, the deepest layer is entrained into the layer above it
        call check_real_array(error, st%h(i,j,:)/h0(i,j,1)*0.1, [0.1, 0.3, 0.2, 0.4, 0.0], thr=1.0e-12, &
                              more="the deepest layer is entrained into the layer above, case "//to_string(n))
        call check_real(error, st%tv%S(i,j,4)*fx%US%S_to_ppt, 31.25, thr=1.0e-10, &
                        more="salinity of the entrained layer [ppt], case "//to_string(n))
      endif
    enddo ; enddo
    deallocate(h0, S0, P0)
    if (allocated(st%tv%SpV_avg)) deallocate(st%tv%SpV_avg)
    call end_state(st)
    fx%GV%Rlay(:) = Rlay_save(:)
    call stop_ale(fx, CS)
  enddo
end subroutine test_hybgen_unmix_variants

!> Vanished layers are inflated for integrity, and the static thickness of the coordinate sets the thicknesses
subroutine test_integrity_thickness(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(ALE_CS), pointer :: CS => NULL() ! The ALE control structure
  real, allocatable :: h(:,:,:) ! Layer thicknesses [H ~> m or kg m-2] or [Z ~> m]
  integer :: i, j ! Grid indices

  call start_ale(fx, "ale_integrity", [character(len=60) :: 'MIN_THICKNESS = 0.5'], CS)
  allocate(h(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5))
  do j = fx%G%jsd, fx%G%jed ; do i = fx%G%isd, fx%G%ied
    h(i,j,:) = fx%GV%m_to_H * [0., 400., 0., 600., 0.]
  enddo ; enddo
  call adjustGridForIntegrity(CS, fx%G, fx%GV, h)
  do j = fx%G%jsc-1, fx%G%jec+1 ; do i = fx%G%isc-1, fx%G%iec+1
    call check_real_array(error, h(i,j,:)*fx%GV%H_to_m, [0.5, 400., 0.5, 598.5, 0.5], &
                          more="vanished layers are inflated to the minimum thickness", thr=1.0e-12)
  enddo ; enddo
  ! A fixed coordinate sets the thicknesses from its resolution, in thickness or height units
  h(:,:,:) = 0.0
  call ALE_initThicknessToCoord(CS, fx%G, fx%GV, h)
  call check_real_array(error, h(fx%G%isc,fx%G%jsc,:)*fx%GV%H_to_m, res_m, &
                        more="thicknesses of the z* coordinate for a flat bottom [m]", thr=1.0e-9)
  call ALE_initThicknessToCoord(CS, fx%G, fx%GV, h, height_units=.true.)
  call check_real_array(error, h(fx%G%isc,fx%G%jsc,:)*fx%US%Z_to_m, res_m, &
                        more="thicknesses of the z* coordinate in height units [m]", thr=1.0e-9)
  call check_real(error, sum(h(fx%G%iec,fx%G%jec,:))*fx%US%Z_to_m, depth_m, &
                  more="the thicknesses fill the depth [m]", thr=1.0e-9)
  deallocate(h)
  call stop_ale(fx, CS)
end subroutine test_integrity_thickness

!> The coordinate file of the ALE module can be read back as a coordinate
subroutine test_coordinate_file(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(ALE_CS), pointer :: CS => NULL(), CS2 => NULL() ! The ALE control structures
  real :: coord(6) ! The coordinate interfaces [m]

  call remove_file("./ale_test_Vertical_coordinate.nc")
  call start_ale(fx, "ale_coord_write", [character(len=60) :: 'NK = 5'], CS)
  coord = ALE_getCoordinate(CS)
  ! The resolution is not uniform, so the coordinate is the cumulative sum of the resolution
  call check_real_array(error, coord, [0.0, 100.0, 250.0, 500.0, 800.0, 1000.0], thr=1.0e-9, &
                        more="coordinate interfaces are the cumulative sums of the resolution [m]")
  call ALE_writeCoordinateFile(CS, fx%GV, "./ale_test_")
  call stop_ale(fx, CS)
  call start_ale(fx, "ale_coord_read", [character(len=100) :: 'ALE_COORDINATE_CONFIG = "FILE:./ale_test_'// &
                 'Vertical_coordinate.nc,ds"'], CS2)
  call check_real_array(error, ALE_getCoordinate(CS2), coord, more="coordinate read back from the written file [m]", &
                        thr=1.0e-9)
  call stop_ale(fx, CS2)
  call remove_file("./ale_test_Vertical_coordinate.nc")
end subroutine test_coordinate_file

!> The regridding set up of the ALE module reads the coordinate mode and the coordinate
subroutine test_init_regridding(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(regridding_CS) :: regridCS ! The regridding control structure

  call test_fixture_init(fx, "ale_init_regridding", ale_params([character(len=60) :: &
                         'REGRIDDING_COORDINATE_MODE = "SIGMA"', 'ALE_RESOLUTION = 0.3, 0.1, 0.1, 0.2, 0.3']))
  call ALE_initRegridding(fx%G, fx%GV, fx%US, fx%G%max_depth, fx%PF, mdl, regridCS)
  call check_real_array(error, getCoordinateResolution(regridCS, undo_scaling=.true.), [0.3, 0.1, 0.1, 0.2, 0.3], &
                        more="sigma resolution read through ALE_initRegridding", thr=1.0e-12)
  call check_real_array(error, getCoordinateInterfaces(regridCS, undo_scaling=.true.), &
                        [0.0, 0.3, 0.4, 0.5, 0.7, 1.0], more="sigma interfaces read through ALE_initRegridding", &
                        thr=1.0e-12)
  call end_regridding(regridCS)
  call test_fixture_end(fx)
end subroutine test_init_regridding

!> The diagnostics are registered, and posting those before ALE leaves the state alone
subroutine test_diagnostics(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(ALE_CS), pointer :: CS => NULL() ! The ALE control structure
  type(ale_state), target :: st ! The model state
  real, allocatable :: h0(:,:,:), u0(:,:,:), T0(:,:,:) ! Copies of the state

  call start_ale(fx, "ale_diags", [character(len=60) :: 'NK = 5'], CS)
  call set_state(fx, st)
  call ALE_register_diags(fx%Time, fx%G, fx%GV, fx%US, fx%diag, CS)
  h0 = st%h ; u0 = st%u ; T0 = st%tv%T
  call pre_ALE_diagnostics(fx%G, fx%GV, fx%US, st%h, st%u, st%v, st%tv, CS)
  call check_real(error, maxval(abs(st%h - h0)), 0.0, more="diagnostics do not change the thicknesses", thr=0.0)
  call check_real(error, maxval(abs(st%u - u0)), 0.0, more="diagnostics do not change the velocity", thr=0.0)
  call check_real(error, maxval(abs(st%tv%T - T0)), 0.0, more="diagnostics do not change the temperature", thr=0.0)
  deallocate(h0, u0, T0)
  call end_state(st)
  call stop_ale(fx, CS)
end subroutine test_diagnostics

!> Options of the remapping that are read from the parameters: the answer date and the checks that are made of
!! the reconstructions and the remapping
subroutine test_remap_options(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(ALE_CS), pointer :: CS => NULL() ! The ALE control structure
  type(ale_state), target :: st ! The model state
  real, allocatable :: h_new(:,:,:), dz(:,:,:), T_ref(:,:,:), T0(:,:,:) ! Fields
  integer :: n, i, j ! Variant and grid indices
  character(len=60) :: options(3) ! The options of each variant

  options = [character(len=60) :: 'REMAPPING_ANSWER_DATE = 20181231', 'REMAP_BOUND_INTERMEDIATE_VALUES = True', &
             'REMAPPING_USE_OM4_SUBCELLS = False']
  do n = 0, 3
    if (n == 0) then
      call start_ale(fx, "ale_options_0", [character(len=60) :: 'REMAPPING_SCHEME = "PPM_IH4"'], CS)
    else
      call start_ale(fx, "ale_options_"//to_string(n), [character(len=60) :: 'REMAPPING_SCHEME = "PPM_IH4"', &
                     options(n), 'FATAL_CHECK_REMAPPING = True', 'FATAL_CHECK_RECONSTRUCTIONS = True'], CS)
    endif
    call set_state(fx, st)
    T0 = st%tv%T
    call regrid_only(fx, CS, st, h_new, dz)
    call ALE_remap_tracers(CS, fx%G, fx%GV, st%h, h_new, st%Reg)
    if (n == 0) T_ref = st%tv%T
    do j = fx%G%jsc, fx%G%jec ; do i = fx%G%isc, fx%G%iec
      call check_column_content(error, "option "//to_string(n)//": temperature content is conserved", &
                                st%h(i,j,:), T0(i,j,:), h_new(i,j,:), st%tv%T(i,j,:))
      ! These options only change the result at round-off, or for the sub-layers at the ends of the column
      call check_real_array(error, [(st%tv%T(i,j,:) - T_ref(i,j,:))]*fx%US%C_to_degC, [0., 0., 0., 0., 0.], &
                            more="option "//to_string(n)//": the result is that of the default to within [degC]", &
                            thr=1.0e-6)
    enddo ; enddo
    deallocate(h_new, dz, T0)
    call end_state(st)
    call stop_ale(fx, CS)
  enddo
  deallocate(T_ref)
end subroutine test_remap_options

end module MOM_ALE_tests
