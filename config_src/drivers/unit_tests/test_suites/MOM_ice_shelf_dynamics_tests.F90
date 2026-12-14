! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the dynamics of the ice shelf, MOM_ice_shelf_dynamics: the driving stress, the velocity masks, the
!! solution of the shallow shelf equations for the velocities against an analytic solution, the viscosity and basal
!! traction, the advection of the thickness and the movement of the front, calving, and the grounding fraction.
!!
!! The grid is 8 cells of 100 km in x and 3 cells of 100 km in y (set by the driver).  The shelf state and the
!! dynamics are set up without files by registering the restart fields, setting them and calling
!! initialize_ice_shelf_dyn as if from a restart.  The ice has a density of 900 kg m-3 and the ocean 1035 kg m-3, and
!! the sea floor is deep enough that the ice floats unless the test says otherwise.  The tests set up and compare in
!! MKS units, so that they run with dimensional rescaling to check the unit conversions.
module MOM_ice_shelf_dynamics_tests

use MOM_grid, only : ocean_grid_type
use MOM_ice_shelf_dynamics, only : ice_shelf_dyn_CS, register_ice_shelf_dyn_restarts, initialize_ice_shelf_dyn
use MOM_ice_shelf_dynamics, only : update_ice_shelf, ice_shelf_dyn_end, calc_shelf_driving_stress
use MOM_ice_shelf_dynamics, only : update_velocity_masks, ice_shelf_solve_outer, calc_shelf_visc
use MOM_ice_shelf_dynamics, only : calc_shelf_basal_prefactors, calc_shelf_taub, interpolate_H_to_B, ice_shelf_advect
use MOM_ice_shelf_dynamics, only : slope_limiter, quad_area, bilinear_shape_functions, update_OD_ffrac
use MOM_ice_shelf_dynamics, only : update_OD_ffrac_uncoupled, ice_time_step_CFL, change_in_draft
use MOM_ice_shelf_dynamics, only : ice_shelf_min_thickness_calve, calve_to_mask, volume_above_floatation
use MOM_ice_shelf_dynamics, only : masked_var_grounded, IS_dynamics_post_data, ice_visc_diag
use MOM_ice_shelf_dynamics, only : initialize_diagnostic_fields, shelf_advance_front, ice_shelf_temp
use MOM_ice_shelf_dynamics, only : write_ice_shelf_energy, compute_basal_coef, sum_square_matrix
use MOM_ice_shelf_dynamics, only : CG_action_subgrid_basal, CG_diagonal_subgrid_basal, bilinear_shape_functions_subgrid
use MOM_IS_diag_mediator, only : diag_ctrl, MOM_IS_diag_mediator_init, MOM_IS_diag_mediator_end
use MOM_IS_diag_mediator, only : MOM_IS_diag_mediator_infrastructure_init, set_IS_axes_info
use MOM_ice_shelf_state, only : ice_shelf_state, ice_shelf_state_init, ice_shelf_state_end
use MOM_restart, only : MOM_restart_CS, restart_init
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_ice_shelf_test_utils, only : write_T_file
use MOM_testdrive_utils, only : check, check_real, check_real_array, fail, remove_file
use MOM_time_manager, only : time_type, set_time
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, collect_diag_tests

real, parameter :: rho_ice = 900.0 !< The density of ice-shelf ice [kg m-3]
real, parameter :: rho_ocn = 1035.0 !< The reference density of the ocean [kg m-3]
real, parameter :: g_earth = 9.8 !< The gravitational acceleration [m s-2]
real, parameter :: dx = 1.0e5 !< The width of the grid cells [m]

!> The ice shelf state and its dynamics control structure
type :: dyn_setup
  type(ice_shelf_state), pointer :: ISS => NULL() !< The ice shelf state
  type(ice_shelf_dyn_CS), pointer :: dCS => NULL() !< The ice shelf dynamics control structure
  type(MOM_restart_CS), pointer :: restart_CS => NULL() !< The restart control structure
  type(diag_ctrl), pointer :: diag => NULL() !< The diagnostic control structure of the ice shelf
end type dyn_setup

contains

!> Collect the tests
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("slope limiter, quadrilateral area and shape functions", test_numerics), &
    new_unittest("driving stress of a sloping floating shelf", test_driving_stress), &
    new_unittest("velocity solution against the analytic 1-d shelf", test_weertman), &
    new_unittest("grounded shelf slowed by basal friction", test_grounded), &
    new_unittest("shelf with fixed walls stays at rest", test_rest), &
    new_unittest("ice viscosity", test_viscosity), &
    new_unittest("basal traction and grounding", test_basal), &
    new_unittest("thickness advection and front movement", test_advect), &
    new_unittest("iceberg calving of the front", test_calve_bergs), &
    new_unittest("calving by thickness and by mask", test_calving), &
    new_unittest("calving mask read from a file", test_calve_mask_file), &
    new_unittest("time step, draft, volume above floatation", test_diagnostics), &
    new_unittest("ice flowing into partial cells and overflow", test_front_overflow), &
    new_unittest("driving stress of a shelf with ends and options", test_driving_stress_more), &
    new_unittest("surface slope in y of a floating shelf", test_slope_y), &
    new_unittest("velocity masks from the face codes", test_velocity_masks), &
    new_unittest("temperature advection and snow accumulation", test_temperature), &
    new_unittest("energy and mass file", test_energy_file), &
    new_unittest("basal friction coefficients and matrix sums", test_basal_coef), &
    new_unittest("sub-grid shape functions", test_subgrid_shape), &
    new_unittest("sub-grid basal friction of partly grounded elements", test_subgrid_basal) ]
end subroutine collect_tests

!> Collect the test of the diagnostics, which has to run in a program of its own with the diagnostics requested
subroutine collect_diag_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("diagnostics of the dynamics", test_diagnostics_post) ]
end subroutine collect_diag_tests

!> Allocate the shelf state and the dynamics, with the registered fields, for the dynamic shelf.  The caller sets
!! the fields and then calls finish_dyn.
subroutine setup_dyn(fx, name, extra, D, basal_exp)
  type(test_fixture_type), target, intent(inout) :: fx !< The model setup
  character(len=*),        intent(in)    :: name  !< A name for the test
  character(len=*),        intent(in)    :: extra(:) !< Extra lines of MOM_input text
  type(dyn_setup),         intent(inout) :: D !< The shelf state and dynamics
  real,          optional, intent(in)    :: basal_exp !< The exponent of the basal friction law [nondim]
  character(len=60), allocatable :: lines(:) ! All of the lines of MOM_input text
  character(len=60) :: basal_line ! The line for the basal friction exponent
  real :: exponent ! The exponent of the basal friction law [nondim]

  exponent = 1.0
  if (present(basal_exp)) exponent = basal_exp
  write(basal_line, '(a,f5.2)') 'BASAL_FRICTION_EXP = ', exponent
  lines = [ character(len=60) :: 'DYNAMIC_SHELF_MASS = True', 'ICE_VELOCITY_TIMESTEP = 3600.0', &
      basal_line, 'REENTRANT_X = False', 'DENSITY_ICE = 900.0' ]
  lines = [ lines, [ character(len=60) :: extra ] ]
  call test_fixture_init(fx, name, lines)
  call MOM_IS_diag_mediator_infrastructure_init()
  allocate(D%diag)
  call MOM_IS_diag_mediator_init(fx%G, fx%US, fx%PF, D%diag, component='MOM_IceShelf')
  call set_IS_axes_info(fx%G, D%diag)
  call ice_shelf_state_init(D%ISS, fx%G)
  call restart_init(fx%PF, D%restart_CS, "Shelf.res")
  call register_ice_shelf_dyn_restarts(fx%G, fx%US, fx%PF, D%dCS, D%restart_CS)
  D%ISS%hmask(:,:) = 0.0
  D%dCS%bed_elev(:,:) = 1000.0 * fx%US%m_to_Z
  D%dCS%AGlen_visc(:,:) = 2.261e-25
end subroutine setup_dyn

!> Finish setting up the dynamics, with the shelf state that the test has set, as if from a restart.
subroutine finish_dyn(fx, D)
  type(test_fixture_type), intent(inout) :: fx !< The model setup
  type(dyn_setup),         intent(inout) :: D !< The shelf state and dynamics
  type(time_type) :: Time ! The model time [s]

  Time = set_time(0)
  D%ISS%mass_shelf(:,:) = D%ISS%h_shelf(:,:) * (rho_ice * fx%US%kg_m3_to_R)
  call initialize_ice_shelf_dyn(fx%PF, Time, D%ISS, D%dCS, fx%G, fx%US, D%diag, .false., &
                                2100.0*fx%US%J_kg_to_Q/fx%US%degC_to_C, Time, "./")
end subroutine finish_dyn

!> The gravitational acceleration used by the dynamics, in MKS units [m s-2]
real function g_mks(fx, D)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(dyn_setup),         intent(in) :: D  !< The shelf state and dynamics

  g_mks = D%dCS%g_Earth * ((fx%US%L_to_m**2 * fx%US%m_to_Z) * fx%US%s_to_T**2)
end function g_mks

!> Clean up the dynamics after a test.
subroutine end_dyn(fx, D)
  type(test_fixture_type), intent(inout) :: fx !< The model setup
  type(dyn_setup),         intent(inout) :: D !< The shelf state and dynamics

  call ice_shelf_dyn_end(D%dCS)
  call ice_shelf_state_end(D%ISS)
  call MOM_IS_diag_mediator_end(D%diag)
  deallocate(D%diag)
  call test_fixture_end(fx)
end subroutine end_dyn

!> Fill the first n_ice columns of the grid, starting at the west edge of the domain, with a slab of ice of
!! a given thickness [m] that has a given slope in x [m per cell].  The halos are left empty, as there is no ice
!! outside of the domain.
subroutine fill_slab(fx, D, n_ice, h0, slope)
  type(test_fixture_type), intent(in)    :: fx !< The model setup
  type(dyn_setup),         intent(inout) :: D  !< The shelf state and dynamics
  integer,                 intent(in)    :: n_ice !< The number of columns of ice
  real,                    intent(in)    :: h0 !< The thickness in the first column [m]
  real,                    intent(in)    :: slope !< The increase of the thickness from cell to cell [m]
  integer :: i, j

  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    if (i - fx%G%isc < n_ice) then
      D%ISS%hmask(i,j) = 1.0
      D%ISS%h_shelf(i,j) = (h0 + slope*real(i - fx%G%isc)) * fx%US%m_to_Z
      D%ISS%area_shelf_h(i,j) = fx%G%areaT(i,j)
    endif
  enddo ; enddo
end subroutine fill_slab

!> The Van Leer slope limiter is 2 a / (a + b) for a and b of the same sign, and zero otherwise: 2 * 1 / 4 = 0.5 for
!! (1, 3), 1 for equal slopes, and 0 where the signs differ or for a zero slope.  The area of a quadrilateral is that
!! of a rectangle 3 by 2 (6), of a parallelogram of base 3 and height 2 (6) and of a trapezoid with parallel sides
!! of 4 and 2 and height 2 (6).  The gradients of the bilinear basis functions of a rectangle dx by dy are those of
!! (1 - x/dx)(1 - y/dy) for the first node, so d/dx is -(1 - y)/dx and d/dy is -(1 - x)/dy at the quadrature
!! points, where x and y are (1 -/+ sqrt(1/3))/2 of the cell, and the gradients of the four basis functions
!! sum to zero at a quadrature point because their sum is the constant 1.
subroutine test_numerics(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: phi(8,4) ! The gradients of the basis functions at the quadrature points [m-1]
  real :: area ! The area of the cell [m2]
  real :: xq, yq ! The relative positions of the quadrature point [nondim]
  integer :: q, n

  call check_real(error, slope_limiter(1.0, 3.0), 0.5, thr=1e-14, more="slope limiter of slopes of 1 and 3")
  call check_real(error, slope_limiter(2.0, 2.0), 1.0, thr=1e-14, more="slope limiter of equal slopes")
  call check_real(error, slope_limiter(-1.0, -3.0), 0.5, thr=1e-14, more="slope limiter of slopes below zero")
  call check_real(error, slope_limiter(1.0, -3.0), 0.0, more="slope limiter of slopes of opposite signs")
  call check_real(error, slope_limiter(0.0, 3.0), 0.0, more="slope limiter with a zero slope")
  call check_real(error, quad_area([0.0, 3.0, 0.0, 3.0], [0.0, 0.0, 2.0, 2.0]), 6.0, thr=1e-12, more="rectangle area")
  call check_real(error, quad_area([0.0, 3.0, 1.0, 4.0], [0.0, 0.0, 2.0, 2.0]), 6.0, thr=1e-12, &
    more="parallelogram area")
  call check_real(error, quad_area([0.0, 4.0, 1.0, 3.0], [0.0, 0.0, 2.0, 2.0]), 6.0, thr=1e-12, more="trapezoid area")
  call bilinear_shape_functions([0.0, 3.0, 0.0, 3.0], [0.0, 0.0, 2.0, 2.0], phi, area)
  call check_real(error, area, 6.0, thr=1e-12, more="shape functions: area of the rectangle")
  do q=1,4
    xq = 0.5*(1.0 + merge(-1.0, 1.0, (q == 1) .or. (q == 3))*sqrt(1.0/3.0))
    yq = 0.5*(1.0 + merge(-1.0, 1.0, q <= 2)*sqrt(1.0/3.0))
    call check_real(error, phi(1,q), -(1.0 - yq)/3.0, thr=1e-12, more="shape functions: d/dx of the first node")
    call check_real(error, phi(2,q), -(1.0 - xq)/2.0, thr=1e-12, more="shape functions: d/dy of the first node")
    call check_real(error, phi(7,q), yq/3.0, thr=1e-12, more="shape functions: d/dx of the fourth node")
    call check_real(error, phi(8,q), xq/2.0, thr=1e-12, more="shape functions: d/dy of the fourth node")
    call check_real(error, phi(1,q)+phi(3,q)+phi(5,q)+phi(7,q), 0.0, thr=1e-12, &
                    more="shape functions: the d/dx of the basis functions sum to zero")
    call check_real(error, phi(2,q)+phi(4,q)+phi(6,q)+phi(8,q), 0.0, thr=1e-12, &
                    more="shape functions: the d/dy of the basis functions sum to zero")
  enddo
end subroutine test_numerics

!> A floating shelf of thickness h = 300 + 20 n m in the n-th cell has its top surface at (1 - rho_i/rho_w) h, so
!! that the slope in x of the surface at a cell with ice on both sides is (1 - rho_i/rho_w) 20 / (2 dx) per 2 cells
!! and the driving stress at a node is the sum of the cell contributions -rho_i g h dS/dx A/4 of the four cells, which
!! is -rho_i g (1 - rho_i/rho_w) (20 m / dx) (h_W + h_E)/2 A with A the area of the cell and h_W and h_E the thicknesses
!! of the cells to the west and east of the node.  There is no driving stress in y, and none for a shelf of uniform
!! thickness that fills the domain.  The shelf fills the domain, and the stress is checked at the nodes away from the
!! edges of the domain.
subroutine test_driving_stress(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dyn_setup) :: D ! The shelf state and dynamics
  type(ocean_grid_type), pointer :: G => NULL() ! The grid
  real, allocatable :: taudx(:,:), taudy(:,:) ! The driving stresses at the nodes [R L3 Z T-2 ~> kg m s-2]
  real :: expect ! The expected driving stress [kg m s-2]
  integer :: I, J, pass, n_ice

  do pass=1,2
    call setup_dyn(fx, "idyn_driving", [character(len=60) :: 'DEBUG_IS = False'], D)
    G => fx%G
    n_ice = 20
    call fill_slab(fx, D, n_ice, 300.0, merge(20.0, 0.0, pass == 1))
    D%dCS%ground_frac(:,:) = 0.0
    call finish_dyn(fx, D)
    allocate(taudx(G%IsdB:G%IedB,G%JsdB:G%JedB), source=0.0)
    allocate(taudy(G%IsdB:G%IedB,G%JsdB:G%JedB), source=0.0)
    call calc_shelf_driving_stress(D%dCS, D%ISS, G, fx%US, taudx, taudy, D%dCS%OD_av)
    do J=G%jsc,G%jec-1 ; do I=G%isc+1,G%iec-2
      expect = -rho_ice*g_earth*(1.0 - rho_ice/(D%dCS%density_ocean_avg*fx%US%R_to_kg_m3)) * (20.0/dx) * &
               (300.0 + 20.0*(real(I - G%isc) + 0.5)) * G%areaT(I,J)*fx%US%L_to_m**2
      if (pass == 2) expect = 0.0
      call check_real(error, taudx(I,J)*fx%US%RLZ_T2_to_Pa*fx%US%L_to_m**2, expect, thr=1e-9*max(abs(expect), 1.0), &
                      more="driving stress: x-stress from the surface slope of a floating shelf")
      call check_real(error, taudy(I,J), 0.0, more="driving stress: no y-stress without a slope in y")
    enddo ; enddo
    call check_real(error, D%dCS%sx_shelf(G%isc+3,G%jsc)*fx%US%Z_to_m/fx%US%L_to_m, &
                    merge((1.0 - rho_ice/(D%dCS%density_ocean_avg* &
                    fx%US%R_to_kg_m3))*20.0/dx, 0.0, pass == 1), thr=1e-12, rel=.true., &
                    more="driving stress: the surface slope in x that is saved")
    deallocate(taudx, taudy)
    call end_dyn(fx, D)
  enddo
end subroutine test_driving_stress

!> A shelf of uniform thickness H that is held at x = 0 and free at its front has a strain rate that is uniform, and
!! the velocity is linear in x.  The depth-integrated stress balance 2 H nu_i 2 du/dx = 1/2 rho_i g (1 - rho_i/rho_w)
!! H^2
!! for the vertically integrated viscosity nu_i with the Glen flow law gives the strain rate du/dx =
!! A (rho_i g (1 - rho_i/rho_w) H / 4)^n for the flow law exponent n of 3 and the rate factor A.  The side boundaries
!! are
!! free slip walls, so there is no flow in y and the solution does not depend on y.  The shelf is 6 cells long, so
!! that the velocity at the front is 6 dx times the strain rate.  The masks are also checked: the Dirichlet nodes
!! have the mask 3 and the ice nodes 1.  Every one of the linear solvers (conjugate gradient, conjugate residual and
!! minimum residual) and the nonlinear iterations (Picard, and Newton with the adaptive tolerance of the linear solver
!! and the choices of the measure of the nonlinear error) must give the same solution.
subroutine test_weertman(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dyn_setup) :: D ! The shelf state and dynamics
  type(ocean_grid_type), pointer :: G => NULL() ! The grid
  type(time_type) :: Time ! The model time [s]
  character(len=60) :: variant(5) ! Parameters for the variant of the solver
  real :: strain ! The expected strain rate [s-1]
  real :: h ! The ice thickness [m]
  real :: umax ! The largest speed [m s-1]
  integer :: I, J, iters, pass

  do pass=1,13
    variant(:) = ' '
    select case (pass)
      case (2) ; variant(1) = 'ICE_SHELF_INNER_SOLVER = "CR"'
      case (3) ; variant(1) = 'ICE_SHELF_INNER_SOLVER = "MINRES"'
      case (4) ; variant(1:3) = [character(len=60) :: 'NEWTON_AFTER_TOLERANCE = 1.0e-2', 'NEWTON_ADAPT_CG_TOL = True', &
                                 'NEWTON_DIVERGENCE_RESCUE = True']
      case (5) ; variant(1:3) = [character(len=60) :: 'NUMBER_OF_ICE_VISCOSITY_QUADRATURE_POINTS = 1', &
                                 'CG_HALO_SHRINK = False', 'NONLIN_SOLVE_ERR_MODE = 1']
      case (6) ; variant(1:2) = [character(len=60) :: 'NONLIN_SOLVE_ERR_MODE = 2', 'ICE_SHELF_INNER_SOLVER = "CR"']
      case (7) ; variant(1:3) = [character(len=60) :: 'NONLIN_SOLVE_ERR_MODE = 4', 'SSA_ADD_REL_RESID = True', &
                                 'ICE_SHELF_INNER_SOLVER = "MINRES"']
      case (8) ; variant(1:4) = [character(len=60) :: 'NEWTON_AFTER_TOLERANCE = 1.0e-2', &
                                 'NEWTON_DIVERGENCE_RESCUE = True', 'NEWTON_DIVERGENCE_FACTOR = 1.0e-9', &
                                 'NEWTON_DIVERGENCE_MAX_RESCUES = 1']
      case (9) ; variant(1:3) = [character(len=60) :: 'NEWTON_AFTER_TOLERANCE = 1.0e-2', 'NEWTON_ADAPT_CG_TOL = True', &
                                 'NEWTON_EW_SAFETY = 1']
      case (10) ; variant(1:3) = [character(len=60) :: 'NEWTON_AFTER_TOLERANCE = 1.0e-2', &
                                 'NEWTON_ADAPT_CG_TOL = True', 'NEWTON_EW_SAFETY = 0']
      case (11) ; variant(1:2) = [character(len=60) :: 'NONLIN_SOLVE_ERR_MODE = 5', 'DEBUG = False']
      case (12) ; variant(1:4) = [character(len=60) :: 'SSA_ADD_REL_RESID = True', 'NEWTON_AFTER_TOLERANCE = 1.0e-2', &
                                 'NEWTON_ADAPT_CG_TOL = True', 'NONLIN_SOLVE_ERR_MODE = 3']
      case (13) ; variant(1:3) = [character(len=60) :: 'NONLIN_SOLVE_ERR_MODE = 3', 'SSA_ADD_REL_RESID = True', &
                                 'ICE_SHELF_INNER_SOLVER = "CR"']
    end select
    call setup_dyn(fx, "idyn_weertman", [character(len=60) :: &
                   merge('DEBUG_IS = True ', 'DEBUG_IS = False', pass == 11), variant], D)
    G => fx%G
    h = 300.0
    call fill_slab(fx, D, 6, h, 0.0)
    D%dCS%AGlen_visc(:,:) = 1.0e-24
    D%dCS%u_face_mask_bdry(G%isc-1,:) = 5.0
    D%dCS%v_face_mask_bdry(:,G%jsc-1) = 5.0
    D%dCS%v_face_mask_bdry(:,G%jec) = 5.0
    call finish_dyn(fx, D)
    if (pass == 1) then
      call check_real(error, D%dCS%umask(G%isc-1,G%jsc), 3.0, more="masks: u is fixed on the west wall")
      call check_real(error, D%dCS%umask(G%isc+2,G%jsc+1), 1.0, more="masks: u is free in the ice")
      call check_real(error, D%dCS%umask(G%isc+6,G%jsc+1), 0.0, more="masks: no u beyond the front")
      call check_real(error, D%dCS%vmask(G%isc+2,G%jsc-1), 3.0, more="masks: v is fixed on the south wall")
      call check_real(error, D%dCS%vmask(G%isc+2,G%jsc), 1.0, more="masks: v is free in the ice")
      call check_real(error, D%dCS%u_face_mask(G%isc+5,G%jsc), 2.0, more="masks: the front is a stress boundary")
      call check_real(error, D%dCS%v_face_mask(G%isc+2,G%jsc-1), 2.0, &
                      more="masks: the south wall is also a stress boundary, because there is no ice beyond it")
      call check_real(error, D%dCS%u_face_mask(G%isc+2,G%jsc), 0.0, more="masks: no code for the u-face of the ice")
    endif

    D%dCS%advect_shelf = .false.
    Time = set_time(0)
    call update_ice_shelf(D%dCS, D%ISS, G, fx%US, 3600.0*fx%US%s_to_T, Time, .false., must_update_vel=.true.)
    strain = D%dCS%AGlen_visc(G%isc,G%jsc) * (rho_ice*g_earth*(1.0 - rho_ice/(D%dCS%density_ocean_avg* &
             fx%US%R_to_kg_m3))*h/4.0)**D%dCS%n_glen
    call check_real(error, strain, 1.0e-24*(8820.0*(1.0 - 900.0/1035.0)*75.0)**3, thr=1e-9, rel=.true., &
                    more="Weertman: the analytic strain rate")
    umax = 0.0
    do J=G%jscB,G%jecB ; do I=G%isc-1,G%isc+5
      call check_real(error, D%dCS%u_shelf(I,J)*fx%US%L_T_to_m_s, strain*dx*real(I - (G%isc-1)), &
                      thr=2e-3*strain*dx*6.0, more="Weertman: the velocity increases linearly from the wall")
      umax = max(umax, abs(D%dCS%v_shelf(I,J))*fx%US%L_T_to_m_s)
      call check_real(error, D%dCS%u_shelf(I,J), D%dCS%u_shelf(I,G%jsc), thr=1e-6*abs(D%dCS%u_shelf(I,G%jsc)), &
                      more="Weertman: the solution does not depend on y")
    enddo ; enddo
    call check_real(error, umax, 0.0, thr=1e-3*strain*dx*6.0, more="Weertman: there is no flow in y")
    call check_real(error, D%dCS%u_shelf(G%isc+6,G%jsc), 0.0, more="Weertman: no velocity beyond the front")
    if (pass == 1) then
      ! Solving again from the converged solution changes nothing
      call ice_shelf_solve_outer(D%dCS, D%ISS, G, fx%US, D%dCS%u_shelf, D%dCS%v_shelf, D%dCS%taudx_shelf, &
                                 D%dCS%taudy_shelf, iters, Time)
      call check(error, iters >= 1, more="Weertman: the solver reports its iterations")
      call check_real(error, D%dCS%u_shelf(G%isc+5,G%jsc+1)*fx%US%L_T_to_m_s, strain*dx*6.0, thr=2e-3*strain*dx*6.0, &
                      more="Weertman: the converged solution is kept when solving again")
    endif
    call end_dyn(fx, D)
  enddo
end subroutine test_weertman

!> Ice that is grounded feels the friction of the bed, which slows it.  The shelf of the Weertman test, resting on a
!! bed 200 m below sea level, which is above the 261 m of the draft that the ice would have if it floated, has a
!! front that is only partly supported by the ocean, and has a front speed that is smaller for a larger friction
!! coefficient (1e4 Pa s m-1 and 1e7 Pa s m-1), and larger with the Coulomb friction law at the large coefficient
!! than with the power law, because the Coulomb law limits the traction.  The speed increases away from the wall, and
!! does not depend on y.  The variant with the subgrid interpolation of the position of the grounding line is for
!! a bed that slopes from deep water in the west to above floatation in the east, and only has to give finite
!! speeds that do not depend on y.
subroutine test_grounded(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dyn_setup) :: D ! The shelf state and dynamics
  type(ocean_grid_type), pointer :: G => NULL() ! The grid
  type(time_type) :: Time ! The model time [s]
  character(len=60) :: variant(3) ! Parameters for the variant of the solver
  real :: ufront(6) ! The speed at the front for each variant [m s-1]
  real :: cfric(6) ! The friction coefficient for each variant [Pa s m-1]
  integer :: I, J, pass

  cfric(:) = [1.0e4, 1.0e7, 1.0e7, 1.0e4, 1.0e7, 1.0e7]
  do pass=1,6
    variant(:) = ' '
    select case (pass)
      case (3) ; variant(1:3) = [character(len=60) :: 'USE_COULOMB_FRICTION = True', 'CF_PostPeak = 1.5', &
                                 'CF_Max = 0.5']
      case (4) ; variant(1:3) = [character(len=60) :: 'GROUNDING_LINE_INTERPOLATE = True', &
                                 'GROUNDING_LINE_INTERP_SUBGRID_N = 2', 'NEWTON_AFTER_TOLERANCE = 1.0e-2']
      case (5) ; variant(1:2) = [character(len=60) :: 'GROUNDING_LINE_INTERPOLATE = True', &
                                 'GROUNDING_LINE_INTERP_SUBGRID_N = 2']
      case (6) ; variant(1:3) = [character(len=60) :: 'GROUNDING_LINE_INTERPOLATE = True', &
                                 'GROUNDING_LINE_INTERP_SUBGRID_N = 3', 'NEWTON_AFTER_TOLERANCE = 1.0e-2']
    end select
    call setup_dyn(fx, "idyn_grounded", [character(len=60) :: 'DEBUG_IS = False', variant], D)
    G => fx%G
    ! The thickness of the last two variants increases from 100 m to 400 m, so that the nodes of the cells in the
    ! middle are on both sides of the floatation thickness of 230 m on the bed at 200 m, which has the grounding line
    ! in the cells.
    if (pass >= 5) then
      call fill_slab(fx, D, 6, 100.0, 60.0)
    else
      call fill_slab(fx, D, 6, 300.0, 0.0)
    endif
    D%dCS%AGlen_visc(:,:) = 1.0e-24
    D%dCS%C_basal_friction(:,:) = cfric(pass) * fx%US%Pa_to_RLZ_T2
    D%dCS%u_face_mask_bdry(G%isc-1,:) = 5.0
    D%dCS%v_face_mask_bdry(:,G%jsc-1) = 5.0
    D%dCS%v_face_mask_bdry(:,G%jec) = 5.0
    D%dCS%bed_elev(:,:) = 200.0 * fx%US%m_to_Z
    if (pass == 4) then
      do I=G%isd,G%ied ; D%dCS%bed_elev(I,:) = (400.0 - 100.0*real(I - G%isc)) * fx%US%m_to_Z ; enddo
    endif
    call finish_dyn(fx, D)
    D%dCS%advect_shelf = .false.
    Time = set_time(0)
    call update_ice_shelf(D%dCS, D%ISS, G, fx%US, 3600.0*fx%US%s_to_T, Time, .false., must_update_vel=.true.)
    ufront(pass) = D%dCS%u_shelf(G%isc+5,G%jsc+1)*fx%US%L_T_to_m_s
    call check(error, abs(ufront(pass)) < 1.0, more="grounded: the speed is finite and not enormous")
    if (pass /= 4) call check(error, ufront(pass) > 0.0, more="grounded: the front moves east")
    do J=G%jscB,G%jecB ; do I=G%isc-1,G%isc+5
      if ((I < G%isc+5) .and. (pass <= 3)) &
        call check(error, D%dCS%u_shelf(I+1,J) >= D%dCS%u_shelf(I,J), &
                   more="grounded: the speed increases away from the wall")
      call check_real(error, D%dCS%u_shelf(I,J), D%dCS%u_shelf(I,G%jsc), thr=1e-6*abs(D%dCS%u_shelf(I,G%jsc)), &
                      more="grounded: the solution does not depend on y")
    enddo ; enddo
    call end_dyn(fx, D)
  enddo
  call check(error, ufront(2) < ufront(1), more="grounded: more friction on the bed slows the ice")
  call check(error, ufront(3) > ufront(2), more="grounded: the Coulomb law limits the traction")
end subroutine test_grounded

!> A shelf that fills the domain, with walls around it on which both velocities are zero, has no driving stress and
!! no flow, even if it starts with a flow in the interior.  The interior velocity of 1e-5 m s-1 is removed by the
!! solution, because zero is the only solution of the shallow shelf equations with no driving stress and fixed
!! walls.
subroutine test_rest(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dyn_setup) :: D ! The shelf state and dynamics
  type(ocean_grid_type), pointer :: G => NULL() ! The grid
  type(time_type) :: Time ! The model time [s]
  integer :: I, J

  call setup_dyn(fx, "idyn_rest", [character(len=60) :: 'DEBUG_IS = False'], D)
  G => fx%G
  call fill_slab(fx, D, 20, 300.0, 0.0)
  D%dCS%u_face_mask_bdry(G%isc-1,:) = 3.0
  D%dCS%u_face_mask_bdry(G%iec,:) = 3.0
  D%dCS%v_face_mask_bdry(:,G%jsc-1) = 3.0
  D%dCS%v_face_mask_bdry(:,G%jec) = 3.0
  D%dCS%u_shelf(:,:) = 0.0
  D%dCS%v_shelf(:,:) = 0.0
  D%dCS%u_shelf(G%isc:G%iec-1,G%jsc:G%jec-1) = 1.0e-5 * fx%US%m_s_to_L_T
  D%dCS%v_shelf(G%isc:G%iec-1,G%jsc:G%jec-1) = -1.0e-5 * fx%US%m_s_to_L_T
  call finish_dyn(fx, D)
  D%dCS%advect_shelf = .false.
  Time = set_time(0)
  call update_ice_shelf(D%dCS, D%ISS, G, fx%US, 3600.0*fx%US%s_to_T, Time, .false., must_update_vel=.true.)
  do J=G%jscB,G%jecB ; do I=G%iscB,G%iecB
    call check_real(error, D%dCS%u_shelf(I,J)*fx%US%L_T_to_m_s, 0.0, thr=1e-8, &
                    more="rest: the zonal velocity in the walled shelf is removed")
    call check_real(error, D%dCS%v_shelf(I,J)*fx%US%L_T_to_m_s, 0.0, thr=1e-8, &
                    more="rest: the meridional velocity in the walled shelf is removed")
  enddo ; enddo
  call end_dyn(fx, D)
end subroutine test_rest

!> The vertically integrated viscosity of a shelf of 300 m thickness with the uniform strain rate e = 1e-10 s-1
!! in x is H A^(-1/n) e^((1-n)/n) / 2 for the flow law exponent n of 3 (the ice viscosity computed from the model, with
!! 1 or 4 quadrature points), where the effective strain rate squared is e^2 plus the square of the minimum strain
!! rate, times the cell area.  With a constant viscosity it is 1e15 Pa s m times the thickness and the area, and with
!! observed viscosities it is the viscosity of the cell times its thickness and area.  Interpolating the thickness to
!! the nodes gives the mean of the 4 cells around a node.
subroutine test_viscosity(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dyn_setup) :: D ! The shelf state and dynamics
  type(ocean_grid_type), pointer :: G => NULL() ! The grid
  real :: e ! The strain rate [s-1]
  real :: eps2 ! The effective strain rate squared [s-2]
  real :: expect ! The expected viscosity [Pa s m]
  real, allocatable :: Hn(:,:) ! The thickness at the nodes [Z ~> m]
  integer :: i, j, k, pass, nq

  e = 1.0e-10
  do pass=1,4
    select case (pass)
      case (1) ; call setup_dyn(fx, "idyn_visc1", [character(len=60) :: 'DEBUG_IS = False', &
                                 'NUMBER_OF_ICE_VISCOSITY_QUADRATURE_POINTS = 1'], D)
      case (2) ; call setup_dyn(fx, "idyn_visc2", [character(len=60) :: 'DEBUG_IS = False', &
                                 'NUMBER_OF_ICE_VISCOSITY_QUADRATURE_POINTS = 4'], D)
      case (3) ; call setup_dyn(fx, "idyn_visc3", [character(len=60) :: 'ICE_VISCOSITY_COMPUTE = "CONSTANT"', &
                                 'NUMBER_OF_ICE_VISCOSITY_QUADRATURE_POINTS = 1'], D)
      case default ; call setup_dyn(fx, "idyn_visc4", [character(len=60) :: 'ICE_VISCOSITY_COMPUTE = "OBS"', &
                                 'NUMBER_OF_ICE_VISCOSITY_QUADRATURE_POINTS = 1'], D)
    end select
    G => fx%G
    call fill_slab(fx, D, 6, 300.0, 10.0)
    D%dCS%AGlen_visc(:,:) = 1.0e-24
    call finish_dyn(fx, D)
    if (pass == 4) D%dCS%AGlen_visc(:,:) = 3.0e14 * fx%US%kg_m3_to_R * fx%US%m_to_L * fx%US%m_s_to_L_T
    do j=G%jscB-1,G%jecB+1 ; do i=G%iscB-1,G%iecB+1
      D%dCS%u_shelf(i,j) = e * dx * real(i - G%isc) * fx%US%m_s_to_L_T
    enddo ; enddo
    D%dCS%v_shelf(:,:) = 0.0
    call calc_shelf_visc(D%dCS, D%ISS, G, fx%US, D%dCS%u_shelf, D%dCS%v_shelf)
    nq = size(D%dCS%ice_visc, 3)
    do j=G%jsc,G%jec ; do i=G%isc,G%isc+5 ; do k=1,nq
      eps2 = e**2 + (D%dCS%eps_glen_min*fx%US%s_to_T)**2
      select case (pass)
        case (1,2) ; expect = 0.5 * (1.0e-24)**(-1.0/3.0) * eps2**((1.0/3.0 - 1.0)/2.0)
        case (3) ; expect = 1.0e15
        case default ; expect = 3.0e14
      end select
      call check_real(error, D%dCS%ice_visc(i,j,k) / (G%areaT(i,j)*D%ISS%h_shelf(i,j)) * &
                      fx%US%RL2_T2_to_Pa*fx%US%T_to_s, expect, thr=1e-9, rel=.true., &
                      more="viscosity: depth-integrated viscosity per unit thickness and area")
    enddo ; enddo ; enddo
    call check_real(error, D%dCS%ice_visc(G%isc+7,G%jsc,1), 0.0, more="viscosity: none where there is no ice")
    if (pass == 1) then
      allocate(Hn(G%IsdB:G%IedB,G%JsdB:G%JedB), source=0.0)
      call interpolate_H_to_B(G, D%ISS%h_shelf, D%ISS%hmask, Hn, 1.0*fx%US%m_to_Z)
      ! The node at I is between cells I and I+1, whose thicknesses are 300 + 10 (i - isc), so that the node isc+1 has
      ! 315 m, and the node at the front has only the cell to its west, 350 m.
      call check_real(error, Hn(G%isc+1,G%jsc)*fx%US%Z_to_m, 300.0 + 10.0*1.5, thr=1e-9, rel=.true., &
                      more="H to nodes: mean of the cells around an interior node")
      call check_real(error, Hn(G%isc+5,G%jsc)*fx%US%Z_to_m, 300.0 + 10.0*5.0, thr=1e-9, rel=.true., &
                      more="H to nodes: only the cell with ice counts at the front")
      call check_real(error, Hn(G%isc+7,G%jsc), 0.0, more="H to nodes: zero away from the ice")
      deallocate(Hn)
    endif
    call end_dyn(fx, D)
  enddo
end subroutine test_viscosity

!> The grounding fraction is 0 where the ice floats, which is where the bed is at least rho_i/rho_w H below the surface,
!! so for a bed 1000 m deep and 300 m of ice, with a draft of 260.87 m, and the water column under the ice
!! is the bed minus the draft, 739.13 m.  With a bed at 100 m the ice is grounded, the fraction is 1 and the column is
!! zero.  The basal traction for the exponent 2 is the friction coefficient C times the speed, the magnitude of the
!! mean velocity of the cell (2 m s-1, with a tiny correction for the minimum strain rate), times the grounded fraction.
!! With the Coulomb friction (maximum friction coefficient of 0.5, post peak exponent of 1.5) the traction is divided by
!! (1 + f u^1.5)^2 for the Coulomb factor f.  Masking a variable by the grounded fraction zeros it in the floating
!! cell.  The coupled grounding is found from the mean ocean column: with the mean of 2 steps of ocean mass, one over
!! and one under the threshold, half of the time is grounded, and the mean column depth is the mean of the 2 columns.
subroutine test_basal(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dyn_setup) :: D ! The shelf state and dynamics
  type(ocean_grid_type), pointer :: G => NULL() ! The grid
  real, allocatable :: tr(:,:), v(:,:), w(:,:) ! The basal traction, a variable and its masked value
  real :: expect, fB, speed ! The expected traction, the Coulomb factor and the speed [m s-1]
  real :: omass ! The mass per unit area of the ocean [R Z ~> kg m-2]
  integer :: pass, i, j

  do pass=1,2
    if (pass == 1) then
      call setup_dyn(fx, "idyn_basal1", [character(len=60) :: 'DEBUG_IS = False'], D, basal_exp=2.0)
    else
      call setup_dyn(fx, "idyn_basal2", [character(len=60) :: 'USE_COULOMB_FRICTION = True', &
                     'CF_PostPeak = 1.5', 'CF_Max = 0.5'], D, basal_exp=2.0)
    endif
    G => fx%G
    call fill_slab(fx, D, 6, 300.0, 0.0)
    D%dCS%bed_elev(:,:) = 1000.0 * fx%US%m_to_Z
    D%dCS%bed_elev(G%isc+3:,:) = 100.0 * fx%US%m_to_Z
    call finish_dyn(fx, D)
    call update_OD_ffrac_uncoupled(D%dCS, G, D%ISS%h_shelf)
    call check_real(error, D%dCS%ground_frac(G%isc,G%jsc), 0.0, more="grounding: ice over deep water floats")
    call check_real(error, D%dCS%ground_frac(G%isc+4,G%jsc), 1.0, more="grounding: ice over a shallow bed is grounded")
    call check_real(error, D%dCS%OD_av(G%isc,G%jsc)*fx%US%Z_to_m, 1000.0 - 300.0*rho_ice/(D%dCS%density_ocean_avg* &
                    fx%US%R_to_kg_m3), thr=1e-9, rel=.true., more="grounding: the water column under floating ice")
    call check_real(error, D%dCS%OD_av(G%isc+4,G%jsc), 0.0, more="grounding: no water column under grounded ice")
    D%dCS%u_shelf(:,:) = 2.0 * fx%US%m_s_to_L_T
    D%dCS%v_shelf(:,:) = 0.0
    call calc_shelf_basal_prefactors(D%dCS, D%ISS, G, fx%US)
    call check_real(error, D%dCS%coef_prefactor(G%isc,G%jsc), &
                    G%areaT(G%isc,G%jsc)*D%dCS%C_basal_friction(G%isc,G%jsc)* &
                    fx%US%L_T_to_m_s, thr=1e-12, rel=.true., more="basal: the prefactor is the area times the friction")
    allocate(tr(G%isd:G%ied,G%jsd:G%jed), source=0.0)
    call calc_shelf_taub(D%dCS, D%ISS, G, tr)
    speed = 2.0
    do j=G%jsc,G%jec
      expect = D%dCS%C_basal_friction(G%isc+4,j)*fx%US%L_T_to_m_s * speed
      if (pass == 2) then
        fB = D%dCS%alpha_coulomb * (D%dCS%C_basal_friction(G%isc+4,j) / (D%dCS%CF_Max * max(fx%US%L_to_Z * &
             (D%dCS%density_ice*D%dCS%g_Earth) * (300.0*fx%US%m_to_Z - max(D%dCS%rhow_rhoi*100.0*fx%US%m_to_Z, 0.0)), &
             D%dCS%CF_MinN)))**D%dCS%coulomb_pp_n
        expect = expect / (1.0 + fB*speed**D%dCS%CF_PostPeak)**2
      endif
      call check_real(error, tr(G%isc+4,j), expect, thr=1e-9*abs(expect), &
                      more="basal: traction of grounded ice for the friction law")
      call check_real(error, tr(G%isc,j), 0.0, more="basal: no traction for floating ice")
      call check_real(error, tr(G%isc+7,j), 0.0, more="basal: no traction without ice")
    enddo
    if (pass == 2) then
      call check(error, D%dCS%fB_elem(G%isc+4,G%jsc) > 0.0, more="basal: the Coulomb factor is positive")
      ! Coulomb friction limits the traction to the maximum friction coefficient times the effective pressure, which
      ! is the weight of the ice less the buoyancy of the water column that it displaces, here for 300 m of ice
      ! over a bed 100 m deep, and it reduces the traction of the power law that applies at low stress.
      call check(error, tr(G%isc+4,G%jsc) < 0.5 * ((rho_ice * g_mks(fx, D)) * 300.0 - &
                 ((D%dCS%density_ocean_avg * fx%US%R_to_kg_m3) * g_mks(fx, D)) * 100.0), .true., &
                 more="basal: the Coulomb traction is below CF_Max times the effective pressure")
      call check(error, tr(G%isc+4,G%jsc) < 0.99 * (D%dCS%C_basal_friction(G%isc+4,G%jsc)*fx%US%L_T_to_m_s*speed), &
                 .true., more="basal: Coulomb friction reduces the traction of the power law")
      call check_real(error, D%dCS%fB_elem(G%isc+7,G%jsc), 0.0, more="basal: no Coulomb factor without ice")
    else
      call check_real(error, D%dCS%fB_elem(G%isc+4,G%jsc), 0.0, &
        more="basal: no Coulomb factor without Coulomb friction")
    endif
    allocate(v(G%isd:G%ied,G%jsd:G%jed), w(G%isd:G%ied,G%jsd:G%jed), source=3.0)
    call masked_var_grounded(G, D%dCS, v, w)
    call check_real(error, w(G%isc,G%jsc), 0.0, more="grounded mask: a floating cell is masked out")
    call check_real(error, w(G%isc+4,G%jsc), 3.0, more="grounded mask: a grounded cell is kept")
    if (pass == 1) then
      D%dCS%OD_rt(:,:) = 0.0 ; D%dCS%ground_frac_rt(:,:) = 0.0 ; D%dCS%OD_rt_counter = 0
      omass = 2.0*D%dCS%thresh_float_col_depth*D%dCS%density_ocean_avg + 50.0*fx%US%kg_m3_to_R*fx%US%m_to_Z
      call update_OD_ffrac(D%dCS, G, fx%US, spread(spread(omass, 1, G%ied-G%isd+1), 2, G%jed-G%jsd+1), .false.)
      call update_OD_ffrac(D%dCS, G, fx%US, spread(spread(0.0, 1, G%ied-G%isd+1), 2, G%jed-G%jsd+1), .true.)
      call check_real(error, D%dCS%ground_frac(G%isc,G%jsc), 0.5, thr=1e-12, &
                      more="coupled grounding: grounded for half of the steps")
      call check_real(error, D%dCS%OD_av(G%isc,G%jsc), 0.5*omass/D%dCS%density_ocean_avg, thr=1e-12*omass, &
                      more="coupled grounding: the mean water column")
    endif
    deallocate(tr, v, w)
    call end_dyn(fx, D)
  enddo
end subroutine test_basal

!> A slab of 4 columns of 300 m of ice that moves east at 1e-3 m s-1 for 1e4 s advances 10 m, which is 1e-4 of the
!! 100 km cell: ice flows from the third into the fourth cell, and the fourth into the fifth, where the front makes a
!! partly covered cell with the thickness of the slab and a fraction 1e-4 of the area.  The first cell loses the same
!! fraction of its thickness because ice flows out of it and none flows in from the west where there is no ice, so
!! that its thickness is 300 (1 - 1e-4) = 299.97 m and the others are unchanged.  The total volume of the ice is
!! unchanged, which includes the volume of the partial cell, and the mass is the density times the thickness.
subroutine test_advect(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dyn_setup) :: D ! The shelf state and dynamics
  type(ocean_grid_type), pointer :: G => NULL() ! The grid
  type(time_type) :: Time ! The model time [s]
  real :: vol0, vol1 ! The volume of ice [m3]
  integer :: i, j, pass

  do pass=1,4
    call setup_dyn(fx, "idyn_advect", [character(len=60) :: 'DEBUG_IS = False'], D)
    G => fx%G
    call fill_slab(fx, D, 4, 300.0, 0.0)
    call finish_dyn(fx, D)
    D%dCS%moving_shelf_front = .true.
    D%dCS%first_direction_IS = merge(0, 1, (pass == 1) .or. (pass == 3))
    D%dCS%u_shelf(:,:) = 1.0e-3 * fx%US%m_s_to_L_T
    D%dCS%v_shelf(:,:) = 0.0
    if (pass >= 3) then
      ! A flow to the north (the third variant) and one to the west and south (the fourth variant)
      D%dCS%u_shelf(:,:) = merge(0.0, -1.0e-3, pass == 3) * fx%US%m_s_to_L_T
      D%dCS%v_shelf(:,:) = merge(1.0e-3, -1.0e-3, pass == 3) * fx%US%m_s_to_L_T
    endif
    vol0 = 0.0
    do j=G%jsc,G%jec ; do i=G%isc,G%iec
      vol0 = vol0 + D%ISS%h_shelf(i,j)*D%ISS%area_shelf_h(i,j) * fx%US%Z_to_m*fx%US%L_to_m**2
    enddo ; enddo
    Time = set_time(0)
    call ice_shelf_advect(D%dCS, D%ISS, G, 1.0e4*fx%US%s_to_T, Time, .false.)
    if (pass >= 3) then
      j = G%jsc + 1
      call check_real(error, D%ISS%h_shelf(G%isc+1,j)*fx%US%Z_to_m, 300.0, thr=1e-9, rel=.true., &
                      more="advection: an inner cell is unchanged for uniform flow in y or to the west")
      call check_real(error, D%ISS%mass_shelf(G%isc+1,j)*fx%US%RZ_to_kg_m2, rho_ice*300.0, thr=1e-9, rel=.true., &
                      more="advection: the mass of an inner cell for uniform flow in y or to the west")
    else
      j = G%jsc + 1
      call check_real(error, D%ISS%h_shelf(G%isc,j)*fx%US%Z_to_m, 300.0*(1.0 - 1.0e-4), thr=1e-9, rel=.true., &
                      more="advection: the first cell loses the thickness that flows out")
      call check_real(error, D%ISS%h_shelf(G%isc+1,j)*fx%US%Z_to_m, 300.0, thr=1e-9, rel=.true., &
                      more="advection: an inner cell is unchanged for uniform flow")
      call check_real(error, D%ISS%h_shelf(G%isc+3,j)*fx%US%Z_to_m, 300.0, thr=1e-9, rel=.true., &
                      more="advection: the last full cell is unchanged")
      call check_real(error, D%ISS%hmask(G%isc+4,j), 2.0, &
        more="front: the cell that the ice flows into is partly covered")
      call check_real(error, D%ISS%h_shelf(G%isc+4,j)*fx%US%Z_to_m, 300.0, thr=1e-9, rel=.true., &
                      more="front: the partial cell has the thickness of the ice that entered")
      call check_real(error, D%ISS%area_shelf_h(G%isc+4,j)*fx%US%L_to_m**2, 1.0e-4*G%areaT(G%isc,j)*fx%US%L_to_m**2, &
                      thr=1e-9, rel=.true., more="front: the partial cell is covered over 1e-4 of the area")
      call check_real(error, D%ISS%hmask(G%isc+5,j), 0.0, more="front: the cell beyond is empty")
      call check_real(error, D%ISS%mass_shelf(G%isc,j)*fx%US%RZ_to_kg_m2, rho_ice*300.0*(1.0 - 1.0e-4), &
                      thr=1e-9, rel=.true., &
                      more="advection: the mass is the density times the thickness")
      call check_real(error, D%dCS%u_face_mask(G%isc+3,j), 2.0, &
        more="front: the last full cell has a stress boundary to the east")
      call check_real(error, D%dCS%umask(G%isc+4,j), 0.0, &
        more="front: there is no flow at the node beyond the last full cell")
      vol1 = 0.0
      do j=G%jsc,G%jec ; do i=G%isc,G%iec
        vol1 = vol1 + D%ISS%h_shelf(i,j)*D%ISS%area_shelf_h(i,j) * fx%US%Z_to_m*fx%US%L_to_m**2
      enddo ; enddo
      call check_real(error, vol1, vol0, thr=1e-9*vol0, more="advection: the volume of ice is conserved")
    endif
    call end_dyn(fx, D)
  enddo
end subroutine test_advect

!> With the front not moving, the ice that flows into the open cells is converted to icebergs: calving is the mass
!! of the ice that entered, the thickness times the density times the covered fraction, per unit time, which is
!! 300 m * 900 kg m-3 * 1e-4 / 1e4 s = 2.7e-3 kg m-2 s-1 in the fifth cell, and the cell is left empty.  The heat that
!! the icebergs carry is the heat capacity of ice times the temperature of the shelf (the missing value of -20 degC
!! here) times the mass of the ice that entered.
subroutine test_calve_bergs(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dyn_setup) :: D ! The shelf state and dynamics
  type(ocean_grid_type), pointer :: G => NULL() ! The grid
  type(time_type) :: Time ! The model time [s]
  integer :: j

  call setup_dyn(fx, "idyn_bergs", [character(len=60) :: 'DEBUG_IS = False'], D)
  G => fx%G
  call fill_slab(fx, D, 4, 300.0, 0.0)
  call finish_dyn(fx, D)
  D%dCS%moving_shelf_front = .false.
  D%dCS%u_shelf(:,:) = 1.0e-3 * fx%US%m_s_to_L_T
  D%dCS%v_shelf(:,:) = 0.0
  D%dCS%t_shelf(:,:) = -20.0 * fx%US%degC_to_C
  Time = set_time(0)
  call ice_shelf_advect(D%dCS, D%ISS, G, 1.0e4*fx%US%s_to_T, Time, .true.)
  j = G%jsc + 1
  call check_real(error, D%ISS%calving(G%isc+4,j)*fx%US%RZ_T_to_kg_m2s, 2.7e-3, thr=1e-9, rel=.true., &
                  more="bergs: calving is the mass flux of the ice that entered the open cell")
  call check_real(error, D%ISS%calving_hflx(G%isc+4,j) / (D%dCS%Cp_ice * D%dCS%t_shelf(G%isc+4,j)), &
                  300.0*rho_ice*1.0e-4*fx%US%kg_m3_to_R*fx%US%m_to_Z, thr=1e-9, rel=.true., &
                  more="bergs: the heat is the heat capacity times the temperature times the mass")
  call check_real(error, D%ISS%hmask(G%isc+4,j), 0.0, more="bergs: the cell is left empty")
  call check_real(error, D%ISS%h_shelf(G%isc+4,j), 0.0, more="bergs: no thickness is left in the cell")
  call check_real(error, D%ISS%calving(G%isc,j), 0.0, more="bergs: no calving elsewhere")
  call end_dyn(fx, D)
end subroutine test_calve_bergs

!> Calving by minimum thickness removes the ice in cells that are thinner than the threshold and that have ice
!! (area above zero), and zeroes their thickness, area and mask: with a threshold of 150 m, the cells of 100 and 140 m
!! calve while the one of 150 m (not below the threshold) and the one without area do not.  Calving to a mask removes
!! the ice, inside the computational domain, where the mask is zero.
subroutine test_calving(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(ocean_grid_type), pointer :: G => NULL() ! The grid
  real, allocatable :: h(:,:), a(:,:), m(:,:), cm(:,:) ! The thickness, area, mask and calving mask
  real :: thick(4) ! The test thicknesses [m]
  integer :: n

  thick = [100.0, 140.0, 150.0, 80.0]
  call test_fixture_init(fx, "idyn_calve", [character(len=60) :: 'DEBUG_IS = False'])
  G => fx%G
  allocate(h(G%isd:G%ied,G%jsd:G%jed), a(G%isd:G%ied,G%jsd:G%jed), m(G%isd:G%ied,G%jsd:G%jed), source=0.0)
  allocate(cm(G%isd:G%ied,G%jsd:G%jed), source=1.0)
  do n=1,4
    h(G%isc+n-1,:) = thick(n) * fx%US%m_to_Z
    a(G%isc+n-1,:) = merge(1.0e10, 0.0, n < 4) * fx%US%m_to_L**2
    m(G%isc+n-1,:) = merge(1.0, 0.0, n < 4)
  enddo
  call ice_shelf_min_thickness_calve(G, h, a, m, 150.0*fx%US%m_to_Z)
  call check_real(error, h(G%isc,G%jsc), 0.0, more="thin calving: a 100 m cell calves")
  call check_real(error, a(G%isc+1,G%jsc), 0.0, more="thin calving: a 140 m cell loses its area")
  call check_real(error, m(G%isc+1,G%jsc), 0.0, more="thin calving: a 140 m cell loses its mask")
  call check_real(error, h(G%isc+2,G%jsc)*fx%US%Z_to_m, 150.0, thr=1e-12, rel=.true., &
                  more="thin calving: a cell at the threshold stays")
  call check_real(error, m(G%isc+2,G%jsc), 1.0, more="thin calving: a cell at the threshold keeps its mask")
  call check_real(error, h(G%isc+3,G%jsc)*fx%US%Z_to_m, 80.0, thr=1e-12, rel=.true., &
                  more="thin calving: a cell with no area is left alone")
  ! Calving to the mask
  h(G%isc:G%isc+2,:) = 200.0 * fx%US%m_to_Z ; a(G%isc:G%isc+2,:) = 1.0e10 * fx%US%m_to_L**2 ; m(G%isc:G%isc+2,:) = 1.0
  cm(G%isc+1,:) = 0.0
  call calve_to_mask(G, h, a, m, cm)
  call check_real(error, h(G%isc+1,G%jsc), 0.0, more="mask calving: ice calves where the mask is zero")
  call check_real(error, m(G%isc+1,G%jsc), 0.0, more="mask calving: the mask is cleared where the mask is zero")
  call check_real(error, h(G%isc,G%jsc)*fx%US%Z_to_m, 200.0, thr=1e-12, rel=.true., &
                  more="mask calving: ice remains where the mask is one")
  call test_fixture_end(fx)
end subroutine test_calving

!> The mask for calving is read from a file at the initialization, with any positive value becoming one.  A file
!! with positive values in the first five columns (including one of 7.5 that is set to 1) and zero in the others
!! lets the ice that flows into the fifth column of a shelf of four columns stay as a partly covered cell, while with
!! the mask of the first four columns only, that ice calves in the same advection, so there is no ice in the fifth
!! column.  The thickness of the ice in the other columns is not changed by the calving.
subroutine test_calve_mask_file(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dyn_setup) :: D ! The shelf state and dynamics
  type(ocean_grid_type), pointer :: G => NULL() ! The grid
  type(time_type) :: Time ! The model time [s]
  real, allocatable :: mk(:,:,:) ! The calving mask to write [nondim]
  integer :: j, pass, ncol

  do pass=1,2
    ncol = 3 + pass
    call setup_dyn(fx, "idyn_calvemask", [character(len=60) :: 'DEBUG_IS = False', 'CALVE_TO_MASK = True', &
                   'CALVING_MASK_FILE = "calve_mask.nc"', 'CALVING_MASK_VARNAME = "mask"'], D)
    G => fx%G
    allocate(mk(G%isd:G%ied,G%jsd:G%jed,1), source=0.0)
    mk(G%isc:G%isc+ncol-1,:,1) = 1.0
    if (pass == 2) mk(G%isc+1,:,1) = 7.5
    call write_T_file(fx, "calve_mask.nc", [character(len=20) :: "mask"], mk)
    call fill_slab(fx, D, 4, 300.0, 0.0)
    call finish_dyn(fx, D)
    call check_real(error, D%dCS%calve_mask(G%isc+1,G%jsc), 1.0, more="calving mask: a positive value is set to one")
    call check_real(error, D%dCS%calve_mask(G%isc+ncol,G%jsc), 0.0, more="calving mask: zero outside of the mask")
    D%dCS%moving_shelf_front = .true.
    D%dCS%first_direction_IS = 0
    D%dCS%u_shelf(:,:) = 1.0e-3 * fx%US%m_s_to_L_T
    D%dCS%v_shelf(:,:) = 0.0
    Time = set_time(0)
    call ice_shelf_advect(D%dCS, D%ISS, G, 1.0e4*fx%US%s_to_T, Time, .false.)
    j = G%jsc + 1
    call check_real(error, D%ISS%hmask(G%isc+4,j), merge(2.0, 0.0, pass == 2), &
                    more="calving mask: the new partial cell stays only where the mask is one")
    call check_real(error, D%ISS%h_shelf(G%isc+4,j)*fx%US%Z_to_m, merge(300.0, 0.0, pass == 2), thr=1e-9, rel=.true., &
                    more="calving mask: the thickness of the new cell is that of the ice that flowed in or zero")
    call check_real(error, D%ISS%area_shelf_h(G%isc+4,j)*fx%US%L_to_m**2, &
                    merge(1.0e-4*G%areaT(G%isc,j)*fx%US%L_to_m**2, 0.0, pass == 2), thr=1e-9, rel=.true., &
                    more="calving mask: the area of the new cell")
    call check_real(error, D%ISS%h_shelf(G%isc+1,j)*fx%US%Z_to_m, 300.0, thr=1e-9, rel=.true., &
                    more="calving mask: an inner cell is not changed")
    deallocate(mk)
    call end_dyn(fx, D)
  enddo
end subroutine test_calve_mask_file

!> The largest time step for the advection is the CFL factor times the time to cross a cell: for the flow of 1e-3 m s-1
!! at the nodes, 2 A / (2 dy u * 2) = dx / (2 u) = 5e7 s, with the small minimum velocity in y adding almost nothing.
!! The change in the draft of floating ice of 300 m going to 290 m is rho_i/rho_w times the change in thickness
!! (-8.7 m) while that of grounded ice is zero because the draft is the bed.  The volume above floatation of the
!! ice of 300 m thickness and the whole cell, over a bed at 100 m (above floatation by 300 - 100 rho_w/rho_i m)
!! is that excess times the area, and over a bed at sea level it is the full volume, and zero for floating ice.
subroutine test_diagnostics(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dyn_setup) :: D ! The shelf state and dynamics
  type(ocean_grid_type), pointer :: G => NULL() ! The grid
  real, allocatable :: h0(:,:), h1(:,:), dd(:,:) ! The thicknesses before and after and the change in draft
  real :: vaf, expect ! The volume above floatation [m3] and its expected value
  real :: rr ! The ratio of the densities of ice and sea water [nondim]
  integer :: n

  call setup_dyn(fx, "idyn_diag", [character(len=60) :: 'DEBUG_IS = False'], D)
  G => fx%G
  call fill_slab(fx, D, 3, 300.0, 0.0)
  D%dCS%bed_elev(:,:) = 1000.0 * fx%US%m_to_Z
  D%dCS%bed_elev(G%isc+1,:) = 100.0 * fx%US%m_to_Z
  D%dCS%bed_elev(G%isc+2,:) = 0.0
  call finish_dyn(fx, D)
  rr = rho_ice / (D%dCS%density_ocean_avg*fx%US%R_to_kg_m3)
  D%dCS%u_shelf(:,:) = 1.0e-3 * fx%US%m_s_to_L_T
  D%dCS%v_shelf(:,:) = 0.0
  call check_real(error, ice_time_step_CFL(D%dCS, D%ISS, G)*fx%US%T_to_s, D%dCS%CFL_factor*dx/(2.0*1.0e-3), &
                  thr=1e-6, rel=.true., more="CFL: the time step to cross a cell at the speed of the ice")
  allocate(h0(G%isd:G%ied,G%jsd:G%jed), h1(G%isd:G%ied,G%jsd:G%jed), dd(G%isd:G%ied,G%jsd:G%jed), source=0.0)
  do n=1,3 ; h0(G%isc+n-1,:) = 300.0*fx%US%m_to_Z ; h1(G%isc+n-1,:) = 290.0*fx%US%m_to_Z ; enddo
  call change_in_draft(D%dCS, G, h0, h1, dd)
  call check_real(error, dd(G%isc,G%jsc)*fx%US%Z_to_m, -10.0*rr, thr=1e-12, rel=.true., &
                  more="draft: floating ice changes its draft with its thickness")
  call check_real(error, dd(G%isc+1,G%jsc), 0.0, more="draft: grounded ice has the bed as its draft")
  call check_real(error, dd(G%isc+3,G%jsc), 0.0, more="draft: no change where there is no ice")
  call volume_above_floatation(D%dCS, G, D%ISS, vaf)
  expect = (max(300.0 - 100.0/rr, 0.0) + 300.0)*G%areaT(G%isc,G%jsc)*fx%US%L_to_m**2*real(G%jec - G%jsc + 1)
  call check_real(error, vaf*fx%US%Z_to_m*fx%US%L_to_m**2, expect, thr=1e-9*expect, &
                  more="volume above floatation: grounded ice above sea level counts fully, and the excess over a bed")
  call end_dyn(fx, D)
end subroutine test_diagnostics

!> The diagnostics that the driver requests are registered by the initialization of the dynamics, and are posted for
!! a solution of the 1-d shelf after the calculation of the fields that they need.  The vertically integrated ice
!! viscosity of a cell of the solution is the same as that of the diagnostic, which is the integral over the area
!! of the cell divided by its area.
subroutine test_diagnostics_post(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dyn_setup) :: D ! The shelf state and dynamics
  type(ocean_grid_type), pointer :: G => NULL() ! The grid
  type(time_type) :: Time ! The model time [s]
  real, allocatable :: visc(:,:) ! The ice viscosity of the diagnostic [R L2 T-1 ~> Pa s]
  integer :: i, j

  call setup_dyn(fx, "idyn_diags", [character(len=60) :: 'DEBUG_IS = False'], D)
  G => fx%G
  call fill_slab(fx, D, 6, 300.0, 0.0)
  D%dCS%AGlen_visc(:,:) = 1.0e-24
  D%dCS%u_face_mask_bdry(G%isc-1,:) = 5.0
  D%dCS%v_face_mask_bdry(:,G%jsc-1) = 5.0
  D%dCS%v_face_mask_bdry(:,G%jec) = 5.0
  call finish_dyn(fx, D)
  call check(error, D%dCS%id_u_shelf > 0, more="diagnostics: u_shelf is registered")
  call check(error, D%dCS%id_v_shelf > 0, more="diagnostics: v_shelf is registered")
  call check(error, D%dCS%id_shelf_speed > 0, more="diagnostics: shelf_speed is registered")
  call check(error, D%dCS%id_taudx_shelf > 0, more="diagnostics: taudx_shelf is registered")
  call check(error, D%dCS%id_taud_shelf > 0, more="diagnostics: taud_shelf is registered")
  call check(error, D%dCS%id_sx_shelf > 0, more="diagnostics: sx_shelf is registered")
  call check(error, D%dCS%id_surf_slope_mag_shelf > 0, more="diagnostics: surf_slope_mag_shelf is registered")
  call check(error, D%dCS%id_u_mask > 0, more="diagnostics: u_mask is registered")
  call check(error, D%dCS%id_ground_frac > 0, more="diagnostics: ice_ground_frac is registered")
  call check(error, D%dCS%id_visc_shelf > 0, more="diagnostics: ice_visc is registered")
  call check(error, D%dCS%id_taub > 0, more="diagnostics: taub_beta is registered")
  call check(error, D%dCS%id_duHdx > 0, more="diagnostics: duHdx is registered")
  call check(error, D%dCS%id_strainrate_xx > 0, more="diagnostics: strainrate_xx is registered")
  call check(error, D%dCS%id_devstress_xx > 0, more="diagnostics: devstress_xx is registered")
  call check(error, D%dCS%id_pstrainrate_1 > 0, more="diagnostics: pstrainrate_1 is registered")
  call check(error, D%dCS%id_pdevstress_1 > 0, more="diagnostics: pdevstress_1 is registered")
  D%dCS%advect_shelf = .false.
  Time = set_time(0)
  call update_ice_shelf(D%dCS, D%ISS, G, fx%US, 3600.0*fx%US%s_to_T, Time, .false., must_update_vel=.true.)
  call initialize_diagnostic_fields(D%dCS, D%ISS, G, fx%US, Time)
  call IS_dynamics_post_data(3600.0*fx%US%s_to_T, Time, D%dCS, D%ISS, G)
  allocate(visc(G%isd:G%ied,G%jsd:G%jed), source=0.0)
  call ice_visc_diag(D%dCS, G, visc)
  do j=G%jsc,G%jec ; do i=G%isc,G%isc+5
    call check_real(error, visc(i,j), sum(D%dCS%ice_visc(i,j,:))/real(size(D%dCS%ice_visc,3))*G%IareaT(i,j), &
                    thr=1e-9*abs(visc(i,j)), more="diagnostics: the viscosity is the mean over the quadrature points")
    call check(error, visc(i,j) > 0.0, .true., more="diagnostics: the viscosity is positive where there is ice")
  enddo ; enddo
  call check_real(error, visc(G%isc+7,G%jsc), 0.0, more="diagnostics: the viscosity is zero where there is no ice")
  call end_dyn(fx, D)
end subroutine test_diagnostics_post


!> Fill the cells i0 to i0+n_ice-1 of the middle row of the grid with ice of thickness h0 + slope*n, where n is the
!! number of cells from the first, and leave all the other cells empty.  The thickness is in m and the slope in m per
!! cell.
subroutine fill_row(fx, D, i0, n_ice, h0, slope)
  type(test_fixture_type), intent(in)    :: fx !< The model setup
  type(dyn_setup),         intent(inout) :: D  !< The shelf state and dynamics
  integer,                 intent(in)    :: i0 !< The i-index of the first cell with ice
  integer,                 intent(in)    :: n_ice !< The number of cells of ice
  real,                    intent(in)    :: h0 !< The thickness in the first cell [m]
  real,                    intent(in)    :: slope !< The increase of the thickness from cell to cell [m]
  integer :: i, j

  j = fx%G%jsc + 1
  do i=i0,i0+n_ice-1
    D%ISS%hmask(i,j) = 1.0
    D%ISS%h_shelf(i,j) = (h0 + slope*real(i - i0)) * fx%US%m_to_Z
    D%ISS%area_shelf_h(i,j) = fx%G%areaT(i,j)
    D%ISS%mass_shelf(i,j) = D%ISS%h_shelf(i,j) * (rho_ice * fx%US%kg_m3_to_R)
  enddo
end subroutine fill_row

!> The ice that flows into a cell that is partly covered with ice and that fills it is shared among the cells that it
!! can flow into: the empty neighbors and the faces that are stress boundaries.  With the interior faces masked as such
!! (so that the faces beside the partial cell are not counted), a cell that has 0.9 of its area covered and receives
!! ice of 0.3 of the volume of a full cell is completely covered, and the excess of 0.2 of the volume of a full cell
!! is divided among the 3 empty neighbors, each of which is then partly covered with 0.2/3 of its area.  The volume of
!! ice is conserved.  A cell that is empty and receives ice from two neighbors of different thicknesses is covered
!! over the fraction that the ice fills, with the thickness that is the mean of the thicknesses of the neighbors that
!! is weighted by the fluxes: (30 A 300 + 10 A 100) / 40 A = 250 m, and an area 40 A / 250 m.  A cell with no empty
!! neighbors and no stress boundary has nowhere to put the excess, so that its thickness increases to 360 m.  A cell
!! that receives just enough to be full has the thickness of the ice that flowed in.
subroutine test_front_overflow(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dyn_setup) :: D ! The shelf state and dynamics
  type(ocean_grid_type), pointer :: G => NULL() ! The grid
  real, allocatable :: uh(:,:), vh(:,:) ! The accumulated ice volume fluxes through the faces [Z L2 ~> m3]
  real :: A, m3 ! The area of a cell [m2] and the conversion of a volume from m3 to [Z L2 ~> m3]
  real :: vol0, vol1 ! The volume of ice before and after [m3]
  integer :: i, j, ic, jc, pass

  do pass=1,4
    call setup_dyn(fx, "idyn_front", [character(len=60) :: 'DEBUG_IS = False'], D)
    G => fx%G
    A = G%areaT(G%isc,G%jsc) * fx%US%L_to_m**2
    m3 = fx%US%m_to_Z * fx%US%m_to_L**2
    jc = G%jsc + 1 ; ic = G%isc + 3
    allocate(uh(G%IsdB:G%IedB,G%jsd:G%jed), source=0.0)
    allocate(vh(G%isd:G%ied,G%JsdB:G%JedB), source=0.0)
    call fill_slab(fx, D, 3, 300.0, 0.0)
    select case (pass)
      case (1)
        D%ISS%hmask(ic,jc) = 2.0 ; D%ISS%h_shelf(ic,jc) = 300.0*fx%US%m_to_Z
        D%ISS%area_shelf_h(ic,jc) = 0.9 * G%areaT(ic,jc)
      case (2)
        D%ISS%hmask(ic,jc-1) = 1.0 ; D%ISS%h_shelf(ic,jc-1) = 100.0*fx%US%m_to_Z
        D%ISS%area_shelf_h(ic,jc-1) = G%areaT(ic,jc-1)
      case (3)
        ic = G%isc + 1
        D%ISS%hmask(ic,jc) = 2.0 ; D%ISS%h_shelf(ic,jc) = 300.0*fx%US%m_to_Z
        D%ISS%area_shelf_h(ic,jc) = 0.9 * G%areaT(ic,jc)
      case (4)
        D%ISS%hmask(ic,jc) = 2.0 ; D%ISS%h_shelf(ic,jc) = 300.0*fx%US%m_to_Z
        D%ISS%area_shelf_h(ic,jc) = 0.5 * G%areaT(ic,jc)
    end select
    call finish_dyn(fx, D)
    ! The masks of the faces are set from the masks of the cells as they are before the advance of the front, with
    ! stress boundaries on the faces of the cells that are next to partly covered or empty cells.  These are cleared
    ! so that only the empty cells are candidates to receive the excess.
    D%dCS%u_face_mask(:,:) = 0.0 ; D%dCS%v_face_mask(:,:) = 0.0
    vol0 = 0.0
    do j=G%jsc,G%jec ; do i=G%isc,G%iec
      vol0 = vol0 + D%ISS%h_shelf(i,j)*D%ISS%area_shelf_h(i,j) * fx%US%Z_to_m*fx%US%L_to_m**2
    enddo ; enddo
    select case (pass)
      case (1) ; uh(ic-1,jc) = 0.3*A*300.0*m3
      case (2) ; uh(ic-1,jc) = 0.1*A*300.0*m3 ; vh(ic,jc-1) = 0.1*A*100.0*m3
      case (3) ; uh(ic-1,jc) = 0.3*A*300.0*m3
      case (4) ; uh(ic-1,jc) = 0.5*A*300.0*m3
    end select
    vol0 = vol0 + sum(uh)/m3 + sum(vh)/m3
    call shelf_advance_front(D%dCS, D%ISS, G, D%ISS%hmask, uh, vh)
    vol1 = 0.0
    do j=G%jsc,G%jec ; do i=G%isc,G%iec
      vol1 = vol1 + D%ISS%h_shelf(i,j)*D%ISS%area_shelf_h(i,j) * fx%US%Z_to_m*fx%US%L_to_m**2
    enddo ; enddo
    select case (pass)
      case (1)
        call check_real(error, D%ISS%hmask(ic,jc), 1.0, more="overflow: the cell that was partial is full")
        call check_real(error, D%ISS%area_shelf_h(ic,jc)/G%areaT(ic,jc), 1.0, thr=1e-12, &
                        more="overflow: the full cell is entirely covered")
        call check_real(error, D%ISS%h_shelf(ic,jc)*fx%US%Z_to_m, 300.0, thr=1e-12, rel=.true., &
                        more="overflow: the full cell has the thickness of the ice that flowed into it")
        call check_real(error, D%ISS%hmask(ic+1,jc), 2.0, more="overflow: the empty cell to the east is partial")
        call check_real(error, D%ISS%hmask(ic,jc+1), 2.0, more="overflow: the empty cell to the north is partial")
        call check_real(error, D%ISS%hmask(ic,jc-1), 2.0, more="overflow: the empty cell to the south is partial")
        call check_real(error, D%ISS%area_shelf_h(ic+1,jc)/G%areaT(ic,jc), 0.2/3.0, thr=1e-12, rel=.true., &
                        more="overflow: a third of the excess volume is east of the cell")
        call check_real(error, D%ISS%area_shelf_h(ic,jc+1)/G%areaT(ic,jc), 0.2/3.0, thr=1e-12, rel=.true., &
                        more="overflow: a third of the excess volume is north of the cell")
        call check_real(error, D%ISS%area_shelf_h(ic,jc-1)/G%areaT(ic,jc), 0.2/3.0, thr=1e-12, rel=.true., &
                        more="overflow: a third of the excess volume is south of the cell")
        call check_real(error, D%ISS%h_shelf(ic+1,jc)*fx%US%Z_to_m, 300.0, thr=1e-12, rel=.true., &
                        more="overflow: the partial cell has the thickness of the cell that the ice came from")
        call check_real(error, D%ISS%hmask(ic+2,jc), 0.0, more="overflow: the cell beyond is left empty")
        call check_real(error, vol1, vol0, thr=1e-9*vol0, more="overflow: the volume of ice is conserved")
      case (2)
        call check_real(error, D%ISS%hmask(ic,jc), 2.0, more="two fluxes: the empty cell becomes partial")
        call check_real(error, D%ISS%h_shelf(ic,jc)*fx%US%Z_to_m, 250.0, thr=1e-12, rel=.true., &
                        more="two fluxes: the thickness is the mean of the neighbors weighted by the fluxes")
        call check_real(error, D%ISS%area_shelf_h(ic,jc)/G%areaT(ic,jc), 0.16, thr=1e-12, rel=.true., &
                        more="two fluxes: the covered fraction is the volume that flowed in over the thickness")
        call check_real(error, vol1, vol0, thr=1e-9*vol0, more="two fluxes: the volume of ice is conserved")
      case (3)
        call check_real(error, D%ISS%hmask(ic,jc), 1.0, more="nowhere to go: the cell is full")
        call check_real(error, D%ISS%h_shelf(ic,jc)*fx%US%Z_to_m, 360.0, thr=1e-12, rel=.true., &
                        more="nowhere to go: the excess volume thickens the cell")
        call check_real(error, vol1, vol0, thr=1e-9*vol0, more="nowhere to go: the volume of ice is conserved")
      case (4)
        call check_real(error, D%ISS%h_shelf(ic,jc)*fx%US%Z_to_m, 300.0, thr=1e-12, rel=.true., &
                        more="exact fill: the thickness is that of the ice that flowed in")
        call check_real(error, D%ISS%area_shelf_h(ic,jc)/G%areaT(ic,jc), 1.0, thr=1e-9, &
                        more="exact fill: the cell is entirely covered")
        call check_real(error, vol1, vol0, thr=1e-9*vol0, more="exact fill: the volume of ice is conserved")
    end select
    deallocate(uh, vh)
    call end_dyn(fx, D)
  enddo
end subroutine test_front_overflow

!> The driving stress of a floating shelf of 5 cells in the middle row, with a thickness of 300 + 20 n m in the
!! n-th cell
!! (n = 0, ..., 4), which has an empty row on each side and empty cells to the west and east.  The top surface of
!! the ice is (1 - rho_i/rho_w) h, so that its slope in x is s = (1 - rho_i/rho_w) 20 m / dx at every cell, with the
!! centered difference in the interior and one-sided differences at the ends (once the bug in the one-sided
!! differences is fixed), and 0 in y.  The driving stress at a corner is the sum of the stresses -rho_i g h s A/4 of the
!! cells that share the corner, plus the stress of the pressure of the ice, rho_i g (1 - rho_i/rho_w) h^2 / 2 times
!! half the width of the face, for each face that is next to empty cells: the west face, the east face and (in y) the
!! north and south faces of each cell.  This holds for the ground fraction of 0.  With the bug that is left in by
!! default, the one-sided differences at the ends use the width of two cells, so that the slope there is s/2, and
!! with a limit on the surface slope of s/2 the slope is limited to that, in every cell.  If the grounding line is
!! coupled, the surface is the sum of the thickness and the ocean depth minus the depth of the bed, so that for an
!! ocean depth equal to the depth of the bed the slope is that of the thickness, 20 m / dx.  For grounded ice the
!! pressure at the faces is that of the ice minus that of the sea water above the bed, if the bed is at 1000 m depth:
!! rho_i g h^2 / 2 - rho_w g (1000 m)^2 / 2.
subroutine test_driving_stress_more(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dyn_setup) :: D ! The shelf state and dynamics
  type(ocean_grid_type), pointer :: G => NULL() ! The grid
  real, allocatable :: taudx(:,:), taudy(:,:) ! The driving stresses at the nodes [R L3 Z T-2 ~> kg m s-2]
  real, allocatable :: OD(:,:) ! The ocean depth [Z ~> m]
  real :: sx(0:4) ! The expected surface slope in x of each cell [nondim]
  real :: Neu(0:4) ! The expected stress of the pressure of the ice at the faces of each cell [kg s-2]
  real :: h(0:4) ! The thickness of each cell [m]
  real :: r ! The ratio of the densities of ice and sea water [nondim]
  real :: expect_x, expect_y, area ! Expected stresses [kg m s-2] and the area of a cell [m2]
  real :: rho_w ! The density of the sea water [kg m-3]
  integer :: I, J, n, pass, ic, jc

  do pass=1,5
    select case (pass)
      case (2)
        call setup_dyn(fx, "idyn_drivemore", [character(len=60) :: 'DEBUG_IS = False', &
                       'ICE_SHELF_TOP_SLOPE_BUG = False', 'MAX_SURFACE_SLOPE = 1.3e-5'], D)
      case (3)
        call setup_dyn(fx, "idyn_drivemore", [character(len=60) :: 'DEBUG_IS = False', &
                       'ICE_SHELF_TOP_SLOPE_BUG = True'], D)
      case default
        call setup_dyn(fx, "idyn_drivemore", [character(len=60) :: 'DEBUG_IS = False', &
                       'ICE_SHELF_TOP_SLOPE_BUG = False'], D)
    end select
    G => fx%G
    ic = G%isc + 1 ; jc = G%jsc + 1
    call fill_row(fx, D, ic, 5, 300.0, 20.0)
    D%dCS%bed_elev(:,:) = 1000.0 * fx%US%m_to_Z
    D%dCS%ground_frac(:,:) = 0.0
    if (pass == 5) D%dCS%ground_frac(:,:) = 1.0
    call finish_dyn(fx, D)
    r = rho_ice / (D%dCS%density_ocean_avg*fx%US%R_to_kg_m3)
    rho_w = D%dCS%density_ocean_avg*fx%US%R_to_kg_m3
    area = G%areaT(ic,jc) * fx%US%L_to_m**2
    allocate(taudx(G%IsdB:G%IedB,G%JsdB:G%JedB), source=0.0)
    allocate(taudy(G%IsdB:G%IedB,G%JsdB:G%JedB), source=0.0)
    allocate(OD(G%isd:G%ied,G%jsd:G%jed), source=0.0)
    if (pass == 4) then
      D%dCS%GL_couple = .true.
      OD(:,:) = D%dCS%bed_elev(:,:)
      call calc_shelf_driving_stress(D%dCS, D%ISS, G, fx%US, taudx, taudy, OD)
    else
      call calc_shelf_driving_stress(D%dCS, D%ISS, G, fx%US, taudx, taudy, D%dCS%OD_av)
    endif
    do n=0,4
      h(n) = 300.0 + 20.0*real(n)
      sx(n) = (1.0 - r) * 20.0/dx
      if (pass == 2) sx(n) = 1.3e-5
      if (pass == 4) sx(n) = 20.0/dx
      if (pass == 3) then
        if ((n == 0) .or. (n == 4)) sx(n) = 0.5*sx(n)
      endif
      Neu(n) = 0.5*g_earth*(1.0 - r)*rho_ice*h(n)**2
      if (pass == 5) Neu(n) = 0.5*g_earth*(rho_ice*h(n)**2 - rho_w*1000.0**2)
      call check_real(error, D%dCS%sx_shelf(ic+n,jc)*fx%US%Z_to_m/fx%US%L_to_m, sx(n), thr=1e-9*abs(sx(n)), &
                      more="driving stress: the surface slope in x of each cell")
      call check_real(error, D%dCS%sy_shelf(ic+n,jc), 0.0, more="driving stress: no slope in y of a row of ice")
    enddo
    ! The stress in x at the corners between the cells: the corners at the west and east ends have only one cell
    do I=ic-1,ic+4 ; do J=jc-1,jc
      expect_x = 0.0
      if (I >= ic) expect_x = expect_x - 0.25*area*rho_ice*g_earth*h(I-ic)*sx(I-ic)
      if (I <= ic+3) expect_x = expect_x - 0.25*area*rho_ice*g_earth*h(I-ic+1)*sx(I-ic+1)
      if (I == ic-1) expect_x = expect_x - 0.5*dx*Neu(0)
      if (I == ic+4) expect_x = expect_x + 0.5*dx*Neu(4)
      call check_real(error, taudx(I,J)*fx%US%RLZ_T2_to_Pa*fx%US%L_to_m**2, expect_x, &
                  thr=1e-9*max(abs(expect_x), 1.0), &
                      more="driving stress: the x-stress at a corner from the slope and the pressure at the ends")
      expect_y = 0.0
      if (I >= ic) expect_y = expect_y + merge(-1.0, 1.0, J == jc-1) * 0.5*dx*Neu(I-ic)
      if (I <= ic+3) expect_y = expect_y + merge(-1.0, 1.0, J == jc-1) * 0.5*dx*Neu(I-ic+1)
      call check_real(error, taudy(I,J)*fx%US%RLZ_T2_to_Pa*fx%US%L_to_m**2, expect_y, &
                  thr=1e-9*max(abs(expect_y), 1.0), &
                      more="driving stress: the y-stress at a corner from the pressure on the north and south faces")
    enddo ; enddo
    deallocate(taudx, taudy, OD)
    call end_dyn(fx, D)
  enddo
end subroutine test_driving_stress_more

!> A floating shelf that fills the domain, with a thickness of 300 + 20 m per row from the south edge, has a surface
!! at (1 - rho_i/rho_w) h, so that its slope in y is (1 - rho_i/rho_w) 20 m / dy in every row, from the centered
!! difference in the middle and the one-sided differences at the south and north edges, with and without the bug in
!! the surface slope at the edges (the cells are square, so the bug does not change the slope there).  The slope in x
!! is zero.
subroutine test_slope_y(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dyn_setup) :: D ! The shelf state and dynamics
  type(ocean_grid_type), pointer :: G => NULL() ! The grid
  real, allocatable :: taudx(:,:), taudy(:,:) ! The driving stresses at the nodes [R L3 Z T-2 ~> kg m s-2]
  real :: r ! The ratio of the densities of ice and sea water [nondim]
  integer :: i, j, pass

  do pass=1,2
    call setup_dyn(fx, "idyn_slopey", [character(len=60) :: 'DEBUG_IS = False', &
                   merge('ICE_SHELF_TOP_SLOPE_BUG = True ', 'ICE_SHELF_TOP_SLOPE_BUG = False', pass == 1)], D)
    G => fx%G
    do j=G%jsc,G%jec ; do i=G%isc,G%iec
      D%ISS%hmask(i,j) = 1.0
      D%ISS%h_shelf(i,j) = (300.0 + 20.0*real(j - G%jsc)) * fx%US%m_to_Z
      D%ISS%area_shelf_h(i,j) = G%areaT(i,j)
    enddo ; enddo
    D%dCS%ground_frac(:,:) = 0.0
    call finish_dyn(fx, D)
    r = rho_ice / (D%dCS%density_ocean_avg*fx%US%R_to_kg_m3)
    allocate(taudx(G%IsdB:G%IedB,G%JsdB:G%JedB), source=0.0)
    allocate(taudy(G%IsdB:G%IedB,G%JsdB:G%JedB), source=0.0)
    call calc_shelf_driving_stress(D%dCS, D%ISS, G, fx%US, taudx, taudy, D%dCS%OD_av)
    do j=G%jsc,G%jec
      call check_real(error, D%dCS%sy_shelf(G%isc+1,j)*fx%US%Z_to_m/fx%US%L_to_m, (1.0 - r)*20.0/dx, &
                      thr=1e-9*(1.0 - r)*20.0/dx, more="slope in y: the surface slope of a floating shelf in a row")
      call check_real(error, D%dCS%sx_shelf(G%isc+1,j), 0.0, more="slope in y: no slope in x")
    enddo
    deallocate(taudx, taudy)
    call end_dyn(fx, D)
  enddo
end subroutine test_slope_y

!> The velocity masks follow the codes for the boundaries of the faces.  In the middle of a block of ice, where the
!! faces are shared with ice and are not stress boundaries, a code on all the faces gives these masks at the corners
!! (the mask of the zonal velocity, the mask of the meridional velocity, the code for the u-face and the code for the
!! v-face): 5 gives (3, 3, 5, 5), 3 gives (3, 3, 3, 3), 6 gives (3, 3, 6, 6), 2 gives (1, 1, 2, 2), 4 gives
!! (0, 0, 4, 4), 0 gives (0, 0, 0, 0), 1 gives (0, 0, 0, 0), and any other code gives (1, 1, 0, 0).  Where the ice is
!! next to empty cells the faces are stress boundaries (code 2) whatever the code is, and the corners that are not
!! next to ice have the mask 0.
subroutine test_velocity_masks(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dyn_setup) :: D ! The shelf state and dynamics
  type(ocean_grid_type), pointer :: G => NULL() ! The grid
  real, allocatable :: um(:,:), vm(:,:), ufm(:,:), vfm(:,:) ! The masks at the corners and faces [nondim]
  real :: codes(8) ! The codes of the faces [nondim]
  real :: expect(4,8) ! The expected masks in the middle of the ice for each code [nondim]
  integer :: ic, jc, n, I, J

  codes = [5.0, 3.0, 6.0, 2.0, 4.0, 0.0, 1.0, 7.0]
  expect(:,1) = [3.0, 3.0, 5.0, 5.0] ; expect(:,2) = [3.0, 3.0, 3.0, 3.0] ; expect(:,3) = [3.0, 3.0, 6.0, 6.0]
  expect(:,4) = [1.0, 1.0, 2.0, 2.0] ; expect(:,5) = [0.0, 0.0, 4.0, 4.0] ; expect(:,6) = [0.0, 0.0, 0.0, 0.0]
  expect(:,7) = [0.0, 0.0, 0.0, 0.0] ; expect(:,8) = [1.0, 1.0, 0.0, 0.0]
  call setup_dyn(fx, "idyn_masks", [character(len=60) :: 'DEBUG_IS = False'], D)
  G => fx%G
  call fill_slab(fx, D, 5, 300.0, 0.0)
  D%ISS%hmask(G%isc+4,G%jsc) = 3.0 ! An open boundary with a specified thickness counts as ice
  call finish_dyn(fx, D)
  allocate(um(G%IsdB:G%IedB,G%JsdB:G%JedB), vm(G%IsdB:G%IedB,G%JsdB:G%JedB))
  allocate(ufm(G%IsdB:G%IedB,G%JsdB:G%JedB), vfm(G%IsdB:G%IedB,G%JsdB:G%JedB))
  ic = G%isc + 2 ; jc = G%jsc + 1
  do n=1,8
    D%dCS%u_face_mask_bdry(:,:) = codes(n) ; D%dCS%v_face_mask_bdry(:,:) = codes(n)
    call update_velocity_masks(D%dCS, G, D%ISS%hmask, um, vm, ufm, vfm)
    do J=jc-1,jc ; do I=ic-1,ic
      call check_real(error, um(I,J), expect(1,n), more="masks: the zonal mask in the ice for the face code")
      call check_real(error, vm(I,J), expect(2,n), more="masks: the meridional mask in the ice for the face code")
    enddo ; enddo
    call check_real(error, ufm(ic-1,jc), expect(3,n), more="masks: the u-face code in the ice for the face code")
    call check_real(error, ufm(ic,jc), expect(3,n), more="masks: the u-face code at the east face in the ice")
    call check_real(error, vfm(ic,jc-1), expect(4,n), more="masks: the v-face code in the ice for the face code")
    call check_real(error, vfm(ic,jc), expect(4,n), more="masks: the v-face code at the north face in the ice")
    ! At the ends, and at the edges of the rows, the faces are stress boundaries
    call check_real(error, ufm(G%isc-1,jc), 2.0, more="masks: the west face of the ice is a stress boundary")
    call check_real(error, ufm(G%isc+4,jc), 2.0, more="masks: the east face of the boundary cell is a stress boundary")
    call check_real(error, vfm(G%isc,G%jsc-1), 2.0, more="masks: the south face of the ice is a stress boundary")
    call check_real(error, vfm(G%isc,G%jec), 2.0, more="masks: the north face of the ice is a stress boundary")
    call check_real(error, ufm(G%isc+3,jc), expect(3,n), &
                    more="masks: the face between a cell and a boundary cell is not a stress boundary")
  enddo
  ! Corners that are not next to any ice have the mask 0
  call check_real(error, um(G%isc+7,jc), 0.0, more="masks: no zonal flow far from the ice")
  call check_real(error, vm(G%isc+7,jc), 0.0, more="masks: no meridional flow far from the ice")
  call end_dyn(fx, D)
end subroutine test_velocity_masks


!> The vertically averaged temperature of the shelf is advected with the thickness weighting, so that a profile
!! that varies linearly with a gradient a per cell, in a shelf of uniform thickness, with a uniform velocity U,
!! changes by -U dt a / dx where the flux is calculated with the neighbors on both sides (the cells at least two
!! cells from the ends of the shelf).
!! The accumulation of snow of 0.1 m per year at -20 degC also changes the temperature of a column of ice with the
!! thickness 300 m by dt 0.1 m yr-1 (-20 degC) / 300 m, when there is no melting.  Cells with no ice have the
!! missing value of the temperature, and the cell with a specified thickness has the specified temperature.  The
!! advection is checked with the velocity in x of both signs, and then with no flow with a boundary cell.  The
!! advection routines only work in the northernmost row of the single domain of the test, because they compare the
!! indices of the global domain, that already count the halo, with the offset by the halo, so that is the row of ice
!! that is tested (this also means that the advection in y has nothing to advect and is not checked).
subroutine test_temperature(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dyn_setup) :: D ! The shelf state and dynamics
  type(ocean_grid_type), pointer :: G => NULL() ! The grid
  type(time_type) :: Time ! The model time [s]
  real, allocatable :: melt(:,:) ! The melt rate [R Z T-1 ~> kg m-2 s-1]
  real :: U(3), V(3) ! The velocities [m s-1]
  real :: dt ! The time step [s]
  real :: a ! The change in temperature per cell [degC]
  real :: T0, expect, source ! The temperature before, the expected temperature after and the source [degC]
  integer :: pass, i, j, jc

  U = [1.0e-3, -1.0e-3, 0.0] ; V = [0.0, 0.0, 0.0]
  dt = 1.0e6
  source = dt * (0.1/(365.0*86400.0)) * (-20.0) / 300.0
  do pass=1,3
    call setup_dyn(fx, "idyn_temp", [character(len=60) :: 'DEBUG_IS = False'], D)
    G => fx%G
    jc = G%jsc + 2
    call fill_slab(fx, D, 7, 300.0, 0.0)
    if (pass == 3) D%ISS%hmask(G%isc,:) = 3.0
    call finish_dyn(fx, D)
    allocate(melt(G%isd:G%ied,G%jsd:G%jed), source=0.0)
    D%dCS%u_shelf(:,:) = U(pass) * fx%US%m_s_to_L_T
    D%dCS%v_shelf(:,:) = V(pass) * fx%US%m_s_to_L_T
    a = 0.5
    do j=G%jsd,G%jed ; do i=G%isd,G%ied
      T0 = -15.0 + a*real(i - G%isc)
      D%dCS%t_shelf(i,j) = T0 * fx%US%degC_to_C
    enddo ; enddo
    D%dCS%t_bdry_val(:,:) = -30.0 * fx%US%degC_to_C
    ! The mask is allocated on the corner points although ice_shelf_temp does a halo update of it as a field at tracer
    ! points, which fails in the halo update (the temperature routine is not called in the model, see
    ! MOM_ice_shelf_dynamics.F90 update_ice_shelf).  It is reallocated here on tracer points to be able to test
    ! the rest of the routine.
    deallocate(D%dCS%tmask)
    allocate(D%dCS%tmask(G%isd:G%ied,G%jsd:G%jed), source=1.0)
    Time = set_time(0)
    call ice_shelf_temp(D%dCS, D%ISS, G, fx%US, dt*fx%US%s_to_T, melt, Time)
    do i=G%isc+2,G%isc+4
      if (pass == 3) cycle
      j = jc
      T0 = -15.0 + a*real(i - G%isc)
      expect = T0 - U(pass)*dt*a/dx + source
      call check_real(error, D%dCS%t_shelf(i,j)*fx%US%C_to_degC, expect, thr=1e-9, &
                      more="temperature: advection of a linear profile and the accumulation of cold snow")
    enddo
    if (pass == 3) then
      call check_real(error, D%dCS%t_shelf(G%isc+3,jc)*fx%US%C_to_degC, -15.0 + 1.5 + source, thr=1e-9, &
                      more="temperature: with no flow the temperature only changes by the snow")
      call check_real(error, D%dCS%t_shelf(G%isc,jc)*fx%US%C_to_degC, -30.0, thr=1e-12, &
                      more="temperature: the cell with a specified thickness has the specified temperature")
    endif
    call check_real(error, D%dCS%t_shelf(G%isc+7,jc), D%dCS%T_shelf_missing, &
                    more="temperature: a cell with no ice has the missing value")
    deallocate(melt)
    call end_dyn(fx, D)
  enddo
end subroutine test_temperature

!> Return a string with all of its blanks removed
function no_blanks(s) result(r)
  character(len=*), intent(in) :: s !< The string
  character(len=len(s)) :: r !< The string without blanks
  integer :: k, m

  r = ' ' ; m = 0
  do k=1,len_trim(s)
    if (s(k:k) /= ' ') then ; m = m + 1 ; r(m:m) = s(k:k) ; endif
  enddo
end function no_blanks

!> Read the lines of a text file.  The number of lines read, up to the size of the array, is returned.
subroutine read_text_lines(filename, lines, n)
  character(len=*), intent(in)    :: filename !< The name of the file
  character(len=*), intent(inout) :: lines(:) !< The lines of the file
  integer,          intent(out)   :: n        !< The number of lines read
  integer :: u, ios

  n = 0
  open(newunit=u, file=trim(filename), status='old', action='read', iostat=ios)
  if (ios /= 0) return
  do
    if (n >= size(lines)) exit
    read(u, '(a)', iostat=ios) lines(n+1)
    if (ios /= 0) exit
    n = n + 1
  enddo
  close(u)
end subroutine read_text_lines

!> The energy file of the shelf has a header of two lines with the unit of the time, and a line for each saved step
!! with the number of the step, the time in the unit of the time, the kinetic energy per mass and the total mass.  For
!! the ice of 300 m thickness and density 900 kg m-3 in 4 columns of 3 cells of 1e10 m2, moving with u = 2 mm s-1 and
!! v = 1 mm s-1, the total mass is 4 3 1e10 900 300 = 3.24e16 kg, and the kinetic energy per mass is
!! (u^2 + v^2) / 2 = 2.5e-6 m2 s-2.  With an interval of 2 days, the steps at 1 day are skipped and the one at 2 days
!! is saved, and the file is reopened for appending if it has been closed.  With a geometric progression that starts
!! at half a day and an interval of 2 days, the steps at 0, 0.5, 1 and 2 days are saved, as the interval doubles from
!! half a day to a day and then reaches the end of the 2 days, and the steps in between are skipped (so that they are
!! numbered 0, 2, 3 and 5).  The units of the time in the header and the times in the lines follow the TIMEUNIT.
subroutine test_energy_file(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dyn_setup) :: D ! The shelf state and dynamics
  type(ocean_grid_type), pointer :: G => NULL() ! The grid
  character(len=120) :: lines(12) ! The lines of the file
  character(len=120) :: cl(12) ! The lines of the file without the blanks
  character(len=60) :: ef ! The name of the energy file
  character(len=60) :: pline(4) ! The parameters
  character(len=24) :: unit_label(5) ! The expected unit label in the header
  real :: tunit(5) ! The time units [s]
  real :: en, mass ! The kinetic energy per mass [m2 s-2] and the total mass [kg] that are read
  integer :: n, pass, i1, i2

  tunit = [86400.0, 86400.0, 3600.0, 3.1536e7, 1.0e5]
  unit_label = [character(len=24) :: 'days', 'days', 'hours', 'years', '1.00E+05 s']
  do pass=1,5
    write(ef, '("idyn_energy_",i0,".stats")') pass
    call remove_file(ef)
    write(pline(1), '("ICE_SHELF_ENERGYFILE = ",a)') trim(ef)
    write(pline(2), '("TIMEUNIT = ",es10.3)') tunit(pass)
    select case (pass)
      case (1) ; pline(3) = 'ENERGYSAVEDAYS = 2.0' ; pline(4) = 'ENERGYSAVEDAYS_GEOMETRIC = 0.0'
      case (2) ; pline(3) = 'ENERGYSAVEDAYS = 2.0' ; pline(4) = 'ENERGYSAVEDAYS_GEOMETRIC = 0.5'
      case (3) ; pline(3) = 'ENERGYSAVEDAYS = 24.0' ; pline(4) = 'ENERGYSAVEDAYS_GEOMETRIC = 0.0'
      case default ; pline(3) = 'ENERGYSAVEDAYS = 1.0' ; pline(4) = 'ENERGYSAVEDAYS_GEOMETRIC = 0.0'
    end select
    call setup_dyn(fx, "idyn_energy", [character(len=60) :: 'DEBUG_IS = False', pline], D)
    G => fx%G
    call fill_slab(fx, D, 4, 300.0, 0.0)
    call finish_dyn(fx, D)
    D%dCS%u_shelf(:,:) = 2.0e-3 * fx%US%m_s_to_L_T
    D%dCS%v_shelf(:,:) = 1.0e-3 * fx%US%m_s_to_L_T
    D%dCS%IS_fileenergy_ascii = -1
    call write_ice_shelf_energy(D%dCS, G, fx%US, D%ISS%mass_shelf, D%ISS%area_shelf_h, set_time(0))
    select case (pass)
      case (1)
        call write_ice_shelf_energy(D%dCS, G, fx%US, D%ISS%mass_shelf, D%ISS%area_shelf_h, set_time(86400))
        close(D%dCS%IS_fileenergy_ascii)
        call write_ice_shelf_energy(D%dCS, G, fx%US, D%ISS%mass_shelf, D%ISS%area_shelf_h, set_time(2*86400))
        call write_ice_shelf_energy(D%dCS, G, fx%US, D%ISS%mass_shelf, D%ISS%area_shelf_h, set_time(3*86400))
      case (2)
        call write_ice_shelf_energy(D%dCS, G, fx%US, D%ISS%mass_shelf, D%ISS%area_shelf_h, set_time(21600))
        call write_ice_shelf_energy(D%dCS, G, fx%US, D%ISS%mass_shelf, D%ISS%area_shelf_h, set_time(43200))
        call write_ice_shelf_energy(D%dCS, G, fx%US, D%ISS%mass_shelf, D%ISS%area_shelf_h, set_time(86400))
        call write_ice_shelf_energy(D%dCS, G, fx%US, D%ISS%mass_shelf, D%ISS%area_shelf_h, set_time(129600))
        call write_ice_shelf_energy(D%dCS, G, fx%US, D%ISS%mass_shelf, D%ISS%area_shelf_h, set_time(172800))
      case (3)
        call write_ice_shelf_energy(D%dCS, G, fx%US, D%ISS%mass_shelf, D%ISS%area_shelf_h, set_time(86400))
    end select
    close(D%dCS%IS_fileenergy_ascii)
    lines(:) = ' '
    call read_text_lines(ef, lines, n)
    do i1=1,12 ; cl(i1) = no_blanks(lines(i1)) ; enddo
    call check(error, index(lines(1), 'Energy/Mass') > 0, .true., more="energy file: the header names the columns")
    call check(error, index(lines(2), '['//trim(unit_label(pass))//']') > 0, .true., &
               more="energy file: the header has the unit of the time")
    i1 = index(lines(3), 'En ') ; i2 = index(lines(3), ', M ')
    en = -1.0 ; mass = -1.0
    if ((i1 > 0) .and. (i2 > i1)) then
      read(lines(3)(i1+3:i2-1), *) en
      read(lines(3)(i2+4:), *) mass
    endif
    call check_real(error, en, 2.5e-6, thr=1e-12, rel=.true., &
                    more="energy file: the kinetic energy per mass is half the squared speed")
    call check_real(error, mass, 3.24e16, thr=1e-5, rel=.true., more="energy file: the total mass of the ice")
    call check(error, index(cl(3), '0,0.000,En') == 1, .true., more="energy file: the first line is for step 0")
    select case (pass)
      case (1)
        call check(error, n, 4, more="energy file: only the steps at 0 and 2 days are saved with an interval of 2 days")
        call check(error, index(cl(4), '2,2.000,En') == 1, .true., &
                   more="energy file: the step at 2 days is saved as step 2")
      case (2)
        call check(error, n, 6, more="energy file: four steps are saved with the geometric progression")
        call check(error, index(cl(4), '2,0.500,En') == 1, .true., more="energy file: the step at half a day")
        call check(error, index(cl(5), '3,1.000,En') == 1, .true., more="energy file: the step at a day")
        call check(error, index(cl(6), '5,2.000,En') == 1, .true., more="energy file: the step at 2 days")
      case (3)
        call check(error, index(cl(4), '1,24.000,En') == 1, .true., &
                   more="energy file: the time is in hours for a TIMEUNIT of an hour")
    end select
    call remove_file(ef)
    call end_dyn(fx, D)
  enddo
end subroutine test_energy_file

!> The sum of the elements of a square matrix is the same when the matrix is transposed or flipped, to the bit, which
!! the order of the sum is built to give, and it is equal to the sum of the elements of the matrix.  The sums are
!! checked for matrices of 1 to 6 elements per side that have elements of irrational ratios.
!! The friction coefficient of the quadrature points is, for the linear law of Weertman, the pre-computed coefficient
!! unless it is below the floor of the traction.  For the law with the exponent 3 and a speed of 2 m s-1 it is the
!! pre-computed coefficient times the speed to the power 2 (4 C) and the coefficient of the Newton term is
!! (3 - 1)/|u|^2 times that (2 C), with none without Newton.  For the Coulomb law with the exponent 2, the post-peak
!! exponent 2 and fB = 0.5, the coefficient C |u| / (1 + fB |u|^2)^2 is 2 C / 9, and that of the Newton term is
!! (1/|u|^2) raw ((m-1) - m q fB u^q/(1 + fB u^q)) = -5 C / 54.  The speed is scaled with the conversion of the units
!! of the velocity, and a coefficient below the floor is set to the floor with no Newton term.
subroutine test_basal_coef(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real, allocatable :: mat(:,:) ! A matrix [nondim]
  real :: s_ref, s_t, s_f ! The sums of the matrix, its transpose and its flip [nondim]
  real :: coef, drag ! The friction coefficients [kg s-1] and [kg m-2 s]
  real :: C ! The coefficient [kg s-1]
  integer :: n, i, j

  do n=1,6
    allocate(mat(n,n))
    do j=1,n ; do i=1,n
      mat(i,j) = sqrt(real(2*i + 3*j)) / real(i + 7*j) + 1.0e-3*real(i*j)
    enddo ; enddo
    call sum_square_matrix(s_ref, mat, n)
    call sum_square_matrix(s_t, transpose(mat), n)
    call sum_square_matrix(s_f, mat(n:1:-1,:), n)
    call check_real(error, s_ref, sum(mat), thr=1e-12, rel=.true., more="square matrix sum: the sum of all elements")
    call check_real(error, s_t, s_ref, thr=0.0, more="square matrix sum: transposing the matrix gives the same bits")
    call check_real(error, s_f, s_ref, thr=0.0, more="square matrix sum: flipping the matrix gives the same bits")
    deallocate(mat)
  enddo

  C = 10.0
  ! Linear Weertman
  call compute_basal_coef(4.0, C, 1.0, 0.0, 1.0, .false., 2.0, 1.0, .true., coef, drag)
  call check_real(error, coef, C, thr=1e-12, rel=.true., more="basal coefficient: linear law gives the coefficient")
  call check_real(error, drag, 0.0, more="basal coefficient: linear law has no Newton term")
  call compute_basal_coef(4.0, C, 30.0, 0.0, 1.0, .false., 2.0, 1.0, .false., coef, drag)
  call check_real(error, coef, 30.0, thr=1e-12, rel=.true., &
                    more="basal coefficient: linear law is limited by the floor")
  ! Nonlinear Weertman
  call compute_basal_coef(4.0, C, 1.0, 0.0, 3.0, .false., 2.0, 1.0, .true., coef, drag)
  call check_real(error, coef, 4.0*C, thr=1e-12, rel=.true., more="basal coefficient: nonlinear law is C |u|^(m-1)")
  call check_real(error, drag, 2.0*C, thr=1e-12, rel=.true., more="basal coefficient: Newton term (m-1) raw / |u|^2")
  call compute_basal_coef(4.0, C, 1.0, 0.0, 3.0, .false., 2.0, 1.0, .false., coef, drag)
  call check_real(error, drag, 0.0, more="basal coefficient: no Newton term without Newton")
  call compute_basal_coef(16.0, C, 1.0, 0.0, 3.0, .false., 2.0, 0.5, .false., coef, drag)
  call check_real(error, coef, 4.0*C, thr=1e-12, rel=.true., more="basal coefficient: the speed is scaled to m s-1")
  call compute_basal_coef(4.0, C, 100.0, 0.0, 3.0, .false., 2.0, 1.0, .true., coef, drag)
  call check_real(error, coef, 100.0, thr=1e-12, rel=.true., &
                    more="basal coefficient: nonlinear law is limited by the floor")
  call check_real(error, drag, 0.0, more="basal coefficient: no Newton term at the floor")
  ! Coulomb
  call compute_basal_coef(4.0, C, 1.0, 0.5, 2.0, .true., 2.0, 1.0, .true., coef, drag)
  call check_real(error, coef, 2.0*C/9.0, thr=1e-12, rel=.true., more="basal coefficient: Coulomb law")
  call check_real(error, drag, -5.0*C/54.0, thr=1e-12, rel=.true., &
                    more="basal coefficient: Newton term of the Coulomb law")
  call compute_basal_coef(4.0, C, 1.0, 0.5, 2.0, .true., 2.0, 1.0, .false., coef, drag)
  call check_real(error, drag, 0.0, more="basal coefficient: no Newton term of the Coulomb law without Newton")
  call compute_basal_coef(4.0, C, 5.0, 0.5, 2.0, .true., 2.0, 1.0, .true., coef, drag)
  call check_real(error, coef, 5.0, thr=1e-12, rel=.true., &
                    more="basal coefficient: Coulomb law is limited by the floor")
  call check_real(error, drag, 0.0, more="basal coefficient: no Newton term of the Coulomb law at the floor")
end subroutine test_basal_coef

!> The bilinear shape functions at the quadrature points of the sub-cells of an element, with 2 Gauss points in each
!! direction of each of n x n sub-cells, are 1 in total at every point (a partition of unity), and integrate, over the
!! unit square (with the weight 1/(4 n^2) at each point), to 1/4 for one function (so the sum over points is n^2), to
!! 1/9 for the square of a function (4 n^2/9), to 1/18 for the product of two functions that share an edge and to
!! 1/36 for those at opposite corners, as the 2-point rule is exact for these quadratics.
subroutine test_subgrid_shape(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real, allocatable :: Phisub(:,:,:,:,:,:) ! The weights of the shape functions at the quadrature points [nondim]
  real :: tot, s1, s2, sa, so ! Sums over the quadrature points [nondim]
  integer :: ns, i, j, qx, qy, m, n

  do ns=1,4
    allocate(Phisub(2,2,ns,ns,2,2), source=0.0)
    call bilinear_shape_functions_subgrid(Phisub, ns)
    tot = 0.0
    do j=1,ns ; do i=1,ns ; do qy=1,2 ; do qx=1,2
      tot = max(tot, abs(sum(Phisub(qx,qy,i,j,:,:)) - 1.0))
    enddo ; enddo ; enddo ; enddo
    call check_real(error, tot, 0.0, thr=1e-12, more="sub-grid shape functions: they sum to one at every point")
    s1 = sum(Phisub(:,:,:,:,1,1))
    s2 = sum(Phisub(:,:,:,:,1,1)**2)
    sa = sum(Phisub(:,:,:,:,1,1)*Phisub(:,:,:,:,2,1))
    so = sum(Phisub(:,:,:,:,1,1)*Phisub(:,:,:,:,2,2))
    call check_real(error, s1 / (4.0*real(ns**2)), 0.25, thr=1e-12, &
                    more="sub-grid shape functions: the integral is 1/4")
    call check_real(error, s2 / (4.0*real(ns**2)), 1.0/9.0, thr=1e-12, &
                    more="sub-grid shape functions: the integral of the square is 1/9")
    call check_real(error, sa / (4.0*real(ns**2)), 1.0/18.0, thr=1e-12, &
                    more="sub-grid shape functions: the integral of the product at an edge is 1/18")
    call check_real(error, so / (4.0*real(ns**2)), 1.0/36.0, thr=1e-12, &
                    more="sub-grid shape functions: the integral of the product at opposite corners is 1/36")
    deallocate(Phisub)
  enddo
end subroutine test_subgrid_shape

!> The basal friction of an element with the friction at the sub-cells is the mass matrix of the friction applied to
!! the velocity, for the linear law with coefficient C: the entry for the same node is C/9, for a node along an edge
!! it is C/18, and for the opposite node C/36, if the element is entirely grounded, with 2 or 3 sub-cells in
!! each direction.  If the thickness goes from 100 m on the west to 300 m on the east and the bed is at 180 m
!! depth with the density ratio 0.9, only the eastern half of the element is grounded (where 0.9 h > 180 m), and
!! the mass matrix is that of the half element: in x the integrals of the products of the functions over the east half,
!! 1/24, 1/12 and 7/24 for west-west, west-east and east-east, with the whole element in y (1/3 and 1/6).  The
!! diagonal of the matrix is C times the integral of the squared function: 1/9 for the entirely grounded element and
!! the products of the two directions for the half-grounded one.  With the nonlinear law of exponent 2 and the Newton
!! method and a uniform velocity (u_k, v_k), the effect on a change (du, dv) is the mass matrix times
!! (coef du + drag u_k (u_k du + v_k dv)) in x and the same with v_k outside in y, and the diagonal is
!! the integral of the squared function times (coef + drag u_k^2) in x and (coef + drag v_k^2) in y.  Ice that is
!! floating everywhere has no friction.
subroutine test_subgrid_basal(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dyn_setup) :: D ! The shelf state and dynamics
  type(ocean_grid_type), pointer :: G => NULL() ! The grid
  real, allocatable :: Phisub(:,:,:,:,:,:) ! The weights of the shape functions at the quadrature points [nondim]
  real, dimension(2,2) :: H, Uc, Vc, Ud, Vd, Uout, Vout, Udg, Vdg ! Element quantities in internal units
  real, dimension(2,2) :: Uexp, Vexp, cu, cv ! Expected values and the combined coefficient times the change
  real :: Mx(2,2), My(2,2), Mfull(2,2) ! The integrals of the products of the 1-d shape functions [nondim]
  real :: C, scl ! The coefficient [R L2 Z T-1 ~> kg s-1] and the scale of the units
  real :: coef, drag, unorm2, uc0, vc0 ! The friction coefficients and velocity of the Newton case
  real :: vs ! The conversion of a velocity from m s-1 to internal units
  integer :: ic, jc, ns, pass, m, n, mm, nn

  call setup_dyn(fx, "idyn_subgrid", [character(len=60) :: 'DEBUG_IS = False'], D)
  G => fx%G
  ic = G%isc + 1 ; jc = G%jsc + 1
  call fill_slab(fx, D, 3, 300.0, 0.0)
  call finish_dyn(fx, D)
  scl = fx%US%kg_m3_to_R * fx%US%m_to_Z * fx%US%m_to_L**2 * fx%US%s_to_T
  vs = fx%US%m_s_to_L_T
  C = 1.0e6 * scl
  D%dCS%coef_prefactor(ic,jc) = C
  D%dCS%min_basal_traction = 0.0
  D%dCS%CoulombFriction = .false.
  Ud = reshape([1.0, 3.0, 2.0, 5.0], [2,2]) * vs   ! (west-south, east-south, west-north, east-north)
  Vd = reshape([-2.0, 1.0, 4.0, 0.5], [2,2]) * vs
  Mfull(:,:) = reshape([1.0/3.0, 1.0/6.0, 1.0/6.0, 1.0/3.0], [2,2])
  Mx(:,:) = reshape([1.0/24.0, 1.0/12.0, 1.0/12.0, 7.0/24.0], [2,2])
  My(:,:) = Mfull(:,:)
  Uc = 0.0 ; Vc = 0.0

  do pass=1,5
    ns = merge(3, 2, pass == 2)
    allocate(Phisub(2,2,ns,ns,2,2), source=0.0)
    call bilinear_shape_functions_subgrid(Phisub, ns)
    D%dCS%n_basal_fric = 1.0
    select case (pass)
      case (1,2) ; H(:,:) = 500.0 * fx%US%m_to_Z ; Mx(:,:) = Mfull(:,:)
      case (3) ; H(1,:) = 100.0 * fx%US%m_to_Z ; H(2,:) = 300.0 * fx%US%m_to_Z
                 Mx(:,:) = reshape([1.0/24.0, 1.0/12.0, 1.0/12.0, 7.0/24.0], [2,2])
      case (4) ; H(:,:) = 100.0 * fx%US%m_to_Z
      case (5) ; H(:,:) = 500.0 * fx%US%m_to_Z ; Mx(:,:) = Mfull(:,:) ; D%dCS%n_basal_fric = 2.0
    end select
    if (pass == 1) Mx(:,:) = Mfull(:,:)
    if (pass == 3) Mx(:,:) = reshape([1.0/24.0, 1.0/12.0, 1.0/12.0, 7.0/24.0], [2,2])
    ! The ice of the thickness 500 m with a density ratio of 0.9 is grounded where the bed depth is 180 m or less.
    ! The element with the ice of 100 m with the bed at 180 m is floating.
    if (pass == 5) then
      uc0 = 3.0*vs ; vc0 = -1.0*vs
      Uc = uc0 ; Vc = vc0
      unorm2 = uc0**2 + vc0**2 + D%dCS%eps_glen_min**2 * (G%dxT(ic,jc)**2 + G%dyT(ic,jc)**2)
      call compute_basal_coef(unorm2, C, 0.0, 0.0, 2.0, .false., 1.0, fx%US%L_T_to_m_s, .true., coef, drag)
    else
      coef = C ; drag = 0.0
    endif
    call CG_action_subgrid_basal(D%dCS, G, fx%US, Phisub, H, Uc, Vc, Ud, Vd, 180.0*fx%US%m_to_Z, 0.9, ic, jc, 0.0, &
                                 (pass == 5), Uout, Vout, G%dxCv(ic,jc-1), G%dxCv(ic,jc), G%dyCu(ic-1,jc), &
                                 G%dyCu(ic,jc), G%IareaT(ic,jc))
    do n=1,2 ; do m=1,2
      Uexp(m,n) = 0.0 ; Vexp(m,n) = 0.0
      do nn=1,2 ; do mm=1,2
        cu(mm,nn) = coef*Ud(mm,nn) + drag*Uc(mm,nn)*(Uc(mm,nn)*Ud(mm,nn) + Vc(mm,nn)*Vd(mm,nn))
        cv(mm,nn) = coef*Vd(mm,nn) + drag*Vc(mm,nn)*(Uc(mm,nn)*Ud(mm,nn) + Vc(mm,nn)*Vd(mm,nn))
        Uexp(m,n) = Uexp(m,n) + Mx(m,mm)*My(n,nn)*cu(mm,nn)
        Vexp(m,n) = Vexp(m,n) + Mx(m,mm)*My(n,nn)*cv(mm,nn)
      enddo ; enddo
      if (pass == 4) then ; Uexp(m,n) = 0.0 ; Vexp(m,n) = 0.0 ; endif
      call check_real(error, Uout(m,n), Uexp(m,n), thr=1e-9*max(abs(Uexp(m,n)), 1e-3*abs(C*vs)), &
                      more="sub-grid friction: the zonal friction is the mass matrix of the friction times the change")
      call check_real(error, Vout(m,n), Vexp(m,n), thr=1e-9*max(abs(Vexp(m,n)), 1e-3*abs(C*vs)), &
                      more="sub-grid friction: the meridional friction is the mass matrix times the change")
    enddo ; enddo
    D%dCS%doing_newton = (pass == 5)
    call CG_diagonal_subgrid_basal(D%dCS, G, fx%US, Phisub, H, Uc, Vc, 180.0*fx%US%m_to_Z, 0.9, ic, jc, 0.0, &
                                   Udg, Vdg, G%dxCv(ic,jc-1), G%dxCv(ic,jc), G%dyCu(ic-1,jc), G%dyCu(ic,jc), &
                                   G%IareaT(ic,jc))
    do n=1,2 ; do m=1,2
      Uexp(m,n) = Mx(m,m)*My(n,n)*(coef + drag*Uc(m,n)**2)
      Vexp(m,n) = Mx(m,m)*My(n,n)*(coef + drag*Vc(m,n)**2)
      if (pass == 4) then ; Uexp(m,n) = 0.0 ; Vexp(m,n) = 0.0 ; endif
      call check_real(error, Udg(m,n), Uexp(m,n), thr=1e-9*max(abs(Uexp(m,n)), 1e-3*abs(C)), &
                      more="sub-grid friction: the zonal diagonal is the integral of the squared function")
      call check_real(error, Vdg(m,n), Vexp(m,n), thr=1e-9*max(abs(Vexp(m,n)), 1e-3*abs(C)), &
                      more="sub-grid friction: the meridional diagonal is the integral of the squared function")
    enddo ; enddo
    deallocate(Phisub)
  enddo
  call end_dyn(fx, D)
end subroutine test_subgrid_basal

end module MOM_ice_shelf_dynamics_tests
