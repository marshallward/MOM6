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
use MOM_ice_shelf_dynamics, only : initialize_diagnostic_fields
use MOM_IS_diag_mediator, only : diag_ctrl, MOM_IS_diag_mediator_init, MOM_IS_diag_mediator_end
use MOM_IS_diag_mediator, only : MOM_IS_diag_mediator_infrastructure_init, set_IS_axes_info
use MOM_ice_shelf_state, only : ice_shelf_state, ice_shelf_state_init, ice_shelf_state_end
use MOM_restart, only : MOM_restart_CS, restart_init
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, check_real_array, fail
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
    new_unittest("time step, draft, volume above floatation", test_diagnostics) ]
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
  character(len=60) :: variant(3) ! Parameters for the variant of the solver
  real :: strain ! The expected strain rate [s-1]
  real :: h ! The ice thickness [m]
  real :: umax ! The largest speed [m s-1]
  integer :: I, J, iters, pass

  do pass=1,7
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
    end select
    call setup_dyn(fx, "idyn_weertman", [character(len=60) :: 'DEBUG_IS = False', variant], D)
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
  real :: ufront(4) ! The speed at the front for each variant [m s-1]
  real :: cfric(4) ! The friction coefficient for each variant [Pa s m-1]
  integer :: I, J, pass

  cfric(:) = [1.0e4, 1.0e7, 1.0e7, 1.0e4]
  do pass=1,4
    variant(:) = ' '
    select case (pass)
      case (3) ; variant(1:3) = [character(len=60) :: 'USE_COULOMB_FRICTION = True', 'CF_PostPeak = 1.5', &
                                 'CF_Max = 0.5']
      case (4) ; variant(1:3) = [character(len=60) :: 'GROUNDING_LINE_INTERPOLATE = True', &
                                 'GROUNDING_LINE_INTERP_SUBGRID_N = 2', 'NEWTON_AFTER_TOLERANCE = 1.0e-2']
    end select
    call setup_dyn(fx, "idyn_grounded", [character(len=60) :: 'DEBUG_IS = False', variant], D)
    G => fx%G
    call fill_slab(fx, D, 6, 300.0, 0.0)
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
    if (pass < 4) call check(error, ufront(pass) > 0.0, more="grounded: the front moves east")
    do J=G%jscB,G%jecB ; do I=G%isc-1,G%isc+5
      if ((I < G%isc+5) .and. (pass < 4)) &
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

  do pass=1,2
    call setup_dyn(fx, "idyn_advect", [character(len=60) :: 'DEBUG_IS = False'], D)
    G => fx%G
    call fill_slab(fx, D, 4, 300.0, 0.0)
    call finish_dyn(fx, D)
    D%dCS%moving_shelf_front = .true.
    D%dCS%first_direction_IS = merge(0, 1, pass == 1)
    D%dCS%u_shelf(:,:) = 1.0e-3 * fx%US%m_s_to_L_T
    D%dCS%v_shelf(:,:) = 0.0
    vol0 = 0.0
    do j=G%jsc,G%jec ; do i=G%isc,G%iec
      vol0 = vol0 + D%ISS%h_shelf(i,j)*D%ISS%area_shelf_h(i,j) * fx%US%Z_to_m*fx%US%L_to_m**2
    enddo ; enddo
    Time = set_time(0)
    call ice_shelf_advect(D%dCS, D%ISS, G, 1.0e4*fx%US%s_to_T, Time, .false.)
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

end module MOM_ice_shelf_dynamics_tests
