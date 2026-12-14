! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the options of the split-explicit barotropic solver that the main tests of the solver do not reach.
!!
!! The tests use the setup of MOM_barotropic_tests and have the properties that follow from the equations:
!!  - A linear wave drag changes a uniform flow by a factor of H/(H + r dt) in each barotropic step, and the
!!    acceleration that is returned for the baroclinic solver is the time-mean of the drag.
!!  - A wind stress accelerates a column uniformly by the stress over the mass of the column, which is the
!!    mass at rest unless BT_NONLIN_STRESS uses the mass with the sea surface height.
!!  - A bound on the correction to the mass source limits it to the volume that the flow with the largest CFL
!!    number can remove from the cell, which is 4 D CFL in the interior of the domain and 3 D CFL next to a wall.
!!  - The different older answers, wide halos and the debugging output do not change a standing wave
!!    beyond round-off, and the open boundary conditions keep the properties they have in the main tests when
!!    the potential vorticity is found from the interior points at the boundary.
!!  - A Flather boundary lets an excess of the sea surface height leave the domain.
module MOM_barotropic_options_tests

use MOM_barotropic, only : bt_mass_source
use MOM_barotropic_tests, only : bt_state, init_bt, start_bt, set_eta, step_bt, end_bt, build_bt_obc, free_bt_obc
use MOM_barotropic_tests, only : fill_BT_cont, obc_specified, obc_rest, standing_wave, area_sum, eta_ref
use MOM_barotropic_tests, only : average_with_filter, dt_s, dtbt_s, amp_m
use MOM_test_fixture, only : test_fixture_type
use MOM_testdrive_utils, only : check, check_real
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

#include <MOM_memory.h>

public :: collect_tests

contains

!> Collect the tests of the options of the barotropic solver
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("linear wave drag decays a uniform flow", test_linear_drag), &
    new_unittest("wind stress accelerates the column", test_wind_stress), &
    new_unittest("bounds on the mass source follow the CFL limit", test_corr_bound), &
    new_unittest("standing wave with other answer dates and halos", test_wave_variants), &
    new_unittest("open boundaries with the interior potential vorticity", test_obc_variants), &
    new_unittest("Flather boundaries let an excess of sea surface height leave", test_flather_outflow), &
    new_unittest("diagnostic accelerations of the thickness and drag", test_adp_fields) ]
end subroutine collect_tests

!> Set up a barotropic solver for an initial uniform zonal flow, with options and no other forcing.  The state is
!! at rest unless a velocity is given.
subroutine setup_uniform(fx, st, name, extra, u_mks)
  type(test_fixture_type), target, intent(inout) :: fx !< The model setup
  type(bt_state),          intent(inout) :: st   !< The state, which is initialized here
  character(len=*),        intent(in)    :: name !< A name for the test
  character(len=*),        intent(in)    :: extra(:) !< Lines of MOM_input text for the test
  real,                    intent(in)    :: u_mks !< The initial zonal velocity [m s-1]
  ! Local variables
  character(len=60), allocatable :: lines(:)
  integer :: k

  allocate(lines(size(extra)+4))
  lines(1:4) = [character(len=60) :: 'USE_BT_CONT_TYPE = False', 'BT_THICK_SCHEME = ARITHMETIC', 'DTBT = 300.0', &
                'DT_BT_FILTER = 0.0']
  lines(5:) = extra
  call init_bt(fx, st, name, lines)
  call start_bt(fx, st)
  do k=1,fx%GV%ke
    st%u(:,:,k) = u_mks * fx%US%m_s_to_L_T ; st%Ucor(:,:,k) = u_mks * fx%US%m_s_to_L_T
  enddo
  call set_eta(fx, st, 0)
  deallocate(lines)
end subroutine setup_uniform

!> A linear drag rate r with the depth D changes a uniform velocity by the factor D / (D + r dt) in every barotropic
!! step, and the layers are given the time-mean of the drag acceleration -u r / D.
subroutine test_linear_drag(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(test_fixture_type), target :: fx ! The model setup
  type(bt_state) :: st ! The barotropic solver and its state
  real :: r_mks ! The drag piston velocity [m s-1]
  real :: Dh ! The depth of the fluid at rest [H ~> m or kg m-2]
  real :: q ! The fraction of the velocity that remains in a barotropic step [nondim]
  real :: dtbt ! The barotropic time step [T ~> s]
  real :: ubtav_exp, lwd_exp ! The expected time-mean velocity [L T-1 ~> m s-1] and drag [L T-2 ~> m s-2]
  real :: u_n, wsum ! The velocity [L T-1 ~> m s-1] and the sum of the weights [nondim]
  real :: u0 ! The initial velocity [L T-1 ~> m s-1]
  integer :: n, nstep, i, j, is, ie, js, je

  call setup_uniform(fx, st, "bt_linear_drag", [character(len=60) :: 'BT_LINEAR_WAVE_DRAG = True', &
                     'BT_PROJECT_VELOCITY = True', 'BEBT = 0.2'], 0.1)
  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
  r_mks = 0.3
  ! The drag is a piston velocity, in the units of a thickness over a time.
  st%CS%lin_drag_u(:,:) = r_mks * fx%GV%m_to_H * fx%US%T_to_s
  st%CS%lin_drag_v(:,:) = r_mks * fx%GV%m_to_H * fx%US%T_to_s
  allocate(st%ADp%bt_lwd_u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed), source=0.0)
  allocate(st%ADp%bt_lwd_v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB), source=0.0)
  call step_bt(fx, st, averaging=.true.)

  Dh = fx%G%bathyT(is,js) * fx%GV%Z_to_H
  nstep = nint(dt_s / dtbt_s) ; dtbt = dtbt_s * fx%US%s_to_T
  q = Dh / (Dh + r_mks * fx%GV%m_to_H * fx%US%T_to_s * dtbt)
  u0 = 0.1 * fx%US%m_s_to_L_T
  call average_with_filter(nstep, dtbt, 0.0, 0.0, q, 0.2, ubtav_exp, u_init=u0)
  ! Without a filter, the velocities after all of the steps have the same weight in the average of the drag.
  lwd_exp = 0.0 ; wsum = 0.0 ; u_n = u0
  do n=1,nstep
    u_n = q * u_n
    lwd_exp = lwd_exp - u_n * (r_mks * fx%GV%m_to_H * fx%US%T_to_s / Dh)
    wsum = wsum + 1.0
  enddo
  lwd_exp = lwd_exp / wsum
  call check(error, q < 0.99, "the drag is substantial", more="decay factor")
  do j=js,je ; do i=is-1,ie
    call check_real(error, st%CS%ubtav(i,j) * fx%US%L_T_to_m_s, ubtav_exp * fx%US%L_T_to_m_s, rel=.true., &
                    thr=1.0e-10, more="time-mean velocity of a flow with linear drag")
    call check_real(error, st%ADp%bt_lwd_u(i,j) * fx%US%L_T2_to_m_s2, lwd_exp * fx%US%L_T2_to_m_s2, rel=.true., &
                    thr=1.0e-10, more="stored drag acceleration of a flow with linear drag")
  enddo ; enddo
  call check_real(error, maxval(abs(st%ADp%bt_lwd_v(is:ie,js:je-1))), 0.0, more="no drag of a flow with no v")
  call check_real(error, maxval(abs(st%eta_out(is:ie,js:je) - eta_ref(fx))), 0.0, &
                  thr=1.0e-13*(1.0 + abs(eta_ref(fx))), more="a uniform zonal flow leaves the height flat")
  deallocate(st%ADp%bt_lwd_u, st%ADp%bt_lwd_v)
  call end_bt(fx, st)
end subroutine test_linear_drag

!> A uniform wind stress accelerates a uniform column by the stress over the mass of the column.
subroutine test_wind_stress(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(test_fixture_type), target :: fx ! The model setup
  type(bt_state) :: st ! The barotropic solver and its state
  real :: Htot ! The thickness or mass used to convert the stress to an acceleration [H ~> m or kg m-2]
  real :: a, usum ! The acceleration [L T-2 ~> m s-2] and the time-mean velocity [L T-1 ~> m s-1]
  integer :: is, js, mode
  character(len=60) :: nl

  do mode=1,2
    nl = 'BT_NONLIN_STRESS = False' ; if (mode == 2) nl = 'BT_NONLIN_STRESS = True'
    call setup_uniform(fx, st, "bt_wind_stress", [character(len=60) :: nl, 'BT_PROJECT_VELOCITY = True', &
                       'BEBT = 0.2'], 0.0)
    is = fx%G%isc ; js = fx%G%jsc
    call set_eta(fx, st, 3)
    st%forces%taux(:,:) = 0.1 * fx%US%Pa_to_RLZ_T2
    call step_bt(fx, st)
    if (mode == 1) then
      Htot = fx%G%bathyT(is,js) * fx%GV%Z_to_H
      if (.not.fx%GV%Boussinesq) Htot = fx%G%bathyT(is,js) * (st%CS%Rho_BT_lin * fx%GV%RZ_to_H)
    else
      ! The column has the thickness that includes the sea surface height of 0.5 m.
      Htot = fx%G%bathyT(is,js) * fx%GV%Z_to_H + 0.5 * fx%GV%m_to_H
      if (.not.fx%GV%Boussinesq) Htot = st%eta(is,js)
    endif
    a = 0.1 * fx%US%Pa_to_RLZ_T2 * fx%GV%RZ_to_H / Htot
    call average_with_filter(nint(dt_s / dtbt_s), dtbt_s * fx%US%s_to_T, 0.0, a, 1.0, 0.2, usum)
    call check_real(error, st%CS%ubtav(is,js+2) * fx%US%L_T_to_m_s, usum * fx%US%L_T_to_m_s, rel=.true., &
                    thr=1.0e-10, more="time-mean velocity of a column accelerated by a wind stress")
    call check_real(error, st%CS%ubtav(is+4,js+1) / st%CS%ubtav(is,js+2), 1.0, thr=1.0e-12, &
                    more="uniform velocity of a uniform wind stress")
    call end_bt(fx, st)
  enddo
end subroutine test_wind_stress

!> The correction to the mass source, which is limited to what the flow with a given CFL number could carry out of
!! the cell, whether the transports are integrated in time or not.
subroutine test_corr_bound(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(test_fixture_type), target :: fx ! The model setup
  type(bt_state) :: st ! The barotropic solver and its state
  real :: Dh, bound ! The depth [H ~> m or kg m-2] and the limit on the correction in the interior [H ~> m or kg m-2]
  integer :: is, ie, js, je, k, mode
  character(len=60) :: integ

  do mode=1,2
    integ = 'INTEGRAL_BT_CONTINUITY = False' ; if (mode == 2) integ = 'INTEGRAL_BT_CONTINUITY = True'
    call init_bt(fx, st, "bt_corr_bound", [character(len=60) :: 'USE_BT_CONT_TYPE = True', &
                 'BT_THICK_SCHEME = FROM_BT_CONT', integ, 'BOUND_BT_CORRECTION = True', &
                 'BT_CONT_CORR_BOUNDS = True', 'MAXCFL_BT_CONT = 1.0e-4', 'DT_BT_FILTER = 0.0', 'DTBT = 300.0'])
    call start_bt(fx, st)
    is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
    call fill_BT_cont(fx, st, .false.)
    call set_eta(fx, st, 0)
    Dh = fx%G%bathyT(is,js) * fx%GV%Z_to_H
    do k=1,fx%GV%ke ; st%h(:,:,k) = (Dh + 0.7 * fx%GV%m_to_H) / real(fx%GV%ke) ; enddo
    call bt_mass_source(st%h, st%eta, .true., fx%G, fx%GV, st%CS)
    call check_real(error, st%CS%eta_cor(is+1,js+1) * fx%GV%H_to_m, 0.7, rel=.true., thr=1.0e-10, &
                    more="correction before the bound")
    call step_bt(fx, st)
    ! The four faces of an interior cell pass a velocity of CFL dx / dt each, so the limit is 4 D CFL, and a cell
    ! next to a wall has three open faces.
    bound = 4.0 * Dh * 1.0e-4
    call check_real(error, st%CS%eta_cor(is+1,js+2) / bound, 1.0, thr=1.0e-10, &
                    more="correction is limited by the flow out of the four faces")
    call check_real(error, st%CS%eta_cor(is+1,js) / (0.75*bound), 1.0, thr=1.0e-10, &
                    more="correction is limited by the flow out of the three open faces")
    call check_real(error, st%CS%eta_cor(is+1,je) / (0.75*bound), 1.0, thr=1.0e-10, &
                    more="correction is limited by the flow out of the three open faces in the north")
    ! A sink is limited to the mass that is in the cell.
    st%CS%eta_cor(:,:) = -1200.0 * fx%GV%m_to_H
    call step_bt(fx, st)
    call check_real(error, st%CS%eta_cor(is+1,js+2) / (-Dh), 1.0, thr=1.0e-10, &
                    more="a sink is limited to the mass in the cell")
    call end_bt(fx, st)
  enddo
end subroutine test_corr_bound

!> A standing wave with options that give the same wave, to round-off, as the defaults.
subroutine test_wave_variants(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  ! The older answers use another normalization of the time-means, and the wide halos with a small stencil
  ! use more of the halos in the solver.
  call standing_wave(error, "bt_wave_old", [character(len=60) :: 'BAROTROPIC_ANSWER_DATE = 20180101', &
                     'BT_PROJECT_VELOCITY = False'], 0.2, .false., .true., tol=1.0e-9)
  call standing_wave(error, "bt_wave_bthalo", [character(len=60) :: 'DT_BT_FILTER = 0.0', 'BTHALO = 6', &
                     'BT_WIDE_HALO_MIN_STENCIL = 2', 'BT_PROJECT_VELOCITY = False'], 0.2, .false., .false.)
  call standing_wave(error, "bt_wave_debug", [character(len=60) :: 'DT_BT_FILTER = 0.0', 'DEBUG = True', &
                     'DEBUG_BT = True', 'DEBUG_BT_WIDE_HALOS = True', 'BT_PROJECT_VELOCITY = False'], &
                     0.2, .false., .false.)
  call standing_wave(error, "bt_wave_src_filter", [character(len=60) :: 'INTEGRAL_BT_CONTINUITY = True', &
                     'BT_ADJUST_SRC_FOR_FILTER = True', 'BT_PROJECT_VELOCITY = False'], 0.2, .false., .true., 1)
  call standing_wave(error, "bt_wave_limit", [character(len=60) :: 'INTEGRAL_BT_CONTINUITY = True', &
                     'BT_LIMIT_INTEGRAL_TRANSPORT = True', 'DT_BT_FILTER = 0.0', 'BT_PROJECT_VELOCITY = False'], &
                     0.2, .false., .false., 1)
  call standing_wave(error, "bt_wave_bracket", [character(len=60) :: 'BT_USE_OLD_CORIOLIS_BRACKET_BUG = True', &
                     'DT_BT_FILTER = 0.0', 'BT_PROJECT_VELOCITY = False'], 0.2, .false., .false.)
  call standing_wave(error, "bt_wave_strong", [character(len=60) :: 'BT_STRONG_DRAG = True', &
                     'DT_BT_FILTER = 0.0', 'BT_PROJECT_VELOCITY = False'], 0.2, .false., .false.)
  ! A velocity underflow limit that is far below the velocities, the mask on the pressure force diagnostics, the
  ! unnormalized weights of the viscous remnants (which are one in a flow without drag) and the stronger drag with its
  ! rescaling of the accelerations leave the wave unchanged.
  call standing_wave(error, "bt_wave_invariant", [character(len=60) :: 'DT_BT_FILTER = 0.0', &
                     'VEL_UNDERFLOW = 1.0e-30', 'MASK_COASTAL_PRESSURE_FORCE = True', &
                     'VISC_REM_BT_WEIGHT_BUG = True', 'BT_PROJECT_VELOCITY = False'], 0.2, .false., .false.)
  call standing_wave(error, "bt_wave_rescale_drag", [character(len=60) :: 'BT_STRONG_DRAG = True', &
                     'RESCALE_STRONG_DRAG = True', 'DT_BT_FILTER = 0.0', 'BT_PROJECT_VELOCITY = False'], &
                     0.2, .false., .false.)
end subroutine test_wave_variants

!> Open boundaries with potential vorticity that is found from the points inside of the boundary.
subroutine test_obc_variants(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  character(len=60) :: opts(4)

  opts = [character(len=60) :: 'OBC_PROJECTION_BUG = False', 'LINEARIZED_BT_CORIOLIS = False', &
          'NONLIN_BT_COR_INDEX_BUG = False', 'BT_PROJECT_VELOCITY = False']
  call obc_specified(error, "bt_obc_pv_u", 1, [character(len=60) :: 'USE_BT_CONT_TYPE = False', &
                     'BT_THICK_SCHEME = ARITHMETIC', opts], 0)
  call obc_specified(error, "bt_obc_pv_v", 2, [character(len=60) :: 'USE_BT_CONT_TYPE = False', &
                     'BT_THICK_SCHEME = ARITHMETIC', opts], 0)
  call obc_rest(error, "bt_obc_pv_flather_u", 3, [character(len=60) :: 'USE_BT_CONT_TYPE = False', &
                'BT_THICK_SCHEME = ARITHMETIC', 'DTBT = 300.0', opts], 0)
  call obc_rest(error, "bt_obc_pv_flather_v", 4, [character(len=60) :: 'USE_BT_CONT_TYPE = False', &
                'BT_THICK_SCHEME = ARITHMETIC', 'DTBT = 300.0', opts], 0)
  call obc_rest(error, "bt_obc_flather_v_cont", 4, [character(len=60) :: 'USE_BT_CONT_TYPE = True', &
                'BT_THICK_SCHEME = FROM_BT_CONT', 'DTBT = 300.0'], 1)
  call obc_rest(error, "bt_obc_flather_u_int", 3, [character(len=60) :: 'USE_BT_CONT_TYPE = True', &
                'BT_THICK_SCHEME = FROM_BT_CONT', 'INTEGRAL_BT_CONTINUITY = True', 'DTBT = 300.0'], 1)
  call obc_rest(error, "bt_obc_flather_v_int", 4, [character(len=60) :: 'USE_BT_CONT_TYPE = True', &
                'BT_THICK_SCHEME = FROM_BT_CONT', 'INTEGRAL_BT_CONTINUITY = True', 'DTBT = 300.0'], 1)
  ! Weights of the edge values of the gravitational acceleration at the boundaries do not change what a fluid at rest
  ! or the transports of specified boundaries do.
  call obc_rest(error, "bt_obc_gtot_u", 3, [character(len=60) :: 'USE_BT_CONT_TYPE = False', &
                'BT_THICK_SCHEME = ARITHMETIC', 'DTBT = 300.0', 'OBC_GTOT_EDGE_WEIGHTS = True'], 0)
  call obc_rest(error, "bt_obc_gtot_v", 4, [character(len=60) :: 'USE_BT_CONT_TYPE = False', &
                'BT_THICK_SCHEME = ARITHMETIC', 'DTBT = 300.0', 'OBC_GTOT_EDGE_WEIGHTS = True'], 0)
  call obc_specified(error, "bt_obc_gtot_su", 1, [character(len=60) :: 'USE_BT_CONT_TYPE = False', &
                     'BT_THICK_SCHEME = ARITHMETIC', 'OBC_GTOT_EDGE_WEIGHTS = True'], 0)
  call obc_specified(error, "bt_obc_gtot_sv", 2, [character(len=60) :: 'USE_BT_CONT_TYPE = False', &
                     'BT_THICK_SCHEME = ARITHMETIC', 'OBC_GTOT_EDGE_WEIGHTS = True'], 0)
  ! Flather boundaries on the western and southern sides, with the debugging output of the boundary arrays.
  call obc_rest(error, "bt_obc_flather_w", 5, [character(len=60) :: 'USE_BT_CONT_TYPE = False', &
                'BT_THICK_SCHEME = ARITHMETIC', 'DTBT = 300.0', 'DEBUG = True', 'DEBUG_BT = True'], 0)
  call obc_rest(error, "bt_obc_flather_s", 6, [character(len=60) :: 'USE_BT_CONT_TYPE = False', &
                'BT_THICK_SCHEME = ARITHMETIC', 'DTBT = 300.0', 'DEBUG = True', 'DEBUG_BT = True'], 0)
  call obc_rest(error, "bt_obc_flather_w_int", 5, [character(len=60) :: 'USE_BT_CONT_TYPE = True', &
                'BT_THICK_SCHEME = FROM_BT_CONT', 'INTEGRAL_BT_CONTINUITY = True', 'DTBT = 300.0'], 1)
  call obc_rest(error, "bt_obc_flather_s_int", 6, [character(len=60) :: 'USE_BT_CONT_TYPE = True', &
                'BT_THICK_SCHEME = FROM_BT_CONT', 'INTEGRAL_BT_CONTINUITY = True', 'DTBT = 300.0'], 1)
  call obc_rest(error, "bt_obc_flather_w_cont", 5, [character(len=60) :: 'USE_BT_CONT_TYPE = True', &
                'BT_THICK_SCHEME = FROM_BT_CONT', 'DTBT = 300.0'], 1)
  call obc_rest(error, "bt_obc_flather_s_cont", 6, [character(len=60) :: 'USE_BT_CONT_TYPE = True', &
                'BT_THICK_SCHEME = FROM_BT_CONT', 'DTBT = 300.0'], 1)
end subroutine test_obc_variants

!> A sea surface height that is higher than the exterior of Flather boundaries, which has a height of 0, makes the
!! water leave the domain through them, so the volume decreases and the transport at the boundary is outward.
subroutine test_flather_outflow(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(test_fixture_type), target :: fx ! The model setup
  type(bt_state) :: st ! The barotropic solver and its state
  real :: vol ! The change in volume [m3]
  integer :: is, js, kind

  do kind=3,6
    call init_bt(fx, st, "bt_flather_out", [character(len=60) :: 'USE_BT_CONT_TYPE = False', &
                 'BT_THICK_SCHEME = ARITHMETIC', 'DTBT = 300.0', 'DT_BT_FILTER = 0.0', 'BT_PROJECT_VELOCITY = False'])
    call build_bt_obc(fx, st, kind)
    call start_bt(fx, st)
    is = fx%G%isc ; js = fx%G%jsc
    call set_eta(fx, st, 3)
    call step_bt(fx, st)
    vol = area_sum(fx%G, st%eta_out - st%eta) * fx%GV%H_to_m * fx%US%L_to_m**2
    call check(error, vol < 0.0, "volume leaves through the Flather boundary", more="volume change is negative")
    select case (kind)
      case (3) ; call check(error, st%uhbtav(is+2,js+1) > 0.0, "transport is outward at the eastern Flather " &
                            //"boundary", more="eastern outflow")
      case (4) ; call check(error, st%vhbtav(is+1,js+1) > 0.0, "transport is outward at the northern Flather " &
                            //"boundary", more="northern outflow")
      case (5) ; call check(error, st%uhbtav(is+5,js+1) < 0.0, "transport is outward at the western Flather " &
                            //"boundary", more="western outflow")
      case default ; call check(error, st%vhbtav(is+1,js+3) < 0.0, "transport is outward at the southern Flather " &
                            //"boundary", more="southern outflow")
    end select
    call free_bt_obc(st)
    nullify(st%OBC)
    call end_bt(fx, st)
  enddo
end subroutine test_flather_outflow

!> The layer thicknesses at velocity points from the BT_cont_type are passed to the baroclinic solver.
subroutine test_adp_fields(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(test_fixture_type), target :: fx ! The model setup
  type(bt_state) :: st ! The barotropic solver and its state
  integer :: is, ie, js, je, k

  call init_bt(fx, st, "bt_adp_hu", [character(len=60) :: 'USE_BT_CONT_TYPE = True', &
               'BT_THICK_SCHEME = FROM_BT_CONT', 'DTBT = 300.0'])
  call start_bt(fx, st)
  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
  call fill_BT_cont(fx, st, .false.)
  allocate(st%ADp%diag_hu(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,fx%GV%ke), source=0.0)
  allocate(st%ADp%diag_hv(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,fx%GV%ke), source=0.0)
  call set_eta(fx, st, 0)
  call step_bt(fx, st)
  do k=1,fx%GV%ke
    call check_real(error, st%ADp%diag_hu(is,js+1,k), fx%G%bathyT(is,js) * fx%GV%Z_to_H / real(fx%GV%ke), &
                    rel=.true., thr=1.0e-12, more="layer thickness at u points from the BT_cont_type")
    call check_real(error, st%ADp%diag_hv(is+1,js+1,k), st%BT_cont%h_v(is+1,js+1,k), rel=.true., thr=1.0e-12, &
                    more="layer thickness at v points from the BT_cont_type")
  enddo
  deallocate(st%ADp%diag_hu, st%ADp%diag_hv)
  call end_bt(fx, st)
end subroutine test_adp_fields

end module MOM_barotropic_options_tests
