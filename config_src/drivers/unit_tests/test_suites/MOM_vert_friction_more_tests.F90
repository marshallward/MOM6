! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Further tests of the vertical viscosity: mixing of the Eulerian current together with the Stokes drift, the
!! original limit on the coupling coefficients of the older answer dates, the velocity accelerations that are
!! diagnosed and that underflow to zero, the truncation of fast flows in the positive direction while the columns are
!! written out, the open boundary velocities that are imposed after the implicit solve, and the depth over which
!! a direct wind stress is spread when there is a bulk mixed layer.
!!
!! As in MOM_vert_friction_tests, the expected values come from a separate solution in MKS units of the implicit
!! system for the velocities in a column, which is found with ref_solve.
module MOM_vert_friction_more_tests

use MOM_open_boundary, only : ocean_OBC_type, OBC_segment_type
use MOM_test_fixture, only : test_fixture_type
use MOM_testdrive_utils, only : check, check_real, remove_files
use MOM_time_manager, only : set_calendar_type, NOLEAP
use MOM_verticalGrid, only : verticalGrid_type
use MOM_vert_friction, only : vertvisc, vertvisc_coef, vertvisc_limit_vel
use MOM_vert_friction_tests, only : vf_state, vf_setup, vf_finish, vf_fill, vf_coef, vf_run, vf_set_a
use MOM_vert_friction_tests, only : ref_solve, rho_ref, lotw_ref, absf_u, absf_v
use MOM_wave_interface, only : wave_parameters_CS
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

real, parameter :: dt_s = 600.0    !< The time step of the viscosity calculation [s]

contains

!> Collect the tests of the vertical viscosity
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("mixing of the Eulerian current and the Stokes drift", test_stokes), &
    new_unittest("original limit on the coupling coefficients", test_old_answers), &
    new_unittest("accelerations that underflow are set to zero", test_accel_underflow), &
    new_unittest("truncation of fast positive flows with the columns written", test_trunc_positive), &
    new_unittest("specified open boundary velocities are imposed", test_obc_specified), &
    new_unittest("direct stress depth with a bulk mixed layer", test_direct_nkml), &
    new_unittest("nonlocal stress velocities are solved without the Stokes drift", test_fpmix_solve), &
    new_unittest("friction velocity at open boundaries in the mixed layer coupling", test_obc_ustar), &
    new_unittest("thicknesses under ice shelves with open boundaries and harmonic viscosity", test_shelf_obc) ]
end subroutine collect_tests

!> Test that with STOKES_MIXING_COMBINED the viscous solution is applied to the sum of the Eulerian velocity and the
!! Stokes drift, from which the Stokes drift is removed again afterwards
subroutine test_stokes(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(vf_state) :: st
  type(wave_parameters_CS), pointer :: Waves => NULL()
  real :: hm(5), am(6), rm(5), uo(5), vo(5), usx(5), usy(5), un(5), vn(5), F0
  integer :: k

  hm = [50., 120., 300., 10., 80.] ; am = [0., 3.0e-3, 1.0e-3, 5.0e-3, 2.0e-4, 4.0e-3] ; rm = 0.0
  uo = [0.1, -0.2, 0.3, 0.05, -0.4] ; vo = [-0.3, 0.2, 0.1, -0.1, 0.25]
  usx = [0.20, 0.10, 0.02, 0.0, 0.0] ; usy = [-0.05, -0.04, 0.03, 0.01, 0.0]
  call vf_setup(fx, st, "vfm_stokes", [ character(len=60) :: 'KV = 1.0e-3' ])
  call vf_fill(fx, st, hm, uo, vo)
  call vf_set_a(fx, st, hm, am)
  st%CS%StokesMixing = .true.
  allocate(Waves)
  allocate(Waves%Us_x(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,5), Waves%Us_y(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,5))
  do k=1,5
    Waves%Us_x(:,:,k) = usx(k) * fx%US%m_s_to_L_T ; Waves%Us_y(:,:,k) = usy(k) * fx%US%m_s_to_L_T
  enddo
  call vertvisc(st%u, st%v, st%h, st%forces, st%visc, dt_s*fx%US%s_to_T, st%OBC, st%ADp, st%CDp, fx%G, fx%GV, &
                fx%US, st%CS, Waves=Waves)
  F0 = 0.0
  call ref_solve(hm, am, rm, dt_s, F0, uo + usx, un) ; un = un - usx
  call ref_solve(hm, am, rm, dt_s, F0, vo + usy, vn) ; vn = vn - usy
  call check_real(error, dev_u(fx, st, un), 0.0, thr=1.0e-11, &
                  more="u is the solution for the Lagrangian current minus Stokes")
  call check_real(error, dev_v(fx, st, vn), 0.0, thr=1.0e-11, &
                  more="v is the solution for the Lagrangian current minus Stokes")
  ! The solution without the Stokes drift is a different one, so the two are distinguishable.
  call ref_solve(hm, am, rm, dt_s, F0, uo, un)
  call check(error, dev_u(fx, st, un) > 1.0e-4, .true., more="the Stokes drift changes the result of the solve")
  deallocate(Waves)
  call vf_finish(fx, st)
end subroutine test_stokes

!> The largest difference between the zonal velocities at the open u-points and the profile uexp, in MKS units [m s-1]
real function dev_u(fx, st, uexp)
  type(test_fixture_type), intent(in) :: fx      !< The model setup
  type(vf_state),          intent(in) :: st      !< The state
  real,                    intent(in) :: uexp(:) !< The expected velocity in each layer [m s-1]
  integer :: i, j, k

  dev_u = 0.0
  do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%IscB,fx%G%IecB
    if (fx%G%mask2dCu(i,j) > 0.5) dev_u = max(dev_u, abs(st%u(i,j,k)*fx%US%L_T_to_m_s - uexp(k)))
  enddo ; enddo ; enddo
end function dev_u

!> The largest difference between the meridional velocities at the open v-points and the profile vexp, in MKS units
!! [m s-1]
real function dev_v(fx, st, vexp)
  type(test_fixture_type), intent(in) :: fx      !< The model setup
  type(vf_state),          intent(in) :: st      !< The state
  real,                    intent(in) :: vexp(:) !< The expected velocity in each layer [m s-1]
  integer :: i, j, k

  dev_v = 0.0
  do k=1,fx%GV%ke ; do j=fx%G%JscB,fx%G%JecB ; do i=fx%G%isc,fx%G%iec
    if (fx%G%mask2dCv(i,j) > 0.5) dev_v = max(dev_v, abs(st%v(i,j,k)*fx%US%L_T_to_m_s - vexp(k)))
  enddo ; enddo ; enddo
end function dev_v

!> Test that with a VERT_FRICTION_ANSWER_DATE before 20190101 the coupling coefficients are limited to a maximum
!! value, so that a very large viscosity gives a(K) = Kv / (h + 1e-10 dt Kv)
subroutine test_old_answers(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(vf_state) :: st
  real :: kv, h_half, a_bot_old, a_bot_new, a_int, a_old
  integer :: k
  real, parameter :: hm = 200.0 ! The layer thickness [m]

  kv = 1.0e9
  ! The older answer dates limit a(K) to 1e10 m per time step, a coupling that approaches 1/(1e-10 dt) = 1.67e7 m s-1
  ! for dt = 600 s, and only the bottom coupling of the bulk of the column has a closed form to compare with.
  call vf_setup(fx, st, "vfm_old", [ character(len=60) :: 'KV = 1.0e9', 'VERT_FRICTION_ANSWER_DATE = 20180101' ])
  call check(error, st%CS%answer_date >= 20230701, .not.fx%GV%Boussinesq, &
             more="non-Boussinesq runs use a recent answer date")
  call vf_fill(fx, st, [(hm, k=1,5)], [(0.0, k=1,5)], [(0.0, k=1,5)])
  call vf_coef(fx, st, dt_s)
  ! The interior coupling is Kv / (h + I_amax Kv) with I_amax = 1e-10 dt, in m.
  a_old = kv / (hm + 1.0e-10 * dt_s * kv)
  a_int = st%CS%a_u(fx%G%isc,fx%G%jsc,3) * (fx%US%s_to_T / fx%GV%m_to_H)
  if (.not.fx%GV%Boussinesq) a_old = kv / hm ! The non-Boussinesq model does not limit the coupling.
  call check_real(error, a_int, a_old, rel=.true., thr=1.0e-9, more="limited interior coupling for the old answers")
  a_bot_old = st%CS%a_u(fx%G%isc,fx%G%jsc,6) * (fx%US%s_to_T / fx%GV%m_to_H)
  h_half = 0.5 * hm
  a_old = kv / (h_half + 1.0e-10 * dt_s * kv) ; if (.not.fx%GV%Boussinesq) a_old = kv / h_half
  call check_real(error, a_bot_old, a_old, rel=.true., thr=1.0e-9, more="limited bottom coupling for the old answers")
  call vf_finish(fx, st)

  call vf_setup(fx, st, "vfm_new", [ character(len=60) :: 'KV = 1.0e9', 'VERT_FRICTION_ANSWER_DATE = 20240101' ])
  call vf_fill(fx, st, [(hm, k=1,5)], [(0.0, k=1,5)], [(0.0, k=1,5)])
  call vf_coef(fx, st, dt_s)
  a_bot_new = st%CS%a_u(fx%G%isc,fx%G%jsc,6) * (fx%US%s_to_T / fx%GV%m_to_H)
  call check_real(error, a_bot_new, kv / h_half, rel=.true., thr=1.0e-9, more="unlimited bottom coupling")
  call check(error, a_bot_new > 1.5 * a_bot_old, fx%GV%Boussinesq, &
             more="the limit lowers the coupling of the old answers")
  call vf_finish(fx, st)
end subroutine test_old_answers

!> Test the diagnosed accelerations of the viscosity, which are zero where they are smaller than the underflow
!! velocity divided by the time step
subroutine test_accel_underflow(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(vf_state) :: st
  real :: hm(5), am(6), rm(5), uo(5), vo(5), un(5), vn(5), du_exp(5), dv_exp(5), F0, du_dt(5), dv_dt(5)
  integer :: k, i, j
  real, parameter :: vel_uf = 1.0e-6 ! The underflow velocity [m s-1]

  hm = [100., 100., 100., 100., 100.] ; am = [0., 1.0e-12, 3.0e-3, 2.0e-3, 1.0e-3, 0.0] ; rm = 0.0
  uo = [0.1, 0.1 + 1.0e-3, 0.3, 0.05, -0.4] ; vo = [-0.3, -0.3 + 1.0e-3, 0.1, -0.1, 0.25]
  call vf_setup(fx, st, "vfm_accel", [ character(len=60) :: 'KV = 1.0e-3', 'VEL_UNDERFLOW = 1.0e-6' ])
  i = fx%G%isc ; j = fx%G%jsc
  allocate(st%ADp%du_dt_visc(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,5), source=0.0)
  allocate(st%ADp%dv_dt_visc(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,5), source=0.0)
  call vf_fill(fx, st, hm, uo, vo)
  call vf_set_a(fx, st, hm, am)
  call vf_run(fx, st, dt_s)
  F0 = 0.0
  call ref_solve(hm, am, rm, dt_s, F0, uo, un)
  call ref_solve(hm, am, rm, dt_s, F0, vo, vn)
  du_exp = (un - uo) / dt_s ; dv_exp = (vn - vo) / dt_s
  ! The first two layers are coupled only by a(2) = 1e-12 m s-1 over the time step: the changes are of 1e-9 m s-1 which
  ! is less than the underflow velocity, and they are then set to zero.
  call check(error, abs(un(1) - uo(1)) < vel_uf, .true., more="the change of the top layer is below the underflow")
  du_exp(1) = 0.0 ; dv_exp(1) = 0.0
  if (abs(un(2) - uo(2)) < vel_uf) du_exp(2) = 0.0
  if (abs(vn(2) - vo(2)) < vel_uf) dv_exp(2) = 0.0
  call check(error, abs(du_exp(3)) > 1.0e-9, .true., more="the third layer is accelerated")
  do k=1,5
    du_dt(k) = st%ADp%du_dt_visc(i,j,k) * fx%US%L_T2_to_m_s2
    dv_dt(k) = st%ADp%dv_dt_visc(i,j,k) * fx%US%L_T2_to_m_s2
  enddo
  call check_real(error, maxval(abs(du_dt - du_exp)) / maxval(abs(du_exp)), 0.0, thr=1.0e-9, &
                  more="du_dt_visc is the change over the time step, with underflow set to zero")
  call check_real(error, maxval(abs(dv_dt - dv_exp)) / maxval(abs(dv_exp)), 0.0, thr=1.0e-9, &
                  more="dv_dt_visc is the change over the time step, with underflow set to zero")
  call check_real(error, du_dt(1), 0.0, thr=0.0, more="the top layer acceleration is exactly zero")
  call vf_finish(fx, st)
end subroutine test_accel_underflow

!> Test that velocities that are faster than the CFL limit in the positive direction are truncated when the columns
!! are being written to files, as when they are not
subroutine test_trunc_positive(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(vf_state) :: st
  real :: up(5), ue(5), vmax, vt
  integer :: i, j, k, n_open
  real, parameter :: dt_long = 1000.0

  call remove_files([character(len=40) :: 'vfm_trunc_u.txt', 'vfm_trunc_v.txt'])
  call set_calendar_type(NOLEAP)
  call vf_setup(fx, st, "vfm_tpos", [ character(len=60) :: 'KV = 1.0e-3', 'CFL_TRUNCATE = 0.5', 'CFL_REPORT = 0.4', &
                'U_TRUNC_FILE = vfm_trunc_u.txt', 'V_TRUNC_FILE = vfm_trunc_v.txt' ], accel=.true.)
  vmax = 0.5 * (fx%G%areaT(fx%G%isc,fx%G%jsc) / fx%G%dy_Cu(fx%G%isc,fx%G%jsc)) * fx%US%L_to_m / dt_long
  vt = 0.9 * vmax
  up = [10.0, 100.0, 30.0, 1.0e-3, 80.0]
  call vf_fill(fx, st, [(200.0, k=1,5)], up, up)
  call vf_coef(fx, st, dt_long)
  call vertvisc_limit_vel(st%u, st%v, st%h, st%ADp, st%CDp, st%forces, st%visc, dt_long*fx%US%s_to_T, fx%G, fx%GV, &
                          fx%US, st%CS)
  ue = [10.0, vt, 30.0, 1.0e-3, vt]
  call check_real(error, dev_u(fx, st, ue), 0.0, thr=1.0e-9, more="u above the limit is set to 0.9 of the limit")
  call check_real(error, dev_v(fx, st, ue), 0.0, thr=1.0e-9, more="v above the limit is set to 0.9 of the limit")
  n_open = 0
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    if (fx%G%mask2dCu(i,j) > 0.5) n_open = n_open + 2
    if (fx%G%mask2dCv(i,j) > 0.5) n_open = n_open + 2
  enddo ; enddo
  call check(error, st%ntrunc, n_open, more="the truncations of two layers at each velocity point are counted")
  call vf_finish(fx, st)
  call remove_files([character(len=40) :: 'vfm_trunc_u.txt', 'vfm_trunc_v.txt'])
end subroutine test_trunc_positive

!> Test that the velocities of segments with specified normal velocities are imposed on the velocities after the
!! viscous solution
subroutine test_obc_specified(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(vf_state) :: st
  type(ocean_OBC_type), pointer :: OBC => NULL()
  real :: hm(5), am(6), uo(5), un(5), F0, rm(5), err_u, err_v, err_o
  integer :: k, i, j, Iseg, jseg
  real, parameter :: u_seg = 0.37, v_seg = -0.21 ! The specified normal velocities [m s-1]

  hm = [50., 120., 300., 10., 80.] ; am = [0., 3.0e-3, 1.0e-3, 5.0e-3, 2.0e-4, 4.0e-3] ; rm = 0.0
  uo = [0.1, -0.2, 0.3, 0.05, -0.4]
  call vf_setup(fx, st, "vfm_obc", [ character(len=60) :: 'KV = 1.0e-3' ])
  call vf_fill(fx, st, hm, uo, uo)
  call vf_set_a(fx, st, hm, am)
  Iseg = fx%G%isc + 1 ; jseg = fx%G%jsc + 1
  allocate(OBC)
  OBC%number_of_segments = 2
  allocate(OBC%segment(1:2))
  OBC%segment(1)%specified = .true. ; OBC%segment(1)%is_E_or_W = .true. ; OBC%segment(1)%is_N_or_S = .false.
  OBC%segment(1)%HI%IsdB = Iseg ; OBC%segment(1)%HI%jsd = fx%G%jsd ; OBC%segment(1)%HI%jed = fx%G%jed
  allocate(OBC%segment(1)%normal_vel(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,5), source=u_seg*fx%US%m_s_to_L_T)
  OBC%segment(2)%specified = .true. ; OBC%segment(2)%is_N_or_S = .true. ; OBC%segment(2)%is_E_or_W = .false.
  OBC%segment(2)%HI%JsdB = jseg ; OBC%segment(2)%HI%isd = fx%G%isd ; OBC%segment(2)%HI%ied = fx%G%ied
  allocate(OBC%segment(2)%normal_vel(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,5), source=v_seg*fx%US%m_s_to_L_T)
  st%OBC => OBC
  call vf_run(fx, st, dt_s)
  F0 = 0.0
  call ref_solve(hm, am, rm, dt_s, F0, uo, un)
  err_u = 0.0 ; err_v = 0.0 ; err_o = 0.0
  do k=1,5
    err_u = max(err_u, maxval(abs(st%u(Iseg,fx%G%jsc:fx%G%jec,k)*fx%US%L_T_to_m_s - u_seg)))
    err_v = max(err_v, maxval(abs(st%v(fx%G%isc:fx%G%iec,jseg,k)*fx%US%L_T_to_m_s - v_seg)))
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%IscB,fx%G%IecB
      if ((fx%G%mask2dCu(i,j) > 0.5) .and. (i /= Iseg)) &
        err_o = max(err_o, abs(st%u(i,j,k)*fx%US%L_T_to_m_s - un(k)))
    enddo ; enddo
  enddo
  call check_real(error, err_u, 0.0, thr=1.0e-12, more="u on the east-west segment is the specified velocity")
  call check_real(error, err_v, 0.0, thr=1.0e-12, more="v on the north-south segment is the specified velocity")
  call check_real(error, err_o, 0.0, thr=1.0e-11, more="u away from the segment is the viscous solution")
  call check(error, abs(un(1) - u_seg) > 0.01, .true., more="the specified velocity differs from the solution")
  st%OBC => NULL()
  deallocate(OBC)
  call vf_finish(fx, st)
end subroutine test_obc_specified

!> Test that HMIX_STRESS is required and used with a bulk mixed layer (GV%nkml >= 1)
subroutine test_direct_nkml(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(vf_state) :: st
  type(verticalGrid_type), pointer :: GV => NULL() ! The shared vertical grid
  real :: uo(5), ue(5), ve(5), du ! Velocities [m s-1] and the change from the stress [m s-1]
  integer :: k
  real, parameter :: hmix = 150.0 ! The depth over which the stress is applied [m]
  real, parameter :: tau = 0.1    ! The wind stress [Pa]

  uo = [0.1, 0.2, -0.1, 0.0, 0.3]
  ! The shared vertical grid is set up by a first, unused fixture, so that the number of layers in the mixed layer
  ! can be given before the viscosity is initialized, and is restored at the end.
  call vf_setup(fx, st, "vfm_nkml0", [ character(len=60) :: 'KV = 0.0' ])
  GV => fx%GV
  call vf_finish(fx, st)
  GV%nkml = 2
  call vf_setup(fx, st, "vfm_nkml", [ character(len=60) :: 'KV = 0.0', 'DIRECT_STRESS = True', &
                'HMIX_STRESS = 150.0' ])
  call check_real(error, st%CS%Hmix_stress / fx%GV%m_to_H, hmix, rel=.true., thr=1.0e-12, &
                  more="HMIX_STRESS with a mixed layer")
  call vf_fill(fx, st, [(200.0, k=1,5)], uo, uo)
  call vf_coef(fx, st, dt_s)
  st%forces%taux(:,:) = tau * fx%US%Pa_to_RLZ_T2 ; st%forces%tauy(:,:) = -tau * fx%US%Pa_to_RLZ_T2
  call vf_run(fx, st, dt_s)
  ! The stress is spread uniformly over the top 150 m, which is less than the first layer of 200 m, so that only
  ! the first layer changes, by the fraction 150/200 of dt tau / (rho_0 Hmix).
  du = dt_s * tau / (rho_ref(fx) * hmix)
  ue = uo ; ue(1) = uo(1) + 0.75*du
  ve = uo ; ve(1) = uo(1) - 0.75*du
  call check_real(error, dev_u(fx, st, ue), 0.0, thr=1.0e-12, more="the stress is applied as a body force on u")
  call check_real(error, dev_v(fx, st, ve), 0.0, thr=1.0e-12, more="the stress is applied as a body force on v")
  call vf_finish(fx, st)
  GV%nkml = 0
end subroutine test_direct_nkml

!> Test that with the nonlocal boundary layer stress (fpmix), the Stokes drift is removed from the velocities before the
!! viscous solution and added back after it
subroutine test_fpmix_solve(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(vf_state) :: st
  type(wave_parameters_CS), pointer :: Waves => NULL()
  real :: hm(5), am(6), rm(5), uo(5), vo(5), usx(5), usy(5), un(5), vn(5), F0
  integer :: k

  hm = [50., 120., 300., 10., 80.] ; am = [0., 3.0e-3, 1.0e-3, 5.0e-3, 2.0e-4, 4.0e-3] ; rm = 0.0
  uo = [0.1, -0.2, 0.3, 0.05, -0.4] ; vo = [-0.3, 0.2, 0.1, -0.1, 0.25]
  usx = [0.20, 0.10, 0.02, 0.0, 0.0] ; usy = [-0.05, -0.04, 0.03, 0.01, 0.0]
  call vf_setup(fx, st, "vfm_fpsolve", [ character(len=60) :: 'KV = 1.0e-3' ])
  call vf_fill(fx, st, hm, uo, vo)
  call vf_set_a(fx, st, hm, am)
  allocate(Waves)
  allocate(Waves%Us_x(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,5), Waves%Us_y(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,5))
  do k=1,5
    Waves%Us_x(:,:,k) = usx(k) * fx%US%m_s_to_L_T ; Waves%Us_y(:,:,k) = usy(k) * fx%US%m_s_to_L_T
  enddo
  call vertvisc(st%u, st%v, st%h, st%forces, st%visc, dt_s*fx%US%s_to_T, st%OBC, st%ADp, st%CDp, fx%G, fx%GV, &
                fx%US, st%CS, fpmix=.true., Waves=Waves)
  F0 = 0.0
  call ref_solve(hm, am, rm, dt_s, F0, uo - usx, un) ; un = un + usx
  call ref_solve(hm, am, rm, dt_s, F0, vo - usy, vn) ; vn = vn + usy
  call check_real(error, dev_u(fx, st, un), 0.0, thr=1.0e-11, more="u is the solution for u minus Stokes, plus Stokes")
  call check_real(error, dev_v(fx, st, vn), 0.0, thr=1.0e-11, more="v is the solution for v minus Stokes, plus Stokes")
  call ref_solve(hm, am, rm, dt_s, F0, uo, un)
  call check(error, dev_u(fx, st, un) > 1.0e-4, .true., more="removing the Stokes drift changes the result")
  deallocate(Waves)
  call vf_finish(fx, st)
end subroutine test_fpmix_solve

!> Test that the friction velocity and the specific volume at the points next to open boundaries are those of the
!! interior side of the boundary, not an average over the boundary, in the law of the wall mixed layer coupling
subroutine test_obc_ustar(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_obc_ustar(error, "vfm_ustar", .false., "friction velocity at open boundaries")
  call check_obc_ustar(error, "vfm_ustar_spv", .true., "friction velocity and specific volume at open boundaries")
end subroutine test_obc_ustar

!> Check the coupling in a law of the wall mixed layer next to open boundaries, for a friction velocity that increases
!! to the east and north
subroutine check_obc_ustar(error, name, spv, label)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  character(len=*), intent(in) :: name  !< The name of the test
  logical,          intent(in) :: spv   !< If true and the model is not Boussinesq, use a specific volume
  character(len=*), intent(in) :: label !< A label for failures
  type(test_fixture_type) :: fx
  type(vf_state) :: st
  type(ocean_OBC_type), pointer :: OBC => NULL()
  real :: kv, dzm, hml, ustar_pt, absf, a_ml, a_floor, ex, fac, S1, err_u, err_v, zt
  integer :: i, j, K, sel
  logical :: use_spv
  real, parameter :: vk = 0.41

  kv = 1.0e-4 ; dzm = 40.0 ; hml = 100.0
  call vf_setup(fx, st, name, [ character(len=60) :: 'KV = 1.0e-4', 'HMIX_FIXED = 100.0', &
                                'FIXED_DEPTH_LOTW_ML = True' ])
  call vf_fill(fx, st, [(dzm, K=1,5)])
  do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    st%forces%ustar(i,j) = ustar_ref(i, j) * (fx%US%m_to_Z * fx%US%T_to_s)
  enddo ; enddo
  use_spv = spv .and. (.not.fx%GV%Boussinesq)
  if (use_spv) then
    allocate(st%tv%SpV_avg(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,5))
    do i=fx%G%isd,fx%G%ied ; st%tv%SpV_avg(i,:,:) = (1.0 + 0.01*real(i - fx%G%isc)) * fx%US%R_to_kg_m3 / 1030.0 ; enddo
  endif
  allocate(OBC)
  OBC%u_E_OBCs_on_PE = .true. ; OBC%u_W_OBCs_on_PE = .true. ; OBC%v_N_OBCs_on_PE = .true. ; OBC%v_S_OBCs_on_PE = .true.
  allocate(OBC%segnum_u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed), source=0)
  allocate(OBC%segnum_v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB), source=0)
  OBC%segnum_u(fx%G%isc+1,:) = 1 ; OBC%segnum_u(fx%G%isc+2,:) = -1
  OBC%segnum_v(:,fx%G%jsc) = 1 ; OBC%segnum_v(:,fx%G%jsc+1) = -1
  st%OBC => OBC
  call vf_coef(fx, st, dt_s)
  err_u = 0.0 ; err_v = 0.0
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%IscB,fx%G%IecB ; if (fx%G%mask2dCu(i,j) > 0.5) then
    sel = OBC%segnum_u(i,j)
    ! The friction velocity [m s-1] and the factor for the specific volume [nondim] on the interior side
    if (sel > 0) then
      ustar_pt = ustar_ref(i, j) ; S1 = (1.0 + 0.01*real(i - fx%G%isc)) / 1030.0
    elseif (sel < 0) then
      ustar_pt = ustar_ref(i+1, j) ; S1 = (1.0 + 0.01*real(i+1 - fx%G%isc)) / 1030.0
    else
      ustar_pt = 0.5 * (ustar_ref(i, j) + ustar_ref(i+1, j))
      S1 = 0.5 * ((1.0 + 0.01*real(i - fx%G%isc)) + (1.0 + 0.01*real(i+1 - fx%G%isc))) / 1030.0
    endif
    fac = 1.0 ; if (use_spv) fac = (1.0 / S1) / rho_ref(fx)
    absf = absf_u(fx, i, j)
    do K=2,5
      ex = kv / dzm
      if (K <= 3) then
        zt = real(K-1) * dzm
        call lotw_ref(zt, hml, absf, ustar_pt, vk, 2.0*dzm, a_ml, a_floor)
        ex = max(ex, a_ml * fac)
      endif
      err_u = max(err_u, abs(st%CS%a_u(i,j,K) * fx%US%s_to_T / fx%GV%m_to_H - ex) / ex)
    enddo
  endif ; enddo ; enddo
  do j=fx%G%JscB,fx%G%JecB ; do i=fx%G%isc,fx%G%iec ; if (fx%G%mask2dCv(i,j) > 0.5) then
    sel = OBC%segnum_v(i,j)
    if (sel > 0) then
      ustar_pt = ustar_ref(i, j)
    elseif (sel < 0) then
      ustar_pt = ustar_ref(i, j+1)
    else
      ustar_pt = 0.5 * (ustar_ref(i, j) + ustar_ref(i, j+1))
    endif
    S1 = (1.0 + 0.01*real(i - fx%G%isc)) / 1030.0
    fac = 1.0 ; if (use_spv) fac = (1.0 / S1) / rho_ref(fx)
    absf = absf_v(fx, i, j)
    do K=2,5
      ex = kv / dzm
      if (K <= 3) then
        zt = real(K-1) * dzm
        call lotw_ref(zt, hml, absf, ustar_pt, vk, 2.0*dzm, a_ml, a_floor)
        ex = max(ex, a_ml * fac)
      endif
      err_v = max(err_v, abs(st%CS%a_v(i,j,K) * fx%US%s_to_T / fx%GV%m_to_H - ex) / ex)
    enddo
  endif ; enddo ; enddo
  call check_real(error, err_u, 0.0, thr=1.0e-8, more=label//": u coupling coefficients")
  call check_real(error, err_v, 0.0, thr=1.0e-8, more=label//": v coupling coefficients")
  st%OBC => NULL()
  deallocate(OBC)
  call vf_finish(fx, st)

contains

  !> The friction velocity at a tracer point [m s-1]
  real function ustar_ref(ii, jj)
    integer, intent(in) :: ii !< The i-index of the point
    integer, intent(in) :: jj !< The j-index of the point

    ustar_ref = 0.01 * (1.0 + 0.2*real(ii - fx%G%isc) + 0.1*real(jj - fx%G%jsc))
  end function ustar_ref
end subroutine check_obc_ustar

!> Test the thicknesses at velocity points under ice shelves with open boundaries, for the thickness of the layers
!! at the open boundary to be that of the interior side, with harmonic and with the default viscosity thicknesses
subroutine test_shelf_obc(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_shelf_obc(error, "vfm_shelf_obc", .false., "default thicknesses")
  call check_shelf_obc(error, "vfm_shelf_obc_h", .true., "harmonic thicknesses")
end subroutine test_shelf_obc

!> Check the thicknesses under ice shelves at points next to open boundaries, which are those of the interior side, and
!! at the other points those of the harmonic mean for HARMONIC_VISC
subroutine check_shelf_obc(error, name, harmonic, label)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  character(len=*), intent(in) :: name     !< The name of the test
  logical,          intent(in) :: harmonic !< If true, use HARMONIC_VISC
  character(len=*), intent(in) :: label    !< A label for failures
  type(test_fixture_type) :: fx
  type(vf_state) :: st
  type(ocean_OBC_type), pointer :: OBC => NULL()
  real :: sc, err_u, err_v
  integer :: i, j, k, ii, jj
  real, parameter :: tbl = 300.0

  call vf_setup(fx, st, name, [ character(len=60) :: 'KV = 1.0e-3', 'HBBL = 150.0', merge('HARMONIC_VISC = True ', &
                'HARMONIC_VISC = False', harmonic) ])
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
  enddo
  st%u(:,:,:) = 0.1 * fx%US%m_s_to_L_T ; st%v(:,:,:) = 0.1 * fx%US%m_s_to_L_T
  allocate(OBC)
  OBC%u_E_OBCs_on_PE = .true. ; OBC%u_W_OBCs_on_PE = .true. ; OBC%v_N_OBCs_on_PE = .true. ; OBC%v_S_OBCs_on_PE = .true.
  allocate(OBC%segnum_u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed), source=0)
  allocate(OBC%segnum_v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB), source=0)
  OBC%segnum_u(i+1,:) = 1 ; OBC%segnum_u(i+2,:) = -1
  OBC%segnum_v(:,j+1) = 1 ; OBC%segnum_v(:,j+2) = -1
  st%OBC => OBC
  call vf_coef(fx, st, dt_s)
  err_u = 0.0 ; err_v = 0.0
  do k=1,5
    do jj=fx%G%jsc,fx%G%jec
      ! At an eastern boundary the thicknesses are those of the column to the west, at a western one those to the east.
      sc = (100.0 + 30.0*1.0 + 30.0*real(jj-j)) * (1.0 + 0.1*real(k))
      if (fx%G%mask2dCu(i+1,jj) > 0.5) &
        err_u = max(err_u, abs(st%CS%h_u(i+1,jj,k) / fx%GV%m_to_H - sc) / sc)
      sc = (100.0 + 30.0*3.0 + 30.0*real(jj-j)) * (1.0 + 0.1*real(k))
      if (fx%G%mask2dCu(i+2,jj) > 0.5) &
        err_u = max(err_u, abs(st%CS%h_u(i+2,jj,k) / fx%GV%m_to_H - sc) / sc)
    enddo
    do ii=fx%G%isc,fx%G%iec
      sc = (100.0 + 30.0*real(ii-i) + 30.0*1.0) * (1.0 + 0.1*real(k))
      if (fx%G%mask2dCv(ii,j+1) > 0.5) &
        err_v = max(err_v, abs(st%CS%h_v(ii,j+1,k) / fx%GV%m_to_H - sc) / sc)
      sc = (100.0 + 30.0*real(ii-i) + 30.0*3.0) * (1.0 + 0.1*real(k))
      if (fx%G%mask2dCv(ii,j+2) > 0.5) &
        err_v = max(err_v, abs(st%CS%h_v(ii,j+2,k) / fx%GV%m_to_H - sc) / sc)
    enddo
  enddo
  call check_real(error, err_u, 0.0, thr=1.0e-9, more=label//": u thicknesses next to open boundaries")
  call check_real(error, err_v, 0.0, thr=1.0e-9, more=label//": v thicknesses next to open boundaries")
  st%OBC => NULL()
  deallocate(OBC)
  call vf_finish(fx, st)
end subroutine check_shelf_obc

end module MOM_vert_friction_more_tests
