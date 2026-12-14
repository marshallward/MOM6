! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the diagnostics of the vertical viscosity.
!!
!! The driver that runs this test requests all of the diagnostics that the module registers, so that their registration,
!! the computation of the accelerations that are diagnosed, and their posting are exercised.  FMS stops a program that
!! registers a requested diagnostic twice, so the driver has a single test, and the module is initialized once.
!! Averaging is enabled so that the diagnostics are sent to the diagnostic manager, which the test does not read back.
!! Instead, the accelerations that the module returns for its diagnostics are compared with the viscous solution
!! of the same column by a separate solver, the stress-driven part is checked to be the response to the stress alone,
!! and the velocities are required to be bitwise identical when the diagnostics are turned off for a second run.
module MOM_vert_friction_diags_tests

use MOM_diag_mediator, only : enable_averaging, disable_averaging
use MOM_test_fixture, only : test_fixture_type
use MOM_testdrive_utils, only : check, check_real
use MOM_variables, only : accel_diag_ptrs
use MOM_vert_friction, only : vertvisc, vertvisc_coef, vertFPmix
use MOM_vert_friction_tests, only : vf_state, vf_setup, vf_finish, vf_fill, vf_coef, ref_solve, rho_ref, set_gprime
use MOM_wave_interface, only : wave_parameters_CS
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

real, parameter :: avg_s = 900.0 !< The averaging interval [s]
real, parameter :: dt_s = 600.0  !< The time step of the viscosity calculation [s]

contains

!> Collect the test of the diagnostics of the vertical viscosity
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("vertical viscosity diagnostics", test_vf_diags) ]
end subroutine collect_tests

!> Run the vertical viscosity with all of its diagnostics, and compare with the column solver and with a run
!! without the diagnostics
subroutine test_vf_diags(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(vf_state) :: st
  type(accel_diag_ptrs) :: ADp0
  type(wave_parameters_CS), pointer :: Waves => NULL()
  real, allocatable :: u0(:,:,:), v0(:,:,:), u1(:,:,:), v1(:,:,:), hbl(:,:), ub(:,:), vb(:,:)
  real :: hm(5), uo(5), vo(5), a(6), agl(6), h5(5), rm(5), un(5), us(5), ug(5), z5(5), F, dev(6), tau, kappa
  real :: gp(6), gp_old(6)
  integer :: i, j, k, K2
  real, parameter :: tau_x = 0.15, tau_y = -0.1

  hm = [100., 300., 50., 400., 150.] ; uo = [0.5, -0.3, 0.2, 0.1, 0.6] ; vo = [-0.2, 0.4, 0.3, -0.5, 0.1]
  rm = 0.0 ; z5 = 0.0 ; kappa = 2000.0 ; tau = tau_x
  gp = [0.0, 0.02, 0.015, 0.01, 0.03, 0.0]
  call vf_setup(fx, st, "vf_diags", [ character(len=60) :: 'KV = 0.2', 'USE_GL90_IN_SSW = True', 'KD_GL90 = 2000.0', &
                'HBBL_GL90 = 500.0', 'DEBUG = True', 'DIRECT_STRESS = False' ], fpmix=.true.)
  call set_gprime(fx, gp, gp_old)
  allocate(st%visc%Kv_slow(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,6), source=1.0e-3*fx%GV%m2_s_to_HZ_T)
  allocate(u0, mold=st%u) ; allocate(v0, mold=st%v) ; allocate(u1, mold=st%u) ; allocate(v1, mold=st%v)
  allocate(ub(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed), source=0.0)
  allocate(vb(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB), source=0.0)
  call vf_fill(fx, st, hm, uo, vo)
  st%forces%taux(:,:) = tau_x * fx%US%Pa_to_RLZ_T2 ; st%forces%tauy(:,:) = tau_y * fx%US%Pa_to_RLZ_T2
  ! The thicknesses of the viscous solver and the diagnostics that are to be multiplied by the accelerations
  if (associated(st%ADp%diag_hu)) st%ADp%diag_hu(:,:,:) = 100.0 * fx%GV%m_to_H
  if (associated(st%ADp%diag_hv)) st%ADp%diag_hv(:,:,:) = 100.0 * fx%GV%m_to_H
  if (associated(st%ADp%diag_hfrac_u)) st%ADp%diag_hfrac_u(:,:,:) = 0.2
  if (associated(st%ADp%diag_hfrac_v)) st%ADp%diag_hfrac_v(:,:,:) = 0.2
  if (associated(st%ADp%visc_rem_u)) st%ADp%visc_rem_u(:,:,:) = 0.7
  if (associated(st%ADp%visc_rem_v)) st%ADp%visc_rem_v(:,:,:) = 0.7
  call check(error, associated(st%ADp%du_dt_visc) .and. associated(st%ADp%du_dt_str) .and. &
             associated(st%ADp%dv_dt_visc_gl90) .and. (st%CS%id_GLwork > 0), .true., &
             more="the diagnostics are requested and the acceleration arrays are allocated")
  u0(:,:,:) = st%u(:,:,:) ; v0(:,:,:) = st%v(:,:,:)

  ! The first run, with the diagnostics.
  call enable_averaging(avg_s, fx%Time, fx%diag)
  call vf_coef(fx, st, dt_s)
  call vertvisc(st%u, st%v, st%h, st%forces, st%visc, dt_s*fx%US%s_to_T, st%OBC, st%ADp, st%CDp, fx%G, fx%GV, fx%US, &
                st%CS, taux_bot=st%taux_bot, tauy_bot=st%tauy_bot)
  call disable_averaging(fx%diag)
  u1(:,:,:) = st%u(:,:,:) ; v1(:,:,:) = st%v(:,:,:)
  i = fx%G%isc ; j = fx%G%jsc
  do K2=1,6 ; a(K2) = st%CS%a_u(i,j,K2) * fx%US%s_to_T / fx%GV%m_to_H ; enddo
  do K2=1,6 ; agl(K2) = st%CS%a_u_gl90(i,j,K2) * fx%US%s_to_T / fx%GV%m_to_H ; enddo
  do k=1,5 ; h5(k) = st%CS%h_u(i,j,k) / fx%GV%m_to_H ; enddo

  ! The total acceleration is the change in the velocity over the time step, the part from the stress is the response of
  ! columns that start at rest, and the part from GL90 is the response of the column to the GL90 coupling only.
  F = dt_s * tau_x / rho_ref(fx)
  call ref_solve(h5, a, rm, dt_s, F, uo, un)
  call check_real(error, maxval(abs(st%ADp%du_dt_visc(i,j,:) * fx%US%L_T2_to_m_s2 * dt_s - (un - uo))), 0.0, &
                  thr=1.0e-11, more="du_dt_visc is the change of the velocity over the time step")
  call ref_solve(h5, a, rm, dt_s, F, z5, us)
  call check_real(error, maxval(abs(st%ADp%du_dt_str(i,j,:) * fx%US%L_T2_to_m_s2 * dt_s - us)), 0.0, &
                  thr=1.0e-11, more="du_dt_str is the response to the stress of a column at rest")
  call ref_solve(h5, agl, rm, dt_s, 0.0, uo, ug)
  call check_real(error, maxval(abs(st%ADp%du_dt_visc_gl90(i,j,:) * fx%US%L_T2_to_m_s2 * dt_s - (ug - uo))), 0.0, &
                  thr=1.0e-11, more="du_dt_visc_gl90 is the change from the GL90 coupling alone")
  call check(error, maxval(abs(ug - uo)) > 1.0e-3, .true., more="the GL90 coupling has an effect in the test")
  call check_real(error, abs(st%taux_bot(i,j)) * fx%US%RLZ_T2_to_Pa, &
                  rho_ref(fx) * abs(un(5)) * a(6), rel=.true., thr=1.0e-10, more="the bottom stress is rho a u")

  ! The second run, with no diagnostics.
  st%u(:,:,:) = u0(:,:,:) ; st%v(:,:,:) = v0(:,:,:)
  call turn_off(st)
  call vertvisc(st%u, st%v, st%h, st%forces, st%visc, dt_s*fx%US%s_to_T, st%OBC, ADp0, st%CDp, fx%G, fx%GV, fx%US, &
                st%CS)
  call check_real(error, maxval(abs(st%u - u1)) + maxval(abs(st%v - v1)), 0.0, thr=0.0, &
                  more="the velocities are the same without the diagnostics")

  ! The nonlocal stress with its diagnostics, which changes the velocities as the wind stress is nonzero.  The
  ! values of the increments are checked against their analytic profile in test_fpmix, so only the change is checked
  ! here, in the diagnostics run.
  allocate(hbl(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=350.0*fx%GV%m_to_H)
  allocate(st%forces%omega_w2x(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=0.3)
  allocate(Waves)
  allocate(Waves%Us_x(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,5), source=0.05)
  allocate(Waves%Us_y(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,5), source=-0.02)
  allocate(Waves%WaveNum_Cen(2), source=0.05)
  allocate(Waves%UStk_Hb(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,2), source=0.1)
  allocate(Waves%VStk_Hb(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,2), source=0.05)
  Waves%NumBands = 2
  u0(:,:,:) = st%u(:,:,:) ; v0(:,:,:) = st%v(:,:,:)
  call enable_averaging(avg_s, fx%Time, fx%diag)
  call vertFPmix(st%u, st%v, u0, v0, hbl, st%h, st%forces, dt_s*fx%US%s_to_T, .true., 0.8, fx%G, fx%GV, fx%US, &
                 st%CS, st%OBC, Waves)
  call disable_averaging(fx%diag)
  dev(1) = maxval(abs(st%u - u0)) * fx%US%L_T_to_m_s
  call check(error, dev(1) > 0.0, .true., more="the nonlocal stress changes the velocities")
  fx%GV%g_prime(1:6) = gp_old(1:6)
  call vf_finish(fx, st)
end subroutine test_vf_diags

!> Turn off the diagnostics that the vertical viscosity registered
subroutine turn_off(st)
  type(vf_state), intent(inout) :: st !< The state, whose control structure has its diagnostics turned off

  st%CS%id_du_dt_visc = -1 ; st%CS%id_dv_dt_visc = -1 ; st%CS%id_du_dt_visc_gl90 = -1 ; st%CS%id_dv_dt_visc_gl90 = -1
  st%CS%id_GLwork = -1 ; st%CS%id_au_vv = -1 ; st%CS%id_av_vv = -1 ; st%CS%id_au_gl90_vv = -1
  st%CS%id_av_gl90_vv = -1 ; st%CS%id_du_dt_str = -1 ; st%CS%id_dv_dt_str = -1 ; st%CS%id_h_u = -1
  st%CS%id_h_v = -1 ; st%CS%id_hML_u = -1 ; st%CS%id_hML_v = -1 ; st%CS%id_taux_bot = -1
  st%CS%id_tauy_bot = -1 ; st%CS%id_Kv_slow = -1 ; st%CS%id_Kv_u = -1 ; st%CS%id_Kv_v = -1
  st%CS%id_Kv_gl90_u = -1 ; st%CS%id_Kv_gl90_v = -1 ; st%CS%id_h_du_dt_visc = -1 ; st%CS%id_h_dv_dt_visc = -1
  st%CS%id_hf_du_dt_visc_2d = -1 ; st%CS%id_hf_dv_dt_visc_2d = -1 ; st%CS%id_h_du_dt_str = -1
  st%CS%id_h_dv_dt_str = -1 ; st%CS%id_du_dt_str_visc_rem = -1 ; st%CS%id_dv_dt_str_visc_rem = -1
end subroutine turn_off

end module MOM_vert_friction_diags_tests
