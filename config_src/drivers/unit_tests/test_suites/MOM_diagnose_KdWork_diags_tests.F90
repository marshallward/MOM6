! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the diagnostics of the work done by diapycnal diffusivities.
!!
!! The driver that runs this test requests every diagnostic that KdWork_init registers.  FMS stops a program that
!! registers a requested diagnostic twice, so the driver has a single test.  The posted values are not read back
!! (the layer integrals and interface fluxes themselves are checked in MOM_diagnose_KdWork_tests), so the test checks
!! that every diagnostic is registered, that the flags for the calculations that are needed are set, that
!! the diffusivity of every process is allocated, and that the diagnostics run for every process with averaging on.
module MOM_diagnose_KdWork_diags_tests

use MOM_diag_mediator, only : enable_averaging, disable_averaging
use MOM_diagnose_KdWork, only : vbf_CS, KdWork_Diagnostics, Allocate_VBF_CS, Deallocate_VBF_CS, KdWork_init, KdWork_end
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

contains

!> Collect the test of the diagnostics of the work done by diffusivities
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("KdWork diagnostics", test_kdwork_diags) ]
end subroutine collect_tests

!> Register every diagnostic, allocate every diffusivity, post the diagnostics, and release everything.
subroutine test_kdwork_diags(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(vbf_CS), pointer :: V => NULL() ! The buoyancy flux diagnostic structure
  real, allocatable :: N2s(:,:,:), N2t(:,:,:), Kds(:,:,:), Kdt(:,:,:) ! Interface fields [T-2] and [H Z T-1]
  real, allocatable :: dz(:,:,:) ! Layer thicknesses [Z ~> m]
  real, allocatable :: Kds0(:,:,:), Kdt0(:,:,:), N2s0(:,:,:), N2t0(:,:,:), dz0(:,:,:) ! Copies of the inputs
  logical :: used ! True if any of the diagnostics are on
  integer :: isd, ied, jsd, jed

  call test_fixture_init(fx, "kdwork_diags")
  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed
  call KdWork_init(fx%Time, fx%G, fx%GV, fx%US, .true., fx%diag, V, used)
  call check(error, used, .true., more="the diagnostics are used with an equation of state")
  call check(error, V%do_bflx_salt .and. V%do_bflx_temp .and. V%do_bflx_salt_dz .and. V%do_bflx_temp_dz, .true., &
             more="all calculations are flagged when all diagnostics are requested")
  call check(error, all([V%id_Bdif, V%id_Bdif_dz, V%id_Bdif_idz, V%id_Bdif_idV, V%id_Bdif_salt, V%id_Bdif_salt_dz, &
                         V%id_Bdif_salt_idz, V%id_Bdif_salt_idV, V%id_Bdif_temp, V%id_Bdif_temp_dz, &
                         V%id_Bdif_temp_idz, V%id_Bdif_temp_idV] > 0), .true., more="total flux diagnostics registered")
  call check(error, all([V%id_Bdif_BBL, V%id_Bdif_dz_BBL, V%id_Bdif_idz_BBL, V%id_Bdif_idV_BBL, V%id_Bdif_ePBL, &
                         V%id_Bdif_dz_ePBL, V%id_Bdif_idz_ePBL, V%id_Bdif_idV_ePBL, V%id_Bdif_KS, V%id_Bdif_dz_KS, &
                         V%id_Bdif_idz_KS, V%id_Bdif_idV_KS, V%id_Bdif_bkgnd, V%id_Bdif_dz_bkgnd, &
                         V%id_Bdif_idz_bkgnd, V%id_Bdif_idV_bkgnd] > 0), .true., more="BBL, ePBL, KS, bkgnd registered")
  call check(error, all([V%id_Bdif_ddiff_temp, V%id_Bdif_dz_ddiff_temp, V%id_Bdif_idz_ddiff_temp, &
                         V%id_Bdif_idV_ddiff_temp, V%id_Bdif_ddiff_salt, V%id_Bdif_dz_ddiff_salt, &
                         V%id_Bdif_idz_ddiff_salt, V%id_Bdif_idV_ddiff_salt, V%id_Bdif_leak, V%id_Bdif_dz_leak, &
                         V%id_Bdif_idz_leak, V%id_Bdif_idV_leak, V%id_Bdif_quad, V%id_Bdif_dz_quad, &
                         V%id_Bdif_idz_quad, V%id_Bdif_idV_quad] > 0), .true., more="ddiff, leak, quad registered")
  call check(error, all([V%id_Bdif_itidal, V%id_Bdif_dz_itidal, V%id_Bdif_idz_itidal, V%id_Bdif_idV_itidal, &
                         V%id_Bdif_Froude, V%id_Bdif_dz_Froude, V%id_Bdif_idz_Froude, V%id_Bdif_idV_Froude, &
                         V%id_Bdif_slope, V%id_Bdif_dz_slope, V%id_Bdif_idz_slope, V%id_Bdif_idV_slope, &
                         V%id_Bdif_lowmode, V%id_Bdif_dz_lowmode, V%id_Bdif_idz_lowmode, V%id_Bdif_idV_lowmode, &
                         V%id_Bdif_Niku, V%id_Bdif_dz_Niku, V%id_Bdif_idz_Niku, V%id_Bdif_idV_Niku, &
                         V%id_Bdif_itides, V%id_Bdif_dz_itides, V%id_Bdif_idz_itides, V%id_Bdif_idV_itides] > 0), &
             .true., more="itidal, Froude, slope, lowmode, Niku, itides registered")

  call Allocate_VBF_CS(fx%G, fx%GV, V)
  call check(error, associated(V%Kd_BBL) .and. associated(V%Kd_ePBL) .and. associated(V%Kd_KS) .and. &
             associated(V%Kd_bkgnd) .and. associated(V%Kd_ddiff_T) .and. associated(V%Kd_ddiff_S) .and. &
             associated(V%Kd_leak), .true., more="the first seven diffusivities are allocated")
  call check(error, associated(V%Kd_quad) .and. associated(V%Kd_itidal) .and. associated(V%Kd_Froude) .and. &
             associated(V%Kd_slope) .and. associated(V%Kd_lowmode) .and. associated(V%Kd_Niku) .and. &
             associated(V%Kd_itides), .true., more="the last seven diffusivities are allocated")

  allocate(N2s(isd:ied,jsd:jed,6), source=2.0e-5*fx%US%T_to_s**2)
  allocate(N2t(isd:ied,jsd:jed,6), source=-1.0e-5*fx%US%T_to_s**2)
  allocate(Kds(isd:ied,jsd:jed,6), source=1.0e-4*fx%GV%m_to_H*fx%US%m_to_Z*fx%US%T_to_s)
  allocate(Kdt(isd:ied,jsd:jed,6), source=2.0e-4*fx%GV%m_to_H*fx%US%m_to_Z*fx%US%T_to_s)
  allocate(dz(isd:ied,jsd:jed,5), source=20.0*fx%US%m_to_Z)
  V%Kd_BBL(:,:,:) = 1.0e-5*fx%GV%m_to_H*fx%US%m_to_Z*fx%US%T_to_s ; V%Kd_ePBL(:,:,:) = 2.0 * V%Kd_BBL
  V%Kd_KS(:,:,:) = 3.0 * V%Kd_BBL ; V%Kd_bkgnd(:,:,:) = 4.0 * V%Kd_BBL ; V%Kd_ddiff_T(:,:,:) = 5.0 * V%Kd_BBL
  V%Kd_ddiff_S(:,:,:) = 6.0 * V%Kd_BBL ; V%Kd_leak(:,:,:) = 7.0 * V%Kd_BBL ; V%Kd_quad(:,:,:) = 8.0 * V%Kd_BBL
  V%Kd_itidal(:,:,:) = 9.0 * V%Kd_BBL ; V%Kd_Froude(:,:,:) = 10.0 * V%Kd_BBL ; V%Kd_slope(:,:,:) = 11.0 * V%Kd_BBL
  V%Kd_lowmode(:,:,:) = 12.0 * V%Kd_BBL ; V%Kd_Niku(:,:,:) = 13.0 * V%Kd_BBL ; V%Kd_itides(:,:,:) = 14.0 * V%Kd_BBL

  Kds0 = Kds ; Kdt0 = Kdt ; N2s0 = N2s ; N2t0 = N2t ; dz0 = dz
  call enable_averaging(1800.0*fx%US%s_to_T, fx%Time, fx%diag)
  call KdWork_Diagnostics(fx%G, fx%GV, fx%US, fx%diag, V, Kds, Kdt, N2s, N2t, dz)
  call disable_averaging(fx%diag)
  call check_real(error, maxval(abs(Kds - Kds0)), 0.0, thr=0.0, &
                  more="the diagnostics leave the salt diffusivity alone")
  call check_real(error, maxval(abs(Kdt - Kdt0)), 0.0, thr=0.0, &
                  more="the diagnostics leave the temperature diffusivity alone")
  call check_real(error, maxval(abs(N2s - N2s0)), 0.0, thr=0.0, &
                  more="the diagnostics leave the salt stratification alone")
  call check_real(error, maxval(abs(N2t - N2t0)), 0.0, thr=0.0, &
                  more="the diagnostics leave the temperature stratification alone")
  call check_real(error, maxval(abs(dz - dz0)), 0.0, thr=0.0, &
                  more="the diagnostics leave the layer thicknesses alone")
  call check_real(error, V%Kd_itides(fx%G%isc,fx%G%jsc,3) / V%Kd_BBL(fx%G%isc,fx%G%jsc,3), 14.0, thr=1.0e-12, &
                  more="the stored diffusivities are not changed")

  deallocate(N2s, N2t, Kds, Kdt, dz, Kds0, Kdt0, N2s0, N2t0, dz0)
  call Deallocate_VBF_CS(V)
  call check(error, associated(V%Kd_BBL) .or. associated(V%Kd_itides), .false., more="the diffusivities are released")
  call KdWork_end(V)
  call test_fixture_end(fx)
end subroutine test_kdwork_diags

end module MOM_diagnose_KdWork_diags_tests
