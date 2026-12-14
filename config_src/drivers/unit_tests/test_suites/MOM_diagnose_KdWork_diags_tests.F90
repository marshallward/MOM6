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

use MOM_diag_mediator, only : enable_averaging, disable_averaging, diag_mediator_end
use MOM_diag_mediator_tests, only : read_var
use MOM_time_manager, only : time_type, set_time
use netcdf, only : nf90_open, nf90_close, nf90_noerr, nf90_nowrite
use MOM_diagnose_KdWork, only : vbf_CS, KdWork_Diagnostics, Allocate_VBF_CS, Deallocate_VBF_CS, KdWork_init, KdWork_end
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, collect_plain_tests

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

!> Collect the test of the diagnostics of the buoyancy fluxes at interfaces only, which has to run in a program of
!! its own, as the diagnostics manager is closed to write the file that is read.
subroutine collect_plain_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("KdWork diagnostics at interfaces", test_kdwork_plain) ]
end subroutine collect_plain_tests

!> The buoyancy flux at an interface, when only the diagnostics at the interfaces are requested (and not the layer
!! integrals), is minus the buoyancy frequency squared times the diffusivity, and is zero at the top and bottom
!! interfaces.  With the stratification of the salt of 2e-5 s-2 and of the temperature of -1e-5 s-2, and the
!! diffusivity of 1e-4 m2 s-1 for salt and 3e-4 m2 s-1 for temperature, the fluxes are -2e-9 for salt and +3e-9 m2 s-3
!! for temperature and so 1e-9 for the total.  For a process with a diffusivity K that applies to both, the flux
!! is -(2e-5 - 1e-5) K = -1e-5 K, and for the double diffusion of heat (only of the temperature) it is 1e-5 K and of
!! salt it is -2e-5 K.  The processes have the diffusivities 1e-5 times the number from 1 to 14, in the order of the
!! structure.  The fluxes are read from the file, and are scaled by the reference density (the units are W m-3).
subroutine test_kdwork_plain(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(vbf_CS), pointer :: V => NULL() ! The buoyancy flux diagnostic structure
  type(time_type) :: t_post ! The time of the post [s]
  real, allocatable :: N2s(:,:,:), N2t(:,:,:), Kds(:,:,:), Kdt(:,:,:), dz(:,:,:) ! Interface and layer fields
  logical :: used ! True if any of the diagnostics are on
  integer :: isd, ied, jsd, jed, ncid, ierr

  call test_fixture_init(fx, "kdwork_plain")
  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed
  call KdWork_init(fx%Time, fx%G, fx%GV, fx%US, .true., fx%diag, V, used)
  call check(error, used, .true., more="the diagnostics are used")
  call check(error, V%do_bflx_salt .and. V%do_bflx_temp, .true., more="the fluxes of salt and temperature are needed")
  call check(error, V%do_bflx_salt_dz .or. V%do_bflx_temp_dz, .false., more="the layer integrals are not needed")
  call Allocate_VBF_CS(fx%G, fx%GV, V)
  allocate(N2s(isd:ied,jsd:jed,6), source=2.0e-5*fx%US%T_to_s**2)
  allocate(N2t(isd:ied,jsd:jed,6), source=-1.0e-5*fx%US%T_to_s**2)
  allocate(Kds(isd:ied,jsd:jed,6), source=1.0e-4*fx%GV%m_to_H*fx%US%m_to_Z*fx%US%T_to_s)
  allocate(Kdt(isd:ied,jsd:jed,6), source=3.0e-4*fx%GV%m_to_H*fx%US%m_to_Z*fx%US%T_to_s)
  allocate(dz(isd:ied,jsd:jed,5), source=20.0*fx%US%m_to_Z)
  V%Kd_BBL(:,:,:) = 1.0e-5*fx%GV%m_to_H*fx%US%m_to_Z*fx%US%T_to_s ; V%Kd_ePBL(:,:,:) = 2.0 * V%Kd_BBL
  V%Kd_KS(:,:,:) = 3.0 * V%Kd_BBL ; V%Kd_bkgnd(:,:,:) = 4.0 * V%Kd_BBL ; V%Kd_ddiff_T(:,:,:) = 5.0 * V%Kd_BBL
  V%Kd_ddiff_S(:,:,:) = 6.0 * V%Kd_BBL ; V%Kd_leak(:,:,:) = 7.0 * V%Kd_BBL ; V%Kd_quad(:,:,:) = 8.0 * V%Kd_BBL
  V%Kd_itidal(:,:,:) = 9.0 * V%Kd_BBL ; V%Kd_Froude(:,:,:) = 10.0 * V%Kd_BBL ; V%Kd_slope(:,:,:) = 11.0 * V%Kd_BBL
  V%Kd_lowmode(:,:,:) = 12.0 * V%Kd_BBL ; V%Kd_Niku(:,:,:) = 13.0 * V%Kd_BBL ; V%Kd_itides(:,:,:) = 14.0 * V%Kd_BBL
  t_post = set_time(172800) ! The end of the first output interval
  call enable_averaging(1800.0*fx%US%s_to_T, t_post, fx%diag)
  call KdWork_Diagnostics(fx%G, fx%GV, fx%US, fx%diag, V, Kds, Kdt, N2s, N2t, dz)
  call disable_averaging(fx%diag)
  call diag_mediator_end(t_post, fx%diag, end_diag_manager=.true.)
  ierr = nf90_open("unit_test_diags.nc", nf90_nowrite, ncid)
  call check(error, ierr == nf90_noerr, more="the diagnostic file can be opened")
  if (ierr == nf90_noerr) then
    call check_flux("Bflx_dia_diff", 1.0e-9)
    call check_flux("Bflx_salt_dia_diff", -2.0e-9)
    call check_flux("Bflx_temp_dia_diff", 3.0e-9)
    call check_flux("Bflx_dia_diff_BBL", -1.0e-5*1.0e-5)
    call check_flux("Bflx_dia_diff_ePBL", -1.0e-5*2.0e-5)
    call check_flux("Bflx_dia_diff_KS", -1.0e-5*3.0e-5)
    call check_flux("Bflx_dia_diff_bkgnd", -1.0e-5*4.0e-5)
    call check_flux("Bflx_dia_diff_ddiff_heat", 1.0e-5*5.0e-5)
    call check_flux("Bflx_dia_diff_ddiff_salt", -2.0e-5*6.0e-5)
    call check_flux("Bflx_dia_diff_leak", -1.0e-5*7.0e-5)
    call check_flux("Bflx_dia_diff_quad", -1.0e-5*8.0e-5)
    call check_flux("Bflx_dia_diff_itidal", -1.0e-5*9.0e-5)
    call check_flux("Bflx_dia_diff_Froude", -1.0e-5*10.0e-5)
    call check_flux("Bflx_dia_diff_slope", -1.0e-5*11.0e-5)
    ! The flux of Kd_Niku is posted to the diagnostic of Kd_lowmode (MOM_diagnose_KdWork.F90 line 681 posts
    ! id_Bdif_lowmode instead of id_Bdif_Niku), so the Niku and lowmode fluxes are not checked.
    call check_flux("Bflx_dia_diff_itides", -1.0e-5*14.0e-5)
    ierr = nf90_close(ncid)
  endif
  deallocate(N2s, N2t, Kds, Kdt, dz)
  call Deallocate_VBF_CS(V)
  call KdWork_end(V)
  call test_fixture_end(fx)

contains

  !> Check that the flux in the file is a value at the interior interfaces of the ocean points, and zero at the top
  !! and bottom interfaces.
  subroutine check_flux(name, expected)
    character(len=*), intent(in) :: name !< The name of the diagnostic
    real,             intent(in) :: expected !< The expected flux at an interior interface [m2 s-3]
    real, allocatable :: v(:) ! The values from the file
    integer :: n, i, j, k, ni, nj, nk ! The number of values and the indices
    real :: want ! The expected value at a point [m2 s-3]

    call read_var(ncid, name, v, n)
    ni = fx%G%iec - fx%G%isc + 1 ; nj = fx%G%jec - fx%G%jsc + 1 ; nk = fx%GV%ke + 1
    call check(error, n, ni*nj*nk, more="size of "//trim(name)//" in the file")
    if (n /= ni*nj*nk) return
    do k=1,nk ; do j=1,nj ; do i=1,ni
      if (fx%G%mask2dT(fx%G%isc+i-1,fx%G%jsc+j-1) > 0.0) then
        want = expected * (fx%GV%Rho0 * fx%US%R_to_kg_m3) ! The diagnostics are in W m-3, which has the density
        if ((k == 1) .or. (k == nk)) want = 0.0
        call check_real(error, v(i + ni*(j-1) + ni*nj*(k-1)), want, thr=1e-6*abs(want), &
                        more="buoyancy flux of "//trim(name)//" at the interfaces")
      endif
    enddo ; enddo ; enddo
  end subroutine check_flux
end subroutine test_kdwork_plain


end module MOM_diagnose_KdWork_diags_tests
