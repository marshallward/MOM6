! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the diagnosis of the buoyancy flux and work done by diapycnal diffusivities.
!!
!! The buoyancy flux at an interface is -N2*Kd, and its integral over a layer is its mean over the layer
!! interfaces times the layer thickness.  The test also checks which diffusivity arrays are allocated for
!! each of the requestable diagnostics, and that no diagnostics are registered without an equation of state.
module MOM_diagnose_KdWork_tests

use MOM_diagnose_KdWork, only : vbf_CS, diagnoseKdWork, Allocate_VBF_CS, Deallocate_VBF_CS, KdWork_init, KdWork_end
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, check_real_array, check_int_array
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

contains

!> Collect the tests of the diagnosis of the work done by diffusivities
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
      new_unittest("buoyancy flux and layer integral", test_diagnose), &
      new_unittest("no equation of state", test_no_eos), &
      new_unittest("allocation by diagnostic", test_allocation) ]
end subroutine collect_tests

!> The buoyancy flux is -N2*Kd at the interior interfaces and zero at the top and bottom, and the layer integral is
!! the mean of the two interface fluxes times the thickness, whatever the units.
subroutine test_diagnose(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  real, allocatable :: N2(:,:,:), Kd(:,:,:), B(:,:,:), Bdz(:,:,:), dz(:,:,:) ! Test fields in internal units
  real :: N2_s(6), Kd_m(6), dz_m(5) ! Interface N2 [s-2], diffusivities [m2 s-1] and layer thicknesses [m]
  real :: expect(6), expect_dz(5) ! The expected fluxes [m2 s-3] and layer integrals [m3 s-3]
  real :: cf ! Conversion of the flux from internal units to m2 s-3 [m2 s-3 H-1 Z-1 T3 ~> 1]
  integer :: i, j, k, isd, ied, jsd, jed

  call test_fixture_init(fx, "kdwork_diagnose")
  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed
  allocate(N2(isd:ied,jsd:jed,6), Kd(isd:ied,jsd:jed,6), B(isd:ied,jsd:jed,6), Bdz(isd:ied,jsd:jed,5), &
           dz(isd:ied,jsd:jed,5))
  N2_s = [ 0.0, 1.0e-5, 2.0e-5, 4.0e-5, 8.0e-5, 0.0 ]
  Kd_m = [ 0.0, 1.0e-4, 2.0e-4, 3.0e-4, 5.0e-4, 0.0 ]
  dz_m = [ 10.0, 20.0, 40.0, 80.0, 160.0 ]
  do k=1,6 ; do j=jsd,jed ; do i=isd,ied
    N2(i,j,k) = N2_s(k) * (fx%US%T_to_s**2) * (1.0 + 0.1*real(i-fx%G%isc))
    Kd(i,j,k) = Kd_m(k) * fx%GV%m_to_H * fx%US%m_to_Z * fx%US%T_to_s
  enddo ; enddo ; enddo
  do k=1,5 ; dz(:,:,k) = dz_m(k) * fx%US%m_to_Z ; enddo
  cf = fx%GV%H_to_m * fx%US%Z_to_m * (fx%US%s_to_T**3)

  ! Without dz only the interface flux is returned
  B(:,:,:) = 1.0
  call diagnoseKdWork(fx%G, fx%GV, N2, Kd, B)
  do k=1,6
    expect(k) = -N2_s(k) * Kd_m(k)
    call check_real(error, B(fx%G%isc,fx%G%jsc,k) * cf, expect(k), thr=1.0e-12*maxval(abs(expect)), &
                    more="interface buoyancy flux is -N2*Kd, interface "//char(48+k))
  enddo
  call check_real(error, B(fx%G%isc+2,fx%G%jsc+1,3) * cf, expect(3) * 1.2, thr=1.0e-12*maxval(abs(expect)), &
                  more="the buoyancy flux follows the N2 variation in i")

  ! With dz the layer integrals are returned
  Bdz(:,:,:) = 1.0
  call diagnoseKdWork(fx%G, fx%GV, N2, Kd, B, dz=dz, Bdif_flx_dz=Bdz)
  do k=1,5
    expect_dz(k) = 0.5 * (expect(k) + expect(k+1)) * dz_m(k)
    call check_real(error, Bdz(fx%G%isc,fx%G%jsc,k) * cf * fx%US%Z_to_m, expect_dz(k), &
                    thr=1.0e-12*maxval(abs(expect_dz)), more="layer integral of the flux, layer "//char(48+k))
  enddo
  call check_real(error, sum(Bdz(fx%G%isc,fx%G%jsc,:)) * cf * fx%US%Z_to_m, sum(expect_dz), &
                  thr=1.0e-12*maxval(abs(expect_dz)), more="column integral of the flux")

  ! A zero diffusivity does no work
  Kd(:,:,:) = 0.0
  call diagnoseKdWork(fx%G, fx%GV, N2, Kd, B, dz=dz, Bdif_flx_dz=Bdz)
  call check_real(error, maxval(abs(B(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:))) + &
                  maxval(abs(Bdz(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:))), 0.0, thr=0.0, &
                  more="no work without diffusivity")

  deallocate(N2, Kd, B, Bdz, dz)
  call test_fixture_end(fx)
end subroutine test_diagnose

!> Without an equation of state nothing is registered, no calculation is requested and the structure is allocated
!! and released.
subroutine test_no_eos(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(vbf_CS), pointer :: V => NULL() ! The buoyancy flux diagnostic structure
  logical :: used ! True if any of the diagnostics are on

  call test_fixture_init(fx, "kdwork_no_eos")
  used = .true.
  call KdWork_init(fx%Time, fx%G, fx%GV, fx%US, .false., fx%diag, V, used)
  call check(error, associated(V), .true., more="the structure is allocated")
  call check(error, used, .false., more="no diagnostics are used without an equation of state")
  call check(error, V%do_bflx_salt .or. V%do_bflx_temp .or. V%do_bflx_salt_dz .or. V%do_bflx_temp_dz, .false., &
             more="no buoyancy flux calculations are flagged")
  call check(error, V%id_Bdif, -1, more="the total flux is not registered")
  call KdWork_end(V)
  call check(error, associated(V), .false., more="the structure is released")
  call test_fixture_end(fx)
end subroutine test_no_eos

!> Return 1 for each diffusivity array that is associated and 0 otherwise, in the order of the fields in vbf_CS.
function assoc_flags(V) result(flags)
  type(vbf_CS), intent(in) :: V !< The buoyancy flux diagnostic structure
  integer :: flags(14) !< 1 for each associated diffusivity array

  flags(:) = 0
  if (associated(V%Kd_BBL)) flags(1) = 1
  if (associated(V%Kd_ePBL)) flags(2) = 1
  if (associated(V%Kd_KS)) flags(3) = 1
  if (associated(V%Kd_bkgnd)) flags(4) = 1
  if (associated(V%Kd_ddiff_T)) flags(5) = 1
  if (associated(V%Kd_ddiff_S)) flags(6) = 1
  if (associated(V%Kd_leak)) flags(7) = 1
  if (associated(V%Kd_quad)) flags(8) = 1
  if (associated(V%Kd_itidal)) flags(9) = 1
  if (associated(V%Kd_Froude)) flags(10) = 1
  if (associated(V%Kd_slope)) flags(11) = 1
  if (associated(V%Kd_lowmode)) flags(12) = 1
  if (associated(V%Kd_Niku)) flags(13) = 1
  if (associated(V%Kd_itides)) flags(14) = 1
end function assoc_flags

!> Return an array of 14 zeros with a one in position n.
function onehot(n) result(flags)
  integer, intent(in) :: n !< The position of the one
  integer :: flags(14) !< The result

  flags(:) = 0 ; flags(n) = 1
end function onehot

!> Each requested diagnostic of each diffusivity allocates the array of that diffusivity and no other.  The
!! diagnostic of the layer integral of the double diffusion of salt (id_Bdif_idz_ddiff_salt) is not requested here
!! on its own, because Allocate_VBF_CS in src/diagnostics/MOM_diagnose_KdWork.F90 (line 787) tests
!! id_Bdif_idV_ddiff_salt twice and not id_Bdif_idz_ddiff_salt, so that Kd_ddiff_S is not allocated for it although
!! the calculation of that diagnostic uses Kd_ddiff_S.  Nothing is allocated when nothing is requested.
subroutine test_allocation(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(vbf_CS) :: V ! The buoyancy flux diagnostic structure

  call test_fixture_init(fx, "kdwork_alloc")
  call Allocate_VBF_CS(fx%G, fx%GV, V)
  call check_int_array(error, assoc_flags(V), spread(0, 1, 14), more="nothing is allocated when nothing is requested")
  V%id_Bdif_BBL = 1 ; call Allocate_VBF_CS(fx%G, fx%GV, V)
  call check_int_array(error, assoc_flags(V), onehot(1), more="id_Bdif_BBL allocates only Kd_BBL")
  call Deallocate_VBF_CS(V) ; V%id_Bdif_BBL = -1
  V%id_Bdif_dz_BBL = 1 ; call Allocate_VBF_CS(fx%G, fx%GV, V)
  call check_int_array(error, assoc_flags(V), onehot(1), more="id_Bdif_dz_BBL allocates only Kd_BBL")
  call Deallocate_VBF_CS(V) ; V%id_Bdif_dz_BBL = -1
  V%id_Bdif_idz_BBL = 1 ; call Allocate_VBF_CS(fx%G, fx%GV, V)
  call check_int_array(error, assoc_flags(V), onehot(1), more="id_Bdif_idz_BBL allocates only Kd_BBL")
  call Deallocate_VBF_CS(V) ; V%id_Bdif_idz_BBL = -1
  V%id_Bdif_idV_BBL = 1 ; call Allocate_VBF_CS(fx%G, fx%GV, V)
  call check_int_array(error, assoc_flags(V), onehot(1), more="id_Bdif_idV_BBL allocates only Kd_BBL")
  call Deallocate_VBF_CS(V) ; V%id_Bdif_idV_BBL = -1
  V%id_Bdif_ePBL = 1 ; call Allocate_VBF_CS(fx%G, fx%GV, V)
  call check_int_array(error, assoc_flags(V), onehot(2), more="id_Bdif_ePBL allocates only Kd_ePBL")
  call Deallocate_VBF_CS(V) ; V%id_Bdif_ePBL = -1
  V%id_Bdif_dz_ePBL = 1 ; call Allocate_VBF_CS(fx%G, fx%GV, V)
  call check_int_array(error, assoc_flags(V), onehot(2), more="id_Bdif_dz_ePBL allocates only Kd_ePBL")
  call Deallocate_VBF_CS(V) ; V%id_Bdif_dz_ePBL = -1
  V%id_Bdif_idz_ePBL = 1 ; call Allocate_VBF_CS(fx%G, fx%GV, V)
  call check_int_array(error, assoc_flags(V), onehot(2), more="id_Bdif_idz_ePBL allocates only Kd_ePBL")
  call Deallocate_VBF_CS(V) ; V%id_Bdif_idz_ePBL = -1
  V%id_Bdif_idV_ePBL = 1 ; call Allocate_VBF_CS(fx%G, fx%GV, V)
  call check_int_array(error, assoc_flags(V), onehot(2), more="id_Bdif_idV_ePBL allocates only Kd_ePBL")
  call Deallocate_VBF_CS(V) ; V%id_Bdif_idV_ePBL = -1
  V%id_Bdif_KS = 1 ; call Allocate_VBF_CS(fx%G, fx%GV, V)
  call check_int_array(error, assoc_flags(V), onehot(3), more="id_Bdif_KS allocates only Kd_KS")
  call Deallocate_VBF_CS(V) ; V%id_Bdif_KS = -1
  V%id_Bdif_dz_KS = 1 ; call Allocate_VBF_CS(fx%G, fx%GV, V)
  call check_int_array(error, assoc_flags(V), onehot(3), more="id_Bdif_dz_KS allocates only Kd_KS")
  call Deallocate_VBF_CS(V) ; V%id_Bdif_dz_KS = -1
  V%id_Bdif_idz_KS = 1 ; call Allocate_VBF_CS(fx%G, fx%GV, V)
  call check_int_array(error, assoc_flags(V), onehot(3), more="id_Bdif_idz_KS allocates only Kd_KS")
  call Deallocate_VBF_CS(V) ; V%id_Bdif_idz_KS = -1
  V%id_Bdif_idV_KS = 1 ; call Allocate_VBF_CS(fx%G, fx%GV, V)
  call check_int_array(error, assoc_flags(V), onehot(3), more="id_Bdif_idV_KS allocates only Kd_KS")
  call Deallocate_VBF_CS(V) ; V%id_Bdif_idV_KS = -1
  V%id_Bdif_bkgnd = 1 ; call Allocate_VBF_CS(fx%G, fx%GV, V)
  call check_int_array(error, assoc_flags(V), onehot(4), more="id_Bdif_bkgnd allocates only Kd_bkgnd")
  call Deallocate_VBF_CS(V) ; V%id_Bdif_bkgnd = -1
  V%id_Bdif_dz_bkgnd = 1 ; call Allocate_VBF_CS(fx%G, fx%GV, V)
  call check_int_array(error, assoc_flags(V), onehot(4), more="id_Bdif_dz_bkgnd allocates only Kd_bkgnd")
  call Deallocate_VBF_CS(V) ; V%id_Bdif_dz_bkgnd = -1
  V%id_Bdif_idz_bkgnd = 1 ; call Allocate_VBF_CS(fx%G, fx%GV, V)
  call check_int_array(error, assoc_flags(V), onehot(4), more="id_Bdif_idz_bkgnd allocates only Kd_bkgnd")
  call Deallocate_VBF_CS(V) ; V%id_Bdif_idz_bkgnd = -1
  V%id_Bdif_idV_bkgnd = 1 ; call Allocate_VBF_CS(fx%G, fx%GV, V)
  call check_int_array(error, assoc_flags(V), onehot(4), more="id_Bdif_idV_bkgnd allocates only Kd_bkgnd")
  call Deallocate_VBF_CS(V) ; V%id_Bdif_idV_bkgnd = -1
  V%id_Bdif_ddiff_temp = 1 ; call Allocate_VBF_CS(fx%G, fx%GV, V)
  call check_int_array(error, assoc_flags(V), onehot(5), more="id_Bdif_ddiff_temp allocates only Kd_ddiff_T")
  call Deallocate_VBF_CS(V) ; V%id_Bdif_ddiff_temp = -1
  V%id_Bdif_dz_ddiff_temp = 1 ; call Allocate_VBF_CS(fx%G, fx%GV, V)
  call check_int_array(error, assoc_flags(V), onehot(5), more="id_Bdif_dz_ddiff_temp allocates only Kd_ddiff_T")
  call Deallocate_VBF_CS(V) ; V%id_Bdif_dz_ddiff_temp = -1
  V%id_Bdif_idz_ddiff_temp = 1 ; call Allocate_VBF_CS(fx%G, fx%GV, V)
  call check_int_array(error, assoc_flags(V), onehot(5), more="id_Bdif_idz_ddiff_temp allocates only Kd_ddiff_T")
  call Deallocate_VBF_CS(V) ; V%id_Bdif_idz_ddiff_temp = -1
  V%id_Bdif_idV_ddiff_temp = 1 ; call Allocate_VBF_CS(fx%G, fx%GV, V)
  call check_int_array(error, assoc_flags(V), onehot(5), more="id_Bdif_idV_ddiff_temp allocates only Kd_ddiff_T")
  call Deallocate_VBF_CS(V) ; V%id_Bdif_idV_ddiff_temp = -1
  V%id_Bdif_ddiff_salt = 1 ; call Allocate_VBF_CS(fx%G, fx%GV, V)
  call check_int_array(error, assoc_flags(V), onehot(6), more="id_Bdif_ddiff_salt allocates only Kd_ddiff_S")
  call Deallocate_VBF_CS(V) ; V%id_Bdif_ddiff_salt = -1
  V%id_Bdif_dz_ddiff_salt = 1 ; call Allocate_VBF_CS(fx%G, fx%GV, V)
  call check_int_array(error, assoc_flags(V), onehot(6), more="id_Bdif_dz_ddiff_salt allocates only Kd_ddiff_S")
  call Deallocate_VBF_CS(V) ; V%id_Bdif_dz_ddiff_salt = -1
  V%id_Bdif_idV_ddiff_salt = 1 ; call Allocate_VBF_CS(fx%G, fx%GV, V)
  call check_int_array(error, assoc_flags(V), onehot(6), more="id_Bdif_idV_ddiff_salt allocates only Kd_ddiff_S")
  call Deallocate_VBF_CS(V) ; V%id_Bdif_idV_ddiff_salt = -1
  V%id_Bdif_leak = 1 ; call Allocate_VBF_CS(fx%G, fx%GV, V)
  call check_int_array(error, assoc_flags(V), onehot(7), more="id_Bdif_leak allocates only Kd_leak")
  call Deallocate_VBF_CS(V) ; V%id_Bdif_leak = -1
  V%id_Bdif_dz_leak = 1 ; call Allocate_VBF_CS(fx%G, fx%GV, V)
  call check_int_array(error, assoc_flags(V), onehot(7), more="id_Bdif_dz_leak allocates only Kd_leak")
  call Deallocate_VBF_CS(V) ; V%id_Bdif_dz_leak = -1
  V%id_Bdif_idz_leak = 1 ; call Allocate_VBF_CS(fx%G, fx%GV, V)
  call check_int_array(error, assoc_flags(V), onehot(7), more="id_Bdif_idz_leak allocates only Kd_leak")
  call Deallocate_VBF_CS(V) ; V%id_Bdif_idz_leak = -1
  V%id_Bdif_idV_leak = 1 ; call Allocate_VBF_CS(fx%G, fx%GV, V)
  call check_int_array(error, assoc_flags(V), onehot(7), more="id_Bdif_idV_leak allocates only Kd_leak")
  call Deallocate_VBF_CS(V) ; V%id_Bdif_idV_leak = -1
  V%id_Bdif_quad = 1 ; call Allocate_VBF_CS(fx%G, fx%GV, V)
  call check_int_array(error, assoc_flags(V), onehot(8), more="id_Bdif_quad allocates only Kd_quad")
  call Deallocate_VBF_CS(V) ; V%id_Bdif_quad = -1
  V%id_Bdif_dz_quad = 1 ; call Allocate_VBF_CS(fx%G, fx%GV, V)
  call check_int_array(error, assoc_flags(V), onehot(8), more="id_Bdif_dz_quad allocates only Kd_quad")
  call Deallocate_VBF_CS(V) ; V%id_Bdif_dz_quad = -1
  V%id_Bdif_idz_quad = 1 ; call Allocate_VBF_CS(fx%G, fx%GV, V)
  call check_int_array(error, assoc_flags(V), onehot(8), more="id_Bdif_idz_quad allocates only Kd_quad")
  call Deallocate_VBF_CS(V) ; V%id_Bdif_idz_quad = -1
  V%id_Bdif_idV_quad = 1 ; call Allocate_VBF_CS(fx%G, fx%GV, V)
  call check_int_array(error, assoc_flags(V), onehot(8), more="id_Bdif_idV_quad allocates only Kd_quad")
  call Deallocate_VBF_CS(V) ; V%id_Bdif_idV_quad = -1
  V%id_Bdif_itidal = 1 ; call Allocate_VBF_CS(fx%G, fx%GV, V)
  call check_int_array(error, assoc_flags(V), onehot(9), more="id_Bdif_itidal allocates only Kd_itidal")
  call Deallocate_VBF_CS(V) ; V%id_Bdif_itidal = -1
  V%id_Bdif_dz_itidal = 1 ; call Allocate_VBF_CS(fx%G, fx%GV, V)
  call check_int_array(error, assoc_flags(V), onehot(9), more="id_Bdif_dz_itidal allocates only Kd_itidal")
  call Deallocate_VBF_CS(V) ; V%id_Bdif_dz_itidal = -1
  V%id_Bdif_idz_itidal = 1 ; call Allocate_VBF_CS(fx%G, fx%GV, V)
  call check_int_array(error, assoc_flags(V), onehot(9), more="id_Bdif_idz_itidal allocates only Kd_itidal")
  call Deallocate_VBF_CS(V) ; V%id_Bdif_idz_itidal = -1
  V%id_Bdif_idV_itidal = 1 ; call Allocate_VBF_CS(fx%G, fx%GV, V)
  call check_int_array(error, assoc_flags(V), onehot(9), more="id_Bdif_idV_itidal allocates only Kd_itidal")
  call Deallocate_VBF_CS(V) ; V%id_Bdif_idV_itidal = -1
  V%id_Bdif_Froude = 1 ; call Allocate_VBF_CS(fx%G, fx%GV, V)
  call check_int_array(error, assoc_flags(V), onehot(10), more="id_Bdif_Froude allocates only Kd_Froude")
  call Deallocate_VBF_CS(V) ; V%id_Bdif_Froude = -1
  V%id_Bdif_dz_Froude = 1 ; call Allocate_VBF_CS(fx%G, fx%GV, V)
  call check_int_array(error, assoc_flags(V), onehot(10), more="id_Bdif_dz_Froude allocates only Kd_Froude")
  call Deallocate_VBF_CS(V) ; V%id_Bdif_dz_Froude = -1
  V%id_Bdif_idz_Froude = 1 ; call Allocate_VBF_CS(fx%G, fx%GV, V)
  call check_int_array(error, assoc_flags(V), onehot(10), more="id_Bdif_idz_Froude allocates only Kd_Froude")
  call Deallocate_VBF_CS(V) ; V%id_Bdif_idz_Froude = -1
  V%id_Bdif_idV_Froude = 1 ; call Allocate_VBF_CS(fx%G, fx%GV, V)
  call check_int_array(error, assoc_flags(V), onehot(10), more="id_Bdif_idV_Froude allocates only Kd_Froude")
  call Deallocate_VBF_CS(V) ; V%id_Bdif_idV_Froude = -1
  V%id_Bdif_slope = 1 ; call Allocate_VBF_CS(fx%G, fx%GV, V)
  call check_int_array(error, assoc_flags(V), onehot(11), more="id_Bdif_slope allocates only Kd_slope")
  call Deallocate_VBF_CS(V) ; V%id_Bdif_slope = -1
  V%id_Bdif_dz_slope = 1 ; call Allocate_VBF_CS(fx%G, fx%GV, V)
  call check_int_array(error, assoc_flags(V), onehot(11), more="id_Bdif_dz_slope allocates only Kd_slope")
  call Deallocate_VBF_CS(V) ; V%id_Bdif_dz_slope = -1
  V%id_Bdif_idz_slope = 1 ; call Allocate_VBF_CS(fx%G, fx%GV, V)
  call check_int_array(error, assoc_flags(V), onehot(11), more="id_Bdif_idz_slope allocates only Kd_slope")
  call Deallocate_VBF_CS(V) ; V%id_Bdif_idz_slope = -1
  V%id_Bdif_idV_slope = 1 ; call Allocate_VBF_CS(fx%G, fx%GV, V)
  call check_int_array(error, assoc_flags(V), onehot(11), more="id_Bdif_idV_slope allocates only Kd_slope")
  call Deallocate_VBF_CS(V) ; V%id_Bdif_idV_slope = -1
  V%id_Bdif_lowmode = 1 ; call Allocate_VBF_CS(fx%G, fx%GV, V)
  call check_int_array(error, assoc_flags(V), onehot(12), more="id_Bdif_lowmode allocates only Kd_lowmode")
  call Deallocate_VBF_CS(V) ; V%id_Bdif_lowmode = -1
  V%id_Bdif_dz_lowmode = 1 ; call Allocate_VBF_CS(fx%G, fx%GV, V)
  call check_int_array(error, assoc_flags(V), onehot(12), more="id_Bdif_dz_lowmode allocates only Kd_lowmode")
  call Deallocate_VBF_CS(V) ; V%id_Bdif_dz_lowmode = -1
  V%id_Bdif_idz_lowmode = 1 ; call Allocate_VBF_CS(fx%G, fx%GV, V)
  call check_int_array(error, assoc_flags(V), onehot(12), more="id_Bdif_idz_lowmode allocates only Kd_lowmode")
  call Deallocate_VBF_CS(V) ; V%id_Bdif_idz_lowmode = -1
  V%id_Bdif_idV_lowmode = 1 ; call Allocate_VBF_CS(fx%G, fx%GV, V)
  call check_int_array(error, assoc_flags(V), onehot(12), more="id_Bdif_idV_lowmode allocates only Kd_lowmode")
  call Deallocate_VBF_CS(V) ; V%id_Bdif_idV_lowmode = -1
  V%id_Bdif_Niku = 1 ; call Allocate_VBF_CS(fx%G, fx%GV, V)
  call check_int_array(error, assoc_flags(V), onehot(13), more="id_Bdif_Niku allocates only Kd_Niku")
  call Deallocate_VBF_CS(V) ; V%id_Bdif_Niku = -1
  V%id_Bdif_dz_Niku = 1 ; call Allocate_VBF_CS(fx%G, fx%GV, V)
  call check_int_array(error, assoc_flags(V), onehot(13), more="id_Bdif_dz_Niku allocates only Kd_Niku")
  call Deallocate_VBF_CS(V) ; V%id_Bdif_dz_Niku = -1
  V%id_Bdif_idz_Niku = 1 ; call Allocate_VBF_CS(fx%G, fx%GV, V)
  call check_int_array(error, assoc_flags(V), onehot(13), more="id_Bdif_idz_Niku allocates only Kd_Niku")
  call Deallocate_VBF_CS(V) ; V%id_Bdif_idz_Niku = -1
  V%id_Bdif_idV_Niku = 1 ; call Allocate_VBF_CS(fx%G, fx%GV, V)
  call check_int_array(error, assoc_flags(V), onehot(13), more="id_Bdif_idV_Niku allocates only Kd_Niku")
  call Deallocate_VBF_CS(V) ; V%id_Bdif_idV_Niku = -1
  V%id_Bdif_itides = 1 ; call Allocate_VBF_CS(fx%G, fx%GV, V)
  call check_int_array(error, assoc_flags(V), onehot(14), more="id_Bdif_itides allocates only Kd_itides")
  call Deallocate_VBF_CS(V) ; V%id_Bdif_itides = -1
  V%id_Bdif_dz_itides = 1 ; call Allocate_VBF_CS(fx%G, fx%GV, V)
  call check_int_array(error, assoc_flags(V), onehot(14), more="id_Bdif_dz_itides allocates only Kd_itides")
  call Deallocate_VBF_CS(V) ; V%id_Bdif_dz_itides = -1
  V%id_Bdif_idz_itides = 1 ; call Allocate_VBF_CS(fx%G, fx%GV, V)
  call check_int_array(error, assoc_flags(V), onehot(14), more="id_Bdif_idz_itides allocates only Kd_itides")
  call Deallocate_VBF_CS(V) ; V%id_Bdif_idz_itides = -1
  V%id_Bdif_idV_itides = 1 ; call Allocate_VBF_CS(fx%G, fx%GV, V)
  call check_int_array(error, assoc_flags(V), onehot(14), more="id_Bdif_idV_itides allocates only Kd_itides")
  call Deallocate_VBF_CS(V) ; V%id_Bdif_idV_itides = -1
  call test_fixture_end(fx)
end subroutine test_allocation

end module MOM_diagnose_KdWork_tests
