! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the diagnostics of the Jackson, Hallberg and Legg (2008) shear-driven mixing parameterization.
!!
!! The driver that runs these tests requests every diagnostic that the module registers, so that the
!! registration and the posting of the diagnostics are exercised.  FMS stops a program that registers a
!! requested diagnostic twice, so each driver has a single test, and the module is initialized once.  The
!! diagnostics are registered at tracer points when VERTEX_SHEAR is false and at vertices otherwise, so there is
!! one collection of tests for each.  Averaging is enabled so that the diagnostics are sent to the diagnostic
!! manager.  The diagnostics are not written anywhere that the test reads back, so the
!! tests check that the ids are registered, that the results do not depend on whether the diagnostics are
!! requested (by turning the ids off for a second run), and that they still agree with the column kernel.
module MOM_kappa_shear_diags_tests

use MOM_diag_mediator, only : enable_averaging, disable_averaging
use MOM_kappa_shear, only : Kappa_shear_CS
use MOM_kappa_shear_driver_tests, only : set_up_state, set_profile, run_tracer_driver, run_vertex_driver
use MOM_kappa_shear_driver_tests, only : kernel_column, kernel_mapped, f2_tracer, dt_s, eos_lines
use MOM_EOS, only : EOS_type
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real_array
use MOM_variables, only : thermo_var_ptrs
use testdrive, only : error_type, new_unittest, to_string, unittest_type

implicit none ; private

public :: collect_tests, collect_vertex_tests

contains

!> Collect the test of the diagnostics at tracer points
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("tracer-point diagnostics", test_tracer_diags) ]
end subroutine collect_tests

!> Collect the test of the diagnostics at vertices
subroutine collect_vertex_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("vertex diagnostics", test_vertex_diags) ]
end subroutine collect_vertex_tests

!> The diagnostics of the tracer-point driver are registered and posted without changing the results.
!! Turning the ids off gives the run without diagnostics, which must be bitwise identical.
subroutine test_tracer_diags(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(Kappa_shear_CS), pointer :: CS ! The kappa shear control structure
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable, target :: T3(:,:,:), S3(:,:,:) ! Temperature and salinity that tv points to [various]
  real, allocatable :: kappa(:,:,:), tke(:,:,:), kv(:,:,:) ! Results with diagnostics [various]
  real, allocatable :: kappa0(:,:,:), tke0(:,:,:), kv0(:,:,:) ! Results without diagnostics [various]
  real, allocatable :: hk(:), uk(:), vk(:), Tk(:), Sk(:), kexp(:), texp(:), tlast(:) ! Profiles and expected
  integer :: ids(6) ! The diagnostic ids of the control structure, to restore after the run without them
  integer :: i, j, nz

  call test_fixture_init(fx, "ks_tracer_diags", [character(len=60) :: eos_lines, 'USE_JACKSON_PARAM = True'])
  call set_up_state(fx, CS, EOS, tv, T3, S3)
  call check(error, CS%id_Kd_shear > 0, more="Kd_shear is registered")
  call check(error, CS%id_TKE > 0, more="TKE_shear is registered")
  call check(error, CS%id_N2_init > 0, more="N2_shear_in is registered")
  call check(error, CS%id_S2_init > 0, more="S2_shear_in is registered")
  call check(error, CS%id_N2_mean > 0, more="N2_shear_mean is registered")
  call check(error, CS%id_S2_mean > 0, more="S2_shear_mean is registered")
  call check(error, CS%id_Kd_vertex <= 0, more="Kd_shear_vertex is not registered at tracer points")
  nz = fx%GV%ke
  allocate(hk(nz), uk(nz), vk(nz), Tk(nz), Sk(nz), kexp(nz+1), texp(nz+1), tlast(nz+1))
  call set_profile(fx, 10.0, 0.02, 0.05 * 0.02**2, hk, uk, vk, Tk, Sk)
  call enable_averaging(dt_s, fx%Time, fx%diag)
  call run_tracer_driver(fx, CS, tv, hk, uk, vk, Tk, Sk, kappa, tke, kv)

  ids = [CS%id_Kd_shear, CS%id_TKE, CS%id_N2_init, CS%id_S2_init, CS%id_N2_mean, CS%id_S2_mean]
  CS%id_Kd_shear = -1 ; CS%id_TKE = -1 ; CS%id_N2_init = -1 ; CS%id_S2_init = -1
  CS%id_N2_mean = -1 ; CS%id_S2_mean = -1
  call run_tracer_driver(fx, CS, tv, hk, uk, vk, Tk, Sk, kappa0, tke0, kv0)
  CS%id_Kd_shear = ids(1) ; CS%id_TKE = ids(2) ; CS%id_N2_init = ids(3) ; CS%id_S2_init = ids(4)
  CS%id_N2_mean = ids(5) ; CS%id_S2_mean = ids(6)

  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real_array(error, kappa(i,j,:), kappa0(i,j,:), thr=0.0, &
                          more="diffusivity is unchanged by the diagnostics, column "//to_string(i)//","//to_string(j))
    call check_real_array(error, tke(i,j,:), tke0(i,j,:), thr=0.0, &
                          more="TKE is unchanged by the diagnostics, column "//to_string(i)//","//to_string(j))
    call check_real_array(error, kv(i,j,:), kv0(i,j,:), thr=0.0, &
                          more="viscosity is unchanged by the diagnostics, column "//to_string(i)//","//to_string(j))
    call kernel_column(fx, CS, tv, hk, uk, vk, Tk, Sk, f2_tracer(fx, i, j), 0.0, dt_s*fx%US%s_to_T, kexp, texp, tlast)
    call check_real_array(error, kappa(i,j,:), kexp * fx%GV%HZ_T_to_m2_s, thr=1.0e-12, &
                          more="diffusivity with diagnostics matches the kernel, "//to_string(i)//","//to_string(j))
  enddo ; enddo
  call disable_averaging(fx%diag)
  deallocate(CS) ; call test_fixture_end(fx)
end subroutine test_tracer_diags

!> The diagnostics of the vertex driver, including the vertex diffusivity, are registered and posted without
!! changing the results.
subroutine test_vertex_diags(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(Kappa_shear_CS), pointer :: CS ! The kappa shear control structure
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable, target :: T3(:,:,:), S3(:,:,:) ! Temperature and salinity that tv points to [various]
  real, allocatable :: kappa(:,:,:), tke(:,:,:), kv(:,:,:) ! Results with diagnostics [various]
  real, allocatable :: kappa0(:,:,:), tke0(:,:,:), kv0(:,:,:) ! Results without diagnostics [various]
  real, allocatable :: hk(:), uk(:), vk(:), Tk(:), Sk(:), kexp(:), texp(:) ! Profiles and expected
  logical, allocatable :: keep(:) ! True for layers with mass
  integer :: ids(7) ! The diagnostic ids of the control structure, to restore after the run without them
  integer :: nz, I0, J0

  call test_fixture_init(fx, "ks_vertex_diags", [character(len=60) :: eos_lines, 'USE_JACKSON_PARAM = True', &
                                                 'VERTEX_SHEAR = True'])
  call set_up_state(fx, CS, EOS, tv, T3, S3)
  call check(error, CS%KS_at_vertex, .true., more="vertex shear is on")
  call check(error, CS%id_Kd_shear > 0, more="Kd_shear is registered")
  call check(error, CS%id_Kd_vertex > 0, more="Kd_shear_vertex is registered")
  call check(error, CS%id_TKE > 0, more="TKE_shear is registered")
  call check(error, CS%id_N2_init > 0, more="N2_shear_in is registered")
  call check(error, CS%id_S2_init > 0, more="S2_shear_in is registered")
  call check(error, CS%id_N2_mean > 0, more="N2_shear_mean is registered")
  call check(error, CS%id_S2_mean > 0, more="S2_shear_mean is registered")
  nz = fx%GV%ke
  allocate(hk(nz), uk(nz), vk(nz), Tk(nz), Sk(nz), kexp(nz+1), texp(nz+1), keep(nz))
  keep(:) = .true.
  call set_profile(fx, 10.0, 0.02, 0.05 * 0.02**2, hk, uk, vk, Tk, Sk)
  call enable_averaging(dt_s, fx%Time, fx%diag)
  call run_vertex_driver(fx, CS, tv, hk, uk, vk, Tk, Sk, kappa, tke, kv)

  ids = [CS%id_Kd_shear, CS%id_TKE, CS%id_N2_init, CS%id_S2_init, CS%id_N2_mean, CS%id_S2_mean, CS%id_Kd_vertex]
  CS%id_Kd_shear = -1 ; CS%id_TKE = -1 ; CS%id_N2_init = -1 ; CS%id_S2_init = -1
  CS%id_N2_mean = -1 ; CS%id_S2_mean = -1 ; CS%id_Kd_vertex = -1
  call run_vertex_driver(fx, CS, tv, hk, uk, vk, Tk, Sk, kappa0, tke0, kv0)
  CS%id_Kd_shear = ids(1) ; CS%id_TKE = ids(2) ; CS%id_N2_init = ids(3) ; CS%id_S2_init = ids(4)
  CS%id_N2_mean = ids(5) ; CS%id_S2_mean = ids(6) ; CS%id_Kd_vertex = ids(7)

  call check_real_array(error, kappa(fx%G%isc,fx%G%jsc,:), kappa0(fx%G%isc,fx%G%jsc,:), thr=0.0, &
                        more="tracer-point diffusivity is unchanged by the diagnostics")
  do J0=fx%G%jsc,fx%G%jec-1 ; do I0=fx%G%isc,fx%G%iec-1
    call check_real_array(error, tke(I0,J0,:), tke0(I0,J0,:), thr=0.0, &
                          more="vertex TKE is unchanged by the diagnostics, "//to_string(I0)//","//to_string(J0))
    call check_real_array(error, kv(I0,J0,:), kv0(I0,J0,:), thr=0.0, &
                          more="vertex viscosity is unchanged by the diagnostics, "//to_string(I0)//","//to_string(J0))
    call kernel_mapped(fx, CS, tv, hk, uk, vk, Tk, Sk, keep, fx%G%Coriolis2Bu(I0,J0), 0.0, kexp, texp)
    call check_real_array(error, kv(I0,J0,:), kexp, thr=1.0e-12, &
                          more="vertex viscosity with diagnostics matches kernel, "//to_string(I0)//","//to_string(J0))
  enddo ; enddo
  call disable_averaging(fx%diag)
  deallocate(CS) ; call test_fixture_end(fx)
end subroutine test_vertex_diags

end module MOM_kappa_shear_diags_tests
