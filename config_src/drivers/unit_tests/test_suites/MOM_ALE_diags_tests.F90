! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the diagnostics of the ALE module, which are requested by the driver of this test so that they are
!! registered and posted: the interface heights before ALE, the interface motion and the layer thickness tendency of
!! the regridding, the tendencies of the tracers by remapping, and the change in the kinetic energy by remapping the
!! velocities.  FMS stops if a requested diagnostic is registered twice, so there is a single test.
module MOM_ALE_diags_tests

use MOM_ALE, only : ALE_CS, ALE_register_diags, pre_ALE_diagnostics, ALE_remap_tracers, ALE_remap_velocities
use MOM_ALE_tests, only : ale_state, set_state, end_state, start_ale, stop_ale, regrid_only, velocity_thicknesses
use MOM_ALE_tests, only : check_column_content
use MOM_diag_mediator, only : enable_averaging, disable_averaging
use MOM_open_boundary, only : ocean_OBC_type
use MOM_test_fixture, only : test_fixture_type
use MOM_tracer_registry, only : register_tracer_diagnostics
use MOM_testdrive_utils, only : check, check_real, check_real_array
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

contains

!> Collect the test of the ALE diagnostics
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("ALE diagnostics are registered and leave the remapped state as it would be", test_diags) ]
end subroutine collect_tests

!> Regrid and remap a state with all of the diagnostics requested and time averaging enabled.  The tracers conserve
!! their content in every column, and the velocities remapped with the diagnostics are the same as those remapped
!! with the same scheme for the columns, with and without the correction that conserves the kinetic energy, for which
!! the baroclinic part of the velocity is the remapped one multiplied by the ratio of the baroclinic velocities of the
!! two grids, or by 1.25 if that is larger.
subroutine test_diags(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(ALE_CS), pointer :: CS => NULL() ! The ALE control structure
  type(ocean_OBC_type), pointer :: OBC => NULL() ! No open boundaries
  type(ale_state), target :: st ! The model state
  real, allocatable :: h_new(:,:,:), dz(:,:,:), h0(:,:,:), T0(:,:,:), u0(:,:,:), v0(:,:,:) ! Fields
  real, allocatable :: u_a(:,:,:), v_a(:,:,:) ! The velocities remapped without the energy correction [L T-1 ~> m s-1]
  real, allocatable :: h_old_u(:,:,:), h_old_v(:,:,:), h_new_u(:,:,:), h_new_v(:,:,:) ! Thicknesses at faces
  real :: u_bt, ke_src, ke_tgt, scale, htot ! The barotropic velocity [L T-1], kinetic energies [H L2 T-2] and scaling
  integer :: i, j, k, m

  call start_ale(fx, "ale_diags_all", [character(len=60) :: 'REMAP_VEL_CONSERVE_KE = True'], CS)
  call set_state(fx, st)
  do m = 1, st%Reg%ntr ; st%Reg%Tr(m)%registry_diags = .true. ; enddo
  call register_tracer_diagnostics(st%Reg, st%h, fx%Time, fx%diag, fx%G, fx%GV, fx%US, .true., .false.)
  call ALE_register_diags(fx%Time, fx%G, fx%GV, fx%US, fx%diag, CS)
  do m = 1, st%Reg%ntr
    if (trim(st%Reg%Tr(m)%name) == "T") then
      call check(error, (st%Reg%Tr(m)%id_remap_conc > 0) .and. (st%Reg%Tr(m)%id_remap_cont > 0) .and. &
                 (st%Reg%Tr(m)%id_remap_cont_2d > 0), more="the remapping tendencies of the temperature are registered")
    else
      call check(error, (st%Reg%Tr(m)%id_remap_conc <= 0) .and. (st%Reg%Tr(m)%id_remap_cont <= 0) .and. &
                 (st%Reg%Tr(m)%id_remap_cont_2d <= 0), more="the remapping tendencies of tracers that are not "// &
                 "requested are not registered")
    endif
  enddo
  allocate(h0, source=st%h) ; allocate(T0, source=st%tv%T) ; u0 = st%u ; v0 = st%v
  call enable_averaging(100.0*fx%US%s_to_T, fx%Time, fx%diag)
  call pre_ALE_diagnostics(fx%G, fx%GV, fx%US, st%h, st%u, st%v, st%tv, CS)
  call regrid_only(fx, CS, st, h_new, dz)
  call ALE_remap_tracers(CS, fx%G, fx%GV, st%h, h_new, st%Reg, dt=100.0*fx%US%s_to_T)
  do j = fx%G%jsc, fx%G%jec ; do i = fx%G%isc, fx%G%iec
    call check_column_content(error, "remapping with diagnostics conserves temperature", h0(i,j,:), T0(i,j,:), &
                              h_new(i,j,:), st%tv%T(i,j,:))
  enddo ; enddo

  call velocity_thicknesses(fx, CS, st, h_new, h_old_u, h_old_v, h_new_u, h_new_v, OBC)
  ! The velocity is remapped without the correction for the kinetic energy first, with the diagnostics.
  call ALE_remap_velocities(CS, fx%G, fx%GV, h_old_u, h_old_v, h_new_u, h_new_v, st%u, st%v, &
                            dt=100.0*fx%US%s_to_T, allow_preserve_variance=.false.)
  allocate(u_a, source=st%u) ; allocate(v_a, source=st%v)
  do j = fx%G%jsc, fx%G%jec ; do i = fx%G%IscB, fx%G%IecB ; if (fx%G%mask2dCu(i,j) > 0.0) then
    call check_column_content(error, "zonal transport is conserved with the diagnostics", h_old_u(i,j,:), &
                              u0(i,j,:), h_new_u(i,j,:), u_a(i,j,:))
  endif ; enddo ; enddo
  ! Then with the correction, from the original velocities
  st%u(:,:,:) = u0(:,:,:) ; st%v(:,:,:) = v0(:,:,:)
  call ALE_remap_velocities(CS, fx%G, fx%GV, h_old_u, h_old_v, h_new_u, h_new_v, st%u, st%v, &
                            dt=100.0*fx%US%s_to_T, allow_preserve_variance=.true.)
  do j = fx%G%jsc, fx%G%jec ; do i = fx%G%IscB, fx%G%IecB ; if (fx%G%mask2dCu(i,j) > 0.0) then
    htot = sum(h_new_u(i,j,:))
    u_bt = sum(h_new_u(i,j,:)*u_a(i,j,:)) / (htot + fx%GV%H_subroundoff)
    ke_src = sum(h_old_u(i,j,:)*(u0(i,j,:) - u_bt)**2)
    ke_tgt = sum(h_new_u(i,j,:)*(u_a(i,j,:) - u_bt)**2)
    scale = 1.25 ; if (ke_src < 1.5625*ke_tgt) scale = sqrt(ke_src / ke_tgt)
    call check_real_array(error, st%u(i,j,:) - u_bt, scale * (u_a(i,j,:) - u_bt), &
                          thr=1.0e-12*maxval(abs(u_a(i,j,:))), &
                          more="the baroclinic zonal velocity is rescaled to conserve the kinetic energy")
  endif ; enddo ; enddo
  do j = fx%G%JscB, fx%G%JecB ; do i = fx%G%isc, fx%G%iec ; if (fx%G%mask2dCv(i,j) > 0.0) then
    htot = sum(h_new_v(i,j,:))
    u_bt = sum(h_new_v(i,j,:)*v_a(i,j,:)) / (htot + fx%GV%H_subroundoff)
    ke_src = sum(h_old_v(i,j,:)*(v0(i,j,:) - u_bt)**2)
    ke_tgt = sum(h_new_v(i,j,:)*(v_a(i,j,:) - u_bt)**2)
    scale = 1.25 ; if (ke_src < 1.5625*ke_tgt) scale = sqrt(ke_src / ke_tgt)
    call check_real_array(error, st%v(i,j,:) - u_bt, scale * (v_a(i,j,:) - u_bt), &
                          thr=1.0e-12*maxval(abs(v_a(i,j,:))), &
                          more="the baroclinic meridional velocity is rescaled to conserve the kinetic energy")
  endif ; enddo ; enddo
  call disable_averaging(fx%diag)
  deallocate(h_new, dz, h0, T0, u0, v0, u_a, v_a, h_old_u, h_old_v, h_new_u, h_new_v)
  call end_state(st)
  call stop_ale(fx, CS)
end subroutine test_diags

end module MOM_ALE_diags_tests
