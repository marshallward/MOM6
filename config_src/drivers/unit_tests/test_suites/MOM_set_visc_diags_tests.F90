! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the diagnostics of the bottom and surface boundary layer viscosities.
!!
!! The driver that runs this test requests all of the diagnostics that set_visc_init registers, so that their
!! registration and posting are exercised.  FMS stops a program that registers a requested diagnostic twice, so
!! the module is initialized once.  The diagnostics are not read back, so the test checks that all of the ids are
!! registered, and that the results do not depend on whether the diagnostics are requested, by turning the ids
!! off for a second run.
module MOM_set_visc_diags_tests

use MOM_diag_mediator, only : enable_averaging, disable_averaging
use MOM_set_visc_tests, only : sv_state, sv_setup, sv_finish, set_flow, set_strat, run_bbl, run_ml
use MOM_set_visc_tests, only : set_forces, end_forces
use MOM_test_fixture, only : test_fixture_type
use MOM_testdrive_utils, only : check, check_real
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

real, parameter :: avg_s = 900.0 !< The averaging interval [s]

contains

!> Collect the test of the boundary layer diagnostics
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("boundary layer diagnostics", test_diags) ]
end subroutine collect_tests

!> Run the calculation of the bottom and surface boundary layers twice, with the diagnostics that are requested and
!! without them, and compare the results, which have to be bitwise identical, and have to be nonzero.
subroutine test_diags(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(sv_state), target :: st ! The state of the test
  real, allocatable :: t1(:,:), k1(:,:), t2(:,:), k2(:,:), r1(:,:,:), r2(:,:,:), m1(:,:), m2(:,:) ! The results of
        ! the first run: the thicknesses [Z ~> m] and viscosities [H Z T-1 ~> m2 s-1] at u- and v-points, the
        ! Rayleigh drag [T-1 ~> s-1] and the number of layers of the mixed layers [nondim]
  integer :: ipass ! The pass number

  call sv_setup(fx, st, "sv_diags", [character(len=60) :: 'CHANNEL_DRAG = True', 'DYNAMIC_VISCOUS_ML = True', &
                'BULK_RI_ML_VISC = 1.0'])
  call check(error, all([st%CS%id_bbl_thick_u, st%CS%id_kv_bbl_u, st%CS%id_bbl_u, st%CS%id_bbl_thick_v, &
             st%CS%id_kv_bbl_v, st%CS%id_bbl_v, st%CS%id_Ray_u, st%CS%id_Ray_v, st%CS%id_nkml_visc_u, &
             st%CS%id_nkml_visc_v] > 0), .true., more="all of the diagnostics are registered")
  call set_strat(fx, st, 0.5)
  call set_flow(fx, st, 0.2, 0.1)
  call set_forces(fx, st, 0.1, 0.05, 0.01)
  do ipass=1,2
    if (ipass == 2) then
      st%CS%id_bbl_thick_u = -1 ; st%CS%id_kv_bbl_u = -1 ; st%CS%id_bbl_u = -1
      st%CS%id_bbl_thick_v = -1 ; st%CS%id_kv_bbl_v = -1 ; st%CS%id_bbl_v = -1
      st%CS%id_Ray_u = -1 ; st%CS%id_Ray_v = -1 ; st%CS%id_nkml_visc_u = -1 ; st%CS%id_nkml_visc_v = -1
    endif
    call enable_averaging(avg_s, fx%Time, fx%diag)
    call run_bbl(fx, st)
    call run_ml(fx, st)
    call disable_averaging(fx%diag)
    if (ipass == 1) then
      allocate(t1, source=st%visc%bbl_thick_u(:,:)) ; allocate(k1, source=st%visc%Kv_bbl_u(:,:))
      allocate(t2, source=st%visc%bbl_thick_v(:,:)) ; allocate(k2, source=st%visc%Kv_bbl_v(:,:))
      allocate(r1, source=st%visc%Ray_u(:,:,:)) ; allocate(r2, source=st%visc%Ray_v(:,:,:))
      allocate(m1, source=st%visc%nkml_visc_u(:,:)) ; allocate(m2, source=st%visc%nkml_visc_v(:,:))
    endif
  enddo
  call check_real(error, maxval(abs(st%visc%bbl_thick_u - t1)), 0.0, thr=0.0, more="u thickness is unchanged")
  call check_real(error, maxval(abs(st%visc%Kv_bbl_u - k1)), 0.0, thr=0.0, more="u viscosity is unchanged")
  call check_real(error, maxval(abs(st%visc%bbl_thick_v - t2)), 0.0, thr=0.0, more="v thickness is unchanged")
  call check_real(error, maxval(abs(st%visc%Kv_bbl_v - k2)), 0.0, thr=0.0, more="v viscosity is unchanged")
  call check_real(error, maxval(abs(st%visc%Ray_u - r1)), 0.0, thr=0.0, more="u Rayleigh drag is unchanged")
  call check_real(error, maxval(abs(st%visc%Ray_v - r2)), 0.0, thr=0.0, more="v Rayleigh drag is unchanged")
  call check_real(error, maxval(abs(st%visc%nkml_visc_u - m1)), 0.0, thr=0.0, more="u mixed layer is unchanged")
  call check_real(error, maxval(abs(st%visc%nkml_visc_v - m2)), 0.0, thr=0.0, more="v mixed layer is unchanged")
  call check(error, maxval(t1) > 0.0 .and. maxval(k1) > 0.0 .and. maxval(r1) > 0.0 .and. maxval(m1) > 0.0, .true., &
             more="there are nonzero results to compare")
  call end_forces(st)
  call sv_finish(fx, st)
end subroutine test_diags

end module MOM_set_visc_diags_tests
