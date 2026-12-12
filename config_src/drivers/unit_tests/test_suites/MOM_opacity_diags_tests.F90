! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the diagnostics of the shortwave opacity code.
!!
!! The driver that runs these tests requests every diagnostic that opacity_init registers (the penetrating
!! shortwave flux, its visible part and the opacity of each band).  These are posted by set_opacity only when
!! averaging is enabled, which the tests do.  FMS stops a program that registers a requested diagnostic twice,
!! so each driver has a single test.  The visible penetrating flux is the sum of the first two bands for the
!! Manizza scheme and of all bands for the others, so there is one collection of tests for each.  The
!! diagnostics are not written anywhere that the tests read back, so they check that the ids are registered
!! and that the optics do not depend on whether the diagnostics are requested, by turning the ids off for a
!! second call.
module MOM_opacity_diags_tests

use MOM_diag_mediator, only : enable_averaging, disable_averaging
use MOM_opacity, only : opacity_CS, optics_type, opacity_init, opacity_end, set_opacity
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, check_real_array
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, collect_single_exp_tests

real, parameter :: dt_s = 1000.0 !< The averaging interval that is enabled for the diagnostics [s]

contains

!> Collect the test of the diagnostics with the Manizza scheme
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("Manizza opacity diagnostics", test_manizza_diags) ]
end subroutine collect_tests

!> Collect the test of the diagnostics with a single exponential scheme
subroutine collect_single_exp_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("single exponential opacity diagnostics", test_single_exp_diags) ]
end subroutine collect_single_exp_tests

!> With the Manizza scheme, the visible penetrating flux is the sum of the blue and red bands, and posting
!! the diagnostics does not change the optics.
subroutine test_manizza_diags(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(opacity_CS) :: CS ! The opacity control structure
  type(optics_type) :: optics ! The optics
  real, pointer :: sw_total(:,:), no_sw(:,:) ! The total shortwave and an unassociated pointer [Q R Z T-1 ~> W m-2]
  real, allocatable :: chl(:,:) ! The chlorophyll concentration [mg m-3]
  real, allocatable :: sw_on(:,:,:), op_on(:,:,:,:) ! The penetrating fluxes [Q R Z T-1 ~> W m-2] and opacities
                                    ! [Z-1 ~> m-1] with the diagnostics
  integer :: i, j, n

  call test_fixture_init(fx, "opac_diags_manizza", [character(len=60) :: 'VAR_PEN_SW = True', &
      'OPACITY_SCHEME = "MANIZZA_05"', 'PEN_SW_NBANDS = 3'])
  call opacity_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS, optics)
  call check(error, CS%id_sw_pen > 0, more="SW_pen is registered")
  call check(error, CS%id_sw_vis_pen > 0, more="SW_vis_pen is registered")
  call check(error, size(CS%id_opacity) == 3, more="there is a diagnostic id for each band")
  do n=1,min(3, size(CS%id_opacity))
    call check(error, CS%id_opacity(n) > 0, more="the opacity of each band is registered")
  enddo

  allocate(chl(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.2)
  allocate(sw_total(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=100.0*fx%US%W_m2_to_QRZ_T)
  no_sw => NULL() ! The unassociated pointer says that the component of the shortwave flux is not provided
  call enable_averaging(dt_s, fx%Time, fx%diag)
  call set_opacity(optics, sw_total, no_sw, no_sw, no_sw, no_sw, fx%G, fx%GV, fx%US, CS, chl_2d=chl)
  sw_on = optics%sw_pen_band ; op_on = optics%opacity_band
  CS%id_sw_pen = -1 ; CS%id_sw_vis_pen = -1 ; CS%id_opacity(:) = -1
  optics%sw_pen_band(:,:,:) = 0.0 ; optics%opacity_band(:,:,:,:) = 0.0
  call set_opacity(optics, sw_total, no_sw, no_sw, no_sw, no_sw, fx%G, fx%GV, fx%US, CS, chl_2d=chl)
  call disable_averaging(fx%diag)

  i = fx%G%isc ; j = fx%G%jsc
  call check_real_array(error, optics%sw_pen_band(:,i,j), sw_on(:,i,j), thr=0.0, &
                        more="penetrating fluxes are unchanged by the diagnostics")
  call check_real_array(error, optics%opacity_band(:,i,j,2), op_on(:,i,j,2), thr=0.0, &
                        more="opacities are unchanged by the diagnostics")
  call check_real(error, sum(optics%sw_pen_band(:,i,j)) * fx%US%QRZ_T_to_W_m2, 100.0, thr=1.0e-10, &
                  more="Manizza bands sum to the total shortwave [W m-2]")
  call opacity_end(CS, optics)
  call test_fixture_end(fx)
end subroutine test_manizza_diags

!> With a single exponential, the diagnostics are registered for its one band, and posting them does not change
!! the optics.
subroutine test_single_exp_diags(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(opacity_CS) :: CS ! The opacity control structure
  type(optics_type) :: optics ! The optics
  real, pointer :: sw_total(:,:), no_sw(:,:) ! The total shortwave and an unassociated pointer [Q R Z T-1 ~> W m-2]
  real, allocatable :: sw_on(:,:,:), op_on(:,:,:,:) ! The penetrating fluxes [Q R Z T-1 ~> W m-2] and opacities
                                    ! [Z-1 ~> m-1] with the diagnostics
  integer :: i, j, k

  call test_fixture_init(fx, "opac_diags_single", [character(len=60) :: 'VAR_PEN_SW = False', &
      'EXP_OPACITY_SCHEME = "SINGLE_EXP"', 'PEN_SW_SCALE = 20.0', 'PEN_SW_FRAC = 0.4', 'PEN_SW_NBANDS = 1'])
  call opacity_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS, optics)
  call check(error, CS%id_sw_pen > 0, more="SW_pen is registered")
  call check(error, CS%id_sw_vis_pen > 0, more="SW_vis_pen is registered")
  call check(error, size(CS%id_opacity) == 1, more="there is a diagnostic id for the band")
  call check(error, CS%id_opacity(1) > 0, more="the opacity of the band is registered")

  allocate(sw_total(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=250.0*fx%US%W_m2_to_QRZ_T)
  no_sw => NULL() ! The unassociated pointer says that the component of the shortwave flux is not provided
  call enable_averaging(dt_s, fx%Time, fx%diag)
  call set_opacity(optics, sw_total, no_sw, no_sw, no_sw, no_sw, fx%G, fx%GV, fx%US, CS)
  sw_on = optics%sw_pen_band ; op_on = optics%opacity_band
  CS%id_sw_pen = -1 ; CS%id_sw_vis_pen = -1 ; CS%id_opacity(:) = -1
  optics%sw_pen_band(:,:,:) = 0.0 ; optics%opacity_band(:,:,:,:) = 0.0
  call set_opacity(optics, sw_total, no_sw, no_sw, no_sw, no_sw, fx%G, fx%GV, fx%US, CS)
  call disable_averaging(fx%diag)

  i = fx%G%isc ; j = fx%G%jsc
  call check_real_array(error, optics%sw_pen_band(:,i,j), sw_on(:,i,j), thr=0.0, &
                        more="penetrating flux is unchanged by the diagnostics")
  do k=1,fx%GV%ke
    call check_real(error, optics%opacity_band(1,i,j,k) * fx%US%m_to_Z, 1.0/20.0, thr=1.0e-13, &
                    more="opacity is 1 / PEN_SW_SCALE [m-1], unchanged by the diagnostics")
  enddo
  call check_real(error, optics%sw_pen_band(1,i,j) * fx%US%QRZ_T_to_W_m2, 0.4*250.0, thr=1.0e-10, &
                  more="penetrating flux is PEN_SW_FRAC times the total [W m-2]")
  call check_real_array(error, optics%opacity_band(1,i,j,:), op_on(1,i,j,:), thr=0.0, &
                        more="opacities are unchanged by the diagnostics")
  call opacity_end(CS, optics)
  call test_fixture_end(fx)
end subroutine test_single_exp_diags

end module MOM_opacity_diags_tests
