! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the diagnostics of the energetic PBL parameterization.
!!
!! The driver that runs these tests requests every diagnostic that the module registers.  FMS stops a program
!! that registers a requested diagnostic twice, so the driver has a single test, which initializes the module once
!! with the options that register the optional diagnostics (the bottom boundary layer, the option diagnostics and
!! the Langmuir turbulence ones) and runs the 3-d driver with averaging enabled, so that the diagnostics are sent
!! to the diagnostic manager.  The diagnostics are not written anywhere that the test
!! reads back, so the test checks that the ids are registered and that the results of the driver do not depend on
!! whether the diagnostics are requested, by turning the ids off for a second run.
module MOM_energetic_PBL_diags_tests

use MOM_diag_mediator, only : enable_averaging, disable_averaging
use MOM_energetic_PBL, only : energetic_PBL_CS, energetic_PBL_end
use MOM_energetic_PBL_driver_tests, only : driver_result, set_up_state, run_driver, uniform_2d, eos_lines, dt_s
use MOM_EOS, only : EOS_type
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real_array
use MOM_variables, only : thermo_var_ptrs
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

contains

!> Collect the test of the ePBL diagnostics
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("ePBL diagnostics", test_diags) ]
end subroutine collect_tests

!> Turn off every diagnostic of the ePBL control structure
subroutine clear_ids(CS)
  type(energetic_PBL_CS), intent(inout) :: CS !< The ePBL control structure

  CS%id_Kd_ePBL_col_by_col = -1
  CS%id_ML_depth = -1 ; CS%id_hML_depth = -1 ; CS%id_TKE_wind = -1 ; CS%id_TKE_mixing = -1
  CS%id_ustar_ePBL = -1 ; CS%id_bflx_ePBL = -1
  CS%id_TKE_MKE = -1 ; CS%id_TKE_conv = -1 ; CS%id_TKE_forcing = -1
  CS%id_TKE_mech_decay = -1 ; CS%id_TKE_conv_decay = -1
  CS%id_Mixing_Length = -1 ; CS%id_Velocity_Scale = -1
  CS%id_Kd_BBL = -1 ; CS%id_BBL_Mix_Length = -1 ; CS%id_BBL_Vel_Scale = -1
  CS%id_TKE_BBL = -1 ; CS%id_TKE_BBL_mixing = -1 ; CS%id_TKE_BBL_decay = -1
  CS%id_ustar_BBL = -1 ; CS%id_bflx_BBL = -1 ; CS%id_BBL_decay_scale = -1 ; CS%id_BBL_depth = -1
  CS%id_mstar_sfc = -1 ; CS%id_mstar_BBL = -1 ; CS%id_LA_mod = -1 ; CS%id_LA = -1 ; CS%id_mstar_LT = -1
  CS%id_opt_diff_Kd_ePBL = -1 ; CS%id_opt_maxdiff_Kd_ePBL = -1 ; CS%id_opt_diff_hML_depth = -1
  CS%TKE_diagnostics = .false.
end subroutine clear_ids

!> All of the diagnostics are registered with positive ids, and the driver posts them without changing the
!! diffusivities or the boundary layer depths.  The Langmuir turbulence diagnostics are registered when the
!! module is initialized with it, but the driver needs wave information that the fixture does not provide, so
!! Langmuir turbulence is turned off again before the driver runs and its diagnostics are not posted.
subroutine test_diags(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(energetic_PBL_CS) :: CS ! The ePBL control structure
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable, target :: T3(:,:,:), S3(:,:,:) ! Temperature and salinity [C ~> degC] and [S ~> ppt]
  real, allocatable :: us(:,:), bf(:,:), tk(:,:), ub(:,:), lo(:,:), ls(:,:), td(:,:) ! Forcing and bottom layer fields
  type(driver_result) :: on, off ! The results with and without the diagnostics
  integer :: i, j

  call test_fixture_init(fx, "epbl_diags", [character(len=80) :: eos_lines, 'F_0 = 1.0e-4', &
      'EPBL_BBL_EFFIC = 0.2', 'EPBL_OPTIONS_DIFF = 1', 'EPBL_LT = True', 'EPBL_LANGMUIR_SCHEME = RESCALE'])
  call set_up_state(fx, CS, EOS, tv, T3, S3, 0.05)
  call check(error, CS%id_Kd_ePBL_col_by_col > 0, more="Kd_ePBL_col_by_col is registered")
  call check(error, CS%id_ML_depth > 0, more="ePBL_h_ML is registered")
  call check(error, CS%id_hML_depth > 0, more="h_ML is registered")
  call check(error, CS%id_ustar_ePBL > 0, more="ePBL_ustar is registered")
  call check(error, CS%id_bflx_ePBL > 0, more="ePBL_bflx is registered")
  call check(error, CS%id_TKE_wind > 0, more="ePBL_TKE_wind is registered")
  call check(error, CS%id_TKE_MKE > 0, more="ePBL_TKE_MKE is registered")
  call check(error, CS%id_TKE_conv > 0, more="ePBL_TKE_conv is registered")
  call check(error, CS%id_TKE_forcing > 0, more="ePBL_TKE_forcing is registered")
  call check(error, CS%id_TKE_mixing > 0, more="ePBL_TKE_mixing is registered")
  call check(error, CS%id_TKE_mech_decay > 0, more="ePBL_TKE_mech_decay is registered")
  call check(error, CS%id_TKE_conv_decay > 0, more="ePBL_TKE_conv_decay is registered")
  call check(error, CS%id_Mixing_Length > 0, more="Mixing_Length is registered")
  call check(error, CS%id_Velocity_Scale > 0, more="Velocity_Scale is registered")
  call check(error, CS%id_mstar_sfc > 0, more="MSTAR is registered")
  call check(error, CS%id_Kd_BBL > 0, more="Kd_ePBL_BBL is registered")
  call check(error, CS%id_BBL_Mix_Length > 0, more="BBL_Mixing_Length is registered")
  call check(error, CS%id_BBL_Vel_Scale > 0, more="BBL_Velocity_Scale is registered")
  call check(error, CS%id_BBL_depth > 0, more="h_BBL is registered")
  call check(error, CS%id_ustar_BBL > 0, more="ePBL_ustar_BBL is registered")
  call check(error, CS%id_BBL_decay_scale > 0, more="BBL_decay_scale is registered")
  call check(error, CS%id_TKE_BBL > 0, more="ePBL_BBL_TKE is registered")
  call check(error, CS%id_TKE_BBL_mixing > 0, more="ePBL_BBL_TKE_mixing is registered")
  call check(error, CS%id_TKE_BBL_decay > 0, more="ePBL_BBL_TKE_decay is registered")
  call check(error, CS%id_mstar_BBL > 0, more="MSTAR_BBL is registered")
  call check(error, CS%id_LA > 0, more="LA is registered")
  call check(error, CS%id_LA_mod > 0, more="LA_MOD is registered")
  call check(error, CS%id_mstar_LT > 0, more="MSTAR_LT is registered")
  call check(error, CS%id_opt_diff_Kd_ePBL > 0, more="ePBL_opt_diff_Kd_ePBL is registered")
  call check(error, CS%id_opt_maxdiff_Kd_ePBL > 0, more="ePBL_opt_maxdiff_Kd_ePBL is registered")
  call check(error, CS%id_opt_diff_hML_depth > 0, more="ePBL_opt_diff_h_ML is registered")
  call check(error, CS%TKE_diagnostics, .true., more="the TKE budget is calculated when its diagnostics are requested")

  CS%use_LT = .false.
  call uniform_2d(fx, 0.012, us) ; call uniform_2d(fx, 0.0, bf) ; call uniform_2d(fx, 0.5, tk)
  call uniform_2d(fx, 0.005, ub) ; call uniform_2d(fx, 4.0e-5, lo) ; call uniform_2d(fx, 0.0, ls)
  call uniform_2d(fx, 0.0, td)
  call enable_averaging(dt_s, fx%Time, fx%diag)
  call run_driver(fx, CS, tv, us, bf, on, tke1=tk, BBL_ustar=ub, BBL_loss=lo, BBL_loss_sqrtCd=ls, tidal_dis=td)
  call clear_ids(CS)
  call run_driver(fx, CS, tv, us, bf, off, tke1=tk, BBL_ustar=ub, BBL_loss=lo, BBL_loss_sqrtCd=ls, tidal_dis=td)

  call check(error, all(on%Kd(fx%G%isc,fx%G%jsc,:) >= 0.0) .and. (on%MLD1 > 0.0), .true., &
             more="the driver mixes and has a boundary layer")
  call check(error, on%BBLD1 > 0.0, .true., more="the bottom boundary layer has a depth")
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real_array(error, on%Kd(i,j,:), off%Kd(i,j,:), thr=0.0, &
                          more="diffusivity is unchanged by the diagnostics")
  enddo ; enddo
  call check_real_array(error, on%MLD(fx%G%isc:fx%G%iec,fx%G%jsc), off%MLD(fx%G%isc:fx%G%iec,fx%G%jsc), thr=0.0, &
                        more="boundary layer depth is unchanged by the diagnostics")
  call check_real_array(error, on%BBLD(fx%G%isc:fx%G%iec,fx%G%jsc), off%BBLD(fx%G%isc:fx%G%iec,fx%G%jsc), thr=0.0, &
                        more="bottom boundary layer depth is unchanged by the diagnostics")
  call disable_averaging(fx%diag)
  call energetic_PBL_end(CS)
  call test_fixture_end(fx)
end subroutine test_diags

end module MOM_energetic_PBL_diags_tests
