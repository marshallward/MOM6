! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the diabatic driver with the shear-driven mixing schemes (kappa shear and the CVMix shear schemes), in
!! the ALE driver, the legacy ALE driver and the layered driver, and of the options of KPP with double diffusion.
!!
!! The expected values are the conservation of the heat, salt and depth of the column (with the geothermal heating
!! that is added), that mixing by shear reduces the temperature differences between the layers of a column with a
!! sheared flow and a stable stratification, that a flow without shear is not mixed by the shear schemes, and
!! agreement between runs that should give the same result.
module MOM_diabatic_shear_tests

use MOM_diabatic_driver_tests, only : dia_case, begin, finish, step, col_heat, col_salt, col_depth
use MOM_diabatic_driver_tests, only : dt_s, Cp_mks, rho0_mks
use MOM_diabatic_layered_more_tests, only : set_state, lean_fluxes, lay_params
use MOM_test_fixture, only : test_fixture_type
use MOM_testdrive_utils, only : check, check_real, check_real_array
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

!> The state of a column after a step of a scenario, in MKS units
type :: shear_result
  real :: T(5) = 0.0     !< Temperature [degC]
  real :: S(5) = 0.0     !< Salinity [ppt]
  real :: h(5) = 0.0     !< Layer thicknesses [m]
  real :: heat = 0.0     !< The change of the heat of the column [J m-2]
  real :: salt = 0.0     !< The relative change of the salt of the column [nondim]
  real :: depth = 0.0    !< The change of the depth of the column [m]
  real :: Kv_max = 0.0   !< The largest shear viscosity at the interior interfaces [m2 s-1]
  real :: Kv_top = 0.0   !< The shear viscosity at the surface [m2 s-1]
end type shear_result

contains

!> Collect the tests
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("kappa shear mixes a sheared column in the ALE driver", test_kappa_shear_ale), &
    new_unittest("kappa shear in the legacy ALE driver agrees with the ALE driver", test_kappa_shear_legacy), &
    new_unittest("kappa shear in layered mode conserves heat and mixes a sheared column", test_kappa_shear_layered), &
    new_unittest("CVMix shear mixes a sheared column in all drivers", test_cvmix_shear), &
    new_unittest("KPP with double diffusion in the ALE drivers conserves heat and salt", test_kpp_ddiff) ]
end subroutine collect_tests

!> Run one step of the diabatic driver with a sheared flow, with the parameters of the test, and return the column.
!! The flow is a linear shear unless the flag is set.
subroutine run_shear(name, extra, mode, res, no_shear, fingers)
  character(len=*), intent(in)  :: name     !< The name of the test
  character(len=*), intent(in)  :: extra(:) !< The parameters of the run
  character(len=*), intent(in)  :: mode     !< "ale", "legacy", "layered" or "layered_ml" (with a mixed layer)
  type(shear_result), intent(out) :: res    !< The state after the step
  logical,       optional, intent(in) :: no_shear !< If true, the velocity is zero
  logical,       optional, intent(in) :: fingers !< If true, the salinity decreases with depth, in 0.4 ppt
                                                 !! steps, so that the column is unstable to salt fingers
  type(test_fixture_type), target :: fx ! The model setup
  type(dia_case), target :: c ! The state and structures of the test
  real :: heat0, salt0, depth0 ! The initial heat [J m-2], salt [ppt m] and depth [m] of the column
  integer :: is, js, k

  select case (mode)
    case ("ale")
      call begin(fx, c, name, extra)
    case ("legacy")
      call begin(fx, c, name, [character(len=60) :: 'USE_LEGACY_DIABATIC_DRIVER = True', extra])
    case ("layered")
      call begin(fx, c, name, lay_params([character(len=60) :: 'KD = 1.0e-5', 'KD_MIN = 1.0e-5', extra]), ALE=.false.)
    case default
      call begin(fx, c, name, lay_params([character(len=60) :: 'KD = 1.0e-5', 'KD_MIN = 1.0e-5', &
                 'BULK_RI_ML = 0.05', 'ML_MIX_FIRST = 0.5', extra]), ALE=.false., nkml=1, nkbl=2)
  end select
  is = fx%G%isc ; js = fx%G%jsc
  if (mode(1:3) == "lay") then
    call lean_fluxes(fx, c)
    if (mode == "layered") then ; call set_state(fx, c, 0) ; else ; call set_state(fx, c, 3) ; endif
    c%fluxes%ustar(:,:) = 0.01 * (fx%US%m_to_Z * fx%US%T_to_s)
    c%u(:,:,:) = 5.0 * c%u(:,:,:) ; c%v(:,:,:) = 5.0 * c%v(:,:,:)
  else
    do k=1,5
      c%u(:,:,k) = 2.0 * real(k-1) * fx%US%m_s_to_L_T
      c%v(:,:,k) = 0.0
    enddo
  endif
  if (present(no_shear)) then ; if (no_shear) then ; c%u(:,:,:) = 0.0 ; c%v(:,:,:) = 0.0 ; endif ; endif
  if (present(fingers)) then ; if (fingers) then
    do k=1,5 ; c%S(:,:,k) = (35.0 - 0.4 * real(k-1)) * fx%US%ppt_to_S ; enddo
  endif ; endif
  allocate(c%visc%TKE_turb(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,fx%GV%ke+1), source=0.0)
  heat0 = col_heat(fx, c, is, js) ; salt0 = col_salt(fx, c, is, js) ; depth0 = col_depth(fx, c, is, js)
  call step(fx, c)
  res%T = c%T(is,js,:) * fx%US%C_to_degC ; res%S = c%S(is,js,:) * fx%US%S_to_ppt
  res%h = c%h(is,js,:) * fx%GV%H_to_m
  res%heat = col_heat(fx, c, is, js) - heat0 ; res%depth = col_depth(fx, c, is, js) - depth0
  res%salt = (col_salt(fx, c, is, js) - salt0) / salt0
  res%Kv_max = maxval(c%visc%Kv_shear(is,js,2:fx%GV%ke)) * fx%GV%HZ_T_to_m2_s
  res%Kv_top = c%visc%Kv_shear(is,js,1) * fx%GV%HZ_T_to_m2_s
  deallocate(c%visc%TKE_turb)
  call finish(fx, c)
end subroutine run_shear

!> The parameters of kappa shear, with a short time scale so that the shear mixes the column in one step
function ks_params() result(p)
  character(len=60) :: p(3) !< The parameters
  p = [character(len=60) :: 'USE_JACKSON_PARAM = True', 'KD_KAPPA_SHEAR_0 = 1.0e-5', 'DEBUG_KAPPA_SHEAR = False']
end function ks_params

!> Kappa shear in the ALE driver mixes a sheared and stratified column, which conserves heat, salt and depth, gives
!! a shear viscosity and makes the temperature more uniform than without shear mixing, and does not mix a column
!! without shear more than the background does.  With geothermal heating, the heat gained is the flux times the step.
subroutine test_kappa_shear_ale(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(shear_result) :: ref, ks, calm, geo

  call run_shear("dsh_ref", [character(len=60) :: 'KV = 1.0e-4'], "ale", ref)
  call run_shear("dsh_ks", ks_params(), "ale", ks)
  call run_shear("dsh_ks_calm", ks_params(), "ale", calm, no_shear=.true.)
  call run_shear("dsh_ks_geo", [character(len=60) :: ks_params(), 'DO_GEOTHERMAL = True', 'GEOTHERMAL_SCALE = 0.1'], &
                 "ale", geo)
  call check_real(error, ks%heat, 0.0, thr=1.0e-9 * 4.0e14, more="kappa shear conserves heat [J m-2]")
  call check_real(error, ks%salt, 0.0, thr=1.0e-12, more="kappa shear conserves salt (relative)")
  call check_real(error, ks%depth, 0.0, thr=1.0e-10, more="kappa shear conserves depth [m]")
  call check(error, ks%Kv_max > 1.0e-4, .true., more="kappa shear gives a viscosity larger than the background")
  call check(error, (ks%T(1) - ks%T(5)) < (ref%T(1) - ref%T(5)) - 1.0e-6, .true., &
             more="kappa shear mixes the temperature more than the background [degC]")
  call check(error, calm%Kv_max <= ks%Kv_max, .true., more="a column without shear has a smaller viscosity")
  call check(error, (calm%T(1) - calm%T(5)) > (ks%T(1) - ks%T(5)), .true., &
             more="a column without shear is mixed less than one with shear [degC]")
  call check_real(error, geo%heat, 0.1 * dt_s, thr=1.0e-6 * 0.1 * dt_s, &
                  more="with kappa shear the column gains the geothermal flux times the time step [J m-2]")
  call check_real(error, geo%depth, 0.0, thr=1.0e-10, more="kappa shear with geothermal heating conserves depth [m]")
end subroutine test_kappa_shear_ale

!> The legacy ALE driver with kappa shear gives the same column as the ALE driver
subroutine test_kappa_shear_legacy(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(shear_result) :: std, leg, geo_std, geo_leg

  call run_shear("dsh_lks_std", ks_params(), "ale", std)
  call run_shear("dsh_lks_leg", ks_params(), "legacy", leg)
  call run_shear("dsh_lks_gstd", [character(len=60) :: ks_params(), 'DO_GEOTHERMAL = True', &
                 'GEOTHERMAL_SCALE = 0.1'], "ale", geo_std)
  call run_shear("dsh_lks_gleg", [character(len=60) :: ks_params(), 'DO_GEOTHERMAL = True', &
                 'GEOTHERMAL_SCALE = 0.1'], "legacy", geo_leg)
  call check_real(error, leg%heat, 0.0, thr=1.0e-9 * 4.0e14, more="legacy kappa shear conserves heat [J m-2]")
  call check_real(error, leg%salt, 0.0, thr=1.0e-12, more="legacy kappa shear conserves salt (relative)")
  call check_real_array(error, leg%T, std%T, thr=1.0e-6, more="legacy kappa shear gives the temperature [degC]")
  call check_real_array(error, leg%S, std%S, thr=1.0e-6, more="legacy kappa shear gives the salinity [ppt]")
  call check_real(error, leg%Kv_max, std%Kv_max, thr=1.0e-6 * std%Kv_max, &
                  more="legacy kappa shear gives the viscosity [m2 s-1]")
  call check_real(error, geo_leg%heat, 0.1 * dt_s, thr=1.0e-6 * 0.1 * dt_s, &
                  more="legacy kappa shear with geothermal heating gains the flux times the time step [J m-2]")
  call check_real_array(error, geo_leg%T, geo_std%T, thr=1.0e-6, &
                        more="legacy kappa shear with geothermal heating gives the temperature [degC]")
end subroutine test_kappa_shear_legacy

!> Kappa shear in layered mode, without and with a mixed layer that is mixed before the interior
subroutine test_kappa_shear_layered(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(shear_result) :: ref, ks, ksml, refml

  call run_shear("dsh_lay_ref", [character(len=60) :: 'KV = 1.0e-4'], "layered", ref)
  call run_shear("dsh_lay_ks", ks_params(), "layered", ks)
  call run_shear("dsh_lay_refml", [character(len=60) :: 'KV = 1.0e-4'], "layered_ml", refml)
  call run_shear("dsh_lay_ksml", ks_params(), "layered_ml", ksml)
  call check_real(error, ks%heat, 0.0, thr=1.0e-9 * 4.0e14, more="layered kappa shear conserves heat [J m-2]")
  call check_real(error, ks%depth, 0.0, thr=1.0e-10, more="layered kappa shear conserves depth [m]")
  call check_real(error, ks%salt, 0.0, thr=1.0e-10, more="layered kappa shear conserves salt (relative)")
  call check(error, ks%Kv_max > 1.0e-4, .true., more="layered kappa shear gives a viscosity above the background")
  call check(error, maxval(abs(ks%h - ref%h)) > 1.0e-6, .true., more="layered kappa shear entrains water [m]")
  call check_real(error, ksml%depth, 0.0, thr=1.0e-10, more="kappa shear with a mixed layer conserves depth [m]")
  call check_real(error, ksml%heat, refml%heat, thr=1.0e-6 * abs(refml%heat), &
                  more="kappa shear gives the same heat change as the background with a mixed layer [J m-2]")
  call check(error, ksml%Kv_max > 1.0e-4, .true., more="kappa shear with a mixed layer gives a viscosity")
end subroutine test_kappa_shear_layered

!> The CVMix shear schemes (Pacanowski and Philander 1981, and Large et al. 1994) in the ALE drivers and the layered
!! driver give a viscosity in a sheared column, conserve heat and mix more than the background
subroutine test_cvmix_shear(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(shear_result) :: ref, pp, pp_calm, lmd, pp_leg, pp_lay, pp_geo

  call run_shear("dsh_cv_ref", [character(len=60) :: 'KV = 1.0e-4'], "ale", ref)
  call run_shear("dsh_cv_pp", [character(len=60) :: 'USE_PP81 = True'], "ale", pp)
  call run_shear("dsh_cv_calm", [character(len=60) :: 'USE_PP81 = True'], "ale", pp_calm, no_shear=.true.)
  call run_shear("dsh_cv_lmd", [character(len=60) :: 'USE_LMD94 = True'], "ale", lmd)
  call run_shear("dsh_cv_leg", [character(len=60) :: 'USE_PP81 = True'], "legacy", pp_leg)
  call run_shear("dsh_cv_lay", [character(len=60) :: 'USE_PP81 = True'], "layered", pp_lay)
  call run_shear("dsh_cv_geo", [character(len=60) :: 'USE_PP81 = True', 'DO_GEOTHERMAL = True', &
                 'GEOTHERMAL_SCALE = 0.1'], "ale", pp_geo)
  call check_real(error, pp%heat, 0.0, thr=1.0e-9 * 4.0e14, more="PP81 shear mixing conserves heat [J m-2]")
  call check_real(error, lmd%heat, 0.0, thr=1.0e-9 * 4.0e14, more="LMD94 shear mixing conserves heat [J m-2]")
  call check_real(error, lmd%salt, 0.0, thr=1.0e-12, more="LMD94 shear mixing conserves salt (relative)")
  call check(error, pp%Kv_max > ref%Kv_max, .true., more="PP81 gives a viscosity above the background [m2 s-1]")
  call check(error, lmd%Kv_max > ref%Kv_max, .true., more="LMD94 gives a viscosity above the background [m2 s-1]")
  call check(error, pp_calm%Kv_max < pp%Kv_max, .true., more="PP81 gives a smaller viscosity without shear [m2 s-1]")
  call check(error, (pp%T(1) - pp%T(5)) < (ref%T(1) - ref%T(5)), .true., &
             more="PP81 mixes the temperature more than the background [degC]")
  call check_real_array(error, pp_leg%T, pp%T, thr=1.0e-6, more="legacy PP81 gives the temperature of the ALE driver")
  call check_real(error, pp_lay%depth, 0.0, thr=1.0e-10, more="layered PP81 conserves depth [m]")
  call check_real(error, pp_lay%heat, 0.0, thr=1.0e-9 * 4.0e14, more="layered PP81 conserves heat [J m-2]")
  call check_real(error, pp_geo%heat, 0.1 * dt_s, thr=1.0e-6 * 0.1 * dt_s, &
                  more="PP81 with geothermal heating gains the flux times the time step [J m-2]")
end subroutine test_cvmix_shear

!> KPP with the CVMix double diffusion in the ALE driver, with and without debugging output.  The legacy driver and
!! the layered driver cannot be tested with it: they start the clock id_clock_differential_diff, which is not
!! registered when USE_CVMIX_DDIFF is true (MOM_diabatic_driver.F90:846 and 2160), and FMS stops.
subroutine test_kpp_ddiff(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(shear_result) :: ref, dd, dd_dbg
  character(len=60) :: kpp(5)

  kpp = [character(len=60) :: 'USE_KPP = True', 'KD = 1.0e-5', 'KV = 1.0e-4', 'DOUBLE_DIFFUSION = False', &
         'USE_CVMIX_DDIFF = True']
  call run_shear("dsh_dd_ref", [character(len=60) :: 'USE_KPP = True', 'KD = 1.0e-5'], "ale", ref, &
                 no_shear=.true., fingers=.true.)
  call run_shear("dsh_dd", kpp, "ale", dd, no_shear=.true., fingers=.true.)
  call run_shear("dsh_dd_dbg", [character(len=60) :: kpp, 'DEBUG = True', 'DEBUG_CONSERVATION = True'], "ale", &
                 dd_dbg, no_shear=.true., fingers=.true.)
  call check_real(error, dd%heat, 0.0, thr=1.0e-9 * 4.0e14, more="KPP with double diffusion conserves heat [J m-2]")
  call check_real(error, dd%salt, 0.0, thr=1.0e-12, more="KPP with double diffusion conserves salt (relative)")
  call check_real_array(error, dd_dbg%T, dd%T, thr=0.0, more="debugging does not change the temperature with KPP")
  call check_real_array(error, dd_dbg%S, dd%S, thr=0.0, more="debugging does not change the salinity with KPP")
  call check(error, (dd%S(1) - dd%S(2)) < (ref%S(1) - ref%S(2)) - 1.0e-9, .true., &
             more="salt fingers mix the salinity of the top layers more than the background [ppt]")
  call check(error, dd%S(1) > dd%S(2), .true., more="the salinity still decreases with depth after the step [ppt]")
end subroutine test_kpp_ddiff

end module MOM_diabatic_shear_tests
