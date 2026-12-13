! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the diagnostics of the geothermal heating.
!!
!! The driver that runs this test requests every diagnostic that geothermal_init registers (the buoyancy flux and the
!! tendencies of heat, temperature and thickness).  They are posted when averaging is enabled, which the test does.
!! FMS stops a program that registers a requested diagnostic twice, so the driver has a single test.  The posted
!! values are not read back, so the test checks that the ids are registered, and that the temperatures, thicknesses
!! and internal heat from both forms of the heating do not depend on whether the diagnostics are requested, by
!! repeating the calculation from the same state with the ids turned off.
module MOM_geothermal_diags_tests

use MOM_diag_mediator, only : enable_averaging, disable_averaging
use MOM_EOS, only : EOS_type, EOS_init
use MOM_geothermal, only : geothermal_CS, geothermal_init, geothermal_end
use MOM_geothermal, only : geothermal_in_place, geothermal_entraining
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_test_fixture, only : shared_grid_copy, save_shared_grid, restore_shared_grid
use MOM_testdrive_utils, only : check, check_real
use MOM_variables, only : thermo_var_ptrs
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

real, parameter :: dt_s = 1800.0     !< The time step used for the test [s]
character(len=60), parameter :: params_lines(6) = [ character(len=60) :: 'EQN_OF_STATE = "LINEAR"', &
    'RHO_T0_S0 = 1000.0', 'DRHO_DT = -0.2', 'DRHO_DS = 0.8', 'GEOTHERMAL_SCALE = 100.0', &
    'GEOTHERMAL_THICKNESS = 30.0'] !< The parameters of the linear equation of state and the heating

contains

!> Collect the test of the geothermal diagnostics
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("geothermal diagnostics", test_geothermal_diags) ]
end subroutine collect_tests

!> The diagnostics are registered, and posting them does not change the heating in place or the entraining heating.
subroutine test_geothermal_diags(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(geothermal_CS) :: CS ! The control structure
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable :: h(:,:,:), ea(:,:,:), eb(:,:,:) ! Thicknesses [H ~> m or kg m-2] and entrainment [H]
  real, allocatable :: T0(:,:,:), h0(:,:,:) ! The initial temperatures [C ~> degC] and thicknesses [H]
  real, allocatable :: T_on(:,:,:), h_on(:,:,:), Q_on(:,:), B_on(:,:), BFlx(:,:) ! The results with the diagnostics
  real, allocatable :: T_e_on(:,:,:), h_e_on(:,:,:), Q_e_on(:,:) ! The results of the entraining heating with them
  type(shared_grid_copy) :: gcopy ! The copy of the shared grids that is restored at the end
  integer :: k, isd, ied, jsd, jed

  call test_fixture_init(fx, "geo_diags", params_lines)
  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed
  call geothermal_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS, .false.)
  call check(error, CS%id_geothermal_buoyancy_flux > 0, more="the buoyancy flux is registered")
  call check(error, CS%id_internal_heat_heat_tendency > 0, more="the heat tendency is registered")
  call check(error, CS%id_internal_heat_temp_tendency > 0, more="the temperature tendency is registered")
  call check(error, CS%id_internal_heat_h_tendency > 0, more="the thickness tendency is registered")

  call EOS_init(fx%PF, EOS, fx%US)
  allocate(h(isd:ied,jsd:jed,5), source=20.0*fx%GV%m_to_H)
  allocate(ea(isd:ied,jsd:jed,5), source=0.0)
  allocate(eb(isd:ied,jsd:jed,5), source=0.0)
  allocate(tv%T(isd:ied,jsd:jed,5), source=0.0)
  allocate(tv%S(isd:ied,jsd:jed,5), source=35.0*fx%US%ppt_to_S)
  allocate(tv%internal_heat(isd:ied,jsd:jed), source=0.0)
  allocate(BFlx(isd:ied,jsd:jed), source=0.0)
  ! Layers 3 to 5 have densities of 1025, 1026 and 1027 kg m-3 and are isopycnal layers with those target densities.
  call save_shared_grid(fx, gcopy)
  fx%GV%nk_rho_varies = 2
  do k=1,5
    tv%T(:,:,k) = ((1028.0 - (1022.0 + real(k))) / 0.2) * fx%US%degC_to_C
    fx%GV%Rlay(k) = (1022.0 + real(k)) * fx%US%kg_m3_to_R
  enddo
  tv%eqn_of_state => EOS
  tv%C_p = 3992.0 * fx%US%J_kg_to_Q * fx%US%C_to_degC
  tv%P_Ref = 0.0
  T0 = tv%T ; h0 = h

  call enable_averaging(dt_s*fx%US%s_to_T, fx%Time, fx%diag)
  call geothermal_in_place(h, tv, dt_s*fx%US%s_to_T, fx%G, fx%GV, fx%US, CS, BFlx)
  T_on = tv%T ; h_on = h ; Q_on = tv%internal_heat ; B_on = BFlx
  ! The heat that is applied is the heat flux times the time step over the heat capacity [kg degC m-2].
  call check_real(error, Q_on(fx%G%isc,fx%G%jsc) * (fx%US%C_to_degC * fx%US%R_to_kg_m3 * fx%US%Z_to_m), &
                  100.0 * dt_s / 3992.0, rel=.true., thr=1.0e-9, more="the heat applied in place [kg degC m-2]")
  tv%T = T0 ; h = h0 ; tv%internal_heat(:,:) = 0.0 ; eb(:,:,:) = 0.0
  call geothermal_entraining(h, tv, dt_s*fx%US%s_to_T, ea, eb, fx%G, fx%GV, fx%US, CS)
  T_e_on = tv%T ; h_e_on = h ; Q_e_on = tv%internal_heat

  ! Repeat with the diagnostics turned off
  CS%id_geothermal_buoyancy_flux = -1 ; CS%id_internal_heat_heat_tendency = -1
  CS%id_internal_heat_temp_tendency = -1 ; CS%id_internal_heat_h_tendency = -1
  tv%T = T0 ; h = h0 ; tv%internal_heat(:,:) = 0.0 ; BFlx(:,:) = 0.0
  call geothermal_in_place(h, tv, dt_s*fx%US%s_to_T, fx%G, fx%GV, fx%US, CS, BFlx)
  call check_real(error, sum(abs(tv%T - T_on)), 0.0, thr=0.0, &
                    more="in place temperatures do not depend on the diagnostics")
  call check_real(error, sum(abs(h - h_on)), 0.0, thr=0.0, more="in place thicknesses do not depend on the diagnostics")
  call check_real(error, sum(abs(tv%internal_heat - Q_on)), 0.0, thr=0.0, &
                  more="in place internal heat does not depend on the diagnostics")
  call check_real(error, sum(abs(BFlx - B_on)), 0.0, thr=0.0, more="buoyancy flux does not depend on the diagnostics")
  call check(error, sum(abs(T_on - T0)) > 0.0, more="the heating in place changed the temperature")
  tv%T = T0 ; h = h0 ; tv%internal_heat(:,:) = 0.0
  call geothermal_entraining(h, tv, dt_s*fx%US%s_to_T, ea, eb, fx%G, fx%GV, fx%US, CS)
  call check_real(error, sum(abs(tv%T - T_e_on)), 0.0, thr=0.0, &
                  more="entraining temperatures do not depend on the diagnostics")
  call check_real(error, sum(abs(h - h_e_on)), 0.0, thr=0.0, &
                    more="entraining thicknesses do not depend on the diagnostics")
  call check_real(error, sum(abs(tv%internal_heat - Q_e_on)), 0.0, thr=0.0, &
                  more="entraining internal heat does not depend on the diagnostics")
  call check(error, sum(abs(h_e_on - h0)) > 0.0, more="the entraining heating moved water")
  call disable_averaging(fx%diag)

  call restore_shared_grid(fx, gcopy)
  deallocate(tv%T, tv%S, tv%internal_heat)
  call geothermal_end(CS)
  call test_fixture_end(fx)
end subroutine test_geothermal_diags

end module MOM_geothermal_diags_tests
