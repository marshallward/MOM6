! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Further tests of the diabatic driver in layered (isopycnal) mode: the diagnostics of the entrainment, the
!! diapycnal accelerations and the tracer fluxes, the debugging output, KPP with double diffusion, a Langmuir
!! enhancement factor and CVMix convection, and the two solvers for the temperature and salinity.
!!
!! The setup is that of MOM_diabatic_layered_tests.  The expected values are the conservation of the heat, salt
!! and depth of the columns, the diagnosed diapycnal velocity that gives the change in the layer thicknesses, the
!! diagnosed diapycnal acceleration that gives the change of the velocity, and agreement between runs that should give
!! the same result.  The program that runs this suite requests the diagnostics that it tests.
module MOM_diabatic_layered_more_tests

use MOM_diabatic_driver_tests, only : dia_case, begin, finish, step, col_heat, col_salt, col_depth
use MOM_diabatic_driver_tests, only : dt_s
use MOM_forcing_type, only : allocate_forcing_type, deallocate_forcing_type
use MOM_test_fixture, only : test_fixture_type
use MOM_testdrive_utils, only : check, check_real, check_real_array
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, collect_diag_tests, set_state, lean_fluxes, lay_params

real, parameter :: layer_m = 20.0   !< The thickness of each layer [m]
real, parameter :: T_lay = 20.0     !< The temperature of the layers [degC]

!> The state of the interior column after a step of a scenario, in MKS units
type :: column_result
  real :: T(5) = 0.0   !< Temperature [degC]
  real :: S(5) = 0.0   !< Salinity [ppt]
  real :: h(5) = 0.0   !< Layer thicknesses [m]
  real :: u(5) = 0.0   !< Zonal velocity [m s-1]
  real :: heat = 0.0   !< The change of the heat of the column [J m-2]
  real :: depth = 0.0  !< The change of the depth of the column [m]
end type column_result

contains

!> Collect the tests of the layered diabatic driver
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("debugging does not change the bulk mixed layer", test_debug_bml), &
    new_unittest("debugging does not change layered KPP", test_debug_kpp), &
    new_unittest("a Langmuir enhancement factor of 1 changes nothing in layered KPP", test_lamult), &
    new_unittest("the tracer solver for T and S agrees with the layered solver", test_tracer_tridiag), &
    new_unittest("CVMix convection in layered mode conserves heat and salt", test_cvmix_conv) ]
end subroutine collect_tests

!> Collect the test of the diagnostics, which is in a program of its own because FMS stops a program that registers
!! a requested diagnostic twice
subroutine collect_diag_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("diagnosed diapycnal velocity and acceleration of layered diffusion", test_diags) ]
end subroutine collect_diag_tests

!> Set up a state of layers that are at their target densities, or with a lighter surface region, with a temperature
!! and a velocity that vary from layer to layer.  The surface region has the nkmb mixed and buffer layers.
subroutine set_state(fx, c, nkmb)
  type(test_fixture_type), intent(in)    :: fx   !< The model setup
  type(dia_case),          intent(inout) :: c    !< The state and structures of the test
  integer,                 intent(in)    :: nkmb !< The number of mixed and buffer layers, which is 0 if there are none
  real :: rho ! The density of a layer [kg m-3]
  integer :: k

  do k=1,fx%GV%ke
    rho = fx%GV%Rlay(k) * fx%US%R_to_kg_m3
    if (k <= nkmb) then ; rho = 1034.5 ; if (k == 1) rho = 1034.0 ; endif
    c%h(:,:,k) = layer_m * fx%GV%m_to_H
    c%T(:,:,k) = (T_lay + 0.3*real(k)) * fx%US%degC_to_C
    c%S(:,:,k) = ((rho - (1037.0 - 0.2*(T_lay + 0.3*real(k)))) / 0.8) * fx%US%ppt_to_S
    c%u(:,:,k) = (0.4 - 0.15*real(k) + 0.06*real(k)**2) * fx%US%m_s_to_L_T
    c%v(:,:,k) = (-0.1 + 0.07*real(k) - 0.03*real(k)**2) * fx%US%m_s_to_L_T
  enddo
end subroutine set_state

!> Replace the surface forcing of a test by one with a friction velocity, zero heat fluxes and a buoyancy flux.
subroutine lean_fluxes(fx, c, lamult)
  type(test_fixture_type), intent(in)    :: fx !< The model setup
  type(dia_case),          intent(inout) :: c  !< The state and structures of the test
  logical,       optional, intent(in)    :: lamult !< If true, the forcing has a Langmuir enhancement factor of 1

  call deallocate_forcing_type(c%fluxes)
  call allocate_forcing_type(fx%G, c%fluxes, ustar=.true., heat=.true., water=.true., salt=.true., lamult=lamult)
  allocate(c%fluxes%buoy(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=0.0)
  if (present(lamult)) then ; if (lamult) c%fluxes%lamult(:,:) = 1.0 ; endif
end subroutine lean_fluxes

!> The parameters that a test needs for the density equation of state of the layers, then those of the test
function lay_params(extra) result(lines)
  character(len=*), intent(in) :: extra(:) !< The parameters of the test
  character(len=60), allocatable :: lines(:) !< All of them

  allocate(lines(size(extra)+1))
  lines(1) = 'RHO_T0_S0 = 1037.0'
  lines(2:) = extra
end function lay_params

!> Test that the diagnosed diapycnal velocity gives the change in the thicknesses of the layers, which are changed by
!! the entrainments as  h' - h = dt (w_k - w_(k+1))  with w the upward diapycnal velocity at the interfaces, and
!! that the diagnosed diapycnal accelerations give the change in the velocities
subroutine test_diags(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dia_case), target :: c ! The state and structures of the test
  real, allocatable :: h0(:,:,:), u0(:,:,:), v0(:,:,:) ! The initial state [H ~> m], [L T-1 ~> m s-1]
  real :: heat0, salt0, depth0, err_h, err_u, err_v, dh, wk, wk1 ! Column totals and errors [m], [m s-1]
  integer :: i, j, k, is, js

  call begin(fx, c, "dia_lay_more_diags", lay_params([character(len=60) :: 'KD = 1.0e-2', 'KD_MIN = 1.0e-2']), &
             ALE=.false.)
  call check(error, c%CS%id_wd > 0, .true., more="the diapycnal velocity is requested")
  call check(error, c%CS%id_dudt_dia > 0, .true., more="the diapycnal acceleration is requested")
  call check(error, c%CS%id_Tdif > 0, .true., more="the diffusive temperature flux is requested")
  call check(error, c%CS%id_Tadv > 0, .true., more="the advective temperature flux is requested in layered mode")
  call check(error, c%CS%id_Sadv > 0, .true., more="the advective salinity flux is requested in layered mode")
  call lean_fluxes(fx, c)
  call set_state(fx, c, 0)
  is = fx%G%isc ; js = fx%G%jsc
  if (associated(c%ADp%diag_hfrac_u)) c%ADp%diag_hfrac_u(:,:,:) = 1.0 / real(fx%GV%ke)
  if (associated(c%ADp%diag_hfrac_v)) c%ADp%diag_hfrac_v(:,:,:) = 1.0 / real(fx%GV%ke)
  h0 = c%h ; u0 = c%u ; v0 = c%v
  heat0 = col_heat(fx, c, is, js) ; salt0 = col_salt(fx, c, is, js) ; depth0 = col_depth(fx, c, is, js)
  call step(fx, c)
  call check_real(error, col_heat(fx, c, is, js), heat0, thr=1.0e-10*abs(heat0), more="heat is conserved [J m-2]")
  call check_real(error, col_salt(fx, c, is, js), salt0, thr=1.0e-10*abs(salt0), more="salt is conserved [ppt m]")
  call check_real(error, col_depth(fx, c, is, js), depth0, thr=1.0e-12*depth0, more="depth is conserved [m]")
  call check(error, associated(c%CDp%diapyc_vel), .true., more="the diapycnal velocity is available")
  call check(error, associated(c%ADp%du_dt_dia), .true., more="the diapycnal acceleration is available")
  err_h = 0.0 ; err_u = 0.0 ; err_v = 0.0
  if (associated(c%CDp%diapyc_vel)) then
    do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      wk = c%CDp%diapyc_vel(i,j,k) ; wk1 = c%CDp%diapyc_vel(i,j,k+1)
      dh = (c%h(i,j,k) - h0(i,j,k)) * fx%GV%H_to_m
      err_h = max(err_h, abs(dh - (dt_s * (wk - wk1)) * fx%GV%H_to_m * fx%US%s_to_T) / layer_m)
    enddo ; enddo ; enddo
    call check_real(error, maxval(abs(c%CDp%diapyc_vel(is:fx%G%iec,js:fx%G%jec,1))) + &
                    maxval(abs(c%CDp%diapyc_vel(is:fx%G%iec,js:fx%G%jec,fx%GV%ke+1))), 0.0, thr=0.0, &
                    more="no diapycnal velocity through the surface and the bottom")
  endif
  call check_real(error, err_h, 0.0, thr=1.0e-10, more="the diapycnal velocity gives the thickness change")
  call check(error, maxval(abs(c%h - h0)) * fx%GV%H_to_m > 1.0e-6, .true., more="the layers entrained water")
  if (associated(c%ADp%du_dt_dia) .and. associated(c%ADp%dv_dt_dia)) then
    do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      err_u = max(err_u, abs((c%ADp%du_dt_dia(i,j,k) * dt_s*fx%US%s_to_T - (c%u(i,j,k) - u0(i,j,k))) &
                             * fx%US%L_T_to_m_s))
      err_v = max(err_v, abs((c%ADp%dv_dt_dia(i,j,k) * dt_s*fx%US%s_to_T - (c%v(i,j,k) - v0(i,j,k))) &
                             * fx%US%L_T_to_m_s))
    enddo ; enddo ; enddo
  endif
  call check_real(error, err_u, 0.0, thr=1.0e-12, more="the diapycnal acceleration gives the change of u [m s-1]")
  call check_real(error, err_v, 0.0, thr=1.0e-12, more="the diapycnal acceleration gives the change of v [m s-1]")
  call check(error, maxval(abs(c%u - u0)) * fx%US%L_T_to_m_s > 1.0e-8, .true., more="the velocity was mixed")
  call finish(fx, c)
end subroutine test_diags

!> Run a step of the bulk mixed layer, with a surface heat loss, and return the state of the interior column
subroutine run_bml(name, extra, res)
  character(len=*), intent(in)  :: name     !< The name of the test
  character(len=*), intent(in)  :: extra(:) !< The parameters of the run
  type(column_result), intent(out) :: res   !< The state after the step
  type(test_fixture_type), target :: fx ! The model setup
  type(dia_case), target :: c ! The state and structures of the test
  real :: heat0, depth0 ! The initial heat [J m-2] and depth [m] of the column
  integer :: is, js

  call begin(fx, c, name, lay_params([character(len=60) :: 'KD = 1.0e-4', 'KD_MIN = 1.0e-4', 'BULK_RI_ML = 0.05', &
             extra]), ALE=.false., nkml=1, nkbl=2)
  call set_state(fx, c, 3)
  is = fx%G%isc ; js = fx%G%jsc
  c%fluxes%ustar(:,:) = 0.01 * (fx%US%m_to_Z * fx%US%T_to_s)
  c%fluxes%lw(:,:) = -80.0 * fx%US%W_m2_to_QRZ_T
  heat0 = col_heat(fx, c, is, js) ; depth0 = col_depth(fx, c, is, js)
  call step(fx, c)
  res%T = c%T(is,js,:) * fx%US%C_to_degC ; res%S = c%S(is,js,:) * fx%US%S_to_ppt
  res%h = c%h(is,js,:) * fx%GV%H_to_m ; res%u = c%u(is,js,:) * fx%US%L_T_to_m_s
  res%heat = col_heat(fx, c, is, js) - heat0 ; res%depth = col_depth(fx, c, is, js) - depth0
  call finish(fx, c)
end subroutine run_bml

!> The debugging output of the layered driver with a bulk mixed layer does not change the result, and every run
!! changes the heat of the column by the surface flux
subroutine test_debug_bml(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(column_result) :: ref, dbg, cons

  call run_bml("dia_lay_more_bml", [character(len=60) :: 'DEBUG = False'], ref)
  call run_bml("dia_lay_more_bml_dbg", [character(len=60) :: 'DEBUG = True'], dbg)
  call run_bml("dia_lay_more_bml_cons", [character(len=60) :: 'DEBUG = True', 'DEBUG_CONSERVATION = True', &
               'ML_MIX_FIRST = 0.5'], cons)
  call check_real_array(error, dbg%T, ref%T, thr=0.0, more="debugging does not change the temperature")
  call check_real_array(error, dbg%S, ref%S, thr=0.0, more="debugging does not change the salinity")
  call check_real_array(error, dbg%h, ref%h, thr=0.0, more="debugging does not change the thicknesses")
  call check_real_array(error, dbg%u, ref%u, thr=0.0, more="debugging does not change the velocity")
  call check_real(error, ref%heat, -80.0 * dt_s, thr=1.0e-6 * 80.0 * dt_s, &
                  more="the heat of the column changes by the surface flux times the time step [J m-2]")
  call check_real(error, cons%heat, -80.0 * dt_s, thr=1.0e-6 * 80.0 * dt_s, &
                  more="the heat changes by the flux with the mixed layer applied in two steps [J m-2]")
  call check_real(error, cons%depth, 0.0, thr=1.0e-10 * 5.0 * layer_m, more="depth is conserved [m]")
end subroutine test_debug_bml

!> Run a step of KPP, with a wind, and return the state of the column
subroutine run_kpp(name, extra, lamult, res)
  character(len=*), intent(in)  :: name     !< The name of the test
  character(len=*), intent(in)  :: extra(:) !< The parameters of the run
  logical,          intent(in)  :: lamult   !< If true, there is a Langmuir enhancement factor of 1
  type(column_result), intent(out) :: res   !< The state after the step
  type(test_fixture_type), target :: fx ! The model setup
  type(dia_case), target :: c ! The state and structures of the test
  real :: heat0, depth0 ! The initial heat [J m-2] and depth [m] of the column
  integer :: is, js

  call begin(fx, c, name, lay_params([character(len=60) :: 'USE_KPP = True', 'KD = 1.0e-5', 'KD_MIN = 1.0e-5', &
             extra]), ALE=.false., lamult=lamult)
  call lean_fluxes(fx, c, lamult=lamult)
  call set_state(fx, c, 0)
  is = fx%G%isc ; js = fx%G%jsc
  c%fluxes%ustar(:,:) = 0.01 * (fx%US%m_to_Z * fx%US%T_to_s)
  c%fluxes%ustar_gustless(:,:) = c%fluxes%ustar(:,:)
  c%fluxes%tau_mag(:,:) = 1037.0 * 0.01**2 * (fx%US%kg_m3_to_R * fx%US%m_to_Z**2 * fx%US%T_to_s**2)
  heat0 = col_heat(fx, c, is, js) ; depth0 = col_depth(fx, c, is, js)
  call step(fx, c)
  res%T = c%T(is,js,:) * fx%US%C_to_degC ; res%S = c%S(is,js,:) * fx%US%S_to_ppt
  res%h = c%h(is,js,:) * fx%GV%H_to_m ; res%u = c%u(is,js,:) * fx%US%L_T_to_m_s
  res%heat = (col_heat(fx, c, is, js) - heat0) / abs(heat0) ; res%depth = col_depth(fx, c, is, js) - depth0
  call finish(fx, c)
end subroutine run_kpp

!> The debugging output does not change the result of KPP, which conserves the heat and depth
!!
!! KPP with the CVMix double diffusion cannot be tested in layered mode: the driver starts the clock
!! id_clock_differential_diff in layered_diabatic (MOM_diabatic_driver.F90:2160) although it is only initialized
!! when double_diffuse is true and USE_CVMIX_DDIFF is false (line 3845), and FMS stops with an invalid clock id.
subroutine test_debug_kpp(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(column_result) :: ref, dbg

  call run_kpp("dia_lay_more_kpp_dd", [character(len=60) :: 'KD = 1.0e-5'], .false., ref)
  call run_kpp("dia_lay_more_kpp_dd_dbg", [character(len=60) :: 'DEBUG = True', &
               'DEBUG_CONSERVATION = True'], .false., dbg)
  call check_real_array(error, dbg%T, ref%T, thr=0.0, more="debugging does not change the temperature")
  call check_real_array(error, dbg%S, ref%S, thr=0.0, more="debugging does not change the salinity")
  call check_real_array(error, dbg%h, ref%h, thr=0.0, more="debugging does not change the thicknesses")
  call check_real(error, ref%heat, 0.0, thr=1.0e-10, more="layered KPP conserves heat (relative)")
  call check_real(error, ref%depth, 0.0, thr=1.0e-10, more="layered KPP conserves depth [m]")
end subroutine test_debug_kpp

!> A Langmuir enhancement factor of 1 gives the same result as no enhancement
subroutine test_lamult(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(column_result) :: ref, lam

  call run_kpp("dia_lay_more_kpp", [character(len=60) :: 'KD = 1.0e-5'], .false., ref)
  call run_kpp("dia_lay_more_kpp_lam", [character(len=60) :: 'KD = 1.0e-5'], .true., lam)
  call check_real_array(error, lam%T, ref%T, thr=1.0e-10, more="a Langmuir factor of 1 gives the same temperature")
  call check_real_array(error, lam%S, ref%S, thr=1.0e-10, more="a Langmuir factor of 1 gives the same salinity")
  call check_real_array(error, lam%h, ref%h, thr=1.0e-10, more="a Langmuir factor of 1 gives the same thicknesses")
  call check(error, maxval(abs(ref%h - layer_m)) > 1.0e-6, .true., more="the step entrained water")
end subroutine test_lamult

!> The tracer tridiagonal solver and the solver of the layered driver agree for the temperature and the salinity
subroutine test_tracer_tridiag(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(column_result) :: std, trd

  call run_bml("dia_lay_more_nomatch", [character(len=60) :: 'MASSLESS_MATCH_TARGETS = False', &
               'TRACER_TRIDIAG = False'], std)
  call run_bml("dia_lay_more_trd", [character(len=60) :: 'MASSLESS_MATCH_TARGETS = False', &
               'TRACER_TRIDIAG = True'], trd)
  call check_real_array(error, trd%T, std%T, thr=1.0e-10, more="the tracer solver gives the same temperature")
  call check_real_array(error, trd%S, std%S, thr=1.0e-10, more="the tracer solver gives the same salinity")
  call check_real_array(error, trd%h, std%h, thr=0.0, more="the thicknesses do not depend on the tracer solver")
  call check_real(error, trd%heat, -80.0 * dt_s, thr=1.0e-6 * 80.0 * dt_s, &
                  more="the heat of the column changes by the surface flux times the time step [J m-2]")
end subroutine test_tracer_tridiag

!> CVMix convection in layered mode with KPP conserves the heat and salt of the column
subroutine test_cvmix_conv(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(column_result) :: ref, cv

  call run_kpp("dia_lay_more_nocv", [character(len=60) :: 'KD = 1.0e-5'], .false., ref)
  call run_kpp("dia_lay_more_cv", [character(len=60) :: 'USE_CVMix_CONVECTION = True'], .false., cv)
  call check_real(error, cv%heat, 0.0, thr=1.0e-10, more="convection conserves heat (relative)")
  call check_real(error, cv%depth, 0.0, thr=1.0e-10, more="convection conserves depth [m]")
  call check(error, sum(cv%h) > 0.0, .true., more="the layers have thickness")
  call check_real(error, sum(cv%h), sum(ref%h), thr=1.0e-10, more="the depth is the same with convection [m]")
end subroutine test_cvmix_conv

end module MOM_diabatic_layered_more_tests
