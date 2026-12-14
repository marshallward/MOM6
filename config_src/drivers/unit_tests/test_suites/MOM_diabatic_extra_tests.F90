! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the diabatic driver in layered mode with a sponge and with the double diffusion of the older method.
!!
!! The expected values are the relaxation of the temperature by a sponge to (T + d T_ref) / (1 + d) with
!! d = dt / (the restoring time), the conservation of heat, salt and depth, and that salt fingers mix the salinity
!! of the layers more than the background diffusivity does.
module MOM_diabatic_extra_tests

use MOM_diabatic_driver_tests, only : dia_case, begin, finish, step, col_heat, col_salt, col_depth, dt_s
use MOM_diabatic_layered_more_tests, only : set_state, lean_fluxes, lay_params
use MOM_test_fixture, only : test_fixture_type
use MOM_testdrive_utils, only : check, check_real, check_real_array
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

contains

!> Collect the tests
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("a sponge in layered mode relaxes the temperature to its target", test_layer_sponge), &
    new_unittest("a sponge with a mixed layer density in layered mode conserves depth", test_layer_sponge_ml), &
    new_unittest("double diffusion in layered mode mixes salt more than the background", test_layer_ddiff) ]
end subroutine collect_tests

!> Set up a column of layers at their target densities, without mixing, in the layered mode.
subroutine layer_state(fx, c, nkmb)
  type(test_fixture_type), intent(in)    :: fx   !< The model setup
  type(dia_case),          intent(inout) :: c    !< The state and structures of the test
  integer,                 intent(in)    :: nkmb !< The number of mixed and buffer layers, or 0

  call lean_fluxes(fx, c)
  call set_state(fx, c, nkmb)
  c%u(:,:,:) = 0.0 ; c%v(:,:,:) = 0.0
end subroutine layer_state

!> A sponge in layered mode with interface heights that are those of the layers, relaxes the temperature of each
!! layer, which has no other changes, to (T + d 10) / (1 + d), with d = dt / 3600 s, and does not change the salinity
!! or the thicknesses.
subroutine test_layer_sponge(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dia_case), target :: c ! The state and structures of the test
  real :: T0(5), S0(5), h0(5), d ! The initial temperature [degC], salinity [ppt] and thicknesses [m], and the
                                  ! damping per time step [nondim]
  integer :: k, is, js

  d = dt_s / 3600.0
  call begin(fx, c, "dia_lsponge", lay_params([character(len=60) :: 'SPONGE = True', 'KD = 0.0', 'KD_MIN = 0.0']), &
             ALE=.false., layer_sponge=.true.)
  call layer_state(fx, c, 0)
  is = fx%G%isc ; js = fx%G%jsc
  call check(error, associated(c%CS%sponge_CSp, c%sponge), .true., more="the layered sponge is stored")
  do k=1,5
    T0(k) = c%T(is,js,k) * fx%US%C_to_degC ; S0(k) = c%S(is,js,k) * fx%US%S_to_ppt
    h0(k) = c%h(is,js,k) * fx%GV%H_to_m
  enddo
  call step(fx, c)
  call check_real_array(error, c%T(is,js,:) * fx%US%C_to_degC, (T0 + 10.0 * d) / (1.0 + d), thr=1.0e-8, &
                        more="the layered sponge relaxes the temperature to its target [degC]")
  call check_real_array(error, c%S(is,js,:) * fx%US%S_to_ppt, S0, thr=1.0e-10, &
                        more="the layered sponge does not change the salinity [ppt]")
  call check_real_array(error, c%h(is,js,:) * fx%GV%H_to_m, h0, thr=1.0e-8, &
                        more="the layered sponge does not change the thicknesses with the target interfaces [m]")
  call finish(fx, c)
end subroutine test_layer_sponge

!> A sponge of the mixed layer density, with a bulk mixed layer, conserves the depth of the column and keeps the
!! temperature between its initial value and the target
subroutine test_layer_sponge_ml(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dia_case), target :: c ! The state and structures of the test
  real :: depth0, T0(5) ! The initial depth of the column [m] and temperature [degC]
  integer :: k, is, js

  call begin(fx, c, "dia_lsponge_ml", lay_params([character(len=60) :: 'SPONGE = True', 'KD = 1.0e-5', &
             'KD_MIN = 1.0e-5', 'BULK_RI_ML = 0.05']), ALE=.false., nkml=1, nkbl=2, layer_sponge=.true., &
             ml_dens=1034.0)
  call layer_state(fx, c, 3)
  is = fx%G%isc ; js = fx%G%jsc
  depth0 = col_depth(fx, c, is, js)
  do k=1,5 ; T0(k) = c%T(is,js,k) * fx%US%C_to_degC ; enddo
  c%fluxes%ustar(:,:) = 0.01 * (fx%US%m_to_Z * fx%US%T_to_s)
  call step(fx, c)
  call check_real(error, col_depth(fx, c, is, js), depth0, thr=1.0e-10 * depth0, &
                  more="the sponge with a mixed layer density conserves depth [m]")
  call check(error, all(c%T(is,js,:) * fx%US%C_to_degC <= max(maxval(T0), 10.0) + 1.0e-8) .and. &
             all(c%T(is,js,:) * fx%US%C_to_degC >= min(minval(T0), 10.0) - 1.0e-8), .true., &
             more="the temperature stays between the initial values and the target")
  call check(error, all(c%T(is,js,:) * fx%US%C_to_degC < T0 + 1.0e-12), .true., &
             more="the sponge cools every layer towards the target of 10 degC [degC]")
  call finish(fx, c)
end subroutine test_layer_sponge_ml

!> Double diffusion of the older method in layered mode, with and without MIX_BOUNDARY_TRACERS, conserves heat, salt
!! and depth, and a column that is unstable to salt fingers has its salinity mixed more than with the background
!! diffusivity.
subroutine test_layer_ddiff(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dia_case), target :: c ! The state and structures of the test
  real :: heat0, salt0, depth0, dS_ref, dS_dd ! The initial heat [J m-2], salt [ppt m] and depth [m] of the column,
                  ! and the salinity differences between the top two layers with and without double diffusion [ppt]
  integer :: k, n, is, js

  do n=1,3
    call begin(fx, c, "dia_lddiff"//char(48+n), lay_params([character(len=60) :: 'KD = 1.0e-5', 'KD_MIN = 1.0e-5', &
               'DOUBLE_DIFFUSION = '//merge('False', 'True ', n == 2), &
               'MIX_BOUNDARY_TRACERS = '//merge('False', 'True ', n == 3)]), ALE=.false.)
    call layer_state(fx, c, 0)
    is = fx%G%isc ; js = fx%G%jsc
    do k=1,5
      c%T(:,:,k) = (20.0 - 2.0 * real(k-1)) * fx%US%degC_to_C
      c%S(:,:,k) = (35.0 - 0.4 * real(k-1)) * fx%US%ppt_to_S
    enddo
    heat0 = col_heat(fx, c, is, js) ; salt0 = col_salt(fx, c, is, js) ; depth0 = col_depth(fx, c, is, js)
    call step(fx, c)
    call check_real(error, col_heat(fx, c, is, js), heat0, thr=1.0e-9 * heat0, more="heat is conserved [J m-2]")
    call check_real(error, col_salt(fx, c, is, js), salt0, thr=1.0e-9 * salt0, more="salt is conserved [ppt m]")
    call check_real(error, col_depth(fx, c, is, js), depth0, thr=1.0e-10 * depth0, more="depth is conserved [m]")
    if (n == 1) then ; dS_dd = (c%S(is,js,1) - c%S(is,js,2)) * fx%US%S_to_ppt
    elseif (n == 2) then ; dS_ref = (c%S(is,js,1) - c%S(is,js,2)) * fx%US%S_to_ppt
    else
      call check_real(error, (c%S(is,js,1) - c%S(is,js,2)) * fx%US%S_to_ppt, dS_dd, thr=1.0e-10, &
                      more="the tracer mixing of the boundary layers does not change the salinity of the layers [ppt]")
    endif
    call finish(fx, c)
  enddo
  call check(error, dS_dd < dS_ref - 1.0e-9, .true., &
             more="salt fingers reduce the salinity difference of the top layers more than the background [ppt]")
end subroutine test_layer_ddiff

end module MOM_diabatic_extra_tests
