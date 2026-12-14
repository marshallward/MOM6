! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the diabatic driver in layered (isopycnal) mode, which is the path of the driver that does not use the
!! ALE algorithm: the entrainment between layers, the bulk mixed layer, and the changes to the temperature, salinity
!! and velocities that follow from the entrainments.
!!
!! The tests use the shared grid of the test fixture with the layer densities of COORD_CONFIG = "layer_ref", which
!! gives evenly spaced target densities Rlay = 1035, 1035.5, ..., 1037 kg m-3, and a linear equation of state,
!! rho = 1037 - 0.2 T + 0.8 S.  The layers are 20 m thick and have a temperature of 20 degC, with the salinity that
!! puts each layer at its target density, or, in the surface region of the tests with a bulk mixed layer, at
!! 1034 kg m-3 for the first layer and 1034.5 kg m-3 for the others.  Expected values come from the conservation
!! of the heat, salt and mass of the columns, the change of the heat by the surface flux times the time step, the
!! invariance of a uniform velocity to the mixing of momentum, and the horizontal symmetry of the setup.  Results
!! are compared in MKS units, so that a run with dimensional rescaling tests dimensional consistency.
module MOM_diabatic_layered_tests

use MOM_diabatic_driver_tests, only : dia_case, begin, finish, step, col_heat, col_salt, col_depth, rho0_mks
use MOM_diabatic_driver_tests, only : dt_s, Cp_mks
use MOM_forcing_type, only : allocate_forcing_type, deallocate_forcing_type
use MOM_test_fixture, only : test_fixture_type
use MOM_testdrive_utils, only : check, check_real, check_real_array
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

real, parameter :: layer_m = 20.0   !< The thickness of each layer [m]
real, parameter :: T_lay = 20.0     !< The temperature of the layers [degC]
real, parameter :: u_lay = 0.3      !< The zonal velocity of the layers [m s-1]
real, parameter :: v_lay = 0.1      !< The meridional velocity of the layers [m s-1]

contains

!> Collect the tests of the layered diabatic driver
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("layered driver with no mixing leaves the state alone", test_rest), &
    new_unittest("layered diffusion conserves heat, salt and mass and keeps a uniform flow", test_diffusion), &
    new_unittest("layered KPP conserves heat and salt", test_kpp), &
    new_unittest("bulk mixed layer heats by the surface flux", test_bml_heat), &
    new_unittest("bulk mixed layer rain and salt flux", test_bml_water), &
    new_unittest("bulk mixed layer with the mixing before the entrainment", test_bml_first), &
    new_unittest("layered double diffusion and geothermal heating", test_ddiff_geothermal) ]
end subroutine collect_tests

!> Set up a state of layers that are at their target densities, or with a lighter surface region, with a uniform
!! temperature and velocity.  The surface region has the nkmb mixed and buffer layers.
subroutine set_layered_state(fx, c, nkmb)
  type(test_fixture_type), intent(in)    :: fx   !< The model setup
  type(dia_case),          intent(inout) :: c    !< The state and structures of the test
  integer,                 intent(in)    :: nkmb !< The number of mixed and buffer layers, which is 0 if there are none
  real :: rho ! The density of a layer [kg m-3]
  integer :: k

  do k=1,fx%GV%ke
    rho = fx%GV%Rlay(k) * fx%US%R_to_kg_m3
    if (k <= nkmb) then ; rho = 1034.5 ; if (k == 1) rho = 1034.0 ; endif
    c%h(:,:,k) = layer_m * fx%GV%m_to_H
    c%T(:,:,k) = T_lay * fx%US%degC_to_C
    c%S(:,:,k) = ((rho - (1037.0 - 0.2*T_lay)) / 0.8) * fx%US%ppt_to_S
    c%u(:,:,k) = u_lay * fx%US%m_s_to_L_T
    c%v(:,:,k) = v_lay * fx%US%m_s_to_L_T
  enddo
end subroutine set_layered_state

!> Replace the surface forcing of a test by one with a friction velocity, zero heat fluxes and a buoyancy flux.
!! Layered mode without a bulk mixed layer cannot apply fluxes of water or heat, and stops if the heat fluxes are
!! present with no buoyancy flux, or if the water fluxes are.
subroutine lean_fluxes(fx, c)
  type(test_fixture_type), intent(in)    :: fx !< The model setup
  type(dia_case),          intent(inout) :: c  !< The state and structures of the test

  call deallocate_forcing_type(c%fluxes)
  call allocate_forcing_type(fx%G, c%fluxes, ustar=.true., heat=.true., water=.true., salt=.true.)
  allocate(c%fluxes%buoy(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=0.0)
end subroutine lean_fluxes

!> The parameters that a test needs in addition to those of the diabatic tests, for the density equation
!! of state of the layers.
function lay_params(extra) result(lines)
  character(len=*), intent(in) :: extra(:) !< The parameters of the test
  character(len=60), allocatable :: lines(:) !< All of them

  allocate(lines(size(extra)+1))
  lines(1) = 'RHO_T0_S0 = 1037.0'
  lines(2:) = extra
end function lay_params

!> Check that the state of the interior columns is the same in each column
subroutine check_uniform(error, fx, c, label)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  type(test_fixture_type),       intent(in)    :: fx    !< The model setup
  type(dia_case),                intent(in)    :: c     !< The state and structures of the test
  character(len=*),              intent(in)    :: label !< A description of the case
  integer :: i, j, k

  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    do k=1,fx%GV%ke
      call check_real(error, (c%T(i,j,k) - c%T(fx%G%isc,fx%G%jsc,k)) * fx%US%C_to_degC, 0.0, thr=1.0e-12, &
                      more=label//": a horizontally uniform state keeps uniform temperature [degC]")
      call check_real(error, (c%h(i,j,k) - c%h(fx%G%isc,fx%G%jsc,k)) * fx%GV%H_to_m, 0.0, thr=1.0e-12, &
                      more=label//": a horizontally uniform state keeps uniform thickness [m]")
    enddo
  enddo ; enddo
end subroutine check_uniform

!> With no diffusivity and no forcing there is no entrainment, so the thicknesses, the temperature and salinity, and
!! the velocities are as they were, up to round-off in the mixing of momentum, which has no entrainment.
subroutine test_rest(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dia_case), target :: c ! The state and structures of the test
  real, allocatable :: T0(:,:,:), S0(:,:,:), h0(:,:,:), u0(:,:,:) ! The initial state [C ~> degC], [S ~> ppt],
                                                                  ! [H ~> m] and [L T-1 ~> m s-1]

  call begin(fx, c, "dia_lay_rest", lay_params([character(len=60) ::]), ALE=.false.)
  call lean_fluxes(fx, c)
  call set_layered_state(fx, c, 0)
  T0 = c%T ; S0 = c%S ; h0 = c%h ; u0 = c%u
  call step(fx, c)
  call check_real(error, maxval(abs(c%h - h0)) * fx%GV%H_to_m, 0.0, thr=0.0, more="thicknesses do not change [m]")
  call check_real(error, maxval(abs(c%T - T0)) * fx%US%C_to_degC, 0.0, thr=0.0, more="temperature does not change")
  call check_real(error, maxval(abs(c%S - S0)) * fx%US%S_to_ppt, 0.0, thr=0.0, more="salinity does not change")
  call check_real(error, maxval(abs(c%u - u0)) * fx%US%L_T_to_m_s, 0.0, thr=1.0e-15, &
                  more="velocity changes only by round-off [m s-1]")
  call finish(fx, c)
end subroutine test_rest

!> A background diffusivity entrains water between the layers.  The heat, salt and depth of every column are
!! conserved, the thicknesses change, a uniform velocity stays uniform because it is mixed with itself, and the
!! temperature is the same in all columns of a uniform state.  The same holds with the tracer solver of the
!! other kind, and with no mixing of tracers in the boundary layers.
subroutine test_diffusion(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dia_case), target :: c ! The state and structures of the test
  real :: heat0, salt0, depth0 ! The initial heat [J m-2], salt [ppt m] and depth [m] of the column
  real, allocatable :: h0(:,:,:), T0(:,:,:) ! The initial thicknesses [H ~> m] and temperature [C ~> degC]
  character(len=60) :: opt
  integer :: mode, is, js

  do mode=1,3
    opt = 'TRACER_TRIDIAG = False'
    if (mode == 2) opt = 'TRACER_TRIDIAG = True'
    if (mode == 3) opt = 'MIX_BOUNDARY_TRACERS = False'
    call begin(fx, c, "dia_lay_diff", lay_params([character(len=60) :: 'KD = 1.0e-3', 'KD_MIN = 1.0e-3', opt]), &
               ALE=.false.)
    call lean_fluxes(fx, c)
    call set_layered_state(fx, c, 0)
    ! A temperature that varies between layers, with the salinity that keeps each layer at its density.
    c%T(:,:,1) = (T_lay + 0.6) * fx%US%degC_to_C ; c%T(:,:,3) = (T_lay - 0.4) * fx%US%degC_to_C
    is = fx%G%isc ; js = fx%G%jsc
    h0 = c%h ; T0 = c%T
    heat0 = col_heat(fx, c, is, js) ; salt0 = col_salt(fx, c, is, js) ; depth0 = col_depth(fx, c, is, js)
    call step(fx, c)
    call check_real(error, col_heat(fx, c, is, js), heat0, thr=1.0e-10*abs(heat0), more="heat is conserved [J m-2]")
    call check_real(error, col_salt(fx, c, is, js), salt0, thr=1.0e-10*abs(salt0), more="salt is conserved [ppt m]")
    call check_real(error, col_depth(fx, c, is, js), depth0, thr=1.0e-12*depth0, more="depth is conserved [m]")
    call check(error, maxval(abs(c%h - h0)) * fx%GV%H_to_m > 1.0e-6, .true., more="the layers entrained water")
    call check(error, maxval(abs(c%T - T0)) * fx%US%C_to_degC > 1.0e-6, .true., more="the temperature was mixed")
    call check_real(error, maxval(abs(c%u - u_lay*fx%US%m_s_to_L_T)) * fx%US%L_T_to_m_s, 0.0, thr=1.0e-13, &
                    more="a uniform zonal velocity stays uniform [m s-1]")
    call check_real(error, maxval(abs(c%v - v_lay*fx%US%m_s_to_L_T)) * fx%US%L_T_to_m_s, 0.0, thr=1.0e-13, &
                    more="a uniform meridional velocity stays uniform [m s-1]")
    call check_uniform(error, fx, c, "layered diffusion")
    call finish(fx, c)
  enddo
end subroutine test_diffusion

!> KPP in layered mode, with a wind and a surface heat loss, which mixes through the entrainment, keeps the heat and the
!! salt, up to the surface flux.
subroutine test_kpp(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dia_case), target :: c ! The state and structures of the test
  real :: heat0, salt0 ! The initial heat [J m-2] and salt [ppt m] of the column
  integer :: is, js

  call begin(fx, c, "dia_lay_kpp", lay_params([character(len=60) :: 'USE_KPP = True', 'KD = 1.0e-5', &
             'KD_MIN = 1.0e-5']), ALE=.false.)
  call lean_fluxes(fx, c)
  call set_layered_state(fx, c, 0)
  is = fx%G%isc ; js = fx%G%jsc
  c%fluxes%ustar(:,:) = 0.01 * (fx%US%m_to_Z * fx%US%T_to_s)
  c%fluxes%ustar_gustless(:,:) = c%fluxes%ustar(:,:)
  c%fluxes%tau_mag(:,:) = rho0_mks(fx) * 0.01**2 * (fx%US%kg_m3_to_R * fx%US%m_to_Z**2 * fx%US%T_to_s**2)
  heat0 = col_heat(fx, c, is, js) ; salt0 = col_salt(fx, c, is, js)
  call step(fx, c)
  call check_real(error, col_heat(fx, c, is, js), heat0, thr=1.0e-10*abs(heat0), more="KPP conserves heat [J m-2]")
  call check_real(error, col_salt(fx, c, is, js), salt0, thr=1.0e-10*abs(salt0), more="KPP conserves salt [ppt m]")
  call check(error, c%BLD(is,js) > 0.0, .true., more="the KPP boundary layer depth is positive")
  call check_real(error, c%visc%MLD(is,js), c%BLD(is,js), thr=0.0, more="the boundary layer depth is copied to visc")
  call check_uniform(error, fx, c, "layered KPP")
  call finish(fx, c)
end subroutine test_kpp

!> A heat loss at the surface of 100 W m-2 cools the column by the flux times the time step, as the bulk mixed layer
!! applies the flux to the mixed layer and the entrainment moves water between layers with the heat that it holds.
subroutine test_bml_heat(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dia_case), target :: c ! The state and structures of the test
  real :: heat0, salt0, depth0 ! The initial heat [J m-2], salt [ppt m] and depth [m] of the column
  integer :: is, js

  call begin(fx, c, "dia_lay_bml_heat", lay_params([character(len=60) :: 'KD = 1.0e-4', 'KD_MIN = 1.0e-4', &
             'BULK_RI_ML = 0.05']), &
             ALE=.false., nkml=1, nkbl=1)
  call check(error, c%CS%use_bulkmixedlayer, .true., more="the bulk mixed layer is used")
  call set_layered_state(fx, c, 2)
  is = fx%G%isc ; js = fx%G%jsc
  c%fluxes%ustar(:,:) = 0.01 * (fx%US%m_to_Z * fx%US%T_to_s)
  c%fluxes%lw(:,:) = -100.0 * fx%US%W_m2_to_QRZ_T
  heat0 = col_heat(fx, c, is, js) ; salt0 = col_salt(fx, c, is, js) ; depth0 = col_depth(fx, c, is, js)
  call step(fx, c)
  call check_real(error, col_heat(fx, c, is, js) - heat0, -100.0 * dt_s, thr=1.0e-6 * 100.0 * dt_s, &
                  more="the heat of the column changes by the surface flux times the time step [J m-2]")
  call check_real(error, col_salt(fx, c, is, js), salt0, thr=1.0e-10*abs(salt0), more="salt is conserved [ppt m]")
  call check_real(error, col_depth(fx, c, is, js), depth0, thr=1.0e-10*depth0, more="depth is conserved [m]")
  call check_real(error, maxval(abs(c%u - u_lay*fx%US%m_s_to_L_T)) * fx%US%L_T_to_m_s, 0.0, thr=1.0e-12, &
                  more="a uniform zonal velocity stays uniform [m s-1]")
  call check(error, c%BLD(is,js) > 0.0, .true., more="the mixed layer depth is positive")
  call check_uniform(error, fx, c, "bulk mixed layer heating")
  call finish(fx, c)
end subroutine test_bml_heat

!> Rain and a salt flux with a bulk mixed layer: the rain thickens the column by P dt / rho0, the salt of the column
!! changes only by the salt flux, and the heat is the heat of the rain, which is at the temperature of the surface.
subroutine test_bml_water(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dia_case), target :: c ! The state and structures of the test
  real :: heat0, salt0, depth0 ! The initial heat [J m-2], salt [ppt m] and depth [m] of the column
  real :: flux ! The rain [kg m-2 s-1]
  integer :: is, js

  call begin(fx, c, "dia_lay_bml_water", lay_params([character(len=60) :: 'KD = 1.0e-4', 'KD_MIN = 1.0e-4', &
             'BULK_RI_ML = 0.05']), &
             ALE=.false., nkml=2, nkbl=1)
  call set_layered_state(fx, c, 3)
  is = fx%G%isc ; js = fx%G%jsc
  flux = 0.01
  c%fluxes%ustar(:,:) = 0.01 * (fx%US%m_to_Z * fx%US%T_to_s)
  c%fluxes%lprec(:,:) = flux * fx%US%kg_m3_to_R * fx%US%m_to_Z * fx%US%T_to_s
  c%fluxes%salt_flux(:,:) = 1.0e-5 * fx%US%kg_m3_to_R * fx%US%m_to_Z * fx%US%T_to_s
  heat0 = col_heat(fx, c, is, js) ; salt0 = col_salt(fx, c, is, js) ; depth0 = col_depth(fx, c, is, js)
  call step(fx, c)
  call check_real(error, col_depth(fx, c, is, js) - depth0, flux * dt_s / rho0_mks(fx), thr=1.0e-9, &
                  more="rain thickens the column by P dt / rho0 [m]")
  call check_real(error, col_salt(fx, c, is, js) - salt0, 1.0e-5 * dt_s / rho0_mks(fx) * 1000.0, &
                  thr=1.0e-9 * abs(salt0), more="the salt of the column changes by the salt flux [ppt m]")
  call check_real(error, col_heat(fx, c, is, js) - heat0, &
                  rho0_mks(fx) * Cp_mks * (flux * dt_s / rho0_mks(fx)) * T_lay, thr=1.0e-8 * abs(heat0), &
                  more="rain adds the heat of its mass at the temperature of the surface [J m-2]")
  call check_uniform(error, fx, c, "bulk mixed layer rain")
  call finish(fx, c)
end subroutine test_bml_water

!> The mixed layer can be applied before the entrainment, with ML_MIX_FIRST = 1, or in two steps, with 0.5.  In all of
!! the cases the column has the same heat change, and the results for the surface cooling are close to each other.
subroutine test_bml_first(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dia_case), target :: c ! The state and structures of the test
  real :: heat0 ! The initial heat of the column [J m-2]
  character(len=60) :: opt
  integer :: mode, is, js

  do mode=1,3
    opt = 'ML_MIX_FIRST = 1.0'
    if (mode == 2) opt = 'ML_MIX_FIRST = 0.5'
    if (mode == 3) opt = 'MASSLESS_MATCH_TARGETS = False'
    call begin(fx, c, "dia_lay_bml_first", lay_params([character(len=60) :: 'KD = 1.0e-4', 'KD_MIN = 1.0e-4', &
               'BULK_RI_ML = 0.05', opt]), ALE=.false., nkml=1, nkbl=2)
    call set_layered_state(fx, c, 3)
    is = fx%G%isc ; js = fx%G%jsc
    c%fluxes%ustar(:,:) = 0.01 * (fx%US%m_to_Z * fx%US%T_to_s)
    c%fluxes%lw(:,:) = -60.0 * fx%US%W_m2_to_QRZ_T
    heat0 = col_heat(fx, c, is, js)
    call step(fx, c)
    call check_real(error, col_heat(fx, c, is, js) - heat0, -60.0 * dt_s, thr=1.0e-6 * 60.0 * dt_s, &
                    more="the heat of the column changes by the surface flux times the time step [J m-2]")
    call check_real(error, col_depth(fx, c, is, js), 5.0*layer_m, thr=1.0e-10*5.0*layer_m, &
                    more="depth is conserved [m]")
    call check_uniform(error, fx, c, "bulk mixed layer, mixing first")
    call finish(fx, c)
  enddo
end subroutine test_bml_first

!> Double diffusion and geothermal heating in layered mode.  The geothermal heat adds the flux times the time step
!! to the column, and the double diffusion conserves heat and salt.
subroutine test_ddiff_geothermal(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dia_case), target :: c ! The state and structures of the test
  real :: heat0, salt0 ! The initial heat [J m-2] and salt [ppt m] of the column
  integer :: is, js

  call begin(fx, c, "dia_lay_ddiff_geo", lay_params([character(len=60) :: 'DOUBLE_DIFFUSION = True', &
             'DO_GEOTHERMAL = True', 'GEOTHERMAL_SCALE = 0.1']), ALE=.false.)
  call lean_fluxes(fx, c)
  call set_layered_state(fx, c, 0)
  is = fx%G%isc ; js = fx%G%jsc
  heat0 = col_heat(fx, c, is, js) ; salt0 = col_salt(fx, c, is, js)
  call step(fx, c)
  call check_real(error, col_heat(fx, c, is, js) - heat0, 0.1 * dt_s, thr=1.0e-7 * 0.1 * dt_s, &
                  more="the column gains the geothermal flux times the time step [J m-2]")
  call check_real(error, col_salt(fx, c, is, js), salt0, thr=1.0e-10*abs(salt0), more="salt is conserved [ppt m]")
  call check_uniform(error, fx, c, "layered geothermal")
  call finish(fx, c)
end subroutine test_ddiff_geothermal

end module MOM_diabatic_layered_tests
