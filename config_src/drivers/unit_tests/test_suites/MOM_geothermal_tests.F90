! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the geothermal heating routines: the initialization, the heating of the bottom layers in place, and the
!! entraining form of the heating that moves water between isopycnal layers.
!!
!! The tests use the shared grid of the test fixture (flat 4 x 3 x 5 Cartesian) with a linear equation of state,
!! rho = 1000 - 0.2 T + 0.8 S, layers that are each 20 m thick, and a geothermal heat flux Q.  The heat that is
!! applied is Q dt, which warms a layer of mass m by Q dt / (Cp m) when it is applied in place, so that the expected
!! values come from the distribution of the heat over the bottom GEOTHERMAL_THICKNESS of the water, the
!! conservation of the heat that is applied (as recorded in internal_heat), and hand calculations of the layers that
!! are heated to the density of the layer above and moved into it.  The expected values are written for the
!! Boussinesq and the non-Boussinesq equations, by taking the layer masses from the thickness units, and are compared
!! with results converted to MKS units, so that a run with dimensional rescaling tests dimensional consistency.
module MOM_geothermal_tests

use MOM_EOS, only : EOS_type, EOS_init
use MOM_geothermal, only : geothermal_CS, geothermal_init, geothermal_end
use MOM_geothermal, only : geothermal_in_place, geothermal_entraining
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_test_fixture, only : shared_grid_copy, save_shared_grid, restore_shared_grid
use MOM_io, only : create_MOM_file, MOM_write_field, MOM_field, MOM_infra_file, vardesc, var_desc, SINGLE_FILE
use MOM_testdrive_utils, only : check, check_real, remove_file
use MOM_variables, only : thermo_var_ptrs
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

#include <MOM_memory.h>

public :: collect_tests

real, parameter :: dt_s = 1800.0     !< The time step used for the tests [s]
real, parameter :: layer_m = 20.0    !< The thickness of each layer, in m or the equivalent in kg m-2 [m]
real, parameter :: Cp_mks = 3992.0   !< The heat capacity used for the tests [J kg-1 degC-1]
real, parameter :: Q_mks = 100.0     !< The geothermal heat flux used for the tests [W m-2]
real, parameter :: S_ref = 35.0      !< The salinity used for the tests [ppt]
real, parameter :: rel_tol = 1.0e-9  !< The relative tolerance for comparisons of heat, which allows for the
                                     !! small thickness that is added to the layers in the expressions [nondim]
character(len=60), parameter :: eos_lines(4) = [ character(len=60) :: 'EQN_OF_STATE = "LINEAR"', &
    'RHO_T0_S0 = 1000.0', 'DRHO_DT = -0.2', 'DRHO_DS = 0.8'] !< The parameters of the linear equation of state

!> The model state that the routines work on
type :: geo_state
  real, allocatable :: h(:,:,:)    !< Layer thicknesses [H ~> m or kg m-2]
  real, allocatable :: ea(:,:,:)   !< Entrainment from above [H ~> m or kg m-2]
  real, allocatable :: eb(:,:,:)   !< Entrainment from below [H ~> m or kg m-2]
  type(thermo_var_ptrs) :: tv      !< The thermodynamic state
  type(EOS_type) :: EOS            !< The equation of state
end type geo_state

contains

!> Collect the tests of the geothermal heating
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("init with no geothermal heating", test_init_off), &
    new_unittest("init reads and rescales the parameters", test_init_on), &
    new_unittest("init reads the heat flux from a file", test_init_file), &
    new_unittest("heating in place with no geothermal heating does nothing", test_off_does_nothing), &
    new_unittest("heating in place spreads the heat over the thickness", test_in_place), &
    new_unittest("heating in place omits thin columns, land and massless layers", test_in_place_skips), &
    new_unittest("buoyancy flux of the heating", test_bflux), &
    new_unittest("entraining heating without isopycnal layers heats in place", test_entraining_in_place), &
    new_unittest("entraining heating moves heated water into the layer above", test_entraining_isopycnal), &
    new_unittest("entraining heating partly in place", test_entraining_partial), &
    new_unittest("entraining heating that exhausts a layer", test_entraining_large), &
    new_unittest("entraining heating into the buffer layers", test_entraining_buffer), &
    new_unittest("heating over a halo", test_halo) ]
end subroutine collect_tests

! ----------------------------------------------------------------------------------------------------------------
!  Helpers
! ----------------------------------------------------------------------------------------------------------------

!> Allocate the model state with uniform layers that are layer_m thick, temperatures that fall from 12 degC at the
!! top by 2 degC per layer, and a uniform salinity of S_ref.
subroutine set_up_state(fx, st)
  type(test_fixture_type), intent(in)  :: fx !< The model setup, with the parameters of the test
  type(geo_state), target, intent(out) :: st !< The state, which is allocated here
  ! Local variables
  integer :: k, isd, ied, jsd, jed, nz

  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed ; nz = fx%GV%ke
  call EOS_init(fx%PF, st%EOS, fx%US)
  allocate(st%h(isd:ied,jsd:jed,nz), source=layer_m*fx%GV%m_to_H)
  allocate(st%ea(isd:ied,jsd:jed,nz), source=0.0)
  allocate(st%eb(isd:ied,jsd:jed,nz), source=0.0)
  allocate(st%tv%T(isd:ied,jsd:jed,nz), source=0.0)
  allocate(st%tv%S(isd:ied,jsd:jed,nz), source=S_ref*fx%US%ppt_to_S)
  allocate(st%tv%internal_heat(isd:ied,jsd:jed), source=0.0)
  do k=1,nz ; st%tv%T(:,:,k) = (14.0 - 2.0*real(k)) * fx%US%degC_to_C ; enddo
  st%tv%eqn_of_state => st%EOS
  st%tv%C_p = Cp_mks * fx%US%J_kg_to_Q * fx%US%C_to_degC
  st%tv%P_Ref = 0.0
end subroutine set_up_state

!> Release the arrays of the state that are pointed to by its thermodynamic variables
subroutine clean_up_state(st)
  type(geo_state), intent(inout) :: st !< The state

  deallocate(st%tv%T, st%tv%S, st%tv%internal_heat)
end subroutine clean_up_state

!> The mass of a layer per unit area [kg m-2]
real function layer_mass(fx)
  type(test_fixture_type), intent(in) :: fx !< The model setup

  layer_mass = (layer_m * fx%GV%m_to_H) * fx%GV%H_to_kg_m2
end function layer_mass

!> The gravitational acceleration in MKS units [m s-2]
real function g_mks(fx)
  type(test_fixture_type), intent(in) :: fx !< The model setup

  g_mks = fx%GV%g_Earth_Z_T2 * (fx%US%Z_to_m * fx%US%s_to_T**2)
end function g_mks

!> The in situ density of the linear equation of state [kg m-3]
real function rho_lin(T, S)
  real, intent(in) :: T !< The temperature [degC]
  real, intent(in) :: S !< The salinity [ppt]

  rho_lin = 1000.0 - 0.2*T + 0.8*S
end function rho_lin

!> The heat that is applied per unit area over the time step divided by the heat capacity [kg degC m-2]
real function heat_per_cp()
  heat_per_cp = Q_mks * dt_s / Cp_mks
end function heat_per_cp

!> Initialize the control structure for a test
subroutine init_geo(fx, CS, ALE)
  type(test_fixture_type), target, intent(inout) :: fx !< The model setup, with the parameters of the test
  type(geothermal_CS),             intent(inout) :: CS !< The control structure
  logical,                         intent(in)    :: ALE !< If true, the model uses the ALE algorithm

  call geothermal_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS, ALE)
end subroutine init_geo

! ----------------------------------------------------------------------------------------------------------------
!  Initialization
! ----------------------------------------------------------------------------------------------------------------

!> With the default GEOTHERMAL_SCALE of zero, the heating is turned off and nothing is allocated.
subroutine test_init_off(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(geothermal_CS) :: CS ! The control structure

  call test_fixture_init(fx, "geo_init_off")
  call init_geo(fx, CS, .true.)
  call check(error, CS%initialized, more="the control structure is marked as initialized")
  call check(error, .not.CS%apply_geothermal, more="no geothermal heating is applied with a scale of zero")
  call check(error, .not.allocated(CS%geo_heat), more="no heat flux array is allocated")
  call geothermal_end(CS)
  call test_fixture_end(fx)
end subroutine test_init_off

!> The parameters are read and rescaled, and the heat flux is the constant scale over ocean points.
subroutine test_init_on(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(geothermal_CS) :: CS ! The control structure
  integer :: is, js

  call test_fixture_init(fx, "geo_init_on", [ character(len=60) :: 'GEOTHERMAL_SCALE = 0.25', &
      'GEOTHERMAL_THICKNESS = 12.5', 'GEOTHERMAL_MIN_COLUMN_THICKNESS = 3.0', 'GEOTHERMAL_DRHO_DT_INPLACE = -0.05' ])
  is = fx%G%isc ; js = fx%G%jsc
  call init_geo(fx, CS, .true.)
  call check(error, CS%initialized .and. CS%apply_geothermal, more="the heating is applied")
  call check(error, allocated(CS%geo_heat), more="the heat flux array is allocated")
  call check_real(error, CS%geo_heat(is,js) * fx%US%QRZ_T_to_W_m2, 0.25, thr=1.0e-13, &
                  more="the heat flux is GEOTHERMAL_SCALE over the ocean [W m-2]")
  call check_real(error, CS%geo_heat(is+1,js+1) * fx%US%QRZ_T_to_W_m2, 0.25, thr=1.0e-13, &
                  more="the heat flux is uniform over the ocean [W m-2]")
  call check_real(error, CS%geothermal_thick * fx%GV%H_to_m, 12.5, thr=1.0e-12, more="GEOTHERMAL_THICKNESS [m]")
  call check_real(error, CS%min_col_thick * fx%GV%H_to_m, 3.0, thr=1.0e-12, &
                  more="GEOTHERMAL_MIN_COLUMN_THICKNESS [m]")
  call check_real(error, CS%dRcv_dT_inplace * (fx%US%R_to_kg_m3 * fx%US%degC_to_C), -0.05, thr=1.0e-13, &
                  more="GEOTHERMAL_DRHO_DT_INPLACE [kg m-3 degC-1]")
  call check(error, CS%id_internal_heat_h_tendency <= 0, more="the thickness tendency is not requested")
  call geothermal_end(CS)
  call check(error, .not.allocated(CS%geo_heat), more="geothermal_end deallocates the heat flux")
  call test_fixture_end(fx)

  ! In layered mode the thickness tendency diagnostic is also registered (but not requested).
  call test_fixture_init(fx, "geo_init_layered", [ character(len=60) :: 'GEOTHERMAL_SCALE = 0.25' ])
  call init_geo(fx, CS, .false.)
  call check_real(error, CS%geothermal_thick * fx%GV%H_to_m, 0.1, thr=1.0e-13, more="the default GEOTHERMAL_THICKNESS")
  call check_real(error, CS%min_col_thick, 0.0, thr=0.0, more="the default GEOTHERMAL_MIN_COLUMN_THICKNESS")
  call geothermal_end(CS)
  call test_fixture_end(fx)
end subroutine test_init_on

!> Write a file with one field of the heat flux, a plane that is base + di (i - isc) + dj (j - jsc) [W m-2]
subroutine write_flux_file(fx, filename, varname, base, di, dj)
  type(test_fixture_type), intent(in) :: fx       !< The model setup
  character(len=*),        intent(in) :: filename !< The name of the file
  character(len=*),        intent(in) :: varname  !< The name of the variable
  real,                    intent(in) :: base     !< The value at the first point of the computational domain [W m-2]
  real,                    intent(in) :: di       !< The change in the value for each point in the i-direction [W m-2]
  real,                    intent(in) :: dj       !< The change in the value for each point in the j-direction [W m-2]
  ! Local variables
  type(MOM_infra_file) :: io ! The file
  type(vardesc) :: vars(1) ! The description of the field
  type(MOM_field) :: fields(1) ! The field in the file
  real, allocatable :: a(:,:) ! The field to write [W m-2]
  integer :: i, j

  vars(1) = var_desc(trim(varname), "W m-2", "The geothermal heat flux for the unit tests", z_grid='1', t_grid='1')
  call create_MOM_file(io, filename, vars, 1, fields, SINGLE_FILE, G=fx%G)
  allocate(a(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.0)
  do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    a(i,j) = base + di*real(i - fx%G%isc) + dj*real(j - fx%G%jsc)
  enddo ; enddo
  call MOM_write_field(io, fields(1), fx%G%Domain, a)
  call io%close()
end subroutine write_flux_file

!> The heat flux can be read from a file, in which case the heat flux is the file values times GEOTHERMAL_SCALE, and
!! land points get none.  The name of the variable is GEOTHERMAL_VARNAME.
subroutine test_init_file(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(geothermal_CS) :: CS ! The control structure
  type(shared_grid_copy) :: gcopy ! A copy of the shared grid
  integer :: i, j, is, js, ie, je

  call remove_file("geo_file_flux.nc")
  call test_fixture_init(fx, "geo_init_file", [ character(len=60) :: 'GEOTHERMAL_SCALE = 0.5', &
      'GEOTHERMAL_FILE = "geo_file_flux.nc"', 'GEOTHERMAL_VARNAME = "geo_flux"' ])
  is = fx%G%isc ; js = fx%G%jsc ; ie = fx%G%iec ; je = fx%G%jec
  call write_flux_file(fx, "geo_file_flux.nc", "geo_flux", 0.1, 0.02, 0.005)
  call save_shared_grid(fx, gcopy)
  fx%G%mask2dT(is+1,js+1) = 0.0
  call init_geo(fx, CS, .true.)
  call check(error, CS%apply_geothermal, more="the heating is applied")
  do j=js,je ; do i=is,ie
    if ((i == is+1) .and. (j == js+1)) then
      call check_real(error, CS%geo_heat(i,j), 0.0, thr=0.0, more="a land point gets no heat from the file")
    else
      call check_real(error, CS%geo_heat(i,j) * fx%US%QRZ_T_to_W_m2, &
                      0.5 * (0.1 + 0.02*real(i-is) + 0.005*real(j-js)), thr=1.0e-12, &
                      more="the heat flux is GEOTHERMAL_SCALE times the file value [W m-2]")
    endif
  enddo ; enddo
  call geothermal_end(CS)
  call restore_shared_grid(fx, gcopy)
  call test_fixture_end(fx)
  call remove_file("geo_file_flux.nc")
end subroutine test_init_file

!> The routines that apply the heating return without changing anything if the heating is turned off.
subroutine test_off_does_nothing(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(geo_state), target :: st ! The state
  type(geothermal_CS) :: CS ! The control structure
  real, allocatable :: T0(:,:,:), BFlx(:,:) ! The initial temperature [C ~> degC] and the buoyancy flux
                         ! [Z2 T-3 ~> m2 s-3]
  integer :: is, js

  call test_fixture_init(fx, "geo_off", eos_lines)
  call init_geo(fx, CS, .true.)
  call set_up_state(fx, st)
  is = fx%G%isc ; js = fx%G%jsc
  T0 = st%tv%T
  allocate(BFlx(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.0)
  call geothermal_in_place(st%h, st%tv, dt_s*fx%US%s_to_T, fx%G, fx%GV, fx%US, CS, BFlx)
  call geothermal_entraining(st%h, st%tv, dt_s*fx%US%s_to_T, st%ea, st%eb, fx%G, fx%GV, fx%US, CS)
  call check_real(error, sum(abs(st%tv%T - T0)), 0.0, thr=0.0, more="the temperature is unchanged")
  call check_real(error, sum(abs(st%tv%internal_heat)), 0.0, thr=0.0, more="no internal heat is recorded")
  call clean_up_state(st)
  call geothermal_end(CS)
  call test_fixture_end(fx)
end subroutine test_off_does_nothing

! ----------------------------------------------------------------------------------------------------------------
!  Heating in place
! ----------------------------------------------------------------------------------------------------------------

!> Heating over the bottom 30 m gives two thirds of the heat to the bottom 20 m layer and one third to the layer
!! above (the heat is distributed uniformly over the heated thickness), and the heat that is applied is recorded
!! in internal_heat.
subroutine test_in_place(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(geo_state), target :: st ! The state
  type(geothermal_CS) :: CS ! The control structure
  real, allocatable :: T0(:,:,:), BFlx(:,:) ! The initial temperature [C ~> degC] and the buoyancy flux
                         ! [Z2 T-3 ~> m2 s-3]
  real :: dT_unit ! The temperature change of a layer that gets all of the heat [degC]
  integer :: i, j, k, is, js

  call test_fixture_init(fx, "geo_in_place", [ eos_lines, [ character(len=60) :: 'GEOTHERMAL_SCALE = 100.0', &
      'GEOTHERMAL_THICKNESS = 30.0' ] ])
  call init_geo(fx, CS, .true.)
  call set_up_state(fx, st)
  is = fx%G%isc ; js = fx%G%jsc
  T0 = st%tv%T
  allocate(BFlx(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.0)
  call geothermal_in_place(st%h, st%tv, dt_s*fx%US%s_to_T, fx%G, fx%GV, fx%US, CS, BFlx)

  dT_unit = heat_per_cp() / layer_mass(fx)
  do j=js,fx%G%jec ; do i=is,fx%G%iec
    call check_real(error, (st%tv%T(i,j,5) - T0(i,j,5)) * fx%US%C_to_degC, dT_unit * (2.0/3.0), thr=rel_tol*dT_unit, &
                    more="the bottom layer gets two thirds of the heat [degC]")
    call check_real(error, (st%tv%T(i,j,4) - T0(i,j,4)) * fx%US%C_to_degC, dT_unit * (1.0/3.0), thr=rel_tol*dT_unit, &
                    more="the next layer gets one third of the heat [degC]")
    do k=1,3
      call check_real(error, (st%tv%T(i,j,k) - T0(i,j,k)) * fx%US%C_to_degC, 0.0, thr=0.0, &
                      more="layers above the heated thickness are unchanged")
    enddo
    call check_real(error, st%tv%internal_heat(i,j) * (fx%US%C_to_degC * fx%US%R_to_kg_m3 * fx%US%Z_to_m), &
                    heat_per_cp(), thr=rel_tol*heat_per_cp(), &
                    more="the internal heat is the heat applied over Cp [degC kg m-2]")
    call check_real(error, fx%GV%H_to_RZ * sum(st%h(i,j,:) * (st%tv%T(i,j,:) - T0(i,j,:))), &
                    st%tv%internal_heat(i,j), thr=rel_tol*st%tv%internal_heat(i,j), &
                    more="the change in the column heat is the internal heat")
  enddo ; enddo
  call clean_up_state(st)
  call geothermal_end(CS)
  call test_fixture_end(fx)
end subroutine test_in_place

!> Columns that are thinner than GEOTHERMAL_MIN_COLUMN_THICKNESS, land, and massless layers get no heat, and the
!! heat that is skipped over a massless layer goes to the layers above.
subroutine test_in_place_skips(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(geo_state), target :: st ! The state
  type(geothermal_CS) :: CS ! The control structure
  real, allocatable :: T0(:,:,:), BFlx(:,:) ! The initial temperature [C ~> degC] and the buoyancy flux
                         ! [Z2 T-3 ~> m2 s-3]
  real :: dT_unit ! The temperature change of a layer that gets all of the heat [degC]
  integer :: k, is, js

  call test_fixture_init(fx, "geo_in_place_skips", [ eos_lines, [ character(len=60) :: 'GEOTHERMAL_SCALE = 100.0', &
      'GEOTHERMAL_THICKNESS = 30.0', 'GEOTHERMAL_MIN_COLUMN_THICKNESS = 50.0' ] ])
  call init_geo(fx, CS, .true.)
  call set_up_state(fx, st)
  is = fx%G%isc ; js = fx%G%jsc
  ! Column 2 is only 40 m thick, column 3 is land, and column 4 has a massless bottom layer.
  st%h(is+1,js,:) = 8.0 * fx%GV%m_to_H
  CS%geo_heat(is+2,js) = 0.0
  st%h(is+3,js,5) = 0.0
  T0 = st%tv%T
  allocate(BFlx(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.0)
  call geothermal_in_place(st%h, st%tv, dt_s*fx%US%s_to_T, fx%G, fx%GV, fx%US, CS, BFlx)
  dT_unit = heat_per_cp() / layer_mass(fx)
  do k=1,5
    call check_real(error, (st%tv%T(is+1,js,k) - T0(is+1,js,k)), 0.0, thr=0.0, &
                    more="a column that is too thin is not heated")
    call check_real(error, (st%tv%T(is+2,js,k) - T0(is+2,js,k)), 0.0, thr=0.0, &
                    more="a column with no heat flux is not heated")
  enddo
  call check_real(error, st%tv%internal_heat(is+1,js), 0.0, thr=0.0, more="no internal heat in a thin column")
  call check_real(error, BFlx(is+1,js), 0.0, thr=0.0, more="no buoyancy flux in a thin column")
  call check_real(error, (st%tv%T(is+3,js,5) - T0(is+3,js,5)), 0.0, thr=0.0, more="a massless layer is not heated")
  call check_real(error, (st%tv%T(is+3,js,4) - T0(is+3,js,4)) * fx%US%C_to_degC, dT_unit * (2.0/3.0), &
                  thr=rel_tol*dT_unit, more="the layer above a massless layer gets two thirds of the heat [degC]")
  call check_real(error, (st%tv%T(is+3,js,3) - T0(is+3,js,3)) * fx%US%C_to_degC, dT_unit * (1.0/3.0), &
                  thr=rel_tol*dT_unit, more="the next layer up gets the rest [degC]")
  call check_real(error, (st%tv%T(is,js,5) - T0(is,js,5)) * fx%US%C_to_degC, dT_unit * (2.0/3.0), &
                  thr=rel_tol*dT_unit, more="a thick enough column is heated [degC]")
  call clean_up_state(st)
  call geothermal_end(CS)
  call test_fixture_end(fx)
end subroutine test_in_place_skips

!> The buoyancy flux of the heating is g (d(specific volume)/dT) Q / Cp, which for the linear equation of state
!! has d(specific volume)/dT = 0.2 / rho**2, with the Boussinesq reference density or the density of the
!! bottom layer without the Boussinesq approximation.
subroutine test_bflux(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(geo_state), target :: st ! The state
  type(geothermal_CS) :: CS ! The control structure
  real, allocatable :: BFlx(:,:) ! The buoyancy flux [Z2 T-3 ~> m2 s-3]
  real :: rho_ref, B_exp ! The density that is used [kg m-3] and the expected buoyancy flux [m2 s-3]
  integer :: is, js

  call test_fixture_init(fx, "geo_bflux", [ eos_lines, [ character(len=60) :: 'GEOTHERMAL_SCALE = 100.0', &
      'GEOTHERMAL_THICKNESS = 30.0' ] ])
  call init_geo(fx, CS, .true.)
  call set_up_state(fx, st)
  is = fx%G%isc ; js = fx%G%jsc
  allocate(BFlx(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.0)
  call geothermal_in_place(st%h, st%tv, dt_s*fx%US%s_to_T, fx%G, fx%GV, fx%US, CS, BFlx)
  if (fx%GV%Boussinesq .or. fx%GV%semi_Boussinesq) then
    rho_ref = fx%GV%Rho0 * fx%US%R_to_kg_m3
  else
    rho_ref = rho_lin(4.0, S_ref)
  endif
  B_exp = g_mks(fx) * (0.2 / rho_ref**2) * (Q_mks / Cp_mks)
  call check_real(error, BFlx(is,js) * (fx%US%Z_to_m**2 * fx%US%s_to_T**3), B_exp, thr=1.0e-9*B_exp, &
                  more="the geothermal buoyancy flux [m2 s-3]")
  call clean_up_state(st)
  call geothermal_end(CS)
  call test_fixture_end(fx)
end subroutine test_bflux

! ----------------------------------------------------------------------------------------------------------------
!  Entraining heating
! ----------------------------------------------------------------------------------------------------------------

!> With no layers of variable density that are in isopycnal coordinates, the entraining form of the heating
!! simply heats the water in place, as heating in place does, and moves no water.
subroutine test_entraining_in_place(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(geo_state), target :: st ! The state
  type(geothermal_CS) :: CS ! The control structure
  real, allocatable :: T0(:,:,:), T_ip(:,:,:), h0(:,:,:), BFlx(:,:) ! The initial temperature [C ~> degC], the
                         ! temperature from heating in place [C ~> degC], the initial thicknesses
                         ! [H ~> m or kg m-2] and the buoyancy flux [Z2 T-3 ~> m2 s-3]
  integer :: i, j, k, is, js

  call test_fixture_init(fx, "geo_entraining_in_place", [ eos_lines, [ character(len=60) :: &
      'GEOTHERMAL_SCALE = 100.0', 'GEOTHERMAL_THICKNESS = 30.0' ] ])
  call init_geo(fx, CS, .false.)
  call set_up_state(fx, st)
  is = fx%G%isc ; js = fx%G%jsc
  T0 = st%tv%T ; h0 = st%h
  allocate(BFlx(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.0)
  call geothermal_in_place(st%h, st%tv, dt_s*fx%US%s_to_T, fx%G, fx%GV, fx%US, CS, BFlx)
  T_ip = st%tv%T
  st%tv%T = T0 ; st%tv%internal_heat(:,:) = 0.0
  call geothermal_entraining(st%h, st%tv, dt_s*fx%US%s_to_T, st%ea, st%eb, fx%G, fx%GV, fx%US, CS)
  do k=1,5 ; do j=js,fx%G%jec ; do i=is,fx%G%iec
    call check_real(error, st%tv%T(i,j,k) * fx%US%C_to_degC, T_ip(i,j,k) * fx%US%C_to_degC, thr=1.0e-11, &
                    more="entraining heating gives the in-place temperatures without isopycnal layers [degC]")
    call check_real(error, st%h(i,j,k) * fx%GV%H_to_MKS, h0(i,j,k) * fx%GV%H_to_MKS, thr=0.0, &
                    more="no water is moved")
    call check_real(error, st%eb(i,j,k), 0.0, thr=0.0, more="no entrainment is recorded")
  enddo ; enddo ; enddo
  call check_real(error, st%tv%internal_heat(is,js) * (fx%US%C_to_degC * fx%US%R_to_kg_m3 * fx%US%Z_to_m), &
                  heat_per_cp(), thr=rel_tol*heat_per_cp(), more="the internal heat is the heat applied over Cp")
  call clean_up_state(st)
  call geothermal_end(CS)
  call test_fixture_end(fx)
end subroutine test_entraining_in_place

!> Set up a state with two layers of variable density over three isopycnal layers, with target densities that increase
!! by 1 kg m-3 per layer, and the layers at those densities.
subroutine set_up_isopycnal(fx, st)
  type(test_fixture_type), intent(inout) :: fx !< The model setup
  type(geo_state), target, intent(inout) :: st !< The state
  ! Local variables
  real :: rho ! The density of a layer [kg m-3]
  integer :: k

  fx%GV%nk_rho_varies = 2
  do k=1,5
    fx%GV%Rlay(k) = (1022.0 + real(k)) * fx%US%kg_m3_to_R
    ! Layers 3 to 5 have their target densities.  The linear equation of state is rho = 1028 - 0.2 T when S = 35.
    rho = 1022.0 + real(k)
    if (k <= 2) rho = 1023.6 + 0.2*real(k-1)
    st%tv%T(:,:,k) = ((1028.0 - rho) / 0.2) * fx%US%degC_to_C
  enddo
end subroutine set_up_isopycnal

!> The bottom layer is heated until it is as light as the layer above and that water is moved into it.  Heating by
!! Q dt makes a thickness of 0.2 Q dt / (Cp m_layer / h) that has been warmed up to the density of the layer above
!! (the density changes by 0.2 kg m-3 per degC and by 1 kg m-3 between the layers), with the heat all going into it.
!! The thickness that moves, the mixed temperature, the entrainment and the conservation of heat and mass follow.
subroutine test_entraining_isopycnal(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(geo_state), target :: st ! The state
  type(geothermal_CS) :: CS ! The control structure
  real, allocatable :: T0(:,:,:), h0(:,:,:) ! The initial temperature [C ~> degC] and thicknesses [H ~> m or kg m-2]
  real :: QH, h_tr, T4_exp ! The heat per Cp [degC H], the thickness that moves [H] and the expected T of layer 4 [degC]
  type(shared_grid_copy) :: gcopy ! The copy of the shared grids that is restored at the end
  integer :: i, j, k, is, js

  call test_fixture_init(fx, "geo_entraining_iso", [ eos_lines, [ character(len=60) :: &
      'GEOTHERMAL_SCALE = 100.0', 'GEOTHERMAL_THICKNESS = 0.1' ] ])
  call init_geo(fx, CS, .false.)
  call set_up_state(fx, st)
  call save_shared_grid(fx, gcopy)
  call set_up_isopycnal(fx, st)
  is = fx%G%isc ; js = fx%G%jsc
  T0 = st%tv%T ; h0 = st%h
  call geothermal_entraining(st%h, st%tv, dt_s*fx%US%s_to_T, st%ea, st%eb, fx%G, fx%GV, fx%US, CS)

  QH = (Q_mks * dt_s / Cp_mks) * fx%GV%kg_m2_to_H
  h_tr = 0.2 * QH / 1.0
  do j=js,fx%G%jec ; do i=is,fx%G%iec
    call check_real(error, st%h(i,j,5) * fx%GV%H_to_kg_m2, (h0(i,j,5) - h_tr) * fx%GV%H_to_kg_m2, &
                    thr=rel_tol*layer_mass(fx), more="the bottom layer loses the heated water [kg m-2]")
    call check_real(error, st%h(i,j,4) * fx%GV%H_to_kg_m2, (h0(i,j,4) + h_tr) * fx%GV%H_to_kg_m2, &
                    thr=rel_tol*layer_mass(fx), more="the layer above gains the heated water [kg m-2]")
    call check_real(error, st%eb(i,j,4) * fx%GV%H_to_kg_m2, h_tr * fx%GV%H_to_kg_m2, thr=rel_tol*layer_mass(fx), &
                    more="the entrainment from below into the layer above is recorded [kg m-2]")
    call check_real(error, sum(st%h(i,j,:)) * fx%GV%H_to_kg_m2, sum(h0(i,j,:)) * fx%GV%H_to_kg_m2, &
                    thr=1.0e-12*5.0*layer_mass(fx), more="mass is conserved")
    do k=1,3
      call check_real(error, st%tv%T(i,j,k) * fx%US%C_to_degC, T0(i,j,k) * fx%US%C_to_degC, thr=1.0e-12, &
                      more="layers other than the bottom two are unchanged")
    enddo
  enddo ; enddo
  ! The water that moves is heated by QH / h_tr = 5 degC, which is as much as is needed to lower the density by 1.
  ! This is a consequence of how h_tr is set above, so it is checked through the temperature that the code gives.
  T4_exp = (h0(is,js,4)*T0(is,js,4) + h_tr*(T0(is,js,5) + 5.0*fx%US%degC_to_C) ) / (h0(is,js,4) + h_tr)
  call check_real(error, st%tv%T(is,js,4) * fx%US%C_to_degC, T4_exp * fx%US%C_to_degC, thr=1.0e-9, &
                  more="the layer above takes on the temperature of the mixture [degC]")
  call check_real(error, st%tv%T(is,js,5) * fx%US%C_to_degC, T0(is,js,5) * fx%US%C_to_degC, thr=1.0e-12, &
                  more="the water that stays in the bottom layer is unchanged [degC]")
  call check_real(error, st%tv%internal_heat(is,js) * (fx%US%C_to_degC * fx%US%R_to_kg_m3 * fx%US%Z_to_m), &
                  heat_per_cp(), thr=rel_tol*heat_per_cp(), more="the internal heat is the heat applied over Cp")
  call check_real(error, fx%GV%H_to_RZ * sum(st%h(is,js,:) * st%tv%T(is,js,:) - h0(is,js,:) * T0(is,js,:)), &
                  st%tv%internal_heat(is,js), thr=rel_tol*st%tv%internal_heat(is,js), &
                  more="the change in the column heat is the internal heat")
  call restore_shared_grid(fx, gcopy)
  call clean_up_state(st)
  call geothermal_end(CS)
  call test_fixture_end(fx)
end subroutine test_entraining_isopycnal

!> When the density change per degree is between GEOTHERMAL_DRHO_DT_INPLACE and zero, a fraction
!! (c - dRcv_dT) / c of the heat, here 0.6, warms the layer in place, and the rest is used to move water.
subroutine test_entraining_partial(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(geo_state), target :: st ! The state
  type(geothermal_CS) :: CS ! The control structure
  real, allocatable :: T0(:,:,:), h0(:,:,:) ! The initial temperature [C ~> degC] and thicknesses [H ~> m or kg m-2]
  real :: QH, dT5, dRcv, h_tr, T5, T4_exp ! The heat per Cp [degC H], the in-place warming of the bottom layer
                         ! [degC], the density difference to the layer above [kg m-3], the thickness that
                         ! moves [H], and the temperatures of layers 5 and 4 [degC]
  type(shared_grid_copy) :: gcopy ! The copy of the shared grids that is restored at the end
  integer :: is, js

  call test_fixture_init(fx, "geo_entraining_partial", [ eos_lines, [ character(len=60) :: &
      'GEOTHERMAL_SCALE = 100.0', 'GEOTHERMAL_THICKNESS = 0.1', 'GEOTHERMAL_DRHO_DT_INPLACE = -0.5' ] ])
  call init_geo(fx, CS, .false.)
  call set_up_state(fx, st)
  call save_shared_grid(fx, gcopy)
  call set_up_isopycnal(fx, st)
  is = fx%G%isc ; js = fx%G%jsc
  T0 = st%tv%T ; h0 = st%h
  call geothermal_entraining(st%h, st%tv, dt_s*fx%US%s_to_T, st%ea, st%eb, fx%G, fx%GV, fx%US, CS)

  QH = (Q_mks * dt_s / Cp_mks) * fx%GV%kg_m2_to_H
  dT5 = 0.6 * QH / (layer_m * fx%GV%m_to_H)
  dRcv = 1.0 - 0.2*dT5
  h_tr = 0.2 * (0.4*QH) / dRcv
  T5 = T0(is,js,5) * fx%US%C_to_degC + dT5
  T4_exp = ((layer_m*fx%GV%m_to_H) * T0(is,js,4) * fx%US%C_to_degC + h_tr*T5 + 0.4*QH) / (layer_m*fx%GV%m_to_H + h_tr)
  call check_real(error, st%h(is,js,5) * fx%GV%H_to_kg_m2, (h0(is,js,5) - h_tr) * fx%GV%H_to_kg_m2, &
                  thr=rel_tol*layer_mass(fx), more="the bottom layer loses the moved water [kg m-2]")
  call check_real(error, st%tv%T(is,js,5) * fx%US%C_to_degC, T5, thr=1.0e-9, &
                  more="the bottom layer is warmed in place by 60 percent of the heat [degC]")
  call check_real(error, st%tv%T(is,js,4) * fx%US%C_to_degC, T4_exp, thr=1.0e-9, &
                  more="the layer above takes in the rest of the heat with the moved water [degC]")
  call check_real(error, fx%GV%H_to_RZ * sum(st%h(is,js,:) * st%tv%T(is,js,:) - h0(is,js,:) * T0(is,js,:)), &
                  st%tv%internal_heat(is,js), thr=rel_tol*st%tv%internal_heat(is,js), &
                  more="the change in the column heat is the internal heat")
  call restore_shared_grid(fx, gcopy)
  call clean_up_state(st)
  call geothermal_end(CS)
  call test_fixture_end(fx)
end subroutine test_entraining_partial

!> If the heat is more than can be used to move the layer to the density of the layer above, the whole layer is
!! moved (except for the minimum thickness) and the remaining heat goes into the layers above.  The heat that is
!! applied and the mass are conserved.
subroutine test_entraining_large(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(geo_state), target :: st ! The state
  type(geothermal_CS) :: CS ! The control structure
  real, allocatable :: T0(:,:,:), h0(:,:,:) ! The initial temperature [C ~> degC] and thicknesses [H ~> m or kg m-2]
  type(shared_grid_copy) :: gcopy ! The copy of the shared grids that is restored at the end
  integer :: is, js

  call test_fixture_init(fx, "geo_entraining_large", [ eos_lines, [ character(len=60) :: &
      'GEOTHERMAL_SCALE = 300000.0', 'GEOTHERMAL_THICKNESS = 0.1' ] ])
  call init_geo(fx, CS, .false.)
  call set_up_state(fx, st)
  call save_shared_grid(fx, gcopy)
  call set_up_isopycnal(fx, st)
  is = fx%G%isc ; js = fx%G%jsc
  T0 = st%tv%T ; h0 = st%h
  call geothermal_entraining(st%h, st%tv, dt_s*fx%US%s_to_T, st%ea, st%eb, fx%G, fx%GV, fx%US, CS)
  ! The thickness that is left is the difference of numbers that are 10 orders of magnitude larger, so it is only
  ! accurate to a few parts in 1e4.
  call check_real(error, st%h(is,js,5) / fx%GV%Angstrom_H, 1.0, thr=1.0e-3, &
                  more="the bottom layer is reduced to the minimum thickness")
  call check_real(error, sum(st%h(is,js,:)) * fx%GV%H_to_kg_m2, sum(h0(is,js,:)) * fx%GV%H_to_kg_m2, &
                  thr=1.0e-12*5.0*layer_mass(fx), more="mass is conserved")
  call check_real(error, fx%GV%H_to_RZ * sum(st%h(is,js,:) * st%tv%T(is,js,:) - h0(is,js,:) * T0(is,js,:)), &
                  st%tv%internal_heat(is,js), thr=1.0e-8*st%tv%internal_heat(is,js), &
                  more="the change in the column heat is the internal heat")
  call check(error, st%tv%internal_heat(is,js) > 0.0, more="heat was applied")
  call check(error, st%tv%internal_heat(is,js) * (fx%US%C_to_degC * fx%US%R_to_kg_m3 * fx%US%Z_to_m) < &
                    300000.0 * dt_s / Cp_mks * (1.0 + 1.0e-10), more="no more than the available heat is applied")
  call restore_shared_grid(fx, gcopy)
  call clean_up_state(st)
  call geothermal_end(CS)
  call test_fixture_end(fx)
end subroutine test_entraining_large

!> With layers 3 to 5 as the buffer layers that are below the variable density layers 1 and 2, and the target density
!! of the layer above layer 5 lower than the density of layer 2, the heated water from layer 5 is moved up to layer 2,
!! which is the lowest of the layers of variable density.  The water that is heated until it is as dense as layer 2
!! is 1 kg m-3 lighter, so it warms by 5 degC, with the same thickness as in the case with the layers in the sequence
!! of target densities, and the layers that it moves through get the entrainment.
subroutine test_entraining_buffer(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(geo_state), target :: st ! The state
  type(geothermal_CS) :: CS ! The control structure
  real, allocatable :: T0(:,:,:), h0(:,:,:) ! The initial temperature [C ~> degC] and thicknesses [H ~> m or kg m-2]
  type(shared_grid_copy) :: gcopy ! The copy of the shared grids that is restored at the end
  real :: QH, h_tr ! The heat per Cp [degC H] and the thickness that moves [H]
  real :: rho_exp(5) ! The densities of the layers [kg m-3]
  real, parameter :: Rlay_mks(5) = [1020.0, 1021.0, 1022.0, 1023.0, 1025.0] ! Target densities [kg m-3]
  integer :: k, is, js

  call test_fixture_init(fx, "geo_entraining_buffer", [ eos_lines, [ character(len=60) :: &
      'GEOTHERMAL_SCALE = 100.0', 'GEOTHERMAL_THICKNESS = 0.1' ] ])
  call init_geo(fx, CS, .false.)
  call set_up_state(fx, st)
  is = fx%G%isc ; js = fx%G%jsc
  call save_shared_grid(fx, gcopy)
  fx%GV%nk_rho_varies = 2
  ! The densities are 1028 - 0.2 T when the salinity is 35 ppt
  rho_exp(:) = [1023.0, 1024.0, 1024.5, 1024.8, 1025.0]
  do k=1,5
    st%tv%T(:,:,k) = ((1028.0 - rho_exp(k)) / 0.2) * fx%US%degC_to_C
    fx%GV%Rlay(k) = Rlay_mks(k) * fx%US%kg_m3_to_R
  enddo
  T0 = st%tv%T ; h0 = st%h
  call geothermal_entraining(st%h, st%tv, dt_s*fx%US%s_to_T, st%ea, st%eb, fx%G, fx%GV, fx%US, CS)
  ! The thickness that is moved is that which warms by 5 degC, which has a density that is 1 kg m-3 lighter than layer
  ! 5, and the same density as layer 2, whose density is 1024 kg m-3.
  QH = (Q_mks * dt_s / Cp_mks) * fx%GV%kg_m2_to_H
  h_tr = 0.2 * QH / 1.0
  call check_real(error, st%h(is,js,5) * fx%GV%H_to_kg_m2, (h0(is,js,5) - h_tr) * fx%GV%H_to_kg_m2, &
                  thr=rel_tol*layer_mass(fx), more="the bottom layer loses the heated water [kg m-2]")
  call check_real(error, st%h(is,js,2) * fx%GV%H_to_kg_m2, (h0(is,js,2) + h_tr) * fx%GV%H_to_kg_m2, &
                  thr=rel_tol*layer_mass(fx), more="the lowest variable density layer gains the heated water [kg m-2]")
  do k=2,4
    call check_real(error, st%eb(is,js,k) * fx%GV%H_to_kg_m2, h_tr * fx%GV%H_to_kg_m2, thr=rel_tol*layer_mass(fx), &
                    more="the water moves through layers 3 and 4 to layer 2, which are given entrainment [kg m-2]")
  enddo
  call check_real(error, st%eb(is,js,1), 0.0, thr=0.0, more="the layer above is not entrained from")
  call check_real(error, st%h(is,js,3) * fx%GV%H_to_kg_m2, h0(is,js,3) * fx%GV%H_to_kg_m2, thr=0.0, &
                  more="layers that are moved through are not changed in thickness [kg m-2]")
  call check_real(error, fx%GV%H_to_RZ * sum(st%h(is,js,:) * st%tv%T(is,js,:) - h0(is,js,:) * T0(is,js,:)), &
                  st%tv%internal_heat(is,js), thr=rel_tol*st%tv%internal_heat(is,js), &
                  more="the change in the column heat is the internal heat")
  call restore_shared_grid(fx, gcopy)
  call clean_up_state(st)
  call geothermal_end(CS)
  call test_fixture_end(fx)
end subroutine test_entraining_buffer

!> Heating over a halo of width 1 gives the same temperatures in the halo as in the computational domain, because the
!! columns are all the same, for both forms of the heating.
subroutine test_halo(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(geo_state), target :: st ! The state
  type(geothermal_CS) :: CS ! The control structure
  real, allocatable :: T0(:,:,:), BFlx(:,:) ! The initial temperature [C ~> degC] and the buoyancy flux
                         ! [Z2 T-3 ~> m2 s-3]
  integer :: k, is, js

  call test_fixture_init(fx, "geo_halo", [ eos_lines, [ character(len=60) :: 'GEOTHERMAL_SCALE = 100.0', &
      'GEOTHERMAL_THICKNESS = 30.0' ] ])
  call init_geo(fx, CS, .true.)
  call set_up_state(fx, st)
  is = fx%G%isc ; js = fx%G%jsc
  T0 = st%tv%T
  allocate(BFlx(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.0)
  call geothermal_in_place(st%h, st%tv, dt_s*fx%US%s_to_T, fx%G, fx%GV, fx%US, CS, BFlx, halo=1)
  do k=4,5
    call check_real(error, st%tv%T(is-1,js,k) * fx%US%C_to_degC, st%tv%T(is,js,k) * fx%US%C_to_degC, thr=1.0e-12, &
                    more="heating in place in the halo agrees with the interior [degC]")
    call check(error, st%tv%T(is-1,js,k) > T0(is-1,js,k), more="the halo is heated")
  enddo
  call check_real(error, st%tv%T(is-2,js,5) - T0(is-2,js,5), 0.0, thr=0.0, more="outside the halo is not heated")
  st%tv%T = T0
  call geothermal_entraining(st%h, st%tv, dt_s*fx%US%s_to_T, st%ea, st%eb, fx%G, fx%GV, fx%US, CS, halo=1)
  call check(error, st%tv%T(is-1,js+1,5) > T0(is-1,js+1,5), more="entraining heating of the halo")
  call check_real(error, st%tv%T(is-1,js+1,5) * fx%US%C_to_degC, st%tv%T(is,js,5) * fx%US%C_to_degC, thr=1.0e-12, &
                  more="entraining heating in the halo agrees with the interior [degC]")
  call clean_up_state(st)
  call geothermal_end(CS)
  call test_fixture_end(fx)
end subroutine test_halo

end module MOM_geothermal_tests
