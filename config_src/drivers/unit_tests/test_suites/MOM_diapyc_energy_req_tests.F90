! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the diapycnal mixing energy requirement calculation in MOM_diapyc_energy_req.
!!
!! The tests use the shared grid of the test fixture (a flat 4 x 3 x 5 Cartesian grid), a linear equation of
!! state, rho = 1000 - 0.2 T + 0.8 S, and columns of five 100 m thick layers.  When the diffusivity is non-zero at
!! a single interior interface, the implicit diffusion mixes only the two layers next to that interface, and the
!! energy that is required has a closed form that is found here by hand: with equal layer thicknesses h and
!! c = Kd dt / h**2, the temperatures change by -/+ f dT with f = c / (1 + 2 c), and the change in potential energy is
!! the sum over the two layers of the mass, times the pressure at the center of the layer, times the change in
!! specific volume.  The diffusivities are kept small enough that the limit that the code puts on Kd dt / dz is not
!! reached.  The tests also check the limits of no mixing and no stratification.  Inputs are set in MKS
!! units and converted with the unit scaling and the vertical grid of the fixture, and results are compared in MKS
!! units, so that running the suite with dimensional rescaling tests dimensional consistency.
module MOM_diapyc_energy_req_tests

use MOM_diapyc_energy_req, only : diapyc_energy_req_CS, diapyc_energy_req_init, diapyc_energy_req_calc
use MOM_diapyc_energy_req, only : diapyc_energy_req_test, diapyc_energy_req_end
use MOM_EOS, only : EOS_type, EOS_init
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, check_real_array
use MOM_variables, only : thermo_var_ptrs
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, collect_diag_tests

real, parameter :: dz_m = 100.0 !< The thickness of each layer [m]
real, parameter :: dt_s = 1800.0 !< The time step used for the tests [s]
real, parameter :: drho_dT = -0.2 !< The derivative of density with temperature of the linear EOS [kg m-3 degC-1]
real, parameter :: drho_dS = 0.8 !< The derivative of density with salinity of the linear EOS [kg m-3 ppt-1]
real, parameter :: rho_ref = 1000.0 !< The density of the linear EOS at zero temperature and salinity [kg m-3]

!> The state and equation of state of a test
type :: er_case
  type(diapyc_energy_req_CS), pointer :: CS => NULL() !< The control structure of the module
  type(EOS_type) :: EOS !< The equation of state
  type(thermo_var_ptrs) :: tv !< The thermodynamic state
  real, allocatable :: T3(:,:,:) !< Temperature, which tv points to [C ~> degC]
  real, allocatable :: S3(:,:,:) !< Salinity, which tv points to [S ~> ppt]
  real, allocatable :: h3(:,:,:) !< Layer thicknesses [H ~> m or kg m-2]
  real, allocatable :: Kd3(:,:,:) !< Interface diffusivities [H Z T-1 ~> m2 s-1 or kg m-1 s-1]
end type er_case

contains

!> Collect the tests of the energy requirement calculation
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("init reads and rescales every parameter", test_init), &
    new_unittest("init with an associated control structure keeps it, and end deallocates it", test_init_twice), &
    new_unittest("no diffusivity requires no energy", test_zero_kd), &
    new_unittest("an unstratified column requires no energy", test_unstratified), &
    new_unittest("mixing across one interface matches the potential energy change by hand", test_two_layer), &
    new_unittest("the column height correction adds the scaled energy lost to gravity waves", test_col_ht), &
    new_unittest("mixing a statically unstable column releases energy", test_unstable), &
    new_unittest("salinity stratification contributes to the energy requirement", test_salinity), &
    new_unittest("the test driver leaves the state unchanged and handles both diffusivity sources", test_driver) ]
end subroutine collect_tests

!> Collect the single test that requests the diagnostics of the energy requirement test driver
subroutine collect_diag_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("diagnostics of the test driver are registered and posted", test_diagnostics) ]
end subroutine collect_diag_tests

!> Set up the module and the arrays of the state for a test, which has uniform layers of 100 m, a salinity
!! of 35 ppt and a temperature of 10 degC.
subroutine begin(fx, c, name, params)
  type(test_fixture_type), intent(inout) :: fx     !< The model setup, which gets the parameters of the test
  type(er_case), target,   intent(inout) :: c      !< The state and structures of the test
  character(len=*),        intent(in)    :: name   !< The name of the test
  character(len=*),        intent(in)    :: params(:) !< Parameters of the test, in MOM_input format
  integer :: isd, ied, jsd, jed, nz ! The array bounds

  call test_fixture_init(fx, name, [character(len=60) :: 'EQN_OF_STATE = "LINEAR"', params])
  nullify(c%CS)
  call diapyc_energy_req_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, c%CS)
  call EOS_init(fx%PF, c%EOS, fx%US)
  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed ; nz = fx%GV%ke
  allocate(c%T3(isd:ied,jsd:jed,nz), c%S3(isd:ied,jsd:jed,nz), c%h3(isd:ied,jsd:jed,nz), source=0.0)
  allocate(c%Kd3(isd:ied,jsd:jed,nz+1), source=0.0)
  c%tv%eqn_of_state => c%EOS
  c%tv%T => c%T3 ; c%tv%S => c%S3
  c%h3(:,:,:) = dz_m * fx%GV%m_to_H
  c%T3(:,:,:) = 10.0 * fx%US%degC_to_C
  c%S3(:,:,:) = 35.0 * fx%US%ppt_to_S
end subroutine begin

!> Release the module and the parameters of a test
subroutine finish(fx, c)
  type(test_fixture_type), intent(inout) :: fx !< The model setup
  type(er_case),           intent(inout) :: c  !< The state and structures of the test

  call diapyc_energy_req_end(c%CS)
  deallocate(c%T3, c%S3, c%h3, c%Kd3)
  call test_fixture_end(fx)
end subroutine finish

!> The gravitational acceleration in MKS units [m s-2]
real function g_mks(fx)
  type(test_fixture_type), intent(in) :: fx !< The model setup

  g_mks = fx%GV%g_Earth * (fx%US%L_to_m**2 * fx%US%m_to_Z * fx%US%s_to_T**2)
end function g_mks

!> Call the energy requirement calculation for a column of five layers of the test state, and return the
!! rate of energy use in MKS units [W m-2].  The diffusivity [m2 s-1] is given at the interior interfaces.
real function column_energy(fx, c, Kd_m2s)
  type(test_fixture_type), intent(in)    :: fx     !< The model setup
  type(er_case),           intent(inout) :: c      !< The state and structures of the test
  real,                    intent(in)    :: Kd_m2s(:) !< The diffusivity at the five interfaces [m2 s-1]
  real :: Kd(size(Kd_m2s)) ! The diffusivity [H Z T-1 ~> m2 s-1 or kg m-1 s-1]
  real :: dz(fx%GV%ke) ! The vertical distance across layers [Z ~> m]
  real :: energy ! The rate of energy use [R Z L2 T-3 ~> W m-2]
  integer :: i, j ! Indices of the column used

  i = fx%G%isc ; j = fx%G%jsc
  dz(:) = dz_m * fx%US%m_to_Z
  Kd(:) = Kd_m2s(:) * fx%GV%m2_s_to_HZ_T
  call diapyc_energy_req_calc(c%h3(i,j,:), dz, c%T3(i,j,:), c%S3(i,j,:), Kd, energy, dt_s * fx%US%s_to_T, &
                              c%tv, fx%G, fx%GV, fx%US, CS=c%CS)
  column_energy = energy * (fx%US%RZ_to_kg_m2 * fx%US%L_T_to_m_s**2 * fx%US%s_to_T)
end function column_energy

!> The rate of energy use in MKS units [W m-2] for diffusion at the interface between layers 2 and 3 of the
!! column, from a hand calculation of the mixing of the two layers.  The column height correction is scaled by
!! ht_scale, as it is by ENERGY_REQ_COL_HT_SCALING.
real function pair_energy(fx, Ta, Sa, Tb, Sb, Kd, ht_scale)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  real,                    intent(in) :: Ta !< The temperature of layer 2 [degC]
  real,                    intent(in) :: Sa !< The salinity of layer 2 [ppt]
  real,                    intent(in) :: Tb !< The temperature of layer 3 [degC]
  real,                    intent(in) :: Sb !< The salinity of layer 3 [ppt]
  real,                    intent(in) :: Kd !< The diffusivity at the interface [m2 s-1]
  real,                    intent(in) :: ht_scale !< The scaling of the column height correction [nondim]
  real :: c, f ! The diffusive coupling Kd dt / dz**2 and its implicit mixing fraction c/(1+2c) [nondim]
  real :: rho_a, rho_b ! The densities of the two layers [kg m-3]
  real :: m, pa, pb, p_int ! The mass of a layer [kg m-2] and the pressures at layer centers and the interface [Pa]
  real :: dTa, dTb, dSa, dSb ! The changes in temperature [degC] and salinity [ppt] of the two layers
  real :: dsv_dT_a, dsv_dT_b, dsv_dS_a, dsv_dS_b ! Specific volume derivatives [m3 kg-1 degC-1] and [m3 kg-1 ppt-1]
  real :: PE, ht_chg ! The potential energy change [J m-2] and the scaled column height change [m]

  c = Kd * dt_s / dz_m**2
  f = c / (1.0 + 2.0 * c)
  dTa = -f * (Ta - Tb) ; dTb = f * (Ta - Tb)
  dSa = -f * (Sa - Sb) ; dSb = f * (Ta - Tb) * 0.0 + f * (Sa - Sb)
  rho_a = rho_ref + drho_dT * Ta + drho_dS * Sa
  rho_b = rho_ref + drho_dT * Tb + drho_dS * Sb
  dsv_dT_a = -drho_dT / rho_a**2 ; dsv_dS_a = -drho_dS / rho_a**2
  dsv_dT_b = -drho_dT / rho_b**2 ; dsv_dS_b = -drho_dS / rho_b**2
  m = fx%GV%Rho0 * fx%US%R_to_kg_m3 * dz_m
  pa = g_mks(fx) * (fx%GV%Rho0 * fx%US%R_to_kg_m3) * 1.5 * dz_m
  pb = g_mks(fx) * (fx%GV%Rho0 * fx%US%R_to_kg_m3) * 2.5 * dz_m
  p_int = g_mks(fx) * (fx%GV%Rho0 * fx%US%R_to_kg_m3) * 2.0 * dz_m
  PE = m * (pa * (dsv_dT_a * dTa + dsv_dS_a * dSa) + pb * (dsv_dT_b * dTb + dsv_dS_b * dSb))
  ht_chg = ht_scale * m * ((dsv_dT_a * dTa + dsv_dS_a * dSa) + (dsv_dT_b * dTb + dsv_dS_b * dSb))
  if (ht_chg < 0.0) PE = PE - p_int * ht_chg
  pair_energy = PE / dt_s
end function pair_energy

!> Every parameter that is set in the parameter file is read, with its default when it is not.
subroutine test_init(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(er_case), target :: c ! The state and structures of the test

  call begin(fx, c, "er_init_defaults", [character(len=60) ::])
  call check(error, associated(c%CS), .true., more="the control structure is allocated")
  call check(error, associated(c%CS%diag), .true., more="the diagnostic handle is stored")
  call check_real(error, c%CS%test_Kh_scaling, 1.0, more="default ENERGY_REQ_KH_SCALING")
  call check_real(error, c%CS%ColHt_scaling, 1.0, more="default ENERGY_REQ_COL_HT_SCALING")
  call check(error, c%CS%use_test_Kh_profile, .false., more="default ENERGY_REQ_USE_TEST_PROFILE")
  call check_real(error, c%CS%VonKar, 0.41, more="default VON_KARMAN_CONST")
  call check(error, c%CS%id_ERt > 0, .false., more="no diagnostics are requested")
  call finish(fx, c)

  call begin(fx, c, "er_init_overrides", [character(len=60) :: 'ENERGY_REQ_KH_SCALING = 2.5', &
             'ENERGY_REQ_COL_HT_SCALING = 0.5', 'ENERGY_REQ_USE_TEST_PROFILE = True', 'VON_KARMAN_CONST = 0.4'])
  call check_real(error, c%CS%test_Kh_scaling, 2.5, more="ENERGY_REQ_KH_SCALING")
  call check_real(error, c%CS%ColHt_scaling, 0.5, more="ENERGY_REQ_COL_HT_SCALING")
  call check(error, c%CS%use_test_Kh_profile, .true., more="ENERGY_REQ_USE_TEST_PROFILE")
  call check_real(error, c%CS%VonKar, 0.4, more="VON_KARMAN_CONST")
  call finish(fx, c)
end subroutine test_init

!> A second call to the initialization with an associated control structure returns without changes, and the
!! end routine deallocates the control structure.
subroutine test_init_twice(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(er_case), target :: c ! The state and structures of the test
  type(diapyc_energy_req_CS), pointer :: first ! The control structure after the first call

  call begin(fx, c, "er_init_twice", [character(len=60) :: 'ENERGY_REQ_KH_SCALING = 3.0'])
  first => c%CS
  call diapyc_energy_req_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, c%CS)
  call check(error, associated(c%CS, first), .true., more="the control structure is not reallocated")
  call check_real(error, c%CS%test_Kh_scaling, 3.0, more="the parameters are unchanged by the second call")
  call diapyc_energy_req_end(c%CS)
  call check(error, associated(c%CS), .false., more="the control structure is deallocated by the end routine")
  call diapyc_energy_req_end(c%CS)
  call check(error, associated(c%CS), .false., more="ending an unallocated control structure is harmless")
  allocate(c%CS) ; c%CS%initialized = .true.
  call finish(fx, c)
end subroutine test_init_twice

!> With no diffusivity the layers are not mixed, so the energy requirement is zero for a stratified column.
subroutine test_zero_kd(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(er_case), target :: c ! The state and structures of the test
  integer :: k ! A layer index

  call begin(fx, c, "er_zero_kd", [character(len=60) ::])
  do k=1,fx%GV%ke ; c%T3(:,:,k) = (20.0 - 3.0 * real(k)) * fx%US%degC_to_C ; enddo
  call check_real(error, column_energy(fx, c, [0.0, 0.0, 0.0, 0.0, 0.0, 0.0]), 0.0, thr=1.0e-30, &
                  more="a stratified column with no diffusivity needs no energy")
  call finish(fx, c)
end subroutine test_zero_kd

!> With uniform temperature and salinity, mixing changes nothing, so the energy requirement is zero for any
!! diffusivity.
subroutine test_unstratified(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(er_case), target :: c ! The state and structures of the test

  call begin(fx, c, "er_unstratified", [character(len=60) ::])
  call check_real(error, column_energy(fx, c, [0.0, 1.0e-2, 1.0, 1.0e-1, 5.0, 0.0]), 0.0, thr=1.0e-12, &
                  more="a uniform column needs no energy for any diffusivity")
  call finish(fx, c)
end subroutine test_unstratified

!> Diffusion across one interface of a stable column, with the column height correction turned off so that
!! the potential energy change is only the sum of the changes in specific volume times the layer pressures.
subroutine test_two_layer(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(er_case), target :: c ! The state and structures of the test
  real :: Kds(4), E ! The diffusivities used [m2 s-1] and the energy requirement [W m-2]
  real :: E_prev ! The energy requirement for the previous diffusivity [W m-2]
  integer :: n ! A diffusivity index

  call begin(fx, c, "er_two_layer", [character(len=60) :: 'ENERGY_REQ_COL_HT_SCALING = 0.0'])
  c%T3(:,:,:) = 10.0 * fx%US%degC_to_C
  c%T3(:,:,3:5) = 6.0 * fx%US%degC_to_C
  Kds = [1.0e-4, 1.0e-2, 1.0e-1, 1.0]
  E_prev = 0.0
  do n=1,size(Kds)
    E = column_energy(fx, c, [0.0, 0.0, Kds(n), 0.0, 0.0, 0.0])
    call check_real(error, E, pair_energy(fx, 10.0, 35.0, 6.0, 35.0, Kds(n), 0.0), rel=.true., thr=1.0e-8, &
                    more="two-layer mixing energy by hand, Kd index "//char(ichar('0') + n))
    call check(error, E > E_prev, .true., more="the energy requirement increases with diffusivity, Kd index "// &
               char(ichar('0') + n))
    E_prev = E
  enddo
  call finish(fx, c)
end subroutine test_two_layer

!> The energy that is radiated away by a decrease of the column height is added to the requirement, in
!! proportion to ENERGY_REQ_COL_HT_SCALING.  Mixing the cold, dense water below with the warm water above
!! decreases the column height.
subroutine test_col_ht(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(er_case), target :: c ! The state and structures of the test
  real :: E0, E1, E2 ! The energy requirements with scalings of 0, 1 and 2 [W m-2]
  integer :: n ! A scaling index
  real :: scale_n(3) ! The values of ENERGY_REQ_COL_HT_SCALING [nondim]
  real :: E(3) ! The energy requirements for each scaling [W m-2]

  scale_n = [0.0, 1.0, 2.0]
  do n=1,3
    call begin(fx, c, "er_col_ht", [character(len=60) :: 'ENERGY_REQ_COL_HT_SCALING = '//trim(real_str(scale_n(n)))])
    c%T3(:,:,1:2) = 12.0 * fx%US%degC_to_C
    c%T3(:,:,3:5) = 4.0 * fx%US%degC_to_C
    E(n) = column_energy(fx, c, [0.0, 0.0, 1.0, 0.0, 0.0, 0.0])
    call check_real(error, E(n), pair_energy(fx, 12.0, 35.0, 4.0, 35.0, 1.0, scale_n(n)), rel=.true., thr=1.0e-8, &
                    more="two-layer mixing energy with the column height scaling "//trim(real_str(scale_n(n))))
    call finish(fx, c)
  enddo
  E0 = E(1) ; E1 = E(2) ; E2 = E(3)
  call check(error, E1 > E0, .true., more="the column height correction increases the energy requirement")
  call check_real(error, E2 - E1, E1 - E0, rel=.true., thr=1.0e-8, &
                  more="the column height correction is linear in its scaling")
end subroutine test_col_ht

!> A string with a real number with one decimal
function real_str(x) result(s)
  real, intent(in) :: x !< A number [nondim]
  character(len=:), allocatable :: s !< The number as a string
  character(len=16) :: buf ! A buffer for the number

  write(buf, '(f6.1)') x
  s = trim(adjustl(buf))
end function real_str

!> Mixing a column with dense water above light water releases potential energy, so the requirement is negative.
subroutine test_unstable(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(er_case), target :: c ! The state and structures of the test
  real :: E ! The energy requirement [W m-2]

  call begin(fx, c, "er_unstable", [character(len=60) :: 'ENERGY_REQ_COL_HT_SCALING = 0.0'])
  c%T3(:,:,1:2) = 5.0 * fx%US%degC_to_C
  c%T3(:,:,3:5) = 9.0 * fx%US%degC_to_C
  E = column_energy(fx, c, [0.0, 0.0, 1.0, 0.0, 0.0, 0.0])
  call check(error, E < 0.0, .true., more="mixing dense water over light water releases energy")
  call check_real(error, E, pair_energy(fx, 5.0, 35.0, 9.0, 35.0, 1.0, 0.0), rel=.true., thr=1.0e-8, &
                  more="the energy released by mixing an unstable pair, by hand")
  call finish(fx, c)
end subroutine test_unstable

!> A salinity step contributes with its own specific volume derivative, and cancels a temperature step that has
!! the same effect on density.
subroutine test_salinity(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(er_case), target :: c ! The state and structures of the test
  real :: E ! The energy requirement [W m-2]

  call begin(fx, c, "er_salinity", [character(len=60) :: 'ENERGY_REQ_COL_HT_SCALING = 0.0'])
  ! The layers below are saltier, and so denser, than those above, with the same temperature.
  c%S3(:,:,3:5) = 36.0 * fx%US%ppt_to_S
  E = column_energy(fx, c, [0.0, 0.0, 1.0, 0.0, 0.0, 0.0])
  call check_real(error, E, pair_energy(fx, 10.0, 35.0, 10.0, 36.0, 1.0, 0.0), rel=.true., thr=1.0e-8, &
                  more="salinity step mixing energy by hand")
  call check(error, E > 0.0, .true., more="mixing a salinity stratification needs energy")
  ! Warmer and saltier below, with a salinity increase that balances the density decrease from the warming, so
  ! the density is uniform: drho = -0.2 dT + 0.8 dS = 0 for dT = 4 dS.
  c%T3(:,:,3:5) = 14.0 * fx%US%degC_to_C
  E = column_energy(fx, c, [0.0, 0.0, 1.0, 0.0, 0.0, 0.0])
  call check_real(error, E, pair_energy(fx, 10.0, 35.0, 14.0, 36.0, 1.0, 0.0), rel=.true., thr=1.0e-8, &
                  more="mixing of layers with compensating temperature and salinity, by hand")
  call finish(fx, c)
end subroutine test_salinity

!> The test driver works on every ocean column, with a diffusivity that is given or its internal profile, and
!! only writes diagnostics, so the thermodynamic state and thicknesses are unchanged.
subroutine test_driver(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(er_case), target :: c ! The state and structures of the test
  real, allocatable :: T0(:,:,:), S0(:,:,:), h0(:,:,:) ! Copies of the state before the calls
  integer :: k ! A layer index
  integer :: nz ! The number of layers

  call begin(fx, c, "er_driver_given", [character(len=60) :: 'F_0 = 1.0e-4', 'ENERGY_REQ_KH_SCALING = 2.0'])
  nz = fx%GV%ke
  do k=1,nz ; c%T3(:,:,k) = (12.0 - 2.0 * real(k)) * fx%US%degC_to_C ; enddo
  c%Kd3(:,:,:) = 1.0e-3 * fx%GV%m2_s_to_HZ_T
  allocate(T0, S0, h0, mold=c%T3)
  T0(:,:,:) = c%T3(:,:,:) ; S0(:,:,:) = c%S3(:,:,:) ; h0(:,:,:) = c%h3(:,:,:)
  call diapyc_energy_req_test(c%h3, dt_s * fx%US%s_to_T, c%tv, fx%G, fx%GV, fx%US, c%CS, c%Kd3)
  call check_real_array(error, [c%T3(fx%G%isc,fx%G%jsc,:), c%S3(fx%G%isc,fx%G%jsc,:), c%h3(fx%G%isc,fx%G%jsc,:)], &
                        [T0(fx%G%isc,fx%G%jsc,:), S0(fx%G%isc,fx%G%jsc,:), h0(fx%G%isc,fx%G%jsc,:)], thr=0.0, &
                        more="the state is unchanged by the test driver with a given diffusivity")
  call finish(fx, c)

  call begin(fx, c, "er_driver_profile", [character(len=60) :: 'F_0 = 1.0e-4', 'ENERGY_REQ_USE_TEST_PROFILE = True'])
  do k=1,nz ; c%T3(:,:,k) = (12.0 - 2.0 * real(k)) * fx%US%degC_to_C ; enddo
  T0(:,:,:) = c%T3(:,:,:)
  call diapyc_energy_req_test(c%h3, dt_s * fx%US%s_to_T, c%tv, fx%G, fx%GV, fx%US, c%CS, c%Kd3)
  call check_real_array(error, c%T3(fx%G%isc,fx%G%jsc,:), T0(fx%G%isc,fx%G%jsc,:), thr=0.0, &
                        more="the state is unchanged by the test driver with its test profile of diffusivity")
  call finish(fx, c)

  call begin(fx, c, "er_driver_noKd", [character(len=60) :: 'F_0 = 1.0e-4', 'ENERGY_REQ_COL_HT_SCALING = 0.0'])
  do k=1,nz ; c%T3(:,:,k) = (12.0 - 2.0 * real(k)) * fx%US%degC_to_C ; enddo
  call diapyc_energy_req_test(c%h3, dt_s * fx%US%s_to_T, c%tv, fx%G, fx%GV, fx%US, c%CS)
  call check_real_array(error, c%h3(fx%G%isc,fx%G%jsc,:), h0(fx%G%isc,fx%G%jsc,:), thr=0.0, &
                        more="the thicknesses are unchanged by the test driver with its default profile")
  call finish(fx, c)
end subroutine test_driver

!> With the diagnostics requested, the driver registers and posts the energy requirements, the diffusivity and
!! the profiles before and after mixing.  The energy requirement of the same column is unchanged by the posting.
subroutine test_diagnostics(error)
  use MOM_diag_mediator, only : enable_averaging, disable_averaging
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(er_case), target :: c ! The state and structures of the test
  integer :: ids(18) ! The diagnostic ids that are turned off for the second run
  real :: E1, E2 ! The energy requirements of the same column without and with the diagnostics requested [W m-2]
  integer :: k, nz ! A layer index and the number of layers

  call begin(fx, c, "er_diagnostics", [character(len=60) :: 'F_0 = 1.0e-4'])
  nz = fx%GV%ke
  do k=1,nz ; c%T3(:,:,k) = (12.0 - 2.0 * real(k)) * fx%US%degC_to_C ; enddo
  c%Kd3(:,:,:) = 1.0e-3 * fx%GV%m2_s_to_HZ_T
  call check(error, c%CS%id_ERt > 0, .true., more="the top-down energy requirement is requested")
  call check(error, c%CS%id_ERb > 0, .true., more="the bottom-up energy requirement is requested")
  call check(error, c%CS%id_ERc > 0, .true., more="the center-last energy requirement is requested")
  call check(error, c%CS%id_ERh > 0, .true., more="the halves energy requirement is requested")
  call check(error, c%CS%id_N2_f > 0, .true., more="the final stratification is requested")
  call check(error, c%CS%id_zInt > 0, .true., more="the interface heights are requested")
  call enable_averaging(dt_s * fx%US%s_to_T, fx%Time, fx%diag)
  call diapyc_energy_req_test(c%h3, dt_s * fx%US%s_to_T, c%tv, fx%G, fx%GV, fx%US, c%CS, c%Kd3)
  E1 = column_energy(fx, c, [0.0, 1.0e-3, 1.0e-3, 1.0e-3, 1.0e-3, 0.0])
  call disable_averaging(fx%diag)
  ids = [c%CS%id_ERt, c%CS%id_ERb, c%CS%id_ERc, c%CS%id_ERh, c%CS%id_Kddt, c%CS%id_Kd, c%CS%id_CHCt, &
         c%CS%id_CHCb, c%CS%id_CHCc, c%CS%id_CHCh, c%CS%id_T0, c%CS%id_Tf, c%CS%id_S0, c%CS%id_Sf, &
         c%CS%id_N2_0, c%CS%id_N2_f, c%CS%id_h, c%CS%id_zInt]
  c%CS%id_ERt = -1 ; c%CS%id_ERb = -1 ; c%CS%id_ERc = -1 ; c%CS%id_ERh = -1 ; c%CS%id_Kddt = -1
  c%CS%id_Kd = -1 ; c%CS%id_CHCt = -1 ; c%CS%id_CHCb = -1 ; c%CS%id_CHCc = -1 ; c%CS%id_CHCh = -1
  c%CS%id_T0 = -1 ; c%CS%id_Tf = -1 ; c%CS%id_S0 = -1 ; c%CS%id_Sf = -1 ; c%CS%id_N2_0 = -1
  c%CS%id_N2_f = -1 ; c%CS%id_h = -1 ; c%CS%id_zInt = -1
  E2 = column_energy(fx, c, [0.0, 1.0e-3, 1.0e-3, 1.0e-3, 1.0e-3, 0.0])
  call check_real(error, E2, E1, thr=0.0, more="the energy requirement is unchanged by the diagnostics")
  call check(error, E1 > 0.0, .true., more="a stable column with diffusivity needs energy")
  c%CS%id_ERt = ids(1) ; c%CS%id_ERb = ids(2) ; c%CS%id_ERc = ids(3) ; c%CS%id_ERh = ids(4)
  call finish(fx, c)
end subroutine test_diagnostics

end module MOM_diapyc_energy_req_tests
