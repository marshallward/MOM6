! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the diapycnal mixing energy requirement calculation in MOM_diapyc_energy_req with a column of eight
!! layers, which is deep enough that the interfaces above and below the center of the column are both used by the
!! center-last and halves orderings of the mixing.
!!
!! The tests use a linear equation of state, rho = 1000 - 0.2 T + 0.8 S, and layers that are 100 m thick.  When the
!! diffusivity is non-zero at a single interior interface only the two layers next to it mix, whatever the position of
!! the interface in the column, and the energy that is required has a closed form that is found here by hand: with
!! c = Kd dt / h**2 the temperatures change by -/+ f dT with f = c / (1 + 2 c), and the change in potential energy
!! is the sum over the two layers of the mass, times the pressure at the center of the layer, times the change in
!! specific volume, with the column height correction of the module when it is not scaled away.
module MOM_diapyc_energy_req_deep_tests

use MOM_diapyc_energy_req, only : diapyc_energy_req_CS, diapyc_energy_req_init, diapyc_energy_req_calc
use MOM_diapyc_energy_req, only : diapyc_energy_req_end
use MOM_EOS, only : EOS_type, EOS_init
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real
use MOM_variables, only : thermo_var_ptrs
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

real, parameter :: dz_m = 100.0 !< The thickness of each layer [m]
real, parameter :: dt_s = 1800.0 !< The time step used for the tests [s]
real, parameter :: drho_dT = -0.2 !< The derivative of density with temperature of the linear EOS [kg m-3 degC-1]
real, parameter :: drho_dS = 0.8 !< The derivative of density with salinity of the linear EOS [kg m-3 ppt-1]
real, parameter :: rho_ref = 1000.0 !< The density of the linear EOS at zero temperature and salinity [kg m-3]

contains

!> Collect the tests of the energy requirement calculation in a deep column
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("mixing across any one interface of eight layers matches a hand calculation", &
                         test_any_interface), &
            new_unittest("mixing across two separated interfaces of eight layers is the sum of the two", &
                         test_two_interfaces) ]
end subroutine collect_tests

!> The rate of energy use [W m-2] for diffusion at the interface below layer m of a column of equal layers, from a
!! hand calculation of the mixing of layer m and the layer below it, with layer temperatures Ta and Tb.
real function pair_energy(fx, m_lay, Ta, Tb, S, Kd, ht_scale)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  integer,                 intent(in) :: m_lay !< The layer above the interface
  real,                    intent(in) :: Ta !< The temperature of the upper layer [degC]
  real,                    intent(in) :: Tb !< The temperature of the lower layer [degC]
  real,                    intent(in) :: S  !< The salinity of both layers [ppt]
  real,                    intent(in) :: Kd !< The diffusivity at the interface [m2 s-1]
  real,                    intent(in) :: ht_scale !< The scaling of the column height correction [nondim]
  real :: c, f ! The diffusive coupling Kd dt / dz**2 and its implicit mixing fraction c/(1+2c) [nondim]
  real :: rho_a, rho_b ! The densities of the two layers [kg m-3]
  real :: mass, pa, pb, p_int ! The mass of a layer [kg m-2] and the pressures at layer centers and the interface [Pa]
  real :: g_rho ! The gravitational acceleration times the Boussinesq reference density [Pa m-1]
  real :: dTa, dTb ! The changes in temperature of the two layers [degC]
  real :: dsv_a, dsv_b ! The changes in specific volume of the two layers [m3 kg-1]
  real :: PE, ht_chg ! The potential energy change [J m-2] and the scaled column height change [m]

  g_rho = (fx%GV%g_Earth * (fx%US%L_to_m**2 * fx%US%m_to_Z * fx%US%s_to_T**2)) * (fx%GV%Rho0 * fx%US%R_to_kg_m3)
  c = Kd * dt_s / dz_m**2
  f = c / (1.0 + 2.0 * c)
  dTa = -f * (Ta - Tb) ; dTb = f * (Ta - Tb)
  rho_a = rho_ref + drho_dT * Ta + drho_dS * S
  rho_b = rho_ref + drho_dT * Tb + drho_dS * S
  dsv_a = (-drho_dT / rho_a**2) * dTa ; dsv_b = (-drho_dT / rho_b**2) * dTb
  mass = fx%GV%Rho0 * fx%US%R_to_kg_m3 * dz_m
  pa = g_rho * (real(m_lay) - 0.5) * dz_m
  pb = g_rho * (real(m_lay) + 0.5) * dz_m
  p_int = g_rho * real(m_lay) * dz_m
  PE = mass * (pa * dsv_a + pb * dsv_b)
  ht_chg = ht_scale * mass * (dsv_a + dsv_b)
  if (ht_chg < 0.0) PE = PE - p_int * ht_chg
  pair_energy = PE / dt_s
end function pair_energy

!> Call the energy requirement calculation for the column of the model setup, whose layers have the temperatures T_m
!! [degC] and a salinity of 35 ppt, and return the rate of energy use [W m-2].  The diffusivity [m2 s-1] is given at
!! the interfaces.
real function column_energy(fx, EOS, CS, T_m, Kd_m2s)
  type(test_fixture_type),    intent(in)    :: fx !< The model setup
  type(EOS_type), target,     intent(in)    :: EOS !< The equation of state
  type(diapyc_energy_req_CS), pointer       :: CS !< The control structure of the module
  real,                       intent(in)    :: T_m(:) !< The layer temperatures [degC]
  real,                       intent(in)    :: Kd_m2s(:) !< The diffusivity at the interfaces [m2 s-1]
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real :: T(size(T_m)), S(size(T_m)), h(size(T_m)), dz(size(T_m)) ! The state of the column [C ~> degC],
                       ! [S ~> ppt], [H ~> m or kg m-2] and [Z ~> m]
  real :: Kd(size(Kd_m2s)) ! The diffusivity [H Z T-1 ~> m2 s-1 or kg m-1 s-1]
  real :: energy ! The rate of energy use [R Z L2 T-3 ~> W m-2]

  tv%eqn_of_state => EOS
  T(:) = T_m(:) * fx%US%degC_to_C ; S(:) = 35.0 * fx%US%ppt_to_S
  h(:) = dz_m * fx%GV%m_to_H ; dz(:) = dz_m * fx%US%m_to_Z
  Kd(:) = Kd_m2s(:) * fx%GV%m2_s_to_HZ_T
  call diapyc_energy_req_calc(h, dz, T, S, Kd, energy, dt_s * fx%US%s_to_T, tv, fx%G, fx%GV, fx%US, CS=CS)
  column_energy = energy * (fx%US%RZ_to_kg_m2 * fx%US%L_T_to_m_s**2 * fx%US%s_to_T)
end function column_energy

!> Diffusion across any one interface of a stable column of eight layers, with and without the column height
!! correction, is the energy of mixing the two layers next to the interface.
subroutine test_any_interface(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(EOS_type) :: EOS ! The equation of state
  type(diapyc_energy_req_CS), pointer :: CS ! The control structure
  real :: T(8), Kd(9), E ! The layer temperatures [degC], diffusivities [m2 s-1] and energy requirement [W m-2]
  real :: ht_scale ! The scaling of the column height correction [nondim]
  integer :: m, n ! A layer index and the index of the scaling
  character(len=60) :: label ! A description of the case

  do n=0,1
    ht_scale = real(n)
    call test_fixture_init(fx, "er_deep_any", [character(len=60) :: 'EQN_OF_STATE = "LINEAR"', &
                           'ENERGY_REQ_COL_HT_SCALING = '//merge('1.0', '0.0', n == 1)])
    nullify(CS)
    call diapyc_energy_req_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS)
    call EOS_init(fx%PF, EOS, fx%US)
    call check(error, fx%GV%ke, 8, more="the column has eight layers")
    do m=1,7
      T(:) = 10.0 ; T(m+1:) = 6.0
      Kd(:) = 0.0 ; Kd(m+1) = 1.0e-2
      E = column_energy(fx, EOS, CS, T, Kd)
      write(label, '("interface below layer ",i1,", height scaling ",i1)') m, n
      call check_real(error, E, pair_energy(fx, m, 10.0, 6.0, 35.0, 1.0e-2, ht_scale), rel=.true., thr=1.0e-8, &
                      more="mixing energy by hand, "//trim(label)//" [W m-2]")
      call check(error, E > 0.0, .true., more="a stable column needs energy to mix, "//trim(label))
    enddo
    call diapyc_energy_req_end(CS)
    call test_fixture_end(fx)
  enddo
end subroutine test_any_interface

!> Diffusion across two interfaces that are not neighbors mixes two separate pairs of layers, so the energy that is
!! required is the sum of the energies of the two pairs.
subroutine test_two_interfaces(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(EOS_type) :: EOS ! The equation of state
  type(diapyc_energy_req_CS), pointer :: CS ! The control structure
  real :: T(8), Kd(9), E ! The layer temperatures [degC], diffusivities [m2 s-1] and energy requirement [W m-2]

  call test_fixture_init(fx, "er_deep_two", [character(len=60) :: 'EQN_OF_STATE = "LINEAR"', &
                         'ENERGY_REQ_COL_HT_SCALING = 0.0'])
  nullify(CS)
  call diapyc_energy_req_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS)
  call EOS_init(fx%PF, EOS, fx%US)
  ! Layers 1 and 2 are at 10 and 6 degC, layers 3 to 5 are at 6 degC, and layers 6 to 8 are at 12 degC and 8 degC.
  T(:) = [10.0, 6.0, 6.0, 6.0, 6.0, 12.0, 8.0, 8.0]
  Kd(:) = 0.0 ; Kd(2) = 1.0e-2 ; Kd(7) = 3.0e-3
  E = column_energy(fx, EOS, CS, T, Kd)
  call check_real(error, E, pair_energy(fx, 1, 10.0, 6.0, 35.0, 1.0e-2, 0.0) + &
                            pair_energy(fx, 6, 12.0, 8.0, 35.0, 3.0e-3, 0.0), rel=.true., thr=1.0e-8, &
                  more="the energy of two separate pairs is the sum of their energies [W m-2]")
  call diapyc_energy_req_end(CS)
  call test_fixture_end(fx)
end subroutine test_two_interfaces

end module MOM_diapyc_energy_req_deep_tests
