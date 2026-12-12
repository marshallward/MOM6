! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the mixed layer depth diagnostics, by density difference and by mixing energy.
!!
!! The tests use the shared grid of the test fixture (flat 4 x 3 x 5 Cartesian) with a linear equation of state,
!! rho = 1000 - 0.2 T + 0.8 S, and layers that all have the same height d.  The temperature falls by 2 degC per layer
!! from 20 degC at the top and the salinity is 35 ppt, so the density increases by 0.4 kg m-3 per layer, from
!! 1024 kg m-3 in the top layer.  The heights of the layers are those that the diagnostics find, which is
!! H_to_Z times the thickness when there is no array of specific volumes, so that the expected depths are given in
!! terms of d for any equation of state and either form of the thickness units.
module MOM_diagnose_MLD_tests

use MOM_diagnose_MLD, only : diagnoseMLDbyDensityDifference, diagnoseMLDbyEnergy
use MOM_EOS, only : EOS_type, EOS_init
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real
use MOM_variables, only : thermo_var_ptrs
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

real, parameter :: delta_rho = 0.4  !< The density difference between layers [kg m-3]
character(len=60), parameter :: eos_lines(4) = [ character(len=60) :: 'EQN_OF_STATE = "LINEAR"', &
    'RHO_T0_S0 = 1000.0', 'DRHO_DT = -0.2', 'DRHO_DS = 0.8'] !< The parameters of the linear equation of state

contains

!> Collect the tests of the mixed layer depth diagnostics
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("density difference MLD from the surface density", test_mld_surface), &
    new_unittest("density difference MLD from a reference depth", test_mld_reference), &
    new_unittest("density difference MLD of a column that is mixed to the bottom", test_mld_bottom), &
    new_unittest("energy MLD of a linear stratification", test_energy_mld), &
    new_unittest("energy MLD of a bottom mixed layer", test_energy_bottom) ]
end subroutine collect_tests

!> Set up a state with thicknesses of 20 m (or the equivalent) and temperatures that fall by 2 degC per layer.
!! The height of the layers [m] is returned.
subroutine set_up(fx, EOS, h, tv, d)
  type(test_fixture_type), intent(in)  :: fx !< The model setup, with the parameters of the test
  type(EOS_type), target,  intent(out) :: EOS !< The equation of state
  real, allocatable,       intent(out) :: h(:,:,:) !< The layer thicknesses [H ~> m or kg m-2]
  type(thermo_var_ptrs),   intent(out) :: tv !< The thermodynamic state
  real,                    intent(out) :: d !< The height of each layer [m]
  ! Local variables
  integer :: k, isd, ied, jsd, jed, nz

  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed ; nz = fx%GV%ke
  call EOS_init(fx%PF, EOS, fx%US)
  allocate(h(isd:ied,jsd:jed,nz), source=20.0*fx%GV%m_to_H)
  allocate(tv%T(isd:ied,jsd:jed,nz), source=0.0)
  allocate(tv%S(isd:ied,jsd:jed,nz), source=35.0*fx%US%ppt_to_S)
  do k=1,nz ; tv%T(:,:,k) = (20.0 - 2.0*real(k-1)) * fx%US%degC_to_C ; enddo
  tv%eqn_of_state => EOS
  ! This is the height of a layer that the diagnostic uses, when there is no array of specific volumes.
  d = (20.0*fx%GV%m_to_H * fx%GV%H_to_Z) * fx%US%Z_to_m
end subroutine set_up

! ----------------------------------------------------------------------------------------------------------------
!  Density difference
! ----------------------------------------------------------------------------------------------------------------

!> With the reference density that of the top layer, the density difference of layer k is 0.4 (k-1), so for a
!! difference of 0.6 kg m-3 the criterion is crossed halfway between layers 2 and 3, whose centers are at 1.5d and 2.5d,
!! so the mixed layer depth is 2d.
subroutine test_mld_surface(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable :: h(:,:,:), MLD(:,:) ! The layer thicknesses [H ~> m or kg m-2] and the mixed layer depth [Z ~> m]
  real :: d ! The height of each layer [m]
  integer :: is, js

  call test_fixture_init(fx, "mld_surface", eos_lines)
  call set_up(fx, EOS, h, tv, d)
  is = fx%G%isc ; js = fx%G%jsc
  allocate(MLD(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=-1.0)
  call diagnoseMLDbyDensityDifference(-1, h, tv, 0.6*fx%US%kg_m3_to_R, fx%G, fx%GV, fx%US, fx%diag, &
                                      0.0, -1, -1, MLD_out=MLD)
  call check_real(error, MLD(is,js) * fx%US%Z_to_m, 2.0*d, thr=1.0e-10, rel=.true., &
                  more="the mixed layer depth is where the density difference reaches 0.6 [m]")
  call check_real(error, MLD(is+3,js+2) * fx%US%Z_to_m, 2.0*d, thr=1.0e-10, rel=.true., &
                  more="the mixed layer depth is the same in the last column [m]")
  ! A smaller difference of 0.2 is crossed halfway between layers 1 and 2, at the interface between them.
  call diagnoseMLDbyDensityDifference(-1, h, tv, 0.2*fx%US%kg_m3_to_R, fx%G, fx%GV, fx%US, fx%diag, &
                                      0.0, -1, -1, MLD_out=MLD)
  call check_real(error, MLD(is,js) * fx%US%Z_to_m, d, thr=1.0e-10, rel=.true., &
                  more="the mixed layer depth for a difference of 0.2 is the first interface [m]")
  call test_fixture_end(fx)
end subroutine test_mld_surface

!> With a reference depth of d, the reference density is the mean of the top two layers, which is 0.2 kg m-3
!! more than that of the top layer, so the density differences of layers 2 to 5 are 0.2, 0.6, 1.0 and 1.4 kg m-3.  A
!! difference of 0.8 is crossed halfway between layers 3 and 4, whose centers are at 2.5d and 3.5d, so the mixed layer
!! depth is 3d.
subroutine test_mld_reference(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable :: h(:,:,:), MLD(:,:) ! The layer thicknesses [H ~> m or kg m-2] and the mixed layer depth [Z ~> m]
  real :: d ! The height of each layer [m]
  integer :: is, js

  call test_fixture_init(fx, "mld_reference", eos_lines)
  call set_up(fx, EOS, h, tv, d)
  is = fx%G%isc ; js = fx%G%jsc
  allocate(MLD(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=-1.0)
  call diagnoseMLDbyDensityDifference(-1, h, tv, 0.8*fx%US%kg_m3_to_R, fx%G, fx%GV, fx%US, fx%diag, &
                                      d*fx%US%m_to_Z, -1, -1, MLD_out=MLD)
  call check_real(error, MLD(is,js) * fx%US%Z_to_m, 3.0*d, thr=1.0e-10, rel=.true., &
                  more="the mixed layer depth relative to a reference depth [m]")
  call test_fixture_end(fx)
end subroutine test_mld_reference

!> If the density difference is never reached, the mixed layer depth is the depth of the center of the bottom
!! layer, which is 4.5d.
subroutine test_mld_bottom(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable :: h(:,:,:), MLD(:,:) ! The layer thicknesses [H ~> m or kg m-2] and the mixed layer depth [Z ~> m]
  real :: d ! The height of each layer [m]
  integer :: is, js

  call test_fixture_init(fx, "mld_bottom", eos_lines)
  call set_up(fx, EOS, h, tv, d)
  is = fx%G%isc ; js = fx%G%jsc
  allocate(MLD(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=-1.0)
  call diagnoseMLDbyDensityDifference(-1, h, tv, 10.0*fx%US%kg_m3_to_R, fx%G, fx%GV, fx%US, fx%diag, &
                                      0.0, -1, -1, MLD_out=MLD)
  call check_real(error, MLD(is,js) * fx%US%Z_to_m, 4.5*d, thr=1.0e-10, rel=.true., &
                  more="the mixed layer depth when the whole column is mixed [m]")
  ! With a reference depth that is deeper than the column, the surface density is used.
  call diagnoseMLDbyDensityDifference(-1, h, tv, 10.0*fx%US%kg_m3_to_R, fx%G, fx%GV, fx%US, fx%diag, &
                                      10.0*d*fx%US%m_to_Z, -1, -1, MLD_out=MLD)
  call check_real(error, MLD(is,js) * fx%US%Z_to_m, 4.5*d, thr=1.0e-10, rel=.true., &
                  more="the mixed layer depth with a reference depth below the column [m]")
  call test_fixture_end(fx)
end subroutine test_mld_bottom

! ----------------------------------------------------------------------------------------------------------------
!  Mixing energy
! ----------------------------------------------------------------------------------------------------------------

!> The energy to mix a layer of thickness a and density rho_u over a layer of thickness b and density rho_l is
!! g (rho_l - rho_u) a b / 2 (derived by comparing the potential energies before and after mixing), so the energy
!! to mix the top layer (a = d) with a part of the second layer (b = x) is 0.5 g delta d x.  With a fraction x/d of
!! 0.4, 0.9 or 0.1, the mixed layer depths are d + x = 1.4d, 1.9d and 1.1d, to within the tolerance of 0.01 percent
!! of the energy used in the iteration.
subroutine test_energy_mld(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable :: h(:,:,:), MLD(:,:) ! The layer thicknesses [H ~> m or kg m-2] and the mixed layer depth [Z ~> m]
  real :: d, g ! The height of each layer [m] and the gravitational acceleration [m s-2]
  real :: frac(3) ! The fraction of the second layer that is mixed in each case [nondim]
  real :: E(3) ! The mixing energies [R Z3 T-2 ~> J m-2]
  integer :: n, is, js

  call test_fixture_init(fx, "mld_energy", eos_lines)
  call set_up(fx, EOS, h, tv, d)
  is = fx%G%isc ; js = fx%G%jsc
  g = fx%GV%g_Earth * (fx%US%L_to_m**2 * fx%US%s_to_T**2 / fx%US%Z_to_m)
  allocate(MLD(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=-1.0)
  frac(:) = [0.4, 0.9, 0.1]
  do n=1,3
    ! The mixing energy in J m-2, converted to internal units
    E(:) = 0.0
    E(1) = (0.5 * g * delta_rho * d * (frac(n) * d)) * (fx%US%kg_m3_to_R * fx%US%m_to_Z**3 / fx%US%s_to_T**2)
    E(2) = 10.0 * E(1) ; E(3) = 100.0 * E(1)
    call diagnoseMLDbyEnergy([-1, -1, -1], h, tv, fx%G, fx%GV, fx%US, E, [1, 5], fx%diag, MLD_out=MLD)
    call check_real(error, MLD(is,js) * fx%US%Z_to_m, (1.0 + frac(n)) * d, thr=2.0e-4, rel=.true., &
                    more="the energy mixed layer depth [m]")
    call check_real(error, MLD(is+2,js+1) * fx%US%Z_to_m, (1.0 + frac(n)) * d, thr=2.0e-4, rel=.true., &
                    more="the energy mixed layer depth of another column [m]")
  enddo
  ! The legacy iteration gives the same depth
  call diagnoseMLDbyEnergy([-1, -1, -1], h, tv, fx%G, fx%GV, fx%US, E, [1, 5], fx%diag, OM4_iteration=.true., &
                           MLD_out=MLD)
  call check_real(error, MLD(is,js) * fx%US%Z_to_m, 1.1*d, thr=2.0e-4, rel=.true., &
                  more="the legacy iteration gives the same mixed layer depth [m]")
  ! With enough energy to mix the whole column, the mixed layer is the whole column.
  E(1) = 1.0e6 * (fx%US%kg_m3_to_R * fx%US%m_to_Z**3 / fx%US%s_to_T**2)
  call diagnoseMLDbyEnergy([-1, -1, -1], h, tv, fx%G, fx%GV, fx%US, E, [1, 5], fx%diag, MLD_out=MLD)
  call check_real(error, MLD(is,js) * fx%US%Z_to_m, 5.0*d, thr=1.0e-10, rel=.true., &
                  more="the mixed layer is the whole column with plenty of energy [m]")
  call test_fixture_end(fx)
end subroutine test_energy_mld

!> The mixed layer that grows upward from the bottom has the same energy to mix a given thickness as the top layer
!! with the dense water below it, because the energy of mixing two layers is symmetric in them.  So the thicknesses are
!! the same as those from the surface.
subroutine test_energy_bottom(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable :: h(:,:,:), MLD(:,:) ! The layer thicknesses [H ~> m or kg m-2] and the mixed layer depth [Z ~> m]
  real :: d, g ! The height of each layer [m] and the gravitational acceleration [m s-2]
  real :: E(3) ! The mixing energies [R Z3 T-2 ~> J m-2]
  integer :: is, js

  call test_fixture_init(fx, "mld_energy_bottom", eos_lines)
  call set_up(fx, EOS, h, tv, d)
  is = fx%G%isc ; js = fx%G%jsc
  g = fx%GV%g_Earth * (fx%US%L_to_m**2 * fx%US%s_to_T**2 / fx%US%Z_to_m)
  allocate(MLD(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=-1.0)
  E(:) = 0.0
  E(1) = (0.5 * g * delta_rho * d * (0.4 * d)) * (fx%US%kg_m3_to_R * fx%US%m_to_Z**3 / fx%US%s_to_T**2)
  call diagnoseMLDbyEnergy([-1, -1, -1], h, tv, fx%G, fx%GV, fx%US, E, [5, 1], fx%diag, MLD_out=MLD)
  call check_real(error, MLD(is,js) * fx%US%Z_to_m, 1.4*d, thr=2.0e-4, rel=.true., &
                  more="the thickness of the bottom mixed layer [m]")
  call test_fixture_end(fx)
end subroutine test_energy_bottom

end module MOM_diagnose_MLD_tests
