! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the diagnostics that are posted by the mixed layer depth routines.
!!
!! The mixed layer depth routines do not register diagnostics, but are given the ids of diagnostics that are registered
!! by their callers, so this test registers a set of diagnostics of its own, and the driver that runs the test requests
!! them.  They are posted when averaging is enabled, which the test does.  FMS stops a program that registers a
!! requested diagnostic twice, so the driver has a single test.  The posted values are not read back, so the test
!! checks that the mixed layer depths do not depend on whether the diagnostics are requested, by repeating the
!! calculation with the ids turned off.
module MOM_diagnose_MLD_diags_tests

use MOM_diag_mediator, only : enable_averaging, disable_averaging, register_diag_field
use MOM_diagnose_MLD, only : diagnoseMLDbyDensityDifference, diagnoseMLDbyEnergy
use MOM_EOS, only : EOS_type, EOS_init
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real
use MOM_variables, only : thermo_var_ptrs
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

character(len=60), parameter :: eos_lines(4) = [ character(len=60) :: 'EQN_OF_STATE = "LINEAR"', &
    'RHO_T0_S0 = 1000.0', 'DRHO_DT = -0.2', 'DRHO_DS = 0.8'] !< The parameters of the linear equation of state

contains

!> Collect the test of the mixed layer depth diagnostics
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("mixed layer depth diagnostics", test_mld_diags) ]
end subroutine collect_tests

!> The temperature falls by 2 degC per layer from 20 degC at the top, and the salinity is 35 ppt, so the density
!! increases by 0.4 kg m-3 per layer.  With a reference depth of zero and a difference of 0.6 kg m-3, the density
!! difference is reached half way between layers 2 and 3, so the depth is twice the layer height.  With a reference
!! depth, the reference density is interpolated.
subroutine test_mld_diags(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable :: h(:,:,:), MLD_on(:,:), MLD_off(:,:), MLD2(:,:) ! The layer thicknesses [H ~> m or kg m-2] and
                         ! the mixed layer depths with and without the diagnostics [Z ~> m]
  real :: d, g ! The height of each layer [m] and the gravitational acceleration [m s-2]
  real :: E(3) ! The mixing energies [R Z3 T-2 ~> J m-2]
  integer :: id_mld, id_n2, id_sq, id_rz, id_rr, id_e(3)
  integer :: k, isd, ied, jsd, jed, is, js

  call test_fixture_init(fx, "mld_diags", eos_lines)
  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed ; is = fx%G%isc ; js = fx%G%jsc
  call EOS_init(fx%PF, EOS, fx%US)
  allocate(h(isd:ied,jsd:jed,5), source=20.0*fx%GV%m_to_H)
  allocate(tv%T(isd:ied,jsd:jed,5), source=0.0)
  allocate(tv%S(isd:ied,jsd:jed,5), source=35.0*fx%US%ppt_to_S)
  do k=1,5 ; tv%T(:,:,k) = (20.0 - 2.0*real(k-1)) * fx%US%degC_to_C ; enddo
  tv%eqn_of_state => EOS
  d = (20.0*fx%GV%m_to_H * fx%GV%H_to_Z) * fx%US%Z_to_m
  g = fx%GV%g_Earth * (fx%US%L_to_m**2 * fx%US%s_to_T**2 / fx%US%Z_to_m)
  allocate(MLD_on(isd:ied,jsd:jed), source=-1.0)
  allocate(MLD_off(isd:ied,jsd:jed), source=-2.0)
  allocate(MLD2(isd:ied,jsd:jed), source=-3.0)

  id_mld = register_diag_field('ocean_model', 'MLD_t', fx%diag%axesT1, fx%Time, 'Test mixed layer depth', 'm', &
                               conversion=fx%US%Z_to_m)
  id_n2 = register_diag_field('ocean_model', 'N2_t', fx%diag%axesT1, fx%Time, 'Test stratification', 's-2', &
                              conversion=fx%US%s_to_T**2)
  id_sq = register_diag_field('ocean_model', 'MLD_sq_t', fx%diag%axesT1, fx%Time, 'Test squared depth', 'm2', &
                              conversion=fx%US%Z_to_m**2)
  id_rz = register_diag_field('ocean_model', 'ref_z_t', fx%diag%axesT1, fx%Time, 'Test reference depth', 'm', &
                              conversion=fx%US%Z_to_m)
  id_rr = register_diag_field('ocean_model', 'ref_rho_t', fx%diag%axesT1, fx%Time, 'Test reference density', &
                              'kg m-3', conversion=fx%US%R_to_kg_m3)
  id_e(1) = register_diag_field('ocean_model', 'MLD_e1_t', fx%diag%axesT1, fx%Time, 'Test energy depth 1', 'm', &
                                conversion=fx%US%Z_to_m)
  id_e(2) = register_diag_field('ocean_model', 'MLD_e2_t', fx%diag%axesT1, fx%Time, 'Test energy depth 2', 'm', &
                                conversion=fx%US%Z_to_m)
  id_e(3) = register_diag_field('ocean_model', 'MLD_e3_t', fx%diag%axesT1, fx%Time, 'Test energy depth 3', 'm', &
                                conversion=fx%US%Z_to_m)
  call check(error, (id_mld > 0) .and. (id_n2 > 0) .and. (id_sq > 0) .and. (id_rz > 0) .and. (id_rr > 0), &
             more="the density difference diagnostics are registered")
  call check(error, all(id_e > 0), more="the energy diagnostics are registered")

  call enable_averaging(1800.0*fx%US%s_to_T, fx%Time, fx%diag)
  ! The surface density is the reference, and the stratification is found over a distance of 1.2 layers below the base.
  call diagnoseMLDbyDensityDifference(id_mld, h, tv, 0.6*fx%US%kg_m3_to_R, fx%G, fx%GV, fx%US, fx%diag, &
                                      0.0, id_rz, id_rr, id_N2subML=id_n2, id_MLDsq=id_sq, &
                                      dz_subML=(1.2*d)*fx%US%m_to_Z, MLD_out=MLD_on)
  call check_real(error, MLD_on(is,js) * fx%US%Z_to_m, 2.0*d, thr=1.0e-10, rel=.true., &
                  more="the mixed layer depth with the diagnostics [m]")
  call diagnoseMLDbyDensityDifference(-1, h, tv, 0.6*fx%US%kg_m3_to_R, fx%G, fx%GV, fx%US, fx%diag, &
                                      0.0, -1, -1, MLD_out=MLD_off)
  call check_real(error, MLD_off(is,js) * fx%US%Z_to_m, MLD_on(is,js) * fx%US%Z_to_m, thr=0.0, &
                  more="the mixed layer depth does not depend on the diagnostics [m]")
  ! A reference depth, with diagnostics of the reference depth and density.
  call diagnoseMLDbyDensityDifference(id_mld, h, tv, 0.8*fx%US%kg_m3_to_R, fx%G, fx%GV, fx%US, fx%diag, &
                                      d*fx%US%m_to_Z, id_rz, id_rr, id_N2subML=id_n2, id_MLDsq=id_sq, &
                                      dz_subML=(1.2*d)*fx%US%m_to_Z, MLD_out=MLD2)
  call check_real(error, MLD2(is,js) * fx%US%Z_to_m, 3.0*d, thr=1.0e-10, rel=.true., &
                  more="the mixed layer depth with a reference depth and diagnostics [m]")
  ! A distance for the stratification that is longer than the water below the mixed layer finds no stratification,
  ! but does not change the mixed layer depth.
  call diagnoseMLDbyDensityDifference(id_mld, h, tv, 0.6*fx%US%kg_m3_to_R, fx%G, fx%GV, fx%US, fx%diag, &
                                      0.0, id_rz, id_rr, id_N2subML=id_n2, dz_subML=(3.0*d)*fx%US%m_to_Z, &
                                      MLD_out=MLD2)
  call check_real(error, MLD2(is,js) * fx%US%Z_to_m, 2.0*d, thr=1.0e-10, rel=.true., &
                  more="the mixed layer depth with a long stratification distance [m]")
  ! A reference depth that is above the center of the top layer uses the surface density
  call diagnoseMLDbyDensityDifference(-1, h, tv, 0.6*fx%US%kg_m3_to_R, fx%G, fx%GV, fx%US, fx%diag, &
                                      (0.25*d)*fx%US%m_to_Z, -1, -1, MLD_out=MLD2)
  call check_real(error, MLD2(is,js) * fx%US%Z_to_m, 2.0*d, thr=1.0e-10, rel=.true., &
                  more="a reference depth that is above the center of the top layer gives the surface density [m]")

  ! The energy diagnostics
  E(:) = 0.0
  E(1) = (0.5 * g * 0.4 * d * (0.4 * d)) * (fx%US%kg_m3_to_R * fx%US%m_to_Z**3 / fx%US%s_to_T**2)
  E(2) = 2.0*E(1) ; E(3) = 4.0*E(1)
  call diagnoseMLDbyEnergy(id_e, h, tv, fx%G, fx%GV, fx%US, E, [1, 5], fx%diag, MLD_out=MLD_on)
  call diagnoseMLDbyEnergy([-1, -1, -1], h, tv, fx%G, fx%GV, fx%US, E, [1, 5], fx%diag, MLD_out=MLD_off)
  call check_real(error, MLD_on(is,js) * fx%US%Z_to_m, 1.4*d, thr=2.0e-4, rel=.true., &
                  more="the energy mixed layer depth with the diagnostics [m]")
  call check_real(error, MLD_off(is,js) * fx%US%Z_to_m, MLD_on(is,js) * fx%US%Z_to_m, thr=0.0, &
                  more="the energy mixed layer depth does not depend on the diagnostics [m]")
  call disable_averaging(fx%diag)

  deallocate(tv%T, tv%S)
  call test_fixture_end(fx)
end subroutine test_mld_diags

end module MOM_diagnose_MLD_diags_tests
