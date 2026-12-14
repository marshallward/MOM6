! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the diagnostics of the mixed-layer restratification parameterization.  The diagnostics are requested by the
!! drivers of these tests, so they are registered and posted by the schemes.  FMS stops if a requested diagnostic is
!! registered twice, so each program initializes the parameterization once, and runs it with time averaging enabled,
!! as the model does.  The transports that are returned must still be the ones that follow from the stream functions,
!! as the diagnostic code reuses the work arrays of the stream functions after posting them.
module MOM_mixed_layer_restrat_diags_tests

use MOM_diag_mediator, only : enable_averaging, disable_averaging
use MOM_mixed_layer_restrat, only : mixedlayer_restrat_CS
use MOM_mixed_layer_restrat_driver_tests, only : mle_state, init_restrat, set_up_state, run_restrat, mks_flux
use MOM_mixed_layer_restrat_driver_tests, only : fk_psi, bodner_psi, zhang_psi, layer_shape, zhang_dxi, set_strain
use MOM_mixed_layer_restrat_driver_tests, only : dt_s, layer_m, coef_fk, ustar_m_s, rel_tol, base_lines
use MOM_mixed_layer_restrat_driver_tests, only : set_non_boussinesq
use MOM_restart, only : MOM_restart_CS, restart_end
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_om4_tests, collect_bml_tests, collect_bodner_tests, collect_bodner_nonbous_tests
public :: collect_zhang_tests

contains

!> Collect the test of the Fox-Kemper diagnostics
subroutine collect_om4_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("Fox-Kemper diagnostics are registered and leave the transports unchanged", test_om4) ]
end subroutine collect_om4_tests

!> Collect the test of the diagnostics of the bulk mixed layer scheme
subroutine collect_bml_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("bulk mixed layer restratification diagnostics", test_bml) ]
end subroutine collect_bml_tests

!> Collect the test of the Bodner diagnostics
subroutine collect_bodner_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("Bodner diagnostics are registered and leave the transports unchanged", test_bodner) ]
end subroutine collect_bodner_tests

!> Collect the test of the Bodner diagnostics without the Boussinesq approximation
subroutine collect_bodner_nonbous_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("non-Boussinesq Bodner diagnostics leave the transports unchanged", test_bodner_nonbous) ]
end subroutine collect_bodner_nonbous_tests

!> Collect the test of the Zhang diagnostics
subroutine collect_zhang_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("Zhang diagnostics are registered and leave the transports unchanged", test_zhang) ]
end subroutine collect_zhang_tests

!> Run the parameterization with time averaging enabled, for diagnostics
subroutine run_averaged(fx, st, CS)
  type(test_fixture_type),     intent(inout) :: fx !< The model setup
  type(mle_state),             intent(inout) :: st !< The state
  type(mixedlayer_restrat_CS), intent(inout) :: CS !< The control structure

  call enable_averaging(dt_s*fx%US%s_to_T, fx%Time, fx%diag)
  call run_restrat(fx, st, CS, dt_s)
  call disable_averaging(fx%diag)
end subroutine run_averaged

!> The diagnostics of the Fox-Kemper scheme are registered, and the transports of a two-layer mixed layer are those of
!! the stream function, whether the density varies in the zonal or the meridional direction.  With a mixed layer of
!! two equal layers, the upper layer has the transport minus the stream function and the lower layer has plus it.
subroutine test_om4(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(mixedlayer_restrat_CS), target :: CS
  type(MOM_restart_CS), pointer :: restart_CS
  type(mle_state), target :: st, stm
  real :: psi ! The expected stream function amplitude [m3 s-1]
  integer :: i, j
  logical :: used

  call test_fixture_init(fx, "mlr_diag_om4", [character(len=60) :: base_lines, &
      'MLE_USE_PBL_MLD = True', 'FOX_KEMPER_ML_RESTRAT_COEF = 0.01'])
  call init_restrat(fx, CS, restart_CS, used)
  call check(error, (CS%id_uhml > 0) .and. (CS%id_vhml > 0), more="uhml and vhml are registered")
  call check(error, (CS%id_urestrat_time > 0) .and. (CS%id_vrestrat_time > 0), more="the timescales are registered")
  call check(error, (CS%id_MLD > 0) .and. (CS%id_BLD > 0) .and. (CS%id_Rml > 0), more="MLD, BLD and Rml registered")
  call check(error, (CS%id_uDml > 0) .and. (CS%id_vDml > 0), more="the stream function amplitudes are registered")
  call check(error, (CS%id_uml > 0) .and. (CS%id_vml > 0), more="the surface velocities are registered")
  call check(error, CS%id_mle_fl > 0, more="the front length is registered")
  call set_up_state(fx, st, 2, 1.0, 40.0)
  call set_up_state(fx, stm, 2, 1.0, 40.0, merid=.true.)
  call run_averaged(fx, st, CS)
  call run_averaged(fx, stm, CS)
  i = fx%G%isc + 1 ; j = fx%G%jsc
  psi = fk_psi(fx, CS, 1, i, j, coef_fk, 40.0, ustar_m_s, st%rho(i,j,1), st%rho(i+1,j,1))
  call check_real(error, mks_flux(fx, st%uhtr(i,j,1)), -psi, more="zonal upper layer transport with diagnostics", &
                  thr=rel_tol, rel=.true.)
  call check_real(error, mks_flux(fx, st%uhtr(i,j,2)), psi, more="zonal lower layer transport with diagnostics", &
                  thr=rel_tol, rel=.true.)
  psi = fk_psi(fx, CS, 2, i, j, coef_fk, 40.0, ustar_m_s, stm%rho(i,j,1), stm%rho(i,j+1,1))
  call check_real(error, mks_flux(fx, stm%vhtr(i,j,1)), -psi, more="meridional upper layer transport (diag)", &
                  thr=rel_tol, rel=.true.)
  call check_real(error, mks_flux(fx, stm%vhtr(i,j,2)), psi, more="meridional lower layer transport with diagnostics",&
                  thr=rel_tol, rel=.true.)
  call restart_end(restart_CS) ; call test_fixture_end(fx)
end subroutine test_om4

!> The diagnostics of the bulk mixed layer scheme are registered, and the transports are minus and plus half of the
!! stream function in the two layers of the bulk mixed layer, and zero below it.
subroutine test_bml(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(mixedlayer_restrat_CS), target :: CS
  type(MOM_restart_CS), pointer :: restart_CS
  type(mle_state), target :: st
  real :: psi ! The expected stream function amplitude [m3 s-1]
  integer :: i, j
  logical :: used

  call test_fixture_init(fx, "mlr_diag_bml", [character(len=60) :: base_lines, &
      'MLE_USE_PBL_MLD = True', 'FOX_KEMPER_ML_RESTRAT_COEF = 0.01'])
  fx%GV%nkml = 2
  call init_restrat(fx, CS, restart_CS, used)
  call check(error, (CS%id_uhml > 0) .and. (CS%id_vhml > 0), more="uhml and vhml are registered")
  call check(error, (CS%id_urestrat_time > 0) .and. (CS%id_vrestrat_time > 0), more="the timescales are registered")
  call check(error, (CS%id_MLD > 0) .and. (CS%id_Rml > 0), more="MLD and Rml are registered")
  call check(error, (CS%id_uDml > 0) .and. (CS%id_vDml > 0), more="the stream function amplitudes are registered")
  call set_up_state(fx, st, 2, 1.0, 40.0)
  call run_averaged(fx, st, CS)
  fx%GV%nkml = 0
  i = fx%G%isc + 1 ; j = fx%G%jsc
  psi = fk_psi(fx, CS, 1, i, j, coef_fk, 40.0, ustar_m_s, st%rho(i,j,1), st%rho(i+1,j,1))
  call check_real(error, mks_flux(fx, st%uhtr(i,j,1)), -0.5 * psi, &
                  more="upper layer transport of the bulk mixed layer with diagnostics", thr=rel_tol, rel=.true.)
  call check_real(error, mks_flux(fx, st%uhtr(i,j,2)), 0.5 * psi, &
                  more="lower layer transport of the bulk mixed layer with diagnostics", thr=rel_tol, rel=.true.)
  call check_real(error, maxval(abs(st%uhtr(i,j,3:5))), 0.0, more="no transport below the bulk mixed layer", thr=0.0)
  call restart_end(restart_CS) ; call test_fixture_end(fx)
end subroutine test_bml

!> The diagnostics of the Bodner scheme are registered, and the transports have the profile of the stream function.
subroutine test_bodner(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(mixedlayer_restrat_CS), target :: CS
  type(MOM_restart_CS), pointer :: restart_CS
  type(mle_state), target :: st
  real :: psi, a(5) ! The stream function amplitude [m3 s-1] and the transport profile [nondim]
  integer :: i, j, k
  logical :: used

  call test_fixture_init(fx, "mlr_diag_bod", [character(len=60) :: base_lines, &
      'MLE_USE_PBL_MLD = True', 'RESTRAT_SCHEME = BODNER23', 'MLE%CR = 0.1'])
  call init_restrat(fx, CS, restart_CS, used)
  call check(error, (CS%id_wpup > 0) .and. (CS%id_ustar > 0) .and. (CS%id_bflux > 0), &
             more="the momentum flux, friction velocity and buoyancy flux are registered")
  call check(error, CS%id_lfbod > 0, more="the Bodner front length is registered")
  call check(error, (CS%id_uhml > 0) .and. (CS%id_vhml > 0) .and. (CS%id_uml > 0) .and. (CS%id_vml > 0), &
             more="the transports and surface velocities are registered")
  call check(error, (CS%id_MLD > 0) .and. (CS%id_BLD > 0) .and. (CS%id_Rml > 0), more="MLD, BLD and Rml registered")
  call set_up_state(fx, st, 2, 0.1, 40.0)
  allocate(st%bflux(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.0)
  call run_averaged(fx, st, CS)
  i = fx%G%isc + 1 ; j = fx%G%jsc
  psi = bodner_psi(fx, CS, 1, i, j, 40.0, 40.0, ustar_m_s, 0.0, 40.0, st%rho(i,j,1), st%rho(i+1,j,1), 1.0)
  call layer_shape(5, layer_m, 40.0, 0.0, a)
  do k=1,5
    call check_real(error, mks_flux(fx, st%uhtr(i,j,k)), a(k) * psi, &
                    more="Bodner transport profile with diagnostics", thr=1.0e-8*abs(psi))
  enddo
  call check(error, abs(psi) > 0.0, more="the Bodner stream function is not zero")
  call restart_end(restart_CS) ; call test_fixture_end(fx)
end subroutine test_bodner

!> The Bodner diagnostics when the model is not Boussinesq and the specific volume is available, where the front length
!! diagnostic is rescaled with the specific volume.
subroutine test_bodner_nonbous(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(mixedlayer_restrat_CS), target :: CS
  type(MOM_restart_CS), pointer :: restart_CS
  type(mle_state), target :: st
  real :: psi, a(5), wp_fac ! The stream function [m3 s-1], the transport profile [nondim] and the factor by which
                            ! the specific volume changes the momentum flux [nondim]
  integer :: i, j, k
  logical :: used

  call test_fixture_init(fx, "mlr_diag_bodnb", [character(len=60) :: base_lines, &
      'MLE_USE_PBL_MLD = True', 'RESTRAT_SCHEME = BODNER23', 'MLE%CR = 0.1'])
  call init_restrat(fx, CS, restart_CS, used)
  call check(error, CS%id_lfbod > 0, more="the Bodner front length is registered")
  call set_up_state(fx, st, 2, 0.1, 40.0)
  allocate(st%bflux(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.0)
  allocate(st%tv%SpV_avg(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), &
           source=(1.0/1030.0) * fx%US%R_to_kg_m3)
  call set_non_boussinesq(fx, .true.)
  call run_averaged(fx, st, CS)
  i = fx%G%isc + 1 ; j = fx%G%jsc
  wp_fac = (fx%GV%RZ_to_H / st%tv%SpV_avg(i,j,1)) / fx%GV%Z_to_H
  psi = bodner_psi(fx, CS, 1, i, j, 40.0, 40.0, ustar_m_s, 0.0, 40.0, st%rho(i,j,1), st%rho(i+1,j,1), 1.0, wp_fac)
  call set_non_boussinesq(fx, .false.)
  call layer_shape(5, layer_m, 40.0, 0.0, a)
  do k=1,5
    call check_real(error, mks_flux(fx, st%uhtr(i,j,k)), a(k) * psi, &
                    more="non-Boussinesq Bodner transport profile with diagnostics", thr=1.0e-8*abs(psi))
  enddo
  call restart_end(restart_CS) ; call test_fixture_end(fx)
end subroutine test_bodner_nonbous

!> The diagnostics of the Zhang scheme are registered, and the transports follow the stream function and the structure
!! function when there is a uniform strain.
subroutine test_zhang(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(mixedlayer_restrat_CS), target :: CS
  type(MOM_restart_CS), pointer :: restart_CS
  type(mle_state), target :: st
  real :: alpha, psi, dxi(5) ! The strain rate [s-1], stream function [m3 s-1], and the structure function changes
  integer :: i, j, k
  logical :: used

  alpha = 1.0e-5
  call test_fixture_init(fx, "mlr_diag_zh", [character(len=60) :: base_lines, &
      'MLE_USE_PBL_MLD = True', 'RESTRAT_SCHEME = ZHANG23', 'ZHANG23%C_Z = 1.0', 'ZHANG23%B_Z = 4.0'])
  call init_restrat(fx, CS, restart_CS, used)
  call check(error, (CS%id_sh_xx > 0) .and. (CS%id_sh_xy > 0) .and. (CS%id_MSR > 0), &
             more="the strain rate diagnostics are registered")
  call check(error, (CS%id_uhml > 0) .and. (CS%id_vhml > 0) .and. (CS%id_uml > 0) .and. (CS%id_vml > 0), &
             more="the transports and surface velocities are registered")
  call check(error, (CS%id_MLD > 0) .and. (CS%id_Rml > 0) .and. (CS%id_uDml > 0) .and. (CS%id_vDml > 0), &
             more="MLD, Rml and the stream function amplitudes are registered")
  call set_up_state(fx, st, 2, 1.0, 40.0)
  call set_strain(fx, st, alpha, 1)
  call run_averaged(fx, st, CS)
  i = fx%G%isc + 1 ; j = fx%G%jsc
  psi = zhang_psi(fx, 1, i, j, alpha, 1.0, 4.0, 1.27e-5, 40.0, st%rho(i,j,1), st%rho(i+1,j,1))
  call zhang_dxi(40.0, dxi)
  call check(error, abs(psi) > 0.0, more="the Zhang stream function is not zero")
  do k=1,5
    call check_real(error, mks_flux(fx, st%uhtr(i,j,k)), dxi(k) * psi, more="Zhang transport with diagnostics", &
                    thr=1.0e-8*abs(psi))
  enddo
  call restart_end(restart_CS) ; call test_fixture_end(fx)
end subroutine test_zhang

end module MOM_mixed_layer_restrat_diags_tests
