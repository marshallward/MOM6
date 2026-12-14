! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the tidal, self-attraction and loading, mass weighting and Stanley diagnostics of the finite volume
!! pressure force.
!!
!! A driver that runs this test requests all of the diagnostics of the pressure force that need tides, and chooses
!! the variant of the test with set_variant: 1 for the Boussinesq equations with the Stanley parameterization, a linear
!! equation of state and vertical reconstruction; 2 for the Boussinesq equations with the gradients of the tides and
!! self-attraction and loading added directly to the force; 3 for the non-Boussinesq equations; 4 for the
!! semi-Boussinesq equations with answers before 20230701, which have the legacy form of tidal forcing; and 5 for
!! the Boussinesq equations with these answers; 6 for the non-Boussinesq equations with an equation of state and no
!! vertical reconstruction; and 7 as 1 but without an atmospheric pressure.  FMS
!! stops a program that registers a requested diagnostic twice, so each driver has one test, which sets up the pressure
!! force once.  The posted fields are not read back, but the accelerations of the self-attraction and loading and of
!! the tides are stored for the caller.  With a top layer that
!! thickens to the east and equal layers, the self-attraction and loading acceleration of the scalar approximation is
!! s*g*d(SSH)/dx (times rho_k/Rho0 for the Boussinesq form that shifts the interfaces), where the height of the
!! sea surface changes by dm in the Boussinesq equations and by dm/rho_1
!! with a non-Boussinesq top layer of density rho_1 and mass change dm.  The acceleration of the tide is
!! g*d(e)/dx for the gradient form, which is that of the non-Boussinesq equations, and (rho_k/Rho0) times this for
!! the form that shifts the interfaces, where e is the equilibrium tide from the tidal forcing.
module MOM_PressureForce_ext_diags_tests

use MOM_ALE, only : ALE_init
use MOM_diag_mediator, only : enable_averaging, disable_averaging
use MOM_PressureForce_tests, only : pf_state, init_pf, run_pf, finish_pf, set_eos_state, layer_mks, g_mks, dx_mks
use MOM_PressureForce_tests, only : rho_eos, S_ref_ppt, eos_lines, h_to_mks
use MOM_test_fixture, only : test_fixture_type
use MOM_testdrive_utils, only : check, check_real
use MOM_tidal_forcing, only : calc_tidal_forcing
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, set_variant

real, parameter :: dt_s = 1800.0     !< The time step used for the test [s]
real, parameter :: sal_scalar = 0.1  !< The constant of proportionality of the scalar SAL approximation [nondim]
real, parameter :: dh_frac = 0.01    !< The fractional change in the top layer thickness from cell to cell [nondim]
integer :: variant = 1 !< The variant of the test, set by the driver [nondim]

contains

!> Set the variant of the test
subroutine set_variant(n)
  integer, intent(in) :: n !< The variant of the test, from 1 to 7

  variant = n
end subroutine set_variant

!> Collect the test of the pressure force diagnostics
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("tide and SAL diagnostics of the pressure force", test_diags) ]
end subroutine collect_tests

!> Set up the pressure force with tides and self-attraction and loading, run it with averaging, and check the stored
!! accelerations of the tides and self-attraction and loading.
subroutine test_diags(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(pf_state), target :: st ! The state
  character(len=60), allocatable :: lines(:) ! The parameter text
  real, allocatable :: e_eq(:,:), e_sal(:,:) ! The tidal forcing [Z ~> m]
  real :: rho(5) ! The densities of the layers [kg m-3]
  real :: dm, dsal, dtide, err_sal, err_tide, scale_sal, scale_tide ! The change in the top
                    ! layer thickness [m or kg m-2],
                    ! the expected SAL and tide heights [m] and the errors and scales of the accelerations [m s-2]
  integer :: i, j, k, s
  logical :: bous, eos, stanley

  eos = ((variant == 1) .or. (variant == 6) .or. (variant == 7))
  stanley = ((variant == 1) .or. (variant == 7))
  lines = [ character(len=60) :: 'TIDES = True', 'TIDE_M2 = True', 'TIDE_K1 = True', 'CALCULATE_SAL = True', &
            'SAL_SCALAR_APPROX = True', 'SAL_SCALAR_VALUE = 0.1', 'MASS_WEIGHT_IN_PRESSURE_GRADIENT = True', &
            merge('TIDES_ANSWER_DATE = 20230630', 'TIDES_ANSWER_DATE = 20251231', (variant >= 4)), &
            merge('BOUSSINESQ_SAL_TIDES = True ', 'BOUSSINESQ_SAL_TIDES = False', variant == 2) ]
  if (stanley) lines = [ lines, eos_lines, [ character(len=60) :: 'RECONSTRUCT_FOR_PRESSURE = True', &
            'PRESSURE_RECONSTRUCTION_SCHEME = 1', 'REGRIDDING_COORDINATE_MODE = "ZSTAR"', &
            'ALE_COORDINATE_CONFIG = "UNIFORM"', 'STOCH_EOS = True', 'USE_STANLEY_PGF = True'] ]
  ! The variant with an equation of state and no reconstruction of the layers, which is also non-Boussinesq, has
  ! no Stanley parameterization, which is not available without the Boussinesq approximation.
  if (variant == 6) lines = [ lines, eos_lines, [ character(len=60) :: 'RECONSTRUCT_FOR_PRESSURE = False', &
            'REGRIDDING_COORDINATE_MODE = "ZSTAR"', 'ALE_COORDINATE_CONFIG = "UNIFORM"'] ]
  call init_pf(fx, st, "pf_ext_diags", lines, use_sal=.true., use_tides=.true.)
  bous = fx%GV%Boussinesq
  if (eos) then
    call ALE_init(fx%PF, fx%G, fx%GV, fx%US, fx%G%max_depth, st%ALE_CSp)
    call set_eos_state(fx, st, 0.0, 0.4)
    if (stanley) allocate(st%tv%varT(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,fx%GV%ke), source=0.2*fx%US%degC_to_C**2)
    do k=1,5 ; rho(k) = rho_eos(S_ref_ppt + 0.4*real(k-1)) ; enddo
  else
    do k=1,5 ; rho(k) = fx%GV%Rlay(k) * fx%US%R_to_kg_m3 ; enddo
  endif
  if (variant == 1) then
    ! A uniform atmospheric pressure, which does not change the force, is used for the Stanley diagnostics.
    allocate(st%p_atm(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=1.0e4*fx%US%Pa_to_RL2_T2)
  endif
  call check(error, associated(st%AD%sal_u) .and. associated(st%AD%sal_v), more="the SAL accelerations are stored")
  call check(error, associated(st%AD%tides_u) .and. associated(st%AD%tides_v), &
             more="the tidal accelerations are stored")
  do i=fx%G%isd,fx%G%ied
    st%h(i,:,1) = st%h(i,:,1) * (1.0 + dh_frac*real(i - fx%G%isc))
  enddo

  allocate(e_eq(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), e_sal(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed))
  call calc_tidal_forcing(fx%Time, e_eq, e_sal, fx%G, fx%US, st%tides)
  call enable_averaging(dt_s*fx%US%s_to_T, fx%Time, fx%diag)
  call run_pf(fx, st)
  call disable_averaging(fx%diag)

  dm = dh_frac * layer_mks(fx)
  if (bous) then ; dsal = sal_scalar * dm ; else ; dsal = sal_scalar * dm / rho(1) ; endif
  err_sal = 0.0 ; err_tide = 0.0 ; scale_sal = g_mks(fx) * abs(dsal) / dx_mks(fx) ; scale_tide = 0.0
  do k=1,5 ; do s=0,4
    i = fx%G%isc + s ; j = fx%G%jsc
    dtide = (e_eq(i+1,j) - e_eq(i,j)) * fx%US%Z_to_m
    if (bous .and. (variant /= 2)) then
      err_sal = max(err_sal, abs(st%AD%sal_u(i,j,k)*fx%US%L_T2_to_m_s2 - (rho(k) / &
                                 (fx%GV%Rho0*fx%US%R_to_kg_m3)) * g_mks(fx)*dsal/dx_mks(fx)))
      err_tide = max(err_tide, abs(st%AD%tides_u(i,j,k)*fx%US%L_T2_to_m_s2 - (rho(k) / &
                                  (fx%GV%Rho0*fx%US%R_to_kg_m3)) * g_mks(fx)*dtide/dx_mks(fx)))
    else
      err_sal = max(err_sal, abs(st%AD%sal_u(i,j,k)*fx%US%L_T2_to_m_s2 - g_mks(fx)*dsal/dx_mks(fx)))
      err_tide = max(err_tide, abs(st%AD%tides_u(i,j,k)*fx%US%L_T2_to_m_s2 - g_mks(fx)*dtide/dx_mks(fx)))
    endif
    scale_tide = max(scale_tide, g_mks(fx) * abs(dtide) / dx_mks(fx))
  enddo ; enddo
  call check(error, scale_tide > 1.0e-10, more="the tide has a gradient")
  call check_real(error, err_sal / scale_sal, 0.0, thr=1.0e-8, more="the stored SAL acceleration is s*g*d(SSH)/dx")
  call check_real(error, err_tide / scale_tide, 0.0, thr=1.0e-6, more="the stored tidal acceleration follows the tide")
  deallocate(e_eq, e_sal)
  if (stanley) then
    deallocate(st%tv%varT) ; st%tv%varT => NULL()
  endif
  call finish_pf(fx, st)
end subroutine test_diags

end module MOM_PressureForce_ext_diags_tests
