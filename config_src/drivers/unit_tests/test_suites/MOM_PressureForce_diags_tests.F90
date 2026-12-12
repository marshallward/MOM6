! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the diagnostics of the pressure force.
!!
!! The driver that runs this test requests every diagnostic of the finite volume pressure force that does not need
!! tides: the mass weighting at the velocity points, the self-attraction and loading height anomaly, and its zonal
!! and meridional accelerations.  FMS stops a program that registers a requested diagnostic twice, so the driver has
!! a single test.  The posted values are not read back, but the accelerations of the self-attraction and loading are
!! stored for the caller, and they must be the part of the pressure force that the scalar self-attraction and
!! loading adds, which is the whole acceleration less the acceleration with a surface that tilts without it.
module MOM_PressureForce_diags_tests

use MOM_diag_mediator, only : enable_averaging, disable_averaging
use MOM_PressureForce_tests, only : pf_state, init_pf, run_pf, finish_pf, set_eos_state
use MOM_test_fixture, only : test_fixture_type
use MOM_testdrive_utils, only : check, check_real
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

real, parameter :: dt_s = 1800.0     !< The time step used for the test [s]

contains

!> Collect the test of the pressure force diagnostics
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("pressure force diagnostics", test_diags) ]
end subroutine collect_tests

!> The diagnostics are registered, and the stored accelerations of the self-attraction and loading are those that
!! the scalar approximation adds to the pressure force.  With a uniform density rho and a top layer thickness that
!! increases by dh from one cell to the next to the east, the surface height anomaly increases by dh, so the height
!! anomaly of the scalar approximation increases by s*dh, and the standard form of adding it to the Boussinesq
!! equations accelerates a layer by (rho/Rho0)*g*s*dh/dx.  The rest of the pressure force is -(rho/Rho0)*g*dh/dx.
subroutine test_diags(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(pf_state), target :: st ! The state
  real, parameter :: sal_scalar = 0.1 ! The constant of proportionality of the scalar approximation [nondim]
  real, parameter :: rho = 1027.0 ! The density of the uniform state, from 1000 - 0.2*5 + 0.8*35 [kg m-3]
  real :: g_mks, dx, dh ! g [m s-2], the grid spacing [m] and the change in top layer thickness [m]
  real :: err_sal, err_base, scale ! The largest errors in the SAL acceleration and the rest of the pressure
                                   ! force, and their scale [m s-2]
  real :: expect_base ! The expected acceleration without self-attraction and loading [m s-2]
  integer :: i, j, k

  call init_pf(fx, st, "pf_diags", [ character(len=60) :: 'CALCULATE_SAL = True', 'SAL_SCALAR_APPROX = True', &
               'SAL_SCALAR_VALUE = 0.1', 'MASS_WEIGHT_IN_PRESSURE_GRADIENT = True', 'EQN_OF_STATE = "LINEAR"', &
               'RHO_T0_S0 = 1000.0', 'DRHO_DT = -0.2', 'DRHO_DS = 0.8' ], use_sal=.true.)
  call set_eos_state(fx, st, 0.0, 0.0)
  call check(error, associated(st%AD%sal_u), more="the zonal SAL acceleration is stored")
  call check(error, associated(st%AD%sal_v), more="the meridional SAL acceleration is stored")
  do i=fx%G%isd,fx%G%ied
    st%h(i,:,1) = st%h(i,:,1) * (1.0 + 0.01*real(i - fx%G%isc))
  enddo
  call enable_averaging(dt_s*fx%US%s_to_T, fx%Time, fx%diag)
  call run_pf(fx, st)
  call disable_averaging(fx%diag)

  g_mks = fx%GV%g_Earth * (fx%US%L_to_m**2 * fx%US%m_to_Z * fx%US%s_to_T**2)
  dx = fx%G%dxCu(fx%G%IscB,fx%G%jsc) * fx%US%L_to_m
  dh = 0.01 * 100.0
  expect_base = -(rho / (fx%GV%Rho0*fx%US%R_to_kg_m3)) * g_mks * dh / dx
  scale = abs(expect_base)
  err_sal = 0.0 ; err_base = 0.0
  if (associated(st%AD%sal_u)) then
    do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%IscB,fx%G%IecB
      err_sal = max(err_sal, abs(st%AD%sal_u(i,j,k)*fx%US%L_T2_to_m_s2 + sal_scalar*expect_base))
      err_base = max(err_base, abs((st%PFu(i,j,k) - st%AD%sal_u(i,j,k))*fx%US%L_T2_to_m_s2 - expect_base))
    enddo ; enddo ; enddo
  endif
  call check_real(error, err_sal / scale, 0.0, thr=1.0e-8, more="the stored SAL acceleration is s*g*d(eta)/dx")
  call check_real(error, err_base / scale, 0.0, thr=1.0e-8, &
                  more="the pressure force less the SAL acceleration is the tilted surface acceleration")
  call finish_pf(fx, st)
end subroutine test_diags

end module MOM_PressureForce_diags_tests
