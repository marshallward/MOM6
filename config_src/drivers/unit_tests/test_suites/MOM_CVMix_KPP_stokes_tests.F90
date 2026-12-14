! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the Stokes drift options of the CVMix K-Profile Parameterization wrapper: the Stokes similarity package
!! STOKES_MOST, which finds the boundary layer depth with an entrainment rule and a Stokes similarity parameter, and
!! the mixing of the Stokes drift STOKES_MIXING, which gives the viscosity to the wave module.
!!
!! The tests use columns of five 10 m layers with a uniform temperature gradient and a linear equation of state, and
!! waves with two bands of wavenumber.  The expected values come from the definitions of the quantities that the
!! module returns: the inverse square of the Langmuir number is the surface Stokes drift divided by the friction
!! velocity, up to a limit, and the viscosity that is given to the wave module is the viscosity that is returned.
module MOM_CVMix_KPP_stokes_tests

use MOM_CVMix_KPP, only : KPP_CS, register_KPP_restarts, KPP_init, KPP_compute_BLD, KPP_calculate, KPP_end
use MOM_CVMix_KPP, only : KPP_get_BLD, KPP_get_Lam2
use MOM_EOS, only : EOS_type, EOS_init
use MOM_restart, only : MOM_restart_CS
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real
use MOM_variables, only : thermo_var_ptrs
use MOM_wave_interface, only : wave_parameters_CS
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

integer, parameter :: nz = 5 !< The number of layers in the fixture grid
real, parameter :: dz_m = 10.0 !< The thickness of each layer [m]

contains

!> Collect the tests of the Stokes drift options of KPP
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("Stokes similarity package gives the surface Langmuir number", test_most), &
    new_unittest("Stokes mixing gives the viscosity to the wave module", test_mixing) ]
end subroutine collect_tests

!> Set up the KPP with the given options, a column of temperature that decreases with depth and a uniform salinity, and
!! waves with two bands that have the given Stokes drift (in MKS units)
subroutine setup(fx, name, kpp_lines, CS, EOS, tv, T3, S3, Waves, us_band, vs_band)
  type(test_fixture_type), target, intent(inout) :: fx !< The model setup
  character(len=*),        intent(in)  :: name !< A name for the test
  character(len=*),        intent(in)  :: kpp_lines(:) !< The lines of the KPP parameter block
  type(KPP_CS), pointer                :: CS   !< The KPP control structure
  type(EOS_type), target,  intent(inout) :: EOS !< The equation of state
  type(thermo_var_ptrs),   intent(inout) :: tv !< The thermodynamic state
  real, allocatable, target, intent(inout) :: T3(:,:,:) !< Temperature [C ~> degC]
  real, allocatable, target, intent(inout) :: S3(:,:,:) !< Salinity [S ~> ppt]
  type(wave_parameters_CS), pointer    :: Waves !< The wave information
  real,                    intent(in)  :: us_band(2) !< The zonal Stokes drift of the bands at the surface [m s-1]
  real,                    intent(in)  :: vs_band(2) !< The meridional Stokes drift of the bands at the surface [m s-1]
  ! Local variables
  type(MOM_restart_CS), pointer :: restart_CSp => NULL() ! The restart structure, which is not used
  character(len=80), allocatable :: lines(:) ! The parameters of the test
  logical :: use_kpp, pass ! The results of KPP_init
  integer :: k, isd, ied, jsd, jed

  lines = [ character(len=80) :: 'USE_KPP = True', 'EQN_OF_STATE = "LINEAR"', 'KPP%', kpp_lines, '%KPP' ]
  call test_fixture_init(fx, name, lines)
  nullify(CS)
  call register_KPP_restarts(fx%G, fx%PF, restart_CSp, CS)
  use_kpp = KPP_init(fx%PF, fx%G, fx%GV, fx%US, fx%diag, fx%Time, CS, pass)
  call EOS_init(fx%PF, EOS, fx%US)
  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed
  allocate(T3(isd:ied,jsd:jed,nz), S3(isd:ied,jsd:jed,nz), source=0.0)
  do k=1,nz
    T3(:,:,k) = (20.0 - 0.5 * real(k-1)) * fx%US%degC_to_C
    S3(:,:,k) = 35.0 * fx%US%ppt_to_S
  enddo
  tv%eqn_of_state => EOS ; tv%T => T3 ; tv%S => S3
  allocate(Waves)
  Waves%NumBands = 2
  allocate(Waves%WaveNum_Cen(2)) ; Waves%WaveNum_Cen(:) = [0.05, 0.2] * fx%US%Z_to_m
  allocate(Waves%Ustk_Hb(isd:ied,jsd:jed,2), Waves%Vstk_Hb(isd:ied,jsd:jed,2))
  do k=1,2
    Waves%Ustk_Hb(:,:,k) = us_band(k) * fx%US%m_s_to_L_T ; Waves%Vstk_Hb(:,:,k) = vs_band(k) * fx%US%m_s_to_L_T
  enddo
  allocate(Waves%Us_x(fx%G%IsdB:fx%G%IedB,jsd:jed,nz), Waves%Us_y(isd:ied,fx%G%JsdB:fx%G%JedB,nz), source=0.0)
  allocate(Waves%omega_w2x(isd:ied,jsd:jed), source=0.3)
  allocate(Waves%KvS(isd:ied,jsd:jed,nz+1), source=0.0)
end subroutine setup

!> Release the wave information and the KPP
subroutine finish(fx, CS, Waves)
  type(test_fixture_type), intent(inout) :: fx !< The model setup
  type(KPP_CS), pointer                  :: CS !< The KPP control structure
  type(wave_parameters_CS), pointer      :: Waves !< The wave information

  deallocate(Waves%WaveNum_Cen, Waves%Ustk_Hb, Waves%Vstk_Hb, Waves%Us_x, Waves%Us_y, Waves%omega_w2x, Waves%KvS)
  deallocate(Waves) ; nullify(Waves)
  call KPP_end(CS)
  call test_fixture_end(fx)
end subroutine finish

!> Find the boundary layer depth and the viscosity, with a friction velocity and a surface buoyancy flux
!! in MKS units, from a state at rest
subroutine run(fx, CS, tv, T3, S3, Waves, ustar_mks, B_mks, Kt, Ks, Kv)
  type(test_fixture_type), intent(inout) :: fx !< The model setup
  type(KPP_CS), pointer                  :: CS !< The KPP control structure
  type(thermo_var_ptrs),   intent(in)    :: tv !< The thermodynamic state
  real, allocatable,       intent(in)    :: T3(:,:,:) !< Temperature [C ~> degC]
  real, allocatable,       intent(in)    :: S3(:,:,:) !< Salinity [S ~> ppt]
  type(wave_parameters_CS), pointer      :: Waves !< The wave information
  real,                    intent(in)    :: ustar_mks !< The friction velocity [m s-1]
  real,                    intent(in)    :: B_mks !< The surface buoyancy flux [m2 s-3]
  real, allocatable, intent(out)         :: Kt(:,:,:) !< The diffusivity for heat [H Z T-1 ~> m2 s-1]
  real, allocatable, intent(out)         :: Ks(:,:,:) !< The diffusivity for salt [H Z T-1 ~> m2 s-1]
  real, allocatable, intent(out)         :: Kv(:,:,:) !< The viscosity [H Z T-1 ~> m2 s-1]
  ! Local variables
  real, allocatable :: h3(:,:,:), u3(:,:,:), v3(:,:,:), us(:,:), bf3(:,:,:), nt(:,:,:), ns(:,:,:)
  integer :: isd, ied, jsd, jed

  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed
  allocate(h3(isd:ied,jsd:jed,nz), source=dz_m * fx%GV%m_to_H)
  allocate(u3(fx%G%IsdB:fx%G%IedB,jsd:jed,nz), source=0.0)
  allocate(v3(isd:ied,fx%G%JsdB:fx%G%JedB,nz), source=0.0)
  allocate(us(isd:ied,jsd:jed), source=ustar_mks * (fx%US%m_to_Z * fx%US%T_to_s))
  allocate(bf3(isd:ied,jsd:jed,nz+1), source=B_mks * (fx%US%m_to_L**2 * fx%US%T_to_s**3))
  allocate(Kt(isd:ied,jsd:jed,nz+1), Ks(isd:ied,jsd:jed,nz+1), Kv(isd:ied,jsd:jed,nz+1), source=0.0)
  allocate(nt(isd:ied,jsd:jed,nz+1), ns(isd:ied,jsd:jed,nz+1), source=0.0)
  call KPP_compute_BLD(CS, fx%G, fx%GV, fx%US, h3, T3, S3, u3, v3, tv, us, bf3, Waves)
  call KPP_calculate(CS, fx%G, fx%GV, fx%US, h3, tv, us, bf3, Kt, Ks, Kv, nt, ns, Waves)
end subroutine run

!> Test the Stokes similarity package: the inverse square of the Langmuir number that it returns is the surface Stokes
!! drift divided by the friction velocity, limited to 1 / MIN_LANGMUIR^2, the boundary layer is deeper than the top
!! layer, and without Stokes drift the number is zero
subroutine test_most(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(KPP_CS), pointer :: CS => NULL()
  type(EOS_type), target :: EOS
  type(thermo_var_ptrs) :: tv
  real, allocatable, target :: T3(:,:,:), S3(:,:,:)
  real, allocatable :: Kt(:,:,:), Ks(:,:,:), Kv(:,:,:), Lam2(:,:), BLD(:,:)
  type(wave_parameters_CS), pointer :: Waves => NULL()
  real :: ustar, usurf, vsurf
  integer :: i, j, case

  ustar = 0.01
  do case=1,3
    select case (case)
    case (1) ; usurf = 0.12 ; vsurf = 0.05  ! A weak drift
    case (2) ; usurf = 4.0 ; vsurf = 3.0  ! A drift that gives a Langmuir number below the lower bound
    case default ; usurf = 0.0 ; vsurf = 0.0 ! No drift
    end select
    call setup(fx, "kpp_most", [ character(len=60) :: 'STOKES_MOST = True' ], CS, EOS, tv, &
               T3, S3, Waves, [0.7*usurf, 0.3*usurf], [0.4*vsurf, 0.6*vsurf])
    call check(error, CS%StokesMOST, .true., more="the Stokes similarity package is on")
    allocate(Lam2(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), BLD(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=0.0)
    call run(fx, CS, tv, T3, S3, Waves, ustar, -2.0e-7, Kt, Ks, Kv)
    call KPP_get_Lam2(CS, Lam2, fx%G, fx%US)
    call KPP_get_BLD(CS, BLD, fx%G, fx%US, 1.0)
    i = fx%G%isc ; j = fx%G%jsc
    ! The limit on the inverse square of the Langmuir number is 1 / 0.05^2 = 400 for the default MIN_LANGMUIR.
    call check_real(error, Lam2(i,j), min(sqrt(usurf**2 + vsurf**2) / ustar, 400.0), thr=1.0e-10, rel=.true., &
                    more="the inverse square of the Langmuir number is Us / ustar, up to its limit")
    call check(error, BLD(i,j) >= dz_m, .true., more="the boundary layer is at least the top layer")
    call check(error, BLD(i,j) <= (1.0 + 1.0e-12) * real(nz) * dz_m, .true., &
               more="the boundary layer is above the bottom")
    call check(error, all(Kv(i,j,:) >= 0.0) .and. all(Kt(i,j,:) >= 0.0) .and. all(Ks(i,j,:) >= 0.0), .true., &
               more="the diffusivities and viscosity are not negative")
    call check(error, Kv(i,j,2) > 0.0, .true., more="there is mixing in the boundary layer")
    if (case == 1) call check(error, abs(Lam2(i,j) - sqrt(usurf**2 + vsurf**2) / ustar) < 1.0e-9, .true., &
                              more="a weak drift is not limited")
    if (case == 2) call check_real(error, Lam2(i,j), 400.0, thr=1.0e-10, rel=.true., &
                                   more="a strong drift gives the limit on the inverse square of the Langmuir number")
    if (case == 3) call check_real(error, Lam2(i,j), 0.0, thr=1.0e-12, more="no drift gives zero")
    deallocate(Lam2, BLD, T3, S3)
    call finish(fx, CS, Waves)
  enddo
end subroutine test_most

!> Test that with STOKES_MIXING the viscosity that the module returns is also given to the wave module
subroutine test_mixing(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(KPP_CS), pointer :: CS => NULL()
  type(EOS_type), target :: EOS
  type(thermo_var_ptrs) :: tv
  real, allocatable, target :: T3(:,:,:), S3(:,:,:)
  real, allocatable :: Kt(:,:,:), Ks(:,:,:), Kv(:,:,:)
  type(wave_parameters_CS), pointer :: Waves => NULL()
  integer :: i, j

  call setup(fx, "kpp_stokes_mix", [ character(len=60) :: 'STOKES_MIXING = True' ], CS, EOS, tv, T3, S3, Waves, &
             [0.05, 0.02], [0.0, 0.0])
  call run(fx, CS, tv, T3, S3, Waves, 0.01, -2.0e-7, Kt, Ks, Kv)
  i = fx%G%isc ; j = fx%G%jsc
  call check(error, maxval(Kv(i,j,:)) > 0.0, .true., more="the viscosity is positive")
  call check_real(error, maxval(abs(Waves%KvS(i,j,1:nz+1) - Kv(i,j,1:nz+1))), 0.0, thr=0.0, &
                  more="the wave module is given the viscosity of KPP")
  deallocate(T3, S3)
  call finish(fx, CS, Waves)
end subroutine test_mixing

end module MOM_CVMix_KPP_stokes_tests
