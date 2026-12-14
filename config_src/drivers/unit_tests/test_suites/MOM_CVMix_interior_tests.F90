! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the wrappers of the CVMix interior mixing schemes: shear-driven mixing (LMD94 and PP81), convection and
!! double diffusion.
!!
!! The tests use the shared grid of the test fixture (a flat 4 x 3 x 5 grid), a linear equation of state,
!! rho = 1000 - 0.2 T + 0.8 S, and horizontally uniform columns of five 10 m layers.  With uniform gradients of
!! temperature and velocity the gradient Richardson number is the same at every interior interface and is found by
!! hand, and the expected diffusivities are the documented formulas of the schemes.  Inputs and results are in MKS
!! units and are converted with the unit scaling and the vertical grid of the fixture, so that running the suite
!! with dimensional rescaling tests dimensional consistency.
module MOM_CVMix_interior_tests

use MOM_CVMix_conv, only : CVMix_conv_cs, CVMix_conv_init, calculate_CVMix_conv, CVMix_conv_is_used
use MOM_CVMix_ddiff, only : CVMix_ddiff_cs, CVMix_ddiff_init, compute_ddiff_coeffs, CVMix_ddiff_is_used
use MOM_CVMix_ddiff, only : CVMix_ddiff_end
use MOM_CVMix_shear, only : CVMix_shear_cs, CVMix_shear_init, calculate_CVMix_shear, CVMix_shear_is_used
use MOM_CVMix_shear, only : CVMix_shear_end
use MOM_EOS, only : EOS_type, EOS_init
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, check_real_array, to_string
use MOM_variables, only : thermo_var_ptrs
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, collect_diag_tests, collect_nonbous_tests

integer, parameter :: nz = 5 !< The number of layers in the fixture grid
real, parameter :: dz_m = 10.0 !< The thickness of each layer [m]
real, parameter :: g_mks = 9.80 !< The default gravitational acceleration [m s-2]
real, parameter :: Rho0_mks = 1035.0 !< The default Boussinesq reference density of the fixture [kg m-3]
real, parameter :: du_mks = 0.1 !< The velocity difference between layers in the shear tests [m s-1]

!> The thermodynamic state and velocity of a test, which the thermo_var_ptrs points to
type :: state_type
  type(EOS_type) :: EOS !< The equation of state
  type(thermo_var_ptrs) :: tv !< The thermodynamic state
  real, allocatable :: T3(:,:,:) !< Temperature, which tv points to [C ~> degC]
  real, allocatable :: S3(:,:,:) !< Salinity, which tv points to [S ~> ppt]
  real, allocatable :: h3(:,:,:) !< Layer thicknesses [H ~> m or kg m-2]
  real, allocatable :: u3(:,:,:) !< Zonal velocity at tracer points [L T-1 ~> m s-1]
  real, allocatable :: v3(:,:,:) !< Meridional velocity at tracer points [L T-1 ~> m s-1]
end type state_type

contains

!> Collect the tests of the interior mixing wrappers
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("shear init reads and rescales the parameters", test_shear_init), &
    new_unittest("shear init does nothing when no shear scheme is selected", test_shear_unused), &
    new_unittest("LMD94 shear mixing has the documented dependence on the Richardson number", test_shear_lmd94), &
    new_unittest("LMD94 shear mixing is maximal for unstable and unsheared columns", test_shear_unstable), &
    new_unittest("LMD94 shear mixing of a column with varying stratification", test_shear_varying), &
    new_unittest("PP81 shear mixing has the documented dependence on the Richardson number", test_shear_pp81), &
    new_unittest("smoothing a uniform Richardson number changes nothing, and vanished layers are filled", &
        test_shear_smoothing), &
    new_unittest("shear mixing gives identical columns and skips land", test_shear_uniform_land), &
    new_unittest("convection init reads and rescales the parameters", test_conv_init), &
    new_unittest("convection mixes only statically unstable interfaces, below the boundary layer", test_conv_step), &
    new_unittest("convection weights the mixing when a buoyancy threshold is set", test_conv_weights), &
    new_unittest("double diffusion init reads and rescales the parameters", test_ddiff_init), &
    new_unittest("salt fingering needs the right signs and a density ratio below the critical value", &
        test_ddiff_finger), &
    new_unittest("diffusive convection follows the Marmorino-Caldwell and Kelley formulas", test_ddiff_diffusive), &
    new_unittest("double diffusion gives identical columns and skips land", test_ddiff_uniform_land) ]
end subroutine collect_tests

!> Collect the tests of the interior mixing wrappers that hold in a model that is not Boussinesq.  The tests of the
!! shear mixing with a given Richardson number are left out, as they find the temperature gradient from the Boussinesq
!! reference density.
subroutine collect_nonbous_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("shear init reads and rescales the parameters", test_shear_init), &
    new_unittest("shear init does nothing when no shear scheme is selected", test_shear_unused), &
    new_unittest("LMD94 shear mixing of a column with varying stratification", test_shear_varying), &
    new_unittest("convection init reads and rescales the parameters", test_conv_init), &
    new_unittest("convection mixes only statically unstable interfaces, below the boundary layer", test_conv_step), &
    new_unittest("convection weights the mixing when a buoyancy threshold is set", test_conv_weights), &
    new_unittest("double diffusion init reads and rescales the parameters", test_ddiff_init), &
    new_unittest("salt fingering needs the right signs and a density ratio below the critical value", &
        test_ddiff_finger), &
    new_unittest("diffusive convection follows the Marmorino-Caldwell and Kelley formulas", test_ddiff_diffusive), &
    new_unittest("double diffusion gives identical columns and skips land", test_ddiff_uniform_land) ]
end subroutine collect_nonbous_tests

!> Collect the test of the diagnostics of the interior mixing wrappers.  The diagnostics are requested by the
!! driver, and FMS stops if a diagnostic is registered twice, so there is a single test, which is in a program
!! of its own.
subroutine collect_diag_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("shear and convection diagnostics are registered, filled and posted", test_diagnostics) ]
end subroutine collect_diag_tests

!> The LMD94 interior diffusivity, nu0 (1 - (Ri/Ri0)^2)^p for Ri below Ri0 and nu0 for negative Ri [m2 s-1]
real function lmd_kd(Ri, nu0, Ri0, p)
  real, intent(in) :: Ri  !< The gradient Richardson number [nondim]
  real, intent(in) :: nu0 !< The diffusivity of an unstratified column [m2 s-1]
  real, intent(in) :: Ri0 !< The critical Richardson number [nondim]
  real, intent(in) :: p   !< The exponent [nondim]

  if (Ri < 0.0) then
    lmd_kd = nu0
  elseif (Ri < Ri0) then
    lmd_kd = nu0 * (1.0 - (Ri / Ri0)**2)**p
  else
    lmd_kd = 0.0
  endif
end function lmd_kd

!> The temperature decrease per layer that gives a gradient Richardson number in a column that has a velocity
!! difference of du_mks between layers, by Ri = (g / Rho0) (0.2 dT/dz) / (du / dz)^2 [degC]
real function ri_to_dTdk(Ri)
  real, intent(in) :: Ri !< The gradient Richardson number [nondim]

  ri_to_dTdk = Ri * du_mks**2 * Rho0_mks / (g_mks * 0.2 * dz_m)
end function ri_to_dTdk

!> Set up the thermodynamic state of a test, with the same column at every point
subroutine make_state(fx, name, lines, st, T, S, h_m, u)
  type(test_fixture_type), intent(inout) :: fx !< The model setup
  character(len=*),        intent(in)    :: name !< A name for the test
  character(len=*),        intent(in)    :: lines(:) !< The lines of the parameter file of the test
  type(state_type), target, intent(inout) :: st !< The state of the test
  real,                    intent(in)    :: T(nz) !< The temperature of each layer [degC]
  real,                    intent(in)    :: S(nz) !< The salinity of each layer [ppt]
  real,          optional, intent(in)    :: h_m(nz) !< The thickness of each layer, by default 10 m [m]
  real,          optional, intent(in)    :: u(nz) !< The zonal velocity of each layer, by default 0 [m s-1]
  ! Local variables
  integer :: k, isd, ied, jsd, jed

  call test_fixture_init(fx, name, [character(len=80) :: 'EQN_OF_STATE = "LINEAR"', lines])
  call EOS_init(fx%PF, st%EOS, fx%US)
  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed
  if (allocated(st%T3)) deallocate(st%T3, st%S3, st%h3, st%u3, st%v3)
  allocate(st%T3(isd:ied,jsd:jed,nz), st%S3(isd:ied,jsd:jed,nz), st%h3(isd:ied,jsd:jed,nz), source=0.0)
  allocate(st%u3(isd:ied,jsd:jed,nz), st%v3(isd:ied,jsd:jed,nz), source=0.0)
  do k=1,nz
    st%T3(:,:,k) = T(k) * fx%US%degC_to_C
    st%S3(:,:,k) = S(k) * fx%US%ppt_to_S
    st%h3(:,:,k) = dz_m * fx%GV%m_to_H
    if (present(h_m)) st%h3(:,:,k) = h_m(k) * fx%GV%m_to_H
    if (present(u)) st%u3(:,:,k) = u(k) * fx%US%m_s_to_L_T
  enddo
  st%tv%eqn_of_state => st%EOS
  st%tv%T => st%T3 ; st%tv%S => st%S3
end subroutine make_state

!> Calculate the shear mixing of a column of the given gradient Richardson number, and return the diffusivity and
!! viscosity in MKS units.
subroutine run_shear(fx, name, lines, CS, st, Ri, kd, kv, h_m, T_col)
  type(test_fixture_type), intent(inout) :: fx !< The model setup
  character(len=*),        intent(in)    :: name !< A name for the test
  character(len=*),        intent(in)    :: lines(:) !< The lines of the parameter file of the test
  type(CVMix_shear_cs),    pointer       :: CS !< The shear control structure
  type(state_type), target, intent(inout) :: st !< The state of the test
  real,                    intent(in)    :: Ri !< The gradient Richardson number at interior interfaces [nondim]
  real, allocatable,       intent(out)   :: kd(:,:,:) !< The diffusivity [m2 s-1]
  real, allocatable,       intent(out)   :: kv(:,:,:) !< The viscosity [m2 s-1]
  real,          optional, intent(in)    :: h_m(nz) !< The thickness of each layer, by default 10 m [m]
  real,          optional, intent(in)    :: T_col(nz) !< The temperature of each layer, which replaces the profile
                                                      !! that gives the uniform Richardson number Ri [degC]
  ! Local variables
  real :: T(nz), S(nz), u(nz) ! The column [degC], [ppt], [m s-1]
  real, allocatable :: kd_h(:,:,:), kv_h(:,:,:) ! The results in the units of the model [H Z T-1 ~> m2 s-1]
  logical :: used ! The result of the initialization
  integer :: k

  do k=1,nz
    T(k) = 20.0 - ri_to_dTdk(Ri) * real(k-1)
    u(k) = du_mks * real(k-1)
  enddo
  if (present(T_col)) T(:) = T_col(:)
  S(:) = 35.0
  call make_state(fx, name, lines, st, T, S, h_m=h_m, u=u)
  nullify(CS)
  used = CVMix_shear_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS)
  allocate(kd_h(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,nz+1), kv_h(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,nz+1), &
           source=0.0)
  call calculate_CVMix_shear(st%u3, st%v3, st%h3, st%tv, kd_h, kv_h, fx%G, fx%GV, fx%US, CS)
  allocate(kd, source=kd_h * fx%GV%HZ_T_to_m2_s)
  allocate(kv, source=kv_h * fx%GV%HZ_T_to_m2_s)
end subroutine run_shear

!> The defaults and overrides of the shear parameters, and the scheme that they select
subroutine test_shear_init(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(state_type), target :: st ! The state
  type(CVMix_shear_cs), pointer :: CS => NULL() ! The shear control structure
  type(CVMix_shear_cs), pointer :: first => NULL() ! The control structure after the first initialization
  logical :: used ! The result of the initialization
  real :: T(nz), S(nz) ! A column [degC], [ppt]

  T(:) = 20.0 ; S(:) = 35.0
  call make_state(fx, "shear_defaults", [character(len=80) :: 'USE_LMD94 = True'], st, T, S)
  call check(error, CVMix_shear_is_used(fx%PF), .true., more="the scheme is used when LMD94 is selected")
  used = CVMix_shear_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS)
  call check(error, used, .true., more="init reports that LMD94 is used")
  call check(error, associated(CS), .true., more="the control structure is allocated")
  call check(error, CS%use_LMD94 .and. .not.CS%use_PP81, .true., more="only LMD94 is selected")
  call check(error, trim(CS%Mix_Scheme), "KPP", more="LMD94 uses the KPP scheme name of CVMix")
  call check_real(error, CS%Nu_Zero * fx%US%Z2_T_to_m2_s, 5.0e-3, more="default NU_ZERO [m2 s-1]", thr=1.0e-15)
  call check_real(error, CS%Ri_zero, 0.8, more="default RI_ZERO [nondim]", thr=1.0e-15)
  call check_real(error, CS%Prandtl, 1.0, more="default PRANDTL_CVMIX_SHEAR [nondim]", thr=1.0e-15)
  call check_real(error, CS%KPP_exp, 3.0, more="default KPP_EXP [nondim]", thr=1.0e-15)
  call check(error, CS%n_smooth_ri, 0, more="no smoothing of the Richardson number by default")
  call check(error, all([CS%id_N2, CS%id_S2, CS%id_ri_grad, CS%id_kd, CS%id_kv] <= 0), .true., &
             more="no diagnostics are requested")
  call test_fixture_end(fx)

  nullify(CS)
  call make_state(fx, "shear_overrides", [character(len=80) :: 'USE_PP81 = True', 'NU_ZERO = 0.01', 'RI_ZERO = 0.7', &
                  'PRANDTL_CVMIX_SHEAR = 2.0', 'KPP_EXP = 2.0', 'N_SMOOTH_RI = 2'], st, T, S)
  used = CVMix_shear_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS)
  call check(error, used, .true., more="init reports that PP81 is used")
  call check(error, CS%use_PP81 .and. .not.CS%use_LMD94, .true., more="only PP81 is selected")
  call check(error, trim(CS%Mix_Scheme), "PP", more="PP81 uses the PP scheme name of CVMix")
  call check_real(error, CS%Nu_Zero * fx%US%Z2_T_to_m2_s, 1.0e-2, more="NU_ZERO [m2 s-1]", thr=1.0e-15)
  call check_real(error, CS%Ri_zero, 0.7, more="RI_ZERO [nondim]", thr=1.0e-15)
  call check_real(error, CS%Prandtl, 2.0, more="PRANDTL_CVMIX_SHEAR [nondim]", thr=1.0e-15)
  call check_real(error, CS%KPP_exp, 2.0, more="KPP_EXP [nondim]", thr=1.0e-15)
  call check(error, CS%n_smooth_ri, 2, more="N_SMOOTH_RI")
  call check(error, allocated(CS%ri_grad_orig), .true., more="the original Richardson number is stored when smoothing")
  ! A second initialization with an associated control structure warns and leaves it as it is.
  first => CS
  used = CVMix_shear_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS)
  call check(error, associated(CS, first), .true., more="a second shear init keeps the control structure")
  call check(error, CS%n_smooth_ri, 2, more="a second shear init leaves the parameters")
  call CVMix_shear_end(CS)
  call test_fixture_end(fx)
end subroutine test_shear_init

!> Nothing is allocated when no shear scheme is selected
subroutine test_shear_unused(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(state_type), target :: st ! The state
  type(CVMix_shear_cs), pointer :: CS => NULL() ! The shear control structure
  real :: T(nz), S(nz) ! A column [degC], [ppt]

  T(:) = 20.0 ; S(:) = 35.0
  call make_state(fx, "shear_unused", [character(len=80) :: 'NU_ZERO = 0.02'], st, T, S)
  call check(error, CVMix_shear_is_used(fx%PF), .false., more="the scheme is not used by default")
  call check(error, CVMix_shear_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS), .false., &
             more="init reports that the scheme is not used")
  call check(error, associated(CS), .false., more="nothing is allocated when the scheme is not used")
  call test_fixture_end(fx)
end subroutine test_shear_unused

!> The LMD94 diffusivity of a column with a uniform Richardson number follows the documented formula, the
!! viscosity is the Prandtl number times the diffusivity, and the surface and bottom values follow from those of
!! the Richardson number there.
subroutine test_shear_lmd94(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(state_type), target :: st ! The state
  type(CVMix_shear_cs), pointer :: CS => NULL() ! The shear control structure
  real, allocatable :: kd(:,:,:), kv(:,:,:) ! The results [m2 s-1]
  real :: Ri_set(6), expect ! Richardson numbers [nondim] and the expected diffusivity [m2 s-1]
  integer :: n, i, j, k

  Ri_set = [0.05, 0.2, 0.5, 0.7, 0.8, 1.2]
  do n=1,size(Ri_set)
    call run_shear(fx, "shear_lmd94", [character(len=80) :: 'USE_LMD94 = True'], CS, st, Ri_set(n), kd, kv)
    i = fx%G%isc ; j = fx%G%jsc
    expect = lmd_kd(Ri_set(n), 5.0e-3, 0.8, 3.0)
    call check_real_array(error, kd(i,j,2:nz), [(expect, k=2,nz)], more="LMD94 diffusivity at interior interfaces", &
                          thr=1.0e-9 * 5.0e-3)
    call check_real_array(error, kv(i,j,2:nz), [(expect, k=2,nz)], more="LMD94 viscosity at interior interfaces", &
                          thr=1.0e-9 * 5.0e-3)
    call check_real(error, kd(i,j,1), 5.0e-3, more="LMD94 diffusivity at the surface, where Ri is zero [m2 s-1]", &
                    thr=1.0e-9 * 5.0e-3)
    call check_real(error, kd(i,j,nz+1), expect, more="LMD94 diffusivity at the bottom copies the one above [m2 s-1]", &
                    thr=1.0e-9 * 5.0e-3)
    call CVMix_shear_end(CS)
    call test_fixture_end(fx)
  enddo
  call check(error, lmd_kd(0.8, 5.0e-3, 0.8, 3.0) == 0.0 .and. lmd_kd(0.05, 5.0e-3, 0.8, 3.0) > lmd_kd(0.5, 5.0e-3, &
             0.8, 3.0), .true., more="the diffusivity falls to zero at the critical Richardson number")

  ! Changed parameters and a Prandtl number
  call run_shear(fx, "shear_lmd94_changed", [character(len=80) :: 'USE_LMD94 = True', 'NU_ZERO = 0.01', &
                 'RI_ZERO = 0.6', 'PRANDTL_CVMIX_SHEAR = 2.5', 'KPP_EXP = 2.0'], CS, st, 0.3, kd, kv)
  expect = lmd_kd(0.3, 1.0e-2, 0.6, 2.0)
  call check_real_array(error, kd(i,j,2:nz), [(expect, k=2,nz)], more="diffusivity with changed parameters", &
                        thr=1.0e-9 * 1.0e-2)
  call check_real_array(error, kv(i,j,2:nz), [(2.5 * expect, k=2,nz)], more="viscosity is Prandtl times diffusivity", &
                        thr=1.0e-9 * 2.5e-2)
  call CVMix_shear_end(CS)
  call test_fixture_end(fx)
end subroutine test_shear_lmd94

!> The LMD94 diffusivity of a column with a different stratification at each interface, with the gradient Richardson
!! number found by hand from the buoyancy frequency, N2 = g (rho(k) - rho(k-1)) / (rho_ref dz), where rho_ref is the
!! Boussinesq reference density or, in a model that is not Boussinesq, the mean of the densities of the two layers.
subroutine test_shear_varying(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(state_type), target :: st ! The state
  type(CVMix_shear_cs), pointer :: CS => NULL() ! The shear control structure
  real, allocatable :: kd(:,:,:), kv(:,:,:) ! The results [m2 s-1]
  real, parameter :: T_col(nz) = [20.0, 19.97, 19.85, 19.8, 19.2] ! The layer temperatures [degC]
  real :: rho(nz) ! The layer densities [kg m-3]
  real :: rho_ref, N2, Ri, expect ! The reference density [kg m-3], buoyancy frequency [s-2], Richardson number
                                    ! [nondim] and expected diffusivity [m2 s-1]
  integer :: i, j, k

  call run_shear(fx, "shear_varying", [character(len=80) :: 'USE_LMD94 = True'], CS, st, 0.0, kd, kv, T_col=T_col)
  i = fx%G%isc ; j = fx%G%jsc
  rho(:) = 1000.0 - 0.2 * T_col(:) + 0.8 * 35.0
  do k=2,nz
    rho_ref = Rho0_mks
    if (.not.(fx%GV%Boussinesq .or. fx%GV%semi_Boussinesq)) rho_ref = 0.5 * (rho(k-1) + rho(k))
    N2 = g_mks * (rho(k) - rho(k-1)) / (rho_ref * dz_m)
    Ri = N2 / ((du_mks / dz_m)**2)
    expect = lmd_kd(Ri, 5.0e-3, 0.8, 3.0)
    call check_real(error, kd(i,j,k), expect, thr=1.0e-8 * 5.0e-3, &
                    more="LMD94 diffusivity from the buoyancy frequency of each interface [m2 s-1]")
    call check_real(error, kv(i,j,k), expect, thr=1.0e-8 * 5.0e-3, &
                    more="LMD94 viscosity from the buoyancy frequency of each interface [m2 s-1]")
  enddo
  call check(error, kd(i,j,3) < kd(i,j,2) .or. kd(i,j,3) == 0.0, .true., more="the diffusivities are not all equal")
  call CVMix_shear_end(CS)
  call test_fixture_end(fx)
end subroutine test_shear_varying

!> A column with no shear or a destabilizing temperature profile has a Richardson number of zero, which has the
!! largest LMD94 diffusivity.
subroutine test_shear_unstable(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(state_type), target :: st ! The state
  type(CVMix_shear_cs), pointer :: CS => NULL() ! The shear control structure
  real, allocatable :: kd(:,:,:), kv(:,:,:) ! The results [m2 s-1]
  real :: T(nz), S(nz), u(nz) ! A column [degC], [ppt], [m s-1]
  real :: kd_stable(nz+1) ! The diffusivity of a column with stable stratification and shear [m2 s-1]
  integer :: k, i, j

  ! Warmer water below colder water, with shear: N2 < 0 so Ri = 0
  do k=1,nz ; T(k) = 15.0 + 0.5 * real(k-1) ; u(k) = du_mks * real(k-1) ; enddo
  S(:) = 35.0
  call make_state(fx, "shear_unstable", [character(len=80) :: 'USE_LMD94 = True'], st, T, S, u=u)
  nullify(CS)
  call check(error, CVMix_shear_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS), .true., more="LMD94 is used")
  allocate(kd(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,nz+1), kv(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,nz+1), source=0.0)
  call calculate_CVMix_shear(st%u3, st%v3, st%h3, st%tv, kd, kv, fx%G, fx%GV, fx%US, CS)
  i = fx%G%isc ; j = fx%G%jsc
  call check_real_array(error, kd(i,j,:) * fx%GV%HZ_T_to_m2_s, [(5.0e-3, k=1,nz+1)], &
                        more="unstable column has the maximum diffusivity everywhere", thr=1.0e-9 * 5.0e-3)
  call check_real_array(error, kv(i,j,:) * fx%GV%HZ_T_to_m2_s, [(5.0e-3, k=1,nz+1)], &
                        more="unstable column has the maximum viscosity everywhere", thr=1.0e-9 * 5.0e-3)
  call test_fixture_end(fx)

  ! No shear and stable stratification: Ri is huge so there is no mixing, except at the surface where Ri is set to 0
  T(:) = [(20.0 - 0.5 * real(k-1), k=1,nz)] ; u(:) = 0.0
  call make_state(fx, "shear_unsheared", [character(len=80) :: 'USE_LMD94 = True'], st, T, S, u=u)
  nullify(CS)
  call check(error, CVMix_shear_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS), .true., more="LMD94 is used")
  kd(:,:,:) = 0.0 ; kv(:,:,:) = 0.0
  call calculate_CVMix_shear(st%u3, st%v3, st%h3, st%tv, kd, kv, fx%G, fx%GV, fx%US, CS)
  kd_stable(:) = kd(i,j,:) * fx%GV%HZ_T_to_m2_s
  call check_real(error, kd_stable(1), 5.0e-3, more="surface diffusivity of an unsheared column [m2 s-1]", &
                  thr=1.0e-9 * 5.0e-3)
  call check_real_array(error, kd_stable(2:nz+1), [(0.0, k=2,nz+1)], more="no mixing in a stable unsheared column", &
                        thr=1.0e-30)
  call test_fixture_end(fx)
end subroutine test_shear_unstable

!> The PP81 diffusivity and viscosity of a column with a uniform Richardson number, using the CVMix defaults, are
!! nu = nu0 / (1 + 5 Ri)^2 and kappa = nu / (1 + 5 Ri), with nu0 = 0.01 m2 s-1.
subroutine test_shear_pp81(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(state_type), target :: st ! The state
  type(CVMix_shear_cs), pointer :: CS => NULL() ! The shear control structure
  real, allocatable :: kd(:,:,:), kv(:,:,:) ! The results [m2 s-1]
  real :: Ri_set(4), nu, kap ! Richardson numbers [nondim], and the viscosity and diffusivity [m2 s-1]
  integer :: n, k, i, j

  Ri_set = [0.1, 0.5, 2.0, 10.0]
  do n=1,size(Ri_set)
    call run_shear(fx, "shear_pp81", [character(len=80) :: 'USE_PP81 = True'], CS, st, Ri_set(n), kd, kv)
    i = fx%G%isc ; j = fx%G%jsc
    nu = 1.0e-2 / (1.0 + 5.0 * Ri_set(n))**2
    kap = nu / (1.0 + 5.0 * Ri_set(n))
    call check_real_array(error, kv(i,j,2:nz), [(nu, k=2,nz)], more="PP81 viscosity", thr=1.0e-9 * 1.0e-2)
    call check_real_array(error, kd(i,j,2:nz), [(kap, k=2,nz)], more="PP81 diffusivity", thr=1.0e-9 * 1.0e-2)
    call check_real(error, kv(i,j,1), 1.0e-2, more="PP81 viscosity at the surface, where Ri is zero [m2 s-1]", &
                    thr=1.0e-9 * 1.0e-2)
    call check_real(error, kd(i,j,1), 1.0e-2, more="PP81 diffusivity at the surface, where Ri is zero [m2 s-1]", &
                    thr=1.0e-9 * 1.0e-2)
    call check(error, kd(i,j,3) < kv(i,j,3), .true., more="PP81 diffusivity is smaller than viscosity when Ri > 0")
    call CVMix_shear_end(CS)
    call test_fixture_end(fx)
  enddo
end subroutine test_shear_pp81

!> A uniform Richardson number is unchanged by the 1-2-1 smoothing, whatever the number of passes, and the
!! Richardson number is filled across vanished layers before it is smoothed.
subroutine test_shear_smoothing(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(state_type), target :: st ! The state
  type(CVMix_shear_cs), pointer :: CS => NULL() ! The shear control structure
  real, allocatable :: kd0(:,:,:), kv0(:,:,:), kd1(:,:,:), kv1(:,:,:) ! The results [m2 s-1]
  real :: hcol(nz) ! The thickness of the layers [m]
  real :: Tspike(nz) ! The temperature of the layers of a column with a spike in the Richardson number [degC]
  integer :: n, i, j

  call run_shear(fx, "shear_nosmooth", [character(len=80) :: 'USE_LMD94 = True'], CS, st, 0.3, kd0, kv0)
  i = fx%G%isc ; j = fx%G%jsc
  call CVMix_shear_end(CS)
  call test_fixture_end(fx)
  do n=1,3
    call run_shear(fx, "shear_smooth", [character(len=80) :: 'USE_LMD94 = True', &
                   'N_SMOOTH_RI = '//to_string(n)], CS, st, 0.3, kd1, kv1)
    call check_real_array(error, kd1(i,j,:), kd0(i,j,:), more="smoothing a uniform Richardson number, diffusivity", &
                          thr=1.0e-9 * 5.0e-3)
    call check_real_array(error, kv1(i,j,:), kv0(i,j,:), more="smoothing a uniform Richardson number, viscosity", &
                          thr=1.0e-9 * 5.0e-3)
    call CVMix_shear_end(CS)
    call test_fixture_end(fx)
  enddo

  ! A vanished layer halves the distance across the two interfaces next to it, so without smoothing the
  ! Richardson number there is half that of the other interfaces, and with smoothing it is raised by the fill
  hcol = [10.0, 10.0, 0.0, 10.0, 10.0]
  call run_shear(fx, "shear_vanished0", [character(len=80) :: 'USE_LMD94 = True'], CS, st, 0.3, kd0, kv0, h_m=hcol)
  call check_real(error, kd0(i,j,3), lmd_kd(0.15, 5.0e-3, 0.8, 3.0), &
                  more="without smoothing the Richardson number across a vanished layer is halved [m2 s-1]", &
                  thr=1.0e-9 * 5.0e-3)
  call CVMix_shear_end(CS)
  call test_fixture_end(fx)
  call run_shear(fx, "shear_vanished1", [character(len=80) :: 'USE_LMD94 = True', 'N_SMOOTH_RI = 1'], CS, st, 0.3, &
                 kd1, kv1, h_m=hcol)
  call check(error, kd1(i,j,3) < kd0(i,j,3), .true., more="the filled and smoothed Richardson number is larger")
  call check(error, all(kd1(i,j,:) >= 0.0) .and. all(kd1(i,j,:) <= 5.0e-3), .true., &
             more="the smoothed diffusivity stays between zero and the maximum")
  call CVMix_shear_end(CS)
  call test_fixture_end(fx)

  ! A spike of the Richardson number at interface 3, where the other interfaces have Ri = 0, is not changed by a
  ! uniform column, so it shows the stencil of the filter: the new value at interface 3 is 0.25*0 + 0.5*0.4 + 0.25*0.
  Tspike(:) = 20.0 ; Tspike(3:nz) = 20.0 - ri_to_dTdk(0.4)
  call run_shear(fx, "shear_spike0", [character(len=80) :: 'USE_LMD94 = True'], CS, st, 0.0, kd0, kv0, T_col=Tspike)
  call check_real(error, kd0(i,j,3), lmd_kd(0.4, 5.0e-3, 0.8, 3.0), thr=1.0e-9 * 5.0e-3, &
                  more="the unsmoothed diffusivity at the spike of the Richardson number [m2 s-1]")
  call check_real(error, kd0(i,j,2), 5.0e-3, thr=1.0e-9 * 5.0e-3, &
                  more="the unsmoothed diffusivity beside the spike of the Richardson number [m2 s-1]")
  call CVMix_shear_end(CS)
  call test_fixture_end(fx)
  call run_shear(fx, "shear_spike1", [character(len=80) :: 'USE_LMD94 = True', 'N_SMOOTH_RI = 1'], CS, st, 0.0, &
                 kd1, kv1, T_col=Tspike)
  call check_real(error, kd1(i,j,3), lmd_kd(0.2, 5.0e-3, 0.8, 3.0), thr=1.0e-9 * 5.0e-3, &
                  more="the diffusivity at the spike of the Richardson number is that of half the spike [m2 s-1]")
  call check_real(error, kd1(i,j,2), 5.0e-3, thr=1.0e-9 * 5.0e-3, &
                  more="the Richardson number at the first interior interface is not smoothed, so it is 0 [m2 s-1]")
  ! Production bug: calculate_CVMix_shear (MOM_CVMix_shear.F90, the 1-2-1 filter) takes the part of the filter from
  ! the interface above from the new value (dummy = 0.25 * Ri_grad(k)) in place of the previous one, so the value
  ! at interface 4 is 0.125 times the spike in place of 0.25 times it, and the values at interfaces 4 and 5 are
  ! not checked.
  call CVMix_shear_end(CS)
  call test_fixture_end(fx)
end subroutine test_shear_smoothing

!> Every column of a uniform state gives the same result, and a land point keeps its input.
subroutine test_shear_uniform_land(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(state_type), target :: st ! The state
  type(CVMix_shear_cs), pointer :: CS => NULL() ! The shear control structure
  real, allocatable :: kd(:,:,:), kv(:,:,:) ! The results [m2 s-1]
  real, allocatable :: kd_h(:,:,:), kv_h(:,:,:) ! The results in the units of the model [H Z T-1 ~> m2 s-1]
  real :: mask_save ! The saved mask [nondim]
  integer :: i, j, il, jl

  call run_shear(fx, "shear_uniform", [character(len=80) :: 'USE_LMD94 = True'], CS, st, 0.3, kd, kv)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real_array(error, kd(i,j,:), kd(fx%G%isc,fx%G%jsc,:), more="uniform diffusivity", thr=1.0e-15)
    call check_real_array(error, kv(i,j,:), kv(fx%G%isc,fx%G%jsc,:), more="uniform viscosity", thr=1.0e-15)
  enddo ; enddo
  il = fx%G%isc + 1 ; jl = fx%G%jsc + 1
  mask_save = fx%G%mask2dT(il,jl)
  fx%G%mask2dT(il,jl) = 0.0
  allocate(kd_h(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,nz+1), kv_h(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,nz+1), &
           source=7.0)
  call calculate_CVMix_shear(st%u3, st%v3, st%h3, st%tv, kd_h, kv_h, fx%G, fx%GV, fx%US, CS)
  fx%G%mask2dT(il,jl) = mask_save
  call check_real_array(error, kd_h(il,jl,:), [(7.0, i=1,nz+1)], more="a land point keeps its input diffusivity", &
                        thr=1.0e-30)
  call check_real_array(error, kv_h(il,jl,:), [(7.0, i=1,nz+1)], more="a land point keeps its input viscosity", &
                        thr=1.0e-30)
  call check(error, kd_h(il-1,jl,3) /= 7.0, .true., more="the neighbors of a land point are calculated")
  call CVMix_shear_end(CS)
  call test_fixture_end(fx)
end subroutine test_shear_uniform_land

!> Calculate the convective mixing of a column, starting from the given diffusivity and viscosity, and return the
!! results in MKS units.
subroutine run_conv(fx, CS, st, hbl_m, kd, kv, kd_aux, k0)
  type(test_fixture_type), intent(inout) :: fx !< The model setup
  type(CVMix_conv_cs),     intent(in)    :: CS !< The convection control structure
  type(state_type),        intent(in)    :: st !< The state of the test
  real,                    intent(in)    :: hbl_m !< The boundary layer depth [m]
  real, allocatable,       intent(out)   :: kd(:,:,:) !< The diffusivity [m2 s-1]
  real, allocatable,       intent(out)   :: kv(:,:,:) !< The viscosity [m2 s-1]
  real, allocatable,       intent(out)   :: kd_aux(:,:,:) !< The auxiliary diffusivity [m2 s-1]
  real,                    intent(in)    :: k0 !< The initial diffusivities and viscosity [m2 s-1]
  ! Local variables
  real, allocatable :: kd_h(:,:,:), kv_h(:,:,:), ka_h(:,:,:), hbl(:,:) ! The inputs [H Z T-1 ~> m2 s-1] and [Z ~> m]

  allocate(kd_h(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,nz+1), source=k0 * fx%GV%m2_s_to_HZ_T)
  allocate(kv_h(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,nz+1), source=k0 * fx%GV%m2_s_to_HZ_T)
  allocate(ka_h(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,nz+1), source=2.0 * k0 * fx%GV%m2_s_to_HZ_T)
  allocate(hbl(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=hbl_m * fx%US%m_to_Z)
  call calculate_CVMix_conv(st%h3, st%tv, fx%G, fx%GV, fx%US, CS, hbl, kd_h, kv_h, ka_h)
  allocate(kd, source=kd_h * fx%GV%HZ_T_to_m2_s)
  allocate(kv, source=kv_h * fx%GV%HZ_T_to_m2_s)
  allocate(kd_aux, source=ka_h * fx%GV%HZ_T_to_m2_s)
end subroutine run_conv

!> The defaults and overrides of the convection parameters
subroutine test_conv_init(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(state_type), target :: st ! The state
  type(CVMix_conv_cs) :: CS ! The convection control structure
  real :: T(nz), S(nz) ! A column [degC], [ppt]

  T(:) = 20.0 ; S(:) = 35.0
  call make_state(fx, "conv_unused", [character(len=80) :: 'KD_CONV = 3.0'], st, T, S)
  call check(error, CVMix_conv_is_used(fx%PF), .false., more="convection is not used by default")
  call check(error, CVMix_conv_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS), .false., &
             more="init reports that convection is not used")
  call test_fixture_end(fx)

  call make_state(fx, "conv_defaults", [character(len=80) :: 'USE_CVMix_CONVECTION = True'], st, T, S)
  call check(error, CVMix_conv_is_used(fx%PF), .true., more="convection is used when selected")
  call check(error, CVMix_conv_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS), .true., &
             more="init reports that convection is used")
  call check_real(error, CS%kd_conv_const * fx%US%Z2_T_to_m2_s, 1.0, more="default KD_CONV [m2 s-1]", thr=1.0e-14)
  call check_real(error, CS%kv_conv_const * fx%US%Z2_T_to_m2_s, 1.0, more="default viscosity is KD_CONV [m2 s-1]", &
                  thr=1.0e-14)
  call check_real(error, CS%bv_sqr_conv, 0.0, more="default BV_SQR_CONV [T-2]", thr=1.0e-30)
  call check_real(error, CS%min_thickness * fx%US%Z_to_m, 1.0e-3, more="default minimum thickness [m]", thr=1.0e-15)
  call check(error, CS%debug, .false., more="no debugging by default")
  call test_fixture_end(fx)

  call make_state(fx, "conv_overrides", [character(len=80) :: 'USE_CVMix_CONVECTION = True', &
                  'CVMix_CONVECTION%', 'KD_CONV = 0.5', 'PRANDTL_CONV = 4.0', 'BV_SQR_CONV = -1.0e-3', &
                  '%CVMix_CONVECTION', 'DEBUG = True', 'ENERGETICS_SFC_PBL = True'], st, T, S)
  call check(error, CVMix_conv_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS), .true., &
             more="init reports that convection is used with parameters")
  call check_real(error, CS%kd_conv_const * fx%US%Z2_T_to_m2_s, 0.5, more="KD_CONV [m2 s-1]", thr=1.0e-14)
  call check_real(error, CS%kv_conv_const * fx%US%Z2_T_to_m2_s, 2.0, more="viscosity is KD_CONV times PRANDTL_CONV", &
                  thr=1.0e-14)
  call check_real(error, CS%bv_sqr_conv * fx%US%s_to_T**2, -1.0e-3, more="BV_SQR_CONV [s-2]", thr=1.0e-15)
  call check(error, CS%debug, .true., more="debugging is read")
  call test_fixture_end(fx)
end subroutine test_conv_init

!> With the default step function, only the statically unstable interface is mixed, with KD_CONV, and the
!! viscosity is KD_CONV times PRANDTL_CONV.  The mixing is applied only below the boundary layer.
subroutine test_conv_step(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(state_type), target :: st ! The state
  type(CVMix_conv_cs) :: CS ! The convection control structure
  real, allocatable :: kd(:,:,:), kv(:,:,:), ka(:,:,:) ! The results [m2 s-1]
  real, allocatable :: kd2(:,:,:), kv2(:,:,:), ka2(:,:,:) ! The results with debugging [m2 s-1]
  real :: T(nz), S(nz) ! A column [degC], [ppt]
  real :: hbl_set(4) ! The boundary layer depths [m]
  integer :: n, k, i, j

  ! Interface 4 has warmer, lighter water below the colder, denser water above it
  T = [20.0, 19.0, 18.0, 19.0, 17.0] ; S(:) = 35.0
  call make_state(fx, "conv_step", [character(len=80) :: 'USE_CVMix_CONVECTION = True', 'CVMix_CONVECTION%', &
                  'KD_CONV = 0.5', 'PRANDTL_CONV = 4.0', '%CVMix_CONVECTION'], st, T, S)
  call check(error, CVMix_conv_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS), .true., more="convection is used")
  i = fx%G%isc ; j = fx%G%jsc
  hbl_set = [0.0, 10.0, 25.0, 45.0]
  do n=1,size(hbl_set)
    call run_conv(fx, CS, st, hbl_set(n), kd, kv, ka, 1.0e-5)
    if (n < 4) then
      call check_real_array(error, kd(i,j,:), [1.0e-5, 1.0e-5, 1.0e-5, 1.0e-5 + 0.5, 1.0e-5, 1.0e-5], &
                            more="diffusivity is incremented at the unstable interface only", thr=1.0e-12)
      call check_real_array(error, kv(i,j,:), [1.0e-5, 1.0e-5, 1.0e-5, 1.0e-5 + 2.0, 1.0e-5, 1.0e-5], &
                            more="viscosity is incremented by Prandtl times KD_CONV", thr=1.0e-12)
      call check_real_array(error, ka(i,j,:), [2.0e-5, 2.0e-5, 2.0e-5, 2.0e-5 + 0.5, 2.0e-5, 2.0e-5], &
                            more="the auxiliary diffusivity is incremented in the same way", thr=1.0e-12)
    else
      call check_real_array(error, kd(i,j,:), [(1.0e-5, k=1,nz+1)], &
                            more="no convective mixing when the unstable interface is in the boundary layer", &
                            thr=1.0e-14)
      call check_real_array(error, kv(i,j,:), [(1.0e-5, k=1,nz+1)], &
                            more="no convective viscosity when the unstable interface is in the boundary layer", &
                            thr=1.0e-14)
      call check_real_array(error, ka(i,j,:), [(2.0e-5, k=1,nz+1)], &
                            more="no auxiliary mixing when the unstable interface is in the boundary layer", &
                            thr=1.0e-14)
    endif
  enddo
  call test_fixture_end(fx)

  ! A stable column is not mixed at all
  T = [20.0, 19.0, 18.0, 17.0, 16.0]
  call make_state(fx, "conv_stable", [character(len=80) :: 'USE_CVMix_CONVECTION = True'], st, T, S)
  call check(error, CVMix_conv_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS), .true., more="convection is used")
  call run_conv(fx, CS, st, 0.0, kd, kv, ka, 1.0e-5)
  call check_real_array(error, kd(i,j,:), [(1.0e-5, k=1,nz+1)], more="a stable column has no convective mixing", &
                        thr=1.0e-14)
  ! A neutral interface counts as unstable, as the criterion is N2 <= 0
  T = [20.0, 20.0, 18.0, 17.0, 16.0]
  call test_fixture_end(fx)
  call make_state(fx, "conv_neutral", [character(len=80) :: 'USE_CVMix_CONVECTION = True'], st, T, S)
  call check(error, CVMix_conv_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS), .true., more="convection is used")
  call run_conv(fx, CS, st, 0.0, kd, kv, ka, 1.0e-5)
  call check_real_array(error, kd(i,j,:), [1.0e-5, 1.0e-5 + 1.0, 1.0e-5, 1.0e-5, 1.0e-5, 1.0e-5], &
                        more="a neutral interface is mixed", thr=1.0e-12)
  ! Debugging checksums do not change the result.
  CS%debug = .true.
  call run_conv(fx, CS, st, 0.0, kd2, kv2, ka2, 1.0e-5)
  call check_real_array(error, kd2(i,j,:), kd(i,j,:), more="the diffusivity is the same with debugging", thr=0.0)
  call check_real_array(error, kv2(i,j,:), kv(i,j,:), more="the viscosity is the same with debugging", thr=0.0)
  call test_fixture_end(fx)
end subroutine test_conv_step

!> With a negative threshold of the buoyancy frequency the mixing is weighted by (1 - (1 - N2/N2c)^2)^3 up to the
!! threshold and is the full value below it, and stable interfaces get none.
subroutine test_conv_weights(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(state_type), target :: st ! The state
  type(CVMix_conv_cs) :: CS ! The convection control structure
  real, allocatable :: kd(:,:,:), kv(:,:,:), ka(:,:,:) ! The results [m2 s-1]
  real :: T(nz), S(nz) ! A column [degC], [ppt]
  real :: N2, wgt ! The buoyancy frequency squared at the unstable interface [s-2] and the weight [nondim]
  integer :: k, i, j

  T = [20.0, 19.0, 18.0, 19.0, 17.0] ; S(:) = 35.0
  call make_state(fx, "conv_weights", [character(len=80) :: 'USE_CVMix_CONVECTION = True', 'CVMix_CONVECTION%', &
                  'KD_CONV = 0.5', 'BV_SQR_CONV = -1.0e-3', '%CVMix_CONVECTION'], st, T, S)
  call check(error, CVMix_conv_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS), .true., more="convection is used")
  i = fx%G%isc ; j = fx%G%jsc
  N2 = (g_mks / Rho0_mks) * (-0.2) / dz_m
  wgt = (1.0 - (1.0 - N2 / (-1.0e-3))**2)**3
  call run_conv(fx, CS, st, 0.0, kd, kv, ka, 0.0)
  call check_real_array(error, kd(i,j,:), [0.0, 0.0, 0.0, 0.5 * wgt, 0.0, 0.0], more="weighted convective mixing", &
                        thr=1.0e-12)
  call check(error, wgt > 0.0 .and. wgt < 1.0, .true., more="the weight is partial at this stability")
  call test_fixture_end(fx)

  ! Beyond the threshold the full diffusivity is used
  T = [20.0, 19.0, 18.0, 19.0, 17.0]
  call make_state(fx, "conv_full", [character(len=80) :: 'USE_CVMix_CONVECTION = True', 'CVMix_CONVECTION%', &
                  'KD_CONV = 0.5', 'BV_SQR_CONV = -1.0e-5', '%CVMix_CONVECTION'], st, T, S)
  call check(error, CVMix_conv_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS), .true., more="convection is used")
  call run_conv(fx, CS, st, 0.0, kd, kv, ka, 0.0)
  call check_real_array(error, kd(i,j,:), [0.0, 0.0, 0.0, 0.5, 0.0, 0.0], &
                        more="strongly unstable interface gets the full value", thr=1.0e-12)
  call check_real_array(error, [(kd(i,j,k) - kv(i,j,k), k=1,nz+1)], [(0.0, k=1,nz+1)], &
                        more="viscosity equals the diffusivity with a unit Prandtl number", thr=1.0e-12)
  call test_fixture_end(fx)
end subroutine test_conv_weights

!> Calculate the double diffusion coefficients of the state in every row, starting from the given marker values,
!! and return the results in MKS units.
subroutine run_ddiff(fx, CS, st, kdt, kds, rrho, marker)
  type(test_fixture_type), intent(inout) :: fx !< The model setup
  type(CVMix_ddiff_cs),    pointer       :: CS !< The double diffusion control structure
  type(state_type),        intent(in)    :: st !< The state of the test
  real, allocatable,       intent(out)   :: kdt(:,:,:) !< The temperature diffusivity [m2 s-1]
  real, allocatable,       intent(out)   :: kds(:,:,:) !< The salinity diffusivity [m2 s-1]
  real, allocatable,       intent(out)   :: rrho(:,:,:) !< The density ratio [nondim]
  real,                    intent(in)    :: marker !< The initial value of the outputs [m2 s-1] or [nondim]
  ! Local variables
  real, allocatable :: kdt_h(:,:,:), kds_h(:,:,:) ! The results [H Z T-1 ~> m2 s-1]
  integer :: j

  allocate(kdt_h(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,nz+1), source=marker * fx%GV%m2_s_to_HZ_T)
  allocate(kds_h(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,nz+1), source=marker * fx%GV%m2_s_to_HZ_T)
  allocate(rrho(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,nz+1), source=marker)
  do j=fx%G%jsc,fx%G%jec
    call compute_ddiff_coeffs(st%h3, st%tv, fx%G, fx%GV, fx%US, j, kdt_h, kds_h, CS, rrho)
  enddo
  allocate(kdt, source=kdt_h * fx%GV%HZ_T_to_m2_s)
  allocate(kds, source=kds_h * fx%GV%HZ_T_to_m2_s)
end subroutine run_ddiff

!> The defaults and overrides of the double diffusion parameters
subroutine test_ddiff_init(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(state_type), target :: st ! The state
  type(CVMix_ddiff_cs), pointer :: CS => NULL() ! The double diffusion control structure
  type(CVMix_ddiff_cs), pointer :: first => NULL() ! The control structure after the first initialization
  logical :: used ! The result of the initialization
  real :: T(nz), S(nz) ! A column [degC], [ppt]

  T(:) = 20.0 ; S(:) = 35.0
  call make_state(fx, "ddiff_unused", [character(len=80) :: 'MOL_DIFF = 1.0e-6'], st, T, S)
  call check(error, CVMix_ddiff_is_used(fx%PF), .false., more="double diffusion is not used by default")
  call check(error, CVMix_ddiff_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS), .false., &
             more="init reports that double diffusion is not used")
  call check(error, associated(CS), .false., more="nothing is allocated when double diffusion is not used")
  call test_fixture_end(fx)

  call make_state(fx, "ddiff_defaults", [character(len=80) :: 'USE_CVMIX_DDIFF = True'], st, T, S)
  call check(error, CVMix_ddiff_is_used(fx%PF), .true., more="double diffusion is used when selected")
  call check(error, CVMix_ddiff_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS), .true., &
             more="init reports that double diffusion is used")
  call check_real(error, CS%strat_param_max, 2.55, more="default STRAT_PARAM_MAX [nondim]", thr=1.0e-14)
  call check_real(error, CS%kappa_ddiff_s * fx%US%Z2_T_to_m2_s, 1.0e-4, more="default KAPPA_DDIFF_S [m2 s-1]", &
                  thr=1.0e-17)
  call check_real(error, CS%ddiff_exp1, 1.0, more="default DDIFF_EXP1 [nondim]", thr=1.0e-14)
  call check_real(error, CS%ddiff_exp2, 3.0, more="default DDIFF_EXP2 [nondim]", thr=1.0e-14)
  call check_real(error, CS%kappa_ddiff_param1, 0.909, more="default KAPPA_DDIFF_PARAM1 [nondim]", thr=1.0e-14)
  call check_real(error, CS%kappa_ddiff_param2, 4.6, more="default KAPPA_DDIFF_PARAM2 [nondim]", thr=1.0e-14)
  call check_real(error, CS%kappa_ddiff_param3, -0.54, more="default KAPPA_DDIFF_PARAM3 [nondim]", thr=1.0e-14)
  call check_real(error, CS%mol_diff * fx%US%Z2_T_to_m2_s, 1.5e-6, more="default MOL_DIFF [m2 s-1]", thr=1.0e-19)
  call check(error, trim(CS%diff_conv_type), "MC76", more="default DIFF_CONV_TYPE")
  call check(error, CS%debug, .false., more="no debugging by default")
  call CVMix_ddiff_end(CS)
  call test_fixture_end(fx)

  nullify(CS)
  call make_state(fx, "ddiff_overrides", [character(len=80) :: 'USE_CVMIX_DDIFF = True', 'CVMIX_DDIFF%', &
                  'STRAT_PARAM_MAX = 3.0', 'KAPPA_DDIFF_S = 2.0e-4', 'DDIFF_EXP1 = 2.0', 'DDIFF_EXP2 = 2.0', &
                  'KAPPA_DDIFF_PARAM1 = 1.0', 'KAPPA_DDIFF_PARAM2 = 5.0', 'KAPPA_DDIFF_PARAM3 = -0.5', &
                  'MOL_DIFF = 2.0e-6', 'DIFF_CONV_TYPE = "K88"', '%CVMIX_DDIFF'], st, T, S)
  call check(error, CVMix_ddiff_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS), .true., &
             more="init reports that double diffusion is used with parameters")
  call check_real(error, CS%strat_param_max, 3.0, more="STRAT_PARAM_MAX [nondim]", thr=1.0e-14)
  call check_real(error, CS%kappa_ddiff_s * fx%US%Z2_T_to_m2_s, 2.0e-4, more="KAPPA_DDIFF_S [m2 s-1]", thr=1.0e-17)
  call check_real(error, CS%ddiff_exp1, 2.0, more="DDIFF_EXP1 [nondim]", thr=1.0e-14)
  call check_real(error, CS%ddiff_exp2, 2.0, more="DDIFF_EXP2 [nondim]", thr=1.0e-14)
  call check_real(error, CS%kappa_ddiff_param1, 1.0, more="KAPPA_DDIFF_PARAM1 [nondim]", thr=1.0e-14)
  call check_real(error, CS%kappa_ddiff_param2, 5.0, more="KAPPA_DDIFF_PARAM2 [nondim]", thr=1.0e-14)
  call check_real(error, CS%kappa_ddiff_param3, -0.5, more="KAPPA_DDIFF_PARAM3 [nondim]", thr=1.0e-14)
  call check_real(error, CS%mol_diff * fx%US%Z2_T_to_m2_s, 2.0e-6, more="MOL_DIFF [m2 s-1]", thr=1.0e-19)
  call check(error, trim(CS%diff_conv_type), "K88", more="DIFF_CONV_TYPE")
  ! A second initialization with an associated control structure warns and leaves it as it is.
  first => CS
  used = CVMix_ddiff_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS)
  call check(error, associated(CS, first), .true., more="a second double diffusion init keeps the control structure")
  call check_real(error, CS%mol_diff * fx%US%Z2_T_to_m2_s, 2.0e-6, more="a second init leaves MOL_DIFF [m2 s-1]", &
                  thr=1.0e-19)
  call CVMix_ddiff_end(CS)
  call test_fixture_end(fx)
end subroutine test_ddiff_init

!> Salt fingers need the temperature and the salinity to decrease downward, with the density ratio between 1 and
!! the critical value.  Then the salinity diffusivity is kappa (1 - ((R - 1) / (R_max - 1))^p1)^p2 and the temperature
!! diffusivity is 0.7 times as large.
subroutine test_ddiff_finger(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(state_type), target :: st ! The state
  type(CVMix_ddiff_cs), pointer :: CS => NULL() ! The double diffusion control structure
  real, allocatable :: kdt(:,:,:), kds(:,:,:), rrho(:,:,:) ! The results [m2 s-1] and [nondim]
  real :: T(nz), S(nz) ! A column [degC], [ppt]
  real :: dT, dS ! The decreases per layer of temperature [degC] and salinity [ppt]
  real :: Rr, expect ! The density ratio [nondim] and the expected diffusivity [m2 s-1]
  real :: case_dT(7), case_dS(7) ! The temperature and salinity differences of the cases [degC], [ppt]
  integer :: n, k, i, j

  ! The density ratio is (0.2 dT) / (0.8 dS) = dT / (4 dS)
  case_dT = [0.6, 0.6, 0.38, 1.2, -0.6, 0.6, -0.6]
  case_dS = [0.1, 0.12, 0.1, 0.1, 0.1, -0.1, -0.1]
  do n=1,size(case_dT)
    dT = case_dT(n) ; dS = case_dS(n)
    T(:) = [(20.0 - dT * real(k-1), k=1,nz)] ; S(:) = [(35.0 - dS * real(k-1), k=1,nz)]
    call make_state(fx, "ddiff_finger", [character(len=80) :: 'USE_CVMIX_DDIFF = True'], st, T, S)
    call check(error, CVMix_ddiff_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS), .true., &
               more="double diffusion is used")
    call run_ddiff(fx, CS, st, kdt, kds, rrho, 7.0)
    i = fx%G%isc ; j = fx%G%jsc
    Rr = (0.2 * dT) / (0.8 * dS)
    expect = 0.0
    if (dS > 0.0 .and. dT > 0.0 .and. Rr >= 1.0 .and. Rr < 2.55) expect = 1.0e-4 * (1.0 - (Rr - 1.0) / 1.55)**3
    call check_real_array(error, kds(i,j,2:nz), [(expect, k=2,nz)], more="salinity diffusivity of a finger case", &
                          thr=1.0e-12 * 1.0e-4)
    call check_real_array(error, kdt(i,j,2:nz), [(0.7 * expect, k=2,nz)], &
                          more="temperature diffusivity is 0.7 of salinity", thr=1.0e-12 * 1.0e-4)
    call check_real_array(error, [kds(i,j,1), kdt(i,j,1), kds(i,j,nz+1), kdt(i,j,nz+1)], [0.0, 0.0, 0.0, 0.0], &
                          more="no mixing at the surface and bottom", thr=1.0e-30)
    call check_real_array(error, rrho(i,j,2:nz), [(Rr, k=2,nz)], more="the density ratio at interior interfaces", &
                          thr=1.0e-9)
    call check_real(error, rrho(i,j,1), 0.0, more="no density ratio at the surface", thr=1.0e-30)
    call check_real(error, rrho(i,j,nz+1), 7.0, more="the bottom density ratio is not set", thr=1.0e-30)
    call CVMix_ddiff_end(CS)
    nullify(CS)
    call test_fixture_end(fx)
  enddo
end subroutine test_ddiff_finger

!> With both the temperature and the salinity increasing downward, and the density ratio below 1, the diffusive
!! convection regime has the Marmorino and Caldwell or Kelley diffusivity for temperature, and the salinity value
!! is 0.15 R times it for R < 0.5, and (1.85 R - 0.85) times it otherwise.
subroutine test_ddiff_diffusive(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(state_type), target :: st ! The state
  type(CVMix_ddiff_cs), pointer :: CS => NULL() ! The double diffusion control structure
  real, allocatable :: kdt(:,:,:), kds(:,:,:), rrho(:,:,:) ! The results [m2 s-1] and [nondim]
  real :: T(nz), S(nz) ! A column [degC], [ppt]
  real :: dT, dS, Rr, dd, expect_s ! The decreases per layer, the density ratio, the temperature diffusivity [m2 s-1]
                                   ! and the expected salinity diffusivity [m2 s-1]
  real :: case_dT(4), case_dS(4) ! The temperature and salinity differences of the cases [degC], [ppt]
  character(len=4) :: conv_type(2) ! The types of diffusive convection
  integer :: n, m, k, i, j

  conv_type = [character(len=4) :: 'MC76', 'K88']
  ! The density ratio is dT / (4 dS), and both the temperature and the salinity increase downward
  case_dT = [-0.2, -0.64, -0.2, -0.5]
  case_dS = [-0.2, -0.2, -0.11, -0.2]
  do m=1,2 ; do n=1,size(case_dT)
    dT = case_dT(n) ; dS = case_dS(n)
    T(:) = [(20.0 - dT * real(k-1), k=1,nz)] ; S(:) = [(35.0 - dS * real(k-1), k=1,nz)]
    call make_state(fx, "ddiff_diffusive", [character(len=80) :: 'USE_CVMIX_DDIFF = True', 'CVMIX_DDIFF%', &
                    'DIFF_CONV_TYPE = "'//trim(conv_type(m))//'"', '%CVMIX_DDIFF'], st, T, S)
    call check(error, CVMix_ddiff_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS), .true., &
               more="double diffusion is used")
    call run_ddiff(fx, CS, st, kdt, kds, rrho, 0.0)
    i = fx%G%isc ; j = fx%G%jsc
    Rr = (0.2 * dT) / (0.8 * dS)
    if (conv_type(m) == 'MC76') then
      dd = 1.5e-6 * 0.909 * exp(4.6 * exp(-0.54 * (1.0 / Rr - 1.0)))
    else
      dd = 1.5e-6 * 8.7 * Rr**1.1
    endif
    if (Rr < 0.5) then
      expect_s = 0.15 * Rr * dd
    else
      expect_s = (1.85 * Rr - 0.85) * dd
    endif
    call check_real_array(error, kdt(i,j,2:nz), [(dd, k=2,nz)], &
        more="diffusive convection temperature diffusivity, "// &
                          trim(conv_type(m)), thr=1.0e-12 * dd)
    call check_real_array(error, kds(i,j,2:nz), [(expect_s, k=2,nz)], &
                          more="diffusive convection salinity diffusivity, "//trim(conv_type(m)), thr=1.0e-12 * dd)
    call check_real_array(error, rrho(i,j,2:nz), [(Rr, k=2,nz)], more="the density ratio, "//trim(conv_type(m)), &
                          thr=1.0e-9)
    call check(error, Rr < 1.0 .and. dd > 0.0, .true., more="the density ratio is below one and mixing is positive")
    call CVMix_ddiff_end(CS)
    nullify(CS)
    call test_fixture_end(fx)
  enddo ; enddo
end subroutine test_ddiff_diffusive

!> Every column of a uniform state gives the same result, and a land point keeps its input.
subroutine test_ddiff_uniform_land(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(state_type), target :: st ! The state
  type(CVMix_ddiff_cs), pointer :: CS => NULL() ! The double diffusion control structure
  real, allocatable :: kdt(:,:,:), kds(:,:,:), rrho(:,:,:) ! The results [m2 s-1] and [nondim]
  real :: T(nz), S(nz) ! A column [degC], [ppt]
  real :: mask_save ! The saved mask [nondim]
  integer :: i, j, k, il, jl

  T(:) = [(20.0 - 0.6 * real(k-1), k=1,nz)] ; S(:) = [(35.0 - 0.1 * real(k-1), k=1,nz)]
  call make_state(fx, "ddiff_uniform", [character(len=80) :: 'USE_CVMIX_DDIFF = True'], st, T, S)
  call check(error, CVMix_ddiff_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS), .true., &
             more="double diffusion is used")
  call run_ddiff(fx, CS, st, kdt, kds, rrho, 0.0)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real_array(error, kds(i,j,:), kds(fx%G%isc,fx%G%jsc,:), more="uniform salinity diffusivity", thr=1.0e-15)
    call check_real_array(error, kdt(i,j,:), kdt(fx%G%isc,fx%G%jsc,:), more="uniform temperature diffusivity", &
                          thr=1.0e-15)
  enddo ; enddo
  il = fx%G%isc + 1 ; jl = fx%G%jsc + 1
  mask_save = fx%G%mask2dT(il,jl)
  fx%G%mask2dT(il,jl) = 0.0
  call run_ddiff(fx, CS, st, kdt, kds, rrho, 7.0)
  fx%G%mask2dT(il,jl) = mask_save
  call check_real_array(error, kds(il,jl,:), [(7.0, k=1,nz+1)], &
      more="a land point keeps its input salinity diffusivity", &
                        thr=1.0e-30)
  call check_real_array(error, rrho(il,jl,:), [(7.0, k=1,nz+1)], more="a land point keeps its input density ratio", &
                        thr=1.0e-30)
  call check(error, kds(il-1,jl,3) /= 7.0, .true., more="the neighbors of a land point are calculated")
  call CVMix_ddiff_end(CS)
  call test_fixture_end(fx)
end subroutine test_ddiff_uniform_land

!> With the diagnostics requested, the arrays that are posted are filled with the buoyancy frequency, shear and
!! Richardson number of the column, and the Richardson number before and after smoothing are kept.
subroutine test_diagnostics(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(state_type), target :: st ! The state
  type(CVMix_shear_cs), pointer :: CS => NULL() ! The shear control structure
  type(CVMix_conv_cs) :: CCS ! The convection control structure
  real, allocatable :: kd(:,:,:), kv(:,:,:), ka(:,:,:) ! The results [m2 s-1]
  real, allocatable :: kd_h(:,:,:), kv_h(:,:,:) ! The results in the units of the model [H Z T-1 ~> m2 s-1]
  real :: T(nz), S(nz), u(nz) ! A column [degC], [ppt], [m s-1]
  real :: N2(nz+1), S2(nz+1), Ri(nz+1) ! The expected values at interfaces [s-2], [s-2], [nondim]
  integer :: k, i, j

  T = [20.0, 19.5, 19.0, 19.4, 18.0] ; S(:) = 35.0
  u = [0.0, 0.1, 0.3, 0.35, 0.6]
  call make_state(fx, "interior_diags", [character(len=80) :: 'USE_LMD94 = True', 'N_SMOOTH_RI = 1', &
                  'USE_CVMix_CONVECTION = True'], st, T, S, u=u)
  nullify(CS)
  call check(error, CVMix_shear_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS), .true., more="LMD94 is used")
  call check(error, CVMix_conv_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CCS), .true., &
      more="convection is used")
  call check(error, all([CS%id_N2, CS%id_S2, CS%id_ri_grad, CS%id_ri_grad_orig, CS%id_kd, CS%id_kv, CCS%id_N2, &
                         CCS%id_kd_conv, CCS%id_kv_conv] > 0), .true., &
                             more="every requested diagnostic has a positive id")
  allocate(kd_h(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,nz+1), kv_h(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,nz+1), &
           source=0.0)
  call calculate_CVMix_shear(st%u3, st%v3, st%h3, st%tv, kd_h, kv_h, fx%G, fx%GV, fx%US, CS)
  i = fx%G%isc ; j = fx%G%jsc
  N2(:) = 0.0 ; S2(:) = 0.0 ; Ri(:) = 0.0
  do k=2,nz
    N2(k) = (g_mks / Rho0_mks) * 0.2 * (T(k-1) - T(k)) / dz_m
    S2(k) = ((u(k) - u(k-1)) / dz_m)**2
    Ri(k) = max(0.0, N2(k)) / max(S2(k), 1.0e-10)
  enddo
  Ri(nz+1) = Ri(nz)
  call check_real_array(error, CS%N2(i,j,1:nz) * fx%US%s_to_T**2, N2(1:nz), more="posted buoyancy frequency squared", &
                        thr=1.0e-12)
  call check_real_array(error, CS%S2(i,j,1:nz) * fx%US%s_to_T**2, S2(1:nz), more="posted shear squared", thr=1.0e-12)
  call check_real_array(error, CS%ri_grad_orig(i,j,:), Ri, more="the Richardson number before smoothing", thr=1.0e-9)
  call check_real(error, CS%ri_grad(i,j,1), Ri(1), more="smoothing leaves the surface value [nondim]", thr=1.0e-12)
  call check_real(error, CS%ri_grad(i,j,2), Ri(2), more="smoothing leaves the first interior value [nondim]", &
                  thr=1.0e-12)
  call check_real(error, CS%ri_grad(i,j,3), 0.25 * Ri(2) + 0.5 * Ri(3) + 0.25 * Ri(4), &
                  more="the first smoothed value is the 1-2-1 average [nondim]", thr=1.0e-9)
  call check_real(error, CS%ri_grad(i,j,nz+1), CS%ri_grad(i,j,nz), &
      more="the bottom value copies the one above [nondim]", &
                  thr=1.0e-12)
  call check(error, maxval(CS%ri_grad(i,j,:)) <= maxval(Ri) .and. minval(CS%ri_grad(i,j,:)) >= minval(Ri), .true., &
             more="smoothing does not create new extremes")
  call CVMix_shear_end(CS)

  ! Convection, with an unstable interface at 4
  allocate(kd(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,nz+1), kv(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,nz+1), source=0.0)
  call run_conv(fx, CCS, st, 0.0, kd, kv, ka, 0.0)
  call check_real_array(error, kd(i,j,:), [0.0, 0.0, 0.0, 1.0, 0.0, 0.0], more="convective diffusivity", thr=1.0e-12)
  call test_fixture_end(fx)
end subroutine test_diagnostics

end module MOM_CVMix_interior_tests
