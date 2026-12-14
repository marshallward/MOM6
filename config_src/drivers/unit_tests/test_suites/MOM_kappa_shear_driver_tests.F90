! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the initialization and the horizontal drivers of the Jackson, Hallberg and Legg (2008)
!! shear-driven mixing parameterization, which call the single-column kernels that are tested in
!! MOM_kappa_shear_tests on every column of the model grid.
!!
!! The tests use the shared grid of the test fixture (a flat 4 x 3 x 5 Cartesian grid with a beta-plane
!! Coriolis parameter), a linear equation of state, rho = 1000 - 0.2 T + 0.8 S, and horizontally uniform
!! profiles with a uniform shear and stratification, so that the Richardson number of the profile is set
!! directly.  The expected diffusivities are found by calling the column kernel on the same columns, or are
!! limiting cases (no shear, high Richardson number) that need no reference value.  Inputs are set in MKS
!! units and converted with the unit scaling and the vertical grid of the fixture, and results are compared
!! in MKS units, so that running the suite with dimensional rescaling tests dimensional consistency.
module MOM_kappa_shear_driver_tests

use MOM_EOS, only : EOS_type, EOS_init
use MOM_grid, only : ocean_grid_type
use MOM_kappa_shear, only : Kappa_shear_CS, kappa_shear_init, kappa_shear_is_used, kappa_shear_at_vertex
use MOM_kappa_shear, only : Calculate_kappa_shear, Calc_kappa_shear_vertex, kappa_shear_column
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, check_real_array, fail
use MOM_variables, only : thermo_var_ptrs
use testdrive, only : error_type, new_unittest, to_string, unittest_type

implicit none ; private

public :: collect_tests, collect_tests_nonbous
! These are shared with the tests of the diagnostics in MOM_kappa_shear_diags_tests.
public :: set_up_state, set_profile, run_tracer_driver, run_vertex_driver, kernel_column, kernel_mapped
public :: f2_tracer, dt_s, eos_lines

real, parameter :: dt_s = 900.0 !< The time step used for the tests [s]
character(len=60), parameter :: eos_lines(1) = [ character(len=60) :: 'EQN_OF_STATE = "LINEAR"' ] !< The
                       !! parameters of the equation of state for tests that use it

contains

!> Collect the tests of the kappa-shear initialization and drivers
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("init with default parameters", test_init_defaults), &
    new_unittest("init with USE_JACKSON_PARAM false", test_init_unused), &
    new_unittest("init reads and rescales every parameter", test_init_overrides), &
    new_unittest("init default of the background diffusivity follows KD", test_init_kd_defaults), &
    new_unittest("kappa_shear_is_used and kappa_shear_at_vertex", test_is_used), &
    new_unittest("tracer-point driver agrees with the column kernel", test_driver_vs_kernel), &
    new_unittest("tracer-point driver with a surface pressure", test_driver_psurf), &
    new_unittest("tracer-point driver Richardson number regimes", test_driver_regimes), &
    new_unittest("tracer-point driver reference diffusivities in MKS units", test_driver_reference), &
    new_unittest("tracer-point driver is unchanged by swapping u and v", test_driver_swap_uv), &
    new_unittest("tracer-point driver parameter options match the kernel", test_driver_options), &
    new_unittest("tracer-point driver merges massless layers", test_driver_massless), &
    new_unittest("tracer-point driver leaves land points at zero", test_driver_land), &
    new_unittest("tracer-point driver debugging output does not change results", test_driver_debug), &
    new_unittest("vertex driver agrees with the column kernel", test_vertex_vs_kernel), &
    new_unittest("vertex driver averaging options", test_vertex_averaging), &
    new_unittest("vertex driver agrees with the tracer-point driver", test_vertex_vs_tracer), &
    new_unittest("vertex driver at coastlines and land", test_vertex_coast), &
    new_unittest("vertex driver options that do not change uniform answers", test_vertex_options), &
    new_unittest("vertex driver merges massless layers", test_vertex_massless), &
    new_unittest("vertex driver geometric mean over a massless interface", test_vertex_geomean_massless), &
    new_unittest("drivers without temperature use the layer densities", test_no_temperature) ]
end subroutine collect_tests

!> Collect the tests for the non-Boussinesq mode, which are all of them except the one with reference values in MKS
!! units that were derived for the Boussinesq layer thicknesses
subroutine collect_tests_nonbous(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests
  type(unittest_type), allocatable :: all_tests(:) ! All of the tests

  call collect_tests(all_tests)
  tests = [ all_tests(1:8), all_tests(10:) ]
end subroutine collect_tests_nonbous

!> Set the control structure, the equation of state and the thermodynamic state for a test.
subroutine set_up_state(fx, CS, EOS, tv, T3, S3)
  type(test_fixture_type),       intent(inout) :: fx !< The model setup, with the parameters of the test
  type(Kappa_shear_CS), pointer                :: CS !< The kappa shear control structure
  type(EOS_type),         target, intent(out)  :: EOS !< The equation of state
  type(thermo_var_ptrs),  intent(out)          :: tv !< The thermodynamic state
  real, allocatable, target,    intent(out)    :: T3(:,:,:) !< Temperature, which tv points to [C ~> degC]
  real, allocatable, target,    intent(out)    :: S3(:,:,:) !< Salinity, which tv points to [S ~> ppt]
  logical :: used ! True if the module is used

  nullify(CS)
  used = kappa_shear_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS)
  call EOS_init(fx%PF, EOS, fx%US)
  allocate(T3(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=0.0)
  allocate(S3(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=0.0)
  tv%eqn_of_state => EOS
  tv%T => T3 ; tv%S => S3
end subroutine set_up_state

!> Set up the profiles of a column of uniform layers with a uniform shear in the zonal velocity,
!! du/dz = shear with u = 0 at the surface, and a uniform stratification with squared buoyancy
!! frequency N2, in the internal units of the model.  Only temperature varies in the vertical.
subroutine set_profile(fx, dz, shear, N2, hk, uk, vk, Tk, Sk)
  type(test_fixture_type), intent(in)  :: fx    !< The model setup
  real,                    intent(in)  :: dz    !< The thickness of each layer [m]
  real,                    intent(in)  :: shear !< The vertical shear of the zonal velocity [s-1]
  real,                    intent(in)  :: N2    !< The squared buoyancy frequency [s-2]
  real,                    intent(out) :: hk(:) !< The layer thicknesses [H ~> m or kg m-2]
  real,                    intent(out) :: uk(:) !< The zonal velocity [L T-1 ~> m s-1]
  real,                    intent(out) :: vk(:) !< The meridional velocity [L T-1 ~> m s-1]
  real,                    intent(out) :: Tk(:) !< The temperature [C ~> degC]
  real,                    intent(out) :: Sk(:) !< The salinity [S ~> ppt]
  real :: g, rho0   ! The gravitational acceleration [m s-2] and Boussinesq reference density [kg m-3]
  real :: dbuoy_dT  ! The change in buoyancy with temperature, 0.2 g / rho0 [m s-2 degC-1]
  real :: zc        ! The depth of the center of a layer [m]
  integer :: k

  g = fx%GV%g_Earth_Z_T2 * (fx%US%Z_to_m * fx%US%s_to_T**2)
  rho0 = fx%GV%Rho0 * fx%US%R_to_kg_m3
  dbuoy_dT = 0.2 * g / rho0
  do k=1,fx%GV%ke
    zc = (real(k) - 0.5) * dz
    hk(k) = dz * fx%GV%m_to_H
    uk(k) = (shear * zc) * fx%US%m_s_to_L_T
    vk(k) = 0.0
    Tk(k) = (20.0 - (N2 / dbuoy_dT) * zc) * fx%US%degC_to_C
    Sk(k) = 35.0 * fx%US%ppt_to_S
  enddo
end subroutine set_profile

!> Fill a 3-d array on tracer points with a profile that is uniform in the horizontal.
subroutine spread_profile(fx, profile, field)
  type(test_fixture_type), intent(in)  :: fx         !< The model setup
  real,                    intent(in)  :: profile(:) !< The vertical profile [A]
  real, allocatable,       intent(out) :: field(:,:,:) !< The field on tracer points [A]
  integer :: k

  allocate(field(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, size(profile)))
  do k=1,size(profile) ; field(:,:,k) = profile(k) ; enddo
end subroutine spread_profile

!> The squared Coriolis parameter that Calculate_kappa_shear uses for the column at a tracer point
real function f2_tracer(G, i, j)
  type(test_fixture_type), intent(in) :: G !< The model setup
  integer,                 intent(in) :: i !< The i-index of the tracer point
  integer,                 intent(in) :: j !< The j-index of the tracer point

  f2_tracer = 0.25 * ((G%G%Coriolis2Bu(i,j) + G%G%Coriolis2Bu(i-1,j-1)) + &
                      (G%G%Coriolis2Bu(i,j-1) + G%G%Coriolis2Bu(i-1,j)))
end function f2_tracer

!> Call the column kernel for a column of nz layers with no merged layers, in the way that the drivers do.
subroutine kernel_column(fx, CS, tv, hk, uk, vk, Tk, Sk, f2, pres, dt, kappa_avg, tke_avg, tke)
  type(test_fixture_type), intent(in)  :: fx    !< The model setup
  type(Kappa_shear_CS),    pointer     :: CS    !< The kappa shear control structure
  type(thermo_var_ptrs),   intent(in)  :: tv    !< The thermodynamic state
  real,                    intent(in)  :: hk(:) !< The layer thicknesses [H ~> m or kg m-2]
  real,                    intent(in)  :: uk(:) !< The zonal velocity [L T-1 ~> m s-1]
  real,                    intent(in)  :: vk(:) !< The meridional velocity [L T-1 ~> m s-1]
  real,                    intent(in)  :: Tk(:) !< The temperature [C ~> degC]
  real,                    intent(in)  :: Sk(:) !< The salinity [S ~> ppt]
  real,                    intent(in)  :: f2    !< The squared Coriolis parameter [T-2 ~> s-2]
  real,                    intent(in)  :: pres  !< The surface pressure [R L2 T-2 ~> Pa]
  real,                    intent(in)  :: dt    !< The time step [T ~> s]
  real,                    intent(out) :: kappa_avg(:) !< The time-averaged diffusivity [H Z T-1 ~> m2 s-1]
  real,                    intent(out) :: tke_avg(:) !< The time-averaged TKE [Z2 T-2 ~> m2 s-2]
  real,                    intent(out) :: tke(:) !< The latest estimate of TKE [Z2 T-2 ~> m2 s-2]
  real :: kappa(size(hk)+1), dz(size(hk)) ! The first guess at diffusivity [H Z T-1 ~> m2 s-1], and dz [Z ~> m]
  real, dimension(size(hk)+1) :: N2_i, S2_i, N2_m, S2_m ! Diagnostics that are not used [T-2 ~> s-2]

  kappa(:) = CS%kappa_seed
  dz(:) = hk(:) * fx%GV%H_to_Z
  call kappa_shear_column(kappa, tke, dt, size(hk), f2, pres, hk, dz, uk*hk, vk*hk, Tk*hk, Sk*hk, kappa_avg, &
                          tke_avg, N2_i, S2_i, N2_m, S2_m, tv, CS, fx%GV, fx%US)
end subroutine kernel_column

!> Run Calculate_kappa_shear on horizontally uniform columns and return the interior diffusivity, TKE and
!! viscosity in MKS units.
subroutine run_tracer_driver(fx, CS, tv, hk, uk, vk, Tk, Sk, kappa, tke, kv, psurf)
  type(test_fixture_type), intent(in)    :: fx    !< The model setup
  type(Kappa_shear_CS),    pointer       :: CS    !< The kappa shear control structure
  type(thermo_var_ptrs),   intent(in)    :: tv    !< The thermodynamic state
  real,                    intent(in)    :: hk(:) !< The layer thicknesses [H ~> m or kg m-2]
  real,                    intent(in)    :: uk(:) !< The zonal velocity [L T-1 ~> m s-1]
  real,                    intent(in)    :: vk(:) !< The meridional velocity [L T-1 ~> m s-1]
  real,                    intent(in)    :: Tk(:) !< The temperature [C ~> degC]
  real,                    intent(in)    :: Sk(:) !< The salinity [S ~> ppt]
  real, allocatable,       intent(out)   :: kappa(:,:,:) !< The diffusivity [m2 s-1]
  real, allocatable,       intent(out)   :: tke(:,:,:)   !< The turbulent kinetic energy [m2 s-2]
  real, allocatable,       intent(out)   :: kv(:,:,:)    !< The viscosity [m2 s-1]
  real, optional,          intent(in)    :: psurf !< A uniform surface pressure [R L2 T-2 ~> Pa]
  ! Local variables
  real, allocatable :: u3(:,:,:), v3(:,:,:), h3(:,:,:) ! The 3-d state [various]
  real, allocatable :: kap(:,:,:), tk3(:,:,:), kvi(:,:,:) ! Internal-unit results [various]
  real, pointer :: ps(:,:) ! The surface pressure [R L2 T-2 ~> Pa], or null
  integer :: k, nz

  nz = fx%GV%ke
  call spread_profile(fx, hk, h3) ; call spread_profile(fx, uk, u3) ; call spread_profile(fx, vk, v3)

  allocate(kap(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, nz+1), source=0.0)
  allocate(tk3(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, nz+1), source=0.0)
  allocate(kvi(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, nz+1), source=0.0)
  nullify(ps)
  if (present(psurf)) then
    allocate(ps(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed)) ; ps(:,:) = psurf
  endif
  if (associated(tv%T)) then
    do k=1,nz ; tv%T(:,:,k) = Tk(k) ; tv%S(:,:,k) = Sk(k) ; enddo
  endif
  call Calculate_kappa_shear(u3, v3, h3, tv, ps, kap, tk3, kvi, dt_s*fx%US%s_to_T, fx%G, fx%GV, fx%US, CS)
  allocate(kappa, mold=kap) ; allocate(tke, mold=tk3) ; allocate(kv, mold=kvi) ! These keep the bounds of the grid.
  kappa(:,:,:) = kap(:,:,:) * fx%GV%HZ_T_to_m2_s
  tke(:,:,:) = tk3(:,:,:) * (fx%US%Z_to_m**2 * fx%US%s_to_T**2)
  kv(:,:,:) = kvi(:,:,:) * fx%GV%HZ_T_to_m2_s
  if (associated(ps)) deallocate(ps)
end subroutine run_tracer_driver

!> Check the default values of the parameters, in MKS units, and that the module reports that it is used.
subroutine test_init_defaults(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(Kappa_shear_CS), pointer :: CS ! The kappa shear control structure
  logical :: used ! True if the module is used

  call test_fixture_init(fx, "ks_init_defaults", [character(len=60) :: 'USE_JACKSON_PARAM = True'])
  nullify(CS)
  used = kappa_shear_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS)
  call check(error, used, .true., more="USE_JACKSON_PARAM = True is used")
  call check(error, associated(CS), .true., more="the control structure is allocated")
  call check_real(error, CS%RiNo_crit, 0.25, more="default RINO_CRIT")
  call check_real(error, CS%Shearmix_rate, 0.089, more="default SHEARMIX_RATE")
  call check_real(error, CS%FRi_curvature, -0.97, more="default FRI_CURVATURE")
  call check_real(error, CS%C_N, 0.24, more="default TKE_N_DECAY_CONST")
  call check_real(error, CS%C_S, 0.14, more="default TKE_SHEAR_DECAY_CONST")
  call check_real(error, CS%lambda, 0.82, more="default KAPPA_BUOY_SCALE_COEF")
  call check_real(error, CS%lambda2_N_S, 0.0, more="default KAPPA_N_OVER_S_SCALE_COEF2")
  call check_real(error, CS%lz_rescale, 1.0, more="default LZ_RESCALE")
  call check_real(error, CS%kappa_tol_err, 0.1, more="default KAPPA_SHEAR_TOL_ERR")
  call check_real(error, CS%Prandtl_turb, 1.0, more="default PRANDTL_TURB")
  call check_real(error, CS%kappa_src_max_chg, 10.0, more="default KAPPA_SHEAR_MAX_KAP_SRC_CHG")
  call check_real(error, CS%TKE_bg, 0.0, more="default TKE_BACKGROUND")
  call check_real(error, CS%vel_underflow, 0.0, more="default VEL_UNDERFLOW")
  call check(error, CS%max_RiNo_it, 50, more="default MAX_RINO_IT")
  call check(error, CS%max_KS_it, 13, more="default MAX_KAPPA_SHEAR_IT")
  ! The background diffusivity is the greater of KD (0 here) and 1e-7 m2 s-1, the seed is 1 m2 s-1, and the
  ! truncation value is 1% of the background.
  call check_real(error, CS%kappa_0 * fx%GV%HZ_T_to_m2_s, 1.0e-7, more="default KD_KAPPA_SHEAR_0 [m2 s-1]", &
                  thr=1.0e-15)
  call check_real(error, CS%kappa_seed * fx%GV%HZ_T_to_m2_s, 1.0, more="default KD_SEED_KAPPA_SHEAR [m2 s-1]", &
                  thr=1.0e-12)
  call check_real(error, CS%kappa_trunc * fx%GV%HZ_T_to_m2_s, 1.0e-9, more="default KD_TRUNC_KAPPA_SHEAR [m2 s-1]", &
                  thr=1.0e-17)
  call check(error, CS%nkml, 1, more="mixed layer is not merged when the grid has no mixed layers")
  call check(error, CS%eliminate_massless, .true., more="default KAPPA_SHEAR_ELIM_MASSLESS")
  call check(error, CS%KS_at_vertex, .false., more="default VERTEX_SHEAR")
  call check(error, CS%VS_ThicknessMean, .false., more="default VERTEX_SHEAR_THICKNESS_MEAN")
  call check(error, CS%VS_GeometricMean, .false., more="default VERTEX_SHEAR_GEOMETRIC_MEAN")
  call check(error, CS%dKdQ_iteration_bug, .false., more="default KAPPA_SHEAR_ITER_BUG")
  call check(error, CS%all_layer_TKE_bug, .false., more="default KAPPA_SHEAR_ALL_LAYER_TKE_BUG")
  call check(error, CS%restrictive_tolerance_check, .false., more="default USE_RESTRICTIVE_TOLERANCE_CHECK")
  call check(error, CS%debug, .false., more="default DEBUG")
  call check(error, associated(CS%diag), .true., more="the diagnostic handle is stored")
  deallocate(CS)
  call test_fixture_end(fx)
end subroutine test_init_defaults

!> Without USE_JACKSON_PARAM the init function returns false, after reading the parameters but without
!! registering diagnostics.
subroutine test_init_unused(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(Kappa_shear_CS), pointer :: CS ! The kappa shear control structure
  logical :: used ! True if the module is used

  call test_fixture_init(fx, "ks_init_unused", [character(len=60) :: 'USE_JACKSON_PARAM = False', &
                                                'RINO_CRIT = 0.3'])
  nullify(CS)
  used = kappa_shear_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS)
  call check(error, used, .false., more="USE_JACKSON_PARAM = False is not used")
  call check(error, associated(CS), .true., more="the control structure is allocated even if unused")
  call check_real(error, CS%RiNo_crit, 0.3, more="parameters are still read when unused")
  call check(error, associated(CS%diag), .false., more="the diagnostic handle is not stored when unused")
  call check(error, CS%id_Kd_shear <= 0, .true., more="no diagnostics are registered when unused")
  deallocate(CS)
  call test_fixture_end(fx)
end subroutine test_init_unused

!> Every parameter that is set in the parameter file is read, with the scaling of its units.
subroutine test_init_overrides(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(Kappa_shear_CS), pointer :: CS ! The kappa shear control structure
  logical :: used ! True if the module is used

  call test_fixture_init(fx, "ks_init_overrides", [character(len=60) :: &
      'USE_JACKSON_PARAM = True', 'VERTEX_SHEAR = True', 'VERTEX_SHEAR_VISCOSITY_BUG = True', &
      'VERTEX_SHEAR_OBC_BUG = False', 'VERTEX_SHEAR_GEOMETRIC_MEAN = True', &
      'VERTEX_SHEAR_THICKNESS_MEAN = True', 'VERTEX_SHEAR_GEOMETRIC_MEAN_KDMIN = 2.0e-6', &
      'RINO_CRIT = 0.35', 'SHEARMIX_RATE = 0.085', 'MAX_RINO_IT = 20', 'KD_KAPPA_SHEAR_0 = 3.0e-7', &
      'KD_SEED_KAPPA_SHEAR = 0.5', 'KD_TRUNC_KAPPA_SHEAR = 2.0e-9', 'FRI_CURVATURE = -0.9', &
      'TKE_N_DECAY_CONST = 0.26', 'TKE_SHEAR_DECAY_CONST = 0.13', 'KAPPA_BUOY_SCALE_COEF = 0.85', &
      'KAPPA_N_OVER_S_SCALE_COEF2 = 0.5', 'LZ_RESCALE = 0.7', 'KAPPA_SHEAR_TOL_ERR = 0.01', &
      'TKE_BACKGROUND = 1.0e-9', 'KAPPA_SHEAR_ELIM_MASSLESS = False', 'MAX_KAPPA_SHEAR_IT = 7', &
      'PRANDTL_TURB = 2.5', 'VEL_UNDERFLOW = 1.0e-20', 'KAPPA_SHEAR_MAX_KAP_SRC_CHG = 5.0', &
      'DEBUG_KAPPA_SHEAR = True', 'KAPPA_SHEAR_VERTEX_PSURF_BUG = True', 'KAPPA_SHEAR_ITER_BUG = True', &
      'KAPPA_SHEAR_ALL_LAYER_TKE_BUG = True', 'USE_RESTRICTIVE_TOLERANCE_CHECK = True'])
  nullify(CS)
  used = kappa_shear_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS)
  call check(error, used, .true., more="the module is used")
  call check(error, CS%KS_at_vertex, .true., more="VERTEX_SHEAR")
  call check(error, CS%VS_viscosity_bug, .true., more="VERTEX_SHEAR_VISCOSITY_BUG")
  call check(error, CS%vertex_shear_OBC_bug, .false., more="VERTEX_SHEAR_OBC_BUG")
  call check(error, CS%VS_GeometricMean, .true., more="VERTEX_SHEAR_GEOMETRIC_MEAN")
  call check(error, CS%VS_ThicknessMean, .true., more="VERTEX_SHEAR_THICKNESS_MEAN")
  call check_real(error, CS%VS_GeoMean_Kdmin * fx%GV%HZ_T_to_m2_s, 2.0e-6, more="KDMIN [m2 s-1]", thr=1.0e-15)
  call check_real(error, CS%RiNo_crit, 0.35, more="RINO_CRIT")
  call check_real(error, CS%Shearmix_rate, 0.085, more="SHEARMIX_RATE")
  call check(error, CS%max_RiNo_it, 20, more="MAX_RINO_IT")
  call check_real(error, CS%kappa_0 * fx%GV%HZ_T_to_m2_s, 3.0e-7, more="KD_KAPPA_SHEAR_0 [m2 s-1]", thr=1.0e-15)
  call check_real(error, CS%kappa_seed * fx%GV%HZ_T_to_m2_s, 0.5, more="KD_SEED_KAPPA_SHEAR [m2 s-1]", thr=1.0e-12)
  call check_real(error, CS%kappa_trunc * fx%GV%HZ_T_to_m2_s, 2.0e-9, more="KD_TRUNC_KAPPA_SHEAR [m2 s-1]", &
                  thr=1.0e-17)
  call check_real(error, CS%FRi_curvature, -0.9, more="FRI_CURVATURE")
  call check_real(error, CS%C_N, 0.26, more="TKE_N_DECAY_CONST")
  call check_real(error, CS%C_S, 0.13, more="TKE_SHEAR_DECAY_CONST")
  call check_real(error, CS%lambda, 0.85, more="KAPPA_BUOY_SCALE_COEF")
  call check_real(error, CS%lambda2_N_S, 0.5, more="KAPPA_N_OVER_S_SCALE_COEF2")
  call check_real(error, CS%lz_rescale, 0.7, more="LZ_RESCALE")
  call check_real(error, CS%kappa_tol_err, 0.01, more="KAPPA_SHEAR_TOL_ERR")
  call check_real(error, CS%TKE_bg * (fx%US%Z_to_m**2 * fx%US%s_to_T**2), 1.0e-9, more="TKE_BACKGROUND [m2 s-2]", &
                  thr=1.0e-18)
  call check(error, CS%eliminate_massless, .false., more="KAPPA_SHEAR_ELIM_MASSLESS")
  call check(error, CS%max_KS_it, 7, more="MAX_KAPPA_SHEAR_IT")
  call check_real(error, CS%Prandtl_turb, 2.5, more="PRANDTL_TURB")
  call check_real(error, CS%vel_underflow * fx%US%L_T_to_m_s, 1.0e-20, more="VEL_UNDERFLOW [m s-1]", thr=1.0e-29)
  call check_real(error, CS%kappa_src_max_chg, 5.0, more="KAPPA_SHEAR_MAX_KAP_SRC_CHG")
  call check(error, CS%debug, .true., more="DEBUG_KAPPA_SHEAR turns on debugging")
  call check(error, CS%psurf_bug, .true., more="KAPPA_SHEAR_VERTEX_PSURF_BUG")
  call check(error, CS%dKdQ_iteration_bug, .true., more="KAPPA_SHEAR_ITER_BUG")
  call check(error, CS%all_layer_TKE_bug, .true., more="KAPPA_SHEAR_ALL_LAYER_TKE_BUG")
  call check(error, CS%restrictive_tolerance_check, .true., more="USE_RESTRICTIVE_TOLERANCE_CHECK")
  deallocate(CS)
  call test_fixture_end(fx)
end subroutine test_init_overrides

!> The default background diffusivity is the greater of KD and 1e-7 m2 s-1, and the default truncation
!! value is 1% of the background diffusivity that is set.
subroutine test_init_kd_defaults(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(Kappa_shear_CS), pointer :: CS ! The kappa shear control structure
  logical :: used ! True if the module is used

  call test_fixture_init(fx, "ks_init_kd", [character(len=60) :: 'USE_JACKSON_PARAM = True', 'KD = 2.0e-5'])
  nullify(CS)
  used = kappa_shear_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS)
  call check_real(error, CS%kappa_0 * fx%GV%HZ_T_to_m2_s, 2.0e-5, more="KD larger than 1e-7 sets the default", &
                  thr=1.0e-13)
  call check_real(error, CS%kappa_trunc * fx%GV%HZ_T_to_m2_s, 2.0e-7, more="truncation is 1% of the background", &
                  thr=1.0e-15)
  deallocate(CS)
  call test_fixture_end(fx)
end subroutine test_init_kd_defaults

!> The query functions read USE_JACKSON_PARAM and VERTEX_SHEAR, and vertex shear is only reported if the
!! scheme is used.
subroutine test_is_used(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup

  call test_fixture_init(fx, "ks_used_none")
  call check(error, kappa_shear_is_used(fx%PF), .false., more="is_used by default")
  call check(error, kappa_shear_at_vertex(fx%PF), .false., more="at_vertex by default")
  call test_fixture_end(fx)

  call test_fixture_init(fx, "ks_used_tracer", [character(len=60) :: 'USE_JACKSON_PARAM = True'])
  call check(error, kappa_shear_is_used(fx%PF), .true., more="is_used with USE_JACKSON_PARAM")
  call check(error, kappa_shear_at_vertex(fx%PF), .false., more="at_vertex without VERTEX_SHEAR")
  call test_fixture_end(fx)

  call test_fixture_init(fx, "ks_used_vertex", [character(len=60) :: 'USE_JACKSON_PARAM = True', &
                                                'VERTEX_SHEAR = True'])
  call check(error, kappa_shear_is_used(fx%PF), .true., more="is_used with vertex shear")
  call check(error, kappa_shear_at_vertex(fx%PF), .true., more="at_vertex with VERTEX_SHEAR")
  call test_fixture_end(fx)

  call test_fixture_init(fx, "ks_used_vertex_off", [character(len=60) :: 'USE_JACKSON_PARAM = False', &
                                                    'VERTEX_SHEAR = True'])
  call check(error, kappa_shear_is_used(fx%PF), .false., more="is_used with USE_JACKSON_PARAM = False")
  call check(error, kappa_shear_at_vertex(fx%PF), .false., more="VERTEX_SHEAR is ignored if the scheme is off")
  call test_fixture_end(fx)
end subroutine test_is_used

!> Every interior column of a horizontally uniform state has the diffusivity, TKE and viscosity that the
!! column kernel gives, with the Coriolis parameter of that column, and the diffusivity is zero at the
!! surface and bottom interfaces.  The columns in a row are identical.
subroutine test_driver_vs_kernel(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(Kappa_shear_CS), pointer :: CS ! The kappa shear control structure
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable, target :: T3(:,:,:), S3(:,:,:) ! Temperature and salinity that tv points to [various]
  real, allocatable :: kappa(:,:,:), tke(:,:,:), kv(:,:,:) ! Results [various]
  real, allocatable :: hk(:), uk(:), vk(:), Tk(:), Sk(:), kexp(:), texp(:), tlast(:) ! Profiles and expected
  integer :: i, j, nz

  call test_fixture_init(fx, "ks_driver_kernel", [character(len=60) :: eos_lines, 'USE_JACKSON_PARAM = True'])
  call set_up_state(fx, CS, EOS, tv, T3, S3)
  nz = fx%GV%ke
  allocate(hk(nz), uk(nz), vk(nz), Tk(nz), Sk(nz), kexp(nz+1), texp(nz+1), tlast(nz+1))
  ! Ri = N2 / S2 = 0.05, which mixes
  call set_profile(fx, 10.0, 0.02, 0.05 * 0.02**2, hk, uk, vk, Tk, Sk)
  call run_tracer_driver(fx, CS, tv, hk, uk, vk, Tk, Sk, kappa, tke, kv)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call kernel_column(fx, CS, tv, hk, uk, vk, Tk, Sk, f2_tracer(fx, i, j) , 0.0, dt_s*fx%US%s_to_T, kexp, texp, tlast)
    call check_real_array(error, kappa(i,j,:), kexp * fx%GV%HZ_T_to_m2_s, thr=1.0e-12, &
                          more="diffusivity of column "//to_string(i)//","//to_string(j)//" matches the kernel")
    call check_real_array(error, tke(i,j,:), texp * (fx%US%Z_to_m**2 * fx%US%s_to_T**2), thr=1.0e-14, &
                          more="TKE of column "//to_string(i)//","//to_string(j)//" matches the kernel")
    call check_real_array(error, kv(i,j,:), kappa(i,j,:), thr=0.0, &
                          more="viscosity is the diffusivity for a Prandtl number of 1")
    call check_real(error, kappa(i,j,1), 0.0, more="no diffusivity at the surface", thr=0.0)
    call check_real(error, kappa(i,j,nz+1), 0.0, more="no diffusivity at the bottom", thr=0.0)
    call check(error, all(kappa(i,j,2:nz) > 0.0), .true., more="interior diffusivity is positive for Ri = 0.05")
  enddo ; enddo
  ! The only horizontal dependence is through the Coriolis parameter, so the columns in a row are the same.
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc+1,fx%G%iec
    call check_real_array(error, kappa(i,j,:), kappa(fx%G%isc,j,:), thr=0.0, &
                          more="columns of row "//to_string(j)//" are identical")
  enddo ; enddo
  deallocate(CS) ; call test_fixture_end(fx)
end subroutine test_driver_vs_kernel

!> The surface pressure is passed to the column kernel, and with a linear incompressible equation of state it
!! does not change the answer.
subroutine test_driver_psurf(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(Kappa_shear_CS), pointer :: CS ! The kappa shear control structure
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable, target :: T3(:,:,:), S3(:,:,:) ! Temperature and salinity that tv points to [various]
  real, allocatable :: kappa(:,:,:), tke(:,:,:), kv(:,:,:) ! Results [various]
  real, allocatable :: k_ps(:,:,:), t_ps(:,:,:), kv_ps(:,:,:) ! Results with a surface pressure
  real, allocatable :: hk(:), uk(:), vk(:), Tk(:), Sk(:) ! The profiles
  integer :: nz

  call test_fixture_init(fx, "ks_driver_psurf", [character(len=60) :: eos_lines, 'USE_JACKSON_PARAM = True'])
  call set_up_state(fx, CS, EOS, tv, T3, S3)
  nz = fx%GV%ke
  allocate(hk(nz), uk(nz), vk(nz), Tk(nz), Sk(nz))
  call set_profile(fx, 10.0, 0.02, 0.05 * 0.02**2, hk, uk, vk, Tk, Sk)
  call run_tracer_driver(fx, CS, tv, hk, uk, vk, Tk, Sk, kappa, tke, kv)
  call run_tracer_driver(fx, CS, tv, hk, uk, vk, Tk, Sk, k_ps, t_ps, kv_ps, psurf=1.0e5*fx%US%Pa_to_RL2_T2)
  call check_real_array(error, k_ps(fx%G%isc,fx%G%jsc,:), kappa(fx%G%isc,fx%G%jsc,:), thr=1.0e-15, &
                        more="surface pressure does not change a linear incompressible EOS answer")
  call check_real_array(error, t_ps(fx%G%isc,fx%G%jsc,:), tke(fx%G%isc,fx%G%jsc,:), thr=1.0e-18, &
                        more="surface pressure does not change TKE with a linear EOS")
  deallocate(CS) ; call test_fixture_end(fx)
end subroutine test_driver_psurf

!> Mixing occurs at every interior interface for Richardson numbers below the critical value of 0.25 and
!! not at all above it or without shear, whether through the stratification or the shear that is set.
subroutine test_driver_regimes(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(Kappa_shear_CS), pointer :: CS ! The kappa shear control structure
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable, target :: T3(:,:,:), S3(:,:,:) ! Temperature and salinity that tv points to [various]
  real, allocatable :: kappa(:,:,:), tke(:,:,:), kv(:,:,:) ! Results [various]
  real, allocatable :: hk(:), uk(:), vk(:), Tk(:), Sk(:) ! The profiles
  real :: Ri_set(5) ! Richardson numbers of the profiles [nondim]
  real :: shear ! The vertical shear [s-1]
  integer :: n, nz, i, j

  call test_fixture_init(fx, "ks_driver_regimes", [character(len=60) :: eos_lines, 'USE_JACKSON_PARAM = True'])
  call set_up_state(fx, CS, EOS, tv, T3, S3)
  nz = fx%GV%ke
  allocate(hk(nz), uk(nz), vk(nz), Tk(nz), Sk(nz))
  shear = 0.02
  Ri_set = [0.01, 0.1, 0.3, 1.0, 100.0]
  do n=1,5
    call set_profile(fx, 10.0, shear, Ri_set(n) * shear**2, hk, uk, vk, Tk, Sk)
    call run_tracer_driver(fx, CS, tv, hk, uk, vk, Tk, Sk, kappa, tke, kv)
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      if (Ri_set(n) < 0.25) then
        call check(error, all(kappa(i,j,2:nz) > 1.0e-6), .true., &
                   more="mixing at all interior interfaces for Ri = "//to_string(Ri_set(n)))
      else
        call check_real_array(error, kappa(i,j,:), spread(0.0, 1, nz+1), thr=0.0, &
                              more="no mixing for Ri = "//to_string(Ri_set(n)))
      endif
    enddo ; enddo
  enddo

  ! A stable stratification with no shear at all gives no mixing and TKE at its floor of 1e-20 m2 s-2.
  call set_profile(fx, 10.0, 0.0, 1.0e-5, hk, uk, vk, Tk, Sk)
  call run_tracer_driver(fx, CS, tv, hk, uk, vk, Tk, Sk, kappa, tke, kv)
  call check_real_array(error, kappa(fx%G%isc,fx%G%jsc,:), spread(0.0, 1, nz+1), thr=0.0, more="no shear, no mixing")
  call check_real_array(error, tke(fx%G%isc,fx%G%jsc,:), spread(1.0e-20, 1, nz+1), thr=1.0e-30, &
                        more="no shear leaves the TKE at its floor")
  deallocate(CS) ; call test_fixture_end(fx)
end subroutine test_driver_regimes

!> Run the tracer-point driver and check each interior column against the column kernel with the same control
!! structure: the diffusivity, the TKE (the time average, or the latest estimate if the bug flag asks for it)
!! and the viscosity, which is the Prandtl number times the diffusivity.
subroutine check_driver_vs_kernel(error, fx, CS, tv, hk, uk, vk, Tk, Sk, label, psurf)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures
  type(test_fixture_type), intent(in)  :: fx    !< The model setup
  type(Kappa_shear_CS),    pointer     :: CS    !< The kappa shear control structure
  type(thermo_var_ptrs),   intent(in)  :: tv    !< The thermodynamic state
  real,                    intent(in)  :: hk(:) !< The layer thicknesses [H ~> m or kg m-2]
  real,                    intent(in)  :: uk(:) !< The zonal velocity [L T-1 ~> m s-1]
  real,                    intent(in)  :: vk(:) !< The meridional velocity [L T-1 ~> m s-1]
  real,                    intent(in)  :: Tk(:) !< The temperature [C ~> degC]
  real,                    intent(in)  :: Sk(:) !< The salinity [S ~> ppt]
  character(len=*),        intent(in)  :: label !< Context for any failure
  real, optional,          intent(in)  :: psurf !< A uniform surface pressure [R L2 T-2 ~> Pa]
  real, allocatable :: kappa(:,:,:), tke(:,:,:), kv(:,:,:) ! Results from the driver [m2 s-1], [m2 s-2], [m2 s-1]
  real :: kexp(size(hk)+1), texp(size(hk)+1), tlast(size(hk)+1) ! Kernel results [H Z T-1], [Z2 T-2], [Z2 T-2]
  real :: pres ! The surface pressure [R L2 T-2 ~> Pa]
  integer :: i, j

  pres = 0.0 ; if (present(psurf)) pres = psurf
  call run_tracer_driver(fx, CS, tv, hk, uk, vk, Tk, Sk, kappa, tke, kv, psurf)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call kernel_column(fx, CS, tv, hk, uk, vk, Tk, Sk, f2_tracer(fx, i, j), pres, dt_s*fx%US%s_to_T, &
                       kexp, texp, tlast)
    if (CS%all_layer_TKE_bug) texp(:) = tlast(:)
    call check_real_array(error, kappa(i,j,:), kexp * fx%GV%HZ_T_to_m2_s, thr=1.0e-12, &
                          more=label//": diffusivity of column "//to_string(i)//","//to_string(j))
    call check_real_array(error, tke(i,j,:), texp * (fx%US%Z_to_m**2 * fx%US%s_to_T**2), thr=1.0e-14, &
                          more=label//": TKE of column "//to_string(i)//","//to_string(j))
    call check_real_array(error, kv(i,j,:), CS%Prandtl_turb * kappa(i,j,:), thr=1.0e-12, &
                          more=label//": viscosity is Prandtl times diffusivity")
  enddo ; enddo
end subroutine check_driver_vs_kernel

!> The diffusivities of a sheared column, with Ri = 0.05, in MKS units do not depend on the units that the
!! model uses (the rescaled driver of this suite runs the same test), and are checked against the values that
!! the model gives in the unscaled case.  The reference values were taken from the unrescaled run and are
!! checked to a relative tolerance of 1e-6, far below the 10% tolerance of the iteration, so that a change
!! in the algorithm or in the units that it works in is detected.
subroutine test_driver_reference(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(Kappa_shear_CS), pointer :: CS ! The kappa shear control structure
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable, target :: T3(:,:,:), S3(:,:,:) ! Temperature and salinity that tv points to [various]
  real, allocatable :: kappa(:,:,:), tke(:,:,:), kv(:,:,:) ! Results [various]
  real, allocatable :: hk(:), uk(:), vk(:), Tk(:), Sk(:) ! The profiles
  real, parameter :: kappa_ref(6) = [0.0, 0.145234451254086, 0.235188604772040, 0.235188416875952, &
                                     0.145233818771662, 0.0] !< The reference diffusivity [m2 s-1]
  real, parameter :: tke_ref(6) = [1.0e-20, 1.656850877285438e-2, 2.226834983745093e-2, 2.226832007561131e-2, &
                                   1.656838795352566e-2, 1.0e-20] !< The reference TKE [m2 s-2]
  integer :: nz

  call test_fixture_init(fx, "ks_driver_reference", [character(len=60) :: eos_lines, 'USE_JACKSON_PARAM = True'])
  call set_up_state(fx, CS, EOS, tv, T3, S3)
  nz = fx%GV%ke
  allocate(hk(nz), uk(nz), vk(nz), Tk(nz), Sk(nz))
  call set_profile(fx, 10.0, 0.02, 0.05 * 0.02**2, hk, uk, vk, Tk, Sk)
  call run_tracer_driver(fx, CS, tv, hk, uk, vk, Tk, Sk, kappa, tke, kv)
  call check_real_array(error, kappa(fx%G%isc,fx%G%jsc,:), kappa_ref, thr=1.0e-7, more="reference diffusivity [m2 s-1]")
  call check_real_array(error, tke(fx%G%isc,fx%G%jsc,:), tke_ref, thr=1.0e-9, more="reference TKE [m2 s-2]")
  ! The Coriolis parameter is the only difference between rows, and it is too small to matter at this precision.
  call check_real_array(error, kappa(fx%G%isc,fx%G%jec,:), kappa_ref, thr=1.0e-7, more="reference, northern row")
  deallocate(CS) ; call test_fixture_end(fx)
end subroutine test_driver_reference

!> Only the magnitude of the velocity difference matters, so a shear in v, or a reversed shear, gives the same
!! diffusivity as the same shear in u.
subroutine test_driver_swap_uv(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(Kappa_shear_CS), pointer :: CS ! The kappa shear control structure
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable, target :: T3(:,:,:), S3(:,:,:) ! Temperature and salinity that tv points to [various]
  real, allocatable :: kappa(:,:,:), tke(:,:,:), kv(:,:,:) ! Results [various]
  real, allocatable :: k_swap(:,:,:), t_swap(:,:,:), kv_swap(:,:,:) ! Results with the velocities changed
  real, allocatable :: hk(:), uk(:), vk(:), Tk(:), Sk(:) ! The profiles
  integer :: nz, i, j

  call test_fixture_init(fx, "ks_driver_swap", [character(len=60) :: eos_lines, 'USE_JACKSON_PARAM = True'])
  call set_up_state(fx, CS, EOS, tv, T3, S3)
  nz = fx%GV%ke
  allocate(hk(nz), uk(nz), vk(nz), Tk(nz), Sk(nz))
  call set_profile(fx, 10.0, 0.02, 0.05 * 0.02**2, hk, uk, vk, Tk, Sk)
  call run_tracer_driver(fx, CS, tv, hk, uk, vk, Tk, Sk, kappa, tke, kv)
  call run_tracer_driver(fx, CS, tv, hk, vk, uk, Tk, Sk, k_swap, t_swap, kv_swap)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real_array(error, k_swap(i,j,:), kappa(i,j,:), thr=1.0e-12, more="swapping u and v, diffusivity")
    call check_real_array(error, t_swap(i,j,:), tke(i,j,:), thr=1.0e-14, more="swapping u and v, TKE")
  enddo ; enddo
  call run_tracer_driver(fx, CS, tv, hk, -uk, vk, Tk, Sk, k_swap, t_swap, kv_swap)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real_array(error, k_swap(i,j,:), kappa(i,j,:), thr=1.0e-12, more="reversing u, diffusivity")
  enddo ; enddo
  ! Moving the whole column at a constant velocity changes nothing, because only the shear matters
  call run_tracer_driver(fx, CS, tv, hk, uk + 2.0*fx%US%m_s_to_L_T, vk, Tk, Sk, k_swap, t_swap, kv_swap)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real_array(error, k_swap(i,j,2:nz), kappa(i,j,2:nz), thr=1.0e-4*maxval(kappa(i,j,:)), &
                          more="adding a uniform velocity, interior diffusivity")
  enddo ; enddo
  deallocate(CS) ; call test_fixture_end(fx)
end subroutine test_driver_swap_uv

!> Parameter options that the driver passes through to the column kernel give the kernel's results.
subroutine test_driver_options(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(Kappa_shear_CS), pointer :: CS ! The kappa shear control structure
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable, target :: T3(:,:,:), S3(:,:,:) ! Temperature and salinity that tv points to [various]
  real, allocatable :: hk(:), uk(:), vk(:), Tk(:), Sk(:) ! The profiles
  integer :: nz

  call test_fixture_init(fx, "ks_driver_prandtl", [character(len=60) :: eos_lines, 'USE_JACKSON_PARAM = True', &
                                                   'PRANDTL_TURB = 2.5'])
  call set_up_state(fx, CS, EOS, tv, T3, S3)
  nz = fx%GV%ke
  allocate(hk(nz), uk(nz), vk(nz), Tk(nz), Sk(nz))
  call set_profile(fx, 10.0, 0.02, 0.05 * 0.02**2, hk, uk, vk, Tk, Sk)
  call check_driver_vs_kernel(error, fx, CS, tv, hk, uk, vk, Tk, Sk, "Prandtl number 2.5")
  deallocate(CS) ; call test_fixture_end(fx)

  call test_fixture_init(fx, "ks_driver_tke_bug", [character(len=60) :: eos_lines, 'USE_JACKSON_PARAM = True', &
                                                   'KAPPA_SHEAR_ALL_LAYER_TKE_BUG = True'])
  call set_up_state(fx, CS, EOS, tv, T3, S3)
  call check_driver_vs_kernel(error, fx, CS, tv, hk, uk, vk, Tk, Sk, "latest TKE estimate")
  deallocate(CS) ; call test_fixture_end(fx)

  call test_fixture_init(fx, "ks_driver_iter_bug", [character(len=60) :: eos_lines, 'USE_JACKSON_PARAM = True', &
                                                    'KAPPA_SHEAR_ITER_BUG = True', &
                                                    'USE_RESTRICTIVE_TOLERANCE_CHECK = True', 'LZ_RESCALE = 0.5'])
  call set_up_state(fx, CS, EOS, tv, T3, S3)
  call check_driver_vs_kernel(error, fx, CS, tv, hk, uk, vk, Tk, Sk, "iteration bug, restrictive tolerance")
  deallocate(CS) ; call test_fixture_end(fx)

  ! Without merging, a column in which no layer is massless is the same as with merging.
  call test_fixture_init(fx, "ks_driver_no_merge", [character(len=60) :: eos_lines, 'USE_JACKSON_PARAM = True', &
                                                    'KAPPA_SHEAR_ELIM_MASSLESS = False'])
  call set_up_state(fx, CS, EOS, tv, T3, S3)
  call check(error, CS%eliminate_massless, .false., more="massless layers are not merged")
  call check_driver_vs_kernel(error, fx, CS, tv, hk, uk, vk, Tk, Sk, "no merging of massless layers")
  deallocate(CS) ; call test_fixture_end(fx)
end subroutine test_driver_options

!> Layers with no mass are merged with their neighbors, and their interfaces take the values of the merged
!! column, whose result is that of the column kernel on the layers that have mass.  The velocity and
!! temperature in a massless layer do not matter.
subroutine test_driver_massless(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(Kappa_shear_CS), pointer :: CS ! The kappa shear control structure
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable, target :: T3(:,:,:), S3(:,:,:) ! Temperature and salinity that tv points to [various]
  real, allocatable :: kappa(:,:,:), tke(:,:,:), kv(:,:,:) ! Results [various]
  real, allocatable :: hk(:), uk(:), vk(:), Tk(:), Sk(:) ! The profiles
  real :: kexp(4+1), texp(4+1), tlast(4+1) ! The kernel result for the four layers with mass [various]
  integer :: m_set(2) ! The index of the massless layer
  integer :: n, m, K, i, j, nz, iK(6)
  real :: kfull(6), tfull(6) ! The expected values at all interfaces [m2 s-1], [m2 s-2]
  logical :: keep(5)

  call test_fixture_init(fx, "ks_driver_massless", [character(len=60) :: eos_lines, 'USE_JACKSON_PARAM = True'])
  call set_up_state(fx, CS, EOS, tv, T3, S3)
  nz = fx%GV%ke
  allocate(hk(nz), uk(nz), vk(nz), Tk(nz), Sk(nz))
  m_set = [3, 5]
  do n=1,2
    m = m_set(n)
    call set_profile(fx, 10.0, 0.02, 0.05 * 0.02**2, hk, uk, vk, Tk, Sk)
    keep(:) = .true. ; keep(m) = .false.
    ! The massless layer has no thickness and implausible properties.
    hk(m) = 0.0 ; uk(m) = 7.0 * fx%US%m_s_to_L_T ; Tk(m) = 50.0 * fx%US%degC_to_C
    call run_tracer_driver(fx, CS, tv, hk, uk, vk, Tk, Sk, kappa, tke, kv)
    do K=1,nz+1 ; iK(K) = K ; if (K > m) iK(K) = K-1 ; enddo
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      call kernel_column(fx, CS, tv, pack(hk, keep), pack(uk, keep), pack(vk, keep), pack(Tk, keep), pack(Sk, keep), &
                         f2_tracer(fx, i, j), 0.0, dt_s*fx%US%s_to_T, kexp, texp, tlast)
      kfull(:) = kexp(iK(:)) * fx%GV%HZ_T_to_m2_s
      tfull(:) = texp(iK(:)) * (fx%US%Z_to_m**2 * fx%US%s_to_T**2)
      call check_real_array(error, kappa(i,j,:), kfull, thr=1.0e-12, &
                            more="diffusivity with massless layer "//to_string(m))
      call check_real_array(error, tke(i,j,:), tfull, thr=1.0e-14, more="TKE with massless layer "//to_string(m))
    enddo ; enddo
    ! The two interfaces on either side of the massless layer have the value of the merged column
    call check_real(error, kappa(fx%G%isc,fx%G%jsc,m), kappa(fx%G%isc,fx%G%jsc,m+1), thr=1.0e-14, &
                    more="interfaces of the massless layer "//to_string(m)//" are the same")
  enddo
  deallocate(CS) ; call test_fixture_end(fx)
end subroutine test_driver_massless

!> A land point has no diffusivity, TKE or viscosity, and the ocean points are not affected by it.
subroutine test_driver_land(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(Kappa_shear_CS), pointer :: CS ! The kappa shear control structure
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable, target :: T3(:,:,:), S3(:,:,:) ! Temperature and salinity that tv points to [various]
  real, allocatable :: kappa(:,:,:), tke(:,:,:), kv(:,:,:) ! Results [various]
  real, allocatable :: k_ocean(:,:,:), t_ocean(:,:,:), kv_ocean(:,:,:) ! Results with no land
  real, allocatable :: hk(:), uk(:), vk(:), Tk(:), Sk(:) ! The profiles
  integer :: nz, i, j, il, jl

  call test_fixture_init(fx, "ks_driver_land", [character(len=60) :: eos_lines, 'USE_JACKSON_PARAM = True'])
  call set_up_state(fx, CS, EOS, tv, T3, S3)
  nz = fx%GV%ke
  allocate(hk(nz), uk(nz), vk(nz), Tk(nz), Sk(nz))
  call set_profile(fx, 10.0, 0.02, 0.05 * 0.02**2, hk, uk, vk, Tk, Sk)
  call run_tracer_driver(fx, CS, tv, hk, uk, vk, Tk, Sk, k_ocean, t_ocean, kv_ocean)
  il = fx%G%isc + 1 ; jl = fx%G%jsc + 1
  fx%G%mask2dT(il,jl) = 0.0
  call run_tracer_driver(fx, CS, tv, hk, uk, vk, Tk, Sk, kappa, tke, kv)
  fx%G%mask2dT(il,jl) = 1.0 ! Restore the shared grid
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    if ((i == il) .and. (j == jl)) then
      call check_real_array(error, kappa(i,j,:), spread(0.0, 1, nz+1), thr=0.0, more="no diffusivity on land")
      call check_real_array(error, tke(i,j,:), spread(0.0, 1, nz+1), thr=0.0, more="no TKE on land")
      call check_real_array(error, kv(i,j,:), spread(0.0, 1, nz+1), thr=0.0, more="no viscosity on land")
    else
      call check_real_array(error, kappa(i,j,:), k_ocean(i,j,:), thr=0.0, more="ocean diffusivity beside land")
    endif
  enddo ; enddo
  deallocate(CS) ; call test_fixture_end(fx)
end subroutine test_driver_land

!> With the debugging parameter on, checksums are written but the results are the same.
subroutine test_driver_debug(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(Kappa_shear_CS), pointer :: CS ! The kappa shear control structure
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable, target :: T3(:,:,:), S3(:,:,:) ! Temperature and salinity that tv points to [various]
  real, allocatable :: kappa(:,:,:), tke(:,:,:), kv(:,:,:) ! Results [various]
  real, allocatable :: k_dbg(:,:,:), t_dbg(:,:,:), kv_dbg(:,:,:) ! Results with debugging
  real, allocatable :: hk(:), uk(:), vk(:), Tk(:), Sk(:) ! The profiles
  integer :: nz, i, j

  call test_fixture_init(fx, "ks_driver_nodebug", [character(len=60) :: eos_lines, 'USE_JACKSON_PARAM = True'])
  call set_up_state(fx, CS, EOS, tv, T3, S3)
  nz = fx%GV%ke
  allocate(hk(nz), uk(nz), vk(nz), Tk(nz), Sk(nz))
  call set_profile(fx, 10.0, 0.02, 0.05 * 0.02**2, hk, uk, vk, Tk, Sk)
  call run_tracer_driver(fx, CS, tv, hk, uk, vk, Tk, Sk, kappa, tke, kv)
  deallocate(CS) ; call test_fixture_end(fx)
  call test_fixture_init(fx, "ks_driver_debug", [character(len=60) :: eos_lines, 'USE_JACKSON_PARAM = True', &
                                                 'DEBUG_KAPPA_SHEAR = True'])
  call set_up_state(fx, CS, EOS, tv, T3, S3)
  call check(error, CS%debug, .true., more="debugging is on")
  call run_tracer_driver(fx, CS, tv, hk, uk, vk, Tk, Sk, k_dbg, t_dbg, kv_dbg)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real_array(error, k_dbg(i,j,:), kappa(i,j,:), thr=0.0, more="debugging does not change diffusivity")
    call check_real_array(error, t_dbg(i,j,:), tke(i,j,:), thr=0.0, more="debugging does not change TKE")
  enddo ; enddo
  deallocate(CS) ; call test_fixture_end(fx)
end subroutine test_driver_debug

!> Run Calc_kappa_shear_vertex on horizontally uniform columns, with the diffusivity at tracer points, and the
!! TKE and viscosity at vertices, returned in MKS units.
subroutine run_vertex_driver(fx, CS, tv, hk, uk, vk, Tk, Sk, kappa, tke, kv, psurf)
  type(test_fixture_type), intent(in)    :: fx    !< The model setup
  type(Kappa_shear_CS),    pointer       :: CS    !< The kappa shear control structure
  type(thermo_var_ptrs),   intent(in)    :: tv    !< The thermodynamic state
  real,                    intent(in)    :: hk(:) !< The layer thicknesses [H ~> m or kg m-2]
  real,                    intent(in)    :: uk(:) !< The zonal velocity [L T-1 ~> m s-1]
  real,                    intent(in)    :: vk(:) !< The meridional velocity [L T-1 ~> m s-1]
  real,                    intent(in)    :: Tk(:) !< The temperature [C ~> degC]
  real,                    intent(in)    :: Sk(:) !< The salinity [S ~> ppt]
  real, allocatable,       intent(out)   :: kappa(:,:,:) !< The diffusivity at tracer points [m2 s-1]
  real, allocatable,       intent(out)   :: tke(:,:,:)   !< The turbulent kinetic energy at vertices [m2 s-2]
  real, allocatable,       intent(out)   :: kv(:,:,:)    !< The viscosity at vertices [m2 s-1]
  real, optional,          intent(in)    :: psurf !< A uniform surface pressure [R L2 T-2 ~> Pa]
  ! Local variables
  real, allocatable :: u3(:,:,:), v3(:,:,:), h3(:,:,:), T3(:,:,:), S3(:,:,:) ! The 3-d state [various]
  real, allocatable :: kap(:,:,:), tk3(:,:,:), kvi(:,:,:) ! Internal-unit results [various]
  real, pointer :: ps(:,:) ! The surface pressure [R L2 T-2 ~> Pa], or null
  integer :: k, nz

  nz = fx%GV%ke
  call spread_profile(fx, hk, h3) ; call spread_profile(fx, Tk, T3) ; call spread_profile(fx, Sk, S3)
  allocate(u3(fx%G%IsdB:fx%G%IedB, fx%G%jsd:fx%G%jed, nz), v3(fx%G%isd:fx%G%ied, fx%G%JsdB:fx%G%JedB, nz))
  do k=1,nz ; u3(:,:,k) = uk(k) ; v3(:,:,k) = vk(k) ; enddo
  allocate(kap(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, nz+1), source=0.0)
  allocate(tk3(fx%G%IsdB:fx%G%IedB, fx%G%JsdB:fx%G%JedB, nz+1), source=0.0)
  allocate(kvi(fx%G%IsdB:fx%G%IedB, fx%G%JsdB:fx%G%JedB, nz+1), source=0.0)
  nullify(ps)
  if (present(psurf)) then
    allocate(ps(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed)) ; ps(:,:) = psurf
  endif
  call Calc_kappa_shear_vertex(u3, v3, h3, T3, S3, tv, ps, kap, tk3, kvi, dt_s*fx%US%s_to_T, fx%G, fx%GV, fx%US, CS)
  allocate(kappa, mold=kap) ; allocate(tke, mold=tk3) ; allocate(kv, mold=kvi) ! These keep the bounds of the grid.
  kappa(:,:,:) = kap(:,:,:) * fx%GV%HZ_T_to_m2_s
  tke(:,:,:) = tk3(:,:,:) * (fx%US%Z_to_m**2 * fx%US%s_to_T**2)
  kv(:,:,:) = kvi(:,:,:) * fx%GV%HZ_T_to_m2_s
  if (associated(ps)) deallocate(ps)
end subroutine run_vertex_driver

!> The kernel result for the layers that have mass, mapped to the interfaces of the full column in the way that
!! the drivers do when they merge massless layers into the layer above, in MKS units.
subroutine kernel_mapped(fx, CS, tv, hk, uk, vk, Tk, Sk, keep, f2, pres, kmks, tmks)
  type(test_fixture_type), intent(in)  :: fx    !< The model setup
  type(Kappa_shear_CS),    pointer     :: CS    !< The kappa shear control structure
  type(thermo_var_ptrs),   intent(in)  :: tv    !< The thermodynamic state
  real,                    intent(in)  :: hk(:) !< The layer thicknesses [H ~> m or kg m-2]
  real,                    intent(in)  :: uk(:) !< The zonal velocity [L T-1 ~> m s-1]
  real,                    intent(in)  :: vk(:) !< The meridional velocity [L T-1 ~> m s-1]
  real,                    intent(in)  :: Tk(:) !< The temperature [C ~> degC]
  real,                    intent(in)  :: Sk(:) !< The salinity [S ~> ppt]
  logical,                 intent(in)  :: keep(:) !< True for the layers that are not massless
  real,                    intent(in)  :: f2    !< The squared Coriolis parameter [T-2 ~> s-2]
  real,                    intent(in)  :: pres  !< The surface pressure [R L2 T-2 ~> Pa]
  real,                    intent(out) :: kmks(:) !< The diffusivity at the interfaces of the full column [m2 s-1]
  real,                    intent(out) :: tmks(:) !< The TKE at the interfaces of the full column [m2 s-2]
  real :: kexp(count(keep)+1), texp(count(keep)+1), tlast(count(keep)+1) ! Kernel results [various]
  integer :: K

  call kernel_column(fx, CS, tv, pack(hk, keep), pack(uk, keep), pack(vk, keep), pack(Tk, keep), pack(Sk, keep), &
                     f2, pres, dt_s*fx%US%s_to_T, kexp, texp, tlast)
  if (CS%all_layer_TKE_bug .and. all(keep)) texp(:) = tlast(:)
  ! Interface K is at the top of layer K, so it is the interface after the layers that have mass above it.
  do K=1,size(hk)+1
    kmks(K) = kexp(count(keep(1:K-1)) + 1) * fx%GV%HZ_T_to_m2_s
    tmks(K) = texp(count(keep(1:K-1)) + 1) * (fx%US%Z_to_m**2 * fx%US%s_to_T**2)
  enddo
end subroutine kernel_mapped

!> The vertex columns that have open faces on all sides have the diffusivity, TKE and viscosity that the
!! column kernel gives, with the Coriolis parameter of the vertex, and the diffusivity at a tracer point
!! with four such vertices is their mean.  The TKE is the time average, or the latest estimate if the bug flag
!! asks for it.
subroutine test_vertex_vs_kernel(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(Kappa_shear_CS), pointer :: CS ! The kappa shear control structure
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable, target :: T3(:,:,:), S3(:,:,:) ! Temperature and salinity that tv points to [various]
  real, allocatable :: kappa(:,:,:), tke(:,:,:), kv(:,:,:) ! Results [various]
  real, allocatable :: hk(:), uk(:), vk(:), Tk(:), Sk(:) ! The profiles
  real, allocatable :: kexp(:), texp(:), kvert(:,:) ! Kernel results [m2 s-1], [m2 s-2]
  real :: kmean(6) ! The mean of the diffusivities at the four vertices [m2 s-1]
  character(len=60) :: flag(2) ! The setting of the TKE flag
  logical, allocatable :: keep(:) ! True for layers with mass
  integer :: nz, i, j, I0, J0, a, n

  flag = [character(len=60) :: 'KAPPA_SHEAR_ALL_LAYER_TKE_BUG = False', 'KAPPA_SHEAR_ALL_LAYER_TKE_BUG = True']
  do n=1,2
    call test_fixture_init(fx, "ks_vertex_kernel_"//to_string(n), [character(len=60) :: eos_lines, &
                           'USE_JACKSON_PARAM = True', 'VERTEX_SHEAR = True', flag(n)])
    call set_up_state(fx, CS, EOS, tv, T3, S3)
    call check(error, CS%KS_at_vertex, .true., more="vertex shear is on")
    nz = fx%GV%ke
    if (n == 1) allocate(hk(nz), uk(nz), vk(nz), Tk(nz), Sk(nz), kexp(nz+1), texp(nz+1), kvert(nz+1,4), keep(nz))
    keep(:) = .true.
    call set_profile(fx, 10.0, 0.02, 0.05 * 0.02**2, hk, uk, vk, Tk, Sk)
    call run_vertex_driver(fx, CS, tv, hk, uk, vk, Tk, Sk, kappa, tke, kv)
    ! The vertices (I,J) with I = isc..iec-1 and J = jsc..jec-1 have open u and v faces on all sides.
    do J0=fx%G%jsc,fx%G%jec-1 ; do I0=fx%G%isc,fx%G%iec-1
      call kernel_mapped(fx, CS, tv, hk, uk, vk, Tk, Sk, keep, fx%G%Coriolis2Bu(I0,J0), 0.0, kexp, texp)
      call check_real_array(error, tke(I0,J0,:), texp, thr=1.0e-14, &
                            more="vertex TKE of "//to_string(I0)//","//to_string(J0)//" matches the kernel")
      call check_real_array(error, kv(I0,J0,:), kexp, thr=1.0e-12, &
                            more="vertex viscosity of "//to_string(I0)//","//to_string(J0)//" matches the kernel")
    enddo ; enddo
    ! Tracer points with four such vertices, (i-1,j-1), (i,j), (i-1,j) and (i,j-1)
    do j=fx%G%jsc+1,fx%G%jec-1 ; do i=fx%G%isc+1,fx%G%iec-1
      do a=1,4
        I0 = i - 1 + mod(a-1, 2) ; J0 = j - 1 + (a-1)/2
        call kernel_mapped(fx, CS, tv, hk, uk, vk, Tk, Sk, keep, fx%G%Coriolis2Bu(I0,J0), 0.0, kvert(:,a), texp)
      enddo
      kmean(:) = 0.25 * ((kvert(:,1) + kvert(:,2)) + (kvert(:,3) + kvert(:,4)))
      kmean(1) = 0.0 ; kmean(nz+1) = 0.0 ! The surface and bottom values are zeroed in the tracer-point average
      call check_real_array(error, kappa(i,j,:), kmean, thr=1.0e-12, &
                            more="tracer-point diffusivity is the vertex mean, "//to_string(i)//","//to_string(j))
      call check(error, all(kappa(i,j,2:nz) > 1.0e-6), .true., more="vertex shear mixes at all interior interfaces")
    enddo ; enddo
    deallocate(CS) ; call test_fixture_end(fx)
  enddo
end subroutine test_vertex_vs_kernel

!> A massless layer in the vertex columns is merged with the layer above it, so the columns have the diffusivity
!! of the kernel on the layers that have mass, at the interfaces on either side of the massless layer too.
subroutine test_vertex_massless(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(Kappa_shear_CS), pointer :: CS ! The kappa shear control structure
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable, target :: T3(:,:,:), S3(:,:,:) ! Temperature and salinity that tv points to [various]
  real, allocatable :: kappa(:,:,:), tke(:,:,:), kv(:,:,:) ! Results [various]
  real, allocatable :: hk(:), uk(:), vk(:), Tk(:), Sk(:) ! The profiles
  real, allocatable :: kexp(:), texp(:) ! Kernel results [m2 s-1], [m2 s-2]
  logical, allocatable :: keep(:) ! True for layers with mass
  integer :: m_set(2) ! The index of the massless layer
  integer :: nz, I0, J0, n, m

  call test_fixture_init(fx, "ks_vertex_massless", [character(len=60) :: eos_lines, 'USE_JACKSON_PARAM = True', &
                                                    'VERTEX_SHEAR = True'])
  call set_up_state(fx, CS, EOS, tv, T3, S3)
  nz = fx%GV%ke
  allocate(hk(nz), uk(nz), vk(nz), Tk(nz), Sk(nz), kexp(nz+1), texp(nz+1), keep(nz))
  m_set = [3, 5]
  do n=1,2
    m = m_set(n)
    call set_profile(fx, 10.0, 0.02, 0.05 * 0.02**2, hk, uk, vk, Tk, Sk)
    keep(:) = .true. ; keep(m) = .false.
    hk(m) = 0.0 ; uk(m) = 7.0 * fx%US%m_s_to_L_T ; Tk(m) = 50.0 * fx%US%degC_to_C
    call run_vertex_driver(fx, CS, tv, hk, uk, vk, Tk, Sk, kappa, tke, kv)
    do J0=fx%G%jsc,fx%G%jec-1 ; do I0=fx%G%isc,fx%G%iec-1
      call kernel_mapped(fx, CS, tv, hk, uk, vk, Tk, Sk, keep, fx%G%Coriolis2Bu(I0,J0), 0.0, kexp, texp)
      call check_real_array(error, kv(I0,J0,:), kexp, thr=1.0e-12, &
                            more="vertex diffusivity with massless layer "//to_string(m))
      call check_real_array(error, tke(I0,J0,:), texp, thr=1.0e-14, &
                            more="vertex TKE with massless layer "//to_string(m))
    enddo ; enddo
  enddo
  deallocate(CS) ; call test_fixture_end(fx)
end subroutine test_vertex_massless

!> With a thickness-weighted geometric mean, an interface at which all four vertices have no thickness above or
!! below it uses the unweighted geometric mean, which is the same as the weighted one for uniform columns.
subroutine test_vertex_geomean_massless(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(Kappa_shear_CS), pointer :: CS ! The kappa shear control structure
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable, target :: T3(:,:,:), S3(:,:,:) ! Temperature and salinity that tv points to [various]
  real, allocatable :: kappa(:,:,:), tke(:,:,:), kv(:,:,:) ! Results [various]
  real, allocatable :: hk(:), uk(:), vk(:), Tk(:), Sk(:) ! The profiles
  real, parameter :: kd_min = 1.0e-6 ! The floor on vertex diffusivities in the geometric mean [m2 s-1]
  real :: kexp ! The expected mean diffusivity [m2 s-1]
  integer :: nz, i, j, K

  call test_fixture_init(fx, "ks_vertex_geomean_massless", [character(len=60) :: eos_lines, &
        'USE_JACKSON_PARAM = True', 'VERTEX_SHEAR = True', 'VERTEX_SHEAR_THICKNESS_MEAN = True', &
        'VERTEX_SHEAR_GEOMETRIC_MEAN = True', 'VERTEX_SHEAR_GEOMETRIC_MEAN_KDMIN = 1.0e-6'])
  call set_up_state(fx, CS, EOS, tv, T3, S3)
  nz = fx%GV%ke
  allocate(hk(nz), uk(nz), vk(nz), Tk(nz), Sk(nz))
  call set_profile(fx, 10.0, 0.02, 0.05 * 0.02**2, hk, uk, vk, Tk, Sk)
  ! Layers 2 and 3 are massless, so interface 3 has no thickness on either side of it.
  hk(2) = 0.0 ; hk(3) = 0.0
  call run_vertex_driver(fx, CS, tv, hk, uk, vk, Tk, Sk, kappa, tke, kv)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    do K=2,nz
      kexp = (product(max([kv(i-1,j-1,K), kv(i,j,K), kv(i-1,j,K), kv(i,j-1,K)], kd_min)))**0.25
      call check_real(error, kappa(i,j,K), kexp, rel=.true., thr=1.0e-10, &
                      more="geometric mean at interface "//to_string(K)//" of "//to_string(i)//","//to_string(j))
    enddo
  enddo ; enddo
  deallocate(CS) ; call test_fixture_end(fx)
end subroutine test_vertex_geomean_massless

!> The diffusivity at tracer points is the arithmetic mean of the four surrounding vertex diffusivities, which
!! are the viscosities for a Prandtl number of 1, or their geometric mean, with a floor, if the geometric mean
!! is chosen.  Because the layer thicknesses are uniform, thickness weighting does not change either mean.
subroutine test_vertex_averaging(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(Kappa_shear_CS), pointer :: CS ! The kappa shear control structure
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable, target :: T3(:,:,:), S3(:,:,:) ! Temperature and salinity that tv points to [various]
  real, allocatable :: kappa(:,:,:), tke(:,:,:), kv(:,:,:) ! Results [various]
  real, allocatable :: hk(:), uk(:), vk(:), Tk(:), Sk(:) ! The profiles
  character(len=60) :: opts(4,2) ! The averaging options of each case
  character(len=20) :: names(4) ! The case names
  real :: kexp ! The expected mean diffusivity [m2 s-1]
  real :: kfl(4) ! The vertex diffusivities with a floor [m2 s-1]
  real, parameter :: kd_min = 1.0e-6 ! The floor on vertex diffusivities in the geometric mean [m2 s-1]
  logical :: geometric ! True for the geometric mean cases
  integer :: n, nz, i, j, K

  opts(:,1) = [character(len=60) :: 'VERTEX_SHEAR_THICKNESS_MEAN = False', 'VERTEX_SHEAR_THICKNESS_MEAN = True', &
                                    'VERTEX_SHEAR_THICKNESS_MEAN = False', 'VERTEX_SHEAR_THICKNESS_MEAN = True']
  opts(:,2) = [character(len=60) :: 'VERTEX_SHEAR_GEOMETRIC_MEAN = False', 'VERTEX_SHEAR_GEOMETRIC_MEAN = False', &
                                    'VERTEX_SHEAR_GEOMETRIC_MEAN = True', 'VERTEX_SHEAR_GEOMETRIC_MEAN = True']
  names = [character(len=20) :: 'arithmetic', 'thickness weighted', 'geometric', 'thickness geometric']
  do n=1,4
    call test_fixture_init(fx, "ks_vertex_avg_"//to_string(n), [character(len=60) :: eos_lines, &
        'USE_JACKSON_PARAM = True', 'VERTEX_SHEAR = True', opts(n,1), opts(n,2), &
        'VERTEX_SHEAR_GEOMETRIC_MEAN_KDMIN = 1.0e-6'])
    call set_up_state(fx, CS, EOS, tv, T3, S3)
    geometric = CS%VS_GeometricMean
    nz = fx%GV%ke
    if (n == 1) allocate(hk(nz), uk(nz), vk(nz), Tk(nz), Sk(nz))
    call set_profile(fx, 10.0, 0.02, 0.05 * 0.02**2, hk, uk, vk, Tk, Sk)
    call run_vertex_driver(fx, CS, tv, hk, uk, vk, Tk, Sk, kappa, tke, kv)
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      call check_real(error, kappa(i,j,1), 0.0, thr=0.0, more=trim(names(n))//": no diffusivity at the surface")
      call check_real(error, kappa(i,j,nz+1), 0.0, thr=0.0, more=trim(names(n))//": no diffusivity at the bottom")
      do K=2,nz
        kfl(:) = [kv(i-1,j-1,K), kv(i,j,K), kv(i-1,j,K), kv(i,j-1,K)]
        if (geometric) then
          kexp = (product(max(kfl, kd_min)))**0.25
        else
          kexp = 0.25 * ((kfl(1) + kfl(2)) + (kfl(3) + kfl(4)))
        endif
        call check_real(error, kappa(i,j,K), kexp, rel=.true., thr=1.0e-10, more=trim(names(n))// &
                        ": tracer-point diffusivity from the vertex values at "//to_string(i)//","//to_string(j)// &
                        ",K="//to_string(K))
      enddo
    enddo ; enddo
    deallocate(CS) ; call test_fixture_end(fx)
  enddo
end subroutine test_vertex_averaging

!> For uniform fields the vertex driver and the tracer-point driver differ only by the way that the Coriolis
!! parameter, which is negligible here (f2 < 1e-10 s-2 compared with N2 = 2e-5 s-2), is found, so the
!! diffusivities in the interior agree to roundoff, and are checked to a relative 1e-9.
subroutine test_vertex_vs_tracer(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(Kappa_shear_CS), pointer :: CS ! The kappa shear control structure
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable, target :: T3(:,:,:), S3(:,:,:) ! Temperature and salinity that tv points to [various]
  real, allocatable :: kappa(:,:,:), tke(:,:,:), kv(:,:,:) ! Results [various]
  real, allocatable :: kap_v(:,:,:), tke_v(:,:,:), kv_v(:,:,:) ! Results of the vertex driver
  real, allocatable :: hk(:), uk(:), vk(:), Tk(:), Sk(:) ! The profiles
  integer :: nz, i, j

  call test_fixture_init(fx, "ks_vertex_vs_tracer_t", [character(len=60) :: eos_lines, 'USE_JACKSON_PARAM = True'])
  call set_up_state(fx, CS, EOS, tv, T3, S3)
  nz = fx%GV%ke
  allocate(hk(nz), uk(nz), vk(nz), Tk(nz), Sk(nz))
  call set_profile(fx, 10.0, 0.02, 0.05 * 0.02**2, hk, uk, vk, Tk, Sk)
  call run_tracer_driver(fx, CS, tv, hk, uk, vk, Tk, Sk, kappa, tke, kv)
  deallocate(CS) ; call test_fixture_end(fx)
  call test_fixture_init(fx, "ks_vertex_vs_tracer_v", [character(len=60) :: eos_lines, 'USE_JACKSON_PARAM = True', &
                                                       'VERTEX_SHEAR = True'])
  call set_up_state(fx, CS, EOS, tv, T3, S3)
  call run_vertex_driver(fx, CS, tv, hk, uk, vk, Tk, Sk, kap_v, tke_v, kv_v)
  do j=fx%G%jsc+1,fx%G%jec-1 ; do i=fx%G%isc+1,fx%G%iec-1
    call check_real_array(error, kap_v(i,j,2:nz), kappa(i,j,2:nz), thr=1.0e-9*maxval(kappa(i,j,:)), &
                          more="vertex and tracer-point diffusivities agree at "//to_string(i)//","//to_string(j))
  enddo ; enddo
  deallocate(CS) ; call test_fixture_end(fx)
end subroutine test_vertex_vs_tracer

!> Set a block of land of 2 x 2 tracer cells, with the masks at the faces and vertices that go with it, in the
!! shared grid, whose cells are (is:is+1, js:js+1), so that the vertex (is,js) is surrounded by land and the
!! vertices around the block are on a coast.  The saved masks are used to restore the grid.
subroutine set_land_block(G, mT, mCu, mCv, mBu)
  type(ocean_grid_type), intent(inout) :: G !< The shared grid
  real, allocatable, intent(out) :: mT(:,:)  !< The saved tracer-point mask [nondim]
  real, allocatable, intent(out) :: mCu(:,:) !< The saved mask at u-points [nondim]
  real, allocatable, intent(out) :: mCv(:,:) !< The saved mask at v-points [nondim]
  real, allocatable, intent(out) :: mBu(:,:) !< The saved mask at vertices [nondim]
  integer :: i, j

  mT = G%mask2dT ; mCu = G%mask2dCu ; mCv = G%mask2dCv ; mBu = G%mask2dBu
  do j=G%jsc,G%jsc+1 ; do i=G%isc,G%isc+1 ; G%mask2dT(i,j) = 0.0 ; enddo ; enddo
  do j=G%jsc-1,G%jec+1 ; do i=G%isc-1,G%iec
    G%mask2dCu(i,j) = G%mask2dT(i,j) * G%mask2dT(i+1,j)
  enddo ; enddo
  do j=G%jsc-1,G%jec ; do i=G%isc-1,G%iec+1
    G%mask2dCv(i,j) = G%mask2dT(i,j) * G%mask2dT(i,j+1)
  enddo ; enddo
  do j=G%jsc-1,G%jec ; do i=G%isc-1,G%iec
    G%mask2dBu(i,j) = (G%mask2dT(i,j) * G%mask2dT(i+1,j)) * (G%mask2dT(i,j+1) * G%mask2dT(i+1,j+1))
  enddo ; enddo
end subroutine set_land_block

!> Vertices on a coastline have the viscosity and TKE masked out if the bug flag is set, a vertex that is
!! surrounded by land has no viscosity or TKE, and the other vertices are not affected by the flag.
!! Both velocity components are sheared, because only the components at open faces reach a coastal vertex.
subroutine test_vertex_coast(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(Kappa_shear_CS), pointer :: CS ! The kappa shear control structure
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable, target :: T3(:,:,:), S3(:,:,:) ! Temperature and salinity that tv points to [various]
  real, allocatable :: kappa(:,:,:), tke(:,:,:), kv(:,:,:) ! Results [various]
  real, allocatable :: k_bug(:,:,:), tke_bug(:,:,:), kv_bug(:,:,:) ! Results with the viscosity bug
  real, allocatable :: hk(:), uk(:), vk(:), Tk(:), Sk(:) ! The profiles
  real, allocatable :: mT(:,:), mCu(:,:), mCv(:,:), mBu(:,:) ! The saved masks [nondim]
  integer :: nz, is, js

  call test_fixture_init(fx, "ks_vertex_coast", [character(len=60) :: eos_lines, 'USE_JACKSON_PARAM = True', &
                                                 'VERTEX_SHEAR = True'])
  call set_up_state(fx, CS, EOS, tv, T3, S3)
  is = fx%G%isc ; js = fx%G%jsc
  nz = fx%GV%ke
  allocate(hk(nz), uk(nz), vk(nz), Tk(nz), Sk(nz))
  call set_profile(fx, 10.0, 0.02, 0.05 * 0.02**2, hk, uk, vk, Tk, Sk)
  vk(:) = uk(:)
  call set_land_block(fx%G, mT, mCu, mCv, mBu)
  call run_vertex_driver(fx, CS, tv, hk, uk, vk, Tk, Sk, kappa, tke, kv)
  deallocate(CS) ; call test_fixture_end(fx)

  call test_fixture_init(fx, "ks_vertex_coast_bug", [character(len=60) :: eos_lines, 'USE_JACKSON_PARAM = True', &
                                                     'VERTEX_SHEAR = True', 'VERTEX_SHEAR_VISCOSITY_BUG = True'])
  call set_up_state(fx, CS, EOS, tv, T3, S3)
  call run_vertex_driver(fx, CS, tv, hk, uk, vk, Tk, Sk, k_bug, tke_bug, kv_bug)
  deallocate(CS)
  ! Restore the shared grid, whose masks other tests use.
  fx%G%mask2dT(:,:) = mT(:,:) ; fx%G%mask2dCu(:,:) = mCu(:,:) ; fx%G%mask2dCv(:,:) = mCv(:,:)
  fx%G%mask2dBu(:,:) = mBu(:,:)
  call test_fixture_end(fx)

  ! The vertex (is+1,js+1) is next to the land block and is a coastal vertex, which has a viscosity and TKE
  ! unless the bug is on.  The vertex (is+2,js+1) has open faces and ocean cells on all sides, so is not changed.
  call check(error, all(kv(is+1,js+1,2:nz) > 0.0), .true., more="a coastal vertex has a viscosity without the bug")
  call check(error, all(tke(is+1,js+1,:) > 0.0), .true., more="a coastal vertex has TKE without the bug")
  call check_real_array(error, kv_bug(is+1,js+1,:), spread(0.0, 1, nz+1), thr=0.0, &
                        more="the bug zeroes the viscosity on a coastal vertex")
  call check_real_array(error, tke_bug(is+1,js+1,:), spread(0.0, 1, nz+1), thr=0.0, &
                        more="the bug zeroes the TKE on a coastal vertex")
  call check(error, all(kv(is+2,js+1,2:nz) > 0.0), .true., more="an ocean vertex has a viscosity")
  call check_real_array(error, kv_bug(is+2,js+1,:), kv(is+2,js+1,:), thr=0.0, &
                        more="the bug does not change an ocean vertex")
  call check_real_array(error, tke_bug(is+2,js+1,:), tke(is+2,js+1,:), thr=0.0, &
                        more="the bug does not change ocean TKE")
  ! The vertex that is surrounded by land is not calculated, with or without the bug.
  call check_real_array(error, kv(is,js,:), spread(0.0, 1, nz+1), thr=0.0, more="a land vertex has no viscosity")
  call check_real_array(error, tke(is,js,:), spread(0.0, 1, nz+1), thr=0.0, more="a land vertex has no TKE")
  call check_real_array(error, kv_bug(is,js,:), spread(0.0, 1, nz+1), thr=0.0, &
                        more="a land vertex has no viscosity, bug")
  ! The land cells have no diffusivity, and the ocean cells that touch the land block are mixed by their ocean vertices.
  call check_real_array(error, kappa(is,js,:), spread(0.0, 1, nz+1), thr=0.0, more="no diffusivity in a land cell")
  call check(error, all(kappa(is+2,js+1,2:nz) > 0.0), .true., more="a coastal ocean cell is mixed")
end subroutine test_vertex_coast

!> Options that do not change the answers for a grid with no open boundaries, extra masking of the thicknesses
!! at velocity points, the choice of the mask in the average of surface pressure, debugging checksums and not
!! merging layers when none is massless, give the same diffusivities, and so does the surface pressure with a
!! linear equation of state.
subroutine test_vertex_options(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(Kappa_shear_CS), pointer :: CS ! The kappa shear control structure
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable, target :: T3(:,:,:), S3(:,:,:) ! Temperature and salinity that tv points to [various]
  real, allocatable :: kappa(:,:,:), tke(:,:,:), kv(:,:,:) ! Results [various]
  real, allocatable :: k_alt(:,:,:), tke_alt(:,:,:), kv_alt(:,:,:) ! Results with the options
  real, allocatable :: k_ps(:,:,:), tke_ps(:,:,:), kv_ps(:,:,:) ! Results with a surface pressure
  real, allocatable :: hk(:), uk(:), vk(:), Tk(:), Sk(:) ! The profiles
  integer :: nz, i, j

  call test_fixture_init(fx, "ks_vertex_opt_ref", [character(len=60) :: eos_lines, 'USE_JACKSON_PARAM = True', &
                                                   'VERTEX_SHEAR = True'])
  call set_up_state(fx, CS, EOS, tv, T3, S3)
  nz = fx%GV%ke
  allocate(hk(nz), uk(nz), vk(nz), Tk(nz), Sk(nz))
  call set_profile(fx, 10.0, 0.02, 0.05 * 0.02**2, hk, uk, vk, Tk, Sk)
  call run_vertex_driver(fx, CS, tv, hk, uk, vk, Tk, Sk, kappa, tke, kv)
  call run_vertex_driver(fx, CS, tv, hk, uk, vk, Tk, Sk, k_ps, tke_ps, kv_ps, psurf=1.0e5*fx%US%Pa_to_RL2_T2)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real_array(error, k_ps(i,j,:), kappa(i,j,:), thr=1.0e-12, &
                          more="surface pressure and a linear EOS, "//to_string(i)//","//to_string(j))
  enddo ; enddo
  deallocate(CS) ; call test_fixture_end(fx)

  call test_fixture_init(fx, "ks_vertex_opt_noelim", [character(len=60) :: eos_lines, 'USE_JACKSON_PARAM = True', &
                                                      'VERTEX_SHEAR = True', 'KAPPA_SHEAR_ELIM_MASSLESS = False'])
  call set_up_state(fx, CS, EOS, tv, T3, S3)
  call run_vertex_driver(fx, CS, tv, hk, uk, vk, Tk, Sk, k_alt, tke_alt, kv_alt)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real_array(error, k_alt(i,j,:), kappa(i,j,:), thr=1.0e-12, &
                          more="no merging of massless layers, diffusivity "//to_string(i)//","//to_string(j))
  enddo ; enddo
  deallocate(CS) ; call test_fixture_end(fx)

  call test_fixture_init(fx, "ks_vertex_opt_alt", [character(len=60) :: eos_lines, 'USE_JACKSON_PARAM = True', &
                                                   'VERTEX_SHEAR = True', 'VERTEX_SHEAR_OBC_BUG = False', &
                                                   'KAPPA_SHEAR_VERTEX_PSURF_BUG = True', 'DEBUG_KAPPA_SHEAR = True'])
  call set_up_state(fx, CS, EOS, tv, T3, S3)
  call check(error, CS%vertex_shear_OBC_bug, .false., more="the extra masking is on")
  call run_vertex_driver(fx, CS, tv, hk, uk, vk, Tk, Sk, k_alt, tke_alt, kv_alt, psurf=1.0e5*fx%US%Pa_to_RL2_T2)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real_array(error, k_alt(i,j,:), kappa(i,j,:), thr=1.0e-12, &
                          more="extra masking, pressure and debugging, diffusivity "//to_string(i)//","//to_string(j))
  enddo ; enddo
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real_array(error, tke_alt(i,j,:), tke(i,j,:), thr=1.0e-14, more="options, TKE")
  enddo ; enddo
  deallocate(CS) ; call test_fixture_end(fx)
end subroutine test_vertex_options

!> Without temperature the drivers take the layer densities from the vertical grid, so the stratification is
!! that of the layer densities.  A density difference of 0.05 kg m-3 per layer is Ri = 0.12 for the shear used
!! here, which mixes, and a difference of 1 kg m-3 is Ri = 2.4, which does not.  The results are those of the
!! column kernel, for both drivers.
subroutine test_no_temperature(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(Kappa_shear_CS), pointer :: CS ! The kappa shear control structure
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state, with no temperature
  real, allocatable :: kappa(:,:,:), tke(:,:,:), kv(:,:,:) ! Results [various]
  real, allocatable :: hk(:), uk(:), vk(:), Tk(:), Sk(:), rho(:) ! The profiles
  real, allocatable :: Rlay_save(:) ! The layer densities of the shared vertical grid [R ~> kg m-3]
  real :: kexp(6), texp(6) ! Kernel results [m2 s-1], [m2 s-2]
  real :: drho(2) ! The density difference between layers [kg m-3]
  integer :: nz, n, i, j, I0, J0, mrg
  logical :: keep(5)

  call test_fixture_init(fx, "ks_no_temperature", [character(len=60) :: eos_lines, 'USE_JACKSON_PARAM = True', &
                                                   'VERTEX_SHEAR = True'])
  nullify(CS)
  call check(error, kappa_shear_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS), .true., more="init")
  call EOS_init(fx%PF, EOS, fx%US)
  tv%eqn_of_state => EOS
  nz = fx%GV%ke
  keep(:) = .true.
  allocate(hk(nz), uk(nz), vk(nz), Tk(nz), Sk(nz), rho(nz))
  Rlay_save = fx%GV%Rlay(:)
  drho = [0.05, 1.0]
  do mrg=1,2 ! With and without the merging of massless layers, which does nothing here
  CS%eliminate_massless = (mrg == 1)
  do n=1,2
    call set_profile(fx, 10.0, 0.02, 0.0, hk, uk, vk, Tk, Sk)
    do i=1,nz ; rho(i) = (1020.0 + drho(n) * real(i-1)) * fx%US%kg_m3_to_R ; enddo
    fx%GV%Rlay(:) = rho(:)
    ! The kernel takes the layer density in place of temperature and salinity
    call run_tracer_driver(fx, CS, tv, hk, uk, vk, rho, rho, kappa, tke, kv)
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      call kernel_mapped(fx, CS, tv, hk, uk, vk, rho, rho, keep, f2_tracer(fx, i, j), 0.0, kexp, texp)
      call check_real_array(error, kappa(i,j,:), kexp, thr=1.0e-12, more="tracer-point diffusivity from densities")
      call check_real_array(error, tke(i,j,:), texp, thr=1.0e-14, more="tracer-point TKE from densities")
      if (n == 1) then
        call check(error, all(kappa(i,j,2:nz) > 1.0e-6), .true., more="density-stratified column mixes for Ri = 0.12")
      else
        call check_real_array(error, kappa(i,j,:), spread(0.0, 1, nz+1), thr=0.0, more="no mixing for Ri = 2.4")
      endif
    enddo ; enddo
    call run_vertex_driver(fx, CS, tv, hk, uk, vk, rho, rho, kappa, tke, kv)
    do J0=fx%G%jsc,fx%G%jec-1 ; do I0=fx%G%isc,fx%G%iec-1
      call kernel_mapped(fx, CS, tv, hk, uk, vk, rho, rho, keep, fx%G%Coriolis2Bu(I0,J0), 0.0, kexp, texp)
      call check_real_array(error, kv(I0,J0,:), kexp, thr=1.0e-12, more="vertex diffusivity from densities")
    enddo ; enddo
  enddo ! n-loop over density differences
  enddo ! mrg-loop over merging
  fx%GV%Rlay(:) = Rlay_save(:) ! Restore the shared vertical grid
  deallocate(CS) ; call test_fixture_end(fx)
end subroutine test_no_temperature

end module MOM_kappa_shear_driver_tests
