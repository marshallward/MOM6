! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the initialization and the diffusivity from internal-tide-driven mixing in MOM_tidal_mixing.
!!
!! The tests use the shared grid of the test fixture (a flat 4 x 3 x 5 Cartesian grid with 100 km cells, in which the
!! middle row is at a latitude of 0 and the other rows are far from it) and columns of five 100 m thick layers with a
!! uniform squared buoyancy frequency N2.  The topographic roughness, the lee wave energy and the tidal energy are
!! written to small netCDF files that the module reads.  The energy flux into the internal tides is
!! 0.5 rho0 kappa h2 U**2 N for the roughness h2, the tidal speed U and the bottom buoyancy frequency N, and a fraction
!! mu * gamma of it is used for mixing, with the vertical profile of St. Laurent et al. (2002) or Polzin (2009).  When
!! the conversion from energy to diffusivity is 1 / (N2 dz), the diffusivity in a layer is the energy that is
!! dissipated in the layer divided by N2 dz, so the expected values are the documented profiles integrated over the
!! layers, which are found here by hand.  The CVMix schemes of Simmons et al. (2004) and Schmittner et al. (2014)
!! are checked with their own formulas.  Inputs are set in MKS units and converted with the unit scaling and the
!! vertical grid of the fixture, and results are compared in MKS units, so that running the suite with dimensional
!! rescaling tests dimensional consistency.
module MOM_tidal_mixing_tests

use MOM_diag_mediator, only : enable_averaging, disable_averaging
use MOM_diagnose_KdWork, only : vbf_CS
use MOM_int_tide_input_tests, only : write_fields_file
use MOM_internal_tides, only : int_tide_CS
use MOM_io, only : create_MOM_file, MOM_write_field, MOM_field, MOM_infra_file, vardesc, var_desc, SINGLE_FILE
use MOM_tidal_mixing, only : tidal_mixing_cs, tidal_mixing_init, calculate_tidal_mixing, tidal_mixing_end
use MOM_tidal_mixing, only : setup_tidal_diagnostics, post_tidal_diagnostics, tidal_mixing_h_amp
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, check_real_array
use testdrive, only : error_type, new_unittest, to_string, unittest_type

implicit none ; private

public :: collect_tests, collect_diag_tests, collect_nonbous_tests, collect_cvmix_diag_tests
public :: collect_schmittner_diag_tests

integer, parameter :: nz = 5 !< The number of layers of the fixture grid
real, parameter :: dz_m = 100.0 !< The thickness of each layer [m]
real, parameter :: N2_ref = 1.0e-5 !< The squared buoyancy frequency of the columns [s-2]
real, parameter :: kappa_default = 8.0e-4 * atan(1.0) !< The default topographic wavenumber, 2 pi / 10 km [m-1]
real, parameter :: mu_default = 0.2 !< The default mixing efficiency MU_ITIDES [nondim]
real, parameter :: gamma_default = 0.3333 !< The default local dissipation fraction GAMMA_ITIDES [nondim]
real, parameter :: zeta_default = 500.0 !< The default decay scale INT_TIDE_DECAY_SCALE [m]
real, parameter :: h2_ref = 2500.0 !< The roughness of the test columns, at the first column [m2]
real, parameter :: U_ref = 0.1 !< The tidal speed of the tests [m s-1]
integer, parameter :: first_col = 3 !< The index of the first computational column and row of the fixture grid
real, parameter :: rho_fw = 1000.0 !< The fresh water density that CVMix uses [kg m-3]

!> The state and arrays that the tidal mixing uses, for one test
type :: tm_case
  type(tidal_mixing_cs) :: CS !< The control structure of the module
  type(int_tide_CS), pointer :: itCS => NULL() !< The internal tide structure, which is not used
  type(vbf_CS), pointer :: VBF => NULL() !< The buoyancy flux diagnostic structure
  logical :: active = .false. !< True if the module is active, as returned by the initialization
  real, allocatable :: dz(:,:) !< Vertical distance across layers [Z ~> m]
  real, allocatable :: N2_bot(:) !< The near-bottom squared buoyancy frequency [T-2 ~> s-2]
  real, allocatable :: Rho_bot(:) !< The near-bottom density [R ~> kg m-3]
  real, allocatable :: N2_lay(:,:) !< The squared buoyancy frequency of the layers [T-2 ~> s-2]
  real, allocatable :: N2_int(:,:) !< The squared buoyancy frequency at the interfaces [T-2 ~> s-2]
  real, allocatable :: TKE_to_Kd(:,:) !< The conversion from TKE dissipated in a layer to diffusivity [T2 Z-1 ~> s2 m-1]
  real, allocatable :: max_TKE(:,:) !< The energy required for a layer to entrain to its maximum thickness
                                    !! [H Z2 T-3 ~> m3 s-3 or W m-2]
  real, allocatable :: Kd_lay(:,:,:) !< The diffusivity of the layers [H Z T-1 ~> m2 s-1]
  real, allocatable :: Kd_int(:,:,:) !< The diffusivity at the interfaces [H Z T-1 ~> m2 s-1]
  real, pointer :: Kv(:,:,:) => NULL() !< The viscosity at the interfaces [H Z T-1 ~> m2 s-1]
  real :: Kd_max = -1.0 !< The maximum increment of diffusivity [H Z T-1 ~> m2 s-1], negative for no limit
  real :: conv = 1.0 !< The conversion of diffusivities from internal units to MKS [m2 s-1 H-1 Z-1 T]
end type tm_case

contains

!> Collect the tests of the tidal mixing
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("nothing is done when tidal mixing is not requested", test_inactive), &
    new_unittest("init reads and rescales the parameters of the St. Laurent scheme", test_init_params), &
    new_unittest("init limits the roughness, and returns it as an amplitude", test_init_roughness), &
    new_unittest("St. Laurent profile decays exponentially above the bottom and integrates to the input", &
                 test_stlaurent), &
    new_unittest("diffusivity is proportional to the energy input and zero without tides", test_scaling), &
    new_unittest("energy input is limited by TKE_ITIDE_MAX and shallow water gets none", test_limits), &
    new_unittest("available energy, layers without it and the maximum diffusivity limit the mixing", test_max_tke), &
    new_unittest("Polzin profile of a uniformly stratified column matches the algebraic form", test_polzin), &
    new_unittest("Polzin decay scale is limited by the maximum factor and the minimum scale", test_polzin_limits), &
    new_unittest("Polzin profile with WKB scaling of a non-uniform stratification", test_polzin_wkb), &
    new_unittest("lee wave mixing follows its own energy, efficiency and decay scale", test_lee), &
    new_unittest("lee wave and internal tide mixing add, and the buoyancy flux fields get each part", test_lee_sum), &
    new_unittest("CVMix Simmons scheme integrates to the local dissipation and decays upward", test_simmons), &
    new_unittest("CVMix Simmons scheme limits, masks and averages the diffusivity to layers", test_simmons_limits), &
    new_unittest("CVMix Schmittner scheme from tidal constituents with 3-d energy", test_schmittner), &
    new_unittest("CVMix Schmittner scheme uses the energy below the dissipation limit depth", test_schmittner_limit) ]
end subroutine collect_tests

!> Collect the test of the tidal mixing with the fully non-Boussinesq equations
subroutine collect_nonbous_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("energy input uses the near-bottom density in non-Boussinesq mode", test_nonbous) ]
end subroutine collect_nonbous_tests

!> Collect the test of the diagnostics of the internal tide driven mixing
subroutine collect_diag_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("diagnostics of the tidal mixing with the Polzin profile", test_diagnostics) ]
end subroutine collect_diag_tests

!> Collect the test of the diagnostics of the CVMix Simmons scheme
subroutine collect_cvmix_diag_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("diagnostics of the CVMix Simmons scheme", test_diagnostics_simmons) ]
end subroutine collect_cvmix_diag_tests

!> Collect the test of the diagnostics of the CVMix Schmittner scheme
subroutine collect_schmittner_diag_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("diagnostics of the CVMix Schmittner scheme", test_diagnostics_schmittner) ]
end subroutine collect_schmittner_diag_tests

!> Set up the module and the arrays of the columns for a test.  The roughness is written to a file as
!! h2_scale * (h2_ref + 100 (i - isc) + 400 (j - jsc)) m2 unless the test uses CVMix, and the module is initialized with
!! the parameters of the test.  Files for the lee wave energy, the tidal speed and the tidal energy are also written
!! if their values are given, as base + di (i - isc) + dj (j - jsc).
subroutine begin(fx, c, name, params, no_h2, h2_scale, lee, amp, tide_E, pre_file)
  type(test_fixture_type), intent(inout) :: fx     !< The model setup, which gets the parameters of the test
  type(tm_case), target,   intent(inout) :: c      !< The state and structures of the test
  character(len=*),        intent(in)    :: name   !< The name of the test
  character(len=*),        intent(in)    :: params(:) !< Parameters of the test, in MOM_input format
  logical,       optional, intent(in)    :: no_h2  !< If true, there is no roughness file, as with CVMix
  real,          optional, intent(in)    :: h2_scale !< A factor by which the roughness is multiplied [nondim]
  real,          optional, intent(in)    :: lee(3) !< The base, di and dj of the lee wave energy input [W m-2]
  real,          optional, intent(in)    :: amp(3) !< The base, di and dj of the tidal speed [m s-1]
  real,          optional, intent(in)    :: tide_E(3) !< The base, di and dj of the tidal energy for CVMix [W m-2]
  logical,       optional, intent(in)    :: pre_file !< If true, write the constituent file of the Schmittner scheme
  real :: M2(nz), S2(nz), K1(nz), O1(nz) ! Energy of the constituents in the file [W m-2]
  type(tm_case) :: fresh ! A state with nothing allocated, to clear what an earlier initialization left in the test
  integer :: isd, ied, jsd, jed, k ! The array bounds and a layer index
  logical :: write_h2 ! True if the roughness file is written
  real :: scale_h2 ! The factor for the roughness [nondim]

  c = fresh
  write_h2 = .true. ; if (present(no_h2)) write_h2 = .not.no_h2
  scale_h2 = 1.0 ; if (present(h2_scale)) scale_h2 = h2_scale
  if (write_h2) then
    call test_fixture_init(fx, name, [character(len=60) :: 'EQN_OF_STATE = "LINEAR"', &
                                      'H2_FILE = "'//name//'_h2.nc"', params])
    call write_fields_file(fx, name//"_h2.nc", ["h2"], "m2", [scale_h2*h2_ref], [scale_h2*100.0], [scale_h2*400.0])
  else
    call test_fixture_init(fx, name, [character(len=60) :: 'EQN_OF_STATE = "LINEAR"', params])
  endif
  if (present(lee)) call write_fields_file(fx, name//"_lee.nc", ["TKE_input"], "W m-2", [lee(1)], [lee(2)], [lee(3)])
  if (present(amp)) call write_fields_file(fx, name//"_amp.nc", ["tideamp"], "m s-1", [amp(1)], [amp(2)], [amp(3)])
  if (present(tide_E)) call write_fields_file(fx, name//"_E.nc", ["wave_dissipation"], "W m-2", [tide_E(1)], &
                                              [tide_E(2)], [tide_E(3)])
  if (present(pre_file)) then ; if (pre_file) then
    M2 = [1.0, 2.0, 3.0, 4.0, 5.0] * 1.0e-4 ; S2 = [2.0, 2.0, 2.0, 2.0, 2.0] * 1.0e-4
    K1 = [1.0, 1.0, 0.0, 0.0, 2.0] * 1.0e-4 ; O1 = [0.0, 1.0, 0.0, 1.0, 0.0] * 1.0e-4
    call write_constituent_file(fx, name//"_E.nc", M2, S2, K1, O1)
  endif ; endif
  nullify(c%itCS)
  c%active = tidal_mixing_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, c%itCS, fx%diag, c%CS)
  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed
  allocate(c%dz(isd:ied,nz), c%N2_bot(isd:ied), c%Rho_bot(isd:ied), c%N2_lay(isd:ied,nz), c%N2_int(isd:ied,nz+1), &
           c%TKE_to_Kd(isd:ied,nz), c%max_TKE(isd:ied,nz), c%Kd_lay(isd:ied,jsd:jed,nz), source=0.0)
  allocate(c%Kd_int(isd:ied,jsd:jed,nz+1), source=0.0)
  allocate(c%Kv(isd:ied,jsd:jed,nz+1)) ; c%Kv(:,:,:) = 0.0
  allocate(c%VBF)
  c%Kd_max = -1.0
  c%conv = fx%GV%HZ_T_to_m2_s
  c%dz(:,:) = dz_m * fx%US%m_to_Z
  call set_stratification(fx, c, [(N2_ref, k=1,nz+1)])
  c%Rho_bot(:) = fx%GV%Rho0
  c%max_TKE(:,:) = 1.0e30
end subroutine begin

!> Set the stratification of the test columns from the squared buoyancy frequency at the interfaces [s-2]
!! and set the conversion of the dissipated energy to diffusivity to be 1 / (N2 dz) of the layers.
subroutine set_stratification(fx, c, N2_int)
  type(test_fixture_type), intent(in)    :: fx     !< The model setup
  type(tm_case),           intent(inout) :: c      !< The state and structures of the test
  real,                    intent(in)    :: N2_int(nz+1) !< The squared buoyancy frequency at the interfaces [s-2]
  integer :: k ! A layer index

  do k=1,nz+1 ; c%N2_int(:,k) = N2_int(k) / fx%US%s_to_T**2 ; enddo
  do k=1,nz
    c%N2_lay(:,k) = (0.5 * (N2_int(k) + N2_int(k+1))) / fx%US%s_to_T**2
    c%TKE_to_Kd(:,k) = 1.0 / (c%N2_lay(:,k) * c%dz(:,k))
  enddo
  c%N2_bot(:) = N2_int(nz) / fx%US%s_to_T**2
end subroutine set_stratification

!> Release the module and the arrays of a test
subroutine finish(fx, c)
  type(test_fixture_type), intent(inout) :: fx !< The model setup
  type(tm_case),           intent(inout) :: c  !< The state and structures of the test

  call tidal_mixing_end(c%CS)
  deallocate(c%dz, c%N2_bot, c%Rho_bot, c%N2_lay, c%N2_int, c%TKE_to_Kd, c%max_TKE, c%Kd_lay, c%Kd_int)
  deallocate(c%Kv, c%VBF)
  call test_fixture_end(fx)
end subroutine finish

!> Call the tidal mixing for every row of the test grid, adding to the diffusivities and viscosities of the test
subroutine run_mixing(fx, c)
  type(test_fixture_type), intent(in)    :: fx !< The model setup
  type(tm_case),           intent(inout) :: c  !< The state and structures of the test
  integer :: j ! A row index

  do j=fx%G%jsc,fx%G%jec
    call calculate_tidal_mixing(c%dz, j, c%N2_bot, c%Rho_bot, c%N2_lay, c%N2_int, c%TKE_to_Kd, c%max_TKE, &
                                fx%G, fx%GV, fx%US, c%CS, c%Kd_max, c%Kv, c%Kd_lay(:,j,:), c%Kd_int(:,j,:), c%VBF)
  enddo
end subroutine run_mixing

!> The roughness of the test columns [m2], from the file that is written for the test
real function h2_at(fx, i, j)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  integer,                 intent(in) :: i  !< The i-index of the column
  integer,                 intent(in) :: j  !< The j-index of the column

  h2_at = min(h2_ref + 100.0 * real(i - fx%G%isc) + 400.0 * real(j - fx%G%jsc), 1.0e4)
end function h2_at

!> The energy that the bottom internal tide input puts into mixing, in MKS units [m3 s-3]: the efficiency times
!! the local fraction times 0.5 kappa h2 U**2 N, which is a flux in W m-2 divided by the reference density.
real function f0_expected(kappa, h2, U, N2, mu, gam)
  real, intent(in) :: kappa !< The topographic wavenumber [m-1]
  real, intent(in) :: h2    !< The squared roughness [m2]
  real, intent(in) :: U     !< The tidal speed [m s-1]
  real, intent(in) :: N2    !< The squared buoyancy frequency at the bottom [s-2]
  real, intent(in) :: mu    !< The mixing efficiency [nondim]
  real, intent(in) :: gam   !< The fraction of the energy that is dissipated locally [nondim]

  f0_expected = mu * gam * 0.5 * kappa * h2 * U**2 * sqrt(N2)
end function f0_expected

!> The diffusivity added to each layer for an energy flux F0 [m3 s-3] at the bottom, with a profile of the
!! fraction of the flux that remains at a height above the bottom: exp(-z/zeta) for St. Laurent et al, or
!! z0 / (z0 + z) for Polzin, normalized so that the dissipation integrates to F0 over the depth.  The layers are
!! visited from the bottom: the bottom layer is not mixed, and the first layer above it gets all of the energy
!! from the bottom of the water column up to its top, as the energy that is put in at the bottom is dissipated by
!! the layers above it.  The first layer is also not mixed.  Layers are 100 m thick, the diffusivity is
!! the dissipation divided by (N2 dz) for a uniform stratification.
subroutine layer_kd_expected(F0, N2, profile, scale_m, Kd_lay, Kd_int)
  real,    intent(in)  :: F0 !< The energy flux that is used for mixing at the bottom [m3 s-3]
  real,    intent(in)  :: N2 !< The squared buoyancy frequency [s-2]
  logical, intent(in)  :: profile !< If true the profile is the St. Laurent exponential, otherwise Polzin's
  real,    intent(in)  :: scale_m !< The decay scale zeta or z0 [m]
  real,    intent(out) :: Kd_lay(nz) !< The diffusivity added to the layers [m2 s-1]
  real,    intent(out) :: Kd_int(nz+1) !< The diffusivity added to the interfaces [m2 s-1]
  real :: Inv, zt, zb ! The inverse of the profile integral and the distances from the bottom of the water
                      ! column to the top and the bottom of a layer [nondim] and [m]
  integer :: k ! A layer index

  if (profile) then
    Inv = 1.0 / (1.0 - exp(-real(nz) * dz_m / scale_m))
  else
    Inv = scale_m / (real(nz) * dz_m) + 1.0
  endif
  Kd_lay(:) = 0.0
  do k=2,nz-1
    zt = real(nz - k + 1) * dz_m
    zb = zt - dz_m
    if (k == nz-1) zb = 0.0
    if (profile) then
      Kd_lay(k) = F0 * Inv * (exp(-zb / scale_m) - exp(-zt / scale_m)) / (N2 * dz_m)
    else
      Kd_lay(k) = F0 * Inv * (scale_m / (scale_m + zb) - scale_m / (scale_m + zt)) / (N2 * dz_m)
    endif
  enddo
  Kd_int(:) = 0.0
  do k=2,nz-1
    Kd_int(k) = Kd_int(k) + 0.5 * Kd_lay(k)
    Kd_int(k+1) = Kd_int(k+1) + 0.5 * Kd_lay(k)
  enddo
end subroutine layer_kd_expected

!> Check the diffusivities that the module added to a column against the expected values, in MKS units
subroutine check_column(error, fx, c, i, j, Kd_lay, Kd_int, label)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(tm_case),           intent(in) :: c  !< The state and structures of the test
  integer,                 intent(in) :: i  !< The i-index of the column
  integer,                 intent(in) :: j  !< The j-index of the column
  real,                    intent(in) :: Kd_lay(nz) !< The expected layer diffusivities [m2 s-1]
  real,                    intent(in) :: Kd_int(nz+1) !< The expected interface diffusivities [m2 s-1]
  character(len=*),        intent(in) :: label !< A description of the case
  real :: tol ! The tolerance, relative to the largest expected value [m2 s-1]

  tol = 1.0e-9 * max(maxval(abs(Kd_lay)), maxval(abs(Kd_int)))
  call check_real_array(error, c%Kd_lay(i,j,:) * c%conv, Kd_lay, thr=tol, &
                        more=label//", layer diffusivity in column "//to_string(i)//","//to_string(j))
  call check_real_array(error, c%Kd_int(i,j,:) * c%conv, Kd_int, thr=tol, &
                        more=label//", interface diffusivity in column "//to_string(i)//","//to_string(j))
end subroutine check_column

!> When neither INT_TIDE_DISSIPATION nor USE_CVMix_TIDAL are set, the initialization returns false and the
!! module does nothing.
subroutine test_inactive(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(tm_case), target :: c ! The state and structures of the test
  real, allocatable :: h3(:,:,:) ! Layer thicknesses, which are not used [H ~> m or kg m-2]
  real, allocatable :: h_amp(:) ! The roughness amplitude returned by the module [Z ~> m]

  call test_fixture_init(fx, "tm_inactive", [character(len=60) :: 'EQN_OF_STATE = "LINEAR"'])
  nullify(c%itCS)
  c%active = tidal_mixing_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, c%itCS, fx%diag, c%CS)
  call check(error, c%active, .false., more="tidal mixing is not active by default")
  call check(error, c%CS%int_tide_dissipation, .false., more="the scheme flag is not set")
  call check(error, allocated(c%CS%h2), .false., more="no arrays are allocated")
  allocate(c%dz(fx%G%isd:fx%G%ied,nz), c%N2_bot(fx%G%isd:fx%G%ied), c%Rho_bot(fx%G%isd:fx%G%ied), &
           c%N2_lay(fx%G%isd:fx%G%ied,nz), c%N2_int(fx%G%isd:fx%G%ied,nz+1), c%TKE_to_Kd(fx%G%isd:fx%G%ied,nz), &
           c%max_TKE(fx%G%isd:fx%G%ied,nz), c%Kd_lay(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,nz), source=1.0)
  allocate(c%Kd_int(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,nz+1), source=2.0)
  nullify(c%Kv) ; allocate(c%VBF)
  call run_mixing(fx, c)
  call check_real(error, maxval(abs(c%Kd_lay - 1.0)) + maxval(abs(c%Kd_int - 2.0)), 0.0, thr=0.0, &
                  more="the diffusivities are unchanged when tidal mixing is not active")
  allocate(h_amp(fx%G%isd:fx%G%ied))
  call tidal_mixing_h_amp(h_amp, fx%G, fx%G%jsc, c%CS)
  call check_real(error, maxval(abs(h_amp)), 0.0, thr=0.0, more="no roughness amplitude when inactive")
  deallocate(h_amp)
  allocate(h3(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,nz), source=0.0)
  call post_tidal_diagnostics(fx%G, fx%GV, h3, c%CS)
  deallocate(h3)
  deallocate(c%dz, c%N2_bot, c%Rho_bot, c%N2_lay, c%N2_int, c%TKE_to_Kd, c%max_TKE, c%Kd_lay, c%Kd_int, c%VBF)
  call tidal_mixing_end(c%CS)
  call test_fixture_end(fx)
end subroutine test_inactive


!> The conversion of an energy flux per unit mass in MKS units [m3 s-3] to the internal units [H Z2 T-3] in
!! Boussinesq mode, as the maximum energy available to a layer
real function to_max_tke(fx, x)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  real,                    intent(in) :: x  !< An energy flux in MKS units [m3 s-3]

  to_max_tke = x * (fx%GV%m_to_H * fx%US%m_to_Z**2 * fx%US%T_to_s**3)
end function to_max_tke

!> The conversion of the time-invariant energy coefficient from the internal units, [R Z4 H-1 T-2], to kg s-2
real function coef_to_mks(fx)
  type(test_fixture_type), intent(in) :: fx !< The model setup

  coef_to_mks = fx%US%R_to_kg_m3 * fx%US%Z_to_m**4 * fx%US%s_to_T**2 / fx%GV%H_to_m
end function coef_to_mks

!> The parameters are read with their units and defaults, and the arrays of the scheme are set up
subroutine test_init_params(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(tm_case), target :: c ! The state and structures of the test
  integer :: i, j ! Indices
  real :: U, h2, coef ! The tidal speed [m s-1], roughness [m2] and the energy coefficient [kg s-2]

  call begin(fx, c, "tm_init_defaults", [character(len=60) :: 'INT_TIDE_DISSIPATION = True', 'UTIDE = 0.1'])
  call check(error, fx%G%isc == first_col .and. fx%G%jsc == first_col, .true., &
             more="the first column index of the grid")
  call check(error, c%active, .true., more="tidal mixing is active with INT_TIDE_DISSIPATION")
  call check(error, c%CS%int_tide_dissipation, .true., more="the scheme flag is set")
  call check(error, c%CS%use_CVMix_tidal, .false., more="CVMix is not used")
  call check(error, c%CS%Int_tide_profile, 1, more="default INT_TIDE_PROFILE is STLAURENT_02, coded as 1")
  call check(error, c%CS%Lee_wave_dissipation, .false., more="default LEE_WAVE_DISSIPATION")
  call check(error, c%CS%Lowmode_itidal_dissipation, .false., more="default INT_TIDE_LOWMODE_DISSIPATION")
  call check_real(error, c%CS%Int_tide_decay_scale * fx%US%Z_to_m, 500.0, more="default INT_TIDE_DECAY_SCALE [m]")
  call check_real(error, c%CS%Mu_itides, 0.2, more="default MU_ITIDES")
  call check_real(error, c%CS%Gamma_itides, 0.3333, more="default GAMMA_ITIDES")
  call check_real(error, c%CS%min_zbot_itides, 0.0, more="default MIN_ZBOT_ITIDES")
  call check_real(error, c%CS%kappa_itides * fx%US%m_to_Z, kappa_default, rel=.true., thr=1.0e-12, &
                  more="default KAPPA_ITIDES [m-1]")
  call check_real(error, c%CS%utide * (fx%US%Z_to_m * fx%US%s_to_T), 0.1, rel=.true., thr=1.0e-12, more="UTIDE [m s-1]")
  call check_real(error, c%CS%kappa_h2_factor, 1.0, more="default KAPPA_H2_FACTOR")
  call check_real(error, c%CS%TKE_itide_max * fx%US%RZ3_T3_to_W_m2, 1.0e3, rel=.true., thr=1.0e-12, &
                  more="default TKE_ITIDE_MAX [W m-2]")
  call check(error, c%CS%tidal_answer_date, 99991231, more="default TIDAL_MIXING_ANSWER_DATE")
  call check(error, associated(c%CS%diag), .true., more="the diagnostic handle is stored")
  call check(error, c%CS%id_Kd_itidal > 0, .false., more="no diagnostics are requested")
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    h2 = h2_at(fx, i, j) ; U = 0.1
    coef = 0.5 * kappa_default * h2 * U**2 * (fx%GV%Rho0 * fx%US%R_to_kg_m3)
    call check_real(error, c%CS%TKE_itidal(i,j) * coef_to_mks(fx), coef, rel=.true., thr=1.0e-10, &
                    more="time-invariant energy coefficient [kg s-2], column "//to_string(i)//","//to_string(j))
    call check_real(error, c%CS%tideamp(i,j) * (fx%US%Z_to_m * fx%US%s_to_T), 0.1, rel=.true., thr=1.0e-12, &
                    more="the constant tidal speed is used")
  enddo ; enddo
  call finish(fx, c)

  call begin(fx, c, "tm_init_overrides", [character(len=60) :: 'INT_TIDE_DISSIPATION = True', 'UTIDE = 0.2', &
      'INT_TIDE_DECAY_SCALE = 300.0', 'MU_ITIDES = 0.25', 'GAMMA_ITIDES = 0.4', 'MIN_ZBOT_ITIDES = 10.0', &
      'KAPPA_ITIDES = 1.0e-3', 'KAPPA_H2_FACTOR = 2.0', 'TKE_ITIDE_MAX = 7.5', 'INT_TIDE_PROFILE = "POLZIN_09"', &
      'TIDAL_MIXING_ANSWER_DATE = 20180101', 'REMAPPING_ANSWER_DATE = 20190101', 'NU_POLZIN = 0.05', &
      'NBOTREF_POLZIN = 1.0e-3', 'POLZIN_DECAY_SCALE_FACTOR = 1.5', 'POLZIN_SCALE_MAX_FACTOR = 0.8', &
      'POLZIN_MIN_DECAY_SCALE = 12.0'])
  call check(error, c%CS%Int_tide_profile, 2, more="INT_TIDE_PROFILE POLZIN_09, coded as 2")
  call check_real(error, c%CS%Int_tide_decay_scale * fx%US%Z_to_m, 300.0, more="INT_TIDE_DECAY_SCALE [m]")
  call check_real(error, c%CS%Mu_itides, 0.25, more="MU_ITIDES")
  call check_real(error, c%CS%Gamma_itides, 0.4, more="GAMMA_ITIDES")
  call check_real(error, c%CS%min_zbot_itides * fx%US%Z_to_m, 10.0, rel=.true., thr=1.0e-12, more="MIN_ZBOT_ITIDES [m]")
  call check_real(error, c%CS%kappa_itides * fx%US%m_to_Z, 1.0e-3, rel=.true., thr=1.0e-12, more="KAPPA_ITIDES [m-1]")
  call check_real(error, c%CS%kappa_h2_factor, 2.0, more="KAPPA_H2_FACTOR")
  call check_real(error, c%CS%TKE_itide_max * fx%US%RZ3_T3_to_W_m2, 7.5, rel=.true., thr=1.0e-12, &
                  more="TKE_ITIDE_MAX [W m-2]")
  call check(error, c%CS%tidal_answer_date, 20180101, more="TIDAL_MIXING_ANSWER_DATE")
  call check(error, c%CS%remap_answer_date, 20190101, more="REMAPPING_ANSWER_DATE")
  call check_real(error, c%CS%Nu_Polzin, 0.05, more="NU_POLZIN")
  call check_real(error, c%CS%Nbotref_Polzin * fx%US%s_to_T, 1.0e-3, rel=.true., thr=1.0e-12, &
                  more="NBOTREF_POLZIN [s-1]")
  call check_real(error, c%CS%Polzin_decay_scale_factor, 1.5, more="POLZIN_DECAY_SCALE_FACTOR")
  call check_real(error, c%CS%Polzin_decay_scale_max_factor, 0.8, more="POLZIN_SCALE_MAX_FACTOR")
  call check_real(error, c%CS%Polzin_min_decay_scale * fx%US%Z_to_m, 12.0, rel=.true., thr=1.0e-12, &
                  more="POLZIN_MIN_DECAY_SCALE [m]")
  call finish(fx, c)
end subroutine test_init_params

!> The roughness that is read from the file is limited to a fraction of the depth, by default 0.1 times 1000 m,
!! and is returned as an amplitude.  The tidal speed can be read from a file.
subroutine test_init_roughness(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(tm_case), target :: c ! The state and structures of the test
  real, allocatable :: h_amp(:) ! The roughness amplitude returned by the module [Z ~> m]
  integer :: i, j ! Indices
  real :: h2 ! The expected squared roughness [m2]

  allocate(h_amp(1:0))
  ! The file has 10 times the roughness of the other tests, from 25000 to 36000 m2, so that it is limited to
  ! 10000 m2 by default and not at all with a limit of 0.2 of the depth, 40000 m2.
  call begin(fx, c, "tm_rough_default", [character(len=60) :: 'INT_TIDE_DISSIPATION = True'], h2_scale=10.0)
  deallocate(h_amp) ; allocate(h_amp(fx%G%isd:fx%G%ied))
  do j=fx%G%jsc,fx%G%jec
    call tidal_mixing_h_amp(h_amp, fx%G, j, c%CS)
    do i=fx%G%isc,fx%G%iec
      call check_real(error, h_amp(i) * fx%US%Z_to_m, 100.0, rel=.true., thr=1.0e-12, &
                      more="the roughness amplitude is limited to 0.1 of the depth, column "//to_string(i))
    enddo
  enddo
  call finish(fx, c)

  call begin(fx, c, "tm_rough_larger", [character(len=60) :: 'INT_TIDE_DISSIPATION = True', &
             'FRACTIONAL_ROUGHNESS_MAX = 0.2'], h2_scale=10.0)
  do j=fx%G%jsc,fx%G%jec
    call tidal_mixing_h_amp(h_amp, fx%G, j, c%CS)
    do i=fx%G%isc,fx%G%iec
      h2 = 10.0 * (h2_ref + 100.0 * real(i - fx%G%isc) + 400.0 * real(j - fx%G%jsc))
      call check_real(error, h_amp(i) * fx%US%Z_to_m, sqrt(h2), rel=.true., thr=1.0e-12, &
                      more="the roughness amplitude with a higher limit, column "//to_string(i)//","//to_string(j))
    enddo
  enddo
  call finish(fx, c)

  call begin(fx, c, "tm_rough_nolimit", [character(len=60) :: 'INT_TIDE_DISSIPATION = True', &
             'FRACTIONAL_ROUGHNESS_MAX = -1.0', 'TIDAL_MIXING_ANSWER_DATE = 20180101'], h2_scale=1000.0)
  call tidal_mixing_h_amp(h_amp, fx%G, fx%G%jsc, c%CS)
  call check_real(error, h_amp(fx%G%isc) * fx%US%Z_to_m, sqrt(1000.0 * h2_ref), rel=.true., thr=1.0e-12, &
                  more="no limit on the roughness with a negative maximum")
  call finish(fx, c)

  call begin(fx, c, "tm_rough_old", [character(len=60) :: 'INT_TIDE_DISSIPATION = True', &
             'TIDAL_MIXING_ANSWER_DATE = 20180101'], h2_scale=10.0)
  call tidal_mixing_h_amp(h_amp, fx%G, fx%G%jsc, c%CS)
  call check_real(error, h_amp(fx%G%isc) * fx%US%Z_to_m, 100.0, rel=.true., thr=1.0e-12, &
                  more="the roughness amplitude is limited to 0.1 of the depth with the 2018 answers")
  call finish(fx, c)

  call begin(fx, c, "tm_tideamp_file", [character(len=60) :: 'INT_TIDE_DISSIPATION = True', 'READ_TIDEAMP = True', &
             'TIDEAMP_FILE = "tm_tideamp_file_amp.nc"'], amp=[0.05, 0.01, 0.02])
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real(error, c%CS%tideamp(i,j) * (fx%US%Z_to_m * fx%US%s_to_T), &
                    0.05 + 0.01 * real(i - fx%G%isc) + 0.02 * real(j - fx%G%jsc), rel=.true., thr=1.0e-12, &
                    more="tidal speed from the file, column "//to_string(i)//","//to_string(j))
  enddo ; enddo
  call finish(fx, c)

  call begin(fx, c, "tm_cvmix_hamp", [character(len=60) :: 'USE_CVMix_TIDAL = True', 'TIDAL_ENERGY_TYPE = "Jayne"', &
             'TIDAL_ENERGY_FILE = "tm_cvmix_hamp_E.nc"'], no_h2=.true., tide_E=[1.0e-3, 0.0, 0.0])
  call tidal_mixing_h_amp(h_amp, fx%G, fx%G%jsc, c%CS)
  call check_real(error, maxval(abs(h_amp)), 0.0, thr=0.0, more="no roughness amplitude with CVMix")
  call check(error, c%CS%use_CVMix_tidal, .true., more="CVMix tidal mixing is on")
  call check(error, c%CS%int_tide_dissipation, .true., more="INT_TIDE_DISSIPATION follows USE_CVMIX_TIDAL")
  call check(error, c%CS%CVMix_tidal_scheme, 1, more="the default CVMix scheme is Simmons, coded as 1")
  call check_real(error, c%CS%tidal_max_coef * fx%US%Z_to_m**2 * fx%US%s_to_T, 5.0e-3, rel=.true., thr=1.0e-12, &
                  more="default TIDAL_MAX_COEF [m2 s-1]")
  call check_real(error, c%CS%tidal_diss_lim_tc, 0.0, more="default TIDAL_DISS_LIM_TC")
  call check_real(error, c%CS%min_thickness * fx%US%Z_to_m, 1.0e-3, rel=.true., thr=1.0e-12, &
                  more="minimum thickness [m]")
  call check(error, allocated(c%CS%tidal_qe_2d), .true., more="the Jayne energy is stored")
  call check_real(error, c%CS%tidal_qe_2d(fx%G%isc,fx%G%jsc) * fx%US%RZ3_T3_to_W_m2, gamma_default * 1.0e-3, &
                  rel=.true., thr=1.0e-12, more="stored energy is the local fraction times the input [W m-2]")
  call finish(fx, c)
  call check(error, allocated(c%CS%tidal_qe_2d), .false., more="the energy is deallocated by the end routine")
  deallocate(h_amp)
end subroutine test_init_roughness

!> St. Laurent profile: the diffusivity of a layer is the energy dissipated in it over N2 dz, which is the difference
!! of the exponentially decaying vertical flux between the bottom and the top of the layer, and the profile is
!! normalized to the flux at the bottom, so that the fluxes through the layers and the top layer, which does
!! not mix, add up to the energy that was input.
subroutine test_stlaurent(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(tm_case), target :: c ! The state and structures of the test
  real :: Kd_lay(nz), Kd_int(nz+1) ! The expected diffusivities [m2 s-1]
  real :: F0, Inv, h2, dissipated ! The energy flux [m3 s-3], the profile normalization [nondim], roughness [m2] and
                                  ! the energy that is dissipated in the layers [m3 s-3]
  integer :: i, j ! Indices

  call begin(fx, c, "tm_stlaurent", [character(len=60) :: 'INT_TIDE_DISSIPATION = True', 'UTIDE = 0.1'])
  call run_mixing(fx, c)
  Inv = 1.0 / (1.0 - exp(-real(nz) * dz_m / zeta_default))
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    h2 = h2_at(fx, i, j)
    F0 = f0_expected(kappa_default, h2, 0.1, N2_ref, mu_default, gamma_default)
    call layer_kd_expected(F0, N2_ref, .true., zeta_default, Kd_lay, Kd_int)
    call check_column(error, fx, c, i, j, Kd_lay, Kd_int, "St. Laurent profile")
    ! The layers dissipate F0 Inv (1 - exp(-4 dz / zeta)); the rest of the energy, F0 Inv (exp(-4 dz / zeta) -
    ! exp(-5 dz / zeta)), is in the top layer, which does not mix.
    dissipated = sum(Kd_lay) * N2_ref * dz_m
    call check_real(error, sum(c%Kd_lay(i,j,:)) * c%conv * N2_ref * dz_m, dissipated, rel=.true., thr=1.0e-9, &
                    more="dissipated energy of the layers, column "//to_string(i)//","//to_string(j))
    call check_real(error, dissipated + F0 * Inv * (exp(-4.0 * dz_m / zeta_default) - &
                    exp(-5.0 * dz_m / zeta_default)), F0, rel=.true., thr=1.0e-9, &
                    more="the energy in the layers and in the top layer is the energy input")
  enddo ; enddo
  call check(error, c%Kd_lay(fx%G%isc,fx%G%jsc,1) == 0.0, .true., more="the top layer is not mixed")
  call check(error, c%Kd_lay(fx%G%isc,fx%G%jsc,nz) == 0.0, .true., more="the bottom layer is not mixed")
  call check(error, c%Kd_lay(fx%G%isc,fx%G%jsc,nz-1) > c%Kd_lay(fx%G%isc,fx%G%jsc,nz-2), .true., &
             more="the diffusivity decays upward from the bottom")
  call check(error, c%Kd_lay(fx%G%isc,fx%G%jsc,nz-2) > c%Kd_lay(fx%G%isc,fx%G%jsc,nz-3), .true., &
             more="the diffusivity decays upward from the bottom, above the first layer")
  call check_real(error, c%Kd_lay(fx%G%isc,fx%G%jsc,nz-3) / c%Kd_lay(fx%G%isc,fx%G%jsc,nz-2), &
                  exp(-dz_m / zeta_default), rel=.true., thr=1.0e-9, &
                  more="the diffusivity of adjacent layers has a ratio of exp(-dz / zeta)")
  call check_real(error, sum(c%Kv(fx%G%isd:fx%G%ied,:,:)), 0.0, thr=0.0, more="the viscosity is not changed")
  call finish(fx, c)
end subroutine test_stlaurent

!> The diffusivity is proportional to the energy flux, so it is proportional to the square of the tidal amplitude,
!! the local dissipation fraction and the efficiency and to the bottom buoyancy frequency, and is zero without tides.
subroutine test_scaling(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(tm_case), target :: c ! The state and structures of the test
  real :: Kd1(nz), Kd2(nz) ! The diffusivities of the layers of the column at the first point, for two runs [m2 s-1]
  integer :: i0, j0 ! The index of the column

  i0 = first_col ; j0 = first_col ! The first column of the domain, which is checked in the first init test
  call begin(fx, c, "tm_scaling_a", [character(len=60) :: 'INT_TIDE_DISSIPATION = True', 'UTIDE = 0.1'])
  call run_mixing(fx, c)
  Kd1(:) = c%Kd_lay(i0,j0,:) * c%conv
  call finish(fx, c)

  call begin(fx, c, "tm_scaling_b", [character(len=60) :: 'INT_TIDE_DISSIPATION = True', 'UTIDE = 0.3'])
  call run_mixing(fx, c)
  Kd2(:) = c%Kd_lay(i0,j0,:) * c%conv
  call check_real_array(error, Kd2, 9.0 * Kd1, thr=1.0e-9 * maxval(Kd2), &
                        more="three times the tidal speed gives nine times the diffusivity")
  call finish(fx, c)

  call begin(fx, c, "tm_scaling_c", [character(len=60) :: 'INT_TIDE_DISSIPATION = True', 'UTIDE = 0.1', &
                                     'MU_ITIDES = 0.1', 'GAMMA_ITIDES = 0.6666'])
  call run_mixing(fx, c)
  Kd2(:) = c%Kd_lay(i0,j0,:) * c%conv
  call check_real_array(error, Kd2, Kd1 * (0.1 * 0.6666) / (0.2 * 0.3333), thr=1.0e-9 * maxval(Kd1), &
                        more="the diffusivity is proportional to the efficiency and the local fraction")
  call finish(fx, c)

  call begin(fx, c, "tm_scaling_d", [character(len=60) :: 'INT_TIDE_DISSIPATION = True', 'UTIDE = 0.1'])
  c%N2_bot(:) = 4.0 * c%N2_bot(:)
  call run_mixing(fx, c)
  Kd2(:) = c%Kd_lay(i0,j0,:) * c%conv
  call check_real_array(error, Kd2, 2.0 * Kd1, thr=1.0e-9 * maxval(Kd1), &
                        more="four times the bottom N2 gives twice the diffusivity, as the flux is proportional to N")
  call finish(fx, c)

  call begin(fx, c, "tm_scaling_e", [character(len=60) :: 'INT_TIDE_DISSIPATION = True'])
  call run_mixing(fx, c)
  call check_real(error, maxval(abs(c%Kd_lay)) + maxval(abs(c%Kd_int)), 0.0, thr=0.0, &
                  more="the default tidal speed of zero gives no diffusivity")
  call finish(fx, c)
end subroutine test_scaling

!> The energy input is limited by TKE_ITIDE_MAX, and where the ocean is shallower than MIN_ZBOT_ITIDES there is none.
subroutine test_limits(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(tm_case), target :: c ! The state and structures of the test
  real :: Kd_lay(nz), Kd_int(nz+1) ! The expected diffusivities [m2 s-1]
  real :: E, F0 ! The energy flux [W m-2] and the energy for mixing [m3 s-3]
  integer :: i, j ! Indices

  call begin(fx, c, "tm_limit_max", [character(len=60) :: 'INT_TIDE_DISSIPATION = True', 'UTIDE = 0.1', &
                                     'TKE_ITIDE_MAX = 0.03'])
  call run_mixing(fx, c)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    ! The energy flux is 0.0257 W m-2 for the roughness of the first column and exceeds 0.03 W m-2 for the others.
    E = min(0.5 * kappa_default * h2_at(fx, i, j) * 0.1**2 * sqrt(N2_ref) * (fx%GV%Rho0 * fx%US%R_to_kg_m3), 0.03)
    F0 = mu_default * gamma_default * E / (fx%GV%Rho0 * fx%US%R_to_kg_m3)
    call layer_kd_expected(F0, N2_ref, .true., zeta_default, Kd_lay, Kd_int)
    call check_column(error, fx, c, i, j, Kd_lay, Kd_int, "TKE_ITIDE_MAX")
  enddo ; enddo
  call check(error, 0.5 * kappa_default * h2_at(fx, fx%G%iec, fx%G%jec) * 0.1**2 * sqrt(N2_ref) * &
             (fx%GV%Rho0 * fx%US%R_to_kg_m3) > 0.03, .true., more="the energy flux of the last column is limited")
  call check(error, 0.5 * kappa_default * h2_at(fx, fx%G%isc, fx%G%jsc) * 0.1**2 * sqrt(N2_ref) * &
             (fx%GV%Rho0 * fx%US%R_to_kg_m3) < 0.03, .true., more="the energy flux of the first column is not limited")
  call finish(fx, c)

  call begin(fx, c, "tm_limit_depth", [character(len=60) :: 'INT_TIDE_DISSIPATION = True', 'UTIDE = 0.1', &
                                       'MIN_ZBOT_ITIDES = 1500.0'])
  call run_mixing(fx, c)
  call check_real(error, maxval(abs(c%Kd_lay)) + maxval(abs(c%Kd_int)), 0.0, thr=0.0, &
                  more="no mixing where the ocean is shallower than MIN_ZBOT_ITIDES")
  call finish(fx, c)
end subroutine test_limits

!> The mixing in a layer is limited by the energy available to it, layers with no energy available are skipped, and
!! the increment of diffusivity can be limited.
subroutine test_max_tke(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(tm_case), target :: c ! The state and structures of the test
  real :: Kd_lay(nz), Kd_int(nz+1), Kd_lim(nz) ! The expected diffusivities [m2 s-1]
  real :: F0, Inv, lay2 ! The energy flux [m3 s-3], the profile normalization [nondim], and the energy of
                    ! layer 4 [m3 s-3]
  integer :: i0, j0, k ! The index of the column and a layer index

  i0 = first_col ; j0 = first_col ! The first column of the domain, which is checked in the first init test
  F0 = f0_expected(kappa_default, h2_ref, 0.1, N2_ref, mu_default, gamma_default)
  Inv = 1.0 / (1.0 - exp(-real(nz) * dz_m / zeta_default))
  call layer_kd_expected(F0, N2_ref, .true., zeta_default, Kd_lay, Kd_int)

  ! The layer above the bottom is allowed a quarter of the energy it would use, so the next layer up gets the rest of it
  call begin(fx, c, "tm_max_tke", [character(len=60) :: 'INT_TIDE_DISSIPATION = True', 'UTIDE = 0.1'])
  lay2 = Kd_lay(nz-1) * N2_ref * dz_m
  c%max_TKE(:,nz-1) = to_max_tke(fx, 0.25 * lay2)
  call run_mixing(fx, c)
  Kd_lim(:) = Kd_lay(:)
  Kd_lim(nz-1) = 0.25 * Kd_lay(nz-1)
  Kd_lim(nz-2) = Kd_lay(nz-2) + 0.75 * Kd_lay(nz-1)
  call check_real_array(error, c%Kd_lay(i0,j0,:) * c%conv, Kd_lim, thr=1.0e-9 * maxval(Kd_lay), &
                        more="the energy that a layer cannot use is available to the layer above")
  call finish(fx, c)

  ! A layer with no energy available is skipped
  call begin(fx, c, "tm_max_tke_zero", [character(len=60) :: 'INT_TIDE_DISSIPATION = True', 'UTIDE = 0.1'])
  c%max_TKE(:,2) = 0.0
  call run_mixing(fx, c)
  Kd_lim(:) = Kd_lay(:) ; Kd_lim(2) = 0.0
  call check_real_array(error, c%Kd_lay(i0,j0,:) * c%conv, Kd_lim, thr=1.0e-9 * maxval(Kd_lay), &
                        more="a layer with no available energy gets no diffusivity")
  call check_real(error, c%Kd_int(i0,j0,2) * c%conv, 0.0, thr=0.0, &
                  more="the interface above a skipped layer has no diffusivity, as the layer above it is not mixed")
  call check_real(error, c%Kd_int(i0,j0,3) * c%conv, 0.5 * Kd_lay(3), rel=.true., thr=1.0e-9, &
                  more="the interface below a skipped layer only gets half the diffusivity of the layer below it")
  call finish(fx, c)

  ! The increment of diffusivity is limited
  call begin(fx, c, "tm_max_kd", [character(len=60) :: 'INT_TIDE_DISSIPATION = True', 'UTIDE = 0.1'])
  c%Kd_max = 0.5 * maxval(Kd_lay) * fx%GV%m2_s_to_HZ_T
  call run_mixing(fx, c)
  do k=1,nz ; Kd_lim(k) = min(Kd_lay(k), 0.5 * maxval(Kd_lay)) ; enddo
  call check_real_array(error, c%Kd_lay(i0,j0,:) * c%conv, Kd_lim, thr=1.0e-9 * maxval(Kd_lay), &
                        more="the diffusivity of a layer is limited by the maximum increment")
  call check_real(error, c%Kd_int(i0,j0,nz-1) * c%conv, 0.5 * (Kd_lim(nz-1) + Kd_lim(nz-2)), rel=.true., thr=1.0e-9, &
                  more="the interface diffusivity is made of the limited increments of the layers")
  call finish(fx, c)
end subroutine test_max_tke

!> The decay scale of the Polzin profile with a uniform stratification, in meters: the product of the factor, nu, the
!! square of the reference buoyancy frequency and the tidal speed over the product of the square of the
!! wavenumber, the roughness, the buoyancy frequency and its mean value, and limited to the depth times the factor.
real function z0_polzin(nu, Nref, fac, max_fac, kappa, h2, U, N2)
  real, intent(in) :: nu !< The Polzin constant NU_POLZIN [nondim]
  real, intent(in) :: Nref !< The reference buoyancy frequency at the bottom [s-1]
  real, intent(in) :: fac !< The scaling of the decay scale [nondim]
  real, intent(in) :: max_fac !< The limit of the decay scale as a fraction of the depth [nondim]
  real, intent(in) :: kappa !< The topographic wavenumber [m-1]
  real, intent(in) :: h2 !< The squared roughness [m2]
  real, intent(in) :: U !< The tidal speed [m s-1]
  real, intent(in) :: N2 !< The squared buoyancy frequency, which is uniform [s-2]

  z0_polzin = min((fac * nu * Nref**2 * U) / (kappa**2 * h2 * sqrt(N2) * N2), max_fac * real(nz) * dz_m)
end function z0_polzin

!> Polzin profile of a uniformly stratified column: the flux decays algebraically with height, z0 / (z0 + z), with a
!! decay scale z0 that depends on the roughness, tidal speed and stratification, and is normalized to the energy
!! input.  The 2018 answer date is expected to give the same results for a uniform stratification.
subroutine test_polzin(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(tm_case), target :: c ! The state and structures of the test
  real :: Kd_lay(nz), Kd_int(nz+1) ! The expected diffusivities [m2 s-1]
  real :: F0, z0, h2 ! The energy flux [m3 s-3], the decay scale [m] and the roughness [m2]
  integer :: i, j, n ! Indices

  do n=1,3
    select case (n)
      case (1) ; call begin(fx, c, "tm_polzin_a", [character(len=60) :: 'INT_TIDE_DISSIPATION = True', 'UTIDE = 0.1', &
                                                    'INT_TIDE_PROFILE = "POLZIN_09"'])
      case (2) ; call begin(fx, c, "tm_polzin_b", [character(len=60) :: 'INT_TIDE_DISSIPATION = True', 'UTIDE = 0.1', &
                                                    'INT_TIDE_PROFILE = "POLZIN_09"', &
                                                    'TIDAL_MIXING_ANSWER_DATE = 20180101'])
      case (3) ; call begin(fx, c, "tm_polzin_c", [character(len=60) :: 'INT_TIDE_DISSIPATION = True', 'UTIDE = 0.1', &
                                                    'INT_TIDE_PROFILE = "POLZIN_09"', 'NU_POLZIN = 0.05', &
                                                    'NBOTREF_POLZIN = 1.0e-3', 'POLZIN_DECAY_SCALE_FACTOR = 1.5'])
    end select
    call run_mixing(fx, c)
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      h2 = h2_at(fx, i, j)
      F0 = f0_expected(kappa_default, h2, 0.1, N2_ref, mu_default, gamma_default)
      if (n == 3) then
        z0 = z0_polzin(0.05, 1.0e-3, 1.5, 1.0, kappa_default, h2, 0.1, N2_ref)
      else
        z0 = z0_polzin(0.0697, 9.61e-4, 1.0, 1.0, kappa_default, h2, 0.1, N2_ref)
      endif
      call layer_kd_expected(F0, N2_ref, .false., z0, Kd_lay, Kd_int)
      call check_column(error, fx, c, i, j, Kd_lay, Kd_int, "Polzin profile, case "//to_string(n)//", z0 = "// &
                        to_string(z0))
    enddo ; enddo
    call finish(fx, c)
  enddo
  call check(error, z0_polzin(0.0697, 9.61e-4, 1.0, 1.0, kappa_default, h2_ref, 0.1, N2_ref) < 400.0, .true., &
             more="the decay scale of the test is less than its limit of the depth")
end subroutine test_polzin

!> The Polzin decay scale is limited to POLZIN_SCALE_MAX_FACTOR times the depth, and with the 2018 answers it
!! is also not less than POLZIN_MIN_DECAY_SCALE.
subroutine test_polzin_limits(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(tm_case), target :: c ! The state and structures of the test
  real :: Kd_lay(nz), Kd_int(nz+1) ! The expected diffusivities [m2 s-1]
  real :: F0, h2 ! The energy flux [m3 s-3] and the roughness [m2]
  integer :: i, j ! Indices

  call begin(fx, c, "tm_polzin_max", [character(len=60) :: 'INT_TIDE_DISSIPATION = True', 'UTIDE = 0.1', &
                                      'INT_TIDE_PROFILE = "POLZIN_09"', 'POLZIN_SCALE_MAX_FACTOR = 0.2'])
  call run_mixing(fx, c)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    h2 = h2_at(fx, i, j)
    F0 = f0_expected(kappa_default, h2, 0.1, N2_ref, mu_default, gamma_default)
    call layer_kd_expected(F0, N2_ref, .false., 100.0, Kd_lay, Kd_int)
    call check_column(error, fx, c, i, j, Kd_lay, Kd_int, "Polzin decay scale limited to 0.2 of the depth")
  enddo ; enddo
  call finish(fx, c)

  call begin(fx, c, "tm_polzin_max_old", [character(len=60) :: 'INT_TIDE_DISSIPATION = True', 'UTIDE = 0.1', &
             'INT_TIDE_PROFILE = "POLZIN_09"', 'POLZIN_SCALE_MAX_FACTOR = 0.2', 'TIDAL_MIXING_ANSWER_DATE = 20180101'])
  call run_mixing(fx, c)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    h2 = h2_at(fx, i, j)
    F0 = f0_expected(kappa_default, h2, 0.1, N2_ref, mu_default, gamma_default)
    call layer_kd_expected(F0, N2_ref, .false., 100.0, Kd_lay, Kd_int)
    call check_column(error, fx, c, i, j, Kd_lay, Kd_int, "2018 Polzin decay scale limited to 0.2 of the depth")
  enddo ; enddo
  call finish(fx, c)

  call begin(fx, c, "tm_polzin_min_old", [character(len=60) :: 'INT_TIDE_DISSIPATION = True', 'UTIDE = 0.1', &
             'INT_TIDE_PROFILE = "POLZIN_09"', 'POLZIN_MIN_DECAY_SCALE = 300.0', 'TIDAL_MIXING_ANSWER_DATE = 20180101'])
  call run_mixing(fx, c)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    h2 = h2_at(fx, i, j)
    F0 = f0_expected(kappa_default, h2, 0.1, N2_ref, mu_default, gamma_default)
    call layer_kd_expected(F0, N2_ref, .false., 300.0, Kd_lay, Kd_int)
    call check_column(error, fx, c, i, j, Kd_lay, Kd_int, "2018 Polzin decay scale of at least 300 m")
  enddo ; enddo
  call finish(fx, c)

  ! Without tides, the decay scale is the largest allowed, which is the depth, and there is no energy input.
  call begin(fx, c, "tm_polzin_none", [character(len=60) :: 'INT_TIDE_DISSIPATION = True', &
                                       'INT_TIDE_PROFILE = "POLZIN_09"'])
  call run_mixing(fx, c)
  call check_real(error, maxval(abs(c%Kd_lay)) + maxval(abs(c%Kd_int)), 0.0, thr=0.0, &
                  more="no diffusivity from the Polzin profile without tides")
  call finish(fx, c)
end subroutine test_polzin_limits

!> The Polzin profile uses a vertical coordinate that is stretched by the stratification (the WKB scaling), so
!! that the flux decays as z0 / (z0 + z*) with z* the integral of N2 / mean(N2) from the bottom.
subroutine test_polzin_wkb(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(tm_case), target :: c ! The state and structures of the test
  real :: N2_int(nz+1), N2_lay(nz) ! The squared buoyancy frequency at the interfaces and the layers [s-2]
  real :: zs(nz+1), Kd_lay(nz), Kd_int(nz+1) ! The scaled height above the bottom [m] and the expected
                                              ! diffusivities [m2 s-1]
  real :: N2m, Nb2, F0, z0, Inv, h2 ! The mean N2 [s-2], the bottom N2 [s-2], the energy flux [m3 s-3], the decay scale
                                    ! [m], the profile normalization [nondim] and the roughness [m2]
  integer :: i0, j0, k ! The index of the column and a layer index

  i0 = first_col ; j0 = first_col ! The first column of the domain, which is checked in the first init test
  N2_int = [1.0, 8.0, 6.0, 4.0, 2.0, 1.0] * 1.0e-5
  do k=1,nz ; N2_lay(k) = 0.5 * (N2_int(k) + N2_int(k+1)) ; enddo
  N2m = sum(N2_lay) / real(nz)
  Nb2 = N2_int(nz)
  call begin(fx, c, "tm_polzin_wkb", [character(len=60) :: 'INT_TIDE_DISSIPATION = True', 'UTIDE = 0.1', &
                                      'INT_TIDE_PROFILE = "POLZIN_09"'])
  call set_stratification(fx, c, N2_int)
  call run_mixing(fx, c)
  h2 = h2_at(fx, i0, j0)
  F0 = f0_expected(kappa_default, h2, 0.1, Nb2, mu_default, gamma_default)
  ! The decay scale in stretched coordinates is z0 N2m / Nb2, with z0 the unstretched one from the bottom
  ! stratification.
  z0 = (0.0697 * 9.61e-4**2 * 0.1) / (kappa_default**2 * h2 * sqrt(Nb2) * N2m)
  Inv = z0 / (real(nz) * dz_m) + 1.0
  zs(nz+1) = 0.0
  do k=nz,2,-1 ; zs(k) = zs(k+1) + dz_m * N2_lay(k) / N2m ; enddo
  Kd_lay(:) = 0.0
  do k=2,nz-1
    if (k == nz-1) then
      Kd_lay(k) = F0 * Inv * (1.0 - z0 / (z0 + zs(k))) / (N2_lay(k) * dz_m)
    else
      Kd_lay(k) = F0 * Inv * (z0 / (z0 + zs(k+1)) - z0 / (z0 + zs(k))) / (N2_lay(k) * dz_m)
    endif
  enddo
  Kd_int(:) = 0.0
  do k=2,nz-1
    Kd_int(k) = Kd_int(k) + 0.5 * Kd_lay(k)
    Kd_int(k+1) = Kd_int(k+1) + 0.5 * Kd_lay(k)
  enddo
  call check_column(error, fx, c, i0, j0, Kd_lay, Kd_int, "Polzin profile with a non-uniform stratification")
  call check(error, z0 < real(nz) * dz_m, .true., more="the decay scale of the test is within its limit")
  call check_real(error, sum(Kd_lay(2:nz-1) * N2_lay(2:nz-1)) * dz_m, F0 * Inv * zs(2) / (z0 + zs(2)), rel=.true., &
                  thr=1.0e-9, more="energy dissipated in the layers is the decrease of the flux from the bottom")
  call finish(fx, c)
end subroutine test_polzin_wkb

!> Lee wave mixing uses the energy input from a file, with its own local fraction and decay scale, and the
!! internal tide energy of the same column adds to it.
subroutine test_lee(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(tm_case), target :: c ! The state and structures of the test
  real :: Kd_lay(nz), Kd_int(nz+1) ! The expected diffusivities [m2 s-1]
  real :: F0, E ! The energy flux [m3 s-3] and the input energy [W m-2]
  integer :: i, j ! Indices

  call begin(fx, c, "tm_lee", [character(len=60) :: 'INT_TIDE_DISSIPATION = True', 'LEE_WAVE_DISSIPATION = True', &
             'NIKURASHIN_TKE_INPUT_FILE = "tm_lee_lee.nc"', 'GAMMA_NIKURASHIN = 0.4', 'NIKURASHIN_SCALE = 2.0', &
             'DECAY_SCALE_FACTOR_LEE = 0.5'], lee=[2.0e-3, 5.0e-4, 1.0e-3])
  call check_real(error, c%CS%Gamma_lee, 0.4, more="GAMMA_NIKURASHIN")
  call check_real(error, c%CS%Decay_scale_factor_lee, 0.5, more="DECAY_SCALE_FACTOR_LEE")
  call check(error, c%CS%Lee_wave_dissipation, .true., more="LEE_WAVE_DISSIPATION")
  call check_real(error, c%CS%TKE_Niku(fx%G%isc+1,fx%G%jsc+2) * fx%US%RZ3_T3_to_W_m2, &
                  2.0 * (2.0e-3 + 5.0e-4 + 2.0e-3), &
                  rel=.true., thr=1.0e-12, more="lee wave energy read from the file with NIKURASHIN_SCALE [W m-2]")
  call run_mixing(fx, c)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    E = 2.0 * (2.0e-3 + 5.0e-4 * real(i - fx%G%isc) + 1.0e-3 * real(j - fx%G%jsc))
    F0 = mu_default * 0.4 * E / (fx%GV%Rho0 * fx%US%R_to_kg_m3)
    call layer_kd_expected(F0, N2_ref, .true., 0.5 * zeta_default, Kd_lay, Kd_int)
    call check_column(error, fx, c, i, j, Kd_lay, Kd_int, "lee wave mixing")
  enddo ; enddo
  call finish(fx, c)
end subroutine test_lee

!> With both sources the diffusivity is the sum of those of each alone, and the fields for the buoyancy flux
!! diagnostics get the part of each.  Lee waves with the Polzin profile use the decay scale of the profile.
subroutine test_lee_sum(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(tm_case), target :: c ! The state and structures of the test
  real, allocatable :: Kd_itide(:,:), Kd_lee(:,:) ! The interface diffusivities of each source for one row [m2 s-1]
  real :: Kd_lay(nz), Kd_int(nz+1) ! The expected diffusivities [m2 s-1]
  real :: F0, E, z0 ! The energy flux [m3 s-3], the input energy [W m-2] and the decay scale [m]
  integer :: i, j ! Indices

  ! Tides only, and lee waves only, in the first row.
  call begin(fx, c, "tm_sum_a", [character(len=60) :: 'INT_TIDE_DISSIPATION = True', 'UTIDE = 0.1'])
  call run_mixing(fx, c)
  Kd_itide = c%Kd_int(:,fx%G%jsc,:) * c%conv ! The array has its lower bound at 1, as the first halo column does
  call finish(fx, c)
  call begin(fx, c, "tm_sum_b", [character(len=60) :: 'INT_TIDE_DISSIPATION = True', 'LEE_WAVE_DISSIPATION = True', &
             'NIKURASHIN_TKE_INPUT_FILE = "tm_sum_b_lee.nc"'], lee=[2.0e-3, 5.0e-4, 1.0e-3])
  call run_mixing(fx, c)
  Kd_lee = c%Kd_int(:,fx%G%jsc,:) * c%conv
  call finish(fx, c)

  call begin(fx, c, "tm_sum_c", [character(len=60) :: 'INT_TIDE_DISSIPATION = True', 'UTIDE = 0.1', &
             'LEE_WAVE_DISSIPATION = True', 'NIKURASHIN_TKE_INPUT_FILE = "tm_sum_c_lee.nc"'], &
             lee=[2.0e-3, 5.0e-4, 1.0e-3])
  allocate(c%VBF%Kd_itides(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,nz+1), source=0.0)
  allocate(c%VBF%Kd_Niku(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,nz+1), source=0.0)
  call run_mixing(fx, c)
  do i=fx%G%isc,fx%G%iec
    call check_real_array(error, c%Kd_int(i,fx%G%jsc,:) * c%conv, Kd_itide(i,:) + Kd_lee(i,:), &
                          thr=1.0e-12 * maxval(Kd_itide(i,:) + Kd_lee(i,:)), &
                          more="the diffusivity of both sources is the sum of each, column "//to_string(i))
    call check_real_array(error, c%VBF%Kd_itides(i,fx%G%jsc,:) * c%conv, Kd_itide(i,:), &
                          thr=1.0e-12 * maxval(Kd_itide(i,:)), &
                          more="the buoyancy flux field of the internal tides, column "//to_string(i))
    call check_real_array(error, c%VBF%Kd_Niku(i,fx%G%jsc,:) * c%conv, Kd_lee(i,:), thr=1.0e-12 * maxval(Kd_lee(i,:)), &
                          more="the buoyancy flux field of the lee waves, column "//to_string(i))
  enddo
  deallocate(c%VBF%Kd_itides, c%VBF%Kd_Niku)
  call finish(fx, c)

  ! Lee waves with the Polzin profile and no tides: the decay scale is the full depth, times the lee wave factor.
  call begin(fx, c, "tm_sum_d", [character(len=60) :: 'INT_TIDE_DISSIPATION = True', 'LEE_WAVE_DISSIPATION = True', &
             'INT_TIDE_PROFILE = "POLZIN_09"', 'LEE_WAVE_PROFILE = "POLZIN_09"', 'DECAY_SCALE_FACTOR_LEE = 0.4', &
             'NIKURASHIN_TKE_INPUT_FILE = "tm_sum_d_lee.nc"'], lee=[2.0e-3, 5.0e-4, 1.0e-3])
  call run_mixing(fx, c)
  z0 = 0.4 * real(nz) * dz_m
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    E = 2.0e-3 + 5.0e-4 * real(i - fx%G%isc) + 1.0e-3 * real(j - fx%G%jsc)
    F0 = mu_default * gamma_default * E / (fx%GV%Rho0 * fx%US%R_to_kg_m3)
    call layer_kd_expected(F0, N2_ref, .false., z0, Kd_lay, Kd_int)
    call check_column(error, fx, c, i, j, Kd_lay, Kd_int, "lee waves with the Polzin profile")
  enddo ; enddo
  call finish(fx, c)
end subroutine test_lee_sum

!> The interface diffusivity of the CVMix scheme of Simmons et al. (2004), in MKS units, for energy flux E [W m-2]:
!! a fraction gamma of the energy with efficiency mu, over the fresh water density and N2, with a vertical
!! structure that grows exponentially downward and is normalized to integrate to 1, and zero at the surface and the
!! bottom
subroutine simmons_expected(E, N2, mu, gam, zeta, max_coef, Kd_int)
  real, intent(in)  :: E !< The tidal energy flux [W m-2]
  real, intent(in)  :: N2 !< The squared buoyancy frequency [s-2]
  real, intent(in)  :: mu !< The mixing efficiency [nondim]
  real, intent(in)  :: gam !< The local dissipation fraction [nondim]
  real, intent(in)  :: zeta !< The decay scale [m]
  real, intent(in)  :: max_coef !< The maximum diffusivity [m2 s-1]
  real, intent(out) :: Kd_int(nz+1) !< The diffusivity at the interfaces [m2 s-1]
  real :: w(nz+1), A ! The unnormalized vertical structure [nondim] and its integral [m]
  integer :: K ! An interface index

  w(:) = 0.0
  A = 0.0
  do K=2,nz
    w(K) = exp(real(K-1) * dz_m / zeta)
    A = A + w(K) * dz_m
  enddo
  Kd_int(:) = 0.0
  do K=2,nz
    Kd_int(K) = min((gam * mu * E / rho_fw) * (w(K) / A) / N2, max_coef)
  enddo
end subroutine simmons_expected

!> Simmons scheme of CVMix: the energy that is dissipated locally is distributed over the column in proportion
!! to exp(depth / 500 m), so rho N2 Kd integrates over the depth to the local fraction times the efficiency times
!! the energy flux, and the diffusivity decays upward with the decay scale.
subroutine test_simmons(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(tm_case), target :: c ! The state and structures of the test
  real :: Kd_int(nz+1), Kd_lay(nz) ! The expected diffusivities [m2 s-1]
  real :: E ! The tidal energy flux [W m-2]
  integer :: i, j, k ! Indices

  call begin(fx, c, "tm_simmons", [character(len=60) :: 'USE_CVMix_TIDAL = True', 'TIDAL_ENERGY_TYPE = "Jayne"', &
             'TIDAL_ENERGY_FILE = "tm_simmons_E.nc"'], no_h2=.true., tide_E=[5.0e-4, 1.0e-4, 2.0e-4])
  call run_mixing(fx, c)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    E = 5.0e-4 + 1.0e-4 * real(i - fx%G%isc) + 2.0e-4 * real(j - fx%G%jsc)
    call simmons_expected(E, N2_ref, mu_default, gamma_default, zeta_default, 5.0e-3, Kd_int)
    do k=1,nz ; Kd_lay(k) = 0.5 * (Kd_int(k) + Kd_int(k+1)) ; enddo
    call check_column(error, fx, c, i, j, Kd_lay, Kd_int, "CVMix Simmons scheme")
    call check_real_array(error, c%Kv(i,j,:) * c%conv, Kd_int, thr=1.0e-9 * maxval(Kd_int), &
                          more="the viscosity is the diffusivity with a Prandtl number of 1, column "// &
                          to_string(i)//","//to_string(j))
    ! The energy that is dissipated, rho N2 Kd dz summed over the interfaces, is the local fraction times the efficiency
    ! times the energy flux, as the vertical structure is normalized, unless the diffusivity is limited.
    call check_real(error, rho_fw * N2_ref * sum(c%Kd_int(i,j,:)) * c%conv * dz_m, gamma_default * mu_default * E, &
                    rel=.true., thr=1.0e-9, more="the dissipation integrates to the local fraction of the energy input")
  enddo ; enddo
  call check(error, c%Kd_int(fx%G%isc,fx%G%jsc,nz) > c%Kd_int(fx%G%isc,fx%G%jsc,nz-1), .true., &
             more="the diffusivity increases toward the bottom")
  call check_real(error, c%Kd_int(fx%G%isc,fx%G%jsc,nz-1) / c%Kd_int(fx%G%isc,fx%G%jsc,nz), exp(-dz_m / zeta_default), &
                  rel=.true., thr=1.0e-9, more="the diffusivity of adjacent interfaces has a ratio of exp(-dz / zeta)")
  call check_real(error, c%Kd_int(fx%G%isc,fx%G%jsc,1) + c%Kd_int(fx%G%isc,fx%G%jsc,nz+1), 0.0, thr=0.0, &
                  more="no diffusivity at the surface and the bottom")
  call finish(fx, c)

  call begin(fx, c, "tm_simmons_pr", [character(len=60) :: 'USE_CVMix_TIDAL = True', 'TIDAL_ENERGY_TYPE = "Jayne"', &
             'TIDAL_ENERGY_FILE = "tm_simmons_pr_E.nc"', 'PRANDTL_TIDAL = 2.0', 'MU_ITIDES = 0.1', &
             'GAMMA_ITIDES = 0.5', &
             'INT_TIDE_DECAY_SCALE = 200.0'], no_h2=.true., tide_E=[5.0e-4, 0.0, 0.0])
  call run_mixing(fx, c)
  call simmons_expected(5.0e-4, N2_ref, 0.1, 0.5, 200.0, 5.0e-3, Kd_int)
  call check_real_array(error, c%Kd_int(fx%G%isc,fx%G%jsc,:) * c%conv, Kd_int, thr=1.0e-9 * maxval(Kd_int), &
                        more="Simmons scheme with other efficiency, local fraction and decay scale")
  call check_real_array(error, c%Kv(fx%G%isc,fx%G%jsc,:) * c%conv, 2.0 * Kd_int, thr=2.0e-9 * maxval(Kd_int), &
                        more="the viscosity is the diffusivity times PRANDTL_TIDAL")
  call finish(fx, c)
end subroutine test_simmons

!> The CVMix diffusivity is limited by TIDAL_MAX_COEF, is zero for ocean that is shallower than MIN_ZBOT_ITIDES and
!! where there is no stratification, and is not changed on land.
subroutine test_simmons_limits(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(tm_case), target :: c ! The state and structures of the test
  real :: Kd_int(nz+1), Kd_lay(nz), N2_int(nz+1) ! The expected diffusivities [m2 s-1] and the stratification [s-2]
  real :: mask_save ! The mask of the column that is made land [nondim]
  integer :: i0, j0, k ! The index of the column and a layer index

  i0 = first_col ; j0 = first_col ! The first column of the domain, which is checked in the first init test
  call begin(fx, c, "tm_simm_max", [character(len=60) :: 'USE_CVMix_TIDAL = True', 'TIDAL_ENERGY_TYPE = "Jayne"', &
             'TIDAL_ENERGY_FILE = "tm_simm_max_E.nc"', 'TIDAL_MAX_COEF = 1.0e-3'], no_h2=.true., &
             tide_E=[5.0e-2, 0.0, 0.0])
  call run_mixing(fx, c)
  call simmons_expected(5.0e-2, N2_ref, mu_default, gamma_default, zeta_default, 1.0e-3, Kd_int)
  call check_real_array(error, c%Kd_int(i0,j0,:) * c%conv, Kd_int, thr=1.0e-9 * maxval(Kd_int), &
                        more="the diffusivity is limited by TIDAL_MAX_COEF")
  call check_real(error, maxval(Kd_int), 1.0e-3, rel=.true., thr=1.0e-12, more="the limit is reached in the test")
  call check(error, Kd_int(2) < 1.0e-3, .true., more="the limit is not reached at the top of the test")
  call finish(fx, c)

  call begin(fx, c, "tm_simm_depth", [character(len=60) :: 'USE_CVMix_TIDAL = True', 'TIDAL_ENERGY_TYPE = "Jayne"', &
             'TIDAL_ENERGY_FILE = "tm_simm_depth_E.nc"', 'MIN_ZBOT_ITIDES = 600.0'], no_h2=.true., &
             tide_E=[5.0e-4, 0.0, 0.0])
  call run_mixing(fx, c)
  call check_real(error, maxval(abs(c%Kd_int)) + maxval(abs(c%Kd_lay)) + maxval(abs(c%Kv)), 0.0, thr=0.0, &
                  more="no mixing in the water that is 500 m deep with MIN_ZBOT_ITIDES of 600 m")
  call finish(fx, c)

  call begin(fx, c, "tm_simm_shallow", [character(len=60) :: 'USE_CVMix_TIDAL = True', 'TIDAL_ENERGY_TYPE = "Jayne"', &
             'TIDAL_ENERGY_FILE = "tm_simm_shallow_E.nc"', 'MIN_ZBOT_ITIDES = 400.0'], no_h2=.true., &
             tide_E=[5.0e-4, 0.0, 0.0])
  call run_mixing(fx, c)
  call simmons_expected(5.0e-4, N2_ref, mu_default, gamma_default, zeta_default, 5.0e-3, Kd_int)
  call check_real_array(error, c%Kd_int(i0,j0,:) * c%conv, Kd_int, thr=1.0e-9 * maxval(Kd_int), &
                        more="mixing in the water that is 500 m deep with MIN_ZBOT_ITIDES of 400 m")
  call finish(fx, c)

  ! No stratification at an interface, and a column on land
  call begin(fx, c, "tm_simm_N2", [character(len=60) :: 'USE_CVMix_TIDAL = True', 'TIDAL_ENERGY_TYPE = "Jayne"', &
             'TIDAL_ENERGY_FILE = "tm_simm_N2_E.nc"'], no_h2=.true., tide_E=[5.0e-4, 0.0, 0.0])
  N2_int(:) = N2_ref ; N2_int(3) = 0.0 ; N2_int(4) = -1.0e-6
  call set_stratification(fx, c, N2_int)
  c%N2_int(:,3) = 0.0
  mask_save = fx%G%mask2dT(i0+1,j0)
  fx%G%mask2dT(i0+1,j0) = 0.0
  call run_mixing(fx, c)
  fx%G%mask2dT(i0+1,j0) = mask_save
  call simmons_expected(5.0e-4, N2_ref, mu_default, gamma_default, zeta_default, 5.0e-3, Kd_int)
  Kd_int(3) = 0.0 ; Kd_int(4) = 0.0
  do k=1,nz ; Kd_lay(k) = 0.5 * (Kd_int(k) + Kd_int(k+1)) ; enddo
  call check_column(error, fx, c, i0, j0, Kd_lay, Kd_int, "no diffusivity at interfaces that are not stratified")
  call check_real(error, maxval(abs(c%Kd_int(i0+1,j0,:))) + maxval(abs(c%Kd_lay(i0+1,j0,:))) + &
                  maxval(abs(c%Kv(i0+1,j0,:))), 0.0, thr=0.0, more="a land column is not changed")
  call check(error, c%Kv(i0,j0,2) > 0.0, .true., more="a neighboring ocean column has viscosity")
  call finish(fx, c)
end subroutine test_simmons_limits

!> Write the tidal energy of each constituent to a netCDF file with its levels: the depths of the centers and tops
!! of the levels, in centimeters, and the M2, S2, K1 and O1 energy for each level, which is uniform in the
!! horizontal [W m-2].
subroutine write_constituent_file(fx, filename, M2, S2, K1, O1)
  type(test_fixture_type), intent(in) :: fx       !< The model setup
  character(len=*),        intent(in) :: filename !< The name of the file
  real,                    intent(in) :: M2(nz)   !< The M2 energy for each level [W m-2]
  real,                    intent(in) :: S2(nz)   !< The S2 energy for each level [W m-2]
  real,                    intent(in) :: K1(nz)   !< The K1 energy for each level [W m-2]
  real,                    intent(in) :: O1(nz)   !< The O1 energy for each level [W m-2]
  ! Local variables
  type(MOM_infra_file) :: io ! The file
  type(vardesc) :: vars(6) ! Descriptions of the fields
  type(MOM_field) :: fields(6) ! The fields in the file
  real :: a(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, nz) ! A field to write [W m-2]
  real :: z_t(nz), z_w(nz) ! The depths of the center and top of each level [cm]
  integer :: k

  vars(1) = var_desc("z_t", "cm", "Depth of the center of the level", '1', 'L', '1')
  vars(2) = var_desc("z_w", "cm", "Depth of the top of the level", '1', 'L', '1')
  vars(3) = var_desc("M2", "W m-2", "M2 energy", 'h', 'L', '1')
  vars(4) = var_desc("S2", "W m-2", "S2 energy", 'h', 'L', '1')
  vars(5) = var_desc("K1", "W m-2", "K1 energy", 'h', 'L', '1')
  vars(6) = var_desc("O1", "W m-2", "O1 energy", 'h', 'L', '1')
  call create_MOM_file(io, trim(filename), vars, 6, fields, SINGLE_FILE, G=fx%G, GV=fx%GV)
  do k=1,nz ; z_t(k) = (real(k) - 0.5) * dz_m * 100.0 ; z_w(k) = real(k-1) * dz_m * 100.0 ; enddo
  call MOM_write_field(io, fields(1), z_t)
  call MOM_write_field(io, fields(2), z_w)
  do k=1,nz ; a(:,:,k) = M2(k) ; enddo
  call MOM_write_field(io, fields(3), fx%G%Domain, a)
  do k=1,nz ; a(:,:,k) = S2(k) ; enddo
  call MOM_write_field(io, fields(4), fx%G%Domain, a)
  do k=1,nz ; a(:,:,k) = K1(k) ; enddo
  call MOM_write_field(io, fields(5), fx%G%Domain, a)
  do k=1,nz ; a(:,:,k) = O1(k) ; enddo
  call MOM_write_field(io, fields(6), fx%G%Domain, a)
  call io%close()
end subroutine write_constituent_file

!> The energy at the layers of the constituent file that is used for mixing, E = (M2 + S2) / 3 + q (K1 + O1), with
!! q = 1/3 within 30 degrees (or km on the Cartesian grid) of the equator and 1 elsewhere, except for the levels
!! that are not below the limit depth.
subroutine constituent_energy(fx, j, lim_m, E)
  type(test_fixture_type), intent(in)  :: fx !< The model setup
  integer,                 intent(in)  :: j  !< The j-index of the row
  real,                    intent(in)  :: lim_m !< The depth of the dissipation limit TIDAL_DISS_LIM_TC [m]
  real,                    intent(out) :: E(nz) !< The energy of each level [W m-2]
  real, parameter :: M2(nz) = [1.0, 2.0, 3.0, 4.0, 5.0] * 1.0e-4 !< The M2 energy of the file [W m-2]
  real, parameter :: S2(nz) = [2.0, 2.0, 2.0, 2.0, 2.0] * 1.0e-4 !< The S2 energy of the file [W m-2]
  real, parameter :: K1(nz) = [1.0, 1.0, 0.0, 0.0, 2.0] * 1.0e-4 !< The K1 energy of the file [W m-2]
  real, parameter :: O1(nz) = [0.0, 1.0, 0.0, 1.0, 0.0] * 1.0e-4 !< The O1 energy of the file [W m-2]
  real :: q ! The weight of the diurnal constituents [nondim]
  integer :: k ! A level index

  q = 1.0 ; if (abs(fx%G%geoLatT(fx%G%isc,j)) < 30.0) q = 1.0 / 3.0
  do k=1,nz
    E(k) = 0.0
    ! The top of level k is at (k-1) 100 m.
    if (real(k-1) * dz_m > lim_m) E(k) = (M2(k) + S2(k)) / 3.0 + q * (K1(k) + O1(k))
  enddo
end subroutine constituent_energy

!> The interface diffusivity of the CVMix scheme of Schmittner et al. (2014), in MKS units, for the energy dissipated
!! locally in each layer E(k) [W m-2]: the sum over the interfaces below of the energy flux times mu / rho times
!! exp(-height above the bottom of the interface / zeta), times the vertical structure at that interface
!! (1 / zeta) / (1 - exp(-depth / zeta)), over N2.
subroutine schmittner_expected(E, N2, mu, zeta, max_coef, Kd_int)
  real, intent(in)  :: E(nz) !< The tidal energy flux dissipated locally in each layer [W m-2]
  real, intent(in)  :: N2 !< The squared buoyancy frequency [s-2]
  real, intent(in)  :: mu !< The mixing efficiency [nondim]
  real, intent(in)  :: zeta !< The decay scale [m]
  real, intent(in)  :: max_coef !< The maximum diffusivity [m2 s-1]
  real, intent(out) :: Kd_int(nz+1) !< The diffusivity at the interfaces [m2 s-1]
  real :: coef ! The coefficient at an interface, with the buoyancy frequency [m2 s-3]
  integer :: K, K1 ! Interface indices

  Kd_int(:) = 0.0
  do K=2,nz
    coef = 0.0
    do K1=K+1,nz+1
      coef = coef + E(K1-1) * (mu / rho_fw) * exp(-real(K1-K) * dz_m / zeta) * &
             ((1.0 / zeta) / (1.0 - exp(-real(K1-1) * dz_m / zeta)))
    enddo
    Kd_int(K) = min(coef / N2, max_coef)
  enddo
end subroutine schmittner_expected

!> Schmittner scheme of CVMix with the energy that is read for each of four tidal constituents at each level: the
!! levels are combined with the weights of the constituents (which depend on the latitude), remapped to the model
!! layers, and the diffusivity is found from the energy dissipated below each interface.
subroutine test_schmittner(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(tm_case), target :: c ! The state and structures of the test
  real :: E(nz), Kd_int(nz+1), Kd_lay(nz) ! The energy input [W m-2] and the expected diffusivities [m2 s-1]
  integer :: i, j, k ! Indices

  call begin(fx, c, "tm_schmittner", [character(len=60) :: 'USE_CVMix_TIDAL = True', &
             'CVMIX_TIDAL_SCHEME = "SCHMITTNER"', 'TIDAL_ENERGY_TYPE = "ER03"', &
             'TIDAL_ENERGY_FILE = "tm_schmittner_E.nc"', 'TIDAL_MAX_COEF = 1.0'], no_h2=.true., &
             pre_file=.true.)
  call check(error, c%CS%CVMix_tidal_scheme, 2, more="the CVMix scheme is Schmittner, coded as 2")
  call check(error, allocated(c%CS%tidal_qe_3d_in), .true., more="the energy of the levels is stored")
  call check(error, allocated(c%CS%h_src), .true., more="the thicknesses of the levels are stored")
  call check_real_array(error, c%CS%h_src, [(dz_m, k=1,nz)], thr=1.0e-9 * dz_m, &
                        more="thicknesses of the levels, twice the distance from the top to the center, in meters")
  call check_real(error, fx%G%geoLatT(fx%G%isc,fx%G%jsc+1), 0.0, thr=1.0e-9, &
                  more="the middle row of the grid is on the equator, for the weights of the diurnal tides")
  c%N2_int(:,nz+1) = 0.0
  call run_mixing(fx, c)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call constituent_energy(fx, j, 0.0, E)
    call schmittner_expected(E, N2_ref, mu_default, zeta_default, 1.0, Kd_int)
    do k=1,nz ; Kd_lay(k) = 0.5 * (Kd_int(k) + Kd_int(k+1)) ; enddo
    call check_column(error, fx, c, i, j, Kd_lay, Kd_int, "CVMix Schmittner scheme")
    call check_real_array(error, c%CS%tidal_qe_3d_in(i,j,:) * fx%US%RZ3_T3_to_W_m2, E, thr=1.0e-12, &
                          more="energy of the levels, column "//to_string(i)//","//to_string(j))
    call check_real_array(error, c%Kv(i,j,:) * c%conv, Kd_int, thr=1.0e-9 * maxval(Kd_int), &
                          more="the viscosity is the diffusivity with a Prandtl number of 1, column "// &
                          to_string(i)//","//to_string(j))
  enddo ; enddo
  call check(error, c%Kd_int(fx%G%isc,fx%G%jsc,nz) > 0.0, .true., more="the diffusivity is positive")
  call finish(fx, c)
end subroutine test_schmittner

!> The levels of the constituent file that are above TIDAL_DISS_LIM_TC are not used, and the diffusivity is limited
!! by the maximum coefficient.
subroutine test_schmittner_limit(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(tm_case), target :: c ! The state and structures of the test
  real :: E(nz), Kd_int(nz+1), Kd_lay(nz) ! The energy input [W m-2] and the expected diffusivities [m2 s-1]
  integer :: i0, j0, k ! The index of the column and a layer index

  i0 = first_col ; j0 = first_col ! The first column of the domain, which is checked in the first init test
  call begin(fx, c, "tm_schm_lim", [character(len=60) :: 'USE_CVMix_TIDAL = True', &
             'CVMIX_TIDAL_SCHEME = "SCHMITTNER"', 'TIDAL_ENERGY_TYPE = "ER03"', &
             'TIDAL_ENERGY_FILE = "tm_schm_lim_E.nc"', 'TIDAL_DISS_LIM_TC = 250.0', 'TIDAL_MAX_COEF = 1.0e-5'], &
             no_h2=.true., pre_file=.true.)
  c%N2_int(:,nz+1) = 0.0
  call run_mixing(fx, c)
  call constituent_energy(fx, j0, 250.0, E)
  call check_real_array(error, c%CS%tidal_qe_3d_in(i0,j0,:) * fx%US%RZ3_T3_to_W_m2, E, thr=1.0e-12, &
                        more="energy of the levels below 250 m")
  call check(error, all(E(1:3) == 0.0), .true., more="levels at or above 250 m have no energy")
  call schmittner_expected(E, N2_ref, mu_default, zeta_default, 1.0e-5, Kd_int)
  do k=1,nz ; Kd_lay(k) = 0.5 * (Kd_int(k) + Kd_int(k+1)) ; enddo
  call check_column(error, fx, c, i0, j0, Kd_lay, Kd_int, "CVMix Schmittner scheme below the limit depth")
  call check_real(error, maxval(Kd_int), 1.0e-5, rel=.true., thr=1.0e-12, more="the maximum coefficient is reached")
  call finish(fx, c)
end subroutine test_schmittner_limit

!> The state of the test with the fully non-Boussinesq equations
subroutine test_nonbous(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(tm_case), target :: c ! The state and structures of the test
  real :: Kd_lay(nz), Kd_int(nz+1) ! The expected diffusivities [kg m-1 s-1]
  real :: F0 ! The energy flux [kg s-3]
  integer :: i, j ! Indices

  call begin(fx, c, "tm_nonbous", [character(len=60) :: 'INT_TIDE_DISSIPATION = True', 'UTIDE = 0.1', &
             'TIDAL_MIXING_ANSWER_DATE = 20180101'])
  call check(error, fx%GV%Boussinesq, .false., more="the grid of this program is not Boussinesq")
  call check(error, c%CS%tidal_answer_date >= 20230701, .true., more="the answer date is updated for non-Boussinesq")
  call check(error, c%CS%remap_answer_date >= 20230701, .true., more="the remapping answer date is updated")
  c%conv = fx%GV%HZ_T_to_MKS
  c%Rho_bot(:) = 1030.0 * fx%US%kg_m3_to_R
  c%max_TKE(:,:) = 1.0e30
  call run_mixing(fx, c)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    ! The energy flux is proportional to the near-bottom density, and the energy per unit mass is not divided by it
    F0 = f0_expected(kappa_default, h2_at(fx, i, j), 0.1, N2_ref, mu_default, gamma_default) * 1030.0
    call layer_kd_expected(F0, N2_ref, .true., zeta_default, Kd_lay, Kd_int)
    call check_column(error, fx, c, i, j, Kd_lay, Kd_int, "non-Boussinesq St. Laurent profile")
  enddo ; enddo
  call finish(fx, c)
end subroutine test_nonbous

!> Run the tidal mixing with all of the diagnostics of the test requested, and then with none of them, and check that
!! the diffusivity does not change, that the diagnostics are posted and that the arrays for them are allocated.
subroutine diag_case(error, fx, c, label, Kd_itidal, z0_diag, coeff_ok)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  type(test_fixture_type), intent(inout) :: fx !< The model setup
  type(tm_case),           intent(inout) :: c  !< The state and structures of the test
  character(len=*),        intent(in)    :: label !< A description of the case
  real, allocatable, optional, intent(out) :: Kd_itidal(:,:,:) !< The diagnosed diffusivity of the internal tides before
                                    !! it is posted [H Z T-1 ~> m2 s-1]
  real, allocatable, optional, intent(out) :: z0_diag(:,:) !< The diagnosed Polzin decay scale before it is
                                    !! posted [Z ~> m]
  logical,       optional, intent(out)   :: coeff_ok !< True if the array of the CVMix coefficient is allocated
                                    !! after the setup and is released by the posting
  real, allocatable :: h3(:,:,:), Kd_on(:,:,:), Kv_on(:,:,:) ! Thicknesses [H ~> m or kg m-2] and the results with
                                    ! the diagnostics [H Z T-1 ~> m2 s-1]
  integer :: n_id ! The number of diagnostics that are requested

  n_id = count([c%CS%id_TKE_itidal, c%CS%id_TKE_leewave, c%CS%id_Kd_itidal, c%CS%id_Kd_Niku, c%CS%id_Kd_lowmode, &
                c%CS%id_Kd_Itidal_Work, c%CS%id_Kd_Niku_Work, c%CS%id_Kd_Lowmode_Work, c%CS%id_Nb, c%CS%id_N2_bot, &
                c%CS%id_N2_meanz, c%CS%id_Fl_itidal, c%CS%id_Fl_lowmode, c%CS%id_Polzin_decay_scale, &
                c%CS%id_Polzin_decay_scale_scaled, c%CS%id_N2_int, c%CS%id_Simmons_coeff, c%CS%id_Schmittner_coeff, &
                c%CS%id_tidal_qe_md, c%CS%id_vert_dep] > 0)
  call check(error, n_id >= 4, .true., more=label//", diagnostics are registered, "//to_string(n_id)//" of them")
  allocate(h3(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,nz), source=fx%GV%m_to_H * dz_m)
  call setup_tidal_diagnostics(fx%G, fx%GV, c%CS)
  call enable_averaging(3600.0 * fx%US%s_to_T, fx%Time, fx%diag)
  call run_mixing(fx, c)
  if (present(Kd_itidal)) Kd_itidal = c%CS%dd%Kd_itidal
  if (present(z0_diag)) z0_diag = c%CS%dd%Polzin_decay_scale
  if (present(coeff_ok)) coeff_ok = allocated(c%CS%dd%Simmons_coeff_2d) .or. allocated(c%CS%dd%Schmittner_coeff_3d)
  call post_tidal_diagnostics(fx%G, fx%GV, h3, c%CS)
  call disable_averaging(fx%diag)
  if (present(coeff_ok)) coeff_ok = coeff_ok .and. .not.(allocated(c%CS%dd%Simmons_coeff_2d) .or. &
                                                         allocated(c%CS%dd%Schmittner_coeff_3d))
  call check(error, allocated(c%CS%dd%N2_int) .or. allocated(c%CS%dd%Kd_itidal), .false., &
             more=label//", the diagnostic arrays are released after they are posted")
  call check(error, maxval(abs(c%Kd_int)) > 0.0, .true., more=label//", the diffusivity is not zero")
  Kd_on = c%Kd_int ; Kv_on = c%Kv
  ! Without diagnostics
  c%CS%id_TKE_itidal = -1 ; c%CS%id_TKE_leewave = -1 ; c%CS%id_Kd_itidal = -1 ; c%CS%id_Kd_Niku = -1
  c%CS%id_Kd_lowmode = -1 ; c%CS%id_Kd_Itidal_Work = -1 ; c%CS%id_Kd_Niku_Work = -1 ; c%CS%id_Kd_Lowmode_Work = -1
  c%CS%id_Nb = -1 ; c%CS%id_N2_bot = -1 ; c%CS%id_N2_meanz = -1 ; c%CS%id_Fl_itidal = -1 ; c%CS%id_Fl_lowmode = -1
  c%CS%id_Polzin_decay_scale = -1 ; c%CS%id_Polzin_decay_scale_scaled = -1 ; c%CS%id_N2_int = -1
  c%CS%id_Simmons_coeff = -1 ; c%CS%id_Schmittner_coeff = -1 ; c%CS%id_tidal_qe_md = -1 ; c%CS%id_vert_dep = -1
  c%Kd_int(:,:,:) = 0.0 ; c%Kd_lay(:,:,:) = 0.0 ; c%Kv(:,:,:) = 0.0
  call run_mixing(fx, c)
  call check(error, all(c%Kd_int == Kd_on), .true., &
             more=label//", the diffusivity is bitwise the same without diagnostics")
  call check(error, all(c%Kv == Kv_on), .true., more=label//", the viscosity is bitwise the same without diagnostics")
  deallocate(h3, Kd_on, Kv_on)
end subroutine diag_case

!> Diagnostics of the St. Laurent and Polzin profiles, with lee waves
subroutine test_diagnostics(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(tm_case), target :: c ! The state and structures of the test
  integer :: i0, j0 ! The index of the first column
  real :: Kd_lay(nz), Kd_int(nz+1) ! The expected diffusivities [m2 s-1]
  real :: F0, z0 ! The energy for mixing [m3 s-3] and the decay scale [m]
  real, allocatable :: Kd_diag(:,:,:), z0_diag(:,:) ! The diagnosed diffusivity [H Z T-1 ~> m2 s-1] and decay
                                                  ! scale [Z ~> m]

  i0 = first_col ; j0 = first_col ! The first column of the domain, which is checked in the first init test
  call begin(fx, c, "tm_diag_polzin", [character(len=60) :: 'INT_TIDE_DISSIPATION = True', 'UTIDE = 0.1', &
             'INT_TIDE_PROFILE = "POLZIN_09"', 'LEE_WAVE_DISSIPATION = True', 'LEE_WAVE_PROFILE = "POLZIN_09"', &
             'NIKURASHIN_TKE_INPUT_FILE = "tm_diag_polzin_lee.nc"'], lee=[2.0e-3, 5.0e-4, 1.0e-3])
  call check(error, c%CS%id_Kd_itidal > 0, .true., more="the diffusivity of the internal tides is registered")
  call check(error, c%CS%id_Polzin_decay_scale > 0, .true., more="the Polzin decay scale is registered")
  call diag_case(error, fx, c, "Polzin and lee waves", Kd_itidal=Kd_diag, z0_diag=z0_diag)
  z0 = z0_polzin(0.0697, 9.61e-4, 1.0, 1.0, kappa_default, h2_at(fx, i0, j0), 0.1, N2_ref)
  call check_real(error, z0_diag(i0,j0) * fx%US%Z_to_m, z0, rel=.true., thr=1.0e-9, &
                  more="diagnosed Polzin decay scale [m]")
  F0 = f0_expected(kappa_default, h2_at(fx, i0, j0), 0.1, N2_ref, mu_default, gamma_default)
  call layer_kd_expected(F0, N2_ref, .false., z0, Kd_lay, Kd_int)
  call check_real_array(error, Kd_diag(i0,j0,:) * c%conv, Kd_int, thr=1.0e-9 * maxval(Kd_int), &
                        more="the diagnosed diffusivity of the internal tides")
  call finish(fx, c)
end subroutine test_diagnostics

!> Diagnostics of the CVMix Simmons scheme
subroutine test_diagnostics_simmons(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(tm_case), target :: c ! The state and structures of the test
  logical :: ok ! True if the coefficient array is allocated until it is posted

  call begin(fx, c, "tm_diag_simmons", [character(len=60) :: 'USE_CVMix_TIDAL = True', 'TIDAL_ENERGY_TYPE = "Jayne"', &
             'TIDAL_ENERGY_FILE = "tm_diag_simmons_E.nc"'], no_h2=.true., tide_E=[5.0e-4, 1.0e-4, 2.0e-4])
  call check(error, c%CS%id_Simmons_coeff > 0, .true., more="the Simmons coefficient is registered")
  call diag_case(error, fx, c, "Simmons", coeff_ok=ok)
  call check(error, ok, .true., more="the array of the coefficient exists until it is posted")
  call finish(fx, c)
end subroutine test_diagnostics_simmons

!> Diagnostics of the CVMix Schmittner scheme
subroutine test_diagnostics_schmittner(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(tm_case), target :: c ! The state and structures of the test
  logical :: ok ! True if the coefficient array is allocated until it is posted

  call begin(fx, c, "tm_diag_schm", [character(len=60) :: 'USE_CVMix_TIDAL = True', &
             'CVMIX_TIDAL_SCHEME = "SCHMITTNER"', 'TIDAL_ENERGY_TYPE = "ER03"', &
             'TIDAL_ENERGY_FILE = "tm_diag_schm_E.nc"'], no_h2=.true., pre_file=.true.)
  call check(error, c%CS%id_Schmittner_coeff > 0, .true., more="the Schmittner coefficient is registered")
  c%N2_int(:,nz+1) = 0.0
  call diag_case(error, fx, c, "Schmittner", coeff_ok=ok)
  call check(error, ok, .true., more="the array of the coefficient exists until it is posted")
  call finish(fx, c)
end subroutine test_diagnostics_schmittner

end module MOM_tidal_mixing_tests
