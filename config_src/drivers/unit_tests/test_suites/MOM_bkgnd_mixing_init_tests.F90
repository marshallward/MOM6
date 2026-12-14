! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the initialization of the background mixing in MOM_bkgnd_mixing, with the fixture.
!!
!! The parameters are read from a parameter file with the shared grid of the test fixture, and the values
!! in the control structure are compared in MKS units, so that running the suite with dimensional rescaling tests
!! that every parameter is rescaled as documented.  The profiles that follow from the parameters are compared
!! with their published formulas, which the tests of the calculation of the background mixing in
!! MOM_bkgnd_mixing_tests use with a hand-made control structure.
module MOM_bkgnd_mixing_init_tests

use MOM_bkgnd_mixing, only : bkgnd_mixing_cs, bkgnd_mixing_init, bkgnd_mixing_end, calculate_bkgnd_mixing
use MOM_bkgnd_mixing, only : check_bkgnd_scheme, CVMix_bkgnd_is_used
use MOM_file_parser, only : param_file_type
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, check_real_array
use MOM_variables, only : thermo_var_ptrs
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

real, parameter :: pi = 4.0 * atan(1.0) !< The ratio of the circumference of a circle to its diameter [nondim]
real, parameter :: deg_to_rad = pi / 180.0 !< Conversion from degrees to radians [radian degree-1]
real, parameter :: rtol = 1.0e-12 !< Relative tolerance for comparisons with expressions that are
                                  !! mathematically equal but have different roundings [nondim]

contains

!> Collect the tests of the initialization of the background mixing.
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("default parameters", test_defaults), &
    new_unittest("parameters are read and rescaled", test_overrides), &
    new_unittest("deprecated KDML sets the mixed layer diffusivity", test_kdml), &
    new_unittest("physically based boundary layer gives a uniform diffusivity", test_physical_obl), &
    new_unittest("Henyey parameters and profile", test_henyey), &
    new_unittest("tanh latitude parameters and profile", test_tanh), &
    new_unittest("Bryan-Lewis parameters and profile", test_bryan_lewis), &
    new_unittest("horizontally varying background parameters and profile", test_horiz_varying), &
    new_unittest("scheme identifiers and use of CVMix background", test_schemes), &
    new_unittest("second initialization and end", test_second_call) ]
end subroutine collect_tests

!> Initialize the background mixing with parameters from a parameter file of MOM_input lines.
subroutine begin(fx, CS, name, params, physical_OBL)
  type(test_fixture_type),       intent(inout) :: fx     !< The model setup
  type(bkgnd_mixing_cs), pointer               :: CS     !< The control structure that is set up
  character(len=*),              intent(in)    :: name   !< The name of the test
  character(len=*),              intent(in)    :: params(:) !< The parameters of the test
  logical,                       intent(in)    :: physical_OBL !< If true, a physically based boundary layer
                                                         !! scheme is used elsewhere

  call test_fixture_init(fx, name, params)
  nullify(CS)
  call bkgnd_mixing_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS, physical_OBL)
end subroutine begin

!> Release the control structure and the parameters of a test.
subroutine finish(fx, CS)
  type(test_fixture_type),       intent(inout) :: fx !< The model setup
  type(bkgnd_mixing_cs), pointer               :: CS !< The control structure that is released

  call bkgnd_mixing_end(CS)
  call test_fixture_end(fx)
end subroutine finish

!> Calculate the background mixing of the middle column of the fixture grid for layers 100 m thick, and
!! return the layer and interface diffusivities and the viscosity in MKS units for column i of row j.
subroutine background_profiles(fx, CS, i, j, Kd_lay, Kd_int, Kv)
  type(test_fixture_type),       intent(in)    :: fx !< The model setup
  type(bkgnd_mixing_cs), pointer               :: CS !< The control structure
  integer,                       intent(in)    :: i  !< The column index in the first dimension
  integer,                       intent(in)    :: j  !< The row index
  real, allocatable,             intent(out)   :: Kd_lay(:) !< Layer diffusivities [m2 s-1]
  real, allocatable,             intent(out)   :: Kd_int(:) !< Interface diffusivities [m2 s-1]
  real, allocatable,             intent(out)   :: Kv(:)  !< Interface viscosities [m2 s-1]
  ! Local variables
  type(thermo_var_ptrs) :: tv ! The thermodynamics, which is not used
  real, allocatable :: h(:,:,:), N2(:,:), kdl(:,:), kdi(:,:), kvi(:,:) ! Work arrays in internal units
  integer :: nz

  nz = fx%GV%ke
  allocate(h(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,nz), source=100.0 * fx%GV%m_to_H)
  allocate(N2(fx%G%isd:fx%G%ied,nz), source=1.0e-5 * fx%US%s_to_T**2)
  allocate(kdl(fx%G%isd:fx%G%ied,nz), kdi(fx%G%isd:fx%G%ied,nz+1), kvi(fx%G%isd:fx%G%ied,nz+1), source=0.0)
  call calculate_bkgnd_mixing(h, tv, N2, kdl, kdi, kvi, j, fx%G, fx%GV, fx%US, CS)
  allocate(Kd_lay(nz), Kd_int(nz+1), Kv(nz+1))
  Kd_lay(:) = kdl(i,:) * fx%GV%HZ_T_to_m2_s
  Kd_int(:) = kdi(i,:) * fx%GV%HZ_T_to_m2_s
  Kv(:) = kvi(i,:) * fx%GV%HZ_T_to_m2_s
  deallocate(h, N2, kdl, kdi, kvi)
end subroutine background_profiles

!> The values of the parameters that are not set are the documented defaults.  KD defaults to zero, and the
!! minimum diffusivity to 1% of it, and KV is required.  The mixed layer values default to KD, with the mixed layer
!! depth required when there is no physically based boundary layer scheme.
subroutine test_defaults(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(bkgnd_mixing_cs), pointer :: CS ! The control structure

  call begin(fx, CS, "bkgnd_init_defaults", [character(len=60) :: 'KV = 3.0e-4', 'HMIX_FIXED = 50.0'], .false.)
  call check_real(error, CS%Kd * fx%GV%HZ_T_to_m2_s, 0.0, thr=0.0, more="default KD")
  call check_real(error, CS%Kd_min * fx%GV%HZ_T_to_m2_s, 0.0, thr=0.0, more="default KD_MIN, 1% of KD")
  call check_real(error, CS%Kd_tot_ml * fx%GV%HZ_T_to_m2_s, 0.0, thr=0.0, more="default KD_ML_TOT, which is KD")
  call check_real(error, CS%Hmix * fx%GV%H_to_m, 50.0, rel=.true., thr=rtol, more="HMIX_FIXED [m]")
  call check_real(error, CS%prandtl_bkgnd, 1.0, more="default PRANDTL_BKGND")
  call check(error, CS%Bryan_Lewis_diffusivity, .false., more="default BRYAN_LEWIS_DIFFUSIVITY")
  call check(error, CS%horiz_varying_background, .false., more="default HORIZ_VARYING_BACKGROUND")
  call check(error, CS%Henyey_IGW_background, .false., more="default HENYEY_IGW_BACKGROUND")
  call check(error, CS%Kd_tanh_lat_fn, .false., more="default KD_TANH_LAT_FN")
  call check(error, CS%debug, .false., more="default DEBUG")
  call check(error, CS%physical_OBL_scheme, .false., more="the boundary layer flag is what the caller gave")
  call check(error, trim(CS%bkgnd_scheme_str) == "none", .true., more="no scheme is identified by default")
  call finish(fx, CS)
end subroutine test_defaults

!> Every parameter that sets a diffusivity, a viscosity or a depth is given a value that is converted
!! to internal units, and the values in MKS units must be those that were given.  KD_MIN is not
!! set in the first case so it defaults to 1% of the new KD, and KD_ML_TOT differs from KD so that
!! the mixed layer values are set.
subroutine test_overrides(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(bkgnd_mixing_cs), pointer :: CS ! The control structure

  call begin(fx, CS, "bkgnd_init_overrides", [character(len=60) :: 'KV = 3.0e-4', 'KD = 2.0e-5', &
             'KD_ML_TOT = 5.0e-3', 'HMIX_FIXED = 40.0', 'PRANDTL_BKGND = 15.0', 'DEBUG = True'], .false.)
  call check_real(error, CS%Kd * fx%GV%HZ_T_to_m2_s, 2.0e-5, rel=.true., thr=rtol, more="KD [m2 s-1]")
  call check_real(error, CS%Kd_min * fx%GV%HZ_T_to_m2_s, 2.0e-7, rel=.true., thr=rtol, &
                  more="KD_MIN defaults to 1% of KD [m2 s-1]")
  call check_real(error, CS%Kd_tot_ml * fx%GV%HZ_T_to_m2_s, 5.0e-3, rel=.true., thr=rtol, more="KD_ML_TOT [m2 s-1]")
  call check_real(error, CS%Hmix * fx%GV%H_to_m, 40.0, rel=.true., thr=rtol, more="HMIX_FIXED [m]")
  call check_real(error, CS%prandtl_bkgnd, 15.0, more="PRANDTL_BKGND")
  call check(error, CS%debug, .true., more="DEBUG")
  call finish(fx, CS)

  call begin(fx, CS, "bkgnd_init_kdmin", [character(len=60) :: 'KV = 3.0e-4', 'KD = 2.0e-5', 'KD_MIN = 4.0e-6'], .true.)
  call check_real(error, CS%Kd_min * fx%GV%HZ_T_to_m2_s, 4.0e-6, rel=.true., thr=rtol, more="KD_MIN [m2 s-1]")
  call finish(fx, CS)
end subroutine test_overrides

!> If KD_ML_TOT is not set, the deprecated KDML sets the mixed layer diffusivity, with a warning, but
!! only if it differs from KD.  When it is the same as KD, there is no elevated mixed layer diffusivity.
subroutine test_kdml(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(bkgnd_mixing_cs), pointer :: CS ! The control structure
  real, allocatable :: kdl(:), kdi(:), kv(:) ! The profiles in the first column [m2 s-1]
  integer :: i, j

  call begin(fx, CS, "bkgnd_init_kdml", [character(len=60) :: 'KV = 3.0e-4', 'KD = 2.0e-5', 'KDML = 1.0e-3', &
                                         'HMIX_FIXED = 150.0'], .false.)
  i = fx%G%isc ; j = fx%G%jsc
  call check_real(error, CS%Kd_tot_ml * fx%GV%HZ_T_to_m2_s, 1.0e-3, rel=.true., thr=rtol, more="KDML [m2 s-1]")
  ! The profile is KD_ML_TOT in the layers above a depth of HMIX_FIXED and KD below it.  The layers are 100 m thick,
  ! and the depth of the middle of a layer is used, so the first layer (50 m) is in the mixed layer and the
  ! second (150 m) is at its bottom.  The interior diffusivity is reached from the second layer on.
  call background_profiles(fx, CS, i, j, kdl, kdi, kv)
  call check_real(error, kdl(1), 1.0e-3, rel=.true., thr=rtol, more="the top layer has the mixed layer diffusivity")
  call check_real(error, kdl(fx%GV%ke), 2.0e-5, rel=.true., thr=rtol, &
        more="the bottom layer has the interior diffusivity")
  call finish(fx, CS)

  call begin(fx, CS, "bkgnd_init_kdml_same", [character(len=60) :: 'KV = 3.0e-4', 'KD = 2.0e-5', 'KDML = 2.0e-5', &
                                              'HMIX_FIXED = 150.0'], .false.)
  call check_real(error, CS%Kd_tot_ml * fx%GV%HZ_T_to_m2_s, 2.0e-5, rel=.true., thr=rtol, &
                  more="KDML equal to KD leaves the mixed layer diffusivity at KD [m2 s-1]")
  call finish(fx, CS)
end subroutine test_kdml

!> With a physically based boundary layer scheme elsewhere, the mixed layer diffusivity is the interior value
!! and the background diffusivity is the same in all layers.
subroutine test_physical_obl(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(bkgnd_mixing_cs), pointer :: CS ! The control structure
  real, allocatable :: kdl(:), kdi(:), kv(:) ! The profiles in the first column [m2 s-1]
  integer :: k

  call begin(fx, CS, "bkgnd_init_phys_obl", [character(len=60) :: 'KV = 3.0e-4', 'KD = 2.0e-5'], .true.)
  call check(error, CS%physical_OBL_scheme, .true., more="the boundary layer flag is what the caller gave")
  call check_real(error, CS%Kd_tot_ml * fx%GV%HZ_T_to_m2_s, 2.0e-5, rel=.true., thr=rtol, &
                  more="the mixed layer diffusivity is KD [m2 s-1]")
  call background_profiles(fx, CS, fx%G%isc, fx%G%jsc, kdl, kdi, kv)
  do k=1,fx%GV%ke
    call check_real(error, kdl(k), 2.0e-5, rel=.true., thr=rtol, more="layer diffusivity in layer "//char(48+k))
  enddo
  call check_real_array(error, kdi(2:fx%GV%ke), spread(2.0e-5, 1, fx%GV%ke-1), thr=rtol*2.0e-5, &
                        more="interior interface diffusivities")
  ! The viscosity at the interior interfaces is PRANDTL_BKGND times the diffusivity, which is 1 by default,
  ! and the top and bottom interfaces have neither.
  call check_real_array(error, kv(2:fx%GV%ke), spread(2.0e-5, 1, fx%GV%ke-1), thr=rtol*2.0e-5, &
                        more="interior interface viscosities")
  call check_real(error, kv(1) + kv(fx%GV%ke+1) + kdi(1) + kdi(fx%GV%ke+1), 0.0, thr=0.0, &
                  more="the top and bottom interfaces have no diffusivity or viscosity")
  call finish(fx, CS)
end subroutine test_physical_obl

!> The Henyey parameters are read, with OMEGA in rad/s, and the diffusivity of each row follows the formula
!! max(KD_MIN, KD |sin(lat)| acosh(N0_2Omega / |sin(lat)|) 2 / acosh(2 N0_2Omega)), which is Kd at 30 degrees.
subroutine test_henyey(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(bkgnd_mixing_cs), pointer :: CS ! The control structure
  real, allocatable :: kdl(:), kdi(:), kv(:) ! The profiles in the first column [m2 s-1]
  real :: s, ex ! The sine of the latitude [nondim] and the expected diffusivity [m2 s-1]
  integer :: i, j

  call begin(fx, CS, "bkgnd_init_henyey", [character(len=60) :: 'KV = 3.0e-4', 'KD = 2.0e-5', &
             'HENYEY_IGW_BACKGROUND = True', 'HENYEY_N0_2OMEGA = 15.0', 'OMEGA = 6.0e-5', &
             'HENYEY_MAX_LAT = 70.0', 'KD_MIN = 1.0e-6'], .true.)
  call check(error, CS%Henyey_IGW_background, .true., more="HENYEY_IGW_BACKGROUND")
  call check_real(error, CS%N0_2Omega, 15.0, more="HENYEY_N0_2OMEGA")
  call check_real(error, CS%omega * fx%US%s_to_T, 6.0e-5, rel=.true., thr=rtol, more="OMEGA [s-1]")
  call check_real(error, CS%Henyey_max_lat, 70.0, more="HENYEY_MAX_LAT")
  call check(error, trim(CS%bkgnd_scheme_str) == "HENYEY_IGW_BACKGROUND", .true., more="the scheme identifier")
  i = fx%G%isc ; j = fx%G%jsc
  call background_profiles(fx, CS, i, j, kdl, kdi, kv)
  s = abs(sin(fx%G%geoLatT(i,j) * deg_to_rad))
  ex = 2.0e-5 * (s * log((15.0 / s) + sqrt(((15.0 / s)**2) - 1.0))) * 2.0 / log(30.0 + sqrt((30.0**2) - 1.0))
  ex = max(1.0e-6, ex)
  if (abs(fx%G%geoLatT(i,j)) > 70.0) ex = 1.0e-6
  call check_real(error, kdl(1), ex, rel=.true., thr=1.0e-10, &
        more="the Henyey diffusivity at the latitude of the column")
  call finish(fx, CS)
end subroutine test_henyey

!> The tanh latitude function has a scale that is read, and the diffusivity is
!! max(KD_MIN, KD (1 + scale 0.5 tanh((|lat| - 35) / 5))).
subroutine test_tanh(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(bkgnd_mixing_cs), pointer :: CS ! The control structure
  real, allocatable :: kdl(:), kdi(:), kv(:) ! The profiles in the first column [m2 s-1]
  real :: ex ! The expected diffusivity [m2 s-1]
  integer :: i, j

  call begin(fx, CS, "bkgnd_init_tanh", [character(len=60) :: 'KV = 3.0e-4', 'KD = 2.0e-5', &
             'KD_TANH_LAT_FN = True', 'KD_TANH_LAT_SCALE = 0.4', 'KD_MIN = 1.0e-6'], .true.)
  call check(error, CS%Kd_tanh_lat_fn, .true., more="KD_TANH_LAT_FN")
  call check_real(error, CS%Kd_tanh_lat_scale, 0.4, more="KD_TANH_LAT_SCALE")
  call check(error, trim(CS%bkgnd_scheme_str) == "none", .true., more="the tanh function is not a scheme identifier")
  i = fx%G%isc ; j = fx%G%jsc
  call background_profiles(fx, CS, i, j, kdl, kdi, kv)
  ex = max(1.0e-6, 2.0e-5 * (1.0 + (0.4 * 0.5 * tanh((abs(fx%G%geoLatT(i,j)) - 35.0) / 5.0))))
  call check_real(error, kdl(1), ex, rel=.true., thr=1.0e-10, more="the tanh diffusivity at the latitude of the column")
  call finish(fx, CS)
end subroutine test_tanh

!> The Bryan-Lewis parameters are read, with C3 in 1/m, and the profile at the interfaces is
!! c1 + (c2 / pi) atan(c3 (z - c4)), with the depth z of the interface in m, and the viscosity is the
!! diffusivity times PRANDTL_BKGND, which has to be KV / KD.
subroutine test_bryan_lewis(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(bkgnd_mixing_cs), pointer :: CS ! The control structure
  real, allocatable :: kdl(:), kdi(:), kv(:) ! The profiles in the first column [m2 s-1]
  real :: ex, z ! The expected diffusivity [m2 s-1] and the depth of an interface [m]
  integer :: k

  call begin(fx, CS, "bkgnd_init_bl", [character(len=60) :: 'KV = 2.0e-4', 'KD = 1.0e-5', &
             'BRYAN_LEWIS_DIFFUSIVITY = True', 'BRYAN_LEWIS_C1 = 8.0e-5', 'BRYAN_LEWIS_C2 = 1.05e-4', &
             'BRYAN_LEWIS_C3 = 4.5e-3', 'BRYAN_LEWIS_C4 = 250.0', 'PRANDTL_BKGND = 20.0'], .true.)
  call check(error, CS%Bryan_Lewis_diffusivity, .true., more="BRYAN_LEWIS_DIFFUSIVITY")
  call check_real(error, CS%Bryan_Lewis_c1 * fx%US%Z2_T_to_m2_s, 8.0e-5, rel=.true., thr=rtol, &
                  more="BRYAN_LEWIS_C1 [m2 s-1]")
  call check_real(error, CS%Bryan_Lewis_c2 * fx%US%Z2_T_to_m2_s, 1.05e-4, rel=.true., thr=rtol, &
                  more="BRYAN_LEWIS_C2 [m2 s-1]")
  call check_real(error, CS%Bryan_Lewis_c3 * fx%US%m_to_Z, 4.5e-3, rel=.true., thr=rtol, more="BRYAN_LEWIS_C3 [m-1]")
  call check_real(error, CS%Bryan_Lewis_c4 * fx%US%Z_to_m, 250.0, rel=.true., thr=rtol, more="BRYAN_LEWIS_C4 [m]")
  call check(error, trim(CS%bkgnd_scheme_str) == "BRYAN_LEWIS_DIFFUSIVITY", .true., more="the scheme identifier")
  call background_profiles(fx, CS, fx%G%isc, fx%G%jsc, kdl, kdi, kv)
  do k=2,fx%GV%ke+1
    z = 100.0 * real(k-1)
    ex = 8.0e-5 + ((1.05e-4 / pi) * atan(4.5e-3 * (z - 250.0)))
    call check_real(error, kdi(k), ex, rel=.true., thr=1.0e-9, &
          more="Bryan-Lewis diffusivity at the interface "//char(48+k))
    call check_real(error, kv(k), 20.0 * ex, rel=.true., thr=1.0e-9, &
          more="Bryan-Lewis viscosity at the interface "//char(48+k))
  enddo
  call finish(fx, CS)
end subroutine test_bryan_lewis

!> The parameters of the horizontally varying background are read.  The diffusivity does not vary with depth, and is
!! the sum of the equatorial value, the PSI values of the two hemispheres, and the Ledwell value, which is
!! reduced within 10 degrees of the equator.
subroutine test_horiz_varying(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(bkgnd_mixing_cs), pointer :: CS ! The control structure
  real, allocatable :: kdl(:), kdi(:), kv(:) ! The profiles in the first column [m2 s-1]
  real :: lat, ex ! The latitude of the column [degrees_N] and the expected diffusivity [m2 s-1]
  integer :: i, j

  call begin(fx, CS, "bkgnd_init_horiz", [character(len=60) :: 'KV = 2.0e-4', 'KD = 1.0e-5', &
             'HORIZ_VARYING_BACKGROUND = True', 'BCKGRND_VDC1 = 2.0e-5', 'BCKGRND_VDC_EQ = 3.0e-6', &
             'BCKGRND_VDC_PSIM = 1.5e-5', 'BCKGRND_VDC_BAN = 2.0e-4', 'PRANDTL_BKGND = 20.0'], .true.)
  call check(error, CS%horiz_varying_background, .true., more="HORIZ_VARYING_BACKGROUND")
  call check_real(error, CS%bckgrnd_vdc1 * fx%GV%HZ_T_to_m2_s, 2.0e-5, rel=.true., thr=rtol, &
        more="BCKGRND_VDC1 [m2 s-1]")
  call check_real(error, CS%bckgrnd_vdc_eq * fx%GV%HZ_T_to_m2_s, 3.0e-6, rel=.true., thr=rtol, &
                  more="BCKGRND_VDC_EQ [m2 s-1]")
  call check_real(error, CS%bckgrnd_vdc_psim * fx%GV%HZ_T_to_m2_s, 1.5e-5, rel=.true., thr=rtol, &
                  more="BCKGRND_VDC_PSIM [m2 s-1]")
  call check_real(error, CS%bckgrnd_vdc_Banda * fx%GV%HZ_T_to_m2_s, 2.0e-4, rel=.true., thr=rtol, &
                  more="BCKGRND_VDC_BAN [m2 s-1]")
  call check(error, trim(CS%bkgnd_scheme_str) == "HORIZ_VARYING_BACKGROUND", .true., more="the scheme identifier")
  i = fx%G%isc ; j = fx%G%jsc
  lat = fx%G%geoLatT(i,j)
  call background_profiles(fx, CS, i, j, kdl, kdi, kv)
  ex = 3.0e-6 + (1.5e-5 * exp(-(0.4 * (lat + 28.9))**2)) + (1.5e-5 * exp(-(0.4 * (lat - 28.9))**2))
  if (abs(lat) <= 10.0) then ; ex = ex + (2.0e-5 * (lat / 10.0)**2) ; else ; ex = ex + 2.0e-5 ; endif
  if (mod(fx%G%geoLonT(i,j) + 360.0, 360.0) > 103.0 .and. mod(fx%G%geoLonT(i,j) + 360.0, 360.0) < 142.0 .and. &
      lat > -8.3 .and. lat < -1.0) ex = 2.0e-4
  call check_real(error, kdi(2), ex, rel=.true., thr=1.0e-9, more="the diffusivity at the latitude of the column")
  call check_real(error, kdl(fx%GV%ke), ex, rel=.true., thr=1.0e-9, more="the diffusivity does not depend on depth")
  call check_real(error, kv(2), 20.0 * ex, rel=.true., thr=1.0e-9, more="the viscosity is PRANDTL_BKGND times Kd")
  call finish(fx, CS)
end subroutine test_horiz_varying

!> The scheme identifier is set by the first scheme and the CVMix background parameter is reported by the
!! function that other modules use.  Setting a scheme twice is fatal, so is not tested.
subroutine test_schemes(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(bkgnd_mixing_cs), pointer :: CS ! The control structure

  call test_fixture_init(fx, "bkgnd_schemes_off", [character(len=60) :: 'KV = 1.0e-4'])
  call check(error, CVMix_bkgnd_is_used(fx%PF), .false., more="CVMix background is not used by default")
  call test_fixture_end(fx)
  call test_fixture_init(fx, "bkgnd_schemes_on", [character(len=60) :: 'KV = 1.0e-4', 'USE_CVMix_BACKGROUND = True'])
  call check(error, CVMix_bkgnd_is_used(fx%PF), .true., more="CVMix background is used if the parameter is set")
  call test_fixture_end(fx)

  allocate(CS)
  call check(error, trim(CS%bkgnd_scheme_str) == "none", .true., more="the scheme is not set at first")
  call check_bkgnd_scheme(CS, "FIRST_SCHEME")
  call check(error, trim(CS%bkgnd_scheme_str) == "FIRST_SCHEME", .true., more="the scheme is set by the call")
  deallocate(CS)
end subroutine test_schemes

!> A second initialization with the control structure already set only warns and changes nothing, and the end
!! routine releases the control structure.
subroutine test_second_call(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(bkgnd_mixing_cs), pointer :: CS, first ! The control structure and a pointer to the first one

  call begin(fx, CS, "bkgnd_second", [character(len=60) :: 'KV = 1.0e-4', 'KD = 3.0e-5'], .true.)
  first => CS
  call bkgnd_mixing_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS, .false.)
  call check(error, associated(CS, first), .true., more="the control structure is unchanged by a second call")
  call check(error, CS%physical_OBL_scheme, .true., more="the second call does not change the boundary layer flag")
  call bkgnd_mixing_end(CS)
  call check(error, associated(CS), .false., more="the control structure is released by the end routine")
  call test_fixture_end(fx)
end subroutine test_second_call

end module MOM_bkgnd_mixing_init_tests
