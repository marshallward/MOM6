! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the layer thickness, temperature, salinity and velocity initialization of the ISOMIP, benchmark,
!! Phillips, Neverworld, lock exchange and external gravity wave configurations in src/user.
!!
!! The grid of these tests is 400 x 300 km, with cell centers at x = -150, -50, 50 and 150 km and y = -100, 0 and
!! 100 km (set by the drivers), and 5 layers.  Expected values are in MKS units, so that when the tests are run
!! with dimensional rescaling they check the unit conversions.  Where an equation of state is needed it is linear,
!! with a density of 1000 + 0.8 S - 0.2 T [kg m-3], so that the profiles that fit the layer densities can be
!! checked exactly.
module MOM_user_init2_tests

use MOM_EOS, only : EOS_type, EOS_init, calculate_density
use MOM_grid, only : ocean_grid_type
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, fail
use MOM_unit_scaling, only : unit_scale_type
use MOM_variables, only : thermo_var_ptrs
use MOM_verticalGrid, only : verticalGrid_type
use testdrive, only : error_type, new_unittest, unittest_type

use benchmark_initialization, only : benchmark_initialize_thickness, benchmark_init_temperature_salinity
use external_gwave_initialization, only : external_gwave_initialize_thickness
use ISOMIP_initialization, only : ISOMIP_initialize_thickness, ISOMIP_initialize_temperature_salinity
use lock_exchange_initialization, only : lock_exchange_initialize_thickness
use Neverworld_initialization, only : Neverworld_initialize_thickness
use Phillips_initialization, only : Phillips_initialize_thickness, Phillips_initialize_velocity

implicit none ; private

public :: collect_tests

real, parameter :: pi = 4.0*atan(1.0) !< The ratio of the circumference of a circle to its diameter [nondim]
real, parameter :: unset = -7.0e20 !< A value that the routines should overwrite in every compute-domain point [A]
character(len=60), parameter :: eos_params(4) = [character(len=60) :: 'EQN_OF_STATE = "LINEAR"', &
    'RHO_T0_S0 = 1000.0', 'DRHO_DT = -0.2', 'DRHO_DS = 0.8'] !< The parameters of the linear equation of state

contains

!> Collect the tests
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("ISOMIP thicknesses in z* and sigma coordinates", test_isomip_zsigma), &
    new_unittest("ISOMIP thicknesses in layer coordinates follow the layer densities", test_isomip_layer), &
    new_unittest("ISOMIP z* temperature and salinity are linear in depth", test_isomip_ts_z), &
    new_unittest("ISOMIP layer temperature and salinity fit the layer densities", test_isomip_ts_layer), &
    new_unittest("benchmark temperature and salinity fit the layer densities", test_benchmark_ts), &
    new_unittest("benchmark thicknesses follow the thermocline profile", test_benchmark_thickness), &
    new_unittest("Phillips thicknesses are displaced by a tanh jet", test_phillips_thickness), &
    new_unittest("Phillips velocity perturbation", test_phillips_velocity), &
    new_unittest("Neverworld thicknesses follow the profile and add up to the depth", test_neverworld_thickness), &
    new_unittest("lock exchange thicknesses on either side of the front", test_lock_exchange), &
    new_unittest("external gravity wave thicknesses are uniform with an SSH anomaly", test_external_gwave) ]
end subroutine collect_tests

!> Allocate a 3-d array on the data domain of the grid and fill it with a value
subroutine alloc3(G, GV, a, val)
  type(ocean_grid_type),    intent(in)  :: G  !< The grid
  type(verticalGrid_type),  intent(in)  :: GV !< The vertical grid
  real, allocatable,        intent(out) :: a(:,:,:) !< The array [A]
  real,                     intent(in)  :: val !< The value [A]

  allocate(a(G%isd:G%ied, G%jsd:G%jed, GV%ke), source=val)
end subroutine alloc3

!> Allocate a 2-d array on the data domain of the grid and fill it with a value
subroutine alloc2(G, a, val)
  type(ocean_grid_type),    intent(in)  :: G  !< The grid
  real, allocatable,        intent(out) :: a(:,:) !< The array [A]
  real,                     intent(in)  :: val !< The value [A]

  allocate(a(G%isd:G%ied, G%jsd:G%jed), source=val)
end subroutine alloc2

!> Check that a column of a 3-d field matches expected values
subroutine check_col(error, a, G, i, j, want, scale, tol, label)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  type(ocean_grid_type),    intent(in) :: G      !< The grid
  real, dimension(G%isd:G%ied,G%jsd:G%jed,*), &
                            intent(in) :: a      !< The field [A]
  integer,                  intent(in) :: i      !< The i-index of the column
  integer,                  intent(in) :: j      !< The j-index of the column
  real,                     intent(in) :: want(:) !< The expected values in MKS units [a]
  real,                     intent(in) :: scale  !< The factor that converts the field to MKS units [a A-1]
  real,                     intent(in) :: tol    !< The tolerance, relative to the larger of the expected value and
                                                 !! 1 [nondim]
  character(len=*),         intent(in) :: label  !< The name of the test case, for failure messages
  integer :: k

  do k=1,size(want)
    call check_real(error, a(i,j,k)*scale, want(k), thr=tol*max(1.0, abs(want(k))), &
                    more=trim(label)//": layer "//char(48+k)//" in column "//char(48+i-G%isc+1)//","// &
                    char(48+j-G%jsc+1))
  enddo
end subroutine check_col

!> Check that the compute-domain values of a 3-d field are all unchanged from the unset value
logical function untouched(a, G, nz)
  type(ocean_grid_type), intent(in) :: G  !< The grid
  integer,               intent(in) :: nz !< The number of layers
  real, dimension(G%isd:G%ied,G%jsd:G%jed,nz), &
                         intent(in) :: a  !< The field [A]

  untouched = all(a(G%isc:G%iec,G%jsc:G%jec,:) == unset)
end function untouched

!> Set the layer densities [kg m-3] of the grid, returning the previous ones
subroutine set_rlay(fx, rlay_mks, old)
  type(test_fixture_type), intent(in)  :: fx !< The model setup
  real,                    intent(in)  :: rlay_mks(:) !< The new layer densities [kg m-3]
  real, allocatable,       intent(out) :: old(:) !< The previous layer densities [R ~> kg m-3]

  old = fx%GV%Rlay(:)
  fx%GV%Rlay(:) = rlay_mks(:) * fx%US%kg_m3_to_R
end subroutine set_rlay

!> In z* the ISOMIP layers are 200 m thick, and in a shallower column the layers near the bottom are squeezed to a
!! minimum thickness (here 0.01 m); in sigma they are a fifth of the depth.
subroutine test_isomip_zsigma(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(thermo_var_ptrs) :: tv ! An empty thermodynamic state
  real, allocatable :: h(:,:,:) ! Layer thicknesses [Z ~> m]
  real, allocatable :: depth(:,:) ! The bottom depth [Z ~> m]
  integer :: i, j

  call test_fixture_init(fx, "user_init2_isomip_z", [character(len=60) :: 'REGRIDDING_COORDINATE_MODE = "ZSTAR"', &
                         'MIN_THICKNESS = 0.01'])
  call alloc3(fx%G, fx%GV, h, unset) ; call alloc2(fx%G, depth, 1000.0*fx%US%m_to_Z)
  depth(fx%G%isc+1,:) = 500.0*fx%US%m_to_Z
  call ISOMIP_initialize_thickness(h, depth, fx%G, fx%GV, fx%US, fx%PF, tv, .true.)
  call check(error, untouched(h, fx%G, fx%GV%ke), more="ISOMIP z*: just_read leaves the thicknesses alone")
  call ISOMIP_initialize_thickness(h, depth, fx%G, fx%GV, fx%US, fx%PF, tv, .false.)
  do j=fx%G%jsc,fx%G%jec
    call check_col(error, h, fx%G, fx%G%isc, j, spread(200.0, 1, 5), fx%US%Z_to_m, 1.0e-12, "ISOMIP z*")
    call check_col(error, h, fx%G, fx%G%isc+1, j, [200.0, 200.0, 100.0 - 0.02, 0.01, 0.01], fx%US%Z_to_m, 1.0e-12, &
                   "ISOMIP z* shallow")
  enddo
  call test_fixture_end(fx)

  call test_fixture_init(fx, "user_init2_isomip_s", [character(len=60) :: 'REGRIDDING_COORDINATE_MODE = "SIGMA"'])
  h(:,:,:) = unset
  call ISOMIP_initialize_thickness(h, depth, fx%G, fx%GV, fx%US, fx%PF, tv, .false.)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_col(error, h, fx%G, i, j, spread(0.2*depth(i,j)*fx%US%Z_to_m, 1, 5), fx%US%Z_to_m, 1.0e-12, &
                   "ISOMIP sigma")
  enddo ; enddo
  call test_fixture_end(fx)
end subroutine test_isomip_zsigma

!> In layer coordinates the ISOMIP interfaces are at the depths at which the profile between the surface and bottom
!! densities (here 1027.42 and 1028.02 kg m-3) reaches the mean of the two adjacent layer densities.  Layers with
!! densities at 0.1, 0.3, ... 0.9 of that range have interfaces at 0.2, 0.4, 0.6 and 0.8 of the maximum depth.  In a
!! shallower column the interfaces are pushed up from the bottom, leaving Angstrom thicknesses below the sea floor.
subroutine test_isomip_layer(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state, with an equation of state
  real, allocatable :: h(:,:,:) ! Layer thicknesses [Z ~> m]
  real, allocatable :: depth(:,:) ! The bottom depth [Z ~> m]
  real, allocatable :: rlay_old(:) ! The previous layer densities [R ~> kg m-3]
  real :: ang ! One Angstrom [m]
  integer :: j

  call test_fixture_init(fx, "user_init2_isomip_l", [character(len=60) :: eos_params])
  call EOS_init(fx%PF, EOS, fx%US) ; tv%eqn_of_state => EOS
  ang = fx%GV%Angstrom_Z * fx%US%Z_to_m
  call set_rlay(fx, 1027.42 + 0.6*[0.1, 0.3, 0.5, 0.7, 0.9], rlay_old)
  call alloc3(fx%G, fx%GV, h, unset) ; call alloc2(fx%G, depth, 1000.0*fx%US%m_to_Z)
  depth(fx%G%isc+1,:) = 500.0*fx%US%m_to_Z
  call ISOMIP_initialize_thickness(h, depth, fx%G, fx%GV, fx%US, fx%PF, tv, .true.)
  call check(error, untouched(h, fx%G, fx%GV%ke), more="ISOMIP layer: just_read leaves the thicknesses alone")
  call ISOMIP_initialize_thickness(h, depth, fx%G, fx%GV, fx%US, fx%PF, tv, .false.)
  do j=fx%G%jsc,fx%G%jec
    call check_col(error, h, fx%G, fx%G%isc, j, spread(200.0, 1, 5), fx%US%Z_to_m, 1.0e-9, "ISOMIP layer")
    call check_col(error, h, fx%G, fx%G%isc+1, j, [200.0, 200.0, 100.0 - 2.0*ang, ang, ang], fx%US%Z_to_m, 1.0e-9, &
                   "ISOMIP layer shallow")
  enddo
  fx%GV%Rlay(:) = rlay_old(:)
  call test_fixture_end(fx)
end subroutine test_isomip_layer

!> In z* coordinates the ISOMIP temperature and salinity are linear in depth between the surface and bottom values,
!! evaluated at the middle of each layer, so for 200 m layers at 100, 300, ... 900 m the values are the surface value
!! plus the bottom - surface difference times 0.1, 0.3, ... 0.9.
subroutine test_isomip_ts_z(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(EOS_type), target :: EOS ! The equation of state
  real, allocatable :: h(:,:,:) ! Layer thicknesses [Z ~> m]
  real, allocatable :: depth(:,:) ! The bottom depth [Z ~> m]
  real, allocatable :: T(:,:,:), S(:,:,:) ! Temperature [C ~> degC] and salinity [S ~> ppt]
  real :: frac(5) ! The fraction of the way from the surface to the bottom value [nondim]
  integer :: k

  call test_fixture_init(fx, "user_init2_isomip_tsz", [character(len=60) :: 'REGRIDDING_COORDINATE_MODE = "ZSTAR"', &
                         'ISOMIP_T_BOT = -1.0', 'ISOMIP_S_BOT = 34.6'])
  call EOS_init(fx%PF, EOS, fx%US)
  call alloc3(fx%G, fx%GV, h, 200.0*fx%US%m_to_Z) ; call alloc3(fx%G, fx%GV, T, unset)
  call alloc3(fx%G, fx%GV, S, unset) ; call alloc2(fx%G, depth, 1000.0*fx%US%m_to_Z)
  call ISOMIP_initialize_temperature_salinity(T, S, h, depth, fx%G, fx%GV, fx%US, fx%PF, EOS, .true.)
  call check(error, untouched(T, fx%G, fx%GV%ke) .and. untouched(S, fx%G, fx%GV%ke), &
             more="ISOMIP z*: just_read leaves T and S alone")
  call ISOMIP_initialize_temperature_salinity(T, S, h, depth, fx%G, fx%GV, fx%US, fx%PF, EOS, .false.)
  do k=1,5 ; frac(k) = 0.2*real(k) - 0.1 ; enddo
  call check_col(error, S, fx%G, fx%G%isc, fx%G%jsc, 33.8 + 0.8*frac, fx%US%S_to_ppt, 1.0e-12, "ISOMIP z* salinity")
  call check_col(error, T, fx%G, fx%G%iec, fx%G%jec, -1.9 + 0.9*frac, fx%US%C_to_degC, 1.0e-12, "ISOMIP z* temperature")
  call test_fixture_end(fx)
end subroutine test_isomip_ts_z

!> In layer coordinates the temperature (or the salinity, if FIT_SALINITY) of each layer is adjusted from the linear
!! profile so that the density of the layer is its target, and the other field keeps its linear profile.  With a
!! linear equation of state, the fit is exact.
subroutine test_isomip_ts_layer(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(EOS_type), target :: EOS ! The equation of state
  real, allocatable :: h(:,:,:) ! Layer thicknesses [Z ~> m]
  real, allocatable :: depth(:,:) ! The bottom depth [Z ~> m]
  real, allocatable :: T(:,:,:), S(:,:,:) ! Temperature [C ~> degC] and salinity [S ~> ppt]
  real, allocatable :: rlay_old(:) ! The previous layer densities [R ~> kg m-3]
  real :: rlay(5) ! The target layer densities [kg m-3]
  real :: rho ! A density [R ~> kg m-3]
  real :: z_mid(5) ! The depths of the middle of the layers [m]
  integer :: k, n
  character(len=60) :: fit_param ! The parameter line that sets how the profiles are fit

  rlay = 1027.42 + 0.6*[0.1, 0.3, 0.5, 0.7, 0.9]
  z_mid = [100.0, 300.0, 500.0, 700.0, 900.0]
  do n=1,2
    fit_param = 'FIT_SALINITY = False' ; if (n == 2) fit_param = 'FIT_SALINITY = True'
    call test_fixture_init(fx, "user_init2_isomip_tsl", [character(len=60) :: eos_params, fit_param, &
                           'T_REF = 0.0', 'ISOMIP_T_BOT = -1.0', 'ISOMIP_S_BOT = 34.6'])
    call EOS_init(fx%PF, EOS, fx%US)
    call set_rlay(fx, rlay, rlay_old)
    call alloc3(fx%G, fx%GV, h, 200.0*fx%US%m_to_Z) ; call alloc3(fx%G, fx%GV, T, unset)
    call alloc3(fx%G, fx%GV, S, unset) ; call alloc2(fx%G, depth, 1000.0*fx%US%m_to_Z)
    call ISOMIP_initialize_temperature_salinity(T, S, h, depth, fx%G, fx%GV, fx%US, fx%PF, EOS, .true.)
    call check(error, untouched(T, fx%G, fx%GV%ke) .and. untouched(S, fx%G, fx%GV%ke), &
               more="ISOMIP layer: just_read leaves T and S alone")
    call ISOMIP_initialize_temperature_salinity(T, S, h, depth, fx%G, fx%GV, fx%US, fx%PF, EOS, .false.)
    do k=1,5
      call calculate_density(T(fx%G%isc,fx%G%jsc,k), S(fx%G%isc,fx%G%jsc,k), 0.0, rho, EOS)
      call check_real(error, rho*fx%US%R_to_kg_m3, rlay(k), thr=1.0e-9, &
                      more="ISOMIP layer: the density of each layer is its target [kg m-3]")
    enddo
    if (n == 1) then
      ! The salinity keeps its linear profile, 33.8 + 0.8 z / H.
      call check_col(error, S, fx%G, fx%G%isc+1, fx%G%jsc+1, 33.8 + 0.8*z_mid/1000.0, fx%US%S_to_ppt, 1.0e-12, &
                     "ISOMIP layer salinity profile, with the temperature fit")
    else
      ! The temperature keeps its linear profile, -1.9 + 0.9 z / H
      call check_col(error, T, fx%G, fx%G%isc+1, fx%G%jsc+1, -1.9 + 0.9*z_mid/1000.0, fx%US%C_to_degC, 1.0e-12, &
                     "ISOMIP layer temperature profile, with the salinity fit")
    endif
    fx%GV%Rlay(:) = rlay_old(:)
    call test_fixture_end(fx)
  enddo
end subroutine test_isomip_ts_layer

!> The benchmark temperatures are those at which the density at a salinity of 35 ppt is each layer's target
!! density, starting from the temperature of the lightest layer with a varying density, T_LIGHT.  The temperature
!! of the layers above it is the sea surface temperature, which varies across the basin from
!! (T_light + T_bottom)/2 - 0.9 (T_light - T_bottom)/2 cos(pi y / L_y).
subroutine test_benchmark_ts(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(EOS_type), target :: EOS ! The equation of state
  real, allocatable :: T(:,:,:), S(:,:,:) ! Temperature [C ~> degC] and salinity [S ~> ppt]
  real, allocatable :: rlay_old(:) ! The previous layer densities [R ~> kg m-3]
  real :: rlay(5) ! The target layer densities [kg m-3]
  real :: rho, sst ! A density [R ~> kg m-3] and the sea surface temperature [degC]
  integer :: k, j, nk_old

  call test_fixture_init(fx, "user_init2_bench_ts", [character(len=60) :: eos_params, 'BENCHMARK_T_LIGHT = 25.0'])
  call EOS_init(fx%PF, EOS, fx%US)
  ! Densities for T = 29, 27, 25, 23, 21 at a salinity of 35: 1000 - 0.2 T + 28.  The third layer, the lightest one
  ! whose density varies, has a temperature of BENCHMARK_T_LIGHT = 25.
  rlay = [1022.2, 1022.6, 1023.0, 1023.4, 1023.8]
  call set_rlay(fx, rlay, rlay_old)
  nk_old = fx%GV%nk_rho_varies ; fx%GV%nk_rho_varies = 2
  call alloc3(fx%G, fx%GV, T, unset) ; call alloc3(fx%G, fx%GV, S, unset)
  call benchmark_init_temperature_salinity(T, S, fx%G, fx%GV, fx%US, fx%PF, EOS, 0.0, .true.)
  call check(error, untouched(T, fx%G, fx%GV%ke) .and. untouched(S, fx%G, fx%GV%ke), &
             more="benchmark: just_read leaves T and S alone")
  call benchmark_init_temperature_salinity(T, S, fx%G, fx%GV, fx%US, fx%PF, EOS, 0.0, .false.)
  do j=fx%G%jsc,fx%G%jec
    ! The temperature of the lightest layer with varying density (the third) is 25, and the layers below it are
    ! 2 degC colder for each 0.4 kg m-3 of density, which is the temperature derivative of the linear EOS.
    call check_real(error, T(fx%G%isc,j,3)*fx%US%C_to_degC, 25.0, thr=1.0e-9, more="benchmark: T of layer k1 [degC]")
    call check_real(error, T(fx%G%isc,j,4)*fx%US%C_to_degC, 23.0, thr=1.0e-9, more="benchmark: T of layer 4 [degC]")
    call check_real(error, T(fx%G%isc,j,5)*fx%US%C_to_degC, 21.0, thr=1.0e-9, more="benchmark: T of layer 5 [degC]")
    sst = 0.5*(25.0 + 21.0) - 0.9*0.5*(25.0 - 21.0)*cos(pi*(fx%G%geoLatT(fx%G%isc,j) - fx%G%south_lat)/fx%G%len_lat)
    call check_real(error, T(fx%G%isc,j,1)*fx%US%C_to_degC, sst, thr=1.0e-9, &
      more="benchmark: the SST of layer 1 [degC]")
    call check_real(error, T(fx%G%isc+2,j,2)*fx%US%C_to_degC, sst, thr=1.0e-9, &
      more="benchmark: the SST of layer 2 [degC]")
    do k=3,5
      call calculate_density(T(fx%G%isc,j,k), S(fx%G%isc,j,k), 0.0, rho, EOS)
      call check_real(error, rho*fx%US%R_to_kg_m3, rlay(k), thr=1.0e-9, more="benchmark: layer densities [kg m-3]")
      call check_real(error, S(fx%G%isc,j,k)*fx%US%S_to_ppt, 35.0, thr=1.0e-12, more="benchmark: S is S_REF [ppt]")
    enddo
  enddo
  fx%GV%nk_rho_varies = nk_old ; fx%GV%Rlay(:) = rlay_old(:)
  call test_fixture_end(fx)
end subroutine test_benchmark_ts

!> The benchmark interface between layers k - 1 and k is placed where an exponential-plus-linear thermocline profile,
!! 0.9 exp(z / 500 m) + 0.1 (z / H + 1), equals the fraction of the way from the bottom to the surface temperature at
!! which the interface temperature (the mean of those of the two layers) lies.  The root is found by six Newton
!! iterations from z = 0, which is repeated here, and the interface is limited to be below the 50 m mixed layer and
!! at least one Angstrom above the interface below it.  With layer temperatures of 25, 23, 21, 19 and 17 degC and
!! an SST that varies with latitude, the thicknesses are checked, together with the layers adding up to the depth.
subroutine test_benchmark_thickness(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(EOS_type), target :: EOS ! The equation of state
  real, allocatable :: h(:,:,:) ! Layer thicknesses [Z ~> m]
  real, allocatable :: depth(:,:) ! The bottom depth [Z ~> m]
  real, allocatable :: rlay_old(:) ! The previous layer densities [R ~> kg m-3]
  real :: t0(5), sst, t_int, t_frac ! Layer temperatures and the SST [degC], and a temperature fraction [nondim]
  real :: eta(6) ! The expected interface heights [m]
  real :: want(5) ! The expected thicknesses [m]
  real :: z, err, derr ! The depth of an interface [m], and the error in the profile and its derivative [nondim] [m-1]
  real :: ang ! One Angstrom [m]
  integer :: i, j, k, nk_old, itt, n_clipped ! Indices, the saved nk_rho_varies, and the number of clipped interfaces

  n_clipped = 0
  call test_fixture_init(fx, "user_init2_bench_h", [character(len=60) :: eos_params, 'BENCHMARK_T_LIGHT = 25.0'])
  call EOS_init(fx%PF, EOS, fx%US)
  ang = fx%GV%Angstrom_Z * fx%US%Z_to_m
  call set_rlay(fx, [1023.0, 1023.4, 1023.8, 1024.2, 1024.6], rlay_old)
  nk_old = fx%GV%nk_rho_varies ; fx%GV%nk_rho_varies = 0
  call alloc3(fx%G, fx%GV, h, unset) ; call alloc2(fx%G, depth, 1000.0*fx%US%m_to_Z)
  call benchmark_initialize_thickness(h, depth, fx%G, fx%GV, fx%US, fx%PF, EOS, 0.0, .true.)
  call check(error, untouched(h, fx%G, fx%GV%ke), more="benchmark: just_read leaves the thicknesses alone")
  call benchmark_initialize_thickness(h, depth, fx%G, fx%GV, fx%US, fx%PF, EOS, 0.0, .false.)
  ! The layer temperatures are 25, 23, 21, 19 and 17 degC, from the linear equation of state.
  t0 = [25.0, 23.0, 21.0, 19.0, 17.0]
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    sst = 0.5*(t0(1) + t0(5)) - 0.9*0.5*(t0(1) - t0(5))*cos(pi*(fx%G%geoLatT(i,j) - fx%G%south_lat)/fx%G%len_lat)
    eta(6) = -1000.0
    do k=5,2,-1
      t_int = 0.5*(t0(k) + t0(k-1))
      t_frac = (t_int - t0(5)) / (sst - t0(5))
      z = 0.0
      do itt=1,6
        err = 0.9*exp(z/500.0) + 0.1*(z/1000.0 + 1.0) - t_frac
        derr = 0.9/500.0*exp(z/500.0) + 0.1/1000.0
        z = z - err/derr
      enddo
      eta(k) = z
      if (eta(k) > -50.0) then ; eta(k) = -50.0 ; n_clipped = n_clipped + 1 ; endif
      if (eta(k) < eta(k+1) + ang) eta(k) = eta(k+1) + ang
      want(k) = max(eta(k) - eta(k+1), ang)
    enddo
    want(1) = max(-eta(2), ang)
    call check_col(error, h, fx%G, i, j, want, fx%US%Z_to_m, 1.0e-9, "benchmark")
    call check(error, h(i,j,1)*fx%US%Z_to_m >= 50.0 - 1.0e-9, &
      more="benchmark: the top layer is at least the mixed layer")
    call check_real(error, sum(h(i,j,:))*fx%US%Z_to_m, 1000.0, thr=1.0e-9, &
      more="benchmark: the layers fill the column [m]")
  enddo ; enddo
  call check(error, n_clipped > 0, more="benchmark: the mixed layer limit is exercised at the warm interfaces")
  fx%GV%nk_rho_varies = nk_old ; fx%GV%Rlay(:) = rlay_old(:)
  call test_fixture_end(fx)
end subroutine test_benchmark_thickness

!> The Phillips layers have resting interfaces at depths (5 layers, half-depth stratification at half the depth)
!! of 0, 200, 400, 600, 800 and 1000 m, displaced by a tanh jet of height J: eta_K = eta0_K + J tanh(y / W) for the
!! interior interfaces, so that the thicknesses are 200 - J tanh, 200, 200, 200 and 200 + J tanh.
!! The jet is antisymmetric about the middle of the domain.
subroutine test_phillips_thickness(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  real, allocatable :: h(:,:,:) ! Layer thicknesses [Z ~> m]
  real, allocatable :: depth(:,:) ! The bottom depth [Z ~> m]
  real :: jt ! The displacement of the interior interfaces [m]
  integer :: i, j

  call test_fixture_init(fx, "user_init2_phillips", [character(len=60) :: 'JET_WIDTH = 100.0', 'JET_HEIGHT = 100.0'])
  call alloc3(fx%G, fx%GV, h, unset) ; call alloc2(fx%G, depth, 1000.0*fx%US%m_to_Z)
  call Phillips_initialize_thickness(h, depth, fx%G, fx%GV, fx%US, fx%PF, .true.)
  call check(error, untouched(h, fx%G, fx%GV%ke), more="Phillips: just_read leaves the thicknesses alone")
  call Phillips_initialize_thickness(h, depth, fx%G, fx%GV, fx%US, fx%PF, .false.)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    ! y is measured from the middle of the domain, which is at lat = 0 for these grid parameters
    jt = 100.0*tanh(fx%G%geoLatT(i,j)/100.0)
    call check_col(error, h, fx%G, i, j, [200.0 - jt, 200.0, 200.0, 200.0, 200.0 + jt], fx%US%Z_to_m, 1.0e-12, &
                   "Phillips")
  enddo ; enddo
  call check_real(error, (h(fx%G%isc,fx%G%jsc,1) + h(fx%G%isc,fx%G%jec,1))*fx%US%Z_to_m, 400.0, thr=1.0e-9, &
                  more="Phillips: the jet is antisymmetric about the middle of the domain [m]")
  call check(error, h(fx%G%isc,fx%G%jec,1) < h(fx%G%isc,fx%G%jsc,1), &
             more="Phillips: the top layer is thinner where the jet displacement is positive")
  call test_fixture_end(fx)
end subroutine test_phillips_thickness

!> The Phillips velocity perturbation is proportional to its amplitude and increases with layer number as
!! (k - 1/2) / nz, with the spatial shape given by the formula in the routine.  The geostrophic jet that is
!! documented for the configuration is not part of the initial velocity (see the report for this test suite).
subroutine test_phillips_velocity(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  real, allocatable :: u(:,:,:), v(:,:,:) ! Velocities [L T-1 ~> m s-1]
  real, allocatable :: u2(:,:,:) ! Velocities with twice the amplitude [L T-1 ~> m s-1]
  real :: x2, y2, want ! Normalized positions relative to the domain center [nondim] and the expected velocity [m s-1]
  integer :: i, j, k, m

  call test_fixture_init(fx, "user_init2_phillips_v", [character(len=60) :: 'JET_WIDTH = 100.0', &
                         'JET_HEIGHT = 100.0', 'VELOCITY_IC_PERTURB_AMP = 0.002'])
  allocate(u(fx%G%IsdB:fx%G%IedB, fx%G%jsd:fx%G%jed, fx%GV%ke), source=unset)
  allocate(u2(fx%G%IsdB:fx%G%IedB, fx%G%jsd:fx%G%jed, fx%GV%ke), source=unset)
  allocate(v(fx%G%isd:fx%G%ied, fx%G%JsdB:fx%G%JedB, fx%GV%ke), source=unset)
  call Phillips_initialize_velocity(u, v, fx%G, fx%GV, fx%US, fx%PF, .true.)
  call check(error, all(u == unset) .and. all(v == unset), more="Phillips: just_read leaves the velocities alone")
  call Phillips_initialize_velocity(u, v, fx%G, fx%GV, fx%US, fx%PF, .false.)
  call check(error, all(v(fx%G%isc:fx%G%iec,fx%G%JscB:fx%G%JecB,:) == 0.0), more="Phillips: v is zero")
  do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    ! The velocity at the u-point on the west of the cell, whose longitude is G%geoLonCu(i-1,j)
    x2 = (fx%G%geoLonCu(i-1,j) - fx%G%west_lon - 0.5*fx%G%len_lon) / fx%G%len_lon
    if (i == fx%G%isc) cycle ! The western edge of the domain uses a shifted longitude
    y2 = (fx%G%geoLatCu(i-1,j) - fx%G%south_lat - 0.5*fx%G%len_lat) / fx%G%len_lat
    want = 0.002*((real(k)-0.5)/5.0)*(0.5 - abs(2.0*x2) + 0.1*abs(cos(10.0*pi*x2)) - abs(sin(5.0*pi*y2)))
    do m=1,10
      want = want + 0.2*0.002*((real(k)-0.5)/5.0)*cos(2.0*m*pi*x2 + 2.0*m)*cos(6.0*pi*y2)
    enddo
    call check_real(error, u(i-1,j,k)*fx%US%L_T_to_m_s, want, thr=1.0e-12, more="Phillips: u perturbation [m s-1]")
  enddo ; enddo ; enddo
  call test_fixture_end(fx)

  call test_fixture_init(fx, "user_init2_phillips_v2", [character(len=60) :: 'JET_WIDTH = 100.0', &
                         'JET_HEIGHT = 100.0', 'VELOCITY_IC_PERTURB_AMP = 0.004'])
  call Phillips_initialize_velocity(u2, v, fx%G, fx%GV, fx%US, fx%PF, .false.)
  call check_real(error, maxval(abs(u2(fx%G%IscB:fx%G%IecB,fx%G%jsc:fx%G%jec,:))) * fx%US%L_T_to_m_s, &
                  2.0*maxval(abs(u(fx%G%IscB:fx%G%IecB,fx%G%jsc:fx%G%jec,:))) * fx%US%L_T_to_m_s, thr=1.0e-12, &
                  more="Phillips: the velocity is proportional to the amplitude [m s-1]")
  call test_fixture_end(fx)
end subroutine test_phillips_velocity

!> The Neverworld layers have the thicknesses of INIT_THICKNESS_PROFILE in a column as deep as the profile, so that
!! the interface depths are the cumulative sum of it.  Layer 1 takes whatever remains, so that the layers always
!! add up to the depth, even with a perturbation and noise, and all layers are at least one Angstrom thick.
subroutine test_neverworld_thickness(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  real, allocatable :: h(:,:,:), h_again(:,:,:) ! Layer thicknesses [Z ~> m]
  real, allocatable :: depth(:,:) ! The bottom depth [Z ~> m]
  real :: ang ! One Angstrom [m]
  integer :: i, j

  call test_fixture_init(fx, "user_init2_never", [character(len=60) :: &
                         'INIT_THICKNESS_PROFILE = 100.0, 200.0, 300.0, 200.0, 200.0'])
  ang = fx%GV%Angstrom_Z * fx%US%Z_to_m
  call alloc3(fx%G, fx%GV, h, unset) ; call alloc2(fx%G, depth, 1000.0*fx%US%m_to_Z)
  depth(fx%G%isc+1,:) = 500.0*fx%US%m_to_Z
  call Neverworld_initialize_thickness(h, depth, fx%G, fx%GV, fx%US, fx%PF, 0.0)
  do j=fx%G%jsc,fx%G%jec
    call check_col(error, h, fx%G, fx%G%isc, j, [100.0, 200.0, 300.0, 200.0, 200.0], fx%US%Z_to_m, 1.0e-12, &
                   "Neverworld")
    ! At 500 m the bottom two layers (200 m and 200 m) are 300 m and 400 m below their nominal depths, so the
    ! bottom layer is not possible (nominally 500 - 800 < 0) and the layers above are squeezed in turn.
    call check_real(error, sum(h(fx%G%isc+1,j,:))*fx%US%Z_to_m, 500.0, thr=1.0e-9, &
                    more="Neverworld: shallow column adds up to the depth [m]")
    call check(error, all(h(fx%G%isc+1,j,2:5)*fx%US%Z_to_m >= ang), more="Neverworld: shallow column h >= Angstrom")
  enddo
  call test_fixture_end(fx)

  call test_fixture_init(fx, "user_init2_never_p", [character(len=60) :: &
                         'INIT_THICKNESS_PROFILE = 100.0, 200.0, 300.0, 200.0, 200.0', 'NL_THICKNESS_PERT_AMP = 0.1', &
                         'NL_THICKNESS_NOISE_AMP = 0.05'])
  h(:,:,:) = unset
  call Neverworld_initialize_thickness(h, depth, fx%G, fx%GV, fx%US, fx%PF, 0.0)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real(error, sum(h(i,j,:))*fx%US%Z_to_m, depth(i,j)*fx%US%Z_to_m, thr=1.0e-9, &
                    more="Neverworld with perturbations and noise: the layers add up to the depth [m]")
    call check(error, all(h(i,j,:)*fx%US%Z_to_m >= ang), more="Neverworld with perturbations: h >= Angstrom")
  enddo ; enddo
  ! The perturbation changes the layers (spike of r1 and r2 do not vanish for all points), and the noise
  ! is a deterministic function of position, so the answer does not change between calls.
  call alloc3(fx%G, fx%GV, h_again, unset)
  call Neverworld_initialize_thickness(h_again, depth, fx%G, fx%GV, fx%US, fx%PF, 0.0)
  call check(error, all(h_again(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:) == h(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:)), &
             more="Neverworld: the noise is repeatable")
  call test_fixture_end(fx)
end subroutine test_neverworld_thickness

!> The lock exchange has its interfaces displaced by half of FRONT_DISPLACEMENT at either side of the middle of
!! the domain, up on the west (so that the upper layer is thinner there...), with a thermocline of the given
!! thickness stretched about the middle of the column.  With a thermocline of zero thickness the interfaces are all at
!! the same depth, and the layers in between vanish to the Angstrom.
subroutine test_lock_exchange(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  real, allocatable :: h(:,:,:) ! Layer thicknesses [Z ~> m]
  real :: ang ! One Angstrom [m]
  real :: eta(6) ! The interface heights [m]
  integer :: j, k

  call test_fixture_init(fx, "user_init2_lock", [character(len=60) :: 'FRONT_DISPLACEMENT = 100.0'])
  ang = fx%GV%Angstrom_Z * fx%US%Z_to_m
  call alloc3(fx%G, fx%GV, h, unset)
  call lock_exchange_initialize_thickness(h, fx%G, fx%GV, fx%US, fx%PF, .true.)
  call check(error, untouched(h, fx%G, fx%GV%ke), more="lock exchange: just_read leaves the thicknesses alone")
  call lock_exchange_initialize_thickness(h, fx%G, fx%GV, fx%US, fx%PF, .false.)
  do j=fx%G%jsc,fx%G%jec
    ! The tolerance is 5e-14 of the thickness (at most 3e-11 m), below an Angstrom, so that a missing Angstrom
    ! is detected.
    ! West: the interfaces are 50 m above the middle, at -450 m, with the three upper-middle interfaces at that depth
    call check_col(error, h, fx%G, fx%G%isc, j, [450.0 - 3.0*ang, ang, ang, ang, 550.0], fx%US%Z_to_m, 5.0e-14, &
                   "lock exchange west")
    call check_col(error, h, fx%G, fx%G%iec, j, [550.0 - 3.0*ang, ang, ang, ang, 450.0], fx%US%Z_to_m, 5.0e-14, &
                   "lock exchange east")
  enddo
  call test_fixture_end(fx)

  call test_fixture_init(fx, "user_init2_lock2", [character(len=60) :: 'FRONT_DISPLACEMENT = 100.0', &
                         'THERMOCLINE_THICKNESS = 200.0'])
  call lock_exchange_initialize_thickness(h, fx%G, fx%GV, fx%US, fx%PF, .false.)
  ! Interfaces 2 to 5 at -500 - 200 ((k - 1) / 5 - 1/2), displaced by +50 (west) or -50 m (east)
  do k=2,5 ; eta(k) = -500.0 - 200.0*(real(k-1)/5.0 - 0.5) ; enddo
  eta(1) = 0.0 ; eta(6) = -1000.0
  call check_col(error, h, fx%G, fx%G%isc, fx%G%jsc, [-(eta(2)+50.0), eta(2) - eta(3), eta(3) - eta(4), &
                 eta(4) - eta(5), eta(5) + 50.0 + 1000.0], fx%US%Z_to_m, 1.0e-12, "lock exchange west thermocline")
  call check_col(error, h, fx%G, fx%G%iec, fx%G%jsc, [-(eta(2)-50.0), eta(2) - eta(3), eta(3) - eta(4), &
                 eta(4) - eta(5), eta(5) - 50.0 + 1000.0], fx%US%Z_to_m, 1.0e-12, "lock exchange east thermocline")
  call test_fixture_end(fx)
end subroutine test_lock_exchange

!> The external gravity wave test has an SSH anomaly shaped as a cosine bell of height SSH_ANOMALY_HEIGHT and
!! half-width SSH_ANOMALY_WIDTH about the center of the domain, and the interior interfaces are stretched uniformly
!! so that all the layers have a thickness of (H + eta) / nz.
subroutine test_external_gwave(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  real, allocatable :: h(:,:,:) ! Layer thicknesses [Z ~> m]
  real :: xn, eta1 ! The normalized distance from the center [nondim] and the SSH anomaly [m]
  integer :: i, j

  call test_fixture_init(fx, "user_init2_gwave", [character(len=60) :: 'SSH_ANOMALY_HEIGHT = 2.0', &
                         'SSH_ANOMALY_WIDTH = 300.0'])
  call alloc3(fx%G, fx%GV, h, unset)
  call external_gwave_initialize_thickness(h, fx%G, fx%GV, fx%US, fx%PF, .true.)
  call check(error, untouched(h, fx%G, fx%GV%ke), more="external gwave: just_read leaves the thicknesses alone")
  call external_gwave_initialize_thickness(h, fx%G, fx%GV, fx%US, fx%PF, .false.)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    xn = min(1.0, abs((fx%G%geoLonT(i,j) - fx%G%west_lon - 0.5*fx%G%len_lon)/300.0))
    eta1 = 2.0*0.5*(1.0 + cos(pi*xn))
    call check_col(error, h, fx%G, i, j, spread((1000.0 + eta1)/5.0, 1, 5), fx%US%Z_to_m, 1.0e-12, "external gwave")
  enddo ; enddo
  ! At x = -150 and 150 km the distance from the center is 150 km, half of the width, and the cosine is zero,
  ! so the SSH is half of the height: 1 m.
  call check_real(error, sum(h(fx%G%isc,fx%G%jsc,:))*fx%US%Z_to_m, 1001.0, thr=1.0e-9, &
                  more="external gwave: the SSH is half of the height at a distance of half of the width [m]")
  call test_fixture_end(fx)
end subroutine test_external_gwave

end module MOM_user_init2_tests
