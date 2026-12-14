! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the layer thickness and temperature and salinity initialization of the DOME, DOME2d, dumbbell,
!! seamount, sloshing and dense water configurations in src/user.
!!
!! The grid of these tests is 400 x 300 km, with cell centers at x = -150, -50, 50 and 150 km and y = -100, 0 and
!! 100 km (set by the drivers), and 5 layers.  The resting columns in the DOME-like configurations have layer
!! thicknesses of 125, 250, 250, 250 and 125 m, and in the z* configurations 200 m each, over a depth of 1000 m.
!! Expected values are in MKS units, so that when the tests are run with dimensional rescaling they check the
!! unit conversions.
module MOM_user_init_tests

use MOM_grid, only : ocean_grid_type
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, fail
use MOM_unit_scaling, only : unit_scale_type
use MOM_verticalGrid, only : verticalGrid_type
use testdrive, only : error_type, new_unittest, unittest_type

use dense_water_initialization, only : dense_water_initialize_TS
use DOME_initialization, only : DOME_initialize_thickness
use DOME2d_initialization, only : DOME2d_initialize_thickness, DOME2d_initialize_temperature_salinity
use dumbbell_initialization, only : dumbbell_initialize_thickness, dumbbell_initialize_temperature_salinity
use seamount_initialization, only : seamount_initialize_thickness, seamount_initialize_temperature_salinity
use sloshing_initialization, only : sloshing_initialize_thickness, sloshing_initialize_temperature_salinity

implicit none ; private

public :: collect_tests

real, parameter :: pi = 4.0*atan(1.0) !< The ratio of the circumference of a circle to its diameter [nondim]
real, parameter :: unset = -7.0e20 !< A value that the routines should overwrite in every compute-domain point [A]

contains

!> Collect the tests
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("DOME resting thicknesses and shallow columns", test_dome_thickness), &
    new_unittest("DOME2d thicknesses in each vertical coordinate", test_dome2d_thickness), &
    new_unittest("DOME2d temperature and salinity in each vertical coordinate", test_dome2d_ts), &
    new_unittest("dumbbell thicknesses in layer mode, with and without rotation", test_dumbbell_layer), &
    new_unittest("dumbbell thicknesses in ALE modes", test_dumbbell_ale), &
    new_unittest("dumbbell temperature and salinity", test_dumbbell_ts), &
    new_unittest("seamount thicknesses in each vertical coordinate", test_seamount_thickness), &
    new_unittest("seamount salinity profiles conserve the salt content", test_seamount_ts), &
    new_unittest("seamount layer-mode temperature and salinity", test_seamount_ts_layer), &
    new_unittest("sloshing thicknesses and temperature and salinity", test_sloshing), &
    new_unittest("dense water salinity profile", test_dense_water_ts) ]
end subroutine collect_tests

!> Allocate a 3-d array on the data domain of the grid and fill it with a value
subroutine alloc3(G, GV, a, val)
  type(ocean_grid_type),    intent(in)  :: G  !< The grid
  type(verticalGrid_type),  intent(in)  :: GV !< The vertical grid
  real, allocatable,        intent(out) :: a(:,:,:) !< The array [A]
  real,                     intent(in)  :: val !< The value [A]

  allocate(a(G%isd:G%ied, G%jsd:G%jed, GV%ke), source=val)
end subroutine alloc3

!> Allocate thicknesses with a uniform value, and unset temperatures and salinities
subroutine alloc_hts(G, GV, h, T, S, hval)
  type(ocean_grid_type),    intent(in)  :: G  !< The grid
  type(verticalGrid_type),  intent(in)  :: GV !< The vertical grid
  real, allocatable,        intent(out) :: h(:,:,:) !< The layer thicknesses [Z ~> m]
  real, allocatable,        intent(out) :: T(:,:,:) !< The temperatures [C ~> degC]
  real, allocatable,        intent(out) :: S(:,:,:) !< The salinities [S ~> ppt]
  real,                     intent(in)  :: hval !< The layer thickness [Z ~> m]

  call alloc3(G, GV, h, hval) ; call alloc3(G, GV, T, unset) ; call alloc3(G, GV, S, unset)
end subroutine alloc_hts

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
    ! The tolerance is limited to a tenth of an Angstrom (1e-10 m) so that a layer that is missing the Angstroms
    ! that the production code reserves for thin layers is detected.
    call check_real(error, a(i,j,k)*scale, want(k), thr=min(tol*max(1.0, abs(want(k))), 1.0e-11), &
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

!> The DOME resting interface heights are at -H (k - 3/2) / (nz - 1) from the second interface down, so with 5 layers
!! and a 1000 m depth the layers are 125, 250, 250, 250 and 125 m thick.  In a 500 m deep column the bottom two layers
!! are squeezed to one Angstrom, and the remaining layers fit above them, with the interface at 375 m above the
!! bottom pushed down by the Angstroms below: the third layer is 125 m less two Angstrom.
subroutine test_dome_thickness(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  real, allocatable :: h(:,:,:) ! Layer thicknesses [Z ~> m]
  real, allocatable :: depth(:,:) ! The bottom depth [Z ~> m]
  real :: ang ! One Angstrom [m]
  integer :: i, j

  call test_fixture_init(fx, "user_init_dome", [character(len=60) :: 'MAXIMUM_DEPTH = 1000.0'])
  ang = fx%GV%Angstrom_Z * fx%US%Z_to_m
  call alloc3(fx%G, fx%GV, h, unset) ; call alloc2(fx%G, depth, 1000.0*fx%US%m_to_Z)
  depth(fx%G%isc+1,:) = 500.0*fx%US%m_to_Z ; depth(fx%G%isc+2,:) = 250.0*fx%US%m_to_Z

  call DOME_initialize_thickness(h, depth, fx%G, fx%GV, fx%PF, .true.)
  call check(error, untouched(h, fx%G, fx%GV%ke), more="DOME: just_read leaves the thicknesses alone")
  call DOME_initialize_thickness(h, depth, fx%G, fx%GV, fx%PF, .false.)
  do j=fx%G%jsc,fx%G%jec
    call check_col(error, h, fx%G, fx%G%isc, j, [125.0, 250.0, 250.0, 250.0, 125.0], fx%US%Z_to_m, 1.0e-12, &
                   "DOME 1000 m")
    call check_col(error, h, fx%G, fx%G%isc+1, j, [125.0, 250.0, 125.0 - 2.0*ang, ang, ang], fx%US%Z_to_m, 1.0e-12, &
                   "DOME 500 m")
    ! At 250 m only the upper 125 m of interface 2 and the next interface, at 375 m, remain: the top layer is 125 m,
    ! the second is what remains, 125 m less 3 Angstrom, and the others are one Angstrom.
    call check_col(error, h, fx%G, fx%G%isc+2, j, [125.0, 125.0 - 3.0*ang, ang, ang, ang], fx%US%Z_to_m, &
                   1.0e-12, "DOME 250 m")
  enddo
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real(error, sum(h(i,j,:))*fx%US%Z_to_m, depth(i,j)*fx%US%Z_to_m, thr=1.0e-12*1000.0, &
                    more="DOME: the layers add up to the depth [m]")
  enddo ; enddo
  call test_fixture_end(fx)
end subroutine test_dome_thickness

!> The DOME2d thicknesses are in z*: 200 m each, or shallow columns that are filled from the bottom with a minimum
!! thickness; in sigma: a fifth of the depth each; and in layer or density coordinates the same as z* with
!! Angstrom thicknesses, except in the embayment (x <= DOME2D_SHELF_WIDTH of the domain), where all but the bottom
!! layer are one Angstrom thick and the bottom layer holds the shelf depth, which is DOME2D_SHELF_DEPTH of the maximum
!! depth.
subroutine test_dome2d_thickness(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  real, allocatable :: h(:,:,:) ! Layer thicknesses [Z ~> m]
  real, allocatable :: depth(:,:) ! The bottom depth [Z ~> m]
  real :: ang ! One Angstrom [m]
  real :: mt ! The minimum thickness [m]
  integer :: i, j

  call test_fixture_init(fx, "user_init_dome2d_z", [character(len=60) :: 'REGRIDDING_COORDINATE_MODE = "ZSTAR"'])
  ang = fx%GV%Angstrom_Z * fx%US%Z_to_m ; mt = 1.0e-3
  call alloc3(fx%G, fx%GV, h, unset) ; call alloc2(fx%G, depth, 1000.0*fx%US%m_to_Z)
  depth(fx%G%isc+1,:) = 500.0*fx%US%m_to_Z
  call DOME2d_initialize_thickness(h, depth, fx%G, fx%GV, fx%US, fx%PF, .true.)
  call check(error, untouched(h, fx%G, fx%GV%ke), more="DOME2d: just_read leaves the thicknesses alone")
  call DOME2d_initialize_thickness(h, depth, fx%G, fx%GV, fx%US, fx%PF, .false.)
  do j=fx%G%jsc,fx%G%jec
    call check_col(error, h, fx%G, fx%G%isc, j, [200.0, 200.0, 200.0, 200.0, 200.0], fx%US%Z_to_m, 1.0e-12, "DOME2d z*")
    call check_col(error, h, fx%G, fx%G%isc+1, j, [200.0, 200.0, 100.0 - 2.0*mt, mt, mt], fx%US%Z_to_m, 1.0e-12, &
                   "DOME2d z* shallow")
  enddo
  call test_fixture_end(fx)

  call test_fixture_init(fx, "user_init_dome2d_s", [character(len=60) :: 'REGRIDDING_COORDINATE_MODE = "SIGMA"'])
  h(:,:,:) = unset
  call DOME2d_initialize_thickness(h, depth, fx%G, fx%GV, fx%US, fx%PF, .false.)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_col(error, h, fx%G, i, j, spread(0.2*depth(i,j)*fx%US%Z_to_m, 1, 5), fx%US%Z_to_m, 1.0e-12, &
                   "DOME2d sigma")
  enddo ; enddo
  call test_fixture_end(fx)

  ! With an embayment that covers the first column (x = 1/8 of the domain, with a width of 0.2) and a shelf that
  ! is 0.3 of the depth, layer and density coordinates are the same.
  call test_fixture_init(fx, "user_init_dome2d_r", [character(len=60) :: 'REGRIDDING_COORDINATE_MODE = "RHO"', &
                         'DOME2D_SHELF_WIDTH = 0.2', 'DOME2D_SHELF_DEPTH = 0.3'])
  h(:,:,:) = unset
  call DOME2d_initialize_thickness(h, depth, fx%G, fx%GV, fx%US, fx%PF, .false.)
  do j=fx%G%jsc,fx%G%jec
    call check_col(error, h, fx%G, fx%G%isc, j, [ang, ang, ang, ang, 300.0 - 4.0*ang], fx%US%Z_to_m, 1.0e-12, &
                   "DOME2d RHO embayment")
    call check_col(error, h, fx%G, fx%G%isc+2, j, [200.0, 200.0, 200.0, 200.0, 200.0], fx%US%Z_to_m, 1.0e-12, &
                   "DOME2d RHO open")
    call check_col(error, h, fx%G, fx%G%isc+1, j, [200.0, 200.0, 100.0 - 2.0*ang, ang, ang], fx%US%Z_to_m, 1.0e-12, &
                   "DOME2d RHO shallow")
  enddo
  call test_fixture_end(fx)

  call test_fixture_init(fx, "user_init_dome2d_l", [character(len=60) :: 'DOME2D_SHELF_WIDTH = 0.2'])
  h(:,:,:) = unset
  call DOME2d_initialize_thickness(h, depth, fx%G, fx%GV, fx%US, fx%PF, .false.)
  call check_col(error, h, fx%G, fx%G%isc, fx%G%jsc, [ang, ang, ang, ang, 200.0 - 4.0*ang], fx%US%Z_to_m, 1.0e-12, &
                 "DOME2d layer embayment, with the default shelf depth of 0.2")
  call test_fixture_end(fx)
end subroutine test_dome2d_thickness

!> In DOME2d, with the thicknesses of a resting z* column of 200 m layers, the salinity of a layer is the mean of
!! S_surf + S_range x over it, with x the fractional depth: 34 + 0.4 k - 0.2 for S_range = 2, so
!! 34.2, 34.6, 35.0, 35.4 and 35.8, and the temperature is zero in the interior.  In the embayment (the first column
!! with a width of 0.2) the top DOME2D_SHELF_DEPTH * nz = 1 layer is replaced by S_ref + S_range = 37 and T_bay in z*,
!! all layers in sigma, and the bottom layer in density coordinates; in layer mode the salinity increases from S_ref
!! in even steps of S_range / (nz - 1).
subroutine test_dome2d_ts(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  real, allocatable :: h(:,:,:) ! Layer thicknesses [Z ~> m]
  real, allocatable :: T(:,:,:), S(:,:,:) ! Temperature [C ~> degC] and salinity [S ~> ppt]
  real :: s_open(5) ! The salinity of the open-ocean columns [ppt]
  character(len=60) :: base(4) ! Parameters that all of the cases share
  integer :: k

  base = [character(len=60) :: 'T_REF = 5.0', 'DOME2D_T_BAY = 1.5', 'DOME2D_SHELF_WIDTH = 0.2', &
          'DOME2D_SHELF_DEPTH = 0.2']
  s_open = [34.2, 34.6, 35.0, 35.4, 35.8]

  call test_fixture_init(fx, "user_init_dome2d_ts_z", [base, 'REGRIDDING_COORDINATE_MODE = "ZSTAR"'])
  call alloc_hts(fx%G, fx%GV, h, T, S, 200.0*fx%US%m_to_Z)
  call DOME2d_initialize_temperature_salinity(T, S, h, fx%G, fx%GV, fx%US, fx%PF, .true.)
  call check(error, untouched(S, fx%G, fx%GV%ke) .and. untouched(T, fx%G, fx%GV%ke), &
             more="DOME2d: just_read leaves T and S alone")
  call DOME2d_initialize_temperature_salinity(T, S, h, fx%G, fx%GV, fx%US, fx%PF, .false.)
  call check_col(error, S, fx%G, fx%G%isc+1, fx%G%jsc, s_open, fx%US%S_to_ppt, 1.0e-12, "DOME2d z* salinity")
  call check_col(error, T, fx%G, fx%G%isc+1, fx%G%jsc, [0.0, 0.0, 0.0, 0.0, 0.0], fx%US%C_to_degC, 1.0e-12, &
                 "DOME2d z* temperature")
  call check_col(error, S, fx%G, fx%G%isc, fx%G%jsc, [37.0, 34.6, 35.0, 35.4, 35.8], fx%US%S_to_ppt, 1.0e-12, &
                 "DOME2d z* embayment salinity")
  call check_col(error, T, fx%G, fx%G%isc, fx%G%jsc, [1.5, 0.0, 0.0, 0.0, 0.0], fx%US%C_to_degC, 1.0e-12, &
                 "DOME2d z* embayment temperature")
  call test_fixture_end(fx)

  call test_fixture_init(fx, "user_init_dome2d_ts_s", [base, 'REGRIDDING_COORDINATE_MODE = "SIGMA"'])
  call DOME2d_initialize_temperature_salinity(T, S, h, fx%G, fx%GV, fx%US, fx%PF, .false.)
  call check_col(error, S, fx%G, fx%G%isc+2, fx%G%jsc+1, s_open, fx%US%S_to_ppt, 1.0e-12, "DOME2d sigma salinity")
  call check_col(error, S, fx%G, fx%G%isc, fx%G%jsc, spread(37.0, 1, 5), fx%US%S_to_ppt, 1.0e-12, &
                 "DOME2d sigma embayment salinity")
  call check_col(error, T, fx%G, fx%G%isc, fx%G%jsc, spread(1.5, 1, 5), fx%US%C_to_degC, 1.0e-12, &
                 "DOME2d sigma embayment temperature")
  call test_fixture_end(fx)

  call test_fixture_init(fx, "user_init_dome2d_ts_r", [base, 'REGRIDDING_COORDINATE_MODE = "RHO"'])
  call DOME2d_initialize_temperature_salinity(T, S, h, fx%G, fx%GV, fx%US, fx%PF, .false.)
  call check_col(error, S, fx%G, fx%G%isc+2, fx%G%jsc+1, s_open, fx%US%S_to_ppt, 1.0e-12, "DOME2d RHO salinity")
  call check_col(error, S, fx%G, fx%G%isc, fx%G%jsc, [34.2, 34.6, 35.0, 35.4, 36.0], fx%US%S_to_ppt, 1.0e-12, &
                 "DOME2d RHO embayment salinity, with the bottom layer at S_surf + S_range")
  call check_col(error, T, fx%G, fx%G%isc, fx%G%jsc, [0.0, 0.0, 0.0, 0.0, 1.5], fx%US%C_to_degC, 1.0e-12, &
                 "DOME2d RHO embayment temperature")
  call test_fixture_end(fx)

  call test_fixture_init(fx, "user_init_dome2d_ts_l", base)
  call DOME2d_initialize_temperature_salinity(T, S, h, fx%G, fx%GV, fx%US, fx%PF, .false.)
  call check_col(error, S, fx%G, fx%G%isc+2, fx%G%jsc+1, [35.0, 35.5, 36.0, 36.5, 37.0], fx%US%S_to_ppt, 1.0e-12, &
                 "DOME2d layer salinity")
  call check_col(error, T, fx%G, fx%G%isc, fx%G%jsc, [0.0, 0.0, 0.0, 0.0, 1.5], fx%US%C_to_degC, 1.0e-12, &
                 "DOME2d layer temperature in the embayment")
  call check_col(error, T, fx%G, fx%G%isc+1, fx%G%jsc, [0.0, 0.0, 0.0, 0.0, 0.0], fx%US%C_to_degC, 1.0e-12, &
                 "DOME2d layer temperature in the open ocean")
  do k=1,fx%GV%ke-1
    call check(error, S(fx%G%isc,fx%G%jsc,k+1) > S(fx%G%isc,fx%G%jsc,k), &
      more="DOME2d layer salinity increases downward")
  enddo
  call test_fixture_end(fx)
end subroutine test_dome2d_ts

!> The dumbbell in layer mode has a single thick layer in the western reservoir (x < 0) at the top, with the other
!! layers a minimum thickness, and in the eastern reservoir the opposite: thin layers at the top over a thick bottom
!! layer.  With DUMBBELL_ROTATION the north-south coordinate plays the role of x.
subroutine test_dumbbell_layer(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  real, allocatable :: h(:,:,:) ! Layer thicknesses [Z ~> m]
  real, allocatable :: depth(:,:) ! The bottom depth [Z ~> m]
  real :: mt ! The minimum thickness [m]
  integer :: i, j

  mt = 1.0e-3
  call test_fixture_init(fx, "user_init_dumbbell_l", [character(len=60) :: 'MIN_THICKNESS = 0.001'])
  call alloc3(fx%G, fx%GV, h, unset) ; call alloc2(fx%G, depth, 800.0*fx%US%m_to_Z)
  call dumbbell_initialize_thickness(h, depth, fx%G, fx%GV, fx%US, fx%PF, .false.)
  do j=fx%G%jsc,fx%G%jec
    do i=fx%G%isc,fx%G%isc+1 ! x < 0
      call check_col(error, h, fx%G, i, j, [800.0 - 4.0*mt, mt, mt, mt, mt], fx%US%Z_to_m, 1.0e-12, &
                     "dumbbell west reservoir")
    enddo
    do i=fx%G%isc+2,fx%G%iec ! x > 0
      call check_col(error, h, fx%G, i, j, [mt, mt, mt, mt, 800.0 - 4.0*mt], fx%US%Z_to_m, 1.0e-12, &
                     "dumbbell east reservoir")
    enddo
  enddo
  call test_fixture_end(fx)

  ! Rotated, with the south (y < 0) like the west.  The middle row is at y = 0, which is not tested.
  call test_fixture_init(fx, "user_init_dumbbell_lr", [character(len=60) :: 'DUMBBELL_ROTATION = True'])
  h(:,:,:) = unset
  call dumbbell_initialize_thickness(h, depth, fx%G, fx%GV, fx%US, fx%PF, .false.)
  do i=fx%G%isc,fx%G%iec
    call check_col(error, h, fx%G, i, fx%G%jsc, [800.0 - 4.0*mt, mt, mt, mt, mt], fx%US%Z_to_m, 1.0e-12, &
                   "dumbbell rotated south reservoir")
    call check_col(error, h, fx%G, i, fx%G%jec, [mt, mt, mt, mt, 800.0 - 4.0*mt], fx%US%Z_to_m, 1.0e-12, &
                   "dumbbell rotated north reservoir")
  enddo
  call test_fixture_end(fx)
end subroutine test_dumbbell_layer

!> With regridding the dumbbell thicknesses are z* (200 m each, or a minimum thickness near the bottom of shallow
!! columns), sigma (a fifth of the depth each) or, for density coordinates, those of the DOME configuration,
!! with interfaces at -H (k - 3/2) / (nz - 1) from the S_light, S_dense, S_surf and S_range settings.
subroutine test_dumbbell_ale(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  real, allocatable :: h(:,:,:) ! Layer thicknesses [Z ~> m]
  real, allocatable :: depth(:,:) ! The bottom depth [Z ~> m]
  real :: ang, mt ! One Angstrom and the minimum thickness [m]
  integer :: i, j

  mt = 1.0e-3
  call test_fixture_init(fx, "user_init_dumbbell_z", [character(len=60) :: 'USE_REGRIDDING = True', &
                         'REGRIDDING_COORDINATE_MODE = "ZSTAR"'])
  ang = fx%GV%Angstrom_Z * fx%US%Z_to_m
  call alloc3(fx%G, fx%GV, h, unset) ; call alloc2(fx%G, depth, 1000.0*fx%US%m_to_Z)
  depth(fx%G%isc+1,:) = 500.0*fx%US%m_to_Z
  call dumbbell_initialize_thickness(h, depth, fx%G, fx%GV, fx%US, fx%PF, .false.)
  do j=fx%G%jsc,fx%G%jec
    call check_col(error, h, fx%G, fx%G%isc, j, [200.0, 200.0, 200.0, 200.0, 200.0], fx%US%Z_to_m, 1.0e-12, &
                   "dumbbell z*")
    call check_col(error, h, fx%G, fx%G%isc+1, j, [200.0, 200.0, 100.0 - 2.0*mt, mt, mt], fx%US%Z_to_m, 1.0e-12, &
                   "dumbbell z* shallow")
  enddo
  call test_fixture_end(fx)

  call test_fixture_init(fx, "user_init_dumbbell_s", [character(len=60) :: 'USE_REGRIDDING = True', &
                         'REGRIDDING_COORDINATE_MODE = "SIGMA"'])
  h(:,:,:) = unset
  call dumbbell_initialize_thickness(h, depth, fx%G, fx%GV, fx%US, fx%PF, .false.)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_col(error, h, fx%G, i, j, spread(0.2*depth(i,j)*fx%US%Z_to_m, 1, 5), fx%US%Z_to_m, 1.0e-12, &
                   "dumbbell sigma")
  enddo ; enddo
  call test_fixture_end(fx)

  call test_fixture_init(fx, "user_init_dumbbell_r", [character(len=60) :: 'USE_REGRIDDING = True', &
                         'REGRIDDING_COORDINATE_MODE = "RHO"', 'INITIAL_SSS = 34.0', 'INITIAL_S_RANGE = 2.0', &
                         'TS_RANGE_S_LIGHT = 34.0', 'TS_RANGE_S_DENSE = 36.0'])
  h(:,:,:) = unset
  depth(fx%G%isc+1,:) = 300.0*fx%US%m_to_Z
  call dumbbell_initialize_thickness(h, depth, fx%G, fx%GV, fx%US, fx%PF, .true.)
  call check(error, untouched(h, fx%G, fx%GV%ke), more="dumbbell RHO: just_read leaves the thicknesses alone")
  call dumbbell_initialize_thickness(h, depth, fx%G, fx%GV, fx%US, fx%PF, .false.)
  do j=fx%G%jsc,fx%G%jec
    call check_col(error, h, fx%G, fx%G%isc, j, [125.0, 250.0, 250.0, 250.0, 125.0], fx%US%Z_to_m, 1.0e-12, &
                   "dumbbell RHO")
    call check_col(error, h, fx%G, fx%G%isc+1, j, [125.0, 175.0 - 3.0*ang, ang, ang, ang], fx%US%Z_to_m, 1.0e-12, &
                   "dumbbell RHO shallow")
  enddo
  call test_fixture_end(fx)
end subroutine test_dumbbell_ale

!> The dumbbell salinity is S_surf + S_range / 2 on the east (x >= 0) and S_surf - S_range / 2 on the west, and the
!! temperature is uniform, with north and south taking the roles of east and west if the domain is rotated.
subroutine test_dumbbell_ts(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  real, allocatable :: h(:,:,:) ! Layer thicknesses [Z ~> m]
  real, allocatable :: T(:,:,:), S(:,:,:) ! Temperature [C ~> degC] and salinity [S ~> ppt]
  integer :: i

  call test_fixture_init(fx, "user_init_dumbbell_ts", [character(len=60) :: 'USE_REGRIDDING = True', &
                         'DUMBBELL_SREF = 33.0', 'DUMBBELL_S_RANGE = 3.0', 'DUMBBELL_T_SURF = 12.0'])
  call alloc_hts(fx%G, fx%GV, h, T, S, 100.0*fx%US%m_to_Z)
  call dumbbell_initialize_temperature_salinity(T, S, h, fx%G, fx%GV, fx%US, fx%PF, .false.)
  do i=fx%G%isc,fx%G%iec
    call check_col(error, T, fx%G, i, fx%G%jsc, spread(12.0, 1, 5), fx%US%C_to_degC, 1.0e-12, "dumbbell temperature")
  enddo
  call check_col(error, S, fx%G, fx%G%isc, fx%G%jsc+1, spread(31.5, 1, 5), fx%US%S_to_ppt, 1.0e-12, &
                 "dumbbell west salinity")
  call check_col(error, S, fx%G, fx%G%isc+1, fx%G%jsc, spread(31.5, 1, 5), fx%US%S_to_ppt, 1.0e-12, &
                 "dumbbell west salinity")
  call check_col(error, S, fx%G, fx%G%isc+2, fx%G%jsc, spread(34.5, 1, 5), fx%US%S_to_ppt, 1.0e-12, &
                 "dumbbell east salinity")
  call check_col(error, S, fx%G, fx%G%iec, fx%G%jsc+2, spread(34.5, 1, 5), fx%US%S_to_ppt, 1.0e-12, &
                 "dumbbell east salinity")
  call test_fixture_end(fx)

  call test_fixture_init(fx, "user_init_dumbbell_ts_r", [character(len=60) :: 'USE_REGRIDDING = True', &
                         'DUMBBELL_ROTATION = True'])
  call dumbbell_initialize_temperature_salinity(T, S, h, fx%G, fx%GV, fx%US, fx%PF, .false.)
  call check_col(error, S, fx%G, fx%G%isc, fx%G%jsc, spread(33.0, 1, 5), fx%US%S_to_ppt, 1.0e-12, &
                 "dumbbell rotated south salinity, 34 - 2/2")
  call check_col(error, S, fx%G, fx%G%isc, fx%G%jec, spread(35.0, 1, 5), fx%US%S_to_ppt, 1.0e-12, &
                 "dumbbell rotated north salinity, 34 + 2/2")
  call test_fixture_end(fx)
end subroutine test_dumbbell_ts

!> The seamount thicknesses are, in density coordinates and layer mode, interfaces at the depths implied by the
!! salinity range, here those of the DOME configuration (125, 250, 250, 250 and 125 m), in z* 200 m each and in
!! sigma a fifth of the depth.  Shallow columns are filled from the bottom.
subroutine test_seamount_thickness(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  real, allocatable :: h(:,:,:) ! Layer thicknesses [Z ~> m]
  real, allocatable :: depth(:,:) ! The bottom depth [Z ~> m]
  real :: ang, mt ! One Angstrom and the minimum thickness [m]
  integer :: i, j
  character(len=60) :: ts(4) ! The salinity settings that place the interfaces
  character(len=20) :: modes(3) ! The coordinate modes
  integer :: n

  ts = [character(len=60) :: 'INITIAL_SSS = 34.0', 'INITIAL_S_RANGE = 2.0', 'TS_RANGE_S_LIGHT = 34.0', &
        'TS_RANGE_S_DENSE = 36.0']
  mt = 1.0e-3
  modes = [character(len=20) :: "LAYER", "RHO", "ZSTAR"]
  do n=1,2
    call test_fixture_init(fx, "user_init_seamount_"//trim(modes(n)), [ts, 'REGRIDDING_COORDINATE_MODE = "'// &
                           trim(modes(n))//'"'])
    ang = fx%GV%Angstrom_Z * fx%US%Z_to_m
    call alloc3(fx%G, fx%GV, h, unset) ; call alloc2(fx%G, depth, 1000.0*fx%US%m_to_Z)
    depth(fx%G%isc+1,:) = 300.0*fx%US%m_to_Z
    call seamount_initialize_thickness(h, depth, fx%G, fx%GV, fx%US, fx%PF, .true.)
    call check(error, untouched(h, fx%G, fx%GV%ke), more="seamount: just_read leaves the thicknesses alone")
    call seamount_initialize_thickness(h, depth, fx%G, fx%GV, fx%US, fx%PF, .false.)
    do j=fx%G%jsc,fx%G%jec
      call check_col(error, h, fx%G, fx%G%isc, j, [125.0, 250.0, 250.0, 250.0, 125.0], fx%US%Z_to_m, 1.0e-12, &
                     "seamount "//trim(modes(n)))
      call check_col(error, h, fx%G, fx%G%isc+1, j, [125.0, 175.0 - 3.0*ang, ang, ang, ang], fx%US%Z_to_m, 1.0e-12, &
                     "seamount shallow "//trim(modes(n)))
    enddo
    call test_fixture_end(fx)
  enddo

  call test_fixture_init(fx, "user_init_seamount_z", [character(len=60) :: 'REGRIDDING_COORDINATE_MODE = "ZSTAR"'])
  h(:,:,:) = unset
  call seamount_initialize_thickness(h, depth, fx%G, fx%GV, fx%US, fx%PF, .false.)
  do j=fx%G%jsc,fx%G%jec
    call check_col(error, h, fx%G, fx%G%isc, j, [200.0, 200.0, 200.0, 200.0, 200.0], fx%US%Z_to_m, 1.0e-12, &
                   "seamount z*")
    call check_col(error, h, fx%G, fx%G%isc+1, j, [200.0, 100.0 - 3.0*mt, mt, mt, mt], fx%US%Z_to_m, 1.0e-12, &
                   "seamount z* shallow")
  enddo
  call test_fixture_end(fx)

  call test_fixture_init(fx, "user_init_seamount_s", [character(len=60) :: 'REGRIDDING_COORDINATE_MODE = "SIGMA"'])
  h(:,:,:) = unset
  call seamount_initialize_thickness(h, depth, fx%G, fx%GV, fx%US, fx%PF, .false.)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_col(error, h, fx%G, i, j, spread(0.2*depth(i,j)*fx%US%Z_to_m, 1, 5), fx%US%Z_to_m, 1.0e-12, &
                   "seamount sigma")
  enddo ; enddo
  call test_fixture_end(fx)
end subroutine test_seamount_thickness

!> The seamount salinity (and temperature) in a vertically uniform resting column is the layer mean of the profile.
!! The salt content is therefore the integral of the profile over the column: S_surf + S_range / 2 on average for a
!! linear profile, S_surf + 2/3 S_range for the parabolic profile 2 x^2, and S_surf + S_range (exp(1/r) - 1) for the
!! exponential profile exp(x/r) / ... with r = 0.8.
subroutine test_seamount_ts(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  real, allocatable :: h(:,:,:) ! Layer thicknesses [Z ~> m]
  real, allocatable :: T(:,:,:), S(:,:,:) ! Temperature [C ~> degC] and salinity [S ~> ppt]
  character(len=12) :: profile(3) ! The initial density profiles
  real :: want_mean(3) ! The expected column means of the profiles, in units of the salinity range [nondim]
  real :: xi0, xi1 ! Fractional depths of the top and bottom of a layer [nondim]
  real :: mean_S, mean_T ! Column means of salinity [ppt] and temperature [degC]
  integer :: n, k, i

  profile = [character(len=12) :: "linear", "parabolic", "exponential"]
  want_mean = [0.5, 2.0/3.0, exp(1.0/0.8) - 1.0]
  do n=1,3
    call test_fixture_init(fx, "user_init_seamount_ts_"//trim(profile(n)), [character(len=60) :: &
                           'REGRIDDING_COORDINATE_MODE = "ZSTAR"', &
                           'INITIAL_DENSITY_PROFILE = "'//trim(profile(n))//'"', 'INITIAL_SSS = 33.0', &
                           'INITIAL_S_RANGE = 4.0', 'INITIAL_SST = 20.0', 'INITIAL_T_RANGE = -10.0'])
    call alloc_hts(fx%G, fx%GV, h, T, S, 200.0*fx%US%m_to_Z)
    call seamount_initialize_temperature_salinity(T, S, h, fx%G, fx%GV, fx%US, fx%PF, .true.)
    call check(error, untouched(S, fx%G, fx%GV%ke), more="seamount: just_read leaves the salinity alone")
    call seamount_initialize_temperature_salinity(T, S, h, fx%G, fx%GV, fx%US, fx%PF, .false.)
    mean_S = 0.0 ; mean_T = 0.0
    do k=1,fx%GV%ke
      mean_S = mean_S + 0.2*S(fx%G%isc,fx%G%jsc,k)*fx%US%S_to_ppt
      mean_T = mean_T + 0.2*T(fx%G%isc,fx%G%jsc,k)*fx%US%C_to_degC
    enddo
    call check_real(error, mean_S, 33.0 + 4.0*want_mean(n), thr=1.0e-10, &
                    more="seamount "//trim(profile(n))//": column mean salinity [ppt]")
    call check_real(error, mean_T, 20.0 - 10.0*want_mean(n), thr=1.0e-10, &
                    more="seamount "//trim(profile(n))//": column mean temperature [degC]")
    ! The top and bottom layers by hand, using the layer means.
    xi0 = 0.0 ; xi1 = 0.2
    select case (n)
      case (1)
        call check_real(error, S(fx%G%isc,fx%G%jsc,1)*fx%US%S_to_ppt, 33.0 + 4.0*0.5*(xi0 + xi1), thr=1.0e-12, &
                        more="seamount linear: the top layer salinity is S_surf + S_range / 2 * 0.2 [ppt]")
      case (2)
        call check_real(error, S(fx%G%isc,fx%G%jsc,1)*fx%US%S_to_ppt, 33.0 + 4.0*2.0/3.0*0.008/0.2, thr=1.0e-12, &
                        more="seamount parabolic: the top layer salinity [ppt]")
      case (3)
        call check_real(error, S(fx%G%isc,fx%G%jsc,1)*fx%US%S_to_ppt, 33.0 + 4.0*(exp(0.2/0.8) - 1.0)/0.2, &
                        thr=1.0e-12, more="seamount exponential: the top layer salinity [ppt]")
    end select
    do i=fx%G%isc,fx%G%iec
      do k=1,fx%GV%ke-1
        call check(error, S(i,fx%G%jsc,k+1) > S(i,fx%G%jsc,k), more="seamount: salinity increases downward")
      enddo
    enddo
    call test_fixture_end(fx)
  enddo
end subroutine test_seamount_ts

!> In layer mode the seamount temperature and salinity go from the light to the dense value, with a fraction of the
!! way across the layers (counting from the first layer with a varying density) of a1 k' + (1 - a1) k'^2, where
!! k' = (k - 1) / (nz - 1) and a1 = 2 r / (1 + r) is set by the resolution ratio r.  For r = 1 the values are
!! linear in layer number and for r = 2, k' = 0.25 (the second layer) has a fraction of 4/3 * 0.25 - 1/3 * 0.0625.
subroutine test_seamount_ts_layer(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  real, allocatable :: h(:,:,:) ! Layer thicknesses [Z ~> m]
  real, allocatable :: T(:,:,:), S(:,:,:) ! Temperature [C ~> degC] and salinity [S ~> ppt]
  real :: frac(5) ! The fraction of the way from light to dense [nondim]
  integer :: k

  call test_fixture_init(fx, "user_init_seamount_tsl", [character(len=60) :: 'TS_RANGE_S_LIGHT = 34.0', &
                         'TS_RANGE_S_DENSE = 36.0', 'TS_RANGE_T_LIGHT = 20.0', 'TS_RANGE_T_DENSE = 4.0'])
  call alloc_hts(fx%G, fx%GV, h, T, S, 200.0*fx%US%m_to_Z)
  call seamount_initialize_temperature_salinity(T, S, h, fx%G, fx%GV, fx%US, fx%PF, .true.)
  call check(error, untouched(S, fx%G, fx%GV%ke), more="seamount layer: just_read leaves the salinity alone")
  call seamount_initialize_temperature_salinity(T, S, h, fx%G, fx%GV, fx%US, fx%PF, .false.)
  do k=1,5 ; frac(k) = real(k-1)/4.0 ; enddo
  call check_col(error, S, fx%G, fx%G%isc, fx%G%jsc, 34.0 + 2.0*frac, fx%US%S_to_ppt, 1.0e-12, &
                 "seamount layer salinity, linear in layer number")
  call check_col(error, T, fx%G, fx%G%isc+1, fx%G%jsc+1, 20.0 - 16.0*frac, fx%US%C_to_degC, 1.0e-12, &
                 "seamount layer temperature, linear in layer number")
  call test_fixture_end(fx)

  call test_fixture_init(fx, "user_init_seamount_tsl2", [character(len=60) :: 'TS_RANGE_S_LIGHT = 34.0', &
                         'TS_RANGE_S_DENSE = 36.0', 'TS_RANGE_RESOLN_RATIO = 2.0'])
  call seamount_initialize_temperature_salinity(T, S, h, fx%G, fx%GV, fx%US, fx%PF, .false.)
  do k=1,5 ; frac(k) = 4.0/3.0*(real(k-1)/4.0) - 1.0/3.0*(real(k-1)/4.0)**2 ; enddo
  call check_col(error, S, fx%G, fx%G%isc, fx%G%jsc, 34.0 + 2.0*frac, fx%US%S_to_ppt, 1.0e-12, &
                 "seamount layer salinity, with a resolution ratio of 2")
  call check_real(error, S(fx%G%isc,fx%G%jsc,2)*fx%US%S_to_ppt, 34.0 + 2.0*(1.0/3.0 - 1.0/48.0), thr=1.0e-12, &
                  more="seamount layer: the second layer fraction by hand, 4/3 (1/4) - 1/3 (1/16) [ppt]")
  call test_fixture_end(fx)
end subroutine test_seamount_ts_layer

!> The sloshing interfaces are uniformly spaced, displaced by a0 cos(pi x / L_x) (1 - 4 (z/H + 1/2)^2) with the
!! displacement zero at the surface and bottom, and the displacement is largest at the middle interfaces.
!! The salinity is the layer mean linear profile, and the temperature is T_REF plus uniform steps, over-written by
!! T_pert in the layers nz/2 - 1 to nz/2 + 2.
subroutine test_sloshing(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  real, allocatable :: h(:,:,:) ! Layer thicknesses [Z ~> m]
  real, allocatable :: depth(:,:) ! The bottom depth [Z ~> m]
  real, allocatable :: T(:,:,:), S(:,:,:) ! Temperature [C ~> degC] and salinity [S ~> ppt]
  real :: eta(6) ! Interface heights [m]
  real :: want(5) ! The expected thicknesses [m]
  real :: x, w ! The zonal fraction of the domain from the origin and the vertical weight [nondim]
  integer :: i, j, k

  call test_fixture_init(fx, "user_init_slosh", [character(len=60) :: 'SLOSHING_IC_AMPLITUDE = 50.0', &
                         'T_REF = 4.0', 'T_RANGE = 3.0', 'SLOSHING_T_PERT = 9.0', 'INITIAL_SSS = 33.0', &
                         'S_RANGE = 4.0'])
  call alloc3(fx%G, fx%GV, h, unset) ; call alloc2(fx%G, depth, 1000.0*fx%US%m_to_Z)
  call sloshing_initialize_thickness(h, depth, fx%G, fx%GV, fx%US, fx%PF, .true.)
  call check(error, untouched(h, fx%G, fx%GV%ke), more="sloshing: just_read leaves the thicknesses alone")
  call sloshing_initialize_thickness(h, depth, fx%G, fx%GV, fx%US, fx%PF, .false.)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    x = fx%G%geoLonT(i,j) / fx%G%len_lon
    do k=1,6
      w = 1.0 - 4.0*(-real(k-1)/5.0 + 0.5)**2
      eta(k) = -1000.0*real(k-1)/5.0 + 50.0*cos(pi*x)*w
    enddo
    eta(1) = 0.0 ; eta(6) = -1000.0
    do k=1,5 ; want(k) = eta(k) - eta(k+1) ; enddo
    call check_col(error, h, fx%G, i, j, want, fx%US%Z_to_m, 1.0e-11, "sloshing")
    call check_real(error, sum(h(i,j,:))*fx%US%Z_to_m, 1000.0, thr=1.0e-9, &
      more="sloshing: layers add up to the depth [m]")
  enddo ; enddo
  ! The displacement goes as cos(pi x / L), which is even about x = 0, so the columns at x = -150 and 150 km are the
  ! same, and the upper layer is its resting thickness less the downward displacement of the interface below it.
  call check_real(error, h(fx%G%isc,fx%G%jsc,1)*fx%US%Z_to_m, h(fx%G%iec,fx%G%jsc,1)*fx%US%Z_to_m, thr=1.0e-9, &
                  more="sloshing: the thicknesses are even about x = 0 [m]")
  call check_real(error, h(fx%G%isc,fx%G%jsc,1)*fx%US%Z_to_m, 200.0 - 50.0*cos(pi*0.375)*0.64, thr=1.0e-9, &
                  more="sloshing: the top layer is its resting thickness less the displacement of interface 2, "// &
                  "with weight 1 - 4 * 0.09 = 0.64 [m]")

  call alloc3(fx%G, fx%GV, T, unset) ; call alloc3(fx%G, fx%GV, S, unset)
  call alloc_hts(fx%G, fx%GV, h, T, S, 200.0*fx%US%m_to_Z)
  call sloshing_initialize_temperature_salinity(T, S, h, fx%G, fx%GV, fx%US, fx%PF, .true.)
  call check(error, untouched(S, fx%G, fx%GV%ke), more="sloshing: just_read leaves the salinity alone")
  call sloshing_initialize_temperature_salinity(T, S, h, fx%G, fx%GV, fx%US, fx%PF, .false.)
  call check_col(error, S, fx%G, fx%G%isc, fx%G%jsc, [33.4, 34.2, 35.0, 35.8, 36.6], fx%US%S_to_ppt, 1.0e-12, &
                 "sloshing salinity (33 + 4 x(mid) with x = 0.1, 0.3, ...)")
  ! The perturbed layers are 1 to 4, and the fifth is T_REF + 4 * 3 / 4 = 7.
  call check_col(error, T, fx%G, fx%G%iec, fx%G%jec, [9.0, 9.0, 9.0, 9.0, 7.0], fx%US%C_to_degC, 1.0e-12, &
                 "sloshing temperature")
  call test_fixture_end(fx)
end subroutine test_sloshing

!> The dense water salinity is S_ref in the unstratified mixed layer, which is DENSE_WATER_MLD of the water column,
!! and increases linearly with depth below it to S_ref + S_range at the bottom.  With 200 m layers the mid-layer
!! depths are 0.1, 0.3, 0.5, 0.7 and 0.9 of the column and the mixed layer is the top 0.25, so the salinities are
!! S_ref, then S_ref + S_range (z - 0.25) / 0.75.
subroutine test_dense_water_ts(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  real, allocatable :: h(:,:,:) ! Layer thicknesses [Z ~> m]
  real, allocatable :: T(:,:,:), S(:,:,:) ! Temperature [C ~> degC] and salinity [S ~> ppt]

  call test_fixture_init(fx, "user_init_dense_ts", [character(len=60) :: 'T_REF = 3.0', 'S_REF = 35.0', &
                         'S_RANGE = 2.0'])
  call alloc_hts(fx%G, fx%GV, h, T, S, 200.0*fx%US%m_to_Z)
  call dense_water_initialize_TS(fx%G, fx%GV, fx%US, fx%PF, T, S, h, .true.)
  call check(error, untouched(S, fx%G, fx%GV%ke) .and. untouched(T, fx%G, fx%GV%ke), &
             more="dense water: just_read leaves T and S alone")
  call dense_water_initialize_TS(fx%G, fx%GV, fx%US, fx%PF, T, S, h, .false.)
  call check_col(error, S, fx%G, fx%G%isc, fx%G%jsc, [35.0, 35.0 + 2.0*0.05/0.75, 35.0 + 2.0*0.25/0.75, &
                 35.0 + 2.0*0.45/0.75, 35.0 + 2.0*0.65/0.75], fx%US%S_to_ppt, 1.0e-12, "dense water salinity")
  call check_col(error, T, fx%G, fx%G%iec, fx%G%jec, spread(3.0, 1, 5), fx%US%C_to_degC, 1.0e-12, &
                 "dense water temperature is uniform")
  call test_fixture_end(fx)

  ! A deeper mixed layer, half of the column, leaves the first two layers (mid-depths 0.1 and 0.3) and the third
  ! (0.5, at the base of the mixed layer, so S_ref) at the reference salinity.
  call test_fixture_init(fx, "user_init_dense_ts2", [character(len=60) :: 'T_REF = 3.0', 'DENSE_WATER_MLD = 0.5'])
  call dense_water_initialize_TS(fx%G, fx%GV, fx%US, fx%PF, T, S, h, .false.)
  call check_col(error, S, fx%G, fx%G%isc, fx%G%jsc, [35.0, 35.0, 35.0, 35.0 + 2.0*0.2/0.5, 35.0 + 2.0*0.4/0.5], &
                 fx%US%S_to_ppt, 1.0e-12, "dense water salinity with a deeper mixed layer")
  call test_fixture_end(fx)
end subroutine test_dense_water_ts

end module MOM_user_init_tests
