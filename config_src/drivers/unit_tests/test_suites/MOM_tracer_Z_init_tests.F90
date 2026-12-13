! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the initialization of tracers from depth-space files, in MOM_tracer_Z_init: reading the vertical
!! coordinate of a file, mapping a depth-space profile onto the model layers, and finding the temperatures and
!! salinities that give layers their target densities.
!!
!! The tests use the shared grid of the test fixture (flat 4 x 3 x 5 Cartesian, 1000 m deep) with layers that are
!! each 200 m thick, and small netCDF files that the tests write on the model's horizontal grid.  The expected
!! values come from hand calculations: profiles that are linear in depth are mapped exactly by the interpolation
!! between cell centers, whole input cells that fill a layer are averaged with the weights of their thicknesses, and
!! the partial cells at the top of the data and the slopes within cells are worked through from the definitions of
!! the weights and of the limited slope.  All comparisons are in MKS units, so that a run with dimensional
!! rescaling tests the consistency of the units.
module MOM_tracer_Z_init_tests

use MOM_EOS, only : EOS_type, EOS_init, calculate_density
use MOM_init_test_files, only : write_lonlatz_file
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, check_real_array
use MOM_tracer_Z_init, only : tracer_Z_init, read_Z_edges, tracer_Z_init_array, determine_temperature
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

#include <MOM_memory.h>

public :: collect_tests

real, parameter :: missing = -1.0e20 !< The missing value in the files [conc]
real, parameter :: lon(4) = [1., 2., 3., 4.] !< The longitudes of the columns of the files [degrees_E]
real, parameter :: lat(3) = [1., 2., 3.] !< The latitudes of the rows of the files [degrees_N]
character(len=60), parameter :: eos_lines(4) = [ character(len=60) :: 'EQN_OF_STATE = "LINEAR"', &
    'RHO_T0_S0 = 1000.0', 'DRHO_DT = -0.2', 'DRHO_DS = 0.8'] !< The parameters of the linear equation of state

contains

!> Collect the tests of the initialization of tracers from depth-space files
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("read_Z_edges without interface values", test_edges_centers), &
    new_unittest("read_Z_edges with interface values and signs", test_edges_interfaces), &
    new_unittest("tracer_Z_init interpolates between level centers", test_init_centers), &
    new_unittest("tracer_Z_init averages cells that fill layers", test_init_edges_whole), &
    new_unittest("tracer_Z_init with a partial cell at the top", test_init_edges_partial), &
    new_unittest("tracer_Z_init of a uniform profile", test_init_uniform), &
    new_unittest("tracer_Z_init between level centers that start below the surface", test_init_centers_partial), &
    new_unittest("tracer_Z_init_array maps columns onto layers", test_init_array), &
    new_unittest("tracer_Z_init_array handles missing levels and land", test_init_array_special), &
    new_unittest("determine_temperature fits the layer densities", test_determine_temperature), &
    new_unittest("determine_temperature fits T and S together", test_determine_together) &
    ]
end subroutine collect_tests

!> Allocate a thickness array in which each layer is 200 m thick, in the units of the model
subroutine uniform_h(fx, h, dz_m)
  type(test_fixture_type), intent(in) :: fx !< The test fixture
  real, allocatable, intent(out) :: h(:,:,:) !< The layer thicknesses [H ~> m or kg m-2]
  real, intent(in) :: dz_m !< The thickness of each layer [m]

  allocate(h(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=dz_m * fx%GV%m_to_H)
end subroutine uniform_h

!> A file in which the vertical axis has no interface values gives the depths of the data levels with the signs of
!! heights, converted to the units of the model, and the missing value of the variable
subroutine test_edges_centers(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  real, allocatable :: z_edges(:) ! The heights of the data levels [Z ~> m]
  real :: data(2,2,3,1) ! The data in the file [conc]
  real :: miss ! The missing value that was found [conc]
  integer :: nz_out ! The number of levels in the file
  logical :: has_edges, use_missing ! True if the file has interface values, and if a missing value was found

  call test_fixture_init(fx, "z_edges_centers")
  data(:,:,:,:) = 1.0
  call write_lonlatz_file("z_edges_centers.nc", [1., 2.], [1., 2.], [0., 10., 30.], [character(len=8) :: "tr"], &
                          data, missing)
  use_missing = .false. ; miss = 0.0
  call read_Z_edges("z_edges_centers.nc", "tr", z_edges, nz_out, has_edges, use_missing, miss, &
                    scale=fx%US%m_to_Z, missing_scale=2.0)
  call check(error, nz_out, 3, more="number of levels in the file")
  call check(error, has_edges, .false., more="the file has no interface values")
  call check(error, size(z_edges), 3, more="the levels are the centers, so there is no extra value")
  call check_real_array(error, z_edges * fx%US%Z_to_m, [0., -10., -30.], thr=1.0e-12, &
                        more="depths that are positive down become heights that decrease")
  call check(error, use_missing, .true., more="the missing value attribute of the variable is found")
  call check_real(error, miss, 2.0*missing, rel=.true., thr=1.0e-12, more="the missing value is scaled")

  ! If the caller supplies the missing value, it is kept
  use_missing = .true. ; miss = 5.0
  call read_Z_edges("z_edges_centers.nc", "tr", z_edges, nz_out, has_edges, use_missing, miss, &
                    scale=fx%US%m_to_Z, missing_scale=2.0)
  call check_real(error, miss, 5.0, more="a supplied missing value is not replaced")
  call test_fixture_end(fx)
end subroutine test_edges_centers

!> A depth axis with an "edges" attribute gives one more value than there are levels, and the sign is chosen so that
!! the heights decrease whether the file gives depths that are positive down or heights
subroutine test_edges_interfaces(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  real, allocatable :: z_edges(:) ! The heights of the interfaces of the data cells [Z ~> m]
  real :: data(2,2,2,1) ! The data in the file [conc]
  real :: miss ! The missing value that was found [conc]
  integer :: nz_out ! The number of levels in the file
  logical :: has_edges, use_missing ! True if the file has interface values, and if a missing value was found

  call test_fixture_init(fx, "z_edges_interfaces")
  data(:,:,:,:) = 1.0
  call write_lonlatz_file("z_edges_down.nc", [1., 2.], [1., 2.], [5., 20.], [character(len=8) :: "tr"], &
                          data, missing, z_edges=[0., 10., 30.])
  use_missing = .false. ; miss = 0.0
  call read_Z_edges("z_edges_down.nc", "tr", z_edges, nz_out, has_edges, use_missing, miss, &
                    scale=1.0, missing_scale=1.0)
  call check(error, nz_out, 2, more="number of levels in the file with interfaces")
  call check(error, has_edges, .true., more="the file has interface values")
  call check(error, size(z_edges), 3, more="one more interface than levels")
  call check_real_array(error, z_edges, [0., -10., -30.], thr=1.0e-12, &
                        more="interface depths that are positive down are negated")

  ! Interfaces that are already heights that decrease are not changed.
  call write_lonlatz_file("z_edges_up.nc", [1., 2.], [1., 2.], [-5., -20.], [character(len=8) :: "tr"], &
                          data, missing, z_edges=[0., -10., -30.])
  use_missing = .false. ; miss = 0.0
  call read_Z_edges("z_edges_up.nc", "tr", z_edges, nz_out, has_edges, use_missing, miss, &
                    scale=1.0, missing_scale=1.0)
  call check_real_array(error, z_edges, [0., -10., -30.], thr=1.0e-12, &
                        more="interface heights that decrease are kept")
  call test_fixture_end(fx)
end subroutine test_edges_interfaces

!> Write a file on the horizontal grid of the model with the given depths of levels and data that depend only on level
subroutine write_profile_on_grid(filename, z, v, z_edges, v2)
  character(len=*), intent(in) :: filename !< The name of the file
  real,             intent(in) :: z(:) !< The depths of the levels, positive down [m]
  real,             intent(in) :: v(:) !< The values of the variable "tr" at the levels [conc]
  real, optional,   intent(in) :: z_edges(:) !< The depths of the interfaces of the levels [m]
  real, optional,   intent(in) :: v2(:) !< The values of a second variable "tr2" at the levels, which are
                                          !! scaled by the east-west index of the column [conc]
  ! Local variables
  real :: data(4,3,size(z),2) ! The data in the file [conc]
  integer :: i, k ! Loop indices

  do k=1,size(z) ; do i=1,4
    data(i,:,k,1) = v(k)
    data(i,:,k,2) = v(k)
    if (present(v2)) data(i,:,k,2) = v2(k) * real(i)
  enddo ; enddo
  call write_lonlatz_file(filename, lon, lat, z, [character(len=8) :: "tr", "tr2"], data, missing, z_edges=z_edges)
end subroutine write_profile_on_grid

!> A profile that is linear in depth, given at the depths of cell centers, is reproduced exactly at the mid-depths of
!! the layers.  A column whose thicknesses are 80% of the depth is dilated to the full depth first, so it gives the
!! same values.  Land points take the land value, and the output is scaled.
subroutine test_init_centers(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  real, allocatable :: h(:,:,:) ! The layer thicknesses [H ~> m or kg m-2]
  real, allocatable :: tr(:,:,:) ! The initialized tracer [conc]
  real :: z(6) ! The depths of the levels in the file [m]
  real :: expect(5) ! The expected values of the layers [conc]
  real :: mask_save ! The land mask that is replaced during the test [nondim]
  integer :: i, j, k, is, ie, js, je
  logical :: ok ! True if the initialization worked

  call test_fixture_init(fx, "init_centers")
  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
  z = [0., 250., 500., 750., 1000., 1250.]
  call write_profile_on_grid("init_centers.nc", z, 20.0 - 0.01*z)
  call uniform_h(fx, h, 200.0)
  allocate(tr(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=-7.0)
  ! The mean over the layer k of a linear profile is its value at the mid-depth of the layer, 200k-100 m.
  expect = [(20.0 - 0.01*(200.0*real(k) - 100.0), k=1,5)]

  ok = tracer_Z_init(tr, h, "init_centers.nc", "tr", fx%G, fx%GV, fx%US)
  call check(error, ok, .true., more="initialization from a file with level centers succeeds")
  do j=js,je ; do i=is,ie
    call check_real_array(error, tr(i,j,:), expect, thr=1.0e-10, more="linear profile at layer mid-depths")
  enddo ; enddo

  ! The output scale factor multiplies the values that are read.
  ok = tracer_Z_init(tr, h, "init_centers.nc", "tr", fx%G, fx%GV, fx%US, scale=2.0)
  call check_real_array(error, tr(is,js,:), 2.0*expect, thr=1.0e-10, more="scaled linear profile")

  ! Thicknesses that sum to 800 m in a column over a 1000 m depth are dilated to z* heights
  h(is+1,js+1,:) = 160.0 * fx%GV%m_to_H
  ok = tracer_Z_init(tr, h, "init_centers.nc", "tr", fx%G, fx%GV, fx%US)
  call check_real_array(error, tr(is+1,js+1,:), expect, thr=1.0e-10, more="thin column is dilated to the depth")

  ! A land point is filled with the land value, even if the data there is missing.
  mask_save = fx%G%mask2dT(is,js)
  fx%G%mask2dT(is,js) = 0.0
  ok = tracer_Z_init(tr, h, "init_centers.nc", "tr", fx%G, fx%GV, fx%US, missing_val=missing, land_val=99.0)
  call check_real_array(error, tr(is,js,:), [99., 99., 99., 99., 99.], thr=0.0, more="land point takes land_val")
  call check_real_array(error, tr(is+1,js,:), expect, thr=1.0e-10, more="ocean point next to land is unaffected")
  fx%G%mask2dT(is,js) = mask_save
  call test_fixture_end(fx)
end subroutine test_init_centers

!> If the data cells have interface values and fill whole layers, the layer values are the averages of the cells,
!! weighted by their thicknesses.  A level that is missing takes the value of the level above it.
subroutine test_init_edges_whole(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  real, allocatable :: h(:,:,:) ! The layer thicknesses [H ~> m or kg m-2]
  real, allocatable :: tr(:,:,:) ! The initialized tracer [conc]
  real :: z(12), ze(13) ! The depths of the centers and interfaces of the data cells [m]
  real :: v(12) ! The data values at the levels [conc]
  real :: expect(5) ! The expected values of the layers [conc]
  integer :: i, j, k, is, ie, js, je
  logical :: ok ! True if the initialization worked

  call test_fixture_init(fx, "init_edges_whole")
  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
  ze = [(100.0*real(k), k=0,12)]
  z = [(100.0*real(k) - 50.0, k=1,12)]
  v = [(real(k)**2, k=1,12)]
  call write_profile_on_grid("init_edges_whole.nc", z, v, z_edges=ze)
  call uniform_h(fx, h, 200.0)
  allocate(tr(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=-7.0)
  ! Layer k contains the data cells 2k-1 and 2k, which are each half of it, and the slopes in a whole cell cancel.
  expect = [(0.5*(v(2*k-1) + v(2*k)), k=1,5)]

  ok = tracer_Z_init(tr, h, "init_edges_whole.nc", "tr", fx%G, fx%GV, fx%US)
  call check(error, ok, .true., more="initialization from a file with interface values succeeds")
  do j=js,je ; do i=is,ie
    call check_real_array(error, tr(i,j,:), expect, thr=1.0e-10, more="mean of whole data cells in each layer")
  enddo ; enddo

  ! Where layers of different thicknesses coincide with data cells, the data are recovered.
  h(is,js,:) = [100., 100., 300., 200., 300.] * fx%GV%m_to_H
  ok = tracer_Z_init(tr, h, "init_edges_whole.nc", "tr", fx%G, fx%GV, fx%US)
  call check_real_array(error, tr(is,js,:), [v(1), v(2), (v(3)+v(4)+v(5))/3., (v(6)+v(7))/2., &
                        (v(8)+v(9)+v(10))/3.], thr=1.0e-10, more="layers of unequal thickness that fill data cells")

  ! A missing value below the surface is replaced by the value of the level above.  Level 10 is in layer 5.
  v(10) = missing
  call write_profile_on_grid("init_edges_missing.nc", z, v, z_edges=ze)
  ok = tracer_Z_init(tr, h, "init_edges_missing.nc", "tr", fx%G, fx%GV, fx%US, missing_val=missing)
  call check_real_array(error, tr(is+1,js,:), [expect(1:4), 0.5*(81.0 + 81.0)], thr=1.0e-10, &
                        more="a missing level takes the value above it")
  call test_fixture_end(fx)
end subroutine test_init_edges_whole

!> If the data start 50 m below the surface, the layer that includes the surface has the topmost value in its top
!! 50 m, and the rest of it is the weighted mean of the data in the 150 m below that, including the slope in the second
!! cell.  Layers that lie below the data take the value of the lowest cell.
subroutine test_init_edges_partial(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  real, allocatable :: h(:,:,:) ! The layer thicknesses [H ~> m or kg m-2]
  real, allocatable :: tr(:,:,:) ! The initialized tracer [conc]
  real :: z(3), ze(4) ! The depths of the centers and interfaces of the data cells [m]
  real :: expect1 ! The expected value of the top layer [conc]
  integer :: k
  logical :: ok ! True if the initialization worked

  call test_fixture_init(fx, "init_edges_partial")
  ! Cells of 100 m from 50 m to 350 m, with values 1, 4 and 9.
  ze = [50., 150., 250., 350.]
  z = [100., 200., 300.]
  call write_profile_on_grid("init_edges_partial.nc", z, [1., 4., 9.], z_edges=ze)
  call uniform_h(fx, h, 200.0)
  allocate(tr(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=-7.0)
  ok = tracer_Z_init(tr, h, "init_edges_partial.nc", "tr", fx%G, fx%GV, fx%US)
  call check(error, ok, .true., more="initialization from data that start below the surface succeeds")
  ! In the layer from 0 to 200 m, the data cell from 50 to 150 m (value 1) has 100 m of overlap, and the cell from
  ! 150 to 250 m (value 4) has 50 m, so the weights are 2/3 and 1/3.  The limited slope of the second cell is
  ! min(|(9-1)/2|, 2*(9-4), 2*(4-1)) = 4, and the average of the linear profile over the upper quarter of the cell
  ! (-1/2 to 0 of the cell's thickness from its center) is 4 + 4 * (-1/4) = 3, so the mean of the data in the
  ! layer is (2/3)*1 + (1/3)*3 = 5/3.  The top 50 m of the layer is above the data and has the value 1, so the
  ! layer value is (50*1 + 150*(5/3)) / 200 = 1.5.
  expect1 = 1.5
  call check_real(error, tr(fx%G%isc,fx%G%jsc,1), expect1, thr=1.0e-10, more="layer that is partly above the data")
  call check_real(error, tr(fx%G%isc,fx%G%jsc,2), 8.0, thr=1.0e-10, more="layer that extends below the data")
  ! The cells end at 350 m, so the layers that start below 400 m take the value of the last cell.
  do k=3,5
    call check_real(error, tr(fx%G%isc,fx%G%jsc,k), 9.0, thr=1.0e-10, more="layer below the data takes the last value")
  enddo

  ! Layers that are above the first interface of the data take its value, and those below the last take the last.
  call write_profile_on_grid("init_edges_above.nc", [300., 400.], [5., 6.], z_edges=[250., 350., 450.])
  ok = tracer_Z_init(tr, h, "init_edges_above.nc", "tr", fx%G, fx%GV, fx%US)
  call check_real(error, tr(fx%G%isc,fx%G%jsc,1), 5.0, thr=1.0e-10, more="layer above the data takes the first value")
  call check_real_array(error, tr(fx%G%isc,fx%G%jsc,3:5), [6.0, 6.0, 6.0], thr=1.0e-10, &
                        more="layers at and below the last cell take the last value")
  call test_fixture_end(fx)
end subroutine test_init_edges_partial


!> Without interface values the data are interpolated linearly between the level centers, with the first and last
!! values extended above and below.  Layers above the first center, across the first center and below the last
!! center are handled separately.
subroutine test_init_centers_partial(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  real, allocatable :: h(:,:,:) ! The layer thicknesses [H ~> m or kg m-2]
  real, allocatable :: tr(:,:,:) ! The initialized tracer [conc]
  logical :: ok ! True if the initialization worked

  call test_fixture_init(fx, "init_centers_partial")
  ! Levels at 250, 450 and 650 m with values 1, 2 and 3, so that the profile is constant at 1 above 250 m, linear
  ! from 1 to 2 between 250 and 450 m, linear from 2 to 3 between 450 and 650 m, and constant at 3 below that.
  call write_profile_on_grid("init_centers_partial.nc", [250., 450., 650.], [1., 2., 3.])
  call uniform_h(fx, h, 200.0)
  allocate(tr(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=-7.0)
  ok = tracer_Z_init(tr, h, "init_centers_partial.nc", "tr", fx%G, fx%GV, fx%US)
  call check(error, ok, .true., more="initialization from a file with centers that start below the surface")
  ! Layer 1 (0-200 m) is above the first center.  Layer 2 (200-400 m) has 50 m at the value 1 and 150 m on the
  ! linear segment, from 1 at 250 m to 1.75 at 400 m, with a mean of 1.375.  Layer 3 (400-600 m) has 50 m from 1.75 to
  ! 2 (mean 1.875) and 150 m from 2 to 2.75 (mean 2.375).  Layer 4 (600-800 m) has 50 m from 2.75 to 3 (mean 2.875)
  ! and 150 m at 3, and layer 5 is below the last center.
  call check_real_array(error, tr(fx%G%isc,fx%G%jsc,:), [1.0, (50.0*1.0 + 150.0*1.375)/200.0, &
                        (50.0*1.875 + 150.0*2.375)/200.0, (50.0*2.875 + 150.0*3.0)/200.0, 3.0], thr=1.0e-10, &
                        more="layers that are above, across and below the data between level centers")
  call test_fixture_end(fx)
end subroutine test_init_centers_partial

!> A profile that has the same value at every level gives that value in every layer
subroutine test_init_uniform(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  real, allocatable :: h(:,:,:) ! The layer thicknesses [H ~> m or kg m-2]
  real, allocatable :: tr(:,:,:) ! The initialized tracer [conc]
  logical :: ok ! True if the initialization worked

  call test_fixture_init(fx, "init_uniform")
  call write_profile_on_grid("init_uniform.nc", [10.0, 20.0], [3.5, 3.5])
  call uniform_h(fx, h, 200.0)
  allocate(tr(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=-7.0)
  ok = tracer_Z_init(tr, h, "init_uniform.nc", "tr", fx%G, fx%GV, fx%US)
  call check(error, ok, .true., more="a uniform two-level profile is read")
  call check_real_array(error, tr(fx%G%isc,fx%G%jsc,:), [3.5, 3.5, 3.5, 3.5, 3.5], thr=1.0e-10, &
                        more="a uniform profile is uniform in every layer")
  call test_fixture_end(fx)
end subroutine test_init_uniform

!> Map profiles of data onto layers with tracer_Z_init_array.  Layers that are made of whole cells have the means of
!! the cells, layers that cut cells use the limited slope, and the scale factor multiplies the values.
subroutine test_init_array(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  real, allocatable :: tr_in(:,:,:), e(:,:,:), tr(:,:,:) ! Data, layer interface heights and the result [conc], [m]
  integer, allocatable :: nlevs(:,:) ! The number of valid levels in each column
  real :: z_edges(5) ! The heights of the interfaces of the data cells [m]
  real :: expect2 ! The expected value of the first layer, with a slope in the second cell [conc]
  integer :: is, ie, js, je, isd, ied, jsd, jed

  call test_fixture_init(fx, "init_array")
  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed
  z_edges = [0., -100., -300., -600., -1000.]
  allocate(tr_in(isd:ied,jsd:jed,4), source=0.0)
  allocate(nlevs(isd:ied,jsd:jed), source=0)
  tr_in(:,:,1) = 1.0 ; tr_in(:,:,2) = 2.0 ; tr_in(:,:,3) = 3.0 ; tr_in(:,:,4) = 4.0
  nlevs(:,:) = 4
  allocate(e(isd:ied,jsd:jed,4), tr(isd:ied,jsd:jed,3), source=0.0)

  ! Layers that are whole cells recover the values of the cells.
  e(:,:,1) = 0.0 ; e(:,:,2) = -300.0 ; e(:,:,3) = -600.0 ; e(:,:,4) = -1000.0
  call tracer_z_init_array(tr_in, z_edges, 4, e, -9.0, fx%G, 3, nlevs, 1.0e-3, tr)
  call check_real_array(error, tr(is,js,:), [5.0/3.0, 3.0, 4.0], thr=1.0e-12, &
                        more="layers that are whole data cells")
  call tracer_z_init_array(tr_in, z_edges, 4, e, -9.0, fx%G, 3, nlevs, 1.0e-3, tr, scale=2.0)
  call check_real_array(error, tr(ie,je,:), [10.0/3.0, 6.0, 8.0], thr=1.0e-12, more="scale multiplies the values")

  ! The layers of the first call have the cells 1 and 2 with weights 1/3 and 2/3 (their thicknesses are 100 and 200 m),
  ! and the other layers are cells 3 and 4.  A layer from 0 to 150 m has 100 m of the first cell and 50 m of the
  ! second.  The limited slope of the second cell is
  ! ((d1**2) * (3-2) + (d2**2) * (2-1)) * 200 / (d1 * d2 * (d1 + d2)) with d1 = 150 m and d2 = 250 m (the distances
  ! between the centers of the cells on either side), which is 17/15 and is below its limits (2 and 2).
  ! The top 50 m of the second cell are the part from -1/2 to -1/4 of its thickness, so its mean is
  ! 2 + (17/15)*(-3/8).  The weights are 2/3 and 1/3.
  e(:,:,1) = 0.0 ; e(:,:,2) = -150.0 ; e(:,:,3) = -450.0 ; e(:,:,4) = -1000.0
  call tracer_z_init_array(tr_in, z_edges, 4, e, -9.0, fx%G, 3, nlevs, 1.0e-3, tr)
  expect2 = (2.0/3.0)*1.0 + (1.0/3.0)*(2.0 + 0.5*(17.0/15.0)*(-0.75))
  call check_real(error, tr(is,js,1), expect2, thr=1.0e-12, more="layer with a part of a cell uses the slope")
  call test_fixture_end(fx)
end subroutine test_init_array

!> Columns with no valid data or on land are filled with the land value, layers below the valid data take the value of
!! the last valid level, and layers that have vanished take the value of the layer above
subroutine test_init_array_special(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  real, allocatable :: tr_in(:,:,:), e(:,:,:), tr(:,:,:) ! Data, layer interface heights and the result [conc], [m]
  integer, allocatable :: nlevs(:,:) ! The number of valid levels in each column
  real :: z_edges(5) ! The heights of the interfaces of the data cells [m]
  real :: mask_save ! The land mask that is replaced during the test [nondim]
  integer :: is, ie, js, je, isd, ied, jsd, jed

  call test_fixture_init(fx, "init_array_special")
  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed
  z_edges = [0., -100., -300., -600., -1000.]
  allocate(tr_in(isd:ied,jsd:jed,4), source=0.0)
  allocate(nlevs(isd:ied,jsd:jed), source=0)
  tr_in(:,:,1) = 1.0 ; tr_in(:,:,2) = 2.0 ; tr_in(:,:,3) = 3.0 ; tr_in(:,:,4) = 4.0
  nlevs(:,:) = 4
  allocate(e(isd:ied,jsd:jed,5), tr(isd:ied,jsd:jed,4), source=0.0)
  ! The layers are 0-100 m, 100-100 m (which has vanished), 100-600 m and 600-1000 m.
  e(:,:,1) = 0.0 ; e(:,:,2) = -100.0 ; e(:,:,3) = -100.0 ; e(:,:,4) = -600.0 ; e(:,:,5) = -1000.0

  nlevs(is,js) = 0 ; nlevs(ie,je) = 2
  mask_save = fx%G%mask2dT(is+1,js)
  fx%G%mask2dT(is+1,js) = 0.0
  call tracer_z_init_array(tr_in, z_edges, 4, e, -9.0, fx%G, 4, nlevs, 1.0e-3, tr)
  call check_real_array(error, tr(is,js,:), [-9., -9., -9., -9.], thr=0.0, more="a column with no data takes land_fill")
  call check_real_array(error, tr(is+1,js,:), [-9., -9., -9., -9.], thr=0.0, more="a land column takes land_fill")
  ! The vanished layer takes the value of the layer above it, and the others are means of whole cells: the cell of
  ! 0-100 m, the cells of 100-300 m and 300-600 m with the weights 200/500 and 300/500, and the cell of 600-1000 m.
  call check_real_array(error, tr(is,js+1,:), [1.0, 1.0, 0.4*2.0 + 0.6*3.0, 4.0], thr=1.0e-12, &
                        more="whole cells with a vanished layer")
  ! With only two valid levels, the layer from 100 to 600 m has only the cell from 100 to 300 m, and the layer
  ! below the valid data takes the value of the second level.
  call check_real_array(error, tr(ie,je,3:4), [2.0, 2.0], thr=1.0e-12, more="layers below the valid data")
  fx%G%mask2dT(is+1,js) = mask_save
  call test_fixture_end(fx)
end subroutine test_init_array_special

!> The temperatures and salinities that determine_temperature finds give the layers their target densities, within the
!! tolerance of the iteration, for layers from k_start down, and do not change the layers above
subroutine test_determine_temperature(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(EOS_type) :: EOS ! The equation of state
  real, allocatable :: T(:,:,:), S(:,:,:) ! The temperature and salinity [C ~> degC] and [S ~> ppt]
  real :: R_tgt(5) ! The target densities of the layers [R ~> kg m-3]
  real :: rho ! The density of a layer [R ~> kg m-3]
  integer :: i, j, k, nz

  call test_fixture_init(fx, "determine_temperature", eos_lines)
  call EOS_init(fx%PF, EOS, fx%US)
  nz = fx%GV%ke
  call uniform_ts(fx, T, S, 10.0, 35.0)
  R_tgt = fx%US%kg_m3_to_R * [1020., 1021., 1022., 1023., 1024.]
  ! Layer 1 is left alone as k_start is 2.  Layers 2 to 5 have densities that are less than that of the initial
  ! state (1026 kg m-3), which needs temperatures that are above the initial 10 degC: 30, 25 and 20 degC for layers
  ! 3, 4 and 5.  Layer 2 would need 35 degC, which is above the maximum of 31 degC, so it also adjusts its salinity.
  call determine_temperature(T, S, R_tgt, EOS, 0.0, 100, 2, fx%G, fx%GV, fx%US, fx%PF, just_read=.false.)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real(error, T(i,j,1) * fx%US%C_to_degC, 10.0, thr=0.0, more="layer above k_start keeps its temperature")
    call check_real(error, S(i,j,1) * fx%US%S_to_ppt, 35.0, thr=0.0, more="layer above k_start keeps its salinity")
    do k=2,nz
      call calculate_density(T(i,j,k), S(i,j,k), 0.0, rho, EOS)
      call check_real(error, rho * fx%US%R_to_kg_m3, R_tgt(k) * fx%US%R_to_kg_m3, thr=2.0e-4, &
                      more="density of a fitted layer")
      call check(error, T(i,j,k) * fx%US%C_to_degC <= 31.0 + 1.0e-9, .true., more="temperature is at most its maximum")
    enddo
  enddo ; enddo
  ! Layer 5 has the density that a temperature of 20 degC gives with the unchanged salinity of 35 ppt.
  call check_real(error, T(fx%G%isc,fx%G%jsc,5) * fx%US%C_to_degC, 20.0, thr=1.0e-3, more="temperature of layer 5")
  call check_real(error, S(fx%G%isc,fx%G%jsc,5) * fx%US%S_to_ppt, 35.0, thr=1.0e-12, more="salinity of layer 5")
  ! Layer 2 needs more than 31 degC, so it is at the maximum and the salinity is 1021 = 1000 - 6.2 + 0.8 S.
  call check_real(error, T(fx%G%isc,fx%G%jsc,2) * fx%US%C_to_degC, 31.0, thr=1.0e-12, more="layer 2 is at T_max")
  call check_real(error, S(fx%G%isc,fx%G%jsc,2) * fx%US%S_to_ppt, (1021.0 - 1000.0 + 6.2) / 0.8, thr=1.0e-3, &
                  more="salinity of layer 2")

  ! The parameters are only read if just_read is true, so the profile is unchanged.
  call uniform_ts(fx, T, S, 10.0, 35.0)
  call determine_temperature(T, S, R_tgt, EOS, 0.0, 100, 1, fx%G, fx%GV, fx%US, fx%PF, just_read=.true.)
  call check_real(error, maxval(T) * fx%US%C_to_degC, 10.0, thr=0.0, more="just_read does not change T")
  call check_real(error, minval(S) * fx%US%S_to_ppt, 35.0, thr=0.0, more="just_read does not change S")
  call test_fixture_end(fx)
end subroutine test_determine_temperature

!> With DETERMINE_TEMP_ADJUST_T_AND_S the temperature and salinity change together along the density gradient, which
!! converges to the target densities with the changes limited by the allowed ranges
subroutine test_determine_together(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(EOS_type) :: EOS ! The equation of state
  real, allocatable :: T(:,:,:), S(:,:,:) ! The temperature and salinity [C ~> degC] and [S ~> ppt]
  real :: R_tgt(5) ! The target densities of the layers [R ~> kg m-3]
  real :: rho ! The density of a layer [R ~> kg m-3]
  integer :: k

  call test_fixture_init(fx, "determine_together", [character(len=60) :: eos_lines, &
                         'DETERMINE_TEMP_ADJUST_T_AND_S = True', 'DETERMINE_TEMP_DT_DS_WEIGHT = 5.0'])
  call EOS_init(fx%PF, EOS, fx%US)
  call uniform_ts(fx, T, S, 10.0, 35.0)
  R_tgt = fx%US%kg_m3_to_R * [1025.0, 1025.5, 1026.0, 1026.5, 1027.0]
  call determine_temperature(T, S, R_tgt, EOS, 0.0, 100, 1, fx%G, fx%GV, fx%US, fx%PF, just_read=.false.)
  do k=1,fx%GV%ke
    call calculate_density(T(fx%G%isc,fx%G%jsc,k), S(fx%G%isc,fx%G%jsc,k), 0.0, rho, EOS)
    call check_real(error, rho * fx%US%R_to_kg_m3, R_tgt(k) * fx%US%R_to_kg_m3, thr=2.0e-4, &
                    more="density of a layer fitted with T and S together")
  enddo
  ! The state moves along the gradient of density in (T, S) space with a ratio of 5 degC to 1 ppt, so
  ! for a small change the temperature changes by drho_dT * g**2 / (drho_dS**2 + g**2 * drho_dT**2) * drho, with g = 5.
  ! Layer 3 has density 1026 kg m-3, which is the density of the initial state, so it is unchanged.
  call check_real(error, T(fx%G%isc,fx%G%jsc,3) * fx%US%C_to_degC, 10.0, thr=1.0e-9, more="layer already at its target")
  call check_real(error, S(fx%G%isc,fx%G%jsc,3) * fx%US%S_to_ppt, 35.0, thr=1.0e-9, more="layer already at its target")
  ! Layer 5 has a density that is 1 kg m-3 greater, so dT = (-0.2)*25*1 / (0.64 + 25*0.04) and dS = 0.8*1 / 1.64.
  call check_real(error, T(fx%G%isc,fx%G%jsc,5) * fx%US%C_to_degC, 10.0 - 0.2*25.0/1.64, thr=1.0e-6, &
                  more="temperature change along the density gradient")
  call check_real(error, S(fx%G%isc,fx%G%jsc,5) * fx%US%S_to_ppt, 35.0 + 0.8/1.64, thr=1.0e-6, &
                  more="salinity change along the density gradient")
  call test_fixture_end(fx)
end subroutine test_determine_together

!> Allocate uniform temperature and salinity arrays on the model's grid
subroutine uniform_ts(fx, T, S, T_degC, S_ppt)
  type(test_fixture_type), intent(in) :: fx !< The test fixture
  real, allocatable, intent(out) :: T(:,:,:) !< The temperature [C ~> degC]
  real, allocatable, intent(out) :: S(:,:,:) !< The salinity [S ~> ppt]
  real, intent(in) :: T_degC !< The temperature [degC]
  real, intent(in) :: S_ppt  !< The salinity [ppt]

  allocate(T(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=T_degC * fx%US%degC_to_C)
  allocate(S(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=S_ppt * fx%US%ppt_to_S)
end subroutine uniform_ts

end module MOM_tracer_Z_init_tests
