! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the horizontal interpolation and extrapolation of data from a longitude, latitude and depth file onto the
!! model grid, in MOM_horizontal_regridding: the interpolation of a field that is linear in space, the filling of
!! missing values, the reading of data that are already on the model grid, the Laplacian filling of gaps, and the
!! homogenization of a field.
!!
!! The tests use the shared grid of the test fixture, which the driver sets to be a spherical grid of 4 x 3 cells that
!! are 10 degrees in size, in longitude 0 to 40 degrees E and latitude 10 to 40 degrees N, with a flat bottom that is
!! 1000 m deep.  The expected values come from the exactness of bilinear interpolation for a field that is linear
!! in longitude and latitude, and from hand calculations of the averages and of the steady solutions of the
!! smoothing that fills gaps.  The depths and the data are compared in MKS units, so that a run with dimensional
!! rescaling tests the consistency of the units.
module MOM_horizontal_regridding_tests

use MOM_time_manager, only : set_calendar_type, get_calendar_type, GREGORIAN
use MOM_interpolate, only : init_external_field, time_interp_external_init
use MOM_interp_infra, only : external_field
use MOM_horizontal_regridding, only : horiz_interp_and_extrap_tracer, homogenize_field, fill_miss_2d, myStats
use MOM_init_test_files, only : write_lonlatz_file
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, check_real_array, remove_files, to_string
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

#include <MOM_memory.h>

public :: collect_tests

real, parameter :: missing = -1.0e20 !< The missing value in the files [conc]
integer, parameter :: nlon_in = 36 !< The number of longitudes in the input data that are not on the model grid
integer, parameter :: nlat_in = 9  !< The number of latitudes in the input data that are not on the model grid

contains

!> Collect the tests of the horizontal regridding
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("interpolation of a field that is linear in longitude and latitude", test_linear_field), &
    new_unittest("interpolated data with a scale factor and a flat result", test_scale_homogenize), &
    new_unittest("data that reach the north pole are not extended to it", test_to_pole), &
    new_unittest("missing input data are filled where they are needed", test_missing_fill), &
    new_unittest("data that are on the model grid", test_ongrid), &
    new_unittest("time-interpolated fields are regridded like the records of files", test_external_field), &
    new_unittest("fill_miss_2d fills a single gap with the mean of its neighbors", test_fill_single), &
    new_unittest("fill_miss_2d fills adjacent gaps with a harmonic solution", test_fill_pair), &
    new_unittest("fill_miss_2d with no valid data uses the previous values", test_fill_prev), &
    new_unittest("homogenize_field gives the weighted mean", test_homogenize), &
    new_unittest("myStats leaves the array unchanged", test_mystats) &
    ]
end subroutine collect_tests

!> The input data: a field that is linear in longitude and latitude, on a grid of 10 degrees whose points are
!! 3 degrees to the east and north of the centers of the model cells, so that each model cell center is closest to
!! the north-eastern corner of the cell of the input grid that it is in, with a different offset at each of the levels
subroutine write_linear_file(filename, z, missing_point, with_time, to_pole)
  character(len=*), intent(in) :: filename !< The name of the file to write
  real,             intent(in) :: z(:) !< The depths of the levels [m]
  logical,          intent(in) :: missing_point !< If true, the input point at 18 E and 28 N is missing at every level
  logical, optional, intent(in) :: with_time !< If true, the file has a time axis
  logical, optional, intent(in) :: to_pole !< If true, the latitudes go from 2 S to the north pole
  ! Local variables
  real :: lon(nlon_in), lat(nlat_in) ! The longitudes and latitudes of the data [degrees_E] and [degrees_N]
  real, allocatable :: data(:,:,:,:) ! The data in the file [conc]
  integer :: i, j, k ! Loop indices

  lon = [(10.0*real(i-1) - 2.0, i=1,nlon_in)]
  lat = [(10.0*real(j-1) - 2.0, j=1,nlat_in)]
  if (present(to_pole)) then ; if (to_pole) lat = [(-2.0 + (92.0/real(nlat_in-1))*real(j-1), j=1,nlat_in)] ; endif
  allocate(data(nlon_in, nlat_in, size(z), 1))
  do k=1,size(z) ; do j=1,nlat_in ; do i=1,nlon_in
    data(i,j,k,1) = linear_value(lon(i), lat(j), k)
  enddo ; enddo ; enddo
  if (missing_point) data(3,4,:,1) = missing
  call write_lonlatz_file(filename, lon, lat, z, [character(len=8) :: "tr"], data, missing, with_time=with_time)
end subroutine write_linear_file

!> The linear field at a longitude, latitude and level
function linear_value(lon, lat, k) result(v)
  real,    intent(in) :: lon !< Longitude [degrees_E]
  real,    intent(in) :: lat !< Latitude [degrees_N]
  integer, intent(in) :: k   !< The level
  real :: v !< The value of the field [conc]

  v = 2.0 + 0.1*lon + 0.2*lat + real(k)
end function linear_value

!> Data with latitudes that reach the north pole are not extended to it, and the field that is linear in longitude
!! and latitude is still reproduced at the model points
subroutine test_to_pole(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  real, allocatable :: tr_z(:,:,:), mask_z(:,:,:), z_in(:), z_edges_in(:) ! Outputs of the interpolation
  real :: miss_out ! The missing value that is returned [conc]
  integer :: i, j, k

  call remove_files([character(len=60) :: "hregrid_pole.nc"])
  call test_fixture_init(fx, "hregrid_pole")
  call write_linear_file("hregrid_pole.nc", [0., 100., 200.], .false., to_pole=.true.)
  call horiz_interp_and_extrap_tracer("hregrid_pole.nc", "tr", 1, fx%G, tr_z, mask_z, z_in, z_edges_in, miss_out, &
                                      scale=1.0, m_to_Z=fx%US%m_to_Z, answer_date=20230101)
  call check(error, size(tr_z, 3), 3, more="number of levels returned from data to the pole")
  do k=1,3 ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real(error, tr_z(i,j,k), linear_value(fx%G%geoLonT(i,j), fx%G%geoLatT(i,j), k), thr=1.0e-9, &
                    more="interpolated value of a linear field from data to the pole")
    call check_real(error, mask_z(i,j,k), 1.0, thr=0.0, more="valid data everywhere from data to the pole")
  enddo ; enddo ; enddo
  call test_fixture_end(fx)
  call remove_files([character(len=60) :: "hregrid_pole.nc"])
end subroutine test_to_pole

!> Bilinear interpolation reproduces a field that is linear in longitude and latitude at the centers of the model cells,
!! the depths of the levels and the interfaces between them are returned in the units of the model, and the mask of
!! valid data is 1 everywhere
subroutine test_linear_field(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  real, allocatable :: tr_z(:,:,:), mask_z(:,:,:), z_in(:), z_edges_in(:) ! Outputs of the interpolation
  real :: miss_out ! The missing value that is returned [conc]
  integer :: i, j, k

  call remove_files([character(len=60) :: "hregrid_linear.nc"])
  call test_fixture_init(fx, "hregrid_linear")
  call write_linear_file("hregrid_linear.nc", [0., 100., 200.], .false.)
  call horiz_interp_and_extrap_tracer("hregrid_linear.nc", "tr", 1, fx%G, tr_z, mask_z, z_in, z_edges_in, miss_out, &
                                      scale=1.0, m_to_Z=fx%US%m_to_Z, answer_date=20230101)
  call check(error, size(tr_z, 3), 3, more="number of levels returned")
  do k=1,3 ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real(error, tr_z(i,j,k), linear_value(fx%G%geoLonT(i,j), fx%G%geoLatT(i,j), k), thr=1.0e-9, &
                    more="interpolated value of a linear field")
    call check_real(error, mask_z(i,j,k), 1.0, thr=0.0, more="valid data everywhere")
  enddo ; enddo ; enddo
  call check_real(error, miss_out, missing, rel=.true., thr=1.0e-12, more="missing value that is returned")
  call check_real_array(error, z_in * fx%US%Z_to_m, [0., 100., 200.], thr=1.0e-9, more="depths of the levels")
  ! The edges are halfway between the levels, 0 at the top, and at least as deep as the bottom of the ocean.
  call check_real_array(error, z_edges_in * fx%US%Z_to_m, [0., 50., 150., 1000.], thr=1.0e-9, &
                        more="depths of the interfaces of the levels")
  call test_fixture_end(fx)
  call remove_files([character(len=60) :: "hregrid_linear.nc"])
end subroutine test_linear_field

!> The scale factor multiplies the data, and homogenizing the result sets every point to the mean of the values on
!! the model grid
subroutine test_scale_homogenize(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  real, allocatable :: tr_z(:,:,:), mask_z(:,:,:), z_in(:), z_edges_in(:) ! Outputs of the interpolation
  real :: miss_out ! The missing value that is returned [conc]
  real :: mean(2) ! The mean of the field over the model grid at two levels [conc]
  integer :: i, j, k, n

  call remove_files([character(len=60) :: "hregrid_scale.nc"])
  call test_fixture_init(fx, "hregrid_scale")
  call write_linear_file("hregrid_scale.nc", [0., 100.], .false.)
  call horiz_interp_and_extrap_tracer("hregrid_scale.nc", "tr", 1, fx%G, tr_z, mask_z, z_in, z_edges_in, miss_out, &
                                      scale=2.5, m_to_Z=fx%US%m_to_Z, answers_2018=.false.)
  do k=1,2 ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real(error, tr_z(i,j,k), 2.5*linear_value(fx%G%geoLonT(i,j), fx%G%geoLatT(i,j), k), thr=1.0e-9, &
                    more="scaled interpolated value")
  enddo ; enddo ; enddo
  call check_real(error, miss_out, 2.5*missing, rel=.true., thr=1.0e-12, more="scaled missing value")

  mean(:) = 0.0
  do k=1,2 ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    mean(k) = mean(k) + linear_value(fx%G%geoLonT(i,j), fx%G%geoLatT(i,j), k) / 12.0
  enddo ; enddo ; enddo
  do n=1,2
    call horiz_interp_and_extrap_tracer("hregrid_scale.nc", "tr", 1, fx%G, tr_z, mask_z, z_in, z_edges_in, miss_out, &
                                        scale=1.0, m_to_Z=fx%US%m_to_Z, homogenize=.true., &
                                        answer_date=merge(20230101, 20181231, n == 1))
    do k=1,2 ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      call check_real(error, tr_z(i,j,k), mean(k), thr=1.0e-9, more="homogenized field is its mean")
    enddo ; enddo ; enddo
  enddo
  call test_fixture_end(fx)
  call remove_files([character(len=60) :: "hregrid_scale.nc"])
end subroutine test_scale_homogenize

!> A missing value of the input data at the corner of the interpolation cell that is nearest to a model point makes the
!! interpolated value at that point missing.  The point is filled with the mean of its four neighbors if the level lies
!! within the ocean, and is left missing, with a zero mask, if the level is below the bottom.
subroutine test_missing_fill(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  real, allocatable :: tr_z(:,:,:), mask_z(:,:,:), z_in(:), z_edges_in(:) ! Outputs of the interpolation
  real :: miss_out ! The missing value that is returned [conc]
  real :: expect ! The expected value [conc]
  integer :: i, j, k, ig, jg

  call remove_files([character(len=60) :: "hregrid_missing.nc"])
  call test_fixture_init(fx, "hregrid_missing")
  ! The levels have interface depths of 0, 250, 1250 and then 2000, so the third level starts below the 1000 m bottom.
  call write_linear_file("hregrid_missing.nc", [0., 500., 2000.], .true.)
  call horiz_interp_and_extrap_tracer("hregrid_missing.nc", "tr", 1, fx%G, tr_z, mask_z, z_in, z_edges_in, miss_out, &
                                      scale=1.0, m_to_Z=fx%US%m_to_Z, answer_date=20230101, tr_iter_tol=1.0e-12)
  ! The input point at 18 E and 28 N is the corner that is nearest to the model point at 15 E and 25 N.  The three
  ! other points that have it as a corner (the model points to the east and the north of that point) are
  ! interpolated using the other corners, in a way that is not tested here.
  ig = fx%G%isc + 1 ; jg = fx%G%jsc + 1
  do k=1,3 ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    expect = linear_value(fx%G%geoLonT(i,j), fx%G%geoLatT(i,j), k)
    if ((i == ig) .and. (j == jg)) then
      if (k < 3) then
        call check_real(error, tr_z(i,j,k), 0.25*((tr_z(i-1,j,k) + tr_z(i+1,j,k)) + (tr_z(i,j-1,k) + tr_z(i,j+1,k))), &
                        thr=1.0e-9, more="filled point is the mean of its four neighbors")
        call check_real(error, mask_z(i,j,k), 1.0, thr=0.0, more="mask where the data are filled")
      else
        call check_real(error, mask_z(i,j,k), 0.0, thr=0.0, more="mask where the level is below the bottom")
        call check_real(error, tr_z(i,j,k), miss_out, thr=0.0, more="missing value below the bottom")
      endif
    elseif ((i < ig) .or. (i > ig + 1) .or. (j < jg) .or. (j > jg + 1)) then
      call check_real(error, tr_z(i,j,k), expect, thr=1.0e-9, more="data away from the missing point")
      call check_real(error, mask_z(i,j,k), 1.0, thr=0.0, more="mask away from the missing point")
    endif
  enddo ; enddo ; enddo
  call test_fixture_end(fx)
  call remove_files([character(len=60) :: "hregrid_missing.nc"])
end subroutine test_missing_fill

!> Data that are already on the model grid are returned as they are, apart from a missing value, which is replaced by
!! the mean of the four neighbors
subroutine test_ongrid(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  real, allocatable :: tr_z(:,:,:), mask_z(:,:,:), z_in(:), z_edges_in(:) ! Outputs of the interpolation
  real :: data(4,3,2,1) ! The data in the file [conc]
  real :: miss_out ! The missing value that is returned [conc]
  real :: expect ! The expected value [conc]
  integer :: i, j, k, n

  call remove_files([character(len=60) :: "hregrid_ongrid.nc"])
  call test_fixture_init(fx, "hregrid_ongrid")
  do k=1,2 ; do j=1,3 ; do i=1,4
    data(i,j,k,1) = real(i*i) + 3.0*real(j) + 0.5*real(k)
  enddo ; enddo ; enddo
  data(2,2,1,1) = missing
  call write_lonlatz_file("hregrid_ongrid.nc", [5., 15., 25., 35.], [15., 25., 35.], [0., 100.], &
                          [character(len=8) :: "tr"], data, missing)
  do n=1,2
    call horiz_interp_and_extrap_tracer("hregrid_ongrid.nc", "tr", 1, fx%G, tr_z, mask_z, z_in, z_edges_in, miss_out, &
                                        scale=1.0, m_to_Z=fx%US%m_to_Z, ongrid=.true., tr_iter_tol=1.0e-12, &
                                        answer_date=merge(20230101, 20181231, n == 1))
    do k=1,2 ; do j=1,3 ; do i=1,4
      expect = data(i,j,k,1)
      ! The missing point has the mean of the four points that are next to it: (1,2), (3,2), (2,1) and (2,3), which
      ! is (1 + 9 + 4 + 4) / 4 for the i-dependence and the mean of 3 j + 0.5 k.
      if ((i == 2) .and. (j == 2) .and. (k == 1)) expect = 0.25*(1.0 + 9.0 + 2.0*4.0) + 3.0*2.0 + 0.5
      call check_real(error, tr_z(fx%G%isc+i-1, fx%G%jsc+j-1, k), expect, thr=1.0e-9, &
                      more="value of data that are on the model grid")
      call check_real(error, mask_z(fx%G%isc+i-1, fx%G%jsc+j-1, k), 1.0, thr=0.0, more="mask of data on the grid")
    enddo ; enddo ; enddo
  enddo
  call test_fixture_end(fx)
  call remove_files([character(len=60) :: "hregrid_ongrid.nc"])
end subroutine test_ongrid

!> A field that is opened as an external, time-interpolated field is regridded in the same way as a record of a file,
!! with the same levels and values for the file with one record in time, and with missing values handled in the same
!! way, and data that are on the model grid are only scaled.
subroutine test_external_field(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(external_field) :: field ! The time-interpolated field
  real, allocatable :: tr_z(:,:,:), mask_z(:,:,:), z_in(:), z_edges_in(:) ! Outputs of the interpolation
  real, allocatable :: tr_rec(:,:,:), mask_rec(:,:,:), z_rec(:), edges_rec(:) ! Outputs for the file record
  real :: miss_out, miss_rec ! The missing values that are returned [conc]
  real :: data(4,3,2,1) ! The data on the model grid [conc]
  real :: expect ! The expected mask [nondim]
  integer :: i, j, k, n
  integer :: cal_save ! The calendar type before the test

  cal_save = get_calendar_type()
  call set_calendar_type(GREGORIAN)
  call remove_files([character(len=60) :: "hregrid_external.nc", &
                    "hregrid_external_grid.nc", "hregrid_external_rec.nc"])
  call test_fixture_init(fx, "hregrid_external")
  call time_interp_external_init()
  call write_linear_file("hregrid_external.nc", [0., 500., 2000.], .true., with_time=.true.)
  call write_linear_file("hregrid_external_rec.nc", [0., 500., 2000.], .true.)
  field = init_external_field("hregrid_external.nc", "tr")
  call horiz_interp_and_extrap_tracer(field, fx%Time, fx%G, tr_z, mask_z, z_in, z_edges_in, miss_out, &
                                      scale=1.0, m_to_Z=fx%US%m_to_Z, answer_date=20230101, tr_iter_tol=1.0e-12)
  call horiz_interp_and_extrap_tracer("hregrid_external_rec.nc", "tr", 1, fx%G, tr_rec, mask_rec, z_rec, edges_rec, &
                                      miss_rec, scale=1.0, m_to_Z=fx%US%m_to_Z, answer_date=20230101, &
                                      tr_iter_tol=1.0e-12)
  call check(error, size(tr_z, 3), 3, more="number of levels of the time-interpolated field")
  call check_real_array(error, z_in * fx%US%Z_to_m, [0., 500., 2000.], thr=1.0e-9, more="levels of the field")
  call check_real_array(error, z_edges_in * fx%US%Z_to_m, [0., 250., 1250., 3500.], thr=1.0e-9, &
                        more="interfaces of the levels, the last being twice the last level less the one above")
  call check_real(error, miss_out, miss_rec, thr=0.0, more="missing value of the field")
  ! The values are also those of the linear field at the model points that are away from the missing input point.
  do k=1,3
    call check_real(error, tr_z(fx%G%isc,fx%G%jsc,k), linear_value(fx%G%geoLonT(fx%G%isc,fx%G%jsc), &
                    fx%G%geoLatT(fx%G%isc,fx%G%jsc), k), thr=1.0e-9, &
                    more="time-interpolated value of a linear field, level "//to_string(k))
  enddo
  do k=1,3 ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real(error, tr_z(i,j,k), tr_rec(i,j,k), thr=1.0e-12, more="time-interpolated and record values agree")
    call check_real(error, mask_z(i,j,k), mask_rec(i,j,k), thr=0.0, more="time-interpolated and record masks agree")
  enddo ; enddo ; enddo

  ! Data that are on the model grid are only scaled, and are not interpolated, filled or homogenized.  With a date
  ! before 2019 the mask is not set, and a missing value always has a zero mask.
  do k=1,2 ; do j=1,3 ; do i=1,4
    data(i,j,k,1) = real(i*i) + 3.0*real(j) + 0.5*real(k)
  enddo ; enddo ; enddo
  data(2,2,2,1) = missing
  call write_lonlatz_file("hregrid_external_grid.nc", [5., 15., 25., 35.], [15., 25., 35.], [0., 100.], &
                          [character(len=8) :: "tr"], data, missing, with_time=.true.)
  field = init_external_field("hregrid_external_grid.nc", "tr", MOM_domain=fx%G%Domain)
  do n=1,2
    call horiz_interp_and_extrap_tracer(field, fx%Time, fx%G, tr_z, mask_z, z_in, z_edges_in, miss_out, &
                                        scale=2.0, spongeOngrid=.true., m_to_Z=fx%US%m_to_Z, &
                                        answer_date=merge(20230101, 20181231, n == 1), homogenize=.true.)
    do k=1,2 ; do j=1,3 ; do i=1,4
      call check_real(error, tr_z(fx%G%isc+i-1, fx%G%jsc+j-1, k), 2.0*data(i,j,k,1), thr=1.0e-12, rel=.true., &
                      more="scaled values of a time-interpolated field on the model grid")
      expect = merge(1.0, 0.0, (n == 1) .and. (data(i,j,k,1) /= missing))
      call check_real(error, mask_z(fx%G%isc+i-1, fx%G%jsc+j-1, k), expect, thr=0.0, &
                      more="mask of a time-interpolated field on the model grid")
    enddo ; enddo ; enddo
  enddo
  call set_calendar_type(cal_save)
  call test_fixture_end(fx)
  call remove_files([character(len=60) :: "hregrid_external.nc", &
                    "hregrid_external_grid.nc", "hregrid_external_rec.nc"])
end subroutine test_external_field

!> A single point that is missing in the middle of the domain is filled with the mean of its four neighbors, and
!! the other points are not changed
subroutine test_fill_single(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  real, allocatable :: aout(:,:), good(:,:), fill(:,:), prev(:,:), orig(:,:) ! Fields on the model grid [conc]
  integer :: i, j, n, ig, jg

  call test_fixture_init(fx, "fill_single")
  call fill_arrays(fx, aout, good, fill, prev, orig)
  ig = fx%G%isc + 1 ; jg = fx%G%jsc + 1
  good(ig,jg) = 0.0 ; fill(ig,jg) = 1.0 ; aout(ig,jg) = -999.0
  do n=1,2
    aout(ig,jg) = -999.0
    call fill_miss_2d(aout, good, fill, prev, fx%G, 1.0e-13, answer_date=merge(20230101, 20181231, n == 1))
    ! For the field i**2 + j, the mean of the four neighbors is i**2 + 1/2 + j.
    call check_real(error, aout(ig,jg), real(ig*ig) + 0.5 + real(jg), thr=1.0e-12, &
                    more="single gap is the mean of neighbors")
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      if ((i /= ig) .or. (j /= jg)) call check_real(error, aout(i,j), orig(i,j), thr=0.0, more="valid points are kept")
    enddo ; enddo
  enddo
  call test_fixture_end(fx)
end subroutine test_fill_single

!> Two neighboring missing points are first filled with the means of their other three neighbors, and then smoothed to
!! the steady solution in which each is the mean of its four neighbors, which is a pair of linear equations
subroutine test_fill_pair(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  real, allocatable :: aout(:,:), good(:,:), fill(:,:), prev(:,:), orig(:,:) ! Fields on the model grid [conc]
  real :: g_sum, h_sum ! The sums of the three valid neighbors of the first and second missing points [conc]
  integer :: n, ig, jg

  call test_fixture_init(fx, "fill_pair")
  call fill_arrays(fx, aout, good, fill, prev, orig)
  ig = fx%G%isc + 1 ; jg = fx%G%jsc + 1
  good(ig:ig+1,jg) = 0.0 ; fill(ig:ig+1,jg) = 1.0
  g_sum = orig(ig-1,jg) + orig(ig,jg-1) + orig(ig,jg+1)
  h_sum = orig(ig+2,jg) + orig(ig+1,jg-1) + orig(ig+1,jg+1)
  do n=1,2
    aout(:,:) = orig(:,:)
    aout(ig:ig+1,jg) = -999.0
    call fill_miss_2d(aout, good, fill, prev, fx%G, 1.0e-14, answer_date=merge(20230101, 20181231, n == 1))
    ! The steady solution has 4 a1 = g_sum + a2 and 4 a2 = h_sum + a1.
    call check_real(error, aout(ig,jg), (4.0*g_sum + h_sum) / 15.0, thr=1.0e-10, more="first of a pair of gaps")
    call check_real(error, aout(ig+1,jg), (4.0*h_sum + g_sum) / 15.0, thr=1.0e-10, more="second of a pair of gaps")
  enddo
  call test_fixture_end(fx)
end subroutine test_fill_pair

!> If no point is valid, the points that need to be filled take the previous values
subroutine test_fill_prev(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  real, allocatable :: aout(:,:), good(:,:), fill(:,:), prev(:,:), orig(:,:) ! Fields on the model grid [conc]
  integer :: i, j

  call test_fixture_init(fx, "fill_prev")
  call fill_arrays(fx, aout, good, fill, prev, orig)
  good(:,:) = 0.0 ; fill(:,:) = 0.0
  fill(fx%G%isc:fx%G%iec, fx%G%jsc:fx%G%jec) = 1.0
  prev(:,:) = 7.0 ; aout(:,:) = -999.0
  call fill_miss_2d(aout, good, fill, prev, fx%G, 1.0e-13, num_pass=50, relc=0.1, debug=.false.)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real(error, aout(i,j), 7.0, thr=1.0e-12, more="points with no valid neighbors take the previous value")
  enddo ; enddo
  call test_fixture_end(fx)
end subroutine test_fill_prev

!> Allocate fields on the model grid with the values i**2 + j, to be used by the tests of filling
subroutine fill_arrays(fx, aout, good, fill, prev, orig)
  type(test_fixture_type), intent(in) :: fx !< The test fixture
  real, allocatable, intent(out) :: aout(:,:) !< The field to fill [conc]
  real, allocatable, intent(out) :: good(:,:) !< The mask of valid points [nondim]
  real, allocatable, intent(out) :: fill(:,:) !< The mask of points to fill [nondim]
  real, allocatable, intent(out) :: prev(:,:) !< The values to use if no neighbor is valid [conc]
  real, allocatable, intent(out) :: orig(:,:) !< A copy of the values in the field before filling [conc]
  integer :: i, j

  allocate(aout(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.0)
  allocate(good(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=1.0)
  allocate(fill(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.0)
  allocate(prev(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=-1.0)
  allocate(orig(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.0)
  do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    aout(i,j) = real(i*i) + real(j)
  enddo ; enddo
  orig(:,:) = aout(:,:)
end subroutine fill_arrays

!> The weighted mean replaces every point, with the weights of the grid mask if none are given, the sums being
!! non-reproducing before 2023 and reproducing after, and a temporary scale factor of zero gives zero
subroutine test_homogenize(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  real, allocatable :: field(:,:), orig(:,:), wts(:,:) ! A field [conc] and weights [nondim]
  real :: wsum, fsum ! The sums of the weights [nondim] and of the weighted field [conc]
  integer :: i, j, n

  call test_fixture_init(fx, "homogenize")
  allocate(orig(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.0)
  allocate(wts(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.0)
  allocate(field(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.0)
  wsum = 0.0 ; fsum = 0.0
  do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    orig(i,j) = real(i) + 10.0*real(j)
    if (i <= fx%G%isc + 1) wts(i,j) = 1.0 + real(j - fx%G%jsc)
  enddo ; enddo
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    wsum = wsum + wts(i,j) ; fsum = fsum + wts(i,j)*orig(i,j)
  enddo ; enddo
  do n=1,2
    field(:,:) = orig(:,:)
    call homogenize_field(field, fx%G, weights=wts, answer_date=merge(20230101, 20181231, n == 1))
    call check_real(error, field(fx%G%isc,fx%G%jsc), fsum / wsum, thr=1.0e-10, more="weighted mean")
    call check_real(error, field(fx%G%iec,fx%G%jec), fsum / wsum, thr=1.0e-10, more="every point has the mean")
  enddo

  ! The grid mask is the weight if none are given.  All of the points in the grid are ocean points.
  field(:,:) = orig(:,:)
  call homogenize_field(field, fx%G)
  fsum = 0.0
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec ; fsum = fsum + orig(i,j) ; enddo ; enddo
  call check_real(error, field(fx%G%isc,fx%G%jsc), fsum / 12.0, thr=1.0e-10, more="mean with the grid mask")

  ! A temporary scale of zero, which is a request to reverse a scaling by zero, gives zero.
  field(:,:) = orig(:,:)
  call homogenize_field(field, fx%G, tmp_scale=0.0, weights=wts, answer_date=20230101)
  call check_real(error, field(fx%G%isc,fx%G%jsc), 0.0, thr=0.0, more="zero temporary scale")
  call test_fixture_end(fx)
end subroutine test_homogenize

!> The statistics routine only writes a message about the array, and so must not change it
subroutine test_mystats(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  real, allocatable :: field(:,:) ! A field [conc]
  integer :: i, j

  call test_fixture_init(fx, "mystats")
  allocate(field(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=missing)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec ; field(i,j) = real(i + j) ; enddo ; enddo
  call myStats(field, missing, fx%G, 1, "unit test", unscale=1.0, full_halo=.false.)
  call myStats(field, missing, fx%G, 2, "unit test with the halos", full_halo=.true.)
  call check_real(error, field(fx%G%isc,fx%G%jsc), real(fx%G%isc + fx%G%jsc), thr=0.0, more="array is not changed")
  call test_fixture_end(fx)
end subroutine test_mystats

end module MOM_horizontal_regridding_tests
