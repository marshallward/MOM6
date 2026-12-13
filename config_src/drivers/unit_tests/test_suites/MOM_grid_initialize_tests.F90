! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the horizontal grid generators and the land-sea masks in MOM_grid_initialize.
!!
!! Each test sets GRID_CONFIG and the grid extent in its own parameter file and builds a dynamic horizontal grid on
!! the index space of the shared 4 x 3 test grid, as the model does at startup, without changing the shared grid.
!! The grid metrics are compared with the closed-form expressions for the geometry of a Cartesian plane or of a
!! sphere, and with each other where two generators are meant to agree.  The tests are written in MKS units, so
!! that they also check that the results do not depend on the internal unit scaling.
module MOM_grid_initialize_tests

use MOM_dyn_horgrid, only : dyn_horgrid_type
use MOM_grid_initialize, only : initialize_masks, Adcroft_reciprocal
use MOM_init_test_utils, only : build_dyn_grid, release_dyn_grid
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_unit_scaling, only : unit_scale_type
use netcdf, only : nf90_create, nf90_def_dim, nf90_def_var, nf90_put_var, nf90_enddef, nf90_close
use netcdf, only : NF90_CLOBBER, NF90_DOUBLE
use testdrive, only : error_type, new_unittest, unittest_type
use MOM_testdrive_utils, only : check, check_real, check_real_array, nc_check, remove_file

implicit none ; private

public :: collect_tests

character(len=*), parameter :: supergrid_file = "grid_initialize_supergrid.nc" !< The supergrid file that is written
real, parameter :: pi = 4.0*atan(1.0) !< The ratio of the circumference of a circle to its diameter [nondim]
real, parameter :: deg = pi / 180.0 !< The conversion from degrees to radians [radian degree-1]
real, parameter :: tight = 1.0e-12 !< The relative tolerance for expressions that are evaluated directly [nondim]

contains

!> Collect the tests of the grid generators and masks
subroutine collect_tests(testsuite)
  type(unittest_type), allocatable, intent(out) :: testsuite(:) !< The tests

  testsuite = [ &
      new_unittest("Cartesian grid in km, m and degrees", test_cartesian), &
      new_unittest("spherical grid metrics and band area", test_spherical), &
      new_unittest("spherical grid clamps latitudes at the pole", test_spherical_clamped), &
      new_unittest("isotropic Mercator grid is square and equatorial", test_mercator_isotropic), &
      new_unittest("non-isotropic Mercator grid is the spherical grid", test_mercator_spherical), &
      new_unittest("Mercator grid with enhanced equatorial resolution", test_mercator_enhanced), &
      new_unittest("mosaic grid reproduces an analytic sphere", test_mosaic), &
      new_unittest("masks follow depths and MASKING_DEPTH", test_masks_depth), &
      new_unittest("masks with open boundary directions", test_masks_obc), &
      new_unittest("masks at the corners of open boundaries", test_masks_obc_corners), &
      new_unittest("masks from a given tracer mask", test_mask_given), &
      new_unittest("Adcroft reciprocal", test_adcroft) &
      ]
end subroutine collect_tests

!> Check the metric terms of a latitude-longitude grid against the closed-form expressions
subroutine check_sphere_metrics(error, G, US, lon0, lat0, dLon, dLat, R, exact_area, label)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  type(dyn_horgrid_type), intent(in) :: G  !< The grid being checked
  type(unit_scale_type),  intent(in) :: US !< The unit scaling
  real,                   intent(in) :: lon0  !< The western edge of the domain [degrees_E]
  real,                   intent(in) :: lat0  !< The southern edge of the domain [degrees_N]
  real,                   intent(in) :: dLon  !< The longitude range of a cell [degrees_E]
  real,                   intent(in) :: dLat  !< The latitude range of a cell [degrees_N]
  real,                   intent(in) :: R     !< The radius of the sphere [m]
  logical,                intent(in) :: exact_area !< If true, cell areas are the exact area of a cell
                                              !! bounded by meridians and parallels, and otherwise the
                                              !! product of the two grid spacings
  character(len=*),       intent(in) :: label !< A label for failure messages
  ! Local variables
  real :: lonT, latT, lonB, latB ! Coordinates of the point being checked [degrees_E] or [degrees_N]
  real :: area ! The expected cell area [m2]
  integer :: i, j ! Grid indices

  do j=G%jsc,G%jec ; do i=G%isc,G%iec
    lonT = lon0 + dLon*(real(i+G%idg_offset) - 0.5) ; latT = lat0 + dLat*(real(j+G%jdg_offset) - 0.5)
    call check_real(error, G%geoLonT(i,j), lonT, more=label//": geoLonT", thr=1.0e-9)
    call check_real(error, G%geoLatT(i,j), latT, more=label//": geoLatT", thr=1.0e-9)
    call check_real(error, G%dxT(i,j)*US%L_to_m, R*cos(latT*deg)*dLon*deg, more=label//": dxT", thr=tight, rel=.true.)
    call check_real(error, G%dyT(i,j)*US%L_to_m, R*dLat*deg, more=label//": dyT", thr=tight, rel=.true.)
    area = (R*cos(latT*deg)*dLon*deg) * (R*dLat*deg)
    if (exact_area) area = R**2 * dLon*deg * (sin((latT+0.5*dLat)*deg) - sin((latT-0.5*dLat)*deg))
    call check_real(error, G%areaT(i,j)*US%L_to_m**2, area, more=label//": areaT", thr=tight, rel=.true.)
    call check_real(error, G%IareaT(i,j)*G%areaT(i,j), 1.0, more=label//": IareaT*areaT", thr=tight)
  enddo ; enddo
  do j=G%jsc-1,G%jec ; do i=G%isc-1,G%iec
    lonB = lon0 + dLon*real(i+G%idg_offset) ; latB = lat0 + dLat*real(j+G%jdg_offset)
    call check_real(error, G%geoLonBu(i,j), lonB, more=label//": geoLonBu", thr=1.0e-9)
    call check_real(error, G%geoLatBu(i,j), latB, more=label//": geoLatBu", thr=1.0e-9)
    call check_real(error, G%dxBu(i,j)*US%L_to_m, R*cos(latB*deg)*dLon*deg, more=label//": dxBu", thr=tight, rel=.true.)
    call check_real(error, G%dyBu(i,j)*US%L_to_m, R*dLat*deg, more=label//": dyBu", thr=tight, rel=.true.)
    if ((.not.exact_area) .or. ((j > G%jsc-1) .and. (j < G%jec))) then
      area = (R*cos(latB*deg)*dLon*deg) * (R*dLat*deg)
      if (exact_area) area = R**2 * dLon*deg * (sin((latB+0.5*dLat)*deg) - sin((latB-0.5*dLat)*deg))
      call check_real(error, G%areaBu(i,j)*US%L_to_m**2, area, more=label//": areaBu", thr=tight, rel=.true.)
    endif
  enddo ; enddo
  do j=G%jsc,G%jec ; do i=G%isc-1,G%iec
    lonB = lon0 + dLon*real(i+G%idg_offset) ; latT = lat0 + dLat*(real(j+G%jdg_offset) - 0.5)
    call check_real(error, G%geoLonCu(i,j), lonB, more=label//": geoLonCu", thr=1.0e-9)
    call check_real(error, G%geoLatCu(i,j), latT, more=label//": geoLatCu", thr=1.0e-9)
    call check_real(error, G%dxCu(i,j)*US%L_to_m, R*cos(latT*deg)*dLon*deg, more=label//": dxCu", thr=tight, rel=.true.)
    call check_real(error, G%dyCu(i,j)*US%L_to_m, R*dLat*deg, more=label//": dyCu", thr=tight, rel=.true.)
  enddo ; enddo
  do j=G%jsc-1,G%jec ; do i=G%isc,G%iec
    lonT = lon0 + dLon*(real(i+G%idg_offset) - 0.5) ; latB = lat0 + dLat*real(j+G%jdg_offset)
    call check_real(error, G%geoLonCv(i,j), lonT, more=label//": geoLonCv", thr=1.0e-9)
    call check_real(error, G%geoLatCv(i,j), latB, more=label//": geoLatCv", thr=1.0e-9)
    call check_real(error, G%dxCv(i,j)*US%L_to_m, R*cos(latB*deg)*dLon*deg, more=label//": dxCv", thr=tight, rel=.true.)
    call check_real(error, G%dyCv(i,j)*US%L_to_m, R*dLat*deg, more=label//": dyCv", thr=tight, rel=.true.)
  enddo ; enddo
end subroutine check_sphere_metrics

!> Cartesian grids have uniform spacings, which are the domain length divided by the number of cells, converted from
!! the axis units, which may be km, m or degrees.  In degrees the spacing is the arc length on the sphere.
subroutine test_cartesian(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(dyn_horgrid_type), pointer :: dG ! The grid that is being tested
  character(len=3) :: label ! A label for this set of units
  real :: dx_expected ! The expected zonal grid spacing [m]
  real :: dy_expected ! The expected meridional grid spacing [m]
  real :: to_m ! The conversion from the axis units to m [m]
  real :: lenlon ! The zonal extent of the domain in the axis units [units]
  real :: lenlat ! The meridional extent of the domain in the axis units [units]
  real :: west, south ! The western and southern edges of the domain in the axis units [units]
  integer :: n, i, j ! A case index and grid indices

  do n=1,3
    select case (n)
      case (1)
        label = "km"
        call test_fixture_init(fx, "cartesian_km", [character(len=60) :: 'AXIS_UNITS = "k"', 'WESTLON = 50.0', &
                               'SOUTHLAT = -100.0', 'LENLON = 400.0', 'LENLAT = 300.0'])
        to_m = 1000.0 ; west = 50.0 ; south = -100.0 ; lenlon = 400.0 ; lenlat = 300.0
        dx_expected = 1.0e5 ; dy_expected = 1.0e5
      case (2)
        label = "m"
        call test_fixture_init(fx, "cartesian_m", [character(len=60) :: 'AXIS_UNITS = "m"', 'WESTLON = 0.0', &
                               'SOUTHLAT = 0.0', 'LENLON = 2.0e4', 'LENLAT = 3.0e4'])
        to_m = 1.0 ; west = 0.0 ; south = 0.0 ; lenlon = 2.0e4 ; lenlat = 3.0e4
        dx_expected = 5.0e3 ; dy_expected = 1.0e4
      case default
        label = "deg"
        call test_fixture_init(fx, "cartesian_deg", [character(len=60) :: 'AXIS_UNITS = "degrees"', &
                               'WESTLON = -20.0', 'SOUTHLAT = 10.0', 'LENLON = 40.0', 'LENLAT = 15.0', &
                               'RAD_EARTH = 6.0e6'])
        to_m = 0.0 ; west = -20.0 ; south = 10.0 ; lenlon = 40.0 ; lenlat = 15.0
        dx_expected = 6.0e6 * 40.0*deg / 4.0 ; dy_expected = 6.0e6 * 15.0*deg / 3.0
    end select
    call build_dyn_grid(fx, dG)

    call check_real(error, dG%grid_unit_to_L*fx%US%L_to_m, to_m, more=label//": axis unit in m", thr=tight)
    call check_real(error, dG%len_lon, lenlon, more=label//": len_lon", thr=tight)
    call check_real(error, dG%len_lat, lenlat, more=label//": len_lat", thr=tight)
    do j=dG%jsc,dG%jec ; do i=dG%isc,dG%iec
      call check_real(error, dG%dxT(i,j)*fx%US%L_to_m, dx_expected, more=label//": dxT", thr=tight, rel=.true.)
      call check_real(error, dG%dyT(i,j)*fx%US%L_to_m, dy_expected, more=label//": dyT", thr=tight, rel=.true.)
      call check_real(error, dG%areaT(i,j)*fx%US%L_to_m**2, dx_expected*dy_expected, &
                      more=label//": areaT", thr=tight, rel=.true.)
      call check_real(error, dG%IdxCu(i,j)*dG%dxCu(i,j), 1.0, more=label//": IdxCu*dxCu", thr=tight)
      call check_real(error, dG%IdyCv(i,j)*dG%dyCv(i,j), 1.0, more=label//": IdyCv*dyCv", thr=tight)
      call check_real(error, dG%geoLonT(i,j), west + lenlon*(real(i+dG%idg_offset) - 0.5)/4.0, &
                      more=label//": geoLonT", thr=tight*(abs(west) + lenlon))
      call check_real(error, dG%geoLatT(i,j), south + lenlat*(real(j+dG%jdg_offset) - 0.5)/3.0, &
                      more=label//": geoLatT", thr=tight*(abs(south) + lenlat))
    enddo ; enddo
    do j=dG%jsc-1,dG%jec ; do i=dG%isc-1,dG%iec
      call check_real(error, dG%geoLonBu(i,j), west + lenlon*real(i+dG%idg_offset)/4.0, more=label//": geoLonBu", &
                      thr=tight*(abs(west) + lenlon))
      call check_real(error, dG%geoLatBu(i,j), south + lenlat*real(j+dG%jdg_offset)/3.0, more=label//": geoLatBu", &
                      thr=tight*(abs(south) + lenlat))
    enddo ; enddo
    call check_real(error, dG%gridLonB(0), west, more=label//": gridLonB at the western edge", thr=tight*lenlon)
    call check_real(error, dG%gridLonB(4), west + lenlon, more=label//": gridLonB at the eastern edge", &
                    thr=tight*(abs(west) + lenlon))
    call check_real(error, dG%gridLatT(2), south + 0.5*lenlat, more=label//": middle gridLatT", &
                    thr=tight*(abs(south) + lenlat))
    if (n == 1) call check(error, trim(dG%x_axis_units), "kilometers", more="km axis name")
    if (n == 2) call check(error, trim(dG%y_axis_units), "meters", more="m axis name")
    if (n == 3) call check(error, trim(dG%x_axis_units), "degrees_east", more="degrees axis name")

    call release_dyn_grid(dG)
    call test_fixture_end(fx)
  enddo
end subroutine test_cartesian

!> A spherical grid has uniform spacing in longitude and latitude, with dx = R cos(lat) dLon at each point, and
!! the sum of the cell areas approximates the area of the latitude band, R^2 (lon range) (sin(lat_N) - sin(lat_S)).
subroutine test_spherical(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(dyn_horgrid_type), pointer :: dG ! The grid that is being tested
  real :: area_sum ! The sum of the cell areas [m2]
  real :: band ! The analytic area of the band between 30S and 30N and 10E and 50E [m2]
  integer :: i, j ! Grid indices

  call test_fixture_init(fx, "spherical", [character(len=60) :: 'GRID_CONFIG = "spherical"', 'AXIS_UNITS = "degrees"', &
                         'SOUTHLAT = -30.0', 'LENLAT = 60.0', 'WESTLON = 10.0', 'LENLON = 40.0', &
                         'RAD_EARTH = 6.0e6', 'ROTATION = "2omegasinlat"'])
  call build_dyn_grid(fx, dG)
  call check_sphere_metrics(error, dG, fx%US, 10.0, -30.0, 10.0, 20.0, 6.0e6, .false., "spherical")

  area_sum = 0.0
  do j=dG%jsc,dG%jec ; do i=dG%isc,dG%iec
    area_sum = area_sum + dG%areaT(i,j)*fx%US%L_to_m**2
  enddo ; enddo
  band = 6.0e6**2 * (40.0*deg) * (sin(30.0*deg) - sin(-30.0*deg))
  ! The midpoint rule for cos(lat) with 20-degree rows is accurate to 0.6% in this band, and is tested in detail by
  ! the cell areas of check_sphere_metrics.
  call check_real(error, area_sum, band, more="sum of spherical cell areas vs. band area", thr=1.0e-2, rel=.true.)
  ! The sum of the areas of 4 columns of cells that are 10 degrees wide in three rows of 20 degrees at -20, 0 and 20.
  call check_real(error, area_sum, 4.0 * ((6.0e6**2 * (10.0*deg) * (20.0*deg)) * (1.0 + 2.0*cos(20.0*deg))), &
                  more="sum of spherical cell areas by the midpoint rule", thr=1.0e-12, rel=.true.)
  call check_real(error, dG%Rad_Earth_L*fx%US%L_to_m, 6.0e6, more="RAD_EARTH", thr=tight, rel=.true.)
  call check_real_array(error, dG%gridLonB(0:4), [(10.0 + 10.0*real(i), i=0,4)], more="gridLonB", thr=1.0e-9)
  call check_real_array(error, dG%gridLatT(1:3), [-20.0, 0.0, 20.0], more="gridLatT", thr=1.0e-9)
  call release_dyn_grid(dG)
  call test_fixture_end(fx)
end subroutine test_spherical

!> Latitudes beyond the poles are limited to 90 degrees, so rows that overshoot the pole are flat at the pole
subroutine test_spherical_clamped(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(dyn_horgrid_type), pointer :: dG ! The grid that is being tested
  integer :: i ! A grid index

  call test_fixture_init(fx, "spherical_clamped", [character(len=60) :: 'GRID_CONFIG = "spherical"', &
                         'AXIS_UNITS = "degrees"', 'SOUTHLAT = 70.0', 'LENLAT = 60.0', 'WESTLON = 0.0', &
                         'LENLON = 40.0', 'ROTATION = "2omegasinlat"'])
  call build_dyn_grid(fx, dG)
  ! Cell edges are at 70, 90, 110 and 130 degrees, of which the last three are limited to 90 degrees.
  call check_real_array(error, dG%gridLatB(0:3), [70.0, 90.0, 90.0, 90.0], more="gridLatB", thr=1.0e-9)
  call check_real_array(error, dG%gridLatT(1:3), [80.0, 90.0, 90.0], more="gridLatT", thr=1.0e-9)
  do i=dG%isc,dG%iec
    call check_real(error, dG%geoLatBu(i,dG%jec), 90.0, more="northernmost geoLatBu", thr=1.0e-9)
    call check_real(error, dG%geoLatT(i,dG%jec), 90.0, more="northernmost geoLatT", thr=1.0e-9)
  enddo
  call release_dyn_grid(dG)
  call test_fixture_end(fx)
end subroutine test_spherical_clamped

!> An isotropic Mercator grid has square cells, with a latitude that follows the Gudermannian function of the
!! grid index, so that ln(tan(pi/4 + lat/2)) increases by the longitude spacing in radians between rows.  With
!! EQUATOR_REFERENCE the equator is at a tracer point of the middle row, as the domain is symmetric about it.
subroutine test_mercator_isotropic(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(dyn_horgrid_type), pointer :: dG ! The grid that is being tested
  real :: psi0, psi1 ! The Mercator coordinate ln(tan(pi/4 + lat/2)) of two rows of corners [nondim]
  integer :: i, j ! Grid indices

  call test_fixture_init(fx, "mercator_iso", [character(len=60) :: 'GRID_CONFIG = "mercator"', &
                         'AXIS_UNITS = "degrees"', 'SOUTHLAT = -30.0', 'LENLAT = 60.0', 'WESTLON = 10.0', &
                         'LENLON = 40.0', 'ISOTROPIC = True', 'ROTATION = "2omegasinlat"'])
  call build_dyn_grid(fx, dG)
  do j=dG%jsc,dG%jec ; do i=dG%isc,dG%iec
    call check_real(error, dG%dxT(i,j), dG%dyT(i,j), more="isotropic dxT = dyT", thr=1.0e-9*dG%dxT(i,j))
    call check_real(error, dG%dxBu(i,j), dG%dyBu(i,j), more="isotropic dxBu = dyBu", thr=1.0e-9*dG%dxBu(i,j))
    call check_real(error, dG%geoLonT(i,j), 10.0 + 10.0*(real(i+dG%idg_offset) - 0.5), more="Mercator longitude", &
                    thr=1.0e-8)
  enddo ; enddo
  do j=1,3
    psi0 = log(tan(0.25*pi + 0.5*dG%gridLatB(j-1)*deg))
    psi1 = log(tan(0.25*pi + 0.5*dG%gridLatB(j)*deg))
    call check_real(error, psi1 - psi0, 10.0*deg, more="Mercator coordinate step between rows", thr=1.0e-9)
  enddo
  call check_real(error, dG%gridLatT(2), 0.0, more="equator at the middle tracer row", thr=1.0e-8)
  call check_real(error, dG%gridLatT(1) + dG%gridLatT(3), 0.0, more="north-south symmetry", thr=1.0e-8)
  call check_real(error, dG%geoLatT(dG%isc,dG%jsc+1), 0.0, more="geoLatT at the equator", thr=1.0e-8)
  call release_dyn_grid(dG)
  call test_fixture_end(fx)
end subroutine test_mercator_isotropic

!> Without the isotropic option the Mercator generator was written to reproduce the simple spherical grid, which
!! it does when the latitude of the southern edge is the reference rather than the equator.
subroutine test_mercator_spherical(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fxm, fxs ! The model setups for the two grids
  type(dyn_horgrid_type), pointer :: dGm, dGs ! The Mercator and spherical grids
  integer :: i, j ! Grid indices

  call test_fixture_init(fxm, "mercator_sph", [character(len=60) :: 'GRID_CONFIG = "mercator"', &
                         'AXIS_UNITS = "degrees"', 'SOUTHLAT = -20.0', 'LENLAT = 45.0', 'WESTLON = 10.0', &
                         'LENLON = 40.0', 'EQUATOR_REFERENCE = False', 'ROTATION = "2omegasinlat"'])
  call test_fixture_init(fxs, "mercator_sph_ref", [character(len=60) :: 'GRID_CONFIG = "spherical"', &
                         'AXIS_UNITS = "degrees"', 'SOUTHLAT = -20.0', 'LENLAT = 45.0', 'WESTLON = 10.0', &
                         'LENLON = 40.0', 'ROTATION = "2omegasinlat"'])
  call build_dyn_grid(fxm, dGm)
  call build_dyn_grid(fxs, dGs)
  call check_sphere_metrics(error, dGm, fxm%US, 10.0, -20.0, 10.0, 15.0, 6.378e6, .false., "Mercator as spherical")
  do j=dGm%jsc,dGm%jec ; do i=dGm%isc,dGm%iec
    call check_real(error, dGm%geoLatT(i,j), dGs%geoLatT(i,j), more="Mercator vs. spherical geoLatT", thr=1.0e-8)
    call check_real(error, dGm%dxT(i,j), dGs%dxT(i,j), more="Mercator vs. spherical dxT", thr=1.0e-8*dGs%dxT(i,j))
    call check_real(error, dGm%areaT(i,j), dGs%areaT(i,j), more="Mercator vs. spherical areaT", &
                    thr=1.0e-8*dGs%areaT(i,j))
  enddo ; enddo
  call release_dyn_grid(dGm) ; call release_dyn_grid(dGs)
  call test_fixture_end(fxm) ; call test_fixture_end(fxs)
end subroutine test_mercator_spherical

!> With LAT_ENHANCE_FACTOR = 2 within LAT_EQ_ENHANCE of the equator, the meridional spacing at the equator is half
!! of that of the isotropic grid, since dy/dj is divided by 1 + (factor-1) there, and the grid is unchanged beyond.
subroutine test_mercator_enhanced(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(dyn_horgrid_type), pointer :: dG ! The grid that is being tested
  real :: y ! The latitude of a tracer point [degrees_N]
  real :: ratio ! The expected ratio of the meridional to the zonal grid spacing [nondim]
  integer :: i ! A grid index

  call test_fixture_init(fx, "mercator_enh", [character(len=60) :: 'GRID_CONFIG = "mercator"', &
                         'AXIS_UNITS = "degrees"', 'SOUTHLAT = -30.0', 'LENLAT = 60.0', 'WESTLON = 10.0', &
                         'LENLON = 40.0', 'ISOTROPIC = True', 'LAT_ENHANCE_FACTOR = 2.0', &
                         'LAT_EQ_ENHANCE = 20.0', 'ROTATION = "2omegasinlat"'])
  call build_dyn_grid(fx, dG)
  do i=dG%isc,dG%iec
    call check_real(error, dG%dyT(i,dG%jsc+1)/dG%dxT(i,dG%jsc+1), 0.5, &
                    more="enhanced meridional spacing at the equator", thr=1.0e-8)
    ! Away from the equator the ratio is 1 / (1 + (cos(y)/2) (factor-1) (1 + cos(pi y / y_enhance))), within
    ! 20 degrees and 1 beyond it.
    y = dG%geoLatT(i,dG%jsc)
    ratio = 1.0
    if (abs(y) < 20.0) ratio = 1.0 / (1.0 + 0.5*cos(y*deg) * (2.0 - 1.0) * (1.0 + cos(pi*y/20.0)))
    call check_real(error, dG%dyT(i,dG%jsc)/dG%dxT(i,dG%jsc), ratio, &
                    more="enhanced meridional spacing off the equator", thr=1.0e-8)
    call check_real(error, dG%dyT(i,dG%jec)/dG%dxT(i,dG%jec), dG%dyT(i,dG%jsc)/dG%dxT(i,dG%jsc), &
                    more="enhancement symmetry", thr=1.0e-8)
  enddo
  call check_real(error, dG%gridLatT(2), 0.0, more="equator at the middle tracer row", thr=1.0e-8)
  call release_dyn_grid(dG)
  call test_fixture_end(fx)
end subroutine test_mercator_enhanced

!> Write a supergrid file for a latitude-longitude grid, with the longitudes and latitudes of the supergrid
!! points, the lengths of the supergrid segments and the supergrid cell areas, in the layout of a mosaic file.
subroutine write_supergrid_file(filename, ni, nj, lon0, lat0, dLon, dLat, R)
  character(len=*), intent(in) :: filename !< The name of the file to write
  integer,          intent(in) :: ni  !< The number of model cells in the x-direction
  integer,          intent(in) :: nj  !< The number of model cells in the y-direction
  real,             intent(in) :: lon0 !< The western edge of the domain [degrees_E]
  real,             intent(in) :: lat0 !< The southern edge of the domain [degrees_N]
  real,             intent(in) :: dLon !< The longitude range of a model cell [degrees_E]
  real,             intent(in) :: dLat !< The latitude range of a model cell [degrees_N]
  real,             intent(in) :: R    !< The radius of the sphere [m]
  ! Local variables
  real, allocatable :: x(:,:), y(:,:) ! Longitudes [degrees_E] and latitudes [degrees_N] of supergrid points
  real, allocatable :: dx(:,:), dy(:,:) ! Lengths of supergrid segments in the x- and y-directions [m]
  real, allocatable :: area(:,:) ! Areas of supergrid cells [m2]
  integer :: ncid, d_nx, d_ny, d_nxp, d_nyp ! A file and dimension identifiers
  integer :: v_x, v_y, v_dx, v_dy, v_area ! Variable identifiers
  real :: dlon_s, dlat_s ! The spacing of the supergrid [degrees_E] and [degrees_N]
  integer :: i, j ! Indices

  dlon_s = 0.5*dLon ; dlat_s = 0.5*dLat
  allocate(x(2*ni+1, 2*nj+1), y(2*ni+1, 2*nj+1), dx(2*ni, 2*nj+1), dy(2*ni+1, 2*nj), area(2*ni, 2*nj))
  do j=1,2*nj+1 ; do i=1,2*ni+1
    x(i,j) = lon0 + dlon_s*real(i-1) ; y(i,j) = lat0 + dlat_s*real(j-1)
  enddo ; enddo
  do j=1,2*nj+1 ; do i=1,2*ni
    dx(i,j) = R * cos(y(i,j)*deg) * dlon_s*deg
  enddo ; enddo
  do j=1,2*nj ; do i=1,2*ni+1
    dy(i,j) = R * dlat_s*deg
  enddo ; enddo
  do j=1,2*nj ; do i=1,2*ni
    area(i,j) = R**2 * dlon_s*deg * (sin(y(i,j+1)*deg) - sin(y(i,j)*deg))
  enddo ; enddo

  call nc_check(nf90_create(filename, NF90_CLOBBER, ncid))
  call nc_check(nf90_def_dim(ncid, "nx", 2*ni, d_nx)) ; call nc_check(nf90_def_dim(ncid, "ny", 2*nj, d_ny))
  call nc_check(nf90_def_dim(ncid, "nxp", 2*ni+1, d_nxp)) ; call nc_check(nf90_def_dim(ncid, "nyp", 2*nj+1, d_nyp))
  call nc_check(nf90_def_var(ncid, "x", NF90_DOUBLE, [d_nxp, d_nyp], v_x))
  call nc_check(nf90_def_var(ncid, "y", NF90_DOUBLE, [d_nxp, d_nyp], v_y))
  call nc_check(nf90_def_var(ncid, "dx", NF90_DOUBLE, [d_nx, d_nyp], v_dx))
  call nc_check(nf90_def_var(ncid, "dy", NF90_DOUBLE, [d_nxp, d_ny], v_dy))
  call nc_check(nf90_def_var(ncid, "area", NF90_DOUBLE, [d_nx, d_ny], v_area))
  call nc_check(nf90_enddef(ncid))
  call nc_check(nf90_put_var(ncid, v_x, x)) ; call nc_check(nf90_put_var(ncid, v_y, y))
  call nc_check(nf90_put_var(ncid, v_dx, dx)) ; call nc_check(nf90_put_var(ncid, v_dy, dy))
  call nc_check(nf90_put_var(ncid, v_area, area))
  call nc_check(nf90_close(ncid))
end subroutine write_supergrid_file

!> A mosaic grid made from the exact geometry of a sphere gives the same longitudes and latitudes as the analytic
!! grid, grid spacings that are the sums of the supergrid segments, and the exact areas of the cells, which
!! differ from the product of the spacings used by the spherical generator.
subroutine test_mosaic(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(dyn_horgrid_type), pointer :: dG ! The grid that is being tested
  character(len=40) :: bug_line ! A line setting the tripolar longitude bug flag
  real :: area_sum ! The sum of the cell areas [m2]
  integer :: n, i, j ! A case index and grid indices

  call remove_file(supergrid_file)
  call write_supergrid_file(supergrid_file, 4, 3, 10.0, -30.0, 10.0, 20.0, 6.0e6)
  do n=1,2
    bug_line = 'USE_TRIPOLAR_GEOLONB_BUG = False'
    if (n == 2) bug_line = 'USE_TRIPOLAR_GEOLONB_BUG = True'
    call test_fixture_init(fx, "mosaic", [character(len=60) :: 'GRID_CONFIG = "mosaic"', &
                           'GRID_FILE = "'//supergrid_file//'"', 'AXIS_UNITS = "degrees"', 'RAD_EARTH = 6.0e6', &
                           'ROTATION = "2omegasinlat"', bug_line])
    call build_dyn_grid(fx, dG)
    call check_sphere_metrics(error, dG, fx%US, 10.0, -30.0, 10.0, 20.0, 6.0e6, .true., "mosaic")
    area_sum = 0.0
    do j=dG%jsc,dG%jec ; do i=dG%isc,dG%iec
      area_sum = area_sum + dG%areaT(i,j)*fx%US%L_to_m**2
    enddo ; enddo
    call check_real(error, area_sum, 6.0e6**2 * (40.0*deg) * (sin(30.0*deg) - sin(-30.0*deg)), &
                    more="mosaic areas sum to the band area", thr=tight, rel=.true.)
    call check_real_array(error, dG%gridLonT(1:4), [(15.0 + 10.0*real(i), i=0,3)], more="mosaic gridLonT", &
                          thr=1.0e-9)
    call check_real_array(error, dG%gridLonB(0:4), [(10.0 + 10.0*real(i), i=0,4)], more="mosaic gridLonB", &
                          thr=1.0e-9)
    call check_real_array(error, dG%gridLatT(1:3), [-20.0, 0.0, 20.0], more="mosaic gridLatT", thr=1.0e-9)
    call check_real_array(error, dG%gridLatB(0:3), [-30.0, -10.0, 10.0, 30.0], more="mosaic gridLatB", thr=1.0e-9)
    call release_dyn_grid(dG)
    call test_fixture_end(fx)
  enddo
  call remove_file(supergrid_file)
end subroutine test_mosaic

!> The tracer mask is 0 where the depth does not exceed the larger of MASKING_DEPTH, or MINIMUM_DEPTH when
!! MASKING_DEPTH is unset, and 1 elsewhere.  Face masks are the product of the masks of the two cells that share
!! the face, vertex masks are the product of the four face masks, and the open face lengths and areas follow.
subroutine test_masks_depth(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(dyn_horgrid_type), pointer :: dG ! The grid that is being tested
  real :: expected(4,3) ! The expected tracer mask for each case [nondim]
  real :: depth(4,3) ! The depth of the cells in the test [m]
  character(len=30) :: label ! The case being tested
  integer :: n, i, j ! A case index and grid indices
  integer :: io, jo ! The offsets from the global indices of the cells to the array indices

  ! Depths in m: cell (1,1) is dry land, (2,1) is exactly at 10 m, (3,2) is 10.5 m and (4,3) is 20.5 m.
  depth(:,:) = 1000.0
  depth(1,1) = 0.0 ; depth(2,1) = 10.0 ; depth(3,2) = 10.5 ; depth(4,3) = 20.5
  do n=1,2
    expected(:,:) = 1.0
    if (n == 1) then
      label = "MINIMUM_DEPTH only"
      call test_fixture_init(fx, "masks_min", [character(len=60) :: 'MINIMUM_DEPTH = 10.0'])
      ! With no masking depth, anything not deeper than MINIMUM_DEPTH is land, including the cell at 10 m.
      expected(1,1) = 0.0 ; expected(2,1) = 0.0
    else
      label = "MASKING_DEPTH"
      call test_fixture_init(fx, "masks_mask", [character(len=60) :: 'MINIMUM_DEPTH = 10.0', &
                             'MASKING_DEPTH = 20.0'])
      expected(1,1) = 0.0 ; expected(2,1) = 0.0 ; expected(3,2) = 0.0
    endif
    call build_dyn_grid(fx, dG)
    io = dG%isc - 1 ; jo = dG%jsc - 1
    do j=1,3 ; do i=1,4
      dG%bathyT(io+i,jo+j) = depth(i,j) * fx%US%m_to_Z
    enddo ; enddo
    call initialize_masks(dG, fx%PF, fx%US)

    do j=1,3 ; do i=1,4
      call check_real(error, dG%mask2dT(io+i,jo+j), expected(i,j), more=label//": mask2dT", thr=0.0)
    enddo ; enddo
    do j=dG%jsc,dG%jec ; do i=dG%isc-1,dG%iec
      call check_real(error, dG%mask2dCu(i,j), dG%mask2dT(i,j)*dG%mask2dT(i+1,j), more=label//": mask2dCu", thr=0.0)
      call check_real(error, dG%dy_Cu(i,j), dG%mask2dCu(i,j)*dG%dyCu(i,j), more=label//": dy_Cu", thr=0.0)
      call check_real(error, dG%areaCu(i,j), dG%dxCu(i,j)*dG%dy_Cu(i,j), more=label//": areaCu", thr=0.0)
      ! The inverse area is zero, not infinite, where the open face area is zero.
      if (dG%areaCu(i,j) > 0.0) then
        call check_real(error, dG%IareaCu(i,j), 1.0/dG%areaCu(i,j), more=label//": IareaCu", rel=.true., thr=1.0e-12)
      else
        call check_real(error, dG%IareaCu(i,j), 0.0, more=label//": IareaCu of a closed face", thr=0.0)
      endif
    enddo ; enddo
    do j=dG%jsc-1,dG%jec ; do i=dG%isc,dG%iec
      call check_real(error, dG%mask2dCv(i,j), dG%mask2dT(i,j)*dG%mask2dT(i,j+1), more=label//": mask2dCv", thr=0.0)
      call check_real(error, dG%dx_Cv(i,j), dG%mask2dCv(i,j)*dG%dxCv(i,j), more=label//": dx_Cv", thr=0.0)
      call check_real(error, dG%areaCv(i,j), dG%dyCv(i,j)*dG%dx_Cv(i,j), more=label//": areaCv", thr=0.0)
    enddo ; enddo
    do j=dG%jsc-1,dG%jec ; do i=dG%isc-1,dG%iec
      call check_real(error, dG%mask2dBu(i,j), (dG%mask2dT(i,j)*dG%mask2dT(i+1,j)) * &
                      (dG%mask2dT(i,j+1)*dG%mask2dT(i+1,j+1)), more=label//": mask2dBu", thr=0.0)
    enddo ; enddo
    ! A vertex is open only if all four cells around it are ocean, here cells (2:3,1:2) for the vertex (2,1).
    call check_real(error, dG%mask2dBu(io+2,jo+1), product(expected(2:3,1:2)), more=label//": interior vertex", &
                    thr=0.0)
    call check_real(error, dG%mask2dBu(io+1,jo+1), product(expected(1:2,1:2)), more=label//": vertex by land", thr=0.0)
    ! A vertex on the southern wall has land halo cells to its south, so it is closed.
    call check_real(error, dG%mask2dBu(io+2,jo), 0.0, more=label//": vertex on the southern wall", thr=0.0)
    ! The walls at the north and south of the shared domain mean that the first and last v-faces are closed.
    call check_real(error, dG%mask2dCv(io+2,jo), 0.0, more=label//": southern wall v-face", thr=0.0)
    call check_real(error, dG%mask2dCv(io+2,jo+3), 0.0, more=label//": northern wall v-face", thr=0.0)
    ! The domain is periodic in x, so the u-face at the western edge matches that at the eastern edge.
    call check_real(error, dG%mask2dCu(io,jo+2), dG%mask2dCu(io+4,jo+2), more=label//": periodic u-face", thr=0.0)
    call release_dyn_grid(dG)
    call test_fixture_end(fx)
  enddo
end subroutine test_masks_depth

!> Where there is an open boundary condition, the face mask follows the cell on the interior side of the face rather
!! than the product with the land cell outside.  A vertex between two open faces on a straight coast is open,
!! and a bay-like corner between two orthogonal boundaries is open only with open_corner_OBCs.
subroutine test_masks_obc(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(dyn_horgrid_type), pointer :: dG ! The grid that is being tested
  integer, allocatable :: dir_u(:,:), dir_v(:,:) ! The OBC orientation at u- and v-faces [nondim]
  integer :: n ! A case index
  integer :: i, j ! Grid indices
  integer :: io, jo ! The offsets from the global indices of the cells to the array indices

  call test_fixture_init(fx, "masks_obc")
  call build_dyn_grid(fx, dG)
  io = dG%isc - 1 ; jo = dG%jsc - 1
  allocate(dir_u(dG%IsdB:dG%IedB, dG%jsd:dG%jed), source=0)
  allocate(dir_v(dG%isd:dG%ied, dG%JsdB:dG%JedB), source=0)

  ! Land at (4,1), (4,2) and (1,1), in global cell indices.
  dG%bathyT(:,:) = 1000.0 * fx%US%m_to_Z
  dG%bathyT(io+4,jo+1) = 0.0 ; dG%bathyT(io+4,jo+2) = 0.0 ; dG%bathyT(io+1,jo+1) = 0.0
  dir_u(io+3,jo+1) = 1 ; dir_u(io+3,jo+2) = 1 ! Eastern open boundaries on the faces between cells 3 and 4, rows 1-2.
  dir_u(io,jo+3) = -1       ! A western open boundary on the face west of cell (1,3), which is ocean.
  dir_v(io+3,jo+2) = 1      ! A northern open boundary on the face north of cell (3,2).
  dir_u(io+1,jo+2) = -1 ; dir_v(io+2,jo+1) = -1 ! A bay-like corner at q-point (1,1), whose southwest cell is land.

  do n=1,2
    call initialize_masks(dG, fx%PF, fx%US, OBC_dir_u=dir_u, OBC_dir_v=dir_v, open_corner_OBCs=(n == 2))
    ! A positive direction uses the mask of the cell to the west, which is open though the cell to the east is land.
    call check_real(error, dG%mask2dCu(io+3,jo+1), 1.0, more="eastern OBC face next to land", thr=0.0)
    call check_real(error, dG%mask2dCu(io+3,jo+2), 1.0, more="eastern OBC face next to land, row 2", thr=0.0)
    call check_real(error, dG%mask2dCu(io,jo+3), 1.0, more="western OBC face follows the eastern cell", thr=0.0)
    call check_real(error, dG%mask2dCv(io+3,jo+2), 1.0, more="northern OBC face follows the southern cell", thr=0.0)
    ! The two open faces along the same coast open the vertex between them, though the cell to the east is land.
    call check_real(error, dG%mask2dBu(io+3,jo+1), 1.0, more="vertex between two eastern OBC faces", thr=0.0)
    ! A vertex with land to the southwest is open only if open corners are requested.
    call check_real(error, dG%mask2dBu(io+1,jo+1), real(n - 1), more="bay-like corner vertex, open_corner_OBCs = "// &
                    merge("True ", "False", n == 2), thr=0.0)
    call check_real(error, dG%OBCmaskCu(io+3,jo+1), dG%mask2dCu(io+3,jo+1), more="OBCmaskCu", thr=0.0)
    call check_real(error, dG%IdxCu_OBCmask(io+3,jo+1), dG%OBCmaskCu(io+3,jo+1)*dG%IdxCu(io+3,jo+1), &
                    more="IdxCu_OBCmask", thr=0.0)
    call check_real(error, dG%OBCmaskCv(io+3,jo+2), dG%mask2dCv(io+3,jo+2), more="OBCmaskCv", thr=0.0)
  enddo
  ! The faces without open boundaries are masked as usual, so those next to land are closed.
  call check_real(error, dG%mask2dCu(io+2,jo+1), 1.0, more="ordinary face between ocean cells", thr=0.0)
  call check_real(error, dG%mask2dCu(io+1,jo+1), 0.0, more="ordinary face next to land", thr=0.0)
  call check_real(error, dG%mask2dCv(io+4,jo+2), 0.0, more="ordinary v-face between land cells", thr=0.0)
  do j=dG%jsc,dG%jec ; do i=dG%isc,dG%iec
    call check_real(error, dG%mask2dT(i,j), merge(0.0, 1.0, dG%bathyT(i,j) <= 0.0), more="mask2dT", thr=0.0)
  enddo ; enddo
  deallocate(dir_u, dir_v)
  call release_dyn_grid(dG)
  call test_fixture_end(fx)
end subroutine test_masks_obc

!> The mask at a vertex is open at a bay-like corner between two orthogonal open boundaries only if open corners are
!! requested, in the southeastern and northwestern cases tested here, and is always open between two open faces on a
!! straight coast in the east-west direction.  In each case the vertex would otherwise be closed by a land cell.
subroutine test_masks_obc_corners(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(dyn_horgrid_type), pointer :: dG ! The grid that is being tested
  integer, allocatable :: dir_u(:,:), dir_v(:,:) ! The OBC orientation at u- and v-faces [nondim]
  character(len=40) :: label ! A description of the case
  integer :: m, n ! Case indices
  integer :: io, jo ! The offsets from the global indices of the cells to the array indices

  call test_fixture_init(fx, "masks_obc_corners")
  call build_dyn_grid(fx, dG)
  io = dG%isc - 1 ; jo = dG%jsc - 1
  allocate(dir_u(dG%IsdB:dG%IedB, dG%jsd:dG%jed))
  allocate(dir_v(dG%isd:dG%ied, dG%JsdB:dG%JedB))
  do m=1,3
    dir_u(:,:) = 0 ; dir_v(:,:) = 0
    dG%bathyT(:,:) = 1000.0 * fx%US%m_to_Z
    select case (m)
      case (1)
        label = "southeastern corner"
        ! Land is at (2,1) and (3,2), and the boundaries at the faces on the north and west of the vertex that has
        ! those cells on its southwest and northeast, between the ocean cell (2,2) and the land cells.
        dG%bathyT(io+2,jo+1) = 0.0 ; dG%bathyT(io+3,jo+2) = 0.0
        dir_u(io+2,jo+2) = 1 ; dir_v(io+2,jo+1) = -1
      case (2)
        label = "northwestern corner"
        ! The boundaries are on the faces on the south and east of the vertex, next to the ocean cell (3,1).
        dG%bathyT(io+2,jo+1) = 0.0 ; dG%bathyT(io+3,jo+2) = 0.0
        dir_u(io+2,jo+1) = -1 ; dir_v(io+3,jo+1) = 1
      case default
        label = "straight east-west coast"
        dG%bathyT(io+2,jo+3) = 0.0 ; dG%bathyT(io+3,jo+3) = 0.0
        dir_v(io+2,jo+2) = 1 ; dir_v(io+3,jo+2) = 1
    end select
    do n=1,2
      call initialize_masks(dG, fx%PF, fx%US, OBC_dir_u=dir_u, OBC_dir_v=dir_v, open_corner_OBCs=(n == 2))
      if (m == 3) then
        call check_real(error, dG%mask2dBu(io+2,jo+2), 1.0, more=trim(label)//": open vertex", thr=0.0)
        call check_real(error, dG%mask2dCv(io+2,jo+2), 1.0, more=trim(label)//": open v-face", thr=0.0)
      else
        call check_real(error, dG%mask2dBu(io+2,jo+1), real(n - 1), thr=0.0, &
                        more=trim(label)//": vertex, open_corner_OBCs = "//merge("True ", "False", n == 2))
      endif
    enddo
  enddo
  deallocate(dir_u, dir_v)
  call release_dyn_grid(dG)
  call test_fixture_end(fx)
end subroutine test_masks_obc_corners

!> When a tracer mask is given it is used instead of the depth, limited to the range 0 to 1
subroutine test_mask_given(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(dyn_horgrid_type), pointer :: dG ! The grid that is being tested
  real, allocatable :: maskT(:,:) ! The tracer mask to use [nondim]
  integer :: io, jo ! The offsets from the global indices of the cells to the array indices

  call test_fixture_init(fx, "mask_given")
  call build_dyn_grid(fx, dG)
  io = dG%isc - 1 ; jo = dG%jsc - 1
  allocate(maskT(dG%isd:dG%ied, dG%jsd:dG%jed), source=1.0)
  maskT(io+2,jo+2) = 0.0 ; maskT(io+3,jo+1) = 1.7 ; maskT(io+4,jo+3) = -0.3 ; maskT(io+1,jo+3) = 0.5
  call initialize_masks(dG, fx%PF, fx%US, maskT=maskT)

  call check_real(error, dG%mask2dT(io+2,jo+2), 0.0, more="given mask of 0", thr=0.0)
  call check_real(error, dG%mask2dT(io+3,jo+1), 1.0, more="given mask above 1 is limited to 1", thr=0.0)
  call check_real(error, dG%mask2dT(io+4,jo+3), 0.0, more="given negative mask is limited to 0", thr=0.0)
  call check_real(error, dG%mask2dT(io+1,jo+3), 0.5, more="given fractional mask is kept", thr=0.0)
  call check_real(error, dG%mask2dT(io+1,jo+1), 1.0, more="given mask of 1 is kept", thr=0.0)
  call check_real(error, dG%mask2dCu(io+1,jo+2), 0.0, more="face next to a masked cell", thr=0.0)
  call check_real(error, dG%mask2dCu(io+1,jo+3), 0.5, more="face next to a fractional cell", thr=1.0e-15)
  call release_dyn_grid(dG)
  call test_fixture_end(fx)
end subroutine test_mask_given

!> Adcroft's rule gives the reciprocal of a number, or 0 for 0, so a division is never by 0
subroutine test_adcroft(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_real(error, Adcroft_reciprocal(4.0), 0.25, more="reciprocal of 4", thr=0.0)
  call check_real(error, Adcroft_reciprocal(-0.5), -2.0, more="reciprocal of -0.5", thr=0.0)
  call check_real(error, Adcroft_reciprocal(0.0), 0.0, more="reciprocal of 0 is 0", thr=0.0)
end subroutine test_adcroft

end module MOM_grid_initialize_tests
