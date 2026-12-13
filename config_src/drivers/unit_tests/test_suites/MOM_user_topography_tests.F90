! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the topography routines of the idealized configurations in src/user.
!!
!! Each test builds a horizontal grid from its own parameters, calls the topography routine of one
!! configuration directly, and compares the depths with values derived by hand from the formula
!! documented in the routine, at points where the formula reduces to a simple number, or with the
!! documented limits (flat bottom, symmetry, bounds).  The expected depths are in meters, so that when
!! the tests are run with dimensional rescaling they check the unit conversions of the depths.
!!
!! The default grid has 4 x 3 cells of 100 km, so that the cell centers are at x = 50, 150, 250 and 350 km
!! and y = 50, 150 and 250 km, which are fractions 1/8, 3/8, 5/8 and 7/8 of the domain zonally and 1/6, 1/2
!! and 5/6 meridionally.
module MOM_user_topography_tests

use MOM_domains, only : clone_MOM_domain
use MOM_dyn_horgrid, only : dyn_horgrid_type, create_dyn_horgrid, destroy_dyn_horgrid
use MOM_fixed_initialization, only : MOM_initialize_fixed
use MOM_open_boundary, only : ocean_OBC_type
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, fail
use testdrive, only : error_type, new_unittest, unittest_type

use basin_builder, only : basin_builder_topography
use benchmark_initialization, only : benchmark_initialize_topography
use dense_water_initialization, only : dense_water_initialize_topography
use DOME_initialization, only : DOME_initialize_topography
use DOME2d_initialization, only : DOME2d_initialize_topography
use dumbbell_initialization, only : dumbbell_initialize_topography
use ISOMIP_initialization, only : ISOMIP_initialize_topography
use Kelvin_initialization, only : Kelvin_initialize_topography
use Neverworld_initialization, only : Neverworld_initialize_topography
use Phillips_initialization, only : Phillips_initialize_topography
use seamount_initialization, only : seamount_initialize_topography
use shelfwave_initialization, only : shelfwave_initialize_topography
use sloshing_initialization, only : sloshing_initialize_topography

implicit none ; private

public :: collect_tests

real, parameter :: pi = 4.0*atan(1.0) !< The ratio of the circumference of a circle to its diameter [nondim]

contains

!> Collect the topography tests
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("ISOMIP 3-d bedrock formula and bounds", test_isomip_3d), &
    new_unittest("ISOMIP 2-d bedrock is uniform across the channel", test_isomip_2d), &
    new_unittest("ISOMIP depths are limited by the maximum and minimum depths", test_isomip_limits), &
    new_unittest("Kelvin wave coasts cut by the rotated lines", test_kelvin), &
    new_unittest("DOME shelf, slope and inflow channel", test_dome), &
    new_unittest("DOME2d shelf, slope and basin", test_dome2d), &
    new_unittest("dumbbell reservoirs and channel, with and without rotation", test_dumbbell), &
    new_unittest("Phillips ridge and mountain", test_phillips), &
    new_unittest("seamount depth is symmetric and follows a Gaussian", test_seamount), &
    new_unittest("dense water sections of the domain", test_dense_water), &
    new_unittest("benchmark basin depth formula and limits", test_benchmark), &
    new_unittest("Neverworld walls, continents and roughness", test_neverworld), &
    new_unittest("sloshing and shelfwave depths", test_sloshing_shelfwave), &
    new_unittest("basin builder coast functions", test_bbuilder_coasts), &
    new_unittest("basin builder ridge functions", test_bbuilder_ridges), &
    new_unittest("basin builder combines pieces by taking the shallowest", test_bbuilder_combine) ]
end subroutine collect_tests

!> Set up the parameters of a test and build the horizontal grid from them, in the same way as initializing the
!! model.
subroutine begin_case(fx, name, params, dG)
  type(test_fixture_type), intent(inout) :: fx       !< The model setup
  character(len=*),        intent(in)    :: name     !< The name of the test
  character(len=*),        intent(in)    :: params(:) !< The parameter lines for the test
  type(dyn_horgrid_type),  pointer       :: dG       !< The horizontal grid that is built
  ! Local variables
  type(ocean_OBC_type), pointer :: OBC => NULL() ! No open boundaries

  call test_fixture_init(fx, name, params)
  dG => NULL()
  call create_dyn_horgrid(dG, fx%G%HI)
  call clone_MOM_domain(fx%G%Domain, dG%Domain)
  call MOM_initialize_fixed(dG, fx%US, OBC, fx%PF)
end subroutine begin_case

!> Release the structures of a test
subroutine end_case(fx, dG)
  type(test_fixture_type), intent(inout) :: fx !< The model setup
  type(dyn_horgrid_type),  pointer       :: dG !< The horizontal grid to release

  call destroy_dyn_horgrid(dG)
  call test_fixture_end(fx)
end subroutine end_case

!> Check the depths in the 4 x 3 computational domain against expected values [m]
subroutine check_depths(error, D, dG, want, tol, label)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  type(dyn_horgrid_type),        intent(in) :: dG   !< The horizontal grid
  real, dimension(dG%isd:dG%ied,dG%jsd:dG%jed), &
                                 intent(in) :: D    !< The depths that were set [m] (as the unscaled value)
  real,                          intent(in) :: want(4,3) !< The expected depths [m]
  real,                          intent(in) :: tol  !< The relative tolerance, applied to the larger of the
                                                    !! expected depth and 1 m [nondim]
  character(len=*),              intent(in) :: label !< The configuration, for failure messages
  integer :: i, j

  do j=1,3 ; do i=1,4
    call check_real(error, D(dG%isc+i-1, dG%jsc+j-1), want(i,j), thr=tol*max(1.0, abs(want(i,j))), &
                    more=trim(label)//": depth [m] at cell "//char(48+i)//","//char(48+j))
  enddo ; enddo
end subroutine check_depths

!> Return the ISOMIP bedrock depth from its polynomial in the along-flow position and the logistic trough
!! shape across the channel, for the default parameters [m]
real function isomip_depth(lon_km, lat_km, bmax, is_2D, max_depth, min_depth)
  real,    intent(in) :: lon_km !< The longitude [km]
  real,    intent(in) :: lat_km !< The latitude [km]
  real,    intent(in) :: bmax   !< The maximum depth of the bedrock [m]
  logical, intent(in) :: is_2D  !< If true, use the 2-d setup
  real,    intent(in) :: max_depth !< The maximum depth of the ocean [m]
  real,    intent(in) :: min_depth !< The minimum depth of the ocean [m]
  real :: x, bx, by ! The normalized along-flow position [nondim] and the along- and across-flow
                    ! contributions to the bathymetry [m]
  real, parameter :: dc = 500.0, fc = 4.0e3, wc = 24.0e3, ly = 80.0e3 ! Trough depth [m], side wall scale [m],
                                                                      ! trough half-width [m], domain width [m]

  x = lon_km*1.0e3 / 300.0e3
  bx = -150.0 - 728.8*x**2 + 343.91*x**4 - 50.57*x**6
  if (is_2D) then
    by = 2.0*dc / (1.0 + exp(2.0*wc/fc))
  else
    by = dc / (1.0 + exp(-2.0*(lat_km*1.0e3 - 0.5*ly - wc)/fc)) + dc / (1.0 + exp(2.0*(lat_km*1.0e3 - 0.5*ly + wc)/fc))
  endif
  isomip_depth = min(-(bx + by), bmax)
  if (isomip_depth > max_depth) isomip_depth = max_depth
  if (isomip_depth < min_depth) isomip_depth = 0.5*min_depth
end function isomip_depth

!> The ISOMIP 3-d bedrock depth is minus the bedrock polynomial in the along-flow position plus a logistic
!! trough across the channel, limited to 720 m.  The bedrock is shallowest at the west (about 170 m at x=50 km)
!! and deepens to the east.
subroutine test_isomip_3d(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dyn_horgrid_type), pointer :: dG ! The horizontal grid
  real, allocatable :: D(:,:) ! The depth [Z ~> m]
  real :: want(4,3) ! The expected depths [m]
  integer :: i, j

  call begin_case(fx, "user_topo_isomip3d", [character(len=60) :: 'MAXIMUM_DEPTH = 1000.0'], dG)
  allocate(D(dG%isd:dG%ied, dG%jsd:dG%jed), source=-1.0)
  call ISOMIP_initialize_topography(D, dG, fx%PF, dG%max_depth, fx%US)
  do j=1,3 ; do i=1,4
    want(i,j) = isomip_depth(dG%geoLonT(dG%isc+i-1, dG%jsc+j-1), dG%geoLatT(dG%isc+i-1, dG%jsc+j-1), &
                             720.0, .false., 1000.0, 0.0)
  enddo ; enddo
  call check_depths(error, D*fx%US%Z_to_m, dG, want, 1.0e-11, "ISOMIP 3d")
  ! Hand evaluation at x = 50 km, y = 50 km: xtil = 1/6 and bx = -150 - 728.8/36 + 343.91/1296 - 50.57/46656 = -169.980,
  ! and the trough term is 500 / (1 + exp(7)) = 0.456, so the depth is 169.980 - 0.456 = 169.524 m.
  call check_real(error, D(dG%isc,dG%jsc)*fx%US%Z_to_m, 169.524, thr=0.01, &
                  more="ISOMIP: depth at x=50 km, y=50 km by hand [m]")
  call check(error, all(D(dG%isc:dG%iec,dG%jsc:dG%jec)*fx%US%Z_to_m <= 720.0 + 1.0e-9), &
             more="ISOMIP: depths never exceed the bedrock limit")
  call check(error, D(dG%isc+3,dG%jsc+1) > D(dG%isc,dG%jsc+1), more="ISOMIP: the east is deeper than the west")
  call end_case(fx, dG)
end subroutine test_isomip_3d

!> In the 2-d setup the along-channel profile is taken through the middle of the channel so the depth
!! does not depend on y.
subroutine test_isomip_2d(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dyn_horgrid_type), pointer :: dG ! The horizontal grid
  real, allocatable :: D(:,:) ! The depth [Z ~> m]
  real :: want(4,3) ! The expected depths [m]
  integer :: i, j

  call begin_case(fx, "user_topo_isomip2d", [character(len=60) :: 'ISOMIP_2D = True', &
                  'ISOMIP_MAX_BEDROCK = 650.0'], dG)
  allocate(D(dG%isd:dG%ied, dG%jsd:dG%jed), source=-1.0)
  call ISOMIP_initialize_topography(D, dG, fx%PF, dG%max_depth, fx%US)
  do j=1,3 ; do i=1,4
    want(i,j) = isomip_depth(dG%geoLonT(dG%isc+i-1, dG%jsc+j-1), 0.0, 650.0, .true., 1000.0, 0.0)
  enddo ; enddo
  call check_depths(error, D*fx%US%Z_to_m, dG, want, 1.0e-11, "ISOMIP 2d")
  do i=1,4
    call check_real(error, D(dG%isc+i-1,dG%jsc+2), D(dG%isc+i-1,dG%jsc), thr=0.0, &
                    more="ISOMIP 2d: depth does not vary across the channel")
  enddo
  ! At x = 350 km, xtil = 7/6 and bx = -150 - 728.8*1.3611 + 343.91*1.8526 - 50.57*2.5216 = -632.4 m, which is
  ! within the 650 m limit.
  call check_real(error, D(dG%isc+3,dG%jsc)*fx%US%Z_to_m, 632.4, thr=1.0, &
                  more="ISOMIP 2d: depth at x=350 km by hand [m]")
  call end_case(fx, dG)
end subroutine test_isomip_2d

!> The maximum depth argument caps the depth, and depths below the minimum depth are set to half of it.
subroutine test_isomip_limits(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dyn_horgrid_type), pointer :: dG ! The horizontal grid
  real, allocatable :: D(:,:) ! The depth [Z ~> m]
  real :: want(4,3) ! The expected depths [m]
  integer :: i, j

  call begin_case(fx, "user_topo_isomip_lim", [character(len=60) :: 'MINIMUM_DEPTH = 400.0'], dG)
  allocate(D(dG%isd:dG%ied, dG%jsd:dG%jed), source=-1.0)
  call ISOMIP_initialize_topography(D, dG, fx%PF, 600.0*fx%US%m_to_Z, fx%US)
  do j=1,3 ; do i=1,4
    want(i,j) = isomip_depth(dG%geoLonT(dG%isc+i-1, dG%jsc+j-1), dG%geoLatT(dG%isc+i-1, dG%jsc+j-1), &
                             720.0, .false., 600.0, 400.0)
  enddo ; enddo
  call check_depths(error, D*fx%US%Z_to_m, dG, want, 1.0e-11, "ISOMIP limits")
  call check_real(error, D(dG%isc,dG%jsc)*fx%US%Z_to_m, 200.0, thr=1.0e-9, &
                  more="ISOMIP: the shallow west side is set to half of the minimum depth [m]")
  call check_real(error, D(dG%isc+3,dG%jsc)*fx%US%Z_to_m, 600.0, thr=1.0e-9, &
                  more="ISOMIP: the deep east side is capped at the maximum depth argument [m]")
  call end_case(fx, dG)
end subroutine test_isomip_limits

!> The Kelvin wave domain has two land wedges, cut by lines that leave the south and north walls at the
!! ROTATED_COAST_ANGLE.  With a 30 degree angle and no offset across the domain, a cell is land on the southern
!! side if it is east of x = 100 km and y / (x - 100 km) < tan(30 deg) = 0.577, which includes (250,50)
!! and (350,50), and not (150,50), (250,150) or (350,150).  On the north side the line is the mirror image about the
!! center of the domain, giving land at (50,250) and (150,250).
subroutine test_kelvin(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dyn_horgrid_type), pointer :: dG ! The horizontal grid
  real, allocatable :: D(:,:) ! The depth [Z ~> m]
  real :: want(4,3) ! The expected depths [m]

  call begin_case(fx, "user_topo_kelvin", [character(len=60) :: 'ROTATED_COAST_ANGLE = 30.0', &
                  'ROTATED_COAST_OFFSET_2 = 0.0', 'MINIMUM_DEPTH = 10.0'], dG)
  allocate(D(dG%isd:dG%ied, dG%jsd:dG%jed), source=-1.0)
  call Kelvin_initialize_topography(D, dG, fx%PF, dG%max_depth, fx%US)
  want(:,:) = 1000.0
  want(3:4,1) = 5.0  ! Southern wedge, at y = 50 km: x = 250 and 350 km
  want(1:2,3) = 5.0  ! Northern wedge, at y = 250 km: x = 50 and 150 km
  call check_depths(error, D*fx%US%Z_to_m, dG, want, 1.0e-12, "Kelvin")
  call end_case(fx, dG)

  ! The default offsets and angle leave a domain this small entirely open.
  call begin_case(fx, "user_topo_kelvin_def", [character(len=60) :: 'MAXIMUM_DEPTH = 1000.0'], dG)
  D(:,:) = -1.0
  call Kelvin_initialize_topography(D, dG, fx%PF, dG%max_depth, fx%US)
  want(:,:) = 1000.0
  call check_depths(error, D*fx%US%Z_to_m, dG, want, 1.0e-12, "Kelvin default")
  call end_case(fx, dG)
end subroutine test_kelvin

!> DOME topography: on the shelf (north of the shelf edge, here y = 100 km) the depth is the shelf depth in the
!! inflow channel and the minimum depth elsewhere, and to the south the depth increases down the slope at
!! DOME_TOPOG_SLOPE, from the shelf depth, up to the maximum depth.
subroutine test_dome(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dyn_horgrid_type), pointer :: dG ! The horizontal grid
  real, allocatable :: D(:,:) ! The depth [Z ~> m]
  real :: want(4,3) ! The expected depths [m]

  call begin_case(fx, "user_topo_dome", [character(len=60) :: 'DOME_SHELF_EDGE_LAT = 100.0', &
                  'DOME_INFLOW_LON = 100.0', 'DOME_INFLOW_WIDTH = 100.0', 'MINIMUM_DEPTH = 10.0'], dG)
  allocate(D(dG%isd:dG%ied, dG%jsd:dG%jed), source=-1.0)
  call DOME_initialize_topography(D, dG, fx%PF, 2000.0*fx%US%m_to_Z, fx%US)
  ! South of the edge, y = 50 km: 600 m + 0.01 * (100 - 50) km = 600 m + 500 m.
  want(:,1) = 1100.0
  ! North of the edge the channel (100 < x < 200 km) has the shelf depth, and the rest is land at half the
  ! minimum depth.
  want(:,2:3) = 5.0
  want(2,2:3) = 600.0
  call check_depths(error, D*fx%US%Z_to_m, dG, want, 1.0e-12, "DOME")
  ! With a smaller maximum depth the slope is truncated.
  call DOME_initialize_topography(D, dG, fx%PF, 800.0*fx%US%m_to_Z, fx%US)
  call check_real(error, D(dG%isc,dG%jsc)*fx%US%Z_to_m, 800.0, thr=1.0e-9, &
                  more="DOME: the slope is truncated at the maximum depth [m]")
  call end_case(fx, dG)
end subroutine test_dome

!> The 2-d DOME topography has a flat shelf of depth 0.2 of the maximum out to a fraction of 0.1 of the domain,
!! a linear slope to the full depth at 1 - 0.3 = 0.7 of the domain, and a flat basin beyond.  The cell centers are
!! at x/L = 0.125, 0.375, 0.625 and 0.875, so the depths are max * (0.2 + 0.8 (x - 0.1) / 0.6) = 0.2333,
!! 0.5667 and 0.9 times the maximum depth for the first three and the full depth for the last.
subroutine test_dome2d(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dyn_horgrid_type), pointer :: dG ! The horizontal grid
  real, allocatable :: D(:,:) ! The depth [Z ~> m]
  real :: want(4,3) ! The expected depths [m]
  integer :: j

  call begin_case(fx, "user_topo_dome2d", [character(len=60) :: 'MAXIMUM_DEPTH = 1000.0'], dG)
  allocate(D(dG%isd:dG%ied, dG%jsd:dG%jed), source=-1.0)
  call DOME2d_initialize_topography(D, dG, fx%PF, dG%max_depth)
  do j=1,3
    want(:,j) = [1000.0*(0.2 + 0.8*0.025/0.6), 1000.0*(0.2 + 0.8*0.275/0.6), 1000.0*(0.2 + 0.8*0.525/0.6), 1000.0]
  enddo
  call check_depths(error, D*fx%US%Z_to_m, dG, want, 1.0e-12, "DOME2d")
  call end_case(fx, dG)

  ! A shelf that is 60% of the domain and 50% as deep, with a basin from 0.8 on, puts the first three
  ! cells on the flat shelf (x <= 0.6) or on the slope.
  call begin_case(fx, "user_topo_dome2d_b", [character(len=60) :: 'DOME2D_SHELF_WIDTH = 0.5', &
                  'DOME2D_BASIN_WIDTH = 0.2', 'DOME2D_SHELF_DEPTH = 0.5'], dG)
  D(:,:) = -1.0
  call DOME2d_initialize_topography(D, dG, fx%PF, dG%max_depth)
  ! x = 0.125 and 0.375 are on the shelf, x = 0.625 is on the slope (0.5 to 0.8) 1/6 of the way down, and 0.875 in
  ! the basin.
  do j=1,3
    want(:,j) = [500.0, 500.0, 500.0 + 500.0*0.125/0.3, 1000.0]
  enddo
  call check_depths(error, D*fx%US%Z_to_m, dG, want, 1.0e-12, "DOME2d shelf")
  call end_case(fx, dG)
end subroutine test_dome2d

!> The dumbbell has two reservoirs at either end of a channel.  With DUMBBELL_LEN = 400 km and the domain centered on
!! the origin, the channel is |x| <= 0.25 * 400 = 100 km, and it is closed to the north and south of the
!! central fraction of the domain: with DUMBBELL_FRACTION = 0.5, y/L_y <= -0.25 or >= 0.25 is land.  The cell centers
!! are x = -150, -50, 50, 150 km and y = -100, 0, 100 km, so the four cells at x = +-50 km and y = +-100 km are land
!! and the others are at the maximum depth.  The rotated dumbbell exchanges the roles of the axes.
subroutine test_dumbbell(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dyn_horgrid_type), pointer :: dG ! The horizontal grid
  real, allocatable :: D(:,:) ! The depth [Z ~> m]
  real :: want(4,3) ! The expected depths [m]

  call begin_case(fx, "user_topo_dumbbell", [character(len=60) :: 'WESTLON = -200.0', 'SOUTHLAT = -150.0', &
                  'DUMBBELL_LEN = 400.0'], dG)
  allocate(D(dG%isd:dG%ied, dG%jsd:dG%jed), source=-1.0)
  call dumbbell_initialize_topography(D, dG, fx%PF, dG%max_depth)
  want(:,:) = 1000.0
  want(2:3,1) = 0.0 ; want(2:3,3) = 0.0
  call check_depths(error, D*fx%US%Z_to_m, dG, want, 1.0e-12, "dumbbell")
  call end_case(fx, dG)

  ! Rotated: |y| / 300 km <= 0.25 is the channel, which includes only y = 0 and, in x, the land is x/L_x <= -0.25
  ! or >= 0.25 with L_x = 400 km, which are x = -150 and 150 km.
  call begin_case(fx, "user_topo_dumbbell_rot", [character(len=60) :: 'WESTLON = -200.0', 'SOUTHLAT = -150.0', &
                  'DUMBBELL_LEN = 300.0', 'DUMBBELL_ROTATION = True'], dG)
  D(:,:) = -1.0
  call dumbbell_initialize_topography(D, dG, fx%PF, dG%max_depth)
  want(:,:) = 1000.0
  want(1,2) = 0.0 ; want(4,2) = 0.0
  call check_depths(error, D*fx%US%Z_to_m, dG, want, 1.0e-12, "dumbbell rotated")
  call end_case(fx, dG)
end subroutine test_dumbbell

!> The Phillips topography is the maximum depth minus a ridge of height HTOP and a mountain of height
!! 2/3 HTOP.  Here the domain is 400 x 300 km, so the ridge spans x1 = 40 to x2 = 140 km, with the Drake-like gap
!! from y1 = 105 to y2 = 255 km cutting a hole of 1 - sin^2 in it, and the mountain spans x3 = 173.2 to
!! x4 = 323.2 km within y1 < y < y2.
subroutine test_phillips(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dyn_horgrid_type), pointer :: dG ! The horizontal grid
  real, allocatable :: D(:,:) ! The depth [Z ~> m]
  real :: want(4,3) ! The expected depths [m]
  real :: ridge, hill ! Height fractions of the ridge and mountain [nondim]
  real, parameter :: htop = 200.0 ! The height of the topography [m]

  call begin_case(fx, "user_topo_phillips", [character(len=60) :: 'PHILLIPS_HTOP = 200.0'], dG)
  allocate(D(dG%isd:dG%ied, dG%jsd:dG%jed), source=-1.0)
  call Phillips_initialize_topography(D, dG, fx%PF, dG%max_depth, fx%US)
  want(:,:) = 1000.0
  ! x = 50 km is within the ridge, at (50 - 40) / 100 of the way across
  ridge = sin(pi*0.1)**2
  want(1,1) = 1000.0 - htop*ridge ! y = 50 km is south of the gap in the ridge, so there is the full ridge
  want(1,2) = 1000.0 - htop*ridge*(1.0 - sin(pi*(150.0-105.0)/150.0)**2) ! y = 150 km is within the gap
  want(1,3) = 1000.0 - htop*ridge*(1.0 - sin(pi*(250.0-105.0)/150.0)**2)
  ! The mountain is only present at y = 150 and 250 km, and x = 250 km.
  hill = sin(pi*(250.0-173.2)/150.0)**2
  want(3,2) = 1000.0 - htop*2.0/3.0*hill*sin(pi*(150.0-105.0)/150.0)**2
  want(3,3) = 1000.0 - htop*2.0/3.0*hill*sin(pi*(250.0-105.0)/150.0)**2
  call check_depths(error, D*fx%US%Z_to_m, dG, want, 1.0e-11, "Phillips")
  call check(error, all(D(dG%isc:dG%iec,dG%jsc:dG%jec)*fx%US%Z_to_m <= 1000.0 + 1.0e-9), &
             more="Phillips: nowhere deeper than the maximum depth")
  call end_case(fx, dG)
end subroutine test_phillips

!> The seamount depth is the maximum depth times 1 - delta exp(-(x/Lx)^2 - (y/Ly)^2), with x and y measured
!! from the center of the domain as fractions of the domain.  It is symmetric about the center and independent of
!! y when Ly = 0.
subroutine test_seamount(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dyn_horgrid_type), pointer :: dG ! The horizontal grid
  real, allocatable :: D(:,:) ! The depth [Z ~> m]
  real :: want(4,3) ! The expected depths [m]
  real :: x(4), y(3) ! Normalized positions relative to the center of the domain [nondim]
  integer :: i, j

  call begin_case(fx, "user_topo_seamount", [character(len=60) :: 'SEAMOUNT_DELTA = 0.6', &
                  'SEAMOUNT_X_LENGTH_SCALE = 200.0', 'SEAMOUNT_Y_LENGTH_SCALE = 150.0'], dG)
  allocate(D(dG%isd:dG%ied, dG%jsd:dG%jed), source=-1.0)
  call seamount_initialize_topography(D, dG, fx%PF, dG%max_depth)
  x = [-0.375, -0.125, 0.125, 0.375] ; y = [-1.0/3.0, 0.0, 1.0/3.0]
  do j=1,3 ; do i=1,4
    ! Lx = 200 / 400 = 0.5 and Ly = 150 / 300 = 0.5 of the domain
    want(i,j) = 1000.0 * (1.0 - 0.6*exp(-(x(i)/0.5)**2 - (y(j)/0.5)**2))
  enddo ; enddo
  call check_depths(error, D*fx%US%Z_to_m, dG, want, 1.0e-11, "seamount")
  do j=1,3
    call check_real(error, D(dG%isc,dG%jsc+j-1), D(dG%isc+3,dG%jsc+j-1), thr=1.0e-12*1000.0*fx%US%m_to_Z, &
                    more="seamount: symmetric about the center in x")
  enddo
  call check(error, D(dG%isc+1,dG%jsc+1) < D(dG%isc,dG%jsc), more="seamount: shallowest near the center")
  call end_case(fx, dG)

  ! A zero length scale in y makes the seamount a ridge that is uniform in y.
  call begin_case(fx, "user_topo_seamount_y0", [character(len=60) :: 'SEAMOUNT_X_LENGTH_SCALE = 100.0'], dG)
  D(:,:) = -1.0
  call seamount_initialize_topography(D, dG, fx%PF, dG%max_depth)
  do i=1,4
    call check_real(error, D(dG%isc+i-1,dG%jsc+2), D(dG%isc+i-1,dG%jsc), thr=0.0, &
                    more="seamount: no dependence on y when the y length scale is zero")
    call check_real(error, D(dG%isc+i-1,dG%jsc)*fx%US%Z_to_m, 1000.0*(1.0 - 0.5*exp(-((x(i)/0.25)**2))), &
                    thr=1.0e-9, more="seamount: Gaussian ridge with default height 0.5 and Lx = 100 km")
  enddo
  call end_case(fx, dG)
end subroutine test_seamount

!> The dense water domain is made of five sections, whose widths are DENSE_WATER_DOMAIN_PARAMS as fractions
!! of the domain.  With widths 0.1, 0.2, 0.3, 0.2 and 0.2 the sections end at 0.1, 0.3, 0.6, 0.8 and 1.0, so
!! the cell at x/L = 0.125 is on the downslope, 0.375 is on the sill, 0.625 is on the upslope and 0.875 is on the
!! shelf.  The depth goes linearly from the maximum depth to the sill depth across the downslope.
subroutine test_dense_water(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dyn_horgrid_type), pointer :: dG ! The horizontal grid
  real, allocatable :: D(:,:) ! The depth [Z ~> m]
  real :: want(4,3) ! The expected depths [m]
  integer :: j

  call begin_case(fx, "user_topo_dense", [character(len=60) :: 'DENSE_WATER_DOMAIN_PARAMS = 0.1, 0.2, 0.3, 0.2, 0.2', &
                  'DENSE_WATER_SILL_DEPTH = 0.3', 'DENSE_WATER_SHELF_DEPTH = 0.1'], dG)
  allocate(D(dG%isd:dG%ied, dG%jsd:dG%jed), source=-1.0)
  call dense_water_initialize_topography(D, dG, fx%PF, dG%max_depth)
  do j=1,3
    ! Downslope: 1000 - 0.7*1000*(0.125 - 0.1)/0.2 = 912.5 m.  Sill: 0.3*1000.
    ! Upslope: 300 + (0.1 - 0.3)*1000*(0.625 - 0.6)/0.2 = 275 m.  Shelf: 0.1*1000.
    want(:,j) = [912.5, 300.0, 275.0, 100.0]
  enddo
  call check_depths(error, D*fx%US%Z_to_m, dG, want, 1.0e-12, "dense water")
  call end_case(fx, dG)

  ! With a 0.2 wide open ocean the first cell is at the maximum depth.  The default sill and shelf depths are
  ! 0.2 and 0.4 of the depth, so the cell at x/L = 0.375 (on the downslope that ends at 0.4) is
  ! 1000 - 0.8*1000*(0.375-0.2)/0.2 = 300 m.
  call begin_case(fx, "user_topo_dense_b", &
    [character(len=60) :: 'DENSE_WATER_DOMAIN_PARAMS = 0.2, 0.2, 0.2, 0.2, 0.2'], dG)
  D(:,:) = -1.0
  call dense_water_initialize_topography(D, dG, fx%PF, dG%max_depth)
  call check_real(error, D(dG%isc,dG%jsc)*fx%US%Z_to_m, 1000.0, thr=1.0e-9, more="dense water: open ocean depth [m]")
  call check_real(error, D(dG%isc+1,dG%jsc)*fx%US%Z_to_m, 300.0, thr=1.0e-9, &
                  more="dense water: downslope with the default sill depth [m]")
  call check_real(error, D(dG%isc+2,dG%jsc)*fx%US%Z_to_m, 200.0 + 200.0*0.025/0.2, thr=1.0e-9, &
                  more="dense water: upslope with the default shelf depth [m]")
  call check_real(error, D(dG%isc+3,dG%jsc)*fx%US%Z_to_m, 400.0, thr=1.0e-9, more="dense water: shelf depth [m]")
  call end_case(fx, dG)
end subroutine test_dense_water

!> The benchmark basin depth is -2 H_max (y (1 + 0.6 cos(4 pi x)) + 0.75 exp(-6 y) + 0.05 cos(10 pi x) - 0.7), limited
!! to H_max (700 m here, so that the scale factor is 1400 m), and set to zero where it is below the minimum depth,
!! where x and y are the fractions of the domain.  At the middle of the basin y = 1/2 and x = 3/8 the cosine of
!! 4 pi x is zero, so the unlimited depth is -1400 (0.5 + 0.75 exp(-3) + 0.05 cos(3.75 pi) - 0.7).
subroutine test_benchmark(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dyn_horgrid_type), pointer :: dG ! The horizontal grid
  real, allocatable :: D(:,:) ! The depth [Z ~> m]
  real :: want(4,3) ! The expected depths [m]
  real :: x, y ! Fractions of the domain [nondim]
  integer :: i, j

  call begin_case(fx, "user_topo_bench", [character(len=60) :: 'MINIMUM_DEPTH = 250.0'], dG)
  allocate(D(dG%isd:dG%ied, dG%jsd:dG%jed), source=-1.0)
  call benchmark_initialize_topography(D, dG, fx%PF, 700.0*fx%US%m_to_Z, fx%US)
  do j=1,3 ; do i=1,4
    x = (real(i) - 0.5)/4.0 ; y = (real(j) - 0.5)/3.0
    want(i,j) = -1400.0*(y*(1.0 + 0.6*cos(4.0*pi*x)) + 0.75*exp(-6.0*y) + 0.05*cos(10.0*pi*x) - 0.7)
    if (want(i,j) > 700.0) want(i,j) = 700.0
    if (want(i,j) < 250.0) want(i,j) = 0.0
  enddo ; enddo
  call check_depths(error, D*fx%US%Z_to_m, dG, want, 1.0e-11, "benchmark")
  ! By hand the unlimited depth at the center of the basin is 178.23 m, which is below the minimum depth of 250 m.
  call check_real(error, D(dG%isc+1,dG%jsc+1)*fx%US%Z_to_m, 0.0, thr=0.0, &
                  more="benchmark: a depth below the minimum depth is set to zero [m]")
  call check(error, any(want == 0.0) .and. any(want > 250.0), more="benchmark: the minimum depth limit is exercised")
  call end_case(fx, dG)
end subroutine test_benchmark

!> The Neverworld topography has walls at the north and south, continents, and a roughness.  Points are placed
!! directly in the grid, since the continents are narrow compared to the cells of the default grid.
!! Without continents or roughness it is flat at the maximum depth except in the walls, where 1 - 1.1 spike is
!! below zero and the depth is zero.  Africa is the term 1.2 spike(x - 0.5, 0.2) spike(min(0, y - 0.55), 0.2),
!! with spike(x, L) = 1 - sin(pi min(|x/L|, 0.5)), which at x = 0.5 and y = 0.5 is 1.2 (1 - sin(pi/4)) = 0.3515.
subroutine test_neverworld(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dyn_horgrid_type), pointer :: dG ! The horizontal grid
  real, allocatable :: D(:,:) ! The depth [Z ~> m]
  integer :: i, j
  real :: x, y ! Fractions of the domain [nondim]
  real :: xs(4) ! The zonal positions of the cells as fractions of the domain [nondim]

  call begin_case(fx, "user_topo_never", [character(len=60) :: 'NL_ROUGHNESS_AMP = 0.0', 'NL_CONTINENT_AMP = 0.0'], dG)
  allocate(D(dG%isd:dG%ied, dG%jsd:dG%jed), source=-1.0)
  ! Put the first row of cells in the southern wall (y = 0), the second at the center line and the third in the
  ! northern wall (y = 1), at x = 0.5, 0.3, 0.6 and 0.9.
  xs = [0.5, 0.3, 0.6, 0.9]
  do i=1,4
    dG%geoLonT(dG%isc+i-1,dG%jsc:dG%jec) = dG%west_lon + dG%len_lon*xs(i)
  enddo
  dG%geoLatT(:,dG%jsc) = dG%south_lat ; dG%geoLatT(:,dG%jsc+1) = dG%south_lat + 0.5*dG%len_lat
  dG%geoLatT(:,dG%jsc+2) = dG%south_lat + dG%len_lat
  call Neverworld_initialize_topography(D, dG, fx%PF, dG%max_depth)
  do i=1,4
    call check_real(error, D(dG%isc+i-1,dG%jsc)*fx%US%Z_to_m, 0.0, thr=0.0, more="Neverworld: southern wall is land")
    call check_real(error, D(dG%isc+i-1,dG%jsc+1)*fx%US%Z_to_m, 1000.0, thr=1.0e-9, &
                    more="Neverworld: open ocean at the maximum depth without continents or roughness")
    call check_real(error, D(dG%isc+i-1,dG%jsc+2)*fx%US%Z_to_m, 0.0, thr=0.0, more="Neverworld: northern wall is land")
  enddo
  call end_case(fx, dG)

  ! With the continents, the value at the southern edge of Africa x = 0.5, y = 0.5.
  call begin_case(fx, "user_topo_never_c", [character(len=60) :: 'NL_ROUGHNESS_AMP = 0.0'], dG)
  D(:,:) = -1.0
  dG%geoLonT(:,:) = dG%west_lon + 0.5*dG%len_lon ; dG%geoLatT(:,:) = dG%south_lat + 0.5*dG%len_lat
  call Neverworld_initialize_topography(D, dG, fx%PF, dG%max_depth)
  call check_real(error, D(dG%isc,dG%jsc)*fx%US%Z_to_m, 1000.0*(1.0 - 1.2*(1.0 - sin(pi*0.25))), thr=1.0e-9, &
                  more="Neverworld: Africa at x = 0.5, y = 0.5 [m]")
  ! At x=0.5, y=0.55 Africa is 1.2 and the depth is clipped at zero
  dG%geoLatT(:,:) = dG%south_lat + 0.55*dG%len_lat
  call Neverworld_initialize_topography(D, dG, fx%PF, dG%max_depth)
  call check_real(error, D(dG%isc,dG%jsc)*fx%US%Z_to_m, 0.0, thr=0.0, &
    more="Neverworld: the continent is above sea level")
  call end_case(fx, dG)

  ! With the default roughness only, the depth has the wavy signal -0.05 cos(14 pi x) sin(14 pi y) -
  ! 0.05 cos(20 pi x) cos(20 pi y) added at points away from all of the features.
  call begin_case(fx, "user_topo_never_r", [character(len=60) :: 'NL_CONTINENT_AMP = 0.0'], dG)
  D(:,:) = -1.0
  do j=1,3 ; do i=1,4
    x = 0.2 + 0.1*real(i) ; y = 0.4 + 0.1*real(j)
    dG%geoLonT(dG%isc+i-1,dG%jsc+j-1) = dG%west_lon + x*dG%len_lon
    dG%geoLatT(dG%isc+i-1,dG%jsc+j-1) = dG%south_lat + y*dG%len_lat
  enddo ; enddo
  call Neverworld_initialize_topography(D, dG, fx%PF, dG%max_depth)
  do j=1,3 ; do i=1,4
    x = 0.2 + 0.1*real(i) ; y = 0.4 + 0.1*real(j)
    call check_real(error, D(dG%isc+i-1,dG%jsc+j-1)*fx%US%Z_to_m, &
                    1000.0*(1.0 - 0.05*cos(14.0*pi*x)*sin(14.0*pi*y) - 0.05*cos(20.0*pi*x)*cos(20.0*pi*y)), &
                    thr=1.0e-9, more="Neverworld: roughness signal [m]")
  enddo ; enddo
  call end_case(fx, dG)
end subroutine test_neverworld

!> The sloshing topography is flat, and the shelfwave depth is the minimum depth times exp(2 y / Ly), with y
!! measured from the southern boundary: at y = 50, 150 and 250 km with Ly = 100 km these are exp(1), exp(3) and
!! exp(5) times the minimum depth.
subroutine test_sloshing_shelfwave(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dyn_horgrid_type), pointer :: dG ! The horizontal grid
  real, allocatable :: D(:,:) ! The depth [Z ~> m]
  real :: want(4,3) ! The expected depths [m]
  integer :: j

  call begin_case(fx, "user_topo_slosh", [character(len=60) :: 'SHELFWAVE_Y_LENGTH_SCALE = 100.0', &
                  'MINIMUM_DEPTH = 20.0'], dG)
  allocate(D(dG%isd:dG%ied, dG%jsd:dG%jed), source=-1.0)
  call sloshing_initialize_topography(D, dG, fx%PF, 123.0*fx%US%m_to_Z)
  want(:,:) = 123.0
  call check_depths(error, D*fx%US%Z_to_m, dG, want, 1.0e-12, "sloshing")
  D(:,:) = -1.0
  call shelfwave_initialize_topography(D, dG, fx%PF, dG%max_depth, fx%US)
  do j=1,3
    want(:,j) = 20.0*exp(real(2*j - 1))
  enddo
  call check_depths(error, D*fx%US%Z_to_m, dG, want, 1.0e-11, "shelfwave")
  call end_case(fx, dG)
end subroutine test_sloshing_shelfwave

!> Set up a basin builder case with one piece, whose parameters are given as the text after the "=" of its
!! BBUILDER_001_PARS parameter, and return the depths [Z ~> m] on the grid, with a maximum depth of 1000.
subroutine one_piece(fx, name, func, pars, dG, D)
  type(test_fixture_type), intent(inout) :: fx      !< The model setup
  character(len=*),        intent(in)    :: name    !< The name of the test
  character(len=*),        intent(in)    :: func    !< The basin builder function
  character(len=*),        intent(in)    :: pars    !< The parameter list for the function
  type(dyn_horgrid_type),  pointer       :: dG      !< The horizontal grid that is built
  real, allocatable,       intent(out)   :: D(:,:)  !< The depth [m]

  call begin_case(fx, name, [character(len=100) :: 'BBUILDER_N = 1', 'BBUILDER_001_FUNC = "'//func//'"', &
                  'BBUILDER_001_PARS = '//pars], dG)
  allocate(D(dG%isd:dG%ied, dG%jsd:dG%jed), source=-1.0)
  call basin_builder_topography(D, dG, fx%PF, 1000.0)
end subroutine one_piece

!> The coastal profile is zero on the coast, rises over a beach of 0.125 of the footprint radius to the shelf depth,
!! stays at the shelf depth over the shelf, rises over the continental slope in the outer half of the footprint
!! and reaches the full depth at the footprint radius.  So for a footprint of 100 km, the depth is the shelf depth
!! at a distance of 50 km from a coast, the full depth beyond 100 km, and half of the shelf depth at
!! 18.75 km, in the middle of the beach.
subroutine test_bbuilder_coasts(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dyn_horgrid_type), pointer :: dG ! The horizontal grid
  real, allocatable :: D(:,:) ! The depth [m]
  real :: want(4,3) ! The expected depths [m]
  real :: s, sc ! A position across the coast profile and the slope contribution to the depth [nondim]

  ! A north-south coast at x = 50 km that spans y = 100 to 200 km, with a 100 km footprint and a 200 m shelf.
  call one_piece(fx, "user_topo_bb_ns", "NS_COAST", "50.0, 100.0, 200.0, 100.0, 200.0", dG, D)
  want(:,:) = 1000.0
  want(1,2) = 0.0              ! On the coast
  want(1,1) = 200.0 ; want(1,3) = 200.0 ! 50 km off the end of the coast, at half the footprint
  want(2,2) = 1000.0           ! 100 km from the coast, at the footprint radius
  call check_depths(error, D, dG, want, 1.0e-11, "basin builder NS_COAST")
  call end_case(fx, dG)

  ! A coast at x = 68.75 km puts the cell at x = 50 km at 18.75 km, in the middle of the beach, where the profile is
  ! half of the shelf depth.
  call one_piece(fx, "user_topo_bb_ns2", "NS_COAST", "68.75, 0.0, 300.0, 100.0, 200.0", dG, D)
  call check_real(error, D(dG%isc,dG%jsc+1), 100.0, thr=1.0e-9, more="basin builder NS_COAST: halfway up the beach [m]")
  call end_case(fx, dG)

  ! An east-west coast at y = 150 km that spans x = 100 to 300 km: the cell at x = 50 km is 50 km off its end.
  call one_piece(fx, "user_topo_bb_ew", "EW_COAST", "150.0, 100.0, 300.0, 100.0, 200.0", dG, D)
  want(:,:) = 1000.0
  want(2:3,2) = 0.0  ! The cells at x = 150 and 250 km are on the coast
  want(1,2) = 200.0 ; want(4,2) = 200.0 ! 50 km off either end
  call check_depths(error, D, dG, want, 1.0e-11, "basin builder EW_COAST")
  call end_case(fx, dG)

  ! An angled coast on the line x + y = 300 km (crossing the axes at 300 km) is land on the line, where the cell
  ! (150,150) is.  The distance of the cell from it is (x + y - 300) / sqrt(2) and it is land on its far side.
  call one_piece(fx, "user_topo_bb_angled", "ANGLED_COAST", "300.0, 300.0, 100.0, 200.0", dG, D)
  s = 100.0/sqrt(2.0)/100.0
  sc = (3.0 - 2.0*((s - 0.5)/0.5))*((s - 0.5)/0.5)**2
  call check_real(error, D(dG%isc+1,dG%jsc+1), 0.0, thr=1.0e-9, more="basin builder ANGLED_COAST: on the coast [m]")
  call check_real(error, D(dG%isc+2,dG%jsc+1), 1000.0*(0.2 + 0.8*sc), thr=1.0e-9, &
                  more="basin builder ANGLED_COAST: on the slope, 70.7 km from the coast [m]")
  call check_real(error, D(dG%isc+2,dG%jsc+2), 1000.0, thr=1.0e-9, &
                  more="basin builder ANGLED_COAST: beyond the footprint [m]")
  call check_real(error, D(dG%isc,dG%jsc), 0.0, thr=1.0e-9, more="basin builder ANGLED_COAST: land side [m]")
  call end_case(fx, dG)
end subroutine test_bbuilder_coasts

!> Ridges have the full depth outside of their footprint and a height at their crest: a conic ridge is a cone,
!! half of the height at half the footprint, and the S-curve ridge is smooth with also half of the height at half
!! of the footprint.  A ring ridge is centered on a circle, with its crest on the circle.
subroutine test_bbuilder_ridges(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dyn_horgrid_type), pointer :: dG ! The horizontal grid
  real, allocatable :: D(:,:) ! The depth [m]
  real :: want(4,3) ! The expected depths [m]

  ! A north-south ridge at x = 150 km, 400 m high with a 200 km footprint, spanning the full width of the domain.
  call one_piece(fx, "user_topo_bb_nsc", "NS_CONIC_RIDGE", "150.0, 0.0, 300.0, 200.0, 400.0", dG, D)
  want(:,:) = 1000.0
  want(2,:) = 600.0           ! On the crest
  want(1,:) = 800.0 ; want(3,:) = 800.0 ! At 100 km from the crest, which is half of the footprint
  call check_depths(error, D, dG, want, 1.0e-11, "basin builder NS_CONIC_RIDGE")
  call end_case(fx, dG)

  call one_piece(fx, "user_topo_bb_nss", "NS_SCURVE_RIDGE", "150.0, 0.0, 300.0, 200.0, 400.0", dG, D)
  want(:,:) = 1000.0
  want(2,:) = 600.0
  want(1,:) = 800.0 ; want(3,:) = 800.0 ! scurve(0.5) = 0.5
  call check_depths(error, D, dG, want, 1.0e-11, "basin builder NS_SCURVE_RIDGE")
  call end_case(fx, dG)

  ! The ridge is moved to x = 100 km so that the cells at x = 50, 150, 250 and 350 km are 50, 50, 150 and 250 km
  ! from it, which are 25% and 75% of the footprint of 200 km and outside of it, where the S-curve 3 s**2 - 2 s**3
  ! is 5/32 and 27/32, so that the depths are 1000 * (1 - 0.4 * (1 - 5/32)) = 662.5 m and 1000 * (1 - 0.4 * 5/32)
  ! = 937.5 m.  The conic ridge would have depths of 700 m and 900 m at these cells.
  call one_piece(fx, "user_topo_bb_nss2", "NS_SCURVE_RIDGE", "100.0, 0.0, 300.0, 200.0, 400.0", dG, D)
  want(:,:) = 1000.0
  want(1:2,:) = 662.5 ; want(3,:) = 937.5
  call check_depths(error, D, dG, want, 1.0e-11, "basin builder NS_SCURVE_RIDGE at 25% and 75% of the footprint")
  call end_case(fx, dG)

  ! A ring of radius 50 km centered at (200,150) with a footprint of 50 km: the cells at (150,150) and (250,150)
  ! are on the ring.  The ridge is clipped to its height of 400 m, and a ring of radius 25 km puts those cells
  ! 25 km off the ring.
  call one_piece(fx, "user_topo_bb_cc", "CIRC_CONIC_RIDGE", "200.0, 150.0, 50.0, 50.0, 400.0", dG, D)
  want(:,:) = 1000.0
  want(2:3,2) = 600.0
  call check_depths(error, D, dG, want, 1.0e-11, "basin builder CIRC_CONIC_RIDGE")
  call end_case(fx, dG)

  ! 25 km off the circle the cone is at 0.5, which is above the clip of 0.4, and so still 600 m.  At 40 km off it is
  ! 0.2, below the clip: 800 m.
  call one_piece(fx, "user_topo_bb_cc2", "CIRC_CONIC_RIDGE", "200.0, 150.0, 25.0, 50.0, 400.0", dG, D)
  call check_real(error, D(dG%isc+1,dG%jsc+1), 600.0, thr=1.0e-9, &
    more="basin builder CIRC_CONIC_RIDGE: clipped at the crest [m]")
  call end_case(fx, dG)
  call one_piece(fx, "user_topo_bb_cc3", "CIRC_CONIC_RIDGE", "200.0, 150.0, 10.0, 50.0, 400.0", dG, D)
  call check_real(error, D(dG%isc+1,dG%jsc+1), 800.0, thr=1.0e-9, &
    more="basin builder CIRC_CONIC_RIDGE: on the flank [m]")
  call end_case(fx, dG)

  call one_piece(fx, "user_topo_bb_cs", "CIRC_SCURVE_RIDGE", "200.0, 150.0, 50.0, 50.0, 400.0", dG, D)
  want(:,:) = 1000.0
  want(2:3,2) = 600.0
  call check_depths(error, D, dG, want, 1.0e-11, "basin builder CIRC_SCURVE_RIDGE")
  call end_case(fx, dG)
  call one_piece(fx, "user_topo_bb_cs2", "CIRC_SCURVE_RIDGE", "200.0, 150.0, 25.0, 50.0, 400.0", dG, D)
  call check_real(error, D(dG%isc+1,dG%jsc+1), 800.0, thr=1.0e-9, &
    more="basin builder CIRC_SCURVE_RIDGE: halfway up [m]")
  call end_case(fx, dG)
  ! The cell at (150,150) is 12.5 km and 37.5 km off rings of radius 37.5 km and 12.5 km, which is 25% and 75% of the
  ! footprint of 50 km, with depths of 662.5 m and 937.5 m (see above).
  call one_piece(fx, "user_topo_bb_cs3", "CIRC_SCURVE_RIDGE", "200.0, 150.0, 37.5, 50.0, 400.0", dG, D)
  call check_real(error, D(dG%isc+1,dG%jsc+1), 662.5, thr=1.0e-9, &
    more="basin builder CIRC_SCURVE_RIDGE: a quarter of the footprint off the ring [m]")
  call end_case(fx, dG)
  call one_piece(fx, "user_topo_bb_cs4", "CIRC_SCURVE_RIDGE", "200.0, 150.0, 12.5, 50.0, 400.0", dG, D)
  call check_real(error, D(dG%isc+1,dG%jsc+1), 937.5, thr=1.0e-9, &
    more="basin builder CIRC_SCURVE_RIDGE: three quarters of the footprint off the ring [m]")
  call end_case(fx, dG)
end subroutine test_bbuilder_ridges

!> When there is more than one piece, each cell takes the shallowest of the pieces.  Here an N-S ridge and an E-W coast
!! are combined, and an unknown function name is a fatal error that is not exercised here.
subroutine test_bbuilder_combine(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dyn_horgrid_type), pointer :: dG ! The horizontal grid
  real, allocatable :: D(:,:) ! The depth [Z ~> m]
  real :: want(4,3) ! The expected depths [m]

  call begin_case(fx, "user_topo_bb_two", [character(len=100) :: 'BBUILDER_N = 2', &
                  'BBUILDER_001_FUNC = "ns_conic_ridge"', 'BBUILDER_001_PARS = 150.0, 0.0, 300.0, 200.0, 400.0', &
                  'BBUILDER_002_FUNC = "EW_COAST"', 'BBUILDER_002_PARS = 150.0, 100.0, 300.0, 100.0, 200.0'], dG)
  allocate(D(dG%isd:dG%ied, dG%jsd:dG%jed), source=-1.0)
  call basin_builder_topography(D, dG, fx%PF, 1000.0)
  want(:,:) = 1000.0
  want(1,:) = 800.0 ; want(3,:) = 800.0 ; want(2,:) = 600.0 ! The ridge, from piece 1
  want(2:3,2) = 0.0 ! The coast of piece 2 is on y = 150 km between x = 100 and 300 km, so the cells at x = 150, 250 km
  want(1,2) = 200.0 ! 50 km west of the coast, so the shelf depth, which is below the ridge flank (800 m)
  want(4,2) = 200.0 ! 50 km east of the end of the coast
  call check_depths(error, D, dG, want, 1.0e-11, "basin builder two pieces")
  call end_case(fx, dG)
end subroutine test_bbuilder_combine

end module MOM_user_topography_tests
