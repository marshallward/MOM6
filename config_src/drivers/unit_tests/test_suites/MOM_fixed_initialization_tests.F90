! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the set-up of the fixed fields of the model grid in MOM_fixed_initialization, which selects the
!! topography, masks, face lengths and Coriolis parameter from the runtime parameters.
!!
!! Each test builds a dynamic horizontal grid on the index space of the shared 4 x 3 test grid from its own
!! parameters and checks the resulting fields, in MKS units, without changing the shared grid.
module MOM_fixed_initialization_tests

use MOM_dyn_horgrid, only : dyn_horgrid_type
use MOM_fixed_initialization, only : MOM_initialize_topography
use MOM_init_test_utils, only : build_dyn_grid, release_dyn_grid, write_h_file
use MOM_open_boundary, only : ocean_OBC_type
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use testdrive, only : error_type, new_unittest, unittest_type
use MOM_testdrive_utils, only : check, check_real, remove_file

implicit none ; private

public :: collect_tests

real, parameter :: pi = 4.0*atan(1.0) !< The ratio of the circumference of a circle to its diameter [nondim]

contains

!> Collect the tests of the fixed field set-up
subroutine collect_tests(testsuite)
  type(unittest_type), allocatable, intent(out) :: testsuite(:) !< The tests

  testsuite = [ &
      new_unittest("analytic topography choices", test_topography_choices), &
      new_unittest("Phillips topography", test_phillips), &
      new_unittest("maximum depth diagnosed from the topography", test_diagnosed_max_depth), &
      new_unittest("open boundaries set the masks", test_obc_masks), &
      new_unittest("debugging checksums do not change the fields", test_debug) &
      ]
end subroutine collect_tests

!> Each of the idealized topographies of the model gives depths between 0 and the maximum depth, with at least
!! some ocean, and the maximum depth of the grid is the parameter MAXIMUM_DEPTH.  The sloshing basin is flat, and the
!! seamount is symmetric in x with a minimum depth of (1-delta) of the maximum, as it has a Gaussian height of delta.
subroutine test_topography_choices(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(dyn_horgrid_type), pointer :: dG ! The grid that is being tested
  character(len=60) :: configs(9) ! The lines of parameters selecting each topography
  character(len=60) :: extra(9)   ! Extra parameters to use with each topography, or a harmless default
  real :: depth_m ! The depth of a cell [m]
  integer :: n, i, j, i0, j0, n_wet ! Indices and a count of wet cells

  configs = [character(len=60) :: 'TOPO_CONFIG = "sloshing"', 'TOPO_CONFIG = "seamount"', &
             'TOPO_CONFIG = "Phillips"', 'TOPO_CONFIG = "benchmark"', 'TOPO_CONFIG = "DOME2D"', &
             'TOPO_CONFIG = "dumbbell"', 'TOPO_CONFIG = "dense"', 'TOPO_CONFIG = "Neverworld"', &
             'TOPO_CONFIG = "Kelvin"']
  extra = [character(len=60) :: 'MINIMUM_DEPTH = 0.0', 'SEAMOUNT_DELTA = 0.4', 'PHILLIPS_HTOP = 300.0', &
           'MINIMUM_DEPTH = 0.0', 'MINIMUM_DEPTH = 0.0', 'DUMBBELL_FRACTION = 0.5', &
           'DENSE_WATER_DOMAIN_PARAMS = 0.3, 0.2, 0.1, 0.2, 0.2', 'NL_ROUGHNESS_AMP = 0.0', 'MINIMUM_DEPTH = 0.0']
  do n=1,size(configs)
    call test_fixture_init(fx, "topo_choice", [character(len=60) :: configs(n), extra(n), 'MAXIMUM_DEPTH = 1000.0'])
    call build_dyn_grid(fx, dG)
    i0 = dG%isc - 1 ; j0 = dG%jsc - 1
    n_wet = 0
    do j=dG%jsc,dG%jec ; do i=dG%isc,dG%iec
      depth_m = dG%bathyT(i,j)*fx%US%Z_to_m
      call check(error, (depth_m >= 0.0) .and. (depth_m <= 1000.0*(1.0 + 1.0e-12)), .true., &
                 more=trim(configs(n))//": depth within 0 to MAXIMUM_DEPTH")
      if (dG%mask2dT(i,j) > 0.0) n_wet = n_wet + 1
    enddo ; enddo
    call check(error, n_wet > 0, .true., more=trim(configs(n))//": some ocean cells")
    call check_real(error, dG%max_depth*fx%US%Z_to_m, 1000.0, more=trim(configs(n))//": maximum depth", thr=1.0e-12, &
                    rel=.true.)
    if (n == 1) then
      do j=dG%jsc,dG%jec ; do i=dG%isc,dG%iec
        call check_real(error, dG%bathyT(i,j)*fx%US%Z_to_m, 1000.0, more="sloshing topography is flat", &
                        thr=1.0e-12, rel=.true.)
      enddo ; enddo
    elseif (n == 6) then
      ! The dumbbell is either land or the maximum depth.
      do j=dG%jsc,dG%jec ; do i=dG%isc,dG%iec
        call check(error, (dG%bathyT(i,j) == 0.0) .or. (abs(dG%bathyT(i,j)*fx%US%Z_to_m - 1000.0) < 1.0e-9), .true., &
                   more="dumbbell depth is 0 or the maximum depth")
      enddo ; enddo
    elseif (n == 2) then
      do j=1,3
        call check_real(error, dG%bathyT(i0+1,j0+j), dG%bathyT(i0+4,j0+j), more="seamount symmetry in x", &
                        thr=1.0e-12*dG%bathyT(i0+1,j0+j))
      enddo
      call check(error, minval(dG%bathyT(dG%isc:dG%iec,dG%jsc:dG%jec))*fx%US%Z_to_m >= 600.0*(1.0 - 1.0e-12), .true., &
                 more="seamount is no higher than delta times the maximum depth")
    endif
    call release_dyn_grid(dG)
    call test_fixture_end(fx)
  enddo
end subroutine test_topography_choices

!> The Phillips topography is the maximum depth minus the height of two ridges.  On the default grid, 400 km by 300 km
!! with cells at x = 50, 150, 250 and 350 km and y = 50, 150 and 250 km, the first ridge spans x from 40 to 140 km
!! and has a height of Htop sin^2(pi (x - 40)/100), reduced in y from 105 to 255 km by 1 - sin^2(pi (y - 105)/150), and
!! the second ridge, from x = 173.2 to 323.2 km and y = 105 to 255 km, has a height of
!! (2/3) Htop sin^2(pi (x - 173.2)/150) sin^2(pi (y - 105)/150).
subroutine test_phillips(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(dyn_horgrid_type), pointer :: dG ! The grid that is being tested
  real :: x, y ! The coordinates of a cell [km]
  real :: height ! The expected height of the topography above the maximum depth [m]
  integer :: i, j, i0, j0 ! Indices

  call test_fixture_init(fx, "topo_phillips", [character(len=60) :: 'TOPO_CONFIG = "Phillips"', &
                         'PHILLIPS_HTOP = 300.0', 'MAXIMUM_DEPTH = 1000.0'])
  call build_dyn_grid(fx, dG)
  i0 = dG%isc - 1 ; j0 = dG%jsc - 1
  do j=1,3 ; do i=1,4
    x = 100.0*(real(i) - 0.5) ; y = 100.0*(real(j) - 0.5)
    height = 0.0
    if ((x > 40.0) .and. (x < 140.0)) then
      height = 300.0*sin(pi*(x - 40.0)/100.0)**2
      if ((y > 105.0) .and. (y < 255.0)) height = height*(1.0 - sin(pi*(y - 105.0)/150.0)**2)
    elseif ((x > 173.2) .and. (x < 323.2) .and. (y > 105.0) .and. (y < 255.0)) then
      height = (2.0/3.0)*300.0*sin(pi*(x - 173.2)/150.0)**2 * sin(pi*(y - 105.0)/150.0)**2
    endif
    call check_real(error, dG%bathyT(i0+i,j0+j)*fx%US%Z_to_m, 1000.0 - height, more="Phillips depth", thr=1.0e-9, &
                    rel=.true.)
  enddo ; enddo
  call release_dyn_grid(dG)
  call test_fixture_end(fx)
end subroutine test_phillips

!> If MAXIMUM_DEPTH is not set, it is diagnosed as the deepest depth in the topography that is read from a file,
!! and the topography is not limited by it
subroutine test_diagnosed_max_depth(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(dyn_horgrid_type), pointer :: dG ! The grid that is being tested
  real :: depth(4,3) ! The depths in the file [m]
  integer :: i, j, i0, j0 ! Indices

  do j=1,3 ; do i=1,4 ; depth(i,j) = 100.0*real(i) + 10.0*real(j) ; enddo ; enddo
  depth(2,3) = 5000.0
  call remove_file("fixed_init_topog.nc")
  call write_h_file("fixed_init_topog.nc", "depth", depth)
  call test_fixture_init(fx, "fixed_diag_max", [character(len=60) :: 'TOPO_CONFIG = "file"', &
                         'TOPO_FILE = "fixed_init_topog.nc"', 'MAXIMUM_DEPTH = -1.0e9'])
  call build_dyn_grid(fx, dG)
  i0 = dG%isc - 1 ; j0 = dG%jsc - 1
  call check_real(error, dG%max_depth*fx%US%Z_to_m, 5000.0, more="diagnosed maximum depth", thr=1.0e-12, rel=.true.)
  do j=1,3 ; do i=1,4
    call check_real(error, dG%bathyT(i0+i,j0+j)*fx%US%Z_to_m, depth(i,j), more="depth is not limited", thr=1.0e-12, &
                    rel=.true.)
  enddo ; enddo
  call release_dyn_grid(dG)
  call test_fixture_end(fx)
  call remove_file("fixed_init_topog.nc")
end subroutine test_diagnosed_max_depth

!> An open boundary on a face lets flow through it even if the cell beyond it is land, so masks at faces with open
!! boundaries follow the interior cell.  Here an eastern boundary at the east of a land cell does so, and the
!! outcome is the same with and without the projection of the topography outward across the boundary.
subroutine test_obc_masks(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(dyn_horgrid_type), pointer :: dG ! The grid that is being tested
  type(ocean_OBC_type), pointer :: OBC => NULL() ! The open boundary structure
  real :: depth(4,3) ! The depths in the file [m]
  character(len=40) :: bug_line ! The setting of OBC_PROJECTION_BUG
  integer :: n, j, i0, j0 ! Indices

  depth(:,:) = 1000.0 ; depth(4,2) = 0.0
  call remove_file("fixed_init_obc_topog.nc")
  call write_h_file("fixed_init_obc_topog.nc", "depth", depth)
  do n=1,2
    bug_line = 'OBC_PROJECTION_BUG = False'
    if (n == 2) bug_line = 'OBC_PROJECTION_BUG = True'
    call test_fixture_init(fx, "fixed_obc", [character(len=60) :: 'TOPO_CONFIG = "file"', &
                           'TOPO_FILE = "fixed_init_obc_topog.nc"', 'MAXIMUM_DEPTH = 1000.0', bug_line, &
                           'REENTRANT_X = False', 'OBC_NUMBER_OF_SEGMENTS = 1', &
                           'OBC_SEGMENT_001 = "I=N,J=0:N,FLATHER"'])
    call build_dyn_grid(fx, dG, OBC=OBC)
    i0 = dG%isc - 1 ; j0 = dG%jsc - 1
    call check(error, associated(OBC), .true., more="open boundaries were set up")
    ! The eastern boundary is at the eastern face of column 4, where the face is on the edge of the domain.
    do j=1,3
      call check_real(error, dG%mask2dCu(i0+4,j0+j), dG%mask2dT(i0+4,j0+j), more="eastern boundary u-face mask", &
                      thr=0.0)
      ! The boundary is open on faces of ocean cells, with a positive direction for an eastern boundary, and
      ! is removed from the face of the land cell.
      if (j == 2) then
        call check(error, OBC%segnum_u(i0+4,j0+j), 0, more="no open boundary on the face of a land cell")
      else
        call check(error, OBC%segnum_u(i0+4,j0+j) > 0, .true., more="eastern boundary faces have a positive direction")
      endif
    enddo
    call check_real(error, dG%mask2dT(i0+4,j0+2), 0.0, more="land cell next to the boundary", thr=0.0)
    call check_real(error, dG%mask2dCu(i0+3,j0+2), 0.0, more="face between the ocean and land cells", thr=0.0)
    call release_dyn_grid(dG)
    call test_fixture_end(fx)
  enddo
  call remove_file("fixed_init_obc_topog.nc")
end subroutine test_obc_masks

!> The DEBUG option only writes checksums, so the fields are the same as without it
subroutine test_debug(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx, fxd ! The model setups, without and with debugging
  type(dyn_horgrid_type), pointer :: dG, dGd ! The grids without and with debugging
  integer :: i, j ! Indices

  call test_fixture_init(fx, "fixed_nodebug", [character(len=60) :: 'TOPO_CONFIG = "halfpipe"'])
  call test_fixture_init(fxd, "fixed_debug", [character(len=60) :: 'TOPO_CONFIG = "halfpipe"', 'DEBUG = True'])
  call build_dyn_grid(fx, dG)
  call build_dyn_grid(fxd, dGd)
  do j=dG%jsc,dG%jec ; do i=dG%isc,dG%iec
    call check_real(error, dGd%bathyT(i,j), dG%bathyT(i,j), more="depth with debugging", thr=0.0)
    call check_real(error, dGd%CoriolisBu(i,j), dG%CoriolisBu(i,j), more="Coriolis parameter with debugging", thr=0.0)
    call check_real(error, dGd%mask2dBu(i,j), dG%mask2dBu(i,j), more="vertex mask with debugging", thr=0.0)
  enddo ; enddo
  call release_dyn_grid(dG) ; call release_dyn_grid(dGd)
  call test_fixture_end(fx) ; call test_fixture_end(fxd)
end subroutine test_debug

end module MOM_fixed_initialization_tests
