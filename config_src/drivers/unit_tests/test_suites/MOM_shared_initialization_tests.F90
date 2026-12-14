! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the initialization of topography, the Coriolis parameter, grid rotation angles and open face lengths
!! in MOM_shared_initialization.
!!
!! Each test sets its parameters, builds a dynamic horizontal grid on the index space of the shared 4 x 3 test grid
!! as the model does at startup, and then calls the routine under test, so the shared grid is not changed.
!! Expected values are derived from the closed-form expressions for the analytic topographies and the Coriolis
!! parameter, and from simple properties such as symmetry and linearity, and are compared in MKS units so that the
!! tests also show that the results do not depend on the internal unit scaling.  Input files are written by the tests
!! in the working directory.
module MOM_shared_initialization_tests

use MOM_dyn_horgrid, only : dyn_horgrid_type
use MOM_init_test_utils, only : build_dyn_grid, release_dyn_grid, nc_check, write_h_file
use MOM_shared_initialization, only : MOM_initialize_rotation, MOM_calculate_grad_Coriolis
use MOM_shared_initialization, only : initialize_topography_from_file
use MOM_shared_initialization, only : initialize_topography_named, limit_topography, diagnoseMaximumDepth
use MOM_shared_initialization, only : set_rotation_planetary, set_rotation_beta_plane, initialize_grid_rotation_angle
use MOM_shared_initialization, only : reset_face_lengths_list
use MOM_shared_initialization, only : read_face_length_list, set_velocity_depth_max, set_velocity_depth_min
use MOM_shared_initialization, only : compute_global_grid_integrals, write_ocean_geometry_file
use MOM_io, only : MOM_read_data, file_exists, CORNER, EAST_FACE
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use netcdf, only : nf90_create, nf90_def_dim, nf90_def_var, nf90_put_att, nf90_put_var, nf90_enddef, nf90_close
use netcdf, only : NF90_CLOBBER, NF90_DOUBLE, NF90_INT
use testdrive, only : error_type, new_unittest, unittest_type
use MOM_testdrive_utils, only : check, check_real, check_real_array, remove_file

implicit none ; private

public :: collect_tests

real, parameter :: pi = 4.0*atan(1.0) !< The ratio of the circumference of a circle to its diameter [nondim]
real, parameter :: deg = pi / 180.0 !< The conversion from degrees to radians [radian degree-1]
real, parameter :: tight = 1.0e-12 !< The relative tolerance for expressions that are evaluated directly [nondim]

contains

!> Collect the tests of the shared initialization routines
subroutine collect_tests(testsuite)
  type(unittest_type), allocatable, intent(out) :: testsuite(:) !< The tests

  testsuite = [ &
      new_unittest("named topographies", test_topography_named), &
      new_unittest("topography limits", test_limit_topography), &
      new_unittest("diagnosed maximum depth", test_diagnose_max_depth), &
      new_unittest("topography from a file with edits", test_topography_file), &
      new_unittest("Coriolis parameter on a sphere", test_rotation_planetary), &
      new_unittest("beta-plane and f-plane Coriolis parameter", test_rotation_beta), &
      new_unittest("grid rotation angle", test_grid_rotation), &
      new_unittest("face lengths from a list", test_face_lengths_list), &
      new_unittest("face lengths for named straits", test_face_lengths_named), &
      new_unittest("face lengths that are not well formed", test_face_lengths_warnings), &
      new_unittest("face lengths for each named strait", test_face_lengths_straits), &
      new_unittest("geometry file, face lengths and depths from files", test_geometry_file), &
      new_unittest("velocity-point depths", test_velocity_depth), &
      new_unittest("global grid integrals", test_global_integrals) &
      ]
end subroutine collect_tests

!> Write a list of topography edits for a grid with 4 x 3 cells
subroutine write_edits_file(filename, i_edit, j_edit, z_edit)
  character(len=*), intent(in) :: filename !< The name of the file
  integer,          intent(in) :: i_edit(:) !< The zero-based global i-indices of the cells to change
  integer,          intent(in) :: j_edit(:) !< The zero-based global j-indices of the cells to change
  real,             intent(in) :: z_edit(:) !< The new depths of those cells [m]
  ! Local variables
  integer :: ncid, dim_n, var_ni, var_nj, var_i, var_j, var_z ! NetCDF identifiers

  call nc_check(nf90_create(filename, NF90_CLOBBER, ncid))
  call nc_check(nf90_def_dim(ncid, "nEdits", size(z_edit), dim_n))
  call nc_check(nf90_def_var(ncid, "ni", NF90_INT, var_ni))
  call nc_check(nf90_def_var(ncid, "nj", NF90_INT, var_nj))
  call nc_check(nf90_def_var(ncid, "iEdit", NF90_INT, [dim_n], var_i))
  call nc_check(nf90_def_var(ncid, "jEdit", NF90_INT, [dim_n], var_j))
  call nc_check(nf90_def_var(ncid, "zEdit", NF90_DOUBLE, [dim_n], var_z))
  call nc_check(nf90_enddef(ncid))
  call nc_check(nf90_put_var(ncid, var_ni, 4)) ; call nc_check(nf90_put_var(ncid, var_nj, 3))
  call nc_check(nf90_put_var(ncid, var_i, i_edit)) ; call nc_check(nf90_put_var(ncid, var_j, j_edit))
  call nc_check(nf90_put_var(ncid, var_z, z_edit))
  call nc_check(nf90_close(ncid))
end subroutine write_edits_file

!> The named topographies on a 4 x 3 spherical grid from 30S to 30N.  The halfpipe is Dedge + (Dmax - Dedge) |sin|
!! of the fractional distance across the domain, so it is uniform in x, symmetric about the middle row and reaches
!! the maximum depth there; the bowl is symmetric in x and y; the spoon is symmetric in x and deepest at its
!! southern wall.  All are evaluated here from their closed-form expressions, and are limited by the depth range.
subroutine test_topography_named(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(dyn_horgrid_type), pointer :: dG ! The grid that is being tested
  real, allocatable :: D(:,:) ! The bottom depth [Z ~> m]
  real :: Dmax, Dedge ! The maximum depth and the edge depth [m]
  real :: expdecay ! The decay scale of the slopes [m]
  real :: D0 ! The depth scale of the analytic shape [m]
  real :: ex ! The exponent coefficient, 1/decay scale in units of degrees of latitude [degrees-1]
  real :: lon, lat, expected ! The coordinates of a cell [degrees], and its expected depth [m]
  real :: ydist ! The fractional distance across the domain from the south [nondim]
  character(len=10) :: names(4) ! The names of the topographies
  integer :: n, i, j, i0, j0 ! Indices

  names = [character(len=10) :: "flat", "spoon", "bowl", "halfpipe"]
  Dmax = 4000.0 ; Dedge = 100.0 ; expdecay = 4.0e5
  do n=1,4
    call test_fixture_init(fx, "topo_named", [character(len=60) :: 'GRID_CONFIG = "spherical"', &
                           'AXIS_UNITS = "degrees"', 'SOUTHLAT = -30.0', 'LENLAT = 60.0', 'WESTLON = 10.0', &
                           'LENLON = 40.0', 'MAXIMUM_DEPTH = 4000.0', 'ROTATION = "2omegasinlat"', &
                           'RAD_EARTH = 6.378e6'])
    call build_dyn_grid(fx, dG)
    allocate(D(dG%isd:dG%ied, dG%jsd:dG%jed), source=-1.0)
    call initialize_topography_named(D, dG, fx%PF, trim(names(n)), Dmax*fx%US%m_to_Z, fx%US)

    D0 = (Dmax - Dedge) / (1.0 - exp(-0.5*60.0*6.378e6*pi/(180.0*expdecay)))**2
    ex = 6.378e6*pi / (180.0*expdecay)
    i0 = dG%isc - 1 ; j0 = dG%jsc - 1
    do j=1,3 ; do i=1,4
      lon = 10.0 + 10.0*(real(i) - 0.5) ; lat = -30.0 + 20.0*(real(j) - 0.5)
      ydist = (lat + 30.0) / 60.0
      select case (n)
        case (1) ; expected = Dmax
        case (2) ; expected = Dedge + D0 * sin(pi*(lon - 10.0)/40.0) * (1.0 - exp((lat - 30.0)*ex))
        case (3) ; expected = Dedge + D0 * sin(pi*(lon - 10.0)/40.0) * (1.0 - exp(-(lat + 30.0)*ex)) * &
                              (1.0 - exp((lat - 30.0)*ex))
        case default ; expected = Dedge + (Dmax - Dedge) * abs(sin(pi*ydist))
      end select
      call check_real(error, D(i0+i,j0+j)*fx%US%Z_to_m, expected, more=trim(names(n))//": depth", thr=1.0e-9, &
                      rel=.true.)
    enddo ; enddo
    do j=1,3 ; do i=1,4
      call check(error, (D(i0+i,j0+j)*fx%US%Z_to_m <= Dmax*(1.0 + 1.0e-12)) .and. &
                 (D(i0+i,j0+j)*fx%US%Z_to_m >= Dedge*(1.0 - 1.0e-12)), .true., more=trim(names(n))//": depth range")
    enddo ; enddo
    do j=1,3
      call check_real(error, D(i0+1,j0+j), D(i0+4,j0+j), more=trim(names(n))//": east-west symmetry", &
                      thr=1.0e-9*D(i0+1,j0+j))
      call check_real(error, D(i0+2,j0+j), D(i0+3,j0+j), more=trim(names(n))//": east-west symmetry inside", &
                      thr=1.0e-9*D(i0+2,j0+j))
    enddo
    select case (n)
      case (1)
        call check_real(error, minval(D(dG%isc:dG%iec,dG%jsc:dG%jec)), Dmax*fx%US%m_to_Z, more="flat bottom", &
                        thr=0.0)
      case (2)
        call check(error, (D(i0+2,j0+1) > D(i0+2,j0+2)) .and. (D(i0+2,j0+2) > D(i0+2,j0+3)), .true., &
                   more="spoon is deepest at its southern wall")
      case (3)
        call check_real(error, D(i0+2,j0+1), D(i0+2,j0+3), more="bowl north-south symmetry", &
                        thr=1.0e-9*D(i0+2,j0+1))
      case (4)
        call check_real(error, D(i0+2,j0+2)*fx%US%Z_to_m, Dmax, more="halfpipe depth in the middle row", &
                        thr=1.0e-12, rel=.true.)
        call check_real(error, D(i0+3,j0+1)*fx%US%Z_to_m, Dedge + 0.5*(Dmax - Dedge), &
                        more="halfpipe depth at 1/6 of the domain", thr=1.0e-12, rel=.true.)
        call check_real(error, D(i0+1,j0+1), D(i0+4,j0+3), more="halfpipe uniform in x and symmetric in y", &
                        thr=1.0e-12*D(i0+1,j0+1))
    end select
    deallocate(D)
    call release_dyn_grid(dG)
    call test_fixture_end(fx)
  enddo

  ! A minimum depth above the halfpipe edge depths replaces the shallow rows by half of the minimum depth, and
  ! a smaller maximum depth than the analytic value caps the depth.
  call test_fixture_init(fx, "topo_named_min", [character(len=60) :: 'GRID_CONFIG = "spherical"', &
                         'AXIS_UNITS = "degrees"', 'SOUTHLAT = -30.0', 'LENLAT = 60.0', 'WESTLON = 10.0', &
                         'LENLON = 40.0', 'MINIMUM_DEPTH = 3000.0', 'EDGE_DEPTH = 500.0', 'ROTATION = "2omegasinlat"', &
                         'MAXIMUM_DEPTH = 4000.0'])
  call build_dyn_grid(fx, dG)
  allocate(D(dG%isd:dG%ied, dG%jsd:dG%jed), source=-1.0)
  call initialize_topography_named(D, dG, fx%PF, "halfpipe", 4000.0*fx%US%m_to_Z, fx%US)
  ! The rows at 1/6 and 5/6 have 500 + 3500/2 = 2250 m, which is below 3000 m, so they are set to 1500 m.
  call check_real(error, D(dG%isc,dG%jsc)*fx%US%Z_to_m, 1500.0, more="depth below the minimum is halved", &
                  thr=1.0e-12, rel=.true.)
  call check_real(error, D(dG%isc,dG%jec)*fx%US%Z_to_m, 1500.0, more="depth below the minimum is halved, north", &
                  thr=1.0e-12, rel=.true.)
  call check_real(error, D(dG%isc,dG%jsc+1)*fx%US%Z_to_m, 4000.0, more="depth above the minimum is kept", &
                  thr=1.0e-12, rel=.true.)
  deallocate(D)
  call release_dyn_grid(dG)
  call test_fixture_end(fx)
end subroutine test_topography_named

!> The limits keep ocean depths between the minimum and maximum depths.  When MASKING_DEPTH is not set the depth
!! is limited to between half the minimum depth and the maximum depth; when it is set, depths that are not deeper
!! than the shallower of the masking and minimum depths are set to that depth (they are land), and the other
!! depths are limited to between the minimum and maximum depths.
subroutine test_limit_topography(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(dyn_horgrid_type), pointer :: dG ! The grid that is being tested
  real, allocatable :: D(:,:) ! The bottom depth [Z ~> m]
  real :: given(5)    ! The depths given to the limiting routine [m]
  real :: expected(5) ! The depths that are expected after limiting [m]
  character(len=40) :: label ! A description of the case
  integer :: n, k ! Loop indices

  given = [-20.0, 3.0, 7.0, 50.0, 9000.0]
  do n=1,2
    if (n == 1) then
      call test_fixture_init(fx, "limit_old", [character(len=60) :: 'MINIMUM_DEPTH = 10.0'])
      ! Without MASKING_DEPTH, the depths are limited to between 0.5*MINIMUM_DEPTH and the maximum depth.
      expected = [5.0, 5.0, 7.0, 50.0, 4000.0]
    else
      call test_fixture_init(fx, "limit_new", [character(len=60) :: 'MINIMUM_DEPTH = 10.0', 'MASKING_DEPTH = 5.0'])
      ! With MASKING_DEPTH of 5 m, depths of 5 m or less are land and are set to 5 m, and the deeper depths
      ! between 5 m and the minimum depth of 10 m are raised to 10 m.
      expected = [5.0, 5.0, 10.0, 50.0, 4000.0]
    endif
    call build_dyn_grid(fx, dG)
    allocate(D(dG%isd:dG%ied, dG%jsd:dG%jed))
    do k=1,5
      D(:,:) = given(k)*fx%US%m_to_Z
      call limit_topography(D, dG, fx%PF, 4000.0*fx%US%m_to_Z, fx%US)
      write(label, '("case ",i0,", given depth ",f0.1)') n, given(k)
      call check_real(error, D(dG%isc,dG%jsc)*fx%US%Z_to_m, expected(k), thr=1.0e-12, rel=.true., &
                      more="limited depth, "//trim(label))
      call check_real(error, D(dG%isd,dG%jsd)*fx%US%Z_to_m, expected(k), thr=1.0e-12, rel=.true., &
                      more="limited depth in the halo, "//trim(label))
    enddo
    deallocate(D)
    call release_dyn_grid(dG)
    call test_fixture_end(fx)
  enddo
end subroutine test_limit_topography

!> The maximum depth is found in the computational domain only, so a deeper point in the halo is ignored
subroutine test_diagnose_max_depth(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(dyn_horgrid_type), pointer :: dG ! The grid that is being tested
  real, allocatable :: D(:,:) ! The bottom depth [m]

  call test_fixture_init(fx, "diag_max_depth")
  call build_dyn_grid(fx, dG)
  allocate(D(dG%isd:dG%ied, dG%jsd:dG%jed), source=100.0)
  D(dG%isc+1,dG%jsc+2) = 2500.0 ; D(dG%isc+2,dG%jsc) = 1700.0 ; D(dG%isd,dG%jsd) = 9999.0
  call check_real(error, diagnoseMaximumDepth(D, dG), 2500.0, more="maximum depth is the deepest interior point", &
                  thr=0.0)
  D(:,:) = -5.0
  call check_real(error, diagnoseMaximumDepth(D, dG), -5.0, more="maximum depth of a uniform negative depth", thr=0.0)
  deallocate(D)
  call release_dyn_grid(dG)
  call test_fixture_end(fx)
end subroutine test_diagnose_max_depth

!> Depths read from a file are placed at the cells of the global grid, and a list of edits then replaces some of
!! them, with negative values (heights) converted to depths.  An edit to the masking depth is an error unless the
!! land mask is allowed to change.  The depths are limited by MAXIMUM_DEPTH when the grid is set up by the model.
subroutine test_topography_file(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(dyn_horgrid_type), pointer :: dG ! The grid that is being tested
  real, allocatable :: D(:,:) ! The bottom depth [Z ~> m]
  real :: depth(4,3) ! The depths in the file [m]
  real :: expected(4,3) ! The depths that are expected after the edits [m]
  integer :: n, i, j, i0, j0 ! Indices

  do j=1,3 ; do i=1,4 ; depth(i,j) = 100.0*real(i) + 10.0*real(j) ; enddo ; enddo
  call write_h_file("test_topog.nc", "depth", depth)
  call write_edits_file("test_edits.nc", [1, 3], [1, 2], [555.0, -777.0])
  call write_edits_file("test_edits_zero.nc", [0], [1], [0.0])

  do n=1,3
    select case (n)
      case (1)
        call test_fixture_init(fx, "topo_file", [character(len=60) :: 'TOPO_CONFIG = "file"', &
                               'TOPO_FILE = "test_topog.nc"', 'MAXIMUM_DEPTH = 350.0'])
      case (2)
        call test_fixture_init(fx, "topo_file_edit", [character(len=60) :: 'TOPO_CONFIG = "file"', &
                               'TOPO_FILE = "test_topog.nc"', 'TOPO_EDITS_FILE = "test_edits.nc"', &
                               'MAXIMUM_DEPTH = 1000.0'])
      case default
        call test_fixture_init(fx, "topo_file_zero", [character(len=60) :: 'TOPO_CONFIG = "file"', &
                               'TOPO_FILE = "test_topog.nc"', 'TOPO_EDITS_FILE = "test_edits_zero.nc"', &
                               'ALLOW_LANDMASK_CHANGES = True', 'MAXIMUM_DEPTH = 1000.0'])
    end select
    call build_dyn_grid(fx, dG)
    i0 = dG%isc - 1 ; j0 = dG%jsc - 1
    expected(:,:) = depth(:,:)
    if (n == 1) expected = min(expected, 350.0)
    if (n == 2) then ; expected(2,2) = 555.0 ; expected(4,3) = 777.0 ; endif
    if (n == 3) expected(1,2) = 0.0
    do j=1,3 ; do i=1,4
      call check_real(error, dG%bathyT(i0+i,j0+j)*fx%US%Z_to_m, expected(i,j), thr=1.0e-12, rel=.true., &
                      more="depth after reading the file")
    enddo ; enddo
    if (n == 3) then
      call check_real(error, dG%mask2dT(i0+1,j0+2), 0.0, more="an edit to zero depth changes the land mask", thr=0.0)
      call check_real(error, dG%mask2dT(i0+2,j0+2), 1.0, more="other cells stay ocean", thr=0.0)
    endif
    if (n == 1) then
      call check_real(error, dG%max_depth*fx%US%Z_to_m, 350.0, more="maximum depth", thr=1.0e-12, rel=.true.)
      ! The routine called directly does not apply the depth limits.
      allocate(D(dG%isd:dG%ied, dG%jsd:dG%jed))
      call initialize_topography_from_file(D, dG, fx%PF, fx%US)
      call check_real(error, D(i0+4,j0+3)*fx%US%Z_to_m, 430.0, more="direct read is not limited", thr=1.0e-12, &
                      rel=.true.)
      call check_real(error, D(dG%isc,dG%jsc)*fx%US%Z_to_m, 110.0, more="direct read of the first cell", &
                      thr=1.0e-12, rel=.true.)
      deallocate(D)
    endif
    call release_dyn_grid(dG)
    call test_fixture_end(fx)
  enddo
end subroutine test_topography_file

!> The Coriolis parameter on a sphere is 2 Omega sin(latitude), which is odd about the equator
subroutine test_rotation_planetary(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(dyn_horgrid_type), pointer :: dG ! The grid that is being tested
  real, allocatable :: f(:,:) ! The Coriolis parameter [T-1 ~> s-1]
  real :: omega ! The rotation rate of the planet [s-1]
  integer :: n, i, j ! Indices

  do n=1,2
    omega = 7.2921e-5
    if (n == 1) then
      call test_fixture_init(fx, "rot_planetary", [character(len=60) :: 'GRID_CONFIG = "spherical"', &
                             'AXIS_UNITS = "degrees"', 'SOUTHLAT = -30.0', 'LENLAT = 60.0', 'WESTLON = 10.0', &
                             'LENLON = 40.0', 'ROTATION = "2omegasinlat"'])
    else
      omega = 5.0e-5
      call test_fixture_init(fx, "rot_planetary2", [character(len=60) :: 'GRID_CONFIG = "spherical"', &
                             'AXIS_UNITS = "degrees"', 'SOUTHLAT = 20.0', 'LENLAT = 60.0', 'WESTLON = 10.0', &
                             'LENLON = 40.0', 'ROTATION = "2omegasinlat"', 'OMEGA = 5.0e-5'])
    endif
    call build_dyn_grid(fx, dG)
    allocate(f(dG%IsdB:dG%IedB, dG%JsdB:dG%JedB), source=0.0)
    call set_rotation_planetary(f, dG, fx%PF, fx%US)
    do j=dG%jsc-1,dG%jec ; do i=dG%isc-1,dG%iec
      call check_real(error, f(i,j)*fx%US%s_to_T, 2.0*omega*sin(dG%geoLatBu(i,j)*deg), &
                      more="2 Omega sin(lat) from set_rotation_planetary", thr=1.0e-12*omega)
      call check_real(error, dG%CoriolisBu(i,j), f(i,j), more="Coriolis parameter set up by MOM_initialize_fixed", &
                      thr=1.0e-12*abs(f(i,j)))
      call check_real(error, dG%Coriolis2Bu(i,j), f(i,j)**2, more="square of the Coriolis parameter", &
                      thr=1.0e-12*f(i,j)**2)
    enddo ; enddo
    if (n == 1) then
      ! The domain is symmetric about the equator, whose corner latitudes are -30, -10, 10 and 30 degrees.
      do i=dG%isc,dG%iec
        call check_real(error, f(i,dG%jsc-1), -f(i,dG%jec), more="f is odd about the equator", &
                        thr=1.0e-12*abs(f(i,dG%jec)))
        call check_real(error, f(i,dG%jsc), -f(i,dG%jsc+1), more="f is odd about the equator, inner corners", &
                        thr=1.0e-12*abs(f(i,dG%jsc)))
      enddo
    endif
    ! The gradient of f points to the north, with the gradient of f in the y-direction equal to the difference of
    ! the mean values of f on the northern and southern edges of the cell divided by the cell height.
    call check_real(error, dG%dF_dx(dG%isc,dG%jsc), 0.0, more="f does not vary in x", thr=1.0e-30)
    call check_real(error, dG%dF_dy(dG%isc,dG%jsc)*dG%dyT(dG%isc,dG%jsc)*fx%US%s_to_T, &
                    0.5*((f(dG%isc,dG%jsc) + f(dG%isc-1,dG%jsc)) - (f(dG%isc,dG%jsc-1) + f(dG%isc-1,dG%jsc-1)))* &
                    fx%US%s_to_T, more="grad f times the cell height is the change of f across the cell", &
                    thr=1.0e-9*omega)
    deallocate(f)
    call release_dyn_grid(dG)
    call test_fixture_end(fx)
  enddo
end subroutine test_rotation_planetary

!> On a beta-plane f = f0 + beta (y - y0), which is linear in y and independent of x, where y is converted to m
!! from the axis units (km, m or degrees of latitude on a sphere of radius R); an f-plane has beta = 0.  The
!! gradient of f is then beta in y and 0 in x.
subroutine test_rotation_beta(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(dyn_horgrid_type), pointer :: dG ! The grid that is being tested
  real, allocatable :: f(:,:) ! The Coriolis parameter [T-1 ~> s-1]
  real :: f0, beta, yref, y_to_m ! The reference f [s-1], beta [m-1 s-1], reference y [axis units], axis unit [m]
  real :: y ! The y-coordinate of a point in the axis units [units]
  integer :: n, i, j ! Indices

  do n=1,4
    select case (n)
      case (1) ! km axis
        call test_fixture_init(fx, "beta_km", [character(len=60) :: 'ROTATION = "betaplane"', 'F_0 = 1.0e-4', &
                               'BETA = 2.0e-11', 'BETA_LAT_REF = 150.0', 'AXIS_UNITS = "k"'])
        f0 = 1.0e-4 ; beta = 2.0e-11 ; yref = 150.0 ; y_to_m = 1000.0
      case (2) ! m axis
        call test_fixture_init(fx, "beta_m", [character(len=60) :: 'ROTATION = "beta"', 'F_0 = 3.0e-5', &
                               'BETA = 1.5e-11', 'BETA_LAT_REF = 5000.0', 'AXIS_UNITS = "m"', 'LENLON = 2.0e4', &
                               'LENLAT = 3.0e4', 'SOUTHLAT = 0.0'])
        f0 = 3.0e-5 ; beta = 1.5e-11 ; yref = 5000.0 ; y_to_m = 1.0
      case (3) ! degrees axis
        call test_fixture_init(fx, "beta_deg", [character(len=60) :: 'GRID_CONFIG = "spherical"', &
                               'ROTATION = "beta"', 'F_0 = 0.0', 'BETA = 2.0e-11', 'BETA_LAT_REF = 0.0', &
                               'AXIS_UNITS = "degrees"', 'SOUTHLAT = -30.0', 'LENLAT = 60.0', 'LENLON = 40.0', &
                               'RAD_EARTH = 6.0e6'])
        f0 = 0.0 ; beta = 2.0e-11 ; yref = 0.0 ; y_to_m = pi*6.0e6/180.0
      case default ! f-plane
        call test_fixture_init(fx, "fplane", [character(len=60) :: 'ROTATION = "beta"', 'F_0 = 7.0e-5', &
                               'BETA = 0.0', 'AXIS_UNITS = "k"'])
        f0 = 7.0e-5 ; beta = 0.0 ; yref = 0.0 ; y_to_m = 1000.0
    end select
    call build_dyn_grid(fx, dG)
    allocate(f(dG%IsdB:dG%IedB, dG%JsdB:dG%JedB), source=0.0)
    call set_rotation_beta_plane(f, dG, fx%PF, fx%US)
    do j=dG%jsc-1,dG%jec ; do i=dG%isc-1,dG%iec
      y = dG%geoLatBu(i,j)
      call check_real(error, f(i,j)*fx%US%s_to_T, f0 + beta*(y - yref)*y_to_m, thr=1.0e-9*(abs(f0) + 1.0e-5), &
                      more="beta-plane f at a corner point")
      call check_real(error, f(i,j), f(dG%isc,j), more="beta-plane f is uniform in x", thr=1.0e-14*abs(f(i,j)) + 1e-300)
      call check_real(error, dG%CoriolisBu(i,j), f(i,j), more="Coriolis parameter set up by MOM_initialize_fixed", &
                      thr=1.0e-12*abs(f(i,j)) + 1e-300)
    enddo ; enddo
    do j=dG%jsc,dG%jec ; do i=dG%isc,dG%iec
      call check_real(error, dG%dF_dy(i,j)*fx%US%m_to_L*fx%US%s_to_T, beta, more="df/dy is beta", &
                      thr=1.0e-8*abs(beta) + 1e-30)
      call check_real(error, dG%dF_dx(i,j), 0.0, more="df/dx is 0", thr=1e-30)
    enddo ; enddo
    deallocate(f)
    call release_dyn_grid(dG)
    call test_fixture_end(fx)
  enddo

  ! The dispatching routine gives the beta-plane for "beta" and the planetary value for "2omegasinlat".
  call test_fixture_init(fx, "rot_dispatch", [character(len=60) :: 'ROTATION = "beta"', 'F_0 = 2.0e-4', &
                         'BETA = 0.0', 'AXIS_UNITS = "k"'])
  call build_dyn_grid(fx, dG)
  allocate(f(dG%IsdB:dG%IedB, dG%JsdB:dG%JedB), source=0.0)
  call MOM_initialize_rotation(f, dG, fx%PF, fx%US)
  call check_real(error, f(dG%isc,dG%jsc)*fx%US%s_to_T, 2.0e-4, more="MOM_initialize_rotation with beta", &
                  thr=1.0e-12)
  call MOM_calculate_grad_Coriolis(dG%dF_dx, dG%dF_dy, dG, fx%US)
  call check_real(error, dG%dF_dy(dG%isc,dG%jsc), 0.0, more="grad f of an f-plane", thr=1.0e-30)
  deallocate(f)
  call release_dyn_grid(dG)
  call test_fixture_end(fx)
end subroutine test_rotation_beta

!> On a grid that follows lines of latitude and longitude the rotation angle is zero, so the sine is 0 and the
!! cosine 1.  On a grid that is rotated by an angle theta clockwise from north, they are sin(theta) and cos(theta).
!! The default method is not affected by an offset of 360 degrees in the longitudes, but the older method is.
subroutine test_grid_rotation(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx, fxb ! The model setups, with the default and the older algorithm
  type(dyn_horgrid_type), pointer :: dG ! The grid that is being tested
  real :: theta ! The rotation angle of the grid [radians]
  real :: h ! The grid spacing in degrees [degrees]
  integer :: n, i, j ! Indices

  call test_fixture_init(fx, "grid_rot", [character(len=60) :: 'GRID_CONFIG = "spherical"', &
                         'AXIS_UNITS = "degrees"', 'SOUTHLAT = -30.0', 'LENLAT = 60.0', 'WESTLON = 0.0', &
                         'LENLON = 360.0', 'ROTATION = "2omegasinlat"'])
  call test_fixture_init(fxb, "grid_rot_old", [character(len=60) :: 'GRID_CONFIG = "spherical"', &
                         'AXIS_UNITS = "degrees"', 'SOUTHLAT = -30.0', 'LENLAT = 60.0', 'WESTLON = 0.0', &
                         'LENLON = 360.0', 'ROTATION = "2omegasinlat"', 'GRID_ROTATION_ANGLE_BUGS = True'])
  call build_dyn_grid(fx, dG)
  do j=dG%jsc,dG%jec ; do i=dG%isc,dG%iec
    call check_real(error, dG%sin_rot(i,j), 0.0, more="aligned grid sin_rot", thr=1.0e-15)
    call check_real(error, dG%cos_rot(i,j), 1.0, more="aligned grid cos_rot", thr=1.0e-15)
  enddo ; enddo

  theta = 30.0*deg ; h = 0.01
  do n=1,4
    ! Corner points are at (lon, lat) = h*(cos(theta) I + sin(theta) J, -sin(theta) I + cos(theta) J), so that
    ! the direction of increasing J is theta clockwise from north.
    do j=dG%jsd,dG%jed ; do i=dG%isd,dG%ied
      dG%geoLonT(i,j) = h*(cos(theta)*(real(i) - 0.5) + sin(theta)*(real(j) - 0.5))
    enddo ; enddo
    do j=dG%JsdB,dG%JedB ; do i=dG%IsdB,dG%IedB
      dG%geoLonBu(i,j) = h*(cos(theta)*real(i) + sin(theta)*real(j))
      dG%geoLatBu(i,j) = h*(-sin(theta)*real(i) + cos(theta)*real(j))
      ! In the third and fourth cases the longitudes of the northern rows of corners are shifted by a full circle.
      if ((n >= 3) .and. (j >= dG%jsc)) dG%geoLonBu(i,j) = dG%geoLonBu(i,j) + 360.0
    enddo ; enddo
    if ((n == 1) .or. (n == 3)) call initialize_grid_rotation_angle(dG, fx%PF)
    if ((n == 2) .or. (n == 4)) call initialize_grid_rotation_angle(dG, fxb%PF)
    do j=dG%jsc,dG%jec ; do i=dG%isc,dG%iec
      if ((n == 4) .and. (j == dG%jsc)) then
        ! The older method is wrong in the row of cells that has corners on both sides of the shift, where it
        ! takes a difference of longitudes that includes the full circle, so the angle is close to 90 degrees.
        call check(error, abs(dG%sin_rot(i,j) - sin(theta)) > 0.1, .true., more="older method shows the 360 shift")
      else
        call check_real(error, dG%sin_rot(i,j), sin(theta), more="rotated grid sin_rot", thr=1.0e-6)
        call check_real(error, dG%cos_rot(i,j), cos(theta), more="rotated grid cos_rot", thr=1.0e-6)
      endif
    enddo ; enddo
  enddo
  call release_dyn_grid(dG)
  call test_fixture_end(fx) ; call test_fixture_end(fxb)
end subroutine test_grid_rotation

!> Write a text file of channel widths in the format of MOM_channel_list
subroutine write_channel_list(filename)
  character(len=*), intent(in) :: filename !< The name of the file to write
  ! Local variables
  integer :: unit ! The file unit

  open(newunit=unit, file=filename, status='replace', action='write')
  write(unit, '(a)') "! A list of narrowed channels, in which comments are removed."
  write(unit, '(a)') "U_WIDTH    99.0  101.0  140.0  160.0   30000.0   ! the u-face at x = 100 km, y = 150 km"
  write(unit, '(a)') ""
  write(unit, '(a)') "V_WIDTH   149.0  151.0   99.0  101.0   20000.0 /* the v-face at x = 150 km, y = 100 km */"
  write(unit, '(a)') "U_WIDTH_POR  199.0 201.0 40.0 60.0  25000.0  -100.0 -10.0 -50.0"
  write(unit, '(a)') "V_WIDTH_POR  249.0 251.0 199.0 201.0  15000.0  -300.0 -30.0 -150.0"
  write(unit, '(a)') "U_WIDTH    299.0  301.0  240.0  260.0  5.0e5   ! wider than the cell, so no change"
  write(unit, '(a)') "u_width    2.0e4  3.0e4  240.0  260.0  1000.0   ! outside the domain, so it is not used"
  close(unit)
end subroutine write_channel_list

!> Face lengths in a list are read from lines of a text file, with comments removed, and open widths are limited
!! to the width of the cell face.  The faces in the ranges of latitude and longitude are narrowed to the given
!! width, but not beyond the width of the face itself, and the porous barrier depths are set for the "POR" lines.
subroutine test_face_lengths_list(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx, fx0 ! The model setups, with and without the channel list
  type(dyn_horgrid_type), pointer :: dG, dG0 ! The grids with and without the channel list
  integer :: i, j, i0, j0 ! Indices
  real :: dy_expected, dx_expected ! The expected face lengths [m]
  character(len=120), pointer :: lines(:) => NULL() ! The lines read from the file
  integer :: unit, num_lines ! A file unit and the number of lines
  logical :: in_use ! True if a file unit is in use

  call write_channel_list("test_channel_list")
  call test_fixture_init(fx0, "chan_none")
  call test_fixture_init(fx, "chan_list", [character(len=60) :: 'CHANNEL_CONFIG = "list"', &
                         'CHANNEL_LIST_FILE = "test_channel_list"'])
  call build_dyn_grid(fx0, dG0)
  call build_dyn_grid(fx, dG)
  i0 = dG%isc - 1 ; j0 = dG%jsc - 1

  do j=dG%jsc,dG%jec ; do i=dG%isc-1,dG%iec
    ! The u-face at the column boundary I = 1 and row j = 2 is narrowed to 30 km, that at I = 2 and j = 1 to 25 km.
    dy_expected = dG0%dy_Cu(i,j)*fx%US%L_to_m
    if ((i == i0+1) .and. (j == j0+2)) dy_expected = 3.0e4
    if ((i == i0+2) .and. (j == j0+1)) dy_expected = 2.5e4
    call check_real(error, dG%dy_Cu(i,j)*fx%US%L_to_m, dy_expected, thr=1.0e-12*dy_expected, more="open u-face length")
    call check_real(error, dG%areaCu(i,j), dG%dxCu(i,j)*dG%dy_Cu(i,j), thr=1.0e-12*dG%areaCu(i,j), &
                    more="u-face area")
    call check_real(error, dG%IareaCu(i,j), dG%mask2dCu(i,j)/dG%areaCu(i,j), thr=1.0e-12*dG%IareaCu(i,j), &
                    more="inverse u-face area")
  enddo ; enddo
  do j=dG%jsc-1,dG%jec ; do i=dG%isc,dG%iec
    ! The v-face at column 2, J = 1 is narrowed to 20 km and at column 3, J = 2 to 15 km.
    dx_expected = dG0%dx_Cv(i,j)*fx%US%L_to_m
    if ((i == i0+2) .and. (j == j0+1)) dx_expected = 2.0e4
    if ((i == i0+3) .and. (j == j0+2)) dx_expected = 1.5e4
    call check_real(error, dG%dx_Cv(i,j)*fx%US%L_to_m, dx_expected, thr=1.0e-12*max(dx_expected, 1.0), &
                    more="open v-face length")
  enddo ; enddo
  ! The porous barrier parameters are set for the faces on the "POR" lines, in m, with Dmin <= Davg <= Dmax.
  call check_real(error, dG%porous_DminU(i0+2,j0+1)*fx%US%Z_to_m, -100.0, more="porous Dmin at the u-face", &
                  thr=1.0e-12*100.0)
  call check_real(error, dG%porous_DmaxU(i0+2,j0+1)*fx%US%Z_to_m, -10.0, more="porous Dmax at the u-face", &
                  thr=1.0e-12*10.0)
  call check_real(error, dG%porous_DavgU(i0+2,j0+1)*fx%US%Z_to_m, -50.0, more="porous Davg at the u-face", &
                  thr=1.0e-12*50.0)
  call check_real(error, dG%porous_DminV(i0+3,j0+2)*fx%US%Z_to_m, -300.0, more="porous Dmin at the v-face", &
                  thr=1.0e-12*300.0)
  call check_real(error, dG%porous_DavgV(i0+3,j0+2)*fx%US%Z_to_m, -150.0, more="porous Davg at the v-face", &
                  thr=1.0e-12*150.0)
  call check_real(error, dG%porous_DminU(i0+1,j0+2), 0.0, more="porous Dmin at a face on a line without POR", &
                  thr=0.0)

  ! A face that is closed by the land mask is not modified, so its open length stays 0.
  call check_real(error, dG%mask2dCu(i0+1,j0+2), 1.0, more="the narrowed u-face is open to begin with", thr=0.0)
  dG%mask2dCu(i0+1,j0+2) = 0.0
  call reset_face_lengths_list(dG, fx%PF, fx%US)
  call check_real(error, dG%dy_Cu(i0+1,j0+2), 0.0, more="a land face is not opened by the list", thr=0.0)
  call check_real(error, dG%IareaCu(i0+1,j0+2), 0.0, more="the inverse area of a land face", thr=0.0)

  ! Reading the list directly gives the lines with their comments removed.
  ! The routine requires a positive unit number, which newunit does not give.
  do unit=10,99
    inquire(unit, opened=in_use) ; if (.not.in_use) exit
  enddo
  open(unit, file="test_channel_list", status='old', action='read')
  call read_face_length_list(unit, "test_channel_list", num_lines, lines)
  call check(error, num_lines, 6, more="number of width lines in the list")
  allocate(lines(num_lines))
  call read_face_length_list(unit, "test_channel_list", num_lines, lines)
  close(unit)
  call check(error, trim(lines(1)), "U_WIDTH    99.0  101.0  140.0  160.0   30000.0", &
             more="comment removed from line 1")
  call check(error, trim(lines(2)), "V_WIDTH   149.0  151.0   99.0  101.0   20000.0", more="C comment removed")
  deallocate(lines)
  call release_dyn_grid(dG) ; call release_dyn_grid(dG0)
  call test_fixture_end(fx) ; call test_fixture_end(fx0)
end subroutine test_face_lengths_list

!> The named channel configuration narrows the Strait of Gibraltar (12 km, at 35.5N, 5W for the zonal faces) and the
!! Bosporus (2.5 km, at 41N, 28.5E, for the meridional faces).  Only faces within the strait are changed.
subroutine test_face_lengths_named(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx, fx0 ! The model setups, with and without the named channels
  type(dyn_horgrid_type), pointer :: dG, dG0 ! The grids with and without the narrowed straits
  integer :: n, i, j, i0, j0 ! Indices
  real :: expected ! The expected face length [m]

  do n=1,2
    if (n == 1) then
      ! Cells are 1 degree wide, with u-faces at 8, 7, 6, 5 and 4 degrees west and rows of cells centered at
      ! 34.5, 35.5 and 36.5 degrees north, so the faces at 6W and 5W in the middle row are inside the strait.
      call test_fixture_init(fx0, "named_none", [character(len=60) :: 'GRID_CONFIG = "spherical"', &
                             'AXIS_UNITS = "degrees"', 'SOUTHLAT = 34.0', 'LENLAT = 3.0', 'WESTLON = -8.0', &
                             'LENLON = 4.0', 'ROTATION = "2omegasinlat"'])
      call test_fixture_init(fx, "named_gib", [character(len=60) :: 'GRID_CONFIG = "spherical"', &
                             'AXIS_UNITS = "degrees"', 'SOUTHLAT = 34.0', 'LENLAT = 3.0', 'WESTLON = -8.0', &
                             'LENLON = 4.0', 'ROTATION = "2omegasinlat"', 'CHANNEL_CONFIG = "global_1deg"'])
    else
      ! The v-faces at 41N are in the middle of the cell columns at 27.5, 28.5, 29.5 and 30.5 degrees east.
      call test_fixture_init(fx0, "named_none2", [character(len=60) :: 'GRID_CONFIG = "spherical"', &
                             'AXIS_UNITS = "degrees"', 'SOUTHLAT = 39.0', 'LENLAT = 3.0', 'WESTLON = 27.0', &
                             'LENLON = 4.0', 'ROTATION = "2omegasinlat"'])
      call test_fixture_init(fx, "named_bos", [character(len=60) :: 'GRID_CONFIG = "spherical"', &
                             'AXIS_UNITS = "degrees"', 'SOUTHLAT = 39.0', 'LENLAT = 3.0', 'WESTLON = 27.0', &
                             'LENLON = 4.0', 'ROTATION = "2omegasinlat"', 'CHANNEL_CONFIG = "global_1deg"'])
    endif
    call build_dyn_grid(fx0, dG0)
    call build_dyn_grid(fx, dG)
    i0 = dG%isc - 1 ; j0 = dG%jsc - 1
    do j=dG%jsc,dG%jec ; do i=dG%isc-1,dG%iec
      expected = dG0%dy_Cu(i,j)*fx%US%L_to_m
      if ((n == 1) .and. (j == j0+2) .and. ((i == i0+2) .or. (i == i0+3))) expected = 12000.0
      call check_real(error, dG%dy_Cu(i,j)*fx%US%L_to_m, expected, thr=1.0e-12*expected, more="open u-face length")
      call check_real(error, dG%areaCu(i,j), dG%dxCu(i,j)*dG%dy_Cu(i,j), thr=1.0e-12*dG%areaCu(i,j), &
                      more="u-face area")
    enddo ; enddo
    do j=dG%jsc-1,dG%jec ; do i=dG%isc,dG%iec
      expected = dG0%dx_Cv(i,j)*fx%US%L_to_m
      if ((n == 2) .and. (j == j0+2) .and. (i == i0+2)) expected = 2500.0
      call check_real(error, dG%dx_Cv(i,j)*fx%US%L_to_m, expected, thr=1.0e-12*max(expected, 1.0), &
                      more="open v-face length")
    enddo ; enddo
    call release_dyn_grid(dG) ; call release_dyn_grid(dG0)
    call test_fixture_end(fx) ; call test_fixture_end(fx0)
  enddo
end subroutine test_face_lengths_named

!> Write a list of channel widths with problems that are warned about but do not stop the model
subroutine write_bad_channel_list(filename)
  character(len=*), intent(in) :: filename !< The name of the file to write
  ! Local variables
  integer :: unit ! The file unit

  open(newunit=unit, file=filename, status='replace', action='write')
  ! A negative width closes the face, and this is the only line that changes a u-face.
  write(unit, '(a)') "U_WIDTH    99.0  101.0  140.0  160.0   -5.0"
  ! A latitude range that is out of order, and beyond the 300 km range of latitudes, matches no faces.
  write(unit, '(a)') "U_WIDTH    99.0  101.0  460.0  450.0   1000.0"
  ! A longitude range that is out of order matches no faces.
  write(unit, '(a)') "U_WIDTH    301.0  299.0  240.0  260.0   1000.0"
  ! The depth range is in the wrong order, but the values are used as they are.
  write(unit, '(a)') "U_WIDTH_POR  199.0 201.0 40.0 60.0  25000.0  -10.0 -100.0 -50.0"
  write(unit, '(a)') "V_WIDTH    149.0  151.0   99.0  101.0   -5.0"
  write(unit, '(a)') "V_WIDTH    149.0  151.0   460.0  450.0   1000.0"
  write(unit, '(a)') "V_WIDTH    451.0  449.0   99.0  101.0   1000.0"
  write(unit, '(a)') "V_WIDTH    951.0  1049.0   99.0  101.0   1000.0"
  write(unit, '(a)') "V_WIDTH_POR  249.0 251.0 199.0 201.0  15000.0  -30.0 -300.0 -150.0"
  close(unit)
end subroutine write_bad_channel_list

!> Lines of the channel list that are out of order, out of range or negative are warned about.  A negative width
!! closes the face, as the width is limited to be non-negative, and lines whose ranges are out of order match no
!! faces.  The depth range of a line is used as it is given even if it is out of order.
subroutine test_face_lengths_warnings(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx, fx0 ! The model setups, with and without the channel list
  type(dyn_horgrid_type), pointer :: dG, dG0 ! The grids with and without the channel list
  integer :: i, j, i0, j0 ! Indices
  real :: expected ! The expected open face length [m]

  call write_bad_channel_list("test_bad_channel_list")
  call test_fixture_init(fx0, "chan_bad_none")
  call test_fixture_init(fx, "chan_bad", [character(len=60) :: 'CHANNEL_CONFIG = "list"', &
                         'CHANNEL_LIST_FILE = "test_bad_channel_list"'])
  call build_dyn_grid(fx0, dG0)
  call build_dyn_grid(fx, dG)
  i0 = dG%isc - 1 ; j0 = dG%jsc - 1
  do j=dG%jsc,dG%jec ; do i=dG%isc-1,dG%iec
    expected = dG0%dy_Cu(i,j)*fx%US%L_to_m
    if ((i == i0+1) .and. (j == j0+2)) expected = 0.0
    if ((i == i0+2) .and. (j == j0+1)) expected = 25000.0
    call check_real(error, dG%dy_Cu(i,j)*fx%US%L_to_m, expected, thr=1.0e-12*expected, more="open u-face length")
  enddo ; enddo
  do j=dG%jsc-1,dG%jec ; do i=dG%isc,dG%iec
    expected = dG0%dx_Cv(i,j)*fx%US%L_to_m
    if ((i == i0+2) .and. (j == j0+1)) expected = 0.0
    if ((i == i0+3) .and. (j == j0+2)) expected = 15000.0
    call check_real(error, dG%dx_Cv(i,j)*fx%US%L_to_m, expected, thr=1.0e-12*expected, more="open v-face length")
  enddo ; enddo
  call check_real(error, dG%porous_DminU(i0+2,j0+1)*fx%US%Z_to_m, -10.0, thr=1.0e-12*10.0, &
                  more="porous Dmin as given, out of order")
  call check_real(error, dG%porous_DmaxU(i0+2,j0+1)*fx%US%Z_to_m, -100.0, thr=1.0e-12*100.0, &
                  more="porous Dmax as given, out of order")
  call check_real(error, dG%porous_DmaxV(i0+3,j0+2)*fx%US%Z_to_m, -300.0, thr=1.0e-12*300.0, &
                  more="porous Dmax as given, out of order, at the v-face")
  call release_dyn_grid(dG) ; call release_dyn_grid(dG0)
  call test_fixture_end(fx) ; call test_fixture_end(fx0)
end subroutine test_face_lengths_warnings

!> Each of the straits of the "global_1deg" channel configuration is narrowed to its width, when it is on a grid with
!! 1-degree cells that has a face at the location of the strait, and the other faces of the grid are not changed.
!! Each case is a grid of 4 x 3 cells with the strait on the face given by the indices of its u-face and v-faces.
subroutine test_face_lengths_straits(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(dyn_horgrid_type), pointer :: dG ! The grid that is being tested
  real :: south(13), west(13) ! The southern and western edges of the grids of the cases [degrees_N] and [degrees_E]
  integer :: u_i(13), u_j(13) ! The indices of the u-face that is narrowed, or 0 for none
  real :: u_w(13) ! The width of the narrowed u-face [m]
  integer :: v_i0(13), v_i1(13), v_j(13) ! The range of i-indices and the j-index of the narrowed v-faces, or 0 for none
  real :: v_w(13) ! The width of the narrowed v-faces [m]
  real :: expected ! The expected face length [m]
  character(len=60) :: lat_line, lon_line ! Parameter lines for the grid
  character(len=20) :: label ! A label for the case being tested
  integer :: n, i, j, i0, j0 ! Indices

  ! The cases are: Red Sea (u and v), Dardanelles, Bosporus, Tsugaru, Hokkaido-Sakhalin, Smith Sound, the Makassar
  ! Strait and its entry, the channels between New Guinea and Halmahera, Lombok, Timor, Russia-Sakhalin, Jones Sound.
  south = [12.0, 39.0, 40.0, 40.0, 44.0, 79.34, -3.8, -0.44, -0.81, -9.5, -9.5, 51.5, 75.8]
  west = [42.0, 24.0, 27.0, -222.0, -219.5, -66.9, -243.0, -242.0, -232.0, -246.0, -237.0, -220.0, -90.2]
  u_i = [1, 2, 0, 2, 2, 2, 0, 0, 0, 0, 0, 0, 0] ; u_j = [1, 2, 0, 2, 2, 2, 0, 0, 0, 0, 0, 0, 0]
  u_w = [10000.0, 5000.0, 0.0, 35000.0, 15000.0, 38000.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
  v_i0 = [1, 0, 2, 0, 0, 0, 2, 2, 2, 2, 2, 2, 2] ; v_i1 = [1, 0, 2, 0, 0, 0, 2, 2, 4, 2, 2, 2, 2]
  v_j = [1, 0, 1, 0, 0, 0, 1, 1, 1, 1, 1, 1, 1]
  v_w = [10000.0, 0.0, 2500.0, 0.0, 0.0, 0.0, 40000.0, 80000.0, 25000.0, 20000.0, 20000.0, 2500.0, 8400.0]
  do n=1,13
    write(lat_line, '("SOUTHLAT = ",f0.4)') south(n)
    write(lon_line, '("WESTLON = ",f0.4)') west(n)
    write(label, '("strait case ",i0)') n
    call test_fixture_init(fx, "strait", [character(len=60) :: 'GRID_CONFIG = "spherical"', 'AXIS_UNITS = "degrees"', &
                           lat_line, lon_line, 'LENLAT = 3.0', 'LENLON = 4.0', 'ROTATION = "2omegasinlat"', &
                           'CHANNEL_CONFIG = "global_1deg"'])
    call build_dyn_grid(fx, dG)
    i0 = dG%isc - 1 ; j0 = dG%jsc - 1
    do j=dG%jsc,dG%jec ; do i=dG%isc-1,dG%iec
      expected = dG%mask2dCu(i,j)*dG%dyCu(i,j)*fx%US%L_to_m
      if ((i == i0+u_i(n)) .and. (j == j0+u_j(n))) expected = u_w(n)
      call check_real(error, dG%dy_Cu(i,j)*fx%US%L_to_m, expected, thr=1.0e-12*max(expected, 1.0), &
                      more=trim(label)//": open u-face length")
    enddo ; enddo
    do j=dG%jsc-1,dG%jec ; do i=dG%isc,dG%iec
      expected = dG%mask2dCv(i,j)*dG%dxCv(i,j)*fx%US%L_to_m
      if ((i >= i0+v_i0(n)) .and. (i <= i0+v_i1(n)) .and. (j == j0+v_j(n)) .and. (v_j(n) > 0)) expected = v_w(n)
      call check_real(error, dG%dx_Cv(i,j)*fx%US%L_to_m, expected, thr=1.0e-12*max(expected, 1.0), &
                      more=trim(label)//": open v-face length")
    enddo ; enddo
    call release_dyn_grid(dG)
    call test_fixture_end(fx)
  enddo
end subroutine test_face_lengths_straits

!> The geometry file written by write_ocean_geometry_file can be read back, and its open face lengths can be used
!! to set the faces of another grid, its depths used as the topography and its h-point fields as the mean sea level,
!! and its depths at velocity points used for the porous barriers.
subroutine test_geometry_file(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx, fx2 ! The model setups
  type(dyn_horgrid_type), pointer :: dG, dG2 ! The grids that are written and that are set up from the file
  real, allocatable :: a(:,:) ! A field read from the file [various]
  real :: max_depth ! The expected diagnosed maximum depth [m]
  integer :: i, j, i0, j0 ! Indices

  call test_fixture_init(fx, "geom_write", [character(len=60) :: 'GRID_CONFIG = "spherical"', &
                         'AXIS_UNITS = "degrees"', 'SOUTHLAT = -30.0', 'LENLAT = 60.0', 'WESTLON = 10.0', &
                         'LENLON = 40.0', 'TOPO_CONFIG = "halfpipe"', 'MAXIMUM_DEPTH = 4000.0', &
                         'ROTATION = "2omegasinlat"'])
  call build_dyn_grid(fx, dG, bathymetry_at_vel=.true.)
  i0 = dG%isc - 1 ; j0 = dG%jsc - 1
  ! Narrow one u-face and one v-face, so that the open face lengths differ from the grid spacings.
  dG%dy_Cu(i0+2,j0+2) = 0.4*dG%dyCu(i0+2,j0+2)
  dG%dx_Cv(i0+3,j0+1) = 0.25*dG%dxCv(i0+3,j0+1)
  call write_ocean_geometry_file(dG, fx%PF, "./", fx%US, geom_file="test_geometry")
  call check(error, file_exists("./test_geometry.nc"), .true., more="the geometry file was written")
  ! Without a name for the file, it is called ocean_geometry
  call remove_file("./ocean_geometry.nc")
  call write_ocean_geometry_file(dG, fx%PF, "./", fx%US)
  call check(error, file_exists("./ocean_geometry.nc"), .true., more="the geometry file has the default name")
  allocate(a(dG%isd:dG%ied, dG%jsd:dG%jed), source=0.0)
  call MOM_read_data("./ocean_geometry.nc", "D", a, dG%Domain)
  call check_real(error, a(dG%isc+1,dG%jsc+1), dG%bathyT(dG%isc+1,dG%jsc+1)*fx%US%Z_to_m, &
                  thr=1.0e-12*a(dG%isc+1,dG%jsc+1), more="depth in the file of the default name")
  deallocate(a)
  call remove_file("./ocean_geometry.nc")

  allocate(a(dG%isd:dG%ied, dG%jsd:dG%jed), source=0.0)
  call MOM_read_data("./test_geometry.nc", "D", a, dG%Domain)
  do j=dG%jsc,dG%jec ; do i=dG%isc,dG%iec
    call check_real(error, a(i,j), dG%bathyT(i,j)*fx%US%Z_to_m, thr=1.0e-12*a(i,j), more="depth in the file")
  enddo ; enddo
  call MOM_read_data("./test_geometry.nc", "geolat", a, dG%Domain)
  do j=dG%jsc,dG%jec ; do i=dG%isc,dG%iec
    call check_real(error, a(i,j), dG%geoLatT(i,j), thr=1.0e-12*(1.0 + abs(a(i,j))), more="latitude in the file")
  enddo ; enddo
  call MOM_read_data("./test_geometry.nc", "Ah", a, dG%Domain)
  do j=dG%jsc,dG%jec ; do i=dG%isc,dG%iec
    call check_real(error, a(i,j), dG%areaT(i,j)*fx%US%L_to_m**2, thr=1.0e-12*a(i,j), more="cell area in the file")
  enddo ; enddo
  call MOM_read_data("./test_geometry.nc", "wet", a, dG%Domain)
  call check_real(error, sum(a(dG%isc:dG%iec,dG%jsc:dG%jec)), 12.0, more="all 12 cells are wet in the file", thr=0.0)
  deallocate(a)
  allocate(a(dG%IsdB:dG%IedB, dG%JsdB:dG%JedB), source=0.0)
  call MOM_read_data("./test_geometry.nc", "f", a, dG%Domain, position=CORNER)
  do j=dG%jsc,dG%jec ; do i=dG%isc,dG%iec
    call check_real(error, a(i,j), dG%CoriolisBu(i,j)*fx%US%s_to_T, thr=1.0e-12*abs(a(i,j)), &
                    more="Coriolis parameter in the file")
  enddo ; enddo
  deallocate(a)
  allocate(a(dG%IsdB:dG%IedB, dG%jsd:dG%jed), source=0.0)
  call MOM_read_data("./test_geometry.nc", "dyCuo", a, dG%Domain, position=EAST_FACE)
  call check_real(error, a(i0+2,j0+2), 0.4*dG%dyCu(i0+2,j0+2)*fx%US%L_to_m, thr=1.0e-12*a(i0+2,j0+2), &
                  more="narrowed u-face in the file")
  deallocate(a)

  ! A second grid takes its open face lengths, depths and mean sea level from the file, and the velocity-point
  ! depths from the file's depths at velocity points.  The file's depths in m become the topography, and its
  ! latitude (an arbitrary h-point field) becomes the mean sea level.
  call test_fixture_init(fx2, "geom_read", [character(len=60) :: 'GRID_CONFIG = "spherical"', &
                         'AXIS_UNITS = "degrees"', 'SOUTHLAT = -30.0', 'LENLAT = 60.0', 'WESTLON = 10.0', &
                         'LENLON = 40.0', 'TOPO_CONFIG = "file"', 'TOPO_FILE = "test_geometry.nc"', &
                         'TOPO_VARNAME = "D"', 'MAXIMUM_DEPTH = -1.0e9', 'READ_MEAN_SEA_LEVEL = True', &
                         'MEAN_SEA_LEVEL_FILE = "test_geometry.nc"', 'MEAN_SEA_LEVEL_VARNAME = "geolat"', &
                         'CHANNEL_CONFIG = "file"', 'CHANNEL_WIDTH_FILE = "test_geometry.nc"', &
                         'SUBGRID_TOPO_AT_VEL = True', 'TOPO_AT_VEL_FILE = "test_geometry.nc"', &
                         'TOPO_AT_VEL_VARNAME_U_HIGH = "Dblock_u"', 'TOPO_AT_VEL_VARNAME_U_LOW = "Dopen_u"', &
                         'TOPO_AT_VEL_VARNAME_U_AVE = "dyCu"', 'TOPO_AT_VEL_VARNAME_V_HIGH = "Dblock_v"', &
                         'TOPO_AT_VEL_VARNAME_V_LOW = "Dopen_v"', 'TOPO_AT_VEL_VARNAME_V_AVE = "dxCv"', &
                         'ROTATION = "2omegasinlat"'])
  call build_dyn_grid(fx2, dG2, bathymetry_at_vel=.true.)
  max_depth = 0.0
  do j=dG2%jsc,dG2%jec ; do i=dG2%isc,dG2%iec
    call check_real(error, dG2%bathyT(i,j), dG%bathyT(i,j), thr=1.0e-12*dG%bathyT(i,j), more="depth read from the file")
    call check_real(error, dG2%meanSL(i,j)*fx2%US%Z_to_m, dG%geoLatT(i,j), thr=1.0e-12*(1.0 + abs(dG%geoLatT(i,j))), &
                    more="mean sea level read from the file")
    max_depth = max(max_depth, (dG%bathyT(i,j) + dG2%meanSL(i,j))*fx2%US%Z_to_m)
  enddo ; enddo
  call check_real(error, dG2%max_depth*fx2%US%Z_to_m, max_depth, thr=1.0e-12*max_depth, &
                  more="maximum depth diagnosed from depth plus mean sea level")
  do j=dG2%jsc,dG2%jec ; do i=dG2%isc-1,dG2%iec
    call check_real(error, dG2%dy_Cu(i,j), dG%dy_Cu(i,j), thr=1.0e-12*dG%dy_Cu(i,j), more="u-face length from the file")
    ! The signs of the porous barrier depths are reversed from the file's, which are positive down.
    call check_real(error, dG2%porous_DmaxU(i,j), -dG%Dblock_u(i,j), thr=1.0e-12*abs(dG%Dblock_u(i,j)), &
                    more="porous Dmax from the file")
    call check_real(error, dG2%porous_DminU(i,j), -dG%Dopen_u(i,j), thr=1.0e-12*abs(dG%Dopen_u(i,j)), &
                    more="porous Dmin from the file")
    call check_real(error, dG2%porous_DavgU(i,j), -dG%dyCu(i,j)*fx2%US%m_to_Z*fx2%US%L_to_m, &
                    thr=1.0e-12*abs(dG%dyCu(i,j)*fx2%US%m_to_Z*fx2%US%L_to_m), more="porous Davg from the file")
  enddo ; enddo
  do j=dG2%jsc-1,dG2%jec ; do i=dG2%isc,dG2%iec
    call check_real(error, dG2%dx_Cv(i,j), dG%dx_Cv(i,j), thr=1.0e-12*dG%dx_Cv(i,j), more="v-face length from the file")
    call check_real(error, dG2%porous_DmaxV(i,j), -dG%Dblock_v(i,j), thr=1.0e-12*abs(dG%Dblock_v(i,j)), &
                    more="porous Dmax at v-faces from the file")
  enddo ; enddo
  call release_dyn_grid(dG2) ; call release_dyn_grid(dG)
  call test_fixture_end(fx2) ; call test_fixture_end(fx)
end subroutine test_geometry_file

!> With bathymetry at velocity points the depth of a face is the maximum or the minimum of the depths of the
!! two adjacent cells, as VELOCITY_DEPTH_CONFIG selects, and is 0 on closed faces
subroutine test_velocity_depth(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(dyn_horgrid_type), pointer :: dG ! The grid that is being tested
  integer :: n, i, j ! Indices
  real :: expected ! The expected depth [Z ~> m]

  do n=1,2
    if (n == 1) then
      call test_fixture_init(fx, "veldepth_max", [character(len=60) :: 'TOPO_CONFIG = "halfpipe"', &
                             'VELOCITY_DEPTH_CONFIG = "max"', 'MAXIMUM_DEPTH = 4000.0', 'GRID_CONFIG = "spherical"', &
                             'AXIS_UNITS = "degrees"', &
                             'SOUTHLAT = -30.0', 'LENLAT = 60.0', 'LENLON = 40.0', 'ROTATION = "2omegasinlat"'])
    else
      call test_fixture_init(fx, "veldepth_min", [character(len=60) :: 'TOPO_CONFIG = "halfpipe"', &
                             'VELOCITY_DEPTH_CONFIG = "min"', 'MAXIMUM_DEPTH = 4000.0', 'GRID_CONFIG = "spherical"', &
                             'AXIS_UNITS = "degrees"', &
                             'SOUTHLAT = -30.0', 'LENLAT = 60.0', 'LENLON = 40.0', 'ROTATION = "2omegasinlat"'])
    endif
    call build_dyn_grid(fx, dG, bathymetry_at_vel=.true.)
    do j=dG%jsc,dG%jec ; do i=dG%isc,dG%iec
      if (n == 1) then ; expected = max(dG%bathyT(i,j), dG%bathyT(i,j+1))
      else ; expected = min(dG%bathyT(i,j), dG%bathyT(i,j+1)) ; endif
      expected = expected * dG%mask2dCv(i,j)
      call check_real(error, dG%Dblock_v(i,j), expected, thr=0.0, more="depth at v-points")
      call check_real(error, dG%Dopen_v(i,j), expected, thr=0.0, more="open depth at v-points")
      if (n == 1) then ; expected = max(dG%bathyT(i,j), dG%bathyT(i+1,j))
      else ; expected = min(dG%bathyT(i,j), dG%bathyT(i+1,j)) ; endif
      expected = expected * dG%mask2dCu(i,j)
      call check_real(error, dG%Dblock_u(i,j), expected, thr=0.0, more="depth at u-points")
    enddo ; enddo
    ! The halfpipe is deeper in the middle row, so the v-face depth between the first two rows is the deeper depth
    ! for a maximum and the shallower one for a minimum, and the face at the southern wall is closed.
    call check_real(error, dG%Dblock_v(dG%isc,dG%jsc)*fx%US%Z_to_m, merge(4000.0, 2050.0, n == 1), &
                    thr=1.0e-9*4000.0, more="v-face depth between the first two rows")
    call check_real(error, dG%Dblock_v(dG%isc,dG%jsc-1), 0.0, thr=0.0, more="closed v-face at the southern wall")
    ! The routines can also be called directly, giving the other choice.
    if (n == 1) call set_velocity_depth_min(dG)
    if (n == 2) call set_velocity_depth_max(dG)
    call check_real(error, dG%Dblock_v(dG%isc,dG%jsc)*fx%US%Z_to_m, merge(2050.0, 4000.0, n == 1), &
                    thr=1.0e-9*4000.0, more="v-face depth after calling the other routine")
    call release_dyn_grid(dG)
    call test_fixture_end(fx)
  enddo
end subroutine test_velocity_depth

!> The global ocean area is the sum of the areas of the wet cells, in the internal units of [L2], and its
!! reciprocal is also stored
subroutine test_global_integrals(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(dyn_horgrid_type), pointer :: dG ! The grid that is being tested

  call test_fixture_init(fx, "global_integrals")
  call build_dyn_grid(fx, dG)
  ! The default grid has 12 cells of 100 km by 100 km.
  call check_real(error, dG%areaT_global*fx%US%L_to_m**2, 12.0*1.0e10, more="ocean area of the default grid [m2]", &
                  thr=1.0e-12, rel=.true.)
  call check_real(error, dG%IareaT_global*dG%areaT_global, 1.0, more="reciprocal ocean area", thr=1.0e-14)
  ! Two cells that are land are not counted.
  dG%mask2dT(dG%isc,dG%jsc) = 0.0 ; dG%mask2dT(dG%isc+3,dG%jsc+2) = 0.0
  call compute_global_grid_integrals(dG, fx%US)
  call check_real(error, dG%areaT_global*fx%US%L_to_m**2, 10.0*1.0e10, more="ocean area with two cells masked [m2]", &
                  thr=1.0e-12, rel=.true.)
  call check_real(error, dG%IareaT_global*fx%US%m_to_L**2, 1.0e-11, thr=1.0e-12, rel=.true., &
                  more="reciprocal ocean area with two cells masked")
  call release_dyn_grid(dG)
  call test_fixture_end(fx)
end subroutine test_global_integrals

end module MOM_shared_initialization_tests
