! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the initialization of a tracer from a file in depth space, in MOM_tracer_initialization_from_Z.
!!
!! The grid is a spherical one with 4 x 3 cells of 10 degrees, centered at longitudes 5, 15, 25 and 35 degrees and at
!! latitudes 15, 25 and 35 degrees, with 5 layers of 200 m in a column of 1000 m.  The files have 100 m levels with
!! their centers at 50 m, 150 m and so on, and a tracer whose value is v = 20 - 0.01 z, with z the depth of the center
!! of the level in m, and, if the file has the horizontal grid of the model, an increase of 0.1 per cell to the east.
!! With layers that fit two levels each, the value of a layer is the mean of the values of its two levels, whatever
!! the reconstruction, and that is the value of the profile at the depth of the center of the layer.
module MOM_tracer_initialization_from_Z_tests

use MOM_init_test_files, only : write_lonlatz_file
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_test_fixture, only : shared_grid_copy, save_shared_grid, restore_shared_grid
use MOM_testdrive_utils, only : check, check_real, remove_files
use MOM_tracer_initialization_from_Z, only : MOM_initialize_tracer_from_Z
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

real, parameter :: missing = -1.0e20 !< The missing value of the files [conc]

contains

!> Collect the tests
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("without remapping only the missing values are replaced", test_no_remap), &
    new_unittest("a tracer is remapped to the layers with a unit conversion and land", test_remap), &
    new_unittest("a tracer is remapped to layers whose thickness is in height units", test_remap_z_units), &
    new_unittest("a file that is deeper than the ocean is cut at the bottom", test_deep_file), &
    new_unittest("a file that is shallower than the ocean is extended with its last value", test_shallow_file), &
    new_unittest("a tracer on the model grid is homogenized to its mean", test_homogenize) ]
end subroutine collect_tests

!> Write a file with a tracer "tr" on levels that are 100 m thick, with the values 20 - 0.01 z + amp (i - 1) for the
!! level whose center is at z, and the i-th longitude of the model grid if the file is on the model grid.
subroutine write_tracer_file(filename, nlev, on_grid, amp)
  character(len=*), intent(in) :: filename !< The name of the file to write
  integer,          intent(in) :: nlev     !< The number of levels
  logical,          intent(in) :: on_grid  !< If true, the horizontal grid is that of the model
  real,             intent(in) :: amp      !< The increase of the tracer per cell to the east [conc]
  ! Local variables
  real :: lon(6), lat(9) ! The longitudes and latitudes of the data [degrees_E] and [degrees_N]
  real :: z(nlev) ! The depths of the levels [m]
  real, allocatable :: data(:,:,:,:) ! The data in the file [conc]
  integer :: i, j, k

  call remove_files([filename])
  z = [(100.0*real(k) - 50.0, k=1,nlev)]
  if (on_grid) then
    lon(1:4) = [5., 15., 25., 35.] ; lat(1:3) = [15., 25., 35.]
    allocate(data(4, 3, nlev, 1))
    do k=1,nlev ; do j=1,3 ; do i=1,4
      data(i,j,k,1) = (20.0 - 0.01*z(k)) + amp*real(i-1)
    enddo ; enddo ; enddo
    call write_lonlatz_file(filename, lon(1:4), lat(1:3), z, [character(len=8) :: "tr"], data, missing)
  else
    lon = [(10.0*real(i-1) - 2.0, i=1,6)]
    lat = [(10.0*real(j-1) - 2.0, j=1,9)]
    allocate(data(6, 9, nlev, 1))
    do k=1,nlev ; do j=1,9 ; do i=1,6
      data(i,j,k,1) = 20.0 - 0.01*z(k)
    enddo ; enddo ; enddo
    call write_lonlatz_file(filename, lon, lat, z, [character(len=8) :: "tr"], data, missing)
  endif
end subroutine write_tracer_file

!> Without remapping the tracer is left as it was, except that the points with the missing value of the file get zero.
subroutine test_no_remap(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  real, allocatable, target :: tr_arr(:,:,:) ! The tracer [conc]
  real, pointer :: tr(:,:,:) => NULL() ! A pointer to the tracer [conc]
  real, allocatable :: h(:,:,:) ! The layer thicknesses [H ~> m or kg m-2]
  integer :: i, j, k

  call test_fixture_init(fx, "tracer_Z_no_remap", [character(len=60) :: 'Z_INIT_ALE_REMAPPING = False'])
  call write_tracer_file("trZ_tracer.nc", 10, .false., 0.0)
  associate (G => fx%G, GV => fx%GV, US => fx%US)
    allocate(h(G%isd:G%ied, G%jsd:G%jed, GV%ke), source=200.0*GV%m_to_H)
    allocate(tr_arr(G%isd:G%ied, G%jsd:G%jed, GV%ke), source=3.0)
    tr_arr(G%isc,G%jsc,2) = missing
    tr => tr_arr
    call MOM_initialize_tracer_from_Z(h, tr, G, GV, US, fx%PF, "trZ_tracer.nc", "tr")
    do k=1,GV%ke ; do j=G%jsc,G%jec ; do i=G%isc,G%iec
      if ((i == G%isc) .and. (j == G%jsc) .and. (k == 2)) then
        call check_real(error, tr(i,j,k), 0.0, thr=0.0, more="a missing value is replaced by zero [conc]")
      else
        call check_real(error, tr(i,j,k), 3.0, thr=0.0, more="a tracer that is not remapped is not changed [conc]")
      endif
    enddo ; enddo ; enddo
  end associate
  call test_fixture_end(fx)
  call remove_files(["trZ_tracer.nc"])
end subroutine test_no_remap

!> Check the tracer that was remapped to layers of 200 m, whose value is that of the profile at the depth of the center
!! of the layer, times a conversion factor, except where the point is land, where it is zero.
subroutine check_remapped(error, fx, tr, convert, land_i, land_j, label)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  type(test_fixture_type), intent(in) :: fx   !< The test fixture
  real,                    intent(in) :: tr(fx%G%isd:,fx%G%jsd:,:) !< The tracer [conc]
  real,                    intent(in) :: convert !< The unit conversion that was requested [nondim]
  integer,                 intent(in) :: land_i !< The i-index of a land point, or 0
  integer,                 intent(in) :: land_j !< The j-index of a land point, or 0
  character(len=*),        intent(in) :: label  !< A description of the case
  integer :: i, j, k

  do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    if ((i == land_i) .and. (j == land_j)) then
      call check_real(error, tr(i,j,k), 0.0, thr=0.0, more=label//": the tracer over land is zero [conc]")
    else
      call check_real(error, tr(i,j,k), convert * (20.0 - 0.01*(200.0*real(k) - 100.0)), rel=.true., thr=1.0e-12, &
                      more=label//": the layer value is the profile at the center of the layer [conc]")
    endif
  enddo ; enddo ; enddo
end subroutine check_remapped

!> The tracer is remapped to the layers with PLM, with a unit conversion of 2, and with a point of land, which
!! is set to zero.
subroutine test_remap(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(shared_grid_copy) :: copy ! The saved grids
  real, allocatable, target :: tr_arr(:,:,:) ! The tracer [conc]
  real, pointer :: tr(:,:,:) => NULL() ! A pointer to the tracer [conc]
  real, allocatable :: h(:,:,:) ! The layer thicknesses [H ~> m or kg m-2]

  call test_fixture_init(fx, "tracer_Z_remap", [character(len=60) :: 'Z_INIT_ALE_REMAPPING = True', &
                         'Z_INIT_REMAPPING_SCHEME = "PLM"'])
  call save_shared_grid(fx, copy)
  call write_tracer_file("trZ_tracer.nc", 10, .false., 0.0)
  associate (G => fx%G, GV => fx%GV, US => fx%US)
    G%mask2dT(G%isc+1,G%jsc) = 0.0
    allocate(h(G%isd:G%ied, G%jsd:G%jed, GV%ke), source=200.0*GV%m_to_H)
    allocate(tr_arr(G%isd:G%ied, G%jsd:G%jed, GV%ke), source=-5.0)
    tr => tr_arr
    call MOM_initialize_tracer_from_Z(h, tr, G, GV, US, fx%PF, "trZ_tracer.nc", "tr", src_var_unit_conversion=2.0)
    call check_remapped(error, fx, tr_arr, 2.0, G%isc+1, G%jsc, "remapped with PLM")
    tr_arr(:,:,:) = -5.0
    call MOM_initialize_tracer_from_Z(h, tr, G, GV, US, fx%PF, "trZ_tracer.nc", "tr", useALEremapping=.true., &
                                      remappingScheme="PCM")
    call check_remapped(error, fx, tr_arr, 1.0, G%isc+1, G%jsc, "remapped with PCM")
  end associate
  call restore_shared_grid(fx, copy)
  call test_fixture_end(fx)
  call remove_files(["trZ_tracer.nc"])
end subroutine test_remap

!> The same remapping when the layer thicknesses are given in height units, which are converted with
!! the vertical grid of the file, and when the file is on the horizontal grid of the model.
subroutine test_remap_z_units(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  real, allocatable, target :: tr_arr(:,:,:) ! The tracer [conc]
  real, pointer :: tr(:,:,:) => NULL() ! A pointer to the tracer [conc]
  real, allocatable :: h(:,:,:) ! The layer thicknesses in height units [Z ~> m]

  call test_fixture_init(fx, "tracer_Z_remap_z", [character(len=60) :: 'Z_INIT_ALE_REMAPPING = True', &
                         'Z_INIT_REMAPPING_USE_OM4_SUBCELLS = False'])
  call write_tracer_file("trZ_tracer.nc", 10, .false., 0.0)
  associate (G => fx%G, GV => fx%GV, US => fx%US)
    allocate(h(G%isd:G%ied, G%jsd:G%jed, GV%ke), source=200.0*US%m_to_Z)
    allocate(tr_arr(G%isd:G%ied, G%jsd:G%jed, GV%ke), source=-5.0)
    tr => tr_arr
    call MOM_initialize_tracer_from_Z(h, tr, G, GV, US, fx%PF, "trZ_tracer.nc", "tr", h_in_Z_units=.true.)
    call check_remapped(error, fx, tr_arr, 1.0, 0, 0, "layers in height units")
    call write_tracer_file("trZ_tracer.nc", 10, .true., 0.0)
    tr_arr(:,:,:) = -5.0
    call MOM_initialize_tracer_from_Z(h, tr, G, GV, US, fx%PF, "trZ_tracer.nc", "tr", h_in_Z_units=.true., &
                                      ongrid=.true.)
    call check_remapped(error, fx, tr_arr, 1.0, 0, 0, "a file on the model grid")
  end associate
  call test_fixture_end(fx)
  call remove_files(["trZ_tracer.nc"])
end subroutine test_remap_z_units

!> A file that is deeper than the ocean, with 15 levels to 1500 m, is cut at the bottom of the ocean at 1000 m,
!! so that the layers have the same values as with a file that reaches the bottom.
subroutine test_deep_file(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  real, allocatable, target :: tr_arr(:,:,:) ! The tracer [conc]
  real, pointer :: tr(:,:,:) => NULL() ! A pointer to the tracer [conc]
  real, allocatable :: h(:,:,:) ! The layer thicknesses [H ~> m or kg m-2]

  call test_fixture_init(fx, "tracer_Z_deep", [character(len=60) :: 'Z_INIT_ALE_REMAPPING = True', &
                         'Z_INIT_REMAPPING_SCHEME = "PLM"'])
  call write_tracer_file("trZ_tracer.nc", 15, .false., 0.0)
  associate (G => fx%G, GV => fx%GV, US => fx%US)
    allocate(h(G%isd:G%ied, G%jsd:G%jed, GV%ke), source=200.0*GV%m_to_H)
    allocate(tr_arr(G%isd:G%ied, G%jsd:G%jed, GV%ke), source=-5.0)
    tr => tr_arr
    call MOM_initialize_tracer_from_Z(h, tr, G, GV, US, fx%PF, "trZ_tracer.nc", "tr")
    call check_remapped(error, fx, tr_arr, 1.0, 0, 0, "a file deeper than the ocean")
  end associate
  call test_fixture_end(fx)
  call remove_files(["trZ_tracer.nc"])
end subroutine test_deep_file

!> A file with 6 levels, to a depth of 600 m, is extended to the bottom of the ocean with the value of its last
!! level, which is 20 - 0.01 * 550 = 14.5 with PCM remapping.  The layers above 600 m are the means of their
!! two levels, 19.0, 17.0 and 15.0 for the first three layers, with the third layer between 400 and 600 m.
subroutine test_shallow_file(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  real, allocatable, target :: tr_arr(:,:,:) ! The tracer [conc]
  real, pointer :: tr(:,:,:) => NULL() ! A pointer to the tracer [conc]
  real, allocatable :: h(:,:,:) ! The layer thicknesses [H ~> m or kg m-2]
  real :: want(5) ! The expected values of the layers [conc]
  integer :: i, j, k

  call test_fixture_init(fx, "tracer_Z_shallow", [character(len=60) :: 'Z_INIT_ALE_REMAPPING = True', &
                         'Z_INIT_REMAPPING_SCHEME = "PCM"'])
  call write_tracer_file("trZ_tracer.nc", 6, .false., 0.0)
  want = [19.0, 17.0, 15.0, 14.5, 14.5]
  associate (G => fx%G, GV => fx%GV, US => fx%US)
    allocate(h(G%isd:G%ied, G%jsd:G%jed, GV%ke), source=200.0*GV%m_to_H)
    allocate(tr_arr(G%isd:G%ied, G%jsd:G%jed, GV%ke), source=-5.0)
    tr => tr_arr
    call MOM_initialize_tracer_from_Z(h, tr, G, GV, US, fx%PF, "trZ_tracer.nc", "tr")
    do k=1,GV%ke ; do j=G%jsc,G%jec ; do i=G%isc,G%iec
      call check_real(error, tr(i,j,k), want(k), rel=.true., thr=1.0e-12, &
                      more="a file shallower than the ocean has the value of its last level below it [conc]")
    enddo ; enddo ; enddo
  end associate
  call test_fixture_end(fx)
  call remove_files(["trZ_tracer.nc"])
end subroutine test_shallow_file

!> With a file on the model grid whose tracer increases by 0.1 per cell to the east, so that the mean over the four
!! columns of a row is 0.15 more than the value of the first, homogenizing sets every column to the mean, which is
!! the profile plus 0.15.  The mean over the rows is the same, because the rows are the same.
subroutine test_homogenize(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  real, allocatable, target :: tr_arr(:,:,:) ! The tracer [conc]
  real, pointer :: tr(:,:,:) => NULL() ! A pointer to the tracer [conc]
  real, allocatable :: h(:,:,:) ! The layer thicknesses [H ~> m or kg m-2]
  integer :: i, j, k

  call test_fixture_init(fx, "tracer_Z_homog", [character(len=60) :: 'Z_INIT_ALE_REMAPPING = True', &
                         'Z_INIT_HOMOGENIZE = False'])
  call write_tracer_file("trZ_tracer.nc", 10, .true., 0.1)
  associate (G => fx%G, GV => fx%GV, US => fx%US)
    allocate(h(G%isd:G%ied, G%jsd:G%jed, GV%ke), source=200.0*GV%m_to_H)
    allocate(tr_arr(G%isd:G%ied, G%jsd:G%jed, GV%ke), source=-5.0)
    tr => tr_arr
    call MOM_initialize_tracer_from_Z(h, tr, G, GV, US, fx%PF, "trZ_tracer.nc", "tr", ongrid=.true.)
    do k=1,GV%ke ; do j=G%jsc,G%jec ; do i=G%isc,G%iec
      call check_real(error, tr(i,j,k), (20.0 - 0.01*(200.0*real(k) - 100.0)) + 0.1*real(i - G%isc), rel=.true., &
                      thr=1.0e-12, more="without homogenizing the tracer keeps its variation to the east [conc]")
    enddo ; enddo ; enddo
    tr_arr(:,:,:) = -5.0
    call MOM_initialize_tracer_from_Z(h, tr, G, GV, US, fx%PF, "trZ_tracer.nc", "tr", ongrid=.true., &
                                      homogenize=.true.)
    do k=1,GV%ke ; do j=G%jsc,G%jec ; do i=G%isc,G%iec
      call check_real(error, tr(i,j,k), (20.0 - 0.01*(200.0*real(k) - 100.0)) + 0.15, rel=.true., thr=1.0e-12, &
                      more="homogenizing sets the tracer to its mean over the domain [conc]")
    enddo ; enddo ; enddo
  end associate
  call test_fixture_end(fx)
  call remove_files(["trZ_tracer.nc"])
end subroutine test_homogenize

end module MOM_tracer_initialization_from_Z_tests
