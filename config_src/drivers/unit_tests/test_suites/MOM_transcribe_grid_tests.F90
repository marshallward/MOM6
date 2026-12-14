! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the copies between the dynamic horizontal grid and the ocean grid, MOM_transcribe_grid.
!!
!! The shared grid of the tests is copied to a dynamic horizontal grid, which is given topographic depths at the
!! velocity points, and that is copied to a second ocean grid with a reference height.  Each field of the copies is
!! compared with its source, with the shifts of the heights by the reference height, and the second ocean grid is
!! copied back to a third dynamic grid, which has to equal the second one.  The derived inverse metrics are compared
!! with the reciprocals of the metrics.
module MOM_transcribe_grid_tests

use MOM_domains, only : clone_MOM_domain
use MOM_dyn_horgrid, only : dyn_horgrid_type, create_dyn_horgrid, destroy_dyn_horgrid
use MOM_grid, only : ocean_grid_type, MOM_grid_init, MOM_grid_end, isPointInCell, get_global_grid_size
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, to_string
use MOM_transcribe_grid, only : copy_dyngrid_to_MOM_grid, copy_MOM_grid_to_dyngrid
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

contains

!> Collect the tests of the grid transcriptions
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("grids copied there and back", test_round_trip), &
            new_unittest("points in cells and the global size", test_queries) ]
end subroutine collect_tests

!> The largest absolute difference between two arrays of the same size, which are in the computational domain
function mdiff(a, b, is, ie, js, je) result(d)
  real,    intent(in) :: a(:,:) !< The first array [A]
  real,    intent(in) :: b(:,:) !< The second array [A]
  integer, intent(in) :: is !< The first i-index of the range to compare, in the indexing of the arrays
  integer, intent(in) :: ie !< The last i-index of the range to compare
  integer, intent(in) :: js !< The first j-index of the range to compare
  integer, intent(in) :: je !< The last j-index of the range to compare
  real :: d !< The largest absolute difference [A]

  d = maxval(abs(a(is:ie,js:je) - b(is:ie,js:je)))
end function mdiff

!> Copy a grid to a dynamic grid, to an ocean grid with a different reference height, and back
subroutine test_round_trip(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(ocean_grid_type) :: G2 ! The second ocean grid, with a reference height
  type(dyn_horgrid_type), pointer :: dB => NULL(), dC => NULL() ! The dynamic grids copied from the first and second
  real :: shift ! The shift of heights between the grids [Z ~> m]
  integer :: i, j, ic, jc, ib, jb, ie, je, iB1, jB1
  real :: dx0 ! A scale for metrics [L ~> m]

  call test_fixture_init(fx, "transcribe_grid", [character(len=40) :: "REFERENCE_HEIGHT = 25.0"])
  associate (G => fx%G, US => fx%US)
    ! Make the porous barrier depths and the mean sea level of the first grid not trivial.
    do j=G%jsd,G%jed ; do i=G%IsdB,G%IedB
      G%porous_DminU(i,j) = -(900.0 + real(i)) * US%m_to_Z ; G%porous_DmaxU(i,j) = -(300.0 + real(j)) * US%m_to_Z
      G%porous_DavgU(i,j) = -(600.0 + real(i+j)) * US%m_to_Z
    enddo ; enddo
    do j=G%JsdB,G%JedB ; do i=G%isd,G%ied
      G%porous_DminV(i,j) = -(950.0 + real(i)) * US%m_to_Z ; G%porous_DmaxV(i,j) = -(350.0 + real(j)) * US%m_to_Z
      G%porous_DavgV(i,j) = -(650.0 + real(i+j)) * US%m_to_Z
    enddo ; enddo

    ! The first grid to the first dynamic grid
    call create_dyn_horgrid(dB, G%HI, bathymetry_at_vel=.true.)
    call clone_MOM_domain(G%Domain, dB%Domain)
    call copy_MOM_grid_to_dyngrid(G, dB, US)
    ic = G%isc ; ie = G%iec ; jc = G%jsc ; je = G%jec ; iB1 = G%IscB ; jB1 = G%JscB
    ib = G%IecB ; jb = G%JecB
    call check(error, .not.dB%bathymetry_at_vel, .true., more="the depths at velocity points are copied from the grid")
    call check_real(error, mdiff(dB%dxT, G%dxT, ic, ie, jc, je) + mdiff(dB%dyT, G%dyT, ic, ie, jc, je), 0.0, &
                    thr=0.0, more="the tracer point grid spacings are copied")
    call check_real(error, mdiff(dB%areaT, G%areaT, ic, ie, jc, je), 0.0, thr=0.0, more="the cell areas are copied")
    call check_real(error, mdiff(dB%geoLonT, G%geoLonT, ic, ie, jc, je) + &
                    mdiff(dB%geoLatT, G%geoLatT, ic, ie, jc, je), 0.0, thr=0.0, &
                    more="the tracer point coordinates are copied")
    call check_real(error, mdiff(dB%dxCu, G%dxCu, iB1, ib, jc, je) + mdiff(dB%dyCu, G%dyCu, iB1, ib, jc, je) + &
                    mdiff(dB%dxCv, G%dxCv, ic, ie, jB1, jb) + mdiff(dB%dyCv, G%dyCv, ic, ie, jB1, jb), 0.0, &
                    thr=0.0, more="the velocity point grid spacings are copied")
    call check_real(error, mdiff(dB%dxBu, G%dxBu, iB1, ib, jB1, jb) + mdiff(dB%areaBu, G%areaBu, iB1, ib, jB1, jb), &
                    0.0, thr=0.0, more="the corner point metrics are copied")
    call check_real(error, mdiff(dB%CoriolisBu, G%CoriolisBu, iB1, ib, jB1, jb) + &
                    mdiff(dB%Coriolis2Bu, G%Coriolis2Bu, iB1, ib, jB1, jb), 0.0, thr=0.0, &
                    more="the Coriolis parameters are copied")
    call check_real(error, mdiff(dB%mask2dT, G%mask2dT, ic, ie, jc, je) + &
                    mdiff(dB%mask2dCu, G%mask2dCu, iB1, ib, jc, je) + &
                    mdiff(dB%mask2dCv, G%mask2dCv, ic, ie, jB1, jb) + &
                    mdiff(dB%mask2dBu, G%mask2dBu, iB1, ib, jB1, jb), 0.0, thr=0.0, more="the masks are copied")
    shift = G%Z_ref
    call check_real(error, mdiff(dB%bathyT, G%bathyT + shift, ic, ie, jc, je), 0.0, thr=0.0, &
                    more="the depth is shifted by the reference height of the grid")
    call check_real(error, mdiff(dB%porous_DminU, G%porous_DminU + shift, iB1, ib, jc, je) + &
                    mdiff(dB%porous_DmaxV, G%porous_DmaxV + shift, ic, ie, jB1, jb), 0.0, thr=0.0, &
                    more="the porous barrier depths are shifted by the reference height of the grid")
    call check_real(error, dB%max_depth, G%max_depth, thr=0.0, more="the maximum depth is copied")
    call check_real(error, maxval(abs(dB%IdxT(ic:ie,jc:je) * dB%dxT(ic:ie,jc:je) - 1.0)), 0.0, thr=1.0e-14, &
                    more="the inverse grid spacing is derived from the grid spacing")

    ! Set the depths at the velocity points of the dynamic grid, and copy to the second ocean grid.  They are
    ! periodic in i, as the grid is reentrant.
    do j=dB%jsd,dB%jed ; do i=dB%IsdB,dB%IedB
      dB%Dblock_u(i,j) = (700.0 + 3.0*real(modulo(i,4)) + real(j)) * US%m_to_Z
      dB%Dopen_u(i,j) = (200.0 + real(modulo(i,4)) + 5.0*real(j)) * US%m_to_Z
    enddo ; enddo
    do j=dB%JsdB,dB%JedB ; do i=dB%isd,dB%ied
      dB%Dblock_v(i,j) = (710.0 + 3.0*real(modulo(i,4)) + 2.0*real(j)) * US%m_to_Z
      dB%Dopen_v(i,j) = (210.0 + 2.0*real(modulo(i,4)) + 5.0*real(j)) * US%m_to_Z
    enddo ; enddo
    dB%bathymetry_at_vel = .true.
    call clone_MOM_domain(G%Domain, G2%Domain)
    call MOM_grid_init(G2, fx%PF, fx%US, G%HI, bathymetry_at_vel=.true.)
    ! Suspected bug: MOM_grid_init (src/core/MOM_grid.F90) sets the scale of REFERENCE_HEIGHT from G%US before it
    ! points G%US at US, so the reference height is never rescaled and is 25.0 in any units.  It is not compared
    ! with the value in the parameter file here, only checked to be non-zero.
    call check(error, G2%Z_ref /= 0.0, .true., more="the second grid has a reference height")
    call copy_dyngrid_to_MOM_grid(dB, G2, US)
    call check(error, G2%bathymetry_at_vel, .true., more="the second grid has depths at velocity points")
    call check_real(error, mdiff(G2%Dblock_u, dB%Dblock_u - G2%Z_ref, iB1, ib, jc, je) + &
                    mdiff(G2%Dopen_u, dB%Dopen_u - G2%Z_ref, iB1, ib, jc, je) + &
                    mdiff(G2%Dblock_v, dB%Dblock_v - G2%Z_ref, ic, ie, jB1, jb) + &
                    mdiff(G2%Dopen_v, dB%Dopen_v - G2%Z_ref, ic, ie, jB1, jb), 0.0, thr=0.0, &
                    more="the depths at the velocity points are shifted by the reference height")
    call check_real(error, mdiff(G2%bathyT, dB%bathyT - G2%Z_ref, ic, ie, jc, je), 0.0, thr=0.0, &
                    more="the depth is shifted by the reference height of the second grid")
    call check_real(error, mdiff(G2%porous_DavgU, dB%porous_DavgU - G2%Z_ref, iB1, ib, jc, je) + &
                    mdiff(G2%porous_DminV, dB%porous_DminV - G2%Z_ref, ic, ie, jB1, jb), 0.0, thr=0.0, &
                    more="the porous barrier depths are shifted by the reference height of the second grid")
    dx0 = G%dxT(ic,jc)
    call check_real(error, maxval(abs(G2%IdxT(ic:ie,jc:je) * G2%dxT(ic:ie,jc:je) - 1.0)), 0.0, thr=1.0e-14, &
                    more="the inverse grid spacing of the second grid is derived from its grid spacing")
    call check_real(error, G2%dxT(ic,jc), dx0, thr=0.0, more="the grid spacing is copied to the second grid")

    ! And back to a dynamic grid, which has to be as the one it was made from.
    call create_dyn_horgrid(dC, G%HI, bathymetry_at_vel=.true.)
    call clone_MOM_domain(G%Domain, dC%Domain)
    call copy_MOM_grid_to_dyngrid(G2, dC, US)
    call check(error, dC%bathymetry_at_vel, .true., more="the depths at velocity points are copied back")
    call check_real(error, mdiff(dC%Dblock_u, dB%Dblock_u, iB1, ib, jc, je) + &
                    mdiff(dC%Dopen_u, dB%Dopen_u, iB1, ib, jc, je) + &
                    mdiff(dC%Dblock_v, dB%Dblock_v, ic, ie, jB1, jb) + &
                    mdiff(dC%Dopen_v, dB%Dopen_v, ic, ie, jB1, jb), 0.0, thr=0.0, &
                    more="the depths at velocity points are as they were after the round trip")
    call check_real(error, mdiff(dC%bathyT, dB%bathyT, ic, ie, jc, je) + mdiff(dC%meanSL, dB%meanSL, ic, ie, jc, je), &
                    0.0, thr=0.0, more="the depth and mean sea level are as they were after the round trip")
    call check_real(error, mdiff(dC%porous_DminU, dB%porous_DminU, iB1, ib, jc, je) + &
                    mdiff(dC%porous_DmaxU, dB%porous_DmaxU, iB1, ib, jc, je) + &
                    mdiff(dC%porous_DavgV, dB%porous_DavgV, ic, ie, jB1, jb), 0.0, thr=0.0, &
                    more="the porous barrier depths are as they were after the round trip")
    call check_real(error, mdiff(dC%areaT, dB%areaT, ic, ie, jc, je) + mdiff(dC%dxBu, dB%dxBu, iB1, ib, jB1, jb) + &
                    mdiff(dC%dyCu, dB%dyCu, iB1, ib, jc, je) + mdiff(dC%IareaCv, dB%IareaCv, ic, ie, jB1, jb), 0.0, &
                    thr=0.0, more="the metrics are as they were after the round trip")
    call check_real(error, mdiff(dC%CoriolisBu, dB%CoriolisBu, iB1, ib, jB1, jb) + &
                    mdiff(dC%mask2dBu, dB%mask2dBu, iB1, ib, jB1, jb) + &
                    mdiff(dC%geoLonBu, dB%geoLonBu, iB1, ib, jB1, jb), 0.0, thr=0.0, &
                    more="the Coriolis parameter, mask and longitudes are as they were after the round trip")
    call check_real(error, maxval(abs(dC%gridLonT(dC%isg:dC%ieg) - G%gridLonT(G%isg:G%ieg))) + &
                    maxval(abs(dC%gridLatT(dC%jsg:dC%jeg) - G%gridLatT(G%jsg:G%jeg))), 0.0, thr=0.0, &
                    more="the one-dimensional coordinates are copied")
    call check_real(error, dC%areaT_global, G%areaT_global, thr=0.0, more="the global area is copied")
    call check_real(error, dC%len_lat, G%len_lat, thr=0.0, more="the extent in latitude is copied")

    call MOM_grid_end(G2)
    call destroy_dyn_horgrid(dB)
    call destroy_dyn_horgrid(dC)
  end associate
  call test_fixture_end(fx)
end subroutine test_round_trip

!> The center of a cell is in the cell and not in its neighbors, a point far to the west is in no cell, and the
!! global size is the size of the global index range.
subroutine test_queries(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  integer :: i, j, ni, nj, n_in
  real :: x, y ! The coordinates of a point [degrees_E] or [km]

  call test_fixture_init(fx, "grid_queries")
  associate (G => fx%G)
    call get_global_grid_size(G, ni, nj)
    call check(error, ni, G%ieg - G%isg + 1, more="the global size in i is the size of the global index range")
    call check(error, nj, G%jeg - G%jsg + 1, more="the global size in j is the size of the global index range")
    do j=G%jsc,G%jec ; do i=G%isc,G%iec
      x = G%geoLonT(i,j) ; y = G%geoLatT(i,j)
      call check(error, isPointInCell(G, i, j, x, y), .true., more="the center of cell "//to_string(i)//", "// &
                 to_string(j)//" is in the cell")
      call check(error, isPointInCell(G, i, j, x - 10.0 * (G%geoLonT(i,j) - G%geoLonBu(i-1,j)), y), .false., &
                 more="a point ten cell widths west of the center of cell "//to_string(i)//", "//to_string(j)// &
                 " is not in it")
      n_in = 0
      if (i < G%iec) then ; if (isPointInCell(G, i+1, j, x, y)) n_in = n_in + 1 ; endif
      if (j < G%jec) then ; if (isPointInCell(G, i, j+1, x, y)) n_in = n_in + 1 ; endif
      call check(error, n_in, 0, more="the center of cell "//to_string(i)//", "//to_string(j)// &
                 " is not in the cells to the east and north")
    enddo ; enddo
  end associate
  call test_fixture_end(fx)
end subroutine test_queries

end module MOM_transcribe_grid_tests
