! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the HYCOM-derived PLM, PPM and WENO reconstruction coefficients in MOM_hybgen_remap.
!!
!! All of the routines work on a column of cell averages s(k) on layers of thickness h(k), from the top
!! down.  With the unit conversion factors being absent here, thicknesses are in arbitrary units [H] and
!! the scalars in arbitrary units [A].  The tests use cell averages of linear functions of position,
!! for which the reconstructions are exact where they are documented to be, and a few columns that are
!! monotone, oscillatory or step-like, for which only the limiter properties are examined.  The PPM and
!! WENO edge values are tested via the parabola that they imply, P(x) = al + x*(da + a6*(1-x)) for
!! x in [0,1] across a cell, where da = ar - al and a6 = 6*s - 3*(al + ar).  This parabola has the cell
!! mean s by construction, and it is monotonic within the cell if and only if |a6| <= |da|.
module MOM_hybgen_remap_tests

use MOM_hybgen_remap, only : hybgen_plm_coefs, hybgen_ppm_coefs, hybgen_weno_coefs
use Recon1d_PLM_hybgen, only : PLM_hybgen
use Recon1d_PPM_hybgen_v1, only : PPM_hybgen_v1
use Recon1d_PPM_CWK, only : PPM_CWK
use MOM_remapping, only : remapping_CS, initialize_remapping, remapping_core_h, end_remapping
use testdrive, only : error_type, new_unittest, unittest_type, to_string
use MOM_testdrive_utils, only : check, check_real, check_real_array

implicit none ; private

public :: collect_tests

integer, parameter :: nk = 8 !< The number of layers in the standard test columns [nondim]
!> A negligible thickness that is smaller than all of the layers in the test columns [H]
real, parameter :: thin = 1.0e-6
!> The tolerance for results that should be exact up to a small number of round-off errors in
!! quantities of order 10 [A]
real, parameter :: tol = 1.0e-12
!> The standard nonuniform layer thicknesses [H]
real, parameter :: dp_nu(nk) = [1.0, 2.0, 0.5, 1.5, 3.0, 1.0, 0.7, 2.2]
!> A smooth, monotonically increasing column of cell averages [A]
real, parameter :: s_mono(nk) = [1.0, 1.4, 2.5, 3.1, 3.3, 4.8, 5.0, 7.0]
!> An oscillatory column of cell averages [A]
real, parameter :: s_osc(nk) = [0.3, 1.2, 0.8, 2.9, 2.0, 2.4, -1.0, 0.5]
!> A column of cell averages with sharp jumps that is monotonic [A]
real, parameter :: s_sharp(nk) = [0.0, 0.0, 0.1, 5.0, 5.1, 5.1, 5.3, 9.0]

contains

!> Collect the tests of the hybgen reconstruction coefficients.
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("PLM constant data have zero slopes", test_plm_constant), &
    new_unittest("PLM is exact for linear data on nonuniform grids", test_plm_linear), &
    new_unittest("PLM limiter hand-calculated slopes", test_plm_hand), &
    new_unittest("PLM edge values do not create new extrema", test_plm_no_new_extrema), &
    new_unittest("PLM PCM_lay and thin layers have zero slope", test_plm_pcm_thin), &
    new_unittest("PLM is symmetric under reversing the column", test_plm_reversal), &
    new_unittest("PLM treats multiple fields independently", test_plm_fields), &
    new_unittest("PPM constant data have constant edges", test_ppm_constant), &
    new_unittest("PPM is exact for linear data on uniform and nonuniform grids", test_ppm_linear), &
    new_unittest("PPM step and extremum data use PCM", test_ppm_step_extremum), &
    new_unittest("PPM parabolas are monotonic", test_ppm_monotone), &
    new_unittest("PPM PCM_lay and thin layers use PCM", test_ppm_pcm_thin), &
    new_unittest("PPM is symmetric under reversing the column", test_ppm_reversal), &
    new_unittest("WENO constant data have constant edges", test_weno_constant), &
    new_unittest("WENO is exact for linear data on uniform and nonuniform grids", test_weno_linear), &
    new_unittest("WENO step and extremum data use PCM", test_weno_step_extremum), &
    new_unittest("WENO parabolas are monotonic", test_weno_monotone), &
    new_unittest("WENO PCM_lay and thin layers use PCM", test_weno_pcm_thin), &
    new_unittest("WENO is symmetric under reversing the column", test_weno_reversal), &
    new_unittest("PLM_hybgen reconstruction agrees with hybgen_plm_coefs", test_plm_vs_recon1d), &
    new_unittest("PPM_hybgen_v1 reconstruction agrees with hybgen_ppm_coefs for linear data", test_ppm_vs_recon1d), &
    new_unittest("PPM consistency check flags damaged reconstructions", test_ppm_check), &
    new_unittest("PPM_CWK position of a value in a cell with equal edge values", test_ppm_cwk_flat_cell), &
    new_unittest("Remapping with the hybgen schemes conserves the column integral", test_remap_conservation) ]
end subroutine collect_tests

!> Return the cell-center positions of a column with layer thicknesses dp, starting from the top at 0 [H]
subroutine cell_centers(dp, xc, xi)
  real, intent(in)  :: dp(nk) !< Layer thicknesses [H]
  real, intent(out) :: xc(nk) !< Cell center positions [H]
  real, intent(out) :: xi(nk+1) !< Interface positions [H]
  integer :: k

  xi(1) = 0.0
  do k=1,nk
    xi(k+1) = xi(k) + dp(k)
    xc(k) = 0.5*(xi(k) + xi(k+1))
  enddo
end subroutine cell_centers

!> Return the column s(k) = a + g*xc(k), the cell averages of a linear function [A]
subroutine linear_column(dp, a, g, s, xi)
  real, intent(in)  :: dp(nk) !< Layer thicknesses [H]
  real, intent(in)  :: a !< The value of the linear function at the surface [A]
  real, intent(in)  :: g !< The gradient of the linear function [A H-1]
  real, intent(out) :: s(nk) !< The cell averages of the linear function [A]
  real, intent(out) :: xi(nk+1) !< Interface positions [H]
  real :: xc(nk) ! Cell center positions [H]

  call cell_centers(dp, xc, xi)
  s(:) = a + g*xc(:)
end subroutine linear_column

!> Return the reverse of a column
function reversed(x) result(r)
  real, intent(in) :: x(nk) !< A column [arbitrary]
  real :: r(nk) !< The column in the opposite order [arbitrary]
  integer :: k

  do k=1,nk ; r(k) = x(nk+1-k) ; enddo
end function reversed

!> Check that a column of PPM or WENO edge values is the PCM reconstruction of s
subroutine check_pcm_edges(error, edges, s, label)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  real,             intent(in) :: edges(nk,2) !< The edge values [A]
  real,             intent(in) :: s(nk) !< The cell averages [A]
  character(len=*), intent(in) :: label !< A description of the case

  call check_real_array(error, edges(:,1), s, more=label//" left edges", thr=0.0)
  call check_real_array(error, edges(:,2), s, more=label//" right edges", thr=0.0)
end subroutine check_pcm_edges

!> Check that the parabolas implied by a set of edge values are monotonic and lie between the edge values
subroutine check_parabolas(error, edges, s, label)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  real,             intent(in) :: edges(nk,2) !< The edge values [A]
  real,             intent(in) :: s(nk) !< The cell averages [A]
  character(len=*), intent(in) :: label !< A description of the case
  real :: da, a6 ! The edge difference and the parabola curvature measure [A]
  integer :: k

  do k=1,nk
    da = edges(k,2) - edges(k,1)
    a6 = 6.0*s(k) - 3.0*(edges(k,1) + edges(k,2))
    ! The bound |a6| <= |da| is met with equality in the limited cells, so a relative tolerance of a
    ! few round-off errors in terms of size 10 is needed.
    call check_real(error, max(abs(a6) - abs(da), 0.0), 0.0, thr=tol, &
                    more=label//" |a6| > |da| in layer "//to_string(k))
    ! The cell mean must lie between the edge values for a monotonic parabola.
    call check_real(error, max(-(s(k) - edges(k,1))*(edges(k,2) - s(k)), 0.0), 0.0, thr=tol, &
                    more=label//" mean outside edge values in layer "//to_string(k))
  enddo
end subroutine check_parabolas


! ---------------------------------------------------------------------------------------------------
! PLM tests
! ---------------------------------------------------------------------------------------------------

!> Constant data have zero slopes everywhere
subroutine test_plm_constant(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: s(nk,1), slope(nk,1) ! Cell averages and PLM slopes [A]

  s(:,1) = 3.25
  call hybgen_plm_coefs(s, dp_nu, slope, nk, 1, thin)
  call check_real_array(error, slope(:,1), [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0], more="constant data", thr=0.0)
end subroutine test_plm_constant

!> The slope times the cell width is G*dp for cell averages of a linear function G*x, on any grid, because
!! the centered estimate qcen*(s(k+1)-s(k-1)) has qcen equal to dp(k) divided by the distance between the
!! centers of the adjacent cells, and the one-sided estimates, which are twice the difference to a
!! neighbor, are always larger than this.  The end layers are PCM.
subroutine test_plm_linear(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: s(nk,1), slope(nk,1) ! Cell averages and PLM slopes [A]
  real :: xi(nk+1) ! Interface positions [H]
  real :: expected(nk) ! The expected slopes [A]
  real :: g ! The gradient [A H-1]
  integer :: ig

  do ig=1,2
    g = 0.7 ; if (ig==2) g = -1.3
    call linear_column(dp_nu, 2.0, g, s(:,1), xi)
    call hybgen_plm_coefs(s, dp_nu, slope, nk, 1, thin)
    expected(:) = g*dp_nu(:) ; expected(1) = 0.0 ; expected(nk) = 0.0
    call check_real_array(error, slope(:,1), expected, more="nonuniform linear data", thr=tol)
    ! A uniform grid
    call linear_column([1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0], 2.0, g, s(:,1), xi)
    call hybgen_plm_coefs(s, [1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0], slope, nk, 1, thin)
    expected(:) = g ; expected(1) = 0.0 ; expected(nk) = 0.0
    call check_real_array(error, slope(:,1), expected, more="uniform linear data", thr=tol)
  enddo
end subroutine test_plm_linear

!> Hand calculated cases for the monotonized central-difference limiter on a uniform grid with dp=1, where
!! ztop = 2*(s(k)-s(k-1)), zbot = 2*(s(k+1)-s(k)), zcen = 0.5*(s(k+1)-s(k-1)) and the slope is the one of
!! smallest magnitude if ztop and zbot have the same sign, and zero otherwise.
subroutine test_plm_hand(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: s(4,1), slope(4,1) ! Cell averages and PLM slopes [A]
  real, parameter :: dp4(4) = [1.0, 1.0, 1.0, 1.0] ! Layer thicknesses [H]

  ! Central difference limited: k=2: ztop=2, zbot=4, zcen=1.5 -> 1.5.  k=3: ztop=4, zbot=2, zcen=1.5 -> 1.5
  s(:,1) = [0.0, 1.0, 3.0, 4.0]
  call hybgen_plm_coefs(s, dp4, slope, 4, 1, thin)
  call check_real_array(error, slope(:,1), [0.0, 1.5, 1.5, 0.0], more="central slope", thr=1.0e-14)
  ! One-sided limited: k=2: ztop=0.2, zbot=9.8, zcen=2.5 -> 0.2.  k=3: ztop=9.8, zbot=0.2 -> 0.2
  s(:,1) = [0.0, 0.1, 5.0, 5.1]
  call hybgen_plm_coefs(s, dp4, slope, 4, 1, thin)
  call check_real_array(error, slope(:,1), [0.0, 0.2, 0.2, 0.0], more="one-sided slope", thr=1.0e-14)
  ! Decreasing data give negative slopes of the same magnitude
  s(:,1) = [4.0, 3.0, 1.0, 0.0]
  call hybgen_plm_coefs(s, dp4, slope, 4, 1, thin)
  call check_real_array(error, slope(:,1), [0.0, -1.5, -1.5, 0.0], more="decreasing slope", thr=1.0e-14)
  ! Local extrema have no slope
  s(:,1) = [0.0, 2.0, 1.0, 3.0]
  call hybgen_plm_coefs(s, dp4, slope, 4, 1, thin)
  call check_real_array(error, slope(:,1), [0.0, 0.0, 0.0, 0.0], more="extrema", thr=0.0)
  ! A plateau next to a change (ztop = 0) also has no slope
  s(:,1) = [1.0, 1.0, 2.0, 3.0]
  call hybgen_plm_coefs(s, dp4, slope, 4, 1, thin)
  call check_real_array(error, slope(:,1), [0.0, 0.0, 1.0, 0.0], more="plateau", thr=1.0e-14)
end subroutine test_plm_hand

!> The PLM edge values s -/+ slope/2 stay within the range of the cell and its two neighbors, and
!! are between the cell mean and the neighbors' means.
subroutine test_plm_no_new_extrema(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: s(nk,1), slope(nk,1) ! Cell averages and PLM slopes [A]
  real :: top, bot ! The edge values at the top and bottom of a layer [A]
  real :: viol ! The largest violation of the bounds [A]
  integer :: ic, k

  do ic=1,3
    if (ic==1) s(:,1) = s_mono
    if (ic==2) s(:,1) = s_osc
    if (ic==3) s(:,1) = s_sharp
    call hybgen_plm_coefs(s, dp_nu, slope, nk, 1, thin)
    viol = 0.0
    do k=2,nk-1
      top = s(k,1) - 0.5*slope(k,1) ; bot = s(k,1) + 0.5*slope(k,1)
      viol = max(viol, min(top, bot) - max(s(k,1), min(s(k-1,1), s(k+1,1))))
      viol = max(viol, min(s(k,1), min(s(k-1,1), s(k+1,1))) - min(top, bot))
      viol = max(viol, max(top, bot) - max(s(k-1,1), max(s(k,1), s(k+1,1))))
      ! The edge value towards a neighbor must be between this cell mean and the neighbor mean.
      viol = max(viol, (top - s(k,1))*(top - s(k-1,1)))
      viol = max(viol, (bot - s(k,1))*(bot - s(k+1,1)))
    enddo
    call check_real(error, viol, 0.0, thr=1.0e-14, more="PLM extrema violation, column "//to_string(ic))
  enddo
end subroutine test_plm_no_new_extrema

!> PCM_lay layers and layers that are no thicker than thin have zero slope, and the other layers are
!! unchanged.  The coefficients in a layer with no thickness do not depend on how the layer is flagged.
subroutine test_plm_pcm_thin(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: s(nk,1), slope(nk,1), slope_ref(nk,1) ! Cell averages and PLM slopes [A]
  real :: dp(nk) ! Layer thicknesses [H]
  logical :: pcm(nk) ! True for layers to be reconstructed with PCM
  real :: expected(nk) ! The expected slopes [A]

  s(:,1) = s_mono
  call hybgen_plm_coefs(s, dp_nu, slope_ref, nk, 1, thin)
  pcm(:) = .false. ; pcm(3) = .true. ; pcm(5) = .true.
  call hybgen_plm_coefs(s, dp_nu, slope, nk, 1, thin, PCM_lay=pcm)
  expected(:) = slope_ref(:,1) ; expected(3) = 0.0 ; expected(5) = 0.0
  call check_real_array(error, slope(:,1), expected, more="PCM_lay layers 3 and 5", thr=0.0)
  ! An all-false PCM_lay is the same as no PCM_lay.
  pcm(:) = .false.
  call hybgen_plm_coefs(s, dp_nu, slope, nk, 1, thin, PCM_lay=pcm)
  call check_real_array(error, slope(:,1), slope_ref(:,1), more="all-false PCM_lay", thr=0.0)
  ! A massless layer, and one exactly at thin, have no slope, but the other layers are still finite.
  dp(:) = dp_nu ; dp(4) = 0.0 ; dp(6) = thin
  call hybgen_plm_coefs(s, dp, slope, nk, 1, thin)
  call check_real(error, slope(4,1), 0.0, thr=0.0, more="massless layer")
  call check_real(error, slope(6,1), 0.0, thr=0.0, more="layer with dpi == thin")
  ! Layers 1, 2 and 8 do not neighbor the changed layers, so their slopes are those of the original column.
  call check_real_array(error, slope([1,2,8],1), slope_ref([1,2,8],1), thr=0.0, &
                        more="slopes away from the massless and thin layers")
  ! The slopes with a thicker thin are those of the original for the layers that are unaffected.
  call hybgen_plm_coefs(s, dp_nu, slope, nk, 1, 0.6)
  call check_real(error, slope(3,1), 0.0, thr=0.0, more="layer 3 (0.5 thick) with thin=0.6")
  call check_real(error, slope(2,1), slope_ref(2,1), thr=0.0, more="layer 2 is unaffected by thin=0.6")
end subroutine test_plm_pcm_thin

!> Reversing the column reverses the slopes, with a change of sign.
subroutine test_plm_reversal(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: s(nk,1), sr(nk,1), slope(nk,1), slope_r(nk,1) ! Cell averages and PLM slopes [A]
  integer :: ic

  do ic=1,3
    if (ic==1) s(:,1) = s_mono
    if (ic==2) s(:,1) = s_osc
    if (ic==3) s(:,1) = s_sharp
    sr(:,1) = reversed(s(:,1))
    call hybgen_plm_coefs(s, dp_nu, slope, nk, 1, thin)
    call hybgen_plm_coefs(sr, reversed(dp_nu), slope_r, nk, 1, thin)
    call check_real_array(error, reversed(slope_r(:,1)), -slope(:,1), thr=1.0e-14, &
                          more="reversed column "//to_string(ic))
  enddo
end subroutine test_plm_reversal

!> Several fields are processed independently, and match the results of single-field calls.
subroutine test_plm_fields(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: s(nk,3), slope(nk,3), slope1(nk,1) ! Cell averages and PLM slopes [A]
  integer :: i

  s(:,1) = s_mono ; s(:,2) = s_osc ; s(:,3) = s_sharp
  call hybgen_plm_coefs(s, dp_nu, slope, nk, 3, thin)
  do i=1,3
    call hybgen_plm_coefs(s(:,i:i), dp_nu, slope1, nk, 1, thin)
    call check_real_array(error, slope(:,i), slope1(:,1), thr=0.0, more="field "//to_string(i))
  enddo
end subroutine test_plm_fields

! ---------------------------------------------------------------------------------------------------
! PPM tests
! ---------------------------------------------------------------------------------------------------

!> Constant data give constant edges
subroutine test_ppm_constant(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: s(nk,1), edges(nk,2,1) ! Cell averages and PPM edge values [A]

  s(:,1) = -2.5
  call hybgen_ppm_coefs(s, dp_nu, edges, nk, 1, thin)
  call check_pcm_edges(error, edges(:,:,1), s(:,1), "constant data")
end subroutine test_ppm_constant

!> The explicit fourth-order edge value estimate and Colella's slope estimate are exact for cell averages
!! of a linear function, even with nonuniform layers (as(k) = G*dp(k)), and the monotonicity limiter does
!! nothing because a6 = 0.  The end layers and the outer sides of the next layers in are PCM-like, so the
!! interior layers 3 to nk-2 are examined.  On a smooth parabola this is exact to higher order.
subroutine test_ppm_linear(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: s(nk,1), edges(nk,2,1) ! Cell averages and PPM edge values [A]
  real :: xi(nk+1) ! Interface positions [H]
  real :: dp(nk) ! Layer thicknesses [H]
  real :: g ! The gradient [A H-1]
  integer :: ig, ig2, k

  do ig2=1,2
    dp(:) = dp_nu ; if (ig2==2) dp(:) = 1.0
    do ig=1,2
      g = 0.7 ; if (ig==2) g = -1.3
      call linear_column(dp, 2.0, g, s(:,1), xi)
      call hybgen_ppm_coefs(s, dp, edges, nk, 1, thin)
      do k=3,nk-2
        call check_real(error, edges(k,1,1), 2.0 + g*xi(k), thr=tol, &
                        more="top edge, layer "//to_string(k)//" grid "//to_string(ig2))
        call check_real(error, edges(k,2,1), 2.0 + g*xi(k+1), thr=tol, &
                        more="bottom edge, layer "//to_string(k)//" grid "//to_string(ig2))
      enddo
      ! The end layers are PCM
      call check_real(error, edges(1,1,1), s(1,1), thr=0.0, more="top layer left")
      call check_real(error, edges(1,2,1), s(1,1), thr=0.0, more="top layer right")
      call check_real(error, edges(nk,1,1), s(nk,1), thr=0.0, more="bottom layer left")
      call check_real(error, edges(nk,2,1), s(nk,1), thr=0.0, more="bottom layer right")
    enddo
  enddo
end subroutine test_ppm_linear

!> A monotone step, and a column with a local extremum in every interior layer, have PCM edges, as
!! the limiter flattens any layer for which (s(k+1)-s(k))*(s(k)-s(k-1)) <= 0.
subroutine test_ppm_step_extremum(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: s(nk,1), edges(nk,2,1) ! Cell averages and PPM edge values [A]

  s(:,1) = [0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0]
  call hybgen_ppm_coefs(s, dp_nu, edges, nk, 1, thin)
  call check_pcm_edges(error, edges(:,:,1), s(:,1), "step")
  s(:,1) = [1.0, 3.0, 2.0, 4.0, 1.0, 5.0, 0.0, 2.0]
  call hybgen_ppm_coefs(s, dp_nu, edges, nk, 1, thin)
  call check_pcm_edges(error, edges(:,:,1), s(:,1), "alternating")
end subroutine test_ppm_step_extremum

!> The reconstructions are monotone in each layer, with the cell mean lying between the edge values,
!! for monotone, oscillatory and sharp columns.
subroutine test_ppm_monotone(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: s(nk,1), edges(nk,2,1) ! Cell averages and PPM edge values [A]
  integer :: ic

  do ic=1,3
    if (ic==1) s(:,1) = s_mono
    if (ic==2) s(:,1) = s_osc
    if (ic==3) s(:,1) = s_sharp
    call hybgen_ppm_coefs(s, dp_nu, edges, nk, 1, thin)
    call check_parabolas(error, edges(:,:,1), s(:,1), "PPM column "//to_string(ic))
  enddo
end subroutine test_ppm_monotone

!> Layers marked PCM_lay, massless layers and layers at thin have PCM edges.
subroutine test_ppm_pcm_thin(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: s(nk,1), edges(nk,2,1), edges_ref(nk,2,1) ! Cell averages and PPM edge values [A]
  real :: dp(nk) ! Layer thicknesses [H]
  logical :: pcm(nk) ! True for layers to be reconstructed with PCM
  integer :: k

  s(:,1) = s_mono
  call hybgen_ppm_coefs(s, dp_nu, edges_ref, nk, 1, thin)
  pcm(:) = .false. ; pcm(4) = .true.
  call hybgen_ppm_coefs(s, dp_nu, edges, nk, 1, thin, PCM_lay=pcm)
  call check_real(error, edges(4,1,1), s(4,1), thr=0.0, more="PCM_lay layer 4, top")
  call check_real(error, edges(4,2,1), s(4,1), thr=0.0, more="PCM_lay layer 4, bottom")
  call check_parabolas(error, edges(:,:,1), s(:,1), "PPM with PCM_lay")
  ! An all-false PCM_lay is the same as no PCM_lay.
  pcm(:) = .false.
  call hybgen_ppm_coefs(s, dp_nu, edges, nk, 1, thin, PCM_lay=pcm)
  do k=1,2
    call check_real_array(error, edges(:,k,1), edges_ref(:,k,1), thr=0.0, more="all-false PCM_lay")
  enddo
  ! A massless layer, or one that is exactly at thin, is PCM, and the other layers stay finite and monotone.
  dp(:) = dp_nu ; dp(4) = 0.0 ; dp(6) = thin
  call hybgen_ppm_coefs(s, dp, edges, nk, 1, thin)
  call check_real(error, edges(4,1,1), s(4,1), thr=0.0, more="massless layer, top")
  call check_real(error, edges(4,2,1), s(4,1), thr=0.0, more="massless layer, bottom")
  call check_real(error, edges(6,1,1), s(6,1), thr=0.0, more="layer at thin, top")
  call check_real(error, edges(6,2,1), s(6,1), thr=0.0, more="layer at thin, bottom")
  call check_parabolas(error, edges(:,:,1), s(:,1), "PPM with thin layers")
end subroutine test_ppm_pcm_thin

!> Reversing the column swaps the top and bottom edge values.
subroutine test_ppm_reversal(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: s(nk,1), sr(nk,1), edges(nk,2,1), edges_r(nk,2,1) ! Cell averages and PPM edge values [A]
  integer :: ic

  do ic=1,3
    if (ic==1) s(:,1) = s_mono
    if (ic==2) s(:,1) = s_osc
    if (ic==3) s(:,1) = s_sharp
    sr(:,1) = reversed(s(:,1))
    call hybgen_ppm_coefs(s, dp_nu, edges, nk, 1, thin)
    call hybgen_ppm_coefs(sr, reversed(dp_nu), edges_r, nk, 1, thin)
    call check_real_array(error, reversed(edges_r(:,2,1)), edges(:,1,1), thr=tol, &
                          more="reversed top edges, column "//to_string(ic))
    call check_real_array(error, reversed(edges_r(:,1,1)), edges(:,2,1), thr=tol, &
                          more="reversed bottom edges, column "//to_string(ic))
  enddo
end subroutine test_ppm_reversal

! ---------------------------------------------------------------------------------------------------
! WENO tests
! ---------------------------------------------------------------------------------------------------

!> Constant data give constant edges
subroutine test_weno_constant(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: s(nk,1), edges(nk,2,1) ! Cell averages and WENO edge values [A]

  s(:,1) = -2.5
  call hybgen_weno_coefs(s, dp_nu, edges, nk, 1, thin)
  call check_pcm_edges(error, edges(:,:,1), s(:,1), "constant data")
end subroutine test_weno_constant

!> For cell averages of a linear function, the WENO edge estimates in each layer are the exact interface
!! values with no curvature, and the weighted average of the two estimates at an interface between two
!! non-PCM layers is the exact interface value.  The first and last interior layers are affected by the
!! PCM end layers, so layers 3 to nk-2 are examined.
subroutine test_weno_linear(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: s(nk,1), edges(nk,2,1) ! Cell averages and WENO edge values [A]
  real :: xi(nk+1) ! Interface positions [H]
  real :: dp(nk) ! Layer thicknesses [H]
  real :: g ! The gradient [A H-1]
  integer :: ig, ig2, k

  do ig2=1,2
    dp(:) = dp_nu ; if (ig2==2) dp(:) = 1.0
    do ig=1,2
      g = 0.7 ; if (ig==2) g = -1.3
      call linear_column(dp, 2.0, g, s(:,1), xi)
      call hybgen_weno_coefs(s, dp, edges, nk, 1, thin)
      do k=3,nk-2
        call check_real(error, edges(k,1,1), 2.0 + g*xi(k), thr=tol, &
                        more="top edge, layer "//to_string(k)//" grid "//to_string(ig2))
        call check_real(error, edges(k,2,1), 2.0 + g*xi(k+1), thr=tol, &
                        more="bottom edge, layer "//to_string(k)//" grid "//to_string(ig2))
      enddo
      call check_real(error, edges(1,1,1), s(1,1), thr=0.0, more="top layer left")
      call check_real(error, edges(nk,2,1), s(nk,1), thr=0.0, more="bottom layer right")
    enddo
  enddo
end subroutine test_weno_linear

!> A sharp monotone step is preserved as PCM (the limited slopes at the edges next to a plateau vanish),
!! and layers at a local extremum of the data are PCM.
subroutine test_weno_step_extremum(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: s(nk,1), edges(nk,2,1) ! Cell averages and WENO edge values [A]

  s(:,1) = [0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0]
  call hybgen_weno_coefs(s, dp_nu, edges, nk, 1, thin)
  call check_pcm_edges(error, edges(:,:,1), s(:,1), "step")
  s(:,1) = [1.0, 3.0, 2.0, 4.0, 1.0, 5.0, 0.0, 2.0]
  call hybgen_weno_coefs(s, dp_nu, edges, nk, 1, thin)
  call check_pcm_edges(error, edges(:,:,1), s(:,1), "alternating")
end subroutine test_weno_step_extremum

!> The final limiting of the WENO edge values leaves monotone parabolas whose mean lies between the edges.
subroutine test_weno_monotone(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: s(nk,1), edges(nk,2,1) ! Cell averages and WENO edge values [A]
  integer :: ic

  do ic=1,3
    if (ic==1) s(:,1) = s_mono
    if (ic==2) s(:,1) = s_osc
    if (ic==3) s(:,1) = s_sharp
    call hybgen_weno_coefs(s, dp_nu, edges, nk, 1, thin)
    call check_parabolas(error, edges(:,:,1), s(:,1), "WENO column "//to_string(ic))
  enddo
end subroutine test_weno_monotone

!> Layers marked PCM_lay, massless layers and layers at thin have PCM edges.
subroutine test_weno_pcm_thin(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: s(nk,1), edges(nk,2,1), edges_ref(nk,2,1) ! Cell averages and WENO edge values [A]
  real :: dp(nk) ! Layer thicknesses [H]
  logical :: pcm(nk) ! True for layers to be reconstructed with PCM
  integer :: k

  s(:,1) = s_mono
  call hybgen_weno_coefs(s, dp_nu, edges_ref, nk, 1, thin)
  pcm(:) = .false. ; pcm(4) = .true.
  call hybgen_weno_coefs(s, dp_nu, edges, nk, 1, thin, PCM_lay=pcm)
  call check_real(error, edges(4,1,1), s(4,1), thr=0.0, more="PCM_lay layer 4, top")
  call check_real(error, edges(4,2,1), s(4,1), thr=0.0, more="PCM_lay layer 4, bottom")
  call check_parabolas(error, edges(:,:,1), s(:,1), "WENO with PCM_lay")
  pcm(:) = .false.
  call hybgen_weno_coefs(s, dp_nu, edges, nk, 1, thin, PCM_lay=pcm)
  do k=1,2
    call check_real_array(error, edges(:,k,1), edges_ref(:,k,1), thr=0.0, more="all-false PCM_lay")
  enddo
  dp(:) = dp_nu ; dp(4) = 0.0 ; dp(6) = thin
  call hybgen_weno_coefs(s, dp, edges, nk, 1, thin)
  call check_real(error, edges(4,1,1), s(4,1), thr=0.0, more="massless layer, top")
  call check_real(error, edges(4,2,1), s(4,1), thr=0.0, more="massless layer, bottom")
  call check_real(error, edges(6,1,1), s(6,1), thr=0.0, more="layer at thin, top")
  call check_real(error, edges(6,2,1), s(6,1), thr=0.0, more="layer at thin, bottom")
  call check_parabolas(error, edges(:,:,1), s(:,1), "WENO with thin layers")
end subroutine test_weno_pcm_thin

!> Reversing the column swaps the top and bottom edge values.
subroutine test_weno_reversal(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: s(nk,1), sr(nk,1), edges(nk,2,1), edges_r(nk,2,1) ! Cell averages and WENO edge values [A]
  integer :: ic

  do ic=1,3
    if (ic==1) s(:,1) = s_mono
    if (ic==2) s(:,1) = s_osc
    if (ic==3) s(:,1) = s_sharp
    sr(:,1) = reversed(s(:,1))
    call hybgen_weno_coefs(s, dp_nu, edges, nk, 1, thin)
    call hybgen_weno_coefs(sr, reversed(dp_nu), edges_r, nk, 1, thin)
    call check_real_array(error, reversed(edges_r(:,2,1)), edges(:,1,1), thr=tol, &
                          more="reversed top edges, column "//to_string(ic))
    call check_real_array(error, reversed(edges_r(:,1,1)), edges(:,2,1), thr=tol, &
                          more="reversed bottom edges, column "//to_string(ic))
  enddo
end subroutine test_weno_reversal

! ---------------------------------------------------------------------------------------------------
! Consistency tests
! ---------------------------------------------------------------------------------------------------

!> The PLM_hybgen reconstruction was refactored from hybgen_plm_coefs, and stores the slope times width
!! in slp, so the two should agree.
subroutine test_plm_vs_recon1d(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(PLM_hybgen) :: r ! The reconstruction being compared
  real :: s(nk,1), slope(nk,1) ! Cell averages and PLM slopes [A]
  integer :: ic

  do ic=1,3
    if (ic==1) s(:,1) = s_mono
    if (ic==2) s(:,1) = s_osc
    if (ic==3) s(:,1) = s_sharp
    call hybgen_plm_coefs(s, dp_nu, slope, nk, 1, thin)
    call r%init(nk, h_neglect=thin)
    call r%reconstruct(dp_nu, s(:,1))
    call check_real_array(error, r%slp(:), slope(:,1), thr=1.0e-14, more="PLM_hybgen column "//to_string(ic))
  enddo
end subroutine test_plm_vs_recon1d

!> The PPM_hybgen_v1 reconstruction, which reproduces the PPM_HYBGEN scheme, applies a second set of
!! limiters after hybgen_ppm_coefs, so only cases where the original has no limiting, i.e. cell
!! averages of linear data, are required to agree.
subroutine test_ppm_vs_recon1d(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(PPM_hybgen_v1) :: r ! The reconstruction being compared
  real :: s(nk,1), edges(nk,2,1) ! Cell averages and PPM edge values [A]
  real :: xi(nk+1) ! Interface positions [H]
  integer :: k

  call linear_column(dp_nu, 2.0, 0.7, s(:,1), xi)
  call hybgen_ppm_coefs(s, dp_nu, edges, nk, 1, thin)
  call r%init(nk, h_neglect=thin)
  call r%reconstruct(dp_nu, s(:,1))
  do k=3,nk-2
    call check_real(error, r%ul(k), edges(k,1,1), thr=tol, more="left edge, layer "//to_string(k))
    call check_real(error, r%ur(k), edges(k,2,1), thr=tol, more="right edge, layer "//to_string(k))
  enddo
end subroutine test_ppm_vs_recon1d

!> The consistency check of a PPM reconstruction reports nothing for an intact reconstruction of monotonic data, a
!! mismatch with the cell means, an extremum inside the first cell (unless the end cells are not checked) and an
!! edge value of an interior cell that is outside the neighboring cell means.  The debugging flag is also set.
subroutine test_ppm_check(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(PPM_hybgen_v1) :: r ! The reconstruction being checked
  real :: u(5), h(5) ! Cell means [A] and widths [H]
  real :: ul1, ur3 ! The saved edge values [A]

  h(:) = 1.0 ; u = [1.0, 2.0, 3.0, 4.0, 5.0]
  call r%init(5, h_neglect=thin)
  call r%reconstruct(h, u)
  call check(error, .not. r%check_reconstruction(h, u), more="an intact reconstruction of monotonic data passes")
  call check(error, r%check_reconstruction(h, u + [0.0, 0.0, 1.0e-3, 0.0, 0.0]), &
             more="cell means that differ from the reconstructed ones are flagged")
  ul1 = r%ul(1)
  r%ul(1) = u(1) + 2.0 ! A left edge value above the mean while the right edge value is also above it
  r%ur(1) = u(1) + 0.5
  call check(error, r%check_reconstruction(h, u), more="an extremum inside the first cell is flagged")
  r%check_end_cells = .false.
  call check(error, .not. r%check_reconstruction(h, u), more="an extremum inside the first cell is ignored when "// &
             "the end cells are not checked")
  r%check_end_cells = .true.
  r%ul(1) = ul1
  ur3 = r%ur(3)
  r%ur(3) = u(4) + 1.0 ! A right edge value beyond the mean of the next cell
  call check(error, r%check_reconstruction(h, u), more="an edge value beyond the next cell mean is flagged")
  r%ur(3) = ur3
  call check(error, .not. r%debug, more="debugging is off by default")
  call r%set_debug()
  call check(error, r%debug, more="set_debug turns the debugging flag on")
end subroutine test_ppm_check

!> The position at which the PPM_CWK parabola reaches a value in a cell whose edge values are equal is
!! inferred from the neighboring cells: at the right edge (1) where the neighbors increase, the left edge (0) where
!! they decrease and the middle (0.5) where they are equal.
subroutine test_ppm_cwk_flat_cell(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(PPM_CWK) :: r ! The reconstruction
  real :: u(5), h(5) ! Cell means [A] and widths [H]
  integer :: n

  h(:) = 1.0
  do n=1,3
    if (n == 1) u = [1.0, 2.0, 3.0, 4.0, 5.0]
    if (n == 2) u = [5.0, 4.0, 3.0, 2.0, 1.0]
    if (n == 3) u = [3.0, 3.0, 3.0, 3.0, 3.0]
    call r%init(5, h_neglect=thin)
    call r%reconstruct(h, u)
    ! Make cell 3 a cell with equal edge values
    r%ul(3) = u(3) ; r%ur(3) = u(3)
    if (n == 3) then ; r%ul(4) = u(3) ; r%ur(2) = u(3) ; endif
    call check_real(error, r%x(3, u(3) + 0.1), merge(0.5, merge(1.0, 0.0, n == 1), n == 3), thr=0.0, &
                    more="position in a flat cell, case "//to_string(n))
  enddo
end subroutine test_ppm_cwk_flat_cell

!> Remapping a column onto a different grid with each of the hybgen schemes conserves the column integral
!! of the scalar, reproduces constants and, on a column with no extrema, stays within the data range.
!! Boundary extrapolation, which is on by default and deliberately leaves the data range, is turned off.
subroutine test_remap_conservation(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(remapping_CS) :: cs ! The remapping control structure
  character(len=12), parameter :: schemes(3) = [character(len=12) :: "PLM_HYBGEN", "PPM_HYBGEN", "WENO_HYBGEN"]
  real :: u1(nk) ! The remapped cell averages [A]
  real :: h1(nk) ! The target grid thicknesses [H]
  real :: total ! The total thickness [H]
  integer :: is, ic
  real :: s(nk) ! The source cell averages [A]

  total = sum(dp_nu)
  h1(:) = total / real(nk)
  do is=1,3
    call initialize_remapping(cs, trim(schemes(is)), answer_date=99991231, &
                          boundary_extrapolation=.false., h_neglect=1.0e-30, h_neglect_edge=1.0e-30)
    do ic=1,3
      if (ic==1) s(:) = s_mono
      if (ic==2) s(:) = s_osc
      if (ic==3) s(:) = s_sharp
      call remapping_core_h(cs, nk, dp_nu, s, nk, h1, u1)
      call check_real(error, sum(h1(:)*u1(:)), sum(dp_nu(:)*s(:)), thr=1.0e-12, &
                      more=trim(schemes(is))//" integral, column "//to_string(ic))
    enddo
    s(:) = 4.5
    call remapping_core_h(cs, nk, dp_nu, s, nk, h1, u1)
    call check_real_array(error, u1, s, thr=1.0e-13, more=trim(schemes(is))//" constant")
    s(:) = s_mono
    call remapping_core_h(cs, nk, dp_nu, s, nk, h1, u1)
    call check_real(error, max(minval(s) - minval(u1), maxval(u1) - maxval(s), 0.0), 0.0, thr=1.0e-13, &
                    more=trim(schemes(is))//" bounds of monotone column")
    call end_remapping(cs)
  enddo
end subroutine test_remap_conservation

end module MOM_hybgen_remap_tests
