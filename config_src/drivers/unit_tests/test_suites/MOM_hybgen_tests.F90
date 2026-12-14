! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the single-column parts of the HYCOM-style hybrid coordinate: the cushion function,
!! the column initialization, regridding and unmixing of the Hybgen code, and the HyCOM column builder.
!!
!! The routines tested here work in internal thickness units [H ~> m or kg m-2] and density units
!! [R ~> kg m-3].  With all unit-conversion factors set to 1 these are numerically the same as meters
!! and kg m-3, which is what is assumed in the comments below.  Interface positions in this module
!! are depths below the sea surface, positive downward.
module MOM_hybgen_tests

use MOM_hybgen_regrid, only : hybgen_regrid_CS, hybgen_column_init, hybgen_column_regrid, cushn
use MOM_hybgen_unmix,  only : hybgen_unmix_CS, hybgen_column_unmix
use coord_hycom,       only : hycom_CS, init_coord_hycom, init_3d_coord_hycom, set_hycom_params
use coord_hycom,       only : build_hycom1_column, end_coord_hycom
use MOM_grid,          only : ocean_grid_type
use regrid_interp,     only : interp_CS_type, set_interp_scheme, set_interp_extrap, set_interp_answer_date
use MOM_remapping,     only : remapping_CS, initialize_remapping, end_remapping
use MOM_EOS,           only : EOS_type, EOS_manual_init, EOS_LINEAR, calculate_density
use testdrive,         only : error_type, new_unittest, unittest_type, to_string
use MOM_testdrive_utils, only : check, check_real, check_real_array

implicit none ; private

public :: collect_tests

contains

!> Collect the hybrid coordinate column tests.
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("cushn returns delp when delp is large", test_cushn_large), &
    new_unittest("cushn interior formula", test_cushn_interior), &
    new_unittest("cushn is continuous, monotone and bounded below", test_cushn_continuity), &
    new_unittest("cushn with zero reference thickness and scaling", test_cushn_zero_scaling), &
    new_unittest("column_init z-coordinate in equilibrium", test_init_z_equilibrium), &
    new_unittest("column_init layers spanning the fixed coordinate margin", test_init_span), &
    new_unittest("column_init layers far below the fixed coordinates", test_init_deep), &
    new_unittest("column_init dilation of the top layer", test_init_dilate), &
    new_unittest("column_init terrain-following layers fill the column", test_init_terrain_following), &
    new_unittest("column_init sigma limits", test_init_sigma_limits), &
    new_unittest("column_init fixed layers above the isopycnal depth", test_init_topiso), &
    new_unittest("column_regrid leaves an equilibrium column alone", test_regrid_equilibrium), &
    new_unittest("column_regrid dilutes layers that are too dense", test_regrid_dense), &
    new_unittest("column_regrid entrains into layers that are too light", test_regrid_light), &
    new_unittest("column_regrid conserves thickness and stays non-negative", test_regrid_invariants), &
    new_unittest("column_regrid restores fixed layer thicknesses", test_regrid_fixed_layers), &
    new_unittest("column_regrid enforces the minimum thickness", test_regrid_min_thickness), &
    new_unittest("column_regrid moves water past a blocking thin layer", test_regrid_blocking), &
    new_unittest("column_unmix leaves an equilibrium column alone", test_unmix_equilibrium), &
    new_unittest("column_unmix entrains a too-light bottom layer", test_unmix_entrain), &
    new_unittest("column_unmix swaps a too-light bottom layer upward", test_unmix_swap), &
    new_unittest("column_unmix splits a too-light bottom layer", test_unmix_split), &
    new_unittest("column_unmix conserves heat, salt and tracers", test_unmix_conservation), &
    new_unittest("column_unmix is disabled for fixed and terrain-following layers", test_unmix_disabled), &
    new_unittest("hycom lifecycle and linear stratification", test_hycom_linear), &
    new_unittest("hycom interfaces at least as deep as the z* grid", test_hycom_zstar), &
    new_unittest("hycom maximum depths and thicknesses", test_hycom_maxima), &
    new_unittest("hycom columns with inversions and extreme targets", test_hycom_inversion), &
    new_unittest("hycom only_improves", test_hycom_only_improves), &
    new_unittest("hycom with targets that vary in the horizontal", test_hycom_3d) ]
end subroutine collect_tests

!> Set up the control structure for hybgen_column_regrid with the Hycom default tolerances.
subroutine set_regrid_CS(CS, nk, min_thickness)
  type(hybgen_regrid_CS), intent(out) :: CS !< The hybgen regridding control structure
  integer,                intent(in)  :: nk !< The number of layers
  real,                   intent(in)  :: min_thickness !< The minimum thickness of a layer [m]

  CS%nk = nk
  CS%min_thickness = min_thickness
  CS%rho_eps = 1.0e-11
  CS%dp_far_from_sfc = 10.0
  CS%dp_far_from_bot = 1.0
  CS%h_thin = 1.0e-3
  CS%onem = 1.0
end subroutine set_regrid_CS

!> Far above the cushion range cushn returns its first argument, and for delp <= -4*dp0 it returns dp0.
subroutine test_cushn_large(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: delp  ! A thickness change [m]
  integer :: n

  ! The returns are exact for delp >= 2*dp0 (delp itself) and for delp < -4*dp0 (dp0 itself).
  do n = 0, 4
    delp = 2.0 + 3.0*real(n) ! [m]
    call check_real(error, cushn(delp, 1.0), delp, more="cushn(delp>=2dp0, 1)", thr=0.)
    call check_real(error, cushn(10.0*delp, 5.0), 10.0*delp, more="cushn(10*delp, 5)", thr=0.)
  enddo
  call check_real(error, cushn(2.0, 1.0), 2.0, more="cushn at the upper limit 2*dp0", thr=0.)
  call check_real(error, cushn(-4.1, 1.0), 1.0, more="cushn just below -4*dp0", thr=0.)
  call check_real(error, cushn(-100.0, 3.0), 3.0, more="cushn(-100, 3)", thr=0.)
end subroutine test_cushn_large

!> Within -4*dp0 <= delp < 2*dp0, cushn = dp0 * (1 + (delp/dp0 + 4)**2 / 36).
subroutine test_cushn_interior(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: dp0   ! The reference thickness [m]
  real :: x     ! The thickness change in units of dp0 [nondim]
  integer :: n

  dp0 = 7.0
  ! The formula is evaluated by cushn with a different arrangement of operations, so allow roundoff.
  do n = -4, 1
    x = real(n)
    call check_real(error, cushn(x*dp0, dp0), dp0 * (1.0 + (x + 4.0)**2 / 36.0), &
                    more="cushn(x*dp0, dp0) for x="//to_string(n), thr=1.e-13)
  enddo
  ! Hand values: x=0 gives 1+16/36 = 13/9, x=-1 gives 1.25 and x=-4 gives exactly dp0.
  call check_real(error, cushn(0.0, 9.0), 13.0, more="cushn(0, 9)", thr=1.e-13)
  call check_real(error, cushn(-4.0, 4.0), 5.0, more="cushn(-4, 4)", thr=1.e-13)
  call check_real(error, cushn(-16.0, 4.0), 4.0, more="cushn(-16, 4) at the lower limit", thr=1.e-13)
end subroutine test_cushn_interior

!> cushn is continuous at both ends of its range, non-decreasing in delp and never less than dp0 or delp.
subroutine test_cushn_continuity(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: dp0, delp, last, here ! A thickness, the thickness change and cushn values [m]
  logical :: monotone, bounded
  integer :: n

  dp0 = 2.0
  ! Continuity: the interior formula meets delp at 2*dp0 and dp0 at -4*dp0.
  call check_real(error, cushn(2.0*dp0*(1.0 - 1.e-12), dp0), 2.0*dp0, more="continuity at 2dp0", thr=1.e-10)
  call check_real(error, cushn(-4.0*dp0*(1.0 - 1.e-12), dp0), dp0, more="continuity at -4dp0", thr=1.e-10)

  monotone = .true. ; bounded = .true.
  last = cushn(-30.0, dp0)
  do n = -299, 300
    delp = 0.1 * real(n) ! [m]
    here = cushn(delp, dp0)
    if (here < last) monotone = .false.
    if ((here < dp0) .or. (here < delp)) bounded = .false.
    last = here
  enddo
  call check(error, monotone, .true., more="cushn is non-decreasing with delp")
  call check(error, bounded, .true., more="cushn >= max(dp0, delp)")
end subroutine test_cushn_continuity

!> With dp0 = 0 cushn returns max(delp, 0), and it is homogeneous of degree one in (delp, dp0).
subroutine test_cushn_zero_scaling(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: a ! A scale factor [nondim]
  integer :: n

  call check_real(error, cushn(5.0, 0.0), 5.0, more="cushn(5, 0)", thr=0.)
  call check_real(error, cushn(0.0, 0.0), 0.0, more="cushn(0, 0)", thr=0.)
  call check_real(error, cushn(-5.0, 0.0), 0.0, more="cushn(-5, 0)", thr=0.)
  a = 3.0
  do n = -5, 4
    ! Scaling by a power of 2 times 1.5 is not exact, so use a roundoff-sized tolerance.
    call check_real(error, cushn(a*real(n), a*1.5), a*cushn(real(n), 1.5), &
                    more="cushn(a*delp, a*dp0) = a*cushn(delp, dp0), delp="//to_string(n), thr=1.e-13)
  enddo
end subroutine test_cushn_zero_scaling


!> A column that already sits on the minimum-thickness z-coordinate has all layers fixed.
subroutine test_init_z_equilibrium(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: dp0k(4), ds0k(0), h(4) ! Deep and shallow minimum thicknesses and layer thicknesses [m]
  real :: qhrlx(5), dp0ij(4), dp0cum(5) ! The outputs
  integer :: fixlay

  dp0k = [5., 10., 15., 20.]
  h = [5., 10., 15., 70.]
  call hybgen_column_init(4, 0, dp0k, ds0k, 0.0, 0.0, 0.5, dp0k(1), 0.0, 100., 1.0, h, &
                          fixlay, qhrlx, dp0ij, dp0cum)
  call check_real_array(error, dp0ij, dp0k, more="minimum thicknesses equal dp0k", thr=0.)
  call check_real_array(error, dp0cum, [0., 5., 15., 30., 50.], more="cumulative minimum depths", thr=0.)
  call check_real_array(error, qhrlx, [1., 1., 1., 1., 1.], more="no relaxation in fixed layers", thr=0.)
  ! The interface below layer 3 is at its minimum depth (30 m), but layer 4 is thicker than its minimum,
  ! so layers 1-3 are fixed.
  call check(error, fixlay, 3, more="deepest fixed layer")
end subroutine test_init_z_equilibrium

!> Layers whose depth is between the fixed-coordinate margin and the deep isopycnal limit get a
!! minimum thickness dp0*(dp0/(depth margin)) and a relaxation rate that is interpolated.
subroutine test_init_span(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: dp0k(4), ds0k(0), h(4) ! Deep and shallow minimum thicknesses and layer thicknesses [m]
  real :: qhrlx(5), dp0ij(4), dp0cum(5) ! The outputs
  integer :: fixlay

  dp0k = [5., 10., 15., 20.]
  h = [5., 40., 40., 15.]
  ! Layer 2 is fixed because layer 1 is at its minimum thickness.  For layer 3 the depth beyond the
  ! minimum is 45-15 = 30, so q = 15*(15/30) = 7.5, and then dp0ij(3) = q since dp00i = 2 < q.
  ! For layer 4, the margin is 85-22.5 = 62.5, so q = 20*20/62.5 = 6.4.
  ! The relaxation rate is qhybrlx*(dp0k-dp00i) / ((dp0k-q) + (q-dp00i)*qhybrlx) with qhybrlx = 0.5.
  call hybgen_column_init(4, 0, dp0k, ds0k, 2.0, 0.0, 0.5, dp0k(1), 0.0, 100., 1.0, h, &
                          fixlay, qhrlx, dp0ij, dp0cum)
  call check_real_array(error, dp0ij, [5., 10., 7.5, 6.4], more="minimum thicknesses", thr=1.e-13)
  call check_real_array(error, dp0cum, [0., 5., 15., 22.5, 28.9], more="cumulative minimum depths", thr=1.e-13)
  call check_real_array(error, qhrlx, [1., 1., 1., 0.5*13./(7.5 + 5.5*0.5), 0.5*18./(13.6 + 4.4*0.5)], &
                        more="relaxation rates", thr=1.e-13)
  call check(error, fixlay, 1, more="only the top layer is fixed")
  ! The relaxation rate must lie between qhybrlx and 1.
  call check(error, all(qhrlx(4:5) > 0.5) .and. all(qhrlx(4:5) < 1.0), .true., more="qhrlx between qhybrlx and 1")
end subroutine test_init_span

!> Layers much deeper than the fixed coordinates have the deep isopycnal minimum thickness and relax at qhybrlx.
subroutine test_init_deep(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: dp0k(4), ds0k(0), h(4) ! Deep and shallow minimum thicknesses and layer thicknesses [m]
  real :: qhrlx(5), dp0ij(4), dp0cum(5) ! The outputs
  integer :: fixlay

  dp0k = [5., 10., 15., 20.]
  h = [5., 40., 40., 15.]
  ! With dp00i = 8 the q values 7.5 and 6.45 are both below dp00i.
  call hybgen_column_init(4, 0, dp0k, ds0k, 8.0, 0.0, 0.5, dp0k(1), 0.0, 100., 1.0, h, &
                          fixlay, qhrlx, dp0ij, dp0cum)
  call check_real_array(error, dp0ij, [5., 10., 8., 8.], more="minimum thicknesses", thr=0.)
  call check_real_array(error, dp0cum, [0., 5., 15., 23., 31.], more="cumulative minimum depths", thr=0.)
  call check_real_array(error, qhrlx, [1., 1., 1., 0.5, 0.5], more="relaxation rates", thr=0.)
end subroutine test_init_deep

!> The dilation factor scales the thickness of the top layer, and the spanning layers.
subroutine test_init_dilate(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: dp0k(4), ds0k(0), h(4) ! Deep and shallow minimum thicknesses and layer thicknesses [m]
  real :: qhrlx(5), dp0ij(4), dp0cum(5) ! The outputs
  integer :: fixlay

  dp0k = [5., 10., 15., 20.]
  h = [10., 40., 40., 10.]
  ! With dilate = 2 the top layer minimum is 10 m, and layer 2 (fixed) has dp0ij = dp0k(2) = 10.
  ! For layer 3, p_int-dp0cum = 50 - 20 = 30 and dilate*dp0k = 30 >= 30, so it is still fixed.
  call hybgen_column_init(4, 0, dp0k, ds0k, 2.0, 0.0, 0.5, dp0k(1), 0.0, 100., 2.0, h, &
                          fixlay, qhrlx, dp0ij, dp0cum)
  call check_real(error, dp0ij(1), 10.0, more="dilated top layer", thr=0.)
  call check_real(error, dp0cum(2), 10.0, more="depth of the first interface", thr=0.)
  call check_real(error, dp0ij(2), 10.0, more="second layer", thr=0.)
  call check_real(error, dp0cum(3), 20.0, more="depth of the second interface", thr=0.)
  ! The cumulative minimum depths are non-decreasing and dp0cum is the running sum of dp0ij.
  call check_real(error, dp0cum(5), sum(dp0ij), more="dp0cum(nk+1) = sum(dp0ij)", thr=1.e-13)
end subroutine test_init_dilate

!> In terrain-following columns the minimum thicknesses blend ds0k and dp0k so that they sum to the column depth.
subroutine test_init_terrain_following(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: dp0k(4), ds0k(4), h(4) ! Deep and shallow minimum thicknesses and layer thicknesses [m]
  real :: qhrlx(5), dp0ij(4), dp0cum(5) ! The outputs
  real :: h_tot ! The column thickness [m]
  real :: dilate ! The dilation factor [nondim]
  integer :: fixlay, n

  dp0k = [5., 10., 15., 20.]
  ds0k = [1., 2., 3., 4.]
  ! The terrain-following range is from dsns = 10 m to dpns = 50 m.
  h_tot = 30.
  h = [3., 6., 9., 12.]
  call hybgen_column_init(4, 4, dp0k, ds0k, 0.0, 0.0, 0.5, 50., 10., h_tot, 1.0, h, &
                          fixlay, qhrlx, dp0ij, dp0cum)
  call check_real_array(error, dp0ij, [3., 6., 9., 12.], more="halfway between ds0k and dp0k", thr=1.e-13)
  call check_real_array(error, qhrlx, [1., 1., 1., 1., 1.], more="no relaxation", thr=0.)

  do n = 1, 8
    h_tot = 10. + 5.*real(n) ! [m]  from 15 m to 50 m
    if (n == 8) h_tot = 49.9
    h(:) = 0.25*h_tot
    call hybgen_column_init(4, 4, dp0k, ds0k, 0.0, 0.0, 0.5, 50., 10., h_tot, 1.0, h, &
                            fixlay, qhrlx, dp0ij, dp0cum)
    call check_real(error, dp0cum(5), h_tot, more="terrain-following minimum depths fill the column, h_tot=" &
                    //to_string(nint(h_tot)), thr=1.e-12)
  enddo

  ! With dilate = 2, the minimum thicknesses are doubled and a column of twice the depth is equivalent.
  h_tot = 60. ; h = 15.
  call hybgen_column_init(4, 4, dp0k, ds0k, 0.0, 0.0, 0.5, 50., 10., h_tot, 2.0, h, &
                          fixlay, qhrlx, dp0ij, dp0cum)
  call check_real_array(error, dp0ij, [6., 12., 18., 24.], more="dilate=2", thr=1.e-13)
end subroutine test_init_terrain_following

!> A column no deeper than dsns uses ds0k and one at least dpns deep is not terrain-following.
subroutine test_init_sigma_limits(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: dp0k(4), ds0k(4), h(4) ! Deep and shallow minimum thicknesses and layer thicknesses [m]
  real :: qhrlx(5), dp0ij(4), dp0cum(5) ! The outputs
  integer :: fixlay

  dp0k = [5., 10., 15., 20.]
  ds0k = [1., 2., 3., 4.]
  h = [2.5, 2.5, 2.5, 2.5]
  call hybgen_column_init(4, 4, dp0k, ds0k, 0.0, 0.0, 0.5, 50., 10., 10., 1.0, h, &
                          fixlay, qhrlx, dp0ij, dp0cum)
  call check_real_array(error, dp0ij, ds0k, more="a column at dsns uses ds0k", thr=0.)
  call check_real_array(error, dp0cum, [0., 1., 3., 6., 10.], more="cumulative shallow depths", thr=0.)

  h = dp0k
  call hybgen_column_init(4, 4, dp0k, ds0k, 0.0, 0.0, 0.5, 50., 10., 50., 1.0, h, &
                          fixlay, qhrlx, dp0ij, dp0cum)
  call check_real_array(error, dp0ij, dp0k, more="a column at dpns uses dp0k", thr=0.)
end subroutine test_init_sigma_limits

!> Layers whose top is above the shallowest isopycnal depth are always fixed.
subroutine test_init_topiso(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: dp0k(4), ds0k(0), h(4) ! Deep and shallow minimum thicknesses and layer thicknesses [m]
  real :: qhrlx(5), dp0ij(4), dp0cum(5) ! The outputs
  integer :: fixlay

  dp0k = [5., 10., 15., 20.]
  h = [5., 40., 40., 15.]
  ! Layers 1 to 3 start above 16 m (at 0, 5 and 15 m), and layer 4 starts at 23 m.
  call hybgen_column_init(4, 0, dp0k, ds0k, 8.0, 16.0, 0.5, dp0k(1), 0.0, 100., 1.0, h, &
                          fixlay, qhrlx, dp0ij, dp0cum)
  call check(error, fixlay, 3, more="deepest fixed layer for topiso=16")
  call check_real_array(error, qhrlx, [1., 1., 1., 1., 0.5], more="relaxation rates", thr=0.)

  ! With a very deep isopycnal limit every layer is fixed.
  call hybgen_column_init(4, 0, dp0k, ds0k, 8.0, 1000.0, 0.5, dp0k(1), 0.0, 100., 1.0, h, &
                          fixlay, qhrlx, dp0ij, dp0cum)
  call check(error, fixlay, 4, more="deepest fixed layer for topiso=1000")
  call check_real_array(error, qhrlx(1:4), [1., 1., 1., 1.], more="no relaxation in fixed layers", thr=0.)

  ! With topiso = 0 only layer 1 is fixed.
  call hybgen_column_init(4, 0, dp0k, ds0k, 8.0, 0.0, 0.5, dp0k(1), 0.0, 100., 1.0, h, &
                          fixlay, qhrlx, dp0ij, dp0cum)
  call check(error, fixlay, 1, more="deepest fixed layer for topiso=0")
end subroutine test_init_topiso

!> Check the invariants of the output of hybgen_column_regrid: nothing moves at the surface and bottom,
!! thicknesses are non-negative, and the total thickness is conserved.
subroutine check_regrid_invariants(error, nk, h_in, dp_int, label)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  integer,          intent(in) :: nk            !< The number of layers
  real,             intent(in) :: h_in(nk)      !< The input thicknesses [m]
  real,             intent(in) :: dp_int(nk+1)  !< The interface displacements [m]
  character(len=*), intent(in) :: label         !< A label for failure messages
  ! Local variables
  real :: h_new(nk) ! The new layer thicknesses [m]
  integer :: k

  do k = 1, nk ; h_new(k) = h_in(k) + (dp_int(k+1) - dp_int(k)) ; enddo
  call check_real(error, dp_int(1), 0.0, more=label//": surface does not move", thr=0.)
  call check_real(error, dp_int(nk+1), 0.0, more=label//": bottom does not move", thr=0.)
  call check_real(error, sum(h_new), sum(h_in), more=label//": total thickness", thr=1.e-12*sum(h_in))
  call check(error, all(h_new >= -1.e-12), .true., more=label//": new thicknesses are not negative")
end subroutine check_regrid_invariants

!> A column whose layers are already at their target densities and minimum thicknesses is not changed.
subroutine test_regrid_equilibrium(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(hybgen_regrid_CS) :: CS ! The regridding control structure
  real :: dp0k(4), ds0k(0), h(4) ! Deep and shallow minimum thicknesses and layer thicknesses [m]
  real :: qhrlx(5), dp0ij(4), dp0cum(5) ! The outputs of the initialization
  real :: R(4), dp_int(5) ! Layer densities and the interface displacements [kg m-3], [m]
  integer :: fixlay

  call set_regrid_CS(CS, 4, 0.0)
  dp0k = [5., 10., 15., 20.]
  h = [5., 10., 15., 70.]
  R = [1020., 1024., 1026., 1028.]
  call hybgen_column_init(4, 0, dp0k, ds0k, 0.0, 0.0, 0.5, dp0k(1), 0.0, 100., 1.0, h, &
                          fixlay, qhrlx, dp0ij, dp0cum)
  call hybgen_column_regrid(CS, 4, 0.0, R, fixlay, qhrlx, dp0ij, dp0cum, R, h, dp_int)
  call check_real_array(error, dp_int, [0., 0., 0., 0., 0.], more="minimum-thickness column at its targets", thr=0.)

  ! Layers deeper than the fixed layers that are exactly at their target densities are left in place,
  ! however thick they are, as long as the fixed layers are at their minimum thicknesses.
  h = [5., 10., 30., 55.]
  call hybgen_column_init(4, 0, dp0k, ds0k, 0.0, 0.0, 0.5, dp0k(1), 0.0, 100., 1.0, h, &
                          fixlay, qhrlx, dp0ij, dp0cum)
  call hybgen_column_regrid(CS, 4, 0.0, R, fixlay, qhrlx, dp0ij, dp0cum, R, h, dp_int)
  call check_real_array(error, dp_int, [0., 0., 0., 0., 0.], more="thick layers at their targets", thr=0.)
end subroutine test_regrid_equilibrium

!> A layer that is too dense receives lighter water from the layer above, and the interface moves up
!! just far enough that the mixture has the target density.
subroutine test_regrid_dense(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(hybgen_regrid_CS) :: CS ! The regridding control structure
  real :: h(3), Rcv(3), tgt(3) ! Layer thicknesses [m], densities and target densities [kg m-3]
  real :: qhrlx(4), dp0ij(3), dp0cum(4) ! The inputs to the regridding
  real :: dp_int(4) ! The interface displacements [m]
  real :: h3, Rmix  ! The new thickness of layer 3 [m] and its density when mixed with layer 2 [kg m-3]
  real :: h4(4), R4(4), t4(4), q4(5), d4(4), c4(5), dp4(5) ! The same for a four-layer column

  call set_regrid_CS(CS, 3, 0.0)
  ! Only layer 1 is fixed (10 m), and the layer 3 is denser (3) than its target (2.75).
  h = [10., 10., 10.] ; Rcv = [1., 2., 3.] ; tgt = [1., 2., 2.75]
  qhrlx = 1.0 ; dp0ij = [10., 0., 0.] ; dp0cum = [0., 10., 10., 10.]
  call hybgen_column_regrid(CS, 3, 0.0, tgt, 1, qhrlx, dp0ij, dp0cum, Rcv, h, dp_int)
  ! Layer 3 entrains h_hat = -h*(3-2.75)/(2.75-2) = -10/3 of layer 2 (moving interface 3 up).
  call check_real_array(error, dp_int, [0., 0., -10./3., 0.], more="interface moves up", thr=1.e-13)
  h3 = h(3) - dp_int(3)
  Rmix = (Rcv(3)*h(3) + Rcv(2)*(-dp_int(3))) / h3
  call check_real(error, Rmix, tgt(3), more="mixed density equals the target", thr=1.e-13)
  call check_regrid_invariants(error, 3, h, dp_int, "dense")

  ! A layer that is much denser than the available water takes all of layer 2.
  tgt = [1., 2., 2.5]
  call hybgen_column_regrid(CS, 3, 0.0, tgt, 1, qhrlx, dp0ij, dp0cum, Rcv, h, dp_int)
  call check_real_array(error, dp_int, [0., 0., -10., 0.], more="layer 2 is fully entrained", thr=1.e-13)

  ! The movement is proportional to the relaxation coefficient.
  tgt = [1., 2., 2.75]
  qhrlx = [1., 1., 0.5, 0.25]
  call hybgen_column_regrid(CS, 3, 0.0, tgt, 1, qhrlx, dp0ij, dp0cum, Rcv, h, dp_int)
  call check_real_array(error, dp_int, [0., 0., -10./6., 0.], more="qhrlx(3)=0.5 halves the movement", thr=1.e-13)

  ! Four layers, with the deepest being a little too dense: only the bottom interface moves up.
  CS%nk = 4
  h4 = [10., 30., 30., 30.] ; R4 = [1., 2., 3., 4.] ; t4 = [1., 2., 3., 3.9]
  q4 = 1.0 ; d4 = [10., 0., 0., 0.] ; c4 = [0., 10., 10., 10., 10.]
  call hybgen_column_regrid(CS, 4, 0.0, t4, 1, q4, d4, c4, R4, h4, dp4)
  call check_real_array(error, dp4, [0., 0., 0., -10./3., 0.], more="four layers, bottom interface moves up", &
                        thr=1.e-13)
  call check_regrid_invariants(error, 4, h4, dp4, "dense4")
end subroutine test_regrid_dense

!> Layers that are too light entrain water from below, moving the interface down.
subroutine test_regrid_light(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(hybgen_regrid_CS) :: CS ! The regridding control structure
  real :: h(4), Rcv(4), tgt(4) ! Layer thicknesses [m], densities and target densities [kg m-3]
  real :: qhrlx(5), dp0ij(4), dp0cum(5) ! The inputs to the regridding
  real :: dp_int(5) ! The interface displacements [m]
  real :: h2, Rmix ! The new thickness of layer 2 [m] and its density with layer 3 water added [kg m-3]

  call set_regrid_CS(CS, 4, 0.0)
  h = [10., 30., 30., 30.] ; Rcv = [1., 2., 3., 4.] ; tgt = [1., 2.2, 3.2, 4.2]
  qhrlx = 1.0 ; dp0ij = [10., 0., 0., 0.] ; dp0cum = [0., 10., 10., 10., 10.]
  call hybgen_column_regrid(CS, 4, 0.0, tgt, 1, qhrlx, dp0ij, dp0cum, Rcv, h, dp_int)
  ! Layer 2 takes (2.2-2)/(3-2.2)*30 = 7.5 m from layer 3, and layer 3 (now 22.5 m) takes
  ! (3.2-3)/(4-3.2)*22.5 = 5.625 m from layer 4.  The bottom interface cannot move.
  call check_real_array(error, dp_int, [0., 0., 7.5, 5.625, 0.], more="interfaces move down", thr=1.e-13)
  ! The first mixture has exactly the target density.
  h2 = h(2) + dp_int(3)
  Rmix = (Rcv(2)*h(2) + Rcv(3)*dp_int(3)) / h2
  call check_real(error, Rmix, tgt(2), more="layer 2 mixed density equals the target", thr=1.e-13)
  call check_regrid_invariants(error, 4, h, dp_int, "light")

  ! A relaxation coefficient of 0.5 for the second interface halves only its movement, because the
  ! movement of interface 3 depends on qhrlx(3) and that of interface 4 on qhrlx(4).
  qhrlx = [1., 1., 1., 0.5, 1.]
  call hybgen_column_regrid(CS, 4, 0.0, tgt, 1, qhrlx, dp0ij, dp0cum, Rcv, h, dp_int)
  call check_real(error, dp_int(3), 7.5, more="first interface unaffected by qhrlx(4)", thr=1.e-13)
  call check_real(error, dp_int(4), 0.5*5.625, more="second interface moves half as far", thr=1.e-13)
end subroutine test_regrid_light

!> For a variety of columns, thickness is conserved, thicknesses stay non-negative and all moves are
!! in the direction that brings the layer density toward its target.
subroutine test_regrid_invariants(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(hybgen_regrid_CS) :: CS ! The regridding control structure
  real :: dp0k(5), ds0k(0), h(5), R(5), tgt(5) ! Minimum thicknesses [m], layer thicknesses [m] and densities [kg m-3]
  real :: qhrlx(6), dp0ij(5), dp0cum(6) ! The outputs of the initialization
  real :: dp_int(6) ! The interface displacements [m]
  real :: h_tot ! The column thickness [m]
  real :: shift ! An offset applied to the densities [kg m-3]
  integer :: fixlay, n

  call set_regrid_CS(CS, 5, 0.5)
  dp0k = [4., 6., 8., 10., 12.]
  tgt = [1020., 1024., 1026., 1027., 1028.]
  do n = 1, 6
    shift = -1.5 + 0.6*real(n) ! [kg m-3]
    ! The thicknesses vary a bit from case to case
    h = [4. + 0.5*real(n), 20. - 2.*real(n), 35., 15.*real(n), 60. - 3.*real(n)]
    ! Densities that are lighter or heavier than the targets, increasing with depth.
    R = tgt + shift + [0., 0.5, -0.3, 0.2, -0.1]
    h_tot = sum(h)
    call hybgen_column_init(5, 0, dp0k, ds0k, 3.0, 0.0, 0.5, dp0k(1), 0.0, h_tot, 1.0, h, &
                            fixlay, qhrlx, dp0ij, dp0cum)
    call hybgen_column_regrid(CS, 5, 0.0, tgt, fixlay, qhrlx, dp0ij, dp0cum, R, h, dp_int)
    call check_regrid_invariants(error, 5, h, dp_int, "case "//to_string(n))
  enddo
end subroutine test_regrid_invariants

!> Fixed layers are restored to their minimum thickness, taking water from the layer below.
subroutine test_regrid_fixed_layers(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(hybgen_regrid_CS) :: CS ! The regridding control structure
  real :: h(4), Rcv(4) ! Layer thicknesses [m] and densities [kg m-3]
  real :: qhrlx(5), dp0ij(4), dp0cum(5) ! The inputs to the regridding
  real :: dp_int(5) ! The interface displacements [m]

  call set_regrid_CS(CS, 4, 0.0)
  h = [3., 3., 20., 24.] ; Rcv = [1., 2., 3., 4.]
  qhrlx = 1.0 ; dp0ij = [10., 10., 0., 0.] ; dp0cum = [0., 10., 20., 20., 20.]
  call hybgen_column_regrid(CS, 4, 0.0, Rcv, 2, qhrlx, dp0ij, dp0cum, Rcv, h, dp_int)
  ! The second interface goes from 6 to 20 m (+14) and the first from 3 to 10 m (+7).
  call check_real_array(error, dp_int, [0., 7., 14., 0., 0.], more="fixed layers reach their minimum thickness", &
                        thr=1.e-13)
  call check_regrid_invariants(error, 4, h, dp_int, "fixed")

  ! A fixed layer that is too thick gives its water to the layer below it.
  h = [15., 15., 20., 24.]
  call hybgen_column_regrid(CS, 4, 0.0, Rcv, 2, qhrlx, dp0ij, dp0cum, Rcv, h, dp_int)
  call check_real_array(error, dp_int, [0., -5., -10., 0., 0.], more="thick fixed layers are thinned", thr=1.e-13)
  call check_regrid_invariants(error, 4, h, dp_int, "fixed thick")
end subroutine test_regrid_fixed_layers

!> Layers that have vanished below the fixed layers are given the minimum thickness, taking the water from the layer
!! below, and a vanished bottom layer takes its minimum thickness from the layer above it.  The column is at its
!! target densities, so these are the only changes.
subroutine test_regrid_min_thickness(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(hybgen_regrid_CS) :: CS ! The regridding control structure
  real :: h(4), Rcv(4) ! Layer thicknesses [m] and densities [kg m-3]
  real :: qhrlx(5), dp0ij(4), dp0cum(5) ! The inputs to the regridding
  real :: dp_int(5) ! The interface displacements [m]

  call set_regrid_CS(CS, 4, 2.0)
  Rcv = [1., 2., 3., 4.]
  qhrlx = 1.0 ; dp0ij = [10., 0., 0., 0.] ; dp0cum = [0., 10., 10., 10., 10.]
  ! A massless layer 2 below the one fixed layer takes 2 m from the layer below it.
  h = [10., 0., 20., 20.]
  call hybgen_column_regrid(CS, 4, 0.0, Rcv, 1, qhrlx, dp0ij, dp0cum, Rcv, h, dp_int)
  call check_real_array(error, dp_int, [0., 0., 2., 0., 0.], more="a vanished layer takes the minimum thickness", &
                        thr=1.e-13)
  call check_regrid_invariants(error, 4, h, dp_int, "vanished")

  ! A massless bottom layer takes the minimum thickness from the layer above it.
  h = [10., 20., 30., 0.]
  call hybgen_column_regrid(CS, 4, 0.0, Rcv, 1, qhrlx, dp0ij, dp0cum, Rcv, h, dp_int)
  call check_real_array(error, dp_int, [0., 0., 0., -2., 0.], more="a vanished bottom layer takes the minimum", &
                        thr=1.e-13)
  call check_regrid_invariants(error, 4, h, dp_int, "vanished bottom")
end subroutine test_regrid_min_thickness

!> A layer that is too dense can not be diluted with a thin layer above it, as that is already thinner than its
!! minimum thickness, so that water is moved down from the thick layer above that one, and when that layer is also
!! unable to supply it, from the layer above that.  The interface above the blocking layer moves up by the amount that
!! lets it reach the cushioned minimum thickness, or the water that the layer above supplies if that is less.
subroutine test_regrid_blocking(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(hybgen_regrid_CS) :: CS ! The regridding control structure
  real :: h(6), Rcv(6), tgt(6) ! Layer thicknesses [m], densities and target densities [kg m-3]
  real :: qhrlx(7), dp0ij(6), dp0cum(7) ! The inputs to the regridding
  real :: dp_int(7) ! The interface displacements [m]
  real :: h_hat0 ! The amount that layer k would entrain from the layer above to reach its target [m]
  real :: h_hat ! The amount that the blocking layer can donate [m]
  real :: h5(5), Rcv5(5), dp0ij5(5), dp0cum5(6), dp_int5(6) ! The column of five layers [m], [kg m-3], and its outputs

  call set_regrid_CS(CS, 6, 0.0)
  tgt = [1., 2., 3., 4., 5., 6.]
  qhrlx = 1.0 ; dp0ij = [10., 5., 5., 5., 5., 5.] ; dp0cum = [0., 10., 15., 20., 25., 30., 35.]
  ! Layer 6 is too dense, and layer 5 is a thin blocking layer, so that layer 4 supplies water to layer 5.
  h = [10., 20., 20., 30., 1., 10.]
  Rcv = [1., 2., 3., 4., 5., 6.5]
  ! Layer 6 would take half of its own thickness from layer 5 to reach its target, and layer 5 could only donate
  ! its excess over the cushioned minimum thickness, which is negative.
  h_hat0 = -0.5 * h(6)
  h_hat = cushn(h_hat0 + h(5), dp0ij(5)) - h(5)
  call hybgen_column_regrid(CS, 6, 0.5, tgt, 1, qhrlx, dp0ij, dp0cum, Rcv, h, dp_int)
  call check(error, h_hat >= 0.0, .true., more="layer 5 is unable to donate water")
  ! Layer 4 can supply all of layer 5's shortage, and the interface moves up by what layer 5 needs, h_hat plus its
  ! thickness, which here is cushioned minimum thickness of the layer, cushn(h_hat0 + h(5), dp0).
  call check_real(error, dp_int(5), -(h_hat + h(5)), more="the interface above a blocking layer moves up", &
                  thr=1.e-12)
  call check_regrid_invariants(error, 6, h, dp_int, "blocking")

  ! Layer 5 is too dense and layer 4 is a blocking layer that is thinner than its minimum, and layer 3 is also at its
  ! minimum thickness and can not give water to layer 4, so layer 2, with 20 m, gives layer 3 the water that it
  ! needs.  Layer 3 passes on all of its 5 m, so interface 3 moves up by 5 m.
  call set_regrid_CS(CS, 5, 0.0)
  h5 = [10., 20., 5., 1., 10.]
  Rcv5 = [1., 2., 3., 4., 5.5]
  dp0ij5 = [10., 5., 5., 5., 5.] ; dp0cum5 = [0., 10., 15., 20., 25., 30.]
  call hybgen_column_regrid(CS, 5, 100.0, tgt(1:5), 1, qhrlx(1:6), dp0ij5, dp0cum5, Rcv5, h5, dp_int5)
  call check_real(error, dp_int5(3), -5.0, more="the interface above a layer that gives all of its water moves up", &
                  thr=1.e-12)
  call check_regrid_invariants(error, 5, h5, dp_int5, "blocking pair")
end subroutine test_regrid_blocking

!> Set up a linear equation of state, rho = 1000 - 0.2 T + 0.8 S, for the unmixing and HyCOM tests.
subroutine set_linear_eos(EOS)
  type(EOS_type), intent(out) :: EOS !< Linear equation of state

  call EOS_manual_init(EOS, form_of_EOS=EOS_LINEAR, Rho_T0_S0=1000., dRho_dT=-0.2, dRho_dS=0.8)
end subroutine set_linear_eos

!> Calculate layer densities from the temperature and salinity with the linear equation of state.
subroutine column_density(EOS, nk, T, S, R)
  type(EOS_type), intent(in)  :: EOS !< Linear equation of state
  integer,        intent(in)  :: nk  !< The number of layers
  real,           intent(in)  :: T(nk) !< Temperature [degC]
  real,           intent(in)  :: S(nk) !< Salinity [ppt]
  real,           intent(out) :: R(nk) !< Density [kg m-3]
  real :: p(nk) ! Pressure [Pa]

  p(:) = 0.0
  call calculate_density(T, S, p, R, EOS)
end subroutine column_density

!> A column that is already at the target densities is left alone by unmixing.
subroutine test_unmix_equilibrium(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(hybgen_unmix_CS) :: CS ! The unmixing control structure
  type(EOS_type) :: EOS ! Linear equation of state
  real :: T(4), S(4), R(4), tgt(4), h(5), qhrlx(5) ! Properties of the column
  real :: T0(4), S0(4), h0(5), tr(4,1) ! Initial values
  integer :: trcflg(1) ! The tracer type

  call set_linear_eos(EOS)
  CS%ref_pressure = 0.0 ; CS%hybiso = 5.0
  T = [20., 15., 10., 5.] ; S(:) = 0.
  call column_density(EOS, 4, T, S, R)
  tgt = R ; h = [10., 10., 10., 10., 0.] ; qhrlx = 1.0
  tr(:,1) = [1., 2., 3., 4.] ; trcflg = 3
  T0 = T ; S0 = S ; h0 = h
  call hybgen_column_unmix(CS, 4, tgt, T, S, R, EOS, 1, tr, trcflg, 1, qhrlx, h, .false., 1.e-6)
  call check_real_array(error, T, T0, more="temperature unchanged", thr=0.)
  call check_real_array(error, S, S0, more="salinity unchanged", thr=0.)
  call check_real_array(error, h, h0, more="thickness unchanged", thr=0.)
  call check_real_array(error, tr(:,1), [1., 2., 3., 4.], more="tracer unchanged", thr=0.)
end subroutine test_unmix_equilibrium

!> A too-light bottom layer that is lighter than the two layers above is entrained into the layer above.
subroutine test_unmix_entrain(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(hybgen_unmix_CS) :: CS ! The unmixing control structure
  type(EOS_type) :: EOS ! Linear equation of state
  real :: T(4), S(4), R(4), tgt(4), h(5), qhrlx(5) ! Properties of the column
  real :: tr(4,1) ! A passive tracer
  integer :: trcflg(1) ! The tracer type

  call set_linear_eos(EOS)
  CS%ref_pressure = 0.0 ; CS%hybiso = 5.0
  ! Densities of 998, 998, 998 and 996 kg m-3, with the target of the deepest layer being 999.
  T = [10., 10., 10., 20.] ; S(:) = 0.
  call column_density(EOS, 4, T, S, R)
  tgt = [996., 997., 998., 999.] ; h = [10., 10., 10., 5., 0.] ; qhrlx = 1.0
  tr(:,1) = [1., 2., 3., 6.] ; trcflg = 3
  call hybgen_column_unmix(CS, 4, tgt, T, S, R, EOS, 1, tr, trcflg, 1, qhrlx, h, .false., 1.e-6)
  ! The mass-weighted temperature of the bottom two layers is (10*10 + 5*20)/15 = 13.333.
  call check_real_array(error, h(1:4), [10., 10., 15., 0.], more="bottom layer merged into the layer above", thr=0.)
  call check_real(error, T(3), 40./3., more="merged temperature", thr=1.e-13)
  call check_real(error, R(3), 1000. - 0.2*40./3., more="density updated for the merged layer", thr=1.e-10)
  call check_real(error, tr(3,1), (3.*10. + 6.*5.)/15., more="tracer in the merged layer", thr=1.e-13)
  call check_real_array(error, T(1:2), [10., 10.], more="upper layers unchanged", thr=0.)
end subroutine test_unmix_entrain

!> A too-light bottom layer that is lighter only than the layer directly above swaps places with it.
subroutine test_unmix_swap(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(hybgen_unmix_CS) :: CS ! The unmixing control structure
  type(EOS_type) :: EOS ! Linear equation of state
  real :: T(3), S(3), R(3), tgt(3), h(4), qhrlx(4) ! Properties of the column
  real :: tr(3,1) ! A passive tracer
  integer :: trcflg(1) ! The tracer type
  real :: heat0 ! The initial column heat content [degC m]

  call set_linear_eos(EOS)
  CS%ref_pressure = 0.0 ; CS%hybiso = 5.0
  ! Densities of 996, 998 and 997 kg m-3: layer 3 is lighter than layer 2 but not layer 1.
  T = [20., 10., 15.] ; S(:) = 0.
  call column_density(EOS, 3, T, S, R)
  tgt = [996., 998.5, 999.] ; qhrlx = 1.0
  tr(:,1) = [1., 2., 3.] ; trcflg = 3

  ! The bottom layer is thinner than the one above, so it swaps with a part of it.
  h = [10., 6., 4., 0.]
  heat0 = sum(h(1:3)*T)
  call hybgen_column_unmix(CS, 3, tgt, T, S, R, EOS, 1, tr, trcflg, 1, qhrlx, h, .false., 1.e-6)
  call check_real_array(error, T, [20., 10. + (4./6.)*5., 10.], more="thin bottom layer: temperatures", thr=1.e-13)
  call check_real_array(error, h(1:3), [10., 6., 4.], more="thin bottom layer: thicknesses", thr=0.)
  call check_real(error, sum(h(1:3)*T), heat0, more="thin bottom layer: heat conservation", thr=1.e-12)
  call check_real(error, R(3), 998.0, more="bottom layer has the density that was above", thr=1.e-10)
  call check_real(error, R(2), 1000. - 0.2*T(2), more="density of the mixed layer", thr=1.e-10)
  call check_real_array(error, tr(:,1), [1., 2. + (4./6.)*1., 2.], more="thin bottom layer: tracer", thr=1.e-13)

  ! The bottom layer is thicker than the one above, so the layer above swaps with part of it.
  T = [20., 10., 15.] ; call column_density(EOS, 3, T, S, R)
  h = [10., 4., 6., 0.] ; heat0 = sum(h(1:3)*T) ; tr(:,1) = [1., 2., 3.]
  call hybgen_column_unmix(CS, 3, tgt, T, S, R, EOS, 1, tr, trcflg, 1, qhrlx, h, .false., 1.e-6)
  call check_real_array(error, T, [20., 15., 15. - (4./6.)*5.], more="thick bottom layer: temperatures", thr=1.e-13)
  call check_real(error, sum(h(1:3)*T), heat0, more="thick bottom layer: heat conservation", thr=1.e-12)
  call check_real(error, R(2), 997.0, more="layer 2 takes the density of the former bottom layer", thr=1.e-10)
  call check_real_array(error, tr(:,1), [1., 3., 3. - (4./6.)*1.], more="thick bottom layer: tracer", thr=1.e-13)
end subroutine test_unmix_swap

!> A too-light bottom layer that is denser than the layer above is split into a sublayer that
!! joins the layer above and a remainder that is moved toward the target density.
subroutine test_unmix_split(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(hybgen_unmix_CS) :: CS ! The unmixing control structure
  type(EOS_type) :: EOS ! Linear equation of state
  real :: T(4), S(4), R(4), tgt(4), h(5), qhrlx(5) ! Properties of the column
  real :: tr(4,2) ! Passive tracers
  integer :: trcflg(2) ! The tracer types
  real :: R_before, Th0, ThT ! The initial bottom density [kg m-3], and heat contents [degC m]

  call set_linear_eos(EOS)
  CS%ref_pressure = 0.0 ; CS%hybiso = 5.0
  ! Densities of 996, 997, 998 and 998.4 kg m-3, and the bottom layer target of 999.5.
  T = [20., 15., 10., 8.] ; S(:) = 0.
  call column_density(EOS, 4, T, S, R)
  tgt = [996., 997.1, 998., 999.5] ; h = [10., 10., 10., 10., 0.] ; qhrlx = 1.0
  tr(:,1) = [1., 2., 3., 4.] ; tr(:,2) = T ; trcflg = [3, 2]
  R_before = R(4) ; Th0 = sum(h(1:4)*T)
  call hybgen_column_unmix(CS, 4, tgt, T, S, R, EOS, 2, tr, trcflg, 1, qhrlx, h, .false., 1.e-6)
  ! The layer moves half of its volume (q = 0.5) up to the layer above and doubles its T departure
  ! from layer 3: T4 = 8 + (8-10) = 6.
  call check_real_array(error, h(1:4), [10., 10., 15., 5.], more="thicknesses", thr=1.e-13)
  call check_real_array(error, T, [20., 15., 10., 6.], more="temperatures", thr=1.e-13)
  call check_real(error, R(4), 1000. - 0.2*6., more="bottom density", thr=1.e-10)
  call check(error, (R(4) > R_before) .and. (R(4) < tgt(4)), .true., more="density moves toward the target")
  ThT = sum(h(1:4)*T)
  call check_real(error, ThT, Th0, more="heat is conserved", thr=1.e-12)
  ! The passive tracer is mixed into layer 3, whereas the temperature-like tracer follows T.
  call check_real_array(error, tr(:,1), [1., 2., 3. + (5./15.)*(4.-3.), 4.], more="passive tracer", thr=1.e-13)
  call check_real_array(error, tr(:,2), T, more="temperature-like tracer follows T", thr=1.e-13)

  ! With a relaxation coefficient of 0.5, q is halved to 0.25 and frac_dts = 1/3.
  T = [20., 15., 10., 8.] ; call column_density(EOS, 4, T, S, R) ; h = [10., 10., 10., 10., 0.]
  qhrlx(4) = 0.5
  call hybgen_column_unmix(CS, 4, tgt, T, S, R, EOS, 0, tr, trcflg, 1, qhrlx, h, .false., 1.e-6)
  call check_real_array(error, h(1:4), [10., 10., 12.5, 7.5], more="relaxed thicknesses", thr=1.e-13)
  call check_real(error, T(4), 8. - 2./3., more="relaxed temperature", thr=1.e-13)
end subroutine test_unmix_split

!> Column integrated heat and salt are conserved in all of the unmixing branches.
subroutine test_unmix_conservation(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(hybgen_unmix_CS) :: CS ! The unmixing control structure
  type(EOS_type) :: EOS ! Linear equation of state
  real :: T(5), S(5), R(5), tgt(5), h(6), qhrlx(6) ! Properties of the column
  real :: tr(5,1) ! A passive tracer
  integer :: trcflg(1) ! The tracer type
  real :: Th0, Sh0, Trh0 ! Initial column integrals [degC m], [ppt m], [conc m]
  integer :: n

  call set_linear_eos(EOS)
  CS%ref_pressure = 0.0 ; CS%hybiso = 5.0
  trcflg = 3
  tgt = [996., 997., 998., 999., 1000.]
  do n = 1, 7
    ! Temperature, salinity and thicknesses vary from case to case; the bottom layers range from
    ! too dense to too light.
    T = [20., 15., 11., 9., 12.] + 1.5*real(n-1) - [0., 0., 0.4*real(n), 2.*real(n), 5.*real(n)]
    S = [0.1, 0.2, 0.3, 0.5, 0.2] * real(n)
    h = [10., 8., 12., 6.+real(n), 9., 0.] ; qhrlx = 1.0 ; qhrlx(5) = 0.7
    tr(:,1) = [1., 3., 2., 5., 4.]
    call column_density(EOS, 5, T, S, R)
    Th0 = sum(h(1:5)*T) ; Sh0 = sum(h(1:5)*S) ; Trh0 = sum(h(1:5)*tr(:,1))
    call hybgen_column_unmix(CS, 5, tgt, T, S, R, EOS, 1, tr, trcflg, 1, qhrlx, h, .false., 1.e-6)
    call check_real(error, sum(h(1:5)*T), Th0, more="heat, case "//to_string(n), thr=1.e-12*abs(Th0))
    call check_real(error, sum(h(1:5)*S), Sh0, more="salt, case "//to_string(n), thr=1.e-12*abs(Sh0))
    call check_real(error, sum(h(1:5)*tr(:,1)), Trh0, more="tracer, case "//to_string(n), thr=1.e-12*abs(Trh0))
    call check_real(error, sum(h(1:5)), 45.+real(n), more="thickness, case "//to_string(n), thr=1.e-12*45.)
    call check(error, all(h(1:5) >= 0.0), .true., more="non-negative thicknesses, case "//to_string(n))
  enddo
end subroutine test_unmix_conservation

!> Unmixing does nothing in fixed-coordinate layers, in terrain-following columns, or if the
!! layer above is not close to its target density.
subroutine test_unmix_disabled(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(hybgen_unmix_CS) :: CS ! The unmixing control structure
  type(EOS_type) :: EOS ! Linear equation of state
  real :: T0(4), T(4), S(4), R(4), R0(4), tgt(4), h(5), qhrlx(5) ! Properties of the column
  real :: tr(4,1) ! A passive tracer
  integer :: trcflg(1) ! The tracer type

  call set_linear_eos(EOS)
  CS%ref_pressure = 0.0 ; CS%hybiso = 5.0
  T0 = [10., 10., 10., 20.] ; S(:) = 0.
  tgt = [996., 997., 998., 999.] ; qhrlx = 1.0 ; trcflg = 3 ; tr(:,1) = 1.0

  ! The entraining case, with the bottom layer fixed.
  T = T0 ; call column_density(EOS, 4, T, S, R) ; h = [10., 10., 10., 5., 0.]
  call hybgen_column_unmix(CS, 4, tgt, T, S, R, EOS, 1, tr, trcflg, 3, qhrlx, h, .false., 1.e-6)
  call check_real_array(error, T, T0, more="fixed layers are not unmixed", thr=0.)
  call check_real_array(error, h(1:4), [10., 10., 10., 5.], more="fixed layers keep their thicknesses", thr=0.)

  T = T0 ; call column_density(EOS, 4, T, S, R) ; h = [10., 10., 10., 5., 0.]
  call hybgen_column_unmix(CS, 4, tgt, T, S, R, EOS, 1, tr, trcflg, 1, qhrlx, h, .true., 1.e-6)
  call check_real_array(error, T, T0, more="terrain-following columns are not unmixed", thr=0.)

  ! The same column, not fixed and not terrain-following, is unmixed.
  T = T0 ; call column_density(EOS, 4, T, S, R) ; h = [10., 10., 10., 5., 0.]
  call hybgen_column_unmix(CS, 4, tgt, T, S, R, EOS, 1, tr, trcflg, 1, qhrlx, h, .false., 1.e-6)
  call check(error, h(4) == 0.0, .true., more="control: the bottom layer is merged")

  ! The splitting needs the layer above to be within hybiso of its target.
  CS%hybiso = 0.0
  T = [20., 15., 10., 8.] ; T0 = T ; call column_density(EOS, 4, T, S, R) ; R0 = R
  h = [10., 10., 10., 10., 0.] ; tgt = [996., 997., 998., 999.5]
  call hybgen_column_unmix(CS, 4, tgt, T, S, R, EOS, 1, tr, trcflg, 1, qhrlx, h, .false., 1.e-6)
  call check_real_array(error, T, T0, more="hybiso=0 prevents splitting", thr=0.)
  call check_real_array(error, R, R0, more="hybiso=0 leaves the densities alone", thr=0.)
end subroutine test_unmix_disabled

!> Set up a PLM interpolation control structure that reproduces a linear profile exactly.
subroutine set_plm_interp(interp_CS)
  type(interp_CS_type), intent(out) :: interp_CS !< Interpolation controls

  call set_interp_scheme(interp_CS, "PLM")
  call set_interp_extrap(interp_CS, .true.)
  call set_interp_answer_date(interp_CS, 99991231)
end subroutine set_plm_interp

!> Build a HyCOM column for the linearly stratified test column of four 10 m layers whose density is
!! 996 + 0.02*z' at the layer centers (T = 20 - 0.1 z', S = 0).
subroutine hycom_linear_column(EOS, remap_CS, T, S, h, z, p)
  type(EOS_type),     intent(out) :: EOS  !< Linear equation of state
  type(remapping_CS), intent(out) :: remap_CS !< Remapping control structure
  real,               intent(out) :: T(4) !< Temperature [degC]
  real,               intent(out) :: S(4) !< Salinity [ppt]
  real,               intent(out) :: h(4) !< Layer thicknesses [m]
  real,               intent(out) :: z(5) !< Interface depths [m]
  real,               intent(out) :: p(4) !< Pressure [Pa]
  integer :: k

  call set_linear_eos(EOS)
  call initialize_remapping(remap_CS, 'PLM', boundary_extrapolation=.true., &
                            h_neglect=1.e-30, h_neglect_edge=1.e-30)
  do k = 1, 4 ; T(k) = 20. - 0.1*(10.*(real(k) - 0.5)) ; h(k) = 10. ; z(k) = 10.*real(k-1) ; enddo
  z(5) = 40. ; S(:) = 0. ; p(:) = 0.
end subroutine hycom_linear_column

!> In a linearly stratified column the interfaces are found at the depths of the target densities.
subroutine test_hycom_linear(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(hycom_CS), pointer :: CS => null() ! The HyCOM coordinate control structure
  type(EOS_type) :: EOS ! Linear equation of state
  type(remapping_CS) :: remap_CS ! Remapping control structure
  type(interp_CS_type) :: interp_CS ! Interpolation controls
  real :: T(4), S(4), h(4), z(5), p(4), z_new(5) ! The column and its new grid [degC], [ppt], [m], [Pa]
  real :: tol   ! The tolerance for interface positions [m]

  call hycom_linear_column(EOS, remap_CS, T, S, h, z, p)
  call set_plm_interp(interp_CS)
  call init_coord_hycom(CS, 4, [0., 0., 0., 0.], [995., 996.1, 996.4, 996.7, 997.], interp_CS)
  call check(error, associated(CS), .true., more="associated after init")
  call set_hycom_params(CS, only_improves=.false.)

  ! The densities at depths of 5, 20 and 35 m are 996.1, 996.4 and 996.7.  The interface depths are
  ! linear in density, so are found to the Newton-Raphson tolerance of the interpolation, with some
  ! roundoff on densities near 1000.
  tol = 1.e-8
  z_new(:) = -1.0
  call build_hycom1_column(CS, remap_CS, EOS, 4, 1, 1, 40., h, T, S, p, z, z_new, h_neglect=1.e-30)
  call check_real_array(error, z_new, [0., 5., 20., 35., 40.], more="interfaces at target densities", thr=tol)
  call check_real(error, z_new(5), 40., more="bottom is at the total depth", thr=0.)
  call end_coord_hycom(CS)
  call check(error, associated(CS), .false., more="associated after end")

  ! Targets that reproduce the source interfaces give back the source grid.
  call init_coord_hycom(CS, 4, [0., 0., 0., 0.], [995., 996.2, 996.4, 996.6, 997.], interp_CS)
  call build_hycom1_column(CS, remap_CS, EOS, 4, 1, 1, 40., h, T, S, p, z, z_new, h_neglect=1.e-30)
  call check_real_array(error, z_new, z, more="targets at source interfaces", thr=tol)
  call end_coord_hycom(CS)
  call end_remapping(remap_CS)
end subroutine test_hycom_linear

!> The interfaces are never shallower than a nominal z* grid built from the coordinate resolution.
subroutine test_hycom_zstar(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(hycom_CS), pointer :: CS => null() ! The HyCOM coordinate control structure
  type(EOS_type) :: EOS ! Linear equation of state
  type(remapping_CS) :: remap_CS ! Remapping control structure
  type(interp_CS_type) :: interp_CS ! Interpolation controls
  real :: T(4), S(4), h(4), z(5), p(4), z_new(5) ! The column and its new grid [degC], [ppt], [m], [Pa]
  real :: tol   ! The tolerance for interface positions [m]

  call hycom_linear_column(EOS, remap_CS, T, S, h, z, p)
  call set_plm_interp(interp_CS)
  tol = 1.e-8
  ! The isopycnal positions would be 0, 5, 20, 35 and 40 m.
  call init_coord_hycom(CS, 4, [10., 10., 10., 10.], [995., 996.1, 996.4, 996.7, 997.], interp_CS)
  call build_hycom1_column(CS, remap_CS, EOS, 4, 1, 1, 40., h, T, S, p, z, z_new, h_neglect=1.e-30)
  ! The nominal depths are 10, 20, 30 and 40 m, so interfaces 2 and 3 are pushed to 10 and 20 m.
  call check_real_array(error, z_new, [0., 10., 20., 35., 40.], more="nominal z* grid as a lower bound", thr=tol)
  call end_coord_hycom(CS)

  ! If the ocean is twice as deep as the column then the nominal depths are halved by the z* stretching.
  call init_coord_hycom(CS, 4, [20., 20., 0., 0.], [995., 996.1, 996.4, 996.7, 997.], interp_CS)
  call build_hycom1_column(CS, remap_CS, EOS, 4, 1, 1, 80., h, T, S, p, z, z_new, h_neglect=1.e-30)
  call check_real_array(error, z_new, [0., 10., 20., 35., 40.], more="stretched nominal depths", thr=tol)
  call end_coord_hycom(CS)

  ! Without the stretching a resolution of 20 m would put the interfaces at 20, 40 and 40 m, and the
  ! scale factor zScale applies to the resolution in the same way.
  call init_coord_hycom(CS, 4, [10., 10., 0., 0.], [995., 996.1, 996.4, 996.7, 997.], interp_CS)
  call build_hycom1_column(CS, remap_CS, EOS, 4, 1, 1, 40., h, T, S, p, z, z_new, zScale=2.0, h_neglect=1.e-30)
  call check_real_array(error, z_new, [0., 20., 40., 40., 40.], more="zScale applied to the resolution", thr=tol)
  call end_coord_hycom(CS)
  call end_remapping(remap_CS)
end subroutine test_hycom_zstar

!> The maximum interface depths and layer thicknesses limit the interface positions.
subroutine test_hycom_maxima(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(hycom_CS), pointer :: CS => null() ! The HyCOM coordinate control structure
  type(EOS_type) :: EOS ! Linear equation of state
  type(remapping_CS) :: remap_CS ! Remapping control structure
  type(interp_CS_type) :: interp_CS ! Interpolation controls
  real :: T(4), S(4), h(4), z(5), p(4), z_new(5) ! The column and its new grid [degC], [ppt], [m], [Pa]
  real :: tol   ! The tolerance for interface positions [m]

  call hycom_linear_column(EOS, remap_CS, T, S, h, z, p)
  call set_plm_interp(interp_CS)
  tol = 1.e-8
  ! The isopycnal interfaces are at 0, 5, 20, 35 and 40 m.

  call init_coord_hycom(CS, 4, [0., 0., 0., 0.], [995., 996.1, 996.4, 996.7, 997.], interp_CS)
  call set_hycom_params(CS, max_interface_depths=[0., 4., 100., 30., 40.])
  call build_hycom1_column(CS, remap_CS, EOS, 4, 1, 1, 40., h, T, S, p, z, z_new, h_neglect=1.e-30)
  call check_real_array(error, z_new, [0., 4., 20., 30., 40.], more="maximum interface depths", thr=tol)
  call end_coord_hycom(CS)

  call init_coord_hycom(CS, 4, [0., 0., 0., 0.], [995., 996.1, 996.4, 996.7, 997.], interp_CS)
  call set_hycom_params(CS, max_layer_thickness=[100., 100., 8., 100.])
  call build_hycom1_column(CS, remap_CS, EOS, 4, 1, 1, 40., h, T, S, p, z, z_new, h_neglect=1.e-30)
  ! Interface 4 can be at most 8 m below interface 3, which is at 20 m.
  call check_real_array(error, z_new, [0., 5., 20., 28., 40.], more="maximum layer thicknesses", thr=tol)
  call end_coord_hycom(CS)

  call init_coord_hycom(CS, 4, [0., 0., 0., 0.], [995., 996.1, 996.4, 996.7, 997.], interp_CS)
  call set_hycom_params(CS, max_interface_depths=[0., 4., 100., 100., 40.], max_layer_thickness=[3., 5., 8., 100.])
  call build_hycom1_column(CS, remap_CS, EOS, 4, 1, 1, 40., h, T, S, p, z, z_new, h_neglect=1.e-30)
  ! Interface 2 is limited by the thickness of layer 1 (3 m), interface 3 by the thickness of layer 2
  ! (3+5 m) and interface 4 by the thickness of layer 3 (8+8 m).
  call check_real_array(error, z_new, [0., 3., 8., 16., 40.], more="both limits", thr=tol)
  call end_coord_hycom(CS)
  call end_remapping(remap_CS)
end subroutine test_hycom_maxima

!> A column with a density inversion, or targets outside the range of the column, still gives
!! monotonic interfaces that span the column.
subroutine test_hycom_inversion(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(hycom_CS), pointer :: CS => null() ! The HyCOM coordinate control structure
  type(EOS_type) :: EOS ! Linear equation of state
  type(remapping_CS) :: remap_CS ! Remapping control structure
  type(interp_CS_type) :: interp_CS ! Interpolation controls
  real :: T(4), S(4), h(4), z(5), p(4), z_new(5) ! The column and its new grid [degC], [ppt], [m], [Pa]
  real :: Tinv(4) ! A temperature profile with a density inversion [degC]
  logical :: monotone
  integer :: k

  call hycom_linear_column(EOS, remap_CS, T, S, h, z, p)
  call set_plm_interp(interp_CS)

  ! The bottom layer is lighter than all the others, so the monotonic density profile is
  ! uniform and equal to the bottom value (and all target densities are denser).
  Tinv = [17., 15., 13., 25.]
  call init_coord_hycom(CS, 4, [0., 0., 0., 0.], [995., 996.1, 996.4, 996.7, 997.], interp_CS)
  call build_hycom1_column(CS, remap_CS, EOS, 4, 1, 1, 40., h, Tinv, S, p, z, z_new, h_neglect=1.e-30)
  monotone = .true.
  do k = 1, 4 ; if (z_new(k+1) < z_new(k)) monotone = .false. ; enddo
  call check(error, monotone, .true., more="monotonic interfaces for inverted column")
  call check_real_array(error, z_new, [0., 40., 40., 40., 40.], &
                        more="all targets denser than the uniform profile", thr=0.)
  call end_coord_hycom(CS)

  ! Targets that are all lighter than the lightest water place every interface at the surface, and
  ! targets that are all denser place them at the bottom.
  call init_coord_hycom(CS, 4, [0., 0., 0., 0.], [990., 990., 991., 992., 993.], interp_CS)
  call build_hycom1_column(CS, remap_CS, EOS, 4, 1, 1, 40., h, T, S, p, z, z_new, h_neglect=1.e-30)
  call check_real_array(error, z_new, [0., 0., 0., 0., 40.], more="targets lighter than the column", thr=0.)
  call end_coord_hycom(CS)
  call init_coord_hycom(CS, 4, [0., 0., 0., 0.], [1000., 1001., 1002., 1003., 1004.], interp_CS)
  call build_hycom1_column(CS, remap_CS, EOS, 4, 1, 1, 40., h, T, S, p, z, z_new, h_neglect=1.e-30)
  call check_real_array(error, z_new, [0., 40., 40., 40., 40.], more="targets denser than the column", thr=0.)
  call end_coord_hycom(CS)
  call end_remapping(remap_CS)
end subroutine test_hycom_inversion

!> With only_improves, an interface that is already at its target density stays in place.
subroutine test_hycom_only_improves(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(hycom_CS), pointer :: CS => null() ! The HyCOM coordinate control structure
  type(EOS_type) :: EOS ! Linear equation of state
  type(remapping_CS) :: remap_CS ! Remapping control structure
  type(interp_CS_type) :: interp_CS ! Interpolation controls
  real :: T(4), S(4), h(4), z(5), p(4), z_new(5) ! The column and its new grid [degC], [ppt], [m], [Pa]
  real :: z_ref(5) ! The interface positions without the only_improves option [m]
  real :: Tnl(4) ! The temperature of a column with a density step [degC]
  integer :: k
  real :: tol   ! The tolerance for interface positions [m]

  call hycom_linear_column(EOS, remap_CS, T, S, h, z, p)
  call set_plm_interp(interp_CS)
  tol = 1.e-8

  ! Targets matching the source interfaces are reproduced.
  call init_coord_hycom(CS, 4, [0., 0., 0., 0.], [995., 996.2, 996.4, 996.6, 997.], interp_CS)
  call set_hycom_params(CS, only_improves=.true.)
  call build_hycom1_column(CS, remap_CS, EOS, 4, 1, 1, 40., h, T, S, p, z, z_new, h_neglect=1.e-30)
  call check_real_array(error, z_new, z, more="only_improves, targets at the source interfaces", thr=tol)
  call end_coord_hycom(CS)

  ! With a source interface that is farther from its target than the new interface would be, it moves,
  ! so the result matches the one without the option.
  call init_coord_hycom(CS, 4, [0., 0., 0., 0.], [995., 996.1, 996.4, 996.7, 997.], interp_CS)
  call set_hycom_params(CS, only_improves=.false.)
  call build_hycom1_column(CS, remap_CS, EOS, 4, 1, 1, 40., h, T, S, p, z, z_ref, h_neglect=1.e-30)
  call set_hycom_params(CS, only_improves=.true.)
  call build_hycom1_column(CS, remap_CS, EOS, 4, 1, 1, 40., h, T, S, p, z, z_new, h_neglect=1.e-30)
  call check_real_array(error, z_new, z_ref, more="only_improves, moving interfaces", thr=tol)
  call end_coord_hycom(CS)

  ! In a column whose density is 996.1, 996.5, 996.6 and 997.9 kg m-3 in the layers, the slope of layer 3 is limited
  ! to twice the smaller difference to its neighbors, so the PLM profile in layer 3 goes from 996.5 to 996.7 kg m-3
  ! and a target of 996.7 kg m-3 for interface 3 is found at its bottom, 30 m, when the option is off.
  Tnl(:) = 20. - ([996.1, 996.5, 996.6, 997.9] - 996.) / 0.2
  call init_coord_hycom(CS, 4, [0., 0., 0., 0.], [995., 996.4, 996.7, 997.5, 999.], interp_CS)
  call set_hycom_params(CS, only_improves=.false.)
  call build_hycom1_column(CS, remap_CS, EOS, 4, 1, 1, 40., h, Tnl, S, p, z, z_ref, h_neglect=1.e-30)
  call check_real(error, z_ref(3), 30., thr=tol, more="no only_improves, interface 3 at the bottom of layer 3")
  call set_hycom_params(CS, only_improves=.true.)
  call build_hycom1_column(CS, remap_CS, EOS, 4, 1, 1, 40., h, Tnl, S, p, z, z_new, h_neglect=1.e-30)
  ! The option must change the result here, and every interface is either at its source position or where it is
  ! without the option.
  call check(error, abs(z_new(3) - z_ref(3)) > 1.0, .true., more="only_improves changes interface 3")
  call check_real(error, z_new(3), z(3), thr=tol, more="only_improves, interface 3 stays at its source depth")
  do k = 2, 4
    call check(error, min(abs(z_new(k) - z(k)), abs(z_new(k) - z_ref(k))) < tol, .true., &
               more="only_improves, interface "//to_string(k)//" is at the source depth or the unconstrained depth")
  enddo
  call end_coord_hycom(CS)
  call end_remapping(remap_CS)
end subroutine test_hycom_only_improves

!> Check that the HyCOM coordinate with target densities and resolutions that vary in the horizontal gives for each
!! column the same interfaces as the coordinate with the same targets for all columns, with and without the
!! only_improves option (whose target anomaly has a separate form for the varying targets), for a column with a
!! uniform stratification and for one with density steps that are not captured by the piecewise linear profiles.
subroutine test_hycom_3d(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(hycom_CS), pointer :: CS3 => null() ! The HyCOM coordinate control structure with varying targets
  type(hycom_CS), pointer :: CS2 => null() ! The HyCOM coordinate control structure with uniform targets
  type(ocean_grid_type) :: G ! A grid of 3 x 3 ocean points, of which only the extent and mask are set
  type(EOS_type) :: EOS ! Linear equation of state
  type(remapping_CS) :: remap_CS ! Remapping control structure
  type(interp_CS_type) :: interp_CS ! Interpolation controls
  real :: T(4), S(4), h(4), z(5), p(4), z3(5), z2(5) ! The column and its new grids [degC], [ppt], [m], [Pa]
  real :: Tnl(4) ! The temperature of a column with density steps [degC]
  real :: res(4) ! The nominal resolutions [m]
  real :: tgt(5,2) ! The target densities of the two kinds of column [kg m-3]
  real, allocatable :: res3(:,:,:), tgt3(:,:,:) ! The nominal resolutions and targets in each column [m], [kg m-3]
  integer :: ic, io, ix, jy, nk
  logical :: oi
  character(len=60) :: lab

  nk = 4
  G%isd = 1 ; G%ied = 3 ; G%jsd = 1 ; G%jed = 3 ; G%isc = 2 ; G%iec = 2 ; G%jsc = 2 ; G%jec = 2
  allocate(G%mask2dT(1:3,1:3), source=1.0)
  call hycom_linear_column(EOS, remap_CS, T, S, h, z, p)
  call set_plm_interp(interp_CS)
  Tnl(:) = 20. - ([996.1, 996.5, 996.6, 997.9] - 996.) / 0.2
  res(:) = [12.0, 10.0, 8.0, 6.0]
  tgt(:,1) = [995., 996.2, 996.4, 996.6, 997.]
  tgt(:,2) = [995., 996.4, 996.7, 997.5, 999.]
  ! The targets and resolutions of the columns at i = 1 and 3 are those of kind 1 and kind 2, respectively
  allocate(res3(1:3,1:3,nk), tgt3(1:3,1:3,nk+1))
  do jy=1,3 ; do ix=1,3
    res3(ix,jy,:) = res(:) * real(ix)
    tgt3(ix,jy,:) = tgt(:,1) ; if (ix == 3) tgt3(ix,jy,:) = tgt(:,2)
  enddo ; enddo
  call init_3d_coord_hycom(CS3, G, nk, res3, tgt3, interp_CS)

  do ic=1,2 ; do io=1,2
    oi = (io == 2)
    call set_hycom_params(CS3, only_improves=oi)
    ! Columns at i = 1 and 3 have the targets of kind 1 and 2, and the resolutions that are 1 and 3 times res
    do ix=1,3,2
      call init_coord_hycom(CS2, nk, res * real(ix), tgt(:,merge(1, 2, ix == 1)), interp_CS)
      call set_hycom_params(CS2, only_improves=oi)
      lab = "column "//to_string(ic)//", i="//to_string(ix)//", only_improves="//merge("T", "F", oi)
      z3(:) = 0.0 ; z2(:) = 0.0
      if (ic == 1) then
        call build_hycom1_column(CS3, remap_CS, EOS, 4, ix, 2, 40., h, T, S, p, z, z3, h_neglect=1.e-30)
        call build_hycom1_column(CS2, remap_CS, EOS, 4, 1, 1, 40., h, T, S, p, z, z2, h_neglect=1.e-30)
      else
        call build_hycom1_column(CS3, remap_CS, EOS, 4, ix, 2, 40., h, Tnl, S, p, z, z3, h_neglect=1.e-30)
        call build_hycom1_column(CS2, remap_CS, EOS, 4, 1, 1, 40., h, Tnl, S, p, z, z2, h_neglect=1.e-30)
      endif
      call check_real_array(error, z3, z2, more="varying targets match uniform targets, "//trim(lab), thr=1.0e-12)
      call end_coord_hycom(CS2)
    enddo
  enddo ; enddo
  call end_coord_hycom(CS3)
  call end_remapping(remap_CS)
  deallocate(res3, tgt3, G%mask2dT)
end subroutine test_hycom_3d

end module MOM_hybgen_tests
