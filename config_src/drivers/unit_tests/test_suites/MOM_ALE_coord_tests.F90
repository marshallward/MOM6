! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the column builders of the z*, sigma and rho vertical coordinates.
!!
!! The routines tested here work in internal thickness units [H ~> m or kg m-2] or [Z ~> m].  With
!! all unit-conversion factors set to 1 these are numerically the same as meters, which is what is
!! assumed in the comments below.  Interface positions are heights, positive upward, so the
!! sea floor is at -depth and the sea surface is at eta = totalThickness - depth.
module MOM_ALE_coord_tests

use coord_zlike,    only : zlike_CS, init_coord_zlike, set_zlike_params, build_zstar_column, end_coord_zlike
use coord_sigma,    only : sigma_CS, init_coord_sigma, set_sigma_params, build_sigma_column, end_coord_sigma
use coord_rho,      only : rho_CS, init_coord_rho, set_rho_params, build_rho_column, end_coord_rho
use coord_rho,      only : old_inflate_layers_1d, copy_finite_thicknesses, build_rho_column_iteratively
use MOM_remapping,  only : remapping_CS, initialize_remapping, end_remapping
use regrid_interp,  only : interp_CS_type, set_interp_scheme, set_interp_extrap, set_interp_answer_date
use MOM_EOS,        only : EOS_type, EOS_manual_init, EOS_LINEAR
use regrid_consts,  only : coordinateMode, coordinateUnits, state_dependent
use regrid_consts,  only : REGRIDDING_LAYER, REGRIDDING_ZSTAR, REGRIDDING_RHO, REGRIDDING_SIGMA, REGRIDDING_HYCOM1
use regrid_consts,  only : REGRIDDING_SIGMA_SHELF_ZSTAR, REGRIDDING_ADAPTIVE, REGRIDDING_HYBGEN, REGRIDDING_ARBITRARY
use testdrive,      only : error_type, new_unittest, unittest_type
use MOM_testdrive_utils, only : check, check_real, check_real_array

implicit none ; private

public :: collect_tests

contains

!> Collect the ALE coordinate column builder tests.
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("zlike lifecycle", test_zlike_lifecycle), &
    new_unittest("zstar flat surface reproduces resolution", test_zstar_flat), &
    new_unittest("zstar stretches with positive eta", test_zstar_stretch_up), &
    new_unittest("zstar compresses with negative eta", test_zstar_stretch_down), &
    new_unittest("zstar thickness conserved and monotonic", test_zstar_conserved), &
    new_unittest("zstar bottom layers squeezed in shallow water", test_zstar_shallow), &
    new_unittest("zstar min_thickness capped at mean thickness", test_zstar_min_cap), &
    new_unittest("zstar zScale and eta_orig", test_zstar_zscale_eta), &
    new_unittest("zstar rigid top at zero matches default", test_zstar_rigid_zero), &
    new_unittest("zstar rigid top below surface", test_zstar_rigid_below), &
    new_unittest("sigma lifecycle", test_sigma_lifecycle), &
    new_unittest("sigma layers are fractions of the column", test_sigma_fractions), &
    new_unittest("sigma flat surface and uniform fractions", test_sigma_uniform), &
    new_unittest("sigma inflates thin layers", test_sigma_inflate), &
    new_unittest("rho lifecycle", test_rho_lifecycle), &
    new_unittest("rho linear stratification places target densities", test_rho_linear), &
    new_unittest("rho integrating downward", test_rho_downward), &
    new_unittest("rho out-of-range targets inflate vanished layers", test_rho_out_of_range), &
    new_unittest("rho single massive layer", test_rho_single_layer), &
    new_unittest("rho column from the iterative builder", test_rho_iterative), &
    new_unittest("copy_finite_thicknesses", test_copy_finite_thicknesses), &
    new_unittest("old_inflate_layers_1d", test_old_inflate_layers), &
    new_unittest("coordinate modes, units and state dependence", test_regrid_consts) ]
end subroutine collect_tests

!> Check that the zlike control structure can be initialized and deallocated.
subroutine test_zlike_lifecycle(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(zlike_CS), pointer :: CS ! The z-like coordinate control structure
  real :: zi(3) ! Interface positions [m]

  nullify(CS)
  call init_coord_zlike(CS, 2, [10., 20.])
  call check(error, associated(CS), .true., more="associated after init")
  call set_zlike_params(CS, min_thickness=0.5)
  ! The minimum thickness of 0.5 does not bind for the 10 m and 20 m layers of a 30 m column.
  call build_zstar_column(CS, 30., 30., zi)
  call check_real_array(error, zi, [0., -10., -30.], more="column built from initialized CS", thr=0.)
  call end_coord_zlike(CS)
  call check(error, associated(CS), .false., more="associated after end")
end subroutine test_zlike_lifecycle

!> With a flat free surface (eta=0) a z* column reproduces the target resolution exactly.
subroutine test_zstar_flat(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(zlike_CS), pointer :: CS ! The z-like coordinate control structure
  real :: zi(5) ! Interface positions [m]

  nullify(CS)
  call init_coord_zlike(CS, 4, [10., 20., 30., 40.])
  call set_zlike_params(CS, min_thickness=0.1)
  ! The depth equals the total thickness, so eta=0 and the stretching is exactly 1.
  call build_zstar_column(CS, 100., 100., zi)
  call check_real_array(error, zi, [0., -10., -30., -60., -100.], &
                        more="interfaces equal the cumulative resolution", thr=0.)
  call end_coord_zlike(CS)
end subroutine test_zstar_flat

!> A column with the surface raised by eta is stretched by (H+eta)/H.
subroutine test_zstar_stretch_up(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(zlike_CS), pointer :: CS ! The z-like coordinate control structure
  real :: zi(5) ! Interface positions [m]
  real :: s     ! The stretching factor [nondim]

  nullify(CS)
  call init_coord_zlike(CS, 4, [10., 20., 30., 40.])
  call set_zlike_params(CS, min_thickness=0.1)
  s = 110. / 100.
  ! eta = +10 m, so layer thicknesses are s*[10,20,30,40] and the top is at eta=10.  The tolerance
  ! allows for a few roundoff errors on values of order 100.
  call build_zstar_column(CS, 100., 110., zi)
  call check_real_array(error, zi, [10., 10. - 10.*s, 10. - 30.*s, 10. - 60.*s, -100.], &
                        more="stretched interfaces", thr=1.e-12)
  call check_real(error, zi(1), 10., more="top is at eta", thr=0.)
  call check_real(error, zi(5), -100., more="bottom is at -depth", thr=0.)
  call end_coord_zlike(CS)
end subroutine test_zstar_stretch_up

!> A column with the surface lowered by eta is compressed by (H+eta)/H.
subroutine test_zstar_stretch_down(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(zlike_CS), pointer :: CS ! The z-like coordinate control structure
  real :: zi(5) ! Interface positions [m]
  real :: s     ! The stretching factor [nondim]

  nullify(CS)
  call init_coord_zlike(CS, 4, [10., 20., 30., 40.])
  call set_zlike_params(CS, min_thickness=0.1)
  s = 80. / 100.
  call build_zstar_column(CS, 100., 80., zi)
  call check_real_array(error, zi, [-20., -20. - 10.*s, -20. - 30.*s, -20. - 60.*s, -100.], &
                        more="compressed interfaces for eta=-20", thr=1.e-12)
  call end_coord_zlike(CS)
end subroutine test_zstar_stretch_down

!> The interfaces span exactly [-depth, eta] and are monotonic for a range of free surface heights.
subroutine test_zstar_conserved(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(zlike_CS), pointer :: CS ! The z-like coordinate control structure
  real :: zi(6)     ! Interface positions [m]
  real :: eta(4)    ! Free surface heights [m]
  real :: h_min     ! The smallest layer thickness [m]
  integer :: n, k

  nullify(CS)
  call init_coord_zlike(CS, 5, [5., 10., 15., 20., 25.])
  call set_zlike_params(CS, min_thickness=0.01)
  eta = [-30., -1., 0., 40.]
  do n = 1, size(eta)
    call build_zstar_column(CS, 75., 75. + eta(n), zi)
    call check_real(error, zi(1), eta(n), more="top is at eta", thr=0.)
    call check_real(error, zi(6), -75., more="bottom is at -depth", thr=0.)
    h_min = huge(h_min)
    do k = 1, 5 ; h_min = min(h_min, zi(k) - zi(k+1)) ; enddo
    call check(error, h_min >= 0.01, .true., more="all layers at least min_thickness")
  enddo
  call end_coord_zlike(CS)
end subroutine test_zstar_conserved

!> If the depth is less than the sum of the target resolution, the deepest layers are squeezed to
!! the minimum thickness and the layers above are not disturbed.
subroutine test_zstar_shallow(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(zlike_CS), pointer :: CS ! The z-like coordinate control structure
  real :: zi(5) ! Interface positions [m]

  nullify(CS)
  call init_coord_zlike(CS, 4, [10., 20., 30., 40.])
  call set_zlike_params(CS, min_thickness=0.5)
  ! The notional bottom of layer 4 is at -100 but the sea floor is at -50, so layer 4 is squeezed to
  ! 0.5 m, while the interfaces above it are undisturbed.
  call build_zstar_column(CS, 50., 50., zi)
  call check_real_array(error, zi, [0., -10., -30., -49.5, -50.], more="shallow column", thr=0.)
  call end_coord_zlike(CS)
end subroutine test_zstar_shallow

!> The minimum thickness is limited to the mean layer thickness, so that all layers can fit.
subroutine test_zstar_min_cap(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(zlike_CS), pointer :: CS ! The z-like coordinate control structure
  real :: zi(5) ! Interface positions [m]

  nullify(CS)
  call init_coord_zlike(CS, 4, [10., 20., 30., 40.])
  call set_zlike_params(CS, min_thickness=100.)
  ! With a 40 m column the effective minimum thickness is 40/4 = 10 m, giving uniform layers.
  call build_zstar_column(CS, 40., 40., zi)
  call check_real_array(error, zi, [0., -10., -20., -30., -40.], more="uniform layers", thr=0.)
  call end_coord_zlike(CS)
end subroutine test_zstar_min_cap

!> The zScale argument converts the resolution to the units of the interfaces, and eta_orig sets
!! the position of the top interface.
subroutine test_zstar_zscale_eta(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(zlike_CS), pointer :: CS ! The z-like coordinate control structure
  real :: zi(3) ! Interface positions [m]

  nullify(CS)
  call init_coord_zlike(CS, 2, [5., 5.])
  call set_zlike_params(CS, min_thickness=0.1)
  ! The resolution is scaled by 2, giving 10 m layers in a 20 m column.
  call build_zstar_column(CS, 20., 20., zi, zScale=2.)
  call check_real_array(error, zi, [0., -10., -20.], more="zScale=2", thr=0.)
  ! The stretching is still based on the total thickness, but the top is placed at eta_orig.
  call build_zstar_column(CS, 20., 20., zi, eta_orig=3.)
  call check_real_array(error, zi, [3., -2., -20.], more="eta_orig=3", thr=0.)
  call end_coord_zlike(CS)
end subroutine test_zstar_zscale_eta

!> With a rigid top at z=0 the new z* definition gives the same column as the default.
subroutine test_zstar_rigid_zero(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(zlike_CS), pointer :: CS ! The z-like coordinate control structure
  real :: zi(5), zi_rigid(5) ! Interface positions [m]
  real :: eta(3) ! Free surface heights [m]
  integer :: n

  nullify(CS)
  call init_coord_zlike(CS, 4, [10., 20., 30., 40.])
  call set_zlike_params(CS, min_thickness=0.1)
  ! A positive eta would be clamped to the rigid top at z=0, so only non-positive values are used.
  eta = [0., -20., -5.]
  do n = 1, size(eta)
    call build_zstar_column(CS, 100., 100. + eta(n), zi)
    call build_zstar_column(CS, 100., 100. + eta(n), zi_rigid, z_rigid_top=0., eta_orig=eta(n))
    ! The expressions are algebraically identical, but the order of operations differs slightly.
    call check_real_array(error, zi_rigid(2:5), zi(2:5), more="rigid top at 0 matches default", thr=1.e-12)
  enddo
  call end_coord_zlike(CS)
end subroutine test_zstar_rigid_zero

!> With a rigid top below the surface the column starts at the rigid top, the first layer is squeezed to
!! the minimum thickness and the notional z* levels are measured from the rigid top.
subroutine test_zstar_rigid_below(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(zlike_CS), pointer :: CS ! The z-like coordinate control structure
  real :: zi(5) ! Interface positions [m]

  nullify(CS)
  call init_coord_zlike(CS, 4, [10., 10., 10., 10.])
  call set_zlike_params(CS, min_thickness=0.1)
  ! The rigid top is at -10 m and the total thickness is 90 m in 100 m of water, so eta=-10 and the
  ! stretching is 90/(100-10)=1.  The notional level z*=-10 is at the rigid top, so the first layer
  ! has only the minimum thickness, while the next levels at z*=-20 and -30 are at -20 and -30.
  call build_zstar_column(CS, 100., 90., zi, z_rigid_top=-10., eta_orig=-10.)
  call check_real_array(error, zi, [-10., -10.1, -20., -30., -100.], more="rigid top at -10", thr=1.e-12)
  call end_coord_zlike(CS)
end subroutine test_zstar_rigid_below

!> Check that the sigma control structure can be initialized and deallocated.
subroutine test_sigma_lifecycle(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(sigma_CS), pointer :: CS => null() ! The sigma coordinate control structure
  real :: zi(3) ! Interface positions [m]

  call init_coord_sigma(CS, 2, [0.25, 0.75])
  call check(error, associated(CS), .true., more="associated after init")
  call set_sigma_params(CS, min_thickness=0.)
  call build_sigma_column(CS, 8., 8., zi)
  call check_real_array(error, zi, [0., -2., -8.], more="column built from initialized CS", thr=0.)
  call end_coord_sigma(CS)
  call check(error, associated(CS), .false., more="associated after end")
end subroutine test_sigma_lifecycle

!> Sigma layers are the given fractions of the total thickness, with the bottom at -depth.
subroutine test_sigma_fractions(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(sigma_CS), pointer :: CS => null() ! The sigma coordinate control structure
  real :: zi(5) ! Interface positions [m]

  call init_coord_sigma(CS, 4, [0.1, 0.2, 0.3, 0.4])
  call set_sigma_params(CS, min_thickness=0.)
  ! The surface is 20 m above the flat-surface level, so the layers are 12, 24, 36 and 48 m thick.
  ! The expected values are exact apart from the rounding of the fractions, e.g. 0.1*120.
  call build_sigma_column(CS, 100., 120., zi)
  call check_real_array(error, zi, [20., 8., -16., -52., -100.], more="eta=20", thr=1.e-12)
  call check_real(error, zi(1), 20., more="top is at eta", thr=1.e-12)
  call end_coord_sigma(CS)
end subroutine test_sigma_fractions

!> With equal fractions the sigma layers are uniform and the top is at the surface.
subroutine test_sigma_uniform(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(sigma_CS), pointer :: CS => null() ! The sigma coordinate control structure
  real :: zi(6) ! Interface positions [m]

  call init_coord_sigma(CS, 5, [0.2, 0.2, 0.2, 0.2, 0.2])
  call set_sigma_params(CS, min_thickness=1.e-3)
  ! Fractions of 0.2 of 100 m give 20 m layers.
  call build_sigma_column(CS, 100., 100., zi)
  call check_real_array(error, zi, [0., -20., -40., -60., -80., -100.], more="flat surface", thr=1.e-12)
  call end_coord_sigma(CS)
end subroutine test_sigma_uniform

!> Thin layers are inflated to the minimum thickness, working up from the bottom so that the
!! interface above each inflated layer moves and the layers below it are unchanged.
subroutine test_sigma_inflate(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(sigma_CS), pointer :: CS => null() ! The sigma coordinate control structure
  real :: zi(5) ! Interface positions [m]
  integer :: k

  call init_coord_sigma(CS, 4, [0.4, 0.4, 0.1, 0.1])
  call set_sigma_params(CS, min_thickness=15.)
  ! The two 10 m bottom layers are inflated to 15 m, so the 40 m layers above them are not
  ! affected but sit 10 m higher than for a column that conserves the total thickness.
  call build_sigma_column(CS, 100., 100., zi)
  call check_real_array(error, zi, [10., -30., -70., -85., -100.], more="inflated bottom layers", thr=1.e-12)
  do k = 1, 4
    call check(error, (zi(k) - zi(k+1)) >= 15. - 1.e-12, .true., more="layer at least min_thickness")
  enddo
  call end_coord_sigma(CS)
end subroutine test_sigma_inflate

!> Check that the rho control structure can be initialized and deallocated.
subroutine test_rho_lifecycle(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(rho_CS), pointer :: CS => null() ! The rho coordinate control structure
  type(interp_CS_type) :: interp_CS ! Interpolation controls

  call set_interp_scheme(interp_CS, "PLM")
  call init_coord_rho(CS, 3, 0., [1020., 1025., 1030., 1035.], interp_CS)
  call check(error, associated(CS), .true., more="associated after init")
  call set_rho_params(CS, min_thickness=0.1, integrate_downward_for_e=.true., ref_pressure=0.)
  call end_coord_rho(CS)
  call check(error, associated(CS), .false., more="associated after end")
end subroutine test_rho_lifecycle

!> Set up a linear equation of state and a source column of four 10 m layers whose density increases
!! linearly with depth.
!!
!! The equation of state is rho = 1000 - 0.2*T, with T = 20 - 0.1*z' where z' is the depth below the
!! surface, so the density is 996 + 0.02*z' at layer centers.  The top of the column has density 996.0
!! and the bottom 996.8.
subroutine linear_column(EOS, interp_CS, T, S)
  type(EOS_type),       intent(out) :: EOS       !< Linear equation of state
  type(interp_CS_type), intent(out) :: interp_CS !< Interpolation controls
  real,                 intent(out) :: T(4)      !< Temperature [degC]
  real,                 intent(out) :: S(4)      !< Salinity [ppt]
  integer :: k

  call EOS_manual_init(EOS, form_of_EOS=EOS_LINEAR, Rho_T0_S0=1000., dRho_dT=-0.2, dRho_dS=0.8)
  ! PLM with boundary extrapolation reproduces a linear profile exactly.
  call set_interp_scheme(interp_CS, "PLM")
  call set_interp_extrap(interp_CS, .true.)
  call set_interp_answer_date(interp_CS, 99991231)
  do k = 1, 4 ; T(k) = 20. - 0.1*(10.*(real(k) - 0.5)) ; enddo
  S(:) = 0.
end subroutine linear_column

!> In a linearly stratified column the interfaces are found at the heights of the target densities.
subroutine test_rho_linear(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(rho_CS), pointer :: CS => null() ! The rho coordinate control structure
  type(EOS_type) :: EOS ! Linear equation of state
  type(interp_CS_type) :: interp_CS ! Interpolation controls
  real :: T(4), S(4) ! The source column properties [degC], [ppt]
  real :: h(4) ! Source layer thicknesses [m]
  real :: zi(5) ! Interface positions [m]
  real :: tol   ! The tolerance for interface positions [m]

  call linear_column(EOS, interp_CS, T, S)
  h(:) = 10.
  ! The first and last targets are not used.  The others are the densities at depths of 5, 20 and 35 m,
  ! so the new layers are 5, 15, 15 and 5 m thick.
  call init_coord_rho(CS, 4, 0., [995., 996.1, 996.4, 996.7, 997.], interp_CS)
  call set_rho_params(CS, min_thickness=1.e-3)
  call build_rho_column(CS, 4, 40., h, T, S, EOS, zi, h_neglect=1.e-30)
  ! The interface heights are linear in density, so they are found to roughly the Newton-Raphson
  ! tolerance of 1e-12 of a layer thickness, with some roundoff on the densities near 1000.
  tol = 1.e-8
  call check_real_array(error, zi, [0., -5., -20., -35., -40.], more="interfaces at target densities", thr=tol)
  call check_real(error, zi(5), -40., more="bottom is at -depth", thr=0.)
  call end_coord_rho(CS)

  ! Targets that reproduce the source layers give back the source grid.
  call init_coord_rho(CS, 4, 0., [995., 996.2, 996.4, 996.6, 997.], interp_CS)
  call set_rho_params(CS, min_thickness=1.e-3)
  call build_rho_column(CS, 4, 40., h, T, S, EOS, zi, h_neglect=1.e-30)
  call check_real_array(error, zi, [0., -10., -20., -30., -40.], more="targets at source interfaces", thr=tol)
  call end_coord_rho(CS)
end subroutine test_rho_linear

!> The iterative builder of the rho grid, which production code does not call, finds the same grid as the
!! direct builder for a linear stratification (the interfaces at the target densities), measures the heights
!! upward from the bottom or downward from the surface, copies a column with one massive layer, and, for a column
!! with a tolerance on the deviation that is large enough to stop at once.
subroutine test_rho_iterative(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(rho_CS), pointer :: CS => null() ! The rho coordinate control structure
  type(EOS_type) :: EOS ! Linear equation of state
  type(interp_CS_type) :: interp_CS ! Interpolation controls
  type(remapping_CS) :: remapCS ! The remapping control structure
  real :: T(4), S(4) ! The source column properties [degC], [ppt]
  real :: h(4) ! Source layer thicknesses [m]
  real :: zi(5), zd(5) ! Interface positions of the iterative and direct builders [m]
  integer :: icase

  call linear_column(EOS, interp_CS, T, S)
  call initialize_remapping(remapCS, "PLM", answer_date=99991231)
  h(:) = 10.
  do icase = 1, 2
    call init_coord_rho(CS, 4, 0., [995., 996.1, 996.4, 996.7, 997.], interp_CS)
    call set_rho_params(CS, min_thickness=1.e-3, integrate_downward_for_e=(icase == 2))
    zi(:) = 0.0
    call build_rho_column_iteratively(CS, remapCS, 4, 40., h, T, S, EOS, zi, h_neglect=1.e-30)
    call build_rho_column(CS, 4, 40., h, T, S, EOS, zd, h_neglect=1.e-30)
    call check_real_array(error, zi, [0., -5., -20., -35., -40.], more="iterative interfaces at target densities", &
                          thr=1.e-8)
    call check_real_array(error, zi, zd, more="iterative and direct builders agree", thr=1.e-8)
    call end_coord_rho(CS)
  enddo

  ! A column with one massive layer is copied.
  h(:) = [40., 0., 0., 0.]
  call init_coord_rho(CS, 4, 0., [995., 996.1, 996.4, 996.7, 997.], interp_CS)
  call set_rho_params(CS, min_thickness=1.e-3)
  call build_rho_column_iteratively(CS, remapCS, 4, 40., h, T, S, EOS, zi, h_neglect=1.e-30)
  call check_real_array(error, zi, [0., -40., -40., -40., -40.], more="iterative builder, one massive layer", thr=0.)
  call end_coord_rho(CS)

  ! With a tolerance on the deviation, a grid that is already at the target is the same after the iteration.
  h(:) = 10.
  call init_coord_rho(CS, 4, 0., [995., 996.2, 996.4, 996.6, 997.], interp_CS)
  call set_rho_params(CS, min_thickness=1.e-3)
  call build_rho_column_iteratively(CS, remapCS, 4, 40., h, T, S, EOS, zi, h_neglect=1.e-30, dev_tol=1.0)
  call check_real_array(error, zi, [0., -10., -20., -30., -40.], more="iterative builder, targets at the source", &
                        thr=1.e-8)
  call end_coord_rho(CS)
  call end_remapping(remapCS)

  ! If the column has fewer layers than the target grid and only one is massive, the other layers are empty.
  call init_coord_rho(CS, 4, 0., [995., 996.1, 996.4, 996.7, 997.], interp_CS)
  call set_rho_params(CS, min_thickness=1.e-3)
  call build_rho_column(CS, 3, 30., [30., 0., 0.], T(1:3), S(1:3), EOS, zi(1:4), h_neglect=1.e-30)
  call check_real_array(error, zi(1:4), [0., -30., -30., -30.], more="one massive layer of a shorter column", thr=0.)
  call end_coord_rho(CS)
end subroutine test_rho_iterative

!> When integrating downward the interface positions start from zero at the top.
subroutine test_rho_downward(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(rho_CS), pointer :: CS => null() ! The rho coordinate control structure
  type(EOS_type) :: EOS ! Linear equation of state
  type(interp_CS_type) :: interp_CS ! Interpolation controls
  real :: T(4), S(4) ! The source column properties [degC], [ppt]
  real :: h(4) ! Source layer thicknesses [m]
  real :: zi(5) ! Interface positions [m]

  call linear_column(EOS, interp_CS, T, S)
  h(:) = 10.
  call init_coord_rho(CS, 4, 0., [995., 996.1, 996.4, 996.7, 997.], interp_CS)
  call set_rho_params(CS, min_thickness=1.e-3, integrate_downward_for_e=.true.)
  ! The depth is not used in this case, so the bottom is at -(sum of the layer thicknesses), not at -depth.
  call build_rho_column(CS, 4, 1000., h, T, S, EOS, zi, h_neglect=1.e-30)
  call check_real_array(error, zi, [0., -5., -20., -35., -40.], more="downward integration", thr=1.e-8)
  call end_coord_rho(CS)
end subroutine test_rho_downward

!> If targets are lighter than anything in the column, the top layers vanish and are then inflated to
!! the minimum thickness, taking the volume from the thickest layer.
subroutine test_rho_out_of_range(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(rho_CS), pointer :: CS => null() ! The rho coordinate control structure
  type(EOS_type) :: EOS ! Linear equation of state
  type(interp_CS_type) :: interp_CS ! Interpolation controls
  real :: T(4), S(4) ! The source column properties [degC], [ppt]
  real :: h(4) ! Source layer thicknesses [m]
  real :: zi(5) ! Interface positions [m]

  call linear_column(EOS, interp_CS, T, S)
  h(:) = 10.
  call init_coord_rho(CS, 4, 0., [990., 990., 990., 996.4, 997.], interp_CS)
  call set_rho_params(CS, min_thickness=1.)
  call build_rho_column(CS, 4, 40., h, T, S, EOS, zi, h_neglect=1.e-30)
  ! The interfaces for the two lightest targets are at the top, giving layers of 0, 0, 20 and 20 m.
  ! Inflating the two empty layers to 1 m takes 2 m from layer 3, the first of the thickest layers.
  call check_real_array(error, zi, [0., -1., -2., -20., -40.], more="inflated layers", thr=1.e-8)
  call end_coord_rho(CS)
end subroutine test_rho_out_of_range

!> If only one layer of the source column is massive, the layer thicknesses are copied.
subroutine test_rho_single_layer(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(rho_CS), pointer :: CS => null() ! The rho coordinate control structure
  type(EOS_type) :: EOS ! Linear equation of state
  type(interp_CS_type) :: interp_CS ! Interpolation controls
  real :: T(4), S(4) ! The source column properties [degC], [ppt]
  real :: h(4) ! Source layer thicknesses [m]
  real :: zi(5) ! Interface positions [m]

  call linear_column(EOS, interp_CS, T, S)
  h(:) = [40., 0., 0., 0.]
  call init_coord_rho(CS, 4, 0., [995., 996.1, 996.4, 996.7, 997.], interp_CS)
  call set_rho_params(CS, min_thickness=1.e-3)
  call build_rho_column(CS, 4, 40., h, T, S, EOS, zi, h_neglect=1.e-30)
  call check_real_array(error, zi, [0., -40., -40., -40., -40.], more="one massive layer", thr=0.)
  call end_coord_rho(CS)
end subroutine test_rho_single_layer

!> Vanished layers are removed from a column and their thickness is added to the thickest layer.
subroutine test_copy_finite_thicknesses(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: h_out(6)  ! The thicknesses of the non-vanished layers [m]
  integer :: mapping(6) ! The source index of each output layer
  integer :: nout   ! The number of non-vanished layers

  ! Layers 2, 4 and 5 are at or below the threshold of 1 m.  Their 0.5+1.0+0.25 m are added to layer 3.
  call copy_finite_thicknesses(6, [5., 0.5, 8., 1., 0.25, 2.], 1., nout, h_out, mapping)
  call check(error, nout, 3, more="number of massive layers")
  call check_real_array(error, h_out, [5., 8. + 1.75, 2., 0., 0., 0.], more="output thicknesses", thr=0.)
  call check(error, mapping(1), 1, more="mapping of output layer 1")
  call check(error, mapping(2), 3, more="mapping of output layer 2")
  call check(error, mapping(3), 6, more="mapping of output layer 3")

  ! With no vanished layers the column is returned unchanged.
  call copy_finite_thicknesses(3, [2., 3., 4.], 1., nout, h_out(1:3), mapping(1:3))
  call check(error, nout, 3, more="no vanished layers")
  call check_real_array(error, h_out(1:3), [2., 3., 4.], more="unchanged thicknesses", thr=0.)
end subroutine test_copy_finite_thicknesses

!> Vanished layers are inflated to the minimum thickness, with the volume taken from the thickest layer.
subroutine test_old_inflate_layers(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: h(4) ! Layer thicknesses [m]

  ! All layers are thicker than the minimum, so nothing changes.
  h = [2., 3., 4., 5.]
  call old_inflate_layers_1d(1., 4, h)
  call check_real_array(error, h, [2., 3., 4., 5.], more="no thin layers", thr=0.)

  ! All layers are empty, so they all become the minimum thickness.
  h = 0.
  call old_inflate_layers_1d(0.5, 4, h)
  call check_real_array(error, h, [0.5, 0.5, 0.5, 0.5], more="all empty", thr=0.)

  ! Layers 1 and 3 are inflated by 1 and 0.5 m, which are removed from layer 4, the thickest.
  h = [0., 3., 0.5, 5.]
  call old_inflate_layers_1d(1., 4, h)
  call check_real_array(error, h, [1., 3., 1., 5. - 1.5], more="thin layers inflated", thr=0.)
  call check_real(error, sum(h), 8.5, more="total thickness conserved", thr=0.)
end subroutine test_old_inflate_layers

!> Check the names, units and state dependence of the coordinate modes: each mode name (in upper or lower case, and
!! with the legacy name of z*) gives its enumerated value, the units are those of a density for the density
!! coordinates, meters for the height-like coordinates and nondimensional for sigma, and only the z* and sigma
!! coordinates are independent of the state.
subroutine test_regrid_consts(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  integer, parameter :: modes(9) = [ REGRIDDING_LAYER, REGRIDDING_ZSTAR, REGRIDDING_RHO, REGRIDDING_SIGMA, &
      REGRIDDING_HYCOM1, REGRIDDING_SIGMA_SHELF_ZSTAR, REGRIDDING_ADAPTIVE, REGRIDDING_HYBGEN, &
      REGRIDDING_ARBITRARY ] ! The modes that are checked [nondim]
  character(len=18), parameter :: names(9) = [ character(len=18) :: "LAYER", "ZSTAR", "RHO", "SIGMA", "HYCOM1", &
      "SIGMA_SHELF_ZSTAR", "ADAPTIVE", "HYBGEN", "ARB" ] ! The names of the modes
  character(len=16), parameter :: units(8) = [ character(len=16) :: "kg m^-3", "m", "kg m^-3", "Non-dimensional", &
      "m", "m", "m", "m" ] ! The units of the modes other than the arbitrary one
  logical, parameter :: dep(8) = [ .true., .false., .true., .false., .true., .false., .true., .true. ]
                                      ! True for modes that depend on the state
  integer :: n

  call check(error, coordinateMode("z*") == REGRIDDING_ZSTAR, .true., more="legacy name of z*")
  do n=1,9
    call check(error, coordinateMode(trim(names(n))) == modes(n), .true., more="mode of "//trim(names(n)))
    call check(error, coordinateMode(lowercase_name(names(n))) == modes(n), .true., &
               more="mode of the lower case "//trim(names(n)))
  enddo
  do n=1,8
    call check(error, trim(coordinateUnits(modes(n))) == trim(units(n)), .true., &
               more="units of "//trim(names(n))//" by number")
    call check(error, trim(coordinateUnits(trim(names(n)))) == trim(units(n)), .true., &
               more="units of "//trim(names(n))//" by name")
    call check(error, state_dependent(modes(n)), dep(n), more="state dependence of "//trim(names(n))//" by number")
    call check(error, state_dependent(trim(names(n))), dep(n), more="state dependence of "//trim(names(n))//" by name")
  enddo

contains

  !> Return a copy of a name in lower case
  function lowercase_name(str) result(low)
    character(len=*), intent(in) :: str !< The name
    character(len=len(str)) :: low !< The name in lower case
    integer :: i

    low = str
    do i=1,len(str)
      if ((str(i:i) >= "A") .and. (str(i:i) <= "Z")) low(i:i) = achar(iachar(str(i:i)) + 32)
    enddo
  end function lowercase_name
end subroutine test_regrid_consts

end module MOM_ALE_coord_tests
