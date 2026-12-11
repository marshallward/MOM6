! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the column builder of the adaptive vertical coordinate.
!!
!! All unit-conversion factors are set to 1, so internal units are numerically MKS.  The interface
!! positions used by the adaptive coordinate are depths, positive downward, with the surface at 0.
!!
!! The tests use a 3x3 block of columns whose central column (2,2) is the one that is rebuilt, with
!! its four neighbors providing the horizontal density curvature.  The equation of state is linear
!! with drho/dT = -0.2 kg m-3 degC-1 and drho/dS = 0.8 kg m-3 ppt-1, so the curvature of density
!! across the neighbors is known exactly.  With the diffusive smoothing of the grid switched off
!! (adaptTimeRatio = 0) the new interface position is
!!   zNext = zInt + 0.5 * adaptAlpha * sign(min(|del2sigma|, 0.5 * h_up), del2sigma)
!! where del2sigma is the sum over the neighbors of the density difference at the interface, and
!! h_up is the thickness of the layer into which the interface is moving.  With a uniform diffusivity
!! k in the grid smoothing, the new interior interface positions z satisfy
!!   (1 + 2 k) z(K) - k z(K-1) - k z(K+1) = z_displaced(K)
!! with the surface and bottom held fixed.
module MOM_coord_adapt_tests

use coord_adapt, only : adapt_CS, init_coord_adapt, set_adapt_params, build_adapt_column, end_coord_adapt
use MOM_EOS, only : EOS_type, EOS_manual_init, EOS_LINEAR
use MOM_unit_scaling, only : unit_scale_type, unit_no_scaling_init
use MOM_variables, only : ocean_grid_type, thermo_var_ptrs
use MOM_verticalGrid, only : verticalGrid_type
use testdrive, only : check, error_type, new_unittest, unittest_type
use MOM_testdrive_utils, only : check_real, check_real_array, collect_error
use, intrinsic :: ieee_arithmetic, only : ieee_is_finite

implicit none ; private

public :: collect_tests

real, parameter :: dRho_dT = -0.2 !< Derivative of density with temperature in the test EOS [kg m-3 degC-1]
real, parameter :: dRho_dS = 0.8 !< Derivative of density with salinity in the test EOS [kg m-3 ppt-1]
real, parameter :: tol = 1.0e-12 !< Tolerance for results that are exact up to a few roundings of values
                                 !! of order 100 [m], i.e. a few times 1e-16 relative, with some margin

!> All of the structures needed to rebuild the central column of a 3x3 block of columns
type :: fixture
  type(ocean_grid_type) :: G !< The grid, with only the fields used by the adaptive coordinate set
  type(verticalGrid_type) :: GV !< The vertical grid
  type(unit_scale_type), pointer :: US => null() !< Unit scaling, with all factors 1
  type(thermo_var_ptrs) :: tv !< The thermodynamic variables
  type(EOS_type), pointer :: EOS => null() !< The linear equation of state
  real, allocatable :: zInt(:,:,:) !< Interface depths [m]
  real, allocatable :: tInt(:,:,:) !< Interface temperatures [degC]
  real, allocatable :: sInt(:,:,:) !< Interface salinities [ppt]
  real, allocatable :: h(:,:,:) !< Layer thicknesses [m]
  real, allocatable :: depth(:,:) !< Bathymetric depth [m]
  integer :: nz !< Number of layers
end type fixture

contains

!> Collect the adaptive coordinate tests.
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("init sets documented defaults", test_init_defaults), &
    new_unittest("set_adapt_params changes only the given parameters", test_set_params), &
    new_unittest("uniform isolated column is unchanged", test_uniform_unchanged), &
    new_unittest("no optimisation and no smoothing is the identity", test_identity), &
    new_unittest("smoothing of 2 layer column matches hand solution", test_smoothing_nz2), &
    new_unittest("smoothing of 3 layer column matches hand solution", test_smoothing_nz3), &
    new_unittest("very strong smoothing gives uniform spacing", test_strong_smoothing), &
    new_unittest("zoom coefficient gives depth dependent smoothing", test_zoom_coeff), &
    new_unittest("lighter than neighbors pushes interface deeper", test_curvature_deeper), &
    new_unittest("denser than neighbors pushes interface shallower", test_curvature_shallower), &
    new_unittest("salinity anomalies contribute with drho/dS", test_curvature_salinity), &
    new_unittest("interface displacement scales with adaptAlpha", test_alpha_scaling), &
    new_unittest("interface displacement is limited by upwind thickness", test_nyquist_limit), &
    new_unittest("curvature sums over the four neighbors", test_four_neighbors), &
    new_unittest("masked neighbors are ignored", test_masked_neighbors), &
    new_unittest("adaptDoMin keeps interfaces below nominal depths", test_domin), &
    new_unittest("adaptDoMin scales with the column stretching", test_domin_stretch), &
    new_unittest("ends fixed, ordered and finite for varied settings", test_ends_and_order), &
    new_unittest("vanished layers do not give NaNs", test_vanished_layers) ]
end subroutine collect_tests

!> Set up a fixture with identical columns with the given layer thicknesses, temperatures and salinities.
subroutine setup(fx, h, T, S)
  type(fixture), intent(inout) :: fx !< The fixture being set up
  real, intent(in) :: h(:) !< Layer thicknesses [m]
  real, intent(in) :: T(:) !< Layer temperatures [degC]
  real, intent(in) :: S(:) !< Layer salinities [ppt]
  ! Local variables
  integer :: nz, K, i, j

  nz = size(h)
  fx%nz = nz
  fx%G%isd = 1 ; fx%G%ied = 3 ; fx%G%jsd = 1 ; fx%G%jed = 3
  fx%G%isc = 2 ; fx%G%iec = 2 ; fx%G%jsc = 2 ; fx%G%jec = 2
  allocate(fx%G%mask2dT(3,3), source=1.0)
  fx%GV%ke = nz
  fx%GV%g_Earth = 9.8
  fx%GV%H_to_RZ = 1.0
  fx%GV%H_subroundoff = 1.0e-20
  nullify(fx%US) ; call unit_no_scaling_init(fx%US)
  allocate(fx%EOS)
  call EOS_manual_init(fx%EOS, form_of_EOS=EOS_LINEAR, Rho_T0_S0=1000.0, drho_dT=dRho_dT, dRho_dS=dRho_dS)

  allocate(fx%zInt(3,3,nz+1), fx%tInt(3,3,nz+1), fx%sInt(3,3,nz+1), fx%h(3,3,nz), fx%depth(3,3))
  allocate(fx%tv%T(3,3,nz), fx%tv%S(3,3,nz))
  do j=1,3 ; do i=1,3
    fx%h(i,j,:) = h(:) ; fx%tv%T(i,j,:) = T(:) ; fx%tv%S(i,j,:) = S(:)
    fx%zInt(i,j,1) = 0.0
    do K=2,nz+1 ; fx%zInt(i,j,K) = fx%zInt(i,j,K-1) + h(K-1) ; enddo
    fx%tInt(i,j,1) = T(1) ; fx%tInt(i,j,nz+1) = T(nz)
    fx%sInt(i,j,1) = S(1) ; fx%sInt(i,j,nz+1) = S(nz)
    do K=2,nz
      fx%tInt(i,j,K) = 0.5 * (T(K-1) + T(K)) ; fx%sInt(i,j,K) = 0.5 * (S(K-1) + S(K))
    enddo
    fx%depth(i,j) = fx%zInt(i,j,nz+1)
  enddo ; enddo
  fx%tv%eqn_of_state => fx%EOS
end subroutine setup

!> Release the memory in a fixture.
subroutine teardown(fx)
  type(fixture), intent(inout) :: fx !< The fixture being cleaned up

  deallocate(fx%G%mask2dT, fx%zInt, fx%tInt, fx%sInt, fx%h, fx%depth, fx%tv%T, fx%tv%S, fx%EOS, fx%US)
end subroutine teardown

!> Rebuild the central column of a fixture.
subroutine rebuild(fx, CS, zNext)
  type(fixture), intent(in) :: fx !< The fixture being used
  type(adapt_CS), pointer :: CS !< The adaptive coordinate control structure
  real, intent(out) :: zNext(:) !< The new interface depths [m]

  call build_adapt_column(CS, fx%G, fx%GV, fx%US, fx%tv, 2, 2, fx%zInt, fx%tInt, fx%sInt, fx%h, fx%depth, zNext)
end subroutine rebuild

!> A control structure for nz layers, with the given smoothing ratio and optimisation coefficient and
!! no zooming or buoyancy dependence.
function make_CS(nz, time_ratio, alpha) result(CS)
  integer, intent(in) :: nz !< Number of layers
  real, intent(in) :: time_ratio !< The ratio of optimisation and diffusion timescales [nondim]
  real, intent(in) :: alpha !< The optimisation coefficient [nondim]
  type(adapt_CS), pointer :: CS !< The new control structure
  ! Local variables
  real :: res(nz) ! The nominal resolution [m]

  CS => null()
  res(:) = 10.0
  call init_coord_adapt(CS, nz, res, 1.0, 1.0)
  call set_adapt_params(CS, adaptTimeRatio=time_ratio, adaptAlpha=alpha)
end function make_CS

!> Check that a 1-d array is non-decreasing and that every element is finite.
logical function ordered_and_finite(z)
  real, intent(in) :: z(:) !< Interface depths [m]
  integer :: K

  ordered_and_finite = all(ieee_is_finite(z))
  if (ordered_and_finite) then
    do K=1,size(z)-1 ; if (z(K+1) < z(K)) ordered_and_finite = .false. ; enddo
  endif
end function ordered_and_finite

!> Check the defaults set by init_coord_adapt, including rescaling, and its cleanup.
subroutine test_init_defaults(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(adapt_CS), pointer :: CS => null() ! The control structure
  real :: res(3) ! The nominal resolution [m]

  res = (/ 5.0, 10.0, 20.0 /)
  call init_coord_adapt(CS, 3, res, 2.0, 3.0)
  call check(err, associated(CS), more="CS is associated after init") ; call collect_error(error, err)
  call check(err, CS%nk, 3, more="nk") ; call collect_error(error, err)
  call check_real_array(err, CS%coordinateResolution, res, more="coordinateResolution is copied", thr=0.0)
  call collect_error(error, err)
  call check_real(err, CS%adaptTimeRatio, 0.1, more="adaptTimeRatio default", thr=0.0) ; call collect_error(error, err)
  call check_real(err, CS%adaptAlpha, 1.0, more="adaptAlpha default", thr=0.0) ; call collect_error(error, err)
  call check_real(err, CS%adaptZoom, 400.0, more="adaptZoom default is 200 m times m_to_H", thr=0.0)
  call collect_error(error, err)
  call check_real(err, CS%adaptZoomCoeff, 0.0, more="adaptZoomCoeff default", thr=0.0) ; call collect_error(error, err)
  call check_real(err, CS%adaptBuoyCoeff, 0.0, more="adaptBuoyCoeff default", thr=0.0) ; call collect_error(error, err)
  call check_real(err, CS%adaptDrho0, 1.5, more="adaptDrho0 default is 0.5 kg m-3 times kg_m3_to_R", thr=0.0)
  call collect_error(error, err)
  call check(err, CS%adaptDoMin, .false., more="adaptDoMin default") ; call collect_error(error, err)
  call end_coord_adapt(CS)
  call check(err, associated(CS), .false., more="CS is not associated after end_coord_adapt")
  call collect_error(error, err)
end subroutine test_init_defaults

!> Check that set_adapt_params changes only the parameters that are present.
subroutine test_set_params(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(adapt_CS), pointer :: CS => null() ! The control structure

  call init_coord_adapt(CS, 2, (/ 1.0, 1.0 /), 1.0, 1.0)
  call set_adapt_params(CS, adaptTimeRatio=0.7, adaptZoomCoeff=0.3, adaptDoMin=.true.)
  call check_real(err, CS%adaptTimeRatio, 0.7, more="adaptTimeRatio set", thr=0.0) ; call collect_error(error, err)
  call check_real(err, CS%adaptZoomCoeff, 0.3, more="adaptZoomCoeff set", thr=0.0) ; call collect_error(error, err)
  call check(err, CS%adaptDoMin, .true., more="adaptDoMin set") ; call collect_error(error, err)
  call check_real(err, CS%adaptAlpha, 1.0, more="adaptAlpha unchanged", thr=0.0) ; call collect_error(error, err)
  call check_real(err, CS%adaptZoom, 200.0, more="adaptZoom unchanged", thr=0.0) ; call collect_error(error, err)
  call check_real(err, CS%adaptBuoyCoeff, 0.0, more="adaptBuoyCoeff unchanged", thr=0.0)
  call collect_error(error, err)
  call check_real(err, CS%adaptDrho0, 0.5, more="adaptDrho0 unchanged", thr=0.0) ; call collect_error(error, err)
  call set_adapt_params(CS, adaptAlpha=2.0, adaptZoom=50.0, adaptBuoyCoeff=0.25, adaptDrho0=3.0)
  call check_real(err, CS%adaptAlpha, 2.0, more="adaptAlpha set", thr=0.0) ; call collect_error(error, err)
  call check_real(err, CS%adaptZoom, 50.0, more="adaptZoom set", thr=0.0) ; call collect_error(error, err)
  call check_real(err, CS%adaptBuoyCoeff, 0.25, more="adaptBuoyCoeff set", thr=0.0) ; call collect_error(error, err)
  call check_real(err, CS%adaptDrho0, 3.0, more="adaptDrho0 set", thr=0.0) ; call collect_error(error, err)
  call check_real(err, CS%adaptTimeRatio, 0.7, more="adaptTimeRatio still set", thr=0.0)
  call collect_error(error, err)
  call end_coord_adapt(CS)
end subroutine test_set_params

!> A uniform grid in a uniform column is the exact solution of the smoothing problem, so it must
!! be unchanged, whatever the smoothing strength.
subroutine test_uniform_unchanged(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(fixture) :: fx ! The test columns
  type(adapt_CS), pointer :: CS => null() ! The control structure
  real :: zNext(5) ! The new interface depths [m]

  call setup(fx, (/ 25.0, 25.0, 25.0, 25.0 /), (/ 10.0, 10.0, 10.0, 10.0 /), (/ 35.0, 35.0, 35.0, 35.0 /))
  CS => make_CS(4, 0.1, 1.0)
  call rebuild(fx, CS, zNext)
  call check_real_array(err, zNext, (/ 0.0, 25.0, 50.0, 75.0, 100.0 /), more="default smoothing", thr=tol)
  call collect_error(error, err)
  call set_adapt_params(CS, adaptTimeRatio=50.0)
  call rebuild(fx, CS, zNext)
  call check_real_array(err, zNext, (/ 0.0, 25.0, 50.0, 75.0, 100.0 /), more="strong smoothing", thr=tol)
  call collect_error(error, err)
  call end_coord_adapt(CS) ; call teardown(fx)
end subroutine test_uniform_unchanged

!> With no smoothing and no optimisation the grid must be returned unchanged, even for a
!! non-uniform grid and with horizontal density variations.
subroutine test_identity(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(fixture) :: fx ! The test columns
  type(adapt_CS), pointer :: CS => null() ! The control structure
  real :: zNext(4) ! The new interface depths [m]

  call setup(fx, (/ 10.0, 50.0, 40.0 /), (/ 20.0, 15.0, 10.0 /), (/ 35.0, 35.0, 35.0 /))
  fx%tInt(1,2,2:3) = fx%tInt(1,2,2:3) - 2.0 ; fx%tInt(2,3,2:3) = fx%tInt(2,3,2:3) + 3.0
  CS => make_CS(3, 0.0, 0.0)
  call rebuild(fx, CS, zNext)
  call check_real_array(err, zNext, (/ 0.0, 10.0, 60.0, 100.0 /), more="alpha=0 and ratio=0", thr=0.0)
  call collect_error(error, err)
  call end_coord_adapt(CS) ; call teardown(fx)
end subroutine test_identity

!> For two layers there is one interior interface, z, and with uniform diffusivity k = ratio * nz**2
!! the smoothing gives z = (z0 + k D) / (1 + 2 k) for a column of depth D.
subroutine test_smoothing_nz2(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(fixture) :: fx ! The test columns
  type(adapt_CS), pointer :: CS => null() ! The control structure
  real :: zNext(3) ! The new interface depths [m]
  real :: k ! The grid diffusivity [nondim]

  call setup(fx, (/ 30.0, 70.0 /), (/ 20.0, 10.0 /), (/ 35.0, 35.0 /))
  CS => make_CS(2, 0.1, 1.0)
  k = 0.1 * 2.0**2
  call rebuild(fx, CS, zNext)
  call check_real(err, zNext(2), (30.0 + k * 100.0) / (1.0 + 2.0 * k), more="interior interface", thr=tol)
  call collect_error(error, err)
  call check_real(err, zNext(1), 0.0, more="surface", thr=0.0) ; call collect_error(error, err)
  call check_real(err, zNext(3), 100.0, more="bottom", thr=0.0) ; call collect_error(error, err)
  call end_coord_adapt(CS) ; call teardown(fx)
end subroutine test_smoothing_nz2

!> For three layers the two interior interfaces solve a 2x2 system, which is inverted here by
!! Cramer's rule.
subroutine test_smoothing_nz3(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(fixture) :: fx ! The test columns
  type(adapt_CS), pointer :: CS => null() ! The control structure
  real :: zNext(4) ! The new interface depths [m]
  real :: k, det, r2, r3 ! The grid diffusivity [nondim], the determinant [nondim] and the right hand sides [m]

  call setup(fx, (/ 10.0, 50.0, 40.0 /), (/ 20.0, 15.0, 10.0 /), (/ 35.0, 35.0, 35.0 /))
  CS => make_CS(3, 0.1, 1.0)
  k = 0.1 * 3.0**2
  det = (1.0 + 2.0 * k)**2 - k**2
  r2 = 10.0 ; r3 = 60.0 + k * 100.0
  call rebuild(fx, CS, zNext)
  call check_real(err, zNext(2), (((1.0 + 2.0*k) * r2) + (k * r3)) / det, more="interface 2", thr=tol)
  call collect_error(error, err)
  call check_real(err, zNext(3), (((1.0 + 2.0*k) * r3) + (k * r2)) / det, more="interface 3", thr=tol)
  call collect_error(error, err)
  call check(err, ordered_and_finite(zNext), .true., more="ordered") ; call collect_error(error, err)
  call end_coord_adapt(CS) ; call teardown(fx)
end subroutine test_smoothing_nz3

!> With a very large smoothing the interfaces approach a uniform grid, with a deviation of order
!! 1/k.
subroutine test_strong_smoothing(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(fixture) :: fx ! The test columns
  type(adapt_CS), pointer :: CS => null() ! The control structure
  real :: zNext(5) ! The new interface depths [m]

  call setup(fx, (/ 5.0, 15.0, 30.0, 50.0 /), (/ 20.0, 15.0, 10.0, 5.0 /), (/ 35.0, 35.0, 35.0, 35.0 /))
  CS => make_CS(4, 1.0e8, 1.0)
  call rebuild(fx, CS, zNext)
  ! The deviation from uniform spacing is of order z0 / k = 100 / 1.6e9, so 1e-6 is a generous bound.
  call check_real_array(err, zNext, (/ 0.0, 25.0, 50.0, 75.0, 100.0 /), more="strongly smoothed", thr=1.0e-6)
  call collect_error(error, err)
  call end_coord_adapt(CS) ; call teardown(fx)
end subroutine test_strong_smoothing

!> With adaptZoomCoeff = 1 the diffusivity of layer k is ratio * nz**2 * depth / (zoom + zmid), where
!! zmid is the layer's mid-depth before smoothing, so it is larger near the surface.
subroutine test_zoom_coeff(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(fixture) :: fx ! The test columns
  type(adapt_CS), pointer :: CS => null() ! The control structure
  real :: zNext(3) ! The new interface depths [m]
  real :: k1, k2 ! The grid diffusivities of the two layers [nondim]
  real :: z0 ! The initial interior interface depth [m]

  z0 = 30.0
  call setup(fx, (/ z0, 70.0 /), (/ 20.0, 10.0 /), (/ 35.0, 35.0 /))
  CS => make_CS(2, 0.1, 1.0)
  call set_adapt_params(CS, adaptZoom=20.0, adaptZoomCoeff=1.0)
  k1 = (0.1 * 4.0 * 100.0) / (20.0 + 0.5 * (0.0 + z0))
  k2 = (0.1 * 4.0 * 100.0) / (20.0 + 0.5 * (z0 + 100.0))
  call rebuild(fx, CS, zNext)
  call check(err, k1 > k2, .true., more="the surface layer is smoothed more strongly") ; call collect_error(error, err)
  call check_real(err, zNext(2), (z0 + k2 * 100.0) / (1.0 + k1 + k2), more="interior interface", thr=tol)
  call collect_error(error, err)
  call end_coord_adapt(CS) ; call teardown(fx)
end subroutine test_zoom_coeff

!> If the density at an interface is lighter than at its neighbors the curvature is positive and the
!! interface is pushed deeper by 0.5 * alpha * del2sigma, here 0.5 * 0.2 = 0.1 m.
subroutine test_curvature_deeper(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(fixture) :: fx ! The test columns
  type(adapt_CS), pointer :: CS => null() ! The control structure
  real :: zNext(4) ! The new interface depths [m]

  call setup(fx, (/ 60.0, 100.0, 140.0 /), (/ 20.0, 15.0, 10.0 /), (/ 35.0, 35.0, 35.0 /))
  fx%tInt(1,2,2) = fx%tInt(2,2,2) - 1.0 ! The neighbor is colder, so denser, by 0.2 kg m-3
  CS => make_CS(3, 0.0, 1.0)
  call rebuild(fx, CS, zNext)
  call check_real_array(err, zNext, (/ 0.0, 60.1, 160.0, 300.0 /), more="deeper by 0.1 m", thr=tol)
  call collect_error(error, err)
  call end_coord_adapt(CS) ; call teardown(fx)
end subroutine test_curvature_deeper

!> If the density at an interface is denser than at its neighbors the interface moves up.
subroutine test_curvature_shallower(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(fixture) :: fx ! The test columns
  type(adapt_CS), pointer :: CS => null() ! The control structure
  real :: zNext(4) ! The new interface depths [m]

  call setup(fx, (/ 60.0, 100.0, 140.0 /), (/ 20.0, 15.0, 10.0 /), (/ 35.0, 35.0, 35.0 /))
  fx%tInt(1,2,3) = fx%tInt(2,2,3) + 1.0 ! The neighbor is warmer, so lighter, by 0.2 kg m-3
  CS => make_CS(3, 0.0, 1.0)
  call rebuild(fx, CS, zNext)
  call check_real_array(err, zNext, (/ 0.0, 60.0, 159.9, 300.0 /), more="shallower by 0.1 m", thr=tol)
  call collect_error(error, err)
  call end_coord_adapt(CS) ; call teardown(fx)
end subroutine test_curvature_shallower

!> A salinity anomaly of -0.5 ppt in a neighbor gives a density anomaly of -0.4 kg m-3 relative to
!! the central column, so a displacement of -0.2 m, while combined temperature and salinity
!! anomalies add.
subroutine test_curvature_salinity(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(fixture) :: fx ! The test columns
  type(adapt_CS), pointer :: CS => null() ! The control structure
  real :: zNext(4) ! The new interface depths [m]

  call setup(fx, (/ 60.0, 100.0, 140.0 /), (/ 20.0, 15.0, 10.0 /), (/ 35.0, 35.0, 35.0 /))
  CS => make_CS(3, 0.0, 1.0)
  fx%sInt(1,2,2) = fx%sInt(2,2,2) - 0.5 ! The neighbor is fresher, so lighter, by 0.4 kg m-3
  call rebuild(fx, CS, zNext)
  call check_real(err, zNext(2), 60.0 - 0.2, more="salinity only", thr=tol) ; call collect_error(error, err)
  fx%tInt(1,2,2) = fx%tInt(2,2,2) - 1.0 ! The neighbor is also colder, so denser, by 0.2 kg m-3
  call rebuild(fx, CS, zNext)
  call check_real(err, zNext(2), 60.0 - 0.1, more="salinity and temperature", thr=tol) ; call collect_error(error, err)
  call end_coord_adapt(CS) ; call teardown(fx)
end subroutine test_curvature_salinity

!> The displacement is proportional to adaptAlpha while it is below the limit.
subroutine test_alpha_scaling(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(fixture) :: fx ! The test columns
  type(adapt_CS), pointer :: CS => null() ! The control structure
  real :: zNext(4) ! The new interface depths [m]

  call setup(fx, (/ 60.0, 100.0, 140.0 /), (/ 20.0, 15.0, 10.0 /), (/ 35.0, 35.0, 35.0 /))
  fx%tInt(1,2,2) = fx%tInt(2,2,2) - 1.0
  CS => make_CS(3, 0.0, 0.5)
  call rebuild(fx, CS, zNext)
  call check_real(err, zNext(2), 60.05, more="alpha=0.5", thr=tol) ; call collect_error(error, err)
  call set_adapt_params(CS, adaptAlpha=2.0)
  call rebuild(fx, CS, zNext)
  call check_real(err, zNext(2), 60.2, more="alpha=2", thr=tol) ; call collect_error(error, err)
  call end_coord_adapt(CS) ; call teardown(fx)
end subroutine test_alpha_scaling

!> The displacement is limited to 0.5 * alpha * 0.5 * h_up, where h_up is the thickness of the layer
!! that the interface is moving into.  Moving down at interface 2 this is layer 2 (100 m), giving
!! 25 m, and moving up at interface 3 this is layer 2 again, but moving up at interface 2 it is
!! layer 1 (60 m), giving 15 m.
subroutine test_nyquist_limit(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(fixture) :: fx ! The test columns
  type(adapt_CS), pointer :: CS => null() ! The control structure
  real :: zNext(4) ! The new interface depths [m]

  call setup(fx, (/ 60.0, 100.0, 140.0 /), (/ 20.0, 15.0, 10.0 /), (/ 35.0, 35.0, 35.0 /))
  CS => make_CS(3, 0.0, 1.0)
  fx%tInt(1,2,2) = fx%tInt(2,2,2) - 1000.0 ! del2sigma = +200 kg m-3
  call rebuild(fx, CS, zNext)
  call check_real(err, zNext(2), 60.0 + 25.0, more="moving down is limited by layer 2", thr=tol)
  call collect_error(error, err)
  fx%tInt(1,2,2) = fx%tInt(2,2,2) + 1000.0 ! del2sigma = -200 kg m-3
  call rebuild(fx, CS, zNext)
  call check_real(err, zNext(2), 60.0 - 15.0, more="moving up is limited by layer 1", thr=tol)
  call collect_error(error, err)
  call end_coord_adapt(CS) ; call teardown(fx)
end subroutine test_nyquist_limit

!> Each unmasked neighbor contributes equally, so four identical anomalies give four times the
!! displacement of one, and opposite anomalies in opposite neighbors cancel.
subroutine test_four_neighbors(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(fixture) :: fx ! The test columns
  type(adapt_CS), pointer :: CS => null() ! The control structure
  real :: zNext(4) ! The new interface depths [m]

  call setup(fx, (/ 60.0, 100.0, 140.0 /), (/ 20.0, 15.0, 10.0 /), (/ 35.0, 35.0, 35.0 /))
  CS => make_CS(3, 0.0, 1.0)
  fx%tInt(1,2,2) = fx%tInt(2,2,2) - 1.0 ; fx%tInt(3,2,2) = fx%tInt(2,2,2) - 1.0
  fx%tInt(2,1,2) = fx%tInt(2,2,2) - 1.0 ; fx%tInt(2,3,2) = fx%tInt(2,2,2) - 1.0
  call rebuild(fx, CS, zNext)
  call check_real(err, zNext(2), 60.0 + 0.4, more="four neighbors", thr=tol) ; call collect_error(error, err)
  fx%tInt(3,2,2) = fx%tInt(2,2,2) + 1.0 ; fx%tInt(2,3,2) = fx%tInt(2,2,2) + 1.0
  call rebuild(fx, CS, zNext)
  call check_real(err, zNext(2), 60.0, more="opposite neighbors cancel", thr=tol) ; call collect_error(error, err)
  ! A neighbor at a different position contributes the same, as only the interface values matter.
  fx%tInt(2,1,2) = fx%tInt(2,2,2) ; fx%tInt(2,3,2) = fx%tInt(2,2,2) ; fx%tInt(3,2,2) = fx%tInt(2,2,2)
  call rebuild(fx, CS, zNext)
  call check_real(err, zNext(2), 60.1, more="only the i-1 neighbor differs", thr=tol) ; call collect_error(error, err)
  call end_coord_adapt(CS) ; call teardown(fx)
end subroutine test_four_neighbors

!> A neighbor that is land (mask of zero) must not contribute, even if its values differ.
subroutine test_masked_neighbors(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(fixture) :: fx ! The test columns
  type(adapt_CS), pointer :: CS => null() ! The control structure
  real :: zNext(4) ! The new interface depths [m]

  call setup(fx, (/ 60.0, 100.0, 140.0 /), (/ 20.0, 15.0, 10.0 /), (/ 35.0, 35.0, 35.0 /))
  CS => make_CS(3, 0.0, 1.0)
  fx%tInt(1,2,2) = fx%tInt(2,2,2) - 1.0 ; fx%tInt(3,2,2) = fx%tInt(2,2,2) - 5.0
  fx%tInt(2,1,2) = fx%tInt(2,2,2) - 7.0 ; fx%tInt(2,3,2) = fx%tInt(2,2,2) - 11.0
  fx%G%mask2dT(3,2) = 0.0 ; fx%G%mask2dT(2,1) = 0.0 ; fx%G%mask2dT(2,3) = 0.0
  call rebuild(fx, CS, zNext)
  call check_real(err, zNext(2), 60.1, more="only the i-1 neighbor is ocean", thr=tol) ; call collect_error(error, err)
  fx%G%mask2dT(1,2) = 0.0
  call rebuild(fx, CS, zNext)
  call check_real(err, zNext(2), 60.0, more="all neighbors are land", thr=0.0) ; call collect_error(error, err)
  call end_coord_adapt(CS) ; call teardown(fx)
end subroutine test_masked_neighbors

!> With adaptDoMin, interfaces are not allowed to be shallower than the cumulative nominal
!! resolution, and are not allowed to be below the sea floor.
subroutine test_domin(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(fixture) :: fx ! The test columns
  type(adapt_CS), pointer :: CS => null() ! The control structure
  real :: zNext(4) ! The new interface depths [m]

  call setup(fx, (/ 2.0, 2.0, 26.0 /), (/ 20.0, 15.0, 10.0 /), (/ 35.0, 35.0, 35.0 /))
  CS => null()
  call init_coord_adapt(CS, 3, (/ 10.0, 10.0, 10.0 /), 1.0, 1.0)
  call set_adapt_params(CS, adaptTimeRatio=0.0, adaptAlpha=0.0, adaptDoMin=.true.)
  call rebuild(fx, CS, zNext)
  call check_real_array(err, zNext, (/ 0.0, 10.0, 20.0, 30.0 /), more="pushed down to nominal depths", thr=tol)
  call collect_error(error, err)
  ! Interfaces already deeper than the nominal depths are not moved, and the bottom is not exceeded
  ! when the nominal depths exceed the depth of the column.
  call end_coord_adapt(CS) ; call teardown(fx)
  call setup(fx, (/ 12.0, 12.0, 6.0 /), (/ 20.0, 15.0, 10.0 /), (/ 35.0, 35.0, 35.0 /))
  call init_coord_adapt(CS, 3, (/ 10.0, 10.0, 10.0 /), 1.0, 1.0)
  call set_adapt_params(CS, adaptTimeRatio=0.0, adaptAlpha=0.0, adaptDoMin=.true.)
  call rebuild(fx, CS, zNext)
  call check_real_array(err, zNext, (/ 0.0, 12.0, 24.0, 30.0 /), more="deeper interfaces are kept", thr=tol)
  call collect_error(error, err)
  call end_coord_adapt(CS) ; call teardown(fx)
  call setup(fx, (/ 5.0, 5.0, 5.0 /), (/ 20.0, 15.0, 10.0 /), (/ 35.0, 35.0, 35.0 /))
  call init_coord_adapt(CS, 3, (/ 10.0, 10.0, 10.0 /), 1.0, 1.0)
  call set_adapt_params(CS, adaptTimeRatio=0.0, adaptAlpha=0.0, adaptDoMin=.true.)
  fx%depth(:,:) = 15.0 ! The nominal depth is no greater than the column depth, so no stretching
  call rebuild(fx, CS, zNext)
  call check_real_array(err, zNext, (/ 0.0, 10.0, 15.0, 15.0 /), more="limited by the sea floor", thr=tol)
  call collect_error(error, err)
  call end_coord_adapt(CS) ; call teardown(fx)
end subroutine test_domin

!> The nominal depths are scaled by zInt(nz+1)/depth, the ratio of the column thickness to the
!! nominal bathymetric depth.
subroutine test_domin_stretch(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(fixture) :: fx ! The test columns
  type(adapt_CS), pointer :: CS => null() ! The control structure
  real :: zNext(4) ! The new interface depths [m]

  call setup(fx, (/ 1.0, 1.0, 28.0 /), (/ 20.0, 15.0, 10.0 /), (/ 35.0, 35.0, 35.0 /))
  fx%depth(:,:) = 60.0 ! The column is half of the nominal depth, so the nominal depths are halved
  call init_coord_adapt(CS, 3, (/ 10.0, 10.0, 10.0 /), 1.0, 1.0)
  call set_adapt_params(CS, adaptTimeRatio=0.0, adaptAlpha=0.0, adaptDoMin=.true.)
  call rebuild(fx, CS, zNext)
  call check_real_array(err, zNext, (/ 0.0, 5.0, 10.0, 30.0 /), more="stretching 0.5", thr=tol)
  call collect_error(error, err)
  call end_coord_adapt(CS) ; call teardown(fx)
end subroutine test_domin_stretch

!> Check that the ends are fixed, the interfaces are ordered and everything is finite for a range of
!! parameter settings in a stratified column with horizontal density variations.
subroutine test_ends_and_order(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(fixture) :: fx ! The test columns
  type(adapt_CS), pointer :: CS => null() ! The control structure
  real :: zNext(6) ! The new interface depths [m]
  real :: ratio(5), alpha(5), zoom_c(5), buoy_c(5) ! The settings of each case [nondim]
  character(len=80) :: label ! A label for failure messages
  integer :: n

  call setup(fx, (/ 8.0, 12.0, 20.0, 40.0, 70.0 /), (/ 22.0, 18.0, 14.0, 9.0, 5.0 /), &
             (/ 35.0, 35.1, 35.2, 35.0, 34.9 /))
  fx%tInt(1,2,2:5) = fx%tInt(2,2,2:5) + (/ 0.3, -0.5, 0.2, -0.1 /)
  fx%tInt(2,3,2:5) = fx%tInt(2,2,2:5) + (/ -0.2, 0.4, -0.3, 0.6 /)
  fx%sInt(3,2,2:5) = fx%sInt(2,2,2:5) + (/ 0.05, -0.02, 0.01, -0.04 /)
  ratio = (/ 0.1, 0.5, 0.0, 2.0, 0.1 /) ; alpha = (/ 1.0, 1.0, 1.0, 0.5, 0.0 /)
  zoom_c = (/ 0.0, 0.3, 0.0, 0.5, 1.0 /) ; buoy_c = (/ 0.0, 0.0, 0.5, 0.2, 0.0 /)
  do n=1,5
    CS => make_CS(5, ratio(n), alpha(n))
    call set_adapt_params(CS, adaptZoomCoeff=zoom_c(n), adaptBuoyCoeff=buoy_c(n))
    write(label, '("case ",i0)') n
    call rebuild(fx, CS, zNext)
    call check_real(err, zNext(1), 0.0, more=trim(label)//" surface", thr=0.0) ; call collect_error(error, err)
    call check_real(err, zNext(6), 150.0, more=trim(label)//" bottom", thr=0.0) ; call collect_error(error, err)
    call check(err, ordered_and_finite(zNext), .true., more=trim(label)//" ordered and finite")
    call collect_error(error, err)
    call end_coord_adapt(CS)
  enddo
  call teardown(fx)
end subroutine test_ends_and_order

!> Layers of zero thickness, and neighboring layers with the same density, must not produce NaNs or
!! interfaces that cross.
subroutine test_vanished_layers(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(fixture) :: fx ! The test columns
  type(adapt_CS), pointer :: CS => null() ! The control structure
  real :: zNext(4) ! The new interface depths [m]
  integer :: n

  call setup(fx, (/ 50.0, 0.0, 50.0 /), (/ 20.0, 20.0, 10.0 /), (/ 35.0, 35.0, 35.0 /))
  fx%tInt(1,2,2:3) = fx%tInt(2,2,2:3) - 1.0
  fx%tInt(3,2,2:3) = fx%tInt(2,2,2:3) + 1.0
  fx%tInt(2,1,2:3) = fx%tInt(2,2,2:3) - 2.0
  do n=1,3
    CS => make_CS(3, 0.1 * real(n), 1.0)
    call set_adapt_params(CS, adaptBuoyCoeff=0.2 * real(n-1), adaptZoomCoeff=0.1 * real(n-1))
    call rebuild(fx, CS, zNext)
    call check(err, ordered_and_finite(zNext), .true., more="vanished layer, case "//achar(48+n))
    call collect_error(error, err)
    call check_real(err, zNext(4), 100.0, more="bottom", thr=0.0) ; call collect_error(error, err)
    call end_coord_adapt(CS)
  enddo
  call teardown(fx)
end subroutine test_vanished_layers

end module MOM_coord_adapt_tests
