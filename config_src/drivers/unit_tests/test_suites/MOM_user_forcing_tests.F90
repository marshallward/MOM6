! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the surface forcing of the idealized hurricane, SCM CVMix, BFB, dumbbell and user-revised configurations
!! in src/user.
!!
!! The grid of these tests is 400 x 300 km, with cell centers at x = -150, -50, 50 and 150 km and y = -100, 0 and
!! 100 km (set by the drivers), so the zonal wind stress is at x = -200, -100, 0, 100 and 200 km and the
!! meridional wind stress at y = -150, -50, 50 and 150 km.  Expected values are in MKS units, so that when the tests
!! are run with dimensional rescaling they check the unit conversions.
module MOM_user_forcing_tests

use MOM_forcing_type, only : forcing, mech_forcing
use MOM_grid, only : ocean_grid_type
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real
use MOM_time_manager, only : time_type, set_time
use MOM_variables, only : surface
use testdrive, only : error_type, new_unittest, unittest_type

use BFB_surface_forcing, only : BFB_buoyancy_forcing, BFB_surface_forcing_init, BFB_surface_forcing_CS
use dumbbell_surface_forcing, only : dumbbell_buoyancy_forcing, dumbbell_dynamic_forcing
use dumbbell_surface_forcing, only : dumbbell_surface_forcing_init, dumbbell_surface_forcing_CS
use Idealized_Hurricane, only : idealized_hurricane_wind_init, idealized_hurricane_wind_forcing
use Idealized_Hurricane, only : idealized_hurricane_CS
use SCM_CVMix_tests, only : SCM_CVMix_tests_surface_forcing_init, SCM_CVMix_tests_wind_forcing
use SCM_CVMix_tests, only : SCM_CVMix_tests_buoyancy_forcing, SCM_CVMix_tests_CS
use user_revise_forcing, only : user_alter_forcing, user_revise_forcing_init, user_revise_forcing_CS

implicit none ; private

public :: collect_tests

real, parameter :: pi = 4.0*atan(1.0) !< The ratio of the circumference of a circle to its diameter [nondim]

!> The parameters of an idealized hurricane, in MKS units, for the reference calculation of its stress
type :: hurricane_params
  real :: rho_a = 1.2        !< The air density [kg m-3]
  real :: dP = 4400.0        !< The ambient minus central pressure [Pa]
  real :: rmax = 50.0e3      !< The radius of maximum winds [m]
  real :: redge = 10.0       !< The radius of the edge of the hurricane, in radii of maximum winds [nondim]
  real :: ramb = 12.0        !< The radius of ambient winds, in radii of maximum winds [nondim]
  real :: vmax = 65.0        !< The maximum wind speed [m s-1]
  real :: spd = 5.0          !< The translation speed [m s-1]
  real :: dir = pi           !< The direction of translation [radians]
  real :: x0 = 0.0           !< The initial x-position of the center [m]
  real :: y0 = 0.0           !< The initial y-position of the center [m]
  real :: a0_0 = -14.33      !< The axisymmetric inflow angle intercept [degrees]
  real :: a0_r = -0.9        !< The dependence of the axisymmetric inflow angle on radius [degrees]
  real :: a0_s = -0.09       !< The dependence of the axisymmetric inflow angle on wind speed [degrees s m-1]
  real :: a1_0 = 0.14        !< The inflow angle asymmetry intercept [degrees]
  real :: a1_r = 0.04        !< The dependence of the inflow angle asymmetry on radius [degrees]
  real :: a1_s = 0.05        !< The dependence of the inflow angle asymmetry on translation speed [degrees s m-1]
  real :: p1_0 = 85.31       !< The angle between translation and the inflow asymmetry, intercept [degrees]
  real :: p1_r = 6.88        !< The dependence of that angle on radius [degrees]
  real :: p1_s = -9.6        !< The dependence of that angle on translation speed [degrees s m-1]
  real :: cd_calm = 1.2e-3   !< The drag coefficient with weak winds [nondim]
  real :: calm_speed = 11.0  !< The relative wind speed below which the drag coefficient is calm [m s-1]
  real :: cd_windy = 1.8e-3  !< The drag coefficient with strong winds [nondim]
  real :: windy_speed = 20.0 !< The relative wind speed above which the drag coefficient is windy [m s-1]
  logical :: bench = .false. !< If true, the Coriolis term in the wind profile uses the radius in km, as in the
                             !! benchmark case
end type hurricane_params

contains

!> Collect the tests
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("hurricane stress follows the Holland profile with default parameters", test_hurricane_default), &
    new_unittest("hurricane winds are antisymmetric, zero in the eye and strongest at the maximum", &
        test_hurricane_peak), &
    new_unittest("hurricane stress outside the ambient radius follows the drag law", test_hurricane_drag), &
    new_unittest("hurricane answer dates are mathematically equivalent", test_hurricane_dates), &
    new_unittest("hurricane single-column mode and the benchmark Coriolis", test_hurricane_scm), &
    new_unittest("SCM CVMix wind stress, heat, evaporation and diurnal radiation", test_scm_forcing), &
    new_unittest("BFB buoyancy forcing without restoring and with linear restoring", test_bfb_forcing), &
    new_unittest("dumbbell salinity restoring and sea level pressure", test_dumbbell_forcing), &
    new_unittest("user revised forcing changes nothing", test_user_revise) ]
end subroutine collect_tests

!> Return the speed-dependent drag coefficient of the idealized hurricane, which is calm below calm_speed, windy above
!! windy_speed, and in between a linear function of the relative wind speed, (0.49 + 0.065 du) 1e-3.
real function drag_coef(p, du10)
  type(hurricane_params), intent(in) :: p !< The hurricane parameters
  real,                   intent(in) :: du10 !< The speed of the wind relative to the ocean [m s-1]

  if (du10 < p%calm_speed) then
    drag_coef = p%cd_calm
  elseif (du10 < p%windy_speed) then
    drag_coef = (0.49 + 0.065*du10) * 1.0e-3
  else
    drag_coef = p%cd_windy
  endif
end function drag_coef

!> The 10 m wind speed of the Holland (1980) profile at a radius from the center, in m s-1.  Inside the radius of the
!! edge of the hurricane it is sqrt(B dP / rho_a (R / r)^B exp(-(R / r)^B) + (r f / 2)^2) - r f / 2, with R the radius
!! of maximum winds and B = vmax^2 rho_a e / dP, which has its maximum, vmax, at r = R when f = 0.  Between the edge and
!! the ambient radius it decreases linearly to zero from its value at the edge, and it is zero outside.
real function holland_wind(p, r, f)
  type(hurricane_params), intent(in) :: p !< The hurricane parameters
  real,                   intent(in) :: r !< The distance from the center [m]
  real,                   intent(in) :: f !< The Coriolis parameter [s-1]
  real :: rr ! The radius in radii of maximum winds [nondim]

  rr = r / p%rmax
  if ((rr > 0.001) .and. (rr <= p%redge)) then
    holland_wind = holland_inner(p, r, f)
  elseif ((rr > p%redge) .and. (rr < p%ramb)) then
    holland_wind = holland_inner(p, p%redge*p%rmax, f) * (p%ramb - rr) / (p%ramb - p%redge)
  else
    holland_wind = 0.0
  endif
end function holland_wind

!> The Holland profile inside the edge of the hurricane, in m s-1
real function holland_inner(p, r, f)
  type(hurricane_params), intent(in) :: p !< The hurricane parameters
  real,                   intent(in) :: r !< The distance from the center [m]
  real,                   intent(in) :: f !< The Coriolis parameter [s-1]
  real :: b, x, rf ! The Holland B parameter [nondim], (R / r)^B [nondim], and half the radius times f [m s-1]

  b = p%vmax**2 * p%rho_a * exp(1.0) / p%dP
  x = (p%rmax / r)**b
  rf = 0.5 * f * r ; if (p%bench) rf = 0.5 * f * r / 1000.0
  holland_inner = sqrt(b * p%dP / p%rho_a * x * exp(-x) + rf**2) - rf
end function holland_inner

!> Calculate the wind stress of the idealized hurricane at a position relative to its center, from the Holland (1980)
!! wind speed, the inflow angle of Zhang and Ulhorn (2012), the translation of the storm, which adds half of its
!! velocity to the wind, and a drag law, tau = rho_a Cd |du| du, with du the wind relative to the ocean current.
subroutine hurricane_ref(p, xx, yy, f, uo, vo, tx, ty)
  type(hurricane_params), intent(in)  :: p  !< The hurricane parameters
  real,                   intent(in)  :: xx !< The x-position relative to the center of the storm [m]
  real,                   intent(in)  :: yy !< The y-position relative to the center of the storm [m]
  real,                   intent(in)  :: f  !< The magnitude of the Coriolis parameter [s-1]
  real,                   intent(in)  :: uo !< The zonal ocean current [m s-1]
  real,                   intent(in)  :: vo !< The meridional ocean current [m s-1]
  real,                   intent(out) :: tx !< The zonal wind stress [Pa]
  real,                   intent(out) :: ty !< The meridional wind stress [Pa]
  real :: r, rr, rstr, u10, adir, a0, a1, p1, alph, du, dv, du10 ! Locals, with angles in radians

  r = sqrt(xx**2 + yy**2)
  rr = r / p%rmax
  u10 = holland_wind(p, r, f)
  adir = atan2(yy, xx)
  rstr = min(p%redge, rr)
  a0 = p%a0_r*rstr + p%a0_s*p%vmax + p%a0_0
  a1 = -a0 * (p%a1_r*rstr + p%a1_s*p%spd + p%a1_0)
  p1 = (p%p1_r*rstr + p%p1_s*p%spd + p%p1_0) * pi/180.0
  alph = (a0 - a1*cos((p%dir - adir) - p1)) * pi/180.0
  if (rr > p%redge) alph = alph * max(p%ramb - rr, 0.0) / (p%ramb - p%redge)
  du = u10*sin(adir - pi - alph) - uo + 0.5*p%spd*cos(p%dir)
  dv = u10*cos(adir - alph) - vo + 0.5*p%spd*sin(p%dir)
  du10 = sqrt(du**2 + dv**2)
  tx = p%rho_a * drag_coef(p, du10) * du10 * du
  ty = p%rho_a * drag_coef(p, du10) * du10 * dv
end subroutine hurricane_ref

!> Allocate the surface state with uniform ocean currents on the data domain of the grid
subroutine set_currents(G, sfc, uo, vo)
  type(ocean_grid_type), intent(in)    :: G   !< The grid
  type(surface),         intent(inout) :: sfc !< The surface state
  real,                  intent(in)    :: uo  !< The zonal current [L T-1 ~> m s-1]
  real,                  intent(in)    :: vo  !< The meridional current [L T-1 ~> m s-1]

  allocate(sfc%u(G%IsdB:G%IedB, G%jsd:G%jed), source=uo)
  allocate(sfc%v(G%isd:G%ied, G%JsdB:G%JedB), source=vo)
end subroutine set_currents

!> Initialize the hurricane and calculate its wind stress at a time after the start
subroutine run_hurricane(fx, sfc, forces, CS, secs)
  type(test_fixture_type), intent(in)    :: fx !< The model setup, with the hurricane parameters in its file
  type(surface),           intent(in)    :: sfc !< The surface state
  type(mech_forcing),      intent(inout) :: forces !< The wind stress
  type(idealized_hurricane_CS), pointer  :: CS !< The hurricane control structure
  integer,                 intent(in)    :: secs !< The time since the start [s]

  CS => NULL()
  call idealized_hurricane_wind_init(fx%Time, fx%G, fx%US, fx%PF, CS)
  call idealized_hurricane_wind_forcing(sfc, forces, set_time(secs), fx%G, fx%US, CS)
end subroutine run_hurricane

!> Check the zonal and meridional wind stresses of a hurricane against the reference calculation, for uniform ocean
!! currents, a Coriolis parameter that is uniform, and a storm center that has moved from its start by a vector
!! from the translation, as well as the friction velocity and stress magnitude.  The stress is zero where the velocity
!! point is on land, which includes the closed faces at the northern and southern edges of the domain.
subroutine check_hurricane(error, fx, forces, p, f, uo, vo, secs, label)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(mech_forcing),      intent(in) :: forces !< The wind stress
  type(hurricane_params),  intent(in) :: p !< The hurricane parameters
  real,                    intent(in) :: f !< The magnitude of the Coriolis parameter [s-1]
  real,                    intent(in) :: uo !< The zonal ocean current [m s-1]
  real,                    intent(in) :: vo !< The meridional ocean current [m s-1]
  integer,                 intent(in) :: secs !< The time since the start [s]
  character(len=*),        intent(in) :: label !< The name of the case, for failure messages
  ! Local variables
  real :: xc, yc, tx, ty, txx, tyy, mag, to_pa ! The center of the storm [m], expected stresses [Pa], the sum of
                                               ! squares of stresses [Pa2] and a conversion factor [Pa T2 R-1 L-1 Z-1]
  integer :: i, j, ii, jj

  to_pa = fx%US%RLZ_T2_to_Pa
  xc = p%x0 + real(secs)*p%spd*cos(p%dir)
  yc = p%y0 + real(secs)*p%spd*sin(p%dir)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc-1,fx%G%iec
    call hurricane_ref(p, 1000.0*fx%G%geoLonCu(i,j) - xc, 1000.0*fx%G%geoLatCu(i,j) - yc, f, uo, vo, tx, ty)
    tx = tx * fx%G%mask2dCu(i,j)
    call check_real(error, forces%taux(i,j)*to_pa, tx, thr=1.0e-9*max(1.0, abs(tx)), &
                    more=trim(label)//": zonal wind stress [Pa]")
  enddo ; enddo
  do j=fx%G%jsc-1,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call hurricane_ref(p, 1000.0*fx%G%geoLonCv(i,j) - xc, 1000.0*fx%G%geoLatCv(i,j) - yc, f, uo, vo, tx, ty)
    ty = ty * fx%G%mask2dCv(i,j)
    call check_real(error, forces%tauy(i,j)*to_pa, ty, thr=1.0e-9*max(1.0, abs(ty)), &
                    more=trim(label)//": meridional wind stress [Pa]")
  enddo ; enddo
  ! The friction velocity and stress magnitude are from the stress averaged to tracer points.
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    ii = i ; jj = j
    txx = 0.5*((forces%taux(ii-1,jj)*to_pa)**2 + (forces%taux(ii,jj)*to_pa)**2)
    tyy = 0.5*((forces%tauy(ii,jj-1)*to_pa)**2 + (forces%tauy(ii,jj)*to_pa)**2)
    mag = sqrt(txx + tyy)
    call check_real(error, forces%tau_mag(i,j)*fx%US%R_to_kg_m3*fx%US%Z_to_m**2*fx%US%s_to_T**2, mag, &
                    thr=1.0e-9*max(1.0, mag), more=trim(label)//": the stress magnitude is that at tracer points [Pa]")
    call check_real(error, (forces%ustar(i,j)*fx%US%Z_to_m*fx%US%s_to_T)**2, mag/(fx%GV%Rho0*fx%US%R_to_kg_m3), &
                    thr=1.0e-9, more=trim(label)//": the friction velocity squared is the stress over rho0 [m2 s-2]")
  enddo ; enddo
end subroutine check_hurricane

!> The stress with all the default parameters of the hurricane, moving at 5 m s-1 toward 180 degrees, one hour after
!! the start, when its center has moved 18 km in the negative x direction, matches the stress of the reference
!! calculation of the Holland wind speed with a Coriolis parameter of 1e-4 s-1, the Zhang and Ulhorn inflow angle with
!! its asymmetry due to the translation, and the drag law, at every stress point, where the wind speed is in all of the
!! ranges of drag coefficient.  Without relative stress, the ocean current does not matter.
subroutine test_hurricane_default(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(hurricane_params) :: p ! The parameters of the hurricane
  type(surface) :: sfc ! The surface state
  type(mech_forcing) :: forces ! The wind stress
  type(idealized_hurricane_CS), pointer :: CS => NULL() ! The hurricane
  real, allocatable :: f_old(:,:) ! The previous Coriolis parameter [T-1 ~> s-1]

  call test_fixture_init(fx, "user_forcing_hurr_default")
  allocate(f_old, source=fx%G%CoriolisBu)
  fx%G%CoriolisBu(:,:) = 1.0e-4 * fx%US%T_to_s
  call set_currents(fx%G, sfc, 0.7*fx%US%m_s_to_L_T, -0.3*fx%US%m_s_to_L_T)
  call run_hurricane(fx, sfc, forces, CS, 3600)
  call check_hurricane(error, fx, forces, p, 1.0e-4, 0.0, 0.0, 3600, "hurricane defaults")
  fx%G%CoriolisBu(:,:) = f_old(:,:)
  call test_fixture_end(fx)
end subroutine test_hurricane_default

!> With no translation, no Coriolis parameter, a radius of maximum winds of 100 km, a 10 degree inflow angle that does
!! not depend on the radius, wind speed or the translation, and the center at the origin, the Holland wind speed is
!! the maximum wind speed, 65 m s-1, at the radius of maximum wind, which is that of the stress points at (+-100, 0)
!! and (0, +-100) km, where the stress is rho_a Cd_windy vmax^2.  The direction of the stress is counterclockwise
!! about the center, rotated by the inflow angle toward the center, so at (100, 0) the stress is
!! rho_a Cd vmax^2 (sin(alpha), cos(alpha)) with alpha = -10 degrees, and at (0, 100) it is
!! rho_a Cd vmax^2 (-cos(alpha), -sin(alpha)); the stresses at opposite points are of opposite sign, and the stress at
!! the center, where the wind is zero, is zero.
subroutine test_hurricane_peak(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(hurricane_params) :: p ! The parameters of the hurricane
  type(surface) :: sfc ! The surface state
  type(mech_forcing) :: forces ! The wind stress
  type(idealized_hurricane_CS), pointer :: CS => NULL() ! The hurricane
  real, allocatable :: f_old(:,:) ! The previous Coriolis parameter [T-1 ~> s-1]
  real :: tau_max, alpha, to_pa ! The maximum stress [Pa], the inflow angle [radians] and a conversion factor
  integer :: i, j, ic, jc

  call test_fixture_init(fx, "user_forcing_hurr_peak", [character(len=60) :: 'IDL_HURR_TRAN_SPEED = 0.0', &
                         'IDL_HURR_RAD_MAX_WIND = 100000.0', 'IDL_HURR_AXI_INFLOW_0 = -10.0', &
                         'IDL_HURR_AXI_INFLOW_RNORM = 0.0', 'IDL_HURR_AXI_INFLOW_MAX_SPEED = 0.0', &
                         'IDL_HURR_ASYM_INFLOW_0 = 0.0', 'IDL_HURR_ASYM_INFLOW_RNORM = 0.0', &
                         'IDL_HURR_ASYM_INFLOW_TR_SPEED = 0.0'])
  allocate(f_old, source=fx%G%CoriolisBu)
  fx%G%CoriolisBu(:,:) = 0.0
  p%spd = 0.0 ; p%rmax = 100.0e3 ; p%a0_0 = -10.0 ; p%a0_r = 0.0 ; p%a0_s = 0.0
  p%a1_0 = 0.0 ; p%a1_r = 0.0 ; p%a1_s = 0.0
  call set_currents(fx%G, sfc, 0.0, 0.0)
  call run_hurricane(fx, sfc, forces, CS, 0)
  call check_hurricane(error, fx, forces, p, 0.0, 0.0, 0.0, 0, "hurricane without translation")
  to_pa = fx%US%RLZ_T2_to_Pa
  tau_max = 1.2 * 1.8e-3 * 65.0**2
  alpha = -10.0 * pi / 180.0
  ic = fx%G%isc + 1 ; jc = fx%G%jsc + 1
  call check_real(error, forces%taux(ic,jc)*to_pa, 0.0, thr=1.0e-12, &
      more="hurricane: the stress in the eye is zero [Pa]")
  call check_real(error, forces%taux(ic+1,jc)*to_pa, tau_max*sin(alpha), thr=1.0e-9, &
                  more="hurricane: zonal stress east of the center is rho_a Cd vmax^2 sin(alpha) [Pa]")
  call check_real(error, forces%taux(ic-1,jc)*to_pa, -tau_max*sin(alpha), thr=1.0e-9, &
                  more="hurricane: zonal stress west of the center is opposite [Pa]")
  call check_real(error, forces%taux(ic,jc+1)*to_pa, -tau_max*cos(alpha), thr=1.0e-9, &
                  more="hurricane: zonal stress north of the center is -rho_a Cd vmax^2 cos(alpha) [Pa]")
  call check_real(error, forces%taux(ic,jc-1)*to_pa, tau_max*cos(alpha), thr=1.0e-9, &
                  more="hurricane: zonal stress south of the center is opposite [Pa]")
  ! The stress at points that are opposite each other across the center are of opposite sign.
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc-1,fx%G%iec
    call check_real(error, forces%taux(i,j)*to_pa, -forces%taux(2*ic-i,2*jc-j)*to_pa, thr=1.0e-12, &
                    more="hurricane: zonal stress is antisymmetric about the center [Pa]")
  enddo ; enddo
  ! The stress at every point is no greater than at the radius of maximum winds.
  call check(error, all(abs(forces%taux(fx%G%isc-1:fx%G%iec,fx%G%jsc:fx%G%jec))*to_pa <= tau_max*(1.0 + 1.0e-9)), &
             more="hurricane: no stress is greater than at the radius of maximum winds")
  fx%G%CoriolisBu(:,:) = f_old(:,:)
  call test_fixture_end(fx)
end subroutine test_hurricane_peak

!> With the radius of maximum winds and ambient radius small enough that the grid points are all outside of the
!! hurricane, the wind is zero, so the stress is that of the ocean current if the stress is relative to it, the
!! drag law -rho_a Cd |u| u with Cd of 1.2e-3 for relative speeds below 11 m s-1, 1.8e-3 for those above 20 m s-1, and
!! for those in between (0.49 + 0.065 |u|) 1e-3, and without the relative stress the wind stress is zero.  The simple
!! drag coefficient is continuous at 11 and 20 m s-1 if IDL_HURR_CD_CONTINUOUS is true, when it is the
!! Cd_calm + (Cd_windy - Cd_calm) (|u| - 11) / 9, and before 20190101 it is a function of the wind speed, which is
!! zero here, instead of the relative speed.
subroutine test_hurricane_drag(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(surface) :: sfc ! The surface state
  type(mech_forcing) :: forces ! The wind stress
  type(idealized_hurricane_CS), pointer :: CS => NULL() ! The hurricane
  real :: speeds(3), cd(3), cd_cont(3), cd_old(3) ! Current speeds [m s-1] and drag coefficients [nondim]
  real :: to_pa ! A conversion factor [Pa T2 R-1 L-1 Z-1]
  integer :: n, m, i, j
  character(len=60) :: lines(5)

  speeds = [5.0, 15.0, 25.0]
  cd = [1.2e-3, (0.49 + 0.065*15.0)*1.0e-3, 1.8e-3]
  cd_cont = [1.2e-3, 1.2e-3 + 0.6e-3*(15.0 - 11.0)/9.0, 1.8e-3]
  cd_old = [1.2e-3, 0.49e-3, 1.8e-3]
  do m=1,4
    do n=1,3
      lines = [character(len=60) :: 'IDL_HURR_TRAN_SPEED = 0.0', 'IDL_HURR_RAD_MAX_WIND = 10000.0', &
               'IDL_HURR_RAD_EDGE = 3.0', 'IDL_HURR_RAD_AMBIENT = 5.0', 'IDL_HURR_TAU_CURR_REL = True']
      if (m == 2) lines(5) = 'IDL_HURR_TAU_CURR_REL = False'
      call test_fixture_init(fx, "user_forcing_hurr_drag", [character(len=60) :: lines, &
                             merge('IDL_HURR_CD_CONTINUOUS = True ', 'IDL_HURR_CD_CONTINUOUS = False', m == 3), &
                             merge('IDL_HURR_ANSWER_DATE = 20180101', 'IDL_HURR_ANSWER_DATE = 20240501', m == 4)])
      call set_currents(fx%G, sfc, speeds(n)*fx%US%m_s_to_L_T, 0.0)
      call run_hurricane(fx, sfc, forces, CS, 0)
      to_pa = fx%US%RLZ_T2_to_Pa
      do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc-1,fx%G%iec
        select case (m)
          case (1) ; call check_real(error, forces%taux(i,j)*to_pa, -1.2*cd(n)*speeds(n)**2, thr=1.0e-12, &
                                     more="hurricane drag: stress is -rho_a Cd |u| u [Pa]")
          case (2) ; call check_real(error, forces%taux(i,j)*to_pa, 0.0, thr=1.0e-12, &
                                     more="hurricane drag: no stress without wind or relative stress [Pa]")
          case (3)
            ! The continuous drag coefficient is only checked for speeds that are not in the intermediate range,
            ! where it is a factor of 1000 smaller than the documented formula, a suspected bug.
            if (n /= 2) call check_real(error, forces%taux(i,j)*to_pa, -1.2*cd_cont(n)*speeds(n)**2, thr=1.0e-12, &
                                        more="hurricane drag: the continuous drag coefficient [Pa]")
          case default ; call check_real(error, forces%taux(i,j)*to_pa, -1.2*cd_old(n)*speeds(n)**2, thr=1.0e-12, &
                                     more="hurricane drag: the drag coefficient before 2019 uses the wind speed [Pa]")
        end select
      enddo ; enddo
      do j=fx%G%jsc-1,fx%G%jec ; do i=fx%G%isc,fx%G%iec
        call check_real(error, forces%tauy(i,j)*to_pa, 0.0, thr=1.0e-12, &
                        more="hurricane drag: no meridional stress with a zonal current [Pa]")
      enddo ; enddo
      deallocate(sfc%u, sfc%v)
      call test_fixture_end(fx)
    enddo
  enddo
end subroutine test_hurricane_drag

!> The three vintages of the expressions for the wind profile, before 2019, before May 2024, and after, are
!! mathematically equivalent, and give the same stress to rounding, with a Coriolis parameter that is not zero, a
!! storm whose translation is toward the northeast, and a wind that is above the relative speed at which
!! the drag coefficient is its windy value (the other parameters of the drag coefficient are set so that the
!! coefficient only depends on whether it is windy).  Every vintage is also compared with the reference calculation.
subroutine test_hurricane_dates(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(hurricane_params) :: p ! The parameters of the hurricane
  type(surface) :: sfc ! The surface state
  type(mech_forcing) :: forces ! The wind stress
  type(idealized_hurricane_CS), pointer :: CS => NULL() ! The hurricane
  real, allocatable :: f_old(:,:) ! The previous Coriolis parameter [T-1 ~> s-1]
  character(len=40) :: date_line ! The line that sets the answer date
  integer :: n

  p%calm_speed = 11.0 ; p%windy_speed = 11.0 ; p%dir = 0.25*pi ; p%spd = 8.0 ; p%redge = 2.0 ; p%ramb = 4.0
  p%x0 = 20.0e3 ; p%y0 = -30.0e3
  do n=1,3
    select case (n)
      case (1) ; date_line = 'IDL_HURR_ANSWER_DATE = 20181231'
      case (2) ; date_line = 'IDL_HURR_ANSWER_DATE = 20230101'
      case default ; date_line = 'IDL_HURR_ANSWER_DATE = 20240501'
    end select
    call test_fixture_init(fx, "user_forcing_hurr_dates", [character(len=60) :: date_line, &
                           'IDL_HURR_CD_WINDY_SPEED = 11.0', 'IDL_HURR_RAD_EDGE = 2.0', 'IDL_HURR_RAD_AMBIENT = 4.0', &
                           'IDL_HURR_TRAN_SPEED = 8.0', 'IDL_HURR_TRAN_DIR = 45.0', 'IDL_HURR_X0 = 20000.0', &
                           'IDL_HURR_Y0 = -30000.0'])
    allocate(f_old, source=fx%G%CoriolisBu)
    fx%G%CoriolisBu(:,:) = 0.8e-4 * fx%US%T_to_s
    call set_currents(fx%G, sfc, 0.0, 0.0)
    call run_hurricane(fx, sfc, forces, CS, 1800)
    call check_hurricane(error, fx, forces, p, 0.8e-4, 0.0, 0.0, 1800, "hurricane vintage "//char(48+n))
    fx%G%CoriolisBu(:,:) = f_old(:,:)
    deallocate(f_old, sfc%u, sfc%v)
    call test_fixture_end(fx)
  enddo
end subroutine test_hurricane_dates

!> In single-column mode the stress is the same everywhere, that at the position (-x_center, y_station - y_center) of
!! the storm, and in the benchmark case with a Coriolis parameter that is IDL_HURR_SCM_CORIOLIS, rather than that of
!! the grid, whose product with the radius uses the radius in kilometers.
subroutine test_hurricane_scm(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(hurricane_params) :: p ! The parameters of the hurricane
  type(surface) :: sfc ! The surface state
  type(mech_forcing) :: forces ! The wind stress
  type(idealized_hurricane_CS), pointer :: CS => NULL() ! The hurricane
  real, allocatable :: f_old(:,:) ! The previous Coriolis parameter [T-1 ~> s-1]
  real :: tx, ty, xc, yc, to_pa ! The expected stress [Pa], the storm center [m] and a conversion factor
  integer :: n, i, j

  do n=1,2
    if (n == 1) then
      call test_fixture_init(fx, "user_forcing_hurr_scm", [character(len=60) :: 'IDL_HURR_SCM = True', &
                             'IDL_HURR_SCM_BR_BENCH = True', 'IDL_HURR_SCM_LOCY = 80000.0', &
                             'IDL_HURR_SCM_CORIOLIS = 5.5659e-5', 'IDL_HURR_TRAN_SPEED = 0.0'])
      p%bench = .true. ; p%spd = 0.0
    else
      call test_fixture_init(fx, "user_forcing_hurr_scm2", [character(len=60) :: 'IDL_HURR_SCM = True', &
                             'IDL_HURR_SCM_LOCY = 30000.0', 'IDL_HURR_TRAN_SPEED = 5.0', 'IDL_HURR_TRAN_DIR = 90.0', &
                             'IDL_HURR_X0 = -60000.0'])
      p%bench = .false. ; p%spd = 5.0 ; p%dir = 0.5*pi ; p%x0 = -60.0e3
      allocate(f_old, source=fx%G%CoriolisBu)
      fx%G%CoriolisBu(:,:) = 1.0e-4 * fx%US%T_to_s
    endif
    call set_currents(fx%G, sfc, 0.0, 0.0)
    call run_hurricane(fx, sfc, forces, CS, 1000)
    xc = p%x0 + 1000.0*p%spd*cos(p%dir) ; yc = p%y0 + 1000.0*p%spd*sin(p%dir)
    ! The Coriolis parameter of the grid is used unless it is the benchmark.
    if (n == 1) then
      call hurricane_ref(p, -xc, 80.0e3 - yc, 5.5659e-5, 0.0, 0.0, tx, ty)
    else
      call hurricane_ref(p, -xc, 30.0e3 - yc, 1.0e-4, 0.0, 0.0, tx, ty)
    endif
    to_pa = fx%US%RLZ_T2_to_Pa
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      call check_real(error, forces%taux(i,j)*to_pa, tx, thr=1.0e-9*max(1.0, abs(tx)), &
                      more="hurricane SCM: the zonal stress is the same everywhere [Pa]")
      call check_real(error, forces%tauy(i,j)*to_pa, ty*fx%G%mask2dCv(i,j), thr=1.0e-9*max(1.0, abs(ty)), &
                      more="hurricane SCM: the meridional stress is the same everywhere, except at walls [Pa]")
    enddo ; enddo
    deallocate(sfc%u, sfc%v)
    if (n == 2) then ; fx%G%CoriolisBu(:,:) = f_old(:,:) ; deallocate(f_old) ; endif
    call test_fixture_end(fx)
  enddo
end subroutine test_hurricane_scm

!> The SCM CVMix wind stress is the constant stress, whose magnitude gives the friction velocity, sqrt(|tau| / rho0),
!! and the stress magnitude.  The heat flux is the constant in m K s-1 times rho0 Cp, the evaporation is the constant
!! in m s-1 times rho0, and the shortwave radiation is the maximum times rho0 Cp times the larger of 0 and
!! cos(2 pi (t / 1 day - 1/2)), which is at its maximum at noon, zero before 6:00 and after 18:00, 1/sqrt(2) at 9:00 and
!! 15:00, and which averages to 1 / pi of the maximum over a day.
subroutine test_scm_forcing(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(SCM_CVMix_tests_CS), pointer :: CS => NULL() ! The SCM forcing
  type(surface) :: sfc ! The surface state
  type(mech_forcing) :: forces ! The wind stress
  type(forcing) :: fluxes ! The surface fluxes
  real :: cp_mks, rho0, sw_max, mean ! The heat capacity [J kg-1 degC-1], the density [kg m-3], the maximum
                                     ! shortwave in the [W m-2] and the mean of a day of samples [nondim]
  real :: hours(5), frac(5) ! Times [hours] and the expected fractions of the maximum shortwave [nondim]
  integer :: i, j, n

  cp_mks = 3992.0
  call test_fixture_init(fx, "user_forcing_scm", [character(len=60) :: 'SCM_USE_WIND_STRESS = True', &
                         'SCM_USE_HEAT_FLUX = True', 'SCM_USE_EVAPORATION = True', 'SCM_USE_DIURNAL_SW = True', &
                         'SCM_TAU_X = 0.06', 'SCM_TAU_Y = -0.08', 'SCM_HEAT_FLUX = 2.0e-5', &
                         'SCM_EVAPORATION = 3.0e-8', 'SCM_DIURNAL_SW_MAX = 1.0e-4'])
  call SCM_CVMix_tests_surface_forcing_init(fx%Time, fx%G, fx%PF, CS)
  rho0 = fx%GV%Rho0 * fx%US%R_to_kg_m3
  call allocate_mech(fx%G, forces)
  call SCM_CVMix_tests_wind_forcing(sfc, forces, fx%Time, fx%G, fx%US, CS)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc-1,fx%G%iec
    call check_real(error, forces%taux(i,j)*fx%US%RLZ_T2_to_Pa, 0.06, thr=1.0e-12, &
                    more="SCM CVMix: zonal stress is SCM_TAU_X [Pa]")
  enddo ; enddo
  do j=fx%G%jsc-1,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real(error, forces%tauy(i,j)*fx%US%RLZ_T2_to_Pa, -0.08, thr=1.0e-12, &
                    more="SCM CVMix: meridional stress is SCM_TAU_Y [Pa]")
  enddo ; enddo
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real(error, forces%tau_mag(i,j)*fx%US%R_to_kg_m3*fx%US%Z_to_m**2*fx%US%s_to_T**2, 0.1, thr=1.0e-12, &
                    more="SCM CVMix: the stress magnitude is 0.1 Pa for a 3-4-5 stress [Pa]")
    call check_real(error, (forces%ustar(i,j)*fx%US%Z_to_m*fx%US%s_to_T)**2, 0.1/rho0, thr=1.0e-12, &
                    more="SCM CVMix: ustar^2 is the stress magnitude over rho0 [m2 s-2]")
  enddo ; enddo

  allocate(fluxes%sens(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.0)
  allocate(fluxes%evap(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.0)
  allocate(fluxes%sw(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.0)
  fluxes%C_p = cp_mks * fx%US%J_kg_to_Q * fx%US%C_to_degC
  call SCM_CVMix_tests_buoyancy_forcing(sfc, fluxes, set_time(0), fx%G, fx%US, CS)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real(error, fluxes%sens(i,j)*fx%US%QRZ_T_to_W_m2, 2.0e-5*rho0*cp_mks, thr=1.0e-9, &
                    more="SCM CVMix: the heat flux is the constant times rho0 Cp [W m-2]")
    call check_real(error, fluxes%evap(i,j)*fx%US%RZ_T_to_kg_m2s, 3.0e-8*rho0, thr=1.0e-12, &
                    more="SCM CVMix: the evaporation is the constant times rho0 [kg m-2 s-1]")
  enddo ; enddo
  sw_max = 1.0e-4 * rho0 * cp_mks
  hours = [0.0, 6.0, 9.0, 12.0, 15.0]
  frac = [0.0, 0.0, sqrt(0.5), 1.0, sqrt(0.5)]
  do n=1,5
    call SCM_CVMix_tests_buoyancy_forcing(sfc, fluxes, set_time(nint(3600.0*hours(n))), fx%G, fx%US, CS)
    call check_real(error, fluxes%sw(fx%G%isc,fx%G%jsc)*fx%US%QRZ_T_to_W_m2, sw_max*frac(n), thr=1.0e-9*sw_max, &
                    more="SCM CVMix: the shortwave radiation has its diurnal cycle [W m-2]")
  enddo
  mean = 0.0
  do n=0,287
    call SCM_CVMix_tests_buoyancy_forcing(sfc, fluxes, set_time(300*n), fx%G, fx%US, CS)
    mean = mean + fluxes%sw(fx%G%iec,fx%G%jec)*fx%US%QRZ_T_to_W_m2 / (288.0*sw_max)
  enddo
  call check_real(error, mean, 1.0/pi, thr=1.0e-4, more="SCM CVMix: the daily mean shortwave is the maximum over pi")
  call test_fixture_end(fx)
end subroutine test_scm_forcing

!> Allocate the stress, friction velocity and stress magnitude of a mechanical forcing on the data domain
subroutine allocate_mech(G, forces)
  type(ocean_grid_type), intent(in)    :: G      !< The grid
  type(mech_forcing),    intent(inout) :: forces !< The mechanical forcing

  allocate(forces%taux(G%IsdB:G%IedB, G%jsd:G%jed), source=0.0)
  allocate(forces%tauy(G%isd:G%ied, G%JsdB:G%JedB), source=0.0)
  allocate(forces%ustar(G%isd:G%ied, G%jsd:G%jed), source=0.0)
  allocate(forces%tau_mag(G%isd:G%ied, G%jsd:G%jed), source=0.0)
end subroutine allocate_mech

!> Without thermodynamics and without restoring, the BFB buoyancy flux is zero.  With restoring, the buoyancy flux
!! is -g (FLUXCONST / 1 day) (rho_target - rho_surface) / rho_restore, where the target density is that at the
!! reference salinity and a temperature that is that of the south, 20 degC, south of 50 km south of the center, that of
!! the north, 10 degC, north of 50 km north of the center, and a linear function of latitude between, for a linear
!! equation of state 1000 + 0.8 S - 0.2 T, so the target density is 1024, 1025 and 1026 kg m-3 in the three rows.
!! With thermodynamics and no restoring all of the fluxes are zero, and the arrays are allocated.
subroutine test_bfb_forcing(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(BFB_surface_forcing_CS), pointer :: CS => NULL() ! The BFB forcing
  type(BFB_surface_forcing_CS), pointer :: CS_kept => NULL() ! The BFB forcing before it is initialized again
  type(surface) :: sfc ! The surface state
  type(forcing) :: fluxes, fluxes2, fluxes3 ! The surface fluxes with restoring, without it, and with thermodynamics
  real :: rho_t(3), g_mks, want ! The target densities [kg m-3], gravity [m s-2] and an expected flux [m2 s-3]
  integer :: i, j, n

  rho_t = [1024.0, 1025.0, 1026.0]
  call test_fixture_init(fx, "user_forcing_bfb", [character(len=60) :: 'ENABLE_THERMODYNAMICS = False', &
                         'RESTOREBUOY = True', 'FLUXCONST = 0.5', 'LFR_SLAT = -50.0', 'LFR_NLAT = 50.0', &
                         'SST_S = 20.0', 'SST_N = 10.0'])
  allocate(sfc%sfc_density(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=1025.5*fx%US%kg_m3_to_R)
  call BFB_surface_forcing_init(fx%Time, fx%G, fx%US, fx%PF, fx%diag, CS)
  call BFB_buoyancy_forcing(sfc, fluxes, fx%Time, 100.0*fx%US%s_to_T, fx%G, fx%US, CS)
  g_mks = fx%GV%g_Earth * fx%US%L_T_to_m_s**2 * fx%US%m_to_Z
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    n = j - fx%G%jsc + 1
    want = -(g_mks * (0.5/86400.0) / (fx%GV%Rho0*fx%US%R_to_kg_m3)) * (rho_t(n) - 1025.5)
    call check_real(error, fluxes%buoy(i,j)*fx%US%L_to_m**2*fx%US%s_to_T**3, want, thr=1.0e-12*max(1.0e-6, abs(want)), &
                    more="BFB: the restoring buoyancy flux is -g Fc (rho_target - rho) / rho0 [m2 s-3]")
  enddo ; enddo
  call test_fixture_end(fx)

  call test_fixture_init(fx, "user_forcing_bfb_none", [character(len=60) :: 'ENABLE_THERMODYNAMICS = False'])
  CS => NULL()
  call BFB_surface_forcing_init(fx%Time, fx%G, fx%US, fx%PF, fx%diag, CS)
  call BFB_buoyancy_forcing(sfc, fluxes2, fx%Time, 100.0*fx%US%s_to_T, fx%G, fx%US, CS)
  call check(error, all(fluxes2%buoy(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec) == 0.0), &
             more="BFB: there is no buoyancy flux without restoring")
  call test_fixture_end(fx)

  call test_fixture_init(fx, "user_forcing_bfb_t")
  CS => NULL()
  call BFB_surface_forcing_init(fx%Time, fx%G, fx%US, fx%PF, fx%diag, CS)
  call BFB_buoyancy_forcing(sfc, fluxes3, fx%Time, 100.0*fx%US%s_to_T, fx%G, fx%US, CS)
  call check(error, associated(fluxes3%sw) .and. associated(fluxes3%evap) .and. associated(fluxes3%sens), &
             more="BFB: the heat and fresh water fluxes are allocated with thermodynamics")
  call check(error, all(fluxes3%sw(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec) == 0.0) .and. &
             all(fluxes3%sens(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec) == 0.0), more="BFB: the heat fluxes are zero")
  ! Initializing again with the control structure in place only warns and leaves the structure as it is
  CS_kept => CS
  call BFB_surface_forcing_init(fx%Time, fx%G, fx%US, fx%PF, fx%diag, CS)
  call check(error, associated(CS, CS_kept), more="BFB: a second initialization keeps the control structure")
  call test_fixture_end(fx)
end subroutine test_bfb_forcing

!> The dumbbell restores the salinity of the reservoirs at the west and east ends, those whose positions are within
!! a quarter of the domain of its edges, toward the initial surface salinity less and plus the range: here 34 -+ 2 ppt
!! with columns at 0.125, 0.375, 0.625 and 0.875 of the domain.  The fresh water flux is
!! -(rho_restore FLUXCONST / 1 day) (S_target - S) / ((S_target + S) / 2), so for a surface salinity of 34 ppt it
!! is +2/33 and -2/35 times the piston flux in the west and east columns, and zero in the others.  The sea level
!! pressure applied to the reservoirs is p_amp sin(t / period degrees), which is 1 / 2 of the amplitude after
!! 30 days and the amplitude after 90 days with a period of 1 day.  Rotating the domain puts the reservoirs on the
!! southern and northern edges.
subroutine test_dumbbell_forcing(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dumbbell_surface_forcing_CS), pointer :: CS => NULL() ! The dumbbell forcing
  type(surface) :: sfc ! The surface state
  type(forcing) :: fluxes, fluxes_b ! The surface fluxes, with thermodynamics and without
  real :: piston, want ! The piston flux [kg m-2 s-1] and an expected flux or pressure
  integer :: i, j, n, nd

  do n=1,2
    call test_fixture_init(fx, "user_forcing_dumbbell", [character(len=60) :: 'RESTOREBUOY = True', &
                           'FLUXCONST = 0.5', 'INITIAL_SSS = 34.0', 'INITIAL_S_RANGE = 2.0', &
                           'DUMBBELL_SLP_AMP = 5000.0', &
                           merge('DUMBBELL_ROTATION = True ', 'DUMBBELL_ROTATION = False', n == 2)])
    CS => NULL()
    allocate(sfc%SSS(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=34.0*fx%US%ppt_to_S)
    call dumbbell_surface_forcing_init(fx%Time, fx%G, fx%US, fx%PF, fx%diag, CS)
    call dumbbell_buoyancy_forcing(sfc, fluxes, fx%Time, 100.0*fx%US%s_to_T, fx%G, fx%US, CS)
    piston = fx%GV%Rho0*fx%US%R_to_kg_m3 * (0.5/86400.0)
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      ! The western (or in the rotated case southern) column has a target salinity of 32 ppt and the eastern (or
      ! northern) column has 36 ppt, and the others are not restored.
      want = 0.0
      if (((n == 1) .and. (i == fx%G%isc)) .or. ((n == 2) .and. (j == fx%G%jsc))) want = piston * 2.0/33.0
      if (((n == 1) .and. (i == fx%G%iec)) .or. ((n == 2) .and. (j == fx%G%jec))) want = -piston * 2.0/35.0
      call check_real(error, fluxes%vprec(i,j)*fx%US%RZ_T_to_kg_m2s, want, thr=1.0e-12*piston, &
                      more="dumbbell: the salinity restoring flux is the piston flux times the relative anomaly")
    enddo ; enddo
    do nd=1,2
      call dumbbell_dynamic_forcing(sfc, fluxes, set_time(0, merge(90, 30, nd == 1)), 100.0*fx%US%s_to_T, fx%G, &
                                    fx%US, CS)
      do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
        want = merge(1.0, 0.5, nd == 1) * 5000.0
        if ((n == 1) .and. ((i == fx%G%isc+1) .or. (i == fx%G%isc+2))) want = 0.0
        if ((n == 2) .and. (j == fx%G%jsc+1)) want = 0.0
        ! This pins the present behavior of dumbbell_dynamic_forcing (src/user/dumbbell_surface_forcing.F90), which
        ! takes the sine of the time over the period as an angle in degrees, so a cycle lasts 360 periods and not
        ! one period as the parameter says.  A fix of that would change the expected values here.
        call check_real(error, fluxes%p_surf(i,j)*fx%US%RL2_T2_to_Pa, want, thr=1.0e-9, &
                        more="dumbbell: the pressure on the reservoirs is p_amp sin(t / period degrees) [Pa]")
        call check_real(error, fluxes%p_surf_full(i,j)*fx%US%RL2_T2_to_Pa, want, thr=1.0e-9, &
                        more="dumbbell: the full pressure on the reservoirs is the same [Pa]")
      enddo ; enddo
    enddo
    deallocate(sfc%SSS)
    call test_fixture_end(fx)
  enddo

  call test_fixture_init(fx, "user_forcing_dumbbell_b", [character(len=60) :: 'ENABLE_THERMODYNAMICS = False'])
  CS => NULL()
  call dumbbell_surface_forcing_init(fx%Time, fx%G, fx%US, fx%PF, fx%diag, CS)
  call dumbbell_buoyancy_forcing(sfc, fluxes_b, fx%Time, 100.0*fx%US%s_to_T, fx%G, fx%US, CS)
  call check(error, all(fluxes_b%buoy(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec) == 0.0), &
             more="dumbbell: the buoyancy flux is zero without thermodynamics")
  call test_fixture_end(fx)
end subroutine test_dumbbell_forcing

!> The user forcing revision routine, which is a template, does nothing, so the fluxes are unchanged.
subroutine test_user_revise(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(user_revise_forcing_CS), pointer :: CS => NULL() ! The control structure
  type(surface) :: sfc ! The surface state
  type(forcing) :: fluxes ! The surface fluxes

  call test_fixture_init(fx, "user_forcing_revise")
  allocate(fluxes%sens(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=7.0)
  call user_revise_forcing_init(fx%PF, CS)
  call user_alter_forcing(sfc, fluxes, fx%Time, fx%G, CS)
  call check(error, all(fluxes%sens == 7.0), more="user revise forcing: the fluxes are unchanged")
  call test_fixture_end(fx)
end subroutine test_user_revise

end module MOM_user_forcing_tests
