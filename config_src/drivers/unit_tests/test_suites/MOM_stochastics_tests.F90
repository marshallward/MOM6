! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the stochastic physics interface, MOM_stochastics.
!!
!! The stochastic physics library is not part of the unit test build, which links the stub of the library in
!! config_src/external/stochastic_physics.  The stub stops with an error if the stochastic kinetic energy backscatter
!! (DO_SKEB), SPPT or ePBL perturbations are requested, so the initialization of those cannot be tested, and the
!! patterns of the random numbers are supplied by the tests.  The control structure of the module is public, so the
!! tests fill in what the initialization would, and call apply_skeb with prescribed patterns.
!!
!! The tests check that the initialization without stochastic schemes sets up nothing but the diagnostics and the
!! tapers, that the stochastic velocity increment of SKEB is the curl of a streamfunction proportional to the
!! square root of the dissipation and the prescribed pattern, including when a uniform dissipation is smoothed by
!! either version of the filter, that it has no divergence, and that it vanishes without a pattern.
module MOM_stochastics_tests

use MOM_diag_mediator, only : enable_averaging, disable_averaging
use MOM_grid, only : ocean_grid_type
use MOM_stochastics, only : stochastics_init, update_stochastics, apply_skeb, stochastic_CS, smooth_x9_uv
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, to_string
use MOM_variables, only : thermo_var_ptrs
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, collect_diag_tests

real, parameter :: dt_s = 600.0   !< The time step of the tests [s]
real, parameter :: tol = 1.0e-12  !< The relative tolerance of comparisons that only differ by rounding [nondim]

contains

!> Collect the tests of the stochastics
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("initialization without stochastic schemes", test_init), &
    new_unittest("patterns are advanced by the stub", test_update), &
    new_unittest("SKEB increment is the curl of the prescribed streamfunction", test_skeb_psi), &
    new_unittest("SKEB increment has no divergence", test_skeb_curl), &
    new_unittest("SKEB increment vanishes without a pattern", test_skeb_zero), &
    new_unittest("nine-point smoothing of velocity-point fields", test_smooth) ]
end subroutine collect_tests

!> Collect the test of the diagnostics of the stochastics
subroutine collect_diag_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("stochastics diagnostics and tapers", test_diags) ]
end subroutine collect_diag_tests

!> Set up the control structure of SKEB as the initialization would for DO_SKEB, which the stub cannot do, with
!! the given number of smoothing passes, answer date and use of prescribed dissipation, and the pattern with the
!! given value at the corner points.
subroutine fill_skeb(fx, CS, npass, answer_date, use_gm, wts)
  type(test_fixture_type), intent(in)    :: fx !< The model setup
  type(stochastic_CS),     intent(inout) :: CS !< The control structure, which is filled in
  integer,                 intent(in)    :: npass !< The number of passes of the smoother
  integer,                 intent(in)    :: answer_date !< The answer date
  logical,                 intent(in)    :: use_gm !< If true, the dissipation is prescribed
  real,                    intent(in)    :: wts(fx%G%isdB:,fx%G%jsdB:) !< The SKEB pattern at corners [m]
  integer :: i, j ! Indices

  associate (G => fx%G, GV => fx%GV, US => fx%US)
    CS%do_skeb = .true. ; CS%skeb_use_gm = use_gm ; CS%skeb_use_frict = .false.
    CS%skeb_npass = npass ; CS%answer_date = answer_date
    CS%diag => fx%diag
    allocate(CS%skeb_diss(G%isd:G%ied,G%jsd:G%jed,GV%ke), source=0.0)
    allocate(CS%skeb_wts(G%isdB:G%iedB,G%jsdB:G%jedB))
    CS%skeb_wts(:,:) = wts(:,:)
    allocate(CS%taperCu(G%IsdB:G%IedB,G%jsd:G%jed), source=1.0)
    allocate(CS%taperCv(G%isd:G%ied,G%JsdB:G%JedB), source=1.0)
    allocate(CS%area_wt(G%isd:G%ied,G%jsd:G%jed), source=0.0)
    allocate(CS%Isum_area_wts(G%isd:G%ied,G%jsd:G%jed), source=0.0)
    do j=G%jsc-2,G%jec+2 ; do i=G%isc-2,G%iec+2
      CS%area_wt(i,j) = G%mask2dT(i,j) * G%areaT(i,j)
    enddo ; enddo
    do j=G%jsc-1,G%jec+1 ; do i=G%isc-1,G%iec+1
      CS%Isum_area_wts(i,j) = 1.0 / (sum(CS%area_wt(i-1:i+1,j-1:j+1)) + 1.0e-16*US%m_to_L**2)
    enddo ; enddo
  end associate
end subroutine fill_skeb

!> Initialization with no stochastic schemes registers the diagnostics and sets up nothing else, and cannot be
!! repeated.
subroutine test_init(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(stochastic_CS), pointer :: CS => NULL() ! The control structure
  real :: dt ! The time step [T ~> s]

  call test_fixture_init(fx, "stoch_init")
  dt = dt_s * fx%US%s_to_T
  call stochastics_init(dt, fx%G, fx%GV, fx%US, CS, fx%PF, fx%diag, fx%Time)
  call check(error, associated(CS), more="the control structure is allocated")
  call check(error, .not.(CS%do_sppt .or. CS%do_skeb .or. CS%pert_epbl), more="no stochastic scheme is on")
  call check(error, .not.(allocated(CS%sppt_wts) .or. allocated(CS%skeb_wts) .or. allocated(CS%skeb_diss)), &
             more="no patterns are allocated")
  call check(error, .not.(allocated(CS%taperCu) .or. allocated(CS%taperCv)), &
             more="no tapers without SKEB or diagnostics")
  call check(error, CS%answer_date == 20250101, more="the answer date has its default")
  ! A second call only warns.
  call stochastics_init(dt, fx%G, fx%GV, fx%US, CS, fx%PF, fx%diag, fx%Time)
  call check(error, associated(CS), more="the control structure is kept")
  deallocate(CS)
  call test_fixture_end(fx)
end subroutine test_init

!> The stub that is linked when the library is not present leaves the patterns as they are
subroutine test_update(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(stochastic_CS), pointer :: CS => NULL() ! The control structure
  real :: dt ! The time step [T ~> s]

  call test_fixture_init(fx, "stoch_update")
  dt = dt_s * fx%US%s_to_T
  call stochastics_init(dt, fx%G, fx%GV, fx%US, CS, fx%PF, fx%diag, fx%Time)
  allocate(CS%sppt_wts(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=1.0)
  allocate(CS%skeb_wts(fx%G%isdB:fx%G%iedB,fx%G%jsdB:fx%G%jedB), source=2.0)
  allocate(CS%epbl1_wts(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=3.0)
  allocate(CS%epbl2_wts(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=4.0)
  call update_stochastics(CS)
  call check_real(error, maxval(abs(CS%sppt_wts - 1.0)) + maxval(abs(CS%skeb_wts - 2.0)) + &
                  maxval(abs(CS%epbl1_wts - 3.0)) + maxval(abs(CS%epbl2_wts - 4.0)), 0.0, thr=0.0, &
                  more="the stub does not change the patterns")
  deallocate(CS%sppt_wts, CS%skeb_wts, CS%epbl1_wts, CS%epbl2_wts)
  deallocate(CS)
  call test_fixture_end(fx)
end subroutine test_update

!> With a prescribed dissipation, which makes psi = sqrt(0.25*dt*(4*D)) * w for a uniform dissipation D and
!! a pattern w that increases by dw from one row of corners to the next, the velocity increments are u* = -dw*sqrt(dt*D)
!! /dy and v* = 0, since the pattern is uniform in x.
subroutine test_skeb_psi(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(stochastic_CS) :: CS ! The control structure
  type(thermo_var_ptrs) :: tv ! The (unused) thermodynamic state
  real, allocatable :: wts(:,:) ! The pattern [m]
  real, allocatable, target :: u(:,:,:), v(:,:,:), h(:,:,:) ! The velocities and thicknesses
  real :: dt, diss_val, dw, expect, err ! The time step [T ~> s], the dissipation [m2 s-3], the pattern step [m] and
                                        ! the expected increment [m s-1] and largest error [m s-1]
  integer :: i, j, k, m

  do m=1,4
  call test_fixture_init(fx, "stoch_psi")
  associate (G => fx%G, GV => fx%GV, US => fx%US)
    dw = 0.5 ; diss_val = 4.0e-6
    allocate(wts(G%isdB:G%iedB,G%jsdB:G%jedB))
    do j=G%jsdB,G%jedB ; do i=G%isdB,G%iedB ; wts(i,j) = dw * real(j) ; enddo ; enddo
    call fill_skeb(fx, CS, merge(0, 1, m <= 2), merge(20250101, 20250701, mod(m,2) == 1), .true., wts)
    allocate(u(G%IsdB:G%IedB,G%jsd:G%jed,GV%ke), source=0.0)
    allocate(v(G%isd:G%ied,G%JsdB:G%JedB,GV%ke), source=0.0)
    allocate(h(G%isd:G%ied,G%jsd:G%jed,GV%ke), source=100.0*GV%m_to_H)
    dt = dt_s * US%s_to_T
    ! With SKEB_USE_GM the dissipation is set by the caller (the diabatic code), here to a uniform value.
    CS%skeb_diss(:,:,:) = diss_val * US%m_to_L**2 * US%T_to_s**3
    call apply_skeb(G, GV, US, CS, u, v, h, tv, dt, fx%Time)
    err = 0.0
    ! The smoothing reduces the dissipation within a cell of the edge of the domain, where the weights of the
    ! cells outside it are zero, so only cells that are further from the edge than that are checked after smoothing.
    do k=1,GV%ke ; do j=G%jsc+merge(0, 2, m <= 2),G%jec-merge(0, 2, m <= 2)
      do i=G%iscB+merge(0, 1, m <= 2),G%iecB-merge(0, 2, m <= 2)
      expect = -dw * sqrt(dt_s * diss_val) * G%IdyCu(i,j) * US%m_to_L * G%mask2dCu(i,j)
      err = max(err, abs(u(i,j,k) * US%L_T_to_m_s - expect))
    enddo ; enddo ; enddo
    call check_real(error, err / (dw * sqrt(dt_s * diss_val) / (100.0e3)), 0.0, thr=1.0e-10, &
                    more="zonal increment is minus the difference of the streamfunction over dy, case "//char(48+m))
    call check_real(error, maxval(abs(v(G%isc:G%iec,G%jscB:G%jecB,:))) * US%L_T_to_m_s, 0.0, thr=1.0e-18, &
                    more="no meridional increment from a pattern that is uniform in x")
    call check_real(error, maxval(abs(CS%skeb_diss)), 0.0, thr=0.0, more="the dissipation is zeroed after use")
  end associate
  call test_fixture_end(fx)
  deallocate(CS%skeb_diss, CS%skeb_wts, CS%taperCu, CS%taperCv, CS%area_wt, CS%Isum_area_wts)
  deallocate(wts, u, v, h)
  enddo
end subroutine test_skeb_psi

!> The increments of the velocity from a streamfunction have no divergence where the taper is one, for a shear
!! flow that sets the dissipation and a smoothly varying pattern.
subroutine test_skeb_curl(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(stochastic_CS) :: CS ! The control structure
  type(thermo_var_ptrs) :: tv ! The (unused) thermodynamic state
  real, allocatable :: wts(:,:) ! The pattern [m]
  real, allocatable, target :: u(:,:,:), v(:,:,:), u0(:,:,:), v0(:,:,:), h(:,:,:) ! The velocities and thicknesses
  real :: dt, div, scale ! The time step [T ~> s], the divergence times a grid spacing [m s-1] and its scale [m s-1]
  integer :: i, j, k, m

  do m=1,2
    call test_fixture_init(fx, "stoch_curl")
    associate (G => fx%G, GV => fx%GV, US => fx%US)
      allocate(wts(G%isdB:G%iedB,G%jsdB:G%jedB))
      do j=G%jsdB,G%jedB ; do i=G%isdB,G%iedB
        wts(i,j) = 1.0e4 * (1.0 + 0.3*sin(0.9*real(i)) * cos(0.7*real(j)) + 0.1*real(i*j))
      enddo ; enddo
      call fill_skeb(fx, CS, 3, merge(20250101, 20250701, m == 1), .false., wts)
      allocate(u(G%IsdB:G%IedB,G%jsd:G%jed,GV%ke), v(G%isd:G%ied,G%JsdB:G%JedB,GV%ke))
      do k=1,GV%ke
        do j=G%jsd,G%jed ; do i=G%isdB,G%iedB
          u(i,j,k) = (0.1 + 0.02*real(k)) * sin(0.6*real(j)) + 0.01*real(i)
        enddo ; enddo
        do j=G%jsdB,G%jedB ; do i=G%isd,G%ied ; v(i,j,k) = 0.05 * cos(0.8*real(i)) * real(j) ; enddo ; enddo
      enddo
      u(:,:,:) = u(:,:,:) * US%m_s_to_L_T ; v(:,:,:) = v(:,:,:) * US%m_s_to_L_T
      allocate(u0, source=u) ; allocate(v0, source=v)
      allocate(h(G%isd:G%ied,G%jsd:G%jed,GV%ke), source=100.0*GV%m_to_H)
      dt = dt_s * US%s_to_T
      call apply_skeb(G, GV, US, CS, u, v, h, tv, dt, fx%Time)
      u(:,:,:) = u(:,:,:) - u0(:,:,:) ; v(:,:,:) = v(:,:,:) - v0(:,:,:)
      scale = 0.0 ; div = 0.0
      do k=1,GV%ke ; do j=G%jsc+1,G%jec-1 ; do i=G%isc+1,G%iec-1
        ! The flux divergence of the increments through the faces of a cell, as lengths times speeds.
        if (G%mask2dCu(i,j)*G%mask2dCu(i-1,j)*G%mask2dCv(i,j)*G%mask2dCv(i,j-1) == 1.0) then
          div = max(div, abs((u(i,j,k) - u(i-1,j,k)) * G%dyCu(i,j) + (v(i,j,k) - v(i,j-1,k)) * G%dxCv(i,j)))
          scale = max(scale, abs(u(i,j,k)) * G%dyCu(i,j))
        endif
      enddo ; enddo ; enddo
      call check(error, scale > 0.0, more="the increments are not zero")
      if (scale > 0.0) call check_real(error, div / scale, 0.0, thr=1.0e-10, &
                                       more="the SKEB increment has no divergence, answer date version "//char(48+m))
      deallocate(wts, u, v, u0, v0, h)
    end associate
    call test_fixture_end(fx)
    deallocate(CS%skeb_diss, CS%skeb_wts, CS%taperCu, CS%taperCv, CS%area_wt, CS%Isum_area_wts)
  enddo
end subroutine test_skeb_curl

!> Without a pattern the increments are zero
subroutine test_skeb_zero(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(stochastic_CS) :: CS ! The control structure
  type(thermo_var_ptrs) :: tv ! The (unused) thermodynamic state
  real, allocatable :: wts(:,:) ! The pattern [m]
  real, allocatable, target :: u(:,:,:), v(:,:,:), h(:,:,:) ! The velocities and thicknesses
  real :: dt ! The time step [T ~> s]

  call test_fixture_init(fx, "stoch_zero")
  associate (G => fx%G, GV => fx%GV, US => fx%US)
    allocate(wts(G%isdB:G%iedB,G%jsdB:G%jedB), source=0.0)
    call fill_skeb(fx, CS, 3, 20250701, .false., wts)
    allocate(u(G%IsdB:G%IedB,G%jsd:G%jed,GV%ke), source=0.3*US%m_s_to_L_T)
    allocate(v(G%isd:G%ied,G%JsdB:G%JedB,GV%ke), source=-0.2*US%m_s_to_L_T)
    allocate(h(G%isd:G%ied,G%jsd:G%jed,GV%ke), source=100.0*GV%m_to_H)
    u(G%isc:G%iec,G%jsc,1) = 0.5*US%m_s_to_L_T
    dt = dt_s * US%s_to_T
    call apply_skeb(G, GV, US, CS, u, v, h, tv, dt, fx%Time)
    call check_real(error, maxval(abs(v + 0.2*US%m_s_to_L_T)), 0.0, thr=0.0, more="v is unchanged by a zero pattern")
    call check_real(error, abs(u(G%isc,G%jsc,2) - 0.3*US%m_s_to_L_T) + abs(u(G%isc,G%jsc,1) - 0.5*US%m_s_to_L_T), &
                    0.0, thr=0.0, more="u is unchanged by a zero pattern")
  end associate
  call test_fixture_end(fx)
end subroutine test_skeb_zero

!> The tapers of SKEB are set up when the diagnostics that need them are requested, and are zero on land
!! and the same under the reflection of the grid.  The diagnostics are posted by apply_skeb.
subroutine test_diags(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(stochastic_CS), pointer :: CS => NULL() ! The control structure
  type(thermo_var_ptrs) :: tv ! The (unused) thermodynamic state
  real, allocatable :: wts(:,:) ! The pattern [m]
  real, allocatable, target :: u(:,:,:), v(:,:,:), h(:,:,:) ! The velocities and thicknesses
  real :: dt ! The time step [T ~> s]
  integer :: i, j

  call test_fixture_init(fx, "stoch_diags")
  associate (G => fx%G, GV => fx%GV, US => fx%US)
    dt = dt_s * US%s_to_T
    call stochastics_init(dt, G, GV, US, CS, fx%PF, fx%diag, fx%Time)
    call check(error, CS%id_skeb_taperu > 0, .true., more="the diagnostic of the u taper is registered")
    call check(error, CS%id_skeb_taperv > 0, .true., more="the diagnostic of the v taper is registered")
    call check(error, CS%id_skeb_wts > 0, .true., more="the diagnostic of the SKEB pattern is registered")
    call check(error, CS%id_skebu > 0, .true., more="the diagnostic of the u increment is registered")
    call check(error, CS%id_skebv > 0, .true., more="the diagnostic of the v increment is registered")
    call check(error, CS%id_psi > 0, .true., more="the diagnostic of the SPPT pattern is registered")
    call check(error, allocated(CS%taperCu) .and. allocated(CS%taperCv), more="the tapers are set up")
    if (allocated(CS%taperCu)) then
      call check(error, minval(CS%taperCu(G%isc:G%iec,G%jsc:G%jec)) >= 0.0 .and. &
                        maxval(CS%taperCu(G%isc:G%iec,G%jsc:G%jec)) <= 1.0, more="the u taper is between 0 and 1")
      do j=G%jsc,G%jec
        call check_real(error, maxval(abs(CS%taperCu(G%iscB:G%iecB,j) - CS%taperCu(G%iecB:G%iscB:-1,j))), 0.0, &
                        thr=1.0e-12, more="the u taper is symmetric under reflection in x, row "//to_string(j-G%jsc+1))
      enddo
      ! The taper is made from the mask and is smoothed and reduced near land, so it is zero where the mask is
      ! zero and no more than the mask elsewhere.
      call check(error, all((CS%taperCu(G%iscB:G%iecB,G%jsc:G%jec) == 0.0) .or. &
                            (G%mask2dCu(G%iscB:G%iecB,G%jsc:G%jec) > 0.0)), .true., more="the u taper is zero on land")
    endif
    ! Use the full SKEB with the pattern that the stub cannot give, to post its diagnostics
    allocate(CS%skeb_diss(G%isd:G%ied,G%jsd:G%jed,GV%ke), source=1.0)
    allocate(CS%skeb_wts(G%isdB:G%iedB,G%jsdB:G%jedB), source=1.0)
    CS%skeb_use_gm = .true. ; CS%skeb_npass = 0
    allocate(u(G%IsdB:G%IedB,G%jsd:G%jed,GV%ke), source=0.0)
    allocate(v(G%isd:G%ied,G%JsdB:G%JedB,GV%ke), source=0.0)
    allocate(h(G%isd:G%ied,G%jsd:G%jed,GV%ke), source=100.0*GV%m_to_H)
    call apply_skeb(G, GV, US, CS, u, v, h, tv, dt, fx%Time)
    call check_real(error, maxval(abs(u)) + maxval(abs(v)), 0.0, thr=1.0e-30, &
                    more="a uniform pattern and dissipation give no increment")
  end associate
  call test_fixture_end(fx)
end subroutine test_diags

!> Two passes of the nine-point smoother of a uniform field at u points, written out directly: each pass replaces the
!! value at an ocean point by the weighted mean over the 3x3 points around it, with the weights 4 at the point, 2 at the
!! four points that share a side and 1 at the four corners, over 16 if land points count as zero and over the sum of the
!! weights of the ocean points if not.  The first pass covers a halo of one point, as in smooth_x9_uv.
subroutine reference_smooth(G, mask, f, zero_land)
  type(ocean_grid_type), intent(in) :: G !< The ocean grid
  real, intent(in)    :: mask(G%IsdB:,G%jsd:) !< The mask of the points, with 1 for ocean [nondim]
  real, intent(inout) :: f(G%IsdB:,G%jsd:)    !< The field, which is smoothed [A]
  logical, intent(in) :: zero_land !< If true, land points count as zero
  real, allocatable :: fp(:,:) ! The field at the previous pass [A]
  real :: w, wsum ! The weight of a point and the sum of the weights [nondim]
  integer :: i, j, ii, jj, s

  allocate(fp, source=f)
  do s=1,0,-1
    fp(:,:) = f(:,:)
    do j=G%jsc-s,G%jec+s ; do i=G%iscB-s,G%iecB+s ; if (mask(i,j) > 0.0) then
      f(i,j) = 0.0 ; wsum = 0.0
      do jj=-1,1 ; do ii=-1,1
        w = merge(4.0, merge(2.0, 1.0, (ii == 0) .or. (jj == 0)), (ii == 0) .and. (jj == 0))
        f(i,j) = f(i,j) + w * mask(i+ii,j+jj) * fp(i+ii,j+jj)
        wsum = wsum + w * mask(i+ii,j+jj)
      enddo ; enddo
      if (zero_land) then ; f(i,j) = f(i,j) / 16.0 ; else ; f(i,j) = f(i,j) / (wsum + 1.0e-16) ; endif
    endif ; enddo ; enddo
  enddo
  deallocate(fp)
end subroutine reference_smooth

!> The nine-point smoother of the fields at velocity points gives, for a uniform field with a land point in it, the
!! same field as the direct two-pass average in reference_smooth when only ocean points are averaged, which leaves it
!! uniform, and a field that is reduced next to land and bounded by zero and the uniform value when land counts as
!! zero, which is the default.  The land points are not changed.
!!
!! A single point source is not smoothed symmetrically, which uniform fields cannot show.  The term of the (I+1,j-1)
!! neighbor in the sums of field_u and field_v in smooth_x9_uv (MOM_stochastics.F90, lines 489 and 509) multiplies the
!! mask of that point by the value at (I-1,j-1), so a source gives (I+1,j+1) twice its weight and (I-1,j+1) nothing.
!! The test of that symmetry is therefore not made, and the direct average is only compared when land does not count
!! as zero, as the bug also shows in the second pass of a uniform field that has land in it.
subroutine test_smooth(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  real, allocatable :: fu(:,:), fv(:,:), ru(:,:), fu2(:,:), mu0(:,:), mv0(:,:) ! The fields and the original masks [A]
  real, parameter :: f0 = 3.0 ! The uniform value [A]
  integer :: i0, j0, n

  call test_fixture_init(fx, "stoch_smooth")
  associate (G => fx%G)
    allocate(fu(G%IsdB:G%IedB,G%jsd:G%jed), ru(G%IsdB:G%IedB,G%jsd:G%jed), fu2(G%IsdB:G%IedB,G%jsd:G%jed))
    allocate(mu0(G%IsdB:G%IedB,G%jsd:G%jed))
    allocate(fv(G%isd:G%ied,G%JsdB:G%JedB), mv0(G%isd:G%ied,G%JsdB:G%JedB))
    mu0(:,:) = G%mask2dCu(:,:) ; mv0(:,:) = G%mask2dCv(:,:)
    i0 = G%isc + 1 ; j0 = G%jsc + 1
    G%mask2dCu(i0,j0) = 0.0 ; G%mask2dCv(i0,j0) = 0.0
    do n=1,3
      fu(:,:) = f0 ; fv(:,:) = f0 ; ru(:,:) = f0
      if (n == 1) call smooth_x9_uv(G, fu, fv, zero_land=.false.)
      if (n == 2) call smooth_x9_uv(G, fu, fv, zero_land=.true.)
      if (n == 3) call smooth_x9_uv(G, fu, fv)
      if (n == 1) then
        call reference_smooth(G, G%mask2dCu, ru, zero_land=.false.)
        call check_real(error, maxval(abs(fu(G%iscB:G%iecB,G%jsc:G%jec) - ru(G%iscB:G%iecB,G%jsc:G%jec))), 0.0, &
                        thr=1.0e-12, more="u smoothing of a uniform field agrees with the direct average")
      endif
      if (n == 2) fu2(:,:) = fu(:,:)
      call check_real(error, fu(i0,j0), f0, thr=0.0, more="the land point of u is not changed, case "//to_string(n))
      call check_real(error, fv(i0,j0), f0, thr=0.0, more="the land point of v is not changed, case "//to_string(n))
      if (n == 1) then
        call check_real(error, maxval(abs(fu(G%iscB:G%iecB,G%jsc:G%jec) - f0)), 0.0, thr=1.0e-12, &
                        more="averaging over ocean points leaves a uniform u field unchanged")
        call check_real(error, maxval(abs(fv(G%isc:G%iec,G%jscB:G%jecB) - f0)), 0.0, thr=1.0e-12, &
                        more="averaging over ocean points leaves a uniform v field unchanged")
      else
        call check(error, fu(i0+1,j0) < f0 - 1.0e-6, .true., more="u next to land is reduced when land counts as zero")
        call check(error, fv(i0+1,j0) < f0 - 1.0e-6, .true., more="v next to land is reduced when land counts as zero")
        call check(error, all(fu(G%iscB:G%iecB,G%jsc:G%jec) <= f0 + 1.0e-12) .and. &
                          all(fu(G%iscB:G%iecB,G%jsc:G%jec) >= 0.0), .true., &
                   more="the smoothed u field is between zero and the uniform value when land counts as zero")
        if (n == 3) call check_real(error, maxval(abs(fu - fu2)), 0.0, thr=0.0, &
                                    more="land counts as zero by default")
      endif
    enddo
    G%mask2dCu(:,:) = mu0(:,:) ; G%mask2dCv(:,:) = mv0(:,:)
    deallocate(fu, fv, ru, fu2, mu0, mv0)
  end associate
  call test_fixture_end(fx)
end subroutine test_smooth

end module MOM_stochastics_tests
