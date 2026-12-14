! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the porous barriers, MOM_porous_barriers.
!!
!! The open width fraction at an interface and the open area fraction of a layer are checked at every velocity
!! point of the test grid against independent calculations.  Each velocity point is given one of five barrier
!! profiles (three that differ in the average depth of the face, which fix the shape of the three-parameter fit, one
!! that reaches above the sea surface, and one that is not porous), and the thicknesses vary from point to point.
!! The reference width follows the closed forms of the fit in terms of the exponent p = (Davg - Dmin) / (Dmax - Davg),
!! and the reference area is a numerical integral of that width over the part of the face that is below the interface.
!! The tests cover the three vintages of the calculation (before 20220806, to 20261231, and after), the four ways of
!! finding the interface height at the velocity points, the bug in the widths of the open layers, and the depth above
!! which the barriers are not applied.
module MOM_porous_barriers_tests

use MOM_diag_mediator, only : enable_averaging, disable_averaging
use MOM_porous_barriers, only : porous_barrier_CS, porous_barriers_init, porous_widths_layer, porous_widths_interface
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, to_string
use MOM_variables, only : thermo_var_ptrs, porous_barrier_type
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, collect_diag_tests

integer, parameter :: ncase = 5 !< The number of barrier profiles
!> The bottom depth, the shallowest depth and the average depth of each profile [m], with negative values below the
!! sea surface.  The last profile is not porous.
real, parameter :: dmin_m(ncase) = [-1000.0, -1000.0, -1000.0, -1000.0, 0.0]
real, parameter :: dmax_m(ncase) = [ -400.0,  -400.0,  -400.0,   100.0, 0.0]
real, parameter :: davg_m(ncase) = [ -800.0,  -700.0,  -500.0,  -400.0, 0.0]
real, parameter :: unset = 5.0   !< The value that the open fractions are set to before the calls [nondim]
real, parameter :: tol = 1.0e-5  !< The tolerance for the fractions that are found by numerical integration [nondim]
integer, parameter :: ETA_MAX = 1, ETA_MIN = 2, ETA_ARITH = 3, ETA_HARM = 4 !< The ways to find interface heights

contains

!> Collect the tests of the porous barriers
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("widths before 20220806", test_old), &
    new_unittest("widths of the middle vintage with the bug", test_middle_bug), &
    new_unittest("widths of the middle vintage without the bug", test_middle), &
    new_unittest("widths of the newest vintage", test_new), &
    new_unittest("interface heights at velocity points", test_interp), &
    new_unittest("masking depth", test_mask), &
    new_unittest("checksums of the weights", test_debug) ]
end subroutine collect_tests

!> Collect the test of the diagnostics of the porous barriers
subroutine collect_diag_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("porous barrier diagnostics", test_diags) ]
end subroutine collect_diag_tests

!> The reference open width fraction at a height eta of a face with the given barrier heights, all in the same
!! units [nondim]
function width_ref(dmin, dmax, davg, eta) result(w)
  real, intent(in) :: dmin !< The deepest height of the face [Z ~> m]
  real, intent(in) :: dmax !< The shallowest height of the face [Z ~> m]
  real, intent(in) :: davg !< The average height of the face [Z ~> m]
  real, intent(in) :: eta  !< The height of the interface [Z ~> m]
  real :: w !< The open fraction of the width [nondim]
  real :: p, zeta ! The exponent of the fit and the fractional height [nondim]

  if (eta <= dmin) then
    w = 0.0
  elseif (eta > dmax) then
    w = 1.0
  else
    p = (davg - dmin) / (dmax - davg)
    zeta = (eta - dmin) / (dmax - dmin)
    if (p < 1.0) then
      w = zeta**p
    elseif (p == 1.0) then
      w = zeta
    else
      w = 1.0 - (1.0 - zeta)**(1.0 / p)
    endif
  endif
end function width_ref

!> The reference integral of the open width from the bottom of a face to a height eta, by the midpoint rule [Z ~> m]
function area_ref(dmin, dmax, davg, eta) result(area)
  real, intent(in) :: dmin !< The deepest height of the face [Z ~> m]
  real, intent(in) :: dmax !< The shallowest height of the face [Z ~> m]
  real, intent(in) :: davg !< The average height of the face [Z ~> m]
  real, intent(in) :: eta  !< The height of the interface [Z ~> m]
  real :: area !< The open area per unit width of the face below eta [Z ~> m]
  integer, parameter :: n = 20000 ! The number of intervals
  real :: top, dz ! The top of the integral and the size of an interval [Z ~> m]
  integer :: m

  area = 0.0
  if (eta <= dmin) return
  top = min(eta, dmax)
  dz = (top - dmin) / real(n)
  do m=1,n
    area = area + dz * width_ref(dmin, dmax, davg, dmin + (real(m) - 0.5) * dz)
  enddo
  if (eta > dmax) area = area + (eta - dmax)
end function area_ref

!> The reference interface height at a velocity point from the heights in the two cells next to it [Z ~> m]
function eta_ref(e1, e2, interp, dz_neglect) result(e)
  real,    intent(in) :: e1 !< The interface height in the first cell [Z ~> m]
  real,    intent(in) :: e2 !< The interface height in the second cell [Z ~> m]
  integer, intent(in) :: interp !< The way to combine them
  real,    intent(in) :: dz_neglect !< A negligible height [Z ~> m]
  real :: e !< The interface height at the velocity point [Z ~> m]

  select case (interp)
    case (ETA_MAX) ; e = max(e1, e2)
    case (ETA_MIN) ; e = min(e1, e2)
    case (ETA_ARITH) ; e = 0.5 * (e1 + e2)
    case default ; e = 2.0 * (e1 * e2) / (e1 + e2 + dz_neglect)
  end select
end function eta_ref

!> The thickness of a layer in a cell [m], which differs from cell to cell
function thickness_m(i, j, k) result(h)
  integer, intent(in) :: i !< The i-index of the cell
  integer, intent(in) :: j !< The j-index of the cell
  integer, intent(in) :: k !< The layer
  real :: h !< The thickness [m]

  h = 140.0 + 20.0 * real(modulo(i, 5)) + 10.0 * real(modulo(j, 3)) + 5.0 * real(k)
end function thickness_m

!> The profile of the face at a velocity point, which depends on its indices
function case_of(i, j) result(c)
  integer, intent(in) :: i !< The i-index of the point
  integer, intent(in) :: j !< The j-index of the point
  integer :: c !< The profile of the barrier, from 1 to ncase

  c = modulo(i + 2*j, ncase) + 1
end function case_of

!> Set the barrier depths of the grid, and return the old ones
subroutine set_barriers(G, US, old)
  use MOM_grid, only : ocean_grid_type
  use MOM_unit_scaling, only : unit_scale_type
  type(ocean_grid_type), intent(inout) :: G  !< The grid
  type(unit_scale_type), intent(in)    :: US !< The unit scaling
  real, allocatable,     intent(inout) :: old(:,:,:) !< The depths of the barriers that were in the grid [Z ~> m]
  integer :: i, j, c

  if (.not.allocated(old)) then
    allocate(old(size(G%porous_DminU,1)+size(G%porous_DminV,1), size(G%porous_DminU,2)+size(G%porous_DminV,2), 6))
    old(:,:,:) = 0.0
    old(1:size(G%porous_DminU,1),1:size(G%porous_DminU,2),1) = G%porous_DminU(:,:)
    old(1:size(G%porous_DminU,1),1:size(G%porous_DminU,2),2) = G%porous_DmaxU(:,:)
    old(1:size(G%porous_DminU,1),1:size(G%porous_DminU,2),3) = G%porous_DavgU(:,:)
    old(1:size(G%porous_DminV,1),1:size(G%porous_DminV,2),4) = G%porous_DminV(:,:)
    old(1:size(G%porous_DminV,1),1:size(G%porous_DminV,2),5) = G%porous_DmaxV(:,:)
    old(1:size(G%porous_DminV,1),1:size(G%porous_DminV,2),6) = G%porous_DavgV(:,:)
  endif
  do j=G%jsd,G%jed ; do i=G%IsdB,G%IedB
    c = case_of(i, j)
    G%porous_DminU(i,j) = dmin_m(c) * US%m_to_Z ; G%porous_DmaxU(i,j) = dmax_m(c) * US%m_to_Z
    G%porous_DavgU(i,j) = davg_m(c) * US%m_to_Z
  enddo ; enddo
  do J=G%JsdB,G%JedB ; do i=G%isd,G%ied
    c = case_of(i+1, J)
    G%porous_DminV(i,J) = dmin_m(c) * US%m_to_Z ; G%porous_DmaxV(i,J) = dmax_m(c) * US%m_to_Z
    G%porous_DavgV(i,J) = davg_m(c) * US%m_to_Z
  enddo ; enddo
end subroutine set_barriers

!> Give the barrier depths back to the grid
subroutine restore_barriers(G, old)
  use MOM_grid, only : ocean_grid_type
  type(ocean_grid_type), intent(inout) :: G  !< The grid
  real, allocatable,     intent(inout) :: old(:,:,:) !< The depths of the barriers to put back [Z ~> m]

  G%porous_DminU(:,:) = old(1:size(G%porous_DminU,1),1:size(G%porous_DminU,2),1)
  G%porous_DmaxU(:,:) = old(1:size(G%porous_DminU,1),1:size(G%porous_DminU,2),2)
  G%porous_DavgU(:,:) = old(1:size(G%porous_DminU,1),1:size(G%porous_DminU,2),3)
  G%porous_DminV(:,:) = old(1:size(G%porous_DminV,1),1:size(G%porous_DminV,2),4)
  G%porous_DmaxV(:,:) = old(1:size(G%porous_DminV,1),1:size(G%porous_DminV,2),5)
  G%porous_DavgV(:,:) = old(1:size(G%porous_DminV,1),1:size(G%porous_DminV,2),6)
  deallocate(old)
end subroutine restore_barriers

!> Call the porous barriers with the given options, and check the open fractions of the layers and the open widths
!! of the interfaces at every velocity point against the references.
subroutine run_case(error, name, answer_date, interp, bug, mask_m, debug, do_diags, hfac)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  character(len=*), intent(in) :: name !< A name for the case
  integer, intent(in) :: answer_date !< The answer date of the weights
  integer, intent(in) :: interp !< How the interface heights at velocity points are found
  logical, intent(in) :: bug !< The value of PORBAR_INTERFACE_BUG
  real,    intent(in) :: mask_m !< The depth above which the barriers are not applied [m]
  logical, intent(in), optional :: debug !< If present and true, switch on the checksums
  logical, intent(in), optional :: do_diags !< If present and true, post the diagnostics too
  real,    intent(in), optional :: hfac !< A factor that reduces the thicknesses, which keeps every interface below
                                        !! the sea surface [nondim]

  type(test_fixture_type) :: fx ! The test fixture
  type(porous_barrier_CS) :: CS ! The control structure
  type(porous_barrier_type) :: pbv ! The open fractions
  type(thermo_var_ptrs) :: tv ! The (unused) thermodynamic state
  real, allocatable :: old(:,:,:) ! The barriers that were in the grid [Z ~> m]
  real, allocatable :: h(:,:,:) ! The layer thicknesses [H ~> m]
  real, allocatable :: eta(:,:,:) ! The interface heights in cells [Z ~> m]
  real :: etaf(6) ! The interface heights at a velocity point [Z ~> m]
  real :: dmask, dmn, dmx, dav, expect, err_a, err_w, err_unset, a_lo, a_hi, area_ex ! [Z ~> m] or [nondim]
  real :: dz_min ! The minimum thickness [Z ~> m]
  integer :: i, j, k, c, nk, n_part_a, n_part_w, uv, bad_a, bad_w
  real :: thick_fac ! The factor by which the thicknesses are multiplied [nondim]
  logical :: bug_on, call_diags
  character(len=200) :: params(5)
  character(len=20) :: interp_name(4) = [character(len=20) :: "MAX", "MIN", "ARITHMETIC", "HARMONIC"]

  params(1) = "PORBAR_ANSWER_DATE = "//to_string(answer_date)
  params(2) = "PORBAR_ETA_INTERP = """//trim(interp_name(interp))//""""
  params(3) = "PORBAR_INTERFACE_BUG = "//merge("True ", "False", bug)
  params(4) = "PORBAR_MASKING_DEPTH = "//to_string(mask_m)
  params(5) = "DEBUG = "//merge("True ", "False", present(debug))
  if (present(debug)) params(5) = "DEBUG = "//merge("True ", "False", debug)
  call_diags = .false. ; if (present(do_diags)) call_diags = do_diags
  thick_fac = 1.0 ; if (present(hfac)) thick_fac = hfac
  call test_fixture_init(fx, name, params)
  associate (G => fx%G, GV => fx%GV, US => fx%US)
    nk = GV%ke
    call set_barriers(G, US, old)
    call porous_barriers_init(fx%Time, GV, US, fx%PF, fx%diag, CS)
    allocate(pbv%por_face_areaU(G%IsdB:G%IedB,G%jsd:G%jed,nk), source=unset)
    allocate(pbv%por_face_areaV(G%isd:G%ied,G%JsdB:G%JedB,nk), source=unset)
    allocate(pbv%por_layer_widthU(G%IsdB:G%IedB,G%jsd:G%jed,nk+1), source=unset)
    allocate(pbv%por_layer_widthV(G%isd:G%ied,G%JsdB:G%JedB,nk+1), source=unset)
    allocate(h(G%isd:G%ied,G%jsd:G%jed,nk), eta(G%isd:G%ied,G%jsd:G%jed,nk+1))
    do k=1,nk ; do j=G%jsd,G%jed ; do i=G%isd,G%ied
      h(i,j,k) = (thick_fac * thickness_m(i, j, k)) * GV%m_to_H
    enddo ; enddo ; enddo
    do j=G%jsd,G%jed ; do i=G%isd,G%ied
      eta(i,j,nk+1) = -G%bathyT(i,j)
      do k=nk,1,-1 ; eta(i,j,k) = eta(i,j,k+1) + h(i,j,k) * GV%H_to_Z ; enddo
    enddo ; enddo

    if (call_diags) call enable_averaging(1.0, fx%Time, fx%diag)
    call porous_widths_layer(h, tv, G, GV, US, pbv, CS)
    call porous_widths_interface(h, tv, G, GV, US, pbv, CS)
    if (call_diags) call disable_averaging(fx%diag)

    dmask = 0.0 ; if (answer_date >= 20220806) dmask = -mask_m * US%m_to_Z
    bug_on = (bug .and. (answer_date >= 20220806) .and. (answer_date <= 20261231))
    dz_min = GV%Angstrom_Z
    n_part_a = 0 ; n_part_w = 0 ; err_a = 0.0 ; err_w = 0.0 ; err_unset = 0.0 ; bad_a = 0 ; bad_w = 0
    do uv=1,2
      if (uv == 1) then
        do j=G%jsc,G%jec ; do i=G%IscB,G%IecB
          call check_point(G%porous_DminU(i,j), G%porous_DmaxU(i,j), G%porous_DavgU(i,j), &
                           pbv%por_face_areaU(i,j,:), pbv%por_layer_widthU(i,j,:), &
                           eta(i,j,:), eta(i+1,j,:))
        enddo ; enddo
      else
        do J=G%JscB,G%JecB ; do i=G%isc,G%iec
          call check_point(G%porous_DminV(i,J), G%porous_DmaxV(i,J), G%porous_DavgV(i,J), &
                           pbv%por_face_areaV(i,J,:), pbv%por_layer_widthV(i,J,:), &
                           eta(i,j,:), eta(i,j+1,:))
        enddo ; enddo
      endif
    enddo
    call check_real(error, err_a, 0.0, thr=tol, more=name//": the open area fractions of the layers agree with the "//&
                    "integral of the width, "//to_string(bad_a)//" points differ")
    call check_real(error, err_w, 0.0, thr=1.0e-10, more=name//": the open widths of the interfaces agree with "//&
                    "the fit, "//to_string(bad_w)//" points differ")
    call check_real(error, err_unset, 0.0, thr=0.0, more=name//": the weights of the points that are not "//&
                    "treated are as the answer date requires")
    call check(error, n_part_a > 10, more=name//": many layers are partly open, "//to_string(n_part_a))
    call check(error, n_part_w > 10, more=name//": many interfaces are partly open, "//to_string(n_part_w))
    call restore_barriers(G, old)
  end associate
  call test_fixture_end(fx)

contains

  !> Compare the results at one velocity point with the references
  subroutine check_point(dmn_u, dmx_u, dav_u, area_u, width_u, ea, eb)
    real, intent(in) :: dmn_u !< The deepest height of the face [Z ~> m]
    real, intent(in) :: dmx_u !< The shallowest height of the face [Z ~> m]
    real, intent(in) :: dav_u !< The average height of the face [Z ~> m]
    real, intent(in) :: area_u(:) !< The open area fractions of the layers [nondim]
    real, intent(in) :: width_u(:) !< The open widths at the interfaces [nondim]
    real, intent(in) :: ea(:) !< The interface heights in the first cell [Z ~> m]
    real, intent(in) :: eb(:) !< The interface heights in the second cell [Z ~> m]
    real :: ex, th ! The expected value and layer thickness [nondim] or [Z ~> m]
    real :: ef(6) ! The interface heights at the point [Z ~> m]
    integer :: kk
    logical :: porous, open_col
    logical :: skip(6) ! If true, the harmonic mean is too sensitive to rounding to be compared

    do kk=1,nk+1
      ef(kk) = eta_ref(ea(kk), eb(kk), interp, fx%GV%dZ_subroundoff)
      ! The harmonic mean is not well conditioned where the two heights nearly cancel, and the column on the other
      ! side of a wall (a halo point with no depth) has heights that are above the sea surface.
      skip(kk) = ((interp == ETA_HARM) .and. ((abs(ea(kk) + eb(kk)) < 5.0 * fx%US%m_to_Z) .or. &
                                              (ea(nk+1) * eb(nk+1) <= 0.0)))
    enddo
    porous = (dav_u < dmask)
    open_col = bug_on .and. (ef(1) > dmx_u)
    do kk=1,nk
      if (skip(kk) .or. skip(kk+1)) then
        cycle
      elseif (porous) then
        th = ef(kk) - ef(kk+1)
        if ((answer_date < 20220806) .and. (th <= 0.0)) then
          ex = 0.0
        elseif ((answer_date >= 20220806) .and. (th - dz_min <= 0.0)) then
          ex = 0.0
        else
          ex = (area_ref(dmn_u, dmx_u, dav_u, ef(kk)) - area_ref(dmn_u, dmx_u, dav_u, ef(kk+1))) / th
          if (answer_date >= 20220806) ex = min(1.0, ex)
        endif
        if ((ex > 0.01) .and. (ex < 0.99)) n_part_a = n_part_a + 1
        if (abs(area_u(kk) - ex) > tol) bad_a = bad_a + 1
        err_a = max(err_a, abs(area_u(kk) - ex))
      elseif (answer_date >= 20220806) then
        err_a = max(err_a, abs(area_u(kk) - 1.0))
      else
        err_unset = max(err_unset, abs(area_u(kk) - unset))
      endif
    enddo
    do kk=1,nk+1
      if (skip(kk)) then
        cycle
      elseif (porous) then
        ex = width_ref(dmn_u, dmx_u, dav_u, ef(kk))
        if (open_col) ex = 1.0
        if ((ex > 0.01) .and. (ex < 0.99)) n_part_w = n_part_w + 1
        if (abs(width_u(kk) - ex) > 1.0e-10) bad_w = bad_w + 1
        err_w = max(err_w, abs(width_u(kk) - ex))
      elseif (answer_date >= 20220806) then
        err_w = max(err_w, abs(width_u(kk) - 1.0))
      else
        err_unset = max(err_unset, abs(width_u(kk) - unset))
      endif
    enddo
  end subroutine check_point
end subroutine run_case

!> The oldest vintage, which applies the barriers everywhere with no limit of 1 on the open area
subroutine test_old(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call run_case(error, "old", 20210101, ETA_MAX, .true., 0.0)
end subroutine test_old

!> The middle vintage with the bug in the interface widths, which are open in the whole column if the surface is open
subroutine test_middle_bug(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call run_case(error, "middle with bug", 20230101, ETA_MAX, .true., 0.0)
end subroutine test_middle_bug

!> The middle vintage without the bug
subroutine test_middle(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call run_case(error, "middle", 20230101, ETA_MAX, .false., 0.0)
end subroutine test_middle

!> The newest vintage, which uses expressions with fewer divisions and gives the same values
subroutine test_new(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call run_case(error, "new", 20271231, ETA_MAX, .false., 0.0)
end subroutine test_new

!> The three other ways to find the interface heights at velocity points, in two vintages
subroutine test_interp(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call run_case(error, "interp MIN", 20230101, ETA_MIN, .false., 0.0, hfac=0.5)
  call run_case(error, "interp ARITHMETIC", 20230101, ETA_ARITH, .false., 0.0, hfac=0.5)
  call run_case(error, "interp HARMONIC", 20230101, ETA_HARM, .false., 0.0, hfac=0.5)
  call run_case(error, "interp MIN old", 20210101, ETA_MIN, .false., 0.0, hfac=0.5)
  call run_case(error, "interp ARITHMETIC new", 20271231, ETA_ARITH, .false., 0.0, hfac=0.5)
  call run_case(error, "interp HARMONIC new", 20271231, ETA_HARM, .false., 0.0, hfac=0.5)
end subroutine test_interp

!> Barriers on faces whose average depth is shallower than the masking depth are not applied
subroutine test_mask(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call run_case(error, "mask 600 m", 20230101, ETA_MAX, .false., 600.0)
  call run_case(error, "mask 450 m new", 20271231, ETA_MAX, .false., 450.0)
  ! Before 20220806 the masking depth is not used.
  call run_case(error, "mask 600 m old", 20210101, ETA_MAX, .false., 600.0)
end subroutine test_mask

!> The checksums that are written with DEBUG
subroutine test_debug(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call run_case(error, "debug", 20230101, ETA_MAX, .false., 0.0, debug=.true.)
end subroutine test_debug

!> The weights are as before when the diagnostics are requested and posted
subroutine test_diags(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call run_case(error, "diagnostics", 20230101, ETA_MAX, .false., 0.0, do_diags=.true.)
end subroutine test_diags

end module MOM_porous_barriers_tests
