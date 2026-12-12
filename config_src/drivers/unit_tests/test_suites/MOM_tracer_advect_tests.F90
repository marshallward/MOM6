! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the lateral advection of tracers by the flux-form PLM, PPM and PPM:H3 schemes.
!!
!! The tests run on the shared grid of the test fixture, which a driver sets to an 8 x 6 x 5 Cartesian grid with
!! 100 km cells and 4 halo points.  As in the model, the grid is periodic in x and has walls to the north and
!! south, so the tests set the meridional transports to zero on the walls.  The halos of the tracers are filled
!! by wrapping in x and by copying the nearest interior value in y.
!!
!! The transports are given as fractions of the volume of a layer in a grid cell, so the Courant number of a
!! transport is known, and the tests do not depend on the units of the model.  Expected values come from limiting
!! cases and exact properties of the schemes:
!!  - with no transport nothing changes, and a layer with no transport is not changed by the transport in the others;
!!  - a tracer that is uniform stays uniform, however the transports diverge, because the thickness that the
!!    tracer is advected with is reconstructed from the final thickness and the transports;
!!  - the flux form conserves the content of the tracer, which is the sum of its concentration times the volume,
!!    and the monotonic schemes make no new extrema at a Courant number of 0.5;
!!  - the slope limiter of PLM and the limiters of PPM and PPM:H3 turn a step into a first order upwind scheme, so
!!    a block of ones in a field of zeros is moved by an exact fraction of its edge cell, in either direction;
!!  - the PLM and PPM reconstructions are exact for a linear profile, so that profile moves without distortion;
!!  - transports of more than the volume of a cell take several iterations, and these are repeated by the caller
!!    when it limits the iterations, as the offline tracer transport does;
!!  - the diagnostic fluxes are those that give the change in the content of each cell.
module MOM_tracer_advect_tests

use MOM_open_boundary, only : ocean_OBC_type, OBC_DIRECTION_W, OBC_DIRECTION_S, segment_tracer_registry_type
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real
use MOM_tracer_advect_schemes, only : ADVECT_PLM, ADVECT_PPM, ADVECT_PPMH3
use MOM_tracer_advect, only : advect_tracer, tracer_advect_init, tracer_advect_end, tracer_advect_CS
use MOM_tracer_registry, only : tracer_registry_type, tracer_registry_init, register_tracer, tracer_registry_end
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

real, parameter :: pi = 4.0 * atan(1.0) !< The ratio of the circumference of a circle to its diameter [nondim]
real, parameter :: dt_s = 3000.0   !< The time step of the tests [s]
real, parameter :: h0_m = 200.0    !< The thickness of the layers [m]
integer, parameter :: n_scheme = 3 !< The number of advection schemes
character(len=8), parameter :: schemes(n_scheme) = [ character(len=8) :: 'PLM', 'PPM', 'PPM:H3' ] !< The schemes
integer, parameter :: scheme_id(n_scheme) = [ ADVECT_PLM, ADVECT_PPM, ADVECT_PPMH3 ] !< The integer codes of the schemes

!> The model state that a test uses
type :: adv_state
  type(tracer_registry_type), pointer :: Reg => NULL() !< The tracer registry
  type(tracer_advect_CS), pointer :: CS => NULL()      !< The advection control structure
  type(ocean_OBC_type), pointer :: OBC => NULL()       !< No open boundaries
  real, allocatable :: t1(:,:,:)    !< The first tracer [conc]
  real, allocatable :: t2(:,:,:)    !< The second tracer [conc]
  real, allocatable :: h(:,:,:)     !< The layer thicknesses after the transport [H ~> m or kg m-2]
  real, allocatable :: uh(:,:,:)    !< The zonal transports [H L2 ~> m3 or kg]
  real, allocatable :: vh(:,:,:)    !< The meridional transports [H L2 ~> m3 or kg]
  real, allocatable :: adx(:,:,:)   !< The zonal advective flux of the first tracer [conc H L2 T-1 ~> conc m3 s-1]
  real, allocatable :: ady(:,:,:)   !< The meridional advective flux of the first tracer [conc H L2 T-1 ~> conc m3 s-1]
  real, allocatable :: adx2(:,:)    !< The vertical sum of adx [conc H L2 T-1 ~> conc m3 s-1]
  real, allocatable :: ady2(:,:)    !< The vertical sum of ady [conc H L2 T-1 ~> conc m3 s-1]
  real, allocatable :: advxy(:,:,:) !< The convergence of the advective fluxes of the first tracer divided by the
                                    !! area [conc H T-1 ~> conc m s-1]
  real, allocatable :: adxr(:,:,:)  !< The zonal flux of the resolved flow [conc H L2 T-1 ~> conc m3 s-1]
  real, allocatable :: adyr(:,:,:)  !< The meridional flux of the resolved flow [conc H L2 T-1 ~> conc m3 s-1]
  real, allocatable :: adxp(:,:,:)  !< The zonal flux of the parameterized flow [conc H L2 T-1 ~> conc m3 s-1]
  real, allocatable :: adyp(:,:,:)  !< The meridional flux of the parameterized flow [conc H L2 T-1 ~> conc m3 s-1]
  real :: dt                        !< The time step [T ~> s]
  real :: vol                       !< The volume of a layer in a grid cell [H L2 ~> m3 or kg]
  integer :: ni                     !< The number of cells across the domain in x
  integer :: nj                     !< The number of cells across the domain in y
end type adv_state

contains

!> Collect the tests of the tracer advection
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("init, end and an empty registry", test_init_end), &
    new_unittest("no transport changes nothing", test_zero_transport), &
    new_unittest("uniform tracers stay uniform and content is conserved for divergent transports", test_uniform), &
    new_unittest("a step profile at a Courant number of 0.5 has no new extrema", test_monotone), &
    new_unittest("zonal transport of a block is first order upwind", test_upwind_x), &
    new_unittest("meridional transport of a block is first order upwind and stops at the walls", test_upwind_y), &
    new_unittest("a linear profile is transported exactly", test_linear), &
    new_unittest("transports of more than a cell volume take several iterations", test_subcycling), &
    new_unittest("limited iterations leave the remaining transport for another call", test_limited_iterations), &
    new_unittest("each tracer uses its own scheme", test_tracer_scheme), &
    new_unittest("expression forms, stencil option and halo option give the same results", test_variants), &
    new_unittest("diagnostic fluxes account for the change in content", test_diagnostic_fluxes), &
    new_unittest("resolved and parameterized flux diagnostics do not change the tracers", test_flux_types), &
    new_unittest("concentrations below the underflow concentration are set to zero", test_underflow), &
    new_unittest("no transport takes place out of a dry cell", test_dry_donor), &
    new_unittest("inflow through an open boundary carries the reservoir concentration", test_obc) ]
end subroutine collect_tests

! ----------------------------------------------------------------------------------------------------------------
!  Helpers
! ----------------------------------------------------------------------------------------------------------------

!> The i-index within the computational domain that a periodic i-index in the halo wraps to
integer function wrap_i(G_isc, ni, i)
  integer, intent(in) :: G_isc !< The first i-index of the computational domain
  integer, intent(in) :: ni    !< The number of points across the domain
  integer, intent(in) :: i     !< An i-index, possibly in the halo

  wrap_i = G_isc + modulo(i - G_isc, ni)
end function wrap_i

!> The j-index within the computational domain that is nearest to a j-index in the halo
integer function clamp_j(G_jsc, nj, j)
  integer, intent(in) :: G_jsc !< The first j-index of the computational domain
  integer, intent(in) :: nj    !< The number of points across the domain
  integer, intent(in) :: j     !< A j-index, possibly in the halo

  clamp_j = min(max(j, G_jsc), G_jsc + nj - 1)
end function clamp_j

!> Set up the fixture with the given advection scheme, initialize the advection and register one or two tracers.
!! The tracers are set to the value 1.0 and 2.0, the thickness to 200 m and the transports to zero.
subroutine begin_case(fx, st, scheme, ntr, extra, tr2_scheme)
  type(test_fixture_type), target, intent(inout) :: fx  !< The model setup
  type(adv_state), target, intent(inout) :: st !< The state, which is allocated here
  character(len=*),        intent(in)    :: scheme !< The default advection scheme
  integer,                 intent(in)    :: ntr !< The number of tracers, 1 or 2
  character(len=*), optional, intent(in) :: extra(:) !< More lines of MOM_input text
  integer,          optional, intent(in) :: tr2_scheme !< The advection scheme of the second tracer
  ! Local variables
  character(len=100), allocatable :: lines(:) ! The lines of MOM_input text
  integer :: isd, ied, jsd, jed, IsdB, IedB, JsdB, JedB, nz

  allocate(lines(3))
  lines(1) = 'DT = 3000.' ; lines(2) = 'TRACER_ADVECTION_SCHEME = "'//trim(scheme)//'"'
  lines(3) = 'TRACER_ADVECT_RESIDUAL_BUG = False'
  if (present(extra)) lines = [ lines, [ character(len=100) :: extra ] ]
  call test_fixture_init(fx, "tracer_advect", lines)
  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed ; nz = fx%GV%ke
  IsdB = fx%G%IsdB ; IedB = fx%G%IedB ; JsdB = fx%G%JsdB ; JedB = fx%G%JedB
  allocate(st%t1(isd:ied,jsd:jed,nz), source=1.0)
  allocate(st%t2(isd:ied,jsd:jed,nz), source=2.0)
  allocate(st%h(isd:ied,jsd:jed,nz), source=h0_m*fx%GV%m_to_H)
  allocate(st%uh(IsdB:IedB,jsd:jed,nz), source=0.0)
  allocate(st%vh(isd:ied,JsdB:JedB,nz), source=0.0)
  allocate(st%adx(IsdB:IedB,jsd:jed,nz), source=0.0)
  allocate(st%ady(isd:ied,JsdB:JedB,nz), source=0.0)
  allocate(st%adx2(IsdB:IedB,jsd:jed), source=0.0)
  allocate(st%ady2(isd:ied,JsdB:JedB), source=0.0)
  allocate(st%advxy(isd:ied,jsd:jed,nz), source=0.0)
  allocate(st%adxr(IsdB:IedB,jsd:jed,nz), source=0.0)
  allocate(st%adyr(isd:ied,JsdB:JedB,nz), source=0.0)
  allocate(st%adxp(IsdB:IedB,jsd:jed,nz), source=0.0)
  allocate(st%adyp(isd:ied,JsdB:JedB,nz), source=0.0)
  st%dt = dt_s * fx%US%s_to_T
  st%vol = (h0_m * fx%GV%m_to_H) * fx%G%areaT(fx%G%isc, fx%G%jsc)
  st%ni = fx%G%iec - fx%G%isc + 1 ; st%nj = fx%G%jec - fx%G%jsc + 1
  call tracer_registry_init(fx%PF, st%Reg)
  call tracer_advect_init(fx%Time, fx%G, fx%US, fx%PF, fx%diag, st%CS)
  if (ntr > 0) call register_tracer(st%t1, st%Reg, fx%PF, fx%G%HI, fx%GV, name='T1')
  if (ntr > 1) then
    call register_tracer(st%t2, st%Reg, fx%PF, fx%G%HI, fx%GV, name='T2')
    if (present(tr2_scheme)) st%Reg%Tr(2)%advect_scheme = tr2_scheme
  endif
end subroutine begin_case

!> Release everything that begin_case set up
subroutine end_case(fx, st)
  type(test_fixture_type), intent(inout) :: fx  !< The model setup
  type(adv_state),         intent(inout) :: st  !< The state

  call tracer_advect_end(st%CS)
  call tracer_registry_end(st%Reg)
  call test_fixture_end(fx)
  deallocate(st%t1, st%t2, st%h, st%uh, st%vh, st%adx, st%ady, st%adx2, st%ady2, st%advxy)
  deallocate(st%adxr, st%adyr, st%adxp, st%adyp)
end subroutine end_case

!> Set the transports to the fractions of the volume of a layer in a cell, which differ between the layers by the
!! factor 1 + 0.1 (k-1), unless same_k is true.  A divergent flow has transports that vary around the domain and
!! a uniform flow has the same transport through every face.  The transports through closed faces are zero.
subroutine set_transports(fx, st, cu, cv, divergent, same_k)
  type(test_fixture_type), intent(in)    :: fx  !< The model setup
  type(adv_state),         intent(inout) :: st  !< The state
  real,                    intent(in)    :: cu  !< The fraction of the volume of a cell that is carried through
                                                !! a zonal face in the time step, or its amplitude [nondim]
  real,                    intent(in)    :: cv  !< The fraction of the volume of a cell that is carried through
                                                !! a meridional face in the time step, or its amplitude [nondim]
  logical,                 intent(in)    :: divergent !< If true, the transports vary around the domain
  logical,       optional, intent(in)    :: same_k !< If true, the transports are the same in every layer
  ! Local variables
  real :: f ! The pattern of the transport [nondim]
  real :: fk(fx%GV%ke) ! The factor by which the transport of each layer differs [nondim]
  integer :: i, j, k

  do k=1,fx%GV%ke ; fk(k) = 1.0 + 0.1*real(k-1) ; enddo
  if (present(same_k)) then ; if (same_k) fk(:) = 1.0 ; endif

  do k=1,fx%GV%ke ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%IsdB,fx%G%IedB
    f = 1.0 ; if (divergent) f = sin(2.0*pi*real(i - fx%G%isc + 1) / real(st%ni) + 0.4)
    st%uh(i,j,k) = fx%G%mask2dCu(i,j) * (cu * st%vol) * f * fk(k)
  enddo ; enddo ; enddo
  do k=1,fx%GV%ke ; do j=fx%G%JsdB,fx%G%JedB ; do i=fx%G%isd,fx%G%ied
    f = 1.0
    if (divergent) f = sin(pi*real(j - fx%G%jsc + 1) / real(st%nj)) * cos(2.0*pi*real(i - fx%G%isc) / real(st%ni))
    st%vh(i,j,k) = fx%G%mask2dCv(i,j) * (cv * st%vol) * f * fk(k)
  enddo ; enddo ; enddo
end subroutine set_transports

!> Set the thicknesses to values that vary around the domain by a fraction of amp
subroutine set_thickness(fx, st, amp)
  type(test_fixture_type), intent(in)    :: fx  !< The model setup
  type(adv_state),         intent(inout) :: st  !< The state
  real,                    intent(in)    :: amp !< The fractional variation of the thickness [nondim]
  integer :: i, j, k, iw, jc

  do k=1,fx%GV%ke ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    iw = wrap_i(fx%G%isc, st%ni, i) ; jc = clamp_j(fx%G%jsc, st%nj, j)
    st%h(i,j,k) = (h0_m * fx%GV%m_to_H) * (1.0 + amp*sin(2.0*pi*real(iw - fx%G%isc)/real(st%ni) + real(jc + k)))
  enddo ; enddo ; enddo
end subroutine set_thickness

!> Fill a tracer with a smooth profile that varies in each direction and with depth
subroutine set_smooth(fx, st, tr)
  type(test_fixture_type), intent(in)    :: fx  !< The model setup
  type(adv_state),         intent(in)    :: st  !< The state
  real,                    intent(inout) :: tr(fx%G%isd:,fx%G%jsd:,:) !< The tracer [conc]
  integer :: i, j, k, iw, jc

  do k=1,fx%GV%ke ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    iw = wrap_i(fx%G%isc, st%ni, i) ; jc = clamp_j(fx%G%jsc, st%nj, j)
    tr(i,j,k) = 1.0 + 0.5*sin(2.0*pi*(real(iw - fx%G%isc) + 0.5)/real(st%ni)) * &
                      cos(pi*(real(jc - fx%G%jsc) + 0.5)/real(st%nj)) + 0.1*real(k)
  enddo ; enddo ; enddo
end subroutine set_smooth

!> Fill a tracer with ones in the first half of the cells in x or y and zeros elsewhere.
subroutine set_block(fx, st, tr, in_x)
  type(test_fixture_type), intent(in)    :: fx  !< The model setup
  type(adv_state),         intent(in)    :: st  !< The state
  real,                    intent(inout) :: tr(fx%G%isd:,fx%G%jsd:,:) !< The tracer [conc]
  logical,                 intent(in)    :: in_x !< If true, the block is a band across x, otherwise across y
  integer :: i, j, iw, jc

  do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    iw = wrap_i(fx%G%isc, st%ni, i) ; jc = clamp_j(fx%G%jsc, st%nj, j)
    if (in_x) then
      tr(i,j,:) = merge(1.0, 0.0, iw - fx%G%isc < st%ni/2)
    else
      tr(i,j,:) = merge(1.0, 0.0, jc - fx%G%jsc < st%nj/2)
    endif
  enddo ; enddo
end subroutine set_block

!> The content of a tracer in the computational domain, the sum of the concentration times the volume of each cell
!! of a layer, where the volumes are that of thickness h, or the volume before the transport if hprev is true
real function content(fx, st, tr, k, hprev)
  type(test_fixture_type), intent(in) :: fx  !< The model setup
  type(adv_state),         intent(in) :: st  !< The state
  real,                    intent(in) :: tr(fx%G%isd:,fx%G%jsd:,:) !< The tracer [conc]
  integer,                 intent(in) :: k   !< The layer
  logical,                 intent(in) :: hprev !< If true, use the volumes before the transport that give the
                                                !! thicknesses in st%h after it, otherwise use those thicknesses
  real :: vol ! The volume of a cell [H L2 ~> m3 or kg]
  integer :: i, j

  content = 0.0
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    vol = fx%G%areaT(i,j) * st%h(i,j,k)
    if (hprev) vol = vol + ((st%uh(i,j,k) - st%uh(i-1,j,k)) + (st%vh(i,j,k) - st%vh(i,j-1,k)))
    content = content + vol * tr(i,j,k)
  enddo ; enddo
end function content

!> The largest difference between two tracers in the computational domain, in all layers or the given ones
real function max_diff(fx, a, b, layers)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  real,                    intent(in) :: a(fx%G%isd:,fx%G%jsd:,:) !< One tracer [conc]
  real,                    intent(in) :: b(fx%G%isd:,fx%G%jsd:,:) !< The other tracer [conc]
  integer, optional,       intent(in) :: layers(2) !< The first and last layer to compare, by default all
  integer :: i, j, k, k0, k1

  k0 = 1 ; k1 = fx%GV%ke ; if (present(layers)) then ; k0 = layers(1) ; k1 = layers(2) ; endif
  max_diff = 0.0
  do k=k0,k1 ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    max_diff = max(max_diff, abs(a(i,j,k) - b(i,j,k)))
  enddo ; enddo ; enddo
end function max_diff

!> Advect the tracers with a transport, in the direction order that is chosen
subroutine advect(fx, st, x_first)
  type(test_fixture_type), intent(inout) :: fx  !< The model setup
  type(adv_state),         intent(inout) :: st  !< The state
  logical,       optional, intent(in)    :: x_first !< If present, the direction to advect in first

  call advect_tracer(st%h, st%uh, st%vh, st%OBC, st%dt, fx%G, fx%GV, fx%US, st%CS, st%Reg, x_first_in=x_first)
end subroutine advect

! ----------------------------------------------------------------------------------------------------------------
!  Tests
! ----------------------------------------------------------------------------------------------------------------

!> Initializing the module twice keeps the first control structure, ending it deallocates the structure, and
!! advecting an empty registry does nothing.
subroutine test_init_end(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(adv_state), target :: st
  type(tracer_advect_CS), pointer :: CS2 ! A second pointer to the control structure

  call begin_case(fx, st, 'PPM:H3', 0)
  call check(error, associated(st%CS), .true., more="the control structure is allocated")
  CS2 => st%CS
  call tracer_advect_init(fx%Time, fx%G, fx%US, fx%PF, fx%diag, st%CS)
  call check(error, associated(st%CS, CS2), .true., more="a second init keeps the control structure")
  call set_transports(fx, st, 0.3, 0.0, .false.)
  call advect(fx, st)
  call check(error, st%Reg%ntr, 0, more="an empty registry stays empty")
  call tracer_advect_end(st%CS)
  call check(error, associated(st%CS), .false., more="ending the module deallocates the control structure")
  call tracer_advect_end(st%CS)
  call tracer_registry_end(st%Reg)
  call test_fixture_end(fx)
  deallocate(st%t1, st%t2, st%h, st%uh, st%vh, st%adx, st%ady, st%adx2, st%ady2, st%advxy)
  deallocate(st%adxr, st%adyr, st%adxp, st%adyp)
end subroutine test_init_end

!> With no transport, or no transport in a layer, the tracers do not change.
subroutine test_zero_transport(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(adv_state), target :: st
  real, allocatable :: t0(:,:,:) ! The tracer before the transport [conc]
  integer :: n

  do n=1,n_scheme
    call begin_case(fx, st, trim(schemes(n)), 2)
    call set_smooth(fx, st, st%t1)
    call set_smooth(fx, st, st%t2)
    st%t2(:,:,:) = 3.0 - st%t2(:,:,:)
    allocate(t0, source=st%t1)
    call advect(fx, st)
    call check_real(error, max_diff(fx, st%t1, t0), 0.0, thr=0.0, &
                    more=trim(schemes(n))//": no transport leaves the tracer as it was")
    deallocate(t0)
    ! Transport in layers 1, 3, 4 and 5 and none in layer 2.
    call set_transports(fx, st, 0.3, 0.2, .true.)
    st%uh(:,:,2) = 0.0 ; st%vh(:,:,2) = 0.0
    allocate(t0, source=st%t2)
    call advect(fx, st)
    call check_real(error, max_diff(fx, st%t2, t0, layers=[2,2]), 0.0, thr=0.0, &
                    more=trim(schemes(n))//": a layer with no transport is not changed")
    call check(error, max_diff(fx, st%t2, t0, layers=[3,3]) > 1.0e-3, .true., &
               more=trim(schemes(n))//": a layer with transport is changed")
    deallocate(t0)
    call end_case(fx, st)
  enddo
end subroutine test_zero_transport

!> A uniform tracer stays uniform when the transports diverge and the thicknesses vary, and the content of a
!! smooth tracer, which is its concentration times the volume of each cell, is conserved.  The volume of each cell
!! before the transport is the final volume plus the divergence of the transports, so the sum over the domain of
!! the volumes is the same before and after, as the transports through the walls are zero and the domain is periodic
!! in x.  The tracer concentrations stay within the range of the initial values, as the transport is a weighted
!! average of cells of the initial tracer.
subroutine test_uniform(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(adv_state), target :: st
  real, allocatable :: t0(:,:,:) ! The tracer before the transport [conc]
  real :: c0, c1 ! The content of the tracer before and after the transport [conc H L2 ~> conc m3 or conc kg]
  integer :: n, k, m
  logical :: xf
  character(len=60) :: label

  do n=1,n_scheme ; do m=1,2
    xf = (m == 1)
    label = trim(schemes(n))//merge(", x first", ", y first", xf)
    call begin_case(fx, st, trim(schemes(n)), 2)
    call set_thickness(fx, st, 0.2)
    call set_transports(fx, st, 0.15, 0.1, .true.)
    call set_smooth(fx, st, st%t2)
    allocate(t0, source=st%t2)
    call advect(fx, st, x_first=xf)
    call check_real(error, max_diff(fx, st%t1, st%t1*0.0 + 1.0), 0.0, thr=1.0e-13, &
                    more=trim(label)//": a uniform tracer stays uniform")
    do k=1,fx%GV%ke
      c0 = content(fx, st, t0, k, .true.) ; c1 = content(fx, st, st%t2, k, .false.)
      call check_real(error, c1, c0, thr=1.0e-12, rel=.true., more=trim(label)//": content is conserved")
    enddo
    call check(error, minval(st%t2(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:)) >= &
               minval(t0(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:)) - 1.0e-12, .true., &
               more=trim(label)//": the minimum is not lowered")
    call check(error, maxval(st%t2(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:)) <= &
               maxval(t0(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:)) + 1.0e-12, .true., &
               more=trim(label)//": the maximum is not raised")
    deallocate(t0)
    call end_case(fx, st)
  enddo ; enddo
end subroutine test_uniform

!> A block of ones in a field of zeros that is moved by a uniform flow with a Courant number of 0.5 has no new
!! extrema with any of the schemes.
subroutine test_monotone(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(adv_state), target :: st
  integer :: n, m, i, j

  do n=1,n_scheme ; do m=1,2
    call begin_case(fx, st, trim(schemes(n)), 1)
    call set_transports(fx, st, 0.5*merge(1.0, -1.0, m==1), 0.0, .false., same_k=.true.)
    ! A profile with a block and a ramp in the first and second halves of the domain, to test the limiters
    do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
      st%t1(i,j,:) = merge(1.0, 0.0, abs(modulo(i - fx%G%isc, st%ni) - 2) <= 1) + &
                     0.5*merge(0.1*real(modulo(i - fx%G%isc, st%ni) - 4), 0.0, modulo(i - fx%G%isc, st%ni) >= 4)
    enddo ; enddo
    call advect(fx, st)
    call check_real(error, max(0.0, maxval(st%t1(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:)) - 1.0), 0.0, thr=1.0e-14, &
                    more=trim(schemes(n))//": no new maximum")
    call check_real(error, max(0.0, -minval(st%t1(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:))), 0.0, thr=1.0e-14, &
                    more=trim(schemes(n))//": no new minimum")
    call end_case(fx, st)
  enddo ; enddo
end subroutine test_monotone

!> A block of ones across x that is moved by a uniform zonal transport with a Courant number of 0.4 gains
!! the Courant number in the cell that it moves into, and loses it in the cell that it moves out of, with
!! each scheme, as these limit to upwind at a step.  The first half of the cells have ones, so the cells 1 to 4 do.
subroutine test_upwind_x(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(adv_state), target :: st
  real :: expect(8) ! The tracer in each column after the transport [conc]
  real :: c ! The Courant number of the transport [nondim]
  integer :: n, m, i0, i
  logical :: xf

  c = 0.4
  do n=1,n_scheme ; do m=1,2
    xf = (m == 1)
    call begin_case(fx, st, trim(schemes(n)), 1)
    call set_block(fx, st, st%t1, .true.)
    i0 = fx%G%isc - 1
    if (xf) then
      call set_transports(fx, st, c, 0.0, .false.)
      expect = [1.0-c, 1.0, 1.0, 1.0, c, 0.0, 0.0, 0.0]
    else
      call set_transports(fx, st, -c, 0.0, .false.)
      expect = [1.0, 1.0, 1.0, 1.0-c, 0.0, 0.0, 0.0, c]
    endif
    call advect(fx, st, x_first=xf)
    do i=1,8
      call check_real(error, st%t1(i0+i, fx%G%jsc, 1), expect(i), thr=1.0e-14, &
                      more=trim(schemes(n))//merge(", eastward", ", westward", xf)//": column "//char(48+i))
      call check_real(error, st%t1(i0+i, fx%G%jec, 1), expect(i), thr=1.0e-14, &
                      more=trim(schemes(n))//merge(", eastward", ", westward", xf)//": north row, column "//char(48+i))
    enddo
    call end_case(fx, st)
  enddo ; enddo
end subroutine test_upwind_x

!> A block of ones across y in the southern half of the domain that is moved north by a transport that is zero at the
!! walls and is 0.4 of the volume of a cell elsewhere gains the Courant number in the cell that it moves into.  The
!! southernmost cell has the extra transport through its northern face, from the closed wall, so its volume before
!! the transport is that of the final thickness plus that transport, and the northernmost has less.  All the
!! cells that were ones stay ones, as the volume that leaves is what is replaced from the south or the wall.
subroutine test_upwind_y(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(adv_state), target :: st
  real :: expect(6) ! The tracer in each row after the transport [conc]
  real :: c ! The Courant number of the transport [nondim]
  integer :: n, m, j0, j
  logical :: xf

  c = 0.4
  do n=1,n_scheme ; do m=1,2
    xf = (m == 1)
    call begin_case(fx, st, trim(schemes(n)), 1)
    call set_block(fx, st, st%t1, .false.)
    call set_transports(fx, st, 0.0, c, .false.)
    j0 = fx%G%jsc - 1
    expect = [1.0, 1.0, 1.0, c, 0.0, 0.0]
    call advect(fx, st, x_first=xf)
    do j=1,6
      call check_real(error, st%t1(fx%G%isc+3, j0+j, 1), expect(j), thr=1.0e-14, &
                      more=trim(schemes(n))//": row "//char(48+j))
    enddo
    call end_case(fx, st)
  enddo ; enddo
end subroutine test_upwind_y

!> A tracer that varies linearly in x, which the slopes of PLM and the edge values of PPM reproduce exactly, is
!! moved by a Courant number c to become T - c b where b is the change per cell, in the cells that are not within
!! the stencils of the seam of the periodic domain, in which the profile is not linear.  The fluxes through the
!! faces of a cell depend on the cells within two of the upwind cell for PPM, so the columns 4 and 5 are exact for
!! either direction of the flow.
subroutine test_linear(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(adv_state), target :: st
  real :: c, b ! The Courant number of the transport and the change in the tracer per cell [nondim]
  real :: sgn ! The sign of the flow [nondim]
  integer :: n, m, i, j, k

  c = 0.3 ; b = 0.25
  do n=1,n_scheme ; do m=1,2
    sgn = merge(1.0, -1.0, m == 1)
    call begin_case(fx, st, trim(schemes(n)), 1)
    call set_transports(fx, st, sgn*c, 0.0, .false., same_k=.true.)
    ! The profile is a line in the columns 1 to 8, and the halos wrap it around the periodic domain.
    do k=1,fx%GV%ke ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
      st%t1(i,j,k) = 1.0 + b*real(modulo(i - fx%G%isc, st%ni)) + 0.1*real(k)
    enddo ; enddo ; enddo
    call advect(fx, st)
    do k=1,fx%GV%ke ; do i=4,5
      call check_real(error, st%t1(fx%G%isc+i-1, fx%G%jsc+1, k), &
                      1.0 + b*real(i-1) + 0.1*real(k) - sgn*c*b, thr=1.0e-13, &
                      more=trim(schemes(n))//merge(", eastward", ", westward", m==1)//": linear profile is exact")
    enddo ; enddo
    call end_case(fx, st)
  enddo ; enddo
end subroutine test_linear

!> A transport that is 2.5 times the volume of a cell takes three iterations, after which a uniform tracer is uniform,
!! the content is conserved and a block is within its limits.
subroutine test_subcycling(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(adv_state), target :: st
  real, allocatable :: t0(:,:,:) ! The tracer before the transport [conc]
  integer :: n, k

  do n=1,n_scheme
    call begin_case(fx, st, trim(schemes(n)), 2)
    call set_transports(fx, st, 2.5, 0.0, .false.)
    call set_block(fx, st, st%t2, .true.)
    allocate(t0, source=st%t2)
    call advect(fx, st)
    call check_real(error, max_diff(fx, st%t1, st%t1*0.0 + 1.0), 0.0, thr=1.0e-13, &
                    more=trim(schemes(n))//": a uniform tracer stays uniform at a Courant number of 2.5")
    do k=1,fx%GV%ke
      call check_real(error, content(fx, st, st%t2, k, .false.), content(fx, st, t0, k, .false.), thr=1.0e-12, &
                      rel=.true., more=trim(schemes(n))//": content is conserved at a Courant number of 2.5")
    enddo
    call check_real(error, max(0.0, maxval(st%t2(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:)) - 1.0) + &
                    max(0.0, -minval(st%t2(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:))), 0.0, thr=1.0e-13, &
                    more=trim(schemes(n))//": no new extrema at a Courant number of 2.5")
    deallocate(t0)
    call end_case(fx, st)
  enddo
end subroutine test_subcycling

!> When the number of iterations is limited the remaining transport is returned, and the cell volumes after the
!! iterations are updated, so a caller can advect with the remainder until nothing is left, as the offline tracer
!! transport does.  Each call conserves the content in terms of the volume that it returns, which makes the sum of
!! the volumes constant, and a uniform tracer stays uniform.
subroutine test_limited_iterations(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(adv_state), target :: st
  real, allocatable :: vol(:,:,:) ! The volume of each cell before the transport [H L2 ~> m3 or kg]
  real, allocatable :: uhr(:,:,:) ! The remaining zonal transport [H L2 ~> m3 or kg]
  real, allocatable :: vhr(:,:,:) ! The remaining meridional transport [H L2 ~> m3 or kg]
  real :: c0, c1, remain, remain0 ! The content before and after a call, and the remaining transports [H L2 ~> m3]
  integer :: call_no, k, i, j

  call begin_case(fx, st, 'PLM', 2)
  allocate(vol(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,fx%GV%ke), source=st%vol)
  allocate(uhr(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,fx%GV%ke), source=0.0)
  allocate(vhr(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,fx%GV%ke), source=0.0)
  call set_transports(fx, st, 1.2, 0.0, .false.)
  call set_block(fx, st, st%t2, .true.)
  c0 = 0.0
  do k=1,fx%GV%ke ; c0 = c0 + sum(vol(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,k) * &
                                  st%t2(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,k)) ; enddo
  remain0 = sum(abs(st%uh(fx%G%isc-1:fx%G%iec,fx%G%jsc:fx%G%jec,:)))
  do call_no=1,30
    call advect_tracer(st%h, st%uh, st%vh, st%OBC, st%dt, fx%G, fx%GV, fx%US, st%CS, st%Reg, &
                       vol_prev=vol, max_iter_in=1, update_vol_prev=.true., uhr_out=uhr, vhr_out=vhr)
    c1 = 0.0
    do k=1,fx%GV%ke ; c1 = c1 + sum(vol(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,k) * &
                                    st%t2(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,k)) ; enddo
    call check_real(error, c1, c0, thr=1.0e-12, rel=.true., more="content is conserved with the updated volumes")
    remain = sum(abs(uhr(fx%G%isc-1:fx%G%iec,fx%G%jsc:fx%G%jec,:)))
    if (call_no == 1) call check(error, remain < remain0, .true., more="one iteration transports some of the flow")
    st%uh(fx%G%isc-1:fx%G%iec,fx%G%jsc:fx%G%jec,:) = uhr(fx%G%isc-1:fx%G%iec,fx%G%jsc:fx%G%jec,:)
    st%vh(:,:,:) = vhr(:,:,:)
    if (remain == 0.0) exit
  enddo
  call check_real(error, remain, 0.0, thr=0.0, more="the transport is eventually all done")
  call check(error, call_no > 1, .true., more="more than one call was needed")
  call check_real(error, max_diff(fx, st%t1, st%t1*0.0 + 1.0), 0.0, thr=1.0e-13, &
                  more="a uniform tracer stays uniform with limited iterations")
  ! A block carried through 1.2 volumes by a uniform flow has moved by the equivalent of 1.2 cells or so
  i = fx%G%isc ; j = fx%G%jsc
  call check_real(error, sum(st%t2(i:fx%G%iec,j,1)), 4.0, thr=1.0e-12, &
                  more="the sum over a row of a layer of a block of 4 ones is 4 after the transport")
  call end_case(fx, st)
end subroutine test_limited_iterations

!> A tracer with its own scheme is advected as it is when alone with that scheme, and the others are unchanged by it.
subroutine test_tracer_scheme(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(adv_state), target :: st
  real, allocatable :: ta(:,:,:), tb(:,:,:) ! The tracers advected alone with PLM and with PPM [conc]
  integer :: n

  do n=2,n_scheme
    ! Tracer 1 is advected with the default scheme (PLM) and tracer 2 with the other scheme.
    call begin_case(fx, st, 'PLM', 1)
    call set_smooth(fx, st, st%t1)
    call set_transports(fx, st, 0.3, 0.2, .true.)
    call set_thickness(fx, st, 0.1)
    call advect(fx, st)
    allocate(ta, source=st%t1)
    call end_case(fx, st)
    call begin_case(fx, st, trim(schemes(n)), 1)
    call set_smooth(fx, st, st%t1)
    call set_transports(fx, st, 0.3, 0.2, .true.)
    call set_thickness(fx, st, 0.1)
    call advect(fx, st)
    allocate(tb, source=st%t1)
    call end_case(fx, st)
    call begin_case(fx, st, 'PLM', 2, tr2_scheme=scheme_id(n))
    call set_smooth(fx, st, st%t1) ; call set_smooth(fx, st, st%t2)
    call set_transports(fx, st, 0.3, 0.2, .true.)
    call set_thickness(fx, st, 0.1)
    call advect(fx, st)
    call check_real(error, max_diff(fx, st%t1, ta), 0.0, thr=1.0e-14, &
                    more="the first tracer is advected with PLM, next to a "//trim(schemes(n))//" tracer")
    call check_real(error, max_diff(fx, st%t2, tb), 0.0, thr=1.0e-14, &
                    more="the second tracer is advected with its own "//trim(schemes(n))//" scheme")
    call check(error, max_diff(fx, ta, tb) > 1.0e-6, .true., more="PLM and "//trim(schemes(n))//" differ here")
    deallocate(ta, tb)
    call end_case(fx, st)
  enddo
end subroutine test_tracer_scheme

!> The form of the expressions of PPM, the option to use the narrower stencil of PPM:H3 and the option of the order of
!! the halo transports give the same results as the defaults, to roundoff, for a transport of less than a cell.
subroutine test_variants(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(adv_state), target :: st
  real, allocatable :: ta(:,:,:) ! The tracer with the default options [conc]
  integer :: n, v
  character(len=100) :: opt(2)

  do n=2,n_scheme ; do v=1,3
    call begin_case(fx, st, trim(schemes(n)), 1)
    call set_smooth(fx, st, st%t1) ; call set_thickness(fx, st, 0.1) ; call set_transports(fx, st, 0.3, 0.2, .true.)
    call advect(fx, st, x_first=.false.)
    allocate(ta, source=st%t1)
    call end_case(fx, st)
    select case (v)
      case (1) ; opt(1) = 'TRACER_ADVECT_ANSWER_DATE = 20270101' ; opt(2) = 'TRACER_ADVECT_HALO_TRANSPORT_BUG = False'
      case (2) ; opt(1) = 'USE_HUYNH_STENCIL_BUG = True' ; opt(2) = 'TRACER_ADVECT_HALO_TRANSPORT_BUG = True'
      case default
        opt(1) = 'TRACER_ADVECT_HALO_TRANSPORT_BUG = True' ; opt(2) = 'TRACER_ADVECTION_MAX_ITERATIONS = 10'
    end select
    call begin_case(fx, st, trim(schemes(n)), 1, extra=opt)
    call set_smooth(fx, st, st%t1) ; call set_thickness(fx, st, 0.1) ; call set_transports(fx, st, 0.3, 0.2, .true.)
    call advect(fx, st, x_first=.false.)
    call check_real(error, max_diff(fx, st%t1, ta), 0.0, thr=1.0e-13, &
                    more=trim(schemes(n))//": option "//trim(opt(1))//" "//trim(opt(2))//" gives the same results")
    deallocate(ta)
    call end_case(fx, st)
  enddo ; enddo
end subroutine test_variants

!> The advective fluxes that are diagnosed are the time averages of the fluxes of the tracer, so the change in
!! the content of each cell, from the volume that it had before the transport to the volume it has after, is minus
!! the divergence of the fluxes times the time step.  The convergence that is diagnosed is that divergence
!! per unit area, and the flux in the vertical sum is the sum of the fluxes of the layers.  The flux at a face
!! between a block of ones and zeros is the Courant number times the volume of a layer, divided by the time step.
subroutine test_diagnostic_fluxes(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(adv_state), target :: st
  real, pointer :: p_adx(:,:,:), p_ady(:,:,:), p_adv(:,:,:) ! Pointers to the diagnostic arrays [conc H L2 T-1]
  real, pointer :: p_adx2(:,:), p_ady2(:,:) ! Pointers to the vertically summed diagnostic arrays
  real, allocatable :: t0(:,:,:) ! The tracer before the transport [conc]
  real :: vol_before, vol_after, div, scale, err_c, err_a, err_s ! Terms of the budget of a cell
  real :: c ! The Courant number of the transport of the block [nondim]
  integer :: i, j, k, n

  do n=1,n_scheme
    call begin_case(fx, st, trim(schemes(n)), 1)
    ! Re-register the first tracer with the flux diagnostics, in a new registry
    call tracer_registry_end(st%Reg)
    call tracer_registry_init(fx%PF, st%Reg)
    p_adx => st%adx ; p_ady => st%ady ; p_adv => st%advxy ; p_adx2 => st%adx2 ; p_ady2 => st%ady2
    call register_tracer(st%t1, st%Reg, fx%PF, fx%G%HI, fx%GV, name='T1', ad_x=p_adx, ad_y=p_ady, &
                         advection_xy=p_adv, ad_2d_x=p_adx2, ad_2d_y=p_ady2)
    call set_smooth(fx, st, st%t1) ; call set_thickness(fx, st, 0.1) ; call set_transports(fx, st, 0.3, 0.2, .true.)
    allocate(t0, source=st%t1)
    ! The fluxes are those of a single pass, which takes the Courant numbers of this transport to be below one.
    call advect(fx, st)
    err_c = 0.0 ; err_a = 0.0 ; err_s = 0.0 ; scale = maxval(abs(st%adx)) * st%dt
    do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      vol_after = fx%G%areaT(i,j) * st%h(i,j,k)
      vol_before = vol_after + ((st%uh(i,j,k) - st%uh(i-1,j,k)) + (st%vh(i,j,k) - st%vh(i,j-1,k)))
      div = (st%adx(i,j,k) - st%adx(i-1,j,k)) + (st%ady(i,j,k) - st%ady(i,j-1,k))
      err_c = max(err_c, abs((vol_after*st%t1(i,j,k) - vol_before*t0(i,j,k)) + div*st%dt))
      err_a = max(err_a, abs(st%advxy(i,j,k)*fx%G%areaT(i,j) + div))
    enddo ; enddo ; enddo
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc-1,fx%G%iec
      err_s = max(err_s, abs(st%adx2(i,j) - sum(st%adx(i,j,:))))
    enddo ; enddo
    call check_real(error, err_c / scale, 0.0, thr=1.0e-11, &
                    more=trim(schemes(n))//": the flux divergence gives the change of content")
    call check_real(error, err_a / (scale / st%dt), 0.0, thr=1.0e-11, &
                    more=trim(schemes(n))//": the diagnosed convergence is the divergence of the fluxes")
    call check_real(error, err_s / (scale / st%dt), 0.0, thr=1.0e-11, &
                    more=trim(schemes(n))//": the vertical sum of the zonal flux")
    deallocate(t0)
    call end_case(fx, st)
  enddo

  ! The flux through a face of a block of ones, in a field of zeros, with a single zonal transport
  c = 0.4
  call begin_case(fx, st, 'PPM', 1)
  call tracer_registry_end(st%Reg)
  call tracer_registry_init(fx%PF, st%Reg)
  p_adx => st%adx ; p_ady => st%ady ; p_adx2 => st%adx2
  call register_tracer(st%t1, st%Reg, fx%PF, fx%G%HI, fx%GV, name='T1', ad_x=p_adx, ad_y=p_ady, ad_2d_x=p_adx2)
  call set_block(fx, st, st%t1, .true.)
  call set_transports(fx, st, c, 0.0, .false.)
  call advect(fx, st)
  do k=1,fx%GV%ke
    call check_real(error, st%adx(fx%G%isc+3,fx%G%jsc,k), ((c * (1.0 + 0.1*real(k-1))) * st%vol) / st%dt, &
                    thr=1.0e-12, rel=.true., more="the flux of ones through the downstream face is c V / dt")
    call check_real(error, st%adx(fx%G%isc+4,fx%G%jsc,k), 0.0, thr=0.0, more="the flux of zeros through the next face")
    call check_real(error, st%adx(fx%G%isc-1,fx%G%jsc,k), 0.0, thr=0.0, more="the flux of zeros upstream")
  enddo
  call end_case(fx, st)
end subroutine test_diagnostic_fluxes

!> Advecting the resolved or the parameterized flux with the diagnostic arrays for them leaves the tracers as they
!! were, and diagnoses the same fluxes as advecting the residual flux does when the transports are in one direction.
subroutine test_flux_types(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(adv_state), target :: st
  real, pointer :: p_adx(:,:,:), p_ady(:,:,:), p_adxr(:,:,:), p_adyr(:,:,:), p_adxp(:,:,:), p_adyp(:,:,:)
  real, allocatable :: t0(:,:,:), adx0(:,:,:), ady0(:,:,:) ! The tracer and the fluxes of a reference run
  integer :: ft, dir

  do dir=1,2 ; do ft=1,2
    call begin_case(fx, st, 'PPM', 1)
    call tracer_registry_end(st%Reg)
    call tracer_registry_init(fx%PF, st%Reg)
    p_adx => st%adx ; p_ady => st%ady
    call register_tracer(st%t1, st%Reg, fx%PF, fx%G%HI, fx%GV, name='T1', ad_x=p_adx, ad_y=p_ady)
    p_adxr => st%adxr ; p_adyr => st%adyr ; p_adxp => st%adxp ; p_adyp => st%adyp
    st%Reg%Tr(1)%ad_x_resolved => p_adxr ; st%Reg%Tr(1)%ad_y_resolved => p_adyr
    st%Reg%Tr(1)%ad_x_param => p_adxp ; st%Reg%Tr(1)%ad_y_param => p_adyp
    call set_smooth(fx, st, st%t1)
    call set_transports(fx, st, merge(0.3, 0.0, dir == 1), merge(0.0, 0.2, dir == 1), .true.)
    allocate(t0, source=st%t1)
    ! The reference run, which updates the tracer and diagnoses its fluxes.
    call advect(fx, st)
    allocate(adx0, source=st%adx) ; allocate(ady0, source=st%ady)
    st%t1(:,:,:) = t0(:,:,:)
    call advect_tracer(st%h, st%uh, st%vh, st%OBC, st%dt, fx%G, fx%GV, fx%US, st%CS, st%Reg, flux_type=ft)
    call check_real(error, max_diff(fx, st%t1, t0), 0.0, thr=0.0, &
                    more="flux type "//char(48+ft)//" does not change the tracer")
    if (ft == 1) then
      call check_real(error, maxval(abs(st%adxr - adx0)) + maxval(abs(st%adyr - ady0)), 0.0, thr=0.0, &
                      more="resolved fluxes are those of the residual run")
    else
      call check_real(error, maxval(abs(st%adxp - adx0)) + maxval(abs(st%adyp - ady0)), 0.0, thr=0.0, &
                      more="parameterized fluxes are those of the residual run")
    endif
    deallocate(t0, adx0, ady0)
    call end_case(fx, st)
  enddo ; enddo
end subroutine test_flux_types

!> Concentrations that are smaller in magnitude than the underflow concentration of a tracer are set to zero by the
!! advection, and larger ones are left as they are.
subroutine test_underflow(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(adv_state), target :: st

  call begin_case(fx, st, 'PLM', 1)
  st%Reg%Tr(1)%conc_underflow = 1.0e-8
  st%t1(:,:,1) = 1.0e-9 ; st%t1(:,:,2) = -3.0e-9 ; st%t1(:,:,3) = 5.0e-8
  call set_transports(fx, st, 0.3, 0.0, .false.)
  call advect(fx, st)
  call check_real(error, maxval(abs(st%t1(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,1:2))), 0.0, thr=0.0, &
                  more="tracers below the underflow concentration, of either sign, are set to zero")
  call check_real(error, minval(st%t1(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,3)), 5.0e-8, thr=1.0e-20, &
                  more="a tracer above the underflow concentration is kept")
  call end_case(fx, st)
end subroutine test_underflow

!> When the volume of the upwind cell is zero, which a caller can prescribe with the volume before the transport, the
!! transport out of it does not happen, and all of it is returned as remaining.  The flux between two other cells is
!! done, and so the remaining transport through that face is zero.
subroutine test_dry_donor(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(adv_state), target :: st
  real, allocatable :: vol(:,:,:) ! The volume of each cell before the transport [H L2 ~> m3 or kg]
  real, allocatable :: uhr(:,:,:) ! The remaining zonal transport [H L2 ~> m3 or kg]
  real, allocatable :: vhr(:,:,:) ! The remaining meridional transport [H L2 ~> m3 or kg]
  integer :: i0, j0, n

  do n=1,2
    ! The cell upwind of the face I=i0 is dry for eastward flow, and that downwind of it for westward flow.
    call begin_case(fx, st, 'PPM', 1)
    allocate(vol(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,fx%GV%ke), source=st%vol)
    allocate(uhr(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,fx%GV%ke), source=0.0)
    allocate(vhr(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,fx%GV%ke), source=0.0)
    i0 = fx%G%isc + 2 ; j0 = fx%G%jsc + 1
    call set_block(fx, st, st%t1, .true.)
    if (n == 1) then
      call set_transports(fx, st, 0.3, 0.0, .false., same_k=.true.)
      vol(i0,:,:) = 0.0
    else
      call set_transports(fx, st, -0.3, 0.0, .false., same_k=.true.)
      vol(i0+1,:,:) = 0.0
    endif
    call advect_tracer(st%h, st%uh, st%vh, st%OBC, st%dt, fx%G, fx%GV, fx%US, st%CS, st%Reg, &
                       vol_prev=vol, max_iter_in=1, update_vol_prev=.true., uhr_out=uhr, vhr_out=vhr)
    call check_real(error, uhr(i0,j0,1), st%uh(i0,j0,1), thr=0.0, &
                    more="the transport out of a dry cell is all remaining, case "//char(48+n))
    call check_real(error, uhr(i0+1,j0,1), 0.0, thr=1.0e-20*abs(st%vol), &
                    more="the transport between wet cells is done, case "//char(48+n))
    call check_real(error, vol(i0+n-1,j0,1), 0.3 * st%vol, thr=1.0e-12 * st%vol, &
                    more="the dry cell gains the 0.3 volume that is transported into it, case "//char(48+n))
    deallocate(vol, uhr, vhr)
    call end_case(fx, st)
  enddo
end subroutine test_dry_donor

!> Set up an open boundary with one segment across x or y, whose reservoir of the first tracer is 1.
subroutine build_obc(fx, st, in_x)
  type(test_fixture_type), intent(in)    :: fx  !< The model setup
  type(adv_state),         intent(inout) :: st  !< The state, whose open boundary structure is allocated here
  logical,                 intent(in)    :: in_x !< If true, the segment is across x, on the face
                                                !! two cells from the west edge of the domain, and if false it is
                                                !! across y, on the face two cells from the south edge
  integer :: i, j

  allocate(st%OBC)
  st%OBC%OBC_pe = .true. ; st%OBC%number_of_segments = 1
  st%OBC%open_u_BCs_exist_globally = .true. ; st%OBC%open_v_BCs_exist_globally = .true.
  st%OBC%specified_u_BCs_exist_globally = .true. ; st%OBC%specified_v_BCs_exist_globally = .true.
  st%OBC%exterior_OBC_bug = .false.
  allocate(st%OBC%segment(1))
  allocate(st%OBC%segnum_u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed), source=0)
  allocate(st%OBC%segnum_v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB), source=0)
  associate (seg => st%OBC%segment(1))
    seg%on_pe = .true. ; seg%specified = .true. ; seg%open = .false.
    seg%is_E_or_W = in_x ; seg%is_N_or_S = .not.in_x
    allocate(seg%tr_Reg)
    seg%tr_Reg%ntseg = 1 ; seg%tr_Reg%Tr(1)%ntr_index = 1
    allocate(seg%tr_Reg%Tr(1)%tres(fx%G%IsdB:fx%G%IedB,fx%G%JsdB:fx%G%JedB,fx%GV%ke), source=1.0)
    if (in_x) then
      seg%direction = OBC_DIRECTION_W
      seg%HI%IsdB = fx%G%isc + 2 ; seg%HI%jsd = fx%G%jsc ; seg%HI%jed = fx%G%jec
      do j=fx%G%jsc,fx%G%jec ; st%OBC%segnum_u(seg%HI%IsdB,j) = -1 ; enddo
    else
      seg%direction = OBC_DIRECTION_S
      seg%HI%JsdB = fx%G%jsc + 2 ; seg%HI%JedB = seg%HI%JsdB ; seg%HI%isd = fx%G%isc ; seg%HI%ied = fx%G%iec
      do i=fx%G%isc,fx%G%iec ; st%OBC%segnum_v(i,seg%HI%JsdB) = -1 ; enddo
    endif
  end associate
end subroutine build_obc

!> A uniform flow in a tracer field of zero, through a boundary face of an open boundary segment that is a specified
!! inflow, carries the concentration of the reservoir of the segment (here 1) rather than that of the cell upwind of
!! the face, so the first cell downwind of the face gains a concentration equal to the Courant number, and the cell
!! upwind, which is outside the open boundary, does not change.  Without the open boundary nothing changes.
subroutine test_obc(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(adv_state), target :: st
  real :: c ! The Courant number of the transport [nondim]
  integer :: n, m, i0, j0
  logical :: in_x

  c = 0.3
  do m=1,2 ; do n=1,2
    in_x = (m == 1)
    call begin_case(fx, st, merge('PLM', 'PPM', n == 1), 1)
    call build_obc(fx, st, in_x)
    st%t1(:,:,:) = 0.0
    i0 = fx%G%isc + 2 ; j0 = fx%G%jsc + 2
    if (in_x) then
      call set_transports(fx, st, c, 0.0, .false., same_k=.true.)
    else
      call set_transports(fx, st, 0.0, c, .false., same_k=.true.)
    endif
    call advect(fx, st)
    if (in_x) then
      call check_real(error, st%t1(i0+1,fx%G%jsc+1,2), c, thr=1.0e-14, &
                      more="the cell downwind of the open boundary gains the Courant number times the reservoir, x")
      call check_real(error, st%t1(i0,fx%G%jsc+1,2), 0.0, thr=0.0, more="the cell outside the open boundary is "// &
                      "not changed, x")
      call check_real(error, sum(abs(st%t1(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,2))), &
                      c * real(fx%G%jec - fx%G%jsc + 1), thr=1.0e-13, more="nothing else changes, x")
    else
      call check_real(error, st%t1(fx%G%isc+1,j0+1,2), c, thr=1.0e-14, &
                      more="the cell downwind of the open boundary gains the Courant number times the reservoir, y")
      call check_real(error, sum(abs(st%t1(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,2))), &
                      c * real(fx%G%iec - fx%G%isc + 1), thr=1.0e-13, more="nothing else changes, y")
    endif
    deallocate(st%OBC%segment(1)%tr_Reg, st%OBC%segment, st%OBC%segnum_u, st%OBC%segnum_v)
    deallocate(st%OBC)
    call end_case(fx, st)
  enddo ; enddo
end subroutine test_obc

end module MOM_tracer_advect_tests
