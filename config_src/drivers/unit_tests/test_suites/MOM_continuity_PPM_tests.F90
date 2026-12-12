! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the PPM layer continuity solver and of the MOM_continuity wrapper around it.
!!
!! The tests run on the shared grid of the test fixture, which a driver sets to an 8 x 6 x 5 Cartesian grid with
!! 100 km cells and 4 halo points.  As in the model, the grid is periodic in x and has walls to the north and
!! south, so the tests set the meridional velocity to zero on the walls, and fill the halos of the layer
!! thicknesses and velocities by wrapping them in x and copying the nearest interior value in y.
!!
!! Expected values come from limiting cases and exact properties of the scheme:
!!  - with no flow, or a uniform flow through uniform layers, the thicknesses do not change and the transports
!!    are exactly u*h*dy;
!!  - the flux form conserves the mass of each layer in a domain that is periodic in x and has walls in y;
!!  - the monotonic limiter turns a step profile into a first order upwind scheme, and the option to use first
!!    order upwind fluxes does so for any profile, so these are compared with the definition of upwind fluxes;
!!  - the monotonic limiter creates no new extrema, and the positive definite limiter keeps thin layers positive;
!!  - the edge thicknesses of the PPM reconstruction are exact for a quadratic profile, and the flux through a
!!    face is the integral of the parabola over the volume that crosses the face, with the marginal thickness
!!    equal to the value of the parabola at the edge of that volume;
!!  - the velocity that is found to give a prescribed transport gives that transport, as found by the other
!!    transport calculations, and the barotropic continuity coefficients give the transport for small changes
!!    in the barotropic velocity.
!! Results are compared in MKS units where that matters, so a run with dimensional rescaling tests dimensional
!! consistency.
module MOM_continuity_PPM_tests

use MOM_continuity, only : continuity, continuity_init, continuity_stencil, continuity_CS, continuity_fluxes
use MOM_continuity, only : continuity_adjust_vel, zonal_mass_flux, meridional_mass_flux
use MOM_continuity, only : zonal_edge_thickness, meridional_edge_thickness
use MOM_continuity, only : continuity_zonal_convergence, continuity_merdional_convergence
use MOM_continuity, only : zonal_flux_thickness, meridional_flux_thickness
use MOM_continuity, only : zonal_BT_mass_flux, meridional_BT_mass_flux
use MOM_continuity, only : set_continuity_loop_bounds, cont_loop_bounds_type
use MOM_continuity_PPM, only : PPM_limit_pos, PPM_limit_CW84, flux_elem, ratio_max
use MOM_grid, only : ocean_grid_type
use MOM_open_boundary, only : ocean_OBC_type, OBC_segment_type, OBC_segment_thickness_type
use MOM_open_boundary, only : OBC_DIRECTION_E, OBC_DIRECTION_W, OBC_DIRECTION_N, OBC_DIRECTION_S
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, check_int_array
use MOM_variables, only : BT_cont_type, porous_barrier_type
use MOM_verticalGrid, only : verticalGrid_type
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

#include <MOM_memory.h>

public :: collect_tests

real, parameter :: dt_s = 3000.0  !< The time step used for the tests [s]
real, parameter :: u_m_s = 8.0    !< The speed of the uniform flows, which have a CFL number of 0.24 [m s-1]
integer, parameter :: n_var = 4   !< The number of variants of the advection scheme that are tested
character(len=60), parameter :: variants(n_var) = [ character(len=60) :: &
    'CONTINUITY_NJBLOCK = 1', 'MONOTONIC_CONTINUITY = True', 'SIMPLE_2ND_PPM_CONTINUITY = True', &
    'UPWIND_1ST_CONTINUITY = True' ] !< The parameters that select the default (positive definite) scheme, the
                                     !! monotonic limiter, a 2nd order scheme and a 1st order upwind scheme

!> The model state and control structure that a test uses
type :: cont_state
  type(continuity_CS) :: CS                !< The control structure of the continuity solver
  type(ocean_OBC_type), pointer :: OBC => NULL() !< The open boundary structure, which is not associated
  type(porous_barrier_type) :: pbv         !< The porous barrier fractional open areas, which are all 1
  real, allocatable :: hin(:,:,:)          !< The initial layer thicknesses [H ~> m or kg m-2]
  real, allocatable :: h(:,:,:)            !< The final layer thicknesses [H ~> m or kg m-2]
  real, allocatable :: u(:,:,:)            !< Zonal velocity [L T-1 ~> m s-1]
  real, allocatable :: v(:,:,:)            !< Meridional velocity [L T-1 ~> m s-1]
  real, allocatable :: uh(:,:,:)           !< Zonal transport [H L2 T-1 ~> m3 s-1 or kg s-1]
  real, allocatable :: vh(:,:,:)           !< Meridional transport [H L2 T-1 ~> m3 s-1 or kg s-1]
  real, allocatable :: vr_u(:,:,:)         !< Fraction of zonal momentum that remains after viscosity [nondim]
  real, allocatable :: vr_v(:,:,:)         !< Fraction of meridional momentum that remains after viscosity [nondim]
end type cont_state

contains

!> Collect the tests of the continuity solver
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("stencil and loop bounds follow the scheme", test_stencil), &
    new_unittest("no flow leaves the thicknesses unchanged", test_no_flow), &
    new_unittest("uniform flow through uniform layers", test_uniform_flow), &
    new_unittest("layer mass is conserved", test_conservation), &
    new_unittest("monotonic limiter gives upwind fluxes at a step", test_step_upwind), &
    new_unittest("meridional step with walls", test_step_meridional), &
    new_unittest("first order upwind scheme agrees with its definition", test_upwind_first), &
    new_unittest("monotonic limiter creates no new extrema", test_monotonic), &
    new_unittest("thin layers stay positive", test_thin_layers), &
    new_unittest("PPM is more accurate than upwind for a smooth wave", test_accuracy), &
    new_unittest("edge thicknesses are exact for quadratic profiles", test_edges), &
    new_unittest("edge limiters", test_limiters), &
    new_unittest("flux through a face is the integral of the parabola", test_flux_elem), &
    new_unittest("transports found with a prescribed barotropic transport", test_uhbt), &
    new_unittest("transports that cannot be reached are limited by the CFL number", test_uhbt_limit), &
    new_unittest("adjusted velocities give the prescribed transports", test_adjust_vel), &
    new_unittest("continuity coefficients of uniform layers", test_BT_uniform), &
    new_unittest("continuity coefficients reproduce small barotropic changes", test_BT_fit), &
    new_unittest("open boundary segments", test_obc), &
    new_unittest("transports and vertical sums agree", test_fluxes), &
    new_unittest("convergence of the transports updates the thicknesses", test_convergence), &
    new_unittest("blocking the loops does not change the answers", test_blocks), &
    new_unittest("volume based CFL numbers agree on a uniform grid", test_vol_cfl) ]
end subroutine collect_tests

! ----------------------------------------------------------------------------------------------------------------
!  Helpers
! ----------------------------------------------------------------------------------------------------------------

!> Wrap a tracer point index into the computational domain, as the domain is periodic in x
integer function iw(G, i)
  type(ocean_grid_type), intent(in) :: G !< The grid
  integer,               intent(in) :: i !< An i-index, possibly in the halo

  iw = G%isc + modulo(i - G%isc, G%iec - G%isc + 1)
end function iw

!> Wrap a zonal face index into the computational domain, as the domain is periodic in x
integer function Iwf(G, I)
  type(ocean_grid_type), intent(in) :: G !< The grid
  integer,               intent(in) :: I !< An I-index, possibly in the halo

  Iwf = (G%isc-1) + modulo(I - (G%isc-1), G%iec - G%isc + 1)
end function Iwf

!> Clamp a j-index to the computational domain, which gives a zero gradient in the halos beyond the walls
integer function jc(G, j)
  type(ocean_grid_type), intent(in) :: G !< The grid
  integer,               intent(in) :: j !< A j-index, possibly in the halo

  jc = min(max(j, G%jsc), G%jec)
end function jc

!> The layer thickness of the test profiles at a point [H ~> m or kg m-2]
!!
!! The profiles are 1, a smooth variation in both directions; 2, a block of thick layers in x; 3, a block of
!! 100 m layers in x with all other layers a minimal thickness; 4, uniform in x and y but different for each
!! layer; 5, varying in y only; 6, the cell means of a sine wave in x; and 8, a block of thick layers in y.
real function h_prof(fx, kind, i, j, k)
  type(test_fixture_type), intent(in) :: fx   !< The model setup
  integer,                 intent(in) :: kind !< The profile
  integer,                 intent(in) :: i    !< The i-index
  integer,                 intent(in) :: j    !< The j-index
  integer,                 intent(in) :: k    !< The layer
  ! Local variables
  real :: hm   ! The thickness [m]
  real :: x, y ! The positions in cells from the western and southern edges of the computational domain [nondim]
  real :: pi   ! The ratio of the circumference of a circle to its diameter [nondim]
  real :: sinc ! The reduction in the amplitude of a sine wave for taking its mean over a cell [nondim]
  integer :: ni, nj ! The domain sizes

  ni = fx%G%iec - fx%G%isc + 1 ; nj = fx%G%jec - fx%G%jsc + 1
  pi = 4.0 * atan(1.0)
  x = real(iw(fx%G, i) - fx%G%isc) ; y = real(jc(fx%G, j) - fx%G%jsc)
  sinc = sin(pi/real(ni)) / (pi/real(ni))
  select case (kind)
    case (1) ; hm = 20.0 + 5.0*real(k) + 8.0*sin(2.0*pi*(x+0.5)/real(ni)) + 4.0*cos(pi*(y+0.5)/real(nj))
    case (2)
      hm = 10.0 * (1.0 + 0.1*real(k))
      if ((x >= 2.0) .and. (x <= 4.0)) hm = 40.0 * (1.0 + 0.1*real(k))
    case (3)
      hm = 0.0
      if ((x >= 2.0) .and. (x <= 4.0)) hm = 100.0
    case (4) ; hm = 10.0 * real(k)
    case (5) ; hm = 5.0 + 2.0*y + real(k)
    case (6) ; hm = 100.0 * (1.0 + 0.2*sinc*sin(2.0*pi*(x+0.5)/real(ni)))
    case (8)
      hm = 10.0
      if ((y >= 2.0) .and. (y <= 3.0)) hm = 40.0
    case default ; hm = 0.0
  end select
  h_prof = hm * fx%GV%m_to_H
  if (kind == 3) then
    if (hm == 0.0) h_prof = fx%GV%Angstrom_H
  endif
end function h_prof

!> The zonal velocity of the test profiles at a face [L T-1 ~> m s-1]
!!
!! The profiles are 1, zero; 2, uniform; 3, a periodic variation that changes sign; 4, positive with a variation;
!! 5, positive with a decrease with depth; and 6, uniform and negative.
real function u_prof(fx, kind, I, j, k)
  type(test_fixture_type), intent(in) :: fx   !< The model setup
  integer,                 intent(in) :: kind !< The profile
  integer,                 intent(in) :: I    !< The I-index
  integer,                 intent(in) :: j    !< The j-index
  integer,                 intent(in) :: k    !< The layer
  ! Local variables
  real :: um   ! The velocity [m s-1]
  real :: x    ! The position in cells from the face at the western edge of the computational domain [nondim]
  real :: y    ! The position in cells from the southern edge of the computational domain [nondim]
  real :: pi   ! The ratio of the circumference of a circle to its diameter [nondim]
  integer :: ni

  ni = fx%G%iec - fx%G%isc + 1
  pi = 4.0 * atan(1.0)
  x = real(Iwf(fx%G, I) - (fx%G%isc-1)) ; y = real(jc(fx%G, j) - fx%G%jsc)
  select case (kind)
    case (2) ; um = u_m_s
    case (3) ; um = u_m_s * sin(2.0*pi*(x+0.3)/real(ni)) * (1.0 + 0.05*y - 0.1*real(k-1))
    case (4) ; um = 6.0 + 3.0*sin(2.0*pi*(x+0.3)/real(ni)) + 0.2*real(k)
    case (5) ; um = u_m_s * (1.2 - 0.5*real(k-1)/real(fx%GV%ke-1)) + 0.1*sin(2.0*pi*(x+0.3)/real(ni))
    case (6) ; um = -u_m_s
    case default ; um = 0.0
  end select
  u_prof = um * fx%US%m_s_to_L_T
end function u_prof

!> The meridional velocity of the test profiles at a face, which is zero on the walls [L T-1 ~> m s-1]
!!
!! The profiles are 1, zero; 3, a variation that changes sign in x; 4, positive; 5, positive with a decrease with
!! depth; and 7, uniform and positive, including on the walls.
real function v_prof(fx, kind, i, J, k)
  type(test_fixture_type), intent(in) :: fx   !< The model setup
  integer,                 intent(in) :: kind !< The profile
  integer,                 intent(in) :: i    !< The i-index
  integer,                 intent(in) :: J    !< The J-index
  integer,                 intent(in) :: k    !< The layer
  ! Local variables
  real :: vm   ! The velocity [m s-1]
  real :: x    ! The position in cells from the western edge of the computational domain [nondim]
  real :: y    ! The position in cells from the southern wall [nondim]
  real :: pi   ! The ratio of the circumference of a circle to its diameter [nondim]
  integer :: ni, nj

  ni = fx%G%iec - fx%G%isc + 1 ; nj = fx%G%jec - fx%G%jsc + 1
  pi = 4.0 * atan(1.0)
  x = real(iw(fx%G, i) - fx%G%isc) ; y = real(J - (fx%G%jsc-1))
  select case (kind)
    case (3) ; vm = 6.0 * sin(pi*y/real(nj)) * cos(2.0*pi*(x+0.5)/real(ni)) * (1.0 - 0.1*real(k-1))
    case (4) ; vm = 5.0 * sin(pi*y/real(nj)) + 0.3
    case (5) ; vm = u_m_s * (1.2 - 0.5*real(k-1)/real(fx%GV%ke-1)) * sin(pi*y/real(nj))
    case (7) ; vm = u_m_s
    case default ; vm = 0.0
  end select
  if ((kind /= 7) .and. ((J <= fx%G%jsc-1) .or. (J >= fx%G%jec))) vm = 0.0
  v_prof = vm * fx%US%m_s_to_L_T
end function v_prof

!> The factor that converts a transport in [H L2 T-1 ~> m3 s-1 or kg s-1] to m3 s-1 [m3 s-1 H-1 L-2 T]
real function flux_to_mks(fx)
  type(test_fixture_type), intent(in) :: fx !< The model setup

  flux_to_mks = fx%GV%H_to_m * fx%US%L_to_m**2 * fx%US%s_to_T
end function flux_to_mks

!> Set up open boundary segments on faces in the interior of the domain, with the components that the continuity
!! solver uses.  The zonal segments are at faces I = isc (eastern, with a thickness reservoir), isc+2 (eastern),
!! isc+4 (western, with a reservoir), isc+6 (western) and isc+5 (specified transport), on all rows of the domain.
!! The meridional segments are at faces J = jsc (northern, with a reservoir), jsc+1 (northern), jsc+3 (southern,
!! with a reservoir), jsc+4 (southern) and jsc+2 (specified transport), on all columns of the domain.
subroutine build_obc(fx, OBC)
  type(test_fixture_type), intent(in) :: fx  !< The model setup
  type(ocean_OBC_type),    pointer    :: OBC !< The open boundary structure, which is allocated here
  ! Local variables
  integer, parameter :: seg_face(10) = [0, 2, 4, 6, 5, 0, 1, 3, 4, 2] ! The offsets of the segment faces
  integer, parameter :: seg_dir(10) = [OBC_DIRECTION_E, OBC_DIRECTION_E, OBC_DIRECTION_W, OBC_DIRECTION_W, &
      OBC_DIRECTION_E, OBC_DIRECTION_N, OBC_DIRECTION_N, OBC_DIRECTION_S, OBC_DIRECTION_S, OBC_DIRECTION_N]
        ! The directions of the segments
  logical, parameter :: seg_reg(10) = [.true., .false., .true., .false., .false., &
                                       .true., .false., .true., .false., .false.] ! Segments with reservoirs
  logical, parameter :: seg_spec(10) = [.false., .false., .false., .false., .true., &
                                        .false., .false., .false., .false., .true.] ! Specified segments
  integer :: n, i, j, k, f

  allocate(OBC)
  OBC%OBC_pe = .true. ; OBC%number_of_segments = 10
  OBC%open_u_BCs_exist_globally = .true. ; OBC%open_v_BCs_exist_globally = .true.
  OBC%specified_u_BCs_exist_globally = .true. ; OBC%specified_v_BCs_exist_globally = .true.
  OBC%Flather_u_BCs_exist_globally = .false. ; OBC%Flather_v_BCs_exist_globally = .false.
  allocate(OBC%segment(10))
  allocate(OBC%segnum_u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed), source=0)
  allocate(OBC%segnum_v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB), source=0)
  do n=1,10
    associate (seg => OBC%segment(n))
      seg%on_pe = .true. ; seg%direction = seg_dir(n) ; seg%specified = seg_spec(n) ; seg%open = .not.seg_spec(n)
      seg%is_E_or_W = (n <= 5) ; seg%is_N_or_S = (n > 5)
      seg%Flather = .false.
      if (n <= 5) then
        f = fx%G%isc + seg_face(n)
        seg%HI%IsdB = f ; seg%HI%jsd = fx%G%jsc ; seg%HI%jed = fx%G%jec
        do j=fx%G%jsc,fx%G%jec
          OBC%segnum_u(f,j) = n ; if (seg_dir(n) == OBC_DIRECTION_W) OBC%segnum_u(f,j) = -n
        enddo
      else
        f = fx%G%jsc + seg_face(n)
        seg%HI%JsdB = f ; seg%HI%isd = fx%G%isc ; seg%HI%ied = fx%G%iec
        do i=fx%G%isc,fx%G%iec
          OBC%segnum_v(i,f) = n ; if (seg_dir(n) == OBC_DIRECTION_S) OBC%segnum_v(i,f) = -n
        enddo
      endif
      if (seg_reg(n)) then
        allocate(seg%h_Reg)
        allocate(seg%h_Reg%h_res(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,fx%GV%ke), source=30.0*fx%GV%m_to_H)
      endif
      if (seg_spec(n)) then
        ! A transport of 3.1e6 m3 s-1 in the top layer, and 1e5 m3 s-1 more in each layer below, with a velocity of
        ! 0.11 m s-1 in the top layer and 0.01 m s-1 more in each layer below
        if (n <= 5) then
          allocate(seg%normal_vel(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,fx%GV%ke), source=0.0)
          allocate(seg%normal_trans(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,fx%GV%ke), source=0.0)
        else
          allocate(seg%normal_vel(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,fx%GV%ke), source=0.0)
          allocate(seg%normal_trans(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,fx%GV%ke), source=0.0)
        endif
        do k=1,fx%GV%ke
          seg%normal_vel(:,:,k) = (0.1 + 0.01*real(k)) * fx%US%m_s_to_L_T
          seg%normal_trans(:,:,k) = (3.0e6 + 1.0e5*real(k)) / flux_to_mks(fx)
        enddo
      endif
    end associate
  enddo
end subroutine build_obc

!> Set up the model with the parameters of a test and allocate its state, which is all zero
subroutine init_cont(fx, st, name, lines, with_obc)
  type(test_fixture_type), target, intent(inout) :: fx !< The model setup
  type(cont_state),        intent(out)   :: st    !< The state
  character(len=*),        intent(in)    :: name  !< A name for the test
  character(len=*), optional, intent(in) :: lines(:) !< Lines of MOM_input text for the test
  logical,          optional, intent(in) :: with_obc !< If true, set up open boundary segments
  ! Local variables
  integer :: isd, ied, jsd, jed, IsdB, IedB, JsdB, JedB, nz

  call test_fixture_init(fx, name, lines)
  if (present(with_obc)) then ; if (with_obc) call build_obc(fx, st%OBC) ; endif
  call continuity_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, st%CS, st%OBC)
  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed
  IsdB = fx%G%IsdB ; IedB = fx%G%IedB ; JsdB = fx%G%JsdB ; JedB = fx%G%JedB ; nz = fx%GV%ke
  allocate(st%hin(isd:ied,jsd:jed,nz), source=0.0)
  allocate(st%h(isd:ied,jsd:jed,nz), source=0.0)
  allocate(st%u(IsdB:IedB,jsd:jed,nz), source=0.0)
  allocate(st%v(isd:ied,JsdB:JedB,nz), source=0.0)
  allocate(st%uh(IsdB:IedB,jsd:jed,nz), source=0.0)
  allocate(st%vh(isd:ied,JsdB:JedB,nz), source=0.0)
  allocate(st%vr_u(IsdB:IedB,jsd:jed,nz), source=1.0)
  allocate(st%vr_v(isd:ied,JsdB:JedB,nz), source=1.0)
  allocate(st%pbv%por_face_areaU(IsdB:IedB,jsd:jed,nz), source=1.0)
  allocate(st%pbv%por_face_areaV(isd:ied,JsdB:JedB,nz), source=1.0)
end subroutine init_cont

!> Set the thicknesses and velocities from the profiles, in all of the halos as well as the computational domain
subroutine set_fields(fx, st, hk, uk, vk)
  type(test_fixture_type), intent(in)    :: fx !< The model setup
  type(cont_state),        intent(inout) :: st !< The state
  integer,                 intent(in)    :: hk !< The thickness profile
  integer,                 intent(in)    :: uk !< The zonal velocity profile
  integer,                 intent(in)    :: vk !< The meridional velocity profile
  integer :: i, j, k

  do k=1,fx%GV%ke
    do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
      st%hin(i,j,k) = h_prof(fx, hk, i, j, k)
    enddo ; enddo
    do j=fx%G%jsd,fx%G%jed ; do i=fx%G%IsdB,fx%G%IedB
      st%u(i,j,k) = u_prof(fx, uk, i, j, k)
    enddo ; enddo
    do j=fx%G%JsdB,fx%G%JedB ; do i=fx%G%isd,fx%G%ied
      st%v(i,j,k) = v_prof(fx, vk, i, j, k)
    enddo ; enddo
  enddo
  st%h(:,:,:) = st%hin(:,:,:)
end subroutine set_fields

!> Time step the thicknesses with the continuity solver, advecting first in x (first_dir=0) or y (first_dir=1)
subroutine run_cont(fx, st, first_dir)
  type(test_fixture_type), intent(inout) :: fx !< The model setup
  type(cont_state),        intent(inout) :: st !< The state
  integer,                 intent(in)    :: first_dir !< 0 to advect in x first or 1 to advect in y first
  integer :: old_dir ! The direction setting of the grid

  old_dir = fx%G%first_direction ; fx%G%first_direction = first_dir
  call continuity(st%u, st%v, st%hin, st%h, st%uh, st%vh, dt_s*fx%US%s_to_T, fx%G, fx%GV, fx%US, st%CS, st%OBC, &
                  st%pbv)
  fx%G%first_direction = old_dir
end subroutine run_cont

!> The mass of a layer in the computational domain [H L2 ~> m3 or kg]
real function layer_mass(fx, h, k)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  real,                    intent(in) :: h(fx%G%isd:,fx%G%jsd:,:) !< Layer thicknesses [H ~> m or kg m-2]
  integer,                 intent(in) :: k  !< The layer
  integer :: i, j

  layer_mass = 0.0
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    layer_mass = layer_mass + h(i,j,k) * fx%G%areaT(i,j)
  enddo ; enddo
end function layer_mass

!> The largest absolute difference between two arrays, which are sections of the same size [A]
real function max_diff(a, b)
  real, intent(in) :: a(:,:,:) !< The first array [A]
  real, intent(in) :: b(:,:,:) !< The second array [A]

  max_diff = maxval(abs(a - b))
end function max_diff

!> The reference first order upwind zonal transports and updated thicknesses, for the tracer points
!! i0:i1 and rows j0:j1
subroutine ref_upwind_x(G, GV, h, u, dt, hn, uh, i0, i1, j0, j1)
  type(ocean_grid_type),   intent(in)    :: G  !< The grid
  type(verticalGrid_type), intent(in)    :: GV !< The vertical grid
  real, dimension(SZI_(G),SZJ_(G),SZK_(GV)),  intent(in)    :: h  !< Initial thicknesses [H ~> m or kg m-2]
  real, dimension(SZIB_(G),SZJ_(G),SZK_(GV)), intent(in)    :: u  !< Zonal velocity [L T-1 ~> m s-1]
  real,                    intent(in)    :: dt !< The time step [T ~> s]
  real, dimension(SZI_(G),SZJ_(G),SZK_(GV)),  intent(inout) :: hn !< Updated thicknesses [H ~> m or kg m-2]
  real, dimension(SZIB_(G),SZJ_(G),SZK_(GV)), intent(inout) :: uh !< Transports [H L2 T-1 ~> m3 s-1 or kg s-1]
  integer,                 intent(in)    :: i0 !< The first tracer point to update
  integer,                 intent(in)    :: i1 !< The last tracer point to update
  integer,                 intent(in)    :: j0 !< The first row to update
  integer,                 intent(in)    :: j1 !< The last row to update
  integer :: i, j, k

  do k=1,GV%ke ; do j=j0,j1
    do i=i0-1,i1
      if (u(i,j,k) > 0.0) then ; uh(i,j,k) = (G%dy_Cu(i,j) * u(i,j,k)) * h(i,j,k)
      elseif (u(i,j,k) < 0.0) then ; uh(i,j,k) = (G%dy_Cu(i,j) * u(i,j,k)) * h(i+1,j,k)
      else ; uh(i,j,k) = 0.0 ; endif
    enddo
    do i=i0,i1
      hn(i,j,k) = h(i,j,k) - (dt * G%IareaT(i,j)) * (uh(i,j,k) - uh(i-1,j,k))
    enddo
  enddo ; enddo
end subroutine ref_upwind_x

!> The reference first order upwind meridional transports and updated thicknesses, for the tracer points
!! i0:i1 and rows j0:j1
subroutine ref_upwind_y(G, GV, h, v, dt, hn, vh, i0, i1, j0, j1)
  type(ocean_grid_type),   intent(in)    :: G  !< The grid
  type(verticalGrid_type), intent(in)    :: GV !< The vertical grid
  real, dimension(SZI_(G),SZJ_(G),SZK_(GV)),  intent(in)    :: h  !< Initial thicknesses [H ~> m or kg m-2]
  real, dimension(SZI_(G),SZJB_(G),SZK_(GV)), intent(in)    :: v  !< Meridional velocity [L T-1 ~> m s-1]
  real,                    intent(in)    :: dt !< The time step [T ~> s]
  real, dimension(SZI_(G),SZJ_(G),SZK_(GV)),  intent(inout) :: hn !< Updated thicknesses [H ~> m or kg m-2]
  real, dimension(SZI_(G),SZJB_(G),SZK_(GV)), intent(inout) :: vh !< Transports [H L2 T-1 ~> m3 s-1 or kg s-1]
  integer,                 intent(in)    :: i0 !< The first column to update
  integer,                 intent(in)    :: i1 !< The last column to update
  integer,                 intent(in)    :: j0 !< The first tracer point row to update
  integer,                 intent(in)    :: j1 !< The last tracer point row to update
  integer :: i, j, k

  do k=1,GV%ke
    do j=j0-1,j1 ; do i=i0,i1
      if (v(i,j,k) > 0.0) then ; vh(i,j,k) = (G%dx_Cv(i,j) * v(i,j,k)) * h(i,j,k)
      elseif (v(i,j,k) < 0.0) then ; vh(i,j,k) = (G%dx_Cv(i,j) * v(i,j,k)) * h(i,j+1,k)
      else ; vh(i,j,k) = 0.0 ; endif
    enddo ; enddo
    do j=j0,j1 ; do i=i0,i1
      hn(i,j,k) = h(i,j,k) - (dt * G%IareaT(i,j)) * (vh(i,j,k) - vh(i,j-1,k))
    enddo ; enddo
  enddo
end subroutine ref_upwind_y

! ----------------------------------------------------------------------------------------------------------------
!  Tests
! ----------------------------------------------------------------------------------------------------------------

!> The stencil is 3, 2 or 1 points for the default, simple 2nd order and upwind schemes, and the loop bounds are
!! the computational domain plus the stencil where it is requested
subroutine test_stencil(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(cont_state) :: st ! The state
  type(cont_loop_bounds_type) :: LB ! The loop bounds
  integer, parameter :: expected(n_var) = [3, 3, 2, 1] ! The stencil widths of the variants
  character(len=40) :: name
  integer :: n

  do n=1,n_var
    write(name, '("cont_stencil_",i0)') n
    call init_cont(fx, st, name, variants(n:n))
    call check(error, continuity_stencil(st%CS), expected(n), more="stencil of "//trim(variants(n)))
    LB = set_continuity_loop_bounds(fx%G, st%CS, i_stencil=.true., j_stencil=.false.)
    call check_int_array(error, [LB%ish, LB%ieh, LB%jsh, LB%jeh], &
               [fx%G%isc-expected(n), fx%G%iec+expected(n), fx%G%jsc, fx%G%jec], more="bounds with an i stencil")
    LB = set_continuity_loop_bounds(fx%G, st%CS, i_stencil=.false., j_stencil=.true.)
    call check_int_array(error, [LB%ish, LB%ieh, LB%jsh, LB%jeh], &
               [fx%G%isc, fx%G%iec, fx%G%jsc-expected(n), fx%G%jec+expected(n)], more="bounds with a j stencil")
    LB = set_continuity_loop_bounds(fx%G, st%CS)
    call check_int_array(error, [LB%ish, LB%ieh, LB%jsh, LB%jeh], [fx%G%isc, fx%G%iec, fx%G%jsc, fx%G%jec], &
               more="bounds with no stencil")
    call test_fixture_end(fx)
  enddo
end subroutine test_stencil

!> With zero velocities the thicknesses are unchanged and the transports are zero, for every scheme and order
subroutine test_no_flow(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(cont_state) :: st ! The state
  character(len=40) :: name
  integer :: n, dir, is, ie, js, je

  do n=1,n_var ; do dir=0,1
    write(name, '("cont_noflow_",i0,"_",i0)') n, dir
    call init_cont(fx, st, name, variants(n:n))
    call set_fields(fx, st, 1, 1, 1)
    call run_cont(fx, st, dir)
    is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
    call check_real(error, max_diff(st%h(is:ie,js:je,:), st%hin(is:ie,js:je,:)), 0.0, &
                    more="thickness change with no flow, "//trim(variants(n)))
    call check_real(error, maxval(abs(st%uh(is-1:ie,js:je,:))) + maxval(abs(st%vh(is:ie,js-1:je,:))), 0.0, &
                    more="transport with no flow, "//trim(variants(n)))
    call test_fixture_end(fx)
  enddo ; enddo
end subroutine test_no_flow

!> A uniform zonal flow through layers that are uniform in x does not change the thicknesses, and the transport is
!! exactly u*h*dy, in every scheme and order of the directions
subroutine test_uniform_flow(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(cont_state) :: st ! The state
  real :: uh_exp(5) ! The expected transport of each layer [H L2 T-1 ~> m3 s-1 or kg s-1]
  real :: err_uh ! The largest difference in the transport [H L2 T-1 ~> m3 s-1 or kg s-1]
  character(len=40) :: name
  integer :: n, dir, i, j, k, is, ie, js, je

  do n=1,n_var ; do dir=0,1
    write(name, '("cont_uniform_",i0,"_",i0)') n, dir
    call init_cont(fx, st, name, variants(n:n))
    ! Layers that vary in y and from layer to layer, with a uniform zonal flow and no meridional flow
    call set_fields(fx, st, 5, 2, 1)
    call run_cont(fx, st, dir)
    is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
    call check_real(error, max_diff(st%h(is:ie,js:je,:), st%hin(is:ie,js:je,:)), 0.0, thr=1.0e-13*maxval(st%hin), &
                    more="thickness change with uniform flow, "//trim(variants(n)))
    err_uh = 0.0
    do k=1,fx%GV%ke ; do j=js,je ; do i=is-1,ie
      uh_exp(k) = (u_m_s*fx%US%m_s_to_L_T) * fx%G%dy_Cu(i,j) * st%hin(is,j,k)
      err_uh = max(err_uh, abs(st%uh(i,j,k) - uh_exp(k)))
    enddo ; enddo ; enddo
    call check_real(error, err_uh, 0.0, thr=1.0e-12*maxval(abs(uh_exp)), &
                    more="transport u*h*dy, "//trim(variants(n)))
    call test_fixture_end(fx)
  enddo ; enddo
end subroutine test_uniform_flow

!> The mass of each layer is conserved by a step with flows through the periodic boundaries and zero meridional
!! flow through the walls, whatever the velocity profile and scheme, and no transport crosses the walls
subroutine test_conservation(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(cont_state) :: st ! The state
  character(len=40) :: name
  integer :: n, dir, k, uk

  do n=1,n_var ; do dir=0,1 ; do uk=3,4
    write(name, '("cont_conserve_",i0,"_",i0,"_",i0)') n, dir, uk
    call init_cont(fx, st, name, variants(n:n))
    call set_fields(fx, st, 1, uk, 3)
    call run_cont(fx, st, dir)
    do k=1,fx%GV%ke
      call check_real(error, layer_mass(fx, st%h, k), layer_mass(fx, st%hin, k), rel=.true., thr=1.0e-12, &
                      more="layer mass, "//trim(variants(n)))
    enddo
    call check(error, minval(st%h(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:)) > 0.0, &
               more="thickness is positive, "//trim(variants(n)))
    call check_real(error, maxval(abs(st%vh(fx%G%isc:fx%G%iec,fx%G%jsc-1,:))) + &
                    maxval(abs(st%vh(fx%G%isc:fx%G%iec,fx%G%jec,:))), 0.0, more="transport through the walls")
    call test_fixture_end(fx)
  enddo ; enddo ; enddo
end subroutine test_conservation

!> A block of thick layers is advected east or west by a monotonic scheme as it would be by first order upwind
!! fluxes, because the limiter flattens every cell next to a step, so h(i) - CFL (h(i) - h(i-1)) for eastward flow
subroutine test_step_upwind(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(cont_state) :: st ! The state
  real, allocatable :: hn(:,:,:), uh(:,:,:) ! The expected thicknesses [H ~> m or kg m-2] and
                                         ! transports [H L2 T-1 ~> m3 s-1 or kg s-1]
  character(len=40) :: name
  integer :: dir, uk, is, ie, js, je

  do uk=2,6,4 ; do dir=0,1
    write(name, '("cont_step_",i0,"_",i0)') uk, dir
    call init_cont(fx, st, name, [character(len=60) :: 'MONOTONIC_CONTINUITY = True'])
    call set_fields(fx, st, 2, uk, 1)
    call run_cont(fx, st, dir)
    is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
    allocate(hn, source=st%hin) ; allocate(uh, source=st%uh)
    call ref_upwind_x(fx%G, fx%GV, st%hin, st%u, dt_s*fx%US%s_to_T, hn, uh, is, ie, js, je)
    call check_real(error, max_diff(st%h(is:ie,js:je,:), hn(is:ie,js:je,:)), 0.0, thr=1.0e-12*maxval(st%hin), &
                    more="thickness of an advected step")
    call check_real(error, max_diff(st%uh(is-1:ie,js:je,:), uh(is-1:ie,js:je,:)), 0.0, &
                    thr=1.0e-12*maxval(abs(uh)), more="transport of an advected step")
    ! The thick block is at i = 3 to 5, so with eastward flow cell 6 gains and cell 3 loses thickness
    if (uk == 2) then
      call check(error, st%h(is+5,js,1) > st%hin(is+5,js,1), more="cell downstream of the block gains thickness")
      call check(error, st%h(is+2,js,1) < st%hin(is+2,js,1), more="upstream edge of the block loses thickness")
    else
      call check(error, st%h(is+1,js,1) > st%hin(is+1,js,1), more="cell west of the block gains thickness")
      call check(error, st%h(is+4,js,1) < st%hin(is+4,js,1), more="downstream edge of the block loses thickness")
    endif
    deallocate(hn, uh)
    call test_fixture_end(fx)
  enddo ; enddo
end subroutine test_step_upwind

!> A block of thick layers in y is advected north by a monotonic scheme as by first order upwind fluxes, with no
!! flow through the walls
subroutine test_step_meridional(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(cont_state) :: st ! The state
  real, allocatable :: hn(:,:,:), vh(:,:,:) ! The expected thicknesses [H ~> m or kg m-2] and
                                         ! transports [H L2 T-1 ~> m3 s-1 or kg s-1]
  character(len=40) :: name
  integer :: dir, is, ie, js, je

  do dir=0,1
    write(name, '("cont_stepy_",i0)') dir
    call init_cont(fx, st, name, [character(len=60) :: 'MONOTONIC_CONTINUITY = True'])
    call set_fields(fx, st, 8, 1, 4)
    call run_cont(fx, st, dir)
    is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
    allocate(hn, source=st%hin) ; allocate(vh, source=st%vh)
    call ref_upwind_y(fx%G, fx%GV, st%hin, st%v, dt_s*fx%US%s_to_T, hn, vh, is, ie, js, je)
    call check_real(error, max_diff(st%h(is:ie,js:je,:), hn(is:ie,js:je,:)), 0.0, thr=1.0e-12*maxval(st%hin), &
                    more="thickness of a step advected in y")
    call check_real(error, max_diff(st%vh(is:ie,js-1:je,:), vh(is:ie,js-1:je,:)), 0.0, &
                    thr=1.0e-12*maxval(abs(vh)), more="transport of a step advected in y")
    call check_real(error, maxval(abs(st%vh(is:ie,js-1,:))) + maxval(abs(st%vh(is:ie,je,:))), 0.0, &
                    more="no transport through the walls")
    ! The block is at rows 3 and 4, so with northward flow row 5 gains thickness and row 3 loses it
    call check(error, st%h(is,js+4,1) > st%hin(is,js+4,1), more="row north of the block gains thickness")
    call check(error, st%h(is,js+2,1) < st%hin(is,js+2,1), more="southern edge of the block loses thickness")
    deallocate(hn, vh)
    call test_fixture_end(fx)
  enddo
end subroutine test_step_meridional

!> With first order upwind fluxes, any profile is advected as the definition of upwind fluxes gives, for
!! velocities that change sign and in both orders of the directions
subroutine test_upwind_first(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(cont_state) :: st ! The state
  real, allocatable :: hx(:,:,:), hy(:,:,:), uh(:,:,:), vh(:,:,:) ! The expected intermediate and final thicknesses
                                  ! [H ~> m or kg m-2] and transports [H L2 T-1 ~> m3 s-1 or kg s-1]
  real :: dt ! The time step [T ~> s]
  integer :: dir, is, ie, js, je

  do dir=0,1
    call init_cont(fx, st, "cont_upwind", [character(len=60) :: 'UPWIND_1ST_CONTINUITY = True'])
    call set_fields(fx, st, 1, 3, 3)
    call run_cont(fx, st, dir)
    dt = dt_s * fx%US%s_to_T
    is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
    allocate(hx, source=st%hin) ; allocate(hy, source=st%hin) ; allocate(uh, source=st%uh) ; allocate(vh, source=st%vh)
    if (dir == 0) then
      call ref_upwind_x(fx%G, fx%GV, st%hin, st%u, dt, hx, uh, is, ie, js-1, je+1)
      call ref_upwind_y(fx%G, fx%GV, hx, st%v, dt, hy, vh, is, ie, js, je)
      call check_real(error, max_diff(st%uh(is-1:ie,js:je,:), uh(is-1:ie,js:je,:)), 0.0, &
                      thr=1.0e-12*maxval(abs(uh)), more="zonal transport, x first")
      call check_real(error, max_diff(st%vh(is:ie,js-1:je,:), vh(is:ie,js-1:je,:)), 0.0, &
                      thr=1.0e-12*maxval(abs(uh)), more="meridional transport, x first")
    else
      call ref_upwind_y(fx%G, fx%GV, st%hin, st%v, dt, hy, vh, is-1, ie+1, js, je)
      call ref_upwind_x(fx%G, fx%GV, hy, st%u, dt, hx, uh, is, ie, js, je)
      call check_real(error, max_diff(st%uh(is-1:ie,js:je,:), uh(is-1:ie,js:je,:)), 0.0, &
                      thr=1.0e-12*maxval(abs(uh)), more="zonal transport, y first")
      call check_real(error, max_diff(st%vh(is:ie,js-1:je,:), vh(is:ie,js-1:je,:)), 0.0, &
                      thr=1.0e-12*maxval(abs(uh)), more="meridional transport, y first")
    endif
    ! The result of the second step is the thickness that the solver returns
    if (dir == 0) then
      call check_real(error, max_diff(st%h(is:ie,js:je,:), hy(is:ie,js:je,:)), 0.0, &
                      thr=1.0e-12*maxval(st%hin), more="thickness after upwind steps, x first")
    else
      call check_real(error, max_diff(st%h(is:ie,js:je,:), hx(is:ie,js:je,:)), 0.0, &
                      thr=1.0e-12*maxval(st%hin), more="thickness after upwind steps, y first")
    endif
    deallocate(hx, hy, uh, vh)
    call test_fixture_end(fx)
  enddo
end subroutine test_upwind_first

!> A monotonic scheme creates no new extrema when it advects smooth profiles and steps with a uniform flow
subroutine test_monotonic(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(cont_state) :: st ! The state
  character(len=40) :: name
  integer :: hk, uk, is, ie, js, je, k

  do hk=2,6,4 ; do uk=2,6,4
    write(name, '("cont_mono_",i0,"_",i0)') hk, uk
    call init_cont(fx, st, name, [character(len=60) :: 'MONOTONIC_CONTINUITY = True'])
    call set_fields(fx, st, hk, uk, 1)
    call run_cont(fx, st, 0)
    is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
    do k=1,fx%GV%ke
      call check_real(error, min(minval(st%h(is:ie,js:je,k)) - minval(st%hin(is:ie,js:je,k)), 0.0), 0.0, &
                      thr=1.0e-12*maxval(st%hin), more="new minimum created by monotonic scheme")
      call check_real(error, max(maxval(st%h(is:ie,js:je,k)) - maxval(st%hin(is:ie,js:je,k)), 0.0), 0.0, &
                      thr=1.0e-12*maxval(st%hin), more="new maximum created by monotonic scheme")
    enddo
    call test_fixture_end(fx)
  enddo ; enddo
end subroutine test_monotonic

!> Layers that are nearly vanished next to thick layers stay positive and conserve mass with the default positive
!! definite scheme, as the limiter keeps the parabolas above the minimum thickness, in uniform and varying flows
subroutine test_thin_layers(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(cont_state) :: st ! The state
  character(len=40) :: name
  integer :: uk, dir, n, k, is, ie, js, je

  do n=1,2 ; do uk=2,3 ; do dir=0,1
    write(name, '("cont_thin_",i0,"_",i0,"_",i0)') n, uk, dir
    call init_cont(fx, st, name, variants(n:n))
    call set_fields(fx, st, 3, uk, 1)
    call run_cont(fx, st, dir)
    is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
    do k=1,fx%GV%ke
      call check_real(error, layer_mass(fx, st%h, k), layer_mass(fx, st%hin, k), rel=.true., thr=1.0e-12, &
                      more="mass of thin layers is conserved, "//trim(variants(n)))
    enddo
    call check(error, minval(st%h(is:ie,js:je,:)) >= fx%GV%Angstrom_H, &
               more="no thickness is below the minimum, "//trim(variants(n)))
    call test_fixture_end(fx)
  enddo ; enddo ; enddo
end subroutine test_thin_layers

!> For the smooth wave of 8 cells the PPM schemes follow the exact translation of the cell means more closely than
!! the first order upwind scheme, which has numerical diffusion of order CFL (1 - CFL) / 2 times the curvature
subroutine test_accuracy(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(cont_state) :: st ! The state
  real :: pi ! The ratio of the circumference of a circle to its diameter [nondim]
  real :: cfl ! The CFL number of the uniform flow [nondim]
  real :: sinc ! The reduction in the amplitude of the sine wave for taking its mean over a cell [nondim]
  real :: h_ex ! The exact cell mean after the step [H ~> m or kg m-2]
  real :: err(n_var) ! The largest error of each scheme [H ~> m or kg m-2]
  real :: m_to_H ! The conversion from m to thickness units [H m-1 ~> 1 or kg m-3]
  character(len=40) :: name
  integer :: n, i, j, k, ni

  pi = 4.0 * atan(1.0)
  err(:) = 0.0
  do n=1,n_var
    write(name, '("cont_accuracy_",i0)') n
    call init_cont(fx, st, name, variants(n:n))
    ni = fx%G%iec - fx%G%isc + 1
    m_to_H = fx%GV%m_to_H
    cfl = u_m_s * dt_s / 1.0e5
    sinc = sin(pi/real(ni)) / (pi/real(ni))
    call set_fields(fx, st, 6, 2, 1)
    call run_cont(fx, st, 0)
    do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      ! The mean of a sine wave over a cell that has moved by CFL cells
      h_ex = (100.0 * fx%GV%m_to_H) * (1.0 + 0.2*sinc*sin(2.0*pi*(real(i-fx%G%isc)+0.5-cfl)/real(ni)))
      err(n) = max(err(n), abs(st%h(i,j,k) - h_ex))
    enddo ; enddo ; enddo
    call test_fixture_end(fx)
  enddo
  call check(error, err(4) > 1.0e-2*m_to_H, more="upwind scheme is diffusive for a wave of 8 cells")
  call check(error, err(1) < 0.6*err(4), more="PPM error is smaller than the upwind error")
  call check(error, err(3) < 0.25*err(4), more="2nd order scheme error is much smaller than the upwind error")
  ! The monotonic limiter flattens the cells at the extrema of the wave, where the error is largest, so there it
  ! has the error of the upwind scheme
  call check(error, err(2) <= err(4)*(1.0 + 1.0e-9), more="monotonic scheme is no worse than the upwind scheme")
end subroutine test_accuracy

!> The reconstructed edge thicknesses are exact for a quadratic profile, with h_W = c (x**2 - x + 1/6) and
!! h_E = c (x**2 + x + 1/6) for the cell means c x**2, or h -+ b/2 for a linear profile.  The simple 2nd order
!! scheme has the mean of neighboring cells, and the upwind scheme has the cell mean.
subroutine test_edges(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(cont_state) :: st ! The state
  real, allocatable :: hW(:,:,:), hE(:,:,:), hS(:,:,:), hN(:,:,:) ! Edge thicknesses [H ~> m or kg m-2]
  real :: c, x ! The coefficient of the profile [m] and the position
  real :: eW, eE ! The expected edge thicknesses [m]
  real :: err_x, err_y ! The largest errors of the edge thicknesses [H ~> m or kg m-2]
  character(len=40) :: name
  integer :: n, i, j, k

  c = 0.05
  do n=1,n_var
    write(name, '("cont_edges_",i0)') n
    call init_cont(fx, st, name, variants(n:n))
    allocate(hW, source=st%hin) ; allocate(hE, source=st%hin)
    allocate(hS, source=st%hin) ; allocate(hN, source=st%hin)
    ! Quadratic profiles in x and, for the meridional edges, in y (the profiles have the same coefficient)
    do k=1,fx%GV%ke ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
      st%hin(i,j,k) = (c * (real(i) + 10.0)**2) * fx%GV%m_to_H
    enddo ; enddo ; enddo
    call zonal_edge_thickness(st%hin, hW, hE, fx%G, fx%GV, fx%US, st%CS, st%OBC)
    err_x = 0.0
    do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      x = real(i) + 10.0
      select case (n)
        case (3) ; eW = c*(x**2 - x + 0.5) ; eE = c*(x**2 + x + 0.5)
        case (4) ; eW = c*x**2 ; eE = c*x**2
        case default ; eW = c*(x**2 - x + 1.0/6.0) ; eE = c*(x**2 + x + 1.0/6.0)
      end select
      err_x = max(err_x, abs(hW(i,j,k) - eW*fx%GV%m_to_H), abs(hE(i,j,k) - eE*fx%GV%m_to_H))
    enddo ; enddo ; enddo
    call check_real(error, err_x, 0.0, thr=1.0e-12*c*400.0*fx%GV%m_to_H, more="zonal edges, "//trim(variants(n)))

    do k=1,fx%GV%ke ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
      st%hin(i,j,k) = (c * (real(j) + 10.0)**2) * fx%GV%m_to_H
    enddo ; enddo ; enddo
    call meridional_edge_thickness(st%hin, hS, hN, fx%G, fx%GV, fx%US, st%CS, st%OBC)
    err_y = 0.0
    ! The cells next to the walls are excluded because the reconstruction is flattened there
    do k=1,fx%GV%ke ; do j=fx%G%jsc+2,fx%G%jec-2 ; do i=fx%G%isc,fx%G%iec
      x = real(j) + 10.0
      select case (n)
        case (3) ; eW = c*(x**2 - x + 0.5) ; eE = c*(x**2 + x + 0.5)
        case (4) ; eW = c*x**2 ; eE = c*x**2
        case default ; eW = c*(x**2 - x + 1.0/6.0) ; eE = c*(x**2 + x + 1.0/6.0)
      end select
      err_y = max(err_y, abs(hS(i,j,k) - eW*fx%GV%m_to_H), abs(hN(i,j,k) - eE*fx%GV%m_to_H))
    enddo ; enddo ; enddo
    call check_real(error, err_y, 0.0, thr=1.0e-12*c*400.0*fx%GV%m_to_H, more="meridional edges, "//trim(variants(n)))
    deallocate(hW, hE, hS, hN)
    call test_fixture_end(fx)
  enddo
end subroutine test_edges

!> The positive definite and the monotonic limiters of the edge thicknesses change the parabolas as documented
subroutine test_limiters(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  real, allocatable :: h(:,:,:), hL(:,:,:), hR(:,:,:) ! Thicknesses and edge thicknesses [H ~> m or kg m-2]
  integer :: is, js

  call test_fixture_init(fx, "cont_limiters")
  allocate(h(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,fx%GV%ke), source=0.0)
  allocate(hL, source=h) ; allocate(hR, source=h)
  is = fx%G%isc ; js = fx%G%jsc

  ! The limiters are homogeneous in the thickness, so the cases are given as plain numbers.
  ! Positive definite limiter, with a minimum thickness of 0.8, on the 6 cells from isc, limited to isc+4.
  ! A: the parabola with edges of 2 and a mean of 1 has a minimum of 0.5 at its center, below the limit, so its
  !    curvature is scaled by 12 curv (h - h_min) / (curv**2 + 3 dh**2) = 0.4, which makes the minimum 0.8.
  h(is,js,1) = 1.0 ; hL(is,js,1) = 2.0 ; hR(is,js,1) = 2.0
  ! B: a parabola with edges of 1.2 and a mean of 1 has a minimum of 0.9, which is above the limit, so no change.
  h(is+1,js,1) = 1.0 ; hL(is+1,js,1) = 1.2 ; hR(is+1,js,1) = 1.2
  ! C: a cell that is thinner than the minimum thickness is made flat.
  h(is+2,js,1) = 0.5 ; hL(is+2,js,1) = 0.2 ; hR(is+2,js,1) = 1.3
  ! D: a concave parabola is not changed.
  h(is+3,js,1) = 1.0 ; hL(is+3,js,1) = 0.5 ; hR(is+3,js,1) = 0.5
  ! E: a parabola whose minimum is outside the cell is not changed.
  h(is+4,js,1) = 1.0 ; hL(is+4,js,1) = 0.2 ; hR(is+4,js,1) = 2.2
  ! F: a cell outside the range that is limited is not changed.
  h(is+5,js,1) = 1.0 ; hL(is+5,js,1) = 2.0 ; hR(is+5,js,1) = 2.0
  call PPM_limit_pos(h, hL, hR, 0.8, fx%G, fx%GV, is, is+4, js, js, 1, 1)
  call check_real_pair(error, hL(is,js,1), hR(is,js,1), 1.4, 1.4, "limit_pos scales a deep minimum")
  call check_real(error, (6.0*h(is,js,1) - 2.0*hL(is,js,1)) / 4.0, 0.8, thr=1.0e-14, &
                  more="limit_pos gives a parabola whose center value is the minimum thickness")
  call check_real_pair(error, hL(is+1,js,1), hR(is+1,js,1), 1.2, 1.2, "limit_pos leaves a shallow minimum")
  call check_real_pair(error, hL(is+2,js,1), hR(is+2,js,1), 0.5, 0.5, "limit_pos flattens a thin cell")
  call check_real_pair(error, hL(is+3,js,1), hR(is+3,js,1), 0.5, 0.5, "limit_pos leaves a concave parabola")
  call check_real_pair(error, hL(is+4,js,1), hR(is+4,js,1), 0.2, 2.2, "limit_pos leaves a monotonic parabola")
  call check_real_pair(error, hL(is+5,js,1), hR(is+5,js,1), 2.0, 2.0, "limit_pos only works in the given range")

  ! Monotonic limiter of Colella and Woodward (1984)
  hL(:,:,:) = 0.0 ; hR(:,:,:) = 0.0 ; h(:,:,:) = 0.0
  ! A: edges of 0 and 2 with a mean of 1.8: the parabola overshoots on the right, so hL = 3 h - 2 hR = 1.4.
  h(is,js,1) = 1.8 ; hL(is,js,1) = 0.0 ; hR(is,js,1) = 2.0
  ! B: edges of 0 and 2 with a mean of 0.2 overshoots on the left, so hR = 3 h - 2 hL = 0.6.
  h(is+1,js,1) = 0.2 ; hL(is+1,js,1) = 0.0 ; hR(is+1,js,1) = 2.0
  ! C: edges of 0 and 2 with a mean of 1 is monotonic and is not changed.
  h(is+2,js,1) = 1.0 ; hL(is+2,js,1) = 0.0 ; hR(is+2,js,1) = 2.0
  ! D: a mean of 2 with edges of 1 is a maximum, so the cell is made flat.
  h(is+3,js,1) = 2.0 ; hL(is+3,js,1) = 1.0 ; hR(is+3,js,1) = 1.0
  ! E: a mean of 1 with edges of 1.5 and 1.2, which are both on one side of the mean, is made flat.
  h(is+4,js,1) = 1.0 ; hL(is+4,js,1) = 1.5 ; hR(is+4,js,1) = 1.2
  call PPM_limit_CW84(h, hL, hR, fx%G, fx%GV, is, is+4, js, js, 1, 1)
  call check_real_pair(error, hL(is,js,1), hR(is,js,1), 1.4, 2.0, "CW84 limits an overshoot on the right")
  call check_real_pair(error, hL(is+1,js,1), hR(is+1,js,1), 0.0, 0.6, "CW84 limits an overshoot on the left")
  call check_real_pair(error, hL(is+2,js,1), hR(is+2,js,1), 0.0, 2.0, "CW84 leaves a monotonic parabola")
  call check_real_pair(error, hL(is+3,js,1), hR(is+3,js,1), 2.0, 2.0, "CW84 flattens a maximum")
  call check_real_pair(error, hL(is+4,js,1), hR(is+4,js,1), 1.0, 1.0, "CW84 flattens non-monotonic edges")

  ! The ratio is limited
  call check_real(error, ratio_max(6.0, 2.0, 10.0), 3.0, more="ratio below its maximum")
  call check_real(error, ratio_max(6.0, 2.0, 2.0), 2.0, more="ratio is limited to its maximum")
  call test_fixture_end(fx)
end subroutine test_limiters

!> Check two real values, such as the edge thicknesses of a cell
subroutine check_real_pair(error, a, b, a_exp, b_exp, more)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  real,             intent(in) :: a     !< The first value [A]
  real,             intent(in) :: b     !< The second value [A]
  real,             intent(in) :: a_exp !< The expected first value [A]
  real,             intent(in) :: b_exp !< The expected second value [A]
  character(len=*), intent(in) :: more  !< A description of the check

  call check_real(error, a, a_exp, thr=1.0e-14, more=more//" (first value)")
  call check_real(error, b, b_exp, thr=1.0e-14, more=more//" (second value)")
end subroutine check_real_pair

!> The transport through a face is the integral of the parabola over the volume that crosses the face in a time
!! step, which is the fraction CFL of the cell, and the marginal thickness is the thickness of the parabola at the
!! edge of that volume
subroutine test_flux_elem(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  real :: dy, dx, dt, area ! The face width [L ~> m], cell width [L ~> m], time step [T ~> s], cell area [L2 ~> m2]
  real :: u0, cfl ! The velocity [L T-1 ~> m s-1] and CFL number [nondim]
  real :: h1, hL1, hR1, h2, hL2, hR2 ! The mean and edge thicknesses of the two cells [H ~> m or kg m-2]
  real :: h6, hmarg ! The curvature term and the marginal thickness [H ~> m or kg m-2]
  real :: F ! The integral of the parabola over the volume that crosses the face [H ~> m or kg m-2]
  real :: uh ! The transport returned by flux_elem [H L2 T-1 ~> m3 s-1 or kg s-1]
  real :: duhdu ! The derivative of the transport with velocity [H L ~> m2 or kg m-1]
  real :: tol ! The tolerance [nondim]
  integer :: sgn, n
  logical :: vol_cfl

  call test_fixture_init(fx, "cont_flux_elem")
  dy = fx%G%dy_Cu(fx%G%isc,fx%G%jsc) ; dx = fx%G%dxT(fx%G%isc,fx%G%jsc) ; area = fx%G%areaT(fx%G%isc,fx%G%jsc)
  dt = dt_s * fx%US%s_to_T
  h1 = 10.0*fx%GV%m_to_H ; hL1 = 8.0*fx%GV%m_to_H ; hR1 = 13.0*fx%GV%m_to_H
  h2 = 20.0*fx%GV%m_to_H ; hL2 = 21.0*fx%GV%m_to_H ; hR2 = 17.0*fx%GV%m_to_H
  tol = 1.0e-12
  do n=1,2
    vol_cfl = (n == 2)
    do sgn=-1,1,2
      u0 = real(sgn) * 6.0 * fx%US%m_s_to_L_T
      cfl = abs(u0) * dt / dx
      call flux_elem(u0, h1, h2, hL1, hL2, hR1, hR2, uh, duhdu, 0.5, dy, 1.0/area, 1.0/area, 1.0/dx, 1.0/dx, dt, &
                     vol_cfl, 0.75, -1.0e30)
      if (sgn > 0) then
        ! The parabola of the cell on the west side, over the last fraction CFL of its width
        h6 = 6.0 * (h1 - 0.5*(hL1 + hR1))
        F = hL1*cfl + (hR1-hL1)*(1.0-(1.0-cfl)**2)/2.0 + h6*((1.0-(1.0-cfl)**2)/2.0 - (1.0-(1.0-cfl)**3)/3.0)
        hmarg = hL1 + (1.0-cfl)*((hR1-hL1) + h6*cfl)
      else
        ! The parabola of the cell on the east side, over the first fraction CFL of its width
        h6 = 6.0 * (h2 - 0.5*(hL2 + hR2))
        F = hL2*cfl + (hR2-hL2)*cfl**2/2.0 + h6*(cfl**2/2.0 - cfl**3/3.0)
        hmarg = hL2 + cfl*((hR2-hL2) + h6*(1.0-cfl))
      endif
      ! F is the volume per unit width that crosses, as a fraction of a cell
      call check_real(error, uh, (dy*0.75) * (dx/dt) * F * real(sgn), rel=.true., thr=tol, &
                      more="flux of a parabola")
      call check_real(error, duhdu, (dy*0.75) * hmarg * 0.5, rel=.true., thr=tol, &
                      more="marginal thickness is the value of the parabola at the edge of the flow")
    enddo
  enddo
  ! With no flow the transport is zero and the marginal thickness is the mean of the facing edge thicknesses
  call flux_elem(0.0, h1, h2, hL1, hL2, hR1, hR2, uh, duhdu, 1.0, dy, 1.0/area, 1.0/area, 1.0/dx, 1.0/dx, dt, &
                 .false., 1.0, -1.0e30)
  call check_real(error, uh, 0.0, more="transport with no flow")
  call check_real(error, duhdu, dy*0.5*(hL2 + hR1), rel=.true., thr=tol, more="marginal area with no flow")
  ! A floor on the marginal thickness is applied
  call flux_elem(0.0, h1, h2, hL1, hL2, hR1, hR2, uh, duhdu, 1.0, dy, 1.0/area, 1.0/area, 1.0/dx, 1.0/dx, dt, &
                 .false., 1.0, 100.0*fx%GV%m_to_H)
  call check_real(error, duhdu, dy*100.0*fx%GV%m_to_H, rel=.true., thr=tol, more="floor of the marginal thickness")
  call test_fixture_end(fx)
end subroutine test_flux_elem

!> Prescribe the vertically summed transports.  The transports are 70% of those of the solver plus a shift, which
!! is zero on the walls for the meridional transports.
subroutine find_targets(fx, st, uhbt, vhbt, with_vr)
  type(test_fixture_type), intent(inout) :: fx !< The model setup
  type(cont_state),        intent(inout) :: st !< The state, with the thicknesses and velocities set
  real, intent(out) :: uhbt(fx%G%IsdB:,fx%G%jsd:)  !< The target zonal transport [H L2 T-1 ~> m3 s-1 or kg s-1]
  real, intent(out) :: vhbt(fx%G%isd:,fx%G%JsdB:)  !< The target meridional transport [H L2 T-1 ~> m3 s-1 or kg s-1]
  logical,          intent(in)    :: with_vr !< If true, the viscous remnant fractions vary with depth
  integer :: i, j, k

  if (with_vr) then
    do k=1,fx%GV%ke
      st%vr_u(:,:,k) = 1.0 - 0.15*real(k-1) ; st%vr_v(:,:,k) = 1.0 - 0.15*real(k-1)
    enddo
  endif
  call run_cont(fx, st, 0)
  uhbt(:,:) = 0.0 ; vhbt(:,:) = 0.0
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc-1,fx%G%iec
    uhbt(i,j) = 0.7*sum(st%uh(i,j,:)) + (2.0e6/flux_to_mks(fx))*sin(real(i+2*j))
  enddo ; enddo
  do j=fx%G%jsc,fx%G%jec-1 ; do i=fx%G%isc,fx%G%iec
    vhbt(i,j) = 0.7*sum(st%vh(i,j,:)) + (1.0e6/flux_to_mks(fx))*cos(real(i+j))
  enddo ; enddo
end subroutine find_targets

!> The solver finds the barotropic velocity change that gives prescribed vertically summed transports, with the
!! change reduced by the viscous remnant, and the transports of the layers sum to the prescription, as does the
!! transport that is found from the corrected velocities by the plain flux calculation
subroutine test_uhbt(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(cont_state) :: st ! The state
  real, allocatable :: uhbt(:,:), vhbt(:,:), u_cor(:,:,:), v_cor(:,:,:), du_cor(:,:), dv_cor(:,:)
      ! Target transports [H L2 T-1 ~> m3 s-1], corrected velocities [L T-1 ~> m s-1] and their changes [L T-1]
  real, allocatable :: uh2(:,:,:), hW(:,:,:), hE(:,:,:) ! Transports of the new velocity [H L2 T-1 ~> m3 s-1]
                                                       ! and edge thicknesses [H ~> m or kg m-2]
  character(len=60) :: lines(1) ! A parameter line
  character(len=60), parameter :: opts(6) = [ character(len=60) :: 'CONT_PPM_AGGRESS_ADJUST = False', &
      'CONT_PPM_AGGRESS_ADJUST = True', 'CONT_PPM_BETTER_ITER = False', 'CONT_PPM_USE_VISC_REM_MAX = False', &
      'CONT_PPM_VOLUME_BASED_CFL = True', 'CONT_USE_H_MARG_MIN = True' ] ! Options of the solver
  real :: dt ! The time step [T ~> s]
  real :: sum_err, sum_err2, cor_err, scale ! Errors in the transports and the velocity [H L2 T-1 ~> m3 s-1]
  integer :: n, dir, vr, i, j, k, is, ie, js, je, ni
  character(len=40) :: name

  do n=1,size(opts) ; do dir=0,1 ; do vr=0,2
    write(name, '("cont_uhbt_",i0,"_",i0,"_",i0)') n, dir, vr
    lines(1) = opts(n)
    call init_cont(fx, st, name, lines)
    call set_fields(fx, st, 1, 5, 5)
    is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
    allocate(uhbt(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed), vhbt(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB))
    allocate(du_cor(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed), dv_cor(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB))
    allocate(u_cor, mold=st%u) ; allocate(v_cor, mold=st%v)
    call find_targets(fx, st, uhbt, vhbt, (vr == 1))
    dt = dt_s * fx%US%s_to_T
    fx%G%first_direction = dir
    if (vr == 2) then
      ! Without the viscous remnant fractions, which then are all 1
      call continuity(st%u, st%v, st%hin, st%h, st%uh, st%vh, dt, fx%G, fx%GV, fx%US, st%CS, st%OBC, st%pbv, &
                      uhbt=uhbt, vhbt=vhbt, u_cor=u_cor, v_cor=v_cor, du_cor=du_cor, dv_cor=dv_cor)
    else
      call continuity(st%u, st%v, st%hin, st%h, st%uh, st%vh, dt, fx%G, fx%GV, fx%US, st%CS, st%OBC, st%pbv, &
                      uhbt=uhbt, vhbt=vhbt, visc_rem_u=st%vr_u, visc_rem_v=st%vr_v, u_cor=u_cor, v_cor=v_cor, &
                      du_cor=du_cor, dv_cor=dv_cor)
    endif
    fx%G%first_direction = 0
    scale = maxval(abs(uhbt(is-1:ie,js:je)))
    sum_err = 0.0 ; sum_err2 = 0.0 ; cor_err = 0.0
    do j=js,je ; do i=is-1,ie
      sum_err = max(sum_err, abs(sum(st%uh(i,j,:)) - uhbt(i,j)))
      do k=1,fx%GV%ke
        cor_err = max(cor_err, abs(u_cor(i,j,k) - (st%u(i,j,k) + du_cor(i,j)*st%vr_u(i,j,k))))
      enddo
    enddo ; enddo
    call check_real(error, sum_err, 0.0, thr=1.0e-9*scale, more="vertical sum of zonal transport is the target, "// &
                    trim(opts(n)))
    call check_real(error, cor_err, 0.0, thr=1.0e-12*u_m_s*fx%US%m_s_to_L_T, &
                    more="corrected velocity is u + du * visc_rem, "//trim(opts(n)))
    call check(error, maxval(abs(du_cor(is-1:ie,js:je))) > 0.0, more="the velocity was changed to meet the target")
    do j=js,je-1 ; do i=is,ie
      sum_err2 = max(sum_err2, abs(sum(st%vh(i,j,:)) - vhbt(i,j)))
    enddo ; enddo
    call check_real(error, sum_err2, 0.0, thr=1.0e-9*scale, more="vertical sum of meridional transport is the " // &
                    "target, "//trim(opts(n)))
    call check_real(error, maxval(abs(st%vh(is:ie,js-1,:))) + maxval(abs(st%vh(is:ie,je,:))), 0.0, &
                    more="no transport through the walls when the target is zero there")
    ! The transports of the corrected velocities from the plain flux calculation
    if (dir == 0) then
      allocate(hW, source=st%hin) ; allocate(hE, source=st%hin) ; allocate(uh2, source=st%uh)
      call zonal_edge_thickness(st%hin, hW, hE, fx%G, fx%GV, fx%US, st%CS, st%OBC)
      ni = ie - is + 2
      call zonal_mass_flux(u_cor, st%hin, hW, hE, uh2, dt, fx%G, fx%GV, fx%US, st%CS, st%OBC, &
                           st%pbv%por_face_areaU, ni, 1)
      sum_err = 0.0
      do j=js,je ; do i=is-1,ie
        sum_err = max(sum_err, abs(sum(uh2(i,j,:)) - uhbt(i,j)))
      enddo ; enddo
      call check_real(error, sum_err, 0.0, thr=1.0e-9*scale, &
                      more="zonal transports of the corrected velocities sum to the target, "//trim(opts(n)))
      deallocate(hW, hE, uh2)
    endif
    deallocate(uhbt, vhbt, du_cor, dv_cor, u_cor, v_cor)
    call test_fixture_end(fx)
  enddo ; enddo ; enddo
end subroutine test_uhbt

!> A prescribed transport (positive or negative) that cannot be reached with velocities of less than the CFL limit
!! of 0.5 gives velocities at that limit, and transports that fall short of the prescription
subroutine test_uhbt_limit(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(cont_state) :: st ! The state
  real, allocatable :: uhbt(:,:), vhbt(:,:), u_cor(:,:,:), v_cor(:,:,:)
      ! Target transports [H L2 T-1 ~> m3 s-1] and corrected velocities [L T-1 ~> m s-1]
  character(len=60) :: lines(1) ! A parameter line
  character(len=60), parameter :: opts(4) = [ character(len=60) :: 'CONT_PPM_AGGRESS_ADJUST = False', &
      'CONT_PPM_BETTER_ITER = False', 'CONT_PPM_AGGRESS_ADJUST = True', 'CONT_PPM_USE_VISC_REM_MAX = False' ]
      ! Options of the solver, with targets that are large and positive for odd n and negative for even n
  real :: dt, dx, cfl_u, cfl_v ! The time step [T ~> s], the cell width [L ~> m] and the largest CFL numbers [nondim]
  real :: cfl_max, cfl_min ! The bounds on the largest CFL numbers [nondim]
  integer :: n, i, j, is, ie, js, je, sgn
  character(len=40) :: name

  do n=1,4
    write(name, '("cont_limit_",i0)') n
    lines(1) = opts(n)
    call init_cont(fx, st, name, lines)
    call set_fields(fx, st, 1, 5, 5)
    is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
    allocate(uhbt(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed), vhbt(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB))
    allocate(u_cor, mold=st%u) ; allocate(v_cor, mold=st%v)
    call find_targets(fx, st, uhbt, vhbt, .false.)
    sgn = 1 - 2*mod(n,2)
    uhbt(:,:) = real(sgn) * (20.0 * uhbt(:,:) + 1.0e9/flux_to_mks(fx))
    vhbt(:,:) = real(sgn) * (20.0 * vhbt(:,:) + 1.0e9/flux_to_mks(fx))
    do i=is,ie ; vhbt(i,js-1) = 0.0 ; vhbt(i,je) = 0.0 ; enddo
    dt = dt_s * fx%US%s_to_T
    dx = fx%G%dxT(is,js)
    call continuity(st%u, st%v, st%hin, st%h, st%uh, st%vh, dt, fx%G, fx%GV, fx%US, st%CS, st%OBC, st%pbv, &
                    uhbt=uhbt, vhbt=vhbt, u_cor=u_cor, v_cor=v_cor)
    cfl_u = maxval(abs(u_cor(is-1:ie,js:je,:))) * dt / dx
    cfl_v = maxval(abs(v_cor(is:ie,js:je-1,:))) * dt / dx
    ! The aggressive adjustment limits the change in velocity by the neighboring velocities, so it gets closer to
    ! a CFL number of 1 but reaches less than 0.5 here.
    cfl_max = 0.5*(1.0 + 1.0e-9) ; cfl_min = 0.45
    if (n == 3) then ; cfl_max = 1.0 ; cfl_min = 0.3 ; endif
    call check(error, cfl_u <= cfl_max, more="CFL number of corrected zonal velocity is below its limit, " // &
               trim(opts(n)))
    call check(error, cfl_u > cfl_min, more="corrected zonal velocity approaches the CFL limit, "//trim(opts(n)))
    call check(error, cfl_v <= cfl_max, more="CFL number of corrected meridional velocity is below its limit, " // &
               trim(opts(n)))
    call check(error, cfl_v > cfl_min, more="corrected meridional velocity approaches the CFL limit, "//trim(opts(n)))
    j = js
    if (sgn > 0) then
      call check(error, sum(st%uh(is,j,:)) < uhbt(is,j), more="transport falls short of an unreachable target, " // &
                 trim(opts(n)))
    else
      call check(error, sum(st%uh(is,j,:)) > uhbt(is,j), more="transport falls short of an unreachable " // &
                 "negative target, "//trim(opts(n)))
    endif
    deallocate(uhbt, vhbt, u_cor, v_cor)
    call test_fixture_end(fx)
  enddo
end subroutine test_uhbt_limit

!> Adjusting the velocities in place gives velocities whose summed transports, found by the plain 2-d flux
!! calculation, are the prescribed ones, with the same change in the barotropic velocity in each layer
subroutine test_adjust_vel(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(cont_state) :: st ! The state
  real, allocatable :: uhbt(:,:), vhbt(:,:), uhbt2(:,:), vhbt2(:,:), u0(:,:,:), v0(:,:,:)
      ! Transports [H L2 T-1 ~> m3 s-1] and velocities [L T-1 ~> m s-1]
  real :: dt ! The time step [T ~> s]
  real :: err_u, err_v, scale ! Errors and scale of the transports [H L2 T-1 ~> m3 s-1 or kg s-1]
  real :: err_du, du1 ! The error and the value of the velocity change [L T-1 ~> m s-1]
  integer :: vr, i, j, k, is, ie, js, je
  character(len=40) :: name

  do vr=0,1
    write(name, '("cont_adjust_",i0)') vr
    call init_cont(fx, st, name)
    call set_fields(fx, st, 1, 5, 5)
    is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
    allocate(uhbt(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed), vhbt(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB))
    allocate(uhbt2(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed), vhbt2(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB))
    call find_targets(fx, st, uhbt, vhbt, (vr == 1))
    allocate(u0, source=st%u) ; allocate(v0, source=st%v)
    dt = dt_s * fx%US%s_to_T
    call continuity_adjust_vel(st%u, st%v, st%hin, dt, fx%G, fx%GV, fx%US, st%CS, st%OBC, st%pbv, uhbt, vhbt, &
                               st%vr_u, st%vr_v)
    call continuity_fluxes(st%u, st%v, st%hin, uhbt2, vhbt2, dt, fx%G, fx%GV, fx%US, st%CS, st%OBC, st%pbv)
    scale = maxval(abs(uhbt(is-1:ie,js:je)))
    err_u = maxval(abs(uhbt2(is-1:ie,js:je) - uhbt(is-1:ie,js:je)))
    err_v = maxval(abs(vhbt2(is:ie,js:je-1) - vhbt(is:ie,js:je-1)))
    call check_real(error, err_u, 0.0, thr=1.0e-9*scale, more="summed zonal transport of the adjusted velocities")
    call check_real(error, err_v, 0.0, thr=1.0e-9*scale, more="summed meridional transport of the adjusted velocities")
    ! The change in velocity is the same barotropic change in every layer, reduced by the viscous remnant
    err_du = 0.0
    do j=js,je ; do i=is-1,ie
      du1 = (st%u(i,j,1) - u0(i,j,1)) / st%vr_u(i,j,1)
      do k=2,fx%GV%ke
        err_du = max(err_du, abs((st%u(i,j,k) - u0(i,j,k)) / st%vr_u(i,j,k) - du1))
      enddo
    enddo ; enddo
    call check_real(error, err_du, 0.0, thr=1.0e-12*u_m_s*fx%US%m_s_to_L_T, more="same velocity change in each layer")
    deallocate(uhbt, vhbt, uhbt2, vhbt2, u0, v0)
    call test_fixture_end(fx)
  enddo
end subroutine test_adjust_vel

!> Allocate the structure of the barotropic continuity coefficients
subroutine alloc_BT(fx, BT)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(BT_cont_type), pointer :: BT !< The structure, which is allocated here
  integer :: isd, ied, jsd, jed, IsdB, IedB, JsdB, JedB, nz

  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed
  IsdB = fx%G%IsdB ; IedB = fx%G%IedB ; JsdB = fx%G%JsdB ; JedB = fx%G%JedB ; nz = fx%GV%ke
  allocate(BT)
  allocate(BT%FA_u_EE(IsdB:IedB,jsd:jed), BT%FA_u_E0(IsdB:IedB,jsd:jed), BT%FA_u_W0(IsdB:IedB,jsd:jed), &
           BT%FA_u_WW(IsdB:IedB,jsd:jed), BT%uBT_WW(IsdB:IedB,jsd:jed), BT%uBT_EE(IsdB:IedB,jsd:jed), source=0.0)
  allocate(BT%FA_v_NN(isd:ied,JsdB:JedB), BT%FA_v_N0(isd:ied,JsdB:JedB), BT%FA_v_S0(isd:ied,JsdB:JedB), &
           BT%FA_v_SS(isd:ied,JsdB:JedB), BT%vBT_SS(isd:ied,JsdB:JedB), BT%vBT_NN(isd:ied,JsdB:JedB), source=0.0)
  allocate(BT%h_u(IsdB:IedB,jsd:jed,nz), source=0.0)
  allocate(BT%h_v(isd:ied,JsdB:JedB,nz), source=0.0)
end subroutine alloc_BT

!> For uniform layers with a uniform flow, every layer has the same marginal thickness, so the open face areas of
!! the barotropic continuity are all the sum of dy h vr over the layers, the velocities where they change are
!! zero, and the effective thicknesses of the faces are h vr
subroutine test_BT_uniform(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(cont_state) :: st ! The state
  type(BT_cont_type), pointer :: BT ! The barotropic continuity coefficients
  real :: area_u, area_v ! The expected open face areas [H L ~> m2 or kg m-1]
  real :: err_FA ! The largest error in the open face areas [H L ~> m2 or kg m-1]
  real :: err_vel ! The largest error in the velocities [L T-1 ~> m s-1]
  real :: err_h ! The largest error in the effective thicknesses [H ~> m or kg m-2]
  character(len=60) :: lines(1) ! A parameter line
  character(len=60), parameter :: opts(2) = [ character(len=60) :: 'CONT_PPM_MARGINAL_FACE_AREAS = True', &
      'CONT_PPM_MARGINAL_FACE_AREAS = False' ] ! Options of the solver
  integer :: n, i, j, k, is, ie, js, je
  character(len=40) :: name

  do n=1,2
    write(name, '("cont_BTuni_",i0)') n
    lines(1) = opts(n)
    call init_cont(fx, st, name, lines)
    call set_fields(fx, st, 4, 2, 7)
    do k=1,fx%GV%ke
      st%vr_u(:,:,k) = 1.0 - 0.15*real(k-1) ; st%vr_v(:,:,k) = 1.0 - 0.15*real(k-1)
    enddo
    call alloc_BT(fx, BT)
    is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
    call continuity(st%u, st%v, st%hin, st%h, st%uh, st%vh, dt_s*fx%US%s_to_T, fx%G, fx%GV, fx%US, st%CS, st%OBC, &
                    st%pbv, visc_rem_u=st%vr_u, visc_rem_v=st%vr_v, BT_cont=BT)
    err_FA = 0.0 ; err_vel = 0.0 ; err_h = 0.0
    do j=js,je ; do i=is-1,ie
      area_u = 0.0
      do k=1,fx%GV%ke ; area_u = area_u + fx%G%dy_Cu(i,j) * (st%hin(is,j,k) * st%vr_u(i,j,k)) ; enddo
      err_FA = max(err_FA, abs(BT%FA_u_W0(i,j) - area_u), abs(BT%FA_u_E0(i,j) - area_u), &
                   abs(BT%FA_u_WW(i,j) - area_u), abs(BT%FA_u_EE(i,j) - area_u))
      err_vel = max(err_vel, abs(BT%uBT_WW(i,j)), abs(BT%uBT_EE(i,j)))
      do k=1,fx%GV%ke
        err_h = max(err_h, abs(BT%h_u(i,j,k) - st%hin(is,j,k)*st%vr_u(i,j,k)))
      enddo
    enddo ; enddo
    call check_real(error, err_FA, 0.0, thr=1.0e-11*area_u, more="zonal open face areas, "//trim(opts(n)))
    call check_real(error, err_vel, 0.0, more="zonal velocities of the changes in face area, "//trim(opts(n)))
    call check_real(error, err_h, 0.0, thr=1.0e-12*maxval(st%hin), more="zonal effective thicknesses, "//trim(opts(n)))
    err_FA = 0.0 ; err_vel = 0.0 ; err_h = 0.0
    do j=js-1,je ; do i=is,ie
      area_v = 0.0
      do k=1,fx%GV%ke ; area_v = area_v + fx%G%dx_Cv(i,j) * (st%hin(i,js,k) * st%vr_v(i,j,k)) ; enddo
      err_FA = max(err_FA, abs(BT%FA_v_S0(i,j) - area_v), abs(BT%FA_v_N0(i,j) - area_v), &
                   abs(BT%FA_v_SS(i,j) - area_v), abs(BT%FA_v_NN(i,j) - area_v))
      err_vel = max(err_vel, abs(BT%vBT_SS(i,j)), abs(BT%vBT_NN(i,j)))
      do k=1,fx%GV%ke
        err_h = max(err_h, abs(BT%h_v(i,j,k) - st%hin(i,js,k)*st%vr_v(i,j,k)))
      enddo
    enddo ; enddo
    call check_real(error, err_FA, 0.0, thr=1.0e-11*area_v, more="meridional open face areas, "//trim(opts(n)))
    call check_real(error, err_vel, 0.0, more="meridional velocities of the changes in face area, "//trim(opts(n)))
    call check_real(error, err_h, 0.0, thr=1.0e-12*maxval(st%hin), more="meridional effective thicknesses, " &
                    //trim(opts(n)))
    deallocate(BT)
    call test_fixture_end(fx)
  enddo
end subroutine test_BT_uniform

!> For layers that vary in x and a sheared flow, the coefficients give the change in the vertically summed
!! transport for a small change in the barotropic velocity from the velocity that gives no net transport, with
!! the face area for the western (eastern) side for increases (decreases) in the velocity.
subroutine test_BT_fit(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(cont_state) :: st ! The state
  type(BT_cont_type), pointer :: BT ! The barotropic continuity coefficients
  real, allocatable :: uhbt(:,:), vhbt(:,:), du0(:,:), dv0(:,:), up(:,:,:), vp(:,:,:), uhbt2(:,:), vhbt2(:,:)
      ! Vertically summed transports [H L2 T-1 ~> m3 s-1] and perturbed velocities [L T-1 ~> m s-1]
  real :: dt, dvel ! The time step [T ~> s] and the change in barotropic velocity [L T-1 ~> m s-1]
  real :: err_s, err_p, err_m, scale ! Errors in the transports [H L2 T-1 ~> m3 s-1 or kg s-1]
  real :: err_ord ! The largest violation of the sign conventions of the velocities [L T-1 ~> m s-1]
  integer :: dir, vr, i, j, k, is, ie, js, je, sgn
  character(len=40) :: name

  do dir=0,1 ; do vr=0,1
    write(name, '("cont_BTfit_",i0,"_",i0)') dir, vr
    call init_cont(fx, st, name)
    call set_fields(fx, st, 1, 5, 5)
    if (vr == 1) then
      do k=1,fx%GV%ke
        st%vr_u(:,:,k) = 1.0 - 0.15*real(k-1) ; st%vr_v(:,:,k) = 1.0 - 0.15*real(k-1)
      enddo
    endif
    call alloc_BT(fx, BT)
    dvel = 1.0e-5 * fx%US%m_s_to_L_T
    dt = dt_s * fx%US%s_to_T
    is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
    allocate(uhbt(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed), source=0.0)
    allocate(vhbt(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB), source=0.0)
    allocate(du0(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed), source=0.0)
    allocate(dv0(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB), source=0.0)
    allocate(uhbt2(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed), vhbt2(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB))
    allocate(up, source=st%u) ; allocate(vp, source=st%v)
    ! The first direction determines which of the transports is found from the initial thicknesses
    fx%G%first_direction = dir
    if (vr == 1) then
      call continuity(st%u, st%v, st%hin, st%h, st%uh, st%vh, dt, fx%G, fx%GV, fx%US, st%CS, st%OBC, st%pbv, &
                      uhbt=uhbt, vhbt=vhbt, visc_rem_u=st%vr_u, visc_rem_v=st%vr_v, du_cor=du0, dv_cor=dv0, &
                      BT_cont=BT)
    else
      call continuity(st%u, st%v, st%hin, st%h, st%uh, st%vh, dt, fx%G, fx%GV, fx%US, st%CS, st%OBC, st%pbv, &
                      uhbt=uhbt, vhbt=vhbt, du_cor=du0, dv_cor=dv0, BT_cont=BT)
    endif
    fx%G%first_direction = 0
    scale = maxval(abs(st%uh)) + maxval(abs(st%vh))

    if (dir == 0) then
      ! The summed transport is zero when the zonal velocity is changed by du0
      err_s = 0.0
      do j=js,je ; do i=is-1,ie ; err_s = max(err_s, abs(sum(st%uh(i,j,:)))) ; enddo ; enddo
      call check_real(error, err_s, 0.0, thr=1.0e-9*scale, more="zero transport with the barotropic correction")
      do sgn=-1,1,2
        do k=1,fx%GV%ke ; do j=js,je ; do i=is-1,ie
          up(i,j,k) = st%u(i,j,k) + (du0(i,j) + real(sgn)*dvel)*st%vr_u(i,j,k)
        enddo ; enddo ; enddo
        call continuity_fluxes(up, vp, st%hin, uhbt2, vhbt2, dt, fx%G, fx%GV, fx%US, st%CS, st%OBC, st%pbv)
        err_p = 0.0
        do j=js,je ; do i=is-1,ie
          if (sgn > 0) then
            err_p = max(err_p, abs(uhbt2(i,j) - dvel*BT%FA_u_W0(i,j)) / (dvel*BT%FA_u_W0(i,j)))
          else
            err_p = max(err_p, abs(uhbt2(i,j) + dvel*BT%FA_u_E0(i,j)) / (dvel*BT%FA_u_E0(i,j)))
          endif
        enddo ; enddo
        call check_real(error, err_p, 0.0, thr=1.0e-3, more="transport for a small zonal change that is " // &
                        merge("positive", "negative", sgn > 0))
      enddo
      err_ord = max(maxval(-BT%uBT_WW(is-1:ie,js:je)), maxval(BT%uBT_EE(is-1:ie,js:je)), 0.0)
      call check_real(error, err_ord, 0.0, more="uBT_WW is not negative and uBT_EE is not positive")
      call check(error, minval(BT%FA_u_W0(is-1:ie,js:je)) > 0.0, more="positive open face area FA_u_W0")
      call check(error, minval(BT%FA_u_E0(is-1:ie,js:je)) > 0.0, more="positive open face area FA_u_E0")
      call check(error, minval(BT%FA_u_WW(is-1:ie,js:je)) > 0.0, more="positive open face area FA_u_WW")
      call check(error, minval(BT%FA_u_EE(is-1:ie,js:je)) > 0.0, more="positive open face area FA_u_EE")
      call check(error, minval(BT%h_u(is-1:ie,js:je,:)) > 0.0, more="positive effective thicknesses of the faces")
    else
      err_s = 0.0
      do j=js,je-1 ; do i=is,ie ; err_s = max(err_s, abs(sum(st%vh(i,j,:)))) ; enddo ; enddo
      call check_real(error, err_s, 0.0, thr=1.0e-9*scale, more="zero meridional transport with the correction")
      do sgn=-1,1,2
        do k=1,fx%GV%ke ; do j=js,je-1 ; do i=is,ie
          vp(i,j,k) = st%v(i,j,k) + (dv0(i,j) + real(sgn)*dvel)*st%vr_v(i,j,k)
        enddo ; enddo ; enddo
        call continuity_fluxes(up, vp, st%hin, uhbt2, vhbt2, dt, fx%G, fx%GV, fx%US, st%CS, st%OBC, st%pbv)
        err_m = 0.0
        do j=js,je-1 ; do i=is,ie
          if (sgn > 0) then
            err_m = max(err_m, abs(vhbt2(i,j) - dvel*BT%FA_v_S0(i,j)) / (dvel*BT%FA_v_S0(i,j)))
          else
            err_m = max(err_m, abs(vhbt2(i,j) + dvel*BT%FA_v_N0(i,j)) / (dvel*BT%FA_v_N0(i,j)))
          endif
        enddo ; enddo
        call check_real(error, err_m, 0.0, thr=1.0e-3, more="transport for a small meridional change that is " // &
                        merge("positive", "negative", sgn > 0))
      enddo
      err_ord = max(maxval(-BT%vBT_SS(is:ie,js:je-1)), maxval(BT%vBT_NN(is:ie,js:je-1)), 0.0)
      call check_real(error, err_ord, 0.0, more="vBT_SS is not negative and vBT_NN is not positive")
      call check(error, minval(BT%FA_v_S0(is:ie,js:je-1)) > 0.0, more="positive open face area FA_v_S0")
      call check(error, minval(BT%FA_v_N0(is:ie,js:je-1)) > 0.0, more="positive open face area FA_v_N0")
      call check(error, minval(BT%h_v(is:ie,js:je-1,:)) > 0.0, more="positive effective thicknesses of the faces")
    endif
    deallocate(uhbt, vhbt, du0, dv0, uhbt2, vhbt2, up, vp, BT)
    call test_fixture_end(fx)
  enddo ; enddo
end subroutine test_BT_fit

!> Open boundary segments set the transports through their faces from the thicknesses next to the boundary, or to
!! the specified transport, and the barotropic transport and continuity coefficients are consistent with this
subroutine test_obc(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(cont_state) :: st ! The state
  type(BT_cont_type), pointer :: BT ! The barotropic continuity coefficients
  real, allocatable :: uhbt(:,:), vhbt(:,:), u_cor(:,:,:), v_cor(:,:,:), uhbt2(:,:), vhbt2(:,:)
      ! Target and summed transports [H L2 T-1 ~> m3 s-1] and corrected velocities [L T-1 ~> m s-1]
  real :: dt ! The time step [T ~> s]
  real, allocatable :: hW(:,:,:), hE(:,:,:), h_u(:,:,:), h_v(:,:,:), uh2d(:,:), vh2d(:,:)
      ! Edge and face thicknesses [H ~> m or kg m-2] and 2-d transports [H L2 T-1 ~> m3 s-1]
  type(cont_loop_bounds_type) :: LB ! The loop bounds
  real :: trans_sum ! The specified transport [H L2 T-1 ~> m3 s-1 or kg s-1]
  real :: FA_exp, e_bt ! The expected open face area and the error in areas [H L ~> m2 or kg m-1]
  real :: e_open, e_spec, e_tot, e_2d ! Errors in transports [H L2 T-1 ~> m3 s-1 or kg s-1]
  real :: e_vel ! The error in velocities [L T-1 ~> m s-1]
  real :: e_h ! The error in thicknesses [H ~> m or kg m-2]
  real :: scale ! The size of the transports [H L2 T-1 ~> m3 s-1 or kg s-1]
  integer :: dir, i, j, k, f, is, ie, js, je
  character(len=40) :: name

  do dir=0,1
    write(name, '("cont_obc_",i0)') dir
    call init_cont(fx, st, name, with_obc=.true.)
    call set_fields(fx, st, 1, 3, 3)
    is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
    call alloc_BT(fx, BT)
    allocate(uhbt(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed), vhbt(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB))
    allocate(uhbt2(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed), vhbt2(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB))
    allocate(u_cor, mold=st%u) ; allocate(v_cor, mold=st%v)
    call find_targets(fx, st, uhbt, vhbt, .true.)
    scale = maxval(abs(uhbt(is-1:ie,js:je)))
    dt = dt_s * fx%US%s_to_T
    fx%G%first_direction = dir
    call continuity(st%u, st%v, st%hin, st%h, st%uh, st%vh, dt, fx%G, fx%GV, fx%US, st%CS, st%OBC, st%pbv, &
                    uhbt=uhbt, vhbt=vhbt, visc_rem_u=st%vr_u, visc_rem_v=st%vr_v, u_cor=u_cor, v_cor=v_cor, &
                    BT_cont=BT)
    fx%G%first_direction = 0
    trans_sum = 0.0 ; FA_exp = 0.0
    do k=1,fx%GV%ke
      trans_sum = trans_sum + (3.0e6 + 1.0e5*real(k)) / flux_to_mks(fx)
    enddo

    ! The specified transports and velocities
    e_spec = 0.0 ; e_vel = 0.0 ; e_tot = 0.0 ; e_bt = 0.0
    do j=js,je
      f = is + 5
      FA_exp = fx%GV%H_subroundoff * fx%G%dy_Cu(f,j)
      do k=1,fx%GV%ke
        FA_exp = FA_exp + ((3.0e6 + 1.0e5*real(k)) / flux_to_mks(fx)) / ((0.1 + 0.01*real(k)) * fx%US%m_s_to_L_T)
        e_vel = max(e_vel, abs(u_cor(f,j,k) - (0.1 + 0.01*real(k)) * fx%US%m_s_to_L_T))
      enddo
      e_spec = max(e_spec, abs(sum(st%uh(f,j,:)) - trans_sum))
      e_bt = max(e_bt, abs(BT%FA_u_W0(f,j) - FA_exp), abs(BT%FA_u_E0(f,j) - FA_exp), &
                 abs(BT%FA_u_WW(f,j) - FA_exp), abs(BT%FA_u_EE(f,j) - FA_exp), &
                 abs(BT%uBT_WW(f,j)), abs(BT%uBT_EE(f,j)))
    enddo
    do i=is,ie
      f = js + 2
      FA_exp = fx%GV%H_subroundoff * fx%G%dx_Cv(i,f)
      do k=1,fx%GV%ke
        FA_exp = FA_exp + ((3.0e6 + 1.0e5*real(k)) / flux_to_mks(fx)) / ((0.1 + 0.01*real(k)) * fx%US%m_s_to_L_T)
        e_vel = max(e_vel, abs(v_cor(i,f,k) - (0.1 + 0.01*real(k)) * fx%US%m_s_to_L_T))
      enddo
      e_spec = max(e_spec, abs(sum(st%vh(i,f,:)) - trans_sum))
      e_bt = max(e_bt, abs(BT%FA_v_S0(i,f) - FA_exp), abs(BT%FA_v_N0(i,f) - FA_exp), &
                 abs(BT%FA_v_SS(i,f) - FA_exp), abs(BT%FA_v_NN(i,f) - FA_exp), &
                 abs(BT%vBT_SS(i,f)), abs(BT%vBT_NN(i,f)))
    enddo
    call check_real(error, e_spec, 0.0, thr=1.0e-12*trans_sum, more="specified transports")
    call check_real(error, e_vel, 0.0, thr=1.0e-12*u_m_s*fx%US%m_s_to_L_T, more="specified velocities")
    call check_real(error, e_bt, 0.0, thr=1.0e-11*FA_exp, more="face areas of specified transports")

    ! The other faces have the prescribed transports, including those of the open boundaries
    do j=js,je ; do i=is-1,ie
      if (i /= is+5) e_tot = max(e_tot, abs(sum(st%uh(i,j,:)) - uhbt(i,j)))
    enddo ; enddo
    do j=js,je-1 ; do i=is,ie
      if (j /= js+2) e_tot = max(e_tot, abs(sum(st%vh(i,j,:)) - vhbt(i,j)))
    enddo ; enddo
    call check_real(error, e_tot, 0.0, thr=1.0e-9*scale, more="transports of faces that are not specified")

    ! The transport through an open boundary is the velocity times the thickness next to the boundary.
    e_open = 0.0 ; e_h = 0.0
    if (dir == 0) then
      do j=js,je ; do k=1,fx%GV%ke
        do f=is,is+2,2
          e_open = max(e_open, abs(st%uh(f,j,k) - fx%G%dy_Cu(f,j)*u_cor(f,j,k)*st%hin(f,j,k)))
          e_h = max(e_h, abs(BT%h_u(f,j,k) - st%hin(f,j,k)*st%vr_u(f,j,k)))
        enddo
        do f=is+4,is+6,2
          e_open = max(e_open, abs(st%uh(f,j,k) - fx%G%dy_Cu(f,j)*u_cor(f,j,k)*st%hin(f+1,j,k)))
          e_h = max(e_h, abs(BT%h_u(f,j,k) - st%hin(f+1,j,k)*st%vr_u(f,j,k)))
        enddo
      enddo ; enddo
    else
      do i=is,ie ; do k=1,fx%GV%ke
        do f=js,js+1
          e_open = max(e_open, abs(st%vh(i,f,k) - fx%G%dx_Cv(i,f)*v_cor(i,f,k)*st%hin(i,f,k)))
          e_h = max(e_h, abs(BT%h_v(i,f,k) - st%hin(i,f,k)*st%vr_v(i,f,k)))
        enddo
        do f=js+3,js+4
          e_open = max(e_open, abs(st%vh(i,f,k) - fx%G%dx_Cv(i,f)*v_cor(i,f,k)*st%hin(i,f+1,k)))
          e_h = max(e_h, abs(BT%h_v(i,f,k) - st%hin(i,f+1,k)*st%vr_v(i,f,k)))
        enddo
      enddo ; enddo
    endif
    call check_real(error, e_open, 0.0, thr=1.0e-12*scale, more="transport through open boundaries")
    call check_real(error, e_h, 0.0, thr=1.0e-12*maxval(st%hin), more="effective thickness at open boundaries")

    ! The 2-d transports of the plain flux calculation
    call continuity_fluxes(st%u, st%v, st%hin, uhbt2, vhbt2, dt, fx%G, fx%GV, fx%US, st%CS, st%OBC, st%pbv)
    e_2d = 0.0
    do j=js,je
      e_2d = max(e_2d, abs(uhbt2(is+5,j) - trans_sum))
      do f=is,is+2,2
        e_2d = max(e_2d, abs(uhbt2(f,j) - sum(fx%G%dy_Cu(f,j)*st%u(f,j,:)*st%hin(f,j,:))))
      enddo
      do f=is+4,is+6,2
        e_2d = max(e_2d, abs(uhbt2(f,j) - sum(fx%G%dy_Cu(f,j)*st%u(f,j,:)*st%hin(f+1,j,:))))
      enddo
    enddo
    do i=is,ie
      e_2d = max(e_2d, abs(vhbt2(i,js+2) - trans_sum))
      do f=js,js+1
        e_2d = max(e_2d, abs(vhbt2(i,f) - sum(fx%G%dx_Cv(i,f)*st%v(i,f,:)*st%hin(i,f,:))))
      enddo
      do f=js+3,js+4
        e_2d = max(e_2d, abs(vhbt2(i,f) - sum(fx%G%dx_Cv(i,f)*st%v(i,f,:)*st%hin(i,f+1,:))))
      enddo
    enddo
    call check_real(error, e_2d, 0.0, thr=1.0e-12*scale, more="2-d transports with open boundaries")

    ! The 2-d transports with loop bounds, and the thicknesses at the faces without the viscous remnant
    allocate(hW, source=st%hin) ; allocate(hE, source=st%hin) ; allocate(h_u, source=st%uh)
    allocate(h_v, source=st%vh) ; allocate(uh2d, source=uhbt2) ; allocate(vh2d, source=vhbt2)
    LB = set_continuity_loop_bounds(fx%G, st%CS)
    call zonal_edge_thickness(st%hin, hW, hE, fx%G, fx%GV, fx%US, st%CS, st%OBC)
    call zonal_BT_mass_flux(st%u, st%hin, hW, hE, uh2d, dt, fx%G, fx%GV, fx%US, st%CS, st%OBC, &
                            st%pbv%por_face_areaU, LB)
    call zonal_flux_thickness(st%u, st%hin, hW, hE, h_u, dt, fx%G, fx%GV, fx%US, LB, .false., .true., st%OBC, &
                              st%pbv%por_face_areaU)
    e_h = 0.0
    do j=js,je ; do k=1,fx%GV%ke
      do f=is,is+2,2 ; e_h = max(e_h, abs(h_u(f,j,k) - st%hin(f,j,k))) ; enddo
      do f=is+4,is+6,2 ; e_h = max(e_h, abs(h_u(f,j,k) - st%hin(f+1,j,k))) ; enddo
    enddo ; enddo
    call check_real(error, e_h, 0.0, thr=1.0e-12*maxval(st%hin), more="zonal face thickness at open boundaries")
    call check_real(error, maxval(abs(uh2d(is-1:ie,js:je) - uhbt2(is-1:ie,js:je))), 0.0, thr=1.0e-12*scale, &
                    more="2-d zonal transport with loop bounds")
    call meridional_edge_thickness(st%hin, hW, hE, fx%G, fx%GV, fx%US, st%CS, st%OBC)
    call meridional_BT_mass_flux(st%v, st%hin, hW, hE, vh2d, dt, fx%G, fx%GV, fx%US, st%CS, st%OBC, &
                                 st%pbv%por_face_areaV, LB)
    call meridional_flux_thickness(st%v, st%hin, hW, hE, h_v, dt, fx%G, fx%GV, fx%US, LB, .false., .true., st%OBC, &
                                   st%pbv%por_face_areaV)
    e_h = 0.0
    do i=is,ie ; do k=1,fx%GV%ke
      do f=js,js+1 ; e_h = max(e_h, abs(h_v(i,f,k) - st%hin(i,f,k))) ; enddo
      do f=js+3,js+4 ; e_h = max(e_h, abs(h_v(i,f,k) - st%hin(i,f+1,k))) ; enddo
    enddo ; enddo
    call check_real(error, e_h, 0.0, thr=1.0e-12*maxval(st%hin), more="meridional face thickness at open boundaries")
    call check_real(error, maxval(abs(vh2d(is:ie,js:je-1) - vhbt2(is:ie,js:je-1))), 0.0, thr=1.0e-12*scale, &
                    more="2-d meridional transport with loop bounds")
    deallocate(hW, hE, h_u, h_v, uh2d, vh2d)
    deallocate(uhbt, vhbt, uhbt2, vhbt2, u_cor, v_cor, BT)
    call test_fixture_end(fx)
  enddo
end subroutine test_obc

!> The 3-d fluxes of the flux calculation are those of the first step of the solver, the 2-d fluxes are their
!! vertical sums, and the thickness fluxes of the faces are as used by the barotropic solver
subroutine test_fluxes(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(cont_state) :: st ! The state
  real, allocatable :: uh3(:,:,:), vh3(:,:,:), uhbt(:,:), vhbt(:,:)
      ! Transports and their vertical sums [H L2 T-1 ~> m3 s-1 or kg s-1]
  real, allocatable :: hW(:,:,:), hE(:,:,:), h_u(:,:,:), h_v(:,:,:)
      ! Edge thicknesses and face thicknesses [H ~> m or kg m-2]
  real :: dt ! The time step [T ~> s]
  real :: err_z, err_m ! The largest differences in the zonal and meridional transports [H L2 T-1 ~> m3 s-1]
  integer :: n, i, j, k, is, ie, js, je
  type(cont_loop_bounds_type) :: LB ! The loop bounds
  character(len=40) :: name

  do n=1,n_var
    write(name, '("cont_fluxes_",i0)') n
    call init_cont(fx, st, name, variants(n:n))
    call set_fields(fx, st, 1, 3, 3)
    is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
    dt = dt_s * fx%US%s_to_T
    allocate(uh3, source=st%uh) ; allocate(vh3, source=st%vh)
    allocate(uhbt(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed), vhbt(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB))
    call continuity_fluxes(st%u, st%v, st%hin, uh3, vh3, dt, fx%G, fx%GV, fx%US, st%CS, st%OBC, st%pbv)
    call continuity_fluxes(st%u, st%v, st%hin, uhbt, vhbt, dt, fx%G, fx%GV, fx%US, st%CS, st%OBC, st%pbv)
    ! The transports of the first direction of the solver are found from the initial thicknesses
    call run_cont(fx, st, 0)
    err_z = max_diff(st%uh(is-1:ie,js:je,:), uh3(is-1:ie,js:je,:))
    call check_real(error, err_z, 0.0, thr=1.0e-12*maxval(abs(uh3)), more="zonal transport matches the solver, " &
                    //trim(variants(n)))
    call run_cont(fx, st, 1)
    err_m = max_diff(st%vh(is:ie,js-1:je,:), vh3(is:ie,js-1:je,:))
    call check_real(error, err_m, 0.0, thr=1.0e-12*maxval(abs(uh3)), more="meridional transport matches the " // &
                    "solver, "//trim(variants(n)))
    err_z = 0.0 ; err_m = 0.0
    do j=js,je ; do i=is-1,ie ; err_z = max(err_z, abs(uhbt(i,j) - sum(uh3(i,j,:)))) ; enddo ; enddo
    do j=js-1,je ; do i=is,ie ; err_m = max(err_m, abs(vhbt(i,j) - sum(vh3(i,j,:)))) ; enddo ; enddo
    call check_real(error, err_z, 0.0, thr=1.0e-12*maxval(abs(uh3)), more="2-d zonal transport is the vertical sum")
    call check_real(error, err_m, 0.0, thr=1.0e-12*maxval(abs(uh3)), &
                    more="2-d meridional transport is the vertical sum")
    ! The thickness of the zonal faces for the barotropic solver
    allocate(hW, source=st%hin) ; allocate(hE, source=st%hin) ; allocate(h_u, source=st%uh)
    call zonal_edge_thickness(st%hin, hW, hE, fx%G, fx%GV, fx%US, st%CS, st%OBC)
    LB = set_continuity_loop_bounds(fx%G, st%CS)
    call zonal_flux_thickness(st%u, st%hin, hW, hE, h_u, dt, fx%G, fx%GV, fx%US, LB, .false., .true., st%OBC, &
                              st%pbv%por_face_areaU)
    ! In each cell the effective thickness is that of the flux divided by the velocity, for the non-marginal case
    call zonal_flux_thickness(st%u, st%hin, hW, hE, h_u, dt, fx%G, fx%GV, fx%US, LB, .false., .false., st%OBC, &
                              st%pbv%por_face_areaU, visc_rem_u=st%vr_u)
    err_z = 0.0
    do k=1,fx%GV%ke ; do j=js,je ; do i=is-1,ie
      if (abs(st%u(i,j,k)) > 0.0) &
        err_z = max(err_z, abs(h_u(i,j,k) - uh3(i,j,k)/(st%u(i,j,k)*fx%G%dy_Cu(i,j))))
    enddo ; enddo ; enddo
    call check_real(error, err_z, 0.0, thr=1.0e-10*maxval(st%hin), more="flux thickness is flux / (u dy), " // &
                    trim(variants(n)))
    ! With no flow the effective thickness is the mean of the facing edge thicknesses
    st%u(:,:,:) = 0.0
    call zonal_flux_thickness(st%u, st%hin, hW, hE, h_u, dt, fx%G, fx%GV, fx%US, LB, .false., .false., st%OBC, &
                              st%pbv%por_face_areaU)
    err_z = 0.0
    do k=1,fx%GV%ke ; do j=js,je ; do i=is-1,ie
      err_z = max(err_z, abs(h_u(i,j,k) - 0.5*(hW(i+1,j,k) + hE(i,j,k))))
    enddo ; enddo ; enddo
    call check_real(error, err_z, 0.0, thr=1.0e-12*maxval(st%hin), more="flux thickness with no zonal flow")
    ! The same for the meridional faces, from the thicknesses and edge thicknesses of the meridional reconstruction
    allocate(h_v, source=vh3)
    call meridional_edge_thickness(st%hin, hW, hE, fx%G, fx%GV, fx%US, st%CS, st%OBC)
    h_v(:,:,:) = 0.0
    call meridional_flux_thickness(st%v, st%hin, hW, hE, h_v, dt, fx%G, fx%GV, fx%US, LB, .false., .false., st%OBC, &
                                   st%pbv%por_face_areaV, visc_rem_v=st%vr_v)
    err_m = 0.0
    do k=1,fx%GV%ke ; do j=js,je-1 ; do i=is,ie
      if (abs(st%v(i,j,k)) > 0.0) &
        err_m = max(err_m, abs(h_v(i,j,k) - vh3(i,j,k)/(st%v(i,j,k)*fx%G%dx_Cv(i,j))))
    enddo ; enddo ; enddo
    call check_real(error, err_m, 0.0, thr=1.0e-10*maxval(st%hin), more="meridional flux thickness is flux / " // &
                    "(v dx), "//trim(variants(n)))
    st%v(:,:,:) = 0.0
    call meridional_flux_thickness(st%v, st%hin, hW, hE, h_v, dt, fx%G, fx%GV, fx%US, LB, .false., .true., st%OBC, &
                                   st%pbv%por_face_areaV)
    err_m = 0.0
    do k=1,fx%GV%ke ; do j=js,je-1 ; do i=is,ie
      err_m = max(err_m, abs(h_v(i,j,k) - 0.5*(hW(i,j+1,k) + hE(i,j,k))))
    enddo ; enddo ; enddo
    call check_real(error, err_m, 0.0, thr=1.0e-12*maxval(st%hin), more="flux thickness with no meridional flow")
    deallocate(uh3, vh3, uhbt, vhbt, hW, hE, h_u, h_v)
    call test_fixture_end(fx)
  enddo
end subroutine test_fluxes

!> The thicknesses are updated by the convergence of the transports, with a floor on the thickness, either from
!! separate initial thicknesses or in place
subroutine test_convergence(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(cont_state) :: st ! The state
  type(cont_loop_bounds_type) :: LB ! The loop bounds
  real :: dt, a, expect ! The time step [T ~> s], the transport gradient [H L2 T-1] and the expected thickness [H]
  integer :: i, j, k, is, ie, js, je

  call init_cont(fx, st, "cont_converge")
  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
  dt = dt_s * fx%US%s_to_T
  LB = set_continuity_loop_bounds(fx%G, st%CS)
  call set_fields(fx, st, 4, 1, 1)
  ! A transport that increases by a each face gives a thickness change of -dt a / area in each cell.  The
  ! transport difference is that of a flux of 1e7 m3 s-1 per face, which takes 3 m off in a time step.
  a = 1.0e6 / flux_to_mks(fx)
  do k=1,fx%GV%ke ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%IsdB,fx%G%IedB
    st%uh(i,j,k) = a * real(k) * real(i)
  enddo ; enddo ; enddo
  do k=1,fx%GV%ke ; do j=fx%G%JsdB,fx%G%JedB ; do i=fx%G%isd,fx%G%ied
    st%vh(i,j,k) = -2.0 * a * real(j)
  enddo ; enddo ; enddo
  ! With separate input thicknesses the output is the input less the convergence
  call continuity_zonal_convergence(st%h, st%uh, dt, fx%G, fx%GV, LB, hin=st%hin)
  do k=1,fx%GV%ke
    expect = st%hin(is,js,k) - (dt * a * real(k)) * fx%G%IareaT(is,js)
    call check_real(error, st%h(is+1,js+1,k), expect, rel=.true., thr=1.0e-12, more="zonal convergence")
  enddo
  ! Updating in place from the result has a second step of the same size
  call continuity_zonal_convergence(st%h, st%uh, dt, fx%G, fx%GV, LB)
  do k=1,fx%GV%ke
    expect = st%hin(is,js,k) - 2.0 * (dt * a * real(k)) * fx%G%IareaT(is,js)
    call check_real(error, st%h(is,js,k), expect, rel=.true., thr=1.0e-12, more="zonal convergence in place")
  enddo
  ! A floor on the thickness
  call continuity_zonal_convergence(st%h, st%uh, dt*100.0, fx%G, fx%GV, LB, hmin=0.5*st%hin(is,js,1))
  call check_real(error, minval(st%h(is:ie,js:je,:)), 0.5*st%hin(is,js,1), more="floor of 0.5 h on the thickness")
  ! Meridional convergence: vh decreases by 2 a per face, so the thickness grows
  st%h(:,:,:) = st%hin(:,:,:)
  call continuity_merdional_convergence(st%h, st%vh, dt, fx%G, fx%GV, LB, hin=st%hin)
  do k=1,fx%GV%ke
    expect = st%hin(is,js,k) + (dt * 2.0 * a) * fx%G%IareaT(is,js)
    call check_real(error, st%h(is,js,k), expect, rel=.true., thr=1.0e-12, more="meridional convergence")
  enddo
  call continuity_merdional_convergence(st%h, st%vh, dt, fx%G, fx%GV, LB)
  do k=1,fx%GV%ke
    expect = st%hin(is,js,k) + 2.0 * (dt * 2.0 * a) * fx%G%IareaT(is,js)
    call check_real(error, st%h(is,js,k), expect, rel=.true., thr=1.0e-12, more="meridional convergence in place")
  enddo
  call continuity_merdional_convergence(st%h, -st%vh, dt*100.0, fx%G, fx%GV, LB, hmin=0.25*st%hin(is,js,1))
  call check_real(error, minval(st%h(is:ie,js:je,:)), 0.25*st%hin(is,js,1), more="floor of 0.25 h on the thickness")
  call test_fixture_end(fx)
end subroutine test_convergence

!> The answers do not depend on the sizes of the blocks that the loops of the solver use
subroutine test_blocks(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(cont_state) :: st ! The state
  real, allocatable :: h_ref(:,:,:), uh_ref(:,:,:), vh_ref(:,:,:)
      ! The thicknesses [H ~> m or kg m-2] and transports [H L2 T-1 ~> m3 s-1] with the default blocks
  character(len=60), parameter :: opts(4) = [ character(len=60) :: 'CONTINUITY_NIBLOCK = 3', &
      'CONTINUITY_NJBLOCK = 0', 'CONTINUITY_NKBLOCK = 0', 'CONTINUITY_NKBLOCK = 2' ] ! The block sizes
  character(len=60) :: lines(1) ! A parameter line
  integer :: n, dir, is, ie, js, je
  character(len=40) :: name

  do dir=0,1
    call init_cont(fx, st, "cont_blocks_ref")
    call set_fields(fx, st, 1, 3, 3)
    call run_cont(fx, st, dir)
    allocate(h_ref, source=st%h) ; allocate(uh_ref, source=st%uh) ; allocate(vh_ref, source=st%vh)
    call test_fixture_end(fx)
    do n=1,size(opts)
      write(name, '("cont_blocks_",i0,"_",i0)') n, dir
      lines(1) = opts(n)
      call init_cont(fx, st, name, lines)
      call set_fields(fx, st, 1, 3, 3)
      call run_cont(fx, st, dir)
      is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
      call check_real(error, max_diff(st%h(is:ie,js:je,:), h_ref(is:ie,js:je,:)), 0.0, more="thickness with "// &
                      trim(opts(n)))
      call check_real(error, max_diff(st%uh(is-1:ie,js:je,:), uh_ref(is-1:ie,js:je,:)), 0.0, &
                      more="zonal transport with "//trim(opts(n)))
      call check_real(error, max_diff(st%vh(is:ie,js-1:je,:), vh_ref(is:ie,js-1:je,:)), 0.0, &
                      more="meridional transport with "//trim(opts(n)))
      call test_fixture_end(fx)
    enddo
    deallocate(h_ref, uh_ref, vh_ref)
  enddo
end subroutine test_blocks

!> On a uniform grid the CFL numbers based on the face lengths and areas are the same as those from the grid
!! spacing, so the answers do not change with CONT_PPM_VOLUME_BASED_CFL
subroutine test_vol_cfl(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(cont_state) :: st ! The state
  real, allocatable :: h_ref(:,:,:), uh_ref(:,:,:), vh_ref(:,:,:)
      ! The thicknesses [H ~> m or kg m-2] and transports [H L2 T-1 ~> m3 s-1] with the default CFL numbers
  integer :: is, ie, js, je

  call init_cont(fx, st, "cont_vol_ref")
  call set_fields(fx, st, 1, 3, 3)
  call run_cont(fx, st, 0)
  allocate(h_ref, source=st%h) ; allocate(uh_ref, source=st%uh) ; allocate(vh_ref, source=st%vh)
  call test_fixture_end(fx)
  call init_cont(fx, st, "cont_vol_vol", [character(len=60) :: 'CONT_PPM_VOLUME_BASED_CFL = True'])
  call set_fields(fx, st, 1, 3, 3)
  call run_cont(fx, st, 0)
  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
  call check_real(error, max_diff(st%h(is:ie,js:je,:), h_ref(is:ie,js:je,:)), 0.0, thr=1.0e-12*maxval(h_ref), &
                  more="thickness with volume based CFL numbers")
  call check_real(error, max_diff(st%uh(is-1:ie,js:je,:), uh_ref(is-1:ie,js:je,:)), 0.0, &
                  thr=1.0e-12*maxval(abs(uh_ref)), more="zonal transport with volume based CFL numbers")
  call check_real(error, max_diff(st%vh(is:ie,js-1:je,:), vh_ref(is:ie,js-1:je,:)), 0.0, &
                  thr=1.0e-12*maxval(abs(uh_ref)), more="meridional transport with volume based CFL numbers")
  call test_fixture_end(fx)
end subroutine test_vol_cfl

end module MOM_continuity_PPM_tests
