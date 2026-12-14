! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the Coriolis and momentum advection accelerations of MOM_CoriolisAdv.
!!
!! The tests run on the shared grid of the test fixture, which a driver sets to an 8 x 6 x 5 beta-plane Cartesian
!! grid with 100 km cells and 4 halo points.  As in the model, the grid is periodic in x and has walls to the
!! north and south, so fields that a test fills in the halos are wrapped in x, and the meridional transports are
!! zero on the walls when a test needs that.
!!
!! Expected values come from limiting cases and exact properties of the schemes:
!!  - with no flow there is no acceleration;
!!  - with uniform thicknesses and an f-plane, a uniform zonal flow u gives CAv = -f*u and a uniform meridional
!!    flow v gives CAu = f*v with every scheme (with a transport that is the velocity times the thickness);
!!  - with uniform thicknesses and a uniform meridional flow on a beta plane, the centered schemes give the mean
!!    of the Coriolis parameters at the two corners of the u point times v, whereas the first order upwind
!!    advection of potential vorticity gives the value on the upstream side;
!!  - the Sadourny energy scheme, the Arakawa and Hsu scheme, the Arakawa and Lamb scheme and the blend of these
!!    do no net work, so with any thicknesses and transports sum(uh*CAu*dxCu) + sum(vh*CAv*dyCv) = 0 (once the
!!    kinetic energy gradient is removed and the transports through the walls are zero), whereas the enstrophy
!!    conserving form of Sadourny does not;
!!  - the discrete gradient of the kinetic energy of a flow that varies linearly in space is that of
!!    d/dx(u**2/2) = u du/dx, exactly for the Arakawa form and for the third order upwind forms, and as the mean
!!    of the two neighboring velocities for the first order Gudonov forms;
!!  - the vorticity of a shear flow u = -S*y is S, and the no-slip condition doubles it on the walls;
!!  - the blend of Arakawa and Lamb, Arakawa and Hsu, and Sadourny energy schemes reduces to Arakawa and Lamb for
!!    uniform thicknesses and to Sadourny's energy scheme where the ratio of the thicknesses is large;
!!  - the energy dissipating form of Sadourny's scheme agrees with the energy conserving form when the transports
!!    agree with the centered estimates, and the number of layers that are done at once does not change the answers.
!! Results are compared in MKS units where that matters, so a run with dimensional rescaling tests dimensional
!! consistency.
module MOM_CoriolisAdv_tests

use MOM_CoriolisAdv, only : CoriolisAdv_CS, CoriolisAdv_init, CorAdCalc, CoriolisAdv_end, CoriolisAdv_stencil
use MOM_grid, only : ocean_grid_type
use MOM_open_boundary, only : ocean_OBC_type, OBC_segment_type
use MOM_open_boundary, only : OBC_DIRECTION_E, OBC_DIRECTION_W, OBC_DIRECTION_N, OBC_DIRECTION_S
use MOM_open_boundary, only : OBC_VORTICITY_ZERO, OBC_VORTICITY_FREESLIP, OBC_VORTICITY_COMPUTED
use MOM_open_boundary, only : OBC_VORTICITY_SPECIFIED
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end, shared_grid_copy
use MOM_test_fixture, only : save_shared_grid, restore_shared_grid, set_test_fplane
use MOM_testdrive_utils, only : check, check_real, check_int_array, to_string
use MOM_variables, only : accel_diag_ptrs, porous_barrier_type
use MOM_wave_interface, only : wave_parameters_CS
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

#include <MOM_memory.h>

public :: collect_tests, collect_weno_tests, cor_state, init_cor, fill_fields, run_cor
public :: scheme_names, n_scheme

integer, parameter :: n_scheme = 9  !< The number of Coriolis schemes
character(len=24), parameter :: scheme_names(n_scheme) = [ character(len=24) :: 'SADOURNY75_ENERGY', &
    'ARAKAWA_HSU90', 'ROBUST_ENSTRO', 'SADOURNY75_ENSTRO', 'ARAKAWA_LAMB81', 'ARAKAWA_LAMB_BLEND', &
    'WENOVI3RD_PV_ENSTRO', 'WENOVI5TH_PV_ENSTRO', 'WENOVI7TH_PV_ENSTRO' ] !< The names of the Coriolis schemes

real, parameter :: f0_mks = 1.0e-4   !< The Coriolis parameter at the southern wall of the grid [s-1]
real, parameter :: beta_mks = 1.0e-11 !< The northward gradient of the Coriolis parameter [m-1 s-1]
real, parameter :: dx_m = 1.0e5      !< The grid spacing [m]

!> The model state and control structure that a test uses
type :: cor_state
  type(CoriolisAdv_CS) :: CS              !< The control structure of the Coriolis and advection terms
  type(accel_diag_ptrs) :: AD             !< The acceleration diagnostics
  type(ocean_OBC_type), pointer :: OBC => NULL() !< The open boundary structure, which is not associated
  type(porous_barrier_type) :: pbv        !< The porous barrier fractional open areas, which are all 1
  type(wave_parameters_CS), pointer :: Waves => NULL() !< The surface wave structure, or null
  real, allocatable :: h(:,:,:)           !< Layer thicknesses [H ~> m or kg m-2]
  real, allocatable :: u(:,:,:)           !< Zonal velocity [L T-1 ~> m s-1]
  real, allocatable :: v(:,:,:)           !< Meridional velocity [L T-1 ~> m s-1]
  real, allocatable :: uh(:,:,:)          !< Zonal transport [H L2 T-1 ~> m3 s-1 or kg s-1]
  real, allocatable :: vh(:,:,:)          !< Meridional transport [H L2 T-1 ~> m3 s-1 or kg s-1]
  real, allocatable :: CAu(:,:,:)         !< Zonal acceleration [L T-2 ~> m s-2]
  real, allocatable :: CAv(:,:,:)         !< Meridional acceleration [L T-2 ~> m s-2]
end type cor_state

contains

!> Collect the tests of the WENO schemes for the vorticity, which need a taller grid than the other tests
subroutine collect_weno_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("WENO schemes are exact for linear potential vorticity", test_weno), &
            new_unittest("WENO schemes at v points reduce their order next to land", test_weno_land) ]
end subroutine collect_weno_tests

!> Collect the tests of the Coriolis and advection terms
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("stencil sizes follow the scheme", test_stencil), &
    new_unittest("no flow gives no acceleration", test_rest), &
    new_unittest("uniform flow on an f-plane", test_uniform_fplane), &
    new_unittest("uniform meridional flow on a beta plane", test_beta_plane), &
    new_unittest("zonal gradient of kinetic energy", test_ke_x), &
    new_unittest("meridional gradient of kinetic energy", test_ke_y), &
    new_unittest("Coriolis terms do no work", test_energy), &
    new_unittest("blended scheme limits", test_blend), &
    new_unittest("blended scheme between the limits", test_blend_weights), &
    new_unittest("energy dissipating scheme", test_en_dis), &
    new_unittest("bounded Coriolis terms", test_bound), &
    new_unittest("vorticity of a shear flow and the no-slip condition", test_shear), &
    new_unittest("blocks of layers do not change the answers", test_nkblock), &
    new_unittest("Stokes drift in the vorticity", test_stokes), &
    new_unittest("vorticity on open boundaries", test_obc) ]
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
integer function iwf(G, ii)
  type(ocean_grid_type), intent(in) :: G  !< The grid
  integer,               intent(in) :: ii !< An I-index, possibly in the halo

  iwf = (G%isc-1) + modulo(ii - (G%isc-1), G%iec - G%isc + 1)
end function iwf

!> The thickness of the test profiles at a point [H ~> m or kg m-2]
!!
!! The profiles are 1, uniform in x and y but different for each layer; 2, a smooth variation in both directions;
!! and 3, alternating pairs of 1 m thin and 100 m thick columns in x.
real function h_prof(fx, kind, i, j, k)
  type(test_fixture_type), intent(in) :: fx   !< The model setup
  integer,                 intent(in) :: kind !< The profile
  integer,                 intent(in) :: i    !< The i-index
  integer,                 intent(in) :: j    !< The j-index
  integer,                 intent(in) :: k    !< The layer
  ! Local variables
  real :: hm ! The thickness [m]
  real :: pi ! The ratio of the circumference of a circle to its diameter [nondim]
  integer :: ni ! The number of columns in the domain

  ni = fx%G%iec - fx%G%isc + 1 ; pi = 4.0 * atan(1.0)
  select case (kind)
    case (1) ; hm = 10.0 * (1.0 + 0.5*real(k-1))
    case (2) ; hm = 20.0 + 5.0*real(k) + 8.0*sin(2.0*pi*real(iw(fx%G,i)-fx%G%isc+1)/real(ni)) + 4.0*cos(0.9*real(j))
    case (3)
      hm = 1.0
      if (modulo(iw(fx%G,i) - fx%G%isc, 4) >= 2) hm = 100.0
    case default ; hm = 0.0
  end select
  h_prof = hm * fx%GV%m_to_H
end function h_prof

!> The zonal velocity of the test profiles at a face [L T-1 ~> m s-1]
!!
!! The profiles are 0, zero; 1, uniform and positive; 2, a variation in all directions with a nonzero mean; and
!! 3, uniform and negative.
real function u_prof(fx, kind, ii, j, k)
  type(test_fixture_type), intent(in) :: fx   !< The model setup
  integer,                 intent(in) :: kind !< The profile
  integer,                 intent(in) :: ii   !< The I-index
  integer,                 intent(in) :: j    !< The j-index
  integer,                 intent(in) :: k    !< The layer
  ! Local variables
  real :: um ! The velocity [m s-1]
  real :: pi ! The ratio of the circumference of a circle to its diameter [nondim]

  pi = 4.0 * atan(1.0)
  select case (kind)
    case (1) ; um = 0.5
    case (2) ; um = 0.1 + 0.4*sin(2.0*pi*real(iwf(fx%G,ii)-fx%G%isc+1)/real(fx%G%iec-fx%G%isc+1) + &
                                  0.7*real(j) + 0.5*real(k))
    case (3) ; um = -0.5
    case default ; um = 0.0
  end select
  u_prof = um * fx%US%m_s_to_L_T
end function u_prof

!> The meridional velocity of the test profiles at a face [L T-1 ~> m s-1]
!!
!! The profiles are 0, zero; 1, uniform and positive, including on the walls; 2, a variation in all directions
!! that is zero on the walls; and 3, uniform and negative, including on the walls.
real function v_prof(fx, kind, i, jj, k)
  type(test_fixture_type), intent(in) :: fx   !< The model setup
  integer,                 intent(in) :: kind !< The profile
  integer,                 intent(in) :: i    !< The i-index
  integer,                 intent(in) :: jj   !< The J-index
  integer,                 intent(in) :: k    !< The layer
  ! Local variables
  real :: vm ! The velocity [m s-1]
  real :: pi ! The ratio of the circumference of a circle to its diameter [nondim]

  pi = 4.0 * atan(1.0)
  select case (kind)
    case (1) ; vm = 0.3
    case (2)
      vm = 0.1 + 0.3*cos(2.0*pi*real(iw(fx%G,i)-fx%G%isc+1)/real(fx%G%iec-fx%G%isc+1) + 0.4*real(jj) + 0.9*real(k))
      if ((jj <= fx%G%jsc-1) .or. (jj >= fx%G%jec)) vm = 0.0
    case (3) ; vm = -0.3
    case default ; vm = 0.0
  end select
  v_prof = vm * fx%US%m_s_to_L_T
end function v_prof

!> Set up the model with the parameters of a test and allocate its state, which is all zero
subroutine init_cor(fx, st, name, lines)
  type(test_fixture_type), target, intent(inout) :: fx !< The model setup
  type(cor_state), target, intent(out)   :: st    !< The state
  character(len=*),        intent(in)    :: name  !< A name for the test
  character(len=*), optional, intent(in) :: lines(:) !< Lines of MOM_input text for the test
  ! Local variables
  integer :: isd, ied, jsd, jed, IsdB, IedB, JsdB, JedB, nz

  call test_fixture_init(fx, name, lines)
  call CoriolisAdv_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, st%AD, st%CS)
  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed
  IsdB = fx%G%IsdB ; IedB = fx%G%IedB ; JsdB = fx%G%JsdB ; JedB = fx%G%JedB ; nz = fx%GV%ke
  allocate(st%h(isd:ied,jsd:jed,nz), source=0.0)
  allocate(st%u(IsdB:IedB,jsd:jed,nz), source=0.0)
  allocate(st%v(isd:ied,JsdB:JedB,nz), source=0.0)
  allocate(st%uh(IsdB:IedB,jsd:jed,nz), source=0.0)
  allocate(st%vh(isd:ied,JsdB:JedB,nz), source=0.0)
  allocate(st%CAu(IsdB:IedB,jsd:jed,nz), source=0.0)
  allocate(st%CAv(isd:ied,JsdB:JedB,nz), source=0.0)
  allocate(st%pbv%por_face_areaU(IsdB:IedB,jsd:jed,nz), source=1.0)
  allocate(st%pbv%por_face_areaV(isd:ied,JsdB:JedB,nz), source=1.0)
end subroutine init_cor

!> Set the thicknesses and velocities from the profiles, in all of the halos as well as the computational domain,
!! and the transports as the velocities times the arithmetic mean thicknesses at the faces times the face widths
subroutine fill_fields(fx, st, hk, uk, vk)
  type(test_fixture_type), intent(in)    :: fx !< The model setup
  type(cor_state),         intent(inout) :: st !< The state
  integer,                 intent(in)    :: hk !< The thickness profile
  integer,                 intent(in)    :: uk !< The zonal velocity profile
  integer,                 intent(in)    :: vk !< The meridional velocity profile
  integer :: i, j, k

  do k=1,fx%GV%ke
    do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
      st%h(i,j,k) = h_prof(fx, hk, i, j, k)
    enddo ; enddo
    do j=fx%G%jsd,fx%G%jed ; do i=fx%G%IsdB,fx%G%IedB
      st%u(i,j,k) = u_prof(fx, uk, i, j, k)
    enddo ; enddo
    do j=fx%G%JsdB,fx%G%JedB ; do i=fx%G%isd,fx%G%ied
      st%v(i,j,k) = v_prof(fx, vk, i, j, k)
    enddo ; enddo
  enddo
  call set_transports(fx, st)
end subroutine fill_fields

!> Set the transports from the velocities and thicknesses
subroutine set_transports(fx, st)
  type(test_fixture_type), intent(in)    :: fx !< The model setup
  type(cor_state),         intent(inout) :: st !< The state
  integer :: i, j, k

  do k=1,fx%GV%ke
    do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied-1
      st%uh(i,j,k) = st%u(i,j,k) * fx%G%dy_Cu(i,j) * (0.5 * (st%h(i,j,k) + st%h(i+1,j,k)))
    enddo ; enddo
    do j=fx%G%jsd,fx%G%jed-1 ; do i=fx%G%isd,fx%G%ied
      st%vh(i,j,k) = st%v(i,j,k) * fx%G%dx_Cv(i,j) * (0.5 * (st%h(i,j,k) + st%h(i,j+1,k)))
    enddo ; enddo
  enddo
end subroutine set_transports

!> Calculate the Coriolis and advection accelerations of the state
subroutine run_cor(fx, st)
  type(test_fixture_type), intent(inout) :: fx !< The model setup
  type(cor_state),         intent(inout) :: st !< The state

  st%CAu(:,:,:) = 0.0 ; st%CAv(:,:,:) = 0.0
  if (associated(st%Waves)) then
    call CorAdCalc(st%u, st%v, st%h, st%uh, st%vh, st%CAu, st%CAv, st%OBC, st%AD, fx%G, fx%GV, fx%US, st%CS, &
                   st%pbv, st%Waves)
  else
    call CorAdCalc(st%u, st%v, st%h, st%uh, st%vh, st%CAu, st%CAv, st%OBC, st%AD, fx%G, fx%GV, fx%US, st%CS, &
                   st%pbv)
  endif
end subroutine run_cor

!> Allocate the arrays that receive the gradient of kinetic energy terms of the state
subroutine alloc_gradKE(fx, st)
  type(test_fixture_type), intent(in)    :: fx !< The model setup
  type(cor_state),         intent(inout) :: st !< The state

  allocate(st%AD%gradKEu(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,fx%GV%ke), source=0.0)
  allocate(st%AD%gradKEv(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,fx%GV%ke), source=0.0)
end subroutine alloc_gradKE

!> The largest difference between the zonal accelerations and the expected values, scaled by the larger of the
!! largest expected value and tiny [nondim]
real function max_rel_u(fx, a, e, nk, j0, j1)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  real,                    intent(in) :: a(fx%G%IsdB:,fx%G%jsd:,:) !< The accelerations [L T-2 ~> m s-2]
  real,                    intent(in) :: e(fx%G%IsdB:,fx%G%jsd:,:) !< The expected values [L T-2 ~> m s-2]
  integer,                 intent(in) :: nk !< The number of layers to check
  integer,                 intent(in) :: j0 !< The first row to check
  integer,                 intent(in) :: j1 !< The last row to check
  ! Local variables
  real :: scale ! The scale of the expected values [L T-2 ~> m s-2]

  scale = max(maxval(abs(e(fx%G%IscB:fx%G%IecB,j0:j1,1:nk))), tiny(1.0))
  max_rel_u = maxval(abs(a(fx%G%IscB:fx%G%IecB,j0:j1,1:nk) - e(fx%G%IscB:fx%G%IecB,j0:j1,1:nk))) / scale
end function max_rel_u

!> The largest difference between the meridional accelerations and the expected values, scaled by the larger of the
!! largest expected value and tiny [nondim]
real function max_rel_v(fx, a, e, nk, j0, j1)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  real,                    intent(in) :: a(fx%G%isd:,fx%G%JsdB:,:) !< The accelerations [L T-2 ~> m s-2]
  real,                    intent(in) :: e(fx%G%isd:,fx%G%JsdB:,:) !< The expected values [L T-2 ~> m s-2]
  integer,                 intent(in) :: nk !< The number of layers to check
  integer,                 intent(in) :: j0 !< The first row of faces to check
  integer,                 intent(in) :: j1 !< The last row of faces to check
  ! Local variables
  real :: scale ! The scale of the expected values [L T-2 ~> m s-2]

  scale = max(maxval(abs(e(fx%G%isc:fx%G%iec,j0:j1,1:nk))), tiny(1.0))
  max_rel_v = maxval(abs(a(fx%G%isc:fx%G%iec,j0:j1,1:nk) - e(fx%G%isc:fx%G%iec,j0:j1,1:nk))) / scale
end function max_rel_v

!> The Coriolis parameter at the south-west corner of the cells of row j in a beta plane [s-1]
real function f_beta(fx, jj)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  integer,                 intent(in) :: jj !< The J-index of the corner

  f_beta = f0_mks + beta_mks * (dx_m * real(jj - (fx%G%jsc-1)))
end function f_beta

!> The total work done by the accelerations on the transports, as the sum of uh*CAu*dxCu + vh*CAv*dyCv over the
!! computational domain and layers, leaving out the gradient of kinetic energy terms, and the sum of the absolute
!! values of the terms, which sets the scale of round-off.  The meridional faces on the walls are not included.
subroutine work_done(fx, st, W, W_abs)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(cor_state),         intent(in) :: st !< The state, with its gradient of kinetic energy terms allocated
  real,                    intent(out) :: W !< The work [H L4 T-3 ~> m5 s-3 or kg m2 s-3]
  real,                    intent(out) :: W_abs !< The sum of the absolute values of the terms [H L4 T-3]
  ! Local variables
  real :: term ! One term in the sum [H L4 T-3 ~> m5 s-3 or kg m2 s-3]
  integer :: i, j, k

  W = 0.0 ; W_abs = 0.0
  do k=1,fx%GV%ke
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      term = st%uh(i,j,k) * ((st%CAu(i,j,k) - st%AD%gradKEu(i,j,k)) * fx%G%dxCu(i,j))
      W = W + term ; W_abs = W_abs + abs(term)
    enddo ; enddo
    do j=fx%G%jsc,fx%G%jec-1 ; do i=fx%G%isc,fx%G%iec
      term = st%vh(i,j,k) * ((st%CAv(i,j,k) - st%AD%gradKEv(i,j,k)) * fx%G%dyCv(i,j))
      W = W + term ; W_abs = W_abs + abs(term)
    enddo ; enddo
  enddo
end subroutine work_done

! ----------------------------------------------------------------------------------------------------------------
!  Tests
! ----------------------------------------------------------------------------------------------------------------

!> The stencil that the schemes need follows from the scheme that is read from the parameters
subroutine test_stencil(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(test_fixture_type), target :: fx ! The model setup
  type(cor_state), target :: st ! The state
  integer :: n ! A scheme index

  ! The WENO schemes need a wider halo of vorticity points: 4 points for 7th order, 3 for 5th and 2 otherwise.
  do n=1,n_scheme
    call init_cor(fx, st, "cor_stencil_"//to_string(n), &
                  [character(len=60) :: 'CORIOLIS_SCHEME = '//trim(scheme_names(n))])
    select case (n)
      case (8) ; call check(error, CoriolisAdv_stencil(st%CS), 3, more="stencil of 5th order WENO")
      case (9) ; call check(error, CoriolisAdv_stencil(st%CS), 4, more="stencil of 7th order WENO")
      case default ; call check(error, CoriolisAdv_stencil(st%CS), 2, more="stencil of "//trim(scheme_names(n)))
    end select
    call CoriolisAdv_end(st%CS)
    call test_fixture_end(fx)
  enddo
end subroutine test_stencil

!> With no flow there is no acceleration, with any scheme and with the potential vorticity advected upwind
subroutine test_rest(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(test_fixture_type), target :: fx ! The model setup
  type(cor_state), target :: st ! The state
  integer :: n ! A scheme index

  do n=1,n_scheme
    call init_cor(fx, st, "cor_rest_"//to_string(n), [character(len=60) :: &
        'CORIOLIS_SCHEME = '//trim(scheme_names(n)), 'PV_ADV_SCHEME = PV_ADV_UPWIND1'])
    call fill_fields(fx, st, 2, 0, 0)
    call run_cor(fx, st)
    call check_real(error, maxval(abs(st%CAu(fx%G%IscB:fx%G%IecB,fx%G%jsc:fx%G%jec,:))), 0.0, thr=1.0e-30, &
                    more="zonal acceleration of fluid at rest, "//trim(scheme_names(n)))
    call check_real(error, maxval(abs(st%CAv(fx%G%isc:fx%G%iec,fx%G%JscB:fx%G%JecB,:))), 0.0, thr=1.0e-30, &
                    more="meridional acceleration of fluid at rest, "//trim(scheme_names(n)))
    call CoriolisAdv_end(st%CS)
    call test_fixture_end(fx)
  enddo
end subroutine test_rest

!> On an f-plane with uniform thicknesses and uniform flow, CAv = -f*u and CAu = f*v for every scheme
subroutine test_uniform_fplane(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(test_fixture_type), target :: fx ! The model setup
  type(cor_state), target :: st ! The state
  type(shared_grid_copy) :: gcopy ! A copy of the shared grid, to restore after the Coriolis parameter is set
  real, allocatable :: eu(:,:,:), ev(:,:,:) ! The expected accelerations [L T-2 ~> m s-2]
  real :: f ! The Coriolis parameter [T-1 ~> s-1]
  real :: tol ! The relative tolerance [nondim]
  integer :: n, m, k, ke
  character(len=20), parameter :: ke_list(3) = [ character(len=20) :: 'KE_ARAKAWA', 'KE_SIMPLE_GUDONOV', &
                                                 'KE_GUDONOV' ] ! The kinetic energy schemes of the variants
  character(len=20), parameter :: pv_list(3) = [ character(len=20) :: 'PV_ADV_CENTERED', 'PV_ADV_UPWIND1', &
                                                 'PV_ADV_CENTERED' ] ! The PV advection schemes of the variants

  do m=1,3 ; do n=1,n_scheme
    ! The pseudo-enstrophy scheme takes the thickness from the transport / velocity, which is within 2e-10 of the
    ! thickness because of the tiny velocity that it adds to the denominator.
    tol = 1.0e-9 ; if (n == 3) tol = 1.0e-8
    call init_cor(fx, st, "cor_uniform_"//to_string(m)//"_"//to_string(n), [character(len=60) :: &
        'CORIOLIS_SCHEME = '//trim(scheme_names(n)), 'KE_SCHEME = '//trim(ke_list(m)), &
        'PV_ADV_SCHEME = '//trim(pv_list(m))])
    call save_shared_grid(fx, gcopy)
    call set_test_fplane(fx, 1.0e-4 * fx%US%T_to_s)
    f = 1.0e-4 * fx%US%T_to_s
    ke = fx%GV%ke
    allocate(eu, mold=st%CAu) ; allocate(ev, mold=st%CAv)
    eu(:,:,:) = 0.0 ; ev(:,:,:) = 0.0
    ! A uniform zonal flow, which the walls do not stop, gives CAv = -f u at the faces that are not on the walls
    ! and CAu = 0.  The model has no open face width in the halo rows beyond the walls, so there the transport is
    ! zero, and at the wall faces the Sadourny schemes see only the transport on the ocean side, which is half.
    call fill_fields(fx, st, 1, 1, 0)
    call run_cor(fx, st)
    do k=1,ke ; ev(:,:,k) = -f * st%u(fx%G%isc,fx%G%jsc,k) ; enddo
    call check_real(error, max_rel_v(fx, st%CAv, ev, ke, fx%G%jsc, fx%G%jec-1), 0.0, thr=tol, &
                    more="CAv = -f u for uniform u on an f-plane, "//trim(scheme_names(n))//" variant "//to_string(m))
    call check_real(error, maxval(abs(st%CAu(fx%G%IscB:fx%G%IecB,fx%G%jsc:fx%G%jec,:))), 0.0, &
                    thr=tol*abs(f*maxval(st%u)), &
                    more="CAu = 0 for uniform u on an f-plane, "//trim(scheme_names(n))//" variant "//to_string(m))
    if ((n == 1) .or. (n == 4)) then
      ev(:,:,:) = 0.5 * ev(:,:,:)
      call check_real(error, max_rel_v(fx, st%CAv, ev, ke, fx%G%JscB, fx%G%JscB), 0.0, thr=tol, &
                      more="CAv at the southern wall is half of -f u, "//trim(scheme_names(n))//" variant "// &
                          to_string(m))
      call check_real(error, max_rel_v(fx, st%CAv, ev, ke, fx%G%JecB, fx%G%JecB), 0.0, thr=tol, &
                      more="CAv at the northern wall is half of -f u, "//trim(scheme_names(n))//" variant "// &
                          to_string(m))
    endif
    ! A uniform meridional flow, including through the walls, gives CAu = f v away from the walls, and CAv = 0 away
    ! from the faces whose kinetic energy is changed by the wall
    call fill_fields(fx, st, 1, 0, 1)
    call run_cor(fx, st)
    do k=1,ke ; eu(:,:,k) = f * st%v(fx%G%isc,fx%G%jsc,k) ; enddo
    call check_real(error, max_rel_u(fx, st%CAu, eu, ke, fx%G%jsc+1, fx%G%jec-1), 0.0, thr=tol, &
                    more="CAu = f v for uniform v on an f-plane, "//trim(scheme_names(n))//" variant "//to_string(m))
    call check_real(error, maxval(abs(st%CAv(fx%G%isc:fx%G%iec,fx%G%jsc+1:fx%G%jec-2,:))), 0.0, &
                    thr=tol*abs(f*maxval(st%v)), &
                    more="CAv = 0 for uniform v on an f-plane, "//trim(scheme_names(n))//" variant "//to_string(m))
    if ((n == 1) .or. (n == 4)) then
      eu(:,:,:) = 0.5 * eu(:,:,:)
      call check_real(error, max_rel_u(fx, st%CAu, eu, ke, fx%G%jsc, fx%G%jsc), 0.0, thr=tol, &
                      more="CAu on the row at the southern wall is half of f v, "//trim(scheme_names(n))//&
                      " variant "//to_string(m))
      call check_real(error, max_rel_u(fx, st%CAu, eu, ke, fx%G%jec, fx%G%jec), 0.0, thr=tol, &
                      more="CAu on the row at the northern wall is half of f v, "//trim(scheme_names(n))//&
                      " variant "//to_string(m))
    endif
    deallocate(eu, ev)
    call restore_shared_grid(fx, gcopy)
    call CoriolisAdv_end(st%CS)
    call test_fixture_end(fx)
  enddo ; enddo
end subroutine test_uniform_fplane

!> On the beta plane of the grid the Coriolis parameter increases northward as set by F_0 and BETA, and the
!! accelerations of a uniform meridional flow come from the Coriolis parameters at the corners of the u point.
subroutine test_beta_plane(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(test_fixture_type), target :: fx ! The model setup
  type(cor_state), target :: st ! The state
  real, allocatable :: eu(:,:,:) ! The expected zonal acceleration [L T-2 ~> m s-2]
  integer :: n, i, j, k, sign_v
  real :: v_mks ! The meridional velocity [m s-1]
  real :: fmean ! The mean of the Coriolis parameters at the corners [s-1]
  real :: err ! The largest error [nondim]

  call init_cor(fx, st, "cor_beta_grid")
  ! The grid has F_0 at its southern wall and BETA times the distance from it: the values on the fixture's grid
  ! are those of the beta plane F_0 = 1e-4 s-1, BETA = 1e-11 m-1 s-1 that the driver sets, with 100 km cells.
  err = 0.0
  do j=fx%G%JscB,fx%G%JecB ; do i=fx%G%IscB,fx%G%IecB
    err = max(err, abs(fx%G%CoriolisBu(i,j) * fx%US%s_to_T - f_beta(fx, j)) / f_beta(fx, j))
  enddo ; enddo
  call check_real(error, err, 0.0, thr=1.0e-12, more="Coriolis parameter of the beta plane from F_0 and BETA")
  call CoriolisAdv_end(st%CS)
  call test_fixture_end(fx)

  do n=1,n_scheme-3
    do sign_v=1,2
      call init_cor(fx, st, "cor_beta_"//to_string(n)//"_"//to_string(sign_v), [character(len=60) :: &
          'CORIOLIS_SCHEME = '//trim(scheme_names(n)), 'PV_ADV_SCHEME = PV_ADV_UPWIND1'])
      ! Uniform meridional flow in uniform layers
      call fill_fields(fx, st, 1, 0, 1 + 2*(sign_v-1))
      call run_cor(fx, st)
      allocate(eu, mold=st%CAu)
      eu(:,:,:) = 0.0
      v_mks = st%v(fx%G%isc,fx%G%jsc,1) * fx%US%L_T_to_m_s
      do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%IscB,fx%G%IecB
        if (n == 3) then
          ! The upwind advection of pseudo-enstrophy takes the Coriolis parameter from the upstream corner: south
          ! (J-1) for a northward flow and north (J) for a southward flow.
          if (v_mks > 0.0) then ; fmean = f_beta(fx, j-1) ; else ; fmean = f_beta(fx, j) ; endif
        else
          fmean = 0.5 * (f_beta(fx, j) + f_beta(fx, j-1))
        endif
        eu(i,j,k) = (fmean * v_mks) * fx%US%m_s_to_L_T * fx%US%T_to_s
      enddo ; enddo ; enddo
      call check_real(error, max_rel_u(fx, st%CAu, eu, fx%GV%ke, fx%G%jsc+1, fx%G%jec-1), 0.0, &
                      thr=merge(1.0e-8, 1.0e-9, n == 3), &
                      more="CAu of uniform v on a beta plane, "//trim(scheme_names(n))//" sign "//to_string(sign_v))
      deallocate(eu)
      call CoriolisAdv_end(st%CS)
      call test_fixture_end(fx)
    enddo
  enddo
end subroutine test_beta_plane

!> The zonal gradient of kinetic energy of a flow that is linear in x, as set by each of the kinetic energy schemes
subroutine test_ke_x(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(test_fixture_type), target :: fx ! The model setup
  type(cor_state), target :: st ! The state
  real, allocatable :: eu(:,:,:) ! The expected zonal acceleration [L T-2 ~> m s-2]
  type(shared_grid_copy) :: gcopy ! A copy of the shared grid, to restore after the Coriolis parameter is set
  real :: slope ! The zonal gradient of the zonal velocity [T-1 ~> s-1]
  real :: sgn ! The sign of the zonal velocity [nondim]
  integer :: n, m, i, j, k
  character(len=20) :: ke_names(5) = [ character(len=20) :: 'KE_ARAKAWA', 'KE_SIMPLE_GUDONOV', 'KE_GUDONOV', &
                                       'KE_UP3', 'KE_UP3' ]

  do m=1,2 ; do n=1,5
    call init_cor(fx, st, "cor_kex_"//to_string(m)//"_"//to_string(n), [character(len=60) :: &
        'KE_SCHEME = '//trim(ke_names(n)), 'KE_USE_LIMITER = '//merge('True ', 'False', n == 4)])
    call save_shared_grid(fx, gcopy)
    call set_test_fplane(fx, 0.0 * fx%US%T_to_s)
    call alloc_gradKE(fx, st)
    ! u = u0 + slope * x grows from 0.2 m/s at the western edge by 0.1 m/s per cell, and is positive for m=1 and
    ! negative (-u) for m=2.
    sgn = 1.0 ; if (m == 2) sgn = -1.0
    slope = sgn * (0.1 * fx%US%m_s_to_L_T) / fx%G%dxCu(fx%G%isc,fx%G%jsc)
    st%h(:,:,:) = 10.0 * fx%GV%m_to_H
    do k=1,fx%GV%ke ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%IsdB,fx%G%IedB
      st%u(i,j,k) = sgn * (0.2 + 0.1*real(i - fx%G%isc + 1)) * fx%US%m_s_to_L_T
    enddo ; enddo ; enddo
    call run_cor(fx, st)
    allocate(eu, mold=st%CAu)
    eu(:,:,:) = 0.0
    do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%IscB,fx%G%IecB
      select case (n)
        case (1, 4, 5) ! The gradient of u**2/2 is u du/dx
          eu(i,j,k) = -slope * st%u(i,j,k)
        case default ! The Gudonov schemes use the upstream value at each of the two cell faces
          if (m == 1) then
            eu(i,j,k) = -slope * (0.5 * (st%u(i,j,k) + st%u(i-1,j,k)))
          else
            eu(i,j,k) = -slope * (0.5 * (st%u(i,j,k) + st%u(i+1,j,k)))
          endif
      end select
    enddo ; enddo ; enddo
    call check_real(error, max_rel_u(fx, st%CAu, eu, fx%GV%ke, fx%G%jsc, fx%G%jec), 0.0, thr=1.0e-12, &
                    more="-d(KE)/dx for linear u, "//trim(ke_names(n))//" case "//to_string(n)//" sign "//to_string(m))
    call check_real(error, max_rel_u(fx, st%AD%gradKEu, eu, fx%GV%ke, fx%G%jsc, fx%G%jec), 0.0, thr=1.0e-12, &
                    more="gradKEu diagnostic array for linear u, "//trim(ke_names(n))//" case "//to_string(n))
    call check_real(error, maxval(abs(st%CAv(fx%G%isc:fx%G%iec,fx%G%JscB:fx%G%JecB,:))), 0.0, thr=1.0e-30, &
                    more="no meridional acceleration from zonal gradient of u, "//trim(ke_names(n)))
    deallocate(eu)
    call restore_shared_grid(fx, gcopy)
    call CoriolisAdv_end(st%CS)
    call test_fixture_end(fx)
  enddo ; enddo
end subroutine test_ke_x

!> The meridional gradient of kinetic energy of a flow that is linear in y, as set by each of the kinetic energy
!! schemes, away from the walls where the third order upwind scheme falls back to first order
subroutine test_ke_y(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(test_fixture_type), target :: fx ! The model setup
  type(cor_state), target :: st ! The state
  real, allocatable :: ev(:,:,:) ! The expected meridional acceleration [L T-2 ~> m s-2]
  type(shared_grid_copy) :: gcopy ! A copy of the shared grid, to restore after the Coriolis parameter is set
  real :: slope ! The meridional gradient of the meridional velocity [T-1 ~> s-1]
  real :: sgn ! The sign of the meridional velocity [nondim]
  integer :: n, m, i, j, k, j0, j1
  character(len=20) :: ke_names(5) = [ character(len=20) :: 'KE_ARAKAWA', 'KE_SIMPLE_GUDONOV', 'KE_GUDONOV', &
                                       'KE_UP3', 'KE_UP3' ]

  do m=1,2 ; do n=1,5
    call init_cor(fx, st, "cor_key_"//to_string(m)//"_"//to_string(n), [character(len=60) :: &
        'KE_SCHEME = '//trim(ke_names(n)), 'KE_USE_LIMITER = '//merge('True ', 'False', n == 4)])
    call save_shared_grid(fx, gcopy)
    call set_test_fplane(fx, 0.0 * fx%US%T_to_s)
    call alloc_gradKE(fx, st)
    sgn = 1.0 ; if (m == 2) sgn = -1.0
    slope = sgn * (0.1 * fx%US%m_s_to_L_T) / fx%G%dyCv(fx%G%isc,fx%G%jsc)
    st%h(:,:,:) = 10.0 * fx%GV%m_to_H
    do k=1,fx%GV%ke ; do j=fx%G%JsdB,fx%G%JedB ; do i=fx%G%isd,fx%G%ied
      st%v(i,j,k) = sgn * (0.2 + 0.1*real(j - fx%G%jsc + 1)) * fx%US%m_s_to_L_T
    enddo ; enddo ; enddo
    call run_cor(fx, st)
    allocate(ev, mold=st%CAv)
    ev(:,:,:) = 0.0
    do k=1,fx%GV%ke ; do j=fx%G%JscB,fx%G%JecB ; do i=fx%G%isc,fx%G%iec
      select case (n)
        case (1) ! The gradient of v**2/2 is v dv/dy
          ev(i,j,k) = -slope * st%v(i,j,k)
        case (4, 5)
          ev(i,j,k) = -slope * st%v(i,j,k)
        case default
          if (m == 1) then
            ev(i,j,k) = -slope * (0.5 * (st%v(i,j,k) + st%v(i,j-1,k)))
          else
            ev(i,j,k) = -slope * (0.5 * (st%v(i,j,k) + st%v(i,j+1,k)))
          endif
      end select
    enddo ; enddo ; enddo
    ! The interior faces are J = jsc ... jec-1.  The third order upwind scheme needs the four faces J-1 ... J+2
    ! to be open, so only the faces that are far enough from the walls are checked with it.
    ! The areas of the faces on the walls are zero, which changes the kinetic energy of the cells next to them.
    j0 = fx%G%jsc ; j1 = fx%G%jec - 1
    if ((n == 1) .or. (n == 3)) then ; j0 = fx%G%jsc + 1 ; j1 = fx%G%jec - 2 ; endif
    if (n >= 4) then ; j0 = fx%G%jsc + 2 ; j1 = fx%G%jsc + 2 ; endif
    call check_real(error, max_rel_v(fx, st%CAv, ev, fx%GV%ke, j0, j1), 0.0, thr=1.0e-12, &
                    more="-d(KE)/dy for linear v, "//trim(ke_names(n))//" case "//to_string(n)//" sign "//to_string(m))
    call check_real(error, max_rel_v(fx, st%AD%gradKEv, ev, fx%GV%ke, j0, j1), 0.0, thr=1.0e-12, &
                    more="gradKEv diagnostic array for linear v, "//trim(ke_names(n))//" case "//to_string(n))
    call check_real(error, maxval(abs(st%CAu(fx%G%IscB:fx%G%IecB,fx%G%jsc:fx%G%jec,:))), 0.0, thr=1.0e-30, &
                    more="no zonal acceleration from meridional gradient of v, "//trim(ke_names(n)))
    deallocate(ev)
    call restore_shared_grid(fx, gcopy)
    call CoriolisAdv_end(st%CS)
    call test_fixture_end(fx)
  enddo ; enddo
end subroutine test_ke_y

!> The schemes that conserve energy do no net work for any thicknesses, velocities and transports, and Sadourny's
!! enstrophy conserving scheme does
subroutine test_energy(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(test_fixture_type), target :: fx ! The model setup
  type(cor_state), target :: st ! The state
  real :: W, W_abs ! The work done and the sum of the absolute values of its terms [H L4 T-3 ~> m5 s-3 or kg m2 s-3]
  integer :: n, hk

  do hk=1,2 ; do n=1,6
    call init_cor(fx, st, "cor_energy_"//to_string(hk)//"_"//to_string(n), [character(len=60) :: &
        'CORIOLIS_SCHEME = '//trim(scheme_names(n))])
    call alloc_gradKE(fx, st)
    call fill_fields(fx, st, hk, 2, 2)
    ! The transports are independent of the velocities, to show that the cancellation is a property of the
    ! discrete operators, and are zero on the walls
    call perturb_transports(fx, st)
    call run_cor(fx, st)
    call work_done(fx, st, W, W_abs)
    if (n == 4) then
      ! Sadourny's enstrophy conserving scheme does not conserve energy, and this checks that the sum is sensitive.
      call check(error, abs(W) > 1.0e-6*W_abs, &
                 more="Sadourny's enstrophy conserving scheme does net work, so the sum is sensitive; it was "// &
                 trim(scheme_names(n)))
    elseif (n /= 3) then
      call check_real(error, W / W_abs, 0.0, thr=1.0e-12, &
                      more="net work of "//trim(scheme_names(n))//" relative to the sum of terms, thicknesses "//&
                      to_string(hk))
    endif
    ! The robust enstrophy scheme (n = 3) is not checked, as it is only meant to conserve enstrophy and it is
    ! not expected to conserve energy.  Only the presence of net work is checked for Sadourny's enstrophy scheme,
    ! not its sign, as it is not designed to dissipate energy.
    call CoriolisAdv_end(st%CS)
    call test_fixture_end(fx)
  enddo ; enddo
end subroutine test_energy

!> Replace the transports of a state by smooth fields that are independent of the velocities and thicknesses, with
!! no flow through the walls, and wrapped in x
subroutine perturb_transports(fx, st)
  type(test_fixture_type), intent(in)    :: fx !< The model setup
  type(cor_state),         intent(inout) :: st !< The state
  ! Local variables
  real :: pi ! The ratio of the circumference of a circle to its diameter [nondim]
  integer :: i, j, k, ni

  pi = 4.0 * atan(1.0) ; ni = fx%G%iec - fx%G%isc + 1
  do k=1,fx%GV%ke
    do j=fx%G%jsd,fx%G%jed ; do i=fx%G%IsdB,fx%G%IedB
      st%uh(i,j,k) = (1.0e6 * fx%GV%m_to_H * fx%US%m_to_L**2 * fx%US%T_to_s) * &
          (1.0 + 0.6*sin(2.0*pi*real(iwf(fx%G,i)-fx%G%isc+1)/real(ni) + 0.8*real(j) + 0.3*real(k)))
    enddo ; enddo
    do j=fx%G%JsdB,fx%G%JedB ; do i=fx%G%isd,fx%G%ied
      st%vh(i,j,k) = (1.0e6 * fx%GV%m_to_H * fx%US%m_to_L**2 * fx%US%T_to_s) * &
          (-0.3 + 0.7*cos(2.0*pi*real(iw(fx%G,i)-fx%G%isc+1)/real(ni) + 0.5*real(j) + 0.7*real(k)))
      if ((j <= fx%G%jsc-1) .or. (j >= fx%G%jec)) st%vh(i,j,k) = 0.0
    enddo ; enddo
  enddo
end subroutine perturb_transports

!> The blended scheme gives Arakawa and Lamb's scheme for uniform thicknesses, and Sadourny's energy scheme where
!! the ratio of the thicknesses is large
subroutine test_blend(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(test_fixture_type), target :: fx ! The model setup
  type(cor_state), target :: st, st_ref ! The states of the blended scheme and of a reference scheme
  real, allocatable :: ref_u(:,:,:), ref_v(:,:,:) ! Reference accelerations [L T-2 ~> m s-2]
  real :: err ! The largest difference at the points where a limit applies [L T-2 ~> m s-2]
  real :: scale ! The scale of the accelerations [L T-2 ~> m s-2]
  integer :: i, j, k

  ! Uniform thicknesses: the blend is the scheme of Arakawa and Lamb
  call init_cor(fx, st_ref, "cor_blend_ref_al", [character(len=60) :: 'CORIOLIS_SCHEME = ARAKAWA_LAMB81'])
  call fill_fields(fx, st_ref, 1, 2, 2)
  call perturb_transports(fx, st_ref)
  call run_cor(fx, st_ref)
  allocate(ref_u, source=st_ref%CAu) ; allocate(ref_v, source=st_ref%CAv)
  call CoriolisAdv_end(st_ref%CS)
  call test_fixture_end(fx)
  call init_cor(fx, st, "cor_blend_uniform", [character(len=60) :: 'CORIOLIS_SCHEME = ARAKAWA_LAMB_BLEND'])
  call fill_fields(fx, st, 1, 2, 2)
  call perturb_transports(fx, st)
  call run_cor(fx, st)
  call check_real(error, max_rel_u(fx, st%CAu, ref_u, fx%GV%ke, fx%G%jsc, fx%G%jec), 0.0, thr=1.0e-13, &
                  more="blended zonal acceleration for uniform layers equals that of Arakawa and Lamb")
  call check_real(error, max_rel_v(fx, st%CAv, ref_v, fx%GV%ke, fx%G%jsc, fx%G%jec-1), 0.0, thr=1.0e-13, &
                  more="blended meridional acceleration for uniform layers equals that of Arakawa and Lamb")
  deallocate(ref_u, ref_v)
  call CoriolisAdv_end(st%CS)
  call test_fixture_end(fx)

  ! Columns of 1 m and 100 m thickness in alternate pairs: at u points between two thin columns, the inverse
  ! thicknesses at the neighboring vorticity points differ by a factor of about 50 from those at the vorticity
  ! points of the thick-thin interface, so the blend is Sadourny's energy scheme there.
  call init_cor(fx, st_ref, "cor_blend_ref_sad", [character(len=60) :: 'CORIOLIS_SCHEME = SADOURNY75_ENERGY'])
  call fill_fields(fx, st_ref, 3, 2, 2)
  call perturb_transports(fx, st_ref)
  call run_cor(fx, st_ref)
  call CoriolisAdv_end(st_ref%CS)
  call test_fixture_end(fx)
  call init_cor(fx, st, "cor_blend_thin", [character(len=60) :: 'CORIOLIS_SCHEME = ARAKAWA_LAMB_BLEND'])
  call fill_fields(fx, st, 3, 2, 2)
  call perturb_transports(fx, st)
  call run_cor(fx, st)
  err = 0.0 ; scale = maxval(abs(st_ref%CAu(fx%G%IscB:fx%G%IecB,fx%G%jsc:fx%G%jec,:)))
  do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%IscB,fx%G%IecB
    ! The u point I is between cells I and I+1, which are both thin if their position in the pattern of 4 is 0, 1
    if (modulo(iw(fx%G, i) - fx%G%isc, 4) == 0) err = max(err, abs(st%CAu(i,j,k) - st_ref%CAu(i,j,k)))
  enddo ; enddo ; enddo
  call check_real(error, err / scale, 0.0, thr=1.0e-12, &
                  more="blended zonal acceleration between thin columns equals that of Sadourny energy")
  ! Away from those points the blend differs from the Sadourny scheme, so the comparison above is not vacuous
  err = 0.0
  do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%IscB,fx%G%IecB
    if (modulo(iw(fx%G, i) - fx%G%isc, 4) == 2) err = max(err, abs(st%CAu(i,j,k) - st_ref%CAu(i,j,k)))
  enddo ; enddo ; enddo
  call check(error, err > 1.0e-6*scale, more="blend differs from Sadourny energy between thick columns")
  call CoriolisAdv_end(st%CS)
  call test_fixture_end(fx)

  ! A maximum effective factor of 2 or less gives Sadourny's energy scheme everywhere
  call init_cor(fx, st, "cor_blend_feff", [character(len=60) :: 'CORIOLIS_SCHEME = ARAKAWA_LAMB_BLEND', &
                'CORIOLIS_BLEND_F_EFF_MAX = 2.0'])
  call fill_fields(fx, st, 3, 2, 2)
  call perturb_transports(fx, st)
  call run_cor(fx, st)
  call check_real(error, max_rel_u(fx, st%CAu, st_ref%CAu, fx%GV%ke, fx%G%jsc, fx%G%jec), 0.0, thr=1.0e-12, &
                  more="blend with an effective factor of 2 is Sadourny energy, CAu")
  call check_real(error, max_rel_v(fx, st%CAv, st_ref%CAv, fx%GV%ke, fx%G%jsc, fx%G%jec-1), 0.0, thr=1.0e-12, &
                  more="blend with an effective factor of 2 is Sadourny energy, CAv")
  call CoriolisAdv_end(st%CS)
  call test_fixture_end(fx)
end subroutine test_blend

!> Run a scheme with thicknesses that grow by a factor g from each row to the next, with the transports of
!! perturb_transports, and return the accelerations
subroutine run_geometric(fx, st, name, lines, g, CAu, CAv, bnd)
  type(test_fixture_type), target, intent(inout) :: fx !< The model setup
  type(cor_state), target, intent(out)   :: st   !< The state
  character(len=*),        intent(in)    :: name !< A name for the test
  character(len=*),        intent(in)    :: lines(:) !< Lines of MOM_input text for the test
  real,                    intent(in)    :: g    !< The factor by which the thickness grows with j [nondim]
  real, allocatable,       intent(out)   :: CAu(:,:,:) !< The zonal acceleration [L T-2 ~> m s-2]
  real, allocatable,       intent(out)   :: CAv(:,:,:) !< The meridional acceleration [L T-2 ~> m s-2]
  integer,                 intent(out)   :: bnd(6) !< The first and last indices isc, iec, jsc, jec, IscB and IecB
  integer :: i, j, k

  call init_cor(fx, st, name, lines)
  bnd = [fx%G%isc, fx%G%iec, fx%G%jsc, fx%G%jec, fx%G%IscB, fx%G%IecB]
  call fill_fields(fx, st, 1, 2, 2)
  do k=1,fx%GV%ke ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    st%h(i,j,k) = 100.0 * fx%GV%m_to_H * g**(j - fx%G%jsc)
  enddo ; enddo ; enddo
  call perturb_transports(fx, st)
  call run_cor(fx, st)
  allocate(CAu, source=st%CAu) ; allocate(CAv, source=st%CAv)
  call CoriolisAdv_end(st%CS)
  call test_fixture_end(fx)
end subroutine run_geometric

!> With thicknesses that grow by the factor g from each row to the next, the ratio of the largest to the smallest
!! inverse thickness at the corners around a point is g, so that rat_m1 = g - 1 everywhere.  Arakawa and Lamb's
!! weight is 0 when rat_m1 is above 1.5 (F_eff_max - 2) = 3, and the blend is then the mean of Sadourny's energy scheme
!! with weight w and Arakawa and Hsu's scheme with weight 1 - w, with the same w at all the points.  For g = 10 and
!! 1.5 (F_eff_max - 2) < rat_m1 <= rat_lin = 24 it is w = 1 - 3 / rat_m1 = 2/3.  For g = 37, with 24 < rat_m1 < 48, the
!! blend is still such a mean at all points, but the weight is not checked (see the comment below).
subroutine test_blend_weights(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(test_fixture_type), target :: fx ! The model setup
  type(cor_state), target :: st ! The state
  real, allocatable :: sad_u(:,:,:), sad_v(:,:,:) ! Accelerations of Sadourny's energy scheme [L T-2 ~> m s-2]
  real, allocatable :: hsu_u(:,:,:), hsu_v(:,:,:) ! Accelerations of Arakawa and Hsu's scheme [L T-2 ~> m s-2]
  real, allocatable :: bl_u(:,:,:), bl_v(:,:,:) ! Accelerations of the blended scheme [L T-2 ~> m s-2]
  real :: g(2) ! The factors of growth of the thickness [nondim]
  real :: w, wnum, wden ! The weight of the energy scheme found from the accelerations, and sums for it [nondim]
  real :: res, scale ! The largest departure from the mean and the scale of the accelerations [L T-2 ~> m s-2]
  integer :: n, i, j, k, j0, j1, bnd(6) ! The loop indices, rows to use and the bounds of the grid

  g = [10.0, 37.0]
  do n=1,2
    call run_geometric(fx, st, "cor_blw_sad", [character(len=60) :: 'CORIOLIS_SCHEME = SADOURNY75_ENERGY'], &
                       g(n), sad_u, sad_v, bnd)
    call run_geometric(fx, st, "cor_blw_hsu", [character(len=60) :: 'CORIOLIS_SCHEME = ARAKAWA_HSU90'], &
                       g(n), hsu_u, hsu_v, bnd)
    call run_geometric(fx, st, "cor_blw_blend", [character(len=60) :: 'CORIOLIS_SCHEME = ARAKAWA_LAMB_BLEND', &
                       'CORIOLIS_BLEND_F_EFF_MAX = 4.0', 'CORIOLIS_BLEND_WT_LIN = 0.125'], g(n), bl_u, bl_v, bnd)
    ! The weight is found by least squares from the zonal accelerations at the rows away from the walls
    j0 = bnd(3) + 1 ; j1 = bnd(4) - 1
    wnum = 0.0 ; wden = 0.0 ; scale = 0.0
    do k=1,size(bl_u, 3) ; do j=j0,j1 ; do i=bnd(5),bnd(6)
      wnum = wnum + (bl_u(i,j,k) - hsu_u(i,j,k)) * (sad_u(i,j,k) - hsu_u(i,j,k))
      wden = wden + (sad_u(i,j,k) - hsu_u(i,j,k))**2
      scale = max(scale, abs(sad_u(i,j,k) - hsu_u(i,j,k)))
    enddo ; enddo ; enddo
    w = wnum / wden
    res = 0.0
    do k=1,size(bl_u, 3) ; do j=j0,j1 ; do i=bnd(5),bnd(6)
      res = max(res, abs((bl_u(i,j,k) - hsu_u(i,j,k)) - w * (sad_u(i,j,k) - hsu_u(i,j,k))))
    enddo ; enddo ; enddo
    call check_real(error, res / scale, 0.0, thr=1.0e-10, &
                    more="blended CAu is a mean of the Sadourny energy and Arakawa and Hsu schemes, g = "// &
                    to_string(nint(g(n))))
    res = 0.0 ; scale = 0.0
    do k=1,size(bl_u, 3) ; do j=bnd(3)+1,bnd(4)-2 ; do i=bnd(1),bnd(2)
      res = max(res, abs((bl_v(i,j,k) - hsu_v(i,j,k)) - w * (sad_v(i,j,k) - hsu_v(i,j,k))))
      scale = max(scale, abs(sad_v(i,j,k) - hsu_v(i,j,k)))
    enddo ; enddo ; enddo
    call check_real(error, res / scale, 0.0, thr=1.0e-10, &
                    more="blended CAv is a mean of the Sadourny energy and Arakawa and Hsu schemes with the same "// &
                    "weight, g = "//to_string(nint(g(n))))
    if (n == 1) then
      call check_real(error, w, 1.0 - 3.0/9.0, thr=1.0e-10, &
                      more="weight of the energy scheme for rat_m1 = 9 is 1 - 3 / rat_m1")
    else
      ! The weight that the code uses between rat_lin and 2 rat_lin is 1 - (wt_lin / rat_lin) (rat_m1 - 2 rat_lin),
      ! which is above 1 (it is 1.0625 here) and jumps from 1 - wt_lin at rat_lin to 1 + wt_lin, where the
      ! comment of CORIOLIS_BLEND_WT_LIN and the continuity at the ends of the range require a weight that goes
      ! from 1 - wt_lin to 1: this looks like a sign error in MOM_CoriolisAdv.F90 (AL_BLEND, Sad_wt), so
      ! that weight is not checked, only that it is not the weight of the case below the range.
      call check(error, abs(w - (1.0 - 3.0/36.0)) > 1.0e-3, &
                 more="the weight between rat_lin and 2 rat_lin differs from that of the range below")
    endif
    deallocate(sad_u, sad_v, hsu_u, hsu_v, bl_u, bl_v)
  enddo
end subroutine test_blend_weights

!> The energy dissipating form of Sadourny's scheme gives the energy conserving result if the transports are the
!! centered estimates, and changes the result if they are not
subroutine test_en_dis(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(test_fixture_type), target :: fx ! The model setup
  type(cor_state), target :: st, st_ref ! The states of the dissipating and conserving schemes
  real, allocatable :: ref_u(:,:,:), ref_v(:,:,:) ! Reference accelerations [L T-2 ~> m s-2]
  real :: fac(5) ! Factors by which the transports are changed to enter each branch [nondim]
  real :: W, W_abs ! The work done and the sum of the absolute values of its terms [H L4 T-3]
  integer :: n

  fac = [1.0, 0.4, 1.0e-3, 4.0, 1.0e2]
  ! The reference is the energy conserving scheme, with the same fields
  call init_cor(fx, st_ref, "cor_endis_ref", [character(len=60) :: 'CORIOLIS_SCHEME = SADOURNY75_ENERGY'])
  call fill_fields(fx, st_ref, 2, 2, 2)
  call run_cor(fx, st_ref)
  allocate(ref_u, source=st_ref%CAu) ; allocate(ref_v, source=st_ref%CAv)
  call CoriolisAdv_end(st_ref%CS)
  call test_fixture_end(fx)

  do n=1,5
    call init_cor(fx, st, "cor_endis_"//to_string(n), [character(len=60) :: 'CORIOLIS_SCHEME = SADOURNY75_ENERGY', &
                  'CORIOLIS_EN_DIS = True'])
    call alloc_gradKE(fx, st)
    call fill_fields(fx, st, 2, 2, 2)
    if (n == 1) then
      call run_cor(fx, st)
      call check_real(error, max_rel_u(fx, st%CAu, ref_u, fx%GV%ke, fx%G%jsc, fx%G%jec), 0.0, thr=1.0e-12, &
                      more="CAu of the dissipating scheme with centered transports equals the conserving scheme")
      call check_real(error, max_rel_v(fx, st%CAv, ref_v, fx%GV%ke, fx%G%jsc, fx%G%jec-1), 0.0, thr=1.0e-12, &
                      more="CAv of the dissipating scheme with centered transports equals the conserving scheme")
    else
      ! The transports are scaled, which sends the centered estimate through the branches that limit it, and the
      ! sum of the work must not be positive for the scheme that dissipates energy
      st%uh(:,:,:) = fac(n) * st%uh(:,:,:) ; st%vh(:,:,:) = fac(n) * st%vh(:,:,:)
      call run_cor(fx, st)
      call work_done(fx, st, W, W_abs)
      call check(error, W <= 1.0e-12 * W_abs, more="energy dissipating scheme does no net positive work, case "// &
          to_string(n))
    endif
    call CoriolisAdv_end(st%CS)
    call test_fixture_end(fx)
  enddo
  deallocate(ref_u, ref_v)
end subroutine test_en_dis

!> With BOUND_CORIOLIS the acceleration lies within the range of (f+rv)*v of the neighboring velocities, which for
!! uniform flow is the single value f*v
subroutine test_bound(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(test_fixture_type), target :: fx ! The model setup
  type(cor_state), target :: st ! The state
  real, allocatable :: eu(:,:,:), ev(:,:,:) ! The expected accelerations [L T-2 ~> m s-2]
  type(shared_grid_copy) :: gcopy ! A copy of the shared grid, to restore after the Coriolis parameter is set
  real :: f ! The Coriolis parameter [T-1 ~> s-1]
  integer :: n, k

  do n=1,3
    call init_cor(fx, st, "cor_bound_"//to_string(n), [character(len=60) :: 'BOUND_CORIOLIS = True', &
                  'CORIOLIS_SCHEME = '//trim(scheme_names(merge(1, 2, n < 3)))])
    call save_shared_grid(fx, gcopy)
    call set_test_fplane(fx, 1.0e-4 * fx%US%T_to_s)
    f = 1.0e-4 * fx%US%T_to_s
    allocate(eu, mold=st%CAu) ; allocate(ev, mold=st%CAv)
    eu(:,:,:) = 0.0 ; ev(:,:,:) = 0.0
    ! Uniform flow with transports that are 5 times as large as the velocity times the thickness would give, or
    ! -5 times for the second case.  Without the bound the acceleration would be 5 f v, so the bound makes it f v.
    call fill_fields(fx, st, 1, 0, 1)
    st%uh(:,:,:) = 5.0 * st%uh(:,:,:) ; st%vh(:,:,:) = 5.0 * st%vh(:,:,:)
    if (n == 2) then ; st%uh(:,:,:) = -st%uh(:,:,:) ; st%vh(:,:,:) = -st%vh(:,:,:) ; endif
    call run_cor(fx, st)
    do k=1,fx%GV%ke ; eu(:,:,k) = f * st%v(fx%G%isc,fx%G%jsc,k) ; enddo
    call check_real(error, max_rel_u(fx, st%CAu, eu, fx%GV%ke, fx%G%jsc, fx%G%jec), 0.0, thr=1.0e-12, &
                    more="zonal acceleration limited to f v, case "//to_string(n))
    call fill_fields(fx, st, 1, 1, 0)
    st%uh(:,:,:) = 5.0 * st%uh(:,:,:) ; st%vh(:,:,:) = 5.0 * st%vh(:,:,:)
    if (n == 2) then ; st%uh(:,:,:) = -st%uh(:,:,:) ; st%vh(:,:,:) = -st%vh(:,:,:) ; endif
    call run_cor(fx, st)
    do k=1,fx%GV%ke ; ev(:,:,k) = -f * st%u(fx%G%isc,fx%G%jsc,k) ; enddo
    call check_real(error, max_rel_v(fx, st%CAv, ev, fx%GV%ke, fx%G%jsc, fx%G%jec-1), 0.0, thr=1.0e-12, &
                    more="meridional acceleration limited to -f u, case "//to_string(n))
    deallocate(eu, ev)
    call restore_shared_grid(fx, gcopy)
    call CoriolisAdv_end(st%CS)
    call test_fixture_end(fx)
  enddo
end subroutine test_bound

!> A shear flow u = -S*y has a relative vorticity S at all of the corners that are not on a wall, and with the
!! no-slip condition the vorticity at the walls is twice that
subroutine test_shear(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(test_fixture_type), target :: fx ! The model setup
  type(cor_state), target :: st ! The state
  real, allocatable :: ev(:,:,:) ! The expected meridional acceleration [L T-2 ~> m s-2]
  type(shared_grid_copy) :: gcopy ! A copy of the shared grid, to restore after the Coriolis parameter is set
  real :: shear ! The shear, S [T-1 ~> s-1]
  real :: wall_factor ! The factor on the vorticity on the walls [nondim]
  integer :: n, i, j, k

  do n=1,2
    call init_cor(fx, st, "cor_shear_"//to_string(n), &
                  [character(len=60) :: 'NOSLIP = '//merge('True ', 'False', n == 2), &
                  'CORIOLIS_SCHEME = SADOURNY75_ENERGY'])
    call save_shared_grid(fx, gcopy)
    call set_test_fplane(fx, 0.0 * fx%US%T_to_s)
    call alloc_gradKE(fx, st)
    ! u = -S y, with S = 1e-6 s-1 and y the distance from the southern wall
    shear = 1.0e-6 * fx%US%T_to_s
    do k=1,fx%GV%ke
      do j=fx%G%jsd,fx%G%jed ; do i=fx%G%IsdB,fx%G%IedB
        st%u(i,j,k) = -shear * ((real(j - fx%G%jsc) + 0.5) * fx%G%dyCu(i,j))
      enddo ; enddo
    enddo
    st%h(:,:,:) = 10.0 * fx%GV%m_to_H
    call set_transports(fx, st)
    call run_cor(fx, st)
    allocate(ev, mold=st%CAv)
    ev(:,:,:) = 0.0
    wall_factor = 0.0 ; if (n == 2) wall_factor = 2.0
    ! CAv = -q uh averaged over the two corners, with q = rv/h = S/h, so -S times the mean of the transports divided
    ! by h*dyCv, which is the mean u of the cells on either side except on the walls, where the transport on the
    ! land side is zero.  The vorticity on the walls is zero, or twice the shear for the no-slip condition.
    do k=1,fx%GV%ke ; do j=fx%G%JscB,fx%G%JecB ; do i=fx%G%isc,fx%G%iec
      if ((j == fx%G%JscB) .or. (j == fx%G%JecB)) then
        ev(i,j,k) = -(wall_factor * shear) * (0.5 * (st%uh(i,j,k) + st%uh(i,j+1,k))) / &
                    (st%h(i,j,k) * fx%G%dyCv(i,j))
      else
        ev(i,j,k) = -shear * (0.5 * (st%u(i,j,k) + st%u(i,j+1,k)))
      endif
    enddo ; enddo ; enddo
    ! The kinetic energy gradient of the flow cancels the interior vortex force, so it is removed to leave the latter
    st%CAv(:,:,:) = st%CAv(:,:,:) - st%AD%gradKEv(:,:,:)
    call check_real(error, max_rel_v(fx, st%CAv, ev, fx%GV%ke, fx%G%JscB, fx%G%JecB), 0.0, thr=1.0e-10, &
                    more="CAv = -(vorticity) u of a shear flow, no-slip is "//merge('true ', 'false', n == 2))
    deallocate(ev)
    call restore_shared_grid(fx, gcopy)
    call CoriolisAdv_end(st%CS)
    call test_fixture_end(fx)
  enddo
end subroutine test_shear

!> The number of layers that are done at once does not change the answers
subroutine test_nkblock(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(test_fixture_type), target :: fx ! The model setup
  type(cor_state), target :: st ! The state
  real, allocatable :: ref_u(:,:,:), ref_v(:,:,:) ! Reference accelerations [L T-2 ~> m s-2]
  integer :: n
  integer, parameter :: nkb(3) = [1, 2, 0] ! The layer block sizes: 1 layer, 2 layers, all of them

  do n=1,3
    call init_cor(fx, st, "cor_nkblock_"//to_string(n), &
                  [character(len=60) :: 'CORIOLIS_ADV_NKBLOCK = '//to_string(nkb(n)), &
                  'CORIOLIS_SCHEME = ARAKAWA_LAMB81'])
    call fill_fields(fx, st, 2, 2, 2)
    call run_cor(fx, st)
    if (n == 1) then
      allocate(ref_u, source=st%CAu) ; allocate(ref_v, source=st%CAv)
    else
      call check_real(error, maxval(abs(st%CAu - ref_u)), 0.0, thr=0.0, &
                      more="CAu does not depend on the layer block size "//to_string(nkb(n)))
      call check_real(error, maxval(abs(st%CAv - ref_v)), 0.0, thr=0.0, &
                      more="CAv does not depend on the layer block size "//to_string(nkb(n)))
    endif
    call CoriolisAdv_end(st%CS)
    call test_fixture_end(fx)
  enddo
  deallocate(ref_u, ref_v)
end subroutine test_nkblock

!> A Stokes drift that equals the velocity removes the relative vorticity from the vortex force, and a passive
!! Stokes vortex force leaves the answers unchanged
subroutine test_stokes(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(test_fixture_type), target :: fx ! The model setup
  type(cor_state), target :: st ! The state
  real, allocatable :: ref_u(:,:,:), ref_v(:,:,:) ! Reference accelerations [L T-2 ~> m s-2]
  real, allocatable :: eu(:,:,:), ev(:,:,:) ! The expected accelerations [L T-2 ~> m s-2]
  real :: f_u, f_v ! Coriolis parameters at the corners [T-1 ~> s-1]
  integer :: n, i, j, k

  do n=1,2
    call init_cor(fx, st, "cor_stokes_"//to_string(n), [character(len=60) :: 'CORIOLIS_SCHEME = SADOURNY75_ENERGY'])
    call alloc_gradKE(fx, st)
    call fill_fields(fx, st, 1, 2, 2)
    call perturb_transports(fx, st)
    if (n == 1) then
      call run_cor(fx, st)
      allocate(ref_u, source=st%CAu) ; allocate(ref_v, source=st%CAv)
    endif
    allocate(st%Waves)
    st%Waves%Stokes_VF = .true. ; st%Waves%Passive_Stokes_VF = (n == 1)
    allocate(st%Waves%us_x(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,fx%GV%ke), source=0.0)
    allocate(st%Waves%us_y(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,fx%GV%ke), source=0.0)
    ! The Stokes drift is the velocity of the flow in the second case, and is anything for the passive case.
    if (n == 1) then
      st%Waves%us_x(:,:,:) = 0.3 * st%u(:,:,:) ; st%Waves%us_y(:,:,:) = 0.3 * st%v(:,:,:)
    else
      st%Waves%us_x(:,:,:) = st%u(:,:,:) ; st%Waves%us_y(:,:,:) = st%v(:,:,:)
    endif
    call run_cor(fx, st)
    if (n == 1) then
      call check_real(error, maxval(abs(st%CAu - ref_u)), 0.0, thr=0.0, &
                      more="passive Stokes vortex force leaves CAu unchanged")
      call check_real(error, maxval(abs(st%CAv - ref_v)), 0.0, thr=0.0, &
                      more="passive Stokes vortex force leaves CAv unchanged")
    else
      ! With zero vorticity in the vortex force, q = f/h for the uniform thicknesses and Sadourny's scheme gives
      ! CAu = (f(J) (vh(i+1,J) + vh(i,J)) + f(J-1) (vh(i,J-1) + vh(i+1,J-1))) / (4 h dxCu) - dKE/dx
      allocate(eu, mold=st%CAu) ; allocate(ev, mold=st%CAv)
      eu(:,:,:) = 0.0 ; ev(:,:,:) = 0.0
      do k=1,fx%GV%ke
        do j=fx%G%jsc,fx%G%jec ; do i=fx%G%IscB,fx%G%IecB
          eu(i,j,k) = st%AD%gradKEu(i,j,k) + 0.25 * ((fx%G%CoriolisBu(i,j) * (st%vh(i+1,j,k) + st%vh(i,j,k)) + &
                      fx%G%CoriolisBu(i,j-1) * (st%vh(i,j-1,k) + st%vh(i+1,j-1,k))) / &
                      (st%h(i,j,k) * fx%G%dxCu(i,j)))
        enddo ; enddo
        do j=fx%G%JscB,fx%G%JecB ; do i=fx%G%isc,fx%G%iec
          f_u = fx%G%CoriolisBu(i,j) ; f_v = fx%G%CoriolisBu(i-1,j)
          ev(i,j,k) = st%AD%gradKEv(i,j,k) - 0.25 * ((f_v * (st%uh(i-1,j,k) + st%uh(i-1,j+1,k)) + &
                      f_u * (st%uh(i,j,k) + st%uh(i,j+1,k))) / (st%h(i,j,k) * fx%G%dyCv(i,j)))
        enddo ; enddo
      enddo
      call check_real(error, max_rel_u(fx, st%CAu, eu, fx%GV%ke, fx%G%jsc, fx%G%jec), 0.0, thr=1.0e-10, &
                      more="Stokes drift equal to the flow leaves only f in CAu")
      call check_real(error, max_rel_v(fx, st%CAv, ev, fx%GV%ke, fx%G%JscB, fx%G%JecB), 0.0, thr=1.0e-10, &
                      more="Stokes drift equal to the flow leaves only f in CAv")
      deallocate(eu, ev)
    endif
    deallocate(st%Waves)
    call CoriolisAdv_end(st%CS)
    call test_fixture_end(fx)
  enddo
  deallocate(ref_u, ref_v)
end subroutine test_stokes

!> The vorticity at the corners of an open boundary segment follows the configuration of the boundary, which is
!! checked with a uniform flow along the boundary on an f-plane.  The vortex force of the corners on the segment
!! is then -(f + rv)*u (or +(f + rv)*v for the zonal acceleration at a meridional segment), where the vorticity is
!! zero for the zero and free-slip configurations, comes from the difference between the tangential velocity and
!! the velocity inside for the computed configuration, and is minus (or plus for a meridional segment) the gradient
!! that is specified for the specified configuration.
subroutine test_obc(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(test_fixture_type), target :: fx ! The model setup
  type(cor_state), target :: st ! The state
  type(shared_grid_copy) :: gcopy ! A copy of the shared grid, to restore after the Coriolis parameter is set
  real :: f ! The Coriolis parameter [T-1 ~> s-1]
  real :: vel ! The uniform velocity along the boundary [L T-1 ~> m s-1]
  real :: dv ! The difference between the tangential velocity and the velocity inside [L T-1 ~> m s-1]
  real :: tg ! The specified gradient of the tangential velocity [T-1 ~> s-1]
  real :: rv ! The expected vorticity on the boundary [T-1 ~> s-1]
  real :: err ! The largest relative error [nondim]
  integer :: dir, config, ed, k, i, j, js_seg, is_seg
  integer, parameter :: dirs(4) = [OBC_DIRECTION_N, OBC_DIRECTION_S, OBC_DIRECTION_E, OBC_DIRECTION_W] !< Directions
  integer, parameter :: configs(4) = [OBC_VORTICITY_ZERO, OBC_VORTICITY_FREESLIP, OBC_VORTICITY_COMPUTED, &
                                      OBC_VORTICITY_SPECIFIED] !< The vorticity configurations
  character(len=12), parameter :: dir_names(4) = [ character(len=12) :: 'north', 'south', 'east', 'west' ]

  do ed=1,2 ; do dir=1,4 ; do config=1,4
    call init_cor(fx, st, "cor_obc_"//to_string(ed)//to_string(dir)//to_string(config), [character(len=60) :: &
        'CORIOLIS_SCHEME = SADOURNY75_ENERGY', 'CORIOLIS_EN_DIS = '//merge('True ', 'False', ed == 2)])
    call save_shared_grid(fx, gcopy)
    call set_test_fplane(fx, 1.0e-4 * fx%US%T_to_s)
    call alloc_gradKE(fx, st)
    f = 1.0e-4 * fx%US%T_to_s
    dv = 0.05 * fx%US%m_s_to_L_T ; tg = 2.0e-6 * fx%US%T_to_s
    js_seg = fx%G%jsc + 2 ; is_seg = fx%G%isc + 2
    if (dir <= 2) then
      call fill_fields(fx, st, 1, 1, 0) ; vel = st%u(fx%G%isc,fx%G%jsc,1)
    else
      call fill_fields(fx, st, 1, 0, 1) ; vel = st%v(fx%G%isc,fx%G%jsc,1)
    endif
    call build_obc_segment(fx, st%OBC, dirs(dir), configs(config), vel + dv, tg, js_seg, is_seg)
    call run_cor(fx, st)
    ! The vorticity on the boundary
    rv = 0.0
    if (configs(config) == OBC_VORTICITY_COMPUTED) then
      select case (dirs(dir))
        case (OBC_DIRECTION_N) ; rv = -2.0 * dv / fx%G%dyBu(fx%G%isc,js_seg)
        case (OBC_DIRECTION_S) ; rv = 2.0 * dv / fx%G%dyBu(fx%G%isc,js_seg)
        case (OBC_DIRECTION_E) ; rv = 2.0 * dv / fx%G%dxBu(is_seg,fx%G%jsc)
        case (OBC_DIRECTION_W) ; rv = -2.0 * dv / fx%G%dxBu(is_seg,fx%G%jsc)
      end select
    elseif (configs(config) == OBC_VORTICITY_SPECIFIED) then
      if (dir <= 2) then ; rv = -tg ; else ; rv = tg ; endif
    endif
    err = 0.0
    do k=1,fx%GV%ke
      if (dir <= 2) then
        ! CAv - gradKEv at the faces in the interior, with the vortex force of the corners on the boundary
        do j=fx%G%jsc,fx%G%jec-1 ; do i=fx%G%isc,fx%G%iec
          if (j == js_seg) then
            err = max(err, abs((st%CAv(i,j,k) - st%AD%gradKEv(i,j,k)) + (f + rv) * vel))
          else
            err = max(err, abs((st%CAv(i,j,k) - st%AD%gradKEv(i,j,k)) + f * vel))
          endif
        enddo ; enddo
      else
        do j=fx%G%jsc+1,fx%G%jec-1 ; do i=fx%G%isc,fx%G%iec
          if (i == is_seg) then
            err = max(err, abs((st%CAu(i,j,k) - st%AD%gradKEu(i,j,k)) - (f + rv) * vel))
          else
            err = max(err, abs((st%CAu(i,j,k) - st%AD%gradKEu(i,j,k)) - f * vel))
          endif
        enddo ; enddo
      endif
    enddo
    call check_real(error, err / abs(f * vel), 0.0, thr=1.0e-9, &
                    more="vortex force at the "//trim(dir_names(dir))//" boundary, vorticity configuration "// &
                    to_string(config)//", energy dissipating = "//to_string(ed-1))
    deallocate(st%OBC%segment(1)%tangential_vel, st%OBC%segment(1)%tangential_grad)
    deallocate(st%OBC%segment) ; deallocate(st%OBC) ; nullify(st%OBC)
    call restore_shared_grid(fx, gcopy)
    call CoriolisAdv_end(st%CS)
    call test_fixture_end(fx)
  enddo ; enddo ; enddo
end subroutine test_obc

!> Set up a single open boundary segment with the components that the Coriolis terms use, on a row of faces at
!! J = js_seg (for a northern or southern boundary) or I = is_seg (for an eastern or western boundary) across the
!! whole domain.  The tangential velocity is vel_t (for the computed configuration) and the gradient of the
!! tangential velocity is tg (for the specified configuration).
subroutine build_obc_segment(fx, OBC, dir, config, vel_t, tg, js_seg, is_seg)
  type(test_fixture_type), intent(in) :: fx  !< The model setup
  type(ocean_OBC_type),    pointer    :: OBC !< The open boundary structure, which is allocated here
  integer,                 intent(in) :: dir !< The direction of the segment, as OBC_DIRECTION_[NSEW]
  integer,                 intent(in) :: config !< The vorticity configuration
  real,                    intent(in) :: vel_t !< The velocity tangential to the segment [L T-1 ~> m s-1]
  real,                    intent(in) :: tg  !< The specified gradient of the tangential velocity [T-1 ~> s-1]
  integer,                 intent(in) :: js_seg !< The J index of a northern or southern segment
  integer,                 intent(in) :: is_seg !< The I index of an eastern or western segment

  allocate(OBC)
  OBC%number_of_segments = 1 ; OBC%vorticity_config = config
  allocate(OBC%segment(1))
  associate (seg => OBC%segment(1))
    seg%on_pe = .true. ; seg%direction = dir
    seg%is_N_or_S = ((dir == OBC_DIRECTION_N) .or. (dir == OBC_DIRECTION_S))
    seg%is_E_or_W = .not.seg%is_N_or_S
    seg%HI%isd = fx%G%isd ; seg%HI%ied = fx%G%ied ; seg%HI%jsd = fx%G%jsd ; seg%HI%jed = fx%G%jed
    seg%HI%IsdB = fx%G%IsdB ; seg%HI%IedB = fx%G%IedB ; seg%HI%JsdB = fx%G%JsdB ; seg%HI%JedB = fx%G%JedB
    if (seg%is_N_or_S) then ; seg%HI%JsdB = js_seg ; seg%HI%JedB = js_seg ; endif
    if (seg%is_E_or_W) then ; seg%HI%IsdB = is_seg ; seg%HI%IedB = is_seg ; endif
    allocate(seg%tangential_vel(fx%G%IsdB:fx%G%IedB,fx%G%JsdB:fx%G%JedB,fx%GV%ke), source=0.0)
    allocate(seg%tangential_grad(fx%G%IsdB:fx%G%IedB,fx%G%JsdB:fx%G%JedB,fx%GV%ke), source=tg)
    seg%tangential_vel(:,:,:) = vel_t
  end associate
end subroutine build_obc_segment

!> The WENO reconstructions of the potential vorticity are exact for a profile that is linear in y, as every one of
!! their stencils is, so with uniform thicknesses and a uniform meridional flow on a beta plane the zonal acceleration
!! is the mean of the Coriolis parameters at the corners times v where the stencil of 3 or more points is open, and
!! the upwind value elsewhere, near the walls.  The meridional acceleration only depends on the potential
!! vorticity in x, which is uniform, so it is f(J) times the mean zonal transport (less the kinetic energy gradient).
subroutine test_weno(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(test_fixture_type), target :: fx ! The model setup
  type(cor_state), target :: st ! The state
  real :: err_u, err_v ! The largest errors in the zonal and meridional accelerations [L T-2 ~> m s-2]
  real :: scale ! The scale of the accelerations [L T-2 ~> m s-2]
  real :: v_u ! The meridional transport divided by the thickness and averaged to the u point [L T-1 ~> m s-1]
  real :: f_s, f_n ! The Coriolis parameters at the south and north corners of a u point [T-1 ~> s-1]
  real :: exp_u, exp_v ! The expected accelerations [L T-2 ~> m s-2]
  integer :: n, smooth, i, j, k, r, nj

  do smooth=0,1 ; do n=7,9
    call init_cor(fx, st, "cor_weno_"//to_string(smooth)//"_"//to_string(n), [character(len=60) :: &
        'CORIOLIS_SCHEME = '//trim(scheme_names(n)), 'WENO_VELOCITY_SMOOTH = '//merge('True ', 'False', smooth == 1)])
    nj = fx%G%jec - fx%G%jsc + 1
    call alloc_gradKE(fx, st)
    ! Uniform velocities, so that there is no relative vorticity, but transports that vary, so that the
    ! velocity of the flux that decides the upwinding varies in sign
    call fill_fields(fx, st, 1, 1, 1)
    call perturb_transports(fx, st)
    call run_cor(fx, st)
    err_u = 0.0 ; err_v = 0.0 ; scale = 0.0
    do k=1,fx%GV%ke
      do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
        r = j - fx%G%jsc + 1
        v_u = 0.25 * ((st%vh(i+1,j,k) + st%vh(i,j,k)) + (st%vh(i,j-1,k) + st%vh(i+1,j-1,k))) / &
              (st%h(i,j,k) * fx%G%dxCu(i,j))
        f_s = fx%G%CoriolisBu(i,j-1) ; f_n = fx%G%CoriolisBu(i,j)
        if ((r >= 3) .and. (r <= nj-2)) then
          exp_u = 0.5 * (f_s + f_n) * v_u
        elseif (v_u > 0.0) then
          exp_u = f_s * v_u
        else
          exp_u = f_n * v_u
        endif
        ! The kinetic energy gradient is removed from the acceleration.
        err_u = max(err_u, abs((st%CAu(i,j,k) - st%AD%gradKEu(i,j,k)) - exp_u))
        scale = max(scale, abs(exp_u))
      enddo ; enddo
      do j=fx%G%jsc,fx%G%jec-1 ; do i=fx%G%isc,fx%G%iec
        exp_v = -fx%G%CoriolisBu(i,j) * (0.25 * ((st%uh(i-1,j,k) + st%uh(i-1,j+1,k)) + &
                (st%uh(i,j,k) + st%uh(i,j+1,k))) / (st%h(i,j,k) * fx%G%dyCv(i,j)))
        err_v = max(err_v, abs((st%CAv(i,j,k) - st%AD%gradKEv(i,j,k)) - exp_v))
      enddo ; enddo
    enddo
    call check_real(error, err_u / scale, 0.0, thr=1.0e-9, &
                    more="zonal acceleration of WENO scheme "//trim(scheme_names(n))//", smooth "//to_string(smooth))
    call check_real(error, err_v / scale, 0.0, thr=1.0e-9, &
                    more="meridional acceleration of WENO scheme "//trim(scheme_names(n))//", smooth "// &
                        to_string(smooth))
    call CoriolisAdv_end(st%CS)
    call test_fixture_end(fx)
  enddo ; enddo
end subroutine test_weno

!> The WENO schemes reconstruct a potential vorticity that is linear in x exactly, as the mean of the values at the two
!! corners of a v point, if the stencil of 5 v points (3 for the third order scheme) that is centered on the point is
!! open, and use the upwind value at one of the corners if it is not.  A column of v points that is land is made at
!! i = isc + 3 (and so every 8 points, as the domain is periodic), so that the points 0 to 2 columns from the land
!! have the upwind values, those 3 columns away have a stencil of 3 and those 4 columns away one of 5 for the higher
!! order schemes.  The Coriolis parameter increases by 2% of its value at isc per point in x, and the flow is
!! uniform, so that there is no relative vorticity and the potential vorticity is linear in x with uniform thicknesses.
subroutine test_weno_land(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(test_fixture_type), target :: fx ! The model setup
  type(cor_state), target :: st ! The state
  type(shared_grid_copy) :: gcopy ! A copy of the shared grid, to restore after the changes of the masks and f
  real :: err_v, scale ! The largest error in the meridional acceleration and its scale [L T-2 ~> m s-2]
  real :: u_v, q_v ! The zonal transport per unit width and potential vorticity at the v point
                   ! [L T-1 ~> m s-1] and [T-1 H-1 ~> s-1 m-1]
  real :: f_w, f_e, exp_v ! The Coriolis parameters at the corners of a v point [T-1 ~> s-1] and the expected CAv
  integer :: n, i, j, k, c, d, nseen(0:4) ! The scheme, indices, the land column and the distance to it

  do n=7,9
    call init_cor(fx, st, "cor_weno_land_"//to_string(n), [character(len=60) :: &
        'CORIOLIS_SCHEME = '//trim(scheme_names(n))])
    call save_shared_grid(fx, gcopy)
    c = fx%G%isc + 3
    do j=fx%G%JsdB,fx%G%JedB ; do i=fx%G%IsdB,fx%G%IedB
      fx%G%CoriolisBu(i,j) = 1.0e-4 * fx%US%T_to_s * (1.0 + 0.02*real(i - fx%G%isc))
    enddo ; enddo
    do j=fx%G%JsdB,fx%G%JedB ; do i=fx%G%isd,fx%G%ied
      if (iw(fx%G, i) == c) fx%G%mask2dCv(i,j) = 0.0
    enddo ; enddo
    call alloc_gradKE(fx, st)
    call fill_fields(fx, st, 1, 1, 1)
    call perturb_transports(fx, st)
    call run_cor(fx, st)
    err_v = 0.0 ; scale = 0.0 ; nseen(:) = 0
    do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec-1 ; do i=fx%G%isc,fx%G%iec
      u_v = 0.25 * ((st%uh(i-1,j,k) + st%uh(i-1,j+1,k)) + (st%uh(i,j,k) + st%uh(i,j+1,k))) / fx%G%dyCv(i,j)
      f_w = fx%G%CoriolisBu(i-1,j) ; f_e = fx%G%CoriolisBu(i,j)
      d = min(modulo(i - c, 8), modulo(c - i, 8))
      if (d <= 2) then
        q_v = merge(f_w, f_e, u_v > 0.0) / st%h(i,j,k)
      else
        q_v = 0.5 * (f_w + f_e) / st%h(i,j,k)
      endif
      nseen(d) = nseen(d) + 1
      exp_v = -(q_v * u_v)
      err_v = max(err_v, abs((st%CAv(i,j,k) - st%AD%gradKEv(i,j,k)) - exp_v))
      scale = max(scale, abs(exp_v))
    enddo ; enddo ; enddo
    call check_real(error, err_v / scale, 0.0, thr=1.0e-9, &
                    more="meridional acceleration next to land of WENO scheme "//trim(scheme_names(n)))
    call check(error, all(nseen(0:4) > 0), more="all distances from the land column are checked")
    call restore_shared_grid(fx, gcopy)
    call CoriolisAdv_end(st%CS)
    call test_fixture_end(fx)
  enddo
end subroutine test_weno_land

end module MOM_CoriolisAdv_tests
