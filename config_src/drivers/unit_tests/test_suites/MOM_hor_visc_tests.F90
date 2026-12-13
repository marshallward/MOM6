! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the horizontal viscosity: the Laplacian and biharmonic stress tensor forms, the Smagorinsky and Leith
!! viscosities, the stability limits on the coefficients, anisotropic and MEKE-derived viscosities, no-slip
!! boundaries and the frictional work.
!!
!! The tests run on the shared grid of the test fixture, which a driver sets to a 6 x 8 x 5 Cartesian beta-plane
!! with 100 km cells and 3 halo points.  The grid is periodic in x, with walls to the south and north, and the layers
!! are 100 m thick everywhere, so the viscosity operators can be compared with analytic results.  A flow that only
!! depends on y and has the form u = U cos(n pi y / Ly) has no flux through the walls and is mirrored by them, so
!! it is an eigenfunction of the discrete second difference with eigenvalue -4 sin**2(n pi / (2 nj)) / dy**2,
!! which makes diffu = -Kh * lambda * u for a Laplacian viscosity and -Ah * lambda**2 * u for a biharmonic
!! viscosity; flows that only depend on x (periodic) are eigenfunctions in the same way.  All of the expected
!! values are in MKS units and compared with results converted to MKS units, so that a run with dimensional
!! rescaling tests dimensional consistency.
module MOM_hor_visc_tests

use MOM_hor_visc, only : hor_visc_CS, hor_visc_init, hor_visc_end, horizontal_viscosity, hor_visc_vel_stencil
use MOM_hor_visc, only : smooth_GME
use MOM_lateral_mixing_coeffs, only : VarMix_CS
use MOM_MEKE_types, only : MEKE_type
use MOM_barotropic, only : barotropic_CS
use MOM_open_boundary, only : ocean_OBC_type
use MOM_stochastics, only : stochastic_CS
use MOM_thickness_diffuse, only : thickness_diffuse_CS
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real
use MOM_variables, only : thermo_var_ptrs, accel_diag_ptrs
use testdrive, only : error_type, new_unittest, unittest_type, to_string

implicit none ; private

public :: collect_tests
public :: hv_state, hv_setup, hv_set_vel, hv_run, hv_finish, set_uy_flow, set_random_flow
public :: cmp_u, cmp_v, alloc_u, alloc_v, lam, x_cell, x_face, y_cell, n_i, n_j, grid_mks

real, parameter :: pi = 4.0 * atan(1.0)  !< The ratio of the circumference of a circle to its diameter [nondim]
real, parameter :: h_m = 100.0           !< The thickness of each layer [m]
real, parameter :: cell_m = 1.0e5         !< The width of the grid cells in both directions [m]
real, parameter :: dt_s = 100.0          !< The time step of the viscosity calculation [s]
character(len=60), parameter :: base_lines(1) = [ character(len=60) :: 'DT = 100.0' ] !< Parameters
                                         !! that every test uses

!> The model state, control structure and arrays that a test uses
type :: hv_state
  type(hor_visc_CS) :: CS               !< The horizontal viscosity control structure
  type(MEKE_type) :: MEKE               !< The MEKE variables
  type(VarMix_CS) :: VarMix             !< The variable mixing control structure
  type(thermo_var_ptrs) :: tv           !< The thermodynamic state, which is empty
  real, allocatable :: u(:,:,:)         !< Zonal velocity [L T-1 ~> m s-1]
  real, allocatable :: v(:,:,:)         !< Meridional velocity [L T-1 ~> m s-1]
  real, allocatable :: h(:,:,:)         !< Layer thicknesses [H ~> m or kg m-2]
  real, allocatable :: uh(:,:,:)        !< Zonal volume transport [H L2 T-1 ~> m3 s-1]
  real, allocatable :: vh(:,:,:)        !< Meridional volume transport [H L2 T-1 ~> m3 s-1]
  real, allocatable :: diffu(:,:,:)     !< Zonal acceleration from viscosity [L T-2 ~> m s-2]
  real, allocatable :: diffv(:,:,:)     !< Meridional acceleration from viscosity [L T-2 ~> m s-2]
  real, allocatable :: um(:,:)          !< Zonal velocity in all layers, in MKS units [m s-1]
  real, allocatable :: vm(:,:)          !< Meridional velocity in all layers, in MKS units [m s-1]
end type hv_state

contains

!> Collect the tests of the horizontal viscosity
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("no viscosity and the velocity stencil", test_no_viscosity), &
    new_unittest("uniform flow is not damped", test_translation), &
    new_unittest("solid body rotation is not damped", test_rotation), &
    new_unittest("Laplacian viscosity damps eigenmodes at the discrete rate", test_laplacian_modes), &
    new_unittest("biharmonic viscosity damps eigenmodes at the discrete rate", test_biharmonic_modes), &
    new_unittest("viscosity limits for stability", test_bounds), &
    new_unittest("Smagorinsky viscosity scales with grid spacing squared and the strain", test_smagorinsky), &
    new_unittest("Leith viscosity scales with the vorticity gradient", test_leith), &
    new_unittest("background viscosity forms", test_background_forms), &
    new_unittest("anisotropic viscosity", test_anisotropic), &
    new_unittest("MEKE and resolution function viscosities", test_meke_varmix), &
    new_unittest("no-slip boundaries", test_noslip), &
    new_unittest("dissipation of kinetic energy and frictional work", test_dissipation), &
    new_unittest("Laplacian and biharmonic viscosities add", test_superposition), &
    new_unittest("MEKE frictional work source with the Rossby number function", test_meke_source), &
    new_unittest("k-blocking and variants of the frictional work give the same accelerations", test_variants), &
    new_unittest("Leith+E viscosity", test_leithy), &
    new_unittest("biharmonic Reynolds number viscosity", test_re_ah), &
    new_unittest("MEKE backscatter with a kill switch", test_ebt_backscatter), &
    new_unittest("thicknesses at velocity points from the continuity solver", test_cont_thick), &
    new_unittest("dissipation for stochastic kinetic energy backscatter", test_stochastic), &
    new_unittest("smoothing of the GME fluxes", test_smooth_gme) ]
end subroutine collect_tests

! ----------------------------------------------------------------------------------------------------------------
!  Helpers
! ----------------------------------------------------------------------------------------------------------------

!> The zonal position of the east face of cell i, relative to the western edge of the domain [m]
real function x_face(fx, I)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  integer,                 intent(in) :: I  !< The i-index of a u or q point

  x_face = real(I - fx%G%isc + 1) * (fx%G%dxT(fx%G%isc,fx%G%jsc) * fx%US%L_to_m)
end function x_face

!> The zonal position of the center of cell i, relative to the western edge of the domain [m]
real function x_cell(fx, i)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  integer,                 intent(in) :: i  !< The i-index of an h or v point

  x_cell = (real(i - fx%G%isc) + 0.5) * (fx%G%dxT(fx%G%isc,fx%G%jsc) * fx%US%L_to_m)
end function x_cell

!> The meridional position of the north face of cell j, relative to the southern wall [m]
real function y_face(fx, J)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  integer,                 intent(in) :: J  !< The j-index of a v or q point

  y_face = real(J - fx%G%jsc + 1) * (fx%G%dyT(fx%G%isc,fx%G%jsc) * fx%US%L_to_m)
end function y_face

!> The meridional position of the center of cell j, relative to the southern wall [m]
real function y_cell(fx, j)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  integer,                 intent(in) :: j  !< The j-index of an h or u point

  y_cell = (real(j - fx%G%jsc) + 0.5) * (fx%G%dyT(fx%G%isc,fx%G%jsc) * fx%US%L_to_m)
end function y_cell

!> The number of cells in the zonal direction of the computational domain
integer function n_i(fx)
  type(test_fixture_type), intent(in) :: fx !< The model setup

  n_i = fx%G%iec - fx%G%isc + 1
end function n_i

!> The number of cells in the meridional direction of the computational domain
integer function n_j(fx)
  type(test_fixture_type), intent(in) :: fx !< The model setup

  n_j = fx%G%jec - fx%G%jsc + 1
end function n_j

!> The grid spacings of the (uniform) grid in MKS units
subroutine grid_mks(fx, dxm, dym)
  type(test_fixture_type), intent(in)  :: fx  !< The model setup
  real,                    intent(out) :: dxm !< The zonal grid spacing [m]
  real,                    intent(out) :: dym !< The meridional grid spacing [m]

  dxm = fx%G%dxT(fx%G%isc,fx%G%jsc) * fx%US%L_to_m
  dym = fx%G%dyT(fx%G%isc,fx%G%jsc) * fx%US%L_to_m
end subroutine grid_mks

!> Set up a test: open its parameters, initialize the horizontal viscosity and allocate the state.
subroutine hv_setup(fx, st, name, lines, ADp, opened)
  type(test_fixture_type), intent(inout) :: fx    !< The model setup
  type(hv_state),          intent(inout) :: st    !< The state, which is allocated here
  character(len=*),        intent(in)    :: name  !< The name of the test, used for its parameter file
  character(len=*),        intent(in)    :: lines(:) !< Lines of MOM_input text for the test
  type(accel_diag_ptrs), optional, intent(in) :: ADp !< The acceleration diagnostics to register
  logical, optional,       intent(in)    :: opened !< If true, the caller has already opened the fixture
                                               !! with the parameters of base_lines, as for open boundaries
  ! Local variables
  integer :: isd, ied, jsd, jed, IsdB, IedB, JsdB, JedB, nz
  logical :: open_here ! True if the fixture is opened here

  open_here = .true. ; if (present(opened)) open_here = .not.opened
  if (open_here) call test_fixture_init(fx, name, [ character(len=100) :: base_lines, lines ])
  call hor_visc_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, st%CS, ADp)
  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed
  IsdB = fx%G%IsdB ; IedB = fx%G%IedB ; JsdB = fx%G%JsdB ; JedB = fx%G%JedB ; nz = fx%GV%ke
  allocate(st%u(IsdB:IedB,jsd:jed,nz), source=0.0)
  allocate(st%v(isd:ied,JsdB:JedB,nz), source=0.0)
  allocate(st%uh(IsdB:IedB,jsd:jed,nz), source=0.0)
  allocate(st%vh(isd:ied,JsdB:JedB,nz), source=0.0)
  allocate(st%diffu(IsdB:IedB,jsd:jed,nz), source=0.0)
  allocate(st%diffv(isd:ied,JsdB:JedB,nz), source=0.0)
  allocate(st%h(isd:ied,jsd:jed,nz), source=h_m*fx%GV%m_to_H)
  allocate(st%um(IsdB:IedB,jsd:jed), source=0.0)
  allocate(st%vm(isd:ied,JsdB:JedB), source=0.0)
  st%VarMix%use_variable_mixing = .false. ; st%VarMix%Resoln_scaled_Kh = .false.
end subroutine hv_setup

!> Copy the velocities in MKS units (um and vm) to all of the layers, with their transports
subroutine hv_set_vel(fx, st)
  type(test_fixture_type), intent(in)    :: fx !< The model setup
  type(hv_state),          intent(inout) :: st !< The state
  integer :: i, j, k

  do k=1,fx%GV%ke
    st%u(:,:,k) = st%um(:,:) * fx%US%m_s_to_L_T
    st%v(:,:,k) = st%vm(:,:) * fx%US%m_s_to_L_T
    do j=fx%G%jsd,fx%G%jed ; do i=fx%G%IsdB,fx%G%IedB
      st%uh(i,j,k) = st%u(i,j,k) * st%h(min(max(i,fx%G%isd),fx%G%ied),j,k) * fx%G%dy_Cu(i,j)
    enddo ; enddo
    do j=fx%G%JsdB,fx%G%JedB ; do i=fx%G%isd,fx%G%ied
      st%vh(i,j,k) = st%v(i,j,k) * st%h(i,min(max(j,fx%G%jsd),fx%G%jed),k) * fx%G%dx_Cv(i,j)
    enddo ; enddo
  enddo
end subroutine hv_set_vel

!> Run the horizontal viscosity with the velocities in the state
subroutine hv_run(fx, st, hu_cont, hv_cont, STOCH, ADp, OBC, BT, TD)
  type(test_fixture_type), intent(inout) :: fx !< The model setup
  type(hv_state),          intent(inout) :: st !< The state
  real, optional,          intent(inout) :: hu_cont(fx%G%IsdB:,fx%G%jsd:,:) !< Layer thickness at u-points
                                               !! [H ~> m or kg m-2]
  real, optional,          intent(inout) :: hv_cont(fx%G%isd:,fx%G%JsdB:,:) !< Layer thickness at v-points
                                               !! [H ~> m or kg m-2]
  type(stochastic_CS), optional, intent(inout) :: STOCH !< The stochastic control structure
  type(accel_diag_ptrs), optional, intent(in) :: ADp !< The acceleration diagnostics
  type(ocean_OBC_type), optional, pointer :: OBC !< The open boundaries
  type(barotropic_CS), optional, intent(in) :: BT !< The barotropic control structure, with its time-averaged
                                               !! velocities set for the GME
  type(thickness_diffuse_CS), optional, intent(in) :: TD !< The thickness diffusion control structure, with
                                               !! its GME diffusivities set

  call hv_set_vel(fx, st)
  call horizontal_viscosity(st%u, st%v, st%h, st%uh, st%vh, st%diffu, st%diffv, st%MEKE, st%VarMix, &
                            fx%G, fx%GV, fx%US, st%CS, st%tv, dt_s*fx%US%s_to_T, OBC=OBC, BT=BT, TD=TD, &
                            hu_cont=hu_cont, hv_cont=hv_cont, STOCH=STOCH, ADp=ADp)
end subroutine hv_run

!> Release the horizontal viscosity and the fixture
subroutine hv_finish(fx, st)
  type(test_fixture_type), intent(inout) :: fx !< The model setup
  type(hv_state),          intent(inout) :: st !< The state
  type(hv_state) :: blank ! A state with nothing allocated, which is copied over the state to release it

  call hor_visc_end(st%CS)
  call test_fixture_end(fx)
  st = blank
end subroutine hv_finish

!> Set a flow that only depends on y, u = S y + U cos(n pi y / Ly) and v = 0, in MKS units
subroutine set_uy_flow(fx, st, shear, amp, n)
  type(test_fixture_type), intent(in)    :: fx    !< The model setup
  type(hv_state),          intent(inout) :: st    !< The state
  real,                    intent(in)    :: shear !< The uniform shear S [s-1]
  real,                    intent(in)    :: amp   !< The amplitude U of the cosine mode [m s-1]
  integer,                 intent(in)    :: n     !< The meridional mode number of the cosine
  real :: dxm, dym ! The grid spacings [m]
  integer :: i, j

  call grid_mks(fx, dxm, dym)
  st%vm(:,:) = 0.0
  do j=fx%G%jsd,fx%G%jed ; do i=fx%G%IsdB,fx%G%IedB
    st%um(i,j) = shear * y_cell(fx, j) + amp * cos(real(n) * pi * y_cell(fx, j) / (real(n_j(fx)) * dym))
  enddo ; enddo
end subroutine set_uy_flow

!> Set a smooth flow with structure in both directions that is periodic in x and has no flow through the walls,
!! which is zero in the halo points beyond the walls if zero_halo is true, in MKS units
subroutine set_random_flow(fx, st, zero_halo)
  type(test_fixture_type), intent(in)    :: fx !< The model setup
  type(hv_state),          intent(inout) :: st !< The state
  logical,                 intent(in)    :: zero_halo !< If true, the flow is zero in the halo rows beyond the walls
  real :: dxm, dym, lx, ly ! The grid spacings and the size of the domain [m]
  integer :: i, j

  call grid_mks(fx, dxm, dym)
  lx = real(n_i(fx)) * dxm ; ly = real(n_j(fx)) * dym
  do j=fx%G%jsd,fx%G%jed ; do i=fx%G%IsdB,fx%G%IedB
    st%um(i,j) = 0.4 * cos(2.0*pi*x_face(fx,i)/lx + 0.3) * cos(pi*y_cell(fx,j)/ly) &
               + 0.25 * cos(4.0*pi*x_face(fx,i)/lx) * cos(2.0*pi*y_cell(fx,j)/ly) &
               + 0.1 * cos(6.0*pi*x_face(fx,i)/lx + 1.0) * cos(3.0*pi*y_cell(fx,j)/ly)
    if (zero_halo .and. ((j < fx%G%jsc) .or. (j > fx%G%jec))) st%um(i,j) = 0.0
  enddo ; enddo
  do j=fx%G%JsdB,fx%G%JedB ; do i=fx%G%isd,fx%G%ied
    st%vm(i,j) = 0.3 * sin(2.0*pi*x_cell(fx,i)/lx + 0.7) * sin(pi*y_face(fx,j)/ly) &
               + 0.2 * cos(2.0*pi*x_cell(fx,i)/lx) * sin(3.0*pi*y_face(fx,j)/ly) &
               + 0.05 * sin(6.0*pi*x_cell(fx,i)/lx) * sin(2.0*pi*y_face(fx,j)/ly)
    if (zero_halo .and. ((j < fx%G%jsc-1) .or. (j > fx%G%jec))) st%vm(i,j) = 0.0
  enddo ; enddo
end subroutine set_random_flow

!> Compare the zonal acceleration with expected values in MKS units, in layers k1 to k2 and rows j1 to j2 (counting
!! the southern row of the domain as 1), to within a relative tolerance of the largest expected value plus an
!! absolute tolerance.  If expected values are not all zero, check that there is a response to find.
subroutine cmp_u(error, fx, st, expu, j1, j2, label, rtol, atol, k1, k2)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  type(test_fixture_type), intent(in) :: fx    !< The model setup
  type(hv_state),          intent(in) :: st    !< The state with the result
  real,                    intent(in) :: expu(fx%G%IsdB:,fx%G%jsd:) !< The expected acceleration [m s-2]
  integer,                 intent(in) :: j1    !< The first row to compare, with the southern row of the domain as 1
  integer,                 intent(in) :: j2    !< The last row to compare
  character(len=*),        intent(in) :: label !< A label for failure messages
  real,                    intent(in) :: rtol  !< The relative tolerance [nondim]
  real, optional,          intent(in) :: atol  !< The absolute tolerance [m s-2], by default 0
  integer, optional,       intent(in) :: k1    !< The first layer to compare, by default 1
  integer, optional,       intent(in) :: k2    !< The last layer to compare, by default the bottom layer
  real :: err, scale ! The largest error and the largest expected value [m s-2]
  integer :: i, j, k, ka, kb

  ka = 1 ; if (present(k1)) ka = k1
  kb = fx%GV%ke ; if (present(k2)) kb = k2
  err = 0.0 ; scale = 0.0
  do k=ka,kb ; do j=fx%G%jsc+j1-1,fx%G%jsc+j2-1 ; do i=fx%G%IscB,fx%G%IecB
    err = max(err, abs(st%diffu(i,j,k) * fx%US%L_T2_to_m_s2 - expu(i,j)))
    scale = max(scale, abs(expu(i,j)))
  enddo ; enddo ; enddo
  if (present(atol)) then
    call check_real(error, err, 0.0, thr=rtol*scale + atol, more=label//": zonal acceleration")
  else
    call check_real(error, err, 0.0, thr=rtol*scale, more=label//": zonal acceleration")
    call check(error, scale > 0.0, .true., more=label//": the expected zonal acceleration is not zero")
  endif
end subroutine cmp_u

!> Compare the meridional acceleration with expected values in MKS units, in layers k1 to k2 and the v-point rows
!! J1 to J2 (counting the southern wall as 0), as cmp_u does for the zonal acceleration.
subroutine cmp_v(error, fx, st, expv, J1, J2, label, rtol, atol, k1, k2)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  type(test_fixture_type), intent(in) :: fx    !< The model setup
  type(hv_state),          intent(in) :: st    !< The state with the result
  real,                    intent(in) :: expv(fx%G%isd:,fx%G%JsdB:) !< The expected acceleration [m s-2]
  integer,                 intent(in) :: J1    !< The first row to compare, with the southern wall as 0
  integer,                 intent(in) :: J2    !< The last row to compare
  character(len=*),        intent(in) :: label !< A label for failure messages
  real,                    intent(in) :: rtol  !< The relative tolerance [nondim]
  real, optional,          intent(in) :: atol  !< The absolute tolerance [m s-2], by default 0
  integer, optional,       intent(in) :: k1    !< The first layer to compare, by default 1
  integer, optional,       intent(in) :: k2    !< The last layer to compare, by default the bottom layer
  real :: err, scale ! The largest error and the largest expected value [m s-2]
  integer :: i, j, k, ka, kb

  ka = 1 ; if (present(k1)) ka = k1
  kb = fx%GV%ke ; if (present(k2)) kb = k2
  err = 0.0 ; scale = 0.0
  do k=ka,kb ; do j=fx%G%jsc-1+J1,fx%G%jsc-1+J2 ; do i=fx%G%isc,fx%G%iec
    err = max(err, abs(st%diffv(i,j,k) * fx%US%L_T2_to_m_s2 - expv(i,j)))
    scale = max(scale, abs(expv(i,j)))
  enddo ; enddo ; enddo
  if (present(atol)) then
    call check_real(error, err, 0.0, thr=rtol*scale + atol, more=label//": meridional acceleration")
  else
    call check_real(error, err, 0.0, thr=rtol*scale, more=label//": meridional acceleration")
    call check(error, scale > 0.0, .true., more=label//": the expected meridional acceleration is not zero")
  endif
end subroutine cmp_v

!> The eigenvalue of the discrete second difference, 4 sin**2(k dx / 2) / dx**2, of a mode with wave number k [m-2]
real function lam(kwave, dx)
  real, intent(in) :: kwave !< The wave number [m-1]
  real, intent(in) :: dx    !< The grid spacing [m]

  lam = 4.0 * sin(0.5 * kwave * dx)**2 / dx**2
end function lam

!> Allocate an expected zonal acceleration array with the bounds of the grid
subroutine alloc_u(fx, expu)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  real, allocatable, intent(out) :: expu(:,:) !< The array, set to zero [m s-2]

  allocate(expu(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed), source=0.0)
end subroutine alloc_u

!> Allocate an expected meridional acceleration array with the bounds of the grid
subroutine alloc_v(fx, expv)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  real, allocatable, intent(out) :: expv(:,:) !< The array, set to zero [m s-2]

  allocate(expv(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB), source=0.0)
end subroutine alloc_v

!> The total rate of change of kinetic energy by the viscous accelerations, in MKS units [W], and the total of
!! the frictional work that was found for the MEKE source, which has to have been allocated [W].  The u-points on the
!! western edge of the domain are those of its eastern edge, because the domain is periodic.
subroutine energy_budget(fx, st, tend, work)
  type(test_fixture_type), intent(in)  :: fx   !< The model setup
  type(hv_state),          intent(in)  :: st   !< The state with the result
  real,                    intent(out) :: tend !< The rate of change of kinetic energy from the accelerations [W]
  real,                    intent(out) :: work !< The total frictional work from the MEKE source [W]
  integer :: i, j, k

  tend = 0.0 ; work = 0.0
  do k=1,fx%GV%ke
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      tend = tend + fx%G%mask2dCu(i,j) * (st%u(i,j,k) * st%diffu(i,j,k) * fx%US%L_T_to_m_s * fx%US%L_T2_to_m_s2) * &
                    (st%h(min(i+1,fx%G%ied),j,k) * fx%GV%H_to_kg_m2) * (fx%G%areaCu(i,j) * fx%US%L_to_m**2)
    enddo ; enddo
    do j=fx%G%JscB,fx%G%JecB ; do i=fx%G%isc,fx%G%iec
      tend = tend + fx%G%mask2dCv(i,j) * (st%v(i,j,k) * st%diffv(i,j,k) * fx%US%L_T_to_m_s * fx%US%L_T2_to_m_s2) * &
                    (st%h(i,min(j+1,fx%G%jed),k) * fx%GV%H_to_kg_m2) * (fx%G%areaCv(i,j) * fx%US%L_to_m**2)
    enddo ; enddo
  enddo
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    work = work + (st%MEKE%mom_src(i,j) * fx%US%RZ3_T3_to_W_m2 * fx%US%L_to_Z**2) * &
                  (fx%G%areaT(i,j) * fx%US%L_to_m**2)
  enddo ; enddo
end subroutine energy_budget

!> Allocate the MEKE source of frictional work and, optionally, its biharmonic part
subroutine alloc_meke_source(fx, st, bh)
  type(test_fixture_type), intent(in)    :: fx !< The model setup
  type(hv_state),          intent(inout) :: st !< The state
  logical,                 intent(in)    :: bh !< If true, also allocate the biharmonic part

  if (allocated(st%MEKE%mom_src)) deallocate(st%MEKE%mom_src)
  if (allocated(st%MEKE%mom_src_bh)) deallocate(st%MEKE%mom_src_bh)
  allocate(st%MEKE%mom_src(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=0.0)
  if (bh) allocate(st%MEKE%mom_src_bh(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=0.0)
end subroutine alloc_meke_source

! ----------------------------------------------------------------------------------------------------------------
!  Tests
! ----------------------------------------------------------------------------------------------------------------

!> With neither viscosity nothing is calculated, and only the Leith viscosities widen the velocity stencil
subroutine test_no_viscosity(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(hv_state), target :: st
  integer :: icase

  call hv_setup(fx, st, "hv_none", [character(len=60) :: 'LAPLACIAN = False', 'BIHARMONIC = False'])
  st%diffu(:,:,:) = 7.0 ; st%diffv(:,:,:) = 7.0
  call hv_run(fx, st)
  call check_real(error, st%diffu(fx%G%isc,fx%G%jsc,1), 7.0, thr=0.0, more="no viscosity leaves diffu alone")
  call check_real(error, st%diffv(fx%G%isc,fx%G%jsc,1), 7.0, thr=0.0, more="no viscosity leaves diffv alone")
  call check(error, hor_visc_vel_stencil(st%CS), 2, more="stencil of 2 without viscosity")
  call hv_finish(fx, st)

  do icase=1,5
    select case (icase)
      case (1) ; call hv_setup(fx, st, "hv_sten1", [character(len=60) :: 'LAPLACIAN = True', 'BIHARMONIC = False'])
      case (2) ; call hv_setup(fx, st, "hv_sten2", [character(len=60) :: 'LAPLACIAN = True', 'BIHARMONIC = True', &
                                                    'SMAGORINSKY_KH = True', 'SMAG_LAP_CONST = 0.15', &
                                                    'SMAGORINSKY_AH = True', 'SMAG_BI_CONST = 0.06'])
      case (3) ; call hv_setup(fx, st, "hv_sten3", [character(len=60) :: 'LAPLACIAN = True', 'BIHARMONIC = False', &
                                                    'LEITH_KH = True', 'LEITH_LAP_CONST = 1.0'])
      case (4) ; call hv_setup(fx, st, "hv_sten4", [character(len=60) :: 'LAPLACIAN = False', 'BIHARMONIC = True', &
                                                    'LEITH_AH = True', 'LEITH_BI_CONST = 1.0'])
      case (5) ; call hv_setup(fx, st, "hv_sten5", [character(len=60) :: 'LAPLACIAN = True', 'BIHARMONIC = True', &
                                                    'USE_LEITHY = True', 'LEITH_BI_CONST = 1.0'])
    end select
    call check(error, hor_visc_vel_stencil(st%CS), merge(2, 3, icase <= 2), &
               more="velocity stencil is 3 only with a Leith viscosity")
    call hv_finish(fx, st)
  enddo
end subroutine test_no_viscosity

!> The parameter lines of the cases of viscosity that must not damp flows with no strain
function viscosity_case(icase) result(lines)
  integer, intent(in) :: icase !< The case number
  character(len=60), allocatable :: lines(:) !< The parameter lines of the case

  select case (icase)
    case (1) ; lines = [character(len=60) :: 'LAPLACIAN = True', 'BIHARMONIC = False', 'KH = 1.0e4']
    case (2) ; lines = [character(len=60) :: 'LAPLACIAN = False', 'BIHARMONIC = True', 'AH = 1.0e13']
    case (3) ; lines = [character(len=60) :: 'LAPLACIAN = True', 'BIHARMONIC = True', 'SMAGORINSKY_KH = True', &
                        'SMAG_LAP_CONST = 0.15', 'SMAGORINSKY_AH = True', 'SMAG_BI_CONST = 0.06', &
                        'BOUND_CORIOLIS_BIHARM = True', 'BOUND_CORIOLIS_VEL = 3.0', 'KH = 100.0', 'AH = 1.0e10']
    case (4) ; lines = [character(len=60) :: 'LAPLACIAN = True', 'BIHARMONIC = False', 'LEITH_KH = True', &
                        'LEITH_LAP_CONST = 1.0', 'MODIFIED_LEITH = True', 'KH = 100.0']
    case (5) ; lines = [character(len=60) :: 'LAPLACIAN = False', 'BIHARMONIC = True', 'LEITH_AH = True', &
                        'LEITH_BI_CONST = 1.0', 'AH = 1.0e10']
    case (6) ; lines = [character(len=60) :: 'LAPLACIAN = True', 'BIHARMONIC = True', 'USE_LEITHY = True', &
                        'LEITH_BI_CONST = 1.0', 'KH = 100.0', 'AH = 1.0e10']
    case (7) ; lines = [character(len=60) :: 'LAPLACIAN = True', 'BIHARMONIC = True', 'USE_LEITHY = True', &
                        'LEITH_BI_CONST = 1.0', 'TAPER_LEITHY = True', 'LEITHY_DEPTH = 150.0', 'LEITHY_WIDTH = 200.0', &
                        'SMOOTH_AH = False', 'ADD_LES_VISCOSITY = True']
    case default ; lines = [character(len=60) :: 'LAPLACIAN = True', 'BIHARMONIC = True', 'KH_VEL_SCALE = 0.01', &
                            'AH_VEL_SCALE = 0.01', 'RE_AH = 10.0']
  end select
end function viscosity_case

!> Flows with no strain have no viscous acceleration, whatever the viscosity
subroutine test_translation(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(hv_state), target :: st
  real, allocatable :: expu(:,:), expv(:,:)
  integer :: icase

  do icase=1,8
    call hv_setup(fx, st, "hv_transl"//to_string(icase), viscosity_case(icase))
    call alloc_u(fx, expu) ; call alloc_v(fx, expv)
    st%um(:,:) = 0.3 ; st%vm(:,:) = -0.2
    call hv_run(fx, st)
    ! A uniform flow has no gradients, so the stress tensor and its divergence are zero to rounding, which is
    ! tiny compared with the acceleration that a strain of 1e-6 s-1 would give, about 1e-10 m s-2 for Kh = 1e4.
    call cmp_u(error, fx, st, expu, 1, n_j(fx), "uniform flow, case "//to_string(icase), 0.0, atol=1.0e-18)
    call cmp_v(error, fx, st, expv, 1, n_j(fx)-1, "uniform flow, case "//to_string(icase), 0.0, atol=1.0e-18)
    call hv_finish(fx, st)
  enddo
end subroutine test_translation

!> Solid body rotation has no strain in the stress tensor form of the viscosity, only vorticity
subroutine test_rotation(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(hv_state), target :: st
  real, allocatable :: expu(:,:), expv(:,:)
  real, parameter :: omega = 2.0e-5 ! The rate of rotation [s-1]
  real :: dxm, dym
  integer :: i, j, icase

  do icase=1,3
    call hv_setup(fx, st, "hv_rot"//to_string(icase), viscosity_case(icase))
    call alloc_u(fx, expu) ; call alloc_v(fx, expv)
    call grid_mks(fx, dxm, dym)
    do j=fx%G%jsd,fx%G%jed ; do i=fx%G%IsdB,fx%G%IedB ; st%um(i,j) = -omega * y_cell(fx, j) ; enddo ; enddo
    do j=fx%G%JsdB,fx%G%JedB ; do i=fx%G%isd,fx%G%ied ; st%vm(i,j) = omega * x_cell(fx, i) ; enddo ; enddo
    call hv_run(fx, st)
    ! The velocities are 10 m s-1 over the domain and the viscosity is 1e4 m2 s-1 over 1e5 m, so a damping of
    ! the rotation would be about 1e-7 m s-2 or more, compared with the tolerance here that is rounding.
    call cmp_u(error, fx, st, expu, 1, n_j(fx), "solid body rotation, case "//to_string(icase), 0.0, atol=1.0e-16)
    call cmp_v(error, fx, st, expv, 1, n_j(fx)-1, "solid body rotation, case "//to_string(icase), 0.0, atol=1.0e-16)
    call hv_finish(fx, st)
  enddo
end subroutine test_rotation

!> The Laplacian viscosity damps u = U cos(n pi y / Ly), v = V cos(2 pi m x / Lx) and u = U cos(2 pi m x / Lx)
!! at the rate Kh * lambda, where lambda is the eigenvalue of the discrete second difference.
subroutine test_laplacian_modes(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(hv_state), target :: st
  real, allocatable :: expu(:,:), expv(:,:)
  real, parameter :: kh = 1.0e4 ! The Laplacian viscosity [m2 s-1]
  real :: dxm, dym, lx, ly, kw
  integer :: i, j, n, m

  call hv_setup(fx, st, "hv_lapmodes", [character(len=60) :: 'LAPLACIAN = True', 'BIHARMONIC = False', &
                                        'KH = '//to_string(kh)])
  call grid_mks(fx, dxm, dym)
  lx = real(n_i(fx)) * dxm ; ly = real(n_j(fx)) * dym
  call alloc_u(fx, expu) ; call alloc_v(fx, expv)
  do n=1,3
    call set_uy_flow(fx, st, 0.0, 0.5, n)
    call hv_run(fx, st)
    kw = real(n) * pi / ly
    expu(:,:) = -kh * lam(kw, dym) * st%um(:,:)
    call cmp_u(error, fx, st, expu, 1, n_j(fx), "Laplacian u(y) mode "//to_string(n), 1.0e-8)
    call cmp_v(error, fx, st, expv, 1, n_j(fx)-1, "Laplacian u(y) mode "//to_string(n), 0.0, atol=1.0e-18, k1=1, k2=1)
  enddo
  do m=1,2
    kw = 2.0 * pi * real(m) / lx
    st%um(:,:) = 0.0
    do j=fx%G%JsdB,fx%G%JedB ; do i=fx%G%isd,fx%G%ied ; st%vm(i,j) = 0.3 * cos(kw * x_cell(fx, i)) ; enddo ; enddo
    call hv_run(fx, st)
    expv(:,:) = -kh * lam(kw, dxm) * st%vm(:,:)
    call cmp_v(error, fx, st, expv, 1, n_j(fx)-1, "Laplacian v(x) mode "//to_string(m), 1.0e-8)
    st%vm(:,:) = 0.0
    do j=fx%G%jsd,fx%G%jed ; do i=fx%G%IsdB,fx%G%IedB ; st%um(i,j) = 0.3 * cos(kw * x_face(fx, i)) ; enddo ; enddo
    call hv_run(fx, st)
    expu(:,:) = -kh * lam(kw, dxm) * st%um(:,:)
    call cmp_u(error, fx, st, expu, 1, n_j(fx), "Laplacian u(x) mode "//to_string(m), 1.0e-8)
  enddo
  call hv_finish(fx, st)
end subroutine test_laplacian_modes

!> The biharmonic viscosity damps the same modes at the rate Ah * lambda**2.  The meridional flows are only
!! compared away from the walls, where the halo points of the free-slip boundaries do not matter.
subroutine test_biharmonic_modes(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(hv_state), target :: st
  real, allocatable :: expu(:,:), expv(:,:)
  real, parameter :: ah = 1.0e14 ! The biharmonic viscosity [m4 s-1]
  real :: dxm, dym, lx, ly, kw
  integer :: i, j, n, m

  call hv_setup(fx, st, "hv_bihmodes", [character(len=60) :: 'LAPLACIAN = False', 'BIHARMONIC = True', &
                                        'AH = '//to_string(ah)])
  call grid_mks(fx, dxm, dym)
  lx = real(n_i(fx)) * dxm ; ly = real(n_j(fx)) * dym
  call alloc_u(fx, expu) ; call alloc_v(fx, expv)
  do n=1,3
    call set_uy_flow(fx, st, 0.0, 0.5, n)
    call hv_run(fx, st)
    kw = real(n) * pi / ly
    expu(:,:) = -ah * lam(kw, dym)**2 * st%um(:,:)
    call cmp_u(error, fx, st, expu, 1, n_j(fx), "biharmonic u(y) mode "//to_string(n), 1.0e-8)
  enddo
  do m=1,2
    kw = 2.0 * pi * real(m) / lx
    st%um(:,:) = 0.0
    do j=fx%G%JsdB,fx%G%JedB ; do i=fx%G%isd,fx%G%ied ; st%vm(i,j) = 0.3 * cos(kw * x_cell(fx, i)) ; enddo ; enddo
    call hv_run(fx, st)
    expv(:,:) = -ah * lam(kw, dxm)**2 * st%vm(:,:)
    call cmp_v(error, fx, st, expv, 2, n_j(fx)-2, "biharmonic v(x) mode "//to_string(m), 1.0e-8)
    st%vm(:,:) = 0.0
    do j=fx%G%jsd,fx%G%jed ; do i=fx%G%IsdB,fx%G%IedB ; st%um(i,j) = 0.3 * cos(kw * x_face(fx, i)) ; enddo ; enddo
    call hv_run(fx, st)
    expu(:,:) = -ah * lam(kw, dxm)**2 * st%um(:,:)
    call cmp_u(error, fx, st, expu, 1, n_j(fx), "biharmonic u(x) mode "//to_string(m), 1.0e-8)
  enddo
  call hv_finish(fx, st)
end subroutine test_biharmonic_modes

!> The coefficients are limited to the largest values that are stable with the time step: for square cells of
!! side D the Laplacian limit is HORVISC_BOUND_COEF * 0.25 * D**2 / (2 dt) and the biharmonic limit, from the
!! sensitivities of the stress divergence to the velocities, is HORVISC_BOUND_COEF * 0.5 * D**4 / (32 dt).  When
!! both are used the Laplacian viscosity takes its share of the stability limit and leaves the rest to the
!! biharmonic viscosity.
subroutine test_bounds(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(hv_state), target :: st
  real, allocatable :: expu(:,:)
  real :: dxm, dym, kh_max, ah_max, lm, kw, coef
  integer :: icase

  dxm = cell_m ; dym = cell_m
  do icase=1,7
    coef = 0.8 ; if (icase == 2) coef = 0.4
    kh_max = coef * 0.25 * dxm**2 / (2.0 * dt_s)
    ah_max = coef * 0.5 * dxm**4 / (32.0 * dt_s)
    select case (icase)
      case (1) ; call hv_setup(fx, st, "hv_bnd1", [character(len=60) :: 'LAPLACIAN = True', 'BIHARMONIC = False', &
                                                   'KH = 1.0e9'])
      case (2) ; call hv_setup(fx, st, "hv_bnd2", [character(len=60) :: 'LAPLACIAN = True', 'BIHARMONIC = False', &
                                                   'KH = 1.0e9', 'HORVISC_BOUND_COEF = 0.4'])
      case (3) ; call hv_setup(fx, st, "hv_bnd3", [character(len=60) :: 'LAPLACIAN = True', 'BIHARMONIC = False', &
                                                   'KH = 1.0e9', 'BOUND_KH = False'])
      case (4) ; call hv_setup(fx, st, "hv_bnd4", [character(len=60) :: 'LAPLACIAN = False', 'BIHARMONIC = True', &
                                                   'AH = 1.0e18'])
      case (5) ; call hv_setup(fx, st, "hv_bnd5", [character(len=60) :: 'LAPLACIAN = True', 'BIHARMONIC = True', &
                                                   'KH = 1.0e9', 'AH = 1.0e18'])
      case (6) ; call hv_setup(fx, st, "hv_bnd6", [character(len=60) :: 'LAPLACIAN = True', 'BIHARMONIC = True', &
                                                   'KH = '//to_string(0.5*kh_max), 'AH = 1.0e18'])
      case (7) ; call hv_setup(fx, st, "hv_bnd7", [character(len=60) :: 'LAPLACIAN = True', 'BIHARMONIC = False', &
                                                   'KH = 0.0', 'KH_BG_MIN = 2.0e3'])
    end select
    call alloc_u(fx, expu)
    call set_uy_flow(fx, st, 0.0, 0.5, 1)
    call hv_run(fx, st)
    kw = pi / (real(n_j(fx)) * dym)
    lm = lam(kw, dym)
    select case (icase)
      case (1) ; expu(:,:) = -kh_max * lm * st%um(:,:)
      case (2) ; expu(:,:) = -kh_max * lm * st%um(:,:)
      case (3) ; expu(:,:) = -1.0e9 * lm * st%um(:,:)
      case (4) ; expu(:,:) = -ah_max * lm**2 * st%um(:,:)
      case (5) ; expu(:,:) = -kh_max * lm * st%um(:,:) ! The Laplacian viscosity uses up the stability limit
      case (6) ; expu(:,:) = -(0.5 * kh_max * lm + 0.5 * ah_max * lm**2) * st%um(:,:)
      case (7) ; expu(:,:) = -2.0e3 * lm * st%um(:,:)
    end select
    call cmp_u(error, fx, st, expu, 1, n_j(fx), "viscosity limit, case "//to_string(icase), 1.0e-7)
    call hv_finish(fx, st)
  enddo
end subroutine test_bounds


!> The shear strain du/dy at the vertices of a flow that only depends on y, from the velocities in MKS units, which
!! is zero at the walls because the viscosity does not use the strain there for free-slip boundaries [s-1]
subroutine uy_strain(fx, st, sh)
  type(test_fixture_type), intent(in)  :: fx !< The model setup
  type(hv_state),          intent(in)  :: st !< The state
  real, allocatable,       intent(out) :: sh(:) !< The shear strain at the vertices from the southern wall (0)
                                             !! to the northern wall (nj) [s-1]
  real :: dxm, dym ! The grid spacings [m]
  integer :: J, nj

  nj = n_j(fx) ; call grid_mks(fx, dxm, dym)
  allocate(sh(0:nj), source=0.0)
  do J=1,nj-1
    sh(J) = (st%um(fx%G%isc,fx%G%jsc+J) - st%um(fx%G%isc,fx%G%jsc+J-1)) / dym
  enddo
end subroutine uy_strain

!> The expected zonal acceleration for a Laplacian viscosity khq [m2 s-1] at the vertices (rows 0 to nj) acting on
!! a flow that only depends on y, from a finite volume divergence of the stress, khq * du/dy [m s-2]
subroutine expect_laplacian_uy(fx, st, khq, expu)
  type(test_fixture_type), intent(in)  :: fx   !< The model setup
  type(hv_state),          intent(in)  :: st   !< The state
  real,                    intent(in)  :: khq(0:) !< The viscosity at the vertices [m2 s-1]
  real, allocatable,       intent(out) :: expu(:,:) !< The expected acceleration [m s-2]
  real, allocatable :: sh(:)
  real :: dxm, dym ! The grid spacings [m]
  integer :: j

  call alloc_u(fx, expu) ; call uy_strain(fx, st, sh) ; call grid_mks(fx, dxm, dym)
  do j=1,n_j(fx)
    expu(:,fx%G%jsc+j-1) = (khq(j) * sh(j) - khq(j-1) * sh(j-1)) / dym
  enddo
end subroutine expect_laplacian_uy

!> The expected zonal acceleration for a biharmonic viscosity ahq [m4 s-1] at the vertices (rows 0 to nj) acting on
!! a flow that only depends on y, from the Laplacian of u, Del2u = d(du/dy)/dy, and the stress ahq * d(Del2u)/dy [m s-2]
subroutine expect_biharmonic_uy(fx, st, ahq, expu)
  type(test_fixture_type), intent(in)  :: fx   !< The model setup
  type(hv_state),          intent(in)  :: st   !< The state
  real,                    intent(in)  :: ahq(0:) !< The viscosity at the vertices [m4 s-1]
  real, allocatable,       intent(out) :: expu(:,:) !< The expected acceleration [m s-2]
  real, allocatable :: sh(:), del2(:), str(:)
  real :: dxm, dym ! The grid spacings [m]
  integer :: j, nj

  nj = n_j(fx)
  call alloc_u(fx, expu) ; call uy_strain(fx, st, sh) ; call grid_mks(fx, dxm, dym)
  allocate(del2(1:nj+1), source=0.0) ; allocate(str(0:nj), source=0.0)
  do j=1,nj ; del2(j) = (sh(j) - sh(j-1)) / dym ; enddo
  do j=1,nj-1 ; str(j) = ahq(j) * (del2(j+1) - del2(j)) / dym ; enddo
  do j=1,nj
    expu(:,fx%G%jsc+j-1) = -(str(j) - str(j-1)) / dym
  enddo
end subroutine expect_biharmonic_uy

!> The Coriolis parameter at the vertex north of row j of the domain, in MKS units [s-1]
real function f_vertex(fx, j)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  integer,                 intent(in) :: j  !< The row of vertices, with the southern wall as 0

  f_vertex = fx%G%CoriolisBu(fx%G%isc, fx%G%jsc+j-1) * fx%US%s_to_T
end function f_vertex

!> Smagorinsky viscosity is Cs**2 D**2 |S| for the Laplacian and Cs D**4 |S| for the biharmonic form, where
!! the strain magnitude |S| is the shear du/dy of the flow, and with the optional term that bounds the biharmonic
!! drag by the Coriolis acceleration.  The expected accelerations are those of the viscosity at the vertices from the
!! strain, and the frictional work of a uniform shear S is -rho h Cs**2 D**2 S**3.
subroutine test_smagorinsky(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(hv_state), target :: st
  real, allocatable :: expu(:,:), sh(:), khq(:), ahq(:)
  real, parameter :: cs_lap = 0.15, cs_bi = 0.06, shear = 1.0e-5, bc_vel = 3.0
  real :: dxm, dym, work_expected, err
  integer :: j, nj, icase, i

  do icase=1,5
    select case (icase)
      case (1) ; call hv_setup(fx, st, "hv_smag1", [character(len=60) :: 'LAPLACIAN = True', 'BIHARMONIC = False', &
                                                    'SMAGORINSKY_KH = True', 'SMAG_LAP_CONST = 0.15'])
      case (2) ; call hv_setup(fx, st, "hv_smag2", [character(len=60) :: 'LAPLACIAN = True', 'BIHARMONIC = False', &
                                                    'SMAGORINSKY_KH = True', 'SMAG_LAP_CONST = 0.15', 'KH = 2.3e3'])
      case (3) ; call hv_setup(fx, st, "hv_smag3", [character(len=60) :: 'LAPLACIAN = True', 'BIHARMONIC = False', &
                                                    'SMAGORINSKY_KH = True', 'SMAG_LAP_CONST = 0.15', 'KH = 2.3e3', &
                                                    'ADD_LES_VISCOSITY = True'])
      case (4) ; call hv_setup(fx, st, "hv_smag4", [character(len=60) :: 'LAPLACIAN = False', 'BIHARMONIC = True', &
                                                    'SMAGORINSKY_AH = True', 'SMAG_BI_CONST = 0.06'])
      case (5) ; call hv_setup(fx, st, "hv_smag5", [character(len=60) :: 'LAPLACIAN = False', 'BIHARMONIC = True', &
                                                    'SMAGORINSKY_AH = True', 'SMAG_BI_CONST = 0.06', &
                                                    'BOUND_CORIOLIS_BIHARM = True', 'BOUND_CORIOLIS_VEL = 3.0'])
    end select
    call grid_mks(fx, dxm, dym) ; nj = n_j(fx)
    call set_uy_flow(fx, st, shear, 0.2, 1)
    call hv_run(fx, st)
    call uy_strain(fx, st, sh)
    allocate(khq(0:nj), source=0.0) ; allocate(ahq(0:nj), source=0.0)
    do j=1,nj-1
      select case (icase)
        case (1) ; khq(j) = cs_lap * dxm**2 * abs(sh(j))
        case (2) ; khq(j) = max(2.3e3, cs_lap * dxm**2 * abs(sh(j)))
        case (3) ; khq(j) = 2.3e3 + cs_lap * dxm**2 * abs(sh(j))
        case (4) ; ahq(j) = cs_bi * dxm**4 * abs(sh(j))
        case (5) ; ahq(j) = cs_bi * dxm**4 * abs(sh(j)) + (dxm**6 * abs(f_vertex(fx, j)) / (5.0 * bc_vel**2)) * sh(j)**2
      end select
    enddo
    if (icase <= 3) then
      call expect_laplacian_uy(fx, st, khq, expu)
    else
      call expect_biharmonic_uy(fx, st, ahq, expu)
    endif
    call cmp_u(error, fx, st, expu, 1, nj, "Smagorinsky case "//to_string(icase), 1.0e-8)
    deallocate(khq, ahq, sh)
    call hv_finish(fx, st)
  enddo

  ! A uniform shear has the viscosity Cs**2 D**2 S everywhere away from the walls, and a frictional work in each layer
  ! of rho h Kh S**2 that is easy to compute.  The work is found for the MEKE source by turning on its allocation.
  call hv_setup(fx, st, "hv_smagwork", [character(len=60) :: 'LAPLACIAN = True', 'BIHARMONIC = False', &
                                        'SMAGORINSKY_KH = True', 'SMAG_LAP_CONST = 0.15'])
  call alloc_meke_source(fx, st, .false.)
  call set_uy_flow(fx, st, shear, 0.0, 1)
  call hv_run(fx, st)
  call grid_mks(fx, dxm, dym) ; nj = n_j(fx)
  err = 0.0
  do j=2,nj-1 ; do i=fx%G%isc,fx%G%iec
    work_expected = -(h_m * fx%GV%m_to_H * fx%GV%H_to_kg_m2) * (cs_lap * dxm**2 * shear) * shear**2 * &
                    real(fx%GV%ke)
    err = max(err, abs(st%MEKE%mom_src(i,fx%G%jsc+j-1) * fx%US%RZ3_T3_to_W_m2 * fx%US%L_to_Z**2 - work_expected))
  enddo ; enddo
  call check_real(error, err, 0.0, thr=1.0e-8*abs(work_expected), &
                  more="frictional work of a uniform shear with Smagorinsky viscosity [W m-2]")
  call hv_finish(fx, st)
end subroutine test_smagorinsky

!> Leith viscosity is C D**3 |grad(vorticity)| / pi**3, with the planetary vorticity gradient beta included by
!! default.  With the optional divergence term of the modified Leith viscosity the divergence gradient is added.
subroutine test_leith(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(hv_state), target :: st
  real, allocatable :: expu(:,:), sh(:), khq(:), ua(:), dudx(:), ddx(:), khh(:)
  real, parameter :: clei = 1.0, beta = 1.0e-11, shear = 1.0e-5
  real :: dxm, dym, kw, vort_dy
  integer :: j, nj, icase, i, i0

  do icase=1,3
    call hv_setup(fx, st, "hv_leith"//to_string(icase), [character(len=60) :: 'LAPLACIAN = True', &
                  'BIHARMONIC = False', &
                  'LEITH_KH = True', 'LEITH_LAP_CONST = 1.0', &
                  'USE_BETA_IN_LEITH = '//merge('False', 'True ', icase==2), &
                  'USE_CIRCULATION_IN_HORVISC = '//merge('True ', 'False', icase==3)])
    call grid_mks(fx, dxm, dym) ; nj = n_j(fx)
    call check_real(error, fx%G%dF_dy(fx%G%isc,fx%G%jsc) * fx%US%m_to_L * fx%US%s_to_T, beta, thr=1.0e-18, &
                    more="the grid has the beta that the Leith viscosity uses")
    call set_uy_flow(fx, st, shear, 0.2, 1)
    call hv_run(fx, st)
    call uy_strain(fx, st, sh)
    allocate(khq(0:nj), source=0.0)
    ! The vorticity is -du/dy, so its meridional gradient at a vertex is its centered difference, plus beta (except in
    ! case 2).  The circulation form of the vorticity in case 3 is the same on this grid.
    do j=1,nj-1
      vort_dy = -(sh(j+1) - sh(j-1)) / (2.0 * dym)
      if (icase /= 2) vort_dy = vort_dy + beta
      khq(j) = clei * dxm**3 * abs(vort_dy) / pi**3
    enddo
    call expect_laplacian_uy(fx, st, khq, expu)
    call cmp_u(error, fx, st, expu, 1, nj, "Leith viscosity, case "//to_string(icase), 1.0e-8)
    deallocate(khq, sh)
    call hv_finish(fx, st)
  enddo

  ! A divergent flow u = U cos(k x) has a divergence gradient of lambda U |cos(k x)| at the u points, and no vorticity
  ! gradient but beta.  The viscosity at h points is C D**3 (beta + |average of the divergence gradient|) / pi**3.
  call hv_setup(fx, st, "hv_leith3", [character(len=60) :: 'LAPLACIAN = True', 'BIHARMONIC = False', &
                'LEITH_KH = True', 'LEITH_LAP_CONST = 1.0', 'MODIFIED_LEITH = True'])
  call grid_mks(fx, dxm, dym) ; nj = n_j(fx)
  kw = 2.0 * pi / (real(n_i(fx)) * dxm)
  st%vm(:,:) = 0.0
  do j=fx%G%jsd,fx%G%jed ; do i=fx%G%IsdB,fx%G%IedB ; st%um(i,j) = 0.4 * cos(kw * x_face(fx, i)) ; enddo ; enddo
  call hv_run(fx, st)
  call alloc_u(fx, expu)
  i0 = fx%G%IsdB
  allocate(ua(fx%G%IsdB:fx%G%IedB), dudx(fx%G%isd:fx%G%ied), ddx(fx%G%IsdB:fx%G%IedB), khh(fx%G%isd:fx%G%ied))
  ua(:) = st%um(:,fx%G%jsc)
  dudx(:) = 0.0 ; ddx(:) = 0.0 ; khh(:) = 0.0
  do i=fx%G%isd,fx%G%ied ; dudx(i) = (ua(i) - ua(i-1)) / dxm ; enddo
  do i=fx%G%isd,fx%G%ied-1 ; ddx(i) = (dudx(i+1) - dudx(i)) / dxm ; enddo
  do i=fx%G%isd+1,fx%G%ied-1
    khh(i) = clei * dxm**3 * (beta + abs(0.5 * (ddx(i) + ddx(i-1)))) / pi**3
  enddo
  do i=fx%G%isc,fx%G%iec ; expu(i,:) = (khh(i+1) * dudx(i+1) - khh(i) * dudx(i)) / dxm ; enddo
  expu(fx%G%isc-1,:) = (khh(fx%G%isc) * dudx(fx%G%isc) - khh(fx%G%isc-1) * dudx(fx%G%isc-1)) / dxm
  call cmp_u(error, fx, st, expu, 1, nj, "modified Leith viscosity of a divergent flow", 1.0e-8)
  call hv_finish(fx, st)
end subroutine test_leith

!> The background viscosity can be set by a velocity scale times the grid spacing or by a function of latitude
subroutine test_background_forms(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(hv_state), target :: st
  real, allocatable :: expu(:,:), khq(:), ahq(:)
  real :: dxm, dym, deg2rad
  integer :: j, nj, icase

  deg2rad = atan(1.0) / 45.0
  do icase=1,4
    select case (icase)
      case (1) ; call hv_setup(fx, st, "hv_bg1", [character(len=60) :: 'LAPLACIAN = True', 'BIHARMONIC = False', &
                                                  'KH_VEL_SCALE = 0.01'])
      case (2) ; call hv_setup(fx, st, "hv_bg2", [character(len=60) :: 'LAPLACIAN = True', 'BIHARMONIC = False', &
                                                  'KH = 100.0', 'KH_SIN_LAT = 5.0e3', 'KH_PWR_OF_SINE = 2.0'])
      case (3) ; call hv_setup(fx, st, "hv_bg3", [character(len=60) :: 'LAPLACIAN = False', 'BIHARMONIC = True', &
                                                  'AH_VEL_SCALE = 0.01'])
      case (4) ; call hv_setup(fx, st, "hv_bg4", [character(len=60) :: 'LAPLACIAN = False', 'BIHARMONIC = True', &
                                                  'AH_TIME_SCALE = 1.0e6'])
    end select
    call grid_mks(fx, dxm, dym) ; nj = n_j(fx)
    call set_uy_flow(fx, st, 0.0, 0.5, 2)
    call hv_run(fx, st)
    allocate(khq(0:nj), source=0.0) ; allocate(ahq(0:nj), source=0.0)
    do j=0,nj
      select case (icase)
        case (1) ; khq(j) = 0.01 * dxm
        case (2) ; khq(j) = max(100.0, 5.0e3 * abs(sin(deg2rad * fx%G%geoLatBu(fx%G%isc, fx%G%jsc+j-1)))**2)
        case (3) ; ahq(j) = 0.01 * dxm**3
        case (4) ; ahq(j) = dxm**4 / 1.0e6
      end select
    enddo
    if (icase <= 2) then
      call expect_laplacian_uy(fx, st, khq, expu)
    else
      call expect_biharmonic_uy(fx, st, ahq, expu)
    endif
    call cmp_u(error, fx, st, expu, 1, nj, "background viscosity, case "//to_string(icase), 1.0e-8)
    deallocate(khq, ahq)
    call hv_finish(fx, st)
  enddo
end subroutine test_background_forms

!> An anisotropic viscosity adds Kh_aniso (1 - (2 n1 n2)**2) to the viscosity acting on the horizontal tension and
!! Kh_aniso (2 n1 n2)**2 to the viscosity acting on the shearing strain, where n is the direction of anisotropy.
!! Flows with a strain that only depends on y have a shearing strain and a flow that only depends on x has a tension.
subroutine test_anisotropic(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(hv_state), target :: st
  real, allocatable :: expu(:,:)
  real, parameter :: kh = 1.0e4, ka = 1.0e3 ! The isotropic and anisotropic viscosities [m2 s-2]
  real :: dxm, dym, lx, ly, kwy, kwx, n1n2
  integer :: icase, i, j

  do icase=1,5
    select case (icase)
      case (1) ; call hv_setup(fx, st, "hv_aniso1", [character(len=60) :: 'LAPLACIAN = True', 'BIHARMONIC = False', &
                  'KH = 1.0e4', 'ANISOTROPIC_VISCOSITY = True', 'KH_ANISO = 1.0e3', 'ANISO_GRID_DIR = 1.0, 0.0'])
      case (2) ; call hv_setup(fx, st, "hv_aniso2", [character(len=60) :: 'LAPLACIAN = True', 'BIHARMONIC = False', &
                  'KH = 1.0e4', 'ANISOTROPIC_VISCOSITY = True', 'KH_ANISO = 1.0e3', 'ANISO_GRID_DIR = 0.0, 1.0'])
      case (3) ; call hv_setup(fx, st, "hv_aniso3", [character(len=60) :: 'LAPLACIAN = True', 'BIHARMONIC = False', &
                  'KH = 1.0e4', 'ANISOTROPIC_VISCOSITY = True', 'KH_ANISO = 1.0e3', 'ANISO_GRID_DIR = 1.0, 1.0'])
      case (4) ; call hv_setup(fx, st, "hv_aniso4", [character(len=60) :: 'LAPLACIAN = True', 'BIHARMONIC = False', &
                  'KH = 1.0e4', 'ANISOTROPIC_VISCOSITY = True', 'KH_ANISO = 1.0e3', 'ANISO_GRID_DIR = 2.0, 2.0'])
      case (5) ; call hv_setup(fx, st, "hv_aniso5", [character(len=60) :: 'LAPLACIAN = True', 'BIHARMONIC = False', &
                  'KH = 1.0e4', 'ANISOTROPIC_VISCOSITY = True', 'KH_ANISO = 1.0e3', 'ANISO_GRID_DIR = 1.0, 0.0', &
                  'ANISOTROPIC_MODE = 1'])
    end select
    call grid_mks(fx, dxm, dym)
    lx = real(n_i(fx)) * dxm ; ly = real(n_j(fx)) * dym
    kwy = pi / ly ; kwx = 2.0 * pi / lx
    n1n2 = 0.0 ; if ((icase == 3) .or. (icase == 4)) n1n2 = 1.0
    call alloc_u(fx, expu)
    if (icase <= 4) then
      ! Shearing strain of u(y), which is only affected when the anisotropy is at 45 degrees to the grid.
      call set_uy_flow(fx, st, 0.0, 0.5, 1)
      call hv_run(fx, st)
      expu(:,:) = -(kh + ka * n1n2**2) * lam(kwy, dym) * st%um(:,:)
      call cmp_u(error, fx, st, expu, 1, n_j(fx), "anisotropic shearing strain, case "//to_string(icase), 1.0e-8)
    endif
    ! Tension of u(x)
    st%vm(:,:) = 0.0
    do j=fx%G%jsd,fx%G%jed ; do i=fx%G%IsdB,fx%G%IedB ; st%um(i,j) = 0.4 * cos(kwx * x_face(fx, i)) ; enddo ; enddo
    call hv_run(fx, st)
    expu(:,:) = -(kh + ka * (1.0 - n1n2**2)) * lam(kwx, dxm) * st%um(:,:)
    call cmp_u(error, fx, st, expu, 1, n_j(fx), "anisotropic tension, case "//to_string(icase), 1.0e-8)
    call hv_finish(fx, st)
  enddo

  ! The other ways of setting the direction of anisotropy are initialized, with the direction taken as that of the grid
  call hv_setup(fx, st, "hv_aniso6", [character(len=60) :: 'LAPLACIAN = True', 'BIHARMONIC = False', &
                'ANISOTROPIC_VISCOSITY = True', 'KH_ANISO = 1.0e3', 'ANISOTROPIC_MODE = 2'])
  call hv_finish(fx, st)
end subroutine test_anisotropic

!> MEKE viscosities add to the background viscosity (and can be negative), are optionally scaled by the resolution
!! function that also scales the other Laplacian viscosities, and the Laplacian MEKE viscosity is shaped in the
!! vertical by a structure function.
subroutine test_meke_varmix(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(hv_state), target :: st
  real, allocatable :: expu(:,:)
  real :: dxm, dym, lm, kw, rfn, bs
  integer :: icase, k, nj

  do icase=1,6
    select case (icase)
      case (1) ; call hv_setup(fx, st, "hv_meke1", [character(len=60) :: 'LAPLACIAN = True', 'BIHARMONIC = False', &
                                                    'KH = 1.0e4'])
      case (2) ; call hv_setup(fx, st, "hv_meke2", [character(len=60) :: 'LAPLACIAN = True', 'BIHARMONIC = False', &
                                                    'KH = 1.0e4'])
      case (3) ; call hv_setup(fx, st, "hv_meke3", [character(len=60) :: 'LAPLACIAN = True', 'BIHARMONIC = False', &
                                                    'KH = 1.0e4'])
      case (4) ; call hv_setup(fx, st, "hv_meke4", [character(len=60) :: 'LAPLACIAN = True', 'BIHARMONIC = False', &
                                                    'KH = 1.0e4', 'USE_MEKE = True', 'RES_SCALE_MEKE_VISC = True'])
      case (5) ; call hv_setup(fx, st, "hv_meke5", [character(len=60) :: 'LAPLACIAN = True', 'BIHARMONIC = False', &
                                                    'KH = 1.0e4', 'USE_MEKE = True', 'RES_SCALE_MEKE_VISC = True'])
      case (6) ; call hv_setup(fx, st, "hv_meke6", [character(len=60) :: 'LAPLACIAN = False', 'BIHARMONIC = True', &
                                                    'AH = 1.0e13'])
    end select
    call grid_mks(fx, dxm, dym) ; nj = n_j(fx)
    kw = pi / (real(n_j(fx)) * dym) ; lm = lam(kw, dym)
    rfn = 0.4
    allocate(st%MEKE%Ku(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=0.0)
    if (icase == 6) then
      st%MEKE%Ku(:,:) = 0.0
      allocate(st%MEKE%Au(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=5.0e13*fx%US%m_to_L**4*fx%US%T_to_s)
    elseif (icase == 2) then
      st%MEKE%Ku(:,:) = -3.0e3 * fx%US%m_to_L**2 * fx%US%T_to_s
    else
      st%MEKE%Ku(:,:) = 2.0e3 * fx%US%m_to_L**2 * fx%US%T_to_s
    endif
    if (icase >= 3) then
      st%VarMix%use_variable_mixing = .true. ; st%VarMix%Resoln_scaled_Kh = (icase /= 6)
      allocate(st%VarMix%Res_fn_h(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=rfn)
      allocate(st%VarMix%Res_fn_q(fx%G%IsdB:fx%G%IedB,fx%G%JsdB:fx%G%JedB), source=rfn)
    endif
    if (icase == 5) then
      allocate(st%VarMix%BS_struct(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,fx%GV%ke))
      do k=1,fx%GV%ke ; st%VarMix%BS_struct(:,:,k) = 0.5 + 0.1 * real(k) ; enddo
    endif
    call set_uy_flow(fx, st, 0.0, 0.5, 1)
    call hv_run(fx, st)
    call alloc_u(fx, expu)
    select case (icase)
      case (1) ; expu(:,:) = -(1.0e4 + 2.0e3) * lm * st%um(:,:)
      case (2) ; expu(:,:) = -(1.0e4 - 3.0e3) * lm * st%um(:,:)
      case (3) ; expu(:,:) = -(rfn * 1.0e4 + 2.0e3) * lm * st%um(:,:)
      case (4) ; expu(:,:) = -rfn * (1.0e4 + 2.0e3) * lm * st%um(:,:)
      case (6) ; expu(:,:) = -(1.0e13 + 5.0e13) * lm**2 * st%um(:,:)
    end select
    if (icase == 5) then
      do k=1,fx%GV%ke
        bs = 0.5 + 0.1 * real(k)
        expu(:,:) = -rfn * (1.0e4 + 2.0e3 * bs) * lm * st%um(:,:)
        call cmp_u(error, fx, st, expu, 1, nj, "MEKE viscosity with a vertical structure, layer "//to_string(k), &
                   1.0e-8, k1=k, k2=k)
      enddo
    else
      call cmp_u(error, fx, st, expu, 1, nj, "MEKE and resolution function, case "//to_string(icase), 1.0e-8)
    endif
    call hv_finish(fx, st)
  enddo
end subroutine test_meke_varmix

!> With no-slip boundaries a flow along a wall is slowed by the viscosity, at the rate 2 Kh U / dy**2 in the cells at
!! the
!! walls from the strain 2 U / dy across the wall, while with free-slip boundaries there is no force.
subroutine test_noslip(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(hv_state), target :: st
  real, allocatable :: expu(:,:)
  real, parameter :: kh = 1.0e4, u0 = 0.3 ! The viscosity [m2 s-1] and the flow along the walls [m s-1]
  real :: dxm, dym
  integer :: icase, j, nj

  do icase=1,2
    call hv_setup(fx, st, "hv_noslip"//to_string(icase), [character(len=60) :: 'LAPLACIAN = True', &
                  'BIHARMONIC = False', &
                  'KH = 1.0e4', 'NOSLIP = '//merge('True ', 'False', icase==1)])
    call grid_mks(fx, dxm, dym) ; nj = n_j(fx)
    call alloc_u(fx, expu)
    st%vm(:,:) = 0.0 ; st%um(:,:) = 0.0
    do j=fx%G%jsc,fx%G%jec ; st%um(:,j) = u0 ; enddo
    call hv_run(fx, st)
    if (icase == 1) then
      expu(:,fx%G%jsc) = -2.0 * kh * u0 / dym**2
      expu(:,fx%G%jec) = -2.0 * kh * u0 / dym**2
    endif
    call cmp_u(error, fx, st, expu, 1, nj, "boundary friction of "//merge('no-slip  ', 'free-slip', icase==1), &
               1.0e-8, atol=1.0e-18)
    call hv_finish(fx, st)
  enddo
end subroutine test_noslip

!> Viscosity dissipates kinetic energy and the work of the stresses on the strains that is found for the MEKE source is
!! the rate of change of kinetic energy.
subroutine test_dissipation(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(hv_state), target :: st
  real :: tend, work
  integer :: icase

  do icase=1,5
    select case (icase)
      case (1) ; call hv_setup(fx, st, "hv_diss1", [character(len=60) :: 'LAPLACIAN = True', 'BIHARMONIC = False', &
                                                    'KH = 1.0e4'])
      case (2) ; call hv_setup(fx, st, "hv_diss2", [character(len=60) :: 'LAPLACIAN = True', 'BIHARMONIC = False', &
                                                    'SMAGORINSKY_KH = True', 'SMAG_LAP_CONST = 0.15'])
      case (3) ; call hv_setup(fx, st, "hv_diss3", [character(len=60) :: 'LAPLACIAN = True', 'BIHARMONIC = False', &
                                                    'LEITH_KH = True', 'LEITH_LAP_CONST = 1.0'])
      case (4) ; call hv_setup(fx, st, "hv_diss4", [character(len=60) :: 'LAPLACIAN = False', 'BIHARMONIC = True', &
                                                    'AH = 1.0e13'])
      case (5) ; call hv_setup(fx, st, "hv_diss5", [character(len=60) :: 'LAPLACIAN = True', 'BIHARMONIC = True', &
                                                    'KH = 1.0e3', 'SMAGORINSKY_AH = True', 'SMAG_BI_CONST = 0.06'])
    end select
    call alloc_meke_source(fx, st, .false.)
    call set_random_flow(fx, st, .true.)
    call hv_run(fx, st)
    call energy_budget(fx, st, tend, work)
    call check(error, tend < 0.0, .true., more="viscosity removes kinetic energy, case "//to_string(icase))
    call check_real(error, work, tend, thr=1.0e-7*abs(tend), rel=.false., &
                    more="frictional work is the kinetic energy tendency, case "//to_string(icase))
    call hv_finish(fx, st)
  enddo
end subroutine test_dissipation

!> The accelerations and frictional work of the Laplacian and biharmonic viscosities add when neither is limited by
!! the other, and the biharmonic work found for the MEKE source is that of the biharmonic viscosity alone.
subroutine test_superposition(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(hv_state), target :: st
  real, allocatable :: expu(:,:), expv(:,:), src_l(:,:), src_b(:,:)
  real :: scale
  integer :: icase

  call hv_setup(fx, st, "hv_sup1", [character(len=60) :: 'LAPLACIAN = True', 'BIHARMONIC = False', 'KH = 1.0e4'])
  call alloc_meke_source(fx, st, .false.)
  call set_random_flow(fx, st, .true.)
  call hv_run(fx, st)
  call alloc_u(fx, expu) ; call alloc_v(fx, expv)
  expu(:,:) = st%diffu(:,:,2) * fx%US%L_T2_to_m_s2 ; expv(:,:) = st%diffv(:,:,2) * fx%US%L_T2_to_m_s2
  allocate(src_l, mold=st%MEKE%mom_src) ; src_l(:,:) = st%MEKE%mom_src(:,:)
  call hv_finish(fx, st)

  call hv_setup(fx, st, "hv_sup2", [character(len=60) :: 'LAPLACIAN = False', 'BIHARMONIC = True', 'AH = 1.0e13'])
  call alloc_meke_source(fx, st, .true.)
  call set_random_flow(fx, st, .true.)
  call hv_run(fx, st)
  expu(:,:) = expu(:,:) + st%diffu(:,:,2) * fx%US%L_T2_to_m_s2
  expv(:,:) = expv(:,:) + st%diffv(:,:,2) * fx%US%L_T2_to_m_s2
  allocate(src_b, mold=st%MEKE%mom_src) ; src_b(:,:) = st%MEKE%mom_src(:,:)
  call check_real(error, maxval(abs(st%MEKE%mom_src - st%MEKE%mom_src_bh)), 0.0, thr=1.0e-12*maxval(abs(src_b)), &
                  more="the frictional work of a biharmonic viscosity is all biharmonic")
  call hv_finish(fx, st)

  call hv_setup(fx, st, "hv_sup3", [character(len=60) :: 'LAPLACIAN = True', 'BIHARMONIC = True', 'KH = 1.0e4', &
                                    'AH = 1.0e13'])
  call alloc_meke_source(fx, st, .true.)
  call set_random_flow(fx, st, .true.)
  call hv_run(fx, st)
  call cmp_u(error, fx, st, expu, 1, n_j(fx), "sum of Laplacian and biharmonic viscosities", 1.0e-9, k1=2, k2=2)
  call cmp_v(error, fx, st, expv, 1, n_j(fx)-1, "sum of Laplacian and biharmonic viscosities", 1.0e-9, k1=2, k2=2)
  scale = maxval(abs(src_l + src_b))
  call check_real(error, maxval(abs(st%MEKE%mom_src - (src_l + src_b))), 0.0, thr=1.0e-9*scale, &
                  more="the frictional work of the sum of viscosities is the sum")
  call check_real(error, maxval(abs(st%MEKE%mom_src_bh - src_b)), 0.0, thr=1.0e-9*scale, &
                  more="the biharmonic part of the frictional work is that of the biharmonic viscosity alone")
  call hv_finish(fx, st)
end subroutine test_superposition

!> The frictional work that is the MEKE source can be reduced by a function of the Rossby number, which is
!! 1 - 1 / (1 + c Ro**n) for the biharmonic part (Ro = shear / f), in both the old and the newer forms of the
!! expressions.
subroutine test_meke_source(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(hv_state), target :: st
  real, allocatable :: ref(:,:), sh(:)
  real, parameter :: ro_c = 0.5, ro_pow = 2.0 ! The coefficient and power of the Rossby number function [nondim]
  real :: shear_mag, fath, x, roscl, expected, err, scale
  integer :: icase, i, j, nj

  do icase=1,3
    if (icase == 3) then
      call hv_setup(fx, st, "hv_mekesrc3", [character(len=60) :: 'LAPLACIAN = False', 'BIHARMONIC = True', &
                    'AH = 1.0e13', 'HOR_VISC_ANSWER_DATE = 20200101'])
    else
      call hv_setup(fx, st, "hv_mekesrc"//to_string(icase), [character(len=60) :: 'LAPLACIAN = False', &
                    'BIHARMONIC = True', 'AH = 1.0e13'])
    endif
    nj = n_j(fx)
    call alloc_meke_source(fx, st, .true.)
    call set_uy_flow(fx, st, 0.0, 0.5, 2)
    st%MEKE%backscatter_Ro_c = 0.0
    call hv_run(fx, st)
    if (icase == 1) then
      allocate(ref, mold=st%MEKE%mom_src) ; ref(:,:) = st%MEKE%mom_src(:,:)
      call check_real(error, maxval(abs(st%MEKE%mom_src - st%MEKE%mom_src_bh)), 0.0, thr=1.0e-12*maxval(abs(ref)), &
                      more="all of the frictional work is biharmonic without the Rossby number function")
      call check(error, maxval(abs(ref)) > 0.0, .true., more="there is frictional work to scale")
    else
      st%MEKE%backscatter_Ro_c = ro_c ; st%MEKE%backscatter_Ro_pow = ro_pow
      call hv_run(fx, st)
      call uy_strain(fx, st, sh)
      err = 0.0 ; scale = maxval(abs(ref))
      do j=1,nj ; do i=fx%G%isc,fx%G%iec
        shear_mag = sqrt(0.5 * (sh(j)**2 + sh(j-1)**2))
        fath = 0.5 * (abs(f_vertex(fx, j-1)) + abs(f_vertex(fx, j)))
        if (icase == 2) then
          x = ro_c * (shear_mag / fath)**ro_pow
          roscl = x / (1.0 + x)
        else
          roscl = (ro_c * (shear_mag**ro_pow + 1.0e-30)) / (fath**ro_pow + ro_c * (shear_mag**ro_pow + 1.0e-30))
        endif
        expected = (1.0 - roscl) * ref(i,fx%G%jsc+j-1)
        err = max(err, abs(st%MEKE%mom_src(i,fx%G%jsc+j-1) - expected))
        err = max(err, abs(st%MEKE%mom_src_bh(i,fx%G%jsc+j-1) - expected))
      enddo ; enddo
      call check_real(error, err, 0.0, thr=1.0e-8*scale, &
                      more="MEKE source is reduced by the Rossby number function, case "//to_string(icase))
      deallocate(sh)
    endif
    call hv_finish(fx, st)
  enddo
end subroutine test_meke_source

!> Running with the whole column in one k-block or with a different block size, with the land mask off, and with the
!! other forms of the frictional work do not change the results.
subroutine test_variants(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(hv_state), target :: st
  real, allocatable :: refu(:,:,:), refv(:,:,:), ref_src(:,:) ! The results of the first case [L T-2 ~> m s-2]
                                                           ! and [R Z L2 T-3 ~> W m-2]
  character(len=60), parameter :: lines(5) = [character(len=60) :: 'LAPLACIAN = True', 'BIHARMONIC = True', &
      'KH = 1.0e3', 'SMAGORINSKY_KH = True', 'SMAG_LAP_CONST = 0.15']
  character(len=60) :: extra(7)
  real :: scale_u, scale_v ! The largest accelerations of the first case [L T-2 ~> m s-2]
  integer :: icase, i, j, k

  extra(1) = 'HORVISC_NKBLOCK = 1' ; extra(2) = 'HORVISC_NKBLOCK = 0' ; extra(3) = 'HORVISC_NKBLOCK = 2'
  extra(4) = 'USE_LAND_MASK_FOR_HVISC = False' ; extra(5) = 'BETTER_FRICTWORK = True'
  extra(6) = 'FRICTWORK_BUG = True' ; extra(7) = 'DEBUG = True'
  do icase=1,7
    call hv_setup(fx, st, "hv_var"//to_string(icase), [character(len=60) :: lines, extra(icase), &
                  'SMAGORINSKY_AH = True', 'SMAG_BI_CONST = 0.06'])
    call alloc_meke_source(fx, st, .true.)
    call set_random_flow(fx, st, .true.)
    ! The flow and the layer thicknesses differ from layer to layer, so that an error in the index of a layer in
    ! the blocking over layers, or in the thickness weighting, shows up.  The thickness also varies in the plane.
    call hv_set_vel(fx, st)
    do k=1,fx%GV%ke
      st%h(:,:,k) = (h_m * (1.0 + 0.1*real(k))) * fx%GV%m_to_H
      do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
        st%h(i,j,k) = st%h(i,j,k) * (1.0 + 0.2*cos(2.0*pi*x_cell(fx,i)/(real(n_i(fx))*cell_m)) * sin(0.7*real(j)))
      enddo ; enddo
      st%u(:,:,k) = st%u(:,:,k) * (1.0 + 0.3*real(k-1)) ; st%v(:,:,k) = st%v(:,:,k) * (1.0 - 0.15*real(k-1))
      do j=fx%G%jsd,fx%G%jed ; do i=fx%G%IsdB,fx%G%IedB
        st%uh(i,j,k) = st%u(i,j,k) * st%h(min(max(i,fx%G%isd),fx%G%ied),j,k) * fx%G%dy_Cu(i,j)
      enddo ; enddo
      do j=fx%G%JsdB,fx%G%JedB ; do i=fx%G%isd,fx%G%ied
        st%vh(i,j,k) = st%v(i,j,k) * st%h(i,min(max(j,fx%G%jsd),fx%G%jed),k) * fx%G%dx_Cv(i,j)
      enddo ; enddo
    enddo
    call horizontal_viscosity(st%u, st%v, st%h, st%uh, st%vh, st%diffu, st%diffv, st%MEKE, st%VarMix, &
                              fx%G, fx%GV, fx%US, st%CS, st%tv, dt_s*fx%US%s_to_T)
    if (icase == 1) then
      refu = st%diffu ; refv = st%diffv
      allocate(ref_src, mold=st%MEKE%mom_src) ; ref_src(:,:) = st%MEKE%mom_src(:,:)
      scale_u = maxval(abs(refu)) ; scale_v = maxval(abs(refv))
      ! The layers must differ for this to be a check of every layer.
      call check(error, maxval(abs(refu(:,:,fx%GV%ke) - refu(:,:,1))) > 0.1*scale_u, .true., &
                 more="the first and last layers have different accelerations")
    else
      call check_real(error, maxval(abs(st%diffu - refu)), 0.0, thr=1.0e-12*scale_u, &
                      more="zonal acceleration in all layers, variant "//trim(extra(icase)))
      call check_real(error, maxval(abs(st%diffv - refv)), 0.0, thr=1.0e-12*scale_v, &
                      more="meridional acceleration in all layers, variant "//trim(extra(icase)))
      if (icase == 6) then
        ! FRICTWORK_BUG recovers an old weighting of the frictional work by the thicknesses, which gives a different
        ! work when the thickness varies horizontally, as it does here, but the accelerations are the same.
        call check(error, maxval(abs(st%MEKE%mom_src - ref_src)) > 1.0e-4*maxval(abs(ref_src)), .true., &
                   more="frictional work with FRICTWORK_BUG differs when the thickness varies")
      else
        call check_real(error, maxval(abs(st%MEKE%mom_src - ref_src)), 0.0, thr=1.0e-9*maxval(abs(ref_src)), &
                        more="frictional work of variant "//trim(extra(icase)))
      endif
    endif
    call hv_finish(fx, st)
  enddo
end subroutine test_variants

!> Leith+E viscosity, which uses a Leith biharmonic viscosity and a Laplacian antiviscosity (backscatter) of a
!! fraction of its dissipation: it dissipates kinetic energy and the work of the stresses is the energy tendency,
!! and it dissipates less than the same viscosity with no backscatter.
subroutine test_leithy(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(hv_state), target :: st
  real :: tend(3), work(3)
  integer :: icase

  do icase=1,3
    select case (icase)
      case (1) ; call hv_setup(fx, st, "hv_leithy1", [character(len=60) :: 'LAPLACIAN = True', 'BIHARMONIC = True', &
                    'USE_LEITHY = True', 'LEITH_BI_CONST = 1.0', 'LEITHY_CK = 0.0'])
      case (2) ; call hv_setup(fx, st, "hv_leithy2", [character(len=60) :: 'LAPLACIAN = True', 'BIHARMONIC = True', &
                    'USE_LEITHY = True', 'LEITH_BI_CONST = 1.0', 'LEITHY_CK = 1.0'])
      case (3) ; call hv_setup(fx, st, "hv_leithy3", [character(len=60) :: 'LAPLACIAN = True', 'BIHARMONIC = True', &
                    'USE_LEITHY = True', 'LEITH_BI_CONST = 1.0', 'LEITHY_CK = 1.0', &
                    'TAPER_LEITHY = True', 'LEITHY_DEPTH = 150.0', 'LEITHY_WIDTH = 200.0', 'SMOOTH_AH = False'])
    end select
    call alloc_meke_source(fx, st, .false.)
    call set_random_flow(fx, st, .true.)
    call hv_run(fx, st)
    call energy_budget(fx, st, tend(icase), work(icase))
    call hv_finish(fx, st)
  enddo
  call check(error, tend(1) < 0.0, .true., more="Leith+E without backscatter removes kinetic energy")
  call check_real(error, work(1), tend(1), thr=1.0e-7*abs(tend(1)), &
                  more="Leith+E frictional work is the kinetic energy tendency without backscatter")
  call check_real(error, work(2), tend(2), thr=1.0e-7*abs(tend(2)), &
                  more="Leith+E frictional work is the kinetic energy tendency with backscatter")
  call check(error, work(2) > work(1), .true., more="backscatter reduces the dissipation of Leith+E")
  call check(error, abs(work(3) - work(2)) > 1.0e-3*abs(work(2)), .true., &
             more="tapering the Leith+E backscatter with depth changes the work by more than 0.1 percent")
end subroutine test_leithy

!> With a biharmonic Reynolds number the viscosity is the speed times the cube of the grid spacing divided by Re
subroutine test_re_ah(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(hv_state), target :: st
  real, allocatable :: expu(:,:), ahq(:)
  real, parameter :: re = 10.0 ! The biharmonic Reynolds number [nondim]
  real :: dxm, dym
  integer :: j, nj

  call hv_setup(fx, st, "hv_reah", [character(len=60) :: 'LAPLACIAN = False', 'BIHARMONIC = True', 'RE_AH = 10.0'])
  call grid_mks(fx, dxm, dym) ; nj = n_j(fx)
  call set_uy_flow(fx, st, 0.0, 0.5, 1)
  call hv_run(fx, st)
  allocate(ahq(0:nj), source=0.0)
  do j=1,nj-1
    ahq(j) = sqrt(0.125) * abs(st%um(fx%G%isc,fx%G%jsc+j-1) + st%um(fx%G%isc,fx%G%jsc+j)) * dxm**3 / re
  enddo
  call expect_biharmonic_uy(fx, st, ahq, expu)
  call cmp_u(error, fx, st, expu, 1, nj, "biharmonic Reynolds number viscosity", 1.0e-8)
  call hv_finish(fx, st)
end subroutine test_re_ah


!> MEKE backscatter in the equivalent barotropic mode adds the viscosity of the MEKE (which is negative for backscatter)
!! to the stresses unless the biharmonic viscosity reaches a fraction of its stability limit, when the backscatter and
!! the frictional work are shut off.
subroutine test_ebt_backscatter(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(hv_state), target :: st
  real, allocatable :: expu(:,:)
  real, parameter :: kh = 1.0e3, ku = -4.0e2 ! The background and MEKE viscosities [m2 s-1]
  real :: dxm, dym, lx, ly, lmy, lmx, ah, bs
  integer :: icase, i, j

  do icase=1,4
    ah = 1.0e13 ; if (icase == 3) ah = 1.0e16
    call hv_setup(fx, st, "hv_ebt"//to_string(icase), [character(len=60) :: 'LAPLACIAN = True', 'BIHARMONIC = True', &
                  'USE_MEKE = True', 'EY24_EBT_BS = True', 'KH = 1.0e3', 'AH = '//to_string(ah), &
                  'KILL_SWITCH_COEF = 0.5', 'KILL_SWITCH_TIMESCALE = 100.0'])
    call grid_mks(fx, dxm, dym)
    lx = real(n_i(fx)) * dxm ; ly = real(n_j(fx)) * dym
    lmy = lam(pi/ly, dym) ; lmx = lam(2.0*pi/lx, dxm)
    allocate(st%MEKE%Ku(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=ku*fx%US%m_to_L**2*fx%US%T_to_s)
    call alloc_meke_source(fx, st, .false.)
    bs = 1.0
    if (icase == 4) then
      bs = 0.5
      st%VarMix%use_variable_mixing = .false.
      allocate(st%VarMix%BS_struct(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,fx%GV%ke), source=bs)
    endif
    call alloc_u(fx, expu)
    ! Shearing strain, which is only affected by backscatter below the limit
    call set_uy_flow(fx, st, 0.0, 0.5, 1)
    call hv_run(fx, st)
    if (icase /= 3) then
      expu(:,:) = -((kh + bs * ku) * lmy + ah * lmy**2) * st%um(:,:)
      call cmp_u(error, fx, st, expu, 1, n_j(fx), "backscatter of a shearing strain, case "//to_string(icase), 1.0e-8)
    endif
    ! Tension
    st%vm(:,:) = 0.0
    do j=fx%G%jsd,fx%G%jed ; do i=fx%G%IsdB,fx%G%IedB
      st%um(i,j) = 0.4 * cos(2.0*pi*x_face(fx,i)/lx)
    enddo ; enddo
    call hv_run(fx, st)
    if (icase /= 3) then
      expu(:,:) = -((kh + bs * ku) * lmx + ah * lmx**2) * st%um(:,:)
      call cmp_u(error, fx, st, expu, 1, n_j(fx), "backscatter of a tension, case "//to_string(icase), 1.0e-8)
      call check(error, maxval(st%MEKE%mom_src) <= 0.0, .true., more="frictional work below the limit is dissipation")
      call check(error, minval(st%MEKE%mom_src) < 0.0, .true., more="there is frictional work below the limit")
    else
      expu(:,:) = -(kh * lmx + ah * lmx**2) * st%um(:,:)
      call cmp_u(error, fx, st, expu, 2, n_j(fx)-1, "no backscatter above the limit, case 3", 1.0e-8)
      call check_real(error, maxval(abs(st%MEKE%mom_src(:,fx%G%jsc+1:fx%G%jec-1))), 0.0, thr=0.0, &
                      more="no frictional work where the kill switch is on")
    endif
    call hv_finish(fx, st)
  enddo
end subroutine test_ebt_backscatter

!> Thicknesses at the velocity points from the continuity solver change the viscous acceleration as the stress at h
!! points is divided by them: with twice the thickness the tension term is halved, while the shearing strain term that
!! uses the same thickness at the vertices is not changed.  Both forms of the halo update are used.
subroutine test_cont_thick(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(hv_state), target :: st
  real, allocatable :: expu(:,:), hu(:,:,:), hv(:,:,:)
  real, parameter :: kh = 1.0e4 ! The viscosity [m2 s-1]
  real :: dxm, dym, lx, ly
  integer :: icase, i, j

  do icase=1,2
    call hv_setup(fx, st, "hv_cont"//to_string(icase), [character(len=60) :: 'LAPLACIAN = True', 'BIHARMONIC = False', &
                  'KH = 1.0e4', 'USE_CONT_THICKNESS = True', &
                  'USE_CONT_THICKNESS_BUG = '//merge('True ', 'False', icase==1)])
    call grid_mks(fx, dxm, dym)
    lx = real(n_i(fx)) * dxm ; ly = real(n_j(fx)) * dym
    allocate(hu(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,fx%GV%ke), source=2.0*h_m*fx%GV%m_to_H)
    allocate(hv(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,fx%GV%ke), source=2.0*h_m*fx%GV%m_to_H)
    call alloc_u(fx, expu)
    call set_uy_flow(fx, st, 0.0, 0.5, 1)
    call hv_run(fx, st, hu_cont=hu, hv_cont=hv)
    expu(:,:) = -kh * lam(pi/ly, dym) * st%um(:,:)
    call cmp_u(error, fx, st, expu, 1, n_j(fx), "shearing strain with the thicknesses from continuity", 1.0e-8)
    st%vm(:,:) = 0.0
    do j=fx%G%jsd,fx%G%jed ; do i=fx%G%IsdB,fx%G%IedB ; st%um(i,j) = 0.4 * cos(2.0*pi*x_face(fx,i)/lx) ; enddo ; enddo
    call hv_run(fx, st, hu_cont=hu, hv_cont=hv)
    expu(:,:) = -0.5 * kh * lam(2.0*pi/lx, dxm) * st%um(:,:)
    call cmp_u(error, fx, st, expu, 2, n_j(fx)-1, "tension with the thicknesses from continuity", 1.0e-8)
    deallocate(hu, hv)
    call hv_finish(fx, st)
  enddo
end subroutine test_cont_thick

!> The viscous dissipation that is passed to the stochastic backscatter of the kinetic energy is the frictional work
!! of each layer divided by its mass, with the sign changed, times a coefficient.
subroutine test_stochastic(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(hv_state), target :: st
  type(stochastic_CS) :: stoch
  real, parameter :: coef = 0.3 ! The coefficient on the frictional work [nondim]
  real :: err, expected, scale
  integer :: i, j

  call hv_setup(fx, st, "hv_stoch", [character(len=60) :: 'LAPLACIAN = True', 'BIHARMONIC = False', 'KH = 1.0e4'])
  stoch%skeb_use_frict = .true. ; stoch%skeb_frict_coef = coef
  allocate(stoch%skeb_diss(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,fx%GV%ke), source=0.0)
  call alloc_meke_source(fx, st, .false.)
  call set_random_flow(fx, st, .true.)
  call hv_run(fx, st, STOCH=stoch)
  ! The layers are identical, so the frictional work of one layer is a fifth of the total
  err = 0.0 ; scale = 0.0
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    expected = -coef * (st%MEKE%mom_src(i,j) / real(fx%GV%ke)) / (fx%GV%H_to_RZ * st%h(i,j,2))
    err = max(err, abs(stoch%skeb_diss(i,j,2) - expected))
    scale = max(scale, abs(expected))
  enddo ; enddo
  call check_real(error, err * fx%US%L_to_m**2 * fx%US%s_to_T**3, 0.0, &
                  thr=1.0e-8*scale*fx%US%L_to_m**2*fx%US%s_to_T**3, more="stochastic dissipation from the viscous work")
  call check(error, scale > 0.0, .true., more="there is stochastic dissipation to compare")
  call hv_finish(fx, st)
end subroutine test_stochastic

!> The smoothing of the GME fluxes spreads a point value with weights of 1/8 to its four neighbors without changing
!! its total, and with weights that keep the flux away from land points.
subroutine test_smooth_gme(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(hv_state), target :: st
  real, allocatable :: flux_h(:,:), flux_q(:,:)
  real :: total
  integer :: icase, i0, j0, nsmooth

  do icase=1,3
    nsmooth = 1 ; if (icase == 2) nsmooth = 2
    call hv_setup(fx, st, "hv_gme"//to_string(icase), [character(len=60) :: 'LAPLACIAN = True', 'BIHARMONIC = False', &
                  'USE_GME = True', 'GME_NUM_SMOOTHINGS = '//to_string(nsmooth)])
    allocate(flux_h(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=0.0)
    allocate(flux_q(fx%G%IsdB:fx%G%IedB,fx%G%JsdB:fx%G%JedB), source=0.0)
    i0 = fx%G%isc + 2
    j0 = fx%G%jsc + 3 ; if (icase == 3) j0 = fx%G%jsc  ! The southernmost row has the wall next to it
    flux_h(i0,j0) = 1.0 ; flux_q(i0,j0) = 1.0
    if (icase == 3) flux_q(i0,j0) = 0.0
    if (icase == 3) flux_q(i0,j0+1) = 1.0
    call smooth_GME(st%CS, fx%G, GME_flux_h=flux_h)
    call smooth_GME(st%CS, fx%G, GME_flux_q=flux_q)
    total = sum(flux_h(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec))
    call check_real(error, total, 1.0, thr=1.0e-14, more="smoothing keeps the total of the h point flux")
    total = sum(flux_q(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec))
    call check_real(error, total, 1.0, thr=1.0e-14, more="smoothing keeps the total of the q point flux")
    select case (icase)
      case (1)
        call check_real(error, flux_h(i0,j0), 0.5, thr=1.0e-14, more="center weight 1 - 4/8 of the h point flux")
        call check_real(error, flux_h(i0+1,j0), 0.125, thr=1.0e-14, more="neighbor weight 1/8 of the h point flux")
        call check_real(error, flux_h(i0,j0-1), 0.125, thr=1.0e-14, more="meridional neighbor weight 1/8")
        call check_real(error, flux_h(i0+1,j0+1), 0.0, thr=1.0e-14, more="no weight on the diagonal after 1 pass")
        call check_real(error, flux_q(i0,j0), 0.5, thr=1.0e-14, more="center weight 1 - 4/8 of the q point flux")
        call check_real(error, flux_q(i0-1,j0), 0.125, thr=1.0e-14, more="neighbor weight 1/8 of the q point flux")
      case (2)
        call check_real(error, flux_h(i0,j0), 0.3125, thr=1.0e-14, more="center weight after 2 passes: 1/4 + 4/64")
        call check_real(error, flux_h(i0+1,j0+1), 0.03125, thr=1.0e-14, more="diagonal weight after 2 passes: 2/64")
        call check_real(error, flux_h(i0,j0+2), 0.015625, thr=1.0e-14, more="two cells away after 2 passes: 1/64")
        call check_real(error, flux_q(i0,j0), 0.3125, thr=1.0e-14, more="q point center weight after 2 passes")
      case (3)
        call check_real(error, flux_h(i0,j0), 0.625, thr=1.0e-14, more="center weight 1 - 3/8 next to a wall")
        call check_real(error, flux_h(i0,j0-1), 0.0, thr=1.0e-14, more="no flux into the land beyond the wall")
        call check_real(error, flux_h(i0,j0+1), 0.125, thr=1.0e-14, more="flux away from the wall")
    end select
    deallocate(flux_h, flux_q)
    call hv_finish(fx, st)
  enddo
end subroutine test_smooth_gme

end module MOM_hor_visc_tests
