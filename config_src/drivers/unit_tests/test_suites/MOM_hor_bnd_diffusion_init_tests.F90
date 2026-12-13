! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the initialization and the driver of the near-boundary horizontal diffusion of tracers, which
!! applies the layer fluxes that are tested in MOM_hor_bnd_diffusion_tests to every pair of columns of the
!! model grid.
!!
!! The tests use the shared grid of the test fixture (a flat 4 x 3 x 5 Cartesian grid), columns of five layers
!! of 100 m, a tracer registry with tracers that vary only horizontally, and a boundary layer depth that is
!! uniform or that varies in the zonal direction.  The vertical reconstruction represents such tracers
!! exactly, so the new tracer in a layer is that of an explicit diffusion step,
!! phi_i + r f (phi_{i-1} - 2 phi_i + phi_{i+1}), with r = Coef / area, in which the fraction f of the
!! layer that is within the boundary layer is the weight of the flux.  Fluxes through the coasts of the
!! domain are zero.  Inputs are set in MKS units and results are compared in MKS units, so that running the
!! suite with dimensional rescaling tests dimensional consistency.
module MOM_hor_bnd_diffusion_init_tests

use MOM_diabatic_driver, only : diabatic_CS
use MOM_CVMix_KPP, only : KPP_CS
use MOM_hor_bnd_diffusion, only : hor_bnd_diffusion, hor_bnd_diffusion_init, hor_bnd_diffusion_end, hbd_CS
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, check_real_array
use MOM_tracer_registry, only : tracer_registry_type, tracer_registry_init, register_tracer, tracer_registry_end
use MOM_variables, only : vertvisc_type
use testdrive, only : error_type, new_unittest, unittest_type, to_string

implicit none ; private

public :: collect_tests
! These are shared with the tests of the diagnostics in MOM_hor_bnd_diffusion_diags_tests.
public :: hbd_state, setup_state, set_coefficients, expected_tracer, layer_weights, end_state

!> The model state for a test of the horizontal boundary diffusion
type :: hbd_state
  type(hbd_CS), pointer :: CS => NULL()             !< The horizontal boundary diffusion control structure
  type(diabatic_CS), pointer :: diabatic => NULL()  !< A diabatic control structure with a KPP module
  type(KPP_CS), pointer :: KPP => NULL()            !< A KPP control structure, with no content
  type(tracer_registry_type), pointer :: Reg => NULL() !< The tracer registry
  type(vertvisc_type) :: visc                       !< The viscosity structure that holds the boundary layer depth
  real, allocatable :: h(:,:,:)       !< Layer thicknesses [H ~> m or kg m-2]
  real, allocatable :: hML(:,:)       !< Boundary layer depth [H ~> m or kg m-2]
  real, allocatable :: tr1(:,:,:)     !< The first tracer [conc]
  real, allocatable :: tr2(:,:,:)     !< The second tracer [conc]
  real, allocatable :: Coef_x(:,:,:)  !< dt * Kh * dy / dx at u-points [L2 ~> m2]
  real, allocatable :: Coef_y(:,:,:)  !< dt * Kh * dx / dy at v-points [L2 ~> m2]
  real, allocatable :: mask_Cu(:,:)   !< The saved mask at u-points [nondim]
  real, allocatable :: mask_Cv(:,:)   !< The saved mask at v-points [nondim]
end type hbd_state

real, parameter :: dz_m = 100.0 !< The thickness of each layer [m]

contains

!> Collect the tests of the near-boundary horizontal diffusion initialization and driver
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("init with USE_HORIZONTAL_BOUNDARY_DIFFUSION false", test_init_unused), &
    new_unittest("init with default parameters", test_init_defaults), &
    new_unittest("init reads every parameter", test_init_overrides), &
    new_unittest("uniform tracer is not changed", test_uniform_tracer), &
    new_unittest("explicit diffusion in a uniform boundary layer", test_uniform_boundary_layer), &
    new_unittest("boundary layer depths that vary in the zonal direction", test_varying_boundary_layer), &
    new_unittest("flux limiters", test_flux_limiters), &
    new_unittest("HBD grid, conservation and monotonicity", test_grid_and_conservation) ]
end subroutine collect_tests

!> Initialize the module with a KPP control structure as the boundary layer scheme, and set up the tracers and
!! the boundary layer depths.  The tracers are tr1 = P(i) + Q(j) with P = (1, 3, 2, 6) and Q = (0, 0.5, 2), and
!! tr2 = 3 tr1 + 5, and the boundary layer depth is hbl everywhere.
subroutine setup_state(fx, st, used, hbl)
  type(test_fixture_type), target, intent(inout) :: fx   !< The model setup, with the parameters of the test
  type(hbd_state), target,         intent(inout) :: st   !< The state to set up
  logical,                         intent(out)   :: used !< True if the module is used
  real,                            intent(in)    :: hbl  !< The boundary layer depth [m]
  real, parameter :: P(4) = [1.0, 3.0, 2.0, 6.0]  ! The zonal profile of the tracer [conc]
  real, parameter :: Q(3) = [0.0, 0.5, 2.0]       ! The meridional profile of the tracer [conc]
  integer :: i, j, ip, jq, nz

  nz = fx%GV%ke
  allocate(st%diabatic) ; allocate(st%KPP)
  st%diabatic%KPP_CSp => st%KPP
  used = hor_bnd_diffusion_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, st%diabatic, st%CS)

  allocate(st%h(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, nz), source=dz_m * fx%GV%m_to_H)
  allocate(st%hML(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=hbl * fx%GV%m_to_H)
  allocate(st%tr1(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, nz), source=0.0)
  allocate(st%tr2(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, nz), source=0.0)
  allocate(st%Coef_x(fx%G%IsdB:fx%G%IedB, fx%G%jsd:fx%G%jed, nz+1), source=0.0)
  allocate(st%Coef_y(fx%G%isd:fx%G%ied, fx%G%JsdB:fx%G%JedB, nz+1), source=0.0)
  do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    ip = min(max(i - fx%G%isc + 1, 1), 4) ; jq = min(max(j - fx%G%jsc + 1, 1), 3)
    st%tr1(i,j,:) = P(ip) + Q(jq)
    st%tr2(i,j,:) = 3.0 * st%tr1(i,j,:) + 5.0
  enddo ; enddo
  st%visc%h_ML => st%hML

  ! Make the edges of the computational domain coasts, with very different tracer values in the halos, so that
  ! any flux through the faces at the edges would be seen.  The masks are restored by end_state.
  allocate(st%mask_Cu, source=fx%G%mask2dCu) ; allocate(st%mask_Cv, source=fx%G%mask2dCv)
  fx%G%mask2dCu(fx%G%isc-1,:) = 0.0 ; fx%G%mask2dCu(fx%G%iec,:) = 0.0
  fx%G%mask2dCv(:,fx%G%jsc-1) = 0.0 ; fx%G%mask2dCv(:,fx%G%jec) = 0.0
  st%tr1(fx%G%isd:fx%G%isc-1,:,:) = 100.0 ; st%tr1(fx%G%iec+1:fx%G%ied,:,:) = 100.0
  st%tr1(:,fx%G%jsd:fx%G%jsc-1,:) = 100.0 ; st%tr1(:,fx%G%jec+1:fx%G%jed,:) = 100.0
  st%tr2(fx%G%isd:fx%G%isc-1,:,:) = 100.0 ; st%tr2(fx%G%iec+1:fx%G%ied,:,:) = 100.0
  st%tr2(:,fx%G%jsd:fx%G%jsc-1,:) = 100.0 ; st%tr2(:,fx%G%jec+1:fx%G%jed,:) = 100.0

  call tracer_registry_init(fx%PF, st%Reg)
  call register_tracer(st%tr1, st%Reg, fx%PF, fx%G%HI, fx%GV, name='tr1', longname='A first tracer', units='conc')
  call register_tracer(st%tr2, st%Reg, fx%PF, fx%G%HI, fx%GV, name='tr2', longname='A second tracer', units='conc')
end subroutine setup_state

!> Set the diffusive coefficients so that explicit diffusion has dimensionless diffusivities rx and ry in
!! the zonal and meridional directions, which are Kh dt / dx^2 and Kh dt / dy^2.
subroutine set_coefficients(fx, st, rx, ry)
  type(test_fixture_type), intent(in)    :: fx !< The model setup
  type(hbd_state),         intent(inout) :: st !< The state to set
  real,                    intent(in)    :: rx !< The zonal diffusion number [nondim]
  real,                    intent(in)    :: ry !< The meridional diffusion number [nondim]
  integer :: i, j

  do j=fx%G%jsd,fx%G%jed ; do i=fx%G%IsdB,fx%G%IedB
    st%Coef_x(i,j,:) = rx * fx%G%areaT(min(max(i, fx%G%isd), fx%G%ied), j)
  enddo ; enddo
  do j=fx%G%JsdB,fx%G%JedB ; do i=fx%G%isd,fx%G%ied
    st%Coef_y(i,j,:) = ry * fx%G%areaT(i, min(max(j, fx%G%jsd), fx%G%jed))
  enddo ; enddo
end subroutine set_coefficients

!> The new tracer concentration after one step of explicit diffusion with weights that vary with the
!! face and layer.  Faces at the coast have no flux.
subroutine expected_tracer(fx, t0, wx, wy, rx, ry, t_new)
  type(test_fixture_type), intent(in)  :: fx      !< The model setup
  real,                    intent(in)  :: t0(fx%G%isd:,fx%G%jsd:,:) !< The initial tracer [conc]
  real,                    intent(in)  :: wx(fx%G%isc-1:,:) !< The weight of the flux at each u-point and
                                                  !! layer, where wx(isc-1,:) and wx(iec,:) are coasts [nondim]
  real,                    intent(in)  :: wy(:)   !< The weight of the flux in each layer at the v-points [nondim]
  real,                    intent(in)  :: rx      !< The zonal diffusion number [nondim]
  real,                    intent(in)  :: ry      !< The meridional diffusion number [nondim]
  real,                    intent(out) :: t_new(fx%G%isd:,fx%G%jsd:,:) !< The new tracer [conc]
  integer :: i, j, k
  real :: dxm, dxp, dym, dyp ! The changes in concentration to the neighboring cells, or zero at a coast [conc]

  t_new(:,:,:) = t0(:,:,:)
  do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    dxm = 0.0 ; dxp = 0.0 ; dym = 0.0 ; dyp = 0.0
    if (i > fx%G%isc) dxm = wx(i-1,k) * (t0(i-1,j,k) - t0(i,j,k))
    if (i < fx%G%iec) dxp = wx(i,k) * (t0(i+1,j,k) - t0(i,j,k))
    if (j > fx%G%jsc) dym = wy(k) * (t0(i,j-1,k) - t0(i,j,k))
    if (j < fx%G%jec) dyp = wy(k) * (t0(i,j+1,k) - t0(i,j,k))
    t_new(i,j,k) = t0(i,j,k) + (rx * (dxm + dxp) + ry * (dym + dyp))
  enddo ; enddo ; enddo
end subroutine expected_tracer

!> The weight of the diffusive flux in each of five layers of 100 m for a boundary layer of depth hbl: the
!! fraction of the layer that is within the boundary layer, which is zero if the center of the layer is below it
subroutine layer_weights(hbl, w)
  real, intent(in)  :: hbl  !< The depth of the boundary layer [m]
  real, intent(out) :: w(5) !< The weight of the flux in each layer [nondim]
  integer :: k

  do k=1,5
    w(k) = min(max((hbl - (dz_m * real(k-1))) / dz_m, 0.0), 1.0)
    if ((dz_m * (real(k) - 0.5)) > hbl) w(k) = 0.0
  enddo
end subroutine layer_weights

!> Check that the module reports that it is not used, and has no control structure, by default
subroutine test_init_unused(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(hbd_state), target :: st
  logical :: used

  call test_fixture_init(fx, "hbd_unused")
  allocate(st%diabatic) ; allocate(st%KPP) ; st%diabatic%KPP_CSp => st%KPP
  used = hor_bnd_diffusion_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, st%diabatic, st%CS)
  call check(error, used, .false., more="the module is off by default")
  call check(error, .not.associated(st%CS), more="no control structure when the module is off")
  call test_fixture_end(fx)
end subroutine test_init_unused

!> Check the defaults of the parameters and the sizes of the arrays of the HBD grid
subroutine test_init_defaults(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(hbd_state), target :: st
  logical :: used

  call test_fixture_init(fx, "hbd_defaults", [character(len=60) :: 'USE_HORIZONTAL_BOUNDARY_DIFFUSION = True'])
  call setup_state(fx, st, used, 200.0)
  call check(error, used, .true., more="the module is on")
  call check(error, associated(st%CS), more="control structure is allocated")
  call check(error, st%CS%linear, .false., more="default HBD_LINEAR_TRANSITION")
  call check(error, st%CS%limiter, .true., more="default APPLY_LIMITER")
  call check(error, st%CS%limiter_remap, .false., more="default APPLY_LIMITER_REMAP")
  call check(error, st%CS%debug, .false., more="default HBD_DEBUG")
  call check(error, st%CS%hbd_nk, 2 + 2*fx%GV%ke, more="the HBD grid has up to two layers per native layer plus two")
  call check(error, st%CS%deg, 1, more="the default remapping scheme is PLM")
  call check(error, st%CS%remap_CS%boundary_extrapolation, .false., more="default HBD_BOUNDARY_EXTRAP")
  call check(error, st%CS%remap_CS%om4_remap_via_sub_cells, .true., more="default HBD_REMAPPING_USE_OM4_SUBCELLS")
  call check_real(error, st%CS%H_subroundoff, fx%GV%H_subroundoff, thr=0.0, more="H_subroundoff from the grid")
  call check(error, size(st%CS%hbd_grd_u, 3), st%CS%hbd_nk, more="HBD grid at u-points has hbd_nk levels")
  call check(error, size(st%CS%hbd_grd_v, 3), st%CS%hbd_nk, more="HBD grid at v-points has hbd_nk levels")
  call check(error, size(st%CS%hbd_u_kmax, 1), size(fx%G%mask2dCu, 1), more="u-point kmax array size")
  call check(error, maxval(st%CS%hbd_u_kmax), 0, more="the HBD grid is empty until the driver is called")
  call end_state(fx, st)
  call test_fixture_end(fx)
end subroutine test_init_defaults

!> Check that every parameter is read
subroutine test_init_overrides(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(hbd_state), target :: st
  logical :: used

  call test_fixture_init(fx, "hbd_overrides", [character(len=60) :: &
      'USE_HORIZONTAL_BOUNDARY_DIFFUSION = True', 'HBD_LINEAR_TRANSITION = True', 'APPLY_LIMITER = False', &
      'APPLY_LIMITER_REMAP = True', 'HBD_BOUNDARY_EXTRAP = True', 'HBD_REMAPPING_SCHEME = "PPM_H4"', &
      'HBD_REMAPPING_USE_OM4_SUBCELLS = False', 'HBD_DEBUG = True'])
  call setup_state(fx, st, used, 200.0)
  call check(error, st%CS%linear, .true., more="HBD_LINEAR_TRANSITION")
  call check(error, st%CS%limiter, .false., more="APPLY_LIMITER")
  call check(error, st%CS%limiter_remap, .true., more="APPLY_LIMITER_REMAP")
  call check(error, st%CS%debug, .true., more="HBD_DEBUG")
  call check(error, st%CS%deg, 2, more="PPM_H4 remapping has a polynomial of degree 2")
  call check(error, st%CS%remap_CS%boundary_extrapolation, .true., more="HBD_BOUNDARY_EXTRAP")
  call check(error, st%CS%remap_CS%om4_remap_via_sub_cells, .false., more="HBD_REMAPPING_USE_OM4_SUBCELLS")
  call end_state(fx, st)
  call test_fixture_end(fx)
end subroutine test_init_overrides

!> Check that diffusing a tracer that is uniform leaves it unchanged
subroutine test_uniform_tracer(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(hbd_state), target :: st
  real, allocatable :: t0(:,:,:)
  logical :: used
  integer :: i, j, k

  call test_fixture_init(fx, "hbd_uniform", [character(len=60) :: 'USE_HORIZONTAL_BOUNDARY_DIFFUSION = True'])
  call setup_state(fx, st, used, 260.0)
  call set_coefficients(fx, st, 0.3, 0.2)
  st%tr1(:,:,:) = 4.0 ; st%tr2(:,:,:) = -2.5
  call hor_bnd_diffusion(fx%G, fx%GV, fx%US, st%h, st%Coef_x, st%Coef_y, 1.0 * fx%US%s_to_T, st%Reg, st%visc, st%CS)
  do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real(error, st%tr1(i,j,k), 4.0, thr=1e-12, rel=.true., more="uniform tracer 1 is not changed")
    call check_real(error, st%tr2(i,j,k), -2.5, thr=1e-12, rel=.true., more="uniform tracer 2 is not changed")
  enddo ; enddo ; enddo
  call end_state(fx, st)
  call test_fixture_end(fx)
end subroutine test_uniform_tracer

!> Check the diffusion of tracers in a uniform boundary layer against explicit diffusion, with no limiter
subroutine test_uniform_boundary_layer(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(hbd_state), target :: st
  real, allocatable :: t1_0(:,:,:), t1_exp(:,:,:), t2_exp(:,:,:)
  real :: w(5), wx(0:4,5), wy(5), rx, ry
  character(len=40) :: label
  logical :: used
  integer :: ic, i, j, k
  real, parameter :: hbls(3) = [260.0, 250.0, 240.0] ! The boundary layer depths of the cases [m]

  do ic=1,3
    write(label, '("hbd_uniform_bl_",i0)') ic
    call test_fixture_init(fx, trim(label), [character(len=60) :: 'USE_HORIZONTAL_BOUNDARY_DIFFUSION = True', &
                                             'APPLY_LIMITER = False'])
    call setup_state(fx, st, used, hbls(ic))
    rx = 0.1 ; ry = 0.15
    call set_coefficients(fx, st, rx, ry)
    allocate(t1_0, source=st%tr1) ; allocate(t1_exp, mold=t1_0) ; allocate(t2_exp, mold=t1_0)
    call layer_weights(hbls(ic), w)
    do k=1,5 ; wx(:,k) = w(k) ; enddo
    wx(0,:) = 0.0 ; wx(4,:) = 0.0
    wy(:) = w(:)
    call expected_tracer(fx, t1_0, wx, wy, rx, ry, t1_exp)
    call expected_tracer(fx, 3.0*t1_0 + 5.0, wx, wy, rx, ry, t2_exp)
    call hor_bnd_diffusion(fx%G, fx%GV, fx%US, st%h, st%Coef_x, st%Coef_y, 1.0 * fx%US%s_to_T, st%Reg, st%visc, st%CS)
    do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      call check_real(error, st%tr1(i,j,k), t1_exp(i,j,k), thr=1e-9, rel=.true., &
                      more="tracer 1, "//trim(label)//", layer "//to_string(k)//" at i="// &
                      to_string(i)//" j="//to_string(j))
      call check_real(error, st%tr2(i,j,k), t2_exp(i,j,k), thr=1e-9, rel=.true., &
                      more="tracer 2, "//trim(label)//", layer "//to_string(k)//" at i="// &
                      to_string(i)//" j="//to_string(j))
    enddo ; enddo ; enddo
    deallocate(t1_0, t1_exp, t2_exp)
    call end_state(fx, st)
    call test_fixture_end(fx)
  enddo
end subroutine test_uniform_boundary_layer

!> Release the memory of a state
subroutine end_state(fx, st)
  type(test_fixture_type), intent(in)    :: fx !< The model setup
  type(hbd_state),         intent(inout) :: st !< The state to release

  fx%G%mask2dCu(:,:) = st%mask_Cu(:,:) ; fx%G%mask2dCv(:,:) = st%mask_Cv(:,:)
  call hor_bnd_diffusion_end(st%CS)
  call tracer_registry_end(st%Reg)
  deallocate(st%h, st%hML, st%tr1, st%tr2, st%Coef_x, st%Coef_y, st%diabatic, st%KPP, st%mask_Cu, st%mask_Cv)
end subroutine end_state

!> Check the diffusion in boundary layers that are 100 m deep in the two western columns and 300 m deep in the
!! two eastern columns, with and without a linear transition to zero flux at the base of the boundary layer.
!! Without it, the flux at a pair of columns is applied in the layers above the shallower boundary layer, and
!! with it the flux is tapered over the layers between the depths of the two boundary layers.
subroutine test_varying_boundary_layer(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(hbd_state), target :: st
  real, allocatable :: t1_0(:,:,:), t1_exp(:,:,:)
  real :: w(5), wx(0:4,5), rx, ry, hb(4) ! Weights and diffusion numbers [nondim] and boundary layer depths [m]
  logical :: used
  integer :: ic, i, j, k, I_u
  character(len=40) :: label

  hb(:) = [100.0, 100.0, 300.0, 300.0]
  do ic=1,2
    write(label, '("hbd_varying_bl_",i0)') ic
    call test_fixture_init(fx, trim(label), [character(len=60) :: 'USE_HORIZONTAL_BOUNDARY_DIFFUSION = True', &
                           'APPLY_LIMITER = False', &
                           merge('HBD_LINEAR_TRANSITION = True ', 'HBD_LINEAR_TRANSITION = False', ic==2)])
    call setup_state(fx, st, used, 100.0)
    do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
      st%hML(i,j) = hb(min(max(i - fx%G%isc + 1, 1), 4)) * fx%GV%m_to_H
    enddo ; enddo
    rx = 0.1 ; ry = 0.15
    call set_coefficients(fx, st, rx, ry)
    allocate(t1_0, source=st%tr1) ; allocate(t1_exp, mold=t1_0)
    wx(:,:) = 0.0
    do I_u=1,3
      ! Without the transition, the flux is in the layers above the shallower boundary layer
      call layer_weights(min(hb(I_u), hb(I_u+1)), w)
      wx(I_u,:) = w(:)
    enddo
    if (ic == 2) wx(2,:) = [1.0, 0.75, 0.25, 0.0, 0.0]
    call expected_varying(fx, t1_0, wx, rx, ry, hb, t1_exp)
    call hor_bnd_diffusion(fx%G, fx%GV, fx%US, st%h, st%Coef_x, st%Coef_y, 1.0 * fx%US%s_to_T, st%Reg, st%visc, st%CS)
    do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      call check_real(error, st%tr1(i,j,k), t1_exp(i,j,k), thr=1e-9, rel=.true., &
                      more="tracer, "//trim(label)//", layer "//to_string(k)//" at i="//to_string(i)// &
                      " j="//to_string(j))
    enddo ; enddo ; enddo
    ! The HBD grid has layers with the interfaces of the columns and the deepest boundary layer
    call check(error, st%CS%hbd_u_kmax(fx%G%isc,fx%G%jsc), 1, more="HBD grid between 100 m boundary layers")
    call check(error, st%CS%hbd_u_kmax(fx%G%isc+1,fx%G%jsc), 3, more="HBD grid between 100 and 300 m boundary layers")
    call check_real(error, sum(st%CS%hbd_grd_u(fx%G%isc+1,fx%G%jsc,:)) * fx%GV%H_to_m, 300.0, thr=1e-9, rel=.true., &
                    more="HBD grid extends to the deepest boundary layer")
    deallocate(t1_0, t1_exp)
    call end_state(fx, st)
    call test_fixture_end(fx)
  enddo
end subroutine test_varying_boundary_layer

!> The new tracer concentration after one step of explicit diffusion when the weights of the zonal flux are
!! given at each u-point and layer, and the weights of the meridional flux are those of the boundary layer that
!! is the shallower of the two columns' (the same in both columns of a meridional pair)
subroutine expected_varying(fx, t0, wx, rx, ry, hb, t_new)
  type(test_fixture_type), intent(in)  :: fx      !< The model setup
  real,                    intent(in)  :: t0(fx%G%isd:,fx%G%jsd:,:) !< The initial tracer [conc]
  real,                    intent(in)  :: wx(0:,:) !< The weight of the zonal flux at each u-point and layer [nondim]
  real,                    intent(in)  :: rx      !< The zonal diffusion number [nondim]
  real,                    intent(in)  :: ry      !< The meridional diffusion number [nondim]
  real,                    intent(in)  :: hb(4)   !< The boundary layer depth of each column of the domain [m]
  real,                    intent(out) :: t_new(fx%G%isd:,fx%G%jsd:,:) !< The new tracer [conc]
  real :: wcol(5), dxm, dxp, dym, dyp
  integer :: i, j, k, ii

  t_new(:,:,:) = t0(:,:,:)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    ii = i - fx%G%isc + 1
    call layer_weights(hb(ii), wcol)
    do k=1,fx%GV%ke
      dxm = 0.0 ; dxp = 0.0 ; dym = 0.0 ; dyp = 0.0
      if (ii > 1) dxm = wx(ii-1,k) * (t0(i-1,j,k) - t0(i,j,k))
      if (ii < 4) dxp = wx(ii,k) * (t0(i+1,j,k) - t0(i,j,k))
      if (j > fx%G%jsc) dym = wcol(k) * (t0(i,j-1,k) - t0(i,j,k))
      if (j < fx%G%jec) dyp = wcol(k) * (t0(i,j+1,k) - t0(i,j,k))
      t_new(i,j,k) = t0(i,j,k) + (rx * (dxm + dxp) + ry * (dym + dyp))
    enddo
  enddo ; enddo
end subroutine expected_varying

!> Check the flux limiters on the native grid and on the grid of the boundary layer, which limit the flux
!! in a layer to a fraction 0.2 of the difference in the tracer content of the two cells.  The effective
!! diffusion number in each layer is the smaller of rx w and 0.2 for the native limiter, or w min(rx, 0.2)
!! for the limiter on the HBD grid, in which the limit applies to the part of the layer in the boundary layer.
subroutine test_flux_limiters(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(hbd_state), target :: st
  real, allocatable :: t1_0(:,:,:), t1_exp(:,:,:), t1_unlimited(:,:,:)
  real :: w(5), wx(0:4,5), wy(5), rx, ry, diff
  logical :: used
  integer :: ic, i, j, k
  character(len=40) :: label

  rx = 0.36 ; ry = 0.25
  do ic=1,2
    write(label, '("hbd_limiter_",i0)') ic
    call test_fixture_init(fx, trim(label), [character(len=60) :: 'USE_HORIZONTAL_BOUNDARY_DIFFUSION = True', &
                           merge('APPLY_LIMITER_REMAP = True ', 'APPLY_LIMITER_REMAP = False', ic==2)])
    call setup_state(fx, st, used, 250.0)
    call set_coefficients(fx, st, rx, ry)
    allocate(t1_0, source=st%tr1) ; allocate(t1_exp, mold=t1_0) ; allocate(t1_unlimited, mold=t1_0)
    call layer_weights(250.0, w)  ! 1, 1, 0.5, 0, 0
    wx(:,:) = 0.0
    do k=1,5 ; wx(1:3,k) = w(k) ; enddo
    wy(:) = w(:)
    call expected_tracer(fx, t1_0, wx, wy, rx, ry, t1_unlimited)
    ! The weights that include the limiters, which are divided by the diffusion numbers
    do k=1,5
      if (ic == 1) then
        wx(1:3,k) = min(rx * w(k), 0.2) / rx ; wy(k) = min(ry * w(k), 0.2) / ry
      else
        wx(1:3,k) = (w(k) * min(rx, 0.2)) / rx ; wy(k) = (w(k) * min(ry, 0.2)) / ry
      endif
    enddo
    ! Layers are limited by the factor of 0.2, which is binding for the layers with weights of 1
    call expected_tracer(fx, t1_0, wx, wy, rx, ry, t1_exp)
    diff = maxval(abs(t1_exp - t1_unlimited))
    call check(error, diff > 0.05, more="the limiter changes the result in "//trim(label))
    call hor_bnd_diffusion(fx%G, fx%GV, fx%US, st%h, st%Coef_x, st%Coef_y, 1.0 * fx%US%s_to_T, st%Reg, st%visc, st%CS)
    do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      call check_real(error, st%tr1(i,j,k), t1_exp(i,j,k), thr=1e-9, rel=.true., &
                      more="limited tracer, "//trim(label)//", layer "//to_string(k)//" at i="//to_string(i)// &
                      " j="//to_string(j))
    enddo ; enddo ; enddo
    deallocate(t1_0, t1_exp, t1_unlimited)
    call end_state(fx, st)
    call test_fixture_end(fx)
  enddo
end subroutine test_flux_limiters

!> Check the HBD grid, that the tracer content of each layer is conserved, that layers below the boundary layer
!! are not changed, and that the limiter prevents new extrema while diffusion without it does not.
subroutine test_grid_and_conservation(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(hbd_state), target :: st
  real, allocatable :: t1_0(:,:,:), t2_0(:,:,:)
  real :: c0, c1, tmin, tmax ! Tracer contents [conc m2 m] and extreme concentrations [conc]
  logical :: used
  integer :: ic, i, j, k
  character(len=40) :: label

  do ic=1,2
    write(label, '("hbd_conserve_",i0)') ic
    call test_fixture_init(fx, trim(label), [character(len=60) :: 'USE_HORIZONTAL_BOUNDARY_DIFFUSION = True', &
                           'HBD_DEBUG = True', merge('APPLY_LIMITER = True ', 'APPLY_LIMITER = False', ic==1)])
    call setup_state(fx, st, used, 250.0)
    call set_coefficients(fx, st, 1.2, 1.2)
    allocate(t1_0, source=st%tr1) ; allocate(t2_0, source=st%tr2)
    call hor_bnd_diffusion(fx%G, fx%GV, fx%US, st%h, st%Coef_x, st%Coef_y, 1.0 * fx%US%s_to_T, st%Reg, st%visc, st%CS)

    ! The HBD grid of the boundary layer of 250 m and layers of 100 m has layers of 100, 100 and 50 m
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec-1
      call check(error, st%CS%hbd_u_kmax(i,j), 3, more="HBD grid layers at u-point "//to_string(i)//","//to_string(j))
      call check_real(error, st%CS%hbd_grd_u(i,j,3) * fx%GV%H_to_m, 50.0, thr=1e-9, rel=.true., &
                      more="HBD grid ends at the boundary layer")
    enddo ; enddo
    do j=fx%G%jsc,fx%G%jec-1 ; do i=fx%G%isc,fx%G%iec
      call check(error, st%CS%hbd_v_kmax(i,j), 3, more="HBD grid layers at v-point "//to_string(i)//","//to_string(j))
    enddo ; enddo
    call check(error, st%CS%hbd_u_kmax(fx%G%isc-1,fx%G%jsc), 0, more="no HBD grid at a coast")
    call check(error, st%CS%hbd_v_kmax(fx%G%isc,fx%G%jec), 0, more="no HBD grid at a coast in y")

    do k=1,fx%GV%ke
      c0 = sum(t1_0(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,k))
      c1 = sum(st%tr1(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,k))
      call check_real(error, c1, c0, thr=1e-12, rel=.true., more="tracer 1 content of layer "//to_string(k)// &
                      " is conserved in "//trim(label))
      c0 = sum(t2_0(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,k))
      c1 = sum(st%tr2(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,k))
      call check_real(error, c1, c0, thr=1e-12, rel=.true., more="tracer 2 content of layer "//to_string(k)// &
                      " is conserved in "//trim(label))
    enddo
    ! Layers with centers below the boundary layer are not changed
    do k=4,5
      call check_real_array(error, reshape(st%tr1(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,k), [12]), &
                            reshape(t1_0(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,k), [12]), thr=0.0, &
                            more="layer "//to_string(k)//" is below the boundary layer in "//trim(label))
    enddo
    tmin = minval(t1_0(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,1))
    tmax = maxval(t1_0(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,1))
    if (ic == 1) then
      call check(error, minval(st%tr1(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,1)) >= tmin - 1e-12, &
                 more="the limiter prevents a new minimum")
      call check(error, maxval(st%tr1(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,1)) <= tmax + 1e-12, &
                 more="the limiter prevents a new maximum")
    else
      call check(error, minval(st%tr1(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,1)) < tmin - 1e-3, &
                 more="a large diffusion number without the limiter makes a new minimum")
    endif
    deallocate(t1_0, t2_0)
    call end_state(fx, st)
    call test_fixture_end(fx)
  enddo
end subroutine test_grid_and_conservation

end module MOM_hor_bnd_diffusion_init_tests
