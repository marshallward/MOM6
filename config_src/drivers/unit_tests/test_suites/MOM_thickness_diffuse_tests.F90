! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the isopycnal height (Gent and McWilliams) diffusion: the diffusivities, the streamfunction and the
!! layer thickness and transport updates.
!!
!! The tests run on the shared grid of the test fixture, which a driver sets to a 6 x 6 x 5 Cartesian beta-plane with
!! 100 km cells and 3 halo points that is periodic in x and has walls to the north and south.  The layers are 200 m
!! thick before they are perturbed.  The interface heights are perturbed by a pattern that is a cosine in x (with
!! a period of the six cells of the domain, so that the halos are periodic copies) plus a cosine in y that has zero
!! gradient at the walls, and the cells that are outside of the walls have the minimum layer thickness, as land has
!! in the model.  Expected values are calculated in MKS units from the formulas that are documented in the module
!! and are compared with results that are converted to MKS units, so that a run with dimensional rescaling tests
!! dimensional consistency.  Where the interface slopes are known, the expected transports follow from the
!! streamfunction, psi(K) = -KhTh * dy * slope(K) for the interfaces K=2 to nz and 0 at the surface and bottom,
!! with the layer transports uhD(k) = psi(k) - psi(k+1).  As the divergence of this transport is exactly the
!! diffusion of each interface height (for slopes of interface heights), the thickness changes are also known in
!! closed form, and the diffusion conserves volume and decreases the variance of the interface heights.
module MOM_thickness_diffuse_tests

use MOM_diag_mediator, only : enable_averaging, disable_averaging
use MOM_EOS, only : EOS_type, EOS_init
use MOM_lateral_mixing_coeffs, only : VarMix_CS, VarMix_init, VarMix_end, calc_slope_functions
use MOM_lateral_mixing_coeffs, only : calc_resoln_function, calc_depth_function
use MOM_MEKE_types, only : MEKE_type
use MOM_open_boundary, only : ocean_OBC_type
use MOM_stochastics, only : stochastic_CS
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, nc_check, remove_file
use netcdf, only : nf90_create, nf90_def_dim, nf90_def_var, nf90_put_att, nf90_enddef, nf90_put_var, nf90_close
use netcdf, only : NF90_CLOBBER, NF90_DOUBLE
use MOM_thickness_diffuse, only : thickness_diffuse, thickness_diffuse_init, thickness_diffuse_end
use MOM_thickness_diffuse, only : thickness_diffuse_get_KH, thickness_diffuse_CS, streamfn_solver
use MOM_variables, only : thermo_var_ptrs, cont_diag_ptrs
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, collect_diag_tests, collect_nonbous_tests

real, parameter :: dz_m = 200.0      !< The unperturbed thickness of each layer [m]
real, parameter :: depth_m = 1000.0  !< The depth of the flat bottom of the fixture grid [m]
real, parameter :: rho_top = 1025.0  !< The density of the top layer, before any horizontal variations [kg m-3]
real, parameter :: drho_step(4) = [1.0, 0.5, 2.0, 1.5] !< The density steps below the interfaces K=2 to 5 [kg m-3]
real, parameter :: pi = 4.0 * atan(1.0) !< The ratio of the circumference of a circle to its diameter [nondim]
real, parameter :: dt_s = 1000.0     !< The time step of the tests [s]
character(len=60), parameter :: eos_lines(4) = [ character(len=60) :: 'EQN_OF_STATE = "LINEAR"', &
    'RHO_T0_S0 = 1000.', 'DRHO_DT = -0.2', 'DRHO_DS = 0.8' ] !< The parameters of the linear equation of
                       !! state, in which the density of a layer is 1000 - 0.2 T + 0.8 S [kg m-3]

!> The model state, the control structures and the perturbation of a test
type :: gm_state
  type(EOS_type) :: EOS                    !< The equation of state
  type(thermo_var_ptrs) :: tv              !< The thermodynamic state
  type(MEKE_type) :: MEKE                  !< The MEKE variables
  type(VarMix_CS) :: VM                    !< The variable mixing control structure
  type(thickness_diffuse_CS) :: CS         !< The thickness diffusion control structure
  type(cont_diag_ptrs) :: CDp              !< The continuity equation diagnostics
  type(stochastic_CS) :: STOCH             !< The stochastic physics control structure
  real, allocatable :: T(:,:,:)            !< Temperature [C ~> degC]
  real, allocatable :: S(:,:,:)            !< Salinity [S ~> ppt]
  real, allocatable :: h(:,:,:)            !< Layer thicknesses [H ~> m or kg m-2]
  real, allocatable :: h0(:,:,:)           !< The layer thicknesses before the diffusion [H ~> m or kg m-2]
  real, allocatable :: uhtr(:,:,:)         !< Accumulated zonal mass transport [L2 H ~> m3 or kg]
  real, allocatable :: vhtr(:,:,:)         !< Accumulated meridional mass transport [L2 H ~> m3 or kg]
  real, allocatable :: u(:,:,:)            !< Zonal velocity [L T-1 ~> m s-1]
  real, allocatable :: v(:,:,:)            !< Meridional velocity [L T-1 ~> m s-1]
  real :: amp(4) = 0.0                     !< The amplitudes of the perturbations of the interfaces K=2 to 5 [m]
  real :: ramp = 0.0                       !< The amplitude of the zonal density variation of all layers [kg m-3]
  integer :: mode = 1                      !< The pattern of the perturbations, 1 for the cosines in x and y,
                                           !! 2 for a checkerboard and 3 for a cosine in x alone
  real :: uh_conv                          !< The factor that converts transports to MKS units [m3 s-1 H-1 L-2 T]
end type gm_state

contains

!> Collect the tests of the isopycnal height diffusion
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("no diffusion when it is off or the diffusivity is zero", test_off), &
    new_unittest("flat isopycnals have no transport", test_flat), &
    new_unittest("layered interface diffusion, conservation and energy", test_layered), &
    new_unittest("transport is linear in the diffusivity", test_linear), &
    new_unittest("diffusivity read from a file", test_read_khth), &
    new_unittest("return flow of the surface layers", test_nkml), &
    new_unittest("stratified density gradients along flat layers", test_eos_gradient), &
    new_unittest("stratified sloped interfaces with uniform layers", test_eos_slopes), &
    new_unittest("interface height diffusivity KH_ETA", test_kh_eta), &
    new_unittest("diffusivity limits", test_kh_limits), &
    new_unittest("transport limiter keeps thicknesses positive", test_limiter), &
    new_unittest("Visbeck, resolution and depth scaled diffusivity", test_varmix_kh), &
    new_unittest("vertical structure of the diffusivity", test_struct), &
    new_unittest("stored slopes", test_stored_slopes), &
    new_unittest("MEKE diffusivity", test_meke), &
    new_unittest("GEOMETRIC MEKE diffusivity", test_geometric), &
    new_unittest("FGNV streamfunction", test_fgnv), &
    new_unittest("tridiagonal solver of the FGNV streamfunction", test_solver), &
    new_unittest("detangling of jagged layers", test_detangle), &
    new_unittest("GM energy source and its alternate form", test_gm_src), &
    new_unittest("SKEB GM work", test_skeb), &
    new_unittest("Stanley parameterization with a linear equation of state", test_stanley), &
    new_unittest("debugging checksums do not change results", test_debug) ]
end subroutine collect_tests

!> Collect the test that has to be run with a non-Boussinesq model
subroutine collect_nonbous_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("non-Boussinesq mass transports", test_nonbous) ]
end subroutine collect_nonbous_tests

!> Collect the test of the diagnostics, which has to be run by a driver that requests the diagnostics
subroutine collect_diag_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("diagnostics are registered, posted and do not change the results", test_diagnostics) ]
end subroutine collect_diag_tests

! ----------------------------------------------------------------------------------------------------------------
!  Helpers
! ----------------------------------------------------------------------------------------------------------------

!> The text of an integer
function int_str(n) result(s)
  integer, intent(in) :: n !< The integer
  character(len=:), allocatable :: s !< Its text
  character(len=16) :: buf

  write(buf, '(i0)') n
  s = trim(buf)
end function int_str

!> The text of a real number as a parameter value
function real_str(x) result(s)
  real, intent(in) :: x !< The number [nondim]
  character(len=:), allocatable :: s !< Its text
  character(len=32) :: buf

  write(buf, '(es16.8)') x
  s = trim(adjustl(buf))
end function real_str

!> A parameter line that sets a logical parameter
function flag(name, on) result(line)
  character(len=*), intent(in) :: name !< The name of the parameter
  logical,          intent(in) :: on   !< The value of the parameter
  character(len=60) :: line !< The line of MOM_input text

  line = trim(name)//merge(" = True ", " = False", on)
end function flag

!> The parameter lines that every test uses, which set the diffusivity and make the diffusion exact
function std_lines(khth, extra) result(lines)
  real,             intent(in) :: khth     !< The background diffusivity KHTH [m2 s-1]
  character(len=*), intent(in) :: extra(:) !< Further parameter lines
  character(len=60), allocatable :: lines(:) !< The lines of MOM_input text

  lines = [ character(len=60) :: 'THICKNESSDIFFUSE = True', 'KD_SMOOTH = 0.0', 'KHTH_SLOPE_MAX = 1000.0', &
            'KHTH = '//real_str(khth), extra ]
end function std_lines

!> The pattern of the perturbations at a tracer point [nondim]
real function pattern(fx, st, i, j)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(gm_state),          intent(in) :: st !< The state
  integer,                 intent(in) :: i  !< The i-index of the tracer point
  integer,                 intent(in) :: j  !< The j-index of the tracer point
  integer :: ni, nj

  ni = fx%G%iec - fx%G%isc + 1 ; nj = fx%G%jec - fx%G%jsc + 1
  select case (st%mode)
    case (2) ; pattern = cos(pi*real(i - fx%G%isc)) * cos(pi*real(j - fx%G%jsc))
    case (3) ; pattern = cos(2.0*pi*real(i - fx%G%isc)/real(ni))
    case default
      pattern = cos(2.0*pi*real(i - fx%G%isc)/real(ni)) + 0.7*cos(pi*(real(j - fx%G%jsc) + 0.5)/real(nj))
  end select
end function pattern

!> The density of a layer, without the zonal variation, in kg m-3 (the density that gives the thickness in a model
!! that is not Boussinesq)
real function rho_layer(fx, k)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  integer,                 intent(in) :: k  !< The layer index

  if (fx%GV%Boussinesq) then
    rho_layer = rho_top + sum(drho_step(1:k-1))
  else
    ! A model that is not Boussinesq and has no equation of state takes the heights of the layers from the
    ! prescribed layer densities
    rho_layer = fx%GV%Rlay(k) * fx%US%R_to_kg_m3
  endif
end function rho_layer

!> The height of interface K in a column in meters
real function eta_m(fx, st, K, i, j)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(gm_state),          intent(in) :: st !< The state
  integer,                 intent(in) :: K  !< The interface index
  integer,                 intent(in) :: i  !< The i-index of the tracer point
  integer,                 intent(in) :: j  !< The j-index of the tracer point

  eta_m = -dz_m * real(K-1)
  if ((K >= 2) .and. (K <= fx%GV%ke)) eta_m = eta_m + st%amp(K-1) * pattern(fx, st, i, j)
end function eta_m

!> The density of layer k in a column in kg m-3
real function rho_m(fx, st, k, i)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(gm_state),          intent(in) :: st !< The state
  integer,                 intent(in) :: k  !< The layer index
  integer,                 intent(in) :: i  !< The i-index of the tracer point
  integer :: ni

  ni = fx%G%iec - fx%G%isc + 1
  rho_m = rho_layer(fx, k) + st%ramp * cos(2.0*pi*real(i - fx%G%isc)/real(ni))
end function rho_m

!> Allocate the state and fill it with layers whose interfaces are perturbed and whose density varies in x, with the
!! thinnest layers (the minimum thickness) outside of the walls.
subroutine set_state(fx, st, amp, ramp, mode, eos)
  type(test_fixture_type), intent(inout) :: fx   !< The model setup
  type(gm_state), target,  intent(inout) :: st   !< The state, which is allocated here
  real,                    intent(in)    :: amp(4) !< The amplitudes of the interface perturbations [m]
  real,                    intent(in)    :: ramp !< The amplitude of the zonal density variation [kg m-3]
  integer,                 intent(in)    :: mode !< The pattern of the perturbations
  logical,                 intent(in)    :: eos  !< If true, the thermodynamics have an equation of state
  integer :: i, j, k, isd, ied, jsd, jed, nz

  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed ; nz = fx%GV%ke
  ! Release anything that a previous case left in the state
  if (allocated(st%T)) deallocate(st%T, st%S, st%h, st%h0, st%uhtr, st%vhtr, st%u, st%v)
  if (allocated(st%MEKE%GM_src)) deallocate(st%MEKE%GM_src)
  if (allocated(st%MEKE%Kh)) deallocate(st%MEKE%Kh)
  if (allocated(st%MEKE%Kh_diff)) deallocate(st%MEKE%Kh_diff)
  if (allocated(st%MEKE%MEKE)) deallocate(st%MEKE%MEKE)
  if (allocated(st%MEKE%Rd_dx_h)) deallocate(st%MEKE%Rd_dx_h)
  if (allocated(st%MEKE%Le)) deallocate(st%MEKE%Le)
  if (allocated(st%STOCH%skeb_diss)) deallocate(st%STOCH%skeb_diss)
  if (allocated(st%tv%SpV_avg)) deallocate(st%tv%SpV_avg)
  nullify(st%tv%p_surf)
  nullify(st%CDp%uhGM, st%CDp%vhGM, st%tv%varT)
  st%MEKE%KhTh_fac = 1.0
  ! The shared grid has no bathymetry in the halo rows to the north and south, and the shared vertical grid does not
  ! have a maximum depth.
  fx%GV%max_depth = depth_m * fx%US%m_to_Z
  st%amp = amp ; st%ramp = ramp ; st%mode = mode
  fx%G%bathyT(:,:) = depth_m * fx%US%m_to_Z
  if (fx%GV%Boussinesq) then
    st%uh_conv = fx%GV%H_to_m * fx%US%L_to_m**2 * fx%US%s_to_T
  else
    st%uh_conv = fx%GV%H_to_kg_m2 * fx%US%L_to_m**2 * fx%US%s_to_T
  endif
  allocate(st%T(isd:ied,jsd:jed,nz), st%S(isd:ied,jsd:jed,nz), st%h(isd:ied,jsd:jed,nz))
  allocate(st%uhtr(fx%G%IsdB:fx%G%IedB,jsd:jed,nz), source=0.0)
  allocate(st%vhtr(isd:ied,fx%G%JsdB:fx%G%JedB,nz), source=0.0)
  allocate(st%u(fx%G%IsdB:fx%G%IedB,jsd:jed,nz), source=0.0)
  allocate(st%v(isd:ied,fx%G%JsdB:fx%G%JedB,nz), source=0.0)
  st%S(:,:,:) = 35.0 * fx%US%ppt_to_S
  do k=1,nz ; do j=jsd,jed ; do i=isd,ied
    if ((j < fx%G%jsc) .or. (j > fx%G%jec)) then
      st%h(i,j,k) = fx%GV%Angstrom_H
    elseif (fx%GV%Boussinesq) then
      st%h(i,j,k) = (eta_m(fx, st, k, i, j) - eta_m(fx, st, k+1, i, j)) * fx%GV%m_to_H
    else
      ! The thickness is the mass per unit area, which is the density times the height of the layer
      st%h(i,j,k) = (rho_layer(fx, k) * (eta_m(fx, st, k, i, j) - eta_m(fx, st, k+1, i, j))) / fx%GV%H_to_kg_m2
    endif
    ! The linear equation of state is rho = 1000 - 0.2 T + 0.8 S, with S = 35 ppt, so T = (1028 - rho) / 0.2.
    st%T(i,j,k) = ((1028.0 - rho_m(fx, st, k, i)) / 0.2) * fx%US%degC_to_C
  enddo ; enddo ; enddo
  st%h0 = st%h
  if (.not.fx%GV%Boussinesq) then
    allocate(st%tv%SpV_avg(isd:ied,jsd:jed,nz))
    do k=1,nz ; st%tv%SpV_avg(:,:,k) = 1.0 / (rho_layer(fx, k) * fx%US%kg_m3_to_R) ; enddo
    st%tv%valid_SpV_halo = min(fx%G%ied - fx%G%iec, fx%G%jed - fx%G%jec)
  endif
  nullify(st%tv%eqn_of_state, st%tv%T, st%tv%S)
  if (eos) then
    call EOS_init(fx%PF, st%EOS, fx%US)
    st%tv%eqn_of_state => st%EOS
    st%tv%T => st%T ; st%tv%S => st%S
  endif
end subroutine set_state

!> Set up the fixture, the state and the control structures of a test
subroutine setup(fx, st, name, lines, amp, ramp, mode, eos)
  type(test_fixture_type), target, intent(inout) :: fx !< The model setup
  type(gm_state), target,  intent(inout) :: st   !< The state and control structures
  character(len=*),        intent(in)    :: name !< The name of the test
  character(len=*),        intent(in)    :: lines(:) !< The parameter lines of the test
  real,                    intent(in)    :: amp(4) !< The amplitudes of the interface perturbations [m]
  real,                    intent(in)    :: ramp !< The amplitude of the zonal density variation [kg m-3]
  integer,                 intent(in)    :: mode !< The pattern of the perturbations
  logical,                 intent(in)    :: eos  !< If true, the thermodynamics have an equation of state

  call test_fixture_init(fx, name, [ character(len=60) :: eos_lines, lines ])
  call set_state(fx, st, amp, ramp, mode, eos)
  call VarMix_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, st%VM)
  call thickness_diffuse_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, st%CDp, st%CS)
  ! The initialization allocates these if their diagnostics are requested
  if (.not.associated(st%CDp%uhGM)) allocate(st%CDp%uhGM(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,fx%GV%ke), source=0.0)
  if (.not.associated(st%CDp%vhGM)) allocate(st%CDp%vhGM(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,fx%GV%ke), source=0.0)
  st%STOCH%skeb_use_gm = .false. ; st%STOCH%skeb_gm_coef = 0.0
end subroutine setup

!> Release the control structures of a test
subroutine finish(fx, st)
  type(test_fixture_type), intent(inout) :: fx !< The model setup
  type(gm_state),          intent(inout) :: st !< The state and control structures

  call thickness_diffuse_end(st%CS, st%CDp)
  ! The end routine does not release the diffusivities of the interface heights
  if (allocated(st%CS%Kh_eta_u)) deallocate(st%CS%Kh_eta_u)
  if (allocated(st%CS%Kh_eta_v)) deallocate(st%CS%Kh_eta_v)
  call VarMix_end(st%VM)
  call test_fixture_end(fx)
end subroutine finish

!> Apply the thickness diffusion once with the time step of the tests
subroutine run_gm(fx, st)
  type(test_fixture_type), intent(in)    :: fx !< The model setup
  type(gm_state),          intent(inout) :: st !< The state and control structures

  call thickness_diffuse(st%h, st%uhtr, st%vhtr, st%tv, dt_s*fx%US%s_to_T, fx%G, fx%GV, fx%US, st%MEKE, st%VM, &
                         st%CDp, st%CS, st%STOCH, st%u, st%v)
end subroutine run_gm

!> Fill the arrays that the variable mixing calculations need and calculate them
subroutine run_varmix(fx, st)
  type(test_fixture_type), intent(in)    :: fx !< The model setup
  type(gm_state),          intent(inout) :: st !< The state and control structures
  type(ocean_OBC_type), pointer :: OBC => NULL()

  call calc_resoln_function(st%h, st%tv, fx%G, fx%GV, fx%US, st%VM, st%MEKE, OBC, dt_s*fx%US%s_to_T)
  call calc_slope_functions(st%h, st%tv, dt_s*fx%US%s_to_T, fx%G, fx%GV, fx%US, st%VM, OBC)
  call calc_depth_function(fx%G, st%VM)
end subroutine run_varmix

!> The reduced density jump across interface K, in kg m-3
real function drho_at(fx, st, K, eos)
  type(test_fixture_type), intent(in) :: fx  !< The model setup
  type(gm_state),          intent(in) :: st  !< The state
  integer,                 intent(in) :: K   !< The interface index
  logical,                 intent(in) :: eos !< If true, the state has an equation of state
  if (eos) then
    drho_at = drho_step(K-1)
  else
    drho_at = (fx%GV%Rlay(K) - fx%GV%Rlay(K-1)) * fx%US%R_to_kg_m3
  endif
end function drho_at

!> The streamfunction at interface K of the face at u point (I,j), in m3 s-1, for a diffusivity of Kh [m2 s-1]: the
!! slope of the interface height for a layered state, or the slope of the density surfaces from the density gradients
!! and the slope of the interface for a stratified state, whose slope is the density gradient divided by its
!! magnitude combined with the vertical density gradient.
real function sfn_u(fx, st, K, I, j, Kh, eos)
  type(test_fixture_type), intent(in) :: fx  !< The model setup
  type(gm_state),          intent(in) :: st  !< The state
  integer,                 intent(in) :: K   !< The interface index
  integer,                 intent(in) :: I   !< The u-point index
  integer,                 intent(in) :: j   !< The j-index
  real,                    intent(in) :: Kh  !< The diffusivity [m2 s-1]
  logical,                 intent(in) :: eos !< If true, the state has an equation of state
  real :: dxm, dym, S_e, gx, d, slope ! Grid spacings [m], interface slope [nondim], the zonal density gradient
                                      ! along layers [kg m-4], the vertical density gradient [kg m-4], the slope

  sfn_u = 0.0
  if ((K < 2) .or. (K > fx%GV%ke)) return
  dxm = fx%G%dxCu(I,j) * fx%US%L_to_m ; dym = fx%G%dyCu(I,j) * fx%US%L_to_m
  S_e = (eta_m(fx, st, K, I+1, j) - eta_m(fx, st, K, I, j)) / dxm
  if (eos) then
    gx = (rho_m(fx, st, K, I+1) - rho_m(fx, st, K, I)) / dxm
    d = drho_at(fx, st, K, eos) / dz_m
    slope = (gx + d*S_e) / sqrt((gx + d*S_e)**2 + d**2)
  else
    slope = S_e
  endif
  sfn_u = -Kh * dym * slope
end function sfn_u

!> The streamfunction at interface K of the face at v point (i,J), in m3 s-1, which is zero at the walls
real function sfn_v(fx, st, K, i, J, Kh, eos)
  type(test_fixture_type), intent(in) :: fx  !< The model setup
  type(gm_state),          intent(in) :: st  !< The state
  integer,                 intent(in) :: K   !< The interface index
  integer,                 intent(in) :: i   !< The i-index
  integer,                 intent(in) :: J   !< The v-point index
  real,                    intent(in) :: Kh  !< The diffusivity [m2 s-1]
  logical,                 intent(in) :: eos !< If true, the state has an equation of state
  real :: dxm, dym, S_e, d, slope ! Grid spacings [m], interface slope [nondim], the vertical density gradient
                                  ! [kg m-4], the slope [nondim]

  sfn_v = 0.0
  if ((K < 2) .or. (K > fx%GV%ke)) return
  if ((J < fx%G%jsc) .or. (J >= fx%G%jec)) return
  dxm = fx%G%dxCv(i,J) * fx%US%L_to_m ; dym = fx%G%dyCv(i,J) * fx%US%L_to_m
  S_e = (eta_m(fx, st, K, i, J+1) - eta_m(fx, st, K, i, J)) / dym
  if (eos) then
    d = drho_at(fx, st, K, eos) / dz_m
    slope = (d*S_e) / sqrt((d*S_e)**2 + d**2)
  else
    slope = S_e
  endif
  sfn_v = -Kh * dxm * slope
end function sfn_v

!> The largest difference between the diffusive transports of a run and their expectations from the streamfunction,
!! and the largest expected transport, both in m3 s-1.  A wall at the j-faces gives a streamfunction of zero.
subroutine flux_errors(fx, st, Kh, eos, err, scale)
  type(test_fixture_type), intent(in) :: fx   !< The model setup
  type(gm_state),          intent(in) :: st   !< The state, with the transports of the run in CDp
  real,                    intent(in)  :: Kh  !< The diffusivity [m2 s-1]
  logical,                 intent(in)  :: eos !< If true, the state has an equation of state
  real,                    intent(out) :: err !< The largest difference of the transports [m3 s-1]
  real,                    intent(out) :: scale !< The largest expected transport [m3 s-1]
  real :: want ! The expected transport [m3 s-1]
  integer :: i, j, k, I1, J1

  err = 0.0 ; scale = 0.0
  do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do I1=fx%G%isc-1,fx%G%iec
    want = sfn_u(fx, st, k, I1, j, Kh, eos) - sfn_u(fx, st, k+1, I1, j, Kh, eos)
    err = max(err, abs(st%CDp%uhGM(I1,j,k)*st%uh_conv - want)) ; scale = max(scale, abs(want))
  enddo ; enddo ; enddo
  do k=1,fx%GV%ke ; do J1=fx%G%jsc-1,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    want = sfn_v(fx, st, k, i, J1, Kh, eos) - sfn_v(fx, st, k+1, i, J1, Kh, eos)
    err = max(err, abs(st%CDp%vhGM(i,J1,k)*st%uh_conv - want)) ; scale = max(scale, abs(want))
  enddo ; enddo ; enddo
end subroutine flux_errors

!> The volume of each layer in the domain, in m3
function layer_volumes(fx, h) result(vol)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  real,                    intent(in) :: h(fx%G%isd:,fx%G%jsd:,:) !< Layer thicknesses [H ~> m or kg m-2]
  real :: vol(fx%GV%ke) !< The volumes [m3]
  integer :: i, j, k

  vol(:) = 0.0
  do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    vol(k) = vol(k) + (h(i,j,k)*merge(fx%GV%H_to_m, fx%GV%H_to_kg_m2, fx%GV%Boussinesq)) * &
                      (fx%G%areaT(i,j)*fx%US%L_to_m**2)
  enddo ; enddo ; enddo
end function layer_volumes

!> The height of interface K at a tracer point after the update, in meters, from the layer thicknesses
real function eta_from_h(fx, st, K, i, j)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(gm_state),          intent(in) :: st !< The state
  integer,                 intent(in) :: K  !< The interface index
  integer,                 intent(in) :: i  !< The i-index
  integer,                 intent(in) :: j  !< The j-index
  integer :: k2

  eta_from_h = -depth_m
  do k2=fx%GV%ke,K,-1
    eta_from_h = eta_from_h + st%h(i,j,k2) * fx%GV%H_to_m
  enddo
end function eta_from_h

!> The largest error of the interface heights after one step of diffusion of the interfaces with diffusivity Kh, in
!! meters, and the largest change of an interface height, in meters.  The diffusion of the interface at an interior
!! tracer point is dt * Kh / dx**2 times the sum of the differences with its neighbors, but the walls give no
!! meridional flux, so the neighbors beyond them are not included.
subroutine eta_errors(fx, st, Kh, err, scale)
  type(test_fixture_type), intent(in)  :: fx    !< The model setup
  type(gm_state),          intent(in)  :: st    !< The state, after the step
  real,                    intent(in)  :: Kh    !< The diffusivity [m2 s-1]
  real,                    intent(out) :: err   !< The largest error of the interface heights [m]
  real,                    intent(out) :: scale !< The largest change of an interface height [m]
  real :: e0, de, want, c ! The initial height [m], the sum of the neighbor differences [m], the expected change [m],
                          ! and the diffusion number dt Kh / dx**2 [nondim]
  integer :: i, j, K

  err = 0.0 ; scale = 0.0
  do K=2,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    e0 = eta_m(fx, st, K, i, j)
    de = (eta_m(fx, st, K, i+1, j) - e0) + (eta_m(fx, st, K, i-1, j) - e0)
    if (j < fx%G%jec) de = de + (eta_m(fx, st, K, i, j+1) - e0)
    if (j > fx%G%jsc) de = de + (eta_m(fx, st, K, i, j-1) - e0)
    c = (dt_s * Kh) / ((fx%G%dxT(i,j)*fx%US%L_to_m)**2)
    want = c * de
    err = max(err, abs((eta_from_h(fx, st, K, i, j) - e0) - want)) ; scale = max(scale, abs(want))
  enddo ; enddo ; enddo
end subroutine eta_errors

! ----------------------------------------------------------------------------------------------------------------
!  Tests
! ----------------------------------------------------------------------------------------------------------------

!> Check that nothing changes when the diffusion is off or there is no diffusivity
subroutine test_off(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(gm_state), target :: st
  integer :: ic

  do ic=1,2
    if (ic == 1) call setup(fx, st, "gm_off", [character(len=60) :: 'THICKNESSDIFFUSE = False', 'KHTH = 500.0'], &
                            [2.0, 2.0, 2.0, 2.0], 0.0, 1, .false.)
    if (ic == 2) call setup(fx, st, "gm_zero", [character(len=60) :: 'THICKNESSDIFFUSE = True', 'KHTH = 0.0'], &
                            [2.0, 2.0, 2.0, 2.0], 0.0, 1, .false.)
    st%uhtr(:,:,:) = 3.0 ; st%vhtr(:,:,:) = 4.0
    call run_gm(fx, st)
    call check(error, st%CS%initialized, .true., more="the control structure is initialized")
    call check_real(error, maxval(abs(st%h - st%h0)), 0.0, thr=0.0, &
                    more="case "//int_str(ic)//": the thicknesses do not change")
    call check_real(error, minval(st%uhtr) + maxval(st%uhtr), 6.0, thr=0.0, &
                    more="case "//int_str(ic)//": the accumulated zonal transports do not change")
    call check_real(error, minval(st%vhtr) + maxval(st%vhtr), 8.0, thr=0.0, &
                    more="case "//int_str(ic)//": the accumulated meridional transports do not change")
    call finish(fx, st)
  enddo
end subroutine test_off

!> Check that flat interfaces with uniform layer densities have no transport, whatever the diffusivity, with and
!! without an equation of state, and that the thicknesses do not change
subroutine test_flat(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(gm_state), target :: st
  integer :: ie

  do ie=1,2
    call setup(fx, st, "gm_flat"//int_str(ie), std_lines(1.0e3, [character(len=60) :: 'DEBUG = False']), &
               [0.0, 0.0, 0.0, 0.0], 0.0, 1, ie == 2)
    st%uhtr(:,:,:) = 5.0
    call run_gm(fx, st)
    call check_real(error, maxval(abs(st%CDp%uhGM)) + maxval(abs(st%CDp%vhGM)), 0.0, thr=0.0, &
                    more="eos="//int_str(ie-1)//": no transport")
    call check_real(error, maxval(abs(st%h - st%h0)), 0.0, thr=0.0, &
                    more="eos="//int_str(ie-1)//": the thicknesses are unchanged")
    call check_real(error, minval(st%uhtr) + maxval(st%uhtr), 10.0, thr=0.0, &
                    more="eos="//int_str(ie-1)//": the accumulated transports are unchanged")
    call finish(fx, st)
  enddo
  ! A fluid with no stratification has no transport even with sloping interfaces, as the slope of the density
  ! surfaces is undefined and the streamfunction is the "safe" one, which is zero in the absence of a net transport
  call setup(fx, st, "gm_unstrat", std_lines(1.0e3, [character(len=60) :: 'DEBUG = False']), &
             [2.0, 2.0, 2.0, 2.0], 0.0, 1, .true.)
  st%T(:,:,:) = spread(st%T(:,:,1), 3, fx%GV%ke)
  call run_gm(fx, st)
  call check_real(error, maxval(abs(st%CDp%uhGM)) + maxval(abs(st%CDp%vhGM)), 0.0, thr=0.0, &
                  more="no transport without stratification")
  call check_real(error, maxval(abs(st%h - st%h0)), 0.0, thr=0.0, &
                  more="the thicknesses are unchanged without stratification")
  call finish(fx, st)
end subroutine test_flat

!> Check the layered (no equation of state) diffusion of interfaces with a cosine perturbation: the transports are
!! the differences of the streamfunction of the slopes of the interfaces, the interfaces diffuse, the volume of each
!! layer is conserved, there is no transport through the walls, the variance of the interface heights decreases and
!! the energy source is the rate of change of the potential energy, which is -g * drho * Kh * |grad eta|**2.
subroutine test_layered(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(gm_state), target :: st
  real, parameter :: kh = 1.0e3 ! The diffusivity [m2 s-1]
  real, parameter :: amp = 2.0  ! The amplitude of the interface perturbations [m]
  real :: err, scale ! The largest differences and the scale of the expected values [various]
  real :: vol0(5), vol1(5) ! The volumes of the layers before and after [m3]
  real :: var0, var1, mean0, mean1 ! The variance and mean of an interface height [m2], [m]
  real :: power, want, gmks, dxm, dym ! The power of the energy source, the expected power [W], gravity [m s-2], and
                                      ! grid spacings [m]
  real :: tot, w ! Sums over the faces [various]
  real, allocatable :: uh0(:,:,:), vh0(:,:,:) ! The accumulated transports before [m3 H-1 L-2]
  integer :: i, j, k, K1, nz

  call setup(fx, st, "gm_layered", std_lines(kh, [character(len=60) :: 'DEBUG = False']), &
             [amp, amp, amp, amp], 0.0, 1, .false.)
  nz = fx%GV%ke
  allocate(st%MEKE%GM_src(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=0.0)
  st%uhtr(:,:,:) = 7.0 ; st%vhtr(:,:,:) = -3.0
  uh0 = st%uhtr ; vh0 = st%vhtr
  vol0 = layer_volumes(fx, st%h)
  call run_gm(fx, st)
  vol1 = layer_volumes(fx, st%h)

  call flux_errors(fx, st, kh, .false., err, scale)
  call check(error, scale > 1.0e-6, .true., more="the expected transports are not negligible")
  call check_real(error, err, 0.0, thr=1.0e-10*scale, more="transports are the streamfunction differences")
  call eta_errors(fx, st, kh, err, scale)
  call check(error, scale > 1.0e-8, .true., more="the expected interface changes are not negligible")
  call check_real(error, err, 0.0, thr=1.0e-8*scale, more="interface heights diffuse")
  call check_real(error, maxval(abs(vol1 - vol0) / vol0), 0.0, thr=1.0e-13, &
                  more="the volume of each layer is conserved")
  call check_real(error, maxval(abs(st%CDp%vhGM(:,fx%G%jsc-1,:))) + maxval(abs(st%CDp%vhGM(:,fx%G%jec,:))), 0.0, &
                  thr=0.0, more="no transport through the walls")
  tot = 0.0
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc-1,fx%G%iec
    tot = max(tot, abs(sum(st%CDp%uhGM(i,j,:))))
  enddo ; enddo
  call check_real(error, tot, 0.0, thr=1.0e-12*maxval(abs(st%CDp%uhGM)), &
                  more="the streamfunction is zero at the bottom: the layer transports sum to zero")
  call check_real(error, maxval(abs(st%CDp%uhGM(fx%G%isc-1,:,:) - st%CDp%uhGM(fx%G%iec,:,:))), 0.0, &
                  thr=1.0e-12*maxval(abs(st%CDp%uhGM)), more="the periodic faces have the same transport")
  call check_real(error, maxval(abs((st%uhtr(:,fx%G%jsc:fx%G%jec,:) - uh0(:,fx%G%jsc:fx%G%jec,:)) - &
                  dt_s*fx%US%s_to_T*st%CDp%uhGM(:,fx%G%jsc:fx%G%jec,:))), 0.0, &
                  thr=1.0e-12*dt_s*fx%US%s_to_T*maxval(abs(st%CDp%uhGM)), more="uhtr accumulates dt * uhGM")
  call check_real(error, maxval(abs((st%vhtr(:,fx%G%jsc-1:fx%G%jec,:) - vh0(:,fx%G%jsc-1:fx%G%jec,:)) - &
                  dt_s*fx%US%s_to_T*st%CDp%vhGM(:,fx%G%jsc-1:fx%G%jec,:))), 0.0, &
                  thr=1.0e-12*dt_s*fx%US%s_to_T*maxval(abs(st%CDp%vhGM)), more="vhtr accumulates dt * vhGM")
  call check_real(error, maxval(abs(uh0(:,fx%G%jsd:fx%G%jsc-1,:) - st%uhtr(:,fx%G%jsd:fx%G%jsc-1,:))), 0.0, &
                  thr=0.0, more="uhtr is not changed outside of the domain")

  ! Interface variances decrease and the means are unchanged
  do K1=2,nz
    mean0 = 0.0 ; mean1 = 0.0 ; var0 = 0.0 ; var1 = 0.0
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      mean0 = mean0 + eta_m(fx, st, K1, i, j) ; mean1 = mean1 + eta_from_h(fx, st, K1, i, j)
    enddo ; enddo
    mean0 = mean0 / 36.0 ; mean1 = mean1 / 36.0
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      var0 = var0 + (eta_m(fx, st, K1, i, j) - mean0)**2 ; var1 = var1 + (eta_from_h(fx, st, K1, i, j) - mean1)**2
    enddo ; enddo
    call check(error, var1 < var0, .true., more="the variance of interface "//int_str(K1)//" decreases")
    call check_real(error, mean1, mean0, thr=1.0e-10, more="the mean of interface "//int_str(K1)//" is unchanged")
  enddo

  ! The energy source in W is the sum over the cells of the area times GM_src
  power = 0.0
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    power = power + (st%MEKE%GM_src(i,j) * fx%US%RZ3_T3_to_W_m2*fx%US%L_to_Z**2) * (fx%G%areaT(i,j)*fx%US%L_to_m**2)
  enddo ; enddo
  gmks = fx%GV%g_Earth_Z_T2 * fx%US%Z_to_m * fx%US%s_to_T**2
  want = 0.0
  do K1=2,nz
    w = 0.0
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      dxm = fx%G%dxCu(i,j)*fx%US%L_to_m ; dym = fx%G%dyCu(i,j)*fx%US%L_to_m
      w = w + (dym/dxm) * (eta_m(fx, st, K1, i+1, j) - eta_m(fx, st, K1, i, j))**2
      if (j < fx%G%jec) then
        dxm = fx%G%dxCv(i,j)*fx%US%L_to_m ; dym = fx%G%dyCv(i,j)*fx%US%L_to_m
        w = w + (dxm/dym) * (eta_m(fx, st, K1, i, j+1) - eta_m(fx, st, K1, i, j))**2
      endif
    enddo ; enddo
    want = want - gmks * drho_at(fx, st, K1, .false.) * kh * w
  enddo
  call check(error, want < 0.0, .true., more="the expected energy source is negative")
  call check_real(error, power, want, thr=1.0e-9*abs(want), more="the energy source is the PE tendency")
  call finish(fx, st)
end subroutine test_layered

!> Check that the transport is linear in the diffusivity for a layered state
subroutine test_linear(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(gm_state), target :: st
  real, allocatable :: uh1(:,:,:), vh1(:,:,:) ! The transports for the first diffusivity [H L2 T-1]
  integer :: ic

  do ic=1,2
    call setup(fx, st, "gm_linear"//int_str(ic), std_lines(250.0*real(ic), [character(len=60) :: 'DEBUG = False']), &
               [2.0, 1.0, 3.0, 0.5], 0.0, 1, .false.)
    call run_gm(fx, st)
    if (ic == 1) then
      uh1 = st%CDp%uhGM ; vh1 = st%CDp%vhGM
    else
      call check(error, maxval(abs(uh1)) > 0.0, .true., more="there is a transport")
      call check_real(error, maxval(abs(st%CDp%uhGM - 2.0*uh1)), 0.0, thr=1.0e-12*maxval(abs(st%CDp%uhGM)), &
                      more="the zonal transport doubles with the diffusivity")
      call check_real(error, maxval(abs(st%CDp%vhGM - 2.0*vh1)), 0.0, thr=1.0e-12*maxval(abs(st%CDp%vhGM)), &
                      more="the meridional transport doubles with the diffusivity")
    endif
    call finish(fx, st)
  enddo
end subroutine test_linear

!> With READ_KHTH the diffusivity is read from a file at the tracer points and averaged to the faces.  Because
!! the transport is linear in the diffusivity, the transport at a face is that of a uniform diffusivity K0 times the
!! mean of the diffusivities in the two cells on either side of the face divided by K0.
subroutine test_read_khth(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(gm_state), target :: st
  real, parameter :: k0 = 400.0 ! The uniform diffusivity of the reference case [m2 s-1]
  real, allocatable :: uh1(:,:,:), vh1(:,:,:) ! The transports for the uniform diffusivity [H L2 T-1]
  real, allocatable :: kf(:,:) ! The diffusivity in the file, with indices of the global domain [m2 s-1]
  real :: kface, err_u, err_v, sc_u, sc_v ! The diffusivity at a face [m2 s-1], errors and scales of the transports
  integer :: ni, nj, i, j, k, ncid, dim_x, dim_y, var_x, var_y, var_f

  call setup(fx, st, "gm_khth_ref", std_lines(k0, [character(len=60) :: 'DEBUG = False']), &
             [2.0, 1.0, 3.0, 0.5], 0.0, 1, .false.)
  call run_gm(fx, st)
  allocate(uh1(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,fx%GV%ke), vh1(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,fx%GV%ke))
  uh1(:,:,:) = st%CDp%uhGM(:,:,:) ; vh1(:,:,:) = st%CDp%vhGM(:,:,:)
  ni = fx%G%iec - fx%G%isc + 1 ; nj = fx%G%jec - fx%G%jsc + 1
  call finish(fx, st)

  allocate(kf(ni,nj))
  do j=1,nj ; do i=1,ni ; kf(i,j) = k0 * (1.0 + 0.1*real(i) - 0.06*real(j)) ; enddo ; enddo
  call remove_file("gm_khth_test.nc")
  call nc_check(nf90_create("gm_khth_test.nc", NF90_CLOBBER, ncid))
  call nc_check(nf90_def_dim(ncid, "lon", ni, dim_x))
  call nc_check(nf90_def_dim(ncid, "lat", nj, dim_y))
  call nc_check(nf90_def_var(ncid, "lon", NF90_DOUBLE, [dim_x], var_x))
  call nc_check(nf90_put_att(ncid, var_x, "cartesian_axis", "X"))
  call nc_check(nf90_def_var(ncid, "lat", NF90_DOUBLE, [dim_y], var_y))
  call nc_check(nf90_put_att(ncid, var_y, "cartesian_axis", "Y"))
  call nc_check(nf90_def_var(ncid, "khth", NF90_DOUBLE, [dim_x, dim_y], var_f))
  call nc_check(nf90_enddef(ncid))
  call nc_check(nf90_put_var(ncid, var_x, [(real(i), i=1,ni)]))
  call nc_check(nf90_put_var(ncid, var_y, [(real(j), j=1,nj)]))
  call nc_check(nf90_put_var(ncid, var_f, kf))
  call nc_check(nf90_close(ncid))

  call setup(fx, st, "gm_khth_file", std_lines(0.0, [character(len=60) :: 'DEBUG = False', 'READ_KHTH = True', &
             'KHTH_FILE = "gm_khth_test.nc"', 'KHTH_VARIABLE = "khth"']), [2.0, 1.0, 3.0, 0.5], 0.0, 1, .false.)
  call run_gm(fx, st)
  err_u = 0.0 ; sc_u = 0.0 ; err_v = 0.0 ; sc_v = 0.0
  do k=1,fx%GV%ke
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec-1
      kface = 0.5 * (kf(i-fx%G%isc+1,j-fx%G%jsc+1) + kf(i-fx%G%isc+2,j-fx%G%jsc+1))
      err_u = max(err_u, abs(st%CDp%uhGM(i,j,k) - uh1(i,j,k) * (kface / k0)))
      sc_u = max(sc_u, abs(uh1(i,j,k)))
    enddo ; enddo
    do j=fx%G%jsc,fx%G%jec-1 ; do i=fx%G%isc,fx%G%iec
      kface = 0.5 * (kf(i-fx%G%isc+1,j-fx%G%jsc+1) + kf(i-fx%G%isc+1,j-fx%G%jsc+2))
      err_v = max(err_v, abs(st%CDp%vhGM(i,j,k) - vh1(i,j,k) * (kface / k0)))
      sc_v = max(sc_v, abs(vh1(i,j,k)))
    enddo ; enddo
  enddo
  call check(error, sc_u > 0.0, .true., more="the reference zonal transport is not zero")
  call check(error, sc_v > 0.0, .true., more="the reference meridional transport is not zero")
  call check_real(error, err_u, 0.0, thr=1.0e-10*sc_u, more="zonal transport follows the diffusivity read from a file")
  call check_real(error, err_v, 0.0, thr=1.0e-10*sc_v, &
                  more="meridional transport follows the diffusivity read from a file")
  call finish(fx, st)
  call remove_file("gm_khth_test.nc")
end subroutine test_read_khth

!> Check the layers at the top, whose number is that of the mixed layers, which have no streamfunction of their own
!! but share the return flow of the layers below them, in proportion to the mass that is available in each (the mass
!! above the bottom of each layer, in the column that the flow comes from).  The streamfunction of the first of the
!! layers below them is that of the interface slope.
subroutine test_nkml(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(gm_state), target :: st
  real, parameter :: kh = 1.0e3 ! The diffusivity [m2 s-1]
  real :: err, scale ! The largest difference and the largest expected transport [m3 s-1]
  real :: s3, frac, want1, want2, h1, h2 ! The streamfunction at interface 3 [m3 s-1], the fraction of the return flow
                                         ! in layer 2 [nondim], expected transports [m3 s-1], layer heights [m]
  integer :: i, j, k, I1, J1, n_nkml

  call setup(fx, st, "gm_nkml", std_lines(kh, [character(len=60) :: 'DEBUG = False']), &
             [0.0, 2.0, 2.0, 2.0], 0.0, 1, .false.)
  n_nkml = fx%GV%nkml
  fx%GV%nkml = 2
  call run_gm(fx, st)
  fx%GV%nkml = n_nkml
  err = 0.0 ; scale = 0.0
  do j=fx%G%jsc,fx%G%jec ; do I1=fx%G%isc-1,fx%G%iec
    s3 = sfn_u(fx, st, 3, I1, j, kh, .false.)
    ! The thicknesses of the two layers in the column that the flow comes from (the west side for a flow to the west)
    i = I1 ; if (s3 > 0.0) i = I1 + 1
    h1 = eta_m(fx, st, 1, i, j) - eta_m(fx, st, 2, i, j) ; h2 = eta_m(fx, st, 2, i, j) - eta_m(fx, st, 3, i, j)
    frac = h2 / (h1 + h2)
    want2 = -s3 * frac ; want1 = -s3 * (1.0 - frac)
    err = max(err, abs(st%CDp%uhGM(I1,j,1)*st%uh_conv - want1), abs(st%CDp%uhGM(I1,j,2)*st%uh_conv - want2))
    scale = max(scale, abs(want1))
    do k=3,fx%GV%ke
      err = max(err, abs(st%CDp%uhGM(I1,j,k)*st%uh_conv - (sfn_u(fx, st, k, I1, j, kh, .false.) - &
                                                         sfn_u(fx, st, k+1, I1, j, kh, .false.))))
    enddo
  enddo ; enddo
  call check(error, scale > 1.0e-3, .true., more="the expected return flow is not negligible")
  call check_real(error, err, 0.0, thr=1.0e-8*scale, more="the return flow is shared by the surface layers")
  call check_real(error, maxval(abs(sum(st%CDp%uhGM, dim=3))), 0.0, thr=1.0e-12*scale/st%uh_conv, &
                  more="the net transport of the column is zero")
  call finish(fx, st)
end subroutine test_nkml

!> Check the transport of a stratified state with flat interfaces and density that varies along layers, where the
!! slope of the density surfaces is the zonal density gradient divided by the magnitude of the density gradient
subroutine test_eos_gradient(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(gm_state), target :: st
  real, parameter :: kh = 1.0e3 ! The diffusivity [m2 s-1]
  real :: err, scale ! The largest difference and the largest expected transport [m3 s-1]
  real :: vol0(5), vol1(5) ! The volumes of the layers before and after [m3]

  call setup(fx, st, "gm_eos_grad", std_lines(kh, [character(len=60) :: 'DEBUG = False']), &
             [0.0, 0.0, 0.0, 0.0], 0.5, 3, .true.)
  vol0 = layer_volumes(fx, st%h)
  call run_gm(fx, st)
  vol1 = layer_volumes(fx, st%h)
  call flux_errors(fx, st, kh, .true., err, scale)
  call check(error, scale > 1.0e-3, .true., more="the expected transports are not negligible")
  call check_real(error, err, 0.0, thr=1.0e-9*scale, more="transports follow the density slope")
  call check_real(error, maxval(abs(st%CDp%vhGM)), 0.0, thr=0.0, more="no meridional transport without gradients")
  call check_real(error, maxval(abs(vol1 - vol0) / vol0), 0.0, thr=1.0e-13, &
                  more="the volume of each layer is conserved")
  call finish(fx, st)
end subroutine test_eos_gradient

!> Check the transport of a stratified state with uniform layer densities and sloping interfaces: the slope of the
!! density surfaces is that of the interfaces
subroutine test_eos_slopes(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(gm_state), target :: st
  real, parameter :: kh = 1.0e3 ! The diffusivity [m2 s-1]
  real :: err, scale ! The largest difference and the largest expected transport [m3 s-1]
  real :: vol0(5), vol1(5) ! The volumes of the layers before and after [m3]

  call setup(fx, st, "gm_eos_slope", std_lines(kh, [character(len=60) :: 'DEBUG = False']), &
             [2.0, 2.0, 2.0, 2.0], 0.0, 1, .true.)
  vol0 = layer_volumes(fx, st%h)
  call run_gm(fx, st)
  vol1 = layer_volumes(fx, st%h)
  call flux_errors(fx, st, kh, .true., err, scale)
  call check(error, scale > 1.0e-3, .true., more="the expected transports are not negligible")
  call check_real(error, err, 0.0, thr=1.0e-9*scale, more="transports follow the interface slopes")
  call check_real(error, maxval(abs(vol1 - vol0) / vol0), 0.0, thr=1.0e-13, &
                  more="the volume of each layer is conserved")
  call check_real(error, maxval(abs(st%CDp%vhGM(:,fx%G%jsc-1,:))) + maxval(abs(st%CDp%vhGM(:,fx%G%jec,:))), 0.0, &
                  thr=0.0, more="no transport through the walls")
  call finish(fx, st)
end subroutine test_eos_slopes

!> Read back the diffusivities at the u and v points of all of the interfaces with USE_GME = True and check that
!! they are all the same, and return the extremes
subroutine read_kh(fx, st, kh_u, kh_v)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(gm_state),          intent(in) :: st !< The state and control structures
  real, allocatable, intent(out) :: kh_u(:,:,:) !< The diffusivities at u points [m2 s-1]
  real, allocatable, intent(out) :: kh_v(:,:,:) !< The diffusivities at v points [m2 s-1]

  allocate(kh_u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,fx%GV%ke+1), source=0.0)
  allocate(kh_v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,fx%GV%ke+1), source=0.0)
  call thickness_diffuse_get_KH(st%CS, kh_u, kh_v, fx%G, fx%GV)
  kh_u(:,:,:) = kh_u(:,:,:) * (fx%US%L_to_m**2 * fx%US%s_to_T)
  kh_v(:,:,:) = kh_v(:,:,:) * (fx%US%L_to_m**2 * fx%US%s_to_T)
end subroutine read_kh

!> Check the diffusivity of interface heights, which is added to the diffusivity while the slope that is used is a
!! mixture of the slope of the density surfaces, with weight 1 - Keta / (Kh + Keta), and of the slope of the
!! interfaces.  For flat interfaces the product (Kh + Keta) * (1 - Keta / (Kh + Keta)) = Kh gives the same transport
!! as without it, and for uniform layer densities the slopes are the same, so the transport has Kh + Keta.  The
!! diffusivity is not added at the faces of the walls.
subroutine test_kh_eta(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(gm_state), target :: st
  real, allocatable :: uh_ref(:,:,:) ! The transports without the interface diffusivity [H L2 T-1]
  real :: err, scale, keta ! The largest difference and transport [m3 s-1], and Kh_eta [m2 s-1]
  integer :: ic, ie

  do ie=1,2
    do ic=1,3
      keta = 0.0
      if (ic == 2) keta = 250.0
      if (ic == 3) keta = 100.0 + 0.002*1.0e5
      select case (ic)
        case (1) ; call setup(fx, st, "gm_eta"//int_str(ie)//"0", std_lines(500.0, [character(len=60) :: &
                              'DEBUG = False']), merge([0.0, 0.0, 0.0, 0.0], [2.0, 2.0, 2.0, 2.0], ie == 1), &
                              merge(0.5, 0.0, ie == 1), merge(3, 1, ie == 1), .true.)
        case (2) ; call setup(fx, st, "gm_eta"//int_str(ie)//"1", std_lines(500.0, [character(len=60) :: &
                              'KH_ETA_CONST = 250.0']), merge([0.0, 0.0, 0.0, 0.0], [2.0, 2.0, 2.0, 2.0], ie == 1), &
                              merge(0.5, 0.0, ie == 1), merge(3, 1, ie == 1), .true.)
        case (3) ; call setup(fx, st, "gm_eta"//int_str(ie)//"2", std_lines(500.0, [character(len=60) :: &
                              'KH_ETA_CONST = 100.0', 'KH_ETA_VEL_SCALE = 0.002']), &
                              merge([0.0, 0.0, 0.0, 0.0], [2.0, 2.0, 2.0, 2.0], ie == 1), &
                              merge(0.5, 0.0, ie == 1), merge(3, 1, ie == 1), .true.)
      end select
      call run_gm(fx, st)
      if (ie == 1) then
        ! Flat interfaces with a density gradient
        if (ic == 1) then
          uh_ref = st%CDp%uhGM
          call check(error, maxval(abs(uh_ref)) > 0.0, .true., more="there is a reference transport")
        else
          call check_real(error, maxval(abs(st%CDp%uhGM - uh_ref)), 0.0, thr=1.0e-9*maxval(abs(uh_ref)), &
                          more="case "//int_str(ic)//": Kh_eta does not change the transport of flat interfaces")
        endif
      else
        call flux_errors(fx, st, 500.0 + keta, .true., err, scale)
        call check(error, scale > 1.0e-3, .true., more="case "//int_str(ic)//": the expected transports are not small")
        call check_real(error, err, 0.0, thr=1.0e-9*scale, &
                        more="case "//int_str(ic)//": the transport of sloping interfaces uses Kh + Kh_eta")
      endif
      call finish(fx, st)
    enddo
  enddo
end subroutine test_kh_eta

!> Check the maximum and minimum diffusivities, and the diffusive CFL limit, which caps the diffusivity of both the
!! u and v points at 0.25 * KHTH_MAX_CFL / (dt * (1/dx**2 + 1/dy**2))
subroutine test_kh_limits(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(gm_state), target :: st
  real, allocatable :: kh_u(:,:,:), kh_v(:,:,:) ! The diffusivities [m2 s-1]
  real :: want, cfl ! The expected diffusivity and the CFL limit [m2 s-1]
  integer :: ic

  cfl = 0.25*0.8 / (dt_s * 2.0/(1.0e5)**2)
  do ic=1,5
    select case (ic)
      case (1) ; call setup(fx, st, "gm_lim1", std_lines(4.0e6, [character(len=60) :: 'USE_GME = True']), &
                            [0.0, 0.0, 0.0, 0.0], 0.5, 3, .true.) ; want = cfl
      case (2) ; call setup(fx, st, "gm_lim2", std_lines(4.0e6, [character(len=60) :: 'USE_GME = True', &
                            'KHTH_MAX_CFL = 0.4']), [0.0, 0.0, 0.0, 0.0], 0.5, 3, .true.) ; want = 0.5*cfl
      case (3) ; call setup(fx, st, "gm_lim3", std_lines(5.0e3, [character(len=60) :: 'USE_GME = True', &
                            'KHTH_MAX = 2000.0']), [0.0, 0.0, 0.0, 0.0], 0.5, 3, .true.) ; want = 2.0e3
      case (4) ; call setup(fx, st, "gm_lim4", std_lines(100.0, [character(len=60) :: 'USE_GME = True', &
                            'KHTH_MIN = 300.0']), [0.0, 0.0, 0.0, 0.0], 0.5, 3, .true.) ; want = 300.0
      case (5) ; call setup(fx, st, "gm_lim5", std_lines(100.0, [character(len=60) :: 'USE_GME = True', &
                            'KHTH_MIN = 300.0', 'KHTH_MAX = 200.0']), [0.0, 0.0, 0.0, 0.0], 0.5, 3, .true.)
                 want = 300.0
    end select
    call run_gm(fx, st)
    call read_kh(fx, st, kh_u, kh_v)
    call check_real(error, minval(kh_u(fx%G%isc-1:fx%G%iec,fx%G%jsc:fx%G%jec,:)), want, thr=1.0e-9*want, &
                    more="case "//int_str(ic)//": minimum zonal diffusivity")
    call check_real(error, maxval(kh_u(fx%G%isc-1:fx%G%iec,fx%G%jsc:fx%G%jec,:)), want, thr=1.0e-9*want, &
                    more="case "//int_str(ic)//": maximum zonal diffusivity")
    call check_real(error, minval(kh_v(fx%G%isc:fx%G%iec,fx%G%jsc-1:fx%G%jec,:)), want, thr=1.0e-9*want, &
                    more="case "//int_str(ic)//": minimum meridional diffusivity")
    call check_real(error, maxval(kh_v(fx%G%isc:fx%G%iec,fx%G%jsc-1:fx%G%jec,:)), want, thr=1.0e-9*want, &
                    more="case "//int_str(ic)//": maximum meridional diffusivity")
    call finish(fx, st)
  enddo
end subroutine test_kh_limits

!> Check the transport limiter, which does not let the transport from a layer in any one direction be more than a
!! quarter of its mass in a time step.  A long time step and thin layers need it, and it keeps the thicknesses at
!! least the minimum thickness.  The limit is exact for the layers below the first, but the flow of the first layer
!! (which balances that of the layers below) is not limited separately, so the added mass of the clipping of the
!! thicknesses can make the volume of a layer increase but never decrease.
subroutine test_limiter(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(gm_state), target :: st
  real :: vol0(5), vol1(5) ! The volumes of the layers before and after [m3]
  real :: avail, lim_hit ! The mass that is available to leave a cell [m3 s-1], and the largest ratio of
                         ! a transport to it [nondim]
  integer :: i, j, k

  call setup(fx, st, "gm_limiter", std_lines(1.0e6, [character(len=60) :: 'KHTH_MAX_CFL = 100.0']), &
             [110.0, 0.0, 0.0, 0.0], 0.0, 1, .false.)
  vol0 = layer_volumes(fx, st%h)
  call thickness_diffuse(st%h, st%uhtr, st%vhtr, st%tv, 1.0e4*fx%US%s_to_T, fx%G, fx%GV, fx%US, st%MEKE, st%VM, &
                         st%CDp, st%CS, st%STOCH, st%u, st%v)
  vol1 = layer_volumes(fx, st%h)
  call check(error, minval(st%h(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:)) >= fx%GV%Angstrom_H, .true., &
             more="the thicknesses are at least the minimum thickness")
  call check(error, minval((vol1 - vol0) / vol0) >= -1.0e-12, .true., more="no layer loses volume")
  lim_hit = 0.0
  do k=2,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc-1,fx%G%iec
    avail = (0.25/(1.0e4*fx%US%s_to_T)) * fx%G%areaT(i,j) * (st%h0(i,j,k) - fx%GV%Angstrom_H)
    lim_hit = max(lim_hit, st%CDp%uhGM(i,j,k) / avail)
    avail = (0.25/(1.0e4*fx%US%s_to_T)) * fx%G%areaT(i+1,j) * (st%h0(i+1,j,k) - fx%GV%Angstrom_H)
    lim_hit = max(lim_hit, -st%CDp%uhGM(i,j,k) / avail)
  enddo ; enddo ; enddo
  call check(error, lim_hit <= 1.0 + 1.0e-12, .true., &
             more="no transport of the lower layers exceeds the available mass")
  call check_real(error, lim_hit, 1.0, thr=1.0e-12, more="the limiter is reached somewhere")
  call finish(fx, st)
end subroutine test_limiter

!> Check the transports of a model that is not Boussinesq, in which the layer thicknesses are mass per unit area
!! and the volume streamfunction is converted to a mass streamfunction with the density that is averaged over the
!! four layers around the interface (the thickness weighted mean of the densities of the layers on the two sides
!! above and below the interface).  The transports in kg s-1 are the differences of the mass streamfunction, and the
!! mass of each layer is conserved.
subroutine test_nonbous(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(gm_state), target :: st
  real, parameter :: kh = 1.0e3 ! The diffusivity [m2 s-1]
  real :: err, scale, want ! The largest difference and transport [kg s-1], and an expected transport [kg s-1]
  real :: vol0(5), vol1(5) ! The masses of the layers before and after [kg]
  integer :: i, j, k, K1, ic

  do ic=1,3
    if (ic == 1) call setup(fx, st, "gm_nonbous1", std_lines(kh, [character(len=60) :: 'DEBUG = False']), &
                            [0.0, 0.0, 0.0, 0.0], 0.0, 1, .false.)
    if (ic == 2) call setup(fx, st, "gm_nonbous2", std_lines(kh, [character(len=60) :: 'DEBUG = False']), &
                            [2.0, 2.0, 2.0, 2.0], 0.0, 1, .false.)
    ! The third case has an equation of state, which gives the same transports for these interface slopes
    if (ic == 3) call setup(fx, st, "gm_nonbous3", std_lines(kh, [character(len=60) :: 'DEBUG = False']), &
                            [2.0, 2.0, 2.0, 2.0], 0.0, 1, .true.)
    if (ic == 3) allocate(st%MEKE%GM_src(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=0.0)
    call check(error, fx%GV%Boussinesq, .false., more="the model is not Boussinesq")
    vol0 = layer_volumes(fx, st%h)
    call run_gm(fx, st)
    vol1 = layer_volumes(fx, st%h)
    err = 0.0 ; scale = 0.0
    do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc-1,fx%G%iec
      want = 0.0
      if (k >= 2) want = want + rho_avg_u(fx, st, k, i, j) * sfn_u(fx, st, k, i, j, kh, ic == 3)
      if (k < fx%GV%ke) want = want - rho_avg_u(fx, st, k+1, i, j) * sfn_u(fx, st, k+1, i, j, kh, ic == 3)
      err = max(err, abs(st%CDp%uhGM(i,j,k)*st%uh_conv - want)) ; scale = max(scale, abs(want))
    enddo ; enddo ; enddo
    do k=1,fx%GV%ke ; do j=fx%G%jsc-1,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      want = 0.0
      if (k >= 2) want = want + rho_avg_v(fx, st, k, i, j) * sfn_v(fx, st, k, i, j, kh, ic == 3)
      if (k < fx%GV%ke) want = want - rho_avg_v(fx, st, k+1, i, j) * sfn_v(fx, st, k+1, i, j, kh, ic == 3)
      err = max(err, abs(st%CDp%vhGM(i,j,k)*st%uh_conv - want)) ; scale = max(scale, abs(want))
    enddo ; enddo ; enddo
    if (ic == 1) then
      call check_real(error, scale, 0.0, thr=0.0, more="flat layers have no transport")
    else
      call check(error, scale > 1.0e-3, .true., more="the expected mass transports are not negligible")
    endif
    call check_real(error, err, 0.0, thr=1.0e-9*scale, more="case "//int_str(ic)//": mass transports")
    call check_real(error, maxval(abs(vol1 - vol0) / vol0), 0.0, thr=1.0e-13, &
                    more="case "//int_str(ic)//": the mass of each layer is conserved")
    if (ic == 3) call check(error, maxval(st%MEKE%GM_src(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec)) < 0.0, .true., &
                            more="the GM source of a non-Boussinesq model is negative")
    call finish(fx, st)
  enddo
end subroutine test_nonbous

!> The density averaged to interface K at the u point (I,j), in kg m-3: the heights of the four layers around the
!! interface (above and below it, at the two sides of the face) weight their densities
real function rho_avg_u(fx, st, K, I, j)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(gm_state),          intent(in) :: st !< The state
  integer,                 intent(in) :: K  !< The interface index
  integer,                 intent(in) :: I  !< The u-point index
  integer,                 intent(in) :: j  !< The j-index
  real :: num, den ! The mass and height of the four layers [kg m-2], [m]
  integer :: ii, kk

  num = 0.0 ; den = 0.0
  do ii=I,I+1 ; do kk=K-1,K
    num = num + rho_layer(fx, kk) * (eta_m(fx, st, kk, ii, j) - eta_m(fx, st, kk+1, ii, j))
    den = den + (eta_m(fx, st, kk, ii, j) - eta_m(fx, st, kk+1, ii, j))
  enddo ; enddo
  rho_avg_u = num / den
end function rho_avg_u

!> The density averaged to interface K at the v point (i,J), in kg m-3
real function rho_avg_v(fx, st, K, i, J)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(gm_state),          intent(in) :: st !< The state
  integer,                 intent(in) :: K  !< The interface index
  integer,                 intent(in) :: i  !< The i-index
  integer,                 intent(in) :: J  !< The v-point index
  real :: num, den ! The mass and height of the four layers [kg m-2], [m]
  integer :: jj, kk

  num = 0.0 ; den = 0.0
  do jj=J,J+1 ; do kk=K-1,K
    num = num + rho_layer(fx, kk) * (eta_m(fx, st, kk, i, jj) - eta_m(fx, st, kk+1, i, jj))
    den = den + (eta_m(fx, st, kk, i, jj) - eta_m(fx, st, kk+1, i, jj))
  enddo ; enddo
  rho_avg_v = num / den
end function rho_avg_v

!> Check the diffusivity from the Visbeck coefficient, the resolution function, and the depth function, which is the
!! product of (KHTH + KHTH_SLOPE_CFF * L2 * SN) and the two functions
subroutine test_varmix_kh(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(gm_state), target :: st
  real, allocatable :: kh_u(:,:,:), kh_v(:,:,:) ! The diffusivities [m2 s-1]
  real :: want, tol ! The expected diffusivity [m2 s-1] and the tolerance
  integer :: ic, I1, J1, j, i

  do ic=1,3
    select case (ic)
      case (1) ; call setup(fx, st, "gm_vm1", std_lines(100.0, [character(len=60) :: 'USE_GME = True', &
                            'USE_VISBECK = True', 'KHTH_SLOPE_CFF = 0.5', 'VISBECK_L_SCALE = 3.0e4', &
                            'USE_SIMPLER_EADY_GROWTH_RATE = True', 'USE_STORED_SLOPES = True']), &
                            [0.0, 0.0, 0.0, 0.0], 0.5, 3, .true.)
      case (2) ; call setup(fx, st, "gm_vm2", std_lines(100.0, [character(len=60) :: 'USE_GME = True', &
                            'USE_VISBECK = True', 'KHTH_SLOPE_CFF = 0.5', 'VISBECK_L_SCALE = 3.0e4', &
                            'USE_SIMPLER_EADY_GROWTH_RATE = True', 'USE_STORED_SLOPES = True', &
                            'RESOLN_SCALED_KHTH = True']), [0.0, 0.0, 0.0, 0.0], 0.5, 3, .true.)
      case (3) ; call setup(fx, st, "gm_vm3", std_lines(100.0, [character(len=60) :: 'USE_GME = True', &
                            'USE_VISBECK = True', 'KHTH_SLOPE_CFF = 0.5', 'VISBECK_L_SCALE = 3.0e4', &
                            'USE_SIMPLER_EADY_GROWTH_RATE = True', 'USE_STORED_SLOPES = True', &
                            'RESOLN_SCALED_KHTH = True', 'DEPTH_SCALED_KHTH = True', 'DEPTH_SCALED_KHTH_H0 = 4000.0', &
                            'DEPTH_SCALED_KHTH_EXP = 2.0']), [0.0, 0.0, 0.0, 0.0], 0.5, 3, .true.)
    end select
    call run_varmix(fx, st)
    call run_gm(fx, st)
    call read_kh(fx, st, kh_u, kh_v)
    call check(error, maxval(st%VM%L2u) > 0.0, .true., more="case "//int_str(ic)//": the Visbeck length scale is set")
    call check(error, maxval(st%VM%SN_u) > 0.0, .true., more="case "//int_str(ic)//": S*N is set")
    tol = 1.0e-10
    do j=fx%G%jsc,fx%G%jec ; do I1=fx%G%isc-1,fx%G%iec
      want = 100.0 + 0.5 * (st%VM%L2u(I1,j)*fx%US%L_to_m**2) * (st%VM%SN_u(I1,j)*fx%US%s_to_T)
      if (ic >= 2) want = want * st%VM%Res_fn_u(I1,j)
      if (ic >= 3) want = want * st%VM%Depth_fn_u(I1,j)
      call check_real(error, kh_u(I1,j,3) / want, 1.0, thr=tol, &
                      more="case "//int_str(ic)//": zonal diffusivity at "//int_str(I1)//","//int_str(j))
    enddo ; enddo
    do J1=fx%G%jsc,fx%G%jec-1 ; do i=fx%G%isc,fx%G%iec
      want = 100.0 + 0.5 * (st%VM%L2v(i,J1)*fx%US%L_to_m**2) * (st%VM%SN_v(i,J1)*fx%US%s_to_T)
      if (ic >= 2) want = want * st%VM%Res_fn_v(i,J1)
      if (ic >= 3) want = want * st%VM%Depth_fn_v(i,J1)
      call check_real(error, kh_v(i,J1,3) / want, 1.0, thr=tol, &
                      more="case "//int_str(ic)//": meridional diffusivity at "//int_str(i)//","//int_str(J1))
    enddo ; enddo
    if (ic == 2) call check(error, maxval(st%VM%Res_fn_u) < 1.0, .true., more="the resolution function scales away Kh")
    if (ic == 3) call check_real(error, st%VM%Depth_fn_u(fx%G%isc,fx%G%jsc), (depth_m/4000.0)**2, thr=1.0e-12, &
                                 more="the depth function is (D/H0)**2")
    call finish(fx, st)
  enddo
end subroutine test_varmix_kh

!> Check the vertical structure of the diffusivity, which scales the diffusivity of interface K by the mean of the
!! structure function of the layer above at the two sides of the face, with or without a floor of KHTH_MIN
subroutine test_struct(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(gm_state), target :: st
  real, allocatable :: kh_u(:,:,:), kh_v(:,:,:) ! The diffusivities [m2 s-1]
  real :: want, base ! The expected diffusivity and the diffusivity at the top interface [m2 s-1]
  integer :: ic, I1, J1, j, i, K

  do ic=1,3
    select case (ic)
      case (1) ; call setup(fx, st, "gm_struct1", std_lines(100.0, [character(len=60) :: 'USE_GME = True', &
                            'KHTH_USE_EBT_STRUCT = True', 'USE_VARIABLE_MIXING = True']), &
                            [0.0, 0.0, 0.0, 0.0], 0.5, 3, .true.)
      case (2) ; call setup(fx, st, "gm_struct2", std_lines(100.0, [character(len=60) :: 'USE_GME = True', &
                            'KHTH_USE_EBT_STRUCT = True', 'USE_VARIABLE_MIXING = True', 'KHTH_MIN = 40.0']), &
                            [0.0, 0.0, 0.0, 0.0], 0.5, 3, .true.)
      case (3) ; call setup(fx, st, "gm_struct3", std_lines(100.0, [character(len=60) :: 'USE_GME = True', &
                            'KHTH_USE_EBT_STRUCT = True', 'USE_VARIABLE_MIXING = True', 'KHTH_MIN = 40.0', &
                            'FULL_DEPTH_KHTH_MIN = True']), [0.0, 0.0, 0.0, 0.0], 0.5, 3, .true.)
    end select
    call run_varmix(fx, st)
    call run_gm(fx, st)
    call read_kh(fx, st, kh_u, kh_v)
    call check(error, allocated(st%VM%khth_struct), .true., more="the structure function is allocated")
    call check(error, minval(st%VM%khth_struct(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:)) /= &
               maxval(st%VM%khth_struct(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:)), .true., &
               more="the structure function varies")
    do K=2,fx%GV%ke+1 ; do j=fx%G%jsc,fx%G%jec ; do I1=fx%G%isc-1,fx%G%iec
      base = 100.0 ; if (ic >= 2) base = max(100.0, 40.0)
      want = base * 0.5*(st%VM%khth_struct(I1,j,K-1) + st%VM%khth_struct(I1+1,j,K-1))
      if (ic == 3) want = max(want, 40.0)
      call check_real(error, kh_u(I1,j,K), want, thr=1.0e-9*base, &
                      more="case "//int_str(ic)//": zonal diffusivity at interface "//int_str(K))
    enddo ; enddo ; enddo
    do K=2,fx%GV%ke+1 ; do J1=fx%G%jsc-1,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      base = 100.0
      want = base * 0.5*(st%VM%khth_struct(i,J1,K-1) + st%VM%khth_struct(i,J1+1,K-1))
      if (ic == 3) want = max(want, 40.0)
      call check_real(error, kh_v(i,J1,K), want, thr=1.0e-9*base, &
                      more="case "//int_str(ic)//": meridional diffusivity at interface "//int_str(K))
    enddo ; enddo ; enddo
    call check_real(error, minval(kh_u(fx%G%isc-1:fx%G%iec,fx%G%jsc:fx%G%jec,1)), 100.0, thr=1.0e-9, &
                    more="case "//int_str(ic)//": the surface diffusivity is unscaled")
    call check_real(error, minval(kh_v(fx%G%isc:fx%G%iec,fx%G%jsc-1:fx%G%jec,1)), 100.0, thr=1.0e-9, &
                    more="case "//int_str(ic)//": the meridional surface diffusivity is unscaled")
    call finish(fx, st)
  enddo
end subroutine test_struct

!> Check that stored slopes, which a stratified state calculates once and passes in, give the same transport as the
!! slopes that the diffusion calculates itself
subroutine test_stored_slopes(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(gm_state), target :: st
  real, allocatable :: uh1(:,:,:), vh1(:,:,:) ! The transports with the slopes of the diffusion [H L2 T-1]
  real :: err, scale ! The largest difference and the largest expected transport [m3 s-1]
  integer :: ic

  do ic=1,3
    if (ic == 1) call setup(fx, st, "gm_stored1", std_lines(1.0e3, [character(len=60) :: 'DEBUG = False']), &
                            [2.0, 2.0, 2.0, 2.0], 0.0, 1, .true.)
    if (ic == 2) call setup(fx, st, "gm_stored2", std_lines(1.0e3, [character(len=60) :: &
                            'USE_STORED_SLOPES = True', 'USE_VARIABLE_MIXING = True', 'KHTH_SLOPE_CFF = 0.1', &
                            'USE_SIMPLER_EADY_GROWTH_RATE = True']), [2.0, 2.0, 2.0, 2.0], 0.0, 1, .true.)
    if (ic == 3) call setup(fx, st, "gm_stored3", std_lines(1.0e3, [character(len=60) :: &
                            'USE_STORED_SLOPES = True', 'USE_VARIABLE_MIXING = True', 'KHTH_SLOPE_CFF = 0.1', &
                            'USE_SIMPLER_EADY_GROWTH_RATE = True']), [2.0, 2.0, 2.0, 2.0], 0.0, 1, .false.)
    call run_varmix(fx, st)
    call check(error, allocated(st%VM%slope_x) .eqv. (ic >= 2), .true., more="slopes are stored only if requested")
    call run_gm(fx, st)
    if (ic == 3) then
      ! The layered case uses the slopes of the interfaces
      call flux_errors(fx, st, 1.0e3, .false., err, scale)
      call check(error, scale > 1.0e-3, .true., more="there is a layered transport")
      call check_real(error, err, 0.0, thr=1.0e-6*scale, more="layered transports with stored slopes")
    elseif (ic == 1) then
      uh1 = st%CDp%uhGM ; vh1 = st%CDp%vhGM
    else
      call check(error, maxval(abs(uh1)) > 0.0, .true., more="there is a transport")
      call check_real(error, maxval(abs(st%CDp%uhGM - uh1)), 0.0, thr=1.0e-5*maxval(abs(uh1)), &
                      more="zonal transports with stored slopes")
      call check_real(error, maxval(abs(st%CDp%vhGM - vh1)), 0.0, thr=1.0e-5*maxval(abs(vh1)), &
                      more="meridional transports with stored slopes")
    endif
    call finish(fx, st)
  enddo
end subroutine test_stored_slopes

!> Check the MEKE contribution to the diffusivity, which is MEKE%KhTh_fac * sqrt(Kh at the two sides of a face)
subroutine test_meke(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(gm_state), target :: st
  real, allocatable :: kh_u(:,:,:), kh_v(:,:,:) ! The diffusivities [m2 s-1]
  real :: want ! The expected diffusivity [m2 s-1]
  integer :: i, j, I1, J1

  call setup(fx, st, "gm_meke", std_lines(100.0, [character(len=60) :: 'USE_GME = True']), &
             [0.0, 0.0, 0.0, 0.0], 0.5, 3, .true.)
  allocate(st%MEKE%Kh(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=0.0)
  do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    st%MEKE%Kh(i,j) = (400.0 + 30.0*real(i) + 50.0*real(j)) * fx%US%m_to_L**2*fx%US%T_to_s
  enddo ; enddo
  st%MEKE%KhTh_fac = 0.5
  call run_gm(fx, st)
  call read_kh(fx, st, kh_u, kh_v)
  do j=fx%G%jsc,fx%G%jec ; do I1=fx%G%isc-1,fx%G%iec
    want = 100.0 + 0.5*sqrt((400.0 + 30.0*real(I1) + 50.0*real(j)) * (400.0 + 30.0*real(I1+1) + 50.0*real(j)))
    call check_real(error, kh_u(I1,j,2), want, thr=1.0e-10*want, &
                    more="zonal diffusivity at "//int_str(I1)//","//int_str(j))
  enddo ; enddo
  do J1=fx%G%jsc-1,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    want = 100.0 + 0.5*sqrt((400.0 + 30.0*real(i) + 50.0*real(J1)) * (400.0 + 30.0*real(i) + 50.0*real(J1+1)))
    call check_real(error, kh_v(i,J1,2), want, thr=1.0e-10*want, &
                    more="meridional diffusivity at "//int_str(i)//","//int_str(J1))
  enddo ; enddo
  call finish(fx, st)
end subroutine test_meke

!> Check the GEOMETRIC diffusivity from the MEKE, which is added to the diffusivity at u and v points, and which
!! also sets the MEKE diffusivity from the same expression
subroutine test_geometric(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(gm_state), target :: st
  real, allocatable :: kh_u(:,:,:), kh_v(:,:,:) ! The diffusivities [m2 s-1]
  real :: want, snm, kh_a ! The expected diffusivity [m2 s-1], S*N [s-1] and the MEKE diffusivity [m2 s-1]
  integer :: i, j, I1, J1, id

  do id=1,2
    call setup(fx, st, "gm_geom"//int_str(id), std_lines(100.0, [character(len=60) :: 'USE_GME = True', &
               'USE_MEKE = True', 'USE_SIMPLER_EADY_GROWTH_RATE = True', 'USE_STORED_SLOPES = True', &
               'MEKE_GEOMETRIC = True', 'MEKE_GEOMETRIC_ALPHA = 0.1', &
               'MEKE_GEOMETRIC_EPSILON = 1.0e-6', 'USE_KH_IN_MEKE = True', &
               merge('MEKE_GEOMETRIC_ANSWER_DATE = 20180101', 'MEKE_GEOMETRIC_ANSWER_DATE = 20250101', id == 1)]), &
               [0.0, 0.0, 0.0, 0.0], 0.5, 3, .true.)
    allocate(st%MEKE%Kh(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=0.0)
    allocate(st%MEKE%Kh_diff(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=0.0)
    allocate(st%MEKE%MEKE(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=0.0)
    allocate(st%MEKE%Rd_dx_h(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=-1.0)
    allocate(st%MEKE%Le(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=1.0e4*fx%US%m_to_L)
    do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
      st%MEKE%MEKE(i,j) = (0.01 + 0.002*real(j))*fx%US%m_s_to_L_T**2
    enddo ; enddo
    call run_varmix(fx, st)
    ! The diffusivity for the MEKE is only found when averaging is enabled
    call enable_averaging(dt_s*fx%US%s_to_T, fx%Time, fx%diag)
    call run_gm(fx, st)
    call disable_averaging(fx%diag)
    call read_kh(fx, st, kh_u, kh_v)
    do j=fx%G%jsc,fx%G%jec ; do I1=fx%G%isc-1,fx%G%iec
      snm = st%VM%SN_u(I1,j)*fx%US%s_to_T
      want = 100.0 + 0.1 * (0.01 + 0.002*real(j)) / (snm + 1.0e-6) * fx%G%OBCmaskCu(I1,j)
      call check_real(error, kh_u(I1,j,2), want, thr=1.0e-9*want, &
                      more="zonal diffusivity at "//int_str(I1)//","//int_str(j))
    enddo ; enddo
    do J1=fx%G%jsc,fx%G%jec-1 ; do i=fx%G%isc,fx%G%iec
      snm = st%VM%SN_v(i,J1)*fx%US%s_to_T
      want = 100.0 + 0.1 * (0.01 + 0.002*(real(J1)+0.5)) / (snm + 1.0e-6) * fx%G%OBCmaskCv(i,J1)
      call check_real(error, kh_v(i,J1,2), want, thr=1.0e-9*want, &
                      more="meridional diffusivity at "//int_str(i)//","//int_str(J1))
    enddo ; enddo
    ! The diffusivity of the MEKE from the mean of the S*N at the four faces
    i = fx%G%isc+1 ; j = fx%G%jsc+1
    snm = 0.25*((st%VM%SN_u(i,j)+st%VM%SN_u(i-1,j)) + (st%VM%SN_v(i,j)+st%VM%SN_v(i,j-1))) * fx%US%s_to_T
    kh_a = 0.1 * (0.01 + 0.002*real(j)) / (snm + 1.0e-6)
    call check_real(error, st%MEKE%Kh(i,j)*fx%US%L_to_m**2*fx%US%s_to_T, kh_a, thr=1.0e-9*kh_a, &
                    more="the MEKE diffusivity is set from S*N")
    call check_real(error, st%MEKE%Rd_dx_h(i,j), st%VM%Rd_dx_h(i,j), thr=0.0, more="Rd/dx is passed to the MEKE")
    call check(error, st%MEKE%Kh_diff(i,j) > 0.0, .true., more="the diffusivity for MEKE is set")
    call finish(fx, st)
  enddo
end subroutine test_geometric

!> Check the FGNV streamfunction, which with no smoothing (FGNV_FILTER_SCALE = 0) is the same as the usual one,
!! and otherwise has no net transport in a column (a streamfunction that vanishes at the surface and bottom) and
!! a weaker transport that is smoother in the vertical
subroutine test_fgnv(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(gm_state), target :: st
  real, allocatable :: uh1(:,:,:) ! The transports of the usual streamfunction [H L2 T-1]
  real :: tot, rough(3) ! The largest net column transport [H L2 T-1] and the roughness of the transports
                         ! of each case, the sum over faces of the squared differences of adjacent layers [H2 L4 T-2]
  real :: nrm(3) ! The sum over faces and layers of the squared transports of each case [H2 L4 T-2]
  integer :: ic, I1, j, k

  rough(:) = 0.0 ; nrm(:) = 0.0
  do ic=1,4
    select case (ic)
      case (1) ; call setup(fx, st, "gm_fgnv1", std_lines(1.0e3, [character(len=60) :: &
                            'USE_VARIABLE_MIXING = True']), [0.0, 0.0, 0.0, 0.0], 0.5, 3, .true.)
      case (2) ; call setup(fx, st, "gm_fgnv2", std_lines(1.0e3, [character(len=60) :: &
                            'USE_VARIABLE_MIXING = True', 'KHTH_USE_FGNV_STREAMFUNCTION = True', &
                            'FGNV_FILTER_SCALE = 0.0']), [0.0, 0.0, 0.0, 0.0], 0.5, 3, .true.)
      case (3) ; call setup(fx, st, "gm_fgnv3", std_lines(1.0e3, [character(len=60) :: &
                            'USE_VARIABLE_MIXING = True', 'KHTH_USE_FGNV_STREAMFUNCTION = True', &
                            'FGNV_FILTER_SCALE = 1.0']), [0.0, 0.0, 0.0, 0.0], 0.5, 3, .true.)
      case (4) ; call setup(fx, st, "gm_fgnv4", std_lines(1.0e3, [character(len=60) :: &
                            'USE_VARIABLE_MIXING = True', 'KHTH_USE_FGNV_STREAMFUNCTION = True', &
                            'FGNV_FILTER_SCALE = 100.0']), [0.0, 0.0, 0.0, 0.0], 0.5, 3, .true.)
    end select
    call run_varmix(fx, st)
    call run_gm(fx, st)
    tot = 0.0
    do j=fx%G%jsc,fx%G%jec ; do I1=fx%G%isc-1,fx%G%iec
      tot = max(tot, abs(sum(st%CDp%uhGM(I1,j,:))))
      if (ic > 1) then
        do k=2,fx%GV%ke
          rough(ic-1) = rough(ic-1) + (st%CDp%uhGM(I1,j,k) - st%CDp%uhGM(I1,j,k-1))**2
        enddo
        nrm(ic-1) = nrm(ic-1) + sum(st%CDp%uhGM(I1,j,:)**2)
      endif
    enddo ; enddo
    call check_real(error, tot, 0.0, thr=1.0e-12*maxval(abs(st%CDp%uhGM)), &
                    more="case "//int_str(ic)//": the streamfunction vanishes at the bottom")
    if (ic == 1) then
      uh1 = st%CDp%uhGM
      call check(error, maxval(abs(uh1)) > 0.0, .true., more="there is a transport")
    elseif (ic == 2) then
      call check_real(error, maxval(abs(st%CDp%uhGM - uh1)), 0.0, thr=1.0e-9*maxval(abs(uh1)), &
                      more="no filtering gives the usual transport")
    else
      call check(error, maxval(abs(st%CDp%uhGM)) < maxval(abs(uh1)), .true., &
                 more="case "//int_str(ic)//": the filtered transport is weaker")
      ! The roughness is compared after dividing by the size of the transport, as a filter that only reduced the
      ! transport would also reduce the roughness.
      call check(error, rough(ic-1)/nrm(ic-1) < rough(1)/nrm(1), .true., &
                 more="case "//int_str(ic)//": the filtered transport is smoother in the vertical")
    endif
    call finish(fx, st)
  enddo
end subroutine test_fgnv

!> Check the tridiagonal solver of the streamfunction by multiplying the solution by the matrix of the equation
!! that it solves: at an interior interface K, N2(K) * (psi(K) - psi_in(K)) = c2(K-1) * (psi(K-1) - psi(K))
!! + c2(K) * (psi(K+1) - psi(K)), with psi = 0 at the surface and bottom, which becomes the input at all of the
!! interfaces for c2 = 0, and decays toward zero in the interior with strong coupling
subroutine test_solver(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  integer, parameter :: nk = 6 ! The number of layers
  real :: c2(nk), hN2(nk+1), sfn(nk+1), sfn_in(nk+1) ! The wave speed term, N2 term, solution and input [arbitrary]
  real :: resid ! The largest residual of the equation [arbitrary]
  integer :: K

  hN2 = [0.0, 2.0, 1.0, 3.0, 0.5, 1.5, 0.0]
  sfn_in = [0.0, 1.0, -2.0, 0.5, 3.0, 1.0, 0.0]
  c2 = [1.0, 0.5, 2.0, 1.0, 0.25, 1.5]
  sfn = sfn_in
  call streamfn_solver(nk, c2, hN2, sfn)
  call check_real(error, sfn(1), 0.0, thr=0.0, more="the streamfunction is zero at the surface")
  call check_real(error, sfn(nk+1), 0.0, thr=0.0, more="the streamfunction is zero at the bottom")
  resid = 0.0
  do K=2,nk
    resid = max(resid, abs(hN2(K)*(sfn(K) - sfn_in(K)) - (c2(K-1)*(sfn(K-1) - sfn(K)) + c2(K)*(sfn(K+1) - sfn(K)))))
  enddo
  call check_real(error, resid, 0.0, thr=1.0e-13, more="the solution satisfies the tridiagonal equation")
  sfn = sfn_in ; c2 = 0.0
  call streamfn_solver(nk, c2, hN2, sfn)
  call check_real(error, maxval(abs(sfn - sfn_in)), 0.0, thr=1.0e-14, more="no coupling returns the input")
  sfn = sfn_in ; c2 = 1.0e6
  call streamfn_solver(nk, c2, hN2, sfn)
  call check(error, maxval(abs(sfn)) < 1.0e-4*maxval(abs(sfn_in)), .true., more="strong coupling gives a small result")
end subroutine test_solver

!> Check the detangling of jagged layers, which adds to the diffusivity of the interfaces where the layers are
!! jagged, with a checkerboard thickness, up to the diffusive CFL limit, and not where the layer thicknesses are
!! smooth.  A layered state shows the diffusivity directly, as its streamfunction is the diffusivity times the slope
!! of the interface, so the diffusivity at an interface is recovered from the sum of the transports below it.
subroutine test_detangle(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(gm_state), target :: st
  real :: kh_eff(0:2), kh_min(0:2), kh_max(0:2) ! The mean, smallest and largest diffusivities at interface 2 [m2 s-1]
  real :: cfl, sfn, slope, dym ! The CFL limit [m2 s-1], the streamfunction [m3 s-1], slope [nondim], dy [m]
  integer :: ic, j, I1, k, n

  cfl = 0.25*0.8 / (dt_s * 2.0/(1.0e5)**2)
  do ic=0,3
    select case (ic)
      case (0) ; call setup(fx, st, "gm_detangle0", std_lines(100.0, [character(len=60) :: 'DEBUG = False']), &
                            [150.0, 0.0, 150.0, 0.0], 0.0, 2, .false.)
      case (1) ; call setup(fx, st, "gm_detangle1", std_lines(100.0, [character(len=60) :: &
                            'DETANGLE_INTERFACES = True']), [150.0, 0.0, 150.0, 0.0], 0.0, 2, .false.)
      case (2) ; call setup(fx, st, "gm_detangle2", std_lines(100.0, [character(len=60) :: &
                            'DETANGLE_INTERFACES = True', 'DETANGLE_TIMESCALE = 1.0e4']), &
                            [150.0, 0.0, 150.0, 0.0], 0.0, 2, .false.)
      case (3) ; call setup(fx, st, "gm_detangle3", std_lines(100.0, [character(len=60) :: &
                            'DETANGLE_INTERFACES = True']), [2.0, 2.0, 2.0, 2.0], 0.0, 1, .false.)
    end select
    call run_gm(fx, st)
    n = 0
    if (ic <= 2) then
      kh_min(ic) = 1.0e30 ; kh_max(ic) = 0.0 ; kh_eff(ic) = 0.0
    endif
    do j=fx%G%jsc,fx%G%jec ; do I1=fx%G%isc-1,fx%G%iec
      dym = fx%G%dyCu(I1,j)*fx%US%L_to_m
      slope = (eta_m(fx, st, 2, I1+1, j) - eta_m(fx, st, 2, I1, j)) / (fx%G%dxCu(I1,j)*fx%US%L_to_m)
      ! The streamfunction at interface 2 is the sum of the transports in the layers below it
      sfn = 0.0
      do k=2,fx%GV%ke ; sfn = sfn + st%CDp%uhGM(I1,j,k)*st%uh_conv ; enddo
      if (ic <= 2) then
        sfn = -sfn / (dym*slope) ! The diffusivity [m2 s-1]
        kh_min(ic) = min(kh_min(ic), sfn) ; kh_max(ic) = max(kh_max(ic), sfn) ; kh_eff(ic) = kh_eff(ic) + sfn
        n = n + 1
      else
        call check_real(error, -sfn / (dym*slope), 100.0, thr=1.0e-9*100.0, &
                        more="smooth layers have the background diffusivity at "//int_str(I1)//","//int_str(j))
      endif
    enddo ; enddo
    if (ic <= 2) kh_eff(ic) = kh_eff(ic) / real(n)
    call finish(fx, st)
  enddo
  call check_real(error, kh_min(0), 100.0, thr=1.0e-9*100.0, &
                  more="without detangling the diffusivity is the background")
  call check_real(error, kh_max(0), 100.0, thr=1.0e-9*100.0, &
                  more="without detangling the diffusivity is the background")
  call check(error, kh_min(1) >= 100.0*(1.0 - 1.0e-9), .true., more="detangling does not reduce the diffusivity")
  call check(error, kh_max(1) <= cfl*(1.0 + 1.0e-9), .true., more="detangling does not exceed the CFL limit")
  call check(error, kh_max(1) > 101.0, .true., more="detangling increases the diffusivity of jagged layers")
  call check(error, kh_eff(2) < kh_eff(1), .true., more="a long detangling timescale gives less diffusivity")
  call check(error, kh_eff(2) > kh_eff(0), .true., more="a long detangling timescale still adds diffusivity")
end subroutine test_detangle

!> The sum over the u faces of the domain of the squared slope of the density surfaces at interface K [nondim]
real function slope_sq_sum(fx, st, K)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(gm_state),          intent(in) :: st !< The state
  integer,                 intent(in) :: K  !< The interface index
  integer :: I1, j

  slope_sq_sum = 0.0
  do j=fx%G%jsc,fx%G%jec ; do I1=fx%G%isc,fx%G%iec
    slope_sq_sum = slope_sq_sum + (sfn_u(fx, st, K, I1, j, 1.0, .true.) / (fx%G%dyCu(I1,j)*fx%US%L_to_m))**2
  enddo ; enddo
end function slope_sq_sum

!> Check the energy source of the MEKE from the GM, in its streamfunction form and its alternate form, which has no
!! potential energy changes from the interface heights.  For flat interfaces with zonal density gradients, the
!! rate of release of potential energy of the domain is -g * kappa * area * sum over interfaces of drho * sum over u
!! faces of S**2 (from rho0 * h * N**2 * S**2 * kappa for h N**2 = g drho / rho0 and the average of S**2 at the
!! faces on the two sides of a cell), and the alternate form is documented as -0.25 * rho0 * kappa * h N**2 times
!! the sum of S**2 of the faces of the cell, so it is half of this for slopes in one direction.  The answer date
!! only changes the order of the sums, and the work bug only the sign of the top layer in the streamfunction form.
subroutine test_gm_src(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(gm_state), target :: st
  real, parameter :: kh = 1.0e3 ! The diffusivity [m2 s-1]
  real :: src(4) ! The domain integral of the energy sources of the cases [W]
  real :: gmks, phys, area, w ! Gravity [m s-2], the physical energy release [W], a cell area [m2], a sum [kg m-3]
  integer :: ic, i, j, K1

  do ic=1,4
    select case (ic)
      case (1) ; call setup(fx, st, "gm_src1", std_lines(kh, [character(len=60) :: 'USE_GM_WORK_BUG = False']), &
                            [0.0, 0.0, 0.0, 0.0], 0.5, 3, .true.)
      case (2) ; call setup(fx, st, "gm_src2", std_lines(kh, [character(len=60) :: 'USE_GM_WORK_BUG = True']), &
                            [0.0, 0.0, 0.0, 0.0], 0.5, 3, .true.)
      case (3) ; call setup(fx, st, "gm_src3", std_lines(kh, [character(len=60) :: 'MEKE_GM_SRC_ALT = True']), &
                            [0.0, 0.0, 0.0, 0.0], 0.5, 3, .true.)
      case (4) ; call setup(fx, st, "gm_src4", std_lines(kh, [character(len=60) :: 'MEKE_GM_SRC_ALT = True', &
                            'MEKE_GM_SRC_ANSWER_DATE = 20230101']), [0.0, 0.0, 0.0, 0.0], 0.5, 3, .true.)
    end select
    allocate(st%MEKE%GM_src(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=0.0)
    call run_gm(fx, st)
    src(ic) = 0.0
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      src(ic) = src(ic) + (st%MEKE%GM_src(i,j) * fx%US%RZ3_T3_to_W_m2*fx%US%L_to_Z**2) * &
                          (fx%G%areaT(i,j)*fx%US%L_to_m**2)
    enddo ; enddo
    if (ic == 1) then
      gmks = fx%GV%g_Earth_Z_T2 * fx%US%Z_to_m * fx%US%s_to_T**2
      area = fx%G%areaT(fx%G%isc,fx%G%jsc) * fx%US%L_to_m**2
      w = 0.0
      do K1=2,fx%GV%ke
        w = w + drho_at(fx, st, K1, .true.) * slope_sq_sum(fx, st, K1)
      enddo
      phys = -gmks * kh * area * w
    endif
    call finish(fx, st)
  enddo
  call check(error, phys < 0.0, .true., more="the expected release of potential energy is negative")
  call check_real(error, src(1), phys, thr=1.0e-4*abs(phys), more="the GM source is the release of potential energy")
  call check_real(error, src(3), 0.5*phys, thr=1.0e-4*abs(phys), more="the alternate GM source is as documented")
  call check_real(error, src(4), src(3), thr=1.0e-10*abs(src(3)), more="the answer date only changes the arithmetic")
  call check(error, abs(src(2) - src(1)) > 1.0e-6*abs(src(1)), .true., more="the work bug changes the source")
end subroutine test_gm_src

!> Check the SKEB dissipation from the GM work, whose thickness-weighted vertical sum is -skeb_gm_coef times the
!! work of the GM
subroutine test_skeb(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(gm_state), target :: st
  real :: diss, work ! The sum of the dissipation over a column and the GM work [R Z L2 T-3 ~> W m-2]
  integer :: i, j, k, ic

  do ic=1,2
    ! The second case has no stored slopes
    if (ic == 1) call setup(fx, st, "gm_skeb1", std_lines(1.0e3, [character(len=60) :: 'USE_VARIABLE_MIXING = True', &
               'KHTH_USE_EBT_STRUCT = True', 'USE_STORED_SLOPES = True', 'KHTH_SLOPE_CFF = 0.1', &
               'USE_SIMPLER_EADY_GROWTH_RATE = True']), [0.0, 0.0, 0.0, 0.0], 0.5, 3, .true.)
    if (ic == 2) call setup(fx, st, "gm_skeb2", std_lines(1.0e3, [character(len=60) :: 'USE_VARIABLE_MIXING = True', &
               'KHTH_USE_EBT_STRUCT = True']), [0.0, 0.0, 0.0, 0.0], 0.5, 3, .true.)
    allocate(st%MEKE%GM_src(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=0.0)
    allocate(st%STOCH%skeb_diss(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,fx%GV%ke), source=0.0)
    st%STOCH%skeb_use_gm = .true. ; st%STOCH%skeb_gm_coef = 0.5
    call run_varmix(fx, st)
    call run_gm(fx, st)
    call check(error, maxval(abs(st%MEKE%GM_src)) > 0.0, .true., more="there is GM work")
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      diss = 0.0
      do k=1,fx%GV%ke
        diss = diss + st%STOCH%skeb_diss(i,j,k) * st%h(i,j,k)
      enddo
      ! The thicknesses have changed by the diffusion, so compare with a loose tolerance
      work = st%MEKE%GM_src(i,j)
      call check_real(error, (diss*fx%GV%H_to_RZ) / (-0.5*work), 1.0, thr=1.0e-3, &
                      more="case "//int_str(ic)//": SKEB dissipation at "//int_str(i)//","//int_str(j))
    enddo ; enddo
    call finish(fx, st)
  enddo
end subroutine test_skeb

!> Check that the Stanley parameterization, which adds corrections of the temperature variance with the second
!! derivative of the density with temperature, has no effect with a linear equation of state
subroutine test_stanley(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(gm_state), target :: st
  real, allocatable :: uh1(:,:,:) ! The transports without the parameterization [H L2 T-1]
  real, allocatable, target :: varT(:,:,:) ! The temperature variance [C2 ~> degC2]
  real, allocatable, target :: p_surf(:,:)   ! The surface pressure [R L2 T-2 ~> Pa]
  integer :: ic

  do ic=1,2
    call setup(fx, st, "gm_stanley"//int_str(ic), std_lines(1.0e3, [character(len=60) :: &
               flag('USE_STANLEY_GM', ic == 1), 'STOCH_EOS = True']), &
               [0.0, 0.0, 0.0, 0.0], 0.5, 3, .true.)
    allocate(varT(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,fx%GV%ke), source=0.5)
    allocate(p_surf(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=1.0e5*fx%US%Pa_to_RL2_T2)
    st%tv%varT => varT ; st%tv%p_surf => p_surf
    call run_gm(fx, st)
    if (ic == 1) then
      uh1 = st%CDp%uhGM
    else
      call check(error, maxval(abs(uh1)) > 0.0, .true., more="there is a transport")
      call check_real(error, maxval(abs(st%CDp%uhGM - uh1)), 0.0, thr=1.0e-12*maxval(abs(uh1)), &
                      more="the temperature variance has no effect with a linear equation of state")
    endif
    nullify(st%tv%varT, st%tv%p_surf) ; deallocate(varT, p_surf)
    call finish(fx, st)
  enddo
end subroutine test_stanley

!> Check that the debugging checksums do not change the results
subroutine test_debug(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(gm_state), target :: st
  real, allocatable :: uh1(:,:,:), h1(:,:,:) ! The transports [H L2 T-1 ~> m3 s-1 or kg s-1] and thicknesses
                                            ! [H ~> m or kg m-2] without debugging
  integer :: ic

  do ic=1,4
    call setup(fx, st, "gm_debug"//int_str(ic), std_lines(1.0e3, [character(len=60) :: &
               flag('DEBUG', mod(ic,2) == 0), 'MEKE_GM_SRC_ALT = True', &
               merge('RESOLN_SCALED_KHTH = True ', 'RESOLN_SCALED_KHTH = False', ic > 2), &
               'USE_VARIABLE_MIXING = True', 'USE_STORED_SLOPES = True', 'USE_SIMPLER_EADY_GROWTH_RATE = True', &
               'KHTH_SLOPE_CFF = 0.1']), [2.0, 2.0, 2.0, 2.0], 0.5, 1, .true.)
    allocate(st%MEKE%GM_src(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=0.0)
    call run_varmix(fx, st)
    call run_gm(fx, st)
    if (mod(ic,2) == 1) then
      uh1 = st%CDp%uhGM ; h1 = st%h
    else
      ! The resolution function scales the diffusivity away in the second pair of cases
      if (ic == 2) call check(error, maxval(abs(uh1)) > 0.0, .true., more="there is a transport")
      call check_real(error, maxval(abs(st%CDp%uhGM - uh1)) + maxval(abs(st%h - h1)), 0.0, thr=0.0, &
                      more="case "//int_str(ic)//": debugging does not change the results")
    endif
    call finish(fx, st)
  enddo
end subroutine test_debug

!> Check that the diagnostics are registered and posted and that posting them does not change the results
subroutine test_diagnostics(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(gm_state), target :: st
  real, allocatable :: uh1(:,:,:), vh1(:,:,:), h1(:,:,:) ! The transports [H L2 T-1 ~> m3 s-1 or kg s-1] and
                                                        ! thicknesses [H ~> m or kg m-2] with the diagnostics
  integer :: ipass

  call setup(fx, st, "gm_diags", std_lines(1.0e3, [character(len=60) :: 'USE_VARIABLE_MIXING = True', &
             'USE_MEKE = True', 'MEKE_GM_SRC_ALT = False']), [2.0, 2.0, 2.0, 2.0], 0.5, 1, .true.)
  call check(error, st%CS%id_uhGM > 0 .and. st%CS%id_vhGM > 0 .and. st%CS%id_GMwork > 0, .true., &
             more="the transports and the work are registered")
  call check(error, st%CS%id_KH_u > 0 .and. st%CS%id_KH_v > 0 .and. st%CS%id_KH_t > 0 .and. &
             st%CS%id_KH_u1 > 0 .and. st%CS%id_KH_v1 > 0 .and. st%CS%id_KH_t1 > 0, .true., &
             more="the diffusivities are registered")
  call check(error, st%CS%id_slope_x > 0 .and. st%CS%id_slope_y > 0 .and. st%CS%id_sfn_x > 0 .and. &
             st%CS%id_sfn_y > 0 .and. st%CS%id_sfn_unlim_x > 0 .and. st%CS%id_sfn_unlim_y > 0, .true., &
             more="the slopes and streamfunctions are registered")
  call check(error, allocated(st%CS%GMwork) .and. allocated(st%CS%diagSlopeX) .and. allocated(st%CS%diagSlopeY), &
             .true., more="the diagnostic arrays are allocated")
  allocate(st%MEKE%GM_src(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=0.0)
  allocate(st%MEKE%Kh_diff(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=0.0)
  st%CS%Use_KH_in_MEKE = .true. ; st%CS%MEKE_min_depth_diff = 1.0*fx%GV%m_to_H
  call run_varmix(fx, st)
  do ipass=1,2
    if (ipass == 2) then
      st%CS%id_uhGM = -1 ; st%CS%id_vhGM = -1 ; st%CS%id_GMwork = -1 ; st%CS%id_KH_u = -1 ; st%CS%id_KH_v = -1
      st%CS%id_KH_t = -1 ; st%CS%id_KH_u1 = -1 ; st%CS%id_KH_v1 = -1 ; st%CS%id_KH_t1 = -1
      st%CS%id_slope_x = -1 ; st%CS%id_slope_y = -1 ; st%CS%id_sfn_x = -1 ; st%CS%id_sfn_y = -1
      st%CS%id_sfn_unlim_x = -1 ; st%CS%id_sfn_unlim_y = -1
      st%h = st%h0 ; st%uhtr = 0.0 ; st%vhtr = 0.0
    endif
    call enable_averaging(dt_s*fx%US%s_to_T, fx%Time, fx%diag)
    call run_gm(fx, st)
    call disable_averaging(fx%diag)
    if (ipass == 1) then
      uh1 = st%CDp%uhGM ; vh1 = st%CDp%vhGM ; h1 = st%h
    endif
  enddo
  call check(error, maxval(abs(uh1)) > 0.0, .true., more="there is a transport")
  call check_real(error, maxval(abs(st%CDp%uhGM - uh1)) + maxval(abs(st%CDp%vhGM - vh1)) + maxval(abs(st%h - h1)), &
                  0.0, thr=0.0, more="the diagnostics do not change the results")
  call finish(fx, st)
end subroutine test_diagnostics

end module MOM_thickness_diffuse_tests
