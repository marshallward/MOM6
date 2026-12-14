! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the variable mixing coefficients (VarMix): the initialization, the resolution function, the depth
!! function, the vertical structure functions, and the isopycnal slope functions that are used in Visbeck et al.
!! style diffusivities, the Eady growth rate and the QG Leith viscosity.
!!
!! The tests run on the shared grid of the test fixture, which a driver sets to a 6 x 6 x 5 Cartesian beta-plane
!! with 100 km cells and 3 halo points.  The model state has five 200 m thick layers with a linear equation of
!! state, rho = 1000 - 0.2 T + 0.8 S, in which the density of each layer is rho_top plus the density steps between
!! the layers (1.0, 0.5, 2.0 and 1.5 kg m-3 below the first interface) plus a density that changes by a fixed
!! amount per grid cell in the zonal and meridional directions.  With flat layers and layer-wise horizontal
!! density gradients the isopycnal slope at each interface is known in closed form, because the density gradient
!! along a layer, gr/dx, and the vertical density gradient, drho/dz, give S = r / sqrt(1 + r**2) with
!! r = (gr/dx) / (drho/dz).  Expected values are calculated in MKS units from the formulas that are documented in
!! the module, from limiting cases or from the wave speed solutions that are known analytically, and are compared
!! with results converted to MKS units, so that a run with dimensional rescaling tests dimensional consistency.
module MOM_lateral_mixing_coeffs_tests

use MOM_diag_mediator, only : enable_averaging, disable_averaging
use MOM_EOS, only : EOS_type, EOS_init
use MOM_lateral_mixing_coeffs, only : VarMix_CS, VarMix_init, VarMix_end, calc_slope_functions
use MOM_lateral_mixing_coeffs, only : calc_resoln_function, calc_depth_function, calc_QG_slopes
use MOM_lateral_mixing_coeffs, only : calc_QG_Leith_viscosity, calc_sqg_struct
use MOM_MEKE_types, only : MEKE_type
use MOM_open_boundary, only : ocean_OBC_type
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_test_fixture, only : shared_grid_copy, save_shared_grid, restore_shared_grid
use MOM_testdrive_utils, only : check, check_real, check_real_array
use MOM_variables, only : thermo_var_ptrs
use MOM_wave_speed, only : wave_speed
use testdrive, only : error_type, new_unittest, unittest_type, to_string

implicit none ; private

public :: collect_tests, collect_diag_tests, collect_nonbous_tests

real, parameter :: dz_m = 200.0      !< The thickness of each layer [m]
real, parameter :: rho_top = 1025.0  !< The density of the top layer, before any horizontal variations [kg m-3]
real, parameter :: drho_k(4) = [1.0, 0.5, 2.0, 1.5] !< The density steps below the interfaces K=2 to 5 [kg m-3]
real, parameter :: depth_m = 1000.0  !< The depth of the flat bottom of the fixture grid [m]
real, parameter :: pi = 4.0 * atan(1.0) !< The ratio of the circumference of a circle to its diameter [nondim]
character(len=60), parameter :: eos_lines(4) = [ character(len=60) :: 'EQN_OF_STATE = "LINEAR"', &
    'RHO_T0_S0 = 1000.', 'DRHO_DT = -0.2', 'DRHO_DS = 0.8' ] !< The parameters of the linear equation of
                       !! state, in which the density of a layer is 1000 - 0.2 T + 0.8 S [kg m-3]

!> The model state and the control structure that a test uses
type :: vm_state
  type(EOS_type) :: EOS                    !< The equation of state
  type(thermo_var_ptrs) :: tv              !< The thermodynamic state
  type(MEKE_type) :: MEKE                  !< The MEKE variables, of which only the eddy length scale is used
  type(VarMix_CS) :: CS                    !< The variable mixing control structure
  real, allocatable :: T(:,:,:)            !< Temperature [C ~> degC]
  real, allocatable :: S(:,:,:)            !< Salinity [S ~> ppt]
  real, allocatable :: h(:,:,:)            !< Layer thicknesses [H ~> m or kg m-2]
  real, allocatable :: varT(:,:,:)         !< The subgrid temperature variance [C2 ~> degC2]
end type vm_state

contains

!> Collect the tests of the variable mixing coefficients
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("init with no variable mixing", test_init_off), &
    new_unittest("init of the Visbeck and Eady growth rate parameters", test_init_visbeck), &
    new_unittest("init of the resolution function parameters", test_init_resoln), &
    new_unittest("resolution functions follow 1 / (1 + (alpha Rd / dx)**p)", test_resoln_function), &
    new_unittest("EBT structures, powers and wave speeds", test_ebt_struct), &
    new_unittest("SQG structure functions", test_sqg_struct), &
    new_unittest("SQG structure with interpolated stratification", test_sqg_interpolated), &
    new_unittest("flat isopycnals give no slopes or growth rate", test_flat_isopycnals), &
    new_unittest("slopes and the simpler Eady growth rate of tilted isopycnals", test_eady_simpler), &
    new_unittest("Eady growth rate depth scale and cropping weights", test_eady_weights), &
    new_unittest("old Visbeck coefficients of tilted isopycnals", test_visbeck_old), &
    new_unittest("Eady growth rate from the interface heights alone", test_just_e), &
    new_unittest("resolution function at open boundary faces", test_obc_resoln), &
    new_unittest("old Visbeck coefficients with open boundary faces", test_obc_visbeck), &
    new_unittest("depth scaling function", test_depth_function), &
    new_unittest("QG slopes", test_qg_slopes), &
    new_unittest("QG Leith viscosity", test_qg_leith), &
    new_unittest("debugging checksums do not change results", test_debug) ]
end subroutine collect_tests

!> Collect the tests that are run with the non-Boussinesq equations, in which the QG Leith viscosity uses
!! thicknesses in kg m-2 and the ratio of the mass to the height of the layers to convert between them
subroutine collect_nonbous_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("QG Leith viscosity", test_qg_leith) ]
end subroutine collect_nonbous_tests

!> Collect the test of the diagnostics, which has to be run by a driver that requests the diagnostics
subroutine collect_diag_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("diagnostics are registered, posted and do not change the results", test_diagnostics) ]
end subroutine collect_diag_tests

! ----------------------------------------------------------------------------------------------------------------
!  Helpers
! ----------------------------------------------------------------------------------------------------------------

!> A parameter line that sets a logical parameter
function flag(name, on) result(line)
  character(len=*), intent(in) :: name !< The name of the parameter
  logical,          intent(in) :: on   !< The value of the parameter
  character(len=60) :: line !< The line of MOM_input text

  line = trim(name)//merge(" = True ", " = False", on)
end function flag

!> Allocate the state, set up its equation of state and fill it with flat layers that are dz_m thick and that
!! have a density of rho_top plus the steps drho between layers plus gx * (i - isc) + gy * (j - jsc).
subroutine set_state(fx, st, gx, gy, drho, use_EOS, dstep)
  type(test_fixture_type), intent(inout) :: fx  !< The model setup, whose grid has its halo depths filled in
  type(vm_state), target,  intent(inout) :: st  !< The state, which is allocated here
  real,                    intent(in)    :: gx  !< The zonal density change per grid cell [kg m-3]
  real,                    intent(in)    :: gy  !< The meridional density change per grid cell [kg m-3]
  real,          optional, intent(in)    :: drho(4) !< The density steps between layers, by default drho_k [kg m-3]
  logical,       optional, intent(in)    :: use_EOS !< If false, do not point the thermodynamics at the
                                                    !! equation of state, by default true
  real,          optional, intent(in)    :: dstep   !< The change per grid cell in the zonal direction of the density
                                                    !! of all layers below the second [kg m-3]
  ! Local variables
  real :: dr(4)  ! The density steps between layers [kg m-3]
  real :: rho_k  ! The density of a layer [kg m-3]
  logical :: eos ! True if the equation of state is used
  integer :: i, j, k, isd, ied, jsd, jed, nz

  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed ; nz = fx%GV%ke
  ! The shared grid has no bathymetry in the halo rows to the north and south, although the interface heights
  ! (and so the slopes) depend on it there, so fill the halos with the flat depth of the interior.
  fx%G%bathyT(:,:) = depth_m * fx%US%m_to_Z
  ! The shared vertical grid does not have a maximum depth, which a zero depth scale of the Eady growth rate uses.
  fx%GV%max_depth = depth_m * fx%US%m_to_Z
  ! Release anything that a previous case left in the state
  if (allocated(st%T)) deallocate(st%T, st%S, st%h, st%varT)
  if (allocated(st%MEKE%Le)) deallocate(st%MEKE%Le)
  nullify(st%tv%eqn_of_state, st%tv%T, st%tv%S, st%tv%varT)
  dr = drho_k ; if (present(drho)) dr = drho
  eos = .true. ; if (present(use_EOS)) eos = use_EOS
  allocate(st%T(isd:ied,jsd:jed,nz), source=0.0)
  allocate(st%S(isd:ied,jsd:jed,nz), source=35.0*fx%US%ppt_to_S)
  allocate(st%h(isd:ied,jsd:jed,nz), source=dz_m*fx%GV%m_to_H)
  allocate(st%varT(isd:ied,jsd:jed,nz), source=0.0)
  do k=1,nz ; do j=jsd,jed ; do i=isd,ied
    rho_k = rho_top + sum(dr(1:k-1)) + gx*real(i-fx%G%isc) + gy*real(j-fx%G%jsc)
    if (present(dstep) .and. (k > 2)) rho_k = rho_k + dstep*real(i-fx%G%isc)
    ! The linear equation of state is rho = 1000 - 0.2 T + 0.8 S, with S = 35 ppt, so T = (1028 - rho) / 0.2.
    st%T(i,j,k) = ((1028.0 - rho_k) / 0.2) * fx%US%degC_to_C
  enddo ; enddo ; enddo
  if (eos) then
    call EOS_init(fx%PF, st%EOS, fx%US)
    st%tv%eqn_of_state => st%EOS
    st%tv%T => st%T ; st%tv%S => st%S
  endif
end subroutine set_state

!> Initialize the variable mixing control structure from the parameters of the fixture
subroutine init_varmix(fx, st)
  type(test_fixture_type), intent(inout) :: fx !< The model setup, with the parameters of the test
  type(vm_state),          intent(inout) :: st !< The state and control structure

  call VarMix_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, st%CS)
end subroutine init_varmix

!> The ratio of the gravitational acceleration to the Boussinesq reference density in MKS units [m4 s-2 kg-1]
real function g_over_rho0(fx)
  type(test_fixture_type), intent(in) :: fx !< The model setup

  g_over_rho0 = (fx%GV%g_Earth_Z_T2 * (fx%US%Z_to_m * fx%US%s_to_T**2)) / (fx%GV%Rho0 * fx%US%R_to_kg_m3)
end function g_over_rho0

!> The slope of the isopycnals at an interface in MKS units, from a density change of gr per grid cell of width
!! dxm along the layers and a vertical density step of drho across a distance dz_m, which is r / sqrt(1 + r**2)
!! with r = (gr/dxm) / (drho/dz_m).
real function sigma_slope(gr, dxm, drho)
  real, intent(in) :: gr   !< The density change per grid cell [kg m-3]
  real, intent(in) :: dxm  !< The grid spacing [m]
  real, intent(in) :: drho !< The vertical density step across the interface [kg m-3]
  real :: r ! The ratio of the horizontal to the vertical density gradients [nondim]

  r = (gr / dxm) / (drho / dz_m)
  sigma_slope = r / sqrt(1.0 + r**2)
end function sigma_slope

!> The vertical average of S*N, in MKS units [s-1], of the interfaces K=2 to 5 for density changes of gr per grid
!! cell of width dxm.  Each interface is weighted by w(K-1) in both the integral of S*N*dz and in the thickness
!! that the integral is divided by, where S*N*dz = S * sqrt(g/rho0 * drho * dz).
real function sn_column(fx, gr, dxm, w, square_weights)
  type(test_fixture_type), intent(in) :: fx  !< The model setup
  real,                    intent(in) :: gr  !< The density change per grid cell [kg m-3]
  real,                    intent(in) :: dxm !< The grid spacing [m]
  real,                    intent(in) :: w(4) !< The weights of the interfaces K=2 to 5 [nondim]
  logical,       optional, intent(in) :: square_weights !< If true, the weights in the integral of S*N*dz are
                                                       !! squared but those in the thickness are not, which is
                                                       !! what the meridional component has
  real :: tot ! The integral of S*N*dz [m s-1]
  real :: wn ! The weight of an interface in the integral of S*N*dz [nondim]
  integer :: n

  tot = 0.0
  do n=1,4
    wn = w(n)
    if (present(square_weights)) then ; if (square_weights) wn = w(n)**2 ; endif
    tot = tot + wn * sigma_slope(gr, dxm, drho_k(n)) * sqrt(g_over_rho0(fx) * drho_k(n) * dz_m)
  enddo
  sn_column = tot / (sum(w) * dz_m)
end function sn_column

!> The absolute value of the Coriolis parameter averaged to a tracer point in MKS units, as used for the SQG
!! structure
real function f_at_h(fx, i, j)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  integer,                 intent(in) :: i  !< The i-index of the tracer point
  integer,                 intent(in) :: j  !< The j-index of the tracer point

  f_at_h = 0.25 * ((abs(fx%G%CoriolisBu(i,j)) + abs(fx%G%CoriolisBu(i-1,j-1))) + &
                   (abs(fx%G%CoriolisBu(i-1,j)) + abs(fx%G%CoriolisBu(i,j-1)))) * fx%US%s_to_T
end function f_at_h

!> The resolution function at a point with an expected ratio of the deformation radius to the grid spacing, which
!! is 1 / (1 + (coef * Rd / dx)**p) or, for p of at least 100, a step that is 0 where coef * Rd / dx > 1.
real function resfn_expected(x, p)
  real,    intent(in) :: x !< The coefficient times the ratio of the deformation radius to the grid spacing [nondim]
  integer, intent(in) :: p !< The power in the resolution function

  if (p >= 100) then
    resfn_expected = merge(0.0, 1.0, x > 1.0)
  else
    resfn_expected = 1.0 / (1.0 + x**p)
  endif
end function resfn_expected

!> Check the values of S*N at u and v points when the zonal and meridional components are SNx and SNy [s-1].  Before
!! the final step each point has the component of its own direction, masked, and then each is combined with the
!! mean of the squares of the other component at the four surrounding points of the other type.
subroutine check_SN(error, fx, CS, SNx, SNy, label)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  type(test_fixture_type),       intent(in)    :: fx    !< The model setup
  type(VarMix_CS),               intent(in)    :: CS    !< The variable mixing structure
  real,                          intent(in)    :: SNx   !< The zonal component of S*N where it is not masked [s-1]
  real,                          intent(in)    :: SNy   !< The meridional component of S*N where unmasked [s-1]
  character(len=*),              intent(in)    :: label !< A description of the case
  ! Local variables
  real :: mcu(4), mcv(4) ! The u-point and v-point masks around a point of the other type [nondim]
  real :: expect ! The expected value [s-1]
  integer :: i, j, I1, J1

  do j=fx%G%jsc,fx%G%jec ; do I1=fx%G%isc-1,fx%G%iec
    i = I1 ; J1 = j
    mcv = [fx%G%OBCmaskCv(i,J1), fx%G%OBCmaskCv(i+1,J1-1), fx%G%OBCmaskCv(i+1,J1), fx%G%OBCmaskCv(i,J1-1)]
    expect = sqrt((fx%G%OBCmaskCu(I1,j) * SNx)**2 + 0.25 * sum(mcv) * SNy**2)
    call check_real(error, CS%SN_u(I1,j) * fx%US%s_to_T, expect, thr=1.0e-8*max(SNx, SNy, 1.0e-30), &
                    more=label//": SN_u at i="//to_string(I1)//" j="//to_string(j))
  enddo ; enddo
  do J1=fx%G%jsc-1,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    j = J1
    mcu = [fx%G%OBCmaskCu(i,j), fx%G%OBCmaskCu(i-1,j+1), fx%G%OBCmaskCu(i,j+1), fx%G%OBCmaskCu(i-1,j)]
    expect = sqrt((fx%G%OBCmaskCv(i,J1) * SNy)**2 + 0.25 * sum(mcu) * SNx**2)
    call check_real(error, CS%SN_v(i,J1) * fx%US%s_to_T, expect, thr=1.0e-8*max(SNx, SNy, 1.0e-30), &
                    more=label//": SN_v at i="//to_string(i)//" J="//to_string(J1))
  enddo ; enddo
end subroutine check_SN

! ----------------------------------------------------------------------------------------------------------------
!  Initialization
! ----------------------------------------------------------------------------------------------------------------

!> Check that a default initialization allocates and enables nothing, and that the calculations do nothing
subroutine test_init_off(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(vm_state), target :: st
  type(ocean_OBC_type), pointer :: OBC => NULL()

  call test_fixture_init(fx, "varmix_off", eos_lines)
  call set_state(fx, st, 0.5, 0.0)
  call init_varmix(fx, st)
  call check(error, st%CS%initialized, .true., more="the structure is marked as initialized")
  call check(error, st%CS%use_variable_mixing, .false., more="no variable mixing by default")
  call check(error, st%CS%calculate_Eady_growth_rate .or. st%CS%calculate_res_fns .or. st%CS%calculate_cg1 .or. &
             st%CS%calculate_Rd_dx .or. st%CS%calculate_depth_fns, .false., more="nothing is calculated by default")
  call check(error, allocated(st%CS%SN_u) .or. allocated(st%CS%Res_fn_h) .or. allocated(st%CS%cg1) .or. &
             allocated(st%CS%slope_x) .or. allocated(st%CS%sqg_struct) .or. allocated(st%CS%ebt_struct), .false., &
             more="no arrays are allocated by default")
  call calc_slope_functions(st%h, st%tv, 0.0, fx%G, fx%GV, fx%US, st%CS, OBC)
  call calc_resoln_function(st%h, st%tv, fx%G, fx%GV, fx%US, st%CS, st%MEKE, OBC, 0.0)
  call calc_depth_function(fx%G, st%CS)
  call check(error, allocated(st%CS%SN_u) .or. allocated(st%CS%Res_fn_h) .or. allocated(st%CS%Depth_fn_u), .false., &
             more="the calculations allocate nothing when nothing is selected")
  call VarMix_end(st%CS)
  call test_fixture_end(fx)
end subroutine test_init_off

!> Check the parameters of the Visbeck and Eady growth rate calculations and the squared length scales
subroutine test_init_visbeck(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(vm_state), target :: st
  integer :: i, j

  call test_fixture_init(fx, "varmix_visbeck", [ character(len=60) :: eos_lines, &
      'KHTH_SLOPE_CFF = 0.1', 'USE_STORED_SLOPES = True', 'USE_SIMPLER_EADY_GROWTH_RATE = True', &
      'VISBECK_L_SCALE = 2.0e4', 'VISBECK_MAX_SLOPE = 0.01', 'EADY_GROWTH_RATE_D_SCALE = 300.0', &
      'EADY_GROWTH_RATE_CROPPING_DISTANCE = 50.0', 'KD_SMOOTH = 2.0e-6' ])
  call set_state(fx, st, 0.5, 0.0)
  call init_varmix(fx, st)
  call check(error, st%CS%use_variable_mixing, .true., more="Visbeck mixing enables variable mixing")
  call check(error, st%CS%calculate_Eady_growth_rate, .true., more="the Eady growth rate is needed with KHTH_SLOPE_CFF")
  call check(error, st%CS%use_simpler_Eady_growth_rate, .true., more="the simpler Eady growth rate is selected")
  call check(error, allocated(st%CS%SN_u) .and. allocated(st%CS%SN_v) .and. allocated(st%CS%slope_x) .and. &
             allocated(st%CS%slope_y) .and. allocated(st%CS%L2u) .and. allocated(st%CS%L2v), .true., &
             more="the arrays that the Eady growth rate needs are allocated")
  call check_real(error, st%CS%Visbeck_S_max * fx%US%Z_to_L, 0.01, thr=1.0e-14, more="maximum slope is rescaled")
  call check_real(error, st%CS%Eady_GR_D_scale * fx%US%Z_to_m, 300.0, thr=1.0e-10, more="Eady depth scale [m]")
  call check_real(error, st%CS%cropping_distance * fx%US%Z_to_m, 50.0, thr=1.0e-10, more="cropping distance [m]")
  call check_real(error, st%CS%kappa_smooth * fx%GV%HZ_T_to_m2_s, 2.0e-6, thr=1.0e-18, &
                  more="smoothing diffusivity [m2 s-1]")
  call check_real(error, st%CS%Visbeck_L_scale * fx%US%L_to_m, 2.0e4, thr=1.0e-8, more="Visbeck length scale [m]")
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc-1,fx%G%iec
    call check_real(error, st%CS%L2u(i,j) * fx%US%L_to_m**2, 4.0e8, thr=1.0e-8, rel=.true., &
                    more="fixed length scale squared at u points [m2]")
  enddo ; enddo
  call VarMix_end(st%CS)
  call test_fixture_end(fx)

  ! A negative length scale is a factor that multiplies the grid cell area
  call test_fixture_init(fx, "varmix_visbeck_area", [ character(len=60) :: eos_lines, &
      'KHTR_SLOPE_CFF = 0.1', 'VISBECK_L_SCALE = -0.5' ])
  call set_state(fx, st, 0.5, 0.0)
  call init_varmix(fx, st)
  call check(error, st%CS%use_stored_slopes .or. st%CS%use_simpler_Eady_growth_rate, .false., &
             more="the stored slopes and simpler Eady growth rate are off by default")
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc-1,fx%G%iec
    call check_real(error, st%CS%L2u(i,j) * fx%US%L_to_m**2, 0.25 * fx%G%areaCu(i,j) * fx%US%L_to_m**2, &
                    thr=1.0e-10, rel=.true., more="length scale squared at u points is 0.25 of the area")
  enddo ; enddo
  do j=fx%G%jsc-1,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real(error, st%CS%L2v(i,j) * fx%US%L_to_m**2, 0.25 * fx%G%areaCv(i,j) * fx%US%L_to_m**2, &
                    thr=1.0e-10, rel=.true., more="length scale squared at v points is 0.25 of the area")
  enddo ; enddo
  call VarMix_end(st%CS)
  call test_fixture_end(fx)
end subroutine test_init_visbeck

!> Check the parameters and the metric terms of the resolution function
subroutine test_init_resoln(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(vm_state), target :: st
  real :: f2, d2, beta_expected ! The mean squared Coriolis parameter [s-2], the squared grid spacings [m2] and
                                ! the expected beta term [m s-1]
  integer :: i, j

  call test_fixture_init(fx, "varmix_resoln", [ character(len=60) :: eos_lines, &
      'RESOLN_SCALED_KH = True', 'RESOLN_SCALED_KHTH = True', 'KH_RES_SCALE_COEF = 2.0', 'KH_RES_FN_POWER = 4', &
      'GILL_EQUATORIAL_LD = False', 'VISC_RES_SCALE_COEF = 3.0', 'VISC_RES_FN_POWER = 6', &
      'VERY_SMALL_FREQUENCY = 1.0e-9' ])
  call set_state(fx, st, 0.5, 0.0)
  call init_varmix(fx, st)
  call check(error, st%CS%Resoln_scaling_used .and. st%CS%calculate_res_fns .and. st%CS%calculate_Rd_dx .and. &
             st%CS%calculate_cg1, .true., more="resolution scaling needs the wave speed, Rd/dx and functions")
  call check_real(error, st%CS%Res_coef_khth, 2.0, thr=0.0, more="KH_RES_SCALE_COEF")
  call check_real(error, st%CS%Res_coef_visc, 3.0, thr=0.0, more="VISC_RES_SCALE_COEF")
  call check(error, st%CS%Res_fn_power_khth, 4, more="KH_RES_FN_POWER")
  call check(error, st%CS%Res_fn_power_visc, 6, more="VISC_RES_FN_POWER")
  call check(error, st%CS%interpolate_Res_fn, .false., more="INTERPOLATE_RES_FN is false by default")
  call check(error, allocated(st%CS%Res_fn_h) .and. allocated(st%CS%Res_fn_q) .and. allocated(st%CS%Res_fn_u) .and. &
             allocated(st%CS%Res_fn_v) .and. allocated(st%CS%Rd_dx_h) .and. allocated(st%CS%cg1) .and. &
             allocated(st%CS%f2_dx2_u) .and. allocated(st%CS%beta_dx2_v), .true., &
             more="the resolution function arrays are allocated")
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    ! The metric terms are (dx**2 + dy**2) times the mean of f**2 over the four corners of the cell, or beta
    d2 = (fx%G%dxT(i,j)**2 + fx%G%dyT(i,j)**2) * fx%US%L_to_m**2
    f2 = 0.25 * ((fx%G%CoriolisBu(i,j)**2 + fx%G%CoriolisBu(i-1,j-1)**2) + &
                 (fx%G%CoriolisBu(i-1,j)**2 + fx%G%CoriolisBu(i,j-1)**2)) * fx%US%s_to_T**2
    call check_real(error, st%CS%f2_dx2_h(i,j) * fx%US%L_T_to_m_s**2, d2 * f2, thr=1.0e-10, rel=.true., &
                    more="f**2 dx**2 at tracer points")
    beta_expected = d2 * 1.0e-11
    call check_real(error, st%CS%beta_dx2_h(i,j) * fx%US%L_T_to_m_s, beta_expected, thr=1.0e-5, rel=.true., &
                    more="beta dx**2 at tracer points")
  enddo ; enddo
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc-1,fx%G%iec
    d2 = (fx%G%dxCu(i,j)**2 + fx%G%dyCu(i,j)**2) * fx%US%L_to_m**2
    f2 = 0.5 * (fx%G%CoriolisBu(i,j)**2 + fx%G%CoriolisBu(i,j-1)**2) * fx%US%s_to_T**2
    call check_real(error, st%CS%f2_dx2_u(i,j) * fx%US%L_T_to_m_s**2, d2 * f2, thr=1.0e-10, rel=.true., &
                    more="f**2 dx**2 at u points")
    call check_real(error, st%CS%beta_dx2_u(i,j) * fx%US%L_T_to_m_s, d2 * 1.0e-11, thr=1.0e-5, rel=.true., &
                    more="beta dx**2 at u points")
  enddo ; enddo
  do j=fx%G%jsc-1,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    d2 = (fx%G%dxCv(i,j)**2 + fx%G%dyCv(i,j)**2) * fx%US%L_to_m**2
    f2 = 0.5 * (fx%G%CoriolisBu(i,j)**2 + fx%G%CoriolisBu(i-1,j)**2) * fx%US%s_to_T**2
    call check_real(error, st%CS%f2_dx2_v(i,j) * fx%US%L_T_to_m_s**2, d2 * f2, thr=1.0e-10, rel=.true., &
                    more="f**2 dx**2 at v points")
    call check_real(error, st%CS%beta_dx2_v(i,j) * fx%US%L_T_to_m_s, d2 * 1.0e-11, thr=1.0e-5, rel=.true., &
                    more="beta dx**2 at v points")
  enddo ; enddo
  do j=fx%G%jsc-1,fx%G%jec ; do i=fx%G%isc-1,fx%G%iec
    d2 = (fx%G%dxBu(i,j)**2 + fx%G%dyBu(i,j)**2) * fx%US%L_to_m**2
    f2 = fx%G%CoriolisBu(i,j)**2 * fx%US%s_to_T**2
    call check_real(error, st%CS%f2_dx2_q(i,j) * fx%US%L_T_to_m_s**2, d2 * f2, thr=1.0e-10, rel=.true., &
                    more="f**2 dx**2 at q points")
    call check_real(error, st%CS%beta_dx2_q(i,j) * fx%US%L_T_to_m_s, d2 * 1.0e-11, thr=1.0e-5, rel=.true., &
                    more="beta dx**2 at q points")
  enddo ; enddo
  call VarMix_end(st%CS)
  call test_fixture_end(fx)

  ! With the Gill equatorial deformation radius the beta term is doubled, and with interpolation the
  ! viscosity parameters must match those for the thickness diffusivity.
  call test_fixture_init(fx, "varmix_resoln_gill", [ character(len=60) :: eos_lines, &
      'RESOLN_SCALED_KHTR = True', 'GILL_EQUATORIAL_LD = True', 'INTERPOLATE_RES_FN = True' ])
  call set_state(fx, st, 0.5, 0.0)
  call init_varmix(fx, st)
  call check(error, st%CS%interpolate_Res_fn, .true., more="INTERPOLATE_RES_FN is read")
  call check(error, st%CS%Res_fn_power_visc == 2 .and. st%CS%Res_fn_power_khth == 2, .true., &
             more="the default resolution function power is 2")
  call check_real(error, st%CS%Res_coef_visc, 1.0, thr=0.0, more="the default coefficient is 1")
  i = fx%G%isc ; j = fx%G%jsc
  d2 = (fx%G%dxT(i,j)**2 + fx%G%dyT(i,j)**2) * fx%US%L_to_m**2
  call check_real(error, st%CS%beta_dx2_h(i,j) * fx%US%L_T_to_m_s, 2.0 * d2 * 1.0e-11, thr=1.0e-5, rel=.true., &
                  more="the Gill form doubles beta dx**2")
  call VarMix_end(st%CS)
  call test_fixture_end(fx)
end subroutine test_init_resoln

! ----------------------------------------------------------------------------------------------------------------
!  Resolution function
! ----------------------------------------------------------------------------------------------------------------

!> Check the resolution function of a column with two water masses, whose first mode wave speed is known, for
!! a given coefficient, power and way of finding the values at velocity points.
subroutine resoln_case(error, name, coef, power, interp)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  character(len=*), intent(in) :: name   !< A name for the case
  real,             intent(in) :: coef   !< The resolution scale coefficient [nondim]
  integer,          intent(in) :: power  !< The power in the resolution function
  logical,          intent(in) :: interp !< If true, the function is interpolated from tracer points
  type(test_fixture_type), target :: fx
  type(vm_state), target :: st
  type(ocean_OBC_type), pointer :: OBC => NULL()
  real :: cgm, dxt, gp, h1, h2 ! The expected wave speed [m s-1], dx_term [m2 s-2], reduced gravity [m s-2] and
                               ! the thicknesses of the two water masses [m]
  real :: fh(2) ! The expected resolution function at two adjacent tracer points [nondim]
  character(len=80) :: lab ! A description of the case
  integer :: i, j, ii

  lab = trim(name)//" coef="//to_string(coef)//" p="//to_string(power)//" interp="//merge("T", "F", interp)
  call test_fixture_init(fx, name, [ character(len=60) :: eos_lines, 'RESOLN_SCALED_KH = True', &
      'KH_RES_SCALE_COEF = '//to_string(coef), 'KH_RES_FN_POWER = '//to_string(power), &
      flag('INTERPOLATE_RES_FN', interp), 'INTERNAL_WAVE_SPEED_TOL = 1.0e-9' ])
  call set_state(fx, st, 0.0, 0.0, drho=[0.0, 1.0, 0.0, 0.0])
  call init_varmix(fx, st)
  call calc_resoln_function(st%h, st%tv, fx%G, fx%GV, fx%US, st%CS, st%MEKE, OBC, 0.0)

  ! The first mode of two water masses of thicknesses h1 and h2 has c**2 = g' h1 h2 / (h1 + h2)
  h1 = 2.0*dz_m ; h2 = 3.0*dz_m
  gp = g_over_rho0(fx) * 1.0
  cgm = sqrt(gp * h1 * h2 / (h1 + h2))
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real(error, st%CS%cg1(i,j) * fx%US%L_T_to_m_s, cgm, thr=1.0e-8, rel=.true., &
                    more=trim(lab)//": first mode speed")
    dxt = (st%CS%f2_dx2_h(i,j) + st%CS%cg1(i,j) * st%CS%beta_dx2_h(i,j)) * fx%US%L_T_to_m_s**2
    call check_real(error, st%CS%Rd_dx_h(i,j), cgm / sqrt(dxt), thr=1.0e-8, rel=.true., &
                    more=trim(lab)//": Rd / dx")
    call check_real(error, st%CS%Res_fn_h(i,j), resfn_expected(coef * cgm / sqrt(dxt), power), thr=1.0e-8, &
                    more=trim(lab)//": resolution function at tracer points")
  enddo ; enddo
  do j=fx%G%jsc,fx%G%jec-1 ; do i=fx%G%isc,fx%G%iec-1
    dxt = (st%CS%f2_dx2_q(i,j) + cgm*fx%US%m_s_to_L_T * st%CS%beta_dx2_q(i,j)) * fx%US%L_T_to_m_s**2
    call check_real(error, st%CS%Res_fn_q(i,j), resfn_expected(coef * cgm / sqrt(dxt), power), thr=1.0e-8, &
                    more=trim(lab)//": resolution function at q points")
  enddo ; enddo
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec-1
    if (interp) then
      do ii=1,2
        dxt = (st%CS%f2_dx2_h(i+ii-1,j) + st%CS%cg1(i+ii-1,j) * st%CS%beta_dx2_h(i+ii-1,j)) * fx%US%L_T_to_m_s**2
        fh(ii) = resfn_expected(coef * cgm / sqrt(dxt), power)
      enddo
      call check_real(error, st%CS%Res_fn_u(i,j), 0.5*(fh(1) + fh(2)), thr=1.0e-8, &
                      more=trim(lab)//": interpolated resolution function at u points")
    else
      dxt = (st%CS%f2_dx2_u(i,j) + cgm*fx%US%m_s_to_L_T * st%CS%beta_dx2_u(i,j)) * fx%US%L_T_to_m_s**2
      call check_real(error, st%CS%Res_fn_u(i,j), resfn_expected(coef * cgm / sqrt(dxt), power), thr=1.0e-8, &
                      more=trim(lab)//": resolution function at u points")
    endif
  enddo ; enddo
  do j=fx%G%jsc,fx%G%jec-1 ; do i=fx%G%isc,fx%G%iec
    if (interp) then
      do ii=1,2
        dxt = (st%CS%f2_dx2_h(i,j+ii-1) + st%CS%cg1(i,j+ii-1) * st%CS%beta_dx2_h(i,j+ii-1)) * fx%US%L_T_to_m_s**2
        fh(ii) = resfn_expected(coef * cgm / sqrt(dxt), power)
      enddo
      call check_real(error, st%CS%Res_fn_v(i,j), 0.5*(fh(1) + fh(2)), thr=1.0e-8, &
                      more=trim(lab)//": interpolated resolution function at v points")
    else
      dxt = (st%CS%f2_dx2_v(i,j) + cgm*fx%US%m_s_to_L_T * st%CS%beta_dx2_v(i,j)) * fx%US%L_T_to_m_s**2
      call check_real(error, st%CS%Res_fn_v(i,j), resfn_expected(coef * cgm / sqrt(dxt), power), thr=1.0e-8, &
                      more=trim(lab)//": resolution function at v points")
    endif
  enddo ; enddo
  call VarMix_end(st%CS)
  call test_fixture_end(fx)
end subroutine resoln_case

!> Check the resolution function for the powers that the code treats separately, in the regimes where the
!! deformation radius is poorly and well resolved
subroutine test_resoln_function(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  ! For these columns Rd / dx = 0.1, so coef = 0.1 is the regime where the function is almost 1 and the larger
  ! coefficients give functions of about 0.5 and 0.01.
  call resoln_case(error, "resoln_a", 0.1, 2, .false.)
  call resoln_case(error, "resoln_b", 10.0, 2, .false.)
  call resoln_case(error, "resoln_c", 100.0, 2, .false.)
  call resoln_case(error, "resoln_d", 10.0, 4, .false.)
  call resoln_case(error, "resoln_e", 10.0, 3, .false.)
  call resoln_case(error, "resoln_f", 10.0, 100, .false.)
  call resoln_case(error, "resoln_g", 5.0, 100, .false.)
  call resoln_case(error, "resoln_h", 10.0, 2, .true.)
  call resoln_case(error, "resoln_i", 10.0, 4, .true.)
  call resoln_case(error, "resoln_j", 10.0, 3, .true.)
  call resoln_case(error, "resoln_k", 5.0, 100, .true.)
end subroutine test_resoln_function

!> Check the equivalent barotropic structures, their powers and the speed that the resolution function uses
subroutine test_ebt_struct(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(vm_state), target :: st
  type(ocean_OBC_type), pointer :: OBC => NULL()
  real, allocatable :: ebt_ref(:,:,:), cg_ref(:,:), cg_bc(:,:)
  real :: c1_expect ! The expected first baroclinic speed [m s-1]
  integer :: i, j, k, iuse
  character(len=40) :: lab

  do iuse=1,2
    lab = merge("RESOLN_USE_EBT true ", "RESOLN_USE_EBT false", iuse == 2)
    call test_fixture_init(fx, "varmix_ebt"//to_string(iuse), [ character(len=60) :: eos_lines, &
        'KHTH_USE_EBT_STRUCT = True', 'KHTR_USE_EBT_STRUCT = True', 'KD_GL90_USE_EBT_STRUCT = True', &
        'BACKSCAT_EBT_POWER = 2.0', 'RESOLN_SCALED_KH = True', 'INTERNAL_WAVE_SPEED_TOL = 1.0e-9', &
        flag('RESOLN_USE_EBT', iuse == 2) ])
    call set_state(fx, st, 0.0, 0.0, drho=[1.0, 1.0, 1.0, 1.0])
    call init_varmix(fx, st)
    call check(error, allocated(st%CS%ebt_struct) .and. allocated(st%CS%khth_struct) .and. &
               allocated(st%CS%khtr_struct) .and. allocated(st%CS%kdgl90_struct) .and. allocated(st%CS%BS_struct), &
               .true., more="the EBT structure arrays are allocated")
    call calc_resoln_function(st%h, st%tv, fx%G, fx%GV, fx%US, st%CS, st%MEKE, OBC, 0.0)

    allocate(ebt_ref(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=0.0)
    allocate(cg_ref(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.0)
    allocate(cg_bc(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.0)
    call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg_ref, st%CS%wave_speed, modal_structure=ebt_ref, &
                    use_ebt_mode=.true.)
    call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg_bc, st%CS%wave_speed, use_ebt_mode=.false.)
    ! For five layers of equal thickness and density steps, the first mode has c**2 = g' dz / (2 (1 - cos(pi/5)))
    c1_expect = sqrt(g_over_rho0(fx) * 1.0 * dz_m / (2.0 * (1.0 - cos(pi / 5.0))))
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      call check_real(error, cg_bc(i,j) * fx%US%L_T_to_m_s, c1_expect, thr=1.0e-6, rel=.true., &
                      more=trim(lab)//": reference baroclinic speed matches the discrete cosine solution")
      if (iuse == 2) then
        call check_real(error, st%CS%cg1(i,j), cg_ref(i,j), thr=1.0e-12*abs(cg_ref(i,j)), &
                        more=trim(lab)//": the resolution function uses the EBT speed")
        call check(error, abs(st%CS%cg1(i,j) - cg_bc(i,j)) > 1.0e-3 * abs(cg_bc(i,j)), .true., &
                   more=trim(lab)//": the EBT speed differs from the baroclinic speed")
      else
        call check_real(error, st%CS%cg1(i,j) * fx%US%L_T_to_m_s, c1_expect, thr=1.0e-6, rel=.true., &
                        more=trim(lab)//": the resolution function uses the first baroclinic speed")
      endif
      do k=1,fx%GV%ke
        call check_real(error, st%CS%ebt_struct(i,j,k), ebt_ref(i,j,k), thr=1.0e-12, &
                        more=trim(lab)//": EBT structure matches the wave speed solution")
        call check_real(error, st%CS%khth_struct(i,j,k), st%CS%ebt_struct(i,j,k), thr=0.0, &
                        more=trim(lab)//": thickness diffusivity structure is the EBT structure")
        call check_real(error, st%CS%khtr_struct(i,j,k), st%CS%ebt_struct(i,j,k), thr=0.0, &
                        more=trim(lab)//": tracer diffusivity structure is the EBT structure")
        call check_real(error, st%CS%kdgl90_struct(i,j,k), st%CS%ebt_struct(i,j,k), thr=0.0, &
                        more=trim(lab)//": GL90 structure is the EBT structure")
        call check_real(error, st%CS%BS_struct(i,j,k), st%CS%ebt_struct(i,j,k)**2, thr=1.0e-14, &
                        more=trim(lab)//": backscatter structure is the EBT structure squared")
      enddo
    enddo ; enddo
    call check(error, maxval(abs(st%CS%ebt_struct(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:))) > 0.1, .true., &
               more=trim(lab)//": the EBT structure is not zero")
    deallocate(ebt_ref, cg_ref, cg_bc)
    call VarMix_end(st%CS)
    call test_fixture_end(fx)
  enddo
end subroutine test_ebt_struct

! ----------------------------------------------------------------------------------------------------------------
!  SQG structure
! ----------------------------------------------------------------------------------------------------------------

!> The expected SQG structure at an interface K, which is the product of exp(-expo * sqrt(N2 dz**2) / (f Le)) over
!! the interfaces above it, with N2 dz**2 = g/rho0 * drho * dz.
real function sqg_expect(fx, i, j, K, expo, Le_m, gp)
  type(test_fixture_type), intent(in) :: fx  !< The model setup
  integer,                 intent(in) :: i   !< The i-index of the tracer point
  integer,                 intent(in) :: j   !< The j-index of the tracer point
  integer,                 intent(in) :: K   !< The index of the layer
  real,                    intent(in) :: expo !< The exponent [nondim]
  real,                    intent(in) :: Le_m !< The eddy length scale [m]
  real, optional,          intent(in) :: gp(:) !< The reduced gravity at interfaces 2 to 5 if there is no equation
                                               !! of state [m s-2]
  integer :: n

  sqg_expect = 1.0
  do n=2,K
    if (present(gp)) then
      sqg_expect = sqg_expect * exp(-expo * sqrt(gp(n-1) * dz_m) / (f_at_h(fx, i, j) * Le_m))
    else
      sqg_expect = sqg_expect * exp(-expo * sqrt(g_over_rho0(fx) * drho_k(n-1) * dz_m) / (f_at_h(fx, i, j) * Le_m))
    endif
  enddo
end function sqg_expect

!> Check the SQG structure with the eddy length scale from the grid or from MEKE, with the reduced gravity of the
!! layers, with an exponent of zero, and its use by the different diffusivities
subroutine test_sqg_struct(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(vm_state), target :: st
  type(ocean_OBC_type), pointer :: OBC => NULL()
  type(shared_grid_copy) :: gcopy ! The copy of the shared grids that is restored at the end
  real :: gp_set(4) ! The reduced gravity at the interfaces for a state without an equation of state [m s-2]
  real :: Le_m, expo ! The eddy length scale [m] and the exponent [nondim]
  logical :: all_users ! If true, the thickness and tracer diffusivities and GL90 use the structure
  integer :: i, j, k, icase
  character(len=40) :: lab

  gp_set = [0.02, 0.01, 0.03, 0.04]
  do icase=1,6
    select case (icase)
      case (1) ; lab = "grid length scale, all users"
      case (2) ; lab = "MEKE length scale"
      case (3) ; lab = "zero exponent"
      case (4) ; lab = "reduced gravity"
      case (5) ; lab = "backscatter only, expo 0.5"
      case (6) ; lab = "surface pressure and specific volume"
    end select
    expo = 1.5 ; if (icase == 3) expo = 0.0 ; if (icase == 5) expo = 0.5
    all_users = (icase /= 5)
    call test_fixture_init(fx, "varmix_sqg"//to_string(icase), [ character(len=60) :: eos_lines, &
        flag('KHTH_USE_SQG_STRUCT', all_users), flag('KHTR_USE_SQG_STRUCT', all_users), &
        flag('KD_GL90_USE_SQG_STRUCT', all_users), flag('BS_USE_SQG_STRUCT', icase == 1 .or. icase == 5), &
        'SQG_EXPO = '//to_string(expo) ])
    call set_state(fx, st, 0.0, 0.0, use_EOS=(icase /= 4))
    Le_m = sqrt(fx%G%areaT(fx%G%isc,fx%G%jsc)) * fx%US%L_to_m
    if (icase == 2) then
      allocate(st%MEKE%Le(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=5.0e4*fx%US%m_to_L)
      Le_m = 5.0e4
    endif
    if (icase == 4) then
      call save_shared_grid(fx, gcopy)
      do k=2,5
        fx%GV%g_prime(k) = gp_set(k-1) * fx%US%m_to_L**2 * fx%US%Z_to_m * fx%US%T_to_s**2
      enddo
    endif
    if (icase == 6) then
      ! The specific volume of a Boussinesq model is 1 / Rho0, so these do not change the result
      allocate(st%tv%SpV_avg(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=1.0/fx%GV%Rho0)
      allocate(st%tv%p_surf(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=1.0e5*fx%US%Pa_to_RL2_T2)
    endif
    call init_varmix(fx, st)
    call calc_resoln_function(st%h, st%tv, fx%G, fx%GV, fx%US, st%CS, st%MEKE, OBC, 0.0)
    do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      if (icase == 3) then
        call check_real(error, st%CS%sqg_struct(i,j,k), 1.0, thr=0.0, more=trim(lab)//": the structure is 1")
      elseif (icase == 4) then
        call check_real(error, st%CS%sqg_struct(i,j,k), sqg_expect(fx, i, j, k, expo, Le_m, gp_set), thr=1.0e-10, &
                        more=trim(lab)//": structure from g'")
      else
        call check_real(error, st%CS%sqg_struct(i,j,k), sqg_expect(fx, i, j, k, expo, Le_m), thr=1.0e-10, &
                        more=trim(lab)//": structure")
      endif
      if (all_users) then
        call check_real(error, st%CS%khth_struct(i,j,k), st%CS%sqg_struct(i,j,k), thr=0.0, &
                        more=trim(lab)//": thickness diffusivity uses the SQG structure")
        call check_real(error, st%CS%khtr_struct(i,j,k), st%CS%sqg_struct(i,j,k), thr=0.0, &
                        more=trim(lab)//": tracer diffusivity uses the SQG structure")
        call check_real(error, st%CS%kdgl90_struct(i,j,k), st%CS%sqg_struct(i,j,k), thr=0.0, &
                        more=trim(lab)//": GL90 uses the SQG structure")
      endif
      if (icase == 1 .or. icase == 5) &
        call check_real(error, st%CS%BS_struct(i,j,k), st%CS%sqg_struct(i,j,k), thr=0.0, &
                        more=trim(lab)//": backscatter uses the SQG structure")
    enddo ; enddo ; enddo
    call check_real(error, st%CS%sqg_struct(fx%G%isc,fx%G%jsc,1), 1.0, thr=0.0, more=trim(lab)//": top layer is 1")
    if (icase == 1) then
      ! The structure decreases monotonically with depth where there is stratification
      call check(error, st%CS%sqg_struct(fx%G%isc,fx%G%jsc,5) < st%CS%sqg_struct(fx%G%isc,fx%G%jsc,2), .true., &
                 more=trim(lab)//": the structure decays with depth")
    endif
    if (icase == 4) then
      call restore_shared_grid(fx, gcopy)
    endif
    if (icase == 6) deallocate(st%tv%SpV_avg, st%tv%p_surf)
    call VarMix_end(st%CS)
    call test_fixture_end(fx)
  enddo
end subroutine test_sqg_struct

!> Check that the SQG structure calculated from interpolated slope diagnostics matches the direct calculation
subroutine test_sqg_interpolated(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(vm_state), target :: st
  type(ocean_OBC_type), pointer :: OBC => NULL()
  real :: Le_m ! The eddy length scale [m]
  integer :: i, j, k

  call test_fixture_init(fx, "varmix_sqg_interp", [ character(len=60) :: eos_lines, &
      'KHTH_USE_SQG_STRUCT = True', 'INTERPOLATED_SQG_STRUCTURE = True', 'SQG_EXPO = 1.0', 'KD_SMOOTH = 0.0' ])
  call set_state(fx, st, 0.0, 0.0)
  call init_varmix(fx, st)
  call check(error, allocated(st%CS%slope_x) .and. allocated(st%CS%slope_y), .true., &
             more="the interpolated structure needs the slope arrays")
  call calc_sqg_struct(st%h, st%tv, fx%G, fx%GV, fx%US, st%CS, 0.0, st%MEKE, OBC)
  Le_m = sqrt(fx%G%areaT(fx%G%isc,fx%G%jsc)) * fx%US%L_to_m
  ! With flat layers, dz * N = sqrt(g/rho0 * drho * dz) at each interface, which is the same as for the direct form.
  ! The faces next to the land in the halos are masked, so the stratification at the points next to them is lower.
  do k=1,fx%GV%ke ; do j=fx%G%jsc+1,fx%G%jec-1 ; do i=fx%G%isc+1,fx%G%iec-1
    call check_real(error, st%CS%sqg_struct(i,j,k), sqg_expect(fx, i, j, k, 1.0, Le_m), thr=1.0e-9, &
                    more="interpolated SQG structure")
  enddo ; enddo ; enddo
  call VarMix_end(st%CS)
  call test_fixture_end(fx)
end subroutine test_sqg_interpolated

! ----------------------------------------------------------------------------------------------------------------
!  Slopes and the Eady growth rate
! ----------------------------------------------------------------------------------------------------------------

!> Check that horizontally uniform density gives no slopes, and no Eady growth rate for any of the calculations
subroutine test_flat_isopycnals(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(vm_state), target :: st
  type(ocean_OBC_type), pointer :: OBC => NULL()
  integer :: icase, i, j, k
  character(len=40) :: lab

  do icase=1,3
    select case (icase)
      case (1) ; lab = "simpler Eady growth rate"
      case (2) ; lab = "old Visbeck coefficients"
      case (3) ; lab = "growth rate from interfaces"
    end select
    call test_fixture_init(fx, "varmix_flat"//to_string(icase), [ character(len=60) :: eos_lines, &
        'KHTH_SLOPE_CFF = 0.1', 'VISBECK_L_SCALE = 1.0e4', &
        flag('USE_STORED_SLOPES', icase <= 2), &
        flag('USE_SIMPLER_EADY_GROWTH_RATE', icase == 1) ])
    call set_state(fx, st, 0.0, 0.0)
    call init_varmix(fx, st)
    call calc_slope_functions(st%h, st%tv, 0.0, fx%G, fx%GV, fx%US, st%CS, OBC)
    call check_real(error, maxval(abs(st%CS%SN_u)), 0.0, thr=1.0e-20, more=trim(lab)//": SN_u is zero")
    call check_real(error, maxval(abs(st%CS%SN_v)), 0.0, thr=1.0e-20, more=trim(lab)//": SN_v is zero")
    if (icase <= 2) then
      do k=1,fx%GV%ke+1 ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc-1,fx%G%iec
        call check_real(error, st%CS%slope_x(i,j,k), 0.0, thr=1.0e-15, more=trim(lab)//": zonal slope is zero")
      enddo ; enddo ; enddo
      do k=1,fx%GV%ke+1 ; do j=fx%G%jsc-1,fx%G%jec ; do i=fx%G%isc,fx%G%iec
        call check_real(error, st%CS%slope_y(i,j,k), 0.0, thr=1.0e-15, more=trim(lab)//": meridional slope is zero")
      enddo ; enddo ; enddo
    endif
    call VarMix_end(st%CS)
    call test_fixture_end(fx)
  enddo
end subroutine test_flat_isopycnals

!> Check the slopes of isopycnals with density gradients along the layers, and the Eady growth rate from the simpler
!! calculation, with zonal and meridional gradients, a land point, the Stanley parameterization with no variance and
!! the diagnostic of the squared slope
subroutine test_eady_simpler(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(vm_state), target :: st
  type(ocean_OBC_type), pointer :: OBC => NULL()
  real, parameter :: gx = 0.5, gy = 0.3 ! The density changes per grid cell [kg m-3]
  real :: dxm, SNx, SNy, mu_save, mo_save ! The grid spacing [m], the zonal and meridional S*N [s-1] and saved masks
  integer :: icase, i, j, k, ic, jc
  character(len=40) :: lab

  do icase=1,3
    select case (icase)
      case (1) ; lab = "zonal and meridional gradients"
      case (2) ; lab = "with a land point"
      case (3) ; lab = "Stanley with no variance"
    end select
    call test_fixture_init(fx, "varmix_eady"//to_string(icase), [ character(len=60) :: eos_lines, &
        'KHTH_SLOPE_CFF = 0.1', 'USE_STORED_SLOPES = True', 'USE_SIMPLER_EADY_GROWTH_RATE = True', &
        'KD_SMOOTH = 0.0', 'VISBECK_L_SCALE = 1.0e4', &
        flag('USE_STANLEY_ISO', icase == 3), &
        flag('STOCH_EOS', icase == 3) ])
    call set_state(fx, st, gx, gy)
    if (icase == 3) st%tv%varT => st%varT
    call init_varmix(fx, st)
    ic = fx%G%isc + 1 ; jc = fx%G%jsc + 1
    mu_save = fx%G%mask2dCu(ic,jc) ; mo_save = fx%G%OBCmaskCu(ic,jc)
    if (icase == 2) then
      fx%G%mask2dCu(ic,jc) = 0.0 ; fx%G%OBCmaskCu(ic,jc) = 0.0
    endif
    call calc_slope_functions(st%h, st%tv, 0.0, fx%G, fx%GV, fx%US, st%CS, OBC)
    dxm = fx%G%dxCu(fx%G%isc,fx%G%jsc) * fx%US%L_to_m
    SNx = sn_column(fx, gx, dxm, [1.0, 1.0, 1.0, 1.0])
    SNy = sn_column(fx, gy, dxm, [1.0, 1.0, 1.0, 1.0])
    do k=2,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec-1
      call check_real(error, st%CS%slope_x(i,j,k) * fx%US%Z_to_L, sigma_slope(gx, dxm, drho_k(k-1)), &
                      thr=1.0e-10*gx/dxm*dz_m, &
                      more=trim(lab)//": zonal slope at an interface")
    enddo ; enddo ; enddo
    do k=2,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec-1 ; do i=fx%G%isc,fx%G%iec
      call check_real(error, st%CS%slope_y(i,j,k) * fx%US%Z_to_L, sigma_slope(gy, dxm, drho_k(k-1)), &
                      thr=1.0e-10*gy/dxm*dz_m, &
                      more=trim(lab)//": meridional slope at an interface")
    enddo ; enddo ; enddo
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec-1
      call check_real(error, st%CS%slope_x(i,j,1), 0.0, thr=0.0, more=trim(lab)//": no slope at the top")
      call check_real(error, st%CS%slope_x(i,j,fx%GV%ke+1), 0.0, thr=0.0, more=trim(lab)//": no slope at the bottom")
    enddo ; enddo
    call check_SN(error, fx, st%CS, SNx, SNy, trim(lab))
    if (icase == 2) then
      ! At a land face the zonal part of S*N is removed, leaving only the meridional part from the surrounding faces
      call check(error, st%CS%SN_u(ic,jc) < 0.9 * st%CS%SN_u(ic+1,jc), .true., &
                 more=trim(lab)//": S*N at the land face is less than at its ocean neighbour")
      fx%G%mask2dCu(ic,jc) = mu_save ; fx%G%OBCmaskCu(ic,jc) = mo_save
    endif
    call VarMix_end(st%CS)
    call test_fixture_end(fx)
  enddo
end subroutine test_eady_simpler

!> Check the weights that the Eady growth rate puts on each interface: the depth scale and the distance over which
!! interfaces near the surface and the bottom are faded out
subroutine test_eady_weights(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(vm_state), target :: st
  type(ocean_OBC_type), pointer :: OBC => NULL()
  real, parameter :: gx = 0.5 ! The density change per grid cell [kg m-3]
  real :: w(4) ! The weight of each interface in the average [nondim]
  real :: dxm, SNx, SNy ! The grid spacing [m] and the expected zonal and meridional S*N [s-1]
  character(len=60) :: dline, cline ! The lines that set the depth scale and the cropping distance
  integer :: icase, ipass
  character(len=40) :: lab

  do icase=1,4
    dline = 'EADY_GROWTH_RATE_D_SCALE = 0.0' ; cline = 'EADY_GROWTH_RATE_CROPPING_DISTANCE = 0.0'
    select case (icase)
      case (1)
        lab = "depth scale of 300 m" ; dline = 'EADY_GROWTH_RATE_D_SCALE = 300.0'
        ! The first interface is within the scale, and half of the second layer's thickness is
        w = [1.0, 0.5, 0.0, 0.0]
      case (2)
        lab = "depth scale of 100 m" ; dline = 'EADY_GROWTH_RATE_D_SCALE = 100.0'
        w = [0.5, 0.0, 0.0, 0.0]
      case (3)
        ! The weights of the interfaces K=2 to 5, which are 200, 400, 600 and 800 m below the surface and 800, 600,
        ! 400 and 200 m above the bottom, fade linearly with the distance from the surface and from the bottom
        ! over 1000 m, and are the product of the two fractions.
        lab = "cropping over 1000 m" ; cline = 'EADY_GROWTH_RATE_CROPPING_DISTANCE = 1000.0'
        w = [0.2*0.8, 0.4*0.6, 0.6*0.4, 0.8*0.2]
      case (4)
        lab = "cropping disabled" ; cline = 'EADY_GROWTH_RATE_CROPPING_DISTANCE = -1.0'
        w = [1.0, 1.0, 1.0, 1.0]
    end select
    do ipass=1,2
      call test_fixture_init(fx, "varmix_eady_w"//to_string(icase)//to_string(ipass), [ character(len=60) :: &
          eos_lines, 'KHTH_SLOPE_CFF = 0.1', 'USE_STORED_SLOPES = True', 'USE_SIMPLER_EADY_GROWTH_RATE = True', &
          'KD_SMOOTH = 0.0', 'VISBECK_L_SCALE = 1.0e4', dline, cline ])
      if (ipass == 1) then
        call set_state(fx, st, gx, 0.0)
      else
        call set_state(fx, st, 0.0, gx)
      endif
      call init_varmix(fx, st)
      call calc_slope_functions(st%h, st%tv, 0.0, fx%G, fx%GV, fx%US, st%CS, OBC)
      dxm = fx%G%dxCu(fx%G%isc,fx%G%jsc) * fx%US%L_to_m
      if (ipass == 1) then
        SNx = sn_column(fx, gx, dxm, w)
        call check_SN(error, fx, st%CS, SNx, 0.0, trim(lab))
      else
        ! A production bug in calc_Eady_growth_rate_2D (src/parameterizations/lateral/MOM_lateral_mixing_coeffs.F90,
        ! lines 1142 and 1154): the meridional integral of S*N has the square of the weight of the layer, where the
        ! zonal one has the weight, so with a weight that is not 0 or 1 the meridional average is not the weighted
        ! mean.  This pins the current behavior, so that this pass gives the same result as pass 1 for the weights
        ! of 0 and 1 and a smaller one for the others.
        SNy = sn_column(fx, gx, dxm, w, square_weights=.true.)
        call check_SN(error, fx, st%CS, 0.0, SNy, trim(lab)//", meridional")
      endif
      call VarMix_end(st%CS)
      call test_fixture_end(fx)
    enddo
  enddo
end subroutine test_eady_weights

!> Check the old Visbeck coefficients, with and without a limit on the slope
subroutine test_visbeck_old(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(vm_state), target :: st
  type(ocean_OBC_type), pointer :: OBC => NULL()
  real, parameter :: gx = 0.5, gy = 0.3, smax = 1.0e-3 ! Density changes per cell [kg m-3] and the slope limit [nondim]
  real :: dxm, sx, sy, S2, N2, SNu, SNv ! Spacing [m], slopes [nondim], S**2 [nondim], N**2 [s-2] and S*N [s-1]
  real :: mv, mu ! The numbers of the four surrounding unmasked v and u points [nondim]
  integer :: icase, i, j, k
  character(len=40) :: lab

  do icase=1,2
    lab = merge("with a slope limit", "no slope limit    ", icase == 2)
    call test_fixture_init(fx, "varmix_visbeck_old"//to_string(icase), [ character(len=60) :: eos_lines, &
        'KHTH_SLOPE_CFF = 0.1', 'USE_STORED_SLOPES = True', 'USE_SIMPLER_EADY_GROWTH_RATE = False', &
        'KD_SMOOTH = 0.0', 'VISBECK_L_SCALE = 1.0e4', &
        'VISBECK_MAX_SLOPE = '//merge('0.0   ', '1.0e-3', icase == 2) ])
    call set_state(fx, st, gx, gy)
    call init_varmix(fx, st)
    call calc_slope_functions(st%h, st%tv, 0.0, fx%G, fx%GV, fx%US, st%CS, OBC)
    dxm = fx%G%dxCu(fx%G%isc,fx%G%jsc) * fx%US%L_to_m
    ! In the interior the squared slope at a u point is the sum of the squares of the zonal slope and the mean of
    ! the squares of the meridional slopes, S2' = S2 smax**2 / (S2 + smax**2) when it is limited, and the result
    ! is the thickness-weighted mean of S*N over the interfaces, with N**2 = g/rho0 drho / dz, and the weights are
    ! the same at all interfaces.
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc-1,fx%G%iec
      mv = fx%G%mask2dCv(i,j) + fx%G%mask2dCv(i+1,j-1) + fx%G%mask2dCv(i+1,j) + fx%G%mask2dCv(i,j-1)
      SNu = 0.0
      do k=2,fx%GV%ke
        sx = sigma_slope(gx, dxm, drho_k(k-1)) ; sy = sigma_slope(gy, dxm, drho_k(k-1))
        S2 = sx**2 ; if (mv > 0.0) S2 = S2 + sy**2
        if (icase == 1) S2 = S2 * smax**2 / (S2 + smax**2)
        N2 = g_over_rho0(fx) * drho_k(k-1) / dz_m * fx%G%mask2dCu(i,j)
        SNu = SNu + sqrt(S2 * N2)
      enddo
      SNu = fx%G%OBCmaskCu(i,j) * SNu / real(fx%GV%ke-1)
      call check_real(error, st%CS%SN_u(i,j) * fx%US%s_to_T, SNu, thr=1.0e-8*SNu, &
                      more=trim(lab)//": S*N at u points")
    enddo ; enddo
    do j=fx%G%jsc-1,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      mu = fx%G%mask2dCu(i,j) + fx%G%mask2dCu(i-1,j+1) + fx%G%mask2dCu(i,j+1) + fx%G%mask2dCu(i-1,j)
      SNv = 0.0
      do k=2,fx%GV%ke
        sx = sigma_slope(gx, dxm, drho_k(k-1)) ; sy = sigma_slope(gy, dxm, drho_k(k-1))
        S2 = sy**2 ; if (mu > 0.0) S2 = S2 + sx**2
        if (icase == 1) S2 = S2 * smax**2 / (S2 + smax**2)
        N2 = g_over_rho0(fx) * drho_k(k-1) / dz_m * fx%G%mask2dCv(i,j)
        SNv = SNv + sqrt(S2 * N2)
      enddo
      SNv = fx%G%OBCmaskCv(i,j) * SNv / real(fx%GV%ke-1)
      call check_real(error, st%CS%SN_v(i,j) * fx%US%s_to_T, SNv, thr=1.0e-8*SNv, &
                      more=trim(lab)//": S*N at v points")
    enddo ; enddo
    call VarMix_end(st%CS)
    call test_fixture_end(fx)
  enddo
end subroutine test_visbeck_old

!> Check the Eady growth rate from the interface heights alone, for a single tilted interface, for which each
!! term can be worked out by hand: S**2 N**2 H = H_geom E_x**2 g'(K) / max(Hdn, Hup), where Hdn and Hup are the
!! harmonic means of the thicknesses of the layers above and below the interface at the two sides.
subroutine test_just_e(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(vm_state), target :: st
  type(ocean_OBC_type), pointer :: OBC => NULL()
  type(shared_grid_copy) :: gcopy ! The copy of the shared grids that is restored at the end
  real, parameter :: tilt_m = 20.0 ! The change in the height of the interface from one cell to the next [m]
  real, parameter :: gp_m = 0.01   ! The reduced gravity at all interfaces [m s-2]
  real :: dxm, tl, tr, hdn, hup, hgeom, Ex, expect ! Spacing [m], interface displacements [m], harmonic mean
                                                    ! thicknesses [m], interface slope [nondim] and S*N [s-1]
  integer :: icase, i, j, k, io, i0, j0
  logical :: shallow
  real :: meanSL_save ! The mean sea level of the cell that is made shallow [Z ~> m]
  character(len=40) :: lab

  do icase=1,4
    select case (icase)
      case (1) ; lab = "tilt of interface 3"
      case (2) ; lab = "full depth average"
      case (3) ; lab = "tilt of interface 2, VARMIX_KTOP=3"
      case (4) ; lab = "tilt of interface 3, one shallow cell"
    end select
    call test_fixture_init(fx, "varmix_just_e"//to_string(icase), [ character(len=60) :: eos_lines, &
        'KHTH_SLOPE_CFF = 0.1', 'USE_STORED_SLOPES = False', 'VISBECK_L_SCALE = 1.0e4', &
        'VARMIX_KTOP = '//merge('3', '2', icase == 3), &
        flag('FULL_DEPTH_EADY_GROWTH_RATE', icase == 2) ])
    call set_state(fx, st, 0.0, 0.0)
    io = fx%G%isc + 2
    ! Move interface 3 (or 2) up by tilt_m * (i - io) in each column, taking the thickness from the layer below
    ! the interface and giving it to the layer above.
    k = 3 ; if (icase == 3) k = 2
    do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
      st%h(i,j,k-1) = (dz_m - tilt_m * real(i - io)) * fx%GV%m_to_H
      st%h(i,j,k) = (dz_m + tilt_m * real(i - io)) * fx%GV%m_to_H
    enddo ; enddo
    call save_shared_grid(fx, gcopy)
    ! In the last case the mean sea level of one cell is at the bathymetry, so its depth is below the cutoff, which
    ! sets S*N to zero at the four faces around it.  The interface heights do not use the mean sea level.
    i0 = fx%G%isc + 3 ; j0 = fx%G%jsc + 2
    meanSL_save = fx%G%meanSL(i0,j0)
    if (icase == 4) fx%G%meanSL(i0,j0) = -fx%G%bathyT(i0,j0)
    fx%GV%g_prime(:) = gp_m * fx%US%m_to_L**2 * fx%US%Z_to_m * fx%US%T_to_s**2
    call init_varmix(fx, st)
    call calc_slope_functions(st%h, st%tv, 0.0, fx%G, fx%GV, fx%US, st%CS, OBC)
    dxm = fx%G%dxCu(fx%G%isc,fx%G%jsc) * fx%US%L_to_m
    Ex = tilt_m / dxm
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec-1
      if (icase == 3) then
        expect = 0.0
      else
        tl = tilt_m * real(i - io) ; tr = tilt_m * real(i + 1 - io)
        hdn = 2.0 * (dz_m + tl) * (dz_m - tl) / (2.0 * dz_m)
        hup = 2.0 * (dz_m + tr) * (dz_m - tr) / (2.0 * dz_m)
        hgeom = sqrt(hdn * hup)
        expect = sqrt(hgeom * Ex**2 * gp_m / max(hdn, hup) / depth_m)
      endif
      shallow = (icase == 4) .and. (j == j0) .and. ((i == i0-1) .or. (i == i0))
      if (shallow) expect = 0.0
      call check_real(error, st%CS%SN_u(i,j) * fx%US%s_to_T, expect, thr=1.0e-8*max(expect, 1.0e-30), &
                      more=trim(lab)//": S*N at u points")
    enddo ; enddo
    do j=fx%G%jsc,fx%G%jec-1 ; do i=fx%G%isc,fx%G%iec
      if (icase == 3) then
        expect = 0.0
      else
        ! The layers on both sides of a v point are in the same column, and the mean of E_x**2 at the four
        ! surrounding u points is the same value, so S**2 = Ex**2.
        tl = tilt_m * real(i - io)
        hdn = 2.0 * (dz_m + tl) * (dz_m - tl) / (2.0 * dz_m)
        expect = sqrt(hdn * Ex**2 * gp_m / hdn / depth_m)
      endif
      shallow = (icase == 4) .and. (i == i0) .and. ((j == j0-1) .or. (j == j0))
      if (shallow) expect = 0.0
      call check_real(error, st%CS%SN_v(i,j) * fx%US%s_to_T, expect, thr=1.0e-8*max(expect, 1.0e-30), &
                      more=trim(lab)//": S*N at v points")
    enddo ; enddo
    fx%G%meanSL(i0,j0) = meanSL_save
    call restore_shared_grid(fx, gcopy)
    call VarMix_end(st%CS)
    call test_fixture_end(fx)
  enddo
end subroutine test_just_e

! ----------------------------------------------------------------------------------------------------------------
!  Open boundaries
! ----------------------------------------------------------------------------------------------------------------

!> Set up an open boundary structure with no segments but with the faces that the variable mixing coefficients treat
!! as open boundary faces: an eastern and a western u-face and a northern and a southern v-face.
subroutine set_up_obc(fx, OBCt)
  type(test_fixture_type), intent(in)  :: fx   !< The model setup
  type(ocean_OBC_type),    intent(out) :: OBCt !< The open boundary structure, with faces at (isc+1,jsc+1) (east,
                                               !! north) and (isc+2,jsc+2) (west, south)

  OBCt%u_OBCs_on_PE = .true. ; OBCt%v_OBCs_on_PE = .true.
  OBCt%u_E_OBCs_on_PE = .false. ; OBCt%u_W_OBCs_on_PE = .false.
  OBCt%v_N_OBCs_on_PE = .false. ; OBCt%v_S_OBCs_on_PE = .false.
  allocate(OBCt%segnum_u(fx%G%IsdB:fx%G%IedB, fx%G%jsd:fx%G%jed), source=0)
  allocate(OBCt%segnum_v(fx%G%isd:fx%G%ied, fx%G%JsdB:fx%G%JedB), source=0)
  OBCt%segnum_u(fx%G%isc+1,fx%G%jsc+1) = 1 ; OBCt%segnum_u(fx%G%isc+2,fx%G%jsc+2) = -1
  OBCt%segnum_v(fx%G%isc+1,fx%G%jsc+1) = 1 ; OBCt%segnum_v(fx%G%isc+2,fx%G%jsc+2) = -1
end subroutine set_up_obc

!> Check that the resolution function at open boundary faces uses only the values from inside the domain.  The speeds
!! vary from column to column so that the one-sided and centered values differ.
subroutine test_obc_resoln(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(vm_state), target :: st
  type(ocean_OBC_type), target :: OBCt
  type(ocean_OBC_type), pointer :: OBC
  real :: cgm(0:1) ! The expected wave speeds at the two tracer points beside a face [m s-1]
  real :: rf(0:1), dxt, want ! The expected resolution functions beside the face [nondim], a dx_term [m2 s-2]
                             ! and the expected value at the face [nondim]
  real, parameter :: coef = 10.0 ! The resolution scale coefficient [nondim]
  real, parameter :: dstep = 0.2 ! The change in density below the second layer per column [kg m-3]
  integer :: icase, i, j, n, ioff
  logical :: interp
  character(len=40) :: lab

  do icase=1,2
    interp = (icase == 2)
    lab = merge("interpolated    ", "not interpolated", interp)
    call test_fixture_init(fx, "varmix_obc_resoln"//to_string(icase), [ character(len=60) :: eos_lines, &
        'RESOLN_SCALED_KH = True', 'KH_RES_SCALE_COEF = '//to_string(coef), 'KH_RES_FN_POWER = 2', &
        flag('INTERPOLATE_RES_FN', interp), 'RESOLN_FUNCTION_OBC_BUG = False', 'INTERNAL_WAVE_SPEED_TOL = 1.0e-9' ])
    call set_state(fx, st, 0.0, 0.0, drho=[0.0, 1.0, 0.0, 0.0], dstep=dstep)
    call init_varmix(fx, st)
    call set_up_obc(fx, OBCt)
    OBC => OBCt
    call calc_resoln_function(st%h, st%tv, fx%G, fx%GV, fx%US, st%CS, st%MEKE, OBC, 0.0)
    ! The speeds are c**2 = g' h1 h2 / (h1 + h2), with g' proportional to the density step across the interface
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      call check_real(error, st%CS%cg1(i,j) * fx%US%L_T_to_m_s, &
                      sqrt(g_over_rho0(fx) * (1.0 + dstep*real(i-fx%G%isc)) * (2.0*dz_m) * (3.0*dz_m) / (5.0*dz_m)), &
                      thr=1.0e-8, rel=.true., more=trim(lab)//": speeds change from column to column")
    enddo ; enddo
    ! The eastern face at (isc+1,jsc+1) takes the value from the tracer point to its west, and the western face
    ! at (isc+2,jsc+2) takes the value from the point to its east.
    do n=1,2
      i = fx%G%isc + n ; j = fx%G%jsc + n
      do ioff = 0, 1
        dxt = (st%CS%f2_dx2_h(i+ioff,j) + st%CS%cg1(i+ioff,j) * st%CS%beta_dx2_h(i+ioff,j)) * fx%US%L_T_to_m_s**2
        cgm(ioff) = st%CS%cg1(i+ioff,j) * fx%US%L_T_to_m_s
        rf(ioff) = resfn_expected(coef * cgm(ioff) / sqrt(dxt), 2)
      enddo
      if (interp) then
        want = merge(rf(0), rf(1), n == 1)
      else
        ! Without interpolation the face speed is the one-sided speed
        dxt = (st%CS%f2_dx2_u(i,j) + st%CS%cg1(i+merge(0,1,n==1),j) * st%CS%beta_dx2_u(i,j)) * fx%US%L_T_to_m_s**2
        want = resfn_expected(coef * cgm(merge(0,1,n==1)) / sqrt(dxt), 2)
      endif
      call check_real(error, st%CS%Res_fn_u(i,j), want, thr=1.0e-8, &
                      more=trim(lab)//": u face takes the value from inside the domain")
      call check(error, abs(st%CS%Res_fn_u(i,j) - 0.5*(rf(0) + rf(1))) > 1.0e-4, .true., &
                 more=trim(lab)//": the value at the face differs from the centered value")
      ! The same for the v faces, where the northern face at (isc+1,jsc+1) uses the point to its south and the
      ! southern face at (isc+2,jsc+2) uses the point to its north.  The speeds do not vary in this direction.
      do ioff = 0, 1
        dxt = (st%CS%f2_dx2_h(i,j+ioff) + st%CS%cg1(i,j+ioff) * st%CS%beta_dx2_h(i,j+ioff)) * fx%US%L_T_to_m_s**2
        rf(ioff) = resfn_expected(coef * st%CS%cg1(i,j+ioff) * fx%US%L_T_to_m_s / sqrt(dxt), 2)
      enddo
      if (interp) then
        want = merge(rf(0), rf(1), n == 1)
      else
        dxt = (st%CS%f2_dx2_v(i,j) + st%CS%cg1(i,j) * st%CS%beta_dx2_v(i,j)) * fx%US%L_T_to_m_s**2
        want = resfn_expected(coef * st%CS%cg1(i,j) * fx%US%L_T_to_m_s / sqrt(dxt), 2)
      endif
      call check_real(error, st%CS%Res_fn_v(i,j), want, thr=1.0e-8, &
                      more=trim(lab)//": v face takes the value from inside the domain")
    enddo
    call VarMix_end(st%CS)
    deallocate(OBCt%segnum_u, OBCt%segnum_v)
    call test_fixture_end(fx)
  enddo
end subroutine test_obc_resoln

!> Check that the old Visbeck coefficients are unchanged by open boundary faces when all of the fields are uniform,
!! since the weights that use only the interior thicknesses then equal those that use all four.
subroutine test_obc_visbeck(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(vm_state), target :: st
  type(ocean_OBC_type), target :: OBCt
  type(ocean_OBC_type), pointer :: OBC => NULL()
  real, allocatable :: SNu(:,:), SNv(:,:)
  integer :: i, j

  call test_fixture_init(fx, "varmix_obc_visbeck", [ character(len=60) :: eos_lines, &
      'KHTH_SLOPE_CFF = 0.1', 'USE_STORED_SLOPES = True', 'KD_SMOOTH = 0.0', 'VISBECK_L_SCALE = 1.0e4' ])
  call set_state(fx, st, 0.5, 0.3)
  call init_varmix(fx, st)
  call check(error, st%CS%OBC_friendly, .true., more="the open boundary friendly calculation is the default")
  call calc_slope_functions(st%h, st%tv, 0.0, fx%G, fx%GV, fx%US, st%CS, OBC)
  allocate(SNu(fx%G%IsdB:fx%G%IedB, fx%G%jsd:fx%G%jed), SNv(fx%G%isd:fx%G%ied, fx%G%JsdB:fx%G%JedB))
  SNu(:,:) = st%CS%SN_u(:,:) ; SNv(:,:) = st%CS%SN_v(:,:)
  call set_up_obc(fx, OBCt)
  OBC => OBCt
  call calc_slope_functions(st%h, st%tv, 0.0, fx%G, fx%GV, fx%US, st%CS, OBC)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec-1
    call check_real(error, st%CS%SN_u(i,j), SNu(i,j), thr=1.0e-10*abs(SNu(i,j)), &
                    more="S*N at u points does not change with open boundary faces")
  enddo ; enddo
  do j=fx%G%jsc,fx%G%jec-1 ; do i=fx%G%isc,fx%G%iec
    call check_real(error, st%CS%SN_v(i,j), SNv(i,j), thr=1.0e-10*abs(SNv(i,j)), &
                    more="S*N at v points does not change with open boundary faces")
  enddo ; enddo
  call check(error, maxval(abs(SNu)) > 0.0, .true., more="there are coefficients to compare")
  call VarMix_end(st%CS)
  deallocate(OBCt%segnum_u, OBCt%segnum_v)
  call test_fixture_end(fx)
end subroutine test_obc_visbeck

! ----------------------------------------------------------------------------------------------------------------
!  Depth function
! ----------------------------------------------------------------------------------------------------------------

!> Check the depth scaling function, min(1, mean depth / H0)**exponent at velocity points
subroutine test_depth_function(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(vm_state), target :: st
  real :: bathy_save, msl_save, msl2_save ! Saved values of the bathymetry and mean sea level [Z ~> m]
  real :: ratio ! The ratio of the mean depth to the reference depth [nondim]
  integer :: ic, jc

  call test_fixture_init(fx, "varmix_depth", [ character(len=60) :: eos_lines, 'DEPTH_SCALED_KHTH = True', &
      'DEPTH_SCALED_KHTH_H0 = 2000.0', 'DEPTH_SCALED_KHTH_EXP = 2.0' ])
  call set_state(fx, st, 0.0, 0.0)
  call init_varmix(fx, st)
  call check(error, st%CS%calculate_depth_fns .and. allocated(st%CS%Depth_fn_u) .and. allocated(st%CS%Depth_fn_v), &
             .true., more="depth scaling allocates its functions")
  call check_real(error, st%CS%depth_scaled_khth_h0 * fx%US%Z_to_m, 2000.0, thr=1.0e-9, more="H0 [m]")
  call check_real(error, st%CS%depth_scaled_khth_exp, 2.0, thr=0.0, more="the exponent")
  call calc_depth_function(fx%G, st%CS)
  ! In a flat ocean of 1000 m, with H0 = 2000 m, the function is (1/2)**2 everywhere
  call check_real(error, minval(st%CS%Depth_fn_u(fx%G%isc-1:fx%G%iec,fx%G%jsc:fx%G%jec)), 0.25, thr=1.0e-12, &
                  more="depth function at u points is (D/H0)**2")
  call check_real(error, maxval(st%CS%Depth_fn_v(fx%G%isc:fx%G%iec,fx%G%jsc-1:fx%G%jec)), 0.25, thr=1.0e-12, &
                  more="depth function at v points is (D/H0)**2")
  ! Change the depth of one cell and the sea level of the cells beside it
  ic = fx%G%isc + 1 ; jc = fx%G%jsc + 1
  bathy_save = fx%G%bathyT(ic,jc) ; msl_save = fx%G%meanSL(ic,jc) ; msl2_save = fx%G%meanSL(ic+1,jc)
  fx%G%bathyT(ic,jc) = 250.0 * fx%US%m_to_Z
  fx%G%meanSL(ic,jc) = -100.0 * fx%US%m_to_Z       ! A depth of 150 m
  fx%G%meanSL(ic+1,jc) = -1500.0 * fx%US%m_to_Z    ! A negative depth, which is treated as 0
  call calc_depth_function(fx%G, st%CS)
  ratio = 0.5 * (150.0 + 0.0) / 2000.0
  call check_real(error, st%CS%Depth_fn_u(ic,jc), ratio**2, thr=1.0e-12, more="u point between 150 m and 0 m")
  ratio = 0.5 * (1000.0 + 150.0) / 2000.0
  call check_real(error, st%CS%Depth_fn_u(ic-1,jc), ratio**2, thr=1.0e-12, more="u point between 1000 m and 150 m")
  call check_real(error, st%CS%Depth_fn_v(ic,jc), (0.5 * (150.0 + 1000.0) / 2000.0)**2, thr=1.0e-12, &
                  more="v point north of the 150 m cell")
  call check_real(error, st%CS%Depth_fn_v(ic,jc-1), (0.5 * (1000.0 + 150.0) / 2000.0)**2, thr=1.0e-12, &
                  more="v point south of the 150 m cell")
  fx%G%bathyT(ic,jc) = bathy_save ; fx%G%meanSL(ic,jc) = msl_save ; fx%G%meanSL(ic+1,jc) = msl2_save
  call VarMix_end(st%CS)
  call test_fixture_end(fx)

  ! A reference depth that is less than the depth gives a function of 1
  call test_fixture_init(fx, "varmix_depth_deep", [ character(len=60) :: eos_lines, 'DEPTH_SCALED_KHTH = True', &
      'DEPTH_SCALED_KHTH_H0 = 500.0' ])
  call set_state(fx, st, 0.0, 0.0)
  call init_varmix(fx, st)
  call check_real(error, st%CS%depth_scaled_khth_exp, 3.0, thr=0.0, more="the default exponent is 3")
  call calc_depth_function(fx%G, st%CS)
  call check_real(error, minval(st%CS%Depth_fn_u(fx%G%isc-1:fx%G%iec,fx%G%jsc:fx%G%jec)), 1.0, thr=0.0, &
                  more="the function is 1 where the ocean is deeper than H0")
  call VarMix_end(st%CS)
  call test_fixture_end(fx)
end subroutine test_depth_function

! ----------------------------------------------------------------------------------------------------------------
!  QG Leith
! ----------------------------------------------------------------------------------------------------------------

!> Check the isopycnal slopes with wide halos that are used for the QG Leith viscosity
subroutine test_qg_slopes(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(vm_state), target :: st
  type(ocean_OBC_type), pointer :: OBC => NULL()
  real, allocatable :: slope_x(:,:,:), slope_y(:,:,:)
  real, parameter :: gx = 0.5, gy = 0.3 ! The density changes per grid cell [kg m-3]
  real :: dxm ! The grid spacing [m]
  integer :: i, j, k

  call test_fixture_init(fx, "varmix_qg_slopes", [ character(len=60) :: eos_lines, 'USE_QG_LEITH_GM = True', &
      'USE_STORED_SLOPES = True', 'KD_SMOOTH = 0.0' ])
  call set_state(fx, st, gx, gy)
  call init_varmix(fx, st)
  allocate(slope_x(fx%G%IsdB:fx%G%IedB, fx%G%jsd:fx%G%jed, fx%GV%ke+1), source=0.0)
  allocate(slope_y(fx%G%isd:fx%G%ied, fx%G%JsdB:fx%G%JedB, fx%GV%ke+1), source=0.0)
  call calc_QG_slopes(st%h, st%tv, 0.0, fx%G, fx%GV, fx%US, slope_x, slope_y, st%CS, OBC)
  dxm = fx%G%dxCu(fx%G%isc,fx%G%jsc) * fx%US%L_to_m
  do k=2,fx%GV%ke
    do j=fx%G%jsc-2,fx%G%jec+2 ; do i=fx%G%isc-2,fx%G%iec+1
      call check_real(error, slope_x(i,j,k) * fx%US%Z_to_L, sigma_slope(gx, dxm, drho_k(k-1)), &
                      thr=1.0e-10*gx/dxm*dz_m, &
                      more="zonal QG slope in the halo")
    enddo ; enddo
    do j=fx%G%jsc-2,fx%G%jec+1 ; do i=fx%G%isc-2,fx%G%iec+2
      call check_real(error, slope_y(i,j,k) * fx%US%Z_to_L, sigma_slope(gy, dxm, drho_k(k-1)), &
                      thr=1.0e-10*gy/dxm*dz_m, &
                      more="meridional QG slope in the halo")
    enddo ; enddo
  enddo
  call VarMix_end(st%CS)
  call test_fixture_end(fx)
end subroutine test_qg_slopes

!> Check the QG Leith viscosity, the contribution of the slopes to the gradient of the vorticity, and the limit
!! by the beta effect.
subroutine test_qg_leith(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(vm_state), target :: st
  real, allocatable :: div_dx(:,:), div_dy(:,:), vort_dx(:,:), vort_dy(:,:), slope_x(:,:,:), slope_y(:,:,:)
  real, allocatable :: dz(:,:,:)
  real, parameter :: leith = 0.5   ! The Leith coefficient [nondim]
  real :: vy, dv ! The y-derivative of the vorticity at u points and the divergence gradient [m-1 s-1]
  real :: L3, c3, fx_m, fy_m, qx, qy, kh_free, kh_u, kh_v, kh_lim ! The Leith length factor [m3], that over pi**3
      ! [m3], Coriolis parameters [s-1], changes in the vorticity gradients per Coriolis parameter [m-1], and
      ! viscosities [m2 s-1]
  real :: beta_m ! The meridional gradient of the Coriolis parameter [m-1 s-1]
  integer :: i, j, icase
  character(len=40) :: lab

  beta_m = 1.0e-11
  do icase=1,3
    select case (icase)
      case (1) ; lab = "no beta limit" ; vy = 2.0e-10 ; dv = 3.0e-10
      case (2) ; lab = "beta limit" ; vy = 2.0e-7 ; dv = 3.0e-7
      case (3) ; lab = "beta limit not reached" ; vy = 1.0e-12 ; dv = 1.5e-12
    end select
    call test_fixture_init(fx, "varmix_leith"//to_string(icase), [ character(len=60) :: eos_lines, &
        'USE_QG_LEITH_GM = True', 'USE_STORED_SLOPES = True', 'KD_SMOOTH = 0.0', &
        'LEITH_LAP_CONST = '//to_string(leith), flag('USE_BETA_IN_LEITH', icase /= 1) ])
    call set_state(fx, st, 0.0, 0.0)
    call init_varmix(fx, st)
    associate (G => fx%G, US => fx%US)
    allocate(div_dx(G%IsdB:G%IedB,G%jsd:G%jed), source=dv * US%L_to_m * US%T_to_s)
    allocate(div_dy(G%isd:G%ied,G%JsdB:G%JedB), source=0.0)
    allocate(vort_dx(G%isd:G%ied,G%JsdB:G%JedB), source=0.0)
    allocate(vort_dy(G%IsdB:G%IedB,G%jsd:G%jed), source=vy * US%L_to_m * US%T_to_s)
    allocate(slope_x(G%IsdB:G%IedB,G%jsd:G%jed,fx%GV%ke+1), source=0.0)
    allocate(slope_y(G%isd:G%ied,G%JsdB:G%JedB,fx%GV%ke+1), source=0.0)
    allocate(dz(G%isd:G%ied,G%jsd:G%jed,fx%GV%ke), source=dz_m*US%m_to_Z)
    L3 = leith * ((G%dxCu(G%isc,G%jsc) * G%dyCu(G%isc,G%jsc))**1.5) * US%L_to_m**3
    c3 = L3 / pi**3

    ! In the top layer the vorticity is not changed.  The viscosity is (|grad vort| + |grad div|) L3 / pi**3,
    ! since |grad vort| = |vort_xy_dy| when vort_xy_dx = 0, and the same for the divergence.
    call calc_QG_Leith_viscosity(st%CS, G, fx%GV, US, st%h, dz, 1, div_dx, div_dy, slope_x, slope_y, vort_dx, vort_dy)
    call check_real(error, maxval(abs(vort_dx)), 0.0, thr=0.0, more=trim(lab)//": vorticity x-gradient is unchanged")
    call check_real(error, minval(vort_dy), vy * (US%L_to_m * US%T_to_s), thr=0.0, &
                    more=trim(lab)//": vorticity y-gradient is unchanged, smallest value")
    call check_real(error, maxval(vort_dy), vy * (US%L_to_m * US%T_to_s), thr=0.0, &
                    more=trim(lab)//": vorticity y-gradient is unchanged, largest value")
    kh_free = (vy + dv) * c3
    kh_lim = ((3.0 * sqrt(2.0)) * beta_m) * c3
    call check_real(error, st%CS%Laplac3_const_u(G%isc,G%jsc) * US%L_to_m**3, L3, thr=1.0e-10*L3, rel=.false., &
                    more=trim(lab)//": the Leith length factor")
    do j=G%jsc,G%jec ; do i=G%isc-1,G%iec
      kh_u = st%CS%KH_u_QG(i,j,1) * US%L_to_m**2 * US%s_to_T
      if (icase == 2) then
        ! The limit is 3 beta at the face.  A production bug in calc_QG_Leith_viscosity (src/parameterizations/lateral/
        ! MOM_lateral_mixing_coeffs.F90, lines 1482 and 1498) takes 0.5*(a+b)**2 instead of (0.5*(a+b))**2 in beta
        ! at the faces, so that for the uniform beta of the grid beta at the face is sqrt(2) beta, and this pins it.
        call check_real(error, kh_u, kh_lim, thr=1.0e-10*kh_lim, rel=.false., &
                        more=trim(lab)//": viscosity at u points is limited to 3 sqrt(2) beta (bug)")
      else
        call check_real(error, kh_u, kh_free, thr=1.0e-10*kh_free, more=trim(lab)//": viscosity at u points")
      endif
    enddo ; enddo
    do j=G%jsc-1,G%jec ; do i=G%isc,G%iec
      kh_v = st%CS%KH_v_QG(i,j,1) * US%L_to_m**2 * US%s_to_T
      if (icase == 2) then
        ! The v-points at the walls use beta from halo points that are not set, so only the interior is checked.
        if ((j >= G%jsc) .and. (j < G%jec)) &
          call check_real(error, kh_v, kh_lim, thr=1.0e-10*kh_lim, rel=.false., &
                          more=trim(lab)//": viscosity at v points is limited to 3 sqrt(2) beta (bug)")
      else
        call check_real(error, kh_v, kh_free, thr=1.0e-10*kh_free, more=trim(lab)//": viscosity at v points")
      endif
    enddo ; enddo

    if (icase == 1) then
      ! With slopes that are the same at all interfaces, the vorticity gradients are not changed in an interior layer
      do j=1,G%ke+1
        slope_x(:,:,j) = 1.0e-3 * US%L_to_Z ; slope_y(:,:,j) = 2.0e-3 * US%L_to_Z
      enddo
      vort_dx(:,:) = 0.0
      call calc_QG_Leith_viscosity(st%CS, G, fx%GV, US, st%h, dz, 3, div_dx, div_dy, slope_x, slope_y, vort_dx, vort_dy)
      call check_real(error, maxval(abs(vort_dx)), 0.0, thr=0.0, &
                      more=trim(lab)//": uniform slopes do not change the x-derivative of the vorticity")
      call check_real(error, minval(vort_dy), maxval(vort_dy), thr=0.0, &
                      more=trim(lab)//": uniform slopes do not change the y-derivative of the vorticity")
      ! The slopes change with depth, and the y slopes change twice as fast as the x slopes, so the changes in
      ! the vorticity gradients are -f times the same factor, which is twice as large for the y-derivative.
      do j=1,G%ke+1
        slope_x(:,:,j) = 1.0e-3 * real(j)**2 * US%L_to_Z ; slope_y(:,:,j) = 2.0e-3 * real(j)**2 * US%L_to_Z
      enddo
      vort_dx(:,:) = 0.0 ; vort_dy(:,:) = 0.0
      call calc_QG_Leith_viscosity(st%CS, G, fx%GV, US, st%h, dz, 3, div_dx, div_dy, slope_x, slope_y, vort_dx, vort_dy)
      qx = 0.0 ; qy = 0.0
      do j=G%jsc,G%jec ; do i=G%isc,G%iec
        fx_m = 0.5 * (G%CoriolisBu(i,j) + G%CoriolisBu(i-1,j)) * US%s_to_T
        fy_m = 0.5 * (G%CoriolisBu(i,j) + G%CoriolisBu(i,j-1)) * US%s_to_T
        if (i == G%isc .and. j == G%jsc) then
          qx = vort_dx(i,j) * US%m_to_L * US%s_to_T / fx_m
          qy = vort_dy(i,j) * US%m_to_L * US%s_to_T / fy_m
        endif
        call check_real(error, vort_dx(i,j) * US%m_to_L * US%s_to_T, qx * fx_m, thr=1.0e-8*abs(qx * fx_m), &
                        more=trim(lab)//": the change in the x-derivative of the vorticity is proportional to f")
        call check_real(error, vort_dy(i,j) * US%m_to_L * US%s_to_T, qy * fy_m, thr=1.0e-8*abs(qy * fy_m), &
                        more=trim(lab)//": the change in the y-derivative of the vorticity is proportional to f")
      enddo ; enddo
      call check(error, qx > 0.0, .true., &
                 more=trim(lab)//": the vorticity gradient increases where slopes increase downward")
      call check_real(error, qy, 2.0 * qx, thr=1.0e-8*abs(qx), more=trim(lab)//": y slopes change twice as fast")
    endif
    deallocate(div_dx, div_dy, vort_dx, vort_dy, slope_x, slope_y, dz)
    end associate
    call VarMix_end(st%CS)
    call test_fixture_end(fx)
  enddo
end subroutine test_qg_leith

! ----------------------------------------------------------------------------------------------------------------
!  Diagnostics
! ----------------------------------------------------------------------------------------------------------------

!> Check that the diagnostics of all of the calculations are registered, and that posting them does not change the
!! results, which are compared with the results of the same calculations with the diagnostics turned off.  The
!! zonal and meridional components of S*N from the first calculation are also compared with their expected values.
subroutine test_diagnostics(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(vm_state), target :: st
  type(ocean_OBC_type), pointer :: OBC => NULL()
  real, parameter :: gx = 0.5, gy = 0.3 ! The density changes per grid cell [kg m-3]
  real, parameter :: dt_s = 900.0       ! The averaging interval [s]
  real, allocatable :: SNu(:,:,:), SNv(:,:,:), res(:,:,:), sqg(:,:,:), khu(:,:,:), khv(:,:,:), rdx(:,:,:)
  real, allocatable :: slope_x(:,:,:), slope_y(:,:,:), div_dx(:,:), div_dy(:,:), vort_dx(:,:), vort_dy(:,:)
  real, allocatable :: dz(:,:,:)
  real :: dxm ! The grid spacing [m]
  integer :: ipass, k

  call test_fixture_init(fx, "varmix_diags", [ character(len=60) :: eos_lines, &
      'KHTH_SLOPE_CFF = 0.1', 'USE_STORED_SLOPES = True', 'USE_SIMPLER_EADY_GROWTH_RATE = True', 'KD_SMOOTH = 0.0', &
      'VISBECK_L_SCALE = 1.0e4', 'RESOLN_SCALED_KH = True', 'USE_QG_LEITH_GM = True', 'LEITH_LAP_CONST = 0.5', &
      'KHTH_USE_SQG_STRUCT = True', 'KHTR_USE_SQG_STRUCT = True', 'KD_GL90_USE_SQG_STRUCT = True', &
      'BS_USE_SQG_STRUCT = True', 'INTERPOLATED_SQG_STRUCTURE = True' ])
  call set_state(fx, st, gx, gy)
  call init_varmix(fx, st)
  associate (CS => st%CS)
  call check(error, CS%id_SN_u > 0 .and. CS%id_SN_v > 0 .and. CS%id_L2u > 0 .and. CS%id_L2v > 0, .true., &
             more="S*N and the squared length scales are registered")
  call check(error, CS%id_N2_u > 0 .and. CS%id_N2_v > 0 .and. CS%id_S2_u > 0 .and. CS%id_S2_v > 0, .true., &
             more="N2 and S2 are registered")
  call check(error, CS%id_dzu > 0 .and. CS%id_dzv > 0 .and. CS%id_dzSxN > 0 .and. CS%id_dzSyN > 0, .true., &
             more="the thicknesses and dz S N are registered")
  call check(error, CS%id_Res_fn > 0 .and. CS%id_Rd_dx > 0, .true., more="Res_fn and Rd_dx are registered")
  call check(error, CS%id_KH_u_QG > 0 .and. CS%id_KH_v_QG > 0, .true., more="the QG Leith viscosities are registered")
  call check(error, CS%id_sqg_struct > 0 .and. CS%id_BS_struct > 0 .and. CS%id_khth_struct > 0 .and. &
             CS%id_khtr_struct > 0 .and. CS%id_kdgl90_struct > 0, .true., more="the vertical structures are registered")

  allocate(SNu(2,fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed), SNv(2,fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB))
  allocate(res(2,fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), rdx(2,fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed))
  allocate(sqg(2,fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), khu(2,fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed))
  allocate(khv(2,fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB))
  allocate(slope_x(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,fx%GV%ke+1), source=0.0)
  allocate(slope_y(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,fx%GV%ke+1), source=0.0)
  allocate(div_dx(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed), source=1.0e-12*fx%US%L_to_m*fx%US%T_to_s)
  allocate(div_dy(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB), source=0.0)
  allocate(vort_dx(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB), source=0.0)
  allocate(vort_dy(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed), source=1.0e-12*fx%US%L_to_m*fx%US%T_to_s)
  allocate(dz(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,fx%GV%ke), source=dz_m*fx%US%m_to_Z)
  dxm = fx%G%dxCu(fx%G%isc,fx%G%jsc) * fx%US%L_to_m

  do ipass=1,2
    if (ipass == 2) then
      ! Turn off all of the diagnostics and repeat the calculations
      CS%id_SN_u = -1 ; CS%id_SN_v = -1 ; CS%id_L2u = -1 ; CS%id_L2v = -1 ; CS%id_Res_fn = -1
      CS%id_N2_u = -1 ; CS%id_N2_v = -1 ; CS%id_S2_u = -1 ; CS%id_S2_v = -1 ; CS%id_dzu = -1 ; CS%id_dzv = -1
      CS%id_dzSxN = -1 ; CS%id_dzSyN = -1 ; CS%id_Rd_dx = -1 ; CS%id_KH_u_QG = -1 ; CS%id_KH_v_QG = -1
      CS%id_sqg_struct = -1 ; CS%id_BS_struct = -1 ; CS%id_khth_struct = -1 ; CS%id_khtr_struct = -1
      CS%id_kdgl90_struct = -1
      CS%use_simpler_Eady_growth_rate = .true.
    endif
    call enable_averaging(dt_s, fx%Time, fx%diag)
    call calc_resoln_function(st%h, st%tv, fx%G, fx%GV, fx%US, CS, st%MEKE, OBC, 0.0)
    res(ipass,:,:) = CS%Res_fn_h(:,:) ; rdx(ipass,:,:) = CS%Rd_dx_h(:,:)
    sqg(ipass,:,:) = CS%sqg_struct(:,:,fx%GV%ke)
    call calc_slope_functions(st%h, st%tv, 0.0, fx%G, fx%GV, fx%US, CS, OBC)
    if (ipass == 1) then
      call check_SN(error, fx, CS, sn_column(fx, gx, dxm, [1.0, 1.0, 1.0, 1.0]), &
                    sn_column(fx, gy, dxm, [1.0, 1.0, 1.0, 1.0]), "with diagnostics")
    endif
    SNu(ipass,:,:) = CS%SN_u(:,:) ; SNv(ipass,:,:) = CS%SN_v(:,:)
    ! The old Visbeck calculation posts the depth averaged squared slopes
    CS%use_simpler_Eady_growth_rate = .false.
    call calc_slope_functions(st%h, st%tv, 0.0, fx%G, fx%GV, fx%US, CS, OBC)
    CS%use_simpler_Eady_growth_rate = .true.
    call calc_QG_slopes(st%h, st%tv, 0.0, fx%G, fx%GV, fx%US, slope_x, slope_y, CS, OBC)
    do k=1,fx%GV%ke
      call calc_QG_Leith_viscosity(CS, fx%G, fx%GV, fx%US, st%h, dz, k, div_dx, div_dy, slope_x, slope_y, &
                                   vort_dx, vort_dy)
    enddo
    khu(ipass,:,:) = CS%KH_u_QG(:,:,fx%GV%ke)
    khv(ipass,:,:) = CS%KH_v_QG(:,:,fx%GV%ke)
    call disable_averaging(fx%diag)
    vort_dx(:,:) = 0.0 ; vort_dy(:,:) = 1.0e-12*fx%US%L_to_m*fx%US%T_to_s
  enddo
  call check_real(error, maxval(abs(res(1,:,:) - res(2,:,:))), 0.0, thr=0.0, more="Res_fn is unchanged by diagnostics")
  call check_real(error, maxval(abs(rdx(1,:,:) - rdx(2,:,:))), 0.0, thr=0.0, more="Rd/dx is unchanged by diagnostics")
  call check_real(error, maxval(abs(sqg(1,:,:) - sqg(2,:,:))), 0.0, thr=0.0, &
                  more="the SQG structure is unchanged by diagnostics")
  call check_real(error, maxval(abs(SNu(1,:,:) - SNu(2,:,:))), 0.0, thr=0.0, more="S*N is unchanged by diagnostics")
  call check_real(error, maxval(abs(SNv(1,:,:) - SNv(2,:,:))), 0.0, thr=0.0, more="S*N is unchanged by diagnostics")
  call check_real(error, maxval(abs(khu(1,:,:) - khu(2,:,:))), 0.0, thr=0.0, more="the viscosity is unchanged")
  call check_real(error, maxval(abs(khv(1,:,:) - khv(2,:,:))), 0.0, thr=0.0, more="the viscosity is unchanged")
  call check(error, maxval(abs(SNu(1,:,:))) > 0.0 .and. maxval(abs(khu(1,:,:))) > 0.0 .and. &
             minval(res(1,fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec)) > 0.0, .true., &
             more="there are non-zero results to compare")
  end associate
  call VarMix_end(st%CS)
  call test_fixture_end(fx)
end subroutine test_diagnostics

! ----------------------------------------------------------------------------------------------------------------
!  Debugging
! ----------------------------------------------------------------------------------------------------------------

!> Check that the debugging checksums do not change the results
subroutine test_debug(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(vm_state), target :: st_a, st_b
  type(ocean_OBC_type), pointer :: OBC => NULL()
  integer :: icase

  do icase=1,3
    call run_case("varmix_dbg_a"//to_string(icase), icase, "DEBUG = False", st_a)
    call run_case("varmix_dbg_b"//to_string(icase), icase, "DEBUG = True ", st_b)
    if (icase == 1) then
      call check_real_array(error, reshape(st_a%CS%SN_u, [size(st_a%CS%SN_u)]), &
                            reshape(st_b%CS%SN_u, [size(st_b%CS%SN_u)]), thr=0.0, &
                            more="debugging does not change the Eady growth rate at any u point")
      call check_real_array(error, reshape(st_a%CS%SN_v, [size(st_a%CS%SN_v)]), &
                            reshape(st_b%CS%SN_v, [size(st_b%CS%SN_v)]), thr=0.0, &
                            more="debugging does not change the Eady growth rate at any v point")
      call check(error, maxval(abs(st_a%CS%SN_u)) > 0.0, .true., more="there is an Eady growth rate to compare")
    elseif (icase == 2) then
      call check_real_array(error, reshape(st_a%CS%SN_u, [size(st_a%CS%SN_u)]), &
                            reshape(st_b%CS%SN_u, [size(st_b%CS%SN_u)]), thr=0.0, &
                            more="debugging does not change the old Visbeck coefficients at any u point")
      call check(error, maxval(abs(st_a%CS%SN_u)) > 0.0, .true., more="there are coefficients to compare")
    else
      call check_real_array(error, reshape(st_a%CS%Res_fn_h, [size(st_a%CS%Res_fn_h)]), &
                            reshape(st_b%CS%Res_fn_h, [size(st_b%CS%Res_fn_h)]), thr=0.0, &
                            more="debugging does not change the resolution function at any point")
      call check(error, maxval(abs(st_a%CS%Res_fn_h)) > 0.0, .true., more="there is a resolution function to compare")
    endif
    call VarMix_end(st_a%CS) ; call VarMix_end(st_b%CS)
  enddo

contains

  !> Run the calculation of the Eady growth rate or resolution function with a state
  subroutine run_case(name, kind, debug_line, st)
    character(len=*),       intent(in)    :: name !< The name of the fixture
    integer,                intent(in)    :: kind !< 1 for the simpler Eady growth rate, 2 for the old Visbeck
                                                  !! coefficients, 3 for the resolution function
    character(len=*),       intent(in)    :: debug_line !< The line that sets the DEBUG parameter
    type(vm_state), target, intent(out)   :: st   !< The state and results

    call test_fixture_init(fx, name, [ character(len=60) :: eos_lines, 'KHTH_SLOPE_CFF = 0.1', &
        'USE_STORED_SLOPES = True', 'KD_SMOOTH = 0.0', 'VISBECK_L_SCALE = 1.0e4', &
        flag('USE_SIMPLER_EADY_GROWTH_RATE', kind == 1), &
        flag('RESOLN_SCALED_KH', kind == 3), debug_line ])
    call set_state(fx, st, 0.5, 0.3)
    call init_varmix(fx, st)
    if (kind <= 2) then
      call calc_slope_functions(st%h, st%tv, 0.0, fx%G, fx%GV, fx%US, st%CS, OBC)
    else
      call calc_resoln_function(st%h, st%tv, fx%G, fx%GV, fx%US, st%CS, st%MEKE, OBC, 0.0)
    endif
    call test_fixture_end(fx)
  end subroutine run_case
end subroutine test_debug

end module MOM_lateral_mixing_coeffs_tests
