! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the options and the less common branches of the finite volume pressure gradient force
!! (MOM_PressureForce_FV), which extend the tests of MOM_PressureForce_tests.
!!
!! The tests run on the shared grid of the test fixture that the drivers set up (8 x 6 x 5 cells of 100 km, flat
!! bottom 1000 m deep, equal layers of 100 m or the equivalent mass), with the Boussinesq, semi-Boussinesq or
!! non-Boussinesq equations depending on the driver.  They use the following properties:
!!  - A resting state with a horizontally uniform stratification, with or without a uniform atmospheric pressure,
!!    has no pressure force, for every option of the integrals, with a nonlinear equation of state.
!!  - The pressure force does not depend on the direction of the grid or on the sign of the coordinate: the
!!    meridional force of a state that varies only in y equals the zonal force of the same state varying in x, and
!!    reflecting a state in x reverses the sign of the zonal force.  These hold for every option, so they test the
!!    separate x and y branches of the code, including steep sea surface and atmospheric pressure steps like those
!!    under ice shelves, and columns with vanished layers.
!!  - When the temperature and salinity do not vary horizontally and the equation of state is linear, the
!!    corrections of the integrals and the mass weighting vanish, so they do not change the answer.  An
!!    atmospheric pressure that rises by dp from cell to cell accelerates every layer by -dp/(Rho0*dx) with the
!!    Boussinesq equations and -alpha_k*dp/dx without, however steep it is.
!!  - Two layers with equal and opposite thickness anomalies that vary linearly in x have a flat sea surface and
!!    a tilted interface.  In the Boussinesq equations the pressure at a fixed height below the interface changes
!!    by g*(rho_1 - rho_2)*dh_1/dx so that all layers below the interface are accelerated by
!!    g*(rho_2 - rho_1)/Rho0*dh_1/dx, while the layer above has no acceleration.  With the non-Boussinesq equations
!!    the geopotential of the surface changes by g*(alpha_1 - alpha_2)*dm_1/dx, which accelerates only the top layer,
!!    as the layer below has the same geopotential at every pressure.
!!  - Tidal forcing and self-attraction and loading with a flat sea surface add the gradient of the tide to the
!!    force, with the weights of the interface-shifting form or the form that adds the gradient directly.
!! Accelerations are compared in MKS units, so a driver with dimensional rescaling tests dimensional consistency.
module MOM_PressureForce_ext_tests

use MOM_ALE, only : ALE_init
use MOM_io, only : MOM_infra_file, MOM_field, vardesc, var_desc, create_MOM_file, MOM_write_field
use MOM_PressureForce_tests, only : pf_state, init_pf, run_pf, finish_pf, set_eos_state, h_to_mks
use MOM_PressureForce_tests, only : layer_mks, g_mks, dx_mks, rho_eos, S_ref_ppt, T_ref_C
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, to_string, remove_file
use MOM_tidal_forcing, only : calc_tidal_forcing
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

!> A description of a state that varies in one horizontal direction, as a function of the index s of the cell along
!! that direction from the first computational cell
type :: scn_type
  real :: dT_s = 0.0      !< The change in temperature from one cell to the next [degC]
  real :: dS_s = 0.0      !< The change in salinity from one cell to the next [ppt]
  real :: dT_k = 0.0      !< The change in temperature from one layer to the next [degC]
  real :: dS_k = 0.0      !< The change in salinity from one layer to the next [ppt]
  real :: dh1 = 0.0       !< The fractional change in the thickness of the top layer from one cell to the next
                          !! [nondim]
  real :: tilt12 = 0.0    !< The fractional change in the thicknesses of layers 1 and 2, which increases layer 1 and
                          !! decreases layer 2, from one cell to the next [nondim]
  real :: deep = 0.0      !< The fractional increase in the thickness of layers 2 to 5 in cells with s >= 2 [nondim]
  logical :: cliff = .false. !< If true, layers 2 to 5 are massless in the cells with s >= 2
  real :: dp = 0.0        !< The change in atmospheric pressure from one cell to the next [Pa]
  real :: p_step = 0.0    !< The increase in atmospheric pressure in cells with s >= 2 [Pa]
end type scn_type

!> A set of options of the pressure force calculation
type :: opt_type
  character(len=60) :: lines(4) = ' ' !< Lines of parameter text
  integer :: recon = 0     !< The scheme of the vertical reconstruction of T and S, or 0 for none [nondim]
  logical :: bous_only = .false. !< If true, the options are not valid for the non-Boussinesq equations
end type opt_type

integer, parameter :: n_opt = 13 !< The number of sets of options
character(len=60), parameter :: wright_lines(1) = [ character(len=60) :: 'EQN_OF_STATE = "WRIGHT"' ] !< A nonlinear
                                !! equation of state
character(len=60), parameter :: wright_quad_lines(2) = [ character(len=60) :: 'EQN_OF_STATE = "WRIGHT"', &
    'EOS_QUADRATURE = True' ] !< The nonlinear equation of state with numerical integration of the pressure
character(len=60), parameter :: linear_lines(4) = [ character(len=60) :: 'EQN_OF_STATE = "LINEAR"', &
    'RHO_T0_S0 = 1000.0', 'DRHO_DT = -0.2', 'DRHO_DS = 0.8' ] !< The parameters of the linear equation of state
integer, parameter :: n_scn = 6 !< The number of scenarios of the symmetry tests
real, parameter :: sym_thr = 1.0e-9 !< The tolerance of the symmetry tests relative to the largest acceleration [nondim]

contains

!> Collect the tests of the options of the finite volume pressure force
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("a resting stratified state has no pressure force with any option", test_resting), &
    new_unittest("the pressure force is symmetric in direction and reflection with any option", test_symmetry), &
    new_unittest("options do not change the force of a state with uniform temperature and salinity", &
                 test_uniform_ts), &
    new_unittest("a steep atmospheric pressure ramp accelerates layers by the pressure gradient", test_steep_ramp), &
    new_unittest("a tilted interface under a flat surface gives the reduced gravity acceleration", &
                 test_internal_tilt), &
    new_unittest("tides and self-attraction and loading add the gradient of the tide", test_tides), &
    new_unittest("self-attraction and loading from the bottom pressure", test_sal_bpa), &
    new_unittest("the Stanley variance correction acts only with a nonlinear equation of state", test_stanley), &
    new_unittest("a reduced gravity with an equation of state and atmospheric pressure", test_gfs_eos), &
    new_unittest("debugging output does not change the answer", test_debug) ]
end subroutine collect_tests

!> The set of options number n
function get_opt(n) result(o)
  integer, intent(in) :: n !< The number of the set of options, from 1 to n_opt
  type(opt_type) :: o !< The options

  select case (n)
    case (1) ; o%lines(1) = ' '
    case (2) ; o%lines(1) = 'CORRECTION_INTXPA = True'
    case (3) ; o%lines(1) = 'RESET_INTXPA_INTEGRAL = True'
    case (4) ; o%lines(1:2) = [ character(len=60) :: 'RESET_INTXPA_INTEGRAL = True', &
                                'RESET_INTXPA_INTEGRAL_FLATTEST = True' ]
    case (5) ; o%lines(1) = 'MASS_WEIGHT_IN_PRESSURE_GRADIENT = True'
    case (6) ; o%lines(1:2) = [ character(len=60) :: 'MASS_WEIGHT_IN_PRESSURE_GRADIENT = True', &
                                'MASS_WEIGHT_IN_PGF_VANISHED_ONLY = True' ]
    case (7) ; o%lines(1:2) = [ character(len=60) :: 'MASS_WEIGHT_IN_PRESSURE_GRADIENT = True', &
                                'MASS_WEIGHT_IN_PRESSURE_GRADIENT_TOP = False' ]
    case (8) ; o%lines(1:2) = [ character(len=60) :: 'USE_INACCURATE_PGF_RHO_ANOM = True', 'RHO_PGF_REF = 1030.0' ]
    case (9) ; o%lines(1:3) = [ character(len=60) :: 'CORRECTION_INTXPA = True', 'RESET_INTXPA_INTEGRAL = True', &
                                'MASS_WEIGHT_IN_PRESSURE_GRADIENT = True' ]
    case (10) ; o%lines(1) = 'SSH_IN_EOS_PRESSURE_FOR_PGF = True'
               o%bous_only = .true.
    case (11) ; o%recon = 1
               o%lines(1:2) = [ character(len=60) :: 'RESET_INTXPA_INTEGRAL = True', 'CORRECTION_INTXPA = True' ]
    case (12) ; o%recon = 3
               o%lines(1:2) = [ character(len=60) :: 'RESET_INTXPA_INTEGRAL = True', &
                                'RESET_INTXPA_INTEGRAL_FLATTEST = True' ]
    case (13) ; o%recon = 2 ; o%bous_only = .true.
               o%lines(1) = 'MASS_WEIGHT_IN_PRESSURE_GRADIENT = True'
  end select
end function get_opt

!> The parameter text of a set of options, with the lines that the vertical reconstruction needs
function opt_text(o, base) result(lines)
  type(opt_type), intent(in) :: o !< The options
  character(len=*), intent(in) :: base(:) !< The other parameter text
  character(len=60), allocatable :: lines(:) !< The parameter text

  if (o%recon > 0) then
    lines = [ character(len=60) :: base, o%lines, 'RECONSTRUCT_FOR_PRESSURE = True', &
              'PRESSURE_RECONSTRUCTION_SCHEME = '//to_string(o%recon), 'REGRIDDING_COORDINATE_MODE = "ZSTAR"', &
              'ALE_COORDINATE_CONFIG = "UNIFORM"' ]
  else
    lines = [ character(len=60) :: base, o%lines ]
  endif
end function opt_text

!> Open a test with an equation of state and a set of options, and the vertical reconstruction if this is needed
subroutine open_opt(fx, st, name, o, eos, use_patm, no_eos)
  type(test_fixture_type), intent(inout) :: fx !< The test fixture, which this opens
  type(pf_state), target, intent(inout) :: st !< The state, which this sets up
  character(len=*), intent(in) :: name !< The name of the test
  type(opt_type), intent(in) :: o !< The options
  character(len=*), intent(in) :: eos(:) !< The parameter text of the equation of state
  logical, intent(in) :: use_patm !< If true, allocate an atmospheric pressure
  logical, optional, intent(in) :: no_eos !< If true, the layers have uniform densities with no equation of state
  logical :: skip_eos ! True if there is no equation of state

  call init_pf(fx, st, name, opt_text(o, eos))
  if (o%recon > 0) call ALE_init(fx%PF, fx%G, fx%GV, fx%US, fx%G%max_depth, st%ALE_CSp)
  skip_eos = .false.
  if (present(no_eos)) skip_eos = no_eos
  if (.not.skip_eos) call set_eos_state(fx, st, 0.0, 0.0)
  if (use_patm) allocate(st%p_atm(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed))
end subroutine open_opt

!> The index s of a cell along the direction of variation, from the first computational cell, for a state that
!! varies in x (orient=1) or y (orient=2), or that is reflected in x if flip is true
integer function scoord(fx, orient, flip, i, j)
  type(test_fixture_type), intent(in) :: fx !< The test fixture
  integer, intent(in) :: orient !< The direction of variation: 1 for x and 2 for y
  logical, intent(in) :: flip !< If true, reflect the state in the middle of the zonal domain, including halos
  integer, intent(in) :: i !< The zonal index of the cell
  integer, intent(in) :: j !< The meridional index of the cell

  if (orient == 1) then
    scoord = i - fx%G%isc
    if (flip) scoord = (fx%G%isd + fx%G%ied - 2*fx%G%isc) - scoord
  else
    scoord = j - fx%G%jsc
    if (flip) scoord = (fx%G%jsd + fx%G%jed - 2*fx%G%jsc) - scoord
  endif
end function scoord

!> Fill the thicknesses, temperature, salinity and atmospheric pressure of the state with a scenario
subroutine apply_scn(fx, st, sc, orient, flip)
  type(test_fixture_type), intent(in) :: fx !< The test fixture
  type(pf_state), intent(inout) :: st !< The state
  type(scn_type), intent(in) :: sc !< The scenario
  integer, intent(in) :: orient !< The direction of variation: 1 for x and 2 for y
  logical, intent(in) :: flip !< If true, reflect the state in x
  ! Local variables
  real :: base ! The thickness of an undisturbed layer [H ~> m or kg m-2]
  real :: fs   ! The cell index [nondim]
  integer :: i, j, k, s

  base = layer_mks(fx) / h_to_mks(fx)
  do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    s = scoord(fx, orient, flip, i, j) ; fs = real(s)
    st%h(i,j,1) = base * (1.0 + sc%dh1*fs + sc%tilt12*fs)
    do k=2,fx%GV%ke
      if (sc%cliff .and. (s >= 2)) then
        st%h(i,j,k) = 0.0
      elseif (s >= 2) then
        st%h(i,j,k) = base * (1.0 + sc%deep)
      else
        st%h(i,j,k) = base
      endif
    enddo
    st%h(i,j,2) = st%h(i,j,2) - base * sc%tilt12*fs
    if (st%use_eos) then
      do k=1,fx%GV%ke
        st%tv%T(i,j,k) = (T_ref_C + sc%dT_s*fs + sc%dT_k*real(k-1)) * fx%US%degC_to_C
        st%tv%S(i,j,k) = (S_ref_ppt + sc%dS_s*fs + sc%dS_k*real(k-1)) * fx%US%ppt_to_S
      enddo
    endif
    if (associated(st%p_atm)) then
      st%p_atm(i,j) = (sc%dp*fs + merge(sc%p_step, 0.0, s >= 2)) * fx%US%Pa_to_RL2_T2
    endif
  enddo ; enddo
end subroutine apply_scn

!> The zonal accelerations on the zonal faces between cells s and s+1, for s from -1 to 7 [m s-2]
function u_faces(fx, st) result(a)
  type(test_fixture_type), intent(in) :: fx !< The test fixture
  type(pf_state), intent(in) :: st !< The state
  real :: a(-1:7,fx%GV%ke) !< The accelerations [m s-2]
  integer :: s, k

  do k=1,fx%GV%ke ; do s=-1,7
    a(s,k) = st%PFu(fx%G%isc+s, fx%G%jsc, k) * fx%US%L_T2_to_m_s2
  enddo ; enddo
end function u_faces

!> The meridional accelerations on the meridional faces between cells s and s+1, for s from 0 to 4 [m s-2]
function v_faces(fx, st) result(a)
  type(test_fixture_type), intent(in) :: fx !< The test fixture
  type(pf_state), intent(in) :: st !< The state
  real :: a(0:4,fx%GV%ke) !< The accelerations [m s-2]
  integer :: s, k

  do k=1,fx%GV%ke ; do s=0,4
    a(s,k) = st%PFv(fx%G%isc, fx%G%jsc+s, k) * fx%US%L_T2_to_m_s2
  enddo ; enddo
end function v_faces

!> The scenario number n of the symmetry tests, which have a nonlinear equation of state, and a note of whether
!! an atmospheric pressure is used
function get_scn(n, use_patm) result(sc)
  integer, intent(in) :: n !< The number of the scenario, from 1 to n_scn
  logical, intent(out) :: use_patm !< True if the scenario has an atmospheric pressure
  type(scn_type) :: sc !< The scenario

  use_patm = .true.
  sc%dT_s = 0.3 ; sc%dS_s = 0.2 ; sc%dT_k = -0.6 ; sc%dS_k = 0.1
  select case (n)
    case (1) ! Open ocean: the top layer thickens to the east, and temperature and salinity vary
      sc%dh1 = 0.05 ; use_patm = .false.
    case (2) ! A gentle atmospheric pressure ramp
      sc%dh1 = 0.05 ; sc%dp = 2.0e5
    case (3) ! A step in the atmospheric pressure, with the deeper layers thicker in the east
      sc%dh1 = 0.02 ; sc%deep = 1.0 ; sc%p_step = 2.5e6
    case (4) ! An enormous step in the atmospheric pressure over a column with thick layers
      sc%dh1 = 0.02 ; sc%p_step = 8.0e6 ; sc%dp = 1.0e5 ; sc%deep = 0.5
    case (5) ! A cliff: only the top layer exists in the east
      sc%dh1 = 0.02 ; sc%cliff = .true. ; sc%p_step = 1.0e6
    case (6) ! An atmospheric pressure that falls to the east as the surface rises, as under the front of an ice shelf
      sc%dh1 = 0.05 ; sc%dp = -4.0e5
  end select
end function get_scn

!> The largest absolute difference between two arrays [m s-2]
real function max_diff(a, b)
  real, intent(in) :: a(:,:) !< The first array [m s-2]
  real, intent(in) :: b(:,:) !< The second array [m s-2]

  max_diff = maxval(abs(a - b))
end function max_diff

!> With a nonlinear equation of state, a resting stratified state, with or without a uniform atmospheric
!! pressure, has no pressure force for any set of options.
subroutine test_resting(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(pf_state), target :: st ! The state
  type(scn_type) :: sc ! The scenario
  type(opt_type) :: o ! The options
  real :: a_max ! The largest acceleration [m s-2]
  integer :: n, m, i, j

  sc%dT_k = -0.6 ; sc%dS_k = 0.1
  do m=0,1 ; do n=1,n_opt
    o = get_opt(n)
    call open_opt(fx, st, "pf_ext_resting", o, wright_lines, m==1)
    if (o%bous_only .and. (.not.fx%GV%Boussinesq)) then
      call finish_pf(fx, st)
      cycle
    endif
    call apply_scn(fx, st, sc, 1, .false.)
    if (m == 1) then
      do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied ; st%p_atm(i,j) = 5.0e5 * fx%US%Pa_to_RL2_T2 ; enddo ; enddo
    endif
    call run_pf(fx, st)
    a_max = max(maxval(abs(u_faces(fx, st))), maxval(abs(v_faces(fx, st))))
    call check_real(error, a_max, 0.0, thr=1.0e-9, &
                    more="a resting state has no force, option set "//to_string(n/10)//to_string(mod(n,10))// &
                         merge(" with a uniform atmospheric pressure", "                                    ", m==1))
    call finish_pf(fx, st)
  enddo ; enddo
end subroutine test_resting

!> The force of states with horizontal variations of temperature, salinity, thickness and atmospheric pressure is the
!! same for a state that varies in y as for a state that varies in x, and changes sign when the state is reflected
!! in x, for every set of options.
subroutine test_symmetry(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(pf_state), target :: st ! The state
  type(scn_type) :: sc ! The scenario
  type(opt_type) :: o ! The options
  real :: a_x(-1:7,5), a_y(0:4,5), a_m(-1:7,5), a_r(-1:7,5) ! The accelerations of the states that vary in x, in y
                           ! and reflected in x, and the reflection of the last [m s-2]
  real :: scale ! The largest acceleration [m s-2]
  integer :: n, m, k, s, q
  logical :: use_patm
  character(len=60) :: label

  do q=1,2 ; do m=1,n_scn
    do n=1,n_opt
      o = get_opt(n)
      sc = get_scn(m, use_patm)
      label = "scenario "//to_string(m)//", options "//to_string(n/10)//to_string(mod(n,10))// &
              merge(", analytic  ", ", quadrature", q==1)
      if (q == 1) then
        call open_opt(fx, st, "pf_ext_symmetry", o, wright_lines, use_patm)
      else
        call open_opt(fx, st, "pf_ext_symmetry", o, wright_quad_lines, use_patm)
      endif
      if (o%bous_only .and. (.not.fx%GV%Boussinesq)) then
        call finish_pf(fx, st)
        cycle
      endif
      ! The analytic integrals of specific volume with the Wright equation of state do not apply the mass weighting
      ! in y (MOM_EOS_Wright.F90, int_spec_vol_dp_wright and its relatives), so with the non-Boussinesq equations
      ! the symmetry in direction does not hold with mass weighting, and the quadrature form is used instead.
      if ((q == 1) .and. (.not.fx%GV%Boussinesq) .and. any(index(o%lines, 'MASS_WEIGHT') > 0)) then
        call finish_pf(fx, st)
        cycle
      endif
      call apply_scn(fx, st, sc, 1, .false.) ; call run_pf(fx, st) ; a_x = u_faces(fx, st)
      call apply_scn(fx, st, sc, 2, .false.) ; call run_pf(fx, st) ; a_y = v_faces(fx, st)
      call apply_scn(fx, st, sc, 1, .true.) ; call run_pf(fx, st) ; a_m = u_faces(fx, st)
      scale = maxval(abs(a_x))
      call check(error, scale > 1.0e-8, more="the state has an acceleration to compare, "//trim(label))
      if (scale > 0.0) then
        call check_real(error, max_diff(a_x(0:4,:), a_y) / scale, 0.0, thr=sym_thr, &
                        more="meridional force of a y state matches the zonal force of an x state, "//trim(label))
        do k=1,fx%GV%ke ; do s=-1,7
          a_r(s,k) = -a_m(6-s,k)
        enddo ; enddo
        call check_real(error, max_diff(a_x, a_r) / scale, 0.0, thr=sym_thr, &
                        more="the force of a reflected state is reversed, "//trim(label))
      endif
      call finish_pf(fx, st)
    enddo
  enddo ; enddo
end subroutine test_symmetry

!> When the temperature and salinity vary only in the vertical and the equation of state is linear, the integrals
!! are exact, so the corrections and the mass weighting do not change the answer, whatever the thickness
!! and atmospheric pressure structure.  Reconstruction in the vertical is not included, as it changes the profile in
!! each layer.
subroutine test_uniform_ts(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(pf_state), target :: st ! The state
  type(scn_type) :: sc ! The scenario
  type(opt_type) :: o ! The options
  real :: a_ref(-1:7,5) ! The accelerations of the default options [m s-2]
  real :: scale ! The largest acceleration [m s-2]
  integer :: n, m
  logical :: use_patm

  do m=1,n_scn
    do n=1,n_opt
      o = get_opt(n)
      if (o%recon > 0) cycle
      sc = get_scn(m, use_patm)
      sc%dT_s = 0.0 ; sc%dS_s = 0.0 ; sc%dS_k = 0.4 ; sc%dT_k = 0.0
      call open_opt(fx, st, "pf_ext_uniform", o, linear_lines, use_patm)
      if (o%bous_only .and. (.not.fx%GV%Boussinesq)) then
        call finish_pf(fx, st)
        cycle
      endif
      call apply_scn(fx, st, sc, 1, .false.) ; call run_pf(fx, st)
      if (n == 1) then
        a_ref = u_faces(fx, st)
      else
        scale = maxval(abs(a_ref))
        call check_real(error, max_diff(u_faces(fx, st), a_ref) / scale, 0.0, thr=1.0e-8, &
                        more="options do not change the force with uniform T and S, scenario "//to_string(m)// &
                             ", options "//to_string(n/10)//to_string(mod(n,10)))
      endif
      call finish_pf(fx, st)
    enddo
  enddo
end subroutine test_uniform_ts

!> An atmospheric pressure that increases by a large amount from cell to cell, enough that the pressure of a
!! cell is below the pressure at the bottom of several layers of its neighbor, accelerates every layer by
!! -dp/(Rho0*dx) with the Boussinesq equations and by -alpha_k*dp/dx without, as the layers have uniform density.
subroutine test_steep_ramp(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(pf_state), target :: st ! The state
  type(scn_type) :: sc ! The scenario
  type(opt_type) :: o ! The options
  real :: a(5), dp ! The expected accelerations [m s-2] and the pressure change from cell to cell [Pa]
  real, parameter :: dp_list(3) = [1.5e6, 3.5e6, 9.0e6] ! The pressure changes from cell to cell [Pa]
  real :: a_u(-1:7,5) ! The accelerations [m s-2]
  integer :: n, m, k

  do m=1,3
    dp = dp_list(m)
    do n=1,n_opt
      o = get_opt(n)
      if (o%recon > 0) cycle
      sc%dS_k = 0.4 ; sc%dp = dp
      call open_opt(fx, st, "pf_ext_ramp", o, linear_lines, .true.)
      if (o%bous_only .and. (.not.fx%GV%Boussinesq)) then
        call finish_pf(fx, st)
        cycle
      endif
      call apply_scn(fx, st, sc, 1, .false.)
      do k=1,5
        if (fx%GV%Boussinesq) then
          a(k) = -(dp / dx_mks(fx)) / (fx%GV%Rho0*fx%US%R_to_kg_m3)
        else
          a(k) = -(dp / dx_mks(fx)) / rho_eos(S_ref_ppt + sc%dS_k*real(k-1))
        endif
      enddo
      call run_pf(fx, st)
      a_u = u_faces(fx, st)
      do k=1,5
        call check_real(error, maxval(abs(a_u(0:4,k) - a(k))) / abs(a(1)), 0.0, thr=1.0e-7, &
                        more="steep atmospheric pressure ramp "//to_string(m)//", options "// &
                             to_string(n/10)//to_string(mod(n,10))//", layer "//to_string(k))
      enddo
      call finish_pf(fx, st)
    enddo
  enddo
end subroutine test_steep_ramp

!> A flat sea surface over layers whose thicknesses change in opposite directions has a tilted interface between
!! layers 1 and 2, which has the reduced gravity acceleration below the interface in the Boussinesq equations and
!! only in the top layer in the non-Boussinesq equations.  See the description of the module.
subroutine test_internal_tilt(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(pf_state), target :: st ! The state
  type(scn_type) :: sc ! The scenario
  type(opt_type) :: o ! The options
  real :: a(5) ! The expected accelerations [m s-2]
  real :: rho(5), dm ! The layer densities [kg m-3] and the change in thickness of layer 1 between cells [m or kg m-2]
  real :: a_u(-1:7,5) ! The accelerations [m s-2]
  integer :: n, m, k

  sc%tilt12 = 0.01
  do m=0,1
    do n=1,n_opt
      o = get_opt(n)
      if (o%recon > 0) cycle
      sc%dS_k = 2.0
      ! Without an equation of state the options that correct the integrals for it are turned off by USE_EOS.
      if (m == 0) then
        call open_opt(fx, st, "pf_ext_interface", o, [ character(len=60) :: 'USE_EOS = False' ], .false., no_eos=.true.)
      else
        call open_opt(fx, st, "pf_ext_interface", o, linear_lines, .false.)
      endif
      if (o%bous_only .and. (.not.fx%GV%Boussinesq)) then
        call finish_pf(fx, st)
        cycle
      endif
      if (m == 0) then
        do k=1,5 ; rho(k) = fx%GV%Rlay(k) * fx%US%R_to_kg_m3 ; enddo
      else
        do k=1,5 ; rho(k) = rho_eos(S_ref_ppt + sc%dS_k*real(k-1)) ; enddo
      endif
      dm = sc%tilt12 * layer_mks(fx)
      a(:) = 0.0
      if (fx%GV%Boussinesq) then
        a(2:5) = g_mks(fx) * (rho(2) - rho(1)) / (fx%GV%Rho0*fx%US%R_to_kg_m3) * dm / dx_mks(fx)
      else
        a(1) = -g_mks(fx) * (1.0/rho(1) - 1.0/rho(2)) * dm / dx_mks(fx)
      endif
      call apply_scn(fx, st, sc, 1, .false.)
      call run_pf(fx, st)
      a_u = u_faces(fx, st)
      do k=1,5
        call check_real(error, maxval(abs(a_u(0:4,k) - a(k))) / maxval(abs(a)), 0.0, thr=1.0e-7, &
                        more="acceleration of a tilted interface, EOS "//to_string(m)//", options "// &
                             to_string(n/10)//to_string(mod(n,10))//", layer "//to_string(k))
      enddo
      call finish_pf(fx, st)
    enddo
  enddo
end subroutine test_internal_tilt

!> The tidal and self-attraction and loading forcing of a flat sea surface with equal layers.  The geopotential
!! anomaly e of the tides, from the tidal forcing routine, adds the acceleration g*de/dx to every layer if its gradient
!! is added directly (BOUSSINESQ_SAL_TIDES, or the non-Boussinesq equations), and shifts all of the interfaces down
!! by e otherwise, which adds (rho_k/Rho0)*g*de/dx to a Boussinesq layer of density rho_k.  Every answer date, and
!! tides with and without self-attraction and loading, give the same acceleration.
subroutine test_tides(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The test fixture
  type(pf_state), target :: st ! The state
  type(scn_type) :: sc ! The scenario
  real, allocatable :: e_eq(:,:), e_sal(:,:) ! The equilibrium tide and the tidal SAL of the tidal forcing [Z ~> m]
  real :: a(-1:7,5), expect(0:4,5), scale ! The accelerations, the expected values [m s-2] and the scale of the tide
  real :: rho(5) ! The layer densities [kg m-3]
  integer, parameter :: dates(4) = [20230630, 20240101, 20250131, 20251231] ! The answer dates
  integer :: n, bq, sal, s, k
  character(len=80) :: label

  do n=1,4 ; do bq=0,1 ; do sal=0,1
    label = "date "//trim(to_string(dates(n)))//", gradient form "//to_string(bq)//", SAL "//to_string(sal)
    call init_pf(fx, st, "pf_ext_tides", [ character(len=60) :: 'TIDES = True', 'TIDE_M2 = True', 'TIDE_K1 = True', &
                 'TIDES_ANSWER_DATE = '//trim(to_string(dates(n))), &
                 merge('BOUSSINESQ_SAL_TIDES = True ', 'BOUSSINESQ_SAL_TIDES = False', bq == 1), &
                 merge('CALCULATE_SAL = True ', 'CALCULATE_SAL = False', sal == 1), &
                 'SAL_SCALAR_APPROX = True', 'SAL_SCALAR_VALUE = 0.1' ], use_sal=(sal == 1), use_tides=.true.)
    ! BOUSSINESQ_SAL_TIDES only applies to the Boussinesq equations and to answer dates after 20250131.  With earlier
    ! dates the code both shifts the interfaces by the tide and adds its gradient, so the cases are skipped.
    if ((bq == 1) .and. ((.not.fx%GV%Boussinesq) .or. (dates(n) <= 20250131))) then
      call finish_pf(fx, st)
      cycle
    endif
    allocate(e_eq(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), e_sal(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed))
    call calc_tidal_forcing(fx%Time, e_eq, e_sal, fx%G, fx%US, st%tides)
    do k=1,5 ; rho(k) = fx%GV%Rlay(k) / fx%GV%Rho0 ; enddo
    do k=1,5 ; do s=0,4
      expect(s,k) = g_mks(fx) * (e_eq(fx%G%isc+s+1,fx%G%jsc) - e_eq(fx%G%isc+s,fx%G%jsc)) * fx%US%Z_to_m / dx_mks(fx)
      if (fx%GV%Boussinesq .and. (bq == 0)) expect(s,k) = expect(s,k) * rho(k)
    enddo ; enddo
    scale = maxval(abs(expect))
    call check(error, scale > 1.0e-10, more="the tide has a gradient, "//trim(label))
    call run_pf(fx, st)
    a = u_faces(fx, st)
    if (scale > 0.0) &
      call check_real(error, maxval(abs(a(0:4,:) - expect)) / scale, 0.0, thr=1.0e-7, &
                      more="acceleration of the tide of a flat surface, "//trim(label))
    call check_real(error, maxval(abs(st%eta(fx%G%isc:fx%G%iec,fx%G%jsc) - st%eta(fx%G%isc,fx%G%jsc))) / &
                    abs(st%eta(fx%G%isc,fx%G%jsc)), 0.0, thr=1.0e-10, &
                    more="the surface height of a flat surface with tides is uniform, "//trim(label))
    deallocate(e_eq, e_sal)
    call finish_pf(fx, st)
  enddo ; enddo ; enddo
end subroutine test_tides

!> Write a file of a uniform reference bottom pressure for the self-attraction and loading, which SAL_init reads
!! from the file that this writes.  The fixture must be open, so this opens and closes a test.  (Setting
!! SAL_REF_PBOT_CONFIG to "init"
!! calls find_col_mass without its optional p_surf argument, and tests that argument with associated() in the
!! same condition as present(), which is invalid when it is absent.)
subroutine write_pbot(fx)
  type(test_fixture_type), intent(inout) :: fx !< The test fixture, which this opens and closes
  ! Local variables
  type(MOM_infra_file) :: IO_handle ! The file
  type(vardesc) :: vars(1) ! The variable description
  type(MOM_field) :: fields(1) ! The field
  real, allocatable :: pbot(:,:) ! The reference bottom pressure [R L2 T-2 ~> Pa]

  call test_fixture_init(fx, "pf_ext_pbot_file", [ character(len=60) :: 'DEBUG = False' ])
  allocate(pbot(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=1.0e6*fx%US%Pa_to_RL2_T2)
  vars(1) = var_desc("pbot", units="Pa", longname="Reference bottom pressure", hor_grid='h', z_grid='1', t_grid='1')
  call create_MOM_file(IO_handle, "pf_ext_pbot.nc", vars, 1, fields, G=fx%G)
  call MOM_write_field(IO_handle, fields(1), fx%G%Domain, pbot, unscale=fx%US%RL2_T2_to_Pa)
  call IO_handle%close()
  deallocate(pbot)
  call test_fixture_end(fx)
end subroutine write_pbot

!> Self-attraction and loading found from the bottom pressure anomaly instead of the sea surface height, with the
!! scalar approximation, is the scalar times the bottom pressure anomaly divided by (RHO_OCEAN_SAL*g).  The
!! reference bottom pressure is uniform, so with a top layer that thickens by dm to the east the bottom pressure
!! rises by g*rho_1*dm in the Boussinesq equations and by g*dm otherwise, so the geopotential of the SAL changes by
!! s*(rho_1/Rho0)*dm or s*dm/Rho0, and adds g/dx times this to the force of the non-Boussinesq layers and
!! (rho_k/Rho0) times this to the layers of the Boussinesq equations.
subroutine test_sal_bpa(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(pf_state), target :: st ! The state
  type(scn_type) :: sc ! The scenario
  real :: a(5), a_u(-1:7,5), dm, de, s_sal ! The expected accelerations [m s-2], the change in thickness of the top
                           ! layer [m or kg m-2], the change in the SAL height [m] and the SAL scalar [nondim]
  real :: rho(5) ! The layer densities [kg m-3]
  integer :: k, n

  s_sal = 0.1
  do n=1,1
    ! The reference bottom pressure is read from a file, which this writes after removing any file of an earlier run.
    call remove_file("pf_ext_pbot.nc")
    call write_pbot(fx)
    call init_pf(fx, st, "pf_ext_bpa", [ character(len=60) :: 'CALCULATE_SAL = True', 'SAL_SCALAR_APPROX = True', &
                 'SAL_SCALAR_VALUE = 0.1', 'SAL_USE_BPA = True', 'REF_PBOT_FILE = pf_ext_pbot.nc', &
                 'TIDES_ANSWER_DATE = 20251231' ], use_sal=.true.)
    sc%dh1 = 0.01
    call apply_scn(fx, st, sc, 1, .false.)
    dm = sc%dh1 * layer_mks(fx)
    do k=1,5 ; rho(k) = fx%GV%Rlay(k) * fx%US%R_to_kg_m3 ; enddo
    if (fx%GV%Boussinesq) then
      de = s_sal * rho(1) * dm / (fx%GV%Rho0*fx%US%R_to_kg_m3)
      a(:) = -(rho(1) / (fx%GV%Rho0*fx%US%R_to_kg_m3)) * g_mks(fx) * dm / dx_mks(fx) + &
             (rho(:) / (fx%GV%Rho0*fx%US%R_to_kg_m3)) * g_mks(fx) * de / dx_mks(fx)
    else
      de = s_sal * dm / (fx%GV%Rho0*fx%US%R_to_kg_m3)
      a(:) = -(g_mks(fx) * dm / dx_mks(fx)) / rho(:) + g_mks(fx) * de / dx_mks(fx)
    endif
    call run_pf(fx, st)
    a_u = u_faces(fx, st)
    do k=1,5
      call check_real(error, maxval(abs(a_u(0:4,k) - a(k))) / abs(a(1)), 0.0, thr=1.0e-7, &
                      more="acceleration with SAL from the bottom pressure, layer "//to_string(k))
    enddo
    call finish_pf(fx, st)
  enddo
  call remove_file("pf_ext_pbot.nc")
end subroutine test_sal_bpa

!> The Stanley parameterization adds the effect of the subgrid temperature variance varT, in the second derivative of
!! the density with temperature, to the density in the integrals with a reconstruction in the vertical.  With a
!! variance of zero it makes no difference, and with a linear equation of state, which has no curvature, the
!! variance makes no difference, but with a nonlinear equation of state it does.
subroutine test_stanley(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(pf_state), target :: st ! The state
  type(scn_type) :: sc ! The scenario
  type(opt_type) :: o ! The options
  real :: a_ref(-1:7,5), a_var(-1:7,5), a_var1(-1:7,5), scale ! The accelerations without the variance and with it,
                           ! with the first of the variances, and the largest acceleration [m s-2]
  integer :: n, m
  logical :: bous

  o = get_opt(1) ; o%recon = 1
  sc%dT_s = 0.3 ; sc%dS_s = 0.2 ; sc%dT_k = -0.6 ; sc%dS_k = 0.1 ; sc%dh1 = 0.05
  do m=1,2 ; do n=1,4
    ! Case 1: no Stanley correction, 2: Stanley with zero variance, 3: Stanley with variance of 0.5 degC2, and
    ! 4: Stanley with twice that variance
    if (m == 1) then
      call open_opt(fx, st, "pf_ext_stanley", o, [ character(len=60) :: wright_lines, &
                    'STOCH_EOS = True', merge('USE_STANLEY_PGF = False', 'USE_STANLEY_PGF = True ', n==1)], .false.)
    else
      call open_opt(fx, st, "pf_ext_stanley", o, [ character(len=60) :: linear_lines, &
                    'STOCH_EOS = True', merge('USE_STANLEY_PGF = False', 'USE_STANLEY_PGF = True ', n==1)], .false.)
    endif
    bous = fx%GV%Boussinesq
    if (.not.bous) then
      ! The Stanley parameterization is not implemented in the non-Boussinesq equations, where it is a fatal error.
      call finish_pf(fx, st)
      cycle
    endif
    allocate(st%tv%varT(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,fx%GV%ke), source=0.0)
    if (n == 3) st%tv%varT(:,:,:) = 0.5 * fx%US%degC_to_C**2
    if (n == 4) st%tv%varT(:,:,:) = 1.0 * fx%US%degC_to_C**2
    call apply_scn(fx, st, sc, 1, .false.) ; call run_pf(fx, st)
    if (n == 1) then
      a_ref = u_faces(fx, st)
    else
      a_var = u_faces(fx, st)
      scale = maxval(abs(a_ref))
      if ((m == 1) .and. (n >= 3)) then
        call check(error, maxval(abs(a_var - a_ref)) > 1.0e-6*scale, &
                   more="the temperature variance changes the force with a nonlinear equation of state")
        if (n == 3) a_var1 = a_var
        ! The correction adds 0.5*varT*d2rho/dT2 to the density, and the integrals of the density are linear, so
        ! twice the variance gives twice the change of the force, to within the small nonlinearity of the force in
        ! the variance (the observed departure is 2e-8 of the change, and the tolerance is 1e-6 of it).
        if (n == 4) call check_real(error, maxval(abs((a_var - a_ref) - 2.0*(a_var1 - a_ref))) / &
                                    maxval(abs(a_var - a_ref)), 0.0, thr=1.0e-6, &
                                    more="the change of the force by the variance is linear in the variance")
      else
        call check_real(error, maxval(abs(a_var - a_ref)) / scale, 0.0, thr=1.0e-9, &
                        more="the Stanley correction makes no difference, equation of state "//to_string(m)// &
                             ", case "//to_string(n))
      endif
    endif
    deallocate(st%tv%varT)
    st%tv%varT => NULL()
    call finish_pf(fx, st)
  enddo ; enddo
end subroutine test_stanley

!> A reduced gravity at the top interface with an equation of state and an atmospheric pressure, which changes the
!! acceleration in the layers by the extra Montgomery potential of the surface.  With uniform layers and a tilt of
!! dm in the top layer, an atmospheric pressure of dp and no pressure dependence of the density, the extra
!! acceleration is -(GFS-1) times the surface acceleration, so the Boussinesq equations give
!! -GFS*(rho/Rho0)*g*dm/dx - dp/(Rho0*dx) and the other equations give -(alpha_k + (GFS-1)*alpha_1) times
!! (dp + g*dm)/dx.
subroutine test_gfs_eos(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(pf_state), target :: st ! The state
  type(scn_type) :: sc ! The scenario
  real :: a(5), a_u(-1:7,5), dm, dp, gfs ! The expected accelerations [m s-2], the change in the thickness of the top
                           ! layer [m or kg m-2], the change in the atmospheric pressure [Pa] and GFS [nondim]
  real :: rho(5) ! The layer densities [kg m-3]
  integer :: k, n

  gfs = 0.5
  do n=1,2
    call init_pf(fx, st, "pf_ext_gfs", [ character(len=60) :: linear_lines ], gfs=gfs)
    call set_eos_state(fx, st, 0.0, 0.4)
    sc%dh1 = 0.01 ; sc%dS_k = 0.4
    dp = 0.0
    if (n == 2) then
      allocate(st%p_atm(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed))
      dp = 2.0e4 ; sc%dp = dp
    endif
    call apply_scn(fx, st, sc, 1, .false.)
    dm = sc%dh1 * layer_mks(fx)
    do k=1,5 ; rho(k) = rho_eos(S_ref_ppt + sc%dS_k*real(k-1)) ; enddo
    if (fx%GV%Boussinesq) then
      a(:) = -gfs * (rho(1) / (fx%GV%Rho0*fx%US%R_to_kg_m3)) * g_mks(fx) * dm / dx_mks(fx) - &
             dp / ((fx%GV%Rho0*fx%US%R_to_kg_m3) * dx_mks(fx))
    else
      a(:) = -(1.0/rho(:) + (gfs-1.0)/rho(1)) * (dp + g_mks(fx)*dm) / dx_mks(fx)
    endif
    call run_pf(fx, st)
    a_u = u_faces(fx, st)
    do k=1,5
      call check_real(error, maxval(abs(a_u(0:4,k) - a(k))) / abs(a(1)), 0.0, thr=1.0e-7, &
                      more="acceleration with a reduced gravity, an equation of state and atmospheric pressure "// &
                           to_string(n-1)//", layer "//to_string(k))
    enddo
    call finish_pf(fx, st)
  enddo
end subroutine test_gfs_eos

!> Writing the debugging checksums does not change the accelerations, in the cases with corrections of the integrals
!! with and without a vertical reconstruction.
subroutine test_debug(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(pf_state), target :: st ! The state
  type(scn_type) :: sc ! The scenario
  type(opt_type) :: o ! The options
  real :: a_ref(-1:7,5) ! The accelerations without debugging [m s-2]
  integer, parameter :: dbg_opts(3) = [9, 11, 4] ! The sets of options with corrections of the integrals
  integer :: n, m, q
  logical :: use_patm

  do q=1,3 ; do m=0,1
    n = dbg_opts(q)
    o = get_opt(n)
    sc = get_scn(6, use_patm)
    if (m == 1) o%lines(4) = 'DEBUG = True'
    call open_opt(fx, st, "pf_ext_debug", o, wright_lines, .true.)
    call apply_scn(fx, st, sc, 1, .false.) ; call run_pf(fx, st)
    if (m == 0) then
      a_ref = u_faces(fx, st)
    else
      call check_real(error, maxval(abs(u_faces(fx, st) - a_ref)) / maxval(abs(a_ref)), 0.0, thr=1.0e-12, &
                      more="debugging output does not change the force, options "//to_string(n/10)// &
                          to_string(mod(n,10)))
    endif
    call finish_pf(fx, st)
  enddo ; enddo
end subroutine test_debug

end module MOM_PressureForce_ext_tests
