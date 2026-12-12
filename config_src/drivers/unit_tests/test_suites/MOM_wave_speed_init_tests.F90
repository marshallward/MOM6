! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the baroclinic wave speed calculations in wave_speed and wave_speeds on the model grid of the
!! test fixture, with a linear equation of state or with layer target densities.
!!
!! The columns are built so that the eigenvalue problem has an analytic solution.  A column with two
!! distinct water masses has c^2 = g' h1 h2 / (h1 + h2) for its first mode, and a column of uniform
!! layers with a uniform stratification has the eigenvalues of a discrete second-difference operator,
!! c_n^2 = g' h / (2 (1 - cos(n pi / kc))) for kc layers, with mode structures w_n(K) = sin(n pi (K-1) / kc)
!! when they are normalized as in wave_speeds.  The inputs are set in MKS units and converted with the unit
!! scaling and the vertical grid of the fixture, and the results are compared in MKS units, so that running
!! the suite with dimensional rescaling tests dimensional consistency.
module MOM_wave_speed_init_tests

use MOM_EOS, only : EOS_type, EOS_init
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, check_real_array
use MOM_variables, only : thermo_var_ptrs
use MOM_wave_speed, only : wave_speed, wave_speeds, wave_speed_init, wave_speed_set_param, wave_speed_CS
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

!> The thermodynamic state and layer thicknesses for a test
type :: wave_state
  type(EOS_type) :: EOS                    !< The equation of state
  type(thermo_var_ptrs) :: tv              !< The thermodynamic state
  real, allocatable :: T(:,:,:)            !< Temperature [C ~> degC]
  real, allocatable :: S(:,:,:)            !< Salinity [S ~> ppt]
  real, allocatable :: h(:,:,:)            !< Layer thicknesses [H ~> m or kg m-2]
end type wave_state

character(len=60), parameter :: eos_lines(4) = [ character(len=60) :: 'EQN_OF_STATE = "LINEAR"', &
    'RHO_T0_S0 = 1000.', 'DRHO_DT = -0.2', 'DRHO_DS = 0.8' ] !< The parameters of the linear equation of
                       !! state, in which the density of a layer is 1000 - 0.2 T + 0.8 S [kg m-3]
real, parameter :: drho_dT = 0.2 !< The magnitude of the change in density with temperature [kg m-3 degC-1]
real, parameter :: drho_dS = 0.8 !< The change in density with salinity [kg m-3 ppt-1]
real, parameter :: pi = 4.0 * atan(1.0) !< The ratio of the circumference of a circle to its diameter [nondim]

contains

!> Collect the tests of the wave speed calculations
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("two-layer first mode speed has the closed form", test_two_layer), &
    new_unittest("wave_speeds two-layer column has analytic structures", test_two_layer_structure), &
    new_unittest("unstratified and convective columns have no wave speed", test_unstratified), &
    new_unittest("min_speed floors the first mode speed", test_min_speed), &
    new_unittest("uniform stratification gives the discrete cosine eigenvalues", test_uniform_modes), &
    new_unittest("uniform stratification mode structures and integrals", test_uniform_structure), &
    new_unittest("wave_speeds bug flags and mode threshold", test_wave_speeds_flags), &
    new_unittest("equivalent barotropic mode in uniform stratification", test_ebt_uniform), &
    new_unittest("equivalent barotropic mode with monotonic N2", test_ebt_mono_N2), &
    new_unittest("land points and halo regions", test_land_and_halo), &
    new_unittest("layer densities without an equation of state", test_layer_density), &
    new_unittest("convective and massless layers are merged", test_merging), &
    new_unittest("wave_speed agrees with wave_speeds in a general column", test_general_column), &
    new_unittest("backtracking merges of layers in the column", test_backtrack_merging), &
    new_unittest("wave_speeds with layer densities and a halo", test_wave_speeds_density), &
    new_unittest("wave_speeds in columns with merged layers", test_merged_modes) ]
end subroutine collect_tests

!> Allocate the thermodynamic state of a test and set up its equation of state
subroutine init_state(fx, st, use_EOS)
  type(test_fixture_type),    intent(inout) :: fx     !< The model setup, with the parameters of the test
  type(wave_state), target,   intent(inout) :: st     !< The state to set up
  logical,                    intent(in)    :: use_EOS !< If true, point the thermodynamics at an equation
                                                      !! of state
  integer :: isd, ied, jsd, jed, nz

  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed ; nz = fx%GV%ke
  allocate(st%T(isd:ied,jsd:jed,nz), source=0.0)
  allocate(st%S(isd:ied,jsd:jed,nz), source=0.0)
  allocate(st%h(isd:ied,jsd:jed,nz), source=0.0)
  if (use_EOS) then
    call EOS_init(fx%PF, st%EOS, fx%US)
    st%tv%eqn_of_state => st%EOS
    st%tv%T => st%T ; st%tv%S => st%S
  endif
end subroutine init_state

!> Set every column to the same layer thicknesses, temperatures and salinities, given in MKS units
subroutine set_column(fx, st, dz, Tk, Sk)
  type(test_fixture_type),    intent(in)    :: fx    !< The model setup
  type(wave_state),           intent(inout) :: st    !< The state to set
  real,                       intent(in)    :: dz(:) !< The layer thicknesses [m]
  real,                       intent(in)    :: Tk(:) !< The layer temperatures [degC]
  real, optional,             intent(in)    :: Sk(:) !< The layer salinities [ppt]
  integer :: k

  do k=1,fx%GV%ke
    st%h(:,:,k) = dz(k) * fx%GV%m_to_H
    st%T(:,:,k) = Tk(k) * fx%US%degC_to_C
    st%S(:,:,k) = 0.0
    if (present(Sk)) st%S(:,:,k) = Sk(k) * fx%US%ppt_to_S
  enddo
end subroutine set_column

!> The reduced gravity across an interface with a given density difference, in MKS units [m s-2]
real function gprime_mks(fx, drho)
  type(test_fixture_type), intent(in) :: fx   !< The model setup
  real,                    intent(in) :: drho !< The density difference across the interface [kg m-3]

  gprime_mks = ((fx%GV%g_Earth_Z_T2 * (fx%US%Z_to_m * fx%US%s_to_T**2)) * drho) / (fx%GV%Rho0 * fx%US%R_to_kg_m3)
end function gprime_mks

!> The squared first mode speed of a column with two layers of thicknesses h1 and h2 and a reduced gravity
!! gp between them, [m2 s-2]
real function c2_two_layer(gp, h1, h2)
  real, intent(in) :: gp !< The reduced gravity across the interface [m s-2]
  real, intent(in) :: h1 !< The thickness of the upper layer [m]
  real, intent(in) :: h2 !< The thickness of the lower layer [m]

  c2_two_layer = (gp * h1 * h2) / (h1 + h2)
end function c2_two_layer

!> Check that the speeds in all ocean points of the grid match an expected speed that depends on the column
subroutine check_speeds(error, fx, cg, ref, more, rel)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  type(test_fixture_type), intent(in) :: fx   !< The model setup
  real,                    intent(in) :: cg(fx%G%isd:,fx%G%jsd:) !< The wave speeds [L T-1 ~> m s-1]
  real,                    intent(in) :: ref(fx%G%isd:,fx%G%jsd:) !< The expected speeds [m s-1]
  character(len=*),        intent(in) :: more !< A description of the case
  real,                    intent(in) :: rel  !< The relative tolerance [nondim]
  integer :: i, j

  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real(error, cg(i,j) * fx%US%L_T_to_m_s, ref(i,j), thr=rel, rel=.true., &
                    more=more//": speed at i="//ichar_str(i-fx%G%isc+1)//" j="//ichar_str(j-fx%G%jsc+1))
  enddo ; enddo
end subroutine check_speeds

!> The text of a small integer
function ichar_str(n) result(s)
  integer, intent(in) :: n !< The integer
  character(len=:), allocatable :: s !< Its text
  character(len=12) :: buf

  write(buf, '(i0)') n
  s = trim(buf)
end function ichar_str

!> Check the first mode speed of columns with two water masses against c^2 = g' h1 h2 / (h1 + h2)
subroutine test_two_layer(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(wave_state), target :: st
  type(wave_speed_CS) :: CS
  real, allocatable :: cg(:,:), ref(:,:)
  real :: dzs(5, 3)   ! Layer thicknesses of the three cases [m]
  integer :: nup(3)   ! The number of layers in the upper water mass of each case
  real :: dT(3)       ! The temperature difference between the water masses of each case [degC]
  real :: Tk(5)       ! The layer temperatures [degC]
  real :: gp, h1, h2  ! The reduced gravity [m s-2] and the thicknesses of the water masses [m]
  integer :: ic, i, j, k, ib
  logical :: better

  call test_fixture_init(fx, "wave_two_layer", eos_lines)
  call init_state(fx, st, .true.)
  allocate(cg(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), ref(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
  dzs(:,1) = [50., 150., 100., 100., 100.] ; nup(1) = 2 ; dT(1) = 4.0   ! Water masses of 200 and 300 m
  dzs(:,2) = [50., 150., 100., 100., 100.] ; nup(2) = 1 ; dT(2) = 1.0    ! 50 and 450 m
  dzs(:,3) = [100., 100., 100., 100., 100.] ; nup(3) = 4 ; dT(3) = 9.0  ! 400 and 100 m

  do ib=1,2
    better = (ib == 2)
    call wave_speed_init(CS, fx%GV, better_speed_est=better)
    do ic=1,3
      Tk(:) = 0.0 ; Tk(1:nup(ic)) = dT(ic)
      call set_column(fx, st, dzs(:,ic), Tk)
      ! Make the temperature difference depend on the position so that each column is solved separately
      do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
        st%T(i,j,1:nup(ic)) = dT(ic) * (1.0 + 0.25*real(i-fx%G%isc)) * fx%US%degC_to_C
        h1 = sum(dzs(1:nup(ic),ic)) ; h2 = sum(dzs(nup(ic)+1:5,ic))
        gp = gprime_mks(fx, drho_dT * dT(ic) * (1.0 + 0.25*real(i-fx%G%isc)))
        ref(i,j) = sqrt(c2_two_layer(gp, h1, h2))
      enddo ; enddo
      call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS)
      call check_speeds(error, fx, cg, ref, "case "//ichar_str(ic)//" better_est="//merge("T", "F", better), &
                        rel=1.0e-9)
    enddo
  enddo
  call test_fixture_end(fx)
end subroutine test_two_layer

!> Check the mode structures and integrals that wave_speeds returns for a column with two water masses, for
!! which the first mode has w = z / h1 above the interface and (H - z) / h2 below it.
subroutine test_two_layer_structure(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(wave_state), target :: st
  type(wave_speed_CS) :: CS
  real, allocatable :: w(:,:,:,:), u(:,:,:,:), cn(:,:,:), umax(:,:,:), ubot(:,:,:), Nb(:,:)
  real, allocatable :: iw2(:,:,:), iU2(:,:,:), iN2w2(:,:,:)
  real, parameter :: dz(5) = [100., 100., 100., 100., 100.] ! Layer thicknesses [m]
  real :: Tk(5)       ! The layer temperatures [degC]
  real :: gp, h1, h2, H  ! The reduced gravity [m s-2], the water mass thicknesses and total depth [m]
  real :: wref(6), uref(5) ! Expected vertical velocity [nondim] and its derivative [m-1] profiles
  real :: z           ! The depth of an interface [m]
  integer :: k, is, js, nmodes

  call test_fixture_init(fx, "wave_two_layer_struct", eos_lines)
  call init_state(fx, st, .true.)
  is = fx%G%isc ; js = fx%G%jsc ; nmodes = 3
  call wave_speed_init(CS, fx%GV, c1_thresh=0.0)
  Tk = [5., 5., 5., 0., 0.]
  call set_column(fx, st, dz, Tk)
  call alloc_outputs(fx, nmodes, w, u, cn, umax, ubot, Nb, iw2, iU2, iN2w2)
  call wave_speeds(st%h, st%tv, fx%G, fx%GV, fx%US, nmodes, cn, CS, w, u, umax, ubot, Nb, iw2, iU2, iN2w2)

  h1 = 300.0 ; h2 = 200.0 ; H = 500.0
  gp = gprime_mks(fx, drho_dT * 5.0)
  call check_real(error, cn(is,js,1) * fx%US%L_T_to_m_s, sqrt(c2_two_layer(gp, h1, h2)), thr=1e-9, rel=.true., &
                  more="mode 1 speed of two water masses")
  call check_real(error, cn(is,js,2) * fx%US%L_T_to_m_s, 0.0, thr=0.0, more="no second mode in two layers")
  call check_real(error, cn(is,js,3) * fx%US%L_T_to_m_s, 0.0, thr=0.0, more="no third mode in two layers")
  do k=1,6
    z = 100.0 * real(k-1)
    wref(k) = merge(z / h1, (H - z) / h2, z <= h1)
  enddo
  call check_real_array(error, w(is,js,:,1), wref, thr=1e-9, &
                        more="w profile of the first mode is piecewise linear")
  uref(:) = [(merge(-1.0 / h1, 1.0 / h2, k <= 3), k=1,5)]
  call check_real_array(error, u(is,js,:,1) * fx%US%m_to_Z, uref, thr=1e-12, &
                        more="u profile is minus dw/dz")
  call check_real(error, ubot(is,js,1) * fx%US%m_to_Z, 1.0 / h2, thr=1e-9, rel=.true., more="bottom u value")
  call check_real(error, umax(is,js,1) * fx%US%m_to_Z, 1.0 / h2, thr=1e-9, rel=.true., &
                  more="maximum of u is in the thinner water mass")
  call check_real(error, iw2(is,js,1) * fx%GV%H_to_m, 0.5 * H, thr=1e-9, rel=.true., &
                  more="w^2 is normalized to half the depth")
  call check_real(error, iU2(is,js,1) * (fx%GV%H_to_m * fx%US%m_to_Z**2), (1.0 / h1) + (1.0 / h2), thr=1e-9, &
                  rel=.true., more="integral of u^2")
  call check_real(error, Nb(is,js) * fx%US%s_to_T, sqrt((2.0 * gp) / H), thr=1e-9, rel=.true., &
                  more="buoyancy frequency from g' / mean thickness")
  call check_real(error, iN2w2(is,js,1) * (fx%GV%H_to_m * fx%US%s_to_T**2), gp, thr=1e-9, rel=.true., &
                  more="integral of N^2 w^2 is N^2 H / 2 = g'")
  call test_fixture_end(fx)
end subroutine test_two_layer_structure

!> Allocate the output arrays of wave_speeds
subroutine alloc_outputs(fx, nmodes, w, u, cn, umax, ubot, Nb, iw2, iU2, iN2w2)
  type(test_fixture_type),  intent(in) :: fx !< The model setup
  integer,                  intent(in) :: nmodes !< The number of modes
  real, allocatable, intent(out) :: w(:,:,:,:)   !< Vertical velocity profiles [nondim]
  real, allocatable, intent(out) :: u(:,:,:,:)   !< Horizontal velocity profiles [Z-1 ~> m-1]
  real, allocatable, intent(out) :: cn(:,:,:)    !< Wave speeds [L T-1 ~> m s-1]
  real, allocatable, intent(out) :: umax(:,:,:)  !< Maximum of u [Z-1 ~> m-1]
  real, allocatable, intent(out) :: ubot(:,:,:)  !< Bottom value of u [Z-1 ~> m-1]
  real, allocatable, intent(out) :: Nb(:,:)      !< Bottom buoyancy frequency [T-1 ~> s-1]
  real, allocatable, intent(out) :: iw2(:,:,:)   !< Integral of w^2 [H ~> m or kg m-2]
  real, allocatable, intent(out) :: iU2(:,:,:)   !< Integral of u^2 [H Z-2 ~> m-1 or kg m-4]
  real, allocatable, intent(out) :: iN2w2(:,:,:) !< Integral of N^2 w^2 [H T-2 ~> m s-2 or kg m-2 s-2]
  integer :: isd, ied, jsd, jed, nz

  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed ; nz = fx%GV%ke
  allocate(w(isd:ied,jsd:jed,nz+1,nmodes), u(isd:ied,jsd:jed,nz,nmodes))
  allocate(cn(isd:ied,jsd:jed,nmodes), umax(isd:ied,jsd:jed,nmodes), ubot(isd:ied,jsd:jed,nmodes))
  allocate(Nb(isd:ied,jsd:jed), iw2(isd:ied,jsd:jed,nmodes), iU2(isd:ied,jsd:jed,nmodes))
  allocate(iN2w2(isd:ied,jsd:jed,nmodes))
end subroutine alloc_outputs

!> Check that columns without stable stratification have zero wave speed and mode structure
subroutine test_unstratified(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(wave_state), target :: st
  type(wave_speed_CS) :: CS
  real, allocatable :: cg(:,:), ms(:,:,:)
  real, parameter :: dz(5) = [100., 100., 100., 100., 100.] ! Layer thicknesses [m]
  integer :: is, js

  call test_fixture_init(fx, "wave_unstratified", eos_lines)
  call init_state(fx, st, .true.)
  is = fx%G%isc ; js = fx%G%jsc
  allocate(cg(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), ms(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke))
  call wave_speed_init(CS, fx%GV, use_ebt_mode=.true.)

  call set_column(fx, st, dz, [3., 3., 3., 3., 3.])
  cg(:,:) = -1.0 ; ms(:,:,:) = -1.0
  call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS, modal_structure=ms)
  call check_real(error, cg(is,js), 0.0, thr=0.0, more="uniform temperature gives zero speed")
  call check_real_array(error, ms(is,js,:), [0., 0., 0., 0., 0.], thr=0.0, more="and zero modal structure")

  call set_column(fx, st, dz, [0., 1., 2., 3., 4.])  ! Warmer (lighter) water below colder water
  call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS, modal_structure=ms)
  call check_real(error, cg(is,js), 0.0, thr=0.0, more="statically unstable column gives zero speed")
  call check_real_array(error, ms(is,js,:), [0., 0., 0., 0., 0.], thr=0.0, &
                        more="statically unstable column gives zero modal structure")
  call test_fixture_end(fx)
end subroutine test_unstratified

!> Check that min_speed sets a floor below which the first mode speed is returned as zero
subroutine test_min_speed(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(wave_state), target :: st
  type(wave_speed_CS) :: CS
  real, allocatable :: cg(:,:)
  real, parameter :: dz(5) = [100., 100., 100., 100., 100.] ! Layer thicknesses [m]
  real :: gp, est ! The reduced gravity [m s-2] and the initial estimate of the squared speed [m2 s-2]
  integer :: is, js

  call test_fixture_init(fx, "wave_min_speed", eos_lines)
  call init_state(fx, st, .true.)
  is = fx%G%isc ; js = fx%G%jsc
  allocate(cg(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
  call set_column(fx, st, dz, [2., 2., 0., 0., 0.])
  gp = gprime_mks(fx, drho_dT * 2.0)
  ! The initial estimate of c^2 sums g' times the mean of the thicknesses of the layers on either side of
  ! each interface, which is g' * 100 m here as only one of the layers' interfaces has a density difference
  est = 100.0 * gp

  call wave_speed_init(CS, fx%GV, min_speed=0.99*sqrt(est) * fx%US%m_s_to_L_T)
  call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS)
  call check_real(error, cg(is,js) * fx%US%L_T_to_m_s, sqrt(c2_two_layer(gp, 200., 300.)), thr=1e-9, rel=.true., &
                  more="speed above the floor is returned")
  call wave_speed_set_param(CS, min_speed=1.01*sqrt(est) * fx%US%m_s_to_L_T)
  call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS)
  call check_real(error, cg(is,js), 0.0, thr=0.0, more="speed whose estimate is below the floor is zero")
  call test_fixture_end(fx)
end subroutine test_min_speed

!> Set a column of 5 equal layers with a uniform temperature difference between layers, in MKS units
subroutine set_uniform_N(fx, st, dz, dT)
  type(test_fixture_type), intent(in)    :: fx !< The model setup
  type(wave_state),        intent(inout) :: st !< The state to set
  real,                    intent(in)    :: dz !< The layer thickness [m]
  real,                    intent(in)    :: dT !< The temperature decrease from each layer to the next [degC]
  real :: Tk(5), dzk(5)
  integer :: k

  do k=1,5 ; Tk(k) = dT * real(5-k) ; dzk(k) = dz ; enddo
  call set_column(fx, st, dzk, Tk)
end subroutine set_uniform_N

!> Check the first four mode speeds of a uniformly stratified column against the discrete eigenvalues
subroutine test_uniform_modes(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(wave_state), target :: st
  type(wave_speed_CS) :: CS
  real, allocatable :: w(:,:,:,:), u(:,:,:,:), cn(:,:,:), umax(:,:,:), ubot(:,:,:), Nb(:,:)
  real, allocatable :: iw2(:,:,:), iU2(:,:,:), iN2w2(:,:,:), cg(:,:)
  real :: gp, dz, cref, cprev ! Reduced gravity [m s-2], layer thickness [m], reference and previous speeds [m s-1]
  integer :: n, is, js, ib
  logical :: better

  call test_fixture_init(fx, "wave_uniform_modes", eos_lines)
  call init_state(fx, st, .true.)
  is = fx%G%isc ; js = fx%G%jsc
  allocate(cg(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
  call alloc_outputs(fx, 4, w, u, cn, umax, ubot, Nb, iw2, iU2, iN2w2)
  dz = 80.0
  call set_uniform_N(fx, st, dz, 1.5)
  gp = gprime_mks(fx, drho_dT * 1.5)
  do ib=1,2
    better = (ib == 2)
    call wave_speed_init(CS, fx%GV, c1_thresh=0.0, better_speed_est=better)
    call wave_speeds(st%h, st%tv, fx%G, fx%GV, fx%US, 4, cn, CS, w, u, umax, ubot, Nb, iw2, iU2, iN2w2)
    cprev = huge(1.0)
    do n=1,4
      cref = sqrt((gp * dz) / (2.0 * (1.0 - cos(real(n) * pi / 5.0))))
      ! The eigenvalues are found to a fractional tolerance of 1e-3 of lam_1, so c_n is good to 5e-4
      call check_real(error, cn(is,js,n) * fx%US%L_T_to_m_s, cref, thr=1.0e-3, rel=.true., &
                      more="mode "//ichar_str(n)//" speed, better_est="//merge("T", "F", better))
      call check(error, cn(is,js,n) * fx%US%L_T_to_m_s < cprev, more="mode "//ichar_str(n)//" is slower")
      cprev = cn(is,js,n) * fx%US%L_T_to_m_s
    enddo
    ! The first mode approaches N H / pi as the number of layers increases, from above
    call check_real(error, cn(is,js,1) * fx%US%L_T_to_m_s, sqrt(gp / dz) * 5.0 * dz / pi, thr=2.0e-2, rel=.true., &
                    more="mode 1 speed is close to the continuous N H / pi")
    call check(error, cn(is,js,1) * fx%US%L_T_to_m_s > sqrt(gp / dz) * 5.0 * dz / pi, &
               more="mode 1 speed of the discrete column exceeds N H / pi")
    call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS)
    call check_real(error, cg(is,js) * fx%US%L_T_to_m_s, cn(is,js,1) * fx%US%L_T_to_m_s, thr=1.0e-3, rel=.true., &
                    more="wave_speed gives the speed of mode 1 of wave_speeds")
  enddo
  call test_fixture_end(fx)
end subroutine test_uniform_modes

!> Check the mode structures, orthogonality and integrals of the modes of a uniformly stratified column
subroutine test_uniform_structure(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(wave_state), target :: st
  type(wave_speed_CS) :: CS
  real, allocatable :: w(:,:,:,:), u(:,:,:,:), cn(:,:,:), umax(:,:,:), ubot(:,:,:), Nb(:,:)
  real, allocatable :: iw2(:,:,:), iU2(:,:,:), iN2w2(:,:,:)
  real :: gp, dz, N2, wref(6), uref(5), dot, cmks ! Parameters and reference profiles in MKS units
  integer :: n, k, is, js

  call test_fixture_init(fx, "wave_uniform_structure", eos_lines)
  call init_state(fx, st, .true.)
  is = fx%G%isc ; js = fx%G%jsc
  call alloc_outputs(fx, 3, w, u, cn, umax, ubot, Nb, iw2, iU2, iN2w2)
  dz = 80.0
  call set_uniform_N(fx, st, dz, 1.5)
  gp = gprime_mks(fx, drho_dT * 1.5)
  N2 = gp / dz
  call wave_speed_init(CS, fx%GV, c1_thresh=0.0)
  call wave_speeds(st%h, st%tv, fx%G, fx%GV, fx%US, 3, cn, CS, w, u, umax, ubot, Nb, iw2, iU2, iN2w2)

  call check_real(error, Nb(is,js) * fx%US%s_to_T, sqrt(N2), thr=1e-9, rel=.true., more="bottom N from g' / dz")
  ! Only the structures of modes 1 and 3 are checked.  The mode structure is found by inverse iteration from
  ! a uniform first guess, which has no component of the antisymmetric mode 2 of this symmetric column, so
  ! the structure returned for mode 2 is not an eigenvector, although its speed is correct.
  do n=1,3,2
    do k=1,6 ; wref(k) = sin((real(n) * pi * real(k-1)) / 5.0) ; enddo
    call check_real_array(error, w(is,js,:,n), wref, thr=5.0e-3, more="mode "//ichar_str(n)//" w = sin(n pi z / H)")
    do k=1,5 ; uref(k) = (wref(k) - wref(k+1)) / dz ; enddo
    call check_real_array(error, u(is,js,:,n) * fx%US%m_to_Z, uref, thr=5.0e-3 / dz, &
                          more="mode "//ichar_str(n)//" u = -dw/dz")
    call check_real(error, ubot(is,js,n) * fx%US%m_to_Z, u(is,js,5,n) * fx%US%m_to_Z, thr=1e-9, rel=.true., &
                    more="mode "//ichar_str(n)//" bottom u")
    call check_real(error, umax(is,js,n) * fx%US%m_to_Z, maxval(abs(u(is,js,:,n))) * fx%US%m_to_Z, thr=1e-9, &
                    rel=.true., more="mode "//ichar_str(n)//" maximum of u")
    call check_real(error, iw2(is,js,n) * fx%GV%H_to_m, 2.5 * dz, thr=1e-9, rel=.true., &
                    more="mode "//ichar_str(n)//" integral of w^2 is H / 2")
    call check_real(error, iN2w2(is,js,n) * (fx%GV%H_to_m * fx%US%s_to_T**2), N2 * 2.5 * dz, thr=1e-9, rel=.true., &
                    more="mode "//ichar_str(n)//" integral of N^2 w^2")
    ! For eigenvectors of the discrete problem, the integral of u^2 is (integral of N^2 w^2) / c^2
    cmks = cn(is,js,n) * fx%US%L_T_to_m_s
    call check_real(error, iU2(is,js,n) * (fx%GV%H_to_m * fx%US%m_to_Z**2), &
                    (N2 * 2.5 * dz) / cmks**2, thr=5.0e-3, rel=.true., &
                    more="mode "//ichar_str(n)//" integral of u^2")
  enddo
  dot = sum(w(is,js,:,1) * w(is,js,:,3))
  call check_real(error, dot, 0.0, thr=1.0e-2, more="modes 1 and 3 are orthogonal")
  call test_fixture_end(fx)
end subroutine test_uniform_structure

!> Check the options of wave_speeds for the speed threshold, the indexing bug and the Newton bug
subroutine test_wave_speeds_flags(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(wave_state), target :: st
  type(wave_speed_CS) :: CS
  real, allocatable :: w(:,:,:,:), u(:,:,:,:), cn(:,:,:), umax(:,:,:), ubot(:,:,:), Nb(:,:)
  real, allocatable :: iw2(:,:,:), iU2(:,:,:), iN2w2(:,:,:)
  real, allocatable :: cn_ref(:), ubot_ref(:), umax_ref(:), iU2_ref(:), iw2_ref(:)
  real :: c1 ! The mode 1 speed [m s-1]
  integer :: is, js, n

  call test_fixture_init(fx, "wave_flags", eos_lines)
  call init_state(fx, st, .true.)
  is = fx%G%isc ; js = fx%G%jsc
  call alloc_outputs(fx, 3, w, u, cn, umax, ubot, Nb, iw2, iU2, iN2w2)
  call set_uniform_N(fx, st, 80.0, 1.5)

  call wave_speed_init(CS, fx%GV, c1_thresh=0.0)
  call wave_speeds(st%h, st%tv, fx%G, fx%GV, fx%US, 3, cn, CS, w, u, umax, ubot, Nb, iw2, iU2, iN2w2)
  cn_ref = cn(is,js,:) * fx%US%L_T_to_m_s ; ubot_ref = ubot(is,js,:) ; umax_ref = umax(is,js,:)
  iU2_ref = iU2(is,js,:) ; iw2_ref = iw2(is,js,:)
  c1 = cn_ref(1)

  ! With the indexing bug, the outputs for modes 2 and 3 are stored one index too low.  The maximum and bottom
  ! values are overwritten, while the integrals are accumulated, so that index 1 has the sum of modes 1 and 2
  call wave_speed_set_param(CS, wave_speeds_indexing_bug=.true.)
  call wave_speeds(st%h, st%tv, fx%G, fx%GV, fx%US, 3, cn, CS, w, u, umax, ubot, Nb, iw2, iU2, iN2w2)
  call check_real_array(error, cn(is,js,:) * fx%US%L_T_to_m_s, cn_ref, thr=1e-9, &
                        more="speeds are not changed by the indexing bug")
  call check_real(error, ubot(is,js,1), ubot_ref(2), thr=1e-9, rel=.true., more="bug: mode 2 u_struct_bot at index 1")
  call check_real(error, ubot(is,js,2), ubot_ref(3), thr=1e-9, rel=.true., more="bug: mode 3 u_struct_bot at index 2")
  call check_real(error, ubot(is,js,3), 0.0, thr=0.0, more="bug: nothing is stored at index 3")
  call check_real(error, umax(is,js,1), umax_ref(2), thr=1e-9, rel=.true., more="bug: mode 2 u_struct_max at index 1")
  call check_real(error, iU2(is,js,1), iU2_ref(1) + iU2_ref(2), thr=1e-9, rel=.true., &
                  more="bug: int_U2 at index 1 is the sum of modes 1 and 2")
  call check_real(error, iU2(is,js,2), iU2_ref(3), thr=1e-9, rel=.true., more="bug: mode 3 int_U2 at index 2")
  call check_real(error, iw2(is,js,1), iw2_ref(1) + iw2_ref(2), thr=1e-9, rel=.true., &
                  more="bug: int_w2 at index 1 is the sum of modes 1 and 2")
  call wave_speed_set_param(CS, wave_speeds_indexing_bug=.false.)

  ! The unsafeguarded Newton iteration of the legacy code still finds the roots for this smooth case
  call wave_speed_set_param(CS, wave_speeds_newton_bug=.true.)
  call wave_speeds(st%h, st%tv, fx%G, fx%GV, fx%US, 3, cn, CS, w, u, umax, ubot, Nb, iw2, iU2, iN2w2)
  do n=1,3
    call check_real(error, cn(is,js,n) * fx%US%L_T_to_m_s, cn_ref(n), thr=2.0e-3, rel=.true., &
                    more="Newton bug: mode "//ichar_str(n)//" speed")
  enddo
  call wave_speed_set_param(CS, wave_speeds_newton_bug=.false.)

  ! Higher modes are not calculated if the first mode is slower than the threshold
  call wave_speed_set_param(CS, c1_thresh=1.01 * c1 * fx%US%m_s_to_L_T)
  call wave_speeds(st%h, st%tv, fx%G, fx%GV, fx%US, 3, cn, CS, w, u, umax, ubot, Nb, iw2, iU2, iN2w2)
  call check_real(error, cn(is,js,1) * fx%US%L_T_to_m_s, c1, thr=1e-9, rel=.true., more="mode 1 with a high threshold")
  call check_real(error, cn(is,js,2), 0.0, thr=0.0, more="mode 2 is zero below the threshold")
  call check_real(error, cn(is,js,3), 0.0, thr=0.0, more="mode 3 is zero below the threshold")
  call wave_speed_set_param(CS, c1_thresh=0.99 * c1 * fx%US%m_s_to_L_T)
  call wave_speeds(st%h, st%tv, fx%G, fx%GV, fx%US, 3, cn, CS, w, u, umax, ubot, Nb, iw2, iU2, iN2w2)
  call check_real(error, cn(is,js,2) * fx%US%L_T_to_m_s, cn_ref(2), thr=1e-9, rel=.true., &
                  more="mode 2 is found above the threshold")
  call test_fixture_end(fx)
end subroutine test_wave_speeds_flags

!> Check the equivalent barotropic mode of a uniformly stratified column.  Its pressure modes have a
!! no-flux condition at the surface and a condition w_6 = -w_5 at the bottom, so that the matrix has
!! eigenvalues 2 (1 - cos(theta)) / (g' h) with theta = (2 j + 1) pi / 10, and the first mode structure is
!! cos((k - 1/2) theta) normalized by its top value.
subroutine test_ebt_uniform(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(wave_state), target :: st
  type(wave_speed_CS) :: CS
  real, allocatable :: cg(:,:), ms(:,:,:), ms18(:,:,:)
  real :: gp, dz, cref, msref(5) ! Reduced gravity [m s-2], layer thickness [m], speed [m s-1], structure [nondim]
  integer :: k, is, js, ib

  call test_fixture_init(fx, "wave_ebt_uniform", eos_lines)
  call init_state(fx, st, .true.)
  is = fx%G%isc ; js = fx%G%jsc
  allocate(cg(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
  allocate(ms(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), ms18(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke))
  dz = 80.0
  call set_uniform_N(fx, st, dz, 1.5)
  gp = gprime_mks(fx, drho_dT * 1.5)
  cref = sqrt((gp * dz) / (2.0 * (1.0 - cos(pi / 10.0))))
  do k=1,5 ; msref(k) = cos((real(k) - 0.5) * pi / 10.0) / cos(0.5 * pi / 10.0) ; enddo

  do ib=1,3
    ! The structure of each layer is the same for either remapping, as the grid is not changed
    if (ib == 1) call wave_speed_init(CS, fx%GV, use_ebt_mode=.true., better_speed_est=.false., &
                                      remap_answers_2018=.true.)
    if (ib == 2) call wave_speed_init(CS, fx%GV, use_ebt_mode=.true., better_speed_est=.true., &
                                      remap_answers_2018=.false., om4_remap_via_sub_cells=.false.)
    if (ib == 3) call wave_speed_init(CS, fx%GV, use_ebt_mode=.true., remap_answer_date=20181231)
    call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS, modal_structure=ms)
    call check_real(error, cg(is,js) * fx%US%L_T_to_m_s, cref, thr=1.0e-3, rel=.true., &
                    more="equivalent barotropic speed, case "//ichar_str(ib))
    call check_real_array(error, ms(is,js,:), msref, thr=2.0e-3, &
                          more="equivalent barotropic structure, case "//ichar_str(ib))
    if (ib == 1) ms18(:,:,:) = ms(:,:,:)
  enddo
  call check_real_array(error, ms(is,js,:), ms18(is,js,:), thr=1.0e-6, more="2018 and later remapping agree")

  ! The structure is calculated if requested for a speed that is the baroclinic mode in the default
  call wave_speed_set_param(CS, use_ebt_mode=.false.)
  call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS, modal_structure=ms)
  call check_real(error, cg(is,js) * fx%US%L_T_to_m_s, sqrt((gp * dz) / (2.0 * (1.0 - cos(pi / 5.0)))), &
                  thr=1.0e-3, rel=.true., more="baroclinic speed when the structure is requested")
  call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS, use_ebt_mode=.true., modal_structure=ms)
  call check_real(error, cg(is,js) * fx%US%L_T_to_m_s, cref, thr=1.0e-3, rel=.true., &
                  more="use_ebt_mode argument overrides the default")
  call test_fixture_end(fx)
end subroutine test_ebt_uniform

!> Check that the monotonic N2 options of the equivalent barotropic mode replace an N2 that increases
!! with depth by the smaller value above it, so that the speed is that of a column with uniform N2.
subroutine test_ebt_mono_N2(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(wave_state), target :: st
  type(wave_speed_CS) :: CS
  real, allocatable :: cg(:,:), ms(:,:,:)
  real :: gp, dz, cref, c_free ! Reduced gravity [m s-2], thickness [m], speeds [m s-1]
  real :: Tk(5)
  integer :: is, js

  call test_fixture_init(fx, "wave_ebt_mono", eos_lines)
  call init_state(fx, st, .true.)
  is = fx%G%isc ; js = fx%G%jsc
  allocate(cg(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), ms(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke))
  dz = 200.0  ! The column fills the 1000 m depth, which sets the lower fraction of the column
  gp = gprime_mks(fx, drho_dT * 1.0)
  cref = sqrt((gp * dz) / (2.0 * (1.0 - cos(pi / 10.0))))

  ! Temperature steps of 1, 1, 3 and 3 degC give N2 that triples at the third interface
  Tk = [8., 7., 6., 3., 0.]
  call set_column(fx, st, [dz, dz, dz, dz, dz], Tk)
  call wave_speed_init(CS, fx%GV, use_ebt_mode=.true.)
  call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS, modal_structure=ms)
  c_free = cg(is,js) * fx%US%L_T_to_m_s
  call check(error, c_free > 1.05 * cref, more="without limiting, the stronger N2 at depth speeds up the mode")

  call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS, mono_N2_column_fraction=0.5, &
                  modal_structure=ms)
  call check_real(error, cg(is,js) * fx%US%L_T_to_m_s, cref, thr=1.0e-3, rel=.true., &
                  more="N2 limited in the lower half of the column by an argument")
  call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS, mono_N2_depth=0.0, &
                  modal_structure=ms)
  call check_real(error, cg(is,js) * fx%US%L_T_to_m_s, cref, thr=1.0e-3, rel=.true., &
                  more="N2 limited below a depth by an argument")
  call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS, mono_N2_depth=4.5 * dz * fx%GV%m_to_H, &
                  modal_structure=ms)
  call check_real(error, cg(is,js) * fx%US%L_T_to_m_s, c_free, thr=1.0e-3, rel=.true., &
                  more="N2 limiting below a depth that is deeper than the column changes nothing")
  call wave_speed_set_param(CS, mono_N2_column_fraction=0.5)
  call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS, modal_structure=ms)
  call check_real(error, cg(is,js) * fx%US%L_T_to_m_s, cref, thr=1.0e-3, rel=.true., &
                  more="N2 limited in the lower half of the column by the control structure")
  call wave_speed_set_param(CS, mono_N2_column_fraction=0.0, mono_N2_depth=0.0)
  call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS, modal_structure=ms)
  call check_real(error, cg(is,js) * fx%US%L_T_to_m_s, cref, thr=1.0e-3, rel=.true., &
                  more="N2 limited below a depth by the control structure")
  call test_fixture_end(fx)
end subroutine test_ebt_mono_N2

!> Check that land points have zero speed and that the halo size sets the points that are calculated
subroutine test_land_and_halo(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(wave_state), target :: st
  type(wave_speed_CS) :: CS
  real, allocatable :: cg(:,:), ms(:,:,:), mask_save(:,:)
  real :: cref ! The expected speed [m s-1]
  integer :: is, ie, js, je, i, j

  call test_fixture_init(fx, "wave_land_halo", eos_lines)
  call init_state(fx, st, .true.)
  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
  allocate(cg(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
  allocate(ms(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke))
  allocate(mask_save, source=fx%G%mask2dT)
  call set_column(fx, st, [100., 100., 100., 100., 100.], [4., 4., 0., 0., 0.])
  cref = sqrt(c2_two_layer(gprime_mks(fx, drho_dT * 4.0), 200., 300.))
  call wave_speed_init(CS, fx%GV, use_ebt_mode=.true.)

  fx%G%mask2dT(is,js) = 0.0
  ms(:,:,:) = -1.0
  call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS, modal_structure=ms)
  call check_real(error, cg(is,js), 0.0, thr=0.0, more="land point has zero speed")
  call check_real_array(error, ms(is,js,:), [0., 0., 0., 0., 0.], thr=0.0, more="land point has zero structure")
  call check(error, cg(is+1,js) > 0.0, more="neighboring ocean point has a speed")
  fx%G%mask2dT(:,:) = mask_save(:,:)

  ! Treat the halo points next to the domain as ocean
  fx%G%mask2dT(is-1,:) = 1.0 ; fx%G%mask2dT(ie+1,:) = 1.0 ; fx%G%mask2dT(:,js-1) = 1.0 ; fx%G%mask2dT(:,je+1) = 1.0
  cg(:,:) = -1.0
  call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS, halo_size=1, use_ebt_mode=.false.)
  do j=js-1,je+1 ; do i=is-1,ie+1
    call check_real(error, cg(i,j) * fx%US%L_T_to_m_s, cref, thr=1e-9, rel=.true., &
                    more="halo of 1 includes point "//ichar_str(i)//","//ichar_str(j))
  enddo ; enddo
  call check_real(error, cg(is-2,js), -1.0, thr=0.0, more="point outside the halo is not set")
  call check_real(error, cg(is,js-2), -1.0, thr=0.0, more="point beyond the halo in j is not set")
  fx%G%mask2dT(:,:) = mask_save(:,:)
  call test_fixture_end(fx)
end subroutine test_land_and_halo

!> Check the wave speed of a column that is described by its layer target densities instead of an
!! equation of state
subroutine test_layer_density(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(wave_state), target :: st
  type(wave_speed_CS) :: CS
  real, allocatable :: cg(:,:), ms(:,:,:)
  real, allocatable :: Rlay_save(:)  ! The layer target densities of the fixture [R ~> kg m-3]
  real :: gp, cref ! Reduced gravity [m s-2] and the expected speed [m s-1]
  integer :: is, js, ib

  call test_fixture_init(fx, "wave_layer_density")
  call init_state(fx, st, .false.)
  is = fx%G%isc ; js = fx%G%jsc
  allocate(cg(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), ms(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke))
  allocate(Rlay_save, source=fx%GV%Rlay)
  call set_column(fx, st, [100., 100., 100., 100., 100.], [0., 0., 0., 0., 0.])
  fx%GV%Rlay(:) = [1026., 1026., 1027.5, 1027.5, 1027.5] * fx%US%kg_m3_to_R
  gp = gprime_mks(fx, 1.5)
  cref = sqrt(c2_two_layer(gp, 200., 300.))
  do ib=1,2
    call wave_speed_init(CS, fx%GV, better_speed_est=(ib==2))
    call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS)
    call check_real(error, cg(is,js) * fx%US%L_T_to_m_s, cref, thr=1e-9, rel=.true., &
                    more="speed from layer densities, case "//ichar_str(ib))
  enddo

  ! Uniformly stratified layer densities, with the equivalent barotropic mode
  fx%GV%Rlay(:) = [1026., 1027., 1028., 1029., 1030.] * fx%US%kg_m3_to_R
  gp = gprime_mks(fx, 1.0)
  do ib=1,2
    call wave_speed_init(CS, fx%GV, use_ebt_mode=.true., better_speed_est=(ib==2))
    call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS, modal_structure=ms)
    call check_real(error, cg(is,js) * fx%US%L_T_to_m_s, sqrt((gp * 100.) / (2.0 * (1.0 - cos(pi / 10.0)))), &
                    thr=1.0e-3, rel=.true., more="equivalent barotropic speed from layer densities, case "// &
                    ichar_str(ib))
  enddo
  ! A column of layers with a uniform target density is neutral
  fx%GV%Rlay(:) = 1026.0 * fx%US%kg_m3_to_R
  call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS, modal_structure=ms)
  call check_real(error, cg(is,js), 0.0, thr=0.0, more="uniform layer densities give zero speed")
  fx%GV%Rlay(:) = Rlay_save(:)
  call test_fixture_end(fx)
end subroutine test_layer_density

!> Check that columns with convective instabilities, massless layers or layers of the same water give the same
!! speeds as the columns after the merging of these layers
subroutine test_merging(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(wave_state), target :: st
  type(wave_speed_CS) :: CS
  real, allocatable :: cg(:,:)
  real :: c_clean, c_unstable, c_massless ! Speeds of the columns [m s-1]
  integer :: is, js, ib

  call test_fixture_init(fx, "wave_merging", eos_lines)
  call init_state(fx, st, .true.)
  is = fx%G%isc ; js = fx%G%jsc
  allocate(cg(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
  do ib=1,2
    call wave_speed_init(CS, fx%GV, better_speed_est=(ib==2))
    ! The clean column has layers of 11, 11, 10, 5 and 5 degC
    call set_column(fx, st, [100., 100., 100., 100., 100.], [11., 11., 10., 5., 5.])
    call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS)
    c_clean = cg(is,js) * fx%US%L_T_to_m_s
    call check(error, c_clean > 0.0, more="clean column has a speed")

    ! The upper two layers of 10 and 12 degC are unstable and are merged into a layer of 11 degC
    call set_column(fx, st, [100., 100., 100., 100., 100.], [10., 12., 10., 5., 5.])
    call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS)
    c_unstable = cg(is,js) * fx%US%L_T_to_m_s
    call check_real(error, c_unstable, c_clean, thr=1e-9, rel=.true., &
                    more="unstable layers are merged, case "//ichar_str(ib))

    ! Massless layers are merged into their neighbors without changing the solution
    call set_column(fx, st, [200., 0., 100., 0., 200.], [11., 3., 10., 5., 5.])
    call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS)
    c_massless = cg(is,js) * fx%US%L_T_to_m_s
    call check_real(error, c_massless, c_clean, thr=1e-9, rel=.true., &
                    more="massless layers are merged, case "//ichar_str(ib))
  enddo
  call test_fixture_end(fx)
end subroutine test_merging

!> Check that wave_speed and wave_speeds agree on a column with varying thicknesses, temperatures and
!! salinities, and that the speeds are independent of the order of arithmetic in the solver
subroutine test_general_column(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(wave_state), target :: st
  type(wave_speed_CS) :: CS
  real, allocatable :: w(:,:,:,:), u(:,:,:,:), cn(:,:,:), umax(:,:,:), ubot(:,:,:), Nb(:,:)
  real, allocatable :: iw2(:,:,:), iU2(:,:,:), iN2w2(:,:,:), cg(:,:)
  real :: cprev ! The speed of the previous mode [m s-1]
  integer :: is, js, ib, n

  call test_fixture_init(fx, "wave_general", eos_lines)
  call init_state(fx, st, .true.)
  is = fx%G%isc ; js = fx%G%jsc
  allocate(cg(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
  call alloc_outputs(fx, 4, w, u, cn, umax, ubot, Nb, iw2, iU2, iN2w2)
  call set_column(fx, st, [30., 70., 150., 250., 500.], [18., 16., 12., 8., 4.], [35., 35.2, 35.0, 34.9, 34.8])
  do ib=1,2
    call wave_speed_init(CS, fx%GV, c1_thresh=0.0, better_speed_est=(ib==2))
    call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS)
    call wave_speeds(st%h, st%tv, fx%G, fx%GV, fx%US, 4, cn, CS, w, u, umax, ubot, Nb, iw2, iU2, iN2w2)
    call check_real(error, cg(is,js) * fx%US%L_T_to_m_s, cn(is,js,1) * fx%US%L_T_to_m_s, thr=2.0e-3, rel=.true., &
                    more="wave_speed and wave_speeds mode 1, case "//ichar_str(ib))
    cprev = cn(is,js,1) * fx%US%L_T_to_m_s
    call check(error, cprev > 0.5 .and. cprev < 5.0, more="mode 1 speed is oceanic")
    do n=2,4
      call check(error, cn(is,js,n) * fx%US%L_T_to_m_s < cprev, more="mode "//ichar_str(n)//" is slower")
      call check(error, cn(is,js,n) > 0.0, more="mode "//ichar_str(n)//" is found")
      cprev = cn(is,js,n) * fx%US%L_T_to_m_s
    enddo
    call check_real(error, iw2(is,js,1) * fx%GV%H_to_m, 0.5 * 1000.0, thr=1e-9, rel=.true., &
                    more="w^2 is normalized to half the depth")
  enddo
  call test_fixture_end(fx)
end subroutine test_general_column

!> Check that a layer that is merged with the one above it in turn is merged into the layer above that
!! one when the merged layer has the same density, for columns in which three upper layers have a mean
!! density that is uniform and in which the speeds are those of two water masses
subroutine test_backtrack_merging(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(wave_state), target :: st
  type(wave_speed_CS) :: CS
  real, allocatable :: w(:,:,:,:), u(:,:,:,:), cn(:,:,:), umax(:,:,:), ubot(:,:,:), Nb(:,:)
  real, allocatable :: iw2(:,:,:), iU2(:,:,:), iN2w2(:,:,:), cg(:,:), Rlay_save(:)
  real :: gp, cref  ! The reduced gravity [m s-2] and the speed of the two water masses [m s-1]
  integer :: is, js, ib, ie

  call test_fixture_init(fx, "wave_backtrack", eos_lines)
  call init_state(fx, st, .true.)
  is = fx%G%isc ; js = fx%G%jsc
  allocate(cg(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
  allocate(Rlay_save, source=fx%GV%Rlay)
  call alloc_outputs(fx, 2, w, u, cn, umax, ubot, Nb, iw2, iU2, iN2w2)
  gp = gprime_mks(fx, drho_dT * 10.0)
  cref = sqrt(c2_two_layer(gp, 300., 200.))
  do ie=1,2
    do ib=1,2
      call wave_speed_init(CS, fx%GV, better_speed_est=(ib==2), c1_thresh=0.0)
      if (ie == 1) then
        ! Layers 2 and 3 have a mean temperature of 10 degC, as does layer 1, so that all three are merged
        call set_column(fx, st, [100., 100., 100., 100., 100.], [10., 9., 11., 0., 0.])
        st%tv%eqn_of_state => st%EOS
        st%tv%T => st%T ; st%tv%S => st%S
      else
        call set_column(fx, st, [100., 100., 100., 100., 100.], [0., 0., 0., 0., 0.])
        fx%GV%Rlay(:) = [1026., 1027., 1025., 1030., 1030.] * fx%US%kg_m3_to_R
        nullify(st%tv%eqn_of_state) ; nullify(st%tv%T) ; nullify(st%tv%S)
        gp = gprime_mks(fx, 4.0)
        cref = sqrt(c2_two_layer(gp, 300., 200.))
      endif
      call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS)
      call check_real(error, cg(is,js) * fx%US%L_T_to_m_s, cref, thr=1e-9, rel=.true., &
                      more="wave_speed with backtracking, EOS="//merge("T", "F", ie==1)//", case "//ichar_str(ib))
      call wave_speeds(st%h, st%tv, fx%G, fx%GV, fx%US, 2, cn, CS, w, u, umax, ubot, Nb, iw2, iU2, iN2w2)
      call check_real(error, cn(is,js,1) * fx%US%L_T_to_m_s, cref, thr=1e-9, rel=.true., &
                      more="wave_speeds with backtracking, EOS="//merge("T", "F", ie==1)//", case "//ichar_str(ib))
    enddo
  enddo
  fx%GV%Rlay(:) = Rlay_save(:)
  call test_fixture_end(fx)
end subroutine test_backtrack_merging

!> Check the mode speeds and structures of wave_speeds for columns described by layer densities, and the
!! calculation of speeds in a halo
subroutine test_wave_speeds_density(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(wave_state), target :: st
  type(wave_speed_CS) :: CS
  real, allocatable :: w(:,:,:,:), u(:,:,:,:), cn(:,:,:), umax(:,:,:), ubot(:,:,:), Nb(:,:)
  real, allocatable :: iw2(:,:,:), iU2(:,:,:), iN2w2(:,:,:), Rlay_save(:), mask_save(:,:)
  real :: gp, dz, cref ! The reduced gravity [m s-2], layer thickness [m] and expected speed [m s-1]
  integer :: is, ie, js, je, i, j, n, ib

  call test_fixture_init(fx, "wave_speeds_density")
  call init_state(fx, st, .false.)
  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
  allocate(Rlay_save, source=fx%GV%Rlay)
  allocate(mask_save, source=fx%G%mask2dT)
  call alloc_outputs(fx, 4, w, u, cn, umax, ubot, Nb, iw2, iU2, iN2w2)
  dz = 80.0
  call set_column(fx, st, [dz, dz, dz, dz, dz], [0., 0., 0., 0., 0.])
  fx%GV%Rlay(:) = [1026.0, 1027.5, 1029.0, 1030.5, 1032.0] * fx%US%kg_m3_to_R
  gp = gprime_mks(fx, 1.5)
  do ib=1,2
    call wave_speed_init(CS, fx%GV, c1_thresh=0.0, better_speed_est=(ib==2))
    call wave_speeds(st%h, st%tv, fx%G, fx%GV, fx%US, 4, cn, CS, w, u, umax, ubot, Nb, iw2, iU2, iN2w2)
    do n=1,4
      cref = sqrt((gp * dz) / (2.0 * (1.0 - cos(real(n) * pi / 5.0))))
      call check_real(error, cn(is,js,n) * fx%US%L_T_to_m_s, cref, thr=1.0e-3, rel=.true., &
                      more="mode "//ichar_str(n)//" speed from layer densities, case "//ichar_str(ib))
    enddo
    call check_real(error, Nb(is,js) * fx%US%s_to_T, sqrt(gp / dz), thr=1e-9, rel=.true., &
                    more="bottom N from layer densities")
    call check_real(error, w(is,js,2,1), sin(pi / 5.0), thr=5.0e-3, more="mode 1 structure from layer densities")
  enddo

  ! Calculate the speeds in a halo of one point that is treated as ocean
  fx%G%mask2dT(is-1,:) = 1.0 ; fx%G%mask2dT(ie+1,:) = 1.0 ; fx%G%mask2dT(:,js-1) = 1.0 ; fx%G%mask2dT(:,je+1) = 1.0
  cn(:,:,:) = -1.0
  call wave_speeds(st%h, st%tv, fx%G, fx%GV, fx%US, 4, cn, CS, w, u, umax, ubot, Nb, iw2, iU2, iN2w2, halo_size=1)
  do j=js-1,je+1 ; do i=is-1,ie+1
    call check_real(error, cn(i,j,1), cn(is,js,1), thr=1e-9, rel=.true., &
                    more="halo point "//ichar_str(i)//","//ichar_str(j)//" has the speed of the interior")
  enddo ; enddo
  fx%G%mask2dT(:,:) = mask_save(:,:)
  fx%GV%Rlay(:) = Rlay_save(:)
  call test_fixture_end(fx)
end subroutine test_wave_speeds_density

!> Check the mode speeds and structures of wave_speeds for a column in which the two upper layers are merged,
!! so that there are 4 layers of 100 m with a uniform stratification below the merged layer.  The structures
!! are interpolated back to the layers of the model.
subroutine test_merged_modes(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(wave_state), target :: st
  type(wave_speed_CS) :: CS
  real, allocatable :: w(:,:,:,:), u(:,:,:,:), cn(:,:,:), umax(:,:,:), ubot(:,:,:), Nb(:,:)
  real, allocatable :: iw2(:,:,:), iU2(:,:,:), iN2w2(:,:,:)
  real :: gp, dz, cref, wref(6), zint(6) ! The reduced gravity [m s-2], layer thickness [m], expected speed
                                          ! [m s-1], expected structure [nondim] and interface depths [m]
  integer :: is, js, n, k

  call test_fixture_init(fx, "wave_merged_modes", eos_lines)
  call init_state(fx, st, .true.)
  is = fx%G%isc ; js = fx%G%jsc
  call alloc_outputs(fx, 3, w, u, cn, umax, ubot, Nb, iw2, iU2, iN2w2)
  dz = 100.0
  call set_column(fx, st, [50., 50., 100., 100., 100.], [6., 6., 4.5, 3., 1.5])
  gp = gprime_mks(fx, drho_dT * 1.5)
  zint(:) = [0., 50., 100., 200., 300., 400.]
  call wave_speed_init(CS, fx%GV, c1_thresh=0.0)
  call wave_speeds(st%h, st%tv, fx%G, fx%GV, fx%US, 3, cn, CS, w, u, umax, ubot, Nb, iw2, iU2, iN2w2)
  do n=1,3
    cref = sqrt((gp * dz) / (2.0 * (1.0 - cos(real(n) * pi / 4.0))))
    call check_real(error, cn(is,js,n) * fx%US%L_T_to_m_s, cref, thr=1.0e-3, rel=.true., &
                    more="mode "//ichar_str(n)//" speed with 4 merged layers")
  enddo
  do n=1,3,2
    ! Linear interpolation between the nodes sin(n pi j / 4) at 100 m spacing, with 100 m in the merged layer
    do k=1,6 ; wref(k) = sin((real(n) * pi * zint(k)) / 400.0) ; enddo
    wref(2) = 0.5 * sin(real(n) * pi / 4.0)
    call check_real_array(error, w(is,js,:,n), wref, thr=5.0e-3, more="mode "//ichar_str(n)//" structure")
  enddo
  ! The velocity structure below the merged layers is that of the bottom layer all the way down
  call check_real(error, u(is,js,5,2), ubot(is,js,2), thr=1e-9, rel=.true., more="mode 2 bottom u")
  call test_fixture_end(fx)
end subroutine test_merged_modes

end module MOM_wave_speed_init_tests
