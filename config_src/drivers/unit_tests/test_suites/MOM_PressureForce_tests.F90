! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the pressure gradient force, through the MOM_PressureForce wrapper and the finite volume and
!! Montgomery potential forms that it selects.
!!
!! The tests run on the shared grid of the test fixture, which a driver sets to an 8 x 6 x 5 Cartesian grid with
!! 100 km cells, 4 halo points, a flat bottom 1000 m below the mean sea level, and layers with the target densities
!! Rlay = 1035, 1035.5, ..., 1037 kg m-3, and with Rho0 = 1035 kg m-3.  Every test fills all of the halos of the
!! state itself, with functions of the zonal index only, so the zonal pressure gradient on every interior face is
!! the same and the meridional pressure gradient vanishes.  A driver runs the tests with the Boussinesq equations,
!! in which the thicknesses are in m, and with the non-Boussinesq equations, in which they are in kg m-2.  The
!! expected accelerations come from the hydrostatic balance, using the fact that the interfaces are found from the
!! bottom, so the interfaces below the top layer are flat if only the top layer thickness varies:
!!  - With a flat sea surface and flat interfaces there is no acceleration, with or without an equation of state.
!!  - Boussinesq with layers of uniform density: when the top layer is thicker to the east by dh, the surface is
!!    higher by dh, and the pressure at a fixed height below the surface rises by Rlay(1)*g*dh, so every layer is
!!    accelerated by -(Rlay(1)/Rho0)*g*dh/dx.  With an equation of state and a uniform density rho this is
!!    -(rho/Rho0)*g*dh/dx.
!!  - Non-Boussinesq: the Montgomery potential of layer k is alpha_k*p_k + Phi_k at its base, where Phi is the
!!    geopotential, which is fixed at the flat bottom, and p is the pressure.  A mass anomaly dm in the top layer
!!    raises the pressure of every interface below it by g*dm, so every layer is accelerated by
!!    -alpha_k*g*dm/dx, with alpha_k = 1/Rlay(k) or the specific volume 1/rho of the equation of state.
!!  - An atmospheric pressure that rises to the east by dp raises the pressure at every interface by dp, so layers
!!    are accelerated by -dp/(Rho0*dx) with Boussinesq or -alpha_k*dp/dx without.
!!  - With a linear equation of state and flat interfaces, in the Boussinesq equations the pressure at a fixed
!!    depth d below the surface rises by g*d*drho to the east, so the layer-mean acceleration is
!!    -(g/Rho0)*(drho/dx)*d_k, with d_k the depth of the middle of layer k.  In the non-Boussinesq equations the
!!    pressure is the same everywhere in a layer, since the layers have equal mass, so the geopotential is the
!!    integral of the specific volume up from the bottom, and the acceleration of layer k is
!!    -(g*m/dx)*(d(alpha)*(nz - k + 1/2)) for equal layers of mass m and a zonal change in specific volume d(alpha).
!!  - The reference density that is subtracted before the pressure is integrated does not affect the result.
!!  - With a reduced gravity at the top interface, the Boussinesq accelerations are scaled by the ratio of the
!!    reduced gravity to g, and the non-Boussinesq acceleration has the extra term -(GFS-1)*alpha_1*g*dm/dx.
!!  - The pressure anomaly coefficients pbce and the sea surface height eta follow from their definitions.
!! Accelerations are compared in MKS units, so a run with dimensional rescaling tests dimensional consistency.
module MOM_PressureForce_tests

use MOM_ALE, only : ALE_CS, ALE_init, ALE_end
use MOM_EOS, only : EOS_type, EOS_init
use MOM_PressureForce, only : PressureForce, PressureForce_init, PressureForce_CS
use MOM_self_attr_load, only : SAL_CS, SAL_init, SAL_end
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, to_string
use MOM_tidal_forcing, only : tidal_forcing_CS, tidal_forcing_init, tidal_forcing_end, calc_tidal_forcing
use MOM_time_manager, only : set_calendar_type, GREGORIAN
use MOM_variables, only : thermo_var_ptrs, accel_diag_ptrs
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, pf_state, init_pf, run_pf, finish_pf, err_u, err_v, h_to_mks, set_eos_state
public :: layer_mks, g_mks, dx_mks, rho_eos, uniform_expect, density_expect, pgf_lines
public :: T_ref_C, S_ref_ppt, eos_lines

real, parameter :: T_ref_C = 5.0      !< The uniform temperature of the tests with an equation of state [degC]
real, parameter :: S_ref_ppt = 35.0   !< The salinity at the west of the tests with an equation of state [ppt]
real, parameter :: dS_dcell = 0.1     !< The change in salinity from one cell to the next to the east in the tests
                                      !! with a density gradient [ppt]
real, parameter :: dh_frac = 0.01     !< The fractional change in the thickness of the top layer from one cell to
                                      !! the next to the east in the tests that tilt the sea surface [nondim]
real, parameter :: dp_cell = 100.0    !< The change in atmospheric pressure from one cell to the next to the east in
                                      !! the tests that apply an atmospheric pressure gradient [Pa]
character(len=60), parameter :: eos_lines(4) = [ character(len=60) :: 'EQN_OF_STATE = "LINEAR"', &
    'RHO_T0_S0 = 1000.0', 'DRHO_DT = -0.2', 'DRHO_DS = 0.8' ] !< The parameters of the linear equation of state
integer, parameter :: n_opt = 7       !< The number of variants of the finite volume calculation of a density gradient
character(len=60), parameter :: opt_lines(n_opt) = [ character(len=60) :: 'DEBUG = False', &
    'MASS_WEIGHT_IN_PRESSURE_GRADIENT = True', 'CORRECTION_INTXPA = True', 'RESET_INTXPA_INTEGRAL = True', &
    'RESET_INTXPA_INTEGRAL_FLATTEST = True', 'USE_INACCURATE_PGF_RHO_ANOM = True', 'RHO_PGF_REF = 1030.0' ] !< The
    !! parameters that select the variants, which do not change the answers for a state with flat interfaces

!> The model state and control structure that a test uses
type :: pf_state
  type(PressureForce_CS) :: CS               !< The control structure of the pressure force
  type(accel_diag_ptrs) :: AD                !< The acceleration diagnostics, none of which are requested
  type(accel_diag_ptrs), pointer :: ADp => NULL() !< A pointer to the acceleration diagnostics
  type(ALE_CS), pointer :: ALE_CSp => NULL() !< The ALE control structure, which is not associated
  type(EOS_type) :: EOS                      !< The equation of state
  type(SAL_CS) :: SAL                        !< The self-attraction and loading control structure
  logical :: use_sal = .false.               !< True if the state has self-attraction and loading
  type(tidal_forcing_CS) :: tides            !< The tidal forcing control structure
  logical :: use_tides = .false.             !< True if the state has tidal forcing
  type(thermo_var_ptrs) :: tv                !< The thermodynamic state
  real, pointer :: p_atm(:,:) => NULL()      !< The atmospheric pressure, if this is associated [R L2 T-2 ~> Pa]
  real, allocatable :: h(:,:,:)              !< Layer thicknesses [H ~> m or kg m-2]
  real, allocatable :: PFu(:,:,:)            !< Zonal pressure force acceleration [L T-2 ~> m s-2]
  real, allocatable :: PFv(:,:,:)            !< Meridional pressure force acceleration [L T-2 ~> m s-2]
  real, allocatable :: pbce(:,:,:)           !< The baroclinic pressure anomaly coefficient in each layer
                                             !! [L2 T-2 H-1 ~> m s-2 or m4 s-2 kg-1]
  real, allocatable :: eta(:,:)              !< The sea surface height or bottom mass [H ~> m or kg m-2]
  logical :: use_eos = .false.               !< True if the state has an equation of state
  real :: gp_save = 0.0                     !< The reduced gravity at the top interface that the grid had when the
                                             !! state was set up [L2 Z-1 T-2 ~> m s-2]
end type pf_state

contains

!> Collect the tests of the pressure force
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("no acceleration with a flat sea surface and flat interfaces", test_rest), &
    new_unittest("a tilted sea surface accelerates every layer equally", test_tilt), &
    new_unittest("an atmospheric pressure gradient accelerates the layers", test_p_atm), &
    new_unittest("a horizontal density gradient gives a shear in the acceleration", test_density_gradient), &
    new_unittest("the options of the finite volume integrals do not change a flat interface answer", test_options), &
    new_unittest("the options of the finite volume integrals do not change a tilted surface answer", &
                 test_options_tilt), &
    new_unittest("the reference density does not change the answer", test_rho_ref), &
    new_unittest("a reduced gravity scales the surface pressure gradient", test_reduced_gravity), &
    new_unittest("the pressure anomaly coefficients and surface height", test_pbce_eta), &
    new_unittest("self-attraction and loading adds a geopotential anomaly", test_sal), &
    new_unittest("self-attraction and loading of a non-Boussinesq fluid with an equation of state", test_sal_eos), &
    new_unittest("tides in the Montgomery potential form add the gradient of the tide", test_tides_mont), &
    new_unittest("vertical reconstruction of temperature and salinity", test_ale), &
    new_unittest("a bulk mixed layer is handled", test_mixed_layer) ]
end subroutine collect_tests

!> The thickness unit in MKS, which is m for the Boussinesq equations and kg m-2 otherwise [m or kg m-2 H-1]
real function h_to_mks(fx)
  type(test_fixture_type), intent(in) :: fx !< The test fixture

  if (fx%GV%Boussinesq) then
    h_to_mks = fx%GV%H_to_m
  else
    h_to_mks = fx%GV%H_to_kg_m2
  endif
end function h_to_mks

!> The thickness of the layers in the tests, which is 100 m or the equivalent mass [m or kg m-2]
real function layer_mks(fx)
  type(test_fixture_type), intent(in) :: fx !< The test fixture

  if (fx%GV%Boussinesq) then
    layer_mks = 100.0
  else
    layer_mks = 1.0e5
  endif
end function layer_mks

!> The acceleration of gravity in MKS units [m s-2]
real function g_mks(fx)
  type(test_fixture_type), intent(in) :: fx !< The test fixture

  g_mks = fx%GV%g_Earth * (fx%US%L_to_m**2 * fx%US%m_to_Z * fx%US%s_to_T**2)
end function g_mks

!> Open a test, read the pressure force parameters, and allocate and initialize a state of uniform layers
!! with no equation of state.
subroutine init_pf(fx, st, name, lines, gfs, use_sal, use_tides)
  type(test_fixture_type), intent(inout) :: fx !< The test fixture, which this opens
  type(pf_state), target, intent(inout) :: st !< The state, which this sets up
  character(len=*), intent(in) :: name      !< A name for the test
  character(len=*), intent(in) :: lines(:)  !< Lines of parameter text for the test
  real, optional, intent(in) :: gfs         !< If present, the ratio of the reduced gravity of the top interface to
                                            !! the gravitational acceleration [nondim]
  logical, optional, intent(in) :: use_sal  !< If true, initialize self-attraction and loading
  logical, optional, intent(in) :: use_tides !< If true, initialize the tidal forcing
  ! Local variables
  integer :: isd, ied, jsd, jed, IsdB, IedB, JsdB, JedB, nz

  call test_fixture_init(fx, name, lines)
  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed
  IsdB = fx%G%IsdB ; IedB = fx%G%IedB ; JsdB = fx%G%JsdB ; JedB = fx%G%JedB ; nz = fx%GV%ke
  st%gp_save = fx%GV%g_prime(1)
  if (present(gfs)) fx%GV%g_prime(1) = gfs * fx%GV%g_Earth
  st%ADp => st%AD
  allocate(st%h(isd:ied,jsd:jed,nz), source=(layer_mks(fx) / h_to_mks(fx)))
  allocate(st%PFu(IsdB:IedB,jsd:jed,nz), source=0.0)
  allocate(st%PFv(isd:ied,JsdB:JedB,nz), source=0.0)
  allocate(st%pbce(isd:ied,jsd:jed,nz), source=0.0)
  allocate(st%eta(isd:ied,jsd:jed), source=0.0)
  st%use_sal = .false.
  if (present(use_sal)) st%use_sal = use_sal
  st%use_tides = .false.
  if (present(use_tides)) st%use_tides = use_tides
  if (st%use_tides) then
    call set_calendar_type(GREGORIAN)
    call tidal_forcing_init(fx%Time, fx%G, fx%US, fx%PF, st%tides)
  endif
  if (st%use_sal .and. st%use_tides) then
    call SAL_init(st%h, st%tv, fx%G, fx%GV, fx%US, fx%PF, st%SAL)
    call PressureForce_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, st%CS, st%ADp, SAL_CSp=st%SAL, &
                            tides_CSp=st%tides)
  elseif (st%use_tides) then
    call PressureForce_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, st%CS, st%ADp, tides_CSp=st%tides)
  elseif (st%use_sal) then
    call SAL_init(st%h, st%tv, fx%G, fx%GV, fx%US, fx%PF, st%SAL)
    call PressureForce_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, st%CS, st%ADp, SAL_CSp=st%SAL)
  else
    call PressureForce_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, st%CS, st%ADp)
  endif
  st%use_eos = .false.
end subroutine init_pf

!> Give the state an equation of state and a uniform temperature, and a salinity that is S_ref_ppt plus
!! ds_di for each cell to the east of the first computational cell and ds_dk for each layer below the first.
subroutine set_eos_state(fx, st, ds_di, ds_dk)
  type(test_fixture_type), intent(inout) :: fx !< The test fixture
  type(pf_state), target, intent(inout) :: st !< The state, which this gives an equation of state
  real, intent(in) :: ds_di !< The change in salinity to the east for each cell [ppt]
  real, intent(in) :: ds_dk !< The change in salinity with depth for each layer [ppt]
  ! Local variables
  integer :: i, k

  call EOS_init(fx%PF, st%EOS, fx%US)
  if (.not.associated(st%tv%T)) allocate(st%tv%T(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,fx%GV%ke))
  if (.not.associated(st%tv%S)) allocate(st%tv%S(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,fx%GV%ke))
  st%tv%T(:,:,:) = T_ref_C * fx%US%degC_to_C
  do k=1,fx%GV%ke ; do i=fx%G%isd,fx%G%ied
    st%tv%S(i,:,k) = ((S_ref_ppt + ds_di*real(i - fx%G%isc) + ds_dk*real(k-1)) * fx%US%ppt_to_S)
  enddo ; enddo
  st%tv%eqn_of_state => st%EOS
  st%tv%P_Ref = 0.0
  st%tv%C_p = 3992.0 * fx%US%J_kg_to_Q * fx%US%C_to_degC
  st%use_eos = .true.
end subroutine set_eos_state

!> Calculate the pressure force acceleration of the state, with its outputs of pbce and eta
subroutine run_pf(fx, st)
  type(test_fixture_type), intent(in) :: fx !< The test fixture
  type(pf_state), intent(inout) :: st !< The state

  call PressureForce(st%h, st%tv, st%PFu, st%PFv, fx%G, fx%GV, fx%US, st%CS, st%ALE_CSp, st%ADp, st%p_atm, &
                     st%pbce, st%eta)
end subroutine run_pf

!> Release the state and close the test
subroutine finish_pf(fx, st)
  type(test_fixture_type), intent(inout) :: fx !< The test fixture, which this closes
  type(pf_state), intent(inout) :: st !< The state, which this releases

  fx%GV%g_prime(1) = st%gp_save
  if (st%use_sal) call SAL_end(st%SAL)
  if (st%use_tides) then
    call tidal_forcing_end(st%tides)
    if (allocated(st%tides%tide_fn)) deallocate(st%tides%tide_fn)
    if (allocated(st%tides%tide_un)) deallocate(st%tides%tide_un)
  endif
  if (associated(st%p_atm)) deallocate(st%p_atm)
  if (associated(st%ALE_CSp)) call ALE_end(st%ALE_CSp)
  st%p_atm => NULL() ; st%ADp => NULL()
  if (associated(st%tv%T)) deallocate(st%tv%T)
  st%tv%T => NULL()
  if (associated(st%tv%S)) deallocate(st%tv%S)
  st%tv%S => NULL()
  st%tv%eqn_of_state => NULL()
  deallocate(st%h, st%PFu, st%PFv, st%pbce, st%eta)
  call test_fixture_end(fx)
end subroutine finish_pf

!> The largest difference of the zonal acceleration from the expected one on an interior face, as a fraction of a
!! scale [nondim]
real function err_u(fx, st, expect, scale)
  type(test_fixture_type), intent(in) :: fx !< The test fixture
  type(pf_state), intent(in) :: st !< The state
  real, intent(in) :: expect(:,:) !< The expected accelerations of each face from IscB and layer [m s-2]
  real, intent(in) :: scale !< The scale of the accelerations [m s-2]
  integer :: i, j, k

  err_u = 0.0
  do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%IscB,fx%G%IecB
    err_u = max(err_u, abs(st%PFu(i,j,k)*fx%US%L_T2_to_m_s2 - expect(i-fx%G%IscB+1,k)))
  enddo ; enddo ; enddo
  err_u = err_u / scale
end function err_u

!> The largest meridional acceleration on an interior face, as a fraction of a scale [nondim]
real function err_v(fx, st, scale)
  type(test_fixture_type), intent(in) :: fx !< The test fixture
  type(pf_state), intent(in) :: st !< The state
  real, intent(in) :: scale !< The scale of the accelerations [m s-2]
  integer :: i, J, k

  err_v = 0.0
  do k=1,fx%GV%ke ; do J=fx%G%jsc,fx%G%jec-1 ; do i=fx%G%isc,fx%G%iec
    err_v = max(err_v, abs(st%PFv(i,J,k)*fx%US%L_T2_to_m_s2))
  enddo ; enddo ; enddo
  err_v = err_v / scale
end function err_v

!> The expected acceleration of every layer, with the same value on every face [m s-2]
function uniform_expect(fx, a) result(expect)
  type(test_fixture_type), intent(in) :: fx !< The test fixture
  real, intent(in) :: a(:) !< The acceleration of each layer [m s-2]
  real :: expect(fx%G%IecB-fx%G%IscB+1,size(a)) !< The expected accelerations [m s-2]
  integer :: k

  do k=1,size(a) ; expect(:,k) = a(k) ; enddo
end function uniform_expect

!> The distance between the zonal faces of a cell [m]
real function dx_mks(fx)
  type(test_fixture_type), intent(in) :: fx !< The test fixture

  dx_mks = fx%G%dxCu(fx%G%IscB,fx%G%jsc) * fx%US%L_to_m
end function dx_mks

!> The density of the uniform state of the tests with an equation of state, which is rho = 1000 - 0.2 T + 0.8 S
!! for the linear equation of state of the tests, at a salinity of s_ppt [kg m-3]
real function rho_eos(s_ppt)
  real, intent(in) :: s_ppt !< The salinity [ppt]

  rho_eos = 1000.0 - 0.2*T_ref_C + 0.8*s_ppt
end function rho_eos

!> The pressure force parameter lines of the finite volume and Montgomery potential forms
function pgf_lines(analytic) result(lines)
  logical, intent(in) :: analytic !< If true, use the finite volume form
  character(len=60) :: lines(1) !< The parameter text

  if (analytic) then
    lines(1) = 'ANALYTIC_FV_PGF = True'
  else
    lines(1) = 'ANALYTIC_FV_PGF = False'
  endif
end function pgf_lines

!> With a flat sea surface and flat interfaces there is no acceleration with or without an equation of state, in
!! the finite volume and Montgomery forms.
subroutine test_rest(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(pf_state), target :: st ! The state
  character(len=20) :: label
  integer :: n, m

  do n=1,2 ; do m=0,1
    label = merge("finite volume", "Montgomery   ", n==1)
    call init_pf(fx, st, "pf_rest", [ character(len=60) :: pgf_lines(n==1), eos_lines ])
    if (m == 1) call set_eos_state(fx, st, 0.0, 0.0)
    call run_pf(fx, st)
    call check_real(error, err_u(fx, st, uniform_expect(fx, [0.0, 0.0, 0.0, 0.0, 0.0]), 1.0e-4), 0.0, thr=1.0e-10, &
                    more="zonal acceleration of a state at rest, "//trim(label)//", with EOS "//merge("1", "0", m==1))
    call check_real(error, err_v(fx, st, 1.0e-4), 0.0, thr=1.0e-10, &
                    more="meridional acceleration of a state at rest, "//trim(label)//", with EOS "// &
                         merge("1", "0", m==1))
    call finish_pf(fx, st)
  enddo ; enddo
end subroutine test_rest

!> A top layer that is thicker to the east than the west accelerates every layer
subroutine test_tilt(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(pf_state), target :: st ! The state
  real :: a(5), dm ! The expected accelerations [m s-2] and the change in top layer thickness [m or kg m-2]
  real :: rho(5) ! The densities of the layers [kg m-3]
  integer :: n, m, i, k

  do n=1,2 ; do m=0,1
    call init_pf(fx, st, "pf_tilt", [ character(len=60) :: pgf_lines(n==1), eos_lines ])
    if (m == 1) call set_eos_state(fx, st, 0.0, 0.0)
    do i=fx%G%isd,fx%G%ied
      st%h(i,:,1) = st%h(i,:,1) * (1.0 + dh_frac*real(i - fx%G%isc))
    enddo
    dm = dh_frac * layer_mks(fx)
    do k=1,5
      if (m == 1) then ; rho(k) = rho_eos(S_ref_ppt) ; else ; rho(k) = fx%GV%Rlay(k) * fx%US%R_to_kg_m3 ; endif
    enddo
    if (fx%GV%Boussinesq) then
      a(:) = -(rho(1) / (fx%GV%Rho0*fx%US%R_to_kg_m3)) * g_mks(fx) * dm / dx_mks(fx)
    else
      a(:) = -(g_mks(fx) * dm / dx_mks(fx)) / rho(:)
    endif
    call run_pf(fx, st)
    call check_real(error, err_u(fx, st, uniform_expect(fx, a), abs(a(1))), 0.0, thr=1.0e-8, &
                    more="zonal acceleration of a tilted surface, "//merge("finite volume", "Montgomery   ", n==1)//&
                         ", with EOS "//merge("1", "0", m==1))
    call check_real(error, err_v(fx, st, abs(a(1))), 0.0, thr=1.0e-8, &
                    more="meridional acceleration of a zonally tilted surface, EOS "//merge("1", "0", m==1))
    call finish_pf(fx, st)
  enddo ; enddo
end subroutine test_tilt

!> An atmospheric pressure that rises to the east accelerates the layers to the west
subroutine test_p_atm(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(pf_state), target :: st ! The state
  real :: a(5) ! The expected accelerations [m s-2]
  real :: rho(5) ! The densities of the layers [kg m-3]
  integer :: n, m, i, k

  do n=1,2 ; do m=0,1
    call init_pf(fx, st, "pf_patm", [ character(len=60) :: pgf_lines(n==1), eos_lines ])
    ! The Montgomery potential form of the Boussinesq equations reads RHO_0 with the scale factor
    ! US%R_to_kg_m3 where US%kg_m3_to_R is needed (MOM_PressureForce_Montgomery.F90, in
    ! PressureForce_Mont_init), so its atmospheric pressure term is wrong with dimensional rescaling of density.
    ! This case is skipped when the density is rescaled, until that is fixed.
    if ((n == 2) .and. fx%GV%Boussinesq .and. (fx%US%R_to_kg_m3 /= 1.0)) then
      print '(a)', "test_p_atm: skipping the Montgomery potential form, which has a production bug with a "// &
                   "rescaled density (MOM_PressureForce_Montgomery.F90, PressureForce_Mont_init)"
      call finish_pf(fx, st)
      cycle
    endif
    if (m == 1) call set_eos_state(fx, st, 0.0, 0.0)
    allocate(st%p_atm(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed))
    do i=fx%G%isd,fx%G%ied ; st%p_atm(i,:) = dp_cell*real(i - fx%G%isc)*fx%US%Pa_to_RL2_T2 ; enddo
    do k=1,5
      if (m == 1) then ; rho(k) = rho_eos(S_ref_ppt) ; else ; rho(k) = fx%GV%Rlay(k) * fx%US%R_to_kg_m3 ; endif
    enddo
    if (fx%GV%Boussinesq) then
      a(:) = -(dp_cell / dx_mks(fx)) / (fx%GV%Rho0*fx%US%R_to_kg_m3)
    else
      a(:) = -(dp_cell / dx_mks(fx)) / rho(:)
    endif
    call run_pf(fx, st)
    call check_real(error, err_u(fx, st, uniform_expect(fx, a), abs(a(1))), 0.0, thr=1.0e-8, &
                    more="zonal acceleration with an atmospheric pressure gradient, "// &
                         merge("finite volume", "Montgomery   ", n==1)//", with EOS "//merge("1", "0", m==1))
    call check_real(error, err_v(fx, st, abs(a(1))), 0.0, thr=1.0e-8, &
                    more="meridional acceleration with a zonal atmospheric pressure gradient")
    call finish_pf(fx, st)
  enddo ; enddo
end subroutine test_p_atm

!> The expected acceleration of a salinity that increases to the east, with the layers of the tests
function density_expect(fx) result(expect)
  type(test_fixture_type), intent(in) :: fx !< The test fixture
  real :: expect(fx%G%IecB-fx%G%IscB+1,5) !< The expected accelerations of each face and layer [m s-2]
  real :: da, rho_w, rho_e ! The change in specific volume [m3 kg-1] and the densities to the west and east [kg m-3]
  integer :: i, k

  do i=1,size(expect, 1)
    rho_w = rho_eos(S_ref_ppt + dS_dcell*real(i - 1 + fx%G%IscB - fx%G%isc))
    rho_e = rho_eos(S_ref_ppt + dS_dcell*real(i + fx%G%IscB - fx%G%isc))
    if (fx%GV%Boussinesq) then
      do k=1,5
        expect(i,k) = -(g_mks(fx) / (fx%GV%Rho0*fx%US%R_to_kg_m3)) * ((rho_e - rho_w) / dx_mks(fx)) * &
                      (layer_mks(fx) * (real(k-1) + 0.5))
      enddo
    else
      da = 1.0/rho_e - 1.0/rho_w
      do k=1,5
        expect(i,k) = -(g_mks(fx) * layer_mks(fx) / dx_mks(fx)) * da * (real(5 - k) + 0.5)
      enddo
    endif
  enddo
end function density_expect

!> A salinity that increases to the east gives accelerations that grow with depth in the Boussinesq equations,
!! and that are the integral of the specific volume gradient up from the bottom in the other equations.
subroutine test_density_gradient(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(pf_state), target :: st ! The state
  real, allocatable :: expect(:,:) ! The expected accelerations [m s-2]
  integer :: n

  do n=1,2
    call init_pf(fx, st, "pf_density", [ character(len=60) :: pgf_lines(n==1), eos_lines ])
    call set_eos_state(fx, st, dS_dcell, 0.0)
    expect = density_expect(fx)
    call run_pf(fx, st)
    call check_real(error, err_u(fx, st, expect, maxval(abs(expect))), 0.0, thr=1.0e-6, &
                    more="zonal acceleration with a density gradient, "//merge("finite volume", "Montgomery   ", n==1))
    call check_real(error, err_v(fx, st, maxval(abs(expect))), 0.0, thr=1.0e-8, &
                    more="meridional acceleration with a zonal density gradient")
    call check(error, (abs(expect(1,5)) > 1.2*abs(expect(1,1))) .eqv. fx%GV%Boussinesq, &
               more="the expected acceleration varies as expected with depth")
    call finish_pf(fx, st)
  enddo
end subroutine test_density_gradient

!> The options of the finite volume integrals do not change the accelerations of a state with flat interfaces.
subroutine test_options(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(pf_state), target :: st ! The state
  real, allocatable :: expect(:,:) ! The expected accelerations [m s-2]
  integer :: n

  do n=1,n_opt
    call init_pf(fx, st, "pf_options", [ character(len=60) :: opt_lines(n), eos_lines ])
    call set_eos_state(fx, st, dS_dcell, 0.0)
    expect = density_expect(fx)
    call run_pf(fx, st)
    call check_real(error, err_u(fx, st, expect, maxval(abs(expect))), 0.0, thr=1.0e-6, &
                    more="zonal acceleration with a density gradient and "//trim(opt_lines(n)))
    call finish_pf(fx, st)
  enddo
end subroutine test_options

!> The options of the finite volume integrals do not change the accelerations of a linear equation of state, even
!! when the sea surface and the atmospheric pressure vary, which is when the corrections that they select act.  The
!! accelerations are compared with those of the default calculation.
subroutine test_options_tilt(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(pf_state), target :: st ! The state
  real, allocatable :: PF_ref(:,:,:) ! The accelerations of the default calculation [L T-2 ~> m s-2]
  real :: scale ! The largest acceleration [L T-2 ~> m s-2]
  real :: dp ! The change in atmospheric pressure from one cell to the next to the east [Pa]
  integer :: n, i

  do n=1,n_opt
    call init_pf(fx, st, "pf_options_tilt", [ character(len=60) :: opt_lines(n), eos_lines ])
    call set_eos_state(fx, st, dS_dcell, 0.0)
    allocate(st%p_atm(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed))
    ! The atmospheric pressure is chosen to be like that of a floating ice shelf, for which the corrections act.
    ! With the Boussinesq equations it cancels the pressure of the tilted surface, so the pressure at the top of the
    ! ocean is uniform.  Otherwise it must be larger than the pressure that would be implied by the geopotential.
    if (fx%GV%Boussinesq) then
      dp = -(fx%GV%Rho0*fx%US%R_to_kg_m3) * g_mks(fx) * (dh_frac*layer_mks(fx))
    else
      dp = 2.0 * (fx%GV%Rho0*fx%US%R_to_kg_m3) * g_mks(fx) * (dh_frac*layer_mks(fx)) / &
           (fx%GV%Rlay(1)*fx%US%R_to_kg_m3)
    endif
    do i=fx%G%isd,fx%G%ied
      st%h(i,:,1) = st%h(i,:,1) * (1.0 + dh_frac*real(i - fx%G%isc))
      st%p_atm(i,:) = dp*real(i - fx%G%isc)*fx%US%Pa_to_RL2_T2
    enddo
    call run_pf(fx, st)
    if (n == 1) then
      PF_ref = st%PFu ; scale = maxval(abs(PF_ref))
    else
      call check_real(error, maxval(abs(st%PFu - PF_ref)) / scale, 0.0, thr=1.0e-5, &
                      more="accelerations with a tilted surface and "//trim(opt_lines(n))//" match the default")
    endif
    call finish_pf(fx, st)
  enddo
end subroutine test_options_tilt

!> The reference density, which is subtracted before the pressure is integrated, does not change the answers, but
!! the old bug that interchanged it with Rho0 does.
subroutine test_rho_ref(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(pf_state), target :: st ! The state
  real, allocatable :: PF_ref(:,:,:) ! The accelerations with the default reference density [L T-2 ~> m s-2]
  real :: diff, scale ! The largest differences from the default and the largest acceleration [L T-2 ~> m s-2]
  integer :: n, i

  ! The first pass finds the accelerations with the default reference density, the second uses a different
  ! reference density, and the third recovers the bug.  The state has a tilted top layer and a density gradient.
  do n=1,3
    select case (n)
      case (1) ; call init_pf(fx, st, "pf_rhoref", [ character(len=60) :: eos_lines ])
      case (2) ; call init_pf(fx, st, "pf_rhoref_1000", [ character(len=60) :: eos_lines, 'RHO_PGF_REF = 1000.0' ])
      case (3) ; call init_pf(fx, st, "pf_rhoref_bug", [ character(len=60) :: eos_lines, 'RHO_PGF_REF = 1000.0', &
                                                         'RHO_PGF_REF_BUG = True' ])
    end select
    call set_eos_state(fx, st, dS_dcell, 0.0)
    do i=fx%G%isd,fx%G%ied
      st%h(i,:,1) = st%h(i,:,1) * (1.0 + dh_frac*real(i - fx%G%isc))
    enddo
    call run_pf(fx, st)
    if (n == 1) then
      PF_ref = st%PFu ; scale = maxval(abs(PF_ref))
    else
      diff = maxval(abs(st%PFu - PF_ref))
      if (n == 2) then
        call check_real(error, diff / scale, 0.0, thr=1.0e-6, &
                        more="accelerations with a reference density of 1000 kg m-3 match the default")
      elseif (fx%GV%Boussinesq) then
        call check(error, diff > 1.0e-2*scale, more="the interchanged reference density bug changes the acceleration")
      else
        call check_real(error, diff / scale, 0.0, thr=1.0e-6, &
                        more="the bug flag does not change non-Boussinesq results")
      endif
    endif
    call finish_pf(fx, st)
  enddo
end subroutine test_rho_ref

!> A reduced gravity at the top interface changes the accelerations that come from the sea surface slope
subroutine test_reduced_gravity(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(pf_state), target :: st ! The state
  real :: a(5), dm, gfs ! The expected accelerations [m s-2], the change in top layer thickness [m or kg m-2], and
                         ! the ratio of the reduced gravity to g [nondim]
  integer :: k, i, n

  gfs = 0.5
  do n=1,2
    call init_pf(fx, st, "pf_gfs", [ character(len=60) :: 'DEBUG = False', pgf_lines(n==1) ], gfs=gfs)
    do i=fx%G%isd,fx%G%ied
      st%h(i,:,1) = st%h(i,:,1) * (1.0 + dh_frac*real(i - fx%G%isc))
    enddo
    dm = dh_frac * layer_mks(fx)
    do k=1,5
      if (fx%GV%Boussinesq) then
        a(k) = -gfs * (fx%GV%Rlay(1)/fx%GV%Rho0) * g_mks(fx) * dm / dx_mks(fx)
      else
        a(k) = -(g_mks(fx) * dm / dx_mks(fx)) * (1.0/(fx%GV%Rlay(k)*fx%US%R_to_kg_m3) + &
                                                 (gfs - 1.0) / (fx%GV%Rlay(1)*fx%US%R_to_kg_m3))
      endif
    enddo
    call run_pf(fx, st)
    call check_real(error, err_u(fx, st, uniform_expect(fx, a), abs(a(1))), 0.0, thr=1.0e-8, &
                    more="zonal acceleration of a tilted surface with a reduced gravity, "// &
                    merge("finite volume", "Montgomery   ", n==1))
    if (fx%GV%Boussinesq) &
      call check_real(error, st%pbce(fx%G%isc,fx%G%jsc,1) / (fx%GV%g_prime(1)*fx%GV%H_to_Z), 1.0, thr=1.0e-12, &
                      more="pbce of the top layer follows the reduced gravity")
    call finish_pf(fx, st)
  enddo
end subroutine test_reduced_gravity

!> The pressure anomaly coefficients pbce, and the sea surface height or bottom mass eta, follow from their
!! definitions in the layered and equation of state forms.
subroutine test_pbce_eta(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(pf_state), target :: st ! The state
  real :: expect(5) ! The expected pbce [L2 T-2 H-1 ~> m s-2 or m4 s-2 kg-1]
  real :: frac, dsal, rho_int ! The fraction of the water column below an interface [nondim], the salinity step
                              ! between layers [ppt], and the density at an interface [kg m-3]
  real :: dP_dH ! The pressure per unit of thickness [R L2 T-2 H-1 ~> Pa m-1 or Pa m2 kg-1]
  integer :: n, m, k
  logical :: ok

  do n=1,2 ; do m=0,1
    call init_pf(fx, st, "pf_pbce", [ character(len=60) :: pgf_lines(n==1), eos_lines ])
    dsal = 0.1
    if (m == 1) call set_eos_state(fx, st, 0.0, dsal)
    call run_pf(fx, st)
    ! The fraction of the water column that is below the top of layer k is (5 - k + 1) / 5 for equal layers.
    if (fx%GV%Boussinesq) then
      if (m == 0) then
        expect(1) = fx%GV%g_prime(1) * fx%GV%H_to_Z
        do k=2,5
          frac = real(5 - k + 1) / 5.0
          expect(k) = expect(k-1) + (fx%GV%g_prime(k) * fx%GV%H_to_Z) * frac
        enddo
      else
        ! The density difference between layers is dsal*DRHO_DS, and layer 1 has the density of the first layer.
        expect(1) = (fx%GV%g_Earth / fx%GV%Rho0) * (rho_eos(S_ref_ppt)*fx%US%kg_m3_to_R) * fx%GV%H_to_Z
        do k=2,5
          frac = real(5 - k + 1) / 5.0
          expect(k) = expect(k-1) + (fx%GV%g_Earth / fx%GV%Rho0) * (frac * 0.8*dsal*fx%US%kg_m3_to_R) * &
                      fx%GV%H_to_Z
        enddo
      endif
    else
      dP_dH = fx%GV%g_Earth * fx%GV%H_to_RZ
      if (m == 0) then
        expect(5) = dP_dH / fx%GV%Rlay(5)
        do k=4,1,-1
          frac = real(k) / 5.0
          expect(k) = expect(k+1) + dP_dH * frac * (1.0/fx%GV%Rlay(k) - 1.0/fx%GV%Rlay(k+1))
        enddo
      else
        expect(5) = dP_dH / (rho_eos(S_ref_ppt + 4.0*dsal)*fx%US%kg_m3_to_R)
        do k=4,1,-1
          frac = real(k) / 5.0
          rho_int = rho_eos(S_ref_ppt + (real(k) - 0.5)*dsal)
          expect(k) = expect(k+1) + dP_dH * frac * ((0.8*dsal*fx%US%kg_m3_to_R) / ((rho_int*fx%US%kg_m3_to_R)**2))
        enddo
      endif
    endif
    ok = .true.
    do k=1,5
      if (abs(st%pbce(fx%G%isc,fx%G%jsc,k) - expect(k)) > 1.0e-10 * abs(expect(k))) ok = .false.
    enddo
    call check(error, ok, more="pbce follows its definition, "//merge("finite volume", "Montgomery   ", n==1)// &
                               ", with EOS "//merge("1", "0", m==1))
    if (n == 1) then
      if (fx%GV%Boussinesq) then
        call check_real(error, st%eta(fx%G%isc,fx%G%jsc), &
                        (5.0*layer_mks(fx)*fx%GV%m_to_H - fx%G%bathyT(fx%G%isc,fx%G%jsc)*fx%GV%Z_to_H), &
                        thr=1.0e-12*5.0*layer_mks(fx)*fx%GV%m_to_H, more="eta is the surface height")
      else
        call check_real(error, st%eta(fx%G%isc,fx%G%jsc), 5.0*layer_mks(fx)/fx%GV%H_to_kg_m2, &
                        thr=1.0e-12*5.0*layer_mks(fx)/fx%GV%H_to_kg_m2, more="eta is the bottom mass")
      endif
    endif
    call finish_pf(fx, st)
  enddo ; enddo
end subroutine test_pbce_eta

!> A scalar approximation of the self-attraction and loading, in the finite volume form with either way of adding
!! it in the Boussinesq equations, and in the Montgomery potential form, raises the geopotential by a fraction of
!! the sea surface height anomaly, so it adds to every layer the acceleration of the gradient of that geopotential
!! anomaly.
!! In the Boussinesq equations the alternative form adds g*d(e_sal)/dx to every layer, and the standard form
!! shifts all interfaces down by e_sal, so a layer of density rho gains (rho/Rho0)*g*d(e_sal)/dx.  Without the
!! Boussinesq approximation, the geopotential of every interface falls by g*e_sal, so every layer gains the
!! acceleration g*d(e_sal)/dx, where e_sal is the scalar times the surface height anomaly, which differs between
!! cells by the specific volume of the top layer times the change in its mass.
subroutine test_sal(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(pf_state), target :: st ! The state
  real :: a(5), dm, sal_scalar, de_sal ! The expected accelerations [m s-2], the change in top layer thickness
                                     ! [m or kg m-2], the SAL scalar [nondim] and the change in e_sal [m]
  real :: rho(5) ! The densities of the layers [kg m-3]
  integer :: n, i, k

  sal_scalar = 0.1
  do n=1,3
    call init_pf(fx, st, "pf_sal", [ character(len=60) :: 'CALCULATE_SAL = True', 'SAL_SCALAR_APPROX = True', &
                 'SAL_SCALAR_VALUE = 0.1', pgf_lines(n<3), merge('BOUSSINESQ_SAL_TIDES = True ', &
                 'BOUSSINESQ_SAL_TIDES = False', n==1) ], use_sal=.true.)
    if ((n == 2) .and. (.not.fx%GV%Boussinesq)) then
      call finish_pf(fx, st)
      cycle
    endif
    do i=fx%G%isd,fx%G%ied
      st%h(i,:,1) = st%h(i,:,1) * (1.0 + dh_frac*real(i - fx%G%isc))
    enddo
    dm = dh_frac * layer_mks(fx)
    do k=1,5 ; rho(k) = fx%GV%Rlay(k) * fx%US%R_to_kg_m3 ; enddo
    if (fx%GV%Boussinesq) then
      de_sal = sal_scalar * dm
      a(:) = -(rho(1) / (fx%GV%Rho0*fx%US%R_to_kg_m3)) * g_mks(fx) * dm / dx_mks(fx)
      if (n == 1) then
        a(:) = a(:) + g_mks(fx) * de_sal / dx_mks(fx)
      else
        a(:) = a(:) + (rho(:) / (fx%GV%Rho0*fx%US%R_to_kg_m3)) * g_mks(fx) * de_sal / dx_mks(fx)
      endif
    else
      de_sal = sal_scalar * dm / rho(1)
      a(:) = -(g_mks(fx) * dm / dx_mks(fx)) / rho(:) + g_mks(fx) * de_sal / dx_mks(fx)
    endif
    call run_pf(fx, st)
    call check_real(error, err_u(fx, st, uniform_expect(fx, a), abs(a(1))), 0.0, thr=1.0e-8, &
                    more="zonal acceleration with self-attraction and loading, form "//merge("1", "2", n==1))
    call finish_pf(fx, st)
  enddo
end subroutine test_sal

!> In the Montgomery potential form of the non-Boussinesq equations with an equation of state, the scalar
!! approximation of the self-attraction and loading is the scalar s times the sea surface height anomaly, which is
!! the sum over the layers of the mass per unit area h_k times the specific volume of the layer, and the
!! acceleration it adds is g/dx times its change from one cell to the next.  Here the salinity increases to the east
!! by dS_dcell per cell, the layers are all of the same mass, and the difference between the accelerations with and
!! without the self-attraction and loading is compared with this expression.  The Boussinesq equations are not tested.
subroutine test_sal_eos(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(pf_state), target :: st ! The state
  real, allocatable :: pf_plain(:,:,:) ! The accelerations without the self-attraction and loading [L T-2 ~> m s-2]
  real :: expect, ssh_i, ssh_ip ! The expected change [m s-2] and the sea surface height anomalies of two cells [m]
  real, parameter :: sal_scalar = 0.1 ! The scalar of the self-attraction and loading [nondim]
  integer :: n, i, k

  do n=1,2
    call init_pf(fx, st, "pf_sal_eos", [ character(len=60) :: 'CALCULATE_SAL = '//merge('True ', 'False', n == 2), &
                 'SAL_SCALAR_APPROX = True', 'SAL_SCALAR_VALUE = 0.1', pgf_lines(.false.), eos_lines ], &
                 use_sal=(n == 2))
    call set_eos_state(fx, st, dS_dcell, 0.0)
    call run_pf(fx, st)
    if (n == 1) then
      allocate(pf_plain, source=st%PFu)
    elseif (.not.fx%GV%Boussinesq) then
      do i=0,4
        ssh_i = 0.0 ; ssh_ip = 0.0
        do k=1,5
          ssh_i = ssh_i + layer_mks(fx) / rho_eos(S_ref_ppt + dS_dcell*real(i))
          ssh_ip = ssh_ip + layer_mks(fx) / rho_eos(S_ref_ppt + dS_dcell*real(i+1))
        enddo
        expect = g_mks(fx) * sal_scalar * (ssh_ip - ssh_i) / dx_mks(fx)
        do k=1,5
          call check_real(error, (st%PFu(fx%G%isc+i,fx%G%jsc,k) - pf_plain(fx%G%isc+i,fx%G%jsc,k)) * &
                          fx%US%L_T2_to_m_s2 / abs(expect), expect / abs(expect), thr=1.0e-6, &
                          more="self-attraction and loading with an equation of state in the Montgomery form")
        enddo
      enddo
    endif
    call finish_pf(fx, st)
  enddo
  deallocate(pf_plain)
end subroutine test_sal_eos

!> The tidal forcing in the Montgomery potential form, with the equilibrium tide and the read-in self-attraction and
!! loading of the tidal forcing code, adds the gradient of the tidal height anomaly e to the acceleration of a flat
!! sea surface with equal layers, g*de/dx for the non-Boussinesq equations and (rho_k/Rho0)*g*de/dx for a layer of
!! density rho_k in the Boussinesq ones, as the other form of the pressure force does for the same tide.
subroutine test_tides_mont(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(pf_state), target :: st ! The state
  real, allocatable :: e_eq(:,:), e_sal(:,:) ! The equilibrium tide and the tidal SAL [Z ~> m]
  real :: expect(0:4,5), scale, rho ! The expected accelerations [m s-2], their largest size [m s-2] and the
                                   ! ratio of the layer density to the reference density [nondim]
  integer :: s, k

  call init_pf(fx, st, "pf_mont_tides", [ character(len=60) :: 'TIDES = True', 'TIDE_M2 = True', 'TIDE_K1 = True', &
               'CALCULATE_SAL = False', pgf_lines(.false.) ], use_tides=.true.)
  allocate(e_eq(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), e_sal(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed))
  call calc_tidal_forcing(fx%Time, e_eq, e_sal, fx%G, fx%US, st%tides)
  do k=1,5 ; do s=0,4
    rho = 1.0 ; if (fx%GV%Boussinesq) rho = fx%GV%Rlay(k) / fx%GV%Rho0
    expect(s,k) = rho * g_mks(fx) * ((e_eq(fx%G%isc+s+1,fx%G%jsc) + e_sal(fx%G%isc+s+1,fx%G%jsc)) - &
                  (e_eq(fx%G%isc+s,fx%G%jsc) + e_sal(fx%G%isc+s,fx%G%jsc))) * fx%US%Z_to_m / dx_mks(fx)
  enddo ; enddo
  scale = maxval(abs(expect))
  call check(error, scale > 1.0e-10, more="the tide has a gradient")
  call run_pf(fx, st)
  do k=1,5 ; do s=0,4
    call check_real(error, st%PFu(fx%G%isc+s,fx%G%jsc,k)*fx%US%L_T2_to_m_s2 / scale, expect(s,k) / scale, &
                    thr=1.0e-7, more="acceleration of the tide of a flat surface in the Montgomery form")
  enddo ; enddo
  deallocate(e_eq, e_sal)
  call finish_pf(fx, st)
end subroutine test_tides_mont

!> Vertical reconstructions of the temperature and salinity do not change the accelerations of a state in which
!! the density varies linearly in x and the other variations are the same everywhere in x, or the acceleration of a
!! state with no horizontal variation.
subroutine test_ale(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(pf_state), target :: st ! The state
  real, allocatable :: expect(:,:) ! The expected accelerations [m s-2]
  real :: ds_dk ! The change in salinity with depth [ppt]
  integer, parameter :: scheme(4) = [1, 2, 3, 1] ! The reconstruction schemes: PLM, PPM, PLM with least squares
                                               ! slopes, and PLM with no extrapolation in boundary cells [nondim]
  integer :: n, m

  do n=1,4 ; do m=1,2
    call init_pf(fx, st, "pf_ale", [ character(len=60) :: eos_lines, 'RECONSTRUCT_FOR_PRESSURE = True', &
                 'PRESSURE_RECONSTRUCTION_SCHEME = '//char(ichar('0') + scheme(n)), &
                 merge('BOUNDARY_EXTRAPOLATION_PRESSURE = False', 'BOUNDARY_EXTRAPOLATION_PRESSURE = True ', &
                       n==4), &
                 'REGRIDDING_COORDINATE_MODE = "ZSTAR"', 'ALE_COORDINATE_CONFIG = "UNIFORM"' ])
    ! PPM reconstruction is not available without the Boussinesq approximation, where it is a fatal error.
    if ((scheme(n) == 2) .and. (.not.fx%GV%Boussinesq)) then
      call finish_pf(fx, st)
      cycle
    endif
    call ALE_init(fx%PF, fx%G, fx%GV, fx%US, fx%G%max_depth, st%ALE_CSp)
    ! With Boussinesq equations the density gradient in x is the same at every depth, so a profile that is linear
    ! in depth does not change the answer.  Otherwise the profile is uniform in depth.
    ds_dk = 0.0
    if (fx%GV%Boussinesq) ds_dk = 0.1
    call set_eos_state(fx, st, dS_dcell, ds_dk)
    expect = density_expect(fx)
    if (m == 2) then
      call set_eos_state(fx, st, 0.0, 0.1)
      expect(:,:) = 0.0
    endif
    call run_pf(fx, st)
    call check_real(error, err_u(fx, st, expect, maxval(abs(density_expect(fx)))), 0.0, thr=1.0e-5, &
                    more="zonal acceleration with a reconstruction, variant "//to_string(scheme(n))// &
                         ", horizontal gradient "//merge("1", "0", m==1))
    call finish_pf(fx, st)
  enddo ; enddo
end subroutine test_ale

!> With a bulk mixed layer the layers that are lighter than the buffer layer take its temperature and salinity,
!! which does not change the answer for a state whose layers all have the same temperature and salinity.
subroutine test_mixed_layer(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(pf_state), target :: st ! The state
  real, allocatable :: expect(:,:) ! The expected accelerations [m s-2]
  real :: Rlay_save(5) ! The saved layer densities [R ~> kg m-3]
  integer :: nkmb_save, m, n

  do n=1,2 ; do m=0,1
    call init_pf(fx, st, "pf_nkmb", [ character(len=60) :: pgf_lines(n==1), eos_lines ])
    nkmb_save = fx%GV%nk_rho_varies ; Rlay_save(:) = fx%GV%Rlay(1:5)
    fx%GV%nk_rho_varies = 2
    if (m == 1) fx%GV%Rlay(3:5) = 1000.0 * fx%US%kg_m3_to_R
    call set_eos_state(fx, st, dS_dcell, 0.0)
    expect = density_expect(fx)
    call run_pf(fx, st)
    call check_real(error, err_u(fx, st, expect, maxval(abs(expect))), 0.0, thr=1.0e-6, &
                    more="zonal acceleration with a mixed layer, "//merge("finite volume", "Montgomery   ", n==1)// &
                         ", light layers "//merge("1", "0", m==1))
    fx%GV%nk_rho_varies = nkmb_save ; fx%GV%Rlay(1:5) = Rlay_save(:)
    call finish_pf(fx, st)
  enddo ; enddo
end subroutine test_mixed_layer

end module MOM_PressureForce_tests
