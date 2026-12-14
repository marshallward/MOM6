! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the neutral diffusion of a tracer between the columns of a small model grid: reading the
!! run-time parameters, finding the neutral surfaces between the columns (neutral_diffusion_calc_coeffs)
!! and updating a tracer (neutral_diffusion).
!!
!! The model state is a horizontal (4 x 3 point) array of 5-layer columns on the grid of the test
!! fixture, with a linear equation of state, rho = 1000 - 0.2 T + 0.8 S [kg m-3], whose density depends
!! only on T when S is uniform.  The cell faces on the boundary of the domain are closed, so the tracer
!! content is conserved.  With a diffusivity-times-time-step of Coef (in m2) on every open face and the
!! cell area A, a face that connects layers with an effective thickness equal to the layer thickness moves
!! a fraction alpha = Coef/A of the difference in concentration between the two cells, in the same way as
!! one explicit step of the horizontal diffusion equation, and this gives the expected values below.
!! All of the quantities that are compared with hand-calculated values are converted to MKS units,
!! so these tests also check the dimensional consistency of the module when run with rescaled units.
module MOM_neutral_diffusion_3d_tests

use MOM_CVMix_KPP, only : KPP_CS
use MOM_diabatic_driver, only : diabatic_CS
use MOM_EOS, only : EOS_type, EOS_init
use MOM_neutral_diffusion, only : neutral_diffusion_CS, neutral_diffusion_init, neutral_diffusion_end
use MOM_neutral_diffusion, only : neutral_diffusion_calc_coeffs, neutral_diffusion, compute_tapering_coeffs
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_tracer_registry, only : tracer_registry_type, register_tracer, tracer_registry_end
use MOM_variables, only : vertvisc_type
use testdrive, only : error_type, new_unittest, to_string, unittest_type
use MOM_testdrive_utils, only : check, check_real, check_real_array

implicit none ; private

public :: collect_tests
! These are shared with the tests of the diagnostics in MOM_neutral_diffusion_diags_tests.
public :: ndiff_case_type, case_init, case_step, case_end, set_state, bump_change, domain_values, tracer_content

!> The number of combinations of the run-time options of the neutral diffusion that are tested
integer, parameter :: n_cfg = 9

!> The model state and neutral diffusion control structure for one test
type :: ndiff_case_type
  type(test_fixture_type) :: fx !< The grid, parameters and unit scaling
  type(EOS_type) :: EOS !< The equation of state
  type(neutral_diffusion_CS), pointer :: CS => NULL() !< The neutral diffusion control structure
  type(tracer_registry_type), pointer :: Reg => NULL() !< The tracer registry
  type(vertvisc_type) :: visc !< The viscosities, of which only the boundary layer depth is used
  real, allocatable :: h(:,:,:)   !< Layer thicknesses [H ~> m or kg m-2]
  real, allocatable :: T(:,:,:)   !< Potential temperature [C ~> degC]
  real, allocatable :: S(:,:,:)   !< Salinity [S ~> ppt]
  real, allocatable :: tr(:,:,:)  !< The tracer concentration [conc]
  real, allocatable :: Coef_x(:,:,:) !< dt * Kh * dy / dx at u-points [L2 ~> m2]
  real, allocatable :: Coef_y(:,:,:) !< dt * Kh * dx / dy at v-points [L2 ~> m2]
  real :: dt !< The time step [T ~> s]
  real :: Coef_m2 = 1.0e8 !< The diffusivity times the time step on an open face [m2]
  real, allocatable :: p_surf(:,:) !< An optional surface pressure [R L2 T-2 ~> Pa]
end type ndiff_case_type

contains

!> Collect the neutral diffusion tests.
subroutine collect_tests(testsuite)
  type(unittest_type), allocatable, intent(out) :: testsuite(:) !< The tests

  testsuite = [ &
      new_unittest("neutral diffusion is off by default", test_init_off), &
      new_unittest("initialization options", test_init_options), &
      new_unittest("tapering coefficients", test_tapering_coeffs), &
      new_unittest("horizontally uniform columns", test_uniform_columns), &
      new_unittest("tracer anomaly with flat neutral surfaces", test_flat_bump), &
      new_unittest("tracer anomaly with surfaces tilted in x", test_sloped_bump_x), &
      new_unittest("tracer anomaly with surfaces tilted in y", test_sloped_bump_y), &
      new_unittest("tracer equal to temperature on tilted surfaces", test_tracer_is_T), &
      new_unittest("conservation of tracer content", test_conservation), &
      new_unittest("surface pressure with a linear equation of state", test_surface_pressure), &
      new_unittest("vertical structure of the diffusivity", test_vert_struct), &
      new_unittest("forms of the density difference", test_delta_rho_form), &
      new_unittest("tapering in the boundary layer", test_tapering_step), &
      new_unittest("interior-only diffusion with a boundary layer scheme", test_interior_only), &
      new_unittest("underflow of the tracer concentration", test_underflow), &
      new_unittest("neutral diffusion end", test_end) &
      ]
end subroutine collect_tests

!> The run-time parameters of configuration ic, which are continuous or discontinuous reconstructions of
!! T and S with various remapping schemes, neutral position methods and other options.
function config_lines(ic) result(lines)
  integer, intent(in) :: ic !< The configuration number, from 1 to n_cfg
  character(len=60), allocatable :: lines(:) !< Lines of run-time parameters

  select case (ic)
    case (1) ; lines = [character(len=60) :: 'NDIFF_CONTINUOUS = True']
    case (2) ; lines = [character(len=60) :: 'NDIFF_CONTINUOUS = False', 'NDIFF_REMAPPING_SCHEME = "PLM"']
    case (3) ; lines = [character(len=60) :: 'NDIFF_CONTINUOUS = False', 'NDIFF_REMAPPING_SCHEME = "PPM_H4"']
    case (4) ; lines = [character(len=60) :: 'NDIFF_CONTINUOUS = False', 'NDIFF_REMAPPING_SCHEME = "PPM_H4"', &
                                              'NEUTRAL_POS_METHOD = 1']
    case (5) ; lines = [character(len=60) :: 'NDIFF_CONTINUOUS = False', 'NDIFF_REMAPPING_SCHEME = "PLM"', &
                                              'NEUTRAL_POS_METHOD = 2']
    case (6) ; lines = [character(len=60) :: 'NDIFF_CONTINUOUS = False', &
                                              'NDIFF_REMAPPING_SCHEME = "PQM_IH4IH3"', &
                                              'NDIFF_BOUNDARY_EXTRAP = True']
    case (7) ; lines = [character(len=60) :: 'NDIFF_CONTINUOUS = True', 'NDIFF_ANSWER_DATE = 20240101']
    case (8) ; lines = [character(len=60) :: 'NDIFF_CONTINUOUS = True', 'NDIFF_REF_PRES = 2.0e7']
    case default ; lines = [character(len=60) :: 'NDIFF_CONTINUOUS = False', 'NDIFF_REMAPPING_SCHEME = "PLM"', &
                                                  'REMAPPING_ANSWER_DATE = 20181231']
  end select
end function config_lines

!> A short description of configuration ic for the messages from failed checks
function config_name(ic) result(name)
  integer, intent(in) :: ic !< The configuration number, from 1 to n_cfg
  character(len=:), allocatable :: name !< The description
  character(len=60), allocatable :: lines(:) ! The run-time parameters of this configuration
  integer :: n ! An index of the parameters

  lines = config_lines(ic)
  name = "configuration "//to_string(ic)//" ("
  do n = 1, size(lines)
    name = name//trim(lines(n))//merge("; ", ") ", n < size(lines))
  enddo
end function config_name

!> Set up the grid, equation of state and neutral diffusion for a test, with the neutral diffusion
!! parameters of configuration ic and any extra parameters, and allocate the model state.
!! The thicknesses, temperature, salinity and tracer are filled with the default state, which has
!! uniform layer thicknesses of 20 m, T = 20 - 2*k degC, S = 35 ppt and no tracer.
subroutine case_init(nc, name, ic, extra, ok, underflow, diab)
  type(ndiff_case_type), target, intent(inout) :: nc !< The test case
  character(len=*),           intent(in)  :: name  !< A name for the test, used for the parameter file
  integer,                    intent(in)  :: ic    !< The configuration number
  character(len=*), optional, intent(in)  :: extra(:) !< Extra lines of run-time parameters
  logical,                    intent(out) :: ok    !< The value returned by neutral_diffusion_init
  real,             optional, intent(in)  :: underflow !< A concentration below which the tracer is
                                                   !! set to zero, by default 0 [conc]
  type(diabatic_CS), optional, target, intent(in) :: diab !< A diabatic control structure that gives the boundary
                                                   !! layer scheme, by default there is none
  ! Local variables
  type(diabatic_CS), pointer :: diabatic_CSp => NULL() ! No diabatic control structure is needed by default
  character(len=60), allocatable :: lines(:) ! The run-time parameters for this test
  character(len=60) :: full_name ! The name of the test and configuration
  integer :: isd, ied, jsd, jed, IsdB, IedB, JsdB, JedB, nk, i, j, k ! Array bounds and indices

  lines = [character(len=60) :: 'USE_NEUTRAL_DIFFUSION = True', 'EQN_OF_STATE = "LINEAR"', &
                                 'DRHO_DT = -0.2', 'DRHO_DS = 0.8']
  lines = [lines, config_lines(ic)]
  if (present(extra)) lines = [lines, [character(len=60) :: extra]]
  write(full_name, '(a,"_",i0)') trim(name), ic
  call test_fixture_init(nc%fx, trim(full_name), lines)
  call EOS_init(nc%fx%PF, nc%EOS, nc%fx%US)
  if (present(diab)) diabatic_CSp => diab
  ok = neutral_diffusion_init(nc%fx%Time, nc%fx%G, nc%fx%GV, nc%fx%US, nc%fx%PF, nc%fx%diag, nc%EOS, &
                              diabatic_CSp, nc%CS)

  isd = nc%fx%G%isd ; ied = nc%fx%G%ied ; jsd = nc%fx%G%jsd ; jed = nc%fx%G%jed
  IsdB = nc%fx%G%IsdB ; IedB = nc%fx%G%IedB ; JsdB = nc%fx%G%JsdB ; JedB = nc%fx%G%JedB
  nk = nc%fx%GV%ke
  allocate(nc%h(isd:ied,jsd:jed,nk), nc%T(isd:ied,jsd:jed,nk), nc%S(isd:ied,jsd:jed,nk))
  allocate(nc%tr(isd:ied,jsd:jed,nk), source=0.0)
  allocate(nc%Coef_x(IsdB:IedB,jsd:jed,nk+1), source=0.0)
  allocate(nc%Coef_y(isd:ied,JsdB:JedB,nk+1), source=0.0)
  do j = jsd, jed ; do I = IsdB, IedB
    if (nc%fx%G%mask2dCu(I,j) > 0.0) nc%Coef_x(I,j,:) = nc%Coef_m2 * nc%fx%US%m_to_L**2
  enddo ; enddo
  do J = JsdB, JedB ; do i = isd, ied
    if (nc%fx%G%mask2dCv(i,J) > 0.0) nc%Coef_y(i,J,:) = nc%Coef_m2 * nc%fx%US%m_to_L**2
  enddo ; enddo
  nc%dt = 1000.0 * nc%fx%US%s_to_T

  call set_state(nc, 1, 1)

  allocate(nc%Reg)
  call register_tracer(nc%tr, nc%Reg, nc%fx%PF, nc%fx%G%HI, nc%fx%GV, name="tr", underflow_conc=underflow)
end subroutine case_init

!> Set the layer thicknesses and the temperature and salinity of the state of a test case.
!! The salinity is always 35 ppt.
subroutine set_state(nc, h_mode, T_mode)
  type(ndiff_case_type), intent(inout) :: nc !< The test case
  integer, intent(in) :: h_mode !< 1 for layer thicknesses of 20 m, 2 for thicknesses of 10, 15, 20, 25 and 30 m,
                                !! 3 for thicknesses that vary irregularly with position
  integer, intent(in) :: T_mode !< 1 for T = 20 - 2*k degC, 2 for T = 40 - 2*(k + i - isc) degC so that
                                !! isotherms descend by one layer for each column in x, 3 for the same
                                !! with j in place of i
  integer :: i, j, k ! Indices
  real :: h_m ! The layer thickness [m]
  real :: T_degC ! The temperature [degC]

  do k = 1, nc%fx%GV%ke ; do j = nc%fx%G%jsd, nc%fx%G%jed ; do i = nc%fx%G%isd, nc%fx%G%ied
    select case (h_mode)
      case (1) ; h_m = 20.0
      case (2) ; h_m = 5.0 * (k + 1)
      case default ; h_m = 10.0 + 4.0*k + 3.0*real(modulo(2*i + 5*j + k, 4))
    end select
    select case (T_mode)
      case (1) ; T_degC = 20.0 - 2.0*k
      case (2) ; T_degC = 40.0 - 2.0*(k + (i - nc%fx%G%isc))
      case default ; T_degC = 40.0 - 2.0*(k + (j - nc%fx%G%jsc))
    end select
    nc%h(i,j,k) = h_m * nc%fx%GV%m_to_H
    nc%T(i,j,k) = T_degC * nc%fx%US%degC_to_C
    nc%S(i,j,k) = 35.0 * nc%fx%US%ppt_to_S
  enddo ; enddo ; enddo
end subroutine set_state

!> Find the neutral surfaces from the thickness, temperature and salinity of a test case, and use
!! them to diffuse its tracer by one step.
subroutine case_step(nc)
  type(ndiff_case_type), target, intent(inout) :: nc !< The test case

  if (allocated(nc%p_surf)) then
    call neutral_diffusion_calc_coeffs(nc%fx%G, nc%fx%GV, nc%fx%US, nc%h, nc%T, nc%S, nc%visc, nc%CS, &
                                       p_surf=nc%p_surf)
  else
    call neutral_diffusion_calc_coeffs(nc%fx%G, nc%fx%GV, nc%fx%US, nc%h, nc%T, nc%S, nc%visc, nc%CS)
  endif
  call neutral_diffusion(nc%fx%G, nc%fx%GV, nc%h, nc%Coef_x, nc%Coef_y, nc%dt, nc%Reg, nc%fx%US, nc%CS)
end subroutine case_step

!> Release the structures of a test case
subroutine case_end(nc)
  type(ndiff_case_type), intent(inout) :: nc !< The test case

  call neutral_diffusion_end(nc%CS)
  call tracer_registry_end(nc%Reg)
  call test_fixture_end(nc%fx)
  deallocate(nc%h, nc%T, nc%S, nc%tr, nc%Coef_x, nc%Coef_y)
  if (allocated(nc%p_surf)) deallocate(nc%p_surf)
end subroutine case_end

!> The tracer content, the sum of thickness times concentration times area over the computational
!! domain [conc m3]
real function tracer_content(nc)
  type(ndiff_case_type), intent(in) :: nc !< The test case
  integer :: i, j, k ! Indices

  tracer_content = 0.0
  do k = 1, nc%fx%GV%ke ; do j = nc%fx%G%jsc, nc%fx%G%jec ; do i = nc%fx%G%isc, nc%fx%G%iec
    tracer_content = tracer_content + (nc%h(i,j,k) * nc%fx%GV%H_to_m) * nc%tr(i,j,k) * &
                     (nc%fx%G%areaT(i,j) * nc%fx%US%L_to_m**2)
  enddo ; enddo ; enddo
end function tracer_content

!> The fraction of the tracer difference between two cells that is moved by one open face with a
!! full effective thickness, alpha = Coef/area [nondim]
real function face_fraction(nc)
  type(ndiff_case_type), intent(in) :: nc !< The test case

  face_fraction = (nc%Coef_m2 * nc%fx%US%m_to_L**2) / nc%fx%G%areaT(nc%fx%G%isc+1, nc%fx%G%jsc+1)
end function face_fraction

!> The computational-domain values of an array of the tracer, as a rank-1 array
function domain_values(nc, a) result(v)
  type(ndiff_case_type), intent(in) :: nc !< The test case
  real, intent(in) :: a(nc%fx%G%isd:,nc%fx%G%jsd:,:) !< An array on the data domain [A]
  real, allocatable :: v(:) !< The values in the computational domain [A]

  v = reshape(a(nc%fx%G%isc:nc%fx%G%iec, nc%fx%G%jsc:nc%fx%G%jec, :), [size(a,3) * &
              (nc%fx%G%iec - nc%fx%G%isc + 1) * (nc%fx%G%jec - nc%fx%G%jsc + 1)])
end function domain_values

!> An array of the expected change in the tracer from a unit anomaly at the interior point (isc+1, jsc+1) of
!! layer kb, with the given layer and offset of the layer that each of the four neighboring columns, in the
!! order west, east, south and north, takes its flux from.  The anomaly loses alpha for each connection.
function bump_change(nc, kb, k_nb) result(d)
  type(ndiff_case_type), intent(in) :: nc !< The test case
  integer, intent(in) :: kb !< The layer of the tracer anomaly
  integer, intent(in) :: k_nb(4) !< The layer in each of the west, east, south and north columns that is
                                 !! connected by neutral surfaces to layer kb of the central column
  real, allocatable :: d(:,:,:) !< The expected change in tracer concentration [conc]
  real :: alpha ! The fraction of the tracer difference that is moved by each connection [nondim]
  integer :: i0, j0 ! The location of the anomaly

  alpha = face_fraction(nc)
  i0 = nc%fx%G%isc + 1 ; j0 = nc%fx%G%jsc + 1
  allocate(d(nc%fx%G%isd:nc%fx%G%ied, nc%fx%G%jsd:nc%fx%G%jed, nc%fx%GV%ke), source=0.0)
  d(i0,j0,kb) = -4.0 * alpha
  d(i0-1,j0,k_nb(1)) = alpha ; d(i0+1,j0,k_nb(2)) = alpha
  d(i0,j0-1,k_nb(3)) = alpha ; d(i0,j0+1,k_nb(4)) = alpha
end function bump_change

!> The tolerance for the change in tracer where the neutral surfaces connect different layers.  Discontinuous
!! reconstructions place the surfaces exactly where the temperature of the layers match.  The continuous
!! reconstruction of T uses one-sided edge values in the layers next to the top and bottom, so T is not
!! exactly linear at the interfaces of layers 2 and 4 and the overlap of a layer with its neighbor in the next
!! column is about 12/13 of the layer, which moves up to a fifth of alpha into another layer.
real function tilt_tol(nc)
  type(ndiff_case_type), intent(in) :: nc !< The test case

  if (nc%CS%continuous_reconstruction) then
    tilt_tol = 0.2 * face_fraction(nc)
  else
    tilt_tol = 1.0e-9
  endif
end function tilt_tol

!> Neutral diffusion is off unless USE_NEUTRAL_DIFFUSION is true
subroutine test_init_off(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(EOS_type), target :: EOS ! The equation of state
  type(diabatic_CS), pointer :: diabatic_CSp => NULL() ! No diabatic control structure is needed
  type(neutral_diffusion_CS), pointer :: CS => NULL() ! The neutral diffusion control structure
  logical :: used ! The value returned by neutral_diffusion_init

  call test_fixture_init(fx, "ndiff_off")
  call EOS_init(fx%PF, EOS, fx%US)
  used = neutral_diffusion_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, EOS, diabatic_CSp, CS)
  call check(error, used, .false., more="neutral_diffusion_init returns false by default")
  call check(error, associated(CS), .false., more="no control structure is allocated when it is off")
  call test_fixture_end(fx)
end subroutine test_init_off

!> The run-time parameters set the control structure and allocate the arrays that they need
subroutine test_init_options(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(ndiff_case_type), target :: nc ! The test case
  ! The polynomial degree of the reconstruction, which is 2 (the default) for continuous reconstructions,
  ! and 1, 2 and 4 for the PLM, PPM_H4 and PQM_IH4IH3 schemes
  integer, parameter :: degree(n_cfg) = [2, 1, 2, 2, 1, 4, 2, 2, 1]
  logical :: ok ! The value returned by neutral_diffusion_init
  integer :: ic, nk ! The configuration and number of layers
  character(len=:), allocatable :: what ! The configuration description

  do ic = 1, n_cfg
    what = config_name(ic)
    call case_init(nc, "ndiff_init", ic, ok=ok)
    nk = nc%fx%GV%ke
    call check(error, ok, .true., more="neutral_diffusion_init returns true for "//what)
    call check(error, associated(nc%CS), .true., more="control structure allocated for "//what)
    call check(error, associated(nc%CS%EOS), .true., more="EOS pointer set for "//what)
    call check(error, nc%CS%deg, degree(ic), more="polynomial degree for "//what)
    call check(error, nc%CS%ndiff_answer_date, merge(20240101, 99991231, ic == 7), &
               more="NDIFF_ANSWER_DATE for "//what)
    if (ic == 1 .or. ic == 7 .or. ic == 8) then
      call check(error, nc%CS%continuous_reconstruction, .true., more="continuous reconstruction for "//what)
      call check(error, nc%CS%nsurf, 2*nk + 2, more="surfaces per column pair, continuous, for "//what)
      call check(error, allocated(nc%CS%dRdT), .true., more="dRdT allocated, continuous, for "//what)
      call check(error, allocated(nc%CS%T_i), .false., more="T_i not allocated, continuous, for "//what)
    else
      call check(error, nc%CS%continuous_reconstruction, .false., more="discontinuous reconstruction for "//what)
      call check(error, nc%CS%nsurf, 4*nk, more="surfaces per column pair, discontinuous, for "//what)
      call check(error, allocated(nc%CS%dRdT), .false., more="dRdT not allocated, discontinuous, for "//what)
      call check(error, allocated(nc%CS%T_i), .true., more="T_i allocated, discontinuous, for "//what)
      call check(error, size(nc%CS%ppoly_coeffs_T, 4), degree(ic)+1, more="polynomial coefficients for "//what)
      call check(error, nc%CS%neutral_pos_method, merge(1, merge(2, 3, ic == 5), ic == 4), &
                 more="NEUTRAL_POS_METHOD for "//what)
      if (ic /= 4) then
        call check_real(error, nc%CS%drho_tol * nc%fx%US%R_to_kg_m3, 1.0e-10, rel=.true., thr=1.0e-12, &
                        more="NDIFF_DRHO_TOL in kg m-3 for "//what)
        call check(error, nc%CS%max_iter, 10, more="NDIFF_MAX_ITER for "//what)
      endif
      call check(error, nc%CS%hard_fail_heff, .true., more="HARD_FAIL_HEFF for "//what)
      ! The remapping of a non-Boussinesq model is never older than 20230701
      call check(error, nc%CS%remap_answer_date, &
                 merge(merge(20181231, 20230701, nc%fx%GV%Boussinesq), 99991231, ic == 9), &
                 more="REMAPPING_ANSWER_DATE for "//what)
    endif
    call check(error, size(nc%CS%uPoL, 3), nc%CS%nsurf, more="u-point surface arrays for "//what)
    call check(error, size(nc%CS%vHeff, 3), nc%CS%nsurf - 1, more="v-point thickness array for "//what)
    call check(error, size(nc%CS%Tint, 3), nk + 1, more="interface temperature array for "//what)
    call check(error, allocated(nc%CS%hbl), .false., more="no boundary layer array in the interior and surface "//what)
    call check(error, allocated(nc%CS%Coef_h), .false., more="no vertical structure array for "//what)
    if (ic == 8) call check_real(error, nc%CS%ref_pres * nc%fx%US%RL2_T2_to_Pa, 2.0e7, rel=.true., thr=1.0e-12, &
                                 more="NDIFF_REF_PRES in Pa for "//what)
    if (ic == 1) call check_real(error, nc%CS%ref_pres * nc%fx%US%RL2_T2_to_Pa, -1.0, &
                                 more="NDIFF_REF_PRES default of local pressure")
    call case_end(nc)
  enddo
end subroutine test_init_options

!> Hand-calculated tapering coefficients, which are zero down to the layer containing the shallower boundary
!! layer depth, ramp up linearly through the layers to that containing the deeper depth, and are one below.
subroutine test_tapering_coeffs(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: cl(6), cr(6) ! Tapering coefficients in the left and right columns [nondim]
  real :: h20(5) ! Layer thicknesses of 20 [H ~> m]
  real :: h40(5) ! Layer thicknesses of 40 [H ~> m]

  h20(:) = 20.0 ; h40(:) = 40.0
  ! Boundary layers of 30 and 70 end in layers 2 and 4 of columns with 20-thick layers, so the coefficients
  ! are 0 for interfaces 1-2, then (k-2+1)/(4-2+2) = 1/2, 3/4 and 1 for interfaces 3-5, and 1 below.
  call compute_tapering_coeffs(6, 30.0, 70.0, cl, cr, h20, h20)
  call check_real_array(error, cl, [0., 0., 0.5, 0.75, 1., 1.], more="left tapering, boundary layers 30 and 70")
  call check_real_array(error, cr, [0., 0., 0.5, 0.75, 1., 1.], more="right tapering, boundary layers 30 and 70")
  ! The result does not depend on which column has the deeper boundary layer.
  call compute_tapering_coeffs(6, 70.0, 30.0, cl, cr, h20, h20)
  call check_real_array(error, cl, [0., 0., 0.5, 0.75, 1., 1.], more="left tapering, boundary layers 70 and 30")
  ! With 40-thick layers on the right, depths 30 and 70 end in layers 1 and 2 there, so the right coefficients
  ! are 0 for interface 1, then (k-1+1)/(2-1+2) = 2/3 and 1 for interfaces 2 and 3, and 1 below.
  call compute_tapering_coeffs(6, 30.0, 70.0, cl, cr, h20, h40)
  call check_real_array(error, cl, [0., 0., 0.5, 0.75, 1., 1.], more="left tapering, thick right layers")
  call check_real_array(error, cr, [0., 2./3., 1., 1., 1., 1.], more="right tapering, thick right layers", thr=1.0e-15)
  ! With equal boundary layers of 30 the ramp is a single step, with coefficients of 0 for interfaces 1-2 and 1 below.
  call compute_tapering_coeffs(6, 30.0, 30.0, cl, cr, h20, h20)
  call check_real_array(error, cl, [0., 0., 1., 1., 1., 1.], more="equal boundary layers of 30")
  ! A zero boundary layer is within layer 1, so only the first interface is tapered to zero.
  call compute_tapering_coeffs(6, 0.0, 0.0, cl, cr, h20, h20)
  call check_real_array(error, cr, [0., 1., 1., 1., 1., 1.], more="zero boundary layers")
  ! A boundary layer deeper than the column is in the bottom layer, so only the bottom interface is not tapered.
  call compute_tapering_coeffs(6, 200.0, 300.0, cl, cr, h20, h20)
  call check_real_array(error, cl, [0., 0., 0., 0., 0., 1.], more="boundary layers deeper than the column")
end subroutine test_tapering_coeffs

!> With horizontally uniform T, S and tracer the neutral surfaces connect each layer to the same layer of
!! its neighbor, the effective thicknesses add up to the column thickness, and the tracer does not change.
subroutine test_uniform_columns(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(ndiff_case_type), target :: nc ! The test case
  real, allocatable :: before(:,:,:) ! The tracer before the step [conc]
  logical :: ok ! The value returned by neutral_diffusion_init
  integer :: ic, i, j, k ! Indices
  real :: h_tot ! The total thickness of a column [H ~> m or kg m-2]
  real :: hEff_tot ! The sum of the effective thicknesses of the neutral layers at a face [H ~> m or kg m-2]
  character(len=:), allocatable :: what ! The configuration description

  do ic = 1, n_cfg
    what = config_name(ic)
    call case_init(nc, "ndiff_uniform", ic, ok=ok)
    call set_state(nc, 2, 1)
    do k = 1, nc%fx%GV%ke ; nc%tr(:,:,k) = 1.0 + 0.5*k ; enddo
    before = nc%tr
    call case_step(nc)
    call check_real_array(error, domain_values(nc, nc%tr), domain_values(nc, before), thr=1.0e-13, &
                          more="uniform tracer unchanged for "//what)
    ! Cells with no stratification in the reconstruction of T (the top and bottom layers with piecewise constant
    ! reconstructions) are not stable, and are excluded from the discontinuous neutral surfaces.
    h_tot = sum(nc%h(nc%fx%G%isc,nc%fx%G%jsc,:), mask=nc%CS%stable_cell(nc%fx%G%isc,nc%fx%G%jsc,:))
    do j = nc%fx%G%jsc, nc%fx%G%jec ; do i = nc%fx%G%isc-1, nc%fx%G%iec
      if (nc%fx%G%mask2dCu(i,j) > 0.0) then
        hEff_tot = sum(nc%CS%uHeff(i,j,:))
        call check_real(error, hEff_tot * nc%fx%GV%H_to_m, h_tot * nc%fx%GV%H_to_m, rel=.true., thr=1.0e-11, &
                        more="u-face effective thickness sums to the column thickness for "//what)
      endif
    enddo ; enddo
    do j = nc%fx%G%jsc-1, nc%fx%G%jec ; do i = nc%fx%G%isc, nc%fx%G%iec
      if (nc%fx%G%mask2dCv(i,j) > 0.0) then
        hEff_tot = sum(nc%CS%vHeff(i,j,:))
        call check_real(error, hEff_tot * nc%fx%GV%H_to_m, h_tot * nc%fx%GV%H_to_m, rel=.true., thr=1.0e-11, &
                        more="v-face effective thickness sums to the column thickness for "//what)
      endif
    enddo ; enddo
    call case_end(nc)
  enddo
end subroutine test_uniform_columns

!> With horizontally uniform T and S, the neutral surfaces are flat, so a tracer anomaly in one layer of one
!! column is shared only with the same layer of its four neighbors, as in one step of horizontal diffusion.
subroutine test_flat_bump(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(ndiff_case_type), target :: nc ! The test case
  real, allocatable :: expected(:,:,:) ! The expected tracer [conc]
  logical :: ok ! The value returned by neutral_diffusion_init
  integer :: ic, kb ! Indices
  character(len=:), allocatable :: what ! The configuration description
  character(len=8) :: layer ! The layer of the anomaly

  do ic = 1, n_cfg ; do kb = 2, 4, 2
    write(layer, '(" layer ",i0)') kb
    what = config_name(ic)//layer
    call case_init(nc, "ndiff_flat", ic, ok=ok)
    call set_state(nc, 2, 1)
    nc%tr(nc%fx%G%isc+1, nc%fx%G%jsc+1, kb) = 1.0
    expected = nc%tr + bump_change(nc, kb, [kb, kb, kb, kb])
    call case_step(nc)
    call check_real_array(error, domain_values(nc, nc%tr), domain_values(nc, expected), thr=1.0e-12, &
                          more="tracer after diffusing an anomaly along flat surfaces, "//what)
    call check_real(error, tracer_content(nc), (1.0 * nc%h(nc%fx%G%isc+1,nc%fx%G%jsc+1,kb) * nc%fx%GV%H_to_m) * &
                    (nc%fx%G%areaT(nc%fx%G%isc+1,nc%fx%G%jsc+1) * nc%fx%US%L_to_m**2), rel=.true., thr=1.0e-12, &
                    more="tracer content conserved with flat surfaces, "//what)
    call case_end(nc)
  enddo ; enddo
end subroutine test_flat_bump

!> When T falls by 2 degC per layer and rises by one layer for each column in x, the isotherms descend by one
!! layer for each column, so layer 3 of the central column is connected to layer 2 of its eastern neighbor and
!! layer 4 of its western neighbor, and to layer 3 of the neighbors in y, where T is uniform.
subroutine test_sloped_bump_x(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(ndiff_case_type), target :: nc ! The test case
  real, allocatable :: expected(:,:,:) ! The expected tracer [conc]
  logical :: ok ! The value returned by neutral_diffusion_init
  integer :: ic ! The configuration
  character(len=:), allocatable :: what ! The configuration description

  do ic = 1, n_cfg
    what = config_name(ic)
    call case_init(nc, "ndiff_slope_x", ic, ok=ok)
    call set_state(nc, 1, 2)
    nc%tr(nc%fx%G%isc+1, nc%fx%G%jsc+1, 3) = 1.0
    expected = nc%tr + bump_change(nc, 3, [4, 2, 3, 3])
    call case_step(nc)
    call check_real_array(error, domain_values(nc, nc%tr), domain_values(nc, expected), thr=tilt_tol(nc), &
                          more="tracer after diffusing along surfaces tilted in x, "//what)
    call check_real(error, tracer_content(nc), (1.0 * nc%h(nc%fx%G%isc+1,nc%fx%G%jsc+1,3) * nc%fx%GV%H_to_m) * &
                    (nc%fx%G%areaT(nc%fx%G%isc+1,nc%fx%G%jsc+1) * nc%fx%US%L_to_m**2), rel=.true., thr=1.0e-12, &
                    more="tracer content conserved with surfaces tilted in x, "//what)
    call case_end(nc)
  enddo
end subroutine test_sloped_bump_x

!> The same as test_sloped_bump_x, with the tilt in y, so the result is the same under exchange of x and y.
subroutine test_sloped_bump_y(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(ndiff_case_type), target :: nc ! The test case
  real, allocatable :: expected(:,:,:) ! The expected tracer [conc]
  logical :: ok ! The value returned by neutral_diffusion_init
  integer :: ic ! The configuration
  character(len=:), allocatable :: what ! The configuration description

  do ic = 1, n_cfg
    what = config_name(ic)
    call case_init(nc, "ndiff_slope_y", ic, ok=ok)
    call set_state(nc, 1, 3)
    nc%tr(nc%fx%G%isc+1, nc%fx%G%jsc+1, 3) = 1.0
    expected = nc%tr + bump_change(nc, 3, [3, 3, 4, 2])
    call case_step(nc)
    call check_real_array(error, domain_values(nc, nc%tr), domain_values(nc, expected), thr=tilt_tol(nc), &
                          more="tracer after diffusing along surfaces tilted in y, "//what)
    call case_end(nc)
  enddo
end subroutine test_sloped_bump_y

!> A tracer that is a function of T alone is constant along the isotherms that are the neutral surfaces
!! of this equation of state, so it diffuses far less than a tracer that varies with the layer index.
subroutine test_tracer_is_T(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(ndiff_case_type), target :: nc ! The test case
  real, allocatable :: before(:,:,:) ! The tracer before the step [conc]
  logical :: ok ! The value returned by neutral_diffusion_init
  integer :: ic, k ! The configuration and layer index
  real :: change_T, change_k ! The largest changes in the tracers [conc]
  character(len=:), allocatable :: what ! The configuration description

  do ic = 1, n_cfg
    what = config_name(ic)
    call case_init(nc, "ndiff_tracerT", ic, ok=ok)
    call set_state(nc, 1, 2)
    do k = 1, nc%fx%GV%ke ; nc%tr(:,:,k) = 0.0 + nc%T(:,:,k) * nc%fx%US%C_to_degC ; enddo
    before = nc%tr
    call case_step(nc)
    change_T = maxval(abs(domain_values(nc, nc%tr) - domain_values(nc, before)))
    call case_end(nc)

    call case_init(nc, "ndiff_tracerk", ic, ok=ok)
    call set_state(nc, 1, 2)
    do k = 1, nc%fx%GV%ke ; nc%tr(:,:,k) = real(k) ; enddo
    before = nc%tr
    call case_step(nc)
    change_k = maxval(abs(domain_values(nc, nc%tr) - domain_values(nc, before)))
    call check(error, change_T < 1.0e-3 * change_k, .true., &
               more="tracer equal to T changes much less than a layer-index tracer for "//what)
    call case_end(nc)
  enddo
end subroutine test_tracer_is_T

!> Tracer content is conserved when thicknesses vary irregularly and the neutral surfaces are tilted, and
!! the tracer diffuses down its gradient so that its variance (weighted by volume) does not increase.
subroutine test_conservation(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(ndiff_case_type), target :: nc ! The test case
  logical :: ok ! The value returned by neutral_diffusion_init
  integer :: ic, i, j, k, tm ! Indices
  real :: before, after ! The tracer content before and after the step [conc m3]
  real :: var_before, var_after ! The volume-weighted sums of squares of the tracer [conc2 m3]
  real :: change ! The largest change in tracer [conc]
  real, allocatable :: tr0(:,:,:) ! The initial tracer [conc]
  character(len=:), allocatable :: what ! The configuration description

  do ic = 1, n_cfg ; do tm = 2, 3
    what = config_name(ic)//merge(" tilt in x", " tilt in y", tm == 2)
    call case_init(nc, "ndiff_conserve", ic, ok=ok)
    call set_state(nc, 3, tm)
    do k = 1, nc%fx%GV%ke ; do j = nc%fx%G%jsd, nc%fx%G%jed ; do i = nc%fx%G%isd, nc%fx%G%ied
      nc%tr(i,j,k) = 1.0 + 0.5*real(modulo(7*i + 3*j + 5*k, 11))
    enddo ; enddo ; enddo
    nc%Coef_x(nc%fx%G%isc-1,:,:) = 0.0 ; nc%Coef_x(nc%fx%G%iec,:,:) = 0.0
    nc%Coef_y(:,nc%fx%G%jsc-1,:) = 0.0 ; nc%Coef_y(:,nc%fx%G%jec,:) = 0.0
    tr0 = nc%tr
    before = tracer_content(nc)
    var_before = volume_weighted_square(nc)
    call case_step(nc)
    after = tracer_content(nc)
    var_after = volume_weighted_square(nc)
    change = maxval(abs(domain_values(nc, nc%tr) - domain_values(nc, tr0)))
    call check_real(error, after, before, rel=.true., thr=1.0e-12, more="tracer content conserved for "//what)
    call check(error, change > 1.0e-3, .true., more="the tracer changed for "//what)
    call check(error, var_after <= var_before * (1.0 + 1.0e-12), .true., &
               more="tracer variance does not increase for "//what)
    call case_end(nc)
  enddo ; enddo
end subroutine test_conservation

!> The sum over the computational domain of thickness times concentration squared times area [conc2 m3]
real function volume_weighted_square(nc)
  type(ndiff_case_type), intent(in) :: nc !< The test case
  integer :: i, j, k ! Indices

  volume_weighted_square = 0.0
  do k = 1, nc%fx%GV%ke ; do j = nc%fx%G%jsc, nc%fx%G%jec ; do i = nc%fx%G%isc, nc%fx%G%iec
    volume_weighted_square = volume_weighted_square + (nc%h(i,j,k) * nc%fx%GV%H_to_m) * nc%tr(i,j,k)**2 * &
                             (nc%fx%G%areaT(i,j) * nc%fx%US%L_to_m**2)
  enddo ; enddo ; enddo
end function volume_weighted_square

!> A surface pressure shifts the pressures of the interfaces, which do not matter to a linear equation of
!! state with no pressure dependence, so the result is unchanged.
subroutine test_surface_pressure(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(ndiff_case_type), target :: nc ! The test case
  real, allocatable :: expected(:,:,:) ! The expected tracer [conc]
  logical :: ok ! The value returned by neutral_diffusion_init
  integer :: ic ! The configuration
  character(len=:), allocatable :: what ! The configuration description

  do ic = 1, n_cfg
    what = config_name(ic)
    call case_init(nc, "ndiff_psurf", ic, ok=ok)
    call set_state(nc, 1, 2)
    allocate(nc%p_surf(nc%fx%G%isd:nc%fx%G%ied, nc%fx%G%jsd:nc%fx%G%jed), source=1.0e5 * nc%fx%US%Pa_to_RL2_T2)
    nc%tr(nc%fx%G%isc+1, nc%fx%G%jsc+1, 3) = 1.0
    expected = nc%tr + bump_change(nc, 3, [4, 2, 3, 3])
    call case_step(nc)
    call check_real_array(error, domain_values(nc, nc%tr), domain_values(nc, expected), thr=tilt_tol(nc), &
                          more="tracer with a surface pressure, "//what)
    call case_end(nc)
  enddo
end subroutine test_surface_pressure

!> Using a diffusivity that has its own vertical structure, which is averaged to the cell centers,
!! gives the same result as a uniform diffusivity when the diffusivity is uniform.
subroutine test_vert_struct(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(ndiff_case_type), target :: nc ! The test case
  real, allocatable :: expected(:,:,:) ! The expected tracer [conc]
  logical :: ok ! The value returned by neutral_diffusion_init
  integer :: ic, i0, j0 ! The configuration and the central point
  character(len=:), allocatable :: what ! The configuration description

  do ic = 1, n_cfg
    what = config_name(ic)
    call case_init(nc, "ndiff_vstruct", ic, [character(len=60) :: 'KHTR_USE_EBT_STRUCT = True'], ok)
    i0 = nc%fx%G%isc + 1 ; j0 = nc%fx%G%jsc + 1
    call check(error, allocated(nc%CS%Coef_h), .true., more="Coef_h allocated for "//what)
    call set_state(nc, 1, 2)
    nc%tr(i0, j0, 3) = 1.0
    expected = nc%tr + bump_change(nc, 3, [4, 2, 3, 3])
    call case_step(nc)
    call check_real(error, nc%CS%Coef_h(i0,j0,2) * nc%fx%US%L_to_m**2, nc%Coef_m2, rel=.true., thr=1.0e-12, &
                    more="Coef_h in an interior cell is the face diffusivity for "//what)
    call check_real(error, nc%CS%Coef_h(nc%fx%G%isc,nc%fx%G%jsc,2) * nc%fx%US%L_to_m**2, nc%Coef_m2, &
                    rel=.true., thr=1.0e-12, more="Coef_h in a corner cell is the face diffusivity for "//what)
    call check_real_array(error, domain_values(nc, nc%tr), domain_values(nc, expected), thr=tilt_tol(nc), &
                          more="tracer with a vertical structure of the diffusivity, "//what)
    call case_end(nc)
  enddo
end subroutine test_vert_struct

!> The density difference between neighboring points that finds the neutral surfaces can be taken at the mean
!! pressure, at the reference pressure ("full"), or with the derivatives at the local pressure.  The linear
!! equation of state does not depend on pressure, so every form gives the same neutral surfaces, and the anomaly
!! diffuses along isotherms that descend by one layer for each column in x, as with the default.
subroutine test_delta_rho_form(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(ndiff_case_type), target :: nc ! The test case
  real, allocatable :: expected(:,:,:) ! The expected tracer [conc]
  logical :: ok ! The value returned by neutral_diffusion_init
  integer :: ic, n ! The configuration, and the form
  character(len=14) :: form(2) ! The forms of the density difference
  character(len=:), allocatable :: what ! The configuration description

  form = [character(len=14) :: "full", "local_pressure"]
  do n = 1, 2 ; do ic = 1, n_cfg
    what = config_name(ic)//", "//trim(form(n))
    call case_init(nc, "ndiff_drho", ic, [character(len=60) :: 'DELTA_RHO_FORM = "'//trim(form(n))//'"'], ok)
    call set_state(nc, 1, 2)
    nc%tr(nc%fx%G%isc+1, nc%fx%G%jsc+1, 3) = 1.0
    expected = nc%tr + bump_change(nc, 3, [4, 2, 3, 3])
    call case_step(nc)
    call check_real_array(error, domain_values(nc, nc%tr), domain_values(nc, expected), thr=tilt_tol(nc), &
                          more="tracer after diffusing along surfaces tilted in x, "//what)
    call case_end(nc)
  enddo ; enddo
end subroutine test_delta_rho_form

!> With tapering, the diffusivity is zero in the layers above the boundary layer depth and ramps up to
!! its full value below it, so an anomaly in the top layer is not diffused, and one below the boundary
!! layer diffuses as it does without tapering.  The boundary layer scheme that sets the depth in the
!! model is not part of this test, so the control structure is set up for tapering here.
subroutine test_tapering_step(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(ndiff_case_type), target :: nc ! The test case
  real, allocatable :: expected(:,:,:) ! The expected tracer [conc]
  logical :: ok ! The value returned by neutral_diffusion_init
  integer :: ic, kb, vs, i0, j0 ! The configuration, anomaly layer, vertical structure flag and central point
  character(len=:), allocatable :: what ! The description
  character(len=60) :: extra(1) ! A parameter that selects the vertical structure of the diffusivity

  do ic = 1, 3, 2 ; do vs = 0, 1 ; do kb = 1, 4, 3
    what = config_name(ic)//merge(" with vertical structure", " uniform diffusivity    ", vs == 1)
    extra(1) = merge('KHTR_USE_EBT_STRUCT = True ', 'KHTR_USE_EBT_STRUCT = False', vs == 1)
    call case_init(nc, "ndiff_taper", ic, extra, ok)
    i0 = nc%fx%G%isc + 1 ; j0 = nc%fx%G%jsc + 1
    nc%CS%interior_only = .true. ; nc%CS%tapering = .true.
    allocate(nc%CS%hbl(nc%fx%G%isd:nc%fx%G%ied, nc%fx%G%jsd:nc%fx%G%jed), source=0.0)
    allocate(nc%CS%coeff_l(nc%fx%GV%ke+1), source=1.0)
    allocate(nc%CS%coeff_r(nc%fx%GV%ke+1), source=1.0)
    allocate(nc%visc%h_ML(nc%fx%G%isd:nc%fx%G%ied, nc%fx%G%jsd:nc%fx%G%jed), source=30.0*nc%fx%GV%m_to_H)
    call set_state(nc, 1, 1)
    nc%tr(i0, j0, kb) = 1.0
    if (kb == 1) then
      expected = nc%tr
    else
      expected = nc%tr + bump_change(nc, kb, [kb, kb, kb, kb])
    endif
    call case_step(nc)
    call check_real_array(error, domain_values(nc, nc%tr), domain_values(nc, expected), thr=1.0e-12, &
                          more="tracer with tapering, boundary layer 30 m, anomaly in layer "// &
                          merge("1", "4", kb == 1)//", "//what)
    deallocate(nc%visc%h_ML)
    call case_end(nc)
  enddo ; enddo ; enddo
end subroutine test_tapering_step

!> If the diffusion is only for the ocean interior, the initialization needs the boundary layer scheme of the diabatic
!! control structure, which is KPP or ePBL, and keeps an array of the boundary layer depth, which is also used for the
!! coefficients of the tapering if the tapering is asked for.  With a boundary layer 30 m deep, an anomaly in the top
!! layer stays put and one in layer 4 diffuses as it does without the boundary layer.
subroutine test_interior_only(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(ndiff_case_type), target :: nc ! The test case
  type(diabatic_CS), target :: diab ! The diabatic control structure that has the boundary layer scheme
  real, allocatable :: expected(:,:,:) ! The expected tracer [conc]
  logical :: ok ! The value returned by neutral_diffusion_init
  integer :: n, kb, i0, j0, nk ! The variant, the layer of the anomaly and the central point
  character(len=:), allocatable :: what ! The description
  character(len=60) :: extra(2) ! Parameters of the variant

  do n=1,2
    ! Variant 1 has ePBL and the tapering, variant 2 has KPP and no tapering
    extra(1) = 'NDIFF_INTERIOR_ONLY = True'
    extra(2) = merge('NDIFF_TAPERING = True ', 'NDIFF_TAPERING = False', n == 1)
    diab%use_energetic_PBL = (n == 1)
    if (n == 2) allocate(diab%KPP_CSp)
    what = merge("ePBL and tapering", "KPP, no tapering ", n == 1)
    do kb = 1, 4, 3
      call case_init(nc, "ndiff_interior", 2, extra, ok, diab=diab)
      nk = nc%fx%GV%ke ; i0 = nc%fx%G%isc + 1 ; j0 = nc%fx%G%jsc + 1
      call check(error, ok, .true., more="neutral_diffusion_init returns true with "//what)
      call check(error, nc%CS%interior_only, .true., more="the diffusion is for the interior only with "//what)
      call check(error, nc%CS%tapering, n == 1, more="the tapering is as asked with "//what)
      call check(error, allocated(nc%CS%hbl), .true., more="the boundary layer depth is allocated with "//what)
      call check(error, allocated(nc%CS%coeff_l), n == 1, more="the left tapering coefficients with "//what)
      call check(error, allocated(nc%CS%coeff_r), n == 1, more="the right tapering coefficients with "//what)
      if (allocated(nc%CS%coeff_l)) call check(error, size(nc%CS%coeff_l), nk+1, more="size of the coefficients")
      call check(error, associated(nc%CS%energetic_PBL_CSp), n == 1, more="the ePBL scheme is found with "//what)
      call check(error, associated(nc%CS%KPP_CSp), n == 2, more="the KPP scheme is found with "//what)
      allocate(nc%visc%h_ML(nc%fx%G%isd:nc%fx%G%ied, nc%fx%G%jsd:nc%fx%G%jed), source=30.0*nc%fx%GV%m_to_H)
      call set_state(nc, 1, 1)
      nc%tr(i0, j0, kb) = 1.0
      if (kb == 1) then
        expected = nc%tr
      else
        expected = nc%tr + bump_change(nc, kb, [kb, kb, kb, kb])
      endif
      call case_step(nc)
      call check_real_array(error, domain_values(nc, nc%tr), domain_values(nc, expected), thr=1.0e-12, &
                            more="tracer with interior-only diffusion, boundary layer 30 m, anomaly in layer "// &
                            merge("1", "4", kb == 1)//", "//what)
      deallocate(nc%visc%h_ML)
      call case_end(nc)
    enddo
    if (n == 2) deallocate(diab%KPP_CSp)
  enddo
end subroutine test_interior_only

!> Tracer concentrations that are smaller in magnitude than the underflow concentration of the tracer are set
!! to zero.  With an anomaly of 1 in a cell, each neighbor gains alpha = 0.01 and the cell keeps 1 - 4*alpha.
subroutine test_underflow(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(ndiff_case_type), target :: nc ! The test case
  real, allocatable :: expected(:,:,:) ! The expected tracer [conc]
  logical :: ok ! The value returned by neutral_diffusion_init
  integer :: ic, kb ! The configuration and the layer of the anomaly
  character(len=:), allocatable :: what ! The configuration description

  do ic = 1, 3 ; do kb = 2, 3, 1
    what = config_name(ic)
    call case_init(nc, "ndiff_underflow", ic, ok=ok, underflow=0.05)
    call set_state(nc, 2, 1)
    nc%tr(nc%fx%G%isc+1, nc%fx%G%jsc+1, kb) = 1.0
    expected = 0.0 * nc%tr
    expected(nc%fx%G%isc+1, nc%fx%G%jsc+1, kb) = 1.0 - 4.0 * face_fraction(nc)
    call case_step(nc)
    call check_real_array(error, domain_values(nc, nc%tr), domain_values(nc, expected), thr=1.0e-12, &
                          more="neighbors below the underflow concentration are zeroed, "//what)
    call case_end(nc)
  enddo ; enddo
end subroutine test_underflow

!> Ending neutral diffusion releases the control structure
subroutine test_end(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(ndiff_case_type), target :: nc ! The test case
  logical :: ok ! The value returned by neutral_diffusion_init

  call case_init(nc, "ndiff_end", 1, ok=ok)
  call check(error, associated(nc%CS), .true., more="control structure exists before neutral_diffusion_end")
  call neutral_diffusion_end(nc%CS)
  call check(error, associated(nc%CS), .false., more="control structure released by neutral_diffusion_end")
  call tracer_registry_end(nc%Reg)
  call test_fixture_end(nc%fx)
end subroutine test_end

end module MOM_neutral_diffusion_3d_tests
