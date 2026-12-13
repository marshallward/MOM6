! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the mesoscale streamfunction from an artificial neural network, MOM_meso_sfn_ANN.
!!
!! The network is read from a netCDF file, which the tests write.  The network is linear, with no hidden layer, and
!! its two outputs are the first two inputs, which are the density gradients drdx and drdy of the center of the
!! window of the network divided by the magnitude of the gradients over the window, so that the density fluxes of the
!! module are, with a window of n x n points and a coefficient c, at a cell of area A,
!!   Fx = -c * A * drdx * V,  Fy = -c * A * drdy * V,
!! where V is the magnitude of the velocity gradient tensor over the window, sqrt(n*n*(sh_xx**2 + sh_xy**2 + vort**2))
!! for fields that are uniform.  The streamfunction at u points is then dy * Fx / |grad rho|, limited to
!! MESO_UPSILON_CLAMP times dy, and the equivalent holds at v points.
!!
!! The tests use a model with layers of the fixed densities of the shared grid and a tilted interface, in which the
!! density gradients are drdx = drho * dedx / dz and drdz = -drho / dz, for which the expected streamfunction is found
!! by hand, and a model with an equation of state, for which the streamfunction is found to be linear in the
!! coefficient and odd in the sign of the gradient.  The inputs are in MKS units and the results are compared in
!! MKS units, so that running the suite with dimensional rescaling tests dimensional consistency.
module MOM_meso_sfn_ANN_tests

use MOM_diag_mediator, only : enable_averaging, disable_averaging
use MOM_EOS, only : EOS_type, EOS_init
use MOM_meso_sfn_ANN, only : MESO_SFN_ANN_CS, meso_sfn_ANN_init, meso_sfn_ANN_compute, meso_sfn_ANN_end
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real
use MOM_variables, only : thermo_var_ptrs
use netcdf, only : nf90_create, nf90_def_dim, nf90_def_var, nf90_enddef, nf90_put_var, nf90_close
use netcdf, only : nf90_strerror, NF90_CLOBBER, NF90_DOUBLE, NF90_INT, NF90_NOERR
use MOM_error_handler, only : MOM_error, FATAL
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, collect_diag_tests

character(len=*), parameter :: ann_file = "meso_sfn_ann_test.nc" !< The file of the network
real, parameter :: dz_m = 100.0     !< The thickness of the layers in the flat state [m]
real, parameter :: tilt_m = 5.0     !< The change in the height of the third interface between cells [m]
real, parameter :: shear = 1.0e-7   !< The shear du/dy of the velocity [s-1]
real, parameter :: dt_s = 600.0     !< The time step of the tests [s]

!> The state of a test
type :: sfn_state
  type(MESO_SFN_ANN_CS) :: CS  !< The control structure of the module
  type(thermo_var_ptrs) :: tv  !< The thermodynamic state
  type(EOS_type), pointer :: EOS => NULL() !< The equation of state
  real, allocatable :: h(:,:,:)  !< The layer thicknesses [H ~> m or kg m-2]
  real, allocatable :: e(:,:,:)  !< The interface heights [Z ~> m]
  real, allocatable :: u(:,:,:)  !< The zonal velocity [L T-1 ~> m s-1]
  real, allocatable :: v(:,:,:)  !< The meridional velocity [L T-1 ~> m s-1]
  real, allocatable :: sfn_u(:,:,:) !< The streamfunction at u points [Z L2 T-1 ~> m3 s-1]
  real, allocatable :: sfn_v(:,:,:) !< The streamfunction at v points [Z L2 T-1 ~> m3 s-1]
  real, allocatable :: T(:,:,:)  !< The temperature [C ~> degC]
  real, allocatable :: S(:,:,:)  !< The salinity [S ~> ppt]
end type sfn_state

contains

!> Collect the tests of the streamfunction
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("streamfunction of a tilted interface", test_tilt), &
    new_unittest("flat interfaces have no streamfunction", test_flat), &
    new_unittest("window of three points", test_window3), &
    new_unittest("coefficient and clamp", test_clamp), &
    new_unittest("limits of boundary distance and gradient", test_floors), &
    new_unittest("answer dates agree", test_answer_date), &
    new_unittest("equation of state", test_eos), &
    new_unittest("window of one point", test_window_check) ]
end subroutine collect_tests

!> Collect the test of the diagnostics of the streamfunction
subroutine collect_diag_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("streamfunction diagnostics", test_diags) ]
end subroutine collect_diag_tests

!> Write the file of a network with no hidden layer that returns the first two of the 5*n*n inputs, the density
!! gradients in the center of the n x n window.
subroutine write_ann(n)
  integer, intent(in) :: n !< The width of the window of the network [nondim]
  integer :: ncid, dim_1, dim_l, dim_o, dim_i, v_nl, v_ls, v_a, v_b, ni
  real, allocatable :: a(:,:)

  ni = 5*n*n
  allocate(a(2,ni), source=0.0)
  a(1,(n*n+1)/2) = 1.0
  a(2,n*n+(n*n+1)/2) = 1.0
  call nc_check(nf90_create(ann_file, NF90_CLOBBER, ncid))
  call nc_check(nf90_def_dim(ncid, "one", 1, dim_1))
  call nc_check(nf90_def_dim(ncid, "layers", 2, dim_l))
  call nc_check(nf90_def_dim(ncid, "outputs", 2, dim_o))
  call nc_check(nf90_def_dim(ncid, "inputs", ni, dim_i))
  call nc_check(nf90_def_var(ncid, "num_layers", NF90_INT, [dim_1], v_nl))
  call nc_check(nf90_def_var(ncid, "layer_sizes", NF90_INT, [dim_l], v_ls))
  call nc_check(nf90_def_var(ncid, "A0", NF90_DOUBLE, [dim_o, dim_i], v_a))
  call nc_check(nf90_def_var(ncid, "b0", NF90_DOUBLE, [dim_o], v_b))
  call nc_check(nf90_enddef(ncid))
  call nc_check(nf90_put_var(ncid, v_nl, [2]))
  call nc_check(nf90_put_var(ncid, v_ls, [ni, 2]))
  call nc_check(nf90_put_var(ncid, v_a, a))
  call nc_check(nf90_put_var(ncid, v_b, [0.0, 0.0]))
  call nc_check(nf90_close(ncid))
contains
  !> Stop if a netCDF call failed
  subroutine nc_check(status)
    integer, intent(in) :: status !< The return status of a netCDF call
    if (status /= NF90_NOERR) &
      call MOM_error(FATAL, "MOM_meso_sfn_ANN_tests: netCDF error: "//trim(nf90_strerror(status)))
  end subroutine nc_check
end subroutine write_ann

!> Remove the file of the network, if it exists
subroutine remove_ann()
  logical :: exists
  integer :: unit

  inquire(file=ann_file, exist=exists)
  if (exists) then
    open(newunit=unit, file=ann_file, status="old") ; close(unit, status="delete")
  endif
end subroutine remove_ann

!> Set up the module with a network with an n x n window and the given extra parameter lines, and a state with
!! layers of 100 m, the third interface tilted by 5 m per cell if tilt is true, a velocity with a uniform shear and
!! no EOS if eos is false (otherwise, a linear equation of state, with a salinity gradient in x if tilt is true).
subroutine setup(fx, st, name, n, tilt, eos, lines)
  type(test_fixture_type), intent(inout) :: fx   !< The model setup
  type(sfn_state), target, intent(inout) :: st   !< The state to set up
  character(len=*),        intent(in)    :: name !< The name of the test
  integer,                 intent(in)    :: n    !< The width of the window of the network
  logical,                 intent(in)    :: tilt !< If true, the state has horizontal density gradients
  logical,                 intent(in)    :: eos  !< If true, the state has an equation of state
  character(len=*),        intent(in)    :: lines(:) !< Additional parameter lines
  integer :: i, j, k, nz

  call remove_ann()
  call write_ann(n)
  call test_fixture_init(fx, name, [ character(len=80) :: 'MESO_SFN_ANN_FILE = "'//ann_file//'"', &
                         'MESO_SFN_ANN_WINDOW = '//char(48+n), lines ])
  if (eos) then
    allocate(st%EOS)
    call EOS_init(fx%PF, st%EOS, fx%US)
    st%tv%eqn_of_state => st%EOS
  endif
  call meso_sfn_ANN_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, st%CS)
  associate (G => fx%G, GV => fx%GV, US => fx%US)
    nz = GV%ke
    allocate(st%h(G%isd:G%ied,G%jsd:G%jed,nz), st%e(G%isd:G%ied,G%jsd:G%jed,nz+1))
    allocate(st%u(G%IsdB:G%IedB,G%jsd:G%jed,nz), st%v(G%isd:G%ied,G%JsdB:G%JedB,nz), source=0.0)
    allocate(st%sfn_u(G%IsdB:G%IedB,G%jsd:G%jed,nz+1), st%sfn_v(G%isd:G%ied,G%JsdB:G%JedB,nz+1))
    allocate(st%T(G%isd:G%ied,G%jsd:G%jed,nz), st%S(G%isd:G%ied,G%jsd:G%jed,nz))
    do k=1,nz+1 ; do j=G%jsd,G%jed ; do i=G%isd,G%ied
      st%e(i,j,k) = -dz_m * real(k-1) * US%m_to_Z
    enddo ; enddo ; enddo
    if (tilt .and. (.not.eos)) then
      do j=G%jsd,G%jed ; do i=G%isd,G%ied
        st%e(i,j,3) = (-2.0*dz_m + tilt_m * real(i - G%isc)) * US%m_to_Z
      enddo ; enddo
    endif
    do k=1,nz ; st%h(:,:,k) = (st%e(:,:,k) - st%e(:,:,k+1)) * GV%Z_to_H ; enddo
    do k=1,nz ; do j=G%jsd,G%jed
      st%u(:,j,k) = shear * 100.0e3 * real(j) * US%m_s_to_L_T
    enddo ; enddo
    do k=1,nz
      st%T(:,:,k) = (20.0 - 2.0*real(k)) * US%degC_to_C
      st%S(:,:,k) = 35.0 * US%ppt_to_S
    enddo
    if (eos .and. tilt) then
      do k=1,nz ; do j=G%jsd,G%jed ; do i=G%isd,G%ied
        st%S(i,j,k) = (35.0 + 0.1 * real(i - G%isc)) * US%ppt_to_S
      enddo ; enddo ; enddo
    endif
    st%tv%T => st%T ; st%tv%S => st%S
  end associate
end subroutine setup

!> Release a test
subroutine teardown(fx, st)
  type(test_fixture_type), intent(inout) :: fx !< The model setup
  type(sfn_state),         intent(inout) :: st !< The state

  call meso_sfn_ANN_end(st%CS)
  if (associated(st%EOS)) then
    deallocate(st%EOS) ; st%tv%eqn_of_state => NULL()
  endif
  deallocate(st%h, st%e, st%u, st%v, st%sfn_u, st%sfn_v, st%T, st%S)
  call test_fixture_end(fx)
  call remove_ann()
end subroutine teardown

!> Run the module on the state
subroutine run(fx, st)
  type(test_fixture_type), intent(in)    :: fx !< The model setup
  type(sfn_state),         intent(inout) :: st !< The state
  real :: dt ! The time step [T ~> s]

  dt = dt_s * fx%US%s_to_T
  call meso_sfn_ANN_compute(st%h, st%e, st%sfn_u, st%sfn_v, fx%G, fx%GV, fx%US, st%tv, st%CS, dt, st%u, st%v)
end subroutine run

!> The expected streamfunction at the third interface at u points for a window of n x n points of the tilted
!! interface, with coefficient c, in m3 s-1 and limited by the clamp [m2 s-1]
real function expected_sfn_u(fx, n, c, clamp)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  integer,                 intent(in) :: n  !< The width of the window of the network
  real,                    intent(in) :: c  !< The coefficient of the network output [nondim]
  real,                    intent(in) :: clamp !< The clamp of the streamfunction per unit width [m2 s-1]
  real :: drho, dedx, drdx, drdz, vmag, fx_flux, upsilon, area, dy ! The density difference [kg m-3], the interface
                   ! slope [nondim], the density gradients [kg m-4], the magnitude of the velocity gradients [s-1],
                   ! the density flux [kg m-2 s-1], the streamfunction per width [m2 s-1], the cell area [m2] and
                   ! its width [m]

  drho = (fx%GV%Rlay(3) - fx%GV%Rlay(2)) * fx%US%R_to_kg_m3
  dedx = tilt_m / 100.0e3
  drdx = drho * dedx / dz_m
  drdz = -drho / dz_m
  vmag = sqrt(real(n*n)) * sqrt(2.0) * shear
  area = 100.0e3**2 ; dy = 100.0e3
  fx_flux = -c * area * drdx * vmag
  upsilon = fx_flux / sqrt(drdx**2 + drdz**2)
  upsilon = max(-clamp, min(clamp, upsilon))
  expected_sfn_u = upsilon * dy
end function expected_sfn_u

!> The largest difference in the interior of the model between the streamfunction at u points at interface k and
!! the expected value [m3 s-1], and the largest value of the streamfunction at v points and of the streamfunction at
!! the other interfaces
subroutine interior_error(fx, st, k, want, err_u, err_other)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(sfn_state),         intent(in) :: st !< The state
  integer,                 intent(in) :: k  !< The interface to check
  real,                    intent(in) :: want !< The expected streamfunction at u points [m3 s-1]
  real,                    intent(out) :: err_u !< The largest error at the interface [m3 s-1]
  real,                    intent(out) :: err_other !< The largest value of other interfaces and of v points [m3 s-1]
  integer :: i, j, kk
  real :: conv ! The conversion of the streamfunction to m3 s-1

  conv = fx%US%Z_to_m * fx%US%L_to_m**2 * fx%US%s_to_T
  err_u = 0.0 ; err_other = 0.0
  do kk=1,fx%GV%ke+1 ; do j=fx%G%jsc+2,fx%G%jec-2 ; do i=fx%G%isc+2,fx%G%iec-3
    if (kk == k) then
      err_u = max(err_u, abs(st%sfn_u(i,j,kk)*conv - want))
    else
      err_other = max(err_other, abs(st%sfn_u(i,j,kk)*conv))
    endif
    err_other = max(err_other, abs(st%sfn_v(i,j,kk)*conv))
  enddo ; enddo ; enddo
end subroutine interior_error

!> In layers of fixed density with an interface that tilts, the streamfunction at u points of the tilted interface
!! is the one found by hand and the other interfaces and the v points have none.
subroutine test_tilt(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(sfn_state), target :: st ! The state
  real :: want, err_u, err_other ! The expected streamfunction and errors [m3 s-1]

  call setup(fx, st, "meso_tilt", 1, .true., .false., [ character(len=80) :: 'MESO_SFN_ANN_COEFF = 1.0' ])
  call run(fx, st)
  want = expected_sfn_u(fx, 1, 1.0, 15.0)
  call interior_error(fx, st, 3, want, err_u, err_other)
  call check(error, abs(want) > 1.0, more="the expected streamfunction is not small")
  call check_real(error, err_u / abs(want), 0.0, thr=1.0e-7, more="streamfunction of the tilted interface")
  call check_real(error, err_other / abs(want), 0.0, thr=1.0e-12, more="no streamfunction elsewhere")
  call teardown(fx, st)
end subroutine test_tilt

!> Flat interfaces have no horizontal density gradient and so no streamfunction
subroutine test_flat(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(sfn_state), target :: st ! The state

  call setup(fx, st, "meso_flat", 1, .false., .false., [ character(len=80) :: 'MESO_SFN_ANN_COEFF = 1.0' ])
  call run(fx, st)
  call check_real(error, maxval(abs(st%sfn_u)) + maxval(abs(st%sfn_v)), 0.0, thr=0.0, more="no streamfunction")
  call teardown(fx, st)
end subroutine test_flat

!> With a window of three points the magnitude of the velocity gradients is that over nine points, three times
!! as large for a uniform shear.
subroutine test_window3(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(sfn_state), target :: st ! The state
  real :: want, err_u, err_other ! The expected streamfunction and errors [m3 s-1]

  call setup(fx, st, "meso_window3", 3, .true., .false., [ character(len=80) :: 'MESO_SFN_ANN_COEFF = 1.0' ])
  call run(fx, st)
  want = expected_sfn_u(fx, 3, 1.0, 15.0)
  call interior_error(fx, st, 3, want, err_u, err_other)
  call check_real(error, err_u / abs(want), 0.0, thr=1.0e-7, more="streamfunction with a window of three points")
  call check_real(error, err_other / abs(want), 0.0, thr=1.0e-12, more="no streamfunction elsewhere, window of three")
  call teardown(fx, st)
end subroutine test_window3

!> The coefficient scales the streamfunction, which is limited by MESO_UPSILON_CLAMP
subroutine test_clamp(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(sfn_state), target :: st ! The state
  real :: want, err_u, err_other ! The expected streamfunction and errors [m3 s-1]
  real, parameter :: coeffs(3) = [2.5, 1000.0, -1000.0] ! The coefficients of the network output [nondim]
  integer :: m

  do m=1,3
    call setup(fx, st, "meso_clamp", 1, .true., .false., [ character(len=80) :: &
               'MESO_SFN_ANN_COEFF = '//trim(coeff_str(coeffs(m))) ])
    call run(fx, st)
    want = expected_sfn_u(fx, 1, coeffs(m), 15.0)
    call interior_error(fx, st, 3, want, err_u, err_other)
    call check_real(error, err_u / abs(want), 0.0, thr=1.0e-7, more="streamfunction with coefficient "// &
                    trim(coeff_str(coeffs(m))))
    if (m >= 2) call check_real(error, abs(want) / (15.0*100.0e3), 1.0, thr=1.0e-12, more="the clamp is reached")
    call teardown(fx, st)
  enddo
end subroutine test_clamp

!> A real number as text
function coeff_str(x) result(c)
  real, intent(in) :: x !< The number
  character(len=20) :: c !< The number as text

  write(c, '(f12.4)') x
end function coeff_str

!> The streamfunction is zero for interfaces within MESO_SFN_MIN_DIST_BOUNDARY of the surface or bottom in layered
!! mode, and where the density gradient is below MESO_SFN_MAG_GRAD_FLOOR.
subroutine test_floors(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(sfn_state), target :: st ! The state
  integer :: m

  do m=1,2
    call setup(fx, st, "meso_floors", 1, .true., .false., [ character(len=80) :: &
               merge('MESO_SFN_MIN_DIST_BOUNDARY = 250.0', 'MESO_SFN_MAG_GRAD_FLOOR = 1.0     ', m == 1) ])
    call run(fx, st)
    call check_real(error, maxval(abs(st%sfn_u)) + maxval(abs(st%sfn_v)), 0.0, thr=0.0, &
                    more=merge("interfaces near the surface have none", &
                               "weak gradients have none             ", m == 1))
    call teardown(fx, st)
  enddo
end subroutine test_floors

!> The answer dates before and after 20260901 agree up to rounding
subroutine test_answer_date(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(sfn_state), target :: st ! The state
  real, allocatable :: ref_u(:,:,:), ref_v(:,:,:) ! The streamfunctions of the first answer date [Z L2 T-1 ~> m3 s-1]
  integer :: m

  do m=1,2
    call setup(fx, st, "meso_date", 3, .true., .false., [ character(len=80) :: &
               'MESO_SFN_ANN_ANSWER_DATE = '//merge('20260831', '20261231', m == 1) ])
    call run(fx, st)
    if (m == 1) then
      ref_u = st%sfn_u ; ref_v = st%sfn_v
    else
      call check_real(error, (maxval(abs(st%sfn_u - ref_u)) + maxval(abs(st%sfn_v - ref_v))) / &
                      maxval(abs(ref_u)), 0.0, thr=1.0e-12, more="streamfunctions agree between answer dates")
    endif
    call teardown(fx, st)
  enddo
end subroutine test_answer_date

!> With a linear equation of state and a salinity gradient in x, the streamfunction is linear in the coefficient,
!! odd in the sign of the gradient and zero in y.
subroutine test_eos(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(sfn_state), target :: st ! The state
  real, allocatable :: ref_u(:,:,:) ! The streamfunction for the first coefficient [Z L2 T-1 ~> m3 s-1]
  integer :: m, i, j, k

  do m=1,3
    call setup(fx, st, "meso_eos", 1, .true., .true., [ character(len=80) :: 'EQN_OF_STATE = "LINEAR"', &
               'DRHO_DT = -0.2', 'DRHO_DS = 0.8', 'RHO_T0_S0 = 1030.0', 'T_REF = 10.0', 'S_REF = 35.0', &
               'MESO_SFN_ANN_COEFF = '//merge('1.0', '2.0', m /= 2) ])
    if (m == 3) then
      ! Reverse the salinity gradient
      do k=1,fx%GV%ke ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
        st%S(i,j,k) = (35.0 - 0.1 * real(i - fx%G%isc)) * fx%US%ppt_to_S
      enddo ; enddo ; enddo
    endif
    call run(fx, st)
    call check(error, maxval(abs(st%sfn_u)) > 0.0, more="the streamfunction is not zero, case "//char(48+m))
    if (m == 1) then
      ref_u = st%sfn_u
      call check_real(error, maxval(abs(st%sfn_v(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jecB,:))) / maxval(abs(ref_u)), &
                      0.0, thr=1.0e-12, more="no meridional streamfunction")
    elseif (m == 2) then
      call check_real(error, maxval(abs(st%sfn_u - 2.0*ref_u)) / maxval(abs(ref_u)), 0.0, thr=1.0e-12, &
                      more="the streamfunction is linear in the coefficient")
    else
      call check_real(error, maxval(abs(st%sfn_u + ref_u)) / maxval(abs(ref_u)), 0.0, thr=1.0e-12, &
                      more="the streamfunction is odd in the gradient")
    endif
    call teardown(fx, st)
  enddo
end subroutine test_eos

!> A window that is not odd, or is larger than three points, is fatal.  That cannot be tested in a program that
!! goes on, so this checks that the smallest window is accepted.
subroutine test_window_check(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(sfn_state), target :: st ! The state

  call setup(fx, st, "meso_window", 1, .true., .false., [ character(len=80) :: 'MESO_SFN_ANN_COEFF = 1.0' ])
  call check(error, allocated(st%h), more="a window of one point is accepted")
  call teardown(fx, st)
end subroutine test_window_check

!> Post all of the diagnostics of the streamfunction, which must not change the result
subroutine test_diags(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(sfn_state), target :: st ! The state
  real :: want, err_u, err_other ! The expected streamfunction and errors [m3 s-1]

  call setup(fx, st, "meso_diags", 1, .true., .false., [ character(len=80) :: 'MESO_SFN_ANN_COEFF = 1.0' ])
  call enable_averaging(dt_s * fx%US%s_to_T, fx%Time, fx%diag)
  call run(fx, st)
  call disable_averaging(fx%diag)
  want = expected_sfn_u(fx, 1, 1.0, 15.0)
  call interior_error(fx, st, 3, want, err_u, err_other)
  call check_real(error, err_u / abs(want), 0.0, thr=1.0e-7, more="streamfunction with diagnostics posted")
  call teardown(fx, st)
end subroutine test_diags

end module MOM_meso_sfn_ANN_tests
