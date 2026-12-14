! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the sponges of the ALE mode, MOM_ALE_sponge: finding the columns that are in a sponge, remapping
!! the target profiles from their own vertical grid to the model layers and relaxing tracers and velocities
!! toward them, the accessors of the sponge data, and the rotation of a sponge.
!!
!! The tests use the shared grid of the test fixture and layers that are 100 m thick, so that a target profile
!! that is piecewise constant on layers of other thicknesses (remapped with the piecewise constant scheme) has
!! a remapped value in each model layer that is the thickness-weighted mean of the target layers it overlaps,
!! which can be found by hand.  The sponge damps implicitly, so that in a column with a rate r and a time step
!! dt, x_new = (x + r dt x_target) / (1 + r dt).  Inputs are set in MKS units and results are compared in MKS
!! units, so that running the suite with dimensional rescaling tests dimensional consistency.
module MOM_ALE_sponge_tests

use MOM_ALE_sponge, only : ALE_sponge_CS, initialize_ALE_sponge, set_up_ALE_sponge_field
use MOM_ALE_sponge, only : set_up_ALE_sponge_vel_field, get_ALE_sponge_thicknesses, get_ALE_sponge_nz_data
use MOM_ALE_sponge, only : apply_ALE_sponge, rotate_ALE_sponge, update_ALE_sponge_field, ALE_sponge_end
use MOM_ALE_sponge, only : init_ALE_sponge_diags
use MOM_array_transform, only : rotate_array
use MOM_diag_mediator, only : enable_averaging, disable_averaging
use netcdf, only : nf90_create, nf90_def_dim, nf90_def_var, nf90_put_att, nf90_enddef, nf90_put_var, nf90_close
use netcdf, only : NF90_CLOBBER, NF90_DOUBLE, NF90_UNLIMITED
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_time_manager, only : set_calendar_type, GREGORIAN
use MOM_testdrive_utils, only : check, check_real, check_real_array, fail, nc_check, remove_file
use MOM_variables, only : thermo_var_ptrs
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, collect_diag_tests

real, parameter :: dt_s = 1000.0 !< The time step of the tests [s]
real, parameter :: dz_m = 100.0  !< The thickness of the model layers [m]
real, parameter :: tol = 1.0e-12 !< The relative tolerance of comparisons that only differ by rounding [nondim]

!> The data of a test of the sponge
type :: sponge_state
  type(ALE_sponge_CS), pointer :: CS => NULL() !< The sponge control structure
  real, allocatable :: Ir(:,:)       !< The inverse restoring time at tracer points [T-1 ~> s-1]
  real, allocatable :: data_h(:,:,:) !< The layer thicknesses of the sponge target data [H ~> m or kg m-2]
  real, allocatable :: h(:,:,:)      !< The model layer thicknesses [H ~> m or kg m-2]
  real, allocatable :: tgt(:,:,:)    !< A target profile at tracer points [conc]
  real, allocatable :: f1(:,:,:)     !< A first tracer that is damped [conc]
  real, allocatable :: f2(:,:,:)     !< A second tracer that is damped [conc]
  real, allocatable :: u(:,:,:)      !< The zonal velocity that is damped [L T-1 ~> m s-1]
  real, allocatable :: v(:,:,:)      !< The meridional velocity that is damped [L T-1 ~> m s-1]
  real, allocatable :: tgt_u(:,:,:)  !< The target of the zonal velocity [m s-1]
  real, allocatable :: tgt_v(:,:,:)  !< The target of the meridional velocity [m s-1]
end type sponge_state

contains

!> Collect the tests of the ALE sponge
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("no sponge unless SPONGE is true", test_unused), &
    new_unittest("sponge columns and target thicknesses", test_columns), &
    new_unittest("tracers relax toward remapped targets", test_relax_tracers), &
    new_unittest("PLM remapping of the targets", test_remap_plm), &
    new_unittest("velocities relax at u and v points", test_relax_velocity), &
    new_unittest("restoring rates at u and v points", test_uv_rates_in), &
    new_unittest("layer thicknesses from specific volume", test_specific_volume), &
    new_unittest("layer thicknesses from specific volume, velocity", test_specific_volume_uv), &
    new_unittest("rotation of the sponge", test_rotate), &
    new_unittest("time-varying sponge columns", test_varying_init), &
    new_unittest("time-varying sponge from a file", test_varying_file), &
    new_unittest("time-varying sponge with missing data", test_varying_missing), &
    new_unittest("rotation of a time-varying sponge", test_varying_rotate), &
    new_unittest("sponge end", test_end) ]
end subroutine collect_tests

!> Collect the test of the diagnostics of the ALE sponge
subroutine collect_diag_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("ALE sponge diagnostics", test_diags) ]
end subroutine collect_diag_tests

!> The restoring rate of the tracer column that is the ip-th in the zonal direction and jq-th in the
!! meridional one: zero at the western and eastern columns, and a different rate in each of the others [s-1]
real function rate_s(ip, jq)
  integer, intent(in) :: ip !< The zonal index of the column within the computational domain
  integer, intent(in) :: jq !< The meridional index of the column within the computational domain

  rate_s = 0.0
  if (ip == 2) rate_s = 1.0e-3 * (1.0 + 0.5*real(jq-1))
  if (ip == 3) rate_s = 3.0e-3 * (1.0 + 0.5*real(jq-1))
end function rate_s

!> Allocate the arrays of a sponge test, with model layers of 100 m, target layers of the thicknesses
!! dz_data (in m) and a restoring rate at the tracer points that is zero at the edges
subroutine setup_state(fx, st, dz_data)
  type(test_fixture_type), intent(in)    :: fx      !< The model setup
  type(sponge_state),      intent(inout) :: st      !< The state to set up
  real,                    intent(in)    :: dz_data(:) !< The thicknesses of the target layers [m]
  integer :: i ! Loop index
  integer :: j ! Loop index
  integer :: k ! Loop index
  integer :: nzd ! The number of target layers

  nzd = size(dz_data)
  allocate(st%Ir(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.0)
  allocate(st%data_h(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, nzd), source=0.0)
  allocate(st%h(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=dz_m*fx%US%m_to_Z*fx%GV%Z_to_H)
  allocate(st%tgt(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, nzd), source=0.0)
  allocate(st%f1(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=0.0)
  allocate(st%f2(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=0.0)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    st%Ir(i,j) = rate_s(i - fx%G%isc + 1, j - fx%G%jsc + 1) * fx%US%T_to_s
  enddo ; enddo
  do k=1,nzd
    st%data_h(:,:,k) = dz_data(k) * fx%US%m_to_Z * fx%GV%Z_to_H
  enddo
end subroutine setup_state

!> Check that the sponge is not set up unless SPONGE is true, and that the routines are safe without one
subroutine test_unused(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(sponge_state), target :: st
  type(thermo_var_ptrs) :: tv
  real, allocatable :: data_h(:,:,:) ! The thicknesses of the sponge target data [H ~> m or kg m-2]
  logical, allocatable :: mask(:,:) ! True where there is sponge at a tracer point
  real, allocatable, target :: u(:,:,:) ! A zonal velocity [L T-1 ~> m s-1]
  real, allocatable, target :: v(:,:,:) ! A meridional velocity [L T-1 ~> m s-1]
  real :: dt ! The time step [T ~> s]

  call test_fixture_init(fx, "ale_sponge_unused")
  call setup_state(fx, st, [200.0, 300.0])
  call initialize_ALE_sponge(st%Ir, fx%G, fx%GV, fx%PF, st%CS, st%data_h, 2)
  call check(error, .not.associated(st%CS), more="no control structure when SPONGE is false")
  dt = dt_s * fx%US%s_to_T
  st%f1(:,:,:) = 3.0
  call apply_ALE_sponge(st%h, tv, dt, fx%G, fx%GV, fx%US, st%CS, fx%Time)
  call check_real(error, maxval(st%f1), 3.0, thr=0.0, more="apply_ALE_sponge without a sponge changes nothing")
  allocate(mask(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
  call get_ALE_sponge_thicknesses(fx%G, fx%GV, data_h, mask, st%CS)
  call check(error, size(data_h, 3), 1, more="without a sponge the thicknesses have one level")
  call check_real(error, maxval(data_h), -1.0, thr=0.0, more="without a sponge the thicknesses are flagged -1")
  call check(error, count(mask), 0, more="without a sponge no column is in the sponge")
  allocate(u(fx%G%IsdB:fx%G%IedB, fx%G%jsd:fx%G%jed, fx%GV%ke), source=0.0)
  allocate(v(fx%G%isd:fx%G%ied, fx%G%JsdB:fx%G%JedB, fx%GV%ke), source=0.0)
  call set_up_ALE_sponge_vel_field(u, v, fx%G, fx%GV, u, v, st%CS)
  call check(error, .not.associated(st%CS), more="setting up velocities does not create a sponge")
  call ALE_sponge_end(st%CS)
  call test_fixture_end(fx)
end subroutine test_unused

!> Check the columns that are in the sponge, the number of layers of the targets and their thicknesses
subroutine test_columns(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(sponge_state), target :: st
  real, allocatable :: data_h(:,:,:) ! The thicknesses of the sponge target data [H ~> m or kg m-2]
  real, allocatable :: data_z(:,:,:) ! The thicknesses of the sponge target data [Z ~> m]
  real, allocatable :: dz(:) ! The thicknesses of the target layers [m]
  logical, allocatable :: mask(:,:) ! True where there is sponge at a tracer point
  logical :: expect ! The expected value [various]
  integer :: i ! Loop index
  integer :: j ! Loop index
  integer :: k ! Loop index
  integer :: nbad ! The number of mismatches
  integer :: nbad_z ! The number of mismatches

  call test_fixture_init(fx, "ale_sponge_columns", [character(len=60) :: 'SPONGE = True'])
  allocate(dz(3)) ; dz(:) = [150.0, 150.0, 200.0]
  call setup_state(fx, st, dz)
  ! Let the target thicknesses vary from column to column, to check that each column has its own.
  do k=1,3 ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    st%data_h(i,j,k) = st%data_h(i,j,k) * (1.0 + 0.01*real(i + 10*j))
  enddo ; enddo ; enddo
  call initialize_ALE_sponge(st%Ir, fx%G, fx%GV, fx%PF, st%CS, st%data_h, 3)
  call check(error, associated(st%CS), more="control structure is allocated with SPONGE true")
  call check(error, get_ALE_sponge_nz_data(st%CS), 3, more="number of target layers")

  allocate(mask(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
  call get_ALE_sponge_thicknesses(fx%G, fx%GV, data_h, mask, st%CS)
  allocate(data_z, mold=data_h)
  call check(error, size(data_h, 3), 3, more="thicknesses are returned for every target layer")
  nbad = 0 ; nbad_z = 0
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    expect = (rate_s(i - fx%G%isc + 1, j - fx%G%jsc + 1) > 0.0)
    if (mask(i,j) .neqv. expect) nbad = nbad + 1
    do k=1,3
      if (expect) then
        if (abs(data_h(i,j,k) - st%data_h(i,j,k)) > tol*abs(st%data_h(i,j,k))) nbad_z = nbad_z + 1
      else
        if (data_h(i,j,k) /= -1.0) nbad_z = nbad_z + 1
      endif
    enddo
  enddo ; enddo
  call check(error, nbad, 0, more="the sponge is in the columns with a positive restoring rate only")
  call check(error, count(mask), 6, more="six columns have a positive rate")
  call check(error, nbad_z, 0, more="thicknesses in H units are those given (and -1 outside the sponge)")

  deallocate(data_h) ; deallocate(data_z)
  call get_ALE_sponge_thicknesses(fx%G, fx%GV, data_h, mask, st%CS, data_h_in_Z=.true.)
  nbad_z = 0
  do k=1,3 ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    if (mask(i,j)) then
      if (abs(data_h(i,j,k)*fx%US%Z_to_m - dz(k)*(1.0 + 0.01*real(i + 10*j))) > tol*dz(k)) nbad_z = nbad_z + 1
    endif
  enddo ; enddo ; enddo
  call check(error, nbad_z, 0, more="thicknesses with data_h_in_Z are the layer extents in m")

  ! A second call with the control structure in place only warns, and does not change the sponge.
  call initialize_ALE_sponge(st%Ir, fx%G, fx%GV, fx%PF, st%CS, st%data_h, 3)
  call check(error, get_ALE_sponge_nz_data(st%CS), 3, more="a repeated initialization leaves the sponge as it was")
  call ALE_sponge_end(st%CS)
  call test_fixture_end(fx)
end subroutine test_columns

!> Check that tracers relax toward their targets, remapped to the model layers with the piecewise constant scheme.
!! Target layers of 150, 150 and 200 m with values 1, 2 and 3 are remapped to model layers of 100 m, with the
!! values 1, 1.5, 2, 3 and 3, because the second model layer is half in the first target layer and half in the
!! second.
subroutine test_relax_tracers(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(sponge_state), target :: st
  type(thermo_var_ptrs) :: tv
  real, parameter :: remapped(5) = [1.0, 1.5, 2.0, 3.0, 3.0] ! The target remapped to the model layers [conc]
  real :: damp ! The damping rate times the time step [nondim]
  real :: expect ! The expected value [various]
  real :: dt ! The time step [T ~> s]
  real, allocatable :: f1_0(:,:,:) ! The initial first tracer [conc]
  real, allocatable :: f3(:,:,:) ! A tracer that is at its remapped target [conc]
  integer :: i ! Loop index
  integer :: j ! Loop index
  integer :: k ! Loop index
  integer :: nbad1 ! The number of mismatches
  integer :: nbad2 ! The number of mismatches
  integer :: nbad3 ! The number of mismatches
  integer :: nbad_in ! The number of mismatches

  call test_fixture_init(fx, "ale_sponge_tracers", [character(len=60) :: 'SPONGE = True', &
                         'SPONGE_REMAPPING_SCHEME = "PCM"'])
  call setup_state(fx, st, [150.0, 150.0, 200.0])
  ! The initial tracers differ from layer to layer.  The third one is already at the remapped target.
  allocate(f3(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5), source=0.0)
  do k=1,5
    st%f1(:,:,k) = 10.0 + real(k) ; st%f2(:,:,k) = -2.0 * real(k) ; f3(:,:,k) = remapped(k)
  enddo
  allocate(f1_0, source=st%f1)
  do k=1,3 ; st%tgt(:,:,k) = real(k) ; enddo
  call initialize_ALE_sponge(st%Ir, fx%G, fx%GV, fx%PF, st%CS, st%data_h, 3)
  call set_up_ALE_sponge_field(st%tgt, fx%G, fx%GV, st%f1, st%CS, "f1")
  call set_up_ALE_sponge_field(st%tgt, fx%G, fx%GV, st%f2, st%CS, "f2", sp_long_name="Second", sp_unit="K", &
                               scale=2.0)
  call set_up_ALE_sponge_field(st%tgt, fx%G, fx%GV, f3, st%CS, "f3")

  dt = dt_s * fx%US%s_to_T
  call apply_ALE_sponge(st%h, tv, dt, fx%G, fx%GV, fx%US, st%CS, fx%Time)
  nbad1 = 0 ; nbad2 = 0 ; nbad3 = 0 ; nbad_in = 0
  do k=1,5 ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    damp = 0.0
    if ((i >= fx%G%isc) .and. (i <= fx%G%iec) .and. (j >= fx%G%jsc) .and. (j <= fx%G%jec)) &
      damp = dt_s * rate_s(i - fx%G%isc + 1, j - fx%G%jsc + 1)
    ! Backward Euler: x = (x0 + damp * target) / (1 + damp), with no change where damp = 0.
    expect = (f1_0(i,j,k) + damp*remapped(k)) / (1.0 + damp)
    if (abs(st%f1(i,j,k) - expect) > tol*abs(expect)) nbad1 = nbad1 + 1
    expect = (-2.0*real(k) + damp*(2.0*remapped(k))) / (1.0 + damp)
    if (abs(st%f2(i,j,k) - expect) > tol*abs(expect)) nbad2 = nbad2 + 1
    if (abs(f3(i,j,k) - remapped(k)) > tol*remapped(k)) nbad3 = nbad3 + 1
    if ((damp == 0.0) .and. (st%f1(i,j,k) /= f1_0(i,j,k))) nbad_in = nbad_in + 1
  enddo ; enddo ; enddo
  call check(error, nbad1, 0, more="tracer 1 is (x + r dt target)/(1 + r dt) with the remapped target")
  call check(error, nbad2, 0, more="tracer 2 relaxes to its target multiplied by the scale")
  call check(error, nbad3, 0, more="a tracer that is at its remapped target is unchanged")
  call check(error, nbad_in, 0, more="tracers outside of the sponge are not changed")
  call check(error, st%CS%fldno, 3, more="three fields have been registered")

  ! Repeated damping approaches the target: after n steps the difference to it is reduced by (1 + damp)^n.
  do k=1,50 ; call apply_ALE_sponge(st%h, tv, dt, fx%G, fx%GV, fx%US, st%CS, fx%Time) ; enddo
  call check_real(error, st%f1(fx%G%isc+1, fx%G%jsc, 1), 1.0, thr=1.0e-6, more="many steps reach the target (damp=1)")
  call check_real(error, st%f1(fx%G%isc+2, fx%G%jsc, 5), 3.0, thr=1.0e-12, more="many steps reach the target (damp=3)")
  call ALE_sponge_end(st%CS)
  call test_fixture_end(fx)
end subroutine test_relax_tracers

!> Check the remapping of the targets with the default piecewise linear scheme: a uniform target is reproduced
!! exactly and a step profile gives remapped values within the range of the target and with the integral of
!! the target over the column, which the remapping conserves.
subroutine test_remap_plm(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(sponge_state), target :: st
  type(thermo_var_ptrs) :: tv
  real :: damp ! The damping rate times the time step [nondim]
  real :: dt ! The time step [T ~> s]
  real :: total ! The column integral of the target [conc m]
  real :: tmin ! The smallest remapped target [conc]
  real :: tmax ! The largest remapped target [conc]
  real :: tgt_k ! A remapped target [conc]
  integer :: i ! Loop index
  integer :: j ! Loop index
  integer :: k ! Loop index
  integer :: ic ! The zonal index of a sponge column
  integer :: jc ! The meridional index of a sponge column
  logical :: ok_uniform ! True if the uniform target is reproduced

  call test_fixture_init(fx, "ale_sponge_plm", [character(len=60) :: 'SPONGE = True'])
  call setup_state(fx, st, [150.0, 150.0, 200.0])
  ! Tracer 1 has a uniform target of 7 and tracer 2 a step profile of 1, 2 and 3.  Both start from zero, so the new
  ! value is damp/(1 + damp) times the remapped target.
  st%tgt(:,:,:) = 7.0
  call initialize_ALE_sponge(st%Ir, fx%G, fx%GV, fx%PF, st%CS, st%data_h, 3)
  call set_up_ALE_sponge_field(st%tgt, fx%G, fx%GV, st%f1, st%CS, "uniform")
  do k=1,3 ; st%tgt(:,:,k) = real(k) ; enddo
  call set_up_ALE_sponge_field(st%tgt, fx%G, fx%GV, st%f2, st%CS, "step")
  dt = dt_s * fx%US%s_to_T
  call apply_ALE_sponge(st%h, tv, dt, fx%G, fx%GV, fx%US, st%CS, fx%Time)

  ok_uniform = .true.
  tmin = huge(1.0) ; tmax = -huge(1.0)
  do jc=1,3 ; do ic=2,3
    i = fx%G%isc + ic - 1 ; j = fx%G%jsc + jc - 1
    damp = dt_s * rate_s(ic, jc)
    total = 0.0
    do k=1,5
      if (abs(st%f1(i,j,k) - 7.0*damp/(1.0+damp)) > tol*7.0) ok_uniform = .false.
      tgt_k = st%f2(i,j,k) * (1.0 + damp) / damp   ! The remapped target recovered from the new value
      total = total + tgt_k * dz_m
      tmin = min(tmin, tgt_k) ; tmax = max(tmax, tgt_k)
    enddo
    ! The integral of the target over the column is 150*1 + 150*2 + 200*3 in conc m.
    call check_real(error, total, 1050.0, thr=tol*1050.0, more="remapping conserves the column integral of the target")
  enddo ; enddo
  call check(error, ok_uniform, more="a uniform target is reproduced by the remapping")
  call check(error, tmin >= 1.0 - 1.0e-12, more="the remapped step profile has no undershoot")
  call check(error, tmax <= 3.0 + 1.0e-12, more="the remapped step profile has no overshoot")
  call ALE_sponge_end(st%CS)
  call test_fixture_end(fx)
end subroutine test_remap_plm

!> Set the target velocities of the profile 1 to 5 plus a zonal gradient at u-points and a meridional gradient at
!! v-points, and the initial velocities, in m s-1
subroutine setup_velocity(fx, st)
  type(test_fixture_type), intent(in)    :: fx !< The model setup
  type(sponge_state),      intent(inout) :: st !< The state to set up
  integer :: i ! Loop index
  integer :: j ! Loop index
  integer :: k ! Loop index

  allocate(st%u(fx%G%IsdB:fx%G%IedB, fx%G%jsd:fx%G%jed, fx%GV%ke), source=0.3*fx%US%m_s_to_L_T)
  allocate(st%v(fx%G%isd:fx%G%ied, fx%G%JsdB:fx%G%JedB, fx%GV%ke), source=-0.2*fx%US%m_s_to_L_T)
  allocate(st%tgt_u(fx%G%IsdB:fx%G%IedB, fx%G%jsd:fx%G%jed, fx%GV%ke), source=0.0)
  allocate(st%tgt_v(fx%G%isd:fx%G%ied, fx%G%JsdB:fx%G%JedB, fx%GV%ke), source=0.0)
  do k=1,fx%GV%ke ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%IsdB,fx%G%IedB
    st%tgt_u(i,j,k) = real(k) + 0.05*real(i - fx%G%isc)
  enddo ; enddo ; enddo
  do k=1,fx%GV%ke ; do j=fx%G%JsdB,fx%G%JedB ; do i=fx%G%isd,fx%G%ied
    st%tgt_v(i,j,k) = real(k) + 0.07*real(j - fx%G%jsc)
  enddo ; enddo ; enddo
end subroutine setup_velocity

!> Register the velocities of a sponge with nz_data target layers.  set_up_ALE_sponge_vel_field_fixed does not set the
!! number of layers of the target velocities, Ref_val_u%nz_data and Ref_val_v%nz_data, which apply_ALE_sponge reads, so
!! that they are set here to the value that the older code used, the number of layers of the sponge data.  This works
!! around a production bug in set_up_ALE_sponge_vel_field_fixed (MOM_ALE_sponge.F90): without it the target velocities
!! keep an unset layer count.
subroutine set_up_velocities(fx, st, nz_data)
  type(test_fixture_type), intent(in)    :: fx      !< The model setup
  type(sponge_state),      intent(inout) :: st      !< The state with the sponge to set up
  integer,                 intent(in)    :: nz_data !< The number of layers of the sponge data

  call set_up_ALE_sponge_vel_field(st%tgt_u, st%tgt_v, fx%G, fx%GV, st%u, st%v, st%CS, scale=fx%US%m_s_to_L_T)
  st%CS%Ref_val_u%nz_data = nz_data ; st%CS%Ref_val_v%nz_data = nz_data
end subroutine set_up_velocities

!> Check that velocities relax to their remapped targets at the u and v points with the rate that is the mean of
!! the rates at the two tracer points of each face, and that closed faces are not in the sponge.  The target is
!! given on layers of 50, 150, 100, 100 and 100 m with values 1 to 5, which are remapped with the piecewise
!! constant scheme to the model layers of 100 m as 1.5, 2, 3, 4 and 5, with the horizontal gradient added.
subroutine test_relax_velocity(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(sponge_state), target :: st
  type(thermo_var_ptrs) :: tv
  real, parameter :: remapped(5) = [1.5, 2.0, 3.0, 4.0, 5.0] ! The target remapped to the model layers [m s-1]
  real :: damp   ! The damping rate times the time step [nondim]
  real :: dt     ! The time step [T ~> s]
  real :: expect ! The expected velocity [m s-1]
  real :: r_u, r_v ! The restoring rates at u and v points [s-1]
  integer :: i ! Loop index
  integer :: j ! Loop index
  integer :: k ! Loop index
  integer :: nbad_u ! The number of mismatches
  integer :: nbad_v ! The number of mismatches
  integer :: n_u ! The number of mismatches
  integer :: n_v ! The number of mismatches

  call test_fixture_init(fx, "ale_sponge_velocity", [character(len=60) :: 'SPONGE = True', 'SPONGE_UV = True', &
                         'SPONGE_REMAPPING_SCHEME = "PCM"'])
  call setup_state(fx, st, [50.0, 150.0, 100.0, 100.0, 100.0])
  call setup_velocity(fx, st)
  call initialize_ALE_sponge(st%Ir, fx%G, fx%GV, fx%PF, st%CS, st%data_h, 5)
  call init_ALE_sponge_diags(fx%Time, fx%G, fx%diag, st%CS, fx%US)
  call set_up_velocities(fx, st, 5)
  dt = dt_s * fx%US%s_to_T
  call apply_ALE_sponge(st%h, tv, dt, fx%G, fx%GV, fx%US, st%CS, fx%Time)

  nbad_u = 0 ; nbad_v = 0 ; n_u = 0 ; n_v = 0
  do k=1,5 ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%IsdB,fx%G%IedB
    r_u = 0.0
    if ((i >= fx%G%isc-1) .and. (i <= fx%G%iec) .and. (j >= fx%G%jsc) .and. (j <= fx%G%jec)) &
      r_u = 0.5 * (st%Ir(i,j) + st%Ir(i+1,j)) * fx%US%s_to_T   ! The rate [s-1]
    damp = dt_s * r_u
    if (fx%G%mask2dCu(i,j) == 0.0) damp = 0.0
    if (damp > 0.0) n_u = n_u + 1
    expect = (0.3 + damp*(remapped(k) + 0.05*real(i - fx%G%isc))) / (1.0 + damp)
    if (abs(st%u(i,j,k)*fx%US%L_T_to_m_s - expect) > tol*abs(expect))  nbad_u = nbad_u + 1
  enddo ; enddo ; enddo
  do k=1,5 ; do j=fx%G%JsdB,fx%G%JedB ; do i=fx%G%isd,fx%G%ied
    r_v = 0.0
    if ((j >= fx%G%jsc-1) .and. (j <= fx%G%jec) .and. (i >= fx%G%isc) .and. (i <= fx%G%iec)) &
      r_v = 0.5 * (st%Ir(i,j) + st%Ir(i,j+1)) * fx%US%s_to_T
    damp = dt_s * r_v
    if (fx%G%mask2dCv(i,j) == 0.0) damp = 0.0
    if (damp > 0.0) n_v = n_v + 1
    expect = (-0.2 + damp*(remapped(k) + 0.07*real(j - fx%G%jsc))) / (1.0 + damp)
    if (abs(st%v(i,j,k)*fx%US%L_T_to_m_s - expect) > tol*abs(expect)) nbad_v = nbad_v + 1
  enddo ; enddo ; enddo
  call check(error, nbad_u, 0, more="u relaxes with the mean rate of the two tracer points of each face")
  call check(error, nbad_v, 0, more="v relaxes with the mean rate of the two tracer points of each face")
  call check(error, n_u > 0, more="some u points are in the sponge")
  call check(error, n_v > 0, more="some v points are in the sponge")
  call check(error, st%CS%num_col_v < count(st%Ir(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec) > 0.0) + 6, &
             more="closed faces at the northern and southern walls are not in the sponge")
  call ALE_sponge_end(st%CS)
  call test_fixture_end(fx)
end subroutine test_relax_velocity

!> Check the use of restoring rates that are given at the u and v points, in place of the means of those at
!! tracer points: only the faces with a positive rate are damped, and tracer points can have a rate of zero.
subroutine test_uv_rates_in(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(sponge_state), target :: st
  type(thermo_var_ptrs) :: tv
  real, allocatable :: Ir_u(:,:) ! The restoring rate at u points [T-1 ~> s-1]
  real, allocatable :: Ir_v(:,:) ! The restoring rate at v points [T-1 ~> s-1]
  real :: dt ! The time step [T ~> s]
  real :: expect ! The expected value [various]
  integer :: i ! Loop index
  integer :: j ! Loop index
  integer :: k ! Loop index
  integer :: nbad_u ! The number of mismatches
  integer :: nbad_v ! The number of mismatches
  integer :: iu ! The zonal index of the u point
  integer :: ju ! The meridional index of the u point
  integer :: iv ! The zonal index of the v point
  integer :: jv ! The meridional index of the v point

  call test_fixture_init(fx, "ale_sponge_uv_in", [character(len=60) :: 'SPONGE = True', 'SPONGE_UV = True', &
                         'SPONGE_REMAPPING_SCHEME = "PCM"'])
  call setup_state(fx, st, [100.0, 100.0, 100.0, 100.0, 100.0])
  call setup_velocity(fx, st)
  st%Ir(:,:) = 0.0 ; st%Ir(fx%G%iec, fx%G%jsc) = 1.0e-3 * fx%US%T_to_s ! One tracer column, away from the faces
  allocate(Ir_u(fx%G%IsdB:fx%G%IedB, fx%G%jsd:fx%G%jed), source=0.0)
  allocate(Ir_v(fx%G%isd:fx%G%ied, fx%G%JsdB:fx%G%JedB), source=0.0)
  iu = fx%G%isc + 1 ; ju = fx%G%jsc + 1 ; iv = fx%G%isc + 2 ; jv = fx%G%jsc + 1
  Ir_u(iu, ju) = 2.0e-3 * fx%US%T_to_s
  Ir_v(iv, jv) = 1.0e-3 * fx%US%T_to_s
  call initialize_ALE_sponge(st%Ir, fx%G, fx%GV, fx%PF, st%CS, st%data_h, 5, Iresttime_u_in=Ir_u, Iresttime_v_in=Ir_v)
  call init_ALE_sponge_diags(fx%Time, fx%G, fx%diag, st%CS, fx%US)
  call set_up_velocities(fx, st, 5)
  dt = dt_s * fx%US%s_to_T
  call apply_ALE_sponge(st%h, tv, dt, fx%G, fx%GV, fx%US, st%CS, fx%Time)

  ! The target layers are the model layers, so the remapped target is the profile itself.
  nbad_u = 0 ; nbad_v = 0
  do k=1,5 ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%IsdB,fx%G%IedB
    expect = 0.3
    ! damp = 2 at the one face, so x = (x0 + 2 target) / 3
    if ((i == iu) .and. (j == ju)) expect = (0.3 + 2.0 * (real(k) + 0.05*real(i - fx%G%isc))) / 3.0
    if (abs(st%u(i,j,k)*fx%US%L_T_to_m_s - expect) > tol*abs(expect)) nbad_u = nbad_u + 1
  enddo ; enddo ; enddo
  do k=1,5 ; do j=fx%G%JsdB,fx%G%JedB ; do i=fx%G%isd,fx%G%ied
    expect = -0.2
    ! damp = 1 at the one face, so x = (x0 + target) / 2
    if ((i == iv) .and. (j == jv)) expect = (-0.2 + (real(k) + 0.07*real(j - fx%G%jsc))) / 2.0
    if (abs(st%v(i,j,k)*fx%US%L_T_to_m_s - expect) > tol*abs(expect)) nbad_v = nbad_v + 1
  enddo ; enddo ; enddo
  call check(error, nbad_u, 0, more="only the u face with a given rate is damped")
  call check(error, nbad_v, 0, more="only the v face with a given rate is damped")
  call check(error, st%CS%num_col_u, 1, more="one u column")
  call check(error, st%CS%num_col_v, 1, more="one v column")
  call ALE_sponge_end(st%CS)
  call test_fixture_end(fx)
end subroutine test_uv_rates_in

!> Check that the layer thicknesses that are used to remap the targets are the extents that follow from the
!! specific volume when the model is not Boussinesq.  With a specific volume that is twice that of the reference
!! density the model layers are 200 m thick, and a target on layers of 300, 300 and 400 m with values 1, 2 and 3
!! has remapped values 1, 1.5, 2, 3 and 3 on them.
subroutine test_specific_volume(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(sponge_state), target :: st
  type(thermo_var_ptrs) :: tv
  real, parameter :: remapped(5) = [1.0, 1.5, 2.0, 3.0, 3.0] ! The target remapped to the model layers [conc]
  real :: damp ! The damping rate times the time step [nondim]
  real :: dt ! The time step [T ~> s]
  real :: expect ! The expected value [various]
  logical :: bous ! The saved Boussinesq flag
  integer :: i ! Loop index
  integer :: j ! Loop index
  integer :: k ! Loop index
  integer :: nbad ! The number of mismatches

  call test_fixture_init(fx, "ale_sponge_spv", [character(len=60) :: 'SPONGE = True', &
                         'SPONGE_REMAPPING_SCHEME = "PCM"'])
  bous = fx%GV%Boussinesq
  fx%GV%Boussinesq = .false.
  call setup_state(fx, st, [300.0, 300.0, 400.0])
  do k=1,3 ; st%tgt(:,:,k) = real(k) ; enddo
  allocate(tv%SpV_avg(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5), source=2.0/fx%GV%Rho0)
  call initialize_ALE_sponge(st%Ir, fx%G, fx%GV, fx%PF, st%CS, st%data_h, 3)
  call set_up_ALE_sponge_field(st%tgt, fx%G, fx%GV, st%f1, st%CS, "f1")
  dt = dt_s * fx%US%s_to_T
  call apply_ALE_sponge(st%h, tv, dt, fx%G, fx%GV, fx%US, st%CS, fx%Time)
  fx%GV%Boussinesq = bous

  nbad = 0
  do k=1,5 ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    damp = dt_s * rate_s(i - fx%G%isc + 1, j - fx%G%jsc + 1)
    expect = damp * remapped(k) / (1.0 + damp)
    if (abs(st%f1(i,j,k) - expect) > tol) nbad = nbad + 1
  enddo ; enddo ; enddo
  call check(error, nbad, 0, more="thicknesses from the specific volume are used to remap the target")
  call ALE_sponge_end(st%CS)
  call test_fixture_end(fx)
end subroutine test_specific_volume

!> Check the extents of the layers at u and v points that follow from the specific volume.  With a specific volume
!! twice the inverse of the reference density the model layers are 200 m thick, and a target on layers of 100, 300,
!! 200, 200 and 200 m with values 1 to 5 has the remapped values 1.5, 2, 3, 4 and 5 on them.
subroutine test_specific_volume_uv(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(sponge_state), target :: st
  type(thermo_var_ptrs) :: tv
  real, parameter :: remapped(5) = [1.5, 2.0, 3.0, 4.0, 5.0] ! The target remapped to the model layers [m s-1]
  real :: dt ! The time step [T ~> s]
  real :: damp ! The damping rate times the time step [nondim]
  real :: expect ! The expected value [various]
  logical :: bous ! The saved Boussinesq flag
  integer :: i ! Loop index
  integer :: j ! Loop index
  integer :: k ! Loop index
  integer :: nbad_u ! The number of mismatches

  call test_fixture_init(fx, "ale_sponge_spv_uv", [character(len=60) :: 'SPONGE = True', 'SPONGE_UV = True', &
                         'SPONGE_REMAPPING_SCHEME = "PCM"'])
  bous = fx%GV%Boussinesq
  fx%GV%Boussinesq = .false.
  call setup_state(fx, st, [100.0, 300.0, 200.0, 200.0, 200.0])
  call setup_velocity(fx, st)
  allocate(tv%SpV_avg(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5), source=2.0/fx%GV%Rho0)
  call initialize_ALE_sponge(st%Ir, fx%G, fx%GV, fx%PF, st%CS, st%data_h, 5)
  call init_ALE_sponge_diags(fx%Time, fx%G, fx%diag, st%CS, fx%US)
  call set_up_velocities(fx, st, 5)
  dt = dt_s * fx%US%s_to_T
  call apply_ALE_sponge(st%h, tv, dt, fx%G, fx%GV, fx%US, st%CS, fx%Time)
  fx%GV%Boussinesq = bous

  nbad_u = 0
  do k=1,5 ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec-1
    damp = dt_s * 0.5 * (st%Ir(i,j) + st%Ir(i+1,j)) * fx%US%s_to_T
    expect = (0.3 + damp*(remapped(k) + 0.05*real(i - fx%G%isc))) / (1.0 + damp)
    if (abs(st%u(i,j,k)*fx%US%L_T_to_m_s - expect) > tol*abs(expect)) nbad_u = nbad_u + 1
  enddo ; enddo ; enddo
  call check(error, nbad_u, 0, more="u points use the layer extents from the specific volume")
  call ALE_sponge_end(st%CS)
  call test_fixture_end(fx)
end subroutine test_specific_volume_uv

!> Check the rotation of a sponge.  A rotation by 180 degrees of this grid keeps its shape, so that the rotated sponge
!! can be used with the same grid.  Damping the tracers rotated with the sponge must give the rotated result of
!! damping the original tracers, and the target thicknesses are rotated with the columns.
subroutine test_rotate(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(sponge_state), target :: st
  type(thermo_var_ptrs) :: tv
  type(ALE_sponge_CS), pointer :: rot => NULL()
  real, allocatable, target :: f_rot(:,:,:) ! The rotated tracer [conc]
  real, allocatable, target :: f_back(:,:,:) ! The rotated tracer, rotated back [conc]
  real, allocatable :: f_start(:,:,:) ! The tracer before damping [conc]
  real, allocatable :: data_h(:,:,:) ! The thicknesses of the sponge target data [H ~> m or kg m-2]
  real, allocatable :: data_h_rot(:,:,:) ! The target thicknesses of the rotated sponge [Z ~> m]
  real, allocatable :: mask_r(:,:) ! A rotated array [nondim or Z ~> m]
  real, allocatable :: mask_o(:,:) ! The sponge mask as a real number [nondim]
  real, allocatable :: mask_o_rot(:,:) ! The rotated sponge mask as a real number [nondim]
  logical, allocatable :: mask(:,:) ! True where there is sponge at a tracer point
  logical, allocatable :: mask_rot(:,:) ! True where there is sponge in the rotated sponge
  real :: dt ! The time step [T ~> s]
  integer :: turns ! The number of quarter turns
  integer :: i ! Loop index
  integer :: j ! Loop index
  integer :: k ! Loop index
  integer :: n ! Loop index
  real :: err_max ! The largest difference [various]

  call test_fixture_init(fx, "ale_sponge_rotate", [character(len=60) :: 'SPONGE = True', &
                         'SPONGE_REMAPPING_SCHEME = "PCM"'])
  call setup_state(fx, st, [150.0, 150.0, 200.0])
  do k=1,3 ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    st%tgt(i,j,k) = real(k) + 0.1*real(i) + 0.3*real(j)
  enddo ; enddo ; enddo
  call initialize_ALE_sponge(st%Ir, fx%G, fx%GV, fx%PF, st%CS, st%data_h, 3)
  do k=1,5 ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    st%f1(i,j,k) = 10.0 + real(k) + 0.5*real(i) - 0.25*real(j)
  enddo ; enddo ; enddo
  call set_up_ALE_sponge_field(st%tgt, fx%G, fx%GV, st%f1, st%CS, "f1", sp_long_name="Tracer one", sp_unit="K")
  dt = dt_s * fx%US%s_to_T

  do n=1,2
    turns = 2*(n-1)   ! No rotation, then a half turn
    rot => NULL()
    call rotate_ALE_sponge(st%CS, fx%G, rot, fx%G, fx%GV, fx%US, turns, fx%PF)
    call check(error, associated(rot), more="the rotated sponge is created")
    call check(error, st%CS%num_col, rot%num_col, more="rotation keeps the number of columns")
    call check(error, rot%fldno, 1, more="rotation re-registers the field")

    ! The columns that are in the rotated sponge are the rotated columns of the original.
    allocate(mask(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed)) ; allocate(mask_rot(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
    call get_ALE_sponge_thicknesses(fx%G, fx%GV, data_h, mask, st%CS, data_h_in_Z=.true.)
    call get_ALE_sponge_thicknesses(fx%G, fx%GV, data_h_rot, mask_rot, rot, data_h_in_Z=.true.)
    allocate(mask_o(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed)) ; allocate(mask_o_rot, mold=mask_o)
    allocate(mask_r, mold=mask_o)
    mask_o(:,:) = 0.0 ; where (mask) mask_o = 1.0
    mask_o_rot(:,:) = 0.0 ; where (mask_rot) mask_o_rot = 1.0
    call rotate_array(mask_o, turns, mask_r)
    call check_real(error, maxval(abs(mask_r - mask_o_rot)), 0.0, thr=0.0, more="the sponge columns are rotated")
    err_max = 0.0
    do k=1,3
      call rotate_array(data_h(:,:,k), turns, mask_r)
      err_max = max(err_max, maxval(abs(merge(mask_r - data_h_rot(:,:,k), 0.0, mask_o_rot > 0.0))))
    enddo
    call check_real(error, err_max, 0.0, thr=tol*maxval(data_h), more="the target thicknesses are rotated")

    ! Damp the rotated tracer with the rotated sponge, and rotate it back.
    allocate(f_rot, mold=st%f1) ; allocate(f_back, mold=st%f1) ; allocate(f_start, source=st%f1)
    call rotate_array(st%f1, turns, f_rot)
    call update_ALE_sponge_field(rot, st%f1, fx%G, fx%GV, f_rot)
    call apply_ALE_sponge(st%h, tv, dt, fx%G, fx%GV, fx%US, rot, fx%Time)
    call rotate_array(f_rot, -turns, f_back)
    call apply_ALE_sponge(st%h, tv, dt, fx%G, fx%GV, fx%US, st%CS, fx%Time)
    err_max = 0.0
    do k=1,5
      err_max = max(err_max, maxval(abs(f_back(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,k) - &
                                        st%f1(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,k))))
    enddo
    call check_real(error, err_max, 0.0, thr=tol*maxval(abs(st%f1)), more="damping the rotated sponge and tracer "// &
                    "agrees with the original")
    call check(error, maxval(abs(f_back - f_start)) > 0.0, more="the damping changed the tracer")
    deallocate(f_rot, f_back, f_start, mask, mask_rot, mask_o, mask_o_rot, mask_r, data_h, data_h_rot)
    call ALE_sponge_end(rot)
  enddo
  call ALE_sponge_end(st%CS)
  call test_fixture_end(fx)
end subroutine test_rotate

!> Check the set up of the time-varying sponge, which finds the same columns as the fixed one and reads the
!! parameters that are specific to it.  The older remapping answers, restoring rates given at u and v points, and the
!! thicknesses that are negligible in a model that is not Boussinesq are covered.
subroutine test_varying_init(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(sponge_state), target :: st
  type(ALE_sponge_CS), pointer :: CSv => NULL()
  logical, allocatable :: mask(:,:) ! True where there is sponge at a tracer point
  real, allocatable :: data_h(:,:,:) ! The thicknesses of the sponge target data [H ~> m or kg m-2]
  real, allocatable :: Ir_u(:,:) ! The restoring rate at u points [T-1 ~> s-1]
  real, allocatable :: Ir_v(:,:) ! The restoring rate at v points [T-1 ~> s-1]
  logical :: bous ! The saved Boussinesq flag
  logical :: semi ! The saved semi-Boussinesq flag
  integer :: pass ! The index of a pass

  call test_fixture_init(fx, "ale_sponge_varying", [character(len=60) :: 'SPONGE = True', 'SPONGE_UV = True', &
                         'SPONGE_DATA_ONGRID = True', 'VARYING_SPONGE_MASK_THICKNESS = 0.5', &
                         'REMAPPING_ANSWER_DATE = 20180101'])
  call setup_state(fx, st, [100.0])
  call initialize_ALE_sponge(st%Ir, fx%G, fx%GV, fx%US, fx%PF, CSv)
  call check(error, associated(CSv), more="time-varying control structure is allocated")
  call check(error, CSv%time_varying_sponges, more="the sponge is flagged as time-varying")
  call check(error, CSv%spongeDataOngrid, more="SPONGE_DATA_ONGRID is read")
  call check_real(error, CSv%varying_input_dz_mask, 0.5*fx%US%m_to_Z, thr=tol, &
                  more="VARYING_SPONGE_MASK_THICKNESS is read in Z units")
  call check(error, CSv%remap_answer_date, 20180101, more="REMAPPING_ANSWER_DATE is read")
  call check(error, CSv%num_col, 6, more="the same six columns as with a fixed sponge")
  call check(error, CSv%num_col_u > 0, more="there are u points in the sponge")
  call check(error, CSv%num_col_v > 0, more="there are v points in the sponge")
  allocate(mask(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
  call get_ALE_sponge_thicknesses(fx%G, fx%GV, data_h, mask, CSv)
  call check(error, count(mask), 6, more="the mask of the sponge columns")
  ! A second call with the control structure in place only warns.
  call initialize_ALE_sponge(st%Ir, fx%G, fx%GV, fx%US, fx%PF, CSv)
  call check(error, CSv%num_col, 6, more="a repeated initialization leaves the sponge as it was")
  call ALE_sponge_end(CSv)

  ! Restoring rates that are given at one u point and one v point, which are the only ones in the sponge.
  allocate(Ir_u(fx%G%IsdB:fx%G%IedB, fx%G%jsd:fx%G%jed), source=0.0)
  allocate(Ir_v(fx%G%isd:fx%G%ied, fx%G%JsdB:fx%G%JedB), source=0.0)
  Ir_u(fx%G%isc, fx%G%jsc) = 1.0e-3 * fx%US%T_to_s ; Ir_v(fx%G%isc, fx%G%jsc) = 1.0e-3 * fx%US%T_to_s
  call initialize_ALE_sponge(st%Ir, fx%G, fx%GV, fx%US, fx%PF, CSv, Iresttime_u_in=Ir_u, Iresttime_v_in=Ir_v)
  call check(error, CSv%num_col_u, 1, more="one u point has a restoring rate that is given")
  call check(error, CSv%num_col_v, 1, more="one v point has a restoring rate that is given")
  call check(error, CSv%col_i_u(1), fx%G%isc, more="the zonal index of the u point")
  call check(error, CSv%col_j_v(1), fx%G%jsc, more="the meridional index of the v point")
  call ALE_sponge_end(CSv)

  ! The negligible thicknesses depend on the form of the Boussinesq approximation if the older remapping is used.
  bous = fx%GV%Boussinesq ; semi = fx%GV%semi_Boussinesq
  do pass=1,2
    fx%GV%Boussinesq = .false. ; fx%GV%semi_Boussinesq = (pass == 1)
    call initialize_ALE_sponge(st%Ir, fx%G, fx%GV, fx%US, fx%PF, CSv)
    call check(error, CSv%num_col, 6, more="the columns do not depend on the Boussinesq approximation")
    call ALE_sponge_end(CSv)
  enddo
  fx%GV%Boussinesq = bous ; fx%GV%semi_Boussinesq = semi
  call test_fixture_end(fx)
end subroutine test_varying_init

!> Write the fields T, U and V, on levels at depths of 50, 150, 250, 350 and 450 m to a netCDF file on the model grid:
!! T = k + 0.1 (i - 1) + 0.2 (j - 1) for the indices i and j in the computational domain and the level k, with
!! U = 2 T and V = -T.  The file has a time axis with a calendar, which is needed for the time interpolation, and one
!! time record, so the fields do not vary with time.  The bottom level can be missing.  It is written with the
!! netCDF library directly, because the model's file routines do not write the calendar of the time axis.
subroutine write_sponge_file(fx, filename, missing_bottom)
  type(test_fixture_type), intent(in) :: fx       !< The model setup
  character(len=*),        intent(in) :: filename !< The name of the file
  logical,                 intent(in) :: missing_bottom !< If true, the bottom level of the fields is missing
  ! Local variables
  character(len=1), parameter :: name(3) = ["T", "U", "V"] ! The names of the fields
  real, allocatable :: a(:,:,:,:) ! The field to write [conc]
  integer :: ncid, dim_x, dim_y, dim_z, dim_t, var_x, var_y, var_z, var_t, var_f(3) ! NetCDF identifiers
  integer :: i ! Loop index
  integer :: j ! Loop index
  integer :: k ! Loop index
  integer :: n ! Loop index
  integer :: ni ! The number of columns
  integer :: nj ! The number of rows

  ni = fx%G%iec - fx%G%isc + 1 ; nj = fx%G%jec - fx%G%jsc + 1
  call nc_check(nf90_create(filename, NF90_CLOBBER, ncid))
  call nc_check(nf90_def_dim(ncid, "lon", ni, dim_x)) ; call nc_check(nf90_def_dim(ncid, "lat", nj, dim_y))
  call nc_check(nf90_def_dim(ncid, "z", 5, dim_z)) ; call nc_check(nf90_def_dim(ncid, "Time", NF90_UNLIMITED, dim_t))
  call nc_check(nf90_def_var(ncid, "lon", NF90_DOUBLE, [dim_x], var_x))
  call nc_check(nf90_put_att(ncid, var_x, "cartesian_axis", "X"))
  call nc_check(nf90_put_att(ncid, var_x, "units", "degrees_E"))
  call nc_check(nf90_def_var(ncid, "lat", NF90_DOUBLE, [dim_y], var_y))
  call nc_check(nf90_put_att(ncid, var_y, "cartesian_axis", "Y"))
  call nc_check(nf90_put_att(ncid, var_y, "units", "degrees_N"))
  call nc_check(nf90_def_var(ncid, "z", NF90_DOUBLE, [dim_z], var_z))
  call nc_check(nf90_put_att(ncid, var_z, "cartesian_axis", "Z"))
  call nc_check(nf90_put_att(ncid, var_z, "units", "m"))
  call nc_check(nf90_put_att(ncid, var_z, "positive", "down"))
  call nc_check(nf90_def_var(ncid, "Time", NF90_DOUBLE, [dim_t], var_t))
  call nc_check(nf90_put_att(ncid, var_t, "cartesian_axis", "T"))
  call nc_check(nf90_put_att(ncid, var_t, "units", "days since 2001-01-01 00:00:00"))
  call nc_check(nf90_put_att(ncid, var_t, "calendar", "gregorian"))
  do n=1,3
    call nc_check(nf90_def_var(ncid, name(n), NF90_DOUBLE, [dim_x, dim_y, dim_z, dim_t], var_f(n)))
    call nc_check(nf90_put_att(ncid, var_f(n), "units", "m s-1"))
    call nc_check(nf90_put_att(ncid, var_f(n), "missing_value", -1.0e20))
  enddo
  call nc_check(nf90_enddef(ncid))
  call nc_check(nf90_put_var(ncid, var_x, 90.0 + [(real(i), i=1,ni)]))
  call nc_check(nf90_put_var(ncid, var_y, 10.0 + [(real(j), j=1,nj)]))
  call nc_check(nf90_put_var(ncid, var_z, [50.0, 150.0, 250.0, 350.0, 450.0]))
  call nc_check(nf90_put_var(ncid, var_t, [0.0]))
  allocate(a(ni, nj, 5, 1), source=0.0)
  do n=1,3
    do k=1,5 ; do j=1,nj ; do i=1,ni
      a(i,j,k,1) = real(k) + 0.1*real(i - 1) + 0.2*real(j - 1)
      if (n == 2) a(i,j,k,1) = 2.0 * a(i,j,k,1)
      if (n == 3) a(i,j,k,1) = -a(i,j,k,1)
      if (missing_bottom .and. (k == 5)) a(i,j,k,1) = -1.0e20
    enddo ; enddo ; enddo
    call nc_check(nf90_put_var(ncid, var_f(n), a))
  enddo
  call nc_check(nf90_close(ncid))
end subroutine write_sponge_file

!> Check a time-varying sponge with targets read from a file on the model grid.  The file has levels at 50 m
!! intervals, which are 100 m thick like the model layers, so the target is the file's profile T, U and V, remapped
!! with the piecewise constant scheme.  The new fields are (x + damp target) / (1 + damp) in the sponge columns, with
!! the target at u and v points the mean of the values at the two tracer points of the face.
subroutine test_varying_file(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(sponge_state), target :: st
  type(thermo_var_ptrs) :: tv
  real :: dt ! The time step [T ~> s]
  real :: damp ! The damping rate times the time step [nondim]
  real :: expect ! The expected value [various]
  real :: t_u ! The target at a u point [m s-1]
  real :: t_v ! The target at a v point [m s-1]
  integer :: i ! Loop index
  integer :: j ! Loop index
  integer :: k ! Loop index
  integer :: nbad ! The number of mismatches
  integer :: nbad_u ! The number of mismatches
  integer :: nbad_v ! The number of mismatches

  call set_calendar_type(GREGORIAN)
  call test_fixture_init(fx, "ale_sponge_file", [character(len=60) :: 'SPONGE = True', 'SPONGE_UV = True', &
                         'SPONGE_DATA_ONGRID = True', 'SPONGE_REMAPPING_SCHEME = "PCM"'])
  call remove_file("ale_sponge_file.nc")
  call write_sponge_file(fx, "ale_sponge_file.nc", .false.)
  call setup_state(fx, st, [100.0])
  call setup_velocity(fx, st)
  do k=1,5 ; st%f1(:,:,k) = 10.0 + real(k) ; enddo
  call initialize_ALE_sponge(st%Ir, fx%G, fx%GV, fx%US, fx%PF, st%CS)
  call set_up_ALE_sponge_field("ale_sponge_file.nc", "T", fx%Time, fx%G, fx%GV, fx%US, st%f1, st%CS, "T")
  call set_up_ALE_sponge_vel_field("ale_sponge_file.nc", "U", "ale_sponge_file.nc", "V", fx%Time, fx%G, fx%GV, &
                                   fx%US, st%CS, st%u, st%v, scale=fx%US%m_s_to_L_T)
  call check(error, st%CS%fldno, 1, more="one field is registered")
  dt = dt_s * fx%US%s_to_T
  call apply_ALE_sponge(st%h, tv, dt, fx%G, fx%GV, fx%US, st%CS, fx%Time)

  nbad = 0 ; nbad_u = 0 ; nbad_v = 0
  do k=1,5 ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    damp = dt_s * rate_s(i - fx%G%isc + 1, j - fx%G%jsc + 1)
    expect = (10.0 + real(k) + damp*(real(k) + 0.1*real(i - fx%G%isc) + 0.2*real(j - fx%G%jsc))) / (1.0 + damp)
    if (abs(st%f1(i,j,k) - expect) > 1.0e-10*abs(expect)) nbad = nbad + 1
  enddo ; enddo ; enddo
  call check(error, nbad, 0, more="the tracer relaxes toward the data in the file")

  ! U = 2 T at tracer points, whose mean over a u face is 2 (k + 0.1 (i - 1 + 1/2) + 0.2 (j - 1)), where the face
  ! at the western and eastern edges of the domain joins the last and first columns, which are 3 columns apart, so
  ! that the mean over them has i - 1 + 1/2 replaced by 3/2.  V = -T has a mean over a v face of
  ! -(k + 0.1 (i - 1) + 0.2 (j - 1 + 1/2)).  The faces at the northern and southern walls are not in the sponge.
  do k=1,5 ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%IsdB,fx%G%IedB
    damp = 0.0
    if ((i >= fx%G%isc-1) .and. (i <= fx%G%iec) .and. (j >= fx%G%jsc) .and. (j <= fx%G%jec)) &
      damp = dt_s * 0.5 * (st%Ir(i,j) + st%Ir(i+1,j)) * fx%US%s_to_T
    if (fx%G%mask2dCu(i,j) == 0.0) damp = 0.0
    t_u = 2.0 * (real(k) + 0.1*(real(i - fx%G%isc) + 0.5) + 0.2*real(j - fx%G%jsc))
    if ((i == fx%G%isc-1) .or. (i == fx%G%iec)) t_u = 2.0 * (real(k) + 0.15 + 0.2*real(j - fx%G%jsc))
    expect = (0.3 + damp*t_u) / (1.0 + damp)
    if (abs(st%u(i,j,k)*fx%US%L_T_to_m_s - expect) > 1.0e-10*abs(expect)) nbad_u = nbad_u + 1
  enddo ; enddo ; enddo
  do k=1,5 ; do j=fx%G%JsdB,fx%G%JedB ; do i=fx%G%isd,fx%G%ied
    damp = 0.0
    if ((j >= fx%G%jsc-1) .and. (j <= fx%G%jec) .and. (i >= fx%G%isc) .and. (i <= fx%G%iec)) &
      damp = dt_s * 0.5 * (st%Ir(i,j) + st%Ir(i,j+1)) * fx%US%s_to_T
    if (fx%G%mask2dCv(i,j) == 0.0) damp = 0.0
    t_v = -(real(k) + 0.1*real(i - fx%G%isc) + 0.2*(real(j - fx%G%jsc) + 0.5))
    expect = (-0.2 + damp*t_v) / (1.0 + damp)
    if (abs(st%v(i,j,k)*fx%US%L_T_to_m_s - expect) > 1.0e-10*abs(expect)) nbad_v = nbad_v + 1
  enddo ; enddo ; enddo
  call check(error, nbad_u, 0, more="u relaxes toward the mean of the data in the file at the two tracer points")
  call check(error, nbad_v, 0, more="v relaxes toward the mean of the data in the file at the two tracer points")
  call ALE_sponge_end(st%CS)
  call remove_file("ale_sponge_file.nc")
  call test_fixture_end(fx)
end subroutine test_varying_file

!> Check a time-varying sponge with the bottom level of the data missing.  The target in the layers that have
!! no data is the value of the layer above, so that the fifth target is that of the fourth.  The velocities are
!! checked in the layers that have data.
subroutine test_varying_missing(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(sponge_state), target :: st
  type(thermo_var_ptrs) :: tv
  real :: dt ! The time step [T ~> s]
  real :: damp ! The damping rate times the time step [nondim]
  real :: expect ! The expected value [various]
  real :: t_u ! The target at a u point [m s-1]
  integer :: i ! Loop index
  integer :: j ! Loop index
  integer :: k ! Loop index
  integer :: nbad ! The number of mismatches
  integer :: nbad_u ! The number of mismatches

  call set_calendar_type(GREGORIAN)
  call test_fixture_init(fx, "ale_sponge_missing", [character(len=60) :: 'SPONGE = True', 'SPONGE_UV = True', &
                         'SPONGE_DATA_ONGRID = True', 'SPONGE_REMAPPING_SCHEME = "PCM"'])
  call remove_file("ale_sponge_missing.nc")
  call write_sponge_file(fx, "ale_sponge_missing.nc", .true.)
  call setup_state(fx, st, [100.0])
  call setup_velocity(fx, st)
  do k=1,5 ; st%f1(:,:,k) = 10.0 + real(k) ; enddo
  call initialize_ALE_sponge(st%Ir, fx%G, fx%GV, fx%US, fx%PF, st%CS)
  call set_up_ALE_sponge_field("ale_sponge_missing.nc", "T", fx%Time, fx%G, fx%GV, fx%US, st%f1, st%CS, "T")
  call set_up_ALE_sponge_vel_field("ale_sponge_missing.nc", "U", "ale_sponge_missing.nc", "V", fx%Time, fx%G, &
                                   fx%GV, fx%US, st%CS, st%u, st%v, scale=fx%US%m_s_to_L_T)
  dt = dt_s * fx%US%s_to_T
  call apply_ALE_sponge(st%h, tv, dt, fx%G, fx%GV, fx%US, st%CS, fx%Time)

  nbad = 0 ; nbad_u = 0
  do k=1,5 ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    damp = dt_s * rate_s(i - fx%G%isc + 1, j - fx%G%jsc + 1)
    expect = (10.0 + real(k) + damp*(real(min(k,4)) + 0.1*real(i - fx%G%isc) + 0.2*real(j - fx%G%jsc))) / (1.0 + damp)
    if (abs(st%f1(i,j,k) - expect) > 1.0e-10*abs(expect)) nbad = nbad + 1
  enddo ; enddo ; enddo
  call check(error, nbad, 0, more="the layer without data takes the value of the layer above")
  do k=1,4 ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec-1
    damp = dt_s * 0.5 * (st%Ir(i,j) + st%Ir(i+1,j)) * fx%US%s_to_T
    t_u = 2.0 * (real(k) + 0.1*(real(i - fx%G%isc) + 0.5) + 0.2*real(j - fx%G%jsc))
    expect = (0.3 + damp*t_u) / (1.0 + damp)
    if (abs(st%u(i,j,k)*fx%US%L_T_to_m_s - expect) > 1.0e-10*abs(expect)) nbad_u = nbad_u + 1
  enddo ; enddo ; enddo
  call check(error, nbad_u, 0, more="u relaxes toward the data in the layers that have data")
  call ALE_sponge_end(st%CS)
  call remove_file("ale_sponge_missing.nc")
  call test_fixture_end(fx)
end subroutine test_varying_missing

!> Check the rotation of a time-varying sponge with no rotation: the rotated sponge damps the tracer in the same
!! way as the original, from the data in the file.
subroutine test_varying_rotate(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(sponge_state), target :: st
  type(thermo_var_ptrs) :: tv
  type(ALE_sponge_CS), pointer :: rot => NULL()
  real, allocatable :: f_0(:,:,:) ! The tracer before damping [conc]
  real, allocatable :: f_1(:,:,:) ! The tracer after damping [conc]
  real :: dt ! The time step [T ~> s]
  integer :: k ! Loop index

  call set_calendar_type(GREGORIAN)
  call test_fixture_init(fx, "ale_sponge_vrotate", [character(len=60) :: 'SPONGE = True', &
                         'SPONGE_DATA_ONGRID = True', 'SPONGE_REMAPPING_SCHEME = "PCM"'])
  call remove_file("ale_sponge_vrotate.nc")
  call write_sponge_file(fx, "ale_sponge_vrotate.nc", .false.)
  call setup_state(fx, st, [100.0])
  do k=1,5 ; st%f1(:,:,k) = 10.0 + real(k) ; enddo
  call initialize_ALE_sponge(st%Ir, fx%G, fx%GV, fx%US, fx%PF, st%CS)
  call set_up_ALE_sponge_field("ale_sponge_vrotate.nc", "T", fx%Time, fx%G, fx%GV, fx%US, st%f1, st%CS, "T")
  allocate(f_0, source=st%f1)
  dt = dt_s * fx%US%s_to_T
  call apply_ALE_sponge(st%h, tv, dt, fx%G, fx%GV, fx%US, st%CS, fx%Time)
  allocate(f_1, source=st%f1)
  call rotate_ALE_sponge(st%CS, fx%G, rot, fx%G, fx%GV, fx%US, 0, fx%PF)
  call check(error, rot%time_varying_sponges, more="the rotated sponge is time-varying")
  call check(error, rot%fldno, 1, more="the rotated sponge has the field")
  call check(error, rot%num_col, st%CS%num_col, more="the rotated sponge has the same columns")
  st%f1(:,:,:) = f_0(:,:,:)
  call apply_ALE_sponge(st%h, tv, dt, fx%G, fx%GV, fx%US, rot, fx%Time)
  call check_real(error, maxval(abs(st%f1 - f_1)), 0.0, thr=0.0, more="the rotated sponge damps in the same way")
  call check(error, maxval(abs(st%f1 - f_0)) > 0.0, more="the tracer was damped")
  call ALE_sponge_end(rot)
  call ALE_sponge_end(st%CS)
  call remove_file("ale_sponge_vrotate.nc")
  call test_fixture_end(fx)
end subroutine test_varying_rotate

!> Check the sponge tendency diagnostics of a tracer, u and v, which a driver requests.  They are registered with
!! positive ids, and posting them does not change the damped fields: after setting the ids to -1 and damping the
!! original fields again the fields are the same, and they agree with the relaxation that the tests without
!! diagnostics check.  The target is the profile of test_relax_velocity, on layers of 50, 150, 100, 100 and 100 m,
!! which is remapped as 1.5, 2, 3, 4 and 5 on the model layers.
subroutine test_diags(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(sponge_state), target :: st
  type(thermo_var_ptrs) :: tv
  real, parameter :: remapped(5) = [1.5, 2.0, 3.0, 4.0, 5.0] ! The target remapped to the model layers [conc]
  real, allocatable, dimension(:,:,:) :: f1_0 ! The initial first tracer [conc]
  real, allocatable, target, dimension(:,:,:) :: f2 ! A second tracer, which has no units [conc]
  real, allocatable, dimension(:,:,:) :: u_0 ! The initial zonal velocity [L T-1 ~> m s-1]
  real, allocatable, dimension(:,:,:) :: v_0 ! The initial meridional velocity [L T-1 ~> m s-1]
  real, allocatable, dimension(:,:,:) :: f1_on ! The tracer damped with diagnostics [conc]
  real, allocatable, dimension(:,:,:) :: u_on ! The zonal velocity damped with diagnostics [L T-1 ~> m s-1]
  real, allocatable, dimension(:,:,:) :: v_on ! The meridional velocity damped with diagnostics [L T-1 ~> m s-1]
  real :: dt ! The time step [T ~> s]
  real :: damp ! The damping rate times the time step [nondim]
  real :: expect ! The expected value [various]
  integer :: i ! Loop index
  integer :: j ! Loop index
  integer :: k ! Loop index

  call test_fixture_init(fx, "ale_sponge_diags", [character(len=60) :: 'SPONGE = True', 'SPONGE_UV = True', &
                         'SPONGE_REMAPPING_SCHEME = "PCM"'])
  call setup_state(fx, st, [50.0, 150.0, 100.0, 100.0, 100.0])
  call setup_velocity(fx, st)
  do k=1,5 ; st%tgt(:,:,k) = real(k) ; st%f1(:,:,k) = 10.0 + real(k) ; enddo
  call initialize_ALE_sponge(st%Ir, fx%G, fx%GV, fx%PF, st%CS, st%data_h, 5)
  call set_up_ALE_sponge_field(st%tgt, fx%G, fx%GV, st%f1, st%CS, "f1", sp_unit="K")
  allocate(f2(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,5))
  do k=1,5 ; f2(:,:,k) = 20.0 - real(k) ; enddo
  call set_up_ALE_sponge_field(st%tgt, fx%G, fx%GV, f2, st%CS, "f2")  ! This field has no units
  call set_up_velocities(fx, st, 5)
  call init_ALE_sponge_diags(fx%Time, fx%G, fx%diag, st%CS, fx%US)
  call check(error, st%CS%fldno, 2, more="two tracers are damped")
  call check(error, st%CS%id_sp_tendency(1) > 0, more="the tracer tendency is registered")
  call check(error, st%CS%id_sp_u_tendency > 0, more="the u tendency is registered")
  call check(error, st%CS%id_sp_v_tendency > 0, more="the v tendency is registered")

  allocate(f1_0, source=st%f1) ; allocate(u_0, source=st%u) ; allocate(v_0, source=st%v)
  dt = dt_s * fx%US%s_to_T
  call enable_averaging(dt_s, fx%Time, fx%diag)
  call apply_ALE_sponge(st%h, tv, dt, fx%G, fx%GV, fx%US, st%CS, fx%Time)
  allocate(f1_on, source=st%f1) ; allocate(u_on, source=st%u) ; allocate(v_on, source=st%v)
  do k=1,5 ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    damp = dt_s * rate_s(i - fx%G%isc + 1, j - fx%G%jsc + 1)
    expect = (10.0 + real(k) + damp*remapped(k)) / (1.0 + damp)
    call check_real(error, f1_on(i,j,k), expect, thr=tol*abs(expect), more="tracer with diagnostics is relaxed")
    expect = (20.0 - real(k) + damp*remapped(k)) / (1.0 + damp)
    call check_real(error, f2(i,j,k), expect, thr=tol*abs(expect), &
                    more="tracer with no units and with diagnostics is relaxed")
  enddo ; enddo ; enddo

  st%CS%id_sp_tendency(1) = -1 ; st%CS%id_sp_u_tendency = -1 ; st%CS%id_sp_v_tendency = -1
  st%f1(:,:,:) = f1_0(:,:,:) ; st%u(:,:,:) = u_0(:,:,:) ; st%v(:,:,:) = v_0(:,:,:)
  call apply_ALE_sponge(st%h, tv, dt, fx%G, fx%GV, fx%US, st%CS, fx%Time)
  call disable_averaging(fx%diag)
  call check_real(error, maxval(abs(st%f1 - f1_on)), 0.0, thr=0.0, more="the tracer is unchanged by the diagnostics")
  call check_real(error, maxval(abs(st%u - u_on)), 0.0, thr=0.0, more="u is unchanged by the diagnostics")
  call check_real(error, maxval(abs(st%v - v_on)), 0.0, thr=0.0, more="v is unchanged by the diagnostics")
  call check(error, maxval(abs(st%u - u_0)) > 0.0, more="u was damped")
  call ALE_sponge_end(st%CS)
  call test_fixture_end(fx)
end subroutine test_diags

!> Check that ending the sponge releases the control structure
subroutine test_end(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(sponge_state), target :: st

  call test_fixture_init(fx, "ale_sponge_end", [character(len=60) :: 'SPONGE = True', 'SPONGE_UV = True'])
  call setup_state(fx, st, [500.0])
  call setup_velocity(fx, st)
  call initialize_ALE_sponge(st%Ir, fx%G, fx%GV, fx%PF, st%CS, st%data_h, 1)
  call set_up_ALE_sponge_field(st%tgt, fx%G, fx%GV, st%f1, st%CS, "f1")
  call check(error, associated(st%CS), more="the sponge exists before it is ended")
  call ALE_sponge_end(st%CS)
  call check(error, .not.associated(st%CS), more="the control structure is released")
  call ALE_sponge_end(st%CS)
  call test_fixture_end(fx)
end subroutine test_end

end module MOM_ALE_sponge_tests
