! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the sponges of the isopycnal (layered) mode, MOM_sponge: finding the columns in the sponge, damping
!! the tracers and the interface heights toward their reference values, the layer thicknesses and entrainment
!! that follow, the mixed layer density and the sponges of the zonal means.
!!
!! The tests use the shared grid of the test fixture and layers that are 100 m thick, in sponge columns with a
!! damping rate times the time step of 0.5.  The interface motion w across the interface above a layer is
!! w = (e - e_ref) damp, for the interface height e and its reference value e_ref (with the stretching of the
!! reference profile that makes the bottom depths agree), and the layer thickness changes by
!! h + w_below - w, so that the column thickness is conserved when the surface is not damped.  The new tracer is
!! (h x + R (damp h + inflow)) / (h (1 + damp) + inflow) for the reference value R and the mass of water that
!! enters the layer from the neighbors, which is easily found by hand for the cases below.  Inputs are set in
!! MKS units and results are compared in MKS units, so that running the suite with dimensional rescaling tests
!! dimensional consistency.
module MOM_sponge_tests

use MOM_diag_mediator, only : enable_averaging, disable_averaging
use MOM_sponge, only : sponge_CS, initialize_sponge, set_up_sponge_field, set_up_sponge_ML_density
use MOM_sponge, only : apply_sponge, sponge_end, init_sponge_diags
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, check_real_array, fail
use MOM_variables, only : thermo_var_ptrs
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, collect_diag_tests

real, parameter :: dt_s = 1000.0 !< The time step of the tests [s]
real, parameter :: rate_s = 5.0e-4 !< The restoring rate in the sponge columns, which makes damp = 0.5 [s-1]
real, parameter :: tol = 1.0e-12 !< The relative tolerance of comparisons that only differ by rounding [nondim]

!> The data of a test of the sponge
type :: sponge_state
  type(sponge_CS), pointer :: CS => NULL()  !< The sponge control structure
  real, allocatable :: Ir(:,:)      !< The inverse restoring time [T-1 ~> s-1]
  real, allocatable :: eta_ref(:,:,:) !< The interface heights to damp toward [Z ~> m]
  real, allocatable :: h(:,:,:)     !< Layer thicknesses [H ~> m or kg m-2]
  real, allocatable :: ea(:,:,:)    !< The entrainment from above [H ~> m or kg m-2]
  real, allocatable :: eb(:,:,:)    !< The entrainment from below [H ~> m or kg m-2]
  real, allocatable :: f1(:,:,:)    !< A first tracer that is damped [conc]
  real, allocatable :: f2(:,:,:)    !< A second tracer that is damped [conc]
  real, allocatable :: ref1(:,:,:)  !< The reference value of the first tracer [conc]
  real, allocatable :: ref2(:,:,:)  !< The reference value of the second tracer [conc]
  real, allocatable :: Rcv_ml(:,:)  !< The coordinate density of the mixed layer [R ~> kg m-3]
  real, allocatable :: Rcv_ref(:,:) !< The reference coordinate density of the mixed layer [R ~> kg m-3]
end type sponge_state

contains

!> Collect the tests of the layered sponge
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("no sponge unless SPONGE is true", test_unused), &
    new_unittest("tracers relax with the reference at rest", test_relax_at_rest), &
    new_unittest("interfaces moving down and entrainment", test_interface_down), &
    new_unittest("interfaces moving up and entrainment", test_interface_up), &
    new_unittest("stretched reference profile", test_stretched_reference), &
    new_unittest("layers cannot be thinner than Angstrom", test_angstrom_limit), &
    new_unittest("specific volume sets the interface heights", test_specific_volume), &
    new_unittest("bulk mixed layer", test_bulk_mixed_layer), &
    new_unittest("bulk mixed layer, layers lighter than the mixed layer", test_bulk_light_layers), &
    new_unittest("bulk mixed layer, interfaces rising", test_bulk_rising), &
    new_unittest("second initialization warns and keeps the sponge", test_reinit), &
    new_unittest("zonal-mean sponge, tracers", test_i_mean_tracers), &
    new_unittest("zonal-mean sponge, interfaces", test_i_mean_interfaces), &
    new_unittest("zonal-mean sponge, interfaces rising", test_i_mean_interfaces_up), &
    new_unittest("zonal-mean sponge, specific volume", test_i_mean_specific_volume), &
    new_unittest("a field with fewer layers than the model", test_fewer_layers), &
    new_unittest("sponge end", test_end) ]
end subroutine collect_tests

!> Collect the test of the diagnostics of the layered sponge
subroutine collect_diag_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("layered sponge diagnostics", test_diags) ]
end subroutine collect_diag_tests

!> Allocate the arrays of a sponge test and set up the sponge in the columns with i = 2 and 3 of the domain,
!! with model layers that are 100 m thick and a reference profile of the interface depths ref_m (in m), with
!! tracers whose initial values and references vary from layer to layer.
subroutine setup_state(fx, st, ref_m, do_init)
  type(test_fixture_type), intent(in)    :: fx      !< The model setup
  type(sponge_state),      intent(inout) :: st      !< The state to set up
  real,                    intent(in)    :: ref_m(6) !< The depths of the reference interfaces, positive up [m]
  logical,                 intent(in)    :: do_init !< If true, initialize the sponge with these columns
  integer :: i ! Loop index
  integer :: j ! Loop index
  integer :: k ! Loop index

  allocate(st%Ir(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.0)
  allocate(st%eta_ref(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 6))
  allocate(st%h(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5), source=100.0*fx%US%m_to_Z*fx%GV%Z_to_H)
  allocate(st%ea(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5), source=0.0)
  allocate(st%eb(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5), source=0.0)
  allocate(st%f1(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5), source=0.0)
  allocate(st%f2(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5), source=0.0)
  allocate(st%ref1(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5), source=0.0)
  allocate(st%ref2(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5), source=0.0)
  do k=1,6 ; st%eta_ref(:,:,k) = ref_m(k) * fx%US%m_to_Z ; enddo
  do k=1,5
    st%f1(:,:,k) = 10.0*real(k) ; st%ref1(:,:,k) = 3.0*real(k) + 1.0
    st%f2(:,:,k) = 2.0 - 0.5*real(k) ; st%ref2(:,:,k) = -real(k)
  enddo
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    if ((i - fx%G%isc + 1 == 2) .or. (i - fx%G%isc + 1 == 3)) st%Ir(i,j) = rate_s * fx%US%T_to_s
  enddo ; enddo
  if (do_init) then
    call initialize_sponge(st%Ir, st%eta_ref, fx%G, fx%PF, st%CS, fx%GV)
    call set_up_sponge_field(st%ref1, st%f1, fx%G, fx%GV, 5, st%CS)
    call set_up_sponge_field(st%ref2, st%f2, fx%G, fx%GV, 5, st%CS)
  endif
end subroutine setup_state

!> Check one column of the damped state against the expected thicknesses and entrainments (in m), which are
!! given relative to the layer thickness of 100 m, and the tracers relaxed with the inflow of water to each layer
!! that is given in m.  The tracers must start from the values of setup_state.
subroutine check_column(error, fx, st, i, j, h_m, ea_m, eb_m, inflow_m, label)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  type(test_fixture_type), intent(in) :: fx       !< The model setup
  type(sponge_state),      intent(in) :: st       !< The damped state
  integer,                 intent(in) :: i        !< The zonal index of the column
  integer,                 intent(in) :: j        !< The meridional index of the column
  real,                    intent(in) :: h_m(5)   !< The expected layer thicknesses [m]
  real,                    intent(in) :: ea_m(5)  !< The expected entrainment from above [m]
  real,                    intent(in) :: eb_m(5)  !< The expected entrainment from below [m]
  real,                    intent(in) :: inflow_m(5) !< The mass of water that mixes into each layer [m]
  character(len=*),        intent(in) :: label    !< A description of the case
  real :: mH, x0, expect  ! The conversion from m to H [H m-1], an initial tracer and an expected value
  integer :: k ! Loop index

  mH = fx%US%m_to_Z * fx%GV%Z_to_H
  do k=1,5
    call check_real(error, st%h(i,j,k), h_m(k)*mH, thr=tol*100.0*mH, more=label//": thickness of layer "//digit(k))
    call check_real(error, st%ea(i,j,k), ea_m(k)*mH, thr=tol*100.0*mH, more=label//": ea of layer "//digit(k))
    call check_real(error, st%eb(i,j,k), eb_m(k)*mH, thr=tol*100.0*mH, more=label//": eb of layer "//digit(k))
    ! With damp = 0.5, x = (h x0 + R (damp h + inflow)) / (h (1 + damp) + inflow) for the old thickness of 100 m.
    x0 = 10.0*real(k)
    expect = (100.0*x0 + (3.0*real(k) + 1.0)*(50.0 + inflow_m(k))) / (150.0 + inflow_m(k))
    call check_real(error, st%f1(i,j,k), expect, thr=tol*abs(expect), more=label//": tracer 1 of layer "//digit(k))
    x0 = 2.0 - 0.5*real(k)
    expect = (100.0*x0 + (-real(k))*(50.0 + inflow_m(k))) / (150.0 + inflow_m(k))
    call check_real(error, st%f2(i,j,k), expect, thr=tol*max(abs(expect), 1.0), &
                    more=label//": tracer 2 of layer "//digit(k))
  enddo
end subroutine check_column

!> The text of a single digit
function digit(k) result(s)
  integer, intent(in) :: k !< The integer, which is between 0 and 9
  character(len=1) :: s !< Its text

  s = achar(iachar('0') + k)
end function digit

!> Check that every column outside the sponge is unchanged, in the computational domain
subroutine check_outside(error, fx, st, label)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  type(test_fixture_type), intent(in) :: fx    !< The model setup
  type(sponge_state),      intent(in) :: st    !< The damped state
  character(len=*),        intent(in) :: label !< A description of the case
  integer :: i ! Loop index
  integer :: j ! Loop index
  integer :: k ! Loop index
  integer :: nbad ! The number of mismatches

  nbad = 0
  do k=1,5 ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    if ((i - fx%G%isc + 1 == 1) .or. (i - fx%G%isc + 1 == 4)) then
      if (st%f1(i,j,k) /= 10.0*real(k)) nbad = nbad + 1
      if (st%f2(i,j,k) /= 2.0 - 0.5*real(k)) nbad = nbad + 1
      if (st%h(i,j,k) /= 100.0*fx%US%m_to_Z*fx%GV%Z_to_H) nbad = nbad + 1
      if ((st%ea(i,j,k) /= 0.0) .or. (st%eb(i,j,k) /= 0.0)) nbad = nbad + 1
    endif
  enddo ; enddo ; enddo
  call check(error, nbad, 0, more=label//": columns outside the sponge are not changed")
end subroutine check_outside

!> Check that the sponge is not set up unless SPONGE is true, and that the routines are safe without one
subroutine test_unused(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(sponge_state), target :: st
  type(thermo_var_ptrs) :: tv

  call test_fixture_init(fx, "sponge_unused")
  call setup_state(fx, st, [0.0, -100.0, -200.0, -300.0, -400.0, -500.0], .true.)
  call check(error, .not.associated(st%CS), more="no control structure when SPONGE is false")
  call apply_sponge(st%h, tv, 1.0, fx%G, fx%GV, fx%US, st%ea, st%eb, st%CS)
  call check_real(error, maxval(st%f1), 50.0, thr=0.0, more="apply_sponge without a sponge changes nothing")
  call set_up_sponge_ML_density(st%Rcv_ref, fx%G, st%CS)
  call init_sponge_diags(fx%Time, fx%G, fx%GV, fx%US, fx%diag, st%CS)
  call sponge_end(st%CS)
  call test_fixture_end(fx)
end subroutine test_unused

!> Check the columns that are damped, and that with the interfaces at their reference heights the layer
!! thicknesses do not change and the tracers relax as (x + damp R) / (1 + damp)
subroutine test_relax_at_rest(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(sponge_state), target :: st
  type(thermo_var_ptrs) :: tv
  integer :: i ! Loop index
  integer :: j ! Loop index

  call test_fixture_init(fx, "sponge_rest", [character(len=60) :: 'SPONGE = True'])
  call setup_state(fx, st, [0.0, -100.0, -200.0, -300.0, -400.0, -500.0], .true.)
  call check(error, associated(st%CS), more="control structure is allocated with SPONGE true")
  call check(error, st%CS%num_col, 6, more="six columns have a positive rate")
  call check(error, st%CS%fldno, 2, more="two fields are registered")
  call check(error, .not.st%CS%bulkmixedlayer, more="no bulk mixed layer by default")
  call check(error, .not.st%CS%do_i_mean_sponge, more="no zonal-mean sponge by default")
  call apply_sponge(st%h, tv, dt_s*fx%US%s_to_T, fx%G, fx%GV, fx%US, st%ea, st%eb, st%CS)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc+1,fx%G%isc+2
    call check_column(error, fx, st, i, j, [100.0, 100.0, 100.0, 100.0, 100.0], [0.0, 0.0, 0.0, 0.0, 0.0], &
                      [0.0, 0.0, 0.0, 0.0, 0.0], [0.0, 0.0, 0.0, 0.0, 0.0], "reference at rest")
  enddo ; enddo
  call check_outside(error, fx, st, "reference at rest")
  call sponge_end(st%CS)
  call test_fixture_end(fx)
end subroutine test_relax_at_rest

!> Check interfaces 2 and 5 that are 20 m above their references.  With damp = 0.5, w = 10 m through each of
!! them, the lower layer of each is thinner by 10 m and the layer below is thicker.  Working up from the bottom:
!! layer 5 has w = 10 and thins to 90 m; layer 4 has no w of its own, receives the 10 m from below, becomes 110
!! m thick and has eb = 10 m; layers 3 has nothing; layer 2 thins to 90 m like layer 5; layer 1 receives the 10 m
!! and has eb = 10 m.  The column is still 500 m thick.
subroutine test_interface_down(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(sponge_state), target :: st
  type(thermo_var_ptrs) :: tv
  real :: mH ! The conversion from m to H [H m-1]
  real :: total ! The column integral of the target [conc m]
  integer :: i ! Loop index
  integer :: j ! Loop index

  call test_fixture_init(fx, "sponge_down", [character(len=60) :: 'SPONGE = True'])
  call setup_state(fx, st, [0.0, -120.0, -200.0, -300.0, -420.0, -500.0], .true.)
  call apply_sponge(st%h, tv, dt_s*fx%US%s_to_T, fx%G, fx%GV, fx%US, st%ea, st%eb, st%CS)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc+1,fx%G%isc+2
    call check_column(error, fx, st, i, j, [110.0, 90.0, 100.0, 110.0, 90.0], [0.0, 0.0, 0.0, 0.0, 0.0], &
                      [10.0, 0.0, 0.0, 10.0, 0.0], [10.0, 0.0, 0.0, 10.0, 0.0], "down")
    mH = fx%US%m_to_Z * fx%GV%Z_to_H
    total = sum(st%h(i,j,:))
    call check_real(error, total, 500.0*mH, thr=tol*500.0*mH, more="down: the column thickness is conserved")
  enddo ; enddo
  call check_outside(error, fx, st, "down")
  call sponge_end(st%CS)
  call test_fixture_end(fx)
end subroutine test_interface_down

!> Check interface 2 that is 20 m below its reference.  With damp = 0.5, w = -10 m, so layer 2 thickens
!! by 10 m with ea = 10 m, layer 1 thins by 10 m, and layer 2 has an inflow of 10 m.
subroutine test_interface_up(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(sponge_state), target :: st
  type(thermo_var_ptrs) :: tv
  integer :: i ! Loop index
  integer :: j ! Loop index

  call test_fixture_init(fx, "sponge_up", [character(len=60) :: 'SPONGE = True'])
  call setup_state(fx, st, [0.0, -80.0, -200.0, -300.0, -400.0, -500.0], .true.)
  call apply_sponge(st%h, tv, dt_s*fx%US%s_to_T, fx%G, fx%GV, fx%US, st%ea, st%eb, st%CS)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc+1,fx%G%isc+2
    call check_column(error, fx, st, i, j, [90.0, 110.0, 100.0, 100.0, 100.0], [0.0, 10.0, 0.0, 0.0, 0.0], &
                      [0.0, 0.0, 0.0, 0.0, 0.0], [0.0, 10.0, 0.0, 0.0, 0.0], "up")
  enddo ; enddo
  call check_outside(error, fx, st, "up")
  call sponge_end(st%CS)
  call test_fixture_end(fx)
end subroutine test_interface_up

!> Check that the reference profile is stretched so that its bottom is at the bottom of the model column: a
!! reference that has interfaces at twice the depth of the model's has the same interfaces after stretching, so
!! the layers do not change, and the tracers relax in place
subroutine test_stretched_reference(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(sponge_state), target :: st
  type(thermo_var_ptrs) :: tv
  integer :: i ! Loop index
  integer :: j ! Loop index

  call test_fixture_init(fx, "sponge_stretch", [character(len=60) :: 'SPONGE = True'])
  call setup_state(fx, st, [0.0, -200.0, -400.0, -600.0, -800.0, -1000.0], .true.)
  call apply_sponge(st%h, tv, dt_s*fx%US%s_to_T, fx%G, fx%GV, fx%US, st%ea, st%eb, st%CS)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc+1,fx%G%isc+2
    call check_column(error, fx, st, i, j, [100.0, 100.0, 100.0, 100.0, 100.0], [0.0, 0.0, 0.0, 0.0, 0.0], &
                      [0.0, 0.0, 0.0, 0.0, 0.0], [0.0, 0.0, 0.0, 0.0, 0.0], "stretched")
  enddo ; enddo
  call sponge_end(st%CS)
  call test_fixture_end(fx)
end subroutine test_stretched_reference

!> Check that no layer is made thinner than the minimum thickness.  With damp = 0.5 and a reference for interface
!! 5 that is 80 m below the model's, the damping would move 160 m of water out of layer 5, which is only
!! 100 m thick, so w is limited to the thickness above the minimum thickness, the layer is left with the minimum
!! thickness, and layer 4 receives the rest.
subroutine test_angstrom_limit(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(sponge_state), target :: st
  type(thermo_var_ptrs) :: tv
  real :: mH ! The conversion from m to H [H m-1]
  integer :: i ! Loop index
  integer :: j ! Loop index

  call test_fixture_init(fx, "sponge_angstrom", [character(len=60) :: 'SPONGE = True'])
  call setup_state(fx, st, [0.0, -100.0, -200.0, -300.0, -480.0, -500.0], .true.)
  st%Ir(:,:) = 4.0 * st%Ir(:,:)   ! Reinitialize with a damping of 2
  call sponge_end(st%CS)
  call initialize_sponge(st%Ir, st%eta_ref, fx%G, fx%PF, st%CS, fx%GV)
  call set_up_sponge_field(st%ref1, st%f1, fx%G, fx%GV, 5, st%CS)
  call apply_sponge(st%h, tv, dt_s*fx%US%s_to_T, fx%G, fx%GV, fx%US, st%ea, st%eb, st%CS)
  mH = fx%US%m_to_Z * fx%GV%Z_to_H
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc+1,fx%G%isc+2
    call check_real(error, st%h(i,j,5), fx%GV%Angstrom_H, thr=1.0e-12*mH, more="layer 5 is left with Angstrom")
    call check_real(error, st%h(i,j,4), 200.0*mH - fx%GV%Angstrom_H, thr=1.0e-12*100.0*mH, &
                    more="layer 4 receives the water that left layer 5")
    call check_real(error, st%eb(i,j,4), 100.0*mH - fx%GV%Angstrom_H, thr=1.0e-12*100.0*mH, &
                    more="layer 4 has entrained that water from below")
    call check_real(error, sum(st%h(i,j,:)), 500.0*mH, thr=1.0e-12*500.0*mH, more="the column is conserved")
  enddo ; enddo
  call sponge_end(st%CS)
  call test_fixture_end(fx)
end subroutine test_angstrom_limit

!> Check that the interface heights are found from the specific volume when the model is not Boussinesq.  With a
!! specific volume that is twice the inverse of the reference density, a layer that is 100 H thick extends 200 m
!! and a conversion from the interface displacement to a thickness that is half as big, so that the results are
!! those of a reference profile with interface displacements that are twice as large.
subroutine test_specific_volume(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(sponge_state), target :: st
  type(thermo_var_ptrs) :: tv
  logical :: bous ! The saved Boussinesq flag
  integer :: i ! Loop index
  integer :: j ! Loop index

  call test_fixture_init(fx, "sponge_spv", [character(len=60) :: 'SPONGE = True'])
  bous = fx%GV%Boussinesq
  fx%GV%Boussinesq = .false.
  allocate(tv%SpV_avg(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5), source=2.0/fx%GV%Rho0)
  call setup_state(fx, st, [0.0, -240.0, -400.0, -600.0, -840.0, -1000.0], .true.)
  call apply_sponge(st%h, tv, dt_s*fx%US%s_to_T, fx%G, fx%GV, fx%US, st%ea, st%eb, st%CS)
  fx%GV%Boussinesq = bous
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc+1,fx%G%isc+2
    call check_column(error, fx, st, i, j, [110.0, 90.0, 100.0, 110.0, 90.0], [0.0, 0.0, 0.0, 0.0, 0.0], &
                      [10.0, 0.0, 0.0, 10.0, 0.0], [10.0, 0.0, 0.0, 10.0, 0.0], "specific volume")
  enddo ; enddo
  call sponge_end(st%CS)
  call test_fixture_end(fx)
end subroutine test_specific_volume

!> Check the sponge with a bulk mixed layer of two layers and a buffer layer, with the interfaces at their
!! reference heights and a reference density of the mixed layer that is higher than its value.  The mixed layer
!! density relaxes to (R + damp Rref) / (1 + damp).  The layers below the buffer layer are lighter than the
!! mixed layer is not, so they relax like the layers of the other tests, and the three layers at the top are
!! damped first toward their own reference values and then toward that of the second layer.
subroutine test_bulk_mixed_layer(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(sponge_state), target :: st
  type(thermo_var_ptrs) :: tv
  integer :: nkml_save ! The saved number of mixed layers
  integer :: nkrho_save ! The saved number of layers with varying density
  integer :: i ! Loop index
  integer :: j ! Loop index
  integer :: k ! Loop index
  integer :: nbad ! The number of mismatches
  real :: x1 ! The tracer after the first relaxation [conc]
  real :: expect ! The expected value [various]

  call test_fixture_init(fx, "sponge_bulk", [character(len=60) :: 'SPONGE = True'])
  nkml_save = fx%GV%nkml ; nkrho_save = fx%GV%nk_rho_varies
  fx%GV%nkml = 2 ; fx%GV%nk_rho_varies = 3
  call setup_state(fx, st, [0.0, -100.0, -200.0, -300.0, -400.0, -500.0], .true.)
  allocate(st%Rcv_ml(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.5*fx%GV%Rho0)
  allocate(st%Rcv_ref(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=1.5*fx%GV%Rho0)
  call set_up_sponge_ML_density(st%Rcv_ref, fx%G, st%CS)
  call check(error, st%CS%bulkmixedlayer, more="the mixed layer density sets up a bulk mixed layer")
  call apply_sponge(st%h, tv, dt_s*fx%US%s_to_T, fx%G, fx%GV, fx%US, st%ea, st%eb, st%CS, Rcv_ml=st%Rcv_ml)
  fx%GV%nkml = nkml_save ; fx%GV%nk_rho_varies = nkrho_save

  nbad = 0
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc+1,fx%G%isc+2
    call check_real(error, st%Rcv_ml(i,j)/fx%GV%Rho0, (0.5 + 0.5*1.5)/1.5, thr=tol, &
                    more="the mixed layer density relaxes to its reference")
    do k=1,5
      expect = (10.0*real(k) + 0.5*(3.0*real(k) + 1.0)) / 1.5
      if (k <= 3) then
        x1 = expect
        expect = (x1 + 0.5*(3.0*2.0 + 1.0)) / 1.5
      endif
      if (abs(st%f1(i,j,k) - expect) > tol*abs(expect)) nbad = nbad + 1
      if (st%h(i,j,k) /= 100.0*fx%US%m_to_Z*fx%GV%Z_to_H) nbad = nbad + 1
    enddo
  enddo ; enddo
  call check(error, nbad, 0, more="tracers in the buffer layers relax toward their reference and that of layer 2")
  call check_real(error, st%Rcv_ml(fx%G%isc, fx%G%jsc), 0.5*fx%GV%Rho0, thr=0.0, more="density outside the sponge")
  call sponge_end(st%CS)
  call test_fixture_end(fx)
end subroutine test_bulk_mixed_layer

!> Set up a sponge with a bulk mixed layer of two layers and a buffer layer, with interfaces at depths ref_m and the
!! mixed layer density and its reference at factors rcv0 and rcv_ref times the reference density, and apply it
subroutine apply_bulk(fx, st, ref_m, rcv0, rcv_ref)
  type(test_fixture_type), intent(inout) :: fx      !< The model setup
  type(sponge_state),      intent(inout) :: st      !< The state to set up and damp
  real,                    intent(in)    :: ref_m(6) !< The depths of the reference interfaces, positive up [m]
  real,                    intent(in)    :: rcv0    !< The mixed layer density as a multiple of Rho0 [nondim]
  real,                    intent(in)    :: rcv_ref !< The reference mixed layer density as a multiple of Rho0 [nondim]
  type(thermo_var_ptrs) :: tv
  integer :: nkml_save ! The saved number of mixed layers
  integer :: nkrho_save ! The saved number of layers with varying density

  nkml_save = fx%GV%nkml ; nkrho_save = fx%GV%nk_rho_varies
  fx%GV%nkml = 2 ; fx%GV%nk_rho_varies = 3
  call setup_state(fx, st, ref_m, .true.)
  allocate(st%Rcv_ml(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=rcv0*fx%GV%Rho0)
  allocate(st%Rcv_ref(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=rcv_ref*fx%GV%Rho0)
  call set_up_sponge_ML_density(st%Rcv_ref, fx%G, st%CS)
  call apply_sponge(st%h, tv, dt_s*fx%US%s_to_T, fx%G, fx%GV, fx%US, st%ea, st%eb, st%CS, Rcv_ml=st%Rcv_ml)
  fx%GV%nkml = nkml_save ; fx%GV%nk_rho_varies = nkrho_save
end subroutine apply_bulk

!> Check the layers below the buffer layer that are lighter than the mixed layer.  The mixed layer density is twice
!! the density of the layers, so that layers 4 and 5 are removed: layer 5 loses all but the minimum thickness, layer
!! 4 loses its thickness and that received from layer 5, and the water goes to the mixed layer, layer 2, which is
!! 2 (100 - Angstrom) thicker.  Layer 5 has no entrainment from below and layer 4 has entrainment of 100 - Angstrom.
subroutine test_bulk_light_layers(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(sponge_state), target :: st
  real :: mH ! The conversion from m to H [H m-1]
  real :: ang ! The minimum thickness [H ~> m or kg m-2]
  integer :: i ! Loop index
  integer :: j ! Loop index

  call test_fixture_init(fx, "sponge_bulk_light", [character(len=60) :: 'SPONGE = True'])
  call apply_bulk(fx, st, [0.0, -100.0, -200.0, -300.0, -400.0, -500.0], 2.0, 2.0)
  mH = fx%US%m_to_Z * fx%GV%Z_to_H ; ang = fx%GV%Angstrom_H
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc+1,fx%G%isc+2
    call check_real(error, st%h(i,j,5), ang, thr=1.0e-12*mH, more="layer 5 is left with the minimum thickness")
    call check_real(error, st%h(i,j,4), ang, thr=1.0e-12*mH, more="layer 4 is left with the minimum thickness")
    call check_real(error, st%h(i,j,2), 300.0*mH - 2.0*ang, thr=1.0e-12*300.0*mH, &
                    more="the mixed layer receives the water of layers 4 and 5")
    call check_real(error, st%h(i,j,1), 100.0*mH, thr=1.0e-12*100.0*mH, more="layer 1 is not changed")
    call check_real(error, sum(st%h(i,j,:)), 500.0*mH, thr=1.0e-12*500.0*mH, more="the column is conserved")
    call check_real(error, st%eb(i,j,4), 100.0*mH - ang, thr=1.0e-12*100.0*mH, more="layer 4 entrains from below")
  enddo ; enddo
  call sponge_end(st%CS)
  call test_fixture_end(fx)
end subroutine test_bulk_light_layers

!> Check a column in which the interface above layer 4 is 20 m below its reference, so that it rises, with the
!! mixed layer lighter than the layers below it.  With damp = 0.5, w = -10 m, so layer 4 thickens by 10 m with
!! ea = 10 m, and the 10 m of water comes from the layer above it, the third, which is within the buffer layers,
!! where the water is taken from the layers above the buffer layer in turn if there is not enough in a layer.
subroutine test_bulk_rising(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(sponge_state), target :: st
  real :: mH ! The conversion from m to H [H m-1]
  integer :: i ! Loop index
  integer :: j ! Loop index
  integer :: k ! Loop index

  call test_fixture_init(fx, "sponge_bulk_rising", [character(len=60) :: 'SPONGE = True'])
  call apply_bulk(fx, st, [0.0, -100.0, -200.0, -280.0, -400.0, -500.0], 0.5, 0.5)
  mH = fx%US%m_to_Z * fx%GV%Z_to_H
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc+1,fx%G%isc+2
    call check_real(error, st%h(i,j,4), 110.0*mH, thr=1.0e-12*100.0*mH, more="layer 4 thickens by w")
    call check_real(error, st%h(i,j,3), 90.0*mH, thr=1.0e-12*100.0*mH, more="layer 3 gives the water to layer 4")
    do k=1,2
      call check_real(error, st%h(i,j,k), 100.0*mH, thr=1.0e-12*100.0*mH, more="layers 1 and 2 are not changed")
    enddo
    call check_real(error, st%h(i,j,5), 100.0*mH, thr=1.0e-12*100.0*mH, more="layer 5 is not changed")
    call check_real(error, sum(st%h(i,j,:)), 500.0*mH, thr=1.0e-12*500.0*mH, more="the column is conserved")
    call check_real(error, st%ea(i,j,4), 10.0*mH, thr=1.0e-12*100.0*mH, more="layer 4 entrains from above")
    call check_real(error, sum(st%ea(i,j,:)), 10.0*mH, thr=1.0e-12*100.0*mH, more="no other layer entrains")
    call check_real(error, maxval(st%eb(i,j,:)), 0.0, thr=0.0, more="no layer entrains from below")
  enddo ; enddo
  call sponge_end(st%CS)
  call test_fixture_end(fx)
end subroutine test_bulk_rising

!> Check that initializing a sponge that exists leaves it as it was
subroutine test_reinit(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(sponge_state), target :: st

  call test_fixture_init(fx, "sponge_reinit", [character(len=60) :: 'SPONGE = True'])
  call setup_state(fx, st, [0.0, -100.0, -200.0, -300.0, -400.0, -500.0], .true.)
  st%Ir(:,:) = 0.0
  call initialize_sponge(st%Ir, st%eta_ref, fx%G, fx%PF, st%CS, fx%GV)
  call check(error, st%CS%num_col, 6, more="a second initialization warns and does not change the sponge")
  call sponge_end(st%CS)
  call test_fixture_end(fx)
end subroutine test_reinit

!> Set up a zonal-mean sponge in which all rows are damped with damp = 0.5, with the reference interface depths of
!! the model (after the dilation of the column that makes its depth the same as that of the full ocean, which
!! doubles the interface depths) and tracer references that vary with the layer, and no sponge columns.
subroutine setup_i_mean(fx, st, eta2_ref_m)
  type(test_fixture_type), intent(in)    :: fx         !< The model setup
  type(sponge_state),      intent(inout) :: st         !< The state to set up
  real,                    intent(in)    :: eta2_ref_m !< The zonal-mean reference depth of interface 2 [m]
  real, allocatable :: Ir_im(:) ! The zonal-mean restoring rate [T-1 ~> s-1]
  real, allocatable :: eta_im(:,:) ! The zonal-mean reference interface heights [Z ~> m]
  real, allocatable :: ref_im(:,:) ! The zonal-mean reference tracer [conc]
  integer :: i ! Loop index
  integer :: j ! Loop index
  integer :: k ! Loop index

  allocate(st%Ir(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.0)
  allocate(st%eta_ref(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 6), source=0.0)
  allocate(st%h(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5), source=100.0*fx%US%m_to_Z*fx%GV%Z_to_H)
  allocate(st%ea(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5), source=0.0)
  allocate(st%eb(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5), source=0.0)
  allocate(st%f1(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5), source=0.0)
  allocate(Ir_im(fx%G%jsd:fx%G%jed), source=rate_s*fx%US%T_to_s)
  allocate(eta_im(fx%G%jsd:fx%G%jed, 6), source=0.0)
  allocate(ref_im(fx%G%jsd:fx%G%jed, 5), source=0.0)
  do k=1,6 ; eta_im(:,k) = -200.0*real(k-1) * fx%US%m_to_Z ; enddo
  eta_im(:,2) = eta2_ref_m * fx%US%m_to_Z
  do k=1,5 ; do j=fx%G%jsd,fx%G%jed
    ref_im(j,k) = 5.0*real(k) + real(j - fx%G%jsc)
  enddo ; enddo
  do k=1,5 ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    ! The tracer varies along the row with a mean of 3 more than the reference.
    st%f1(i,j,k) = ref_im(j,k) + 2.0*real(i - fx%G%isc)
  enddo ; enddo ; enddo
  allocate(st%ref1(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5), source=0.0)
  call initialize_sponge(st%Ir, st%eta_ref, fx%G, fx%PF, st%CS, fx%GV, Iresttime_i_mean=Ir_im, &
                         int_height_i_mean=eta_im)
  call set_up_sponge_field(st%ref1, st%f1, fx%G, fx%GV, 5, st%CS, sp_val_i_mean=ref_im)
end subroutine setup_i_mean

!> Check a sponge of the zonal means of the tracers.  With the interfaces at their reference heights there is no
!! entrainment, and the tracer is relaxed so that its mean along each row moves toward the reference value
!! by damp / (1 + damp): x_new = x - damp / (1 + damp) * (mean(x) - R), which here is a third of the offset of 3.
subroutine test_i_mean_tracers(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(sponge_state), target :: st
  type(thermo_var_ptrs) :: tv
  real :: expect ! The expected value [various]
  real, allocatable :: rcv_im(:) ! The zonal-mean reference mixed layer density [R ~> kg m-3]
  integer :: i ! Loop index
  integer :: j ! Loop index
  integer :: k ! Loop index
  integer :: nbad ! The number of mismatches

  call test_fixture_init(fx, "sponge_imean_tr", [character(len=60) :: 'SPONGE = True'])
  call setup_i_mean(fx, st, -200.0)
  call check(error, st%CS%do_i_mean_sponge, more="the zonal-mean sponge is on when its arguments are present")
  call check(error, st%CS%num_col, 0, more="no sponge columns")
  call apply_sponge(st%h, tv, dt_s*fx%US%s_to_T, fx%G, fx%GV, fx%US, st%ea, st%eb, st%CS)
  nbad = 0
  do k=1,5 ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    ! The old tracer is R + 2 (i - 1), with a mean offset from R of 3, so the new offset is 2 (i-1) - 1.
    expect = 5.0*real(k) + real(j - fx%G%jsc) + 2.0*real(i - fx%G%isc) - (0.5/1.5)*3.0
    if (abs(st%f1(i,j,k) - expect) > tol*abs(expect)) nbad = nbad + 1
  enddo ; enddo ; enddo
  call check(error, nbad, 0, more="the zonal mean of the tracer relaxes toward the reference")
  call check_real(error, maxval(abs(st%ea)) + maxval(abs(st%eb)), 0.0, thr=1.0e-12*100.0, &
                  more="no entrainment when the zonal-mean interfaces are at their reference")
  ! The mixed layer density can have a zonal-mean reference too.
  allocate(st%Rcv_ref(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=1.0)
  allocate(rcv_im(fx%G%jsd:fx%G%jed), source=2.0)
  call set_up_sponge_ML_density(st%Rcv_ref, fx%G, st%CS, sp_val_i_mean=rcv_im)
  call check(error, associated(st%CS%Rcv_ml_ref_im), more="the zonal-mean mixed layer density is stored")
  call check_real(error, st%CS%Rcv_ml_ref_im(fx%G%jsc), 2.0, thr=0.0, more="its value")
  call sponge_end(st%CS)
  call test_fixture_end(fx)
end subroutine test_i_mean_tracers

!> Check a sponge of the zonal means of the interface heights, with the second interface of the dilated column 20 m
!! below its reference: w = damp / (1 + damp) * (-20 m) = -20/3 m, so layer 1 thins and layer 2 thickens by
!! that much, with ea = 20/3 m for layer 2, and the tracers that are at their zonal-mean reference stay there.
subroutine test_i_mean_interfaces(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call i_mean_interfaces(error, -180.0, 1.0, "sinking")
end subroutine test_i_mean_interfaces

!> Check a sponge of the zonal means of the interface heights, with the second interface of the dilated column 20 m
!! above its reference: w = +20/3 m through the interface, so layer 1 thickens and layer 2 thins by that much, with
!! eb = 20/3 m for layer 1.
subroutine test_i_mean_interfaces_up(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call i_mean_interfaces(error, -220.0, 1.0, "rising")
end subroutine test_i_mean_interfaces_up

!> Check the zonal-mean sponge with a specific volume that is twice the inverse of the reference density in a model
!! that is not Boussinesq.  The column is stretched to the same interface heights as in the Boussinesq case,
!! and the displacement of the interface is converted to a thickness with a factor that is a half as big.
subroutine test_i_mean_specific_volume(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call i_mean_interfaces(error, -180.0, 0.5, "specific volume, sinking", spv_factor=2.0)
  call i_mean_interfaces(error, -220.0, 0.5, "specific volume, rising", spv_factor=2.0)
end subroutine test_i_mean_specific_volume

!> Apply a zonal-mean sponge to interfaces in which the second interface is at -200 m and its reference is at
!! eta2_ref_m, and check the changes of the layers, which are those of an interface motion
!! w = damp / (1 + damp) * (-200 m - eta2_ref_m) times w_scale in H.
subroutine i_mean_interfaces(error, eta2_ref_m, w_scale, label, spv_factor)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  real,             intent(in) :: eta2_ref_m !< The reference depth of the second interface [m]
  real,             intent(in) :: w_scale    !< The factor that converts the displacement of the interface in m
                                             !! to the water moved through it in H [nondim]
  character(len=*), intent(in) :: label      !< A description of the case
  real, optional,   intent(in) :: spv_factor !< If present, the model is not Boussinesq and the specific volume is
                                             !! this multiple of the inverse of the reference density [nondim]
  type(test_fixture_type), target :: fx
  type(sponge_state), target :: st
  type(thermo_var_ptrs) :: tv
  real :: mH, w_m, ref_k  ! A conversion from m to H [H m-1], the water moved through the interface [m]
                          ! and the reference tracer value [conc]
  logical :: bous ! The saved Boussinesq flag
  integer :: i ! Loop index
  integer :: j ! Loop index
  integer :: k ! Loop index

  call test_fixture_init(fx, "sponge_imean_eta", [character(len=60) :: 'SPONGE = True'])
  bous = fx%GV%Boussinesq
  if (present(spv_factor)) then
    fx%GV%Boussinesq = .false.
    allocate(tv%SpV_avg(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5), source=spv_factor/fx%GV%Rho0)
  endif
  call setup_i_mean(fx, st, eta2_ref_m)
  ! Put the tracer at its reference value so that the tracer relaxation has nothing to damp.
  do k=1,5 ; do j=fx%G%jsd,fx%G%jed
    st%f1(:,j,k) = 5.0*real(k) + real(j - fx%G%jsc)
  enddo ; enddo
  call apply_sponge(st%h, tv, dt_s*fx%US%s_to_T, fx%G, fx%GV, fx%US, st%ea, st%eb, st%CS)
  fx%GV%Boussinesq = bous
  mH = fx%US%m_to_Z * fx%GV%Z_to_H
  ! The water moved through interface 2, positive upward: w = damp/(1+damp) times the displacement e - e_ref.
  w_m = (0.5/1.5) * (-200.0 - eta2_ref_m) * w_scale
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real(error, st%h(i,j,1), (100.0 + w_m)*mH, thr=tol*100.0*mH, more=label//": layer 1 changes by w")
    call check_real(error, st%h(i,j,2), (100.0 - w_m)*mH, thr=tol*100.0*mH, more=label//": layer 2 changes by -w")
    call check_real(error, st%h(i,j,3), 100.0*mH, thr=tol*100.0*mH, more=label//": layer 3 is not changed")
    call check_real(error, st%ea(i,j,2), max(-w_m, 0.0)*mH, thr=tol*100.0*mH, more=label//": ea of layer 2")
    call check_real(error, st%eb(i,j,1), max(w_m, 0.0)*mH, thr=tol*100.0*mH, more=label//": eb of layer 1")
    call check_real(error, sum(st%h(i,j,:)), 500.0*mH, thr=tol*500.0*mH, &
                    more=label//": the column thickness is conserved")
    do k=1,5
      ref_k = 5.0*real(k) + real(j - fx%G%jsc)
      call check_real(error, st%f1(i,j,k), ref_k, thr=tol*abs(ref_k), more=label//": a tracer at its reference stays")
    enddo
  enddo ; enddo
  call sponge_end(st%CS)
  call test_fixture_end(fx)
end subroutine i_mean_interfaces

!> Check a field that is given on fewer layers than the model: the reference value is zero in the layers below
!! it, so that the tracer in the bottom layer relaxes toward zero (x / (1 + damp)).
subroutine test_fewer_layers(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(sponge_state), target :: st
  type(thermo_var_ptrs) :: tv
  integer :: i ! Loop index
  integer :: j ! Loop index
  integer :: k ! Loop index

  call test_fixture_init(fx, "sponge_fewer", [character(len=60) :: 'SPONGE = True'])
  call setup_state(fx, st, [0.0, -100.0, -200.0, -300.0, -400.0, -500.0], .false.)
  call initialize_sponge(st%Ir, st%eta_ref, fx%G, fx%PF, st%CS, fx%GV)
  call set_up_sponge_field(st%ref2, st%f2, fx%G, fx%GV, 4, st%CS)
  call apply_sponge(st%h, tv, dt_s*fx%US%s_to_T, fx%G, fx%GV, fx%US, st%ea, st%eb, st%CS)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc+1,fx%G%isc+2
    do k=1,4
      call check_real(error, st%f2(i,j,k), ((2.0 - 0.5*real(k)) + 0.5*(-real(k)))/1.5, thr=tol, &
                      more="a layer that has a reference relaxes toward it")
    enddo
    call check_real(error, st%f2(i,j,5), (2.0 - 2.5)/1.5, thr=tol, more="the layer without a reference relaxes to 0")
  enddo ; enddo
  call sponge_end(st%CS)
  call test_fixture_end(fx)
end subroutine test_fewer_layers

!> Check the diagnostic of the diapycnal motion due to the sponge, which a driver requests, with a zonal-mean sponge
!! that moves interface 2 as in test_i_mean_interfaces.  The diagnostic is registered with a positive id, and
!! posting it does not change the layer thicknesses, which agree with those of the test without diagnostics: after
!! setting the id to -1 and damping the original state again the results are the same.
subroutine test_diags(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(sponge_state), target :: st
  type(thermo_var_ptrs) :: tv
  real, allocatable :: h_0(:,:,:) ! The initial thicknesses [H ~> m or kg m-2]
  real, allocatable :: h_on(:,:,:) ! The thicknesses damped with diagnostics [H ~> m or kg m-2]
  real, allocatable :: f_0(:,:,:) ! The tracer before damping [conc]
  real, allocatable :: f_on(:,:,:) ! The tracer damped with diagnostics [conc]
  real :: mH ! The conversion from m to H [H m-1]
  real :: w_m ! The water moved through the interface [m]
  integer :: i ! Loop index
  integer :: j ! Loop index

  call test_fixture_init(fx, "sponge_diags", [character(len=60) :: 'SPONGE = True'])
  call setup_i_mean(fx, st, -180.0)
  call init_sponge_diags(fx%Time, fx%G, fx%GV, fx%US, fx%diag, st%CS)
  call check(error, st%CS%id_w_sponge > 0, more="the diapycnal motion diagnostic is registered")
  allocate(h_0, source=st%h) ; allocate(f_0, source=st%f1)
  call enable_averaging(dt_s, fx%Time, fx%diag)
  call apply_sponge(st%h, tv, dt_s*fx%US%s_to_T, fx%G, fx%GV, fx%US, st%ea, st%eb, st%CS)
  allocate(h_on, source=st%h) ; allocate(f_on, source=st%f1)
  mH = fx%US%m_to_Z * fx%GV%Z_to_H
  w_m = (0.5/1.5) * 20.0
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real(error, h_on(i,j,1), (100.0 - w_m)*mH, thr=tol*100.0*mH, more="layer 1 with the diagnostic")
    call check_real(error, h_on(i,j,2), (100.0 + w_m)*mH, thr=tol*100.0*mH, more="layer 2 with the diagnostic")
  enddo ; enddo
  st%CS%id_w_sponge = -1
  st%h(:,:,:) = h_0(:,:,:) ; st%f1(:,:,:) = f_0(:,:,:) ; st%ea(:,:,:) = 0.0 ; st%eb(:,:,:) = 0.0
  call apply_sponge(st%h, tv, dt_s*fx%US%s_to_T, fx%G, fx%GV, fx%US, st%ea, st%eb, st%CS)
  call disable_averaging(fx%diag)
  call check_real(error, maxval(abs(st%h - h_on)), 0.0, thr=0.0, more="thicknesses are unchanged by the diagnostic")
  call check_real(error, maxval(abs(st%f1 - f_on)), 0.0, thr=0.0, more="tracers are unchanged by the diagnostic")
  call sponge_end(st%CS)
  call test_fixture_end(fx)
end subroutine test_diags

!> Check that ending the sponge releases the control structure
subroutine test_end(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(sponge_state), target :: st

  call test_fixture_init(fx, "sponge_end", [character(len=60) :: 'SPONGE = True'])
  call setup_state(fx, st, [0.0, -100.0, -200.0, -300.0, -400.0, -500.0], .true.)
  call check(error, associated(st%CS), more="the sponge exists before it is ended")
  call sponge_end(st%CS)
  call check(error, .not.associated(st%CS), more="the control structure is released")
  call sponge_end(st%CS)
  call test_fixture_end(fx)
end subroutine test_end

end module MOM_sponge_tests
