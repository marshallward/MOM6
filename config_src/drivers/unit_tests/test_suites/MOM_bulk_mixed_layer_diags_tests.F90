! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Test of the diagnostics of the bulk mixed layer.  All the diagnostics are requested, so the module accumulates the
!! terms of the budget of turbulent kinetic energy (TKE).  The wind source is known exactly, the work of the
!! entrainment cannot exceed the TKE that is available, and the mixed layer depth is the thickness of the mixed
!! layer before detrainment.  The same cases are run again with the diagnostics turned off, which must give bitwise
!! identical results, so the diagnostics only observe.  A time step that is half the diagnostic time step is also
!! tested, in which the diagnostics are accumulated over two calls.
module MOM_bulk_mixed_layer_diags_tests

use MOM_bulk_mixed_layer, only : bulkmixedlayer
use MOM_bulk_mixed_layer_tests, only : bml_case, set_up_case, tear_down_case, reset_case, set_ustar, set_heating
use MOM_bulk_mixed_layer_tests, only : base_lines, dt_s, mstar
use MOM_diag_mediator, only : enable_averaging, disable_averaging
use MOM_opacity, only : optics_type
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, collect_tests_nonbous, collect_tests_one_buffer, collect_tests_one_buffer_nonbous

contains

!> Collect the test of the diagnostics
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("bulk mixed layer diagnostics are correct and do not change the results", test_diags) ]
end subroutine collect_tests

!> Collect the test of the diagnostics with the non-Boussinesq energetics, which is run by its own program because the
!! diagnostics can be registered only once in a program
subroutine collect_tests_nonbous(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("diagnostics with the non-Boussinesq energetics", test_diags_nonbous) ]
end subroutine collect_tests_nonbous

!> Collect the test of the diagnostics with one buffer layer, for the program with the Boussinesq energetics
subroutine collect_tests_one_buffer(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("diagnostics with one buffer layer", test_diags_one_buffer) ]
end subroutine collect_tests_one_buffer

!> Collect the test of the diagnostics with one buffer layer, for the program with the non-Boussinesq energetics
subroutine collect_tests_one_buffer_nonbous(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("diagnostics with one buffer layer and the non-Boussinesq energetics", &
                         test_diags_one_buffer_nonbous) ]
end subroutine collect_tests_one_buffer_nonbous

!> Run the bulk mixed layer with all diagnostics for several forcings, and again without them
subroutine test_diags(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call run_diags(error, 'BML_NONBOUSINESQ = False', "bml_diags", 2)
end subroutine test_diags

!> The same test as test_diags with the non-Boussinesq energetics, which accumulate the terms of the budget of the
!! turbulent kinetic energy and the potential energy that detrainment changes in terms of specific volumes.
subroutine test_diags_nonbous(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call run_diags(error, 'BML_NONBOUSINESQ = True', "bml_diags_nb", 2)
end subroutine test_diags_nonbous

!> The same test as test_diags with one buffer layer, which uses a different routine to detrain water into the
!! interior layers and the buffer layer
subroutine test_diags_one_buffer(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call run_diags(error, 'BML_NONBOUSINESQ = False', "bml_diags_b1", 1)
end subroutine test_diags_one_buffer

!> The same test as test_diags with one buffer layer and the non-Boussinesq energetics
subroutine test_diags_one_buffer_nonbous(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call run_diags(error, 'BML_NONBOUSINESQ = True', "bml_diags_b1nb", 1)
end subroutine test_diags_one_buffer_nonbous

!> Run the cases of the test of the diagnostics with one more parameter line
subroutine run_diags(error, extra, name, nkbl)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  character(len=*), intent(in) :: extra !< A line of the parameter file
  character(len=*), intent(in) :: name !< The name of the test
  integer,          intent(in) :: nkbl !< The number of buffer layers
  type(test_fixture_type), target :: fx ! The model setup
  type(bml_case), target :: bc ! The case
  type(optics_type), pointer :: optp ! A pointer to the optics
  real, allocatable :: h_on(:,:,:), T_on(:,:,:), S_on(:,:,:), ea_on(:,:,:), eb_on(:,:,:) ! The results with the
                   ! diagnostics [H ~> m or kg m-2], [C ~> degC], [S ~> ppt]
  real :: ustar0(4), cool0(4) ! The friction velocity [m s-1] and heat loss [degC m] of each column
  real :: ustar(4), cool(4) ! The friction velocity [m s-1] and heat loss [degC m] of each column in the case
  real :: wind_mks, mix_mks, avail_mks, conv_mks ! The diagnostics converted to [m3 s-3]
  real :: to_mks ! The conversion of the TKE diagnostics to mks units [m3 s-3 H-1 Z-2 T3 ~> 1]
  integer :: n, i, is, js, k
  integer :: id_save(15) ! The saved diagnostic ids
  logical :: two_calls ! If true, the diagnostics are accumulated over two calls
  character(len=60) :: label ! A description of the case

  call test_fixture_init(fx, name, [ character(len=60) :: base_lines, extra ])
  call set_up_case(fx, bc, 2, nkbl)
  optp => bc%optics
  is = fx%G%isc ; js = fx%G%jsc
  to_mks = fx%GV%H_to_m * fx%US%Z_to_m**2 * fx%US%s_to_T**3
  call check(error, bc%CS%id_TKE_wind > 0, .true., more="the wind TKE diagnostic is registered")
  call check(error, bc%CS%id_ML_depth > 0, .true., more="the mixed layer depth diagnostic is registered")
  call check(error, bc%CS%id_PE_detrain > 0, .true., more="the detrainment PE diagnostic is registered")
  call check(error, bc%CS%TKE_diagnostics, .true., more="the TKE diagnostics are turned on")
  call check(error, allocated(bc%CS%diag_TKE_wind), .true., more="the wind TKE diagnostic array is allocated")
  id_save = [bc%CS%id_ML_depth, bc%CS%id_TKE_wind, bc%CS%id_TKE_RiBulk, bc%CS%id_TKE_conv, bc%CS%id_TKE_pen_SW, &
             bc%CS%id_TKE_mixing, bc%CS%id_TKE_mech_decay, bc%CS%id_TKE_conv_decay, bc%CS%id_TKE_conv_s2, &
             bc%CS%id_PE_detrain, bc%CS%id_PE_detrain2, bc%CS%id_h_mismatch, bc%CS%id_Hsfc_used, &
             bc%CS%id_Hsfc_max, bc%CS%id_Hsfc_min]

  allocate(h_on, mold=bc%st%h) ; allocate(T_on, mold=bc%st%tv%T) ; allocate(S_on, mold=bc%st%tv%S)
  allocate(ea_on, mold=bc%st%ea) ; allocate(eb_on, mold=bc%st%eb)
  ustar0 = [0.0, 0.01, 0.03, 0.08] ; cool0 = [0.0, 0.0, 30.0, 150.0]

  do n=1,5
    two_calls = (n == 4)
    write(label, '("case ",i1)') n
    ustar = ustar0 ; cool = cool0
    if (n == 1) then ; ustar = 0.0 ; cool = 0.0 ; endif
    ! Case 5 has heating with a weak wind, so that the mixed layers become thinner and detrain into the buffer layers.
    if (n == 5) then ; ustar = [0.0, 0.005, 0.01, 0.002] ; cool = [-50.0, -100.0, -200.0, -400.0] ; endif
    call reset_case(fx, bc)
    ! Case 1 has no forcing, and cases 2 and 3 have wind and cooling.  Case 4 is case 3 in two calls.
    do i=1,4
      call set_ustar(fx, bc, i, ustar(i)) ; call set_heating(fx, bc, i, -cool(i))
    enddo
    bc%CS%id_ML_depth = id_save(1) ; bc%CS%id_TKE_wind = id_save(2) ; bc%CS%id_TKE_RiBulk = id_save(3)
    bc%CS%id_TKE_conv = id_save(4) ; bc%CS%id_TKE_pen_SW = id_save(5) ; bc%CS%id_TKE_mixing = id_save(6)
    bc%CS%id_TKE_mech_decay = id_save(7) ; bc%CS%id_TKE_conv_decay = id_save(8) ; bc%CS%id_TKE_conv_s2 = id_save(9)
    bc%CS%id_PE_detrain = id_save(10) ; bc%CS%id_PE_detrain2 = id_save(11) ; bc%CS%id_h_mismatch = id_save(12)
    bc%CS%id_Hsfc_used = id_save(13) ; bc%CS%id_Hsfc_max = id_save(14) ; bc%CS%id_Hsfc_min = id_save(15)
    bc%CS%TKE_diagnostics = .true.
    call enable_averaging(dt_s*fx%US%s_to_T, fx%Time, fx%diag)
    call run_with_diags(fx, bc, optp, two_calls)
    call disable_averaging(fx%diag)
    h_on(:,:,:) = bc%st%h(:,:,:) ; T_on(:,:,:) = bc%st%tv%T(:,:,:) ; S_on(:,:,:) = bc%st%tv%S(:,:,:)
    ea_on(:,:,:) = bc%st%ea(:,:,:) ; eb_on(:,:,:) = bc%st%eb(:,:,:)

    do i=1,4
      wind_mks = bc%CS%diag_TKE_wind(is+i-1,js) * to_mks
      call check_real(error, wind_mks, mstar * ustar(i)**3, &
                      thr=1.0e-12*mstar*ustar(i)**3 + 1.0e-40, &
                      more=trim(label)//": the wind source of TKE is MSTAR ustar^3 [m3 s-3]")
      ! The work of entrainment is not more than the TKE that the wind and convection supply.
      mix_mks = bc%CS%diag_TKE_mixing(is+i-1,js) * to_mks
      conv_mks = bc%CS%diag_TKE_conv(is+i-1,js) * to_mks
      avail_mks = wind_mks + conv_mks
      call check(error, mix_mks <= 0.0, .true., more=trim(label)//": the work of mixing is a sink of TKE")
      call check(error, -mix_mks <= avail_mks * (1.0 + 1.0e-9) + 1.0e-30, .true., &
                 more=trim(label)//": the work of mixing is no more than the wind and convective TKE")
      call check(error, bc%CS%diag_TKE_mech_decay(is+i-1,js) * to_mks <= 0.0, .true., &
                 more=trim(label)//": the mechanical TKE decays")
      call check(error, bc%CS%diag_TKE_pen_SW(is+i-1,js) * to_mks == 0.0, .true., &
                 more=trim(label)//": without shortwave heating there is no TKE sink for it")
      call check_real(error, bc%CS%ML_depth(is+i-1,js), bc%Hml(is+i-1,js), thr=0.0, &
                      more=trim(label)//": the mixed layer depth diagnostic is the mixed layer thickness [H]")
      if (cool(i) > 0.0) then
        call check(error, conv_mks > 0.0, .true., more=trim(label)//": cooling gives a convective source of TKE")
        call check(error, -mix_mks > 0.0, .true., more=trim(label)//": cooling entrains and does work")
      endif
    enddo
    if (n == 1) then
      call check(error, sum(abs(bc%CS%diag_TKE_wind)) + sum(abs(bc%CS%diag_TKE_mixing)) + &
                 sum(abs(bc%CS%diag_TKE_conv)) < 1.0e-30 / to_mks, .true., &
                 more="case 1: without forcing all the TKE terms are negligible")
    endif

    if ((n == 5) .and. (nkbl == 1)) then
      call check(error, sum(abs(bc%CS%diag_PE_detrain)) > 0.0, .true., &
                 more="case 5: heating with a weak wind detrains water, which changes the potential energy")
      call check(error, sum(abs(bc%CS%diag_PE_detrain2)) > 0.0, .true., &
                 more="case 5: the second diagnostic of the potential energy of detrainment is not zero")
    endif

    ! Run again with the diagnostics off.
    call reset_case(fx, bc)
    do i=1,4
      call set_ustar(fx, bc, i, ustar(i)) ; call set_heating(fx, bc, i, -cool(i))
    enddo
    bc%CS%id_ML_depth = -1 ; bc%CS%id_TKE_wind = -1 ; bc%CS%id_TKE_RiBulk = -1 ; bc%CS%id_TKE_conv = -1
    bc%CS%id_TKE_pen_SW = -1 ; bc%CS%id_TKE_mixing = -1 ; bc%CS%id_TKE_mech_decay = -1
    bc%CS%id_TKE_conv_decay = -1 ; bc%CS%id_TKE_conv_s2 = -1 ; bc%CS%id_PE_detrain = -1
    bc%CS%id_PE_detrain2 = -1 ; bc%CS%id_h_mismatch = -1 ; bc%CS%id_Hsfc_used = -1 ; bc%CS%id_Hsfc_max = -1
    bc%CS%id_Hsfc_min = -1 ; bc%CS%TKE_diagnostics = .false.
    call run_with_diags(fx, bc, optp, two_calls)
    call check_real(error, sum(abs(bc%st%h - h_on)), 0.0, thr=0.0, &
                    more=trim(label)//": h does not depend on the diagnostics")
    call check_real(error, sum(abs(bc%st%tv%T - T_on)), 0.0, thr=0.0, &
                    more=trim(label)//": T does not depend on the diagnostics")
    call check_real(error, sum(abs(bc%st%tv%S - S_on)), 0.0, thr=0.0, &
                    more=trim(label)//": S does not depend on the diagnostics")
    call check_real(error, sum(abs(bc%st%ea - ea_on)), 0.0, thr=0.0, &
                    more=trim(label)//": ea does not depend on the diagnostics")
    call check_real(error, sum(abs(bc%st%eb - eb_on)), 0.0, thr=0.0, &
                    more=trim(label)//": eb does not depend on the diagnostics")
  enddo

  call tear_down_case(fx, bc)
  call test_fixture_end(fx)
end subroutine run_diags

!> Run the bulk mixed layer once with the time step, or twice with a diagnostic time step that is twice the time step
subroutine run_with_diags(fx, bc, optp, two_calls)
  type(test_fixture_type),    intent(inout) :: fx !< The model setup
  type(bml_case), target,     intent(inout) :: bc !< The case
  type(optics_type),          pointer       :: optp !< A pointer to the optics
  logical,                    intent(in)    :: two_calls !< If true, call twice, with half of the time step each

  bc%st%ea(:,:,:) = 0.0 ; bc%st%eb(:,:,:) = 0.0
  if (two_calls) then
    ! The first call is the first half step, which does not write out the diagnostics.
    call bulkmixedlayer(bc%st%h, bc%u, bc%v, bc%st%tv, bc%st%fluxes, 0.5*dt_s*fx%US%s_to_T, bc%st%ea, bc%st%eb, &
                        fx%G, fx%GV, fx%US, bc%CS, optp, bc%BLD, bc%Hml, .false., dt_s*fx%US%s_to_T, .false.)
    call bulkmixedlayer(bc%st%h, bc%u, bc%v, bc%st%tv, bc%st%fluxes, 0.5*dt_s*fx%US%s_to_T, bc%st%ea, bc%st%eb, &
                        fx%G, fx%GV, fx%US, bc%CS, optp, bc%BLD, bc%Hml, .false., dt_s*fx%US%s_to_T, .true.)
  else
    call bulkmixedlayer(bc%st%h, bc%u, bc%v, bc%st%tv, bc%st%fluxes, dt_s*fx%US%s_to_T, bc%st%ea, bc%st%eb, &
                        fx%G, fx%GV, fx%US, bc%CS, optp, bc%BLD, bc%Hml, .false.)
  endif
end subroutine run_with_diags

end module MOM_bulk_mixed_layer_diags_tests
