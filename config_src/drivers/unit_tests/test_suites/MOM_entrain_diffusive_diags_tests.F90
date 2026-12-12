! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Test of the diagnostics of the diffusive entrainment, the effective diffusivity and the work done by
!! diapycnal diffusion.  The module is initialized once, with both diagnostics requested, and run with and without
!! a bulk mixed layer, Boussinesq and not, and with and without an equation of state, which are the cases that
!! the posting code distinguishes.  Each run is repeated with the diagnostics turned off, which must give
!! bitwise identical entrainment, so the diagnostics only observe the results.
module MOM_entrain_diffusive_diags_tests

use MOM_diag_mediator, only : enable_averaging, disable_averaging
use MOM_entrain_diffusive, only : entrain_diffusive_CS
use MOM_entrain_diffusive_tests, only : ed_state, set_up_state, clean_up_state, init_ed, run_ed
use MOM_entrain_diffusive_tests, only : Kd_mks_ref, dt_s, base_lines, set_bulk, restore_bulk, set_up_bulk_state
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

contains

!> Collect the test of the diagnostics
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("entrainment diagnostics do not change the entrainment", test_diags) ]
end subroutine collect_tests

!> Run the entrainment with the diagnostics for every case and compare with the run without them
subroutine test_diags(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(entrain_diffusive_CS) :: CS ! The control structure
  type(ed_state), target :: st ! The state
  real, allocatable :: ea_on(:,:,:), eb_on(:,:,:) ! The entrainment with the diagnostics [H ~> m or kg m-2]
  logical :: bous_save ! The saved value of the Boussinesq flag
  integer :: nkml_s, nkmb_s ! The saved numbers of mixed layers
  integer :: id_Kd_save, id_work_save ! The diagnostic ids
  integer :: n ! A case index
  logical :: bulk, bous, use_tv ! The case: a bulk mixed layer, Boussinesq equations, and temperature and salinity
  character(len=40) :: label ! A description of the case

  call test_fixture_init(fx, "ed_diags", base_lines)
  ! The module is initialized as with a bulk mixed layer, to register the diagnostics once.  The runs without a bulk
  ! mixed layer switch it off in the control structure.
  call set_bulk(fx, 1, 2, nkml_s, nkmb_s)
  call init_ed(fx, CS)
  call check(error, CS%id_Kd > 0, .true., more="the effective diffusivity diagnostic is registered")
  call check(error, CS%id_diff_work > 0, .true., more="the diffusive work diagnostic is registered")
  id_Kd_save = CS%id_Kd ; id_work_save = CS%id_diff_work
  bous_save = fx%GV%Boussinesq
  call set_up_bulk_state(fx, st, Kd_mks_ref, 2)
  allocate(ea_on, mold=st%ea) ; allocate(eb_on, mold=st%eb)

  do n=1,6
    bulk = (n >= 5) ; bous = (mod(n,2) == 1) ; use_tv = (n /= 2)
    CS%bulkmixedlayer = bulk
    fx%GV%nk_rho_varies = merge(2, 0, bulk)
    fx%GV%Boussinesq = bous
    write(label, '("case ",i1,": bulk ",l1,", Boussinesq ",l1,", T and S ",l1)') n, bulk, bous, use_tv
    CS%id_Kd = id_Kd_save ; CS%id_diff_work = id_work_save
    call enable_averaging(dt_s*fx%US%s_to_T, fx%Time, fx%diag)
    call run_ed(fx, st, CS, use_tv)
    call disable_averaging(fx%diag)
    ea_on(:,:,:) = st%ea(:,:,:) ; eb_on(:,:,:) = st%eb(:,:,:)
    CS%id_Kd = -1 ; CS%id_diff_work = -1
    call run_ed(fx, st, CS, use_tv)
    call check_real(error, sum(abs(st%ea - ea_on)), 0.0, thr=0.0, &
                    more=trim(label)//": ea does not depend on the diagnostics")
    call check_real(error, sum(abs(st%eb - eb_on)), 0.0, thr=0.0, &
                    more=trim(label)//": eb does not depend on the diagnostics")
    call check(error, sum(abs(ea_on)) > 0.0, .true., more=trim(label)//": the entrainment is not zero")
  enddo

  fx%GV%Boussinesq = bous_save
  call restore_bulk(fx, nkml_s, nkmb_s)
  call clean_up_state(st)
  call test_fixture_end(fx)
end subroutine test_diags

end module MOM_entrain_diffusive_diags_tests
