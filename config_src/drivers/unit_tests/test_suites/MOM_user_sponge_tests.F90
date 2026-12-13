! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the sponge set-up routines of the DOME, DOME2d, dumbbell, dense water and Phillips configurations in
!! src/user.
!!
!! The grid of these tests is 400 x 300 km, with cell centers at x = -150, -50, 50 and 150 km (so the fractional
!! positions in the domain are 0.125, 0.375, 0.625 and 0.875) and y = -100, 0 and 100 km, over a flat 1000 m depth
!! with 5 layers, which are set by the drivers.  The restoring rates and target profiles that the routines store in
!! the sponge control structures are compared with values worked out by hand.  Expected values are in MKS units, so
!! that when the tests are run with dimensional rescaling they check the unit conversions.
module MOM_user_sponge_tests

use MOM_ALE_sponge, only : ALE_sponge_CS
use MOM_grid, only : ocean_grid_type
use MOM_sponge, only : sponge_CS
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real
use MOM_variables, only : thermo_var_ptrs
use testdrive, only : error_type, new_unittest, unittest_type

use dense_water_initialization, only : dense_water_initialize_sponges
use DOME_initialization, only : DOME_initialize_sponges
use DOME2d_initialization, only : DOME2d_initialize_sponges
use dumbbell_initialization, only : dumbbell_initialize_sponges
use Phillips_initialization, only : Phillips_initialize_sponges

implicit none ; private

public :: collect_tests

contains

!> Collect the tests
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("DOME2d ALE sponge rates and targets", test_dome2d_ale), &
    new_unittest("DOME2d layer-mode sponge targets and no sponge without time scales", test_dome2d_layer), &
    new_unittest("dense water ALE sponge rates and targets", test_dense_water), &
    new_unittest("dumbbell sponges in ALE and layer modes", test_dumbbell), &
    new_unittest("DOME sponge rates and target interfaces", test_dome), &
    new_unittest("Phillips zonal-mean sponge", test_phillips) ]
end subroutine collect_tests

!> Return the index of the sponge column at point (i,j), or 0 if there is none
integer function find_col(col_i, col_j, i, j)
  integer, intent(in) :: col_i(:) !< The i-indices of the sponge columns
  integer, intent(in) :: col_j(:) !< The j-indices of the sponge columns
  integer, intent(in) :: i !< The i-index to look for
  integer, intent(in) :: j !< The j-index to look for
  integer :: n ! A column index

  find_col = 0
  do n=1,size(col_i)
    if ((col_i(n) == i) .and. (col_j(n) == j)) find_col = n
  enddo
end function find_col

!> Allocate the temperature and salinity arrays of a thermodynamics structure on the grid, filled with values
subroutine alloc_tv(G, nk, tv, t_val, s_val)
  type(ocean_grid_type), intent(in) :: G !< The grid
  integer, intent(in) :: nk !< The number of layers
  type(thermo_var_ptrs), intent(inout) :: tv !< The thermodynamics structure, whose T and S are allocated
  real, intent(in) :: t_val !< The temperature to fill with [C ~> degC]
  real, intent(in) :: s_val !< The salinity to fill with [S ~> ppt]

  allocate(tv%T(G%isd:G%ied, G%jsd:G%jed, nk), source=t_val)
  allocate(tv%S(G%isd:G%ied, G%jsd:G%jed, nk), source=s_val)
end subroutine alloc_tv

!> Allocate a 2-d array on the data domain of the grid, filled with a value
subroutine alloc2(G, a, val)
  type(ocean_grid_type), intent(in) :: G !< The grid
  real, allocatable, intent(out) :: a(:,:) !< The array [A]
  real, intent(in) :: val !< The value to fill with [A]

  allocate(a(G%isd:G%ied, G%jsd:G%jed), source=val)
end subroutine alloc2

!> With a western sponge over the western 30% of the domain and an eastern one over the eastern 30%, only the first
!! and last columns are in the sponges.  The restoring rate ramps linearly from zero at the sponge edge to 1 / time
!! scale at the domain boundary: in the first column (x = 0.125) 1 - 0.125 / 0.3 = 0.58333 of 1/1000 s-1, and in the
!! last (x = 0.875) 1 - 0.125 / 0.3 of 1/2000 s-1.  The western target salinity is S_REF + S_RANGE = 37, and the
!! eastern is 34 + 1 * (-z / 1000) at layer centers z = -100, -300, ... m, i.e. 34.1, 34.3, ...  The temperature
!! target is zero, and the target thicknesses are 200 m, from the resting z* interfaces.
subroutine test_dome2d_ale(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(thermo_var_ptrs) :: tv ! The thermodynamics structure
  type(sponge_CS), pointer :: CSp => NULL() ! The layer-mode sponge, which should stay unassociated
  type(ALE_sponge_CS), pointer :: ACSp => NULL() ! The ALE sponge
  real, allocatable :: depth(:,:) ! The bottom depth [Z ~> m]
  real :: frac ! The ramp of the restoring rate [nondim]
  integer :: c, k, n_w, n_e ! A column index, a layer index, and the western and eastern column indices

  call test_fixture_init(fx, "sponge_dome2d_ale", [character(len=60) :: 'SPONGE = True', &
      'DOME2D_WEST_SPONGE_TIME_SCALE = 1000.0', 'DOME2D_EAST_SPONGE_TIME_SCALE = 2000.0', &
      'DOME2D_WEST_SPONGE_WIDTH = 0.3', 'DOME2D_EAST_SPONGE_WIDTH = 0.3'])
  call alloc_tv(fx%G, fx%GV%ke, tv, 0.0, 0.0)
  call alloc2(fx%G, depth, 1000.0*fx%US%m_to_Z)
  call DOME2d_initialize_sponges(fx%G, fx%GV, fx%US, tv, depth, fx%PF, .true., CSp, ACSp)
  call check(error, associated(ACSp), more="DOME2d: the ALE sponge is allocated")
  call check(error, associated(CSp), .false., more="DOME2d: the layer-mode sponge is not allocated in ALE mode")
  if (.not.associated(ACSp)) then ; call test_fixture_end(fx) ; return ; endif
  call check(error, ACSp%num_col, 6, more="DOME2d: the first and last columns, in each of three rows, are in sponges")
  call check(error, ACSp%fldno, 2, more="DOME2d: temperature and salinity are registered")
  frac = 1.0 - 0.125/0.3
  n_w = find_col(ACSp%col_i, ACSp%col_j, fx%G%isc, fx%G%jsc)
  n_e = find_col(ACSp%col_i, ACSp%col_j, fx%G%iec, fx%G%jec)
  call check(error, n_w > 0, more="DOME2d: the western column is in the sponge")
  call check(error, n_e > 0, more="DOME2d: the eastern column is in the sponge")
  call check(error, find_col(ACSp%col_i, ACSp%col_j, fx%G%isc+1, fx%G%jsc), 0, &
    more="DOME2d: x = 0.375 is not in a sponge")
  if ((n_w > 0) .and. (n_e > 0)) then
    call check_real(error, ACSp%Iresttime_col(n_w)*fx%US%s_to_T, frac/1000.0, thr=1.0e-12, &
                    more="DOME2d: western restoring rate is 0.5833 / 1000 s [s-1]")
    call check_real(error, ACSp%Iresttime_col(n_e)*fx%US%s_to_T, frac/2000.0, thr=1.0e-12, &
                    more="DOME2d: eastern restoring rate is 0.5833 / 2000 s [s-1]")
    call check_real(error, ACSp%Ref_val(1)%p(3,n_w)*fx%US%C_to_degC, 0.0, thr=1.0e-12, &
                    more="DOME2d: the temperature target is zero [degC]")
    do k=1,5
      call check_real(error, ACSp%Ref_val(2)%p(k,n_w)*fx%US%S_to_ppt, 37.0, thr=1.0e-12, &
                      more="DOME2d: the western salinity target is S_REF + S_RANGE [ppt]")
      call check_real(error, ACSp%Ref_val(2)%p(k,n_e)*fx%US%S_to_ppt, 34.0 + (0.1 + 0.2*real(k-1)), thr=1.0e-12, &
                      more="DOME2d: the eastern salinity target increases with depth [ppt]")
      call check_real(error, ACSp%Ref_dz%p(k,n_e)*fx%US%Z_to_m, 200.0, thr=1.0e-9, &
                      more="DOME2d: the target thicknesses are 200 m [m]")
    enddo
  endif
  do c=1,ACSp%num_col
    call check(error, (ACSp%col_i(c) == fx%G%isc) .or. (ACSp%col_i(c) == fx%G%iec), &
               more="DOME2d: every sponge column is on a domain edge")
  enddo
  call test_fixture_end(fx)
end subroutine test_dome2d_ale

!> In layer mode the target interfaces are the resting interfaces -200 (K - 1) m, except that where the shelf
!! (the western 20% of the domain here, so the column at x = 0.125) is, the upper four layers are one Angstrom thick
!! on top of a bottom layer of 0.2 * 1000 m, which puts the interfaces K = 1 to 5 at about -800 m.  With neither
!! time scale positive no sponge is set up, and passing a sponge that exists is a fatal error.
subroutine test_dome2d_layer(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(thermo_var_ptrs) :: tv ! The thermodynamics structure
  type(sponge_CS), pointer :: CSp => NULL() ! The layer-mode sponge
  type(ALE_sponge_CS), pointer :: ACSp => NULL() ! The ALE sponge, which should stay unassociated
  real, allocatable :: depth(:,:) ! The bottom depth [Z ~> m]
  integer :: k, n_w, n_e ! A layer index and the western and eastern column indices

  call test_fixture_init(fx, "sponge_dome2d_layer", [character(len=60) :: 'SPONGE = True', &
      'DOME2D_WEST_SPONGE_TIME_SCALE = 1000.0', 'DOME2D_WEST_SPONGE_WIDTH = 0.3', 'DOME2D_SHELF_WIDTH = 0.2'])
  call alloc_tv(fx%G, fx%GV%ke, tv, 0.0, 0.0)
  call alloc2(fx%G, depth, 1000.0*fx%US%m_to_Z)
  call DOME2d_initialize_sponges(fx%G, fx%GV, fx%US, tv, depth, fx%PF, .false., CSp, ACSp)
  call check(error, associated(CSp), more="DOME2d layer: the layer-mode sponge is allocated")
  call check(error, associated(ACSp), .false., more="DOME2d layer: the ALE sponge is not allocated in layer mode")
  if (associated(CSp)) then
    call check(error, CSp%num_col, 3, more="DOME2d layer: only the western column, in each row, is in the sponge")
    n_w = find_col(CSp%col_i, CSp%col_j, fx%G%isc, fx%G%jsc)
    call check(error, n_w > 0, more="DOME2d layer: the western column is in the sponge")
    if (n_w > 0) then
      call check_real(error, CSp%Iresttime_col(n_w)*fx%US%s_to_T, (1.0 - 0.125/0.3)/1000.0, thr=1.0e-12, &
                      more="DOME2d layer: the restoring rate [s-1]")
      do k=1,5
        call check_real(error, CSp%Ref_eta(k,n_w)*fx%US%Z_to_m, -800.0, &
                        thr=1.0e-6, more="DOME2d layer: the shelf column interfaces are at the shelf depth [m]")
      enddo
    endif
  endif
  call test_fixture_end(fx)

  ! With the shelf out of the way, the target interfaces are the evenly spaced ones.
  call test_fixture_init(fx, "sponge_dome2d_layer2", [character(len=60) :: 'SPONGE = True', &
      'DOME2D_EAST_SPONGE_TIME_SCALE = 1000.0', 'DOME2D_EAST_SPONGE_WIDTH = 0.3'])
  CSp => NULL() ; ACSp => NULL()
  call alloc_tv(fx%G, fx%GV%ke, tv, 0.0, 0.0)
  call alloc2(fx%G, depth, 1000.0*fx%US%m_to_Z)
  call DOME2d_initialize_sponges(fx%G, fx%GV, fx%US, tv, depth, fx%PF, .false., CSp, ACSp)
  if (associated(CSp)) then
    n_e = find_col(CSp%col_i, CSp%col_j, fx%G%iec, fx%G%jsc)
    call check(error, n_e > 0, more="DOME2d layer: the eastern column is in the sponge")
    if (n_e > 0) then
      do k=1,6
        call check_real(error, CSp%Ref_eta(k,n_e)*fx%US%Z_to_m, -200.0*real(k-1), thr=1.0e-9, &
                        more="DOME2d layer: the interfaces are 200 m apart [m]")
      enddo
    endif
  else
    call check(error, .false., more="DOME2d layer: the eastern sponge is allocated")
  endif
  call test_fixture_end(fx)

  ! With neither time scale set, there is no sponge.
  call test_fixture_init(fx, "sponge_dome2d_none", [character(len=60) :: 'SPONGE = True'])
  CSp => NULL() ; ACSp => NULL()
  call alloc_tv(fx%G, fx%GV%ke, tv, 0.0, 0.0)
  call alloc2(fx%G, depth, 1000.0*fx%US%m_to_Z)
  call DOME2d_initialize_sponges(fx%G, fx%GV, fx%US, tv, depth, fx%PF, .true., CSp, ACSp)
  call check(error, associated(ACSp) .or. associated(CSp), .false., &
             more="DOME2d: no sponge is set up when neither time scale is positive")
  call test_fixture_end(fx)
end subroutine test_dome2d_layer

!> The sponges follow those of DOME2d, with the western and eastern ones both 30% wide, and rates of 1/1000 and 1/2000
!! s-1.  The eastern columns have S_REF + S_dense = 35 + 4 = 39 ppt at all depths, and the western ones the profile
!! 35 + 2 (z - 0.25) / (1 - 0.25) below the mixed layer, which is 25% of the depth, at layer centers z = 0.1, 0.3,
!! 0.5, 0.7 and 0.9 of the depth: 35 (in the mixed layer), 35.1333, 35.6667, 36.2 and 36.7333.  The temperature
!! is T_REF = 3 degC everywhere.
subroutine test_dense_water(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(thermo_var_ptrs) :: tv ! The thermodynamics structure
  type(sponge_CS), pointer :: CSp => NULL() ! The layer-mode sponge, which should stay unassociated
  type(ALE_sponge_CS), pointer :: ACSp => NULL() ! The ALE sponge
  real, allocatable :: depth(:,:) ! The bottom depth [Z ~> m]
  real :: zmid(5) ! The fractional depth of the layer centers [nondim]
  integer :: k, n_w, n_e ! A layer index and the western and eastern column indices

  call test_fixture_init(fx, "sponge_dense_water", [character(len=60) :: 'SPONGE = True', 'T_REF = 3.0', &
      'DENSE_WATER_WEST_SPONGE_TIME_SCALE = 1000.0', 'DENSE_WATER_EAST_SPONGE_TIME_SCALE = 2000.0', &
      'DENSE_WATER_WEST_SPONGE_WIDTH = 0.3', 'DENSE_WATER_EAST_SPONGE_WIDTH = 0.3'])
  call alloc_tv(fx%G, fx%GV%ke, tv, 0.0, 0.0)
  call alloc2(fx%G, depth, 1000.0*fx%US%m_to_Z)
  call dense_water_initialize_sponges(fx%G, fx%GV, fx%US, tv, depth, fx%PF, .true., CSp, ACSp)
  call check(error, associated(ACSp), more="dense water: the ALE sponge is allocated")
  if (.not.associated(ACSp)) then ; call test_fixture_end(fx) ; return ; endif
  call check(error, ACSp%num_col, 6, more="dense water: the first and last columns are in sponges")
  n_w = find_col(ACSp%col_i, ACSp%col_j, fx%G%isc, fx%G%jsc)
  n_e = find_col(ACSp%col_i, ACSp%col_j, fx%G%iec, fx%G%jsc)
  call check(error, (n_w > 0) .and. (n_e > 0), more="dense water: the western and eastern columns are in sponges")
  if ((n_w > 0) .and. (n_e > 0)) then
    call check_real(error, ACSp%Iresttime_col(n_w)*fx%US%s_to_T, (1.0 - 0.125/0.3)/1000.0, thr=1.0e-12, &
                    more="dense water: western restoring rate [s-1]")
    call check_real(error, ACSp%Iresttime_col(n_e)*fx%US%s_to_T, (1.0 - 0.125/0.3)/2000.0, thr=1.0e-12, &
                    more="dense water: eastern restoring rate [s-1]")
    zmid(:) = [0.1, 0.3, 0.5, 0.7, 0.9]
    do k=1,5
      call check_real(error, ACSp%Ref_val(1)%p(k,n_w)*fx%US%C_to_degC, 3.0, thr=1.0e-12, &
                      more="dense water: the temperature target is T_REF [degC]")
      call check_real(error, ACSp%Ref_val(2)%p(k,n_e)*fx%US%S_to_ppt, 39.0, thr=1.0e-12, &
                      more="dense water: the eastern salinity target is S_REF + S_dense [ppt]")
      call check_real(error, ACSp%Ref_val(2)%p(k,n_w)*fx%US%S_to_ppt, &
                      35.0 + merge(2.0*(zmid(k) - 0.25)/0.75, 0.0, zmid(k) >= 0.25), thr=1.0e-12, &
                      more="dense water: the western salinity target is the stratified profile [ppt]")
    enddo
  endif
  call test_fixture_end(fx)
end subroutine test_dense_water

!> With DUMBBELL_LEN = 400 km the columns at x / L = -0.375 and 0.375 are in the sponge, with a rate of 1/1000 s-1,
!! and the middle ones are not.  In ALE mode the targets are S_ref -/+ S_range / 2 = 33 and 35 ppt (the western
!! and eastern reservoirs).  The target thicknesses are not checked, because the dumbbell sponge
!! (dumbbell_initialization.F90) sets the bottom interface of its target to the positive depth of the column instead
!! of its negative, which collapses every target layer to the minimum thickness.
!! In layer mode the target salinity is the model salinity, k + 0.5 i as set below,
!! and the interfaces are those of the model layers: 200 m thick, so -200 (K - 1) m.
subroutine test_dumbbell(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(thermo_var_ptrs) :: tv ! The thermodynamics structure
  type(sponge_CS), pointer :: CSp => NULL() ! The layer-mode sponge
  type(ALE_sponge_CS), pointer :: ACSp => NULL() ! The ALE sponge
  real, allocatable :: depth(:,:) ! The bottom depth [Z ~> m]
  real, allocatable :: h(:,:,:) ! The layer thicknesses [H ~> m or kg m-2]
  integer :: i, j, k, n_w, n_e ! Indices and the western and eastern column indices

  call test_fixture_init(fx, "sponge_dumbbell_ale", [character(len=60) :: 'SPONGE = True', 'DUMBBELL_LEN = 400.0', &
      'DUMBBELL_SPONGE_TIME_SCALE = 1000.0'])
  call alloc_tv(fx%G, fx%GV%ke, tv, 0.0, 0.0)
  call alloc2(fx%G, depth, 1000.0*fx%US%m_to_Z)
  allocate(h(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=200.0*fx%GV%m_to_H)
  call dumbbell_initialize_sponges(fx%G, fx%GV, fx%US, tv, h, depth, fx%PF, .true., CSp, ACSp)
  call check(error, associated(ACSp), more="dumbbell: the ALE sponge is allocated")
  if (associated(ACSp)) then
    call check(error, ACSp%num_col, 6, more="dumbbell: the outer columns are in the sponge")
    call check(error, ACSp%fldno, 1, more="dumbbell: only salinity is registered")
    n_w = find_col(ACSp%col_i, ACSp%col_j, fx%G%isc, fx%G%jsc)
    n_e = find_col(ACSp%col_i, ACSp%col_j, fx%G%iec, fx%G%jsc)
    if ((n_w > 0) .and. (n_e > 0)) then
      call check_real(error, ACSp%Iresttime_col(n_w)*fx%US%s_to_T, 1.0e-3, thr=1.0e-12, &
                      more="dumbbell: restoring rate [s-1]")
      do k=1,5
        call check_real(error, ACSp%Ref_val(1)%p(k,n_w)*fx%US%S_to_ppt, 33.0, thr=1.0e-12, &
                        more="dumbbell: the western reservoir salinity target [ppt]")
        call check_real(error, ACSp%Ref_val(1)%p(k,n_e)*fx%US%S_to_ppt, 35.0, thr=1.0e-12, &
                        more="dumbbell: the eastern reservoir salinity target [ppt]")
      enddo
    else
      call check(error, .false., more="dumbbell: both outer columns are in the sponge")
    endif
  endif
  call test_fixture_end(fx)

  call test_fixture_init(fx, "sponge_dumbbell_layer", [character(len=60) :: 'SPONGE = True', 'DUMBBELL_LEN = 400.0', &
      'DUMBBELL_SPONGE_TIME_SCALE = 1000.0'])
  CSp => NULL() ; ACSp => NULL()
  call alloc_tv(fx%G, fx%GV%ke, tv, 0.0, 0.0)
  do k=1,5 ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    tv%S(i,j,k) = (real(k) + 0.5*real(i))*fx%US%ppt_to_S
  enddo ; enddo ; enddo
  call alloc2(fx%G, depth, 1000.0*fx%US%m_to_Z)
  deallocate(h) ; allocate(h(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=200.0*fx%GV%m_to_H)
  call dumbbell_initialize_sponges(fx%G, fx%GV, fx%US, tv, h, depth, fx%PF, .false., CSp, ACSp)
  call check(error, associated(CSp), more="dumbbell layer: the layer-mode sponge is allocated")
  if (associated(CSp)) then
    call check(error, CSp%num_col, 6, more="dumbbell layer: the outer columns are in the sponge")
    n_e = find_col(CSp%col_i, CSp%col_j, fx%G%iec, fx%G%jec)
    call check(error, n_e > 0, more="dumbbell layer: the eastern column is in the sponge")
    if (n_e > 0) then
      do k=1,6
        call check_real(error, CSp%Ref_eta(k,n_e)*fx%US%Z_to_m, -200.0*real(k-1), thr=1.0e-9, &
                        more="dumbbell layer: the target interfaces are those of the model [m]")
      enddo
      do k=1,5
        call check_real(error, CSp%Ref_val(1)%p(k,n_e)*fx%US%S_to_ppt, real(k) + 0.5*real(fx%G%iec), thr=1.0e-12, &
                        more="dumbbell layer: the target salinity is the model salinity [ppt]")
      enddo
    endif
  endif
  call test_fixture_end(fx)
end subroutine test_dumbbell

!> The DOME sponges are 200 km wide with a rate of 86.4 day-1 (= 1e-3 s-1) in the half of the sponge nearest the
!! boundary and a linear ramp down to zero in the other half.  The distances of the cell centers from the western
!! and eastern boundaries are 50, 150, 250 and 350 km and 350, 250, 150 and 50 km.  The first and last columns
!! (50 km, within the first 100 km) have the full rate, the second and third (150 km) a rate of
!! (200 - 150) / 100 = 0.5 of it.  The target interfaces are -(K - 1.5) 1000 / 4 m for K = 2 to 5.
subroutine test_dome(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(thermo_var_ptrs) :: tv ! The thermodynamics structure, without temperature or salinity
  type(sponge_CS), pointer :: CSp => NULL() ! The layer-mode sponge
  real, allocatable :: depth(:,:) ! The bottom depth [Z ~> m]
  real :: want_eta(6) ! The target interface heights [m]
  integer :: i, k, n ! Indices

  call test_fixture_init(fx, "sponge_dome", [character(len=60) :: 'SPONGE = True', 'DOME_SPONGE_DAMP_RATE = 86.4'])
  call alloc2(fx%G, depth, 1000.0*fx%US%m_to_Z)
  call DOME_initialize_sponges(fx%G, fx%GV, fx%US, tv, depth, fx%PF, CSp)
  call check(error, associated(CSp), more="DOME: the sponge is allocated")
  if (.not.associated(CSp)) then ; call test_fixture_end(fx) ; return ; endif
  call check(error, CSp%num_col, 12, more="DOME: every column has a positive rate")
  want_eta(:) = [0.0, -125.0, -375.0, -625.0, -875.0, -1000.0]
  do i=fx%G%isc,fx%G%iec
    n = find_col(CSp%col_i, CSp%col_j, i, fx%G%jsc + 1)
    call check(error, n > 0, more="DOME: the column is in the sponge")
    if (n > 0) then
      if ((i == fx%G%isc) .or. (i == fx%G%iec)) then
        call check_real(error, CSp%Iresttime_col(n)*fx%US%s_to_T, 1.0e-3, thr=1.0e-12, &
                        more="DOME: the outer columns have the peak rate [s-1]")
      else
        call check_real(error, CSp%Iresttime_col(n)*fx%US%s_to_T, 0.5e-3, thr=1.0e-12, &
                        more="DOME: the inner columns have half the peak rate [s-1]")
      endif
      do k=1,6
        call check_real(error, CSp%Ref_eta(k,n)*fx%US%Z_to_m, want_eta(k), thr=1.0e-9, &
                        more="DOME: the target interfaces [m]")
      enddo
    endif
  enddo
  call test_fixture_end(fx)
end subroutine test_dome

!> The zonal-mean sponge has a uniform rate, and target interfaces which are the resting profile (the stratification
!! is centered at half the depth, so 500 m, with layers 200, 400, 600, 800 m for interfaces 2 to 5) plus
!! JET_HEIGHT tanh(y / JET_WIDTH).  With a jet width of 100 km, a height of 20 m and rows at y = -100, 0 and 100 km,
!! the offsets are -20 tanh(1), 0 and 20 tanh(1) m.  The interfaces stay between the surface and the bottom.
subroutine test_phillips(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(thermo_var_ptrs) :: tv ! The thermodynamics structure
  type(sponge_CS), pointer :: CSp => NULL() ! The layer-mode sponge
  real, allocatable :: h(:,:,:) ! The layer thicknesses [H ~> m or kg m-2]
  real :: eta0(6) ! The resting interface heights [m]
  real :: off ! The offset due to the jet [m]
  integer :: j, k ! Indices

  call test_fixture_init(fx, "sponge_phillips", [character(len=60) :: 'SPONGE = True', 'JET_WIDTH = 100.0', &
      'JET_HEIGHT = 20.0', 'SPONGE_RATE = 0.001'])
  allocate(h(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=200.0*fx%GV%m_to_H)
  call Phillips_initialize_sponges(fx%G, fx%GV, fx%US, tv, fx%PF, CSp, h)
  call check(error, associated(CSp), more="Phillips: the sponge is allocated")
  if (.not.associated(CSp)) then ; call test_fixture_end(fx) ; return ; endif
  call check(error, CSp%do_i_mean_sponge, more="Phillips: the zonal-mean sponge is on")
  call check(error, CSp%num_col, 0, more="Phillips: there are no point sponges")
  eta0(:) = [0.0, -200.0, -400.0, -600.0, -800.0, -1000.0]
  do j=fx%G%jsc,fx%G%jec
    call check_real(error, CSp%Iresttime_im(j)*fx%US%s_to_T, 1.0e-3, thr=1.0e-12, &
                    more="Phillips: the zonal-mean rate [s-1]")
    call check_real(error, CSp%Ref_eta_im(j,1)*fx%US%Z_to_m, 0.0, thr=1.0e-12, &
                    more="Phillips: the surface target is zero [m]")
    call check_real(error, CSp%Ref_eta_im(j,6)*fx%US%Z_to_m, -1000.0, thr=1.0e-12, &
                    more="Phillips: the bottom target is the depth [m]")
    off = 20.0*tanh(real(j - fx%G%jsc - 1))
    do k=2,5
      call check_real(error, CSp%Ref_eta_im(j,k)*fx%US%Z_to_m, eta0(k) + off, thr=1.0e-9, &
                      more="Phillips: the interior targets are the resting interface plus the jet [m]")
    enddo
  enddo
  call test_fixture_end(fx)
end subroutine test_phillips

end module MOM_user_sponge_tests
