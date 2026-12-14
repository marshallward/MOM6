! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the parts of the MOM_diagnostics module that do not need a diagnostic to be requested: the search
!! that finds the position of a density in the list of the target densities of the layers, the diagnosed time
!! derivatives, and the initialization and shutdown of the module when no diagnostics are requested.
!!
!! The diagnostics themselves are tested in MOM_diagnostics_diags_tests, whose driver requests them.
module MOM_diagnostics_tests

use MOM_diag_mediator, only : diag_grid_storage
use MOM_diagnostics, only : diagnostics_CS, MOM_diagnostics_init, MOM_diagnostics_end, register_time_deriv
use MOM_diagnostics, only : calculate_diagnostic_fields, find_weights
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, check_real_array
use MOM_variables, only : thermo_var_ptrs, ocean_internal_state, accel_diag_ptrs, cont_diag_ptrs
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

contains

!> Collect the tests of the diagnostics that need no requested diagnostics
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("find_weights brackets a density", test_find_weights), &
    new_unittest("find_weights limits", test_find_weights_limits), &
    new_unittest("time derivatives", test_time_derivs), &
    new_unittest("nothing is allocated without diagnostics", test_no_diagnostics) ]
end subroutine collect_tests

!> Check that find_weights returns the bracketing position and the weights of linear interpolation between the
!! two target densities that bracket a density, whatever the first guess for the position is.
!!
!! The expected weights are found by a direct search from the top of the list.  The list of densities is not
!! uniform, so that a bug in the bisection that makes it assume a uniform spacing would be seen.  Every first guess
!! is used, including ones that are outside of the list, which have to be reset.
subroutine test_find_weights(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  integer, parameter :: nz = 9 ! The number of target densities
  real :: Rlist(nz) ! The target densities [kg m-3]
  real :: R_in      ! The density to place in the list [kg m-3]
  real :: wt, wt_p  ! The weights of the elements k and k+1 of the list [nondim]
  real :: wt_exp    ! The expected weight of the element k [nondim]
  integer :: k, k0, m, n_bad_k, n_bad_wt, n_bad_sum ! Indices and counts of failures
  integer :: k_exp ! The expected bracketing element of the list [nondim]

  Rlist = [1020.0, 1021.0, 1022.5, 1022.6, 1024.0, 1027.0, 1027.5, 1030.0, 1035.0]
  n_bad_k = 0 ; n_bad_wt = 0 ; n_bad_sum = 0
  ! Test densities that are strictly inside the list, including ones that are a fraction of the way between
  ! entries and one that is exactly on an entry.
  do m=0,48
    R_in = 1020.05 + 0.3125 * real(m)
    if (m == 48) R_in = Rlist(5)
    do k0=-1,nz+2
      k = k0
      call find_weights(Rlist, R_in, k, nz, wt, wt_p)
      k_exp = 1
      do while ((k_exp < nz-1) .and. (R_in >= Rlist(k_exp+1))) ; k_exp = k_exp + 1 ; enddo
      wt_exp = (Rlist(k_exp+1) - R_in) / (Rlist(k_exp+1) - Rlist(k_exp))
      if (k /= k_exp) n_bad_k = n_bad_k + 1
      if (abs(wt - wt_exp) > 1.0e-12) n_bad_wt = n_bad_wt + 1
      if (abs((wt + wt_p) - 1.0) > 1.0e-12) n_bad_sum = n_bad_sum + 1
    enddo
  enddo
  call check(error, n_bad_k, 0, more="position of the density in the list is the bracketing element")
  call check(error, n_bad_wt, 0, more="weight of the lower element is the linear interpolation weight")
  call check(error, n_bad_sum, 0, more="the two weights sum to 1")

  ! A density that is exactly on an element is entirely in that element
  k = 3
  call find_weights(Rlist, Rlist(7), k, nz, wt, wt_p)
  call check(error, k, 7, more="a density on an element of the list is bracketed from that element")
  call check_real(error, wt, 1.0, more="a density on an element of the list has all of the weight on it")
  call check_real(error, wt_p, 0.0, more="a density on an element of the list has no weight on the next one")
end subroutine test_find_weights

!> Check find_weights for densities that are outside the range of the list, which is given all of its weight
!! on the nearest end.
subroutine test_find_weights_limits(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: Rlist(5) ! The target densities [kg m-3]
  real :: wt, wt_p ! The weights of the elements k and k+1 of the list [nondim]
  integer :: k      ! The element of the list that brackets the density

  Rlist = [1020.0, 1022.0, 1024.0, 1026.0, 1028.0]
  k = 3
  call find_weights(Rlist, 1010.0, k, 5, wt, wt_p)
  call check(error, k, 1, more="a density that is lighter than the list is placed on the first element")
  call check_real(error, wt, 1.0, more="a density lighter than the list has all of its weight on the first element")
  call check_real(error, wt_p, 0.0, more="a density lighter than the list has no weight on the second element")
  k = 2
  call find_weights(Rlist, 1020.0, k, 5, wt, wt_p)
  call check(error, k, 1, more="a density that is equal to the lightest is placed on the first element")
  call check_real(error, wt, 1.0, more="a density equal to the lightest has all of its weight on it")
  k = 3
  call find_weights(Rlist, 1040.0, k, 5, wt, wt_p)
  call check(error, k, 4, more="a density that is denser than the list is placed on the last pair")
  call check_real(error, wt, 0.0, more="a density denser than the list has no weight on the next to last element")
  call check_real(error, wt_p, 1.0, more="a density denser than the list has all of its weight on the last element")
  k = 1
  call find_weights(Rlist, 1028.0, k, 5, wt, wt_p)
  call check(error, k, 4, more="a density equal to the densest is placed on the last pair")
  call check_real(error, wt_p, 1.0, more="a density equal to the densest has all of its weight on the last element")
  ! The weights between two entries, found from a first guess in the other direction
  k = 5
  call find_weights(Rlist, 1021.0, k, 5, wt, wt_p)
  call check(error, k, 1, more="a density in the first interval is found from a guess at the end")
  call check_real(error, wt, 0.5, more="the weight of the lower element at the middle of an interval")
  call check_real(error, wt_p, 0.5, more="the weight of the upper element at the middle of an interval")
end subroutine test_find_weights_limits

!> Check the time derivatives that are registered with the module.
!!
!! The derivative of a field that has been registered is the difference between its value and the value that it had
!! at the last call, divided by the time step.  The module calculates it over the computational domain extended by
!! one point to the west and south, so points further out in the halos are not changed.  A call with a zero time
!! step changes nothing, and a field that does not change has a zero derivative.
subroutine test_time_derivs(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(diagnostics_CS) :: CS
  type(ocean_internal_state) :: MIS
  type(accel_diag_ptrs) :: ADp
  type(cont_diag_ptrs) :: CDp
  type(thermo_var_ptrs) :: tv
  type(diag_grid_storage) :: pre_sync
  real, dimension(:,:), pointer :: p_surf => NULL() ! No surface pressure
  real, allocatable, target :: u(:,:,:), v(:,:,:), h(:,:,:), uh(:,:,:), vh(:,:,:) ! The state [various]
  real, allocatable, target :: f3(:,:,:), d3(:,:,:), f2(:,:,:), d2(:,:,:) ! Registered fields and their derivatives
  real, allocatable, target :: f_x(:,:,:), d_x(:,:,:) ! A field registered too late and its derivative
  real, allocatable :: f3_old(:,:,:), f2_old(:,:,:) ! The fields at the previous call [A]
  real, allocatable :: want(:,:,:) ! The expected derivative [A T-1 ~> a s-1]
  real :: dt ! The time step [T ~> s]
  integer :: i, j, k, isd, ied, jsd, jed, nz, n

  call test_fixture_init(fx, "diagnostics_derivs")
  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed ; nz = fx%GV%ke
  allocate(u(fx%G%IsdB:fx%G%IedB,jsd:jed,nz), source=0.0) ; allocate(uh, mold=u)
  allocate(v(isd:ied,fx%G%JsdB:fx%G%JedB,nz), source=0.0) ; allocate(vh, mold=v)
  allocate(h(isd:ied,jsd:jed,nz), source=10.0*fx%GV%m_to_H)
  uh(:,:,:) = 0.0 ; vh(:,:,:) = 0.0
  MIS%u => u ; MIS%v => v ; MIS%h => h
  call MOM_diagnostics_init(MIS, ADp, CDp, fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS, tv)

  ! A three-dimensional field on the grid of the tracers, with a halo, and a field with fewer layers
  allocate(f3(isd:ied,jsd:jed,nz), source=0.0) ; allocate(d3(isd:ied,jsd:jed,nz), source=-999.0)
  allocate(f2(isd:ied,jsd:jed,2), source=0.0) ; allocate(d2(isd:ied,jsd:jed,2), source=-999.0)
  do k=1,nz ; do j=jsd,jed ; do i=isd,ied
    f3(i,j,k) = 3.0 + 0.5*real(i) - 0.25*real(j) + 2.0*real(k)
  enddo ; enddo ; enddo
  do k=1,2 ; do j=jsd,jed ; do i=isd,ied
    f2(i,j,k) = 100.0 - real(i*j) + 7.0*real(k)
  enddo ; enddo ; enddo
  call register_time_deriv(lbound(f3), f3, d3, CS)
  call register_time_deriv(lbound(f2), f2, d2, CS)
  allocate(f3_old, source=f3) ; allocate(f2_old, source=f2)

  ! Change both fields and find the derivatives over 600 s.
  dt = 600.0 * fx%US%s_to_T
  do k=1,nz ; do j=jsd,jed ; do i=isd,ied
    f3(i,j,k) = f3(i,j,k) + (1.5*real(k) + 0.1*real(i) + 0.02*real(j))
  enddo ; enddo ; enddo
  f2(:,:,:) = 2.0 * f2(:,:,:)
  call calculate_diagnostic_fields(u, v, h, uh, vh, tv, ADp, CDp, p_surf, dt, pre_sync, fx%G, fx%GV, fx%US, CS)

  allocate(want, source=d3) ; want(:,:,:) = -999.0
  do k=1,nz ; do j=fx%G%jsc-1,fx%G%jec ; do i=fx%G%isc-1,fx%G%iec
    want(i,j,k) = (1.5*real(k) + 0.1*real(i) + 0.02*real(j)) / dt
  enddo ; enddo ; enddo
  call check_real_array(error, pack(d3, .true.), pack(want, .true.), thr=1.0e-12*maxval(abs(want)), &
        more="derivative of a registered field is its change over the time step, in the points that are updated")
  deallocate(want) ; allocate(want(isd:ied,jsd:jed,2)) ; want(:,:,:) = -999.0
  do k=1,2 ; do j=fx%G%jsc-1,fx%G%jec ; do i=fx%G%isc-1,fx%G%iec
    want(i,j,k) = (f2(i,j,k) - f2_old(i,j,k)) / dt
  enddo ; enddo ; enddo
  call check_real_array(error, pack(d2, .true.), pack(want, .true.), thr=1.0e-12*maxval(abs(want)), &
        more="derivative of a second registered field, with fewer layers")
  call check(error, d3(isd,jsd,1) == -999.0 .and. d3(ied,jed,nz) == -999.0 .and. d2(isd,jed,2) == -999.0, &
        more="points of the halo beyond the first are not changed")

  ! Calling again with the field unchanged gives a zero derivative, as the previous values were updated.
  call calculate_diagnostic_fields(u, v, h, uh, vh, tv, ADp, CDp, p_surf, dt, pre_sync, fx%G, fx%GV, fx%US, CS)
  call check_real(error, maxval(abs(d3(fx%G%isc-1:fx%G%iec,fx%G%jsc-1:fx%G%jec,:))), 0.0, &
                  more="derivative of an unchanged field is zero, so the previous value was updated")
  call check_real(error, maxval(abs(d2(fx%G%isc-1:fx%G%iec,fx%G%jsc-1:fx%G%jec,:))), 0.0, &
                  more="derivative of a second unchanged field is zero")

  ! A zero time step does not change the derivatives or the previous values.
  f3(:,:,:) = f3(:,:,:) + 1.0
  call calculate_diagnostic_fields(u, v, h, uh, vh, tv, ADp, CDp, p_surf, 0.0, pre_sync, fx%G, fx%GV, fx%US, CS)
  call check_real(error, maxval(abs(d3(fx%G%isc-1:fx%G%iec,fx%G%jsc-1:fx%G%jec,:))), 0.0, &
                  more="a zero time step leaves the derivative alone")
  call calculate_diagnostic_fields(u, v, h, uh, vh, tv, ADp, CDp, p_surf, dt, pre_sync, fx%G, fx%GV, fx%US, CS)
  call check_real(error, d3(fx%G%isc,fx%G%jsc,3), 1.0 / dt, more="the change over a call with a zero step is kept", &
                  thr=1.0e-12/dt)

  ! Only MAX_FIELDS_ derivatives can be registered, and the later ones are ignored with a warning.
  do n=3,50
    call register_time_deriv(lbound(f2), f2, d2, CS)
  enddo
  allocate(f_x(isd:ied,jsd:jed,nz), source=0.0) ; allocate(d_x(isd:ied,jsd:jed,nz), source=-999.0)
  call register_time_deriv(lbound(f_x), f_x, d_x, CS)
  f_x(:,:,:) = 1.0
  call calculate_diagnostic_fields(u, v, h, uh, vh, tv, ADp, CDp, p_surf, dt, pre_sync, fx%G, fx%GV, fx%US, CS)
  call check_real(error, d_x(fx%G%isc,fx%G%jsc,3), -999.0, &
                  more="a derivative registered after the maximum number is ignored")

  call MOM_diagnostics_end(CS, ADp, CDp)
  call test_fixture_end(fx)
end subroutine test_time_derivs

!> Check that the module that is initialized without any diagnostics allocates none of the arrays that diagnostics
!! need, and that it can be shut down.
subroutine test_no_diagnostics(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(diagnostics_CS) :: CS
  type(ocean_internal_state) :: MIS
  type(accel_diag_ptrs) :: ADp
  type(cont_diag_ptrs) :: CDp
  type(thermo_var_ptrs) :: tv
  real, allocatable, target :: u(:,:,:), v(:,:,:), h(:,:,:) ! The state [various]

  call test_fixture_init(fx, "diagnostics_none", [character(len=60) :: 'SPLIT = False', 'ADIABATIC = True'])
  allocate(u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,fx%GV%ke), source=0.0)
  allocate(v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,fx%GV%ke), source=0.0)
  allocate(h(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,fx%GV%ke), source=10.0*fx%GV%m_to_H)
  MIS%u => u ; MIS%v => v ; MIS%h => h
  call MOM_diagnostics_init(MIS, ADp, CDp, fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS, tv)
  call check(error, associated(ADp%gradKEu) .or. associated(ADp%du_dt_visc) .or. associated(ADp%du_dt_dia) .or. &
             associated(ADp%bt_pgf_u) .or. associated(ADp%sal_u) .or. associated(ADp%tides_u) .or. &
             associated(ADp%diag_hu) .or. associated(ADp%diag_hfrac_u) .or. associated(CDp%uhGM) .or. &
             associated(CDp%diapyc_vel), .false., more="no diagnostic arrays are allocated if none are requested")
  call MOM_diagnostics_end(CS, ADp, CDp)
  call test_fixture_end(fx)
end subroutine test_no_diagnostics

end module MOM_diagnostics_tests
