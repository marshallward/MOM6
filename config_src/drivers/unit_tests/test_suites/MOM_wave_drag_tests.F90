! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the frequency-dependent linear wave drag of MOM_wave_drag.
!!
!! The drag coefficients are written to a file on the model grid as functions of the indices, and the filtered
!! velocities are functions of the indices, so that the expected drag, which is the sum over the filters of the
!! products of the velocity and the coefficient where the coefficient is positive and the point is wet, is evaluated
!! by hand.  The off-diagonal (tensor) terms use velocities that depend on only one coordinate, for which the
!! average of the four surrounding velocities is the exact value at the point.  Velocities and coefficients are
!! set and compared in MKS units, so that a run with dimensional rescaling tests the consistency of the units.
module MOM_wave_drag_tests

use MOM_io, only : create_MOM_file, MOM_write_field, MOM_field, MOM_infra_file, vardesc, var_desc, SINGLE_FILE
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, remove_files
use MOM_wave_drag, only : wave_drag_init, wave_drag_calc, wave_drag_CS
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

character(len=*), parameter :: drag_file = "wave_drag_coefs.nc" !< The file of drag coefficients

contains

!> Collect the wave drag tests.
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("diagonal drag from two filters", test_diagonal), &
    new_unittest("tensor drag", test_tensor), &
    new_unittest("no file means no drag", test_no_file) ]
end subroutine collect_tests

!> The coefficient of a drag variable at a point, in m s-1, by variable number c and point indices [m s-1]
real function coef(c, i, j)
  integer, intent(in) :: c !< The variable number [nondim]
  integer, intent(in) :: i !< The first index [nondim]
  integer, intent(in) :: j !< The second index [nondim]
  coef = 0.25 * real(c) * (1.0 + 0.1 * real(i) + 0.05 * real(j))
end function coef

!> Write the drag coefficients of four variables for each of the filters M2 and S2, on the u and v points
subroutine write_coefs(fx, with_tensor)
  type(test_fixture_type), intent(in) :: fx !< The test fixture
  logical,                 intent(in) :: with_tensor !< If true, write the off-diagonal coefficients of M2 too
  ! Local variables
  type(vardesc) :: vars(8) ! The descriptions of the variables
  type(MOM_field) :: fields(8) ! The fields in the file
  type(MOM_infra_file) :: io ! The I/O handle of the file
  character(len=4) :: names(8) ! The names of the variables
  real, allocatable :: a(:,:) ! A field to write [m s-1]
  integer :: n, i, j, nv

  names = [character(len=4) :: "M2u", "M2v", "M2uv", "M2vu", "S2u", "S2v", "S2uv", "S2vu"]
  nv = 8
  do n=1,nv
    vars(n) = var_desc(trim(names(n)), "m s-1", "A drag coefficient for the unit tests", &
                       hor_grid=merge('u', 'v', (mod(n,2) == 1)), z_grid='1', t_grid='1')
  enddo
  call remove_files([character(len=40) :: drag_file])
  call create_MOM_file(io, drag_file, vars, nv, fields, SINGLE_FILE, G=fx%G, GV=fx%GV)
  do n=1,nv
    if (mod(n-1,4) < 2) then
      ! The diagonal terms
      if (mod(n,2) == 1) then
        allocate(a(fx%G%IsdB:fx%G%IedB, fx%G%jsd:fx%G%jed))
      else
        allocate(a(fx%G%isd:fx%G%ied, fx%G%JsdB:fx%G%JedB))
      endif
      do j=lbound(a,2),ubound(a,2) ; do i=lbound(a,1),ubound(a,1) ; a(i,j) = coef(n, i, j) ; enddo ; enddo
      ! A negative coefficient and a zero coefficient at one point each do not contribute.
      if (n == 1) then ; a(fx%G%isc, fx%G%jsc) = -1.0 ; a(fx%G%isc+1, fx%G%jsc) = 0.0 ; endif
    else
      ! The off-diagonal terms are zero unless they are wanted for M2.
      if (mod(n,2) == 1) then
        allocate(a(fx%G%IsdB:fx%G%IedB, fx%G%jsd:fx%G%jed))
      else
        allocate(a(fx%G%isd:fx%G%ied, fx%G%JsdB:fx%G%JedB))
      endif
      do j=lbound(a,2),ubound(a,2) ; do i=lbound(a,1),ubound(a,1) ; a(i,j) = coef(n, i, j) ; enddo ; enddo
    endif
    call MOM_write_field(io, fields(n), fx%G%Domain, a)
    deallocate(a)
  enddo
  call io%close()
end subroutine write_coefs

!> The expected diagonal u coefficient of filter f, 1 for M2 and 2 for S2, at a point [m s-1]
real function expected_cu(f, i, j, fx)
  integer,                 intent(in) :: f  !< The filter number [nondim]
  integer,                 intent(in) :: i  !< The first index [nondim]
  integer,                 intent(in) :: j  !< The second index [nondim]
  type(test_fixture_type), intent(in) :: fx !< The test fixture
  integer :: n ! The number of the variable in the file

  n = 1 + 4*(f-1)
  expected_cu = coef(n, i, j)
  if (n == 1) then
    if ((i == fx%G%isc) .and. (j == fx%G%jsc)) expected_cu = -1.0
    if ((i == fx%G%isc+1) .and. (j == fx%G%jsc)) expected_cu = 0.0
  endif
end function expected_cu

!> Calculate the drag of a set of velocities and compare it with the hand calculation.  The velocities of filter c
!! at u points are U_c = (4 + 3c) - 0.5 j, and at v points V_c = (1 + c) + 0.25 J.
subroutine drag_checks(error, fx, CS, scale2, tensor, label)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures
  type(test_fixture_type), intent(in) :: fx !< The test fixture
  type(wave_drag_CS),      intent(in) :: CS !< The wave drag control structure
  real,                    intent(in) :: scale2 !< The scale factor of the second filter (S2) [nondim]
  logical,                 intent(in) :: tensor !< True if the off-diagonal terms of M2 are expected
  character(len=*),        intent(in) :: label !< A label for the checks
  ! Local variables
  real, pointer :: u(:,:,:) => NULL() ! Filtered zonal velocities [L T-1 ~> m s-1]
  real, pointer :: v(:,:,:) => NULL() ! Filtered meridional velocities [L T-1 ~> m s-1]
  real, allocatable :: drag_u(:,:), drag_v(:,:) ! The drag [L H T-2 ~> m2 s-2]
  real :: expect ! The expected drag [m2 s-2]
  real :: unit_conv ! The conversion of the drag to m2 s-2 [m2 s-2 L-1 H-1 T2 ~> 1]
  integer :: i, j, c

  associate (G => fx%G, US => fx%US, GV => fx%GV)
    allocate(u(G%IsdB:G%IedB, G%jsd:G%jed, 2), v(G%isd:G%ied, G%JsdB:G%JedB, 2))
    allocate(drag_u(G%IsdB:G%IedB, G%jsd:G%jed), drag_v(G%isd:G%ied, G%JsdB:G%JedB))
    do c=1,2
      do j=G%jsd,G%jed ; do i=G%IsdB,G%IedB ; u(i,j,c) = ((4.0 + 3.0*c) - 0.5*j) * US%m_s_to_L_T ; enddo ; enddo
      do j=G%JsdB,G%JedB ; do i=G%isd,G%ied ; v(i,j,c) = ((1.0 + c) + 0.25*j) * US%m_s_to_L_T ; enddo ; enddo
    enddo
    call wave_drag_calc(u, v, drag_u, drag_v, G, CS)
    unit_conv = US%L_to_m * GV%H_to_m * US%s_to_T**2

    do j=G%jsc,G%jec ; do i=G%IscB,G%IecB
      expect = 0.0
      do c=1,2
        if (c == 2) then ; if (scale2 <= 0.0) cycle ; endif
        if ((G%mask2dCu(i,j) * expected_cu(c, i, j, fx)) > 0.0) then
          expect = expect + ((4.0 + 3.0*c) - 0.5*j) * expected_cu(c, i, j, fx) * merge(scale2, 2.0, c == 2)
          if (tensor .and. (c == 1)) &
            expect = expect + 0.25 * (4.0 * ((1.0 + c) + 0.25 * (j - 0.5))) * coef(3, i, j) * 2.0
        endif
      enddo
      call check_real(error, drag_u(i,j) * unit_conv, expect, thr=1.0e-12, &
                      more=label//" drag_u at i="//to_str(i)//" j="//to_str(j))
    enddo ; enddo
    do j=G%JscB,G%JecB ; do i=G%isc,G%iec
      expect = 0.0
      do c=1,2
        if (c == 2) then ; if (scale2 <= 0.0) cycle ; endif
        if ((G%mask2dCv(i,j) * coef((2 + 4*(c-1)), i, j)) > 0.0) then
          expect = expect + ((1.0 + c) + 0.25*j) * coef((2 + 4*(c-1)), i, j) * merge(scale2, 2.0, c == 2)
          if (tensor .and. (c == 1)) &
            expect = expect + 0.25 * (4.0 * ((4.0 + 3.0*c) - 0.5 * (j + 0.5))) * coef(4, i, j) * 2.0
        endif
      enddo
      call check_real(error, drag_v(i,j) * unit_conv, expect, thr=1.0e-12, &
                      more=label//" drag_v at i="//to_str(i)//" j="//to_str(j))
    enddo ; enddo
    deallocate(u, v, drag_u, drag_v)
  end associate

contains

  !> A short string for an integer
  function to_str(n) result(s)
    integer, intent(in) :: n !< The integer
    character(len=12) :: s !< The string
    write(s, '(i0)') n
  end function to_str
end subroutine drag_checks

!> Two filters with only diagonal drag, one of them with a scale factor of 1.5 and a second whose scale factor of 0
!! means that its coefficients are not read.
subroutine test_diagonal(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(wave_drag_CS) :: CS ! The wave drag control structure

  call test_fixture_init(fx, "wave_drag_diag", [character(len=60) :: 'N_FILTERS = 2', 'FILTER_NAMES = "M2 S2"', &
      'BT_M2_DRAG_U = "M2u"', 'BT_M2_DRAG_V = "M2v"', 'BT_M2_DRAG_SCALE = 2.0', &
      'BT_S2_DRAG_U = "S2u"', 'BT_S2_DRAG_V = "S2v"', 'BT_S2_DRAG_SCALE = 0.0'])
  call write_coefs(fx, .false.)
  call wave_drag_init(fx%PF, drag_file, fx%G, fx%GV, fx%US, CS)
  call drag_checks(error, fx, CS, 0.0, .false., "diagonal")
  call test_fixture_end(fx)
  call remove_files([character(len=40) :: drag_file])
end subroutine test_diagonal

!> The off-diagonal terms add to the drag of a filter that has them, and a second filter has none.
subroutine test_tensor(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(wave_drag_CS) :: CS ! The wave drag control structure

  call test_fixture_init(fx, "wave_drag_tensor", [character(len=60) :: 'N_FILTERS = 2', 'FILTER_NAMES = "M2 S2"', &
      'BT_M2_DRAG_U = "M2u"', 'BT_M2_DRAG_V = "M2v"', 'BT_M2_DRAG_UV = "M2uv"', 'BT_M2_DRAG_VU = "M2vu"', &
      'BT_M2_DRAG_SCALE = 2.0', 'BT_S2_DRAG_U = "S2u"', 'BT_S2_DRAG_V = "S2v"', 'BT_S2_DRAG_SCALE = 2.0'])
  call write_coefs(fx, .true.)
  call wave_drag_init(fx%PF, drag_file, fx%G, fx%GV, fx%US, CS)
  call drag_checks(error, fx, CS, 2.0, .true., "tensor")
  call test_fixture_end(fx)
  call remove_files([character(len=40) :: drag_file])
end subroutine test_tensor

!> With no file of coefficients, the drag is zero.
subroutine test_no_file(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(wave_drag_CS) :: CS ! The wave drag control structure
  real, pointer :: u(:,:,:) => NULL() ! Filtered zonal velocities [L T-1 ~> m s-1]
  real, pointer :: v(:,:,:) => NULL() ! Filtered meridional velocities [L T-1 ~> m s-1]
  real, allocatable :: drag_u(:,:), drag_v(:,:) ! The drag [L H T-2 ~> m2 s-2]

  call test_fixture_init(fx, "wave_drag_none", [character(len=60) :: 'N_FILTERS = 2', 'FILTER_NAMES = "M2 S2"'])
  call wave_drag_init(fx%PF, "", fx%G, fx%GV, fx%US, CS)
  associate (G => fx%G)
    allocate(u(G%IsdB:G%IedB, G%jsd:G%jed, 2), v(G%isd:G%ied, G%JsdB:G%JedB, 2))
    allocate(drag_u(G%IsdB:G%IedB, G%jsd:G%jed), drag_v(G%isd:G%ied, G%JsdB:G%JedB))
    u(:,:,:) = 3.0 * fx%US%m_s_to_L_T ; v(:,:,:) = -2.0 * fx%US%m_s_to_L_T
    drag_u(:,:) = 7.0 ; drag_v(:,:) = 7.0
    call wave_drag_calc(u, v, drag_u, drag_v, G, CS)
    call check_real(error, maxval(abs(drag_u)), 0.0, thr=0.0, more="no drag at u points without a file")
    call check_real(error, maxval(abs(drag_v)), 0.0, thr=0.0, more="no drag at v points without a file")
  end associate
  call test_fixture_end(fx)
end subroutine test_no_file

end module MOM_wave_drag_tests
