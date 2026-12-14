! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the debugging checks of the redundant points of arrays and of the column integrals.
!!
!! The shared grid is zonally reentrant with 4 points across, so on a single PE the points on the western edge
!! of a symmetric array, such as the faces at i = isc-1 and i = iec, are the same physical point and so must be
!! equal, and the halo points of a tracer array must equal the interior points that they wrap onto.  The test
!! fills arrays with values that depend only on the wrapped i-index, which are consistent, and then changes one
!! of the duplicated points, which the module reports by writing to unit 0 and counting in redundant_prints.
module MOM_debugging_tests

use MOM_debugging, only : check_redundant, check_redundant_C, check_redundant_B, check_redundant_T
use MOM_debugging, only : vec_chksum, vec_chksum_C, vec_chksum_B, vec_chksum_A, redundant_prints
use MOM_debugging, only : MOM_debugging_init, query_debugging_checks, totalStuff, totalTandS
use MOM_debugging, only : check_column_integral, check_column_integrals, hchksum, uvchksum
use MOM_domains, only : clone_MOM_domain, deallocate_MOM_domain
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

contains

!> Collect the tests of the debugging checks
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
      new_unittest("debugging parameters", test_init), &
      new_unittest("redundant C-grid vectors", test_redundant_C), &
      new_unittest("redundant B-grid points", test_redundant_B), &
      new_unittest("redundant A-grid points", test_redundant_T), &
      new_unittest("vector checksums", test_vec_chksum), &
      new_unittest("column integral checks", test_column_integrals), &
      new_unittest("global totals", test_totals) ]
end subroutine collect_tests

!> The checks that are on are set by the DEBUG, DEBUG_CHKSUMS and DEBUG_REDUNDANT parameters, with the last two
!! defaulting to the value of the first.
subroutine test_init(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  logical :: do_debug, do_chksums, do_redundant ! The flags that are returned

  call test_fixture_init(fx, "debug_init_default")
  call MOM_debugging_init(fx%PF)
  call query_debugging_checks(do_debug, do_chksums, do_redundant)
  call check(error, do_debug .or. do_chksums .or. do_redundant, .false., more="all checks are off by default")
  call test_fixture_end(fx)

  call test_fixture_init(fx, "debug_init_all", [character(len=60) :: 'DEBUG = True'])
  call MOM_debugging_init(fx%PF)
  call query_debugging_checks(do_debug, do_chksums, do_redundant)
  call check(error, do_debug .and. do_chksums .and. do_redundant, .true., more="DEBUG turns on all the checks")
  call test_fixture_end(fx)

  call test_fixture_init(fx, "debug_init_some", [character(len=60) :: 'DEBUG = True', 'DEBUG_CHKSUMS = False'])
  call MOM_debugging_init(fx%PF)
  call query_debugging_checks(do_debug, do_chksums, do_redundant)
  call check(error, do_debug, .true., more="DEBUG is on")
  call check(error, do_chksums, .false., more="DEBUG_CHKSUMS can be turned off on its own")
  call check(error, do_redundant, .true., more="DEBUG_REDUNDANT stays on")
  call query_debugging_checks(do_redundant=do_redundant)
  call check(error, do_redundant, .true., more="a single optional argument can be requested")
  call test_fixture_end(fx)
end subroutine test_init

!> The x-index that an index wraps onto in the reentrant 4 point domain, within the computational domain
integer function wrap_i(G_isc, nx, i)
  integer, intent(in) :: G_isc !< The first computational i-index
  integer, intent(in) :: nx !< The number of points across the periodic domain
  integer, intent(in) :: i !< An index that may be outside the computational domain
  wrap_i = G_isc + modulo(i - G_isc, nx)
end function wrap_i

!> Make the auxiliary non-symmetric domain that the checks of staggered arrays need
subroutine start_aux(fx)
  type(test_fixture_type), intent(inout) :: fx !< The model setup
  call clone_MOM_domain(fx%G%Domain, fx%G%Domain_aux, symmetric=.false.)
end subroutine start_aux

!> Remove the auxiliary domain
subroutine end_aux(fx)
  type(test_fixture_type), intent(inout) :: fx !< The model setup
  call deallocate_MOM_domain(fx%G%Domain_aux)
  nullify(fx%G%Domain_aux)
end subroutine end_aux

!> Duplicated u-points on the western and eastern edges must be equal, in 2-d and 3-d, for any of the interface names.
subroutine test_redundant_C(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  real, allocatable :: u(:,:), v(:,:), u3(:,:,:), v3(:,:,:) ! Test vector components [A ~> a]
  integer :: n0, i, j, k, isc, nx

  call test_fixture_init(fx, "debug_redundant_C")
  call start_aux(fx)
  isc = fx%G%isc ; nx = fx%G%iec - fx%G%isc + 1
  allocate(u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed), v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB))
  allocate(u3(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,2), v3(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,2))
  do j=fx%G%jsd,fx%G%jed ; do i=fx%G%IsdB,fx%G%IedB
    u(i,j) = 100.0 + 10.0*wrap_i(isc, nx, i) + j
  enddo ; enddo
  do j=fx%G%JsdB,fx%G%JedB ; do i=fx%G%isd,fx%G%ied
    v(i,j) = 200.0 + 10.0*wrap_i(isc, nx, i) + j
  enddo ; enddo
  do k=1,2 ; u3(:,:,k) = u + real(k) ; v3(:,:,k) = v + real(k) ; enddo

  n0 = redundant_prints(3)
  call check_redundant_C("C2d", u, v, fx%G)
  call check_redundant("C2d generic", u, v, fx%G, unscale=2.0)
  call check_redundant_C("C3d", u3, v3, fx%G)
  call check_redundant("C3d generic", u3, v3, fx%G)
  call check(error, redundant_prints(3) - n0, 0, more="a periodic C-grid vector has no inconsistent points")

  ! The face on the west edge of the first column is the face on the east edge of the last column.
  u(isc-1,fx%G%jsc+1) = u(isc-1,fx%G%jsc+1) + 1.0
  n0 = redundant_prints(3)
  call check_redundant_C("C2d bad", u, v, fx%G)
  call check(error, redundant_prints(3) - n0, 1, more="one inconsistent u-point is reported once (2d)")
  n0 = redundant_prints(3)
  call check_redundant("C2d bad scaled", u, v, fx%G, unscale=3.0)
  call check(error, redundant_prints(3) - n0, 1, more="one inconsistent u-point is reported once (unscaled)")
  u3(isc-1,fx%G%jsc,2) = u3(isc-1,fx%G%jsc,2) - 1.0
  n0 = redundant_prints(3)
  call check_redundant_C("C3d bad", u3, v3, fx%G)
  call check(error, redundant_prints(3) - n0, 1, more="one inconsistent u-point is reported once (3d)")
  u(isc-1,fx%G%jsc+1) = u(isc-1,fx%G%jsc+1) - 1.0

  ! Restricting the range of points that are checked excludes the bad point
  n0 = redundant_prints(3)
  u(isc-1,fx%G%jsc+1) = u(isc-1,fx%G%jsc+1) + 1.0
  call check_redundant_C("C2d range", u, v, fx%G, is=isc, ie=fx%G%iec, js=fx%G%jsc, je=fx%G%jec)
  call check(error, redundant_prints(3) - n0, 0, more="a bad point outside the checked range is not reported")
  call end_aux(fx)
  call test_fixture_end(fx)
end subroutine test_redundant_C

!> Duplicated corner points must be equal for scalars and vectors on the B-grid, in 2-d and 3-d.
subroutine test_redundant_B(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  real, allocatable :: a(:,:), b(:,:), a3(:,:,:), b3(:,:,:) ! Test arrays at corner points [A ~> a]
  integer :: n0, i, j, k, isc, nx

  call test_fixture_init(fx, "debug_redundant_B")
  call start_aux(fx)
  isc = fx%G%isc ; nx = fx%G%iec - fx%G%isc + 1
  allocate(a(fx%G%IsdB:fx%G%IedB,fx%G%JsdB:fx%G%JedB), b(fx%G%IsdB:fx%G%IedB,fx%G%JsdB:fx%G%JedB))
  allocate(a3(fx%G%IsdB:fx%G%IedB,fx%G%JsdB:fx%G%JedB,2), b3(fx%G%IsdB:fx%G%IedB,fx%G%JsdB:fx%G%JedB,2))
  do j=fx%G%JsdB,fx%G%JedB ; do i=fx%G%IsdB,fx%G%IedB
    a(i,j) = 300.0 + 10.0*wrap_i(isc, nx, i) + j
    b(i,j) = 400.0 + 10.0*wrap_i(isc, nx, i) + j
  enddo ; enddo
  do k=1,2 ; a3(:,:,k) = a + real(k) ; b3(:,:,k) = b + real(k) ; enddo

  n0 = redundant_prints(2)
  call check_redundant_B("B scalar 2d", a, fx%G)
  call check_redundant_B("B scalar 3d", a3, fx%G, unscale=2.0)
  call check_redundant_B("B vector 2d", a, b, fx%G)
  call check_redundant_B("B vector 3d", a3, b3, fx%G, unscale=2.0)
  call check(error, redundant_prints(2) - n0, 0, more="a periodic B-grid array has no inconsistent points")

  a(isc-1,fx%G%jsc) = a(isc-1,fx%G%jsc) + 1.0
  n0 = redundant_prints(2)
  call check_redundant_B("B scalar 2d bad", a, fx%G)
  call check(error, redundant_prints(2) - n0, 1, more="one inconsistent B-grid scalar is reported once")
  a(isc-1,fx%G%jsc) = a(isc-1,fx%G%jsc) - 1.0

  b3(isc-1,fx%G%jsc+1,1) = b3(isc-1,fx%G%jsc+1,1) + 1.0
  n0 = redundant_prints(2)
  call check_redundant_B("B vector 3d bad", a3, b3, fx%G)
  call check(error, redundant_prints(2) - n0, 1, more="one inconsistent B-grid v-point is reported once")
  n0 = redundant_prints(2)
  a3(isc-1,fx%G%jsc,2) = a3(isc-1,fx%G%jsc,2) + 1.0
  call check_redundant_B("B vector 3d two bad", a3, b3, fx%G)
  call check(error, redundant_prints(2) - n0, 2, more="an inconsistent u-point and v-point are both reported")
  call end_aux(fx)
  call test_fixture_end(fx)
end subroutine test_redundant_B

!> Halo points of tracer-point arrays must equal the interior points that they wrap onto, if checked.
subroutine test_redundant_T(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  real, allocatable :: a(:,:), b(:,:), a3(:,:,:), b3(:,:,:) ! Test arrays at tracer points [A ~> a]
  integer :: n0, i, j, k, isc, iec, jsc, jec, nx

  call test_fixture_init(fx, "debug_redundant_T")
  isc = fx%G%isc ; iec = fx%G%iec ; jsc = fx%G%jsc ; jec = fx%G%jec ; nx = iec - isc + 1
  allocate(a(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), b(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed))
  allocate(a3(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,2), b3(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,2))
  do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    a(i,j) = 500.0 + 10.0*wrap_i(isc, nx, i) + j
    b(i,j) = 600.0 + 10.0*wrap_i(isc, nx, i) + j
  enddo ; enddo
  do k=1,2 ; a3(:,:,k) = a + real(k) ; b3(:,:,k) = b + real(k) ; enddo

  n0 = redundant_prints(1)
  call check_redundant_T("T scalar interior only", a, fx%G)
  call check_redundant_T("T scalar 2d", a, fx%G, is=isc-1, ie=iec+1, js=jsc, je=jec)
  call check_redundant_T("T scalar 3d", a3, fx%G, is=isc-1, ie=iec+1, js=jsc, je=jec, unscale=2.0)
  call check_redundant_T("T vector 2d", a, b, fx%G, is=isc-1, ie=iec+1, js=jsc, je=jec)
  call check_redundant_T("T vector 3d", a3, b3, fx%G, is=isc-1, ie=iec+1, js=jsc, je=jec)
  call check(error, redundant_prints(1) - n0, 0, more="halos of a periodic tracer array equal the interior points")

  ! The check does nothing on the computational domain, even with a bad value in it
  a(isc,jsc) = a(isc,jsc) + 1.0
  n0 = redundant_prints(1)
  call check_redundant_T("T scalar interior bad", a, fx%G)
  call check(error, redundant_prints(1) - n0, 0, more="the computational domain alone is not checked")
  a(isc,jsc) = a(isc,jsc) - 1.0

  a(isc-1,jsc+1) = a(isc-1,jsc+1) + 1.0
  n0 = redundant_prints(1)
  call check_redundant_T("T scalar 2d bad", a, fx%G, is=isc-1, ie=iec+1, js=jsc, je=jec)
  call check(error, redundant_prints(1) - n0, 1, more="one inconsistent halo point is reported once")
  a3(iec+1,jsc,2) = a3(iec+1,jsc,2) - 1.0
  n0 = redundant_prints(1)
  call check_redundant_T("T scalar 3d bad", a3, fx%G, is=isc-1, ie=iec+1, js=jsc, je=jec)
  call check(error, redundant_prints(1) - n0, 1, more="one inconsistent halo point in layer 2 is reported once")
  ! check_redundant_vT2d in src/diagnostics/MOM_debugging.F90 (lines 585-608) has three flaws that are avoided here:
  ! the last row to check is read from je only if js is present (line 585, a typo for present(je)), the loop over the
  ! u-components starts one row in (j=js_ch+1), and the loop over the v-components starts one column in (i=is_ch+1),
  ! so that points of the first row or column that is checked are never compared.  The bad v-point is therefore on the
  ! east side, away from the skipped column, and the bad u-point above is away from the skipped row.
  b(iec+1,jsc+1) = b(iec+1,jsc+1) + 1.0
  n0 = redundant_prints(1)
  call check_redundant_T("T vector 2d bad", a, b, fx%G, is=isc-1, ie=iec+1, js=jsc, je=jec)
  call check(error, redundant_prints(1) - n0, 2, more="halo points of the two components are reported")
  call test_fixture_end(fx)
end subroutine test_redundant_T

!> The vector checksum routines do their redundancy checks only when DEBUG_REDUNDANT is on.
subroutine test_vec_chksum(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  real, allocatable :: u(:,:), v(:,:), u3(:,:,:), v3(:,:,:) ! C-grid vector components [A ~> a]
  real, allocatable :: bu(:,:), bv(:,:), bu3(:,:,:), bv3(:,:,:) ! B-grid vector components [A ~> a]
  real, allocatable :: ta(:,:), tb(:,:), ta3(:,:,:), tb3(:,:,:) ! A-grid vector components [A ~> a]
  integer :: n0, n1, n2, n3, i, j, k, isc, nx

  call test_fixture_init(fx, "debug_vec_chksum", [character(len=60) :: 'DEBUG = True'])
  call MOM_debugging_init(fx%PF)
  call start_aux(fx)
  isc = fx%G%isc ; nx = fx%G%iec - fx%G%isc + 1
  allocate(u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed), v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB))
  allocate(u3(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,2), v3(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,2))
  allocate(bu(fx%G%IsdB:fx%G%IedB,fx%G%JsdB:fx%G%JedB), bv(fx%G%IsdB:fx%G%IedB,fx%G%JsdB:fx%G%JedB))
  allocate(bu3(fx%G%IsdB:fx%G%IedB,fx%G%JsdB:fx%G%JedB,2), bv3(fx%G%IsdB:fx%G%IedB,fx%G%JsdB:fx%G%JedB,2))
  allocate(ta(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), tb(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed))
  allocate(ta3(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,2), tb3(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,2))
  do j=fx%G%jsd,fx%G%jed ; do i=fx%G%IsdB,fx%G%IedB
    u(i,j) = 100.0 + 10.0*wrap_i(isc, nx, i) + j
  enddo ; enddo
  do j=fx%G%JsdB,fx%G%JedB ; do i=fx%G%isd,fx%G%ied
    v(i,j) = 200.0 + 10.0*wrap_i(isc, nx, i) + j
  enddo ; enddo
  do j=fx%G%JsdB,fx%G%JedB ; do i=fx%G%IsdB,fx%G%IedB
    bu(i,j) = 300.0 + 10.0*wrap_i(isc, nx, i) + j ; bv(i,j) = 400.0 + 10.0*wrap_i(isc, nx, i) + j
  enddo ; enddo
  do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    ta(i,j) = 500.0 + 10.0*wrap_i(isc, nx, i) + j ; tb(i,j) = 600.0 + 10.0*wrap_i(isc, nx, i) + j
  enddo ; enddo
  do k=1,2
    u3(:,:,k) = u + real(k) ; v3(:,:,k) = v + real(k) ; bu3(:,:,k) = bu + real(k) ; bv3(:,:,k) = bv + real(k)
    ta3(:,:,k) = ta + real(k) ; tb3(:,:,k) = tb + real(k)
  enddo

  n1 = redundant_prints(1) ; n2 = redundant_prints(2) ; n3 = redundant_prints(3)
  call vec_chksum("C vec 2d", u, v, fx%G)
  call vec_chksum_C("C vec 3d", u3, v3, fx%G, halos=1, unscale=2.0)
  call vec_chksum_C("C scalars 3d", u3, v3, fx%G, scalars=.true.)
  call vec_chksum_C("C scalars 2d", u, v, fx%G, scalars=.true.)
  call vec_chksum_B("B vec 2d", bu, bv, fx%G, symmetric=.true.)
  call vec_chksum_B("B vec 3d", bu3, bv3, fx%G, halos=1)
  call vec_chksum_B("B scalars 2d", bu, bv, fx%G, scalars=.true.)
  call vec_chksum_B("B scalars 3d", bu3, bv3, fx%G, scalars=.true.)
  call vec_chksum_A("A vec 2d", ta, tb, fx%G)
  call vec_chksum_A("A vec 3d", ta3, tb3, fx%G, halos=1, unscale=2.0)
  call vec_chksum_A("A scalars 2d", ta, tb, fx%G, scalars=.true.)
  call vec_chksum_A("A scalars 3d", ta3, tb3, fx%G, scalars=.true.)
  call check(error, abs(redundant_prints(1) - n1) + abs(redundant_prints(2) - n2) + abs(redundant_prints(3) - n3), &
             0, more="consistent arrays give no reports from the vector checksums")

  ! A bad duplicated point is found by the redundancy check of each routine when it is on
  u(isc-1,fx%G%jsc) = u(isc-1,fx%G%jsc) + 1.0 ; u3(isc-1,fx%G%jsc,1) = u3(isc-1,fx%G%jsc,1) + 1.0
  bu(isc-1,fx%G%jsc) = bu(isc-1,fx%G%jsc) + 1.0 ; bu3(isc-1,fx%G%jsc,1) = bu3(isc-1,fx%G%jsc,1) + 1.0
  n3 = redundant_prints(3)
  call vec_chksum("C vec 2d bad", u, v, fx%G)
  call vec_chksum_C("C vec 3d bad", u3, v3, fx%G)
  call check(error, redundant_prints(3) - n3, 2, more="bad C-grid points found by the vector checksums")
  n3 = redundant_prints(3)
  call vec_chksum_C("C scalars 2d bad", u, v, fx%G, scalars=.true.)
  call check(error, redundant_prints(3) - n3, 1, more="a bad point is found when the pair are scalars (C-grid)")
  n2 = redundant_prints(2)
  call vec_chksum_B("B vec 2d bad", bu, bv, fx%G)
  call vec_chksum_B("B vec 3d bad", bu3, bv3, fx%G)
  call check(error, redundant_prints(2) - n2, 2, more="bad B-grid points found by the vector checksums")
  n2 = redundant_prints(2)
  call vec_chksum_B("B scalars 2d bad", bu, bv, fx%G, scalars=.true.)
  call check(error, redundant_prints(2) - n2, 1, more="a bad point is found when the pair are scalars (B-grid)")

  ! With the redundancy check off, the same bad points are not reported
  call test_fixture_end(fx)
  call test_fixture_init(fx, "debug_vec_chksum_off", [character(len=60) :: 'DEBUG = True', 'DEBUG_REDUNDANT = False'])
  call MOM_debugging_init(fx%PF)
  n2 = redundant_prints(2) ; n3 = redundant_prints(3)
  call vec_chksum("C vec 2d off", u, v, fx%G)
  call vec_chksum_B("B vec 2d off", bu, bv, fx%G)
  call check(error, abs(redundant_prints(2) - n2) + abs(redundant_prints(3) - n3), 0, &
             more="no redundancy checks with DEBUG_REDUNDANT off")
  call test_fixture_end(fx)

  ! With the checksums off too, the arrays are not looked at at all
  call test_fixture_init(fx, "debug_vec_chksum_none")
  call MOM_debugging_init(fx%PF)
  n2 = redundant_prints(2) ; n3 = redundant_prints(3)
  call vec_chksum_A("A vec none", ta, tb, fx%G)
  call vec_chksum_C("C vec none", u3, v3, fx%G)
  call vec_chksum_B("B vec none", bu3, bv3, fx%G)
  call check(error, abs(redundant_prints(2) - n2) + abs(redundant_prints(3) - n3), 0, &
             more="no checks at all with the default parameters")
  call end_aux(fx)
  call test_fixture_end(fx)
end subroutine test_vec_chksum

!> The column integral checks return true if the sum is not equal to the expected value to within roundoff.
subroutine test_column_integrals(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: f(4), g(3) ! Column fields [A]
  real :: tiny_err ! An error of a few roundoff units in a sum of order 1 [A]

  ! f sums to exactly 1 and 0.1 + 0.2 + 0.7 sums to exactly 1 in floating point to within a few ulp.
  f = [ 0.25, 0.25, 0.25, 0.25 ] ; g = [ 0.1, 0.2, 0.7 ]
  tiny_err = 4.0 * epsilon(1.0)
  call check(error, check_column_integral(4, f, 1.0), .false., more="a column that sums to the known answer")
  call check(error, check_column_integral(4, f), .true., more="the expected sum defaults to zero")
  call check(error, check_column_integral(4, f - f), .false., more="a zero column sums to zero")
  call check(error, check_column_integral(3, g, 1.0), .false., more="roundoff differences are tolerated")
  call check(error, check_column_integral(4, f, 1.0 + 1.0e-6), .true., more="a larger difference is reported")
  ! The partial sums reach 1e8, so the roundoff estimate (about 2e-8) is larger than a difference of 1e-9
  call check(error, check_column_integral(4, [1.0e8, 1.0, -1.0e8, 0.5], 1.5 + 1.0e-9), .false., &
             more="the tolerance grows with the size of the partial sums")
  call check(error, check_column_integral(4, [1.0, 1.0, -1.0, 0.5], 1.5 + 1.0e-9), .true., &
             more="a small difference is reported when the partial sums are small")
  call check(error, check_column_integral(1, [2.0], 2.0), .false., more="a single level that matches")
  call check(error, check_column_integral(1, [2.0], 2.0 + tiny_err * 1.0e3), .true., more="a single level that differs")

  call check(error, check_column_integrals(4, f, 3, g), .false., more="columns with the same sum")
  call check(error, check_column_integrals(4, f, 3, g * 1.001), .true., more="columns with different sums")
  call check(error, check_column_integrals(4, [0.5, 0.25, 7.0, 0.25], 3, g, missing_value=7.0), .false., &
             more="elements at the missing value are omitted from the first column")
  call check(error, check_column_integrals(3, g, 4, [0.5, -9.0, 0.25, 0.25], missing_value=-9.0), .false., &
             more="elements at the missing value are omitted from the second column")
  call check(error, check_column_integrals(4, [0.5, 0.25, 7.0, 0.25], 3, g), .true., &
             more="the value 7 is counted without the missing value")
end subroutine test_column_integrals

!> The total of a field weighted by thickness and area, and the volume totals, agree with sums done by the test.
subroutine test_totals(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  real, allocatable :: h(:,:,:), T(:,:,:), S(:,:,:), area(:,:) ! Thickness [H], temperature [C], salinity [S], area [L2]
  real :: expect, expect_h ! Sums computed here [A H L2] and [H L2]
  real :: Hscale ! Conversion from thickness units to m [m H-1 ~> 1]
  integer :: i, j, k, isd, ied, jsd, jed

  call test_fixture_init(fx, "debug_totals")
  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed
  allocate(h(isd:ied,jsd:jed,3), T(isd:ied,jsd:jed,3), S(isd:ied,jsd:jed,3), area(isd:ied,jsd:jed))
  do k=1,3 ; do j=jsd,jed ; do i=isd,ied
    h(i,j,k) = (10.0*k + i) * fx%GV%m_to_H
    T(i,j,k) = (5.0 + 0.5*k + 0.1*j) * fx%US%degC_to_C
    S(i,j,k) = (34.0 + 0.25*k) * fx%US%ppt_to_S
  enddo ; enddo ; enddo
  area(:,:) = fx%G%areaT(:,:)
  expect = 0.0 ; expect_h = 0.0
  do k=1,3 ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    expect = expect + (h(i,j,k) * fx%GV%H_to_m) * (T(i,j,k) * fx%US%C_to_degC) * (area(i,j) * fx%US%L_to_m**2)
    expect_h = expect_h + (h(i,j,k) * fx%GV%H_to_m) * (area(i,j) * fx%US%L_to_m**2)
  enddo ; enddo ; enddo
  Hscale = fx%GV%H_to_m
  call check_real(error, totalStuff(fx%G%HI, h, area, T, unscale=fx%US%C_to_degC * Hscale * fx%US%L_to_m**2), &
                  expect, thr=1.0e-12*expect, more="the thickness and area weighted sum of temperature [degC m3]")
  ! The sum of ones is the volume
  S(:,:,:) = 1.0
  call check_real(error, totalStuff(fx%G%HI, h, area, S, unscale=Hscale * fx%US%L_to_m**2), expect_h, &
                  thr=1.0e-12*expect_h, more="the sum of the weights is the volume [m3]")

  ! The totals are written to the output (with changes the second time) whether or not the unit scaling is given.
  ! The text is not read back, so these calls only check that they work for both forms of the arguments.
  S(:,:,:) = 35.0 * fx%US%ppt_to_S
  call totalTandS(fx%G%HI, h, area, T, S, "first call", fx%US, Hscale)
  h(:,:,1) = h(:,:,1) + 1.0 * fx%GV%m_to_H
  call totalTandS(fx%G%HI, h, area, T, S, "second call", fx%US, Hscale)
  call totalTandS(fx%G%HI, h, area, T, S, "third call without units")
  call test_fixture_end(fx)
end subroutine test_totals

end module MOM_debugging_tests
