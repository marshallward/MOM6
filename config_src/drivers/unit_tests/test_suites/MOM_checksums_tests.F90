! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the checksum routines in MOM_checksums.
!!
!! The checksum routines only report their results by writing to an I/O unit (the optional logunit
!! argument, or stderr), and only on the root PE.  The tests therefore direct the output to a scratch
!! file, read it back on every PE, and parse the numbers that were written.  The parsed values are
!! broadcast to all PEs, so the tests work for any number of PEs.
!!
!! The test fields are analytic functions of the global indices, so that the expected global checksums
!! and statistics can be computed independently of the domain decomposition.
!!
!! The tests share a distributed domain, which is set up (along with FMS and MPI) by
!! checksums_tests_init() and torn down by checksums_tests_end(), both of which must be
!! called by the driver program, before and after the tests are run respectively.
module MOM_checksums_tests

use MOM_array_transform, only : rotate_array
use MOM_checksums, only : chksum0, zchksum, chksum, hchksum, Bchksum, uchksum, vchksum, qchksum
use MOM_checksums, only : hchksum_pair, Bchksum_pair, uvchksum, is_NaN, field_checksum
use MOM_coms, only : PE_here, root_PE, num_PEs, sum_across_PEs
use MOM_domains, only : MOM_domain_type, create_MOM_domain, MOM_infra_init, MOM_infra_end
use MOM_domains, only : MOM_define_layout
use MOM_error_handler, only : MOM_set_verbosity, is_root_pe
use MOM_hor_index, only : hor_index_type, hor_index_init, rotate_hor_index
use testdrive, only : check, error_type, new_unittest, unittest_type
use MOM_testdrive_utils, only : check_real, collect_error
use iso_fortran_env, only : int64

implicit none ; private

public :: collect_tests, checksums_tests_init, checksums_tests_end

integer, parameter :: n_global(2) = (/12, 8/) !< Global i-, j- dimensions of domain (h-points)
integer, parameter :: nk = 3 !< Number of layers in the 3-d test fields
integer, parameter :: max_lines = 24 !< The most lines of output that are read back
integer, parameter :: line_len = 240 !< The length of each line of output that is read back
real, parameter :: stat_tol = 1.0e-12 !< Tolerance for the reported means [A].  The test fields are exact
                                      !! multiples of 1/8 of order 10, so any difference comes from the
                                      !! rounding of the reproducing sum (~1e-16 relative) and of the
                                      !! 17 digit output format.

type(MOM_domain_type), pointer :: Domain => NULL() !< Ocean model domain shared by the tests
type(hor_index_type) :: HI !< A hor_index_type for array extents, shared by the tests

contains

!> Collect the checksum tests.
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("bitcount of known scalars", test_scalar_bitcount), &
    new_unittest("scalar scale and unscale", test_scalar_scale), &
    new_unittest("column statistics and bitcount", test_column), &
    new_unittest("negative zero is not reported", test_negative_zero), &
    new_unittest("h-point checksum is global and root-only", test_h_global), &
    new_unittest("h-point checksum ignores halos", test_h_halo_independent), &
    new_unittest("h-point checksum sees interior changes", test_h_interior_change), &
    new_unittest("h-point haloshift and omit_corners", test_h_haloshift), &
    new_unittest("h-point checksum is order independent", test_h_permutation), &
    new_unittest("scale and unscale", test_h_scale), &
    new_unittest("3-d checksum sums the layers", test_h_3d), &
    new_unittest("q-point symmetric domain", test_B_symmetric), &
    new_unittest("u-point symmetric domain", test_u_symmetric), &
    new_unittest("v-point symmetric domain", test_v_symmetric), &
    new_unittest("staggered haloshift with symmetric", test_staggered_haloshift), &
    new_unittest("pair checksums match individual ones", test_pairs), &
    new_unittest("rotated indices give the same checksum", test_rotated), &
    new_unittest("legacy chksum 1d 2d 3d", test_legacy_chksum), &
    new_unittest("legacy chksum1d compares PEs", test_chksum1d_compare), &
    new_unittest("is_NaN", test_is_NaN), &
    new_unittest("NaN in halo is tolerated", test_nan_in_halo), &
    new_unittest("field_checksum properties", test_field_checksum) ]
end subroutine collect_tests

!> Initialize FMS and MPI and create the domain used by the tests.
subroutine checksums_tests_init()
  integer :: io_unit ! i/o unit for creating input.nml (sigh)
  integer :: layout(2) ! PE count in i-, j- directions

  ! FMS requires the file "input.nml" to exist ...
  open(newunit=io_unit, file="input.nml", status="replace", action="write")
  close(io_unit) ! ... but an empty input.nml is sufficient

  call MOM_infra_init()
  call MOM_set_verbosity(2)

  ! Setup distributed domain with symmetric memory
  call MOM_define_layout(n_global, num_PEs(), layout)
  call create_MOM_domain(Domain, n_global, (/2,2/), (/.false.,.false./), .false., layout, symmetric=.true.)
  call hor_index_init(Domain, HI)
end subroutine checksums_tests_init

!> Remove the "input.nml" file created to boot FMS and shut down the infrastructure.
subroutine checksums_tests_end()
  integer :: io_unit ! i/o unit for deleting input.nml

  if (PE_here() == root_PE()) then ! Can only delete the file once (i.e. on root PE)
    open(newunit=io_unit, file="input.nml", status="replace", action="write")
    close(io_unit, status="delete") ! we could leave this in place but that would be untidy
  endif

  call MOM_infra_end()
end subroutine checksums_tests_end

! ------------------------------------------------------------------------------------------------
! Helpers for the test fields and for reading back the output
! ------------------------------------------------------------------------------------------------

!> The test field at global indices (i,j) in layer k.  Every value is a multiple of 1/8 (so sums are exact)
!! and the values take a variety of signs and bit patterns.
real function fval(i, j, k)
  integer, intent(in) :: i !< Global i-index [nondim]
  integer, intent(in) :: j !< Global j-index [nondim]
  integer, intent(in) :: k !< Layer index [nondim]

  fval = ((0.25 * real(i) - 0.5 * real(j)) + 0.125 * real(mod(i*j, 7))) + 0.75 * real(k)
end function fval

!> The number of set bits in the representation of abs(x) [nondim], computed independently of MOM_checksums.
integer function bits(x)
  real, intent(in) :: x !< The value being counted [A]

  bits = popcnt(transfer(abs(x), 1_int64))
end function bits

!> A quiet NaN, created without arithmetic.
real function nan_value()
  nan_value = transfer(9221120237041090560_int64, 1.0)
end function nan_value

!> Expected global bitcount, mean, minimum and maximum of the test field s*fval over the global index
!! ranges ilo:ihi, jlo:jhi and layers klo:khi.  The mean is the sum over all of the points divided by
!! the number of points.
subroutine expected(ilo, ihi, jlo, jhi, s, bc, mean, vmin, vmax, klo, khi)
  integer, intent(in)  :: ilo !< First global i-index [nondim]
  integer, intent(in)  :: ihi !< Last global i-index [nondim]
  integer, intent(in)  :: jlo !< First global j-index [nondim]
  integer, intent(in)  :: jhi !< Last global j-index [nondim]
  real,    intent(in)  :: s   !< Scale factor applied to the field [nondim]
  integer, intent(out) :: bc  !< Expected sum of the bitcounts [nondim]
  real,    intent(out) :: mean !< Expected mean [A]
  real,    intent(out) :: vmin !< Expected minimum [A]
  real,    intent(out) :: vmax !< Expected maximum [A]
  integer, optional, intent(in) :: klo !< First layer (default 0) [nondim]
  integer, optional, intent(in) :: khi !< Last layer (default 0) [nondim]
  integer :: i, j, k, k1, k2, n
  real :: v, tot

  k1 = 0 ; if (present(klo)) k1 = klo
  k2 = 0 ; if (present(khi)) k2 = khi
  bc = 0 ; tot = 0.0 ; n = 0 ; vmin = huge(1.0) ; vmax = -huge(1.0)
  do k=k1,k2 ; do j=jlo,jhi ; do i=ilo,ihi
    v = s * fval(i, j, k)
    bc = bc + bits(v)
    tot = tot + v
    n = n + 1
    vmin = min(vmin, v) ; vmax = max(vmax, v)
  enddo ; enddo ; enddo
  mean = tot / real(n)
end subroutine expected

!> Expected bitcount of the test field over the given global index ranges.
integer function ebc(ilo, ihi, jlo, jhi, s, klo, khi)
  integer, intent(in) :: ilo !< First global i-index [nondim]
  integer, intent(in) :: ihi !< Last global i-index [nondim]
  integer, intent(in) :: jlo !< First global j-index [nondim]
  integer, intent(in) :: jhi !< Last global j-index [nondim]
  real,    intent(in) :: s   !< Scale factor applied to the field [nondim]
  integer, optional, intent(in) :: klo !< First layer (default 0) [nondim]
  integer, optional, intent(in) :: khi !< Last layer (default 0) [nondim]
  real :: mean, vmin, vmax
  call expected(ilo, ihi, jlo, jhi, s, ebc, mean, vmin, vmax, klo, khi)
end function ebc

!> Open a scratch file to receive checksum output.
integer function open_log()
  open(newunit=open_log, status="scratch", action="readwrite", form="formatted")
end function open_log

!> Read back and close the scratch file, returning the lines in it.
subroutine read_log(u, lines, nl)
  integer, intent(in) :: u !< The unit to read and close [nondim]
  character(len=line_len), intent(out) :: lines(max_lines) !< The lines in the file
  integer, intent(out) :: nl !< The number of lines in the file [nondim]
  integer :: ios
  character(len=line_len) :: buf

  lines(:) = "" ; nl = 0
  rewind(u)
  do
    read(u, '(a)', iostat=ios) buf
    if (ios /= 0) exit
    nl = nl + 1
    if (nl <= max_lines) lines(nl) = buf
  enddo
  close(u)
end subroutine read_log

!> The total number of lines written by all PEs, which should be the lines written by the root PE
!! alone.
integer function total_lines(nl)
  integer, intent(in) :: nl !< The number of lines written by this PE [nondim]
  total_lines = nl
  call sum_across_PEs(total_lines)
end function total_lines

!> Parse the integer following the key in a line (root PE only) and broadcast it to all PEs.
integer function get_int(lines, n, key)
  character(len=line_len), intent(in) :: lines(max_lines) !< The lines of output
  integer, intent(in) :: n !< The line to parse [nondim]
  character(len=*), intent(in) :: key !< The text preceding the integer
  integer :: p

  get_int = 0
  if (is_root_pe()) then
    p = index(lines(n), key)
    if (p > 0) read(lines(n)(p+len(key):p+len(key)+9), '(i10)') get_int
    if (p == 0) get_int = -999999
  endif
  call sum_across_PEs(get_int)
end function get_int

!> Parse the real following the key in a line (root PE only) and broadcast it to all PEs.
real function get_real(lines, n, key)
  character(len=line_len), intent(in) :: lines(max_lines) !< The lines of output
  integer, intent(in) :: n !< The line to parse [nondim]
  character(len=*), intent(in) :: key !< The text preceding the real number
  integer :: p

  get_real = 0.0
  if (is_root_pe()) then
    p = index(lines(n), key)
    if (p > 0) read(lines(n)(p+len(key):p+len(key)+24), '(es25.16)') get_real
    if (p == 0) get_real = -1.0e30
  endif
  call sum_across_PEs(get_real)
end function get_real

!> True if the first n lines of two outputs are identical on all PEs.
logical function same_lines(a, b, n)
  character(len=line_len), intent(in) :: a(max_lines) !< The first set of lines
  character(len=line_len), intent(in) :: b(max_lines) !< The second set of lines
  integer, intent(in) :: n !< The number of lines to compare [nondim]
  integer :: nbad, m

  nbad = 0
  do m=1,n ; if (a(m) /= b(m)) nbad = nbad + 1 ; enddo
  call sum_across_PEs(nbad)
  same_lines = (nbad == 0)
end function same_lines

!> Check the statistics line (mean, min, max) of the output line n against the expected values.
subroutine check_stats(error, lines, n, mean, vmin, vmax, label)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  character(len=line_len), intent(in) :: lines(max_lines) !< The lines of output
  integer, intent(in) :: n !< The line to check [nondim]
  real, intent(in) :: mean !< Expected mean [A]
  real, intent(in) :: vmin !< Expected minimum [A]
  real, intent(in) :: vmax !< Expected maximum [A]
  character(len=*), intent(in) :: label !< Context for failure messages
  type(error_type), allocatable :: err

  call check_real(err, get_real(lines, n, " mean="), mean, more=label//" mean", thr=stat_tol)
  call collect_error(error, err)
  call check_real(err, get_real(lines, n, "min="), vmin, more=label//" min", thr=0.0)
  call collect_error(error, err)
  call check_real(err, get_real(lines, n, "max="), vmax, more=label//" max", thr=0.0)
  call collect_error(error, err)
end subroutine check_stats

!> Fill a q-, u-, v- or h-point array over its whole data domain with the test field, using global indices.
subroutine fill2(a, k, di, dj)
  real, intent(out) :: a(:,:) !< The array to fill, with lower bounds given by di and dj [A]
  integer, intent(in) :: k !< The layer index passed to the test field [nondim]
  integer, intent(in) :: di !< Local i-index of the first column of a [nondim]
  integer, intent(in) :: dj !< Local j-index of the first row of a [nondim]
  integer :: i, j

  do j=1,size(a,2) ; do i=1,size(a,1)
    a(i,j) = fval(i-1+di+HI%idg_offset, j-1+dj+HI%jdg_offset, k)
  enddo ; enddo
end subroutine fill2

! ------------------------------------------------------------------------------------------------
! Tests
! ------------------------------------------------------------------------------------------------

!> The bitcount of simple numbers is known by hand from their IEEE-754 double representation.
subroutine test_scalar_bitcount(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real, parameter :: x(7) = (/ 1.0, 2.0, 3.0, 0.5, 0.0, -1.0, -3.0 /) ! Values to checksum [A]
  ! 1.0 = 0x3FF0... (10 ones), 2.0 = 0x4000..., 3.0 = 0x4008..., 0.5 = 0x3FE0..., and the sign is ignored.
  integer, parameter :: c(7) = (/ 10, 1, 2, 9, 0, 10, 2 /) ! Hand-counted bitcounts [nondim]
  character(len=line_len) :: lines(max_lines)
  integer :: n, u, nl

  do n=1,size(x)
    u = open_log()
    call chksum0(x(n), "s", logunit=u)
    call read_log(u, lines, nl)
    call check(err, total_lines(nl), 2, more="chksum0 writes statistics and checksum lines exactly once")
    call collect_error(error, err)
    call check(err, get_int(lines, 2, "c="), c(n), more="bitcount of scalar")
    call collect_error(error, err)
    call check_stats(err, lines, 1, x(n), x(n), x(n), "statistics of a scalar equal the scalar")
    call collect_error(error, err)
  enddo
end subroutine test_scalar_bitcount

!> The scale factor multiplies the statistics and is applied before the bitcount; unscale takes precedence.
subroutine test_scalar_scale(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  character(len=line_len) :: lines(max_lines)
  integer :: u, nl

  u = open_log()
  call chksum0(2.0, "s", scale=3.0, logunit=u) ! 6.0 = 0x4018...
  call read_log(u, lines, nl)
  call check_stats(err, lines, 1, 6.0, 6.0, 6.0, "scale=3 of 2")
  call collect_error(error, err)
  call check(err, get_int(lines, 2, "c="), 3, more="bitcount of 3*2=6")
  call collect_error(error, err)

  u = open_log()
  call chksum0(2.0, "s", scale=3.0, unscale=0.5, logunit=u) ! unscale wins: 1.0
  call read_log(u, lines, nl)
  call check_stats(err, lines, 1, 1.0, 1.0, 1.0, "unscale takes precedence over scale")
  call collect_error(error, err)
  call check(err, get_int(lines, 2, "c="), 10, more="bitcount of 0.5*2=1")
  call collect_error(error, err)
end subroutine test_scalar_scale

!> zchksum statistics and bitcount for a 1-d array, including independence of the element order.
subroutine test_column(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real :: a(4) ! A column [A]
  character(len=line_len) :: lines(max_lines), lines_r(max_lines)
  integer :: u, nl

  a = (/ -2.0, 1.0, 3.0, 0.5 /)
  u = open_log()
  call zchksum(a, "z", logunit=u)
  call read_log(u, lines, nl)
  ! mean = 2.5/4, bitcounts 1 + 10 + 2 + 9
  call check_stats(err, lines, 1, 0.625, -2.0, 3.0, "column")
  call collect_error(error, err)
  call check(err, get_int(lines, 2, "c="), 22, more="column bitcount")
  call collect_error(error, err)

  u = open_log()
  call zchksum(a(4:1:-1), "z", logunit=u)
  call read_log(u, lines_r, nl)
  call check(err, same_lines(lines, lines_r, 2), more="reversed column gives identical output")
  call collect_error(error, err)

  u = open_log()
  call zchksum(a, "z", scale=2.0, logunit=u)
  call read_log(u, lines, nl)
  call check_stats(err, lines, 1, 1.25, -4.0, 6.0, "column with scale=2")
  call collect_error(error, err)
  ! The scaled values are -4 (2 bits), 2 (1 bit), 6 (3 bits) and 1 (10 bits).
  call check(err, get_int(lines, 2, "c="), 2 + 1 + 3 + 10, more="scaled column bitcount")
  call collect_error(error, err)
end subroutine test_column

!> Negative zero is added to +0 so that it is never reported as -0.
subroutine test_negative_zero(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real :: a(2) ! A column [A]
  real :: neg0 ! Negative zero [A]
  character(len=line_len) :: lines(max_lines)
  integer :: u, nl, bad

  neg0 = sign(0.0, -1.0)
  a = (/ neg0, 1.0 /)
  u = open_log()
  call zchksum(a, "z", logunit=u)
  call read_log(u, lines, nl)
  bad = 0
  if (is_root_pe()) then
    if (index(lines(1), "-0.0000") > 0) bad = 1
  endif
  call sum_across_PEs(bad)
  call check(err, bad, 0, more="minimum of a column with -0.0 must be printed as +0")
  call collect_error(error, err)
  call check(err, get_int(lines, 2, "c="), 10, more="bitcount ignores the sign of zero")
  call collect_error(error, err)
end subroutine test_negative_zero

!> hchksum reports the global checksum and statistics, from the root PE only.
subroutine test_h_global(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real :: a(HI%isd:HI%ied, HI%jsd:HI%jed) ! The test field [A]
  character(len=line_len) :: lines(max_lines)
  integer :: u, nl, bc
  real :: mean, vmin, vmax

  call fill2(a, 0, HI%isd, HI%jsd)
  u = open_log()
  call hchksum(a, "h", HI, logunit=u)
  call read_log(u, lines, nl)
  call expected(1, n_global(1), 1, n_global(2), 1.0, bc, mean, vmin, vmax)
  call check(err, total_lines(nl), 2, more="two lines written in total (statistics then checksum), not one per PE")
  call collect_error(error, err)
  call check(err, get_int(lines, 2, "c="), bc, more="global bitcount")
  call collect_error(error, err)
  call check_stats(err, lines, 1, mean, vmin, vmax, "global statistics")
  call collect_error(error, err)
end subroutine test_h_global

!> Values in the halo do not change the checksum or statistics when no haloshift is requested.
subroutine test_h_halo_independent(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real :: a(HI%isd:HI%ied, HI%jsd:HI%jed) ! The test field [A]
  character(len=line_len) :: lines(max_lines), lines2(max_lines)
  integer :: u, nl, i, j

  call fill2(a, 0, HI%isd, HI%jsd)
  u = open_log()
  call hchksum(a, "h", HI, logunit=u)
  call read_log(u, lines, nl)

  do j=HI%jsd,HI%jed ; do i=HI%isd,HI%ied
    if ((i < HI%isc) .or. (i > HI%iec) .or. (j < HI%jsc) .or. (j > HI%jec)) a(i,j) = -123456.789
  enddo ; enddo
  u = open_log()
  call hchksum(a, "h", HI, logunit=u)
  call read_log(u, lines2, nl)
  call check(err, same_lines(lines, lines2, 2), more="overwriting every halo point changes nothing")
  call collect_error(error, err)
end subroutine test_h_halo_independent

!> Changing one interior value changes the bitcount and, if it is the largest value, the maximum.
subroutine test_h_interior_change(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real :: a(HI%isd:HI%ied, HI%jsd:HI%jed) ! The test field [A]
  character(len=line_len) :: lines(max_lines)
  integer :: u, nl, bc, bc0, i, j, ig, jg
  real :: mean, vmin, vmax, old

  call expected(1, n_global(1), 1, n_global(2), 1.0, bc0, mean, vmin, vmax)
  ! Change every global point in turn: the checksum must change whenever the bit count of the point does.
  do jg=1,n_global(2) ; do ig=1,n_global(1)
    call fill2(a, 0, HI%isd, HI%jsd)
    old = fval(ig, jg, 0)
    i = ig - HI%idg_offset ; j = jg - HI%jdg_offset
    if ((i >= HI%isc) .and. (i <= HI%iec) .and. (j >= HI%jsc) .and. (j <= HI%jec)) a(i,j) = 1000.0
    u = open_log()
    call hchksum(a, "h", HI, logunit=u)
    call read_log(u, lines, nl)
    bc = bc0 - bits(old) + bits(1000.0)
    call check(err, get_int(lines, 2, "c="), bc, more="bitcount after setting one point to 1000")
    call collect_error(error, err)
    call check_real(err, get_real(lines, 1, "max="), max(vmax, 1000.0), thr=0.0, &
                    more="maximum after setting one point to 1000")
    call collect_error(error, err)
  enddo ; enddo
end subroutine test_h_interior_change

!> The haloshift argument adds checksums of the array shifted into the halos; the corners can be omitted.
subroutine test_h_haloshift(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real :: a(HI%isd:HI%ied, HI%jsd:HI%jed) ! The test field [A]
  character(len=line_len) :: lines(max_lines), lines2(max_lines)
  integer :: u, nl, ni, nj, bc0, h

  ni = n_global(1) ; nj = n_global(2)
  call fill2(a, 0, HI%isd, HI%jsd)
  u = open_log()
  call hchksum(a, "h", HI, logunit=u, haloshift=0)
  call read_log(u, lines2, nl)
  bc0 = get_int(lines2, 2, "c=")
  call check(err, bc0, ebc(1, ni, 1, nj, 1.0), more="haloshift=0 bitcount")
  call collect_error(error, err)
  call check(err, total_lines(nl), 2, more="haloshift=0 is a single checksum line")
  call collect_error(error, err)

  do h=1,2
    u = open_log()
    call hchksum(a, "h", HI, logunit=u, haloshift=h)
    call read_log(u, lines, nl)
    call check(err, get_int(lines, 2, "c="), bc0, more="unshifted checksum unchanged by haloshift")
    call collect_error(error, err)
    call check(err, get_int(lines, 2, "sw="), ebc(1-h, ni-h, 1-h, nj-h, 1.0), more="SW shifted checksum")
    call collect_error(error, err)
    call check(err, get_int(lines, 2, "se="), ebc(1+h, ni+h, 1-h, nj-h, 1.0), more="SE shifted checksum")
    call collect_error(error, err)
    call check(err, get_int(lines, 2, "nw="), ebc(1-h, ni-h, 1+h, nj+h, 1.0), more="NW shifted checksum")
    call collect_error(error, err)
    call check(err, get_int(lines, 2, "ne="), ebc(1+h, ni+h, 1+h, nj+h, 1.0), more="NE shifted checksum")
    call collect_error(error, err)

    u = open_log()
    call hchksum(a, "h", HI, logunit=u, haloshift=h, omit_corners=.true.)
    call read_log(u, lines, nl)
    call check(err, get_int(lines, 2, "N="), ebc(1, ni, 1+h, nj+h, 1.0), more="N shifted checksum")
    call collect_error(error, err)
    call check(err, get_int(lines, 2, "S="), ebc(1, ni, 1-h, nj-h, 1.0), more="S shifted checksum")
    call collect_error(error, err)
    call check(err, get_int(lines, 2, "E="), ebc(1+h, ni+h, 1, nj, 1.0), more="E shifted checksum")
    call collect_error(error, err)
    call check(err, get_int(lines, 2, "W="), ebc(1-h, ni-h, 1, nj, 1.0), more="W shifted checksum")
    call collect_error(error, err)
  enddo

  ! A negative haloshift requests the whole halo, which is 2 points wide here
  u = open_log()
  call hchksum(a, "h", HI, logunit=u, haloshift=-1)
  call read_log(u, lines, nl)
  call check(err, get_int(lines, 2, "ne="), ebc(3, ni+2, 3, nj+2, 1.0), more="haloshift=-1 uses the full halo")
  call collect_error(error, err)

  ! With a halo shift, a change in the halo is seen by the shifted checksum but not by the unshifted one
  a(HI%isc-1, HI%jsc) = 555.0
  u = open_log()
  call hchksum(a, "h", HI, logunit=u, haloshift=1)
  call read_log(u, lines2, nl)
  call check(err, get_int(lines2, 2, "c="), bc0, more="unshifted checksum after changing a halo point")
  call collect_error(error, err)
end subroutine test_h_haloshift

!> A permutation of the values (here a rotation by 180 degrees of the global array) leaves the bitcount,
!! mean, minimum and maximum unchanged, including bitwise for the mean.
subroutine test_h_permutation(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real :: a(HI%isd:HI%ied, HI%jsd:HI%jed) ! The test field [A]
  real :: b(HI%isd:HI%ied, HI%jsd:HI%jed) ! The test field with its points permuted [A]
  character(len=line_len) :: lines(max_lines), lines2(max_lines)
  integer :: u, nl, i, j

  call fill2(a, 0, HI%isd, HI%jsd)
  do j=HI%jsd,HI%jed ; do i=HI%isd,HI%ied
    b(i,j) = fval(n_global(1) + 1 - (i + HI%idg_offset), n_global(2) + 1 - (j + HI%jdg_offset), 0)
  enddo ; enddo
  u = open_log()
  call hchksum(a, "h", HI, logunit=u)
  call read_log(u, lines, nl)
  u = open_log()
  call hchksum(b, "h", HI, logunit=u)
  call read_log(u, lines2, nl)
  call check(err, same_lines(lines, lines2, 2), more="reflected global array gives identical checksum and statistics")
  call collect_error(error, err)
end subroutine test_h_permutation

!> The scale argument multiplies the statistics and the scaled values are what is bit-counted.
subroutine test_h_scale(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real :: a(HI%isd:HI%ied, HI%jsd:HI%jed) ! The test field [A]
  character(len=line_len) :: lines(max_lines), lines2(max_lines)
  integer :: u, nl, bc
  real :: mean, vmin, vmax
  real, parameter :: s = 3.0 ! A scale factor, for which scaling of multiples of 1/8 is exact [nondim]

  call fill2(a, 0, HI%isd, HI%jsd)
  call expected(1, n_global(1), 1, n_global(2), s, bc, mean, vmin, vmax)
  u = open_log()
  call hchksum(a, "h", HI, logunit=u, scale=s)
  call read_log(u, lines, nl)
  call check(err, get_int(lines, 2, "c="), bc, more="bitcount of the scaled values")
  call collect_error(error, err)
  call check_stats(err, lines, 1, mean, vmin, vmax, "scaled statistics")
  call collect_error(error, err)

  u = open_log()
  call hchksum(a, "h", HI, logunit=u, unscale=s)
  call read_log(u, lines2, nl)
  call check(err, same_lines(lines, lines2, 2), more="unscale is a synonym of scale")
  call collect_error(error, err)

  u = open_log()
  call hchksum(a, "h", HI, logunit=u, scale=7.0, unscale=s)
  call read_log(u, lines2, nl)
  call check(err, same_lines(lines, lines2, 2), more="unscale takes precedence over scale")
  call collect_error(error, err)

  a(:,:) = s * a(:,:)
  u = open_log()
  call hchksum(a, "h", HI, logunit=u)
  call read_log(u, lines2, nl)
  call check(err, same_lines(lines, lines2, 2), more="scale=s equals pre-multiplying the array by s")
  call collect_error(error, err)
end subroutine test_h_scale

!> The 3-d checksum is the sum of the layer checksums; a single layer matches the 2-d routine.
subroutine test_h_3d(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real :: a(HI%isd:HI%ied, HI%jsd:HI%jed, nk) ! The 3-d test field [A]
  real :: a2(HI%isd:HI%ied, HI%jsd:HI%jed) ! A single layer of the test field [A]
  character(len=line_len) :: lines(max_lines), lines2(max_lines)
  integer :: u, nl, k, bc
  real :: mean, vmin, vmax

  do k=1,nk
    call fill2(a(:,:,k), k, HI%isd, HI%jsd)
  enddo
  call expected(1, n_global(1), 1, n_global(2), 1.0, bc, mean, vmin, vmax, 1, nk)
  u = open_log()
  call hchksum(a, "h3", HI, logunit=u)
  call read_log(u, lines, nl)
  call check(err, get_int(lines, 2, "c="), bc, more="3-d bitcount is the sum over layers")
  call collect_error(error, err)
  call check_stats(err, lines, 1, mean, vmin, vmax, "3-d statistics")
  call collect_error(error, err)

  ! A single layer is the same as the 2-d routine
  a2(:,:) = a(:,:,2)
  u = open_log()
  call hchksum(a(:,:,2:2), "h3", HI, logunit=u)
  call read_log(u, lines, nl)
  u = open_log()
  call hchksum(a2, "h3", HI, logunit=u)
  call read_log(u, lines2, nl)
  call check(err, same_lines(lines, lines2, 2), more="one-layer 3-d checksum matches the 2-d checksum")
  call collect_error(error, err)

  ! The layer order does not matter
  u = open_log()
  call hchksum(a(:,:,nk:1:-1), "h3", HI, logunit=u)
  call read_log(u, lines2, nl)
  u = open_log()
  call hchksum(a, "h3", HI, logunit=u)
  call read_log(u, lines, nl)
  call check(err, same_lines(lines, lines2, 2), more="reversing the layer order gives the same output")
  call collect_error(error, err)
end subroutine test_h_3d

!> Q-point arrays: the plain checksum covers the h-point computational domain, and symmetric=.true. adds
!! the western and southern boundary vertices to the statistics and the shifted checksums.
subroutine test_B_symmetric(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real :: a(HI%IsdB:HI%IedB, HI%JsdB:HI%JedB) ! The test field at q-points [A]
  character(len=line_len) :: lines(max_lines), lines0(max_lines)
  integer :: u, nl, ni, nj, bc
  real :: mean, vmin, vmax, vmin1, vmax1, m1

  ni = n_global(1) ; nj = n_global(2)
  call fill2(a, 0, HI%IsdB, HI%JsdB)
  ! Put an extreme value on the global south-west vertex, which lies outside the h-point domain.
  call set_global(a, 0, 0, 1000.0, HI%IsdB, HI%JsdB)

  call expected(1, ni, 1, nj, 1.0, bc, mean, vmin, vmax)
  ! The statistics of the symmetric domain include global index 0, which holds 1000 here
  call expected(0, ni, 0, nj, 1.0, bc, m1, vmin1, vmax1)
  vmax1 = 1000.0
  u = open_log()
  call Bchksum(a, "B", HI, logunit=u)
  call read_log(u, lines0, nl)
  call check(err, get_int(lines0, 2, "c="), ebc(1, ni, 1, nj, 1.0), more="plain B bitcount covers the h-point domain")
  call collect_error(error, err)
  call check_stats(err, lines0, 1, mean, vmin, vmax, "plain B statistics ignore the west/south vertices")
  call collect_error(error, err)
  call check(err, total_lines(nl), 2, more="B-point plain is two lines")
  call collect_error(error, err)

  u = open_log()
  call Bchksum(a, "B", HI, logunit=u, symmetric=.true.)
  call read_log(u, lines, nl)
  call check(err, get_int(lines, 2, "c="), ebc(1, ni, 1, nj, 1.0), more="symmetric: unshifted checksum")
  call collect_error(error, err)
  call check(err, get_int(lines, 2, "sw="), ebc(0, ni-1, 0, nj-1, 1.0) - bits(fval(0, 0, 0)) + bits(1000.0), &
             more="symmetric: sw covers vertices shifted by one")
  call collect_error(error, err)
  call check(err, get_int(lines, 2, "se="), ebc(1, ni, 0, nj-1, 1.0), more="symmetric: se")
  call collect_error(error, err)
  call check(err, get_int(lines, 2, "nw="), ebc(0, ni-1, 1, nj, 1.0), more="symmetric: nw")
  call collect_error(error, err)
  call check(err, get_int(lines, 2, "ne="), ebc(1, ni, 1, nj, 1.0), more="symmetric: ne")
  call collect_error(error, err)
  call check_real(err, get_real(lines, 1, "max="), 1000.0, more="symmetric statistics include the SW vertex", thr=0.0)
  call collect_error(error, err)
  call check_real(err, get_real(lines, 1, "min="), vmin1, more="symmetric minimum", thr=0.0)
  call collect_error(error, err)
  ! The mean is deliberately over the h-point domain in both cases.
  call check_real(err, get_real(lines, 1, " mean="), mean, more="symmetric mean uses the h-point domain", thr=stat_tol)
  call collect_error(error, err)

  ! qchksum is an alias of Bchksum
  u = open_log()
  call qchksum(a, "B", HI, logunit=u)
  call read_log(u, lines, nl)
  call check(err, same_lines(lines, lines0, 2), more="qchksum is the same as Bchksum")
  call collect_error(error, err)
end subroutine test_B_symmetric

!> Set the value at a global index of a staggered array, on the PE that holds it.
subroutine set_global(a, ig, jg, v, ilb, jlb)
  real, intent(inout) :: a(:,:) !< The array to modify [A]
  integer, intent(in) :: ig !< Global i-index [nondim]
  integer, intent(in) :: jg !< Global j-index [nondim]
  real, intent(in) :: v !< The new value [A]
  integer, intent(in) :: ilb !< Local i-index of the first column of a [nondim]
  integer, intent(in) :: jlb !< Local j-index of the first row of a [nondim]
  integer :: i, j

  ! Set the point on every PE for which it is in the symmetric computational domain.  A vertex shared by
  ! two PEs is set on both, which is consistent.
  i = ig - HI%idg_offset ; j = jg - HI%jdg_offset
  if ((i >= HI%isc-1) .and. (i <= HI%iec) .and. (j >= HI%jsc-1) .and. (j <= HI%jec)) a(i-ilb+1, j-jlb+1) = v
end subroutine set_global

!> U-point arrays.
subroutine test_u_symmetric(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real :: a(HI%IsdB:HI%IedB, HI%jsd:HI%jed) ! The test field at u-points [A]
  character(len=line_len) :: lines(max_lines)
  integer :: u, nl, ni, nj, bc
  real :: mean, vmin, vmax

  ni = n_global(1) ; nj = n_global(2)
  call fill2(a, 0, HI%IsdB, HI%jsd)
  call set_global(a, 0, 3, 1000.0, HI%IsdB, HI%jsd) ! The western boundary u-point of row 3
  call expected(1, ni, 1, nj, 1.0, bc, mean, vmin, vmax)

  u = open_log()
  call uchksum(a, "u", HI, logunit=u)
  call read_log(u, lines, nl)
  call check(err, get_int(lines, 2, "c="), ebc(1, ni, 1, nj, 1.0), more="plain u bitcount")
  call collect_error(error, err)
  call check_stats(err, lines, 1, mean, vmin, vmax, "plain u statistics ignore the western boundary")
  call collect_error(error, err)

  u = open_log()
  call uchksum(a, "u", HI, logunit=u, symmetric=.true.)
  call read_log(u, lines, nl)
  call check(err, get_int(lines, 2, "c="), ebc(1, ni, 1, nj, 1.0), more="symmetric u: unshifted checksum")
  call collect_error(error, err)
  call check(err, get_int(lines, 2, "W="), ebc(0, ni-1, 1, nj, 1.0) - bits(fval(0, 3, 0)) + bits(1000.0), &
             more="symmetric u: west-shifted checksum includes the boundary point")
  call collect_error(error, err)
  call check_real(err, get_real(lines, 1, "max="), 1000.0, more="symmetric u statistics include the boundary", thr=0.0)
  call collect_error(error, err)
end subroutine test_u_symmetric

!> V-point arrays.
subroutine test_v_symmetric(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real :: a(HI%isd:HI%ied, HI%JsdB:HI%JedB) ! The test field at v-points [A]
  character(len=line_len) :: lines(max_lines)
  integer :: u, nl, ni, nj, bc
  real :: mean, vmin, vmax

  ni = n_global(1) ; nj = n_global(2)
  call fill2(a, 0, HI%isd, HI%JsdB)
  call set_global(a, 3, 0, 1000.0, HI%isd, HI%JsdB) ! The southern boundary v-point of column 3
  call expected(1, ni, 1, nj, 1.0, bc, mean, vmin, vmax)

  u = open_log()
  call vchksum(a, "v", HI, logunit=u)
  call read_log(u, lines, nl)
  call check(err, get_int(lines, 2, "c="), ebc(1, ni, 1, nj, 1.0), more="plain v bitcount")
  call collect_error(error, err)
  call check_stats(err, lines, 1, mean, vmin, vmax, "plain v statistics ignore the southern boundary")
  call collect_error(error, err)

  u = open_log()
  call vchksum(a, "v", HI, logunit=u, symmetric=.true.)
  call read_log(u, lines, nl)
  call check(err, get_int(lines, 2, "c="), ebc(1, ni, 1, nj, 1.0), more="symmetric v: unshifted checksum")
  call collect_error(error, err)
  call check(err, get_int(lines, 2, "S="), ebc(1, ni, 0, nj-1, 1.0) - bits(fval(3, 0, 0)) + bits(1000.0), &
             more="symmetric v: south-shifted checksum includes the boundary point")
  call collect_error(error, err)
  call check_real(err, get_real(lines, 1, "max="), 1000.0, more="symmetric v statistics include the boundary", thr=0.0)
  call collect_error(error, err)
end subroutine test_v_symmetric

!> The shifted checksums of staggered arrays with haloshift > 0 and symmetric (which also turns on the
!! symmetric statistics for B arrays whenever haloshift > 0).
subroutine test_staggered_haloshift(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real :: q(HI%IsdB:HI%IedB, HI%JsdB:HI%JedB) ! The test field at q-points [A]
  real :: au(HI%IsdB:HI%IedB, HI%jsd:HI%jed) ! The test field at u-points [A]
  real :: av(HI%isd:HI%ied, HI%JsdB:HI%JedB) ! The test field at v-points [A]
  character(len=line_len) :: lines(max_lines)
  integer :: u, nl, ni, nj

  ni = n_global(1) ; nj = n_global(2)
  call fill2(q, 0, HI%IsdB, HI%JsdB)
  call fill2(au, 0, HI%IsdB, HI%jsd)
  call fill2(av, 0, HI%isd, HI%JsdB)

  ! Symmetric, haloshift 1: the shifts to the south and west are one point larger
  u = open_log()
  call Bchksum(q, "B", HI, logunit=u, haloshift=1, symmetric=.true.)
  call read_log(u, lines, nl)
  call check(err, get_int(lines, 2, "sw="), ebc(-1, ni-2, -1, nj-2, 1.0), more="B sym h=1 sw")
  call collect_error(error, err)
  call check(err, get_int(lines, 2, "se="), ebc(2, ni+1, -1, nj-2, 1.0), more="B sym h=1 se")
  call collect_error(error, err)
  call check(err, get_int(lines, 2, "nw="), ebc(-1, ni-2, 2, nj+1, 1.0), more="B sym h=1 nw")
  call collect_error(error, err)
  call check(err, get_int(lines, 2, "ne="), ebc(2, ni+1, 2, nj+1, 1.0), more="B sym h=1 ne")
  call collect_error(error, err)

  ! Not symmetric: the shifts are the same distance in all directions
  u = open_log()
  call Bchksum(q, "B", HI, logunit=u, haloshift=1)
  call read_log(u, lines, nl)
  call check(err, get_int(lines, 2, "sw="), ebc(0, ni-1, 0, nj-1, 1.0), more="B nonsym h=1 sw")
  call collect_error(error, err)

  u = open_log()
  call uchksum(au, "u", HI, logunit=u, haloshift=1, symmetric=.true.)
  call read_log(u, lines, nl)
  call check(err, get_int(lines, 2, "sw="), ebc(-1, ni-2, 0, nj-1, 1.0), more="u sym h=1 sw")
  call collect_error(error, err)
  call check(err, get_int(lines, 2, "nw="), ebc(-1, ni-2, 2, nj+1, 1.0), more="u sym h=1 nw")
  call collect_error(error, err)
  call check(err, get_int(lines, 2, "se="), ebc(2, ni+1, 0, nj-1, 1.0), more="u sym h=1 se")
  call collect_error(error, err)

  u = open_log()
  call vchksum(av, "v", HI, logunit=u, haloshift=1, symmetric=.true.)
  call read_log(u, lines, nl)
  call check(err, get_int(lines, 2, "sw="), ebc(0, ni-1, -1, nj-2, 1.0), more="v sym h=1 sw")
  call collect_error(error, err)
  call check(err, get_int(lines, 2, "se="), ebc(2, ni+1, -1, nj-2, 1.0), more="v sym h=1 se")
  call collect_error(error, err)
  call check(err, get_int(lines, 2, "nw="), ebc(0, ni-1, 2, nj+1, 1.0), more="v sym h=1 nw")
  call collect_error(error, err)
end subroutine test_staggered_haloshift

!> The pair routines write the same lines as the individual routines, with the messages prefixed.
subroutine test_pairs(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real :: a(HI%isd:HI%ied, HI%jsd:HI%jed), b(HI%isd:HI%ied, HI%jsd:HI%jed) ! Test fields at h-points [A]
  real :: a3(HI%isd:HI%ied, HI%jsd:HI%jed, nk), b3(HI%isd:HI%ied, HI%jsd:HI%jed, nk) ! 3-d h-point fields [A]
  real :: q1(HI%IsdB:HI%IedB, HI%JsdB:HI%JedB), q2(HI%IsdB:HI%IedB, HI%JsdB:HI%JedB) ! Test fields at q-points [A]
  real :: au(HI%IsdB:HI%IedB, HI%jsd:HI%jed) ! The test field at u-points [A]
  real :: av(HI%isd:HI%ied, HI%JsdB:HI%JedB) ! The test field at v-points [A]
  character(len=line_len) :: pair(max_lines), x(max_lines), y(max_lines), tmp(max_lines)
  integer :: u, nl, k

  call fill2(a, 1, HI%isd, HI%jsd) ; call fill2(b, 2, HI%isd, HI%jsd)
  do k=1,nk
    call fill2(a3(:,:,k), k, HI%isd, HI%jsd) ; call fill2(b3(:,:,k), k+3, HI%isd, HI%jsd)
  enddo
  call fill2(q1, 1, HI%IsdB, HI%JsdB) ; call fill2(q2, 2, HI%IsdB, HI%JsdB)
  call fill2(au, 1, HI%IsdB, HI%jsd) ; call fill2(av, 2, HI%isd, HI%JsdB)

  u = open_log() ; call hchksum_pair("p", a, b, HI, logunit=u, haloshift=1) ; call read_log(u, pair, nl)
  u = open_log() ; call hchksum(a, "x p", HI, logunit=u, haloshift=1) ; call read_log(u, x, nl)
  u = open_log() ; call hchksum(b, "y p", HI, logunit=u, haloshift=1) ; call read_log(u, y, nl)
  call join_lines(x, y, tmp)
  call check(err, same_lines(pair, tmp, 4), more="hchksum_pair 2-d is the x and y checksums")
  call collect_error(error, err)

  u = open_log() ; call hchksum_pair("p", a3, b3, HI, logunit=u, scale=2.0) ; call read_log(u, pair, nl)
  u = open_log() ; call hchksum(a3, "x p", HI, logunit=u, scale=2.0) ; call read_log(u, x, nl)
  u = open_log() ; call hchksum(b3, "y p", HI, logunit=u, scale=2.0) ; call read_log(u, y, nl)
  call join_lines(x, y, tmp)
  call check(err, same_lines(pair, tmp, 4), more="hchksum_pair 3-d is the x and y checksums")
  call collect_error(error, err)

  u = open_log() ; call Bchksum_pair("p", q1, q2, HI, logunit=u, symmetric=.true.) ; call read_log(u, pair, nl)
  u = open_log() ; call Bchksum(q1, "x p", HI, logunit=u, symmetric=.true.) ; call read_log(u, x, nl)
  u = open_log() ; call Bchksum(q2, "y p", HI, logunit=u, symmetric=.true.) ; call read_log(u, y, nl)
  call join_lines(x, y, tmp)
  call check(err, same_lines(pair, tmp, 4), more="Bchksum_pair is the x and y checksums")
  call collect_error(error, err)

  u = open_log() ; call uvchksum("p", au, av, HI, logunit=u, symmetric=.true.) ; call read_log(u, pair, nl)
  u = open_log() ; call uchksum(au, "u p", HI, logunit=u, symmetric=.true.) ; call read_log(u, x, nl)
  u = open_log() ; call vchksum(av, "v p", HI, logunit=u, symmetric=.true.) ; call read_log(u, y, nl)
  call join_lines(x, y, tmp)
  call check(err, same_lines(pair, tmp, 4), more="uvchksum is the u and v checksums")
  call collect_error(error, err)
end subroutine test_pairs

!> Concatenate the first two lines of x and the first two lines of y into tmp.
subroutine join_lines(x, y, tmp)
  character(len=line_len), intent(in) :: x(max_lines) !< Lines of the first output
  character(len=line_len), intent(in) :: y(max_lines) !< Lines of the second output
  character(len=line_len), intent(out) :: tmp(max_lines) !< The lines of x followed by those of y
  tmp(:) = ""
  tmp(1:2) = x(1:2)
  tmp(3:4) = y(1:2)
end subroutine join_lines

!> Checksums of a field passed with HI%turns /= 0 are computed on the field rotated back, so are the same
!! as the checksums of the unrotated field.
subroutine test_rotated(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(hor_index_type) :: HIr ! Horizontal indices of the rotated array
  real :: a(HI%isd:HI%ied, HI%jsd:HI%jed) ! The test field [A]
  real :: q(HI%IsdB:HI%IedB, HI%JsdB:HI%JedB) ! The test field at q-points [A]
  real, allocatable :: ar(:,:), qr(:,:) ! The rotated fields [A]
  character(len=line_len) :: lines(max_lines), lines2(max_lines)
  integer :: u, nl, turns

  call fill2(a, 0, HI%isd, HI%jsd)
  call fill2(q, 0, HI%IsdB, HI%JsdB)
  u = open_log() ; call hchksum(a, "h", HI, logunit=u, haloshift=1) ; call read_log(u, lines, nl)

  do turns=1,3
    call rotate_hor_index(HI, turns, HIr)
    allocate(ar(HIr%isd:HIr%ied, HIr%jsd:HIr%jed)) ; call rotate_array(a, turns, ar)
    u = open_log() ; call hchksum(ar, "h", HIr, logunit=u, haloshift=1) ; call read_log(u, lines2, nl)
    call check(err, same_lines(lines, lines2, 2), more="h-point checksum of a rotated array")
    call collect_error(error, err)
    deallocate(ar)
  enddo

  u = open_log() ; call Bchksum(q, "B", HI, logunit=u) ; call read_log(u, lines, nl)
  call rotate_hor_index(HI, 1, HIr)
  allocate(qr(HIr%IsdB:HIr%IedB, HIr%JsdB:HIr%JedB)) ; call rotate_array(q, 1, qr)
  u = open_log() ; call Bchksum(qr, "B", HIr, logunit=u) ; call read_log(u, lines2, nl)
  call check(err, same_lines(lines, lines2, 2), more="q-point checksum of a rotated array")
  call collect_error(error, err)
  deallocate(qr)
end subroutine test_rotated

!> The legacy chksum routines report a global sum and the total bitcount of whole local arrays.
subroutine test_legacy_chksum(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real :: a2(3,2), a3(3,2,2), a1(3) ! Local arrays of ones, a 3 element column [A]
  character(len=line_len) :: lines(max_lines)
  integer :: u, nl, npe
  real :: tot

  npe = num_PEs()
  a2(:,:) = 1.0 ; a3(:,:,:) = 1.0
  u = open_log() ; call chksum(a2, "two", logunit=u) ; call read_log(u, lines, nl)
  call check(err, total_lines(nl), 1, more="chksum2d writes one line in total")
  call collect_error(error, err)
  tot = 0.0 ; if (is_root_pe()) read(lines(1)(52:76), '(es25.16)') tot
  call sum_across_PEs(tot)
  call check_real(err, tot, 6.0*real(npe), more="chksum2d sums over all PEs", thr=1.0e-12)
  call collect_error(error, err)
  tot = 0.0 ; if (is_root_pe()) read(lines(1)(78:89), '(f12.0)') tot
  call sum_across_PEs(tot)
  call check_real(err, tot, 60.0*real(npe), more="chksum2d bitcount: 6 ones of 10 bits on each PE", thr=0.0)
  call collect_error(error, err)

  u = open_log() ; call chksum(a3, "three", logunit=u) ; call read_log(u, lines, nl)
  tot = 0.0 ; if (is_root_pe()) read(lines(1)(52:76), '(es25.16)') tot
  call sum_across_PEs(tot)
  call check_real(err, tot, 12.0*real(npe), more="chksum3d sums over all PEs", thr=1.0e-12)
  call collect_error(error, err)
  tot = 0.0 ; if (is_root_pe()) read(lines(1)(78:89), '(f12.0)') tot
  call sum_across_PEs(tot)
  call check_real(err, tot, 120.0*real(npe), more="chksum3d bitcount", thr=0.0)
  call collect_error(error, err)

  a1 = (/ 1.0, 2.0, 3.0 /)
  u = open_log() ; call chksum(a1, "one", logunit=u) ; call read_log(u, lines, nl)
  tot = 0.0 ; if (is_root_pe()) read(lines(1)(52:76), '(es25.16)') tot
  call sum_across_PEs(tot)
  call check_real(err, tot, 6.0, more="chksum1d reports the root sum with compare_PEs", thr=1.0e-12)
  call collect_error(error, err)
  tot = 0.0 ; if (is_root_pe()) read(lines(1)(78:89), '(f12.0)') tot
  call sum_across_PEs(tot)
  call check_real(err, tot, 13.0, more="chksum1d reports the root bitcount with compare_PEs: 10+1+2", thr=0.0)
  call collect_error(error, err)
  call check(err, total_lines(nl), 1, more="chksum1d of identical arrays is a single line")
  call collect_error(error, err)

  u = open_log() ; call chksum(a1, "one", compare_PEs=.false., logunit=u) ; call read_log(u, lines, nl)
  tot = 0.0 ; if (is_root_pe()) read(lines(1)(52:76), '(es25.16)') tot
  call sum_across_PEs(tot)
  call check_real(err, tot, 6.0*real(npe), more="chksum1d sums over PEs without compare_PEs", thr=1.0e-12)
  call collect_error(error, err)
  tot = 0.0 ; if (is_root_pe()) read(lines(1)(78:89), '(f12.0)') tot
  call sum_across_PEs(tot)
  call check_real(err, tot, 13.0*real(npe), more="chksum1d bitcount without compare_PEs", thr=0.0)
  call collect_error(error, err)

  ! start_i and end_i restrict the range
  u = open_log()
  call chksum(a1, "one", start_i=2, end_i=3, compare_PEs=.false., logunit=u)
  call read_log(u, lines, nl)
  tot = 0.0 ; if (is_root_pe()) read(lines(1)(52:76), '(es25.16)') tot
  call sum_across_PEs(tot)
  call check_real(err, tot, 5.0*real(npe), more="chksum1d with start_i=2, end_i=3", thr=1.0e-12)
  call collect_error(error, err)
end subroutine test_legacy_chksum

!> chksum1d reports when the arrays differ across PEs.
subroutine test_chksum1d_compare(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real :: a1(1) ! A single element that differs between PEs [A]
  character(len=line_len) :: lines(max_lines)
  integer :: u, nl, bad, nexpect

  a1(1) = 1.0 ; if (.not.is_root_pe()) a1(1) = 2.0
  u = open_log() ; call chksum(a1, "pe", logunit=u) ; call read_log(u, lines, nl)
  ! With n PEs the root writes one line for the bitcounts, one for each of the n-1 differing sums, and the result.
  nexpect = 1
  if (num_PEs() > 1) nexpect = 2 + (num_PEs() - 1)
  call check(err, total_lines(nl), nexpect, more="number of lines written by chksum1d when PEs differ")
  call collect_error(error, err)
  bad = 0
  if (is_root_pe() .and. (num_PEs() > 1)) then
    if (index(lines(1), "bitcounts do not match across PEs") == 0) bad = 1
  endif
  call sum_across_PEs(bad)
  call check(err, bad, 0, more="first line reports the bitcount mismatch")
  call collect_error(error, err)
end subroutine test_chksum1d_compare

!> is_NaN detects NaNs in scalars and arrays, including on other PEs.
subroutine test_is_NaN(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real :: x1(5), x2(3,4), x3(3,4,2) ! Arrays for testing [A]
  real :: nanv ! A NaN [A]

  nanv = nan_value()
  call check(err, is_NaN(nanv), .true., more="scalar NaN")
  call collect_error(error, err)
  call check(err, is_NaN(1.0), .false., more="scalar 1")
  call collect_error(error, err)
  call check(err, is_NaN(0.0), .false., more="scalar 0")
  call collect_error(error, err)
  call check(err, is_NaN(-huge(1.0)), .false., more="scalar -huge")
  call collect_error(error, err)
  call check(err, is_NaN(tiny(1.0)/4.0), .false., more="scalar subnormal")
  call collect_error(error, err)

  x1(:) = 1.0 ; x2(:,:) = 1.0 ; x3(:,:,:) = 1.0
  call check(err, is_NaN(x1), .false., more="1-d array without NaN")
  call collect_error(error, err)
  call check(err, is_NaN(x2), .false., more="2-d array without NaN")
  call collect_error(error, err)
  call check(err, is_NaN(x3), .false., more="3-d array without NaN")
  call collect_error(error, err)

  ! A NaN on the root PE only is found on every PE, except with skip_mpp
  if (is_root_pe()) then ; x1(3) = nanv ; x2(2,3) = nanv ; x3(3,4,2) = nanv ; endif
  call check(err, is_NaN(x1), .true., more="1-d array with NaN on the root PE")
  call collect_error(error, err)
  call check(err, is_NaN(x2), .true., more="2-d array with NaN on the root PE")
  call collect_error(error, err)
  call check(err, is_NaN(x3), .true., more="3-d array with NaN on the root PE")
  call collect_error(error, err)
  call check(err, is_NaN(x1, skip_mpp=.true.), is_root_pe(), more="skip_mpp only checks the local PE")
  call collect_error(error, err)
end subroutine test_is_NaN

!> A NaN in a halo is not an error when only the computational domain is checksummed.
subroutine test_nan_in_halo(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real :: a(HI%isd:HI%ied, HI%jsd:HI%jed) ! The test field [A]
  character(len=line_len) :: lines(max_lines)
  integer :: u, nl

  call fill2(a, 0, HI%isd, HI%jsd)
  a(HI%isd, HI%jsd) = nan_value()
  u = open_log() ; call hchksum(a, "h", HI, logunit=u) ; call read_log(u, lines, nl)
  call check(err, get_int(lines, 2, "c="), ebc(1, n_global(1), 1, n_global(2), 1.0), &
             more="bitcount with a NaN in the halo")
  call collect_error(error, err)
end subroutine test_nan_in_halo

!> The field checksum used to verify files: deterministic, sensitive to values, unscaling and rotation.
subroutine test_field_checksum(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real :: a(4,4), b(4,4), c(4,4), s(4,4) ! Test arrays [A]
  real :: a3(4,4,2), a1(6) ! A 3-d array and a 1-d array [A]
  real, allocatable :: r(:,:) ! A rotated array [A]
  integer(kind=int64) :: ck
  integer :: i, j

  do j=1,4 ; do i=1,4
    a(i,j) = fval(i, j, 0) + 4.0
  enddo ; enddo
  a3(:,:,1) = a ; a3(:,:,2) = 2.0 * a
  a1 = (/ 1.0, 2.0, 3.0, 4.0, 5.0, 6.0 /)

  ck = field_checksum(a)
  call check(err, field_checksum(a) == ck, .true., more="field checksum is deterministic")
  call collect_error(error, err)

  b = a ; b(2,3) = b(2,3) + 1.0
  call check(err, field_checksum(b) /= ck, .true., more="changing one value changes the field checksum")
  call collect_error(error, err)

  c = 3.0 * a
  call check(err, field_checksum(a, unscale=3.0) == field_checksum(c), .true., more="unscale equals pre-multiplying")
  call collect_error(error, err)
  call check(err, field_checksum(a, unscale=1.0) == ck, .true., more="unscale=1 is the identity")
  call collect_error(error, err)

  call check(err, field_checksum(a, turns=4) == ck, .true., more="four quarter turns is the identity")
  call collect_error(error, err)
  call check(err, field_checksum(a, turns=0) == ck, .true., more="zero turns is the identity")
  call collect_error(error, err)

  ! Rotating the array by turns and then checksumming the result with the opposite turns gives the original value
  allocate(r(4,4)) ; call rotate_array(a, 1, r)
  call check(err, field_checksum(r, turns=-1) == ck, .true., more="turns=-1 undoes one quarter turn")
  call collect_error(error, err)
  call check(err, field_checksum(a, turns=1) == field_checksum(r), .true., more="turns=1 checksums the rotated array")
  call collect_error(error, err)
  deallocate(r)

  ! Dimensions: 3-d, 1-d and 0-d forms agree with themselves
  call check(err, field_checksum(a3) == field_checksum(a3), .true., more="3-d deterministic")
  call collect_error(error, err)
  call check(err, field_checksum(a1) /= field_checksum(a1 + 1.0), .true., more="1-d checksum depends on the values")
  call collect_error(error, err)
  call check(err, field_checksum(a1(3)) == field_checksum(a1(3)), .true., more="0-d deterministic")
  call collect_error(error, err)
  s = 0.0
  call check(err, field_checksum(s) /= ck, .true., more="zero array has a different checksum")
  call collect_error(error, err)
end subroutine test_field_checksum

end module MOM_checksums_tests
