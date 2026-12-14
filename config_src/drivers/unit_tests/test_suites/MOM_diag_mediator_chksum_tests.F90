! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the diagnostics mediator when the diagnostics are written as checksums, with the diagnostic axes labelled by
!! the indices of the grid, using the model that is built for the tests of the diagnostic remapping.
!!
!! With DIAG_AS_CHKSUM the diagnostics are not sent to the diagnostics manager but their checksums are written to a text
!! file, one line for each post of each variant of a diagnostic.  The tests post fields of every dimension and every
!! staggering and check the lines of the file: the same data gives the same checksum, different data gives another
!! one, and there are lines for the full resolution and the downsampled versions of each diagnostic.
module MOM_diag_mediator_chksum_tests

use MOM_diag_mediator, only : register_diag_field, register_scalar_field, register_static_field, post_data
use MOM_diag_mediator, only : post_data_1d_k, enable_averaging, disable_averaging, diag_mediator_end
use MOM_diag_mediator, only : diag_mediator_close_registration
use MOM_diag_mediator_remap_tests, only : build_model, G_r, GV_r, diag_r
use MOM_testdrive_utils, only : check, check_real, remove_file
use MOM_time_manager, only : set_time, time_type
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

contains

!> Collect the tests of the checksum diagnostics
subroutine collect_tests(testsuite)
  type(unittest_type), allocatable, intent(out) :: testsuite(:) !< The tests

  testsuite = [ &
      new_unittest("diagnostics as checksums", test_chksums) &
      ]
end subroutine collect_tests

!> Find the checksums or the means that are written for a diagnostic.  Each post gives a line of the mean, minimum and
!! maximum, then a line with the checksum "c=", and both end with the name of the diagnostic and the time.
subroutine find_values(lines, n, key, chk, means)
  character(len=200), intent(in) :: lines(:) !< The lines of the file
  integer,            intent(in) :: n !< The number of lines
  character(len=*),   intent(in) :: key !< The name of the diagnostic and the end of its name, with a space
  integer, allocatable, intent(out) :: chk(:) !< The checksums of the posts [nondim]
  real, allocatable,    intent(out) :: means(:) !< The means of the posts [a]
  integer :: m, ip, ios, c
  real :: v_real ! A mean from the file [a]

  allocate(chk(0), means(0))
  do m=1,n
    if (index(lines(m), key) == 0) cycle
    ip = index(lines(m), "c=")
    if (ip > 0) then
      read(lines(m)(ip+2:), *, iostat=ios) c
      if (ios == 0) chk = [chk, c]
    endif
    ip = index(lines(m), "mean=")
    if (ip > 0) then
      read(lines(m)(ip+5:), *, iostat=ios) v_real
      if (ios == 0) means = [means, v_real]
    endif
  enddo
end subroutine find_values

!> Post diagnostics on all kinds of axes as checksums and check the lines that are written.
subroutine test_chksums(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  integer :: id(13) ! The ids of the diagnostics
  integer :: id_many(110) ! The ids of many scalar diagnostics, more than the number that the diagnostics hold at first
  character(len=20) :: name ! The name of a diagnostic
  real, allocatable :: f3(:,:,:), fu3(:,:,:), fv3(:,:,:), fq3(:,:,:) ! Fields in layers [H ~> m or kg m-2]
  real, allocatable :: f2(:,:), fu2(:,:), fv2(:,:), fq2(:,:) ! Fields without layers [H ~> m or kg m-2]
  real :: f1(5) ! A profile [H ~> m or kg m-2]
  character(len=200), allocatable :: lines(:)
  integer :: i, j, k, n, u, ios
  type(time_type) :: t_post

  call remove_file("chksum_diag") ! The file that the diagnostics write the checksums to
  call build_model()
  t_post = set_time(86400)
  allocate(f3(G_r%isd:G_r%ied, G_r%jsd:G_r%jed, GV_r%ke), f2(G_r%isd:G_r%ied, G_r%jsd:G_r%jed))
  allocate(fu3(G_r%IsdB:G_r%IedB, G_r%jsd:G_r%jed, GV_r%ke), fu2(G_r%IsdB:G_r%IedB, G_r%jsd:G_r%jed))
  allocate(fv3(G_r%isd:G_r%ied, G_r%JsdB:G_r%JedB, GV_r%ke), fv2(G_r%isd:G_r%ied, G_r%JsdB:G_r%JedB))
  allocate(fq3(G_r%IsdB:G_r%IedB, G_r%JsdB:G_r%JedB, GV_r%ke), fq2(G_r%IsdB:G_r%IedB, G_r%JsdB:G_r%JedB))
  do k=1,GV_r%ke ; do j=G_r%jsd,G_r%jed ; do i=G_r%isd,G_r%ied
    f3(i,j,k) = 100.0*real(k) + 10.0*real(j) + real(i)
  enddo ; enddo ; enddo
  f2(:,:) = f3(:,:,1)
  do k=1,GV_r%ke
    do j=G_r%jsd,G_r%jed ; do i=G_r%IsdB,G_r%IedB
      fu3(i,j,k) = 100.0*real(k) + 10.0*real(j) + real(i)
    enddo ; enddo
    do j=G_r%JsdB,G_r%JedB ; do i=G_r%isd,G_r%ied
      fv3(i,j,k) = 100.0*real(k) + 10.0*real(j) + real(i)
    enddo ; enddo
    do j=G_r%JsdB,G_r%JedB ; do i=G_r%IsdB,G_r%IedB
      fq3(i,j,k) = 100.0*real(k) + 10.0*real(j) + real(i)
    enddo ; enddo
  enddo
  fu2(:,:) = fu3(:,:,1) ; fv2(:,:) = fv3(:,:,1) ; fq2(:,:) = fq3(:,:,1)
  f1(:) = [(real(k), k=1,5)]

  id(1) = register_scalar_field('ocean_model', 'cs_scalar', set_time(0), diag_r, 'A scalar', 'm')
  id(2) = register_diag_field('ocean_model', 'cs_TL', diag_r%axesTL, set_time(0), 'Layers at tracer points', 'm')
  id(3) = register_diag_field('ocean_model', 'cs_CuL', diag_r%axesCuL, set_time(0), 'Layers at u points', 'm')
  id(4) = register_diag_field('ocean_model', 'cs_CvL', diag_r%axesCvL, set_time(0), 'Layers at v points', 'm')
  id(5) = register_diag_field('ocean_model', 'cs_BL', diag_r%axesBL, set_time(0), 'Layers at q points', 'm')
  id(6) = register_diag_field('ocean_model', 'cs_T1', diag_r%axesT1, set_time(0), 'Tracer points', 'm')
  id(7) = register_diag_field('ocean_model', 'cs_Cu1', diag_r%axesCu1, set_time(0), 'u points', 'm')
  id(8) = register_diag_field('ocean_model', 'cs_Cv1', diag_r%axesCv1, set_time(0), 'v points', 'm')
  id(9) = register_diag_field('ocean_model', 'cs_B1', diag_r%axesB1, set_time(0), 'q points', 'm')
  id(10) = register_diag_field('ocean_model', 'cs_ZL', diag_r%axesZL, set_time(0), 'A profile of layers', 'm')
  id(11) = register_static_field('ocean_model', 'cs_static', diag_r%axesT1, 'A static field', 'm')
  do k=1,size(id_many)
    write(name, '("cs_many_",i0)') k
    id_many(k) = register_scalar_field('ocean_model', trim(name), set_time(0), diag_r, 'One of many scalars', 'm')
  enddo
  call diag_mediator_close_registration(diag_r)
  call check(error, all(id_many(2:) > id_many(:size(id_many)-1)) .and. (id_many(1) > 0), .true., &
             more="more diagnostics than the first allocation are registered with increasing ids")
  call check(error, all(id(1:11) > 0), .true., more="every diagnostic that is registered has a positive id")

  call post_data(id(11), f2, diag_r, is_static=.true.)
  call enable_averaging(86400.0, t_post, diag_r)
  call post_data(id(1), 4.5, diag_r)
  call post_data(id_many(110), 7.25, diag_r)
  call post_data(id(2), f3, diag_r) ; call post_data(id(2), f3, diag_r) ; call post_data(id(2), 2.0*f3, diag_r)
  call post_data(id(3), fu3, diag_r) ; call post_data(id(4), fv3, diag_r) ; call post_data(id(5), fq3, diag_r)
  call post_data(id(6), f2, diag_r) ; call post_data(id(6), f2, diag_r) ; call post_data(id(6), 3.0*f2, diag_r)
  call post_data(id(7), fu2, diag_r) ; call post_data(id(8), fv2, diag_r) ; call post_data(id(9), fq2, diag_r)
  call post_data_1d_k(id(10), f1, diag_r)
  call disable_averaging(diag_r)
  call diag_mediator_end(t_post, diag_r, end_diag_manager=.true.)

  allocate(lines(500)) ; n = 0
  open(newunit=u, file="chksum_diag", status='old', action='read', iostat=ios)
  call check(error, ios, 0, more="the file of checksums can be opened")
  if (ios == 0) then
    do
      read(u, '(a)', iostat=ios) lines(n+1)
      if (ios /= 0) exit
      n = n + 1
    enddo
    close(u)
  endif
  call check(error, n > 20, .true., more="the file of checksums has lines for the posts")

  ! Fields posted on the native grid: the first two posts are the same and the third is twice the field
  call check_posts("ocean_model-cs_TL ", [349.5, 349.5, 699.0], "tracer layers")
  call check_posts("ocean_model-cs_T1 ", [149.5, 149.5, 448.5], "tracer points")
  call check_posts("ocean_model-cs_TL_xyave ", [349.5, 349.5, 699.0], "area mean of tracer layers")
  ! The same fields on the other diagnostic coordinates, where the means are weighted by the layers of the new grids
  call check_posts("ocean_model_z-cs_TL ", [0.0, 0.0, 0.0], "z* layers", means=.false.)
  call check_posts("ocean_model_sigma-cs_TL ", [0.0, 0.0, 0.0], "sigma layers", means=.false.)
  call check_posts("ocean_model_zu-cs_TL ", [0.0, 0.0, 0.0], "unused coordinate layers", means=.false.)
  call check_one("ocean_model-cs_scalar ", 4.5, "scalar")
  call check_one("ocean_model-cs_many_110 ", 7.25, "the last of many scalars")
  call check_one("ocean_model-cs_static ", 149.5, "static field")
  call check_one("ocean_model-cs_ZL ", 3.0, "profile")
  call check_one("ocean_model-cs_Cu1 ", 0.0, "u points", means=.false.)
  call check_one("ocean_model-cs_Cv1 ", 0.0, "v points", means=.false.)
  call check_one("ocean_model-cs_B1 ", 149.5, "q points")
  call check_one("ocean_model-cs_CuL ", 0.0, "u layers", means=.false.)
  call check_one("ocean_model-cs_CvL ", 0.0, "v layers", means=.false.)
  call check_one("ocean_model-cs_BL ", 349.5, "q layers")
  call remove_file("chksum_diag")

contains

  !> Check the three posts of a diagnostic: the first two have the same checksum and the third another one
  subroutine check_posts(key, expect_means, label, means)
    character(len=*), intent(in) :: key !< The name of the diagnostic, with its end
    real,             intent(in) :: expect_means(3) !< The means of the three posts [a]
    character(len=*), intent(in) :: label !< A label for the checks
    logical, optional, intent(in) :: means !< If false, the means are not checked
    integer, allocatable :: chk(:)
    real, allocatable :: mn(:)
    logical :: do_means

    do_means = .true. ; if (present(means)) do_means = means
    call find_values(lines, n, key, chk, mn)
    call check(error, size(chk), 3, more="number of checksums of the posts of "//label)
    if (size(chk) == 3) then
      call check(error, chk(1) == chk(2), .true., more="the same data has the same checksum: "//label)
      call check(error, chk(3) /= chk(1), .true., more="different data has a different checksum: "//label)
    endif
    if (do_means .and. (size(mn) == 3)) then
      call check(error, count(abs(mn - expect_means) > 1.0e-9*maxval(abs(expect_means))), 0, &
                 more="means that are written for "//label)
    endif
  end subroutine check_posts

  !> Check the one post of a diagnostic, with its mean
  subroutine check_one(key, expect_mean, label, means)
    character(len=*), intent(in) :: key !< The name of the diagnostic, with its end
    real,             intent(in) :: expect_mean !< The mean of the post [a]
    character(len=*), intent(in) :: label !< A label for the checks
    logical, optional, intent(in) :: means !< If false, the mean is not checked
    integer, allocatable :: chk(:)
    real, allocatable :: mn(:)
    logical :: do_means

    do_means = .true. ; if (present(means)) do_means = means
    call find_values(lines, n, key, chk, mn)
    call check(error, size(chk), 1, more="number of checksums of the post of "//label)
    if (do_means .and. (size(mn) == 1)) &
      call check_real(error, mn(1), expect_mean, more="mean that is written for "//label, thr=1.0e-9*abs(expect_mean))
  end subroutine check_one

end subroutine test_chksums

end module MOM_diag_mediator_chksum_tests
