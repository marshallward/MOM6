! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the initialization of a neural network from a netCDF file, with its normalization and its self test.
module MOM_ANN_file_tests

use MOM_ANN, only : ANN_CS, ANN_init, ANN_apply_vector_oi, ANN_end
use MOM_testdrive_utils, only : check, check_real, check_real_array
use MOM_io_tests, only : remove_files
use netcdf, only : nf90_create, nf90_def_dim, nf90_def_var, nf90_enddef, nf90_put_var, nf90_close
use netcdf, only : nf90_clobber, nf90_double, nf90_int
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

contains

!> Collect the tests of the neural network files
subroutine collect_tests(testsuite)
  type(unittest_type), allocatable, intent(out) :: testsuite(:) !< The tests

  testsuite = [ &
      new_unittest("neural network read from a file with normalization", test_ann_file), &
      new_unittest("neural network read from a file without normalization", test_ann_file_plain) &
      ]
end subroutine collect_tests

!> Write a file with a network of two inputs, three hidden neurons and one output, with or without the normalization
!! and the test data
subroutine write_ann_file(fn, normalized)
  character(len=*), intent(in) :: fn !< The name of the file
  logical, intent(in) :: normalized !< If true, write the normalization and the test data
  integer :: ncid, d_one, d_i0, d_o0, d_i1, d_o1, d_n, d_l, d_x, d_y
  integer :: v_nl, v_ls, v_im, v_in, v_om, v_on, v_a0, v_b0, v_a1, v_b1, v_xt, v_yt, rc

  rc = nf90_create(fn, nf90_clobber, ncid)
  rc = nf90_def_dim(ncid, "one", 1, d_one)
  rc = nf90_def_dim(ncid, "i0", 2, d_i0) ; rc = nf90_def_dim(ncid, "o0", 3, d_o0)
  rc = nf90_def_dim(ncid, "i1", 3, d_i1) ; rc = nf90_def_dim(ncid, "o1", 1, d_o1)
  rc = nf90_def_dim(ncid, "n2", 2, d_n) ; rc = nf90_def_dim(ncid, "nl", 3, d_l)
  rc = nf90_def_dim(ncid, "nx", 2, d_x) ; rc = nf90_def_dim(ncid, "ny", 1, d_y)
  rc = nf90_def_var(ncid, "num_layers", nf90_int, [d_one], v_nl)
  rc = nf90_def_var(ncid, "layer_sizes", nf90_int, [d_l], v_ls)
  rc = nf90_def_var(ncid, "A0", nf90_double, [d_o0, d_i0], v_a0)
  rc = nf90_def_var(ncid, "b0", nf90_double, [d_o0], v_b0)
  rc = nf90_def_var(ncid, "A1", nf90_double, [d_o1, d_i1], v_a1)
  rc = nf90_def_var(ncid, "b1", nf90_double, [d_o1], v_b1)
  if (normalized) then
    rc = nf90_def_var(ncid, "input_means", nf90_double, [d_n], v_im)
    rc = nf90_def_var(ncid, "input_norms", nf90_double, [d_n], v_in)
    rc = nf90_def_var(ncid, "output_means", nf90_double, [d_o1], v_om)
    rc = nf90_def_var(ncid, "output_norms", nf90_double, [d_o1], v_on)
    rc = nf90_def_var(ncid, "x_test", nf90_double, [d_x], v_xt)
    rc = nf90_def_var(ncid, "y_test", nf90_double, [d_y], v_yt)
  endif
  rc = nf90_enddef(ncid)
  rc = nf90_put_var(ncid, v_nl, [3]) ; rc = nf90_put_var(ncid, v_ls, [2, 3, 1])
  ! The weights A0 are [[1, 0], [0, 1], [1, 1]] of 3 outputs and 2 inputs, and A1 is [[1, -1, 2]]
  rc = nf90_put_var(ncid, v_a0, reshape([1.0, 0.0, 1.0, 0.0, 1.0, 1.0], [3, 2]))
  rc = nf90_put_var(ncid, v_b0, [0.0, -5.0, 0.5])
  rc = nf90_put_var(ncid, v_a1, reshape([1.0, -1.0, 2.0], [1, 3]))
  rc = nf90_put_var(ncid, v_b1, [0.25])
  if (normalized) then
    rc = nf90_put_var(ncid, v_im, [1.0, 2.0]) ; rc = nf90_put_var(ncid, v_in, [2.0, 4.0])
    rc = nf90_put_var(ncid, v_om, [10.0]) ; rc = nf90_put_var(ncid, v_on, [3.0])
    rc = nf90_put_var(ncid, v_xt, [3.0, 6.0]) ; rc = nf90_put_var(ncid, v_yt, [28.75])
  endif
  rc = nf90_close(ncid)
end subroutine write_ann_file

!> A network that is read from a file with the means and norms of the inputs and outputs, which also has test data that
!! the network reproduces
subroutine test_ann_file(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(ANN_CS) :: ann
  real :: y(1) ! The output of the network [a]

  call remove_files([character(len=40) :: "ann_file_norm.nc"])
  call write_ann_file("ann_file_norm.nc", .true.)
  call ANN_init(ann, "ann_file_norm.nc")
  call check(error, ann%parameters, 4 + (2*3 + 3) + (3*1 + 1) + 2, more="the number of parameters of the network")
  ! The inputs (3, 6) are normalized to ((3-1)/2, (6-2)/4) = (1, 1), so that the hidden neurons are
  ! (1, 1-5, 1+1+0.5) = (1, -4, 2.5), which become (1, 0, 2.5) after the rectifier, so that the output is
  ! (1 + 0 + 5 + 0.25) * 3 + 10 = 28.75
  call ANN_apply_vector_oi([3.0, 6.0], y, ann)
  call check_real(error, y(1), 28.75, more="the output of the network that is read from a file", thr=1.0e-12)
  ! An input of (1, 2) is normalized to zero, so that the hidden neurons are (0, -5, 0.5) and the output is
  ! (0 + 0 + 1 + 0.25) * 3 + 10 = 13.75
  call ANN_apply_vector_oi([1.0, 2.0], y, ann)
  call check_real(error, y(1), 13.75, more="the output of the network at the mean of the inputs", thr=1.0e-12)
  ! An input of (3, 2) is normalized to (1, 0), so that the hidden neurons are (1, -5, 1.5), which become (1, 0, 1.5),
  ! so that the output is (1 + 0 + 3 + 0.25) * 3 + 10 = 22.75
  call ANN_apply_vector_oi([3.0, 2.0], y, ann)
  call check_real(error, y(1), 22.75, more="the output with one input at its mean and one a norm above", thr=1.0e-12)
  call ANN_end(ann)
  call remove_files([character(len=40) :: "ann_file_norm.nc"])
end subroutine test_ann_file

!> A network that is read from a file that does not have normalization, so that the defaults are used
subroutine test_ann_file_plain(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(ANN_CS) :: ann
  real :: y(1) ! The output of the network [a]

  call remove_files([character(len=40) :: "ann_file_plain.nc"])
  call write_ann_file("ann_file_plain.nc", .false.)
  call ANN_init(ann, "ann_file_plain.nc")
  ! The hidden neurons are (3, 6-5, 3+6+0.5) = (3, 1, 9.5), so that the output is 3 - 1 + 19 + 0.25 = 21.25
  call ANN_apply_vector_oi([3.0, 6.0], y, ann)
  call check_real(error, y(1), 21.25, more="the output without normalization", thr=1.0e-12)
  call ANN_apply_vector_oi([0.0, 0.0], y, ann)
  ! The hidden neurons of zero inputs are (0, -5, 0.5), which become (0, 0, 0.5), so that the output is 1 + 0.25
  call check_real(error, y(1), 1.25, &
                  more="the output of zero inputs without normalization", thr=1.0e-12)
  call check(error, ann%parameters, 4 + (2*3 + 3) + (3*1 + 1) + 2, more="the number of parameters is the same")
  call ANN_end(ann)
  call remove_files([character(len=40) :: "ann_file_plain.nc"])
end subroutine test_ann_file_plain

end module MOM_ANN_file_tests
