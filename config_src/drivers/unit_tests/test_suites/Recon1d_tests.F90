! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the 1D reconstruction schemes (the Recon1d types) used in remapping.
module Recon1d_tests

use Recon1d_type, only : Recon1d
use Recon1d_PCM, only : PCM
use Recon1d_PLM_CW, only : PLM_CW
use Recon1d_PLM_CWK, only : PLM_CWK
use Recon1d_MPLM_WA, only : MPLM_WA
use Recon1d_EMPLM_WA, only : EMPLM_WA
use Recon1d_MPLM_WA_poly, only : MPLM_WA_poly
use Recon1d_EMPLM_WA_poly, only : EMPLM_WA_poly
use Recon1d_PLM_hybgen, only : PLM_hybgen
use Recon1d_PLM_hybgen_poly, only : PLM_hybgen_poly
use Recon1d_MPLM_CWK, only : MPLM_CWK
use Recon1d_EMPLM_CWK, only : EMPLM_CWK
use Recon1d_PPM_H4_2019, only : PPM_H4_2019
use Recon1d_PPM_H4_2018, only : PPM_H4_2018
use Recon1d_PPM_hybgen, only : PPM_hybgen
use Recon1d_PPM_hybgen_v1, only : PPM_hybgen_v1
use Recon1d_PPM_CW, only : PPM_CW
use Recon1d_PPM_CWK, only : PPM_CWK
use Recon1d_EPPM_CWK, only : EPPM_CWK
use Recon1d_PLM_WLS, only : PLM_WLS, LS_error
use Recon1d_factory, only : new_recon1d
use Recon1d_properties, only : check_properties
use iso_fortran_env, only : output_unit, error_unit
use testdrive, only : error_type, new_unittest, to_string, unittest_type
use MOM_testdrive_utils, only : check, check_real, check_real_array

implicit none ; private

public :: collect_tests

contains

!> Collect the 1D reconstruction tests.
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("PCM reconstruction", test_PCM), &
    new_unittest("PLM_CW reconstruction", test_PLM_CW), &
    new_unittest("PLM_CWK reconstruction", test_PLM_CWK), &
    new_unittest("MPLM_WA reconstruction", test_MPLM_WA), &
    new_unittest("EMPLM_WA reconstruction", test_EMPLM_WA), &
    new_unittest("MPLM_WA_poly reconstruction", test_MPLM_WA_poly), &
    new_unittest("EMPLM_WA_poly reconstruction", test_EMPLM_WA_poly), &
    new_unittest("PLM_hybgen reconstruction", test_PLM_hybgen), &
    new_unittest("PLM_hybgen_poly reconstruction", test_PLM_hybgen_poly), &
    new_unittest("MPLM_CWK reconstruction", test_MPLM_CWK), &
    new_unittest("EMPLM_CWK reconstruction", test_EMPLM_CWK), &
    new_unittest("PPM_H4_2019 reconstruction", test_PPM_H4_2019), &
    new_unittest("PPM_H4_2018 reconstruction", test_PPM_H4_2018), &
    new_unittest("PPM_hybgen reconstruction", test_PPM_hybgen), &
    new_unittest("PPM_hybgen_v1 reconstruction", test_PPM_hybgen_v1), &
    new_unittest("PPM_CW reconstruction", test_PPM_CW), &
    new_unittest("PPM_CWK reconstruction", test_PPM_CWK), &
    new_unittest("EPPM_CWK reconstruction", test_EPPM_CWK), &
    new_unittest("PLM_WLS reconstruction", test_PLM_WLS), &
    new_unittest("Reconstruction properties", test_properties), &
    new_unittest("Properties of a reconstruction that was not initialized", test_properties_uninitialized) ]
end subroutine collect_tests

!-------------------------------------------------------------------------------------------------
! Helpers that add the result of one check to the failures accumulated for a test

!> Check an integer and add any failure to those accumulated in error
subroutine chk_int(error, actual, expected, label)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures
  integer,          intent(in) :: actual   !< The value being tested
  integer,          intent(in) :: expected !< The expected value
  character(len=*), intent(in) :: label    !< Description of the check
  ! Local variables

  call check(error, actual, expected, more=label)
end subroutine chk_int

!> Check a real and add any failure to those accumulated in error.  By default the comparison is exact.
subroutine chk_scalar(error, actual, expected, label, nbits)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures
  real,             intent(in) :: actual   !< The value being tested [A]
  real,             intent(in) :: expected !< The expected value [A]
  character(len=*), intent(in) :: label    !< Description of the check
  integer, optional, intent(in) :: nbits   !< The number of bits of round-off to allow in the tolerance
  ! Local variables
  real :: tol ! The tolerance for differences [A]

  tol = 0.
  if (present(nbits)) tol = abs(expected) * real(nbits) * epsilon(expected)
  call check_real(error, actual, expected, more=label, thr=tol)
end subroutine chk_scalar

!> Check a real array and add any failure to those accumulated in error.  By default the comparison
!! is exact, and with nbits it allows nbits bits of round-off relative to each expected value.
subroutine chk_arr(error, actual, expected, label, nbits)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures
  real,             intent(in) :: actual(:)   !< The values being tested [A]
  real,             intent(in) :: expected(:) !< The expected values [A]
  character(len=*), intent(in) :: label       !< Description of the check
  integer, optional, intent(in) :: nbits      !< The number of bits of round-off to allow in the tolerance
  ! Local variables
  integer :: k ! An index

  if (present(nbits) .and. (size(actual) == size(expected))) then
    do k = 1, size(actual)
      call check_real(error, actual(k), expected(k), more=label//", element "//to_string(k), &
                      thr=abs(expected(k)) * real(nbits) * epsilon(expected(k)))
    enddo
  else
    call check_real_array(error, actual, expected, more=label, thr=0.)
  endif
end subroutine chk_arr

!-------------------------------------------------------------------------------------------------
! Helpers that evaluate a reconstruction in every cell

!> Evaluate the reconstruction at a position in each of the first n cells [A]
function eval_f(r, n, x) result(v)
  class(Recon1d), intent(in) :: r !< The reconstruction
  integer,        intent(in) :: n !< The number of cells
  real,           intent(in) :: x !< Position in each cell [nondim]
  real :: v(n) ! The value of the reconstruction in each cell [A]
  integer :: k ! A cell index

  do k = 1, n
    v(k) = r%f(k, x)
  enddo
end function eval_f

!> Evaluate the derivative of the reconstruction at a position in each of the first n cells [A]
function eval_dfdx(r, n, x) result(v)
  class(Recon1d), intent(in) :: r !< The reconstruction
  integer,        intent(in) :: n !< The number of cells
  real,           intent(in) :: x !< Position in each cell [nondim]
  real :: v(n) ! The derivative of the reconstruction in each cell [A]
  integer :: k ! A cell index

  do k = 1, n
    v(k) = r%dfdx(k, x)
  enddo
end function eval_dfdx

!> Evaluate the average over an interval of the reconstruction in each of the first n cells [A]
function eval_avg(r, n, xa, xb) result(v)
  class(Recon1d), intent(in) :: r  !< The reconstruction
  integer,        intent(in) :: n  !< The number of cells
  real,           intent(in) :: xa !< Start of the interval in each cell [nondim]
  real,           intent(in) :: xb !< End of the interval in each cell [nondim]
  real :: v(n) ! The average of the reconstruction in each cell [A]
  integer :: k ! A cell index

  do k = 1, n
    v(k) = r%average(k, xa, xb)
  enddo
end function eval_avg

!-------------------------------------------------------------------------------------------------
! Checks shared by several schemes

!> Checks of a scheme with piecewise linear cells, for the straight line through (1,3,5) in three cells
!! of width 2.
subroutine plm3_checks(error, r, ul_e, ur_e, dfdx_e, avg_e, xa)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures
  class(Recon1d), intent(inout) :: r !< The reconstruction being tested
  real, intent(in) :: ul_e(3)   !< Expected left edge values [A]
  real, intent(in) :: ur_e(3)   !< Expected right edge values [A]
  real, intent(in) :: dfdx_e(3) !< Expected derivative, in each cell, at all positions [A]
  real, intent(in) :: avg_e(3)  !< Expected averages over the interval from xa to 0.75 [A]
  real, intent(in) :: xa        !< Start of the averaging interval [nondim]

  call r%init(3)
  call chk_int(error, r%n, 3, 'Setting number of levels')

  call r%reconstruct( (/2.,2.,2./), (/1.,3.,5./) )
  call chk_arr(error, r%u_mean, (/1.,3.,5./), 'Setting cell values')

  call chk_arr(error, eval_f(r, 3, 0.), ul_e, 'Evaluation on left edge')
  call chk_arr(error, eval_f(r, 3, 0.5), (/1.,3.,5./), 'Evaluation in center')
  call chk_arr(error, eval_f(r, 3, 1.), ur_e, 'Evaluation on right edge')

  call chk_arr(error, eval_dfdx(r, 3, 0.), dfdx_e, 'dfdx on left edge')
  call chk_arr(error, eval_dfdx(r, 3, 0.5), dfdx_e, 'dfdx in center')
  call chk_arr(error, eval_dfdx(r, 3, 1.), dfdx_e, 'dfdx on right edge')

  call chk_arr(error, eval_avg(r, 3, xa, 0.75), avg_e, 'Return interval average')
end subroutine plm3_checks

!> Checks the edge values from a scheme with piecewise linear cells in four cells of unit width
!! with values that lead to non-monotonic reconstuctions.  These are valid for transport problems
!! but not always appropriate for remapping to arbitrary resolution grids.
!! The O(h^2) slopes are -, 2, 2, - and the limited slopes are 0, 1, 1, 0 so everywhere the
!! reconstructions are bounded by neighbors but ur(2) and ul(3) are out-of-order.
subroutine plm4_checks(error, r, ul_e, ur_e)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures
  class(Recon1d), intent(inout) :: r !< The reconstruction being tested
  real, intent(in) :: ul_e(4) !< Expected left edge values [A]
  real, intent(in) :: ur_e(4) !< Expected right edge values [A]

  call r%destroy()
  call r%init(4)
  call r%reconstruct( (/1.,1.,1.,1./), (/0.,3.,4.,7./) )
  call chk_arr(error, eval_f(r, 4, 0.), ul_e, 'Evaluation on left edge')
  call chk_arr(error, eval_f(r, 4, 1.), ur_e, 'Evaluation on right edge')
end subroutine plm4_checks

!> Checks the inversion, x(), of the reconstruction on the straight line through (1,3,5) in three cells
!! of width 2.  This is used with schemes that are linear in each cell.
subroutine x3_checks(error, r)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures
  class(Recon1d), intent(in) :: r !< The reconstruction being tested

  call chk_scalar(error, r%x(1,0.), 0., 'f-1(1,0)=0')
  call chk_scalar(error, r%x(1,1.), 0.5, 'f-1(1,1)=0.5')
  call chk_scalar(error, r%x(1,3.), 1., 'f-1(1,3)=1')
  call chk_scalar(error, r%x(2,1.), 0., 'f-1(2,1)=0')
  call chk_scalar(error, r%x(2,3.), 0.5, 'f-1(2,3)=0.5')
  call chk_scalar(error, r%x(2,5.), 1., 'f-1(2,5)=1')
  call chk_scalar(error, r%x(3,3.), 0., 'f-1(3,3)=0')
  call chk_scalar(error, r%x(3,5.), 0.5, 'f-1(3,5)=0.5')
  call chk_scalar(error, r%x(3,7.), 1., 'f-1(3,7)=1')
end subroutine x3_checks

!-------------------------------------------------------------------------------------------------
! Tests of piecewise constant and piecewise linear schemes

!> Tests of the PCM reconstruction
subroutine test_PCM(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(PCM) :: r ! The reconstruction being tested

  call plm3_checks(error, r, (/1.,3.,5./), (/1.,3.,5./), (/0.,0.,0./), (/1.,3.,5./), 0.5)
  call x3_checks(error, r)
end subroutine test_PCM

!> Tests of the PLM_CW reconstruction
subroutine test_PLM_CW(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(PLM_CW) :: r ! The reconstruction being tested

  call plm3_checks(error, r, (/1.,2.,5./), (/1.,4.,5./), (/0.,2.,0./), (/1.,3.25,5./), 0.5)
  call x3_checks(error, r)
  call plm4_checks(error, r, (/0.,2.,3.,7./), (/0.,4.,5.,7./))
end subroutine test_PLM_CW

!> Tests of the PLM_CWK reconstruction, which uses the same tests as PLM_CW
subroutine test_PLM_CWK(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(PLM_CWK) :: r ! The reconstruction being tested

  call plm3_checks(error, r, (/1.,2.,5./), (/1.,4.,5./), (/0.,2.,0./), (/1.,3.25,5./), 0.5)
  call x3_checks(error, r)
  call plm4_checks(error, r, (/0.,2.,3.,7./), (/0.,4.,5.,7./))
end subroutine test_PLM_CWK

!> Tests of the MPLM_WA reconstruction
subroutine test_MPLM_WA(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(MPLM_WA) :: r ! The reconstruction being tested
  real :: u5(5) ! Cell means for the conservation test [A]

  call plm3_checks(error, r, (/1.,2.,5./), (/1.,4.,5./), (/0.,2.,0./), (/1.,3.25,5./), 0.5)

  ! The average of the reconstruction over each cell must equal the cell mean (conservation).
  ! In this column the slopes of the neighbours of cell 3 differ, so the bounds on its edge
  ! values are active (see https://github.com/NOAA-GFDL/MOM6/issues/1239)
  call r%destroy()
  call r%init(5)
  u5 = (/ 0., 1., 3., 4., 4. /)
  call r%reconstruct( (/1.,1.,1.,1.,1./), u5 )
  call chk_arr(error, eval_avg(r, 5, 0., 1.), u5, 'Cell averages equal cell means', nbits=4)
end subroutine test_MPLM_WA

!> Tests of the EMPLM_WA reconstruction
subroutine test_EMPLM_WA(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(EMPLM_WA) :: r ! The reconstruction being tested

  call plm3_checks(error, r, (/0.,2.,4./), (/2.,4.,6./), (/2.,2.,2./), (/1.25,3.25,5.25/), 0.5)
end subroutine test_EMPLM_WA

!> Tests of the MPLM_WA_poly reconstruction
subroutine test_MPLM_WA_poly(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(MPLM_WA_poly) :: r ! The reconstruction being tested

  call plm3_checks(error, r, (/1.,2.,5./), (/1.,4.,5./), (/0.,2.,0./), (/1.,3.25,5./), 0.5)
end subroutine test_MPLM_WA_poly

!> Tests of the EMPLM_WA_poly reconstruction
subroutine test_EMPLM_WA_poly(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(EMPLM_WA_poly) :: r ! The reconstruction being tested

  call plm3_checks(error, r, (/0.,2.,4./), (/2.,4.,6./), (/2.,2.,2./), (/1.25,3.25,5.25/), 0.5)
end subroutine test_EMPLM_WA_poly

!> Tests of the PLM_hybgen reconstruction
subroutine test_PLM_hybgen(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(PLM_hybgen) :: r ! The reconstruction being tested

  call plm3_checks(error, r, (/1.,2.,5./), (/1.,4.,5./), (/0.,2.,0./), (/1.,3.25,5./), 0.5)
  call x3_checks(error, r)
  call plm4_checks(error, r, (/0.,2.,3.,7./), (/0.,4.,5.,7./))
end subroutine test_PLM_hybgen

!> Tests of the PLM_hybgen_poly reconstruction, which uses the same tests as PLM_hybgen
subroutine test_PLM_hybgen_poly(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(PLM_hybgen_poly) :: r ! The reconstruction being tested

  call plm3_checks(error, r, (/1.,2.,5./), (/1.,4.,5./), (/0.,2.,0./), (/1.,3.25,5./), 0.5)
  call x3_checks(error, r)
  call plm4_checks(error, r, (/0.,2.,3.,7./), (/0.,4.,5.,7./))
end subroutine test_PLM_hybgen_poly

!> Tests of the MPLM_CWK reconstruction
subroutine test_MPLM_CWK(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(MPLM_CWK) :: r ! The reconstruction being tested

  call plm3_checks(error, r, (/1.,2.,5./), (/1.,4.,5./), (/0.,2.,0./), (/1.,3.25,5./), 0.5)
  call plm4_checks(error, r, (/0.,2.5,3.5,7./), (/0.,3.5,4.5,7./))
end subroutine test_MPLM_CWK

!> Tests of the EMPLM_CWK reconstruction
subroutine test_EMPLM_CWK(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(EMPLM_CWK) :: r ! The reconstruction being tested

  call plm3_checks(error, r, (/0.,2.,4./), (/2.,4.,6./), (/2.,2.,2./), (/1.,3.,5./), 0.25)
  call plm4_checks(error, r, (/-2.5,2.5,3.5,4.5/), (/2.5,3.5,4.5,9.5/))
end subroutine test_EMPLM_CWK

!> Tests of the PLM_WLS reconstruction
subroutine test_PLM_WLS(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(PLM_WLS) :: r ! The reconstruction being tested
  real :: err_ls(3) ! The least squares error in each cell, relative to the minimum [nondim]
  integer :: k ! A cell index

  call r%init(3, h_neglect=1.e-20)
  call chk_int(error, r%n, 3, "Setting number of levels")

  call r%reconstruct( (/1.,1.,1./), (/-1.,0.,2./) )
  call chk_arr(error, r%slp, (/1.,1.5,2./), "(1,1,1)(-1,0,2) slope")
  do k = 1, 3
    err_ls(k) = LS_error(r, k, (/1.,1.,1./), (/-1.,0.,2./) )
  enddo
  call chk_arr(error, err_ls, (/0.,0.,0./), "(1,1,1)(-1,0,2) LS' rel error")

  call r%reconstruct( (/0.,1.,1./), (/-1.,0.,2./) )
  call chk_arr(error, r%slp, (/0.,2.,2./), "(0,1,1)(-1,0,2) slope")
  do k = 1, 3
    err_ls(k) = LS_error(r, k, (/0.,1.,1./), (/-1.,0.,2./) )
  enddo
  call chk_arr(error, err_ls, (/0.,0.,0./), "(0,1,1)(-1,0,2) LS' rel error")

  call r%reconstruct( (/1.,1.,1./), (/-2.,0.,1./) )
  call chk_arr(error, r%slp, (/2.,1.5,1./), "(1,1,1)(-2,0,1) slope")

  call r%reconstruct( (/1.,1.,0./), (/-2.,0.,1./) )
  call chk_arr(error, r%slp, (/2.,2.,0./), "(1,1,0)(-2,0,1) slope")

  call r%destroy()
  call r%init(3) ! Reset to defaults

  ! Straight line data on uniform grid
  call r%reconstruct( (/2.,2.,2./), (/1.,3.,5./) )
  call chk_arr(error, r%u_mean, (/1.,3.,5./), "Straight line data")

  call chk_arr(error, eval_f(r, 3, 0.), (/0.,2.,4./), "Evaluation on left edge")
  call chk_arr(error, eval_f(r, 3, 0.5), (/1.,3.,5./), "Evaluation in center")
  call chk_arr(error, eval_f(r, 3, 1.), (/2.,4.,6./), "Evaluation on right edge")

  call chk_arr(error, eval_dfdx(r, 3, 0.), (/2.,2.,2./), "dfdx on left edge")
  call chk_arr(error, eval_dfdx(r, 3, 0.5), (/2.,2.,2./), "dfdx in center")
  call chk_arr(error, eval_dfdx(r, 3, 1.), (/2.,2.,2./), "dfdx on right edge")

  do k = 1, 3
    err_ls(k) = LS_error(r, k, (/2.,2.,2./), (/1.,3.,5./) )
  enddo
  call chk_arr(error, err_ls, (/0.,0.,0./), "Rel error is 0")

  call chk_arr(error, eval_avg(r, 3, 0.5, 0.75), (/1.25,3.25,5.25/), "Return interval average")

  call x3_checks(error, r)
end subroutine test_PLM_WLS

!-------------------------------------------------------------------------------------------------
! Tests of piecewise parabolic schemes

!> Tests of the PPM_H4_2019 reconstruction
subroutine test_PPM_H4_2019(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(PPM_H4_2019) :: r ! The reconstruction being tested

  call ppm_h4_checks(error, r, nbits_ur=0, nbits_dfdx_l=3, nbits_pl=6, nbits_pr=3)
end subroutine test_PPM_H4_2019

!> Tests of the PPM_H4_2018 reconstruction
subroutine test_PPM_H4_2018(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(PPM_H4_2018) :: r ! The reconstruction being tested

  call ppm_h4_checks(error, r, nbits_ur=1, nbits_dfdx_l=4, nbits_pl=2, nbits_pr=1)
end subroutine test_PPM_H4_2018

!> Checks of the PPM_H4 schemes, which differ between the two versions only in some tolerances
subroutine ppm_h4_checks(error, r, nbits_ur, nbits_dfdx_l, nbits_pl, nbits_pr)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures
  class(PPM_H4_2019), intent(inout) :: r !< The reconstruction being tested
  integer, intent(in) :: nbits_ur     !< Bits of round-off allowed in the right edge values
  integer, intent(in) :: nbits_dfdx_l !< Bits of round-off allowed in dfdx on the left edge
  integer, intent(in) :: nbits_pl     !< Bits of round-off allowed in the left edge values of a parabola
  integer, intent(in) :: nbits_pr     !< Bits of round-off allowed in the right edge values of a parabola

  call r%init(5)
  call chk_int(error, r%n, 5, 'Setting number of levels')

  ! Straight line, f(x) = x , or  f(K) = 2*K
  call r%reconstruct( (/2.,2.,2.,2.,2./), (/1.,3.,5.,7.,9./) )
  call chk_arr(error, r%u_mean, (/1.,3.,5.,7.,9./), 'Setting cell values')
  call chk_arr(error, r%ul, (/1.,2.,4.,6.,9./), 'Left edge values', nbits=2)
  call chk_arr(error, r%ur, (/1.,4.,6.,8.,9./), 'Right edge values', nbits=nbits_ur)
  call chk_arr(error, r%u_mean, (/1.,3.,5.,7.,9./), 'Return cell mean')

  call chk_arr(error, eval_f(r, 5, 0.), r%ul, 'Evaluation on left edge')
  call chk_arr(error, eval_f(r, 5, 0.5), (/1.,3.,5.,7.,9./), 'Evaluation in center')
  call chk_arr(error, eval_f(r, 5, 1.), r%ur, 'Evaluation on right edge')

  call chk_arr(error, eval_dfdx(r, 5, 0.), (/0.,2.,2.,2.,0./), 'dfdx on left edge', nbits=nbits_dfdx_l)
  call chk_arr(error, eval_dfdx(r, 5, 0.5), (/0.,2.,2.,2.,0./), 'dfdx in center', nbits=2)
  call chk_arr(error, eval_dfdx(r, 5, 1.), (/0.,2.,2.,2.,0./), 'dfdx on right edge', nbits=6)

  call chk_arr(error, eval_avg(r, 5, 0.5, 0.75), (/1.,3.25,5.25,7.25,9./), 'Return interval average')

  ! x = 3 i   i=0 at origin
  ! f(x) = x^2 / 3   = 3 i^2
  ! f[i] = [ ( 3 i )^3 - ( 3 i - 3 )^3 ]    i=1,2,3,4,5
  ! means:   1, 7, 19, 37, 61
  ! edges:  0, 3, 12, 27, 48, 75
  call r%reconstruct( (/3.,3.,3.,3.,3./), (/1.,7.,19.,37.,61./) )
  call chk_arr(error, eval_f(r, 5, 0.), (/1.,3.,12.,27.,61./), 'Return left edge', nbits=nbits_pl)
  call chk_arr(error, eval_f(r, 5, 1.), (/1.,12.,27.,48.,61./), 'Return right edge', nbits=nbits_pr)
end subroutine ppm_h4_checks

!> Tests of the PPM_hybgen reconstruction, which is PPM_CW with PCM in the boundary and vanished layers
subroutine test_PPM_hybgen(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(PPM_hybgen) :: r ! The reconstruction being tested

  call r%init(5)
  call chk_int(error, r%n, 5, 'Setting number of levels')

  ! Straight line, f(x) = x , or  f(K) = 2*K
  call r%reconstruct( (/2.,2.,2.,2.,2./), (/1.,4.,7.,10.,13./) )
  call chk_arr(error, r%u_mean, (/1.,4.,7.,10.,13./), 'Setting cell values')
  ! Without vanished layers this is the PPM_CW reconstruction, with PCM in the boundary cells
  call chk_arr(error, r%ul, (/1.,2.5,5.5,8.5,13./), 'Left edge values')
  call chk_arr(error, r%ur, (/1.,5.5,8.5,11.5,13./), 'Right edge values')
  call chk_arr(error, eval_avg(r, 5, 0.5, 0.75), (/1.,4.375,7.375,10.375,13./), 'Return interval average')

  ! x = 2 i   i=0 at origin
  ! f(x) = 3/4 x^2    = (2 i)^2
  ! f[i] = 3/4 ( 2 i - 1 )^2 on centers
  ! f[I] = 3/4 ( 2 I )^2 on edges
  ! f[i] = 1/8 [ x^3 ] for means
  ! edges:        0,  1, 12, 27, 48, 75
  ! means:          1,  7, 19, 37, 61
  ! centers:      0.75, 6.75, 18.75, 36.75, 60.75
  call r%reconstruct( (/2.,2.,2.,2.,2./), (/1.,7.,19.,37.,61./) )
  call chk_arr(error, eval_f(r, 5, 0.), (/1.,3.,12.,27.,61./), 'Return left edge')
  call chk_arr(error, eval_f(r, 5, 0.5), (/1.,6.75,18.75,36.75,61./), 'Return center')
  call chk_arr(error, eval_f(r, 5, 1.), (/1.,12.,27.,48.,61./), 'Return right edge')

  ! The straight line above with the middle layer vanished, which is then PCM
  call r%reconstruct( (/2.,2.,0.,2.,2./), (/1.,4.,7.,10.,13./) )
  call chk_scalar(error, r%ul(3), 7., 'Left edge of vanished layer')
  call chk_scalar(error, r%ur(3), 7., 'Right edge of vanished layer')
  call r%destroy()
end subroutine test_PPM_hybgen

!> Tests of the PPM_hybgen_v1 reconstruction, which reproduces the PPM_HYBGEN scheme
subroutine test_PPM_hybgen_v1(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(PPM_hybgen_v1) :: r ! The reconstruction being tested

  call r%init(5)
  call chk_int(error, r%n, 5, 'Setting number of levels')

  ! Straight line, f(x) = x , or  f(K) = 2*K
  call r%reconstruct( (/2.,2.,2.,2.,2./), (/1.,4.,7.,10.,13./) )
  call chk_arr(error, r%u_mean, (/1.,4.,7.,10.,13./), 'Setting cell values')
  call chk_arr(error, r%ul, (/1.,1.,5.5,8.5,13./), 'Left edge values')
  call chk_arr(error, r%ur, (/1.,5.5,8.5,13.,13./), 'Right edge values')

  call chk_arr(error, eval_f(r, 5, 0.), r%ul, 'Evaluation on left edge')
  call chk_arr(error, eval_f(r, 5, 0.5), (/1.,4.375,7.,9.625,13./), 'Evaluation in center')
  call chk_arr(error, eval_f(r, 5, 1.), r%ur, 'Evaluation on right edge')

  ! Most of these values are affected by the PLM boundary cells
  call chk_arr(error, eval_dfdx(r, 5, 0.), (/0.,0.,3.,9.,0./), 'dfdx on left edge')
  call chk_arr(error, eval_dfdx(r, 5, 0.5), (/0.,4.5,3.,4.5,0./), 'dfdx in center')
  call chk_arr(error, eval_dfdx(r, 5, 1.), (/0.,9.,3.,0.,0./), 'dfdx on right edge')

  call chk_arr(error, eval_avg(r, 5, 0.5, 0.75), (/1.,4.84375,7.375,10.28125,13./), 'Return interval average')

  ! x = 2 i   i=0 at origin
  ! f(x) = 3/4 x^2    = (2 i)^2
  ! f[i] = 3/4 ( 2 i - 1 )^2 on centers
  ! f[I] = 3/4 ( 2 I )^2 on edges
  ! f[i] = 1/8 [ x^3 ] for means
  ! edges:        0,  1, 12, 27, 48, 75
  ! means:          1,  7, 19, 37, 61
  ! centers:      0.75, 6.75, 18.75, 36.75, 60.75
  call r%reconstruct( (/2.,2.,2.,2.,2./), (/1.,7.,19.,37.,61./) )
  call chk_arr(error, eval_f(r, 5, 0.), (/1.,1.,12.,27.,61./), 'Return left edge')
  call chk_arr(error, eval_f(r, 5, 0.5), (/1.,7.25,18.75,34.5,61./), 'Return center')
  call chk_arr(error, eval_f(r, 5, 1.), (/1.,12.,27.,57.,61./), 'Return right edge')

  ! x = 3 i   i=0 at origin
  call r%reconstruct( (/3.,3.,3.,3.,3./), (/1.,7.,19.,37.,61./) )
  call chk_arr(error, eval_f(r, 5, 0.), (/1.,1.,12.,27.,61./), 'Return left edge')
  call chk_arr(error, eval_f(r, 5, 1.), (/1.,12.,27.,57.,61./), 'Return right edge')
end subroutine test_PPM_hybgen_v1

!> Tests of the PPM_CW reconstruction
subroutine test_PPM_CW(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(PPM_CW) :: r ! The reconstruction being tested

  call r%init(5)
  call chk_int(error, r%n, 5, 'Setting number of levels')

  ! Straight line, f(x) = x , or  f(K) = 2*K
  call r%reconstruct( (/2.,2.,2.,2.,2./), (/1.,4.,7.,10.,13./) )
  call chk_arr(error, r%u_mean, (/1.,4.,7.,10.,13./), 'Setting cell values')
  !   Without PLM extrapolation we get l(2)=2 and r(4)=12 due to PLM=0 in boundary cells. -AJA
  call chk_arr(error, r%ul, (/1.,2.5,5.5,8.5,13./), 'Left edge values')
  call chk_arr(error, r%ur, (/1.,5.5,8.5,11.5,13./), 'Right edge values')

  call chk_arr(error, eval_f(r, 5, 0.), r%ul, 'Evaluation on left edge')
  call chk_arr(error, eval_f(r, 5, 0.5), (/1.,4.,7.,10.,13./), 'Evaluation in center')
  call chk_arr(error, eval_f(r, 5, 1.), r%ur, 'Evaluation on right edge')

  ! Most of these values are affected by the PLM boundary cells
  call chk_arr(error, eval_dfdx(r, 5, 0.), (/0.,3.,3.,3.,0./), 'dfdx on left edge')
  call chk_arr(error, eval_dfdx(r, 5, 0.5), (/0.,3.,3.,3.,0./), 'dfdx in center')
  call chk_arr(error, eval_dfdx(r, 5, 1.), (/0.,3.,3.,3.,0./), 'dfdx on right edge')

  call chk_scalar(error, r%x(2,1.), 0., 'f-1(2,1)=0')
  call chk_scalar(error, r%x(2,4.), 0.5, 'f-1(2,4)=0.5')
  call chk_scalar(error, r%x(2,5.5), 1., 'f-1(2,5.5)=1')

  ! Most of these values are affected by the PLM boundary cells
  call chk_arr(error, eval_avg(r, 5, 0.5, 0.75), (/1.,4.375,7.375,10.375,13./), 'Return interval average')

  ! x = 2 i   i=0 at origin
  ! f(x) = 3/4 x^2    = (2 i)^2
  ! f[i] = 3/4 ( 2 i - 1 )^2 on centers
  ! f[I] = 3/4 ( 2 I )^2 on edges
  ! f[i] = 1/8 [ x^3 ] for means
  ! edges:        0,  1, 12, 27, 48, 75
  ! means:          1,  7, 19, 37, 61
  ! centers:      0.75, 6.75, 18.75, 36.75, 60.75
  call r%reconstruct( (/2.,2.,2.,2.,2./), (/1.,7.,19.,37.,61./) )
  call chk_arr(error, eval_f(r, 5, 0.), (/1.,3.,12.,27.,61./), 'Return left edge')
  call chk_arr(error, eval_f(r, 5, 0.5), (/1.,6.75,18.75,36.75,61./), 'Return center')
  call chk_arr(error, eval_f(r, 5, 1.), (/1.,12.,27.,48.,61./), 'Return right edge')

  call chk_scalar(error, r%x(3,12.), 0., 'f-1(3,12)=0')
  call chk_scalar(error, r%x(3,18.75), 0.5, 'f-1(3,18.75)=0.5', nbits=1)
  call chk_scalar(error, r%x(3,27.), 1., 'f-1(3,27)=1')

  ! x = 3 i   i=0 at origin
  ! f(x) = x^2 / 3   = 3 i^2
  ! f[i] = [ ( 3 i )^3 - ( 3 i - 3 )^3 ]    i=1,2,3,4,5
  ! means:   1, 7, 19, 37, 61
  ! edges:  0, 3, 12, 27, 48, 75
  call r%reconstruct( (/3.,3.,3.,3.,3./), (/1.,7.,19.,37.,61./) )
  call chk_arr(error, eval_f(r, 5, 0.), (/1.,3.,12.,27.,61./), 'Return left edge')
  call chk_arr(error, eval_f(r, 5, 0.5), (/1.,0.25*(6*7-15),0.25*(6*19-39),0.25*(6*37-75),61./), 'Return center')
  call chk_arr(error, eval_f(r, 5, 1.), (/1.,12.,27.,48.,61./), 'Return right edge')
end subroutine test_PPM_CW

!> Tests of the PPM_CWK reconstruction
subroutine test_PPM_CWK(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(PPM_CWK) :: r ! The reconstruction being tested

  call r%init(5)
  call chk_int(error, r%n, 5, 'Setting number of levels')

  ! Straight line, f(x) = x , or  f(K) = 2*K
  call r%reconstruct( (/2.,2.,2.,2.,2./), (/1.,4.,7.,10.,13./) )
  call chk_arr(error, r%u_mean, (/1.,4.,7.,10.,13./), 'Setting cell values')
  !   Without PLM extrapolation we get l(2)=2 and r(4)=12 due to PLM=0 in boundary cells. -AJA
  call chk_arr(error, r%ul, (/1.,2.5,5.5,8.5,13./), 'Left edge values')
  call chk_arr(error, r%ur, (/1.,5.5,8.5,11.5,13./), 'Right edge values')

  call chk_arr(error, eval_f(r, 5, 0.), r%ul, 'Evaluation on left edge')
  call chk_arr(error, eval_f(r, 5, 0.5), (/1.,4.,7.,10.,13./), 'Evaluation in center')
  call chk_arr(error, eval_f(r, 5, 1.), r%ur, 'Evaluation on right edge')

  ! Most of these values are affected by the PLM boundary cells
  call chk_arr(error, eval_dfdx(r, 5, 0.), (/0.,3.,3.,3.,0./), 'dfdx on left edge')
  call chk_arr(error, eval_dfdx(r, 5, 0.5), (/0.,3.,3.,3.,0./), 'dfdx in center')
  call chk_arr(error, eval_dfdx(r, 5, 1.), (/0.,3.,3.,3.,0./), 'dfdx on right edge')

  ! Most of these values are affected by the PLM boundary cells
  call chk_arr(error, eval_avg(r, 5, 0.5, 0.75), (/1.,4.375,7.375,10.375,13./), 'Return interval average')

  ! x = 2 i   i=0 at origin
  ! f(x) = 3/4 x^2    = (2 i)^2
  ! f[i] = 3/4 ( 2 i - 1 )^2 on centers
  ! f[I] = 3/4 ( 2 I )^2 on edges
  ! f[i] = 1/8 [ x^3 ] for means
  ! edges:        0,  1, 12, 27, 48, 75
  ! means:          1,  7, 19, 37, 61
  ! centers:      0.75, 6.75, 18.75, 36.75, 60.75
  call r%reconstruct( (/2.,2.,2.,2.,2./), (/1.,7.,19.,37.,61./) )
  call chk_arr(error, eval_f(r, 5, 0.), (/1.,3.,12.,27.,61./), 'Return left edge')
  call chk_arr(error, eval_f(r, 5, 0.5), (/1.,6.75,18.75,36.75,61./), 'Return center')
  call chk_arr(error, eval_f(r, 5, 1.), (/1.,12.,27.,48.,61./), 'Return right edge')

  call chk_scalar(error, r%x(3,12.), 0., 'f-1(3,12)=0')
  call chk_scalar(error, r%x(3,15.1875), 0.25, 'f-1(3,15.1875)=0.25')
  call chk_scalar(error, r%x(3,18.75), 0.5, 'f-1(3,18.75)=0.5')
  call chk_scalar(error, r%x(3,27.), 1., 'f-1(3,27)=1')

  call r%reconstruct( (/2.,2.,2.,2.,2./), (/-1.,-7.,-19.,-37.,-61./) )
  call chk_scalar(error, r%x(3,-12.), 0., 'f-1(3,-12)=0')
  call chk_scalar(error, r%x(3,-15.1875), 0.25, 'f-1(3,-15.1875)=0.25')
  call chk_scalar(error, r%x(3,-18.75), 0.5, 'f-1(3,-18.75)=0.5')
  call chk_scalar(error, r%x(3,-27.), 1., 'f-1(3,-27)=1')

  ! x = 3 i   i=0 at origin
  ! f(x) = x^2 / 3   = 3 i^2
  ! f[i] = [ ( 3 i )^3 - ( 3 i - 3 )^3 ]    i=1,2,3,4,5
  ! means:   1, 7, 19, 37, 61
  ! edges:  0, 3, 12, 27, 48, 75
  call r%reconstruct( (/3.,3.,3.,3.,3./), (/1.,7.,19.,37.,61./) )
  call chk_arr(error, eval_f(r, 5, 0.), (/1.,3.,12.,27.,61./), 'Return left edge')
  call chk_arr(error, eval_f(r, 5, 0.5), (/1.,6.75,18.75,36.75,61./), 'Return center')
  call chk_arr(error, eval_f(r, 5, 1.), (/1.,12.,27.,48.,61./), 'Return right edge')
end subroutine test_PPM_CWK

!> Tests of the EPPM_CWK reconstruction
subroutine test_EPPM_CWK(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(EPPM_CWK) :: r ! The reconstruction being tested

  call r%init(5)
  call chk_int(error, r%n, 5, 'Setting number of levels')

  ! Straight line, f(x) = x , or  f(K) = 2*K
  call r%reconstruct( (/2.,2.,2.,2.,2./), (/1.,4.,7.,10.,13./) )
  call chk_arr(error, r%u_mean, (/1.,4.,7.,10.,13./), 'Setting cell values')
  call chk_arr(error, r%ul, (/-0.5,2.5,5.5,8.5,11.5/), 'Left edge values')
  call chk_arr(error, r%ur, (/2.5,5.5,8.5,11.5,14.5/), 'Right edge values')

  call chk_arr(error, eval_f(r, 5, 0.), r%ul, 'Evaluation on left edge')
  call chk_arr(error, eval_f(r, 5, 0.5), (/1.,4.,7.,10.,13./), 'Evaluation in center')
  call chk_arr(error, eval_f(r, 5, 1.), r%ur, 'Evaluation on right edge')

  call chk_arr(error, eval_dfdx(r, 5, 0.), (/3.,3.,3.,3.,3./), 'dfdx on left edge')
  call chk_arr(error, eval_dfdx(r, 5, 0.5), (/3.,3.,3.,3.,3./), 'dfdx in center')
  call chk_arr(error, eval_dfdx(r, 5, 1.), (/3.,3.,3.,3.,3./), 'dfdx on right edge')

  call chk_arr(error, eval_avg(r, 5, 0.5, 0.75), (/1.375,4.375,7.375,10.375,13.375/), 'Return interval average')

  ! x = 2 i   i=0 at origin
  ! f(x) = 3/4 x^2    = (2 i)^2
  ! f[i] = 3/4 ( 2 i - 1 )^2 on centers
  ! f[I] = 3/4 ( 2 I )^2 on edges
  ! f[i] = 1/8 [ x^3 ] for means
  ! edges:        0,  1, 12, 27, 48, 75
  ! means:          1,  7, 19, 37, 61
  ! centers:      0.75, 6.75, 18.75, 36.75, 60.75
  call r%reconstruct( (/2.,2.,2.,2.,2./), (/1.,7.,19.,37.,61./) )
  call chk_arr(error, eval_f(r, 5, 0.), (/-1.,3.,12.,27.,48./), 'Return left edge')
  call chk_arr(error, eval_f(r, 5, 0.5), (/1.,6.75,18.75,36.75,61./), 'Return center')
  call chk_arr(error, eval_f(r, 5, 1.), (/3.,12.,27.,48.,74./), 'Return right edge')

  ! x = 3 i   i=0 at origin
  ! f(x) = x^2 / 3   = 3 i^2
  ! f[i] = [ ( 3 i )^3 - ( 3 i - 3 )^3 ]    i=1,2,3,4,5
  ! means:   1, 7, 19, 37, 61
  ! edges:  0, 3, 12, 27, 48, 75
  call r%reconstruct( (/3.,3.,3.,3.,3./), (/1.,7.,19.,37.,61./) )
  call chk_arr(error, eval_f(r, 5, 0.), (/-1.,3.,12.,27.,48./), 'Return left edge')
  call chk_arr(error, eval_f(r, 5, 0.5), (/1.,6.75,18.75,36.75,61./), 'Return center')
  call chk_arr(error, eval_f(r, 5, 1.), (/3.,12.,27.,48.,74./), 'Return right edge')
end subroutine test_EPPM_CWK

!-------------------------------------------------------------------------------------------------
! Generic property tests

!> The generic property tests of Recon1d_properties (reflection symmetry, scaling with h and u, and
!! internal consistency) of every reconstruction, each made through the factory, as remapping does
subroutine test_properties(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  character(len=17), parameter :: schemes(19) = [ character(len=17) :: &
      'PCM', 'PLM_CW', 'PLM_HYBGEN', 'PLM_HYBGEN_POLY', 'MPLM_WA', 'EMPLM_WA', 'MPLM_WA_POLY', &
      'EMPLM_WA_POLY', 'PLM_CWK', 'MPLM_CWK', 'EMPLM_CWK', 'PPM_CW', 'PPM_HYBGEN', 'PPM_HYBGEN_V1', &
      'PPM_CWK', 'EPPM_CWK', 'PPM_H4_2019', 'PPM_H4_2018', 'PLM_WLS' ] ! The schemes to test
  class(Recon1d), pointer :: r => NULL() ! The reconstruction being tested
  logical :: fails ! True if any property test fails
  integer :: n ! An index into schemes

  do n = 1, size(schemes)
    call new_recon1d(r, 'C_'//trim(schemes(n)), 12, h_neglect=1.e-30)
    call check(error, r%n, 12, more=trim(schemes(n))//": the factory sets the number of cells")
    fails = check_properties(r, .false., output_unit, error_unit, trim(schemes(n)))
    call check(error, .not.fails, more=trim(schemes(n))//": reflection, scaling and consistency properties")
    call r%destroy()
    deallocate(r)
  enddo
end subroutine test_properties

!> The generic property tests report a failure, rather than using the reconstruction, when the reconstruction has not
!! been initialized
subroutine test_properties_uninitialized(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(PLM_CW) :: r ! A reconstruction that is not initialized
  logical :: fails ! True if the property tests fail

  fails = check_properties(r, .false., output_unit, output_unit, "uninitialized PLM_CW")
  call check(error, fails, more="an uninitialized reconstruction is reported as failing the property tests")
end subroutine test_properties_uninitialized

end module Recon1d_tests
