! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the column remapping functions in MOM_remapping.
module MOM_remapping_tests

use MOM_remapping, only : remapping_CS, initialize_remapping, end_remapping, remapping_set_param
use MOM_remapping, only : remapping_core_h, remapping_core_w, interpolate_column, reintegrate_column, dzFromH1H2
use MOM_remapping, only : intersect_src_tgt_grids, remap_src_to_sub_grid_om4, remap_src_to_sub_grid
use MOM_remapping, only : remap_sub_to_tgt_grid, INTEGRATION_PLM
use PCM_functions, only : PCM_reconstruction
use PLM_functions, only : PLM_reconstruction, PLM_boundary_extrapolation
use PPM_functions, only : PPM_reconstruction
use regrid_edge_values, only : edge_values_explicit_h4
use testdrive, only : error_type, new_unittest, to_string, unittest_type
use MOM_testdrive_utils, only : check, check_real, check_int_array, check_real_array, fail

implicit none ; private

public :: collect_tests

!> The number of random columns tried in each of the randomized tests.  This is the default (3000)
!! that the legacy remapping_unit_tests had when it was run from test_MOM_remapping.
integer, parameter :: num_comp_samp = 3000
!> A negligibly small thickness used in cell reconstructions [H]
real, parameter :: h_neglect = 1.0e-30
!> A negligibly small thickness used in edge value calculations [H]
real, parameter :: h_neglect_edge = 1.0e-30
!> The seed for the random number generator, so that the random columns are repeatable.
integer, parameter :: random_seed_value = 102030405
!> The number of source cells in the randomized tests
integer, parameter :: n_rand = 9

contains

!> Collect the remapping tests.
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("remapping_core_w PPM_H4", test_core_w_ppm_h4), &
    new_unittest("remapping_core_h PPM_H4", test_core_h_ppm_h4), &
    new_unittest("PCM reconstruction", test_pcm_reconstruction), &
    new_unittest("PLM reconstruction", test_plm_reconstruction), &
    new_unittest("explicit H4 edge values", test_h4_edge_values), &
    new_unittest("PPM reconstruction", test_ppm_reconstruction), &
    new_unittest("intersect grids 1: n0=2 n1=3", test_intersect_1), &
    new_unittest("intersect grids 2: n0=3 n1=2", test_intersect_2), &
    new_unittest("intersect grids 3: aligned interfaces", test_intersect_3), &
    new_unittest("intersect grids 4: short target", test_intersect_4), &
    new_unittest("intersect grids 5: long target", test_intersect_5), &
    new_unittest("intersect grids 6: vanished layers", test_intersect_6), &
    new_unittest("boundary extrapolation reproduces a linear profile", test_boundary_extrapolation), &
    new_unittest("remapping answers_2018 sets the answer date", test_answers_2018), &
    new_unittest("a remapping scheme can be changed and reconstructions checked", test_scheme_change), &
    new_unittest("PLM remap with vanished layers", test_plm_remap_vanished), &
    new_unittest("PLM remap, column profile", test_plm_remap_profile), &
    new_unittest("PLM remap, column profile with OM4 sub-cells", test_plm_remap_profile_om4), &
    new_unittest("interpolate_column", test_interpolate_column), &
    new_unittest("reintegrate_column", test_reintegrate_column), &
    new_unittest("remap to unchanged grid with class", test_class_unchanged_simple), &
    new_unittest("recon consistency C_PCM", test_consist_C_PCM), &
    new_unittest("recon consistency C_PLM_CW", test_consist_C_PLM_CW), &
    new_unittest("recon consistency C_PLM_HYBGEN", test_consist_C_PLM_HYBGEN), &
    new_unittest("recon consistency C_PLM_HYBGEN_POLY", test_consist_C_PLM_HYBGEN_POLY), &
    new_unittest("recon consistency C_MPLM_WA", test_consist_C_MPLM_WA), &
    new_unittest("recon consistency C_EMPLM_WA", test_consist_C_EMPLM_WA), &
    new_unittest("recon consistency C_MPLM_WA_poly", test_consist_C_MPLM_WA_poly), &
    new_unittest("recon consistency C_EMPLM_WA_poly", test_consist_C_EMPLM_WA_poly), &
    new_unittest("recon consistency C_PLM_CWK", test_consist_C_PLM_CWK), &
    new_unittest("recon consistency C_MPLM_CWK", test_consist_C_MPLM_CWK), &
    new_unittest("recon consistency C_EMPLM_CWK", test_consist_C_EMPLM_CWK), &
    new_unittest("recon consistency C_PPM_H4_2018", test_consist_C_PPM_H4_2018), &
    new_unittest("recon consistency C_PPM_H4_2019", test_consist_C_PPM_H4_2019), &
    new_unittest("recon consistency C_PPM_HYBGEN", test_consist_C_PPM_HYBGEN), &
    new_unittest("recon consistency C_PPM_HYBGEN_V1", test_consist_C_PPM_HYBGEN_V1), &
    new_unittest("recon consistency C_PPM_CW", test_consist_C_PPM_CW), &
    new_unittest("recon consistency C_PPM_CWK", test_consist_C_PPM_CWK), &
    new_unittest("recon consistency C_EPPM_CWK", test_consist_C_EPPM_CWK), &
    new_unittest("recon consistency C_PLM_WLS", test_consist_C_PLM_WLS), &
    new_unittest("preserve uniform PCM", test_uniform_PCM), &
    new_unittest("preserve uniform C_PCM", test_uniform_C_PCM), &
    new_unittest("preserve uniform C_PLM_CW", test_uniform_C_PLM_CW), &
    new_unittest("preserve uniform C_PLM_HYBGEN", test_uniform_C_PLM_HYBGEN), &
    new_unittest("preserve uniform C_PLM_HYBGEN_POLY", test_uniform_C_PLM_HYBGEN_POLY), &
    new_unittest("preserve uniform C_MPLM_WA", test_uniform_C_MPLM_WA), &
    new_unittest("preserve uniform C_EMPLM_WA", test_uniform_C_EMPLM_WA), &
    new_unittest("preserve uniform C_MPLM_WA_poly", test_uniform_C_MPLM_WA_poly), &
    new_unittest("preserve uniform C_PLM_CWK", test_uniform_C_PLM_CWK), &
    new_unittest("preserve uniform C_MPLM_CWK", test_uniform_C_MPLM_CWK), &
    new_unittest("preserve uniform C_EMPLM_CWK", test_uniform_C_EMPLM_CWK), &
    new_unittest("preserve uniform C_PPM_H4_2019", test_uniform_C_PPM_H4_2019), &
    new_unittest("preserve uniform C_PPM_H4_2018", test_uniform_C_PPM_H4_2018), &
    new_unittest("preserve uniform C_PPM_HYBGEN", test_uniform_C_PPM_HYBGEN), &
    new_unittest("preserve uniform C_PPM_HYBGEN_V1", test_uniform_C_PPM_HYBGEN_V1), &
    new_unittest("preserve uniform C_PPM_CW", test_uniform_C_PPM_CW), &
    new_unittest("preserve uniform C_PPM_CWK", test_uniform_C_PPM_CWK), &
    new_unittest("preserve uniform C_EPPM_CWK", test_uniform_C_EPPM_CWK), &
    new_unittest("preserve uniform C_PLM_WLS", test_uniform_C_PLM_WLS), &
    new_unittest("unchanged grid C_PCM", test_unchanged_C_PCM), &
    new_unittest("unchanged grid C_PLM_CW", test_unchanged_C_PLM_CW), &
    new_unittest("unchanged grid C_PLM_HYBGEN", test_unchanged_C_PLM_HYBGEN), &
    new_unittest("unchanged grid C_PLM_HYBGEN_POLY", test_unchanged_C_PLM_HYBGEN_POLY), &
    new_unittest("unchanged grid C_PLM_CWK", test_unchanged_C_PLM_CWK), &
    new_unittest("unchanged grid C_MPLM_CWK", test_unchanged_C_MPLM_CWK), &
    new_unittest("unchanged grid C_EMPLM_CWK", test_unchanged_C_EMPLM_CWK), &
    new_unittest("unchanged grid C_PPM_HYBGEN", test_unchanged_C_PPM_HYBGEN), &
    new_unittest("unchanged grid C_PPM_HYBGEN_V1", test_unchanged_C_PPM_HYBGEN_V1), &
    new_unittest("unchanged grid C_PPM_CW", test_unchanged_C_PPM_CW), &
    new_unittest("unchanged grid C_PPM_CWK", test_unchanged_C_PPM_CWK), &
    new_unittest("unchanged grid C_EPPM_CWK", test_unchanged_C_EPPM_CWK), &
    new_unittest("unchanged grid C_PLM_WLS", test_unchanged_C_PLM_WLS), &
    new_unittest("reflection C_PCM", test_reflect_C_PCM), &
    new_unittest("reflection C_PLM_CW", test_reflect_C_PLM_CW), &
    new_unittest("reflection C_PLM_HYBGEN", test_reflect_C_PLM_HYBGEN), &
    new_unittest("reflection C_MPLM_WA", test_reflect_C_MPLM_WA), &
    new_unittest("reflection C_EMPLM_WA", test_reflect_C_EMPLM_WA), &
    new_unittest("reflection C_PLM_CWK", test_reflect_C_PLM_CWK), &
    new_unittest("reflection C_MPLM_CWK", test_reflect_C_MPLM_CWK), &
    new_unittest("reflection C_EMPLM_CWK", test_reflect_C_EMPLM_CWK), &
    new_unittest("reflection C_PPM_CW", test_reflect_C_PPM_CW), &
    new_unittest("reflection C_PPM_HYBGEN", test_reflect_C_PPM_HYBGEN), &
    new_unittest("reflection C_PPM_CWK", test_reflect_C_PPM_CWK), &
    new_unittest("reflection C_EPPM_CWK", test_reflect_C_EPPM_CWK), &
    new_unittest("reflection C_PLM_WLS", test_reflect_C_PLM_WLS), &
    new_unittest("compare PPM_CW <-> PPM_HYBGEN", test_compare_1), &
    new_unittest("compare PPM_CW <-> PPM_HYBGEN OM4", test_compare_2), &
    new_unittest("compare PPM_CW <-> PPM_HYBGEN Extrap", test_compare_3), &
    new_unittest("compare PPM_CW <-> PPM_HYBGEN OM4 bounded", test_compare_4), &
    new_unittest("compare PCM <-> C_PCM", test_compare_5), &
    new_unittest("compare PLM <-> C_MPLM_WA_poly", test_compare_6), &
    new_unittest("compare PLM bounded <-> C_MPLM_WA_poly", test_compare_7), &
    new_unittest("compare PLM <-> C_EMPLM_WA_poly", test_compare_8), &
    new_unittest("compare PLM bounded <-> C_EMPLM_WA_poly", test_compare_9), &
    new_unittest("compare PPM_H4 2018 <-> C_PPM_H4_2018", test_compare_10), &
    new_unittest("compare PPM_H4 2018 bounded <-> C_PPM_H4_2018", test_compare_11), &
    new_unittest("compare PPM_H4 <-> C_PPM_H4_2019", test_compare_12), &
    new_unittest("compare PPM_H4 bounded <-> C_PPM_H4_2019", test_compare_13), &
    new_unittest("compare PLM_HYBGEN bounded <-> C_PLM_hybgen_poly", test_compare_14), &
    new_unittest("compare PPM_HYBGEN bounded <-> C_PPM_hybgen_v1", test_compare_15) ]
end subroutine collect_tests

!> Check the remapping_core_w function for PPM_H4
subroutine test_core_w_ppm_h4(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(remapping_CS) :: CS ! Remapping control structure
  real :: h0(4) ! Source grid thicknesses [H]
  real :: u0(4) ! Source grid values [A]
  real :: h1(3) ! Target grid thicknesses [H]
  real :: u1(3) ! Target grid values [A]
  real :: dx1(4) ! Change in interface position [H]

  call initialize_remapping(CS, 'PPM_H4', answer_date=20190101, h_neglect=h_neglect, h_neglect_edge=h_neglect_edge)

  ! Profile 0: 4 layers of thickness 0.75 and total depth 3, with du/dz=8
  h0 = (/0.75, 0.75, 0.75, 0.75/)
  u0 = (/9., 3., -3., -9./)
  ! Profile 1: 3 layers of thickness 1.0 and total depth 3
  h1 = (/1.0, 1.0, 1.0/)

  call dzFromH1H2(4, h0, 3, h1, dx1)
  call remapping_core_w(CS, 4, h0, u0, 3, dx1, u1)
  call check_real_array(error, u1, (/8.,0.,-8./), more='remapping_core_w() PPM_H4')

  call end_remapping(CS)
end subroutine test_core_w_ppm_h4

!> Check the remapping_core_h function for PPM_H4
subroutine test_core_h_ppm_h4(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(remapping_CS) :: CS ! Remapping control structure
  real :: h0(4) ! Source grid thicknesses [H]
  real :: u0(4) ! Source grid values [A]
  real :: h2(6) ! Target grid thicknesses [H]
  real :: u2(6) ! Target grid values [A]
  real :: u3(3) ! Target grid values [A]
  real :: err_net ! Error in the remapped total [A H]

  call initialize_remapping(CS, 'PPM_H4', force_bounds_in_subcell=.false., answer_date=20190101, &
                            h_neglect=h_neglect, h_neglect_edge=h_neglect_edge)

  ! Profile 0: 4 layers of thickness 0.75 and total depth 3, with du/dz=8
  h0 = (/0.75, 0.75, 0.75, 0.75/)
  u0 = (/9., 3., -3., -9./)
  ! Profile 2: 6 layers of thickness 0.5 and total depth 3
  h2 = (/0.5, 0.5, 0.5, 0.5, 0.5, 0.5/)

  call remapping_core_h(CS, 4, h0, u0, 6, h2, u2, net_err=err_net)
  call check_real_array(error, u2, (/10.,6.,2.,-2.,-6.,-10./), more='remapping_core_h() 2')

  call remapping_core_h(CS, 4, h0, u0, 6, (/.125,.125,.125,.125,.125,.125/), u2, net_err=err_net)
  call check_real_array(error, u2, (/11.5,10.5,9.5,8.5,7.5,6.5/), more='remapping_core_h() 3')

  call remapping_core_h(CS, 4, h0, u0, 3, (/2.25,1.5,1./), u3, net_err=err_net)
  call check_real_array(error, u3, (/3.,-10.5,-12./), more='remapping_core_h() 4')

  call end_remapping(CS)
end subroutine test_core_h_ppm_h4

!> Check the piecewise constant reconstruction
subroutine test_pcm_reconstruction(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: ppoly0_E(3,2) ! Edge values of polynomials [A]
  real :: ppoly0_coefs(3,6) ! Coefficients of polynomials [A]

  ppoly0_E(:,:) = 0.0 ; ppoly0_coefs(:,:) = 0.0
  call PCM_reconstruction(3, (/1.,2.,4./), ppoly0_E, ppoly0_coefs)
  call check_real_array(error, ppoly0_E(:,1), (/1.,2.,4./), more='PCM: left edges')
  call check_real_array(error, ppoly0_E(:,2), (/1.,2.,4./), more='PCM: right edges')
  call check_real_array(error, ppoly0_coefs(:,1), (/1.,2.,4./), more='PCM: P0')
end subroutine test_pcm_reconstruction

!> Check the piecewise linear reconstruction, including its limiters
subroutine test_plm_reconstruction(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: ppoly0_E(3,2) ! Edge values of polynomials [A]
  real :: ppoly0_coefs(3,6) ! Coefficients of polynomials [A]

  ppoly0_E(:,:) = 0.0 ; ppoly0_coefs(:,:) = 0.0

  call PLM_reconstruction(3, (/1.,1.,1./), (/1.,3.,5./), ppoly0_E, ppoly0_coefs, h_neglect)
  call check_real_array(error, ppoly0_E(:,1), (/1.,2.,5./), more='Unlim PLM: left edges')
  call check_real_array(error, ppoly0_E(:,2), (/1.,4.,5./), more='Unlim PLM: right edges')
  call check_real_array(error, ppoly0_coefs(:,1), (/1.,2.,5./), more='Unlim PLM: P0')
  call check_real_array(error, ppoly0_coefs(:,2), (/0.,2.,0./), more='Unlim PLM: P1')

  call PLM_reconstruction(3, (/1.,1.,1./), (/1.,2.,7./), ppoly0_E, ppoly0_coefs, h_neglect)
  call check_real_array(error, ppoly0_E(:,1), (/1.,1.,7./), more='Left lim PLM: left edges')
  call check_real_array(error, ppoly0_E(:,2), (/1.,3.,7./), more='Left lim PLM: right edges')
  call check_real_array(error, ppoly0_coefs(:,1), (/1.,1.,7./), more='Left lim PLM: P0')
  call check_real_array(error, ppoly0_coefs(:,2), (/0.,2.,0./), more='Left lim PLM: P1')

  call PLM_reconstruction(3, (/1.,1.,1./), (/1.,6.,7./), ppoly0_E, ppoly0_coefs, h_neglect)
  call check_real_array(error, ppoly0_E(:,1), (/1.,5.,7./), more='Right lim PLM: left edges')
  call check_real_array(error, ppoly0_E(:,2), (/1.,7.,7./), more='Right lim PLM: right edges')
  call check_real_array(error, ppoly0_coefs(:,1), (/1.,5.,7./), more='Right lim PLM: P0')
  call check_real_array(error, ppoly0_coefs(:,2), (/0.,2.,0./), more='Right lim PLM: P1')

  call PLM_reconstruction(3, (/1.,2.,3./), (/1.,4.,9./), ppoly0_E, ppoly0_coefs, h_neglect)
  call check_real_array(error, ppoly0_E(:,1), (/1.,2.,9./), more='Non-uniform line PLM: left edges')
  call check_real_array(error, ppoly0_E(:,2), (/1.,6.,9./), more='Non-uniform line PLM: right edges')
  call check_real_array(error, ppoly0_coefs(:,1), (/1.,2.,9./), more='Non-uniform line PLM: P0')
  call check_real_array(error, ppoly0_coefs(:,2), (/0.,4.,0./), more='Non-uniform line PLM: P1')
end subroutine test_plm_reconstruction

!> Check the explicit fourth-order edge value estimates on a line and a parabola
subroutine test_h4_edge_values(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: ppoly0_E(5,2) ! Edge values of polynomials [A]

  ppoly0_E(:,:) = 0.0

  call edge_values_explicit_h4(5, (/1.,1.,1.,1.,1./), (/1.,3.,5.,7.,9./), &
                               ppoly0_E, h_neglect=1e-10, answer_date=20190101)
  ! The next two tests currently fail due to roundoff, but pass when given a reasonable tolerance.
  call check_real_array(error, ppoly0_E(:,1), (/0.,2.,4.,6.,8./), more='Line H4: left edges', thr=8.0e-15)
  call check_real_array(error, ppoly0_E(:,2), (/2.,4.,6.,8.,10./), more='Line H4: right edges', thr=1.0e-14)

  call edge_values_explicit_h4(5, (/1.,1.,1.,1.,1./), (/1.,1.,7.,19.,37./), ppoly0_E, &
                               h_neglect=1e-10, answer_date=20190101)
  ! The next two tests are now passing when answer_date >= 20190101, but otherwise only work to roundoff.
  call check_real_array(error, ppoly0_E(:,1), (/3.,0.,3.,12.,27./), more='Parabola H4: left edges', thr=2.7e-14)
  call check_real_array(error, ppoly0_E(:,2), (/0.,3.,12.,27.,48./), more='Parabola H4: right edges', thr=4.8e-14)
end subroutine test_h4_edge_values

!> Check the piecewise parabolic reconstruction on a line, a parabola and with limiting
subroutine test_ppm_reconstruction(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: ppoly0_E(5,2) ! Edge values of polynomials [A]
  real :: ppoly0_coefs(5,6) ! Coefficients of polynomials [A]

  ppoly0_E(:,:) = 0.0 ; ppoly0_coefs(:,:) = 0.0

  ppoly0_E(:,1) = (/0.,2.,4.,6.,8./)
  ppoly0_E(:,2) = (/2.,4.,6.,8.,10./)
  call PPM_reconstruction(5, (/1.,1.,1.,1.,1./), (/1.,3.,5.,7.,9./), ppoly0_E, &
                          ppoly0_coefs, h_neglect, answer_date=20190101)
  call check_real_array(error, ppoly0_coefs(:,1), (/1.,2.,4.,6.,9./), more='Line PPM: P0')
  call check_real_array(error, ppoly0_coefs(:,2), (/0.,2.,2.,2.,0./), more='Line PPM: P1')
  call check_real_array(error, ppoly0_coefs(:,3), (/0.,0.,0.,0.,0./), more='Line PPM: P2')

  ppoly0_E(:,1) = (/0.,0.,3.,12.,27./)
  ppoly0_E(:,2) = (/0.,3.,12.,27.,48./)
  call PPM_reconstruction(5, (/1.,1.,1.,1.,1./), (/0.,1.,7.,19.,37./), ppoly0_E, &
                          ppoly0_coefs, h_neglect, answer_date=20190101)
  call check_real_array(error, ppoly0_E(:,1), (/0.,0.,3.,12.,37./), more='Parabola PPM: left edges')
  call check_real_array(error, ppoly0_E(:,2), (/0.,3.,12.,27.,37./), more='Parabola PPM: right edges')
  call check_real_array(error, ppoly0_coefs(:,1), (/0.,0.,3.,12.,37./), more='Parabola PPM: P0')
  call check_real_array(error, ppoly0_coefs(:,2), (/0.,0.,6.,12.,0./), more='Parabola PPM: P1')
  call check_real_array(error, ppoly0_coefs(:,3), (/0.,3.,3.,3.,0./), more='Parabola PPM: P2')

  ppoly0_E(:,1) = (/0.,0.,6.,10.,15./)
  ppoly0_E(:,2) = (/0.,6.,12.,17.,15./)
  call PPM_reconstruction(5, (/1.,1.,1.,1.,1./), (/0.,5.,7.,16.,15./), ppoly0_E, &
                          ppoly0_coefs, h_neglect, answer_date=20190101)
  call check_real_array(error, ppoly0_E(:,1), (/0.,3.,6.,16.,15./), more='Limits PPM: left edges')
  call check_real_array(error, ppoly0_E(:,2), (/0.,6.,9.,16.,15./), more='Limits PPM: right edges')
  call check_real_array(error, ppoly0_coefs(:,1), (/0.,3.,6.,16.,15./), more='Limits PPM: P0')
  call check_real_array(error, ppoly0_coefs(:,2), (/0.,6.,0.,0.,0./), more='Limits PPM: P1')
  call check_real_array(error, ppoly0_coefs(:,3), (/0.,-3.,3.,0.,0./), more='Limits PPM: P2')
end subroutine test_ppm_reconstruction

!> Find the intersection of a source and target grid and check all of the index and thickness arrays.
!! The arrays that are found are returned so that they can be used in later checks.
subroutine intersect_and_check(error, n0, h0, n1, h1, exp_h_sub, exp_h0_eff, exp_isrc_start, exp_isrc_end, &
                               exp_isrc_max, exp_itgt_start, exp_itgt_end, exp_isub_src, &
                               h_sub, h0_eff, isrc_start, isrc_end, isrc_max, itgt_start, itgt_end, isub_src)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures, if any
  integer, intent(in) :: n0 !< Number of source cells
  real,    intent(in) :: h0(n0) !< Source grid thicknesses [H]
  integer, intent(in) :: n1 !< Number of target cells
  real,    intent(in) :: h1(n1) !< Target grid thicknesses [H]
  real,    intent(in) :: exp_h_sub(n0+n1+1) !< Expected sub-cell thicknesses [H]
  real,    intent(in) :: exp_h0_eff(n0) !< Expected effective source thicknesses [H]
  integer, intent(in) :: exp_isrc_start(n0) !< Expected index of the first sub-cell in each source cell
  integer, intent(in) :: exp_isrc_end(n0) !< Expected index of the last sub-cell in each source cell
  integer, intent(in) :: exp_isrc_max(n0) !< Expected index of the thickest sub-cell in each source cell
  integer, intent(in) :: exp_itgt_start(n1) !< Expected index of the first sub-cell in each target cell
  integer, intent(in) :: exp_itgt_end(n1) !< Expected index of the last sub-cell in each target cell
  integer, intent(in) :: exp_isub_src(n0+n1+1) !< Expected source cell of each sub-cell
  real,    intent(out) :: h_sub(n0+n1+1) !< Sub-cell thicknesses [H]
  real,    intent(out) :: h0_eff(n0) !< Effective source thicknesses [H]
  integer, intent(out) :: isrc_start(n0) !< Index of the first sub-cell in each source cell
  integer, intent(out) :: isrc_end(n0) !< Index of the last sub-cell in each source cell
  integer, intent(out) :: isrc_max(n0) !< Index of the thickest sub-cell in each source cell
  integer, intent(out) :: itgt_start(n1) !< Index of the first sub-cell in each target cell
  integer, intent(out) :: itgt_end(n1) !< Index of the last sub-cell in each target cell
  integer, intent(out) :: isub_src(n0+n1+1) !< Source cell of each sub-cell
  ! Local variables

  call intersect_src_tgt_grids(n0, h0, n1, h1, h_sub, h0_eff, &
                               isrc_start, isrc_end, isrc_max, itgt_start, itgt_end, isub_src)
  call check_real_array(error, h_sub, exp_h_sub, more='h_sub')
  call check_real_array(error, h0_eff, exp_h0_eff, more='h0_eff')
  call check_int_array(error, isrc_start, exp_isrc_start, more='isrc_start')
  call check_int_array(error, isrc_end, exp_isrc_end, more='isrc_end')
  call check_int_array(error, isrc_max, exp_isrc_max, more='isrc_max')
  call check_int_array(error, itgt_start, exp_itgt_start, more='itgt_start')
  call check_int_array(error, itgt_end, exp_itgt_end, more='itgt_end')
  call check_int_array(error, isub_src, exp_isub_src, more='isub_src')
end subroutine intersect_and_check

!> Remap a column from a source grid to a sub-grid, and optionally on to a target grid, with
!! a PLM reconstruction, and check the results.
subroutine plm_sub_grid_and_check(error, n0, h0, u0, n1, h1, h_sub, h0_eff, isrc_start, isrc_end, isrc_max, &
                                  isub_src, itgt_start, itgt_end, exp_u_sub, check_om4, exp_u1)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures, if any
  integer, intent(in) :: n0 !< Number of source cells
  real,    intent(in) :: h0(n0) !< Source grid thicknesses [H]
  real,    intent(in) :: u0(n0) !< Source grid values [A]
  integer, intent(in) :: n1 !< Number of target cells
  real,    intent(in) :: h1(n1) !< Target grid thicknesses [H]
  real,    intent(in) :: h_sub(n0+n1+1) !< Sub-cell thicknesses [H]
  real,    intent(in) :: h0_eff(n0) !< Effective source thicknesses [H]
  integer, intent(in) :: isrc_start(n0) !< Index of the first sub-cell in each source cell
  integer, intent(in) :: isrc_end(n0) !< Index of the last sub-cell in each source cell
  integer, intent(in) :: isrc_max(n0) !< Index of the thickest sub-cell in each source cell
  integer, intent(in) :: isub_src(n0+n1+1) !< Source cell of each sub-cell
  integer, intent(in) :: itgt_start(n1) !< Index of the first sub-cell in each target cell
  integer, intent(in) :: itgt_end(n1) !< Index of the last sub-cell in each target cell
  real,    intent(in) :: exp_u_sub(n0+n1+1) !< Expected sub-cell values [A]
  logical, intent(in) :: check_om4 !< If true, also check the OM4 version of the remapping to sub-cells
  real, optional, intent(in) :: exp_u1(n1) !< If present, the expected target grid values [A]
  ! Local variables
  real :: ppoly0_E(n0,2) ! Edge values of polynomials [A]
  real :: ppoly0_coefs(n0,2) ! Coefficients of polynomials [A]
  real :: u_sub(n0+n1+1) ! Sub-cell values [A]
  real :: uh_sub(n0+n1+1) ! Sub-cell integrals [A H]
  real :: u1(n1) ! Target grid values [A]
  real :: u02_err ! Error in remapping [A]

  call PLM_reconstruction(n0, h0, u0, ppoly0_E, ppoly0_coefs, h_neglect)
  call PLM_boundary_extrapolation(n0, h0, u0, ppoly0_E, ppoly0_coefs, h_neglect)

  if (check_om4) then
    call remap_src_to_sub_grid_om4(n0, h0, u0, ppoly0_E, ppoly0_coefs, &
                                   n1, h_sub, h0_eff, isrc_start, isrc_end, isrc_max, isub_src, &
                                   INTEGRATION_PLM, .false., u_sub, uh_sub, u02_err)
    call check_real_array(error, u_sub, exp_u_sub, more='u_sub om4')
  endif
  call remap_src_to_sub_grid(n0, h0, u0, ppoly0_E, ppoly0_coefs, &
                             n1, h_sub, isrc_start, isrc_end, isrc_max, isub_src, &
                             INTEGRATION_PLM, .false., u_sub, uh_sub, u02_err)
  call check_real_array(error, u_sub, exp_u_sub, more='u_sub')

  if (present(exp_u1)) then
    call remap_sub_to_tgt_grid(n0, n1, h1, h_sub, u_sub, uh_sub, itgt_start, itgt_end, &
                               .false., .false., .false., u1, u02_err)
    call check_real_array(error, u1, exp_u1, more='u1')
    call remap_sub_to_tgt_grid(n0, n1, h1, h_sub, u_sub, uh_sub, itgt_start, itgt_end, &
                               .true., .false., .false., u1, u02_err)
    call check_real_array(error, u1, exp_u1, more='u1.b')
  endif
end subroutine plm_sub_grid_and_check

!> Check the intersection of grids with n0=2, n1=3, uniform grids with one extra target layer and no
!! implicitly-vanished interior sub-layers.
subroutine test_intersect_1(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: h_sub(6), h0_eff(2) ! Sub-cell and effective source thicknesses [H]
  integer :: isrc_start(2), isrc_end(2), isrc_max(2), itgt_start(3), itgt_end(3), isub_src(6) ! Indices

  ! h_src =     |       3        |        3       |
  ! h_tgt =     |     2    |     2     |    2     |
  ! h_sub =     |0|   2    |  1  |  1  |    2   |0|
  ! isrc_start  |1               |  4             |
  ! isrc_end    |             3  |          5     |
  ! isrc_max    |     2          |          5     |
  ! itgt_start  |1         |  3        |    5     |
  ! itgt_end    |     2    |        4  |         6|
  ! isub_src    |1|   1    |  1  |  2  |    2   |2|
  call intersect_and_check(error, 2, (/3., 3./), 3, (/2., 2., 2./), &
                           (/0.,2.,1.,1.,2.,0./), (/3.,3./), (/1,4/), (/3,5/), (/2,5/), &
                           (/1,3,5/), (/2,4,6/), (/1,1,1,2,2,2/), &
                           h_sub, h0_eff, isrc_start, isrc_end, isrc_max, itgt_start, itgt_end, isub_src)
end subroutine test_intersect_1

!> Check the intersection of grids with n0=3, n1=2, which reverses test 1 with more source than target layers.
subroutine test_intersect_2(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: h_sub(6), h0_eff(3) ! Sub-cell and effective source thicknesses [H]
  integer :: isrc_start(3), isrc_end(3), isrc_max(3), itgt_start(2), itgt_end(2), isub_src(6) ! Indices

  ! h_src =     |    2    |     2     |    2    |
  ! h_tgt =     |      3        |        3      |
  ! h_sub =     |0|  2    |  1  |  1  |    2  |0|
  ! isrc_start  |1        |  3        |    5    |
  ! isrc_end    |    2    |        4  |    5    |
  ! isrc_max    |    2    |        4  |    5    |
  ! itgt_start  |1              |  4            |
  ! itgt_end    |            3  |              6|
  ! isub_src    |1|  1    |  2  |  2  |    3  |3|
  call intersect_and_check(error, 3, (/2., 2., 2./), 2, (/3., 3./), &
                           (/0.,2.,1.,1.,2.,0./), (/2.,2.,2./), (/1,3,5/), (/2,4,5/), (/2,4,5/), &
                           (/1,4/), (/3,6/), (/1,1,2,2,3,3/), &
                           h_sub, h0_eff, isrc_start, isrc_end, isrc_max, itgt_start, itgt_end, isub_src)
end subroutine test_intersect_2

!> Check the intersection of grids with n0=2, n1=3 with aligned interfaces that lead to
!! implicitly-vanished interior sub-layers, and the remapping via the sub-grid.
subroutine test_intersect_3(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: h_sub(6), h0_eff(2) ! Sub-cell and effective source thicknesses [H]
  integer :: isrc_start(2), isrc_end(2), isrc_max(2), itgt_start(3), itgt_end(3), isub_src(6) ! Indices
  real :: h0(2), u0(2), h1(3) ! Source grid thicknesses [H], source values [A] and target thicknesses [H]

  u0 =         (/     2.    ,          5.         /)
  h0 =         (/     2.    ,          4.         /)
  h1 =         (/     2.    ,     2.   ,    2.    /)
  ! h_src =     |<-   2   ->|<-        4        ->|
  ! h_tgt =     |<-   2   ->|<-   2  ->|<-  2   ->|
  ! h_sub =    |0|<-  2  ->|0|<-  2  ->|<-  2  ->|0|
  ! isrc_start  |1          |3                    |
  ! isrc_end    |     2     |               5     |
  ! isrc_max    |     2     |               5     |
  ! itgt_start  |1          |     4    |    5     |
  ! itgt_end    |            3|   4    |         6|
  ! isub_src    |1|   1     |2|   2    |    2   |2|
  call intersect_and_check(error, 2, h0, 3, h1, &
                           (/0.,2.,0.,2.,2.,0./), (/2.,4./), (/1,3/), (/2,5/), (/2,5/), &
                           (/1,4,5/), (/3,4,6/), (/1,1,2,2,2,2/), &
                           h_sub, h0_eff, isrc_start, isrc_end, isrc_max, itgt_start, itgt_end, isub_src)
  ! h_src =     |<-   2   ->|<-        4        ->|
  ! h_sub =    |0|<-  2  ->|0|<-  2  ->|<-  2  ->|0|
  ! u_src =     |     2     |          5          |
  !  edge =     |1         3|3                   7|
  ! u_sub =    |1|    2    |3|    4    |    6    |7|
  ! u_tgt =     |     2     |     4    |    6     |
  call plm_sub_grid_and_check(error, 2, h0, u0, 3, h1, h_sub, h0_eff, isrc_start, isrc_end, isrc_max, &
                              isub_src, itgt_start, itgt_end, (/1.,2.,3.,4.,6.,7./), .true., (/2.,4.,6./))
end subroutine test_intersect_3

!> Check the intersection of grids with n0=2, n1=3 with an incomplete target column, sum(h_tgt)<sum(h_src),
!! which is useful for diagnostics, and the remapping to the sub-grid.
subroutine test_intersect_4(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: h_sub(6), h0_eff(2) ! Sub-cell and effective source thicknesses [H]
  integer :: isrc_start(2), isrc_end(2), isrc_max(2), itgt_start(3), itgt_end(3), isub_src(6) ! Indices
  real :: h0(2), u0(2), h1(3) ! Source grid thicknesses [H], source values [A] and target thicknesses [H]

  u0 =         (/     2.    ,           5.         /)
  h0 =         (/     2.    ,           4.         /)
  h1 =         (/     2.    ,     2.   ,   1. /)
  ! h_src =     |<-   2   ->|<-         4         ->|
  ! h_tgt =     |<-   2   ->|<-   2   ->|< 1 >|
  ! h_sub =    |0|<-  2  ->|0|<-  2   ->|< 1 >|< 1 >|
  ! isrc_start  |1          |3                      |
  ! isrc_end    |     2     |                    6  |
  ! isrc_max    |     2     |     4                 |
  ! itgt_start  |1          |     4     |  5  |
  ! itgt_end    |          3|     4     |  5  |
  ! isub_src   |1|    1    |2|    2     |  2  |  2  |
  call intersect_and_check(error, 2, h0, 3, h1, &
                           (/0.,2.,0.,2.,1.,1./), (/2.,3./), (/1,3/), (/2,6/), (/2,4/), &
                           (/1,4,5/), (/3,4,5/), (/1,1,2,2,2,2/), &
                           h_sub, h0_eff, isrc_start, isrc_end, isrc_max, itgt_start, itgt_end, isub_src)
  ! h_src =     |<-   2   ->|<-       4         ->|
  ! h_sub =     |0|<- 2   ->|0|<- 2 ->|<-1->|<-1->|
  ! u_src =     |     2     |         5           |
  !  edge =     |1         3|3                   7|
  ! u_sub =     |1|   2     |3|   4   | 5.5 | 6.5 |
  call plm_sub_grid_and_check(error, 2, h0, u0, 3, h1, h_sub, h0_eff, isrc_start, isrc_end, isrc_max, &
                              isub_src, itgt_start, itgt_end, (/1.,2.,3.,4.,5.5,6.5/), .false.)
end subroutine test_intersect_4

!> Check the intersection of grids with n0=3, n1=2 where the target column exceeds the source column,
!! sum(h_tgt)>sum(h_src), which is useful for diagnostics, and the remapping via the sub-grid.
subroutine test_intersect_5(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: h_sub(6), h0_eff(3) ! Sub-cell and effective source thicknesses [H]
  integer :: isrc_start(3), isrc_end(3), isrc_max(3), itgt_start(2), itgt_end(2), isub_src(6) ! Indices
  real :: h0(3), u0(3), h1(2) ! Source grid thicknesses [H], source values [A] and target thicknesses [H]

  u0 =         (/     2.    ,     4.   ,  5.5 /)
  h0 =         (/     2.    ,     2.   ,   1. /)
  h1 =         (/     2.    ,           4.         /)
  ! h_src =     |<-   2   ->|<-   2   ->|< 1 >|
  ! h_tgt =     |<-   2   ->|<-         4         ->|
  ! h_sub =    |0|<-  2  ->|0|<-  2   ->|< 1 >|< 1 >|
  ! isrc_start  |1          |3          |  5  |
  ! isrc_end    |     2     |     4     |  5  |
  ! isrc_max    |     2     |     4     |  5  |
  ! itgt_start  |1          |     4                 |
  ! itgt_end    |            3|                6  |
  ! isub_src    |1|   1     |2|  2    |  3  |  3  |
  call intersect_and_check(error, 3, h0, 2, h1, &
                           (/0.,2.,0.,2.,1.,1./), (/2.,2.,1./), (/1,3,5/), (/2,4,5/), (/2,4,5/), &
                           (/1,4/), (/3,6/), (/1,1,2,2,3,3/), &
                           h_sub, h0_eff, isrc_start, isrc_end, isrc_max, itgt_start, itgt_end, isub_src)
  ! h_src =     |<-   2   ->|<-   2   ->|< 1 >|
  ! h_sub =    |0|<-  2  ->|0|<-  2   ->|< 1 >|< 1 >|
  ! u_src =     |     2     |     4     | 5.5 |
  !  edge =     |1         3|3         5|5   6|
  ! u_sub =    |1|   2     |3|    4     | 5.5 |  6  |
  ! u_tgt =     |     2     |          4 7/8        |
  call plm_sub_grid_and_check(error, 3, h0, u0, 2, h1, h_sub, h0_eff, isrc_start, isrc_end, isrc_max, &
                              isub_src, itgt_start, itgt_end, (/1.,2.,3.,4.,5.5,6./), .true., (/2.,4.875/))
end subroutine test_intersect_5

!> Check the intersection of grids with n0=3, n1=5 where the source and target both have vanished
!! layers, and the remapping via the sub-grid.
subroutine test_intersect_6(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: h_sub(9), h0_eff(3) ! Sub-cell and effective source thicknesses [H]
  integer :: isrc_start(3), isrc_end(3), isrc_max(3), itgt_start(5), itgt_end(5), isub_src(9) ! Indices
  real :: h0(3), u0(3), h1(5) ! Source grid thicknesses [H], source values [A] and target thicknesses [H]

  u0 =         (/        2.       ,3.,        4.        /)
  h0 =         (/        2.       ,0.,        2.        /)
  h1 =         (/   1.  ,0.,  1.  ,0.,        2.        /)
  ! h_src =     |<-      2      ->|0|<-       2       ->|
  ! h_tgt =     |<- 1 ->|0|<- 1 ->|0|<-       2       ->|
  ! h_sub =    |0|< 1 ->|0|< 1 >|0|0|0|<-     2      ->|0|
  ! isrc_start  |1                |5|6                  |
  ! isrc_end    |            4    |5|         8         |
  ! isrc_max    |            4    |5|         8         |
  ! itgt_start  |1      |3|  4    |7|         8         |
  ! itgt_end    |   2   |3|      6|7|                  9|
  ! isub_src   |1|  1   |1|  1  |2|3|3|       3        |3|
  call intersect_and_check(error, 3, h0, 5, h1, &
                           (/0.,1.,0.,1.,0.,0.,0.,2.,0./), (/2.,0.,2./), (/1,5,6/), (/4,5,8/), (/4,5,8/), &
                           (/1,3,4,7,8/), (/2,3,6,7,9/), (/1,1,1,1,2,3,3,3,3/), &
                           h_sub, h0_eff, isrc_start, isrc_end, isrc_max, itgt_start, itgt_end, isub_src)
  ! h_src =     |<-      2      ->|0|<-       2       ->|
  ! h_sub =    |0|< 1 ->|0|< 1 >|0|0|0|<-     2      ->|0|
  ! u_src =     |        2        |3|         4         |
  !  edge =     |1               3|3|3                 5|
  ! u_sub =    |1| 1.5  |2| 2.5 |3|3|3|       4        |5|
  ! h_tgt =     |<- 1 ->|0|<- 1 ->|0|<-       2       ->|
  ! u_tgt =     |  1.5  |2|  2.5  |3|         4         |
  call plm_sub_grid_and_check(error, 3, h0, u0, 5, h1, h_sub, h0_eff, isrc_start, isrc_end, isrc_max, &
                              isub_src, itgt_start, itgt_end, (/1.,1.5,2.,2.5,3.,3.,3.,4.,5./), .true., &
                              (/1.5,2.,2.5,3.,4./))
end subroutine test_intersect_6

!> The reconstructions of the cells at the top and bottom of a column are PCM unless boundary extrapolation is turned
!! on, in which case they are extended from the cells next to them.  A profile that is linear in depth on a column with
!! cells of different thicknesses is then reproduced exactly when it is remapped to a coarser grid, which spans the
!! boundary cells, but is not reproduced exactly without the extrapolation.
subroutine test_boundary_extrapolation(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(remapping_CS) :: CS ! Remapping control structure
  real :: h0(6) ! Source grid thicknesses [H]
  real :: h1(6) ! Target grid thicknesses [H]
  real :: u0(6) ! Source grid values, the means of 2 + z/2 in the cells [A]
  real :: u1(6) ! Target grid values [A]
  real :: u_ref(6) ! The means of 2 + z/2 in the target cells [A]
  real :: z ! The depth of the top of a cell [H]
  character(len=12) :: schemes(5) ! The remapping schemes that have a boundary extrapolation option
  real :: tot0, tot1 ! The integrals of the profile on the source and target grids [A H]
  integer :: k, n ! Indices of cells and schemes

  schemes = [character(len=12) :: "PLM", "PLM_HYBGEN", "PPM_H4", "PPM_IH4", "PQM_IH4IH3"]
  h0 = [1., 2., 1., 3., 2., 1.]
  ! The first and last target cells are within the first and last source cells
  h1 = [0.5, 2.5, 2.0, 2.0, 2.5, 0.5]
  z = 0.0
  do k = 1, 6 ; u0(k) = 2.0 + 0.5*(z + 0.5*h0(k)) ; z = z + h0(k) ; enddo
  z = 0.0
  do k = 1, 6 ; u_ref(k) = 2.0 + 0.5*(z + 0.5*h1(k)) ; z = z + h1(k) ; enddo
  do n = 1, 5
    call initialize_remapping(CS, trim(schemes(n)), boundary_extrapolation=.true., answer_date=99991231, &
                              h_neglect=1.e-17, h_neglect_edge=1.e-17)
    call remapping_core_h(CS, 6, h0, u0, 6, h1, u1)
    call check_real_array(error, u1, u_ref, thr=1.0e-12, &
                          more=trim(schemes(n))//": linear profile with boundary extrapolation")
    call end_remapping(CS)
    call initialize_remapping(CS, trim(schemes(n)), boundary_extrapolation=.false., answer_date=99991231, &
                              h_neglect=1.e-17, h_neglect_edge=1.e-17)
    call remapping_core_h(CS, 6, h0, u0, 6, h1, u1)
    ! The first target cell spans the first source cell, which has the uniform value that is the mean
    call check(error, abs(u1(1) - u_ref(1)) > 1.0e-3, .true., &
               more=trim(schemes(n))//": the boundary cell is not linear without extrapolation")
    call check_real(error, u1(3), u_ref(3), thr=1.0e-12, &
                    more=trim(schemes(n))//": interior cell without extrapolation")
    call end_remapping(CS)
  enddo

  ! With the hybgen WENO reconstruction and the sixth order edge values, whose reconstructions do not reproduce a linear
  ! profile on this small column, the extrapolation of the boundary cells keeps the integral of the column and does
  ! not create values outside the range of the profile, which is 2 at the top and 7 at the bottom.
  do n = 1, 2
    call initialize_remapping(CS, merge("WENO_HYBGEN", "PQM_IH6IH5 ", n == 1), boundary_extrapolation=.true., &
                              answer_date=99991231, h_neglect=1.e-17, h_neglect_edge=1.e-17)
    call remapping_core_h(CS, 6, h0, u0, 6, h1, u1)
    tot0 = sum(h0*u0) ; tot1 = sum(h1*u1)
    call check_real(error, tot1, tot0, thr=1.0e-12*tot0, more="extrapolated boundaries conserve, scheme "//to_string(n))
    call check(error, (minval(u1) >= 2.0 - 1.0e-12) .and. (maxval(u1) <= 7.0 + 1.0e-12), .true., &
               more="extrapolated boundaries stay within the range of the profile, scheme "//to_string(n))
    call end_remapping(CS)
  enddo
end subroutine test_boundary_extrapolation

!> Initializing a control structure that already has a reconstruction class replaces the class, and gives the same
!! remapping as a new control structure.  Checking the reconstructions and the remapping does not change the results.
subroutine test_scheme_change(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(remapping_CS) :: CS, CS_new, CS_chk ! Remapping control structures
  real :: h0(5), u0(5) ! Source grid thicknesses [H] and values [A]
  real :: h1(4) ! Target grid thicknesses [H]
  real :: u1(4), u_new(4), u_chk(4), u_w(4) ! Target grid values [A]
  real :: dx(5) ! The changes in the interface positions from the source to the target grid [H]

  h0 = [1.0, 2.0, 1.0, 3.0, 2.0] ; u0 = [3.0, 1.0, 4.0, 1.0, 5.0]
  h1 = [1.5, 2.5, 3.0, 2.0]
  call initialize_remapping(CS, "C_PLM_CW", answer_date=99991231, h_neglect=1.e-17, h_neglect_edge=1.e-17, nk=5)
  call initialize_remapping(CS, "C_PPM_CW", answer_date=99991231, h_neglect=1.e-17, h_neglect_edge=1.e-17, nk=5)
  call initialize_remapping(CS_new, "C_PPM_CW", answer_date=99991231, h_neglect=1.e-17, h_neglect_edge=1.e-17, nk=5)
  call initialize_remapping(CS_chk, "PPM_H4", answer_date=99991231, h_neglect=1.e-17, h_neglect_edge=1.e-17, &
                            check_reconstruction=.true., check_remapping=.true.)
  call remapping_core_h(CS, 5, h0, u0, 4, h1, u1)
  call remapping_core_h(CS_new, 5, h0, u0, 4, h1, u_new)
  call check_real_array(error, u1, u_new, thr=0.0, more="the replaced scheme gives the same result as a new one")
  call check_real(error, sum(h1*u1), sum(h0*u0), thr=1.0e-12*sum(h0*u0), more="the remapping conserves")
  call end_remapping(CS) ; call end_remapping(CS_new)

  call initialize_remapping(CS, "PPM_H4", answer_date=99991231, h_neglect=1.e-17, h_neglect_edge=1.e-17)
  call remapping_core_h(CS, 5, h0, u0, 4, h1, u1)
  call remapping_core_h(CS_chk, 5, h0, u0, 4, h1, u_chk)
  call check_real_array(error, u_chk, u1, thr=0.0, more="checking the reconstruction and remapping changes nothing")
  ! The target interfaces are at 0, 1.5, 4, 7 and 9, and the source interfaces at 0, 1, 3, 4 and 7
  dx = [0.0, 0.5, 1.0, 3.0, 2.0]
  call remapping_core_w(CS_chk, 5, h0, u0, 4, dx, u_w)
  call check_real_array(error, u_w, u1, thr=1.0e-12, more="remapping by interface motion agrees with a grid")
  call end_remapping(CS) ; call end_remapping(CS_chk)
end subroutine test_scheme_change

!> The older logical argument for the answers sets the date of the expressions that are used to the last day of 2018
!! or the first day of 2019.
subroutine test_answers_2018(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(remapping_CS) :: CS ! Remapping control structure

  call initialize_remapping(CS, "PPM_IH4", answers_2018=.true.)
  call check(error, CS%answer_date, 20181231, more="answers_2018 true gives the last day of 2018")
  call remapping_set_param(CS, answers_2018=.false.)
  call check(error, CS%answer_date, 20190101, more="answers_2018 false gives the first day of 2019")
  call end_remapping(CS)
end subroutine test_answers_2018

!> Check PLM remapping to grids that cut off or extend the source column, with vanished layers
!! in the source, and with and without the OM4 treatment of the bottom layer.
subroutine test_plm_remap_vanished(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(remapping_CS) :: CS ! Remapping control structure
  real :: u2(2) ! Target grid values [A]

  call initialize_remapping(CS, 'PLM', force_bounds_in_subcell=.false., answer_date=20190101, &
                            h_neglect=h_neglect, h_neglect_edge=h_neglect_edge)

  ! Remapping to just the two interior layers yields the same values as u_src(2:3)
  call remapping_set_param(CS, om4_remap_via_sub_cells=.true.)
  call remapping_core_h(CS, 4, (/0.,1.,1.,0./), (/5.,4.,2.,1./), 2, (/1.,1./), u2)
  call check_real_array(error, u2, (/4.,2./), more='PLM: remapped  h=0110->h=11 om4')
  call remapping_set_param(CS, om4_remap_via_sub_cells=.false.)
  call remapping_core_h(CS, 4, (/0.,1.,1.,0./), (/5.,4.,2.,1./), 2, (/1.,1./), u2)
  call check_real_array(error, u2, (/4.,2./), more='PLM: remapped  h=0110->h=11')

  ! Remapping to two layers that are deeper. For the bottom layer of thickness 4,
  ! the first 1/4 has average 2, the remaining 3/4 has the bottom edge value or 1
  ! yielding an average of 1.25
  call remapping_set_param(CS, om4_remap_via_sub_cells=.true.)
  call remapping_core_h(CS, 4, (/0.,1.,1.,0./), (/5.,4.,2.,1./), 2, (/1.,4./), u2)
  call check_real_array(error, u2, (/4.,1.25/), more='PLM: remapped  h=0110->h=14 om4')
  call remapping_set_param(CS, om4_remap_via_sub_cells=.false.)
  call remapping_core_h(CS, 4, (/0.,1.,1.,0./), (/5.,4.,2.,1./), 2, (/1.,4./), u2)
  call check_real_array(error, u2, (/4.,1.25/), more='PLM: remapped  h=0110->h=14')

  ! Remapping to two layers with lowest layer not reach the bottom.
  ! Here, the bottom layer samples top half of source yeilding 2.5.
  ! Note: OM4 used the value as if the target layer was the same thickness as source, so the OM4 value of 2.0 below
  ! is the mean of the whole third source layer and not of its top half (2.5).  This
  ! is a deficiency of the OM4 remapping via sub-cells that is kept for reproducing old answers; the expected value
  ! was obtained by hand from this description of the algorithm.
  call remapping_set_param(CS, om4_remap_via_sub_cells=.true.)
  call remapping_core_h(CS, 4, (/0.,4.,4.,0./), (/5.,4.,2.,1./), 2, (/4.,2./), u2)
  call check_real_array(error, u2, (/4.,2./), more='PLM: remapped  h=0440->h=42 om4 (with known bug)')
  call remapping_set_param(CS, om4_remap_via_sub_cells=.false.)
  call remapping_core_h(CS, 4, (/0.,4.,4.,0./), (/5.,4.,2.,1./), 2, (/4.,2./), u2)
  call check_real_array(error, u2, (/4.,2.5/), more='PLM: remapped  h=0440->h=42')

  ! Remapping to two layers with no layers sampling the bottom source layer
  ! The first layer samples the top half of u1, yielding 4.5
  ! The second layer samples the next quarter of u1, yielding 3.75
  call remapping_set_param(CS, om4_remap_via_sub_cells=.true.)
  call remapping_core_h(CS, 4, (/0.,5.,5.,0./), (/5.,4.,2.,1./), 2, (/2.,2./), u2)
  call check_real_array(error, u2, (/4.5,3.5/), more='PLM: remapped  h=0880->h=21 om4 (with known bug)')
  call remapping_set_param(CS, om4_remap_via_sub_cells=.false.)
  call remapping_core_h(CS, 4, (/0.,4.,4.,0./), (/5.,4.,2.,1./), 2, (/2.,1./), u2)
  call check_real_array(error, u2, (/4.5,3.75/), more='PLM: remapped  h=0440->h=21')

  call end_remapping(CS)
end subroutine test_plm_remap_vanished

!> Check PLM remapping of a column with vanished layers at the top and bottom to various grids
!! using the current algorithm.
subroutine test_plm_remap_profile(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call plm_remap_profile(error, .false.)
end subroutine test_plm_remap_profile

!> Check PLM remapping of a column with vanished layers at the top and bottom to various grids
!! using the OM4 algorithm for remapping via sub-cells.
subroutine test_plm_remap_profile_om4(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call plm_remap_profile(error, .true.)
end subroutine test_plm_remap_profile_om4

!> Check PLM remapping of a column with 8 layers, of which 1 at the top and 2 at the bottom are
!! vanished, and the rest have thickness 1.0, for a total depth of 5, with u(z) = 1 + z.
subroutine plm_remap_profile(error, om4)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  logical, intent(in) :: om4 !< If true, use the OM4 algorithm for remapping via sub-cells
  ! Local variables
  type(remapping_CS) :: CS ! Remapping control structure
  real :: h0(8) ! Source grid thicknesses [H]
  real :: u0(8) ! Source grid values [A]
  real :: u1(8) ! Target grid values [A]
  character(len=4) :: om4_tag ! Generated label

  h0 = (/0.0, 1.0, 1.0, 1.0, 1.0, 1.0, 0.0, 0.0/)
  u0 = (/1.0, 1.5, 2.5, 3.5, 4.5, 5.5, 6.0, 6.0/)

  call initialize_remapping(CS, 'PLM', answer_date=99990101, h_neglect=1.e-17, h_neglect_edge=1.e-2)

  if (om4) then
    call remapping_set_param(CS, om4_remap_via_sub_cells=.true.)
    om4_tag(:) = ' om4'
  else
    call remapping_set_param(CS, om4_remap_via_sub_cells=.false.)
    om4_tag(:) = '    '
  endif

  ! Unchanged grid
  call remapping_core_h( CS, 8, h0, u0, 8, [0.,1.,1.,1.,1.,1.,0.,0.], u1)
  call check_real_array(error, u1, (/1.0,1.5,2.5,3.5,4.5,5.5,6.0,6.0/), &
                        more='PLM: remapped  h=01111100->h=01111100'//om4_tag)

  ! Removing vanished layers (unchanged values for non-vanished layers, layer centers 0.5, 1.5, 2.5, 3.5, 4.5)
  call remapping_core_h( CS, 8, h0, u0, 5, [1.,1.,1.,1.,1.], u1(1:5))
  call check_real_array(error, u1(1:5), (/1.5,2.5,3.5,4.5,5.5/), more='PLM: remapped  h=01111100->h=11111'//om4_tag)

  ! Remapping to variable thickness layers (layer centers 0.25, 1.0, 2.25, 4.0)
  call remapping_core_h( CS, 8, h0, u0, 4, [0.5,1.,1.5,2.], u1(1:4))
  call check_real_array(error, u1(1:4), (/1.25,2.,3.25,5./), more='PLM: remapped  h=01111100->h=h1t2'//om4_tag)

  ! Remapping to variable thickness + vanished layers (layer centers 0.25, 1.0, 1.5, 2.25, 4.0)
  call remapping_core_h( CS, 8, h0, u0, 6, [0.5,1.,0.,1.5,2.,0.], u1(1:6))
  call check_real_array(error, u1(1:6), (/1.25,2.,2.5,3.25,5.,6./), more='PLM: remapped  h=01111100->h=h10t20'//om4_tag)

  ! Remapping to deeper water column (layer centers 0.75, 2.25, 3., 5., 8.)
  call remapping_core_h( CS, 8, h0, u0, 5, [1.5,1.5,0.,4.,2.], u1(1:5))
  call check_real_array(error, u1(1:5), (/1.75,3.25,4.,5.5,6./), more='PLM: remapped  h=01111100->h=tt02'//om4_tag)

  ! Remapping to slightly shorter water column (layer centers 0.5, 1.5, 2.5,, 3.5, 4.25)
  call remapping_core_h( CS, 8, h0, u0, 5, [1.,1.,1.,1.,0.5], u1(1:5))
  if (.not.om4) then
    call check_real_array(error, u1(1:5), (/1.5,2.5,3.5,4.5,5.25/), more='PLM: remapped  h=01111100->h=1111h')
  else
    call check_real_array(error, u1(1:5), (/1.5,2.5,3.5,4.5,5.5/), &
                          more='PLM: remapped  h=01111100->h=1111h om4 (known bug)')
  endif

  ! Remapping to much shorter water column (layer centers 0.25, 0.5, 1.)
  call remapping_core_h( CS, 8, h0, u0, 3, [0.5,0.,1.], u1(1:3))
  if (.not.om4) then
    call check_real_array(error, u1(1:3), (/1.25,1.5,2./), more='PLM: remapped  h=01111100->h=h01')
  else
    call check_real_array(error, u1(1:3), (/1.25,1.5,1.875/), more='PLM: remapped  h=01111100->h=h01 om4 (known bug)')
  endif

  call end_remapping(CS)
end subroutine plm_remap_profile

!> Check that interpolate_column() produces the correct answer for a series of test cases.
subroutine test_interpolate_column(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_interp(error, 'Identity: 3 layer', &
                    3, (/1.,2.,3./), (/1.,2.,3.,4./), &
                    3, (/1.,2.,3./), (/1.,2.,3.,4./) )

  call check_interp(error, 'A: 3 layer to 2', &
                    3, (/1.,1.,1./), (/1.,2.,3.,4./), &
                    2, (/1.5,1.5/), (/1.,2.5,4./) )

  call check_interp(error, 'B: 2 layer to 3', &
                    2, (/1.5,1.5/), (/1.,4.,7./), &
                    3, (/1.,1.,1./), (/1.,3.,5.,7./) )

  call check_interp(error, 'C: 3 layer (vanished middle) to 2', &
                    3, (/1.,0.,2./), (/1.,2.,2.,3./), &
                    2, (/1.,2./), (/1.,2.,3./) )

  call check_interp(error, 'D: 3 layer (deep) to 3', &
                    3, (/1.,2.,3./), (/1.,2.,4.,7./), &
                    2, (/2.,2./), (/1.,3.,5./) )

  call check_interp(error, 'E: 3 layer to 3 (deep)', &
                    3, (/1.,2.,4./), (/1.,2.,4.,8./), &
                    3, (/2.,3.,4./), (/1.,3.,6.,8./) )

  call check_interp(error, 'F: 3 layer to 4 with vanished top/botton', &
                    3, (/1.,2.,4./), (/1.,2.,4.,8./), &
                    4, (/0.,2.,5.,0./), (/0.,1.,3.,8.,0./) )

  call check_interp(error, 'Fs: 3 layer to 4 with vanished top/botton (shallow)', &
                    3, (/1.,2.,4./), (/1.,2.,4.,8./), &
                    4, (/0.,2.,4.,0./), (/0.,1.,3.,7.,0./) )

  call check_interp(error, 'Fd: 3 layer to 4 with vanished top/botton (deep)', &
                    3, (/1.,2.,4./), (/1.,2.,4.,8./), &
                    4, (/0.,2.,6.,0./), (/0.,1.,3.,8.,0./) )

  ! The bottom of the destination column is at the bottom of the source column, where the source layer has vanished, so
  ! the value is the mean of the values at the two interfaces of the vanished layer.
  call check_interp(error, 'G: 3 layer with a vanished bottom to 2', &
                    3, (/1.,2.,0./), (/1.,2.,4.,9./), &
                    2, (/1.,2./), (/1.,2.,6.5/) )
end subroutine test_interpolate_column

!> Check that interpolate_column() produces the right answer and add any failure to the accumulated errors
subroutine check_interp(error, msg, nsrc, h_src, u_src, ndest, h_dest, u_true)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures, if any
  character(len=*),         intent(in) :: msg    !< Message to label test
  integer,                  intent(in) :: nsrc   !< Number of source cells
  real, dimension(nsrc),    intent(in) :: h_src  !< Thickness of source cells [H]
  real, dimension(nsrc+1),  intent(in) :: u_src  !< Values at source cell interfaces [A]
  integer,                  intent(in) :: ndest  !< Number of destination cells
  real, dimension(ndest),   intent(in) :: h_dest !< Thickness of destination cells [H]
  real, dimension(ndest+1), intent(in) :: u_true !< Correct value at destination cell interfaces [A]
  ! Local variables
  real, dimension(ndest+1) :: u_dest ! Interpolated value at destination cell interfaces [A]

  ! Interpolate from src to dest
  call interpolate_column(nsrc, h_src, u_src, ndest, h_dest, u_dest, .true.)
  call check_real_array(error, u_dest, u_true, more=msg)
end subroutine check_interp

!> Check that reintegrate_column() produces the correct answer for a series of test cases.
subroutine test_reintegrate_column(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_reintegrate(error, 'Identity: 3 layer', &
                         3, (/1.,2.,3./), (/-5.,2.,1./), &
                         3, (/1.,2.,3./), (/-5.,2.,1./) )

  call check_reintegrate(error, 'A: 3 layer to 2', &
                         3, (/2.,2.,2./), (/-5.,2.,1./), &
                         2, (/3.,3./), (/-4.,2./) )

  call check_reintegrate(error, 'A: 3 layer to 2 (deep)', &
                         3, (/2.,2.,2./), (/-5.,2.,1./), &
                         2, (/3.,4./), (/-4.,2./) )

  call check_reintegrate(error, 'A: 3 layer to 2 (shallow)', &
                         3, (/2.,2.,2./), (/-5.,2.,1./), &
                         2, (/3.,2./), (/-4.,1.5/) )

  call check_reintegrate(error, 'B: 3 layer to 4 with vanished top/bottom', &
                         3, (/2.,2.,2./), (/-5.,2.,1./), &
                         4, (/0.,3.,3.,0./), (/0.,-4.,2.,0./) )

  call check_reintegrate(error, 'C: 3 layer to 4 with vanished top//middle/bottom', &
                         3, (/2.,2.,2./), (/-5.,2.,1./), &
                         5, (/0.,3.,0.,3.,0./), (/0.,-4.,0.,2.,0./) )

  call check_reintegrate(error, 'D: 3 layer to 3 (vanished)', &
                         3, (/2.,2.,2./), (/-5.,2.,1./), &
                         3, (/0.,0.,0./), (/0.,0.,0./) )

  call check_reintegrate(error, 'D: 3 layer (vanished) to 3', &
                         3, (/0.,0.,0./), (/-5.,2.,1./), &
                         3, (/2.,2.,2./), (/0., 0., 0./) )

  call check_reintegrate(error, 'D: 3 layer (vanished) to 3 (vanished)', &
                         3, (/0.,0.,0./), (/-5.,2.,1./), &
                         3, (/0.,0.,0./), (/0.,0.,0./) )

  call check_reintegrate(error, 'D: 3 layer (vanished) to 3 (vanished), zero values', &
                         3, (/0.,0.,0./), (/0.,0.,0./), &
                         3, (/0.,0.,0./), (/0.,0.,0./) )
end subroutine test_reintegrate_column

!> Check that reintegrate_column() produces the right answer and add any failure to the accumulated errors
subroutine check_reintegrate(error, msg, nsrc, h_src, uh_src, ndest, h_dest, uh_true)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures, if any
  character(len=*),       intent(in) :: msg     !< Message to label test
  integer,                intent(in) :: nsrc    !< Number of source cells
  real, dimension(nsrc),  intent(in) :: h_src   !< Thickness of source cells [H]
  real, dimension(nsrc),  intent(in) :: uh_src  !< Values of source cell stuff [A H]
  integer,                intent(in) :: ndest   !< Number of destination cells
  real, dimension(ndest), intent(in) :: h_dest  !< Thickness of destination cells [H]
  real, dimension(ndest), intent(in) :: uh_true !< Correct value of destination cell stuff [A H]
  ! Local variables
  real, dimension(ndest) :: uh_dest ! Reintegrated value on destination cells [A H]

  ! Reintegrate from src to dest
  call reintegrate_column(nsrc, h_src, uh_src, ndest, h_dest, uh_dest)
  call check_real_array(error, uh_dest, uh_true, more=msg)
end subroutine check_reintegrate

!> Check that remapping to the exact same grid leaves values unchanged when using a class-based scheme
subroutine test_class_unchanged_simple(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(remapping_CS) :: CS ! Remapping control structure
  real :: h0(8) ! Source grid thicknesses [H]
  real :: u0(8) ! Source grid values [A]
  real :: u1(8) ! Target grid values [A]

  h0 = (/0.0, 1.0, 1.0, 1.0, 1.0, 1.0, 0.0, 0.0/)
  u0 = (/1.0, 1.5, 2.5, 3.5, 4.5, 5.5, 6.0, 6.0/)
  call initialize_remapping(CS, 'C_PLM_CW', nk=8)
  call remapping_core_h( CS, 8, h0, u0, 8, [0.,1.,1.,1.,1.,1.,0.,0.], u1 )
  call check_real_array(error, u1, u0, more='remapping_core to unchanged grid with class')

  call end_remapping(CS)
end subroutine test_class_unchanged_simple

!> Reset the random number generator so that a test uses a repeatable sequence of random columns
subroutine seed_random_numbers()
  integer :: seed_size ! Number of integers used by seed
  integer, allocatable :: seed(:) ! Random number seed

  call random_seed(size=seed_size)
  allocate( seed(seed_size) )
  seed(:) = random_seed_value ! Repeatable sequences
  call random_seed(put=seed)
  deallocate( seed )
end subroutine seed_random_numbers

!> Test class-based remapping for internal consistency on random data
subroutine check_recon_consistency(error, scheme)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  character(len=*),   intent(in)    :: scheme  !< Name of scheme to use
  ! Local variables
  type(remapping_CS) :: remapCS !< Remapping control structure
  real :: h0(n_rand) ! Source grid [H but really nondim]
  real :: u0(n_rand) ! Source values [A]
  integer :: first_iter ! The first iteration with an inconsistent reconstruction, or 0 if none
  integer :: n_bad ! The number of iterations with an inconsistent reconstruction
  integer :: iter ! Loop counter

  call initialize_remapping(remapCS, scheme, nk=n_rand, h_neglect=h_neglect, &
                            force_bounds_in_subcell=.false. )

  call seed_random_numbers()

  first_iter = 0 ; n_bad = 0
  do iter = 1, num_comp_samp
    call random_number( h0 ) ! In range 0-1
    h0(:) = max(0., h0(:) - 0.05) ! Make 5% of values equal to zero
    call random_number( u0 ) ! In range 0-1

    call remapCS%reconstruction%reconstruct(h0, u0)
    if ( remapCS%reconstruction%check_reconstruction(h0, u0) ) then
      if (first_iter == 0) first_iter = iter ! Only note the first error
      n_bad = n_bad + 1
    endif
  enddo

  if (n_bad > 0) call fail(error, trim(to_string(num_comp_samp))//' consistency tests of '//scheme, &
                           to_string(n_bad)//' inconsistent reconstructions, the first at iteration '// &
                           to_string(first_iter))

  call remapCS%reconstruction%destroy()
end subroutine check_recon_consistency

!> Test that remapping a uniform field remains uniform
subroutine check_preserve_uniform(error, scheme)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  character(len=*),   intent(in)    :: scheme  !< Name of scheme to use
  ! Local variables
  type(remapping_CS) :: remapCS !< Remapping control structure
  real :: h0(n_rand), h1(n_rand) ! Source and target grids [H but really nondim]
  real :: u0(n_rand), u1(n_rand) ! Source and target values [A]
  integer :: first_iter ! The first iteration that was not uniform, or 0 if none
  integer :: n_bad ! The number of iterations that were not uniform
  integer :: iter ! Loop counter

  call initialize_remapping(remapCS, scheme, nk=n_rand, h_neglect=h_neglect, &
                            force_bounds_in_subcell=.true., &
                            force_bounds_in_target=.true., &
                            better_force_bounds_in_target=.true., &
                            offset_tgt_summation=.false., &
                            om4_remap_via_sub_cells=.false.)

  call seed_random_numbers()

  first_iter = 0 ; n_bad = 0
  do iter = 1, num_comp_samp
    call random_number( h0 ) ! In range 0-1
    h0(:) = max(0., h0(:) - 0.05) ! Make 5% of values equal to zero
    call random_number( h1 ) ! In range 0-1
    h1(:) = max(0., h1(:) - 0.05) ! Make 5% of values equal to zero
    call random_number( u0(1) ) ! In range 0-1
    u0(:) = u0(1) ! Make u0 uniform

    call remapping_core_h( remapCS, n_rand, h0, u0, n_rand, h1, u1 )
    if ( maxval( abs( u1(:) - u0(1) ) ) > 0. ) then
      if (first_iter == 0) first_iter = iter ! Only note the first error
      n_bad = n_bad + 1
    endif
  enddo

  if (n_bad > 0) call fail(error, trim(to_string(num_comp_samp))//' uniformity tests of '//scheme, &
                           to_string(n_bad)//' non-uniform results, the first at iteration '// &
                           to_string(first_iter))

  call end_remapping(remapCS)
end subroutine check_preserve_uniform

!> Test that remapping to the same grid preserves answers
!!
!! Notes:
!! 1) this test is currently imperfect since occasionally we see round-off
!!    implying that     ( A * B ) / A != B
!! 2) this test does not work for vanished layers
subroutine check_unchanged_grid(error, scheme)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  character(len=*),   intent(in)    :: scheme  !< Name of scheme to use
  ! Local variables
  type(remapping_CS) :: remapCS !< Remapping control structure
  real :: h0(n_rand), h1(n_rand) ! Source and target grids [H but really nondim]
  real :: u0(n_rand), u1(n_rand) ! Source and target values [A]
  integer :: first_iter ! The first iteration that changed the values, or 0 if none
  integer :: n_bad ! The number of iterations that changed the values
  integer :: iter ! Loop counter

  call initialize_remapping(remapCS, scheme, nk=n_rand, h_neglect=h_neglect, &
                            force_bounds_in_subcell=.true., &
                            force_bounds_in_target=.false., &
                            better_force_bounds_in_target=.true., &
                            offset_tgt_summation=.true., &
                            om4_remap_via_sub_cells=.false.)

  ! The legacy test continued the random sequence of the previous test, whereas each test now has
  ! its own repeatable sequence.
  call seed_random_numbers()

  first_iter = 0 ; n_bad = 0
  do iter = 1, num_comp_samp
    call random_number( h0 ) ! In range 0-1
    h0(:) = max(0., h0(:) - 0.00) ! Note we do NOT test with vanished layers
    h1(:) = h0(:) ! Exact copy
    call random_number( u0 ) ! In range 0-1

    call remapping_core_h( remapCS, n_rand, h0, u0, n_rand, h1, u1 )
    if ( maxval( abs( u1(:) - u0(:) ) ) > epsilon(h0(1)) * maxval( abs( u0 ) ) ) then
      if (first_iter == 0) first_iter = iter ! Only note the first error
      n_bad = n_bad + 1
    endif
  enddo

  if (n_bad > 0) call fail(error, trim(to_string(num_comp_samp))//' unchanged grid tests of '//scheme, &
                           to_string(n_bad)//' changed results, the first at iteration '// &
                           to_string(first_iter))

  call end_remapping(remapCS)
end subroutine check_unchanged_grid

!> Test that remapping a reflected (inverted) column gives the reflected result, bitwise
subroutine check_reflection(error, scheme)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  character(len=*),   intent(in)    :: scheme  !< Name of scheme to use
  ! Local variables
  type(remapping_CS) :: remapCS !< Remapping control structure
  real :: h0(n_rand), h0r(n_rand) ! Source grid and its reflection [H but really nondim]
  real :: u0(n_rand), u0r(n_rand) ! Source values and their reflection [A]
  real :: h1(2*n_rand+1), h1r(2*n_rand+1) ! Target grid and its reflection [H but really nondim]
  real :: u1(2*n_rand+1), u1r(2*n_rand+1) ! Target values, and the values remapped from the
                                          ! reflected column [A]
  real :: r ! A random number [nondim]
  real :: z_top ! Position of the top of a source cell [H but really nondim]
  real :: z_int, z_prev ! Positions of a target interface and the previous one [H but really nondim]
  real, parameter :: frac(6) = (/0.125, 0.25, 0.375, 0.625, 0.75, 0.875/) ! Dyadic fractions of a
                                         ! source cell at which a target interface can lie [nondim]
  integer :: first_iter ! The first iteration that was not reflection symmetric, or 0 if none
  integer :: n_bad ! The number of iterations that were not reflection symmetric
  integer :: iter ! Loop counter
  integer :: k, n1 ! A source cell index and the number of target cells

  call initialize_remapping(remapCS, scheme, nk=n_rand, h_neglect=h_neglect, &
                            force_bounds_in_subcell=.false., &
                            force_bounds_in_target=.false., &
                            better_force_bounds_in_target=.true., &
                            offset_tgt_summation=.false., &
                            om4_remap_via_sub_cells=.false.)

  call seed_random_numbers()

  first_iter = 0 ; n_bad = 0
  do iter = 1, num_comp_samp
    ! Source cells are vanished (5%) or have widths of 1, 1/2, 1/4 or 1/8
    do k = 1, n_rand
      call random_number( r ) ! In range 0-1
      if (r < 0.05) then
        h0(k) = 0.
      else
        h0(k) = 2.**(-int(4.*r))
      endif
    enddo
    if (maxval(h0) == 0.) h0(1) = 1.
    call random_number( u0 ) ! In range 0-1

    ! One target interface within each thick source cell, sometimes with a vanished target cell
    n1 = 0 ; z_top = 0. ; z_prev = 0.
    do k = 1, n_rand
      if (h0(k) > 0.) then
        call random_number( r ) ! In range 0-1
        z_int = z_top + frac(1+int(6.*r)) * h0(k)
        n1 = n1 + 1 ; h1(n1) = z_int - z_prev ; z_prev = z_int
        call random_number( r ) ! In range 0-1
        if (r < 0.1) then ; n1 = n1 + 1 ; h1(n1) = 0. ; endif ! A vanished target cell
      endif
      z_top = z_top + h0(k)
    enddo
    n1 = n1 + 1 ; h1(n1) = z_top - z_prev

    ! The reflected column
    h0r(:) = h0(n_rand:1:-1)
    u0r(:) = u0(n_rand:1:-1)
    h1r(1:n1) = h1(n1:1:-1)

    call remapping_core_h( remapCS, n_rand, h0, u0, n1, h1(1:n1), u1(1:n1) )
    call remapping_core_h( remapCS, n_rand, h0r, u0r, n1, h1r(1:n1), u1r(1:n1) )
    if ( any( u1(1:n1) /= u1r(n1:1:-1) ) ) then
      if (first_iter == 0) first_iter = iter ! Only note the first error
      n_bad = n_bad + 1
    endif
  enddo

  if (n_bad > 0) call fail(error, trim(to_string(num_comp_samp))//' reflection tests of '//scheme, &
                           to_string(n_bad)//' columns were not reflection symmetric, the first at iteration '// &
                           to_string(first_iter))

  call end_remapping(remapCS)
end subroutine check_reflection

!> Test that two remapping schemes give bitwise identical answers.
!!
!! The source and target grids are random and, by default, 5% of the layers in each are vanished.
!! The first scheme is configured with the OM4-era options.  If the second scheme is a class-based
!! scheme (a name starting with "C_") it is configured with its defaults, but otherwise it is configured
!! with the same options as the first scheme.
subroutine check_compare_schemes(error, msg, scheme1, scheme2, answer_date, boundary_extrapolation, &
                                 om4_remap_via_sub_cells, force_bounds_in_subcell, n0, n1, frac_vanished)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  character(len=*), intent(in) :: msg !< Message to label test
  character(len=*), intent(in) :: scheme1 !< Name of the first scheme
  character(len=*), intent(in) :: scheme2 !< Name of the second scheme
  integer,          intent(in) :: answer_date !< The vintage of the expressions to use
  logical,          intent(in) :: boundary_extrapolation !< Indicate to extrapolate in boundary cells
  logical,          intent(in) :: om4_remap_via_sub_cells !< If true, use the OM4 remapping algorithm
  logical,          intent(in) :: force_bounds_in_subcell !< Force subcell values to be bounded
  integer,          intent(in) :: n0    !< Number of source cells
  integer,          intent(in) :: n1    !< Number of destination cells
  real,   optional, intent(in) :: frac_vanished !< The fraction of source and target layers that
                                        !! are vanished, 0.05 by default [nondim]
  ! Local variables
  type(remapping_CS) :: CS1, CS2 ! Remapping control structures for the two schemes
  real :: h0(n0), h1(n1) ! Source and target grids [H but really nondim]
  real :: f_van ! The fraction of source and target layers that are vanished [nondim]
  real :: u0(n0), u1(n1), u2(n1)  ! Source and two target values [A]
  real :: h0_tot, h1_tot ! Sum of thicknesses on source and target grids [H but really nondim]
  real :: max_diff ! The largest difference between the two answers [A]
  real :: tot0, tot1 ! The column integrals of the source and target values [H A]
  real :: max_cons ! The largest relative difference of the column integrals over the iterations [nondim]
  integer :: iter ! Loop counter
  integer :: k ! Level index

  call initialize_remapping(CS1, scheme1, answer_date=answer_date, boundary_extrapolation=boundary_extrapolation, &
                            om4_remap_via_sub_cells=om4_remap_via_sub_cells, &
                            force_bounds_in_subcell=force_bounds_in_subcell, &
                            h_neglect=h_neglect, h_neglect_edge=h_neglect_edge)
  if (index(scheme2, 'C_') > 0) then
    call initialize_remapping(CS2, scheme2, nk=n0, h_neglect=h_neglect)
  else
    call initialize_remapping(CS2, scheme2, answer_date=answer_date, boundary_extrapolation=boundary_extrapolation, &
                              om4_remap_via_sub_cells=om4_remap_via_sub_cells, &
                              force_bounds_in_subcell=force_bounds_in_subcell, &
                              h_neglect=h_neglect, h_neglect_edge=h_neglect_edge)
  endif

  call seed_random_numbers()

  max_cons = 0.
  f_van = 0.05 ; if (present(frac_vanished)) f_van = frac_vanished

  do iter = 1, num_comp_samp
    call random_number( h0 ) ! In range 0-1
    h0(:) = max(0., h0(:) - f_van) ! Make a fraction f_van of values equal to zero
    h0_tot = 0.0 ; do k=1,n0 ; h0_tot = h0_tot + h0(k) ; enddo
    h0(:) = h0(:) / h0_tot ! Approximately normalize to total depth of 1
    call random_number(h1) ! In range 0-1
    h1(:) = max(0., h1(:) - f_van) ! Make a fraction f_van of values equal to zero
    h1_tot = 0.0 ; do k=1,n1 ; h1_tot = h1_tot + h1(k) ; enddo
    h1(:) = h1(:) / h1_tot ! Approximately normalize to total depth of 1
    call random_number( u0 ) ! In range 0-1

    call remapping_core_h( CS1, n0, h0, u0, n1, h1, u1 )
    call remapping_core_h( CS2, n0, h0, u0, n1, h1, u2 )
    max_diff = 0.
    do k=1,n1 ; max_diff = max(max_diff, abs( u2(k) - u1(k) )) ; enddo
    ! Remapping conserves the column integral, to within rounding of the sums and of the normalization of
    ! the grid thicknesses to a depth of 1 (a few times epsilon per term, for up to about 100 layers).
    tot0 = 0.0 ; do k=1,n0 ; tot0 = tot0 + h0(k) * u0(k) ; enddo
    tot1 = 0.0 ; do k=1,n1 ; tot1 = tot1 + h1(k) * u1(k) ; enddo
    max_cons = max(max_cons, abs(tot1 - tot0) / tot0)
    if (max_diff > 0.) then
      call fail(error, trim(to_string(num_comp_samp))//' comparisons of '//msg, &
                'The answers differ at iteration '//to_string(iter)//' by up to '//to_string(max_diff))
      exit
    endif
  enddo

  if (max_cons > 1.0e-13) call fail(error, 'conservation in '//msg, &
                'The column integral changed by a relative '//to_string(max_cons)//' in remapping with '//scheme1)

  call end_remapping(CS1)
  call end_remapping(CS2)
end subroutine check_compare_schemes

!> Recon consistency C_PCM
subroutine test_consist_C_PCM(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_recon_consistency(error, 'C_PCM')
end subroutine test_consist_C_PCM

!> Recon consistency C_PLM_CW
subroutine test_consist_C_PLM_CW(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_recon_consistency(error, 'C_PLM_CW')
end subroutine test_consist_C_PLM_CW

!> Recon consistency C_PLM_HYBGEN
subroutine test_consist_C_PLM_HYBGEN(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_recon_consistency(error, 'C_PLM_HYBGEN')
end subroutine test_consist_C_PLM_HYBGEN

!> Recon consistency C_PLM_HYBGEN_POLY
subroutine test_consist_C_PLM_HYBGEN_POLY(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_recon_consistency(error, 'C_PLM_HYBGEN_POLY')
end subroutine test_consist_C_PLM_HYBGEN_POLY

!> Recon consistency C_MPLM_WA
subroutine test_consist_C_MPLM_WA(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_recon_consistency(error, 'C_MPLM_WA')
end subroutine test_consist_C_MPLM_WA

!> Recon consistency C_EMPLM_WA
subroutine test_consist_C_EMPLM_WA(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_recon_consistency(error, 'C_EMPLM_WA')
end subroutine test_consist_C_EMPLM_WA

!> Recon consistency C_MPLM_WA_poly
subroutine test_consist_C_MPLM_WA_poly(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_recon_consistency(error, 'C_MPLM_WA_poly')
end subroutine test_consist_C_MPLM_WA_poly

!> Recon consistency C_EMPLM_WA_poly
subroutine test_consist_C_EMPLM_WA_poly(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_recon_consistency(error, 'C_EMPLM_WA_poly')
end subroutine test_consist_C_EMPLM_WA_poly

!> Recon consistency C_PLM_CWK
subroutine test_consist_C_PLM_CWK(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_recon_consistency(error, 'C_PLM_CWK')
end subroutine test_consist_C_PLM_CWK

!> Recon consistency C_MPLM_CWK
subroutine test_consist_C_MPLM_CWK(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_recon_consistency(error, 'C_MPLM_CWK')
end subroutine test_consist_C_MPLM_CWK

!> Recon consistency C_EMPLM_CWK
subroutine test_consist_C_EMPLM_CWK(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_recon_consistency(error, 'C_EMPLM_CWK')
end subroutine test_consist_C_EMPLM_CWK

!> Recon consistency C_PPM_H4_2018
subroutine test_consist_C_PPM_H4_2018(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_recon_consistency(error, 'C_PPM_H4_2018')
end subroutine test_consist_C_PPM_H4_2018

!> Recon consistency C_PPM_H4_2019
subroutine test_consist_C_PPM_H4_2019(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_recon_consistency(error, 'C_PPM_H4_2019')
end subroutine test_consist_C_PPM_H4_2019

!> Recon consistency C_PPM_HYBGEN
subroutine test_consist_C_PPM_HYBGEN(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_recon_consistency(error, 'C_PPM_HYBGEN')
end subroutine test_consist_C_PPM_HYBGEN

!> Recon consistency C_PPM_CW
subroutine test_consist_C_PPM_CW(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_recon_consistency(error, 'C_PPM_CW')
end subroutine test_consist_C_PPM_CW

!> Recon consistency C_PPM_CWK
subroutine test_consist_C_PPM_CWK(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_recon_consistency(error, 'C_PPM_CWK')
end subroutine test_consist_C_PPM_CWK

!> Recon consistency C_EPPM_CWK
subroutine test_consist_C_EPPM_CWK(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_recon_consistency(error, 'C_EPPM_CWK')
end subroutine test_consist_C_EPPM_CWK

!> Recon consistency C_PLM_WLS
subroutine test_consist_C_PLM_WLS(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_recon_consistency(error, 'C_PLM_WLS')
end subroutine test_consist_C_PLM_WLS

!> Preserve uniform PCM
subroutine test_uniform_PCM(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_preserve_uniform(error, 'PCM')
end subroutine test_uniform_PCM

!> Preserve uniform C_PCM
subroutine test_uniform_C_PCM(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_preserve_uniform(error, 'C_PCM')
end subroutine test_uniform_C_PCM

!> Preserve uniform C_PLM_CW
subroutine test_uniform_C_PLM_CW(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_preserve_uniform(error, 'C_PLM_CW')
end subroutine test_uniform_C_PLM_CW

!> Preserve uniform C_PLM_HYBGEN
subroutine test_uniform_C_PLM_HYBGEN(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_preserve_uniform(error, 'C_PLM_HYBGEN')
end subroutine test_uniform_C_PLM_HYBGEN

!> Preserve uniform C_PLM_HYBGEN_POLY
subroutine test_uniform_C_PLM_HYBGEN_POLY(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_preserve_uniform(error, 'C_PLM_HYBGEN_POLY')
end subroutine test_uniform_C_PLM_HYBGEN_POLY

!> Preserve uniform C_MPLM_WA
subroutine test_uniform_C_MPLM_WA(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_preserve_uniform(error, 'C_MPLM_WA')
end subroutine test_uniform_C_MPLM_WA

!> Preserve uniform C_EMPLM_WA
subroutine test_uniform_C_EMPLM_WA(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_preserve_uniform(error, 'C_EMPLM_WA')
end subroutine test_uniform_C_EMPLM_WA

!> Preserve uniform C_MPLM_WA_poly
subroutine test_uniform_C_MPLM_WA_poly(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_preserve_uniform(error, 'C_MPLM_WA_poly')
end subroutine test_uniform_C_MPLM_WA_poly

!> Preserve uniform C_PLM_CWK
subroutine test_uniform_C_PLM_CWK(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_preserve_uniform(error, 'C_PLM_CWK')
end subroutine test_uniform_C_PLM_CWK

!> Preserve uniform C_MPLM_CWK
subroutine test_uniform_C_MPLM_CWK(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_preserve_uniform(error, 'C_MPLM_CWK')
end subroutine test_uniform_C_MPLM_CWK

!> Preserve uniform C_EMPLM_CWK
subroutine test_uniform_C_EMPLM_CWK(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_preserve_uniform(error, 'C_EMPLM_CWK')
end subroutine test_uniform_C_EMPLM_CWK

!> Preserve uniform C_PPM_H4_2019
subroutine test_uniform_C_PPM_H4_2019(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_preserve_uniform(error, 'C_PPM_H4_2019')
end subroutine test_uniform_C_PPM_H4_2019

!> Preserve uniform C_PPM_H4_2018
subroutine test_uniform_C_PPM_H4_2018(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_preserve_uniform(error, 'C_PPM_H4_2018')
end subroutine test_uniform_C_PPM_H4_2018

!> Preserve uniform C_PPM_HYBGEN
subroutine test_uniform_C_PPM_HYBGEN(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_preserve_uniform(error, 'C_PPM_HYBGEN')
end subroutine test_uniform_C_PPM_HYBGEN

!> Preserve uniform C_PPM_CW
subroutine test_uniform_C_PPM_CW(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_preserve_uniform(error, 'C_PPM_CW')
end subroutine test_uniform_C_PPM_CW

!> Preserve uniform C_PPM_CWK
subroutine test_uniform_C_PPM_CWK(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_preserve_uniform(error, 'C_PPM_CWK')
end subroutine test_uniform_C_PPM_CWK

!> Preserve uniform C_EPPM_CWK
subroutine test_uniform_C_EPPM_CWK(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_preserve_uniform(error, 'C_EPPM_CWK')
end subroutine test_uniform_C_EPPM_CWK

!> Preserve uniform C_PLM_WLS
subroutine test_uniform_C_PLM_WLS(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_preserve_uniform(error, 'C_PLM_WLS')
end subroutine test_uniform_C_PLM_WLS

!> Unchanged grid C_PCM
subroutine test_unchanged_C_PCM(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_unchanged_grid(error, 'C_PCM')
end subroutine test_unchanged_C_PCM

!> Unchanged grid C_PLM_CW
subroutine test_unchanged_C_PLM_CW(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_unchanged_grid(error, 'C_PLM_CW')
end subroutine test_unchanged_C_PLM_CW

!> Unchanged grid C_PLM_HYBGEN
subroutine test_unchanged_C_PLM_HYBGEN(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_unchanged_grid(error, 'C_PLM_HYBGEN')
end subroutine test_unchanged_C_PLM_HYBGEN

!> Unchanged grid C_PLM_HYBGEN_POLY
subroutine test_unchanged_C_PLM_HYBGEN_POLY(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_unchanged_grid(error, 'C_PLM_HYBGEN_POLY')
end subroutine test_unchanged_C_PLM_HYBGEN_POLY

!> Unchanged grid C_PLM_CWK
subroutine test_unchanged_C_PLM_CWK(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_unchanged_grid(error, 'C_PLM_CWK')
end subroutine test_unchanged_C_PLM_CWK

!> Unchanged grid C_MPLM_CWK
subroutine test_unchanged_C_MPLM_CWK(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_unchanged_grid(error, 'C_MPLM_CWK')
end subroutine test_unchanged_C_MPLM_CWK

!> Unchanged grid C_EMPLM_CWK
subroutine test_unchanged_C_EMPLM_CWK(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_unchanged_grid(error, 'C_EMPLM_CWK')
end subroutine test_unchanged_C_EMPLM_CWK

!> Unchanged grid C_PPM_HYBGEN
subroutine test_unchanged_C_PPM_HYBGEN(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_unchanged_grid(error, 'C_PPM_HYBGEN')
end subroutine test_unchanged_C_PPM_HYBGEN

!> Unchanged grid C_PPM_CW
subroutine test_unchanged_C_PPM_CW(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_unchanged_grid(error, 'C_PPM_CW')
end subroutine test_unchanged_C_PPM_CW

!> Unchanged grid C_PPM_CWK
subroutine test_unchanged_C_PPM_CWK(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_unchanged_grid(error, 'C_PPM_CWK')
end subroutine test_unchanged_C_PPM_CWK

!> Unchanged grid C_EPPM_CWK
subroutine test_unchanged_C_EPPM_CWK(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_unchanged_grid(error, 'C_EPPM_CWK')
end subroutine test_unchanged_C_EPPM_CWK

!> Unchanged grid C_PLM_WLS
subroutine test_unchanged_C_PLM_WLS(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_unchanged_grid(error, 'C_PLM_WLS')
end subroutine test_unchanged_C_PLM_WLS

!> Compare PPM_CW <-> PPM_HYBGEN
subroutine test_compare_1(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_compare_schemes(error, 'PPM_CW <-> PPM_HYBGEN', 'PPM_CW', 'PPM_HYBGEN', &
       99990101, .false., .false., .false., 7, 4, frac_vanished=0.)
end subroutine test_compare_1

!> Compare PPM_CW <-> PPM_HYBGEN OM4
subroutine test_compare_2(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_compare_schemes(error, 'PPM_CW <-> PPM_HYBGEN OM4', 'PPM_CW', 'PPM_HYBGEN', &
       99990101, .false., .true., .false., 7, 4, frac_vanished=0.)
end subroutine test_compare_2

!> Compare PPM_CW <-> PPM_HYBGEN Extrap
subroutine test_compare_3(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_compare_schemes(error, 'PPM_CW <-> PPM_HYBGEN Extrap', 'PPM_CW', 'PPM_HYBGEN', &
       99990101, .true., .false., .false., 7, 4, frac_vanished=0.)
end subroutine test_compare_3

!> Compare PPM_CW <-> PPM_HYBGEN OM4 bounded
subroutine test_compare_4(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_compare_schemes(error, 'PPM_CW <-> PPM_HYBGEN OM4 bounded', 'PPM_CW', 'PPM_HYBGEN', &
       99990101, .false., .true., .true., 7, 4, frac_vanished=0.)
end subroutine test_compare_4

!> Compare PCM <-> C_PCM
subroutine test_compare_5(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_compare_schemes(error, 'PCM <-> C_PCM', 'PCM', 'C_PCM', &
       99990101, .false., .false., .false., 7, 4)
end subroutine test_compare_5

!> Compare PLM <-> C_MPLM_WA_poly
subroutine test_compare_6(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_compare_schemes(error, 'PLM <-> C_MPLM_WA_poly', 'PLM', 'C_MPLM_WA_POLY', &
       99990101, .false., .false., .false., 7, 4)
end subroutine test_compare_6

!> Compare PLM bounded <-> C_MPLM_WA_poly
subroutine test_compare_7(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_compare_schemes(error, 'PLM bounded <-> C_MPLM_WA_poly', 'PLM', 'C_MPLM_WA_POLY', &
       99990101, .false., .false., .true., 7, 4)
end subroutine test_compare_7

!> Compare PLM <-> C_EMPLM_WA_poly
subroutine test_compare_8(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_compare_schemes(error, 'PLM <-> C_EMPLM_WA_poly', 'PLM', 'C_EMPLM_WA_POLY', &
       99990101, .true., .false., .false., 7, 4)
end subroutine test_compare_8

!> Compare PLM bounded <-> C_EMPLM_WA_poly
subroutine test_compare_9(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_compare_schemes(error, 'PLM bounded <-> C_EMPLM_WA_poly', 'PLM', 'C_EMPLM_WA_POLY', &
       99990101, .true., .false., .true., 7, 4)
end subroutine test_compare_9

!> Compare PPM_H4 2018 <-> C_PPM_H4_2018
subroutine test_compare_10(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_compare_schemes(error, 'PPM_H4 2018 <-> C_PPM_H4_2018', 'PPM_H4', 'C_PPM_H4_2018', &
       20180101, .false., .false., .false., 7, 4)
end subroutine test_compare_10

!> Compare PPM_H4 2018 bounded <-> C_PPM_H4_2018
subroutine test_compare_11(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_compare_schemes(error, 'PPM_H4 2018 bounded <-> C_PPM_H4_2018', 'PPM_H4', 'C_PPM_H4_2018', &
       20180101, .false., .false., .true., 7, 4)
end subroutine test_compare_11

!> Compare PPM_H4 <-> C_PPM_H4_2019
subroutine test_compare_12(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_compare_schemes(error, 'PPM_H4 <-> C_PPM_H4_2019', 'PPM_H4', 'C_PPM_H4_2019', &
       99990101, .false., .false., .false., 7, 4)
end subroutine test_compare_12

!> Compare PPM_H4 bounded <-> C_PPM_H4_2019
subroutine test_compare_13(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_compare_schemes(error, 'PPM_H4 bounded <-> C_PPM_H4_2019', 'PPM_H4', 'C_PPM_H4_2019', &
       99990101, .false., .false., .true., 7, 4)
end subroutine test_compare_13

!> Compare PLM_HYBGEN bounded <-> C_PLM_hybgen_poly
subroutine test_compare_14(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_compare_schemes(error, 'PLM_HYBGEN bounded <-> C_PLM_hybgen_poly', 'PLM_HYBGEN', 'C_PLM_hybgen_poly', &
       99990101, .false., .false., .true., 7, 4)
end subroutine test_compare_14

!> Compare PPM_HYBGEN bounded <-> C_PPM_hybgen_v1, which reproduces it
subroutine test_compare_15(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_compare_schemes(error, 'PPM_HYBGEN bounded <-> C_PPM_hybgen_v1', 'PPM_HYBGEN', 'C_PPM_HYBGEN_V1', &
       99990101, .false., .false., .true., 7, 4)
end subroutine test_compare_15

!> Reconstruction consistency of C_PPM_HYBGEN_V1
subroutine test_consist_C_PPM_HYBGEN_V1(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_recon_consistency(error, 'C_PPM_HYBGEN_V1')
end subroutine test_consist_C_PPM_HYBGEN_V1

!> Preserve uniform C_PPM_HYBGEN_V1
subroutine test_uniform_C_PPM_HYBGEN_V1(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_preserve_uniform(error, 'C_PPM_HYBGEN_V1')
end subroutine test_uniform_C_PPM_HYBGEN_V1

!> Unchanged grid C_PPM_HYBGEN_V1
subroutine test_unchanged_C_PPM_HYBGEN_V1(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_unchanged_grid(error, 'C_PPM_HYBGEN_V1')
end subroutine test_unchanged_C_PPM_HYBGEN_V1

! Remapping is reflection symmetric for these schemes.  It is not for C_PLM_HYBGEN_POLY,
! C_MPLM_WA_POLY, C_EMPLM_WA_POLY and C_PPM_H4_2018, by design, since they reproduce the OM4-era
! schemes, nor reliably for C_PPM_HYBGEN_V1 and C_PPM_H4_2019, which can differ with fused
! multiply-adds.

!> Reflection symmetry of remapping with C_PCM
subroutine test_reflect_C_PCM(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_reflection(error, 'C_PCM')
end subroutine test_reflect_C_PCM

!> Reflection symmetry of remapping with C_PLM_CW
subroutine test_reflect_C_PLM_CW(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_reflection(error, 'C_PLM_CW')
end subroutine test_reflect_C_PLM_CW

!> Reflection symmetry of remapping with C_PLM_HYBGEN
subroutine test_reflect_C_PLM_HYBGEN(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_reflection(error, 'C_PLM_HYBGEN')
end subroutine test_reflect_C_PLM_HYBGEN

!> Reflection symmetry of remapping with C_MPLM_WA
subroutine test_reflect_C_MPLM_WA(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_reflection(error, 'C_MPLM_WA')
end subroutine test_reflect_C_MPLM_WA

!> Reflection symmetry of remapping with C_EMPLM_WA
subroutine test_reflect_C_EMPLM_WA(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_reflection(error, 'C_EMPLM_WA')
end subroutine test_reflect_C_EMPLM_WA

!> Reflection symmetry of remapping with C_PLM_CWK
subroutine test_reflect_C_PLM_CWK(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_reflection(error, 'C_PLM_CWK')
end subroutine test_reflect_C_PLM_CWK

!> Reflection symmetry of remapping with C_MPLM_CWK
subroutine test_reflect_C_MPLM_CWK(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_reflection(error, 'C_MPLM_CWK')
end subroutine test_reflect_C_MPLM_CWK

!> Reflection symmetry of remapping with C_EMPLM_CWK
subroutine test_reflect_C_EMPLM_CWK(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_reflection(error, 'C_EMPLM_CWK')
end subroutine test_reflect_C_EMPLM_CWK

!> Reflection symmetry of remapping with C_PPM_CW
subroutine test_reflect_C_PPM_CW(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_reflection(error, 'C_PPM_CW')
end subroutine test_reflect_C_PPM_CW

!> Reflection symmetry of remapping with C_PPM_HYBGEN
subroutine test_reflect_C_PPM_HYBGEN(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_reflection(error, 'C_PPM_HYBGEN')
end subroutine test_reflect_C_PPM_HYBGEN

!> Reflection symmetry of remapping with C_PPM_CWK
subroutine test_reflect_C_PPM_CWK(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_reflection(error, 'C_PPM_CWK')
end subroutine test_reflect_C_PPM_CWK

!> Reflection symmetry of remapping with C_EPPM_CWK
subroutine test_reflect_C_EPPM_CWK(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_reflection(error, 'C_EPPM_CWK')
end subroutine test_reflect_C_EPPM_CWK

!> Reflection symmetry of remapping with C_PLM_WLS
subroutine test_reflect_C_PLM_WLS(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_reflection(error, 'C_PLM_WLS')
end subroutine test_reflect_C_PLM_WLS

end module MOM_remapping_tests
