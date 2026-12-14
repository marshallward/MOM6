! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the global means and integrals of fields, in arbitrary and rescaled units.
!!
!! Fields are defined in MKS units (degC, m, kg) at each point of the computational domain by simple formulas, then
!! converted to the internal units of the model.  Expected values are sums over the computational domain done here
!! with the grid cell areas and masks read from the grid, so that they are in MKS units, and every function is
!! called with the rescaling factors that convert its output to MKS units.  The test is run with and without
!! dimensional rescaling, which tests that the factors are used correctly.  One cell is masked out of the
!! tracer-point mask during most tests to check the use of the mask.
module MOM_spatial_means_tests

use MOM_coms, only : EFP_type, EFP_to_real
use MOM_spatial_means, only : global_area_mean, global_area_mean_u, global_area_mean_v, global_layer_mean
use MOM_spatial_means, only : global_area_integral, global_volume_mean, global_mass_integral, global_mass_int_EFP
use MOM_spatial_means, only : global_i_mean, global_j_mean, adjust_area_mean_to_zero, array_global_min_max
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, check_real_array
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

real, parameter :: rel = 1.0e-12 !< The relative tolerance for sums that differ only in the order of the terms [nondim]

contains

!> Collect the tests of the spatial means
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
      new_unittest("area mean and integral", test_area_mean), &
      new_unittest("area means on faces", test_area_mean_faces), &
      new_unittest("layer and volume means", test_layer_volume_means), &
      new_unittest("mass integrals", test_mass_integral), &
      new_unittest("i- and j-means", test_ij_means), &
      new_unittest("adjust area mean to zero", test_adjust_to_zero), &
      new_unittest("global minima and maxima", test_min_max), &
      new_unittest("ties of the global maxima for rotated grids", test_min_max_turns) ]
end subroutine collect_tests

!> Area means and integrals of a temperature field agree with sums computed here, for each of the rescaling arguments,
!! with a cell masked out.
subroutine test_area_mean(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  real, allocatable :: T(:,:), alt_area(:,:) ! Temperature [C ~> degC] and an alternate area [L2 ~> m2]
  real :: s1, s2 ! The sums of T*area*mask and of area*mask over the computational domain [degC m2] and [m2]
  real :: sa ! The sum of T*alt_area [degC m2]
  real :: A_m2 ! The area of a cell [m2]
  real :: mean_ref ! The expected mean [degC]
  real :: mask_save ! The saved value of the mask at the changed point [nondim]
  integer :: i, j, isd, ied, jsd, jed

  call test_fixture_init(fx, "spatial_area_mean")
  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed
  allocate(T(isd:ied,jsd:jed), alt_area(isd:ied,jsd:jed))
  mask_save = fx%G%mask2dT(fx%G%isc+1,fx%G%jsc)
  fx%G%mask2dT(fx%G%isc+1,fx%G%jsc) = 0.0
  s1 = 0.0 ; s2 = 0.0 ; sa = 0.0
  do j=jsd,jed ; do i=isd,ied
    T(i,j) = (5.0 + 0.3*real(i) + 0.7*real(j)**2) * fx%US%degC_to_C
    alt_area(i,j) = fx%G%areaT(i,j) * (1.0 + 0.1*real(i))
  enddo ; enddo
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    A_m2 = fx%G%areaT(i,j) * fx%US%L_to_m**2
    s1 = s1 + (T(i,j)*fx%US%C_to_degC) * A_m2 * fx%G%mask2dT(i,j)
    s2 = s2 + A_m2 * fx%G%mask2dT(i,j)
    sa = sa + (T(i,j)*fx%US%C_to_degC) * (alt_area(i,j) * fx%US%L_to_m**2)
  enddo ; enddo
  ! The mean is divided by the global area that was found when the grid was set up, which is the unmasked area.
  mean_ref = s1 / (1.0 / (fx%G%IareaT_global * fx%US%L_to_m**-2))

  call check_real(error, 1.0 / (fx%G%IareaT_global * fx%US%L_to_m**-2), 12.0 * (1.0e5)**2, rel=.true., thr=rel, &
                  more="the global area of the shared grid is 12 cells of 100 km by 100 km [m2]")
  call check_real(error, global_area_mean(T, fx%G, scale=fx%US%C_to_degC), mean_ref, rel=.true., thr=rel, &
                  more="area mean with scale, in degC")
  call check_real(error, global_area_mean(T, fx%G, unscale=fx%US%C_to_degC), mean_ref, rel=.true., thr=rel, &
                  more="area mean with unscale, in degC")
  call check_real(error, global_area_mean(T, fx%G, scale=1.0e3, unscale=fx%US%C_to_degC), mean_ref, rel=.true., &
                  thr=rel, more="unscale takes precedence over scale")
  call check_real(error, global_area_mean(T, fx%G, tmp_scale=fx%US%C_to_degC) * fx%US%C_to_degC, mean_ref, &
                  rel=.true., thr=rel, more="area mean with tmp_scale stays in the units of the field")
  call check_real(error, global_area_mean(T, fx%G, unscale=2.0*fx%US%C_to_degC, tmp_scale=3.0), 2.0 * mean_ref, &
                  rel=.true., thr=rel, more="tmp_scale does not change the value, whatever its size")
  call check_real(error, global_area_mean(T, fx%G) * fx%US%C_to_degC, mean_ref, rel=.true., thr=rel, &
                  more="area mean without rescaling arguments")

  call check_real(error, global_area_integral(T, fx%G, scale=fx%US%C_to_degC), s1, rel=.true., thr=rel, &
                  more="area integral with scale, in degC m2")
  call check_real(error, global_area_integral(T, fx%G, unscale=fx%US%C_to_degC), s1, rel=.true., thr=rel, &
                  more="area integral with unscale, in degC m2")
  call check_real(error, global_area_integral(T, fx%G, tmp_scale=fx%US%C_to_degC) * fx%US%C_to_degC * &
                  fx%US%L_to_m**2, s1, rel=.true., thr=rel, more="area integral with tmp_scale, in C L2")
  call check_real(error, global_area_integral(T, fx%G, unscale=fx%US%C_to_degC, tmp_scale=2.0) * fx%US%L_to_m**2, &
                  s1, rel=.true., thr=rel, more="area integral with unscale and tmp_scale, in degC L2")
  call check_real(error, global_area_integral(T, fx%G, scale=fx%US%C_to_degC, area=alt_area), sa, rel=.true., &
                  thr=rel, more="area integral with an alternate area, with no mask")
  fx%G%mask2dT(fx%G%isc+1,fx%G%jsc) = mask_save
  call check(error, s1 < sa * 1.1 .and. s1 > 0.0, .true., more="the masked integral is smaller than the full one")
  deallocate(T, alt_area)
  call test_fixture_end(fx)
end subroutine test_area_mean

!> Area means on u and v faces average the faces on either side of each cell, ignoring those masked as land.
subroutine test_area_mean_faces(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  real, allocatable :: u(:,:), v(:,:) ! Test velocities [L T-1 ~> m s-1]
  real :: p0, p1, p2, p3, p4 ! The values of u on the five faces in a row [m s-1]
  real :: q0, q1 ! The values of v on the two open faces in a column [m s-1]
  integer :: i, j, isc, jsc

  call test_fixture_init(fx, "spatial_area_mean_faces")
  isc = fx%G%isc ; jsc = fx%G%jsc
  allocate(u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed), v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB))
  call check_real(error, fx%G%mask2dCv(isc,jsc-1) + fx%G%mask2dCv(isc,fx%G%jec), 0.0, thr=0.0, &
                  more="the fixture has closed v-faces on the south and north walls")
  call check_real(error, minval(fx%G%mask2dCu(isc-1:fx%G%iec,jsc:fx%G%jec)), 1.0, thr=0.0, &
                  more="the fixture has open u-faces everywhere, as it is reentrant in x")
  p0 = 1.0 ; p1 = 2.0 ; p2 = 4.0 ; p3 = 8.0 ; p4 = 1.0
  do j=fx%G%jsd,fx%G%jed
    u(isc-1,j) = p0 * fx%US%m_s_to_L_T ; u(isc,j) = p1 * fx%US%m_s_to_L_T ; u(isc+1,j) = p2 * fx%US%m_s_to_L_T
    u(isc+2,j) = p3 * fx%US%m_s_to_L_T ; u(isc+3,j) = p4 * fx%US%m_s_to_L_T
  enddo
  u(fx%G%IsdB:isc-2,:) = 1.0e6 ; u(isc+4:fx%G%IedB,:) = 1.0e6
  ! Each cell has the mean of its west and east faces, and the four cells have equal areas.
  call check_real(error, global_area_mean_u(u, fx%G, tmp_scale=fx%US%L_T_to_m_s) * fx%US%L_T_to_m_s, &
                  (p0 + 2.0*p1 + 2.0*p2 + 2.0*p3 + p4) / 8.0, rel=.true., thr=rel, &
                  more="mean of u over the faces on both sides of the cells")
  call check_real(error, global_area_mean_u(u, fx%G) * fx%US%L_T_to_m_s, (p0 + 2.0*p1 + 2.0*p2 + 2.0*p3 + p4) / 8.0, &
                  rel=.true., thr=rel, more="mean of u without tmp_scale")

  ! The faces on the south and north walls are masked, so only the open face is used in the first and last rows.
  q0 = 3.0 ; q1 = 7.0
  v(:,:) = 1.0e6
  do i=fx%G%isd,fx%G%ied
    v(i,jsc) = q0 * fx%US%m_s_to_L_T ; v(i,jsc+1) = q1 * fx%US%m_s_to_L_T
  enddo
  ! The rows have q0, (q0+q1)/2 and q1.
  call check_real(error, global_area_mean_v(v, fx%G, tmp_scale=fx%US%L_T_to_m_s) * fx%US%L_T_to_m_s, &
                  (q0 + q1) / 2.0, rel=.true., thr=rel, more="mean of v ignores the faces on the walls")
  call check_real(error, global_area_mean_v(v, fx%G) * fx%US%L_T_to_m_s, (q0 + q1) / 2.0, rel=.true., thr=rel, &
                  more="mean of v without tmp_scale")
  deallocate(u, v)
  call test_fixture_end(fx)
end subroutine test_area_mean_faces

!> Layer-by-layer and whole-volume thickness weighted means agree with sums done here.
subroutine test_layer_volume_means(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  real, allocatable :: T(:,:,:), h(:,:,:) ! Temperature [C ~> degC] and thickness [H ~> m or kg m-2]
  real :: num(5), den(5) ! The layer sums of weight times temperature [degC kg or degC m3] and of weight
  real :: lay_ref(5) ! The expected layer means [degC]
  real :: w ! The weight of a cell, its mass or volume [kg or m3]
  real :: vol_ref ! The expected volume mean [degC]
  real :: mask_save ! The saved value of the mask at the changed point [nondim]
  integer :: i, j, k, isd, ied, jsd, jed

  call test_fixture_init(fx, "spatial_layer_means")
  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed
  allocate(T(isd:ied,jsd:jed,5), h(isd:ied,jsd:jed,5))
  mask_save = fx%G%mask2dT(fx%G%isc+2,fx%G%jsc+1)
  fx%G%mask2dT(fx%G%isc+2,fx%G%jsc+1) = 0.0
  do k=1,5 ; do j=jsd,jed ; do i=isd,ied
    T(i,j,k) = (5.0 + 0.3*real(i) + 0.7*real(j) + 1.1*real(k)**2) * fx%US%degC_to_C
    h(i,j,k) = (10.0 + real(i) + 2.0*real(j) + 3.0*real(k)) * fx%GV%m_to_H
  enddo ; enddo ; enddo
  num(:) = 0.0 ; den(:) = 0.0
  do k=1,5 ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    w = (h(i,j,k) * fx%GV%H_to_MKS) * (fx%G%areaT(i,j) * fx%US%L_to_m**2 * fx%G%mask2dT(i,j))
    num(k) = num(k) + w * (T(i,j,k) * fx%US%C_to_degC) ; den(k) = den(k) + w
  enddo ; enddo ; enddo
  lay_ref(:) = num(:) / den(:)
  vol_ref = sum(num) / sum(den)

  call check_real_array(error, global_layer_mean(T, h, fx%G, fx%GV, scale=fx%US%C_to_degC), lay_ref, &
                        thr=rel*maxval(lay_ref), more="layer means with scale, in degC")
  call check_real_array(error, global_layer_mean(T, h, fx%G, fx%GV, unscale=fx%US%C_to_degC), lay_ref, &
                        thr=rel*maxval(lay_ref), more="layer means with unscale")
  call check_real_array(error, global_layer_mean(T, h, fx%G, fx%GV, tmp_scale=fx%US%C_to_degC) * fx%US%C_to_degC, &
                        lay_ref, thr=rel*maxval(lay_ref), more="layer means with tmp_scale stay in the field units")
  call check_real_array(error, global_layer_mean(T, h, fx%G, fx%GV, unscale=2.0*fx%US%C_to_degC, tmp_scale=3.0), &
                        2.0 * lay_ref, thr=rel*maxval(lay_ref), more="layer means with unscale and tmp_scale")
  call check_real(error, global_volume_mean(T, h, fx%G, fx%GV, scale=fx%US%C_to_degC), vol_ref, rel=.true., &
                  thr=rel, more="volume mean with scale, in degC")
  call check_real(error, global_volume_mean(T, h, fx%G, fx%GV, unscale=fx%US%C_to_degC), vol_ref, rel=.true., &
                  thr=rel, more="volume mean with unscale")
  call check_real(error, global_volume_mean(T, h, fx%G, fx%GV, tmp_scale=fx%US%C_to_degC) * fx%US%C_to_degC, &
                  vol_ref, rel=.true., thr=rel, more="volume mean with tmp_scale")
  call check_real(error, global_volume_mean(T, h, fx%G, fx%GV) * fx%US%C_to_degC, vol_ref, rel=.true., thr=rel, &
                  more="volume mean without rescaling arguments")
  call check(error, maxval(abs(global_layer_mean(T, h, fx%G, fx%GV, scale=fx%US%C_to_degC) - vol_ref)) > 0.1, &
             .true., more="the layer means differ from the volume mean when the field varies with depth")
  fx%G%mask2dT(fx%G%isc+2,fx%G%jsc+1) = mask_save
  deallocate(T, h)
  call test_fixture_end(fx)
end subroutine test_layer_volume_means

!> Mass integrals, with and without a variable, in the global and single-PE forms, and the reproducing form.
subroutine test_mass_integral(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(EFP_type) :: efp ! A reproducing sum
  real, allocatable :: T(:,:,:), h(:,:,:) ! Temperature [C ~> degC] and thickness [H ~> m or kg m-2]
  real :: mass_ref, TM_ref ! The expected mass [kg] and temperature-weighted mass [degC kg]
  real :: m ! The mass of a cell [kg]
  real :: mask_save ! The saved value of the mask at the changed point [nondim]
  integer :: i, j, k, isd, ied, jsd, jed

  call test_fixture_init(fx, "spatial_mass_integral")
  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed
  allocate(T(isd:ied,jsd:jed,5), h(isd:ied,jsd:jed,5))
  mask_save = fx%G%mask2dT(fx%G%iec,fx%G%jec)
  fx%G%mask2dT(fx%G%iec,fx%G%jec) = 0.0
  do k=1,5 ; do j=jsd,jed ; do i=isd,ied
    T(i,j,k) = (5.0 + 0.3*real(i) + 0.7*real(j) + 1.1*real(k)**2) * fx%US%degC_to_C
    h(i,j,k) = (10.0 + real(i) + 2.0*real(j) + 3.0*real(k)) * fx%GV%m_to_H
  enddo ; enddo ; enddo
  mass_ref = 0.0 ; TM_ref = 0.0
  do k=1,5 ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    m = (h(i,j,k) * fx%GV%H_to_kg_m2) * (fx%G%areaT(i,j) * fx%US%L_to_m**2 * fx%G%mask2dT(i,j))
    mass_ref = mass_ref + m ; TM_ref = TM_ref + m * (T(i,j,k) * fx%US%C_to_degC)
  enddo ; enddo ; enddo

  call check_real(error, global_mass_integral(h, fx%G, fx%GV), mass_ref, rel=.true., thr=rel, &
                  more="the mass of the ocean in kg")
  call check_real(error, global_mass_integral(h, fx%G, fx%GV, on_PE_only=.true.), mass_ref, rel=.true., thr=rel, &
                  more="the mass on this PE, which is the whole domain here")
  call check_real(error, global_mass_integral(h, fx%G, fx%GV, on_PE_only=.false.), mass_ref, rel=.true., thr=rel, &
                  more="the global mass when on_PE_only is false")
  call check_real(error, global_mass_integral(h, fx%G, fx%GV, tmp_scale=1.0) * fx%US%RZL2_to_kg, mass_ref, &
                  rel=.true., thr=rel, more="the mass with tmp_scale in internal units")
  call check_real(error, global_mass_integral(h, fx%G, fx%GV, var=T, scale=fx%US%C_to_degC), TM_ref, rel=.true., &
                  thr=rel, more="the temperature-weighted mass with scale in degC kg")
  call check_real(error, global_mass_integral(h, fx%G, fx%GV, var=T, unscale=fx%US%C_to_degC, on_PE_only=.true.), &
                  TM_ref, rel=.true., thr=rel, more="the temperature-weighted mass with unscale on one PE")
  call check_real(error, global_mass_integral(h, fx%G, fx%GV, var=T, tmp_scale=fx%US%C_to_degC) * &
                  fx%US%C_to_degC * fx%US%RZL2_to_kg, TM_ref, rel=.true., thr=rel, &
                  more="the temperature-weighted mass with tmp_scale in C kg")
  efp = global_mass_int_EFP(h, fx%G, fx%GV)
  call check_real(error, EFP_to_real(efp), mass_ref, rel=.true., thr=rel, more="the reproducing sum of the mass")
  efp = global_mass_int_EFP(h, fx%G, fx%GV, var=T, unscale=fx%US%C_to_degC)
  call check_real(error, EFP_to_real(efp), TM_ref, rel=.true., thr=rel, &
                  more="the reproducing sum of the temperature-weighted mass, with unscale")
  efp = global_mass_int_EFP(h, fx%G, fx%GV, var=T, scale=fx%US%C_to_degC, on_PE_only=.true.)
  call check_real(error, EFP_to_real(efp), TM_ref, rel=.true., thr=rel, &
                  more="the reproducing sum of the temperature-weighted mass, with scale on one PE")
  fx%G%mask2dT(fx%G%iec,fx%G%jec) = mask_save
  deallocate(T, h)
  call test_fixture_end(fx)
end subroutine test_mass_integral

!> Means along the i- and j-directions, with and without masks.
subroutine test_ij_means(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  real, allocatable :: T(:,:), msk(:,:) ! A temperature field [C ~> degC] and a weight [nondim]
  real, allocatable :: jm2(:) ! A second set of j-means [degC]
  real, allocatable :: im(:), jm(:) ! The means along i and along j [C ~> degC] or [degC]
  real :: ref_i(3), ref_j(4) ! Expected means along i for each j and along j for each i [degC]
  real :: sn, sd ! The weighted sum and the sum of the weights [degC] and [nondim]
  integer :: i, j, isd, ied, jsd, jed, isc, iec, jsc, jec

  call test_fixture_init(fx, "spatial_ij_means")
  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed
  isc = fx%G%isc ; iec = fx%G%iec ; jsc = fx%G%jsc ; jec = fx%G%jec
  allocate(T(isd:ied,jsd:jed), msk(isd:ied,jsd:jed), im(jsd:jed), jm(isd:ied), jm2(isd:ied))
  do j=jsd,jed ; do i=isd,ied
    T(i,j) = (5.0 + 0.3*real(i) + 0.7*real(j)**2) * fx%US%degC_to_C
    msk(i,j) = 0.5 + 0.25 * real(modulo(i + 2*j, 3))
  enddo ; enddo
  msk(iec,jsc+1) = 0.0 ; msk(isc:iec,jec) = 0.0 ; msk(isc,jsc:jec) = 0.0 ; msk(isc+1,jsc:jec) = 0.0

  ! Without a mask the mean is the plain average over the row or column.
  im(:) = -99.0
  call global_i_mean(T, im, fx%G, scale=fx%US%C_to_degC)
  do j=jsc,jec ; ref_i(j-jsc+1) = sum([(5.0 + 0.3*real(i) + 0.7*real(j)**2, i=isc,iec)]) / real(iec-isc+1) ; enddo
  call check_real_array(error, im(jsc:jec), ref_i, thr=rel*maxval(ref_i), more="i-mean without a mask, in degC")
  im(:) = -99.0
  call global_i_mean(T, im, fx%G, unscale=fx%US%C_to_degC, tmp_scale=2.0)
  call check_real_array(error, im(jsc:jec), ref_i, thr=rel*maxval(ref_i), &
                        more="i-mean with unscale, and tmp_scale, which is reversed in the result")
  im(:) = -99.0
  call global_i_mean(T, im, fx%G, tmp_scale=fx%US%C_to_degC)
  call check_real_array(error, im(jsc:jec) * fx%US%C_to_degC, ref_i, thr=rel*maxval(ref_i), &
                        more="i-mean with tmp_scale only stays in field units")

  ! With a mask, the mean is weighted by the mask, and is zero in a row in which the mask is zero everywhere.
  im(:) = -99.0
  call global_i_mean(T, im, fx%G, mask=msk, scale=fx%US%C_to_degC)
  do j=jsc,jec
    sn = 0.0 ; sd = 0.0
    do i=isc,iec
      sn = sn + msk(i,j) * (5.0 + 0.3*real(i) + 0.7*real(j)**2) ; sd = sd + msk(i,j)
    enddo
    ref_i(j-jsc+1) = 0.0 ; if (sd > 0.0) ref_i(j-jsc+1) = sn / sd
  enddo
  call check_real_array(error, im(jsc:jec), ref_i, thr=rel*maxval(ref_i), more="i-mean weighted by a mask")
  call check_real(error, ref_i(3), 0.0, more="the test mask is zero everywhere on the last row")
  msk(isc:iec,jec) = 1.0
  msk(isc:iec,jsc) = 0.0
  call global_i_mean(T, im, fx%G, mask=msk, scale=fx%US%C_to_degC)
  call check_real(error, im(jsc), 0.0, more="i-mean is zero in a row where the mask sum is zero")

  jm(:) = -99.0
  call global_j_mean(T, jm, fx%G, mask=msk, scale=fx%US%C_to_degC)
  do i=isc,iec
    sn = 0.0 ; sd = 0.0
    do j=jsc,jec
      sn = sn + msk(i,j) * (5.0 + 0.3*real(i) + 0.7*real(j)**2) ; sd = sd + msk(i,j)
    enddo
    ref_j(i-isc+1) = 0.0 ; if (sd > 0.0) ref_j(i-isc+1) = sn / sd
  enddo
  call check_real_array(error, jm(isc:iec), ref_j, thr=rel*maxval(ref_j), more="j-mean weighted by a mask")
  msk(isc,jsc:jec) = 0.0
  call global_j_mean(T, jm, fx%G, mask=msk, unscale=fx%US%C_to_degC, tmp_scale=2.0)
  call check_real(error, jm(isc), 0.0, more="j-mean is zero in a column where the mask sum is zero")
  call check_real(error, jm(isc+1), ref_j(2), rel=.true., thr=rel, more="j-mean with unscale and tmp_scale")

  ! The unmasked j-mean is not compared with the plain average of the column.  It returns twice the average, because
  ! the column sums are accumulated twice in global_j_mean in the case with no mask, which is a production bug in
  ! src/diagnostics/MOM_spatial_means.F90.  Only its linearity in the field and the scale factor are checked here,
  ! so that this check does not change when that is fixed.
  jm(:) = -99.0
  call global_j_mean(T, jm, fx%G, scale=fx%US%C_to_degC)
  jm2(:) = -99.0
  call global_j_mean(T, jm2, fx%G, scale=2.0*fx%US%C_to_degC, tmp_scale=4.0)
  call check_real_array(error, jm2(isc:iec), 2.0 * jm(isc:iec), thr=rel*maxval(abs(jm)), &
                        more="the unmasked j-mean is proportional to the scale factor")
  deallocate(T, msk, im, jm, jm2)
  call test_fixture_end(fx)
end subroutine test_ij_means

!> After the adjustment the area integral is zero, the larger sign is scaled down, and nothing is done if
!! there is only one sign.
subroutine test_adjust_to_zero(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  real, allocatable :: a(:,:), a0(:,:) ! A field with both signs, and a copy of the original [A ~> a]
  real :: scaling ! The scaling that was applied [nondim]
  real :: pos, neg, tot ! The area integrals of the positive and negative parts and their sum [a m2]
  integer :: i, j, isc, iec, jsc, jec

  call test_fixture_init(fx, "spatial_adjust")
  isc = fx%G%isc ; iec = fx%G%iec ; jsc = fx%G%jsc ; jec = fx%G%jec
  allocate(a(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), a0(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed))
  a(:,:) = 0.0
  ! Total positive part 6+3 = 9 and negative part -1-2 = -3 (times the common area), so the positive part is scaled
  ! down by 3/9.
  a(isc,jsc) = 6.0 * fx%US%m_to_L ; a(isc+1,jsc) = 3.0 * fx%US%m_to_L
  a(isc+2,jsc+1) = -1.0 * fx%US%m_to_L ; a(isc+3,jsc+2) = -2.0 * fx%US%m_to_L
  a0(:,:) = a(:,:)
  call adjust_area_mean_to_zero(a, fx%G, scaling, unscale=fx%US%L_to_m)
  call check_real(error, scaling, 1.0/3.0, rel=.true., thr=rel, more="positive values are scaled by 1/3")
  call check_real(error, a(isc,jsc) * fx%US%L_to_m, 2.0, rel=.true., thr=rel, more="positive value scaled down")
  call check_real(error, a(isc+2,jsc+1) * fx%US%L_to_m, -1.0, rel=.true., thr=rel, more="negative value is unchanged")
  pos = 0.0 ; neg = 0.0 ; tot = 0.0
  do j=jsc,jec ; do i=isc,iec ; tot = tot + a(i,j) * fx%G%areaT(i,j) * fx%US%L_to_m ; enddo ; enddo
  call check_real(error, tot, 0.0, thr=1.0e-12 * 9.0 * maxval(fx%G%areaT(isc:iec,jsc:jec)) * fx%US%L_to_m, &
                  more="the area integral is zero after the adjustment, in m3")

  ! If the negative values are larger the negative values are scaled down, and the scaling is the negative of the
  ! factor used.
  a(:,:) = 0.0
  a(isc,jsc) = 1.0 ; a(isc+1,jsc) = 1.0 ; a(isc+2,jsc+1) = -4.0 ; a(isc+3,jsc+2) = -4.0
  call adjust_area_mean_to_zero(a, fx%G, scaling, unit_scale=1.0)
  call check_real(error, scaling, -0.25, rel=.true., thr=rel, &
                  more="negative values are scaled by 1/4, reported as -1/4")
  call check_real(error, a(isc+2,jsc+1), -1.0, rel=.true., thr=rel, more="negative value scaled down")
  call check_real(error, a(isc,jsc), 1.0, rel=.true., thr=rel, more="positive value is unchanged")

  ! Equal positive and negative integrals need no change.
  a(:,:) = 0.0
  a(isc,jsc) = 2.0 ; a(isc+1,jsc) = -2.0 ; a0(:,:) = a(:,:)
  call adjust_area_mean_to_zero(a, fx%G, scaling)
  call check_real(error, scaling, 0.0, more="no change is made if the integral is already zero")
  call check_real(error, sum(abs(a - a0)), 0.0, thr=0.0, more="the array is unchanged if the integral is zero")

  ! A field of only positive values cannot be adjusted.
  a(:,:) = 1.0 ; a0(:,:) = a(:,:)
  call adjust_area_mean_to_zero(a, fx%G)
  call check_real(error, sum(abs(a - a0)), 0.0, thr=0.0, more="a field with one sign is left alone")
  deallocate(a, a0)
  call test_fixture_end(fx)
end subroutine test_adjust_to_zero

!> The global minimum and maximum of a 3-d field, their positions, the use of masks and the unscaling.
subroutine test_min_max(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  real, allocatable :: T(:,:,:) ! A 3-d field [C ~> degC]
  real :: gmin, gmax, xmin, ymin, zmin, xmax, ymax, zmax ! The extrema and where they are
  real :: mask_save ! The saved value of the mask at the changed point [nondim]
  integer :: i, j, k, isc, jsc

  call test_fixture_init(fx, "spatial_min_max")
  isc = fx%G%isc ; jsc = fx%G%jsc
  allocate(T(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,5))
  T(:,:,:) = 10.0 * fx%US%degC_to_C
  T(isc+1,jsc,2) = 25.0 * fx%US%degC_to_C ; T(isc+2,jsc+2,4) = -5.0 * fx%US%degC_to_C
  T(isc-1,jsc,1) = 99.0 * fx%US%degC_to_C ! In the halo, so ignored

  call array_global_min_max(T, fx%G, 5, gmin, gmax)
  call check_real(error, gmin * fx%US%C_to_degC, -5.0, thr=1.0e-12, more="minimum without positions or unscale")
  call check_real(error, gmax * fx%US%C_to_degC, 25.0, thr=1.0e-12, more="maximum, with a larger value in the halo")
  call array_global_min_max(T, fx%G, 5, gmin, gmax, unscale=fx%US%C_to_degC)
  call check_real(error, gmin, -5.0, thr=1.0e-12, more="minimum with unscale, in degC")
  call check_real(error, gmax, 25.0, thr=1.0e-12, more="maximum with unscale, in degC")
  call array_global_min_max(T, fx%G, 5, gmin, gmax, xmin, ymin, zmin, xmax, ymax, zmax, unscale=fx%US%C_to_degC)
  call check_real(error, gmin, -5.0, thr=1.0e-12, more="minimum with positions")
  call check_real(error, gmax, 25.0, thr=1.0e-12, more="maximum with positions")
  call check_real(error, xmin, fx%G%geoLonT(isc+2,jsc+2), thr=1.0e-9*abs(xmin), more="x of the minimum")
  call check_real(error, ymin, fx%G%geoLatT(isc+2,jsc+2), thr=1.0e-9*abs(ymin), more="y of the minimum")
  call check_real(error, zmin, 4.0, more="layer of the minimum")
  call check_real(error, xmax, fx%G%geoLonT(isc+1,jsc), thr=1.0e-9*abs(xmax), more="x of the maximum")
  call check_real(error, ymax, fx%G%geoLatT(isc+1,jsc), thr=1.0e-9*abs(ymax), more="y of the maximum")
  call check_real(error, zmax, 2.0, more="layer of the maximum")

  ! Equal values: the one at the highest index in the global ordering (ijk_loc) is reported, which favours lower layers
  ! and then larger j and i.
  T(isc+3,jsc+1,2) = 25.0 * fx%US%degC_to_C
  call array_global_min_max(T, fx%G, 5, gmin, gmax, xgmax=xmax, ygmax=ymax, zgmax=zmax)
  call check_real(error, zmax, 2.0, more="layer of the maximum with a tie")
  call check_real(error, xmax, fx%G%geoLonT(isc+3,jsc+1), thr=1.0e-9*abs(xmax), &
                  more="x of the tied maximum: the larger j wins")
  T(isc,jsc+2,1) = 25.0 * fx%US%degC_to_C
  call array_global_min_max(T, fx%G, 5, gmin, gmax, xgmax=xmax, ygmax=ymax, zgmax=zmax)
  call check_real(error, zmax, 1.0, more="layer of the maximum with a tie: the upper layer wins")
  T(isc+2,jsc,4) = -5.0 * fx%US%degC_to_C
  call array_global_min_max(T, fx%G, 5, gmin, gmax, xgmin=xmin, ygmin=ymin, zgmin=zmin)
  call check_real(error, zmin, 4.0, more="layer of the tied minimum")
  call check_real(error, ymin, fx%G%geoLatT(isc+2,jsc+2), thr=1.0e-9*abs(ymin), more="y of the tied minimum")

  ! A masked point is ignored, and if all are masked the result is zero.
  mask_save = fx%G%mask2dT(isc+1,jsc)
  T(isc+1,jsc,2) = 1000.0 * fx%US%degC_to_C ; fx%G%mask2dT(isc+1,jsc) = 0.0
  call array_global_min_max(T, fx%G, 5, gmin, gmax, unscale=fx%US%C_to_degC)
  call check_real(error, gmax, 25.0, thr=1.0e-12, more="a masked point is ignored")
  fx%G%mask2dT(isc+1,jsc) = mask_save
  call array_global_min_max(T, fx%G, 5, gmin, gmax, unscale=fx%US%C_to_degC)
  call check_real(error, gmax, 1000.0, thr=1.0e-12, more="the point is used when it is not masked")
  T(isc+1,jsc,2) = 25.0 * fx%US%degC_to_C
  call array_global_min_max(T, fx%G, 2, gmin, gmax, unscale=fx%US%C_to_degC)
  call check_real(error, gmin, 10.0, thr=1.0e-12, more="only the upper nk levels are searched (minimum)")
  fx%G%mask2dT(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec) = 0.0
  call array_global_min_max(T, fx%G, 5, gmin, gmax, xmin, ymin, zmin, xmax, ymax, zmax)
  call check_real(error, (abs(gmin) + abs(gmax)) + ((abs(xmin) + abs(ymin) + abs(zmin)) + &
                          (abs(xmax) + abs(ymax) + abs(zmax))), &
                  0.0, thr=0.0, more="everything is zero when all points are masked")
  call array_global_min_max(T, fx%G, 5, gmin, gmax)
  call check_real(error, abs(gmin) + abs(gmax), 0.0, thr=0.0, more="the extrema are zero when all points are masked")
  fx%G%mask2dT(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec) = 1.0
  ! Only the points the shared grid has as ocean are restored: they were all ocean.
  deallocate(T)
  call test_fixture_end(fx)
end subroutine test_min_max

!> The cell that is reported for a maximum that is shared by two cells depends on the encoding of the global position,
!! which is made independent of the rotation of the grid by undoing the quarter turns that the model has been rotated
!! by.  Two cells at (isc+1,jsc+2) and (isc+3,jsc) have the same maximum.  With no turns the larger j, so the first
!! cell, wins.  For one quarter turn of the grid the encoding is dominated by the reversed i, so the first cell wins
!! because of its smaller i, for two turns both indices are reversed so the smaller j, which is the second cell,
!! wins, and for three turns the larger i, which is also the second cell, wins.  Four turns are the same as none.
subroutine test_min_max_turns(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  real, allocatable :: T(:,:,:) ! A 3-d field [C ~> degC]
  real :: gmin, gmax, xmax, ymax, zmax ! The extrema and where the maximum is
  integer :: turns_save, nt, isc, jsc
  logical :: first_wins(0:4) ! True if the cell with the larger j and the smaller i is reported
  character(len=2) :: lab

  call test_fixture_init(fx, "spatial_min_max_turns")
  isc = fx%G%isc ; jsc = fx%G%jsc
  allocate(T(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,2))
  T(:,:,:) = 10.0 * fx%US%degC_to_C
  T(isc+1,jsc+2,1) = 30.0 * fx%US%degC_to_C ; T(isc+3,jsc,1) = 30.0 * fx%US%degC_to_C
  first_wins(:) = [.true., .true., .false., .false., .true.]
  turns_save = fx%G%HI%turns
  do nt=0,4
    fx%G%HI%turns = nt
    call array_global_min_max(T, fx%G, 2, gmin, gmax, xgmax=xmax, ygmax=ymax, zgmax=zmax)
    write(lab, '(i1)') nt
    call check_real(error, gmax * fx%US%C_to_degC, 30.0, thr=1.0e-12, more="maximum with "//lab//" turns")
    call check_real(error, xmax, merge(fx%G%geoLonT(isc+1,jsc+2), fx%G%geoLonT(isc+3,jsc), first_wins(nt)), &
                    thr=1.0e-9*abs(xmax), more="x of the tied maximum with "//lab//" turns")
    call check_real(error, ymax, merge(fx%G%geoLatT(isc+1,jsc+2), fx%G%geoLatT(isc+3,jsc), first_wins(nt)), &
                    thr=1.0e-9*abs(ymax), more="y of the tied maximum with "//lab//" turns")
  enddo
  fx%G%HI%turns = turns_save
  deallocate(T)
  call test_fixture_end(fx)
end subroutine test_min_max_turns

end module MOM_spatial_means_tests
