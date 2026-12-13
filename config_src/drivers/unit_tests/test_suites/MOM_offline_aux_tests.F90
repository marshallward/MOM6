! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the kernels of the offline tracer transport in MOM_offline_aux: the updates of the layer thicknesses by
!! horizontal and vertical mass fluxes, the limiting of mass fluxes, the redistribution of the residual transports,
!! the synthetic diurnal cycle of shortwave radiation, and the reading of the input fields from files and arrays.
!!
!! The tests use the shared grid of the test fixture, which a driver sets to an 8 x 6 spherical grid that covers
!! 360 degrees of longitude and 60 degrees of latitude, so that the cell areas differ with latitude.  The grid
!! is periodic in x and has walls to the north and south.  Fluxes are set as fractions of the volume of the cell
!! that they leave, so the tests do not depend on the units of the model, and results are compared in MKS units
!! or as fractions of volumes.  The expected values come from conservation (the volume of the ocean changes
!! only through the faces of the domain that are open, and the column integral of a transport is not changed by
!! redistributing it), limiting cases (small fluxes are not changed), hand calculation of the documented rules
!! of the flux limiter and the redistribution, and the definition of the daily mean of the solar zenith angle.
module MOM_offline_aux_tests

use astronomy_mod, only : astronomy_init
use MOM_forcing_type, only : forcing, allocate_forcing_type, deallocate_forcing_type
use MOM_offline_aux, only : update_h_horizontal_flux, update_h_vertical_flux, limit_mass_flux_3d
use MOM_offline_aux, only : distribute_residual_uh_barotropic, distribute_residual_vh_barotropic
use MOM_offline_aux, only : distribute_residual_uh_upwards, distribute_residual_vh_upwards
use MOM_offline_aux, only : next_modulo_time, offline_add_diurnal_sw
use MOM_offline_aux, only : update_offline_from_files, update_offline_from_arrays
use MOM_offline_test_utils, only : write_offline_files, flux_pattern
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, check_real_array
use MOM_time_manager, only : time_type, set_time, set_date, set_calendar_type, get_calendar_type, GREGORIAN
use MOM_time_manager, only : operator(+)
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

contains

!> Collect the tests of the offline tracer kernels
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("next_modulo_time loops over the time levels", test_next_modulo_time), &
    new_unittest("horizontal flux convergence updates thicknesses and conserves volume", test_h_horizontal), &
    new_unittest("vertical flux convergence updates thicknesses and conserves column volume", test_h_vertical), &
    new_unittest("small mass fluxes are not limited", test_limit_small), &
    new_unittest("large mass fluxes are scaled by the documented factor", test_limit_large), &
    new_unittest("limited mass fluxes never remove more than the content of a cell", test_limit_property), &
    new_unittest("barotropic redistribution of zonal and meridional residuals", test_barotropic), &
    new_unittest("upwards redistribution fills layers above", test_upwards), &
    new_unittest("upwards redistribution of more than the column can hold", test_upwards_overflow), &
    new_unittest("the synthetic diurnal cycle integrates to the daily mean", test_diurnal), &
    new_unittest("fields are copied from the arrays of the input files", test_from_arrays), &
    new_unittest("fields are read from files", test_from_files) ]
end subroutine collect_tests

! ----------------------------------------------------------------------------------------------------------------
!  Helpers
! ----------------------------------------------------------------------------------------------------------------

!> The thickness of layer k of the model state of these tests [m]: the layers differ so that the vertical
!! distribution of the transports matters
real function h_layer_m(k)
  integer, intent(in) :: k !< The layer index

  h_layer_m = 60.0 + 20.0 * real(k)
end function h_layer_m

!> Fill the layer thicknesses with the values h_layer_m, in the whole data domain
subroutine fill_h(fx, h)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  real, allocatable, intent(out) :: h(:,:,:) !< The layer thicknesses [H ~> m or kg m-2]
  integer :: k

  allocate(h(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke))
  do k=1,fx%GV%ke ; h(:,:,k) = h_layer_m(k) * fx%GV%m_to_H ; enddo
end subroutine fill_h

!> The volume of a cell [H L2 ~> m3 or kg] with the thickness of the layer k of the tests
real function cell_vol(fx, i, j, k)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  integer,                 intent(in) :: i  !< The i-index of the cell
  integer,                 intent(in) :: j  !< The j-index of the cell
  integer,                 intent(in) :: k  !< The layer index

  cell_vol = (h_layer_m(k) * fx%GV%m_to_H) * fx%G%areaT(i,j)
end function cell_vol

!> The volume that a cell has when its thickness is scaled to Angstrom_H [m3]
real function total_volume_m3(fx, h)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  real, intent(in) :: h(fx%G%isd:,fx%G%jsd:,:) !< The layer thicknesses [H ~> m or kg m-2]
  integer :: i, j, k

  total_volume_m3 = 0.0
  do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    total_volume_m3 = total_volume_m3 + (h(i,j,k) * fx%GV%H_to_m) * (fx%G%areaT(i,j) * fx%US%L_to_m**2)
  enddo ; enddo ; enddo
end function total_volume_m3

! ----------------------------------------------------------------------------------------------------------------
!  Tests
! ----------------------------------------------------------------------------------------------------------------

!> The time index that follows a given one, which wraps from the last level to the first.  By hand: the index
!! after n is n + 1, except that the one after numtime is 1; mod(inidx+1, numtime) is zero there.
subroutine test_next_modulo_time(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check(error, next_modulo_time(1, 3), 2, more="level 2 follows level 1 of 3")
  call check(error, next_modulo_time(2, 3), 3, more="level 3 follows level 2 of 3")
  call check(error, next_modulo_time(3, 3), 1, more="level 1 follows the last level of 3")
  call check(error, next_modulo_time(1, 1), 1, more="a single level repeats")
  call check(error, next_modulo_time(12, 12), 1, more="level 1 follows the last level of 12")
  call check(error, next_modulo_time(5, 12), 6, more="level 6 follows level 5 of 12")
end subroutine test_next_modulo_time

!> The thickness update from the convergence of the horizontal fluxes.  The expected values are the cell volume
!! plus the net inflow, divided by the area, so the cell volumes of the domain change only by the transports through
!! the open faces, which cancel because the domain is periodic and the faces on the walls carry nothing.
!! A flux that removes more than the content of a cell leaves the minimum thickness, Angstrom_H.
subroutine test_h_horizontal(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  real, allocatable :: h_pre(:,:,:), h_new(:,:,:) ! Thicknesses before and after [H ~> m or kg m-2]
  real, allocatable :: uh(:,:,:), vh(:,:,:) ! Transports [H L2 ~> m3 or kg]
  real :: expected ! The expected thickness [H ~> m or kg m-2]
  real :: vol0, vol1 ! The volume of the ocean before and after [m3]
  integer :: i, j, k

  call test_fixture_init(fx, "offline_aux_hflux")
  associate (G => fx%G, GV => fx%GV)
    call fill_h(fx, h_pre)
    allocate(h_new, mold=h_pre) ; h_new(:,:,:) = 0.0
    allocate(uh(G%IsdB:G%IedB, G%jsd:G%jed, GV%ke), vh(G%isd:G%ied, G%JsdB:G%JedB, GV%ke))
    ! 5% of the volume of the smallest cell in the first layer, scaled by the pattern and a factor for each layer
    do k=1,GV%ke ; do j=G%jsd,G%jed ; do i=G%IsdB,G%IedB
      uh(i,j,k) = 0.05 * (1.0 + 0.1*real(k)) * minval(G%areaT) * (h_layer_m(1) * GV%m_to_H) * &
                  flux_pattern(fx, i, j, 1)
    enddo ; enddo ; enddo
    do k=1,GV%ke ; do j=G%JsdB,G%JedB ; do i=G%isd,G%ied
      vh(i,j,k) = 0.05 * (1.0 + 0.1*real(k)) * minval(G%areaT) * (h_layer_m(1) * GV%m_to_H) * &
                  flux_pattern(fx, i, j, 2)
    enddo ; enddo ; enddo
    call update_h_horizontal_flux(G, GV, uh, vh, h_pre, h_new)

    do k=1,GV%ke ; do j=G%jsc,G%jec ; do i=G%isc,G%iec
      expected = h_pre(i,j,k) + (((uh(i-1,j,k) - uh(i,j,k)) + (vh(i,j-1,k) - vh(i,j,k))) * G%IareaT(i,j))
      call check_real(error, h_new(i,j,k)*GV%H_to_m, expected*GV%H_to_m, thr=1.0e-12, rel=.true., &
                      more="thickness is the old volume plus the net inflow, divided by the area [m]")
    enddo ; enddo ; enddo
    vol0 = total_volume_m3(fx, h_pre) ; vol1 = total_volume_m3(fx, h_new)
    call check_real(error, vol1, vol0, thr=1.0e-12, rel=.true., &
                    more="the volume of the ocean is conserved by transports that only move water [m3]")

    ! A uniform eastward flux in a periodic domain, with the same flux through every zonal face of a row, does
    ! not change any thickness
    do k=1,GV%ke ; do j=G%jsd,G%jed ; do i=G%IsdB,G%IedB
      uh(i,j,k) = 0.3 * (1.0 + 0.1*real(j)) * (h_layer_m(1) * GV%m_to_H) * minval(G%areaT)
    enddo ; enddo ; enddo
    vh(:,:,:) = 0.0
    call update_h_horizontal_flux(G, GV, uh, vh, h_pre, h_new)
    do k=1,GV%ke ; do j=G%jsc,G%jec ; do i=G%isc,G%iec
      call check_real(error, h_new(i,j,k)*GV%H_to_m, h_pre(i,j,k)*GV%H_to_m, thr=1.0e-12, rel=.true., &
                      more="a flux that is the same through both faces of every cell leaves thicknesses [m]")
    enddo ; enddo ; enddo

    ! A flux that would remove more than the content of a cell leaves Angstrom_H
    uh(:,:,:) = 0.0
    uh(G%isc,G%jsc,2) = 10.0 * cell_vol(fx, G%isc, G%jsc, 2)
    call update_h_horizontal_flux(G, GV, uh, vh, h_pre, h_new)
    call check_real(error, h_new(G%isc,G%jsc,2)*GV%H_to_m, GV%Angstrom_H*GV%H_to_m, thr=0.0, &
                    more="a cell that is emptied by its outflow has the minimum thickness [m]")
    call check_real(error, h_new(G%isc+1,G%jsc,2)*GV%H_to_m, &
                    (h_pre(G%isc+1,G%jsc,2) + uh(G%isc,G%jsc,2)*G%IareaT(G%isc+1,G%jsc))*GV%H_to_m, &
                    thr=1.0e-12, rel=.true., more="the neighbour receives what the first cell sent [m]")
  end associate
  call test_fixture_end(fx)
end subroutine test_h_horizontal

!> The thickness update from the convergence of the vertical entrainment fluxes.  The expected values are the
!! hand-written sums for the top, bottom and interior layers, the column volume changes only by the entrainment
!! through the top (ea of layer 1) and the bottom (eb of the bottom layer), and a negative result is set to zero.
subroutine test_h_vertical(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  real, allocatable :: h_pre(:,:,:), h_new(:,:,:), ea(:,:,:), eb(:,:,:) ! Thicknesses and entrainment [H ~> m or kg m-2]
  real :: expected ! The expected thickness [H ~> m or kg m-2]
  integer :: i, j, k, nz

  call test_fixture_init(fx, "offline_aux_vflux")
  associate (G => fx%G, GV => fx%GV)
    nz = GV%ke
    call fill_h(fx, h_pre)
    allocate(h_new, ea, eb, mold=h_pre)
    h_new(:,:,:) = 0.0
    do k=1,nz ; do j=G%jsd,G%jed ; do i=G%isd,G%ied
      ea(i,j,k) = 0.1 * h_pre(i,j,k) * (1.0 + sin(real(i + 2*j + 3*k)))
      eb(i,j,k) = 0.1 * h_pre(i,j,k) * (1.0 + cos(real(2*i + j + k)))
    enddo ; enddo ; enddo
    ea(:,:,1) = 0.0 ; eb(:,:,nz) = 0.0 ! No exchange through the surface and bottom
    call update_h_vertical_flux(G, GV, ea, eb, h_pre, h_new)
    do j=G%jsc,G%jec ; do i=G%isc,G%iec
      expected = h_pre(i,j,1) + (eb(i,j,1) - ea(i,j,2))
      call check_real(error, h_new(i,j,1)*GV%H_to_m, expected*GV%H_to_m, thr=1.0e-12, rel=.true., &
                      more="top layer gains from below and loses to the layer below [m]")
      expected = h_pre(i,j,3) + ((ea(i,j,3) - eb(i,j,2)) + (eb(i,j,3) - ea(i,j,4)))
      call check_real(error, h_new(i,j,3)*GV%H_to_m, expected*GV%H_to_m, thr=1.0e-12, rel=.true., &
                      more="interior layer thickness changes by the fluxes through both interfaces [m]")
      expected = h_pre(i,j,nz) + (ea(i,j,nz) - eb(i,j,nz-1))
      call check_real(error, h_new(i,j,nz)*GV%H_to_m, expected*GV%H_to_m, thr=1.0e-12, rel=.true., &
                      more="bottom layer thickness changes by the flux through its top interface [m]")
      call check_real(error, sum(h_new(i,j,:))*GV%H_to_m, sum(h_pre(i,j,:))*GV%H_to_m, thr=1.0e-12, rel=.true., &
                      more="column thickness is conserved when nothing enters through the surface or bottom [m]")
    enddo ; enddo

    ! Entrainment through the top and the bottom changes the column thickness by exactly that amount
    ea(:,:,1) = 0.01 * h_pre(:,:,1) ; eb(:,:,nz) = 0.02 * h_pre(:,:,nz)
    call update_h_vertical_flux(G, GV, ea, eb, h_pre, h_new)
    do j=G%jsc,G%jec ; do i=G%isc,G%iec
      call check_real(error, sum(h_new(i,j,:))*GV%H_to_m, (sum(h_pre(i,j,:)) + ea(i,j,1) + eb(i,j,nz))*GV%H_to_m, &
                      thr=1.0e-12, rel=.true., more="the column gains what enters through the top and bottom [m]")
    enddo ; enddo

    ! A layer that loses more than it contains has zero thickness, which this routine does not floor
    ea(:,:,:) = 0.0 ; eb(:,:,:) = 0.0
    ea(G%isc,G%jsc,3) = 5.0 * h_pre(G%isc,G%jsc,3)
    call update_h_vertical_flux(G, GV, ea, eb, h_pre, h_new)
    call check_real(error, h_new(G%isc,G%jsc,2)*GV%H_to_m, 0.0, thr=0.0, &
                    more="the layer that gives away more than it has is empty [m]")
    call check_real(error, h_new(G%isc,G%jsc,3)*GV%H_to_m, (h_pre(G%isc,G%jsc,3) + ea(G%isc,G%jsc,3))*GV%H_to_m, &
                    thr=1.0e-12, rel=.true., more="the layer that receives it has the sum [m]")
  end associate
  call test_fixture_end(fx)
end subroutine test_h_vertical

!> Fluxes that are small compared to the volumes of their cells are not changed by the limiter, because a cell
!! loses less than its volume.
subroutine test_limit_small(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  real, allocatable :: h_pre(:,:,:), ea(:,:,:), eb(:,:,:), ea0(:,:,:), eb0(:,:,:) ! [H ~> m or kg m-2]
  real, allocatable :: uh(:,:,:), vh(:,:,:), uh0(:,:,:), vh0(:,:,:) ! [H L2 ~> m3 or kg]
  integer :: i, j, k, nz

  call test_fixture_init(fx, "offline_aux_limit_small")
  associate (G => fx%G, GV => fx%GV)
    nz = GV%ke
    call fill_h(fx, h_pre)
    allocate(ea, eb, mold=h_pre)
    allocate(uh(G%IsdB:G%IedB, G%jsd:G%jed, nz), vh(G%isd:G%ied, G%JsdB:G%JedB, nz))
    do k=1,nz ; do j=G%jsd,G%jed ; do i=G%IsdB,G%IedB
      uh(i,j,k) = 0.04 * minval(G%areaT) * (h_layer_m(1) * GV%m_to_H) * flux_pattern(fx, i, j, 1)
    enddo ; enddo ; enddo
    do k=1,nz ; do j=G%JsdB,G%JedB ; do i=G%isd,G%ied
      vh(i,j,k) = 0.04 * minval(G%areaT) * (h_layer_m(1) * GV%m_to_H) * flux_pattern(fx, i, j, 2)
    enddo ; enddo ; enddo
    do k=1,nz ; do j=G%jsd,G%jed ; do i=G%isd,G%ied
      ea(i,j,k) = 0.04 * h_pre(i,j,k) * sin(real(i + j + k))
      eb(i,j,k) = 0.04 * h_pre(i,j,k) * cos(real(i - j + k))
    enddo ; enddo ; enddo
    uh0 = uh ; vh0 = vh ; ea0 = ea ; eb0 = eb
    call limit_mass_flux_3d(G, GV, uh, vh, ea, eb, h_pre)
    call check_real_array(error, [uh - uh0], [uh*0.0], thr=0.0, more="small zonal fluxes are not changed")
    call check_real_array(error, [vh - vh0], [vh*0.0], thr=0.0, more="small meridional fluxes are not changed")
    call check_real_array(error, [ea - ea0], [ea*0.0], thr=0.0, more="small entrainment from above is not changed")
    call check_real_array(error, [eb - eb0], [eb*0.0], thr=0.0, more="small entrainment from below is not changed")
  end associate
  call test_fixture_end(fx)
end subroutine test_limit_small

!> A cell that loses more than its volume has its outflows scaled by (volume / total outflow) * 0.5, which is the
!! documented maximum fraction of 0.5 of the cell that may leave in a step when the total is larger than the cell.
!! The cell here loses through its eastern and western faces, the northern face, upwards through the top interface
!! and downwards through the bottom interface, for a total of 5.1 times its volume, and gains nothing, so each
!! outflow is multiplied by 0.5/5.1.  The faces that bring water in from the neighbours are not scaled.
subroutine test_limit_large(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  real, allocatable :: h_pre(:,:,:), ea(:,:,:), eb(:,:,:) ! [H ~> m or kg m-2]
  real, allocatable :: uh(:,:,:), vh(:,:,:) ! [H L2 ~> m3 or kg]
  real :: V, s, h3 ! The cell volume [H L2 ~> m3 or kg], the scale factor [nondim], the thickness [H ~> m or kg m-2]
  integer :: i0, j0, nz

  call test_fixture_init(fx, "offline_aux_limit_large")
  associate (G => fx%G, GV => fx%GV)
    nz = GV%ke
    i0 = G%isc + 2 ; j0 = G%jsc + 2
    call fill_h(fx, h_pre)
    allocate(ea, eb, mold=h_pre) ; ea(:,:,:) = 0.0 ; eb(:,:,:) = 0.0
    allocate(uh(G%IsdB:G%IedB, G%jsd:G%jed, nz), source=0.0)
    allocate(vh(G%isd:G%ied, G%JsdB:G%JedB, nz), source=0.0)
    V = cell_vol(fx, i0, j0, 3) ; h3 = h_pre(i0,j0,3)
    uh(i0,j0,3) = 1.5*V ; uh(i0-1,j0,3) = -1.5*V ; vh(i0,j0,3) = V
    eb(i0,j0,2) = 0.6*h3 ! Upward through the top interface of layer 3
    ea(i0,j0,4) = 0.5*h3 ! Downward through the bottom interface of layer 3
    s = 0.5 / 5.1
    call limit_mass_flux_3d(G, GV, uh, vh, ea, eb, h_pre)
    call check_real(error, uh(i0,j0,3)/V, 1.5*s, thr=1.0e-13, more="eastward outflow is scaled by 0.5/5.1")
    call check_real(error, uh(i0-1,j0,3)/V, -1.5*s, thr=1.0e-13, more="westward outflow is scaled by 0.5/5.1")
    call check_real(error, vh(i0,j0,3)/V, s, thr=1.0e-13, more="northward outflow is scaled by 0.5/5.1")
    call check_real(error, eb(i0,j0,2)/h3, 0.6*s, thr=1.0e-13, more="upward entrainment out of the cell is scaled")
    call check_real(error, ea(i0,j0,4)/h3, 0.5*s, thr=1.0e-13, more="downward entrainment out of the cell is scaled")
    call check_real(error, ((max(0.0, -uh(i0-1,j0,3)) + max(0.0, uh(i0,j0,3))) + max(0.0, vh(i0,j0,3)) + &
                            (eb(i0,j0,2) + ea(i0,j0,4)) * G%areaT(i0,j0)) / V, 0.5, thr=1.0e-13, &
                    more="the total outflow of the limited cell is half of its volume")
    ! Other faces carry nothing and stay that way
    call check_real(error, sum(abs(uh)) + sum(abs(vh)) - (abs(uh(i0,j0,3)) + abs(uh(i0-1,j0,3)) + &
                    abs(vh(i0,j0,3))), 0.0, thr=0.0, more="no other face has a flux")
  end associate
  call test_fixture_end(fx)
end subroutine test_limit_large

!> After limiting a divergent field of large fluxes, every cell in the interior loses no more than its own volume:
!! a cell whose outflow was larger than its volume is limited to half of it, and one whose outflow was below its
!! volume is not changed.  The fluxes that enter a cell are never increased.
subroutine test_limit_property(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  real, allocatable :: h_pre(:,:,:), ea(:,:,:), eb(:,:,:) ! [H ~> m or kg m-2]
  real, allocatable :: uh(:,:,:), vh(:,:,:), uh0(:,:,:), vh0(:,:,:) ! [H L2 ~> m3 or kg]
  real :: out ! The outflow of a cell [H L2 ~> m3 or kg]
  real :: top, bot ! The upward and downward net flux across the interfaces of a cell [H ~> m or kg m-2]
  integer :: i, j, k, nz, nbad, nlim

  call test_fixture_init(fx, "offline_aux_limit_prop")
  associate (G => fx%G, GV => fx%GV)
    nz = GV%ke
    call fill_h(fx, h_pre)
    allocate(ea, eb, mold=h_pre)
    allocate(uh(G%IsdB:G%IedB, G%jsd:G%jed, nz), vh(G%isd:G%ied, G%JsdB:G%JedB, nz))
    do k=1,nz ; do j=G%jsd,G%jed ; do i=G%IsdB,G%IedB
      uh(i,j,k) = 1.5 * minval(G%areaT) * (h_layer_m(1) * GV%m_to_H) * flux_pattern(fx, i, j, 1) * &
                  (1.0 + 0.3*sin(real(3*k + j)))
    enddo ; enddo ; enddo
    do k=1,nz ; do j=G%JsdB,G%JedB ; do i=G%isd,G%ied
      vh(i,j,k) = 1.5 * minval(G%areaT) * (h_layer_m(1) * GV%m_to_H) * flux_pattern(fx, i, j, 2) * &
                  (1.0 + 0.3*cos(real(2*k + i)))
    enddo ; enddo ; enddo
    do k=1,nz ; do j=G%jsd,G%jed ; do i=G%isd,G%ied
      ea(i,j,k) = 0.5 * h_pre(i,j,k) * (1.0 + sin(real(i + j + k)))
      eb(i,j,k) = 0.5 * h_pre(i,j,k) * (1.0 + cos(real(i - j + 2*k)))
    enddo ; enddo ; enddo
    ea(:,:,1) = 0.0 ; eb(:,:,nz) = 0.0
    uh0 = uh ; vh0 = vh
    call limit_mass_flux_3d(G, GV, uh, vh, ea, eb, h_pre)
    nbad = 0 ; nlim = 0
    do k=1,nz ; do j=G%jsc,G%jec ; do i=G%isc,G%iec
      out = (max(0.0, -uh(i-1,j,k)) + max(0.0, uh(i,j,k))) + (max(0.0, -vh(i,j-1,k)) + max(0.0, vh(i,j,k)))
      if (k > 1) then ; top = eb(i,j,k-1) - ea(i,j,k) ; else ; top = -ea(i,j,k) ; endif
      if (k < nz) then ; bot = ea(i,j,k+1) - eb(i,j,k) ; else ; bot = -eb(i,j,k) ; endif
      out = out + (max(0.0, top) + max(0.0, bot)) * G%areaT(i,j)
      if (out > cell_vol(fx, i, j, k) * (1.0 + 1.0e-12)) nbad = nbad + 1
      if (abs(uh(i,j,k)) < abs(uh0(i,j,k)) .or. abs(vh(i,j,k)) < abs(vh0(i,j,k))) nlim = nlim + 1
    enddo ; enddo ; enddo
    call check(error, nbad, 0, more="no interior cell loses more than its volume after limiting")
    call check(error, nlim > 0, .true., more="the test fluxes were large enough that some were limited")
    ! A flux is only ever made smaller
    call check(error, count(abs(uh) > abs(uh0)*(1.0 + 1.0e-14)) + count(abs(vh) > abs(vh0)*(1.0 + 1.0e-14)), 0, &
               more="limiting never increases the size of a flux")
    call check(error, count(uh*uh0 < 0.0) + count(vh*vh0 < 0.0), 0, more="limiting never changes the sign of a flux")
  end associate
  call test_fixture_end(fx)
end subroutine test_limit_property

!> Barotropic redistribution puts the column-integrated transport of each face into the layers in proportion to the
!! volumes of the layers of the cell that the water leaves: the cell to the west or south of a face for a positive
!! transport and the cell to the east or north for a negative one.  The column total of each face is unchanged and
!! a face with a column total of zero ends with no flux.
subroutine test_barotropic(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  real, allocatable :: hvol(:,:,:) ! The cell volumes [H L2 ~> m3 or kg]
  real, allocatable :: uh(:,:,:), vh(:,:,:), uh0(:,:,:), vh0(:,:,:) ! Transports [H L2 ~> m3 or kg]
  real :: sgn ! The sign of the column total of a face, or zero [nondim]
  real :: col, hsum ! A column total of a transport and of the volume of the donor cell [H L2 ~> m3 or kg]
  integer :: i, j, k, nz, ic, jc

  call test_fixture_init(fx, "offline_aux_barotropic")
  associate (G => fx%G, GV => fx%GV)
    nz = GV%ke
    allocate(hvol(G%isd:G%ied, G%jsd:G%jed, nz))
    do k=1,nz ; do j=G%jsd,G%jed ; do i=G%isd,G%ied ; hvol(i,j,k) = cell_vol(fx, i, j, k) ; enddo ; enddo ; enddo
    allocate(uh(G%IsdB:G%IedB, G%jsd:G%jed, nz), vh(G%isd:G%ied, G%JsdB:G%JedB, nz), source=0.0)
    ! The columns have totals that are positive, zero and negative in turn, with different profiles
    do k=1,nz ; do j=G%jsd,G%jed ; do i=G%IsdB,G%IedB
      sgn = real(modulo(i - G%isc + 1, 3) - 1)
      uh(i,j,k) = 0.1 * hvol(G%isc,G%jsc,1) * (real(k) - 1.5) * sgn
    enddo ; enddo ; enddo
    do k=1,nz ; do j=G%JsdB,G%JedB ; do i=G%isd,G%ied
      sgn = real(modulo(j - G%jsc + 1, 3) - 1)
      vh(i,j,k) = 0.1 * hvol(G%isc,G%jsc,1) * (real(k) - 1.5) * sgn
    enddo ; enddo ; enddo
    uh0 = uh ; vh0 = vh
    call distribute_residual_uh_barotropic(G, GV, hvol, uh)
    call distribute_residual_vh_barotropic(G, GV, hvol, vh)

    do j=G%jsc,G%jec ; do ic=G%isc-1,G%iec
      col = sum(uh0(ic,j,:))
      if (col > 0.0) then ; hsum = sum(hvol(ic,j,:)) ; else ; hsum = sum(hvol(ic+1,j,:)) ; endif
      call check_real(error, sum(uh(ic,j,:)) / hvol(G%isc,G%jsc,1), col / hvol(G%isc,G%jsc,1), thr=1.0e-13, &
                      more="the column total of the zonal transport is unchanged")
      do k=1,nz
        if (col > 0.0) then
          call check_real(error, uh(ic,j,k), col * hvol(ic,j,k) / hsum, thr=1.0e-13*abs(col), &
                          more="positive zonal total is spread in proportion to the layers of the western cell")
        elseif (col < 0.0) then
          call check_real(error, uh(ic,j,k), col * hvol(ic+1,j,k) / hsum, thr=1.0e-13*abs(col), &
                          more="negative zonal total is spread in proportion to the layers of the eastern cell")
        else
          call check_real(error, uh(ic,j,k), 0.0, thr=0.0, more="a zero zonal total gives zero transports")
        endif
      enddo
    enddo ; enddo

    ! The meridional faces: the first and last interior columns of faces
    do jc=G%jsc-1,G%jec ; do i=G%isc,G%iec
      col = sum(vh0(i,jc,:))
      if (col > 0.0) then ; hsum = sum(hvol(i,jc,:)) ; else ; hsum = sum(hvol(i,jc+1,:)) ; endif
      call check_real(error, sum(vh(i,jc,:)) / hvol(G%isc,G%jsc,1), col / hvol(G%isc,G%jsc,1), thr=1.0e-13, &
                      more="the column total of the meridional transport is unchanged")
      do k=1,nz
        if (col > 0.0) then
          call check_real(error, vh(i,jc,k), col * hvol(i,jc,k) / hsum, thr=1.0e-13*abs(col), &
                          more="positive meridional total is spread in proportion to the layers of the southern cell")
        elseif (col < 0.0) then
          call check_real(error, vh(i,jc,k), col * hvol(i,jc+1,k) / hsum, thr=1.0e-13*abs(col), &
                          more="negative meridional total is spread in proportion to the layers of the northern cell")
        else
          call check_real(error, vh(i,jc,k), 0.0, thr=0.0, more="a zero meridional total gives zero transports")
        endif
      enddo
    enddo ; enddo
  end associate
  call test_fixture_end(fx)
end subroutine test_barotropic

!> Upwards redistribution of a transport that is larger than the volume of its layer fills the layer, then the layers
!! above it, up to the volume of each layer less a small margin of 0.1 Angstrom_H of thickness, and what is left is
!! passed to the layer below.  All of the layers have the same volume here, and a transport of three times the
!! volume through layer 3 gives the donor cell's capacity (V - 0.1 Angstrom_H area) in layers 3, 2 and 1, and the
!! three margins in layer 4.  The same holds for transports to the west and south, which are limited by the volumes
!! of the cells that they enter, and for the meridional component.
subroutine test_upwards(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  real, allocatable :: hvol(:,:,:) ! The cell volumes [H L2 ~> m3 or kg]
  real, allocatable :: uh(:,:,:), vh(:,:,:), uh0(:,:,:), vh0(:,:,:) ! Transports [H L2 ~> m3 or kg]
  real :: V, cap, marg ! A cell volume, its capacity and the margin [H L2 ~> m3 or kg]
  integer :: i0, j0, k, nz

  call test_fixture_init(fx, "offline_aux_upwards")
  associate (G => fx%G, GV => fx%GV)
    nz = GV%ke
    i0 = G%isc + 2 ; j0 = G%jsc + 2
    allocate(hvol(G%isd:G%ied, G%jsd:G%jed, nz))
    do k=1,nz ; hvol(:,:,k) = 100.0 * GV%m_to_H * G%areaT(:,:) ; enddo
    allocate(uh(G%IsdB:G%IedB, G%jsd:G%jed, nz), vh(G%isd:G%ied, G%JsdB:G%JedB, nz), source=0.0)

    ! A transport to the east is limited by the volume of the cell to the west of the face (i0)
    V = hvol(i0,j0,3) ; marg = 0.1 * GV%Angstrom_H * G%areaT(i0,j0) ; cap = V - marg
    uh(i0,j0,3) = 3.0 * V
    call distribute_residual_uh_upwards(G, GV, hvol, uh)
    call check_real_array(error, uh(i0,j0,:)/V, [cap/V, cap/V, cap/V, 3.0*marg/V, 0.0], thr=1.0e-12, &
                          more="eastward transport of 3 volumes fills layers 3, 2 and 1, and the margin goes below")
    call check_real(error, sum(uh(i0,j0,:))/V, 3.0, thr=1.0e-12, more="the column total of the eastward transport")
    call check_real(error, sum(abs(uh)) - sum(abs(uh(i0,j0,:))), 0.0, thr=0.0, more="no other face has transport")

    ! A transport to the west is limited by the volume of the cell to the east of the face
    uh(:,:,:) = 0.0
    V = hvol(i0+1,j0,3) ; marg = 0.1 * GV%Angstrom_H * G%areaT(i0+1,j0) ; cap = V - marg
    uh(i0,j0,3) = -3.0 * V
    call distribute_residual_uh_upwards(G, GV, hvol, uh)
    call check_real_array(error, uh(i0,j0,:)/V, [-cap/V, -cap/V, -cap/V, -3.0*marg/V, 0.0], thr=1.0e-12, &
                          more="westward transport of 3 volumes fills layers 3, 2 and 1, and the margin goes below")

    ! A small transport stays where it is
    uh(:,:,:) = 0.0
    uh(i0,j0,2) = 0.2 * hvol(i0,j0,2) ; uh(i0,j0,4) = 0.3 * hvol(i0,j0,4)
    uh0 = uh
    call distribute_residual_uh_upwards(G, GV, hvol, uh)
    call check_real_array(error, [uh(i0,j0,:)/V], [uh0(i0,j0,:)/V], thr=1.0e-13, &
                          more="transports that fit in their own layers are not moved")

    ! The meridional component, with the same rules, to the north and to the south
    V = hvol(i0,j0,3) ; marg = 0.1 * GV%Angstrom_H * G%areaT(i0,j0) ; cap = V - marg
    vh(i0,j0,3) = 3.0 * V
    call distribute_residual_vh_upwards(G, GV, hvol, vh)
    call check_real_array(error, vh(i0,j0,:)/V, [cap/V, cap/V, cap/V, 3.0*marg/V, 0.0], thr=1.0e-12, &
                          more="northward transport of 3 volumes fills layers 3, 2 and 1, and the margin goes below")
    vh(:,:,:) = 0.0
    V = hvol(i0,j0+1,3) ; marg = 0.1 * GV%Angstrom_H * G%areaT(i0,j0+1) ; cap = V - marg
    vh(i0,j0,3) = -3.0 * V
    call distribute_residual_vh_upwards(G, GV, hvol, vh)
    call check_real_array(error, vh(i0,j0,:)/V, [-cap/V, -cap/V, -cap/V, -3.0*marg/V, 0.0], thr=1.0e-12, &
                          more="southward transport of 3 volumes fills layers 3, 2 and 1, and the margin goes below")
    vh(:,:,:) = 0.0
    vh(i0,j0,2) = 0.2 * hvol(i0,j0,2) ; vh(i0,j0,4) = 0.3 * hvol(i0,j0,4) ; vh0 = vh
    call distribute_residual_vh_upwards(G, GV, hvol, vh)
    call check_real_array(error, [vh(i0,j0,:)/V], [vh0(i0,j0,:)/V], thr=1.0e-13, &
                          more="meridional transports that fit in their own layers are not moved")
  end associate
  call test_fixture_end(fx)
end subroutine test_upwards

!> If the transport is more than the whole column can hold, the layers are all filled to their capacities, and the
!! excess is put in the bottom layer, with a warning that the tracer may not be conserved.  Here 6 volumes through
!! layer 3 of a column of 5 equal layers gives the capacity in layers 1 to 4 and the rest, 6V - 4 cap, in layer 5.
!! The column total is unchanged.
subroutine test_upwards_overflow(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  real, allocatable :: hvol(:,:,:) ! The cell volumes [H L2 ~> m3 or kg]
  real, allocatable :: uh(:,:,:), vh(:,:,:) ! Transports [H L2 ~> m3 or kg]
  real :: V, cap ! A cell volume and its capacity [H L2 ~> m3 or kg]
  integer :: i0, j0, k, nz

  call test_fixture_init(fx, "offline_aux_upwards_over")
  associate (G => fx%G, GV => fx%GV)
    nz = GV%ke
    i0 = G%isc + 1 ; j0 = G%jsc + 1
    allocate(hvol(G%isd:G%ied, G%jsd:G%jed, nz))
    do k=1,nz ; hvol(:,:,k) = 100.0 * GV%m_to_H * G%areaT(:,:) ; enddo
    allocate(uh(G%IsdB:G%IedB, G%jsd:G%jed, nz), vh(G%isd:G%ied, G%JsdB:G%JedB, nz), source=0.0)
    V = hvol(i0,j0,3) ; cap = V - 0.1 * GV%Angstrom_H * G%areaT(i0,j0)
    uh(i0,j0,3) = 6.0 * V
    call distribute_residual_uh_upwards(G, GV, hvol, uh)
    call check_real_array(error, uh(i0,j0,:)/V, [cap/V, cap/V, cap/V, cap/V, (6.0*V - 4.0*cap)/V], thr=1.0e-12, &
                          more="eastward overflow fills layers 1 to 4 and puts the rest in the bottom layer")
    V = hvol(i0,j0,3) ; cap = V - 0.1 * GV%Angstrom_H * G%areaT(i0,j0)
    vh(i0,j0,3) = 6.0 * V
    call distribute_residual_vh_upwards(G, GV, hvol, vh)
    call check_real_array(error, vh(i0,j0,:)/V, [cap/V, cap/V, cap/V, cap/V, (6.0*V - 4.0*cap)/V], thr=1.0e-12, &
                          more="northward overflow fills layers 1 to 4 and puts the rest in the bottom layer")
  end associate
  call test_fixture_end(fx)
end subroutine test_upwards_overflow

!> The synthetic diurnal cycle multiplies the shortwave radiation by the ratio of the solar flux averaged over the
!! time step to its daily mean.  Averaged over a day, the ratio must be one.  This is checked in two ways: for
!! one column, the average of the ratio over the eight steps of three hours of a day, and at one time, for the eight
!! columns of a row that are spread over 360 degrees of longitude, whose steps of three hours tile a whole day in
!! local solar time.  The small remaining difference is the change of the distance to the sun within the day.  The
!! components of the radiation are all scaled by the same ratio, and the ratio is not negative.  The fluxes are
!! arrays on the computational domain that start at index 1, because the routine takes them to do so (see the
!! comments in the test).
subroutine test_diurnal(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(forcing) :: fluxes ! The surface fluxes, on arrays that start at 1 as the routine requires
  type(time_type) :: t0, t1 ! The start and end of a step
  real :: sw_sum, mean ! The sum of the factors over the steps and its mean [nondim]
  real :: f ! The factor that scaled the shortwave radiation [nondim]
  integer :: n, j, jj, ni, nj
  integer :: calendar_orig ! The calendar type before the test
  real, parameter :: dt3h = 3.0*3600.0 ! A step of three hours [s]

  call test_fixture_init(fx, "offline_aux_diurnal")
  associate (G => fx%G)
    ni = G%iec - G%isc + 1 ; nj = G%jec - G%jsc + 1
    calendar_orig = get_calendar_type()
    call set_calendar_type(GREGORIAN)
    call astronomy_init()
    ! The routine finds the indices of the fluxes from the lower bounds of the sensible heat flux, which it
    ! takes to be those of the first point of the computational domain, as it does in the ice model that it
    ! was written for.  This is a deficiency of offline_add_diurnal_SW in MOM_offline_aux.F90 (the offset
    ! i_off = lbound(fluxes%sens,1) - G%isc): fluxes that are on the data domain, like every other field of the
    ! ocean model, are shifted by the width of the halo, so that the factor of the wrong column is applied.
    ! The test uses arrays that start at 1 so that the factors are applied to the points that they are for.
    allocate(fluxes%sens(ni,nj), fluxes%sw(ni,nj), fluxes%sw_vis_dir(ni,nj), fluxes%sw_vis_dif(ni,nj), &
             fluxes%sw_nir_dir(ni,nj), fluxes%sw_nir_dif(ni,nj))
    t0 = set_date(2001, 3, 15, 0, 0, 0)

    ! The mean over the steps of one day at the first column of each row
    do j=1,nj
      sw_sum = 0.0
      do n=0,7
        fluxes%sw(:,:) = 1.0 ; fluxes%sw_vis_dir(:,:) = 2.0 ; fluxes%sw_vis_dif(:,:) = 3.0
        fluxes%sw_nir_dir(:,:) = 4.0 ; fluxes%sw_nir_dif(:,:) = 5.0
        t1 = t0 + set_time(nint(dt3h)*n)
        call offline_add_diurnal_sw(fluxes, G, t1, t1 + set_time(nint(dt3h)))
        f = fluxes%sw(1,j)
        sw_sum = sw_sum + f
        call check(error, f >= 0.0, .true., more="the diurnal factor is not negative")
        call check_real(error, fluxes%sw_vis_dir(1,j), 2.0*f, thr=1.0e-14, &
                        more="the visible direct component is scaled by the same factor")
        call check_real(error, fluxes%sw_vis_dif(1,j), 3.0*f, thr=1.0e-14, &
                        more="the visible diffuse component is scaled by the same factor")
        call check_real(error, fluxes%sw_nir_dir(1,j), 4.0*f, thr=1.0e-14, &
                        more="the near-infrared direct component is scaled by the same factor")
        call check_real(error, fluxes%sw_nir_dif(1,j), 5.0*f, thr=1.0e-14, &
                        more="the near-infrared diffuse component is scaled by the same factor")
      enddo
      mean = sw_sum / 8.0
      call check_real(error, mean, 1.0, thr=3.0e-3, &
                      more="the diurnal cycle at one longitude averages to the daily mean")
    enddo

    ! At one time, the average over longitude of the steps of three hours, which tile a day
    fluxes%sw(:,:) = 1.0 ; fluxes%sw_vis_dir(:,:) = 1.0 ; fluxes%sw_vis_dif(:,:) = 1.0
    fluxes%sw_nir_dir(:,:) = 1.0 ; fluxes%sw_nir_dif(:,:) = 1.0
    t1 = t0 + set_time(5*3600)
    call offline_add_diurnal_sw(fluxes, G, t1, t1 + set_time(nint(dt3h)))
    do jj=1,nj
      mean = sum(fluxes%sw(:,jj)) / real(ni)
      call check_real(error, mean, 1.0, thr=3.0e-3, more="the diurnal cycle averaged over longitude is the daily mean")
    enddo
    ! The cycle is a real one: the radiation differs between the longitudes
    call check(error, maxval(fluxes%sw(:,1)) > 1.5 .and. minval(fluxes%sw(:,1)) < 0.5, &
               .true., more="the factor is above 1.5 in the day and below 0.5 at night in some of the longitudes")

    ! A radiation that is zero stays zero
    fluxes%sw(:,:) = 0.0 ; fluxes%sw_vis_dir(:,:) = 0.0 ; fluxes%sw_vis_dif(:,:) = 0.0
    fluxes%sw_nir_dir(:,:) = 0.0 ; fluxes%sw_nir_dif(:,:) = 0.0
    call offline_add_diurnal_sw(fluxes, G, t1, t1 + set_time(nint(dt3h)))
    call check_real(error, maxval(abs(fluxes%sw)), 0.0, thr=0.0, more="no radiation stays no radiation")
    deallocate(fluxes%sens, fluxes%sw, fluxes%sw_vis_dir, fluxes%sw_vis_dif, fluxes%sw_nir_dir, fluxes%sw_nir_dif)
    call set_calendar_type(calendar_orig)
  end associate
  call test_fixture_end(fx)
end subroutine test_diurnal

!> Copying from the stored arrays takes the time level that is asked for, for the layers that the input has, and
!! fills the remaining layers with zero.  Halo points are not changed.
subroutine test_from_arrays(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  real, allocatable :: uh_all(:,:,:,:), vh_all(:,:,:,:), h_all(:,:,:,:), T_all(:,:,:,:), S_all(:,:,:,:) ! The input
  real, allocatable :: uh(:,:,:), vh(:,:,:), h(:,:,:), Tm(:,:,:), Sm(:,:,:) ! The fields that are set
  character(len=200) :: fn ! The name of a file, which is not used
  integer :: i, j, k, it, nz, nt, nk_in

  call test_fixture_init(fx, "offline_aux_arrays")
  associate (G => fx%G, GV => fx%GV)
    nz = GV%ke ; nt = 3 ; nk_in = 3 ; fn = "unused"
    allocate(uh_all(G%IsdB:G%IedB, G%jsd:G%jed, nz, nt), vh_all(G%isd:G%ied, G%JsdB:G%JedB, nz, nt))
    allocate(h_all(G%isd:G%ied, G%jsd:G%jed, nz, nt), T_all(G%isd:G%ied, G%jsd:G%jed, nz, nt))
    allocate(S_all(G%isd:G%ied, G%jsd:G%jed, nz, nt))
    do it=1,nt ; do k=1,nz ; do j=G%jsd,G%jed
      do i=G%IsdB,G%IedB ; uh_all(i,j,k,it) = 1000.0*it + 100.0*k + 10.0*j + i ; enddo
      do i=G%isd,G%ied
        vh_all(i,j,k,it) = 2000.0*it + 100.0*k + 10.0*j + i
        h_all(i,j,k,it) = 3000.0*it + 100.0*k + 10.0*j + i
        T_all(i,j,k,it) = 4000.0*it + 100.0*k + 10.0*j + i
        S_all(i,j,k,it) = 5000.0*it + 100.0*k + 10.0*j + i
      enddo
    enddo ; enddo ; enddo
    allocate(uh(G%IsdB:G%IedB, G%jsd:G%jed, nz), source=-1.0)
    allocate(vh(G%isd:G%ied, G%JsdB:G%JedB, nz), source=-1.0)
    allocate(h(G%isd:G%ied, G%jsd:G%jed, nz), Tm(G%isd:G%ied, G%jsd:G%jed, nz), Sm(G%isd:G%ied, G%jsd:G%jed, nz), &
             source=-1.0)
    call update_offline_from_arrays(G, GV, nk_in, 2, fn, fn, fn, uh, vh, h, uh_all, vh_all, h_all, Tm, Sm, T_all, S_all)
    do k=1,nz ; do j=G%jsc,G%jec
      do i=G%isc,G%iec
        call check_real(error, uh(i,j,k), merge(uh_all(i,j,k,2), 0.0, k <= nk_in), thr=0.0, &
                        more="zonal transport is from time level 2 for the input layers, and zero below")
        call check_real(error, vh(i,j,k), merge(vh_all(i,j,k,2), 0.0, k <= nk_in), thr=0.0, &
                        more="meridional transport is from time level 2 for the input layers, and zero below")
        call check_real(error, h(i,j,k), merge(h_all(i,j,k,2), 0.0, k <= nk_in), thr=0.0, &
                        more="thickness is from time level 2 for the input layers, and zero below")
        call check_real(error, Tm(i,j,k), merge(T_all(i,j,k,2), 0.0, k <= nk_in), thr=0.0, &
                        more="temperature is from time level 2 for the input layers, and zero below")
        call check_real(error, Sm(i,j,k), merge(S_all(i,j,k,2), 0.0, k <= nk_in), thr=0.0, &
                        more="salinity is from time level 2 for the input layers, and zero below")
      enddo
    enddo ; enddo
    call check_real(error, h(G%isd,G%jsd,1), -1.0, thr=0.0, more="the halo is not changed")
    call update_offline_from_arrays(G, GV, nz, 3, fn, fn, fn, uh, vh, h, uh_all, vh_all, h_all, Tm, Sm, T_all, S_all)
    call check_real(error, h(G%isc,G%jsc,nz), h_all(G%isc,G%jsc,nz,3), thr=0.0, &
                    more="with all layers in the input, the bottom layer is from time level 3")
    call check_real(error, Tm(G%iec,G%jec,1), T_all(G%iec,G%jec,1,3), thr=0.0, more="temperature at the last point")
  end associate
  call test_fixture_end(fx)
end subroutine test_from_arrays

!> Reading from files.  Files with two time levels are written with known values, and the routine reads the
!! time level that it is given for the sum, mean and surface files and for the snapshot file independently.  The
!! unit conversions are those of the routine: the thickness from m to H, the transports from kg to H L2, the
!! temperature and salinity from their MKS units, the diffusivity from m2 s-1 and the mixed layer depth from m, the
!! shortwave radiation is split equally into the direct and diffuse parts, and the mass fluxes and the radiation
!! are zero at land points.
subroutine test_from_files(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(forcing) :: fluxes ! The surface fluxes
  real, allocatable :: h_f(:,:,:,:), uh_f(:,:,:,:), vh_f(:,:,:,:), T_f(:,:,:,:), S_f(:,:,:,:), Kd_f(:,:,:,:) ! File data
  real, allocatable :: mo_f(:,:,:), mi_f(:,:,:), mld_f(:,:,:), swv_f(:,:,:), swn_f(:,:,:) ! File data
  real, allocatable :: h_end(:,:,:), uhtr(:,:,:), vhtr(:,:,:), Tm(:,:,:), Sm(:,:,:), Kd(:,:,:), mld(:,:) ! Fields
  real :: kg_to_HL2, kd_conv ! Conversion factors [H L2 kg-1 ~> m3 kg-1], [H Z T-1 s m-2 ~> 1]
  integer :: i, j, k, it, nz, isd, ied, jsd, jed, ie, je
  real :: mask_save ! The saved value of the land mask at the point that is made land [nondim]

  call test_fixture_init(fx, "offline_aux_files")
  associate (G => fx%G, GV => fx%GV, US => fx%US)
    nz = GV%ke ; isd = G%isd ; ied = G%ied ; jsd = G%jsd ; jed = G%jed
    allocate(h_f(isd:ied,jsd:jed,nz,2), T_f(isd:ied,jsd:jed,nz,2), S_f(isd:ied,jsd:jed,nz,2))
    allocate(Kd_f(isd:ied,jsd:jed,nz+1,2), uh_f(G%IsdB:G%IedB,jsd:jed,nz,2), vh_f(isd:ied,G%JsdB:G%JedB,nz,2))
    allocate(mo_f(isd:ied,jsd:jed,2), mi_f(isd:ied,jsd:jed,2), mld_f(isd:ied,jsd:jed,2))
    allocate(swv_f(isd:ied,jsd:jed,2), swn_f(isd:ied,jsd:jed,2))
    do it=1,2
      do k=1,nz ; do j=jsd,jed
        do i=G%IsdB,G%IedB ; uh_f(i,j,k,it) = 1.0e6*(it + 0.1*k + 0.01*j + 0.001*i) ; enddo
        do i=isd,ied
          h_f(i,j,k,it) = 10.0*it + k + 0.1*j + 0.01*i
          T_f(i,j,k,it) = 20.0 - it - 0.5*k + 0.1*j + 0.01*i
          S_f(i,j,k,it) = 34.0 + 0.1*it + 0.01*k + 0.001*j
        enddo
      enddo ; enddo
      do k=1,nz ; do j=G%JsdB,G%JedB ; do i=isd,ied
        vh_f(i,j,k,it) = -2.0e6*(it + 0.1*k + 0.01*j + 0.001*i)
      enddo ; enddo ; enddo
      do k=1,nz+1 ; do j=jsd,jed ; do i=isd,ied
        Kd_f(i,j,k,it) = 1.0e-4*it + 1.0e-6*k + 1.0e-7*i
      enddo ; enddo ; enddo
      do j=jsd,jed ; do i=isd,ied
        mo_f(i,j,it) = 0.1*it + 0.001*i ; mi_f(i,j,it) = 0.2*it + 0.002*j ; mld_f(i,j,it) = 30.0*it + i + j
        swv_f(i,j,it) = 100.0*it + i ; swn_f(i,j,it) = 50.0*it + j
      enddo ; enddo
    enddo
    call write_offline_files(fx, "offline_aux_in", h_f, uh_f, vh_f, T_f, S_f, Kd_f, mo_f, mi_f, mld_f, swv_f, swn_f)

    allocate(h_end(isd:ied,jsd:jed,nz), Tm(isd:ied,jsd:jed,nz), Sm(isd:ied,jsd:jed,nz), source=0.0)
    allocate(uhtr(G%IsdB:G%IedB,jsd:jed,nz), vhtr(isd:ied,G%JsdB:G%JedB,nz), source=0.0)
    allocate(Kd(isd:ied,jsd:jed,nz+1), source=0.0) ; allocate(mld(isd:ied,jsd:jed), source=0.0)
    call allocate_forcing_type(G, fluxes, water=.true.)
    allocate(fluxes%sw(isd:ied,jsd:jed), fluxes%sw_vis_dir(isd:ied,jsd:jed), fluxes%sw_vis_dif(isd:ied,jsd:jed), &
             fluxes%sw_nir_dir(isd:ied,jsd:jed), fluxes%sw_nir_dif(isd:ied,jsd:jed))
    kg_to_HL2 = US%m_to_L**2 * GV%kg_m2_to_H
    kd_conv = GV%m2_s_to_HZ_T

    ! The sum, mean and surface files are read at level 2 and the snapshot file at level 1, with the shortwave
    ! radiation, the mixed layer depth and the transports, thicknesses, temperature and salinity, in ALE mode.  One
    ! point is made land, to see that the fluxes at land points are zeroed.
    ie = G%iec ; je = G%jec
    mask_save = G%mask2dT(ie,je) ; G%mask2dT(ie,je) = 0.0
    call update_offline_from_files(G, GV, US, nz, "offline_aux_in_mean.nc", "offline_aux_in_sum.nc", &
                                   "offline_aux_in_snap.nc", "offline_aux_in_surf.nc", h_end, uhtr, vhtr, Tm, Sm, &
                                   mld, Kd, fluxes, 2, 1, .true., "ePBL_h_ML", .true., .true., .true.)
    do k=1,nz ; do j=G%jsc,G%jec
      do i=G%isc,G%iec
        call check_real(error, h_end(i,j,k) * GV%H_to_m, h_f(i,j,k,1), thr=1.0e-12, rel=.true., &
                        more="thickness is read from the snapshot file at level 1 [m]")
        call check_real(error, Tm(i,j,k) * US%C_to_degC, T_f(i,j,k,2), thr=1.0e-12, rel=.true., &
                        more="temperature is read from the mean file at level 2 [degC]")
        call check_real(error, Sm(i,j,k) * US%S_to_ppt, S_f(i,j,k,2), thr=1.0e-12, rel=.true., &
                        more="salinity is read from the mean file at level 2 [ppt]")
      enddo
      do i=G%IscB,G%IecB
        call check_real(error, uhtr(i,j,k), uh_f(i,j,k,2) * kg_to_HL2, thr=1.0e-12, rel=.true., &
                        more="zonal transport is read from the sum file at level 2 and converted from kg")
      enddo
    enddo ; enddo
    do k=1,nz ; do j=G%JscB,G%JecB ; do i=G%isc,G%iec
      call check_real(error, vhtr(i,j,k), vh_f(i,j,k,2) * kg_to_HL2, thr=1.0e-12, rel=.true., &
                      more="meridional transport is read from the sum file at level 2 and converted from kg")
    enddo ; enddo ; enddo
    do k=1,nz+1 ; do j=G%jsc,G%jec ; do i=G%isc,G%iec
      call check_real(error, Kd(i,j,k) / kd_conv, Kd_f(i,j,k,2), thr=1.0e-12, rel=.true., &
                      more="diffusivity is read from the mean file at level 2 [m2 s-1]")
    enddo ; enddo ; enddo
    do j=G%jsc,G%jec ; do i=G%isc,G%iec
      if (G%mask2dT(i,j) > 0.0) then
        call check_real(error, fluxes%netMassOut(i,j) * GV%H_to_kg_m2, mo_f(i,j,2), thr=1.0e-12, rel=.true., &
                        more="the mass flux out of the ocean is read from the surface file [kg m-2]")
        call check_real(error, fluxes%netMassIn(i,j) * GV%H_to_kg_m2, mi_f(i,j,2), thr=1.0e-12, rel=.true., &
                        more="the mass flux into the ocean is read from the surface file [kg m-2]")
        call check_real(error, mld(i,j) * US%Z_to_m, mld_f(i,j,2), thr=1.0e-12, rel=.true., &
                        more="the mixed layer depth is read from the surface file [m]")
        call check_real(error, fluxes%sw_vis_dir(i,j) * US%QRZ_T_to_W_m2, 0.5*swv_f(i,j,2), thr=1.0e-12, rel=.true., &
                        more="the direct visible radiation is half of the file value [W m-2]")
        call check_real(error, fluxes%sw_vis_dif(i,j) * US%QRZ_T_to_W_m2, 0.5*swv_f(i,j,2), thr=1.0e-12, rel=.true., &
                        more="the diffuse visible radiation is half of the file value [W m-2]")
        call check_real(error, fluxes%sw_nir_dir(i,j) * US%QRZ_T_to_W_m2, 0.5*swn_f(i,j,2), thr=1.0e-12, rel=.true., &
                        more="the direct near-infrared radiation is half of the file value [W m-2]")
        call check_real(error, fluxes%sw(i,j) * US%QRZ_T_to_W_m2, swv_f(i,j,2) + swn_f(i,j,2), thr=1.0e-12, &
                        rel=.true., more="the total radiation is the sum of the visible and near-infrared [W m-2]")
      endif
    enddo ; enddo
    call check_real(error, fluxes%netMassOut(ie,je), 0.0, thr=0.0, more="no mass flux out at a land point")
    call check_real(error, fluxes%netMassIn(ie,je), 0.0, thr=0.0, more="no mass flux in at a land point")
    call check_real(error, fluxes%sw(ie,je), 0.0, thr=0.0, more="no radiation at a land point")
    call check_real(error, fluxes%sw_nir_dif(ie,je), 0.0, thr=0.0, more="no diffuse radiation at a land point")
    G%mask2dT(ie,je) = mask_save

    ! Without the transports, the thicknesses, temperature and salinity are not read and are not changed, without
    ! the mixed layer depth and radiation, the surface fields are not read, and without ALE the mass fluxes are
    ! not read either
    h_end(:,:,:) = 7.0 ; uhtr(:,:,:) = 8.0 ; mld(:,:) = 9.0 ; fluxes%netMassOut(:,:) = 3.0
    fluxes%sw(:,:) = 4.0 ; Kd(:,:,:) = 0.0
    call update_offline_from_files(G, GV, US, nz, "offline_aux_in_mean.nc", "offline_aux_in_sum.nc", &
                                   "offline_aux_in_snap.nc", "offline_aux_in_surf.nc", h_end, uhtr, vhtr, Tm, Sm, &
                                   mld, Kd, fluxes, 1, 1, .false., "ePBL_h_ML", .false., .false.)
    call check_real(error, h_end(G%isc,G%jsc,1), 7.0, thr=0.0, more="thickness is not read if the transports are not")
    call check_real(error, uhtr(G%isc,G%jsc,1), 8.0, thr=0.0, more="transport is not read if it is not asked for")
    call check_real(error, mld(G%isc,G%jsc), 9.0, thr=0.0, more="mixed layer depth is not read if it is not asked for")
    call check_real(error, fluxes%netMassOut(G%isc,G%jsc), 3.0, thr=0.0, more="mass flux is not read without ALE")
    call check_real(error, fluxes%sw(G%isc,G%jsc), 4.0, thr=0.0, more="radiation is not read if it is not asked for")
    call check_real(error, Kd(G%isc,G%jsc,2) / kd_conv, Kd_f(G%isc,G%jsc,2,1), thr=1.0e-12, rel=.true., &
                    more="the diffusivity is always read, here at level 1 [m2 s-1]")

    deallocate(fluxes%sw, fluxes%sw_vis_dir, fluxes%sw_vis_dif, fluxes%sw_nir_dir, fluxes%sw_nir_dif)
    call deallocate_forcing_type(fluxes)
  end associate
  call test_fixture_end(fx)
end subroutine test_from_files

end module MOM_offline_aux_tests
