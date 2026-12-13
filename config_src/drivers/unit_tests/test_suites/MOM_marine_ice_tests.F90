! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the effects of icebergs on the ocean in MOM_marine_ice: the fractions of the faces and the rigidity that
!! icebergs add to the mechanical forcing, and the fluxes that are replaced where icebergs cover enough of the cell.
!!
!! The grid is the 4 by 3 grid of the test fixture, with cells of 100 km.  The tests set up and compare in MKS units,
!! so that they run with dimensional rescaling to check the unit conversions.
module MOM_marine_ice_tests

use MOM_forcing_type, only : forcing, mech_forcing
use MOM_marine_ice, only : iceberg_forces, iceberg_fluxes, marine_ice_init, marine_ice_CS
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real
use MOM_variables, only : surface
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

contains

!> Collect the tests
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("iceberg forces", test_forces), &
    new_unittest("iceberg fluxes", test_fluxes) ]
end subroutine collect_tests

!> The area fractions of the u-faces and v-faces that icebergs add to the forcing are the area-weighted mean of the
!! iceberg fractions of the two cells at a face, and the rigidity is the viscosity over the density of icebergs times
!! the smaller of the two masses.  With fractions of 0.5, 0.5, 0 and 0 and masses of 1000 and 2000 kg m-2 and
!! none beyond in the first three cells of every row, the u-face between the first two cells has the fraction 0.5 and a
!! rigidity of 1e10/917 * 1000 m3 s-1, and the face between the second and third cells has 0.25 and zero rigidity.
!! The v-faces between rows are the same as the cells of the two rows are the same.  Where there is no ice shelf the
!! fractions are first reset to zero, and the rigidity too unless it accumulates.
subroutine test_forces(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(marine_ice_CS), pointer :: CS => NULL() ! The control structure of the icebergs
  type(mech_forcing) :: forces ! The mechanical forcing
  type(surface) :: sfc ! The ocean surface state
  real :: kv_rho, conv ! The rigidity of unit mass [m5 kg-1 s-1] and the conversion of the rigidity to MKS [various]
  integer :: i, j, pass

  call test_fixture_init(fx, "imarine_forces", [character(len=60) :: 'KV_ICEBERG = 1.0e10', &
                         'DENSITY_ICEBERGS = 917.0'])
  call marine_ice_init(fx%Time, fx%G, fx%PF, fx%diag, CS)
  associate (G => fx%G)
  allocate(forces%area_berg(G%isd:G%ied,G%jsd:G%jed), forces%mass_berg(G%isd:G%ied,G%jsd:G%jed), source=0.0)
  allocate(forces%frac_shelf_u(G%IsdB:G%IedB,G%jsd:G%jed), forces%rigidity_ice_u(G%IsdB:G%IedB,G%jsd:G%jed))
  allocate(forces%frac_shelf_v(G%isd:G%ied,G%JsdB:G%JedB), forces%rigidity_ice_v(G%isd:G%ied,G%JsdB:G%JedB))
  forces%area_berg(G%isc:G%isc+1,:) = 0.5
  forces%mass_berg(G%isc,:) = 1000.0 * fx%US%kg_m3_to_R * fx%US%m_to_Z
  forces%mass_berg(G%isc+1,:) = 2000.0 * fx%US%kg_m3_to_R * fx%US%m_to_Z
  kv_rho = 1.0e10 / 917.0
  conv = fx%US%L_to_m**3 * fx%US%L_to_Z * fx%US%s_to_T
  do pass=1,3
    forces%frac_shelf_u(:,:) = 0.1 ; forces%frac_shelf_v(:,:) = 0.1
    forces%rigidity_ice_u(:,:) = 3.0 ; forces%rigidity_ice_v(:,:) = 3.0
    forces%accumulate_rigidity = (pass == 3)
    call iceberg_forces(G, forces, pass > 1, sfc, 3600.0*fx%US%s_to_T, CS)
    do j=G%jsc,G%jec
      call check_real(error, forces%frac_shelf_u(G%isc,j), merge(0.5, 0.6, pass == 1), thr=1e-12, &
                      more="forces: the iceberg fraction of the face between two cells with icebergs")
      call check_real(error, forces%frac_shelf_u(G%isc+1,j), merge(0.25, 0.35, pass == 1), thr=1e-12, &
                      more="forces: the iceberg fraction of the face between a cell with icebergs and one without")
      call check_real(error, forces%frac_shelf_u(G%isc+2,j), merge(0.0, 0.1, pass == 1), thr=1e-12, &
                      more="forces: the face between two cells without icebergs")
      call check_real(error, forces%rigidity_ice_u(G%isc,j)*conv, kv_rho*1000.0 + merge(0.0, 3.0*conv, pass < 3), &
                      thr=1e-9, rel=.true., &
                        more="forces: the rigidity is the viscosity over density times the smaller mass")
      call check_real(error, forces%rigidity_ice_u(G%isc+1,j)*conv, merge(0.0, 3.0*conv, pass < 3), thr=1e-9, &
                      more="forces: no rigidity next to a cell with no mass")
    enddo
    do i=G%isc,G%isc+1
      call check_real(error, forces%frac_shelf_v(i,G%jsc), merge(0.5, 0.6, pass == 1), thr=1e-12, &
                      more="forces: the iceberg fraction of the v-face between two cells")
      call check_real(error, forces%rigidity_ice_v(i,G%jsc)*conv, kv_rho*merge(1000.0, 2000.0, i == G%isc) + &
                      merge(0.0, 3.0*conv, pass < 3), thr=1e-9, rel=.true., more="forces: the rigidity of the v-face")
    enddo
  enddo
  end associate
  call test_fixture_end(fx)
end subroutine test_forces

!> Where the iceberg area of a cell, added to the 0.1 under the shelf, exceeds the threshold of 0.3 (0.6 in the first
!! cell and 0.25 in the second), the shortwave, longwave, latent heat, evaporation,
!! sensible heat, salt flux and precipitation are set to zero, and the frazil of the ocean is given to the
!! icebergs, which takes the heat flux out of the ocean as an evaporation of the frazil over the latent heat of fusion
!! and the time step: -1e6 J m-2 / (3600 s * 3.34e5 J kg-1) = -8.32e-4 kg m-2 s-1.  The iceberg fraction and the
!! friction
!! velocity are added to those under the shelf (which are set to zero first if there is no shelf).  Without the
!! threshold (the default), only the fractions and friction velocities are added.
subroutine test_fluxes(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(marine_ice_CS), pointer :: CS => NULL() ! The control structure of the icebergs
  type(forcing) :: fluxes ! The thermodynamic forcing
  type(surface) :: sfc ! The ocean surface state
  integer :: i, j, pass

  do pass=1,2
    if (pass == 1) then
      call test_fixture_init(fx, "imarine_fluxes1", [character(len=60) :: 'BERG_AREA_THRESHOLD = 0.3'])
    else
      call test_fixture_init(fx, "imarine_fluxes2", [character(len=60) :: 'DENSITY_ICEBERGS = 917.0'])
    endif
    CS => NULL()
    call marine_ice_init(fx%Time, fx%G, fx%PF, fx%diag, CS)
    associate (G => fx%G)
    allocate(fluxes%area_berg(G%isd:G%ied,G%jsd:G%jed), fluxes%ustar_berg(G%isd:G%ied,G%jsd:G%jed), source=0.0)
    allocate(fluxes%mass_berg(G%isd:G%ied,G%jsd:G%jed), fluxes%frac_shelf_h(G%isd:G%ied,G%jsd:G%jed), source=0.0)
    allocate(fluxes%ustar_shelf(G%isd:G%ied,G%jsd:G%jed), fluxes%sw(G%isd:G%ied,G%jsd:G%jed), source=0.0)
    allocate(fluxes%lw(G%isd:G%ied,G%jsd:G%jed), fluxes%latent(G%isd:G%ied,G%jsd:G%jed), source=0.0)
    allocate(fluxes%evap(G%isd:G%ied,G%jsd:G%jed), fluxes%sens(G%isd:G%ied,G%jsd:G%jed), source=0.0)
    allocate(fluxes%salt_flux(G%isd:G%ied,G%jsd:G%jed), fluxes%lprec(G%isd:G%ied,G%jsd:G%jed), source=0.0)
    allocate(sfc%frazil(G%isd:G%ied,G%jsd:G%jed), source=0.0)
    fluxes%area_berg(G%isc,:) = 0.5 ; fluxes%area_berg(G%isc+1,:) = 0.15
    fluxes%ustar_berg(G%isc,:) = 0.01 * fx%US%m_to_Z * fx%US%T_to_s
    fluxes%ustar_berg(G%isc+1,:) = 0.02 * fx%US%m_to_Z * fx%US%T_to_s
    fluxes%frac_shelf_h(:,:) = 0.1 ; fluxes%ustar_shelf(:,:) = 0.03 * fx%US%m_to_Z * fx%US%T_to_s
    fluxes%sw(:,:) = 150.0 * fx%US%W_m2_to_QRZ_T ; fluxes%lw(:,:) = -50.0 * fx%US%W_m2_to_QRZ_T
    fluxes%latent(:,:) = -80.0 * fx%US%W_m2_to_QRZ_T ; fluxes%sens(:,:) = 10.0 * fx%US%W_m2_to_QRZ_T
    fluxes%evap(:,:) = 2.0e-5 * fx%US%kg_m2s_to_RZ_T ; fluxes%lprec(:,:) = 3.0e-5 * fx%US%kg_m2s_to_RZ_T
    fluxes%salt_flux(:,:) = 4.0e-6 * fx%US%kg_m2s_to_RZ_T
    sfc%frazil(:,:) = 1.0e6 * fx%US%J_kg_to_Q * fx%US%kg_m3_to_R * fx%US%m_to_Z
    call iceberg_fluxes(G, fx%US, fluxes, .true., sfc, 3600.0*fx%US%s_to_T, CS)
    j = G%jsc
    call check_real(error, fluxes%frac_shelf_h(G%isc,j), 0.6, thr=1e-12, more="fluxes: the iceberg fraction is added")
    call check_real(error, fluxes%frac_shelf_h(G%isc+1,j), 0.25, thr=1e-12, &
      more="fluxes: the fraction of the next cell")
    call check_real(error, fluxes%ustar_shelf(G%isc,j)*fx%US%Z_to_m*fx%US%s_to_T, 0.04, thr=1e-12, &
                    more="fluxes: the friction velocity of the icebergs is added")
    if (pass == 1) then
      call check_real(error, fluxes%sw(G%isc,j), 0.0, more="fluxes: no shortwave under enough icebergs")
      call check_real(error, fluxes%lw(G%isc,j), 0.0, more="fluxes: no longwave under enough icebergs")
      call check_real(error, fluxes%latent(G%isc,j), 0.0, more="fluxes: no latent heat under enough icebergs")
      call check_real(error, fluxes%sens(G%isc,j), 0.0, more="fluxes: no sensible heat under enough icebergs")
      call check_real(error, fluxes%lprec(G%isc,j), 0.0, more="fluxes: no precipitation under enough icebergs")
      call check_real(error, fluxes%salt_flux(G%isc,j), 0.0, more="fluxes: no salt flux under enough icebergs")
      call check_real(error, fluxes%evap(G%isc,j)*fx%US%RZ_T_to_kg_m2s, -1.0e6/(3600.0*3.34e5), thr=1e-9, rel=.true., &
                      more="fluxes: the frazil is turned into an evaporation under the icebergs")
      call check_real(error, sfc%frazil(G%isc,j), 0.0, more="fluxes: the frazil is used up under the icebergs")
      call check_real(error, fluxes%sw(G%isc+1,j)*fx%US%QRZ_T_to_W_m2, 150.0, thr=1e-12, rel=.true., &
                      more="fluxes: the shortwave under few icebergs is kept")
      call check_real(error, fluxes%evap(G%isc+1,j)*fx%US%RZ_T_to_kg_m2s, 2.0e-5, thr=1e-12, rel=.true., &
                      more="fluxes: the evaporation under few icebergs is kept")
      call check_real(error, sfc%frazil(G%isc+1,j)*fx%US%Q_to_J_kg*fx%US%RZ_to_kg_m2, 1.0e6, thr=1e-12, rel=.true., &
                      more="fluxes: the frazil under few icebergs is kept")
    else
      call check_real(error, fluxes%sw(G%isc,j)*fx%US%QRZ_T_to_W_m2, 150.0, thr=1e-12, rel=.true., &
                      more="fluxes: without a threshold the shortwave is kept")
      call check_real(error, fluxes%lprec(G%isc,j)*fx%US%RZ_T_to_kg_m2s, 3.0e-5, thr=1e-12, rel=.true., &
                      more="fluxes: without a threshold the precipitation is kept")
      call check_real(error, sfc%frazil(G%isc,j)*fx%US%Q_to_J_kg*fx%US%RZ_to_kg_m2, 1.0e6, thr=1e-12, rel=.true., &
                      more="fluxes: without a threshold the frazil is kept")
    endif
    call iceberg_fluxes(G, fx%US, fluxes, .false., sfc, 3600.0*fx%US%s_to_T, CS)
    call check_real(error, fluxes%frac_shelf_h(G%isc,j), 0.5, thr=1e-12, &
                    more="fluxes: without a shelf the fraction is only that of the icebergs")
    call check_real(error, fluxes%ustar_shelf(G%isc+2,j), 0.0, &
      more="fluxes: without a shelf there is no friction velocity")
    end associate
    deallocate(fluxes%area_berg, fluxes%ustar_berg, fluxes%mass_berg, fluxes%frac_shelf_h, fluxes%ustar_shelf)
    deallocate(fluxes%sw, fluxes%lw, fluxes%latent, fluxes%evap, fluxes%sens, fluxes%salt_flux, fluxes%lprec)
    deallocate(sfc%frazil)
    call test_fixture_end(fx)
  enddo
end subroutine test_fluxes

end module MOM_marine_ice_tests
