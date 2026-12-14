! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the OCMIP2 CFC tracer package, which is used through MOM_tracer_flow_control.
module MOM_OCMIP2_CFC_tests

use MOM_coupler_types, only : coupler_1d_bc_type, coupler_type_spawn, coupler_type_destructor
use MOM_coupler_types, only : atmos_ocn_coupler_flux, extract_coupler_type_data, set_coupler_type_data
use MOM_coupler_types, only : ind_flux, ind_alpha, ind_csurf
use MOM_init_test_files, only : write_lonlatz_file
use MOM_testdrive_utils, only : check, check_real
use MOM_tracer_packages_tests, only : write_ic_file, check_ic
use MOM_tracer_pkg_utils, only : pkg_type, pkg_setup, pkg_end, pkg_step, pkg_surface, pkg_check, pkg_reinit
use MOM_tracer_pkg_utils, only : pkg_get, pkg_put, pkg_stocks, pkg_inventory
use atmos_ocean_fluxes_mod, only : atmos_ocean_fluxes_init, atmos_ocean_type_fluxes_init
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

contains

!> Collect the OCMIP2 CFC tests.
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("the OCMIP2 CFC tracers", test_OCMIP2) ]
end subroutine collect_tests

!> The OCMIP2 CFC tracers read their initial values from a file in layer space, take a value over land, an initial
!! value of zero without a file, and keep their values when they are restarted.  With coefficients of the solubility
!! and the Schmidt number that make them uniform, the surface state that the package provides to the coupler is the
!! surface concentration, and the solubility, times the square root of the ratio of 660 to the Schmidt number: the
!! solubility is exp(D1) 1e-9, which is 3e-9 for CFC11 and 5e-9 for CFC12, and the Schmidt numbers are 1000 and 2000.
!! A surface flux that is set in the coupler type changes the integral of the concentration over a column by the
!! flux times the time step, with the opposite sign because the coupler fluxes are positive out of the ocean, and
!! the stocks are the mass-weighted integrals of the two tracers.
subroutine test_OCMIP2(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(pkg_type), target :: p
  type(coupler_1d_bc_type) :: gas_fluxes, gas_fields_atm, gas_fields_ice ! The templates of the coupler types
  real, allocatable :: tr(:,:,:), before(:,:,:), expected(:,:,:) ! A tracer and its values [mol m-3]
  real, allocatable :: tr0(:,:,:), tr0b(:,:,:) ! The CFC11 and CFC12 before the steps [mol m-3]
  real, allocatable :: flux(:,:), surf(:,:) ! A flux [mol m-3 m s-1] and a surface field [mol m-3 or mol m-3 pptv-1]
  real :: values(5) ! The stocks [mol m-3 kg]
  character(len=40) :: names(5), units(5) ! The names and units of the stocks
  real :: sc_term ! The square root of the ratio of 660 to the Schmidt number of CFC11 [nondim]
  real :: dinv ! The change in the integral of the concentration over a column [H mol m-3]
  real :: fac ! The thickness change per unit of flux times time [H s m-1]
  real :: zdata(4,3,4,2) ! The CFC11 and CFC12 in the file in depth space [mol m-3]
  integer :: idim(4), jdim(4), ind11, ind12, i, j, i0, j0, n
  character(len=60), parameter :: coef(14) = [character(len=60) :: 'CFC11_A1 = 1000.0', 'CFC11_A2 = 0.0', &
      'CFC11_A3 = 0.0', 'CFC11_A4 = 0.0', 'CFC12_A1 = 2000.0', 'CFC12_A2 = 0.0', 'CFC12_A3 = 0.0', 'CFC12_A4 = 0.0', &
      'CFC11_D1 = 1.0986122886681098', 'CFC12_D1 = 1.6094379124341003', 'CFC11_D2 = 0.0', 'CFC12_D2 = 0.0', &
      'CFC11_D3 = 0.0', 'CFC12_D3 = 0.0']
  character(len=60), parameter :: coef2(8) = [character(len=60) :: 'CFC11_D4 = 0.0', 'CFC12_D4 = 0.0', &
      'CFC11_E1 = 0.0', 'CFC11_E2 = 0.0', 'CFC11_E3 = 0.0', 'CFC12_E1 = 0.0', 'CFC12_E2 = 0.0', 'CFC12_E3 = 0.0']

  call atmos_ocean_type_fluxes_init()
  call pkg_setup(p, "pkg_OCMIP2_probe", [character(len=60) :: 'USE_OCMIP2_CFC = False'])
  call write_ic_file("ocmip2_ic.nc", [character(len=16) :: "CFC11", "CFC12"], p%fx%G%ieg-p%fx%G%isg+1, &
                     p%fx%G%jeg-p%fx%G%jsg+1, p%fx%GV%ke)
  call pkg_end(p)

  ! With no file the tracers start at zero, and a point on land has the land value
  call pkg_setup(p, "pkg_OCMIP2_zero", [character(len=60) :: 'USE_OCMIP2_CFC = True', coef, coef2])
  call check(error, p%tr_Reg%ntr, 2, more="two OCMIP2 CFC tracers are registered")
  i0 = p%fx%G%isc ; j0 = p%fx%G%jsc
  tr = pkg_get(p, "CFC11")
  allocate(expected, mold=tr) ; expected(:,:,:) = 0.0
  call pkg_check(error, p, tr, expected, more="CFC11 starts at zero", thr=0.0)
  p%fx%G%mask2dT(i0,j0) = 0.0
  call pkg_reinit(p, .false.)
  tr = pkg_get(p, "CFC12")
  expected(i0,j0,:) = -1.0
  call pkg_check(error, p, tr, expected, more="CFC12 is -1 over land and zero elsewhere", thr=0.0)
  p%fx%G%mask2dT(i0,j0) = 1.0
  ! A restart does not initialize the tracers again
  tr = pkg_get(p, "CFC11") ; tr(:,:,:) = 0.25 ; call pkg_put(p, "CFC11", tr)
  call pkg_reinit(p, .true.)
  expected(:,:,:) = 0.25
  call pkg_check(error, p, pkg_get(p, "CFC11"), expected, more="a restart keeps the CFC11 that was read", thr=0.0)
  call pkg_end(p)

  ! With a file the tracers are read from the layers of the file
  call pkg_setup(p, "pkg_OCMIP2_file", [character(len=60) :: 'USE_OCMIP2_CFC = True', 'CFC_IC_FILE = "ocmip2_ic.nc"', &
                 coef, coef2])
  call check_ic(error, p, "CFC11", 1)
  call check_ic(error, p, "CFC12", 2)

  ! The coupler types that the package fills and reads
  call atmos_ocean_fluxes_init(gas_fluxes, gas_fields_atm, gas_fields_ice)
  associate (G => p%fx%G, GV => p%fx%GV, US => p%fx%US)
    idim = [G%isd, G%isc, G%iec, G%ied] ; jdim = [G%jsd, G%jsc, G%jec, G%jed]
    call coupler_type_spawn(gas_fluxes, p%fluxes%tr_fluxes, idim, jdim)
    call coupler_type_spawn(gas_fields_ice, p%sfc%tr_fields, idim, jdim)
    ind11 = atmos_ocn_coupler_flux('cfc_11_flux', flux_type='air_sea_gas_flux', implementation='ocmip2', &
                                   param=[9.36e-07, 9.7561e-06])
    ind12 = atmos_ocn_coupler_flux('cfc_12_flux', flux_type='air_sea_gas_flux', implementation='ocmip2', &
                                   param=[9.36e-07, 9.7561e-06])
    call check(error, ind11 /= ind12, .true., more="the two fluxes have different indices")
    allocate(surf(G%ied-G%isd+1,G%jed-G%jsd+1), flux(G%ied-G%isd+1,G%jed-G%jsd+1))

    call pkg_surface(p)
    sc_term = sqrt(660.0/1000.0)
    tr = pkg_get(p, "CFC11")
    call extract_coupler_type_data(p%sfc%tr_fields, ind11, surf, field_index=ind_csurf, idim=idim, jdim=jdim)
    do j=G%jsc,G%jec ; do i=G%isc,G%iec
      call check_real(error, surf(i-G%isd+1,j-G%jsd+1), tr(i,j,1)*sc_term, rel=.true., thr=1.0e-12, &
                      more="the CFC11 surface concentration is that of the top layer times the Schmidt number term")
    enddo ; enddo
    call extract_coupler_type_data(p%sfc%tr_fields, ind11, surf, field_index=ind_alpha, idim=idim, jdim=jdim)
    call check_real(error, surf(i0-G%isd+1,j0-G%jsd+1), 3.0e-9*sc_term, rel=.true., thr=1.0e-12, &
                    more="the CFC11 solubility is exp(D1) 1e-9 times the Schmidt number term")
    tr = pkg_get(p, "CFC12")
    call extract_coupler_type_data(p%sfc%tr_fields, ind12, surf, field_index=ind_csurf, idim=idim, jdim=jdim)
    call check_real(error, surf(i0-G%isd+1,j0-G%jsd+1), tr(i0,j0,1)*sqrt(660.0/2000.0), rel=.true., thr=1.0e-12, &
                    more="the CFC12 surface concentration uses its own Schmidt number")
    call extract_coupler_type_data(p%sfc%tr_fields, ind12, surf, field_index=ind_alpha, idim=idim, jdim=jdim)
    call check_real(error, surf(i0-G%isd+1,j0-G%jsd+1), 5.0e-9*sqrt(660.0/2000.0), rel=.true., thr=1.0e-12, &
                    more="the CFC12 solubility is exp(D1) 1e-9 times the Schmidt number term")

    ! A flux that is positive out of the ocean reduces the inventory of the column
    do j=1,size(flux,2) ; do i=1,size(flux,1) ; flux(i,j) = 1.0e-6 * real(i + 10*j) ; enddo ; enddo
    call set_coupler_type_data(flux, ind11, p%fluxes%tr_fluxes, field_index=ind_flux, idim=idim, jdim=jdim)
    call set_coupler_type_data(2.0*flux, ind12, p%fluxes%tr_fluxes, field_index=ind_flux, idim=idim, jdim=jdim)
    ! In the Boussinesq equations the thickness is in m and a flux of mol m-3 m s-1 adds that to the column, and in the
    ! non-Boussinesq equations the flux is multiplied by the density to make the mass flux of the thickness in kg m-2.
    if (GV%Boussinesq) then ; fac = GV%m_to_H ; else ; fac = (GV%Rho0*US%R_to_kg_m3)*GV%kg_m2_to_H ; endif
    tr0 = pkg_get(p, "CFC11") ; tr0b = pkg_get(p, "CFC12")
    do n=1,2
      call pkg_step(p, evap=(n == 2))
      tr = pkg_get(p, "CFC11") ; before = pkg_get(p, "CFC12")
      do j=G%jsc,G%jec ; do i=G%isc,G%iec
        dinv = sum(p%h(i,j,:)*(tr(i,j,:) - tr0(i,j,:)))
        call check_real(error, dinv, -flux(i-G%isd+1,j-G%jsd+1)*(86400.0*real(n))*fac, rel=.true., &
                        thr=1.0e-10, more="the CFC11 flux changes the column inventory by the flux times the time")
        dinv = sum(p%h(i,j,:)*(before(i,j,:) - tr0b(i,j,:)))
        call check_real(error, dinv, -2.0*flux(i-G%isd+1,j-G%jsd+1)*(86400.0*real(n))*fac, rel=.true., &
                        thr=1.0e-10, more="the CFC12 flux changes the column inventory by the flux times the time")
      enddo ; enddo
    enddo
  end associate

  call pkg_stocks(p, values, names, units, n)
  call check(error, n, 2, more="two OCMIP2 CFC stocks")
  call check(error, trim(names(1)), "CFC11", more="name of the first stock")
  call check(error, trim(names(2)), "CFC12", more="name of the second stock")
  call check(error, trim(units(2)), "mol m-3 kg", more="units of the stocks")
  call check_real(error, values(1), pkg_inventory(p, pkg_get(p, "CFC11")), rel=.true., thr=1.0e-10, &
                  more="the CFC11 stock is the mass-weighted integral")
  call coupler_type_destructor(p%sfc%tr_fields)
  call pkg_end(p)

  ! A file in depth space, whose fields do not depend on depth, is regridded to the layers
  zdata(:,:,:,1) = 0.5 ; zdata(:,:,:,2) = 0.75
  call write_lonlatz_file("ocmip2_zic.nc", [50., 150., 250., 350.], [-100., 0., 100.], [0., 500., 1000., 1500.], &
                          [character(len=8) :: "CFC11", "CFC12"], zdata, -1.0e34)
  call pkg_setup(p, "pkg_OCMIP2_zfile", [character(len=60) :: 'USE_OCMIP2_CFC = True', &
                 'CFC_IC_FILE = "ocmip2_zic.nc"', 'CFC_IC_FILE_IS_Z = True', coef, coef2])
  expected(:,:,:) = 0.5
  call pkg_check(error, p, pkg_get(p, "CFC11"), expected, more="CFC11 is read from a file in depth space", thr=1.0e-12)
  expected(:,:,:) = 0.75
  call pkg_check(error, p, pkg_get(p, "CFC12"), expected, more="CFC12 is read from a file in depth space", thr=1.0e-12)
  call pkg_end(p)
end subroutine test_OCMIP2

end module MOM_OCMIP2_CFC_tests
