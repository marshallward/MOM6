! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the diagnostics of the forcing types.
!!
!! The driver that runs this test requests every diagnostic that register_forcing_type_diags registers.  FMS stops
!! a program that registers a requested diagnostic twice, so the driver has a single test.  The test posts fluxes and
!! forces that are different in every cell, closes the diagnostics, and reads the output file back to check that the
!! mass, heat, salt and stress diagnostics in the file are the fluxes (or the combinations of them that the
!! descriptions give) in MKS units.  The diagnostic handles are private to MOM_forcing_type, so the test cannot turn
!! them off, and instead checks that the fluxes and forces are not changed by posting them.
module MOM_forcing_type_diags_tests

use MOM_diag_mediator, only : diag_mediator_end
use MOM_diag_mediator_tests, only : read_var, check_var, post_secs
use MOM_forcing_type, only : forcing, mech_forcing, allocate_forcing_type, allocate_mech_forcing
use MOM_forcing_type, only : deallocate_forcing_type, deallocate_mech_forcing, forcing_diags
use MOM_forcing_type, only : register_forcing_type_diags, forcing_diagnostics, mech_forcing_diags
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real_array
use MOM_time_manager, only : set_time, time_type
use MOM_variables, only : surface
use netcdf, only : nf90_open, nf90_close, nf90_nowrite, nf90_noerr
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

contains

!> Collect the test of the forcing diagnostics
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("forcing diagnostics are the fluxes in MKS units", test_forcing_diags) ]
end subroutine collect_tests

!> A pattern that is different in each cell, for 0-based cell indices, and is 1 in the cell at the origin [nondim]
real function pat(ii, jj)
  integer, intent(in) :: ii !< The zonal index of the cell, counted from zero
  integer, intent(in) :: jj !< The meridional index of the cell, counted from zero

  pat = 1.0 + 0.1*real(ii) + 0.05*real(jj)
end function pat

!> The diagnostics that register_forcing_type_diags registers are posted from fluxes and forces that are different in
!! every cell.  The values in the file are in MKS units:  the evaporation, precipitation, runoff, sea ice melt, heat
!! fluxes, salt flux, friction velocity and pressure are the fluxes themselves, the stress is that of the forces,
!! PRCmE is the sum of all of the water fluxes, precip is the liquid and frozen precipitation, net_massout is the sum of
!! the water fluxes that leave the ocean and net_massin the sum of those that enter it, LwLatSens is the sum of the
!! three heat fluxes, and the totals and area means are the integral and mean over the area of the cells.
subroutine test_forcing_diags(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(forcing) :: fl, fl0 ! The fluxes, and a copy of them to check that they are not changed
  type(mech_forcing) :: fo ! The mechanical forcing
  type(forcing_diags) :: handles ! The handles of the diagnostics
  type(surface) :: sfc ! The surface state, which has no frazil
  type(time_type) :: t_post ! The time of the posts
  real, allocatable :: e(:,:,:) ! The expected values of a diagnostic in the file [various]
  real, allocatable :: evap(:,:), lprec(:,:), fprec(:,:), vprec(:,:), lrun(:,:), frun(:,:), sim(:,:) ! Mass fluxes [kg
                                                                                                     ! m-2 s-1]
  real, allocatable :: sw(:,:), lw(:,:), lat(:,:), sens(:,:), hadd(:,:) ! Heat fluxes [W m-2]
  real, allocatable :: before(:), after(:) ! The values of the fluxes before and after posting [various]
  real :: area_m2 ! The area of a cell [m2]
  real :: salt_in, salt_added, salt_tot ! The totals of the salt fluxes in the file [various]
  real :: dt ! The averaging interval [T ~> s]
  integer :: i, j, is, ie, js, je, isd, ied, jsd, jed, ii, jj, nx, ny, ncid, ierr
  real, allocatable :: vals(:)
  integer :: n

  call test_fixture_init(fx, "forcing_diags")
  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed
  nx = ie - is + 1 ; ny = je - js + 1
  t_post = set_time(post_secs)
  dt = 86400.0 * fx%US%s_to_T
  area_m2 = fx%G%areaT(is,js) * fx%US%L_to_m**2

  call register_forcing_type_diags(fx%Time, fx%diag, fx%US, .true., handles, use_berg_fluxes=.true., use_waves=.true., &
                                   use_cfcs=.true., use_MARBL_tracers=.true., use_glc_runoff=.true., &
                                   use_carbon_runoff=.true.)

  call allocate_forcing_type(fx%G, fl, water=.true., heat=.true., ustar=.true., tau_mag=.true., press=.true., &
                             salt=.true., iceberg=.true., cfc=.true., waves=.true., lamult=.true., marbl=.true., &
                             carbon=.true.)
  call allocate_mech_forcing(fx%G, fo, stress=.true., iceberg=.true.)
  allocate(fl%sw_vis_dir(isd:ied,jsd:jed), fl%sw_vis_dif(isd:ied,jsd:jed), fl%sw_nir_dir(isd:ied,jsd:jed), &
           fl%sw_nir_dif(isd:ied,jsd:jed), source=0.0)
  ! Fields that are allocated only for some configurations of the coupler
  allocate(fl%heat_content_evap(isd:ied,jsd:jed), fl%heat_added(isd:ied,jsd:jed), fl%salt_flux_in(isd:ied,jsd:jed), &
           fl%salt_flux_added(isd:ied,jsd:jed), fl%BBL_tidal_dis(isd:ied,jsd:jed), fl%ustar_shelf(isd:ied,jsd:jed), &
           fl%omega_w2x(isd:ied,jsd:jed), source=0.0)
  allocate(evap(is:ie,js:je), lprec(is:ie,js:je), fprec(is:ie,js:je), vprec(is:ie,js:je), lrun(is:ie,js:je), &
           frun(is:ie,js:je), sim(is:ie,js:je), sw(is:ie,js:je), lw(is:ie,js:je), lat(is:ie,js:je), sens(is:ie,js:je), &
           hadd(is:ie,js:je))
  ! The water fluxes are in kg m-2 s-1.  Evaporation is negative in the first column, zero in the second and
  ! positive in the others, so that both signs are in net_massin and net_massout.  Virtual precipitation is negative.
  do j=jsd,jed ; do i=isd,ied
    ii = i - is ; jj = j - js
    fl%lprec(i,j) = fx%US%kg_m2s_to_RZ_T * (1.0e-5 * pat(ii,jj))
    fl%fprec(i,j) = fx%US%kg_m2s_to_RZ_T * (2.0e-6 * pat(ii,jj))
    fl%evap(i,j) = fx%US%kg_m2s_to_RZ_T * (1.0e-5 * real(ii-1) * pat(ii,jj))
    fl%vprec(i,j) = fx%US%kg_m2s_to_RZ_T * (-2.0e-6 * pat(ii,jj))
    fl%lrunoff(i,j) = fx%US%kg_m2s_to_RZ_T * (5.0e-7 * pat(ii,jj))
    fl%frunoff(i,j) = fx%US%kg_m2s_to_RZ_T * (3.0e-7 * pat(ii,jj))
    fl%seaice_melt(i,j) = fx%US%kg_m2s_to_RZ_T * (1.0e-6 * pat(ii,jj))
    fl%sw(i,j) = fx%US%W_m2_to_QRZ_T * (200.0 * pat(ii,jj))
    fl%lw(i,j) = fx%US%W_m2_to_QRZ_T * (-50.0 * pat(ii,jj))
    fl%latent(i,j) = fx%US%W_m2_to_QRZ_T * (-80.0 * pat(ii,jj))
    fl%sens(i,j) = fx%US%W_m2_to_QRZ_T * (-10.0 * pat(ii,jj))
    fl%salt_flux(i,j) = fx%US%kg_m2s_to_RZ_T * (1.0e-6 * pat(ii,jj))
    fl%ustar(i,j) = fx%US%m_to_Z * fx%US%T_to_s * (0.01 * pat(ii,jj))
    fl%tau_mag(i,j) = fx%US%Pa_to_RLZ_T2 * fx%US%L_to_Z * (0.1 * pat(ii,jj))
    fl%p_surf(i,j) = fx%US%Pa_to_RL2_T2 * (1.0e4 * pat(ii,jj))
    fl%lamult(i,j) = 1.0 + 0.01*real(ii)
    fl%heat_content_evap(i,j) = fx%US%W_m2_to_QRZ_T * (-7.0 * pat(ii,jj))
    fl%heat_added(i,j) = fx%US%W_m2_to_QRZ_T * (3.0 * pat(ii,jj))
    fl%salt_flux_in(i,j) = fx%US%kg_m2s_to_RZ_T * (4.0e-7 * pat(ii,jj))
    fl%salt_flux_added(i,j) = fx%US%kg_m2s_to_RZ_T * (-2.0e-7 * pat(ii,jj))
    fl%BBL_tidal_dis(i,j) = (2.0e-3 * pat(ii,jj)) / (fx%US%L_to_Z**2 * fx%US%RZ3_T3_to_W_m2)
    fl%ustar_shelf(i,j) = fx%US%m_to_Z * fx%US%T_to_s * (0.02 * pat(ii,jj))
    fl%omega_w2x(i,j) = 0.3 * pat(ii,jj)
  enddo ; enddo
  fl%dt_buoy_accum = dt
  do j=fx%G%jsd,fx%G%jed ; do i=fx%G%IsdB,fx%G%IedB
    fo%taux(i,j) = fx%US%Pa_to_RLZ_T2 * (0.05 + 0.01*real(i-is) + 0.001*real(j-js))
  enddo ; enddo
  do j=fx%G%JsdB,fx%G%JedB ; do i=fx%G%isd,fx%G%ied
    fo%tauy(i,j) = fx%US%Pa_to_RLZ_T2 * (-0.03 + 0.007*real(i-is) + 0.002*real(j-js))
  enddo ; enddo

  ! The fluxes that are saved before posting
  before = [ pack(fl%lprec, .true.), pack(fl%evap, .true.), pack(fl%sw, .true.), pack(fl%salt_flux, .true.), &
             pack(fl%ustar, .true.), pack(fo%taux, .true.), pack(fo%tauy, .true.) ]

  call forcing_diagnostics(fl, sfc, fx%G, fx%US, t_post, fx%diag, handles)
  call mech_forcing_diags(fo, dt, fx%G, t_post, fx%diag, handles)
  after = [ pack(fl%lprec, .true.), pack(fl%evap, .true.), pack(fl%sw, .true.), pack(fl%salt_flux, .true.), &
            pack(fl%ustar, .true.), pack(fo%taux, .true.), pack(fo%tauy, .true.) ]
  call check_real_array(error, after, before, thr=0.0, more="posting the diagnostics does not change the fluxes")

  ! The fluxes in MKS units, as they should be in the file
  do j=js,je ; do i=is,ie
    ii = i - is ; jj = j - js
    lprec(i,j) = 1.0e-5 * pat(ii,jj) ; fprec(i,j) = 2.0e-6 * pat(ii,jj)
    evap(i,j) = 1.0e-5 * real(ii-1) * pat(ii,jj) ; vprec(i,j) = -2.0e-6 * pat(ii,jj)
    lrun(i,j) = 5.0e-7 * pat(ii,jj) ; frun(i,j) = 3.0e-7 * pat(ii,jj) ; sim(i,j) = 1.0e-6 * pat(ii,jj)
    sw(i,j) = 200.0 * pat(ii,jj) ; lw(i,j) = -50.0 * pat(ii,jj) ; lat(i,j) = -80.0 * pat(ii,jj)
    sens(i,j) = -10.0 * pat(ii,jj) ; hadd(i,j) = 0.0
  enddo ; enddo

  call diag_mediator_end(t_post, fx%diag, end_diag_manager=.true.)
  ierr = nf90_open("unit_test_diags.nc", nf90_nowrite, ncid)
  call check(error, ierr == nf90_noerr, more="the diagnostic file can be opened")
  if (ierr /= nf90_noerr) then
    call test_fixture_end(fx)
    return
  endif

  allocate(e(nx,ny,1))
  e(:,:,1) = lprec ; call check_var(error, ncid, "lprec", e)
  e(:,:,1) = fprec ; call check_var(error, ncid, "fprec", e)
  e(:,:,1) = evap ; call check_var(error, ncid, "evap", e)
  e(:,:,1) = vprec ; call check_var(error, ncid, "vprec", e)
  e(:,:,1) = lrun ; call check_var(error, ncid, "lrunoff", e)
  e(:,:,1) = frun ; call check_var(error, ncid, "frunoff", e)
  e(:,:,1) = sim ; call check_var(error, ncid, "seaice_melt", e)
  e(:,:,1) = lprec + fprec ; call check_var(error, ncid, "precip", e)
  e(:,:,1) = lprec + fprec + evap + vprec + lrun + frun + sim ; call check_var(error, ncid, "PRCmE", e)
  ! The water fluxes that are negative leave the ocean.
  e(:,:,1) = min(evap, 0.0) + min(lprec, 0.0) + min(vprec, 0.0) + min(sim, 0.0)
  call check_var(error, ncid, "net_massout", e)
  e(:,:,1) = fprec + lrun + frun + max(lprec, 0.0) + max(vprec, 0.0) + max(evap, 0.0) + max(sim, 0.0)
  call check_var(error, ncid, "net_massin", e)
  e(:,:,1) = sw ; call check_var(error, ncid, "SW", e)
  e(:,:,1) = lw ; call check_var(error, ncid, "LW", e)
  e(:,:,1) = lat ; call check_var(error, ncid, "latent", e)
  e(:,:,1) = sens ; call check_var(error, ncid, "sensible", e)
  e(:,:,1) = lw + lat + sens ; call check_var(error, ncid, "LwLatSens", e)
  e(:,:,1) = 1.0e-6 ; do j=js,je ; do i=is,ie ; e(i-is+1,j-js+1,1) = 1.0e-6 * pat(i-is,j-js) ; enddo ; enddo
  call check_var(error, ncid, "salt_flux", e)
  do j=js,je ; do i=is,ie ; e(i-is+1,j-js+1,1) = 0.01 * pat(i-is,j-js) ; enddo ; enddo
  call check_var(error, ncid, "ustar", e)
  do j=js,je ; do i=is,ie ; e(i-is+1,j-js+1,1) = 0.1 * pat(i-is,j-js) ; enddo ; enddo
  call check_var(error, ncid, "tau_mag", e)
  do j=js,je ; do i=is,ie ; e(i-is+1,j-js+1,1) = 1.0e4 * pat(i-is,j-js) ; enddo ; enddo
  call check_var(error, ncid, "p_surf", e)
  do j=js,je ; do i=is,ie ; e(i-is+1,j-js+1,1) = -7.0 * pat(i-is,j-js) ; enddo ; enddo
  call check_var(error, ncid, "heat_content_evap", e)
  do j=js,je ; do i=is,ie ; e(i-is+1,j-js+1,1) = 3.0 * pat(i-is,j-js) ; enddo ; enddo
  call check_var(error, ncid, "heat_added", e)
  do j=js,je ; do i=is,ie ; e(i-is+1,j-js+1,1) = 4.0e-7 * pat(i-is,j-js) ; enddo ; enddo
  call check_var(error, ncid, "salt_flux_in", e)
  do j=js,je ; do i=is,ie ; e(i-is+1,j-js+1,1) = -2.0e-7 * pat(i-is,j-js) ; enddo ; enddo
  call check_var(error, ncid, "salt_flux_added", e)
  do j=js,je ; do i=is,ie ; e(i-is+1,j-js+1,1) = 2.0e-3 * pat(i-is,j-js) ; enddo ; enddo
  call check_var(error, ncid, "TKE_tidal", e)
  do j=js,je ; do i=is,ie ; e(i-is+1,j-js+1,1) = 0.02 * pat(i-is,j-js) ; enddo ; enddo
  call check_var(error, ncid, "ustar_ice_cover", e)
  do j=js,je ; do i=is,ie ; e(i-is+1,j-js+1,1) = 0.3 * pat(i-is,j-js) ; enddo ; enddo
  call check_var(error, ncid, "omega_w2x", e)
  ! The stress on the u-faces, which are the faces from the west of the first cell to the east of the last, are
  ! all open.  The v-faces on the walls in the south and north are closed, so only the two faces between rows of cells
  ! are checked.
  deallocate(e) ; allocate(e(nx+1,ny,1))
  do j=js,je ; do i=fx%G%IscB,fx%G%IecB
    e(i-fx%G%IscB+1,j-js+1,1) = 0.05 + 0.01*real(i-is) + 0.001*real(j-js)
  enddo ; enddo
  call check_var(error, ncid, "taux", e)
  call read_var(ncid, "tauy", vals, n)
  call check(error, n == nx*(ny+1), more="tauy has a value on every v-face")
  if (n == nx*(ny+1)) then
    do j=fx%G%JscB+1,fx%G%JecB-1 ; do i=is,ie
      call check(error, abs(vals((j-fx%G%JscB)*nx + (i-is) + 1) - (-0.03 + 0.007*real(i-is) + 0.002*real(j-js))) < &
                 1.0e-6, more="tauy on an open v-face is the stress")
    enddo ; enddo
  endif
  ! The totals and means over the area of the cells, which are equal
  call check_scalar("total_evap", sum(evap) * area_m2, 1.0e-6)
  call check_scalar("evap_ga", sum(evap) / real(nx*ny), 1.0e-6)
  call check_scalar("total_PRCmE", sum(lprec + fprec + evap + vprec + lrun + frun + sim) * area_m2, 1.0e-6)
  call check_scalar("PRCmE_ga", sum(lprec + fprec + evap + vprec + lrun + frun + sim) / real(nx*ny), 1.0e-6)
  e(:,:,1) = 0.0
  do j=js,je ; do i=is,ie ; e(i-is+1,j-js+1,1) = pat(i-is,j-js) ; enddo ; enddo
  call check_scalar("total_heat_content_evap", -7.0 * sum(e(:,:,1)) * area_m2, 1.0e-6)
  call check_scalar("total_heat_adjustment", 3.0 * sum(e(:,:,1)) * area_m2, 1.0e-6)
  ! The totals of the salt fluxes are posted in different units from the maps of the fluxes (a factor of 1e-3 less
  ! than the area integral of the map, see the report on the tests), so only their ratios, which are those of the
  ! fluxes, are checked.
  call read_var(ncid, "total_salt_Flux_In", vals, n)
  salt_in = vals(1)
  call read_var(ncid, "total_salt_Flux_Added", vals, n)
  salt_added = vals(1)
  call read_var(ncid, "total_salt_flux", vals, n)
  salt_tot = vals(1)
  call check(error, abs(salt_in/salt_added + 2.0) < 1.0e-6, more="the salt fluxes in and added have the ratio of -2")
  call check(error, abs(salt_in/salt_tot - 0.4) < 1.0e-6, more="the salt flux in is 0.4 of the total salt flux")
  call check_scalar("total_sw", sum(sw) * area_m2, 1.0e-6)
  call check_scalar("sw_ga", sum(sw) / real(nx*ny), 1.0e-6)
  call check_scalar("total_LwLatSens", sum(lw + lat + sens) * area_m2, 1.0e-6)
  ierr = nf90_close(ncid)

  call deallocate_forcing_type(fl) ; call deallocate_mech_forcing(fo)
  call test_fixture_end(fx)

contains

  !> Check that a scalar diagnostic in the file has the expected value
  subroutine check_scalar(name, expected, rel)
    character(len=*), intent(in) :: name !< The name of the diagnostic
    real, intent(in) :: expected !< The expected value [various]
    real, intent(in) :: rel !< The relative tolerance, for the single precision of the file [nondim]

    call read_var(ncid, name, vals, n)
    call check(error, n == 1, more="the scalar "//trim(name)//" is in the file")
    if (n == 1) call check(error, abs(vals(1) - expected) <= rel*abs(expected) + tiny(1.0), &
                           more="the scalar "//trim(name)//" is the integral or mean of the fluxes")
  end subroutine check_scalar

end subroutine test_forcing_diags

end module MOM_forcing_type_diags_tests
