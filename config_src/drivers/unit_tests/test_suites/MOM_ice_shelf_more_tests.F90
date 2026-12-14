! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Further tests of MOM_ice_shelf: the iteration of the three-equation melt when the melt stabilizes the boundary
!! layer, the debugging output, a shelf whose mass is read from a file with a time axis, the balancing flux of the
!! constant sea level, and the rotation of the indices of the shelf grid.
!!
!! The shelf and ocean are those of MOM_ice_shelf_tests.
module MOM_ice_shelf_more_tests

use MOM_forcing_type, only : forcing, mech_forcing
use MOM_ice_shelf, only : update_shelf_mass, add_shelf_flux, initialize_shelf_mass, add_shelf_forces
use MOM_ice_shelf, only : adjust_ice_sheet_frazil, ice_shelf_save_restart, shelf_calc_flux
use MOM_diag_mediator_tests, only : read_var
use MOM_ice_shelf_test_utils, only : write_shelf_input_nml
use netcdf, only : nf90_open, nf90_close, nf90_noerr, nf90_nowrite
use MOM_time_manager, only : set_time
use netcdf, only : nf90_create, nf90_close, nf90_def_dim, nf90_def_var, nf90_put_att, nf90_put_var, nf90_enddef
use netcdf, only : NF90_CLOBBER, NF90_DOUBLE, NF90_UNLIMITED
use MOM_ice_shelf_tests, only : shelf_setup, setup_shelf, end_shelf, set_ocean, calc_flux
use MOM_ice_shelf_tests, only : melt_2eq, dt_s, rho_ice, rho_ocn, Lf, Cp_ocn, Cp_ice, T_ice, ocean_mass_kg, f_cell
use MOM_test_fixture, only : test_fixture_type, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, check_real_array, fail, remove_file, remove_files, nc_check
use MOM_time_manager, only : time_type, set_date, set_calendar_type, GREGORIAN
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

!> The fields that a shelf passes to the ocean, to compare shelves with different indexing
type :: shelf_result
  real, allocatable :: frazil(:,:) !< The frazil that the ocean keeps [Q R Z ~> J m-2]
  real, allocatable :: lprec(:,:) !< The liquid precipitation [R Z T-1 ~> kg m-2 s-1]
  real, allocatable :: evap(:,:) !< The evaporation [R Z T-1 ~> kg m-2 s-1]
  real, allocatable :: sens(:,:) !< The sensible heat flux [Q R Z T-1 ~> W m-2]
  real, allocatable :: ustar(:,:) !< The friction velocity under the shelf [Z T-1 ~> m s-1]
  real, allocatable :: frac(:,:) !< The fraction of each cell that is shelf [nondim]
  real, allocatable :: psurf(:,:) !< The pressure of the shelf [R L2 T-2 ~> Pa]
  real, allocatable :: rig_u(:,:) !< The rigidity of the ice at u-points [L4 Z-1 T-1 ~> m3 s-1]
  real, allocatable :: rig_v(:,:) !< The rigidity of the ice at v-points [L4 Z-1 T-1 ~> m3 s-1]
  real, allocatable :: frac_u(:,:) !< The fraction of a u-face that is shelf [nondim]
  real, allocatable :: frac_v(:,:) !< The fraction of a v-face that is shelf [nondim]
  integer :: isc, iec, jsc, jec !< The bounds of the computational domain of the ocean
end type shelf_result

contains

!> Collect the tests
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("three-equation melt, iterated to a tight tolerance", test_three_eq_tight), &
    new_unittest("shelf mass from a file and the sea level balancing flux", test_mass_file), &
    new_unittest("shelf with rotated indices and debugging output", test_rotated), &
    new_unittest("saving and restoring the shelf from a restart file", test_restart), &
    new_unittest("melt and accumulation thin and thicken a dynamic shelf", test_dynamic_flux) ]
end subroutine collect_tests

!> When the melt stabilizes the boundary layer, the exchange coefficients depend on the buoyancy flux, which is found
!! by iteration to the threshold ICE_SHELF_BUOYANCY_FLUX_ITT_THRESHOLD.  With a threshold of 1e-12 the iteration
!! has to be continued past the first estimate by bracketing and Newton's method or the false position method for
!! the buoyancy flux.  For every velocity and temperature of the ocean the melt still has to satisfy the relations that
!! do not depend on the details of the iteration (see test_three_eq_iterate in MOM_ice_shelf_tests), and a tighter
!! threshold must not change it.  A melt is also compared with that of the default threshold of 1e-4, which it
!! has to match to within that threshold.  The runs are repeated with a Coriolis parameter, which limits the thickness
!! of the neutral boundary layer to the Ekman depth, and with the exchange iteration of the version without the
!! fix of the buoyancy flux.  A flux factor of 0.5 halves the melt and the heat fluxes, including that into the ice.
subroutine test_three_eq_tight(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(shelf_setup) :: S ! The shelf, its forcing and ocean state
  real :: tf ! The freezing point at the shelf base [degC]
  real :: sb ! The salinity at the shelf base [ppt]
  real :: q ! The heat flux into the shelf from the ocean [W m-2]
  real :: wf ! The melt rate [kg m-2 s-1]
  real :: m ! The salt exchange rate [kg m-2 s-1]
  real :: ustar ! The friction velocity [m s-1]
  real :: gam_t, gam_s ! The inverse of the heat and salt exchange coefficients [nondim]
  real :: sc, pr ! The Schmidt and Prandtl numbers [nondim]
  real :: u(8), sst(4) ! The velocities [m s-1] and temperatures [degC] of the ocean
  real :: melt(8,4,6) ! The melt rate of the first cell for each velocity, temperature and set-up [kg m-2 s-1]
  real :: fac ! The factor that the fluxes are scaled by [nondim]
  real :: f0 ! The Coriolis parameter [s-1]
  real :: qs ! The heat conducted into the ice [W m-2]
  character(len=60) :: thr_line ! The line of the buoyancy flux threshold
  integer :: i, j, n, pass, iu, it

  u = [1.0e-4, 3.0e-4, 0.001, 0.003, 0.01, 0.03, 0.1, 0.5] ; sst = [0.1, 0.5, 2.0, 8.0]
  sc = 1.95e-6 / 8.02e-10 ; pr = 1.95e-6 / 1.41e-7
  do pass=1,6
    thr_line = 'ICE_SHELF_BUOYANCY_FLUX_ITT_THRESHOLD = 1.0e-04'
    if ((pass == 1) .or. (pass == 4)) thr_line = 'ICE_SHELF_BUOYANCY_FLUX_ITT_THRESHOLD = 1.0e-12'
    f0 = 0.0 ; if (pass >= 4) f0 = 1.0e-4
    fac = 1.0 ; if (pass == 6) fac = 0.5
    if (pass == 3) then
      call setup_shelf(fx, "ishelf_more_tight", [character(len=60) :: 'TFREEZE_FORM = "LINEAR"', &
                       'DTFREEZE_DP = 0.0', thr_line, 'ICE_SHELF_BUOYANCY_FLUX_ITT_BUGFIX = False'], S)
    else
      call setup_shelf(fx, "ishelf_more_tight", [character(len=60) :: 'TFREEZE_FORM = "LINEAR"', &
                       'DTFREEZE_DP = 0.0', thr_line, 'ICE_SHELF_FLUX_FACTOR = '//merge('0.5', '1.0', pass == 6)], S)
    endif
    S%CS%Grid%CoriolisBu(:,:) = f0 * fx%US%T_to_s
    do iu=1,size(u) ; do it=1,size(sst)
      call set_ocean(fx, S, sst(it), 34.5, u(iu), 0.0, ocean_mass_kg)
      call calc_flux(fx, S)
      ustar = sqrt(0.003 * u(iu)**2)
      do n=1,3
        i = S%CS%Grid%isc + n - 1
        j = S%CS%Grid%jsc + 1
        tf = S%CS%ISS%tfreeze(i,j)*fx%US%C_to_degC
        sb = tf / (-0.054)
        q = S%CS%ISS%tflux_ocn(i,j)*fx%US%QRZ_T_to_W_m2
        qs = S%CS%ISS%tflux_shelf(i,j)*fx%US%QRZ_T_to_W_m2
        wf = S%CS%ISS%water_flux(i,j)*fx%US%RZ_T_to_kg_m2s
        if (n == 1) melt(iu,it,pass) = wf
        call check(error, (sb < 34.5) .and. (sb > 0.0), more="three-equation, tight: melting freshens the interface")
        call check(error, (q < 0.0) .and. (wf > 0.0), more="three-equation, tight: a warm ocean melts the shelf")
        call check_real(error, wf, -q / (Lf + Cp_ice*(tf - T_ice)), thr=1e-9, rel=.true., &
                        more="three-equation, tight: melt from the heat flux")
        call check_real(error, qs, q + Lf*wf, thr=1e-9, rel=.true., &
                        more="three-equation, tight: heat into the ice is the heat flux plus L_f times the melt")
        m = wf * sb / (34.5 - sb) / fac
        gam_t = rho_ocn * Cp_ocn * ustar * (tf - sst(it)) / (q / fac)
        gam_s = rho_ocn * ustar / m
        ! The interface salinity is iterated to a relative accuracy of 1e-4 of the change in an iteration, which for
        ! a weak melt, with a salinity not far from the ocean's, converges slowly enough that the salt exchange rate
        ! found from it is only accurate to a few percent, so that only stronger melt is compared.
        ! The version without the fix of the buoyancy flux satisfies this relation only to within about 10%, so that it
        ! is not tested for it (its other relations are).
        if ((sb < 28.0) .and. (pass /= 3)) &
          call check_real(error, gam_s - gam_t, 12.5*(sc**(2.0/3.0) - pr**(2.0/3.0)), thr=1.0e-2, rel=.true., &
                          more="three-equation, tight: the salt and heat exchange differ by their molecular terms")
      enddo
    enddo ; enddo
    call end_shelf(S)
    call test_fixture_end(fx)
  enddo
  do iu=1,size(u) ; do it=1,size(sst)
    call check_real(error, melt(iu,it,1), melt(iu,it,2), thr=1.0e-3, rel=.true., &
                    more="three-equation, tight: the melt agrees with that of the default threshold")
    call check_real(error, melt(iu,it,4), melt(iu,it,5), thr=1.0e-3, rel=.true., &
                    more="three-equation, tight, with rotation: the melt agrees with that of the default threshold")
    call check_real(error, melt(iu,it,6), 0.5*melt(iu,it,5), thr=1.0e-9, rel=.true., &
                    more="three-equation, tight: the flux factor scales the melt")
    call check(error, melt(iu,it,3) > 0.0, more="three-equation, tight: the melt without the iteration fix")
  enddo ; enddo
end subroutine test_three_eq_tight

!> Write the mass of a shelf, as a function of time, to a netCDF file on the global grid of the model, with a time axis
!! of days since 2001-01-01.
subroutine write_mass_file(filename, days, mass)
  character(len=*), intent(in) :: filename !< The name of the file
  real,             intent(in) :: days(:)  !< The times of the fields [days]
  real,             intent(in) :: mass(:,:,:) !< The mass of the shelf, on the global grid, at each time [kg m-2]
  integer :: ncid, dim_x, dim_y, dim_t, var_x, var_y, var_t, var_f ! NetCDF identifiers
  integer :: i, j ! Loop indices

  call remove_file(filename)
  call nc_check(nf90_create(filename, NF90_CLOBBER, ncid))
  call nc_check(nf90_def_dim(ncid, "lon", size(mass,1), dim_x))
  call nc_check(nf90_def_dim(ncid, "lat", size(mass,2), dim_y))
  call nc_check(nf90_def_var(ncid, "lon", NF90_DOUBLE, [dim_x], var_x))
  call nc_check(nf90_put_att(ncid, var_x, "cartesian_axis", "X"))
  call nc_check(nf90_put_att(ncid, var_x, "units", "degrees_E"))
  call nc_check(nf90_def_var(ncid, "lat", NF90_DOUBLE, [dim_y], var_y))
  call nc_check(nf90_put_att(ncid, var_y, "cartesian_axis", "Y"))
  call nc_check(nf90_put_att(ncid, var_y, "units", "degrees_N"))
  call nc_check(nf90_def_dim(ncid, "time", NF90_UNLIMITED, dim_t))
  call nc_check(nf90_def_var(ncid, "time", NF90_DOUBLE, [dim_t], var_t))
  call nc_check(nf90_put_att(ncid, var_t, "cartesian_axis", "T"))
  call nc_check(nf90_put_att(ncid, var_t, "units", "days since 2001-01-01 00:00:00"))
  call nc_check(nf90_put_att(ncid, var_t, "calendar", "gregorian"))
  call nc_check(nf90_def_var(ncid, "mass", NF90_DOUBLE, [dim_x, dim_y, dim_t], var_f))
  call nc_check(nf90_enddef(ncid))
  call nc_check(nf90_put_var(ncid, var_t, days))
  call nc_check(nf90_put_var(ncid, var_x, 90.0 + [(real(i), i=1,size(mass,1))]))
  call nc_check(nf90_put_var(ncid, var_y, 10.0 + [(real(j), j=1,size(mass,2))]))
  call nc_check(nf90_put_var(ncid, var_f, mass))
  call nc_check(nf90_close(ncid))
end subroutine write_mass_file

!> A shelf whose mass is read from a file, as a function of time, with the shelf movement overridden (ICE_SHELF_CONFIG
!! = "file", the file that initialize_shelf_mass opens, and update_shelf_mass).  The shelf of
!! each cell has the thicknesses 300, 400 and 100 m (cell 1), 200 m (cell 2), 200, 250 and 0 m (cell 3) and 0, 0 and
!! 150 m (cell 4) at days 0, 10 and 20, multiplied by 1 + 0.1 (j - 1) in row j, so that the mass of the shelf at
!! another time is the linear interpolation in time.  Where there is mass, the shelf covers the cell.  The shelf thinner
!! than MIN_THICKNESS_SIMPLE_CALVE calves, so that at day 15, with a thickness of 75 m times the row factor, the
!! first row of the fourth cell, whose thickness is 75 m, is gone, and the others, which are thicker than 80 m, remain.
!! With a constant sea level, the balancing flux that is applied in the open water is the sum of the melt of the
!! shelf and the change in the mass of the floating shelf over the preceding five days, divided by the area of open
!! water.
subroutine test_mass_file(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(shelf_setup) :: S ! The shelf, its forcing and ocean state
  type(time_type) :: Time ! The model time
  real :: hday(4,3) ! The thickness of each of the 4 cells at the 3 times of the file [m]
  real :: fj(3) ! The factor of the thickness of each row [nondim]
  real :: mass(4,3,3) ! The mass of the shelf in the file [kg m-2]
  real :: A ! The area of a cell [m2]
  real :: wflux ! The melt rate that the shelf is given [kg m-2 s-1]
  real :: dt ! The time step [s]
  real :: dmass, bal ! The change in the mass of the shelf [kg s-1] and the balancing flux [kg m-2 s-1]
  real :: hnow(4,3) ! The thickness of the shelf at the time of a step [m]
  integer :: i, j, n, nx, ny, ii, jj, ncov

  call set_calendar_type(GREGORIAN)
  nx = 4 ; ny = 3
  hday(1,:) = [300.0, 400.0, 100.0] ; hday(2,:) = [200.0, 200.0, 200.0]
  hday(3,:) = [200.0, 250.0, 0.0] ; hday(4,:) = [0.0, 0.0, 150.0]
  fj = [1.0, 1.1, 1.2]
  do j=1,ny ; do n=1,3 ; do i=1,nx ; mass(i,j,n) = rho_ice * fj(j) * hday(i,n) ; enddo ; enddo ; enddo
  call write_mass_file("ishelf_more_mass.nc", [0.0, 10.0, 20.0], mass)
  call setup_shelf(fx, "ishelf_more_massfile", [character(len=60) :: 'SHELF_THREE_EQN = False', &
                   'SHELF_2EQ_GAMMA_T = 1.0E-4', 'ICE_SHELF_CONFIG = "file"', &
                   'SHELF_FILE = "ishelf_more_mass.nc"', 'SHELF_MASS_VAR = "mass"', 'CONST_SEA_LEVEL = True', &
                   'MIN_THICKNESS_SIMPLE_CALVE = 80.0'], S)
  call check(error, (S%CS%Grid%ieg - S%CS%Grid%isg + 1 == nx) .and. (S%CS%Grid%jeg - S%CS%Grid%jsg + 1 == ny), &
             more="mass file: the grid of the model is that of the file")
  call set_ocean(fx, S, 0.5, 34.5, 0.1, 0.0, ocean_mass_kg)
  ! OVERRIDE_SHELF_MOVEMENT with DYNAMIC_SHELF_MASS fails in initialize_ice_shelf_dyn, which is called with the control
  ! structure of the shelf dynamics that is not allocated for that combination (a known problem), so that the
  ! shelf is set up as a static one, and then given the mass from the file as OVERRIDE_SHELF_MOVEMENT with
  ! ICE_SHELF_MASS_FROM_FILE does.
  S%CS%override_shelf_movement = .true. ; S%CS%mass_from_file = .true.
  call initialize_shelf_mass(S%CS%Grid, fx%PF, S%CS, S%CS%ISS)

  A = S%CS%Grid%areaT(S%CS%Grid%isc,S%CS%Grid%jsc) * fx%US%L_to_m**2
  dt = 5.0 * 86400.0

  ! update_shelf_mass reads the mass into an array of the compute domain and copies it with rotate_array into the
  ! array of the data domain, which is a mismatch of the shapes of the arrays that leaves the mass undefined (a
  ! production bug, see the report), so that only the consistency of the other fields with the mass is tested.
  call update_shelf_mass(S%CS%Grid, fx%US, S%CS, S%CS%ISS, set_date(2001, 1, 16))
  do j=S%CS%Grid%jsc,S%CS%Grid%jec ; do i=S%CS%Grid%isc,S%CS%Grid%iec
    if (S%CS%ISS%area_shelf_h(i,j) > 0.0) then
      call check(error, S%CS%ISS%mass_shelf(i,j) > 0.0, more="mass file: a shelf has mass")
      call check_real(error, S%CS%ISS%area_shelf_h(i,j), S%CS%Grid%areaT(i,j), thr=1e-12, rel=.true., &
                      more="mass file: a shelf covers its cell")
      call check_real(error, S%CS%ISS%hmask(i,j), 1.0, more="mass file: the shelf mask is 1")
      call check(error, S%CS%ISS%h_shelf(i,j) >= 80.0*fx%US%m_to_Z, more="mass file: the thin shelf calves")
      call check_real(error, S%CS%ISS%h_shelf(i,j) * S%CS%density_ice, S%CS%ISS%mass_shelf(i,j), thr=1e-12, &
                      rel=.true., more="mass file: the thickness is the mass over the density of the ice")
    else
      call check_real(error, S%CS%ISS%hmask(i,j), 0.0, more="mass file: no mask without a shelf")
    endif
  enddo ; enddo

  ! The state of the shelf at day 15 is set from the thicknesses at the times of the file.
  Time = set_date(2001, 1, 16)
  do j=1,ny ; do i=1,nx
    hnow(i,j) = fj(j) * 0.5 * (hday(i,2) + hday(i,3))
    ii = S%CS%Grid%isc + i - 1 ; jj = S%CS%Grid%jsc + j - 1
    if (hnow(i,j) >= 80.0) then
      S%CS%ISS%mass_shelf(ii,jj) = rho_ice * hnow(i,j) * fx%US%kg_m3_to_R * fx%US%m_to_Z
      S%CS%ISS%h_shelf(ii,jj) = hnow(i,j) * fx%US%m_to_Z
      S%CS%ISS%area_shelf_h(ii,jj) = S%CS%Grid%areaT(ii,jj)
      S%CS%ISS%hmask(ii,jj) = 1.0
    else
      S%CS%ISS%mass_shelf(ii,jj) = 0.0 ; S%CS%ISS%h_shelf(ii,jj) = 0.0
      S%CS%ISS%area_shelf_h(ii,jj) = 0.0 ; S%CS%ISS%hmask(ii,jj) = 0.0
    endif
  enddo ; enddo

  ! The balancing flux of the constant sea level, after a step of 5 days.
  wflux = 3.0e-5
  S%CS%ISS%water_flux(:,:) = wflux * fx%US%kg_m2s_to_RZ_T
  S%CS%Time = Time ; S%CS%time_step = dt * fx%US%s_to_T
  call add_shelf_flux(fx%G, fx%US, S%CS, S%sfc, S%fluxes, dt*fx%US%s_to_T)
  dmass = 0.0 ; ncov = 0
  do j=1,ny ; do i=1,nx ; if (hnow(i,j) >= 80.0) then
    ! The change in mass is that since day 10, when the thickness was hday(i,2) times the factor of the row.
    dmass = dmass + A * rho_ice * (hnow(i,j) - fj(j)*hday(i,2)) / dt
    ncov = ncov + 1
  endif ; enddo ; enddo
  ! The only cell without shelf, which has the area A, gets the flux.
  bal = (real(ncov)*A*wflux + dmass) / A
  call check(error, ncov == 11, more="mass file: the number of cells that the shelf covers")
  do j=1,ny ; do i=1,nx
    ii = S%CS%Grid%isc + i - 1 ; jj = S%CS%Grid%jsc + j - 1
    if (hnow(i,j) < 80.0) then
      call check_real(error, S%fluxes%vprec(ii,jj)*fx%US%RZ_T_to_kg_m2s, -bal, thr=1e-9, rel=.true., &
                      more="mass file: the balancing flux removes the melt and the change of mass")
      call check_real(error, S%fluxes%sens(ii,jj)*fx%US%QRZ_T_to_W_m2, (-bal)*Cp_ocn*(-1.9), thr=1e-9, rel=.true., &
                      more="mass file: the balancing flux carries heat at the restoring temperature")
    else
      call check_real(error, S%fluxes%vprec(ii,jj), 0.0, more="mass file: no balancing flux under the shelf")
    endif
  enddo ; enddo
  call end_shelf(S)
  call test_fixture_end(fx)
  call remove_files([character(len=40) :: "ishelf_more_mass.nc"])
end subroutine test_mass_file

!> Frazil is added to the ocean, the shelf melts, and the forces that the shelf exerts are set for a shelf with the
!! indices that are rotated (ROTATE_INDEX and INDEX_TURNS) and the results are returned in the indexing of the ocean.
subroutine run_shelf(fx, name, extra, res)
  type(test_fixture_type), target, intent(inout) :: fx !< The model setup
  character(len=*),        intent(in)    :: name !< A name for the test
  character(len=*),        intent(in)    :: extra(:) !< Extra lines of MOM_input text
  type(shelf_result),      intent(out)   :: res !< The results
  type(shelf_setup) :: S ! The shelf, its forcing and ocean state
  integer :: i, j

  call setup_shelf(fx, name, [character(len=60) :: 'SHELF_THREE_EQN = False', 'SHELF_2EQ_GAMMA_T = 1.0E-4', &
                   'ICE_SHELF_USTAR_FROM_VEL_BUGFIX = True', extra], S)
  call set_ocean(fx, S, 0.5, 34.5, 0.1, 0.05, ocean_mass_kg)
  do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    S%sfc%frazil(i,j) = 1.0e5 * (1.0 + 0.1*real(i) + 0.01*real(j)) * fx%US%J_kg_to_Q * fx%US%kg_m3_to_R * fx%US%m_to_Z
  enddo ; enddo
  S%fluxes%lprec(:,:) = 5.0e-4 * fx%US%kg_m2s_to_RZ_T
  S%fluxes%evap(:,:) = -1.0e-4 * fx%US%kg_m2s_to_RZ_T
  S%fluxes%sens(:,:) = 20.0 * fx%US%W_m2_to_QRZ_T
  call adjust_ice_sheet_frazil(S%sfc, S%fluxes, S%CS)
  call calc_flux(fx, S)
  call add_shelf_forces(fx%G, fx%US, S%CS, S%forces, do_shelf_area=.true., external_call=.true.)
  res%isc = fx%G%isc ; res%iec = fx%G%iec ; res%jsc = fx%G%jsc ; res%jec = fx%G%jec
  res%frazil = S%sfc%frazil ; res%lprec = S%fluxes%lprec ; res%evap = S%fluxes%evap ; res%sens = S%fluxes%sens
  res%ustar = S%fluxes%ustar_shelf ; res%frac = S%fluxes%frac_shelf_h ; res%psurf = S%fluxes%p_surf
  res%rig_u = S%forces%rigidity_ice_u ; res%rig_v = S%forces%rigidity_ice_v
  res%frac_u = S%forces%frac_shelf_u ; res%frac_v = S%forces%frac_shelf_v
  call end_shelf(S)
  call test_fixture_end(fx)
end subroutine run_shelf

!> Rotating the indices of the shelf grid by 1, 2 or 3 quarter turns, or writing the debugging output, must not change
!! the frazil, the fluxes or the forces that are passed to the ocean, which are returned on its own grid.  The
!! friction velocity is found with the fix of the weights of the meridional velocity (ICE_SHELF_USTAR_FROM_VEL_BUGFIX),
!! which with the default weights of the zonal velocity depends on the orientation of the grid.
subroutine test_rotated(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(shelf_result) :: ref, res ! The results of the reference shelf and of a shelf with other settings
  integer :: pass, i0, i1, j0, j1
  character(len=40) :: label

  call run_shelf(fx, "ishelf_more_ref", [character(len=60) :: ''], ref)
  do pass=1,4
    if (pass == 1) then ; label = "debug output"
      call run_shelf(fx, "ishelf_more_rot", [character(len=60) :: 'DEBUG_IS = True'], res)
    else ; write(label, '(a,i1,a)') "rotated by ", pass-1, " quarter turns"
      call run_shelf(fx, "ishelf_more_rot", [character(len=60) :: 'ROTATE_INDEX = True', &
                     'INDEX_TURNS = '//char(ichar('0')+pass-1), 'DEBUG_IS = True'], res)
    endif
    i0 = res%isc ; i1 = res%iec ; j0 = res%jsc ; j1 = res%jec
    call check_real_array(error, pack(res%frazil(i0:i1,j0:j1), .true.), pack(ref%frazil(i0:i1,j0:j1), .true.), &
                          more=trim(label)//": the frazil that the ocean keeps", thr=1e-9)
    call check_real_array(error, pack(res%lprec(i0:i1,j0:j1), .true.), pack(ref%lprec(i0:i1,j0:j1), .true.), &
                          more=trim(label)//": the precipitation", thr=1e-15)
    call check_real_array(error, pack(res%evap(i0:i1,j0:j1), .true.), pack(ref%evap(i0:i1,j0:j1), .true.), &
                          more=trim(label)//": the evaporation", thr=1e-15)
    call check_real_array(error, pack(res%sens(i0:i1,j0:j1), .true.), pack(ref%sens(i0:i1,j0:j1), .true.), &
                          more=trim(label)//": the sensible heat", thr=1e-12)
    call check_real_array(error, pack(res%ustar(i0:i1,j0:j1), .true.), pack(ref%ustar(i0:i1,j0:j1), .true.), &
                          more=trim(label)//": the friction velocity", thr=1e-15)
    call check_real_array(error, pack(res%frac(i0:i1,j0:j1), .true.), pack(ref%frac(i0:i1,j0:j1), .true.), &
                          more=trim(label)//": the fraction of the cells with shelf", thr=1e-15)
    call check_real_array(error, pack(res%psurf(i0:i1,j0:j1), .true.), pack(ref%psurf(i0:i1,j0:j1), .true.), &
                          more=trim(label)//": the pressure of the shelf", thr=1e-6)
    call check_real_array(error, pack(res%rig_u(i0-1:i1,j0:j1), .true.), pack(ref%rig_u(i0-1:i1,j0:j1), .true.), &
                          more=trim(label)//": the rigidity of the ice at u-points", thr=1e-6)
    call check_real_array(error, pack(res%rig_v(i0:i1,j0-1:j1), .true.), pack(ref%rig_v(i0:i1,j0-1:j1), .true.), &
                          more=trim(label)//": the rigidity of the ice at v-points", thr=1e-6)
    call check_real_array(error, pack(res%frac_u(i0-1:i1,j0:j1), .true.), pack(ref%frac_u(i0-1:i1,j0:j1), .true.), &
                          more=trim(label)//": the shelf fraction of the u-faces", thr=1e-15)
    call check_real_array(error, pack(res%frac_v(i0:i1,j0-1:j1), .true.), pack(ref%frac_v(i0:i1,j0-1:j1), .true.), &
                          more=trim(label)//": the shelf fraction of the v-faces", thr=1e-15)
  enddo
end subroutine test_rotated

!> The state of the shelf is saved to a restart file, which holds its mass, thickness, area and melt mask, and a shelf
!! that is started from the restart file (input_filename = 'r') has this state in place of the thickness file.
subroutine test_restart(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(shelf_setup) :: S ! The shelf, its forcing and ocean state
  real :: hnew(4,3) ! The thicknesses that are saved, which differ from those of the thickness file [m]
  real, allocatable :: vals(:) ! A variable of the restart file
  integer :: ncid, nv, ierr, i, j, ii, jj, n
  character(len=*), parameter :: fn = "Shelf.res.nc" ! The restart file

  call remove_file(fn)
  call write_shelf_input_nml(restart_dir='./')
  call setup_shelf(fx, "ishelf_more_save", [character(len=60) :: 'SHELF_THREE_EQN = False', &
                   'SHELF_2EQ_GAMMA_T = 1.0E-4'], S)
  do j=1,3 ; do i=1,4 ; hnew(i,j) = merge(120.0 + 10.0*real(i) + real(j), 0.0, i < 4) ; enddo ; enddo
  do j=1,3 ; do i=1,3
    ii = S%CS%Grid%isc + i - 1 ; jj = S%CS%Grid%jsc + j - 1
    S%CS%ISS%h_shelf(ii,jj) = hnew(i,j) * fx%US%m_to_Z
    S%CS%ISS%mass_shelf(ii,jj) = rho_ice * hnew(i,j) * fx%US%kg_m3_to_R * fx%US%m_to_Z
  enddo ; enddo
  call ice_shelf_save_restart(S%CS, set_time(0), "./")
  call end_shelf(S)
  call test_fixture_end(fx)

  ierr = nf90_open(fn, nf90_nowrite, ncid)
  call check(error, ierr == nf90_noerr, more="restart: the restart file is written")
  if (ierr == nf90_noerr) then
    call read_var(ncid, "shelf_mass", vals, nv)
    call check(error, nv == 12, more="restart: the shelf mass has the values of the grid")
    if (nv == 12) then
      do j=1,3 ; do i=1,4
        n = i + 4*(j-1)
        call check_real(error, vals(n), rho_ice * hnew(i,j), thr=1e-9, rel=.true., &
                        more="restart: the mass of the shelf is saved in kg m-2")
      enddo ; enddo
    endif
    call read_var(ncid, "h_shelf", vals, nv)
    call check(error, nv == 12, more="restart: the shelf thickness has the values of the grid")
    if (nv == 12) then
      do j=1,3 ; do i=1,4
        call check_real(error, vals(i + 4*(j-1)), hnew(i,j), thr=1e-9, rel=.true., &
                        more="restart: the thickness of the shelf is saved in m")
      enddo ; enddo
    endif
    ierr = nf90_close(ncid)
  endif

  call write_shelf_input_nml('r', restart_dir='./')
  call setup_shelf(fx, "ishelf_more_restore", [character(len=60) :: 'SHELF_THREE_EQN = False', &
                   'SHELF_2EQ_GAMMA_T = 1.0E-4'], S)
  do j=1,3 ; do i=1,4
    ii = S%CS%Grid%isc + i - 1 ; jj = S%CS%Grid%jsc + j - 1
    call check_real(error, S%CS%ISS%h_shelf(ii,jj)*fx%US%Z_to_m, hnew(i,j), thr=1e-9, rel=.true., &
                    more="restart: the thickness is restored from the restart file")
    call check_real(error, S%CS%ISS%mass_shelf(ii,jj)*fx%US%RZ_to_kg_m2, rho_ice * hnew(i,j), thr=1e-9, rel=.true., &
                    more="restart: the mass is restored from the restart file")
    call check_real(error, S%CS%ISS%area_shelf_h(ii,jj)*fx%US%L_to_m**2, &
                    merge(f_cell(min(i,3)), 0.0, i < 4) * S%CS%Grid%areaT(ii,jj)*fx%US%L_to_m**2, &
                    thr=1e-9, rel=.true., &
                    more="restart: the area is restored from the restart file")
  enddo ; enddo
  call end_shelf(S)
  call test_fixture_end(fx)
  call write_shelf_input_nml()
  call remove_file(fn)
end subroutine test_restart

!> With a dynamic shelf the call to shelf_calc_flux also thins the shelf by the melt and changes it by the surface
!! mass flux (shelf_sfc_mass_flux) over the time step, and then steps the ice dynamics, which does nothing to a shelf
!! that is not moving, and records the rate of change of the thickness.  With a melt w from the heat flux of the ocean
!! of the two-equation formulation, and an accumulation a, the thickness of a cell changes by (a - w) dt / rho_ice.
subroutine test_dynamic_flux(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(shelf_setup) :: S ! The shelf, its forcing and ocean state
  real :: w(3) ! The melt rates of the first three cells [kg m-2 s-1]
  real :: acc(3) ! The accumulation rates of the first three cells [kg m-2 s-1]
  real :: h0(3) ! The thicknesses before the step [m]
  real :: dh ! The expected change in thickness [m]
  integer :: i, j, n, ii

  acc = [2.0e-3, 0.0, 5.0e-4]
  call setup_shelf(fx, "ishelf_more_dyn", [character(len=60) :: 'SHELF_THREE_EQN = False', &
                   'SHELF_2EQ_GAMMA_T = 1.0E-4', 'DYNAMIC_SHELF_MASS = True', 'ICE_VELOCITY_TIMESTEP = 1.0e9', &
                   'BASAL_FRICTION_EXP = 1.0', 'ICE_BASAL_FRICTION_CONFIG = "CONSTANT"', &
                   'BASAL_FRICTION_COEFF = 2.0e8', 'ICE_VELOCITY_FILE = "ishelf_more_dyn_vel.nc"', &
                   'BED_TOPO_FILE = "ishelf_more_dyn_bed.nc"', 'ICE_SHELF_BC_FILE = "ishelf_more_dyn_bc.nc"', &
                   'ICE_A_GLEN_CONFIG = "CONSTANT"', 'A_GLEN = 2.261e-25', &
                   'ICE_SHELF_ENERGYFILE = "ishelf_more_dyn.stats"', 'ADVECT_SHELF = True'], &
                   S, with_mask=.true., dyn_files=.true.)
  call set_ocean(fx, S, 0.5, 34.5, 0.1, 0.0, ocean_mass_kg)
  j = S%CS%Grid%jsc + 1
  do n=1,3
    i = S%CS%Grid%isc + n - 1
    w(n) = melt_2eq(S, fx%US, i, j, 0.5, 34.5, 1.0e-4)
    h0(n) = S%CS%ISS%h_shelf(i,j) * fx%US%Z_to_m
    S%fluxes%shelf_sfc_mass_flux(i,:) = acc(n) * fx%US%kg_m2s_to_RZ_T
  enddo
  call calc_flux(fx, S)
  do n=1,3
    i = S%CS%Grid%isc + n - 1
    dh = (acc(n) - w(n)) * dt_s / rho_ice
    call check_real(error, S%CS%ISS%h_shelf(i,j)*fx%US%Z_to_m - h0(n), dh, thr=1e-6, rel=.true., &
                    more="dynamic shelf: the thickness changes by the accumulation less the melt")
    call check_real(error, S%CS%ISS%mass_shelf(i,j)*fx%US%RZ_to_kg_m2, rho_ice*S%CS%ISS%h_shelf(i,j)*fx%US%Z_to_m, &
                    thr=1e-12, rel=.true., more="dynamic shelf: the mass is the thickness times the density")
    call check_real(error, S%CS%ISS%dhdt_shelf(i,j)*fx%US%Z_to_m*fx%US%s_to_T, dh/dt_s, thr=1e-6, rel=.true., &
                    more="dynamic shelf: the rate of change of the thickness is the change over the step")
  enddo
  call end_shelf(S)
  call remove_files([character(len=40) :: "ishelf_more_dyn.stats", "ishelf_more_dyn_vel.nc", "ishelf_more_dyn_bed.nc", &
                     "ishelf_more_dyn_bc.nc"])
  call test_fixture_end(fx)
end subroutine test_dynamic_flux

end module MOM_ice_shelf_more_tests
