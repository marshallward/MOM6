! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the globally integrated diagnostics of MOM_sum_output, which are written to the ocean.stats files: the
!! total mass, the kinetic and available potential energies, the salt and heat contents, the CFL numbers, the
!! budgets of mass, salt and heat that use the net input through the surface and the times at which output is written.
!!
!! The state is made from polynomials of the grid indices.  Each test runs the module and then reads the
!! netCDF version of the file, ocean.stats.nc, which is in MKS units, and compares each variable with the value that
!! is found here from the definition of the quantity, in MKS units, so that the tests also check the unit conversions
!! and can be run with rescaled units.
module MOM_sum_output_tests

use MOM_forcing_type, only : forcing
use MOM_diag_mediator_tests, only : read_var
use MOM_grid, only : ocean_grid_type
use MOM_sum_output, only : sum_output_CS, MOM_sum_output_init, MOM_sum_output_end, write_energy, accumulate_net_input
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real_array, fail
use MOM_time_manager, only : time_type, set_time, operator(+)
use MOM_tracer_flow_control, only : tracer_flow_control_CS
use MOM_variables, only : thermo_var_ptrs, surface
use netcdf, only : nf90_open, nf90_close, nf90_noerr, nf90_nowrite
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, f_h, f_u, f_v, f_T, f_S, f_g, chk, check_var_n, Cp_m, dt_m, Rho0_m

real, parameter :: Cp_m = 3992.0    !< The heat capacity of sea water used by the tests [J kg-1 degC-1]
real, parameter :: dt_m = 600.0     !< The time step that is given to the module for the CFL numbers [s]
real, parameter :: Rho0_m = 1035.0  !< The reference density of the Boussinesq model [kg m-3]

contains

!> Collect the tests of the integrated diagnostics
subroutine collect_tests(testsuite)
  type(unittest_type), allocatable, intent(out) :: testsuite(:) !< The tests

  testsuite = [ &
      new_unittest("mass, energies, salt and heat of a state", test_totals), &
      new_unittest("budgets with the net input at the surface", test_budgets), &
      new_unittest("times of the output with a geometric interval", test_geometric), &
      new_unittest("state without thermodynamics or potential energy", test_simple) &
      ]
end subroutine collect_tests

!> The thickness of layer k [m]
real function f_h(i, j, k)
  integer, intent(in) :: i !< The zonal index
  integer, intent(in) :: j !< The meridional index
  integer, intent(in) :: k !< The layer
  f_h = 10.0 + 3.0*real(k) + 0.5*real(i) + 0.25*real(j)
end function f_h

!> The zonal velocity at a u-point [m s-1]
real function f_u(I, j, k)
  integer, intent(in) :: I !< The zonal index of the u-point
  integer, intent(in) :: j !< The meridional index
  integer, intent(in) :: k !< The layer
  f_u = 0.01*(real(k) + 0.3*real(I) - 0.2*real(j) - 2.0)
end function f_u

!> The meridional velocity at a v-point [m s-1]
real function f_v(i, J, k)
  integer, intent(in) :: i !< The zonal index
  integer, intent(in) :: J !< The meridional index of the v-point
  integer, intent(in) :: k !< The layer
  f_v = -0.012*(real(k) - 0.25*real(i) + 0.35*real(J) - 3.0)
end function f_v

!> The temperature [degC]
real function f_T(i, j, k)
  integer, intent(in) :: i !< The zonal index
  integer, intent(in) :: j !< The meridional index
  integer, intent(in) :: k !< The layer
  f_T = 20.0 - 2.0*real(k) + 0.1*real(i) - 0.05*real(j)
end function f_T

!> The salinity [ppt]
real function f_S(i, j, k)
  integer, intent(in) :: i !< The zonal index
  integer, intent(in) :: j !< The meridional index
  integer, intent(in) :: k !< The layer
  f_S = 34.0 + 0.2*real(k) + 0.01*real(i) + 0.02*real(j)
end function f_S

!> A horizontal pattern that multiplies the fluxes through the surface [nondim]
real function f_g(i, j)
  integer, intent(in) :: i !< The zonal index
  integer, intent(in) :: j !< The meridional index
  f_g = 1.0 + 0.01*real(i) + 0.02*real(j)
end function f_g

!> Check one scalar or profile in the stats file against the expected values.  The profile has the values of every
!! record that has been written, in the order of the file.  The values are compared to within a relative round-off of
!! 1e-6 of the largest magnitude, as the file may hold single precision numbers.  The totals of heat are larger than the
!! missing value of the diagnostic files, so the comparison does not use that of the diagnostics.
subroutine chk(error, ncid, name, w)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  integer,          intent(in) :: ncid !< The netCDF file
  character(len=*), intent(in) :: name !< The name of the variable
  real,             intent(in) :: w(:) !< The expected values [a]
  real, allocatable :: values(:) ! The values in the file [a]
  integer :: n ! The number of values in the file

  call read_var(ncid, name, values, n)
  if (n < 0) then
    call fail(error, "Variable "//trim(name)//" is not in the stats file or could not be read")
    return
  endif
  call check(error, n, size(w), more="number of values of "//trim(name)//" in the stats file")
  if (n /= size(w)) return
  ! The tolerance is relative to the largest expected value, as the budgets are differences of terms of
  ! similar size, and it is 1e-6 because the depth of the fluid (H0) is found from a list of depths with a
  ! resolution of about 1e-7 of the depth.
  call check_real_array(error, values, w, thr=1.0e-6*maxval(abs(w)), &
             more="every value of "//trim(name)//" in the stats file is as expected")
end subroutine chk

!> Set up the module for a model with the given parameters, and the state that the tests share, in internal units.
subroutine setup(fx, name, params, h_m, u, v, h, CS, tfc, ntrunc)
  type(test_fixture_type), intent(inout) :: fx !< The fixture
  character(len=*),        intent(in)    :: name !< The name of the test, which is also the name of the file
  character(len=*),        intent(in)    :: params(:) !< Lines of MOM_input text for this test
  real, allocatable,       intent(out)   :: h_m(:,:,:) !< The layer thicknesses in the grid arrays [m]
  real, allocatable,       intent(out)   :: u(:,:,:) !< The zonal velocity [L T-1 ~> m s-1]
  real, allocatable,       intent(out)   :: v(:,:,:) !< The meridional velocity [L T-1 ~> m s-1]
  real, allocatable,       intent(out)   :: h(:,:,:) !< The layer thicknesses [H ~> m or kg m-2]
  type(sum_output_CS),     pointer       :: CS !< The control structure of the module
  type(tracer_flow_control_CS), pointer  :: tfc !< The tracer flow control structure, with no packages
  integer, target,         intent(inout) :: ntrunc !< The number of truncations of the velocity
  integer :: i, j, k

  call test_fixture_init(fx, name, [character(len=60) :: 'DT = 600.', 'ENERGYFILE = '//name, params])
  allocate(u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,fx%GV%ke), source=0.0)
  allocate(v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,fx%GV%ke), source=0.0)
  allocate(h(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,fx%GV%ke), source=0.0)
  allocate(h_m, mold=h)
  do k=1,fx%GV%ke
    do j=fx%G%jsd,fx%G%jed ; do I=fx%G%IsdB,fx%G%IedB
      u(I,j,k) = f_u(I, j, k) * fx%US%m_s_to_L_T
    enddo ; enddo
    do J=fx%G%JsdB,fx%G%JedB ; do i=fx%G%isd,fx%G%ied
      v(i,J,k) = f_v(i, J, k) * fx%US%m_s_to_L_T
    enddo ; enddo
    do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
      h_m(i,j,k) = f_h(i, j, k) ; h(i,j,k) = h_m(i,j,k) * fx%GV%m_to_H
    enddo ; enddo
  enddo
  nullify(CS) ; allocate(tfc)
  call MOM_sum_output_init(fx%G, fx%GV, fx%US, fx%PF, "./", ntrunc, set_time(0), CS)
end subroutine setup

!> Check the total mass, the energies, the CFL numbers, the salt and the heat of a state in a Boussinesq model.
!!
!! The mass of a layer is the density Rho0 times the thicknesses times the areas of the cells.  The kinetic energy of
!! a layer is a quarter of the mass of each cell times the sum of the squares of the velocities at its four faces.
!! All of the cells of the grid are ocean, with a flat bottom at 1000 m, so that the list of depths has only that
!! depth and the depth of the zero available potential energy of an interface is 1000 m less the mean over the cells of
!! the depth of the fluid below the interface.  The available potential energy of an interface is then half of the
!! reduced gravity times Rho0 times the area times the sum over the cells of the squares of the departures of the
!! depth of the fluid below the interface from that mean.  The CFL numbers are the largest |u| dt / dx
!! over the faces, as the cells are uniform.  Salt and heat are the sums of the masses of the cells times the
!! salinity, and times the temperature and the heat capacity.  Nothing has changed between the first call and the
!! first output, so all the changes and the anomalies in the budgets of the first call are zero.
subroutine test_totals(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(sum_output_CS), pointer :: CS => NULL()
  type(tracer_flow_control_CS), pointer :: tfc => NULL()
  type(thermo_var_ptrs) :: tv
  real, allocatable :: h_m(:,:,:), u(:,:,:), v(:,:,:), h(:,:,:), T3(:,:,:), S3(:,:,:)
  real, allocatable, target :: Tt(:,:,:), St(:,:,:)
  real, allocatable :: gp(:), gp0(:)
  real :: area, dx, mass_lay(5), ke_lay(5), pe(6), hmean, dev, mt
  real :: Z0(6), saltT, heatT, cfl_t
  integer, target :: ntrunc
  integer :: i, j, k, is, ie, js, je, nz, ncid, ierr, I1, J1
  real :: hbel(5)

  ntrunc = 0
  call setup(fx, "stats_totals", [character(len=60) :: 'WRITE_TRACER_MIN_MAX = True', &
             'WRITE_TRACER_MIN_MAX_LOC = True'], h_m, u, v, h, CS, tfc, ntrunc)
  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec ; nz = fx%GV%ke
  allocate(Tt, St, mold=h) ; allocate(T3, S3, mold=h)
  do k=1,nz ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    T3(i,j,k) = f_T(i,j,k) ; S3(i,j,k) = f_S(i,j,k)
  enddo ; enddo ; enddo
  Tt(:,:,:) = T3(:,:,:) * fx%US%degC_to_C ; St(:,:,:) = S3(:,:,:) * fx%US%ppt_to_S
  tv%T => Tt ; tv%S => St ; tv%C_p = Cp_m * fx%US%J_kg_to_Q * fx%US%C_to_degC
  call check(error, fx%GV%Boussinesq, .true., more="the grid is Boussinesq")
  ! The reduced gravities of the interfaces [m s-2] are put in the vertical grid and restored at the end
  allocate(gp0, source=fx%GV%g_prime) ; allocate(gp(nz+1))
  do k=1,nz+1 ; gp(k) = 0.1 / real(k*k) ; enddo
  fx%GV%g_prime(:) = gp(:) * (fx%US%m_to_L**2 / fx%US%m_to_Z) / fx%US%s_to_T**2

  call write_energy(u, v, h, tv, set_time(0), 0, fx%G, fx%GV, fx%US, CS, tfc)
  call MOM_sum_output_end(CS)
  fx%GV%g_prime(:) = gp0(:)

  area = fx%G%areaT(is,js) * fx%US%L_to_m**2
  dx = fx%G%dxCu(is,js) * fx%US%L_to_m
  ierr = nf90_open("stats_totals.stats.nc", nf90_nowrite, ncid)
  if (ierr /= nf90_noerr) ierr = nf90_open("stats_totals.nc", nf90_nowrite, ncid)
  call check(error, ierr == nf90_noerr, .true., more="the stats file can be opened")
  if (ierr /= nf90_noerr) then ; call test_fixture_end(fx) ; return ; endif

  mass_lay(:) = 0.0 ; ke_lay(:) = 0.0 ; pe(:) = 0.0 ; saltT = 0.0 ; heatT = 0.0 ; hbel(:) = 0.0
  do k=1,nz
    do j=js,je ; do i=is,ie
      mass_lay(k) = mass_lay(k) + Rho0_m*h_m(i,j,k)*area
      ke_lay(k) = ke_lay(k) + 0.25*Rho0_m*h_m(i,j,k)*area * ( &
          (f_u(i-1,j,k)**2 + f_u(i,j,k)**2) + (f_v(i,j-1,k)**2 + f_v(i,j,k)**2) )
      saltT = saltT + 1.0e-3 * f_S(i,j,k) * Rho0_m*h_m(i,j,k)*area
      heatT = heatT + Cp_m * f_T(i,j,k) * Rho0_m*h_m(i,j,k)*area
    enddo ; enddo
  enddo
  ! The depth of the fluid below an interface, and its mean over the cells, give the zero of the available energy
  Z0(nz+1) = 1000.0
  do k=nz,1,-1
    hmean = 0.0
    do j=js,je ; do i=is,ie ; hmean = hmean + sum(h_m(i,j,k:nz)) ; enddo ; enddo
    hmean = hmean / real((ie-is+1)*(je-js+1))
    Z0(k) = 1000.0 - hmean
    pe(k) = 0.0
    do j=js,je ; do i=is,ie
      dev = sum(h_m(i,j,k:nz)) - hmean
      pe(k) = pe(k) + 0.5*Rho0_m*gp(k)*area*dev**2
    enddo ; enddo
  enddo
  pe(nz+1) = 0.0
  cfl_t = 0.0
  do k=1,nz
    do j=js,je ; do I1=fx%G%IscB,fx%G%IecB
      cfl_t = max(cfl_t, abs(f_u(I1,j,k))*dt_m/dx)
    enddo ; enddo
    do J1=fx%G%JscB,fx%G%JecB ; do i=is,ie
      cfl_t = max(cfl_t, abs(f_v(i,J1,k))*dt_m/(fx%G%dyCv(i,J1)*fx%US%L_to_m))
    enddo ; enddo
  enddo
  mt = sum(mass_lay)

  call chk(error, ncid, "Mass_lay", mass_lay)
  call chk(error, ncid, "Mass", [mt])
  call chk(error, ncid, "KE", ke_lay)
  call chk(error, ncid, "APE", pe)
  call chk(error, ncid, "En", [sum(ke_lay) + sum(pe)])
  call chk(error, ncid, "H0", Z0)
  call chk(error, ncid, "Mass_chg", [0.0])
  call chk(error, ncid, "Mass_anom", [0.0])
  call chk(error, ncid, "max_CFL_trans", [cfl_t])
  call chk(error, ncid, "max_CFL_lin", [cfl_t])
  call chk(error, ncid, "Salt", [saltT])
  call chk(error, ncid, "Heat", [heatT])
  call chk(error, ncid, "Salt_chg", [0.0])
  call chk(error, ncid, "Heat_chg", [0.0])
  call chk(error, ncid, "Salt_anom", [0.0])
  call chk(error, ncid, "Heat_anom", [0.0])
  call chk(error, ncid, "Ntrunc", [0.0])
  ierr = nf90_close(ncid)
  call test_fixture_end(fx)
end subroutine test_totals

!> Check the anomalies in the budgets of mass, salt and heat, which are the changes of the totals between outputs
!! less the net input through the surface that accumulate_net_input found since the last output.
!!
!! The first output is at the start time.  Then the thicknesses are increased, the net input through the surface is
!! accumulated, and a second output is written one day later.  The module does not write a record at a call between
!! the two times, when the model time is before the next time of output.  The expected net input of water is the
!! area, the time step and the sum of the fluxes of each of the fields of water.  The input of heat is that of the
!! radiation, latent and sensible heat, the heat of the fresh water at the sea surface temperature, the frazil heat and
!! the added heat.  The input of salt is 1000 times the flux of salt, in ppt kg.  The changes in the totals are
!! those of the added mass at the original temperature and salinity.
subroutine test_budgets(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(sum_output_CS), pointer :: CS => NULL()
  type(tracer_flow_control_CS), pointer :: tfc => NULL()
  type(thermo_var_ptrs) :: tv
  type(forcing) :: fl
  type(surface) :: sfc
  real, allocatable :: h_m(:,:,:), u(:,:,:), v(:,:,:), h(:,:,:), h2(:,:,:)
  real, allocatable, target :: Tt(:,:,:), St(:,:,:), frz(:,:)
  real :: area, dM, fw, fwin, heat_in, salt_in, chg_mass, chg_salt, chg_heat, SST, tot_fw
  real :: sw, lw, lat, sens, hadd, salf
  integer, target :: ntrunc
  integer :: i, j, k, is, ie, js, je, nz, ncid, ierr
  real, parameter :: dt_in = 3600.0 ! The time over which the fluxes are accumulated [s]

  ntrunc = 0
  call setup(fx, "stats_budget", [character(len=60) :: 'WRITE_STOCKS = True'], h_m, u, v, h, CS, tfc, ntrunc)
  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec ; nz = fx%GV%ke
  allocate(Tt(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,nz), St(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,nz))
  do k=1,nz ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    Tt(i,j,k) = f_T(i,j,k) * fx%US%degC_to_C ; St(i,j,k) = f_S(i,j,k) * fx%US%ppt_to_S
  enddo ; enddo ; enddo
  tv%T => Tt ; tv%S => St ; tv%C_p = Cp_m * fx%US%J_kg_to_Q * fx%US%C_to_degC
  allocate(frz(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed))
  tv%frazil => frz
  allocate(sfc%SST(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed))
  allocate(fl%evap, fl%lprec, fl%fprec, fl%vprec, fl%lrunoff, fl%lrunoff_glc, fl%frunoff, fl%frunoff_glc, &
           mold=frz)
  allocate(fl%sw, fl%lw, fl%latent, fl%sens, fl%heat_added, fl%salt_flux, mold=frz)
  SST = 12.0 ; fw = 3.5e-5 ; sw = 120.0 ; lw = -60.0 ; lat = -30.0 ; sens = -5.0 ; hadd = 7.0 ; salf = 1.0e-6
  do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    sfc%SST(i,j) = (SST + 0.1*real(i)) * fx%US%degC_to_C
    fl%evap(i,j) = -2.0e-5*f_g(i,j) * fx%US%kg_m2s_to_RZ_T
    fl%lprec(i,j) = 3.0e-5*f_g(i,j) * fx%US%kg_m2s_to_RZ_T
    fl%vprec(i,j) = 1.0e-5*f_g(i,j) * fx%US%kg_m2s_to_RZ_T
    fl%fprec(i,j) = 0.5e-5*f_g(i,j) * fx%US%kg_m2s_to_RZ_T
    fl%lrunoff(i,j) = 0.2e-5*f_g(i,j) * fx%US%kg_m2s_to_RZ_T
    fl%lrunoff_glc(i,j) = 0.1e-5*f_g(i,j) * fx%US%kg_m2s_to_RZ_T
    fl%frunoff(i,j) = 0.3e-5*f_g(i,j) * fx%US%kg_m2s_to_RZ_T
    fl%frunoff_glc(i,j) = 0.4e-5*f_g(i,j) * fx%US%kg_m2s_to_RZ_T
    fl%sw(i,j) = sw*f_g(i,j) * fx%US%W_m2_to_QRZ_T ; fl%lw(i,j) = lw*f_g(i,j) * fx%US%W_m2_to_QRZ_T
    fl%latent(i,j) = lat*f_g(i,j) * fx%US%W_m2_to_QRZ_T ; fl%sens(i,j) = sens*f_g(i,j) * fx%US%W_m2_to_QRZ_T
    fl%heat_added(i,j) = hadd*f_g(i,j) * fx%US%W_m2_to_QRZ_T
    fl%salt_flux(i,j) = salf*f_g(i,j) * fx%US%kg_m2s_to_RZ_T
    ! The frazil heat is in J m-2, which is Q R Z in internal units
    frz(i,j) = 2.0e3*f_g(i,j) * fx%US%J_kg_to_Q * fx%US%kg_m3_to_R * fx%US%m_to_Z
  enddo ; enddo

  call write_energy(u, v, h, tv, set_time(0), 0, fx%G, fx%GV, fx%US, CS, tfc)
  ! Nothing is written at a time between the outputs
  call write_energy(u, v, h, tv, set_time(43200), 1, fx%G, fx%GV, fx%US, CS, tfc)
  call accumulate_net_input(fl, sfc, tv, dt_in*fx%US%s_to_T, fx%G, fx%US, CS)

  allocate(h2, source=h)
  do k=1,nz ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    h2(i,j,k) = h(i,j,k) + 0.01*(1.0 + 0.1*real(i)) * fx%GV%m_to_H
  enddo ; enddo ; enddo
  call write_energy(u, v, h2, tv, set_time(86400), 2, fx%G, fx%GV, fx%US, CS, tfc)
  call MOM_sum_output_end(CS)

  area = fx%G%areaT(is,js) * fx%US%L_to_m**2
  chg_mass = 0.0 ; chg_salt = 0.0 ; chg_heat = 0.0 ; fwin = 0.0 ; heat_in = 0.0 ; salt_in = 0.0 ; tot_fw = 0.0
  do j=js,je ; do i=is,ie
    ! The net input of fresh water of this cell is the sum of its fluxes
    fwin = dt_in*area*f_g(i,j)*fw
    tot_fw = tot_fw + fwin
    heat_in = heat_in + dt_in*area*f_g(i,j)*((sw + lw) + (lat + sens) + hadd) &
                      + Cp_m*(SST + 0.1*real(i))*fwin + area*2.0e3*f_g(i,j)
    salt_in = salt_in + dt_in*area*f_g(i,j)*1000.0*salf
    do k=1,nz
      dM = Rho0_m*area*0.01*(1.0 + 0.1*real(i))
      chg_mass = chg_mass + dM
      chg_salt = chg_salt + f_S(i,j,k)*dM
      chg_heat = chg_heat + Cp_m*f_T(i,j,k)*dM
    enddo
  enddo ; enddo

  ierr = nf90_open("stats_budget.stats.nc", nf90_nowrite, ncid)
  if (ierr /= nf90_noerr) ierr = nf90_open("stats_budget.nc", nf90_nowrite, ncid)
  call check(error, ierr == nf90_noerr, .true., more="the stats file can be opened")
  if (ierr /= nf90_noerr) then ; call test_fixture_end(fx) ; return ; endif
  call check_var_n(error, ncid, "Mass", 2)
  call chk(error, ncid, "Mass_chg", [0.0, chg_mass])
  call chk(error, ncid, "Mass_anom", [0.0, chg_mass - tot_fw])
  call chk(error, ncid, "Salt_chg", [0.0, 1.0e-3*chg_salt])
  call chk(error, ncid, "Salt_anom", [0.0, 1.0e-3*(chg_salt - salt_in)])
  call chk(error, ncid, "Heat_chg", [0.0, chg_heat])
  call chk(error, ncid, "Heat_anom", [0.0, chg_heat - heat_in])
  ierr = nf90_close(ncid)
  call test_fixture_end(fx)
end subroutine test_budgets

!> Check that a variable has the expected number of records in the file
subroutine check_var_n(error, ncid, name, n_expect)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  integer,          intent(in) :: ncid !< The netCDF file
  character(len=*), intent(in) :: name !< The name of the variable
  integer,          intent(in) :: n_expect !< The expected number of values
  real, allocatable :: values(:) ! The values in the file [a]
  integer :: n ! The number of values in the file

  call read_var(ncid, name, values, n)
  call check(error, n, n_expect, more="number of records of "//trim(name)//" in the stats file")
end subroutine check_var_n

!> Check the times at which records are written when the interval between outputs starts at an eighth of a day and
!! doubles with each output until it reaches the regular interval of one day.
!!
!! The model calls write_energy every hour for a day.  The first call writes.  The module adds the interval to the
!! previous time of output and then doubles the interval, so the next outputs are 3 hours, then 3 + 3 = 6 hours, then
!! 6 + 6 = 12 hours, and then 12 + 12 = 24 hours, which reaches the end of the geometric sequence at 24 hours.  The
!! five records are at 0, 3, 6, 12 and 24 hours, which are 0, 0.125, 0.25, 0.5 and 1 day.
subroutine test_geometric(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(sum_output_CS), pointer :: CS => NULL()
  type(tracer_flow_control_CS), pointer :: tfc => NULL()
  type(thermo_var_ptrs) :: tv
  real, allocatable :: h_m(:,:,:), u(:,:,:), v(:,:,:), h(:,:,:)
  integer, target :: ntrunc
  integer :: n, ncid, ierr

  ntrunc = 0
  call setup(fx, "stats_geometric", [character(len=60) :: 'ENERGYSAVEDAYS = 1.0', &
             'ENERGYSAVEDAYS_GEOMETRIC = 0.125', 'ENABLE_THERMODYNAMICS = False', 'CALCULATE_APE = False'], &
             h_m, u, v, h, CS, tfc, ntrunc)
  do n=0,24
    call write_energy(u, v, h, tv, set_time(3600*n), n, fx%G, fx%GV, fx%US, CS, tfc)
  enddo
  call MOM_sum_output_end(CS)

  ierr = nf90_open("stats_geometric.stats.nc", nf90_nowrite, ncid)
  if (ierr /= nf90_noerr) ierr = nf90_open("stats_geometric.nc", nf90_nowrite, ncid)
  call check(error, ierr == nf90_noerr, .true., more="the stats file can be opened")
  if (ierr /= nf90_noerr) then ; call test_fixture_end(fx) ; return ; endif
  call check_var_n(error, ncid, "Mass", 5)
  call chk(error, ncid, "Time", [0.0, 0.125, 0.25, 0.5, 1.0])
  ierr = nf90_close(ncid)
  call test_fixture_end(fx)
end subroutine test_geometric

!> Check a model with no temperature or salinity and no calculation of the available potential energy.
!!
!! Then there are no variables of salt and heat in the file, the potential energy and the zero depths are zero, and
!! the energy is the kinetic energy of the layers, which is a quarter of the mass of each cell times the sum of the
!! squares of the velocities on its four faces.  The total mass is Rho0 times the sum of the volume of the cells.
subroutine test_simple(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(sum_output_CS), pointer :: CS => NULL()
  type(tracer_flow_control_CS), pointer :: tfc => NULL()
  type(thermo_var_ptrs) :: tv
  real, allocatable :: h_m(:,:,:), u(:,:,:), v(:,:,:), h(:,:,:), vals(:)
  integer, target :: ntrunc
  integer :: i, j, k, is, ie, js, je, nz, ncid, ierr, n
  real :: area, mt, ke_lay(5), mass_lay(5)

  ntrunc = 0
  call setup(fx, "stats_simple", [character(len=60) :: 'ENABLE_THERMODYNAMICS = False', 'CALCULATE_APE = False', &
             'ENERGYSAVEDAYS = 0.5'], h_m, u, v, h, CS, tfc, ntrunc)
  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec ; nz = fx%GV%ke
  call write_energy(u, v, h, tv, set_time(0), 0, fx%G, fx%GV, fx%US, CS, tfc)
  call write_energy(u, v, h, tv, set_time(21600), 1, fx%G, fx%GV, fx%US, CS, tfc)
  call write_energy(u, v, h, tv, set_time(43200), 2, fx%G, fx%GV, fx%US, CS, tfc)
  call MOM_sum_output_end(CS)

  area = fx%G%areaT(is,js) * fx%US%L_to_m**2
  mass_lay(:) = 0.0 ; ke_lay(:) = 0.0
  do k=1,nz ; do j=js,je ; do i=is,ie
    mass_lay(k) = mass_lay(k) + Rho0_m*h_m(i,j,k)*area
    ke_lay(k) = ke_lay(k) + 0.25*Rho0_m*h_m(i,j,k)*area * ( &
        (f_u(i-1,j,k)**2 + f_u(i,j,k)**2) + (f_v(i,j-1,k)**2 + f_v(i,j,k)**2) )
  enddo ; enddo ; enddo
  mt = sum(mass_lay)

  ierr = nf90_open("stats_simple.stats.nc", nf90_nowrite, ncid)
  if (ierr /= nf90_noerr) ierr = nf90_open("stats_simple.nc", nf90_nowrite, ncid)
  call check(error, ierr == nf90_noerr, .true., more="the stats file can be opened")
  if (ierr /= nf90_noerr) then ; call test_fixture_end(fx) ; return ; endif
  call check_var_n(error, ncid, "Mass", 2)
  call chk(error, ncid, "Mass", [mt, mt])
  call chk(error, ncid, "KE", [ke_lay, ke_lay])
  call chk(error, ncid, "En", [sum(ke_lay), sum(ke_lay)])
  call chk(error, ncid, "APE", [(0.0, i=1,2*(nz+1))])
  call chk(error, ncid, "H0", [(0.0, i=1,2*(nz+1))])
  call chk(error, ncid, "Mass_chg", [0.0, 0.0])
  call read_var(ncid, "Salt", vals, n)
  call check(error, n < 0, .true., more="there is no salt in the file without thermodynamics")
  ierr = nf90_close(ncid)
  call test_fixture_end(fx)
end subroutine test_simple

end module MOM_sum_output_tests
