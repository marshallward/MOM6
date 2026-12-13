! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the diagnostics of the MOM_diagnostics module: the layer and column diagnostics, the budget of the
!! kinetic energy, the surface, transport and static diagnostics.
!!
!! The driver that runs this test requests every diagnostic that the module can register, so that the code that
!! computes them runs.  FMS stops a program that registers a requested diagnostic twice, so each driver has a single
!! test, which initializes the module once.  The test puts a state with known fields in the arrays that the module
!! reads, runs the diagnostics once with averaging enabled, shuts down the diagnostic manager (which writes the
!! output file) and reads each diagnostic back from the file with the netCDF library.  Every diagnostic is compared
!! with a value that is found here directly from the formulas that define it, in MKS units, so that the diagnostics
!! are checked with the unit conversions with which they are written, and this suite can be run with rescaled units.
!!
!! The fields are polynomials of the grid indices, so that errors in the indexing of the staggered grids are seen.
!! They are functions of the absolute indices i, j and k, so that the values in the halos are known too.
module MOM_diagnostics_diags_tests

use MOM_diag_mediator, only : enable_averaging, disable_averaging, diag_mediator_end, register_cell_measure
use MOM_diag_mediator, only : diag_grid_storage
use MOM_diagnostics, only : diagnostics_CS, MOM_diagnostics_init, MOM_diagnostics_end, calculate_diagnostic_fields
use MOM_diagnostics, only : register_surface_diags, post_surface_dyn_diags, post_surface_thermo_diags
use MOM_diagnostics, only : register_transport_diags, post_transport_diagnostics, write_static_fields
use MOM_diagnostics, only : surface_diag_IDs, transport_diag_IDs
use MOM_diag_mediator_tests, only : read_var, check_var, post_secs
use MOM_EOS, only : EOS_type, EOS_init, calculate_density, calculate_density_derivs
use MOM_grid, only : ocean_grid_type
use MOM_temperature_convert, only : poTemp_to_consTemp, consTemp_to_poTemp
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, check_real_array, fail
use MOM_time_manager, only : set_time
use MOM_tracer_registry, only : tracer_registry_type, tracer_registry_init
use MOM_unit_scaling, only : unit_scale_type
use MOM_variables, only : thermo_var_ptrs, ocean_internal_state, accel_diag_ptrs, cont_diag_ptrs, surface
use MOM_verticalGrid, only : verticalGrid_type
use MOM_wave_speed, only : wave_speed, wave_speed_init, wave_speed_CS
use netcdf, only : nf90_open, nf90_close, nf90_noerr, nf90_nowrite
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, collect_teos_tests, collect_accurate_tests

real, parameter :: missing = 1.0e20 !< The missing value in the diagnostic files [a]
real, parameter :: dt_s = 600.0     !< The time step of the diagnosed tendencies [s]
real, parameter :: Rho0_m = 1035.0  !< The Boussinesq reference density, which is the default [kg m-3]
real, parameter :: Cp_m = 3992.0    !< The heat capacity of sea water [J kg-1 degC-1]

contains

!> Collect the test of the diagnostics
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("diagnostics of the Boussinesq state", test_diags_bous) ]
end subroutine collect_tests

!> Collect the test of the diagnostics of a non-Boussinesq model with the TEOS10 equation of state, in which the
!! temperature and salinity of the model are the conservative temperature and the absolute salinity
subroutine collect_teos_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("diagnostics of the non-Boussinesq TEOS10 state", test_teos) ]
end subroutine collect_teos_tests

!> Collect the test of the diagnostics of a non-Boussinesq model with a linear equation of state, in which
!! the thicknesses of the layers are found with the careful integrals
subroutine collect_accurate_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("diagnostics of the non-Boussinesq state with accurate thicknesses", test_accurate) ]
end subroutine collect_accurate_tests

!> Run the diagnostics of the non-Boussinesq state with the TEOS10 equation of state
subroutine test_teos(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call test_nonbous(error, .true.)
end subroutine test_teos

!> Run the diagnostics of the non-Boussinesq state with the careful integrals for the layer thicknesses
subroutine test_accurate(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call test_nonbous(error, .false.)
end subroutine test_accurate

! ---- The fields that are diagnosed, as functions of the indices, in MKS units ----

!> The zonal velocity at the u-point to the west of cell i, in layer k [m s-1]
real function f_u(I, j, k)
  integer, intent(in) :: I !< The zonal index of the u-point
  integer, intent(in) :: j !< The meridional index
  integer, intent(in) :: k !< The layer
  f_u = 0.1*real(k) + 0.02*real(I) + 0.01*real(j)
end function f_u

!> The meridional velocity at the v-point to the south of cell j, in layer k [m s-1]
real function f_v(i, J, k)
  integer, intent(in) :: i !< The zonal index
  integer, intent(in) :: J !< The meridional index of the v-point
  integer, intent(in) :: k !< The layer
  f_v = -0.05*real(k) + 0.03*real(i) - 0.02*real(J)
end function f_v

!> The thickness of the layers of a column, which is the same for all of its layers [m]
real function f_h(i, j)
  integer, intent(in) :: i !< The zonal index
  integer, intent(in) :: j !< The meridional index
  f_h = 16.0 + 0.5*real(i) + 0.25*real(j)
end function f_h

!> The temperature of a layer, which does not vary horizontally [degC]
real function f_T(k)
  integer, intent(in) :: k !< The layer
  f_T = 28.0 - 3.0*real(k)
end function f_T

!> The salinity of a layer [ppt]
real function f_S(i, j, k)
  integer, intent(in) :: i !< The zonal index
  integer, intent(in) :: j !< The meridional index
  integer, intent(in) :: k !< The layer
  f_S = 34.0 + 0.1*real(i) - 0.05*real(j) + 0.2*real(k)
end function f_S

!> The density of the linear equation of state used by the tests [kg m-3]
real function f_rho(T, S)
  real, intent(in) :: T !< The temperature [degC]
  real, intent(in) :: S !< The salinity [ppt]
  f_rho = 1000.0 - 0.2*T + 0.8*S
end function f_rho

!> The zonal thickness transport through the face to the west of cell i [m3 s-1]
real function f_uh(I, j, k)
  integer, intent(in) :: I !< The zonal index of the u-point
  integer, intent(in) :: j !< The meridional index
  integer, intent(in) :: k !< The layer
  f_uh = 1.0e4*(real(k) + 0.1*real(I) - 0.2*real(j) + 1.0)
end function f_uh

!> The meridional thickness transport through the face to the south of cell j [m3 s-1]
real function f_vh(i, J, k)
  integer, intent(in) :: i !< The zonal index
  integer, intent(in) :: J !< The meridional index of the v-point
  integer, intent(in) :: k !< The layer
  f_vh = -7.0e3*(real(k) + 0.2*real(i) + 0.1*real(J) + 1.0)
end function f_vh

!> A zonal acceleration for the term m of the momentum budget [m s-2]
real function f_au(I, j, k, m)
  integer, intent(in) :: I !< The zonal index of the u-point
  integer, intent(in) :: j !< The meridional index
  integer, intent(in) :: k !< The layer
  integer, intent(in) :: m !< The term of the budget, which scales the acceleration
  f_au = 1.0e-6*real(m)*(real(k) + 0.1*real(I) + 0.05*real(j))
end function f_au

!> A meridional acceleration for the term m of the momentum budget [m s-2]
real function f_av(i, J, k, m)
  integer, intent(in) :: i !< The zonal index
  integer, intent(in) :: J !< The meridional index of the v-point
  integer, intent(in) :: k !< The layer
  integer, intent(in) :: m !< The term of the budget, which scales the acceleration
  f_av = -1.5e-6*real(m)*(real(k) + 0.1*real(i) + 0.05*real(J))
end function f_av

!> The diapycnal velocity at the interface above layer k [m s-1]
real function f_wd(i, j, K)
  integer, intent(in) :: i !< The zonal index
  integer, intent(in) :: j !< The meridional index
  integer, intent(in) :: K !< The interface
  f_wd = 1.0e-6*(real(K) + 0.1*real(i) - 0.05*real(j))
end function f_wd

!> The tendency of the thickness of a layer [m s-1]
real function f_dh(i, j, k)
  integer, intent(in) :: i !< The zonal index
  integer, intent(in) :: j !< The meridional index
  integer, intent(in) :: k !< The layer
  f_dh = 1.0e-4*(1.0 + 0.1*real(k) + 0.02*real(i) - 0.01*real(j))
end function f_dh

!> Make the 3-d expected values of a diagnostic, which have the missing value where the mask of the grid is zero,
!! and check them against the values in the output file.
subroutine chk3(error, ncid, name, w, mask)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  integer,          intent(in) :: ncid    !< The netCDF file
  character(len=*), intent(in) :: name    !< The name of the diagnostic
  real,             intent(in) :: w(:,:,:) !< The expected values over the compute domain [a]
  real,             intent(in) :: mask(:,:) !< The mask of the grid for the diagnostic [nondim]
  real, allocatable :: e(:,:,:) ! The expected values with the missing value where masked [a]
  integer :: k

  allocate(e, source=w)
  do k=1,size(w,3) ; where (mask == 0.0) e(:,:,k) = missing ; enddo
  call check_var(error, ncid, name, e)
end subroutine chk3

!> Make the 2-d expected values of a diagnostic, which have the missing value where the mask of the grid is zero,
!! and check them against the values in the output file.
subroutine chk2(error, ncid, name, w, mask)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  integer,          intent(in) :: ncid    !< The netCDF file
  character(len=*), intent(in) :: name    !< The name of the diagnostic
  real,             intent(in) :: w(:,:)  !< The expected values over the compute domain [a]
  real,             intent(in) :: mask(:,:) !< The mask of the grid for the diagnostic [nondim]
  real, allocatable :: e(:,:,:) ! The expected values with the missing value where masked [a]

  allocate(e(size(w,1), size(w,2), 1))
  e(:,:,1) = w(:,:)
  where (mask == 0.0) e(:,:,1) = missing
  call check_var(error, ncid, name, e)
end subroutine chk2

!> Check a scalar or a profile in the output file
subroutine chk1(error, ncid, name, w)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  integer,          intent(in) :: ncid    !< The netCDF file
  character(len=*), intent(in) :: name    !< The name of the diagnostic
  real,             intent(in) :: w(:)    !< The expected values [a]

  call check_var(error, ncid, name, reshape(w, [1, 1, size(w)]))
end subroutine chk1

!> The kinetic energy budget term for the accelerations au and av, which is half of the sum of the transport times
!! the acceleration times the width of the face at the four faces of a cell, divided by the area of the cell, in MKS
!! units.  The width of a face is dxCu for a zonal face and dyCv for a meridional face.
subroutine ke_flux(G, US, nz, uh, vh, au, av, w)
  type(ocean_grid_type), intent(in) :: G  !< The grid
  type(unit_scale_type), intent(in) :: US !< The unit scaling
  integer,               intent(in) :: nz !< The number of layers
  real, intent(in)  :: uh(G%IsdB:G%IedB,G%jsd:G%jed,nz) !< Zonal transports [m3 s-1]
  real, intent(in)  :: vh(G%isd:G%ied,G%JsdB:G%JedB,nz) !< Meridional transports [m3 s-1]
  real, intent(in)  :: au(G%IsdB:G%IedB,G%jsd:G%jed,nz) !< Zonal accelerations [m s-2]
  real, intent(in)  :: av(G%isd:G%ied,G%JsdB:G%JedB,nz) !< Meridional accelerations [m s-2]
  real, intent(out) :: w(G%isc:G%iec,G%jsc:G%jec,nz) !< The budget term [m3 s-3]
  integer :: i, j, k
  real :: dx0, dx1, dy0, dy1 ! The widths of the faces [m]

  do k=1,nz ; do j=G%jsc,G%jec ; do i=G%isc,G%iec
    dx0 = G%dxCu(i-1,j)*US%L_to_m ; dx1 = G%dxCu(i,j)*US%L_to_m
    dy0 = G%dyCv(i,j-1)*US%L_to_m ; dy1 = G%dyCv(i,j)*US%L_to_m
    w(i,j,k) = 0.5 * (G%IareaT(i,j)/US%L_to_m**2) * ( &
        ((uh(i,j,k)*dx1*au(i,j,k)) + (uh(i-1,j,k)*dx0*au(i-1,j,k))) + &
        ((vh(i,j,k)*dy1*av(i,j,k)) + (vh(i,j-1,k)*dy0*av(i,j-1,k))) )
  enddo ; enddo ; enddo
end subroutine ke_flux

!> The term of the kinetic energy budget for the advection of the kinetic energy of a layer by the transports,
!! minus the kinetic energy times the divergence of the transports per unit area, in MKS units.
subroutine ke_conv(G, US, nz, uh, vh, ke, w)
  type(ocean_grid_type), intent(in) :: G  !< The grid
  type(unit_scale_type), intent(in) :: US !< The unit scaling
  integer,               intent(in) :: nz !< The number of layers
  real, intent(in)    :: uh(G%IsdB:G%IedB,G%jsd:G%jed,nz) !< Zonal transports [m3 s-1]
  real, intent(in)    :: vh(G%isd:G%ied,G%JsdB:G%JedB,nz) !< Meridional transports [m3 s-1]
  real, intent(in)    :: ke(G%isc:G%iec,G%jsc:G%jec,nz) !< The kinetic energy of the layers [m2 s-2]
  real, intent(inout) :: w(G%isc:G%iec,G%jsc:G%jec,nz) !< The budget term, to which the term is added [m3 s-3]
  integer :: i, j, k

  do k=1,nz ; do j=G%jsc,G%jec ; do i=G%isc,G%iec
    w(i,j,k) = w(i,j,k) - ke(i,j,k) * (G%IareaT(i,j)/US%L_to_m**2) * &
        ((uh(i,j,k) - uh(i-1,j,k)) + (vh(i,j,k) - vh(i,j-1,k)))
  enddo ; enddo ; enddo
end subroutine ke_conv

!> Split an amount that is in a layer with the density r between the two target layers of a list whose target
!! densities bracket r, using linear weights, and add the parts to the amounts in the target layers.
subroutine split_to_rlay(Rl, r, amount, parts)
  real, intent(in)    :: Rl(:)    !< The increasing target densities of the layers [kg m-3]
  real, intent(in)    :: r        !< The density, which is within the list [kg m-3]
  real, intent(in)    :: amount   !< The amount to divide between the layers [a]
  real, intent(inout) :: parts(:) !< The amounts in each target layer [a]
  integer :: m
  real :: wt ! The weight of the denser target layer [nondim]

  m = 1
  do while ((m < size(Rl)-1) .and. (r >= Rl(m+1))) ; m = m + 1 ; enddo
  wt = (Rl(m+1) - r) / (Rl(m+1) - Rl(m))
  parts(m) = parts(m) + amount*wt
  parts(m+1) = parts(m+1) + amount*(1.0 - wt)
end subroutine split_to_rlay

!> Run the diagnostics of a Boussinesq model with a state whose fields are known, and compare each diagnostic
!! with its definition.
!!
!! The model has layers that are 16 to 20 m thick (with the same thickness in every layer of a column), a linear
!! equation of state, and a temperature that decreases by 3 degC per layer in a way that places the 17 and 20 degC
!! isotherms inside layers.  The thicknesses and velocities of the previous time are chosen so that the diagnosed
!! tendencies are known.  The checks are of these kinds:
!!   - column integrals, such as the column mass, are compared with hand sums over the layers;
!!   - the kinetic energy of a layer is compared with the average of the squared velocities of its four faces;
!!   - each term of the kinetic energy budget is compared with the transport times the acceleration times the width
!!     of the face, summed over the four faces of the cell and divided by its area;
!!   - the diagnosed time derivatives are compared with the change over the time step;
!!   - the wave speeds are compared with the speeds that the wave speed solver returns for the same column;
!!   - the surface, transport and static diagnostics are compared with their definitions.
subroutine test_diags_bous(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(diagnostics_CS) :: CS
  type(ocean_internal_state) :: MIS
  type(accel_diag_ptrs) :: ADp
  type(cont_diag_ptrs) :: CDp
  type(thermo_var_ptrs) :: tv
  type(EOS_type), target :: EOS
  type(diag_grid_storage) :: pre_sync, pre_dyn
  type(surface_diag_IDs) :: sfc_ids
  type(transport_diag_IDs) :: trn_ids
  type(surface) :: sfc_state
  type(tracer_registry_type), pointer :: Reg => NULL()
  type(wave_speed_CS) :: wsCS
  real, dimension(:,:), pointer :: p_surf => NULL() ! The pressure at the surface of the ocean [R L2 T-2 ~> Pa]
  real, allocatable, target :: u(:,:,:), v(:,:,:), h(:,:,:), uh(:,:,:), vh(:,:,:) ! State [various]
  real, allocatable, target :: u0(:,:,:), v0(:,:,:), h0(:,:,:) ! The state at the previous time [various]
  real, allocatable, target :: T3(:,:,:), S3(:,:,:), psurf(:,:) ! Temperature, salinity, surface pressure
  real, allocatable, target :: ub(:,:,:), vb(:,:,:) ! Barotropic accelerations [L T-2 ~> m s-2]
  real, allocatable, target :: CAu(:,:,:), CAv(:,:,:), PFu(:,:,:), PFv(:,:,:), dfu(:,:,:), dfv(:,:,:) ! Accels
  real, allocatable :: uM(:,:,:), vM(:,:,:), hM(:,:,:), uhM(:,:,:), vhM(:,:,:), TM(:,:,:), SM(:,:,:) ! MKS state
  real, allocatable :: auM(:,:,:,:), avM(:,:,:,:) ! The MKS accelerations of each term of the budget [m s-2]
  real, allocatable :: ke(:,:,:), w(:,:,:), w2(:,:,:), w3(:,:,:), wi(:,:,:) ! Expected values [various]
  real :: prof(5), prof2(5) ! Expected profiles of the layer averages [various]
  real, allocatable :: e2(:,:), e2b(:,:), rcv(:,:,:), dudtM(:,:,:), dvdtM(:,:,:), dhdtM(:,:,:) ! Expected values
  real, allocatable :: ssh(:,:), ssh_ibc(:,:) ! The surface height without and with the inverse barometer [m]
  real, allocatable :: uhtr(:,:,:), vhtr(:,:,:) ! Accumulated transports [H L2 ~> m3]
  real, allocatable :: cg_ref(:,:), p_ref(:,:,:), cgE_ref(:,:) ! Wave speeds
  real, allocatable :: ones(:,:) ! A mask of ones for the fields that are not masked [nondim]
  real, allocatable :: bathy0(:,:) ! The bathymetry of the shared grid, restored at the end [Z ~> m]
  real, allocatable :: cosr(:,:), sinr(:,:) ! The rotation of the shared grid, restored at the end [nondim]
  real :: Rlay0(5), gp0(6) ! The layer densities and reduced gravities of the vertical grid, restored at the end
  integer :: nkr0 ! The number of layers with variable density of the vertical grid, restored at the end
  real :: Rl(5) ! The target densities of the layers [kg m-3]
  real :: m_to_H, H_to_m, m_s_to_LT, r_acc, s_to_T, T_to_s ! Unit conversion factors
  real :: dt ! The time step [T ~> s]
  real :: ra, rb, rho_s, ptop, dz, f2h, bet, cgv, area ! Scalars
  real :: sA ! A sum [various]
  integer :: i, j, k, m, is, ie, js, je, isB, ieB, jsB, jeB, nz, ncid, ierr

  call test_fixture_init(fx, "diagnostics_diags", [character(len=60) :: 'TIDES = True', &
        'EQN_OF_STATE = "LINEAR"', 'RHO_T0_S0 = 1000.', 'DRHO_DT = -0.2', 'DRHO_DS = 0.8'])
  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec ; nz = fx%GV%ke
  isB = fx%G%IscB ; ieB = fx%G%IecB ; jsB = fx%G%JscB ; jeB = fx%G%JecB
  m_to_H = fx%GV%m_to_H ; H_to_m = fx%GV%H_to_m ; m_s_to_LT = fx%US%m_s_to_L_T
  s_to_T = fx%US%s_to_T ; T_to_s = fx%US%T_to_s ; r_acc = 1.0 / fx%US%L_T2_to_m_s2
  dt = dt_s * s_to_T
  call check(error, nz, 5, more="the shared grid has the 5 layers that the test expects")
  call check(error, fx%GV%Boussinesq, .true., more="the grid is Boussinesq")
  call check(error, abs(fx%GV%Rho0*fx%US%R_to_kg_m3 - Rho0_m) < 1.0e-9, .true., &
             more="the Boussinesq reference density is the default")

  ! The state of the shared grid that the test changes, which is put back at the end.
  allocate(bathy0, source=fx%G%bathyT) ; allocate(cosr, source=fx%G%cos_rot) ; allocate(sinr, source=fx%G%sin_rot)
  Rlay0(:) = fx%GV%Rlay(:) ; gp0(:) = fx%GV%g_prime(:) ; nkr0 = fx%GV%nk_rho_varies
  fx%G%bathyT(:,:) = 1000.0 * fx%US%m_to_Z
  Rl = [1021.0, 1022.5, 1024.0, 1025.5, 1027.0]
  fx%GV%Rlay(:) = Rl(:) * fx%US%kg_m3_to_R
  fx%GV%nk_rho_varies = 4

  ! ---- The state in the units of the model and in MKS units ----
  allocate(u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,nz), source=0.0) ; allocate(uh, u0, uhM, uM, mold=u)
  allocate(v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,nz), source=0.0) ; allocate(vh, v0, vhM, vM, mold=v)
  allocate(h(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,nz), source=0.0) ; allocate(h0, T3, S3, hM, TM, SM, mold=h)
  allocate(dudtM, mold=u) ; allocate(dvdtM, mold=v) ; allocate(dhdtM, mold=h)
  allocate(auM(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,nz,14), source=0.0)
  allocate(avM(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,nz,14), source=0.0)
  do k=1,nz
    do j=fx%G%jsd,fx%G%jed ; do i=fx%G%IsdB,fx%G%IedB
      uM(i,j,k) = f_u(i,j,k) ; uhM(i,j,k) = f_uh(i,j,k) ; dudtM(i,j,k) = f_au(i,j,k,2)
      do m=1,14 ; auM(i,j,k,m) = f_au(i,j,k,m) ; enddo
      ! As in the model, the gradient of the kinetic energy is zero at the faces that are closed
      if (fx%G%mask2dCu(i,j) == 0.0) auM(i,j,k,11) = 0.0
    enddo ; enddo
    do j=fx%G%JsdB,fx%G%JedB ; do i=fx%G%isd,fx%G%ied
      vM(i,j,k) = f_v(i,j,k) ; vhM(i,j,k) = f_vh(i,j,k) ; dvdtM(i,j,k) = f_av(i,j,k,3)
      do m=1,14 ; avM(i,j,k,m) = f_av(i,j,k,m) ; enddo
      if (fx%G%mask2dCv(i,j) == 0.0) avM(i,j,k,11) = 0.0
    enddo ; enddo
    do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
      hM(i,j,k) = f_h(i,j) ; TM(i,j,k) = f_T(k) ; SM(i,j,k) = f_S(i,j,k) ; dhdtM(i,j,k) = f_dh(i,j,k)
    enddo ; enddo
  enddo
  u(:,:,:) = uM(:,:,:)*m_s_to_LT ; v(:,:,:) = vM(:,:,:)*m_s_to_LT ; h(:,:,:) = hM(:,:,:)*m_to_H
  uh(:,:,:) = uhM(:,:,:) * (m_to_H * fx%US%m_to_L**2 / s_to_T)
  vh(:,:,:) = vhM(:,:,:) * (m_to_H * fx%US%m_to_L**2 / s_to_T)
  ! The state at the previous time, from which the diagnosed tendencies of the velocities and thicknesses come
  u0(:,:,:) = u(:,:,:) - (dudtM(:,:,:)*r_acc)*dt ; v0(:,:,:) = v(:,:,:) - (dvdtM(:,:,:)*r_acc)*dt
  h0(:,:,:) = h(:,:,:) - (dhdtM(:,:,:)*(m_to_H/s_to_T))*dt
  T3(:,:,:) = TM(:,:,:)*fx%US%degC_to_C ; S3(:,:,:) = SM(:,:,:)*fx%US%ppt_to_S

  call EOS_init(fx%PF, EOS, fx%US)
  tv%eqn_of_state => EOS ; tv%T => T3 ; tv%S => S3
  tv%C_p = Cp_m * fx%US%J_kg_to_Q * fx%US%C_to_degC
  allocate(tv%frazil(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=0.0)
  allocate(tv%salt_deficit, tv%TempxPmE, tv%internal_heat, mold=tv%frazil)
  allocate(psurf(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed))
  do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied ; psurf(i,j) = 1.0e4*(1.0 + 0.1*real(i)) ; enddo ; enddo
  psurf(:,:) = psurf(:,:) * fx%US%Pa_to_RL2_T2
  p_surf => psurf

  ! ---- Initialize the module, with the state before the tendencies, so that the tendencies are diagnosed ----
  MIS%u => u0 ; MIS%v => v0 ; MIS%h => h0
  call register_cell_measure(fx%G, fx%diag, fx%Time)
  allocate(CAu, PFu, dfu, ub, mold=u) ; allocate(CAv, PFv, dfv, vb, mold=v)
  ADp%CAu => CAu ; ADp%CAv => CAv ; ADp%PFu => PFu ; ADp%PFv => PFv ; ADp%diffu => dfu ; ADp%diffv => dfv
  ADp%u_accel_bt => ub ; ADp%v_accel_bt => vb
  call MOM_diagnostics_init(MIS, ADp, CDp, fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS, tv)
  call register_surface_diags(fx%Time, fx%G, fx%US, sfc_ids, fx%diag, tv)
  call register_transport_diags(fx%Time, fx%G, fx%GV, fx%US, trn_ids, fx%diag)
  call write_static_fields(fx%G, fx%GV, fx%US, tv, fx%diag)
  ! The module only follows the fields in MIS from now on, so they are now set to the state at the new time.
  u0(:,:,:) = u(:,:,:) ; v0(:,:,:) = v(:,:,:) ; h0(:,:,:) = h(:,:,:)
  call check(error, associated(ADp%gradKEu) .and. associated(ADp%du_dt_visc) .and. associated(ADp%du_dt_dia) .and. &
             associated(ADp%bt_pgf_u) .and. associated(ADp%bt_cor_u) .and. associated(ADp%bt_lwd_u) .and. &
             associated(ADp%sal_u) .and. associated(ADp%tides_u) .and. associated(ADp%diag_hu) .and. &
             associated(ADp%diag_hfrac_u) .and. associated(CDp%uhGM) .and. associated(CDp%diapyc_vel), .true., &
             more="the arrays that the requested diagnostics need are allocated")
  ! Fill the accelerations and other arrays that the diagnostics use, in the units of the model.
  CAu(:,:,:) = auM(:,:,:,2)*r_acc ; CAv(:,:,:) = avM(:,:,:,2)*r_acc
  PFu(:,:,:) = auM(:,:,:,1)*r_acc ; PFv(:,:,:) = avM(:,:,:,1)*r_acc
  dfu(:,:,:) = auM(:,:,:,3)*r_acc ; dfv(:,:,:) = avM(:,:,:,3)*r_acc
  ub(:,:,:) = auM(:,:,:,4)*r_acc ; vb(:,:,:) = avM(:,:,:,4)*r_acc
  ADp%du_dt_visc(:,:,:) = auM(:,:,:,5)*r_acc ; ADp%dv_dt_visc(:,:,:) = avM(:,:,:,5)*r_acc
  ADp%du_dt_visc_gl90(:,:,:) = auM(:,:,:,6)*r_acc ; ADp%dv_dt_visc_gl90(:,:,:) = avM(:,:,:,6)*r_acc
  ADp%du_dt_str(:,:,:) = auM(:,:,:,7)*r_acc ; ADp%dv_dt_str(:,:,:) = avM(:,:,:,7)*r_acc
  ADp%du_dt_dia(:,:,:) = auM(:,:,:,8)*r_acc ; ADp%dv_dt_dia(:,:,:) = avM(:,:,:,8)*r_acc
  ADp%sal_u(:,:,:) = auM(:,:,:,9)*r_acc ; ADp%sal_v(:,:,:) = avM(:,:,:,9)*r_acc
  ADp%tides_u(:,:,:) = auM(:,:,:,10)*r_acc ; ADp%tides_v(:,:,:) = avM(:,:,:,10)*r_acc
  ADp%gradKEu(:,:,:) = auM(:,:,:,11)*r_acc ; ADp%gradKEv(:,:,:) = avM(:,:,:,11)*r_acc
  ADp%bt_pgf_u(:,:,:) = auM(:,:,:,12)*r_acc ; ADp%bt_pgf_v(:,:,:) = avM(:,:,:,12)*r_acc
  ADp%bt_cor_u(:,:) = auM(:,:,1,13)*r_acc ; ADp%bt_cor_v(:,:) = avM(:,:,1,13)*r_acc
  ADp%bt_lwd_u(:,:) = auM(:,:,1,14)*r_acc ; ADp%bt_lwd_v(:,:) = avM(:,:,1,14)*r_acc
  do k=1,nz+1 ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    CDp%diapyc_vel(i,j,k) = f_wd(i,j,k) * (m_to_H/s_to_T)
  enddo ; enddo ; enddo
  CDp%uhGM(:,:,:) = 0.1*uh(:,:,:) ; CDp%vhGM(:,:,:) = -0.2*vh(:,:,:)
  ADp%diag_hu(:,:,:) = 100.0*m_to_H ; ADp%diag_hv(:,:,:) = 50.0*m_to_H
  ADp%diag_hfrac_u(:,:,:) = 0.2 ; ADp%diag_hfrac_v(:,:,:) = 0.3
  allocate(pre_sync%h_state(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,nz)) ; pre_sync%h_state(:,:,:) = 0.9*h(:,:,:)
  allocate(pre_dyn%h_state(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,nz)) ; pre_dyn%h_state(:,:,:) = 0.8*h(:,:,:)
  call tracer_registry_init(fx%PF, Reg)

  ! The surface state
  allocate(sfc_state%SST(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=0.0) ; allocate(sfc_state%SSS, mold=sfc_state%SST)
  allocate(sfc_state%u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed), source=0.0)
  allocate(sfc_state%v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB), source=0.0)
  sfc_state%SST(:,:) = TM(:,:,1)*fx%US%degC_to_C ; sfc_state%SSS(:,:) = SM(:,:,1)*fx%US%ppt_to_S
  sfc_state%u(:,:) = u(:,:,1) ; sfc_state%v(:,:) = v(:,:,1)
  ! The surface height is a smooth function of the indices, and the one with the inverse barometer adjustment
  ! has a different dependence, so that the zero area mean of the dynamic sea level is tested.
  allocate(ssh(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), ssh_ibc(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed))
  do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    ssh(i,j) = 0.3 + 0.02*real(i) - 0.01*real(j) ; ssh_ibc(i,j) = 0.25 + 0.015*real(i) + 0.01*real(i*j)
  enddo ; enddo
  allocate(uhtr, mold=uh) ; allocate(vhtr, mold=vh)
  uhtr(:,:,:) = (uhM(:,:,:)*1200.0) * (m_to_H * fx%US%m_to_L**2)
  vhtr(:,:,:) = (vhM(:,:,:)*1200.0) * (m_to_H * fx%US%m_to_L**2)
  fx%G%cos_rot(:,:) = 0.8 ; fx%G%sin_rot(:,:) = 0.6
  tv%frazil(:,:) = 2.0e5 * fx%US%J_kg_to_Q * fx%US%kg_m3_to_R * fx%US%m_to_Z
  tv%salt_deficit(:,:) = 3.0e-3 * fx%US%ppt_to_S * fx%US%kg_m3_to_R * fx%US%m_to_Z
  tv%TempxPmE(:,:) = 4.0e-3 * fx%US%degC_to_C * fx%US%kg_m3_to_R * fx%US%m_to_Z
  tv%internal_heat(:,:) = 5.0e-3 * fx%US%degC_to_C * fx%US%kg_m3_to_R * fx%US%m_to_Z

  ! ---- Run the diagnostics once, with averaging enabled, at the time of the output ----
  call enable_averaging(fx%US%s_to_T*86400.0, set_time(post_secs), fx%diag)
  call calculate_diagnostic_fields(u, v, h, uh, vh, tv, ADp, CDp, p_surf, dt, pre_sync, fx%G, fx%GV, fx%US, CS)
  call post_surface_dyn_diags(sfc_ids, fx%G, fx%diag, sfc_state, ssh*fx%US%m_to_Z)
  call post_surface_thermo_diags(sfc_ids, fx%G, fx%GV, fx%US, fx%diag, 1200.0*s_to_T, sfc_state, tv, &
                                 ssh*fx%US%m_to_Z, ssh_ibc*fx%US%m_to_Z)
  call post_transport_diagnostics(fx%G, fx%GV, fx%US, uhtr, vhtr, h, trn_ids, pre_dyn, &
                                  fx%diag, 1200.0*s_to_T, Reg)
  call disable_averaging(fx%diag)

  ! The expected wave speeds come from the wave speed solver, called as the diagnostics call it
  call wave_speed_init(wsCS, fx%GV, remap_answer_date=99991231, better_speed_est=.true., min_speed=0.0, &
                       wave_speed_tol=0.001, om4_remap_via_sub_cells=.true.)
  allocate(cg_ref(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=0.0) ; allocate(cgE_ref, mold=cg_ref)
  allocate(p_ref, mold=h) ; p_ref(:,:,:) = 0.0
  call wave_speed(h, tv, fx%G, fx%GV, fx%US, cg_ref, wsCS)
  call wave_speed(h, tv, fx%G, fx%GV, fx%US, cgE_ref, wsCS, use_ebt_mode=.true., mono_N2_column_fraction=0.0, &
                  mono_N2_depth=-1.0*m_to_H, modal_structure=p_ref)

  ! Close the diagnostics, which writes the output, and read it back.
  call diag_mediator_end(set_time(post_secs), fx%diag, end_diag_manager=.true.)
  ierr = nf90_open("unit_test_diags.nc", nf90_nowrite, ncid)
  call check(error, ierr == nf90_noerr, more="the diagnostic file can be opened")
  if (ierr /= nf90_noerr) then
    call restore_grid()
    call test_fixture_end(fx)
    return
  endif

  allocate(w(is:ie,js:je,nz), w2(is:ie,js:je,nz), w3(is:ie,js:je,nz), ke(is:ie,js:je,nz))
  allocate(wi(is:ie,js:je,nz+1)) ; allocate(e2(is:ie,js:je), e2b(is:ie,js:je))
  area = fx%G%areaT(is,js) * fx%US%L_to_m**2

  ! ---- Velocities, thicknesses and the interface heights ----
  call chk3(error, ncid, "u", uM(isB:ieB,js:je,:), fx%G%mask2dCu(isB:ieB,js:je))
  call chk3(error, ncid, "v", vM(is:ie,jsB:jeB,:), fx%G%mask2dCv(is:ie,jsB:jeB))
  call chk3(error, ncid, "usq", uM(isB:ieB,js:je,:)**2, fx%G%mask2dCu(isB:ieB,js:je))
  call chk3(error, ncid, "vsq", vM(is:ie,jsB:jeB,:)**2, fx%G%mask2dCv(is:ie,jsB:jeB))
  do k=1,nz ; do j=js,je ; do i=is,ie
    w(i,j,k) = (0.5*(uM(i-1,j,k) + uM(i,j,k))) * (0.5*(vM(i,j-1,k) + vM(i,j,k)))
  enddo ; enddo ; enddo
  call chk3(error, ncid, "uv", w, fx%G%mask2dT(is:ie,js:je))
  call chk3(error, ncid, "h", hM(is:ie,js:je,:), fx%G%mask2dT(is:ie,js:je))
  call chk3(error, ncid, "thkcello", hM(is:ie,js:je,:), fx%G%mask2dT(is:ie,js:je))
  call chk3(error, ncid, "masscello", Rho0_m*hM(is:ie,js:je,:), fx%G%mask2dT(is:ie,js:je))
  do k=1,nz ; do j=js,je ; do i=is,ie ; w(i,j,k) = hM(i,j,k)*area ; enddo ; enddo ; enddo
  call chk3(error, ncid, "volcello", w, fx%G%mask2dT(is:ie,js:je))
  call chk3(error, ncid, "h_pre_sync", 0.9*hM(is:ie,js:je,:), fx%G%mask2dT(is:ie,js:je))
  ! Interface heights: the bottom is at the depth of the ocean, and each layer adds its thickness above it.
  do j=js,je ; do i=is,ie
    wi(i,j,nz+1) = -1000.0
    do k=nz,1,-1 ; wi(i,j,k) = wi(i,j,k+1) + hM(i,j,k) ; enddo
  enddo ; enddo
  call chk3(error, ncid, "e", wi, fx%G%mask2dT(is:ie,js:je))
  call chk3(error, ncid, "e_D", wi + 1000.0, fx%G%mask2dT(is:ie,js:je))
  call chk1(error, ncid, "masso", [Rho0_m * sum(hM(is:ie,js:je,:)) * area])

  ! ---- Temperature and salinity ----
  call chk2(error, ncid, "tob", TM(is:ie,js:je,nz), fx%G%mask2dT(is:ie,js:je))
  call chk2(error, ncid, "sob", SM(is:ie,js:je,nz), fx%G%mask2dT(is:ie,js:je))
  call chk3(error, ncid, "tosq", TM(is:ie,js:je,:)**2, fx%G%mask2dT(is:ie,js:je))
  call chk3(error, ncid, "sosq", SM(is:ie,js:je,:)**2, fx%G%mask2dT(is:ie,js:je))
  ! The layer means are weighted by the volume of the layer in each column, and the volume mean by that of the ocean.
  do k=1,nz
    prof(k) = sum(TM(is:ie,js:je,k)*hM(is:ie,js:je,k)) / sum(hM(is:ie,js:je,k))
    prof2(k) = sum(SM(is:ie,js:je,k)*hM(is:ie,js:je,k)) / sum(hM(is:ie,js:je,k))
  enddo
  call chk1(error, ncid, "temp_layer_ave", prof)
  call chk1(error, ncid, "salt_layer_ave", prof2)
  call chk1(error, ncid, "thetaoga", [sum(TM(is:ie,js:je,:)*hM(is:ie,js:je,:)) / sum(hM(is:ie,js:je,:))])
  call chk1(error, ncid, "soga", [sum(SM(is:ie,js:je,:)*hM(is:ie,js:je,:)) / sum(hM(is:ie,js:je,:))])
  call chk1(error, ncid, "sst_global", [sum(TM(is:ie,js:je,1)) / real(size(TM(is:ie,js:je,1)))])
  call chk1(error, ncid, "sss_global", [sum(SM(is:ie,js:je,1)) / real(size(SM(is:ie,js:je,1)))])
  ! Column integrals of the density times the tracers (the reference density in a Boussinesq model)
  do j=js,je ; do i=is,ie
    e2(i,j) = 0.0 ; e2b(i,j) = 0.0
    do k=1,nz
      e2(i,j) = e2(i,j) + Rho0_m*hM(i,j,k)*TM(i,j,k) ; e2b(i,j) = e2b(i,j) + Rho0_m*hM(i,j,k)*SM(i,j,k)
    enddo
  enddo ; enddo
  call chk2(error, ncid, "temp_int", e2(is:ie,js:je), fx%G%mask2dT(is:ie,js:je))
  call chk2(error, ncid, "salt_int", e2b(is:ie,js:je), fx%G%mask2dT(is:ie,js:je))
  ! The salt mass content of each layer, for practical salinity, and with the conversion to absolute salinity
  call chk3(error, ncid, "scint", Rho0_m*hM(is:ie,js:je,:)*SM(is:ie,js:je,:), fx%G%mask2dT(is:ie,js:je))
  call chk3(error, ncid, "absscint", (35.16504/35.0)*Rho0_m*hM(is:ie,js:je,:)*SM(is:ie,js:je,:), &
            fx%G%mask2dT(is:ie,js:je))
  call chk3(error, ncid, "pfscint", (35.16504/35.0)*Rho0_m*hM(is:ie,js:je,:)*SM(is:ie,js:je,:), &
            fx%G%mask2dT(is:ie,js:je))
  ! The heat content of each layer, with the conversion to conservative temperature for its alternate form
  do k=1,nz ; do j=js,je ; do i=is,ie
    w(i,j,k) = Cp_m*Rho0_m*hM(i,j,k)*TM(i,j,k)
    w2(i,j,k) = Cp_m*Rho0_m*hM(i,j,k)*poTemp_to_consTemp(TM(i,j,k), SM(i,j,k))
  enddo ; enddo ; enddo
  call chk3(error, ncid, "phcint", w, fx%G%mask2dT(is:ie,js:je))
  call chk3(error, ncid, "chcint", w2, fx%G%mask2dT(is:ie,js:je))

  ! ---- Depths of isotherms.  With 3 degC between the layers and the edges of the layers at the means of the layer
  ! values, the 20 degC isotherm is at a sixth of layer 3 and the 17 degC isotherm at a sixth of layer 4.
  ! The depths of the 17 and 20 degC isotherms are not checked when the temperature is rescaled, because
  ! calculate_diagnostic_fields in src/diagnostics/MOM_diagnostics.F90 (lines 998-1043, the t17d and t20d block)
  ! compares the temperature in internal units [C] with the literal values 17. and 20., and so it finds
  ! no isotherm (it posts 0) if US%degC_to_C /= 1.
  if (fx%US%degC_to_C == 1.0) then
    call chk2(error, ncid, "t20d", (2.0 + 1.0/6.0)*hM(is:ie,js:je,1), fx%G%mask2dT(is:ie,js:je))
    call chk2(error, ncid, "t17d", (3.0 + 1.0/6.0)*hM(is:ie,js:je,1), fx%G%mask2dT(is:ie,js:je))
  endif

  ! ---- Densities.  The linear equation of state does not depend on pressure. ----
  allocate(rcv(is-1:ie+1,js-1:je+1,nz))
  do k=1,nz ; do j=js-1,je+1 ; do i=is-1,ie+1 ; rcv(i,j,k) = f_rho(TM(i,j,k), SM(i,j,k)) ; enddo ; enddo ; enddo
  call chk3(error, ncid, "Rml", rcv(is:ie,js:je,:), fx%G%mask2dT(is:ie,js:je))
  call chk3(error, ncid, "Rho_cv", rcv(is:ie,js:je,:), fx%G%mask2dT(is:ie,js:je))
  call chk3(error, ncid, "rhopot0", rcv(is:ie,js:je,:), fx%G%mask2dT(is:ie,js:je))
  call chk3(error, ncid, "rhopot2", rcv(is:ie,js:je,:), fx%G%mask2dT(is:ie,js:je))
  call chk3(error, ncid, "rhoinsitu", rcv(is:ie,js:je,:), fx%G%mask2dT(is:ie,js:je))
  call chk3(error, ncid, "drho_dT", w*0.0 - 0.2, fx%G%mask2dT(is:ie,js:je))
  call chk3(error, ncid, "drho_dS", w*0.0 + 0.8, fx%G%mask2dT(is:ie,js:je))

  ! ---- Layers in density coordinates: the fluid of a layer is shared between the two target layers that
  ! bracket its density.  The deepest layer has a fixed density, so its fluid is not moved. ----
  w(:,:,:) = 0.0
  do j=js,je ; do i=is,ie
    w(i,j,nz) = hM(i,j,nz)
    do k=1,nz-1 ; call split_to_rlay(Rl, rcv(i,j,k), hM(i,j,k), w(i,j,:)) ; enddo
  enddo ; enddo
  call chk3(error, ncid, "h_rho", w, fx%G%mask2dT(is:ie,js:je))
  deallocate(w3) ; allocate(w3(isB:ieB,js:je,nz)) ; w3(:,:,:) = 0.0
  do j=js,je ; do i=isB,ieB
    w3(i,j,nz) = uhM(i,j,nz)
    do k=1,nz-1 ; call split_to_rlay(Rl, 0.5*(rcv(i,j,k) + rcv(i+1,j,k)), uhM(i,j,k), w3(i,j,:)) ; enddo
  enddo ; enddo
  call chk3(error, ncid, "uh_rho", w3, fx%G%mask2dCu(isB:ieB,js:je))
  w3(:,:,:) = 0.0
  do j=js,je ; do i=isB,ieB
    w3(i,j,nz) = 0.1*uhM(i,j,nz)
    do k=1,nz-1 ; call split_to_rlay(Rl, 0.5*(rcv(i,j,k) + rcv(i+1,j,k)), 0.1*uhM(i,j,k), w3(i,j,:)) ; enddo
  enddo ; enddo
  call chk3(error, ncid, "uhGM_rho", w3, fx%G%mask2dCu(isB:ieB,js:je))
  deallocate(w3) ; allocate(w3(is:ie,jsB:jeB,nz)) ; w3(:,:,:) = 0.0
  do j=jsB,jeB ; do i=is,ie
    w3(i,j,nz) = vhM(i,j,nz)
    do k=1,nz-1 ; call split_to_rlay(Rl, 0.5*(rcv(i,j,k) + rcv(i,j+1,k)), vhM(i,j,k), w3(i,j,:)) ; enddo
  enddo ; enddo
  call chk3(error, ncid, "vh_rho", w3, fx%G%mask2dCv(is:ie,jsB:jeB))
  w3(:,:,:) = 0.0
  do j=jsB,jeB ; do i=is,ie
    w3(i,j,nz) = -0.2*vhM(i,j,nz)
    do k=1,nz-1 ; call split_to_rlay(Rl, 0.5*(rcv(i,j,k) + rcv(i,j+1,k)), -0.2*vhM(i,j,k), w3(i,j,:)) ; enddo
  enddo ; enddo
  call chk3(error, ncid, "vhGM_rho", w3, fx%G%mask2dCv(is:ie,jsB:jeB))

  ! ---- Column mass, heights and pressure at the bottom ----
  do j=js,je ; do i=is,ie
    ra = 0.0 ; rb = 0.0
    do k=1,nz
      ra = ra + hM(i,j,k)*Rho0_m ; rb = rb + f_rho(TM(i,j,k), SM(i,j,k))*hM(i,j,k)
    enddo
    e2(i,j) = ra ; e2b(i,j) = rb
  enddo ; enddo
  call chk2(error, ncid, "mass_wt", e2, fx%G%mask2dT(is:ie,js:je))
  call chk2(error, ncid, "col_mass", e2b, fx%G%mask2dT(is:ie,js:je))
  call chk2(error, ncid, "col_height", sum(hM(is:ie,js:je,:), dim=3), fx%G%mask2dT(is:ie,js:je))
  ! The pressure at the bottom is the weight of the column plus the pressure at the top
  do j=js,je ; do i=is,ie
    e2(i,j) = fx%GV%g_Earth*fx%US%L_to_m**2*fx%US%m_to_Z*s_to_T**2*e2b(i,j) + 1.0e4*(1.0 + 0.1*real(i))
  enddo ; enddo
  call chk2(error, ncid, "pbo", e2, fx%G%mask2dT(is:ie,js:je))
  ! The baroclinic sea level is minus the vertical integral of the integral of the density anomaly, relative to
  ! the surface density, over the depth of the ocean and the reference density.
  rho_s = 1025.0
  do j=js,je ; do i=is,ie
    ptop = 0.0 ; sA = 0.0
    do k=1,nz
      dz = hM(i,j,k)
      sA = sA + ptop*dz + 0.5*(f_rho(TM(i,j,k), SM(i,j,k)) - rho_s)*dz**2
      ptop = ptop + (f_rho(TM(i,j,k), SM(i,j,k)) - rho_s)*dz
    enddo
    e2(i,j) = -sA / (rho_s * 1000.0)
  enddo ; enddo
  call chk2(error, ncid, "bsl", e2, fx%G%mask2dT(is:ie,js:je))

  ! ---- Wave speeds ----
  ! The deformation radius of the wave speed c is c / sqrt(f**2 + c * beta), with the squared Coriolis parameter
  ! averaged over the four corners of the cell, and with the gradient of the Coriolis parameter of the grid
  ! (the BETA of the driver).
  bet = 1.0e-11
  do j=js,je ; do i=is,ie
    f2h = 1.0e-34 + 0.25 * (((fx%G%CoriolisBu(i,j)*s_to_T)**2 + (fx%G%CoriolisBu(i-1,j-1)*s_to_T)**2) + &
                            ((fx%G%CoriolisBu(i-1,j)*s_to_T)**2 + (fx%G%CoriolisBu(i,j-1)*s_to_T)**2))
    cgv = cg_ref(i,j) * fx%US%L_T_to_m_s
    e2(i,j) = cgv
    e2b(i,j) = cgv / sqrt(f2h + cgv*bet)
  enddo ; enddo
  call chk2(error, ncid, "cg1", e2, fx%G%mask2dT(is:ie,js:je))
  call chk2(error, ncid, "Rd1", e2b, fx%G%mask2dT(is:ie,js:je))
  call chk2(error, ncid, "CFL_cg1", e2 * (dt_s * 2.0/1.0e5), fx%G%mask2dT(is:ie,js:je))
  call chk2(error, ncid, "CFL_cg1_x", e2 * (dt_s / 1.0e5), fx%G%mask2dT(is:ie,js:je))
  call chk2(error, ncid, "CFL_cg1_y", e2 * (dt_s / 1.0e5), fx%G%mask2dT(is:ie,js:je))
  do j=js,je ; do i=is,ie
    f2h = 1.0e-34 + 0.25 * (((fx%G%CoriolisBu(i,j)*s_to_T)**2 + (fx%G%CoriolisBu(i-1,j-1)*s_to_T)**2) + &
                            ((fx%G%CoriolisBu(i-1,j)*s_to_T)**2 + (fx%G%CoriolisBu(i,j-1)*s_to_T)**2))
    cgv = cgE_ref(i,j) * fx%US%L_T_to_m_s
    e2(i,j) = cgv
    e2b(i,j) = cgv / sqrt(f2h + cgv*bet)
  enddo ; enddo
  call chk2(error, ncid, "cg_ebt", e2, fx%G%mask2dT(is:ie,js:je))
  call chk2(error, ncid, "Rd_ebt", e2b, fx%G%mask2dT(is:ie,js:je))
  call chk3(error, ncid, "p_ebt", p_ref(is:ie,js:je,:), fx%G%mask2dT(is:ie,js:je))

  ! ---- Time derivatives, which are the changes from the state at the previous time over the time step ----
  call chk3(error, ncid, "dudt", dudtM(isB:ieB,js:je,:), fx%G%mask2dCu(isB:ieB,js:je))
  call chk3(error, ncid, "dvdt", dvdtM(is:ie,jsB:jeB,:), fx%G%mask2dCv(is:ie,jsB:jeB))
  call chk3(error, ncid, "dhdt", dhdtM(is:ie,js:je,:), fx%G%mask2dT(is:ie,js:je))
  ! The products of the accelerations with the thicknesses at the faces
  call chk3(error, ncid, "h_du_dt", 100.0*dudtM(isB:ieB,js:je,:), fx%G%mask2dCu(isB:ieB,js:je))
  call chk3(error, ncid, "h_dv_dt", 50.0*dvdtM(is:ie,jsB:jeB,:), fx%G%mask2dCv(is:ie,jsB:jeB))
  call chk2(error, ncid, "hf_dudt_2d", 0.2*sum(dudtM(isB:ieB,js:je,:), dim=3), fx%G%mask2dCu(isB:ieB,js:je))
  call chk2(error, ncid, "hf_dvdt_2d", 0.3*sum(dvdtM(is:ie,jsB:jeB,:), dim=3), fx%G%mask2dCv(is:ie,jsB:jeB))

  ! ---- The kinetic energy budget ----
  do k=1,nz ; do j=js,je ; do i=is,ie
    ke(i,j,k) = 0.25*(((uM(i,j,k)**2) + (uM(i-1,j,k)**2)) + ((vM(i,j,k)**2) + (vM(i,j-1,k)**2)))
  enddo ; enddo ; enddo
  call chk3(error, ncid, "KE", ke, fx%G%mask2dT(is:ie,js:je))
  call ke_flux(fx%G, fx%US, nz, uhM, vhM, dudtM, dvdtM, w)
  call chk3(error, ncid, "dKE_dt", w + ke*dhdtM(is:ie,js:je,:), fx%G%mask2dT(is:ie,js:je))
  call ke_flux(fx%G, fx%US, nz, uhM, vhM, auM(:,:,:,1), avM(:,:,:,1), w)
  call chk3(error, ncid, "PE_to_KE", w, fx%G%mask2dT(is:ie,js:je))
  call ke_flux(fx%G, fx%US, nz, uhM, vhM, auM(:,:,:,9), avM(:,:,:,9), w)
  call chk3(error, ncid, "KE_SAL", w, fx%G%mask2dT(is:ie,js:je))
  call ke_flux(fx%G, fx%US, nz, uhM, vhM, auM(:,:,:,10), avM(:,:,:,10), w)
  call chk3(error, ncid, "KE_tides", w, fx%G%mask2dT(is:ie,js:je))
  call ke_flux(fx%G, fx%US, nz, uhM, vhM, auM(:,:,:,4), avM(:,:,:,4), w)
  call chk3(error, ncid, "KE_BT", w, fx%G%mask2dT(is:ie,js:je))
  call ke_flux(fx%G, fx%US, nz, uhM, vhM, auM(:,:,:,1)+auM(:,:,:,12), avM(:,:,:,1)+avM(:,:,:,12), w)
  call chk3(error, ncid, "PE_to_KE_btbc", w, fx%G%mask2dT(is:ie,js:je))
  ! The barotropic Coriolis and wave drag accelerations are the same in all of the layers
  do k=1,nz ; auM(:,:,k,13) = auM(:,:,1,13) ; avM(:,:,k,13) = avM(:,:,1,13)
             auM(:,:,k,14) = auM(:,:,1,14) ; avM(:,:,k,14) = avM(:,:,1,14) ; enddo
  call ke_flux(fx%G, fx%US, nz, uhM, vhM, auM(:,:,:,2)+auM(:,:,:,13), avM(:,:,:,2)+avM(:,:,:,13), w)
  call ke_conv(fx%G, fx%US, nz, uhM, vhM, ke, w)
  call chk3(error, ncid, "KE_Coradv_btbc", w, fx%G%mask2dT(is:ie,js:je))
  call ke_flux(fx%G, fx%US, nz, uhM, vhM, auM(:,:,:,12), avM(:,:,:,12), w)
  call chk3(error, ncid, "KE_BTPF", w, fx%G%mask2dT(is:ie,js:je))
  call ke_flux(fx%G, fx%US, nz, uhM, vhM, auM(:,:,:,13), avM(:,:,:,13), w)
  call chk3(error, ncid, "KE_BTCF", w, fx%G%mask2dT(is:ie,js:je))
  call ke_flux(fx%G, fx%US, nz, uhM, vhM, auM(:,:,:,14), avM(:,:,:,14), w)
  call chk3(error, ncid, "KE_BTWD", w, fx%G%mask2dT(is:ie,js:je))
  call ke_flux(fx%G, fx%US, nz, uhM, vhM, auM(:,:,:,2), avM(:,:,:,2), w)
  call ke_conv(fx%G, fx%US, nz, uhM, vhM, ke, w)
  call chk3(error, ncid, "KE_Coradv", w, fx%G%mask2dT(is:ie,js:je))
  ! The advection term has the gradient of the kinetic energy in place of the Coriolis and advection terms
  call ke_flux(fx%G, fx%US, nz, uhM, vhM, auM(:,:,:,11), avM(:,:,:,11), w)
  call ke_conv(fx%G, fx%US, nz, uhM, vhM, ke, w)
  call chk3(error, ncid, "KE_adv", w, fx%G%mask2dT(is:ie,js:je))
  call ke_flux(fx%G, fx%US, nz, uhM, vhM, auM(:,:,:,5), avM(:,:,:,5), w)
  call chk3(error, ncid, "KE_visc", w, fx%G%mask2dT(is:ie,js:je))
  call ke_flux(fx%G, fx%US, nz, uhM, vhM, auM(:,:,:,6), avM(:,:,:,6), w)
  call chk3(error, ncid, "KE_visc_gl90", w, fx%G%mask2dT(is:ie,js:je))
  call ke_flux(fx%G, fx%US, nz, uhM, vhM, auM(:,:,:,7), avM(:,:,:,7), w)
  call chk3(error, ncid, "KE_stress", w, fx%G%mask2dT(is:ie,js:je))
  call ke_flux(fx%G, fx%US, nz, uhM, vhM, auM(:,:,:,3), avM(:,:,:,3), w)
  call chk3(error, ncid, "KE_horvisc", w, fx%G%mask2dT(is:ie,js:je))
  call ke_flux(fx%G, fx%US, nz, uhM, vhM, auM(:,:,:,8), avM(:,:,:,8), w)
  do k=1,nz ; do j=js,je ; do i=is,ie
    w(i,j,k) = w(i,j,k) + ke(i,j,k)*(f_wd(i,j,k) - f_wd(i,j,k+1))
  enddo ; enddo ; enddo
  call chk3(error, ncid, "KE_dia", w, fx%G%mask2dT(is:ie,js:je))

  ! ---- Surface diagnostics ----
  call chk2(error, ncid, "SSH", ssh(is:ie,js:je), fx%G%mask2dT(is:ie,js:je))
  call chk1(error, ncid, "ssh_ga", [sum(ssh(is:ie,js:je)) / real(size(ssh(is:ie,js:je)))])
  ! The dynamic sea level has no area mean, as the mean of the surface height is removed
  rb = sum(ssh_ibc(is:ie,js:je)) / real(size(ssh_ibc(is:ie,js:je)))
  call chk2(error, ncid, "zos", ssh_ibc(is:ie,js:je) - rb, fx%G%mask2dT(is:ie,js:je))
  call chk2(error, ncid, "zossq", (ssh_ibc(is:ie,js:je) - rb)**2, fx%G%mask2dT(is:ie,js:je))
  call chk1(error, ncid, "volo", [sum(ssh(is:ie,js:je) + 1000.0) * area])
  call chk2(error, ncid, "SSU", uM(isB:ieB,js:je,1), fx%G%mask2dCu(isB:ieB,js:je))
  call chk2(error, ncid, "SSV", vM(is:ie,jsB:jeB,1), fx%G%mask2dCv(is:ie,jsB:jeB))
  do j=js,je ; do i=is,ie
    ra = 0.5*(uM(i-1,j,1) + uM(i,j,1)) ; rb = 0.5*(vM(i,j-1,1) + vM(i,j,1))
    e2(i,j) = sqrt(0.5*((uM(i-1,j,1)**2) + (uM(i,j,1)**2)) + 0.5*((vM(i,j-1,1)**2) + (vM(i,j,1)**2)))
    e2b(i,j) = 0.8*ra + 0.6*rb
    w(i,j,1) = 0.8*rb - 0.6*ra
  enddo ; enddo
  call chk2(error, ncid, "speed", e2, fx%G%mask2dT(is:ie,js:je))
  call chk2(error, ncid, "ssu_east", e2b, fx%G%mask2dT(is:ie,js:je))
  call chk2(error, ncid, "ssv_north", w(:,:,1), fx%G%mask2dT(is:ie,js:je))
  call chk2(error, ncid, "SST", TM(is:ie,js:je,1), fx%G%mask2dT(is:ie,js:je))
  call chk2(error, ncid, "SST_sq", TM(is:ie,js:je,1)**2, fx%G%mask2dT(is:ie,js:je))
  call chk2(error, ncid, "SSS", SM(is:ie,js:je,1), fx%G%mask2dT(is:ie,js:je))
  call chk2(error, ncid, "SSS_sq", SM(is:ie,js:je,1)**2, fx%G%mask2dT(is:ie,js:je))
  ! The fluxes that are accumulated over the 1200 s of the interval
  e2(:,:) = 2.0e5/1200.0 ; call chk2(error, ncid, "frazil", e2, fx%G%mask2dT(is:ie,js:je))
  e2(:,:) = 3.0e-3/1200.0 ; call chk2(error, ncid, "salt_deficit", e2, fx%G%mask2dT(is:ie,js:je))
  e2(:,:) = 4.0e-3*Cp_m/1200.0 ; call chk2(error, ncid, "Heat_PmE", e2, fx%G%mask2dT(is:ie,js:je))
  e2(:,:) = 5.0e-3*Cp_m/1200.0 ; call chk2(error, ncid, "internal_heat", e2, fx%G%mask2dT(is:ie,js:je))

  ! ---- Transport diagnostics: the accumulated transports, and the mass transports in kg s-1 ----
  call chk3(error, ncid, "uhtr", 1200.0*uhM(isB:ieB,js:je,:), fx%G%mask2dCu(isB:ieB,js:je))
  call chk3(error, ncid, "vhtr", 1200.0*vhM(is:ie,jsB:jeB,:), fx%G%mask2dCv(is:ie,jsB:jeB))
  call chk3(error, ncid, "umo", Rho0_m*uhM(isB:ieB,js:je,:), fx%G%mask2dCu(isB:ieB,js:je))
  call chk3(error, ncid, "vmo", Rho0_m*vhM(is:ie,jsB:jeB,:), fx%G%mask2dCv(is:ie,jsB:jeB))
  call chk2(error, ncid, "umo_2d", Rho0_m*sum(uhM(isB:ieB,js:je,:), dim=3), fx%G%mask2dCu(isB:ieB,js:je))
  call chk2(error, ncid, "vmo_2d", Rho0_m*sum(vhM(is:ie,jsB:jeB,:), dim=3), fx%G%mask2dCv(is:ie,jsB:jeB))
  call chk3(error, ncid, "dynamics_h", 0.8*hM(is:ie,js:je,:), fx%G%mask2dT(is:ie,js:je))
  call chk3(error, ncid, "dynamics_h_tendency", 0.2*hM(is:ie,js:je,:)/1200.0, fx%G%mask2dT(is:ie,js:je))

  ! ---- Static fields, which are posted when they are registered, before the rotation of the grid was changed ----
  allocate(ones(isB:ieB,jsB:jeB), source=1.0)
  call chk2(error, ncid, "geolat", fx%G%geoLatT(is:ie,js:je), ones(is:ie,js:je))
  call chk2(error, ncid, "geolon", fx%G%geoLonT(is:ie,js:je), ones(is:ie,js:je))
  call chk2(error, ncid, "geolat_c", fx%G%geoLatBu(isB:ieB,jsB:jeB), ones)
  call chk2(error, ncid, "geolon_c", fx%G%geoLonBu(isB:ieB,jsB:jeB), ones)
  call chk2(error, ncid, "geolat_u", fx%G%geoLatCu(isB:ieB,js:je), ones(isB:ieB,js:je))
  call chk2(error, ncid, "geolon_u", fx%G%geoLonCu(isB:ieB,js:je), ones(isB:ieB,js:je))
  call chk2(error, ncid, "geolat_v", fx%G%geoLatCv(is:ie,jsB:jeB), ones(is:ie,jsB:jeB))
  call chk2(error, ncid, "geolon_v", fx%G%geoLonCv(is:ie,jsB:jeB), ones(is:ie,jsB:jeB))
  call chk2(error, ncid, "area_t", fx%G%areaT(is:ie,js:je)*fx%US%L_to_m**2, ones(is:ie,js:je))
  call chk2(error, ncid, "area_u", fx%G%areaCu(isB:ieB,js:je)*fx%US%L_to_m**2, ones(isB:ieB,js:je))
  call chk2(error, ncid, "area_v", fx%G%areaCv(is:ie,jsB:jeB)*fx%US%L_to_m**2, ones(is:ie,jsB:jeB))
  call chk2(error, ncid, "area_q", fx%G%areaBu(isB:ieB,jsB:jeB)*fx%US%L_to_m**2, ones)
  call chk2(error, ncid, "depth_ocean", (fx%G%bathyT(is:ie,js:je) + fx%G%Z_ref)*fx%US%Z_to_m, ones(is:ie,js:je))
  call chk2(error, ncid, "wet", fx%G%mask2dT(is:ie,js:je), ones(is:ie,js:je))
  call chk2(error, ncid, "wet_c", fx%G%mask2dBu(isB:ieB,jsB:jeB), ones)
  call chk2(error, ncid, "wet_u", fx%G%mask2dCu(isB:ieB,js:je), ones(isB:ieB,js:je))
  call chk2(error, ncid, "wet_v", fx%G%mask2dCv(is:ie,jsB:jeB), ones(is:ie,jsB:jeB))
  call chk2(error, ncid, "Coriolis", fx%G%CoriolisBu(isB:ieB,jsB:jeB)*s_to_T, ones)
  call chk2(error, ncid, "dxt", fx%G%dxT(is:ie,js:je)*fx%US%L_to_m, ones(is:ie,js:je))
  call chk2(error, ncid, "dyt", fx%G%dyT(is:ie,js:je)*fx%US%L_to_m, ones(is:ie,js:je))
  call chk2(error, ncid, "dxCu", fx%G%dxCu(isB:ieB,js:je)*fx%US%L_to_m, ones(isB:ieB,js:je))
  call chk2(error, ncid, "dyCu", fx%G%dyCu(isB:ieB,js:je)*fx%US%L_to_m, ones(isB:ieB,js:je))
  call chk2(error, ncid, "dxCv", fx%G%dxCv(is:ie,jsB:jeB)*fx%US%L_to_m, ones(is:ie,jsB:jeB))
  call chk2(error, ncid, "dyCv", fx%G%dyCv(is:ie,jsB:jeB)*fx%US%L_to_m, ones(is:ie,jsB:jeB))
  call chk2(error, ncid, "dyCuo", fx%G%dy_Cu(isB:ieB,js:je)*fx%US%L_to_m, ones(isB:ieB,js:je))
  call chk2(error, ncid, "dxCvo", fx%G%dx_Cv(is:ie,jsB:jeB)*fx%US%L_to_m, ones(is:ie,jsB:jeB))
  call chk2(error, ncid, "sin_rot", sinr(is:ie,js:je), ones(is:ie,js:je))
  call chk2(error, ncid, "cos_rot", cosr(is:ie,js:je), ones(is:ie,js:je))
  call chk2(error, ncid, "area_t_percent", 100.0*fx%G%mask2dT(is:ie,js:je), ones(is:ie,js:je))
  call chk1(error, ncid, "Rho_0", [Rho0_m])
  call chk1(error, ncid, "C_p", [Cp_m])

  ierr = nf90_close(ncid)
  call restore_grid()
  call MOM_diagnostics_end(CS, ADp, CDp)
  call test_fixture_end(fx)

contains

  !> Put back the parts of the shared grid that the test changed
  subroutine restore_grid()
    fx%G%bathyT(:,:) = bathy0(:,:) ; fx%G%cos_rot(:,:) = cosr(:,:) ; fx%G%sin_rot(:,:) = sinr(:,:)
    fx%GV%Rlay(:) = Rlay0(:) ; fx%GV%g_prime(:) = gp0(:) ; fx%GV%nk_rho_varies = nkr0
  end subroutine restore_grid

end subroutine test_diags_bous

!> Run the diagnostics of a non-Boussinesq model and compare each with its definition.
!!
!! The layer thicknesses are masses per unit area, a little over 16 to 20 times 1025 kg m-2.  With teos true, the
!! model uses the TEOS10 equation of state with conservative temperature and absolute salinity, so that the
!! diagnostics of potential temperature and practical salinity have to convert them, and the thicknesses of
!! the cells in height units are found by dividing the mass per area by the in situ density at the middle of
!! the cell.  Expected values are found with the equation of state routines, the temperature conversion functions
!! and the sums over the layers that define the diagnostics.  With teos false, the equation of state is linear,
!! the thicknesses in height units are found from the careful integrals, which for this equation of state are the
!! mass divided by the density, and the isotherm depths and interface heights are checked.
subroutine test_nonbous(error, teos)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  logical,          intent(in) :: teos !< If true, use the TEOS10 equation of state
  type(test_fixture_type), target :: fx
  type(diagnostics_CS) :: CS
  type(ocean_internal_state) :: MIS
  type(accel_diag_ptrs) :: ADp
  type(cont_diag_ptrs) :: CDp
  type(thermo_var_ptrs) :: tv
  type(EOS_type), target :: EOS
  type(diag_grid_storage) :: pre_sync
  type(surface_diag_IDs) :: sfc_ids
  type(surface) :: sfc_state
  real, dimension(:,:), pointer :: p_surf => NULL() ! The pressure at the surface of the ocean [R L2 T-2 ~> Pa]
  real, allocatable, target :: u(:,:,:), v(:,:,:), h(:,:,:), T3(:,:,:), S3(:,:,:), psurf(:,:), SpV(:,:,:) ! State
  real, allocatable :: hM(:,:,:), TM(:,:,:), SM(:,:,:), Tp(:,:,:), Sp(:,:,:), dz(:,:,:) ! The state in MKS units
  real, allocatable :: drT_arr(:,:,:), drS_arr(:,:,:) ! The derivatives of the density [kg m-3 degC-1], [kg m-3 ppt-1]
  real, allocatable :: w(:,:,:), w2(:,:,:), wi(:,:,:), e2(:,:), e2b(:,:), bathy0(:,:) ! Expected values and the grid
  real :: prof(5), prof2(5) ! Expected profiles of the layer averages [various]
  real :: rho0p, rho2p, rhop, dr_dT, dr_dS, pr, pbot, area, g_m, kg_m2_to_H, m_to_Z, sA, sB
  integer :: i, j, k, is, ie, js, je, nz, ncid, ierr

  if (teos) then
    call test_fixture_init(fx, "diagnostics_teos", [character(len=60) :: 'EQN_OF_STATE = "TEOS10"'])
  else
    call test_fixture_init(fx, "diagnostics_accurate", [character(len=60) :: 'EQN_OF_STATE = "LINEAR"', &
          'RHO_T0_S0 = 1000.', 'DRHO_DT = -0.2', 'DRHO_DS = 0.8', 'ACCURATE_NONBOUS_THICK_CELLO = True'])
  endif
  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec ; nz = fx%GV%ke
  kg_m2_to_H = fx%GV%kg_m2_to_H ; m_to_Z = fx%US%m_to_Z
  call check(error, fx%GV%Boussinesq, .false., more="the grid is not Boussinesq")
  allocate(bathy0, source=fx%G%bathyT)
  fx%G%bathyT(:,:) = 1000.0 * m_to_Z
  g_m = fx%GV%g_Earth * fx%US%L_to_m**2 * m_to_Z * fx%US%s_to_T**2

  allocate(u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,nz), source=0.0)
  allocate(v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,nz), source=0.0)
  allocate(h(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,nz), source=0.0)
  allocate(T3, S3, hM, TM, SM, Tp, Sp, dz, SpV, drT_arr, drS_arr, mold=h)
  do k=1,nz ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    hM(i,j,k) = 1025.0*f_h(i,j) ; TM(i,j,k) = f_T(k) ; SM(i,j,k) = f_S(i,j,k)
  enddo ; enddo ; enddo
  h(:,:,:) = hM(:,:,:)*kg_m2_to_H
  T3(:,:,:) = TM(:,:,:)*fx%US%degC_to_C ; S3(:,:,:) = SM(:,:,:)*fx%US%ppt_to_S
  call EOS_init(fx%PF, EOS, fx%US)
  tv%eqn_of_state => EOS ; tv%T => T3 ; tv%S => S3
  tv%C_p = Cp_m * fx%US%J_kg_to_Q * fx%US%C_to_degC
  if (teos) then
    tv%T_is_conT = .true. ; tv%S_is_absS = .true.
    Tp(:,:,:) = consTemp_to_poTemp(TM(:,:,:), SM(:,:,:)) ; Sp(:,:,:) = SM(:,:,:) * (35.0/35.16504)
  else
    Tp(:,:,:) = TM(:,:,:) ; Sp(:,:,:) = SM(:,:,:)
    ! The specific volume of each layer, which the depths of the isotherms use, and the thicknesses of the layers in m
    dz(:,:,:) = hM(:,:,:) / f_rho_a(TM(:,:,:), SM(:,:,:))
    SpV(:,:,:) = 1.0 / f_rho_a(TM(:,:,:), SM(:,:,:))
    allocate(tv%SpV_avg(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,nz))
    tv%SpV_avg(:,:,:) = SpV(:,:,:) * fx%US%R_to_kg_m3
  endif
  allocate(psurf(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed))
  do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied ; psurf(i,j) = 1.0e4*(1.0 + 0.1*real(i)) ; enddo ; enddo
  psurf(:,:) = psurf(:,:) * fx%US%Pa_to_RL2_T2
  p_surf => psurf

  MIS%u => u ; MIS%v => v ; MIS%h => h
  call register_cell_measure(fx%G, fx%diag, fx%Time)
  call MOM_diagnostics_init(MIS, ADp, CDp, fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS, tv)
  call register_surface_diags(fx%Time, fx%G, fx%US, sfc_ids, fx%diag, tv)
  allocate(sfc_state%SST(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=0.0) ; allocate(sfc_state%SSS, mold=sfc_state%SST)
  allocate(sfc_state%u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed), source=0.0)
  allocate(sfc_state%v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB), source=0.0)
  sfc_state%SST(:,:) = T3(:,:,1) ; sfc_state%SSS(:,:) = S3(:,:,1)
  allocate(e2(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=0.0)

  call enable_averaging(fx%US%s_to_T*86400.0, set_time(post_secs), fx%diag)
  call calculate_diagnostic_fields(u, v, h, u, v, tv, ADp, CDp, p_surf, 0.0, pre_sync, fx%G, fx%GV, fx%US, CS)
  call post_surface_thermo_diags(sfc_ids, fx%G, fx%GV, fx%US, fx%diag, 1200.0*fx%US%s_to_T, sfc_state, tv, &
                                 e2, e2)
  call disable_averaging(fx%diag)

  call diag_mediator_end(set_time(post_secs), fx%diag, end_diag_manager=.true.)
  ierr = nf90_open("unit_test_diags.nc", nf90_nowrite, ncid)
  call check(error, ierr == nf90_noerr, more="the diagnostic file can be opened")
  if (ierr /= nf90_noerr) then
    fx%G%bathyT(:,:) = bathy0(:,:)
    call test_fixture_end(fx)
    return
  endif
  allocate(w(is:ie,js:je,nz), w2(is:ie,js:je,nz), wi(is:ie,js:je,nz+1), e2b(is:ie,js:je))
  area = fx%G%areaT(is,js) * fx%US%L_to_m**2

  ! ---- Diagnostics that depend on the mass per unit area of the layers only ----
  call chk3(error, ncid, "masscello", hM(is:ie,js:je,:), fx%G%mask2dT(is:ie,js:je))
  call chk1(error, ncid, "masso", [sum(hM(is:ie,js:je,:)) * area])
  do j=js,je ; do i=is,ie
    e2b(i,j) = sum(hM(i,j,:))
  enddo ; enddo
  call chk2(error, ncid, "mass_wt", e2b, fx%G%mask2dT(is:ie,js:je))
  call chk2(error, ncid, "col_mass", e2b, fx%G%mask2dT(is:ie,js:je))
  ! The pressure at the bottom is the weight of the column plus the pressure at the top
  do j=js,je ; do i=is,ie ; e2(i,j) = g_m*e2b(i,j) + 1.0e4*(1.0 + 0.1*real(i)) ; enddo ; enddo
  call chk2(error, ncid, "pbo", e2(is:ie,js:je), fx%G%mask2dT(is:ie,js:je))
  do j=js,je ; do i=is,ie
    e2b(i,j) = 0.0
    do k=1,nz ; e2b(i,j) = e2b(i,j) + hM(i,j,k)*TM(i,j,k) ; enddo
  enddo ; enddo
  call chk2(error, ncid, "temp_int", e2b, fx%G%mask2dT(is:ie,js:je))
  do j=js,je ; do i=is,ie
    e2b(i,j) = 0.0
    do k=1,nz ; e2b(i,j) = e2b(i,j) + hM(i,j,k)*SM(i,j,k) ; enddo
  enddo ; enddo
  call chk2(error, ncid, "salt_int", e2b, fx%G%mask2dT(is:ie,js:je))

  if (teos) then
    ! ---- Conversions between conservative and potential temperature, and absolute and practical salinity ----
    call chk3(error, ncid, "temp", Tp(is:ie,js:je,:), fx%G%mask2dT(is:ie,js:je))
    call chk3(error, ncid, "salt", Sp(is:ie,js:je,:), fx%G%mask2dT(is:ie,js:je))
    call chk2(error, ncid, "tob", Tp(is:ie,js:je,nz), fx%G%mask2dT(is:ie,js:je))
    call chk2(error, ncid, "sob", Sp(is:ie,js:je,nz), fx%G%mask2dT(is:ie,js:je))
    call chk3(error, ncid, "tosq", Tp(is:ie,js:je,:)**2, fx%G%mask2dT(is:ie,js:je))
    call chk3(error, ncid, "sosq", Sp(is:ie,js:je,:)**2, fx%G%mask2dT(is:ie,js:je))
    do k=1,nz
      prof(k) = sum(Tp(is:ie,js:je,k)*hM(is:ie,js:je,k)) / sum(hM(is:ie,js:je,k))
      prof2(k) = sum(TM(is:ie,js:je,k)*hM(is:ie,js:je,k)) / sum(hM(is:ie,js:je,k))
    enddo
    call chk1(error, ncid, "temp_layer_ave", prof)
    call chk1(error, ncid, "contemp_layer_ave", prof2)
    do k=1,nz
      prof(k) = sum(Sp(is:ie,js:je,k)*hM(is:ie,js:je,k)) / sum(hM(is:ie,js:je,k))
      prof2(k) = sum(SM(is:ie,js:je,k)*hM(is:ie,js:je,k)) / sum(hM(is:ie,js:je,k))
    enddo
    call chk1(error, ncid, "salt_layer_ave", prof)
    call chk1(error, ncid, "abssalt_layer_ave", prof2)
    sA = sum(hM(is:ie,js:je,:))
    call chk1(error, ncid, "thetaoga", [sum(Tp(is:ie,js:je,:)*hM(is:ie,js:je,:)) / sA])
    call chk1(error, ncid, "bigthetaoga", [sum(TM(is:ie,js:je,:)*hM(is:ie,js:je,:)) / sA])
    call chk1(error, ncid, "soga", [sum(Sp(is:ie,js:je,:)*hM(is:ie,js:je,:)) / sA])
    call chk1(error, ncid, "abssoga", [sum(SM(is:ie,js:je,:)*hM(is:ie,js:je,:)) / sA])
    sB = real(size(Tp(is:ie,js:je,1)))
    call chk1(error, ncid, "sst_global", [sum(Tp(is:ie,js:je,1)) / sB])
    call chk1(error, ncid, "sscont_global", [sum(TM(is:ie,js:je,1)) / sB])
    call chk1(error, ncid, "sss_global", [sum(Sp(is:ie,js:je,1)) / sB])
    call chk1(error, ncid, "ssabss_global", [sum(SM(is:ie,js:je,1)) / sB])
    call chk3(error, ncid, "scint", hM(is:ie,js:je,:)*Sp(is:ie,js:je,:), fx%G%mask2dT(is:ie,js:je))
    call chk3(error, ncid, "absscint", hM(is:ie,js:je,:)*SM(is:ie,js:je,:), fx%G%mask2dT(is:ie,js:je))
    call chk3(error, ncid, "pfscint", hM(is:ie,js:je,:)*SM(is:ie,js:je,:), fx%G%mask2dT(is:ie,js:je))
    call chk3(error, ncid, "chcint", Cp_m*hM(is:ie,js:je,:)*TM(is:ie,js:je,:), fx%G%mask2dT(is:ie,js:je))
    call chk3(error, ncid, "phcint", Cp_m*hM(is:ie,js:je,:)*Tp(is:ie,js:je,:), fx%G%mask2dT(is:ie,js:je))
    ! The surface temperature and salinity in both forms, and their squares, which are of the model variables
    call chk2(error, ncid, "SST", Tp(is:ie,js:je,1), fx%G%mask2dT(is:ie,js:je))
    call chk2(error, ncid, "conSST", TM(is:ie,js:je,1), fx%G%mask2dT(is:ie,js:je))
    call chk2(error, ncid, "SSS", Sp(is:ie,js:je,1), fx%G%mask2dT(is:ie,js:je))
    call chk2(error, ncid, "absSSS", SM(is:ie,js:je,1), fx%G%mask2dT(is:ie,js:je))
    call chk2(error, ncid, "SST_sq", TM(is:ie,js:je,1)**2, fx%G%mask2dT(is:ie,js:je))
    call chk2(error, ncid, "SSS_sq", SM(is:ie,js:je,1)**2, fx%G%mask2dT(is:ie,js:je))

    ! ---- Densities and their derivatives, from the equation of state at the pressure in the middle of the layers
    do j=js,je ; do i=is,ie
      pbot = 0.0
      do k=1,nz
        pr = pbot + 0.5*fx%GV%g_Earth*fx%GV%H_to_RZ*h(i,j,k)
        call calculate_density(T3(i,j,k), S3(i,j,k), 0.0, rho0p, EOS)
        call calculate_density(T3(i,j,k), S3(i,j,k), 2.0e7*fx%US%Pa_to_RL2_T2, rho2p, EOS)
        call calculate_density(T3(i,j,k), S3(i,j,k), pr, rhop, EOS)
        call calculate_density_derivs(T3(i,j,k), S3(i,j,k), pr, dr_dT, dr_dS, EOS)
        w(i,j,k) = rho0p*fx%US%R_to_kg_m3 ; w2(i,j,k) = rho2p*fx%US%R_to_kg_m3 ; wi(i,j,k) = rhop*fx%US%R_to_kg_m3
        dz(i,j,k) = hM(i,j,k) / (rhop*fx%US%R_to_kg_m3)
        drT_arr(i,j,k) = dr_dT*fx%US%R_to_kg_m3*fx%US%degC_to_C
        drS_arr(i,j,k) = dr_dS*fx%US%R_to_kg_m3*fx%US%ppt_to_S
        pbot = pbot + fx%GV%g_Earth*fx%GV%H_to_RZ*h(i,j,k)
      enddo
    enddo ; enddo
    call chk3(error, ncid, "rhopot0", w, fx%G%mask2dT(is:ie,js:je))
    call chk3(error, ncid, "rhopot2", w2, fx%G%mask2dT(is:ie,js:je))
    call chk3(error, ncid, "rhoinsitu", wi(:,:,1:nz), fx%G%mask2dT(is:ie,js:je))
    call chk3(error, ncid, "drho_dT", drT_arr(is:ie,js:je,:), fx%G%mask2dT(is:ie,js:je))
    call chk3(error, ncid, "drho_dS", drS_arr(is:ie,js:je,:), fx%G%mask2dT(is:ie,js:je))
    ! The thickness of the cells in height units is the mass per area divided by the in situ density in the middle
    ! of the cell, as the surface pressure that the module uses is the one that it is given.
    do j=js,je ; do i=is,ie
      pbot = 1.0e4*(1.0 + 0.1*real(i))*fx%US%Pa_to_RL2_T2
      do k=1,nz
        pr = pbot + 0.5*fx%GV%g_Earth*fx%GV%H_to_RZ*h(i,j,k)
        call calculate_density(T3(i,j,k), S3(i,j,k), pr, rhop, EOS)
        w(i,j,k) = hM(i,j,k) / (rhop*fx%US%R_to_kg_m3)
        pbot = pbot + fx%GV%g_Earth*fx%GV%H_to_RZ*h(i,j,k)
      enddo
    enddo ; enddo
    call chk3(error, ncid, "thkcello", w, fx%G%mask2dT(is:ie,js:je))
    call chk3(error, ncid, "volcello", w*area, fx%G%mask2dT(is:ie,js:je))
  else
    ! ---- With the careful integrals, the thickness of a cell is its mass divided by its density ----
    call chk3(error, ncid, "thkcello", dz(is:ie,js:je,:), fx%G%mask2dT(is:ie,js:je))
    call chk3(error, ncid, "volcello", dz(is:ie,js:je,:)*area, fx%G%mask2dT(is:ie,js:je))
    do j=js,je ; do i=is,ie
      wi(i,j,nz+1) = -1000.0
      do k=nz,1,-1 ; wi(i,j,k) = wi(i,j,k+1) + dz(i,j,k) ; enddo
    enddo ; enddo
    call chk3(error, ncid, "e", wi, fx%G%mask2dT(is:ie,js:je))
    call chk3(error, ncid, "e_D", wi + 1000.0, fx%G%mask2dT(is:ie,js:je))
    call chk2(error, ncid, "col_height", sum(dz(is:ie,js:je,:), dim=3), fx%G%mask2dT(is:ie,js:je))
    ! The isotherms are at a sixth of a cell below the tops of the cells 3 and 4, as for the Boussinesq state, but
    ! the thicknesses of the cells in height units are the masses of the cells divided by their densities.
    ! The depths of the 17 and 20 degC isotherms are not checked when the temperature is rescaled, because
    ! calculate_diagnostic_fields in src/diagnostics/MOM_diagnostics.F90 (lines 998-1043, the t17d and t20d block)
    ! compares the temperature in internal units [C] with the literal values 17. and 20., and so it finds
    ! no isotherm (it posts 0) if US%degC_to_C /= 1.
    if (fx%US%degC_to_C == 1.0) then
      call chk2(error, ncid, "t20d", dz(is:ie,js:je,1) + dz(is:ie,js:je,2) + dz(is:ie,js:je,3)/6.0, &
                fx%G%mask2dT(is:ie,js:je))
      call chk2(error, ncid, "t17d", dz(is:ie,js:je,1) + dz(is:ie,js:je,2) + dz(is:ie,js:je,3) + &
                dz(is:ie,js:je,4)/6.0, fx%G%mask2dT(is:ie,js:je))
    endif
  endif

  ierr = nf90_close(ncid)
  fx%G%bathyT(:,:) = bathy0(:,:)
  call MOM_diagnostics_end(CS, ADp, CDp)
  call test_fixture_end(fx)
end subroutine test_nonbous

!> The density of the linear equation of state used by the tests, for arrays [kg m-3]
elemental real function f_rho_a(T, S)
  real, intent(in) :: T !< The temperature [degC]
  real, intent(in) :: S !< The salinity [ppt]
  f_rho_a = 1000.0 - 0.2*T + 0.8*S
end function f_rho_a

end module MOM_diagnostics_diags_tests
