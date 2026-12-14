! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the initial conditions of the Rossby front, baroclinic zone, circle OBC, soliton, adjustment, SCM
!! CVMix, BFB, RGC and "user" configurations in src/user.
!!
!! The grid of these tests is 400 x 300 km, with cell centers at x = -150, -50, 50 and 150 km and y = -100, 0 and
!! 100 km (set by the drivers), and 5 layers over a flat depth of 1000 m.  Expected values are in MKS units, so that
!! when the tests are run with dimensional rescaling they check the unit conversions.  They are derived from the
!! formulas that document each configuration, which are written out in the comments of each test.
module MOM_user_init3_tests

use MOM_ALE_sponge, only : ALE_sponge_CS
use MOM_EOS, only : EOS_type, EOS_init
use ISOMIP_initialization, only : ISOMIP_initialize_sponges
use MOM_grid, only : ocean_grid_type
use MOM_io, only : create_MOM_file, MOM_write_field, MOM_field, MOM_infra_file, vardesc, var_desc, SINGLE_FILE
use MOM_open_boundary, only : ocean_OBC_type
use MOM_sponge, only : sponge_CS
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real
use MOM_tracer_registry, only : tracer_registry_type
use MOM_variables, only : thermo_var_ptrs
use MOM_verticalGrid, only : verticalGrid_type
use testdrive, only : error_type, new_unittest, unittest_type

use adjustment_initialization, only : adjustment_initialize_thickness, adjustment_initialize_temperature_salinity
use baroclinic_zone_initialization, only : baroclinic_zone_init_temperature_salinity
use BFB_initialization, only : BFB_set_coord, BFB_initialize_sponges_southonly
use circle_obcs_initialization, only : circle_obcs_initialize_thickness
use RGC_initialization, only : RGC_initialize_sponges
use Rossby_front_2d_initialization, only : Rossby_front_initialize_thickness
use Rossby_front_2d_initialization, only : Rossby_front_initialize_temperature_salinity
use Rossby_front_2d_initialization, only : Rossby_front_initialize_velocity
use SCM_CVMix_tests, only : SCM_CVMix_tests_TS_init
use soliton_initialization, only : soliton_initialize_thickness, soliton_initialize_velocity
use user_initialization, only : USER_set_OBC_data

implicit none ; private

public :: collect_tests

real, parameter :: pi = 4.0*atan(1.0) !< The ratio of the circumference of a circle to its diameter [nondim]
real, parameter :: unset = -7.0e20 !< A value that the routines should overwrite in every compute-domain point [A]

character(len=60), parameter :: eos_params(4) = [character(len=60) :: 'EQN_OF_STATE = "LINEAR"', &
    'RHO_T0_S0 = 1000.0', 'DRHO_DT = -0.2', 'DRHO_DS = 0.8'] !< The parameters of the linear equation of state

contains

!> Collect the tests
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("Rossby front thicknesses compensate the mixed layer pressure", test_rossby_thickness), &
    new_unittest("Rossby front temperature is linear below the mixed layer", test_rossby_ts), &
    new_unittest("Rossby front velocity is in thermal wind balance", test_rossby_velocity), &
    new_unittest("baroclinic zone temperature and salinity", test_bcz), &
    new_unittest("circle OBC thickness has a cosine-bell anomaly", test_circle_obcs), &
    new_unittest("soliton thickness and velocity", test_soliton), &
    new_unittest("adjustment thicknesses and fields in z* coordinates", test_adjustment_zstar), &
    new_unittest("adjustment interfaces follow the layer densities", test_adjustment_layer), &
    new_unittest("SCM CVMix temperature and salinity profiles", test_scm_ts), &
    new_unittest("BFB layer densities and reduced gravities", test_bfb_coord), &
    new_unittest("BFB southern sponge", test_bfb_sponge), &
    new_unittest("RGC sponge in ALE and layer modes", test_rgc_sponge), &
    new_unittest("ISOMIP sponge in ALE and layer modes", test_isomip_sponge), &
    new_unittest("user open boundary data routine changes nothing", test_user_obc) ]
end subroutine collect_tests

!> Allocate a 3-d array on the data domain of the grid and fill it with a value
subroutine alloc3(G, GV, a, val)
  type(ocean_grid_type),    intent(in)  :: G  !< The grid
  type(verticalGrid_type),  intent(in)  :: GV !< The vertical grid
  real, allocatable,        intent(out) :: a(:,:,:) !< The array [A]
  real,                     intent(in)  :: val !< The value [A]

  allocate(a(G%isd:G%ied, G%jsd:G%jed, GV%ke), source=val)
end subroutine alloc3

!> Allocate a 2-d array on the data domain of the grid and fill it with a value
subroutine alloc2(G, a, val)
  type(ocean_grid_type),    intent(in)  :: G  !< The grid
  real, allocatable,        intent(out) :: a(:,:) !< The array [A]
  real,                     intent(in)  :: val !< The value [A]

  allocate(a(G%isd:G%ied, G%jsd:G%jed), source=val)
end subroutine alloc2

!> Check that the compute-domain values of a 3-d field are all unchanged from the unset value
logical function untouched(a, G, nz)
  type(ocean_grid_type), intent(in) :: G  !< The grid
  integer,               intent(in) :: nz !< The number of layers
  real, dimension(G%isd:G%ied,G%jsd:G%jed,nz), &
                         intent(in) :: a  !< The field [A]

  untouched = all(a(G%isc:G%iec,G%jsc:G%jec,:) == unset)
end function untouched

!> Check one value of a field against an expected value in MKS units, with a tolerance relative to the larger of the
!! expected value and a typical magnitude, 1 by default
subroutine check_pt(error, val, want, tol, label, scale)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  real,             intent(in) :: val   !< The value in MKS units [a]
  real,             intent(in) :: want  !< The expected value in MKS units [a]
  real,             intent(in) :: tol   !< The relative tolerance [nondim]
  character(len=*), intent(in) :: label !< What is being checked, for failure messages
  real,   optional, intent(in) :: scale !< A typical magnitude of the field, which sets the absolute tolerance
                                        !! where the expected value is small, by default 1 [a]
  real :: sc ! The magnitude that the tolerance is relative to, at least [a]

  sc = 1.0 ; if (present(scale)) sc = scale
  call check_real(error, val, want, thr=tol*max(sc, abs(want)), more=label)
end subroutine check_pt

!> Write fields on the model grid to a file.  Every field is on tracer points, with layers or interfaces.
subroutine write_grid_file(fx, filename, names, z_grid, a)
  type(test_fixture_type), intent(in) :: fx !< The test fixture
  character(len=*),        intent(in) :: filename !< The name of the file to write
  character(len=*),        intent(in) :: names(:) !< The names of the fields
  character(len=*),        intent(in) :: z_grid !< The vertical axis of each field, in turn: L for layers or i for
                                                 !! interfaces
  real,                    intent(in) :: a(:,:,:,:) !< The fields to write, by name, with an interface
                                                 !! index of up to 6, in units of the file [various]
  ! Local variables
  type(vardesc), allocatable :: vars(:) ! The descriptions of the variables
  type(MOM_field), allocatable :: fields(:) ! The fields in the file
  type(MOM_infra_file) :: io ! The I/O handle of the file
  real, allocatable :: b(:,:,:) ! A copy of one field to write [various]
  logical :: exists ! True if the file exists
  integer :: n, nk, unit

  inquire(file=trim(filename), exist=exists)
  if (exists) then
    open(newunit=unit, file=trim(filename), status='old')
    close(unit, status='delete')
  endif
  allocate(vars(size(names)), fields(size(names)))
  do n=1,size(names)
    vars(n) = var_desc(trim(names(n)), "1", "A field for the unit tests", hor_grid='h', z_grid=z_grid(n:n), &
                       t_grid='1')
  enddo
  call create_MOM_file(io, filename, vars, size(names), fields, SINGLE_FILE, G=fx%G, GV=fx%GV)
  do n=1,size(names)
    nk = fx%GV%ke ; if (z_grid(n:n) == 'i') nk = fx%GV%ke + 1
    b = a(:,:,1:nk,n)
    call MOM_write_field(io, fields(n), fx%G%Domain, b)
  enddo
  call io%close()
end subroutine write_grid_file

!> The mixed layer depth of the Rossby front at a latitude [m].  The mixed layer depth varies as a half sine
!! between 0.25 and 0.75 of the 1000 m depth across the middle half of the domain, and is constant further out.
real function hml_m(G, lat_km)
  type(ocean_grid_type), intent(in) :: G !< The grid
  real,                  intent(in) :: lat_km !< The latitude [km]
  real :: yp ! The position across the front, from -pi/2 to pi/2 [nondim]

  yp = ((lat_km - G%south_lat) / G%len_lat) - 0.5
  yp = pi * max(-0.5, min(0.5, yp / 0.5))
  hml_m = 1000.0 * (0.5 + 0.25*sin(yp))
end function hml_m

!> In a Boussinesq model the free surface of the Rossby front is displaced by eta = -(alpha / 2) Tz Dml^2 so that the
!! pressure at the bottom does not depend on the mixed layer depth, where alpha = 0.2 / rho0 is the density
!! derivative with respect to temperature divided by the reference density and Tz = T_range / D is the stratification;
!! the layers share the resulting column depth D + eta equally.  Without the Boussinesq approximation the columns
!! all have the same mass, so the layers are all D / 5 thick.  The layer and z* coordinates give the same answers.
subroutine test_rossby_thickness(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  real, allocatable :: h(:,:,:) ! Layer thicknesses [H ~> m or kg m-2]
  real :: eta, dml, rho0, want ! The surface displacement [m], mixed layer depth [m], density [kg m-3], thickness [m]
  integer :: i, j, k, n
  character(len=60) :: coord

  do n=1,2
    coord = 'REGRIDDING_COORDINATE_MODE = "ZSTAR"' ; if (n==2) coord = 'REGRIDDING_COORDINATE_MODE = "LAYER"'
    call test_fixture_init(fx, "user_init3_rossby_h", [character(len=60) :: 'T_RANGE = 20.0', coord])
    call alloc3(fx%G, fx%GV, h, unset)
    call Rossby_front_initialize_thickness(h, fx%G, fx%GV, fx%US, fx%PF, .true.)
    call check(error, untouched(h, fx%G, fx%GV%ke), more="Rossby front: just_read leaves the thicknesses alone")
    call Rossby_front_initialize_thickness(h, fx%G, fx%GV, fx%US, fx%PF, .false.)
    rho0 = fx%GV%Rho0 * fx%US%R_to_kg_m3
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      dml = hml_m(fx%G, fx%G%geoLatT(i,j))
      eta = -(0.2/rho0) * (20.0/1000.0) * 0.5 * dml**2
      do k=1,5
        want = 200.0 + eta/5.0
        if (.not.fx%GV%Boussinesq) want = 200.0
        call check_pt(error, h(i,j,k)*fx%GV%H_to_m, want, 1.0e-12, &
                      "Rossby front: layer thickness [m]")
      enddo
    enddo ; enddo
    call test_fixture_end(fx)
  enddo
end subroutine test_rossby_thickness

!> The temperature of the Rossby front is T_ref + (T_range / D) min(z, -Dml), so that it is uniform, with the value at
!! the base of the mixed layer, in the mixed layer and linear below it, with a gradient T_range / D, so that adjacent
!! layers below the mixed layer differ by T_range h / D = 4 degC for 200 m layers.  The salinity is the reference
!! salinity.  The routine places the middle of layer k at z = -(k + 1/2) h instead of -(k - 1/2) h, so the absolute
!! temperatures of the layers below the mixed layer are not checked, only the differences and the mixed layer value.
subroutine test_rossby_ts(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  real, allocatable :: h(:,:,:) ! Layer thicknesses [H ~> m or kg m-2]
  real, allocatable :: T(:,:,:), S(:,:,:) ! Temperature [C ~> degC] and salinity [S ~> ppt]
  real :: dml ! The mixed layer depth [m]
  integer :: i, j, k

  call test_fixture_init(fx, "user_init3_rossby_ts", [character(len=60) :: 'T_RANGE = 20.0', 'T_REF = 10.0', &
                         'S_REF = 34.0'])
  call alloc3(fx%G, fx%GV, h, 200.0*fx%GV%m_to_H) ; call alloc3(fx%G, fx%GV, T, unset)
  call alloc3(fx%G, fx%GV, S, unset)
  call Rossby_front_initialize_temperature_salinity(T, S, h, fx%G, fx%GV, fx%US, fx%PF, .true.)
  call check(error, untouched(T, fx%G, fx%GV%ke), more="Rossby front: just_read leaves T alone")
  call Rossby_front_initialize_temperature_salinity(T, S, h, fx%G, fx%GV, fx%US, fx%PF, .false.)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    dml = hml_m(fx%G, fx%G%geoLatT(i,j))
    do k=1,5
      call check_pt(error, S(i,j,k)*fx%US%S_to_ppt, 34.0, 1.0e-12, "Rossby front: salinity [ppt]")
    enddo
    call check_pt(error, (T(i,j,4) - T(i,j,5))*fx%US%C_to_degC, 4.0, 1.0e-12, &
                  "Rossby front: the temperature falls by T_range h / D per layer below the mixed layer [degC]")
    call check(error, T(i,j,1) >= T(i,j,2), more="Rossby front: the temperature does not increase downward")
    if (dml >= 500.0) then
      call check_pt(error, T(i,j,1)*fx%US%C_to_degC, 10.0 - (20.0/1000.0)*dml, 1.0e-12, &
                    "Rossby front: the temperature in a deep mixed layer is that at its base [degC]")
    endif
  enddo ; enddo
  call test_fixture_end(fx)
end subroutine test_rossby_ts

!> With a uniform Coriolis parameter f the velocity of the Rossby front is zero at and below the base of the mixed
!! layer and increases linearly above it, with a shear du/dz = g alpha_T (dT/dy) / (f rho0) where alpha_T is the
!! density derivative with respect to temperature (here -0.2 kg m-3 degC-1) and dT/dy = -(T_range / D) dDml/dy is the
!! meridional temperature gradient in the mixed layer.  This is the thermal wind relation f du/dz = (g / rho0) drho/dy.
!! The mixed layer depth gradient is also checked against a centered difference of the mixed layer depth.  The mixed
!! layer is flat, so the velocity is zero, in the rows 100 km from the center, where it is at its limits, and the
!! front is in the central row.  As in the temperature test, the depths of the layers in the routine are one layer
!! deeper than those of the layer centers, so the absolute velocities are not checked.
subroutine test_rossby_velocity(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  real, allocatable :: h(:,:,:) ! Layer thicknesses [H ~> m or kg m-2]
  real, allocatable :: u(:,:,:), v(:,:,:) ! The velocities [L T-1 ~> m s-1]
  real, allocatable :: f_old(:,:) ! The previous Coriolis parameter [T-1 ~> s-1]
  real :: f_mks, g_mks, rho0 ! The Coriolis parameter [s-1], gravity [m s-2] and the reference density [kg m-3]
  real :: dml, dhdy, ty, ty_fd, zc ! The mixed layer depth [m], its gradient [m m-1], the temperature gradient and
                                   ! its finite difference [degC m-1], and the expected shear [s-1]
  integer :: i, j, k

  call test_fixture_init(fx, "user_init3_rossby_u", [character(len=60) :: 'T_RANGE = 20.0', 'T_REF = 10.0'])
  allocate(f_old, source=fx%G%CoriolisBu)
  f_mks = 1.0e-4 ; fx%G%CoriolisBu(:,:) = f_mks * fx%US%T_to_s
  g_mks = fx%GV%g_Earth * fx%US%L_T_to_m_s**2 * fx%US%m_to_Z ; rho0 = fx%GV%Rho0 * fx%US%R_to_kg_m3
  call alloc3(fx%G, fx%GV, h, 200.0*fx%GV%m_to_H)
  allocate(u(fx%G%IsdB:fx%G%IedB, fx%G%jsd:fx%G%jed, 5), source=unset)
  allocate(v(fx%G%isd:fx%G%ied, fx%G%JsdB:fx%G%JedB, 5), source=unset)
  call Rossby_front_initialize_velocity(u, v, h, fx%G, fx%GV, fx%US, fx%PF, .true.)
  call check(error, all(u(fx%G%isc:fx%G%iec-1,fx%G%jsc:fx%G%jec,:) == unset), &
             more="Rossby front: just_read leaves u alone")
  call Rossby_front_initialize_velocity(u, v, h, fx%G, fx%GV, fx%US, fx%PF, .false.)
  call check(error, all(v(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:) == 0.0), more="Rossby front: v is zero")
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec-1
    dml = hml_m(fx%G, fx%G%geoLatCu(i,j))
    dhdy = 0.25*1000.0 * (pi / (0.5 * 1000.0*fx%G%len_lat)) * &
           cos(pi * max(-0.5, min(0.5, (((fx%G%geoLatCu(i,j) - fx%G%south_lat)/fx%G%len_lat) - 0.5) / 0.5)))
    ty = -(20.0/1000.0) * dhdy
    ty_fd = -(20.0/1000.0) * (hml_m(fx%G, fx%G%geoLatCu(i,j) + 1.0e-3) - hml_m(fx%G, fx%G%geoLatCu(i,j) - 1.0e-3)) / 2.0
    ! The latitudes differ by 2e-3 km, which is 2 m, so the difference is divided by 2 for the gradient per m.
    call check_pt(error, ty_fd, ty, 1.0e-6, &
                  "Rossby front: the analytic mixed layer gradient matches a centered difference [degC m-1]", &
                  scale=1.0e-12)
    do k=4,5
      call check_pt(error, u(i,j,k)*fx%US%L_T_to_m_s, 0.0, 1.0e-12, &
          "Rossby front: u is zero below the mixed layer [m s-1]")
    enddo
    if (abs(ty) > 1.0e-9) then
      zc = (g_mks / (f_mks*rho0)) * (-0.2*ty)
      call check_pt(error, (u(i,j,1) - u(i,j,2))*fx%US%L_T_to_m_s / 200.0, zc, 1.0e-9, &
                    "Rossby front: the shear within the mixed layer is g (drho/dy) / (f rho0) [s-1]", scale=1.0e-6)
    else
      call check_pt(error, u(i,j,1)*fx%US%L_T_to_m_s, 0.0, 1.0e-12, &
                    "Rossby front: u is zero where the mixed layer is flat [m s-1]")
    endif
  enddo ; enddo
  fx%G%CoriolisBu(:,:) = f_old(:,:)
  call test_fixture_end(fx)
end subroutine test_rossby_velocity

!> The baroclinic zone temperature is T_ref + dTdz z + dTdx x + dT fn(x / L_zone), where x is the distance east of the
!! center of the domain, z the depth of the middle of a layer and fn(s) = sin(pi s / 2) for |s| < 1 and +-1 outside,
!! and the salinity has the same form.  With a zero zone width fn is the sign of x, and by default the width is half
!! the length of the domain in y, 150 km.
subroutine test_bcz(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  real, allocatable :: h(:,:,:), depth(:,:) ! Layer thicknesses and the depth [Z ~> m]
  real, allocatable :: T(:,:,:), S(:,:,:) ! Temperature [C ~> degC] and salinity [S ~> ppt]
  real :: x, zc, fn, lz ! The distance east of the center [km], depth of a layer center [m], the shape function and
                        ! the zone width [km]
  integer :: i, j, k, n
  character(len=60) :: zone_line ! The line that sets the width of the zone, or another parameter if it is default

  do n=1,3
    select case (n)
      case (1) ; lz = 100.0 ; zone_line = 'L_ZONE = 100.0'
      case (2) ; lz = 0.0 ; zone_line = 'L_ZONE = 0.0'
      case default ; lz = 150.0 ; zone_line = 'DSDX = 0.0005'
    end select
    if (n < 3) then
      call test_fixture_init(fx, "user_init3_bcz", [character(len=60) :: 'BCZIC%', 'T_REF = 10.0', 'DTDZ = 0.01', &
                             'DELTA_T = 2.0', 'DTDX = 0.001', 'S_REF = 34.0', 'DSDZ = 0.002', 'DELTA_S = -1.0', &
                             'DSDX = 0.0005', zone_line, '%BCZIC'])
    else
      ! The default zone width is half of the length of the domain in y, 150 km.
      call test_fixture_init(fx, "user_init3_bcz_default", [character(len=60) :: 'BCZIC%', 'T_REF = 10.0', &
                             'DTDZ = 0.01', 'DELTA_T = 2.0', 'DTDX = 0.001', 'S_REF = 34.0', 'DSDZ = 0.002', &
                             'DELTA_S = -1.0', zone_line, '%BCZIC'])
    endif
    call alloc3(fx%G, fx%GV, h, 200.0*fx%US%m_to_Z) ; call alloc2(fx%G, depth, 1000.0*fx%US%m_to_Z)
    call alloc3(fx%G, fx%GV, T, unset) ; call alloc3(fx%G, fx%GV, S, unset)
    call baroclinic_zone_init_temperature_salinity(T, S, h, depth, fx%G, fx%GV, fx%US, fx%PF, .true.)
    call check(error, untouched(T, fx%G, fx%GV%ke) .and. untouched(S, fx%G, fx%GV%ke), &
               more="baroclinic zone: just_read leaves T and S alone")
    call baroclinic_zone_init_temperature_salinity(T, S, h, depth, fx%G, fx%GV, fx%US, fx%PF, .false.)
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      x = fx%G%geoLonT(i,j) - (fx%G%west_lon + 0.5*fx%G%len_lon)
      if (lz /= 0.0) then ; fn = sin(0.5*pi*min(1.0, max(-1.0, x/lz))) ; else ; fn = sign(1.0, x) ; endif
      do k=1,5
        zc = -200.0*(real(k) - 0.5)
        call check_pt(error, T(i,j,k)*fx%US%C_to_degC, 10.0 + 0.01*zc + 0.001*x + 2.0*fn, 1.0e-12, &
                      "baroclinic zone: temperature [degC]")
        call check_pt(error, S(i,j,k)*fx%US%S_to_ppt, 34.0 + 0.002*zc + 0.0005*x - 1.0*fn, 1.0e-12, &
                      "baroclinic zone: salinity [ppt]")
      enddo
    enddo ; enddo
    call test_fixture_end(fx)
  enddo
end subroutine test_bcz

!> The circle OBC thickness is uniform, 200 m per layer, except for a cosine bell of radius DISK_RADIUS at the center
!! of the domain, which removes (1 + cos(pi r / R)) / 2 * A (2 k - nz) from layer k, with A the amplitude, so that
!! upper layers thicken, the lowest layers thin, and the total depth changes by A (1 + cos) / 2 sum(2 k - nz) with
!! the sum of 2 k - nz over the layers equal to nz for 5 layers.
subroutine test_circle_obcs(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  real, allocatable :: h(:,:,:), depth(:,:) ! Layer thicknesses and the depth [Z ~> m]
  real :: r, bell ! The distance from the center in disk radii [nondim] and the bell shape [nondim]
  integer :: i, j, k

  call test_fixture_init(fx, "user_init3_circle", [character(len=60) :: 'DISK_RADIUS = 150.0', &
                         'DISK_X_OFFSET = 0.0', 'DISK_IC_AMPLITUDE = 4.0'])
  call alloc3(fx%G, fx%GV, h, unset) ; call alloc2(fx%G, depth, 1000.0*fx%US%m_to_Z)
  call circle_obcs_initialize_thickness(h, depth, fx%G, fx%GV, fx%US, fx%PF, .true.)
  call check(error, untouched(h, fx%G, fx%GV%ke), more="circle OBC: just_read leaves the thicknesses alone")
  call circle_obcs_initialize_thickness(h, depth, fx%G, fx%GV, fx%US, fx%PF, .false.)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    r = min(1.0, sqrt(fx%G%geoLonT(i,j)**2 + fx%G%geoLatT(i,j)**2) / 150.0)
    bell = 0.5*(1.0 + cos(pi*r))
    do k=1,5
      call check_pt(error, h(i,j,k)*fx%US%Z_to_m, 200.0 - bell*4.0*real(2*k-5), 1.0e-12, &
                    "circle OBC: layer thickness [m]")
    enddo
    call check_pt(error, sum(h(i,j,:))*fx%US%Z_to_m, 1000.0 - bell*4.0*5.0, 1.0e-12, &
                  "circle OBC: the column thins by the sum of the layer anomalies [m]")
  enddo ; enddo
  call check_pt(error, h(fx%G%isc+1,fx%G%jsc+1,1)*fx%US%Z_to_m, h(fx%G%isc+2,fx%G%jsc+1,1)*fx%US%Z_to_m, 1.0e-12, &
                "circle OBC: the anomaly is symmetric about the center [m]")
  call check(error, h(fx%G%isc,fx%G%jsc,3) == h(fx%G%iec,fx%G%jec,3), &
             more="circle OBC: the same distance from the center, outside the disk, gives the same thickness")
  call test_fixture_end(fx)
end subroutine test_circle_obcs

!> The soliton thickness is (0.25 v4 (6 y^2 + 3) exp(-y^2/2) + D) / nz, with the amplitude v4 = D 0.771 k^2
!! (2 e^(-k x) / (1 + e^(-2 k x)))^2 = D 0.771 k^2 sech(k x)^2 * 4, k = 0.395, and x and y in equatorial deformation
!! radii sqrt(c / beta), c = sqrt(g D).  It is symmetric in y.  The zonal velocity is
!! 0.25 u4 (6 y^2 - 9) exp(-y^2/2) with the amplitude u4 the same function of x scaled by c instead of D, and the
!! meridional velocity is not checked: the routine does not apply the nondimensionalizing factor to the positions of
!! v, so exp(-y^2/2) with y in km underflows and v is exactly zero (a suspected bug, left out of the tests).
subroutine test_soliton(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  real, allocatable :: h(:,:,:), depth(:,:) ! Layer thicknesses and the depth [Z ~> m]
  real, allocatable :: u(:,:,:), v(:,:,:) ! The velocities [L T-1 ~> m s-1]
  real :: cg, leq, x, y, v3, v4, x0, want ! The wave speed [m s-1], deformation radius [m], nondimensional positions
                                           ! and amplitude factors, and an expected value
  real :: beta ! The meridional gradient of the Coriolis parameter [m-1 s-1]
  integer :: i, j, k

  beta = 1.0e-9
  call test_fixture_init(fx, "user_init3_soliton", [character(len=60) :: 'BETA = 1.0e-9'])
  cg = sqrt(fx%GV%g_Earth * fx%US%L_T_to_m_s**2 * fx%US%m_to_Z * 1000.0)
  leq = sqrt(cg / beta)
  x0 = 2.0*fx%G%len_lon/3.0
  call alloc3(fx%G, fx%GV, h, unset) ; call alloc2(fx%G, depth, 1000.0*fx%US%m_to_Z)
  call soliton_initialize_thickness(h, depth, fx%G, fx%GV, fx%US, fx%PF, .true.)
  call check(error, untouched(h, fx%G, fx%GV%ke), more="soliton: just_read leaves the thicknesses alone")
  call soliton_initialize_thickness(h, depth, fx%G, fx%GV, fx%US, fx%PF, .false.)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    x = 1000.0*(fx%G%geoLonT(i,j) - x0) / leq ; y = 1000.0*fx%G%geoLatT(i,j) / leq
    v3 = exp(-0.395*x) ; v4 = 1000.0*0.771*0.395**2 * (2.0*v3/(1.0 + v3**2))**2
    want = (0.25*v4*(6.0*y**2 + 3.0)*exp(-0.5*y**2) + 1000.0) / 5.0
    do k=1,5
      call check_pt(error, h(i,j,k)*fx%US%Z_to_m, want, 1.0e-12, "soliton: layer thickness [m]")
    enddo
  enddo ; enddo
  call check_pt(error, h(fx%G%isc+1,fx%G%jsc,2)*fx%US%Z_to_m, h(fx%G%isc+1,fx%G%jec,2)*fx%US%Z_to_m, 1.0e-12, &
                "soliton: thickness is symmetric about the equator [m]")

  allocate(u(fx%G%IsdB:fx%G%IedB, fx%G%jsd:fx%G%jed, 5), source=unset)
  allocate(v(fx%G%isd:fx%G%ied, fx%G%JsdB:fx%G%JedB, 5), source=unset)
  call soliton_initialize_velocity(u, v, fx%G, fx%GV, fx%US, fx%PF, .true.)
  call check(error, all(u(fx%G%isc:fx%G%iec-1,fx%G%jsc:fx%G%jec,:) == unset), more="soliton: just_read leaves u alone")
  call soliton_initialize_velocity(u, v, fx%G, fx%GV, fx%US, fx%PF, .false.)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec-1
    x = 1000.0*(0.5*(fx%G%geoLonT(i,j) + fx%G%geoLonT(i+1,j)) - x0) / leq
    y = 1000.0*0.5*(fx%G%geoLatT(i,j) + fx%G%geoLatT(i+1,j)) / leq
    v3 = exp(-0.395*x) ; v4 = cg*0.771*0.395**2 * (2.0*v3/(1.0 + v3**2))**2
    want = 0.25*v4*(6.0*y**2 - 9.0)*exp(-0.5*y**2)
    call check_pt(error, u(i,j,2)*fx%US%L_T_to_m_s, want, 1.0e-12, "soliton: zonal velocity [m s-1]")
  enddo ; enddo
  call test_fixture_end(fx)
end subroutine test_soliton

!> In z* coordinates the adjustment thicknesses are uniform, 200 m, the salinity is the reference salinity plus the
!! front, deltaS (1 - sin(pi x / 2)) / 2 with x the distance from the center of the domain (200 km) in units of
!! the front width (clipped to -1 to 1), plus a linear stratification of -delta_S_strat / D, and the temperature is
!! a triangular function of salinity that peaks at 0.4 times the salinity range (0.8 with a range of 2).
subroutine test_adjustment_zstar(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  real, allocatable :: h(:,:,:), depth(:,:) ! Layer thicknesses and the depth [Z ~> m]
  real, allocatable :: T(:,:,:), S(:,:,:) ! Temperature [C ~> degC] and salinity [S ~> ppt]
  real :: x, ds, s_want, t_want ! The position across the front [nondim], the salinity anomaly and the expected S, T
  integer :: i, j, k

  call test_fixture_init(fx, "user_init3_adj_z", [character(len=60) :: 'REGRIDDING_COORDINATE_MODE = "ZSTAR"', &
                         'ADJUSTMENT_WIDTH = 400.0', 'DELTA_S_STRAT = 2.0', 'ADJUSTMENT_DELTAS = 1.0', &
                         'T_REF = 10.0', 'S_REF = 0.0', 'S_RANGE = 2.0', 'T_RANGE = 1.0'])
  call alloc3(fx%G, fx%GV, h, unset) ; call alloc2(fx%G, depth, 1000.0*fx%US%m_to_Z)
  call adjustment_initialize_thickness(h, fx%G, fx%GV, fx%US, fx%PF, .true.)
  call check(error, untouched(h, fx%G, fx%GV%ke), more="adjustment: just_read leaves the thicknesses alone")
  call adjustment_initialize_thickness(h, fx%G, fx%GV, fx%US, fx%PF, .false.)
  do k=1,5
    call check_pt(error, h(fx%G%isc+1,fx%G%jsc+1,k)*fx%US%Z_to_m, 200.0, 1.0e-12, "adjustment z*: thickness [m]")
  enddo
  call alloc3(fx%G, fx%GV, T, unset) ; call alloc3(fx%G, fx%GV, S, unset)
  call adjustment_initialize_temperature_salinity(T, S, h, depth, fx%G, fx%GV, fx%US, fx%PF, .true.)
  call check(error, untouched(T, fx%G, fx%GV%ke) .and. untouched(S, fx%G, fx%GV%ke), &
             more="adjustment: just_read leaves T and S alone")
  call adjustment_initialize_temperature_salinity(T, S, h, depth, fx%G, fx%GV, fx%US, fx%PF, .false.)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    x = min(1.0, max(-1.0, (fx%G%geoLonT(i,j) - 0.5*fx%G%len_lon) / 400.0))
    ds = 1.0 * 0.5 * (1.0 - sin(0.5*pi*x))
    do k=1,5
      s_want = ds + (-2.0/1000.0)*(-200.0*(real(k) - 0.5))
      t_want = 1.0 * (1.0 - min(1.0, abs(s_want - 0.8)/2.0*10.0))
      call check_pt(error, S(i,j,k)*fx%US%S_to_ppt, s_want, 1.0e-12, "adjustment z*: salinity [ppt]")
      call check_pt(error, T(i,j,k)*fx%US%C_to_degC, t_want, 1.0e-10, "adjustment z*: temperature [degC]")
    enddo
  enddo ; enddo
  call check(error, any(T(fx%G%isc:fx%G%iec,fx%G%jsc,:) > 0.5*fx%US%degC_to_C), &
             more="adjustment z*: the temperature reaches its peak where the salinity is at the center value")
  call test_fixture_end(fx)

  ! In layer coordinates the salinity is uniform in each layer and increases linearly with depth by the range.
  call test_fixture_init(fx, "user_init3_adj_l", [character(len=60) :: 'REGRIDDING_COORDINATE_MODE = "LAYER"', &
                         'ADJUSTMENT_WIDTH = 400.0', 'DELTA_S_STRAT = 2.0', 'ADJUSTMENT_DELTAS = 1.0', &
                         'T_REF = 10.0', 'S_REF = 33.0', 'S_RANGE = 2.0'])
  T(:,:,:) = unset ; S(:,:,:) = unset
  call adjustment_initialize_temperature_salinity(T, S, h, depth, fx%G, fx%GV, fx%US, fx%PF, .false.)
  do k=1,5
    call check_pt(error, S(fx%G%isc,fx%G%jsc+1,k)*fx%US%S_to_ppt, 33.0 + 2.0*(real(k) - 0.5)/5.0, 1.0e-12, &
                  "adjustment layer: salinity of a layer [ppt]")
    call check_pt(error, T(fx%G%isc,fx%G%jsc+1,k)*fx%US%C_to_degC, 0.0, 1.0e-12, &
                  "adjustment layer: temperature is zero [degC]")
  enddo
  call test_fixture_end(fx)
end subroutine test_adjustment_zstar

!> In layer coordinates the interface between layers k - 1 and k is where the density of the salinity profile, 0.8
!! (S_ref + deltaS_local + dS/dz z) kg m-3 with the front displaced by a meandering that adds
!! amp sin(2 pi (0.125 + y / L)) + asym sin(pi clip(2 (y - 150) / W)) to x, equals the mean of the densities of the
!! two layers (less 1000 kg m-3).  Interfaces that are not clipped to the surface or bottom, or squeezed by the
!! minimum thickness, are checked this way, and every column adds up to the depth.
subroutine test_adjustment_layer(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  real, allocatable :: h(:,:,:) ! Layer thicknesses [Z ~> m]
  real :: rlay_old(5) ! The previous layer densities [R ~> kg m-3]
  real :: rlay(5) ! The layer densities [kg m-3]
  real :: eta, x, ds, y_lat, lat, yy ! An interface height [m], the front position and anomaly, the front shift
                                      ! [km], a latitude [km] and a clipped position across the front [nondim]
  integer :: i, j, k, n, n_checked
  character(len=60) :: wave_lines(3)

  rlay = 1028.2 + 0.4*[0.0, 1.0, 2.0, 3.0, 4.0]
  n_checked = 0
  do n=1,2
    wave_lines(:) = 'FRONT_WAVE_LENGTH = 0.0'
    if (n == 2) wave_lines(:) = [character(len=60) :: 'FRONT_WAVE_AMP = 20.0', 'FRONT_WAVE_LENGTH = 300.0', &
                                 'FRONT_WAVE_ASYM = 10.0']
    if (n == 1) wave_lines(2:3) = [character(len=60) :: 'FRONT_WAVE_AMP = 0.0', 'FRONT_WAVE_ASYM = 0.0']
    call test_fixture_init(fx, "user_init3_adj_h", [character(len=60) :: 'REGRIDDING_COORDINATE_MODE = "LAYER"', &
                           'ADJUSTMENT_WIDTH = 400.0', 'DELTA_S_STRAT = 2.0', 'ADJUSTMENT_DELTAS = 1.0', &
                           'S_REF = 35.0', 'DRHO_DS = 0.8', wave_lines])
    rlay_old(:) = fx%GV%Rlay(:)
    fx%GV%Rlay(:) = rlay(:) * fx%US%kg_m3_to_R
    call alloc3(fx%G, fx%GV, h, unset)
    call adjustment_initialize_thickness(h, fx%G, fx%GV, fx%US, fx%PF, .false.)
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      ! Layers that are squeezed to the minimum thickness, 1 mm, can add up to 4 mm to the depth.
      call check_real(error, sum(h(i,j,:))*fx%US%Z_to_m, 1000.0, thr=4.1e-3, &
                      more="adjustment layer: column adds up to the depth, to within the minimum thicknesses [m]")
      ! Without a wave the front is straight, and with one it is displaced by the sum of a sinusoid with the wave
      ! length and an asymmetric term that is a sine of the clipped distance from the center.
      y_lat = 0.0
      lat = fx%G%geoLatT(i,j)
      if (n == 2) then
        yy = min(1.0, max(-1.0, 2.0*(lat - 0.5*fx%G%len_lat)/400.0))
        y_lat = 20.0*sin((0.125 + lat/300.0)*2.0*pi) + 10.0*sin(yy*pi)
      endif
      x = min(1.0, max(-1.0, ((fx%G%geoLonT(i,j) - 0.5*fx%G%len_lon) + y_lat)/400.0))
      ds = 1.0 * 0.5 * (1.0 - sin(0.5*pi*x))
      eta = 0.0
      do k=1,4
        eta = eta - h(i,j,k)*fx%US%Z_to_m
        if ((eta > -990.0) .and. (eta < -10.0) .and. (h(i,j,k) > fx%US%m_to_Z) .and. (h(i,j,k+1) > fx%US%m_to_Z)) then
          ! A minimum thickness of 1 mm displaces an interface by up to 4 mm, or 6.4e-6 kg m-3 in the density.
          call check_real(error, 0.8*(35.0 + ds + (-2.0/1000.0)*eta), 0.5*(rlay(k) + rlay(k+1)) - 1000.0, thr=1.0e-5, &
                          more="adjustment layer: the density at an interface is the mean of the layers' [kg m-3]")
          n_checked = n_checked + 1
        endif
      enddo
    enddo ; enddo
    fx%GV%Rlay(:) = rlay_old(:)
    call test_fixture_end(fx)
  enddo
  call check(error, n_checked > 8, more="adjustment layer: many interfaces were inside the water column")
end subroutine test_adjustment_layer

!> The SCM CVMix profiles are uniform in the upper layer, whose depth is the mixed layer depth, and below it change
!! linearly with depth, at dT/dz = SCM_L2_DTDZ and dS/dz = SCM_L2_DSDZ from the values SCM_L2_TEMP and SCM_L2_SALT at
!! the base of the mixed layer, with the temperature not falling below SCM_L2_MINTEMP.  With a 300 m temperature mixed
!! layer and 500 m salinity mixed layer, the layer centers at 100, 300, ... 900 m are 0, 0, 200, 400 and 600 m
!! below it for temperature and 0, 0, 0, 200 and 400 m below it for salinity.
subroutine test_scm_ts(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  real, allocatable :: h(:,:,:) ! Layer thicknesses [Z ~> m]
  real, allocatable :: T(:,:,:), S(:,:,:) ! Temperature [C ~> degC] and salinity [S ~> ppt]
  real :: want_t(5), want_s(5) ! The expected temperature [degC] and salinity [ppt]
  integer :: k

  call test_fixture_init(fx, "user_init3_scm", [character(len=60) :: 'SCM_TEMP_MLD = 300.0', 'SCM_SALT_MLD = 500.0', &
                         'SCM_L2_TEMP = 15.0', 'SCM_L2_SALT = 34.0', 'SCM_L2_DTDZ = 0.01', 'SCM_L2_DSDZ = -0.001', &
                         'SCM_L2_MINTEMP = 12.0'])
  call alloc3(fx%G, fx%GV, h, 200.0*fx%US%m_to_Z) ; call alloc3(fx%G, fx%GV, T, unset)
  call alloc3(fx%G, fx%GV, S, unset)
  call SCM_CVMix_tests_TS_init(T, S, h, fx%G, fx%GV, fx%US, fx%PF, .true.)
  call check(error, untouched(T, fx%G, fx%GV%ke) .and. untouched(S, fx%G, fx%GV%ke), &
             more="SCM CVMix: just_read leaves T and S alone")
  call SCM_CVMix_tests_TS_init(T, S, h, fx%G, fx%GV, fx%US, fx%PF, .false.)
  want_t = [15.0, 15.0, 15.0 + 0.01*(-200.0), 15.0 + 0.01*(-400.0), 15.0 + 0.01*(-600.0)]
  want_t = max(12.0, want_t)
  want_s = [34.0, 34.0, 34.0, 34.0 + (-0.001)*(-200.0), 34.0 + (-0.001)*(-400.0)]
  do k=1,5
    call check_pt(error, T(fx%G%isc+1,fx%G%jsc,k)*fx%US%C_to_degC, want_t(k), 1.0e-12, "SCM CVMix: temperature [degC]")
    call check_pt(error, S(fx%G%iec,fx%G%jec,k)*fx%US%S_to_ppt, want_s(k), 1.0e-12, "SCM CVMix: salinity [ppt]")
  enddo
  call test_fixture_end(fx)
end subroutine test_scm_ts

!> The BFB layer densities go linearly from the density at the SST of the southern edge, 20 degC, to that at the
!! bottom temperature, 5 degC, with a linear equation of state of density 1000 + 0.8 S - 0.2 T, at 35 ppt: 1024 to
!! 1027 kg m-3 in 5 layers, so 0.75 kg m-3 apart.  The reduced gravity is g in the top layer, and below that
!! g (drho) / rho0 in the Boussinesq case or g drho / (mean density) otherwise.
subroutine test_bfb_coord(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  real :: Rlay(5), g_prime(6) ! The layer densities [R ~> kg m-3] and reduced gravities [L2 Z-1 T-2 ~> m s-2]
  real :: g_mks, want ! Gravity [m s-2] and an expected reduced gravity [m s-2]
  integer :: k

  call test_fixture_init(fx, "user_init3_bfb_coord")
  g_prime(:) = unset
  call BFB_set_coord(Rlay, g_prime, fx%GV, fx%US, fx%PF)
  g_mks = fx%GV%g_Earth * fx%US%L_T_to_m_s**2 * fx%US%m_to_Z
  do k=1,5
    call check_pt(error, Rlay(k)*fx%US%R_to_kg_m3, 1024.0 + 0.75*real(k-1), 1.0e-12, "BFB: layer density [kg m-3]")
    if (k == 1) then
      want = g_mks
    elseif (fx%GV%Boussinesq) then
      want = 0.75 * g_mks / (fx%GV%Rho0*fx%US%R_to_kg_m3)
    else
      want = g_mks * 0.75 / (1024.0 + 0.75*(real(k) - 1.5))
    endif
    call check_pt(error, g_prime(k)*fx%US%L_T_to_m_s**2*fx%US%m_to_Z, want, 1.0e-12, "BFB: reduced gravity [m s-2]")
  enddo
  call test_fixture_end(fx)
end subroutine test_bfb_coord

!> The BFB sponge damps at the full rate, 1 / (1 day), within 2 degrees of the southern boundary and the rate
!! decreases linearly to zero over the next 2 degrees.  With the latitudes of two rows temporarily set to 1 and 3
!! degrees north of the southern edge, these have damping rates of 1 and 1/2 per day, and the third row is outside the
!! sponge.  The target interfaces are the uniform resting ones, -200 (k - 1) m.
subroutine test_bfb_sponge(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(thermo_var_ptrs) :: tv ! The thermodynamics structure
  type(sponge_CS), pointer :: CSp => NULL() ! The sponge
  real, allocatable :: h(:,:,:), depth(:,:) ! Layer thicknesses [H ~> m or kg m-2] and the depth [Z ~> m]
  real, allocatable :: lat_old(:,:) ! The previous latitudes [degrees_N] or [km]
  integer :: c, k

  call test_fixture_init(fx, "user_init3_bfb_sponge", [character(len=60) :: 'SPONGE = True'])
  allocate(lat_old, source=fx%G%geoLatT)
  fx%G%geoLatT(:,fx%G%jsc) = fx%G%south_lat + 1.0
  fx%G%geoLatT(:,fx%G%jsc+1) = fx%G%south_lat + 3.0
  fx%G%geoLatT(:,fx%G%jsc+2) = fx%G%south_lat + 6.0
  call alloc3(fx%G, fx%GV, h, 200.0*fx%GV%m_to_H) ; call alloc2(fx%G, depth, 1000.0*fx%US%m_to_Z)
  call BFB_initialize_sponges_southonly(fx%G, fx%GV, fx%US, .false., tv, depth, fx%PF, CSp, h)
  call check(error, associated(CSp), more="BFB sponge: the sponge is set up")
  if (associated(CSp)) then
    call check(error, CSp%num_col, 8, more="BFB sponge: two rows of four columns are in the sponge")
    do c=1,CSp%num_col
      if (CSp%col_j(c) == fx%G%jsc) then
        call check_pt(error, CSp%Iresttime_col(c)*fx%US%s_to_T*86400.0, 1.0, 1.0e-12, &
                      "BFB sponge: the rate within 2 degrees is 1 per day [day-1]")
      else
        call check_pt(error, CSp%Iresttime_col(c)*fx%US%s_to_T*86400.0, 0.5, 1.0e-12, &
                      "BFB sponge: the rate halfway down the ramp is 1/2 per day [day-1]")
      endif
      do k=1,6
        call check_pt(error, CSp%Ref_eta(k,c)*fx%US%Z_to_m, -200.0*real(k-1), 1.0e-12, &
                      "BFB sponge: target interface height [m]")
      enddo
    enddo
  endif
  fx%G%geoLatT(:,:) = lat_old(:,:)
  call test_fixture_end(fx)
end subroutine test_bfb_sponge

!> The RGC sponge restores toward the state in a file at a rate that increases linearly from zero to 1 / RGC_TNUDG
!! over the last LENSPONGE of the domain.  The routine compares the longitude with the sponge length from the western
!! edge at zero, so the longitudes are temporarily shifted by 200 km, which puts the cell centers at 50, 150, 250
!! and 350 km, and with a 100 km sponge on a 400 km domain only the last column (350 km, half way down the ramp: 0.5
!! / TNUDG) has a sponge.  The targets are those in the file, temperature 4 + k, salinity 30 + k / 10 and layer
!! thickness 200 m, or in layer mode interface heights of -200 (k - 1) m.
subroutine test_rgc_sponge(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(thermo_var_ptrs) :: tv ! The thermodynamics structure
  type(sponge_CS), pointer :: CSp => NULL() ! The layer-mode sponge
  type(ALE_sponge_CS), pointer :: ACSp => NULL() ! The ALE sponge
  real, allocatable :: a(:,:,:,:) ! The fields written to the file [various]
  real, allocatable :: depth(:,:) ! The bottom depth [Z ~> m]
  real, allocatable, target :: u(:,:,:), v(:,:,:) ! The velocities [L T-1 ~> m s-1]
  real, allocatable :: lon_old(:,:) ! The previous longitudes [km]
  integer :: k, n, c

  do n=1,2
    call test_fixture_init(fx, "user_init3_rgc", [character(len=60) :: 'RGC_TNUDG = 2.0', 'LENSPONGE = 100.0', &
                           'RGC_SPONGE_FILE = "user_init3_rgc.nc"', 'SPONGE_UV = True', 'SPONGE = True'])
    allocate(a(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 6, 4), source=0.0)
    do k=1,6
      a(:,:,k,1) = 4.0 + real(k) ; a(:,:,k,2) = 30.0 + 0.1*real(k) ; a(:,:,k,3) = 200.0 ; a(:,:,k,4) = -200.0*real(k-1)
    enddo
    call write_grid_file(fx, "user_init3_rgc.nc", [character(len=8) :: "Temp", "Salt", "h", "eta"], "LLLi", a)
    allocate(tv%T(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5), source=0.0)
    allocate(tv%S(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5), source=0.0)
    allocate(u(fx%G%IsdB:fx%G%IedB, fx%G%jsd:fx%G%jed, 5), source=0.0)
    allocate(v(fx%G%isd:fx%G%ied, fx%G%JsdB:fx%G%JedB, 5), source=0.0)
    call alloc2(fx%G, depth, 1000.0*fx%US%m_to_Z)
    allocate(lon_old, source=fx%G%geoLonT)
    fx%G%geoLonT(:,:) = fx%G%geoLonT(:,:) + 200.0
    CSp => NULL() ; ACSp => NULL()
    call RGC_initialize_sponges(fx%G, fx%GV, fx%US, tv, u, v, depth, fx%PF, (n==1), CSp, ACSp)
    fx%G%geoLonT(:,:) = lon_old(:,:)
    if (n == 1) then
      call check(error, associated(ACSp), more="RGC sponge: the ALE sponge is allocated")
      if (associated(ACSp)) then
        call check(error, ACSp%num_col, 3, more="RGC sponge: only the last column of each row is in the sponge")
        do c=1,ACSp%num_col
          call check(error, ACSp%col_i(c), fx%G%iec, more="RGC sponge: the sponge column is the easternmost")
          call check_pt(error, ACSp%Iresttime_col(c)*fx%US%s_to_T*86400.0, 0.5/2.0, 1.0e-12, &
                        "RGC sponge: the rate is half 1 / (2 days) [day-1]")
          do k=1,5
            call check_pt(error, ACSp%Ref_val(1)%p(k,c)*fx%US%C_to_degC, 4.0 + real(k), 1.0e-12, &
                          "RGC sponge: temperature target [degC]")
            call check_pt(error, ACSp%Ref_val(2)%p(k,c)*fx%US%S_to_ppt, 30.0 + 0.1*real(k), 1.0e-12, &
                          "RGC sponge: salinity target [ppt]")
            call check_pt(error, ACSp%Ref_dz%p(k,c)*fx%US%Z_to_m, 200.0, 1.0e-12, &
                          "RGC sponge: target thickness [m]")
          enddo
        enddo
      endif
    else
      call check(error, associated(CSp), more="RGC sponge: the layer-mode sponge is allocated")
      if (associated(CSp)) then
        call check(error, CSp%num_col, 3, more="RGC layer sponge: only the last column of each row is in the sponge")
        do c=1,CSp%num_col
          call check_pt(error, CSp%Iresttime_col(c)*fx%US%s_to_T*86400.0, 0.5/2.0, 1.0e-12, &
                        "RGC layer sponge: the rate is half 1 / (2 days) [day-1]")
          do k=1,6
            call check_pt(error, CSp%Ref_eta(k,c)*fx%US%Z_to_m, -200.0*real(k-1), 1.0e-12, &
                          "RGC layer sponge: target interface height [m]")
          enddo
        enddo
      endif
    endif
    deallocate(a, lon_old, tv%T, tv%S, u, v)
    call test_fixture_end(fx)
  enddo
end subroutine test_rgc_sponge

!> The ISOMIP sponge damps the columns of the east end of the domain (longitudes between 790 and 800 km), with a
!! rate that ramps up linearly to 1 / (ISOMIP_TNUDG days) at 800 km.  With the ALE coordinates (sigma, z* and
!! density, which each give layers 200 m thick here) the targets have the thicknesses of the layers and the
!! temperature and salinity that are linear in depth between the surface and bottom values of the sponge,
!! evaluated at the middle of each layer.  In layer mode the targets are those of the file.
subroutine test_isomip_sponge(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamics structure
  type(sponge_CS), pointer :: CSp => NULL() ! The layer-mode sponge
  type(ALE_sponge_CS), pointer :: ACSp => NULL() ! The ALE sponge
  real, allocatable :: a(:,:,:,:) ! The fields written to the file [various]
  real, allocatable :: depth(:,:) ! The bottom depth [Z ~> m]
  real, allocatable :: lon_old(:,:) ! The previous longitudes [km]
  real :: rho_sur, rho_bot ! The densities of the surface and bottom values of the sponge [kg m-3]
  real :: frac ! The fraction of the full damping rate [nondim]
  real :: xi ! The height of the middle of a layer [m]
  character(len=8) :: mode(4) ! The vertical coordinate of each run
    real :: rlay_old(5) ! The previous layer densities [R ~> kg m-3]
  integer :: k, n, c

  mode = [character(len=8) :: "SIGMA", "ZSTAR", "RHO", "LAYER"]
  do n=1,4
    call test_fixture_init(fx, "user_init3_isomip_sp", [character(len=60) :: eos_params, &
        'SPONGE = True', 'ISOMIP_TNUDG = 2.0', 'ISOMIP_S_SUR_SPONGE = 33.8', 'ISOMIP_S_BOT_SPONGE = 34.6', &
        'ISOMIP_T_SUR_SPONGE = -1.0', 'ISOMIP_T_BOT_SPONGE = -2.0', 'ISOMIP_SPONGE_FILE = "user_init3_isomip.nc"', &
        'REGRIDDING_COORDINATE_MODE = "'//trim(mode(n))//'"'])
    call EOS_init(fx%PF, EOS, fx%US)
    allocate(a(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 6, 3), source=0.0)
    do k=1,6
      a(:,:,k,1) = -1.0 - 0.1*real(k) ; a(:,:,k,2) = 33.9 + 0.05*real(k) ; a(:,:,k,3) = -200.0*real(k-1)
    enddo
    call write_grid_file(fx, "user_init3_isomip.nc", [character(len=8) :: "Temp", "Salt", "eta"], "LLi", a)
    allocate(tv%T(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5), source=0.0)
    allocate(tv%S(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5), source=0.0)
    tv%eqn_of_state => EOS
    call alloc2(fx%G, depth, 1000.0*fx%US%m_to_Z)
    ! The layer densities of the density coordinate are those at 0.1, 0.3, ... 0.9 of the range of the sponge
    rho_sur = 1000.0 - 0.2*(-1.0) + 0.8*33.8 ; rho_bot = 1000.0 - 0.2*(-2.0) + 0.8*34.6
    rlay_old(:) = fx%GV%Rlay(:)
    do k=1,5
      fx%GV%Rlay(k) = (rho_sur + (rho_bot - rho_sur) * (0.2*real(k) - 0.1)) * fx%US%kg_m3_to_R
    enddo
    allocate(lon_old, source=fx%G%geoLonT)
    do c=fx%G%isd,fx%G%ied
      fx%G%geoLonT(c,:) = 790.0 + 2.5*real(c - fx%G%isc + 1)
    enddo
    CSp => NULL() ; ACSp => NULL()
    call ISOMIP_initialize_sponges(fx%G, fx%GV, fx%US, tv, depth, fx%PF, (n < 4), CSp, ACSp)
    fx%G%geoLonT(:,:) = lon_old(:,:) ; fx%GV%Rlay(:) = rlay_old(:)
    if (n < 4) then
      call check(error, associated(ACSp), more="ISOMIP sponge: the ALE sponge is allocated, "//trim(mode(n)))
      if (associated(ACSp)) then
        call check(error, ACSp%num_col, 12, more="ISOMIP sponge: every column is in the sponge, "//trim(mode(n)))
        do c=1,min(ACSp%num_col, 12)
          frac = 0.25 * real(ACSp%col_i(c) - fx%G%isc + 1)
          call check_pt(error, ACSp%Iresttime_col(c)*fx%US%s_to_T*86400.0, frac/2.0, 1.0e-12, &
                        "ISOMIP sponge: the rate ramps up to 1 / (2 days) [day-1], "//trim(mode(n)))
          do k=1,5
            xi = -100.0 - 200.0*real(k-1)
            call check_pt(error, ACSp%Ref_dz%p(k,c)*fx%US%Z_to_m, 200.0, 1.0e-9, &
                          "ISOMIP sponge: target thickness [m], "//trim(mode(n)))
            call check_pt(error, ACSp%Ref_val(1)%p(k,c)*fx%US%C_to_degC, -1.0 + (1.0/1000.0)*xi, 1.0e-9, &
                          "ISOMIP sponge: temperature target [degC], "//trim(mode(n)))
            call check_pt(error, ACSp%Ref_val(2)%p(k,c)*fx%US%S_to_ppt, 33.8 - (0.8/1000.0)*xi, 1.0e-9, &
                          "ISOMIP sponge: salinity target [ppt], "//trim(mode(n)))
          enddo
        enddo
      endif
    else
      call check(error, associated(CSp), more="ISOMIP sponge: the layer-mode sponge is allocated")
      if (associated(CSp)) then
        call check(error, CSp%num_col, 12, more="ISOMIP layer sponge: every column is in the sponge")
        do c=1,min(CSp%num_col, 12)
          frac = 0.25 * real(CSp%col_i(c) - fx%G%isc + 1)
          call check_pt(error, CSp%Iresttime_col(c)*fx%US%s_to_T*86400.0, frac/2.0, 1.0e-12, &
                        "ISOMIP layer sponge: the rate ramps up to 1 / (2 days) [day-1]")
          do k=1,6
            call check_pt(error, CSp%Ref_eta(k,c)*fx%US%Z_to_m, -200.0*real(k-1), 1.0e-12, &
                          "ISOMIP layer sponge: target interface height [m]")
          enddo
          do k=1,5
            call check_pt(error, CSp%Ref_val(1)%p(k,c)*fx%US%C_to_degC, -1.0 - 0.1*real(k), 1.0e-9, &
                          "ISOMIP layer sponge: temperature target [degC]")
            call check_pt(error, CSp%Ref_val(2)%p(k,c)*fx%US%S_to_ppt, 33.9 + 0.05*real(k), 1.0e-9, &
                          "ISOMIP layer sponge: salinity target [ppt]")
          enddo
        enddo
      endif
    endif
    deallocate(a, lon_old, depth, tv%T, tv%S)
    call test_fixture_end(fx)
  enddo
end subroutine test_isomip_sponge

!> The user open boundary routine only logs its version, so the thermodynamics and the (absent) boundaries are
!! unchanged.
subroutine test_user_obc(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(thermo_var_ptrs) :: tv ! The thermodynamics structure
  type(ocean_OBC_type), pointer :: OBC => NULL() ! The open boundaries
  type(tracer_registry_type), pointer :: tr_Reg => NULL() ! The tracer registry
  real, target :: T(1,1,1) ! A temperature, to check that it is untouched [C ~> degC]

  call test_fixture_init(fx, "user_init3_obc")
  T(1,1,1) = 3.0 ; tv%T => T
  call USER_set_OBC_data(OBC, tv, fx%G, fx%GV, fx%PF, tr_Reg)
  call check(error, associated(OBC), .false., more="user OBC: no open boundary structure is created")
  call check_real(error, tv%T(1,1,1), 3.0, thr=0.0, more="user OBC: the temperature is unchanged")
  call test_fixture_end(fx)
end subroutine test_user_obc

end module MOM_user_init3_tests
