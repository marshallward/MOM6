! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the initialization of the layer densities and reduced gravities of the vertical grid, in
!! MOM_coord_initialization, with each of the COORD_CONFIG options that set them.
!!
!! The vertical grid has 5 layers.  The equation of state is linear, rho = 1000 - 0.2 T + 0.8 S [kg m-3], so that the
!! layer densities that follow from a temperature and a salinity are worked out by hand.  The reduced gravity across
!! an interface is derived from the densities of the layers above and below it, with a form that depends on the
!! Boussinesq approximation, which the Boussinesq and non-Boussinesq drivers of this suite use in turn.
module MOM_coord_initialization_tests

use MOM_coord_initialization, only : MOM_initialize_coord
use MOM_EOS, only : EOS_type, EOS_init
use MOM_init_test_files, only : write_profile_file
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_test_fixture, only : shared_grid_copy, save_shared_grid, restore_shared_grid
use MOM_testdrive_utils, only : check, check_real, remove_files
use MOM_variables, only : thermo_var_ptrs
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

character(len=60), parameter :: eos_params(4) = [character(len=60) :: 'EQN_OF_STATE = "LINEAR"', &
    'RHO_T0_S0 = 1000.0', 'DRHO_DT = -0.2', 'DRHO_DS = 0.8'] !< The parameters of the linear equation of state

contains

!> Collect the tests
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("layer densities from a reduced gravity across the interfaces", test_gprime), &
    new_unittest("layer densities from a range of densities", test_layer_ref), &
    new_unittest("layer densities that are linear in the interface index", test_linear), &
    new_unittest("layer densities from a reference temperature and salinity", test_ts_ref), &
    new_unittest("layer densities from a range of temperature and salinity", test_ts_range), &
    new_unittest("layer densities from profiles of temperature and salinity in a file", test_ts_profile), &
    new_unittest("layer densities from a file", test_file), &
    new_unittest("layer densities of the buoyancy-forced basin", test_BFB), &
    new_unittest("layer densities of the ALE configuration are the reference density", test_none) ]
end subroutine collect_tests

!> Set the layer densities and reduced gravities of the vertical grid of a fixture with the COORD_CONFIG option that
!! its parameters select.  The vertical grid was saved before this by the caller.
subroutine init_coord(fx, EOS)
  type(test_fixture_type), intent(inout) :: fx  !< The fixture, whose vertical grid is changed
  type(EOS_type), target,  intent(inout) :: EOS !< The equation of state
  ! Local variables
  type(thermo_var_ptrs) :: tv ! The thermodynamic variables, of which only the equation of state is used

  call EOS_init(fx%PF, EOS, fx%US)
  tv%eqn_of_state => EOS
  tv%P_Ref = 0.0
  call MOM_initialize_coord(fx%GV, fx%US, fx%PF, tv, fx%G%max_depth)
end subroutine init_coord

!> The reduced gravity across the interfaces that follows from the layer densities, in m s-2.  In the Boussinesq
!! equations it is g (rho(k) - rho(k-1)) / rho_0, and in the non-Boussinesq equations it is g (rho(k) - rho(k-1)) over
!! the mean of the two densities.
real function gp_from_rho(fx, rlay, k)
  type(test_fixture_type), intent(in) :: fx !< The fixture
  real,                    intent(in) :: rlay(:) !< The layer densities [kg m-3]
  integer,                 intent(in) :: k  !< The interface, between layers k-1 and k
  real :: g ! The gravitational acceleration [m s-2]
  real :: rho0 ! The reference density [kg m-3]

  g = fx%GV%g_Earth * (fx%US%L_T_to_m_s**2 * fx%US%m_to_Z)
  rho0 = fx%GV%Rho0 * fx%US%R_to_kg_m3
  if (fx%GV%Boussinesq .or. fx%GV%semi_Boussinesq) then
    gp_from_rho = g * (rlay(k) - rlay(k-1)) / rho0
  else
    gp_from_rho = g * (rlay(k) - rlay(k-1)) / (0.5 * (rlay(k) + rlay(k-1)))
  endif
end function gp_from_rho

!> Check the layer densities of the vertical grid of a fixture and the reduced gravities across its interfaces.
!! The reduced gravity at the surface is the free-surface value, and the one below the bottom is ten times the
!! gravitational acceleration.
subroutine check_coord(error, fx, rlay, gfs, label)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  type(test_fixture_type), intent(in) :: fx   !< The fixture
  real,                    intent(in) :: rlay(:) !< The expected layer densities [kg m-3]
  real,                    intent(in) :: gfs  !< The expected reduced gravity at the free surface [m s-2]
  character(len=*),        intent(in) :: label !< A description of the case
  real :: g ! The gravitational acceleration [m s-2]
  integer :: k

  g = fx%GV%g_Earth * (fx%US%L_T_to_m_s**2 * fx%US%m_to_Z)
  do k=1,size(rlay)
    call check_real(error, fx%GV%Rlay(k)*fx%US%R_to_kg_m3, rlay(k), rel=.true., thr=1.0e-12, &
                    more=label//": the density of layer "//digit(k)//" [kg m-3]")
  enddo
  call check_real(error, fx%GV%g_prime(1)*(fx%US%L_T_to_m_s**2 * fx%US%m_to_Z), gfs, rel=.true., thr=1.0e-12, &
                  more=label//": the reduced gravity at the free surface [m s-2]")
  do k=2,size(rlay)
    call check_real(error, fx%GV%g_prime(k)*(fx%US%L_T_to_m_s**2 * fx%US%m_to_Z), gp_from_rho(fx, rlay, k), &
                    rel=.true., thr=1.0e-12, more=label//": the reduced gravity above layer "//digit(k)//" [m s-2]")
  enddo
  call check_real(error, fx%GV%g_prime(size(rlay)+1)*(fx%US%L_T_to_m_s**2 * fx%US%m_to_Z), 10.0*g, rel=.true., &
                  thr=1.0e-12, more=label//": the reduced gravity below the bottom [m s-2]")
end subroutine check_coord

!> A single digit as a string
function digit(k) result(str)
  integer, intent(in) :: k !< A number from 0 to 9
  character(len=1) :: str !< The digit

  write(str, '(I1)') k
end function digit

!> With COORD_CONFIG = "gprime" the interfaces below the surface have the same reduced gravity GINT.  In the
!! Boussinesq equations the density increases by GINT rho_0 / g from one layer to the next, and otherwise the density
!! is multiplied by (g + GINT/2) / (g - GINT/2).
subroutine test_gprime(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The test fixture
  type(shared_grid_copy) :: copy ! The saved grids
  type(EOS_type), target :: EOS ! The equation of state
  real :: rlay(5) ! The expected layer densities [kg m-3]
  real :: g, gint, rho0 ! The gravitational acceleration, the reduced gravity and the reference density [m s-2, kg m-3]
  integer :: k

  call test_fixture_init(fx, "coord_gprime", [character(len=60) :: eos_params, 'COORD_CONFIG = "gprime"', &
                         'GFS = 8.5', 'GINT = 0.02', 'LIGHTEST_DENSITY = 1020.0'])
  call save_shared_grid(fx, copy)
  call init_coord(fx, EOS)
  g = fx%GV%g_Earth * (fx%US%L_T_to_m_s**2 * fx%US%m_to_Z) ; gint = 0.02 ; rho0 = fx%GV%Rho0 * fx%US%R_to_kg_m3
  rlay(1) = 1020.0
  do k=2,5
    if (fx%GV%Boussinesq .or. fx%GV%semi_Boussinesq) then
      rlay(k) = rlay(k-1) + gint * rho0 / g
    else
      rlay(k) = rlay(k-1) * (g + 0.5*gint) / (g - 0.5*gint)
    endif
  enddo
  call check_coord(error, fx, rlay, 8.5, "gprime")
  do k=2,5
    call check_real(error, fx%GV%g_prime(k)*(fx%US%L_T_to_m_s**2 * fx%US%m_to_Z), gint, rel=.true., thr=1.0e-12, &
                    more="gprime: the reduced gravity of each interface is GINT [m s-2]")
  enddo
  call check_real(error, fx%GV%max_depth*fx%US%Z_to_m, fx%G%max_depth*fx%US%Z_to_m, &
                  more="gprime: the maximum depth [m]")
  call restore_shared_grid(fx, copy)
  call test_fixture_end(fx)
end subroutine test_gprime

!> With COORD_CONFIG = "layer_ref" the layer densities increase in equal steps from the lightest density over
!! the DENSITY_RANGE, from the first layer to the last, and the reduced gravities follow from the densities.
subroutine test_layer_ref(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The test fixture
  type(shared_grid_copy) :: copy ! The saved grids
  type(EOS_type), target :: EOS ! The equation of state
  real :: rlay(5) ! The expected layer densities [kg m-3]
  integer :: k

  call test_fixture_init(fx, "coord_layer_ref", [character(len=60) :: eos_params, 'COORD_CONFIG = "layer_ref"', &
                         'GFS = 7.5', 'LIGHTEST_DENSITY = 1021.0', 'DENSITY_RANGE = 3.0'])
  call save_shared_grid(fx, copy)
  call init_coord(fx, EOS)
  do k=1,5 ; rlay(k) = 1021.0 + 3.0 * real(k-1) / 4.0 ; enddo
  call check_coord(error, fx, rlay, 7.5, "layer_ref")
  call restore_shared_grid(fx, copy)
  call test_fixture_end(fx)
end subroutine test_layer_ref

!> With COORD_CONFIG = "linear" the densities of the interfaces are linear, from the lightest density to that plus
!! the DENSITY_RANGE, so that the layers are at the mid-points of five equal steps.
subroutine test_linear(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The test fixture
  type(shared_grid_copy) :: copy ! The saved grids
  type(EOS_type), target :: EOS ! The equation of state
  real :: rlay(5) ! The expected layer densities [kg m-3]
  integer :: k

  call test_fixture_init(fx, "coord_linear", [character(len=60) :: eos_params, 'COORD_CONFIG = "linear"', &
                         'GFS = 6.5', 'LIGHTEST_DENSITY = 1022.0', 'DENSITY_RANGE = 5.0'])
  call save_shared_grid(fx, copy)
  call init_coord(fx, EOS)
  do k=1,5 ; rlay(k) = 1022.0 + 5.0 * (real(k) - 0.5) / 5.0 ; enddo
  call check_coord(error, fx, rlay, 6.5, "linear")
  call restore_shared_grid(fx, copy)
  call test_fixture_end(fx)
end subroutine test_linear

!> With COORD_CONFIG = "ts_ref" the density of the lightest layer is that of the reference temperature and salinity
!! at the reference pressure, which is 1000 - 0.2 * 12 + 0.8 * 34 = 1024.8 kg m-3 here, and the next layers follow from
!! the reduced gravity GINT.
subroutine test_ts_ref(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The test fixture
  type(shared_grid_copy) :: copy ! The saved grids
  type(EOS_type), target :: EOS ! The equation of state
  real :: rlay(5) ! The expected layer densities [kg m-3]
  real :: g, gint, rho0 ! The gravitational acceleration, the reduced gravity and the reference density [m s-2, kg m-3]
  integer :: k

  call test_fixture_init(fx, "coord_ts_ref", [character(len=60) :: eos_params, 'COORD_CONFIG = "ts_ref"', &
                         'T_REF = 12.0', 'S_REF = 34.0', 'GINT = 0.015'])
  call save_shared_grid(fx, copy)
  call init_coord(fx, EOS)
  g = fx%GV%g_Earth * (fx%US%L_T_to_m_s**2 * fx%US%m_to_Z) ; gint = 0.015 ; rho0 = fx%GV%Rho0 * fx%US%R_to_kg_m3
  rlay(1) = 1024.8
  do k=2,5
    if (fx%GV%Boussinesq .or. fx%GV%semi_Boussinesq) then
      rlay(k) = rlay(k-1) + gint * rho0 / g
    else
      rlay(k) = rlay(k-1) * (g + 0.5*gint) / (g - 0.5*gint)
    endif
  enddo
  call check_coord(error, fx, rlay, g, "ts_ref")
  call restore_shared_grid(fx, copy)
  call test_fixture_end(fx)
end subroutine test_ts_ref

!> With COORD_CONFIG = "ts_range" the temperature and salinity of the layers go from the light values to the dense
!! values with a fraction a1 k' + (1 - a1) k'**2 of the range, where k' is the fraction of the way from the lightest
!! layer to the densest, and a1 = 2 r / (1 + r) for a ratio r of the resolutions in density space.  The layers that
!! have a variable density, above the lightest one, have densities that are extrapolated linearly from the layers
!! below.
subroutine test_ts_range(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The test fixture
  type(shared_grid_copy) :: copy ! The saved grids
  type(EOS_type), target :: EOS ! The equation of state
  real :: rlay(5) ! The expected layer densities [kg m-3]
  real :: a1, kf, frac, t, s ! The terms of the profile [nondim] and the temperature [degC] and salinity [ppt]
  integer :: k, nkml, k_light

  do nkml=0,2,2
    call test_fixture_init(fx, "coord_ts_range", [character(len=60) :: eos_params, 'COORD_CONFIG = "ts_range"', &
                           'TS_RANGE_T_LIGHT = 22.0', 'TS_RANGE_T_DENSE = 2.0', 'TS_RANGE_S_LIGHT = 34.0', &
                           'TS_RANGE_S_DENSE = 35.0', 'TS_RANGE_RESOLN_RATIO = 2.0', 'GFS = 9.0'])
    call save_shared_grid(fx, copy)
    fx%GV%nk_rho_varies = nkml
    k_light = nkml + 1
    call init_coord(fx, EOS)
    a1 = 2.0 * 2.0 / (1.0 + 2.0)
    do k=k_light,5
      kf = real(k - k_light) / real(5 - k_light)
      frac = a1 * kf + (1.0 - a1) * kf**2
      t = 22.0 + frac * (2.0 - 22.0) ; s = 34.0 + frac * (35.0 - 34.0)
      rlay(k) = (1000.0 - 0.2*t) + 0.8*s
    enddo
    do k=k_light-1,1,-1 ; rlay(k) = 2.0*rlay(k+1) - rlay(k+2) ; enddo
    call check_coord(error, fx, rlay, 9.0, "ts_range with "//digit(nkml)//" variable layers")
    call check(error, rlay(5) > rlay(k_light), .true., more="ts_range: the last layer is denser than the first")
    call restore_shared_grid(fx, copy)
    call test_fixture_end(fx)
  enddo
end subroutine test_ts_range

!> With COORD_CONFIG = "ts_profile" the densities of the layers are those of the temperature and salinity of each
!! layer in a file.
subroutine test_ts_profile(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The test fixture
  type(shared_grid_copy) :: copy ! The saved grids
  type(EOS_type), target :: EOS ! The equation of state
  real :: rlay(5) ! The expected layer densities [kg m-3]
  real :: prof(5,2) ! The temperature [degC] and salinity [ppt] of the layers
  integer :: k

  call remove_files(["coord_ts_profile.nc"])
  prof(:,1) = [20.0, 15.0, 10.0, 6.0, 3.0] ; prof(:,2) = [34.2, 34.4, 34.7, 34.9, 35.0]
  call write_profile_file("coord_ts_profile.nc", [1.0, 2.0, 3.0, 4.0, 5.0], [character(len=8) :: "PTEMP", "SALT"], prof)
  call test_fixture_init(fx, "coord_ts_profile", [character(len=60) :: eos_params, 'COORD_CONFIG = "ts_profile"', &
                         'COORD_FILE = "coord_ts_profile.nc"', 'GFS = 9.5'])
  call save_shared_grid(fx, copy)
  call init_coord(fx, EOS)
  do k=1,5 ; rlay(k) = (1000.0 - 0.2*prof(k,1)) + 0.8*prof(k,2) ; enddo
  call check_coord(error, fx, rlay, 9.5, "ts_profile")
  call restore_shared_grid(fx, copy)
  call test_fixture_end(fx)
  call remove_files(["coord_ts_profile.nc"])
end subroutine test_ts_profile

!> With COORD_CONFIG = "file" the layer densities are read from the variable of a file.
subroutine test_file(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The test fixture
  type(shared_grid_copy) :: copy ! The saved grids
  type(EOS_type), target :: EOS ! The equation of state
  real :: rlay(5) ! The expected layer densities [kg m-3]
  real :: dens(5,1) ! The densities in the file [kg m-3]

  call remove_files(["coord_density.nc"])
  dens(:,1) = [1023.0, 1024.5, 1025.5, 1026.0, 1027.2] ; rlay = dens(:,1)
  call write_profile_file("coord_density.nc", [1.0, 2.0, 3.0, 4.0, 5.0], [character(len=8) :: "Layer"], dens)
  call test_fixture_init(fx, "coord_file", [character(len=60) :: eos_params, 'COORD_CONFIG = "file"', &
                         'COORD_FILE = "coord_density.nc"', 'GFS = 9.25'])
  call save_shared_grid(fx, copy)
  call init_coord(fx, EOS)
  call check_coord(error, fx, rlay, 9.25, "file")
  call restore_shared_grid(fx, copy)
  call test_fixture_end(fx)
  call remove_files(["coord_density.nc"])
end subroutine test_file

!> With COORD_CONFIG = "BFB" the layer densities are linear from the density at the sea surface temperature of the
!! southern edge of the basin to the density at the bottom temperature, which here are
!! 1000 - 0.2 * 18 + 0.8 * 35 = 1024.4 and 1000 - 0.2 * 4 + 0.8 * 35 = 1027.2 kg m-3.  The reduced gravity of the
!! surface is g.
subroutine test_BFB(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The test fixture
  type(shared_grid_copy) :: copy ! The saved grids
  type(EOS_type), target :: EOS ! The equation of state
  real :: rlay(5) ! The expected layer densities [kg m-3]
  real :: g ! The gravitational acceleration [m s-2]
  integer :: k

  call test_fixture_init(fx, "coord_BFB", [character(len=60) :: eos_params, 'COORD_CONFIG = "BFB"', &
                         'SST_S = 18.0', 'T_BOT = 4.0', 'S_REF = 35.0'])
  call save_shared_grid(fx, copy)
  call init_coord(fx, EOS)
  g = fx%GV%g_Earth * (fx%US%L_T_to_m_s**2 * fx%US%m_to_Z)
  do k=1,5 ; rlay(k) = 1024.4 + (1027.2 - 1024.4) * real(k-1) / 4.0 ; enddo
  call check_coord(error, fx, rlay, g, "BFB")
  call restore_shared_grid(fx, copy)
  call test_fixture_end(fx)
end subroutine test_BFB

!> With the default COORD_CONFIG, which is used in ALE mode, the layer densities are all the reference density and
!! the reduced gravity of each interface below the surface vanishes.
subroutine test_none(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The test fixture
  type(shared_grid_copy) :: copy ! The saved grids
  type(EOS_type), target :: EOS ! The equation of state
  integer :: k

  call test_fixture_init(fx, "coord_none", [character(len=60) :: eos_params, 'COORD_CONFIG = "ALE"'])
  call save_shared_grid(fx, copy)
  call init_coord(fx, EOS)
  do k=1,5
    call check_real(error, fx%GV%Rlay(k)*fx%US%R_to_kg_m3, fx%GV%Rho0*fx%US%R_to_kg_m3, rel=.true., thr=1.0e-12, &
                    more="none: the density of layer "//digit(k)//" is the reference density [kg m-3]")
  enddo
  do k=2,5
    call check_real(error, fx%GV%g_prime(k)*(fx%US%L_T_to_m_s**2 * fx%US%m_to_Z), 0.0, thr=1.0e-14, &
                    more="none: the reduced gravity of an interface below the surface vanishes [m s-2]")
  enddo
  call restore_shared_grid(fx, copy)
  call test_fixture_end(fx)
end subroutine test_none

end module MOM_coord_initialization_tests
