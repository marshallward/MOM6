! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the vertical regridding control module, MOM_regridding: reading the target coordinate from
!! a parameter file, the accessors of the target coordinate, and the 3-d grid generation for the z*,
!! sigma, rho, HyCOM1, Hybgen and adaptive coordinates.
!!
!! The tests use the shared grid of the test fixture, which is flat and 1000 m deep, with a linear
!! equation of state, rho = 1000 - 0.2 T + 0.8 S, where one is needed.  All comparisons are made in
!! MKS units, so that the same tests pass when the model is run with rescaled units.  The column
!! thicknesses differ from column to column, so the free surface is displaced from its resting height
!! by an amount that varies across the domain.
module MOM_regridding_tests

use MOM_EOS, only : EOS_type, EOS_init, calculate_density
use MOM_regridding, only : regridding_CS, initialize_regridding, end_regridding, regridding_main
use MOM_regridding, only : set_regrid_params, get_regrid_size, getCoordinateResolution
use MOM_regridding, only : getCoordinateInterfaces, getCoordinateUnits, getCoordinateShortName
use MOM_regridding, only : getStaticThickness, write_regrid_file, uniformResolution
use MOM_regridding, only : set_regrid_max_depths, set_regrid_max_thickness, regridding_preadjust_reqs
use MOM_regridding, only : set_h_neglect, set_dz_neglect, check_grid_column
use MOM_regridding, only : inflate_vanished_layers_old, convective_adjustment
use MOM_regridding, only : set_target_densities, set_target_densities_from_GV
use MOM_regridding, only : get_zlike_CS, get_sigma_CS, get_rho_CS, setCoordinateResolution
use MOM_regridding, only : set_target_densities_from_GV
use netcdf, only : nf90_create, nf90_open, nf90_redef, nf90_enddef, nf90_def_dim, nf90_def_var, nf90_put_var
use netcdf, only : nf90_close, NF90_CLOBBER, NF90_WRITE, NF90_DOUBLE, NF90_NOERR
use MOM_hybgen_regrid, only : hybgen_regrid_CS
use MOM_grid, only : ocean_grid_type
use MOM_io, only : MOM_netCDF_file, MOM_infra_file, MOM_field, vardesc, var_desc
use MOM_io, only : create_MOM_file, MOM_write_field, SINGLE_FILE
use MOM_remapping, only : remapping_CS, initialize_remapping, end_remapping
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_variables, only : thermo_var_ptrs
use coord_zlike, only : build_zstar_column
use coord_sigma, only : build_sigma_column, sigma_CS
use coord_rho, only : build_rho_column, rho_CS
use coord_zlike, only : zlike_CS
use testdrive, only : error_type, new_unittest, unittest_type, to_string
use MOM_testdrive_utils, only : check, check_real, check_real_array, fail

implicit none ; private

public :: collect_tests

character(len=*), parameter :: mdl = "MOM_regridding_tests" !< The module name used to read parameters
real, parameter :: depth_m = 1000.0 !< The depth of the flat bottom of the shared grid [m]
!> The fractions of the column occupied by each of the five layers of the model state [nondim]
real, parameter :: layer_frac(5) = [0.1, 0.3, 0.2, 0.25, 0.15]
!> A non-uniform target resolution for the five layers, summing to the depth of the grid [m]
character(len=*), parameter :: res_param = 'ALE_RESOLUTION = 100., 150., 250., 300., 200.'

contains

!> Collect the regridding tests.
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("z* default uniform coordinate and accessors", test_zstar_uniform_init), &
    new_unittest("z* regridding gives the resolution scaled by the column thickness", test_zstar_main), &
    new_unittest("z* regridding with a different number of layers", test_zstar_other_nk), &
    new_unittest("z* resolution from parameters and functions", test_resolution_forms), &
    new_unittest("z* regridding with the time filter on the grid", test_zstar_time_filter), &
    new_unittest("resolution and densities read from a file", test_coordinate_files), &
    new_unittest("diagnostic coordinates with prefixed parameter names", test_diag_coordinate), &
    new_unittest("z* regridding in terms of specific volume", test_zstar_specific_volume), &
    new_unittest("z* regridding under an ice shelf", test_zstar_shelf), &
    new_unittest("sigma coordinate fractions", test_sigma), &
    new_unittest("sigma-shelf-z* matches z* without ice", test_sigma_shelf_zstar), &
    new_unittest("static thickness of the coordinates", test_static_thickness), &
    new_unittest("rho coordinate from a function of the interface densities", test_rho_function), &
    new_unittest("rho coordinate from the layer densities of the vertical grid", test_rho_from_GV), &
    new_unittest("HyCOM1 coordinate read from a file", test_hycom1), &
    new_unittest("HyCOM1 coordinate with terrain-following layers", test_hycom1_shallow), &
    new_unittest("HyCOM1 coordinate read as 3-d fields", test_hycom1_3d), &
    new_unittest("adaptive coordinate", test_adaptive), &
    new_unittest("coordinate file written and read back", test_coord_file_round_trip), &
    new_unittest("maximum interface depths and layer thicknesses", test_max_depths), &
    new_unittest("preadjust requirements of each coordinate", test_preadjust_reqs), &
    new_unittest("negligible thicknesses depend on the answer date", test_neglect), &
    new_unittest("inflate vanished layers", test_inflate_vanished), &
    new_unittest("convective adjustment sorts unstable columns", test_convective_adjustment), &
    new_unittest("uniform resolution of each coordinate", test_uniform_resolution), &
    new_unittest("resolution from the tables of the World Ocean Atlas", test_woa_tables), &
    new_unittest("default variable names of coordinate files", test_file_default_names), &
    new_unittest("HyCOM1 coordinate from a map of profiles", test_hycom1_map), &
    new_unittest("depth-dependent time filter in its transition ranges", test_filter_sweep), &
    new_unittest("setters of the resolution, densities and maximum depths", test_setters) ]
end subroutine collect_tests


!> The total thickness of the model column at a point, which differs between columns [m]
real function column_total_m(G, i, j)
  type(ocean_grid_type), intent(in) :: G !< The ocean grid
  integer,               intent(in) :: i !< The i-index of the column
  integer,               intent(in) :: j !< The j-index of the column

  column_total_m = depth_m + 30.0*real(i - G%isc) - 20.0*real(j - G%jsc)
end function column_total_m

!> Allocate and fill the layer thicknesses, which are the same fractions of every column
subroutine set_layers(fx, h)
  type(test_fixture_type),       intent(in)  :: fx !< The test fixture
  real, allocatable,             intent(out) :: h(:,:,:) !< Layer thicknesses [H ~> m or kg m-2]
  integer :: i, j, k ! Grid indices

  allocate(h(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke))
  do k = 1, fx%GV%ke ; do j = fx%G%jsd, fx%G%jed ; do i = fx%G%isd, fx%G%ied
    h(i,j,k) = column_total_m(fx%G, i, j) * layer_frac(k) * fx%GV%m_to_H
  enddo ; enddo ; enddo
end subroutine set_layers

!> Set the equation of state to the linear one in the parameter file and fill the temperature and salinity
!! so that the potential density increases linearly with the distance dc below the top of every column,
!! rho = 1010 + 0.02 dc kg m-3, with rho = 1000 - 0.2 T + 0.8 S, T = 0 and S = 12.5 + 0.025 dc ppt.
subroutine set_linear_state(fx, h, EOS, tv)
  type(test_fixture_type),       intent(in)    :: fx !< The test fixture
  real,                          intent(in)    :: h(:,:,:) !< Layer thicknesses [H ~> m or kg m-2]
  type(EOS_type), target,        intent(inout) :: EOS !< The equation of state
  type(thermo_var_ptrs),         intent(inout) :: tv !< The thermodynamic state
  real :: dc ! The distance of the center of a layer below the top of the column [m]
  integer :: i, j, k ! Grid indices

  call EOS_init(fx%PF, EOS, fx%US)
  tv%eqn_of_state => EOS
  tv%P_Ref = 2.0e7 * fx%US%Pa_to_RL2_T2
  allocate(tv%T(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=0.0)
  allocate(tv%S(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=0.0)
  do j = fx%G%jsd, fx%G%jed ; do i = fx%G%isd, fx%G%ied
    dc = 0.0
    do k = 1, fx%GV%ke
      dc = dc + 0.5*h(i,j,k)*fx%GV%H_to_m
      tv%S(i,j,k) = (12.5 + 0.025*dc) * fx%US%ppt_to_S
      dc = dc + 0.5*h(i,j,k)*fx%GV%H_to_m
    enddo
  enddo ; enddo
end subroutine set_linear_state

!> Release the temperature and salinity of a thermodynamic state
subroutine end_state(tv)
  type(thermo_var_ptrs), intent(inout) :: tv !< The thermodynamic state

  if (associated(tv%T)) deallocate(tv%T)
  if (associated(tv%S)) deallocate(tv%S)
end subroutine end_state

!> Set up a regridding control structure from the parameters of a test, as the ALE code does, and make
!! it pass through the depth-based time filter, which is what makes the grid move.  The direction of
!! integration for the interface positions is set to the default of the model.
subroutine init_regrid(fx, CS, name, mode, params)
  type(test_fixture_type),    intent(inout) :: fx !< The test fixture, which this opens
  type(regridding_CS),        intent(inout) :: CS !< The regridding control structure to set up
  character(len=*),           intent(in)    :: name !< A name for the test
  character(len=*),           intent(in)    :: mode !< The coordinate mode
  character(len=*),           intent(in)    :: params(:) !< Lines of parameter text for this test

  call test_fixture_init(fx, name, params)
  call initialize_regridding(CS, fx%G, fx%GV, fx%US, fx%G%max_depth, fx%PF, mdl, mode, "", "")
  call set_regrid_params(CS, use_depth_based_time_filter=.true., integrate_downward_for_e=.false.)
end subroutine init_regrid

!> Regrid the model state and return the new thicknesses and interface motion, in new arrays
subroutine regrid_state(fx, CS, remapCS, h, tv, h_new, dzI, frac_shelf_h)
  type(test_fixture_type),       intent(in)    :: fx !< The test fixture
  type(regridding_CS),           intent(inout) :: CS !< The regridding control structure
  type(remapping_CS),            intent(in)    :: remapCS !< The remapping control structure
  real,                          intent(in)    :: h(:,:,:) !< Layer thicknesses [H ~> m or kg m-2]
  type(thermo_var_ptrs),         intent(in)    :: tv !< The thermodynamic state
  real, allocatable,             intent(out)   :: h_new(:,:,:) !< The new layer thicknesses [H ~> m or kg m-2]
  real, allocatable,             intent(out)   :: dzI(:,:,:) !< The interface motion [H ~> m or kg m-2]
  real, optional,                intent(in)    :: frac_shelf_h(:,:) !< The fraction covered by ice shelf [nondim]
  integer :: nk ! The number of layers on the new grid

  nk = get_regrid_size(CS)
  allocate(h_new(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, nk), source=0.0)
  allocate(dzI(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, nk+1), source=0.0)
  call regridding_main(remapCS, CS, fx%G, fx%GV, fx%US, h, tv, h_new, dzI, frac_shelf_h)
end subroutine regrid_state

!> Check the properties that every regridding of a column must have: the total thickness is conserved, no
!! thickness is negative, the surface does not move, the sea floor does not move unless the grid has fewer
!! layers, and the new thickness is the old
!! one plus the difference of the interface motion on either side of the layer.
subroutine check_columns(error, label, fx, h, h_new, dzI)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  character(len=*),              intent(in)    :: label !< A description of the case being checked
  type(test_fixture_type),       intent(in)    :: fx !< The test fixture
  real,                          intent(in)    :: h(:,:,:) !< The old layer thicknesses [H ~> m or kg m-2]
  real,                          intent(in)    :: h_new(:,:,:) !< The new layer thicknesses [H ~> m or kg m-2]
  real,                          intent(in)    :: dzI(:,:,:) !< The interface motion [H ~> m or kg m-2]
  real :: tot_old, tot_new ! The total thickness of a column before and after [m]
  real :: h_ref ! The thickness implied by the interface motion [m]
  integer :: nk ! The number of layers on the new grid
  integer :: i, j, k ! Grid indices

  nk = size(h_new, 3)
  do j = fx%G%jsc, fx%G%jec ; do i = fx%G%isc, fx%G%iec
    tot_old = 0.0 ; tot_new = 0.0
    do k = 1, fx%GV%ke ; tot_old = tot_old + h(i,j,k)*fx%GV%H_to_m ; enddo
    do k = 1, nk ; tot_new = tot_new + h_new(i,j,k)*fx%GV%H_to_m ; enddo
    call check_real(error, tot_new, tot_old, more=label//": total thickness is conserved", thr=1.0e-12, rel=.true.)
    call check(error, minval(h_new(i,j,:)) >= 0.0, .true., more=label//": no negative thickness")
    call check_real(error, dzI(i,j,1)*fx%GV%H_to_m, 0.0, more=label//": surface does not move", thr=1.0e-9)
    ! With fewer target than source layers the last target interface is a model interface above the sea floor.
    if (nk >= fx%GV%ke) &
      call check_real(error, dzI(i,j,nk+1)*fx%GV%H_to_m, 0.0, more=label//": sea floor does not move", thr=1.0e-9)
    do k = 1, min(nk, fx%GV%ke)
      h_ref = (h(i,j,k) + (dzI(i,j,k) - dzI(i,j,k+1))) * fx%GV%H_to_m
      call check_real(error, h_new(i,j,k)*fx%GV%H_to_m, h_ref, more=label//": thickness from interface motion", &
                      thr=1.0e-9)
    enddo
  enddo ; enddo
end subroutine check_columns

!> Check that the target resolution that is read for a given configuration string is the expected one
subroutine check_config(error, name, mode, config, expected, extra)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  character(len=*),              intent(in)    :: name !< A name for the test
  character(len=*),              intent(in)    :: mode !< The coordinate mode
  character(len=*),              intent(in)    :: config !< The value of ALE_COORDINATE_CONFIG and other lines
  real,                          intent(in)    :: expected(:) !< The expected resolution [m] or [nondim]
  character(len=*), optional,    intent(in)    :: extra !< Another line of parameter text
  type(test_fixture_type) :: fx ! The test fixture
  type(regridding_CS) :: CS ! The regridding control structure

  if (present(extra)) then
    call init_regrid(fx, CS, name, mode, [character(len=100) :: 'ALE_COORDINATE_CONFIG = "'//config//'"', extra])
  else
    call init_regrid(fx, CS, name, mode, [character(len=100) :: 'ALE_COORDINATE_CONFIG = "'//config//'"'])
  endif
  call check(error, get_regrid_size(CS), size(expected), more=config//": number of layers")
  if (get_regrid_size(CS) == size(expected)) &
    call check_real_array(error, getCoordinateResolution(CS, undo_scaling=.true.), expected, &
                          more=config//": target resolution", thr=1.0e-9)
  call end_regridding(CS)
  call test_fixture_end(fx)
end subroutine check_config

!> The default coordinate is uniform with the number of layers of the model and the depth of the grid
subroutine test_zstar_uniform_init(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(regridding_CS) :: CS ! The regridding control structure
  type(zlike_CS) :: zlike_copy ! A copy of the z* column builder of the control structure
  real :: zi(6) ! The interface positions of a column at rest [Z ~> m]
  real :: expected(6) ! The expected interface heights [m]
  integer :: k ! A layer index

  call init_regrid(fx, CS, "zstar_uniform", "Z*", [character(len=40) :: 'MIN_THICKNESS = 0.001'])
  call check(error, get_regrid_size(CS), 5, more="number of target layers is that of the model")
  call check_real_array(error, getCoordinateResolution(CS, undo_scaling=.true.), [(200.0, k=1,5)], &
                        more="uniform resolution is the depth over the number of layers [m]", thr=1.0e-9)
  call check_real_array(error, getCoordinateResolution(CS) * fx%US%Z_to_m, [(200.0, k=1,5)], &
                        more="resolution in internal [Z] units", thr=1.0e-9)
  call check_real_array(error, getCoordinateInterfaces(CS, undo_scaling=.true.), &
                        [0.0, 200.0, 400.0, 600.0, 800.0, 1000.0], more="uniform interfaces [m]", thr=1.0e-9)
  call check(error, trim(getCoordinateUnits(CS)), "meter", more="units of the z* coordinate")
  call check(error, trim(getCoordinateShortName(CS)), "pseudo-depth, -z*", more="short name of the z* coordinate")
  ! The copy of the column builder that is returned for the diagnostics gives the same grid as the model.
  zlike_copy = get_zlike_CS(CS)
  call build_zstar_column(zlike_copy, depth_m*fx%US%m_to_Z, depth_m*fx%US%m_to_Z, zi)
  expected = [0.0, -200.0, -400.0, -600.0, -800.0, -1000.0]
  call check_real_array(error, zi * fx%US%Z_to_m, expected, more="column builder copy gives the z* grid [m]", &
                        thr=1.0e-9)
  call end_regridding(CS)
  call test_fixture_end(fx)
end subroutine test_zstar_uniform_init

!> For z* the new layer thickness is the target resolution times the ratio of the column thickness to the
!! depth, so that the layers stretch with the free surface.
subroutine test_zstar_main(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(regridding_CS) :: CS ! The regridding control structure
  type(remapping_CS) :: remapCS ! A remapping control structure, which z* does not use
  type(thermo_var_ptrs) :: tv ! The thermodynamic state, which z* does not use
  real, allocatable :: h(:,:,:), h_new(:,:,:), dzI(:,:,:) ! Thicknesses and interface motion [H ~> m or kg m-2]
  real, parameter :: res(5) = [100., 150., 250., 300., 200.] ! The target resolution [m]
  integer :: i, j, k ! Grid indices

  call init_regrid(fx, CS, "zstar_main", "ZSTAR", ['ALE_COORDINATE_CONFIG = "PARAM"', res_param])
  call check_real_array(error, getCoordinateResolution(CS, undo_scaling=.true.), res, &
                        more="resolution that was set in the parameter file", thr=1.0e-9)
  call check_real_array(error, getCoordinateInterfaces(CS, undo_scaling=.true.), &
                        [0.0, 100.0, 250.0, 500.0, 800.0, 1000.0], more="interfaces of the parameter resolution", &
                        thr=1.0e-9)
  call check_real_array(error, getCoordinateInterfaces(CS) * fx%US%Z_to_m, [0.0, 100.0, 250.0, 500.0, 800.0, 1000.0], &
                        more="interfaces in internal [Z] units", thr=1.0e-9)
  call set_layers(fx, h)
  call regrid_state(fx, CS, remapCS, h, tv, h_new, dzI)
  call check_columns(error, "z*", fx, h, h_new, dzI)
  ! The routine that the model uses to check its grids aborts if a column is not conserved or the surface moves.
  if (.not.allocated(error)) then
    do j = fx%G%jsc, fx%G%jec ; do i = fx%G%isc, fx%G%iec
      call check_grid_column(5, h(i,j,:), dzI(i,j,:), "in the z* regridding test")
    enddo ; enddo
  endif
  do j = fx%G%jsc, fx%G%jec ; do i = fx%G%isc, fx%G%iec ; do k = 1, 5
    call check_real(error, h_new(i,j,k)*fx%GV%H_to_m, res(k) * column_total_m(fx%G, i, j) / depth_m, &
                    more="z* thickness is the resolution stretched by the column thickness", thr=1.0e-12, rel=.true.)
  enddo ; enddo ; enddo
  ! In the column at rest, the third interface is 0.1+0.3 = 0.4 of the depth (400 m) below the surface on
  ! the model grid and 100+150 = 250 m below it on the target grid, so it moves up by 150 m.
  call check_real(error, dzI(fx%G%isc,fx%G%jsc,3)*fx%GV%H_to_m, 150.0, &
                  more="interface motion of a column at rest [m]", thr=1.0e-9)
  deallocate(h, h_new, dzI)
  call end_regridding(CS)
  call test_fixture_end(fx)
end subroutine test_zstar_main

!> z* grids with other numbers of layers than the model has: fewer layers, and more layers
subroutine test_zstar_other_nk(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(regridding_CS) :: CS ! The regridding control structure
  type(remapping_CS) :: remapCS ! A remapping control structure, which z* does not use
  type(thermo_var_ptrs) :: tv ! The thermodynamic state, which z* does not use
  real, allocatable :: h(:,:,:), h_new(:,:,:), dzI(:,:,:) ! Thicknesses and interface motion [H ~> m or kg m-2]
  integer :: nk_target(2) ! The numbers of layers of the target grids
  integer :: n, i, j, k ! Loop and grid indices

  nk_target = [4, 7]
  do n = 1, 2
    call init_regrid(fx, CS, "zstar_nk"//to_string(nk_target(n)), "ZSTAR", &
                     [character(len=60) :: 'ALE_COORDINATE_CONFIG = "UNIFORM:'//to_string(nk_target(n))//'"'])
    call check(error, get_regrid_size(CS), nk_target(n), more="number of layers of the target grid")
    call set_layers(fx, h)
    call regrid_state(fx, CS, remapCS, h, tv, h_new, dzI)
    call check_columns(error, "z* with "//to_string(nk_target(n))//" layers", fx, h, h_new, dzI)
    do j = fx%G%jsc, fx%G%jec ; do i = fx%G%isc, fx%G%iec ; do k = 1, nk_target(n)
      call check_real(error, h_new(i,j,k)*fx%GV%H_to_m, column_total_m(fx%G, i, j) / real(nk_target(n)), &
                      more="uniform z* layers share the column equally, with "//to_string(nk_target(n))//" layers", &
                      thr=1.0e-12, rel=.true.)
    enddo ; enddo ; enddo
    deallocate(h, h_new, dzI)
    call end_regridding(CS)
    call test_fixture_end(fx)
  enddo
end subroutine test_zstar_other_nk

!> The forms of ALE_COORDINATE_CONFIG that do not need a file.  The resolution that is read is padded or cut
!! so that the grid reaches exactly the depth of the sea floor.
subroutine test_resolution_forms(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: woa09(19) ! The expected resolution of the default WOA09 grid [m]
  real :: woa23(46) ! The expected resolution of the default WOA23 interval grid [m]
  integer :: k ! A layer index

  ! The leading layers of the table of WOA09 thicknesses add up to 750 m in 16 layers, then three layers of 100 m
  ! reach 1050 m, so the last one is cut to 50 m to end at 1000 m.
  woa09(1:16) = [5., 10., 10., 15., 22.5, 25., 25., 25., 37.5, 50., 50., 75., 100., 100., 100., 100.]
  woa09(17:19) = [100., 100., 50.]
  ! The WOA23 interval table has 20 layers of 5 m, 16 of 25 m and then 50 m layers, of which 10 reach 1000 m.
  woa23(1:20) = 5.0 ; woa23(21:36) = 25.0 ; woa23(37:46) = 50.0

  ! Number of layers and total depth from the first number and the depth, which is the extent of the last layer
  call check_config(error, "res_uniform_n_d", "ZSTAR", "UNIFORM:4,800.", [200., 200., 200., 400.])
  call check_config(error, "res_uniform_n", "ZSTAR", "UNIFORM:3", [(1000.0/3.0, k=1,3)])
  call check_config(error, "res_param", "ZSTAR", "PARAM", [100., 150., 250., 300., 200.], extra=res_param)
  ! FNC1: dz_min, total, power, precision.  With a power of one the thicknesses grow like (k-1)/4, so
  ! 990 m * (0, 1, 2, 3, 4)/10 plus the minimum of 2 m.
  call check_config(error, "res_fnc1", "ZSTAR", "FNC1:2,1000.0,1.0,0.01", [2., 101., 200., 299., 398.])
  ! The tables of thicknesses are extended in their last layer to the depth of the sea floor.
  call check_config(error, "res_woa09_3", "ZSTAR", "WOA09:3", [5., 10., 985.])
  call check_config(error, "res_woa09int_3", "ZSTAR", "WOA09INT:3", [10., 10., 980.])
  call check_config(error, "res_woa23int_2", "ZSTAR", "WOA23INT:2", [5., 995.])
  call check_config(error, "res_woa09", "ZSTAR", "WOA09", woa09)
  call check_config(error, "res_woa23int", "ZSTAR", "WOA23INT", woa23)
  call check_config(error, "res_woa09int", "ZSTAR", "WOA09INT", &
                    [10., 10., 10., 20., 25., 25., 25., 25., 50., 50., 50., 100., 100., 100., 100., 100., 100., 100.])
  ! Sigma fractions, with uniform ones and read from the parameter file
  call check_config(error, "res_sigma_uniform", "SIGMA", "UNIFORM", [(0.2, k=1,5)])
end subroutine test_resolution_forms

!> The time filter of the grid motion, with a weight on the old grid and with the depth range of the filter
subroutine test_zstar_time_filter(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(regridding_CS) :: CS ! The regridding control structure
  type(remapping_CS) :: remapCS ! A remapping control structure, which z* does not use
  type(thermo_var_ptrs) :: tv ! The thermodynamic state, which z* does not use
  real, allocatable :: h(:,:,:) ! Layer thicknesses [H ~> m or kg m-2]
  real, allocatable :: h0(:,:,:), dz0(:,:,:) ! Thicknesses and interface motion with no filtering [H ~> m or kg m-2]
  real, allocatable :: h1(:,:,:), dz1(:,:,:) ! Thicknesses and interface motion, filtered [H ~> m or kg m-2]
  integer :: i, j, k ! Grid indices

  call init_regrid(fx, CS, "zstar_filter", "ZSTAR", ['ALE_COORDINATE_CONFIG = "PARAM"', res_param])
  call set_layers(fx, h)
  call regrid_state(fx, CS, remapCS, h, tv, h0, dz0)

  ! With a weight of 1/4 on the old grid, the grid moves three quarters of the way to the target grid
  ! everywhere deeper than the deep end of the filter, which is the surface here.
  call set_regrid_params(CS, old_grid_weight=0.25)
  call regrid_state(fx, CS, remapCS, h, tv, h1, dz1)
  call check_columns(error, "filtered z*", fx, h, h1, dz1)
  do j = fx%G%jsc, fx%G%jec ; do i = fx%G%isc, fx%G%iec ; do k = 1, 5
    call check_real(error, dz1(i,j,k)*fx%GV%H_to_m, 0.75*dz0(i,j,k)*fx%GV%H_to_m, &
                    more="grid motion is 1 - old_grid_weight of the full motion", thr=1.0e-9)
    call check_real(error, h1(i,j,k)*fx%GV%H_to_m, (0.25*h(i,j,k) + 0.75*h0(i,j,k))*fx%GV%H_to_m, &
                    more="new thickness is the weighted mean of old and target", thr=1.0e-9)
  enddo ; enddo ; enddo
  deallocate(h1, dz1)

  ! Where the interfaces are shallower than the shallow end of the filter the grid moves all the way.
  call set_regrid_params(CS, depth_of_time_filter_shallow=5000.0*fx%GV%m_to_H, &
                         depth_of_time_filter_deep=6000.0*fx%GV%m_to_H)
  call regrid_state(fx, CS, remapCS, h, tv, h1, dz1)
  do j = fx%G%jsc, fx%G%jec ; do i = fx%G%isc, fx%G%iec ; do k = 1, 5
    call check_real(error, h1(i,j,k)*fx%GV%H_to_m, h0(i,j,k)*fx%GV%H_to_m, &
                    more="a filter that is only deep does not slow the shallow grid", thr=1.0e-9)
  enddo ; enddo ; enddo
  deallocate(h1, dz1)

  ! Between the two ends the interface motion lies between the full and the filtered motion.
  call set_regrid_params(CS, depth_of_time_filter_shallow=0.0, depth_of_time_filter_deep=2000.0*fx%GV%m_to_H)
  call regrid_state(fx, CS, remapCS, h, tv, h1, dz1)
  call check_columns(error, "z* with a depth-dependent filter", fx, h, h1, dz1)
  do j = fx%G%jsc, fx%G%jec ; do i = fx%G%isc, fx%G%iec ; do k = 2, 5
    call check(error, abs(dz1(i,j,k)) <= abs(dz0(i,j,k)) + 1.0e-12*fx%GV%m_to_H, .true., &
               more="a filter never moves an interface more than the target grid")
    call check(error, abs(dz1(i,j,k)) >= 0.75*abs(dz0(i,j,k)) - 1.0e-12*fx%GV%m_to_H, .true., &
               more="a filter that is partly deep moves at least the old weight's share of the grid")
  enddo ; enddo ; enddo
  deallocate(h1, dz1)

  ! The filter is fully on below 700 m, fully off above 300 m, and partly on in between.  No interface moves
  ! more than the target grid or less than the share that the filter allows below 700 m, and interfaces that are
  ! above 300 m before and after the move go all the way.
  call set_regrid_params(CS, old_grid_weight=0.5, depth_of_time_filter_shallow=300.0*fx%GV%m_to_H, &
                         depth_of_time_filter_deep=700.0*fx%GV%m_to_H)
  call regrid_state(fx, CS, remapCS, h, tv, h1, dz1)
  call check_columns(error, "z* with a cubic filter", fx, h, h1, dz1)
  do j = fx%G%jsc, fx%G%jec ; do i = fx%G%isc, fx%G%iec ; do k = 2, 5
    call check(error, abs(dz1(i,j,k)) <= abs(dz0(i,j,k)) + 1.0e-12*fx%GV%m_to_H, .true., &
               more="a cubic filter never moves an interface more than the target grid")
    call check(error, abs(dz1(i,j,k)) >= 0.5*abs(dz0(i,j,k)) - 1.0e-12*fx%GV%m_to_H, .true., &
               more="a cubic filter moves at least the share allowed in deep water")
  enddo ; enddo ; enddo
  ! The second interface, which is 100 m below the surface in the column at rest and moves to 100 m, is shallow
  call check_real(error, dz1(fx%G%isc,fx%G%jsc,2), dz0(fx%G%isc,fx%G%jsc,2), &
                  more="an interface above the shallow end of the filter moves all the way", thr=1.0e-9*fx%GV%m_to_H)
  deallocate(h, h0, dz0, h1, dz1)
  call end_regridding(CS)
  call test_fixture_end(fx)
end subroutine test_zstar_time_filter

!> Under an ice shelf the z* grid has fixed depths below the ice base, which does not stretch, and
!! the columns that are not under the shelf are unchanged
subroutine test_zstar_shelf(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(regridding_CS) :: CS ! The regridding control structure
  type(remapping_CS) :: remapCS ! A remapping control structure, which z* does not use
  type(thermo_var_ptrs) :: tv ! The thermodynamic state, which z* does not use
  real, allocatable :: h(:,:,:), h_new(:,:,:), dzI(:,:,:) ! Thicknesses and interface motion [H ~> m or kg m-2]
  real, allocatable :: frac(:,:) ! The fraction of the cell covered by the ice shelf [nondim]
  real, parameter :: res(5) = [100., 150., 250., 300., 200.] ! The target resolution [m]
  integer :: is, js ! The indices of the column under the shelf
  integer :: i, j, k ! Grid indices

  call init_regrid(fx, CS, "zstar_shelf", "ZSTAR", ['ALE_COORDINATE_CONFIG = "PARAM"', res_param])
  call set_layers(fx, h)
  allocate(frac(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.0)
  is = fx%G%isc ; js = fx%G%jsc + 2 ! This column is 960 m thick, so the ice base is at -40 m.
  frac(is,js) = 0.5
  call regrid_state(fx, CS, remapCS, h, tv, h_new, dzI, frac_shelf_h=frac)
  call check_columns(error, "z* with an ice shelf", fx, h, h_new, dzI)
  ! The top interface of the shelf column is 40 m below the sea surface.  The interface at depth z* (the
  ! cumulative resolution) is at that depth below the sea surface so the layers are 60, 150, 250, 300 and 200 m.
  call check_real_array(error, [(h_new(is,js,k)*fx%GV%H_to_m, k=1,5)], [60., 150., 250., 300., 200.], &
                        more="layers under an ice shelf follow the fixed z levels below the ice base", thr=1.0e-9)
  do j = fx%G%jsc, fx%G%jec ; do i = fx%G%isc, fx%G%iec ; do k = 1, 5
    if ((i /= is) .or. (j /= js)) &
      call check_real(error, h_new(i,j,k)*fx%GV%H_to_m, res(k) * column_total_m(fx%G, i, j) / depth_m, &
                      more="columns that are not under the shelf are stretched z*", thr=1.0e-12, rel=.true.)
  enddo ; enddo ; enddo
  deallocate(h, h_new, dzI, frac)
  call end_regridding(CS)
  call test_fixture_end(fx)
end subroutine test_zstar_shelf

!> Sigma layers are fixed fractions of the column, whatever the depth of the free surface
subroutine test_sigma(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(regridding_CS) :: CS ! The regridding control structure
  type(remapping_CS) :: remapCS ! A remapping control structure, which sigma does not use
  type(thermo_var_ptrs) :: tv ! The thermodynamic state, which sigma does not use
  type(sigma_CS) :: sigma_copy ! A copy of the sigma column builder of the control structure
  real, allocatable :: h(:,:,:), h_new(:,:,:), dzI(:,:,:) ! Thicknesses and interface motion [H ~> m or kg m-2]
  real, parameter :: frac(5) = [0.3, 0.1, 0.1, 0.2, 0.3] ! The target fractions of the column [nondim]
  real :: zi(6) ! The interface heights of a column at rest [H ~> m or kg m-2]
  integer :: i, j, k ! Grid indices

  call init_regrid(fx, CS, "sigma_main", "SIGMA", ['ALE_COORDINATE_CONFIG = "PARAM"', &
                                                   'ALE_RESOLUTION = 0.3, 0.1, 0.1, 0.2, 0.3'])
  call check_real_array(error, getCoordinateResolution(CS, undo_scaling=.true.), frac, &
                        more="sigma fractions from the parameter file", thr=1.0e-12)
  call check_real_array(error, getCoordinateInterfaces(CS, undo_scaling=.true.), &
                        [0.0, 0.3, 0.4, 0.5, 0.7, 1.0], more="sigma interfaces", thr=1.0e-12)
  call check(error, trim(getCoordinateUnits(CS)), "fraction", more="units of the sigma coordinate")
  call check(error, trim(getCoordinateShortName(CS)), "sigma", more="short name of the sigma coordinate")
  call set_layers(fx, h)
  call regrid_state(fx, CS, remapCS, h, tv, h_new, dzI)
  call check_columns(error, "sigma", fx, h, h_new, dzI)
  do j = fx%G%jsc, fx%G%jec ; do i = fx%G%isc, fx%G%iec ; do k = 1, 5
    call check_real(error, h_new(i,j,k)*fx%GV%H_to_m, frac(k) * column_total_m(fx%G, i, j), &
                    more="sigma thickness is the fraction of the column thickness", thr=1.0e-12, rel=.true.)
  enddo ; enddo ; enddo
  ! The copy of the column builder that is returned for the diagnostics gives the same fractions of a column
  sigma_copy = get_sigma_CS(CS)
  call build_sigma_column(sigma_copy, 800.0*fx%GV%m_to_H, 800.0*fx%GV%m_to_H, zi)
  call check_real_array(error, zi * fx%GV%H_to_m, [0.0, -240.0, -320.0, -400.0, -560.0, -800.0], &
                        more="column builder copy gives the sigma fractions [m]", thr=1.0e-9)
  deallocate(h, h_new, dzI)
  call end_regridding(CS)
  call test_fixture_end(fx)
end subroutine test_sigma

!> The z* grid with the shelf options has the same units except for its name, and the shelf is ignored when
!! the grid is built
subroutine test_sigma_shelf_zstar(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(regridding_CS) :: CS ! The regridding control structure
  type(remapping_CS) :: remapCS ! A remapping control structure, which z* does not use
  type(thermo_var_ptrs) :: tv ! The thermodynamic state, which z* does not use
  real, allocatable :: h(:,:,:), h_new(:,:,:), dzI(:,:,:) ! Thicknesses and interface motion [H ~> m or kg m-2]
  real, allocatable :: frac(:,:) ! The fraction of the cell covered by the ice shelf [nondim]
  real, parameter :: res(5) = [100., 150., 250., 300., 200.] ! The target resolution [m]
  character(len=20) :: short_name ! The short name of the coordinate
  integer :: i, j, k ! Grid indices

  call init_regrid(fx, CS, "sigma_shelf_zstar", "SIGMA_SHELF_ZSTAR", ['ALE_COORDINATE_CONFIG = "PARAM"', res_param])
  call check(error, trim(getCoordinateUnits(CS)), "meter/fraction", more="units of the sigma-shelf-z* coordinate")
  ! The character length of the short name of this coordinate is only 20, so the end of it is cut off.
  short_name = getCoordinateShortName(CS)
  call check(error, short_name(1:18), "pseudo-depth, -z*/", more="short name of the coordinate")
  call set_layers(fx, h)
  allocate(frac(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.5)
  call regrid_state(fx, CS, remapCS, h, tv, h_new, dzI, frac_shelf_h=frac)
  call check_columns(error, "sigma-shelf-z*", fx, h, h_new, dzI)
  do j = fx%G%jsc, fx%G%jec ; do i = fx%G%isc, fx%G%iec ; do k = 1, 5
    call check_real(error, h_new(i,j,k)*fx%GV%H_to_m, &
                    res(k) * column_total_m(fx%G, i, j) / depth_m, &
                    more="sigma-shelf-z* grid ignores the shelf fraction", thr=1.0e-12, rel=.true.)
  enddo ; enddo ; enddo
  deallocate(h, h_new, dzI, frac)
  call end_regridding(CS)
  call test_fixture_end(fx)
end subroutine test_sigma_shelf_zstar

!> The thicknesses of a column that has the nominal grid, which are cut at the sea floor
subroutine test_static_thickness(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(regridding_CS) :: CS ! The regridding control structure
  real :: dz(5) ! The static thicknesses [m]
  real :: m_to_Z ! A unit conversion factor [Z m-1 ~> 1]

  call init_regrid(fx, CS, "static_zstar", "ZSTAR", ['ALE_COORDINATE_CONFIG = "PARAM"', res_param])
  m_to_Z = fx%US%m_to_Z
  ! The layers are stretched by 1 + ssh/depth = 1.01 and the last one is cut where it reaches the sea floor, 990 m
  ! below the surface at 10 m, leaving 1000 - 818 = 182 m.
  dz = getStaticThickness(CS, 10.0*m_to_Z, 1000.0*m_to_Z) * fx%US%Z_to_m
  call check_real_array(error, dz, [101.0, 151.5, 252.5, 303.0, 182.0], &
                        more="z* static thickness with the surface above rest, cut at the sea floor", thr=1.0e-9)
  dz = getStaticThickness(CS, -200.0*m_to_Z, 1000.0*m_to_Z) * fx%US%Z_to_m
  call check_real_array(error, dz, 0.8*[100., 150., 250., 300., 200.], &
                        more="z* static thickness with the surface below rest", thr=1.0e-9)
  dz = getStaticThickness(CS, -1000.0*m_to_Z, 1000.0*m_to_Z) * fx%US%Z_to_m
  call check_real_array(error, dz, [0., 0., 0., 0., 0.], more="z* static thickness of a column with no water", &
                        thr=1.0e-9)
  dz = getStaticThickness(CS, 0.0, 0.0) * fx%US%Z_to_m
  call check_real_array(error, dz, [0., 0., 0., 0., 0.], more="z* static thickness of land", thr=1.0e-9)
  call end_regridding(CS)
  call test_fixture_end(fx)

  call init_regrid(fx, CS, "static_sigma", "SIGMA", ['ALE_COORDINATE_CONFIG = "PARAM"', &
                                                     'ALE_RESOLUTION = 0.3, 0.1, 0.1, 0.2, 0.3'])
  dz = getStaticThickness(CS, 10.0*m_to_Z, 1000.0*m_to_Z) * fx%US%Z_to_m
  call check_real_array(error, dz, 1010.0*[0.3, 0.1, 0.1, 0.2, 0.3], more="sigma static thickness", thr=1.0e-9)
  call end_regridding(CS)
  call test_fixture_end(fx)
end subroutine test_static_thickness

!> Write a file with the target densities of the interfaces and the resolution of the layers, in the form
!! that the HYBRID option of ALE_COORDINATE_CONFIG reads them
subroutine write_hycom_file(fx, filename, rho, dz)
  type(test_fixture_type), intent(in) :: fx !< The test fixture
  character(len=*),        intent(in) :: filename !< The name of the file to write
  real,                    intent(in) :: rho(:) !< The target densities of the interfaces [kg m-3]
  real,                    intent(in) :: dz(:) !< The resolution of the layers [m]
  type(vardesc) :: vars(2) ! The descriptions of the variables
  type(MOM_field) :: fields(2) ! The fields in the file
  type(MOM_netCDF_file) :: IO_handle ! The I/O handle of the file

  vars(1) = var_desc("rho", "kg m-3", "Target densities of the interfaces", '1', 'i', '1')
  vars(2) = var_desc("dz", "m", "Layer resolution", '1', 'L', '1')
  call create_MOM_file(IO_handle, trim(filename), vars, 2, fields, SINGLE_FILE, GV=fx%GV)
  call MOM_write_field(IO_handle, fields(1), rho)
  call MOM_write_field(IO_handle, fields(2), dz)
  call IO_handle%close()
end subroutine write_hycom_file

!> Diagnostic coordinates use parameter names with a prefix and a suffix, and a grid that is not extended to
!! the sea floor, and the uniform resolution of a rho coordinate comes from the layer densities
subroutine test_diag_coordinate(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(regridding_CS) :: CS ! The regridding control structure
  real :: Rlay_save(5) ! The layer densities of the vertical grid that the test replaces [R ~> kg m-3]
  real, allocatable :: res(:) ! The target resolution [m]
  integer :: k ! A layer index

  call test_fixture_init(fx, "diag_coord", [character(len=60) :: 'EQN_OF_STATE = "LINEAR"', &
                         'DIAG_DEF_Z = "UNIFORM:4,800."', 'DIAG_DEF_R = "UNIFORM"', 'DIAG_DEF_D = "PARAM"', &
                         'DIAG_RES_D = 10., 20., 30.'])
  ! The grid for diagnostics is not stretched to reach the sea floor
  call initialize_regridding(CS, fx%G, fx%GV, fx%US, fx%G%max_depth, fx%PF, mdl, "ZSTAR", "DIAG", "Z")
  call check_real_array(error, getCoordinateResolution(CS, undo_scaling=.true.), [200., 200., 200., 200.], &
                        more="diagnostic z* resolution is not extended to the sea floor", thr=1.0e-9)
  call end_regridding(CS)
  call initialize_regridding(CS, fx%G, fx%GV, fx%US, fx%G%max_depth, fx%PF, mdl, "ZSTAR", "DIAG", "D")
  call check_real_array(error, getCoordinateResolution(CS, undo_scaling=.true.), [10., 20., 30.], &
                        more="diagnostic z* resolution from parameters", thr=1.0e-9)
  call end_regridding(CS)
  ! A diagnostic density coordinate takes its range from the layer densities
  Rlay_save(:) = fx%GV%Rlay(:)
  do k = 1, 5 ; fx%GV%Rlay(k) = fx%US%kg_m3_to_R * (1020.0 + 2.0*real(k-1)) ; enddo
  call initialize_regridding(CS, fx%G, fx%GV, fx%US, fx%G%max_depth, fx%PF, mdl, "RHO", "DIAG", "R")
  call check_real_array(error, getCoordinateInterfaces(CS, undo_scaling=.true.), &
                        [1019., 1021., 1023., 1025., 1027., 1029.], more="diagnostic rho interfaces", thr=1.0e-9)
  call end_regridding(CS)
  fx%GV%Rlay(:) = Rlay_save(:)
  ! Without a definition, the diagnostic coordinate of a deep sea is the WOA09 one, as given in the source
  ! table.  The 32 layers reach 5250 m, which is as deep as the layers that cover the depth of 5000 m go.
  call initialize_regridding(CS, fx%G, fx%GV, fx%US, 5000.0*fx%US%m_to_Z, fx%PF, mdl, "ZSTAR", "DIAG", "W")
  res = getCoordinateResolution(CS, undo_scaling=.true.)
  call check(error, size(res), 32, more="number of layers of the default diagnostic coordinate for a deep sea")
  call check_real(error, sum(res), 5250.0, more="depth of the default diagnostic coordinate [m]", thr=1.0e-9)
  call end_regridding(CS)
  call test_fixture_end(fx)
end subroutine test_diag_coordinate

!> With the specific volume of the reference density, the z* grid of a column in terms of mass is the same as the
!! grid in terms of thickness
subroutine test_zstar_specific_volume(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(regridding_CS) :: CS ! The regridding control structure
  type(remapping_CS) :: remapCS ! A remapping control structure, which z* does not use
  type(thermo_var_ptrs) :: tv, tv_spv ! The thermodynamic states, with and without specific volume
  real, allocatable :: h(:,:,:), h_new(:,:,:), dzI(:,:,:) ! Thicknesses and interface motion [H ~> m or kg m-2]
  real, allocatable :: h_spv(:,:,:), dzI_spv(:,:,:) ! The same, with specific volume [H ~> m or kg m-2]

  call init_regrid(fx, CS, "zstar_spv", "ZSTAR", ['ALE_COORDINATE_CONFIG = "PARAM"', res_param])
  call set_layers(fx, h)
  call regrid_state(fx, CS, remapCS, h, tv, h_new, dzI)
  allocate(tv_spv%SpV_avg(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5), source=1.0/fx%GV%Rho0)
  tv_spv%valid_SpV_halo = 2
  call regrid_state(fx, CS, remapCS, h, tv_spv, h_spv, dzI_spv)
  call check_columns(error, "z* with specific volume", fx, h, h_spv, dzI_spv)
  call check_real_array(error, [h_spv(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:)*fx%GV%H_to_m], &
                        [h_new(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:)*fx%GV%H_to_m], &
                        more="grid is the same as with the thickness when the water has the reference density", &
                        thr=1.0e-9)
  call end_regridding(CS)
  call test_fixture_end(fx)
end subroutine test_zstar_specific_volume

!> Write a file with several profiles of the coordinate: the layer resolution, the layer maximum thicknesses,
!! and values at the interfaces, which are the target densities in two forms, the depths of the interfaces, and the
!! maximum depths of the interfaces.
subroutine write_coord_vars(fx, filename)
  type(test_fixture_type), intent(in) :: fx !< The test fixture
  character(len=*),        intent(in) :: filename !< The name of the file to write
  type(vardesc) :: vars(6) ! The descriptions of the variables
  type(MOM_field) :: fields(6) ! The fields in the file
  type(MOM_netCDF_file) :: IO_handle ! The I/O handle of the file

  vars(1) = var_desc("dz", "m", "Layer resolution", '1', 'L', '1')
  vars(2) = var_desc("h_max", "m", "Maximum layer thicknesses", '1', 'L', '1')
  vars(3) = var_desc("zint", "m", "Interface depths", '1', 'i', '1')
  vars(4) = var_desc("z_max", "m", "Maximum interface depths", '1', 'i', '1')
  vars(5) = var_desc("rho_i", "kg m-3", "Target densities of the interfaces", '1', 'i', '1')
  vars(6) = var_desc("rho", "kg m-3", "Target densities of the interfaces, without units checks", '1', 'i', '1')
  call create_MOM_file(IO_handle, trim(filename), vars, 6, fields, SINGLE_FILE, GV=fx%GV)
  call MOM_write_field(IO_handle, fields(1), [100., 150., 250., 300., 200.])
  call MOM_write_field(IO_handle, fields(2), [220., 220., 220., 220., 1000.])
  call MOM_write_field(IO_handle, fields(3), [0., 100., 250., 500., 800., 1000.])
  call MOM_write_field(IO_handle, fields(4), [0., 80., 200., 400., 700., 1000.])
  call MOM_write_field(IO_handle, fields(5), [1005., 1013., 1015., 1017., 1019., 1035.])
  call MOM_write_field(IO_handle, fields(6), [1012., 1016., 1020., 1024., 1028., 1032.])
  call IO_handle%close()
end subroutine write_coord_vars

!> The target resolution and interface densities can be read from a file, as the resolution of the layers,
!! as the interface depths or as the interface densities
subroutine test_coordinate_files(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(regridding_CS) :: CS ! The regridding control structure

  call test_fixture_init(fx, "coord_files_setup")
  call write_coord_vars(fx, "coord_vars_test.nc")
  call test_fixture_end(fx)

  call check_config(error, "file_default", "ZSTAR", "FILE:./coord_vars_test.nc", [100., 150., 250., 300., 200.])
  call check_config(error, "file_dz", "ZSTAR", "FILE:./coord_vars_test.nc,dz", [100., 150., 250., 300., 200.])
  call check_config(error, "file_interfaces", "ZSTAR", "FILE:./coord_vars_test.nc,interfaces=zint", &
                    [100., 150., 250., 300., 200.])
  ! A file name that does not start with a directory is looked for in INPUTDIR, which is the current directory.
  call check_config(error, "file_inputdir", "ZSTAR", "FILE:coord_vars_test.nc,dz", [100., 150., 250., 300., 200.])
  ! The densities of the interfaces are read directly, rather than a resolution.
  call init_regrid(fx, CS, "file_rho_interfaces", "RHO", [character(len=100) :: 'EQN_OF_STATE = "LINEAR"', &
                   'ALE_COORDINATE_CONFIG = "FILE:./coord_vars_test.nc,interfaces=rho_i"'])
  call check_real_array(error, getCoordinateInterfaces(CS, undo_scaling=.true.), &
                        [1005., 1013., 1015., 1017., 1019., 1035.], more="target densities read from a file", &
                        thr=1.0e-9)
  call end_regridding(CS)
  call test_fixture_end(fx)
end subroutine test_coordinate_files

!> A rho coordinate whose interface densities come from a function.  With a linear equation of state and
!! a density that increases linearly with depth, the interfaces are where the density is the target.
subroutine test_rho_function(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(regridding_CS) :: CS ! The regridding control structure
  type(remapping_CS) :: remapCS ! The remapping control structure
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  type(EOS_type), target :: EOS ! The equation of state
  type(rho_CS) :: rho_copy ! A copy of the rho column builder of the control structure
  real, allocatable :: h(:,:,:), h_new(:,:,:), dzI(:,:,:) ! Thicknesses and interface motion [H ~> m or kg m-2]
  real, allocatable :: h_down(:,:,:) ! The thicknesses with integration downward [H ~> m or kg m-2]
  real, allocatable :: frac(:,:) ! The fraction of the cell covered by the ice shelf [nondim]
  real :: zi(6) ! The interface positions from the copy of the column builder [H ~> m or kg m-2]
  real :: h_neglect, h_neglect_edge ! Negligible thicknesses [H ~> m or kg m-2]
  real :: tot ! The total thickness of a column [m]
  logical :: do_conv, do_unmix ! The pre-adjustment requirements
  integer :: i, j ! Grid indices

  ! The interface densities are 1005, 1013, then rho_3 + 2 drho (0.5, 0.75, 0.75 + drho_min), then 1035 kg m-3.
  call init_regrid(fx, CS, "rho_function", "RHO", [character(len=100) :: 'EQN_OF_STATE = "LINEAR"', &
                   'ALE_COORDINATE_CONFIG = "RFNC1:5,1005.,1013.,1011.,4.,1035.,0.25"'])
  call check(error, get_regrid_size(CS), 5, more="rho coordinate layers")
  call check_real_array(error, getCoordinateInterfaces(CS, undo_scaling=.true.), &
                        [1005., 1013., 1015., 1017., 1019., 1035.], more="interface densities [kg m-3]", thr=1.0e-9)
  call check_real_array(error, getCoordinateInterfaces(CS) * fx%US%R_to_kg_m3, &
                        [1005., 1013., 1015., 1017., 1019., 1035.], more="interface densities in internal units", &
                        thr=1.0e-9)
  call check(error, trim(getCoordinateUnits(CS)), "kg/m3", more="units of the rho coordinate")
  call check(error, trim(getCoordinateShortName(CS)), "rho", more="short name of the rho coordinate")
  call check_real_array(error, getStaticThickness(CS, 0.0, 1000.0*fx%US%m_to_Z), [0., 0., 0., 0., 0.], &
                        more="a rho coordinate has no static thickness", thr=0.0)
  call regridding_preadjust_reqs(CS, do_conv, do_unmix)
  call check(error, do_conv, .true., more="the rho coordinate needs convective adjustment")
  call check(error, do_unmix, .false., more="the rho coordinate does not need unmixing")

  call set_layers(fx, h)
  call set_linear_state(fx, h, EOS, tv)
  call initialize_remapping(remapCS, "PLM", answer_date=99991231)
  call regrid_state(fx, CS, remapCS, h, tv, h_new, dzI)
  call check_columns(error, "rho", fx, h, h_new, dzI)
  do j = fx%G%jsc, fx%G%jec ; do i = fx%G%isc, fx%G%iec
    ! Density is 1010 + 0.02 d at d meters below the top of the column, so the density 1013 is 150 m below it.
    ! Then the interfaces are 250, 350 and 450 m below it, and the last layer reaches the sea floor.
    tot = column_total_m(fx%G, i, j)
    call check_real_array(error, h_new(i,j,:)*fx%GV%H_to_m, [150., 100., 100., 100., tot-450.], &
                          more="rho layers are between the depths of the target densities", thr=1.0e-6)
  enddo ; enddo
  ! The rho grid does not depend on whether there is an ice shelf, as the top of the column is not used
  allocate(frac(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.5)
  h_down = h_new
  deallocate(h_new, dzI)
  call regrid_state(fx, CS, remapCS, h, tv, h_new, dzI, frac_shelf_h=frac)
  call check_real_array(error, [h_new(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:)*fx%GV%H_to_m], &
                        [h_down(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:)*fx%GV%H_to_m], &
                        more="rho layers with an ice shelf", thr=1.0e-9)
  deallocate(frac)
  ! Integrating the interface positions downward from the surface changes the interface motion but not the layers
  call set_regrid_params(CS, integrate_downward_for_e=.true.)
  h_down = h_new
  deallocate(h_new, dzI)
  call regrid_state(fx, CS, remapCS, h, tv, h_new, dzI)
  call check_columns(error, "rho integrating downward", fx, h, h_new, dzI)
  call check_real_array(error, [h_new(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:)*fx%GV%H_to_m], &
                        [h_down(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:)*fx%GV%H_to_m], &
                        more="direction of integration does not change the rho layers", thr=1.0e-6)
  call set_regrid_params(CS, integrate_downward_for_e=.false.)
  ! The control structure that is returned for diagnostics builds the same grid
  rho_copy = get_rho_CS(CS)
  h_neglect = set_h_neglect(fx%GV, 99991231, h_neglect_edge)
  call build_rho_column(rho_copy, 5, depth_m*fx%GV%m_to_H, h(fx%G%isc,fx%G%jsc,:), tv%T(fx%G%isc,fx%G%jsc,:), &
                        tv%S(fx%G%isc,fx%G%jsc,:), tv%eqn_of_state, zi, h_neglect=h_neglect, &
                        h_neglect_edge=h_neglect_edge)
  call check_real_array(error, (zi(1:5) - zi(2:6))*fx%GV%H_to_m, h_new(fx%G%isc,fx%G%jsc,:)*fx%GV%H_to_m, &
                        more="column builder copy gives the same layers as the regridding", thr=1.0e-9)
  call end_remapping(remapCS)
  call end_state(tv)
  deallocate(h, h_new, dzI, h_down)
  call end_regridding(CS)
  call test_fixture_end(fx)
end subroutine test_rho_function

!> The default rho coordinate is spaced uniformly between densities that are half a layer beyond the layer
!! densities of the vertical grid
subroutine test_rho_from_GV(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(regridding_CS) :: CS ! The regridding control structure
  real :: Rlay_save(5) ! The layer densities of the vertical grid that the test replaces [R ~> kg m-3]
  integer :: k ! A layer index

  call test_fixture_init(fx, "rho_from_GV", [character(len=40) :: 'EQN_OF_STATE = "LINEAR"'])
  Rlay_save(:) = fx%GV%Rlay(:)
  do k = 1, 5 ; fx%GV%Rlay(k) = fx%US%kg_m3_to_R * (1020.0 + 2.0*real(k-1)) ; enddo
  call initialize_regridding(CS, fx%G, fx%GV, fx%US, fx%G%max_depth, fx%PF, mdl, "RHO", "", "")
  ! The outer interfaces are half a layer spacing (1 kg m-3) beyond the first and last layer densities
  ! and the interior ones are 2 kg m-3 apart.
  call check_real_array(error, getCoordinateInterfaces(CS, undo_scaling=.true.), &
                        [1019., 1021., 1023., 1025., 1027., 1029.], more="rho interfaces from layer densities", &
                        thr=1.0e-9)
  call check_real_array(error, getCoordinateResolution(CS, undo_scaling=.true.), [(2.0, k=1,5)], &
                        more="uniform spacing of the density coordinate", thr=1.0e-9)
  call end_regridding(CS)
  fx%GV%Rlay(:) = Rlay_save(:)
  call test_fixture_end(fx)

  ! The target densities can also be set after the coordinate has been set up
  call test_fixture_init(fx, "rho_set_targets", [character(len=40) :: 'EQN_OF_STATE = "LINEAR"'])
  do k = 1, 5 ; fx%GV%Rlay(k) = fx%US%kg_m3_to_R * (1020.0 + 2.0*real(k-1)) ; enddo
  call initialize_regridding(CS, fx%G, fx%GV, fx%US, fx%G%max_depth, fx%PF, mdl, "RHO", "", "")
  call set_target_densities(CS, fx%US%kg_m3_to_R*[1000., 1001., 1002., 1003., 1004., 1010.])
  call check_real_array(error, getCoordinateInterfaces(CS, undo_scaling=.true.), &
                        [1000., 1001., 1002., 1003., 1004., 1010.], more="target densities set directly", thr=1.0e-9)
  ! The layer densities of the vertical grid are the ones that were set when the coordinate was created, plus
  ! 10 kg m-3, so the targets are those of the first case, plus 10 kg m-3.
  do k = 1, 5 ; fx%GV%Rlay(k) = fx%US%kg_m3_to_R * (1030.0 + 2.0*real(k-1)) ; enddo
  call set_target_densities_from_GV(fx%GV, fx%US, CS)
  call check_real_array(error, getCoordinateInterfaces(CS, undo_scaling=.true.), &
                        [1029., 1031., 1033., 1035., 1037., 1039.], more="target densities from the vertical grid", &
                        thr=1.0e-9)
  call end_regridding(CS)
  fx%GV%Rlay(:) = Rlay_save(:)
  call test_fixture_end(fx)
end subroutine test_rho_from_GV

!> Regrid a state to a HyCOM1 grid that was read from a file and check the properties that every regridding has
subroutine test_hycom1(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(regridding_CS) :: CS ! The regridding control structure
  type(remapping_CS) :: remapCS ! The remapping control structure
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  type(EOS_type), target :: EOS ! The equation of state
  real, allocatable :: h(:,:,:), h_new(:,:,:), dzI(:,:,:) ! Thicknesses and interface motion [H ~> m or kg m-2]
  real :: z_star, z_new ! Depths of an interface below the surface on the z* and new grids [m]
  real, parameter :: res(5) = [100., 150., 250., 300., 200.] ! The target resolution in the file [m]
  real, allocatable :: h_shelf(:,:,:), dzI_shelf(:,:,:) ! Thicknesses and motion with an ice shelf [H ~> m or kg m-2]
  real, allocatable :: frac(:,:) ! The fraction of the cell covered by the ice shelf [nondim]
  logical :: do_conv, do_unmix ! The pre-adjustment requirements
  integer :: i, j, k, n ! Grid indices

  call test_fixture_init(fx, "hycom1_setup")
  call write_hycom_file(fx, "hycom1_regrid_test.nc", [1012., 1016., 1020., 1024., 1028., 1032.], &
                        [100., 150., 250., 300., 200.])
  call test_fixture_end(fx)

  do n = 1, 2
    ! The column thickness changes in the regridding in the first case, which keeps the original bug, and
    ! cannot in the second, where the thickness is conserved exactly.
    call init_regrid(fx, CS, "hycom1_main"//to_string(n), "HYCOM1", [character(len=100) :: &
                     'EQN_OF_STATE = "LINEAR"', 'ALE_COORDINATE_CONFIG = "HYBRID:./hycom1_regrid_test.nc,rho,dz"', &
                     'HYCOM1_REGRID_CONSERVATION_BUG = '//merge("True ", "False", n==1)])
    call check(error, get_regrid_size(CS), 5, more="HyCOM1 layers")
    call check_real_array(error, getCoordinateInterfaces(CS, undo_scaling=.true.), &
                          [0., 100., 250., 500., 800., 1000.], more="HyCOM1 nominal interfaces", thr=1.0e-9)
    call check(error, trim(getCoordinateShortName(CS)), "z-rho", more="short name of the HyCOM1 coordinate")
    call check(error, trim(getCoordinateUnits(CS)), "meter", more="units of the HyCOM1 coordinate")
    call regridding_preadjust_reqs(CS, do_conv, do_unmix)
    call check(error, do_conv .or. do_unmix, .false., more="HyCOM1 needs no pre-adjustment")
    call set_layers(fx, h)
    call set_linear_state(fx, h, EOS, tv)
    call initialize_remapping(remapCS, "PLM", answer_date=99991231)
    call regrid_state(fx, CS, remapCS, h, tv, h_new, dzI)
    call check_columns(error, "HyCOM1", fx, h, h_new, dzI)
    if (n == 2) then
      ! When there is an ice shelf the grid is built down from the base of the ice, but the same properties hold
      allocate(frac(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.5)
      call regrid_state(fx, CS, remapCS, h, tv, h_shelf, dzI_shelf, frac_shelf_h=frac)
      call check_columns(error, "HyCOM1 with an ice shelf", fx, h, h_shelf, dzI_shelf)
      deallocate(frac, h_shelf, dzI_shelf)
    endif
    do j = fx%G%jsc, fx%G%jec ; do i = fx%G%isc, fx%G%iec
      z_star = 0.0 ; z_new = 0.0
      do k = 1, 4
        z_star = z_star + res(k) * column_total_m(fx%G, i, j) / depth_m
        z_new = z_new + h_new(i,j,k) * fx%GV%H_to_m
        call check(error, z_new >= z_star - 1.0e-9, .true., &
                   more="HyCOM1 interfaces are at least as deep as the z* grid")
      enddo
    enddo ; enddo
    call end_remapping(remapCS)
    call end_state(tv)
    deallocate(h, h_new, dzI)
    call end_regridding(CS)
    call test_fixture_end(fx)
  enddo
end subroutine test_hycom1

!> Write a file with 3-d fields of the target densities of the interfaces and the resolution of the layers, that
!! are the same everywhere, in the form that the HYBRID_3D option of ALE_COORDINATE_CONFIG reads them
subroutine write_hycom_3d_file(fx, filename, rho, dz)
  type(test_fixture_type), intent(in) :: fx !< The test fixture
  character(len=*),        intent(in) :: filename !< The name of the file to write
  real,                    intent(in) :: rho(:) !< The target densities of the interfaces [kg m-3]
  real,                    intent(in) :: dz(:) !< The resolution of the layers [m]
  type(vardesc) :: vars(2) ! The descriptions of the variables
  type(MOM_field) :: fields(2) ! The fields in the file
  type(MOM_infra_file) :: IO_handle ! The I/O handle of the file
  real, allocatable :: rho3d(:,:,:), dz3d(:,:,:) ! The 3-d fields to write [kg m-3] and [m]
  integer :: k ! A layer index

  allocate(rho3d(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, size(rho)))
  allocate(dz3d(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, size(dz)))
  do k = 1, size(rho) ; rho3d(:,:,k) = rho(k) ; enddo
  do k = 1, size(dz) ; dz3d(:,:,k) = dz(k) ; enddo
  vars(1) = var_desc("rho3d", "kg m-3", "Target densities of the interfaces", 'h', 'i', '1')
  vars(2) = var_desc("dz3d", "m", "Layer resolution", 'h', 'L', '1')
  call create_MOM_file(IO_handle, trim(filename), vars, 2, fields, SINGLE_FILE, G=fx%G, GV=fx%GV)
  call MOM_write_field(IO_handle, fields(1), fx%G%Domain, rho3d)
  call MOM_write_field(IO_handle, fields(2), fx%G%Domain, dz3d)
  call IO_handle%close()
end subroutine write_hycom_3d_file

!> A HyCOM1 coordinate that is read as 3-d fields, which are the same everywhere, regrids as the HyCOM1 coordinate
!! with the same 1-d profiles
subroutine test_hycom1_3d(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(regridding_CS) :: CS ! The regridding control structure
  type(remapping_CS) :: remapCS ! The remapping control structure
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  type(EOS_type), target :: EOS ! The equation of state
  real, allocatable :: h(:,:,:), h_new(:,:,:), dzI(:,:,:) ! Thicknesses and interface motion [H ~> m or kg m-2]
  real, allocatable :: h_ref(:,:,:), dzI_ref(:,:,:) ! The same, from the 1-d coordinate [H ~> m or kg m-2]
  character(len=100) :: config_1d(2), config_3d(2) ! The coordinate configurations
  real :: res_nominal(5,2) ! The resolution of the coordinate in each case [m]
  integer :: n ! A case index

  call test_fixture_init(fx, "hycom1_3d_setup")
  call write_hycom_file(fx, "hycom1_1d_test.nc", [1012., 1016., 1020., 1024., 1028., 1032.], &
                        [100., 150., 250., 300., 200.])
  call write_hycom_3d_file(fx, "hycom1_3d_test.nc", [1012., 1016., 1020., 1024., 1028., 1032.], &
                           [100., 150., 250., 300., 200.])
  call test_fixture_end(fx)

  ! The first case has the resolution in the file and the second has the resolution from a function
  res_nominal(:,1) = 200.0 ; res_nominal(:,2) = [2., 101., 200., 299., 398.]
  config_1d(1) = 'ALE_COORDINATE_CONFIG = "HYBRID:./hycom1_1d_test.nc,rho,dz"'
  config_3d(1) = 'ALE_COORDINATE_CONFIG = "HYBRID_3D:./hycom1_3d_test.nc,rho3d,dz3d"'
  config_1d(2) = 'ALE_COORDINATE_CONFIG = "HYBRID:./hycom1_1d_test.nc,rho,FNC1:2,1000.0,1.0,0.01"'
  config_3d(2) = 'ALE_COORDINATE_CONFIG = "HYBRID_3D:./hycom1_3d_test.nc,rho3d,FNC1:2,1000.0,1.0,0.01"'
  do n = 1, 2
    call init_regrid(fx, CS, "hycom1_1d"//to_string(n), "HYCOM1", [character(len=100) :: &
                     'EQN_OF_STATE = "LINEAR"', 'HYCOM1_REGRID_CONSERVATION_BUG = False', config_1d(n)])
    call set_layers(fx, h)
    call set_linear_state(fx, h, EOS, tv)
    call initialize_remapping(remapCS, "PLM", answer_date=99991231)
    call regrid_state(fx, CS, remapCS, h, tv, h_ref, dzI_ref)
    call end_regridding(CS)
    call test_fixture_end(fx)

    call init_regrid(fx, CS, "hycom1_3d"//to_string(n), "HYCOM1", [character(len=100) :: &
                     'EQN_OF_STATE = "LINEAR"', 'HYCOM1_REGRID_CONSERVATION_BUG = False', config_3d(n)])
    call check_real_array(error, getCoordinateResolution(CS, undo_scaling=.true.), &
                          res_nominal(:,n), &
                          more="nominal 1-d resolution of the 3-d coordinate", thr=1.0e-9)
    call regrid_state(fx, CS, remapCS, h, tv, h_new, dzI)
    call check_columns(error, "HyCOM1 3-d", fx, h, h_new, dzI)
    call check_real_array(error, [h_new(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:)*fx%GV%H_to_m], &
                          [h_ref(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:)*fx%GV%H_to_m], &
                          more="3-d HyCOM1 coordinate that is uniform gives the 1-d result, case "//to_string(n), &
                          thr=1.0e-9)
    call end_remapping(remapCS)
    call end_state(tv)
    deallocate(h, h_new, dzI, h_ref, dzI_ref)
    call end_regridding(CS)
    call test_fixture_end(fx)
  enddo
end subroutine test_hycom1_3d

!> A HyCOM1 coordinate with a different resolution in shallow water uses a target resolution that varies
!! across the domain
subroutine test_hycom1_shallow(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(regridding_CS) :: CS ! The regridding control structure
  type(remapping_CS) :: remapCS ! The remapping control structure
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  type(EOS_type), target :: EOS ! The equation of state
  real, allocatable :: h(:,:,:), h_new(:,:,:), dzI(:,:,:) ! Thicknesses and interface motion [H ~> m or kg m-2]
  character(len=60) :: shallow(2) ! The shallow resolution lines of the parameter file
  integer :: n ! A case index

  call test_fixture_init(fx, "hycom1_shallow_setup")
  call write_hycom_file(fx, "hycom1_shallow_test.nc", [1012., 1016., 1020., 1024., 1028., 1032.], &
                        [200., 200., 200., 200., 200.])
  call test_fixture_end(fx)

  ! The shallow resolution adds up to more than the depth of the sea floor in the first case, so the grid is
  ! the shallow one, and less than the depth in the second.
  shallow(1) = 'SHALLOW_ALE_RESOLUTION = 250., 250., 250., 250., 250.'
  shallow(2) = 'SHALLOW_ALE_RESOLUTION = 50., 50., 50., 50., 50.'
  do n = 1, 2
    call init_regrid(fx, CS, "hycom1_shallow"//to_string(n), "HYCOM1", [character(len=100) :: &
                     'EQN_OF_STATE = "LINEAR"', 'HYCOM1_REGRID_CONSERVATION_BUG = False', &
                     'ALE_COORDINATE_CONFIG = "HYBRID:./hycom1_shallow_test.nc,rho,dz"', trim(shallow(n))])
    call set_layers(fx, h)
    call set_linear_state(fx, h, EOS, tv)
    call initialize_remapping(remapCS, "PLM", answer_date=99991231)
    call regrid_state(fx, CS, remapCS, h, tv, h_new, dzI)
    call check_columns(error, "HyCOM1 with shallow resolution "//to_string(n), fx, h, h_new, dzI)
    call end_remapping(remapCS)
    call end_state(tv)
    deallocate(h, h_new, dzI)
    call end_regridding(CS)
    call test_fixture_end(fx)
  enddo
end subroutine test_hycom1_shallow

!> The adaptive coordinate, with parameters set from the parameter file
subroutine test_adaptive(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(regridding_CS) :: CS ! The regridding control structure
  type(remapping_CS) :: remapCS ! The remapping control structure
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  type(EOS_type), target :: EOS ! The equation of state
  real, allocatable :: h(:,:,:), h_new(:,:,:), dzI(:,:,:) ! Thicknesses and interface motion [H ~> m or kg m-2]

  call init_regrid(fx, CS, "adaptive", "ADAPTIVE", [character(len=60) :: 'EQN_OF_STATE = "LINEAR"', &
                   'ADAPT_TIME_RATIO = 0.2', 'ADAPT_ZOOM_DEPTH = 100.', 'ADAPT_ALPHA = 0.5'])
  call check(error, get_regrid_size(CS), 5, more="adaptive layers")
  call check(error, trim(getCoordinateShortName(CS)), "adaptive", more="short name of the adaptive coordinate")
  call check(error, trim(getCoordinateUnits(CS)), "meter", more="units of the adaptive coordinate")
  call check_real_array(error, getCoordinateInterfaces(CS, undo_scaling=.true.), &
                        [0., 200., 400., 600., 800., 1000.], more="adaptive nominal interfaces", thr=1.0e-9)
  call set_layers(fx, h)
  call set_linear_state(fx, h, EOS, tv)
  call initialize_remapping(remapCS, "PLM", answer_date=99991231)
  call regrid_state(fx, CS, remapCS, h, tv, h_new, dzI)
  call check_columns(error, "adaptive", fx, h, h_new, dzI)
  call set_regrid_params(CS, adaptTimeRatio=0.05, adaptZoom=50.0*fx%GV%m_to_H, adaptZoomCoeff=0.1, &
                         adaptBuoyCoeff=0.4, adaptAlpha=0.25, adaptDoMin=.true., adaptDrho0=fx%US%kg_m3_to_R)
  deallocate(h_new, dzI)
  call regrid_state(fx, CS, remapCS, h, tv, h_new, dzI)
  call check_columns(error, "adaptive with other parameters", fx, h, h_new, dzI)
  call end_remapping(remapCS)
  call end_state(tv)
  deallocate(h, h_new, dzI)
  call end_regridding(CS)
  call test_fixture_end(fx)
end subroutine test_adaptive

!> The coordinate that is written to a file by write_regrid_file is what the coordinate configuration
!! reads back from that file
subroutine test_coord_file_round_trip(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call round_trip(error, "ZSTAR", "zstar_regrid_test.nc", res_param)
  call round_trip(error, "SIGMA", "sigma_regrid_test.nc", "ALE_RESOLUTION = 0.3, 0.1, 0.1, 0.2, 0.3")
end subroutine test_coord_file_round_trip

!> Write the coordinate of one mode to a file with write_regrid_file and read it back
subroutine round_trip(error, mode, file, res_line)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  character(len=*),              intent(in)    :: mode !< The coordinate mode
  character(len=*),              intent(in)    :: file !< The name of the file
  character(len=*),              intent(in)    :: res_line !< The line of parameter text with the resolution
  type(test_fixture_type) :: fx ! The test fixture
  type(regridding_CS) :: CS, CS2 ! The regridding control structures that are written and read

  call init_regrid(fx, CS, "round_trip_write_"//mode, mode, [character(len=60) :: 'ALE_COORDINATE_CONFIG = "PARAM"', &
                   res_line])
  call write_regrid_file(CS, fx%GV, "./"//file)
  call test_fixture_end(fx)
  call init_regrid(fx, CS2, "round_trip_read_"//mode, mode, &
                   [character(len=60) :: 'ALE_COORDINATE_CONFIG = "FILE:./'//file//',ds"'])
  call check(error, get_regrid_size(CS2), get_regrid_size(CS), more=mode//": layers read from the file")
  call check_real_array(error, getCoordinateResolution(CS2, undo_scaling=.true.), &
                        getCoordinateResolution(CS, undo_scaling=.true.), &
                        more=mode//": resolution read back from the file", thr=1.0e-9)
  call end_regridding(CS2)
  call end_regridding(CS)
  call test_fixture_end(fx)
end subroutine round_trip

!> The maximum depth of every interface and the maximum thickness of every layer can be set from the
!! parameter file in several ways, and limit the HyCOM1 grid
subroutine test_max_depths(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(regridding_CS) :: CS ! The regridding control structure
  type(remapping_CS) :: remapCS ! The remapping control structure
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  type(EOS_type), target :: EOS ! The equation of state
  real, allocatable :: h(:,:,:), h_new(:,:,:), dzI(:,:,:) ! Thicknesses and interface motion [H ~> m or kg m-2]
  real :: zmax(6) ! The maximum depths of the interfaces [m]
  real :: hmax(5) ! The maximum thicknesses of the layers [m]
  real :: z_new ! The depth of an interface below the surface [m]
  real :: z_lim(4, 4) ! The maximum depths of the interfaces for each of the configurations [m]
  real :: h_lim(5, 4) ! The maximum thicknesses of the layers for each of the configurations [m]
  character(len=90) :: depth_cfg(4) ! The configurations of the maximum interface depths
  character(len=90) :: thick_cfg(4) ! The configurations of the maximum layer thicknesses
  integer :: n, i, j, k ! Case and grid indices

  call test_fixture_init(fx, "max_depths_setup")
  call write_coord_vars(fx, "max_depths_test.nc")
  call test_fixture_end(fx)

  ! In the first column the unconstrained interfaces are 300, 500, 700 and 950 m deep, deeper than any of these maxima
  ! so the interfaces are at the maximum depths.  The depths from the function are the sums of its thicknesses,
  ! 2, 2+101, 2+101+200 and 2+101+200+299 m.
  depth_cfg(1) = 'MAXIMUM_INT_DEPTH_CONFIG = "PARAM"'
  depth_cfg(2) = 'MAXIMUM_INT_DEPTH_CONFIG = "FNC1:2,1000.0,1.0,0.01"'
  depth_cfg(3) = 'MAXIMUM_INT_DEPTH_CONFIG = "FILE:./max_depths_test.nc,z_max"'
  ! The file of the fourth case is found relative to the input directory.
  depth_cfg(4) = 'MAXIMUM_INT_DEPTH_CONFIG = "FILE:max_depths_test.nc,z_max"'
  z_lim(:,1) = [80., 200., 400., 700.] ; z_lim(:,2) = [2., 103., 303., 602.] ; z_lim(:,3) = z_lim(:,1)
  z_lim(:,4) = z_lim(:,1)
  do n = 1, 4
    call init_regrid(fx, CS, "max_depths"//to_string(n), "HYCOM1", [character(len=90) :: &
                     'EQN_OF_STATE = "LINEAR"', 'ALE_COORDINATE_CONFIG = "HYBRID:./max_depths_test.nc,rho,dz"', &
                     'MAXIMUM_INTERFACE_DEPTHS = 0., 80., 200., 400., 700., 1000.', &
                     'HYCOM1_REGRID_CONSERVATION_BUG = False', trim(depth_cfg(n))])
    call set_layers(fx, h)
    call set_linear_state(fx, h, EOS, tv)
    call initialize_remapping(remapCS, "PLM", answer_date=99991231)
    call regrid_state(fx, CS, remapCS, h, tv, h_new, dzI)
    call check_columns(error, "HyCOM1 with maximum depths "//to_string(n), fx, h, h_new, dzI)
    do j = fx%G%jsc, fx%G%jec ; do i = fx%G%isc, fx%G%iec
      z_new = 0.0
      do k = 1, 4
        z_new = z_new + h_new(i,j,k) * fx%GV%H_to_m
        call check_real(error, z_new, z_lim(k,n), more="interface is at its maximum depth, case "//to_string(n), &
                        thr=1.0e-6)
      enddo
    enddo ; enddo
    call end_remapping(remapCS)
    call end_state(tv)
    deallocate(h, h_new, dzI)
    call end_regridding(CS)
    call test_fixture_end(fx)
  enddo

  ! The unconstrained layers are 300, 200, 200, 250 and 50 m thick in the first column, so the first and fourth
  ! layers are cut to the maximum thickness of 220 m, and the function, 100 + 50 (k-1)/... gives thicknesses of
  ! 100, 150, 200, 250 and 300 m, which just add up to the depth, so the layers are at those thicknesses.
  thick_cfg(1) = 'MAX_LAYER_THICKNESS_CONFIG = "PARAM"'
  thick_cfg(2) = 'MAX_LAYER_THICKNESS_CONFIG = "FILE:./max_depths_test.nc,h_max"'
  thick_cfg(3) = 'MAX_LAYER_THICKNESS_CONFIG = "FNC1:100,1000.0,1.0,0.01"'
  thick_cfg(4) = 'MAX_LAYER_THICKNESS_CONFIG = "FILE:max_depths_test.nc,h_max"'
  h_lim(:,1) = [220., 220., 220., 220., 1000.] ; h_lim(:,2) = h_lim(:,1) ; h_lim(:,3) = [100., 150., 200., 250., 300.]
  h_lim(:,4) = h_lim(:,1)
  do n = 1, 4
    call init_regrid(fx, CS, "max_thickness"//to_string(n), "HYCOM1", [character(len=90) :: &
                     'EQN_OF_STATE = "LINEAR"', 'ALE_COORDINATE_CONFIG = "HYBRID:./max_depths_test.nc,rho,dz"', &
                     'MAX_LAYER_THICKNESS = 220., 220., 220., 220., 1000.', &
                     'HYCOM1_REGRID_CONSERVATION_BUG = False', trim(thick_cfg(n))])
    call set_layers(fx, h)
    call set_linear_state(fx, h, EOS, tv)
    call initialize_remapping(remapCS, "PLM", answer_date=99991231)
    call regrid_state(fx, CS, remapCS, h, tv, h_new, dzI)
    call check_columns(error, "HyCOM1 with maximum thicknesses "//to_string(n), fx, h, h_new, dzI)
    do j = fx%G%jsc, fx%G%jec ; do i = fx%G%isc, fx%G%iec ; do k = 1, 4
      call check(error, h_new(i,j,k)*fx%GV%H_to_m <= h_lim(k,n) + 1.0e-6, .true., &
                 more="layer is no thicker than its maximum thickness, case "//to_string(n))
    enddo ; enddo ; enddo
    call end_remapping(remapCS)
    call end_state(tv)
    deallocate(h, h_new, dzI)
    call end_regridding(CS)
    call test_fixture_end(fx)
  enddo

  ! The maximum depths can also be set directly after the coordinate has been set up.
  call init_regrid(fx, CS, "max_depths_direct", "HYCOM1", [character(len=90) :: &
                   'EQN_OF_STATE = "LINEAR"', 'ALE_COORDINATE_CONFIG = "HYBRID:./max_depths_test.nc,rho,dz"', &
                   'HYCOM1_REGRID_CONSERVATION_BUG = False'])
  zmax = [0., 80., 200., 400., 700., 1000.]
  hmax = [220., 220., 220., 220., 1000.]
  call set_layers(fx, h)
  call set_linear_state(fx, h, EOS, tv)
  call initialize_remapping(remapCS, "PLM", answer_date=99991231)
  call regrid_state(fx, CS, remapCS, h, tv, h_new, dzI)
  call check(error, sum(h_new(fx%G%isc,fx%G%jsc,1:4))*fx%GV%H_to_m > 700.0, .true., &
             more="the unconstrained grid is deeper than the maximum depths")
  deallocate(h_new, dzI)
  call set_regrid_max_depths(CS, zmax*fx%GV%m_to_H)
  call regrid_state(fx, CS, remapCS, h, tv, h_new, dzI)
  call check_columns(error, "HyCOM1 with maximum depths set directly", fx, h, h_new, dzI)
  do j = fx%G%jsc, fx%G%jec ; do i = fx%G%isc, fx%G%iec
    z_new = 0.0
    do k = 1, 4
      z_new = z_new + h_new(i,j,k) * fx%GV%H_to_m
      call check_real(error, z_new, zmax(k+1), more="interface is at its maximum depth", thr=1.0e-6)
    enddo
  enddo ; enddo
  deallocate(h_new, dzI)

  ! The unconstrained layers are 300, 200, 200, 250 and 50 m thick in the first column, so the first and fourth
  ! layers are cut to the maximum thickness, which the other layers are within.
  call end_regridding(CS)
  call test_fixture_end(fx)
  call init_regrid(fx, CS, "max_thickness_direct", "HYCOM1", [character(len=90) :: &
                   'EQN_OF_STATE = "LINEAR"', 'ALE_COORDINATE_CONFIG = "HYBRID:./max_depths_test.nc,rho,dz"', &
                   'HYCOM1_REGRID_CONSERVATION_BUG = False'])
  call set_regrid_max_thickness(CS, hmax*fx%GV%m_to_H)
  call regrid_state(fx, CS, remapCS, h, tv, h_new, dzI)
  call check_columns(error, "HyCOM1 with maximum thicknesses set directly", fx, h, h_new, dzI)
  do j = fx%G%jsc, fx%G%jec ; do i = fx%G%isc, fx%G%iec ; do k = 1, 4
    call check(error, h_new(i,j,k)*fx%GV%H_to_m <= hmax(k) + 1.0e-6, .true., &
               more="layer is no thicker than its maximum thickness, set directly")
  enddo ; enddo ; enddo
  call end_remapping(remapCS)
  call end_state(tv)
  deallocate(h, h_new, dzI)
  call end_regridding(CS)
  call test_fixture_end(fx)
end subroutine test_max_depths

!> Which pre-adjustment steps each coordinate asks for
subroutine test_preadjust_reqs(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(regridding_CS) :: CS ! The regridding control structure
  character(len=18) :: modes(3) ! The coordinate modes
  logical :: do_conv, do_unmix ! The pre-adjustment requirements
  integer :: n ! A coordinate index

  modes = [character(len=18) :: "ZSTAR", "SIGMA", "SIGMA_SHELF_ZSTAR"]
  do n = 1, 3
    call init_regrid(fx, CS, "preadjust_"//trim(modes(n)), trim(modes(n)), [character(len=40) :: 'MIN_THICKNESS = 0.1'])
    call regridding_preadjust_reqs(CS, do_conv, do_unmix)
    call check(error, do_conv, .false., more=trim(modes(n))//" does not need convective adjustment")
    call check(error, do_unmix, .false., more=trim(modes(n))//" does not need unmixing")
    call end_regridding(CS)
    call test_fixture_end(fx)
  enddo
end subroutine test_preadjust_reqs

!> The negligible thicknesses depend on the vintage of the expressions for remapping
subroutine test_neglect(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  real :: h_neglect, h_neglect_edge ! Negligible thicknesses [H ~> m or kg m-2]
  real :: dz_neglect, dz_neglect_edge ! Negligible layer extents [Z ~> m]

  call test_fixture_init(fx, "neglect")
  h_neglect = set_h_neglect(fx%GV, 20190101, h_neglect_edge)
  call check_real(error, h_neglect, fx%GV%H_subroundoff, more="modern negligible thickness", thr=0.0)
  call check_real(error, h_neglect_edge, fx%GV%H_subroundoff, more="modern negligible edge thickness", thr=0.0)
  h_neglect = set_h_neglect(fx%GV, 20181231, h_neglect_edge)
  call check_real(error, h_neglect*fx%GV%H_to_m, 1.0e-30, more="2018 negligible thickness [m]", thr=1.0e-12, rel=.true.)
  call check_real(error, h_neglect_edge*fx%GV%H_to_m, 1.0e-10, more="2018 negligible edge thickness [m]", &
                  thr=1.0e-12, rel=.true.)
  dz_neglect = set_dz_neglect(fx%GV, fx%US, 20190101, dz_neglect_edge)
  call check_real(error, dz_neglect, fx%GV%dZ_subroundoff, more="modern negligible extent", thr=0.0)
  call check_real(error, dz_neglect_edge, fx%GV%dZ_subroundoff, more="modern negligible edge extent", thr=0.0)
  dz_neglect = set_dz_neglect(fx%GV, fx%US, 20181231, dz_neglect_edge)
  call check_real(error, dz_neglect*fx%US%Z_to_m, 1.0e-30, more="2018 negligible extent [m]", thr=1.0e-12, rel=.true.)
  call check_real(error, dz_neglect_edge*fx%US%Z_to_m, 1.0e-10, more="2018 negligible edge extent [m]", &
                  thr=1.0e-12, rel=.true.)
  call test_fixture_end(fx)
end subroutine test_neglect

!> Layers that have vanished are inflated to the minimum thickness, and the thickest layer gives up the
!! thickness that they gain
subroutine test_inflate_vanished(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(regridding_CS) :: CS ! The regridding control structure
  real, allocatable :: h(:,:,:) ! Layer thicknesses [H ~> m or kg m-2]
  integer :: i, j ! Grid indices

  call init_regrid(fx, CS, "inflate", "ZSTAR", [character(len=40) :: 'MIN_THICKNESS = 0.5'])
  allocate(h(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5))
  do j = fx%G%jsd, fx%G%jed ; do i = fx%G%isd, fx%G%ied
    h(i,j,:) = fx%GV%m_to_H * [0., 400., 0., 600., 0.]
  enddo ; enddo
  call inflate_vanished_layers_old(CS, fx%G, fx%GV, h)
  ! Three layers are raised to 0.5 m, which takes 1.5 m from the thickest layer
  do j = fx%G%jsc-1, fx%G%jec+1 ; do i = fx%G%isc-1, fx%G%iec+1
    call check_real_array(error, h(i,j,:)*fx%GV%H_to_m, [0.5, 400., 0.5, 598.5, 0.5], &
                          more="vanished layers are inflated to the minimum thickness", thr=1.0e-12)
  enddo ; enddo
  h(:,:,:) = fx%GV%m_to_H * 300.0
  call inflate_vanished_layers_old(CS, fx%G, fx%GV, h)
  call check_real(error, h(fx%G%isc,fx%G%jsc,3)*fx%GV%H_to_m, 300.0, more="thick layers are not changed", thr=0.0)
  deallocate(h)
  call end_regridding(CS)
  call test_fixture_end(fx)
end subroutine test_inflate_vanished

!> Convective adjustment swaps layers of an unstable column, with their thicknesses and properties, until
!! the density increases with depth
subroutine test_convective_adjustment(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  type(EOS_type), target :: EOS ! The equation of state
  real, allocatable :: h(:,:,:) ! Layer thicknesses [H ~> m or kg m-2]
  integer :: i, j, k ! Grid indices

  call test_fixture_init(fx, "convective", [character(len=40) :: 'EQN_OF_STATE = "LINEAR"'])
  allocate(h(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5))
  call set_linear_state(fx, h, EOS, tv)
  ! The salinity makes the density 1000 + 0.8 S, so the layers are unstable, and the temperature and
  ! the thickness label the layers.
  do j = fx%G%jsd, fx%G%jed ; do i = fx%G%isd, fx%G%ied
    tv%S(i,j,:) = fx%US%ppt_to_S * [30., 20., 25., 10., 15.]
    tv%T(i,j,:) = fx%US%degC_to_C * [1., 2., 3., 4., 5.]
    h(i,j,:) = fx%GV%m_to_H * [100., 200., 300., 400., 500.]
  enddo ; enddo
  call convective_adjustment(fx%G, fx%GV, h, tv)
  do j = fx%G%jsc-1, fx%G%jec+1 ; do i = fx%G%isc-1, fx%G%iec+1
    call check_real_array(error, [(tv%S(i,j,k)*fx%US%S_to_ppt, k=1,5)], [10., 15., 20., 25., 30.], &
                          more="salinity is sorted by density", thr=1.0e-12)
    call check_real_array(error, [(tv%T(i,j,k)*fx%US%C_to_degC, k=1,5)], [4., 5., 2., 3., 1.], &
                          more="temperature moves with the salinity", thr=1.0e-12)
    call check_real_array(error, h(i,j,:)*fx%GV%H_to_m, [400., 500., 200., 300., 100.], &
                          more="thickness moves with the salinity", thr=1.0e-12)
  enddo ; enddo
  call end_state(tv)
  deallocate(h)
  call test_fixture_end(fx)
end subroutine test_convective_adjustment

!> The uniform resolution of each coordinate, which is a range split into equal parts
subroutine test_uniform_resolution(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  character(len=18) :: z_like(5) ! The coordinates that are uniform in depth
  integer :: n ! A coordinate index

  z_like = [character(len=18) :: "ZSTAR", "HYCOM1", "HYBGEN", "SIGMA_SHELF_ZSTAR", "ADAPTIVE"]
  do n = 1, 5
    call check_real_array(error, uniformResolution(4, trim(z_like(n)), 1000.0, 1010.0, 1030.0), &
                          [250., 250., 250., 250.], thr=1.0e-12, &
                          more=trim(z_like(n))//" uniform resolution is the depth over the number of layers")
  enddo
  call check_real_array(error, uniformResolution(4, "SIGMA", 1000.0, 1010.0, 1030.0), [0.25, 0.25, 0.25, 0.25], &
                        more="sigma uniform resolution is a fraction of the column", thr=1.0e-12)
  call check_real_array(error, uniformResolution(4, "RHO", 1000.0, 1010.0, 1030.0), [5., 5., 5., 5.], &
                        more="rho uniform resolution is the density range over the number of layers", thr=1.0e-12)
end subroutine test_uniform_resolution

!> Delete a file if it exists, so that a program can be run again in the same directory
subroutine remove_file(filename)
  character(len=*), intent(in) :: filename !< The name of the file
  integer :: unit_nc ! The unit number of the file
  logical :: found ! True if the file exists

  inquire(file=trim(filename), exist=found)
  if (found) then
    open(newunit=unit_nc, file=trim(filename), status='old')
    close(unit_nc, status='delete')
  endif
end subroutine remove_file

!> Write one or two dimensional arrays to a netCDF file, with a dimension for each of their axes, as the files
!! that coordinates are read from.  If create is true the file is created, and otherwise the variable is added.
subroutine write_nc_array(filename, varname, values, create)
  character(len=*), intent(in) :: filename !< The name of the file
  character(len=*), intent(in) :: varname  !< The name of the variable
  real,             intent(in) :: values(:,:) !< The values, with one length-1 axis for a vector [arbitrary]
  logical,          intent(in) :: create   !< If true, create the file
  integer :: ncid, dimids(2), varid, rc ! The file, dimension and variable identifiers and a return code

  if (create) then
    call remove_file(filename)
    rc = nf90_create(trim(filename), NF90_CLOBBER, ncid)
  else
    rc = nf90_open(trim(filename), NF90_WRITE, ncid)
    rc = nf90_redef(ncid)
  endif
  rc = nf90_def_dim(ncid, trim(varname)//"_x", size(values, 1), dimids(1))
  rc = nf90_def_dim(ncid, trim(varname)//"_y", size(values, 2), dimids(2))
  if (size(values, 2) == 1) then
    rc = nf90_def_var(ncid, trim(varname), NF90_DOUBLE, dimids(1:1), varid)
  else
    rc = nf90_def_var(ncid, trim(varname), NF90_DOUBLE, dimids, varid)
  endif
  rc = nf90_enddef(ncid)
  if (size(values, 2) == 1) then
    rc = nf90_put_var(ncid, varid, values(:,1))
  else
    rc = nf90_put_var(ncid, varid, values)
  endif
  rc = nf90_close(ncid)
end subroutine write_nc_array

!> The coordinate resolution that follows from the tables of the World Ocean Atlas.  Beyond the end of a table
!! the last layer is as thick as it needs to be to reach the maximum depth, and the layers that are above that
!! do not depend on the depth.  The tables of 39 layers (WOA09INT), 136 layers (WOA23INT) and 40 layers (WOA09) add
!! up to 9000, 9000 and 9250 m, and their first layers are 10, 5 and 5 m thick.
subroutine test_woa_tables(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(regridding_CS) :: CS ! The regridding control structure
  character(len=12), parameter :: cfg(3) = [character(len=12) :: 'WOA09INT', 'WOA23INT', 'WOA09'] ! Tables
  real, parameter :: first(3) = [10.0, 5.0, 5.0] ! The thickness of the first layer of each table [m]
  real, parameter :: table_sum(3) = [9000.0, 9000.0, 9250.0] ! The total thickness of each table [m]
  integer, parameter :: nlay(3) = [39, 136, 40] ! The numbers of layers of each table
  real, allocatable :: r_shallow(:), r_deep(:), r_ten(:) ! Resolution for 1000 m, 9500 m and 9500 m with 10 layers [m]
  integer :: n ! A table index

  do n=1,3
    call test_fixture_init(fx, "woa_shallow"//to_string(n), [character(len=60) :: &
                           'ALE_COORDINATE_CONFIG = "'//trim(cfg(n))//'"'])
    call initialize_regridding(CS, fx%G, fx%GV, fx%US, 1000.0*fx%US%m_to_Z, fx%PF, mdl, "ZSTAR", "", "")
    r_shallow = getCoordinateResolution(CS, undo_scaling=.true.)
    call end_regridding(CS)
    call test_fixture_end(fx)
    call test_fixture_init(fx, "woa_deep"//to_string(n), [character(len=60) :: &
                           'ALE_COORDINATE_CONFIG = "'//trim(cfg(n))//'"'])
    call initialize_regridding(CS, fx%G, fx%GV, fx%US, 9500.0*fx%US%m_to_Z, fx%PF, mdl, "ZSTAR", "", "")
    r_deep = getCoordinateResolution(CS, undo_scaling=.true.)
    call end_regridding(CS)
    call test_fixture_end(fx)
    call test_fixture_init(fx, "woa_ten"//to_string(n), [character(len=60) :: &
                           'ALE_COORDINATE_CONFIG = "'//trim(cfg(n))//':10"'])
    call initialize_regridding(CS, fx%G, fx%GV, fx%US, 9500.0*fx%US%m_to_Z, fx%PF, mdl, "ZSTAR", "", "")
    r_ten = getCoordinateResolution(CS, undo_scaling=.true.)
    call end_regridding(CS)
    call test_fixture_end(fx)

    call check_real(error, sum(r_shallow), 1000.0, thr=1.0e-9, more=trim(cfg(n))//": layers add up to 1000 m")
    call check_real(error, r_shallow(1), first(n), thr=1.0e-12, more=trim(cfg(n))//": first layer")
    call check(error, size(r_deep), nlay(n) + 1, more=trim(cfg(n))//": the extra layer below the table")
    call check_real(error, sum(r_deep), 9500.0, thr=1.0e-9, more=trim(cfg(n))//": layers add up to 9500 m")
    call check_real(error, r_deep(nlay(n) + 1), 9500.0 - table_sum(n), thr=1.0e-9, &
                    more=trim(cfg(n))//": the extra layer fills the depth below the table")
    call check_real(error, sum(r_deep(1:nlay(n))), table_sum(n), thr=1.0e-9, more=trim(cfg(n))//": table total")
    call check_real_array(error, r_shallow(1:size(r_shallow)-1), r_deep(1:size(r_shallow)-1), thr=0.0, &
                          more=trim(cfg(n))//": layers above the last one do not depend on the depth")
    call check(error, size(r_ten), 10, more=trim(cfg(n))//": number of layers from the string")
    call check_real(error, sum(r_ten), 9500.0, thr=1.0e-9, more=trim(cfg(n))//": ten layers fill the depth")
    call check_real_array(error, r_ten(1:9), r_deep(1:9), thr=0.0, more=trim(cfg(n))//": ten layers are the table")
  enddo
end subroutine test_woa_tables

!> If a coordinate file does not say which variable to read, the resolution is read from dz, dsigma or ztest,
!! in that order, and the target resolution is that of the first of them in the file
subroutine test_file_default_names(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call write_nc_array("coord_dsigma_test.nc", "dsigma", reshape([0.1, 0.2, 0.3, 0.25, 0.15], [5, 1]), .true.)
  call write_nc_array("coord_ztest_test.nc", "ztest", reshape([100., 150., 250., 300., 200.], [5, 1]), .true.)
  call write_nc_array("coord_both_test.nc", "dsigma", reshape([0.1, 0.2, 0.3, 0.25, 0.15], [5, 1]), .true.)
  call write_nc_array("coord_both_test.nc", "dz", reshape([100., 150., 250., 300., 200.], [5, 1]), .false.)
  call check_config(error, "file_dsigma", "SIGMA", "FILE:./coord_dsigma_test.nc", [0.1, 0.2, 0.3, 0.25, 0.15])
  call check_config(error, "file_ztest", "ZSTAR", "FILE:./coord_ztest_test.nc", [100., 150., 250., 300., 200.])
  call check_config(error, "file_both", "ZSTAR", "FILE:./coord_both_test.nc", [100., 150., 250., 300., 200.])
end subroutine test_file_default_names

!> Regrid with a HyCOM1 coordinate whose profiles come from a file and are selected for every column by a map of
!! profile numbers, which can be fractions.  A column whose map value is a whole number has the target densities and
!! resolution of that profile, so it is regridded as with a coordinate with only that profile, and a column
!! with a map value that is between two profiles has the weighted mean of the two profiles, which is half of the
!! sum for 1.5.
subroutine test_hycom1_map(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(regridding_CS) :: CS ! The regridding control structure
  type(remapping_CS) :: remapCS ! The remapping control structure
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  type(EOS_type), target :: EOS ! The equation of state
  type(vardesc) :: vars(1) ! The description of the map
  type(MOM_field) :: fields(1) ! The map in the file
  type(MOM_infra_file) :: IO_handle ! The I/O handle of the file
  real, allocatable :: h(:,:,:), h_new(:,:,:), dzI(:,:,:) ! Thicknesses and interface motion [H ~> m or kg m-2]
  real, allocatable :: h_ref(:,:,:,:), dzI_ref(:,:,:) ! The thicknesses of the three single-profile runs and a motion
  real, allocatable :: imap(:,:) ! The map of profile numbers [nondim]
  real :: rho(6,3), dz(5,3) ! The target densities [kg m-3] and resolution [m] of two profiles and their mean
  integer :: col_profile(4) ! The reference run that each column of the domain is compared with
  integer :: i, j, n, io ! Indices and the offset of the column index

  rho(:,1) = [1012., 1016., 1020., 1024., 1028., 1032.] ; rho(:,2) = [1013., 1018., 1021., 1025., 1029., 1034.]
  dz(:,1) = [100., 150., 250., 300., 200.] ; dz(:,2) = [200., 200., 200., 200., 200.]
  rho(:,3) = 0.5 * (rho(:,1) + rho(:,2)) ; dz(:,3) = 0.5 * (dz(:,1) + dz(:,2))
  col_profile = [1, 2, 3, 1]

  call test_fixture_init(fx, "hycom1_map_setup")
  io = fx%G%isc - 1
  call remove_file("hycom1_map_test.nc")
  do n=1,3
    call remove_file("hycom1_map_ref"//to_string(n)//".nc")
    call write_hycom_file(fx, "hycom1_map_ref"//to_string(n)//".nc", rho(:,n), dz(:,n))
  enddo
  ! The map is 1, 2, 1.5 and 1 in the four columns of the domain, and the profiles are read as arrays of 5 or 6 layers
  ! for each of two profiles
  allocate(imap(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=1.0)
  do j=fx%G%jsd,fx%G%jed
    imap(io+2,j) = 2.0 ; imap(io+3,j) = 1.5
  enddo
  vars(1) = var_desc("imap", "1", "Profile numbers", 'h', '1', '1')
  call create_MOM_file(IO_handle, "hycom1_map_test.nc", vars, 1, fields, SINGLE_FILE, G=fx%G, GV=fx%GV)
  call MOM_write_field(IO_handle, fields(1), fx%G%Domain, imap)
  call IO_handle%close()
  call write_nc_array("hycom1_map_test.nc", "rho2", rho(:,1:2), .false.)
  call write_nc_array("hycom1_map_test.nc", "dz2", dz(:,1:2), .false.)
  allocate(h_ref(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5, 3))
  call set_layers(fx, h)
  call test_fixture_end(fx)
  do n=1,3
    call init_regrid(fx, CS, "hycom1_map_ref"//to_string(n), "HYCOM1", [character(len=100) :: &
                     'EQN_OF_STATE = "LINEAR"', 'HYCOM1_REGRID_CONSERVATION_BUG = False', &
                     'ALE_COORDINATE_CONFIG = "HYBRID:./hycom1_map_ref'//to_string(n)//'.nc,rho,dz"'])
    call set_linear_state(fx, h, EOS, tv)
    call initialize_remapping(remapCS, "PLM", answer_date=99991231)
    call regrid_state(fx, CS, remapCS, h, tv, h_new, dzI_ref)
    h_ref(:,:,:,n) = h_new(:,:,:)
    call end_remapping(remapCS)
    call end_state(tv)
    deallocate(h_new, dzI_ref)
    call end_regridding(CS)
    call test_fixture_end(fx)
  enddo

  call init_regrid(fx, CS, "hycom1_map", "HYCOM1", [character(len=100) :: &
                   'EQN_OF_STATE = "LINEAR"', 'HYCOM1_REGRID_CONSERVATION_BUG = False', &
                   'ALE_COORDINATE_CONFIG = "HYBRID_MAP:./hycom1_map_test.nc,imap,rho2,dz2"'])
  call check(error, get_regrid_size(CS), 5, more="HyCOM1 map layers")
  call check_real_array(error, getCoordinateResolution(CS, undo_scaling=.true.), dz(:,1), &
                        more="the nominal resolution of the map is that of the first profile", thr=1.0e-9)
  call set_linear_state(fx, h, EOS, tv)
  call initialize_remapping(remapCS, "PLM", answer_date=99991231)
  call regrid_state(fx, CS, remapCS, h, tv, h_new, dzI)
  call check_columns(error, "HyCOM1 map", fx, h, h_new, dzI)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real_array(error, h_new(i,j,:)*fx%GV%H_to_m, h_ref(i,j,:,col_profile(i-io))*fx%GV%H_to_m, &
                          more="map column "//to_string(i-io)//" is regridded as profile "// &
                          to_string(col_profile(i-io)), thr=1.0e-9)
  enddo ; enddo
  call check(error, maxval(abs(h_ref(fx%G%isc+1,fx%G%jsc,:,1) - h_ref(fx%G%isc+1,fx%G%jsc,:,2))) > 1.0e-6, .true., &
             more="the two profiles give different grids, so the map matters")
  call end_remapping(remapCS)
  call end_state(tv)
  deallocate(h, h_new, dzI, h_ref, imap)
  call end_regridding(CS)
  call test_fixture_end(fx)
end subroutine test_hycom1_map

!> The depth-dependent time filter moves the interfaces between the full motion and the share of it that the
!! old grid weight leaves, and the motion has the sign of the full motion.  This is tried for filters whose
!! transition range is narrow, broad, in the middle of the column and with equal ends, so that interfaces cross the
!! range when they move.
subroutine test_filter_sweep(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(regridding_CS) :: CS ! The regridding control structure
  type(remapping_CS) :: remapCS ! A remapping control structure, which z* does not use
  type(thermo_var_ptrs) :: tv ! The thermodynamic state, which z* does not use
  real, allocatable :: h(:,:,:) ! Layer thicknesses [H ~> m or kg m-2]
  real, allocatable :: h0(:,:,:), dz0(:,:,:) ! Thicknesses and interface motion with no filtering [H ~> m or kg m-2]
  real, allocatable :: h1(:,:,:), dz1(:,:,:) ! Thicknesses and interface motion, filtered [H ~> m or kg m-2]
  real, parameter :: zs(8) = [300., 200., 450., 450., 0., 500., 100., 380.] ! Shallow ends of the filter [m]
  real, parameter :: zd(8) = [350., 350., 700., 460., 0., 500., 2000., 420.] ! Deep ends of the filter [m]
  real, parameter :: wold(8) = [0.5, 0.5, 0.5, 0.3, 0.5, 0.5, 0.9, 0.2] ! The weights of the old grid [nondim]
  real :: lo, hi ! The smallest and the largest motion that the filter allows [m]
  integer :: i, j, k, n ! Grid indices and a case number

  call init_regrid(fx, CS, "filter_sweep", "ZSTAR", ['ALE_COORDINATE_CONFIG = "PARAM"', res_param])
  call set_layers(fx, h)
  call regrid_state(fx, CS, remapCS, h, tv, h0, dz0)
  do n=1,8
    call set_regrid_params(CS, old_grid_weight=wold(n), depth_of_time_filter_shallow=zs(n)*fx%GV%m_to_H, &
                           depth_of_time_filter_deep=zd(n)*fx%GV%m_to_H)
    call regrid_state(fx, CS, remapCS, h, tv, h1, dz1)
    call check_columns(error, "filter case "//to_string(n), fx, h, h1, dz1)
    do j = fx%G%jsc, fx%G%jec ; do i = fx%G%isc, fx%G%iec ; do k = 2, 5
      ! The motion is a fraction of the full motion that is between the weight of the new grid and one
      lo = (1.0 - wold(n)) * abs(dz0(i,j,k)) * fx%GV%H_to_m
      hi = abs(dz0(i,j,k)) * fx%GV%H_to_m
      call check(error, abs(dz1(i,j,k))*fx%GV%H_to_m >= lo - 1.0e-9, .true., &
                 more="filtered motion is at least the share of the new grid, case "//to_string(n))
      call check(error, abs(dz1(i,j,k))*fx%GV%H_to_m <= hi + 1.0e-9, .true., &
                 more="filtered motion is no more than the full motion, case "//to_string(n))
      call check(error, dz1(i,j,k) * dz0(i,j,k) >= 0.0, .true., &
                 more="filtered motion has the sign of the full motion, case "//to_string(n))
    enddo ; enddo ; enddo
    deallocate(h1, dz1)
  enddo
  deallocate(h, h0, dz0)
  call end_regridding(CS)
  call test_fixture_end(fx)
end subroutine test_filter_sweep

!> The setters of the target resolution, the target densities and the maximum depths.  A resolution that is set without
!! a scale factor is in the units of the coordinate.  With a single layer the target densities of
!! the vertical grid are from zero to twice the density of the layer.  A list of maximum depths that are negative
!! and decrease gives the same maximum depths as the positive ones, which limit the HyCOM1 coordinate.
subroutine test_setters(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(regridding_CS) :: CS ! The regridding control structure
  type(remapping_CS) :: remapCS ! The remapping control structure
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  type(EOS_type), target :: EOS ! The equation of state
  real, allocatable :: h(:,:,:), h_pos(:,:,:), h_neg(:,:,:), dzI(:,:,:) ! Thicknesses and interface motion
                                                                       ! [H ~> m or kg m-2]
  real :: dz_new(5) ! A new resolution [Z ~> m]
  integer :: n ! A case index

  call init_regrid(fx, CS, "setters_zstar", "ZSTAR", ['ALE_COORDINATE_CONFIG = "PARAM"', res_param])
  dz_new = fx%US%m_to_Z * [300., 100., 200., 250., 150.]
  call setCoordinateResolution(dz_new, CS)
  call check_real_array(error, getCoordinateResolution(CS, undo_scaling=.true.), [300., 100., 200., 250., 150.], &
                        more="resolution set without a scale", thr=1.0e-9)
  call setCoordinateResolution([400., 100., 100., 200., 200.], CS, scale=fx%US%m_to_Z)
  call check_real_array(error, getCoordinateResolution(CS, undo_scaling=.true.), [400., 100., 100., 200., 200.], &
                        more="resolution set with a scale", thr=1.0e-9)
  call end_regridding(CS)
  call test_fixture_end(fx)

  call init_regrid(fx, CS, "setters_rho1", "RHO", [character(len=60) :: 'EQN_OF_STATE = "LINEAR"', &
                   'ALE_COORDINATE_CONFIG = "PARAM"', 'ALE_RESOLUTION = 2.0'])
  call check(error, get_regrid_size(CS), 1, more="a single layer of the density coordinate")
  call set_target_densities_from_GV(fx%GV, fx%US, CS)
  call check_real_array(error, getCoordinateInterfaces(CS, undo_scaling=.true.), &
                        [0.0, 2.0 * fx%GV%Rlay(1) * fx%US%R_to_kg_m3], &
                        more="the densities that bound a single layer", thr=1.0e-9)
  call end_regridding(CS)
  call test_fixture_end(fx)

  call test_fixture_init(fx, "setters_depths_setup")
  call write_hycom_file(fx, "setters_depths_test.nc", [1012., 1016., 1020., 1024., 1028., 1032.], &
                        [100., 150., 250., 300., 200.])
  call test_fixture_end(fx)
  do n=1,2
    call init_regrid(fx, CS, "setters_depths"//to_string(n), "HYCOM1", [character(len=90) :: &
                     'EQN_OF_STATE = "LINEAR"', 'ALE_COORDINATE_CONFIG = "HYBRID:./setters_depths_test.nc,rho,dz"', &
                     'HYCOM1_REGRID_CONSERVATION_BUG = False'])
    if (n == 1) then
      call set_regrid_max_depths(CS, [0., 80., 200., 400., 700., 1000.], fx%GV%m_to_H)
    else
      call set_regrid_max_depths(CS, [0., -80., -200., -400., -700., -1000.], fx%GV%m_to_H)
    endif
    call set_layers(fx, h)
    call set_linear_state(fx, h, EOS, tv)
    call initialize_remapping(remapCS, "PLM", answer_date=99991231)
    if (n == 1) then
      call regrid_state(fx, CS, remapCS, h, tv, h_pos, dzI)
      h_pos(:,:,:) = h_pos(:,:,:) * fx%GV%H_to_m
    else
      call regrid_state(fx, CS, remapCS, h, tv, h_neg, dzI)
      h_neg(:,:,:) = h_neg(:,:,:) * fx%GV%H_to_m
    endif
    call end_remapping(remapCS)
    call end_state(tv)
    deallocate(h, dzI)
    call end_regridding(CS)
    call test_fixture_end(fx)
  enddo
  call check_real_array(error, [h_neg(:,:,:)], [h_pos(:,:,:)], thr=1.0e-9, &
                        more="maximum depths that are negative and decrease limit the grid as the positive ones")
  call check_real(error, h_pos(lbound(h_pos,1)+2,lbound(h_pos,2)+2,1), 80.0, thr=1.0e-9, &
                  more="the first interface below the surface is at the maximum depth of 80 m")
  deallocate(h_pos, h_neg)
end subroutine test_setters

end module MOM_regridding_tests
