! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the set-up and the 3-d driver of the Hybgen regridding: reading its parameters, the
!! parameter accessor, reading the coordinate file, and the regridding of a block of columns, which is checked
!! against the single-column routines that it calls.
!!
!! The tests use the shared grid of the test fixture, which is flat and 1000 m deep, with five layers whose
!! target densities are 1012, 1016, 1020, 1024 and 1028 kg m-3, and a linear equation of state,
!! rho = 1000 - 0.2 T + 0.8 S.  All comparisons are made in MKS units, so that the same tests pass when the
!! model is run with rescaled units.
module MOM_hybgen_regrid_driver_tests

use MOM_EOS, only : EOS_type, EOS_init, calculate_density
use MOM_hybgen_regrid, only : hybgen_regrid_CS, init_hybgen_regrid, end_hybgen_regrid, hybgen_regrid
use MOM_hybgen_regrid, only : get_hybgen_regrid_params
use MOM_hybgen_regrid, only : hybgen_column_init, hybgen_column_regrid
use MOM_io, only : MOM_netCDF_file, MOM_field, vardesc, var_desc, create_MOM_file, MOM_write_field, SINGLE_FILE
use MOM_regridding, only : regridding_CS, initialize_regridding, end_regridding, regridding_main
use MOM_regridding, only : set_regrid_params, getCoordinateShortName, getCoordinateUnits, get_regrid_size
use MOM_regridding, only : regridding_preadjust_reqs
use MOM_remapping, only : remapping_CS, initialize_remapping, end_remapping
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_test_fixture, only : shared_grid_copy, save_shared_grid, restore_shared_grid
use MOM_variables, only : thermo_var_ptrs
use testdrive, only : error_type, new_unittest, unittest_type, to_string
use MOM_testdrive_utils, only : check, check_real, check_real_array, remove_file

implicit none ; private

public :: collect_tests

character(len=*), parameter :: coord_file = "hybgen_regrid_driver_coord.nc" !< The name of the coordinate file
character(len=*), parameter :: mdl = "MOM_hybgen_regrid_driver_tests" !< The module name used to read parameters
real, parameter :: depth_m = 1000.0 !< The depth of the flat bottom of the shared grid [m]
!> The target densities of the layers [kg m-3]
real, parameter :: rho_tgt(5) = [1012., 1016., 1020., 1024., 1028.]
!> The parameters for the tests
character(len=*), parameter :: base_params(7) = [character(len=60) :: &
    'EQN_OF_STATE = "LINEAR"', 'HYBGEN_DEEP_DZ_PR0FILE = 100., 150., 200., 250., 300.', &
    'HYBGEN_SHALLOW_DZ_PR0FILE = 10., 20., 30., 40., 50.', 'HYBGEN_ISOPYCNAL_DZ_MIN = 20.', &
    'HYBGEN_MIN_ISO_DEPTH = 30.', 'HYBGEN_RELAX_PERIOD = 4.', 'HYBGEN_BBL_THICKNESS = 5.']
!> The line of parameters that sets the tolerance within which layers are remapped with PCM
character(len=*), parameter :: match_line = 'HYBGEN_REMAP_DENSITY_MATCH = 0.1'

contains

!> Collect the Hybgen set-up and driver tests.
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("hybgen parameters are read and returned", test_params), &
    new_unittest("hybgen sigma levels and minimum thickness", test_sigma_min_thickness), &
    new_unittest("hybgen leaves a column that is at its targets alone", test_equilibrium), &
    new_unittest("hybgen driver matches the column routines", test_driver_vs_column), &
    new_unittest("hybgen driver with more or fewer source layers than target layers", test_layer_counts), &
    new_unittest("hybgen driver skips land points", test_land), &
    new_unittest("hybgen through regridding_main", test_regridding_main), &
    new_unittest("hybgen coordinate file is read", test_coord_file) ]
end subroutine collect_tests

!> Set the target layer densities of the vertical grid, which Hybgen takes as its targets.  A test that calls this
!! takes a copy of the shared grids with save_shared_grid first, and restores them when it is done.
subroutine set_Rlay(fx)
  type(test_fixture_type), intent(in)  :: fx !< The test fixture

  fx%GV%Rlay(:) = fx%US%kg_m3_to_R * rho_tgt(:)
end subroutine set_Rlay

!> Set the equation of state to the linear one in the parameter file and fill the temperature and salinity.
!! If rho_col is present the layer densities are those, otherwise they are 1010 + 0.02 dc, where dc is the depth
!! of the middle of the layer below the top of the column [m].
subroutine set_state(fx, h, EOS, tv, at_targets)
  type(test_fixture_type),       intent(in)    :: fx !< The test fixture
  real,                          intent(in)    :: h(:,:,:) !< Layer thicknesses [H ~> m or kg m-2]
  type(EOS_type), target,        intent(inout) :: EOS !< The equation of state
  type(thermo_var_ptrs),         intent(inout) :: tv !< The thermodynamic state
  logical,                       intent(in)    :: at_targets !< If true, the layers are at their target
                                                    !! densities, otherwise the density is linear in depth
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
      if (at_targets) then
        tv%S(i,j,k) = ((rho_tgt(k) - 1000.0) / 0.8) * fx%US%ppt_to_S
      else
        tv%S(i,j,k) = (12.5 + 0.025*dc) * fx%US%ppt_to_S
      endif
      dc = dc + 0.5*h(i,j,k)*fx%GV%H_to_m
    enddo
  enddo ; enddo
end subroutine set_state

!> Fill the layer thicknesses.  In a column at rest each layer is a fifth of the depth, and otherwise the
!! thicknesses are fractions of a column that has a different thickness from place to place.
subroutine set_layers(fx, h, at_rest)
  type(test_fixture_type), intent(in)  :: fx !< The test fixture
  real, allocatable,       intent(out) :: h(:,:,:) !< Layer thicknesses [H ~> m or kg m-2]
  logical,                 intent(in)  :: at_rest !< If true, every column has the depth of the sea floor
  real, parameter :: frac(5) = [0.1, 0.3, 0.2, 0.25, 0.15] ! The fractions of the column [nondim]
  real :: tot ! The column thickness [m]
  integer :: i, j, k ! Grid indices

  allocate(h(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke))
  do j = fx%G%jsd, fx%G%jed ; do i = fx%G%isd, fx%G%ied
    tot = depth_m
    if (.not.at_rest) tot = depth_m + 30.0*real(i - fx%G%isc) - 20.0*real(j - fx%G%jsc)
    do k = 1, fx%GV%ke
      if (at_rest) then
        h(i,j,k) = 0.2 * tot * fx%GV%m_to_H
      else
        h(i,j,k) = frac(k) * tot * fx%GV%m_to_H
      endif
    enddo
  enddo ; enddo
end subroutine set_layers

!> Release the temperature and salinity of a thermodynamic state
subroutine end_state(tv)
  type(thermo_var_ptrs), intent(inout) :: tv !< The thermodynamic state

  if (associated(tv%T)) deallocate(tv%T)
  if (associated(tv%S)) deallocate(tv%S)
end subroutine end_state

!> The parameters of Hybgen that are read from the parameter file are returned by the accessor, in the
!! internal units that go with each of them.
subroutine test_params(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(hybgen_regrid_CS), pointer :: CS => NULL() ! The Hybgen control structure
  type(shared_grid_copy) :: gcopy ! The copy of the shared grids that is restored at the end
  real :: ref_pressure, hybiso, dp00i, qhybrlx, dpns, dsns, min_dilate, max_dilate, thkbot, topiso ! Parameters
  real :: dp0k(5), ds0k(5), target_density(5) ! Parameters that are profiles
  integer :: nk, nsigma ! Parameters that are integers

  call test_fixture_init(fx, "hybgen_params", [character(len=60) :: base_params, match_line])
  call save_shared_grid(fx, gcopy)
  call set_Rlay(fx)
  call init_hybgen_regrid(CS, fx%GV, fx%US, fx%PF)
  call get_hybgen_regrid_params(CS, nk=nk, ref_pressure=ref_pressure, hybiso=hybiso, nsigma=nsigma, dp00i=dp00i, &
                                qhybrlx=qhybrlx, dp0k=dp0k, ds0k=ds0k, dpns=dpns, dsns=dsns, min_dilate=min_dilate, &
                                max_dilate=max_dilate, thkbot=thkbot, topiso_const=topiso, &
                                target_density=target_density)
  call check(error, nk, 5, more="number of layers")
  call check(error, nsigma, 0, more="default number of sigma layers")
  call check_real(error, ref_pressure*fx%US%RL2_T2_to_Pa, 2.0e7, more="reference pressure [Pa]", thr=1.0e-12, &
                  rel=.true.)
  call check_real(error, hybiso*fx%US%R_to_kg_m3, 0.1, more="density tolerance for PCM remapping [kg m-3]", &
                  thr=1.0e-12, rel=.true.)
  call check_real(error, dp00i*fx%GV%H_to_m, 20.0, more="deep isopycnal minimum thickness [m]", thr=1.0e-12, rel=.true.)
  call check_real(error, qhybrlx, 0.25, more="relaxation fraction is the inverse of the relaxation period", thr=1.0e-14)
  call check_real_array(error, dp0k*fx%GV%H_to_m, [100., 150., 200., 250., 300.], more="deep minimum thicknesses [m]", &
                        thr=1.0e-9)
  call check_real_array(error, ds0k*fx%GV%H_to_m, [10., 20., 30., 40., 50.], more="shallow minimum thicknesses [m]", &
                        thr=1.0e-9)
  ! With no sigma layers the terrain following range is zero and starts at the first deep minimum thickness
  call check_real(error, dpns*fx%GV%H_to_m, 100.0, more="depth to start terrain following [m]", thr=1.0e-9)
  call check_real(error, dsns*fx%GV%H_to_m, 0.0, more="depth to stop terrain following [m]", thr=1.0e-9)
  call check_real(error, min_dilate, 0.5, more="default minimum dilation", thr=1.0e-14)
  call check_real(error, max_dilate, 2.0, more="default maximum dilation", thr=1.0e-14)
  call check_real(error, thkbot*fx%GV%H_to_m, 5.0, more="bottom boundary layer thickness [m]", thr=1.0e-9)
  call check_real(error, topiso*fx%GV%H_to_m, 30.0, more="shallowest isopycnal depth [m]", thr=1.0e-9)
  call check_real_array(error, target_density*fx%US%R_to_kg_m3, rho_tgt, &
                        more="target densities are those of the vertical grid [kg m-3]", thr=1.0e-9)
  ! Asking for nothing returns without changing anything
  call get_hybgen_regrid_params(CS)
  call end_hybgen_regrid(CS)
  call check(error, associated(CS), .false., more="control structure is released")
  call restore_shared_grid(fx, gcopy)
  call test_fixture_end(fx)
end subroutine test_params

!> With sigma layers the terrain following range is the sum of the minimum thicknesses of those layers, and the
!! minimum layer thickness sets a floor on the minimum thicknesses
subroutine test_sigma_min_thickness(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(hybgen_regrid_CS), pointer :: CS => NULL() ! The Hybgen control structure
  type(shared_grid_copy) :: gcopy ! The copy of the shared grids that is restored at the end
  real :: dp00i, dpns, dsns ! Parameters [H ~> m or kg m-2]
  real :: dp0k(5), ds0k(5) ! Parameters that are profiles [H ~> m or kg m-2]

  call test_fixture_init(fx, "hybgen_sigma", [character(len=60) :: 'EQN_OF_STATE = "LINEAR"', &
                         'HYBGEN_DEEP_DZ_PR0FILE = 100., 150., 200., 250., 300.', &
                         'HYBGEN_SHALLOW_DZ_PR0FILE = 10., 20., 30., 40., 50.', 'HYBGEN_N_SIGMA = 3', &
                         'HYBGEN_MIN_THICKNESS = 120.', 'HYBGEN_ISOPYCNAL_DZ_MIN = 80.'])
  call save_shared_grid(fx, gcopy)
  call set_Rlay(fx)
  call init_hybgen_regrid(CS, fx%GV, fx%US, fx%PF)
  call get_hybgen_regrid_params(CS, dp00i=dp00i, dp0k=dp0k, ds0k=ds0k, dpns=dpns, dsns=dsns)
  ! The minimum layer thickness of 120 m raises the first deep minimum, of 100 m, and the isopycnal minimum
  ! of 80 m, but not the shallow ones, which are not limited.
  call check_real_array(error, dp0k*fx%GV%H_to_m, [120., 150., 200., 250., 300.], &
                        more="deep minimum thicknesses are at least the minimum thickness [m]", thr=1.0e-9)
  call check_real(error, dp00i*fx%GV%H_to_m, 120.0, more="isopycnal minimum thickness is at least the minimum [m]", &
                  thr=1.0e-9)
  call check_real_array(error, ds0k*fx%GV%H_to_m, [10., 20., 30., 40., 50.], more="shallow minima are unchanged [m]", &
                        thr=1.0e-9)
  ! The terrain following layers span 120 + 150 + 200 m in deep water and 10 + 20 + 30 m in shallow water.
  call check_real(error, dpns*fx%GV%H_to_m, 470.0, more="depth to start terrain following [m]", thr=1.0e-9)
  call check_real(error, dsns*fx%GV%H_to_m, 60.0, more="depth to stop terrain following [m]", thr=1.0e-9)
  call end_hybgen_regrid(CS)
  call restore_shared_grid(fx, gcopy)
  call test_fixture_end(fx)
end subroutine test_sigma_min_thickness

!> A column at rest, with its layers at the fixed thicknesses and their target densities, does not move
subroutine test_equilibrium(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(hybgen_regrid_CS), pointer :: CS => NULL() ! The Hybgen control structure
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  type(EOS_type), target :: EOS ! The equation of state
  real, allocatable :: h(:,:,:), dzI(:,:,:), nom_depth(:,:) ! Thicknesses, interface motion and depth [H ~> m or kg m-2]
  logical, allocatable :: PCM_cell(:,:,:) ! True where PCM remapping is used
  type(shared_grid_copy) :: gcopy ! The copy of the shared grids that is restored at the end
  integer :: i, j ! Grid indices

  call test_fixture_init(fx, "hybgen_equilibrium", [character(len=60) :: 'EQN_OF_STATE = "LINEAR"', &
                         'HYBGEN_DEEP_DZ_PR0FILE = 200., 10., 10., 10., 10.', match_line])
  call save_shared_grid(fx, gcopy)
  call set_Rlay(fx)
  call init_hybgen_regrid(CS, fx%GV, fx%US, fx%PF)
  call set_layers(fx, h, at_rest=.true.)
  call set_state(fx, h, EOS, tv, at_targets=.true.)
  allocate(nom_depth(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=depth_m*fx%GV%m_to_H)
  allocate(dzI(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 6), source=1.0)
  allocate(PCM_cell(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5), source=.false.)
  call hybgen_regrid(fx%G, fx%GV, fx%US, h, nom_depth, tv, CS, dzI, PCM_cell)
  do j = fx%G%jsc-1, fx%G%jec+1 ; do i = fx%G%isc-1, fx%G%iec+1 ; if (fx%G%mask2dT(i,j) > 0.0) then
    call check_real_array(error, dzI(i,j,:)*fx%GV%H_to_m, [0., 0., 0., 0., 0., 0.], &
                          more="interfaces of a column at its targets do not move [m]", thr=1.0e-9)
    ! The layers are isopycnal and within 0.1 kg m-3 of their targets, so all but the first, which is always
    ! a fixed layer, are remapped with PCM.
    call check(error, all(PCM_cell(i,j,2:5)), .true., more="layers at their target density use PCM")
    call check(error, PCM_cell(i,j,1), .false., more="the top layer is a fixed layer and does not use PCM")
  endif ; enddo ; enddo
  call end_state(tv)
  call end_hybgen_regrid(CS)
  call restore_shared_grid(fx, gcopy)
  call test_fixture_end(fx)
end subroutine test_equilibrium

!> Find the interface motion that the single-column routines give for a column, as the 3-d driver does
subroutine expected_motion(CS, GV_ke, EOS, h, T, S, nom_depth, dz, PCM)
  type(hybgen_regrid_CS), intent(in)  :: CS !< The Hybgen control structure
  integer,                intent(in)  :: GV_ke !< The number of layers of the model
  type(EOS_type),         intent(in)  :: EOS !< The equation of state
  real,                   intent(in)  :: h(GV_ke) !< Layer thicknesses [H ~> m or kg m-2]
  real,                   intent(in)  :: T(GV_ke) !< Temperatures [C ~> degC]
  real,                   intent(in)  :: S(GV_ke) !< Salinities [S ~> ppt]
  real,                   intent(in)  :: nom_depth !< The depth of the sea floor [H ~> m or kg m-2]
  real,                   intent(out) :: dz(GV_ke+1) !< The change in interface positions [H ~> m or kg m-2]
  logical,                intent(out) :: PCM(GV_ke) !< True where PCM remapping is used
  real :: p_col(GV_ke), Rcv(GV_ke) ! Reference pressures [R L2 T-2 ~> Pa] and coordinate densities [R ~> kg m-3]
  real :: h_tot, dilate ! The column thickness [H ~> m or kg m-2] and the dilation of the target grid [nondim]
  real :: qhrlx(GV_ke+1) ! Relaxation fractions [nondim]
  real :: dp0ij(GV_ke), dp0cum(GV_ke+1) ! Minimum thicknesses and interface depths [H ~> m or kg m-2]
  real :: dz_int(GV_ke+1) ! The change in interface positions with the other sign [H ~> m or kg m-2]
  integer :: fixlay ! The deepest fixed layer
  integer :: k ! A layer index

  p_col(:) = CS%ref_pressure
  call calculate_density(T, S, p_col, Rcv, EOS)
  h_tot = sum(h)
  if (h_tot <= CS%min_dilate*nom_depth) then
    dilate = CS%min_dilate
  elseif (h_tot >= CS%max_dilate*nom_depth) then
    dilate = CS%max_dilate
  else
    dilate = h_tot / nom_depth
  endif
  call hybgen_column_init(CS%nk, CS%nsigma, CS%dp0k, CS%ds0k, CS%dp00i, CS%topiso_const, CS%qhybrlx, CS%dpns, &
                          CS%dsns, h_tot, dilate, h, fixlay, qhrlx, dp0ij, dp0cum)
  do k = 1, GV_ke
    PCM(k) = (CS%hybiso > 0.0) .and. (k > fixlay) .and. (abs(Rcv(k) - CS%target_density(k)) < CS%hybiso)
  enddo
  call hybgen_column_regrid(CS, CS%nk, CS%thkbot, CS%target_density, fixlay, qhrlx, dp0ij, dp0cum, Rcv, h, dz_int)
  dz(:) = -dz_int(:)
end subroutine expected_motion

!> The 3-d driver gives, column by column, the interface motion of the single-column routines, and conserves
!! the thickness of every column
subroutine test_driver_vs_column(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(hybgen_regrid_CS), pointer :: CS => NULL() ! The Hybgen control structure
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  type(EOS_type), target :: EOS ! The equation of state
  real, allocatable :: h(:,:,:), dzI(:,:,:), nom_depth(:,:) ! Thicknesses, interface motion and depth [H ~> m or kg m-2]
  logical, allocatable :: PCM_cell(:,:,:) ! True where PCM remapping is used
  type(shared_grid_copy) :: gcopy ! The copy of the shared grids that is restored at the end
  real :: dz_ref(6) ! The interface motion from the column routines [H ~> m or kg m-2]
  real :: h_new(5) ! The new thicknesses of a column [m]
  logical :: PCM_ref(5) ! True where the column routines would use PCM remapping
  integer :: i, j, k, n ! Grid indices and a case index
  character(len=60) :: sigma_line(5), match(5) ! Parameter lines that distinguish the cases
  real :: nomd(5) ! The nominal depths of the cases [m]

  sigma_line = [character(len=60) :: 'HYBGEN_N_SIGMA = 0', 'HYBGEN_N_SIGMA = 2', 'HYBGEN_N_SIGMA = 0', &
                'HYBGEN_N_SIGMA = 0', 'HYBGEN_N_SIGMA = 0']
  match = [character(len=60) :: match_line, match_line, 'HYBGEN_REMAP_DENSITY_MATCH = 2.', match_line, match_line]
  ! In cases 4 and 5 the nominal depth is so large or small that the target grid is dilated by the minimum or maximum
  nomd = [depth_m, depth_m, depth_m, 4.0*depth_m, 0.3*depth_m]
  do n = 1, 5
    call test_fixture_init(fx, "hybgen_driver"//to_string(n), [character(len=60) :: base_params, sigma_line(n), &
                           match(n)])
    call save_shared_grid(fx, gcopy)
  call set_Rlay(fx)
    call init_hybgen_regrid(CS, fx%GV, fx%US, fx%PF)
    call set_layers(fx, h, at_rest=.false.)
    call set_state(fx, h, EOS, tv, at_targets=.false.)
    allocate(nom_depth(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=nomd(n)*fx%GV%m_to_H)
    allocate(dzI(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 6), source=0.0)
    allocate(PCM_cell(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5), source=.true.)
    call hybgen_regrid(fx%G, fx%GV, fx%US, h, nom_depth, tv, CS, dzI, PCM_cell)
    do j = fx%G%jsc-1, fx%G%jec+1 ; do i = fx%G%isc-1, fx%G%iec+1 ; if (fx%G%mask2dT(i,j) > 0.0) then
      call expected_motion(CS, 5, EOS, h(i,j,:), tv%T(i,j,:), tv%S(i,j,:), nom_depth(i,j), dz_ref, PCM_ref)
      call check_real_array(error, dzI(i,j,:)*fx%GV%H_to_m, dz_ref*fx%GV%H_to_m, &
                            more="driver interface motion equals the column routines, case "//to_string(n), &
                            thr=1.0e-9)
      call check(error, all(PCM_cell(i,j,:) .eqv. PCM_ref), .true., &
                 more="driver PCM flags equal the column routines, case "//to_string(n))
      call check_real(error, dzI(i,j,1)*fx%GV%H_to_m, 0.0, more="surface does not move", thr=1.0e-9)
      call check_real(error, dzI(i,j,6)*fx%GV%H_to_m, 0.0, more="sea floor does not move", thr=1.0e-9)
      do k = 1, 5 ; h_new(k) = (h(i,j,k) + dzI(i,j,k) - dzI(i,j,k+1)) * fx%GV%H_to_m ; enddo
      call check(error, minval(h_new) >= 0.0, .true., more="new thicknesses are not negative")
      call check_real(error, sum(h_new), sum(h(i,j,:))*fx%GV%H_to_m, more="column thickness is conserved", &
                      thr=1.0e-12, rel=.true.)
    endif ; enddo ; enddo
    ! The grid does move in a column whose layers are not at their target densities
    call check(error, maxval(abs(dzI(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:)))*fx%GV%H_to_m > 1.0, .true., &
               more="a column away from its targets moves, case "//to_string(n))
    deallocate(h, dzI, nom_depth, PCM_cell)
    call end_state(tv)
    call end_hybgen_regrid(CS)
    call restore_shared_grid(fx, gcopy)
    call test_fixture_end(fx)
  enddo
end subroutine test_driver_vs_column

!> Regrid a uniform column with the Hybgen driver, for a source grid that has nk layers, which need not be the
!! number of layers that the control structure was set up for, and return the motion of the interfaces.
subroutine regrid_uniform(fx, CS, EOS, h_m, S_ppt, dz_m)
  type(test_fixture_type),     intent(inout) :: fx !< The test fixture
  type(hybgen_regrid_CS),      intent(in)    :: CS !< The Hybgen control structure
  type(EOS_type), target,      intent(inout) :: EOS !< The equation of state
  real,                        intent(in)    :: h_m(:) !< The layer thicknesses [m]
  real,                        intent(in)    :: S_ppt(:) !< The layer salinities [ppt]
  real,                        intent(out)   :: dz_m(:) !< The motion of the interfaces of the target grid [m]
  ! Local variables
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable :: h(:,:,:), dzI(:,:,:), nom_depth(:,:) ! Thicknesses, interface motion and depth [H ~> m or kg m-2]
  logical, allocatable :: PCM_cell(:,:,:) ! True where PCM remapping is used
  integer :: nk_save, nk, k ! The number of layers of the grid when this is called, and in the source grid

  nk = size(h_m) ; nk_save = fx%GV%ke
  fx%GV%ke = nk
  call EOS_init(fx%PF, EOS, fx%US)
  tv%eqn_of_state => EOS
  tv%P_Ref = 2.0e7 * fx%US%Pa_to_RL2_T2
  allocate(tv%T(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, nk), source=0.0)
  allocate(tv%S(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, nk), source=0.0)
  allocate(h(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, nk), source=0.0)
  do k=1,nk
    h(:,:,k) = h_m(k) * fx%GV%m_to_H
    tv%S(:,:,k) = S_ppt(k) * fx%US%ppt_to_S
  enddo
  allocate(nom_depth(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=depth_m*fx%GV%m_to_H)
  allocate(dzI(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, CS%nk+1), source=0.0)
  allocate(PCM_cell(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, nk), source=.true.)
  call hybgen_regrid(fx%G, fx%GV, fx%US, h, nom_depth, tv, CS, dzI, PCM_cell)
  dz_m(:) = dzI(fx%G%isc, fx%G%jsc, :) * fx%GV%H_to_m
  call end_state(tv)
  fx%GV%ke = nk_save
end subroutine regrid_uniform

!> When the source column has fewer layers than the target grid, the missing layers are massless layers with the
!! properties of the bottom layer, and when it has more, excess massless layers at the bottom are dropped, and if
!! they have thickness, layers are combined in groups, with the thickness-weighted density.  The motion of the
!! interfaces is then that of the equivalent column with as many layers as the target grid.
subroutine test_layer_counts(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(hybgen_regrid_CS), pointer :: CS => NULL() ! The Hybgen control structure
  type(EOS_type), target :: EOS ! The equation of state
  type(shared_grid_copy) :: gcopy ! The copy of the shared grids that is restored at the end
  real :: dz_ref(6), dz(6) ! The motion of the interfaces of the column with five layers, and of the other [m]
  real :: h5(5), S5(5) ! The thicknesses [m] and salinities [ppt] of the column with five layers
  real :: h10(10), S10(10) ! The thicknesses [m] and salinities [ppt] of a column with ten layers
  integer :: k

  call test_fixture_init(fx, "hybgen_counts", [character(len=60) :: base_params, match_line, &
                         'HYBGEN_N_SIGMA = 0'])
  call save_shared_grid(fx, gcopy)
  call set_Rlay(fx)
  call init_hybgen_regrid(CS, fx%GV, fx%US, fx%PF)
  h5 = [100., 300., 200., 250., 150.] ; S5 = [20., 22., 24., 26., 28.]
  call regrid_uniform(fx, CS, EOS, h5, S5, dz_ref)
  call check(error, maxval(abs(dz_ref)) > 1.0, .true., more="the column with five layers moves")

  ! Three layers: the bottom two layers of the target grid are massless layers with the properties of the third
  call regrid_uniform(fx, CS, EOS, [100., 300., 200., 0., 0.], [20., 22., 24., 24., 24.], dz_ref)
  call regrid_uniform(fx, CS, EOS, [100., 300., 200.], [20., 22., 24.], dz)
  call check_real_array(error, dz, dz_ref, more="a short column is padded with massless layers", thr=1.0e-9)
  call check(error, maxval(abs(dz)) > 1.0, .true., more="the short column moves")

  ! Seven layers with massless layers at the bottom are the same as the column with five layers
  call regrid_uniform(fx, CS, EOS, h5, S5, dz_ref)
  call regrid_uniform(fx, CS, EOS, [h5, 0., 0.], [S5, 28., 30.], dz)
  call check_real_array(error, dz, dz_ref, more="massless layers at the bottom are dropped", thr=1.0e-9)

  ! Ten layers that are combined in pairs into the five layers, with the thickness-weighted salinity (and so the
  ! thickness-weighted density, with the linear equation of state).
  h10 = [60., 40., 150., 150., 80., 120., 100., 150., 70., 80.]
  S10 = [19., 22., 21., 23., 25., 23., 24., 27., 27., 29.]
  do k=1,5
    h5(k) = h10(2*k-1) + h10(2*k)
    S5(k) = (h10(2*k-1)*S10(2*k-1) + h10(2*k)*S10(2*k)) / h5(k)
  enddo
  call regrid_uniform(fx, CS, EOS, h5, S5, dz_ref)
  call regrid_uniform(fx, CS, EOS, h10, S10, dz)
  call check_real_array(error, dz, dz_ref, more="a column with more layers is combined in pairs", thr=1.0e-9)
  call check(error, maxval(abs(dz)) > 1.0, .true., more="the combined column moves")

  call end_hybgen_regrid(CS)
  call restore_shared_grid(fx, gcopy)
  call test_fixture_end(fx)
end subroutine test_layer_counts

!> Points that are land do not move, and do not use PCM remapping
subroutine test_land(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(hybgen_regrid_CS), pointer :: CS => NULL() ! The Hybgen control structure
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  type(EOS_type), target :: EOS ! The equation of state
  real, allocatable :: h(:,:,:), dzI(:,:,:), nom_depth(:,:) ! Thicknesses, interface motion and depth [H ~> m or kg m-2]
  logical, allocatable :: PCM_cell(:,:,:) ! True where PCM remapping is used
  type(shared_grid_copy) :: gcopy ! The copy of the shared grids that is restored at the end
  integer :: il, jl ! The indices of the land point

  call test_fixture_init(fx, "hybgen_land", [character(len=60) :: base_params, match_line])
  call save_shared_grid(fx, gcopy)
  call set_Rlay(fx)
  call init_hybgen_regrid(CS, fx%GV, fx%US, fx%PF)
  call set_layers(fx, h, at_rest=.false.)
  call set_state(fx, h, EOS, tv, at_targets=.false.)
  allocate(nom_depth(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=depth_m*fx%GV%m_to_H)
  allocate(dzI(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 6), source=3.0)
  allocate(PCM_cell(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5), source=.true.)
  il = fx%G%isc + 1 ; jl = fx%G%jsc + 1
  fx%G%mask2dT(il,jl) = 0.0 ! The mask is restored below, as the grid is shared by the tests of a program
  call hybgen_regrid(fx%G, fx%GV, fx%US, h, nom_depth, tv, CS, dzI, PCM_cell)
  fx%G%mask2dT(il,jl) = 1.0
  call check_real_array(error, dzI(il,jl,:), [0., 0., 0., 0., 0., 0.], more="land does not move", thr=0.0)
  call check(error, any(PCM_cell(il,jl,:)), .false., more="land does not use PCM remapping")
  call check(error, maxval(abs(dzI(il+1,jl,:))) > 0.0, .true., more="the ocean next to land does move")
  deallocate(h, dzI, nom_depth, PCM_cell)
  call end_state(tv)
  call end_hybgen_regrid(CS)
  call restore_shared_grid(fx, gcopy)
  call test_fixture_end(fx)
end subroutine test_land

!> The Hybgen coordinate in regridding_main gives the thicknesses from the 3-d driver, and the pre-adjustment
!! requirements and names are those of this coordinate
subroutine test_regridding_main(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(hybgen_regrid_CS), pointer :: HCS => NULL() ! The Hybgen control structure
  type(hybgen_regrid_CS), pointer :: shared_CS => NULL() ! The Hybgen control structure shared by the regridding
  type(regridding_CS) :: CS ! The regridding control structure
  type(remapping_CS) :: remapCS ! The remapping control structure
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  type(EOS_type), target :: EOS ! The equation of state
  real, allocatable :: h(:,:,:), h_new(:,:,:), dzI(:,:,:), dzD(:,:,:), nom_depth(:,:) ! Thicknesses and motion [H ~> m]
  logical, allocatable :: PCM_cell(:,:,:), PCM_direct(:,:,:) ! True where PCM remapping is used
  type(shared_grid_copy) :: gcopy ! The copy of the shared grids that is restored at the end
  logical :: do_conv, do_unmix ! The pre-adjustment requirements
  integer :: nk_shared ! The number of layers of the shared control structure
  integer :: i, j, k ! Grid indices

  call test_fixture_init(fx, "hybgen_main", [character(len=60) :: base_params, match_line, &
                         'USE_HYBGEN_UNMIX = True'])
  call save_shared_grid(fx, gcopy)
  call set_Rlay(fx)
  call initialize_regridding(CS, fx%G, fx%GV, fx%US, fx%G%max_depth, fx%PF, mdl, "HYBGEN", "", "")
  call set_regrid_params(CS, use_depth_based_time_filter=.true.)
  call check(error, get_regrid_size(CS), 5, more="Hybgen layers")
  call check(error, trim(getCoordinateShortName(CS)), "hybrid", more="short name of the Hybgen coordinate")
  call check(error, trim(getCoordinateUnits(CS)), "meter", more="units of the Hybgen coordinate")
  call regridding_preadjust_reqs(CS, do_conv, do_unmix, shared_CS)
  call check(error, do_conv, .false., more="Hybgen needs no convective adjustment")
  call check(error, do_unmix, .true., more="Hybgen unmixing was asked for")
  nk_shared = 0
  if (associated(shared_CS)) nk_shared = shared_CS%nk
  call check(error, nk_shared, 5, more="Hybgen parameters are shared with the unmixing")

  call set_layers(fx, h, at_rest=.false.)
  call set_state(fx, h, EOS, tv, at_targets=.false.)
  call initialize_remapping(remapCS, "PLM", answer_date=99991231)
  allocate(h_new(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5), source=0.0)
  allocate(dzI(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 6), source=0.0)
  allocate(PCM_cell(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5), source=.false.)
  call regridding_main(remapCS, CS, fx%G, fx%GV, fx%US, h, tv, h_new, dzI, PCM_cell=PCM_cell)

  ! The same regridding with a control structure that is set up directly from the same parameters
  call init_hybgen_regrid(HCS, fx%GV, fx%US, fx%PF)
  allocate(nom_depth(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=depth_m*fx%GV%m_to_H)
  allocate(dzD(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 6), source=0.0)
  allocate(PCM_direct(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5), source=.false.)
  call hybgen_regrid(fx%G, fx%GV, fx%US, h, nom_depth, tv, HCS, dzD, PCM_direct)
  do j = fx%G%jsc, fx%G%jec ; do i = fx%G%isc, fx%G%iec
    call check_real_array(error, dzI(i,j,:)*fx%GV%H_to_m, dzD(i,j,:)*fx%GV%H_to_m, &
                          more="regridding_main interface motion is that of the Hybgen driver", thr=1.0e-9)
    call check(error, all(PCM_cell(i,j,:) .eqv. PCM_direct(i,j,:)), .true., more="PCM flags of regridding_main")
    do k = 1, 5
      call check_real(error, h_new(i,j,k)*fx%GV%H_to_m, (h(i,j,k) + dzD(i,j,k) - dzD(i,j,k+1))*fx%GV%H_to_m, &
                      more="regridding_main thicknesses follow the interface motion", thr=1.0e-9)
    enddo
  enddo ; enddo
  call end_hybgen_regrid(HCS)
  call end_remapping(remapCS)
  call end_state(tv)
  deallocate(h, h_new, dzI, dzD, nom_depth, PCM_cell, PCM_direct)
  call end_regridding(CS)
  call restore_shared_grid(fx, gcopy)
  call test_fixture_end(fx)
end subroutine test_regridding_main

!> Write a file with the minimum layer thicknesses and the target densities that init_hybgen_regrid reads
subroutine write_coord_file(fx, filename, dp0, ds0, rho)
  type(test_fixture_type), intent(in) :: fx !< The test fixture
  character(len=*),        intent(in) :: filename !< The name of the file to write
  real,                    intent(in) :: dp0(:) !< The deep minimum layer thicknesses [m]
  real,                    intent(in) :: ds0(:) !< The shallow minimum layer thicknesses [m]
  real,                    intent(in) :: rho(:) !< The target layer densities [kg m-3]
  type(vardesc) :: vars(3) ! The descriptions of the variables
  type(MOM_field) :: fields(3) ! The fields in the file
  type(MOM_netCDF_file) :: IO_handle ! The I/O handle of the file

  vars(1) = var_desc("dp0", "meter", "Deep z-level minimum thicknesses for Hybgen", '1', 'L', '1')
  vars(2) = var_desc("ds0", "meter", "Shallow z-level minimum thicknesses for Hybgen", '1', 'L', '1')
  vars(3) = var_desc("Rho_tgt", "kg m-3", "Target coordinate potential densities for Hybgen", '1', 'L', '1')
  call create_MOM_file(IO_handle, trim(filename), vars, 3, fields, SINGLE_FILE, GV=fx%GV)
  call MOM_write_field(IO_handle, fields(1), dp0)
  call MOM_write_field(IO_handle, fields(2), ds0)
  call MOM_write_field(IO_handle, fields(3), rho)
  call IO_handle%close()
end subroutine write_coord_file

!> The profiles of a coordinate file are used in place of those in the parameter file and of the target densities
!! of the vertical grid
subroutine test_coord_file(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(hybgen_regrid_CS), pointer :: CS => NULL() ! The Hybgen control structure
  type(shared_grid_copy) :: gcopy ! The copy of the shared grids that is restored at the end
  real :: dp0k(5), ds0k(5), tgt(5) ! Profiles from the control structure

  call remove_file(coord_file)
  call test_fixture_init(fx, "hybgen_file_write")
  call write_coord_file(fx, coord_file, [100., 150., 200., 250., 300.], [10., 20., 30., 40., 50.], rho_tgt)
  call test_fixture_end(fx)

  call test_fixture_init(fx, "hybgen_file_read", [character(len=60) :: 'HYBGEN_COORD_FILE = "'//coord_file//'"', &
                         'HYBGEN_TGT_DENSITY_VAR = "Rho_tgt"', 'HYBGEN_MIN_THICKNESS = 120.'])
  call save_shared_grid(fx, gcopy)
  fx%GV%Rlay(:) = 0.0 ! The vertical grid has no information on the target densities
  call init_hybgen_regrid(CS, fx%GV, fx%US, fx%PF)
  call get_hybgen_regrid_params(CS, dp0k=dp0k, ds0k=ds0k, target_density=tgt)
  ! The first deep thickness is raised to the minimum thickness of 120 m.
  call check_real_array(error, dp0k*fx%GV%H_to_m, [120., 150., 200., 250., 300.], &
                        more="deep thicknesses read from the file [m]", thr=1.0e-9)
  call check_real_array(error, ds0k*fx%GV%H_to_m, [10., 20., 30., 40., 50.], &
                        more="shallow thicknesses read from the file [m]", thr=1.0e-9)
  call check_real_array(error, tgt*fx%US%R_to_kg_m3, rho_tgt, more="target densities read from the file [kg m-3]", &
                        thr=1.0e-9)
  call end_hybgen_regrid(CS)
  call restore_shared_grid(fx, gcopy)
  call test_fixture_end(fx)
  call remove_file(coord_file)
end subroutine test_coord_file

end module MOM_hybgen_regrid_driver_tests
