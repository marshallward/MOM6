! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the thermodynamic and mechanical coupling of the ice shelf model, MOM_ice_shelf: setting up a shelf
!! from a file with initialize_ice_shelf, the melt and freezing fluxes of shelf_calc_flux, the forcing fields that the
!! shelf adds to the ocean, the thinning of the shelf by melting, frazil and the constant sea level.
!!
!! The grid is the 400 x 300 km grid of the test fixture, with 100 km cells whose centers are at x = 50, 150, 250 and
!! 350 km.  The shelf, which is written to a file by each test, has thicknesses of 300, 200 and 200 m in the first
!! three cells, which cover the fractions 1, 1 and 1/2 of the cells, and the fourth cell is open water.  The ice has a
!! density of 900 kg m-3, the ocean 1035 kg m-3, the latent heat of fusion is 3.34e5 J kg-1 and the heat capacity of
!! sea water 3991.86795711963 J kg-1 K-1.  Each test sets its parameters in MKS units and compares in MKS units, so
!! that the tests run with dimensional rescaling check the unit conversions.
module MOM_ice_shelf_tests

use MOM_EOS, only : calculate_TFreeze
use MOM_forcing_type, only : forcing, mech_forcing
use MOM_grid, only : ocean_grid_type
use MOM_ice_shelf, only : ice_shelf_CS, initialize_ice_shelf, shelf_calc_flux, ice_shelf_query, ice_shelf_end
use MOM_ice_shelf, only : add_shelf_forces, adjust_ice_sheet_frazil, ice_sheet_calving_to_ocean_sfc
use MOM_ice_shelf, only : initialize_ice_shelf_fluxes, initialize_ice_shelf_forces, add_shelf_pressure
use MOM_ice_shelf, only : solo_step_ice_shelf, change_thickness_using_precip, initialize_ice_SMB, update_ice_smb
use MOM_ice_shelf, only : change_thickness_using_melt, integrate_over_ice_sheet_area, ice_shelf_save_restart
use MOM_diag_mediator_tests, only : read_var
use MOM_diag_manager_infra, only : diag_manager_set_time_end_infra, MOM_diag_manager_end
use MOM_IS_diag_mediator, only : MOM_IS_diag_send_complete
use netcdf, only : nf90_open, nf90_close, nf90_noerr, nf90_nowrite
use MOM_ice_shelf_test_utils, only : write_T_file, write_TB_file
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, check_real_array, fail, remove_file, remove_files
use MOM_time_manager, only : time_type, set_time
use MOM_unit_scaling, only : unit_scale_type
use MOM_variables, only : surface
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, collect_diag_tests, collect_scalar_tests
! These are shared with the tests of MOM_ice_shelf_more_tests.
public :: shelf_setup, setup_shelf, end_shelf, set_ocean, calc_flux, tfreeze_at
public :: melt_2eq, rho_ice, rho_ocn, Lf, Cp_ocn, Cp_ice, T_ice, dt_s, ocean_mass_kg, f_cell, h_cell

real, parameter :: rho_ice = 900.0 !< The density of ice-shelf ice [kg m-3]
real, parameter :: rho_ocn = 1035.0 !< The reference density of the ocean [kg m-3]
real, parameter :: Lf = 3.34e5 !< The latent heat of fusion, the default of the model [J kg-1]
real, parameter :: Cp_ocn = 3991.86795711963 !< The heat capacity of sea water [J kg-1 K-1]
real, parameter :: Cp_ice = 2.1e3 !< The heat capacity of ice [J kg-1 K-1]
real, parameter :: T_ice = -15.0 !< The temperature of the ice [degC]
real, parameter :: g_earth = 9.8 !< The gravitational acceleration [m s-2]
real, parameter :: h_cell(3) = [300.0, 200.0, 200.0] !< The shelf thickness of the first three cells [m]
real, parameter :: f_cell(3) = [1.0, 1.0, 0.5] !< The fraction of the first three cells that is shelf [nondim]
real, parameter :: dt_s = 3600.0 !< The time step of the flux calculations [s]
real, parameter :: ocean_mass_kg = 1035.0*500.0 !< The mass of the ocean column [kg m-2]

!> The shelf, its forcing and the ocean state of a test
type :: shelf_setup
  type(ice_shelf_CS), pointer :: CS => NULL() !< The ice shelf control structure
  type(mech_forcing) :: forces !< The mechanical forcing
  type(forcing) :: fluxes !< The thermodynamic forcing
  type(surface) :: sfc !< The ocean surface state
  character(len=60) :: thick_file = "" !< The name of the file of shelf thicknesses that was written
end type shelf_setup

contains

!> Collect the tests
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("shelf set-up from a file, query and forcing", test_setup), &
    new_unittest("two-equation melt", test_two_eq), &
    new_unittest("three-equation melt with a constant exchange coefficient", test_three_eq_const), &
    new_unittest("three-equation melt with the stability iteration", test_three_eq_iterate), &
    new_unittest("no melt at the freezing point, and freezing", test_freezing_point), &
    new_unittest("melt limits: mask, cutoff, column mass, factor", test_melt_limits), &
    new_unittest("friction velocity under the shelf", test_ustar), &
    new_unittest("fluxes added to the ocean", test_add_flux), &
    new_unittest("shelf thinning by melt", test_thinning), &
    new_unittest("frazil refreezing onto the shelf", test_frazil), &
    new_unittest("constant sea level balancing flux", test_constant_sea_level), &
    new_unittest("surface mass flux and balance", test_precip_smb), &
    new_unittest("step of the shelf on its own", test_solo_step) ]
end subroutine collect_tests

!> Collect the test of the diagnostics, which has to run in a program of its own with the diagnostics requested
subroutine collect_diag_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("diagnostics of the shelf and its melt", test_diagnostics) ]
end subroutine collect_diag_tests

!> Set up a shelf with the thicknesses and areas of the module description, which are read from a file, plus extra
!! parameters, and allocate the forcing and the ocean surface state.
subroutine setup_shelf(fx, name, extra, S, with_mask, dyn_files, area_scale, thermo, solo, bergs)
  type(test_fixture_type), target, intent(inout) :: fx !< The model setup
  character(len=*),        intent(in)    :: name  !< A name for the test
  character(len=*),        intent(in)    :: extra(:) !< Extra lines of MOM_input text
  type(shelf_setup),       intent(inout) :: S !< The shelf, its forcing and ocean state
  logical,       optional, intent(in)    :: with_mask !< If true, the file has the shelf mask h_mask
  logical,       optional, intent(in)    :: dyn_files !< If true, write the files that the shelf dynamics reads
  real,          optional, intent(in)    :: area_scale !< A factor by which the area of the shelf in the file is
                                                       !! multiplied, which is 1 by default [nondim]
  logical,       optional, intent(in)    :: thermo !< If false, the shelf has no thermodynamics (it is true by default)
  logical,       optional, intent(in)    :: solo !< If true, the shelf is initialized as a solo ice sheet, without
                                                 !! the ocean surface state
  logical,       optional, intent(in)    :: bergs !< If true, the shelf calves icebergs into the ocean
  ! Local variables
  character(len=60), allocatable :: lines(:) ! All of the lines of MOM_input text
  real :: ascale ! The factor by which the area in the file is multiplied [nondim]
  logical :: do_solo ! If true, the shelf is a solo ice sheet
  logical :: do_bergs ! If true, the shelf calves icebergs
  real, allocatable :: data(:,:,:) ! The fields of the thickness file [various]
  type(time_type) :: Time0 ! The model time [s]
  logical :: thermo_on ! If true, the shelf has thermodynamics
  integer :: i, j, n ! Indices

  thermo_on = .true. ; if (present(thermo)) thermo_on = thermo
  ascale = 1.0 ; if (present(area_scale)) ascale = area_scale
  do_solo = .false. ; if (present(solo)) do_solo = solo
  do_bergs = .false. ; if (present(bergs)) do_bergs = bergs
  lines = [ character(len=60) :: 'ICE_PROFILE_CONFIG = "FILE"', 'ICE_THICKNESS_FILE = "'//name//'_thick.nc"', &
      'SHELF_THERMO = '//merge('True ', 'False', thermo_on), 'REENTRANT_X = False', 'DENSITY_ICE = 900.0', &
      'DRAG_BG_VEL_SHELF = 0.0' ]
  lines = [ lines, [ character(len=60) :: extra ] ]
  S%thick_file = name//"_thick.nc"
  call test_fixture_init(fx, name, lines)
  allocate(data(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 3), source=0.0)
  do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    n = i - fx%G%isc + 1
    if ((n >= 1) .and. (n <= 3)) then
      data(i,j,1) = h_cell(n)
      data(i,j,2) = ascale * f_cell(n) * fx%G%areaT(i,j) * fx%US%L_to_m**2
      data(i,j,3) = merge(1.0, 2.0, n < 3)
    endif
  enddo ; enddo
  if (present(with_mask)) then ; if (with_mask) then
    call write_T_file(fx, name//"_thick.nc", ["h_shelf       ", "area_shelf_h ", "h_mask        "], data)
  else
    call write_T_file(fx, name//"_thick.nc", ["h_shelf      ", "area_shelf_h"], data(:,:,1:2))
  endif ; else
    call write_T_file(fx, name//"_thick.nc", ["h_shelf      ", "area_shelf_h"], data(:,:,1:2))
  endif
  if (present(dyn_files)) then ; if (dyn_files) then
    call write_dyn_files(fx, name)
  endif ; endif
  Time0 = set_time(0)
  ! As in the drivers, the shelf is initialized and then the forcing is set up from it.
  if (do_solo) then
    call initialize_ice_shelf(fx%PF, fx%G, Time0, S%CS, fx%diag, Time0, "./", solo_ice_sheet_in=.true., &
                              calve_ice_shelf_bergs=do_bergs)
  else
    call initialize_ice_shelf(fx%PF, fx%G, Time0, S%CS, fx%diag, Time0, "./", sfc_state_in=S%sfc, &
                              calve_ice_shelf_bergs=do_bergs)
  endif
  call initialize_ice_shelf_fluxes(S%CS, fx%G, fx%US, S%fluxes)
  call initialize_ice_shelf_forces(S%CS, fx%G, fx%US, S%forces)
end subroutine setup_shelf

!> Write the files of the flow of the shelf, of the bed depth and of the boundary conditions of the ice, with the
!! velocity of the nodes at zero, the ice floating, the bed at 1000 m and the west edge of the shelf held.
subroutine write_dyn_files(fx, name)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  character(len=*),        intent(in) :: name !< A name for the test
  real, allocatable :: tdat(:,:,:), bdat(:,:,:) ! The fields at tracer and corner points [various]
  integer :: i, j

  allocate(tdat(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,2), source=0.0)
  allocate(bdat(fx%G%IsdB:fx%G%IedB,fx%G%JsdB:fx%G%JedB,6), source=0.0)
  tdat(:,:,1) = 1000.0
  do j=fx%G%JsdB,fx%G%JedB ; do i=fx%G%IsdB,fx%G%IedB
    if (i == fx%G%isc-1) bdat(i,j,1) = 3.0
    bdat(i,j,3) = 1.0 ; bdat(i,j,4) = 1.0
  enddo ; enddo
  call write_TB_file(fx, name//"_vel.nc", ["float_frac"], tdat(:,:,2:2), ["u_shelf", "v_shelf"], bdat(:,:,5:6))
  call write_T_file(fx, name//"_bed.nc", ["depth"], tdat(:,:,1:1))
  call write_TB_file(fx, name//"_bc.nc", [character(len=1) ::], tdat(:,:,1:0), &
                     ["ufacemask", "vfacemask", "umask    ", "vmask    ", "ubdry_val", "vbdry_val"], bdat)
end subroutine write_dyn_files

!> End the ice shelf and delete the file of thicknesses that was written for it.
subroutine end_shelf(S)
  type(shelf_setup), intent(inout) :: S !< The shelf, its forcing and ocean state

  call ice_shelf_end(S%CS)
  call remove_file(S%thick_file)
end subroutine end_shelf

!> Set the ocean surface state under the shelf to uniform values.
subroutine set_ocean(fx, S, sst, sss, u, v, mass)
  type(test_fixture_type), intent(in) :: fx  !< The model setup
  type(shelf_setup),    intent(inout) :: S   !< The shelf, its forcing and ocean state
  real,                 intent(in)    :: sst !< The surface temperature [degC]
  real,                 intent(in)    :: sss !< The surface salinity [ppt]
  real,                 intent(in)    :: u   !< The zonal velocity [m s-1]
  real,                 intent(in)    :: v   !< The meridional velocity [m s-1]
  real,                 intent(in)    :: mass !< The mass of the ocean column [kg m-2]

  S%sfc%sst(:,:) = sst * fx%US%degC_to_C
  S%sfc%sss(:,:) = sss * fx%US%ppt_to_S
  S%sfc%u(:,:) = u * fx%US%m_s_to_L_T
  S%sfc%v(:,:) = v * fx%US%m_s_to_L_T
  S%sfc%ocean_mass(:,:) = mass * fx%US%kg_m3_to_R * fx%US%m_to_Z
  S%sfc%Hml(:,:) = 50.0 * fx%US%m_to_Z
  if (allocated(S%sfc%frazil)) S%sfc%frazil(:,:) = 0.0
end subroutine set_ocean

!> The freezing point at the shelf base in cell (i,j) for a salinity, at the pressure of the shelf mass [C ~> degC]
real function tfreeze_at(S, i, j, sal)
  type(shelf_setup), intent(in) :: S   !< The shelf, its forcing and ocean state
  integer,           intent(in) :: i   !< The i-index of the cell
  integer,           intent(in) :: j   !< The j-index of the cell
  real,              intent(in) :: sal !< The salinity [S ~> ppt]
  real :: s1(1) ! The salinity [S ~> ppt]
  real :: p1(1) ! The pressure at the shelf base [R L2 T-2 ~> Pa]
  real :: t1(1) ! The freezing point [C ~> degC]

  s1(1) = sal ; p1(1) = S%CS%g_Earth * S%CS%ISS%mass_shelf(i,j)
  call calculate_TFreeze(s1, p1, t1, S%CS%eqn_of_state)
  tfreeze_at = t1(1)
end function tfreeze_at

!> Run shelf_calc_flux for one time step starting at time zero.
subroutine calc_flux(fx, S)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(shelf_setup), intent(inout) :: S !< The shelf, its forcing and ocean state

  call shelf_calc_flux(S%sfc, S%fluxes, set_time(0), dt_s*fx%US%s_to_T, S%CS)
end subroutine calc_flux

!> The shelf file gives the thicknesses of 300, 200 and 200 m in the first three cells, whose fractions covered by
!! ice are 1, 1 and 0.5 (the file has the area of the shelf in the cell, so that hmask is 1 where the shelf fills the
!! cell and 2 where it fills part of it, whether or not the file has the shelf mask).  The mass per unit area is the
!! ice density times the thickness.  The forcing has the fractions of the areas of the pairs of cells that are shelf
!! (1, (1 + 0.5)/2 = 0.75 and 0.5/2 = 0.25 for the u-faces), the pressure g m_shelf (area fraction), and the
!! rigidity K_v m_shelf / rho_ice of the smaller of the two masses.
subroutine test_setup(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(shelf_setup) :: S ! The shelf, its forcing and ocean state
  type(ocean_grid_type), pointer :: G => NULL() ! The shelf grid
  real, allocatable :: frac(:,:) ! The area fraction of the shelf [nondim]
  real, allocatable :: mass(:,:) ! The mass of the shelf [R Z ~> kg m-2]
  real :: cmass(4) ! The expected mass of the shelf in the first four cells [kg m-2]
  logical :: file_exists ! True if the restart file exists
  integer :: i, j, n ! Indices

  call setup_shelf(fx, "ishelf_setup", [character(len=60) :: 'KV_ICE = 1.0e10', 'SAVE_INITIAL_CONDS = True', &
                   'SHELF_IC_OUTPUT_FILE = "ishelf_setup_IC"'], S, with_mask=.true.)
  call check(error, associated(S%CS), more="setup: the shelf control structure is allocated")
  if (.not.associated(S%CS)) then ; call test_fixture_end(fx) ; return ; endif
  G => S%CS%Grid
  call check(error, associated(S%CS%ISS), more="setup: the shelf state is allocated")
  call check(error, S%CS%active_shelf_dynamics, .false., more="setup: the shelf is static")
  call check(error, S%CS%isthermo, .true., more="setup: the shelf is thermodynamically active")
  call check_real(error, S%CS%density_ice*fx%US%R_to_kg_m3, rho_ice, thr=1e-12, rel=.true., &
                  more="setup: the ice density")
  do n=1,3
    i = G%isc + n - 1
    do j=G%jsc,G%jec
      call check_real(error, S%CS%ISS%h_shelf(i,j)*fx%US%Z_to_m, h_cell(n), thr=1e-12, rel=.true., &
                      more="setup: shelf thickness in the cell")
      call check_real(error, S%CS%ISS%area_shelf_h(i,j)/G%areaT(i,j), f_cell(n), thr=1e-12, rel=.true., &
                      more="setup: shelf area fraction in the cell")
      call check_real(error, S%CS%ISS%mass_shelf(i,j)*fx%US%RZ_to_kg_m2, rho_ice*h_cell(n), thr=1e-12, rel=.true., &
                      more="setup: shelf mass is the ice density times the thickness")
      call check_real(error, S%CS%ISS%hmask(i,j), merge(1.0, 2.0, n < 3), more="setup: hmask is 1 for covered " &
                      //"cells and 2 for the partly covered cell")
    enddo
  enddo
  do j=G%jsc,G%jec
    call check_real(error, S%CS%ISS%hmask(G%iec,j), 0.0, more="setup: hmask is 0 past the edge")
    call check_real(error, S%CS%ISS%area_shelf_h(G%iec,j), 0.0, more="setup: no shelf area past the edge")
    call check_real(error, S%CS%ISS%melt_mask(G%isc,j), 1.0, more="setup: melting is allowed by default")
  enddo

  ! The query returns the area fractions and masses
  allocate(frac(G%isd:G%ied,G%jsd:G%jed), mass(G%isd:G%ied,G%jsd:G%jed))
  call ice_shelf_query(S%CS, G, frac_shelf_h=frac, mass_shelf=mass)
  cmass(:) = [rho_ice*h_cell, 0.0]
  do n=1,3
    i = G%isc + n - 1
    call check_real(error, frac(i,G%jsc), f_cell(n), thr=1e-12, rel=.true., more="query: area fraction")
    call check_real(error, mass(i,G%jsc)*fx%US%RZ_to_kg_m2, cmass(n), thr=1e-12, rel=.true., more="query: mass")
  enddo
  call check_real(error, frac(G%iec,G%jsc), 0.0, more="query: no shelf in the last cell")

  ! The fluxes set up by the initialization have the area fraction, and the pressure of the shelf
  call check_real(error, S%fluxes%frac_shelf_h(G%isc+2,G%jsc), 0.5, thr=1e-12, more="init: flux fraction of shelf")
  call check_real(error, S%fluxes%p_surf(G%isc,G%jsc)*fx%US%RL2_T2_to_Pa, g_earth*rho_ice*h_cell(1), thr=1e-10, &
                  rel=.true., more="init: p_surf is g times the shelf mass for a fully covered cell")
  call check_real(error, S%fluxes%p_surf(G%isc+2,G%jsc)*fx%US%RL2_T2_to_Pa, 0.5*g_earth*rho_ice*h_cell(3), &
                  thr=1e-10, rel=.true., more="init: p_surf of the half covered cell is half of g times the mass")
  call check_real(error, S%fluxes%p_surf(G%iec,G%jsc), 0.0, more="init: no pressure from open water")

  ! The forces: the fractions of the u- and v-faces that are shelf, and the rigidity
  call check_real(error, S%forces%frac_shelf_u(G%isc,G%jsc), 1.0, thr=1e-12, &
                  more="forces: u-face between two shelf cells is fully covered")
  call check_real(error, S%forces%frac_shelf_u(G%isc+1,G%jsc), 0.75, thr=1e-12, &
                  more="forces: u-face between the full and half covered cells is (1 + 0.5)/2")
  call check_real(error, S%forces%frac_shelf_u(G%isc+2,G%jsc), 0.25, thr=1e-12, &
                  more="forces: u-face between the half covered cell and open water is 0.25")
  call check_real(error, S%forces%frac_shelf_u(G%iec,G%jsc), 0.0, more="forces: u-face in open water")
  call check_real(error, S%forces%frac_shelf_v(G%isc,G%jsc+1), 1.0, thr=1e-12, more="forces: v-face of full cells")
  call check_real(error, S%forces%frac_shelf_v(G%isc+2,G%jsc+1), 0.5, thr=1e-12, more="forces: v-face of half cells")
  call check_real(error, S%forces%p_surf(G%isc,G%jsc)*fx%US%RL2_T2_to_Pa, g_earth*rho_ice*h_cell(1), thr=1e-10, &
                  rel=.true., more="forces: p_surf of a full cell")
  ! The rigidity is K_v / rho_ice times the smaller of the masses of the two cells.
  call check_real(error, S%forces%rigidity_ice_u(G%isc,G%jsc)*fx%US%L_to_m**3*fx%US%L_to_Z*fx%US%s_to_T, &
                  1.0e10/rho_ice * (rho_ice*h_cell(2)), thr=1e-10, rel=.true., &
                  more="forces: u rigidity is the viscosity over the density times the smaller mass")
  call check_real(error, S%forces%rigidity_ice_v(G%isc,G%jsc+1)*fx%US%L_to_m**3*fx%US%L_to_Z*fx%US%s_to_T, &
                  1.0e10/rho_ice * (rho_ice*h_cell(1)), thr=1e-10, rel=.true., &
                  more="forces: v rigidity of two cells of equal thickness")
  call check_real(error, S%forces%rigidity_ice_u(G%iec,G%jsc), 0.0, more="forces: no rigidity in open water")

  ! Re-adding the forces without the shelf area leaves the area unchanged, and accumulates pressure if requested
  S%forces%frac_shelf_u(:,:) = -7.0
  call add_shelf_forces(fx%G, fx%US, S%CS, S%forces, do_shelf_area=.false.)
  call check_real(error, S%forces%frac_shelf_u(G%isc,G%jsc), -7.0, more="forces: area is untouched when not requested")
  S%forces%accumulate_p_surf = .true.
  call add_shelf_forces(fx%G, fx%US, S%CS, S%forces, do_shelf_area=.false.)
  call check_real(error, S%forces%p_surf(G%isc,G%jsc)*fx%US%RL2_T2_to_Pa, 2.0*g_earth*rho_ice*h_cell(1), thr=1e-10, &
                  rel=.true., more="forces: p_surf accumulates when asked to")

  ! The integral over the shelf area of a uniform field is its value times the shelf area
  mass(:,:) = 2.0
  call check_real(error, integrate_over_ice_sheet_area(G, S%CS%ISS, mass, 1.0)*fx%US%L_to_m**2, &
                  2.0*3.0*2.5*G%areaT(G%isc,G%jsc)*fx%US%L_to_m**2, thr=1e-10, rel=.true., &
                  more="integral of a uniform field over the shelf is 2 times the shelf area of 3 rows of 2.5 cells")

  ! The restart file with the shelf is written to the directory, which needs the trailing slash because the file name
  ! is appended to it as it is.  A file from an earlier run is deleted first.
  call remove_files([character(len=40) :: "Shelf.res.nc", ".Shelf.res.nc"])
  call ice_shelf_save_restart(S%CS, set_time(0), directory="./")
  inquire(file="Shelf.res.nc", exist=file_exists)
  call check(error, file_exists, .true., more="setup: the restart file of the shelf is written")
  call remove_files([character(len=40) :: "Shelf.res.nc", ".Shelf.res.nc"])
  call remove_file("ishelf_setup_IC.nc")
  call end_shelf(S)
  call test_fixture_end(fx)
end subroutine test_setup

!> In the two-equation form the heat flux from the ocean is rho_0 c_p gamma_T (T_f - T_ocean), with the freezing
!! point at the salinity of the ocean and the pressure of the shelf base, and the melt is -(heat flux)/L_f.  With the
!! ocean 2.4 K above freezing, gamma_T = 1e-4 m s-1 gives a heat flux of about -1000 W m-2 and melt of 3e-3 kg m-2 s-1.
subroutine test_two_eq(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(shelf_setup) :: S ! The shelf, its forcing and ocean state
  real :: tf ! The freezing point at the shelf base [degC]
  real :: q ! The expected heat flux into the shelf from the ocean [W m-2]
  integer :: i, j, n ! Indices

  call setup_shelf(fx, "ishelf_two_eq", [character(len=60) :: 'SHELF_THREE_EQN = False', &
                   'SHELF_2EQ_GAMMA_T = 1.0E-4'], S)
  call set_ocean(fx, S, 0.5, 34.5, 0.1, 0.0, ocean_mass_kg)
  call calc_flux(fx, S)
  do n=1,3
    i = S%CS%Grid%isc + n - 1
    j = S%CS%Grid%jsc + 1
    tf = tfreeze_at(S, i, j, 34.5*fx%US%ppt_to_S)*fx%US%C_to_degC
    q = rho_ocn * Cp_ocn * 1.0e-4 * (tf - 0.5)
    call check_real(error, S%CS%ISS%tfreeze(i,j)*fx%US%C_to_degC, tf, thr=1e-12, rel=.true., &
                    more="two-equation: the freezing point at the salinity of the ocean")
    call check_real(error, S%CS%ISS%tflux_ocn(i,j)*fx%US%QRZ_T_to_W_m2, q, thr=1e-10, rel=.true., &
                    more="two-equation: ocean heat flux is rho c_p gamma_T (T_f - T)")
    call check_real(error, S%CS%ISS%water_flux(i,j)*fx%US%RZ_T_to_kg_m2s, -q/Lf, thr=1e-10, rel=.true., &
                    more="two-equation: the melt is the heat flux over the latent heat")
    call check_real(error, S%fluxes%iceshelf_melt(i,j)*fx%US%RZ_T_to_kg_m2s, -q/Lf, thr=1e-10, rel=.true., &
                    more="two-equation: the melt is passed out in the fluxes")
    call check_real(error, S%CS%ISS%tflux_shelf(i,j), 0.0, more="two-equation: no heat conduction into the ice")
  enddo
  call check(error, S%CS%ISS%water_flux(S%CS%Grid%isc,S%CS%Grid%jsc+1) > 0.0, more="two-equation: melting is positive")
  call check_real(error, S%CS%ISS%water_flux(S%CS%Grid%iec,S%CS%Grid%jsc+1), 0.0, &
    more="two-equation: no melt in open water")
  call check_real(error, S%CS%ISS%tflux_ocn(S%CS%Grid%iec,S%CS%Grid%jsc+1), 0.0, &
    more="two-equation: no heat flux in open water")
  call end_shelf(S)
  call test_fixture_end(fx)
end subroutine test_two_eq

!> With a constant exchange coefficient and the salinity at the ice base found from a quadratic, the heat flux
!! is rho_0 c_p gamma_T u* (T_f - T), with the friction velocity u* = sqrt(c_d |u|^2) from the 0.1 m/s flow and
!! the drag coefficient c_d = 0.003, and the freezing point is T_f = -0.054 S_b for the salinity S_b at the base.
!! The quadratic is the balance c_p gamma_T (T_f - T) S_b = L_f gamma_S (S_b - S), which is checked using S_b found
!! from the freezing point.  The melt is then the heat flux over L_f + c_i (T_f - T_ice), and the heat conduction
!! into the ice is the heat flux plus L_f times the melt.  If the ice is an insulator the melt is the heat flux over
!! L_f and there is no conduction.
subroutine test_three_eq_const(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(shelf_setup) :: S ! The shelf, its forcing and ocean state
  real :: tf ! The freezing point at the shelf base [degC]
  real :: sb ! The salinity at the shelf base [ppt]
  real :: ustar ! The friction velocity [m s-1]
  real :: q ! The expected heat flux into the shelf from the ocean [W m-2]
  real :: wf ! The expected melt rate [kg m-2 s-1]
  real :: gt, gs ! The heat and salt transfer coefficients [nondim]
  integer :: i, j, n, pass ! Indices

  gt = 2.2e-2 ; gs = gt/35.0
  ustar = sqrt(0.003 * 0.1**2)
  do pass=1,2
    if (pass == 1) then
      call setup_shelf(fx, "ishelf_three_const", [character(len=60) :: 'SHELF_3EQ_GAMMA = True', &
                       'SHELF_S_ROOT = True', 'TFREEZE_FORM = "LINEAR"', 'DTFREEZE_DP = 0.0'], S)
    else
      call setup_shelf(fx, "ishelf_three_insul", [character(len=60) :: 'SHELF_3EQ_GAMMA = True', &
                       'SHELF_S_ROOT = True', 'TFREEZE_FORM = "LINEAR"', 'DTFREEZE_DP = 0.0', &
                       'SHELF_INSULATOR = True'], S)
    endif
    call set_ocean(fx, S, 0.5, 34.5, 0.1, 0.0, ocean_mass_kg)
    call calc_flux(fx, S)
    do n=1,3
      i = S%CS%Grid%isc + n - 1
      j = S%CS%Grid%jsc + 1
      tf = S%CS%ISS%tfreeze(i,j)*fx%US%C_to_degC
      sb = tf / (-0.054)
      call check_real(error, S%fluxes%ustar_shelf(i,j)*fx%US%Z_to_m*fx%US%s_to_T, ustar, thr=1e-12, rel=.true., &
                      more="three-equation: friction velocity from the speed of the flow")
      call check_real(error, cp_ocn*gt*(tf - 0.5)*sb, Lf*gs*(sb - 34.5), thr=1e-9, rel=.true., &
                      more="three-equation: the interface salinity balances the heat and salt fluxes")
      call check(error, (sb < 34.5) .and. (sb > 0.0), more="three-equation: melting freshens the interface")
      q = rho_ocn * Cp_ocn * gt * ustar * (tf - 0.5)
      call check_real(error, S%CS%ISS%tflux_ocn(i,j)*fx%US%QRZ_T_to_W_m2, q, thr=1e-9, rel=.true., &
                      more="three-equation: ocean heat flux is rho c_p gamma_T u* (T_f - T)")
      if (pass == 1) then
        wf = -q / (Lf + Cp_ice*(tf - T_ice))
        call check_real(error, S%CS%ISS%tflux_shelf(i,j)*fx%US%QRZ_T_to_W_m2, q + Lf*wf, thr=1e-9, rel=.true., &
                        more="three-equation: heat conducted into the ice is the heat flux plus L_f times the melt")
      else
        wf = -q / Lf
        call check_real(error, S%CS%ISS%tflux_shelf(i,j), 0.0, more="three-equation: an insulator conducts no heat")
      endif
      call check_real(error, S%CS%ISS%water_flux(i,j)*fx%US%RZ_T_to_kg_m2s, wf, thr=1e-9, rel=.true., &
                      more="three-equation: melt from the heat flux")
    enddo
    call end_shelf(S)
    call test_fixture_end(fx)
  enddo
end subroutine test_three_eq_const

!> The default three-equation melt iterates for the salinity at the ice base, and finds the exchange coefficients
!! that depend on the buoyancy flux.  The result must satisfy the relations that do not depend on the details of the
!! iteration: the melt is the heat flux over L_f + c_i (T_f - T_ice); the heat conducted into the ice is the heat
!! flux plus L_f times the melt; and the freezing point T_f = -0.054 S_b gives the interface salinity S_b, for
!! which the salt balance S_b = S m / (m + w) gives the salt exchange rate m = w S_b / (S - S_b) for the melt w.
!! The salt and heat exchange rates differ only by their molecular terms, so that the heat exchange coefficient
!! 1/Gamma_T = Q/(rho c_p u* (T_f - T)) and the salt one 1/Gamma_S = m/(rho u*) have
!! Gamma_S - Gamma_T = 12.5 (Sc^(2/3) - Pr^(2/3)) for Schmidt number Sc = nu / kappa_S and Prandtl number Pr = nu /
!! kappa_T.
!! This is for ice melting, with a stabilizing buoyancy flux, and with the stability correction being iterated or not.
subroutine test_three_eq_iterate(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(shelf_setup) :: S ! The shelf, its forcing and ocean state
  real :: tf ! The freezing point at the shelf base [degC]
  real :: sb ! The salinity at the shelf base [ppt]
  real :: ustar ! The friction velocity [m s-1]
  real :: q ! The heat flux into the shelf from the ocean [W m-2]
  real :: wf ! The melt rate [kg m-2 s-1]
  real :: m ! The salt exchange rate [kg m-2 s-1]
  real :: gam_t, gam_s ! The inverse of the heat and salt exchange coefficients [nondim]
  real :: sc, pr ! The Schmidt and Prandtl numbers [nondim]
  integer :: i, j, n, pass ! Indices

  ustar = sqrt(0.003 * 0.1**2)
  sc = 1.95e-6 / 8.02e-10 ; pr = 1.95e-6 / 1.41e-7
  do pass=1,3
    if (pass == 1) then
      call setup_shelf(fx, "ishelf_three_it1", [character(len=60) :: 'TFREEZE_FORM = "LINEAR"', &
                       'DTFREEZE_DP = 0.0'], S)
    elseif (pass == 2) then
      call setup_shelf(fx, "ishelf_three_it2", [character(len=60) :: 'TFREEZE_FORM = "LINEAR"', &
                       'DTFREEZE_DP = 0.0', 'ICE_SHELF_BUOYANCY_FLUX_ITT_BUGFIX = False', &
                       'ICE_SHELF_SALT_FLUX_ITT_BUGFIX = False'], S)
    else
      call setup_shelf(fx, "ishelf_three_it3", [character(len=60) :: 'TFREEZE_FORM = "LINEAR"', &
                       'DTFREEZE_DP = 0.0', 'SHELF_3EQ_GAMMA = True'], S)
    endif
    call set_ocean(fx, S, 0.5, 34.5, 0.1, 0.0, ocean_mass_kg)
    call calc_flux(fx, S)
    do n=1,3
      i = S%CS%Grid%isc + n - 1
      j = S%CS%Grid%jsc + 1
      tf = S%CS%ISS%tfreeze(i,j)*fx%US%C_to_degC
      sb = tf / (-0.054)
      q = S%CS%ISS%tflux_ocn(i,j)*fx%US%QRZ_T_to_W_m2
      wf = S%CS%ISS%water_flux(i,j)*fx%US%RZ_T_to_kg_m2s
      call check(error, (sb < 34.5) .and. (sb > 0.0), more="three-equation: melting freshens the interface")
      call check(error, (q < 0.0) .and. (wf > 0.0), more="three-equation: a warm ocean melts the shelf")
      call check_real(error, wf, -q / (Lf + Cp_ice*(tf - T_ice)), thr=1e-9, rel=.true., &
                      more="three-equation: melt from the heat flux")
      call check_real(error, S%CS%ISS%tflux_shelf(i,j)*fx%US%QRZ_T_to_W_m2, q + Lf*wf, thr=1e-9, rel=.true., &
                      more="three-equation: heat conducted into the ice is the heat flux plus L_f times the melt")
      if (pass < 3) then
        m = wf * sb / (34.5 - sb)
        gam_t = rho_ocn * Cp_ocn * ustar * (tf - 0.5) / q
        gam_s = rho_ocn * ustar / m
        call check_real(error, gam_s - gam_t, 12.5*(sc**(2.0/3.0) - pr**(2.0/3.0)), thr=1.0e-2, rel=.true., &
                        more="three-equation: the salt and heat exchange differ by their molecular terms")
      endif
    enddo
    call end_shelf(S)
    call test_fixture_end(fx)
  enddo
end subroutine test_three_eq_iterate

!> With the ocean at the freezing point of its own salinity at the shelf base there is no heat flux and no melt, so
!! that the shelf is left alone, for the three-equation form that finds the interface salinity by iteration.  With
!! the ocean 0.1 K below freezing, the shelf freezes and the heat flux Q = rho c_p gamma u* (T_f - T) > 0 into the
!! shelf makes the water flux -Q/L_f < 0, with no heat conducted into the ice.
subroutine test_freezing_point(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(shelf_setup) :: S ! The shelf, its forcing and ocean state
  integer :: i, j, n ! Indices

  call setup_shelf(fx, "ishelf_freezing", [character(len=60) :: 'SHELF_3EQ_GAMMA = True'], S)
  call set_ocean(fx, S, 0.5, 34.5, 0.1, 0.0, ocean_mass_kg)
  j = S%CS%Grid%jsc + 1
  do n=1,3
    i = S%CS%Grid%isc + n - 1
    S%sfc%sst(i,j) = tfreeze_at(S, i, j, 34.5*fx%US%ppt_to_S)
  enddo
  call calc_flux(fx, S)
  do n=1,3
    i = S%CS%Grid%isc + n - 1
    call check_real(error, S%CS%ISS%tflux_ocn(i,j), 0.0, thr=1e-9*fx%US%W_m2_to_QRZ_T, &
                    more="freezing point: no heat flux when the ocean is at the freezing point")
    call check_real(error, S%CS%ISS%water_flux(i,j), 0.0, thr=1e-12*fx%US%kg_m2s_to_RZ_T, &
                    more="freezing point: no melt when the ocean is at the freezing point")
  enddo
  ! Below the freezing point, with a constant exchange coefficient, the shelf freezes and the water flux is -Q/L_f
  do n=1,3
    i = S%CS%Grid%isc + n - 1
    S%sfc%sst(i,j) = tfreeze_at(S, i, j, 34.5*fx%US%ppt_to_S) - 0.1*fx%US%degC_to_C
  enddo
  call calc_flux(fx, S)
  do n=1,3
    i = S%CS%Grid%isc + n - 1
    call check(error, S%CS%ISS%tflux_ocn(i,j) > 0.0, more="freezing: heat flows into the shelf from the ocean")
    call check_real(error, S%CS%ISS%water_flux(i,j)*fx%US%RZ_T_to_kg_m2s, &
                    -S%CS%ISS%tflux_ocn(i,j)*fx%US%QRZ_T_to_W_m2/Lf, thr=1e-9, rel=.true., &
                    more="freezing: the water flux is minus the heat flux over L_f")
    call check_real(error, S%CS%ISS%tflux_shelf(i,j), 0.0, more="freezing: no heat conducted into the ice")
  enddo
  call end_shelf(S)
  call test_fixture_end(fx)
end subroutine test_freezing_point

!> The expected melt rate of the two-equation form for a uniform ocean [kg m-2 s-1]
real function melt_2eq(S, US, i, j, sst, sss, gamma_t)
  type(shelf_setup),     intent(in) :: S   !< The shelf, its forcing and ocean state
  type(unit_scale_type), intent(in) :: US  !< A dimensional unit scaling type
  integer,               intent(in) :: i   !< The i-index of the cell
  integer,               intent(in) :: j   !< The j-index of the cell
  real,                  intent(in) :: sst !< The ocean temperature [degC]
  real,                  intent(in) :: sss !< The ocean salinity [ppt]
  real,                  intent(in) :: gamma_t !< The exchange velocity [m s-1]
  real :: tf ! The freezing point at the shelf base [degC]

  tf = tfreeze_at(S, i, j, sss*US%ppt_to_S)*US%C_to_degC
  melt_2eq = -(rho_ocn * Cp_ocn * gamma_t * (tf - sst)) / Lf
end function melt_2eq

!> The melt is not changed by the melt mask except where it is zero, and a cutoff depth, a minimum column mass and
!! a flux factor limit or scale it.  All use the two-equation melt of the cells, which is computed as in
!! test_two_eq: (1) with the melt mask zero in the second cell the water flux there is zero and the other cells melt as
!! before; (2) with a cutoff depth of 220 m the melt is zero in the cells whose ice mass is below rho_0 times the cutoff
!! depth (227700 kg m-2), which are the second and third (180000 kg m-2) and not the first (270000 kg m-2); (3) with
!! a column thickness threshold of 600 m, which is 621000 kg m-2, an ocean of 517500 kg m-2 does not melt the shelf
!! and one of 724500 kg m-2 in the second cell does; and (4) a flux factor of 0.5 halves the heat flux and melt.
subroutine test_melt_limits(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(shelf_setup) :: S ! The shelf, its forcing and ocean state
  real :: w(3) ! The unlimited melt rates in the first three cells [kg m-2 s-1]
  integer :: i, j, n, pass ! Indices

  do pass=1,4
    select case (pass)
      case (1) ; call setup_shelf(fx, "ishelf_limit_mask", [character(len=60) :: 'SHELF_THREE_EQN = False', &
                                  'SHELF_2EQ_GAMMA_T = 1.0E-4'], S)
      case (2) ; call setup_shelf(fx, "ishelf_limit_cutoff", [character(len=60) :: 'SHELF_THREE_EQN = False', &
                                  'SHELF_2EQ_GAMMA_T = 1.0E-4', 'MELTING_CUTOFF_DEPTH = 220.0'], S)
      case (3) ; call setup_shelf(fx, "ishelf_limit_col", [character(len=60) :: 'SHELF_THREE_EQN = False', &
                                  'SHELF_2EQ_GAMMA_T = 1.0E-4', 'COL_THICK_MELT_THRESHOLD = 600.0'], S)
      case default ; call setup_shelf(fx, "ishelf_limit_factor", [character(len=60) :: 'SHELF_THREE_EQN = False', &
                                  'SHELF_2EQ_GAMMA_T = 1.0E-4', 'ICE_SHELF_FLUX_FACTOR = 0.5'], S)
    end select
    call set_ocean(fx, S, 0.5, 34.5, 0.1, 0.0, ocean_mass_kg)
    j = S%CS%Grid%jsc + 1
    do n=1,3
      i = S%CS%Grid%isc + n - 1
      w(n) = melt_2eq(S, fx%US, i, j, 0.5, 34.5, 1.0e-4)
    enddo
    if (pass == 1) S%CS%ISS%melt_mask(S%CS%Grid%isc+1,:) = 0.0
    if (pass == 3) S%sfc%ocean_mass(S%CS%Grid%isc+1,:) = 724500.0 * fx%US%kg_m3_to_R * fx%US%m_to_Z
    call calc_flux(fx, S)
    select case (pass)
      case (1)
        call check_real(error, S%CS%ISS%water_flux(S%CS%Grid%isc,j)*fx%US%RZ_T_to_kg_m2s, w(1), thr=1e-10, rel=.true., &
                        more="melt mask: the first cell melts")
        call check_real(error, S%CS%ISS%water_flux(S%CS%Grid%isc+1,j), 0.0, more="melt mask: no melt where it is zero")
        call check_real(error, S%CS%ISS%tflux_ocn(S%CS%Grid%isc+1,j), 0.0, &
          more="melt mask: no heat flux where it is zero")
        call check_real(error, S%CS%ISS%water_flux(S%CS%Grid%isc+2,j)*fx%US%RZ_T_to_kg_m2s, w(3), &
                        thr=1e-10, rel=.true., &
                        more="melt mask: the third cell melts")
      case (2)
        call check_real(error, S%CS%ISS%water_flux(S%CS%Grid%isc,j)*fx%US%RZ_T_to_kg_m2s, w(1), thr=1e-10, rel=.true., &
                        more="cutoff: the thick first cell melts")
        call check_real(error, S%CS%ISS%water_flux(S%CS%Grid%isc+1,j), 0.0, more="cutoff: no melt of the second cell")
        call check_real(error, S%CS%ISS%water_flux(S%CS%Grid%isc+2,j), 0.0, more="cutoff: no melt of the third cell")
        call check(error, S%CS%ISS%tflux_ocn(S%CS%Grid%isc+1,j) < 0.0, &
                   more="cutoff: the heat flux is still computed where the melt is cut off")
      case (3)
        call check_real(error, S%CS%ISS%water_flux(S%CS%Grid%isc,j), 0.0, &
          more="column mass: no melt below the threshold")
        call check_real(error, S%CS%ISS%water_flux(S%CS%Grid%isc+1,j)*fx%US%RZ_T_to_kg_m2s, w(2), &
                        thr=1e-10, rel=.true., &
                        more="column mass: melt of the second cell above the threshold")
        call check_real(error, S%CS%ISS%tflux_ocn(S%CS%Grid%isc+2,j), 0.0, &
          more="column mass: no heat flux below the threshold")
      case default
        do n=1,3
          i = S%CS%Grid%isc + n - 1
          call check_real(error, S%CS%ISS%water_flux(i,j)*fx%US%RZ_T_to_kg_m2s, 0.5*w(n), thr=1e-10, rel=.true., &
                          more="flux factor: the melt is scaled")
        enddo
    end select
    call end_shelf(S)
    call test_fixture_end(fx)
  enddo
end subroutine test_melt_limits

!> Set the velocities and stresses of the ocean under the shelf, which vary from face to face, and the ocean
!! temperature to the freezing point under each cell of the shelf so that there is no melt.  The zonal velocity is
!! 0.1 m s-1 on the east face of the first cell and 0.3 m s-1 on that of the second, and the meridional velocity is
!! 0.2 m s-1 on the north face of the middle row of cells, and these velocities are zero elsewhere.  The stresses
!! are 0.3 and 0.1 Pa on the same zonal faces, and 0.2 Pa on the same meridional faces.
subroutine set_flows(fx, S)
  type(test_fixture_type), intent(in)    :: fx !< The model setup
  type(shelf_setup),       intent(inout) :: S  !< The shelf, its forcing and ocean state
  integer :: i, j, n ! Indices

  call set_ocean(fx, S, 0.5, 34.5, 0.0, 0.0, ocean_mass_kg)
  do j=S%CS%Grid%jsd,S%CS%Grid%jed
    do n=1,3
      i = S%CS%Grid%isc + n - 1
      S%sfc%sst(i,j) = tfreeze_at(S, i, j, 34.5*fx%US%ppt_to_S)
    enddo
  enddo
  if (.not.allocated(S%sfc%taux_shelf)) &
    allocate(S%sfc%taux_shelf(S%CS%Grid%IsdB:S%CS%Grid%IedB,S%CS%Grid%jsd:S%CS%Grid%jed))
  if (.not.allocated(S%sfc%tauy_shelf)) &
    allocate(S%sfc%tauy_shelf(S%CS%Grid%isd:S%CS%Grid%ied,S%CS%Grid%JsdB:S%CS%Grid%JedB))
  S%sfc%taux_shelf(:,:) = 0.0 ; S%sfc%tauy_shelf(:,:) = 0.0
  j = S%CS%Grid%jsc + 1
  S%sfc%u(S%CS%Grid%isc,:) = 0.1 * fx%US%m_s_to_L_T
  S%sfc%u(S%CS%Grid%isc+1,:) = 0.3 * fx%US%m_s_to_L_T
  S%sfc%v(:,j) = 0.2 * fx%US%m_s_to_L_T
  S%sfc%taux_shelf(S%CS%Grid%isc,:) = 0.3 * fx%US%Pa_to_RLZ_T2
  S%sfc%taux_shelf(S%CS%Grid%isc+1,:) = 0.1 * fx%US%Pa_to_RLZ_T2
  S%sfc%tauy_shelf(:,j) = 0.2 * fx%US%Pa_to_RLZ_T2
end subroutine set_flows

!> The friction velocity under the shelf is found from the drag law u* = sqrt(c_d (u^2 + v^2 + u_tide^2)), with the
!! ice-area-weighted mean of the squares of the velocities of the faces of the cell, with the drag coefficient of
!! 0.003, or from the stresses as u* = sqrt(|tau| / rho_0 + c_d u_tide^2), bounded below by USTAR_SHELF_BG and above
!! by USTAR_SHELF_MAX.  The second cell has ice areas of 2 A, 1.5 A for the faces to the west and east, so that the
!! mean of u^2 is (2 0.1^2 + 1.5 0.3^2)/3.5 = 0.044286 m2 s-2, and the faces to the south and north have 2 A and 2 A,
!! so that the mean of v^2 is (0 + 2 0.2^2)/4 = 0.02 m2 s-2.  The default has a bug that weights the north face by the
!! the area of the east face, which makes this 1.5 0.2^2 / 4 = 0.015 m2 s-2, and which is fixed by a parameter.  The
!! first cell has west and east areas of A and 2 A for the zonal velocity (which is (0 + 2 0.1^2)/3 = 0.006667 m2 s-2),
!! and there is no difference between the versions for it.  The stresses are weighted in the same way, so
!! that |tau|^2 = (2 0.3^2 + 1.5 0.1^2)/3.5 + 0.02 = 0.075714 Pa2 for the second cell.  There is no shelf, and no
!! friction velocity, in the last cell.
subroutine test_ustar(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(shelf_setup) :: S ! The shelf, its forcing and ocean state
  real :: u1, u2, v2, tau2, ut ! Squared speeds and stresses [m2 s-2], [Pa2] and the tidal speed [m s-1]
  integer :: i1, i2, j, pass ! Indices

  u1 = 2.0*0.1**2/3.0 ; u2 = (2.0*0.1**2 + 1.5*0.3**2)/3.5
  tau2 = (2.0*0.3**2 + 1.5*0.1**2)/3.5 + 0.02
  do pass=1,5
    ut = 0.0
    select case (pass)
      case (1) ; call setup_shelf(fx, "ishelf_ustar1", [character(len=60) :: 'SHELF_THREE_EQN = False', &
                                  'SHELF_2EQ_GAMMA_T = 1.0E-4'], S)
      case (2) ; call setup_shelf(fx, "ishelf_ustar2", [character(len=60) :: 'SHELF_THREE_EQN = False', &
                                  'SHELF_2EQ_GAMMA_T = 1.0E-4', 'ICE_SHELF_USTAR_FROM_VEL_BUGFIX = True', &
                                  'UTIDE = 0.05'], S)
                 ut = 0.05
      case (3) ; call setup_shelf(fx, "ishelf_ustar3", [character(len=60) :: 'SHELF_THREE_EQN = False', &
                                  'SHELF_2EQ_GAMMA_T = 1.0E-4', 'USTAR_SHELF_FROM_VEL = False', 'UTIDE = 0.05'], S)
                 ut = 0.05
      case (4) ; call setup_shelf(fx, "ishelf_ustar4", [character(len=60) :: 'SHELF_THREE_EQN = False', &
                                  'SHELF_2EQ_GAMMA_T = 1.0E-4', 'USTAR_SHELF_FROM_VEL = False', &
                                  'USTAR_SHELF_MAX = 0.001'], S)
      case default ; call setup_shelf(fx, "ishelf_ustar5", [character(len=60) :: 'SHELF_THREE_EQN = False', &
                                  'SHELF_2EQ_GAMMA_T = 1.0E-4', 'USTAR_SHELF_BG = 0.05'], S)
    end select
    call set_flows(fx, S)
    call calc_flux(fx, S)
    i1 = S%CS%Grid%isc ; i2 = S%CS%Grid%isc + 1 ; j = S%CS%Grid%jsc + 1
    select case (pass)
      case (1)
        v2 = 0.015
        call check_real(error, S%fluxes%ustar_shelf(i1,j)*fx%US%Z_to_m*fx%US%s_to_T, sqrt(0.003*(u1 + 0.02)), &
                        thr=1e-10, rel=.true., more="ustar: first cell, which has no bug in the v weighting")
        call check_real(error, S%fluxes%ustar_shelf(i2,j)*fx%US%Z_to_m*fx%US%s_to_T, sqrt(0.003*(u2 + v2)), &
                        thr=1e-10, rel=.true., more="ustar: second cell with the bug in the weighting of v")
      case (2)
        v2 = 0.02
        call check_real(error, S%fluxes%ustar_shelf(i2,j)*fx%US%Z_to_m*fx%US%s_to_T, &
                        sqrt(0.003*(u2 + v2 + ut**2)), thr=1e-10, rel=.true., &
                        more="ustar: second cell with the weighting of v fixed, plus the tidal speed")
      case (3)
        call check_real(error, S%fluxes%ustar_shelf(i2,j)*fx%US%Z_to_m*fx%US%s_to_T, &
                        sqrt(sqrt(tau2)/rho_ocn + 0.003*ut**2), thr=1e-10, rel=.true., &
                        more="ustar: second cell from the stress, plus the tidal speed")
      case (4)
        call check_real(error, S%fluxes%ustar_shelf(i2,j)*fx%US%Z_to_m*fx%US%s_to_T, 0.001, thr=1e-12, rel=.true., &
                        more="ustar: the friction velocity from the stress is limited by USTAR_SHELF_MAX")
      case default
        call check_real(error, S%fluxes%ustar_shelf(i2,j)*fx%US%Z_to_m*fx%US%s_to_T, 0.05, thr=1e-12, rel=.true., &
                        more="ustar: the friction velocity is at least USTAR_SHELF_BG")
    end select
    call check_real(error, S%fluxes%ustar_shelf(S%CS%Grid%iec,j), 0.0, more="ustar: none in the open water")
    call end_shelf(S)
    call test_fixture_end(fx)
  enddo
end subroutine test_ustar

!> The fluxes that the ocean would get through the shelf cells are replaced by those of the shelf, using the shelf
!! fraction f of the cell: the shortwave, longwave, latent heat and evaporation are multiplied by 1 - f; with melting,
!! the liquid precipitation is f times the melt plus 1 - f times its original value, with freezing it is 1 - f times
!! the original value and the evaporation gets f times the water flux (negative); and the sensible heat is
!! f times the heat flux from the ocean plus 1 - f times the original.  The pressure is f g m_shelf.
subroutine test_add_flux(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(shelf_setup) :: S ! The shelf, its forcing and ocean state
  real :: f, wf, q ! The shelf fraction [nondim], water flux [kg m-2 s-1] and heat flux [W m-2] of a cell
  real :: hn ! The shelf thickness of a cell, zero beyond the shelf [m]
  real :: lp0, ev0, se0, sw0 ! The original precipitation, evaporation [kg m-2 s-1], sensible heat and shortwave [W m-2]
  integer :: i, j, n, pass ! Indices

  lp0 = 5.0e-4 ; ev0 = -1.0e-4 ; se0 = 20.0 ; sw0 = 150.0
  call setup_shelf(fx, "ishelf_add_flux", [character(len=60) :: 'SHELF_THREE_EQN = False', &
                   'SHELF_2EQ_GAMMA_T = 1.0E-4'], S)
  call check(error, associated(S%fluxes%lprec) .and. associated(S%fluxes%evap) .and. associated(S%fluxes%sens) .and. &
             associated(S%fluxes%sw), more="add flux: the fluxes have the fields that the shelf modifies")
  j = S%CS%Grid%jsc + 1
  do pass=1,2
    call set_ocean(fx, S, merge(0.5, -2.5, pass == 1), 34.5, 0.1, 0.0, ocean_mass_kg)
    S%fluxes%lprec(:,:) = lp0 * fx%US%kg_m2s_to_RZ_T
    S%fluxes%evap(:,:) = ev0 * fx%US%kg_m2s_to_RZ_T
    S%fluxes%sens(:,:) = se0 * fx%US%W_m2_to_QRZ_T
    S%fluxes%sw(:,:) = sw0 * fx%US%W_m2_to_QRZ_T
    call calc_flux(fx, S)
    do n=1,4
      i = S%CS%Grid%isc + n - 1
      f = 0.0 ; hn = 0.0 ! The cell fraction and shelf thickness, which are zero beyond the shelf
      if (n <= 3) then ; f = f_cell(n) ; hn = h_cell(n) ; endif
      wf = S%CS%ISS%water_flux(i,j) * fx%US%RZ_T_to_kg_m2s
      q = S%CS%ISS%tflux_ocn(i,j) * fx%US%QRZ_T_to_W_m2
      call check_real(error, S%fluxes%sw(i,j)*fx%US%QRZ_T_to_W_m2, (1.0 - f)*sw0, thr=1e-12, rel=.true., &
                      more="add flux: the shortwave is reduced by the shelf fraction")
      call check_real(error, S%fluxes%sens(i,j)*fx%US%QRZ_T_to_W_m2, f*q + (1.0 - f)*se0, thr=1e-10, rel=.true., &
                      more="add flux: the sensible heat is a mix of that of the shelf and of the ocean")
      call check_real(error, S%fluxes%p_surf(i,j)*fx%US%RL2_T2_to_Pa, &
                      f * g_earth * rho_ice * hn, thr=1e-10, rel=.true., &
                      more="add flux: the pressure is f g m")
      if (pass == 1) then
        if (n <= 3) call check(error, wf > 0.0, more="add flux: melting")
        call check_real(error, S%fluxes%lprec(i,j)*fx%US%RZ_T_to_kg_m2s, f*wf + (1.0 - f)*lp0, thr=1e-10, rel=.true., &
                        more="add flux: with melt, the precipitation has the melt water")
        call check_real(error, S%fluxes%evap(i,j)*fx%US%RZ_T_to_kg_m2s, (1.0 - f)*ev0, thr=1e-12, rel=.true., &
                        more="add flux: with melt, evaporation is reduced by the shelf fraction")
      else
        call check_real(error, S%fluxes%lprec(i,j)*fx%US%RZ_T_to_kg_m2s, (1.0 - f)*lp0, thr=1e-12, rel=.true., &
                        more="add flux: with freezing, the precipitation is reduced by the shelf fraction")
        call check_real(error, S%fluxes%evap(i,j)*fx%US%RZ_T_to_kg_m2s, (1.0 - f)*ev0 + f*wf, thr=1e-10, rel=.true., &
                        more="add flux: with freezing, the water taken from the ocean is an evaporation")
        if (n <= 3) call check(error, wf < 0.0, more="add flux: freezing")
      endif
    enddo
  enddo
  call end_shelf(S)
  call test_fixture_end(fx)
end subroutine test_add_flux

!> A melt rate w thins the shelf by w dt / rho_ice, so that the mass per unit area changes by -w dt.  With a time
!! step of 1 hour and an ice density of 900 kg m-3, melt rates of 0.25 kg m-2 s-1 take 1 m off the first cell
!! (299 m, mass 269100 kg m-2) and -0.25 puts 1 m onto the third (201 m).  A melt of 100 kg m-2 s-1 is 400 m, more
!! than the
!! 200 m of the second cell, so that it vanishes with its area and mask and no mass is left.  The fluxes that are
!! left from the previous step are zeroed in the cells with ice.  Then shelf_calc_flux with the movement of the shelf
!! overridden thins the shelf by the melt that it finds, which is passed out of it in the fluxes.
subroutine test_thinning(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(shelf_setup) :: S ! The shelf, its forcing and ocean state
  real :: h0(3) ! The shelf thickness before the melt step [m]
  integer :: i, j, n ! Indices

  call setup_shelf(fx, "ishelf_thinning", [character(len=60) :: 'SHELF_THREE_EQN = False', &
                   'SHELF_2EQ_GAMMA_T = 1.0E-4'], S)
  j = S%CS%Grid%jsc + 1
  S%CS%ISS%water_flux(:,:) = 0.0
  S%CS%ISS%water_flux(S%CS%Grid%isc,:) = 0.25 * fx%US%kg_m2s_to_RZ_T
  S%CS%ISS%water_flux(S%CS%Grid%isc+1,:) = 100.0 * fx%US%kg_m2s_to_RZ_T
  S%CS%ISS%water_flux(S%CS%Grid%isc+2,:) = -0.25 * fx%US%kg_m2s_to_RZ_T
  S%fluxes%lprec(:,:) = 7.0 ; S%fluxes%sens(:,:) = 7.0 ; S%fluxes%frac_shelf_h(:,:) = 7.0
  call change_thickness_using_melt(S%CS%ISS, S%CS%Grid, fx%US, dt_s*fx%US%s_to_T, S%fluxes, S%CS%density_ice, &
                                   debug=.true.)
  i = S%CS%Grid%isc
  call check_real(error, S%CS%ISS%h_shelf(i,j)*fx%US%Z_to_m, 299.0, thr=1e-12, rel=.true., more="thinning: melt of 1 m")
  call check_real(error, S%CS%ISS%mass_shelf(i,j)*fx%US%RZ_to_kg_m2, 299.0*rho_ice, thr=1e-12, rel=.true., &
                  more="thinning: the mass changes by the melt times the time step")
  call check_real(error, S%CS%ISS%hmask(i,j), 1.0, more="thinning: the mask is unchanged where ice remains")
  call check_real(error, S%CS%ISS%h_shelf(i+1,j), 0.0, more="thinning: ice that melts away leaves no thickness")
  call check_real(error, S%CS%ISS%mass_shelf(i+1,j), 0.0, more="thinning: ice that melts away leaves no mass")
  call check_real(error, S%CS%ISS%hmask(i+1,j), 0.0, more="thinning: ice that melts away leaves no mask")
  call check_real(error, S%CS%ISS%area_shelf_h(i+1,j), 0.0, more="thinning: ice that melts away leaves no area")
  call check_real(error, S%CS%ISS%h_shelf(i+2,j)*fx%US%Z_to_m, 201.0, thr=1e-12, rel=.true., &
                  more="thinning: freezing adds 1 m")
  call check_real(error, S%CS%ISS%hmask(i+2,j), 2.0, more="thinning: the mask of the partly covered cell is unchanged")
  call check_real(error, S%fluxes%lprec(i,j), 0.0, more="thinning: the precipitation of an ice-covered cell is zeroed")
  call check_real(error, S%fluxes%sens(i+2,j), 0.0, more="thinning: the heat flux of an ice-covered cell is zeroed")
  call check_real(error, S%fluxes%frac_shelf_h(i,j), 0.0, more="thinning: the shelf fraction of a cell is zeroed")
  call check_real(error, S%fluxes%lprec(i+3,j), 7.0, more="thinning: fluxes of cells with no ice are left alone")

  ! The melt that shelf_calc_flux finds thins the shelf in the same way, with a shelf that moves as the code says
  call setup_shelf_state_again(S, fx)
  S%CS%override_shelf_movement = .true.
  call set_ocean(fx, S, 0.5, 34.5, 0.1, 0.0, ocean_mass_kg)
  do n=1,3 ; h0(n) = S%CS%ISS%h_shelf(S%CS%Grid%isc+n-1,j)*fx%US%Z_to_m ; enddo
  call calc_flux(fx, S)
  do n=1,3
    i = S%CS%Grid%isc + n - 1
    call check(error, S%fluxes%iceshelf_melt(i,j) > 0.0, more="thinning: the shelf melts")
    call check_real(error, S%CS%ISS%h_shelf(i,j)*fx%US%Z_to_m, &
                    h0(n) - S%fluxes%iceshelf_melt(i,j)*fx%US%RZ_T_to_kg_m2s*dt_s/rho_ice, thr=1e-10, rel=.true., &
                    more="thinning: the shelf is thinned by the melt rate times the time step over its density")
    call check_real(error, S%CS%ISS%mass_shelf(i,j)*fx%US%RZ_to_kg_m2, rho_ice*S%CS%ISS%h_shelf(i,j)*fx%US%Z_to_m, &
                    thr=1e-12, rel=.true., more="thinning: the mass is the thickness times the density")
    call check_real(error, S%fluxes%frac_shelf_h(i,j), f_cell(n), thr=1e-12, &
                    more="thinning: the shelf fraction of the fluxes is set from the area when the shelf moves")
  enddo
  call end_shelf(S)
  call test_fixture_end(fx)
end subroutine test_thinning

!> Put the shelf thickness, mass, masks and fluxes' shelf fraction back to those of the file, after a test has
!! changed them.
subroutine setup_shelf_state_again(S, fx)
  type(shelf_setup),       intent(inout) :: S  !< The shelf, its forcing and ocean state
  type(test_fixture_type), intent(in)    :: fx !< The model setup
  integer :: i, n ! Indices

  S%CS%ISS%h_shelf(:,:) = 0.0 ; S%CS%ISS%area_shelf_h(:,:) = 0.0 ; S%CS%ISS%hmask(:,:) = 0.0
  S%CS%ISS%mass_shelf(:,:) = 0.0
  do n=1,3
    i = S%CS%Grid%isc + n - 1
    S%CS%ISS%h_shelf(i,:) = h_cell(n) * fx%US%m_to_Z
    S%CS%ISS%area_shelf_h(i,:) = f_cell(n) * S%CS%Grid%areaT(i,:)
    S%CS%ISS%hmask(i,:) = merge(1.0, 2.0, n < 3)
    S%fluxes%frac_shelf_h(i,:) = f_cell(n)
    S%CS%ISS%mass_shelf(i,:) = rho_ice * h_cell(n) * fx%US%kg_m3_to_R * fx%US%m_to_Z
  enddo
end subroutine setup_shelf_state_again

!> Frazil formed by the ocean under the shelf is given to the shelf and refreezes onto its base.  The ocean keeps
!! the fraction 1 - f of what it formed (f being the shelf fraction of the cell) and the shelf gets all of it where
!! there is shelf.  With the bug that is the default, the shelf then removes the water flux frazil / (dt L_f) in the
!! cells with ice, and forgets any frazil that it did not use.  Without it, frazil is added to what is left over, and
!! at most the fraction 0.5 of the ocean column mass above the threshold (500 - 499 m times 1035 kg m-3) is
!! refrozen in a step, i.e. a flux of 0.5 (1035 kg m-2) / 3600 s = 0.14375 kg m-2 s-1, with the rest kept.
subroutine test_frazil(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(shelf_setup) :: S ! The shelf, its forcing and ocean state
  real :: fz, avail ! The frazil [J m-2] and the most frazil that can be refrozen in a step [J m-2]
  real :: fn, fzn ! The shelf fraction [nondim] and the frazil given to the shelf [J m-2] of a cell
  integer :: i, j, n, pass ! Indices

  fz = 1.0e5
  do pass=1,2
    if (pass == 1) then
      call setup_shelf(fx, "ishelf_frazil1", [character(len=60) :: 'SHELF_THREE_EQN = False', &
                       'SHELF_2EQ_GAMMA_T = 1.0E-4'], S)
    else
      call setup_shelf(fx, "ishelf_frazil2", [character(len=60) :: 'SHELF_THREE_EQN = False', &
                       'SHELF_2EQ_GAMMA_T = 1.0E-4', 'ICE_SHELF_FRAZIL_REFREEZE_BUG = False', &
                       'COL_THICK_MELT_THRESHOLD = 499.0'], S)
      fz = 1.0e8
    endif
    j = S%CS%Grid%jsc + 1
    call set_flows(fx, S)
    S%sfc%frazil(:,:) = fz * fx%US%J_kg_to_Q * fx%US%kg_m3_to_R * fx%US%m_to_Z
    call adjust_ice_sheet_frazil(S%sfc, S%fluxes, S%CS)
    do n=1,4
      i = S%CS%Grid%isc + n - 1
      fn = 0.0 ; fzn = 0.0 ! The shelf fraction and the frazil given to the shelf, which are zero beyond the shelf
      if (n <= 3) then ; fn = f_cell(n) ; fzn = fz ; endif
      call check_real(error, S%CS%ISS%frazil(i,j)*fx%US%Q_to_J_kg*fx%US%RZ_to_kg_m2, fzn, &
                      thr=1e-12, rel=.true., more="frazil: the shelf is given the frazil of the cells with ice")
      call check_real(error, S%sfc%frazil(i,j)*fx%US%Q_to_J_kg*fx%US%RZ_to_kg_m2, &
                      fz*(1.0 - fn), thr=1e-12, rel=.true., &
                      more="frazil: the ocean keeps the fraction of the frazil outside of the shelf")
    enddo
    if (pass == 2) then
      S%sfc%frazil(:,:) = fz * fx%US%J_kg_to_Q * fx%US%kg_m3_to_R * fx%US%m_to_Z
      call adjust_ice_sheet_frazil(S%sfc, S%fluxes, S%CS)
      call check_real(error, S%CS%ISS%frazil(S%CS%Grid%isc,j)*fx%US%Q_to_J_kg*fx%US%RZ_to_kg_m2, 2.0*fz, thr=1e-12, &
                      rel=.true., more="frazil: without the bug, new frazil is added to the old")
    endif
    call set_ocean(fx, S, 0.5, 34.5, 0.1, 0.0, ocean_mass_kg)
    do n=1,3
      i = S%CS%Grid%isc + n - 1
      S%sfc%sst(i,:) = tfreeze_at(S, i, j, 34.5*fx%US%ppt_to_S)
    enddo
    if (pass == 1) then
      call calc_flux(fx, S)
      do n=1,3
        i = S%CS%Grid%isc + n - 1
        call check_real(error, S%CS%ISS%water_flux(i,j)*fx%US%RZ_T_to_kg_m2s, -fz/(dt_s*Lf), thr=1e-9, rel=.true., &
                        more="frazil: the refreezing is the frazil over L_f and the time step")
        call check_real(error, S%CS%ISS%frazil(i,j), 0.0, more="frazil: with the bug, the frazil is all used")
      enddo
    else
      avail = 0.5 * Lf * (ocean_mass_kg - 1035.0*499.0)
      call calc_flux(fx, S)
      do n=1,3
        i = S%CS%Grid%isc + n - 1
        call check_real(error, S%CS%ISS%water_flux(i,j)*fx%US%RZ_T_to_kg_m2s, -avail/(dt_s*Lf), thr=1e-9, rel=.true., &
                        more="frazil: the refreezing is limited by the mass of the ocean column")
        call check_real(error, S%CS%ISS%frazil(i,j)*fx%US%Q_to_J_kg*fx%US%RZ_to_kg_m2, 2.0*fz - avail, thr=1e-9, &
                        rel=.true., more="frazil: the frazil that is not used is kept")
      enddo
      call calc_flux(fx, S)
      do n=1,3
        i = S%CS%Grid%isc + n - 1
        call check_real(error, S%CS%ISS%water_flux(i,j)*fx%US%RZ_T_to_kg_m2s, -(2.0*fz - avail)/(dt_s*Lf), thr=1e-9, &
                        rel=.true., more="frazil: the frazil that was kept is refrozen in the next step")
        call check_real(error, S%CS%ISS%frazil(i,j), 0.0, more="frazil: all of the frazil is used up")
      enddo
    endif
    call end_shelf(S)
    call test_fixture_end(fx)
  enddo
end subroutine test_frazil

!> When the sea level is held constant the fresh water that the shelf melts into the ocean is removed as a flux
!! through the open part of the ocean.  The balancing flux is the total melt rate of the shelf over the area that
!! balances it, which is the area of open water, which is 0.5 of the third cell and the whole fourth cell in each of
!! the three rows (4.5 A in all, for the cell area A), while the shelf has 2.5 A in each.  The flux of each cell of the
!! shelf is the water flux of its melt, so that the balancing flux is
!! 3 A (w_1 + w_2 + 0.5 w_3) / (4.5 A) = (w_1 + w_2 + 0.5 w_3) / 1.5.  The flux is applied as a negative virtual
!! precipitation, with the heat and
!! salt that it carries at the temperature and salinity (-1.9 degC, 33.8 ppt) of the surface restoring region, for
!! the cells that have open water.
subroutine test_constant_sea_level(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(shelf_setup) :: S ! The shelf, its forcing and ocean state
  real :: w(3) ! The melt rates of the first three cells [kg m-2 s-1]
  real :: bal ! The balancing flux [kg m-2 s-1]
  integer :: i, j, n ! Indices

  call setup_shelf(fx, "ishelf_sea_level", [character(len=60) :: 'SHELF_THREE_EQN = False', &
                   'SHELF_2EQ_GAMMA_T = 1.0E-4', 'CONST_SEA_LEVEL = True'], S)
  call set_ocean(fx, S, 0.5, 34.5, 0.1, 0.0, ocean_mass_kg)
  j = S%CS%Grid%jsc + 1
  do n=1,3
    w(n) = melt_2eq(S, fx%US, S%CS%Grid%isc + n - 1, j, 0.5, 34.5, 1.0e-4)
  enddo
  bal = (w(1) + w(2) + 0.5*w(3)) / 1.5
  call calc_flux(fx, S)
  do n=3,4
    i = S%CS%Grid%isc + n - 1
    call check_real(error, S%fluxes%vprec(i,j)*fx%US%RZ_T_to_kg_m2s, -bal, thr=1e-9, rel=.true., &
                    more="sea level: the balancing flux removes the mass of the melt over the open water")
    call check_real(error, S%fluxes%sens(i,j)*fx%US%QRZ_T_to_W_m2, (-bal)*Cp_ocn*(-1.9), &
                    thr=1e-9, rel=.true., &
                      more="sea level: the balancing flux carries heat at the restoring temperature")
    call check_real(error, S%fluxes%salt_flux(i,j)*fx%US%RZ_T_to_kg_m2s, (-bal)*33.8e-3, thr=1e-9, rel=.true., &
                    more="sea level: the balancing flux carries salt at the restoring salinity")
  enddo
  call check_real(error, S%fluxes%vprec(S%CS%Grid%isc,j), 0.0, more="sea level: no balancing flux under the full shelf")
  call end_shelf(S)
  call test_fixture_end(fx)
end subroutine test_constant_sea_level

!> The diagnostics that the driver requests are registered when the shelf is initialized.  The values that are posted
!! are not read back, but the melt that is handed to the fluxes is that of the shelf, and with an ocean that is above
!! the freezing point it is a melt.
subroutine test_diagnostics(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(shelf_setup) :: S ! The shelf, its forcing and ocean state

  call setup_shelf(fx, "ishelf_diags", [character(len=60) :: 'SHELF_THREE_EQN = True', 'SHELF_3EQ_GAMMA = False'], S, &
                   with_mask=.true.)
  call check(error, S%CS%id_area_shelf_h > 0, more="diagnostics: area_shelf_h is registered")
  call check(error, S%CS%id_shelf_mass > 0, more="diagnostics: shelf_mass is registered")
  call check(error, S%CS%id_h_shelf > 0, more="diagnostics: h_shelf is registered")
  call check(error, S%CS%id_dhdt_shelf > 0, more="diagnostics: dhdt_shelf is registered")
  call check(error, S%CS%id_mass_flux > 0, more="diagnostics: mass_flux is registered")
  call check(error, S%CS%id_melt > 0, more="diagnostics: melt is registered")
  call check(error, S%CS%id_thermal_driving > 0, more="diagnostics: thermal_driving is registered")
  call check(error, S%CS%id_haline_driving > 0, more="diagnostics: haline_driving is registered")
  call check(error, S%CS%id_Sbdry > 0, more="diagnostics: sbdry is registered")
  call check(error, S%CS%id_u_ml > 0, more="diagnostics: u_ml is registered")
  call check(error, S%CS%id_v_ml > 0, more="diagnostics: v_ml is registered")
  call check(error, S%CS%id_exch_vel_s > 0, more="diagnostics: exch_vel_s is registered")
  call check(error, S%CS%id_exch_vel_t > 0, more="diagnostics: exch_vel_t is registered")
  call check(error, S%CS%id_tfreeze > 0, more="diagnostics: tfreeze is registered")
  call check(error, S%CS%id_tfl_shelf > 0, more="diagnostics: tflux_shelf is registered")
  call check(error, S%CS%id_ustar_shelf > 0, more="diagnostics: ustar_shelf is registered")
  call check(error, S%CS%id_frazil > 0, more="diagnostics: frazil is registered")
  call set_ocean(fx, S, 0.5, 34.5, 0.1, 0.0, ocean_mass_kg)
  call calc_flux(fx, S)
  call check_real(error, S%fluxes%iceshelf_melt(S%CS%Grid%isc,S%CS%Grid%jsc+1)*fx%US%RZ_T_to_kg_m2s, &
                  S%CS%ISS%water_flux(S%CS%Grid%isc,S%CS%Grid%jsc+1)*fx%US%RZ_T_to_kg_m2s, thr=1e-12, rel=.true., &
                  more="diagnostics: the melt that is passed out in the fluxes is the melt of the shelf")
  call check(error, S%CS%ISS%water_flux(S%CS%Grid%isc,S%CS%Grid%jsc+1) > 0.0, .true., &
             more="diagnostics: a warm ocean melts the shelf")
  call end_shelf(S)
  call test_fixture_end(fx)
end subroutine test_diagnostics

!> The surface mass flux changes the thickness of the cells that have ice (full or partly covered ones) by
!! the flux times the time step over the density of the ice, and the mass follows the thickness.  A flux of
!! +1e-3 kg m-2 s-1 over 1e5 s adds 100 kg m-2, 100/900 m; a flux that removes more than the thickness
!! (-2 kg m-2 s-1 over 1e5 s removes 2.2e5 kg m-2, more than the 200 m of 900 kg m-3 that the cell has) leaves the
!! cell with no ice, thickness, area, or mask, while the flux over cells with no ice is ignored.  The surface mass
!! balance is set from a constant, or read from a file, and is not changed by the update for a field that does
!! not vary with time.
subroutine test_precip_smb(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(shelf_setup) :: S ! The shelf, its forcing and ocean state
  type(forcing) :: fl ! The forcing with the surface mass flux
  type(time_type) :: Time0 ! The model time [s]
  real, allocatable :: smb(:,:), data(:,:,:) ! The surface mass balance [R Z T-1 ~> kg m-2 s-1] and the file
  real :: h0(3) ! The thicknesses before [m]
  integer :: i, j, n, pass

  call setup_shelf(fx, "ishelf_precip", [character(len=60) :: 'SHELF_THREE_EQN = False', &
                   'SHELF_2EQ_GAMMA_T = 1.0E-4'], S)
  j = S%CS%Grid%jsc + 1
  i = S%CS%Grid%isc
  allocate(fl%shelf_sfc_mass_flux(S%CS%Grid%isd:S%CS%Grid%ied,S%CS%Grid%jsd:S%CS%Grid%jed), source=0.0)
  fl%shelf_sfc_mass_flux(i,:) = 1.0e-3 * fx%US%kg_m2s_to_RZ_T
  fl%shelf_sfc_mass_flux(i+1,:) = -2.0 * fx%US%kg_m2s_to_RZ_T
  fl%shelf_sfc_mass_flux(i+2,:) = -1.0e-3 * fx%US%kg_m2s_to_RZ_T
  fl%shelf_sfc_mass_flux(i+3,:) = 5.0 * fx%US%kg_m2s_to_RZ_T
  Time0 = set_time(0)
  do n=1,3 ; h0(n) = S%CS%ISS%h_shelf(i+n-1,j)*fx%US%Z_to_m ; enddo
  call change_thickness_using_precip(S%CS, S%CS%ISS, S%CS%Grid, fx%US, fl, 1.0e5*fx%US%s_to_T, Time0)
  call check_real(error, S%CS%ISS%h_shelf(i,j)*fx%US%Z_to_m, h0(1) + 1.0e-3*1.0e5/rho_ice, thr=1e-12, rel=.true., &
                  more="surface mass flux: accumulation adds flux times time over density to the thickness")
  call check_real(error, S%CS%ISS%mass_shelf(i,j)*fx%US%RZ_to_kg_m2, rho_ice*S%CS%ISS%h_shelf(i,j)*fx%US%Z_to_m, &
                  thr=1e-12, rel=.true., more="surface mass flux: the mass is the thickness times the density")
  call check_real(error, S%CS%ISS%hmask(i,j), 1.0, more="surface mass flux: the mask is kept where ice remains")
  call check_real(error, S%CS%ISS%h_shelf(i+1,j), 0.0, &
                  more="surface mass flux: ablation of all the ice leaves no thickness")
  call check_real(error, S%CS%ISS%hmask(i+1,j), 0.0, more="surface mass flux: ablation of all the ice leaves no mask")
  call check_real(error, S%CS%ISS%area_shelf_h(i+1,j), 0.0, &
                  more="surface mass flux: ablation of all the ice leaves no area")
  call check_real(error, S%CS%ISS%mass_shelf(i+1,j), 0.0, &
                  more="surface mass flux: ablation of all the ice leaves no mass")
  call check_real(error, S%CS%ISS%h_shelf(i+2,j)*fx%US%Z_to_m, h0(3) - 1.0e-3*1.0e5/rho_ice, thr=1e-12, rel=.true., &
                  more="surface mass flux: ablation thins a partly covered cell")
  call check_real(error, S%CS%ISS%hmask(i+2,j), 2.0, &
                  more="surface mass flux: the mask of a partly covered cell is kept")
  call check_real(error, S%CS%ISS%h_shelf(i+3,j), 0.0, more="surface mass flux: no ice appears where there is none")
  deallocate(fl%shelf_sfc_mass_flux)
  call end_shelf(S)
  call test_fixture_end(fx)

  ! The constant and the file for the surface mass balance
  do pass=1,2
    if (pass == 1) then
      call setup_shelf(fx, "ishelf_smb", [character(len=60) :: 'SHELF_THREE_EQN = False', &
                       'SHELF_2EQ_GAMMA_T = 1.0E-4', 'ICE_SMB_CONFIG = "CONSTANT"', 'SMB = 2.5e-6'], S)
    else
      call setup_shelf(fx, "ishelf_smb", [character(len=60) :: 'SHELF_THREE_EQN = False', &
                       'SHELF_2EQ_GAMMA_T = 1.0E-4', 'ICE_SMB_CONFIG = "FILE"', &
                       'ICE_SMB_FILE = "ishelf_smb_in.nc"', 'ICE_SMB_VARNAME = "SMB"'], S)
      allocate(data(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,1), source=0.0)
      do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied ; data(i,j,1) = 1.0e-6*real(i - fx%G%isc + 1) ; enddo ; enddo
      call write_T_file(fx, "ishelf_smb_in.nc", ["SMB"], data)
      deallocate(data)
    endif
    allocate(smb(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=-1.0)
    call initialize_ice_SMB(S%CS, smb, fx%G, fx%US, fx%PF)
    do i=fx%G%isc,fx%G%iec
      call check_real(error, smb(i,fx%G%jsc+1)*fx%US%RZ_T_to_kg_m2s, &
                      merge(2.5e-6, 1.0e-6*real(i - fx%G%isc + 1), pass == 1), &
                      thr=1e-9, rel=.true., more="surface mass balance: the constant or the field of the file")
    enddo
    call update_ice_SMB(S%CS, fx%G, smb, Time0)
    call check_real(error, smb(fx%G%isc+1,fx%G%jsc+1)*fx%US%RZ_T_to_kg_m2s, merge(2.5e-6, 2.0e-6, pass == 1), &
                    thr=1e-9, rel=.true., more="surface mass balance: a field with no time axis is not updated")
    deallocate(smb)
    call end_shelf(S)
    if (pass == 2) call remove_file("ishelf_smb_in.nc")
    call test_fixture_end(fx)
  enddo
end subroutine test_precip_smb

!> A step of the shelf on its own, with the movement of the ice turned off, changes the thickness of the cells only by
!! the surface mass flux: +1e-3 kg m-2 s-1 over the 3600 s is 0.004 m of ice of 900 kg m-3, -2 kg m-2 s-1 takes off 8 m
!! and -0.5 kg m-2 s-1 takes off 2 m of the partly covered cell.  The area is not changed, the mass is the thickness
!! times the density, the rate of change of the thickness that is kept is the change over the interval and the
!! number of steps is increased by that of the internal steps, 1 for the short interval.  With the ice allowed to move,
!! and the west edge of the shelf held, the volume of ice is conserved by the advection.  The energy file is written.
subroutine test_solo_step(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(shelf_setup) :: S ! The shelf, its forcing and ocean state
  type(forcing) :: fl ! The forcing with the surface mass flux
  type(time_type) :: Time ! The model time [s]
  real :: h0(3), vol0, vol1 ! The thicknesses [m] and the volumes [m3] before and after
  integer :: i, j, n, nsteps, pass, ii, jj

  do pass=1,2
    call setup_shelf(fx, "ishelf_solo", [character(len=60) :: 'SHELF_THREE_EQN = False', &
                     'SHELF_2EQ_GAMMA_T = 1.0E-4', 'DYNAMIC_SHELF_MASS = True', 'ICE_VELOCITY_TIMESTEP = 1.0e9', &
                     'BASAL_FRICTION_EXP = 1.0', 'ICE_BASAL_FRICTION_CONFIG = "CONSTANT"', &
                     'BASAL_FRICTION_COEFF = 2.0e8', &
                     'ICE_VELOCITY_FILE = "ishelf_solo_vel.nc"', 'BED_TOPO_FILE = "ishelf_solo_bed.nc"', &
                     'ICE_SHELF_BC_FILE = "ishelf_solo_bc.nc"', &
                     'ICE_A_GLEN_CONFIG = "CONSTANT"', 'A_GLEN = 2.261e-25', &
                     'ICE_SHELF_ENERGYFILE = "ishelf_solo.stats"', &
                     'ADVECT_SHELF = '//merge('True ', 'False', pass == 2)], &
                     S, with_mask=.true., dyn_files=.true.)
    i = S%CS%Grid%isc ; j = S%CS%Grid%jsc + 1
    allocate(fl%shelf_sfc_mass_flux(S%CS%Grid%isd:S%CS%Grid%ied,S%CS%Grid%jsd:S%CS%Grid%jed), source=0.0)
    if (pass == 1) then
      fl%shelf_sfc_mass_flux(i,:) = 1.0e-3 * fx%US%kg_m2s_to_RZ_T
      fl%shelf_sfc_mass_flux(i+1,:) = -2.0 * fx%US%kg_m2s_to_RZ_T
      fl%shelf_sfc_mass_flux(i+2,:) = -0.5 * fx%US%kg_m2s_to_RZ_T
    endif
    do n=1,3 ; h0(n) = S%CS%ISS%h_shelf(i+n-1,j)*fx%US%Z_to_m ; enddo
    vol0 = 0.0
    do jj=S%CS%Grid%jsc,S%CS%Grid%jec ; do ii=S%CS%Grid%isc,S%CS%Grid%iec
      vol0 = vol0 + S%CS%ISS%h_shelf(ii,jj)*S%CS%ISS%area_shelf_h(ii,jj)*fx%US%Z_to_m*fx%US%L_to_m**2
    enddo ; enddo
    Time = set_time(0) ; nsteps = 0
    call solo_step_ice_shelf(S%CS, set_time(3600), nsteps, Time, fluxes_in=fl)
    vol1 = 0.0
    do jj=S%CS%Grid%jsc,S%CS%Grid%jec ; do ii=S%CS%Grid%isc,S%CS%Grid%iec
      vol1 = vol1 + S%CS%ISS%h_shelf(ii,jj)*S%CS%ISS%area_shelf_h(ii,jj)*fx%US%Z_to_m*fx%US%L_to_m**2
    enddo ; enddo
    call check(error, nsteps >= 1, .true., more="solo step: the number of steps is increased")
    if (pass == 1) then
      call check_real(error, S%CS%ISS%h_shelf(i,j)*fx%US%Z_to_m, h0(1) + 1.0e-3*3600.0/rho_ice, thr=1e-12, rel=.true., &
                      more="solo step: accumulation thickens the ice")
      call check_real(error, S%CS%ISS%h_shelf(i+1,j)*fx%US%Z_to_m, h0(2) - 2.0*3600.0/rho_ice, thr=1e-12, rel=.true., &
                      more="solo step: ablation thins the ice")
      call check_real(error, S%CS%ISS%h_shelf(i+2,j)*fx%US%Z_to_m, h0(3) - 0.5*3600.0/rho_ice, thr=1e-12, rel=.true., &
                      more="solo step: ablation thins the partly covered cell")
      call check_real(error, S%CS%ISS%dhdt_shelf(i+1,j)*fx%US%Z_to_m*fx%US%s_to_T, -2.0/rho_ice, thr=1e-9, rel=.true., &
                      more="solo step: the rate of change of the thickness is the change over the interval")
      call check_real(error, S%CS%ISS%mass_shelf(i+1,j)*fx%US%RZ_to_kg_m2, &
                      rho_ice*S%CS%ISS%h_shelf(i+1,j)*fx%US%Z_to_m, thr=1e-12, rel=.true., &
                      more="solo step: the mass is the thickness times the density")
      call check_real(error, S%CS%ISS%area_shelf_h(i+2,j)/S%CS%Grid%areaT(i+2,j), 0.5, thr=1e-12, &
                      more="solo step: the area of the partly covered cell is not changed")
    else
      call check_real(error, vol1, vol0, thr=1e-9*vol0, more="solo step: the advection conserves the volume of ice")
    endif
    deallocate(fl%shelf_sfc_mass_flux)
    call end_shelf(S)
    call remove_files([character(len=40) :: "ishelf_solo.stats", "ishelf_solo_vel.nc", "ishelf_solo_bed.nc", &
                       "ishelf_solo_bc.nc"])
    call test_fixture_end(fx)
  enddo
end subroutine test_solo_step

!> Collect the test of the scalar diagnostics of the ice sheet, which has to run in a program of its own with the
!! diagnostics requested, as the diagnostics manager is closed to write the file that is read.
subroutine collect_scalar_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("scalar diagnostics of the ice sheet", test_scalar_diags) ]
end subroutine collect_scalar_tests

!> The scalars that the step of the shelf on its own posts, that are integrals over the ice (the areas of the cells
!! that are covered, that are 7.5e10 m2 for the cells with 1, 1 and 1/2 of 1e10 m2 in 3 rows) of the change in
!! thickness over the step.  The ice of the first 3 cells of the file has the surface mass flux of +1e-3, -2 and
!! -0.5 kg m-2 s-1 for the step of 3600 s with the movement of the ice turned off, which changes the thicknesses by
!! 0.004, -8 and -2 m, so that the integral of the surface balance is 3e10 (0.004 - 8 - 2 / 2) m3, and its rate is
!! that over 3600 s.  The ice is floating over a bed of 1000 m depth, so that the integrals for the grounded ice are
!! zero and those for the floating ice are the whole, the volume above floatation is zero, the area is the sum of
!! the areas of the covered cells, and there is no basal balance.  The sum of those for the southern and the northern
!! hemispheres is the integral for all of the ice, where the cells that have their center at latitudes of 0 or
!! below are in the southern one.  The fields posted are the thickness, the rate of change of the thickness, the mask,
!! the area, and the surface mass flux.
subroutine test_scalar_diags(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(shelf_setup) :: S ! The shelf, its forcing and ocean state
  type(forcing) :: fl ! The forcing with the surface mass flux
  type(time_type) :: Time ! The model time [s]
  character(len=24) :: sfx(3) ! The suffixes of the diagnostic names of all, southern and northern ice
  real :: dh(3), area(3) ! The changes in thickness [m] and the area of a cell covered by ice [m2]
  real :: tot(3), a_tot(3) ! The integrals of the surface balance [m3] and of the area [m2] of all, southern and
                           ! northern ice
  integer :: i, j, n, nsteps, k, ncid, ierr
  real, allocatable :: vals(:)
  real :: a_all, a_s, a_n ! The integrals of the surface balance of all, southern and northern ice [m3]
  integer :: nv

  call setup_shelf(fx, "ishelf_scalar", [character(len=60) :: 'SHELF_THREE_EQN = False', &
                   'SHELF_2EQ_GAMMA_T = 1.0E-4', 'DYNAMIC_SHELF_MASS = True', 'ICE_VELOCITY_TIMESTEP = 1.0e9', &
                   'BASAL_FRICTION_EXP = 1.0', 'ICE_BASAL_FRICTION_CONFIG = "CONSTANT"', &
                   'BASAL_FRICTION_COEFF = 2.0e8', 'ICE_VELOCITY_FILE = "ishelf_scalar_vel.nc"', &
                   'BED_TOPO_FILE = "ishelf_scalar_bed.nc"', 'ICE_SHELF_BC_FILE = "ishelf_scalar_bc.nc"', &
                   'ICE_SHELF_ENERGYFILE = "ishelf_scalar.stats"', 'ADVECT_SHELF = False', &
                   'ICE_A_GLEN_CONFIG = "CONSTANT"', 'A_GLEN = 2.261e-25'], S, with_mask=.true., dyn_files=.true.)
  i = S%CS%Grid%isc
  allocate(fl%shelf_sfc_mass_flux(S%CS%Grid%isd:S%CS%Grid%ied,S%CS%Grid%jsd:S%CS%Grid%jed), source=0.0)
  fl%shelf_sfc_mass_flux(i,:) = 1.0e-3 * fx%US%kg_m2s_to_RZ_T
  fl%shelf_sfc_mass_flux(i+1,:) = -2.0 * fx%US%kg_m2s_to_RZ_T
  fl%shelf_sfc_mass_flux(i+2,:) = -0.5 * fx%US%kg_m2s_to_RZ_T
  dh = [1.0e-3*3600.0/rho_ice, -2.0*3600.0/rho_ice, -0.5*3600.0/rho_ice]
  area = [1.0, 1.0, 0.5] * 1.0e10
  tot(:) = 0.0 ; a_tot(:) = 0.0
  do j=S%CS%Grid%jsc,S%CS%Grid%jec ; do n=1,3
    k = merge(2, 3, S%CS%Grid%geoLatT(i+n-1,j) <= 0.0)
    tot(1) = tot(1) + dh(n)*area(n) ; tot(k) = tot(k) + dh(n)*area(n)
    a_tot(1) = a_tot(1) + area(n) ; a_tot(k) = a_tot(k) + area(n)
  enddo ; enddo
  Time = set_time(172800) ; nsteps = 0 ! The end of the first output interval of the diagnostics
  call solo_step_ice_shelf(S%CS, set_time(3600), nsteps, Time, fluxes_in=fl)
  call diag_manager_set_time_end_infra(Time)
  call MOM_IS_diag_send_complete()
  deallocate(fl%shelf_sfc_mass_flux)
  call end_shelf(S)
  call remove_files([character(len=40) :: "ishelf_scalar.stats", "ishelf_scalar_vel.nc", "ishelf_scalar_bed.nc", &
                     "ishelf_scalar_bc.nc"])
  call test_fixture_end(fx)

  call MOM_diag_manager_end(Time)
  ierr = nf90_open("unit_test_diags.nc", nf90_nowrite, ncid)
  call check(error, ierr == nf90_noerr, more="scalar diagnostics: the diagnostic file can be opened")
  if (ierr == nf90_noerr) then
    sfx = [character(len=24) :: '', '_A', '_G']
    do k=1,3
      ! The values of the integral of the surface balance int_a should be tot(k), but solo_step_ice_shelf passes the
      ! thickness at the start of the last step rather than the change in it (the sum dh_adott_sum that it
      ! accumulates is not used, see MOM_ice_shelf.F90 in solo_step_ice_shelf), so that the value of int_a is
      ! that of the integral of the thickness, 1.8e13 m3 here, instead of -2.6988e11 m3.  Only what does not depend
      ! on that is checked: its rate is the integral over the time step, it is the same for the floating ice, and the
      ! parts add up to the whole.
      call check_scalar_ratio("int_adot"//trim(sfx(k)), "int_a"//trim(sfx(k)), 1.0/3600.0)
      call check_scalar_ratio("int_a_float"//trim(sfx(k)), "int_a"//trim(sfx(k)), 1.0)
      call check_scalar_ratio("int_adot_float"//trim(sfx(k)), "int_adot"//trim(sfx(k)), 1.0)
      call check_scalar("int_a_ground"//trim(sfx(k)), 0.0)
      call check_scalar("int_adot_ground"//trim(sfx(k)), 0.0)
      call check_scalar("int_b"//trim(sfx(k)), 0.0)
      call check_scalar("int_bdot"//trim(sfx(k)), 0.0)
      call check_scalar("int_b_melt"//trim(sfx(k)), 0.0)
      call check_scalar("int_bdot_melt"//trim(sfx(k)), 0.0)
      call check_scalar("int_b_accum"//trim(sfx(k)), 0.0)
      call check_scalar("int_bdot_accum"//trim(sfx(k)), 0.0)
      call check_scalar("tot_area"//trim(sfx(k)), a_tot(k))
      call check_scalar("tot_area_float"//trim(sfx(k)), a_tot(k))
      call check_scalar("tot_area_ground"//trim(sfx(k)), 0.0)
      call check_scalar("int_vaf"//trim(sfx(k)), 0.0)
      call check_scalar("int_vafdot"//trim(sfx(k)), 0.0)
    enddo
    call read_var(ncid, "int_a", vals, nv)
    if (nv == 1) then
      a_all = vals(1)
      call read_var(ncid, "int_a_A", vals, nv) ; a_s = vals(1)
      call read_var(ncid, "int_a_G", vals, nv) ; a_n = vals(1)
      call check_real(error, a_s + a_n, a_all, thr=1e-6*abs(a_all), more="scalar diagnostics: the hemispheres add up")
    endif
    call read_var(ncid, "h_shelf", vals, nv)
    call check(error, nv, 12, more="scalar diagnostics: the thickness is a field of the 12 cells")
    if (nv == 12) then
      call check_real(error, vals(1), 300.0+dh(1), thr=1e-6, rel=.true., &
                    more="scalar diagnostics: thickness of the first cell")
      call check_real(error, vals(2), 200.0+dh(2), thr=1e-6, rel=.true., &
                    more="scalar diagnostics: thickness of the second cell")
      call check_real(error, vals(3), 200.0+dh(3), thr=1e-6, rel=.true., &
                    more="scalar diagnostics: thickness of the third cell")
    endif
    call read_var(ncid, "dhdt_shelf", vals, nv)
    if (nv == 12) call check_real(error, vals(2), dh(2)/3600.0, thr=1e-6, rel=.true., &
                                  more="scalar diagnostics: the rate of change of the thickness")
    call read_var(ncid, "sfc_mass_flux", vals, nv)
    if (nv == 12) call check_real(error, vals(2), -2.0, thr=1e-6, rel=.true., &
                                  more="scalar diagnostics: the surface mass flux that is posted")
    call read_var(ncid, "area_shelf_h", vals, nv)
    if (nv == 12) call check_real(error, vals(3), 0.5e10, thr=1e-6, rel=.true., &
                                  more="scalar diagnostics: the area of the partly covered cell")
    ierr = nf90_close(ncid)
  endif

contains

  !> Check that a scalar in the file is a factor times another scalar.
  subroutine check_scalar_ratio(name, other, factor)
    character(len=*), intent(in) :: name !< The name of the diagnostic
    character(len=*), intent(in) :: other !< The name of the diagnostic that it is compared to
    real,             intent(in) :: factor !< The expected ratio [nondim]
    real, allocatable :: v(:), w(:) ! The values in the file
    integer :: nn, nw ! The number of values

    call read_var(ncid, name, v, nn)
    call read_var(ncid, other, w, nw)
    if ((nn < 1) .or. (nw < 1)) then
      call fail(error, "Scalar "//trim(name)//" or "//trim(other)//" is not in the output file")
    else
      call check_real(error, v(1), factor*w(1), thr=1e-6*max(abs(v(1)), 1.0), &
                      more="scalar diagnostics: "//trim(name)//" is a factor times "//trim(other))
    endif
  end subroutine check_scalar_ratio

  !> Check that a scalar in the file has a given value.
  subroutine check_scalar(name, expected)
    character(len=*), intent(in) :: name !< The name of the diagnostic
    real,             intent(in) :: expected !< The expected value [a]
    real, allocatable :: v(:) ! The values in the file
    integer :: nn ! The number of values

    call read_var(ncid, name, v, nn)
    if (nn < 1) then
      call fail(error, "Scalar "//trim(name)//" is not in the output file or could not be read")
    else
      call check_real(error, v(1), expected, thr=1e-6*max(abs(expected), 1.0), more="scalar diagnostics: "//trim(name))
    endif
  end subroutine check_scalar
end subroutine test_scalar_diags

end module MOM_ice_shelf_tests
