! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> A small model setup for unit tests of routines that need a parameter file, a grid, a
!! vertical grid, unit scaling or a diagnostic handle.
!!
!! A test writes its runtime parameters as lines of text.  test_fixture_init writes them to a
!! parameter file for that test, together with the grid parameters and any defaults that the
!! test does not set, opens it, and points the fixture at a grid that is shared by all of the
!! tests in a program.  The shared grid is built from the grid parameters the first time that it
!! is needed, in the same way that the model builds its grid at startup, and is a single-PE,
!! flat-bottomed 4 x 3 x 5 Cartesian grid unless the driver sets other grid parameters with
!! set_test_grid_params before running the tests.  As in the model by default, the grid is
!! zonally reentrant (periodic in x) and has walls to the north and south.  The grid is shared
!! because the diagnostic axes that go with it can only be registered once in a program.  The infrastructure (MPI and
!! FMS) is started by test_infra_init, which a driver that uses fixtures calls before its tests
!! run, and stopped by test_infra_end, which it calls once they have run.
module MOM_test_fixture

use MOM_coms, only : MOM_infra_init, MOM_infra_end
use MOM_diag_mediator, only : diag_ctrl, diag_mediator_init, diag_mediator_infrastructure_init
use MOM_diag_mediator, only : set_axes_info, diag_masks_set, set_masks_for_axes
use MOM_domains, only : MOM_domains_init, clone_MOM_domain
use MOM_dyn_horgrid, only : dyn_horgrid_type, create_dyn_horgrid, destroy_dyn_horgrid
use MOM_file_parser, only : param_file_type, open_param_file, close_param_file
use MOM_coord_initialization, only : MOM_initialize_coord
use MOM_fixed_initialization, only : MOM_initialize_fixed
use MOM_grid, only : ocean_grid_type, MOM_grid_init
use MOM_hor_index, only : hor_index_type, hor_index_init
use MOM_open_boundary, only : ocean_OBC_type
use MOM_testdrive_utils, only : set_failure_hook
use MOM_time_manager, only : time_type, set_time
use MOM_transcribe_grid, only : copy_dyngrid_to_MOM_grid
use MOM_unit_scaling, only : unit_scale_type, unit_scaling_init
use MOM_variables, only : thermo_var_ptrs
use MOM_verticalGrid, only : verticalGrid_type, verticalGridInit

implicit none ; private

public :: test_fixture_type, test_fixture_init, test_fixture_end, set_test_grid_params
public :: test_infra_init, test_infra_end, set_test_diagnostics
public :: shared_grid_copy, save_shared_grid, restore_shared_grid, set_test_fplane
public :: standard_rescaling

!> The parameters and model structures for a test
type :: test_fixture_type
  type(param_file_type) :: PF                       !< The test's runtime parameters, open for reading
  type(ocean_grid_type),   pointer :: G => NULL()   !< The shared horizontal grid
  type(verticalGrid_type), pointer :: GV => NULL()  !< The shared vertical grid
  type(unit_scale_type),   pointer :: US => NULL()  !< The shared dimensional unit scaling
  type(diag_ctrl),         pointer :: diag => NULL() !< The shared diagnostic handle, with no
                                                    !! diagnostics requested
  type(time_type) :: Time                           !< A model time for registering diagnostics
end type test_fixture_type

!> A copy of the shared horizontal and vertical grids, which a test that changes them (for example their masks,
!! Coriolis parameter, layer densities or Boussinesq settings) takes with save_shared_grid before it changes them
!! and gives back with restore_shared_grid once it is done, so that the later tests in the program see the grids
!! as they were built.
type :: shared_grid_copy
  type(ocean_grid_type),   allocatable :: G  !< The copy of the horizontal grid
  type(verticalGrid_type), allocatable :: GV !< The copy of the vertical grid
end type shared_grid_copy

!> The dimensional rescaling that a driver for a rescaled variant of a suite asks for with
!! set_test_grid_params(rescaled=.true.).  Every dimension is rescaled by a different power of 2, so that
!! a conversion between any two dimensions that is missing or wrong changes the answers in MKS units.
character(len=*), parameter :: standard_rescaling(8) = [ character(len=20) :: &
    'Z_RESCALE_POWER = 11', 'L_RESCALE_POWER = -7', 'T_RESCALE_POWER = 5', 'H_RESCALE_POWER = -3', &
    'R_RESCALE_POWER = 4', 'Q_RESCALE_POWER = 3', 'C_RESCALE_POWER = 2', 'S_RESCALE_POWER = -2' ]

!> The default parameters, which are used unless the grid parameters or a test set them
character(len=*), parameter :: default_params(16) = [ character(len=40) :: &
    'NIGLOBAL = 4', 'NJGLOBAL = 3', 'NK = 5', 'NIHALO = 2', 'NJHALO = 2', &
    'GRID_CONFIG = "cartesian"', 'AXIS_UNITS = "k"', 'SOUTHLAT = 0.0', 'LENLAT = 300.0', &
    'WESTLON = 0.0', 'LENLON = 400.0', 'TOPO_CONFIG = "flat"', 'MAXIMUM_DEPTH = 1000.0', &
    'ROTATION = "beta"', 'DOCUMENT_FILE = ""', 'NUM_DIAG_COORDS = 0' ]

character(len=200), allocatable :: grid_params(:) !< Parameters for the shared grid, set by the driver
character(len=200), allocatable :: diag_fields(:) !< Diagnostics to request, as module:field, set by the driver
logical :: infra_started = .false. !< True once MPI and FMS have been started
logical :: grid_built = .false.    !< True once the shared grid has been built
type(ocean_grid_type),   target  :: shared_G         !< The shared horizontal grid
type(verticalGrid_type), pointer :: shared_GV => NULL() !< The shared vertical grid
type(unit_scale_type),   pointer :: shared_US => NULL() !< The shared unit scaling
type(diag_ctrl),         pointer :: shared_diag => NULL() !< The shared diagnostic handle

contains

!> Set the parameters for the grid that the tests in a program share, in place of the defaults, and
!! optionally ask for the standard dimensional rescaling.  This is called by a driver before its tests run.
!! The parameters given here take precedence over the standard rescaling.
subroutine set_test_grid_params(params, rescaled)
  character(len=*), optional, intent(in) :: params(:) !< Lines of MOM_input text for the grid
  logical,          optional, intent(in) :: rescaled  !< If present and true, use the standard rescaling
                                                      !! of every dimension, as in standard_rescaling

  ! Local variables
  integer :: n_par, n_scale, n ! The numbers of parameters given and of rescaling lines, and a line index

  n_par = 0 ; if (present(params)) n_par = size(params)
  n_scale = 0
  if (present(rescaled)) then ; if (rescaled) n_scale = size(standard_rescaling) ; endif
  if (allocated(grid_params)) deallocate(grid_params)
  ! The lines are copied one at a time, as some compilers mishandle array constructors that change
  ! the length of character parameters.
  allocate(grid_params(n_par + n_scale))
  do n=1,n_par ; grid_params(n) = params(n) ; enddo
  do n=1,n_scale ; grid_params(n_par+n) = standard_rescaling(n) ; enddo
end subroutine set_test_grid_params

!> Set the diagnostics that the tests in a program request, each given as "module:field" (for
!! example "ocean_model:Kd_shear").  Requested diagnostics are registered with positive ids, so
!! the code that posts them runs, although nothing is written unless averaging is enabled.  This
!! is called by a driver before test_infra_init.  FMS stops the program if a requested diagnostic
!! is registered a second time, so a program that requests a module's diagnostics should
!! initialize that module only once, typically in a driver with a single test.
subroutine set_test_diagnostics(fields)
  character(len=*), intent(in) :: fields(:) !< The diagnostics to request, as module:field

  diag_fields = fields
end subroutine set_test_diagnostics

!> Start MPI and FMS if they have not been started.  FMS needs input.nml and diag_table files
!! in the working directory, so minimal ones are written if they are not there.  A driver that
!! uses fixtures calls this before its tests run, so that FMS is available to anything that the
!! tests call before they set up a fixture, such as the time manager.
subroutine test_infra_init()
  logical :: exists ! True if a file exists
  integer :: unit, ios ! A file unit and I/O status
  integer :: n, m ! A diagnostic index and the position of the ':' in its name

  if (infra_started) return
  inquire(file='input.nml', exist=exists)
  if (.not.exists) then
    open(newunit=unit, file='input.nml', status='new', action='write', iostat=ios)
    if (ios /= 0) error stop "MOM_test_fixture: unable to create input.nml"
    close(unit)
  endif
  ! The diagnostic table is always rewritten, as it lists the diagnostics that this program requests.
  open(newunit=unit, file='diag_table', status='replace', action='write', iostat=ios)
  if (ios /= 0) error stop "MOM_test_fixture: unable to write diag_table"
  write(unit, '(a)') 'MOM6 unit tests'
  write(unit, '(a)') '1 1 1 0 0 0'
  if (allocated(diag_fields)) then
    write(unit, '(a)') '"unit_test_diags", 1, "days", 1, "days", "time"'
    do n = 1, size(diag_fields)
      m = index(diag_fields(n), ':')
      if (m < 2) error stop "MOM_test_fixture: a requested diagnostic is not given as module:field: "// &
                            trim(diag_fields(n))
      write(unit, '(a)') '"'//diag_fields(n)(1:m-1)//'", "'//trim(diag_fields(n)(m+1:))//'", "'// &
                         trim(diag_fields(n)(m+1:))//'", "unit_test_diags", "all", .false., "none", 2'
    enddo
  endif
  close(unit)
  call MOM_infra_init()
  call diag_mediator_infrastructure_init()
  infra_started = .true.
  ! If a test fails, MPI and FMS are stopped before the program stops.
  call set_failure_hook(test_infra_end)
end subroutine test_infra_init

!> Stop MPI and FMS if they were started.  A driver that uses fixtures calls this once
!! its tests have run.
subroutine test_infra_end()
  if (infra_started) call MOM_infra_end()
  infra_started = .false.
end subroutine test_infra_end

!> Write a parameter file for a test with the given parameter lines, the grid parameters and
!! any defaults that these do not set, and open it.
subroutine open_test_params(PF, name, params)
  type(param_file_type),      intent(out) :: PF        !< The opened parameter file
  character(len=*),           intent(in)  :: name      !< A name for the test, used for the file name
  character(len=*), optional, intent(in)  :: params(:) !< Lines of MOM_input text for this test
  ! Local variables
  character(len=200), allocatable :: lines(:) ! The test and grid parameters
  character(len=:), allocatable :: filename ! The name of the parameter file
  integer :: unit, n ! A file unit and a line index

  call test_infra_init()
  allocate(lines(0))
  if (present(params)) lines = [ lines, [ character(len=200) :: params ] ]
  if (allocated(grid_params)) then
    do n = 1, size(grid_params)
      if (.not.sets_param(lines, grid_params(n))) lines = [ lines, grid_params(n) ]
    enddo
  endif
  do n = 1, size(default_params)
    if (.not.sets_param(lines, default_params(n))) lines = [ lines, [ character(len=200) :: default_params(n) ] ]
  enddo

  filename = trim(name)//'_input'
  open(newunit=unit, file=filename, status='replace', action='write')
  do n = 1, size(lines)
    write(unit, '(a)') trim(lines(n))
  enddo
  close(unit)
  call open_param_file(filename, PF)
end subroutine open_test_params

!> Return true if any of the lines of MOM_input text set the same parameter as another line
logical function sets_param(lines, line)
  character(len=*), intent(in) :: lines(:) !< Lines of MOM_input text
  character(len=*), intent(in) :: line     !< The line setting the parameter to look for
  integer :: m ! A line index

  sets_param = .false.
  do m = 1, size(lines)
    if (param_key(lines(m)) == param_key(line)) sets_param = .true.
  enddo
end function sets_param

!> The name of the parameter set by a line of MOM_input text
function param_key(line) result(key)
  character(len=*), intent(in)  :: line !< A line of MOM_input text
  character(len=:), allocatable :: key  !< The parameter name, or the whole line if there is no '='
  integer :: n ! The position of the '='

  n = index(line, '=')
  if (n > 0) then
    key = trim(adjustl(line(1:n-1)))
  else
    key = trim(adjustl(line))
  endif
end function param_key

!> Build the grid, vertical grid, unit scaling and diagnostic handle that the tests share.
subroutine build_shared_grid()
  ! Local variables
  type(param_file_type) :: PF ! The grid parameters
  type(hor_index_type) :: HI ! The horizontal index ranges
  type(dyn_horgrid_type), pointer :: dG => NULL() ! The dynamic horizontal grid
  type(ocean_OBC_type), pointer :: OBC => NULL() ! No open boundaries
  type(thermo_var_ptrs) :: tv ! An empty thermodynamic state, for setting the layer coordinates

  if (grid_built) return
  call open_test_params(PF, "shared_grid")
  call unit_scaling_init(PF, shared_US)

  call MOM_domains_init(shared_G%domain, PF, symmetric=.true.)
  call hor_index_init(shared_G%Domain, HI, PF)
  call create_dyn_horgrid(dG, HI)
  call clone_MOM_domain(shared_G%Domain, dG%Domain)
  call MOM_grid_init(shared_G, PF, shared_US, HI)
  call MOM_initialize_fixed(dG, shared_US, OBC, PF)
  call copy_dyngrid_to_MOM_grid(dG, shared_G, shared_US)
  call destroy_dyn_horgrid(dG)

  call verticalGridInit(PF, shared_GV, shared_US)
  shared_G%ke = shared_GV%ke
  ! As in the model, this sets GV%max_depth and the layer densities and reduced gravities from
  ! COORD_CONFIG, which is "none" by default.  Settings that need an equation of state, such as
  ! "ts_ref", are not supported, as the thermodynamic state here has none.
  call MOM_initialize_coord(shared_GV, shared_US, PF, tv, shared_G%max_depth)

  allocate(shared_diag)
  call diag_mediator_init(shared_G, shared_GV, shared_US, shared_GV%ke, PF, shared_diag)
  call diag_masks_set(shared_G, shared_GV%ke, shared_diag)
  call set_axes_info(shared_G, shared_GV, shared_US, PF, shared_diag)
  call set_masks_for_axes(shared_G, shared_diag)
  call close_param_file(PF, quiet_close=.true.)
  grid_built = .true.
end subroutine build_shared_grid

!> Open the parameters for a test and point the fixture at the shared grid, building the grid if
!! this is the first test to use it.  Any grid parameters that the test sets are in its parameter
!! file but do not change the shared grid.
subroutine test_fixture_init(fx, name, params)
  type(test_fixture_type),    intent(inout) :: fx        !< The fixture to set up
  character(len=*),           intent(in)    :: name      !< A name for the test
  character(len=*), optional, intent(in)    :: params(:) !< Lines of MOM_input text for this test

  call build_shared_grid()
  call open_test_params(fx%PF, name, params)
  fx%G => shared_G ; fx%GV => shared_GV ; fx%US => shared_US ; fx%diag => shared_diag
  fx%Time = set_time(0)
end subroutine test_fixture_init

!> Close the parameter file for a test.
subroutine test_fixture_end(fx)
  type(test_fixture_type), intent(inout) :: fx !< The fixture to release

  call close_param_file(fx%PF, quiet_close=.true.)
  fx%G => NULL() ; fx%GV => NULL() ; fx%US => NULL() ; fx%diag => NULL()
end subroutine test_fixture_end

!> Take a copy of the shared horizontal and vertical grids before a test changes them.
subroutine save_shared_grid(fx, copy)
  type(test_fixture_type), intent(in)    :: fx   !< The fixture whose grids are copied
  type(shared_grid_copy),  intent(inout) :: copy !< The copy of the grids

  if (allocated(copy%G)) deallocate(copy%G)
  if (allocated(copy%GV)) deallocate(copy%GV)
  allocate(copy%G, source=fx%G)
  allocate(copy%GV, source=fx%GV)
end subroutine save_shared_grid

!> Give the shared vertical grid, and the fields of the shared horizontal grid that tests change (its masks,
!! bathymetry, Coriolis parameter, rotation, geographic coordinates, maximum depth and latitudinal extent), back
!! the values that save_shared_grid copied, and release the copy.  The arrays of the horizontal grid keep their
!! addresses.
subroutine restore_shared_grid(fx, copy)
  type(test_fixture_type), intent(inout) :: fx   !< The fixture whose grids are restored
  type(shared_grid_copy),  intent(inout) :: copy !< The copy of the grids, released on return

  if (.not.(allocated(copy%G) .and. allocated(copy%GV))) &
    error stop "MOM_test_fixture: restore_shared_grid called without a saved copy of the grids"
  ! The diagnostic masks point into the arrays of the horizontal grid, so these are copied in place.
  fx%G%mask2dT(:,:) = copy%G%mask2dT(:,:) ; fx%G%mask2dCu(:,:) = copy%G%mask2dCu(:,:)
  fx%G%mask2dCv(:,:) = copy%G%mask2dCv(:,:) ; fx%G%mask2dBu(:,:) = copy%G%mask2dBu(:,:)
  fx%G%bathyT(:,:) = copy%G%bathyT(:,:)
  fx%G%CoriolisBu(:,:) = copy%G%CoriolisBu(:,:) ; fx%G%Coriolis2Bu(:,:) = copy%G%Coriolis2Bu(:,:)
  fx%G%sin_rot(:,:) = copy%G%sin_rot(:,:) ; fx%G%cos_rot(:,:) = copy%G%cos_rot(:,:)
  fx%G%geoLonT(:,:) = copy%G%geoLonT(:,:) ; fx%G%geoLatT(:,:) = copy%G%geoLatT(:,:)
  fx%G%max_depth = copy%G%max_depth ; fx%G%len_lat = copy%G%len_lat
  ! Nothing points into the vertical grid, which has the same number of layers, so it is copied whole.
  fx%GV = copy%GV
  deallocate(copy%G, copy%GV)
end subroutine restore_shared_grid

!> Set the Coriolis parameter of the shared grid, and its square, to a constant.  A test that does this takes a
!! copy of the grid with save_shared_grid first and restores it once it is done.
subroutine set_test_fplane(fx, f)
  type(test_fixture_type), intent(inout) :: fx !< The fixture whose grid is changed
  real,                    intent(in)    :: f  !< The Coriolis parameter [T-1 ~> s-1]

  fx%G%CoriolisBu(:,:) = f
  fx%G%Coriolis2Bu(:,:) = f**2
end subroutine set_test_fplane

end module MOM_test_fixture
