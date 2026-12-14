! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the open boundary conditions.
!!
!! The tests run on the shared grid of the test fixture, which a driver sets to an 8 x 6 x 5 Cartesian grid with
!! 100 km cells and 4 halo points.  As in the model, the grid is periodic in x and has walls to the north and
!! south.  The open boundaries are set up as the model does, by writing OBC_SEGMENT_nnn strings and the other
!! open boundary parameters to the parameter file of a test and calling MOM_initialize_fixed, on a copy of the
!! grid that the test makes, so that the test can change the land mask without changing the shared grid.  The
!! tests then take the same steps as initialize_MOM does, registering the temperature and salinity on the segments
!! and their reservoirs, allocating the segment data and reading the data that is given by value.
!!
!! Expected values are the documented index ranges and flags for each segment string, and the results of the
!! boundary conditions for profiles whose answers can be worked out by hand.  Results are compared in MKS
!! units where that matters, so a run with dimensional rescaling tests dimensional consistency.
module MOM_open_boundary_tests

use MOM_domains, only : clone_MOM_domain
use MOM_dyn_horgrid, only : dyn_horgrid_type, create_dyn_horgrid, destroy_dyn_horgrid
use MOM_fixed_initialization, only : MOM_initialize_fixed
use MOM_grid, only : ocean_grid_type
use MOM_open_boundary, only : ocean_OBC_type, OBC_segment_type, open_boundary_end, open_boundary_query
use MOM_open_boundary, only : OBC_DIRECTION_E, OBC_DIRECTION_W, OBC_DIRECTION_N, OBC_DIRECTION_S
use MOM_open_boundary, only : OBC_VORTICITY_NONE, OBC_VORTICITY_ZERO, OBC_VORTICITY_FREESLIP
use MOM_open_boundary, only : OBC_VORTICITY_COMPUTED, OBC_VORTICITY_SPECIFIED
use MOM_open_boundary, only : OBC_STRAIN_NONE, OBC_STRAIN_ZERO, OBC_STRAIN_FREESLIP
use MOM_open_boundary, only : OBC_STRAIN_COMPUTED, OBC_STRAIN_SPECIFIED
use MOM_open_boundary, only : parse_segment_str, open_boundary_impose_normal_slope, open_boundary_impose_land_mask
use MOM_open_boundary, only : open_boundary_zero_normal_flow, open_boundary_apply_normal_flow
use MOM_open_boundary, only : open_boundary_test_extern_uv, open_boundary_test_extern_h, radiation_open_bdry_conds
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_open_boundary, only : open_boundary_setup_vert, register_temp_salt_segments, segment_thickness_reservoir_init
use MOM_open_boundary, only : open_boundary_register_restarts, initialize_segment_data, read_OBC_dynamics_data
use MOM_open_boundary, only : update_OBC_dynamics_data, read_OBC_tracer_data, update_OBC_tracer_data
use MOM_open_boundary, only : initialize_OBC_tracer_reservoirs, fill_temp_salt_segments, setup_OBC_tracer_reservoirs
use MOM_open_boundary, only : update_segment_tracer_reservoirs
use MOM_open_boundary, only : update_OBC_ramp, open_boundary_halo_update, copy_OBC_tracer_reservoirs
use MOM_open_boundary, only : copy_OBC_radiation_coefs, rotate_OBC_config, rotate_OBC_segment_direction
use MOM_open_boundary, only : write_OBC_info, chksum_OBC_segments
use MOM_hor_index, only : hor_index_type, rotate_hor_index
use MOM_time_manager, only : time_type, set_time, operator(+)
use MOM_restart, only : MOM_restart_CS, restart_init, restart_end
use MOM_tracer_registry, only : tracer_registry_type, tracer_registry_init, register_tracer, tracer_registry_end
use MOM_variables, only : thermo_var_ptrs
use MOM_testdrive_utils, only : check, check_real, check_real_array, check_int_array
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

#include <MOM_memory.h>

public :: collect_tests
! These are shared with the suites that test the open boundaries further
public :: obc_case, obc_state, begin_case, end_case, setup_obc_state, end_obc_state, four_segments
public :: set_normal_profiles, check_normal_vel, ratio_in_layer, radiation_weight, exchange_in_layer
public :: mixed_segments, data_segments

!> A copy of the horizontal grid and the open boundary structure that is made from the parameters of a test
type :: obc_case
  type(dyn_horgrid_type), pointer :: dG => NULL() !< The copy of the horizontal grid that the open boundaries use
  type(ocean_OBC_type),   pointer :: OBC => NULL() !< The open boundary structure
end type obc_case

!> The state of a test that sets up the open boundaries in the way that the model does
type :: obc_state
  type(obc_case) :: cs !< The open boundaries and the copy of the grid that they use
  type(tracer_registry_type), pointer :: Reg => NULL() !< The tracer registry, with temperature and salinity
  type(MOM_restart_CS), pointer :: restart_CS => NULL() !< The restart control structure
  real, allocatable :: T(:,:,:) !< Temperature [C ~> degC]
  real, allocatable :: S(:,:,:) !< Salinity [S ~> ppt]
  real, allocatable :: h(:,:,:) !< Layer thicknesses [H ~> m or kg m-2]
  type(thermo_var_ptrs) :: tv !< The thermodynamic variables, pointing to the temperature and salinity
end type obc_state

!> The parameters of the open boundaries with several types of segments, that are used by many of the tests.
!! Segment 1 is a western boundary with Orlanski radiation and nudging, 2 is an eastern boundary with oblique
!! radiation of the normal, tangential and gradient components, 3 is a northern interior boundary with Flather
!! conditions and specified velocities, and 4 is a southern boundary on the wall at the south of the domain.
character(len=100), parameter :: mixed_segments(9) = [ character(len=100) :: &
    'OBC_NUMBER_OF_SEGMENTS = 4', &
    'OBC_SEGMENT_001 = "I=0,J=N:0,ORLANSKI,NUDGED"', &
    'OBC_SEGMENT_001_VELOCITY_NUDGING_TIMESCALES = 1.0, 2.0', &
    'OBC_SEGMENT_002 = "I=N,J=0:N,OBLIQUE,OBLIQUE_TAN,OBLIQUE_GRAD"', &
    'OBC_SEGMENT_003 = "J=3,I=N:0,FLATHER,SIMPLE"', &
    'OBC_SEGMENT_004 = "J=0,I=0:N,GRADIENT,NUDGED_TAN,NUDGED_GRAD"', &
    'OBC_SEGMENT_004_VELOCITY_NUDGING_TIMESCALES = 0.5, 3.0', &
    'OBC_SILLY_VEL = 7.0', 'OBC_SILLY_THICK = 11.0' ] !< The segment parameters

!> The parameters of four segments with data given by value: a western Flather segment, an eastern specified segment
!! with a specified tangential velocity, a southern interior Orlanski segment with nudging and a northern specified
!! segment with a specified tangential gradient.  Temperature and salinity are required on every segment.
character(len=100), parameter :: data_segments(15) = [ character(len=100) :: &
    'OBC_NUMBER_OF_SEGMENTS = 4', 'OBC_TEMP_SALT_NEEDED_BUG = False', &
    'OBC_SEGMENT_001 = "I=0,J=N:0,FLATHER"', &
    'OBC_SEGMENT_001_DATA = "U=value:0.2,SSH=value:0.5,TEMP=value:10.0,SALT=value:35.0"', &
    'OBC_SEGMENT_002 = "I=N,J=0:N,SIMPLE,SIMPLE_TAN"', &
    'OBC_SEGMENT_002_DATA = "U=value:-0.1,V=value:0.05,TEMP=value:12.0,SALT=value:34.0"', &
    'OBC_SEGMENT_003 = "J=3,I=0:N,ORLANSKI,NUDGED"', &
    'OBC_SEGMENT_003_VELOCITY_NUDGING_TIMESCALES = 1.0, 2.0', &
    'OBC_SEGMENT_003_DATA = "V=value:0.3,TEMP=value:8.0,SALT=value:36.0"', &
    'OBC_SEGMENT_004 = "J=N,I=N:0,SIMPLE,SIMPLE_GRAD"', &
    'OBC_SEGMENT_004_DATA = "V=value:0.0,DUDY=value:1.0e-5,TEMP=value:9.0,SALT=value:33.0"', &
    'OBC_RAD_VEL_WT = 1.0', 'OBC_SILLY_VEL = 7.0', 'OBC_SILLY_THICK = 11.0', &
    'ENABLE_BUGS_BY_DEFAULT = True' ] !< The parameters

contains

!> Collect all the tests of the open boundary conditions
subroutine collect_tests(testsuite)
  type(unittest_type), allocatable, intent(out) :: testsuite(:) !< The tests in this suite

  testsuite = [ &
    new_unittest("segment strings are parsed into indices and options", test_parse), &
    new_unittest("segment configuration from the parameter file", test_config), &
    new_unittest("segment options set the existence of each type of boundary condition", test_query), &
    new_unittest("obsolete vorticity and strain options, segment order and the configuration options", &
                 test_options), &
    new_unittest("the land mask and slope are imposed at the open boundaries", test_masks), &
    new_unittest("normal flow and external values on the segments", test_flow_utils), &
    new_unittest("Orlanski, oblique and gradient radiation of the normal velocity", test_radiation_normal), &
    new_unittest("nudging of the radiated normal velocity", test_radiation_nudged), &
    new_unittest("radiation and nudging of the tangential velocity and gradient", test_radiation_tangential), &
    new_unittest("segment data given by value is set on the segments", test_data_values), &
    new_unittest("tracer reservoirs relax toward the interior and the boundary values", test_tracer_reservoirs), &
    new_unittest("the ramp of the open boundaries grows linearly", test_ramp), &
    new_unittest("restart arrays are copied to the segments", test_copy_restarts), &
    new_unittest("two quarter turns of the open boundaries", test_rotation), &
    new_unittest("the output routines of the open boundaries run", test_info_output), &
    new_unittest("cells outside the open boundaries are masked", test_mask_outside) ]
end subroutine collect_tests

!> Set up the parameters of a test, copy the horizontal grid and build the open boundaries from the parameters
!! in the same way as initializing the model.
subroutine begin_case(fx, name, params, cs)
  type(test_fixture_type), intent(inout) :: fx     !< The model setup
  character(len=*),        intent(in)    :: name   !< The name of the test
  character(len=*),        intent(in)    :: params(:) !< The parameter lines for the test
  type(obc_case),          intent(inout) :: cs     !< The case to set up

  call test_fixture_init(fx, name, params)
  call create_dyn_horgrid(cs%dG, fx%G%HI)
  call clone_MOM_domain(fx%G%Domain, cs%dG%Domain)
  call MOM_initialize_fixed(cs%dG, fx%US, cs%OBC, fx%PF)
end subroutine begin_case

!> Release the structures of a test case
subroutine end_case(fx, cs)
  type(test_fixture_type), intent(inout) :: fx !< The model setup
  type(obc_case),          intent(inout) :: cs !< The case to release

  if (associated(cs%OBC)) call open_boundary_end(cs%OBC)
  call destroy_dyn_horgrid(cs%dG)
  call test_fixture_end(fx)
end subroutine end_case

!> The strings that describe the segments are read into the indices of the line of faces, in the order in which
!! the faces are listed, the end points can be N or N plus or minus an integer, and the remaining words are the
!! options.  The expected values are the numbers in the strings, with N = 8 for I and N = 6 for J.
subroutine test_parse(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  character(len=32) :: act(8) ! The option words of the string
  integer :: l, m, n ! The fixed index and the two ends of the range of the other index

  call parse_segment_str(8, 6, "I=0,J=0:N,FLATHER", l, m, n, act, .false.)
  call check(error, l, 0, more="I=0 gives l")
  call check(error, m, 0, more="J=0:N starts at 0")
  call check(error, n, 6, more="N in the J range is the number of rows")
  call check(error, act(1), "FLATHER", more="first option")
  call check(error, len_trim(act(2)), 0, more="there is no second option")

  call parse_segment_str(8, 6, "I=N,J=N:0,ORLANSKI,NUDGED", l, m, n, act, .false.)
  call check(error, l, 8, more="I=N is the number of columns")
  call check(error, m, 6, more="J=N:0 starts at N=6")
  call check(error, n, 0, more="J=N:0 ends at 0")
  call check(error, act(1), "ORLANSKI", more="first of two options")
  call check(error, act(2), "NUDGED", more="second of two options")

  call parse_segment_str(8, 6, "J=N-2,I=1:N-1,OBLIQUE", l, m, n, act, .false.)
  call check(error, l, 4, more="J=N-2 is 4 for 6 rows")
  call check(error, m, 1, more="I=1:N-1 starts at 1")
  call check(error, n, 7, more="I=1:N-1 ends at 7 for 8 columns")

  call parse_segment_str(8, 6, "I=2,J=-1:N+1,GRADIENT", l, m, n, act, .false.)
  call check(error, m, -1, more="a range can start one point outside of a domain that is not periodic")
  call check(error, n, 7, more="N+1 is 7 for 6 rows")

  call parse_segment_str(8, 6, "I=3,J=N+8:-6,SIMPLE", l, m, n, act, .true.)
  call check(error, m, 14, more="a periodic domain allows a range 8 points beyond the end")
  call check(error, n, -6, more="a periodic domain allows a range 6 points before the start")

  call parse_segment_str(8, 6, "I=1,J=0:2,A1,A2,A3,A4,A5,A6,A7,A8", l, m, n, act, .false.)
  call check(error, act(8), "A8", more="eight options are the most that can be given")
  call check(error, act(1), "A1", more="the first of eight options")
end subroutine test_parse

!> Four segments of different types are configured through the parameter file.  The directions and the index ranges
!! of the segments and their rows of faces follow the segment strings.  The ranges are in global indices, which
!! equal the local ones on this one-processor domain, and the cell range of a segment is the row of cells inside the
!! domain next to the faces: for a western or southern boundary the first cell after the boundary and for an eastern
!! or northern boundary the cell before it.  The segment on the wall at the south of the domain opens the wall faces.
subroutine test_config(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(obc_case) :: cs
  integer :: j, n_u, n_v
  integer :: io, jo ! Offsets between the global indices and the local indices of the grid

  call begin_case(fx, "obc_config", mixed_segments, cs)
  io = fx%G%isc - 1 ; jo = fx%G%jsc - 1
  call check(error, associated(cs%OBC), .true., more="the open boundaries are configured")
  call check(error, cs%OBC%number_of_segments, 4, more="number of segments")
  call check_real(error, cs%dG%mask2dCv(3+io,jo), 1.0, thr=0.0, more="the open boundary opens the wall at the south")
  call check_real(error, cs%dG%mask2dCv(3+io,6+jo), 0.0, thr=0.0, more="the wall at the north is closed")

  ! Segment 1, western, with Orlanski radiation and nudging
  associate (seg => cs%OBC%segment(1))
    call check(error, seg%direction, OBC_DIRECTION_W, more="segment 1 direction")
    call check(error, seg%on_pe, .true., more="segment 1 is on this PE")
    call check(error, seg%is_E_or_W, .true., more="segment 1 is east-west")
    call check(error, seg%is_N_or_S, .false., more="segment 1 is not north-south")
    call check(error, seg%radiation, .true., more="segment 1 radiation")
    call check(error, seg%open, .true., more="Orlanski segments are open")
    call check(error, seg%nudged, .true., more="segment 1 nudged")
    call check(error, seg%oblique, .false., more="segment 1 not oblique")
    call check(error, seg%Flather, .false., more="segment 1 not Flather")
    call check_int_array(error, [seg%Is_obc, seg%Ie_obc, seg%Js_obc, seg%Je_obc], [io, io, jo, 6+jo], &
          more="segment 1 face ranges")
    call check_int_array(error, [seg%HI%IsgB, seg%HI%IegB, seg%HI%JsgB, seg%HI%JegB], [0, 0, 0, 6], &
          more="segment 1 global faces")
    call check_int_array(error, [seg%HI%isg, seg%HI%ieg, seg%HI%jsg, seg%HI%jeg], [1, 1, 1, 6], &
          more="segment 1 global cells")
    call check_int_array(error, [seg%HI%IsdB, seg%HI%JsdB, seg%HI%JedB, seg%HI%isd, seg%HI%jsd, seg%HI%jed], &
               [io, jo, 6+jo, 1+io, 1+jo, 6+jo], more="segment 1 local indices")
    call check_real(error, seg%Velocity_nudging_timescale_in*fx%US%T_to_s, 86400.0, rel=.true., thr=1.0e-14, &
                    more="segment 1 inflow nudging time is the first of the two times, in days")
    call check_real(error, seg%Velocity_nudging_timescale_out*fx%US%T_to_s, 2.0*86400.0, rel=.true., thr=1.0e-14, &
                    more="segment 1 outflow nudging time is the second of the two times, in days")
    call check(error, allocated(seg%rx_norm_rad), .true., more="radiation segments have a phase speed")
    call check(error, allocated(seg%nudged_normal_vel), .true., more="nudged segments have a nudging velocity")
    call check(error, allocated(seg%grad_normal), .false., more="radiation segments need no gradient array")
    call check(error, size(seg%normal_vel, 3), fx%GV%ke, more="segment arrays have all layers")
  end associate

  ! Segment 2, eastern, with oblique radiation
  associate (seg => cs%OBC%segment(2))
    call check(error, seg%direction, OBC_DIRECTION_E, more="segment 2 direction")
    call check(error, seg%oblique, .true., more="segment 2 oblique")
    call check(error, seg%oblique_tan, .true., more="segment 2 tangential oblique")
    call check(error, seg%oblique_grad, .true., more="segment 2 gradient oblique")
    call check(error, seg%radiation, .false., more="segment 2 is not Orlanski")
    call check(error, seg%open, .true., more="oblique segments are open")
    call check_int_array(error, [seg%Is_obc, seg%Ie_obc, seg%Js_obc, seg%Je_obc], [8+io, 8+io, jo, 6+jo], &
          more="segment 2 face ranges")
    call check_int_array(error, [seg%HI%isg, seg%HI%ieg, seg%HI%jsg, seg%HI%jeg], [8, 8, 1, 6], &
          more="segment 2 global cells")
    call check(error, allocated(seg%grad_normal), .true., more="oblique segments have the normal gradient")
    call check(error, allocated(seg%grad_tan), .true., more="oblique tangential segments have the tangential gradient")
    call check(error, allocated(seg%grad_gradient), .true., more="oblique gradient segments have the second gradient")
    call check(error, allocated(seg%rx_norm_obl) .and. allocated(seg%ry_norm_obl) .and. allocated(seg%cff_normal), &
               .true., more="oblique segments have the radiation coefficients")
  end associate

  ! Segment 3, northern and in the interior, with Flather conditions and a specified velocity
  associate (seg => cs%OBC%segment(3))
    call check(error, seg%direction, OBC_DIRECTION_N, more="segment 3 direction")
    call check(error, seg%is_N_or_S, .true., more="segment 3 is north-south")
    call check(error, seg%is_E_or_W, .false., more="segment 3 is not east-west")
    call check(error, seg%Flather .and. seg%specified .and. seg%open, .true., more="segment 3 Flather and specified")
    call check_int_array(error, [seg%Is_obc, seg%Ie_obc, seg%Js_obc, seg%Je_obc], [io, 8+io, 3+jo, 3+jo], &
          more="segment 3 face ranges")
    call check_int_array(error, [seg%HI%isg, seg%HI%ieg, seg%HI%jsg, seg%HI%jeg], [1, 8, 3, 3], &
          more="segment 3 global cells")
    call check_int_array(error, [seg%HI%IsdB, seg%HI%IedB, seg%HI%JsdB, seg%HI%isd, seg%HI%ied, seg%HI%jsd], &
               [io, 8+io, 3+jo, 1+io, 8+io, 3+jo], more="segment 3 local indices")
  end associate

  ! Segment 4, southern, on the wall, with a gradient condition and nudged tangential components
  associate (seg => cs%OBC%segment(4))
    call check(error, seg%direction, OBC_DIRECTION_S, more="segment 4 direction")
    call check(error, seg%gradient .and. seg%nudged_tan .and. seg%nudged_grad, .true., more="segment 4 options")
    call check(error, seg%nudged, .false., more="segment 4 normal flow is not nudged")
    call check_int_array(error, [seg%Is_obc, seg%Ie_obc, seg%Js_obc, seg%Je_obc], [io, 8+io, jo, jo], &
          more="segment 4 face ranges")
    call check_int_array(error, [seg%HI%isg, seg%HI%ieg, seg%HI%jsg, seg%HI%jeg], [1, 8, 1, 1], &
          more="segment 4 global cells")
    call check_real(error, seg%Velocity_nudging_timescale_in*fx%US%T_to_s, 0.5*86400.0, rel=.true., thr=1.0e-14, &
                    more="segment 4 inflow nudging time")
    call check_real(error, seg%Velocity_nudging_timescale_out*fx%US%T_to_s, 3.0*86400.0, rel=.true., thr=1.0e-14, &
                    more="segment 4 outflow nudging time")
    call check(error, allocated(seg%nudged_tangential_vel) .and. allocated(seg%nudged_tangential_grad), .true., &
               more="nudged tangential segments have the nudging arrays")
    call check(error, allocated(seg%tangential_vel), .true., &
          more="nudged tangential segments have the tangential velocity")
    call check(error, allocated(seg%tangential_grad), .false., &
          more="the tangential gradient is only needed if specified")
  end associate

  ! The map of the segment numbers, whose sign gives the direction.
  n_u = count(cs%OBC%segnum_u /= 0) ; n_v = count(cs%OBC%segnum_v /= 0)
  call check(error, n_u, 12, more="the faces on the western and eastern boundaries")
  call check(error, n_v, 16, more="the faces of the northern and southern boundaries")
  call check_int_array(error, [(cs%OBC%segnum_u(io,j+jo), j=1,6)], [-1, -1, -1, -1, -1, -1], &
        more="western faces are minus 1")
  call check_int_array(error, [(cs%OBC%segnum_u(8+io,j+jo), j=1,6)], [2, 2, 2, 2, 2, 2], &
        more="eastern faces are plus 2")
  call check(error, cs%OBC%segnum_u(io,jo) == 0 .and. cs%OBC%segnum_u(io,7+jo) == 0, .true., &
        more="no faces outside range")
  call check(error, cs%OBC%segnum_v(1+io,3+jo), 3, more="northern faces are plus 3")
  call check(error, cs%OBC%segnum_v(8+io,3+jo), 3, more="northern faces to the end of the range")
  call check(error, cs%OBC%segnum_v(1+io,jo), -4, more="southern faces are minus 4")
  call check(error, cs%OBC%segnum_v(8+io,jo), -4, more="southern faces to the end of the range")
  call check_int_array(error, [cs%OBC%Is_u_W_obc, cs%OBC%Ie_u_W_obc, cs%OBC%js_u_W_obc, cs%OBC%je_u_W_obc], &
             [io, io, 1+jo, 6+jo], more="range of the western faces")
  call check_int_array(error, [cs%OBC%Is_u_E_obc, cs%OBC%Ie_u_E_obc, cs%OBC%js_u_E_obc, cs%OBC%je_u_E_obc], &
             [8+io, 8+io, 1+jo, 6+jo], more="range of the eastern faces")
  call check_int_array(error, [cs%OBC%is_v_N_obc, cs%OBC%ie_v_N_obc, cs%OBC%Js_v_N_obc, cs%OBC%Je_v_N_obc], &
             [1+io, 8+io, 3+jo, 3+jo], more="range of the northern faces")
  call check_int_array(error, [cs%OBC%is_v_S_obc, cs%OBC%ie_v_S_obc, cs%OBC%Js_v_S_obc, cs%OBC%Je_v_S_obc], &
             [1+io, 8+io, jo, jo], more="range of the southern faces")
  call check(error, cs%OBC%u_W_OBCs_on_PE .and. cs%OBC%u_E_OBCs_on_PE .and. cs%OBC%v_N_OBCs_on_PE, .true., &
             more="OBCs on PE")
  call check(error, cs%OBC%OBC_pe .and. cs%OBC%u_OBCs_on_PE .and. cs%OBC%v_OBCs_on_PE, .true., more="OBC_pe")
  call check(error, cs%OBC%ke, fx%GV%ke, more="number of layers")
  call check_real(error, cs%OBC%gamma_uv, 0.3, thr=1.0e-15, more="default radiation weight")
  call check_real(error, cs%OBC%rx_max, 1.0, thr=1.0e-15, more="default maximum radiation speed")
  call check_real(error, cs%OBC%silly_u*fx%US%L_T_to_m_s, 7.0, rel=.true., thr=1.0e-14, more="silly velocity")
  call check_real(error, cs%OBC%silly_h*fx%US%Z_to_m, 11.0, rel=.true., thr=1.0e-14, more="silly thickness")
  call end_case(fx, cs)
  call check(error, associated(cs%OBC), .false., more="open_boundary_end releases the open boundaries")
end subroutine test_config

!> The existence of each type of open boundary condition is reported by the query function, as set by the options
!! on the segments: Flather, Orlanski, oblique and gradient segments are open, a specified segment is not open but
!! is specified, and nudging is separate.  A case with only specified segments reports no open or Flather
!! boundaries.
subroutine test_query(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(obc_case) :: cs

  call begin_case(fx, "obc_query_mixed", mixed_segments, cs)
  call check(error, open_boundary_query(cs%OBC, apply_open_OBC=.true.), .true., more="mixed: open")
  call check(error, open_boundary_query(cs%OBC, apply_specified_OBC=.true.), .true., more="mixed: specified")
  call check(error, open_boundary_query(cs%OBC, apply_Flather_OBC=.true.), .true., more="mixed: Flather")
  call check(error, open_boundary_query(cs%OBC, apply_nudged_OBC=.true.), .true., more="mixed: nudged")
  call check(error, open_boundary_query(cs%OBC, needs_ext_seg_data=.true.), .false., more="mixed: no file data")
  call check(error, open_boundary_query(cs%OBC), .false., more="mixed: no options gives false")
  call check(error, cs%OBC%open_u_BCs_exist_globally .and. cs%OBC%open_v_BCs_exist_globally, .true., more="open uv")
  call check(error, cs%OBC%Flather_v_BCs_exist_globally, .true., more="Flather v from segment 3")
  call check(error, cs%OBC%Flather_u_BCs_exist_globally, .false., more="no Flather u")
  call check(error, cs%OBC%specified_v_BCs_exist_globally, .true., more="specified v from segment 3")
  call check(error, cs%OBC%specified_u_BCs_exist_globally, .false., more="no specified u")
  call check(error, cs%OBC%nudged_u_BCs_exist_globally .and. cs%OBC%nudged_v_BCs_exist_globally, .true., &
             more="nudged u from segment 1 and v from segment 4")
  call check(error, cs%OBC%radiation_BCs_exist_globally .and. cs%OBC%oblique_BCs_exist_globally, .true., &
             more="radiation and oblique")
  call end_case(fx, cs)
  call check(error, open_boundary_query(cs%OBC, apply_open_OBC=.true.), .false., more="no open boundary structure")

  call begin_case(fx, "obc_query_specified", [character(len=100) :: 'OBC_NUMBER_OF_SEGMENTS = 1', &
                  'OBC_SEGMENT_001 = "I=4,J=0:N,SIMPLE,SIMPLE_TAN,SIMPLE_GRAD"'], cs)
  call check(error, open_boundary_query(cs%OBC, apply_open_OBC=.true.), .false., more="specified: not open")
  call check(error, open_boundary_query(cs%OBC, apply_specified_OBC=.true.), .true., more="specified: specified")
  call check(error, open_boundary_query(cs%OBC, apply_Flather_OBC=.true.), .false., more="specified: not Flather")
  call check(error, open_boundary_query(cs%OBC, apply_nudged_OBC=.true.), .false., more="specified: not nudged")
  associate (seg => cs%OBC%segment(1))
    call check(error, seg%specified .and. seg%specified_tan .and. seg%specified_grad, .true., more="specified options")
    call check(error, seg%open, .false., more="a specified segment is not open")
    call check(error, allocated(seg%tangential_vel) .and. allocated(seg%tangential_grad), .true., &
               more="specified tangential segments have the tangential arrays")
    call check(error, allocated(seg%rx_norm_rad), .false., more="specified segments have no radiation arrays")
    call check_real(error, seg%Tr_InvLscale_in, -1.0, thr=0.0, more="zero reservoir length scale is the sentinel -1")
  end associate
  call end_case(fx, cs)
end subroutine test_query

!> The obsolete options for the vorticity and strain at the boundaries are converted to the new configuration
!! options, which also select the segment arrays that are allocated, segments given in the reversed order are stored
!! in the reversed order, and the length scales of the reservoirs and the radiation weights are read from their
!! parameters.  The vorticity and strain options are checked for each of their values.
subroutine test_options(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(obc_case) :: cs
  character(len=12), parameter :: names(5) = [character(len=12) :: 'none', 'zero', 'freeslip', 'computed', &
                                              'specified']
  integer, parameter :: vort(5) = [OBC_VORTICITY_NONE, OBC_VORTICITY_ZERO, OBC_VORTICITY_FREESLIP, &
                                   OBC_VORTICITY_COMPUTED, OBC_VORTICITY_SPECIFIED] ! Vorticity configurations
  integer, parameter :: strn(5) = [OBC_STRAIN_NONE, OBC_STRAIN_ZERO, OBC_STRAIN_FREESLIP, &
                                   OBC_STRAIN_COMPUTED, OBC_STRAIN_SPECIFIED] ! Strain configurations
  integer :: n

  do n=1,5
    call begin_case(fx, "obc_vort_"//trim(names(n)), [character(len=100) :: 'OBC_NUMBER_OF_SEGMENTS = 1', &
                    'OBC_SEGMENT_001 = "I=N,J=0:N,GRADIENT"', 'OBC_VORTICITY_CONFIG = '//trim(names(n)), &
                    'OBC_STRAIN_CONFIG = '//trim(names(6-n)), 'OBC_ZERO_BIHARMONIC = True'], cs)
    call check(error, cs%OBC%vorticity_config, vort(n), more="vorticity configuration "//trim(names(n)))
    call check(error, cs%OBC%strain_config, strn(6-n), more="strain configuration "//trim(names(6-n)))
    call check(error, cs%OBC%zero_biharmonic, .true., more="OBC_ZERO_BIHARMONIC")
    call check(error, allocated(cs%OBC%segment(1)%tangential_vel), (vort(n) == OBC_VORTICITY_COMPUTED) .or. &
               (strn(6-n) == OBC_STRAIN_COMPUTED), more="tangential velocity is only needed for computed options "// &
               trim(names(n)))
    call check(error, allocated(cs%OBC%segment(1)%tangential_grad), (vort(n) == OBC_VORTICITY_SPECIFIED) .or. &
               (strn(6-n) == OBC_STRAIN_SPECIFIED), more="tangential gradient is only needed for specified "// &
               "options "//trim(names(n)))
    call end_case(fx, cs)
  enddo

  ! The obsolete options choose the same configurations, and are an error if they conflict.
  call begin_case(fx, "obc_obsolete", [character(len=100) :: 'OBC_NUMBER_OF_SEGMENTS = 1', &
                  'OBC_SEGMENT_001 = "I=N,J=0:N,GRADIENT"', 'OBC_FREESLIP_VORTICITY = False', &
                  'OBC_ZERO_VORTICITY = True', 'OBC_FREESLIP_STRAIN = False', 'OBC_COMPUTED_STRAIN = True'], cs)
  call check(error, cs%OBC%vorticity_config, OBC_VORTICITY_ZERO, more="obsolete zero vorticity")
  call check(error, cs%OBC%strain_config, OBC_STRAIN_COMPUTED, more="obsolete computed strain")
  call end_case(fx, cs)
  call begin_case(fx, "obc_obsolete2", [character(len=100) :: 'OBC_NUMBER_OF_SEGMENTS = 1', &
                  'OBC_SEGMENT_001 = "I=N,J=0:N,GRADIENT"', 'OBC_FREESLIP_VORTICITY = False', &
                  'OBC_SPECIFIED_VORTICITY = True', 'OBC_FREESLIP_STRAIN = False'], cs)
  call check(error, cs%OBC%vorticity_config, OBC_VORTICITY_SPECIFIED, more="obsolete specified vorticity")
  call check(error, cs%OBC%strain_config, OBC_STRAIN_NONE, more="obsolete options with no strain option set")
  call end_case(fx, cs)
  call begin_case(fx, "obc_obsolete3", [character(len=100) :: 'OBC_NUMBER_OF_SEGMENTS = 1', &
                  'OBC_SEGMENT_001 = "I=N,J=0:N,GRADIENT"', 'OBC_FREESLIP_VORTICITY = False', &
                  'OBC_COMPUTED_VORTICITY = True', 'OBC_FREESLIP_STRAIN = True'], cs)
  call check(error, cs%OBC%vorticity_config, OBC_VORTICITY_COMPUTED, more="obsolete computed vorticity")
  call check(error, cs%OBC%strain_config, OBC_STRAIN_FREESLIP, more="obsolete free-slip strain")
  call end_case(fx, cs)

  call begin_case(fx, "obc_obsolete4", [character(len=100) :: 'OBC_NUMBER_OF_SEGMENTS = 1', &
                  'OBC_SEGMENT_001 = "I=N,J=0:N,GRADIENT"', 'OBC_FREESLIP_VORTICITY = True', &
                  'OBC_ZERO_STRAIN = True', 'OBC_FREESLIP_STRAIN = False'], cs)
  call check(error, cs%OBC%vorticity_config, OBC_VORTICITY_FREESLIP, more="obsolete free-slip vorticity")
  call check(error, cs%OBC%strain_config, OBC_STRAIN_ZERO, more="obsolete zero strain")
  call end_case(fx, cs)
  call begin_case(fx, "obc_obsolete5", [character(len=100) :: 'OBC_NUMBER_OF_SEGMENTS = 1', &
                  'OBC_SEGMENT_001 = "I=N,J=0:N,GRADIENT"', 'OBC_FREESLIP_VORTICITY = False', &
                  'OBC_FREESLIP_STRAIN = False', 'OBC_SPECIFIED_STRAIN = True'], cs)
  call check(error, cs%OBC%vorticity_config, OBC_VORTICITY_NONE, more="obsolete options with no vorticity option set")
  call check(error, cs%OBC%strain_config, OBC_STRAIN_SPECIFIED, more="obsolete specified strain")
  call check(error, allocated(cs%OBC%segment(1)%tangential_grad), .true., &
             more="a specified strain needs the tangential gradient")
  call end_case(fx, cs)

  ! The segments are stored in the reverse of the order in which they are given, and the parameters of a segment
  ! are those of the segment number it was given.
  call begin_case(fx, "obc_reverse", [character(len=100) :: 'OBC_NUMBER_OF_SEGMENTS = 2', &
                  'OBC_SEGMENT_001 = "I=0,J=N:0,GRADIENT"', 'OBC_SEGMENT_002 = "I=N,J=0:N,ORLANSKI"', &
                  'OBC_REVERSE_SEGMENT_ORDER = True'], cs)
  call check(error, cs%OBC%reverse_segment_order, .true., more="the order is reversed")
  call check(error, cs%OBC%segment(1)%direction, OBC_DIRECTION_E, more="the second string is stored first")
  call check(error, cs%OBC%segment(1)%radiation, .true., more="the second string is Orlanski")
  call check(error, cs%OBC%segment(2)%direction, OBC_DIRECTION_W, more="the first string is stored second")
  call check(error, cs%OBC%segment(2)%gradient, .true., more="the first string is a gradient")
  call check(error, cs%OBC%segnum_u(8+fx%G%isc-1,3+fx%G%jsc-1), 1, &
        more="the map of the eastern face has the stored segment number")
  call check(error, cs%OBC%segnum_u(fx%G%isc-1,3+fx%G%jsc-1), -2, &
        more="the map of the western face has the stored segment number")
  call end_case(fx, cs)

  ! The radiation parameters and the reservoir length scales are read as given.  A length scale of zero, or a
  ! negative one, is converted to a sentinel or a zero inverse scale.
  call begin_case(fx, "obc_scales", [character(len=100) :: 'OBC_NUMBER_OF_SEGMENTS = 1', &
                  'OBC_SEGMENT_001 = "I=N,J=0:N,ORLANSKI"', 'OBC_RADIATION_MAX = 0.5', 'OBC_RAD_VEL_WT = 0.8', &
                  'OBC_TRACER_RESERVOIR_LENGTH_SCALE_OUT = 2000.0', 'OBC_TRACER_RESERVOIR_LENGTH_SCALE_IN = -1.0', &
                  'RAMP_OBCS = True', 'OBC_RAMP_TIMESCALE = 2.0'], cs)
  call check_real(error, cs%OBC%rx_max, 0.5, thr=1.0e-15, more="OBC_RADIATION_MAX")
  call check_real(error, cs%OBC%gamma_uv, 0.8, thr=1.0e-15, more="OBC_RAD_VEL_WT")
  call check_real(error, cs%OBC%segment(1)%Tr_InvLscale_out*fx%US%m_to_L, 1.0/2000.0, rel=.true., thr=1.0e-14, &
                  more="the inverse length scale of the outflow reservoirs")
  call check_real(error, cs%OBC%segment(1)%Tr_InvLscale_in, 0.0, thr=0.0, &
                  more="a negative length scale is an infinite one, so the inverse is zero")
  call check(error, cs%OBC%ramp, .true., more="ramp is on")
  call check_real(error, cs%OBC%ramp_timescale*fx%US%T_to_s, 2.0*86400.0, rel=.true., thr=1.0e-14, &
                  more="ramp timescale is given in days")
  call end_case(fx, cs)
end subroutine test_options

!> The masks are made consistent with the open boundaries when they are set up: the cells outside the open
!! boundaries are land, and the faces of the open boundaries are not included in the masked coefficients.  Calling
!! the routine again for a closed face removes that face from the open boundary, and resets the areas of the faces
!! of specified boundaries, which are zero in a closed model, to those of the cells next to them.  The
!! bathymetry beyond an open boundary is set to that inside it.
subroutine test_masks(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(obc_case) :: cs
  real, allocatable :: depth(:,:)  ! The bathymetry [Z ~> m]
  real, allocatable :: areaCu(:,:) ! The area of the u-cells [L2 ~> m2]
  real, allocatable :: areaCv(:,:) ! The area of the v-cells [L2 ~> m2]
  integer :: i, j, io, jo

  call begin_case(fx, "obc_masks", mixed_segments, cs)
  io = fx%G%isc - 1 ; jo = fx%G%jsc - 1
  associate (G => cs%dG)
    call check_real_array(error, [(G%mask2dT(io,j+jo), j=1,6)], [(0.0, j=1,6)], more="cells west of the western OBC")
    call check_real_array(error, [(G%mask2dT(9+io,j+jo), j=1,6)], [(0.0, j=1,6)], more="cells east of the eastern OBC")
    call check_real_array(error, [(G%mask2dT(i+io,4+jo), i=1,8)], [(0.0, i=1,8)], &
          more="cells north of the northern OBC")
    call check_real_array(error, [(G%mask2dT(i+io,3+jo), i=1,8)], [(1.0, i=1,8)], more="cells inside the northern OBC")
    call check_real(error, G%mask2dT(4+io,2+jo), 1.0, thr=0.0, more="a cell in the interior is not changed")
    call check_real(error, G%mask2dCv(io,3+jo), 0.0, thr=0.0, more="meridional faces on the outside of the western OBC")
    call check_real(error, G%mask2dCv(9+io,3+jo), 0.0, thr=0.0, more="meridional faces outside of the eastern OBC")
    call check_real(error, G%mask2dCu(io,3+jo), 1.0, thr=0.0, more="the open face of the western boundary stays open")
    call check_real(error, G%OBCmaskCu(io,3+jo), 0.0, thr=0.0, more="no masked term at a western open face")
    call check_real(error, G%OBCmaskCu(8+io,3+jo), 0.0, thr=0.0, more="no masked term at an eastern open face")
    call check_real(error, G%OBCmaskCu(4+io,3+jo), 1.0, thr=0.0, more="the interior has the masked terms")
    call check_real(error, G%IdxCu_OBCmask(io,3+jo), 0.0, thr=0.0, more="no inverse width at a western open face")
    call check_real(error, G%OBCmaskCv(4+io,3+jo), 0.0, thr=0.0, more="no masked term at a northern open face")
    call check_real(error, G%IdyCv_OBCmask(4+io,3+jo), 0.0, thr=0.0, more="no inverse width at a northern open face")
    call check_real(error, G%OBCmaskCv(4+io,2+jo), 1.0, thr=0.0, more="the interior has the masked terms in y")

    ! Close one face of the western boundary, and impose the land mask again
    allocate(areaCu(G%IsdB:G%IedB,G%jsd:G%jed), source=0.0)
    allocate(areaCv(G%isd:G%ied,G%JsdB:G%JedB), source=0.0)
    G%mask2dCu(io,2+jo) = 0.0
    call open_boundary_impose_land_mask(cs%OBC, G, areaCu, areaCv, fx%US)
    call check(error, cs%OBC%segnum_u(io,2+jo), 0, more="a closed face is removed from the western boundary")
    call check(error, cs%OBC%segnum_u(io,3+jo), -1, more="the open faces stay")
    call check(error, count(cs%OBC%segnum_u /= 0), 11, more="eleven faces remain on the zonal boundaries")
    call check(error, cs%OBC%OBC_pe .and. cs%OBC%u_OBCs_on_PE .and. cs%OBC%v_OBCs_on_PE, .true., more="OBCs remain")
    call check_real(error, areaCu(4+io,3+jo), 0.0, thr=0.0, more="the area of an interior face is not set")
  end associate
  deallocate(areaCu, areaCv)
  call end_case(fx, cs)

  ! Specified segments get the areas of their faces from the cell next to them, which here differ by location.
  call begin_case(fx, "obc_masks_spec", [character(len=100) :: 'OBC_NUMBER_OF_SEGMENTS = 4', &
                  'OBC_SEGMENT_001 = "I=4,J=0:N,SIMPLE"', 'OBC_SEGMENT_002 = "I=2,J=N:0,SIMPLE"', &
                  'OBC_SEGMENT_003 = "J=2,I=0:N,SIMPLE"', 'OBC_SEGMENT_004 = "J=5,I=N:0,SIMPLE"'], cs)
  associate (G => cs%dG)
    do j=G%jsd,G%jed ; do i=G%isd,G%ied ; G%areaT(i,j) = 100.0*i + j ; enddo ; enddo
    allocate(areaCu(G%IsdB:G%IedB,G%jsd:G%jed), source=-1.0)
    allocate(areaCv(G%isd:G%ied,G%JsdB:G%JedB), source=-1.0)
    G%mask2dCu(:,:) = 1.0 ; G%mask2dCv(:,:) = 1.0
    call open_boundary_impose_land_mask(cs%OBC, G, areaCu, areaCv, fx%US)
    call check_real(error, areaCu(4+io,3+jo), G%areaT(4+io,3+jo), thr=0.0, more="eastern specified face area")
    call check_real(error, areaCu(2+io,3+jo), G%areaT(3+io,3+jo), thr=0.0, more="western specified face area")
    call check_real(error, areaCv(3+io,2+jo), G%areaT(3+io,3+jo), thr=0.0, more="southern specified face area")
    call check_real(error, areaCv(3+io,5+jo), G%areaT(3+io,5+jo), thr=0.0, more="northern specified face area")
    call check_real(error, areaCu(6+io,3+jo), -1.0, thr=0.0, more="other faces are not changed")
    call check_real(error, G%mask2dT(5+io,3+jo), 0.0, thr=0.0, more="cell east of the eastern boundary is outside")
    call check_real(error, G%mask2dT(2+io,1+jo), 0.0, thr=0.0, more="cell west of the western boundary is outside")
    call check_real(error, G%mask2dCu(4+io,3+jo), 1.0, thr=0.0, more="the face of a specified boundary stays open")

    ! The bathymetry outside of each open boundary is set to the value inside
    allocate(depth(G%isd:G%ied,G%jsd:G%jed))
    do j=G%jsd,G%jed ; do i=G%isd,G%ied ; depth(i,j) = 1000.0 + 10.0*i + j ; enddo ; enddo
    call open_boundary_impose_normal_slope(cs%OBC, G, depth)
    call check_real(error, depth(5+io,3+jo), depth(4+io,3+jo), thr=0.0, more="east of the eastern boundary")
    call check_real(error, depth(2+io,3+jo), depth(3+io,3+jo), thr=0.0, more="west of the western boundary")
    call check_real(error, depth(3+io,2+jo), depth(3+io,3+jo), thr=0.0, more="south of the southern boundary")
    call check_real(error, depth(3+io,6+jo), depth(3+io,5+jo), thr=0.0, more="north of the northern boundary")
    call check_real(error, depth(6+io,3+jo), 1000.0 + 10.0*(6+io) + 3.0 + jo, thr=0.0, more="the depth elsewhere")
  end associate
  call end_case(fx, cs)
  deallocate(areaCu, areaCv, depth)
end subroutine test_masks

!> Zeroing the normal flow sets the velocities on the faces of every segment to zero, applying the normal flow sets
!! them to the velocity of the segments with radiation, oblique or gradient conditions, and the test routines set
!! the values outside of the boundaries to the silly values.  Each acts on only the right faces, found as
!! the rows in the segment ranges.  The segments on the walls of the domain open the wall faces, so they count
!! as segments like any other.
subroutine test_flow_utils(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(obc_case) :: cs
  real, allocatable :: u(:,:,:), v(:,:,:) ! Velocities [L T-1 ~> m s-1]
  real, allocatable :: h(:,:,:) ! Layer thicknesses [H ~> m or kg m-2]
  real :: silly_u, silly_h ! Expected values outside of the open boundaries [L T-1 ~> m s-1], [H ~> m or kg m-2]
  integer :: k, nk, io, jo

  call begin_case(fx, "obc_flow", mixed_segments, cs)
  io = fx%G%isc - 1 ; jo = fx%G%jsc - 1
  associate (G => fx%G)
    nk = fx%GV%ke
    allocate(u(G%IsdB:G%IedB,G%jsd:G%jed,nk), source=1.0)
    allocate(v(G%isd:G%ied,G%JsdB:G%JedB,nk), source=2.0)
    call open_boundary_zero_normal_flow(cs%OBC, G, fx%GV, u, v)
    call check_real(error, sum(u), real(size(u) - 2*6*nk), thr=0.0, more="u is zeroed on 12 zonal segment faces")
    call check_real(error, sum(v), 2.0*real(size(v) - 2*8*nk), thr=0.0, more="v is zeroed on 16 meridional faces")
    call check_real(error, u(io,3+jo,2) + u(8+io,6+jo,5) + v(4+io,3+jo,1) + v(8+io,jo,4), 0.0, thr=0.0, &
                    more="zeroed faces")
    call check_real(error, u(4+io,3+jo,2) + v(4+io,2+jo,2), 3.0, thr=0.0, more="interior faces are not changed")
    call check_real(error, u(io,7+jo,2) + u(io,jo,2), 2.0, thr=0.0, more="faces beyond the ends of a segment")

    ! Applying the normal flow sets the faces of the radiation, oblique and gradient segments, but not those of the
    ! Flather segment.
    u(:,:,:) = 1.0 ; v(:,:,:) = 2.0
    do k=1,nk
      cs%OBC%segment(1)%normal_vel(io,1+jo:6+jo,k) = 10.0 + k
      cs%OBC%segment(2)%normal_vel(8+io,1+jo:6+jo,k) = 20.0 + k
      cs%OBC%segment(3)%normal_vel(1+io:8+io,3+jo,k) = 30.0 + k
      cs%OBC%segment(4)%normal_vel(1+io:8+io,jo,k) = 40.0 + k
    enddo
    call open_boundary_apply_normal_flow(cs%OBC, G, fx%GV, u, v)
    call check_real(error, u(io,4+jo,3), 13.0, thr=0.0, more="the western Orlanski segment sets u")
    call check_real(error, u(8+io,2+jo,5), 25.0, thr=0.0, more="the eastern oblique segment sets u")
    call check_real(error, v(5+io,jo,2), 42.0, thr=0.0, more="the southern gradient segment sets v")
    call check_real(error, v(5+io,3+jo,2), 2.0, thr=0.0, more="the Flather segment does not set v")
    call check_real(error, u(4+io,3+jo,2) + v(4+io,2+jo,2), 3.0, thr=0.0, more="interior faces are not changed")

    ! The silly values outside of the segments
    u(:,:,:) = 1.0 ; v(:,:,:) = 2.0
    call open_boundary_test_extern_uv(G, fx%GV, cs%OBC, u, v)
    silly_u = cs%OBC%silly_u
    call check_real(error, v(9+io,3+jo,2), silly_u, thr=0.0, more="v east of the eastern segment")
    call check_real(error, v(io,6+jo,5), silly_u, thr=0.0, more="v at the corner west of the western segment")
    call check_real(error, u(3+io,4+jo,1), silly_u, thr=0.0, more="u north of the northern segment")
    call check_real(error, u(3+io,jo,1), silly_u, thr=0.0, more="u south of the southern segment")
    call check_real(error, v(4+io,3+jo,2) + u(3+io,3+jo,2), 3.0, thr=0.0, more="values on the segment rows")
    allocate(h(G%isd:G%ied,G%jsd:G%jed,nk), source=5.0)
    call open_boundary_test_extern_h(G, fx%GV, cs%OBC, h)
    silly_h = fx%GV%Z_to_H*cs%OBC%silly_h
    call check_real(error, h(9+io,3+jo,2)*fx%GV%H_to_m, 11.0, rel=.true., thr=1.0e-14, &
          more="h east of the eastern segment")
    call check_real(error, h(io,3+jo,2)*fx%GV%H_to_m, 11.0, rel=.true., thr=1.0e-14, more="h at the western boundary")
    call check_real(error, h(4+io,4+jo,2), silly_h, thr=0.0, more="h north of the northern segment")
    call check_real(error, h(4+io,jo,2), silly_h, thr=0.0, more="h on the southern segment cells")
    call check_real(error, h(4+io,2+jo,2), 5.0, thr=0.0, more="h inside is not changed")
    deallocate(u, v, h)
  end associate
  call end_case(fx, cs)
end subroutine test_flow_utils

!> The parameters for four segments, one on each side of the domain and in the order west, east, south and north,
!! each with the options in opt, with nudging times of 1 and 2 days for inflow and outflow and the radiation weight
!! of the new values set to one, so that the radiation speeds are those of the current step.
function four_segments(opt) result(p)
  character(len=*), intent(in) :: opt !< The options of each segment
  character(len=100) :: p(10) !< The parameter lines

  p = [ character(len=100) :: 'OBC_NUMBER_OF_SEGMENTS = 4', &
        'OBC_SEGMENT_001 = "I=0,J=N:0,'//trim(opt)//'"', 'OBC_SEGMENT_002 = "I=N,J=0:N,'//trim(opt)//'"', &
        'OBC_SEGMENT_003 = "J=0,I=0:N,'//trim(opt)//'"', 'OBC_SEGMENT_004 = "J=N,I=N:0,'//trim(opt)//'"', &
        'OBC_SEGMENT_001_VELOCITY_NUDGING_TIMESCALES = 1.0, 2.0', &
        'OBC_SEGMENT_002_VELOCITY_NUDGING_TIMESCALES = 1.0, 2.0', &
        'OBC_SEGMENT_003_VELOCITY_NUDGING_TIMESCALES = 1.0, 2.0', &
        'OBC_SEGMENT_004_VELOCITY_NUDGING_TIMESCALES = 1.0, 2.0', 'OBC_RAD_VEL_WT = 1.0' ]
end function four_segments

!> The ratio of the change in time to the change in space of the profiles in layer k that the radiation tests
!! use, which is the phase speed in grid points per time step if it is outward and less than one.  The layers
!! have a ratio that is below the limit, above it, inward, zero and small.
real function ratio_in_layer(k)
  integer, intent(in) :: k !< The layer number
  real, parameter :: ratios(5) = [0.5, 3.0, -1.0, 0.0, 0.25] ! The ratios of the layers [nondim]

  ratio_in_layer = ratios(k)
end function ratio_in_layer

!> The radiation weight, in grid points per time step, that follows from the ratio of the time change to the space
!! change: the ratio if it is outward, and at most the maximum, or zero if it is inward or zero.
real function radiation_weight(k)
  integer, intent(in) :: k !< The layer number

  radiation_weight = max(0.0, min(ratio_in_layer(k), 1.0))
end function radiation_weight

!> Set linear profiles of the velocity normal to each of the four segments of four_segments: at the boundary face
!! 3 + k/2 m s-1, at the first face inside the domain 2 + k/10 m s-1 and at the second face this less the
!! space difference of 1 + k/10 m s-1, with the old values at the first face inside the domain chosen so that the
!! change in time is the ratio_in_layer times the change in space.  All values are the same along the segments.
subroutine set_normal_profiles(fx, u_new, u_old, v_new, v_old)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  real, intent(out) :: u_new(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,fx%GV%ke) !< New zonal velocity [L T-1 ~> m s-1]
  real, intent(out) :: u_old(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,fx%GV%ke) !< Old zonal velocity [L T-1 ~> m s-1]
  real, intent(out) :: v_new(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,fx%GV%ke) !< New meridional velocity [L T-1 ~> m s-1]
  real, intent(out) :: v_old(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,fx%GV%ke) !< Old meridional velocity [L T-1 ~> m s-1]
  real :: s, ub, a, d ! The scaling [L T-1 s m-1 ~> 1], and the boundary, first and difference values [m s-1]
  integer :: k, io, jo

  s = fx%US%m_s_to_L_T ; io = fx%G%isc - 1 ; jo = fx%G%jsc - 1
  u_new(:,:,:) = 0.0 ; u_old(:,:,:) = 0.0 ; v_new(:,:,:) = 0.0 ; v_old(:,:,:) = 0.0
  do k=1,fx%GV%ke
    ub = 3.0 + 0.5*k ; a = 2.0 + 0.1*k ; d = 1.0 + 0.1*k
    u_new(8+io,:,k) = s*ub ; u_new(7+io,:,k) = s*a ; u_new(6+io,:,k) = s*(a-d)
    u_old(8+io,:,k) = s*ub ; u_old(7+io,:,k) = s*(a + ratio_in_layer(k)*d) ; u_old(6+io,:,k) = s*(a-d)
    u_new(io,:,k) = s*ub ; u_new(1+io,:,k) = s*a ; u_new(2+io,:,k) = s*(a-d)
    u_old(io,:,k) = s*ub ; u_old(1+io,:,k) = s*(a + ratio_in_layer(k)*d) ; u_old(2+io,:,k) = s*(a-d)
    v_new(:,6+jo,k) = s*ub ; v_new(:,5+jo,k) = s*a ; v_new(:,4+jo,k) = s*(a-d)
    v_old(:,6+jo,k) = s*ub ; v_old(:,5+jo,k) = s*(a + ratio_in_layer(k)*d) ; v_old(:,4+jo,k) = s*(a-d)
    v_new(:,jo,k) = s*ub ; v_new(:,1+jo,k) = s*a ; v_new(:,2+jo,k) = s*(a-d)
    v_old(:,jo,k) = s*ub ; v_old(:,1+jo,k) = s*(a + ratio_in_layer(k)*d) ; v_old(:,2+jo,k) = s*(a-d)
  enddo
end subroutine set_normal_profiles

!> Check the normal velocity on each of the four segments of four_segments against the expected profile in the layers,
!! at every point along the segments.
subroutine check_normal_vel(error, fx, cs, expected, label)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(obc_case),          intent(in) :: cs !< The open boundaries
  real,                    intent(in) :: expected(:) !< The expected velocity in each layer [m s-1]
  character(len=*),        intent(in) :: label !< A description of the case
  character(len=1), parameter :: side(4) = ['W', 'E', 'S', 'N']
  integer :: n, m, io, jo

  io = fx%G%isc - 1 ; jo = fx%G%jsc - 1
  do n=1,4
    associate (seg => cs%OBC%segment(n))
      if (n <= 2) then
        do m=1,6
          call check_real_array(error, seg%normal_vel(seg%HI%IsdB,m+jo,:)*fx%US%L_T_to_m_s, expected, thr=1.0e-12, &
                                more=label//": normal velocity on the "//side(n)//" segment")
        enddo
      else
        do m=1,8
          call check_real_array(error, seg%normal_vel(m+io,seg%HI%JsdB,:)*fx%US%L_T_to_m_s, expected, thr=1.0e-12, &
                                more=label//": normal velocity on the "//side(n)//" segment")
        enddo
      endif
    end associate
  enddo
end subroutine check_normal_vel

!> Orlanski radiation sets the normal velocity at the boundary to the average of the velocity from the barotropic
!! step at the boundary, and the velocity next to the boundary, weighted by the outward phase speed in grid points
!! per step: (u_b + c u_1) / (1 + c) with c = dhdt/dhdx for the changes in time and in space of the first velocity
!! inside the boundary, when the change is outward and c is capped at the maximum of 1.  The phase speed is zero
!! when the change in time and space have opposite signs or one is zero.  For profiles that are uniform along the
!! boundary the oblique radiation reduces to the same expression, with the tangential gradients zero, and for a
!! gradient condition the boundary velocity is the first velocity inside.  A state at rest stays at rest.
!! Each is applied on all four sides of the domain with the same numbers.
subroutine test_radiation_normal(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(obc_case) :: cs
  real, allocatable :: u_new(:,:,:), u_old(:,:,:), v_new(:,:,:), v_old(:,:,:) ! Velocities [L T-1 ~> m s-1]
  real :: expected(5), exp_orl(5), exp_grad(5) ! Expected boundary velocities for three conditions [m s-1]
  real :: c ! The phase speed [nondim]
  integer :: k, n_opt
  character(len=8), parameter :: opts(3) = [character(len=8) :: 'ORLANSKI', 'OBLIQUE', 'GRADIENT']

  do k=1,5
    c = radiation_weight(k)
    exp_orl(k) = ((3.0 + 0.5*k) + c*(2.0 + 0.1*k)) / (1.0 + c)
    exp_grad(k) = 2.0 + 0.1*k
  enddo

  do n_opt=1,3
    call begin_case(fx, "obc_rad_"//trim(opts(n_opt)), four_segments(trim(opts(n_opt))), cs)
    allocate(u_new(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,fx%GV%ke),&
        u_old(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,fx%GV%ke))
    allocate(v_new(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,fx%GV%ke),&
        v_old(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,fx%GV%ke))
    call set_normal_profiles(fx, u_new, u_old, v_new, v_old)
    call radiation_open_bdry_conds(cs%OBC, u_new, u_old, v_new, v_old, fx%G, fx%GV, fx%US, 600.0*fx%US%s_to_T)
    expected = exp_orl ; if (n_opt == 3) expected = exp_grad
    call check_normal_vel(error, fx, cs, expected, trim(opts(n_opt)))
    if (n_opt == 1) then
      ! The stored phase speeds are those of the radiation weights, in each layer and at each point
      call check_real_array(error, cs%OBC%segment(2)%rx_norm_rad(8+fx%G%isc-1,3+fx%G%jsc-1,:), &
                            [(radiation_weight(k), k=1,5)], thr=1.0e-14, more="stored phase speed of the east segment")
      call check_real_array(error, cs%OBC%segment(1)%rx_norm_rad(fx%G%isc-1,5+fx%G%jsc-1,:), &
                            [(radiation_weight(k), k=1,5)], thr=1.0e-14, more="stored phase speed of the west segment")
      call check_real_array(error, cs%OBC%segment(3)%ry_norm_rad(4+fx%G%isc-1,fx%G%jsc-1,:), &
                            [(radiation_weight(k), k=1,5)], thr=1.0e-14, more="stored phase speed of the south segment")
      call check_real_array(error, cs%OBC%segment(4)%ry_norm_rad(4+fx%G%isc-1,6+fx%G%jsc-1,:), &
                            [(radiation_weight(k), k=1,5)], thr=1.0e-14, more="stored phase speed of the north segment")
    endif
    if (n_opt == 2) then
      ! For these profiles the oblique coefficients are the squared space differences and the products with time
      call check_real(error, cs%OBC%segment(2)%cff_normal(8+fx%G%isc-1,3+fx%G%jsc-1,1)*fx%US%L_T_to_m_s**2, &
                      1.1**2, thr=1.0e-12, more="oblique normalization is the squared space difference")
      call check_real(error, cs%OBC%segment(2)%rx_norm_obl(8+fx%G%isc-1,3+fx%G%jsc-1,1)*fx%US%L_T_to_m_s**2, &
                      0.5*1.1**2, thr=1.0e-12, &
                            more="oblique x coefficient is the product of time and space differences")
      call check_real(error, cs%OBC%segment(2)%ry_norm_obl(8+fx%G%isc-1,3+fx%G%jsc-1,1), 0.0, thr=0.0, &
                      more="oblique y coefficient is zero for a profile that is uniform along the boundary")
    endif
    deallocate(u_new, u_old, v_new, v_old)
    call end_case(fx, cs)
  enddo

  ! A state at rest stays at rest
  call begin_case(fx, "obc_rad_rest", four_segments('ORLANSKI'), cs)
  allocate(u_new(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,fx%GV%ke), source=0.0)
  allocate(u_old(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,fx%GV%ke), source=0.0)
  allocate(v_new(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,fx%GV%ke), source=0.0)
  allocate(v_old(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,fx%GV%ke), source=0.0)
  call radiation_open_bdry_conds(cs%OBC, u_new, u_old, v_new, v_old, fx%G, fx%GV, fx%US, 600.0*fx%US%s_to_T)
  call check_normal_vel(error, fx, cs, [(0.0, k=1,5)], "rest")
  call check_real_array(error, cs%OBC%segment(2)%rx_norm_rad(8+fx%G%isc-1,3+fx%G%jsc-1,:), [(0.0, k=1,5)], &
                        more="no phase speed at rest")
  deallocate(u_new, u_old, v_new, v_old)
  call end_case(fx, cs)
end subroutine test_radiation_normal

!> With nudging the boundary velocity is relaxed toward the nudging velocity with the weight dt / (tau + dt), where tau
!! is the inflow timescale if the phase speed is zero or inward, here 1 day, and the outflow timescale otherwise,
!! here 2 days.  For a time step of one day the weights are one half and one third.
subroutine test_radiation_nudged(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(obc_case) :: cs
  real, allocatable :: u_new(:,:,:), u_old(:,:,:), v_new(:,:,:), v_old(:,:,:) ! Velocities [L T-1 ~> m s-1]
  real :: expected(5) ! The expected boundary velocity in each layer [m s-1]
  real :: c, w ! The phase speed [nondim] and the nudging weight [nondim]
  integer :: k, n, n_opt
  character(len=16), parameter :: opts(2) = [character(len=16) :: 'ORLANSKI,NUDGED', 'OBLIQUE,NUDGED']

  do n_opt=1,2
    call begin_case(fx, "obc_nudged_"//opts(n_opt)(1:3), four_segments(trim(opts(n_opt))), cs)
    allocate(u_new(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,fx%GV%ke),&
        u_old(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,fx%GV%ke))
    allocate(v_new(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,fx%GV%ke),&
        v_old(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,fx%GV%ke))
    call set_normal_profiles(fx, u_new, u_old, v_new, v_old)
    do n=1,4
      do k=1,5 ; cs%OBC%segment(n)%nudged_normal_vel(:,:,k) = (5.0 + k)*fx%US%m_s_to_L_T ; enddo
    enddo
    call radiation_open_bdry_conds(cs%OBC, u_new, u_old, v_new, v_old, fx%G, fx%GV, fx%US, 86400.0*fx%US%s_to_T)
    do k=1,5
      c = radiation_weight(k)
      w = 0.5 ; if (c > 0.0) w = 1.0/3.0
      expected(k) = (1.0 - w) * (((3.0 + 0.5*k) + c*(2.0 + 0.1*k)) / (1.0 + c)) + w * (5.0 + k)
    enddo
    call check_normal_vel(error, fx, cs, expected, trim(opts(n_opt)))
    deallocate(u_new, u_old, v_new, v_old)
    call end_case(fx, cs)
  enddo
end subroutine test_radiation_nudged

!> Radiation, and the nudging, of the tangential velocity and its normal gradient use the phase speed of the
!! tangential velocity next to the boundary, with the same expressions as for the normal velocity: the velocity at the
!! boundary is (v_1 + c v_2) / (1 + c) for the first two velocities inside, and the gradient is the gradient at the
!! first face inside, plus c times that at the second, over 1 + c.  For linear profiles that are uniform along the
!! boundary the gradient is the space difference over the grid spacing, with the sign of the direction of x or y, so it
!! is positive on the eastern and northern boundaries and negative on the others, whatever the phase speed.  The
!! nudged values are the mixture of these with the nudging values with the weights of the inflow and outflow times.
!! The profiles are linear because the northern boundary finds the phase speed one row further in than the others.
subroutine test_radiation_tangential(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(obc_case) :: cs
  real, allocatable :: u_new(:,:,:), u_old(:,:,:), v_new(:,:,:), v_old(:,:,:) ! Velocities [L T-1 ~> m s-1]
  real :: s, at, d, c, w ! The scaling, the nearest value, the space difference [m s-1], the phase speed and the weight
  real :: vel(5), grd(5), sgn(4) ! The expected velocity [m s-1] and gradient [s-1], and the sign of the gradient
  integer :: k, n, m, io, jo, n0, n1
  character(len=1), parameter :: side(4) = ['W', 'E', 'S', 'N']

  sgn = [-1.0, 1.0, -1.0, 1.0]
  do n0=1,2
    call begin_case(fx, "obc_tangential_"//side(2*n0-1)//side(2*n0), &
                    four_segments('ORLANSKI,ORLANSKI_TAN,ORLANSKI_GRAD,NUDGED,NUDGED_TAN,NUDGED_GRAD'), cs)
    s = fx%US%m_s_to_L_T ; io = fx%G%isc - 1 ; jo = fx%G%jsc - 1
    allocate(u_new(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,fx%GV%ke), source=0.0)
    allocate(u_old(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,fx%GV%ke), source=0.0)
    allocate(v_new(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,fx%GV%ke), source=0.0)
    allocate(v_old(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,fx%GV%ke), source=0.0)
    do k=1,fx%GV%ke
      at = 4.0 + 0.3*k ; d = 1.0 + 0.1*k
      if (n0 == 1) then
        ! Tangential v in the columns next to the eastern and western boundaries
        v_new(8+io,:,k) = s*at ; v_new(7+io,:,k) = s*(at-d) ; v_new(6+io,:,k) = s*(at-2.0*d)
        v_old(:,:,k) = v_new(:,:,k) ; v_old(8+io,:,k) = s*(at + ratio_in_layer(k)*d)
        v_old(7+io,:,k) = s*(at - d + ratio_in_layer(k)*d)
        v_new(1+io,:,k) = s*at ; v_new(2+io,:,k) = s*(at-d) ; v_new(3+io,:,k) = s*(at-2.0*d)
        v_old(1+io,:,k) = s*(at + ratio_in_layer(k)*d) ; v_old(2+io,:,k) = s*(at - d + ratio_in_layer(k)*d)
      else
        ! Tangential u in the rows next to the northern and southern boundaries
        u_new(:,6+jo,k) = s*at ; u_new(:,5+jo,k) = s*(at-d) ; u_new(:,4+jo,k) = s*(at-2.0*d)
        u_old(:,:,k) = u_new(:,:,k) ; u_old(:,6+jo,k) = s*(at + ratio_in_layer(k)*d)
        u_old(:,5+jo,k) = s*(at - d + ratio_in_layer(k)*d)
        u_new(:,1+jo,k) = s*at ; u_new(:,2+jo,k) = s*(at-d) ; u_new(:,3+jo,k) = s*(at-2.0*d)
        u_old(:,1+jo,k) = s*(at + ratio_in_layer(k)*d) ; u_old(:,2+jo,k) = s*(at - d + ratio_in_layer(k)*d)
      endif
    enddo
    do n=1,4
      do k=1,5
        cs%OBC%segment(n)%nudged_tangential_vel(:,:,k) = (7.0 + k)*s
        cs%OBC%segment(n)%nudged_tangential_grad(:,:,k) = 2.0e-6*(1.0 + k)*fx%US%T_to_s
      enddo
    enddo
    call radiation_open_bdry_conds(cs%OBC, u_new, u_old, v_new, v_old, fx%G, fx%GV, fx%US, 86400.0*fx%US%s_to_T)
    do n=2*n0-1,2*n0
      do k=1,5
        at = 4.0 + 0.3*k ; d = 1.0 + 0.1*k ; c = radiation_weight(k)
        w = 0.5 ; if (c > 0.0) w = 1.0/3.0
        vel(k) = (1.0 - w) * ((at + c*(at-d)) / (1.0 + c)) + w * (7.0 + k)
        grd(k) = (1.0 - w) * (sgn(n) * d / 1.0e5) + w * 2.0e-6*(1.0 + k)
      enddo
      associate (seg => cs%OBC%segment(n))
        do m=0,merge(6, 8, n0 == 1)
          if (n0 == 1) then
            call check_real_array(error, seg%tangential_vel(seg%HI%IsdB,m+jo,:)*fx%US%L_T_to_m_s, vel, thr=1.0e-12, &
                                  more=side(n)//" tangential velocity of nudged radiation")
            call check_real_array(error, seg%tangential_grad(seg%HI%IsdB,m+jo,:)*fx%US%s_to_T, grd, thr=1.0e-17, &
                                  more=side(n)//" tangential gradient of nudged radiation")
          else
            call check_real_array(error, seg%tangential_vel(m+io,seg%HI%JsdB,:)*fx%US%L_T_to_m_s, vel, thr=1.0e-12, &
                                  more=side(n)//" tangential velocity of nudged radiation")
            call check_real_array(error, seg%tangential_grad(m+io,seg%HI%JsdB,:)*fx%US%s_to_T, grd, thr=1.0e-17, &
                                  more=side(n)//" tangential gradient of nudged radiation")
          endif
        enddo
      end associate
    enddo
    deallocate(u_new, u_old, v_new, v_old)
    call end_case(fx, cs)
  enddo
end subroutine test_radiation_tangential

!> Initialize the structures that the model sets up for the open boundaries, in the same order as initialize_MOM:
!! the vertical remapping, the registration of temperature and salinity on the segments, any thickness reservoirs,
!! the restart fields and the allocation of the segment data from the OBC_SEGMENT_nnn_DATA strings.  The temperature
!! and salinity of the interior are 5 + k + i/10 + j/100 degC and 30 + k + i/10 + j/100 ppt for the global indices
!! i and j, and the layers are 200 m thick.
subroutine setup_obc_state(fx, st, name, params)
  type(test_fixture_type), target, intent(inout) :: fx   !< The model setup
  type(obc_state), target, intent(inout) :: st      !< The state to set up
  character(len=*),        intent(in)    :: name    !< The name of the test
  character(len=*),        intent(in)    :: params(:) !< The parameter lines for the test
  type(ocean_OBC_type), pointer :: OBC ! The open boundaries
  integer :: i, j, k, io, jo

  call begin_case(fx, name, params, st%cs)
  OBC => st%cs%OBC
  associate (G => fx%G, GV => fx%GV, US => fx%US)
    io = G%isc - 1 ; jo = G%jsc - 1
    allocate(st%T(G%isd:G%ied,G%jsd:G%jed,GV%ke), st%S(G%isd:G%ied,G%jsd:G%jed,GV%ke))
    allocate(st%h(G%isd:G%ied,G%jsd:G%jed,GV%ke), source=200.0*GV%m_to_H)
    do k=1,GV%ke ; do j=G%jsd,G%jed ; do i=G%isd,G%ied
      st%T(i,j,k) = (5.0 + k + 0.1*(i-io) + 0.01*(j-jo)) * US%degC_to_C
      st%S(i,j,k) = (30.0 + k + 0.1*(i-io) + 0.01*(j-jo)) * US%ppt_to_S
    enddo ; enddo ; enddo
    st%tv%T => st%T ; st%tv%S => st%S
    call tracer_registry_init(fx%PF, st%Reg)
    call register_tracer(st%T, st%Reg, fx%PF, G%HI, GV, name='temp')
    call register_tracer(st%S, st%Reg, fx%PF, G%HI, GV, name='salt')
    call restart_init(fx%PF, st%restart_CS)
    call open_boundary_setup_vert(GV, US, OBC)
    call register_temp_salt_segments(GV, US, OBC, st%Reg, fx%PF)
    if (OBC%use_h_res) call segment_thickness_reservoir_init(GV, US, OBC, fx%PF)
    call open_boundary_register_restarts(G%HI, fx%GV, US, OBC, st%Reg, fx%PF, st%restart_CS, .true.)
    call initialize_segment_data(GV, US, OBC, fx%PF, 0, .true.)
  end associate
end subroutine setup_obc_state

!> Release the structures of a case that was set up by setup_obc_state
subroutine end_obc_state(fx, st)
  type(test_fixture_type), intent(inout) :: fx !< The model setup
  type(obc_state),         intent(inout) :: st !< The state to release

  call restart_end(st%restart_CS)
  call tracer_registry_end(st%Reg)
  deallocate(st%T, st%S, st%h)
  call end_case(fx, st%cs)
end subroutine end_obc_state

!> The data on the segments that are given by value in the parameters are read into the segment arrays with the
!! internal units of each field, and the update of the dynamic data sets the velocities and transports from them.
!! The values are 0.2 m s-1 and an SSH of 0.5 m on the Flather segment on the west, -0.1 m s-1 and a tangential
!! velocity of 0.05 m s-1 on the specified segment on the east, 0.3 m s-1 on the nudged southern segment and
!! a tangential gradient of 1e-5 s-1 on the northern segment.  The thicknesses are 200 m in each of five layers, so the
!! transport per layer through a face is the velocity times 200 m and the 100 km width of the face, and the barotropic
!! velocity of a uniform flow is the velocity.  The temperature and salinity of each segment are the values given.
subroutine test_data_values(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(obc_state), target :: st
  real :: flux_mks ! Conversion from the segment transports to m3 s-1 [m3 s-1 H-1 L-2 T ~> 1]
  type(ocean_OBC_type), pointer :: OBC ! The open boundaries
  integer :: k, m, io, jo

  call setup_obc_state(fx, st, "obc_data", data_segments)
  OBC => st%cs%OBC
  io = fx%G%isc - 1 ; jo = fx%G%jsc - 1
  flux_mks = fx%GV%H_to_m * fx%US%L_to_m**2 * fx%US%s_to_T
  associate (G => fx%G, GV => fx%GV, US => fx%US)
    call check(error, OBC%any_needs_IO_for_data, .false., more="values given in the parameters need no files")
    call check(error, OBC%update_OBC, .true., more="data that is not set by the user is updated")
    call check(error, OBC%segment(1)%num_fields, 13, more="there are thirteen physical fields on a segment")
    call check(error, OBC%segment(1)%field(5)%required .and. OBC%segment(1)%field(1)%required, .true., &
               more="a Flather segment needs the normal velocity and the SSH")
    call check(error, OBC%segment(1)%field(2)%required, .false., &
          more="a Flather segment does not need the tangential velocity")
    call check(error, OBC%segment(1)%field(12)%required .and. OBC%segment(1)%field(13)%required, .true., &
               more="temperature and salinity are needed when they are tracers and the bug is not recovered")
    call check(error, OBC%segment(2)%field(2)%required, .true., &
          more="a specified tangential segment needs the tangential velocity")
    call check(error, OBC%segment(4)%field(3)%required, .false., more="the northern segment needs no DVDX")
    call check(error, OBC%segment(4)%field(4)%required, .true., more="the northern segment needs DUDY")
    call check(error, OBC%segment(3)%field(1)%required, .false., &
          more="a northern or southern segment has no required U")
    call check(error, OBC%segment(3)%field(2)%required, .true., &
          more="the southern nudged segment needs the normal velocity V")
    call check_real(error, OBC%segment(1)%field(1)%value*US%L_T_to_m_s, 0.2, thr=1.0e-15, more="stored value of U")
    call check_real(error, OBC%segment(1)%field(5)%value*US%Z_to_m, 0.5, thr=1.0e-15, more="stored value of SSH")
    call check_real(error, OBC%segment(4)%field(4)%value*US%s_to_T, 1.0e-5, thr=1.0e-19, more="stored value of DUDY")

    call read_OBC_dynamics_data(G, GV, US, OBC, st%tv, st%h, fx%Time)
    call update_OBC_dynamics_data(G, GV, US, OBC, st%h, fx%Time)
    call read_OBC_tracer_data(G, GV, US, OBC, fx%Time, st%h, st%tv)
    call update_OBC_tracer_data(OBC)
    call initialize_OBC_tracer_reservoirs(OBC)

    ! The thicknesses of the target grid are those of the interior
    call check_real_array(error, OBC%segment(1)%dz(io,2+jo,:)*US%Z_to_m, [(200.0, k=1,5)], thr=1.0e-12, &
          more="dz on segment 1")
    call check_real(error, OBC%segment(2)%dZtot(8+io,4+jo)*US%Z_to_m, 1000.0, thr=1.0e-12, &
          more="total depth on segment 2")

    ! The western Flather segment
    associate (seg => OBC%segment(1))
      call check_real_array(error, seg%normal_vel(io,2+jo,:)*US%L_T_to_m_s, [(0.2, k=1,5)], thr=1.0e-14, &
                            more="normal velocity on the west segment")
      call check_real_array(error, seg%normal_trans(io,5+jo,:)*flux_mks, [(0.2*200.0*1.0e5, k=1,5)], thr=1.0e-6, &
                            more="transport on the west segment is u h dy")
      call check_real(error, seg%normal_trans_bt(io,3+jo)*flux_mks, 5.0*0.2*200.0*1.0e5, rel=.true., thr=1.0e-13, &
                      more="barotropic transport on the west segment")
      call check_real(error, seg%normal_vel_bt(io,3+jo)*US%L_T_to_m_s, 0.2, rel=.true., thr=1.0e-13, &
                      more="barotropic velocity on the west segment")
      call check_real(error, seg%Htot(io,3+jo)*GV%H_to_m, 1000.0, rel=.true., thr=1.0e-13, more="total thickness")
      call check_real(error, seg%SSH(io,4+jo)*US%Z_to_m, 0.5, thr=1.0e-14, more="SSH on the west segment")
      call check_real(error, seg%tr_Reg%Tr(1)%t(io,2+jo,3)*US%C_to_degC, 10.0, rel=.true., thr=1.0e-14, &
                      more="temperature given for the west segment")
      call check_real(error, seg%tr_Reg%Tr(2)%t(io,2+jo,3)*US%S_to_ppt, 35.0, rel=.true., thr=1.0e-14, &
                      more="salinity given for the west segment")
      call check_real(error, seg%tr_Reg%Tr(1)%tres(io,2+jo,3)*US%C_to_degC, 10.0, rel=.true., thr=1.0e-14, &
                      more="the reservoir starts from the temperature given")
      call check(error, seg%tr_Reg%Tr(1)%is_initialized, .true., more="the reservoir is marked as initialized")
    end associate

    ! The eastern segment with specified normal and tangential velocities
    associate (seg => OBC%segment(2))
      call check_real_array(error, seg%normal_vel(8+io,1+jo,:)*US%L_T_to_m_s, [(-0.1, k=1,5)], thr=1.0e-14, &
                            more="normal velocity on the east segment")
      call check_real(error, seg%normal_trans_bt(8+io,6+jo)*flux_mks, -5.0*0.1*200.0*1.0e5, rel=.true., thr=1.0e-13, &
                      more="barotropic transport on the east segment")
      do m=0,6
        call check_real_array(error, seg%tangential_vel(8+io,m+jo,:)*US%L_T_to_m_s, [(0.05, k=1,5)], thr=1.0e-14, &
                              more="tangential velocity on the east segment")
      enddo
      call check_real(error, seg%tr_Reg%Tr(2)%t(8+io,2+jo,1)*US%S_to_ppt, 34.0, rel=.true., thr=1.0e-14, &
                      more="salinity given for the east segment")
    end associate

    ! The southern nudged Orlanski segment, whose nudging velocity follows the specified one
    associate (seg => OBC%segment(3))
      call check_real_array(error, seg%normal_vel(4+io,3+jo,:)*US%L_T_to_m_s, [(0.3, k=1,5)], thr=1.0e-14, &
                            more="normal velocity on the south segment")
      call check_real_array(error, seg%nudged_normal_vel(2+io,3+jo,:)*US%L_T_to_m_s, [(0.3, k=1,5)], thr=1.0e-14, &
                            more="nudging velocity on the south segment")
      call check_real(error, seg%normal_trans(5+io,3+jo,2)*flux_mks, 0.3*200.0*1.0e5, rel=.true., thr=1.0e-13, &
                      more="transport on the south segment is v h dx")
      call check_real(error, seg%tr_Reg%Tr(1)%t(5+io,3+jo,4)*US%C_to_degC, 8.0, rel=.true., thr=1.0e-14, &
                      more="temperature given for the south segment")
    end associate

    ! The northern segment with a specified tangential gradient
    associate (seg => OBC%segment(4))
      do m=0,8
        call check_real_array(error, seg%tangential_grad(m+io,6+jo,:)*US%s_to_T, [(1.0e-5, k=1,5)], thr=1.0e-18, &
                              more="tangential gradient on the north segment")
      enddo
      call check_real(error, seg%normal_trans_bt(3+io,6+jo), 0.0, thr=0.0, &
            more="zero normal velocity on the north segment")
      call check_real(error, seg%tr_Reg%Tr(2)%t(3+io,6+jo,5)*US%S_to_ppt, 33.0, rel=.true., thr=1.0e-14, &
                      more="salinity given for the north segment")
    end associate
  end associate
  call end_obc_state(fx, st)
end subroutine test_data_values

!> The velocity fluxes of tracer reservoirs: the flux through the face of a segment in layer k is c(k) times the
!! volume of the cell next to the face over the length scale, with the length scale of the outflow or of the inflow,
!! so that the nondimensional exchange is c(k), positive for outflow, with the layers having 1, -1, 3, -1/2 and 1/4.
real function exchange_in_layer(k)
  integer, intent(in) :: k !< The layer number
  real, parameter :: c(5) = [1.0, -1.0, 3.0, -0.5, 0.25] ! The exchange of each layer [nondim]

  exchange_in_layer = c(k)
end function exchange_in_layer

!> The reservoirs of the tracers at the segments are updated with an implicit step that takes the reservoir toward
!! the interior concentration on outflow and the concentration of the open boundary data on inflow.  With a finite
!! length scale, and an exchange c = flux * time / (volume of the cell), the outflow is
!! (R + c T_int) / (1 + c) and inflow is (R + |c| T_ext) / (1 + |c|) for the reservoir R, so that equal volumes of
!! the reservoir and the interior mix with equal weights.  With a zero length scale the reservoir is replaced by the
!! interior value on outflow, and by the external value on inflow, and with a negative (infinite) length scale it
!! does not change.  The restart arrays hold the reservoirs with the scaling removed, in degC and ppt.
subroutine test_tracer_reservoirs(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(obc_state), target :: st
  type(ocean_OBC_type), pointer :: OBC ! The open boundaries
  real, allocatable :: uhr(:,:,:), vhr(:,:,:) ! The accumulated fluxes [H L2 ~> m3 or kg]
  real :: c, dir, lscale, tres0, t_int, t_ext, expected ! Local values
  real :: text(4,2) ! The external temperature and salinity of each segment [degC] and [ppt]
  integer :: mode, n, m, k, p, io, jo, ii, I0
  character(len=100) :: lines(2)
  character(len=8), parameter :: mode_name(3) = [character(len=8) :: 'finite', 'instant', 'frozen']
  real, parameter :: l_out = 1000.0, l_in = 3000.0 ! The length scales of the outflow and inflow [m]

  text = reshape([10.0, 12.0, 8.0, 9.0, 35.0, 34.0, 36.0, 33.0], [4, 2])
  do mode=1,3
    select case (mode)
      case (1) ; lines = [character(len=100) :: 'OBC_TRACER_RESERVOIR_LENGTH_SCALE_OUT = 1000.0', &
                          'OBC_TRACER_RESERVOIR_LENGTH_SCALE_IN = 3000.0']
      case (2) ; lines = [character(len=100) :: 'OBC_TRACER_RESERVOIR_LENGTH_SCALE_OUT = 0.0', &
                          'OBC_TRACER_RESERVOIR_LENGTH_SCALE_IN = 0.0']
      case (3) ; lines = [character(len=100) :: 'OBC_TRACER_RESERVOIR_LENGTH_SCALE_OUT = -1.0', &
                          'OBC_TRACER_RESERVOIR_LENGTH_SCALE_IN = -1.0']
    end select
    call setup_obc_state(fx, st, "obc_res_"//trim(mode_name(mode)), [character(len=100) :: data_segments, lines])
    OBC => st%cs%OBC
    io = fx%G%isc - 1 ; jo = fx%G%jsc - 1
    associate (G => fx%G, GV => fx%GV, US => fx%US)
      call check(error, OBC%ntr, 2, more=mode_name(mode)//": two tracers are registered")
      call check(error, all(OBC%tracer_x_reservoirs_used) .and. all(OBC%tracer_y_reservoirs_used), .true., &
                 more=mode_name(mode)//": both tracers have reservoirs on both kinds of segment")
      call check(error, allocated(OBC%tres_x) .and. allocated(OBC%tres_y), .true., &
            more=mode_name(mode)//": restart arrays")
      call check(error, associated(OBC%segment(1)%tr_Reg), .true., &
            more=mode_name(mode)//": segment tracers are registered")
      call check(error, OBC%segment(1)%tr_Reg%ntseg, 2, more=mode_name(mode)//": two segment tracers")
      call check(error, trim(OBC%segment(1)%tr_Reg%Tr(2)%name), "salt", &
            more=mode_name(mode)//": the second is salinity")
      call check_real(error, OBC%segment(2)%tr_Reg%Tr(1)%scale, US%degC_to_C, thr=0.0, more="temperature scaling")

      ! Filling from the interior sets the external values and the reservoirs to the values in the cells next to
      ! the faces of the segments
      call fill_temp_salt_segments(G, GV, US, OBC, st%tv)
      call check_real(error, OBC%segment(1)%tr_Reg%Tr(1)%t(io,3+jo,2), st%T(1+io,3+jo,2), thr=0.0, more="T on the west")
      call check_real(error, OBC%segment(2)%tr_Reg%Tr(2)%t(8+io,5+jo,4), st%S(8+io,5+jo,4), thr=0.0, &
            more="S on the east")
      call check_real(error, OBC%segment(3)%tr_Reg%Tr(1)%t(4+io,3+jo,1), st%T(4+io,4+jo,1), thr=0.0, &
            more="T on the south")
      call check_real(error, OBC%segment(4)%tr_Reg%Tr(2)%t(2+io,6+jo,5), st%S(2+io,6+jo,5), thr=0.0, &
            more="S on the north")
      call check_real(error, OBC%segment(1)%tr_Reg%Tr(1)%tres(io,3+jo,2), st%T(1+io,3+jo,2), thr=0.0, &
                      more="an uninitialized reservoir is set to the interior")
      call setup_OBC_tracer_reservoirs(G, GV, OBC)
      call check_real(error, OBC%tres_x(io,3+jo,2,1)*US%degC_to_C, st%T(1+io,3+jo,2), rel=.true., thr=1.0e-14, &
                      more="restart array of the reservoir of temperature on the west")
      call check_real(error, OBC%tres_y(4+io,6+jo,5,2)*US%ppt_to_S, st%S(4+io,6+jo,5), rel=.true., thr=1.0e-14, &
                      more="restart array of the reservoir of salinity on the north")

      ! Read the data, which sets the external values to the given ones, and then initialize the reservoirs
      call read_OBC_dynamics_data(G, GV, US, OBC, st%tv, st%h, fx%Time)
      call read_OBC_tracer_data(G, GV, US, OBC, fx%Time, st%h, st%tv)
      call update_OBC_tracer_data(OBC)
      call initialize_OBC_tracer_reservoirs(OBC)
      call check(error, OBC%segment(4)%tr_Reg%Tr(2)%is_initialized, .true., more="initialized")
      call check_real(error, OBC%segment(4)%tr_Reg%Tr(2)%tres(2+io,6+jo,5)*US%S_to_ppt, 33.0, rel=.true., thr=1.0e-14, &
                      more="the reservoir was set to the external value that the data gives")

      ! Set a different reservoir (20 degC and 40 ppt) and the fluxes, and update
      allocate(uhr(G%IsdB:G%IedB,G%jsd:G%jed,GV%ke), source=0.0)
      allocate(vhr(G%isd:G%ied,G%JsdB:G%JedB,GV%ke), source=0.0)
      do n=1,4
        associate (seg => OBC%segment(n))
          seg%tr_Reg%Tr(1)%tres(:,:,:) = 20.0*US%degC_to_C ; seg%tr_Reg%Tr(2)%tres(:,:,:) = 40.0*US%ppt_to_S
          dir = 1.0 ; if ((seg%direction == OBC_DIRECTION_W) .or. (seg%direction == OBC_DIRECTION_S)) dir = -1.0
          do k=1,GV%ke
            c = exchange_in_layer(k)
            lscale = l_out*US%m_to_L ; if (c < 0.0) lscale = l_in*US%m_to_L
            if (seg%is_E_or_W) then
              ii = seg%HI%isd
              do m=1+jo,6+jo
                uhr(seg%HI%IsdB,m,k) = dir*c*lscale*(st%h(ii,m,k) + GV%H_subroundoff)*G%dyCu(seg%HI%IsdB,m)
              enddo
            else
              ii = seg%HI%jsd
              do m=1+io,8+io
                vhr(m,seg%HI%JsdB,k) = dir*c*lscale*(st%h(m,ii,k) + GV%H_subroundoff)*G%dxCv(m,seg%HI%JsdB)
              enddo
            endif
          enddo
        end associate
      enddo
      call update_segment_tracer_reservoirs(G, GV, uhr, vhr, st%h, OBC, st%Reg)
      do n=1,4 ; do p=1,2 ; do k=1,GV%ke
        associate (seg => OBC%segment(n))
          c = exchange_in_layer(k)
          tres0 = 20.0 ; if (p == 2) tres0 = 40.0
          if (seg%is_E_or_W) then
            I0 = seg%HI%IsdB ; ii = seg%HI%isd ; m = 2 + jo
            t_int = st%T(ii,m,k)*US%C_to_degC ; if (p == 2) t_int = st%S(ii,m,k)*US%S_to_ppt
          else
            I0 = seg%HI%JsdB ; ii = seg%HI%jsd ; m = 3 + io
            t_int = st%T(m,ii,k)*US%C_to_degC ; if (p == 2) t_int = st%S(m,ii,k)*US%S_to_ppt
          endif
          t_ext = text(n,p)
          select case (mode)
            case (1)
              if (c > 0.0) then ; expected = (tres0 + c*t_int) / (1.0 + c)
              else ; expected = (tres0 - c*t_ext) / (1.0 - c) ; endif
            case (2)
              if (c > 0.0) then ; expected = t_int
              else ; expected = t_ext ; endif
            case default
              expected = tres0
          end select
          if (seg%is_E_or_W) then
            call check_real(error, seg%tr_Reg%Tr(p)%tres(I0,m,k)*merge(US%C_to_degC, US%S_to_ppt, p == 1), expected, &
                            rel=.true., thr=1.0e-10, more=mode_name(mode)//": reservoir of an east-west segment")
            call check_real(error, OBC%tres_x(I0,m,k,p), &
                            seg%tr_Reg%Tr(p)%tres(I0,m,k)*merge(US%C_to_degC, US%S_to_ppt, p == 1), rel=.true., &
                            thr=1.0e-14, more=mode_name(mode)//": restart array of east-west reservoirs")
          else
            call check_real(error, seg%tr_Reg%Tr(p)%tres(m,I0,k)*merge(US%C_to_degC, US%S_to_ppt, p == 1), expected, &
                            rel=.true., thr=1.0e-10, more=mode_name(mode)//": reservoir of a north-south segment")
            call check_real(error, OBC%tres_y(m,I0,k,p), &
                            seg%tr_Reg%Tr(p)%tres(m,I0,k)*merge(US%C_to_degC, US%S_to_ppt, p == 1), rel=.true., &
                            thr=1.0e-14, more=mode_name(mode)//": restart array of north-south reservoirs")
          endif
        end associate
      enddo ; enddo ; enddo
      deallocate(uhr, vhr)
    end associate
    call end_obc_state(fx, st)
  enddo
end subroutine test_tracer_reservoirs

!> The ramp factor of the open boundaries grows linearly from zero over the ramping timescale after it is activated,
!! and then ramping is turned off with a factor of one.  With a timescale of 4 days, the factor is 1/4 after one day
!! and 3/4 after three days, and it is exactly one after four days or more.
subroutine test_ramp(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(obc_case) :: cs
  type(time_type) :: t0
  real :: day ! The number of seconds in a day [s]

  call begin_case(fx, "obc_ramp", [character(len=100) :: 'OBC_NUMBER_OF_SEGMENTS = 1', &
      'OBC_SEGMENT_001 = "I=0,J=N:0,SIMPLE"', 'RAMP_OBCS = True', 'OBC_RAMP_TIMESCALE = 4.0'], cs)
  day = 86400.0
  t0 = set_time(0, 10)
  call check(error, cs%OBC%ramp, .true., more="ramping is requested")
  call check_real(error, cs%OBC%ramp_value, 0.0, thr=0.0, more="the ramp factor starts at zero")
  call update_OBC_ramp(t0, cs%OBC, fx%US)
  call check(error, cs%OBC%ramping_is_activated, .false., more="no ramping before it is activated")
  call update_OBC_ramp(t0, cs%OBC, fx%US, activate=.true.)
  call check(error, cs%OBC%ramping_is_activated, .true., more="ramping is activated")
  call check_real(error, cs%OBC%ramp_value, 0.0, thr=1.0e-15, more="the factor is zero when ramping is activated")
  call update_OBC_ramp(t0 + set_time(0, 1), cs%OBC, fx%US)
  call check_real(error, cs%OBC%ramp_value, 0.25, thr=1.0e-14, more="the factor after one of four days")
  call update_OBC_ramp(t0 + set_time(0, 3), cs%OBC, fx%US)
  call check_real(error, cs%OBC%ramp_value, 0.75, thr=1.0e-14, more="the factor after three of four days")
  call check(error, cs%OBC%ramp, .true., more="ramping continues before the timescale")
  call update_OBC_ramp(t0 + set_time(0, 5), cs%OBC, fx%US)
  call check_real(error, cs%OBC%ramp_value, 1.0, thr=0.0, more="the factor after the timescale is one")
  call check(error, cs%OBC%ramp, .false., more="ramping is turned off after the timescale")
  call end_case(fx, cs)
end subroutine test_ramp

!> The halo update of the open boundary arrays and the copying from the restart arrays into the segment arrays.
!! Distinct values 100*k+10*m+(index) are put in the restart arrays of the reservoirs, and the segment reservoirs
!! are expected to hold the same values times the scale of the tracer (degC and ppt in internal units).  With
!! a velocity weight below one, the radiation coefficients saved in the whole-domain arrays are copied to the
!! segments, and a segment that does not radiate is not changed.
subroutine test_copy_restarts(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(obc_state), target :: st
  type(ocean_OBC_type), pointer :: OBC ! The open boundaries
  character(len=100) :: lines(14)
  integer :: k, m, io, jo, i, j, n

  n = 0
  do i=1,size(data_segments)
    if (data_segments(i)(1:14) /= 'OBC_RAD_VEL_WT') then ; n = n + 1 ; lines(n) = data_segments(i) ; endif
  enddo
  call setup_obc_state(fx, st, "obc_copy", [character(len=100) :: lines(1:n), 'OBC_RAD_VEL_WT = 0.5'])
  OBC => st%cs%OBC
  io = fx%G%isc - 1 ; jo = fx%G%jsc - 1
  associate (G => fx%G, GV => fx%GV, US => fx%US)
    call check_real(error, OBC%gamma_uv, 0.5, thr=0.0, more="the velocity weight is below one")
    call fill_temp_salt_segments(G, GV, US, OBC, st%tv)
    call setup_OBC_tracer_reservoirs(G, GV, OBC)
    do m=1,2 ; do k=1,GV%ke
      do j=G%jsd,G%jed ; do i=G%IsdB,G%IedB ; OBC%tres_x(i,j,k,m) = 1000.0*m + 100.0*k + i + 0.01*j ; enddo ; enddo
      do j=G%JsdB,G%JedB ; do i=G%isd,G%ied ; OBC%tres_y(i,j,k,m) = 5000.0*m + 100.0*k + i + 0.01*j ; enddo ; enddo
    enddo ; enddo
    call open_boundary_halo_update(G, OBC)
    call copy_OBC_tracer_reservoirs(OBC)
    do m=1,2 ; do k=1,GV%ke
      call check_real(error, OBC%segment(1)%tr_Reg%Tr(m)%tres(io,3+jo,k) / OBC%segment(1)%tr_Reg%Tr(m)%scale, &
                      1000.0*m + 100.0*k + io + 0.01*(3+jo), rel=.true., thr=1.0e-13, more="west reservoir copied")
      call check_real(error, OBC%segment(2)%tr_Reg%Tr(m)%tres(8+io,5+jo,k) / OBC%segment(2)%tr_Reg%Tr(m)%scale, &
                      1000.0*m + 100.0*k + (8+io) + 0.01*(5+jo), rel=.true., thr=1.0e-13, more="east reservoir copied")
      call check_real(error, OBC%segment(3)%tr_Reg%Tr(m)%tres(4+io,3+jo,k) / OBC%segment(3)%tr_Reg%Tr(m)%scale, &
                      5000.0*m + 100.0*k + (4+io) + 0.01*(3+jo), rel=.true., thr=1.0e-13, more="south reservoir copied")
      call check_real(error, OBC%segment(4)%tr_Reg%Tr(m)%tres(2+io,6+jo,k) / OBC%segment(4)%tr_Reg%Tr(m)%scale, &
                      5000.0*m + 100.0*k + (2+io) + 0.01*(6+jo), rel=.true., thr=1.0e-13, more="north reservoir copied")
    enddo ; enddo

    ! Radiation coefficients: segment 3 (south) is Orlanski
    call check(error, OBC%segment(3)%radiation, .true., more="the southern segment radiates")
    do k=1,GV%ke ; do i=G%isd,G%ied ; OBC%ry_normal(i,3+jo,k) = 0.1*k + 0.01*i ; enddo ; enddo
    OBC%segment(3)%ry_norm_rad(:,:,:) = -9.0
    call copy_OBC_radiation_coefs(OBC)
    do k=1,GV%ke
      call check_real(error, OBC%segment(3)%ry_norm_rad(4+io,3+jo,k), 0.1*k + 0.01*(4+io), thr=1.0e-14, &
                      more="radiation coefficient copied to the south segment")
    enddo
    call check(error, allocated(OBC%segment(1)%rx_norm_rad), .false., &
               more="the west segment has no radiation array as it does not radiate")
  end associate
  call end_obc_state(fx, st)
end subroutine test_copy_restarts

!> A rotation by two quarter turns swaps the western and eastern and the northern and southern directions, mirrors
!! the global indices of the segments across the domain (I -> 8 - I and J -> 6 - J on this 8 by 6 grid), keeps the
!! flags, the nudging timescales and the number of faces, and the maps of the segments are rotated with the arrays.
!! The information is also written out, which exercises the output routines.
subroutine test_rotation(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(obc_case) :: cs
  type(dyn_horgrid_type), pointer :: dG2 => NULL() ! The rotated grid
  type(hor_index_type), target :: HI2 ! The rotated horizontal indices
  type(ocean_OBC_type), pointer :: OBC2 => NULL() ! The rotated open boundaries
  integer, parameter :: rdir(4) = [OBC_DIRECTION_E, OBC_DIRECTION_W, OBC_DIRECTION_S, OBC_DIRECTION_N]
  integer :: n, i, j, io, jo, nbad

  call begin_case(fx, "obc_rotate", mixed_segments, cs)
  io = fx%G%isc - 1 ; jo = fx%G%jsc - 1
  call rotate_hor_index(fx%G%HI, 2, HI2)
  call create_dyn_horgrid(dG2, HI2)
  call clone_MOM_domain(fx%G%Domain, dG2%Domain)
  allocate(OBC2)
  call rotate_OBC_config(cs%OBC, cs%dG, OBC2, dG2, 2)

  call check(error, OBC2%number_of_segments, 4, more="the number of segments is kept")
  do n=1,4
    call check(error, OBC2%segment(n)%direction, rdir(n), &
               more="the direction of each segment is reversed by two turns")
    call check(error, OBC2%segment(n)%direction, rotate_OBC_segment_direction(cs%OBC%segment(n)%direction, 2), &
               more="the direction agrees with rotate_OBC_segment_direction")
    call check(error, rotate_OBC_segment_direction(rotate_OBC_segment_direction(cs%OBC%segment(n)%direction, 1), 3), &
               cs%OBC%segment(n)%direction, more="four quarter turns return the direction")
    call check(error, OBC2%segment(n)%radiation, cs%OBC%segment(n)%radiation, more="radiation flag is kept")
    call check(error, OBC2%segment(n)%nudged_tan, cs%OBC%segment(n)%nudged_tan, more="nudged_tan flag is kept")
    call check(error, OBC2%segment(n)%specified, cs%OBC%segment(n)%specified, more="specified flag is kept")
    call check(error, OBC2%segment(n)%num_fields, cs%OBC%segment(n)%num_fields, more="num_fields is kept")
    call check_real(error, OBC2%segment(n)%Velocity_nudging_timescale_in, &
                    cs%OBC%segment(n)%Velocity_nudging_timescale_in, thr=0.0, more="nudging timescale is kept")
  enddo
  ! West (I=0 for J from 0 to 6) becomes east at I=8
  call check(error, OBC2%segment(1)%Is_obc + dG2%idg_offset, 8, more="west segment moves to I=8")
  call check(error, OBC2%segment(1)%Js_obc + dG2%jdg_offset, 0, more="west segment starts at J=0")
  call check(error, OBC2%segment(1)%Je_obc + dG2%jdg_offset, 6, more="west segment ends at J=6")
  call check(error, OBC2%segment(2)%Is_obc + dG2%idg_offset, 0, more="east segment moves to I=0")
  call check(error, OBC2%segment(3)%Js_obc + dG2%jdg_offset, 3, more="the J=3 segment stays at J=3")
  call check(error, OBC2%segment(4)%Js_obc + dG2%jdg_offset, 6, more="the south segment moves to J=6")

  nbad = 0
  do j=cs%dG%jsd,cs%dG%jed ; do i=cs%dG%IsdB,cs%dG%IedB
    if (abs(OBC2%segnum_u(cs%dG%IsdB+cs%dG%IedB-i, cs%dG%jsd+cs%dG%jed-j)) /= abs(cs%OBC%segnum_u(i,j))) nbad = nbad + 1
  enddo ; enddo
  call check(error, nbad, 0, more="segnum_u is rotated with the arrays")
  nbad = 0
  do j=cs%dG%JsdB,cs%dG%JedB ; do i=cs%dG%isd,cs%dG%ied
    if (abs(OBC2%segnum_v(cs%dG%isd+cs%dG%ied-i, cs%dG%JsdB+cs%dG%JedB-j)) /= abs(cs%OBC%segnum_v(i,j))) nbad = nbad + 1
  enddo ; enddo
  call check(error, nbad, 0, more="segnum_v is rotated with the arrays")
  call check(error, count(OBC2%segnum_u /= 0), count(cs%OBC%segnum_u /= 0), more="the number of u faces is kept")
  call check(error, count(OBC2%segnum_v /= 0), count(cs%OBC%segnum_v /= 0), more="the number of v faces is kept")
  call check(error, OBC2%open_u_BCs_exist_globally, cs%OBC%open_u_BCs_exist_globally, more="open u flag")
  call check(error, OBC2%silly_u, cs%OBC%silly_u, more="silly velocity is kept")

  call open_boundary_end(OBC2)
  call destroy_dyn_horgrid(dG2)
  call end_case(fx, cs)
end subroutine test_rotation

!> The summary of the open boundaries and the checksums of the segment data are written for a case with data.
!! These are only informational output, so only the existence of the data and the lack of failure is tested.
subroutine test_info_output(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(obc_state), target :: st
  type(ocean_OBC_type), pointer :: OBC ! The open boundaries

  call setup_obc_state(fx, st, "obc_info", data_segments)
  OBC => st%cs%OBC
  call read_OBC_dynamics_data(fx%G, fx%GV, fx%US, OBC, st%tv, st%h, fx%Time)
  call update_OBC_dynamics_data(fx%G, fx%GV, fx%US, OBC, st%h, fx%Time)
  call write_OBC_info(OBC, fx%G, fx%GV, fx%US)
  call chksum_OBC_segments(OBC, fx%G, fx%GV, fx%US, fx%GV%ke)
  call check(error, associated(OBC), .true., more="the open boundary structure survives the output")
  call end_obc_state(fx, st)
end subroutine test_info_output

!> With MASK_OUTSIDE_OBCS the cells beyond a segment are removed from the ocean.  A single northern segment along
!! J=3 across the whole (zonally periodic) domain leaves the three southern rows of tracer cells (global j=1 to 3)
!! as ocean and masks the three northern rows (j=4 to 6), whose velocity points are masked also.
subroutine test_mask_outside(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(obc_case) :: cs
  integer :: i, j, io, jo, nin, nout, nbad

  call begin_case(fx, "obc_mask_outside", [character(len=100) :: 'OBC_NUMBER_OF_SEGMENTS = 1', &
      'OBC_SEGMENT_001 = "J=3,I=N:0,SIMPLE"', 'MASK_OUTSIDE_OBCS = True'], cs)
  io = fx%G%isc - 1 ; jo = fx%G%jsc - 1
  nin = 0 ; nout = 0 ; nbad = 0
  do j=cs%dG%jsc,cs%dG%jec ; do i=cs%dG%isc,cs%dG%iec
    if (j-jo <= 3) then
      if (cs%dG%mask2dT(i,j) == 1.0) then ; nin = nin + 1 ; else ; nbad = nbad + 1 ; endif
    else
      if (cs%dG%mask2dT(i,j) == 0.0) then ; nout = nout + 1 ; else ; nbad = nbad + 1 ; endif
    endif
  enddo ; enddo
  call check(error, nin, 24, more="the cells south of the segment stay ocean (8 by 3)")
  call check(error, nout, 24, more="the cells north of the segment are masked (8 by 3)")
  call check(error, nbad, 0, more="no cell is on the wrong side")
  call check_real(error, cs%dG%mask2dCv(4+io,5+jo), 0.0, thr=0.0, more="a v face in the masked region is closed")
  call check_real(error, cs%dG%mask2dCu(4+io,5+jo), 0.0, thr=0.0, more="a u face in the masked region is closed")
  call check_real(error, cs%dG%mask2dCu(4+io,2+jo), 1.0, thr=0.0, more="a u face in the ocean stays open")
  call end_case(fx, cs)
end subroutine test_mask_outside

end module MOM_open_boundary_tests
