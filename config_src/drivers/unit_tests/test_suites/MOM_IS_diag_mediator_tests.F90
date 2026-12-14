! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the diagnostics mediator of the ice shelf, MOM_IS_diag_mediator, which registers and posts the
!! diagnostics of the ice shelf: the axes and their groups, the registration of 2-d, scalar and static fields (with
!! their aliases, conversions and cell methods), posting with and without averaging, with masks and on the
!! computational or the data domain, the file that lists the available diagnostics, and the checksums that are written
!! instead of the diagnostics when DIAG_AS_CHKSUM is set.
!!
!! The driver of the test of the output requests, in its diag_table, every diagnostic that the test registers, apart
!! from the ones named "unrequested".  The output file is read back with the netCDF library, so that the values that
!! were written (with the conversion applied, and with masked points set to the missing value) can be checked.
module MOM_IS_diag_mediator_tests

use MOM_diag_mediator_tests, only : read_var
use MOM_diag_manager_infra, only : diag_manager_set_time_end_infra
use MOM_grid, only : ocean_grid_type
use MOM_IS_diag_mediator, only : diag_ctrl, axes_grp, MOM_IS_diag_mediator_init, MOM_IS_diag_mediator_end
use MOM_IS_diag_mediator, only : MOM_IS_diag_mediator_infrastructure_init, set_IS_axes_info
use MOM_IS_diag_mediator, only : register_MOM_IS_diag_field, register_MOM_IS_static_field
use MOM_IS_diag_mediator, only : register_MOM_IS_scalar_field, post_IS_data, enable_averaging, enable_averages
use MOM_IS_diag_mediator, only : disable_averaging, query_averaging_enabled, get_diag_time_end
use MOM_IS_diag_mediator, only : MOM_IS_diag_mediator_close_registration, define_axes_group, diag_register_area_ids
use MOM_IS_diag_mediator, only : found_in_diagtable, set_IS_diag_mediator_grid, diag_masks_set
use MOM_IS_diag_mediator, only : MOM_IS_diag_send_complete
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, fail, remove_file
use MOM_time_manager, only : time_type, set_time, operator(==)
use netcdf, only : nf90_open, nf90_close, nf90_inq_varid, nf90_get_att, nf90_noerr, nf90_nowrite
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, collect_chksum_tests

integer, parameter :: post_secs = 172800 !< The time of the posts, the end of the first output interval [s]
real, parameter :: huge_val = 1.0e19 !< Any value larger than this in the output file is a missing value [a]

contains

!> Collect the tests
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("axes, masks and averaging controls", test_axes_averaging), &
    new_unittest("registration, posting and written output", test_output) ]
end subroutine collect_tests

!> Collect the test of the diagnostics that are written as checksums, which has to run in a program of its own
subroutine collect_chksum_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("diagnostics as checksums", test_chksums) ]
end subroutine collect_chksum_tests

!> Set up the diagnostics mediator of the ice shelf for a fixture, as the ice shelf does.
subroutine setup_diag(fx, name, extra, diag)
  type(test_fixture_type), target, intent(inout) :: fx !< The model setup
  character(len=*),        intent(in)    :: name  !< A name for the test
  character(len=*),        intent(in)    :: extra(:) !< Extra lines of MOM_input text
  type(diag_ctrl), pointer :: diag !< The diagnostic control structure that is allocated and set up

  call test_fixture_init(fx, name, extra)
  call MOM_IS_diag_mediator_infrastructure_init()
  allocate(diag)
  call MOM_IS_diag_mediator_init(fx%G, fx%US, fx%PF, diag, component='MOM_IceShelf_'//name)
  call set_IS_axes_info(fx%G, diag)
end subroutine setup_diag

!> A value that depends on the position and a base value [a]
real function fval(i, j, base)
  integer, intent(in) :: i    !< The i-index
  integer, intent(in) :: j    !< The j-index
  real,    intent(in) :: base !< A base value that distinguishes the diagnostics [a]

  fval = base + 10.0*real(j) + real(i)
end function fval

!> The axes groups of the diagnostics are for the right kinds of points and have the right masks and cell methods,
!! a group of one axis can be defined for scalars but not given cell methods, the area of the cells can be attached to
!! the groups, the extents of the arrays that are posted can be set again from the grid, and the controls of
!! averaging give back what was set: the interval and end time of enable_averaging, the interval of enable_averages
!! in internal time units, converted with the unit scaling if there is one and with an explicit factor otherwise.
subroutine test_axes_averaging(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(diag_ctrl), pointer :: diag => NULL() ! The diagnostic control structure of the ice shelf
  type(axes_grp) :: one, two ! Axes groups that the test defines
  type(time_type) :: t_end, t_got ! The end times of an averaging interval
  real :: dt_got ! The averaging interval that is reported [s]
  integer :: id_t ! The handle of a diagnostic that is not requested
  integer :: i, j, nmask
  logical :: exists ! True if a file exists

  call setup_diag(fx, "isdm_axes", [character(len=60) :: 'DENSITY_ICE = 900.0'], diag)

  call check(error, diag%axesT1%rank, 2, more="axes: tracer axes have two dimensions")
  call check(error, diag%axesNull%rank, 1, more="axes: the scalar axes have one dimension")
  call check(error, diag%axesT1%is_h_point .and. (.not.diag%axesT1%is_q_point), more="axes: T is an h-point group")
  call check(error, diag%axesB1%is_q_point .and. (.not.diag%axesB1%is_h_point), more="axes: B is a q-point group")
  call check(error, diag%axesCu1%is_u_point .and. (.not.diag%axesCu1%is_v_point), more="axes: Cu is a u-point group")
  call check(error, diag%axesCv1%is_v_point .and. (.not.diag%axesCv1%is_u_point), more="axes: Cv is a v-point group")
  call check(error, trim(diag%axesT1%x_cell_method) == 'mean', more="axes: T is a mean in x")
  call check(error, trim(diag%axesB1%y_cell_method) == 'point', more="axes: B is a point in y")
  call check(error, trim(diag%axesCu1%x_cell_method) == 'point', more="axes: Cu is a point in x")
  call check(error, trim(diag%axesCu1%y_cell_method) == 'mean', more="axes: Cu is a mean in y")
  call check(error, trim(diag%axesCv1%x_cell_method) == 'mean', more="axes: Cv is a mean in x")
  call check(error, trim(diag%axesCv1%y_cell_method) == 'point', more="axes: Cv is a point in y")
  call check(error, associated(diag%axesT1%mask2d, fx%G%mask2dT), more="axes: the T mask is the grid mask")
  call check(error, associated(diag%axesB1%mask2d, fx%G%mask2dBu), more="axes: the B mask is the grid mask")
  call check(error, associated(diag%axesCu1%mask2d, fx%G%mask2dCu), more="axes: the Cu mask is the grid mask")
  call check(error, associated(diag%axesCv1%mask2d, fx%G%mask2dCv), more="axes: the Cv mask is the grid mask")
  call check(error, associated(diag%axesT1%mask2d_comp), more="axes: the T axes have a mask on the computational grid")
  call check(error, associated(diag%axesB1%mask2d_comp), .false., &
             more="axes: only the T axes have the mask of the computational domain")
  nmask = 0
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    if (diag%mask2dT_comp(i,j) /= fx%G%mask2dT(i,j)) nmask = nmask + 1
  enddo ; enddo
  call check(error, nmask, 0, more="axes: the mask of the computational domain is the interior of the grid mask")
  call check_real(error, diag%missing_value, -1.0e34, more="axes: the default missing value", thr=1.0e20)
  call check(error, diag%index_space_axes, .false., more="axes: the axes are not in index space by default")

  ! A group of one axis, for scalars, and a group of two axes with cell methods
  call define_axes_group(diag, [diag%axesT1%handles(1)], one)
  call check(error, one%rank, 1, more="axes: a group of one axis has rank 1")
  call check(error, associated(one%mask2d), .false., more="axes: a group of one axis has no mask")
  call define_axes_group(diag, [diag%axesT1%handles(1), diag%axesB1%handles(2)], two, x_cell_method='sum', &
                         y_cell_method='mean', is_q_point=.true.)
  call check(error, two%rank, 2, more="axes: a group of two axes has rank 2")
  call check(error, trim(two%x_cell_method) == 'sum', more="axes: the cell method in x that is given is kept")
  call check(error, associated(two%mask2d, fx%G%mask2dBu), more="axes: a q-point group has the q mask")
  call check(error, len_trim(two%id) > 0, more="axes: the group has an identifying string")
  call check(error, trim(two%id) /= trim(diag%axesT1%id), more="axes: the string of a different group is different")

  ! A diagnostic that is not requested has no id, and no area is attached to the axes unless it is asked for
  id_t = register_MOM_IS_diag_field('ice_shelf_model', 'isdm_ax_unrequested', diag%axesT1, fx%Time, 'Area', 'm2')
  call check(error, id_t > 0, .false., more="registration: an unrequested diagnostic has the id -1")
  call check(error, diag%axesT1%id_area, -1, more="area: no area is attached to the axes at first")

  ! The extents that are used for posting follow the grid
  diag%is = 1 ; diag%ie = 1 ; diag%js = 1 ; diag%je = 1
  call set_IS_diag_mediator_grid(fx%G, diag)
  call check(error, diag%is, fx%G%isc - (fx%G%isd-1), more="grid: the first computational i-index in the arrays")
  call check(error, diag%ie, fx%G%iec - (fx%G%isd-1), more="grid: the last computational i-index in the arrays")
  call check(error, diag%js, fx%G%jsc - (fx%G%jsd-1), more="grid: the first computational j-index in the arrays")
  call check(error, diag%je, fx%G%jec - (fx%G%jsd-1), more="grid: the last computational j-index in the arrays")
  call check(error, diag%isd, fx%G%isd, more="grid: the first data domain i-index")
  call check(error, diag%jed, fx%G%jed, more="grid: the last data domain j-index")

  ! The masks can be set again with another missing value
  call diag_masks_set(fx%G, -999.0, diag)
  call check_real(error, diag%missing_value, -999.0, more="masks: the missing value is changed")

  ! Averaging controls
  t_end = set_time(3600)
  call check(error, query_averaging_enabled(diag), .false., more="averaging: it is not enabled at first")
  call enable_averaging(1800.0, t_end, diag)
  call check(error, query_averaging_enabled(diag, dt_got, t_got), .true., more="averaging: enable_averaging enables it")
  call check_real(error, dt_got, 1800.0, more="averaging: the interval is reported in seconds")
  call check(error, t_got == t_end, more="averaging: the end time is reported")
  call check(error, get_diag_time_end(diag) == t_end, more="averaging: the end time of the diagnostics")
  call disable_averaging(diag)
  call check(error, query_averaging_enabled(diag, dt_got), .false., more="averaging: disabling stops it")
  call check_real(error, dt_got, 0.0, more="averaging: disabling zeroes the interval")
  call enable_averages(2.0, t_end, diag, T_to_s=900.0)
  call check(error, query_averaging_enabled(diag, dt_got), .true., more="averaging: enable_averages enables it")
  call check_real(error, dt_got, 1800.0, more="averaging: the factor to seconds is used when it is given")
  call enable_averages(2.0 * fx%US%s_to_T, t_end, diag)
  call check(error, query_averaging_enabled(diag, dt_got), .true., more="averaging: enable_averages with the units")
  call check_real(error, dt_got, 2.0, thr=1.0e-12, more="averaging: the unit scaling converts the interval to seconds")
  diag%US => NULL()
  call enable_averages(7.0, t_end, diag)
  call check_real(error, diag%time_int, 7.0, more="averaging: the interval is used as it is without any scaling")
  call disable_averaging(diag)

  call MOM_IS_diag_mediator_close_registration(diag)
  call MOM_IS_diag_mediator_end(diag)
  deallocate(diag)
  call remove_file("MOM_IceShelf_isdm_axes.available_diags")

  ! Without a component name the list of available diagnostics has a name with the number of the processor, and the
  ! directory for the file can be given.
  allocate(diag)
  call MOM_IS_diag_mediator_init(fx%G, fx%US, fx%PF, diag, doc_file_dir=".")
  call MOM_IS_diag_mediator_end(diag)
  deallocate(diag)
  inquire(file="MOM_IS.available_diags.000000", exist=exists)
  call check(error, exists, more="init: the list of available diagnostics is named for the processor")
  call remove_file("MOM_IS.available_diags.000000")
  call test_fixture_end(fx)
end subroutine test_axes_averaging

!> Diagnostics are registered on every axes group, with aliases, conversions and cell methods, posted in many ways, and
!! the file that the diagnostics manager writes is read back.  The values in the file are those that were posted times
!! the conversion factor, at the points of the interior of the grid, and the missing value at the points that the mask
!! (the grid mask, or the mask that is posted) excludes.  Fields that were posted with averaging disabled are not
!! sent.  The list of available diagnostics says which of the diagnostics are used, with their descriptions.
subroutine test_output(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(diag_ctrl), pointer :: diag => NULL() ! The diagnostic control structure of the ice shelf
  type(ocean_grid_type), pointer :: G => NULL() ! The grid
  real, allocatable :: aT(:,:), aB(:,:), aCu(:,:), aCv(:,:), aTc(:,:), mask_T(:,:), aT_copy(:,:) ! Fields [a]
  real, allocatable :: ones_B(:,:) ! A mask of ones on the corner points [nondim]
  real, allocatable :: aBc(:,:) ! A corner field on the computational domain [a]
  real, allocatable :: aT_miss(:,:) ! A field with a missing value [a]
  type(axes_grp) :: custom ! An axes group that the mediator does not define
  integer :: id_Bc, id_static_m, id_scalar_x, id_static_x, id_custom, id_miss, id_scalar_xu, id_static_xu
  integer :: id_T, id_B, id_Cu, id_Cv, id_Tc, id_conv, id_mask, id_scalar, id_scalar_ax, id_static, id_static_c
  integer :: id_noop, id_unreq, id_area_t, id_area_q, id_cm, id_sum, id_zero, id_zero_s
  integer :: ncid, ierr, i, j, n
  logical :: found, obsolete_found
  type(time_type) :: t_post
  character(len=200) :: attr, line
  character(len=200), allocatable :: lines(:)
  integer :: u, ios

  G => NULL()
  call setup_diag(fx, "isdm_output", [character(len=60) :: 'DENSITY_ICE = 900.0'], diag)
  G => fx%G
  t_post = set_time(post_secs)
  allocate(aT(G%isd:G%ied, G%jsd:G%jed), aB(G%IsdB:G%IedB, G%JsdB:G%JedB))
  allocate(aCu(G%IsdB:G%IedB, G%jsd:G%jed), aCv(G%isd:G%ied, G%JsdB:G%JedB))
  allocate(aTc(G%isc:G%iec, G%jsc:G%jec), mask_T(G%isd:G%ied, G%jsd:G%jed))
  do j=G%jsd,G%jed ; do i=G%isd,G%ied ; aT(i,j) = fval(i, j, 100.0) ; enddo ; enddo
  do j=G%JsdB,G%JedB ; do i=G%IsdB,G%IedB ; aB(i,j) = fval(i, j, 200.0) ; enddo ; enddo
  do j=G%jsd,G%jed ; do i=G%IsdB,G%IedB ; aCu(i,j) = fval(i, j, 300.0) ; enddo ; enddo
  do j=G%JsdB,G%JedB ; do i=G%isd,G%ied ; aCv(i,j) = fval(i, j, 400.0) ; enddo ; enddo
  do j=G%jsc,G%jec ; do i=G%isc,G%iec ; aTc(i,j) = fval(i, j, 500.0) ; enddo ; enddo
  mask_T(:,:) = 1.0 ; mask_T(G%isc+1,G%jsc+1) = 0.0
  allocate(ones_B(G%IsdB:G%IedB, G%JsdB:G%JedB), source=1.0)
  allocate(aBc(G%IscB:G%IecB, G%JscB:G%JecB), aT_miss(G%isd:G%ied, G%jsd:G%jed))
  do j=G%JscB,G%JecB ; do i=G%IscB,G%IecB ; aBc(i,j) = fval(i, j, 600.0) ; enddo ; enddo
  aT_miss(:,:) = aT ; aT_miss(G%isc+2,G%jsc) = diag%missing_value
  aT_copy = aT

  ! The areas of the cells are diagnostics that the other ones refer to.
  id_area_t = register_MOM_IS_diag_field('ice_shelf_model', 'isdm_area_t', diag%axesT1, fx%Time, 'Area of cells', 'm2')
  id_area_q = register_MOM_IS_diag_field('ice_shelf_model', 'isdm_area_q', diag%axesB1, fx%Time, &
                                         'Area of corners', 'm2')
  call check(error, (id_area_t > 0) .and. (id_area_q > 0), more="registration: the area diagnostics are requested")
  call diag_register_area_ids(diag, id_area_t, id_area_q)
  call check(error, diag%axesT1%id_area > 0, more="area: the area of the cells is attached to the T axes")
  call check(error, diag%axesB1%id_area > 0, more="area: the area of the corners is attached to the B axes")

  id_T = register_MOM_IS_diag_field('ice_shelf_model', 'isdm_T', diag%axesT1, fx%Time, 'A field at tracer points', &
                                    'm', conversion=2.0, standard_name='isdm_standard_T')
  id_B = register_MOM_IS_diag_field('ice_shelf_model', 'isdm_B', diag%axesB1, fx%Time, 'A field at corners', 'm', &
                                    conversion=3.0)
  id_Cu = register_MOM_IS_diag_field('ice_shelf_model', 'isdm_Cu', diag%axesCu1, fx%Time, 'A field at u points', &
                                     'm', conversion=4.0)
  id_Cv = register_MOM_IS_diag_field('ice_shelf_model', 'isdm_Cv', diag%axesCv1, fx%Time, 'A field at v points', &
                                     'm', conversion=5.0)
  id_Tc = register_MOM_IS_diag_field('ice_shelf_model', 'isdm_Tc', diag%axesT1, fx%Time, 'A computational-domain ' // &
                                     'field with an alias', 'm', cmor_field_name='isdm_Tc_cmor', &
                                     cmor_long_name='The alias', cmor_units='cm', cmor_standard_name='isdm_alias', &
                                     conversion=1.5)
  id_conv = register_MOM_IS_diag_field('ice_shelf_model', 'isdm_conv', diag%axesT1, fx%Time, 'A field with the ' // &
                                       'default conversion', 'm', missing_value=-77.0)
  id_mask = register_MOM_IS_diag_field('ice_shelf_model', 'isdm_mask', diag%axesT1, fx%Time, 'A masked field', 'm')
  id_noop = register_MOM_IS_diag_field('ice_shelf_model', 'isdm_noop', diag%axesT1, fx%Time, 'Not posted', 'm')
  id_cm = register_MOM_IS_diag_field('ice_shelf_model', 'isdm_cm', diag%axesCu1, fx%Time, 'Cell methods that ' // &
                                     'are given', 'm', cell_methods='area: mean time: point')
  id_sum = register_MOM_IS_diag_field('ice_shelf_model', 'isdm_sum', diag%axesCv1, fx%Time, 'Sums over cells', &
                                      'm', x_cell_method='sum', y_cell_method='sum', interp_method='none')
  id_zero = register_MOM_IS_diag_field('ice_shelf_model', 'isdm_nomethods', diag%axesCv1, fx%Time, 'No cell ' // &
                                       'methods', 'm', x_cell_method='', y_cell_method='')
  id_Bc = register_MOM_IS_diag_field('ice_shelf_model', 'isdm_Bc', diag%axesB1, fx%Time, 'A corner field on the ' // &
                                     'computational domain', 'm')
  id_miss = register_MOM_IS_diag_field('ice_shelf_model', 'isdm_miss', diag%axesT1, fx%Time, 'A field with a ' // &
                                       'point that is missing', 'm', conversion=2.0)
  call define_axes_group(diag, [diag%axesT1%handles(1), diag%axesT1%handles(2)], custom, x_cell_method='mean', &
                         y_cell_method='mean', is_h_point=.true.)
  id_custom = register_MOM_IS_diag_field('ice_shelf_model', 'isdm_custom', custom, fx%Time, 'On a group of axes ' // &
                                         'that is not one of the standard ones', 'm')
  id_unreq = register_MOM_IS_diag_field('ice_shelf_model', 'isdm_unrequested', diag%axesT1, fx%Time, &
                                        'Not requested', 'm', cmor_field_name='isdm_unrequested_cmor')
  id_scalar = register_MOM_IS_scalar_field('ice_shelf_model', 'isdm_scalar', fx%Time, diag, 'A scalar', 'm', &
                                           cmor_field_name='isdm_scalar_c', conversion=6.0)
  id_scalar_ax = register_MOM_IS_scalar_field('ice_shelf_model', 'isdm_scalar_ax', diag%axesNull, fx%Time, &
                                              'A scalar from axes', 'm')
  id_zero_s = register_MOM_IS_scalar_field('ice_shelf_model', 'isdm_scalar_unrequested', fx%Time, diag, &
                                           'Not requested', 'm', cmor_field_name='isdm_scalar_unrequested_c')
  id_static = register_MOM_IS_static_field('ice_shelf_model', 'isdm_static', diag%axesT1, 'A static field', 'm', &
                                           cmor_field_name='isdm_static_c', conversion=7.0, x_cell_method='mean', &
                                           y_cell_method='mean', area_cell_method='mean')
  id_static_m = register_MOM_IS_static_field('ice_shelf_model', 'isdm_static_mask', diag%axesT1, 'A masked static ' // &
                                             'field', 'm')
  ! The diagnostics for which only the alias is requested
  id_scalar_xu = register_MOM_IS_scalar_field('ice_shelf_model', 'isdm_scalar_x', fx%Time, diag, 'Only the alias', &
                                              'm', cmor_field_name='isdm_scalar_xc')
  id_static_xu = register_MOM_IS_static_field('ice_shelf_model', 'isdm_static_x', diag%axesT1, 'Only the alias', &
                                              'm', cmor_field_name='isdm_static_xc')
  id_scalar_x = id_scalar_xu ; id_static_x = id_static_xu
  id_static_c = register_MOM_IS_static_field('ice_shelf_model', 'isdm_static_plain', diag%axesB1, &
                                             'A static field at corners', 'm')
  call check(error, all([id_T, id_B, id_Cu, id_Cv, id_Tc, id_conv, id_mask, id_noop, id_cm, id_sum, id_zero, &
                         id_scalar, id_scalar_ax, id_static, id_static_c] > 0), &
             more="registration: every requested diagnostic has a positive id")
  call check(error, (id_unreq <= 0) .and. (id_zero_s <= 0), more="registration: unrequested diagnostics have no id")
  call check(error, id_T /= id_B, more="registration: different diagnostics have different ids")
  call check(error, all([id_Bc, id_miss, id_custom, id_static_m, id_scalar_x, id_static_x] > 0), &
             more="registration: the diagnostics with another set of axes, and with only an alias requested, have ids")

  ! The diagnostics that were requested in the diag_table are found there, and the others are not
  obsolete_found = found_in_diagtable(diag, 'isdm_obsolete')
  found = found_in_diagtable(diag, 'isdm_not_in_the_table')
  call check(error, obsolete_found, .true., more="found_in_diagtable: a name in the diag_table is found")
  call check(error, found, .false., more="found_in_diagtable: a name that is not in the diag_table is not found")

  call MOM_IS_diag_mediator_close_registration(diag)

  ! Posts: the static fields are always sent, the others only with averaging
  call post_IS_data(id_static, aT, diag, is_static=.true.)
  call post_IS_data(id_static_c, aB, diag, is_static=.true.)
  call post_IS_data(id_static_m, aT, diag, is_static=.true., mask=mask_T)
  call post_IS_data(id_static_x, aT, diag, is_static=.true.)
  call post_IS_data(id_noop, aT, diag)   ! Not sent, as averaging is not enabled
  call post_IS_data(id_scalar, 1.0, diag)  ! Not sent either
  call enable_averaging(86400.0, t_post, diag)
  call post_IS_data(id_T, aT, diag)
  call post_IS_data(id_B, aB, diag)
  call post_IS_data(id_Cu, aCu, diag)
  call post_IS_data(id_Cv, aCv, diag)
  call post_IS_data(id_Tc, aTc, diag)
  call post_IS_data(id_conv, aT, diag)
  call post_IS_data(id_mask, aT, diag, mask=mask_T)
  call post_IS_data(id_cm, aCu, diag)
  call post_IS_data(id_sum, aCv, diag)
  call post_IS_data(id_zero, aCv, diag)
  call post_IS_data(id_scalar, 1.25, diag)
  call post_IS_data(id_scalar_ax, 2.5, diag)
  call post_IS_data(id_scalar_x, 4.0, diag)
  call post_IS_data(id_Bc, aBc, diag)
  call post_IS_data(id_miss, aT_miss, diag)
  call post_IS_data(id_custom, aT, diag)
  call diag_manager_set_time_end_infra(t_post)
  call MOM_IS_diag_send_complete()
  call disable_averaging(diag)
  call check(error, count(aT /= aT_copy), 0, more="posting does not change the array that is posted")

  ! The list of available diagnostics is a text file, written when the diagnostics are registered
  allocate(lines(400)) ; n = 0
  call MOM_IS_diag_mediator_end(diag)
  open(newunit=u, file="MOM_IceShelf_isdm_output.available_diags", status='old', action='read', iostat=ios)
  call check(error, ios, 0, more="the list of available diagnostics can be opened")
  if (ios == 0) then
    do
      read(u, '(a)', iostat=ios) line
      if (ios /= 0) exit
      n = n + 1 ; lines(n) = line
    enddo
    close(u)
  endif
  call check(error, any(index(lines(1:n), '"isdm_T"  [Used]') > 0), more="available: a requested diagnostic is used")
  call check(error, any(index(lines(1:n), '"isdm_unrequested"  [Unused]') > 0), &
             more="available: a diagnostic that is not requested is unused")
  call check(error, any(index(lines(1:n), '"isdm_scalar"  [Used]') > 0), more="available: a scalar is listed")
  call check(error, any(index(lines(1:n), '"isdm_static"  [Used]') > 0), more="available: a static field is listed")
  call check(error, any(index(lines(1:n), 'variants: {isdm_Tc,isdm_Tc_cmor}') > 0), &
             more="available: the alias of a diagnostic is listed as a variant")
  call check(error, any(index(lines(1:n), 'dimensions: xh, yh') > 0), more="available: the dimensions of a 2-d field")
  call check(error, any(index(lines(1:n), 'dimensions: xq, yh') > 0), more="available: the dimensions at u points")
  call check(error, any(index(lines(1:n), 'dimensions: scalar') > 0), more="available: the dimensions of a scalar")
  call check(error, any(index(lines(1:n), 'standard_name: isdm_standard_T') > 0), &
             more="available: the standard name of a diagnostic")
  call check(error, any(index(lines(1:n), 'units: m2') > 0), more="available: the units of a diagnostic")
  call check(error, any(index(lines(1:n), 'cell_methods: area: mean time: point') > 0), &
             more="available: a cell methods string that is given")
  call check(error, any(index(lines(1:n), 'cell_methods: xT:mean yT:mean area:mean') > 0), &
             more="available: the default cell methods of the tracer axes")
  call check(error, any(index(lines(1:n), 'cell_methods: xB:sum') > 0) .or. &
                    any(index(lines(1:n), 'cell_methods: xT:sum yB:sum area:sum') > 0), &
             more="available: cell methods that are sums")
  call remove_file("MOM_IceShelf_isdm_output.available_diags")

  ! Write the output and read it back
  call write_and_check()
  call test_fixture_end(fx)
  deallocate(diag)

contains

  !> Close the diagnostics manager, which writes the file, and check the values in it.
  subroutine write_and_check()
    use MOM_diag_manager_infra, only : MOM_diag_manager_end
    real, allocatable :: e(:,:) ! The expected values, with the missing value where masked [a]
    integer :: vid

    call MOM_diag_manager_end(t_post)
    ierr = nf90_open("unit_test_diags.nc", nf90_nowrite, ncid)
    call check(error, ierr == nf90_noerr, more="the diagnostic file can be opened")
    if (ierr /= nf90_noerr) return

    allocate(e(G%isc:G%iec, G%jsc:G%jec))
    call fill(e, G%isc, G%jsc, 100.0, 2.0, G%mask2dT) ; call check_file("isdm_T", e)
    call fill(e, G%isc, G%jsc, 100.0, 1.0, G%mask2dT) ; call check_file("isdm_conv", e)
    call fill(e, G%isc, G%jsc, 100.0, 7.0, G%mask2dT) ; call check_file("isdm_static", e)
    call fill(e, G%isc, G%jsc, 100.0, 1.0, G%mask2dT) ; call check_file("isdm_custom", e)
    call fill(e, G%isc, G%jsc, 100.0, 1.0, G%mask2dT) ; call check_file("isdm_static_xc", e)
    ! A static field that is posted with a mask has the mask applied
    call fill(e, G%isc, G%jsc, 100.0, 1.0, mask_T) ; call check_file("isdm_static_mask", e)
    call fill(e, G%isc, G%jsc, 500.0, 1.5, G%mask2dT) ; call check_file("isdm_Tc", e)
    call fill(e, G%isc, G%jsc, 500.0, 1.5, G%mask2dT) ; call check_file("isdm_Tc_cmor", e)
    ! The point that was posted as the missing value is a missing value in the file
    call fill(e, G%isc, G%jsc, 100.0, 2.0, G%mask2dT) ; e(G%isc+2,G%jsc) = 2.0*huge_val
    call check_file("isdm_miss", e)
    ! A mask that is posted replaces the grid mask
    call fill(e, G%isc, G%jsc, 100.0, 1.0, mask_T) ; call check_file("isdm_mask", e)
    deallocate(e)
    allocate(e(G%IscB:G%IecB, G%JscB:G%JecB))
    call fill(e, G%IscB, G%JscB, 200.0, 3.0, G%mask2dBu) ; call check_file("isdm_B", e)
    ! A corner field on the computational domain has no mask, so all of the points are written
    call fill(e, G%IscB, G%JscB, 600.0, 1.0, ones_B) ; call check_file("isdm_Bc", e)
    ! A static field has no mask of its own, so all of the points are written
    call fill(e, G%IscB, G%JscB, 200.0, 1.0, ones_B) ; call check_file("isdm_static_plain", e)
    deallocate(e)
    allocate(e(G%IscB:G%IecB, G%jsc:G%jec))
    call fill(e, G%IscB, G%jsc, 300.0, 4.0, G%mask2dCu) ; call check_file("isdm_Cu", e)
    call fill(e, G%IscB, G%jsc, 300.0, 1.0, G%mask2dCu) ; call check_file("isdm_cm", e)
    deallocate(e)
    allocate(e(G%isc:G%iec, G%JscB:G%JecB))
    call fill(e, G%isc, G%JscB, 400.0, 5.0, G%mask2dCv) ; call check_file("isdm_Cv", e)
    call fill(e, G%isc, G%JscB, 400.0, 1.0, G%mask2dCv) ; call check_file("isdm_sum", e)
    call fill(e, G%isc, G%JscB, 400.0, 1.0, G%mask2dCv) ; call check_file("isdm_nomethods", e)
    deallocate(e)
    call check_file("isdm_scalar", reshape([7.5], [1, 1]))
    call check_file("isdm_scalar_c", reshape([7.5], [1, 1]))
    call check_file("isdm_scalar_ax", reshape([2.5], [1, 1]))
    call check_file("isdm_scalar_xc", reshape([4.0], [1, 1]))

    ! The cell methods that were attached to the fields: the method of each axis (point or mean or sum) and of the area
    call check_attr("isdm_T", "cell_methods", ["xT:mean ", "yT:mean ", "area:mean"])
    call check_attr("isdm_B", "cell_methods", ["xB:point", "yB:point"])
    call check_attr("isdm_Cu", "cell_methods", ["xB:point", "yT:mean "])
    call check_attr("isdm_cm", "cell_methods", ["area: mean ", "time: point"])
    call check_attr("isdm_sum", "cell_methods", ["xT:sum ", "yB:sum ", "area:sum"])
    call check_attr("isdm_static", "cell_methods", ["xT:mean"])
    call check_attr("isdm_T", "units", ["m"], whole=.true.)
    call check_attr("isdm_T", "standard_name", ["isdm_standard_T"], whole=.true.)
    call check_attr("isdm_Tc_cmor", "units", ["cm"], whole=.true.)
    call check_attr("isdm_Tc_cmor", "long_name", ["The alias"], whole=.true.)
    call check_attr("isdm_Tc_cmor", "standard_name", ["isdm_alias"], whole=.true.)
    ! A cell methods string that is given replaces the default one
    call check_no_attr("isdm_cm", "cell_methods", "xB")
    ierr = nf90_inq_varid(ncid, "isdm_noop", vid)
    ! A field that was not sent has no posted value in the file (the field exists but only holds the missing value)
    if (ierr == nf90_noerr) call check_unwritten("isdm_noop")
    ierr = nf90_close(ncid)
  end subroutine write_and_check

  !> Fill the values that are expected in the file for a field at a staggering [a]
  subroutine fill(e, i0, j0, base, conv, mask)
    real,    intent(out) :: e(i0:,j0:) !< The values, with huge_val where masked [a]
    integer, intent(in)  :: i0 !< The first interior i-index of this staggering
    integer, intent(in)  :: j0 !< The first interior j-index of this staggering
    real,    intent(in)  :: base !< The base value of the field [a]
    real,    intent(in)  :: conv !< The conversion factor of the diagnostic [nondim]
    real,    intent(in)  :: mask(:,:) !< The mask, indexed from the first point of the data domain [nondim]
    integer :: ii, jj

    do jj=j0,j0+size(e,2)-1 ; do ii=i0,i0+size(e,1)-1
      e(ii,jj) = conv * fval(ii, jj, base)
      if (mask(ii-lbound_i(mask, G, i0)+1, jj-lbound_j(mask, G, j0)+1) == 0.0) e(ii,jj) = 2.0*huge_val
    enddo ; enddo
  end subroutine fill

  !> The lowest i-index of a mask array of the grid: the same as that of the staggering it is for
  integer function lbound_i(mask, G, i0)
    real,                  intent(in) :: mask(:,:) !< The mask [nondim]
    type(ocean_grid_type), intent(in) :: G !< The grid
    integer,               intent(in) :: i0 !< The first interior i-index of the staggering
    lbound_i = merge(G%IsdB, G%isd, size(mask,1) > (G%ied - G%isd + 1))
  end function lbound_i

  !> The lowest j-index of a mask array of the grid: the same as that of the staggering it is for
  integer function lbound_j(mask, G, j0)
    real,                  intent(in) :: mask(:,:) !< The mask [nondim]
    type(ocean_grid_type), intent(in) :: G !< The grid
    integer,               intent(in) :: j0 !< The first interior j-index of the staggering
    lbound_j = merge(G%JsdB, G%jsd, size(mask,2) > (G%jed - G%jsd + 1))
  end function lbound_j

  !> Check a variable of the file against the expected values, with missing values where masked
  subroutine check_file(name, e)
    character(len=*), intent(in) :: name !< The name of the variable
    real,             intent(in) :: e(:,:) !< The expected values, 2*huge_val where masked [a]
    real, allocatable :: values(:), want(:)
    logical, allocatable :: masked(:)
    integer :: nvals

    call read_var(ncid, name, values, nvals)
    if (nvals < 0) then
      call fail(error, "Diagnostic "//trim(name)//" is not in the output file or could not be read")
      return
    endif
    want = pack(e, .true.)
    call check(error, nvals, size(want), more="number of values of "//trim(name)//" in the file")
    if (nvals /= size(want)) return
    masked = want > huge_val
    call check(error, count(masked .and. (abs(values) < huge_val)), 0, &
               more="every masked point of "//trim(name)//" is a missing value")
    call check(error, count((.not.masked) .and. (abs(values) > huge_val)), 0, &
               more="no point of "//trim(name)//" that is not masked is missing")
    where (masked) values = 0.0
    where (masked) want = 0.0
    call check(error, count(abs(values - want) > 1.0e-6*abs(want)), 0, &
               more="every value of "//trim(name)//" is within 1e-6 relative to the posted value times its conversion")
  end subroutine check_file

  !> Check that no value of a field that was not sent is in the file
  subroutine check_unwritten(name)
    character(len=*), intent(in) :: name !< The name of the variable
    real, allocatable :: values(:)
    integer :: nvals

    call read_var(ncid, name, values, nvals)
    if (nvals > 0) call check(error, count(abs(values - 100.0) < 100.0), 0, &
                              more="no value that was posted without averaging is in "//trim(name))
  end subroutine check_unwritten

  !> Check an attribute of a variable of the file: that it is exactly the expected string, or that it contains each of
  !! the parts that are expected
  subroutine check_attr(name, att, expect, whole)
    character(len=*), intent(in) :: name !< The name of the variable
    character(len=*), intent(in) :: att !< The name of the attribute
    character(len=*), intent(in) :: expect(:) !< The expected value of the attribute, or the parts it contains
    logical, optional, intent(in) :: whole !< If true, the attribute is equal to the one expected string
    character(len=200) :: got
    integer :: vid, status, m

    got = ""
    status = nf90_inq_varid(ncid, name, vid)
    if (status == nf90_noerr) status = nf90_get_att(ncid, vid, att, got)
    if (status /= nf90_noerr) then
      call fail(error, "The attribute "//att//" of "//trim(name)//" could not be read")
    elseif (present(whole)) then
      call check(error, trim(got) == trim(expect(1)), more="attribute "//att//" of "//trim(name)//" is '"// &
                 trim(expect(1))//"' but is '"//trim(got)//"'")
    else
      do m=1,size(expect)
        call check(error, index(got, trim(expect(m))) > 0, more="attribute "//att//" of "//trim(name)//" has '"// &
                   trim(expect(m))//"' but is '"//trim(got)//"'")
      enddo
    endif
  end subroutine check_attr

  !> Check that an attribute of a variable of the file does not contain a string
  subroutine check_no_attr(name, att, unwanted)
    character(len=*), intent(in) :: name !< The name of the variable
    character(len=*), intent(in) :: att !< The name of the attribute
    character(len=*), intent(in) :: unwanted !< A string that the attribute does not contain
    character(len=200) :: got
    integer :: vid, status

    got = ""
    status = nf90_inq_varid(ncid, name, vid)
    if (status == nf90_noerr) status = nf90_get_att(ncid, vid, att, got)
    if (status == nf90_noerr) call check(error, index(got, unwanted) == 0, &
                                         more="attribute "//att//" of "//trim(name)//" does not have "//unwanted)
  end subroutine check_no_attr

end subroutine test_output

!> The diagnostics are written as checksums to a text file, and not to the diagnostics manager, when DIAG_AS_CHKSUM is
!! true, and the horizontal axes are labelled by the indices of the grid when USE_INDEX_DIAGNOSTIC_AXES is true.  Each
!! post of a field writes a line with its mean, minimum and maximum over the interior of the grid for its staggering
!! (the mean of a scalar is its value), with the conversion factor applied and the name of the diagnostic and the
!! time of the post.  The static fields are written when they are posted, and the same data have the same checksum.
subroutine test_chksums(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(diag_ctrl), pointer :: diag => NULL() ! The diagnostic control structure of the ice shelf
  type(ocean_grid_type), pointer :: G => NULL() ! The grid
  real, allocatable :: aT(:,:), aB(:,:), aCu(:,:), aCv(:,:) ! Fields [a]
  integer :: id_T, id_B, id_Cu, id_Cv, id_scalar, id_static, id_static_c, id_scalar_ax, id_alias
  integer :: id_area_t, id_area_q, id_cm
  integer :: i, j, n, u, ios
  character(len=300), allocatable :: lines(:)
  type(time_type) :: t_post

  call remove_file("chksum_diag")
  call setup_diag(fx, "isdm_chksum", [character(len=60) :: 'DIAG_AS_CHKSUM = True', &
                  'USE_INDEX_DIAGNOSTIC_AXES = True', 'CHKSUM_DIAG_FILE = "isdm_chksum_diag"'], diag)
  G => fx%G
  t_post = set_time(86400)
  call check(error, diag%diag_as_chksum, .true., more="chksum: the diagnostics are written as checksums")
  call check(error, diag%index_space_axes, .true., more="chksum: the axes are in index space")
  allocate(aT(G%isd:G%ied, G%jsd:G%jed), aB(G%IsdB:G%IedB, G%JsdB:G%JedB))
  allocate(aCu(G%IsdB:G%IedB, G%jsd:G%jed), aCv(G%isd:G%ied, G%JsdB:G%JedB))
  do j=G%jsd,G%jed ; do i=G%isd,G%ied ; aT(i,j) = fval(i, j, 100.0) ; enddo ; enddo
  do j=G%JsdB,G%JedB ; do i=G%IsdB,G%IedB ; aB(i,j) = fval(i, j, 200.0) ; enddo ; enddo
  do j=G%jsd,G%jed ; do i=G%IsdB,G%IedB ; aCu(i,j) = fval(i, j, 300.0) ; enddo ; enddo
  do j=G%JsdB,G%JedB ; do i=G%isd,G%ied ; aCv(i,j) = fval(i, j, 400.0) ; enddo ; enddo

  id_area_t = register_MOM_IS_diag_field('ice_shelf_model', 'isdc_area_t', diag%axesT1, fx%Time, 'Area', 'm2')
  id_area_q = register_MOM_IS_diag_field('ice_shelf_model', 'isdc_area_q', diag%axesB1, fx%Time, 'Area', 'm2')
  call diag_register_area_ids(diag, id_area_t, id_area_q)
  id_T = register_MOM_IS_diag_field('ice_shelf_model', 'isdc_T', diag%axesT1, fx%Time, 'T', 'm', conversion=2.0)
  id_B = register_MOM_IS_diag_field('ice_shelf_model', 'isdc_B', diag%axesB1, fx%Time, 'B', 'm', &
                                    cmor_field_name='isdc_B_cmor', conversion=3.0)
  id_Cu = register_MOM_IS_diag_field('ice_shelf_model', 'isdc_Cu', diag%axesCu1, fx%Time, 'Cu', 'm', conversion=4.0)
  id_Cv = register_MOM_IS_diag_field('ice_shelf_model', 'isdc_Cv', diag%axesCv1, fx%Time, 'Cv', 'm')
  id_cm = register_MOM_IS_diag_field('ice_shelf_model', 'isdc_cm', diag%axesT1, fx%Time, 'T', 'm', &
                                     cell_methods='area: mean')
  id_alias = register_MOM_IS_diag_field('ice_shelf_model', 'isdc_alias', diag%axesT1, fx%Time, 'T', 'm', &
                                        cmor_field_name='isdc_alias_cmor')
  id_scalar = register_MOM_IS_scalar_field('ice_shelf_model', 'isdc_scalar', fx%Time, diag, 'A scalar', 'm', &
                                           cmor_field_name='isdc_scalar_c', conversion=6.0)
  id_scalar_ax = register_MOM_IS_scalar_field('ice_shelf_model', 'isdc_scalar_ax', diag%axesNull, fx%Time, 'S', 'm')
  id_static = register_MOM_IS_static_field('ice_shelf_model', 'isdc_static', diag%axesT1, 'Static', 'm', &
                                           cmor_field_name='isdc_static_c', conversion=7.0, x_cell_method='mean')
  id_static_c = register_MOM_IS_static_field('ice_shelf_model', 'isdc_static_B', diag%axesB1, 'Static', 'm')
  call check(error, all([id_T, id_B, id_Cu, id_Cv, id_cm, id_alias, id_scalar, id_scalar_ax, id_static, &
                         id_static_c] > 0), more="chksum: every diagnostic has an id")
  call MOM_IS_diag_mediator_close_registration(diag)

  call post_IS_data(id_static, aT, diag, is_static=.true.)
  call post_IS_data(id_static_c, aB, diag, is_static=.true.)
  call post_IS_data(id_scalar, 4.5, diag, is_static=.true.)
  call enable_averaging(86400.0, t_post, diag)
  call post_IS_data(id_T, aT, diag) ; call post_IS_data(id_T, aT, diag) ; call post_IS_data(id_T, 2.0*aT, diag)
  call post_IS_data(id_B, aB, diag)
  call post_IS_data(id_Cu, aCu, diag)
  call post_IS_data(id_Cv, aCv, diag)
  call post_IS_data(id_cm, aT, diag)
  call post_IS_data(id_alias, aT, diag)
  call post_IS_data(id_scalar, 4.5, diag)
  call post_IS_data(id_scalar_ax, 8.25, diag)
  call disable_averaging(diag)
  call MOM_IS_diag_mediator_end(diag)

  allocate(lines(200)) ; n = 0
  open(newunit=u, file="isdm_chksum_diag", status='old', action='read', iostat=ios)
  call check(error, ios, 0, more="chksum: the file of checksums can be opened")
  if (ios == 0) then
    do
      read(u, '(a)', iostat=ios) lines(n+1)
      if (ios /= 0) exit
      n = n + 1
    enddo
    close(u)
  endif
  call check(error, n >= 20, more="chksum: the file of checksums has lines for the posts")

  ! The means are over the interior points of each staggering, times the conversion factor
  call check_mean("ice_shelf_model-isdc_T ", [1.0, 1.0, 2.0], 100.0, G%isc, G%iec, G%jsc, G%jec, 2.0)
  call check_mean("ice_shelf_model-isdc_B ", [1.0], 200.0, G%isc, G%iec, G%jsc, G%jec, 3.0)
  call check_mean("ice_shelf_model-isdc_Cu ", [1.0], 300.0, G%isc, G%iec, G%jsc, G%jec, 4.0)
  call check_mean("ice_shelf_model-isdc_Cv ", [1.0], 400.0, G%isc, G%iec, G%jsc, G%jec, 1.0)
  call check_mean("ice_shelf_model-isdc_cm ", [1.0], 100.0, G%isc, G%iec, G%jsc, G%jec, 1.0)
  call check_mean("ice_shelf_model-isdc_alias ", [1.0], 100.0, G%isc, G%iec, G%jsc, G%jec, 1.0)
  call check_mean("ice_shelf_model-isdc_static ", [1.0], 100.0, G%isc, G%iec, G%jsc, G%jec, 7.0)
  call check_mean("ice_shelf_model-isdc_static_B ", [1.0], 200.0, G%isc, G%iec, G%jsc, G%jec, 1.0)
  call check_scalar("ice_shelf_model-isdc_scalar ", [27.0, 27.0])
  call check_scalar("ice_shelf_model-isdc_scalar_ax ", [8.25])
  call check_same_checksums("ice_shelf_model-isdc_T ")
  call remove_files_chksum()
  call test_fixture_end(fx)
  deallocate(diag)

contains

  !> Remove the files that the checksum diagnostics write
  subroutine remove_files_chksum()
    call remove_file("isdm_chksum_diag")
    call remove_file("MOM_IceShelf_isdm_chksum.available_diags")
  end subroutine remove_files_chksum

  !> Find the numbers that follow a label in the lines that have a key
  subroutine find(key, label, vals)
    character(len=*), intent(in) :: key !< The name of the diagnostic, with its end
    character(len=*), intent(in) :: label !< The label of the number: "mean=", "c=" and so on
    real, allocatable, intent(out) :: vals(:) !< The numbers, in the order of the file [a]
    integer :: m, ip, ios2
    real :: v

    allocate(vals(0))
    do m=1,n
      if (index(lines(m), key) == 0) cycle
      ip = index(lines(m), label)
      if (ip > 0) then
        read(lines(m)(ip+len(label):), *, iostat=ios2) v
        if (ios2 == 0) vals = [vals, v]
      endif
    enddo
  end subroutine find

  !> Check the means of the posts of a field with the mean of the values that were posted, which is computed here
  !! from the formula for the field over the points of the computational domain (the checksums of fields at corners
  !! and faces leave out the points of the west and south edges of the symmetric arrays): base + 10 j + i, times the
  !! conversion and a factor for each of the posts
  subroutine check_mean(key, factors, base, is, ie, js, je, conv)
    character(len=*), intent(in) :: key !< The name of the diagnostic, with its end
    real,             intent(in) :: factors(:) !< The factors on the field posted by each post [nondim]
    real,             intent(in) :: base !< The base value of the field [a]
    integer,          intent(in) :: is !< The first i-index of the interior
    integer,          intent(in) :: ie !< The last i-index of the interior
    integer,          intent(in) :: js !< The first j-index of the interior
    integer,          intent(in) :: je !< The last j-index of the interior
    real,             intent(in) :: conv !< The conversion factor of the diagnostic [nondim]
    real, allocatable :: means(:)
    real :: total ! The sum over the interior points [a]
    integer :: ii, jj

    total = 0.0
    do jj=js,je ; do ii=is,ie ; total = total + fval(ii, jj, base) ; enddo ; enddo
    total = total / real((ie-is+1)*(je-js+1))
    call find(key, "mean=", means)
    call check(error, size(means), size(factors), more="chksum: number of posts of "//trim(key))
    if (size(means) == size(factors)) &
      call check_real(error, sum(abs(means - conv*factors*total)), 0.0, thr=1.0e-9*total*conv*sum(factors), &
                      more="chksum: the means that are written for "//trim(key))
  end subroutine check_mean

  !> Check the values written for scalars
  subroutine check_scalar(key, expect)
    character(len=*), intent(in) :: key !< The name of the diagnostic, with its end
    real,             intent(in) :: expect(:) !< The values that are expected [a]
    real, allocatable :: means(:)

    call find(key, "mean=", means)
    call check(error, size(means), size(expect), more="chksum: number of posts of "//trim(key))
    if (size(means) == size(expect)) &
      call check_real(error, sum(abs(means - expect)), 0.0, thr=1.0e-9*sum(abs(expect)), &
                      more="chksum: the values that are written for "//trim(key))
  end subroutine check_scalar

  !> Check that of the three posts of a field, the first two have the same checksum and the third another one
  subroutine check_same_checksums(key)
    character(len=*), intent(in) :: key !< The name of the diagnostic, with its end
    real, allocatable :: chk(:)

    call find(key, "c=", chk)
    call check(error, size(chk), 3, more="chksum: a checksum for each post of "//trim(key))
    if (size(chk) == 3) then
      call check(error, chk(1) == chk(2), more="chksum: the same data has the same checksum")
      call check(error, chk(3) /= chk(1), more="chksum: different data has a different checksum")
    endif
  end subroutine check_same_checksums

end subroutine test_chksums

end module MOM_IS_diag_mediator_tests
