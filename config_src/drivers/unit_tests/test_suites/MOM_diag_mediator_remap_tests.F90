! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the diagnostics mediator and diagnostic remapping onto other vertical coordinates.
!!
!! The shared test fixture cannot be used to test the remapping to diagnostic vertical coordinates, because it sets
!! up the masks of the diagnostic axes before there is a thickness to find the diagnostic grids from, which the
!! diagnostic remapping requires (the model does this in the opposite order).  These tests build the same grid
!! as the fixture, with three diagnostic vertical coordinates (z*, sigma and a second z* that no diagnostic uses),
!! and update the diagnostic grids from the thicknesses before the masks are set.  The driver starts FMS and
!! requests the diagnostics, as for the other tests of diagnostics, and may set some parameters for the grid.
module MOM_diag_mediator_remap_tests

use MOM_coord_initialization, only : MOM_initialize_coord
use MOM_diag_mediator, only : diag_ctrl, diag_mediator_init, diag_masks_set, set_axes_info, set_masks_for_axes
use MOM_diag_mediator, only : diag_set_state_ptrs, diag_update_remap_grids, diag_mediator_end
use MOM_diag_mediator, only : register_diag_field, post_data, enable_averaging, disable_averaging
use MOM_diag_mediator, only : diag_mediator_close_registration, diag_grid_storage, diag_grid_storage_init
use MOM_diag_mediator, only : diag_grid_storage_end, diag_copy_diag_to_storage, diag_copy_storage_to_diag
use MOM_diag_mediator, only : diag_save_grids, diag_restore_grids, diag_mediator_set_OBC_info
use MOM_diag_mediator, only : diag_register_area_ids, register_cell_measure, diag_get_volume_cell_measure_dm_id
use MOM_diag_remap, only : diag_remap_ctrl, diag_remap_do_remap, vertically_interpolate_diag_field
use MOM_diag_remap, only : vertically_reintegrate_diag_field
use MOM_domains, only : MOM_domains_init, clone_MOM_domain
use MOM_dyn_horgrid, only : dyn_horgrid_type, create_dyn_horgrid, destroy_dyn_horgrid
use MOM_file_parser, only : param_file_type, open_param_file, close_param_file
use MOM_fixed_initialization, only : MOM_initialize_fixed
use MOM_grid, only : ocean_grid_type, MOM_grid_init
use MOM_hor_index, only : hor_index_type, hor_index_init
use MOM_open_boundary, only : ocean_OBC_type
use MOM_testdrive_utils, only : check, check_real, check_real_array, fail, remove_file
use MOM_time_manager, only : set_time, time_type
use MOM_transcribe_grid, only : copy_dyngrid_to_MOM_grid
use MOM_unit_scaling, only : unit_scale_type, unit_scaling_init
use MOM_variables, only : thermo_var_ptrs
use MOM_verticalGrid, only : verticalGrid_type, verticalGridInit
use MOM_diag_mediator_tests, only : read_var, check_var, post_secs, missing
use netcdf, only : nf90_open, nf90_close, nf90_noerr, nf90_nowrite
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, set_remap_grid_params, set_remap_requests, set_remap_obc, build_model, set_remap_dsamp
public :: G_r, GV_r, US_r, diag_r, h_r

character(len=200), allocatable :: extra_params(:) !< Parameters for the grid from the driver
type(ocean_grid_type),   target, save :: G_r  !< The horizontal grid
type(verticalGrid_type), pointer, save :: GV_r => NULL() !< The vertical grid
type(unit_scale_type),   pointer, save :: US_r => NULL() !< The unit scaling
type(diag_ctrl),         pointer, save :: diag_r => NULL() !< The diagnostic control structure
real, allocatable, target, save :: h_r(:,:,:) !< The layer thicknesses [H ~> m or kg m-2]
type(thermo_var_ptrs), target, save :: tv_r !< An empty thermodynamic state
logical, save :: built = .false. !< True once the model has been built
logical, save :: want_remap = .true. !< True if the driver requests the diagnostics on diagnostic coordinates
logical, save :: want_dsamp = .false. !< True if the driver requests the downsampled diagnostics
logical, save :: want_obc = .false. !< True if the model has open boundary faces for the diagnostics
integer, save :: obc_dir = 0 !< If nonzero, every face has an open boundary with this direction (-1 for western or
                             !! southern, 1 for eastern or northern), and the thicknesses vary from point to point
integer, save :: ni_grid = 4 !< The number of points of the grid along each direction
integer, save :: dsamp_fac = 2 !< The factor by which the diagnostics are downsampled
logical, save :: want_sym = .true. !< True if the grid has symmetric memory
real, parameter :: h_layers(5) = [100.0, 100.0, 200.0, 300.0, 300.0] !< Layer thicknesses of the state [m]

contains

!> Set extra parameters for the grid, which a driver does before it runs the tests
subroutine set_remap_grid_params(params)
  character(len=*), intent(in) :: params(:) !< Lines of MOM_input text

  extra_params = params
end subroutine set_remap_grid_params

!> Set which of the diagnostics the driver requests in the diag_table.  The downsampled diagnostics have the
!! same axis names as the others but fewer points, so FMS cannot write them to the same file as the others.
subroutine set_remap_requests(remap, dsamp)
  logical, intent(in) :: remap !< True if the diagnostics on the diagnostic vertical coordinates are requested
  logical, intent(in) :: dsamp !< True if the downsampled diagnostics are requested

  want_remap = remap ; want_dsamp = dsamp
end subroutine set_remap_requests

!> Set whether the diagnostics have open boundary faces, which a driver does before it runs the tests
subroutine set_remap_obc(obc, direction)
  logical, intent(in) :: obc !< True if the diagnostics are told about open boundary faces
  integer, optional, intent(in) :: direction !< If present and nonzero, every face is an open boundary face in
                                !! this direction and the thicknesses vary from point to point [nondim]

  want_obc = obc
  if (present(direction)) obc_dir = direction
end subroutine set_remap_obc

!> Set the size and memory of the grid and the factor of the downsampling, which a driver does before it runs
!! the tests
subroutine set_remap_dsamp(ni, factor, symmetric)
  integer, intent(in) :: ni !< The number of points along each direction, which the factor must divide
  integer, intent(in) :: factor !< The factor by which the diagnostics are downsampled
  logical, intent(in) :: symmetric !< True if the grid has symmetric memory

  ni_grid = ni ; dsamp_fac = factor ; want_sym = symmetric
end subroutine set_remap_dsamp

!> Collect the tests of the diagnostic remapping
subroutine collect_tests(testsuite)
  type(unittest_type), allocatable, intent(out) :: testsuite(:) !< The tests

  testsuite = [ &
      new_unittest("diagnostic grids", test_grids), &
      new_unittest("remapping at velocity points with open boundaries", test_direct), &
      new_unittest("remapped output", test_remap_output) &
      ]
end subroutine collect_tests

!> Build the grid and the diagnostics with diagnostic vertical coordinates, as the fixture does but with the
!! diagnostic grids updated from the thicknesses before the masks of the axes are set.
subroutine build_model()
  type(param_file_type) :: PF ! The parameters
  type(hor_index_type) :: HI ! The horizontal index ranges
  type(dyn_horgrid_type), pointer :: dG => NULL() ! The dynamic horizontal grid
  type(ocean_OBC_type), pointer :: OBC => NULL() ! No open boundaries
  type(thermo_var_ptrs) :: tv ! An empty thermodynamic state, for setting the layer coordinates
  character(len=200), allocatable :: lines(:) ! The parameter lines
  integer, allocatable :: obc_u(:,:), obc_v(:,:) ! Open boundary faces at u and v points [nondim]
  integer :: unit, n, i, j, k ! A file unit and indices
  character(len=12) :: ni_str, ds_str ! The grid size and downsampling factor as text

  if (built) return
  allocate(lines(0))
  if (allocated(extra_params)) lines = [ lines, extra_params ]
  write(ni_str, '(i0)') ni_grid ; write(ds_str, '(i0)') dsamp_fac
  lines = [ lines, [ character(len=200) :: 'NIGLOBAL = '//trim(ni_str), 'NJGLOBAL = '//trim(ni_str), 'NK = 5', &
      'NIHALO = '//trim(ds_str), 'NJHALO = '//trim(ds_str), &
      'GRID_CONFIG = "cartesian"', 'AXIS_UNITS = "k"', 'SOUTHLAT = 0.0', 'LENLAT = 400.0', 'WESTLON = 0.0', &
      'LENLON = 400.0', 'TOPO_CONFIG = "flat"', 'MAXIMUM_DEPTH = 1000.0', 'ROTATION = "beta"', &
      'DOCUMENT_FILE = ""', 'NUM_DIAG_COORDS = 3', &
      'DIAG_COORDS = "z Z ZSTAR", "sigma SIGMA SIGMA", "zu ZU ZSTAR"', &
      'NUM_DIAG_DOWNSAMP_LEV = 1', 'DIAG_DOWNSAMP_LEVS = '//trim(ds_str), &
      'DIAG_COORD_DEF_Z = "UNIFORM:3"', 'DIAG_COORD_DEF_SIGMA = "UNIFORM:4"', 'DIAG_COORD_DEF_ZU = "UNIFORM:2"' ] ]
  open(newunit=unit, file='remap_grid_input', status='replace', action='write')
  do n=1,size(lines) ; write(unit, '(a)') trim(lines(n)) ; enddo
  close(unit)
  call open_param_file('remap_grid_input', PF)
  call remove_file('remap_grid_input') ! The parameters were read when the file was opened
  call unit_scaling_init(PF, US_r)

  call MOM_domains_init(G_r%domain, PF, symmetric=want_sym)
  call hor_index_init(G_r%Domain, HI, PF)
  call create_dyn_horgrid(dG, HI)
  call clone_MOM_domain(G_r%Domain, dG%Domain)
  call MOM_grid_init(G_r, PF, US_r, HI)
  call MOM_initialize_fixed(dG, US_r, OBC, PF)
  call copy_dyngrid_to_MOM_grid(dG, G_r, US_r)
  call destroy_dyn_horgrid(dG)

  call verticalGridInit(PF, GV_r, US_r)
  G_r%ke = GV_r%ke
  call MOM_initialize_coord(GV_r, US_r, PF, tv, G_r%max_depth)

  allocate(h_r(G_r%isd:G_r%ied, G_r%jsd:G_r%jed, GV_r%ke))
  do k=1,GV_r%ke ; h_r(:,:,k) = h_layers(k) * GV_r%m_to_H ; enddo

  allocate(diag_r)
  call diag_mediator_init(G_r, GV_r, US_r, GV_r%ke, PF, diag_r)
  call diag_masks_set(G_r, GV_r%ke, diag_r)
  call set_axes_info(G_r, GV_r, US_r, PF, diag_r)
  call diag_set_state_ptrs(h_r, tv_r, diag_r)
  call diag_update_remap_grids(diag_r)
  call set_masks_for_axes(G_r, diag_r)
  if (want_obc) then
    ! Faces with open boundaries: western and eastern faces at u points and southern and northern at v points,
    ! which are in each block of 2 by 2 points of the downsampled diagnostics.
    allocate(obc_u(G_r%IsdB:G_r%IedB, G_r%jsd:G_r%jed), source=0)
    allocate(obc_v(G_r%isd:G_r%ied, G_r%JsdB:G_r%JedB), source=0)
    obc_u(G_r%isc+1,G_r%jsc) = -1 ; obc_u(G_r%isc+3,G_r%jsc+2) = 1
    obc_v(G_r%isc,G_r%jsc+1) = -1 ; obc_v(G_r%isc+2,G_r%jsc+3) = 1
    if (obc_dir /= 0) then ; obc_u(:,:) = obc_dir ; obc_v(:,:) = obc_dir ; endif
    call diag_mediator_set_OBC_info(G_r, obc_u, obc_v, diag_r)
  endif
  call close_param_file(PF, quiet_close=.true.)
  built = .true.
end subroutine build_model

!> The target grids of the diagnostic coordinates are those of the coordinate for the thicknesses, which are
!! uniform in z* and in sigma coordinates, and are changed by the thicknesses that are used to update them.
!! They are saved, restored and copied to and from storage.
subroutine test_grids(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(diag_grid_storage) :: storage ! A copy of the diagnostic grids
  real, allocatable :: h_alt(:,:,:) ! A thinner water column [H ~> m or kg m-2]
  real, allocatable :: T_alt(:,:,:), S_alt(:,:,:) ! Alternative temperatures [C ~> degC] and salinities [S ~> ppt]
  real :: h_z, h_sigma ! Target layer thicknesses at the first point [H ~> m or kg m-2]
  real :: zfac ! The conversion of the thicknesses of the diagnostic grids to m [m H-1 or m Z-1]
  integer :: is, js ! The first point

  call build_model()
  ! The grids of a non-Boussinesq model are in height units, and those of the other kinds in thickness units.
  zfac = GV_r%H_to_m ; if (diag_r%diag_remap_cs(1)%Z_based_coord) zfac = US_r%Z_to_m
  is = G_r%isc ; js = G_r%jsc
  ! The ocean is 1000 m deep and as thick as the thicknesses that were used, so the coordinate layers are the
  ! depth divided equally into 3 for z* and 4 for sigma.
  call check_real(error, diag_r%diag_remap_cs(1)%h(is,js,1) * zfac, 1000.0/3.0, more="z* layer", thr=1.0e-9)
  call check_real(error, diag_r%diag_remap_cs(2)%h(is,js,4) * zfac, 250.0, more="sigma layer", thr=1.0e-9)

  ! A column of 800 m has thinner z* and sigma layers.
  allocate(h_alt, source=h_r)
  h_alt(:,:,:) = 0.8 * h_r(:,:,:)
  allocate(T_alt, S_alt, mold=h_r) ; T_alt(:,:,:) = 10.0*US_r%degC_to_C ; S_alt(:,:,:) = 35.0*US_r%ppt_to_S
  call diag_save_grids(diag_r)
  call diag_update_remap_grids(diag_r, alt_h=h_alt, alt_T=T_alt, alt_S=S_alt)
  h_z = diag_r%diag_remap_cs(1)%h(is,js,1) ; h_sigma = diag_r%diag_remap_cs(2)%h(is,js,1)
  call check_real(error, h_z * zfac, 0.8*1000.0/3.0, more="z* layer of a thinner column", thr=1.0e-9)
  call check_real(error, h_sigma * zfac, 0.8*250.0, more="sigma layer of a thinner column", thr=1.0e-9)
  call diag_restore_grids(diag_r)
  call check_real(error, diag_r%diag_remap_cs(1)%h(is,js,1) * zfac, 1000.0/3.0, &
                  more="z* layer after restoring the saved grids", thr=1.0e-9)
  call check(error, diag_r%diag_grid_overridden, .false., more="the grids are not overridden after restoring them")

  ! The grids can also be copied to a storage structure, replaced and copied back, which overrides them.
  call diag_grid_storage_init(storage, G_r, GV_r, diag_r)
  call check(error, storage%num_diag_coords, 3, more="grids stored for each coordinate")
  call diag_copy_diag_to_storage(storage, h_r, diag_r)
  call diag_update_remap_grids(diag_r, alt_h=h_alt)
  call check_real(error, diag_r%diag_remap_cs(1)%h(is,js,2) * zfac, 0.8*1000.0/3.0, &
                  more="z* layer replaced before it is copied back", thr=1.0e-9)
  call diag_copy_storage_to_diag(diag_r, storage)
  call check(error, diag_r%diag_grid_overridden, .true., more="the grids are overridden by the stored ones")
  call check_real(error, diag_r%diag_remap_cs(1)%h(is,js,2) * zfac, 1000.0/3.0, &
                  more="z* layer copied back from storage", thr=1.0e-9)
  call check_real(error, diag_r%diag_remap_cs(2)%h(is,js,2) * zfac, 250.0, &
                  more="sigma layer copied back from storage", thr=1.0e-9)
  call check_real(error, storage%h_state(is,js,3) * GV_r%H_to_m, 200.0, more="the native thicknesses are stored", &
                  thr=1.0e-9)
  call diag_restore_grids(diag_r)
  call check(error, diag_r%diag_grid_overridden, .false., more="the grids are no longer overridden")
  call diag_grid_storage_end(storage)
end subroutine test_grids

!> The largest difference between two arrays in the sizes of their largest values, which are the magnitudes of the
!! fields, so the differences are of round-off.
real function rel_diff(a, b)
  real, intent(in) :: a(:,:,:) !< The first array [a]
  real, intent(in) :: b(:,:,:) !< The second array [a]

  rel_diff = maxval(abs(a - b)) / max(maxval(abs(b)), tiny(1.0))
end function rel_diff

!> Call the remapping routines of the diagnostic coordinate directly, with open boundary conditions at some of the
!! faces and with or without a mask, as the diagnostics do not use the case with no mask.
!!
!! The target layers of the (sigma) coordinate are set to a quarter of the column.  The thicknesses of the source grid
!! increase with i, so the average of the thicknesses at the two sides of a face is not that of either of them.  At a
!! face with an open boundary the thickness of the interior side is used, so a field that is that of the interior
!! column at the face gives the remapped values of that column at the face, whereas at the other faces the average of
!! the thicknesses is used and a field that is constant is not changed.  The remapped fields at u and v points, with
!! and without a mask, must match those that are found at the interior tracer points.  Interpolating the depths of the
!! interfaces gives the depths of the target interfaces, and reintegrating an extensive field is conservative and has
!! the same relationship with the interior columns.
subroutine test_direct(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(diag_remap_ctrl), pointer :: rc => NULL() ! The remapping to the sigma coordinate
  real, allocatable :: hv(:,:,:), fT(:,:,:), fu(:,:,:), fv(:,:,:) ! Thicknesses [H] and fields [a] on the source grid
  real, allocatable :: rT(:,:,:), rTm(:,:,:), ru(:,:,:), rum(:,:,:), rv(:,:,:), rvm(:,:,:) ! Remapped fields [a]
  real, allocatable :: iT(:,:,:), iu(:,:,:), iv(:,:,:), cs(:,:,:), cd(:,:,:) ! Interface depths [H]
  real, allocatable :: eT(:,:,:), eu(:,:,:), ev(:,:,:), xT(:,:,:), xu(:,:,:), xv(:,:,:) ! Extensive fields [a H]
  real, allocatable :: iTx(:,:,:), iux(:,:,:), ivx(:,:,:) ! Expected interpolated depths [H]
  real, allocatable, target :: mT(:,:,:), mu(:,:,:), mv(:,:,:) ! Masks [nondim]
  real, pointer :: nomask(:,:,:) => NULL() ! A null pointer for no mask
  real, pointer :: pm(:,:,:) => NULL() ! A pointer to a mask
  integer, allocatable :: obc_u(:,:), obc_v(:,:), no_u(:,:), no_v(:,:) ! Open boundaries at faces [nondim]
  integer :: i, j, k, n, nk, nd, is, ie, js, je, isB, ieB, jsB, jeB, in, jn

  call build_model()
  rc => diag_r%diag_remap_cs(2)
  nk = GV_r%ke ; nd = rc%nz
  is = G_r%isc ; ie = G_r%iec ; js = G_r%jsc ; je = G_r%jec ; isB = G_r%IscB ; ieB = G_r%IecB
  jsB = G_r%JscB ; jeB = G_r%JecB
  allocate(hv(G_r%isd:G_r%ied, G_r%jsd:G_r%jed, nk), fT(G_r%isd:G_r%ied, G_r%jsd:G_r%jed, nk))
  allocate(cs(G_r%isd:G_r%ied, G_r%jsd:G_r%jed, nk+1), cd(G_r%isd:G_r%ied, G_r%jsd:G_r%jed, nd+1))
  allocate(fu(G_r%IsdB:G_r%IedB, G_r%jsd:G_r%jed, nk), fv(G_r%isd:G_r%ied, G_r%JsdB:G_r%JedB, nk))
  allocate(obc_u(G_r%IsdB:G_r%IedB, G_r%jsd:G_r%jed), source=0)
  allocate(obc_v(G_r%isd:G_r%ied, G_r%JsdB:G_r%JedB), source=0)
  allocate(no_u, mold=obc_u) ; allocate(no_v, mold=obc_v) ; no_u(:,:) = 0 ; no_v(:,:) = 0
  ! Open boundaries: a western face and an eastern face at u points, a southern face and a northern face at v points
  obc_u(is+1,js) = -1 ; obc_u(is+2,js+1) = 1 ; obc_v(is,js+1) = -1 ; obc_v(is+1,js+2) = 1
  do j=G_r%jsd,G_r%jed ; do i=G_r%isd,G_r%ied
    do k=1,nk
      hv(i,j,k) = h_r(i,j,k) * (1.0 + 0.05*real(i) + 0.03*real(j))
      fT(i,j,k) = (real(k) + 0.1*real(i) + 0.07*real(j)) * GV_r%m_to_H
    enddo
    cs(i,j,1) = 0.0 ; do k=1,nk ; cs(i,j,k+1) = cs(i,j,k) + hv(i,j,k) ; enddo
    do k=1,nd ; rc%h(i,j,k) = cs(i,j,nk+1) / real(nd) ; enddo
    cd(i,j,1) = 0.0 ; do k=1,nd ; cd(i,j,k+1) = cd(i,j,k) + rc%h(i,j,k) ; enddo
  enddo ; enddo
  allocate(mT(G_r%isd:G_r%ied, G_r%jsd:G_r%jed, nk), source=1.0)
  allocate(mu(G_r%IsdB:G_r%IedB, G_r%jsd:G_r%jed, nk), source=1.0)
  allocate(mv(G_r%isd:G_r%ied, G_r%JsdB:G_r%JedB, nk), source=1.0)
  allocate(rT(G_r%isd:G_r%ied, G_r%jsd:G_r%jed, nd), rTm(G_r%isd:G_r%ied, G_r%jsd:G_r%jed, nd))
  allocate(ru(G_r%IsdB:G_r%IedB, G_r%jsd:G_r%jed, nd), rum(G_r%IsdB:G_r%IedB, G_r%jsd:G_r%jed, nd))
  allocate(rv(G_r%isd:G_r%ied, G_r%JsdB:G_r%JedB, nd), rvm(G_r%isd:G_r%ied, G_r%JsdB:G_r%JedB, nd))

  ! The field at a face with an open boundary is that of the interior column, and is 3 elsewhere
  fu(:,:,:) = 3.0 * GV_r%m_to_H ; fv(:,:,:) = 3.0 * GV_r%m_to_H
  do j=js,je ; do i=isB,ieB
    in = i ; if (obc_u(i,j) < 0) in = i + 1
    if (obc_u(i,j) /= 0) fu(i,j,:) = fT(in,j,:)
  enddo ; enddo
  do j=jsB,jeB ; do i=is,ie
    jn = j ; if (obc_v(i,j) < 0) jn = j + 1
    if (obc_v(i,j) /= 0) fv(i,j,:) = fT(i,jn,:)
  enddo ; enddo

  call diag_remap_do_remap(rc, G_r, GV_r, US_r, hv, no_u, no_v, .false., .false., nomask, fT, rT)
  pm => mT
  call diag_remap_do_remap(rc, G_r, GV_r, US_r, hv, no_u, no_v, .false., .false., pm, fT, rTm)
  call check_real(error, rel_diff(rT(is:ie,js:je,:), rTm(is:ie,js:je,:)), 0.0, &
                  more="remapped field at tracer points does not depend on a mask of ones", thr=1.0e-14)
  ! The remapping conserves the thickness-weighted sum of the column
  call check_real(error, sum(rT(is+1,js+1,:)*rc%h(is+1,js+1,:)), sum(fT(is+1,js+1,:)*hv(is+1,js+1,:)), &
                  more="column integral is conserved by remapping at a tracer point", &
                  thr=1.0e-12*sum(abs(fT(is+1,js+1,:)*hv(is+1,js+1,:))))
  call diag_remap_do_remap(rc, G_r, GV_r, US_r, hv, obc_u, obc_v, .true., .false., nomask, fu, ru)
  pm => mu
  call diag_remap_do_remap(rc, G_r, GV_r, US_r, hv, obc_u, obc_v, .true., .false., pm, fu, rum)
  call check_real(error, rel_diff(ru(isB:ieB,js:je,:), rum(isB:ieB,js:je,:)), 0.0, &
                  more="remapped field at u points does not depend on a mask of ones", thr=1.0e-14)
  call diag_remap_do_remap(rc, G_r, GV_r, US_r, hv, obc_u, obc_v, .false., .true., nomask, fv, rv)
  pm => mv
  call diag_remap_do_remap(rc, G_r, GV_r, US_r, hv, obc_u, obc_v, .false., .true., pm, fv, rvm)
  call check_real(error, rel_diff(rv(is:ie,jsB:jeB,:), rvm(is:ie,jsB:jeB,:)), 0.0, &
                  more="remapped field at v points does not depend on a mask of ones", thr=1.0e-14)
  ! The western and eastern faces have the remapped values of the interior columns, others the constant
  call check_real(error, rel_diff(ru(is+1:is+1,js:js,:), rT(is+2:is+2,js:js,:)), 0.0, &
                  more="u face with a western open boundary has the remapped field of the column to its east", &
                  thr=1.0e-12)
  call check_real(error, rel_diff(ru(is+2:is+2,js+1:js+1,:), rT(is+2:is+2,js+1:js+1,:)), 0.0, &
                  more="u face with an eastern open boundary has the remapped field of the column to its west", &
                  thr=1.0e-12)
  call check_real(error, rel_diff(rv(is:is,js+1:js+1,:), rT(is:is,js+2:js+2,:)), 0.0, &
                  more="v face with a southern open boundary has the remapped field of the column to its north", &
                  thr=1.0e-12)
  call check_real(error, rel_diff(rv(is+1:is+1,js+2:js+2,:), rT(is+1:is+1,js+2:js+2,:)), 0.0, &
                  more="v face with a northern open boundary has the remapped field of the column to its south", &
                  thr=1.0e-12)
  call check_real(error, maxval(abs(ru(is,js,:) - 3.0*GV_r%m_to_H)), 0.0, &
                  more="constant field at a u face with no open boundary is unchanged", thr=1.0e-12*3.0*GV_r%m_to_H)
  call check_real(error, maxval(abs(rv(is+2,js,:) - 3.0*GV_r%m_to_H)), 0.0, &
                  more="constant field at a v face with no open boundary is unchanged", thr=1.0e-12*3.0*GV_r%m_to_H)
  ! A face that is masked is not remapped
  mu(is,js,:) = 0.0 ; pm => mu
  call diag_remap_do_remap(rc, G_r, GV_r, US_r, hv, obc_u, obc_v, .true., .false., pm, fu, rum)
  call check_real(error, maxval(abs(rum(is,js,:))), 0.0, more="a masked u face has the zero of no remapping", &
                  thr=1.0e-30)

  ! Interpolation of the depths of the interfaces to those of the target grid: a field that is the depth of the
  ! interfaces of the interior column is the depth of the target interfaces of that column, and with no open
  ! boundary the average of the two columns is that of the target grids of the two columns.
  allocate(iT(G_r%isd:G_r%ied, G_r%jsd:G_r%jed, nd+1)) ; allocate(iTx, mold=iT)
  allocate(iu(G_r%IsdB:G_r%IedB, G_r%jsd:G_r%jed, nd+1)) ; allocate(iux, mold=iu)
  allocate(iv(G_r%isd:G_r%ied, G_r%JsdB:G_r%JedB, nd+1)) ; allocate(ivx, mold=iv)
  allocate(xu(G_r%IsdB:G_r%IedB, G_r%jsd:G_r%jed, nk+1), xv(G_r%isd:G_r%ied, G_r%JsdB:G_r%JedB, nk+1))
  allocate(xT(G_r%isd:G_r%ied, G_r%jsd:G_r%jed, nk+1)) ; xT(:,:,:) = cs(:,:,:)
  do j=js,je ; do i=isB,ieB
    xu(i,j,:) = 0.5 * (cs(i,j,:) + cs(i+1,j,:)) ; iux(i,j,:) = 0.5 * (cd(i,j,:) + cd(i+1,j,:))
    if (obc_u(i,j) /= 0) then
      in = i ; if (obc_u(i,j) < 0) in = i + 1
      xu(i,j,:) = cs(in,j,:) ; iux(i,j,:) = cd(in,j,:)
    endif
  enddo ; enddo
  do j=jsB,jeB ; do i=is,ie
    xv(i,j,:) = 0.5 * (cs(i,j,:) + cs(i,j+1,:)) ; ivx(i,j,:) = 0.5 * (cd(i,j,:) + cd(i,j+1,:))
    if (obc_v(i,j) /= 0) then
      jn = j ; if (obc_v(i,j) < 0) jn = j + 1
      xv(i,j,:) = cs(i,jn,:) ; ivx(i,j,:) = cd(i,jn,:)
    endif
  enddo ; enddo
  iT(:,:,:) = 0.0 ; iu(:,:,:) = 0.0 ; iv(:,:,:) = 0.0
  call vertically_interpolate_diag_field(rc, G_r, hv, obc_u, obc_v, .false., .false., nomask, xT, iT)
  call check_real(error, rel_diff(iT(is:ie,js:je,:), cd(is:ie,js:je,:)), 0.0, &
                  more="interpolated depths at tracer points are those of the target interfaces", thr=1.0e-12)
  pm => mT
  call vertically_interpolate_diag_field(rc, G_r, hv, obc_u, obc_v, .false., .false., pm, xT, iT)
  call check_real(error, rel_diff(iT(is:ie,js:je,:), cd(is:ie,js:je,:)), 0.0, &
                  more="interpolated depths at tracer points with a mask are those of the target interfaces", &
                  thr=1.0e-12)
  call vertically_interpolate_diag_field(rc, G_r, hv, obc_u, obc_v, .true., .false., nomask, xu, iu)
  call check_real(error, rel_diff(iu(isB:ieB,js:je,:), iux(isB:ieB,js:je,:)), 0.0, &
                  more="interpolated depths at u points use the open boundary and average thicknesses", thr=1.0e-12)
  call vertically_interpolate_diag_field(rc, G_r, hv, obc_u, obc_v, .false., .true., nomask, xv, iv)
  call check_real(error, rel_diff(iv(is:ie,jsB:jeB,:), ivx(is:ie,jsB:jeB,:)), 0.0, &
                  more="interpolated depths at v points use the open boundary and average thicknesses", thr=1.0e-12)

  mu(:,:,:) = 1.0 ; mv(:,:,:) = 1.0
  pm => mu
  call vertically_interpolate_diag_field(rc, G_r, hv, obc_u, obc_v, .true., .false., pm, xu, iu)
  call check_real(error, rel_diff(iu(isB:ieB,js:je,:), iux(isB:ieB,js:je,:)), 0.0, &
                  more="interpolated depths at u points with a mask use the open boundary", thr=1.0e-12)
  pm => mv
  call vertically_interpolate_diag_field(rc, G_r, hv, obc_u, obc_v, .false., .true., pm, xv, iv)
  call check_real(error, rel_diff(iv(is:ie,jsB:jeB,:), ivx(is:ie,jsB:jeB,:)), 0.0, &
                  more="interpolated depths at v points with a mask use the open boundary", thr=1.0e-12)

  ! Reintegration of an extensive field, which is the field times the thickness
  allocate(eT, mold=fT) ; allocate(eu, mold=fu) ; allocate(ev, mold=fv)
  eT(:,:,:) = fT(:,:,:) * hv(:,:,:)
  do j=js,je ; do i=isB,ieB
    in = i ; if (obc_u(i,j) < 0) in = i + 1
    eu(i,j,:) = 0.5 * (eT(i,j,:) + eT(i+1,j,:))
    if (obc_u(i,j) /= 0) eu(i,j,:) = eT(in,j,:)
  enddo ; enddo
  do j=jsB,jeB ; do i=is,ie
    jn = j ; if (obc_v(i,j) < 0) jn = j + 1
    ev(i,j,:) = 0.5 * (eT(i,j,:) + eT(i,j+1,:))
    if (obc_v(i,j) /= 0) ev(i,j,:) = eT(i,jn,:)
  enddo ; enddo
  call vertically_reintegrate_diag_field(rc, G_r, hv, rc%h, obc_u, obc_v, .false., .false., nomask, eT, rT)
  pm => mT
  call vertically_reintegrate_diag_field(rc, G_r, hv, rc%h, obc_u, obc_v, .false., .false., pm, eT, rTm)
  call check_real(error, rel_diff(rT(is:ie,js:je,:), rTm(is:ie,js:je,:)), 0.0, &
                  more="reintegrated field at tracer points does not depend on a mask of ones", thr=1.0e-14)
  call check_real(error, sum(rT(is+1,js+1,:)), sum(eT(is+1,js+1,:)), &
                  more="the sum of a reintegrated extensive field is conserved", thr=1.0e-12*sum(abs(eT(is+1,js+1,:))))
  call vertically_reintegrate_diag_field(rc, G_r, hv, rc%h, obc_u, obc_v, .true., .false., nomask, eu, ru)
  pm => mu ; mu(:,:,:) = 1.0
  call vertically_reintegrate_diag_field(rc, G_r, hv, rc%h, obc_u, obc_v, .true., .false., pm, eu, rum)
  call check_real(error, rel_diff(ru(isB:ieB,js:je,:), rum(isB:ieB,js:je,:)), 0.0, &
                  more="reintegrated field at u points does not depend on a mask of ones", thr=1.0e-14)
  call check_real(error, rel_diff(ru(is+1:is+1,js:js,:), rT(is+2:is+2,js:js,:)), 0.0, &
                  more="reintegrated field at a western open boundary is that of the column to its east", thr=1.0e-12)
  call check_real(error, rel_diff(ru(is+2:is+2,js+1:js+1,:), rT(is+2:is+2,js+1:js+1,:)), 0.0, &
                  more="reintegrated field at an eastern open boundary is that of the column to its west", thr=1.0e-12)
  call vertically_reintegrate_diag_field(rc, G_r, hv, rc%h, obc_u, obc_v, .false., .true., nomask, ev, rv)
  pm => mv
  call vertically_reintegrate_diag_field(rc, G_r, hv, rc%h, obc_u, obc_v, .false., .true., pm, ev, rvm)
  call check_real(error, rel_diff(rv(is:ie,jsB:jeB,:), rvm(is:ie,jsB:jeB,:)), 0.0, &
                  more="reintegrated field at v points does not depend on a mask of ones", thr=1.0e-14)
  call check_real(error, rel_diff(rv(is:is,js+1:js+1,:), rT(is:is,js+2:js+2,:)), 0.0, &
                  more="reintegrated field at a southern open boundary is that of the column to its north", &
                  thr=1.0e-12)
  call check_real(error, rel_diff(rv(is+1:is+1,js+2:js+2,:), rT(is+1:is+1,js+2:js+2,:)), 0.0, &
                  more="reintegrated field at a northern open boundary is that of the column to its south", &
                  thr=1.0e-12)

  ! Restore the diagnostic grids from the state
  call diag_update_remap_grids(diag_r)
end subroutine test_direct

!> Fields are remapped to the diagnostic vertical coordinates and written, which is checked by reading the
!! output file.  A field that is the same at every depth is unchanged by the remapping, a profile has the same
!! thickness-weighted sum over the column before and after (as the mean is conserved), a vertically integrated
!! field is conserved by its sum, and a field that is a linear function of depth at the interfaces is exactly
!! interpolated to the interfaces of the new layers.  The sums of a profile with an alternate thickness are
!! those of that thickness.
subroutine test_remap_output(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real, allocatable :: a3(:,:,:), au(:,:,:), av(:,:,:), ai(:,:,:), aext(:,:,:), h_alt(:,:,:) ! Posted fields
  real, allocatable :: expect3(:,:,:) ! The values expected in the file [a]
  real, allocatable :: vals(:) ! The values in the file [a]
  integer :: n ! The number of values
  integer :: id_c, id_p, id_i, id_u, id_v, id_e, id_a, id_sp, id_si, id_su ! Diagnostic ids
  integer :: id_dd(19) ! Ids of the downsampled diagnostics
  integer :: id_ar(2) ! Ids of the diagnostics of the areas of the tracer and corner cells
  integer :: id_st(7) ! Ids of the diagnostics at staggered points
  real, allocatable :: sB(:,:,:), sBi(:,:,:), sCui(:,:,:), sCvi(:,:,:) ! Fields at staggered points [H ~> m or kg m-2]
  real, allocatable :: sxu(:,:,:), sxv(:,:,:), sxB(:,:,:) ! Integrated fields at staggered points [H ~> m or kg m-2]
  real, allocatable :: d3(:,:,:), d3u(:,:,:), d3v(:,:,:) ! Fields to downsample in layers [H ~> m or kg m-2]
  real, allocatable :: d2(:,:), d2u(:,:), d2v(:,:) ! Fields to downsample without layers [H ~> m or kg m-2]
  integer :: i, j, k, is, ie, js, je, isB, ieB, nk, ncid, ierr, ni, nj ! Indices
  real :: m_to_H, H_to_m, depth(6) ! Unit conversions and the depths of the interfaces [m]
  type(time_type) :: t_post ! The time of the posts
  real, allocatable :: expect_w(:,:,:) ! The values expected for the means weighted by the thicknesses [a]
  real, allocatable :: m3(:,:,:), m2(:,:) ! Masks of the points of the fields that are posted with masks [nondim]
  real :: half, sum_w, sum_fw, w ! Half of dL - 1, and sums for the weighted means [nondim] and [a]
  logical :: dd_on, rd_on ! True if only the downsampled or only the remapped diagnostics are requested
  integer :: dL, no, i0, j0, ii, jj ! The downsampling factor, the points downsampled and indices

  call build_model()
  nk = GV_r%ke
  if (obc_dir /= 0) then
    do k=1,GV_r%ke ; do j=G_r%jsd,G_r%jed ; do i=G_r%isd,G_r%ied
      h_r(i,j,k) = h_thick(i, j, k) * GV_r%m_to_H
    enddo ; enddo ; enddo
  endif
  is = G_r%isc ; ie = G_r%iec ; js = G_r%jsc ; je = G_r%jec ; isB = G_r%IscB ; ieB = G_r%IecB
  m_to_H = GV_r%m_to_H ; H_to_m = GV_r%H_to_m
  t_post = set_time(post_secs)
  depth(1) = 0.0 ; do k=1,nk ; depth(k+1) = depth(k) + h_layers(k) ; enddo

  allocate(a3(G_r%isd:G_r%ied, G_r%jsd:G_r%jed, nk), aext(G_r%isd:G_r%ied, G_r%jsd:G_r%jed, nk))
  allocate(ai(G_r%isd:G_r%ied, G_r%jsd:G_r%jed, nk+1), h_alt(G_r%isd:G_r%ied, G_r%jsd:G_r%jed, nk))
  allocate(au(G_r%IsdB:G_r%IedB, G_r%jsd:G_r%jed, nk), av(G_r%isd:G_r%ied, G_r%JsdB:G_r%JedB, nk))
  do j=G_r%jsd,G_r%jed ; do i=G_r%isd,G_r%ied
    do k=1,nk
      a3(i,j,k) = (10.0*real(k) + 10.0*real(j) + real(i)) * m_to_H
      aext(i,j,k) = 0.5 * h_layers(k) * m_to_H
    enddo
    do k=1,nk+1 ; ai(i,j,k) = (depth(k) + 10.0*real(j) + real(i)) * m_to_H ; enddo
  enddo ; enddo
  au(:,:,:) = 7.5 * m_to_H ; av(:,:,:) = 7.5 * m_to_H
  h_alt(:,:,1) = 250.0 * m_to_H ; h_alt(:,:,2) = 250.0 * m_to_H ; h_alt(:,:,3) = 250.0 * m_to_H
  h_alt(:,:,4) = 125.0 * m_to_H ; h_alt(:,:,5) = 125.0 * m_to_H

  ! The areas and the volume of the cells are cell measures of the diagnostics that are registered later
  dd_on = want_dsamp .and. (.not.want_remap) ; rd_on = want_remap .and. (.not.want_dsamp)
  id_ar(1) = register_diag_field('ocean_model', 'areacello', diag_r%axesT1, set_time(0), 'Cell area', 'm2', &
                                 conversion=US_r%L_to_m**2)
  id_ar(2) = register_diag_field('ocean_model', 'areacello_bu', diag_r%axesB1, set_time(0), 'Corner cell area', 'm2', &
                                 conversion=US_r%L_to_m**2)
  if (all(id_ar > 0)) call diag_register_area_ids(diag_r, id_area_t=id_ar(1), id_area_q=id_ar(2))
  call register_cell_measure(G_r, diag_r, set_time(0))
  if (rd_on) then
    call check(error, id_ar(1) > 0 .and. id_ar(2) > 0, .true., more="the diagnostics of the areas have positive ids")
    call check(error, diag_r%axesTL%id_area, diag_r%diags(id_ar(1))%fms_diag_id, &
               more="the area of the tracer cells is attached to the axes of the layers")
    call check(error, diag_r%axesBL%id_area, diag_r%diags(id_ar(2))%fms_diag_id, &
               more="the area of the corner cells is attached to the axes of the layers at corners")
    call check(error, diag_get_volume_cell_measure_dm_id(diag_r) > 0, .true., &
               more="the volume of the cells is a cell measure")
  endif
  id_c = register_diag_field('ocean_model', 'dz_TLc', diag_r%axesTL, set_time(0), 'Constant in depth', 'm', &
                             conversion=H_to_m)
  id_p = register_diag_field('ocean_model', 'dz_TLp', diag_r%axesTL, set_time(0), 'Profile', 'm', &
                             conversion=H_to_m)
  id_i = register_diag_field('ocean_model', 'dz_Ti', diag_r%axesTi, set_time(0), 'Linear in depth', 'm', &
                             conversion=H_to_m)
  id_u = register_diag_field('ocean_model', 'dz_CuL', diag_r%axesCuL, set_time(0), 'Constant at u', 'm', &
                             conversion=H_to_m)
  id_v = register_diag_field('ocean_model', 'dz_CvL', diag_r%axesCvL, set_time(0), 'Constant at v', 'm', &
                             conversion=H_to_m)
  id_e = register_diag_field('ocean_model', 'dz_ext', diag_r%axesTL, set_time(0), 'Integrated', 'm', &
                             v_extensive=.true., conversion=H_to_m)
  id_a = register_diag_field('ocean_model', 'dz_alt', diag_r%axesTL, set_time(0), 'Profile of another grid', 'm', &
                             conversion=H_to_m)
  id_sp = register_diag_field('ocean_model', 'ds_TLp', diag_r%axesTL, set_time(0), 'Profile', 'm', &
                              conversion=H_to_m)
  id_si = register_diag_field('ocean_model', 'ds_Ti', diag_r%axesTi, set_time(0), 'Linear in depth', 'm', &
                              conversion=H_to_m)
  id_su = register_diag_field('ocean_model', 'ds_ext', diag_r%axesTL, set_time(0), 'Integrated', 'm', &
                              v_extensive=.true., conversion=H_to_m)
  call check(error, all([id_p, id_i, id_e] > 0), want_remap, &
             more="the diagnostics with downsampling on the z* coordinate have positive ids if they are requested")
  call check(error, all([id_c, id_p, id_i, id_u, id_v, id_e, id_a, id_sp, id_si, id_su] > 0), rd_on, &
             more="the diagnostics in the z* and sigma coordinates have positive ids if they are requested")

  ! Fields at the staggered points, which are remapped with the thicknesses averaged to those points.
  allocate(sB(G_r%IsdB:G_r%IedB, G_r%JsdB:G_r%JedB, nk), sxB(G_r%IsdB:G_r%IedB, G_r%JsdB:G_r%JedB, nk))
  allocate(sBi(G_r%IsdB:G_r%IedB, G_r%JsdB:G_r%JedB, nk+1))
  allocate(sCui(G_r%IsdB:G_r%IedB, G_r%jsd:G_r%jed, nk+1), sxu(G_r%IsdB:G_r%IedB, G_r%jsd:G_r%jed, nk))
  allocate(sCvi(G_r%isd:G_r%ied, G_r%JsdB:G_r%JedB, nk+1), sxv(G_r%isd:G_r%ied, G_r%JsdB:G_r%JedB, nk))
  sB(:,:,:) = 5.5 * m_to_H
  do k=1,nk
    sxB(:,:,k) = 0.5 * h_layers(k) * m_to_H ; sxu(:,:,k) = 0.5 * h_layers(k) * m_to_H
    sxv(:,:,k) = 0.5 * h_layers(k) * m_to_H
  enddo
  do k=1,nk+1
    sBi(:,:,k) = depth(k) * m_to_H ; sCui(:,:,k) = depth(k) * m_to_H ; sCvi(:,:,k) = depth(k) * m_to_H
  enddo
  id_st(1) = register_diag_field('ocean_model', 'dz_BL', diag_r%axesBL, set_time(0), 'Constant at q', 'm', &
                                 conversion=H_to_m)
  id_st(2) = register_diag_field('ocean_model', 'dz_Bi', diag_r%axesBi, set_time(0), 'Depth at q', 'm', &
                                 conversion=H_to_m)
  id_st(3) = register_diag_field('ocean_model', 'dz_Cui', diag_r%axesCui, set_time(0), 'Depth at u', 'm', &
                                 conversion=H_to_m)
  id_st(4) = register_diag_field('ocean_model', 'dz_Cvi', diag_r%axesCvi, set_time(0), 'Depth at v', 'm', &
                                 conversion=H_to_m)
  id_st(5) = register_diag_field('ocean_model', 'dz_extB', diag_r%axesBL, set_time(0), 'Integrated at q', 'm', &
                                 v_extensive=.true., conversion=H_to_m)
  id_st(6) = register_diag_field('ocean_model', 'dz_extu', diag_r%axesCuL, set_time(0), 'Integrated at u', 'm', &
                                 v_extensive=.true., conversion=H_to_m)
  id_st(7) = register_diag_field('ocean_model', 'dz_extv', diag_r%axesCvL, set_time(0), 'Integrated at v', 'm', &
                                 v_extensive=.true., conversion=H_to_m)
  call check(error, all(id_st([3, 4, 6, 7]) > 0), rd_on, &
             more="the diagnostics at u and v points on the z* coordinate have positive ids if requested")
  ! Remapping to the diagnostic coordinates is not implemented for q points, so there are no variants of the
  ! diagnostics that are requested on them.
  call check(error, all(id_st([1, 2, 5]) < 0), more="diagnostics at q points are not registered on remapped axes")

  ! Diagnostics that are downsampled by a factor of 2 with each of the methods of combining the points.
  allocate(d3(G_r%isd:G_r%ied, G_r%jsd:G_r%jed, nk), d2(G_r%isd:G_r%ied, G_r%jsd:G_r%jed))
  allocate(d3u(G_r%IsdB:G_r%IedB, G_r%jsd:G_r%jed, nk), d2u(G_r%IsdB:G_r%IedB, G_r%jsd:G_r%jed))
  allocate(d3v(G_r%isd:G_r%ied, G_r%JsdB:G_r%JedB, nk), d2v(G_r%isd:G_r%ied, G_r%JsdB:G_r%JedB))
  do j=G_r%jsd,G_r%jed ; do i=G_r%isd,G_r%ied
    d2(i,j) = dval(i, j, 0) * m_to_H
    do k=1,nk ; d3(i,j,k) = dval(i, j, k) * m_to_H ; enddo
  enddo ; enddo
  do j=G_r%jsd,G_r%jed ; do i=G_r%IsdB,G_r%IedB
    d2u(i,j) = dval(i, j, 0) * m_to_H
    do k=1,nk ; d3u(i,j,k) = dval(i, j, k) * m_to_H ; enddo
  enddo ; enddo
  do j=G_r%JsdB,G_r%JedB ; do i=G_r%isd,G_r%ied
    d2v(i,j) = dval(i, j, 0) * m_to_H
    do k=1,nk ; d3v(i,j,k) = dval(i, j, k) * m_to_H ; enddo
  enddo ; enddo
  id_dd(1) = register_diag_field('ocean_model', 'dd_TL_mmm', diag_r%axesTL, set_time(0), 'Mean', 'm', &
        x_cell_method='mean', y_cell_method='mean', v_cell_method='mean', conversion=H_to_m)
  id_dd(2) = register_diag_field('ocean_model', 'dd_TL_sss', diag_r%axesTL, set_time(0), 'Sum', 'm', &
        x_cell_method='sum', y_cell_method='sum', v_cell_method='sum', conversion=H_to_m)
  id_dd(3) = register_diag_field('ocean_model', 'dd_CuL_pmm', diag_r%axesCuL, set_time(0), 'Mean', 'm', &
        x_cell_method='point', y_cell_method='mean', v_cell_method='mean', conversion=H_to_m)
  id_dd(4) = register_diag_field('ocean_model', 'dd_CuL_pss', diag_r%axesCuL, set_time(0), 'Sum', 'm', &
        x_cell_method='point', y_cell_method='sum', v_cell_method='sum', conversion=H_to_m)
  id_dd(5) = register_diag_field('ocean_model', 'dd_CvL_mpm', diag_r%axesCvL, set_time(0), 'Mean', 'm', &
        x_cell_method='mean', y_cell_method='point', v_cell_method='mean', conversion=H_to_m)
  id_dd(6) = register_diag_field('ocean_model', 'dd_CvL_sps', diag_r%axesCvL, set_time(0), 'Sum', 'm', &
        x_cell_method='sum', y_cell_method='point', v_cell_method='sum', conversion=H_to_m)
  id_dd(7) = register_diag_field('ocean_model', 'dd_T1_mmp', diag_r%axesT1, set_time(0), 'Mean', 'm', &
        x_cell_method='mean', y_cell_method='mean', v_cell_method='point', conversion=H_to_m)
  id_dd(8) = register_diag_field('ocean_model', 'dd_T1_ssp', diag_r%axesT1, set_time(0), 'Mean', 'm', &
        x_cell_method='sum', y_cell_method='sum', v_cell_method='point', conversion=H_to_m)
  id_dd(9) = register_diag_field('ocean_model', 'dd_Cu1_pmp', diag_r%axesCu1, set_time(0), 'Mean', 'm', &
        x_cell_method='point', y_cell_method='mean', v_cell_method='point', conversion=H_to_m)
  id_dd(10) = register_diag_field('ocean_model', 'dd_Cu1_psp', diag_r%axesCu1, set_time(0), 'Sum', 'm', &
        x_cell_method='point', y_cell_method='sum', v_cell_method='point', conversion=H_to_m)
  id_dd(11) = register_diag_field('ocean_model', 'dd_Cv1_mpp', diag_r%axesCv1, set_time(0), 'Mean', 'm', &
        x_cell_method='mean', y_cell_method='point', v_cell_method='point', conversion=H_to_m)
  id_dd(12) = register_diag_field('ocean_model', 'dd_Cv1_spp', diag_r%axesCv1, set_time(0), 'Sum', 'm', &
        x_cell_method='sum', y_cell_method='point', v_cell_method='point', conversion=H_to_m)
  id_dd(13) = register_diag_field('ocean_model', 'dd_TL_mmp', diag_r%axesTL, set_time(0), 'Mean', 'm', &
        x_cell_method='mean', y_cell_method='mean', v_cell_method='point', conversion=H_to_m)
  id_dd(14) = register_diag_field('ocean_model', 'dd_TL_mms', diag_r%axesTL, set_time(0), 'Mean', 'm', &
        x_cell_method='mean', y_cell_method='mean', v_cell_method='sum', conversion=H_to_m)
  id_dd(15) = register_diag_field('ocean_model', 'dd_TL_mmmk', diag_r%axesTL, set_time(0), 'Mean', 'm', &
        x_cell_method='mean', y_cell_method='mean', v_cell_method='mean', conversion=H_to_m)
  id_dd(16) = register_diag_field('ocean_model', 'dd_T1_mmpk', diag_r%axesT1, set_time(0), 'Mean', 'm', &
        x_cell_method='mean', y_cell_method='mean', v_cell_method='point', conversion=H_to_m)
  id_dd(17) = register_diag_field('ocean_model', 'dd_T1_mmpc', diag_r%axesT1, set_time(0), 'Mean', 'm', &
        x_cell_method='mean', y_cell_method='mean', v_cell_method='point', conversion=H_to_m)
  id_dd(18) = register_diag_field('ocean_model', 'dd_Cu1_pmpc', diag_r%axesCu1, set_time(0), 'Mean', 'm', &
        x_cell_method='point', y_cell_method='mean', v_cell_method='point', conversion=H_to_m)
  id_dd(19) = register_diag_field('ocean_model', 'dd_Cv1_mppc', diag_r%axesCv1, set_time(0), 'Mean', 'm', &
        x_cell_method='mean', y_cell_method='point', v_cell_method='point', conversion=H_to_m)
  call check(error, all(id_dd > 0), dd_on, &
             more="the downsampled diagnostics have positive ids if they are requested")

  ! The third diagnostic coordinate has no diagnostic, so it is removed when the registration is closed.
  call diag_mediator_close_registration(diag_r)
  call check(error, diag_r%diag_remap_cs(3)%nz, 0, more="the coordinate with no diagnostics is no longer used")
  if (want_remap) then
    call check(error, diag_r%diag_remap_cs(1)%nz, 3, more="the z* coordinate that is used has 3 layers")
  else
    call check(error, diag_r%diag_remap_cs(1)%nz, 0, more="the z* coordinate is not used if it has no diagnostics")
  endif

  ! The grids at the start of the step, which are used for vertically integrated fields.
  call diag_update_remap_grids(diag_r, update_extensive=.true.)
  call enable_averaging(86400.0*US_r%s_to_T, t_post, diag_r)
  if (id_c > 0) call post_data(id_c, a3*0.0 + 3.0*m_to_H, diag_r)
  if (id_p > 0) call post_data(id_p, a3, diag_r)
  if (id_i > 0) call post_data(id_i, ai, diag_r)
  if (id_u > 0) call post_data(id_u, au, diag_r)
  if (id_v > 0) call post_data(id_v, av, diag_r)
  if (id_e > 0) call post_data(id_e, aext, diag_r)
  if (id_a > 0) call post_data(id_a, a3, diag_r, alt_h=h_alt)
  if (id_sp > 0) call post_data(id_sp, a3, diag_r)
  if (id_si > 0) call post_data(id_si, ai, diag_r)
  if (id_su > 0) call post_data(id_su, aext, diag_r)
  if (rd_on) then
    call post_data(id_st(3), sCui, diag_r) ; call post_data(id_st(4), sCvi, diag_r)
    call post_data(id_st(6), sxu, diag_r) ; call post_data(id_st(7), sxv, diag_r)
  endif
  if (dd_on) call post_data(id_dd(1), d3, diag_r)
  if (dd_on) call post_data(id_dd(2), d3, diag_r)
  if (dd_on) call post_data(id_dd(3), d3u, diag_r)
  if (dd_on) call post_data(id_dd(4), d3u, diag_r)
  if (dd_on) call post_data(id_dd(5), d3v, diag_r)
  if (dd_on) call post_data(id_dd(6), d3v, diag_r)
  if (dd_on) call post_data(id_dd(7), d2, diag_r)
  if (dd_on) call post_data(id_dd(8), d2, diag_r)
  if (dd_on) call post_data(id_dd(9), d2u, diag_r)
  if (dd_on) call post_data(id_dd(10), d2u, diag_r)
  if (dd_on) call post_data(id_dd(11), d2v, diag_r)
  if (dd_on) call post_data(id_dd(12), d2v, diag_r)
  if (dd_on) call post_data(id_dd(13), d3, diag_r)
  if (dd_on) call post_data(id_dd(14), d3, diag_r)
  ! Fields that are posted with masks, which have all of the points of one block masked, and one of the points of
  ! the next block masked.  The first block is the one with the first points of the computational domain.
  allocate(m3(G_r%isd:G_r%ied, G_r%jsd:G_r%jed, nk), source=1.0)
  allocate(m2(G_r%isd:G_r%ied, G_r%jsd:G_r%jed), source=1.0)
  m3(is:is+dsamp_fac-1, js:js+dsamp_fac-1, :) = 0.0 ; m2(is:is+dsamp_fac-1, js:js+dsamp_fac-1) = 0.0
  m3(is+dsamp_fac, js, :) = 0.0 ; m2(is+dsamp_fac, js) = 0.0
  if (dd_on) call post_data(id_dd(15), d3, diag_r, mask=m3)
  if (dd_on) call post_data(id_dd(16), d2, diag_r, mask=m2)
  ! The means of the points of the faces and cells that are posted with the shape of the computational domain, which
  ! should be the same as the fields on the data domain.
  if (dd_on) call post_data(id_dd(17), d2(is:ie, js:je), diag_r, mask=G_r%mask2dT(is:ie, js:je))
  if (dd_on) call post_data(id_dd(18), d2u(isB:ieB, js:je), diag_r, mask=G_r%mask2dCu(isB:ieB, js:je))
  if (dd_on) call post_data(id_dd(19), d2v(is:ie, G_r%JscB:G_r%JecB), diag_r, &
                            mask=G_r%mask2dCv(is:ie, G_r%JscB:G_r%JecB))
  call disable_averaging(diag_r)

  call diag_mediator_end(t_post, diag_r, end_diag_manager=.true.)
  ierr = nf90_open("unit_test_diags.nc", nf90_nowrite, ncid)
  call check(error, ierr == nf90_noerr, more="the diagnostic file can be opened")
  if (ierr /= nf90_noerr) return

  ni = ie - is + 1 ; nj = je - js + 1
  if (rd_on) then
    ! The constant field is unchanged by remapping.
    allocate(expect3(ni, nj, 3))
    expect3(:,:,:) = 3.0
    call check_var(error, ncid, "dz_TLc", expect3)
    deallocate(expect3)

    ! The thickness-weighted sums of the profile are conserved by remapping, in both coordinates.
    call check_column_sums(error, ncid, "dz_TLp", 3, 1000.0/3.0, 1.0, h_layers)
    call check_column_sums(error, ncid, "ds_TLp", 4, 250.0, 1.0, h_layers)
    call check_column_sums(error, ncid, "dz_alt", 3, 1000.0/3.0, 1.0, [250.0, 250.0, 250.0, 125.0, 125.0])

    ! The vertically integrated field is conserved by the sum over the layers.
    call check_column_sums(error, ncid, "dz_ext", 3, 1.0, 0.0, h_layers)
    call check_column_sums(error, ncid, "ds_ext", 4, 1.0, 0.0, h_layers)

    ! The field that is linear in depth at the interfaces is exact at the interfaces of the new layers, which are
    ! at depths of 0, 1000/3, 2000/3 and 1000 m for z* and every 250 m for sigma.
    allocate(expect3(ni, nj, 4))
    do k=1,4 ; do j=1,nj ; do i=1,ni
      expect3(i,j,k) = 1000.0*real(k-1)/3.0 + 10.0*real(js+j-1) + real(is+i-1)
    enddo ; enddo ; enddo
    call check_var(error, ncid, "dz_Ti", expect3)
    deallocate(expect3)
    allocate(expect3(ni, nj, 5))
    do k=1,5 ; do j=1,nj ; do i=1,ni
      expect3(i,j,k) = 250.0*real(k-1) + 10.0*real(js+j-1) + real(is+i-1)
    enddo ; enddo ; enddo
    call check_var(error, ncid, "ds_Ti", expect3)
    deallocate(expect3)

    ! Fields at the other staggered points, that are constants or depend only on depth, are the same at every point
    ! that is not masked.  The new interfaces are at 0, 1000/3, 2000/3 and 1000 m, and an integrated field is the
    ! sum of the integrals over the source layers that are in each layer, which is half of the thickness.
    call check_layers_unmasked(error, ncid, "dz_Cui", [0.0, 1000.0/3.0, 2000.0/3.0, 1000.0], &
                               G_r%mask2dCu(G_r%IscB:G_r%IecB, js:je))
    call check_layers_unmasked(error, ncid, "dz_Cvi", [0.0, 1000.0/3.0, 2000.0/3.0, 1000.0], &
                               G_r%mask2dCv(is:ie, G_r%JscB:G_r%JecB))
    call check_layers_unmasked(error, ncid, "dz_extu", [1000.0/6.0, 1000.0/6.0, 1000.0/6.0], &
                               G_r%mask2dCu(G_r%IscB:G_r%IecB, js:je))
    call check_layers_unmasked(error, ncid, "dz_extv", [1000.0/6.0, 1000.0/6.0, 1000.0/6.0], &
                               G_r%mask2dCv(is:ie, G_r%JscB:G_r%JecB))
    ! The horizontal averages of fields that are the same at every point are that value, for fields at u and v
    ! points, and for integrated fields, which are averaged without weighting by thickness.
    call check_layers_unmasked(error, ncid, "dz_CuL_xyave", [7.5, 7.5, 7.5], reshape([1.0], [1, 1]))
    call check_layers_unmasked(error, ncid, "dz_CvL_xyave", [7.5, 7.5, 7.5], reshape([1.0], [1, 1]))
    call check_layers_unmasked(error, ncid, "dz_extu_xyave", [1000.0/6.0, 1000.0/6.0, 1000.0/6.0], &
                               reshape([1.0], [1, 1]))
    call check_layers_unmasked(error, ncid, "dz_extv_xyave", [1000.0/6.0, 1000.0/6.0, 1000.0/6.0], &
                               reshape([1.0], [1, 1]))
    ! The horizontal average of the profile over the points, with the means 4.5 of i and j (49.5 of 10 j + i),
    ! has the same thickness-weighted sum over the column as the source: 10 sum(k h_k) + 49.5 * 1000 = 85500.
    call read_var(ncid, "dz_TLp_xyave", vals, n)
    call check(error, n, 3, more="number of layers of the horizontal average of dz_TLp")
    if (n == 3) call check_real(error, (1000.0/3.0)*sum(vals), 85500.0, more="column sum of the horizontal average", &
                                thr=1.0e-6*85500.0)
    ! The averages over interface fields, with the means of 10 j + i of 49.5, and of the extensive field at tracer
    ! points are the values at the new interfaces and the integral of each layer.
    call check_layers_unmasked(error, ncid, "dz_Ti_xyave", &
                               [49.5, 1000.0/3.0 + 49.5, 2000.0/3.0 + 49.5, 1049.5], reshape([1.0], [1, 1]))
    call check_layers_unmasked(error, ncid, "dz_Cui_xyave", [0.0, 1000.0/3.0, 2000.0/3.0, 1000.0], &
                               reshape([1.0], [1, 1]))
    call check_layers_unmasked(error, ncid, "dz_Cvi_xyave", [0.0, 1000.0/3.0, 2000.0/3.0, 1000.0], &
                               reshape([1.0], [1, 1]))
    call check_layers_unmasked(error, ncid, "dz_ext_xyave", [1000.0/6.0, 1000.0/6.0, 1000.0/6.0], &
                               reshape([1.0], [1, 1]))
    ! The velocities that are the same everywhere are also unchanged at the points that are not masked.
    call check_constant_unmasked(error, ncid, "dz_CuL", 7.5, G_r%mask2dCu(isB:ieB, js:je), 3)
    call check_constant_unmasked(error, ncid, "dz_CvL", 7.5, G_r%mask2dCv(is:ie, G_r%JscB:G_r%JecB), 3)
  endif
  if (want_remap .and. want_dsamp) then
    ! The remapped diagnostics that are downsampled are means over blocks of dL by dL points, which here all have
    ! the same weights, of the remapped fields.  The sums over layers of the remapped profile are those of the
    ! source layers at the mean of the positions of the points of the block, and the field that is linear in depth
    ! at the interfaces is exact at the interfaces of the new layers.
    dL = dsamp_fac ; no = ni_grid / dL ; half = 0.5 * real(dL - 1)
    call check_column_sums(error, ncid, "dz_TLp", 3, 1000.0/3.0, 1.0, h_layers, dL)
    call check_column_sums(error, ncid, "dz_ext", 3, 1.0, 0.0, h_layers, dL)
    allocate(expect3(no, no, 4))
    do k=1,4 ; do j=1,no ; do i=1,no
      expect3(i,j,k) = 1000.0*real(k-1)/3.0 + 10.0*(real(js + dL*(j-1)) + half) + (real(is + dL*(i-1)) + half)
    enddo ; enddo ; enddo
    call check_var(error, ncid, "dz_Ti", expect3)
    deallocate(expect3)
  endif
  if (dd_on) then
    ! The downsampled fields at h-points are the means or sums over blocks of dL by dL points, which have the
    ! first points at i = is + dL (ib - 1) and j = js + dL (jb - 1).  The field is 100 k + 10 j + i, so the sum of
    ! a block is dL**2 times the mean of its points, which is 100 k + 10 (j0 + (dL-1)/2) + (i0 + (dL-1)/2).  The
    ! mean over volumes weights the points by their thicknesses, which are the same everywhere unless the
    ! open boundary faces are in every face, and the mean over areas weights them equally.
    dL = dsamp_fac ; no = ni_grid / dL ; half = 0.5 * real(dL - 1)
    allocate(expect3(no, no, nk), expect_w(no, no, nk))
    do k=1,nk ; do j=1,no ; do i=1,no
      i0 = is + dL*(i-1) ; j0 = js + dL*(j-1)
      expect3(i,j,k) = dval(i0, j0, k) + 11.0*half
      sum_w = 0.0 ; sum_fw = 0.0
      do jj=0,dL-1 ; do ii=0,dL-1
        w = 1.0 ; if (obc_dir /= 0) w = h_thick(i0+ii, j0+jj, k)
        sum_w = sum_w + w ; sum_fw = sum_fw + w*dval(i0+ii, j0+jj, k)
      enddo ; enddo
      expect_w(i,j,k) = sum_fw / sum_w
    enddo ; enddo ; enddo
    call check_var(error, ncid, "dd_TL_mmm", expect_w)
    call check_var(error, ncid, "dd_TL_sss", real(dL*dL)*expect3)
    ! The area-weighted mean of the layers, with the vertical method that is not a mean, is the mean of the points.
    call check_var(error, ncid, "dd_TL_mmp", expect3)
    call check_var(error, ncid, "dd_TL_mms", expect3)
    deallocate(expect3, expect_w)
    allocate(expect3(no, no, 1))
    do j=1,no ; do i=1,no
      expect3(i,j,1) = dval(is + dL*(i-1), js + dL*(j-1), 0) + 11.0*half
    enddo ; enddo
    call check_var(error, ncid, "dd_T1_mmp", expect3)
    call check_var(error, ncid, "dd_T1_ssp", real(dL*dL)*expect3)
    deallocate(expect3)
    ! The means with a mask have the first block missing, and the means of the points that are not masked in the
    ! second block.
    allocate(expect3(no, no, nk), expect_w(no, no, 1))
    do k=1,nk ; do j=1,no ; do i=1,no
      i0 = is + dL*(i-1) ; j0 = js + dL*(j-1)
      sum_w = 0.0 ; sum_fw = 0.0
      do jj=0,dL-1 ; do ii=0,dL-1
        if (m3(i0+ii, j0+jj, k) > 0.5) then
          w = 1.0 ; if (obc_dir /= 0) w = h_thick(i0+ii, j0+jj, k)
          sum_w = sum_w + w ; sum_fw = sum_fw + w*dval(i0+ii, j0+jj, k)
        endif
      enddo ; enddo
      expect3(i,j,k) = missing ; if (sum_w > 0.0) expect3(i,j,k) = sum_fw / sum_w
    enddo ; enddo ; enddo
    call check_var(error, ncid, "dd_TL_mmmk", expect3)
    deallocate(expect3)
    allocate(expect3(no, no, 1))
    do j=1,no ; do i=1,no
      i0 = is + dL*(i-1) ; j0 = js + dL*(j-1)
      sum_w = 0.0 ; sum_fw = 0.0
      do jj=0,dL-1 ; do ii=0,dL-1
        if (m2(i0+ii, j0+jj) > 0.5) then ; sum_w = sum_w + 1.0 ; sum_fw = sum_fw + dval(i0+ii, j0+jj, 0) ; endif
      enddo ; enddo
      expect3(i,j,1) = missing ; if (sum_w > 0.0) expect3(i,j,1) = sum_fw / sum_w
    enddo ; enddo
    call check_var(error, ncid, "dd_T1_mmpk", expect3)
    deallocate(expect3, expect_w)
    ! The sum of dL points that are the same weight is dL times their mean, which is checked for the points on
    ! the faces of the cells, wherever the points are not masked.
    call check_ratio(error, ncid, "dd_T1_mmpc", "dd_T1_mmp", 1.0)
    call check_ratio(error, ncid, "dd_Cu1_pmpc", "dd_Cu1_pmp", 1.0)
    call check_ratio(error, ncid, "dd_Cv1_mppc", "dd_Cv1_mpp", 1.0)
    if (obc_dir == 0) then
      call check_ratio(error, ncid, "dd_CuL_pss", "dd_CuL_pmm", real(dL))
      call check_ratio(error, ncid, "dd_CvL_sps", "dd_CvL_mpm", real(dL))
      call check_ratio(error, ncid, "dd_Cu1_psp", "dd_Cu1_pmp", real(dL))
      call check_ratio(error, ncid, "dd_Cv1_spp", "dd_Cv1_mpp", real(dL))
      ! The values of the unmasked points in the mean of the face points increase by 10 j from one block to the next
      call check_step(error, ncid, "dd_Cu1_pmp", no, 10.0*real(dL))
      call check_step(error, ncid, "dd_CuL_pmm", no, 10.0*real(dL))
    elseif (.not.want_sym) then
      ! This is not checked with symmetric memory because the thicknesses and the open boundary directions that are
      ! used for the face means there are those of cells and faces that are one point away from the faces that are
      ! downsampled.  The arrays of the faces have a point at the western or southern boundary that the arrays of
      ! the cells do not, but downsample_field_3d and downsample_field_2d in MOM_diag_mediator.F90 index both with
      ! the same i-index or j-index (diag_cs%h and diag_cs%OBC_u, diag_cs%OBC_v at lines 4713-4718 and 4747-4754).
      call check_face_means(error, ncid, dL, no, nk, is, js, G_r%IscB, G_r%JscB, obc_dir)
    endif
  endif
  ierr = nf90_close(ncid)
end subroutine test_remap_output

!> Check the means over the faces of a block of points of the downsampled fields at u and v points, when every
!! face is an open boundary face in the same direction.  The thickness at the faces is that of the cell on the
!! open side of each face, and the field is 100 k + 10 j + i and the thicknesses are given by h_thick.
subroutine check_face_means(error, ncid, dL, no, nk, is, js, isB, jsB, dir)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  integer,          intent(in) :: ncid !< The netCDF file
  integer,          intent(in) :: dL   !< The downsampling factor
  integer,          intent(in) :: no   !< The number of blocks along each direction
  integer,          intent(in) :: nk   !< The number of layers
  integer,          intent(in) :: is   !< The first i-index of the computational domain
  integer,          intent(in) :: js   !< The first j-index of the computational domain
  integer,          intent(in) :: isB  !< The first i-index of the u points of the computational domain
  integer,          intent(in) :: jsB  !< The first j-index of the v points of the computational domain
  integer,          intent(in) :: dir  !< The direction of the open boundaries, -1 or 1 [nondim]
  real, allocatable :: v(:) ! The values in the file [a]
  real :: sw, sfw, w, want, val ! Sums of the weights [m] and weighted values [m2], a weight [m] and values [m]
  integer :: n, nx, ny, ib, jb, k, d, ig, jg, ii, jj, n_bad, n_checked ! Counts and indices
  character(len=10) :: nm(2) ! The names of the diagnostics

  nm = [character(len=10) :: "dd_CuL_pmm", "dd_CvL_mpm"]
  do d=1,2
    call read_var(ncid, trim(nm(d)), v, n)
    call check(error, n > 0, more="the means of "//trim(nm(d))//" at the open boundary faces are in the file")
    if (n <= 0) cycle
    ! The points of the downsampled faces are every dL faces, starting with the first face of the domain.
    if (d == 1) then ; nx = n / (no * nk) ; ny = no ; else ; nx = no ; ny = n / (no * nk) ; endif
    n_bad = 0 ; n_checked = 0
    do k=1,nk ; do jb=1,ny ; do ib=1,nx
      val = v(ib + nx*(jb-1) + nx*ny*(k-1))
      if (val > 0.5*1.0e20) cycle
      sw = 0.0 ; sfw = 0.0
      if (d == 1) then
        ig = isB + dL*(ib-1) ; jg = js + dL*(jb-1)
        do jj=0,dL-1
          if (dir < 0) then ; w = h_thick(ig+1, jg+jj, k) ; else ; w = h_thick(ig, jg+jj, k) ; endif
          sw = sw + w ; sfw = sfw + w*dval(ig, jg+jj, k)
        enddo
      else
        ig = is + dL*(ib-1) ; jg = jsB + dL*(jb-1)
        do ii=0,dL-1
          if (dir < 0) then ; w = h_thick(ig+ii, jg+1, k) ; else ; w = h_thick(ig+ii, jg, k) ; endif
          sw = sw + w ; sfw = sfw + w*dval(ig+ii, jg, k)
        enddo
      endif
      want = sfw / sw
      n_checked = n_checked + 1
      if (abs(val - want) > 1.0e-6*abs(want)) n_bad = n_bad + 1
    enddo ; enddo ; enddo
    call check(error, n_bad, 0, more="the mean over faces of "//trim(nm(d))//" at open boundaries uses the open side")
    call check(error, n_checked > 0, more="there are unmasked faces of "//trim(nm(d)))
  enddo
end subroutine check_face_means

!> The thickness of a layer at a point if the thicknesses vary from point to point, which is linear in each index [m]
real function h_thick(i, j, k)
  integer, intent(in) :: i !< The i-index of the point
  integer, intent(in) :: j !< The j-index of the point
  integer, intent(in) :: k !< The layer

  h_thick = h_layers(k) * (1.0 + 0.2*real(i) + 0.5*real(j))
end function h_thick

!> The value of a field that is posted to be downsampled, which is linear in each index [m]
real function dval(i, j, k)
  integer, intent(in) :: i !< The i-index of the point
  integer, intent(in) :: j !< The j-index of the point
  integer, intent(in) :: k !< The layer, or 0 for a field without layers

  dval = 100.0*real(k) + 10.0*real(j) + real(i)
end function dval

!> Check that the sum over the layers of a remapped diagnostic, weighted by the thicknesses of the layers of the
!! target grid, is the same as the sum over the source layers of the thickness times the field.  Here the field at
!! the source layers is 10 k + 10 j + i, weighted by the thicknesses of the layers of the source grid, and for
!! extensive fields it is the sum of the integrals of the layers.
subroutine check_column_sums(error, ncid, name, nz, dz_target, weight, h_source, dL)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  integer,          intent(in) :: ncid !< The netCDF file
  character(len=*), intent(in) :: name !< The name of the diagnostic
  integer,          intent(in) :: nz   !< The number of layers of the target grid
  real,             intent(in) :: dz_target !< The thickness of each layer of the target grid [m], or 1 for
                                     !! extensive fields
  real,             intent(in) :: weight !< 1 for a field with the profile 10 k + 10 j + i, and 0 for an
                                     !! extensive field that is half of the layer thickness
  real,             intent(in) :: h_source(5) !< The thicknesses of the source layers [m]
  integer, optional, intent(in) :: dL !< The factor by which the field is downsampled, which is 1 if absent
  real, allocatable :: vals(:) ! The values in the file [a]
  real :: half ! Half of the distance between the first and last points of a block in index space [nondim]
  integer :: fac ! The downsampling factor
  real :: got, want ! The sum over the column from the file and the expected sum [a]
  integer :: n, i, j, k, ni, nj, is, js ! Indices

  call read_var(ncid, name, vals, n)
  fac = 1 ; if (present(dL)) fac = dL
  half = 0.5 * real(fac - 1)
  ni = (G_r%iec - G_r%isc + 1) / fac ; nj = (G_r%jec - G_r%jsc + 1) / fac
  is = G_r%isc ; js = G_r%jsc
  call check(error, n, ni*nj*nz, more="number of values of "//trim(name))
  if (n /= ni*nj*nz) return
  do j=1,nj ; do i=1,ni
    got = 0.0
    do k=1,nz ; got = got + dz_target * vals(i + ni*(j-1) + ni*nj*(k-1)) ; enddo
    want = 0.0
    do k=1,5
      if (weight > 0.5) then
        want = want + h_source(k) * (10.0*real(k) + 10.0*(real(js+fac*(j-1)) + half) + (real(is+fac*(i-1)) + half))
      else
        want = want + 0.5*h_source(k)
      endif
    enddo
    call check_real(error, got, want, more="column sum of "//trim(name), thr=1.0e-6*abs(want))
  enddo ; enddo
end subroutine check_column_sums

!> Check that every value of a diagnostic where the mask is nonzero has the given value
subroutine check_constant_unmasked(error, ncid, name, value, mask, nz)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  integer,          intent(in) :: ncid !< The netCDF file
  character(len=*), intent(in) :: name !< The name of the diagnostic
  real,             intent(in) :: value !< The value expected where it is not masked [a]
  real,             intent(in) :: mask(:,:) !< The grid mask of the horizontal points [nondim]
  integer,          intent(in) :: nz   !< The number of layers
  real, allocatable :: vals(:) ! The values in the file [a]
  integer :: n, i, j, k, ni, nj, n_bad ! Indices

  call read_var(ncid, name, vals, n)
  ni = size(mask, 1) ; nj = size(mask, 2)
  call check(error, n, ni*nj*nz, more="number of values of "//trim(name))
  if (n /= ni*nj*nz) return
  n_bad = 0
  do k=1,nz ; do j=1,nj ; do i=1,ni
    if (mask(i,j) > 0.5) then
      if (abs(vals(i + ni*(j-1) + ni*nj*(k-1)) - value) > 1.0e-6*abs(value)) n_bad = n_bad + 1
    endif
  enddo ; enddo ; enddo
  call check(error, n_bad, 0, more="number of unmasked values of "//trim(name)//" that are not the constant")
end subroutine check_constant_unmasked

!> Check that the values of one diagnostic are a constant times those of another one in the file, and that the
!! points that are masked in one are masked in the other.
subroutine check_ratio(error, ncid, num, den, ratio)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  integer,          intent(in) :: ncid  !< The netCDF file
  character(len=*), intent(in) :: num   !< The name of the diagnostic that is the numerator
  character(len=*), intent(in) :: den   !< The name of the diagnostic that is the denominator
  real,             intent(in) :: ratio !< The expected ratio of unmasked values [nondim]
  real, allocatable :: vn(:), vd(:) ! The values in the file [a]
  integer :: nn, nd, m, n_bad, n_unmasked ! Counts

  call read_var(ncid, num, vn, nn) ; call read_var(ncid, den, vd, nd)
  call check(error, nn == nd .and. nn > 0, more="the diagnostics "//trim(num)//" and "//trim(den)//" are the same size")
  if (nn /= nd .or. nn <= 0) return
  n_bad = 0 ; n_unmasked = 0
  do m=1,nn
    if ((vn(m) > 0.5*1.0e20) .neqv. (vd(m) > 0.5*1.0e20)) then ; n_bad = n_bad + 1
    elseif (vn(m) < 0.5*1.0e20) then
      n_unmasked = n_unmasked + 1
      if (abs(vn(m) - ratio*vd(m)) > 1.0e-6*abs(vn(m))) n_bad = n_bad + 1
    endif
  enddo
  call check(error, n_bad, 0, more="the points of "//trim(num)//" are "//trim(den)//" times a constant")
  call check(error, n_unmasked > 0, more="there are unmasked points of "//trim(num))
end subroutine check_ratio

!> Check that the difference between the points of a 2-d field in the file that are a given number of points
!! apart in the first dimension is a constant, wherever neither is masked.
subroutine check_step(error, ncid, name, nx, step)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  integer,          intent(in) :: ncid !< The netCDF file
  character(len=*), intent(in) :: name !< The name of the diagnostic
  integer,          intent(in) :: nx   !< The number of points in the first dimension
  real,             intent(in) :: step !< The expected difference between the rows of a layer [a]
  real, allocatable :: v(:) ! The values in the file [a]
  integer :: n, m, n_bad, n_checked ! Counts

  call read_var(ncid, name, v, n)
  n_bad = 0 ; n_checked = 0
  do m=1,n-nx
    if (mod((m-1)/nx, 2) == 0 .and. v(m) < 0.5*1.0e20 .and. v(m+nx) < 0.5*1.0e20) then
      n_checked = n_checked + 1
      if (abs(v(m+nx) - v(m) - step) > 1.0e-6*abs(step)) n_bad = n_bad + 1
    endif
  enddo
  call check(error, n_bad, 0, more="the step between rows of "//trim(name)//" is constant")
  call check(error, n_checked > 0, more="there are rows of "//trim(name)//" that are not masked to compare")
end subroutine check_step

!> Check that every value of a diagnostic where the mask is nonzero has the value given for its layer
subroutine check_layers_unmasked(error, ncid, name, want, mask)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  integer,          intent(in) :: ncid !< The netCDF file
  character(len=*), intent(in) :: name !< The name of the diagnostic
  real,             intent(in) :: want(:) !< The value expected in each layer where it is not masked [a]
  real,             intent(in) :: mask(:,:) !< The grid mask of the horizontal points [nondim]
  real, allocatable :: vals(:) ! The values in the file [a]
  integer :: n, i, j, k, ni, nj, n_bad ! Indices

  call read_var(ncid, name, vals, n)
  ni = size(mask, 1) ; nj = size(mask, 2)
  call check(error, n, ni*nj*size(want), more="number of values of "//trim(name))
  if (n /= ni*nj*size(want)) return
  n_bad = 0
  do k=1,size(want) ; do j=1,nj ; do i=1,ni
    if (mask(i,j) > 0.5) then
      if (abs(vals(i + ni*(j-1) + ni*nj*(k-1)) - want(k)) > 1.0e-6*(abs(want(k)) + 1.0)) n_bad = n_bad + 1
    endif
  enddo ; enddo ; enddo
  call check(error, n_bad, 0, more="number of unmasked values of "//trim(name)//" that are wrong")
end subroutine check_layers_unmasked

end module MOM_diag_mediator_remap_tests
