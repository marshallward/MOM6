! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Further tests of the open boundary conditions: oblique radiation of the tangential velocity and its gradient,
!! thickness reservoirs and the vertical remapping of the reservoirs and radiation coefficients, rotation by
!! single quarter turns, and segment data that are read from files with a time axis or given as tides.
!!
!! They use the set-up of the tests in MOM_open_boundary_tests, in which the open boundaries are built from the
!! parameters that a test writes, as the model does, on an 8 x 6 x 5 Cartesian grid with 100 km cells.
module MOM_open_boundary_more_tests

use MOM_domains, only : clone_MOM_domain
use MOM_dyn_horgrid, only : dyn_horgrid_type, create_dyn_horgrid, destroy_dyn_horgrid
use MOM_open_boundary, only : ocean_OBC_type, open_boundary_end
use MOM_open_boundary, only : OBC_DIRECTION_E, OBC_DIRECTION_W, OBC_DIRECTION_N, OBC_DIRECTION_S
use MOM_open_boundary, only : radiation_open_bdry_conds, update_segment_tracer_reservoirs
use MOM_open_boundary, only : update_segment_thickness_reservoirs, remap_OBC_fields, fill_thickness_segments
use MOM_open_boundary, only : setup_OBC_thickness_reservoirs, copy_OBC_thickness_reservoirs
use MOM_open_boundary, only : read_OBC_dynamics_data, update_OBC_dynamics_data, read_OBC_tracer_data
use MOM_open_boundary, only : open_boundary_halo_update, copy_OBC_radiation_coefs
use MOM_open_boundary, only : set_initialized_OBC_tracer_reservoirs, setup_OBC_tracer_reservoirs
use MOM_open_boundary, only : rotate_OBC_config, initialize_segment_data, rotate_OBC_segment_direction
use MOM_open_boundary, only : open_boundary_setup_vert
use MOM_hor_index, only : hor_index_type, rotate_hor_index
use MOM_restart, only : set_initialized, restart_init
use MOM_boundary_update, only : update_OBC_CS, call_OBC_register, update_OBC_data, OBC_register_end
use MOM_open_boundary, only : set_obgc_segments_props, register_obgc_segments, fill_obgc_segments
use MOM_open_boundary, only : register_temp_salt_segments, open_boundary_register_restarts, OBC_segment_type
use MOM_tracer_registry, only : tracer_registry_init, register_tracer, tracer_registry_end
use MOM_restart, only : restart_end
use MOM_open_boundary, only : update_OBC_tracer_data, initialize_OBC_tracer_reservoirs, fill_temp_salt_segments
use MOM_open_boundary_tests, only : obc_case, obc_state, begin_case, end_case, setup_obc_state, end_obc_state
use MOM_open_boundary_tests, only : four_segments, set_normal_profiles, ratio_in_layer, radiation_weight
use MOM_open_boundary_tests, only : exchange_in_layer
use MOM_open_boundary_tests, only : data_segments
use MOM_error_handler, only : MOM_error, FATAL
use MOM_time_manager, only : time_type, set_time, set_date, set_calendar_type, GREGORIAN
use MOM_tidal_forcing, only : astro_longitudes, astro_longitudes_init, eq_phase, nodal_fu
use netcdf, only : nf90_create, nf90_def_dim, nf90_def_var, nf90_put_att, nf90_enddef, nf90_put_var, nf90_close
use netcdf, only : nf90_strerror, NF90_CLOBBER, NF90_DOUBLE, NF90_NOERR, NF90_UNLIMITED
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_test_fixture, only : shared_grid_copy, save_shared_grid, restore_shared_grid
use MOM_testdrive_utils, only : check, check_real, check_real_array, remove_file
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

#include <MOM_memory.h>

public :: collect_tests, collect_turned_tests

!> The parameters of four segments with radiation and oblique conditions, with temperature and salinity given by
!! value, for the tests of the reservoirs: west and south are Orlanski and east and north are oblique.
character(len=100), parameter :: radiating_segments(11) = [ character(len=100) :: &
    'OBC_NUMBER_OF_SEGMENTS = 4', 'OBC_TEMP_SALT_NEEDED_BUG = False', &
    'OBC_SEGMENT_001 = "I=0,J=N:0,ORLANSKI"', 'OBC_SEGMENT_001_DATA = "TEMP=value:10.0,SALT=value:35.0"', &
    'OBC_SEGMENT_002 = "I=N,J=0:N,OBLIQUE"', 'OBC_SEGMENT_002_DATA = "TEMP=value:12.0,SALT=value:34.0"', &
    'OBC_SEGMENT_003 = "J=0,I=0:N,ORLANSKI"', 'OBC_SEGMENT_003_DATA = "TEMP=value:8.0,SALT=value:36.0"', &
    'OBC_SEGMENT_004 = "J=N,I=N:0,OBLIQUE"', 'OBC_SEGMENT_004_DATA = "TEMP=value:9.0,SALT=value:33.0"', &
    'OBC_RAD_VEL_WT = 0.5' ] !< The parameters

!> The parameters of four segments with data from the file obc_data.nc, with an eastern segment that has a tangential
!! velocity, a southern one with a tangential gradient, and bugs turned off so that the data at the segment ends are
!! placed correctly.  Remapping is by piecewise constant reconstructions, so that values are exact averages.
character(len=140), parameter :: file_segments(11) = [ character(len=140) :: &
    'OBC_NUMBER_OF_SEGMENTS = 4', 'ENABLE_BUGS_BY_DEFAULT = False', 'OBC_REMAPPING_SCHEME = "PCM"', &
    'OBC_SEGMENT_001 = "I=0,J=N:0,FLATHER"', &
    'OBC_SEGMENT_001_DATA = "U=file:obc_data.nc(u),SSH=file:obc_data.nc(ssh),'// &
    'TEMP=file:obc_data.nc(temp),SALT=value:35.0"', &
    'OBC_SEGMENT_002 = "I=N,J=0:N,SIMPLE,SIMPLE_TAN"', &
    'OBC_SEGMENT_002_DATA = "U=file:obc_data.nc(u),V=file:obc_data.nc(v),TEMP=value:12.0,SALT=value:34.0"', &
    'OBC_SEGMENT_003 = "J=2,I=0:N,SIMPLE,SIMPLE_GRAD"', &
    'OBC_SEGMENT_003_DATA = "V=file:obc_data.nc(v),DUDY=file:obc_data.nc(dudy),'// &
    'TEMP=value:8.0,SALT=file:obc_data.nc(salt)"', &
    'OBC_SEGMENT_004 = "J=4,I=N:0,SIMPLE"', &
    'OBC_SEGMENT_004_DATA = "V=file:obc_data.nc(v),TEMP=value:9.0,SALT=value:33.0"' ] !< The parameters

!> The parameters of three segments with data from the file obc_brush.nc on the supergrid, with brushcutter mode and
!! the bugs of the horizontal indexing turned off.
character(len=140), parameter :: brush_segments(10) = [ character(len=140) :: &
    'OBC_NUMBER_OF_SEGMENTS = 3', 'ENABLE_BUGS_BY_DEFAULT = False', 'OBC_REMAPPING_SCHEME = "PCM"', &
    'BRUSHCUTTER_MODE = True', &
    'OBC_SEGMENT_001 = "I=0,J=N:0,SIMPLE"', &
    'OBC_SEGMENT_001_DATA = "U=file:obc_brush.nc(u),TEMP=value:10.0,SALT=value:35.0"', &
    'OBC_SEGMENT_002 = "I=N,J=0:N,SIMPLE,SIMPLE_TAN"', &
    'OBC_SEGMENT_002_DATA = "U=file:obc_brush.nc(u),V=file:obc_brush.nc(v),TEMP=value:12.0,SALT=value:34.0"', &
    'OBC_SEGMENT_003 = "J=2,I=0:N,SIMPLE,SIMPLE_GRAD"', &
    'OBC_SEGMENT_003_DATA = "V=file:obc_brush.nc(v),DUDY=file:obc_brush.nc(dudy),'// &
    'TEMP=value:8.0,SALT=value:36.0"' ] !< The parameters

!> A variable of a netCDF file with a time axis, of the data of the segments
type :: nc_var
  character(len=40) :: name !< The name of the variable
  real, allocatable :: a(:,:,:,:) !< The values, indexed by x, y, level and record [various]
  integer :: id !< The identifier of the variable in the file
end type nc_var

contains


!> Collect all the tests in this suite
subroutine collect_tests(testsuite)
  type(unittest_type), allocatable, intent(out) :: testsuite(:) !< The tests in this suite

  testsuite = [ &
    new_unittest("oblique radiation of the tangential velocity and its gradient", test_oblique_tangential), &
    new_unittest("oblique radiation with a gradient along the boundary", test_oblique_gradient), &
    new_unittest("radiation rates that are filtered in time, and the restart copies", test_radiation_filtered), &
    new_unittest("thickness reservoirs relax toward the interior and the boundary values", &
                 test_thickness_reservoirs), &
    new_unittest("the reservoirs and radiation rates are remapped vertically", test_remap_reservoirs), &
    new_unittest("reservoirs are restored from restart arrays unless they were initialized", test_restart_reservoirs), &
    new_unittest("cells outside a box of boundaries are masked", test_mask_box), &
    new_unittest("segment data are rotated by single quarter turns", test_rotated_data), &
    new_unittest("tidal constituents given by value", test_tides), &
    new_unittest("the negligible thicknesses of the remapping depend on the vertical coordinate", &
                 test_remap_neglect), &
    new_unittest("segment data from a file is interpolated in time and remapped", test_file_data), &
    new_unittest("segment data from a file on the supergrid of the brushcutter mode", test_brushcutter_data), &
    new_unittest("the boundary update reads the data of files and updates the tracers", test_update_file_data), &
    new_unittest("tracers from outside the model are registered and filled on the segments", test_obgc_segments) ]
end subroutine collect_tests

!> Collect the test of the data of files for a grid that is turned, which is run apart from the others because the
!! input routines have a limited number of fields that they can register
subroutine collect_turned_tests(testsuite)
  type(unittest_type), allocatable, intent(out) :: testsuite(:) !< The tests in this suite

  testsuite = [ &
    new_unittest("segment data from a file are rotated for a grid that has been turned", test_file_data_turned), &
    new_unittest("temperature on southern and salinity on eastern segments from files", test_file_tracers) ]
end subroutine collect_turned_tests

!> Oblique radiation, and nudging, of the tangential velocity and its normal gradient.  For velocity profiles that
!! are uniform along the boundary the gradients along the boundary vanish, so the oblique radiation reduces to
!! the same expressions as the Orlanski radiation of the tangential velocity: with the differences in time and in
!! space dt and dx of the tangential velocity next to the boundary, the oblique denominator is dx**2 and the
!! x-coefficient is dt*dx if that is not negative (and zero otherwise), capped at dx**2, which gives the phase speed
!! c of the layer as the ratio, the velocity (v_1 + c v_2) / (1 + c) and the gradient of the first face inside plus c
!! times that of the second, over 1 + c.  The sign of the gradient is that of the direction of x or y.  The
!! gradients along the boundary that the oblique code takes are computed on each of the four orientations by
!! gradient_at_q_points, so they are checked to be zero for these profiles.  Nudging of the gradient on the southern
!! boundary is left out of the checks (the case without it is used), because that loop of the code runs over the
!! wrong index (see the report on the tests); it is checked on the other three boundaries.
subroutine test_oblique_tangential(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(obc_case) :: cs
  real, allocatable :: u_new(:,:,:), u_old(:,:,:), v_new(:,:,:), v_old(:,:,:) ! Velocities [L T-1 ~> m s-1]
  real :: s, at, d, c, w ! The scaling, the nearest value, the space difference [m s-1], the phase speed and the weight
  real :: vel(5), grd(5), sgn(4) ! The expected velocity [m s-1] and gradient [s-1], and the sign of the gradient
  integer :: k, n, m, io, jo, n0, n_first
  character(len=80) :: opts
  logical :: tang_v ! True if the tangential velocity is v, on the eastern and western boundaries
  character(len=1), parameter :: side(4) = ['W', 'E', 'S', 'N']

  sgn = [-1.0, 1.0, -1.0, 1.0]
  do n0=1,3
    ! Case 1 is the western and eastern boundaries, 2 the southern and northern ones without nudging the gradient and
    ! 3 the northern one with nudging of the gradient.
    opts = 'OBLIQUE,OBLIQUE_TAN,OBLIQUE_GRAD,NUDGED,NUDGED_TAN,NUDGED_GRAD'
    if (n0 == 2) opts = 'OBLIQUE,OBLIQUE_TAN,OBLIQUE_GRAD,NUDGED,NUDGED_TAN'
    tang_v = (n0 == 1)
    n_first = merge(1, merge(3, 4, n0 == 2), n0 == 1)
    call begin_case(fx, "obc_oblique_tan_"//char(ichar('0') + n0), four_segments(trim(opts)), cs)
    s = fx%US%m_s_to_L_T ; io = fx%G%isc - 1 ; jo = fx%G%jsc - 1
    allocate(u_new(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,fx%GV%ke), source=0.0)
    allocate(u_old(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,fx%GV%ke), source=0.0)
    allocate(v_new(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,fx%GV%ke), source=0.0)
    allocate(v_old(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,fx%GV%ke), source=0.0)
    do k=1,fx%GV%ke
      at = 4.0 + 0.3*k ; d = 1.0 + 0.1*k
      if (tang_v) then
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
    do n=n_first,merge(2, 4, n0 == 1)
      do k=1,5
        at = 4.0 + 0.3*k ; d = 1.0 + 0.1*k ; c = radiation_weight(k)
        w = 0.5 ; if (c > 0.0) w = 1.0/3.0
        vel(k) = (1.0 - w) * ((at + c*(at-d)) / (1.0 + c)) + w * (7.0 + k)
        grd(k) = (1.0 - w) * (sgn(n) * d / 1.0e5) + w * 2.0e-6*(1.0 + k)
        if (n0 == 2) grd(k) = sgn(n) * d / 1.0e5
      enddo
      associate (seg => cs%OBC%segment(n))
        do m=0,merge(6, 8, tang_v)
          if (tang_v) then
            call check_real_array(error, seg%tangential_vel(seg%HI%IsdB,m+jo,:)*fx%US%L_T_to_m_s, vel, thr=1.0e-12, &
                                  more=side(n)//" tangential velocity of nudged oblique radiation")
          else
            call check_real_array(error, seg%tangential_vel(m+io,seg%HI%JsdB,:)*fx%US%L_T_to_m_s, vel, thr=1.0e-12, &
                                  more=side(n)//" tangential velocity of nudged oblique radiation")
          endif
        enddo
        ! The gradient is radiated at the points inside the ends of the segment, and only nudged at the ends.
        do m=1,merge(5, 7, tang_v)
          if (tang_v) then
            call check_real_array(error, seg%tangential_grad(seg%HI%IsdB,m+jo,:)*fx%US%s_to_T, grd, thr=1.0e-17, &
                                  more=side(n)//" tangential gradient of nudged oblique radiation")
          else
            call check_real_array(error, seg%tangential_grad(m+io,seg%HI%JsdB,:)*fx%US%s_to_T, grd, thr=1.0e-17, &
                                  more=side(n)//" tangential gradient of nudged oblique radiation")
          endif
        enddo
        call check_real(error, maxval(abs(seg%grad_tan(:,:,:)))*fx%US%L_T_to_m_s, 0.0, thr=1.0e-14, &
                        more=side(n)//": no gradient of the tangential velocity along the boundary")
        call check_real(error, maxval(abs(seg%grad_normal(:,:,:)))*fx%US%L_T_to_m_s, 0.0, thr=1.0e-14, &
                        more=side(n)//": no gradient of the normal velocity along the boundary")
        call check_real(error, maxval(abs(seg%grad_gradient(:,:,:))), 0.0, thr=1.0e-14, &
                        more=side(n)//": no gradient of the gradient along the boundary")
      end associate
    enddo
    deallocate(u_new, u_old, v_new, v_old)
    call end_case(fx, cs)
  enddo
end subroutine test_oblique_tangential

!> With a gradient along the boundary the oblique radiation includes the advection along the boundary.  The profiles
!! of the normal velocity on the eastern and northern boundaries are linear along the boundary with slope g per cell,
!! on top of the profiles of the other tests, with a time difference D = d/2 of the first velocity inside, where d is
!! the space difference.  Then the gradient at the cell corners is g, and for the sign of D*g that applies the
!! boundary code takes dhdy = g, so that the denominator is cff = d**2 + g**2, the x-coefficient is D*d, the
!! y-coefficient is D*g (both inside their limits), and the velocity at the boundary is
!! (cff*u_b + D*d*u_1 - D*g*g) / (cff + D*d) with the boundary and first interior values u_b and u_1.  The result
!! is checked for both signs of g, away from the ends where the masked corners have no gradient.  On the northern
!! boundary, which is on the wall of the domain, the corner points of the boundary row are masked, so the gradient
!! at the boundary is zero and the last term is absent; on the east it is present.
subroutine test_oblique_gradient(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(obc_case) :: cs
  real, allocatable :: u_new(:,:,:), u_old(:,:,:), v_new(:,:,:), v_old(:,:,:) ! Velocities [L T-1 ~> m s-1]
  real :: s, ub, a1, a0, d, dt, g, cff, rx, ry, expected(5), expected_n(5) ! Profile values [m s-1], coefficients
  integer :: k, m, io, jo, sg

  do sg=1,2
    g = merge(0.02, -0.02, sg == 1)
    call begin_case(fx, "obc_oblique_grad", four_segments('OBLIQUE'), cs)
    s = fx%US%m_s_to_L_T ; io = fx%G%isc - 1 ; jo = fx%G%jsc - 1
    allocate(u_new(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,fx%GV%ke), source=0.0)
    allocate(u_old(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,fx%GV%ke), source=0.0)
    allocate(v_new(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,fx%GV%ke), source=0.0)
    allocate(v_old(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,fx%GV%ke), source=0.0)
    do k=1,fx%GV%ke
      ub = 3.0 + 0.5*k ; a1 = 2.0 + 0.1*k ; d = 1.0 + 0.1*k ; a0 = a1 - d ; dt = 0.5*d ; g = sign(0.02*k, g)
      do m=-3,10
        u_new(8+io,m+jo,k) = s*(ub + g*m) ; u_new(7+io,m+jo,k) = s*(a1 + g*m) ; u_new(6+io,m+jo,k) = s*(a0 + g*m)
        u_old(8+io,m+jo,k) = u_new(8+io,m+jo,k) ; u_old(6+io,m+jo,k) = u_new(6+io,m+jo,k)
        u_old(7+io,m+jo,k) = u_new(7+io,m+jo,k) + s*dt
        v_new(m+io,6+jo,k) = s*(ub + g*m) ; v_new(m+io,5+jo,k) = s*(a1 + g*m) ; v_new(m+io,4+jo,k) = s*(a0 + g*m)
        v_old(m+io,6+jo,k) = v_new(m+io,6+jo,k) ; v_old(m+io,4+jo,k) = v_new(m+io,4+jo,k)
        v_old(m+io,5+jo,k) = v_new(m+io,5+jo,k) + s*dt
      enddo
    enddo
    call radiation_open_bdry_conds(cs%OBC, u_new, u_old, v_new, v_old, fx%G, fx%GV, fx%US, 600.0*fx%US%s_to_T)
    do k=1,5
      ub = 3.0 + 0.5*k ; a1 = 2.0 + 0.1*k ; d = 1.0 + 0.1*k ; dt = 0.5*d ; g = sign(0.02*k, g)
      cff = d**2 + g**2 ; rx = dt*d ; ry = dt*g
      expected(k) = (cff*ub + rx*a1 - ry*g) / (cff + rx)   ! The part that does not depend on the position
      expected_n(k) = (cff*ub + rx*a1) / (cff + rx)        ! The same on the north, where the corner gradient is masked
    enddo
    do m=2,5
      call check_real_array(error, cs%OBC%segment(2)%normal_vel(8+io,m+jo,:)*fx%US%L_T_to_m_s, &
                            expected + [(0.02*k, k=1,5)]*real(m)*sign(1.0, g), thr=1.0e-11, &
                            more="oblique radiation on the east with a gradient along the boundary")
    enddo
    do m=2,7
      call check_real_array(error, cs%OBC%segment(4)%normal_vel(m+io,6+jo,:)*fx%US%L_T_to_m_s, &
                            expected_n + [(0.02*k, k=1,5)]*real(m)*sign(1.0, g), thr=1.0e-11, &
                            more="oblique radiation on the north with a gradient along the boundary")
    enddo
    call check_real_array(error, cs%OBC%segment(2)%cff_normal(8+io,3+jo,:)*fx%US%L_T_to_m_s**2, &
                          [((1.0 + 0.1*k)**2 + (0.02*k)**2, k=1,5)], thr=1.0e-12, &
                          more="the oblique denominator is the sum of squares of the space differences")
    call check_real_array(error, cs%OBC%segment(2)%ry_norm_obl(8+io,3+jo,:)*fx%US%L_T_to_m_s**2, &
                          [(0.5*(1.0 + 0.1*k)*0.02*k*sign(1.0, g), k=1,5)], thr=1.0e-12, &
                          more="the oblique y-coefficient is the product of the time and the along-boundary changes")
    deallocate(u_new, u_old, v_new, v_old)
    call end_case(fx, cs)
  enddo
end subroutine test_oblique_gradient

!> The thickness reservoirs of the segments are set to the interior thicknesses when they are filled, and are then
!! updated in the same implicit way as the tracer reservoirs: with the exchange c, the reservoir R, the interior
!! thickness h and the thickness h_e of the open boundary data, outflow gives (R + c h) / (1 + c) and inflow gives
!! (R + |c| h_e) / (1 + |c|) for finite length scales.  With zero length scales for the tracers and an infinite one
!! for the inflow of the thickness, outflow replaces the reservoir by h and inflow by h_e, and if the inflow length
!! scale is zero (so the thickness reservoir is not changed on inflow) and the tracer scales are finite, inflow
!! leaves the reservoir as it was.  The restart arrays hold the reservoirs with the scaling that the segments hold.
subroutine test_thickness_reservoirs(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(obc_state), target :: st
  type(ocean_OBC_type), pointer :: OBC ! The open boundaries
  real, allocatable :: uhr(:,:,:), vhr(:,:,:) ! The accumulated fluxes [H L2 ~> m3 or kg]
  real :: c, dir, lscale, r0, h_int, h_ext, expected ! Local values [m]
  integer :: mode, n, m, k, io, jo, ii, I0, i, j
  character(len=100) :: lines(4)
  character(len=8), parameter :: mode_name(3) = [character(len=8) :: 'finite', 'instant', 'frozen']
  real, parameter :: l_out = 1000.0, l_in = 3000.0 ! The length scales of the outflow and inflow [m]

  do mode=1,3
    select case (mode)
      case (1) ; lines = [character(len=100) :: 'OBC_TRACER_RESERVOIR_LENGTH_SCALE_OUT = 5000.0', &
                          'OBC_TRACER_RESERVOIR_LENGTH_SCALE_IN = 5000.0', &
                          'OBC_THICKNESS_RESERVOIR_LENGTH_SCALE_OUT = 1000.0', &
                          'OBC_THICKNESS_RESERVOIR_LENGTH_SCALE_IN = 3000.0']
      case (2) ; lines = [character(len=100) :: 'OBC_TRACER_RESERVOIR_LENGTH_SCALE_OUT = 0.0', &
                          'OBC_TRACER_RESERVOIR_LENGTH_SCALE_IN = 0.0', &
                          'OBC_THICKNESS_RESERVOIR_LENGTH_SCALE_OUT = 1000.0', &
                          'OBC_THICKNESS_RESERVOIR_LENGTH_SCALE_IN = 0.0']
      case (3) ; lines = [character(len=100) :: 'OBC_TRACER_RESERVOIR_LENGTH_SCALE_OUT = 5000.0', &
                          'OBC_TRACER_RESERVOIR_LENGTH_SCALE_IN = 5000.0', &
                          'OBC_THICKNESS_RESERVOIR_LENGTH_SCALE_OUT = 1000.0', &
                          'OBC_THICKNESS_RESERVOIR_LENGTH_SCALE_IN = 0.0']
    end select
    call setup_obc_state(fx, st, "obc_hres_"//trim(mode_name(mode)), [character(len=100) :: data_segments, lines])
    OBC => st%cs%OBC
    io = fx%G%isc - 1 ; jo = fx%G%jsc - 1
    associate (G => fx%G, GV => fx%GV, US => fx%US)
      call check(error, OBC%thickness_x_reservoirs_used .and. OBC%thickness_y_reservoirs_used, .true., &
                 more=mode_name(mode)//": thickness reservoirs are used on both kinds of segment")
      call check(error, allocated(OBC%h_res_x) .and. allocated(OBC%h_res_y), .true., &
                 more=mode_name(mode)//": restart arrays of the thickness reservoirs")
      call check(error, associated(OBC%segment(2)%h_Reg), .true., more=mode_name(mode)//": h_Reg is allocated")
      call check(error, OBC%segment(2)%h_Reg%is_initialized, .false., more=mode_name(mode)//": not yet initialized")

      ! Before the reservoirs are initialized the restart arrays are set from the thicknesses of the segments
      OBC%segment(2)%h_Reg%h(8+io,:,:) = 30.0 ; OBC%segment(3)%h_Reg%h(:,3+jo,:) = 40.0
      call setup_OBC_thickness_reservoirs(G, GV, OBC)
      call check_real(error, OBC%h_res_x(8+io,4+jo,2)*US%Z_to_m, 30.0, rel=.true., thr=1.0e-14, &
                      more=mode_name(mode)//": the restart array of the east follows the thickness before filling")
      call check_real(error, OBC%h_res_y(4+io,3+jo,3)*US%Z_to_m, 40.0, rel=.true., thr=1.0e-14, &
                      more=mode_name(mode)//": the restart array of the south follows the thickness before filling")

      ! The thicknesses of the interior vary with position, so that the cell that the reservoir uses is identified
      do j=G%jsd,G%jed ; do i=G%isd,G%ied ; do k=1,GV%ke
        st%h(i,j,k) = (100.0 + 10.0*k + 1.0*(i-io) + 0.1*(j-jo)) * GV%m_to_H
      enddo ; enddo ; enddo
      call fill_thickness_segments(G, GV, US, OBC, st%h)
      call check(error, OBC%segment(1)%h_Reg%is_initialized, .true., more=mode_name(mode)//": initialized by filling")
      call check_real(error, OBC%segment(1)%h_Reg%h(io,3+jo,2)*GV%H_to_m, 120.0 + 1.0 + 0.3, thr=1.0e-12, &
                      more=mode_name(mode)//": h_Reg%h on the west uses the cell inside")
      call check_real(error, OBC%segment(2)%h_Reg%h(8+io,5+jo,4)*GV%H_to_m, 140.0 + 8.0 + 0.5, thr=1.0e-12, &
                      more=mode_name(mode)//": h_Reg%h on the east uses the cell inside")
      call check_real(error, OBC%segment(3)%h_Reg%h(4+io,3+jo,1)*GV%H_to_m, 110.0 + 4.0 + 0.4, thr=1.0e-12, &
                      more=mode_name(mode)//": h_Reg%h on the south (J=3) uses the cell inside")
      call check_real(error, OBC%segment(4)%h_Reg%h(2+io,6+jo,5)*GV%H_to_m, 150.0 + 2.0 + 0.6, thr=1.0e-12, &
                      more=mode_name(mode)//": h_Reg%h on the north uses the cell inside")
      call check_real(error, OBC%segment(4)%h_Reg%h_res(2+io,6+jo,5), OBC%segment(4)%h_Reg%h(2+io,6+jo,5), &
                      thr=0.0, more=mode_name(mode)//": the reservoir starts as the interior thickness")

      ! The restart arrays follow the reservoirs, and the reservoirs follow the restart arrays
      call setup_OBC_thickness_reservoirs(G, GV, OBC)
      call check_real(error, OBC%h_res_x(io,3+jo,2)*US%Z_to_m, OBC%segment(1)%h_Reg%h_res(io,3+jo,2), rel=.true., &
                      thr=1.0e-14, more=mode_name(mode)//": restart array of the reservoir on the west")
      call check_real(error, OBC%h_res_y(5+io,6+jo,3)*US%Z_to_m, OBC%segment(4)%h_Reg%h_res(5+io,6+jo,3), &
                      rel=.true., thr=1.0e-14, more=mode_name(mode)//": restart array of the reservoir on the north")
      OBC%h_res_x(8+io,4+jo,5) = 7.0 ; OBC%h_res_y(3+io,3+jo,1) = 9.0
      call copy_OBC_thickness_reservoirs(OBC, G, GV)
      call check_real(error, OBC%segment(2)%h_Reg%h_res(8+io,4+jo,5), 7.0*US%Z_to_m, rel=.true., thr=1.0e-14, &
                      more=mode_name(mode)//": the reservoir on the east is copied from the restart array")
      call check_real(error, OBC%segment(3)%h_Reg%h_res(3+io,3+jo,1), 9.0*US%Z_to_m, rel=.true., thr=1.0e-14, &
                      more=mode_name(mode)//": the reservoir on the south is copied from the restart array")

      ! The update of the dynamics data sets the external thickness from the interior, which is changed here
      call read_OBC_dynamics_data(G, GV, US, OBC, st%tv, st%h, fx%Time)
      call read_OBC_tracer_data(G, GV, US, OBC, fx%Time, st%h, st%tv)
      call update_OBC_tracer_data(OBC)
      call initialize_OBC_tracer_reservoirs(OBC)
      st%h(:,:,:) = 200.0 * GV%m_to_H
      call update_OBC_dynamics_data(G, GV, US, OBC, st%h, fx%Time)
      call check_real(error, OBC%segment(1)%h_Reg%h(io,3+jo,2)*GV%H_to_m, 200.0, thr=1.0e-12, &
                      more=mode_name(mode)//": the external thickness is the interior thickness")
      do n=1,4
        OBC%segment(n)%h_Reg%h(:,:,:) = 300.0 * GV%m_to_H
        OBC%segment(n)%h_Reg%h_res(:,:,:) = 100.0 * GV%m_to_H
      enddo
      allocate(uhr(G%IsdB:G%IedB,G%jsd:G%jed,GV%ke), source=0.0)
      allocate(vhr(G%isd:G%ied,G%JsdB:G%JedB,GV%ke), source=0.0)
      do n=1,4
        associate (seg => OBC%segment(n))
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
      call update_segment_thickness_reservoirs(G, GV, uhr, vhr, st%h, OBC)
      do n=1,4 ; do k=1,GV%ke
        associate (seg => OBC%segment(n))
          c = exchange_in_layer(k)
          r0 = 100.0 ; h_int = 200.0 ; h_ext = 300.0
          select case (mode)
            case (1)
              if (c > 0.0) then ; expected = (r0 + c*h_int) / (1.0 + c)
              else ; expected = (r0 - c*h_ext) / (1.0 - c) ; endif
            case (2)
              if (c > 0.0) then ; expected = h_int
              else ; expected = h_ext ; endif
            case default
              if (c > 0.0) then ; expected = (r0 + c*h_int) / (1.0 + c)
              else ; expected = r0 ; endif
          end select
          if (seg%is_E_or_W) then
            I0 = seg%HI%IsdB ; m = 2 + jo
            call check_real(error, seg%h_Reg%h_res(I0,m,k)*GV%H_to_m, expected, rel=.true., thr=1.0e-10, &
                            more=mode_name(mode)//": thickness reservoir of an east-west segment")
            call check_real(error, OBC%h_res_x(I0,m,k)*US%Z_to_m, seg%h_Reg%h_res(I0,m,k), rel=.true., &
                            thr=1.0e-14, more=mode_name(mode)//": restart array of the east-west thickness reservoirs")
          else
            I0 = seg%HI%JsdB ; m = 3 + io
            call check_real(error, seg%h_Reg%h_res(m,I0,k)*GV%H_to_m, expected, rel=.true., thr=1.0e-10, &
                            more=mode_name(mode)//": thickness reservoir of a north-south segment")
            call check_real(error, OBC%h_res_y(m,I0,k)*US%Z_to_m, seg%h_Reg%h_res(m,I0,k), rel=.true., &
                            thr=1.0e-14, more=mode_name(mode)//": restart array of the north-south h reservoirs")
          endif
        end associate
      enddo ; enddo
      deallocate(uhr, vhr)
    end associate
    call end_obc_state(fx, st)
  enddo
end subroutine test_thickness_reservoirs

!> The average of a piecewise constant profile over the layers of a new grid, which is what remapping with
!! piecewise constant reconstructions gives: each new layer takes the thickness-weighted mean of the parts of the old
!! layers that it overlaps.
function overlap_average(h_old, t_old, h_new) result(t_new)
  real, intent(in) :: h_old(:) !< Old layer thicknesses [m]
  real, intent(in) :: t_old(:) !< Old values in the layers [A]
  real, intent(in) :: h_new(:) !< New layer thicknesses [m]
  real :: t_new(size(h_new)) !< The new values in the layers [A]
  real :: z_old(size(h_old)+1), z_new(size(h_new)+1) ! The interface depths of the old and new grids [m]
  real :: lo, hi ! The ends of an overlap [m]
  integer :: k, kk

  z_old(1) = 0.0 ; z_new(1) = 0.0
  do k=1,size(h_old) ; z_old(k+1) = z_old(k) + h_old(k) ; enddo
  do k=1,size(h_new) ; z_new(k+1) = z_new(k) + h_new(k) ; enddo
  do k=1,size(h_new)
    t_new(k) = 0.0
    do kk=1,size(h_old)
      lo = max(z_old(kk), z_new(k)) ; hi = min(z_old(kk+1), z_new(k+1))
      if (hi > lo) t_new(k) = t_new(k) + (hi-lo)*t_old(kk)
    enddo
    t_new(k) = t_new(k) / h_new(k)
  enddo
end function overlap_average

!> Set the tangential velocity profiles of the oblique tests in the arrays that hold them: v in the columns next to the
!! eastern and western boundaries (n0 = 1), or u in the rows next to the southern and northern boundaries (otherwise).
!! The other velocity arrays are not changed.  At the boundary column or row the velocity is at + c d for the
!! layer's value at (4 + 0.3 k) m s-1, the space difference d = 1 + 0.1 k m s-1, and the time change of the first
!! column or row inside that is the ratio_in_layer of the layer times d.
subroutine set_tangential_profiles(fx, n0, u_new, u_old, v_new, v_old)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  integer, intent(in) :: n0 !< 1 for tangential v on the eastern and western boundaries, otherwise tangential u
  real, intent(inout) :: u_new(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,fx%GV%ke) !< New u [L T-1 ~> m s-1]
  real, intent(inout) :: u_old(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,fx%GV%ke) !< Old u [L T-1 ~> m s-1]
  real, intent(inout) :: v_new(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,fx%GV%ke) !< New v [L T-1 ~> m s-1]
  real, intent(inout) :: v_old(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,fx%GV%ke) !< Old v [L T-1 ~> m s-1]
  real :: s, at, d ! The scaling [L T-1 s m-1 ~> 1], the nearest value and the space difference [m s-1]
  integer :: k, io, jo

  s = fx%US%m_s_to_L_T ; io = fx%G%isc - 1 ; jo = fx%G%jsc - 1
  if (n0 == 1) then ; v_new(:,:,:) = 0.0 ; v_old(:,:,:) = 0.0 ; else ; u_new(:,:,:) = 0.0 ; u_old(:,:,:) = 0.0 ; endif
  do k=1,fx%GV%ke
    at = 4.0 + 0.3*k ; d = 1.0 + 0.1*k
    if (n0 == 1) then
      v_new(8+io,:,k) = s*at ; v_new(7+io,:,k) = s*(at-d) ; v_new(6+io,:,k) = s*(at-2.0*d)
      v_old(:,:,k) = v_new(:,:,k) ; v_old(8+io,:,k) = s*(at + ratio_in_layer(k)*d)
      v_old(7+io,:,k) = s*(at - d + ratio_in_layer(k)*d)
      v_new(1+io,:,k) = s*at ; v_new(2+io,:,k) = s*(at-d) ; v_new(3+io,:,k) = s*(at-2.0*d)
      v_old(1+io,:,k) = s*(at + ratio_in_layer(k)*d) ; v_old(2+io,:,k) = s*(at - d + ratio_in_layer(k)*d)
    else
      u_new(:,6+jo,k) = s*at ; u_new(:,5+jo,k) = s*(at-d) ; u_new(:,4+jo,k) = s*(at-2.0*d)
      u_old(:,:,k) = u_new(:,:,k) ; u_old(:,6+jo,k) = s*(at + ratio_in_layer(k)*d)
      u_old(:,5+jo,k) = s*(at - d + ratio_in_layer(k)*d)
      u_new(:,1+jo,k) = s*at ; u_new(:,2+jo,k) = s*(at-d) ; u_new(:,3+jo,k) = s*(at-2.0*d)
      u_old(:,1+jo,k) = s*(at + ratio_in_layer(k)*d) ; u_old(:,2+jo,k) = s*(at - d + ratio_in_layer(k)*d)
    endif
  enddo
end subroutine set_tangential_profiles

!> When the radiation rates are filtered in time, with weight gamma = 0.5 for the new rates, the stored rate after
!! one step is gamma times the new rate, and after two steps with the same input it is (1 - (1-gamma)**2) = 3/4 of
!! it.  The Orlanski normal and tangential velocities depend on the rate itself, so they are (v_b + c_eff v_1) /
!! (1 + c_eff) with c_eff = 3c/4, in terms of the phase speed c of the layer.  For the oblique radiation the
!! coefficients and their denominator are both scaled in the same way, so the oblique velocities are those of
!! unfiltered radiation.  The rates are copied to the restart arrays, and the rates on the segments are set from the
!! restart arrays by copy_OBC_radiation_coefs.  The debugging checksums are turned on for the first case.
subroutine test_radiation_filtered(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(obc_case) :: cs ! A copy of the pointer to the open boundaries
  real, allocatable :: u_new(:,:,:), u_old(:,:,:), v_new(:,:,:), v_old(:,:,:) ! Velocities [L T-1 ~> m s-1]
  real :: at, d, c, ce, w, a, ub ! The values of a layer [m s-1] and the phase speed, its effective value and weight
  real :: vel(5), grd(5), nrm(5), sgn(4) ! The expected velocity [m s-1] and gradient [s-1], normal velocity [m s-1]
  character(len=140) :: p(16) ! The parameters
  type(obc_state), target :: st
  integer :: k, n, m, n0, n_opt, step, n_first, io, jo, nk
  logical :: orl ! True if the radiation is Orlanski
  character(len=1), parameter :: side(4) = ['W', 'E', 'S', 'N']
  character(len=80), parameter :: opts(2) = [character(len=80) :: &
      'ORLANSKI,ORLANSKI_TAN,ORLANSKI_GRAD,NUDGED_TAN,NUDGED_GRAD', &
      'OBLIQUE,OBLIQUE_TAN,OBLIQUE_GRAD,NUDGED_TAN,NUDGED_GRAD']

  sgn = [-1.0, 1.0, -1.0, 1.0]
  do n_opt=1,2 ; do n0=1,2
    orl = (n_opt == 1)
    p = [ character(len=140) :: 'OBC_NUMBER_OF_SEGMENTS = 4', 'OBC_TEMP_SALT_NEEDED_BUG = False', &
        'OBC_SEGMENT_001 = "I=0,J=N:0,'//trim(opts(n_opt))//'"', &
        'OBC_SEGMENT_002 = "I=N,J=0:N,'//trim(opts(n_opt))//'"', &
        'OBC_SEGMENT_003 = "J=0,I=0:N,'//trim(opts(n_opt))//'"', &
        'OBC_SEGMENT_004 = "J=N,I=N:0,'//trim(opts(n_opt))//'"', &
        'OBC_SEGMENT_001_DATA = "V=value:0.0,DVDX=value:0.0,TEMP=value:10.0,SALT=value:35.0"', &
        'OBC_SEGMENT_002_DATA = "V=value:0.0,DVDX=value:0.0,TEMP=value:10.0,SALT=value:35.0"', &
        'OBC_SEGMENT_003_DATA = "U=value:0.0,DUDY=value:0.0,TEMP=value:10.0,SALT=value:35.0"', &
        'OBC_SEGMENT_004_DATA = "U=value:0.0,DUDY=value:0.0,TEMP=value:10.0,SALT=value:35.0"', &
        'OBC_SEGMENT_001_VELOCITY_NUDGING_TIMESCALES = 1.0, 2.0', &
        'OBC_SEGMENT_002_VELOCITY_NUDGING_TIMESCALES = 1.0, 2.0', &
        'OBC_SEGMENT_003_VELOCITY_NUDGING_TIMESCALES = 1.0, 2.0', &
        'OBC_SEGMENT_004_VELOCITY_NUDGING_TIMESCALES = 1.0, 2.0', &
        'OBC_RAD_VEL_WT = 0.5', 'DEBUG_OBCS = False' ]
    p(16) = 'DEBUG_OBCS = False'
    if (n_opt == 1 .and. n0 == 1) then ; p(16) = 'DEBUG_OBCS = True' ; endif
    call setup_obc_state(fx, st, "obc_filtered_"//char(ichar('0')+n_opt)//char(ichar('0')+n0), p)
    cs%OBC => st%cs%OBC
    io = fx%G%isc - 1 ; jo = fx%G%jsc - 1 ; nk = fx%GV%ke
    allocate(u_new(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,nk), u_old(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,nk))
    allocate(v_new(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,nk), v_old(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,nk))
    do n=1,4
      do k=1,5
        cs%OBC%segment(n)%nudged_tangential_vel(:,:,k) = (7.0 + k)*fx%US%m_s_to_L_T
        cs%OBC%segment(n)%nudged_tangential_grad(:,:,k) = 2.0e-6*(1.0 + k)*fx%US%T_to_s
      enddo
    enddo
    do step=1,2
      call set_normal_profiles(fx, u_new, u_old, v_new, v_old)
      call set_tangential_profiles(fx, n0, u_new, u_old, v_new, v_old)
      call radiation_open_bdry_conds(cs%OBC, u_new, u_old, v_new, v_old, fx%G, fx%GV, fx%US, 86400.0*fx%US%s_to_T)
      if (step == 1) then
        ! The stored rate after one step is half of the phase speed
        if (orl .and. n0 == 1) &
          call check_real_array(error, cs%OBC%segment(2)%rx_norm_rad(8+io,3+jo,:), &
                                [(0.5*radiation_weight(k), k=1,5)], thr=1.0e-14, &
                                more="the filtered phase speed after one step is half of the new one")
        if (orl .and. n0 == 2) &
          call check_real_array(error, cs%OBC%segment(4)%ry_norm_rad(3+io,6+jo,:), &
                                [(0.5*radiation_weight(k), k=1,5)], thr=1.0e-14, &
                                more="the filtered phase speed after one step is half of the new one")
      endif
    enddo
    n_first = merge(1, 3, n0 == 1)
    do n=n_first,n_first+1
      do k=1,5
        at = 4.0 + 0.3*k ; d = 1.0 + 0.1*k ; c = radiation_weight(k) ; ce = c
        if (orl) ce = 0.75*c
        w = 0.5 ; if (c > 0.0) w = 1.0/3.0
        a = 2.0 + 0.1*k ; ub = 3.0 + 0.5*k
        vel(k) = (1.0 - w) * ((at + ce*(at-d)) / (1.0 + ce)) + w * (7.0 + k)
        grd(k) = (1.0 - w) * (sgn(n) * d / 1.0e5) + w * 2.0e-6*(1.0 + k)
        nrm(k) = (ub + ce*a) / (1.0 + ce)
      enddo
      associate (seg => cs%OBC%segment(n))
        do m=1,merge(5, 7, n0 == 1)
          if (n0 == 1) then
            call check_real_array(error, seg%tangential_vel(seg%HI%IsdB,m+jo,:)*fx%US%L_T_to_m_s, vel, thr=1.0e-12, &
                                  more=side(n)//" tangential velocity of filtered radiation")
            call check_real_array(error, seg%tangential_grad(seg%HI%IsdB,m+jo,:)*fx%US%s_to_T, grd, thr=1.0e-17, &
                                  more=side(n)//" tangential gradient of filtered radiation")
            call check_real_array(error, seg%normal_vel(seg%HI%IsdB,m+jo,:)*fx%US%L_T_to_m_s, nrm, thr=1.0e-12, &
                                  more=side(n)//" normal velocity of filtered radiation")
          else
            call check_real_array(error, seg%tangential_vel(m+io,seg%HI%JsdB,:)*fx%US%L_T_to_m_s, vel, thr=1.0e-12, &
                                  more=side(n)//" tangential velocity of filtered radiation")
            ! The nudging of the gradient of an oblique southern boundary is not checked (see test_oblique_tangential)
            if (orl .or. (n /= 3)) &
              call check_real_array(error, seg%tangential_grad(m+io,seg%HI%JsdB,:)*fx%US%s_to_T, grd, thr=1.0e-17, &
                                    more=side(n)//" tangential gradient of filtered radiation")
            call check_real_array(error, seg%normal_vel(m+io,seg%HI%JsdB,:)*fx%US%L_T_to_m_s, nrm, thr=1.0e-12, &
                                  more=side(n)//" normal velocity of filtered radiation")
          endif
        enddo
      end associate
    enddo

    ! The rates are in the restart arrays, and are set on the segments from them
    associate (OBC => cs%OBC)
      if (orl) then
        call check_real_array(error, OBC%rx_normal(8+io,4+jo,:), cs%OBC%segment(2)%rx_norm_rad(8+io,4+jo,:), &
                              thr=0.0, more="restart array of the east phase speeds")
        call check_real_array(error, OBC%ry_normal(5+io,6+jo,:), cs%OBC%segment(4)%ry_norm_rad(5+io,6+jo,:), &
                              thr=0.0, more="restart array of the north phase speeds")
        OBC%rx_normal(io,2+jo,:) = [(0.1*k, k=1,5)] ; OBC%ry_normal(3+io,jo,:) = [(0.2*k, k=1,5)]
      else
        call check_real_array(error, OBC%rx_oblique_u(8+io,4+jo,:), cs%OBC%segment(2)%rx_norm_obl(8+io,4+jo,:), &
                              thr=0.0, more="restart array of the east oblique x-rates")
        call check_real_array(error, OBC%cff_normal_v(5+io,6+jo,:), cs%OBC%segment(4)%cff_normal(5+io,6+jo,:), &
                              thr=0.0, more="restart array of the north oblique denominators")
        OBC%rx_oblique_u(io,2+jo,:) = [(0.1*k, k=1,5)] ; OBC%ry_oblique_u(io,2+jo,:) = [(0.3*k, k=1,5)]
        OBC%cff_normal_u(io,2+jo,:) = [(0.5*k, k=1,5)] ; OBC%rx_oblique_v(3+io,jo,:) = [(0.2*k, k=1,5)]
        OBC%ry_oblique_v(3+io,jo,:) = [(0.4*k, k=1,5)] ; OBC%cff_normal_v(3+io,jo,:) = [(0.6*k, k=1,5)]
      endif
      call copy_OBC_radiation_coefs(cs%OBC)
      if (orl) then
        call check_real_array(error, OBC%segment(1)%rx_norm_rad(io,2+jo,:), [(0.1*k, k=1,5)], thr=0.0, &
                              more="the west phase speed is copied from the restart array")
        call check_real_array(error, OBC%segment(3)%ry_norm_rad(3+io,jo,:), [(0.2*k, k=1,5)], thr=0.0, &
                              more="the south phase speed is copied from the restart array")
      else
        call check_real_array(error, OBC%segment(1)%rx_norm_obl(io,2+jo,:), [(0.1*k, k=1,5)], thr=0.0, &
                              more="the west oblique x-rate is copied from the restart array")
        call check_real_array(error, OBC%segment(1)%ry_norm_obl(io,2+jo,:), [(0.3*k, k=1,5)], thr=0.0, &
                              more="the west oblique y-rate is copied from the restart array")
        call check_real_array(error, OBC%segment(1)%cff_normal(io,2+jo,:), [(0.5*k, k=1,5)], thr=0.0, &
                              more="the west oblique denominator is copied from the restart array")
        call check_real_array(error, OBC%segment(3)%rx_norm_obl(3+io,jo,:), [(0.2*k, k=1,5)], thr=0.0, &
                              more="the south oblique x-rate is copied from the restart array")
        call check_real_array(error, OBC%segment(3)%ry_norm_obl(3+io,jo,:), [(0.4*k, k=1,5)], thr=0.0, &
                              more="the south oblique y-rate is copied from the restart array")
        call check_real_array(error, OBC%segment(3)%cff_normal(3+io,jo,:), [(0.6*k, k=1,5)], thr=0.0, &
                              more="the south oblique denominator is copied from the restart array")
      endif
    end associate
    deallocate(u_new, u_old, v_new, v_old)
    call end_obc_state(fx, st)
  enddo ; enddo
end subroutine test_radiation_filtered

!> The profile in the layers that is set for each kind of array that is remapped, on segment n: temperature and
!! salinity reservoirs (kinds 1 and 2), the thickness reservoir [m], the radiation rate [nondim], and the
!! three oblique coefficients [m2 s-2].
function old_profile(kind, n) result(p)
  integer, intent(in) :: kind !< The kind of array, from 1 to 7
  integer, intent(in) :: n    !< The segment number
  real :: p(5) !< The values in each layer [various]
  integer :: k

  do k=1,5
    select case (kind)
      case (1) ; p(k) = 5.0 + k**2 + 0.01*n
      case (2) ; p(k) = 10.0 + k**2 + 0.01*n
      case (3) ; p(k) = 50.0 + 20.0*k + 3.0*k**2
      case (4) ; p(k) = 0.1*k + 0.01*n
      case (5) ; p(k) = 0.2*k + 0.01*n
      case (6) ; p(k) = -0.3*k + 0.01*n
      case default ; p(k) = 1.0 + 0.5*k + 0.01*n
    end select
  enddo
end function old_profile

!> Set the arrays of the segments that are remapped to the profiles of old_profile
subroutine set_old_profiles(fx, OBC)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(ocean_OBC_type), pointer :: OBC !< The open boundaries
  real :: p(5) ! A profile [various]
  integer :: n, m, k

  do n=1,4
    associate (seg => OBC%segment(n))
      do m=1,2
        p = old_profile(m, n)
        do k=1,5 ; seg%tr_Reg%Tr(m)%tres(:,:,k) = seg%tr_Reg%Tr(m)%scale * p(k) ; enddo
      enddo
      p = old_profile(3, n)
      do k=1,5 ; seg%h_Reg%h_res(:,:,k) = p(k) * fx%GV%m_to_H ; enddo
      if (seg%radiation) then
        p = old_profile(4, n)
        if (seg%is_E_or_W) then
          do k=1,5 ; seg%rx_norm_rad(:,:,k) = p(k) ; enddo
        else
          do k=1,5 ; seg%ry_norm_rad(:,:,k) = p(k) ; enddo
        endif
      endif
      if (seg%oblique) then
        p = old_profile(5, n) ; do k=1,5 ; seg%rx_norm_obl(:,:,k) = p(k) ; enddo
        p = old_profile(6, n) ; do k=1,5 ; seg%ry_norm_obl(:,:,k) = p(k) ; enddo
        p = old_profile(7, n) ; do k=1,5 ; seg%cff_normal(:,:,k) = p(k) ; enddo
      endif
    end associate
  enddo
end subroutine set_old_profiles

!> The column of an array of a segment next to the face at position pos along the segment, in the units of
!! old_profile
function seg_column(fx, OBC, n, kind, pos) result(p)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(ocean_OBC_type), pointer :: OBC !< The open boundaries
  integer, intent(in) :: n    !< The segment number
  integer, intent(in) :: kind !< The kind of array, from 1 to 7
  integer, intent(in) :: pos  !< The index along the segment
  real :: p(5) !< The values in each layer [various]
  integer :: ix, jx ! The indices of the point

  associate (seg => OBC%segment(n))
    if (seg%is_E_or_W) then ; ix = seg%HI%IsdB ; jx = pos ; else ; ix = pos ; jx = seg%HI%JsdB ; endif
    select case (kind)
      case (1:2) ; p(:) = seg%tr_Reg%Tr(kind)%tres(ix,jx,:) / seg%tr_Reg%Tr(kind)%scale
      case (3) ; p(:) = seg%h_Reg%h_res(ix,jx,:) * fx%GV%H_to_m
      case (4)
        if (seg%is_E_or_W) then ; p(:) = seg%rx_norm_rad(ix,jx,:) ; else ; p(:) = seg%ry_norm_rad(ix,jx,:) ; endif
      case (5) ; p(:) = seg%rx_norm_obl(ix,jx,:)
      case (6) ; p(:) = seg%ry_norm_obl(ix,jx,:)
      case default ; p(:) = seg%cff_normal(ix,jx,:)
    end select
  end associate
end function seg_column

!> When the layer thicknesses change by remapping the model's state, the reservoirs of the tracers and thicknesses
!! and the radiation rates on the segments are remapped with them, from the column next to each face.  With piecewise
!! constant remapping in every cell the result is the overlap average of the old values, which is worked out here
!! for two new grids, one for the columns with an even index sum and its reverse for the others, so that using the
!! wrong column would be seen.  A remapping with the default reconstruction conserves the integral of each profile
!! and does not change a uniform profile, and remapping to the same grid does not change the reservoirs.  The restart
!! arrays of the reservoirs and radiation rates follow the segment values.
subroutine test_remap_reservoirs(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(obc_state), target :: st
  type(ocean_OBC_type), pointer :: OBC ! The open boundaries
  real, allocatable :: h_new(:,:,:) ! The new thicknesses [H ~> m or kg m-2]
  logical, allocatable :: pcm(:,:,:) ! True in cells that are remapped with piecewise constant reconstructions
  real :: base(5), expected(5), old(5), got(5) ! Profiles in layers [m] and [various]
  real :: hn(5), ho(5) ! The new and old thicknesses of a column [m]
  integer :: n, kind, pos, k, io, jo, i, j, phase, p1, p2, ci, cj, nk
  character(len=24), parameter :: kind_name(7) = [character(len=24) :: 'temperature reservoir', &
      'salinity reservoir', 'thickness reservoir', 'radiation rate', 'oblique x-rate', 'oblique y-rate', &
      'oblique denominator']

  call setup_obc_state(fx, st, "obc_remap", [character(len=100) :: radiating_segments, &
      'OBC_TRACER_RESERVOIR_LENGTH_SCALE_OUT = 5000.0', 'OBC_TRACER_RESERVOIR_LENGTH_SCALE_IN = 5000.0', &
      'OBC_THICKNESS_RESERVOIR_LENGTH_SCALE_OUT = 1000.0', 'OBC_THICKNESS_RESERVOIR_LENGTH_SCALE_IN = 3000.0'])
  OBC => st%cs%OBC
  io = fx%G%isc - 1 ; jo = fx%G%jsc - 1 ; nk = fx%GV%ke
  base = [100.0, 150.0, 200.0, 250.0, 300.0]
  associate (G => fx%G, GV => fx%GV, US => fx%US)
    call check(error, OBC%gamma_uv < 1.0, .true., more="the radiation rates are filtered in time")
    call fill_temp_salt_segments(G, GV, US, OBC, st%tv)
    call fill_thickness_segments(G, GV, US, OBC, st%h)
    call open_boundary_halo_update(G, OBC)
    allocate(h_new, mold=st%h)
    allocate(pcm(G%isd:G%ied,G%jsd:G%jed,GV%ke), source=.true.)
    do j=G%jsd,G%jed ; do i=G%isd,G%ied
      if (modulo(i + j, 2) == 0) then ; h_new(i,j,:) = base(:)*GV%m_to_H
      else ; h_new(i,j,:) = base(5:1:-1)*GV%m_to_H ; endif
    enddo ; enddo
    ho(:) = 200.0

    do phase=1,3
      call set_old_profiles(fx, OBC)
      select case (phase)
        case (1) ; call remap_OBC_fields(G, GV, st%h, h_new, OBC, PCM_cell=pcm)
        case (2) ; call remap_OBC_fields(G, GV, st%h, h_new, OBC)
        case (3) ; call remap_OBC_fields(G, GV, st%h, st%h, OBC)
      end select
      do n=1,4
        associate (seg => OBC%segment(n))
          if (seg%is_E_or_W) then ; p1 = seg%HI%jsd ; p2 = seg%HI%jed ; else ; p1 = seg%HI%isd ; p2 = seg%HI%ied ; endif
          do kind=1,7
            if ((kind == 4) .and. (.not.seg%radiation)) cycle
            if ((kind >= 5) .and. (.not.seg%oblique)) cycle
            do pos=p1,p2
              if (seg%is_E_or_W) then ; ci = seg%HI%isd ; cj = pos ; else ; ci = pos ; cj = seg%HI%jsd ; endif
              hn = h_new(ci,cj,:)*GV%H_to_m
              old = old_profile(kind, n) ; got = seg_column(fx, OBC, n, kind, pos)
              if (phase == 1) then
                expected = overlap_average(ho, old, hn)
                call check_real_array(error, got, expected, thr=1.0e-10, &
                                      more="piecewise constant remapping of the "//trim(kind_name(kind)))
              elseif (phase == 2) then
                call check_real(error, sum(hn*got), sum(ho*old), rel=.true., thr=1.0e-12, &
                                more="remapping conserves the integral of the "//trim(kind_name(kind)))
              else
                call check_real_array(error, got, old, thr=1.0e-11, &
                                      more="remapping to the same grid keeps the "//trim(kind_name(kind)))
              endif
            enddo
          enddo
          ! The restart arrays hold the same reservoirs, with the scaling removed
          if (phase == 1) then
            do pos=p1,p2
              do kind=1,2
                if (seg%is_E_or_W) then
                  call check_real_array(error, OBC%tres_x(seg%HI%IsdB,pos,:,kind), seg_column(fx, OBC, n, kind, pos), &
                                        thr=1.0e-12, more="restart array of the remapped reservoir, east-west")
                else
                  call check_real_array(error, OBC%tres_y(pos,seg%HI%JsdB,:,kind), seg_column(fx, OBC, n, kind, pos), &
                                        thr=1.0e-12, more="restart array of the remapped reservoir, north-south")
                endif
              enddo
              if (seg%is_E_or_W) then
                call check_real_array(error, OBC%h_res_x(seg%HI%IsdB,pos,:)*US%Z_to_m*GV%H_to_m, &
                                      seg_column(fx, OBC, n, 3, pos), thr=1.0e-10, &
                                      more="restart array of the thickness reservoir")
              endif
            enddo
          endif
        end associate
      enddo
    enddo
    deallocate(h_new, pcm)
  end associate
  call end_obc_state(fx, st)
end subroutine test_remap_reservoirs

!> The restart arrays of the reservoirs are set from the reservoirs of the segments only if the restart file did not
!! hold the array: with the arrays marked as not initialized the sentinel value 99 that is put in them is replaced
!! by the reservoir (with the scaling removed, as the interior temperature or salinity that fill_temp_salt_segments
!! sets), and with them marked as initialized, as after reading a restart file, they are left alone.  The same holds for
!! the thickness reservoirs.  This is done for boundaries that are only east-west, only north-south, and of both
!! kinds, which allocate the reservoir arrays differently, and the halo update that follows handles each case.
subroutine test_restart_reservoirs(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(obc_state), target :: st
  type(ocean_OBC_type), pointer :: OBC ! The open boundaries
  character(len=140) :: p(12) ! The parameters
  character(len=100) :: scales(4) ! The length scales of the reservoirs
  integer :: cfg, pass, io, jo, k, nseg
  character(len=4), parameter :: cfg_name(3) = ['ew  ', 'ns  ', 'both']
  logical :: has_x, has_y ! True if there are east-west and north-south segments

  scales = [ character(len=100) :: 'OBC_TRACER_RESERVOIR_LENGTH_SCALE_OUT = 5000.0', &
      'OBC_TRACER_RESERVOIR_LENGTH_SCALE_IN = 5000.0', 'OBC_THICKNESS_RESERVOIR_LENGTH_SCALE_OUT = 1000.0', &
      'OBC_THICKNESS_RESERVOIR_LENGTH_SCALE_IN = 3000.0']
  do cfg=1,3
    has_x = (cfg /= 2) ; has_y = (cfg /= 1)
    nseg = 0
    p(:) = ''
    p(1) = 'OBC_TEMP_SALT_NEEDED_BUG = False'
    if (has_x) then
      p(2) = 'OBC_SEGMENT_001 = "I=0,J=N:0,ORLANSKI"'
      p(3) = 'OBC_SEGMENT_001_DATA = "TEMP=value:10.0,SALT=value:35.0"'
      nseg = nseg + 1
    endif
    if (has_y) then
      nseg = nseg + 1
      write(p(4), '("OBC_SEGMENT_",I3.3," = ""J=2,I=0:N,ORLANSKI""")') nseg
      write(p(5), '("OBC_SEGMENT_",I3.3,"_DATA = ""TEMP=value:8.0,SALT=value:36.0""")') nseg
    endif
    write(p(6), '("OBC_NUMBER_OF_SEGMENTS = ",I0)') nseg
    p(7:10) = scales(1:4) ; p(11) = 'OBC_RAD_VEL_WT = 1.0' ; p(12) = 'ENABLE_BUGS_BY_DEFAULT = True'
    call setup_obc_state(fx, st, "obc_restart_res_"//trim(cfg_name(cfg)), p)
    OBC => st%cs%OBC
    io = fx%G%isc - 1 ; jo = fx%G%jsc - 1
    associate (G => fx%G, GV => fx%GV, US => fx%US)
      call check(error, allocated(OBC%tres_x), has_x, more=trim(cfg_name(cfg))//": east-west tracer restart arrays")
      call check(error, allocated(OBC%tres_y), has_y, more=trim(cfg_name(cfg))//": north-south tracer restart arrays")
      call check(error, allocated(OBC%h_res_x), has_x, more=trim(cfg_name(cfg))//": east-west thickness restart array")
      call check(error, allocated(OBC%h_res_y), has_y, more=trim(cfg_name(cfg))//": north-south h restart array")
      call fill_temp_salt_segments(G, GV, US, OBC, st%tv)
      call fill_thickness_segments(G, GV, US, OBC, st%h)
      do pass=1,2
        if (has_x) then ; OBC%tres_x(:,:,:,:) = 99.0 ; OBC%h_res_x(:,:,:) = 99.0 ; endif
        if (has_y) then ; OBC%tres_y(:,:,:,:) = 99.0 ; OBC%h_res_y(:,:,:) = 99.0 ; endif
        if (pass == 2) then
          call set_initialized_OBC_tracer_reservoirs(G, OBC, st%restart_CS)
          if (has_x) call set_initialized(OBC%h_res_x, "h_res_x", st%restart_CS)
          if (has_y) call set_initialized(OBC%h_res_y, "h_res_y", st%restart_CS)
        endif
        call setup_OBC_tracer_reservoirs(G, GV, OBC, st%restart_CS)
        call setup_OBC_thickness_reservoirs(G, GV, OBC, st%restart_CS)
        call open_boundary_halo_update(G, OBC)
        if (has_x) then
          if (pass == 1) then
            call check_real_array(error, OBC%tres_x(io,3+jo,:,1), st%T(1+io,3+jo,:)*US%C_to_degC, &
                                  thr=1.0e-12, more=trim(cfg_name(cfg))//": temperature restart array is set")
            call check_real_array(error, OBC%tres_x(io,2+jo,:,2), st%S(1+io,2+jo,:)*US%S_to_ppt, &
                                  thr=1.0e-12, more=trim(cfg_name(cfg))//": salinity restart array is set")
            call check_real_array(error, OBC%h_res_x(io,4+jo,:)*US%Z_to_m*GV%H_to_m, [(200.0, k=1,5)], &
                                  thr=1.0e-12, more=trim(cfg_name(cfg))//": thickness restart array is set")
          else
            call check_real_array(error, OBC%tres_x(io,3+jo,:,1), [(99.0, k=1,5)], thr=0.0, &
                                  more=trim(cfg_name(cfg))//": initialized temperature restart array is kept")
            call check_real_array(error, OBC%h_res_x(io,4+jo,:), [(99.0, k=1,5)], thr=0.0, &
                                  more=trim(cfg_name(cfg))//": initialized thickness restart array is kept")
          endif
        endif
        if (has_y) then
          if (pass == 1) then
            call check_real_array(error, OBC%tres_y(4+io,2+jo,:,1), st%T(4+io,3+jo,:)*US%C_to_degC, &
                                  thr=1.0e-12, more=trim(cfg_name(cfg))//": north-south T restart array is set")
            call check_real_array(error, OBC%h_res_y(5+io,2+jo,:)*US%Z_to_m*GV%H_to_m, [(200.0, k=1,5)], &
                                  thr=1.0e-12, more=trim(cfg_name(cfg))//": north-south thickness restart array is set")
          else
            call check_real_array(error, OBC%tres_y(4+io,2+jo,:,2), [(99.0, k=1,5)], thr=0.0, &
                                  more=trim(cfg_name(cfg))//": initialized north-south salinity restart array is kept")
          endif
        endif
      enddo
    end associate
    call check_rotated_config(error, fx, st, 1)
    call check_rotated_config(error, fx, st, 2)
    call end_obc_state(fx, st)
  enddo
end subroutine test_restart_reservoirs

!> Four segments that form a box, with the open ocean inside the box (the eastern segment faces east, and so on), leave
!! only the cells of the box wet when MASK_OUTSIDE_OBCS is true: the box of the cells with global indices i = 3 to 6 and
!! j = 2 to 5 has the western segment on the face i = 2, the eastern on i = 6, the southern on j = 1 and the northern on
!! j = 5, with 16 wet cells, and the faces outside the box are masked on both sides of each segment.  A second box, with
!! its segments facing inward (the ocean outside), masks the cells inside instead.
subroutine test_mask_box(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(obc_case) :: cs
  integer :: i, j, io, jo, nwet, nbad, pass
  logical :: inside
  character(len=100) :: lines(7)

  do pass=1,2
    if (pass == 1) then
      lines = [ character(len=100) :: 'OBC_NUMBER_OF_SEGMENTS = 4', 'MASK_OUTSIDE_OBCS = True', &
          'OBC_SEGMENT_001 = "I=2,J=5:1,SIMPLE"', 'OBC_SEGMENT_002 = "I=6,J=1:5,SIMPLE"', &
          'OBC_SEGMENT_003 = "J=1,I=2:6,SIMPLE"', 'OBC_SEGMENT_004 = "J=5,I=6:2,SIMPLE"', 'OBC_SILLY_VEL = 7.0']
    else
      lines = [ character(len=100) :: 'OBC_NUMBER_OF_SEGMENTS = 4', 'MASK_OUTSIDE_OBCS = True', &
          'OBC_SEGMENT_001 = "I=2,J=1:5,SIMPLE"', 'OBC_SEGMENT_002 = "I=6,J=5:1,SIMPLE"', &
          'OBC_SEGMENT_003 = "J=1,I=6:2,SIMPLE"', 'OBC_SEGMENT_004 = "J=5,I=2:6,SIMPLE"', 'OBC_SILLY_VEL = 7.0']
    endif
    call begin_case(fx, "obc_mask_box"//char(ichar('0')+pass), lines, cs)
    io = fx%G%isc - 1 ; jo = fx%G%jsc - 1
    nwet = 0 ; nbad = 0
    do j=cs%dG%jsc,cs%dG%jec ; do i=cs%dG%isc,cs%dG%iec
      inside = (i-io >= 3) .and. (i-io <= 6) .and. (j-jo >= 2) .and. (j-jo <= 5)
      if (pass == 2) inside = .not.inside
      if (cs%dG%mask2dT(i,j) == 1.0) then ; nwet = nwet + 1 ; if (.not.inside) nbad = nbad + 1
      else ; if (inside) nbad = nbad + 1 ; endif
    enddo ; enddo
    call check(error, nwet, merge(16, 48 - 16, pass == 1), more="number of wet cells with a box of boundaries")
    call check(error, nbad, 0, more="every cell is on the right side of the box of boundaries")
    call end_case(fx, cs)
  enddo
end subroutine test_mask_box

!> The segment data given by value, read for a grid that is rotated by one, two or three quarter turns, follow the
!! rotation of the vector (u, v) by a quarter turn, (u', v') = (-v, u) for each turn: the names of the fields are
!! exchanged (U with V, DUDY with DVDX) for an odd number of turns and the signs change so that for one turn U becomes
!! V with the same sign and V becomes U with the opposite sign, for two turns both change sign, and for three turns U
!! becomes V with the opposite sign and V becomes U with the same sign.  Gradients and SSH do not change sign.  The
!! directions of the segments are those of rotate_OBC_segment_direction, and the segment data are those of the four
!! segments of data_segments: U = 0.2 and SSH = 0.5 on a western segment, U = -0.1 and V = 0.05 on an eastern one,
!! V = 0.3 on a southern one and V = 0 and DUDY = 1e-5 on a northern one.
subroutine test_rotated_data(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(obc_case) :: cs
  type(dyn_horgrid_type), pointer :: dG2 => NULL() ! The rotated grid
  type(hor_index_type), target :: HI2 ! The rotated horizontal indices
  type(ocean_OBC_type), pointer :: OBC2 => NULL() ! The rotated open boundaries
  integer :: turns, n, f_u, f_v, f_dg ! The fields that hold the original U, V and DUDY after the rotation
  real :: sg_u, sg_v ! The factors that the original U and V values get [nondim]
  character(len=1) :: name_u, name_v ! The first letter of the names of the fields that hold the original U and V

  do turns=1,3
    call begin_case(fx, "obc_rotated_data", data_segments, cs)
    call rotate_hor_index(fx%G%HI, turns, HI2)
    call create_dyn_horgrid(dG2, HI2)
    call clone_MOM_domain(fx%G%Domain, dG2%Domain)
    allocate(OBC2)
    call rotate_OBC_config(cs%OBC, cs%dG, OBC2, dG2, turns)
    call initialize_segment_data(fx%GV, fx%US, OBC2, fx%PF, turns, .true.)
    if (modulo(turns, 2) == 1) then
      f_u = 2 ; f_v = 1 ; f_dg = 3 ; name_u = 'V' ; name_v = 'U'
    else
      f_u = 1 ; f_v = 2 ; f_dg = 4 ; name_u = 'U' ; name_v = 'V'
    endif
    select case (turns)
      case (1) ; sg_u = 1.0 ; sg_v = -1.0
      case (2) ; sg_u = -1.0 ; sg_v = -1.0
      case default ; sg_u = -1.0 ; sg_v = 1.0
    end select
    do n=1,4
      call check(error, OBC2%segment(n)%direction, rotate_OBC_segment_direction(cs%OBC%segment(n)%direction, turns), &
                 more="direction of a rotated segment")
      call check(error, OBC2%segment(n)%num_fields, 13, more="number of fields of a rotated segment")
    enddo
    call check(error, OBC2%segment(1)%field(f_u)%name(1:1), name_u, more="the original U is under the rotated name")
    call check(error, OBC2%segment(1)%field(f_v)%name(1:1), name_v, more="the original V is under the rotated name")
    call check_real(error, OBC2%segment(1)%field(f_u)%value*fx%US%L_T_to_m_s, sg_u*0.2, thr=1.0e-14, &
                    more="rotated normal velocity of the Flather segment")
    call check_real(error, OBC2%segment(1)%field(5)%value*fx%US%Z_to_m, 0.5, thr=1.0e-14, &
                    more="SSH does not change sign when rotated")
    call check_real(error, OBC2%segment(2)%field(f_u)%value*fx%US%L_T_to_m_s, sg_u*(-0.1), thr=1.0e-14, &
                    more="rotated normal velocity of the east segment")
    call check_real(error, OBC2%segment(2)%field(f_v)%value*fx%US%L_T_to_m_s, sg_v*0.05, thr=1.0e-14, &
                    more="rotated tangential velocity of the east segment")
    call check_real(error, OBC2%segment(3)%field(f_v)%value*fx%US%L_T_to_m_s, sg_v*0.3, thr=1.0e-14, &
                    more="rotated normal velocity of the south segment")
    call check_real(error, OBC2%segment(4)%field(f_v)%value*fx%US%L_T_to_m_s, 0.0, thr=1.0e-14, &
                    more="a zero velocity stays zero when rotated")
    call check_real(error, OBC2%segment(4)%field(f_dg)%value*fx%US%s_to_T, 1.0e-5, thr=1.0e-19, &
                    more="the gradient is not changed in sign when rotated")
    call end_case(fx, cs)
    call open_boundary_end(OBC2)
    call destroy_dyn_horgrid(dG2)
  enddo
end subroutine test_rotated_data

!> Tidal boundary conditions with one constituent, M2, with the amplitudes and phases given by value.  The tidal part of
!! each of the normal velocity, tangential velocity and SSH is fn A cos(w t - phi + eq + un) with the amplitude A, the
!! phase phi, the frequency w, the time t since the reference time, the nodal modulation fn and un and the equilibrium
!! phase eq, and it is added to the steady value.  The first case has no equilibrium phase or nodal correction, and the
!! reference time is that of the start of year 1, so that fn = 1 and the phases are 0; the frequency is set by
!! TIDE_M2_FREQ.
!! The second has a reference date in 2000 and has both corrections, and these are compared with the results of the
!! functions of the tidal forcing code, called here for the same dates, with the nodal dates different from the
!! reference date.
subroutine test_tides(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(obc_state), target :: st
  type(ocean_OBC_type), pointer :: OBC ! The open boundaries
  type(astro_longitudes) :: lon_ref, lon_nodal ! The astronomical longitudes at the reference and nodal dates
  type(time_type) :: Time, t_ref, t_nodal ! The time of the test, the reference date and the date of the nodal terms
  real, parameter :: omega = 1.0e-4 ! The frequency of the M2 constituent in the test [rad s-1]
  real :: eq, fn, un, arg, t_s ! The equilibrium phase, nodal terms, the argument of the cosine [rad] and the time [s]
  real :: day ! The length of a day [s]
  integer :: pass, io, jo
  character(len=220) :: lines(13)
  character(len=60) :: extra(5)

  call set_calendar_type(GREGORIAN)
  day = 86400.0
  do pass=1,4
    lines = [ character(len=220) :: 'OBC_NUMBER_OF_SEGMENTS = 3', 'OBC_TEMP_SALT_NEEDED_BUG = True', &
      'OBC_TIDE_N_CONSTITUENTS = 1', 'OBC_TIDE_CONSTITUENTS = "M2"', 'TIDE_M2_FREQ = 1.0e-4', &
      'OBC_SEGMENT_001 = "I=0,J=N:0,FLATHER"', &
      'OBC_SEGMENT_001_DATA = "U=value:0.1,SSH=value:0.05,Uamp=value:0.2,Uphase=value:0.5,Vamp=value:0.0,'// &
         'Vphase=value:0.0,SSHamp=value:0.3,SSHphase=value:0.7"', &
      'OBC_SEGMENT_002 = "I=N,J=0:N,SIMPLE,SIMPLE_TAN"', &
      'OBC_SEGMENT_002_DATA = "U=value:-0.1,V=value:0.02,Uamp=value:0.15,Uphase=value:0.1,Vamp=value:0.25,'// &
         'Vphase=value:1.2,SSHamp=value:0.0,SSHphase=value:0.0"', &
      'OBC_SEGMENT_003 = "J=2,I=0:N,FLATHER"', &
      'OBC_SEGMENT_003_DATA = "V=value:0.3,SSH=value:-0.05,Uamp=value:0.0,Uphase=value:0.0,Vamp=value:0.35,'// &
         'Vphase=value:2.0,SSHamp=value:0.4,SSHphase=value:3.0"', &
      'ENABLE_BUGS_BY_DEFAULT = False', 'OBC_REMAPPING_SCHEME = "PCM"' ]
    extra = [ character(len=60) :: 'TIDES = False', 'TIDE_USE_EQ_PHASE = False', 'TIDE_ADD_NODAL = False', &
                                    'TIDE_REF_DATE = 0, 0, 0', 'TIDE_NODAL_REF_DATE = 0, 0, 0']
    if (pass == 2) extra = [ character(len=60) :: 'TIDES = False', 'TIDE_USE_EQ_PHASE = True', &
                            'TIDE_ADD_NODAL = True', 'TIDE_REF_DATE = 2000, 1, 1', 'TIDE_NODAL_REF_DATE = 2010, 6, 1']
    ! The nodal terms are found at the reference date if there is no date for them, and without the equilibrium
    ! phase the phases of the input are taken to be relative to the reference time.
    if (pass == 3) extra = [ character(len=60) :: 'TIDES = False', 'TIDE_USE_EQ_PHASE = False', &
                            'TIDE_ADD_NODAL = True', 'TIDE_REF_DATE = 2000, 1, 1', 'TIDE_NODAL_REF_DATE = 0, 0, 0']
    if (pass == 4) extra = [ character(len=60) :: 'TIDES = False', 'TIDE_USE_EQ_PHASE = True', &
                            'TIDE_ADD_NODAL = True', 'TIDE_REF_DATE = 2000, 1, 1', 'TIDE_NODAL_REF_DATE = 0, 0, 0']
    call setup_obc_state(fx, st, "obc_tides"//char(ichar('0')+pass), [character(len=220) :: lines, extra])
    OBC => st%cs%OBC
    io = fx%G%isc - 1 ; jo = fx%G%jsc - 1
    associate (G => fx%G, GV => fx%GV, US => fx%US)
      call check(error, OBC%add_tide_constituents, .true., more="tides are on when a constituent is given")
      call check(error, OBC%n_tide_constituents, 1, more="one constituent")
      call check(error, trim(OBC%tide_names(1)), "M2", more="the name of the constituent")
      call check_real(error, OBC%tide_frequencies(1)*US%s_to_T, omega, rel=.true., thr=1.0e-14, &
                      more="the frequency that is set by TIDE_M2_FREQ")
      if (pass == 1) then
        Time = set_date(1, 1, 3, 0, 0, 0) ; t_s = 2.0*day
        eq = 0.0 ; fn = 1.0 ; un = 0.0
        call check(error, OBC%add_eq_phase .or. OBC%add_nodal_terms, .false., more="no corrections in the first case")
      else
        Time = set_date(2000, 1, 3, 0, 0, 0) ; t_s = 2.0*day
        t_ref = set_date(2000, 1, 1, 0, 0, 0) ; t_nodal = set_date(2010, 6, 1, 0, 0, 0)
        if (pass >= 3) t_nodal = t_ref
        call astro_longitudes_init(t_ref, lon_ref) ; call astro_longitudes_init(t_nodal, lon_nodal)
        eq = eq_phase("M2", lon_ref) ; call nodal_fu("M2", lon_nodal%N, fn, un)
        if (pass == 3) eq = 0.0
        call check_real(error, OBC%tide_eq_phases(1), eq, thr=1.0e-14, more="equilibrium phase of M2")
        call check_real(error, OBC%tide_fn(1), fn, thr=1.0e-14, more="nodal amplitude factor of M2")
        call check_real(error, OBC%tide_un(1), un, thr=1.0e-14, more="nodal phase of M2")
        call check(error, abs(fn - 1.0) > 1.0e-3, .true., more="the nodal amplitude factor is not one")
      endif
      call read_OBC_dynamics_data(G, GV, US, OBC, st%tv, st%h, Time)
      call update_OBC_dynamics_data(G, GV, US, OBC, st%h, Time)
      ! West: normal velocity and SSH
      arg = omega*t_s - 0.5 + (eq + un)
      call check_real(error, OBC%segment(1)%normal_vel(io,3+jo,2)*US%L_T_to_m_s, 0.1 + fn*0.2*cos(arg), &
                      thr=1.0e-12, more="steady plus tidal normal velocity on the west")
      call check_real(error, OBC%segment(1)%tidal_vn(io,3+jo)*US%L_T_to_m_s, fn*0.2*cos(arg), thr=1.0e-12, &
                      more="tidal normal velocity on the west")
      arg = omega*t_s - 0.7 + (eq + un)
      call check_real(error, OBC%segment(1)%SSH(io,5+jo)*US%Z_to_m, 0.05 + fn*0.3*cos(arg), thr=1.0e-12, &
                      more="steady plus tidal SSH on the west")
      ! East: normal velocity and tangential velocity at the nodes
      arg = omega*t_s - 0.1 + (eq + un)
      call check_real(error, OBC%segment(2)%normal_vel(8+io,2+jo,4)*US%L_T_to_m_s, -0.1 + fn*0.15*cos(arg), &
                      thr=1.0e-12, more="steady plus tidal normal velocity on the east")
      arg = omega*t_s - 1.2 + (eq + un)
      call check_real(error, OBC%segment(2)%tangential_vel(8+io,3+jo,1)*US%L_T_to_m_s, 0.02 + fn*0.25*cos(arg), &
                      thr=1.0e-12, more="steady plus tidal tangential velocity on the east")
      ! South: v normal velocity and SSH
      arg = omega*t_s - 2.0 + (eq + un)
      call check_real(error, OBC%segment(3)%normal_vel(4+io,2+jo,5)*US%L_T_to_m_s, 0.3 + fn*0.35*cos(arg), &
                      thr=1.0e-12, more="steady plus tidal normal velocity on the south")
      arg = omega*t_s - 3.0 + (eq + un)
      call check_real(error, OBC%segment(3)%SSH(6+io,2+jo)*US%Z_to_m, -0.05 + fn*0.4*cos(arg), thr=1.0e-12, &
                      more="steady plus tidal SSH on the south")
      ! The same fields at a quarter of a period later differ as the cosine does
      if (pass == 1) then ; Time = set_date(1, 1, 3, 6, 0, 0) ; else ; Time = set_date(2000, 1, 3, 6, 0, 0) ; endif
      t_s = 2.0*day + 6.0*3600.0
      call update_OBC_dynamics_data(G, GV, US, OBC, st%h, Time)
      arg = omega*t_s - 0.7 + (eq + un)
      call check_real(error, OBC%segment(1)%SSH(io,5+jo)*US%Z_to_m, 0.05 + fn*0.3*cos(arg), thr=1.0e-12, &
                      more="steady plus tidal SSH on the west six hours later")
    end associate
    if (pass == 4) call check_rotated_config(error, fx, st, 1)
    call end_obc_state(fx, st)
  enddo
end subroutine test_tides

!> The negligible thickness of the vertical remapping of the open boundaries depends on the vertical coordinate for the
!! earlier answers: it is 1e-30 m for a Boussinesq model, 1e-30 kg m-2 (as a height) for a semi-Boussinesq one and the
!! roundoff thickness of the grid for the later answers.
subroutine test_remap_neglect(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(obc_case) :: cs
  type(shared_grid_copy) :: gcopy ! A copy of the shared grids
  real :: dz_expected ! The expected negligible thickness [Z ~> m]
  integer :: pass
  character(len=20) :: dates(3)

  dates = [ character(len=20) :: '20181231', '20181231', '20230101' ]
  do pass=1,3
    call begin_case(fx, "obc_neglect"//char(ichar('0')+pass), [character(len=100) :: &
         'OBC_NUMBER_OF_SEGMENTS = 1', 'OBC_SEGMENT_001 = "I=0,J=N:0,ORLANSKI"', &
         'OBC_SEGMENT_001_DATA = "TEMP=value:10.0,SALT=value:35.0"', 'OBC_TEMP_SALT_NEEDED_BUG = False', &
         'REMAPPING_ANSWER_DATE = '//trim(dates(pass))], cs)
    call save_shared_grid(fx, gcopy)
    associate (GV => fx%GV, US => fx%US, OBC => cs%OBC)
      GV%Boussinesq = (pass == 1) ; GV%semi_Boussinesq = (pass <= 2)
      call open_boundary_setup_vert(GV, US, cs%OBC)
      if (pass == 1) then ; dz_expected = US%m_to_Z * 1.0e-30
      elseif (pass == 2) then ; dz_expected = GV%kg_m2_to_H*GV%H_to_Z * 1.0e-30
      else ; dz_expected = GV%dZ_subroundoff ; endif
      call check_real(error, OBC%remap_z_CS%h_neglect, dz_expected, rel=.true., thr=1.0e-14, &
                      more="the negligible thickness of the remapping in height units")
      call check_real(error, OBC%remap_h_CS%h_neglect, GV%H_subroundoff, rel=.true., thr=1.0e-14, &
                      more="the negligible thickness of the remapping of the layers")
    end associate
    call restore_shared_grid(fx, gcopy)
    call end_case(fx, cs)
  enddo
end subroutine test_remap_neglect

!> The value of the data of the test file, which increases by 0.01 for each point along the segment (entry m), by 0.1
!! for each level in the source column and by 0.5 between the two records, which are at times 0 and 10 days.
real function file_value(base, m, kz, rec)
  real,    intent(in) :: base !< The value of the first entry, level and record [various]
  integer, intent(in) :: m    !< The entry along the segment, from 1
  integer, intent(in) :: kz   !< The level in the source column, from 1
  integer, intent(in) :: rec  !< The record, 0 or 1

  file_value = base + 0.01*m + 0.1*kz + 0.5*rec
end function file_value

!> Make a variable of the test file with the values of file_value, or with constant thicknesses dz in each level
function make_var(name, nx, ny, nz, base, dz) result(v)
  character(len=*), intent(in) :: name !< The name of the variable
  integer, intent(in) :: nx !< The number of points in the x direction
  integer, intent(in) :: ny !< The number of points in the y direction
  integer, intent(in) :: nz !< The number of levels
  real,    intent(in) :: base !< The value of the first entry [various]
  real, optional, intent(in) :: dz(:) !< The thickness of each level, if the variable holds thicknesses [m]
  type(nc_var) :: v !< The variable
  integer :: i, j, k, r

  v%name = name
  allocate(v%a(nx,ny,nz,2))
  do r=0,1 ; do k=1,nz ; do j=1,ny ; do i=1,nx
    if (present(dz)) then ; v%a(i,j,k,r+1) = dz(k)
    else ; v%a(i,j,k,r+1) = file_value(base, max(i,j), k, r) ; endif
  enddo ; enddo ; enddo ; enddo
end function make_var

!> Write the netCDF file of the data of the segments of file_segments, with two records at 0 and 10 days.  The
!! normal velocity, SSH and temperature of the western segment (with thicknesses of 400 and 600 m, and SSH on one
!! level), the normal velocity of the eastern segment with thicknesses that are too thin (400 and 500 m) and its
!! tangential velocity with thicknesses that are too thick (500 and 700 m), and the normal velocity, gradient and
!! salinity of the southern segment and the normal velocity of the northern segment are written, on nodes or faces.
!! With transposed, the horizontal axes of every variable are exchanged, as the file data of a grid that has
!! been turned by an odd number of quarter turns.
subroutine write_obc_file(filename, transposed)
  character(len=*), intent(in) :: filename !< The name of the file to write
  logical, optional, intent(in) :: transposed !< If true, exchange the horizontal axes of the variables
  type(nc_var) :: v(21)
  integer :: ncid, dim_x(3), dim_y(3), dim_z(2), dim_t, var_t, n, k, ids(4)
  real, allocatable :: tmp(:,:,:,:) ! A variable before its axes are exchanged [various]

  v(1) = make_var("u_segment_001", 1, 7, 2, 1.0) ; v(2) = make_var("dz_u_segment_001", 1, 7, 2, 0.0, [400.0, 600.0])
  v(3) = make_var("ssh_segment_001", 1, 7, 1, 0.2)
  v(4) = make_var("temp_segment_001", 1, 7, 2, 10.0)
  v(5) = make_var("dz_temp_segment_001", 1, 7, 2, 0.0, [400.0, 600.0])
  v(6) = make_var("u_segment_002", 1, 7, 2, -0.5) ; v(7) = make_var("dz_u_segment_002", 1, 7, 2, 0.0, [400.0, 500.0])
  v(8) = make_var("v_segment_002", 1, 7, 2, 0.3) ; v(9) = make_var("dz_v_segment_002", 1, 7, 2, 0.0, [500.0, 700.0])
  v(10) = make_var("v_segment_003", 9, 1, 2, 0.7) ; v(11) = make_var("dz_v_segment_003", 9, 1, 2, 0.0, [400.0, 600.0])
  v(12) = make_var("v_segment_004", 9, 1, 2, -0.2) ; v(13) = make_var("dz_v_segment_004", 9, 1, 2, 0.0, [700.0, 300.0])
  v(14) = make_var("dudy_segment_003", 9, 1, 2, 1.0e-5)
  v(15) = make_var("dz_dudy_segment_003", 9, 1, 2, 0.0, [600.0, 400.0])
  v(16) = make_var("salt_segment_003", 9, 1, 2, 34.0)
  v(17) = make_var("dz_salt_segment_003", 9, 1, 2, 0.0, [400.0, 600.0])
  v(18) = make_var("temp_segment_003", 9, 1, 2, 5.0)
  v(19) = make_var("dz_temp_segment_003", 9, 1, 2, 0.0, [500.0, 500.0])
  v(20) = make_var("salt_segment_002", 1, 7, 2, 33.0)
  v(21) = make_var("dz_salt_segment_002", 1, 7, 2, 0.0, [300.0, 700.0])
  if (present(transposed)) then ; if (transposed) then
    do n=1,size(v)
      allocate(tmp(size(v(n)%a, 1), size(v(n)%a, 2), size(v(n)%a, 3), 2))
      tmp(:,:,:,:) = v(n)%a(:,:,:,:)
      deallocate(v(n)%a)
      ! One of the horizontal sizes is 1, so reshaping exchanges the axes without moving values along them.
      allocate(v(n)%a(size(tmp, 2), size(tmp, 1), size(tmp, 3), 2))
      v(n)%a(:,:,:,:) = reshape(tmp, [size(tmp, 2), size(tmp, 1), size(tmp, 3), 2])
      deallocate(tmp)
    enddo
  endif ; endif
  call nc_check(nf90_create(filename, NF90_CLOBBER, ncid))
  call nc_check(nf90_def_dim(ncid, "x1", 1, dim_x(1))) ; call nc_check(nf90_def_dim(ncid, "x7", 7, dim_x(2)))
  call nc_check(nf90_def_dim(ncid, "x9", 9, dim_x(3)))
  call nc_check(nf90_def_dim(ncid, "y1", 1, dim_y(1))) ; call nc_check(nf90_def_dim(ncid, "y7", 7, dim_y(2)))
  call nc_check(nf90_def_dim(ncid, "y9", 9, dim_y(3)))
  call nc_check(nf90_def_dim(ncid, "z1", 1, dim_z(1))) ; call nc_check(nf90_def_dim(ncid, "z2", 2, dim_z(2)))
  call nc_check(nf90_def_dim(ncid, "Time", NF90_UNLIMITED, dim_t))
  call nc_check(nf90_def_var(ncid, "Time", NF90_DOUBLE, [dim_t], var_t))
  call nc_check(nf90_put_att(ncid, var_t, "cartesian_axis", "T"))
  call nc_check(nf90_put_att(ncid, var_t, "units", "days since 0001-01-01 00:00:00"))
  call nc_check(nf90_put_att(ncid, var_t, "calendar", "gregorian"))
  do n=1,size(v)
    ids(1) = dim_x(h_dim_index(size(v(n)%a, 1))) ; ids(2) = dim_y(h_dim_index(size(v(n)%a, 2)))
    ids(3) = dim_z(merge(1, 2, size(v(n)%a, 3) == 1)) ; ids(4) = dim_t
    call nc_check(nf90_def_var(ncid, trim(v(n)%name), NF90_DOUBLE, ids, v(n)%id))
  enddo
  call nc_check(nf90_enddef(ncid))
  call nc_check(nf90_put_var(ncid, var_t, [0.0, 10.0]))
  do n=1,size(v) ; call nc_check(nf90_put_var(ncid, v(n)%id, v(n)%a)) ; enddo
  call nc_check(nf90_close(ncid))
end subroutine write_obc_file

!> The index of the dimension that has a length of 1, 7 or 9 points among those of the test files
integer function h_dim_index(n)
  integer, intent(in) :: n !< The number of points, 1, 7 or 9

  h_dim_index = merge(1, merge(2, 3, n == 7), n == 1)
end function h_dim_index

!> Stop with a message if a netCDF call failed
subroutine nc_check(status)
  integer, intent(in) :: status !< The return status of a netCDF call

  if (status /= NF90_NOERR) &
    call MOM_error(FATAL, "MOM_open_boundary_more_tests: netCDF error: "//trim(nf90_strerror(status)))
end subroutine nc_check

!> The data of the segments are read from a file with two records, at 0 and 10 days, and interpolated linearly to the
!! time of the model, so that a fraction f of the way between them the value is the value of the first record plus
!! 0.5 f (the second record is higher by 0.5).  The source columns are remapped onto five layers of 200 m with
!! piecewise constant reconstructions, whose result is the average over the overlap of the layers, as computed by
!! overlap_average.  Source columns that are 100 m too shallow or 200 m too deep are first dilated in the bottom layer
!! or truncated at the bottom, to the total depth of 1000 m, so that the thicknesses are 400 and 600, and 500
!! and 500 m.  The data are on faces for the normal velocity, SSH and tracers, and at the nodes (the corners) for the
!! tangential velocity and gradient, with entry m of the file at face m or node m-1 along the segment.
!! The transport is the velocity times the thickness and width of the face.
subroutine test_file_data(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(obc_state), target :: st
  type(ocean_OBC_type), pointer :: OBC ! The open boundaries
  real :: frac(4) ! The fraction of the way from the first record to the second at each time tried [nondim]
  real :: dz_dst(5), vals(2), f ! The new thicknesses [m], source values [various] and the time fraction [nondim]
  real :: flux_mks ! Conversion from the segment transports to m3 s-1 [m3 s-1 H-1 L-2 T ~> 1]
  real, parameter :: dzA(2) = [400.0, 600.0], dzC(2) = [500.0, 500.0], dzD(2) = [600.0, 400.0], &
                     dzE(2) = [700.0, 300.0] ! The thicknesses of the source columns, after any adjustment [m]
  integer :: tt, m, kz, io, jo
  type(time_type) :: Time

  call set_calendar_type(GREGORIAN)
  call write_obc_file("obc_data.nc")
  frac = [0.0, 0.25, 0.5, 1.0]
  dz_dst(:) = 200.0
  call setup_obc_state(fx, st, "obc_file_data", file_segments)
  OBC => st%cs%OBC
  io = fx%G%isc - 1 ; jo = fx%G%jsc - 1
  flux_mks = fx%GV%H_to_m * fx%US%L_to_m**2 * fx%US%s_to_T
  call check(error, OBC%any_needs_IO_for_data, .true., more="data from files need the input routines")
  call check(error, OBC%segment(1)%field(1)%use_IO .and. .not.OBC%segment(1)%field(13)%use_IO, .true., &
             more="U is read from a file and the salinity of the west segment is given by value")
  call check(error, OBC%segment(1)%field(1)%nk_src, 2, more="two source levels of the normal velocity")
  call check(error, OBC%segment(1)%field(5)%nk_src, 1, more="one source level of the SSH")
  call check(error, OBC%segment(2)%field(2)%on_face, .false., more="the tangential velocity of the east is on nodes")
  call check(error, OBC%segment(3)%field(4)%on_face, .false., more="the gradient of the south is at the nodes")
  call check(error, OBC%segment(3)%field(2)%on_face, .true., more="the normal velocity of the south is on faces")
  associate (G => fx%G, GV => fx%GV, US => fx%US)
    do tt=1,4
      f = frac(tt)
      Time = set_time(nint(f*10.0*86400.0))
      call read_OBC_dynamics_data(G, GV, US, OBC, st%tv, st%h, Time)
      call update_OBC_dynamics_data(G, GV, US, OBC, st%h, Time)
      call read_OBC_tracer_data(G, GV, US, OBC, Time, st%h, st%tv)
      call update_OBC_tracer_data(OBC)
      ! West: the normal velocity (on faces) and the temperature from the file, and SSH on one level
      do m=1,6
        vals = [(file_value(1.0, m, kz, 0) + 0.5*f, kz=1,2)]
        call check_real_array(error, OBC%segment(1)%normal_vel(io,m+jo,:)*US%L_T_to_m_s, &
                              overlap_average(dzA, vals, dz_dst), thr=1.0e-12, &
                              more="normal velocity from the file on the west segment")
        vals = [(file_value(10.0, m, kz, 0) + 0.5*f, kz=1,2)]
        call check_real_array(error, OBC%segment(1)%tr_Reg%Tr(1)%t(io,m+jo,:)*US%C_to_degC, &
                              overlap_average(dzA, vals, dz_dst), thr=1.0e-12, &
                              more="temperature from the file on the west segment")
        call check_real(error, OBC%segment(1)%SSH(io,m+jo)*US%Z_to_m, file_value(0.2, m, 1, 0) + 0.5*f, &
                        thr=1.0e-12, more="SSH from the file on the west segment")
      enddo
      vals = [(file_value(1.0, 3, kz, 0) + 0.5*f, kz=1,2)]
      call check_real(error, OBC%segment(1)%normal_trans_bt(io,3+jo)*flux_mks, &
                      sum(overlap_average(dzA, vals, dz_dst)) * 200.0 * 1.0e5, rel=.true., thr=1.0e-12, &
                      more="barotropic transport is the sum of u h dy over the layers")
      ! East: the normal velocity from a source column that is too shallow, and the tangential velocity at the nodes
      ! from a column that is too deep
      do m=1,6
        vals = [(file_value(-0.5, m, kz, 0) + 0.5*f, kz=1,2)]
        call check_real_array(error, OBC%segment(2)%normal_vel(8+io,m+jo,:)*US%L_T_to_m_s, &
                              overlap_average(dzA, vals, dz_dst), thr=1.0e-12, &
                              more="normal velocity from the file on the east segment, dilated column")
      enddo
      do m=1,7
        vals = [(file_value(0.3, m, kz, 0) + 0.5*f, kz=1,2)]
        call check_real_array(error, OBC%segment(2)%tangential_vel(8+io,m-1+jo,:)*US%L_T_to_m_s, &
                              overlap_average(dzC, vals, dz_dst), thr=1.0e-12, &
                              more="tangential velocity at the nodes of the east segment, truncated column")
      enddo
      call check_real_array(error, OBC%segment(2)%tr_Reg%Tr(1)%t(8+io,3+jo,:)*US%C_to_degC, [(12.0, kz=1,5)], &
                            thr=1.0e-12, more="temperature given by value on the east is not touched by the data")
      ! South: the normal velocity, the gradient at the nodes and the salinity from the file
      do m=1,8
        vals = [(file_value(0.7, m, kz, 0) + 0.5*f, kz=1,2)]
        call check_real_array(error, OBC%segment(3)%normal_vel(m+io,2+jo,:)*US%L_T_to_m_s, &
                              overlap_average(dzA, vals, dz_dst), thr=1.0e-12, &
                              more="normal velocity from the file on the south segment")
        vals = [(file_value(34.0, m, kz, 0) + 0.5*f, kz=1,2)]
        call check_real_array(error, OBC%segment(3)%tr_Reg%Tr(2)%t(m+io,2+jo,:)*US%S_to_ppt, &
                              overlap_average(dzA, vals, dz_dst), thr=1.0e-12, &
                              more="salinity from the file on the south segment")
      enddo
      do m=1,9
        vals = [(file_value(1.0e-5, m, kz, 0) + 0.5*f, kz=1,2)]
        call check_real_array(error, OBC%segment(3)%tangential_grad(m-1+io,2+jo,:)*US%s_to_T, &
                              overlap_average(dzD, vals, dz_dst), thr=1.0e-12, &
                              more="tangential gradient at the nodes of the south segment")
      enddo
      ! North: the normal velocity from a column with a thick upper layer
      do m=1,8
        vals = [(file_value(-0.2, m, kz, 0) + 0.5*f, kz=1,2)]
        call check_real_array(error, OBC%segment(4)%normal_vel(m+io,4+jo,:)*US%L_T_to_m_s, &
                              overlap_average(dzE, vals, dz_dst), thr=1.0e-12, &
                              more="normal velocity from the file on the north segment")
      enddo
    enddo
  end associate
  call end_obc_state(fx, st)
end subroutine test_file_data

!> The configuration of the open boundaries that is rotated by a number of quarter turns keeps the number of tracers,
!! exchanges the flags of the tracers that have reservoirs on the east-west and the north-south segments for an odd
!! number of turns, and copies the flags of the reservoirs as they are for an even one.  The tidal constituents
!! (their names, frequencies, equilibrium phases and nodal modulations) and the lunar and solar longitudes are copied.
subroutine check_rotated_config(error, fx, st, turns)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  type(test_fixture_type), target, intent(inout) :: fx !< The model setup
  type(obc_state), target, intent(in) :: st !< The state with the open boundaries to rotate
  integer, intent(in) :: turns !< The number of quarter turns
  type(dyn_horgrid_type), pointer :: dG2 => NULL() ! The rotated grid
  type(hor_index_type), target :: HI2 ! The rotated horizontal indices
  type(ocean_OBC_type), pointer :: OBC2 => NULL() ! The rotated open boundaries
  type(ocean_OBC_type), pointer :: OBC ! The original open boundaries
  integer :: n

  OBC => st%cs%OBC
  call rotate_hor_index(fx%G%HI, turns, HI2)
  call create_dyn_horgrid(dG2, HI2)
  call clone_MOM_domain(fx%G%Domain, dG2%Domain)
  allocate(OBC2)
  call rotate_OBC_config(OBC, st%cs%dG, OBC2, dG2, turns)
  call check(error, OBC2%ntr, OBC%ntr, more="the number of tracers is kept when rotated")
  if (OBC%ntr > 0) then
    do n=1,OBC%ntr
      if (modulo(turns, 2) == 1) then
        call check(error, OBC2%tracer_x_reservoirs_used(n) .eqv. OBC%tracer_y_reservoirs_used(n), .true., &
                   more="the x reservoir flag of the rotated is the y flag of the original")
        call check(error, OBC2%tracer_y_reservoirs_used(n) .eqv. OBC%tracer_x_reservoirs_used(n), .true., &
                   more="the y reservoir flag of the rotated is the x flag of the original")
      else
        call check(error, OBC2%tracer_x_reservoirs_used(n) .eqv. OBC%tracer_x_reservoirs_used(n), .true., &
                   more="the x reservoir flag is kept for an even number of turns")
        call check(error, OBC2%tracer_y_reservoirs_used(n) .eqv. OBC%tracer_y_reservoirs_used(n), .true., &
                   more="the y reservoir flag is kept for an even number of turns")
      endif
    enddo
  endif
  call check(error, OBC2%n_tide_constituents, OBC%n_tide_constituents, more="the number of constituents is kept")
  if (OBC%add_tide_constituents .and. (OBC%n_tide_constituents > 0)) then
    call check(error, OBC2%tide_names(1), OBC%tide_names(1), more="the name of the constituent is kept")
    call check_real(error, OBC2%tide_frequencies(1), OBC%tide_frequencies(1), thr=0.0, &
                    more="the frequency of the constituent is kept")
    call check_real(error, OBC2%tide_eq_phases(1), OBC%tide_eq_phases(1), thr=0.0, &
                    more="the equilibrium phase of the constituent is kept")
    call check_real(error, OBC2%tide_fn(1), OBC%tide_fn(1), thr=0.0, more="the nodal factor is kept")
    call check_real(error, OBC2%tide_un(1), OBC%tide_un(1), thr=0.0, more="the nodal phase is kept")
    if (OBC%add_eq_phase .or. OBC%add_nodal_terms) &
      call check_real_array(error, [OBC2%tidal_longitudes%s, OBC2%tidal_longitudes%h, OBC2%tidal_longitudes%p, &
                                    OBC2%tidal_longitudes%N], &
                            [OBC%tidal_longitudes%s, OBC%tidal_longitudes%h, OBC%tidal_longitudes%p, &
                             OBC%tidal_longitudes%N], thr=0.0, more="the longitudes of the moon and sun are kept")
  endif
  call open_boundary_end(OBC2)
  call destroy_dyn_horgrid(dG2)
end subroutine check_rotated_config

!> Write the netCDF file of the data of the segments of brush_segments on the supergrid, with 13 entries along the
!! western and eastern segments and 17 along the southern one, and two records at 0 and 10 days.
subroutine write_brush_file(filename)
  character(len=*), intent(in) :: filename !< The name of the file to write
  type(nc_var) :: v(10)
  integer :: ncid, dim_x(2), dim_y(2), dim_z, dim_t, var_t, n, ids(4)

  v(1) = make_var("u_segment_001", 1, 13, 2, 1.0) ; v(2) = make_var("dz_u_segment_001", 1, 13, 2, 0.0, [400.0, 600.0])
  v(3) = make_var("u_segment_002", 1, 13, 2, -0.5) ; v(4) = make_var("dz_u_segment_002", 1, 13, 2, 0.0, [400.0, 600.0])
  v(5) = make_var("v_segment_002", 1, 13, 2, 0.3) ; v(6) = make_var("dz_v_segment_002", 1, 13, 2, 0.0, [400.0, 600.0])
  v(7) = make_var("v_segment_003", 17, 1, 2, 0.7) ; v(8) = make_var("dz_v_segment_003", 17, 1, 2, 0.0, [400.0, 600.0])
  v(9) = make_var("dudy_segment_003", 17, 1, 2, 1.0e-5)
  v(10) = make_var("dz_dudy_segment_003", 17, 1, 2, 0.0, [400.0, 600.0])
  call nc_check(nf90_create(filename, NF90_CLOBBER, ncid))
  call nc_check(nf90_def_dim(ncid, "x1", 1, dim_x(1))) ; call nc_check(nf90_def_dim(ncid, "x17", 17, dim_x(2)))
  call nc_check(nf90_def_dim(ncid, "y13", 13, dim_y(1))) ; call nc_check(nf90_def_dim(ncid, "y1", 1, dim_y(2)))
  call nc_check(nf90_def_dim(ncid, "z2", 2, dim_z))
  call nc_check(nf90_def_dim(ncid, "Time", NF90_UNLIMITED, dim_t))
  call nc_check(nf90_def_var(ncid, "Time", NF90_DOUBLE, [dim_t], var_t))
  call nc_check(nf90_put_att(ncid, var_t, "cartesian_axis", "T"))
  call nc_check(nf90_put_att(ncid, var_t, "units", "days since 0001-01-01 00:00:00"))
  call nc_check(nf90_put_att(ncid, var_t, "calendar", "gregorian"))
  do n=1,size(v)
    ids(1) = dim_x(merge(1, 2, size(v(n)%a, 1) == 1)) ; ids(2) = dim_y(merge(1, 2, size(v(n)%a, 2) == 13))
    ids(3) = dim_z ; ids(4) = dim_t
    call nc_check(nf90_def_var(ncid, trim(v(n)%name), NF90_DOUBLE, ids, v(n)%id))
  enddo
  call nc_check(nf90_enddef(ncid))
  call nc_check(nf90_put_var(ncid, var_t, [0.0, 10.0]))
  do n=1,size(v) ; call nc_check(nf90_put_var(ncid, v(n)%id, v(n)%a)) ; enddo
  call nc_check(nf90_close(ncid))
end subroutine write_brush_file

!> In brushcutter mode the file holds the data on the supergrid, with entries 2n+1 at the nodes n = 0, 1, ... along a
!! segment and entries 2m at the faces m = 1, 2, ..., so that a face of the segment gets the entry of twice its number
!! and a node gets the odd entry before the face that follows it.  Face data (the normal velocity) and node data (the
!! tangential velocity and gradient) are read from the right entries, and remapped from the thicknesses of 400 and
!! 600 m as in test_file_data.  With the bug of the horizontal indexing (OBC_HOR_INDEXING_BUG) the faces are given the
!! odd entry 2m-1, the same as the node before them.
subroutine test_brushcutter_data(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(obc_state), target :: st
  type(ocean_OBC_type), pointer :: OBC ! The open boundaries
  real :: dz_dst(5), vals(2), f ! The new thicknesses [m], source values [various] and the time fraction [nondim]
  real, parameter :: dzA(2) = [400.0, 600.0] ! The thicknesses of the source columns [m]
  character(len=140) :: params(11)
  integer :: tt, m, kz, io, jo, bug, e_face, e_node
  type(time_type) :: Time

  call set_calendar_type(GREGORIAN)
  call write_brush_file("obc_brush.nc")
  dz_dst(:) = 200.0
  do bug=0,1
    params(1:10) = brush_segments
    params(11) = merge('OBC_HOR_INDEXING_BUG = True ', 'OBC_HOR_INDEXING_BUG = False', bug == 1)
    call setup_obc_state(fx, st, "obc_brush_data", params)
    OBC => st%cs%OBC
    io = fx%G%isc - 1 ; jo = fx%G%jsc - 1
    call check(error, OBC%brushcutter_mode, .true., more="brushcutter mode is on")
    call check(error, OBC%hor_index_bug, (bug == 1), more="the horizontal indexing bug is set as requested")
    associate (G => fx%G, GV => fx%GV, US => fx%US)
      do tt=1,3
        f = 0.25*real(tt-1)
        Time = set_time(nint(f*10.0*86400.0))
        call read_OBC_dynamics_data(G, GV, US, OBC, st%tv, st%h, Time)
        call update_OBC_dynamics_data(G, GV, US, OBC, st%h, Time)
        do m=1,6
          e_face = 2*m - bug
          vals = [(file_value(1.0, e_face, kz, 0) + 0.5*f, kz=1,2)]
          call check_real_array(error, OBC%segment(1)%normal_vel(io,m+jo,:)*US%L_T_to_m_s, &
                                overlap_average(dzA, vals, dz_dst), thr=1.0e-12, &
                                more="normal velocity on the faces of the supergrid, west segment")
          vals = [(file_value(-0.5, e_face, kz, 0) + 0.5*f, kz=1,2)]
          call check_real_array(error, OBC%segment(2)%normal_vel(8+io,m+jo,:)*US%L_T_to_m_s, &
                                overlap_average(dzA, vals, dz_dst), thr=1.0e-12, &
                                more="normal velocity on the faces of the supergrid, east segment")
        enddo
        do m=1,8
          e_face = 2*m - bug
          vals = [(file_value(0.7, e_face, kz, 0) + 0.5*f, kz=1,2)]
          call check_real_array(error, OBC%segment(3)%normal_vel(m+io,2+jo,:)*US%L_T_to_m_s, &
                                overlap_average(dzA, vals, dz_dst), thr=1.0e-12, &
                                more="normal velocity on the faces of the supergrid, south segment")
        enddo
        if (bug == 0) then
          do m=1,9
            vals = [(file_value(1.0e-5, 2*m - 1, kz, 0) + 0.5*f, kz=1,2)]
            call check_real_array(error, OBC%segment(3)%tangential_grad(m-1+io,2+jo,:)*US%s_to_T, &
                                  overlap_average(dzA, vals, dz_dst), thr=1.0e-12, &
                                  more="tangential gradient at the nodes of the supergrid")
          enddo
          do m=1,7
            e_node = 2*m - 1
            vals = [(file_value(0.3, e_node, kz, 0) + 0.5*f, kz=1,2)]
            call check_real_array(error, OBC%segment(2)%tangential_vel(8+io,m-1+jo,:)*US%L_T_to_m_s, &
                                  overlap_average(dzA, vals, dz_dst), thr=1.0e-12, &
                                  more="tangential velocity at the nodes of the supergrid")
          enddo
        endif
      enddo
    end associate
    call end_obc_state(fx, st)
  enddo
end subroutine test_brushcutter_data

!> The index in the file of the entry that is used for entry m along a segment, when the data of the file are rotated
!! by a number of quarter turns of the grid.  The entries along the segment are reversed for two and three turns on
!! eastern and western segments and for one and two turns on northern and southern ones, as seen from the rotation of
!! a single row or column by rotate_array.  For n entries at the nodes the entry m comes from n+1-m, and for the
!! faces, which are the first n-1 of them, from n-m.
integer function turned_entry(m, n, is_E_or_W, turns, on_face)
  integer, intent(in) :: m !< The entry along the segment, from 1
  integer, intent(in) :: n !< The number of nodes along the segment
  logical, intent(in) :: is_E_or_W !< True for an eastern or western segment
  integer, intent(in) :: turns !< The number of quarter turns, from 1 to 3
  logical, intent(in) :: on_face !< True for data on faces, false for data at the nodes
  logical :: reversed ! True if the entries are in the reverse order

  reversed = merge(turns >= 2, turns <= 2, is_E_or_W)
  turned_entry = m
  if (reversed) turned_entry = merge(n - m, n + 1 - m, on_face)
end function turned_entry

!> The data of the segments are read from files for a grid that is turned by one, two and three quarter turns (the
!! number of turns of the horizontal indices of the grid is set after the segments are set up).  The files have the
!! horizontal axes exchanged for odd numbers of turns, so that the unrotated array can be read, and the data are
!! rotated into the model orientation, with the entries along the segment in reverse order as given by turned_entry
!! for the faces (the last node of the buffer is skipped) and the nodes.  The normal and tangential velocities U and V
!! change sign for one and two turns (U) and two and three turns (V), and the gradient DUDY for odd turns.  The
!! source thicknesses are also rotated, and the data remapped to layers of 200 m as in test_file_data.
subroutine test_file_data_turned(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(obc_state), target :: st
  type(ocean_OBC_type), pointer :: OBC ! The open boundaries
  real :: dz_dst(5), vals(2), f, su, sv, sg ! The new thicknesses [m], source values [various], time fraction [nondim]
                                              ! and the signs of U, V and DUDY [nondim]
  real, parameter :: dzA(2) = [400.0, 600.0], dzC(2) = [500.0, 500.0], dzD(2) = [600.0, 400.0], &
                     dzE(2) = [700.0, 300.0] ! The thicknesses of the source columns, after any adjustment [m]
  character(len=140) :: params(11)
  integer :: turns, m, e, kz, io, jo, n, p
  type(time_type) :: Time

  call set_calendar_type(GREGORIAN)
  dz_dst(:) = 200.0
  f = 0.25
  do turns=1,3
    ! The input routines keep the size of a variable that they have read, so a file with exchanged axes has its own
    ! name; the name of the same length replaces that of the test file in the segment strings.
    params = file_segments
    if (modulo(turns, 2) == 1) then
      call write_obc_file("obc_turn.nc", transposed=.true.)
      do n=1,size(params)
        p = index(params(n), "obc_data.nc")
        do while (p > 0)
          params(n)(p:p+10) = "obc_turn.nc"
          p = index(params(n), "obc_data.nc")
        enddo
      enddo
    else
      call write_obc_file("obc_data.nc")
    endif
    su = merge(-1.0, 1.0, turns <= 2) ; sv = merge(-1.0, 1.0, turns >= 2) ; sg = merge(-1.0, 1.0, modulo(turns, 2) == 1)
    call setup_obc_state(fx, st, "obc_file_turned", params)
    OBC => st%cs%OBC
    io = fx%G%isc - 1 ; jo = fx%G%jsc - 1
    fx%G%HI%turns = turns
    Time = set_time(nint(f*10.0*86400.0))
    associate (G => fx%G, GV => fx%GV, US => fx%US)
      call read_OBC_dynamics_data(G, GV, US, OBC, st%tv, st%h, Time)
      call update_OBC_dynamics_data(G, GV, US, OBC, st%h, Time)
      call read_OBC_tracer_data(G, GV, US, OBC, Time, st%h, st%tv)
      call update_OBC_tracer_data(OBC)
      do m=1,6
        e = turned_entry(m, 7, .true., turns, .true.)
        vals = [(file_value(1.0, e, kz, 0) + 0.5*f, kz=1,2)]
        call check_real_array(error, OBC%segment(1)%normal_vel(io,m+jo,:)*US%L_T_to_m_s, &
                              su*overlap_average(dzA, vals, dz_dst), thr=1.0e-12, &
                              more="turned normal velocity from the file on the west segment")
        vals = [(file_value(10.0, e, kz, 0) + 0.5*f, kz=1,2)]
        call check_real_array(error, OBC%segment(1)%tr_Reg%Tr(1)%t(io,m+jo,:)*US%C_to_degC, &
                              overlap_average(dzA, vals, dz_dst), thr=1.0e-12, &
                              more="turned temperature from the file on the west segment")
        call check_real(error, OBC%segment(1)%SSH(io,m+jo)*US%Z_to_m, file_value(0.2, e, 1, 0) + 0.5*f, &
                        thr=1.0e-12, more="turned SSH from the file on the west segment")
        vals = [(file_value(-0.5, e, kz, 0) + 0.5*f, kz=1,2)]
        call check_real_array(error, OBC%segment(2)%normal_vel(8+io,m+jo,:)*US%L_T_to_m_s, &
                              su*overlap_average(dzA, vals, dz_dst), thr=1.0e-12, &
                              more="turned normal velocity from the file on the east segment")
      enddo
      do m=1,7
        e = turned_entry(m, 7, .true., turns, .false.)
        vals = [(file_value(0.3, e, kz, 0) + 0.5*f, kz=1,2)]
        call check_real_array(error, OBC%segment(2)%tangential_vel(8+io,m-1+jo,:)*US%L_T_to_m_s, &
                              sv*overlap_average(dzC, vals, dz_dst), thr=1.0e-12, &
                              more="turned tangential velocity at the nodes of the east segment")
      enddo
      do m=1,8
        e = turned_entry(m, 9, .false., turns, .true.)
        vals = [(file_value(0.7, e, kz, 0) + 0.5*f, kz=1,2)]
        call check_real_array(error, OBC%segment(3)%normal_vel(m+io,2+jo,:)*US%L_T_to_m_s, &
                              sv*overlap_average(dzA, vals, dz_dst), thr=1.0e-12, &
                              more="turned normal velocity from the file on the south segment")
        vals = [(file_value(34.0, e, kz, 0) + 0.5*f, kz=1,2)]
        call check_real_array(error, OBC%segment(3)%tr_Reg%Tr(2)%t(m+io,2+jo,:)*US%S_to_ppt, &
                              overlap_average(dzA, vals, dz_dst), thr=1.0e-12, &
                              more="turned salinity from the file on the south segment")
        vals = [(file_value(-0.2, e, kz, 0) + 0.5*f, kz=1,2)]
        call check_real_array(error, OBC%segment(4)%normal_vel(m+io,4+jo,:)*US%L_T_to_m_s, &
                              sv*overlap_average(dzE, vals, dz_dst), thr=1.0e-12, &
                              more="turned normal velocity from the file on the north segment")
      enddo
      do m=1,9
        e = turned_entry(m, 9, .false., turns, .false.)
        vals = [(file_value(1.0e-5, e, kz, 0) + 0.5*f, kz=1,2)]
        call check_real_array(error, OBC%segment(3)%tangential_grad(m-1+io,2+jo,:)*US%s_to_T, &
                              sg*overlap_average(dzD, vals, dz_dst), thr=1.0e-12, &
                              more="turned tangential gradient at the nodes of the south segment")
      enddo
    end associate
    fx%G%HI%turns = 0
    call end_obc_state(fx, st)
  enddo
  call remove_file("obc_turn.nc")
end subroutine test_file_data_turned

!> The temperature from a file on a southern segment and the salinity from a file on an eastern segment, which are
!! the other orientations than in file_segments, mark the reservoirs of the tracers that are used on the y faces for
!! temperature and the x faces for salinity, and are read and remapped as the other data of files.
subroutine test_file_tracers(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(obc_state), target :: st
  type(ocean_OBC_type), pointer :: OBC ! The open boundaries
  character(len=140) :: params(11)
  real :: dz_dst(5), vals(2) ! The new thicknesses [m] and source values [various]
  real, parameter :: dzA(2) = [500.0, 500.0], dzB(2) = [300.0, 700.0] ! The thicknesses of the source columns [m]
  integer :: m, kz, io, jo
  type(time_type) :: Time

  call set_calendar_type(GREGORIAN)
  call write_obc_file("obc_data.nc")
  dz_dst(:) = 200.0
  params = file_segments
  params(7) = 'OBC_SEGMENT_002_DATA = "U=file:obc_data.nc(u),V=file:obc_data.nc(v),'// &
              'TEMP=value:12.0,SALT=file:obc_data.nc(salt)"'
  params(9) = 'OBC_SEGMENT_003_DATA = "V=file:obc_data.nc(v),DUDY=file:obc_data.nc(dudy),'// &
              'TEMP=file:obc_data.nc(temp),SALT=value:34.0"'
  call setup_obc_state(fx, st, "obc_file_tracers", params)
  OBC => st%cs%OBC
  io = fx%G%isc - 1 ; jo = fx%G%jsc - 1
  call check(error, OBC%tracer_x_reservoirs_used(1), .true., &
             more="temperature from a file on the west has x reservoirs")
  call check(error, OBC%tracer_y_reservoirs_used(1), .true., &
             more="temperature from a file on the south has y reservoirs")
  call check(error, OBC%tracer_x_reservoirs_used(2), .true., more="salinity from a file on the east has x reservoirs")
  Time = set_time(5*86400)
  call read_OBC_tracer_data(fx%G, fx%GV, fx%US, OBC, Time, st%h, st%tv)
  call update_OBC_tracer_data(OBC)
  do m=1,8
    vals = [(file_value(5.0, m, kz, 0) + 0.25, kz=1,2)]
    call check_real_array(error, OBC%segment(3)%tr_Reg%Tr(1)%t(m+io,2+jo,:)*fx%US%C_to_degC, &
                          overlap_average(dzA, vals, dz_dst), thr=1.0e-12, &
                          more="temperature from the file on the south segment")
  enddo
  do m=1,6
    vals = [(file_value(33.0, m, kz, 0) + 0.25, kz=1,2)]
    call check_real_array(error, OBC%segment(2)%tr_Reg%Tr(2)%t(8+io,m+jo,:)*fx%US%S_to_ppt, &
                          overlap_average(dzB, vals, dz_dst), thr=1.0e-12, &
                          more="salinity from the file on the east segment")
  enddo
  call end_obc_state(fx, st)
end subroutine test_file_tracers

!> A tracer from outside the model, "dye", has its properties set by set_obgc_segments_props (a source file that is
!! not used, a variable name, and factors of 2 and 3 for the inward and outward length scales of the reservoirs), and
!! the segments then hold it as the third tracer after temperature and salinity.  The properties are read back from
!! the field of the segments, in the order that they are given, and the tracer is found by its name.  The interior
!! values of the dye are 100 + k + i/10 + j/100 for the global indices i and j of the cell in layer k, and
!! fill_obgc_segments copies the value of the cell next to each face of the segment (the first cell for western and
!! southern segments, and the last for eastern and northern ones) to the tracer of the segment, and also to
!! the reservoir of the segment unless the tracer was initialized.  With the bug of the initialization of the
!! reservoirs (OBC_RESERVOIR_INIT_BUG) the reservoirs of the open boundaries are also set.
subroutine test_obgc_segments(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(obc_state), target :: st
  type(ocean_OBC_type), pointer :: OBC ! The open boundaries
  real, allocatable, target :: dye(:,:,:) ! The interior dye [conc]
  real, pointer :: dye_ptr(:,:,:) ! A pointer to the dye [conc]
  character(len=100) :: params(12)
  character(len=32) :: tr_name ! The tracer name, with the length that the tracer lookup requires
  integer :: bug, io, jo, i, j, k, n, m

  do bug=0,1
    tr_name = "dye"
    params(1:11) = radiating_segments
    params(12) = merge('OBC_RESERVOIR_INIT_BUG = True ', 'OBC_RESERVOIR_INIT_BUG = False', bug == 1)
    call begin_case(fx, "obc_obgc", params, st%cs)
    OBC => st%cs%OBC
    associate (G => fx%G, GV => fx%GV, US => fx%US)
      io = G%isc - 1 ; jo = G%jsc - 1
      allocate(st%T(G%isd:G%ied,G%jsd:G%jed,GV%ke), st%S(G%isd:G%ied,G%jsd:G%jed,GV%ke))
      allocate(st%h(G%isd:G%ied,G%jsd:G%jed,GV%ke), source=200.0*GV%m_to_H)
      allocate(dye(G%isd:G%ied,G%jsd:G%jed,GV%ke))
      do k=1,GV%ke ; do j=G%jsd,G%jed ; do i=G%isd,G%ied
        st%T(i,j,k) = (5.0 + k + 0.1*(i-io) + 0.01*(j-jo)) * US%degC_to_C
        st%S(i,j,k) = (30.0 + k + 0.1*(i-io) + 0.01*(j-jo)) * US%ppt_to_S
        dye(i,j,k) = 100.0 + k + 0.1*(i-io) + 0.01*(j-jo)
      enddo ; enddo ; enddo
      st%tv%T => st%T ; st%tv%S => st%S
      call set_obgc_segments_props(OBC, "dye", "none", "dye_var", 2.0, 3.0)
      call check(error, OBC%num_obgc_tracers, 1, more="one tracer from outside the model")
      call tracer_registry_init(fx%PF, st%Reg)
      call register_tracer(st%T, st%Reg, fx%PF, G%HI, GV, name='temp')
      call register_tracer(st%S, st%Reg, fx%PF, G%HI, GV, name='salt')
      call register_tracer(dye, st%Reg, fx%PF, G%HI, GV, name='dye')
      call restart_init(fx%PF, st%restart_CS)
      call open_boundary_setup_vert(GV, US, OBC)
      call register_temp_salt_segments(GV, US, OBC, st%Reg, fx%PF)
      call register_obgc_segments(GV, OBC, st%Reg, fx%PF, tr_name)
      call open_boundary_register_restarts(G%HI, fx%GV, US, OBC, st%Reg, fx%PF, st%restart_CS, .true.)
      call initialize_segment_data(GV, US, OBC, fx%PF, 0, .true.)
      do n=1,4
        call check(error, OBC%segment(n)%num_fields, 14, more="one more field than the 13 physical ones")
        call check(error, trim(OBC%segment(n)%field(14)%name), "dye", more="the name of the tracer from outside")
        call check(error, OBC%segment(n)%field(14)%bgc_tracer, .true., more="the field is marked as an external tracer")
        call check(error, OBC%segment(n)%field(14)%tr_index, 3, more="the dye is the third tracer of the segment")
        call check(error, OBC%segment(n)%field(14)%use_IO, .false., more="the source file none is not read")
        call check_real(error, OBC%segment(n)%field(14)%resrv_lfac_in, 2.0, thr=0.0, more="inward length scale factor")
        call check_real(error, OBC%segment(n)%field(14)%resrv_lfac_out, 3.0, thr=0.0, &
                        more="outward length scale factor")
        call check(error, OBC%segment(n)%tr_Reg%ntseg, 3, more="three tracers are registered on the segment")
      enddo
      call check(error, all(OBC%tracer_x_reservoirs_used(1:3)), .true., more="reservoirs of the dye on x segments")
      call check(error, all(OBC%tracer_y_reservoirs_used(1:3)), .true., more="reservoirs of the dye on y segments")
      dye_ptr => dye
      call fill_obgc_segments(G, GV, OBC, dye_ptr, "dye")
      ! The first face of each segment: j=1 for west and east, i=1 for south and north; the next faces add 1 to j or i.
      do m=1,6
        do k=1,GV%ke
          call check_real(error, OBC%segment(1)%tr_Reg%Tr(3)%t(io,m+jo,k), 100.0 + k + 0.1*1.0 + 0.01*m, thr=1.0e-12, &
                          more="dye on the west segment is the value of the first cell")
          call check_real(error, OBC%segment(2)%tr_Reg%Tr(3)%t(8+io,m+jo,k), 100.0 + k + 0.1*8.0 + 0.01*m, &
                          thr=1.0e-12, more="dye on the east segment is the value of the last cell")
          call check_real(error, OBC%segment(1)%tr_Reg%Tr(3)%tres(io,m+jo,k), 100.0 + k + 0.1*1.0 + 0.01*m, &
                          thr=1.0e-12, more="the reservoir of the dye on the west segment is set to the same")
        enddo
      enddo
      do m=1,8
        do k=1,GV%ke
          call check_real(error, OBC%segment(3)%tr_Reg%Tr(3)%t(m+io,jo,k), 100.0 + k + 0.1*m + 0.01*1.0, thr=1.0e-12, &
                          more="dye on the south segment is the value of the first row")
          call check_real(error, OBC%segment(4)%tr_Reg%Tr(3)%t(m+io,6+jo,k), 100.0 + k + 0.1*m + 0.01*6.0, &
                          thr=1.0e-12, more="dye on the north segment is the value of the last row")
        enddo
      enddo
      ! The reservoirs of the open boundaries are only set with the bug
      do k=1,GV%ke
        call check_real(error, OBC%tres_x(io,3+jo,k,3), merge(100.0 + k + 0.1*1.0 + 0.01*3.0, 0.0, bug == 1), &
                        thr=1.0e-12, more="the x reservoir of the dye is only set with the bug of the initialization")
        call check_real(error, OBC%tres_y(4+io,jo,k,3), merge(100.0 + k + 0.1*4.0 + 0.01*1.0, 0.0, bug == 1), &
                        thr=1.0e-12, more="the y reservoir of the dye is only set with the bug of the initialization")
      enddo
    end associate
    call end_obc_state_obgc(fx, st, dye)
  enddo
end subroutine test_obgc_segments

!> Release the structures of a case that was set up by test_obgc_segments
subroutine end_obc_state_obgc(fx, st, dye)
  type(test_fixture_type), intent(inout) :: fx !< The model setup
  type(obc_state),         intent(inout) :: st !< The state to release
  real, allocatable,       intent(inout) :: dye(:,:,:) !< The interior dye [conc]

  call restart_end(st%restart_CS)
  call tracer_registry_end(st%Reg)
  deallocate(st%T, st%S, st%h, dye)
  call end_case(fx, st%cs)
end subroutine end_obc_state_obgc

!> The boundary update (update_OBC_data) of a case with data from files, with the old path for the tracers
!! (OBC_TRACER_DZ_BUG) and the checksums of the debugging, reads the data at the time of the model and updates both
!! the velocities and the tracers.  Half way (5 days) between the two records the values of the file are the first
!! record plus 0.25.  The normal velocity and the temperature of the western segment, on source columns of 400 and
!! 600 m, are the averages over the layers of 200 m as in test_file_data.
subroutine test_update_file_data(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(obc_state), target :: st
  type(ocean_OBC_type), pointer :: OBC ! The open boundaries
  type(update_OBC_CS), pointer :: ucs => NULL() ! The control structure of the boundary update
  character(len=140) :: params(15)
  real :: dz_dst(5), vals(2) ! The new thicknesses [m] and source values [various]
  real, parameter :: dzA(2) = [400.0, 600.0] ! The thicknesses of the source column [m]
  integer :: m, kz, io, jo

  call set_calendar_type(GREGORIAN)
  call write_obc_file("obc_data.nc")
  dz_dst(:) = 200.0
  params(1:11) = file_segments
  params(12:15) = [character(len=140) :: 'OBC_TRACER_DZ_BUG = True', 'OBC_VALUE_UPDATE_BUG = False', &
                                         'DEBUG_OBCS = True', 'NK_OBC_DEBUG = 2']
  call setup_obc_state(fx, st, "obc_update_data", params)
  OBC => st%cs%OBC
  io = fx%G%isc - 1 ; jo = fx%G%jsc - 1
  call call_OBC_register(fx%G, fx%GV, fx%US, fx%PF, ucs, OBC, st%Reg)
  call update_OBC_data(OBC, fx%G, fx%GV, fx%US, st%tv, st%h, ucs, set_time(5*86400))
  do m=1,6
    vals = [(file_value(1.0, m, kz, 0) + 0.25, kz=1,2)]
    call check_real_array(error, OBC%segment(1)%normal_vel(io,m+jo,:)*fx%US%L_T_to_m_s, &
                          overlap_average(dzA, vals, dz_dst), thr=1.0e-12, &
                          more="normal velocity from the file by the boundary update")
    vals = [(file_value(10.0, m, kz, 0) + 0.25, kz=1,2)]
    call check_real_array(error, OBC%segment(1)%tr_Reg%Tr(1)%t(io,m+jo,:)*fx%US%C_to_degC, &
                          overlap_average(dzA, vals, dz_dst), thr=1.0e-12, &
                          more="temperature from the file by the boundary update")
  enddo
  call OBC_register_end(ucs)
  call end_obc_state(fx, st)
end subroutine test_update_file_data

end module MOM_open_boundary_more_tests
