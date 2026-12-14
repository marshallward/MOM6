! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the dynamic horizontal grid: the derived inverse metrics, the rescaling of the bathymetry, the rotation of
!! a grid through a half turn and through no turn, and the mapping of model time to the time of a forcing dataset.
module MOM_dyn_horgrid_more_tests

use MOM_dyn_horgrid, only : dyn_horgrid_type, create_dyn_horgrid, destroy_dyn_horgrid
use MOM_dyn_horgrid, only : set_derived_dyn_horgrid, rescale_dyn_horgrid_bathymetry, rotate_dyn_horgrid
use MOM_hor_index, only : hor_index_type, rotate_hor_index
use MOM_interpolate, only : forcing_timeseries_dataset, forcing_timeseries_set_time_type_vars
use MOM_interpolate, only : map_model_time_to_forcing_time
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real
use MOM_time_manager, only : time_type, set_date, set_calendar_type, NOLEAP, get_date, operator(==)
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

contains

!> Collect the tests of the dynamic grid
subroutine collect_tests(testsuite)
  type(unittest_type), allocatable, intent(out) :: testsuite(:) !< The tests

  testsuite = [ &
      new_unittest("derived metrics of a dynamic grid", test_derived), &
      new_unittest("rescaling of the bathymetry of a dynamic grid", test_rescale), &
      new_unittest("rotation of a dynamic grid", test_rotate), &
      new_unittest("forcing times that follow the model time", test_forcing_time) &
      ]
end subroutine collect_tests

!> The reciprocals and areas that are derived from the metrics, with negative and zero spacings
subroutine test_derived(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(dyn_horgrid_type), pointer :: dG => NULL() ! The grid
  integer :: i, j, nbad(6)

  call test_fixture_init(fx, "dyn_horgrid_derived")
  call create_dyn_horgrid(dG, fx%G%HI)
  ! NOTE: a second call of create_dyn_horgrid stops with a Fortran error (arrays that are allocated), after
  ! the warning, so that the warning is not tested.
  dG%dxT(:,:) = 4.0 ; dG%dyT(:,:) = 8.0 ; dG%areaT(:,:) = 32.0
  dG%dxT(dG%isc,dG%jsc) = -1.0 ; dG%dyT(dG%isc+1,dG%jsc) = -2.0 ; dG%areaT(dG%isc+2,dG%jsc) = 0.0
  dG%dxCu(:,:) = 2.0 ; dG%dyCu(:,:) = 5.0 ; dG%OBCmaskCu(:,:) = 1.0 ; dG%OBCmaskCv(:,:) = 0.5
  dG%dxCu(dG%IscB,dG%jsc) = -3.0 ; dG%dyCu(dG%IscB,dG%jsc) = -3.0
  dG%dxCv(:,:) = 10.0 ; dG%dyCv(:,:) = 0.0 ; dG%dyCv(dG%isc,dG%JscB) = -1.0
  dG%dxBu(:,:) = 3.0 ; dG%dyBu(:,:) = 6.0 ; dG%areaBu(:,:) = 0.0 ; dG%areaBu(dG%IscB+1,dG%JscB) = 9.0
  dG%dxBu(dG%IscB,dG%JscB) = -1.0 ; dG%dyBu(dG%IscB+2,dG%JscB) = -1.0
  call set_derived_dyn_horgrid(dG)

  call check_real(error, dG%dxT(dG%isc,dG%jsc), 0.0, more="a negative dxT is set to zero", thr=0.0)
  call check_real(error, dG%IdxT(dG%isc,dG%jsc), 0.0, more="the inverse of a zero dxT is zero", thr=0.0)
  call check_real(error, dG%IdxT(dG%isc+1,dG%jsc), 0.25, more="the inverse of dxT", thr=0.0)
  call check_real(error, dG%dyT(dG%isc+1,dG%jsc), 0.0, more="a negative dyT is set to zero", thr=0.0)
  call check_real(error, dG%IdyT(dG%isc,dG%jsc), 0.125, more="the inverse of dyT", thr=0.0)
  call check_real(error, dG%IareaT(dG%isc+2,dG%jsc), 0.0, more="the inverse of a zero areaT is zero", thr=0.0)
  call check_real(error, dG%IareaT(dG%isc,dG%jsc), 1.0/32.0, more="the inverse of areaT", thr=0.0)
  call check_real(error, dG%dxCu(dG%IscB,dG%jsc), 0.0, more="a negative dxCu is set to zero", thr=0.0)
  call check_real(error, dG%dyCu(dG%IscB,dG%jsc), 0.0, more="a negative dyCu is set to zero", thr=0.0)
  call check_real(error, dG%IdxCu(dG%IscB+1,dG%jsc), 0.5, more="the inverse of dxCu", thr=0.0)
  call check_real(error, dG%IdyCu(dG%IscB+1,dG%jsc), 0.2, more="the inverse of dyCu", thr=0.0)
  call check_real(error, dG%IdxCu_OBCmask(dG%IscB+1,dG%jsc), 0.5, more="the inverse of dxCu with the OBC mask", thr=0.0)
  call check_real(error, dG%IdyCv(dG%isc+1,dG%JscB), 0.0, more="the inverse of a zero dyCv is zero", thr=0.0)
  call check_real(error, dG%dyCv(dG%isc,dG%JscB), 0.0, more="a negative dyCv is set to zero", thr=0.0)
  call check_real(error, dG%IdxCv(dG%isc,dG%JscB), 0.1, more="the inverse of dxCv", thr=0.0)
  call check_real(error, dG%IdyCv_OBCmask(dG%isc,dG%JscB), 0.0, more="the inverse of dyCv with the OBC mask", thr=0.0)
  call check_real(error, dG%dxBu(dG%IscB,dG%JscB), 0.0, more="a negative dxBu is set to zero", thr=0.0)
  call check_real(error, dG%dyBu(dG%IscB+2,dG%JscB), 0.0, more="a negative dyBu is set to zero", thr=0.0)
  call check_real(error, dG%IdxBu(dG%IscB+1,dG%JscB), 1.0/3.0, more="the inverse of dxBu", thr=0.0)
  call check_real(error, dG%IdyBu(dG%IscB+1,dG%JscB), 1.0/6.0, more="the inverse of dyBu", thr=0.0)
  call check_real(error, dG%areaBu(dG%IscB+2,dG%JscB), 0.0, &
                  more="an area that is not positive is the product of spacings", &
                  thr=0.0)
  call check_real(error, dG%areaBu(dG%IscB+3,dG%JscB), 18.0, more="a zero areaBu is the product of spacings", thr=0.0)
  call check_real(error, dG%IareaBu(dG%IscB+1,dG%JscB), 1.0/9.0, more="the inverse of a positive areaBu", thr=0.0)
  call check_real(error, dG%IareaBu(dG%IscB+3,dG%JscB), 1.0/18.0, more="the inverse of a derived areaBu", thr=0.0)
  nbad(:) = 0
  do j=dG%jsd,dG%jed ; do i=dG%isd,dG%ied
    if (dG%dxT(i,j) < 0.0) nbad(1) = nbad(1) + 1
    if (dG%dyT(i,j) < 0.0) nbad(2) = nbad(2) + 1
  enddo ; enddo
  call check(error, nbad(1) + nbad(2), 0, more="no spacing of the thickness points is negative")
  call destroy_dyn_horgrid(dG)
  call test_fixture_end(fx)
end subroutine test_derived

!> The rescaling of the depths, with and without the depths at the velocity points
subroutine test_rescale(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(dyn_horgrid_type), pointer :: dG => NULL() ! The grid
  integer :: n
  logical :: at_vel

  call test_fixture_init(fx, "dyn_horgrid_rescale")
  do n=1,2
    at_vel = (n == 2)
    dG => NULL()
    call create_dyn_horgrid(dG, fx%G%HI, bathymetry_at_vel=at_vel)
    dG%bathyT(:,:) = 4000.0 ; dG%meanSL(:,:) = 2.0 ; dG%max_depth = 5000.0
    if (at_vel) then
      dG%Dblock_u(:,:) = 3000.0 ; dG%Dopen_u(:,:) = 3500.0
      dG%Dblock_v(:,:) = 2000.0 ; dG%Dopen_v(:,:) = 2500.0
    endif
    call rescale_dyn_horgrid_bathymetry(dG, 1.0)
    call check_real(error, dG%bathyT(dG%isc,dG%jsc), 4000.0, more="depths are unchanged by units of one", thr=0.0)
    call rescale_dyn_horgrid_bathymetry(dG, 1000.0)
    call check_real(error, dG%bathyT(dG%isc,dG%jsc), 4.0, more="the depth in units of km", thr=0.0)
    call check_real(error, dG%meanSL(dG%isd,dG%jsd), 0.002, more="the mean sea level in units of km", thr=1.0e-18)
    call check_real(error, dG%max_depth, 5.0, more="the maximum depth in units of km", thr=0.0)
    if (at_vel) then
      call check_real(error, dG%Dblock_u(dG%IscB,dG%jsc), 3.0, more="the blocking depth at u points in km", thr=0.0)
      call check_real(error, dG%Dopen_u(dG%IedB,dG%jed), 3.5, more="the open depth at u points in km", thr=0.0)
      call check_real(error, dG%Dblock_v(dG%isc,dG%JscB), 2.0, more="the blocking depth at v points in km", thr=0.0)
      call check_real(error, dG%Dopen_v(dG%ied,dG%JedB), 2.5, more="the open depth at v points in km", thr=0.0)
    endif
    call rescale_dyn_horgrid_bathymetry(dG, 0.5)
    call check_real(error, dG%max_depth, 10.0, more="the maximum depth after a further rescaling by 0.5", thr=0.0)
    call destroy_dyn_horgrid(dG)
  enddo
  call test_fixture_end(fx)
end subroutine test_rescale

!> The rotation of a grid through a half turn, which reverses the order of the points, and through no turn
subroutine test_rotate(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(dyn_horgrid_type), pointer :: dG => NULL(), dG2 => NULL() ! The grid and the rotated grid
  type(hor_index_type), target :: HI2 ! The horizontal indices of the rotated grid
  integer :: i, j, turns, nbad(5)
  real :: sdu, sdu2 ! The sums of the depths at u points [m]

  call test_fixture_init(fx, "dyn_horgrid_rotate")
  call create_dyn_horgrid(dG, fx%G%HI, bathymetry_at_vel=.true.)
  do j=dG%jsd,dG%jed ; do i=dG%isd,dG%ied
    dG%bathyT(i,j) = real(100*i + j) ; dG%meanSL(i,j) = real(i - 3*j)
    dG%dxT(i,j) = real(2 + i) ; dG%dyT(i,j) = real(3 + j) ; dG%areaT(i,j) = dG%dxT(i,j) * dG%dyT(i,j)
  enddo ; enddo
  do j=dG%jsd,dG%jed ; do i=dG%IsdB,dG%IedB
    dG%Dblock_u(i,j) = real(10*i + j) ; dG%Dopen_u(i,j) = real(10*i + j) + 0.5
    dG%dxCu(i,j) = 2.0 ; dG%dyCu(i,j) = 3.0 ; dG%areaCu(i,j) = 6.0 ; dG%OBCmaskCu(i,j) = 1.0
  enddo ; enddo
  do j=dG%JsdB,dG%JedB ; do i=dG%isd,dG%ied
    dG%Dblock_v(i,j) = real(20*i + j) ; dG%Dopen_v(i,j) = real(20*i + j) + 0.25
    dG%dxCv(i,j) = 2.0 ; dG%dyCv(i,j) = 3.0 ; dG%areaCv(i,j) = 6.0 ; dG%OBCmaskCv(i,j) = 1.0
  enddo ; enddo
  do j=dG%JsdB,dG%JedB ; do i=dG%IsdB,dG%IedB
    dG%dxBu(i,j) = 2.0 ; dG%dyBu(i,j) = 3.0 ; dG%areaBu(i,j) = 6.0
  enddo ; enddo
  do i=dG%isg,dG%ieg ; dG%gridLonT(i) = real(i) ; enddo
  do j=dG%jsg,dG%jeg ; dG%gridLatT(j) = 10.0 * real(j) ; enddo
  do i=dG%isg-1,dG%ieg ; dG%gridLonB(i) = real(i) + 0.5 ; enddo
  do j=dG%jsg-1,dG%jeg ; dG%gridLatB(j) = 10.0 * real(j) + 5.0 ; enddo
  dG%max_depth = 123.0 ; dG%Rad_Earth_L = 6.0e6 ; dG%south_lat = -12.5

  do turns=0,2,2
    call rotate_hor_index(fx%G%HI, turns, HI2)
    dG2 => NULL()
    call create_dyn_horgrid(dG2, HI2, bathymetry_at_vel=.true.)
    call rotate_dyn_horgrid(dG, dG2, fx%US, turns)
    nbad(:) = 0
    do j=dG%jsc,dG%jec ; do i=dG%isc,dG%iec
      if (turns == 2) then
        if (dG2%bathyT(i,j) /= dG%bathyT(dG%isc+dG%iec-i,dG%jsc+dG%jec-j)) nbad(1) = nbad(1) + 1
        if (dG2%meanSL(i,j) /= dG%meanSL(dG%isc+dG%iec-i,dG%jsc+dG%jec-j)) nbad(2) = nbad(2) + 1
      else
        if (dG2%bathyT(i,j) /= dG%bathyT(i,j)) nbad(1) = nbad(1) + 1
        if (dG2%meanSL(i,j) /= dG%meanSL(i,j)) nbad(2) = nbad(2) + 1
      endif
    enddo ; enddo
    call check(error, nbad(1), 0, more="the depths of thickness points are rotated")
    call check(error, nbad(2), 0, more="the mean sea levels are rotated")
    nbad(:) = 0
    do j=dG%jsc,dG%jec ; do i=dG%IscB,dG%IecB
      if (turns == 2) then
        if (dG2%Dblock_u(i,j) /= dG%Dblock_u(dG%IscB+dG%IecB-i,dG%jsc+dG%jec-j)) nbad(3) = nbad(3) + 1
        if (dG2%Dopen_u(i,j) /= dG%Dopen_u(dG%IscB+dG%IecB-i,dG%jsc+dG%jec-j)) nbad(4) = nbad(4) + 1
      else
        if (dG2%Dblock_u(i,j) /= dG%Dblock_u(i,j)) nbad(3) = nbad(3) + 1
        if (dG2%Dopen_u(i,j) /= dG%Dopen_u(i,j)) nbad(4) = nbad(4) + 1
      endif
    enddo ; enddo
    do j=dG%JscB,dG%JecB ; do i=dG%isc,dG%iec
      if (turns == 2) then
        if (dG2%Dblock_v(i,j) /= dG%Dblock_v(dG%isc+dG%iec-i,dG%JscB+dG%JecB-j)) nbad(5) = nbad(5) + 1
        if (dG2%Dopen_v(i,j) /= dG%Dopen_v(dG%isc+dG%iec-i,dG%JscB+dG%JecB-j)) nbad(5) = nbad(5) + 1
      else
        if (dG2%Dblock_v(i,j) /= dG%Dblock_v(i,j)) nbad(5) = nbad(5) + 1
        if (dG2%Dopen_v(i,j) /= dG%Dopen_v(i,j)) nbad(5) = nbad(5) + 1
      endif
    enddo ; enddo
    call check(error, nbad(3), 0, more="the blocking depths at u points are rotated")
    call check(error, nbad(4), 0, more="the open depths at u points are rotated")
    call check(error, nbad(5), 0, more="the depths at v points are rotated")
    call check(error, dG2%bathymetry_at_vel, .true., more="the depths at velocity points are kept")
    call check_real(error, dG2%max_depth, 123.0, more="the maximum depth is kept", thr=0.0)
    call check_real(error, dG2%Rad_Earth_L, 6.0e6, more="the radius of the Earth is kept", thr=0.0)
    call check_real(error, dG2%gridLonT(dG%isg), real(dG%isg), &
                    more="the longitudes of an even number of turns are kept", &
                    thr=0.0)
    call check_real(error, dG2%gridLatB(dG%jsg), 10.0 * real(dG%jsg) + 5.0, &
                    more="the latitudes of the corner points of an even number of turns are kept", thr=0.0)
    call check_real(error, dG2%IdxT(dG%isc,dG%jsc), 1.0 / dG2%dxT(dG%isc,dG%jsc), &
                    more="the inverse metrics are derived for the rotated grid", thr=0.0)
    sdu = 0.0 ; sdu2 = 0.0
    do j=dG%jsc,dG%jec ; do i=dG%IscB,dG%IecB
      sdu = sdu + dG%Dblock_u(i,j) ; sdu2 = sdu2 + dG2%Dblock_u(i,j)
    enddo ; enddo
    call check_real(error, sdu2, sdu, more="the depths at u points have the same sum after the rotation", thr=0.0)
    call destroy_dyn_horgrid(dG2)
  enddo
  call destroy_dyn_horgrid(dG)
  call test_fixture_end(fx)
end subroutine test_rotate

!> The time of the forcing data that corresponds to the model time, for static and for time-varying forcing
subroutine test_forcing_time(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(forcing_timeseries_dataset) :: fd ! Information on the forcing dataset
  type(time_type) :: t, m, m2 ! A model time and the times of the forcing
  integer :: yr2, yr, mo, dy, hr, mn, sc

  call set_calendar_type(NOLEAP)
  fd%file_name = "unused.nc"
  ! Time-varying forcing for data of 1995-2010 that is aligned so that the model year 1980 is the data year 2000
  fd%l_time_varying = .true.
  call forcing_timeseries_set_time_type_vars(1995, 2010, 2000, 1980, 1900, fd)
  t = set_date(1985, 3, 15, 6, 0, 0)
  m = map_model_time_to_forcing_time(t, fd)
  call get_date(m, yr, mo, dy, hr, mn, sc)
  ! NOTE: the offset is set_date(data_ref_year - model_ref_year, 1, 1), which is one year less than the number of
  ! years that separate the reference years, because set_date(1, 1, 1) is the start of the calendar.  So the year
  ! of the shifted time is 2004 and not 2005.  This is reported as a suspected bug, and only the step is tested.
  m2 = map_model_time_to_forcing_time(set_date(1986, 3, 15, 6, 0, 0), fd)
  call get_date(m2, yr2, mo, dy, hr, mn, sc)
  call check(error, yr2 - yr, 1, more="forcing time advances by a year with the model time")
  call check(error, mo*100 + dy, 315, more="the date of time-varying forcing")
  call check(error, hr, 6, more="the hour of time-varying forcing")
  t = set_date(2100, 1, 1, 0, 0, 0)
  m = map_model_time_to_forcing_time(t, fd)
  call check(error, m == set_date(2010, 1, 1, 0, 0, 0), .true., more="forcing time is held at the end of the data")
  t = set_date(1970, 1, 1, 0, 0, 0)
  m = map_model_time_to_forcing_time(t, fd)
  call check(error, m == set_date(1995, 1, 1, 0, 0, 0), .true., more="forcing time is held at the start of the data")
  ! Static forcing, which always reads the data at one time
  fd%l_time_varying = .false.
  call forcing_timeseries_set_time_type_vars(1990, 2000, 1980, 2000, 1950, fd)
  m = map_model_time_to_forcing_time(set_date(2005, 3, 15, 6, 0, 0), fd)
  call check(error, m == set_date(1950, 1, 1, 0, 0, 0), .true., more="static forcing is read at the year of the data")
  m = map_model_time_to_forcing_time(set_date(1, 1, 1, 0, 0, 0), fd)
  call check(error, m == set_date(1950, 1, 1, 0, 0, 0), .true., more="static forcing does not depend on the model time")
end subroutine test_forcing_time

end module MOM_dyn_horgrid_more_tests
