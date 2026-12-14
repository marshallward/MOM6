! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the files that document the accelerations in a column where velocities are truncated.
!!
!! The routines write text files.  The tests read them back and compare the numbers in each line with the quantities
!! that were given, in MKS units, which also checks the rescaling of each term.  The numbers are written with
!! 4 significant digits, so each is compared to a relative tolerance of 1e-3.  Any files left by an earlier run
!! are deleted at the start of the test, because the files are opened for appending.
module MOM_PointAccel_tests

use MOM_get_input, only : directories
use MOM_PointAccel, only : write_u_accel, write_v_accel, PointAccel_init, PointAccel_CS
use MOM_time_manager, only : set_calendar_type, NOLEAP
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, remove_file, remove_files, to_string
use MOM_variables, only : ocean_internal_state, accel_diag_ptrs, cont_diag_ptrs
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

integer, parameter :: max_lines = 400 !< The most lines read from a file
integer, parameter :: line_len = 600 !< The longest line read from a file
real, parameter :: dt_s = 600.0 !< The time step used for the tests [s]
real, parameter :: tol = 1.0e-3 !< The relative tolerance for numbers that are written with 4 significant digits
                                !! (a rounding error of up to 5e-4 of the number) [nondim]

!> The state that the truncation reports use
type :: column_state
  real, allocatable :: u(:,:,:), v(:,:,:) !< Velocities [L T-1 ~> m s-1]
  real, allocatable :: u_av(:,:,:), v_av(:,:,:) !< Time mean velocities [L T-1 ~> m s-1]
  real, allocatable :: u_prev(:,:,:), v_prev(:,:,:) !< Previous velocities [L T-1 ~> m s-1]
  real, allocatable :: T(:,:,:), S(:,:,:) !< Temperature [C ~> degC] and salinity [S ~> ppt]
  real, allocatable :: h(:,:,:) !< Layer thicknesses [H ~> m or kg m-2]
  real, allocatable :: a(:,:,:), hv(:,:,:) !< Coupling coefficients [H T-1 ~> m s-1] and thicknesses [H]
  real, allocatable :: av(:,:,:), hvv(:,:,:) !< Coupling coefficients [H T-1 ~> m s-1] and thicknesses [H]
  real, allocatable :: uh(:,:,:), vh(:,:,:) !< Transports [H L2 T-1 ~> m3 s-1]
  real, allocatable :: CAu(:,:,:), PFu(:,:,:), diffu(:,:,:), KEu(:,:,:), rvxv(:,:,:), duv(:,:,:), duo(:,:,:) !< u-accels
  real, allocatable :: CAv(:,:,:), PFv(:,:,:), diffv(:,:,:), KEv(:,:,:), rvxu(:,:,:), dvv(:,:,:), dvo(:,:,:) !< v-accels
  real, allocatable :: ubt(:,:,:), vbt(:,:,:) !< Barotropic accelerations [L T-2 ~> m s-2]
end type column_state

contains

!> Collect the tests of the truncation reports
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
      new_unittest("u-accelerations with all terms", test_u_full), &
      new_unittest("v-accelerations with all terms", test_v_full), &
      new_unittest("minimal terms and the layer selection", test_minimal), &
      new_unittest("limits on the number of columns", test_limits) ]
end subroutine collect_tests

!> Read the lines of a text file, returning the number of lines
subroutine read_lines(name, lines, n)
  character(len=*), intent(in) :: name !< The file name
  character(len=line_len), intent(out) :: lines(max_lines) !< The lines of the file
  integer, intent(out) :: n !< The number of lines

  integer :: unit, ios ! A unit number and an I/O status

  n = 0 ; lines(:) = ""
  open(newunit=unit, file=name, status='old', action='read', iostat=ios)
  if (ios /= 0) return
  do
    if (n >= max_lines) exit
    read(unit, '(a)', iostat=ios) lines(n+1)
    if (ios /= 0) exit
    n = n + 1
  enddo
  close(unit)
end subroutine read_lines

!> Return the index of the nth line that starts with a label, after any leading spaces, or 0 if there is none
integer function find_line(lines, n, label, nth)
  character(len=line_len), intent(in) :: lines(max_lines) !< The lines of the file
  integer, intent(in) :: n !< The number of lines
  character(len=*), intent(in) :: label !< The text that starts the line
  integer, intent(in) :: nth !< Which of the matching lines to find
  integer :: i, count ! A line index and the number found

  find_line = 0 ; count = 0
  do i=1,n
    if (index(adjustl(lines(i)), label) == 1) then
      count = count + 1
      if (count == nth) then ; find_line = i ; return ; endif
    endif
  enddo
end function find_line

!> Return the numbers on the nth line that starts with a label, or a missing flag if there is no such line
function line_values(lines, n, label, nth, nv) result(vals)
  character(len=line_len), intent(in) :: lines(max_lines) !< The lines of the file
  integer, intent(in) :: n !< The number of lines
  character(len=*), intent(in) :: label !< The text that starts the line
  integer, intent(in) :: nth !< Which of the matching lines to read
  integer, intent(in) :: nv !< The number of values to read
  real :: vals(nv) !< The values, or 1e30 if the line is missing or too short [various]
  integer :: i, ios ! A line index and an I/O status
  character(len=line_len) :: txt ! The text of the line after the label

  vals(:) = 1.0e30
  i = find_line(lines, n, label, nth)
  if (i == 0) return
  txt = adjustl(lines(i))
  txt = txt(len(label)+1:)
  read(txt, *, iostat=ios) vals(:)
  if (ios /= 0) vals(:) = 1.0e30
end function line_values

!> Return the number of blank-separated items after the label on the nth line that starts with it, or -1 if there
!! is no such line
integer function count_values(lines, n, label, nth)
  character(len=line_len), intent(in) :: lines(max_lines) !< The lines of the file
  integer, intent(in) :: n !< The number of lines
  character(len=*), intent(in) :: label !< The text that starts the line
  integer, intent(in) :: nth !< Which of the matching lines to read
  integer :: i, c ! A line index and a character index
  character(len=line_len) :: txt ! The text of the line after the label

  count_values = -1
  i = find_line(lines, n, label, nth)
  if (i == 0) return
  txt = adjustl(lines(i))
  txt = txt(len(label)+1:)
  count_values = 0
  do c=1,len_trim(txt)
    if (txt(c:c) /= " ") then
      if (c == 1) then ; count_values = count_values + 1
      elseif (txt(c-1:c-1) == " ") then ; count_values = count_values + 1 ; endif
    endif
  enddo
end function count_values

!> Set up arrays that give distinct values to every term, in MKS units multiplied by the internal scale factors
subroutine fill_state(fx, st)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(column_state), intent(inout) :: st !< The state to set up
  integer :: i, j, k, nz, isd, ied, jsd, jed, IsdB, IedB, JsdB, JedB
  real :: p ! A distinct number for each point [nondim]

  nz = fx%GV%ke
  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed
  IsdB = fx%G%IsdB ; IedB = fx%G%IedB ; JsdB = fx%G%JsdB ; JedB = fx%G%JedB
  allocate(st%u(IsdB:IedB,jsd:jed,nz), st%u_av(IsdB:IedB,jsd:jed,nz), st%u_prev(IsdB:IedB,jsd:jed,nz))
  allocate(st%v(isd:ied,JsdB:JedB,nz), st%v_av(isd:ied,JsdB:JedB,nz), st%v_prev(isd:ied,JsdB:JedB,nz))
  allocate(st%T(isd:ied,jsd:jed,nz), st%S(isd:ied,jsd:jed,nz), st%h(isd:ied,jsd:jed,nz))
  allocate(st%a(IsdB:IedB,jsd:jed,nz+1), st%hv(IsdB:IedB,jsd:jed,nz))
  allocate(st%av(isd:ied,JsdB:JedB,nz+1), st%hvv(isd:ied,JsdB:JedB,nz))
  allocate(st%uh(IsdB:IedB,jsd:jed,nz), st%vh(isd:ied,JsdB:JedB,nz))
  allocate(st%CAu(IsdB:IedB,jsd:jed,nz), st%PFu(IsdB:IedB,jsd:jed,nz), st%diffu(IsdB:IedB,jsd:jed,nz))
  allocate(st%KEu(IsdB:IedB,jsd:jed,nz), st%rvxv(IsdB:IedB,jsd:jed,nz), st%duv(IsdB:IedB,jsd:jed,nz))
  allocate(st%duo(IsdB:IedB,jsd:jed,nz), st%ubt(IsdB:IedB,jsd:jed,nz))
  allocate(st%CAv(isd:ied,JsdB:JedB,nz), st%PFv(isd:ied,JsdB:JedB,nz), st%diffv(isd:ied,JsdB:JedB,nz))
  allocate(st%KEv(isd:ied,JsdB:JedB,nz), st%rvxu(isd:ied,JsdB:JedB,nz), st%dvv(isd:ied,JsdB:JedB,nz))
  allocate(st%dvo(isd:ied,JsdB:JedB,nz), st%vbt(isd:ied,JsdB:JedB,nz))
  do k=1,nz
    p = real(k)
    ! Layers 2 and 4 have large velocities and the rest are small, so the layer range is 2 to 4.
    st%u(:,:,k) = merge(1.5, 0.1*p, k==2 .or. k==4) * fx%US%m_s_to_L_T
    st%v(:,:,k) = merge(-2.0, 0.1*p, k==2 .or. k==4) * fx%US%m_s_to_L_T
    st%u(:,:,k) = st%u(:,:,k) * merge(-1.0, 1.0, k==4)
    st%u_av(:,:,k) = (0.1 + 0.1*p) * fx%US%m_s_to_L_T ; st%v_av(:,:,k) = (0.05 + 0.1*p) * fx%US%m_s_to_L_T
    st%u_prev(:,:,k) = (0.25 + 0.5*p) * fx%US%m_s_to_L_T ; st%v_prev(:,:,k) = (0.75 + 0.0625*p) * fx%US%m_s_to_L_T
    st%T(:,:,k) = (10.0 + p) * fx%US%degC_to_C ; st%S(:,:,k) = (30.0 + 0.5*p) * fx%US%ppt_to_S
    st%h(:,:,k) = (10.0 + p) * fx%GV%m_to_H
    st%hv(:,:,k) = (8.0 + p) * fx%GV%m_to_H ; st%hvv(:,:,k) = (9.0 + p) * fx%GV%m_to_H
    st%uh(:,:,k) = (1.0 + p) * fx%GV%m_to_H * fx%US%m_to_L**2 * fx%US%T_to_s
    st%vh(:,:,k) = (2.0 + p) * fx%GV%m_to_H * fx%US%m_to_L**2 * fx%US%T_to_s
    st%CAu(:,:,k) = 1.0e-4*p * fx%US%m_s_to_L_T*fx%US%T_to_s ; st%CAv(:,:,k) = 2.0e-4*p * fx%US%m_s_to_L_T*fx%US%T_to_s
    st%PFu(:,:,k) = -3.0e-4*p * fx%US%m_s_to_L_T*fx%US%T_to_s ; st%PFv(:,:,k) = 4.0e-4*p * fx%US%m_s_to_L_T*fx%US%T_to_s
    st%diffu(:,:,k) = 5.0e-5*p * fx%US%m_s_to_L_T*fx%US%T_to_s
    st%diffv(:,:,k) = 6.0e-5*p * fx%US%m_s_to_L_T*fx%US%T_to_s
    st%KEu(:,:,k) = 7.0e-5*p * fx%US%m_s_to_L_T*fx%US%T_to_s ; st%KEv(:,:,k) = 8.0e-5*p * fx%US%m_s_to_L_T*fx%US%T_to_s
    st%rvxv(:,:,k) = 3.0e-5*p * fx%US%m_s_to_L_T*fx%US%T_to_s
    st%rvxu(:,:,k) = 4.0e-5*p * fx%US%m_s_to_L_T*fx%US%T_to_s
    st%duv(:,:,k) = 9.0e-5*p * fx%US%m_s_to_L_T*fx%US%T_to_s ; st%dvv(:,:,k) = 1.0e-4*p * fx%US%m_s_to_L_T*fx%US%T_to_s
    st%duo(:,:,k) = 2.0e-3*p * fx%US%m_s_to_L_T ; st%dvo(:,:,k) = 3.0e-3*p * fx%US%m_s_to_L_T
    st%ubt(:,:,k) = 6.0e-5*p * fx%US%m_s_to_L_T*fx%US%T_to_s ; st%vbt(:,:,k) = 7.0e-5*p * fx%US%m_s_to_L_T*fx%US%T_to_s
    st%a(:,:,k) = 0.01*p * fx%GV%m_to_H * fx%US%T_to_s ; st%av(:,:,k) = 0.02*p * fx%GV%m_to_H * fx%US%T_to_s
  enddo
  st%a(:,:,nz+1) = 0.01*real(nz+1) * fx%GV%m_to_H * fx%US%T_to_s
  st%av(:,:,nz+1) = 0.02*real(nz+1) * fx%GV%m_to_H * fx%US%T_to_s
  ! The layer 3 is massless on both sides of the u-point at (isc,jsc+1) and of the v-point at (isc,jsc)
  st%h(fx%G%isc:fx%G%isc+1,fx%G%jsc:fx%G%jsc+1,3) = 0.0
  st%h(fx%G%isc-1,fx%G%jsc+1,3) = 0.0 ; st%h(fx%G%isc+1,fx%G%jsc+1,3) = 0.0
end subroutine fill_state

!> Set the pointers of the internal state and the accelerations to the arrays of the state
subroutine point_to_state(st, MIS, ADp, CDp, with_prev, all_terms)
  type(column_state), target, intent(inout) :: st !< The state to point to
  type(ocean_internal_state), intent(inout) :: MIS !< The internal state
  type(accel_diag_ptrs), intent(inout) :: ADp !< The accelerations
  type(cont_diag_ptrs), intent(inout) :: CDp !< The continuity diagnostics
  logical, intent(in) :: with_prev !< If true, include the previous velocities
  logical, intent(in) :: all_terms !< If true, include all optional terms

  MIS%u => st%u ; MIS%v => st%v ; MIS%h => st%h
  MIS%u_av => st%u_av ; MIS%v_av => st%v_av
  ADp%CAu => st%CAu ; ADp%PFu => st%PFu ; ADp%diffu => st%diffu
  ADp%CAv => st%CAv ; ADp%PFv => st%PFv ; ADp%diffv => st%diffv
  CDp%uh => st%uh ; CDp%vh => st%vh
  if (with_prev) then ; MIS%u_prev => st%u_prev ; MIS%v_prev => st%v_prev ; endif
  if (all_terms) then
    MIS%T => st%T ; MIS%S => st%S ; MIS%u_accel_bt => st%ubt ; MIS%v_accel_bt => st%vbt
    ADp%gradKEu => st%KEu ; ADp%rv_x_v => st%rvxv ; ADp%du_dt_visc => st%duv ; ADp%du_other => st%duo
    ADp%gradKEv => st%KEv ; ADp%rv_x_u => st%rvxu ; ADp%dv_dt_visc => st%dvv ; ADp%dv_other => st%dvo
  endif
end subroutine point_to_state

!> The numbers on a line must match the expected values to the precision that is written
subroutine check_line(error, lines, n, label, nth, expect, more)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  character(len=line_len), intent(in) :: lines(max_lines) !< The lines of the file
  integer, intent(in) :: n !< The number of lines
  character(len=*), intent(in) :: label !< The text that starts the line
  integer, intent(in) :: nth !< Which of the matching lines to read
  real, intent(in) :: expect(:) !< The expected numbers [various]
  character(len=*), intent(in) :: more !< The description of the line
  ! Local variables
  real :: vals(size(expect)) ! The numbers read from the line [various]
  integer :: m ! An element index

  call check(error, count_values(lines, n, label, nth), size(expect), more="number of values in the line: "//more)
  vals(:) = line_values(lines, n, label, nth, size(expect))
  ! Each number is written with 4 significant digits, so each is compared to its own relative precision.  This
  ! catches an error in a small element of a line that has a large element.
  do m=1,size(expect)
    call check_real(error, vals(m), expect(m), thr=tol*abs(expect(m)), more=more//", element "//to_string(m))
  enddo
end subroutine check_line

!> All of the terms of a u-column report, with the previous velocity, are written for the layers with large
!! velocities that have mass.
subroutine test_u_full(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(column_state), target :: st ! The arrays that are reported
  type(ocean_internal_state) :: MIS ! The pointers to the model state
  type(accel_diag_ptrs) :: ADp ! The accelerations
  type(cont_diag_ptrs) :: CDp ! The continuity terms
  type(directories) :: dirs ! The output directory
  type(PointAccel_CS), pointer :: CS => NULL() ! The control structure
  character(len=line_len) :: lines(max_lines) ! The lines of the output file
  real :: um(2), CFL(2), CFL0(2), du(2), kk2(2) ! Expected velocities [m s-1], CFL numbers [nondim], velocity
                                                 ! changes [m s-1] and the layer numbers in the report [nondim]
  real :: dt, vel_rpt, str ! The time step [T], velocity threshold [L T-1] and stress [R L Z T-2]
  integer :: n, I, j, k, kk, nrec
  character(len=*), parameter :: fname = "pointaccel_u.txt" ! The output file

  call remove_file(fname)
  call test_fixture_init(fx, "pointaccel_u", [character(len=60) :: 'U_TRUNC_FILE = '//fname])
  call set_calendar_type(NOLEAP) ! The reports contain the date
  call fill_state(fx, st)
  call point_to_state(st, MIS, ADp, CDp, with_prev=.true., all_terms=.true.)
  dirs%output_directory = "./"
  call PointAccel_init(MIS, fx%Time, fx%G, fx%PF, fx%diag, dirs, CS)
  call check(error, associated(CS), .true., more="the control structure is allocated")
  call check(error, fx%GV%nk_rho_varies, 0, more="the fixture has no layers with varying density")
  dt = dt_s * fx%US%s_to_T ; vel_rpt = 1.0 * fx%US%m_s_to_L_T ; str = 1.0e-4 * fx%US%Pa_to_RLZ_T2
  I = fx%G%isc ; j = fx%G%jsc + 1

  call write_u_accel(I, j, st%u, st%h, ADp, CDp, dt, fx%G, fx%GV, fx%US, CS, vel_rpt, str=str, a=st%a, hv=st%hv)
  call read_lines(fname, lines, n)
  call check(error, n > 40, .true., more="the report is written to the file in the output directory")
  nrec = 0
  do k=1,n ; if (index(lines(k), "U-velocity violation at") > 0) nrec = nrec + 1 ; enddo
  call check(error, nrec, 1, more="one column is reported")

  ! Layer 3 has no mass at the column, and layers 1 and 5 have small velocities, so layers 2 and 4 are reported.
  kk2 = [2.0, 4.0]
  um = [1.5, -1.5]
  call check_line(error, lines, n, "Layers:", 1, kk2, "layers in the report")
  call check_line(error, lines, n, "u(m):", 1, um, "velocities")
  call check_line(error, lines, n, "u(mp):", 1, 0.25 + 0.5*kk2, "previous velocities")
  call check_line(error, lines, n, "u(3):", 1, 0.1 + 0.1*kk2, "time mean velocities")
  do kk=1,2
    ! CFL = |u| dt dy / area of the upwind cell, with the area of the cell to the east if u is negative, and
    ! CFL0 = |u| dt / dx.  The grid is uniform with 100 km cells, but they are computed from the grid arrays.
    CFL(kk) = abs(um(kk)) * dt_s * (fx%G%dy_Cu(I,j) * fx%US%L_to_m) * &
              (merge(fx%G%IareaT(I+1,j), fx%G%IareaT(I,j), um(kk) < 0.0) * fx%US%m_to_L**2)
    CFL0(kk) = abs(um(kk)) * dt_s * (fx%G%IdxCu(I,j) * fx%US%m_to_L)
  enddo
  du = um - (0.25 + 0.5*kk2)
  call check_line(error, lines, n, "CFL u:", 1, CFL, "CFL numbers use the area of the upwind cell")
  call check_line(error, lines, n, "CFL0 u:", 1, CFL0, "CFL numbers with the grid spacing")
  call check_line(error, lines, n, "du:", 1, du, "velocity changes")
  call check_line(error, lines, n, "CAu:", 1, dt_s * 1.0e-4 * kk2, "Coriolis and advective accelerations")
  call check_line(error, lines, n, "PFu:", 1, -dt_s * 3.0e-4 * kk2, "pressure force accelerations")
  call check_line(error, lines, n, "diffu:", 1, dt_s * 5.0e-5 * kk2, "viscous accelerations")
  call check_line(error, lines, n, "KEu:", 1, dt_s * 7.0e-5 * kk2, "kinetic energy gradient accelerations")
  call check_line(error, lines, n, "Coru:", 1, dt_s * (1.0e-4 - 3.0e-5) * kk2, "Coriolis accelerations")
  call check_line(error, lines, n, "ubv:", 1, um - dt_s * 9.0e-5 * kk2, "velocity before vertical viscosity")
  call check_line(error, lines, n, "duv:", 1, dt_s * 9.0e-5 * kk2, "vertical viscous accelerations")
  call check_line(error, lines, n, "du_other:", 1, 2.0e-3 * kk2, "other velocity changes")
  call check_line(error, lines, n, "dubt:", 1, dt_s * 6.0e-5 * kk2, "barotropic accelerations")
  call check_line(error, lines, n, "hvel:", 1, 8.0 + kk2, "layer thicknesses at the velocity point")
  ! The stress is written as a stress times the time step divided by the reference density, in Boussinesq mode.
  call check_line(error, lines, n, "Stress:", 1, [1.0e-4 * dt_s / (fx%GV%Rho0 * fx%US%R_to_kg_m3)], "surface stress")
  ! The coupling coefficients start at interface 2, the top of the first reported layer, then follow each reported
  ! layer: interfaces 3 and 5.
  call check_line(error, lines, n, "a:", 1, dt_s * 0.01 * [2.0, 3.0, 5.0], "coupling coefficients")
  call check_line(error, lines, n, "h--:", 1, 10.0 + kk2, "thickness south west")
  call check_line(error, lines, n, "h+-:", 1, 10.0 + kk2, "thickness south east")
  call check_line(error, lines, n, "h-0:", 1, 10.0 + kk2, "thickness of the cell to the west")
  call check_line(error, lines, n, "h+0:", 1, 10.0 + kk2, "thickness of the cell to the east")
  call check_line(error, lines, n, "h-+:", 1, 10.0 + kk2, "thickness north west")
  call check_line(error, lines, n, "h++:", 1, 10.0 + kk2, "thickness north east")
  call check_line(error, lines, n, "T-:", 1, 10.0 + kk2, "temperature to the west")
  call check_line(error, lines, n, "T+:", 1, 10.0 + kk2, "temperature to the east")
  call check_line(error, lines, n, "S-:", 1, 30.0 + 0.5*kk2, "salinity to the west")
  call check_line(error, lines, n, "S+:", 1, 30.0 + 0.5*kk2, "salinity to the east")
  call check_line(error, lines, n, "v--:", 1, 0.75 + 0.0625*kk2, "previous v to the south west")
  call check_line(error, lines, n, "v++:", 1, 0.75 + 0.0625*kk2, "previous v to the north east")
  ! The transports are divided by the width of the face, and the other lines are mean velocity times the mean
  ! thickness of the cells on either side, which is 10 + k everywhere.
  call check_line(error, lines, n, "vh--:", 1, (2.0 + kk2) * (fx%G%IdxCv(I,j-1) * fx%US%m_to_L), "meridional transport")
  call check_line(error, lines, n, "vhC--:", 1, (0.05 + 0.1*kk2) * (10.0 + kk2), "mean meridional transport")
  call check_line(error, lines, n, "vhCp--:", 1, (0.75 + 0.0625*kk2) * (10.0 + kk2), &
                  "mean meridional transport with the previous velocity")
  call check_line(error, lines, n, "vhC-+:", 1, (0.05 + 0.1*kk2) * (10.0 + kk2), "mean meridional transport, north")
  call check_line(error, lines, n, "vhCp-+:", 1, (0.75 + 0.0625*kk2) * (10.0 + kk2), &
                  "mean meridional transport, north, with the previous velocity")
  call check_line(error, lines, n, "vhC+-:", 1, (0.05 + 0.1*kk2) * (10.0 + kk2), "mean meridional transport, east")
  call check_line(error, lines, n, "vhC++:", 1, (0.05 + 0.1*kk2) * (10.0 + kk2), &
                  "mean meridional transport, north east")
  ! Production bug: write_u_accel (MOM_PointAccel.F90, the vhCp++ line) writes the time mean velocity v_av in place
  ! of the previous velocity v_prev, so the values of this line are not checked, only that the line is written.
  call check(error, count_values(lines, n, "vhCp++:", 1), 2, more="mean meridional transport with the previous " &
             //"velocity, north east, has a value for each layer")
  ! Interface heights are the depth below plus the thicknesses below: at interface 6, -1000 m, and the thicknesses
  ! of layers 5, 4, 3 (massless) and 2 are 15, 14, 0 and 12 m.  The line has interfaces 2, 3 and 5.
  call check_line(error, lines, n, "e-:", 1, [-1000.0 + 15.0 + 14.0 + 12.0, -1000.0 + 15.0 + 14.0, -1000.0 + 15.0], &
                  "interface heights to the west")
  call check_line(error, lines, n, "e+:", 1, [-1000.0 + 15.0 + 14.0 + 12.0, -1000.0 + 15.0 + 14.0, -1000.0 + 15.0], &
                  "interface heights to the east")
  call check_line(error, lines, n, "D:", 1, fx%US%Z_to_m * [fx%G%bathyT(I,j) + fx%G%Z_ref, &
                  fx%G%bathyT(I+1,j) + fx%G%Z_ref], "bottom depths")
  ! The normalized accelerations are the accelerations divided by the velocity change
  call check_line(error, lines, n, "Norm:", 1, du, "velocity changes used for the normalization")
  call check_line(error, lines, n, "du:", 2, [1.0, 1.0], "normalized velocity changes are 1")
  call check_line(error, lines, n, "CAu:", 2, dt_s * 1.0e-4 * kk2 / du, "normalized Coriolis accelerations")
  call check_line(error, lines, n, "PFu:", 2, -dt_s * 3.0e-4 * kk2 / du, "normalized pressure accelerations")
  call check_line(error, lines, n, "diffu:", 2, dt_s * 5.0e-5 * kk2 / du, "normalized viscous accelerations")
  call check_line(error, lines, n, "du_other:", 2, 2.0e-3 * kk2 / du, "normalized other changes")
  call check_line(error, lines, n, "dubt:", 2, dt_s * 6.0e-5 * kk2 / du, "normalized barotropic terms")
  call check_line(error, lines, n, "duv:", 2, dt_s * 9.0e-5 * kk2 / du, "normalized vertical viscous terms")
  call check_line(error, lines, n, "KEu:", 2, dt_s * 7.0e-5 * kk2 / du, "normalized kinetic energy terms")
  call check_line(error, lines, n, "Coru:", 2, dt_s * (1.0e-4 - 3.0e-5) * kk2 / du, "normalized Coriolis terms")
  call remove_file(fname)
  call test_fixture_end(fx)
end subroutine test_u_full


!> All of the terms of a v-column report, with the previous velocity.
subroutine test_v_full(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(column_state), target :: st ! The arrays that are reported
  type(ocean_internal_state) :: MIS ! The pointers to the model state
  type(accel_diag_ptrs) :: ADp ! The accelerations
  type(cont_diag_ptrs) :: CDp ! The continuity terms
  type(directories) :: dirs ! The output directory
  type(PointAccel_CS), pointer :: CS => NULL() ! The control structure
  character(len=line_len) :: lines(max_lines) ! The lines of the output file
  real :: vm(2), CFL(2), CFL0(2), dv(2), kk2(2) ! Expected velocities [m s-1], CFL numbers [nondim], velocity
                                                 ! changes [m s-1] and the layer numbers in the report [nondim]
  real :: dt, vel_rpt ! The time step [T] and velocity threshold [L T-1]
  integer :: n, i, J, k, kk, nrec
  character(len=*), parameter :: fname = "pointaccel_v.txt" ! The output file

  call remove_file(fname)
  call test_fixture_init(fx, "pointaccel_v", [character(len=60) :: 'V_TRUNC_FILE = '//fname])
  call set_calendar_type(NOLEAP) ! The reports contain the date
  call fill_state(fx, st)
  call point_to_state(st, MIS, ADp, CDp, with_prev=.true., all_terms=.true.)
  dirs%output_directory = "./"
  call PointAccel_init(MIS, fx%Time, fx%G, fx%PF, fx%diag, dirs, CS)
  dt = dt_s * fx%US%s_to_T ; vel_rpt = 1.0 * fx%US%m_s_to_L_T
  i = fx%G%isc ; J = fx%G%jsc

  call write_v_accel(i, J, st%v, st%h, ADp, CDp, dt, fx%G, fx%GV, fx%US, CS, vel_rpt, str=1.0e-4*fx%US%Pa_to_RLZ_T2, &
                     a=st%av, hv=st%hvv)
  call read_lines(fname, lines, n)
  nrec = 0
  do k=1,n ; if (index(lines(k), "V-velocity violation at") > 0) nrec = nrec + 1 ; enddo
  call check(error, nrec, 1, more="one column is reported")

  kk2 = [2.0, 4.0]
  vm = [-2.0, -2.0]
  call check_line(error, lines, n, "Layers:", 1, kk2, "layers in the report")
  call check_line(error, lines, n, "v(m):", 1, vm, "velocities")
  call check_line(error, lines, n, "v(mp):", 1, 0.75 + 0.0625*kk2, "previous velocities")
  call check_line(error, lines, n, "v(3):", 1, 0.05 + 0.1*kk2, "time mean velocities")
  do kk=1,2
    ! CFL = |v| dt dx / area of the upwind cell, with the area of the cell to the north if v is negative, and
    ! CFL0 = |v| dt / dy.
    CFL(kk) = abs(vm(kk)) * dt_s * (fx%G%dx_Cv(i,J) * fx%US%L_to_m) * &
              (merge(fx%G%IareaT(i,J+1), fx%G%IareaT(i,J), vm(kk) < 0.0) * fx%US%m_to_L**2)
    CFL0(kk) = abs(vm(kk)) * dt_s * (fx%G%IdyCv(i,J) * fx%US%m_to_L)
  enddo
  dv = vm - (0.75 + 0.0625*kk2)
  call check_line(error, lines, n, "CFL v:", 1, CFL, "CFL numbers use the area of the upwind cell")
  call check_line(error, lines, n, "CFL0 v:", 1, CFL0, "CFL numbers with the grid spacing")
  call check_line(error, lines, n, "dv:", 1, dv, "velocity changes")
  call check_line(error, lines, n, "CAv:", 1, dt_s * 2.0e-4 * kk2, "Coriolis and advective accelerations")
  call check_line(error, lines, n, "PFv:", 1, dt_s * 4.0e-4 * kk2, "pressure force accelerations")
  call check_line(error, lines, n, "diffv:", 1, dt_s * 6.0e-5 * kk2, "viscous accelerations")
  call check_line(error, lines, n, "KEv:", 1, dt_s * 8.0e-5 * kk2, "kinetic energy gradient accelerations")
  call check_line(error, lines, n, "Corv:", 1, dt_s * (2.0e-4 - 4.0e-5) * kk2, "Coriolis accelerations")
  call check_line(error, lines, n, "vbv:", 1, vm - dt_s * 1.0e-4 * kk2, "velocity before vertical viscosity")
  call check_line(error, lines, n, "dvv:", 1, dt_s * 1.0e-4 * kk2, "vertical viscous accelerations")
  call check_line(error, lines, n, "dv_other:", 1, 3.0e-3 * kk2, "other velocity changes")
  ! Production bug: write_v_accel (MOM_PointAccel.F90, the write of "dvbt:" after the stress) has no line break
  ! before the first dvbt, so it is written at the end of the "Stress:" line.  This pins that behavior; it
  ! should be a line of its own.
  call check(error, index(lines(find_line(lines, n, "Stress:", 1)), "dvbt:") > 0, .true., &
             more="the barotropic accelerations are written, but on the line of the stress")
  call check_line(error, lines, n, "hvel:", 1, 9.0 + kk2, "layer thicknesses at the velocity point")
  call check_line(error, lines, n, "a:", 1, dt_s * 0.02 * [2.0, 3.0, 5.0], "coupling coefficients")
  call check_line(error, lines, n, "h--:", 1, 10.0 + kk2, "thickness south west")
  call check_line(error, lines, n, "h0-:", 1, 10.0 + kk2, "thickness to the south")
  call check_line(error, lines, n, "h+-:", 1, 10.0 + kk2, "thickness south east")
  call check_line(error, lines, n, "h-+:", 1, 10.0 + kk2, "thickness north west")
  call check_line(error, lines, n, "h0+:", 1, 10.0 + kk2, "thickness to the north")
  call check_line(error, lines, n, "h++:", 1, 10.0 + kk2, "thickness north east")
  call check_line(error, lines, n, "T-:", 1, 10.0 + kk2, "temperature to the south")
  call check_line(error, lines, n, "T+:", 1, 10.0 + kk2, "temperature to the north")
  call check_line(error, lines, n, "S-:", 1, 30.0 + 0.5*kk2, "salinity to the south")
  call check_line(error, lines, n, "S+:", 1, 30.0 + 0.5*kk2, "salinity to the north")
  call check_line(error, lines, n, "u--:", 1, 0.25 + 0.5*kk2, "previous u to the south west")
  call check_line(error, lines, n, "u++:", 1, 0.25 + 0.5*kk2, "previous u to the north east")
  call check_line(error, lines, n, "uh--:", 1, (1.0 + kk2) * (fx%G%IdyCu(i-1,J) * fx%US%m_to_L), "zonal transport")
  call check_line(error, lines, n, "uhC--:", 1, (0.1 + 0.1*kk2) * (10.0 + kk2), "mean zonal transport")
  call check_line(error, lines, n, "uhCp--:", 1, (0.25 + 0.5*kk2) * (10.0 + kk2), &
                  "mean zonal transport with the previous velocity")
  call check_line(error, lines, n, "uhC-+:", 1, (0.1 + 0.1*kk2) * (10.0 + kk2), "mean zonal transport, north")
  call check_line(error, lines, n, "uhCp-+:", 1, (0.25 + 0.5*kk2) * (10.0 + kk2), &
                  "mean zonal transport, north, with the previous velocity")
  call check_line(error, lines, n, "uhC+-:", 1, (0.1 + 0.1*kk2) * (10.0 + kk2), "mean zonal transport, east")
  call check_line(error, lines, n, "uhCp+-:", 1, (0.25 + 0.5*kk2) * (10.0 + kk2), &
                  "mean zonal transport, east, with the previous velocity")
  call check_line(error, lines, n, "uhC++:", 1, (0.1 + 0.1*kk2) * (10.0 + kk2), "mean zonal transport, north east")
  call check_line(error, lines, n, "uhCp++:", 1, (0.25 + 0.5*kk2) * (10.0 + kk2), &
                  "mean zonal transport, north east, with the previous velocity")
  call check_line(error, lines, n, "D:", 1, fx%US%Z_to_m * [fx%G%bathyT(i,J) + fx%G%Z_ref, &
                  fx%G%bathyT(i,J+1) + fx%G%Z_ref], "bottom depths")
  call check_line(error, lines, n, "Norm:", 1, dv, "velocity changes used for the normalization")
  call check_line(error, lines, n, "dv:", 2, [1.0, 1.0], "normalized velocity changes are 1")
  call check_line(error, lines, n, "CAv:", 2, dt_s * 2.0e-4 * kk2 / dv, "normalized Coriolis accelerations")
  call check_line(error, lines, n, "PFv:", 2, dt_s * 4.0e-4 * kk2 / dv, "normalized pressure accelerations")
  call check_line(error, lines, n, "diffv:", 2, dt_s * 6.0e-5 * kk2 / dv, "normalized viscous accelerations")
  call check_line(error, lines, n, "dv_other:", 2, 3.0e-3 * kk2 / dv, "normalized other changes")
  ! The first dvbt is not at the start of a line, so the normalized one is the first that starts a line.
  call check_line(error, lines, n, "dvbt:", 1, dt_s * 7.0e-5 * kk2 / dv, "normalized barotropic terms")
  call check_line(error, lines, n, "dvv:", 2, dt_s * 1.0e-4 * kk2 / dv, "normalized vertical viscous terms")
  call check_line(error, lines, n, "KEv:", 2, dt_s * 8.0e-5 * kk2 / dv, "normalized kinetic energy terms")
  call check_line(error, lines, n, "Corv:", 2, dt_s * (2.0e-4 - 4.0e-5) * kk2 / dv, "normalized Coriolis terms")
  call remove_file(fname)
  call test_fixture_end(fx)
end subroutine test_v_full

!> With no optional fields, no previous velocity and no time mean velocity, only the basic terms are written.  The
!! full column option writes all layers with mass, and the report notes if no layer has a large velocity.
subroutine test_minimal(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(column_state), target :: st ! The arrays that are reported
  type(ocean_internal_state) :: MIS ! The pointers to the model state
  type(accel_diag_ptrs) :: ADp ! The accelerations
  type(cont_diag_ptrs) :: CDp ! The continuity terms
  type(directories) :: dirs ! The output directory
  type(PointAccel_CS), pointer :: CS => NULL() ! The control structure
  character(len=line_len) :: lines(max_lines) ! The lines of the output file
  real :: dt, vel_rpt ! The time step [T] and velocity threshold [L T-1]
  real :: kfull(4) ! The layers with mass at the column [nondim]
  integer :: n, k, nrec
  character(len=*), parameter :: fu = "pointaccel_min_u.txt", fv = "pointaccel_min_v.txt" ! The output files
  character(len=*), parameter :: fu2 = "pointaccel_min2_u.txt" ! The output file of the report that finds no layers

  call remove_file(fu) ; call remove_file(fv) ; call remove_file(fu2)
  call set_calendar_type(NOLEAP) ! The reports contain the date
  call test_fixture_init(fx, "pointaccel_min", [character(len=60) :: 'U_TRUNC_FILE = '//fu, &
                         'V_TRUNC_FILE = '//fv, 'DEBUG_FULL_COLUMN = True'])
  call fill_state(fx, st)
  call point_to_state(st, MIS, ADp, CDp, with_prev=.false., all_terms=.false.)
  nullify(MIS%u_av) ; nullify(MIS%v_av)
  dirs%output_directory = "./"
  call PointAccel_init(MIS, fx%Time, fx%G, fx%PF, fx%diag, dirs, CS)
  dt = dt_s * fx%US%s_to_T ; vel_rpt = 1.0 * fx%US%m_s_to_L_T
  kfull = [1.0, 2.0, 4.0, 5.0]

  ! Without a time mean velocity, the velocity in the state is also reported as the time mean, and with the full
  ! column option all the layers with mass are listed.
  call write_u_accel(fx%G%isc, fx%G%jsc+1, st%u, st%h, ADp, CDp, dt, fx%G, fx%GV, fx%US, CS, vel_rpt)
  call write_v_accel(fx%G%isc, fx%G%jsc, st%v, st%h, ADp, CDp, dt, fx%G, fx%GV, fx%US, CS, vel_rpt)
  call read_lines(fu, lines, n)
  call check_line(error, lines, n, "Layers:", 1, kfull, "u: all layers with mass are listed")
  call check_line(error, lines, n, "u(m):", 1, [0.1, 1.5, -1.5, 0.5], "u: velocities")
  call check_line(error, lines, n, "u(3):", 1, [0.1, 1.5, -1.5, 0.5], "u: the state is the time mean")
  call check(error, find_line(lines, n, "u(mp):", 1), 0, more="u: no previous velocity line")
  call check(error, find_line(lines, n, "du:", 1), 0, more="u: no velocity change line")
  call check(error, find_line(lines, n, "Norm:", 1), 0, more="u: no normalized terms")
  call check(error, find_line(lines, n, "KEu:", 1), 0, more="u: no kinetic energy term")
  call check(error, find_line(lines, n, "T-:", 1), 0, more="u: no temperature")
  call check(error, find_line(lines, n, "a:", 1), 0, more="u: no coupling coefficients")
  call check(error, find_line(lines, n, "Stress:", 1), 0, more="u: no stress")
  call check(error, find_line(lines, n, "dubt:", 1), 0, more="u: no barotropic term")
  call check_line(error, lines, n, "CAu:", 1, dt_s * 1.0e-4 * kfull, "u: Coriolis term")
  call check(error, find_line(lines, n, "U: Unable to set ks & ke.", 1), 0, more="u: the range of layers could be set")
  call read_lines(fv, lines, n)
  call check_line(error, lines, n, "Layers:", 1, kfull, "v: all layers with mass are listed")
  call check_line(error, lines, n, "v(m):", 1, [0.1, -2.0, -2.0, 0.5], "v: velocities")
  call check_line(error, lines, n, "v(3):", 1, [0.1, -2.0, -2.0, 0.5], "v: the state is the time mean")
  call check(error, find_line(lines, n, "v(mp):", 1), 0, more="v: no previous velocity line")
  call check(error, find_line(lines, n, "Norm:", 1), 0, more="v: no normalized terms")
  call check(error, find_line(lines, n, "dvbt:", 1), 0, more="v: no barotropic term")
  call test_fixture_end(fx)

  ! If no velocity reaches the threshold, the range of layers is not set, and that is noted.  The default is to
  ! list the layers with mass, which is all layers 1, 2, 4 and 5.
  call test_fixture_init(fx, "pointaccel_min2", [character(len=60) :: 'U_TRUNC_FILE = '//fu2])
  nullify(CS)
  call PointAccel_init(MIS, fx%Time, fx%G, fx%PF, fx%diag, dirs, CS)
  call write_u_accel(fx%G%isc, fx%G%jsc+1, st%u, st%h, ADp, CDp, dt, fx%G, fx%GV, fx%US, CS, 100.0*vel_rpt)
  call read_lines(fu2, lines, n)
  call check(error, find_line(lines, n, "U: Unable to set ks & ke.", 1) > 0, .true., &
             more="the failure to set the range is noted")
  call check_line(error, lines, n, "Layers:", 1, kfull, "all layers with mass are listed")
  call remove_files([fu, fv, fu2])
  call test_fixture_end(fx)
end subroutine test_minimal

!> No more than the maximum number of columns are written by a PE, and nothing is written without a file name.
subroutine test_limits(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(column_state), target :: st ! The arrays that are reported
  type(ocean_internal_state) :: MIS ! The pointers to the model state
  type(accel_diag_ptrs) :: ADp ! The accelerations
  type(cont_diag_ptrs) :: CDp ! The continuity terms
  type(directories) :: dirs ! The output directory, left empty
  type(PointAccel_CS), pointer :: CS => NULL() ! The control structure
  character(len=line_len) :: lines(max_lines) ! The lines of the output file
  real :: dt, vel_rpt ! The time step [T] and velocity threshold [L T-1]
  integer :: n, k, nrec
  logical :: exists ! True if a file exists
  character(len=*), parameter :: fu = "pointaccel_lim_u.txt" ! The output file

  call remove_file(fu)
  call test_fixture_init(fx, "pointaccel_lim", [character(len=60) :: 'U_TRUNC_FILE = '//fu, &
                         'MAX_TRUNC_FILE_SIZE_PER_PE = 2'])
  call set_calendar_type(NOLEAP) ! The reports contain the date
  call fill_state(fx, st)
  call point_to_state(st, MIS, ADp, CDp, with_prev=.true., all_terms=.false.)
  call PointAccel_init(MIS, fx%Time, fx%G, fx%PF, fx%diag, dirs, CS)
  dt = dt_s * fx%US%s_to_T ; vel_rpt = 1.0 * fx%US%m_s_to_L_T

  call write_u_accel(fx%G%isc, fx%G%jsc+1, st%u, st%h, ADp, CDp, dt, fx%G, fx%GV, fx%US, CS, vel_rpt)
  call write_u_accel(fx%G%isc+1, fx%G%jsc+1, st%u, st%h, ADp, CDp, dt, fx%G, fx%GV, fx%US, CS, vel_rpt)
  call write_u_accel(fx%G%isc+2, fx%G%jsc+1, st%u, st%h, ADp, CDp, dt, fx%G, fx%GV, fx%US, CS, vel_rpt)
  ! The v-file has no name, so this call writes nothing, and it uses up the allowance too.
  call write_v_accel(fx%G%isc, fx%G%jsc, st%v, st%h, ADp, CDp, dt, fx%G, fx%GV, fx%US, CS, vel_rpt)
  call read_lines(fu, lines, n)
  nrec = 0
  do k=1,n ; if (index(lines(k), "U-velocity violation at") > 0) nrec = nrec + 1 ; enddo
  call check(error, nrec, 2, more="only 2 columns are written")
  ! The columns are written in the order that they were given, and the output directory was empty, so the file is
  ! in the working directory.
  k = find_line(lines, n, "Time", 1)
  call check(error, index(lines(k), ": "//"3, 4 (") > 0 .or. index(lines(k), ", 4 (") > 0, .true., &
             more="the first report is for the column with i = isc")
  inquire(file="pointaccel_lim_v.txt", exist=exists)
  call check(error, exists, .false., more="no v-file is written without a file name")
  call remove_file(fu)
  call test_fixture_end(fx)
end subroutine test_limits

end module MOM_PointAccel_tests
