! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the full convective adjustment.
!!
!! The tests use the shared grid of the test fixture (flat 4 x 3 x 5 Cartesian) with a linear equation of state,
!! rho = 1000 - 0.2 T + 0.8 S, and layers that are all the same thickness.  With this equation of state, the density
!! change across an interface is -0.2 dT + 0.8 dS, and any column with a density that is not increasing downward is
!! unstable.  Convective adjustment mixes unstable regions until they are neutral, so that with equal layer thicknesses
!! a region that mixes completely has the mean temperature and salinity of the layers in it.  The mixing conserves
!! the heat and the salt, which are checked, and the adjusted columns must be stable, which is also checked.
module MOM_full_convection_tests

use MOM_EOS, only : EOS_type, EOS_init
use MOM_full_convection, only : full_convection
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real
use MOM_variables, only : thermo_var_ptrs
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

real, parameter :: layer_m = 20.0    !< The thickness of each layer, in m or the equivalent in kg m-2 [m]
real, parameter :: tol = 1.0e-11     !< The tolerance for the temperatures and salinities, which are of order 10
                                     !! [degC] or [ppt], and which mix with weights that sum to 1 [nondim]
character(len=60), parameter :: eos_lines(4) = [ character(len=60) :: 'EQN_OF_STATE = "LINEAR"', &
    'RHO_T0_S0 = 1000.0', 'DRHO_DT = -0.2', 'DRHO_DS = 0.8'] !< The parameters of the linear equation of state

contains

!> Collect the tests of the full convection
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("stable columns are unchanged", test_stable), &
    new_unittest("a fully unstable column mixes completely", test_unstable), &
    new_unittest("an unstable region mixes without disturbing the stable water", test_partial), &
    new_unittest("salinity that compensates is stable and that which does not is mixed", test_salinity), &
    new_unittest("smoothing and a surface pressure leave the answers stable and conservative", test_smoothing), &
    new_unittest("a column that is unstable at the bottom mixes upward", test_bottom_unstable), &
    new_unittest("a land point copies the properties", test_land), &
    new_unittest("every column of a family of profiles is made stable and conservative", test_sweep) ]
end subroutine collect_tests

! ----------------------------------------------------------------------------------------------------------------
!  Helpers
! ----------------------------------------------------------------------------------------------------------------

!> Set up the thermodynamic state of a column from lists of temperatures and salinities, and allocate the work arrays.
subroutine set_up(fx, EOS, h, tv, T_adj, S_adj, Tcol, Scol)
  type(test_fixture_type), intent(in)  :: fx !< The model setup, with the parameters of the test
  type(EOS_type), target,  intent(out) :: EOS !< The equation of state
  real, allocatable,       intent(out) :: h(:,:,:) !< The layer thicknesses [H ~> m or kg m-2]
  type(thermo_var_ptrs),   intent(out) :: tv !< The thermodynamic state
  real, allocatable,       intent(out) :: T_adj(:,:,:) !< The adjusted temperatures [C ~> degC]
  real, allocatable,       intent(out) :: S_adj(:,:,:) !< The adjusted salinities [S ~> ppt]
  real,                    intent(in)  :: Tcol(5) !< The temperatures of the layers in every column [degC]
  real,                    intent(in)  :: Scol(5) !< The salinities of the layers in every column [ppt]
  ! Local variables
  integer :: k, isd, ied, jsd, jed, nz

  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed ; nz = fx%GV%ke
  call EOS_init(fx%PF, EOS, fx%US)
  allocate(h(isd:ied,jsd:jed,nz), source=layer_m*fx%GV%m_to_H)
  allocate(T_adj(isd:ied,jsd:jed,nz), source=0.0)
  allocate(S_adj(isd:ied,jsd:jed,nz), source=0.0)
  allocate(tv%T(isd:ied,jsd:jed,nz), source=0.0)
  allocate(tv%S(isd:ied,jsd:jed,nz), source=0.0)
  do k=1,nz
    tv%T(:,:,k) = Tcol(k) * fx%US%degC_to_C
    tv%S(:,:,k) = Scol(k) * fx%US%ppt_to_S
  enddo
  tv%eqn_of_state => EOS
end subroutine set_up

!> Check that the adjusted state is statically stable, and has the same heat and salt as the initial state
subroutine check_stable_conservative(error, fx, h, tv, T_adj, S_adj)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), intent(in) :: fx !< The model setup
  real,                    intent(in) :: h(:,:,:) !< The layer thicknesses [H ~> m or kg m-2]
  type(thermo_var_ptrs),   intent(in) :: tv !< The initial thermodynamic state
  real,                    intent(in) :: T_adj(:,:,:) !< The adjusted temperatures [C ~> degC]
  real,                    intent(in) :: S_adj(:,:,:) !< The adjusted salinities [S ~> ppt]
  ! Local variables
  real :: drho ! The density change across an interface [kg m-3]
  integer :: i, j, k, is, ie, js, je, i1, j1

  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
  i1 = 0 ; j1 = 0 ! The arrays here have the same indices as the grid.
  do j=js,je ; do i=is,ie
    call check_real(error, sum(h(i-i1,j-j1,:) * T_adj(i-i1,j-j1,:)), sum(h(i-i1,j-j1,:) * tv%T(i-i1,j-j1,:)), &
                    thr=1.0e-11, rel=.true., more="the heat of the column is conserved")
    call check_real(error, sum(h(i-i1,j-j1,:) * S_adj(i-i1,j-j1,:)), sum(h(i-i1,j-j1,:) * tv%S(i-i1,j-j1,:)), &
                    thr=1.0e-11, rel=.true., more="the salt of the column is conserved")
    do k=2,fx%GV%ke
      drho = -0.2 * (T_adj(i-i1,j-j1,k) - T_adj(i-i1,j-j1,k-1)) * fx%US%C_to_degC + &
              0.8 * (S_adj(i-i1,j-j1,k) - S_adj(i-i1,j-j1,k-1)) * fx%US%S_to_ppt
      call check(error, drho >= -1.0e-9, more="the density does not decrease downward")
    enddo
  enddo ; enddo
end subroutine check_stable_conservative

! ----------------------------------------------------------------------------------------------------------------
!  Tests
! ----------------------------------------------------------------------------------------------------------------

!> A column with a temperature that decreases downward is stable, so the temperatures and salinities are unchanged.
subroutine test_stable(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable :: h(:,:,:), T_adj(:,:,:), S_adj(:,:,:) ! Thicknesses [H], and the adjusted temperature [C]
                         ! and salinity [S]
  real, pointer :: p_surf(:,:) => NULL() ! No surface pressure [R L2 T-2 ~> Pa]
  integer :: i, j, k

  call test_fixture_init(fx, "fc_stable", eos_lines)
  call set_up(fx, EOS, h, tv, T_adj, S_adj, [12.0, 10.0, 8.0, 6.0, 4.0], [35.0, 35.0, 35.0, 35.0, 35.0])
  call full_convection(fx%G, fx%GV, fx%US, h, tv, T_adj, S_adj, p_surf, 0.0, 0)
  do k=1,5 ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real(error, T_adj(i,j,k) * fx%US%C_to_degC, tv%T(i,j,k) * fx%US%C_to_degC, thr=tol, &
                    more="a stable temperature profile is unchanged [degC]")
    call check_real(error, S_adj(i,j,k) * fx%US%S_to_ppt, 35.0, thr=tol, more="a uniform salinity is unchanged [ppt]")
  enddo ; enddo ; enddo
  call test_fixture_end(fx)
end subroutine test_stable

!> A temperature that increases downward by 2 degC per layer, which with a uniform salinity is unstable at every
!! interface, mixes to the mean temperature of 6 degC.
subroutine test_unstable(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable :: h(:,:,:), T_adj(:,:,:), S_adj(:,:,:) ! Thicknesses [H], and the adjusted temperature [C]
                         ! and salinity [S]
  real, pointer :: p_surf(:,:) => NULL() ! No surface pressure [R L2 T-2 ~> Pa]
  integer :: i, j, k

  call test_fixture_init(fx, "fc_unstable", eos_lines)
  call set_up(fx, EOS, h, tv, T_adj, S_adj, [2.0, 4.0, 6.0, 8.0, 10.0], [35.0, 35.0, 35.0, 35.0, 35.0])
  call full_convection(fx%G, fx%GV, fx%US, h, tv, T_adj, S_adj, p_surf, 0.0, 0)
  do k=1,5 ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real(error, T_adj(i,j,k) * fx%US%C_to_degC, 6.0, thr=tol, &
                    more="an unstable column mixes to the mean temperature [degC]")
    call check_real(error, S_adj(i,j,k) * fx%US%S_to_ppt, 35.0, thr=tol, more="a uniform salinity is unchanged [ppt]")
  enddo ; enddo ; enddo
  call check_stable_conservative(error, fx, h, tv, T_adj, S_adj)
  call test_fixture_end(fx)
end subroutine test_unstable

!> The top two layers, at 3 and 5 degC, are unstable and mix to 4 degC, which is warmer than the layers below,
!! at 0, -1 and -2 degC, so those layers are not changed.
subroutine test_partial(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable :: h(:,:,:), T_adj(:,:,:), S_adj(:,:,:) ! Thicknesses [H], and the adjusted temperature [C]
                         ! and salinity [S]
  real, pointer :: p_surf(:,:) => NULL() ! No surface pressure [R L2 T-2 ~> Pa]
  real :: T_exp(5) ! The expected temperatures [degC]
  integer :: i, j, k

  call test_fixture_init(fx, "fc_partial", eos_lines)
  call set_up(fx, EOS, h, tv, T_adj, S_adj, [3.0, 5.0, 0.0, -1.0, -2.0], [35.0, 35.0, 35.0, 35.0, 35.0])
  T_exp = [4.0, 4.0, 0.0, -1.0, -2.0]
  call full_convection(fx%G, fx%GV, fx%US, h, tv, T_adj, S_adj, p_surf, 0.0, 0)
  do k=1,5 ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real(error, T_adj(i,j,k) * fx%US%C_to_degC, T_exp(k), thr=tol, more="the temperature [degC]")
  enddo ; enddo ; enddo
  call check_stable_conservative(error, fx, h, tv, T_adj, S_adj)
  call test_fixture_end(fx)
end subroutine test_partial

!> A temperature that increases downward by 2 degC and a salinity that increases by 1 ppt per layer gives a density
!! change of -0.2*2 + 0.8*1 = 0.4 kg m-3 per interface, which is stable.  If the salinity increases by only 0.25 ppt
!! per layer the density change is -0.4 + 0.2 = -0.2 kg m-3, which is unstable and mixes everything to a mean
!! temperature of 6 degC and a mean salinity of 35.5 ppt.
subroutine test_salinity(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable :: h(:,:,:), T_adj(:,:,:), S_adj(:,:,:) ! Thicknesses [H], and the adjusted temperature [C]
                         ! and salinity [S]
  real, pointer :: p_surf(:,:) => NULL() ! No surface pressure [R L2 T-2 ~> Pa]
  integer :: i, j, k

  call test_fixture_init(fx, "fc_salinity", eos_lines)
  call set_up(fx, EOS, h, tv, T_adj, S_adj, [2.0, 4.0, 6.0, 8.0, 10.0], [35.0, 36.0, 37.0, 38.0, 39.0])
  call full_convection(fx%G, fx%GV, fx%US, h, tv, T_adj, S_adj, p_surf, 0.0, 0)
  do k=1,5 ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real(error, T_adj(i,j,k) * fx%US%C_to_degC, tv%T(i,j,k) * fx%US%C_to_degC, thr=tol, &
                    more="a column that is stabilized by salinity keeps its temperature [degC]")
    call check_real(error, S_adj(i,j,k) * fx%US%S_to_ppt, tv%S(i,j,k) * fx%US%S_to_ppt, thr=tol, &
                    more="a column that is stabilized by salinity keeps its salinity [ppt]")
  enddo ; enddo ; enddo
  deallocate(h, T_adj, S_adj, tv%T, tv%S)

  call set_up(fx, EOS, h, tv, T_adj, S_adj, [2.0, 4.0, 6.0, 8.0, 10.0], [35.0, 35.25, 35.5, 35.75, 36.0])
  call full_convection(fx%G, fx%GV, fx%US, h, tv, T_adj, S_adj, p_surf, 0.0, 0)
  do k=1,5 ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real(error, T_adj(i,j,k) * fx%US%C_to_degC, 6.0, thr=tol, more="the mixed temperature [degC]")
    call check_real(error, S_adj(i,j,k) * fx%US%S_to_ppt, 35.5, thr=tol, more="the mixed salinity [ppt]")
  enddo ; enddo ; enddo
  call check_stable_conservative(error, fx, h, tv, T_adj, S_adj)
  call test_fixture_end(fx)
end subroutine test_salinity

!> With a smoothing diffusivity and a surface pressure, the stability is judged on slightly smoothed profiles, but
!! the clearly unstable column here is still mixed, and the heat and salt are conserved.
subroutine test_smoothing(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable :: h(:,:,:), T_adj(:,:,:), S_adj(:,:,:) ! Thicknesses [H], and the adjusted temperature [C]
                         ! and salinity [S]
  real, pointer :: p_surf(:,:) => NULL() ! The surface pressure [R L2 T-2 ~> Pa]
  real :: Kddt ! A smoothing diffusivity times a time step [H Z ~> m2 or kg m-1]
  integer :: i, j, k

  call test_fixture_init(fx, "fc_smoothing", eos_lines)
  call set_up(fx, EOS, h, tv, T_adj, S_adj, [2.0, 4.0, 6.0, 8.0, 10.0], [35.0, 35.0, 35.0, 35.0, 35.0])
  allocate(p_surf(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=1.0e5*fx%US%kg_m3_to_R*fx%US%m_s_to_L_T**2)
  Kddt = (1.0e-3 * 3600.0) * (fx%GV%m_to_H * fx%US%m_to_Z)
  call full_convection(fx%G, fx%GV, fx%US, h, tv, T_adj, S_adj, p_surf, Kddt, 0)
  do k=1,5 ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real(error, T_adj(i,j,k) * fx%US%C_to_degC, 6.0, thr=1.0e-8, &
                    more="the unstable column still mixes to the mean temperature [degC]")
  enddo ; enddo ; enddo
  call check_stable_conservative(error, fx, h, tv, T_adj, S_adj)
  deallocate(p_surf)
  call test_fixture_end(fx)
end subroutine test_smoothing

!> Only the bottom two layers, at 4 and 10 degC, are unstable.  They mix to 7 degC, which is colder than the 12 degC
!! layer above them, so the rest of the column is stable and unchanged.
subroutine test_bottom_unstable(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable :: h(:,:,:), T_adj(:,:,:), S_adj(:,:,:) ! Thicknesses [H], and the adjusted temperature [C]
                         ! and salinity [S]
  real, pointer :: p_surf(:,:) => NULL() ! No surface pressure [R L2 T-2 ~> Pa]
  real :: T_exp(5) ! The expected temperatures [degC]
  integer :: i, j, k

  call test_fixture_init(fx, "fc_bottom", eos_lines)
  call set_up(fx, EOS, h, tv, T_adj, S_adj, [20.0, 16.0, 12.0, 4.0, 10.0], [35.0, 35.0, 35.0, 35.0, 35.0])
  ! The bottom two layers mix to 7 degC, which is colder than the 12 degC above it, so the column is then stable.
  T_exp = [20.0, 16.0, 12.0, 7.0, 7.0]
  call full_convection(fx%G, fx%GV, fx%US, h, tv, T_adj, S_adj, p_surf, 0.0, 0)
  do k=1,5 ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real(error, T_adj(i,j,k) * fx%US%C_to_degC, T_exp(k), thr=tol, more="the temperature [degC]")
  enddo ; enddo ; enddo
  call check_stable_conservative(error, fx, h, tv, T_adj, S_adj)
  call test_fixture_end(fx)
end subroutine test_bottom_unstable

!> A point that is masked as land gets the initial temperature and salinity unchanged.
subroutine test_land(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable :: h(:,:,:), T_adj(:,:,:), S_adj(:,:,:) ! Thicknesses [H], and the adjusted temperature [C]
                         ! and salinity [S]
  real, pointer :: p_surf(:,:) => NULL() ! No surface pressure [R L2 T-2 ~> Pa]
  real :: mask_save ! The mask at the point that is made land [nondim]
  integer :: k, is, js

  call test_fixture_init(fx, "fc_land", eos_lines)
  call set_up(fx, EOS, h, tv, T_adj, S_adj, [2.0, 4.0, 6.0, 8.0, 10.0], [35.0, 35.0, 35.0, 35.0, 35.0])
  is = fx%G%isc ; js = fx%G%jsc
  mask_save = fx%G%mask2dT(is,js) ; fx%G%mask2dT(is,js) = 0.0
  call full_convection(fx%G, fx%GV, fx%US, h, tv, T_adj, S_adj, p_surf, 0.0, 0)
  do k=1,5
    call check_real(error, T_adj(is,js,k) * fx%US%C_to_degC, tv%T(is,js,k) * fx%US%C_to_degC, thr=0.0, &
                    more="the temperature at a land point is copied [degC]")
    call check_real(error, T_adj(is+1,js,k) * fx%US%C_to_degC, 6.0, thr=tol, &
                    more="the adjacent ocean point is mixed [degC]")
  enddo
  fx%G%mask2dT(is,js) = mask_save
  call test_fixture_end(fx)
end subroutine test_land

!> Every column of a family of profiles, with three temperatures and two salinities for each of the five layers, is
!! made statically stable without changing its heat or salt.  The family contains columns in which the upward pass
!! over the interfaces finds interfaces that are unstable which the downward pass did not.
subroutine test_sweep(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable :: h(:,:,:), T_adj(:,:,:), S_adj(:,:,:) ! Thicknesses [H], and the adjusted temperature [C]
                         ! and salinity [S]
  real, pointer :: p_surf(:,:) => NULL() ! No surface pressure [R L2 T-2 ~> Pa]
  real :: Tcol(5), Scol(5) ! The temperatures [degC] and salinities [ppt] of a column
  integer :: n_T, n_S, k, m, d, nbad ! Indices of the profile, the digit of a layer, and the number of failures

  call test_fixture_init(fx, "fc_sweep", eos_lines)
  nbad = 0
  do n_T=0,3**5-1 ; do n_S=0,2**5-1
    m = n_T
    do k=1,5
      d = mod(m, 3) ; m = m / 3
      Tcol(k) = 8.0 + 4.0 * real(d)
      Scol(k) = 35.0 + 0.5 * real(iand(ishft(n_S, -(k-1)), 1))
    enddo
    call set_up(fx, EOS, h, tv, T_adj, S_adj, Tcol, Scol)
    call full_convection(fx%G, fx%GV, fx%US, h, tv, T_adj, S_adj, p_surf, 0.0, 0)
    ! Count the columns whose heat, salt or stability is wrong, as there are very many.
    nbad = nbad + count_bad_columns(fx, h, tv, T_adj, S_adj)
  enddo ; enddo
  call check(error, nbad, 0, more="no column of the family is unstable or fails to conserve its heat and salt")
  call test_fixture_end(fx)
end subroutine test_sweep

!> The number of columns of the adjusted state that are not statically stable, or whose heat or salt differ from
!! those of the initial state
integer function count_bad_columns(fx, h, tv, T_adj, S_adj)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  real,                    intent(in) :: h(:,:,:) !< The layer thicknesses [H ~> m or kg m-2]
  type(thermo_var_ptrs),   intent(in) :: tv !< The initial thermodynamic state
  real,                    intent(in) :: T_adj(:,:,:) !< The adjusted temperatures [C ~> degC]
  real,                    intent(in) :: S_adj(:,:,:) !< The adjusted salinities [S ~> ppt]
  ! Local variables
  real :: drho ! The density change across an interface [kg m-3]
  logical :: bad ! True if the column is wrong
  integer :: i, j, k

  count_bad_columns = 0
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    bad = abs(sum(h(i,j,:) * (T_adj(i,j,:) - tv%T(i,j,:)))) > 1.0e-11 * sum(h(i,j,:) * abs(tv%T(i,j,:)))
    if (abs(sum(h(i,j,:) * (S_adj(i,j,:) - tv%S(i,j,:)))) > 1.0e-11 * sum(h(i,j,:) * abs(tv%S(i,j,:)))) bad = .true.
    do k=2,fx%GV%ke
      drho = -0.2 * (T_adj(i,j,k) - T_adj(i,j,k-1)) * fx%US%C_to_degC + &
              0.8 * (S_adj(i,j,k) - S_adj(i,j,k-1)) * fx%US%S_to_ppt
      if (drho < -1.0e-9) bad = .true.
    enddo
    if (bad) count_bad_columns = count_bad_columns + 1
  enddo ; enddo
end function count_bad_columns

end module MOM_full_convection_tests
