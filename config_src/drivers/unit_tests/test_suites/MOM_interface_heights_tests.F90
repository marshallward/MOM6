! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the routines that convert between layer thicknesses and heights and that find interface heights.
!!
!! The tests use the shared grid of the test fixture (flat 4 x 3 x 5 Cartesian with a depth of 1000 m) with a linear
!! equation of state, rho = 1000 - 0.2 T + 0.8 S, which has a density that does not depend on pressure, so the
!! layers have constant densities.  Every layer starts with the same thickness, so that the columns are those
!! that can be worked out by hand.  The suite does not depend on whether the model is Boussinesq, and the
!! expected values come from the same physical relationships in either case: with the Boussinesq approximation,
!! the thickness units are the height in m, and otherwise they are masses per unit area, so the height of a layer is
!! its mass per unit area divided by its density.  All comparisons are in MKS units, so that when the
!! driver uses dimensional rescaling, the tests also verify that the rescaling is consistent.
module MOM_interface_heights_tests

use MOM_EOS, only : EOS_type, EOS_init
use MOM_interface_heights, only : find_eta, find_baroclinic_sealev, find_dz_for_eta, dz_to_thickness
use MOM_interface_heights, only : thickness_to_dz, dz_to_thickness_simple, calc_derived_thermo
use MOM_interface_heights, only : convert_MLD_to_ML_thickness, find_rho_bottom, find_col_avg_SpV, find_col_mass
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_test_fixture, only : shared_grid_copy, save_shared_grid, restore_shared_grid
use MOM_testdrive_utils, only : check, check_real
use MOM_variables, only : thermo_var_ptrs
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

real, parameter :: tol = 1.0e-11 !< The relative tolerance for comparisons of heights and masses [nondim]
character(len=60), parameter :: eos_lines(4) = [ character(len=60) :: 'EQN_OF_STATE = "LINEAR"', &
    'RHO_T0_S0 = 1000.0', 'DRHO_DT = -0.2', 'DRHO_DS = 0.8'] !< The parameters of the linear equation of state

!> The model state that the routines work on
type :: ih_state
  real, allocatable :: h(:,:,:)    !< Layer thicknesses [H ~> m or kg m-2]
  real, allocatable :: p_surf(:,:) !< The surface pressure [R L2 T-2 ~> Pa]
  real :: rho(5)                   !< The density of each layer [kg m-3]
  type(thermo_var_ptrs) :: tv      !< The thermodynamic state
  type(EOS_type) :: EOS            !< The equation of state
end type ih_state

contains

!> Collect the tests of the interface heights
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("find_dz_for_eta gives the layer heights", test_dz_for_eta), &
    new_unittest("find_eta of a resting column", test_eta_3d), &
    new_unittest("find_eta with a barotropic height dilates the column", test_eta_3d_bt), &
    new_unittest("find_eta of the free surface", test_eta_2d), &
    new_unittest("find_eta in layered mode with no equation of state", test_eta_layered), &
    new_unittest("dz_to_thickness inverts the layer heights", test_dz_to_thickness), &
    new_unittest("dz_to_thickness_simple conversions", test_dz_simple), &
    new_unittest("thickness_to_dz of a slice agrees with the 3-d version", test_thickness_to_dz), &
    new_unittest("calc_derived_thermo sets the layer specific volumes", test_derived_thermo), &
    new_unittest("find_col_avg_SpV is the thickness-weighted specific volume", test_col_avg_spv), &
    new_unittest("find_col_mass sums the layer masses", test_col_mass), &
    new_unittest("find_rho_bottom averages near the bottom", test_rho_bottom), &
    new_unittest("convert_MLD_to_ML_thickness", test_mld_to_thickness), &
    new_unittest("find_baroclinic_sealev", test_baroclinic_sealev) ]
end subroutine collect_tests

! ----------------------------------------------------------------------------------------------------------------
!  Helpers
! ----------------------------------------------------------------------------------------------------------------

!> The in situ density of the linear equation of state [kg m-3]
real function rho_lin(T, S)
  real, intent(in) :: T !< The temperature [degC]
  real, intent(in) :: S !< The salinity [ppt]

  rho_lin = 1000.0 - 0.2*T + 0.8*S
end function rho_lin

!> The height change across a layer [m] of the given nominal thickness, which is in m with the Boussinesq
!! approximation, and the same amount of the units (mass per unit area) as the thickness units otherwise
real function dz_mks(fx, hm, rho)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  real,                    intent(in) :: hm !< The thickness in the units of h, divided by the factor for m [m]
  real,                    intent(in) :: rho !< The density of the layer [kg m-3]

  if (fx%GV%Boussinesq) then
    dz_mks = hm
  else
    dz_mks = (hm * fx%GV%m_to_H * fx%GV%H_to_kg_m2) / rho
  endif
end function dz_mks

!> Allocate the model state with layers that have thickness hm (in m) and temperatures and salinities that give each
!! a different density.
subroutine set_up_state(fx, st, hm, with_eos)
  type(test_fixture_type), intent(in)  :: fx !< The model setup, with the parameters of the test
  type(ih_state), target,  intent(out) :: st !< The state, which is allocated here
  real,                    intent(in)  :: hm !< The thickness of each layer in the units of m [m]
  logical, optional,       intent(in)  :: with_eos !< If false, there is no equation of state.  The default is true.
  ! Local variables
  real :: Tk, Sk ! The temperature [degC] and salinity [ppt] of a layer
  integer :: k, isd, ied, jsd, jed, nz

  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed ; nz = fx%GV%ke
  call EOS_init(fx%PF, st%EOS, fx%US)
  allocate(st%h(isd:ied,jsd:jed,nz), source=hm*fx%GV%m_to_H)
  allocate(st%p_surf(isd:ied,jsd:jed), source=0.0)
  allocate(st%tv%T(isd:ied,jsd:jed,nz), source=0.0)
  allocate(st%tv%S(isd:ied,jsd:jed,nz), source=0.0)
  do k=1,nz
    Tk = 20.0 - 3.0*real(k) ; Sk = 34.0 + 0.25*real(k)
    st%rho(k) = rho_lin(Tk, Sk)
    st%tv%T(:,:,k) = Tk * fx%US%degC_to_C
    st%tv%S(:,:,k) = Sk * fx%US%ppt_to_S
  enddo
  if (.not.present(with_eos)) then
    st%tv%eqn_of_state => st%EOS
  elseif (with_eos) then
    st%tv%eqn_of_state => st%EOS
  endif
end subroutine set_up_state

!> Release the arrays of the state that are pointed to by its thermodynamic variables
subroutine clean_up_state(st)
  type(ih_state), intent(inout) :: st !< The state

  deallocate(st%tv%T, st%tv%S)
  if (allocated(st%tv%SpV_avg)) deallocate(st%tv%SpV_avg)
end subroutine clean_up_state

!> Set the target layer densities, which are otherwise zero, to 1025 plus 1 kg m-3 per layer.  A test that calls this
!! takes a copy of the shared grids with save_shared_grid first, and restores them when it is done.
subroutine set_Rlay(fx)
  type(test_fixture_type), intent(inout) :: fx !< The model setup
  ! Local variables
  integer :: k

  do k=1,5 ; fx%GV%Rlay(k) = (1025.0 + real(k)) * fx%US%kg_m3_to_R ; enddo
end subroutine set_Rlay

! ----------------------------------------------------------------------------------------------------------------
!  Tests
! ----------------------------------------------------------------------------------------------------------------

!> The layer height is the thickness with the Boussinesq approximation, and the mass per unit area over the density
!! otherwise, including when there is a surface pressure.
subroutine test_dz_for_eta(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(ih_state), target :: st ! The state
  real, allocatable :: dz(:,:,:) ! The layer heights [Z ~> m]
  type(shared_grid_copy) :: gcopy ! The copy of the shared grids that is restored at the end
  integer :: i, j, k, is, js

  call test_fixture_init(fx, "ih_dz_for_eta", eos_lines)
  call set_up_state(fx, st, 20.0)
  is = fx%G%isc ; js = fx%G%jsc
  allocate(dz(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5), source=0.0)
  call find_dz_for_eta(st%h, st%tv, fx%G, fx%GV, fx%US, dz)
  do k=1,5 ; do j=js,fx%G%jec ; do i=is,fx%G%iec
    call check_real(error, dz(i,j,k) * fx%US%Z_to_m, dz_mks(fx, 20.0, st%rho(k)), thr=tol, rel=.true., &
                    more="the layer height [m]")
  enddo ; enddo ; enddo
  ! The linear equation of state does not depend on pressure, so a surface pressure changes nothing.
  st%p_surf(:,:) = 3.0e5 * fx%US%Pa_to_RL2_T2
  st%tv%p_surf => st%p_surf
  dz(:,:,:) = 0.0
  call find_dz_for_eta(st%h, st%tv, fx%G, fx%GV, fx%US, dz, halo_size=1)
  do k=1,5
    call check_real(error, dz(is-1,js,k) * fx%US%Z_to_m, dz_mks(fx, 20.0, st%rho(k)), thr=tol, rel=.true., &
                    more="the layer height with a surface pressure and a halo [m]")
  enddo
  nullify(st%tv%p_surf)
  if (.not.fx%GV%Boussinesq) then
    ! Without an equation of state, the layer heights come from the target layer densities.
    call save_shared_grid(fx, gcopy)
    call set_Rlay(fx)
    nullify(st%tv%eqn_of_state)
    call find_dz_for_eta(st%h, st%tv, fx%G, fx%GV, fx%US, dz)
    do k=1,5
      call check_real(error, dz(is,js,k) * fx%US%Z_to_m, dz_mks(fx, 20.0, 1025.0+real(k)), thr=tol, rel=.true., &
                      more="the layer height from the target density [m]")
    enddo
    call restore_shared_grid(fx, gcopy)
  endif
  call clean_up_state(st)
  call test_fixture_end(fx)
end subroutine test_dz_for_eta

!> The interface heights of a column that is resting on the bottom at -1000 m are the bottom plus the
!! cumulative layer heights, with the reference height offset applied to the bottom.
subroutine test_eta_3d(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(ih_state), target :: st ! The state
  real, allocatable :: eta(:,:,:) ! The interface heights [Z ~> m]
  real :: eta_exp ! The expected interface height [m]
  integer :: i, j, k, is, js

  call test_fixture_init(fx, "ih_eta_3d", eos_lines)
  call set_up_state(fx, st, 20.0)
  is = fx%G%isc ; js = fx%G%jsc
  allocate(eta(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 6), source=0.0)
  call find_eta(st%h, st%tv, fx%G, fx%GV, fx%US, eta)
  do j=js,fx%G%jec ; do i=is,fx%G%iec
    eta_exp = -1000.0
    call check_real(error, eta(i,j,6) * fx%US%Z_to_m, eta_exp, thr=tol, rel=.true., more="the bottom is at -1000 m")
    do k=5,1,-1
      eta_exp = eta_exp + dz_mks(fx, 20.0, st%rho(k))
      call check_real(error, eta(i,j,k) * fx%US%Z_to_m, eta_exp, thr=tol, rel=.true., &
                      more="the interface height is the bottom plus the cumulative layer heights [m]")
    enddo
  enddo ; enddo
  ! A reference height offset lowers the bottom by 5 m, and a halo extends the calculation.
  eta(:,:,:) = 0.0
  call find_eta(st%h, st%tv, fx%G, fx%GV, fx%US, eta, halo_size=1, dZref=5.0*fx%US%m_to_Z)
  call check_real(error, eta(is-1,js+1,6) * fx%US%Z_to_m, -1005.0, thr=tol, rel=.true., &
                  more="the bottom is offset by dZref and the halo is set [m]")
  call check_real(error, (eta(is,js,1) - eta(is,js,6)) * fx%US%Z_to_m, &
                  sum([(dz_mks(fx, 20.0, st%rho(k)), k=1,5)]), thr=tol, rel=.true., &
                  more="the total column height does not depend on dZref [m]")
  call clean_up_state(st)
  call test_fixture_end(fx)
end subroutine test_eta_3d

!> The barotropic free surface height is used to dilate the column, in height units with the Boussinesq
!! approximation and as a mass per unit area otherwise.  Dilating by a factor of 1.1 gives a column that is 10 percent
!! thicker, with the bottom fixed.
subroutine test_eta_3d_bt(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(ih_state), target :: st ! The state
  real, allocatable :: eta(:,:,:), eta0(:,:,:), eta_bt(:,:) ! The interface heights [Z ~> m], the undilated heights
                         ! [Z ~> m] and the barotropic free surface height or mass [H ~> m or kg m-2]
  real :: htot ! The total thickness of the column [H ~> m or kg m-2]
  real :: dil ! The dilation of the column [nondim]
  integer :: k, is, js

  call test_fixture_init(fx, "ih_eta_bt", eos_lines)
  call set_up_state(fx, st, 20.0)
  is = fx%G%isc ; js = fx%G%jsc
  allocate(eta(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 6), source=0.0)
  allocate(eta0(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 6), source=0.0)
  allocate(eta_bt(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.0)
  call find_eta(st%h, st%tv, fx%G, fx%GV, fx%US, eta0)
  htot = sum(st%h(is,js,:))
  if (fx%GV%Boussinesq) then
    ! The free surface is at the height of the top of the column plus 10 percent of the column thickness
    eta_bt(:,:) = (eta0(is,js,1) + 1.1*(eta0(is,js,1) - eta0(is,js,6)) - (eta0(is,js,1) - eta0(is,js,6)) ) &
                  * fx%GV%Z_to_H
    dil = (eta_bt(is,js) * fx%GV%H_to_Z + 1000.0*fx%US%m_to_Z) / (eta0(is,js,1) + 1000.0*fx%US%m_to_Z)
  else
    eta_bt(:,:) = 1.1 * htot
    dil = 1.1
  endif
  call find_eta(st%h, st%tv, fx%G, fx%GV, fx%US, eta, eta_bt=eta_bt)
  call check_real(error, eta(is,js,6) * fx%US%Z_to_m, -1000.0, thr=tol, rel=.true., more="the bottom does not move [m]")
  do k=1,5
    call check_real(error, (eta(is,js,k) + 1000.0*fx%US%m_to_Z) * fx%US%Z_to_m, &
                    dil * (eta0(is,js,k) + 1000.0*fx%US%m_to_Z) * fx%US%Z_to_m, thr=tol, rel=.true., &
                    more="the height above the bottom is dilated [m]")
  enddo
  if (.not.fx%GV%Boussinesq) call check_real(error, (eta(is,js,1) + 1000.0*fx%US%m_to_Z) * fx%US%Z_to_m, &
        1.1 * (eta0(is,js,1) + 1000.0*fx%US%m_to_Z) * fx%US%Z_to_m, thr=1.0e-9, rel=.true., &
        more="the column is 10 percent thicker [m]")
  call clean_up_state(st)
  call test_fixture_end(fx)
end subroutine test_eta_3d_bt

!> The free surface height is the top interface height of the full calculation, and with a barotropic free surface
!! height in the Boussinesq mode it is that height less the reference height offset.
subroutine test_eta_2d(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(ih_state), target :: st ! The state
  real, allocatable :: eta3(:,:,:), eta2(:,:), eta_bt(:,:) ! The 3-d interface heights [Z ~> m], the free surface
                         ! height [Z ~> m] and the barotropic free surface height or mass [H ~> m or kg m-2]
  integer :: is, js

  call test_fixture_init(fx, "ih_eta_2d", eos_lines)
  call set_up_state(fx, st, 20.0)
  is = fx%G%isc ; js = fx%G%jsc
  allocate(eta3(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 6), source=0.0)
  allocate(eta2(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.0)
  allocate(eta_bt(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.0)
  call find_eta(st%h, st%tv, fx%G, fx%GV, fx%US, eta3)
  call find_eta(st%h, st%tv, fx%G, fx%GV, fx%US, eta2)
  call check_real(error, eta2(is,js) * fx%US%Z_to_m, eta3(is,js,1) * fx%US%Z_to_m, thr=tol, rel=.true., &
                  more="the free surface is the top interface [m]")
  eta2(:,:) = 0.0
  call find_eta(st%h, st%tv, fx%G, fx%GV, fx%US, eta2, halo_size=1, dZref=5.0*fx%US%m_to_Z)
  call check_real(error, eta2(is-1,js) * fx%US%Z_to_m, (eta3(is,js,1) * fx%US%Z_to_m) - 5.0, thr=tol, rel=.true., &
                  more="the free surface is offset by dZref and the halo is set [m]")
  ! The free surface is raised by 10 percent of the column in the barotropic solution.
  if (fx%GV%Boussinesq) then
    eta_bt(:,:) = 1.5 * fx%GV%Z_to_H * fx%US%m_to_Z
    call find_eta(st%h, st%tv, fx%G, fx%GV, fx%US, eta2, eta_bt=eta_bt, dZref=5.0*fx%US%m_to_Z)
    call check_real(error, eta2(is,js) * fx%US%Z_to_m, 1.5 - 5.0, thr=tol, more="the barotropic surface height [m]")
  else
    eta_bt(:,:) = 1.1 * sum(st%h(is,js,:))
    call find_eta(st%h, st%tv, fx%G, fx%GV, fx%US, eta2, eta_bt=eta_bt)
    call check_real(error, (eta2(is,js) + 1000.0*fx%US%m_to_Z) * fx%US%Z_to_m, &
                    1.1 * (eta3(is,js,1) + 1000.0*fx%US%m_to_Z) * fx%US%Z_to_m, thr=1.0e-9, rel=.true., &
                    more="the free surface height from a barotropic mass is dilated [m]")
  endif
  call clean_up_state(st)
  call test_fixture_end(fx)
end subroutine test_eta_2d

!> Without an equation of state, the layers have their target densities, and the heights are the thicknesses divided by
!! those densities when the Boussinesq approximation is not used.
subroutine test_eta_layered(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(ih_state), target :: st ! The state
  real, allocatable :: eta(:,:,:) ! The interface heights [Z ~> m]
  type(shared_grid_copy) :: gcopy ! The copy of the shared grids that is restored at the end
  real :: eta_exp ! The expected interface height [m]
  integer :: k, is, js

  call test_fixture_init(fx, "ih_eta_layered")
  call set_up_state(fx, st, 20.0, with_eos=.false.)
  call save_shared_grid(fx, gcopy)
  call set_Rlay(fx)
  is = fx%G%isc ; js = fx%G%jsc
  allocate(eta(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 6), source=0.0)
  call find_eta(st%h, st%tv, fx%G, fx%GV, fx%US, eta)
  eta_exp = -1000.0
  do k=5,1,-1
    eta_exp = eta_exp + dz_mks(fx, 20.0, 1025.0 + real(k))
    call check_real(error, eta(is,js,k) * fx%US%Z_to_m, eta_exp, thr=tol, rel=.true., &
                    more="the interface height from the target densities [m]")
  enddo
  call restore_shared_grid(fx, gcopy)
  call clean_up_state(st)
  call test_fixture_end(fx)
end subroutine test_eta_layered

!> Converting the heights of the layers to thicknesses gives back the thicknesses that were used to find the heights,
!! including when there is a surface pressure, and when the water is not in the form of an equation of state.
subroutine test_dz_to_thickness(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(ih_state), target :: st ! The state
  real, allocatable :: dz(:,:,:), h2(:,:,:) ! The layer heights [Z ~> m] and the recovered thicknesses
                         ! [H ~> m or kg m-2]
  type(shared_grid_copy) :: gcopy ! The copy of the shared grids that is restored at the end
  integer :: k, is, js

  call test_fixture_init(fx, "ih_dz_to_h", eos_lines)
  call set_up_state(fx, st, 20.0)
  is = fx%G%isc ; js = fx%G%jsc
  allocate(dz(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5), source=0.0)
  allocate(h2(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5), source=0.0)
  call find_dz_for_eta(st%h, st%tv, fx%G, fx%GV, fx%US, dz)
  call dz_to_thickness(dz, st%tv, h2, fx%G, fx%GV, fx%US)
  do k=1,5
    call check_real(error, h2(is,js,k) * fx%GV%H_to_MKS, st%h(is,js,k) * fx%GV%H_to_MKS, thr=1.0e-9, rel=.true., &
                    more="the thickness recovered from the height with the thermodynamic state")
  enddo
  ! The EOS version with a surface pressure and a halo
  st%p_surf(:,:) = 3.0e5 * fx%US%Pa_to_RL2_T2
  st%tv%p_surf => st%p_surf
  h2(:,:,:) = 0.0
  call find_dz_for_eta(st%h, st%tv, fx%G, fx%GV, fx%US, dz, halo_size=1)
  call dz_to_thickness(dz, st%tv, h2, fx%G, fx%GV, fx%US)
  do k=1,5
    call check_real(error, h2(is,js,k) * fx%GV%H_to_MKS, st%h(is,js,k) * fx%GV%H_to_MKS, thr=1.0e-9, rel=.true., &
                    more="the thickness recovered with a surface pressure")
  enddo
  ! NOTE: A halo is only checked with the Boussinesq approximation, because the iteration in dz_to_thickness_EOS uses
  ! a geopotential height from int_specific_vol_dp that is not calculated in the halo.
  if (fx%GV%Boussinesq) then
    h2(:,:,:) = 0.0
    call dz_to_thickness(dz, st%tv, h2, fx%G, fx%GV, fx%US, halo_size=1)
    call check_real(error, h2(is-1,js,3) * fx%GV%H_to_MKS, st%h(is,js,3) * fx%GV%H_to_MKS, thr=1.0e-9, rel=.true., &
                    more="the thickness recovered in the halo")
  endif
  nullify(st%tv%p_surf)
  ! The call that is explicit about the temperature, salinity and equation of state
  h2(:,:,:) = 0.0
  call dz_to_thickness(dz, st%tv%T, st%tv%S, st%EOS, h2, fx%G, fx%GV, fx%US)
  do k=1,5
    call check_real(error, h2(is,js,k) * fx%GV%H_to_MKS, st%h(is,js,k) * fx%GV%H_to_MKS, thr=1.0e-9, rel=.true., &
                    more="the thickness recovered with the equation of state arguments")
  enddo
  ! Without an equation of state, the thicknesses come from the target densities in the non-Boussinesq case.
  nullify(st%tv%eqn_of_state)
  call save_shared_grid(fx, gcopy)
  call set_Rlay(fx)
  dz(:,:,:) = 20.0 * fx%US%m_to_Z
  call dz_to_thickness(dz, st%tv, h2, fx%G, fx%GV, fx%US)
  do k=1,5
    if (fx%GV%Boussinesq) then
      call check_real(error, h2(is,js,k) * fx%GV%H_to_MKS, 20.0 * fx%GV%m_to_H * fx%GV%H_to_MKS, thr=tol, rel=.true., &
                      more="the thickness is the height with the Boussinesq approximation")
    else
      call check_real(error, h2(is,js,k) * fx%GV%H_to_MKS, 20.0 * (1025.0 + real(k)), thr=tol, rel=.true., &
                      more="the thickness is the height times the target density [kg m-2]")
    endif
  enddo
  call restore_shared_grid(fx, gcopy)
  call clean_up_state(st)
  call test_fixture_end(fx)
end subroutine test_dz_to_thickness

!> The simple conversions are the Boussinesq conversion, or a constant factor, or the target density in layer mode.
subroutine test_dz_simple(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  real, allocatable :: dz(:,:,:), h(:,:,:) ! The layer heights [Z ~> m] and thicknesses [H ~> m or kg m-2]
  type(shared_grid_copy) :: gcopy ! The copy of the shared grids that is restored at the end
  integer :: k, is, js

  call test_fixture_init(fx, "ih_dz_simple")
  is = fx%G%isc ; js = fx%G%jsc
  allocate(dz(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5), source=20.0*fx%US%m_to_Z)
  allocate(h(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5), source=0.0)
  call dz_to_thickness_simple(dz, h, fx%G, fx%GV, fx%US)
  call check_real(error, h(is,js,3) / fx%GV%m_to_H, 20.0, thr=tol, rel=.true., &
                  more="the simple conversion is a constant factor [m]")
  h(:,:,:) = 0.0
  call dz_to_thickness_simple(dz, h, fx%G, fx%GV, fx%US, halo_size=1)
  call check_real(error, h(is-1,js-1,5) / fx%GV%m_to_H, 20.0, thr=tol, rel=.true., &
                  more="the simple conversion fills the halo [m]")
  call save_shared_grid(fx, gcopy)
  call set_Rlay(fx)
  h(:,:,:) = 0.0
  call dz_to_thickness_simple(dz, h, fx%G, fx%GV, fx%US, layer_mode=.true.)
  do k=1,5
    if (fx%GV%Boussinesq) then
      call check_real(error, h(is,js,k) / fx%GV%m_to_H, 20.0, thr=tol, rel=.true., &
                      more="the layered conversion is the Boussinesq conversion [m]")
    else
      call check_real(error, h(is,js,k) * fx%GV%H_to_MKS, 20.0 * (1025.0 + real(k)), thr=tol, rel=.true., &
                      more="the layered conversion multiplies by the target density [kg m-2]")
    endif
  enddo
  call restore_shared_grid(fx, gcopy)
  call test_fixture_end(fx)
end subroutine test_dz_simple

!> The 2-d slice of the conversion from thickness to height is the same as the 3-d conversion, and for the
!! Boussinesq approximation, or if there is no specific volume array, it is the thickness times H_to_Z, while otherwise
!! it is the thickness times the specific volume of the layer.
subroutine test_thickness_to_dz(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(ih_state), target :: st ! The state
  real, allocatable :: dz3(:,:,:), dz2(:,:) ! The layer heights, in 3-d and for a slice [Z ~> m]
  integer :: k, is, js

  call test_fixture_init(fx, "ih_h_to_dz", eos_lines)
  call set_up_state(fx, st, 20.0)
  is = fx%G%isc ; js = fx%G%jsc
  allocate(dz3(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5), source=0.0)
  allocate(dz2(fx%G%isd:fx%G%ied, 5), source=0.0)
  ! Without a specific volume array, the conversion is by H_to_Z.
  call thickness_to_dz(st%h, st%tv, dz3, fx%G, fx%GV, fx%US)
  call thickness_to_dz(st%h, st%tv, dz2, js, fx%G, fx%GV)
  do k=1,5
    call check_real(error, dz3(is,js,k) * fx%US%Z_to_m, st%h(is,js,k) * fx%GV%H_to_Z * fx%US%Z_to_m, thr=tol, &
                    rel=.true., more="without a specific volume the height is the thickness times H_to_Z [m]")
    call check_real(error, dz2(is,k) * fx%US%Z_to_m, dz3(is,js,k) * fx%US%Z_to_m, thr=0.0, &
                    more="the slice has the same heights without a specific volume [m]")
  enddo
  ! With the specific volumes, the heights are those of the equation of state, in non-Boussinesq mode.
  allocate(st%tv%SpV_avg(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5), source=0.0)
  st%tv%valid_SpV_halo = -1
  call calc_derived_thermo(st%tv, st%h, fx%G, fx%GV, fx%US, halo=1)
  dz3(:,:,:) = 0.0 ; dz2(:,:) = 0.0
  call thickness_to_dz(st%h, st%tv, dz3, fx%G, fx%GV, fx%US, halo_size=1)
  call thickness_to_dz(st%h, st%tv, dz2, js, fx%G, fx%GV, halo_size=1)
  do k=1,5
    call check_real(error, dz3(is-1,js,k) * fx%US%Z_to_m, dz_mks(fx, 20.0, st%rho(k)), thr=tol, rel=.true., &
                    more="the height with the layer specific volumes [m]")
    call check_real(error, dz2(is-1,k) * fx%US%Z_to_m, dz3(is-1,js,k) * fx%US%Z_to_m, thr=0.0, &
                    more="the slice has the same heights with the specific volumes [m]")
  enddo
  call clean_up_state(st)
  call test_fixture_end(fx)
end subroutine test_thickness_to_dz

!> The layer specific volumes are the inverse of the layer densities with an equation of state, and the inverse of the
!! target densities without one.
subroutine test_derived_thermo(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(ih_state), target :: st ! The state
  type(shared_grid_copy) :: gcopy ! The copy of the shared grids that is restored at the end
  integer :: k, is, js

  call test_fixture_init(fx, "ih_derived", eos_lines)
  call set_up_state(fx, st, 20.0)
  is = fx%G%isc ; js = fx%G%jsc
  ! Nothing is done if there is no specific volume array.
  call calc_derived_thermo(st%tv, st%h, fx%G, fx%GV, fx%US)
  call check(error, st%tv%valid_SpV_halo <= 0, more="no halo is marked as valid if there is no array")
  allocate(st%tv%SpV_avg(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5), source=0.0)
  st%tv%valid_SpV_halo = -1
  call calc_derived_thermo(st%tv, st%h, fx%G, fx%GV, fx%US, halo=1, debug=.true.)
  call check(error, st%tv%valid_SpV_halo == 1, more="the valid halo is recorded")
  do k=1,5
    call check_real(error, st%tv%SpV_avg(is-1,js,k) * fx%US%kg_m3_to_R, 1.0/st%rho(k), thr=tol, rel=.true., &
                    more="the layer specific volume is the inverse of the density [m3 kg-1]")
  enddo
  ! With a surface pressure
  st%p_surf(:,:) = 3.0e5 * fx%US%Pa_to_RL2_T2
  st%tv%p_surf => st%p_surf
  st%tv%SpV_avg(:,:,:) = 0.0
  call calc_derived_thermo(st%tv, st%h, fx%G, fx%GV, fx%US)
  call check_real(error, st%tv%SpV_avg(is,js,5) * fx%US%kg_m3_to_R, 1.0/st%rho(5), thr=tol, rel=.true., &
                  more="the layer specific volume with a surface pressure [m3 kg-1]")
  nullify(st%tv%p_surf)
  ! Without an equation of state
  nullify(st%tv%eqn_of_state)
  call save_shared_grid(fx, gcopy)
  call set_Rlay(fx)
  call calc_derived_thermo(st%tv, st%h, fx%G, fx%GV, fx%US, halo=2)
  do k=1,5
    call check_real(error, st%tv%SpV_avg(is-2,js,k) * fx%US%kg_m3_to_R, 1.0/(1025.0 + real(k)), thr=tol, rel=.true., &
                    more="the layer specific volume from the target density [m3 kg-1]")
  enddo
  call check(error, st%tv%valid_SpV_halo == 2, more="the valid halo is recorded without an equation of state")
  call restore_shared_grid(fx, gcopy)
  call clean_up_state(st)
  call test_fixture_end(fx)
end subroutine test_derived_thermo

!> The column average specific volume is 1/Rho0 with the Boussinesq approximation, and the thickness weighted mean of
!! the layer specific volumes (from the layer densities or from the target densities) otherwise.  The layers have
!! thicknesses of 10, 20, 20, 20 and 30 m so the weights are not uniform.
subroutine test_col_avg_spv(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(ih_state), target :: st ! The state
  real, allocatable :: SpV(:,:) ! The column average specific volume [R-1 ~> m3 kg-1]
  type(shared_grid_copy) :: gcopy ! The copy of the shared grids that is restored at the end
  real :: w(5), SpV_exp, SpV_lay_exp ! The layer thickness weights [nondim], and the expected column average specific
                         ! volumes from the layer densities and the target densities [m3 kg-1]
  integer :: k, is, js

  call test_fixture_init(fx, "ih_col_spv", eos_lines)
  call set_up_state(fx, st, 20.0)
  is = fx%G%isc ; js = fx%G%jsc
  st%h(:,:,1) = 10.0 * fx%GV%m_to_H ; st%h(:,:,5) = 30.0 * fx%GV%m_to_H
  w(:) = [10.0, 20.0, 20.0, 20.0, 30.0] / 100.0
  SpV_exp = sum([(w(k) / st%rho(k), k=1,5)])
  SpV_lay_exp = sum([(w(k) / (1025.0 + real(k)), k=1,5)])
  allocate(SpV(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.0)
  call save_shared_grid(fx, gcopy)
  call set_Rlay(fx)
  if (fx%GV%Boussinesq) then
    call find_col_avg_SpV(st%h, SpV, st%tv, fx%G, fx%GV, fx%US, halo_size=1)
    call check_real(error, SpV(is-1,js) * fx%US%kg_m3_to_R, &
                    1.0 / (fx%GV%Rho0 * fx%US%R_to_kg_m3), thr=tol, rel=.true., &
                    more="the Boussinesq column average specific volume is 1 / Rho0 [m3 kg-1]")
  else
    ! Without a specific volume array, the target densities are used.
    call find_col_avg_SpV(st%h, SpV, st%tv, fx%G, fx%GV, fx%US)
    call check_real(error, SpV(is,js) * fx%US%kg_m3_to_R, SpV_lay_exp, thr=tol, rel=.true., &
                    more="the column average specific volume from the target densities [m3 kg-1]")
    allocate(st%tv%SpV_avg(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5), source=0.0)
    st%tv%valid_SpV_halo = -1
    call calc_derived_thermo(st%tv, st%h, fx%G, fx%GV, fx%US, halo=1)
    SpV(:,:) = 0.0
    call find_col_avg_SpV(st%h, SpV, st%tv, fx%G, fx%GV, fx%US, halo_size=1)
    call check_real(error, SpV(is-1,js) * fx%US%kg_m3_to_R, SpV_exp, thr=tol, rel=.true., &
                    more="the column average specific volume from the layer densities [m3 kg-1]")
  endif
  call restore_shared_grid(fx, gcopy)
  call clean_up_state(st)
  call test_fixture_end(fx)
end subroutine test_col_avg_spv

!> The column mass is the sum of the density times the layer heights with the Boussinesq approximation, and the
!! sum of the thicknesses otherwise, and the bottom pressure is g times the mass plus the surface pressure.
subroutine test_col_mass(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(ih_state), target :: st ! The state
  real, allocatable :: mass(:,:), p_bot(:,:) ! The column mass [R Z ~> kg m-2] and bottom pressure [R L2 T-2 ~> Pa]
  real, pointer :: p_surf(:,:) => NULL() ! The surface pressure [R L2 T-2 ~> Pa]
  real, pointer :: no_p_surf(:,:) => NULL() ! A null surface pressure pointer [R L2 T-2 ~> Pa]
  type(shared_grid_copy) :: gcopy ! The copy of the shared grids that is restored at the end
  real :: mass_exp, g ! The expected mass of the column [kg m-2], and the gravitational acceleration [m s-2]
  integer :: k, is, js

  call test_fixture_init(fx, "ih_col_mass", eos_lines)
  call set_up_state(fx, st, 20.0)
  is = fx%G%isc ; js = fx%G%jsc
  g = fx%GV%g_Earth * (fx%US%L_to_m**2 * fx%US%s_to_T**2 / fx%US%Z_to_m)
  allocate(mass(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.0)
  allocate(p_bot(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.0)
  allocate(p_surf(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=2.0e5*fx%US%Pa_to_RL2_T2)
  if (fx%GV%Boussinesq) then
    mass_exp = 20.0 * sum(st%rho)
  else
    mass_exp = 5.0 * 20.0 * fx%GV%m_to_H * fx%GV%H_to_kg_m2
  endif
  call find_col_mass(st%h, st%tv, fx%G, fx%GV, fx%US, mass)
  call check_real(error, mass(is,js) * fx%US%RZ_to_kg_m2, mass_exp, thr=1.0e-9, rel=.true., &
                  more="the column mass [kg m-2]")
  ! NOTE: p_surf is passed as a null pointer here because find_col_mass dereferences an absent p_surf if p_bot is given.
  call find_col_mass(st%h, st%tv, fx%G, fx%GV, fx%US, mass, p_bot=p_bot, p_surf=no_p_surf)
  call check_real(error, p_bot(is,js) * fx%US%RL2_T2_to_Pa, g * mass_exp, thr=1.0e-9, rel=.true., &
                  more="the bottom pressure is g times the mass [Pa]")
  call find_col_mass(st%h, st%tv, fx%G, fx%GV, fx%US, mass, p_bot=p_bot, p_surf=p_surf)
  call check_real(error, p_bot(is,js) * fx%US%RL2_T2_to_Pa, g * mass_exp + 2.0e5, thr=1.0e-9, rel=.true., &
                  more="the bottom pressure includes the surface pressure [Pa]")
  if (fx%GV%Boussinesq) then
    ! Without an equation of state, the target densities are used.
    nullify(st%tv%eqn_of_state)
    call save_shared_grid(fx, gcopy)
    call set_Rlay(fx)
    call find_col_mass(st%h, st%tv, fx%G, fx%GV, fx%US, mass)
    call check_real(error, mass(is,js) * fx%US%RZ_to_kg_m2, 20.0 * sum([(1025.0 + real(k), k=1,5)]), thr=tol, &
                    rel=.true., more="the column mass from the target densities [kg m-2]")
    call restore_shared_grid(fx, gcopy)
  endif
  deallocate(p_surf)
  call clean_up_state(st)
  call test_fixture_end(fx)
end subroutine test_col_mass

!> The density near the bottom is Rho0 with the Boussinesq or semi-Boussinesq approximation, and otherwise is the mass-
!! weighted harmonic mean of the densities in the bottom layers, with a fraction of the layer where the averaging
!! distance ends. With a distance that is the height of the bottom layer plus 0.6 of the layer above, the thickness of
!! the bottom boundary layer is the thickness of the bottom layer plus 0.6 of the layer above, and its top layer is that
!! above, as more than half of that layer is included.  If the averaging distance is greater than the column height, the
!! whole column is used.
subroutine test_rho_bottom(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(ih_state), target :: st ! The state
  type(thermo_var_ptrs) :: tv2 ! A copy of the thermodynamic state with no equation of state
  real, allocatable :: dz3(:,:,:), dz(:,:), pres(:,:) ! The layer heights [Z ~> m] in 3-d and for a slice, and the
                         ! interface pressures [R L2 T-2 ~> Pa]
  real, allocatable :: dz_avg(:), Rho_bot(:), h_bot(:) ! The averaging distance [Z ~> m], the near-bottom
                         ! density [R ~> kg m-3] and the thickness of the bottom layer [H ~> m or kg m-2]
  integer, allocatable :: k_bot(:) ! The index of the top layer of the bottom boundary layer
  real :: hk(5), rho_exp ! The thicknesses of the layers [H ~> m or kg m-2] and the expected density [kg m-3]
  real :: mask_save ! The mask of the point that is made land [nondim]
  integer :: k, is, js, isd, ied, ie

  call test_fixture_init(fx, "ih_rho_bot", eos_lines)
  call set_up_state(fx, st, 20.0)
  is = fx%G%isc ; js = fx%G%jsc ; isd = fx%G%isd ; ied = fx%G%ied
  allocate(st%tv%SpV_avg(isd:ied, fx%G%jsd:fx%G%jed, 5), source=0.0)
  st%tv%valid_SpV_halo = -1
  call calc_derived_thermo(st%tv, st%h, fx%G, fx%GV, fx%US, halo=1)
  allocate(dz3(isd:ied, fx%G%jsd:fx%G%jed, 5), source=0.0)
  allocate(dz(isd:ied, 5), source=0.0)
  allocate(pres(isd:ied, 6), source=0.0)
  allocate(dz_avg(isd:ied), source=0.0)
  allocate(Rho_bot(isd:ied), source=0.0)
  allocate(h_bot(isd:ied), source=0.0)
  allocate(k_bot(isd:ied), source=0)
  call thickness_to_dz(st%h, st%tv, dz, js, fx%G, fx%GV)
  do k=1,5 ; pres(:,k+1) = pres(:,k) + fx%GV%g_Earth * fx%GV%H_to_RZ * st%h(:,js,k) ; enddo
  hk(:) = st%h(is,js,:)
  dz_avg(:) = dz(:,5) + 0.6*dz(:,4)
  rho_exp = fx%GV%Rho0 * fx%US%R_to_kg_m3
  if (.not.(fx%GV%Boussinesq .or. fx%GV%semi_Boussinesq)) &
    rho_exp = (hk(5) + 0.6*hk(4)) / (hk(5)/st%rho(5) + 0.6*hk(4)/st%rho(4))

  call find_rho_bottom(fx%G, fx%GV, fx%US, st%tv, st%h, dz, pres, dz_avg, js, Rho_bot, h_bot, k_bot)
  call check_real(error, Rho_bot(is) * fx%US%R_to_kg_m3, rho_exp, thr=1.0e-9, rel=.true., &
                  more="the near-bottom density [kg m-3]")
  call check_real(error, h_bot(is) / hk(5), 1.6, thr=1.0e-9, more="the thickness of the bottom layer is 1.6 layers")
  call check(error, k_bot(is) == 4, more="the top layer has more than half of its thickness in the layer")

  ! Without the equation of state the specific volume of the fractional layer comes from the layer array.
  tv2 = st%tv
  nullify(tv2%eqn_of_state)
  call find_rho_bottom(fx%G, fx%GV, fx%US, tv2, st%h, dz, pres, dz_avg, js, Rho_bot, h_bot, k_bot)
  call check_real(error, Rho_bot(is) * fx%US%R_to_kg_m3, rho_exp, thr=1.0e-9, rel=.true., &
                  more="the near-bottom density without an equation of state [kg m-3]")

  ! A fraction of less than a half leaves the bottom boundary layer in the bottom layer.
  dz_avg(:) = 0.3*dz(:,5)
  call find_rho_bottom(fx%G, fx%GV, fx%US, st%tv, st%h, dz, pres, dz_avg, js, Rho_bot, h_bot, k_bot)
  call check_real(error, h_bot(is) / hk(5), 0.3, thr=1.0e-9, more="the thickness is 0.3 of the bottom layer")
  call check(error, k_bot(is) == 5, more="the top layer is the bottom layer for less than half of it")
  rho_exp = fx%GV%Rho0 * fx%US%R_to_kg_m3
  if (.not.(fx%GV%Boussinesq .or. fx%GV%semi_Boussinesq)) rho_exp = st%rho(5)
  call check_real(error, Rho_bot(is) * fx%US%R_to_kg_m3, rho_exp, thr=1.0e-9, rel=.true., &
                  more="the density within the bottom layer [kg m-3]")

  ! An averaging distance that is greater than the column height averages over the whole column.
  dz_avg(:) = 10.0 * sum(dz(is,:))
  call find_rho_bottom(fx%G, fx%GV, fx%US, st%tv, st%h, dz, pres, dz_avg, js, Rho_bot, h_bot, k_bot)
  call check(error, k_bot(is) == 1, more="the top layer is the surface layer when the whole column is used")
  call check_real(error, h_bot(is) / sum(hk), 1.0, thr=1.0e-9, more="the whole column is used")
  rho_exp = fx%GV%Rho0 * fx%US%R_to_kg_m3
  if (.not.(fx%GV%Boussinesq .or. fx%GV%semi_Boussinesq)) rho_exp = sum(hk) / sum([(hk(k) / st%rho(k), k=1,5)])
  call check_real(error, Rho_bot(is) * fx%US%R_to_kg_m3, rho_exp, thr=1.0e-9, rel=.true., &
                  more="the column density [kg m-3]")

  ! A massless layer at the bottom has no thickness to add to the bottom boundary layer, so the boundary layer is
  ! 0.6 of the layer above, and a point on land has the thickness of the roundoff limit and, if the equation of
  ! state is used for the specific volume, no density (the density of a Boussinesq fluid is always the reference).
  ie = fx%G%iec
  dz(ie,5) = 0.0 ; st%h(ie,js,5) = 0.0
  dz_avg(:) = 0.6*dz(:,4)
  mask_save = fx%G%mask2dT(is,js) ; fx%G%mask2dT(is,js) = 0.0
  call find_rho_bottom(fx%G, fx%GV, fx%US, st%tv, st%h, dz, pres, dz_avg, js, Rho_bot, h_bot, k_bot)
  fx%G%mask2dT(is,js) = mask_save
  call check_real(error, h_bot(ie) / hk(4), 0.6, thr=1.0e-9, more="a massless bottom layer adds nothing")
  call check(error, k_bot(ie) == 4, more="the boundary layer starts in the layer above a massless layer")
  rho_exp = fx%GV%Rho0 * fx%US%R_to_kg_m3
  if (.not.(fx%GV%Boussinesq .or. fx%GV%semi_Boussinesq)) rho_exp = st%rho(4)
  call check_real(error, Rho_bot(ie) * fx%US%R_to_kg_m3, rho_exp, thr=1.0e-9, rel=.true., &
                  more="the density of the boundary layer above a massless layer [kg m-3]")
  call check_real(error, h_bot(is) / fx%GV%H_subroundoff, 1.0, thr=1.0e-9, &
                  more="the thickness at a point on land is the roundoff limit")
  rho_exp = fx%GV%Rho0 * fx%US%R_to_kg_m3
  if (.not.(fx%GV%Boussinesq .or. fx%GV%semi_Boussinesq)) rho_exp = 0.0
  call check_real(error, Rho_bot(is) * fx%US%R_to_kg_m3, rho_exp, thr=1.0e-9, &
                  more="the density at a point on land [kg m-3]")
  call clean_up_state(st)
  call test_fixture_end(fx)
end subroutine test_rho_bottom

!> The thickness of the mixed layer is Z_to_H times its depth if the Boussinesq approximation is used, and otherwise is
!! the thickness of the layers that it contains, so that a mixed layer depth that is the height of the top layer plus
!! half of the second layer has a thickness of the top layer plus half of the second.  A mixed layer deeper than the
!! column is the thickness of the whole column.
subroutine test_mld_to_thickness(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(ih_state), target :: st ! The state
  real, allocatable :: dz(:,:,:), MLD(:,:), h_MLD(:,:) ! The layer heights [Z ~> m], mixed layer depth [Z ~> m] and
                         ! the thickness of the mixed layer [H ~> m or kg m-2]
  real :: hk(5) ! The layer thicknesses [H ~> m or kg m-2]
  integer :: is, js, isd, ied, jsd, jed

  call test_fixture_init(fx, "ih_mld", eos_lines)
  call set_up_state(fx, st, 20.0)
  is = fx%G%isc ; js = fx%G%jsc ; isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed
  allocate(dz(isd:ied, jsd:jed, 5), source=0.0)
  allocate(MLD(isd:ied, jsd:jed), source=0.0)
  allocate(h_MLD(isd:ied, jsd:jed), source=0.0)
  hk(:) = st%h(is,js,:)
  if (fx%GV%Boussinesq) then
    MLD(:,:) = 30.0 * fx%US%m_to_Z
    call convert_MLD_to_ML_thickness(MLD, st%h, h_MLD, st%tv, fx%G, fx%GV)
    call check_real(error, h_MLD(is,js) / (30.0*fx%GV%m_to_H), 1.0, thr=tol, &
                    more="the Boussinesq mixed layer thickness is the depth converted [m]")
  else
    ! Without a specific volume array, the conversion is by Z_to_H.
    MLD(:,:) = 30.0 * fx%US%m_to_Z
    call convert_MLD_to_ML_thickness(MLD, st%h, h_MLD, st%tv, fx%G, fx%GV)
    call check_real(error, h_MLD(is,js), 30.0 * fx%GV%Z_to_H * fx%US%m_to_Z, thr=tol, rel=.true., &
                    more="without specific volumes the conversion is Z_to_H")
    allocate(st%tv%SpV_avg(isd:ied, jsd:jed, 5), source=0.0)
    st%tv%valid_SpV_halo = -1
    call calc_derived_thermo(st%tv, st%h, fx%G, fx%GV, fx%US, halo=1)
    call thickness_to_dz(st%h, st%tv, dz, fx%G, fx%GV, fx%US, halo_size=1)
    MLD(:,:) = dz(:,:,1) + 0.5*dz(:,:,2)
    call convert_MLD_to_ML_thickness(MLD, st%h, h_MLD, st%tv, fx%G, fx%GV, halo=1)
    call check_real(error, h_MLD(is-1,js) / hk(1), 1.5, thr=1.0e-9, &
                    more="a mixed layer of one and a half layers has that thickness in thickness units")
    MLD(:,:) = 10.0 * sum(dz(is,js,:))
    call convert_MLD_to_ML_thickness(MLD, st%h, h_MLD, st%tv, fx%G, fx%GV)
    call check_real(error, h_MLD(is,js) / sum(hk), 1.0, thr=1.0e-9, more="a mixed layer that is deeper than the column")
    MLD(:,:) = 0.0
    call convert_MLD_to_ML_thickness(MLD, st%h, h_MLD, st%tv, fx%G, fx%GV)
    call check_real(error, h_MLD(is,js), 0.0, thr=0.0, more="a mixed layer with no depth has no thickness")
  endif
  call clean_up_state(st)
  call test_fixture_end(fx)
end subroutine test_mld_to_thickness

!> With the Boussinesq approximation and a column that is as thick as the ocean is deep, the baroclinic sea level is
!! -(1/(rho_s D)) times the sum over layers of (rho_k - rho_s) d^2 (nz - k + 1/2), where d is the layer thickness,
!! because it is the integral over the depth of the vertically integrated density anomaly.  Without an equation of
!! state, the baroclinic sea level is -0.5 / (rho_s D) times the sum of the density differences between the layers
!! times the squares of the heights of the interfaces above the bottom.  A column that has the surface density
!! everywhere has no baroclinic sea level.
subroutine test_baroclinic_sealev(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(ih_state), target :: st ! The state
  real, allocatable :: bsl(:,:) ! The baroclinic sea level [Z ~> m]
  type(shared_grid_copy) :: gcopy ! The copy of the shared grids that is restored at the end
  real :: rho_s, bsl_exp, d, hab ! The surface density [kg m-3], expected sea level [m], layer thickness [m] and
                         ! the height of an interface above the bottom [m]
  real :: lay_mass ! The mass per unit area of each layer, which is the same for all layers [kg m-2]
  integer :: k, kk, is, js

  call test_fixture_init(fx, "ih_bsl", eos_lines)
  d = 200.0
  call set_up_state(fx, st, d)
  is = fx%G%isc ; js = fx%G%jsc
  allocate(bsl(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.0)
  rho_s = st%rho(1)
  lay_mass = (d * fx%GV%m_to_H) * fx%GV%H_to_kg_m2
  call find_baroclinic_sealev(st%h, st%tv, fx%G, fx%GV, fx%US, rho_s*fx%US%kg_m3_to_R, bsl)
  if (fx%GV%Boussinesq) then
    bsl_exp = 0.0
    do k=1,5 ; bsl_exp = bsl_exp + (st%rho(k) - rho_s) * d**2 * (5.5 - real(k)) ; enddo
    bsl_exp = -bsl_exp / (rho_s * 1000.0)
    call check_real(error, bsl(is,js) * fx%US%Z_to_m, bsl_exp, thr=1.0e-8, rel=.true., &
                    more="the baroclinic sea level with the Boussinesq approximation [m]")
    call check(error, bsl_exp /= 0.0, more="the expected sea level is not trivially zero")
  else
    ! Without the Boussinesq approximation the anomaly is of the geopotential, which is the integral over the mass
    ! of the anomaly of the specific volume, and the sea level is the integral of that over the mass, divided by
    ! rho_s and the depth.  For layers that each have the mass m, the geopotential anomaly integrated over the mass
    ! is the sum of the specific volume anomalies of the layers times m**2 times (nz - k + 1/2).  This pins the
    ! current behavior, which has (nz - k + 3/2): in baroclinic_sealev_nonBous (src/core/MOM_interface_heights.F90,
    ! lines 477-478) the geopotential anomaly at the bottom of the layer is used to weight the pressure change of the
    ! layer where the Boussinesq version, and the integral above, use the one at the top, so that the anomaly of
    ! each layer is counted once more than it should be.
    bsl_exp = 0.0
    do k=1,5
      bsl_exp = bsl_exp - ((1.0 / st%rho(k)) - (1.0 / rho_s)) * (6.5 - real(k)) * lay_mass**2
    enddo
    bsl_exp = -bsl_exp / (rho_s * 1000.0)
    call check_real(error, bsl(is,js) * fx%US%Z_to_m, bsl_exp, thr=1.0e-8, rel=.true., &
                    more="the baroclinic sea level without the Boussinesq approximation [m]")
    call check(error, bsl_exp /= 0.0, more="the expected sea level is not trivially zero without Boussinesq")
  endif
  ! A uniform column has no baroclinic sea level.
  do k=2,5 ; st%tv%T(:,:,k) = st%tv%T(:,:,1) ; st%tv%S(:,:,k) = st%tv%S(:,:,1) ; enddo
  call find_baroclinic_sealev(st%h, st%tv, fx%G, fx%GV, fx%US, rho_s*fx%US%kg_m3_to_R, bsl, dZref=0.0)
  call check_real(error, bsl(is,js) * fx%US%Z_to_m, 0.0, thr=1.0e-8, &
                    more="a uniform column has no sea level anomaly [m]")
  ! Without an equation of state
  nullify(st%tv%eqn_of_state)
  call save_shared_grid(fx, gcopy)
  call set_Rlay(fx)
  call find_baroclinic_sealev(st%h, st%tv, fx%G, fx%GV, fx%US, 1030.0*fx%US%kg_m3_to_R, bsl)
  bsl_exp = 0.0
  do k=2,5
    hab = sum([(dz_mks(fx, d, 1025.0 + real(kk)), kk=k,5)])
    bsl_exp = bsl_exp + (1.0 * hab**2)
  enddo
  bsl_exp = -0.5 * bsl_exp / (1030.0 * 1000.0)
  call check_real(error, bsl(is,js) * fx%US%Z_to_m, bsl_exp, thr=1.0e-8, rel=.true., &
                  more="the baroclinic sea level without an equation of state [m]")
  call restore_shared_grid(fx, gcopy)
  call clean_up_state(st)
  call test_fixture_end(fx)
end subroutine test_baroclinic_sealev

end module MOM_interface_heights_tests
