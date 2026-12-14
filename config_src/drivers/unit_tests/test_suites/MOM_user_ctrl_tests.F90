! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the controlled forcing and the user-specified diffusivity in src/user.
!!
!! The grid of these tests is 400 x 300 km, with cell centers at x = -150, -50, 50 and 150 km and y = -100, 0 and
!! 100 km (set by the drivers), and 5 layers over a flat depth of 1000 m.  Expected values are in MKS units, so that
!! when the tests are run with dimensional rescaling they check the unit conversions.
module MOM_user_ctrl_tests

use MOM_EOS, only : EOS_type, EOS_init
use MOM_grid, only : ocean_grid_type
use MOM_restart, only : MOM_restart_CS, restart_init, restart_end, set_initialized, query_initialized
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real
use MOM_time_manager, only : time_type, set_time, set_date, set_calendar_type, GREGORIAN, operator(+)
use MOM_variables, only : thermo_var_ptrs
use testdrive, only : error_type, new_unittest, unittest_type

use MOM_controlled_forcing, only : apply_ctrl_forcing, register_ctrl_forcing_restarts, controlled_forcing_init
use MOM_controlled_forcing, only : controlled_forcing_end, ctrl_forcing_CS
use user_change_diffusivity, only : user_change_diff, user_change_diff_init, user_change_diff_end
use user_change_diffusivity, only : user_change_diff_CS

implicit none ; private

public :: collect_tests

character(len=60), parameter :: eos_params(4) = [character(len=60) :: 'EQN_OF_STATE = "LINEAR"', &
    'RHO_T0_S0 = 1000.0', 'DRHO_DT = -0.2', 'DRHO_DS = 0.8'] !< The parameters of the linear equation of state

contains

!> Collect the tests
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("added diffusivity is limited to the latitude and density ranges", test_change_diff), &
    new_unittest("added diffusivity with absolute latitude and filled temperature and salinity", &
        test_change_diff_abs), &
    new_unittest("controlled forcing registers its restart fields", test_ctrl_restarts), &
    new_unittest("integrated controlled forcing accumulates anomalies", test_ctrl_integrated), &
    new_unittest("integrated controlled forcing smooths the correction", test_ctrl_smoothing), &
    new_unittest("cyclic controlled forcing responds linearly to anomalies", test_ctrl_cyclic) ]
end subroutine collect_tests

!> The weight of a value in a range that rises from zero at the first of four values to one at the second, stays at one
!! to the third and falls to zero at the fourth, with cubic transitions x^2 (3 - 2 x) whose derivatives are zero at
!! their ends.
real function ramp4(val, r)
  real, intent(in) :: val  !< The value [a]
  real, intent(in) :: r(4) !< The four values that define the range [a]
  real :: x ! The fraction of the way through a transition [nondim]

  ramp4 = 0.0
  if ((val > r(1)) .and. (val < r(4))) then
    if (val < r(2)) then
      x = (val - r(1)) / (r(2) - r(1)) ; ramp4 = x**2 * (3.0 - 2.0*x)
    elseif (val > r(3)) then
      x = (r(4) - val) / (r(4) - r(3)) ; ramp4 = x**2 * (3.0 - 2.0*x)
    else
      ramp4 = 1.0
    endif
  endif
end function ramp4

!> The diffusivity added in a range of latitudes and densities, which is Kd_add times the product of the weight of
!! the latitude and that of the density.  Layers at densities of 1020 to 1028 kg m-3, at 2 kg m-3 intervals, and the
!! interfaces between them, which are at the mean densities, are limited to the density range 1019.5, 1021.5, 1026.5,
!! 1028.5, and latitudes of the 3 rows of cells, -100, 0 and 100 degrees (here km) are limited by the latitude range of
!! -120, -80, 20 and 80, so the row at 0 has the full latitude weight, that at -100 has 0.5, and that at 100 has none.
!! The top and bottom interfaces have no diffusivity changes, and the diffusivity that is stored for diagnostics
!! matches the interface change.
subroutine test_change_diff(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  type(user_change_diff_CS), pointer :: CS => NULL() ! The control structure
  type(user_change_diff_CS), pointer :: CS_kept => NULL() ! The control structure before initializing it again
  real, allocatable, target :: T(:,:,:), S(:,:,:) ! Temperature [C ~> degC] and salinity [S ~> ppt]
  real, allocatable :: h(:,:,:) ! Layer thicknesses [H ~> m or kg m-2]
  real, allocatable :: Kd_lay(:,:,:), Kd_int(:,:,:) ! Diffusivities [H Z T-1 ~> m2 s-1 or kg m-1 s-1]
  real, pointer :: Kd_add(:,:,:) => NULL() ! The added interface diffusivity [H Z T-1 ~> m2 s-1 or kg m-1 s-1]
  real :: rho(5), lat_fn, rho_fn, want, to_mks ! Densities [kg m-3], weights and an expected diffusivity [m2 s-1]
  integer :: i, j, k

  call test_fixture_init(fx, "user_ctrl_kd", [character(len=60) :: eos_params, 'USER_KD_ADD = 0.5', &
                         'USER_KD_ADD_LAT_RANGE = -120.0, -80.0, 20.0, 80.0', &
                         'USER_KD_ADD_RHO_RANGE = 1019.5, 1021.5, 1026.5, 1028.5'])
  call EOS_init(fx%PF, EOS, fx%US) ; tv%eqn_of_state => EOS ; tv%P_Ref = 0.0
  allocate(T(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5), S(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5))
  do k=1,5 ; T(:,:,k) = (40.0 - 10.0*real(k-1)) * fx%US%degC_to_C ; enddo
  S(:,:,:) = 35.0 * fx%US%ppt_to_S
  tv%T => T ; tv%S => S
  rho = [1020.0, 1022.0, 1024.0, 1026.0, 1028.0]
  to_mks = 1.0 / fx%GV%m2_s_to_HZ_T
  allocate(h(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5), source=200.0*fx%GV%m_to_H)
  allocate(Kd_lay(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5), source=0.1*fx%GV%m2_s_to_HZ_T)
  allocate(Kd_int(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 6), source=0.1*fx%GV%m2_s_to_HZ_T)
  allocate(Kd_add(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 6), source=-1.0)
  call user_change_diff_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS)
  call user_change_diff(h, tv, fx%G, fx%GV, fx%US, CS, Kd_lay=Kd_lay, Kd_int=Kd_int, Kd_int_add=Kd_add)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    lat_fn = ramp4(fx%G%geoLatT(i,j), [-120.0, -80.0, 20.0, 80.0])
    do k=1,5
      rho_fn = ramp4(rho(k), [1019.5, 1021.5, 1026.5, 1028.5])
      want = 0.1 + 0.5*rho_fn*lat_fn
      call check_real(error, Kd_lay(i,j,k)*to_mks, want, thr=1.0e-12, &
                      more="Kd change: layer diffusivity is the sum of the original and added [m2 s-1]")
    enddo
    call check_real(error, Kd_int(i,j,1)*to_mks, 0.1, thr=1.0e-12, more="Kd change: the top interface is unchanged")
    call check_real(error, Kd_int(i,j,6)*to_mks, 0.1, thr=1.0e-12, more="Kd change: the bottom interface is unchanged")
    call check_real(error, Kd_add(i,j,1)*to_mks, 0.0, thr=1.0e-12, more="Kd change: nothing is stored at the top")
    do k=2,5
      rho_fn = ramp4(0.5*(rho(k-1) + rho(k)), [1019.5, 1021.5, 1026.5, 1028.5])
      want = 0.5*rho_fn*lat_fn
      call check_real(error, Kd_int(i,j,k)*to_mks, 0.1 + want, thr=1.0e-12, &
                      more="Kd change: interface diffusivity is the sum of the original and added [m2 s-1]")
      call check_real(error, Kd_add(i,j,k)*to_mks, want, thr=1.0e-12, &
                      more="Kd change: the stored added diffusivity is the interface change [m2 s-1]")
    enddo
  enddo ; enddo
  ! The latitude weights of the rows are 0.5, 1 and 0.
  call check_real(error, Kd_add(fx%G%isc,fx%G%jsc+1,3)*to_mks, 0.5, thr=1.0e-12, &
                  more="Kd change: full diffusivity is added at the center row [m2 s-1]")
  call check_real(error, Kd_add(fx%G%isc,fx%G%jsc,3)*to_mks, 0.25, thr=1.0e-12, &
                  more="Kd change: half is added at the row on the edge of the ramp [m2 s-1]")
  call check_real(error, Kd_add(fx%G%isc,fx%G%jec,3)*to_mks, 0.0, thr=1.0e-12, &
                  more="Kd change: none is added outside of the range of latitudes [m2 s-1]")

  ! With only one of the diffusivities, only that one is changed.
  Kd_lay(:,:,:) = 0.0 ; Kd_int(:,:,:) = 0.0
  call user_change_diff(h, tv, fx%G, fx%GV, fx%US, CS, Kd_lay=Kd_lay)
  call check(error, all(Kd_int == 0.0) .and. (maxval(Kd_lay) > 0.0), &
      more="Kd change: only the layer diffusivity changes")
  Kd_lay(:,:,:) = 0.0
  call user_change_diff(h, tv, fx%G, fx%GV, fx%US, CS, Kd_int=Kd_int)
  call check(error, all(Kd_lay == 0.0) .and. (maxval(Kd_int) > 0.0), &
      more="Kd change: only the interface diffusivity changes")
  ! Initializing again with the control structure in place only warns and keeps the structure
  CS_kept => CS
  call user_change_diff_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS)
  call check(error, associated(CS, CS_kept), more="Kd change: a second initialization keeps the control structure")
  call user_change_diff_end(CS)
  call check(error, associated(CS), .false., more="Kd change: the control structure is deallocated")
  call test_fixture_end(fx)
end subroutine test_change_diff

!> With the absolute value of latitude, the rows at -100 and 100 degrees are both inside the latitude range of 50, 80,
!! 120 and 150 degrees and have the full weight, and the center row has none.  When temperature and salinity with
!! massless layers filled in are given, the densities are calculated from them and not from the thermodynamic state, so
!! for temperatures in reverse order the diffusivity is also in reverse order.
subroutine test_change_diff_abs(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  type(user_change_diff_CS), pointer :: CS => NULL() ! The control structure
  real, allocatable, target :: T(:,:,:), S(:,:,:), Tf(:,:,:) ! Temperature [C ~> degC] and salinity [S ~> ppt]
  real, allocatable :: h(:,:,:) ! Layer thicknesses [H ~> m or kg m-2]
  real, allocatable :: Kd_lay(:,:,:) ! Diffusivities [H Z T-1 ~> m2 s-1 or kg m-1 s-1]
  real :: rho(5), want ! Densities [kg m-3] and an expected diffusivity [m2 s-1]
  integer :: j, k

  call test_fixture_init(fx, "user_ctrl_kd_abs", [character(len=60) :: eos_params, 'USER_KD_ADD = 0.5', &
                         'USER_KD_ADD_LAT_RANGE = 50.0, 80.0, 120.0, 150.0', 'USER_KD_ADD_USE_ABS_LAT = True', &
                         'USER_KD_ADD_RHO_RANGE = 1019.5, 1021.5, 1026.5, 1028.5'])
  call EOS_init(fx%PF, EOS, fx%US) ; tv%eqn_of_state => EOS ; tv%P_Ref = 0.0
  allocate(T(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5), S(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5))
  allocate(Tf(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5))
  do k=1,5
    T(:,:,k) = (40.0 - 10.0*real(k-1)) * fx%US%degC_to_C ; Tf(:,:,k) = 10.0*real(k-1) * fx%US%degC_to_C
  enddo
  S(:,:,:) = 35.0 * fx%US%ppt_to_S
  tv%T => T ; tv%S => S
  rho = [1020.0, 1022.0, 1024.0, 1026.0, 1028.0]
  allocate(h(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5), source=200.0*fx%GV%m_to_H)
  allocate(Kd_lay(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5), source=0.0)
  call user_change_diff_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS)
  call user_change_diff(h, tv, fx%G, fx%GV, fx%US, CS, Kd_lay=Kd_lay)
  do j=fx%G%jsc,fx%G%jec ; do k=1,5
    want = 0.5 * ramp4(rho(k), [1019.5, 1021.5, 1026.5, 1028.5])
    if (j == fx%G%jsc+1) want = 0.0
    call check_real(error, Kd_lay(fx%G%isc,j,k)/fx%GV%m2_s_to_HZ_T, want, thr=1.0e-12, &
                    more="Kd change: with the absolute latitude, the outer rows have the full latitude weight [m2 s-1]")
  enddo ; enddo
  Kd_lay(:,:,:) = 0.0
  call user_change_diff(h, tv, fx%G, fx%GV, fx%US, CS, Kd_lay=Kd_lay, T_f=Tf, S_f=S)
  do k=1,5
    want = 0.5 * ramp4(rho(6-k), [1019.5, 1021.5, 1026.5, 1028.5])
    call check_real(error, Kd_lay(fx%G%isc,fx%G%jsc,k)/fx%GV%m2_s_to_HZ_T, want, thr=1.0e-12, &
                    more="Kd change: the densities are those of the filled temperature and salinity [m2 s-1]")
  enddo
  call user_change_diff_end(CS)
  call test_fixture_end(fx)
end subroutine test_change_diff_abs

!> The restart fields of the controlled forcing are registered when it is turned on, those of the integrated corrective
!! heat and precipitation when the integrated forcing is on, and the periodic ones, and an averaging time, when there
!! are cycles.  A field that is registered can be marked as initialized, which is not true of a name that is not in the
!! restart file.  Nothing is registered, and no control structure is allocated, when the controlled forcing is off.
subroutine test_ctrl_restarts(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(ctrl_forcing_CS), pointer :: CS => NULL() ! The control structure
  type(MOM_restart_CS), pointer :: restart_CS => NULL() ! The restart control structure
  character(len=20) :: names(8) ! The names of the restart fields
  integer :: n, m

  names = [character(len=20) :: "Ctrl_heat", "Ctrl_precip", "Ctrl_heat_cycle", "Ctrl_precip_cycle", "avg_time", &
           "avg_SST_anom", "avg_SSS_anom", "avg_SSS"]
  do m=1,3
    select case (m)
      case (1)
        call test_fixture_init(fx, "user_ctrl_restart", [character(len=60) :: 'CONTROLLED_FORCING = True', &
                               'CTRL_FORCE_INTEGRATED = True', 'CTRL_FORCE_NUM_CYCLE = 4'])
      case (2)
        call test_fixture_init(fx, "user_ctrl_restart2", [character(len=60) :: 'CONTROLLED_FORCING = True', &
                               'CTRL_FORCE_INTEGRATED = True', 'CTRL_FORCE_NUM_CYCLE = 0'])
      case default
        call test_fixture_init(fx, "user_ctrl_restart3", [character(len=60) :: 'CONTROLLED_FORCING = False'])
    end select
    CS => NULL()
    call restart_init(fx%PF, restart_CS)
    call register_ctrl_forcing_restarts(fx%G, fx%US, fx%PF, CS, restart_CS)
    if (m == 3) then
      call check(error, associated(CS), .false., more="controlled forcing: no control structure when it is off")
    else
      call check(error, associated(CS), more="controlled forcing: a control structure when it is on")
    endif
    do n=1,8
      call check(error, query_initialized(trim(names(n)), restart_CS), .false., &
                 more="controlled forcing: "//trim(names(n))//" is not initialized before it is set")
      call set_initialized(trim(names(n)), restart_CS)
      select case (m)
        case (1) ; call check(error, query_initialized(trim(names(n)), restart_CS), .true., &
                              more="controlled forcing: "//trim(names(n))//" is registered with cycles and integration")
        case (2) ; call check(error, query_initialized(trim(names(n)), restart_CS), n <= 2, &
                              more="controlled forcing: only the integrated fields "//trim(names(n))//" are registered")
        case default ; call check(error, query_initialized(trim(names(n)), restart_CS), .false., &
                                  more="controlled forcing: nothing is registered when it is off")
      end select
    enddo
    if (m == 1) then
      call controlled_forcing_init(fx%Time, fx%G, fx%US, fx%PF, fx%diag, CS)
      call controlled_forcing_end(CS)
      call check(error, associated(CS), .false., more="controlled forcing: the control structure is deallocated")
    endif
    call restart_end(restart_CS)
    call test_fixture_end(fx)
  enddo
end subroutine test_ctrl_restarts

!> Set up the integrated controlled forcing, with the rates and the proportionality constants of the heat and
!! precipitation controls.
subroutine setup_integrated(fx, name, CS, restart_CS, smooth_len, nstep_cycle)
  type(test_fixture_type), intent(inout) :: fx !< The model setup, which is opened here
  character(len=*),        intent(in)    :: name !< The name of the test
  type(ctrl_forcing_CS),   pointer       :: CS !< The control structure
  type(MOM_restart_CS),    pointer       :: restart_CS !< The restart control structure
  real,                    intent(in)    :: smooth_len !< The length scale of the smoothing [m]
  integer,                 intent(in)    :: nstep_cycle !< The number of cycles per year, or 0 for none
  character(len=60) :: smooth_line, cycle_line, int_line

  write(smooth_line, '("CTRL_FORCE_SMOOTH_LENGTH = ",ES12.5)') smooth_len
  write(cycle_line, '("CTRL_FORCE_NUM_CYCLE = ",I0)') nstep_cycle
  int_line = 'CTRL_FORCE_INTEGRATED = True' ; if (nstep_cycle > 0) int_line = 'CTRL_FORCE_INTEGRATED = False'
  call test_fixture_init(fx, name, [character(len=60) :: 'CONTROLLED_FORCING = True', int_line, cycle_line, &
                         smooth_line, 'CTRL_FORCE_HEAT_INT_RATE = 1.0e-6', 'CTRL_FORCE_PREC_INT_RATE = 2.0e-6', &
                         'CTRL_FORCE_HEAT_CYC_RATE = 2.0e-7', 'CTRL_FORCE_PREC_CYC_RATE = 3.0e-7', &
                         'CTRL_FORCE_LAMDA_HEAT = 20.0', 'CTRL_FORCE_LAMDA_PREC = 1.0e-4', &
                         'CTRL_FORCE_LAMDA_CYC_HEAT = 10.0', 'CTRL_FORCE_LAMDA_CYC_PREC = 1.0e-4'])
  CS => NULL() ; restart_CS => NULL()
  call restart_init(fx%PF, restart_CS)
  call register_ctrl_forcing_restarts(fx%G, fx%US, fx%PF, CS, restart_CS)
  call controlled_forcing_init(fx%Time, fx%G, fx%US, fx%PF, fx%diag, CS)
end subroutine setup_integrated

!> The integrated corrective fluxes are the time integral of the anomalies: the heat flux changes by
!! -dt rate_heat lambda_heat (SST anomaly) in each time step, and the precipitation by
!! dt rate_prec lambda_prec (SSS anomaly) / (mean SSS), so positive temperature anomalies lead to negative (cooling)
!! heat fluxes, and salinity anomalies to precipitation.  After three steps they have changed by three times as much.
!! Where there is no anomaly there is no flux, and with no anomalies the fluxes do not change.
subroutine test_ctrl_integrated(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(ctrl_forcing_CS), pointer :: CS => NULL() ! The control structure
  type(MOM_restart_CS), pointer :: restart_CS => NULL() ! The restart control structure
  real, allocatable :: sst(:,:), sss(:,:), sss_mean(:,:), vheat(:,:), vprec(:,:) ! Anomalies, the mean salinity and
                              ! the virtual fluxes, in [C ~> degC], [S ~> ppt], [S ~> ppt], [Q R Z T-1 ~> W m-2] and
                              ! [R Z T-1 ~> kg m-2 s-1]
  real :: dt ! The time step [T ~> s]
  integer :: i, j, n

  call setup_integrated(fx, "user_ctrl_int", CS, restart_CS, 0.0, 0)
  associate (G => fx%G, US => fx%US)
    allocate(sst(G%isd:G%ied, G%jsd:G%jed), source=0.0) ; allocate(sss(G%isd:G%ied, G%jsd:G%jed), source=0.0)
    allocate(sss_mean(G%isd:G%ied, G%jsd:G%jed), source=35.0*US%ppt_to_S)
    allocate(vheat(G%isd:G%ied, G%jsd:G%jed), source=-9.0) ; allocate(vprec(G%isd:G%ied, G%jsd:G%jed), source=-9.0)
    dt = 1.0e4 * US%s_to_T
    do j=G%jsc,G%jec ; do i=G%isc,G%iec
      sst(i,j) = 0.5 * real(i - G%isc) * US%degC_to_C   ! 0, 0.5, 1 and 1.5 degC in the 4 columns
      sss(i,j) = 0.7 * real(j - G%jsc) * US%ppt_to_S    ! 0, 0.7 and 1.4 ppt in the 3 rows
    enddo ; enddo
    do n=1,3
      call apply_ctrl_forcing(sst, sss, sss_mean, vheat, vprec, set_time(0), dt, G, US, CS)
      do j=G%jsc,G%jec ; do i=G%isc,G%iec
        call check_real(error, vheat(i,j)*US%QRZ_T_to_W_m2, -real(n)*1.0e4*1.0e-6*20.0*0.5*real(i - G%isc), &
                        thr=1.0e-12, more="controlled forcing: the heat flux integrates -rate lambda anomaly [W m-2]")
        call check_real(error, vprec(i,j)*US%RZ_T_to_kg_m2s, real(n)*1.0e4*2.0e-6*1.0e-4*0.7*real(j - G%jsc)/35.0, &
                        thr=1.0e-15, &
                            more="controlled forcing: the precipitation integrates rate lambda anomaly / S [kg/m2/s]")
      enddo ; enddo
    enddo
    sst(:,:) = 0.0 ; sss(:,:) = 0.0
    call apply_ctrl_forcing(sst, sss, sss_mean, vheat, vprec, set_time(0), dt, G, US, CS)
    call check_real(error, vheat(G%iec,G%jsc)*US%QRZ_T_to_W_m2, -3.0*1.0e4*1.0e-6*20.0*0.5*3.0, thr=1.0e-12, &
                    more="controlled forcing: the heat flux stays when there are no anomalies [W m-2]")
  end associate
  call controlled_forcing_end(CS)
  call restart_end(restart_CS)
  call test_fixture_end(fx)
end subroutine test_ctrl_integrated

!> With a smoothing length scale L, a corrective flux that is in one cell is spread to its neighbors with the diffusion
!! of a Laplacian filter, in a time step changing the flux in each of the 4 neighbors by dt rate L^2 F / A and the cell
!! itself by -4 dt rate L^2 F / A, where A is the cell area, which conserves the total.  With a rate of 1e-6, a time
!! step of 1e5 s, L = 50 km and cells of 1e10 m2 the fraction is 0.025, so the cell has 0.9 and the neighbors 0.025
!! of the
!! flux.  The corners that are not neighbors do not change.
subroutine test_ctrl_smoothing(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(ctrl_forcing_CS), pointer :: CS => NULL() ! The control structure
  type(MOM_restart_CS), pointer :: restart_CS => NULL() ! The restart control structure
  real, allocatable :: sst(:,:), sss(:,:), sss_mean(:,:), vheat(:,:), vprec(:,:) ! Anomalies, the mean salinity and
                              ! the virtual fluxes, in [C ~> degC], [S ~> ppt], [S ~> ppt], [Q R Z T-1 ~> W m-2] and
                              ! [R Z T-1 ~> kg m-2 s-1]
  real :: dt, h0, p0, frac ! The time step [T ~> s], the heat and precipitation fluxes after the first step [W m-2],
                           ! [kg m-2 s-1] and the fraction of a flux that goes to a neighbor [nondim]
  integer :: i, j, ic, jc

  call setup_integrated(fx, "user_ctrl_smooth", CS, restart_CS, 50.0e3, 0)
  associate (G => fx%G, US => fx%US)
    allocate(sst(G%isd:G%ied, G%jsd:G%jed), source=0.0) ; allocate(sss(G%isd:G%ied, G%jsd:G%jed), source=0.0)
    allocate(sss_mean(G%isd:G%ied, G%jsd:G%jed), source=35.0*US%ppt_to_S)
    allocate(vheat(G%isd:G%ied, G%jsd:G%jed), source=-9.0) ; allocate(vprec(G%isd:G%ied, G%jsd:G%jed), source=-9.0)
    dt = 1.0e5 * US%s_to_T
    ic = G%isc + 1 ; jc = G%jsc + 1
    sst(ic,jc) = 2.0 * US%degC_to_C ; sss(ic,jc) = 3.5 * US%ppt_to_S
    ! The first step has the flux in one cell, without smoothing, as the flux was zero before.
    call apply_ctrl_forcing(sst, sss, sss_mean, vheat, vprec, set_time(0), dt, G, US, CS)
    h0 = -1.0e5*1.0e-6*20.0*2.0 ; p0 = 1.0e5*2.0e-6*1.0e-4*3.5/35.0
    call check_real(error, vheat(ic,jc)*US%QRZ_T_to_W_m2, h0, thr=1.0e-12, &
        more="controlled forcing: the first step flux")
    sst(:,:) = 0.0 ; sss(:,:) = 0.0
    call apply_ctrl_forcing(sst, sss, sss_mean, vheat, vprec, set_time(0), dt, G, US, CS)
    frac = 1.0e5 * 1.0e-6 * (50.0e3)**2 / (1.0e10)
    do j=G%jsc,G%jec ; do i=G%isc,G%iec
      if ((i == ic) .and. (j == jc)) then
        call check_real(error, vheat(i,j)*US%QRZ_T_to_W_m2, h0*(1.0 - 4.0*frac), thr=1.0e-12, &
                        more="controlled forcing: the heat flux in the center cell loses 4 fractions [W m-2]")
        call check_real(error, vprec(i,j)*US%RZ_T_to_kg_m2s, p0*(1.0 - 4.0*2.0*frac), thr=1.0e-15, &
                        more="controlled forcing: the precipitation in the center cell loses 4 fractions [kg m-2 s-1]")
      elseif (abs(i - ic) + abs(j - jc) == 1) then
        call check_real(error, vheat(i,j)*US%QRZ_T_to_W_m2, h0*frac, thr=1.0e-12, &
                        more="controlled forcing: each neighbor gains a fraction of the heat flux [W m-2]")
        call check_real(error, vprec(i,j)*US%RZ_T_to_kg_m2s, p0*2.0*frac, thr=1.0e-15, &
                        more="controlled forcing: each neighbor gains a fraction of the precipitation [kg m-2 s-1]")
      else
        call check_real(error, vheat(i,j)*US%QRZ_T_to_W_m2, 0.0, thr=1.0e-15, &
                        more="controlled forcing: points that are not neighbors do not change [W m-2]")
      endif
    enddo ; enddo
    call check_real(error, sum(vheat(G%isc:G%iec,G%jsc:G%jec))*US%QRZ_T_to_W_m2, h0, thr=1.0e-12, &
                    more="controlled forcing: the smoothing conserves the total heat flux [W m-2]")
  end associate
  call controlled_forcing_end(CS)
  call restart_end(restart_CS)
  call test_fixture_end(fx)
end subroutine test_ctrl_smoothing

!> Run the cyclic controlled forcing with 12 cycles per year from the first of October for 450 days of one day steps
!! with anomalies that grow at 0.01 degC and 0.002 ppt per day times a scale, and return the virtual fluxes at the end,
!! and those two months after the start.
subroutine run_cyclic(name, scale, vheat_early, vprec_early, vheat, vprec)
  character(len=*), intent(in) :: name !< The name of the test
  real,             intent(in) :: scale !< The scale of the anomalies [nondim]
  real, allocatable, intent(out) :: vheat_early(:,:), vprec_early(:,:) !< The fluxes after 60 days, in
                                 !! [W m-2] and [kg m-2 s-1] on the compute domain
  real, allocatable, intent(out) :: vheat(:,:), vprec(:,:) !< The fluxes at the end, in [W m-2] and [kg m-2 s-1]
  ! Local variables
  type(test_fixture_type), target :: fx ! The model setup
  type(ctrl_forcing_CS), pointer :: CS => NULL() ! The control structure
  type(MOM_restart_CS), pointer :: restart_CS => NULL() ! The restart control structure
  real, allocatable :: sst(:,:), sss(:,:), sss_mean(:,:), vh(:,:), vp(:,:) ! Anomalies, the mean salinity and the
                              ! virtual fluxes, in [C ~> degC], [S ~> ppt], [S ~> ppt], [Q R Z T-1 ~> W m-2] and
                              ! [R Z T-1 ~> kg m-2 s-1]
  real :: dt ! The time step [T ~> s]
  integer :: n, i, j
  type(time_type) :: t0

  call setup_integrated(fx, name, CS, restart_CS, 0.0, 12)
  call set_calendar_type(GREGORIAN)
  associate (G => fx%G, US => fx%US)
    allocate(sst(G%isd:G%ied, G%jsd:G%jed), source=0.0) ; allocate(sss(G%isd:G%ied, G%jsd:G%jed), source=0.0)
    allocate(sss_mean(G%isd:G%ied, G%jsd:G%jed), source=35.0*US%ppt_to_S)
    allocate(vh(G%isd:G%ied, G%jsd:G%jed), source=-9.0) ; allocate(vp(G%isd:G%ied, G%jsd:G%jed), source=-9.0)
    dt = 86400.0 * US%s_to_T
    t0 = set_date(2000, 10, 1, 0, 0, 0)
    do n=0,449
      do j=G%jsc,G%jec ; do i=G%isc,G%iec
        ! The anomalies differ across the domain so that the smoothing-free response is not uniform.
        sst(i,j) = scale * 0.01*real(n) * (1.0 + 0.1*real(i - G%isc)) * US%degC_to_C
        sss(i,j) = scale * 0.002*real(n) * (1.0 + 0.1*real(j - G%jsc)) * US%ppt_to_S
      enddo ; enddo
      call apply_ctrl_forcing(sst, sss, sss_mean, vh, vp, t0 + set_time(86400*n), dt, G, US, CS)
      if (n == 60) then
        allocate(vheat_early(G%isc:G%iec,G%jsc:G%jec), vprec_early(G%isc:G%iec,G%jsc:G%jec))
        vheat_early(:,:) = vh(G%isc:G%iec,G%jsc:G%jec)*US%QRZ_T_to_W_m2
        vprec_early(:,:) = vp(G%isc:G%iec,G%jsc:G%jec)*US%RZ_T_to_kg_m2s
      endif
    enddo
    allocate(vheat(G%isc:G%iec,G%jsc:G%jec), vprec(G%isc:G%iec,G%jsc:G%jec))
    vheat(:,:) = vh(G%isc:G%iec,G%jsc:G%jec)*US%QRZ_T_to_W_m2
    vprec(:,:) = vp(G%isc:G%iec,G%jsc:G%jec)*US%RZ_T_to_kg_m2s
  end associate
  call controlled_forcing_end(CS)
  call restart_end(restart_CS)
  call test_fixture_end(fx)
end subroutine run_cyclic

!> The cyclic corrective fluxes are accumulated from the differences between the averages of the anomalies over
!! successive cycles, which are only available after 3 to 4 cycles, so the fluxes are zero two months after the start.
!! At the end, after 15 months and across a new year, with anomalies that grow in time, so the older averages are
!! smaller than the newer ones, the heat flux is negative, since a positive anomaly is a reason to cool, and the
!! precipitation is positive.  The response is linear in the anomalies, so doubling them doubles the fluxes, and
!! without anomalies there are no fluxes.
subroutine test_ctrl_cyclic(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real, allocatable :: h1e(:,:), p1e(:,:), h1(:,:), p1(:,:) ! The fluxes early and at the end for the anomalies [W m-2],
                                                           ! [kg m-2 s-1]
  real, allocatable :: h2e(:,:), p2e(:,:), h2(:,:), p2(:,:) ! The same for twice the anomalies
  real, allocatable :: h0e(:,:), p0e(:,:), h0(:,:), p0(:,:) ! The same for no anomalies

  call run_cyclic("user_ctrl_cyc1", 1.0, h1e, p1e, h1, p1)
  call run_cyclic("user_ctrl_cyc2", 2.0, h2e, p2e, h2, p2)
  call run_cyclic("user_ctrl_cyc0", 0.0, h0e, p0e, h0, p0)
  call check(error, all(h1e == 0.0) .and. all(p1e == 0.0), more="cyclic controlled forcing: no fluxes after 60 days")
  call check(error, all(h1 <= 0.0) .and. any(h1 < 0.0), more="cyclic controlled forcing: the heat flux cools")
  call check(error, all(p1 >= 0.0) .and. any(p1 > 0.0), more="cyclic controlled forcing: the precipitation is positive")
  call check(error, maxval(abs(h1 - 0.5*h2)) <= 1.0e-10*maxval(abs(h1)), &
      more="cyclic controlled forcing: the heat is linear")
  call check(error, maxval(abs(p1 - 0.5*p2)) <= 1.0e-10*maxval(abs(p1)), &
      more="cyclic controlled forcing: the rain is linear")
  call check(error, all(h0 == 0.0) .and. all(p0 == 0.0), more="cyclic controlled forcing: no anomalies, no fluxes")
end subroutine test_ctrl_cyclic

end module MOM_user_ctrl_tests
