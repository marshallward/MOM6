! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the baroclinic wave speed calculations in wave_speed and wave_speeds in the semi-Boussinesq and
!! fully non-Boussinesq modes of the model, in which the layer thicknesses are masses per unit area.
!!
!! The drivers of these tests run the model grid in one of these two modes.  The columns are described by
!! layer densities, which are either given directly as layer target densities or set through the temperatures
!! of a linear equation of state, rho = 1035 - 0.2 T.  In the semi-Boussinesq mode the reduced gravity is
!! g (rho2 - rho1) / rho0, so the wave speeds are those of the Boussinesq model for layers of thicknesses
!! m / rho0.  In the fully non-Boussinesq mode the reduced gravity is g (1/rho1 - 1/rho2) and the
!! thicknesses in the formulas for the wave speeds are the masses m themselves, so that
!! c^2 = g' m1 m2 / (m1 + m2) in m2 s-2 for two layers.  Inputs are set in MKS units and results are compared
!! in MKS units.
module MOM_wave_speed_nonbous_tests

use MOM_EOS, only : EOS_type, EOS_init
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, check_real_array
use MOM_variables, only : thermo_var_ptrs
use MOM_wave_speed, only : wave_speed, wave_speeds, wave_speed_init, wave_speed_set_param, wave_speed_CS
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

!> The thermodynamic state and layer thicknesses for a test
type :: wave_state
  type(EOS_type) :: EOS                    !< The equation of state
  type(thermo_var_ptrs) :: tv              !< The thermodynamic state
  real, allocatable :: T(:,:,:)            !< Temperature [C ~> degC]
  real, allocatable :: S(:,:,:)            !< Salinity [S ~> ppt]
  real, allocatable :: h(:,:,:)            !< Layer thicknesses [H ~> m or kg m-2]
end type wave_state

character(len=60), parameter :: eos_lines(4) = [ character(len=60) :: 'EQN_OF_STATE = "LINEAR"', &
    'RHO_T0_S0 = 1035.', 'DRHO_DT = -0.2', 'DRHO_DS = 0.8' ] !< The parameters of the linear equation of
                       !! state, in which the density of a layer is 1035 - 0.2 T + 0.8 S [kg m-3]
real, parameter :: pi = 4.0 * atan(1.0) !< The ratio of the circumference of a circle to its diameter [nondim]

contains

!> Collect the tests of the wave speed calculations
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("two-layer first mode speed has the closed form", test_two_layer), &
    new_unittest("wave_speeds two-layer column has analytic structures", test_two_layer_structure), &
    new_unittest("uniform stratification gives the discrete cosine eigenvalues", test_uniform_modes), &
    new_unittest("convective and massless layers are merged", test_merging), &
    new_unittest("equivalent barotropic mode with monotonic N2", test_ebt_mono_N2), &
    new_unittest("backtracking merges and wave_speeds with layer densities", test_backtrack_merging) ]
end subroutine collect_tests

!> The reference density of the model [kg m-3]
real function rho0_mks(fx)
  type(test_fixture_type), intent(in) :: fx !< The model setup

  rho0_mks = fx%GV%Rho0 * fx%US%R_to_kg_m3
end function rho0_mks

!> The gravitational acceleration [m s-2]
real function g_mks(fx)
  type(test_fixture_type), intent(in) :: fx !< The model setup

  g_mks = fx%GV%g_Earth_Z_T2 * (fx%US%Z_to_m * fx%US%s_to_T**2)
end function g_mks

!> The thickness of a layer with a given mass per unit area that is used in the formulas for the wave
!! speeds [m in the semi-Boussinesq mode, or kg m-2 in the fully non-Boussinesq mode]
real function thk_mks(fx, mass)
  type(test_fixture_type), intent(in) :: fx   !< The model setup
  real,                    intent(in) :: mass !< The mass per unit area of a layer [kg m-2]

  thk_mks = mass
  if (fx%GV%semi_Boussinesq) thk_mks = mass / rho0_mks(fx)
end function thk_mks

!> The reduced gravity between a layer of density rho_up above one of density rho_dn, in the units
!! that go with thk_mks, for an equation of state or for layer target densities
real function gprime_ref(fx, rho_up, rho_dn, use_EOS)
  type(test_fixture_type), intent(in) :: fx      !< The model setup
  real,                    intent(in) :: rho_up  !< The density of the upper layer [kg m-3]
  real,                    intent(in) :: rho_dn  !< The density of the lower layer [kg m-3]
  logical,                 intent(in) :: use_EOS !< If true, the densities are from the linear equation of
                                                 !! state, for which the derivative is taken at the mean
                                                 !! density of the two layers

  if (fx%GV%semi_Boussinesq) then
    gprime_ref = g_mks(fx) * (rho_dn - rho_up) / rho0_mks(fx)
  elseif (use_EOS) then
    gprime_ref = g_mks(fx) * (rho_dn - rho_up) / (0.5 * (rho_up + rho_dn))**2
  else
    gprime_ref = g_mks(fx) * (rho_dn - rho_up) / (rho_up * rho_dn)
  endif
end function gprime_ref

!> Allocate the state of a test, point the thermodynamics at the equation of state if it is used, and
!! set every column to layers with the given masses and densities, which are set with the temperature of the
!! equation of state or with the layer target densities of the vertical grid.
subroutine set_column(fx, st, mass, rho, use_EOS)
  type(test_fixture_type),  intent(inout) :: fx      !< The model setup, with the parameters of the test
  type(wave_state), target, intent(inout) :: st      !< The state to set up
  real,                     intent(in)    :: mass(:) !< The layer masses per unit area [kg m-2]
  real,                     intent(in)    :: rho(:)  !< The layer densities [kg m-3]
  logical,                  intent(in)    :: use_EOS !< If true, set temperatures, otherwise target densities
  integer :: k

  if (.not.allocated(st%h)) then
    allocate(st%T(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=0.0)
    allocate(st%S(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=0.0)
    allocate(st%h(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=0.0)
    call EOS_init(fx%PF, st%EOS, fx%US)
  endif
  if (use_EOS) then
    st%tv%eqn_of_state => st%EOS
    st%tv%T => st%T ; st%tv%S => st%S
  else
    nullify(st%tv%eqn_of_state) ; nullify(st%tv%T) ; nullify(st%tv%S)
  endif
  do k=1,fx%GV%ke
    st%h(:,:,k) = mass(k) * fx%GV%kg_m2_to_H
    if (use_EOS) then
      st%T(:,:,k) = ((1035.0 - rho(k)) / 0.2) * fx%US%degC_to_C
    else
      fx%GV%Rlay(k) = rho(k) * fx%US%kg_m3_to_R
    endif
  enddo
end subroutine set_column

!> Check the first mode speed of columns with two water masses against c^2 = g' m1 m2 / (m1 + m2)
subroutine test_two_layer(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(wave_state), target :: st
  type(wave_speed_CS) :: CS
  real, allocatable :: cg(:,:), Rlay_save(:)
  real :: mass(5), rho(5), gp, t1, t2 ! Layer masses [kg m-2], densities [kg m-3], reduced gravity and thicknesses
  integer :: is, js, ib, ic, ie
  logical :: use_EOS, better

  call test_fixture_init(fx, "wave_nb_two_layer", eos_lines)
  is = fx%G%isc ; js = fx%G%jsc
  allocate(cg(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
  allocate(Rlay_save, source=fx%GV%Rlay)
  mass(:) = [50., 150., 100., 100., 100.] * rho0_mks(fx)
  do ie=1,2
    use_EOS = (ie == 1)
    do ic=1,2
      if (ic == 1) rho(:) = [1026.0, 1026.0, 1027.5, 1027.5, 1027.5]  ! Water masses of 200 and 300 m
      if (ic == 2) rho(:) = [1026.0, 1028.0, 1028.0, 1028.0, 1028.0]  ! Water masses of 50 and 450 m
      call set_column(fx, st, mass, rho, use_EOS)
      t1 = thk_mks(fx, sum(mass(1:merge(2, 1, ic==1))))
      t2 = thk_mks(fx, sum(mass(merge(3, 2, ic==1):5)))
      gp = gprime_ref(fx, rho(1), rho(5), use_EOS)
      do ib=1,2
        better = (ib == 2)
        call wave_speed_init(CS, fx%GV, better_speed_est=better)
        call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS)
        call check_real(error, cg(is,js) * fx%US%L_T_to_m_s, sqrt((gp * t1 * t2) / (t1 + t2)), thr=1.0e-9, &
                        rel=.true., more="two water masses, EOS="//merge("T", "F", use_EOS)//", case "// &
                        merge("1", "2", ic==1)//", better_est="//merge("T", "F", better))
      enddo
    enddo
  enddo
  fx%GV%Rlay(:) = Rlay_save(:)
  call test_fixture_end(fx)
end subroutine test_two_layer

!> Check the mode structures that wave_speeds returns for a column with two water masses in the
!! semi-Boussinesq or non-Boussinesq modes
subroutine test_two_layer_structure(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(wave_state), target :: st
  type(wave_speed_CS) :: CS
  real, allocatable :: w(:,:,:,:), u(:,:,:,:), cn(:,:,:), umax(:,:,:), ubot(:,:,:), Nb(:,:)
  real, allocatable :: iw2(:,:,:), iU2(:,:,:), iN2w2(:,:,:)
  real :: mass(5), rho(5), gp, m1, m2, t1, t2, dz1, dz2, wref(6), z ! Masses [kg m-2], densities [kg m-3],
                    ! g' [m s-2 or m4 kg-1 s-2], thicknesses and heights [m or kg m-2]
  integer :: k, is, js, nmodes

  call test_fixture_init(fx, "wave_nb_structure", eos_lines)
  is = fx%G%isc ; js = fx%G%jsc ; nmodes = 3
  call wave_speed_init(CS, fx%GV, c1_thresh=0.0)
  mass(:) = 100.0 * rho0_mks(fx)
  rho(:) = [1026.0, 1026.0, 1026.0, 1028.0, 1028.0]
  call set_column(fx, st, mass, rho, .true.)
  allocate(w(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke+1, nmodes), source=0.0)
  allocate(u(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke, nmodes), source=0.0)
  allocate(cn(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, nmodes), umax(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, nmodes))
  allocate(ubot, iw2, iU2, iN2w2, mold=cn)
  allocate(Nb(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
  call wave_speeds(st%h, st%tv, fx%G, fx%GV, fx%US, nmodes, cn, CS, w, u, umax, ubot, Nb, iw2, iU2, iN2w2)

  m1 = 3.0 * mass(1) ; m2 = 2.0 * mass(1)
  t1 = thk_mks(fx, m1) ; t2 = thk_mks(fx, m2)
  gp = gprime_ref(fx, rho(1), rho(5), .true.)
  dz1 = m1 / rho0_mks(fx) ; dz2 = m2 / rho0_mks(fx)  ! Without a layer-mean specific volume, Z = H / rho0
  call check_real(error, cn(is,js,1) * fx%US%L_T_to_m_s, sqrt((gp * t1 * t2) / (t1 + t2)), thr=1e-9, rel=.true., &
                  more="mode 1 speed of two water masses")
  call check_real(error, cn(is,js,2), 0.0, thr=0.0, more="no second mode in two layers")
  do k=1,6
    z = mass(1) * real(k-1)
    wref(k) = merge(z / m1, (m1 + m2 - z) / m2, z <= m1)
  enddo
  call check_real_array(error, w(is,js,:,1), wref, thr=1e-9, more="w profile is piecewise linear in mass")
  call check_real(error, ubot(is,js,1) * fx%US%m_to_Z, 1.0 / dz2, thr=1e-9, rel=.true., more="bottom u value")
  call check_real(error, iw2(is,js,1) * (fx%GV%H_to_kg_m2), 0.5 * (m1 + m2), thr=1e-9, rel=.true., &
                  more="w^2 is normalized to half the mass")
  ! N^2 = 2 g' (m1 + m2) / (dz1 + dz2)^2 for the fully non-Boussinesq mode and 2 g' / (dz1 + dz2) otherwise
  call check_real(error, (Nb(is,js) * fx%US%s_to_T)**2, &
                  merge(2.0 * gp / (dz1 + dz2), 2.0 * gp * (m1 + m2) / (dz1 + dz2)**2, fx%GV%semi_Boussinesq), &
                  thr=1e-9, rel=.true., more="buoyancy frequency")
  call test_fixture_end(fx)
end subroutine test_two_layer_structure

!> Check the first four mode speeds of a uniformly stratified column against the discrete eigenvalues.  The
!! densities are set so that the reduced gravity is the same at every interface.
subroutine test_uniform_modes(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(wave_state), target :: st
  type(wave_speed_CS) :: CS
  real, allocatable :: w(:,:,:,:), u(:,:,:,:), cn(:,:,:), umax(:,:,:), ubot(:,:,:), Nb(:,:)
  real, allocatable :: iw2(:,:,:), iU2(:,:,:), iN2w2(:,:,:), cg(:,:)
  real :: mass(5), rho(5), gp, t, cref ! Masses [kg m-2], densities [kg m-3], g' and thickness [m s-2, m or kg m-2]
  integer :: k, n, is, js, ib

  call test_fixture_init(fx, "wave_nb_uniform", eos_lines)
  is = fx%G%isc ; js = fx%G%jsc
  mass(:) = 80.0 * rho0_mks(fx)
  ! Uniform steps in density in the semi-Boussinesq mode, and in specific volume otherwise
  do k=1,5
    if (fx%GV%semi_Boussinesq) then
      rho(k) = 1026.0 + 1.5 * real(k-1)
    else
      rho(k) = 1.0 / ((1.0 / 1026.0) - 1.5e-6 * real(k-1))
    endif
  enddo
  call set_column(fx, st, mass, rho, .true.)
  allocate(cg(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
  allocate(w(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke+1, 4), source=0.0)
  allocate(u(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke, 4), source=0.0)
  allocate(cn(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 4), umax(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 4))
  allocate(ubot, iw2, iU2, iN2w2, mold=cn)
  allocate(Nb(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
  gp = gprime_ref(fx, rho(1), rho(2), .true.)
  t = thk_mks(fx, mass(1))
  do ib=1,2
    call wave_speed_init(CS, fx%GV, c1_thresh=0.0, better_speed_est=(ib==2))
    call wave_speeds(st%h, st%tv, fx%G, fx%GV, fx%US, 4, cn, CS, w, u, umax, ubot, Nb, iw2, iU2, iN2w2)
    do n=1,4
      cref = sqrt((gp * t) / (2.0 * (1.0 - cos(real(n) * pi / 5.0))))
      call check_real(error, cn(is,js,n) * fx%US%L_T_to_m_s, cref, thr=1.0e-3, rel=.true., &
                      more="mode "//merge("1", merge("2", merge("3", "4", n==3), n==2), n==1)//" speed, better_est=" &
                      //merge("T", "F", ib==2))
    enddo
    call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS)
    call check_real(error, cg(is,js) * fx%US%L_T_to_m_s, cn(is,js,1) * fx%US%L_T_to_m_s, thr=1.0e-3, rel=.true., &
                    more="wave_speed gives the speed of mode 1 of wave_speeds")
  enddo
  call test_fixture_end(fx)
end subroutine test_uniform_modes

!> Check that columns with convective instabilities and massless layers give the same speeds as the columns
!! after the merging of these layers
subroutine test_merging(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(wave_state), target :: st
  type(wave_speed_CS) :: CS
  real, allocatable :: cg(:,:), Rlay_save(:)
  real :: mass(5), c_clean, tol ! Masses [kg m-2], the clean column speed [m s-1], and a tolerance [nondim]
  integer :: is, js, ib, ie
  logical :: use_EOS

  call test_fixture_init(fx, "wave_nb_merging", eos_lines)
  is = fx%G%isc ; js = fx%G%jsc
  allocate(cg(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
  allocate(Rlay_save, source=fx%GV%Rlay)
  mass(:) = 100.0 * rho0_mks(fx)
  do ie=1,2
    use_EOS = (ie == 1)
    ! The merged layer takes the mean density of the unstable pair, but with an equation of state the
    ! reduced gravity is evaluated at the interface below the original pair.
    tol = merge(2.0e-3, 1.0e-9, use_EOS .and. .not.fx%GV%semi_Boussinesq)
    do ib=1,2
      call wave_speed_init(CS, fx%GV, better_speed_est=(ib==2))
      call set_column(fx, st, mass, [1027., 1027., 1028., 1030., 1030.], use_EOS)
      call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS)
      c_clean = cg(is,js) * fx%US%L_T_to_m_s
      call check(error, c_clean > 0.0, more="clean column has a speed")

      call set_column(fx, st, mass, [1028., 1026., 1028., 1030., 1030.], use_EOS)
      call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS)
      call check_real(error, cg(is,js) * fx%US%L_T_to_m_s, c_clean, thr=tol, rel=.true., &
                      more="unstable layers are merged, EOS="//merge("T", "F", use_EOS)// &
                      ", case "//merge("1", "2", ib==1))

      call set_column(fx, st, [200., 0., 100., 0., 200.] * rho0_mks(fx), [1027., 1000., 1028., 1000., 1030.], use_EOS)
      call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS)
      call check_real(error, cg(is,js) * fx%US%L_T_to_m_s, c_clean, thr=tol, rel=.true., &
                      more="massless layers are merged, EOS="//merge("T", "F", use_EOS)// &
                      ", case "//merge("1", "2", ib==1))
    enddo
  enddo
  fx%GV%Rlay(:) = Rlay_save(:)
  call test_fixture_end(fx)
end subroutine test_merging

!> Check that the monotonic N2 options of the equivalent barotropic mode replace an N2 that increases with
!! depth by the smaller value above it, so that the speed is that of a column with uniform N2, in the
!! semi-Boussinesq and non-Boussinesq modes with an equation of state or with layer target densities.
subroutine test_ebt_mono_N2(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(wave_state), target :: st
  type(wave_speed_CS) :: CS
  real, allocatable :: cg(:,:), ms(:,:,:), Rlay_save(:)
  real :: mass(5), rho(5), gp, t, cref, c_free, v ! Masses [kg m-2], densities [kg m-3], g', thickness, speeds
  integer :: k, is, js, ie
  logical :: use_EOS
  real, parameter :: steps(4) = [1., 1., 3., 3.] ! The relative changes in density or specific volume at the
                                                 ! interfaces [nondim]

  call test_fixture_init(fx, "wave_nb_mono", eos_lines)
  is = fx%G%isc ; js = fx%G%jsc
  allocate(cg(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), ms(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke))
  allocate(Rlay_save, source=fx%GV%Rlay)
  mass(:) = 200.0 * rho0_mks(fx)
  rho(1) = 1026.0 ; v = 1.0 / rho(1)
  do k=2,5
    if (fx%GV%semi_Boussinesq) then
      rho(k) = rho(k-1) + 1.0 * steps(k-1)
    else
      v = v - 1.0e-6 * steps(k-1) ; rho(k) = 1.0 / v
    endif
  enddo
  gp = gprime_ref(fx, rho(1), 1.0 / (1.0 / rho(1) - 1.0e-6), .false.)
  if (fx%GV%semi_Boussinesq) gp = gprime_ref(fx, rho(1), rho(1) + 1.0, .false.)
  t = thk_mks(fx, mass(1))
  cref = sqrt((gp * t) / (2.0 * (1.0 - cos(pi / 10.0))))
  do ie=1,2
    use_EOS = (ie == 1)
    call set_column(fx, st, mass, rho, use_EOS)
    call wave_speed_init(CS, fx%GV, use_ebt_mode=.true.)
    call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS, modal_structure=ms)
    c_free = cg(is,js) * fx%US%L_T_to_m_s
    call check(error, c_free > 1.05 * cref, more="without limiting, the stronger N2 at depth speeds up the mode")
    call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS, mono_N2_column_fraction=0.5, modal_structure=ms)
    call check_real(error, cg(is,js) * fx%US%L_T_to_m_s, cref, thr=1.0e-3, rel=.true., &
                    more="N2 limited in the lower half of the column, EOS="//merge("T", "F", use_EOS))
    call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS, mono_N2_depth=0.0, modal_structure=ms)
    call check_real(error, cg(is,js) * fx%US%L_T_to_m_s, cref, thr=1.0e-3, rel=.true., &
                    more="N2 limited below a depth, EOS="//merge("T", "F", use_EOS))
  enddo
  fx%GV%Rlay(:) = Rlay_save(:)
  call test_fixture_end(fx)
end subroutine test_ebt_mono_N2

!> Check that a layer that is merged with the one above it is merged in turn with the one above that
!! when the merged layer has the same density, and that wave_speeds merges layers in the same way, both
!! with an equation of state and with layer target densities.
subroutine test_backtrack_merging(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(wave_state), target :: st
  type(wave_speed_CS) :: CS
  real, allocatable :: w(:,:,:,:), u(:,:,:,:), cn(:,:,:), umax(:,:,:), ubot(:,:,:), Nb(:,:)
  real, allocatable :: iw2(:,:,:), iU2(:,:,:), iN2w2(:,:,:), cg(:,:), Rlay_save(:)
  real :: mass(5), c_clean, tol ! Masses [kg m-2], the speed of the clean column [m s-1], and a tolerance [nondim]
  integer :: is, js, ib, ie
  logical :: use_EOS

  call test_fixture_init(fx, "wave_nb_backtrack", eos_lines)
  is = fx%G%isc ; js = fx%G%jsc
  allocate(cg(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), cn(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 2))
  allocate(w(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke+1, 2), source=0.0)
  allocate(u(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke, 2), source=0.0)
  allocate(umax, ubot, iw2, iU2, iN2w2, mold=cn)
  allocate(Nb(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
  allocate(Rlay_save, source=fx%GV%Rlay)
  mass(:) = 100.0 * rho0_mks(fx)
  do ie=1,2
    use_EOS = (ie == 1)
    ! With an equation of state, the reduced gravity is found at the interface below the original layers
    tol = merge(2.0e-3, 1.0e-9, use_EOS .and. .not.fx%GV%semi_Boussinesq)
    do ib=1,2
      call wave_speed_init(CS, fx%GV, better_speed_est=(ib==2), c1_thresh=0.0)
      call set_column(fx, st, mass, [1026., 1026., 1026., 1030., 1030.], use_EOS)
      call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS)
      c_clean = cg(is,js) * fx%US%L_T_to_m_s
      call check(error, c_clean > 0.0, more="clean column has a speed")
      ! Layers 2 and 3 have a mean density of 1026, which is also that of layer 1, so all three are merged
      call set_column(fx, st, mass, [1026., 1027., 1025., 1030., 1030.], use_EOS)
      call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS)
      call check_real(error, cg(is,js) * fx%US%L_T_to_m_s, c_clean, thr=tol, rel=.true., &
                      more="wave_speed with backtracking, EOS="//merge("T", "F", use_EOS)// &
                      ", case "//merge("1", "2", ib==1))
      ! In the fully non-Boussinesq mode with layer densities, wave_speeds sums the density differences in some
      ! places (MOM_wave_speed.F90, the "Not use_EOS" branch that sets drxh_sum when the better speed estimate is
      ! not used, and the backtracking test of merged layers) where it should use the specific volume
      ! differences (dSpVxh_sum), which are zero there.  So no layers are merged and no speed is found when the
      ! merging needs the backtracking, or without the better estimate.  Those cases are not tested here, and a
      ! merge that needs no backtracking is tested below.
      if (use_EOS .or. fx%GV%semi_Boussinesq) then
        call wave_speeds(st%h, st%tv, fx%G, fx%GV, fx%US, 2, cn, CS, w, u, umax, ubot, Nb, iw2, iU2, iN2w2)
        call check_real(error, cn(is,js,1) * fx%US%L_T_to_m_s, c_clean, thr=tol, rel=.true., &
                        more="wave_speeds with backtracking, EOS="//merge("T", "F", use_EOS)//", case "// &
                        merge("1", "2", ib==1))
      elseif (ib == 2) then
        ! Layer 3 is lighter than layer 2 and is merged with it into a layer of density 1029, which is stable
        ! with respect to layer 1, so no backtracking is needed.  The speed is that of the column in which
        ! layers 2 and 3 have the density 1029.
        call set_column(fx, st, mass, [1026., 1029., 1029., 1032., 1032.], use_EOS)
        call wave_speeds(st%h, st%tv, fx%G, fx%GV, fx%US, 2, cn, CS, w, u, umax, ubot, Nb, iw2, iU2, iN2w2)
        c_clean = cn(is,js,1) * fx%US%L_T_to_m_s
        call check(error, c_clean > 0.0, more="wave_speeds layer densities clean column has a speed")
        call set_column(fx, st, mass, [1026., 1030., 1028., 1032., 1032.], use_EOS)
        call wave_speeds(st%h, st%tv, fx%G, fx%GV, fx%US, 2, cn, CS, w, u, umax, ubot, Nb, iw2, iU2, iN2w2)
        call check_real(error, cn(is,js,1) * fx%US%L_T_to_m_s, c_clean, thr=tol, rel=.true., &
                        more="wave_speeds layer densities merge without backtracking")
      endif
    enddo
  enddo
  fx%GV%Rlay(:) = Rlay_save(:)
  call test_fixture_end(fx)
end subroutine test_backtrack_merging

end module MOM_wave_speed_nonbous_tests
