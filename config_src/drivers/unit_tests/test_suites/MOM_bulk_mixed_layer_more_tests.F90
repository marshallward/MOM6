! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Further tests of the bulk mixed layer, of options that the other tests of the module do not use: limits on the
!! detrainment of the buffer layers and on the extrapolation of the properties of the buffer layers, the tolerance for
!! splitting the buffer layers, river mixing with the non-Boussinesq energetics, and the friction velocity under an ice
!! shelf in the Ekman layer of the mixed layers.
!!
!! The detrainment and the splitting of the buffer layers into the interior layers have no closed form, so the tests of
!! the options check what must hold for any option: the budgets of mass, heat and salt, the thicknesses that follow from
!! the entrainments, no negative thicknesses, and stable layers below the buffer layers.  The other tests have closed
!! forms, as for the other tests of the bulk mixed layer.
module MOM_bulk_mixed_layer_more_tests

use MOM_bulk_mixed_layer_tests, only : bml_case, set_up_case, tear_down_case, reset_case, set_ustar, set_heating
use MOM_bulk_mixed_layer_tests, only : base_lines, dt_s, Rho0_mks, mstar, run_bml, check_result, count_inversions
use MOM_bulk_mixed_layer_tests, only : set_water, g_mks, sal_of_rho, col_rho0
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end, shared_grid_copy
use MOM_test_fixture, only : save_shared_grid, restore_shared_grid, set_test_fplane
use MOM_testdrive_utils, only : check, check_real, to_string
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

contains

!> Collect the tests of the options of the bulk mixed layer
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("options of the detrainment of the buffer layers", test_detrain_options), &
    new_unittest("random states with the options of the detrainment", test_random_options), &
    new_unittest("river mixing with the non-Boussinesq energetics", test_rivermix_nonbous), &
    new_unittest("Ekman layer with the friction velocity under an ice shelf", test_ekman_shelf) ]
end subroutine collect_tests

!> Run a range of strengths of cooling, heating and wind, with shortwave radiation that is all absorbed, for every
!! combination of one or two mixed layers and one or two buffer layers, with each of the sets of options that the other
!! tests do not use, which are about limiting the detrainment to the interior layers and extrapolating the
!! properties of the buffer layers.  The budgets of mass, heat and salt of every column are those of the fluxes, the
!! thicknesses follow from the entrainments, and the layers below the buffer layers remain stable.
subroutine test_detrain_options(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(bml_case), target :: bc ! The case
  real :: X(4,6), us(4,6), sw(4,6) ! The heat gain [degC m], friction velocity [m s-1] and shortwave flux [W m-2]
                   ! in the columns of each pass
  real :: dheat(4) ! The expected heat gain of each column [degC m]
  integer :: opt, nkml, nkbl, pass, i, is, js, n_neg
  character(len=60) :: lines(4, 6) ! The parameters of each set of options
  character(len=48) :: lab ! A label for the case

  X(:,1) = [-50.0, -150.0, -300.0, -600.0]
  X(:,2) = [-1000.0, -1500.0, -2500.0, -5000.0]
  X(:,3) = [20.0, 80.0, 300.0, 1000.0]
  X(:,4) = [-500.0, -200.0, -50.0, 0.0]
  X(:,5) = [0.0, -100.0, 100.0, -400.0]
  X(:,6) = [-250.0, -750.0, -2000.0, 0.0]
  us(:,:) = 0.01 ; us(:,5) = [0.05, 0.1, 0.2, 0.3] ; us(:,6) = [0.0, 0.02, 0.0, 0.1]
  sw(:,:) = 0.0 ; sw(:,4) = [300.0, 300.0, 300.0, 300.0] ; sw(:,6) = [0.0, 100.0, 0.0, 200.0]
  lines(:,:) = ''
  lines(1,1) = 'BUFFER_LAYER_EXTRAP_LIMIT = 0.5'
  lines(1,2) = 'BUFFER_SPLIT_RHO_TOL = 0.5'
  lines(1,3) = 'LIMIT_BUFFER_DETRAIN = True' ; lines(2,3) = 'ALLOWED_DETRAIN_TEMP_CHG = 0.05'
  lines(3,3) = 'ALLOWED_DETRAIN_SALT_CHG = 0.005'
  lines(1,4) = 'BML_NONBOUSINESQ = True' ; lines(2,4) = 'BUFFER_LAYER_EXTRAP_LIMIT = 0.5'
  lines(3,4) = 'BUFFER_SPLIT_RHO_TOL = 0.5'
  lines(1,5) = 'BML_NONBOUSINESQ = True' ; lines(2,5) = 'LIMIT_BUFFER_DETRAIN = True'
  lines(3,5) = 'ALLOWED_DETRAIN_TEMP_CHG = 0.05' ; lines(4,5) = 'ALLOWED_DETRAIN_SALT_CHG = 0.005'
  lines(1,6) = 'BUFFER_LAYER_HMIN_THICK = 5.0' ; lines(2,6) = 'BUFFER_LAYER_HMIN_REL = 0.2'
  lines(3,6) = 'BUFFER_LAY_DETRAIN_TIME = 1800.0' ; lines(4,6) = 'BUFFER_LAYER_EXTRAP_LIMIT = 0.3'
  do opt=1,6
    do nkml=1,2 ; do nkbl=1,2
      write(lab, '("options ",i1,", nkml=",i1,", nkbl=",i1)') opt, nkml, nkbl
      call test_fixture_init(fx, "bml_more_sweep_"//to_string(opt)//to_string(nkml)//to_string(nkbl), &
                             [ character(len=60) :: base_lines, lines(:,opt), 'ABSORB_ALL_SW = True', &
                               'ML_PRESORT_NK_CONV_ADJ = 1' ])
      call set_up_case(fx, bc, nkml, nkbl)
      is = fx%G%isc ; js = fx%G%jsc
      n_neg = 0
      do pass=1,6
        call reset_case(fx, bc)
        do i=1,4
          call set_ustar(fx, bc, i, us(i,pass))
          call set_heating(fx, bc, i, X(i,pass))
          bc%st%fluxes%sw(is+i-1,:) = sw(i,pass) * fx%US%W_m2_to_QRZ_T
          bc%optics%sw_pen_band(1,is+i-1,:) = 0.6 * sw(i,pass) * fx%US%W_m2_to_QRZ_T
        enddo
        call run_bml(fx, bc)
        dheat(:) = X(:,pass) + sw(:,pass) * dt_s / (Rho0_mks * 3992.0)
        call check_result(error, fx, bc, trim(lab)//", pass "//to_string(pass), dmass=[0.0, 0.0, 0.0, 0.0], &
                          dheat=dheat, dsalt=[0.0, 0.0, 0.0, 0.0])
        do i=1,4 ; n_neg = n_neg + count_inversions(fx, bc, is+i-1, js) ; enddo
      enddo
      call check(error, n_neg, 0, more=trim(lab)//": the layers below the mixed and buffer layers are stable")
      call tear_down_case(fx, bc)
      call test_fixture_end(fx)
    enddo ; enddo
  enddo
end subroutine test_detrain_options

!> Random states of the mixed and buffer layers (thicknesses, temperatures and densities, including water that is
!! denser than the interior layers and some massless layers) under random heat, shortwave, water and wind forcing,
!! with the sets of options of the detrainment and the sorting of the layers.  The result is not known in closed form,
!! so the checks are those that hold for any state: the mass changes by the water fluxes, the thicknesses follow from
!! the entrainments, no thickness is negative and the mixed layers are uniform.  (With limits on the detrainment, or
!! resorting, the heat and salt of the column are not conserved by the layers, so they are not checked.)
subroutine test_random_options(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(bml_case), target :: bc ! The case
  integer(kind=8) :: seed ! The state of the random number generator
  real :: dmass(4) ! The expected mass change of each column [m]
  real :: rho, T1, h_k, X, sw, E, P ! Temporaries: the density [kg m-3], temperature [degC], thickness [m], heat gain
                   ! [degC m], shortwave flux [W m-2], evaporation and precipitation [kg m-2 s-1]
  integer :: opt, nkml, nkbl, pass, i, k, is
  character(len=60) :: lines(4, 5) ! The parameters of each set of options
  character(len=48) :: lab ! A label for the case

  seed = 4321_8
  lines(:,:) = ''
  lines(1,1) = 'BUFFER_LAYER_EXTRAP_LIMIT = 0.5' ; lines(2,1) = 'BUFFER_SPLIT_RHO_TOL = 0.5'
  lines(1,2) = 'LIMIT_BUFFER_DETRAIN = True' ; lines(2,2) = 'ALLOWED_DETRAIN_TEMP_CHG = 0.05'
  lines(3,2) = 'ALLOWED_DETRAIN_SALT_CHG = 0.005' ; lines(4,2) = 'BUFFER_LAYER_EXTRAP_LIMIT = 0.2'
  lines(1,3) = 'ML_RESORT = True' ; lines(2,3) = 'BUFFER_SPLIT_RHO_TOL = 0.5'
  lines(3,3) = 'BUFFER_LAYER_EXTRAP_LIMIT = 0.5'
  lines(1,4) = 'BML_NONBOUSINESQ = True' ; lines(2,4) = 'LIMIT_BUFFER_DETRAIN = True'
  lines(3,4) = 'ALLOWED_DETRAIN_TEMP_CHG = 0.05' ; lines(4,4) = 'BUFFER_LAYER_EXTRAP_LIMIT = 0.5'
  lines(1,5) = 'ML_RESORT = True' ; lines(2,5) = 'BUFFER_SPLIT_RHO_TOL = 0.01'
  lines(3,5) = 'LIMIT_BUFFER_DETRAIN = True' ; lines(4,5) = 'ALLOWED_DETRAIN_SALT_CHG = 0.001'
  do opt=1,5
    do nkml=1,2 ; do nkbl=2,2
      write(lab, '("random options ",i1,", nkml=",i1,", nkbl=",i1)') opt, nkml, nkbl
      call test_fixture_init(fx, "bml_more_rand_"//to_string(opt)//to_string(nkml)//to_string(nkbl), &
                             [ character(len=60) :: base_lines, lines(:,opt), 'ABSORB_ALL_SW = True', &
                               'ML_PRESORT_NK_CONV_ADJ = 1' ])
      call set_up_case(fx, bc, nkml, nkbl)
      is = fx%G%isc
      do pass=1,16
        call reset_case(fx, bc)
        bc%st%fluxes%evap(:,:) = 0.0 ; bc%st%fluxes%lprec(:,:) = 0.0
        do i=1,4
          do k=1,bc%nkmb
            h_k = 1.0 + 39.0 * rand_next(seed)
            if (rand_next(seed) < 0.1) h_k = 0.0
            T1 = 4.0 + 12.0 * rand_next(seed)
            rho = 1033.5 + 4.0 * rand_next(seed)
            bc%st%h(is+i-1,:,k) = h_k * fx%GV%m_to_H
            bc%st%tv%T(is+i-1,:,k) = T1 * fx%US%degC_to_C
            bc%st%tv%S(is+i-1,:,k) = sal_of_rho(rho, T1) * fx%US%ppt_to_S
          enddo
          do k=bc%nkmb+1,fx%GV%ke
            bc%st%h(is+i-1,:,k) = (5.0 + 25.0 * rand_next(seed)) * fx%GV%m_to_H
          enddo
          X = -300.0 + 400.0 * rand_next(seed) ; sw = 0.0 ; E = 0.0 ; P = 0.0
          if (rand_next(seed) < 0.5) sw = 600.0 * rand_next(seed)
          if (rand_next(seed) < 0.3) E = 0.03 * rand_next(seed)
          if (rand_next(seed) < 0.3) P = 0.03 * rand_next(seed)
          call set_ustar(fx, bc, i, 0.1 * rand_next(seed)**2)
          call set_heating(fx, bc, i, X)
          call set_water(fx, bc, i, E, P)
          bc%st%fluxes%sw(is+i-1,:) = sw * fx%US%W_m2_to_QRZ_T
          bc%optics%sw_pen_band(1,is+i-1,:) = 0.6 * sw * fx%US%W_m2_to_QRZ_T
          dmass(i) = (P - E) * dt_s / Rho0_mks
        enddo
        bc%h0 = bc%st%h ; bc%T0 = bc%st%tv%T ; bc%S0 = bc%st%tv%S
        call run_bml(fx, bc)
        call check_result(error, fx, bc, trim(lab), dmass=dmass)
      enddo
      call tear_down_case(fx, bc)
      call test_fixture_end(fx)
    enddo ; enddo
  enddo
end subroutine test_random_options

!> The next number of a simple deterministic pseudo-random sequence, uniform in [0,1) [nondim]
real function rand_next(state)
  integer(kind=8), intent(inout) :: state !< The state of the generator

  state = modulo(1103515245_8 * state + 12345_8, 2147483648_8)
  rand_next = real(state) / 2147483648.0
end function rand_next

!> River mixing in a model with the non-Boussinesq energetics.  The turbulent kinetic energy that rivers add is
!! 0.5 D g (dSpV/dS) runoff S dt, which is the energy of the Boussinesq case with the specific volume of the water
!! for the reference density.  The runoff is the same in the two runs, with and without river mixing, and so are the
!! layers, so the difference of the thicknesses of the mixed layer is that energy over the work to entrain a unit
!! of the second layer, g Rho0 H (1/R1 - 1/R2) / 2 for a mixed layer of thickness H and density R1 and a layer of
!! density R2 (the same non-Boussinesq energetics as the wind in the other test).  The density of the mixed layer is
!! that of the mixture of the first layer, at 25 degC with the salinity that gives 1034 kg m-3, and the runoff
!! that is fresh and at the temperature of the layer.
subroutine test_rivermix_nonbous(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(bml_case), target :: bc ! The case
  real :: runoff, ustar, S1, m, H1, tke_river, R1, Rmix, R2, dRL, Hml_with, Hml_without ! The runoff
                   ! [kg m-2 s-1], the friction velocity [m s-1], the salinity of the layer [ppt], the thickness
                   ! of the runoff [m], of the mixed layer [m], the river TKE [m3 s-2], the densities of the first
                   ! layer, the mixed layer and the second layer [kg m-3], the work per unit of entrainment
                   ! [m2 s-2] and the thickness of the mixed layer with and without river mixing [m]
  real :: g ! The gravitational acceleration [m s-2]
  integer :: is, js, pass

  runoff = 0.04 ; ustar = 0.02
  do pass=1,2
    if (pass == 1) then
      call test_fixture_init(fx, "bml_rmnb_with", [ character(len=60) :: base_lines, 'DO_RIVERMIX = True', &
          'RIVERMIX_DEPTH = 10.0', 'BML_NONBOUSINESQ = True' ])
    else
      call test_fixture_init(fx, "bml_rmnb_without", [ character(len=60) :: base_lines, &
          'BML_NONBOUSINESQ = True' ])
    endif
    call set_up_case(fx, bc, 1, 1)
    g = g_mks(fx)
    is = fx%G%isc ; js = fx%G%jsc
    bc%st%tv%T(:,:,1) = 25.0 * fx%US%degC_to_C
    S1 = sal_of_rho(1034.0, 25.0)
    bc%st%tv%S(:,:,1) = S1 * fx%US%ppt_to_S
    bc%T0 = bc%st%tv%T ; bc%S0 = bc%st%tv%S
    call set_ustar(fx, bc, 1, ustar) ; call set_ustar(fx, bc, 2, ustar)
    bc%st%fluxes%lrunoff(is+1,:) = runoff * (fx%US%kg_m3_to_R * fx%US%m_to_Z * fx%US%T_to_s)
    call run_bml(fx, bc)
    if (pass == 1) then ; Hml_with = bc%Hml(is+1,js) * fx%GV%H_to_m
    else ; Hml_without = bc%Hml(is+1,js) * fx%GV%H_to_m ; endif
    if (pass == 1) then
      call check(error, bc%CS%nonBous_energetics, .true., more="the non-Boussinesq energetics are used")
      ! The column with no runoff is not changed by the rivers
      call check_real(error, bc%Hml(is,js) * fx%GV%H_to_m, Hml_without_ref(fx, bc, ustar), rel=.true., &
                      thr=1.0e-8, more="a column without runoff is not changed by river mixing [m]")
    endif
    call tear_down_case(fx, bc)
    call test_fixture_end(fx)
  enddo
  m = runoff * dt_s / Rho0_mks
  H1 = 20.0 + m
  R1 = 1034.0
  Rmix = (1037.0 - 0.2*25.0 + 0.8*S1*20.0/H1)
  R2 = 1034.5
  tke_river = 0.5 * 10.0 * g * 0.8 / R1**2 * runoff * S1 * dt_s
  call check(error, Hml_with > Hml_without, .true., more="river mixing deepens the mixed layer with runoff")
  dRL = 0.5 * g * Rho0_mks * H1 * (1.0/Rmix - 1.0/R2)
  ! The difference is that of two depths of about 20 m, each with a relative rounding of about 1e-9, so it agrees
  ! with the closed form to about 1e-7 of its value (0.137 m); the tolerance is 1e-6 of it.
  call check_real(error, Hml_with - Hml_without, tke_river / dRL, rel=.true., thr=1.0e-6, &
                  more="the deepening by river mixing is the river TKE over the work per unit of entrainment [m]")
contains
  !> The thickness of the mixed layer of the column without runoff with the same wind [m]
  real function Hml_without_ref(fx, bc, ustar)
    type(test_fixture_type), intent(in) :: fx !< The model setup
    type(bml_case),          intent(in) :: bc !< The case
    real,                    intent(in) :: ustar !< The friction velocity [m s-1]
    real :: R1, R2, dRL ! The densities of the first two layers [kg m-3] and the work per unit of entrainment [m2 s-2]

    R1 = col_rho0(fx, bc, fx%G%isc, fx%G%jsc, 1) ; R2 = col_rho0(fx, bc, fx%G%isc, fx%G%jsc, 2)
    dRL = 0.5 * g_mks(fx) * Rho0_mks * 20.0 * (1.0/R1 - 1.0/R2)
    Hml_without_ref = 20.0 + mstar * ustar**3 * dt_s / dRL
  end function Hml_without_ref
end subroutine test_rivermix_nonbous

!> The friction velocity under an ice shelf, weighted by the fraction of the cell that is covered, sets the thickness
!! of the top of the mixed layers when the Ekman layer is resolved: H / (3 + sqrt(|f| H (|f| H + 2 k u) / (k u)^2))
!! with the weighted friction velocity u.  The shelf friction velocity is used with or without the average specific
!! volume of the water, which is the reciprocal of the reference density here, so the two cases are the same.
subroutine test_ekman_shelf(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(bml_case), target :: bc ! The case
  type(shared_grid_copy) :: gcopy ! A copy of the shared grid, to restore after the Coriolis parameter is set
  real :: f0, frac(4), u_ocn, u_shelf, kU, H_ml, absf_H, h1_exp ! The Coriolis parameter [s-1], the shelf fraction
                   ! [nondim], the two friction velocities [m s-1], the von Karman constant times the friction velocity
                   ! [m s-1], the thickness of the mixed layer [m], the nondimensional |f| H and the expected
                   ! thickness of the top mixed layer [m]
  integer :: i, is, js, pass

  f0 = 1.0e-4 ; frac = [0.0, 0.5, 1.0, 0.25] ; u_ocn = 0.01 ; u_shelf = 0.03
  do pass=1,2
    call test_fixture_init(fx, "bml_ekman_shelf"//to_string(pass), [ character(len=60) :: base_lines, &
        'RESOLVE_EKMAN = True', 'ML_OMEGA_FRAC = 0.5' ])
    call set_up_case(fx, bc, 2, 1, shelf=.true.)
    is = fx%G%isc ; js = fx%G%jsc
    if (pass == 2) then
      allocate(bc%st%tv%SpV_avg(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=1.0/(Rho0_mks*fx%US%kg_m3_to_R))
    endif
    call save_shared_grid(fx, gcopy)
    call set_test_fplane(fx, f0 * fx%US%T_to_s)
    do i=1,4
      call set_ustar(fx, bc, i, u_ocn)
      bc%st%fluxes%ustar_shelf(is+i-1,:) = u_shelf * fx%US%m_to_Z * fx%US%T_to_s
      bc%st%fluxes%frac_shelf_h(is+i-1,:) = frac(i)
    enddo
    call run_bml(fx, bc)
    call check_result(error, fx, bc, "Ekman with shelf", dmass=[0.0, 0.0, 0.0, 0.0])
    do i=1,4
      H_ml = (bc%st%h(is+i-1,js,1) + bc%st%h(is+i-1,js,2)) * fx%GV%H_to_m
      kU = bc%CS%vonKar * ((1.0 - frac(i)) * u_ocn + frac(i) * u_shelf)
      absf_H = f0 * H_ml
      h1_exp = H_ml / (3.0 + sqrt(absf_H * (absf_H + 2.0*kU) / kU**2))
      call check_real(error, bc%st%h(is+i-1,js,1) * fx%GV%H_to_m, h1_exp, rel=.true., thr=1.0e-9, &
                      more="the top mixed layer thickness resolves the Ekman layer with the shelf friction [m]")
    enddo
    call restore_shared_grid(fx, gcopy)
    call tear_down_case(fx, bc)
    call test_fixture_end(fx)
  enddo
end subroutine test_ekman_shelf

end module MOM_bulk_mixed_layer_more_tests
