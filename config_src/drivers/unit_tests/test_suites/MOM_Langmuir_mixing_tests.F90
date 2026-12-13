! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the Langmuir turbulence enhancements of the boundary layer mixing in the KPP and ePBL
!! parameterizations, which are driven by the Stokes drift of the surface wave interface.
!!
!! The waves have a single band of surface Stokes drift with a prescribed wavenumber and amplitude, so that the
!! Langmuir number, La = sqrt(ustar / u_stokes), can be found by hand and varied at will.  The tests check that
!! the Langmuir numbers that the two parameterizations compute are the analytic ones, that the enhancements of
!! the diffusivity, the unresolved shear and mstar follow their documented formulas, that the boundary layer
!! deepens and the mixing increases monotonically as the Langmuir number decreases, and that a vanishing Stokes
!! drift (a very large Langmuir number) recovers the solution without Langmuir turbulence.
module MOM_Langmuir_mixing_tests

use MOM_CVMix_KPP, only : KPP_CS, register_KPP_restarts, KPP_init, KPP_compute_BLD, KPP_calculate, KPP_end
use MOM_CVMix_KPP, only : KPP_get_BLD
use MOM_energetic_PBL, only : energetic_PBL_CS, energetic_PBL_end, ePBL_column, ePBL_column_diags
use MOM_energetic_PBL_driver_tests, only : set_up_state, eos_lines, dt_s
use MOM_EOS, only : EOS_type, EOS_init, calculate_specific_vol_derivs
use MOM_restart, only : MOM_restart_CS
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, to_string
use MOM_time_manager, only : set_time
use MOM_variables, only : thermo_var_ptrs
use MOM_wave_interface, only : wave_parameters_CS, MOM_wave_interface_init, Update_Surface_Waves, Waves_end
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

integer, parameter :: nz = 5 !< The number of layers in the fixture grid
real, parameter :: dz_m = 10.0 !< The thickness of each layer [m]
real, parameter :: kw_band = 0.2 !< The wavenumber of the single band of surface Stokes drift [m-1]
real, parameter :: kw_long = 1.0e-7 !< The wavenumber of the band of the ePBL tests, which is so small that the
                                     !! Stokes drift is uniform over the depth of the column [m-1]
real, parameter :: dTdk_kpp = 6.0e-4 !< The temperature decrease per layer in the KPP tests, which makes a weak
                                      !! stratification so that the boundary layer is several layers deep [degC]
real, parameter :: ustar_kpp = 0.01 !< The friction velocity of the KPP tests [m s-1]
real, parameter :: La_stk_bg = 1.0e-10 !< The default background Stokes drift in the Langmuir number [m s-1]
real, parameter :: La_min = 0.05 !< The default lower bound on the Langmuir number [nondim]

!> The thermodynamic state of a KPP test, which the thermo_var_ptrs points to
type :: kpp_state
  type(EOS_type) :: EOS !< The equation of state
  type(thermo_var_ptrs) :: tv !< The thermodynamic state
  real, allocatable :: T3(:,:,:) !< Temperature, which tv points to [C ~> degC]
  real, allocatable :: S3(:,:,:) !< Salinity, which tv points to [S ~> ppt]
end type kpp_state

!> The result of the boundary layer depth and diffusivity calculation of KPP at the first computational point
type :: kpp_result
  real :: BLD !< The boundary layer depth [m]
  real :: La_SL !< The surface layer Langmuir number that KPP used [nondim]
  real :: Kv(nz+1) !< The viscosity at interfaces [m2 s-1]
  real :: Kt(nz+1) !< The heat diffusivity at interfaces [m2 s-1]
end type kpp_result

contains

!> Collect the tests of the Langmuir turbulence in KPP and ePBL
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("KPP surface layer Langmuir number is the analytic band average of the Stokes drift", &
        test_kpp_la), &
    new_unittest("KPP viscosity enhancement follows the constant, VR12 and RW16 formulas", test_kpp_k), &
    new_unittest("KPP unresolved shear enhancement deepens the boundary layer as the Langmuir number falls", &
        test_kpp_vt2), &
    new_unittest("KPP with no Stokes drift recovers the solution without Langmuir turbulence", test_kpp_nowaves), &
    new_unittest("ePBL Langmuir number is the analytic Stokes drift value and includes misalignment", test_epbl_la), &
    new_unittest("ePBL mstar follows the rescaling and additive Langmuir formulas", test_epbl_mstar), &
    new_unittest("ePBL mixing increases monotonically as the Langmuir number falls", test_epbl_monotonic), &
    new_unittest("ePBL with no Stokes drift or no Langmuir scheme recovers the solution without it", &
        test_epbl_nowaves) ]
end subroutine collect_tests

!> Check that a value matches the expected value to a relative tolerance of 1e-10.
subroutine check_rel(error, actual, expected, more)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  real,             intent(in) :: actual   !< The value being tested [A]
  real,             intent(in) :: expected !< The expected value [A]
  character(len=*), intent(in) :: more     !< Context added to any failure message

  call check_real(error, actual, expected, more=more, thr=1.0e-10, rel=.true.)
end subroutine check_rel

!> The surface layer average of the Stokes drift of a single band, over a depth d, with the amplitude U0 at
!! the surface [m s-1], by hand: U0 (1 - exp(-2 k d)) / (2 k d).
real function band_mean(U0, d)
  real, intent(in) :: U0 !< The surface Stokes drift of the band [m s-1]
  real, intent(in) :: d  !< The depth of the average [m]

  band_mean = U0 * (-expm1_like(-2.0 * kw_band * d)) / (2.0 * kw_band * d)
end function band_mean

!> The value of exp(x) - 1, from the series for small x to avoid cancellation.
real function expm1_like(x)
  real, intent(in) :: x !< The argument [nondim]
  real :: term ! A term of the series [nondim]
  integer :: n

  if (abs(x) > 0.5) then
    expm1_like = exp(x) - 1.0
  else
    expm1_like = 0.0 ; term = 1.0
    do n=1,30
      term = term * x / real(n)
      expm1_like = expm1_like + term
    enddo
  endif
end function expm1_like

!> The Langmuir number for the friction velocity ustar [m s-1] and the average Stokes drift [m s-1] of the band
real function la_expect(ustar, stk)
  real, intent(in) :: ustar !< The friction velocity [m s-1]
  real, intent(in) :: stk   !< The surface layer averaged Stokes drift speed [m s-1]

  la_expect = max(La_min, sqrt(ustar / (stk + La_stk_bg)))
end function la_expect

!> The lines of the parameters of a single band of Stokes drift that is given in the input parameters.
function wave_lines(ux, uy, kw) result(lines)
  real, intent(in) :: ux !< The zonal Stokes drift of the band at the surface [m s-1]
  real, intent(in) :: uy !< The meridional Stokes drift of the band at the surface [m s-1]
  real, intent(in) :: kw !< The wavenumber of the band [m-1]
  character(len=80) :: lines(7) !< The parameters of the waves, as lines of MOM_input

  lines(1) = 'USE_WAVES = True'
  lines(2) = 'WAVE_METHOD = "SURFACE_BANDS"'
  lines(3) = 'SURFBAND_SOURCE = "INPUT"'
  lines(4) = 'SURFBAND_NB = 1'
  write(lines(5), '(a,es22.15)') 'SURFBAND_WAVENUMBERS = ', kw
  write(lines(6), '(a,es22.15)') 'SURFBAND_STOKES_X = ', ux
  write(lines(7), '(a,es22.15)') 'SURFBAND_STOKES_Y = ', uy
end function wave_lines

!> Set up the waves for a test from the parameters in the fixture, with the Stokes drift in their bands.
subroutine init_waves(fx, Waves)
  type(test_fixture_type), target, intent(inout) :: fx !< The model setup
  type(wave_parameters_CS), pointer :: Waves !< The wave control structure, which is allocated

  allocate(Waves)
  call MOM_wave_interface_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, Waves, fx%diag)
  call Update_Surface_Waves(fx%G, fx%GV, fx%US, fx%Time, set_time(60), Waves)
end subroutine init_waves

!> Set up the fixture with the waves and with KPP with the lines of its parameter block, and the state with a
!! temperature that decreases by dTdk per layer from 20 degC.
subroutine kpp_setup(fx, name, kpp_lines, ux, CS, st, Waves, dTdk, uy, extra)
  type(test_fixture_type), target, intent(inout) :: fx !< The model setup
  character(len=*),        intent(in)  :: name !< A name for the test
  character(len=*),        intent(in)  :: kpp_lines(:) !< The lines of the KPP parameter block
  real,                    intent(in)  :: ux   !< The zonal surface Stokes drift of the band [m s-1]
  type(KPP_CS), pointer                :: CS   !< The KPP control structure
  type(kpp_state), target, intent(inout) :: st !< The thermodynamic state
  type(wave_parameters_CS), pointer    :: Waves !< The wave control structure, which is allocated
  real,                    intent(in)  :: dTdk !< The temperature decrease per layer [degC]
  real,          optional, intent(in)  :: uy   !< The meridional surface Stokes drift of the band [m s-1]
  character(len=*), optional, intent(in) :: extra(:) !< Further parameters outside the KPP block
  ! Local variables
  type(MOM_restart_CS), pointer :: restart_CSp => NULL() ! The restart structure, which is not used
  character(len=80), allocatable :: lines(:) ! The parameters of the test
  logical :: use_kpp, passive ! The results of KPP_init
  real :: uy_in ! The meridional Stokes drift [m s-1]
  integer :: k

  uy_in = 0.0 ; if (present(uy)) uy_in = uy
  ! The Langmuir options of the CVMix parameters that are not enabled by the test are those of the previous
  ! call of KPP_init, because they are initialized local variables there, which are saved.  So that each test is
  ! independent of the order of the tests, any enhancement that a test does not use is enabled with a constant
  ! factor of 1, which does not change the solution.
  lines = [ character(len=80) :: 'USE_KPP = True', eos_lines, wave_lines(ux, uy_in, kw_band), 'KPP%', kpp_lines ]
  if (.not.any(index(kpp_lines, 'USE_KPP_LT_K') == 1)) &
    lines = [ character(len=80) :: lines, 'USE_KPP_LT_K = True', 'KPP_K_ENH_FAC = 1.0' ]
  if (.not.any(index(kpp_lines, 'USE_KPP_LT_VT2') == 1)) &
    lines = [ character(len=80) :: lines, 'USE_KPP_LT_VT2 = True', 'KPP_VT2_ENH_FAC = 1.0' ]
  lines = [ character(len=80) :: lines, '%KPP' ]
  if (present(extra)) lines = [ character(len=80) :: lines, extra ]
  call test_fixture_init(fx, name, lines)
  nullify(CS)
  call register_KPP_restarts(fx%G, fx%PF, restart_CSp, CS)
  use_kpp = KPP_init(fx%PF, fx%G, fx%GV, fx%US, fx%diag, fx%Time, CS, passive)
  call init_waves(fx, Waves)
  call EOS_init(fx%PF, st%EOS, fx%US)
  if (allocated(st%T3)) deallocate(st%T3)
  if (allocated(st%S3)) deallocate(st%S3)
  allocate(st%T3(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, nz), source=0.0)
  allocate(st%S3(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, nz), source=0.0)
  do k=1,nz
    st%T3(:,:,k) = (20.0 - dTdk * real(k-1)) * fx%US%degC_to_C
    st%S3(:,:,k) = 35.0 * fx%US%ppt_to_S
  enddo
  st%tv%eqn_of_state => st%EOS
  st%tv%T => st%T3 ; st%tv%S => st%S3
end subroutine kpp_setup

!> Find the KPP boundary layer depth and then the diffusivities for a uniform friction velocity and no buoyancy
!! forcing unless it is given, with the waves given, and return the results at the first computational point.
subroutine kpp_run(fx, CS, st, Waves, ustar, res, bflux)
  type(test_fixture_type), intent(inout) :: fx !< The model setup
  type(KPP_CS), pointer                  :: CS !< The KPP control structure
  type(kpp_state), intent(inout)         :: st !< The thermodynamic state
  type(wave_parameters_CS), pointer      :: Waves !< The wave control structure
  real,                    intent(in)    :: ustar !< The friction velocity [m s-1]
  type(kpp_result),        intent(out)   :: res !< The boundary layer depth and diffusivities
  real,          optional, intent(in)    :: bflux !< The surface buoyancy flux, which is negative when
                                                  !! destabilizing [m2 s-3]
  ! Local variables
  real, allocatable :: h3(:,:,:), u3(:,:,:), v3(:,:,:), us(:,:), bf3(:,:,:), Kt(:,:,:), Ks(:,:,:), Kv(:,:,:)
  real, allocatable :: nt(:,:,:), ns(:,:,:), bld_z(:,:)
  integer :: isd, ied, jsd, jed, i0, j0

  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed
  allocate(h3(isd:ied,jsd:jed,nz), source=dz_m * fx%GV%m_to_H)
  allocate(u3(fx%G%IsdB:fx%G%IedB,jsd:jed,nz), source=0.0)
  allocate(v3(isd:ied,fx%G%JsdB:fx%G%JedB,nz), source=0.0)
  allocate(us(isd:ied,jsd:jed), source=ustar * (fx%US%m_to_Z * fx%US%T_to_s))
  allocate(bf3(isd:ied,jsd:jed,nz+1), source=0.0)
  if (present(bflux)) bf3(:,:,1) = bflux * (fx%US%m_to_L**2 * fx%US%T_to_s**3)
  allocate(Kt(isd:ied,jsd:jed,nz+1), Ks(isd:ied,jsd:jed,nz+1), Kv(isd:ied,jsd:jed,nz+1), source=0.0)
  allocate(nt(isd:ied,jsd:jed,nz+1), ns(isd:ied,jsd:jed,nz+1), source=0.0)
  allocate(bld_z(isd:ied,jsd:jed), source=0.0)
  call KPP_compute_BLD(CS, fx%G, fx%GV, fx%US, h3, st%T3, st%S3, u3, v3, st%tv, us, bf3, Waves)
  call KPP_get_BLD(CS, bld_z, fx%G, fx%US, 1.0)
  call KPP_calculate(CS, fx%G, fx%GV, fx%US, h3, st%tv, us, bf3, Kt, Ks, Kv, nt, ns, Waves)
  i0 = fx%G%isc ; j0 = fx%G%jsc
  res%BLD = bld_z(i0,j0)
  res%La_SL = CS%La_SL(i0,j0)
  res%Kv(:) = Kv(i0,j0,:) * fx%GV%HZ_T_to_m2_s
  res%Kt(:) = Kt(i0,j0,:) * fx%GV%HZ_T_to_m2_s
end subroutine kpp_run

!> Release the KPP, the waves and the fixture of a test.
subroutine kpp_finish(fx, CS, Waves)
  type(test_fixture_type), intent(inout) :: fx !< The model setup
  type(KPP_CS), pointer                  :: CS !< The KPP control structure, which is deallocated
  type(wave_parameters_CS), pointer      :: Waves !< The wave control structure, which is deallocated

  call KPP_end(CS)
  call Waves_end(Waves)
  call test_fixture_end(fx)
end subroutine kpp_finish

!> The surface layer Langmuir number that KPP uses is that of the wave interface: the Stokes drift of the band,
!! averaged over 0.04 of the boundary layer depth guess (but not less than 0.1 m), where the guess is the larger
!! of KPP_LT_MLD_GUESS_MIN and the depth of the previous boundary layer.  It is not smaller than MIN_LANGMUIR.
subroutine test_kpp_la(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(kpp_state), target :: st ! The thermodynamic state
  type(KPP_CS), pointer :: CS => NULL() ! The KPP control structure
  type(wave_parameters_CS), pointer :: Waves => NULL() ! The waves
  type(kpp_result) :: res, res1 ! The results of the KPP calculation
  real :: ux, d, guess ! The surface Stokes drift [m s-1], the averaging depth and the guess of the depth [m]
  integer :: n
  real, parameter :: amps(3) = [0.02, 0.05, 0.11] ! The surface Stokes drifts of the tests [m s-1]

  ! The first guess is the minimum, 5 m, so that the averaging depth is 0.2 m.
  do n=1,3
    ux = amps(n)
    call kpp_setup(fx, "lang_kpp_la1", [character(len=60) :: 'USE_KPP_LT_K = True', 'KPP_LT_MLD_GUESS_MIN = 5.0'], &
                   ux, CS, st, Waves, dTdk_kpp)
    call kpp_run(fx, CS, st, Waves, ustar_kpp, res1)
    d = 0.04 * 5.0
    call check_rel(error, res1%La_SL, la_expect(ustar_kpp, band_mean(ux, d)), "La_SL from the minimum depth guess")
    call kpp_finish(fx, CS, Waves)
  enddo

  ! A guess that is so small that the minimum averaging depth of 0.1 m is used
  ux = 0.05
  call kpp_setup(fx, "lang_kpp_la2", [character(len=60) :: 'USE_KPP_LT_K = True', 'KPP_LT_MLD_GUESS_MIN = 1.0'], &
                 ux, CS, st, Waves, dTdk_kpp)
  call kpp_run(fx, CS, st, Waves, ustar_kpp, res)
  call check_rel(error, res%La_SL, la_expect(ustar_kpp, band_mean(ux, 0.1)), "La_SL averaged over 0.1 m")

  ! The second call uses the boundary layer depth of the first, and 0.04 of that depth is deeper than 0.1 m
  guess = res%BLD
  call check(error, 0.04 * guess > 0.1, .true., more="the boundary layer of the test is deeper than 2.5 m")
  call kpp_run(fx, CS, st, Waves, ustar_kpp, res1)
  call check_rel(error, res1%La_SL, la_expect(ustar_kpp, band_mean(ux, 0.04 * guess)), &
                 "La_SL averaged over 0.04 of the previous boundary layer depth")
  call kpp_finish(fx, CS, Waves)

  ! A tiny friction velocity with the same Stokes drift gives a Langmuir number below the lower bound.
  call kpp_setup(fx, "lang_kpp_la3", [character(len=60) :: 'USE_KPP_LT_K = True', 'KPP_LT_MLD_GUESS_MIN = 1.0'], &
                 0.05, CS, st, Waves, dTdk_kpp)
  call kpp_run(fx, CS, st, Waves, 1.0e-6, res)
  call check_rel(error, res%La_SL, La_min, "La_SL is bounded by MIN_LANGMUIR")
  call kpp_finish(fx, CS, Waves)

  ! The bound of the wave interface can be changed
  call kpp_setup(fx, "lang_kpp_la4", [character(len=60) :: 'USE_KPP_LT_K = True'], &
                 0.05, CS, st, Waves, dTdk_kpp, extra=[character(len=80) :: 'MIN_LANGMUIR = 0.2'])
  call kpp_run(fx, CS, st, Waves, 1.0e-3, res)
  call check_rel(error, res%La_SL, 0.2, "La_SL is bounded by the value of MIN_LANGMUIR")
  call kpp_finish(fx, CS, Waves)
end subroutine test_kpp_la

!> The enhancement of the diffusivity with the K methods: the constant method multiplies the viscosity and the
!! diffusivities of the run without enhancement by KPP_K_ENH_FAC, the VR12 method by sqrt(1 + (1.5 La)^-2 + (5.4 La)^-4)
!! and RW16 by min(2.25, 1 + 1/La), with the surface layer Langmuir number La.  The boundary layer depth is not
!! changed by the enhancement of the diffusivities.
subroutine test_kpp_k(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(kpp_state), target :: st ! The thermodynamic state
  type(KPP_CS), pointer :: CS => NULL() ! The KPP control structure
  type(wave_parameters_CS), pointer :: Waves => NULL() ! The waves
  type(kpp_result) :: base, res ! The results without and with the enhancement
  real :: ux, La, enh, prev ! The Stokes drift [m s-1], Langmuir number, expected enhancement and previous one [nondim]
  real :: sigma, enh_K ! The fractional depth in the boundary layer and the enhancement at an interface [nondim]
  integer :: n, m, K
  real, parameter :: amps(5) = [0.0004, 0.004, 0.02, 0.06, 0.2] ! The surface Stokes drifts of the tests [m s-1]
  character(len=12), parameter :: methods(3) = [ character(len=12) :: 'CONSTANT', 'VR12', 'RW16' ]

  do m=1,3
    prev = 0.0
    do n=1,5
      ux = amps(n)
      call kpp_setup(fx, "lang_kpp_k0", [character(len=60) :: 'KPP_LT_MLD_GUESS_MIN = 5.0'], &
                     ux, CS, st, Waves, dTdk_kpp)
      call kpp_run(fx, CS, st, Waves, ustar_kpp, base)
      call kpp_finish(fx, CS, Waves)
      call kpp_setup(fx, "lang_kpp_k1", [character(len=60) :: 'USE_KPP_LT_K = True', &
          'KPP_LT_K_METHOD = "'//trim(methods(m))//'"', 'KPP_K_ENH_FAC = 1.7', 'KPP_LT_MLD_GUESS_MIN = 5.0'], &
          ux, CS, st, Waves, dTdk_kpp)
      call kpp_run(fx, CS, st, Waves, ustar_kpp, res)
      La = la_expect(ustar_kpp, band_mean(ux, 0.2))
      call check_rel(error, res%La_SL, La, "Langmuir number of the viscosity enhancement")
      select case (m)
        case (1) ; enh = 1.7
        case (2) ; enh = sqrt(1.0 + (1.5*La)**(-2) + (5.4*La)**(-4))
        case (3) ; enh = min(2.25, 1.0 + 1.0/La)
      end select
      call check_rel(error, res%BLD, base%BLD, "boundary layer depth is not changed by enhancing the diffusivity")
      call check(error, maxval(base%Kv) > 0.0, .true., more="the run without enhancement has a viscosity")
      do K=1,nz+1
        if (m == 3) then
          ! The RW16 enhancement is shaped by sigma (1 - sigma)^2 / (4/27) of the depth in the boundary layer, and
          ! is not applied below it.
          if (real(K-1)*dz_m >= res%BLD) cycle
          sigma = real(K-1)*dz_m / res%BLD
          enh_K = 1.0 + (sigma * (1.0 - sigma)**2) / (4.0/27.0) * (enh - 1.0)
        else
          enh_K = enh
        endif
        call check_real(error, res%Kv(K), enh_K * base%Kv(K), more=trim(methods(m))//" enhanced viscosity", &
                        thr=1.0e-7, rel=.true.)
        call check_real(error, res%Kt(K), enh_K * base%Kt(K), more=trim(methods(m))//" enhanced heat diffusivity", &
                        thr=1.0e-7, rel=.true.)
      enddo
      call check(error, maxval(res%Kv) > maxval(base%Kv), .true., &
                 more=trim(methods(m))//" enhancement raises the viscosity")
      ! The enhancement does not decrease as the Stokes drift grows and the Langmuir number falls
      if (m > 1) call check(error, enh >= prev, .true., more=trim(methods(m))//" enhancement grows as La falls")
      if (m > 1) call check(error, enh > 1.0, .true., more=trim(methods(m))//" enhancement is more than 1")
      prev = enh
      call kpp_finish(fx, CS, Waves)
    enddo
  enddo

  ! The scaled shape of the enhancement is only used for the diagnostic of the enhancement: CVMix applies the
  ! enhancement, so that the diffusivities are those of the constant shape.
  call kpp_setup(fx, "lang_kpp_k2", [character(len=60) :: 'USE_KPP_LT_K = True', 'KPP_LT_K_METHOD = "VR12"', &
      'KPP_LT_MLD_GUESS_MIN = 5.0'], 0.02, CS, st, Waves, dTdk_kpp)
  call kpp_run(fx, CS, st, Waves, ustar_kpp, base)
  call kpp_finish(fx, CS, Waves)
  call kpp_setup(fx, "lang_kpp_k3", [character(len=60) :: 'USE_KPP_LT_K = True', 'KPP_LT_K_METHOD = "VR12"', &
      'KPP_LT_K_SHAPE = "SCALED"', 'KPP_LT_MLD_GUESS_MIN = 5.0'], 0.02, CS, st, Waves, dTdk_kpp)
  call kpp_run(fx, CS, st, Waves, ustar_kpp, res)
  do K=1,nz+1
    call check_real(error, res%Kv(K), base%Kv(K), more="scaled shape viscosity", thr=0.0)
  enddo
  call kpp_finish(fx, CS, Waves)

  ! The RW16 enhancement is capped at 2.25 for La < 0.8, which the strongest waves reach.
  call check_rel(error, min(2.25, 1.0 + 1.0/la_expect(ustar_kpp, band_mean(0.2, 0.2))), 2.25, &
                 "the strongest waves reach the RW16 cap")
end subroutine test_kpp_k

!> The enhancement of the unresolved shear in the bulk Richardson number of KPP lowers the Richardson number
!! and so deepens the boundary layer, increasingly as the Langmuir number falls, with all of the methods for the
!! enhancement of the unresolved shear.  The constant method with a factor of 1 is the same as having no
!! enhancement.
subroutine test_kpp_vt2(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(kpp_state), target :: st ! The thermodynamic state
  type(KPP_CS), pointer :: CS => NULL() ! The KPP control structure
  type(wave_parameters_CS), pointer :: Waves => NULL() ! The waves
  type(kpp_result) :: base, res, ref ! The results without and with the enhancement, and with the constant one
  real :: prev, ux, La, enh ! The previous boundary layer depth [m], the surface Stokes drift [m s-1], the
                           ! Langmuir number and the enhancement of the unresolved shear [nondim]
  character(len=60) :: factor_line ! The line of the parameter for the constant enhancement
  integer :: n, m
  real, parameter :: amps(5) = [0.0004, 0.004, 0.02, 0.06, 0.2] ! The surface Stokes drifts of the tests [m s-1]
  character(len=12), parameter :: methods(3) = [ character(len=12) :: 'CONSTANT', 'VR12', 'RW16' ]

  call kpp_setup(fx, "lang_kpp_vt0", [character(len=60) :: 'KPP_LT_MLD_GUESS_MIN = 5.0'], 0.0, CS, st, Waves, dTdk_kpp)
  call kpp_run(fx, CS, st, Waves, ustar_kpp, base)
  call kpp_finish(fx, CS, Waves)
  call check(error, (base%BLD > dz_m) .and. (base%BLD < 0.9*dz_m*real(nz)), .true., &
             more="the boundary layer without enhancement is inside the column, to be able to deepen")

  ! A constant enhancement of 1 changes nothing, and a larger one deepens the boundary layer
  call kpp_setup(fx, "lang_kpp_vt1", [character(len=60) :: 'USE_KPP_LT_VT2 = True', 'KPP_VT2_ENH_FAC = 1.0'], &
                 0.02, CS, st, Waves, dTdk_kpp)
  call kpp_run(fx, CS, st, Waves, ustar_kpp, res)
  call check_rel(error, res%BLD, base%BLD, "the constant unresolved shear enhancement of 1")
  call kpp_finish(fx, CS, Waves)
  prev = base%BLD
  do n=1,3
    call kpp_setup(fx, "lang_kpp_vt2", [character(len=60) :: 'USE_KPP_LT_VT2 = True', &
        'KPP_VT2_ENH_FAC = '//to_string(n + 1)//'.0'], 0.02, CS, st, Waves, dTdk_kpp)
    call kpp_run(fx, CS, st, Waves, ustar_kpp, res)
    call check(error, res%BLD > prev, .true., more="a larger constant unresolved shear enhancement deepens the layer")
    prev = res%BLD
    call kpp_finish(fx, CS, Waves)
  enddo

  do m=2,3
    prev = base%BLD
    do n=1,5
      ux = amps(n)
      call kpp_setup(fx, "lang_kpp_vt3", [character(len=60) :: 'USE_KPP_LT_VT2 = True', &
          'KPP_LT_VT2_METHOD = "'//trim(methods(m))//'"', 'KPP_LT_MLD_GUESS_MIN = 5.0'], ux, CS, st, Waves, dTdk_kpp)
      call kpp_run(fx, CS, st, Waves, ustar_kpp, res)
      La = la_expect(ustar_kpp, band_mean(ux, 0.2))
      call check_rel(error, res%La_SL, La, "Langmuir number of the shear")
      call check(error, res%BLD >= prev * (1.0 - 1.0e-12), .true., &
                 more=trim(methods(m))//" boundary layer does not get shallower as the Langmuir number falls")
      if (n == 5) call check(error, res%BLD > base%BLD, .true., &
                 more=trim(methods(m))//" boundary layer is deeper with the strongest waves than with none")
      prev = res%BLD
      call kpp_finish(fx, CS, Waves)

      ! The VR12 and RW16 methods multiply the unresolved shear by 1 + (1.5 La)^-2 ... and 1 + 2.3 La^-0.5, which
      ! is the same as the constant enhancement with these values, if the Langmuir number is the same.
      if (m == 2) then ; enh = sqrt(1.0 + (1.5*La)**(-2) + (5.4*La)**(-4))
      else ; enh = 1.0 + 2.3 * La**(-0.5) ; endif
      write(factor_line, '(a,es22.15)') 'KPP_VT2_ENH_FAC = ', enh
      call kpp_setup(fx, "lang_kpp_vt4", [character(len=60) :: 'USE_KPP_LT_VT2 = True', factor_line], &
                     ux, CS, st, Waves, dTdk_kpp)
      call kpp_run(fx, CS, st, Waves, ustar_kpp, ref)
      call check_rel(error, res%BLD, ref%BLD, trim(methods(m))//" boundary layer is that of the equivalent constant")
      call kpp_finish(fx, CS, Waves)
    enddo
  enddo

  ! The Li and Fox-Kemper 2017 enhancement is applied in unstable conditions, with a destabilizing buoyancy flux.
  call kpp_setup(fx, "lang_kpp_vt5", [character(len=60) :: 'KPP_LT_MLD_GUESS_MIN = 5.0'], 0.0, CS, st, Waves, dTdk_kpp)
  call kpp_run(fx, CS, st, Waves, ustar_kpp, base, bflux=-2.0e-8)
  call kpp_finish(fx, CS, Waves)
  prev = base%BLD
  do n=1,5
    ux = amps(n)
    call kpp_setup(fx, "lang_kpp_vt6", [character(len=60) :: 'USE_KPP_LT_VT2 = True', &
        'KPP_LT_VT2_METHOD = "LF17"', 'KPP_LT_MLD_GUESS_MIN = 5.0'], ux, CS, st, Waves, dTdk_kpp)
    call kpp_run(fx, CS, st, Waves, ustar_kpp, res, bflux=-2.0e-8)
    call check(error, res%BLD >= prev * (1.0 - 1.0e-12), .true., &
               more="LF17 convective boundary layer does not get shallower as the Langmuir number falls")
    if (n == 5) call check(error, res%BLD > base%BLD, .true., &
               more="LF17 boundary layer is deeper with the strongest waves than with none")
    prev = res%BLD
    call kpp_finish(fx, CS, Waves)
  enddo
end subroutine test_kpp_vt2

!> With no Stokes drift the Langmuir number is sqrt(ustar / 1e-10 m s-1) = 1e4, which is huge, so that the VR12
!! enhancements of the diffusivity and the unresolved shear are 1 to 1e-9 and the RW16 enhancement of the
!! diffusivity is 1 + 1e-4.  (The RW16 enhancement of the unresolved shear, 1 + 2.3 La^-0.5, is still 2.3 percent.)
subroutine test_kpp_nowaves(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(kpp_state), target :: st ! The thermodynamic state
  type(KPP_CS), pointer :: CS => NULL() ! The KPP control structure
  type(wave_parameters_CS), pointer :: Waves => NULL() ! The waves
  type(kpp_result) :: base, res ! The results without and with the enhancement
  integer :: K

  call kpp_setup(fx, "lang_kpp_nw0", [character(len=60) :: 'KPP_LT_MLD_GUESS_MIN = 5.0'], 0.0, CS, st, Waves, dTdk_kpp)
  call kpp_run(fx, CS, st, Waves, ustar_kpp, base)
  call kpp_finish(fx, CS, Waves)

  call kpp_setup(fx, "lang_kpp_nw1", [character(len=60) :: 'USE_KPP_LT_K = True', 'USE_KPP_LT_VT2 = True', &
      'KPP_LT_K_METHOD = "VR12"', 'KPP_LT_VT2_METHOD = "VR12"', 'KPP_LT_MLD_GUESS_MIN = 5.0'], &
      0.0, CS, st, Waves, dTdk_kpp)
  call kpp_run(fx, CS, st, Waves, ustar_kpp, res)
  call check_rel(error, res%La_SL, sqrt(ustar_kpp / La_stk_bg), "Langmuir number without Stokes drift")
  call check_real(error, res%BLD, base%BLD, more="VR12 boundary layer without waves", thr=1.0e-7, rel=.true.)
  do K=2,nz-1
    call check_real(error, res%Kv(K), base%Kv(K), more="VR12 viscosity without waves", thr=1.0e-7, rel=.true.)
  enddo
  call kpp_finish(fx, CS, Waves)

  call kpp_setup(fx, "lang_kpp_nw2", [character(len=60) :: 'USE_KPP_LT_K = True', 'KPP_LT_K_METHOD = "RW16"', &
      'KPP_LT_MLD_GUESS_MIN = 5.0'], 0.0, CS, st, Waves, dTdk_kpp)
  call kpp_run(fx, CS, st, Waves, ustar_kpp, res)
  call check_real(error, res%BLD, base%BLD, more="RW16 diffusivity enhancement leaves the boundary layer", &
                  thr=1.0e-12, rel=.true.)
  do K=2,3
    call check_real(error, res%Kv(K), base%Kv(K), more="RW16 viscosity without waves", thr=2.0e-4, rel=.true.)
    call check(error, res%Kv(K) >= base%Kv(K), .true., more="RW16 viscosity is enhanced, if only a little")
  enddo
  call kpp_finish(fx, CS, Waves)
end subroutine test_kpp_nowaves

!> Run the ePBL column solver for the column at the first computational point with the friction velocity ustar
!! [m s-1] for the waves given, without surface buoyancy forcing, and return the diffusivities and boundary
!! layer depth in MKS units and the column diagnostics of the Langmuir turbulence.
subroutine epbl_column_run(fx, CS, tv, Waves, ustar, Kd, MLD, eCD, uvel)
  type(test_fixture_type), intent(inout) :: fx !< The model setup
  type(energetic_PBL_CS), intent(in)  :: CS    !< The ePBL control structure
  type(thermo_var_ptrs),  intent(in)  :: tv    !< The thermodynamic state
  type(wave_parameters_CS), pointer   :: Waves !< The waves, which can be null
  real,                   intent(in)  :: ustar !< The friction velocity [m s-1]
  real,                   intent(out) :: Kd(nz+1) !< The diffusivities at interfaces [m2 s-1]
  real,                   intent(out) :: MLD   !< The boundary layer depth [m]
  type(ePBL_column_diags), intent(out) :: eCD  !< The column diagnostics, including those of the Langmuir turbulence
  real,         optional, intent(in)  :: uvel(nz) !< The zonal velocity in each layer [m s-1]
  ! Local variables
  real, dimension(nz) :: h, dz, u, v, T0, S0, dSdT, dSdS, TKEf ! The column state in internal units
  real, dimension(nz+1) :: SpV_dt, Kd_int, mixvel, mixlen ! Internal-unit specific volume over the time step
                         ! [R-1 T-1 ~> m3 kg-1 s-1], diffusivity, mixing velocity and mixing length
  real :: p(nz) ! The pressure, which the linear equation of state does not use [R L2 T-2 ~> Pa]
  real :: dt, u_star, B_flux, absf, mech_TKE, MLD_io ! The time step [T ~> s], the friction velocity [Z T-1 ~> m s-1],
                         ! buoyancy flux [Z2 T-3 ~> m2 s-3], Coriolis parameter [T-1 ~> s-1], TKE input
                         ! [R Z3 T-2 ~> J m-2] and boundary layer depth [Z ~> m]
  integer :: k, i, j

  i = fx%G%isc ; j = fx%G%jsc
  Kd_int(:) = 0.0
  dt = dt_s * fx%US%s_to_T
  p(:) = 0.0 ; u(:) = 0.0 ; v(:) = 0.0 ; TKEf(:) = 0.0
  if (present(uvel)) u(:) = uvel(:) * fx%US%m_s_to_L_T
  call calculate_specific_vol_derivs(tv%T(i,j,:), tv%S(i,j,:), p, dSdT, dSdS, tv%eqn_of_state)
  do k=1,nz
    h(k) = (dz_m * fx%GV%m_to_H) + fx%GV%H_subroundoff
    dz(k) = ((dz_m * fx%GV%m_to_H) * fx%GV%H_to_Z) + fx%GV%dZ_subroundoff
  enddo
  T0(:) = tv%T(i,j,:) ; S0(:) = tv%S(i,j,:)
  SpV_dt(:) = 1.0 / (dt * fx%GV%Rho0)
  u_star = ustar * (fx%US%m_to_Z * fx%US%T_to_s)
  u_star = max(u_star, CS%ustar_min)
  mech_TKE = dt * fx%GV%Rho0 * u_star**3
  B_flux = 0.0
  absf = 0.25*((abs(fx%G%CoriolisBu(i,j)) + abs(fx%G%CoriolisBu(i-1,j-1))) + &
               (abs(fx%G%CoriolisBu(i,j-1)) + abs(fx%G%CoriolisBu(i-1,j))))
  MLD_io = -1.0

  call ePBL_column(h, dz, u, v, T0, S0, dSdT, dSdS, SpV_dt, TKEf, B_flux, absf, u_star, u_star, &
                   mech_TKE, dt, MLD_io, Kd_int, mixvel, mixlen, fx%GV, fx%US, CS, eCD, Waves, fx%G, i, j)
  Kd(:) = Kd_int(:) * fx%GV%HZ_T_to_m2_s
  MLD = MLD_io * fx%US%Z_to_m
end subroutine epbl_column_run

!> Set up the fixture with the waves and ePBL with the lines of the parameters, and the state with a temperature
!! that decreases by 0.05 degC per layer.
subroutine epbl_setup(fx, name, lines, ux, CS, EOS, tv, T3, S3, Waves, uy)
  type(test_fixture_type), target, intent(inout) :: fx !< The model setup
  character(len=*),        intent(in)  :: name !< A name for the test
  character(len=*),        intent(in)  :: lines(:) !< The lines of ePBL parameters
  real,                    intent(in)  :: ux   !< The zonal surface Stokes drift of the band [m s-1]
  type(energetic_PBL_CS),  intent(inout) :: CS !< The ePBL control structure
  type(EOS_type), target,  intent(out) :: EOS !< The equation of state
  type(thermo_var_ptrs),   intent(out) :: tv   !< The thermodynamic state
  real, allocatable, target, intent(out) :: T3(:,:,:) !< Temperature, which tv points to [C ~> degC]
  real, allocatable, target, intent(out) :: S3(:,:,:) !< Salinity, which tv points to [S ~> ppt]
  type(wave_parameters_CS), pointer    :: Waves !< The wave control structure, which is allocated
  real,          optional, intent(in)  :: uy   !< The meridional surface Stokes drift of the band [m s-1]
  ! Local variables
  real :: uy_in ! The meridional Stokes drift [m s-1]

  uy_in = 0.0 ; if (present(uy)) uy_in = uy
  call test_fixture_init(fx, name, [ character(len=80) :: eos_lines, 'F_0 = 1.0e-4', &
                         wave_lines(ux, uy_in, kw_long), lines ])
  call set_up_state(fx, CS, EOS, tv, T3, S3, 0.05)
  call init_waves(fx, Waves)
end subroutine epbl_setup

!> The ePBL Langmuir number is the analytic one for a uniform Stokes drift (a band with a very long wave), and
!! with the misalignment of the Stokes drift and the shear it is divided by the square root of the cosine of the
!! angle between them.
subroutine test_epbl_la(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(energetic_PBL_CS) :: CS ! The ePBL control structure
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable, target :: T3(:,:,:), S3(:,:,:) ! Temperature and salinity [C ~> degC] and [S ~> ppt]
  type(wave_parameters_CS), pointer :: Waves => NULL() ! The waves
  type(ePBL_column_diags) :: eCD ! The column diagnostics
  real :: Kd(nz+1), MLD ! The diffusivities [m2 s-1] and boundary layer depth [m]
  real :: ustar, La0, ang ! The friction velocity [m s-1], the Langmuir number without misalignment [nondim]
                          ! and the angle between the Stokes drift and the shear [radians]
  integer :: n
  real, parameter :: amps(4) = [0.0006, 0.0096, 0.03, 0.08] ! The surface Stokes drifts [m s-1]
  real, parameter :: uvel(nz) = [0.0, -0.05, -0.1, -0.1, -0.1] ! The zonal velocity in each layer [m s-1]

  ustar = 0.006
  do n=1,4
    call epbl_setup(fx, "lang_epbl_la", [character(len=80) :: 'EPBL_LT = True', &
        'EPBL_LANGMUIR_SCHEME = RESCALE', 'LT_MOD_LAC1 = 0.0'], amps(n), &
        CS, EOS, tv, T3, S3, Waves)
    call epbl_column_run(fx, CS, tv, Waves, ustar, Kd, MLD, eCD)
    call check_real(error, eCD%LA, la_expect(ustar, amps(n)), more="ePBL Langmuir number", thr=1.0e-5, rel=.true.)
    call check_real(error, eCD%LAmod, eCD%LA, more="no modification of the Langmuir number with no coefficients", &
                    thr=1.0e-12, rel=.true.)
    call energetic_PBL_end(CS) ; call Waves_end(Waves) ; call test_fixture_end(fx)
  enddo

  ! With waves at 60 degrees from the x-axis, and shear along x, the Langmuir number is that of the speed
  ! of the Stokes drift divided by sqrt(cos(60 degrees)) = sqrt(0.5).
  ang = 1.0471975511965976 ! 60 degrees [radians]
  call epbl_setup(fx, "lang_epbl_la_ma", [character(len=80) :: 'EPBL_LT = True', 'LA_MISALIGNMENT = True', &
      'EPBL_LANGMUIR_SCHEME = RESCALE', 'LT_MOD_LAC1 = 0.0'], &
      0.04 * cos(ang), CS, EOS, tv, T3, S3, Waves, uy=0.04 * sin(ang))
  La0 = la_expect(ustar, 0.04)
  call epbl_column_run(fx, CS, tv, Waves, ustar, Kd, MLD, eCD, uvel=uvel)
  call check_real(error, eCD%LA, La0 / sqrt(0.5), more="ePBL Langmuir number with misalignment", thr=1.0e-5, &
                  rel=.true.)
  call energetic_PBL_end(CS) ; call Waves_end(Waves) ; call test_fixture_end(fx)
end subroutine test_epbl_la

!> The enhancement of mstar by Langmuir turbulence is mstar0 min(5, 1 + 0.447 La^-1.33) with the RESCALE scheme,
!! and mstar0 + 0.447 La^-1.33 with the ADDITIVE scheme, where mstar0 = 1.2 is the constant mstar, and the
!! Langmuir turbulence part of mstar is the difference.  The coefficients can be changed.
subroutine test_epbl_mstar(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(energetic_PBL_CS) :: CS ! The ePBL control structure
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable, target :: T3(:,:,:), S3(:,:,:) ! Temperature and salinity [C ~> degC] and [S ~> ppt]
  type(wave_parameters_CS), pointer :: Waves => NULL() ! The waves
  type(ePBL_column_diags) :: eCD ! The column diagnostics
  real :: Kd(nz+1), MLD ! The diffusivities [m2 s-1] and boundary layer depth [m]
  real :: ustar, La, extra ! The friction velocity [m s-1], Langmuir number and expected increase of mstar [nondim]
  integer :: n, m
  real, parameter :: amps(4) = [0.0006, 0.0096, 0.03, 0.06] ! The surface Stokes drifts [m s-1]
  real, parameter :: mstar0 = 1.2 ! The constant mstar [nondim]

  ustar = 0.006
  do m=1,3
    do n=1,4
      select case (m)
        case (1)
          call epbl_setup(fx, "lang_epbl_ms", [character(len=80) :: 'EPBL_LT = True', &
              'EPBL_LANGMUIR_SCHEME = RESCALE', 'LT_MOD_LAC1 = 0.0'], amps(n), &
              CS, EOS, tv, T3, S3, Waves)
        case (2)
          call epbl_setup(fx, "lang_epbl_ms", [character(len=80) :: 'EPBL_LT = True', &
              'EPBL_LANGMUIR_SCHEME = ADDITIVE', 'LT_MOD_LAC1 = 0.0'], amps(n), &
              CS, EOS, tv, T3, S3, Waves)
        case (3)
          call epbl_setup(fx, "lang_epbl_ms", [character(len=80) :: 'EPBL_LT = True', &
              'EPBL_LANGMUIR_SCHEME = ADDITIVE', 'LT_MOD_LAC1 = 0.0', &
              'LT_ENHANCE_COEF = 0.3', 'LT_ENHANCE_EXP = -1.0'], amps(n), CS, EOS, tv, T3, S3, Waves)
      end select
      call epbl_column_run(fx, CS, tv, Waves, ustar, Kd, MLD, eCD)
      La = eCD%LAmod
      call check_real(error, La, la_expect(ustar, amps(n)), more="Langmuir number of mstar", thr=1.0e-5, rel=.true.)
      select case (m)
        case (1)
          extra = mstar0 * (min(5.0, 1.0 + 0.447 * La**(-1.33)) - 1.0)
        case (2)
          extra = 0.447 * La**(-1.33)
        case (3)
          extra = 0.3 / La
      end select
      call check_rel(error, eCD%mstar_LT, extra, "Langmuir turbulence part of mstar")
      call check_rel(error, eCD%mstar, mstar0 + extra, "mstar with Langmuir turbulence")
      call energetic_PBL_end(CS) ; call Waves_end(Waves) ; call test_fixture_end(fx)
    enddo
  enddo
end subroutine test_epbl_mstar

!> With stronger waves, and so a lower Langmuir number, mstar is larger, so there is more energy to mix, and the
!! boundary layer is deeper and the diffusivities at the interfaces within it are larger, for both the RESCALE
!! and ADDITIVE schemes.
subroutine test_epbl_monotonic(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(energetic_PBL_CS) :: CS ! The ePBL control structure
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable, target :: T3(:,:,:), S3(:,:,:) ! Temperature and salinity [C ~> degC] and [S ~> ppt]
  type(wave_parameters_CS), pointer :: Waves => NULL() ! The waves
  type(ePBL_column_diags) :: eCD ! The column diagnostics
  real :: Kd(nz+1), MLD ! The diffusivities [m2 s-1] and boundary layer depth [m]
  real :: Kd_prev(nz+1), MLD_prev, mstar_prev, La_prev ! The values of the previous (weaker) waves
  integer :: n, m, K
  real, parameter :: amps(5) = [0.0006, 0.0024, 0.0096, 0.0384, 0.06] ! The surface Stokes drifts [m s-1]
  character(len=10), parameter :: schemes(2) = [ character(len=10) :: 'RESCALE', 'ADDITIVE' ]

  do m=1,2
    do n=1,5
      call epbl_setup(fx, "lang_epbl_mono", [character(len=80) :: 'EPBL_LT = True', &
          'EPBL_LANGMUIR_SCHEME = '//trim(schemes(m)), 'LT_MOD_LAC1 = 0.0'], &
          amps(n), CS, EOS, tv, T3, S3, Waves)
      call epbl_column_run(fx, CS, tv, Waves, 0.006, Kd, MLD, eCD)
      if (n > 1) then
        call check(error, eCD%LA < La_prev, .true., more="the Langmuir number falls with stronger waves")
        call check(error, eCD%mstar > mstar_prev, .true., more="mstar grows with stronger waves")
        call check(error, MLD > MLD_prev, .true., more=trim(schemes(m))//" boundary layer deepens with stronger waves")
        do K=2,nz
          call check(error, Kd(K) >= Kd_prev(K), .true., &
                     more=trim(schemes(m))//" diffusivity does not fall with stronger waves")
        enddo
        call check(error, Kd(2) > Kd_prev(2), .true., more=trim(schemes(m))//" diffusivity below the surface grows")
      endif
      Kd_prev(:) = Kd(:) ; MLD_prev = MLD ; mstar_prev = eCD%mstar ; La_prev = eCD%LA
      call energetic_PBL_end(CS) ; call Waves_end(Waves) ; call test_fixture_end(fx)
    enddo
  enddo
end subroutine test_epbl_monotonic

!> With no Stokes drift the Langmuir number is sqrt(ustar / 1e-10 m s-1), which is huge, so the enhancement
!! of mstar is negligible and the solution is that without Langmuir turbulence, and with the Langmuir scheme NONE
!! even strong waves leave the solution as it is without Langmuir turbulence.
subroutine test_epbl_nowaves(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(energetic_PBL_CS) :: CS ! The ePBL control structure
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable, target :: T3(:,:,:), S3(:,:,:) ! Temperature and salinity [C ~> degC] and [S ~> ppt]
  type(wave_parameters_CS), pointer :: Waves => NULL() ! The waves
  type(wave_parameters_CS), pointer :: NoWaves => NULL() ! No waves
  type(ePBL_column_diags) :: eCD ! The column diagnostics
  real :: Kd0(nz+1), MLD0, Kd(nz+1), MLD ! The diffusivities [m2 s-1] and depths [m] without and with Langmuir
  integer :: K, m
  character(len=10), parameter :: schemes(2) = [ character(len=10) :: 'RESCALE', 'ADDITIVE' ]

  ! The solution without Langmuir turbulence
  call epbl_setup(fx, "lang_epbl_nw0", [character(len=80) :: 'LT_MOD_LAC1 = 0.0'], 0.0, CS, EOS, tv, T3, S3, Waves)
  call epbl_column_run(fx, CS, tv, NoWaves, 0.006, Kd0, MLD0, eCD)
  call check(error, MLD0 > dz_m, .true., more="the boundary layer without Langmuir turbulence is deeper than one layer")
  call energetic_PBL_end(CS) ; call Waves_end(Waves) ; call test_fixture_end(fx)

  do m=1,2
    call epbl_setup(fx, "lang_epbl_nw1", [character(len=80) :: 'EPBL_LT = True', &
        'EPBL_LANGMUIR_SCHEME = '//trim(schemes(m)), 'LT_MOD_LAC1 = 0.0'], 0.0, CS, EOS, tv, T3, S3, Waves)
    call epbl_column_run(fx, CS, tv, Waves, 0.006, Kd, MLD, eCD)
    call check_real(error, eCD%LA, sqrt(0.006 / La_stk_bg), more="Langmuir number without Stokes drift", &
                    thr=1.0e-10, rel=.true.)
    call check_real(error, MLD, MLD0, more=trim(schemes(m))//" boundary layer depth without waves", &
                    thr=1.0e-4, rel=.true.)
    do K=2,nz
      call check_real(error, Kd(K), Kd0(K), more=trim(schemes(m))//" diffusivity without waves", &
                      thr=1.0e-3, rel=.true.)
    enddo
    call energetic_PBL_end(CS) ; call Waves_end(Waves) ; call test_fixture_end(fx)
  enddo

  ! The scheme NONE has no enhancement of mstar even with strong waves, and the run is identical to that without
  call epbl_setup(fx, "lang_epbl_nw2", [character(len=80) :: 'EPBL_LT = True', 'LT_MOD_LAC1 = 0.0'], &
                  0.06, CS, EOS, tv, T3, S3, Waves)
  call epbl_column_run(fx, CS, tv, Waves, 0.006, Kd, MLD, eCD)
  call check_real(error, eCD%mstar_LT, 0.0, more="no Langmuir part of mstar in the NONE scheme", thr=0.0)
  call check_real(error, MLD, MLD0, more="NONE scheme boundary layer depth with waves", thr=0.0)
  call check_real(error, maxval(abs(Kd - Kd0)), 0.0, more="NONE scheme diffusivity with waves", thr=0.0)
  call energetic_PBL_end(CS) ; call Waves_end(Waves) ; call test_fixture_end(fx)
end subroutine test_epbl_nowaves

end module MOM_Langmuir_mixing_tests
