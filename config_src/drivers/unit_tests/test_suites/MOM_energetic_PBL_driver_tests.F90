! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the initialization and the 3-d driver of the energetically consistent planetary boundary
!! layer (ePBL) parameterization, which call the single-column solvers that are tested in
!! MOM_energetic_PBL_tests on every column of the model grid.
!!
!! The tests use the shared grid of the test fixture (a flat 4 x 3 x 5 Cartesian grid, with the uniform
!! Coriolis parameter of 1e-4 s-1 that the drivers request with F_0), a linear equation of state,
!! rho = 1000 - 0.2 T + 0.8 S, and horizontally uniform columns of five 10 m layers with a uniform temperature
!! gradient.  Forcing and results are in MKS units and are converted with the unit scaling and the vertical
!! grid of the fixture, so that running the suite with dimensional rescaling tests dimensional consistency.
!! Expected values are limiting cases, inequalities that follow from the energetics, or the result of calling
!! the column solver (ePBL_column) directly on the same column with the same preparation of its arguments
!! that the driver does.
module MOM_energetic_PBL_driver_tests

use MOM_energetic_PBL, only : energetic_PBL_CS, energetic_PBL_init, energetic_PBL, energetic_PBL_end
use MOM_energetic_PBL, only : energetic_PBL_get_MLD, ePBL_column, ePBL_column_diags
use MOM_energetic_PBL, only : kappa_eqdisc, get_eqdisc_v0, get_eqdisc_v0h
use MOM_energetic_PBL, only : Use_Fixed_mstar, mstar_from_Ekman, mstar_from_RH18
use MOM_energetic_PBL, only : No_Langmuir, Langmuir_rescale, Langmuir_add, wT_from_cRoot_TKE, wT_from_RH18
use MOM_EOS, only : EOS_type, EOS_init, calculate_specific_vol_derivs
use MOM_forcing_type, only : forcing
use MOM_stochastics, only : stochastic_CS
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, check_real_array
use MOM_variables, only : thermo_var_ptrs, vertvisc_type
use MOM_wave_interface, only : wave_parameters_CS
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests
! These are shared with the tests of the diagnostics in MOM_energetic_PBL_diags_tests.
public :: driver_result, set_up_state, run_driver, uniform_2d, eos_lines, dt_s, nz

integer, parameter :: nz = 5 !< The number of layers in the fixture grid
real, parameter :: dt_s = 3600.0 !< The time step used for the tests [s]
real, parameter :: dz_m = 10.0 !< The thickness of each layer [m]
real, parameter :: Rho0_mks = 1035.0 !< The default Boussinesq reference density of the fixture [kg m-3]
real, parameter :: f_cor_mks = 1.0e-4 !< The Coriolis parameter of the grid, from F_0 in the drivers [s-1]
character(len=60), parameter :: eos_lines(1) = [ character(len=60) :: 'EQN_OF_STATE = "LINEAR"' ] !< The
                       !! parameters of the equation of state for tests that use it

!> The result of a run of the driver, in MKS units, with the control structure's mixed layer depths
type :: driver_result
  real, allocatable :: Kd(:,:,:) !< The diffusivities at interfaces [m2 s-1]
  real, allocatable :: MLD(:,:)  !< The boundary layer depth that the module reports [m]
  real, allocatable :: BBLD(:,:) !< The bottom boundary layer depth that the module stores [m]
  real :: Kd1(nz+1) !< The diffusivities at interfaces in the first column of the computational domain [m2 s-1]
  real :: MLD1  !< The boundary layer depth in the first column of the computational domain [m]
  real :: BBLD1 !< The bottom boundary layer depth in the first column of the computational domain [m]
end type driver_result

contains

!> Collect the tests of the ePBL initialization and driver
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("init defaults are the documented values", test_init_defaults), &
    new_unittest("init reads and rescales the surface boundary layer parameters", test_init_surface), &
    new_unittest("init reads the bottom boundary layer parameters and their defaults", test_init_bbl), &
    new_unittest("init reads Langmuir turbulence parameters only when enabled", test_init_langmuir), &
    new_unittest("init maps the archaic integer parameters to the new options", test_init_legacy), &
    new_unittest("init reads and rescales the equation discovery parameters", test_init_eqdisc), &
    new_unittest("no forcing gives no diffusivity and a surface-layer boundary layer", test_no_forcing), &
    new_unittest("wind mixes only within a boundary layer that deepens with ustar", test_wind), &
    new_unittest("surface cooling mixes more than wind alone", test_cooling), &
    new_unittest("driver agrees with the column solver column by column", test_driver_vs_column), &
    new_unittest("uniform forcing gives identical columns and get_MLD returns the driver's depths", &
        test_uniform_and_get_mld), &
    new_unittest("land points have no mixing and do not affect their neighbors", test_land), &
    new_unittest("stress magnitude and ice shelf friction velocities are used as documented", test_stress_and_shelf), &
    new_unittest("ML_OMEGA_FRAC blends the Coriolis parameter and 2 Omega", test_omega_frac), &
    new_unittest("stochastic weights perturb TKE generation and dissipation", test_stochastic), &
    new_unittest("energetic_PBL_end releases the depth arrays", test_end), &
    new_unittest("surface boundary layer options take their paths and change the solution as documented", &
        test_options), &
    new_unittest("the previous boundary layer depth is the first guess when asked", test_mld_guess), &
    new_unittest("bottom boundary layer mixing is confined to the bottom layer and grows with drag loss", &
        test_bbl_confined), &
    new_unittest("bottom boundary layer mixing adds to surface mixing and needs an efficiency", test_bbl_with_wind), &
    new_unittest("bottom boundary layer energy sources are equivalent and additive", test_bbl_sources), &
    new_unittest("bottom boundary layer options, debugging and option diagnostics", test_bbl_options), &
    new_unittest("equation discovery shape function follows its closed form", test_eqdisc_shape), &
    new_unittest("equation discovery velocity scales follow their closed forms and caps", test_eqdisc_velocity), &
    new_unittest("equation discovery options in the driver agree with the column solver", test_eqdisc_driver), &
    new_unittest("a statically unstable column is mixed by convection", test_unstable), &
    new_unittest("reference solutions in MKS units do not depend on the dimensional scaling", test_reference) ]
end subroutine collect_tests

!> Check that a value matches the expected value to a relative tolerance of 1e-12, for values that are
!! only changed by unit conversions.
subroutine check_rel(error, actual, expected, more)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  real,             intent(in) :: actual   !< The value being tested [A]
  real,             intent(in) :: expected !< The expected value [A]
  character(len=*), intent(in) :: more     !< Context added to any failure message

  call check_real(error, actual, expected, more=more, thr=1.0e-12, rel=.true.)
end subroutine check_rel

!> Allocate a 2-d array on the grid with its halos and set it to a uniform value.
subroutine uniform_2d(fx, value, a)
  type(test_fixture_type), intent(in)  :: fx    !< The model setup
  real,                    intent(in)  :: value !< The value [A]
  real, allocatable,       intent(out) :: a(:,:) !< The array with the bounds of the grid [A]

  allocate(a(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=value)
end subroutine uniform_2d

!> Set the control structure, the equation of state and the thermodynamic state for a test, with a
!! temperature that decreases by dTdk per layer from 20 degC, and a uniform salinity.
subroutine set_up_state(fx, CS, EOS, tv, T3, S3, dTdk)
  type(test_fixture_type), target, intent(inout) :: fx !< The model setup, with the parameters of the test
  type(energetic_PBL_CS), intent(inout) :: CS !< The ePBL control structure
  type(EOS_type),         target, intent(out)  :: EOS !< The equation of state
  type(thermo_var_ptrs),  intent(out)          :: tv !< The thermodynamic state
  real, allocatable, target,    intent(out)    :: T3(:,:,:) !< Temperature, which tv points to [C ~> degC]
  real, allocatable, target,    intent(out)    :: S3(:,:,:) !< Salinity, which tv points to [S ~> ppt]
  real,                   intent(in)           :: dTdk !< The temperature decrease per layer [degC]
  integer :: k

  call energetic_PBL_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS)
  call EOS_init(fx%PF, EOS, fx%US)
  allocate(T3(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=0.0)
  allocate(S3(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=0.0)
  do k=1,fx%GV%ke
    T3(:,:,k) = (20.0 - dTdk * real(k-1)) * fx%US%degC_to_C
    S3(:,:,k) = 35.0 * fx%US%ppt_to_S
  enddo
  tv%eqn_of_state => EOS
  tv%T => T3 ; tv%S => S3
end subroutine set_up_state

!> Run the ePBL driver on every column, with forcing and bottom-layer fields in MKS units, and return the
!! diffusivities and boundary layer depths in MKS units.
subroutine run_driver(fx, CS, tv, ustar, bflux, res, tke1, uvel, BBL_ustar, BBL_loss, BBL_loss_sqrtCd, &
                      tidal_dis, w1, w2, ustar_shelf, frac_shelf, use_tau, dt_in, BBL_bflux)
  type(test_fixture_type), target, intent(inout) :: fx !< The model setup
  type(energetic_PBL_CS), intent(inout) :: CS !< The ePBL control structure
  type(thermo_var_ptrs),  intent(inout) :: tv !< The thermodynamic state
  real, intent(in)  :: ustar(:,:) !< The surface friction velocity [m s-1], on the grid with its halos
  real, intent(in)  :: bflux(:,:) !< The surface buoyancy flux [m2 s-3], on the grid with its halos
  type(driver_result), intent(out) :: res !< The diffusivities and boundary layer depths in MKS units
  real, optional, intent(in) :: tke1(:,:) !< The TKE forcing of the top layer, the energy that is released by
                                !! mixing surface cooling through it, if positive [J m-2]
  real, optional, intent(in) :: uvel(:) !< The zonal velocity in each layer [m s-1]
  real, optional, intent(in) :: BBL_ustar(:,:) !< The bottom friction velocity [m s-1]
  real, optional, intent(in) :: BBL_loss(:,:) !< The mean KE loss in the bottom boundary layer [m3 s-3]
  real, optional, intent(in) :: BBL_loss_sqrtCd(:,:) !< The same, divided by sqrt(Cd) [m3 s-3]
  real, optional, intent(in) :: tidal_dis(:,:) !< The tidal dissipation in the bottom layer [W m-2]
  real, optional, intent(in) :: w1(:,:) !< The stochastic perturbation of TKE generation [nondim]
  real, optional, intent(in) :: w2(:,:) !< The stochastic perturbation of TKE dissipation [nondim]
  real, optional, intent(in) :: ustar_shelf(:,:) !< The friction velocity under ice shelves [m s-1]
  real, optional, intent(in) :: frac_shelf(:,:) !< The fraction of each cell covered by ice shelves [nondim]
  logical, optional, intent(in) :: use_tau !< If true, give the wind stress magnitude instead of ustar
  real, optional, intent(in) :: dt_in !< The time step, if it is not dt_s [s]
  real, optional, intent(in) :: BBL_bflux(:,:) !< The bottom boundary layer buoyancy flux [m2 s-3]
  ! Local variables
  type(forcing) :: fluxes ! The surface forcing
  type(vertvisc_type) :: visc ! The bottom boundary layer properties
  type(stochastic_CS), pointer :: stoch ! The stochastic control structure
  type(wave_parameters_CS), pointer :: Waves ! No wave information
  real, allocatable :: h3(:,:,:), u3(:,:,:), v3(:,:,:) ! The layer thickness [H ~> m] and velocities [L T-1 ~> m s-1]
  real, allocatable :: dSdT(:,:,:) ! The derivative of specific volume with temperature [R-1 C-1 ~> m3 kg-1 degC-1]
  real, allocatable :: dSdS(:,:,:) ! The derivative of specific volume with salinity [R-1 S-1 ~> m3 kg-1 ppt-1]
  real, allocatable :: TKEf(:,:,:) ! The TKE forcing of each layer [R Z3 T-2 ~> J m-2]
  real, allocatable :: Kd_int(:,:,:) ! The interface diffusivities [H Z T-1 ~> m2 s-1]
  real, allocatable :: B(:,:), BBLB(:,:) ! The surface and bottom buoyancy fluxes [Z2 T-3 ~> m2 s-3]
  real :: p(nz) ! The pressure, which the linear equation of state does not use [R L2 T-2 ~> Pa]
  real :: dSdT1(nz), dSdS1(nz) ! Column derivatives of specific volume [R-1 C-1 ~> m3 kg-1 degC-1], etc.
  real :: dt ! The time step [T ~> s]
  integer :: i, j, k, isd, ied, jsd, jed

  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed
  dt = dt_s * fx%US%s_to_T ; if (present(dt_in)) dt = dt_in * fx%US%s_to_T
  allocate(h3(isd:ied,jsd:jed,nz), u3(isd:ied,jsd:jed,nz), v3(isd:ied,jsd:jed,nz), source=0.0)
  allocate(dSdT(isd:ied,jsd:jed,nz), dSdS(isd:ied,jsd:jed,nz), TKEf(isd:ied,jsd:jed,nz), source=0.0)
  allocate(Kd_int(isd:ied,jsd:jed,nz+1), source=0.0)
  allocate(B(isd:ied,jsd:jed), BBLB(isd:ied,jsd:jed), source=0.0)
  h3(:,:,:) = dz_m * fx%GV%m_to_H
  if (present(uvel)) then ; do k=1,nz ; u3(:,:,k) = uvel(k) * fx%US%m_s_to_L_T ; enddo ; endif
  if (present(tke1)) TKEf(:,:,1) = tke1(:,:) * (fx%US%W_m2_to_RZ3_T3 * fx%US%s_to_T)
  p(:) = 0.0
  do j=jsd,jed ; do i=isd,ied
    call calculate_specific_vol_derivs(tv%T(i,j,:), tv%S(i,j,:), p, dSdT1, dSdS1, tv%eqn_of_state)
    dSdT(i,j,:) = dSdT1(:) ; dSdS(i,j,:) = dSdS1(:)
  enddo ; enddo
  B(:,:) = bflux(:,:) * (fx%US%m_to_Z**2 * fx%US%T_to_s**3)

  if (present(use_tau)) then ; if (use_tau) then
    ! The stress magnitude of Rho0 ustar^2 has the friction velocity that is given.
    allocate(fluxes%tau_mag(isd:ied,jsd:jed), fluxes%tau_mag_gustless(isd:ied,jsd:jed))
    fluxes%tau_mag(:,:) = (Rho0_mks * ustar(:,:)**2) * (fx%US%kg_m3_to_R * (fx%US%m_to_Z**2 * fx%US%T_to_s**2))
    fluxes%tau_mag_gustless(:,:) = fluxes%tau_mag(:,:)
  endif ; endif
  if (.not.associated(fluxes%tau_mag)) then
    allocate(fluxes%ustar(isd:ied,jsd:jed), fluxes%ustar_gustless(isd:ied,jsd:jed))
    fluxes%ustar(:,:) = ustar(:,:) * (fx%US%m_to_Z * fx%US%T_to_s)
    fluxes%ustar_gustless(:,:) = fluxes%ustar(:,:)
  endif
  if (present(ustar_shelf)) then
    allocate(fluxes%ustar_shelf(isd:ied,jsd:jed), fluxes%frac_shelf_h(isd:ied,jsd:jed))
    fluxes%ustar_shelf(:,:) = ustar_shelf(:,:) * (fx%US%m_to_Z * fx%US%T_to_s)
    fluxes%frac_shelf_h(:,:) = frac_shelf(:,:)
  endif
  allocate(visc%ustar_BBL(isd:ied,jsd:jed), visc%BBL_meanKE_loss(isd:ied,jsd:jed), &
           visc%BBL_meanKE_loss_sqrtCd(isd:ied,jsd:jed), source=0.0)
  if (present(BBL_ustar)) visc%ustar_BBL(:,:) = BBL_ustar(:,:) * (fx%GV%m_to_H * fx%US%T_to_s)
  if (present(BBL_loss)) visc%BBL_meanKE_loss(:,:) = BBL_loss(:,:) * &
                                                     (fx%GV%m_to_H * (fx%US%m_to_L**2 * fx%US%T_to_s**3))
  if (present(BBL_loss_sqrtCd)) visc%BBL_meanKE_loss_sqrtCd(:,:) = BBL_loss_sqrtCd(:,:) * &
                                                     (fx%GV%m_to_H * (fx%US%m_to_L**2 * fx%US%T_to_s**3))
  if (present(tidal_dis)) then
    allocate(fluxes%BBL_tidal_dis(isd:ied,jsd:jed))
    fluxes%BBL_tidal_dis(:,:) = tidal_dis(:,:) * &
        (fx%US%kg_m3_to_R * (fx%US%m_to_Z * (fx%US%m_to_L**2 * fx%US%T_to_s**3)))
  endif

  allocate(stoch) ; stoch%pert_epbl = present(w1)
  if (present(w1)) then
    allocate(stoch%epbl1_wts(isd:ied,jsd:jed), stoch%epbl2_wts(isd:ied,jsd:jed))
    stoch%epbl1_wts(:,:) = w1(:,:) ; stoch%epbl2_wts(:,:) = w2(:,:)
  endif
  nullify(Waves)
  if (present(BBL_bflux)) BBLB(:,:) = BBL_bflux(:,:) * (fx%US%m_to_Z**2 * fx%US%T_to_s**3)

  call energetic_PBL(h3, u3, v3, tv, fluxes, visc, dt, Kd_int, fx%G, fx%GV, fx%US, CS, &
                     stoch, dSdT, dSdS, TKEf, B, BBLB, Waves)
  allocate(res%Kd, mold=Kd_int) ; allocate(res%MLD(isd:ied,jsd:jed), res%BBLD(isd:ied,jsd:jed))
  res%Kd(:,:,:) = Kd_int(:,:,:) * fx%GV%HZ_T_to_m2_s
  call energetic_PBL_get_MLD(CS, res%MLD, fx%G, fx%US, 1.0)
  res%BBLD(:,:) = CS%BBL_depth(:,:) * fx%US%Z_to_m
  res%Kd1(:) = res%Kd(fx%G%isc,fx%G%jsc,:) ; res%MLD1 = res%MLD(fx%G%isc,fx%G%jsc)
  res%BBLD1 = res%BBLD(fx%G%isc,fx%G%jsc)
  deallocate(stoch)
end subroutine run_driver

!> Call the column solver for the column at (i,j) in the way that the driver prepares its arguments, with
!! the default answer date, and return the diffusivity and boundary layer depth in MKS units.
subroutine column_ref(fx, CS, tv, i, j, ustar, bflux, tke1, Kd, MLD, uvel, absf_mks, ustar_used, MLD_guess)
  type(test_fixture_type), intent(inout) :: fx !< The model setup
  type(energetic_PBL_CS), intent(in)  :: CS    !< The ePBL control structure
  type(thermo_var_ptrs),  intent(in)  :: tv    !< The thermodynamic state
  integer,                intent(in)  :: i     !< The i-index of the column
  integer,                intent(in)  :: j     !< The j-index of the column
  real,                   intent(in)  :: ustar !< The friction velocity that sets the TKE input [m s-1]
  real,                   intent(in)  :: bflux !< The surface buoyancy flux [m2 s-3]
  real,                   intent(in)  :: tke1  !< The TKE forcing of the top layer [J m-2]
  real,                   intent(out) :: Kd(nz+1) !< The diffusivities at interfaces [m2 s-1]
  real,                   intent(out) :: MLD   !< The boundary layer depth [m]
  real,         optional, intent(in)  :: uvel(nz) !< The zonal velocity in each layer [m s-1]
  real,         optional, intent(in)  :: absf_mks !< The Coriolis parameter to use in place of the grid's [s-1]
  real,         optional, intent(in)  :: ustar_used !< The friction velocity used for mixing if it differs from
                                                !! the one that sets the TKE input [m s-1]
  real,         optional, intent(in)  :: MLD_guess !< The first guess at the boundary layer depth [m]
  ! Local variables
  type(ePBL_column_diags) :: eCD ! The column diagnostics, which are not used
  type(wave_parameters_CS), pointer :: Waves ! No wave information
  real, dimension(nz) :: h, dz, u, v, T0, S0, dSdT, dSdS, TKEf ! The column state in internal units
  real, dimension(nz+1) :: SpV_dt, Kd_int, mixvel, mixlen ! Internal-unit specific volume over the time step
                         ! [R-1 T-1 ~> m3 kg-1 s-1], diffusivity, mixing velocity and mixing length
  real :: p(nz) ! The pressure, which the linear equation of state does not use [R L2 T-2 ~> Pa]
  real :: dt, u_star, u_star_used, B_flux, absf, mech_TKE, MLD_io ! The time step [T ~> s], the friction velocities
                         ! [Z T-1 ~> m s-1], buoyancy flux [Z2 T-3 ~> m2 s-3], Coriolis parameter [T-1 ~> s-1],
                         ! TKE input [R Z3 T-2 ~> J m-2] and boundary layer depth [Z ~> m]
  integer :: k

  nullify(Waves)
  Kd_int(:) = 0.0 ! As in the driver, since the solver uses the zero it expects on entry
  dt = dt_s * fx%US%s_to_T
  p(:) = 0.0 ; u(:) = 0.0 ; v(:) = 0.0 ; TKEf(:) = 0.0
  if (present(uvel)) u(:) = uvel(:) * fx%US%m_s_to_L_T
  TKEf(1) = tke1 * (fx%US%W_m2_to_RZ3_T3 * fx%US%s_to_T)
  call calculate_specific_vol_derivs(tv%T(i,j,:), tv%S(i,j,:), p, dSdT, dSdS, tv%eqn_of_state)
  do k=1,nz
    h(k) = (dz_m * fx%GV%m_to_H) + fx%GV%H_subroundoff
    dz(k) = ((dz_m * fx%GV%m_to_H) * fx%GV%H_to_Z) + fx%GV%dZ_subroundoff
  enddo
  T0(:) = tv%T(i,j,:) ; S0(:) = tv%S(i,j,:)
  SpV_dt(:) = 1.0 / (dt * fx%GV%Rho0)
  u_star = ustar * (fx%US%m_to_Z * fx%US%T_to_s) ; u_star_used = u_star
  if (present(ustar_used)) u_star_used = ustar_used * (fx%US%m_to_Z * fx%US%T_to_s)
  u_star_used = max(u_star_used, CS%ustar_min)
  mech_TKE = dt * fx%GV%Rho0 * u_star**3
  B_flux = bflux * (fx%US%m_to_Z**2 * fx%US%T_to_s**3)
  absf = 0.25*((abs(fx%G%CoriolisBu(i,j)) + abs(fx%G%CoriolisBu(i-1,j-1))) + &
               (abs(fx%G%CoriolisBu(i,j-1)) + abs(fx%G%CoriolisBu(i-1,j))))
  if (present(absf_mks)) absf = absf_mks * fx%US%T_to_s
  MLD_io = -1.0 ; if (present(MLD_guess)) MLD_io = MLD_guess * fx%US%m_to_Z

  call ePBL_column(h, dz, u, v, T0, S0, dSdT, dSdS, SpV_dt, TKEf, B_flux, absf, u_star_used, u_star, &
                   mech_TKE, dt, MLD_io, Kd_int, mixvel, mixlen, fx%GV, fx%US, CS, eCD, Waves, fx%G, i, j)
  Kd(:) = Kd_int(:) * fx%GV%HZ_T_to_m2_s
  MLD = MLD_io * fx%US%Z_to_m
end subroutine column_ref

!> Return true if the diffusivities of a column are all finite and non-negative.
logical function kd_valid(Kd)
  real, intent(in) :: Kd(:) !< The diffusivities at interfaces [m2 s-1]

  kd_valid = all(Kd >= 0.0) .and. all(Kd < huge(Kd))
end function kd_valid

!> The maximum absolute difference between the diffusivities in the interior columns of two results.
real function max_kd_diff(fx, a, b)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(driver_result),     intent(in) :: a  !< One result
  type(driver_result),     intent(in) :: b  !< The other result

  max_kd_diff = maxval(abs(a%Kd(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:) - b%Kd(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:)))
end function max_kd_diff

!> With no wind and no buoyancy forcing, there is no energy to mix with: the diffusivity vanishes everywhere and
!! the boundary layer is only the surface layer.
subroutine test_no_forcing(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(energetic_PBL_CS) :: CS ! The ePBL control structure
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable, target :: T3(:,:,:), S3(:,:,:) ! Temperature and salinity [C ~> degC] and [S ~> ppt]
  real, allocatable :: us(:,:), bf(:,:) ! The surface friction velocity [m s-1] and buoyancy flux [m2 s-3]
  type(driver_result) :: res ! The result
  integer :: i, j

  call test_fixture_init(fx, "epbl_no_forcing", [character(len=60) :: eos_lines, 'F_0 = 1.0e-4'])
  call set_up_state(fx, CS, EOS, tv, T3, S3, 0.05)
  call uniform_2d(fx, 0.0, us) ; call uniform_2d(fx, 0.0, bf)
  call run_driver(fx, CS, tv, us, bf, res)
  call check_real_array(error, reshape(res%Kd(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:), [(fx%G%iec-fx%G%isc+1) * &
                        (fx%G%jec-fx%G%jsc+1) * (nz+1)]), spread(0.0, 1, (fx%G%iec-fx%G%isc+1) * &
                        (fx%G%jec-fx%G%jsc+1) * (nz+1)), more="no forcing gives no diffusivity", thr=0.0)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_rel(error, res%MLD(i,j), dz_m, "with no forcing the boundary layer is the surface layer")
  enddo ; enddo
  call energetic_PBL_end(CS)
  call test_fixture_end(fx)
end subroutine test_no_forcing

!> Wind stirring mixes a stratified column down to the boundary layer depth only: the diffusivity vanishes at the
!! surface and at the bottom, is positive at the interfaces above the boundary layer depth and zero below it,
!! and the boundary layer deepens with the friction velocity.
subroutine test_wind(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(energetic_PBL_CS) :: CS ! The ePBL control structure
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable, target :: T3(:,:,:), S3(:,:,:) ! Temperature and salinity [C ~> degC] and [S ~> ppt]
  real, allocatable :: us(:,:), bf(:,:) ! The surface friction velocity [m s-1] and buoyancy flux [m2 s-3]
  type(driver_result) :: res(5) ! The results for increasing friction velocity
  real, parameter :: ustars(5) = [0.0, 0.003, 0.006, 0.012, 0.024] ! The friction velocities [m s-1]
  integer :: n, K, i0, j0

  call test_fixture_init(fx, "epbl_wind", [character(len=60) :: eos_lines, 'F_0 = 1.0e-4'])
  call set_up_state(fx, CS, EOS, tv, T3, S3, 0.05)
  i0 = fx%G%isc ; j0 = fx%G%jsc
  call uniform_2d(fx, 0.0, bf)
  do n=1,5
    call uniform_2d(fx, ustars(n), us)
    call run_driver(fx, CS, tv, us, bf, res(n))
    call check(error, kd_valid(res(n)%Kd(i0,j0,:)), .true., more="diffusivities are finite and non-negative")
    call check_real(error, res(n)%Kd(i0,j0,1), 0.0, more="no diffusivity at the surface", thr=0.0)
    call check_real(error, res(n)%Kd(i0,j0,nz+1), 0.0, more="no diffusivity at the bottom", thr=0.0)
    call check(error, (res(n)%MLD(i0,j0) >= dz_m * (1.0-1.0e-12)) .and. &
                      (res(n)%MLD(i0,j0) <= (nz*dz_m) * (1.0+1.0e-12)), .true., &
               more="boundary layer depth is between the surface layer and the column depth")
    do K=2,nz
      call check(error, res(n)%Kd(i0,j0,K) > 0.0, real(K-1)*dz_m < res(n)%MLD(i0,j0), &
                 more="the interface is mixed only if it is above the boundary layer depth")
    enddo
    if (n > 1) call check(error, res(n)%MLD(i0,j0) > res(n-1)%MLD(i0,j0), .true., &
                          more="the boundary layer is deeper with stronger wind")
  enddo
  call check(error, res(5)%Kd(i0,j0,2) > res(2)%Kd(i0,j0,2), .true., &
      more="the top interface mixes more with stronger wind")
  call energetic_PBL_end(CS)
  call test_fixture_end(fx)
end subroutine test_wind

!> Surface cooling that releases energy by mixing through the top layer drives deeper mixing than the wind
!! alone, and more cooling mixes more.  With a constant mstar the buoyancy flux itself does not matter, only
!! the energy that the caller supplies.
subroutine test_cooling(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(energetic_PBL_CS) :: CS ! The ePBL control structure
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable, target :: T3(:,:,:), S3(:,:,:) ! Temperature and salinity [C ~> degC] and [S ~> ppt]
  real, allocatable :: us(:,:), bf(:,:), E(:,:) ! Friction velocity [m s-1], buoyancy flux [m2 s-3], TKE [J m-2]
  type(driver_result) :: calm, cool, cooler, flux_only ! The results
  integer :: i0, j0

  call test_fixture_init(fx, "epbl_cooling", [character(len=60) :: eos_lines, 'F_0 = 1.0e-4'])
  call set_up_state(fx, CS, EOS, tv, T3, S3, 0.05)
  i0 = fx%G%isc ; j0 = fx%G%jsc
  call uniform_2d(fx, 0.006, us) ; call uniform_2d(fx, -1.0e-7, bf)
  ! The energy released by mixing a buoyancy flux B through half of the top layer over a time step is
  ! rho0 |B| dt dz/2.
  call uniform_2d(fx, Rho0_mks * 1.0e-7 * dt_s * 0.5 * dz_m, E)
  call run_driver(fx, CS, tv, us, bf, flux_only)
  call run_driver(fx, CS, tv, us, bf, cool, tke1=E)
  E(:,:) = 4.0 * E(:,:) ; bf(:,:) = 4.0 * bf(:,:)
  call run_driver(fx, CS, tv, us, bf, cooler, tke1=E)
  bf(:,:) = 0.0 ; call run_driver(fx, CS, tv, us, bf, calm)
  call check_real_array(error, flux_only%Kd(i0,j0,:), calm%Kd(i0,j0,:), thr=0.0, &
                        more="with a constant mstar the buoyancy flux itself does not change the diffusivity")
  call check(error, cool%MLD(i0,j0) > calm%MLD(i0,j0), .true., more="cooling deepens the boundary layer")
  call check(error, cooler%MLD(i0,j0) > cool%MLD(i0,j0), .true., more="more cooling deepens it more")
  call check(error, sum(cool%Kd(i0,j0,:)) > sum(calm%Kd(i0,j0,:)), .true., more="cooling increases the diffusivity")
  call check(error, kd_valid(cooler%Kd(i0,j0,:)), .true., more="diffusivities are finite and non-negative")
  call energetic_PBL_end(CS)
  call test_fixture_end(fx)
end subroutine test_cooling

!> The driver agrees with the column solver on every column of a grid with forcing that varies from column to
!! column and a sheared flow, and the boundary layer depths that it reports are those of the columns.
subroutine test_driver_vs_column(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(energetic_PBL_CS) :: CS ! The ePBL control structure
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable, target :: T3(:,:,:), S3(:,:,:) ! Temperature and salinity [C ~> degC] and [S ~> ppt]
  real, allocatable :: us(:,:), bf(:,:), E(:,:) ! Friction velocity [m s-1], buoyancy flux [m2 s-3], TKE [J m-2]
  type(driver_result) :: res ! The result
  real, parameter :: uvel(nz) = [0.1, 0.08, 0.05, 0.02, 0.0] ! The zonal velocity [m s-1]
  real :: Kd(nz+1), MLD ! The column result [m2 s-1] and [m]
  integer :: i, j, n

  do n=1,2
    ! The second pass uses the conversion of mean kinetic energy to TKE, which makes the solver use its general
    ! iterative form and the velocity shear.
    call test_fixture_init(fx, "epbl_vs_column"//trim(merge("_mke", "    ", n==2)), [character(len=60) :: &
                           eos_lines, 'F_0 = 1.0e-4', merge('MKE_TO_TKE_EFFIC = 0.1', 'MKE_TO_TKE_EFFIC = 0.0', n==2)])
    call set_up_state(fx, CS, EOS, tv, T3, S3, 0.05)
    call uniform_2d(fx, 0.0, us) ; call uniform_2d(fx, 0.0, bf) ; call uniform_2d(fx, 0.0, E)
    do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
      us(i,j) = 0.004 + 0.003 * real(i - fx%G%isc) + 0.0015 * real(j - fx%G%jsc)
      bf(i,j) = -2.0e-8 * real(i - fx%G%isc + 1)
      E(i,j) = Rho0_mks * abs(bf(i,j)) * dt_s * 0.5 * dz_m
    enddo ; enddo
    call run_driver(fx, CS, tv, us, bf, res, tke1=E, uvel=uvel)
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      call column_ref(fx, CS, tv, i, j, us(i,j), bf(i,j), E(i,j), Kd, MLD, uvel=uvel)
      call check_real_array(error, res%Kd(i,j,:), Kd, thr=1.0e-12, more="driver diffusivity equals the column's")
      call check_rel(error, res%MLD(i,j), MLD, "driver boundary layer depth equals the column's")
    enddo ; enddo
    call check(error, maxval(res%MLD(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec)) > &
                      minval(res%MLD(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec)), .true., &
               more="the columns differ, so the comparison tests the indexing")
    call energetic_PBL_end(CS)
    call test_fixture_end(fx)
  enddo
end subroutine test_driver_vs_column

!> Columns with the same forcing give the same result, bit for bit, and the boundary layer depths that
!! energetic_PBL_get_MLD returns are those that the driver found, in the units that are asked for.
subroutine test_uniform_and_get_mld(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(energetic_PBL_CS) :: CS ! The ePBL control structure
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable, target :: T3(:,:,:), S3(:,:,:) ! Temperature and salinity [C ~> degC] and [S ~> ppt]
  real, allocatable :: us(:,:), bf(:,:) ! The surface friction velocity [m s-1] and buoyancy flux [m2 s-3]
  real, allocatable :: MLD_Z(:,:), MLD_km(:,:) ! The boundary layer depth [Z ~> m] and [km]
  type(driver_result) :: res ! The result
  integer :: i, j, i0, j0

  call test_fixture_init(fx, "epbl_uniform", [character(len=60) :: eos_lines, 'F_0 = 1.0e-4'])
  call set_up_state(fx, CS, EOS, tv, T3, S3, 0.05)
  i0 = fx%G%isc ; j0 = fx%G%jsc
  call uniform_2d(fx, 0.012, us) ; call uniform_2d(fx, 0.0, bf)
  call run_driver(fx, CS, tv, us, bf, res)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real_array(error, res%Kd(i,j,:), res%Kd(i0,j0,:), thr=0.0, more="uniform forcing, same diffusivity")
    call check_real(error, res%MLD(i,j), res%MLD(i0,j0), thr=0.0, more="uniform forcing, same boundary layer depth")
  enddo ; enddo
  call check(error, res%MLD(i0,j0) > 2.0*dz_m, .true., more="the boundary layer is more than one layer deep")

  allocate(MLD_Z(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), MLD_km(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=-1.0)
  call energetic_PBL_get_MLD(CS, MLD_Z, fx%G, fx%US)
  call check_rel(error, MLD_Z(i0,j0), CS%ML_depth(i0,j0), "default units are Z")
  call check_rel(error, MLD_Z(i0,j0) * fx%US%Z_to_m, res%MLD(i0,j0), "default units convert to meters")
  call energetic_PBL_get_MLD(CS, MLD_km, fx%G, fx%US, 1.0e-3)
  call check_rel(error, MLD_km(i0,j0), 1.0e-3 * res%MLD(i0,j0), "boundary layer depth in km")
  call check(error, MLD_km(fx%G%isc-1,j0) < 0.0, .true., more="points outside the computational domain are not set")
  call energetic_PBL_end(CS)
  call test_fixture_end(fx)
end subroutine test_uniform_and_get_mld

!> Land points have no diffusivity and a zero boundary layer depth, and do not change the other columns.
subroutine test_land(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(energetic_PBL_CS) :: CS ! The ePBL control structure
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable, target :: T3(:,:,:), S3(:,:,:) ! Temperature and salinity [C ~> degC] and [S ~> ppt]
  real, allocatable :: us(:,:), bf(:,:) ! The surface friction velocity [m s-1] and buoyancy flux [m2 s-3]
  type(driver_result) :: ocean, land ! The results without and with a land point
  integer :: i, j, il, jl

  call test_fixture_init(fx, "epbl_land", [character(len=60) :: eos_lines, 'F_0 = 1.0e-4'])
  call set_up_state(fx, CS, EOS, tv, T3, S3, 0.05)
  call uniform_2d(fx, 0.012, us) ; call uniform_2d(fx, 0.0, bf)
  call run_driver(fx, CS, tv, us, bf, ocean)
  il = fx%G%isc + 1 ; jl = fx%G%jsc + 1
  fx%G%mask2dT(il,jl) = 0.0
  call run_driver(fx, CS, tv, us, bf, land)
  fx%G%mask2dT(il,jl) = 1.0 ! Restore the shared grid
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    if ((i == il) .and. (j == jl)) then
      call check_real_array(error, land%Kd(i,j,:), spread(0.0, 1, nz+1), thr=0.0, more="no diffusivity on land")
      call check_real(error, land%MLD(i,j), 0.0, thr=0.0, more="no boundary layer depth on land")
    else
      call check_real_array(error, land%Kd(i,j,:), ocean%Kd(i,j,:), thr=0.0, more="ocean diffusivity beside land")
      call check_real(error, land%MLD(i,j), ocean%MLD(i,j), thr=0.0, more="ocean boundary layer beside land")
    endif
  enddo ; enddo
  call energetic_PBL_end(CS)
  call test_fixture_end(fx)
end subroutine test_land

!> A stress magnitude of rho0 u*^2 gives the same mixing as the friction velocity u* in the Boussinesq model,
!! ice shelves blend their friction velocity with the ocean's in the way that the driver documents, with the
!! TKE input of the open ocean friction velocity, and a column that is not under a shelf is unchanged.
subroutine test_stress_and_shelf(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(energetic_PBL_CS) :: CS ! The ePBL control structure
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable, target :: T3(:,:,:), S3(:,:,:) ! Temperature and salinity [C ~> degC] and [S ~> ppt]
  real, allocatable :: us(:,:), bf(:,:), us_sh(:,:), fr(:,:) ! Forcing [m s-1], [m2 s-3], [m s-1], [nondim]
  type(driver_result) :: base, tau, shelf ! The results
  real :: Kd(nz+1), MLD ! The column result [m2 s-1] and [m]
  integer :: i, j, i0, j0

  call test_fixture_init(fx, "epbl_stress_shelf", [character(len=60) :: eos_lines, 'F_0 = 1.0e-4'])
  call set_up_state(fx, CS, EOS, tv, T3, S3, 0.05)
  i0 = fx%G%isc ; j0 = fx%G%jsc
  call uniform_2d(fx, 0.012, us) ; call uniform_2d(fx, 0.0, bf)
  call run_driver(fx, CS, tv, us, bf, base)
  call run_driver(fx, CS, tv, us, bf, tau, use_tau=.true.)
  call check_real_array(error, tau%Kd(i0,j0,:), base%Kd(i0,j0,:), thr=1.0e-9, &
      more="stress magnitude vs friction velocity")
  call check_rel(error, tau%MLD(i0,j0), base%MLD(i0,j0), "stress magnitude vs friction velocity, boundary layer depth")

  call uniform_2d(fx, 0.03, us_sh) ; call uniform_2d(fx, 0.5, fr)
  fr(i0+1,:) = 0.0 ! The columns with i = isc+1 are not under a shelf.
  call run_driver(fx, CS, tv, us, bf, shelf, ustar_shelf=us_sh, frac_shelf=fr)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    if (i == i0+1) then
      call check_real_array(error, shelf%Kd(i,j,:), base%Kd(i,j,:), thr=0.0, more="no shelf, no change")
    else
      ! The friction velocity is 0.5*0.012 + 0.5*0.03, while the wind TKE input uses 0.012.
      call column_ref(fx, CS, tv, i, j, 0.012, 0.0, 0.0, Kd, MLD, ustar_used=0.021)
      call check_real_array(error, shelf%Kd(i,j,:), Kd, thr=1.0e-12, more="shelf diffusivity from the blended u*")
      call check_rel(error, shelf%MLD(i,j), MLD, "shelf boundary layer depth from the blended u*")
    endif
  enddo ; enddo
  call check(error, shelf%MLD(i0,j0) /= base%MLD(i0,j0), .true., more="the shelf changes the boundary layer")
  call energetic_PBL_end(CS)
  call test_fixture_end(fx)
end subroutine test_stress_and_shelf

!> The rotation rate that sets the decay scale is the local Coriolis parameter by default, 2 Omega with
!! ML_OMEGA_FRAC = 1, and a blend of the squares for fractions between, as documented.
subroutine test_omega_frac(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(energetic_PBL_CS) :: CS ! The ePBL control structure
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable, target :: T3(:,:,:), S3(:,:,:) ! Temperature and salinity [C ~> degC] and [S ~> ppt]
  real, allocatable :: us(:,:), bf(:,:) ! The surface friction velocity [m s-1] and buoyancy flux [m2 s-3]
  type(driver_result) :: res ! The result
  real, parameter :: omega = 7.2921e-5 ! The default rotation rate [s-1]
  real, parameter :: fracs(3) = [0.0, 0.5, 1.0] ! The values of ML_OMEGA_FRAC
  real :: absf ! The Coriolis parameter used for the decay scale [s-1]
  real :: Kd(nz+1), MLD ! The column result [m2 s-1] and [m]
  real :: mld_f ! The boundary layer depth with the grid's Coriolis parameter [m]
  character(len=40) :: line ! A line of the parameter file
  integer :: n, i0, j0

  do n=1,3
    write(line, '("ML_OMEGA_FRAC = ",f4.2)') fracs(n)
    call test_fixture_init(fx, "epbl_omega"//char(48+n), [character(len=60) :: eos_lines, 'F_0 = 1.0e-4', line])
    call set_up_state(fx, CS, EOS, tv, T3, S3, 0.05)
    i0 = fx%G%isc ; j0 = fx%G%jsc
    call uniform_2d(fx, 0.012, us) ; call uniform_2d(fx, 0.0, bf)
    call run_driver(fx, CS, tv, us, bf, res)
    absf = sqrt((fracs(n) * 4.0 * omega**2) + (1.0 - fracs(n)) * (f_cor_mks)**2)
    call column_ref(fx, CS, tv, i0, j0, 0.012, 0.0, 0.0, Kd, MLD, absf_mks=absf)
    call check_real_array(error, res%Kd(i0,j0,:), Kd, thr=1.0e-12, &
        more="diffusivity with ML_OMEGA_FRAC = "//line(18:21))
    call check_rel(error, res%MLD(i0,j0), MLD, "boundary layer depth with ML_OMEGA_FRAC = "//line(18:21))
    if (n == 1) mld_f = res%MLD(i0,j0)
    if (n == 3) call check(error, res%MLD(i0,j0) /= mld_f, .true., &
        more="2 Omega gives a different boundary layer than f")
    call energetic_PBL_end(CS)
    call test_fixture_end(fx)
  enddo
end subroutine test_omega_frac

!> Stochastic weights of one leave the answer unchanged, a weight that increases the TKE
!! generation deepens the boundary layer and one that decreases it makes it shallower, and a weight that
!! removes the dissipation of mechanical TKE deepens it.
subroutine test_stochastic(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(energetic_PBL_CS) :: CS ! The ePBL control structure
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable, target :: T3(:,:,:), S3(:,:,:) ! Temperature and salinity [C ~> degC] and [S ~> ppt]
  real, allocatable :: us(:,:), bf(:,:), w1(:,:), w2(:,:) ! Forcing and the stochastic weights
  type(driver_result) :: base, ones, more_gen, less_gen, no_diss ! The results
  integer :: i0, j0

  call test_fixture_init(fx, "epbl_stochastic", [character(len=60) :: eos_lines, 'F_0 = 1.0e-4'])
  call set_up_state(fx, CS, EOS, tv, T3, S3, 0.05)
  i0 = fx%G%isc ; j0 = fx%G%jsc
  call uniform_2d(fx, 0.008, us) ; call uniform_2d(fx, 0.0, bf)
  call uniform_2d(fx, 1.0, w1) ; call uniform_2d(fx, 1.0, w2)
  call run_driver(fx, CS, tv, us, bf, base)
  call run_driver(fx, CS, tv, us, bf, ones, w1=w1, w2=w2)
  call check_real_array(error, ones%Kd(i0,j0,:), base%Kd(i0,j0,:), thr=1.0e-12, more="unit weights change nothing")
  w1(:,:) = 1.5
  call run_driver(fx, CS, tv, us, bf, more_gen, w1=w1, w2=w2)
  w1(:,:) = 0.5
  call run_driver(fx, CS, tv, us, bf, less_gen, w1=w1, w2=w2)
  w1(:,:) = 1.0 ; w2(:,:) = 0.0
  call run_driver(fx, CS, tv, us, bf, no_diss, w1=w1, w2=w2)
  call check(error, more_gen%MLD(i0,j0) > base%MLD(i0,j0), .true., more="more generation deepens the boundary layer")
  call check(error, less_gen%MLD(i0,j0) < base%MLD(i0,j0), .true., more="less generation makes it shallower")
  call check(error, no_diss%MLD(i0,j0) > base%MLD(i0,j0), .true., more="no dissipation deepens the boundary layer")
  call energetic_PBL_end(CS)
  call test_fixture_end(fx)
end subroutine test_stochastic

!> After energetic_PBL_end the arrays of boundary layer depths are released.
subroutine test_end(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(energetic_PBL_CS) :: CS ! The ePBL control structure

  call test_fixture_init(fx, "epbl_end", [character(len=60) :: 'F_0 = 1.0e-4'])
  call energetic_PBL_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS)
  call check(error, allocated(CS%ML_depth) .and. allocated(CS%BBL_depth), .true., &
             more="the depth arrays are allocated by the initialization")
  call check(error, all(lbound(CS%ML_depth) == [fx%G%isd, fx%G%jsd]) .and. &
                    all(ubound(CS%ML_depth) == [fx%G%ied, fx%G%jed]), .true., more="the depth arrays cover the halos")
  call energetic_PBL_end(CS)
  call check(error, allocated(CS%ML_depth) .or. allocated(CS%BBL_depth), .false., &
             more="the depth arrays are released by energetic_PBL_end")
  call test_fixture_end(fx)
end subroutine test_end

!> Run the driver on uniform columns in a fixture with the given parameters, and return the result and the largest
!! difference between the diffusivity of the driver and that of the column solver, which is not evaluated for
!! parameter choices where the driver prepares the arguments differently (EPBL_ANSWER_DATE before 20240101).
subroutine run_with(name, lines, res, ref_diff, ustar, E, BBL_ustar, BBL_loss, dTdk, BBL_loss_sqrtCd, tidal, bflux)
  character(len=*), intent(in) :: name     !< A unique name for the test
  character(len=*), intent(in) :: lines(:) !< Lines of parameters for the test
  type(driver_result), intent(out) :: res  !< The diffusivities and boundary layer depths of the driver
  real, intent(out) :: ref_diff !< The largest difference from the column solver [m2 s-1]
  real, intent(in) :: ustar !< The friction velocity [m s-1]
  real, intent(in) :: E     !< The TKE forcing of the top layer [J m-2]
  real, optional, intent(in) :: BBL_ustar !< The bottom friction velocity [m s-1]
  real, optional, intent(in) :: BBL_loss  !< The mean KE loss in the bottom boundary layer [m3 s-3]
  real, optional, intent(in) :: dTdk      !< The temperature decrease per layer [degC]
  real, optional, intent(in) :: BBL_loss_sqrtCd !< The mean KE loss divided by sqrt(Cd) [m3 s-3]
  real, optional, intent(in) :: tidal     !< The tidal dissipation in the bottom boundary layer [W m-2]
  real, optional, intent(in) :: bflux     !< The surface buoyancy flux [m2 s-3]
  ! Local variables
  type(test_fixture_type), target :: fx ! The model setup
  type(energetic_PBL_CS) :: CS ! The ePBL control structure
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable, target :: T3(:,:,:), S3(:,:,:) ! Temperature and salinity [C ~> degC] and [S ~> ppt]
  real, allocatable :: us(:,:), bf(:,:), tk(:,:), ub(:,:), lo(:,:), ls(:,:), td(:,:) ! Forcing and bottom layer fields
  real :: Kd(nz+1), MLD ! The column result [m2 s-1] and [m]
  real :: dT ! The temperature decrease per layer [degC]
  real :: B_mks ! The surface buoyancy flux [m2 s-3]
  integer :: i0, j0

  call test_fixture_init(fx, name, [character(len=80) :: eos_lines, 'F_0 = 1.0e-4', lines])
  dT = 0.05 ; if (present(dTdk)) dT = dTdk
  call set_up_state(fx, CS, EOS, tv, T3, S3, dT)
  i0 = fx%G%isc ; j0 = fx%G%jsc
  call uniform_2d(fx, ustar, us) ; call uniform_2d(fx, 0.0, bf) ; call uniform_2d(fx, E, tk)
  if (present(bflux)) bf(:,:) = bflux
  call uniform_2d(fx, 0.0, ub) ; call uniform_2d(fx, 0.0, lo)
  if (present(BBL_ustar)) ub(:,:) = BBL_ustar
  if (present(BBL_loss)) lo(:,:) = BBL_loss
  call uniform_2d(fx, 0.0, ls) ; call uniform_2d(fx, 0.0, td)
  if (present(BBL_loss_sqrtCd)) ls(:,:) = BBL_loss_sqrtCd
  if (present(tidal)) td(:,:) = tidal
  call run_driver(fx, CS, tv, us, bf, res, tke1=tk, BBL_ustar=ub, BBL_loss=lo, BBL_loss_sqrtCd=ls, tidal_dis=td)
  ref_diff = 0.0
  if (CS%answer_date >= 20240101) then
    B_mks = 0.0 ; if (present(bflux)) B_mks = bflux
    call column_ref(fx, CS, tv, i0, j0, ustar, B_mks, E, Kd, MLD)
    ref_diff = maxval(abs(res%Kd(i0,j0,:) - Kd))
    if (CS%ePBL_BBL_effic + CS%ePBL_tidal_effic > 0.0) ref_diff = 0.0 ! The reference has no bottom boundary layer.
    if (CS%ePBL_BBL_use_mstar) ref_diff = 0.0
  endif
  call energetic_PBL_end(CS)
  call test_fixture_end(fx)
end subroutine run_with



!> Parameter choices that change the surface boundary layer solution take the paths of the module that they
!! select: each driver result agrees with the column solver run with the same parameters, the options that
!! are algebraically equivalent agree with the default, and the others change the boundary layer in the
!! direction that their documentation gives.
subroutine test_options(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(driver_result) :: base, r, om4 ! The default result, a result, and the OM4 mstar result
  real :: rd ! The difference between the driver and the column solver [m2 s-1]
  real :: rd_base ! The difference between the driver and the column solver for the default [m2 s-1]

  call run_with("epbl_opt_base", [character(len=60) :: 'NK = 5'], base, rd_base, 0.012, 0.5)
  call check_real(error, rd_base, 0.0, more="default, driver vs column solver", thr=1.0e-12)
  call check(error, kd_valid(base%Kd1), .true., more="default diffusivities")

  ! The incremental form of the potential energy calculation is algebraically the same as the original form.
  call run_with("epbl_opt_pe", ['EPBL_ORIGINAL_PE_CALC = False'], r, rd, 0.012, 0.5)
  call check_real(error, rd, 0.0, more="new PE calculation, driver vs column solver", thr=1.0e-12)
  call check_real_array(error, r%Kd1, base%Kd1, thr=1.0e-9, more="new PE calculation agrees with the original")
  call check_real(error, r%MLD1, base%MLD1, thr=1.0e-6, more="new PE calculation, boundary layer depth")

  ! Older answer dates only change how cube roots are taken.
  call run_with("epbl_opt_date", ['EPBL_ANSWER_DATE = 20181231'], r, rd, 0.012, 0.5)
  call check_real_array(error, r%Kd1, base%Kd1, thr=1.0e-9, more="old answer date agrees to roundoff")

  ! The direct solution for the diffusivity gives a similar result to the iterative solution, which it
  ! replaces when there is no conversion of mean kinetic energy.
  call run_with("epbl_opt_direct", [character(len=60) :: 'DIRECT_EPBL_MIXING_CALC = True', &
                'EPBL_ORIGINAL_PE_CALC = False'], r, rd, 0.012, 0.5)
  call check_real(error, rd, 0.0, more="direct calculation, driver vs column solver", thr=1.0e-12)
  call check(error, kd_valid(r%Kd1), .true., more="direct calculation diffusivities")
  call check_real(error, r%MLD1, base%MLD1, thr=2.0, more="direct calculation, boundary layer depth")

  ! The two methods of iterating for the boundary layer depth stop within the tolerance of 1 m.
  call run_with("epbl_opt_bisect", ['EPBL_MLD_BISECTION = True'], r, rd, 0.012, 0.5)
  call check_real(error, rd, 0.0, more="bisection, driver vs column solver", thr=1.0e-12)
  call check_real(error, r%MLD1, base%MLD1, thr=2.0, more="bisection agrees within twice the tolerance")
  call run_with("epbl_opt_itbug", ['EPBL_MLD_ITER_BUG = True'], r, rd, 0.012, 0.5)
  call check_real(error, rd, 0.0, more="iteration bug, driver vs column solver", thr=1.0e-12)
  call check_real(error, r%MLD1, base%MLD1, thr=2.0, more="iteration bug changes the answer by less than 2 m here")
  call run_with("epbl_opt_noit", ['USE_MLD_ITERATION = False'], r, rd, 0.012, 0.5)
  call check_real(error, rd, 0.0, more="no iteration, driver vs column solver", thr=1.0e-12)
  call check(error, abs(r%MLD1 - base%MLD1) > 0.5, .true., more="without iteration the mixing length is different")

  ! The mstar closures give a smaller mstar than 1.2 here: C_Ek ln(u*/(f h)) is about 0.17 for the OM4
  ! closure, so that there is less energy for mixing and the boundary layer is shallower.
  call run_with("epbl_opt_om4", [character(len=60) :: 'EPBL_MSTAR_SCHEME = OM4', 'MSTAR_CAP = 1.25'], om4, rd, &
                0.012, 0.5)
  call check_real(error, rd, 0.0, more="OM4 mstar, driver vs column solver", thr=1.0e-12)
  call check(error, om4%MLD1 < base%MLD1, .true., more="OM4 mstar is smaller than a constant 1.2")
  call run_with("epbl_opt_rh18", [character(len=60) :: 'EPBL_MSTAR_SCHEME = REICHL_H18', 'MSTAR_CAP = 1.25'], r, rd, &
                0.012, 0.5)
  call check_real(error, rd, 0.0, more="RH18 mstar, driver vs column solver", thr=1.0e-12)
  call check(error, r%MLD1 < base%MLD1, .true., more="RH18 mstar is smaller than a constant 1.2")
  call run_with("epbl_opt_om4b", [character(len=60) :: 'MSTAR_MODE = 2', 'MSTAR_CAP = 1.25'], r, rd, 0.012, 0.5)
  call check_real_array(error, r%Kd1, om4%Kd1, thr=0.0, more="the archaic MSTAR_MODE = 2 is EPBL_MSTAR_SCHEME = OM4")
  call run_with("epbl_opt_mstar_hi", ['MSTAR = 2.4'], r, rd, 0.012, 0.5)
  call check(error, r%MLD1 > base%MLD1, .true., more="a larger MSTAR gives more mixing energy and a deeper layer")
  call run_with("epbl_opt_mstar_lo", ['MSTAR = 0.6'], r, rd, 0.012, 0.5)
  call check(error, r%MLD1 < base%MLD1, .true., more="a smaller MSTAR gives a shallower layer")

  call run_with("epbl_opt_vel", ['EPBL_VEL_SCALE_SCHEME = REICHL_H18'], r, rd, 0.012, 0.5)
  call check_real(error, rd, 0.0, more="RH18 velocity scale, driver vs column solver", thr=1.0e-12)
  call check(error, abs(r%Kd1(2) - base%Kd1(2)) > 1.0e-4, .true., &
      more="the RH18 velocity scale changes the diffusivity")
  call run_with("epbl_opt_decay", ['TKE_DECAY = 1.0'], r, rd, 0.012, 0.5)
  call check_real(error, rd, 0.0, more="less decay, driver vs column solver", thr=1.0e-12)
  call check(error, r%MLD1 > base%MLD1, .true., more="a smaller TKE decay rate gives a deeper layer")
  call run_with("epbl_opt_ekman", ['EKMAN_SCALE_COEF = 2.0'], r, rd, 0.012, 0.5)
  call check_real(error, rd, 0.0, more="Ekman scale, driver vs column solver", thr=1.0e-12)
  call check(error, r%Kd1(2) < base%Kd1(2), .true., more="a larger EKMAN_SCALE_COEF decreases the diffusivity")
  call run_with("epbl_opt_velfac", ['EPBL_VEL_SCALE_FACTOR = 0.5'], r, rd, 0.012, 0.5)
  call check_real(error, rd, 0.0, more="velocity scale factor, driver vs column solver", thr=1.0e-12)
  call check(error, r%Kd1(2) < 0.75 * base%Kd1(2), .true., more="halving the velocity scale reduces the diffusivity")
  call run_with("epbl_opt_minlen", [character(len=60) :: 'EPBL_MIN_MIX_LEN = 5.0', 'MIX_LEN_EXPONENT = 1.0'], r, rd, &
                0.012, 0.5)
  call check_real(error, rd, 0.0, more="mixing length options, driver vs column solver", thr=1.0e-12)
  call run_with("epbl_opt_conv", [character(len=60) :: 'NSTAR = 0.4', 'MSTAR_CONV_ADJ = 0.5', &
      'WSTAR_USTAR_COEF = 0.5', &
                'EPBL_TRANSITION_SCALE = 0.2'], r, rd, 0.012, 0.5)
  call check_real(error, rd, 0.0, more="convective options, driver vs column solver", thr=1.0e-12)
  call check(error, kd_valid(r%Kd1), .true., more="convective options diffusivities")
  ! Without velocity shear there is no mean kinetic energy to convert to TKE.
  call run_with("epbl_opt_mke", ['MKE_TO_TKE_EFFIC = 0.1'], r, rd, 0.012, 0.5)
  call check_real_array(error, r%Kd1, base%Kd1, thr=0.0, more="no shear, no MKE conversion")
end subroutine test_options

!> With the previous boundary layer depth used as the first guess, the depth found is the same, to the 1 m
!! tolerance of the iteration, as when there is no first guess, and the stored depth is what is reused.
subroutine test_mld_guess(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(energetic_PBL_CS) :: CS ! The ePBL control structure
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable, target :: T3(:,:,:), S3(:,:,:) ! Temperature and salinity [C ~> degC] and [S ~> ppt]
  real, allocatable :: us(:,:), bf(:,:), E(:,:) ! Friction velocity [m s-1], buoyancy flux [m2 s-3], TKE [J m-2]
  type(driver_result) :: first, second, third ! The results of successive calls
  real :: Kd(nz+1), MLD ! The column result [m2 s-1] and [m]

  call test_fixture_init(fx, "epbl_mld_guess", [character(len=60) :: eos_lines, 'F_0 = 1.0e-4', &
                         'MLD_ITERATION_GUESS = True'])
  call set_up_state(fx, CS, EOS, tv, T3, S3, 0.05)
  call uniform_2d(fx, 0.012, us) ; call uniform_2d(fx, 0.0, bf) ; call uniform_2d(fx, 0.5, E)
  call run_driver(fx, CS, tv, us, bf, first, tke1=E)
  call run_driver(fx, CS, tv, us, bf, second, tke1=E)
  call check_real(error, second%MLD1, first%MLD1, thr=1.0, more="the depth found with a first guess")
  ! The guess for the third call is the depth that the second call stored.
  call column_ref(fx, CS, tv, fx%G%isc, fx%G%jsc, 0.012, 0.0, 0.5, Kd, MLD, MLD_guess=second%MLD1)
  call run_driver(fx, CS, tv, us, bf, third, tke1=E)
  call check_real_array(error, third%Kd1, Kd, thr=1.0e-12, more="the stored depth is the next first guess")
  call check_rel(error, third%MLD1, MLD, "the stored depth is the next first guess, depth")
  call energetic_PBL_end(CS)
  call test_fixture_end(fx)
end subroutine test_mld_guess

!> Bottom boundary layer mixing with no surface forcing is driven by the energy lost to bottom drag, is confined
!! to the interfaces within the bottom boundary layer depth that is found, and increases with the energy.
subroutine test_bbl_confined(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(driver_result) :: res(5) ! The results for increasing drag loss
  real, parameter :: loss(5) = [0.0, 2.0e-6, 4.0e-6, 6.0e-6, 8.0e-6] ! The mean KE loss to drag [m3 s-3]
  real :: rd ! The difference between the driver and the column solver [m2 s-1]
  integer :: n, K

  do n=1,5
    call run_with("epbl_bbl_conf"//char(48+n), ['EPBL_BBL_EFFIC = 0.2'], res(n), rd, 0.0, 0.0, BBL_ustar=0.005, &
                  BBL_loss=loss(n))
    call check(error, kd_valid(res(n)%Kd1), .true., more="bottom boundary layer diffusivities are valid")
    call check_real(error, res(n)%Kd1(1), 0.0, thr=0.0, more="no diffusivity at the surface")
    call check_real(error, res(n)%Kd1(nz+1), 0.0, thr=0.0, more="no diffusivity at the bottom")
    call check_real(error, res(n)%MLD1, dz_m, thr=1.0e-9, more="no surface forcing, surface layer only")
    if (n == 1) then
      call check_real_array(error, res(n)%Kd1, spread(0.0, 1, nz+1), thr=0.0, more="no drag loss, no mixing")
      call check_real(error, res(n)%BBLD1, 0.0, thr=0.0, more="no drag loss, no bottom boundary layer")
    else
      call check(error, res(n)%BBLD1 > 0.0, .true., more="drag loss gives a bottom boundary layer")
      call check(error, res(n)%Kd1(nz) > 0.0, .true., more="the interface just above the bottom is mixed")
      do K=2,nz
        call check(error, res(n)%Kd1(K) > 0.0, real(nz+1-K)*dz_m < res(n)%BBLD1, &
                   more="the interface is mixed only if it is in the bottom boundary layer")
      enddo
      call check(error, res(n)%BBLD1 > res(n-1)%BBLD1, .true., more="more drag loss gives a thicker bottom layer")
      call check(error, sum(res(n)%Kd1) > sum(res(n-1)%Kd1), .true., more="more drag loss gives more mixing")
    endif
  enddo
end subroutine test_bbl_confined

!> The bottom mixing adds to the surface mixing and does not change it where the two boundary layers do not
!! overlap.  Without a nonzero BBL efficiency or tidal efficiency, the drag loss is ignored.
subroutine test_bbl_with_wind(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(driver_result) :: wind, both, off ! The results with wind alone, with both and with BBL mixing not enabled
  real :: rd ! The difference between the driver and the column solver [m2 s-1]

  call run_with("epbl_bbl_wind0", [character(len=60) :: 'NK = 5'], wind, rd, 0.012, 0.5)
  call run_with("epbl_bbl_wind1", ['EPBL_BBL_EFFIC = 0.2'], both, rd, 0.012, 0.5, BBL_ustar=0.005, BBL_loss=8.0e-6)
  call run_with("epbl_bbl_wind2", [character(len=60) :: 'NK = 5'], off, rd, 0.012, 0.5, BBL_ustar=0.005, &
      BBL_loss=8.0e-6)
  call check_real_array(error, off%Kd1, wind%Kd1, thr=0.0, more="drag loss without BBL efficiency changes nothing")
  call check_real(error, off%BBLD1, 0.0, thr=0.0, more="no bottom boundary layer depth when the BBL mixing is off")
  call check_real_array(error, both%Kd1(1:3), wind%Kd1(1:3), thr=1.0e-12, &
      more="surface mixing is not changed by BBL mixing")
  call check(error, all(both%Kd1 >= wind%Kd1), .true., more="BBL mixing only adds to the diffusivity")
  call check(error, both%Kd1(nz-1) > wind%Kd1(nz-1), .true., more="BBL mixing adds diffusivity above the bottom")
  call check_real(error, both%MLD1, wind%MLD1, thr=1.0e-12, rel=.true., &
      more="BBL mixing does not change the surface depth")
  call check(error, both%BBLD1 > 0.0, .true., more="the bottom boundary layer has a depth")
end subroutine test_bbl_with_wind

!> The energy for bottom mixing can come from the drag loss times EPBL_BBL_EFFIC, from tidal dissipation times
!! EPBL_BBL_TIDAL_EFFIC, or from mstar times ustar^3.  Dissipation of rho0 times the drag loss with the same
!! efficiency is equivalent, the two sources add, the bug flag recovers the use of the other drag loss field, and
!! the mstar form depends on the bottom friction velocity but not the drag loss.
subroutine test_bbl_sources(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(driver_result) :: drag, tidal, split, bug, nobug, ms1, ms2, ms3, ms4, none ! The results
  real :: rd ! The difference between the driver and the column solver [m2 s-1]
  real, parameter :: loss = 4.0e-6 ! The mean KE loss to drag [m3 s-3]

  call run_with("epbl_src_drag", ['EPBL_BBL_EFFIC = 0.2'], drag, rd, 0.0, 0.0, BBL_ustar=0.005, BBL_loss=loss)
  ! The tidal dissipation in W m-2 that has the energy of the drag loss in m3 s-3 is rho0 times it.
  call run_with("epbl_src_tidal", ['EPBL_BBL_TIDAL_EFFIC = 0.2'], tidal, rd, 0.0, 0.0, BBL_ustar=0.005, &
                tidal=Rho0_mks * loss)
  call check_real_array(error, tidal%Kd1, drag%Kd1, thr=1.0e-9, more="tidal source equals the drag loss source")
  call check_real(error, tidal%BBLD1, drag%BBLD1, thr=1.0e-6, more="tidal source, bottom boundary layer depth")
  call run_with("epbl_src_split", [character(len=60) :: 'EPBL_BBL_EFFIC = 0.1', 'EPBL_BBL_TIDAL_EFFIC = 0.1'], &
                split, rd, 0.0, 0.0, BBL_ustar=0.005, BBL_loss=loss, tidal=Rho0_mks * loss)
  call check_real_array(error, split%Kd1, drag%Kd1, thr=1.0e-9, more="half of each source equals the drag loss source")
  call run_with("epbl_src_none", ['EPBL_BBL_TIDAL_EFFIC = 0.2'], none, rd, 0.0, 0.0, BBL_ustar=0.005, BBL_loss=loss)
  call check_real_array(error, none%Kd1, spread(0.0, 1, nz+1), thr=0.0, more="no tidal dissipation, no mixing")

  call run_with("epbl_src_bug", [character(len=60) :: 'EPBL_BBL_EFFIC = 0.2', 'EPBL_BBL_EFFIC_BUG = True'], bug, rd, &
                0.0, 0.0, BBL_ustar=0.005, BBL_loss=1.0, BBL_loss_sqrtCd=loss)
  call check_real_array(error, bug%Kd1, drag%Kd1, thr=1.0e-9, more="the bug flag uses the field divided by sqrt(Cd)")
  call run_with("epbl_src_nobug", ['EPBL_BBL_EFFIC = 0.2'], nobug, rd, 0.0, 0.0, BBL_ustar=0.005, &
                BBL_loss=loss, BBL_loss_sqrtCd=1.0)
  call check_real_array(error, nobug%Kd1, drag%Kd1, thr=0.0, more="without the bug flag that field is not used")

  call run_with("epbl_src_ms1", ['EPBL_BBL_USE_MSTAR = True'], ms1, rd, 0.0, 0.0, BBL_ustar=0.005, BBL_loss=0.0)
  call run_with("epbl_src_ms2", ['EPBL_BBL_USE_MSTAR = True'], ms2, rd, 0.0, 0.0, BBL_ustar=0.005, BBL_loss=loss)
  call run_with("epbl_src_ms3", ['EPBL_BBL_USE_MSTAR = True'], ms3, rd, 0.0, 0.0, BBL_ustar=0.01, BBL_loss=0.0)
  call run_with("epbl_src_ms4", [character(len=60) :: 'EPBL_BBL_USE_MSTAR = True', 'MSTAR_BBL = 2.4'], ms4, rd, &
                0.0, 0.0, BBL_ustar=0.005, BBL_loss=0.0)
  call check(error, sum(ms1%Kd1) > 0.0, .true., more="mstar ustar^3 drives bottom mixing")
  call check_real_array(error, ms2%Kd1, ms1%Kd1, thr=0.0, more="the mstar form does not use the drag loss")
  call check(error, ms3%BBLD1 > ms1%BBLD1, .true., &
      more="a larger bottom friction velocity gives a thicker bottom layer")
  call check(error, ms4%BBLD1 > ms1%BBLD1, .true., more="a larger MSTAR_BBL gives a thicker bottom layer")
end subroutine test_bbl_sources

!> Options of the bottom boundary layer solution each take their path and give a different but valid solution
!! when the drag loss supplies more energy than the mixing length and velocity scale allow to be used,
!! the diagnostic comparisons of the options leave the solution unchanged, and so does debugging output.
subroutine test_bbl_options(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(driver_result) :: base, r ! The default result and the result with an option
  real :: rd ! The difference between the driver and the column solver [m2 s-1]
  integer :: n
  character(len=60), parameter :: opts(10) = [character(len=60) :: &
    'DECAY_ADJUSTED_BBL_TKE = True', 'USE_BBLD_ITERATION = False', 'EPBL_BBL_VEL_SCALE_SCHEME = REICHL_H18', &
    'EPBL_BBL_VEL_SCALE_FACTOR = 0.5', 'EKMAN_SCALE_COEF_BBL = 2.0', 'TKE_DECAY_BBL = 1.0', &
    'MIX_LEN_EXPONENT_BBL = 1.0', 'EPBL_MIN_BBL_MIX_LEN = 5.0', 'EPBL_BBLD_TOLERANCE = 0.1', &
    'EPBL_BBL_USE_MSTAR = True'] ! Options of the bottom boundary layer
  logical, parameter :: smaller(10) = [.false., .false., .false., .true., .false., .false., .false., .false., &
                                       .false., .false.] ! True if the option should reduce the diffusivity

  call run_with("epbl_bo_base", ['EPBL_BBL_EFFIC = 0.2'], base, rd, 0.0, 0.0, BBL_ustar=0.005, BBL_loss=4.0e-5)
  do n=1,10
    call run_with("epbl_bo"//char(64+n), [character(len=60) :: 'EPBL_BBL_EFFIC = 0.2', opts(n)], r, rd, 0.0, 0.0, &
                  BBL_ustar=0.005, BBL_loss=4.0e-5)
    call check(error, kd_valid(r%Kd1) .and. (r%BBLD1 > 0.0), .true., more="valid result with "//trim(opts(n)))
    call check(error, maxval(abs(r%Kd1 - base%Kd1)) > 1.0e-6, .true., &
        more="the option changes the result: "//trim(opts(n)))
    if (smaller(n)) call check(error, sum(r%Kd1) < sum(base%Kd1), .true., &
        more="the option reduces mixing: "//trim(opts(n)))
  enddo
  call run_with("epbl_bo_direct", [character(len=60) :: 'EPBL_BBL_EFFIC = 0.2', 'DIRECT_EPBL_MIXING_CALC = True', &
                'EPBL_ORIGINAL_PE_CALC = False'], r, rd, 0.0, 0.0, BBL_ustar=0.005, BBL_loss=4.0e-5)
  call check(error, kd_valid(r%Kd1) .and. (r%BBLD1 > 0.0), .true., more="valid result with the direct calculation")
  call check_real(error, r%BBLD1, base%BBLD1, thr=3.0, more="direct calculation, bottom boundary layer depth")

  call run_with("epbl_bo_debug", [character(len=60) :: 'EPBL_BBL_EFFIC = 0.2', 'DEBUG = True'], r, rd, 0.0, 0.0, &
                BBL_ustar=0.005, BBL_loss=4.0e-5)
  call check_real_array(error, r%Kd1, base%Kd1, thr=0.0, more="debugging output does not change the result")
  do n=1,5
    call run_with("epbl_bo_diff"//char(48+n), [character(len=60) :: 'EPBL_BBL_EFFIC = 0.2', &
                  'EPBL_OPTIONS_DIFF = '//char(48+n)], r, rd, 0.012, 0.5, BBL_ustar=0.005, BBL_loss=4.0e-5)
    call run_with("epbl_bo_diffb"//char(48+n), [character(len=60) :: 'EPBL_BBL_EFFIC = 0.2'], base, rd, 0.012, 0.5, &
                  BBL_ustar=0.005, BBL_loss=4.0e-5)
    call check_real_array(error, r%Kd1, base%Kd1, thr=0.0, more="EPBL_OPTIONS_DIFF is a diagnostic only, option " &
                          //char(48+n))
  enddo
end subroutine test_bbl_options

!> Initialize ePBL with the lines of parameters and return its control structure, with no equation of state.
subroutine init_only(fx, name, lines, CS)
  type(test_fixture_type), target, intent(inout) :: fx !< The model setup, which is initialized
  character(len=*),        intent(in)  :: name     !< A unique name for the test
  character(len=*),        intent(in)  :: lines(:) !< Lines of parameters for the test
  type(energetic_PBL_CS),  intent(inout) :: CS     !< The ePBL control structure

  call test_fixture_init(fx, name, [character(len=80) :: 'F_0 = 1.0e-4', lines])
  call energetic_PBL_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS)
end subroutine init_only

!> Every parameter has its documented default, in MKS units.
subroutine test_init_defaults(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(energetic_PBL_CS) :: CS ! The ePBL control structure

  call init_only(fx, "epbl_init_defaults", [character(len=80) :: 'NK = 5'], CS)
  call check(error, CS%initialized, .true., more="the module is initialized")
  call check(error, associated(CS%diag), .true., more="the diagnostic handle is stored")
  call check_rel(error, CS%omega * fx%US%s_to_T, 7.2921e-5, "default OMEGA [s-1]")
  call check_real(error, CS%omega_frac, 0.0, more="default ML_OMEGA_FRAC", thr=0.0)
  call check_real(error, CS%Ekman_scale_coef, 1.0, more="default EKMAN_SCALE_COEF", thr=0.0)
  call check_real(error, CS%vonKar, 0.41, more="default VON_KARMAN_CONST", thr=0.0)
  call check(error, CS%answer_date, 99991231, more="default EPBL_ANSWER_DATE")
  call check(error, CS%orig_PE_calc, .true., more="default EPBL_ORIGINAL_PE_CALC")
  call check_real(error, CS%MKE_to_TKE_effic, 0.0, more="default MKE_TO_TKE_EFFIC", thr=0.0)
  call check_real(error, CS%TKE_decay, 2.5, more="default TKE_DECAY", thr=0.0)
  call check(error, CS%direct_calc, .false., more="default DIRECT_EPBL_MIXING_CALC")
  call check(error, CS%mstar_scheme, Use_Fixed_mstar, more="default EPBL_MSTAR_SCHEME is CONSTANT")
  call check_real(error, CS%fixed_mstar, 1.2, more="default MSTAR", thr=0.0)
  call check_real(error, CS%mstar_cap, -1.0, more="default MSTAR_CAP", thr=0.0)
  call check_real(error, CS%mstar_coef, 0.3, more="default MSTAR2_COEF1", thr=0.0)
  call check_real(error, CS%C_Ek, 0.085, more="default MSTAR2_COEF2", thr=0.0)
  call check_real(error, CS%RH18_mstar_cN1, 0.275, more="default RH18_MSTAR_CN1", thr=0.0)
  call check_real(error, CS%RH18_mstar_cN2, 8.0, more="default RH18_MSTAR_CN2", thr=0.0)
  call check_real(error, CS%RH18_mstar_cN3, -5.0, more="default RH18_MSTAR_CN3", thr=0.0)
  call check_real(error, CS%RH18_mstar_cS1, 0.2, more="default RH18_MSTAR_CS1", thr=0.0)
  call check_real(error, CS%RH18_mstar_cS2, 0.4, more="default RH18_MSTAR_CS2", thr=0.0)
  call check(error, CS%ePBL_BBL_use_mstar, .false., more="default EPBL_BBL_USE_MSTAR")
  call check_real(error, CS%nstar, 0.2, more="default NSTAR", thr=0.0)
  call check_real(error, CS%mstar_convect_coef, 0.0, more="default MSTAR_CONV_ADJ", thr=0.0)
  call check(error, CS%Use_MLD_iteration, .true., more="default USE_MLD_ITERATION")
  call check_real(error, CS%transLay_scale, 0.1, more="default EPBL_TRANSITION_SCALE", thr=0.0)
  call check(error, CS%MLD_iteration_guess, .false., more="default MLD_ITERATION_GUESS")
  call check_rel(error, CS%MLD_tol * fx%US%Z_to_m, 1.0, "default EPBL_MLD_TOLERANCE [m]")
  call check(error, CS%MLD_bisection, .false., more="default EPBL_MLD_BISECTION")
  call check(error, CS%MLD_iter_bug, .false., more="default EPBL_MLD_ITER_BUG")
  call check(error, CS%max_MLD_its, 20, more="default EPBL_MLD_MAX_ITS")
  call check_real(error, CS%min_mix_len, 0.0, more="default EPBL_MIN_MIX_LEN", thr=0.0)
  call check_real(error, CS%MixLenExponent, 2.0, more="default MIX_LEN_EXPONENT", thr=0.0)
  call check(error, CS%wT_scheme, wT_from_cRoot_TKE, more="default EPBL_VEL_SCALE_SCHEME is CUBE_ROOT_TKE")
  call check_real(error, CS%wstar_ustar_coef, 1.0, more="default WSTAR_USTAR_COEF", thr=0.0)
  call check_real(error, CS%vstar_scale_fac, 1.0, more="default EPBL_VEL_SCALE_FACTOR", thr=0.0)
  call check_real(error, CS%vstar_surf_fac, 1.2, more="default VSTAR_SURF_FAC", thr=0.0)
  call check_real(error, CS%ePBL_BBL_effic, 0.0, more="default EPBL_BBL_EFFIC", thr=0.0)
  call check_real(error, CS%ePBL_tidal_effic, 0.0, more="default EPBL_BBL_TIDAL_EFFIC", thr=0.0)
  ! The bottom boundary layer parameters default to those of the surface layer
  call check(error, CS%Use_BBLD_iteration, .true., more="default USE_BBLD_ITERATION")
  call check_real(error, CS%TKE_decay_BBL, 2.5, more="default TKE_DECAY_BBL follows TKE_DECAY", thr=0.0)
  call check_real(error, CS%MixLenExponent_BBL, 2.0, more="default MIX_LEN_EXPONENT_BBL", thr=0.0)
  call check_real(error, CS%min_BBL_mix_len, CS%min_mix_len, more="default EPBL_MIN_BBL_MIX_LEN", thr=0.0)
  call check_real(error, CS%BBLD_tol, CS%MLD_tol, more="default EPBL_BBLD_TOLERANCE follows EPBL_MLD_TOLERANCE", &
      thr=0.0)
  call check(error, CS%max_BBLD_its, CS%max_MLD_its, more="default EPBL_BBLD_MAX_ITS follows EPBL_MLD_MAX_ITS")
  call check(error, CS%wT_scheme_BBL, CS%wT_scheme, more="default EPBL_BBL_VEL_SCALE_SCHEME follows the surface one")
  call check_real(error, CS%vstar_scale_fac_BBL, CS%vstar_scale_fac, more="default EPBL_BBL_VEL_SCALE_FACTOR", thr=0.0)
  call check_real(error, CS%vstar_surf_fac_BBL, CS%vstar_surf_fac, more="default VSTAR_BBL_SURF_FAC", thr=0.0)
  call check_real(error, CS%Ekman_scale_coef_BBL, CS%Ekman_scale_coef, more="default EKMAN_SCALE_COEF_BBL", thr=0.0)
  call check(error, CS%BBL_effic_bug, .false., more="default EPBL_BBL_EFFIC_BUG")
  call check(error, CS%decay_adjusted_BBL_TKE, .false., more="default DECAY_ADJUSTED_BBL_TKE")
  call check(error, CS%use_LT, .false., more="default no Langmuir turbulence")
  call check(error, CS%eqdisc .or. CS%eqdisc_v0 .or. CS%eqdisc_v0h, .false., more="default no equation discovery")
  call check(error, CS%options_diff, 0, more="default EPBL_OPTIONS_DIFF")
  call check(error, CS%debug, .false., more="default DEBUG")
  call check(error, CS%TKE_diagnostics, .false., more="no TKE diagnostics without diagnostic requests")
  ! The minimum friction velocity is a tiny fraction of the thickness of a layer times the rotation rate.
  call check_real(error, CS%ustar_min, 2.0e-4 * CS%omega * (fx%GV%Angstrom_Z + fx%GV%dZ_subroundoff), &
                  more="minimum friction velocity", thr=1.0e-12, rel=.true.)
  call check(error, allocated(CS%ML_depth) .and. allocated(CS%BBL_depth), .true., more="depth arrays are allocated")
  call energetic_PBL_end(CS)
  call test_fixture_end(fx)
end subroutine test_init_defaults

!> Parameters of the surface boundary layer are read and rescaled to the internal units.
subroutine test_init_surface(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(energetic_PBL_CS) :: CS ! The ePBL control structure

  call init_only(fx, "epbl_init_surface", [character(len=80) :: &
      'DEBUG = True', 'OMEGA = 7.0e-5', 'ML_OMEGA_FRAC = 0.3', 'EKMAN_SCALE_COEF = 0.8', 'VON_KARMAN_CONST = 0.4', &
      'EPBL_ANSWER_DATE = 20200101', 'EPBL_ORIGINAL_PE_CALC = False', 'MKE_TO_TKE_EFFIC = 0.05', 'TKE_DECAY = 2.0', &
      'EPBL_MSTAR_SCHEME = OM4', 'MSTAR_CAP = 1.3', 'MSTAR2_COEF1 = 0.25', 'MSTAR2_COEF2 = 0.09', &
      'NSTAR = 0.3', 'MSTAR_CONV_ADJ = 0.4', 'EPBL_TRANSITION_SCALE = 0.15', 'MLD_ITERATION_GUESS = True', &
      'EPBL_MLD_TOLERANCE = 0.5', 'EPBL_MLD_BISECTION = True', 'EPBL_MLD_ITER_BUG = True', 'EPBL_MLD_MAX_ITS = 12', &
      'EPBL_MIN_MIX_LEN = 0.2', 'MIX_LEN_EXPONENT = 1.5', 'EPBL_VEL_SCALE_SCHEME = REICHL_H18', &
      'WSTAR_USTAR_COEF = 0.9', 'EPBL_VEL_SCALE_FACTOR = 1.1', 'VSTAR_SURF_FAC = 1.1', 'EPBL_OPTIONS_DIFF = 2'], CS)
  call check(error, CS%debug, .true., more="DEBUG")
  call check_rel(error, CS%omega * fx%US%s_to_T, 7.0e-5, "OMEGA [s-1]")
  call check_real(error, CS%omega_frac, 0.3, more="ML_OMEGA_FRAC")
  call check_real(error, CS%Ekman_scale_coef, 0.8, more="EKMAN_SCALE_COEF")
  call check_real(error, CS%vonKar, 0.4, more="VON_KARMAN_CONST")
  call check(error, CS%answer_date, 20200101, more="EPBL_ANSWER_DATE")
  call check(error, CS%orig_PE_calc, .false., more="EPBL_ORIGINAL_PE_CALC")
  call check_rel(error, CS%MKE_to_TKE_effic * fx%US%Z_to_L**2, 0.05, "MKE_TO_TKE_EFFIC")
  call check_real(error, CS%TKE_decay, 2.0, more="TKE_DECAY")
  call check(error, CS%mstar_scheme, mstar_from_Ekman, more="EPBL_MSTAR_SCHEME = OM4")
  call check_real(error, CS%mstar_cap, 1.3, more="MSTAR_CAP")
  call check_real(error, CS%mstar_coef, 0.25, more="MSTAR2_COEF1")
  call check_real(error, CS%C_Ek, 0.09, more="MSTAR2_COEF2")
  call check_real(error, CS%nstar, 0.3, more="NSTAR")
  call check_real(error, CS%mstar_convect_coef, 0.4, more="MSTAR_CONV_ADJ")
  call check_real(error, CS%transLay_scale, 0.15, more="EPBL_TRANSITION_SCALE")
  call check(error, CS%MLD_iteration_guess, .true., more="MLD_ITERATION_GUESS")
  call check_rel(error, CS%MLD_tol * fx%US%Z_to_m, 0.5, "EPBL_MLD_TOLERANCE [m]")
  call check(error, CS%MLD_bisection, .true., more="EPBL_MLD_BISECTION")
  call check(error, CS%MLD_iter_bug, .true., more="EPBL_MLD_ITER_BUG")
  call check(error, CS%max_MLD_its, 12, more="EPBL_MLD_MAX_ITS")
  call check_rel(error, CS%min_mix_len * fx%US%Z_to_m, 0.2, "EPBL_MIN_MIX_LEN [m]")
  call check_real(error, CS%MixLenExponent, 1.5, more="MIX_LEN_EXPONENT")
  call check(error, CS%wT_scheme, wT_from_RH18, more="EPBL_VEL_SCALE_SCHEME = REICHL_H18")
  call check_real(error, CS%wstar_ustar_coef, 0.9, more="WSTAR_USTAR_COEF")
  call check_real(error, CS%vstar_scale_fac, 1.1, more="EPBL_VEL_SCALE_FACTOR")
  call check_real(error, CS%vstar_surf_fac, 1.1, more="VSTAR_SURF_FAC")
  call check(error, CS%options_diff, 2, more="EPBL_OPTIONS_DIFF")
  call energetic_PBL_end(CS)
  call test_fixture_end(fx)

  call init_only(fx, "epbl_init_rh18", [character(len=80) :: 'EPBL_MSTAR_SCHEME = REICHL_H18', &
      'RH18_MSTAR_CN1 = 0.3', 'RH18_MSTAR_CN2 = 7.0', 'RH18_MSTAR_CN3 = -4.0', 'RH18_MSTAR_CS1 = 0.25', &
      'RH18_MSTAR_CS2 = 0.5', 'USE_MLD_ITERATION = False'], CS)
  call check(error, CS%mstar_scheme, mstar_from_RH18, more="EPBL_MSTAR_SCHEME = REICHL_H18")
  call check_real(error, CS%RH18_mstar_cN1, 0.3, more="RH18_MSTAR_CN1")
  call check_real(error, CS%RH18_mstar_cN2, 7.0, more="RH18_MSTAR_CN2")
  call check_real(error, CS%RH18_mstar_cN3, -4.0, more="RH18_MSTAR_CN3")
  call check_real(error, CS%RH18_mstar_cS1, 0.25, more="RH18_MSTAR_CS1")
  call check_real(error, CS%RH18_mstar_cS2, 0.5, more="RH18_MSTAR_CS2")
  call check(error, CS%Use_MLD_iteration, .false., more="USE_MLD_ITERATION")
  call check(error, CS%max_MLD_its, 1, more="without the MLD iteration there is one iteration")
  call energetic_PBL_end(CS)
  call test_fixture_end(fx)
end subroutine test_init_surface

!> Parameters of the bottom boundary layer are read, and take the values of the surface layer parameters as
!! defaults where they are documented to.
subroutine test_init_bbl(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(energetic_PBL_CS) :: CS ! The ePBL control structure

  call init_only(fx, "epbl_init_bbl", [character(len=80) :: &
      'EPBL_BBL_EFFIC = 0.1', 'EPBL_BBL_TIDAL_EFFIC = 0.05', 'USE_BBLD_ITERATION = False', 'TKE_DECAY_BBL = 1.5', &
      'MIX_LEN_EXPONENT_BBL = 1.0', 'EPBL_MIN_BBL_MIX_LEN = 0.3', 'EPBL_BBLD_TOLERANCE = 0.25', &
      'EPBL_BBLD_MAX_ITS = 9', 'EPBL_BBL_VEL_SCALE_SCHEME = REICHL_H18', 'EPBL_BBL_VEL_SCALE_FACTOR = 0.9', &
      'VSTAR_BBL_SURF_FAC = 1.3', 'EKMAN_SCALE_COEF_BBL = 0.7', 'EPBL_BBL_EFFIC_BUG = True', &
      'DECAY_ADJUSTED_BBL_TKE = True', 'EPBL_BBL_USE_MSTAR = True', 'EPBL_BBL_MSTAR_SCHEME = REICHL_H18', &
      'EPBL_MSTAR_SCHEME = OM4', 'USE_MLD_ITERATION = True', 'EPBL_MLD_MAX_ITS = 17'], CS)
  call check_rel(error, CS%ePBL_BBL_effic * fx%US%Z_to_L**2, 0.1, "EPBL_BBL_EFFIC")
  call check_rel(error, CS%ePBL_tidal_effic * fx%US%Z_to_L**2, 0.05, "EPBL_BBL_TIDAL_EFFIC")
  call check(error, CS%Use_BBLD_iteration, .false., more="USE_BBLD_ITERATION")
  call check_real(error, CS%TKE_decay_BBL, 1.5, more="TKE_DECAY_BBL")
  call check_real(error, CS%MixLenExponent_BBL, 1.0, more="MIX_LEN_EXPONENT_BBL")
  call check_rel(error, CS%min_BBL_mix_len * fx%US%Z_to_m, 0.3, "EPBL_MIN_BBL_MIX_LEN [m]")
  call check_rel(error, CS%BBLD_tol * fx%US%Z_to_m, 0.25, "EPBL_BBLD_TOLERANCE [m]")
  call check(error, CS%max_BBLD_its, 9, more="EPBL_BBLD_MAX_ITS")
  call check(error, CS%wT_scheme_BBL, wT_from_RH18, more="EPBL_BBL_VEL_SCALE_SCHEME = REICHL_H18")
  call check(error, CS%wT_scheme, wT_from_cRoot_TKE, more="the surface velocity scheme is not changed")
  call check_real(error, CS%vstar_scale_fac_BBL, 0.9, more="EPBL_BBL_VEL_SCALE_FACTOR")
  call check_real(error, CS%vstar_surf_fac_BBL, 1.3, more="VSTAR_BBL_SURF_FAC")
  call check_real(error, CS%Ekman_scale_coef_BBL, 0.7, more="EKMAN_SCALE_COEF_BBL")
  call check(error, CS%BBL_effic_bug, .true., more="EPBL_BBL_EFFIC_BUG")
  call check(error, CS%decay_adjusted_BBL_TKE, .true., more="DECAY_ADJUSTED_BBL_TKE")
  call check(error, CS%ePBL_BBL_use_mstar, .true., more="EPBL_BBL_USE_MSTAR")
  call check(error, CS%BBL_mstar_scheme, mstar_from_RH18, more="EPBL_BBL_MSTAR_SCHEME = REICHL_H18")
  call check(error, CS%mstar_scheme, mstar_from_Ekman, more="the surface mstar scheme is not changed")
  call energetic_PBL_end(CS)
  call test_fixture_end(fx)

  ! The bottom mstar scheme follows the surface one by default, and a constant one has its own value of mstar.
  call init_only(fx, "epbl_init_bbl2", [character(len=80) :: 'EPBL_BBL_USE_MSTAR = True', &
      'EPBL_MSTAR_SCHEME = OM4', 'MSTAR_BBL = 0.9'], CS)
  call check(error, CS%BBL_mstar_scheme, mstar_from_Ekman, more="the BBL mstar scheme follows the surface scheme")
  call energetic_PBL_end(CS)
  call test_fixture_end(fx)
  call init_only(fx, "epbl_init_bbl3", [character(len=80) :: 'EPBL_BBL_USE_MSTAR = True', &
      'EPBL_BBL_MSTAR_SCHEME = CONSTANT', 'MSTAR_BBL = 0.9'], CS)
  call check(error, CS%BBL_mstar_scheme, Use_Fixed_mstar, more="EPBL_BBL_MSTAR_SCHEME = CONSTANT")
  call check_real(error, CS%BBL_fixed_mstar, 0.9, more="MSTAR_BBL")
  call energetic_PBL_end(CS)
  call test_fixture_end(fx)
end subroutine test_init_bbl

!> Parameters for Langmuir turbulence are read only if it is enabled, in either of the two ways to enable it.
subroutine test_init_langmuir(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(energetic_PBL_CS) :: CS ! The ePBL control structure

  call init_only(fx, "epbl_init_lt1", [character(len=80) :: 'EPBL_LT = True', &
      'EPBL_LANGMUIR_SCHEME = ADDITIVE', 'LT_ENHANCE_COEF = 0.5', 'LT_ENHANCE_EXP = -1.2', 'LT_MOD_LAC1 = -0.8', &
      'LT_MOD_LAC2 = 0.1', 'LT_MOD_LAC3 = 0.2', 'LT_MOD_LAC4 = 0.9', 'LT_MOD_LAC5 = 0.8'], CS)
  call check(error, CS%use_LT, .true., more="EPBL_LT")
  call check(error, CS%LT_enhance_form, Langmuir_add, more="EPBL_LANGMUIR_SCHEME = ADDITIVE")
  call check_real(error, CS%LT_enhance_coef, 0.5, more="LT_ENHANCE_COEF")
  call check_real(error, CS%LT_enhance_exp, -1.2, more="LT_ENHANCE_EXP")
  call check_real(error, CS%LaC_MLD_Ek, -0.8, more="LT_MOD_LAC1")
  call check_real(error, CS%LaC_MLD_Ob_stab, 0.1, more="LT_MOD_LAC2")
  call check_real(error, CS%LaC_MLD_Ob_un, 0.2, more="LT_MOD_LAC3")
  call check_real(error, CS%LaC_Ek_Ob_stab, 0.9, more="LT_MOD_LAC4")
  call check_real(error, CS%LaC_Ek_Ob_un, 0.8, more="LT_MOD_LAC5")
  call energetic_PBL_end(CS)
  call test_fixture_end(fx)

  call init_only(fx, "epbl_init_lt2", [character(len=80) :: 'USE_LA_LI2016 = True', &
      'EPBL_LANGMUIR_SCHEME = RESCALE'], CS)
  call check(error, CS%use_LT, .true., more="USE_LA_LI2016 turns on Langmuir turbulence")
  call check(error, CS%LT_enhance_form, Langmuir_rescale, more="EPBL_LANGMUIR_SCHEME = RESCALE")
  call check_real(error, CS%LT_enhance_coef, 0.447, more="default LT_ENHANCE_COEF")
  call check_real(error, CS%LT_enhance_exp, -1.33, more="default LT_ENHANCE_EXP")
  call check_real(error, CS%LaC_MLD_Ek, -0.87, more="default LT_MOD_LAC1")
  call check_real(error, CS%LaC_Ek_Ob_stab, 0.95, more="default LT_MOD_LAC4")
  call energetic_PBL_end(CS)
  call test_fixture_end(fx)

  call init_only(fx, "epbl_init_lt3", [character(len=80) :: 'EPBL_LT = True'], CS)
  call check(error, CS%LT_enhance_form, No_Langmuir, more="the default Langmuir scheme is NONE")
  call energetic_PBL_end(CS)
  call test_fixture_end(fx)
end subroutine test_init_langmuir

!> The archaic integer parameters select the same options as the strings that replace them.
subroutine test_init_legacy(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(energetic_PBL_CS) :: CS ! The ePBL control structure
  integer :: n
  integer, parameter :: schemes(3) = [Use_Fixed_mstar, mstar_from_Ekman, mstar_from_RH18] ! The schemes that
                                       ! MSTAR_MODE = 0, 2, 3 select
  integer, parameter :: lt_forms(3) = [No_Langmuir, Langmuir_rescale, Langmuir_add] ! The forms that LT_ENHANCE = 0,
                                       ! 2, 3 select
  integer, parameter :: legacy(3) = [0, 2, 3] ! The archaic values of MSTAR_MODE and LT_ENHANCE
  character(len=80) :: line ! A line of the parameter file

  do n=1,3
    write(line, '("MSTAR_MODE = ",i1)') legacy(n)
    call init_only(fx, "epbl_init_mstar_mode"//char(48+n), [character(len=80) :: line], CS)
    call check(error, CS%mstar_scheme, schemes(n), more="archaic "//trim(line))
    call energetic_PBL_end(CS)
    call test_fixture_end(fx)
    write(line, '("LT_ENHANCE = ",i1)') legacy(n)
    call init_only(fx, "epbl_init_lt_mode"//char(48+n), [character(len=80) :: 'EPBL_LT = True', line], CS)
    call check(error, CS%LT_enhance_form, lt_forms(n), more="archaic "//trim(line))
    call energetic_PBL_end(CS)
    call test_fixture_end(fx)
  enddo
  call init_only(fx, "epbl_init_vel_mode0", [character(len=80) :: 'EPBL_VEL_SCALE_MODE = 0'], CS)
  call check(error, CS%wT_scheme, wT_from_cRoot_TKE, more="archaic EPBL_VEL_SCALE_MODE = 0")
  call energetic_PBL_end(CS)
  call test_fixture_end(fx)
  call init_only(fx, "epbl_init_vel_mode1", [character(len=80) :: 'EPBL_VEL_SCALE_MODE = 1'], CS)
  call check(error, CS%wT_scheme, wT_from_RH18, more="archaic EPBL_VEL_SCALE_MODE = 1")
  call energetic_PBL_end(CS)
  call test_fixture_end(fx)
  call init_only(fx, "epbl_init_use_omega", [character(len=80) :: 'ML_USE_OMEGA = True'], CS)
  call check_real(error, CS%omega_frac, 1.0, more="archaic ML_USE_OMEGA sets ML_OMEGA_FRAC = 1")
  call energetic_PBL_end(CS)
  call test_fixture_end(fx)
end subroutine test_init_legacy

!> The parameters of the equation discovery options are read, with their units rescaled.
subroutine test_init_eqdisc(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(energetic_PBL_CS) :: CS ! The ePBL control structure
  real :: ML_c(18) ! The default coefficients of the machine learned diffusivity [nondim]

  ML_c(:) = [1.7908, 0.6904, 0.0712, 0.4380, 2.6821, 1.5845, 0.1550, 1.1120, 0.8616, 0.0984, &
             45.0, 2.8570, 3.290, 0.0785, 0.650, 0.0944, 6.0277, 15.7292]
  call init_only(fx, "epbl_init_eqd0", [character(len=80) :: 'EPBL_EQD_DIFFUSIVITY_SHAPE = True', &
                                        'EPBL_EQD_DIFFUSIVITY_VELOCITY = True'], CS)
  call check(error, CS%eqdisc .and. CS%eqdisc_v0 .and. (.not.CS%eqdisc_v0h), .true., &
      more="the equation discovery flags")
  call check_rel(error, CS%f_lower * fx%US%s_to_T, 2.5384e-7, "default coriolis lower cap [s-1]")
  call check_rel(error, CS%v0_lower_cap * (fx%US%Z_to_m * fx%US%s_to_T), 1.0e-4, "default v0 lower cap [m s-1]")
  call check_rel(error, CS%v0_upper_cap * (fx%US%Z_to_m * fx%US%s_to_T), 0.1, "default v0 upper cap [m s-1]")
  call check_rel(error, CS%bflux_lower_cap * fx%US%L_to_m**2 * fx%US%s_to_T**3, -7.0e-7, "default bflux lower cap")
  call check_rel(error, CS%bflux_upper_cap * fx%US%L_to_m**2 * fx%US%s_to_T**3, 7.0e-7, "default bflux upper cap")
  call check_real(error, CS%sigma_max_lower_cap, 0.1, more="default sigma_max lower cap", thr=0.0)
  call check_real(error, CS%sigma_max_upper_cap, 0.7, more="default sigma_max upper cap", thr=0.0)
  call check_real(error, CS%Eh_upper_cap, 2.0, more="default Eh upper cap", thr=0.0)
  call check_real(error, CS%Lh_cap, 8.0, more="default Lh cap", thr=0.0)
  call check_real(error, CS%shape_function_epsilon, 0.01, more="default shape function epsilon", thr=0.0)
  call check_real_array(error, CS%ML_c, ML_c, more="default machine learned coefficients", thr=0.0)
  call energetic_PBL_end(CS)
  call test_fixture_end(fx)

  call init_only(fx, "epbl_init_eqd1", [character(len=80) :: 'EPBL_EQD_DIFFUSIVITY_VELOCITY_H = True', &
      'EPBL_EQD_DIFFUSIVITY_CORIOLIS_LOWER_CAP = 1.0e-6', 'EPBL_EQD_DIFFUSIVITY_V0_LOWER_CAP = 0.001', &
      'EPBL_EQD_DIFFUSIVITY_V0_UPPER_CAP = 0.05', 'EPBL_EQD_DIFFUSIVITY_BFLUX_UPPER_CAP = 1.0e-6', &
      'EPBL_EQD_DIFFUSIVITY_SIGMA_MAX_LOWER_CAP = 0.2', 'EPBL_EQD_DIFFUSIVITY_SIGMA_MAX_UPPER_CAP = 0.6', &
      'EPBL_EQD_DIFFUSIVITY_EH_UPPER_CAP = 1.5', 'EPBL_EQD_DIFFUSIVITY_LH_CAP = 6.0', &
      'EPBL_EQD_DIFFUSIVITY_SHAPE_FUNCTION_EPSILON = 0.02'], CS)
  call check(error, CS%eqdisc_v0h .and. (.not.CS%eqdisc) .and. (.not.CS%eqdisc_v0), .true., more="the h-dependent flag")
  call check_rel(error, CS%f_lower * fx%US%s_to_T, 1.0e-6, "coriolis lower cap [s-1]")
  call check_rel(error, CS%v0_lower_cap * (fx%US%Z_to_m * fx%US%s_to_T), 1.0e-3, "v0 lower cap [m s-1]")
  call check_rel(error, CS%v0_upper_cap * (fx%US%Z_to_m * fx%US%s_to_T), 0.05, "v0 upper cap [m s-1]")
  call check_rel(error, CS%bflux_upper_cap * fx%US%L_to_m**2 * fx%US%s_to_T**3, 1.0e-6, "bflux upper cap")
  call check_real(error, CS%sigma_max_lower_cap, 0.2, more="sigma_max lower cap")
  call check_real(error, CS%sigma_max_upper_cap, 0.6, more="sigma_max upper cap")
  call check_real(error, CS%Eh_upper_cap, 1.5, more="Eh upper cap")
  call check_real(error, CS%Lh_cap, 6.0, more="Lh cap")
  call check_real(error, CS%shape_function_epsilon, 0.02, more="shape function epsilon")
  call energetic_PBL_end(CS)
  call test_fixture_end(fx)
end subroutine test_init_eqdisc

!> The vertical shape of the equation discovery diffusivity is zero at the surface, quadratic down to the depth of
!! its maximum, cubic from there to the boundary layer depth, where it falls to a small constant that it keeps below.
!! With the range for the depth of the maximum collapsed to sigma = 0.5, the shape follows from hand arithmetic.
subroutine test_eqdisc_shape(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(energetic_PBL_CS) :: CS ! The ePBL control structure
  real :: shape_f(nz+1) ! The shape function at the interfaces [nondim]
  real :: dz(nz) ! The layer thicknesses [Z ~> m]
  real :: expect(nz+1) ! The expected shape [nondim]
  integer :: K

  call init_only(fx, "epbl_eqd_shape", [character(len=80) :: 'EPBL_EQD_DIFFUSIVITY_SHAPE = True', &
      'EPBL_EQD_DIFFUSIVITY_SIGMA_MAX_LOWER_CAP = 0.5', 'EPBL_EQD_DIFFUSIVITY_SIGMA_MAX_UPPER_CAP = 0.5'], CS)
  dz(:) = dz_m * fx%US%m_to_Z
  ! With a boundary layer depth of 40 m, the maximum is at 20 m.  At 10 m, the quadratic -x^2 + 2x with x = 0.5 is
  ! 0.75, and at 20 m it is 1.  At 30 m, the cubic 1 - (1-e) (3 s^2 - 2 s^3) with s = 0.5 and e = 0.01 is
  ! 1 - 0.99 * 0.5 = 0.505, and at and below 40 m it is e.
  expect(:) = [0.0, 0.75, 1.0, 0.505, 0.01, 0.01]
  shape_f(:) = -1.0
  call kappa_eqdisc(shape_f, CS, fx%GV, dz, 1.0e-4 * fx%US%T_to_s, -1.0e-8 * (fx%US%m_to_Z**2 * fx%US%T_to_s**3), &
                    0.01 * (fx%US%m_to_Z * fx%US%T_to_s), 40.0 * fx%US%m_to_Z)
  call check_real_array(error, shape_f, expect, thr=1.0e-12, more="shape function with sigma_max = 0.5")
  call energetic_PBL_end(CS)
  call test_fixture_end(fx)

  ! With the default range of the maximum, the shape function is still bounded by its extremes and ends at e.
  call init_only(fx, "epbl_eqd_shape2", [character(len=80) :: 'EPBL_EQD_DIFFUSIVITY_SHAPE = True'], CS)
  call kappa_eqdisc(shape_f, CS, fx%GV, dz, 1.0e-4 * fx%US%T_to_s, 2.0e-8 * (fx%US%m_to_Z**2 * fx%US%T_to_s**3), &
                    0.01 * (fx%US%m_to_Z * fx%US%T_to_s), 30.0 * fx%US%m_to_Z)
  call check_real(error, shape_f(1), 0.0, more="shape is zero at the surface", thr=0.0)
  do K=2,nz+1
    call check(error, (shape_f(K) >= 0.01 - 1.0e-12) .and. (shape_f(K) <= 1.0 + 1.0e-12), .true., &
               more="shape is between its floor and 1")
  enddo
  call check_real(error, shape_f(nz), 0.01, more="shape is the floor below the boundary layer", thr=1.0e-12)
  call check_real(error, shape_f(nz+1), 0.01, more="shape is the floor at the bottom", thr=1.0e-12)
  call check(error, shape_f(2) > 0.5, .true., more="the shape is large just below the surface")
  call energetic_PBL_end(CS)
  call test_fixture_end(fx)
end subroutine test_eqdisc_shape

!> The velocity scale of the equation discovery diffusivity follows its closed forms in the neutral limit, where
!! the Coriolis parameter and the buoyancy flux cancel, and for surface cooling and heating, and is
!! bounded by its caps.
subroutine test_eqdisc_velocity(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(energetic_PBL_CS) :: CS ! The ePBL control structure
  real, parameter :: c(18) = [1.7908, 0.6904, 0.0712, 0.4380, 2.6821, 1.5845, 0.1550, 1.1120, 0.8616, 0.0984, &
                              45.0, 2.8570, 3.290, 0.0785, 0.650, 0.0944, 6.0277, 15.7292] ! The coefficients [nondim]
  real, parameter :: omega = 7.2921e-5 ! The default rotation rate [s-1]
  real, parameter :: ust = 0.01 ! The friction velocity [m s-1]
  real, parameter :: f = 1.0e-4 ! The Coriolis parameter [s-1]
  real :: v0 ! The velocity scale [Z T-1 ~> m s-1]
  real :: Bc, den, hB, hB23 ! The buoyancy flux [m2 s-3], and denominators and the product of depth and flux
  real :: v0_mks ! The velocity scale in MKS units [m s-1]

  call init_only(fx, "epbl_eqd_v0", [character(len=80) :: 'EPBL_EQD_DIFFUSIVITY_VELOCITY = True'], CS)
  v0 = -1.0
  ! With no buoyancy flux, v0/u* = c7 / (c8 + c9), for any Coriolis parameter.
  call get_eqdisc_v0(CS, f * fx%US%T_to_s, 0.0, ust * (fx%US%m_to_Z * fx%US%T_to_s), v0)
  call check_rel(error, v0 * (fx%US%Z_to_m * fx%US%s_to_T), c(7) * ust / (c(8) + c(9)), "neutral velocity scale")
  call get_eqdisc_v0(CS, 0.0, 0.0, ust * (fx%US%m_to_Z * fx%US%T_to_s), v0)
  call check_rel(error, v0 * (fx%US%Z_to_m * fx%US%s_to_T), c(7) * ust / (c(8) + c(9)), &
                 "neutral velocity scale with the Coriolis parameter capped")
  ! For cooling the velocity scale is c10 B sqrt(B/omega) / (B + c11 f u*^2 exp(-c12 f/omega) + c13 f u*^2) + c14 u*.
  Bc = 1.0e-7
  den = Bc + c(11) * f * ust**2 * exp(-c(12) * f / omega) + c(13) * f * ust**2
  v0_mks = c(10) * (Bc * sqrt(Bc / omega)) / den + c(14) * ust
  call get_eqdisc_v0(CS, f * fx%US%T_to_s, -Bc * (fx%US%m_to_Z**2 * fx%US%T_to_s**3), &
                     ust * (fx%US%m_to_Z * fx%US%T_to_s), v0)
  call check_rel(error, v0 * (fx%US%Z_to_m * fx%US%s_to_T), v0_mks, "velocity scale in surface cooling")
  ! For heating it is c7 u* (sqrt(B f) u* + c9 f u*^2) / (B + (c8 + c9) u* sqrt(B f) + (c8 c9 + c9^2) f u*^2).
  Bc = 2.0e-8
  den = Bc + (c(8) + c(9)) * ust * sqrt(Bc * f) + (c(8) * c(9) + c(9)**2) * f * ust**2
  v0_mks = c(7) * (ust * sqrt(Bc * f) + c(9) * f * ust**2) * ust / den
  call get_eqdisc_v0(CS, f * fx%US%T_to_s, Bc * (fx%US%m_to_Z**2 * fx%US%T_to_s**3), &
                     ust * (fx%US%m_to_Z * fx%US%T_to_s), v0)
  call check_rel(error, v0 * (fx%US%Z_to_m * fx%US%s_to_T), v0_mks, "velocity scale in surface heating")
  ! The lower cap of 1e-4 m s-1 applies to a very small friction velocity.
  call get_eqdisc_v0(CS, f * fx%US%T_to_s, 0.0, 1.0e-6 * (fx%US%m_to_Z * fx%US%T_to_s), v0)
  call check_rel(error, v0 * (fx%US%Z_to_m * fx%US%s_to_T), 1.0e-4, "lower cap on the velocity scale")
  call energetic_PBL_end(CS)
  call test_fixture_end(fx)

  ! A tighter upper cap applies to the neutral velocity scale of 7.85e-4 m s-1
  call init_only(fx, "epbl_eqd_v0b", [character(len=80) :: 'EPBL_EQD_DIFFUSIVITY_VELOCITY = True', &
                 'EPBL_EQD_DIFFUSIVITY_V0_UPPER_CAP = 0.0005'], CS)
  call get_eqdisc_v0(CS, f * fx%US%T_to_s, 0.0, ust * (fx%US%m_to_Z * fx%US%T_to_s), v0)
  call check_rel(error, v0 * (fx%US%Z_to_m * fx%US%s_to_T), 5.0e-4, "upper cap on the velocity scale")
  call energetic_PBL_end(CS)
  call test_fixture_end(fx)

  ! The variant that depends on the boundary layer depth h, with B h = |B| h:
  !   heating: v0 = c14 u*^4 / (c15 B h + c16 u* (B h)^(2/3) + u*^3);  cooling: v0 = B h / (c17 (B h)^(2/3) +
  !   c18 u*^2) + c14 u*.
  call init_only(fx, "epbl_eqd_v0h", [character(len=80) :: 'EPBL_EQD_DIFFUSIVITY_VELOCITY_H = True'], CS)
  call get_eqdisc_v0h(CS, 0.0, ust * (fx%US%m_to_Z * fx%US%T_to_s), 20.0 * fx%US%m_to_Z, v0)
  call check_rel(error, v0 * (fx%US%Z_to_m * fx%US%s_to_T), c(14) * ust, "neutral velocity scale with depth")
  Bc = 1.0e-8 ; hB = Bc * 20.0 ; hB23 = hB**(2.0/3.0)
  den = c(15) * hB + c(16) * ust * hB23 + ust**3
  call get_eqdisc_v0h(CS, Bc * (fx%US%m_to_Z**2 * fx%US%T_to_s**3), ust * (fx%US%m_to_Z * fx%US%T_to_s), &
                      20.0 * fx%US%m_to_Z, v0)
  call check_rel(error, v0 * (fx%US%Z_to_m * fx%US%s_to_T), c(14) * ust**4 / den, "heating velocity scale with depth")
  hB = Bc * 20.0 ; hB23 = hB**(2.0/3.0)
  den = c(17) * hB23 + c(18) * ust**2
  call get_eqdisc_v0h(CS, -Bc * (fx%US%m_to_Z**2 * fx%US%T_to_s**3), ust * (fx%US%m_to_Z * fx%US%T_to_s), &
                      20.0 * fx%US%m_to_Z, v0)
  call check_rel(error, v0 * (fx%US%Z_to_m * fx%US%s_to_T), hB / den + c(14) * ust, "cooling velocity scale with depth")
  call get_eqdisc_v0h(CS, 0.0, 1.0e-6 * (fx%US%m_to_Z * fx%US%T_to_s), 20.0 * fx%US%m_to_Z, v0)
  call check_rel(error, v0 * (fx%US%Z_to_m * fx%US%s_to_T), 1.0e-4, "lower cap on the velocity scale with depth")
  call energetic_PBL_end(CS)
  call test_fixture_end(fx)
end subroutine test_eqdisc_velocity

!> The equation discovery options in the 3-d driver give the same result as the column solver, valid
!! diffusivities that vanish at the surface and bottom, and a result that differs from the default.
subroutine test_eqdisc_driver(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(driver_result) :: base, r ! The default result and the result with the options
  real :: rd ! The difference between the driver and the column solver [m2 s-1]
  integer :: n
  character(len=80), parameter :: opts(5) = [character(len=80) :: &
    'EPBL_EQD_DIFFUSIVITY_SHAPE = True', 'EPBL_EQD_DIFFUSIVITY_VELOCITY = True', &
    'EPBL_EQD_DIFFUSIVITY_VELOCITY_H = True', &
        'EPBL_EQD_DIFFUSIVITY_SHAPE = True|EPBL_EQD_DIFFUSIVITY_VELOCITY = True', &
    'EPBL_EQD_DIFFUSIVITY_SHAPE = True|EPBL_EQD_DIFFUSIVITY_VELOCITY_H = True'] ! Combinations of the options
  integer :: bar ! The position of a separator in an option string

  call run_with("epbl_eqd_base", [character(len=60) :: 'NK = 5'], base, rd, 0.012, 0.5, bflux=-2.0e-8)
  do n=1,5
    bar = index(opts(n), '|')
    if (bar > 0) then
      call run_with("epbl_eqd_drv"//char(48+n), [character(len=80) :: opts(n)(1:bar-1), opts(n)(bar+1:)], r, rd, &
                    0.012, 0.5, bflux=-2.0e-8)
    else
      call run_with("epbl_eqd_drv"//char(48+n), [character(len=80) :: opts(n)], r, rd, 0.012, 0.5, bflux=-2.0e-8)
    endif
    call check_real(error, rd, 0.0, more="equation discovery, driver vs column solver: "//trim(opts(n)), thr=1.0e-12)
    call check(error, kd_valid(r%Kd1), .true., more="valid diffusivities: "//trim(opts(n)))
    call check_real(error, r%Kd1(1), 0.0, thr=0.0, more="no diffusivity at the surface: "//trim(opts(n)))
    if (n == 1) call check_real_array(error, r%Kd1, spread(0.0, 1, nz+1), thr=0.0, &
                                      more="the shape function with no velocity scale does not mix")
    if ((n == 2) .or. (n == 3)) call check_real_array(error, r%Kd1, base%Kd1, thr=0.0, &
                                      more="a velocity scale alone is not used: "//trim(opts(n)))
  enddo
end subroutine test_eqdisc_driver

!> A statically unstable column (warm water below cold) is mixed by convection even without any wind, and by
!! the whole depth of the column here.  Wind and bottom drag add to this mixing, the two forms of the potential
!! energy calculation agree, and a neutral column is mixed throughout by bottom drag that is strong enough.
subroutine test_unstable(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(driver_result) :: calm, windy, windy2, bbl, neutral ! The results
  real :: rd ! The difference between the driver and the column solver [m2 s-1]
  integer :: K

  call run_with("epbl_unst1", [character(len=60) :: 'NK = 5'], calm, rd, 0.0, 0.0, dTdk=-0.05)
  call check_real(error, rd, 0.0, more="unstable column, driver vs column solver", thr=1.0e-12)
  call check_real(error, calm%Kd1(1), 0.0, more="no diffusivity at the surface", thr=0.0)
  call check_real(error, calm%Kd1(nz+1), 0.0, more="no diffusivity at the bottom", thr=0.0)
  call check_rel(error, calm%MLD1, nz * dz_m, "convection mixes the whole column")
  do K=2,nz
    call check(error, calm%Kd1(K) > 0.0, .true., more="convection mixes every interior interface")
  enddo
  call run_with("epbl_unst2", [character(len=60) :: 'NK = 5'], windy, rd, 0.01, 0.0, dTdk=-0.05)
  call check_real(error, rd, 0.0, more="unstable column with wind, driver vs column solver", thr=1.0e-12)
  call check(error, all(windy%Kd1(2:nz) > calm%Kd1(2:nz)), .true., more="wind adds to the convective mixing")
  call run_with("epbl_unst3", ['EPBL_ORIGINAL_PE_CALC = False'], windy2, rd, 0.01, 0.0, dTdk=-0.05)
  call check_real_array(error, windy2%Kd1, windy%Kd1, thr=1.0e-9, more="both PE calculations on an unstable column")
  call run_with("epbl_unst4", ['EPBL_BBL_EFFIC = 0.2'], bbl, rd, 0.01, 0.0, dTdk=-0.05, BBL_ustar=0.005, &
      BBL_loss=4.0e-6)
  call check(error, all(bbl%Kd1(2:nz) >= windy%Kd1(2:nz)), .true., more="bottom drag adds to the convective mixing")
  call check(error, bbl%BBLD1 > 0.0, .true., more="the bottom boundary layer of an unstable column has a depth")
  call run_with("epbl_unst5", ['EPBL_BBL_EFFIC = 0.2'], neutral, rd, 0.0, 0.0, dTdk=0.0, BBL_ustar=0.005, &
      BBL_loss=4.0e-6)
  do K=2,nz
    call check(error, neutral%Kd1(K) > 0.0, .true., more="drag mixes a neutral column throughout")
  enddo
end subroutine test_unstable

!> Reference solutions for three cases, in MKS units from a run without dimensional rescaling, which any run
!! with rescaled units must reproduce: wind and a convective TKE input, the same with bottom boundary layer
!! mixing, and the RH18 closures with surface cooling.  This is the check that the answers do not depend on units.
subroutine test_reference(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(driver_result) :: r ! The result
  real :: rd ! The difference between the driver and the column solver [m2 s-1]
  real, parameter :: tol = 1.0e-9 ! The relative tolerance for roundoff differences in rescaled units [nondim]
  real, parameter :: Kd_wind(6) = [0.0, 2.1503562097685509E-02, 6.0670907674444993E-03, 0.0, 0.0, 0.0] ! The diffusivity
                    ! of the first case [m2 s-1]
  real, parameter :: Kd_bbl(6) = [0.0, 2.1503562097685509E-02, 6.0670907674444993E-03, 9.0887123368282646E-04, &
                                  1.4104518990647468E-02, 0.0] ! The diffusivity of the second case [m2 s-1]
  real, parameter :: Kd_rh18(6) = [0.0, 3.3943935450211071E-02, 4.1116293219200057E-03, 0.0, 0.0, 0.0] ! The
                    ! diffusivity of the third case [m2 s-1]
  integer :: K

  call run_with("epbl_ref1", [character(len=60) :: 'NK = 5'], r, rd, 0.012, 0.5)
  call check_rel(error, r%MLD1, 26.695570971249641, "reference boundary layer depth [m]")
  do K=1,nz+1
    call check_real(error, r%Kd1(K), Kd_wind(K), more="reference wind diffusivity [m2 s-1]", thr=tol*2.2e-2)
  enddo
  call run_with("epbl_ref2", ['EPBL_BBL_EFFIC = 0.2'], r, rd, 0.012, 0.5, BBL_ustar=0.005, BBL_loss=8.0e-6)
  call check_rel(error, r%BBLD1, 22.342816053962096, "reference bottom boundary layer depth [m]")
  do K=1,nz+1
    call check_real(error, r%Kd1(K), Kd_bbl(K), more="reference diffusivity with bottom mixing [m2 s-1]", &
        thr=tol*2.2e-2)
  enddo
  call run_with("epbl_ref3", [character(len=60) :: 'EPBL_MSTAR_SCHEME = REICHL_H18', &
                'EPBL_VEL_SCALE_SCHEME = REICHL_H18'], r, rd, 0.02, 1.0, bflux=-2.0e-8)
  call check_rel(error, r%MLD1, 25.880906494717962, "reference RH18 boundary layer depth [m]")
  do K=1,nz+1
    call check_real(error, r%Kd1(K), Kd_rh18(K), more="reference RH18 diffusivity [m2 s-1]", thr=tol*3.4e-2)
  enddo
end subroutine test_reference

end module MOM_energetic_PBL_driver_tests
