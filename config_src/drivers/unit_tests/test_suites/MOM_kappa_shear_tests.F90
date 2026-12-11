! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the single-column kernels of the Jackson, Hallberg and Legg (2008) shear-driven mixing
!! parameterization: the implicit projection of the column state, the iterative solver for the
!! diffusivity and turbulent kinetic energy, and the time-stepping loop that drives them.
!!
!! The tests use a Boussinesq vertical grid with thicknesses in m, no unit rescaling, a reference
!! density of 1000 kg m-3, g = 9.8 m s-2 and a linear equation of state, rho = 1000 - 0.2 T + 0.8 S, so that
!! the buoyancy derivative with temperature is dbuoy_dT = 0.2*9.8/1000 = 1.96e-3 m s-2 degC-1 and N2 is
!! hand-calculable.  The control structure is filled with the documented default parameter values.
module MOM_kappa_shear_tests

use MOM_kappa_shear, only : Kappa_shear_CS, kappa_shear_column, calculate_projected_state, find_kappa_tke
use MOM_EOS, only : EOS_type, EOS_manual_init, EOS_LINEAR
use MOM_unit_scaling, only : unit_scale_type, unit_no_scaling_init, unit_scaling_end
use MOM_variables, only : thermo_var_ptrs
use MOM_verticalGrid, only : verticalGrid_type
use testdrive, only : check, error_type, new_unittest, test_failed, to_string, unittest_type
use MOM_testdrive_utils, only : check_real, check_real_array, collect_error
use, intrinsic :: ieee_arithmetic, only : ieee_is_finite

implicit none ; private

public :: collect_tests

real, parameter :: g_earth = 9.8 !< The gravitational acceleration [m s-2]
real, parameter :: rho0 = 1000.0 !< The Boussinesq reference density [kg m-3]
real, parameter :: dbuoy_dT = 1.96e-3 !< The buoyancy change with temperature, g*0.2/rho0 [m s-2 degC-1]
real, parameter :: dbuoy_dS = -7.84e-3 !< The buoyancy change with salinity, -g*0.8/rho0 [m s-2 ppt-1]
real, parameter :: f2_test = 1.0e-8 !< A squared Coriolis parameter used for the tests [s-2]

contains

!> Collect the kappa-shear tests.
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("projected state with dt=0 gives the initial N2 and S2", test_project_dt0), &
    new_unittest("projected state leaves a uniform column alone", test_project_uniform), &
    new_unittest("projected state of two layers matches the closed form", test_project_two_layer), &
    new_unittest("projected state conserves heat and salt and creates no extrema", test_project_conservation), &
    new_unittest("projected state with huge diffusivity homogenizes the column", test_project_homogenize), &
    new_unittest("projected state limited to a range matches the full column", test_project_range), &
    new_unittest("projected state removes velocities below the underflow threshold", test_project_underflow), &
    new_unittest("find_kappa_tke returns zero without a source", test_fkt_no_source), &
    new_unittest("find_kappa_tke source term as a function of Ri", test_fkt_source_formula), &
    new_unittest("find_kappa_tke gives bounded positive kappa in a sheared column", test_fkt_sheared), &
    new_unittest("find_kappa_tke result is a fixed point within kappa_tol_err", test_fkt_fixed_point), &
    new_unittest("find_kappa_tke dKdQ iteration bug flag", test_fkt_iter_bug), &
    new_unittest("kappa_shear_column with no shear and stable stratification", test_column_no_shear), &
    new_unittest("kappa_shear_column initial N2 and S2 of a linear profile", test_column_initial_n2_s2), &
    new_unittest("kappa_shear_column mixes for low Ri and not for high Ri", test_column_ri_regimes), &
    new_unittest("kappa_shear_column kappa is monotone in shear and N2", test_column_monotone), &
    new_unittest("kappa_shear_column is unchanged by reversing the velocity", test_column_velocity_sign), &
    new_unittest("kappa_shear_column is Galilean invariant without background diffusion", test_column_galilean), &
    new_unittest("kappa_shear_column vertical flip symmetry", test_column_flip), &
    new_unittest("kappa_shear_column outputs are finite and non-negative", test_column_finite), &
    new_unittest("kappa_shear_column with very thin layers", test_column_thin_layers), &
    new_unittest("kappa_shear_column iteration controls", test_column_iteration_controls), &
    new_unittest("kappa_shear_column grows with the boundary length rescaling", test_column_lz_rescale) ]
end subroutine collect_tests

!> Fill a control structure with the default values of the run-time parameters of MOM_kappa_shear.
subroutine set_default_CS(CS)
  type(Kappa_shear_CS), intent(out) :: CS !< The kappa shear control structure

  CS%RiNo_crit = 0.25 ; CS%Shearmix_rate = 0.089 ; CS%FRi_curvature = -0.97
  CS%C_N = 0.24 ; CS%C_S = 0.14 ; CS%lambda = 0.82 ; CS%lambda2_N_S = 0.0 ; CS%lz_rescale = 1.0
  CS%TKE_bg = 0.0 ; CS%kappa_0 = 1.0e-7 ; CS%kappa_seed = 1.0
  CS%kappa_trunc = 0.01 * CS%kappa_0 ! The default is 1% of KD_KAPPA_SHEAR_0.
  CS%kappa_tol_err = 0.1 ; CS%Prandtl_turb = 1.0 ; CS%nkml = 1
  CS%max_RiNo_it = 50 ; CS%max_KS_it = 13
  CS%dKdQ_iteration_bug = .false. ; CS%eliminate_massless = .true.
  CS%vel_underflow = 0.0 ; CS%kappa_src_max_chg = 10.0
  CS%restrictive_tolerance_check = .false.
end subroutine set_default_CS

!> Set up the vertical grid, unit scaling and equation of state for a column of nz layers.
subroutine set_up_fixtures(nz, GV, US, EOS)
  integer,                 intent(in)  :: nz  !< The number of layers
  type(verticalGrid_type), intent(out) :: GV  !< The vertical grid, which is Boussinesq with H in m
  type(unit_scale_type),   pointer     :: US  !< The unit scaling, with no rescaling
  type(EOS_type),          intent(out) :: EOS !< A linear equation of state

  GV%ke = nz
  GV%g_Earth = g_earth ; GV%g_Earth_Z_T2 = g_earth ; GV%Rho0 = rho0 ; GV%g_Earth_rho_Bous = g_earth / rho0
  GV%Boussinesq = .true. ; GV%semi_Boussinesq = .true.
  GV%H_to_Z = 1.0 ; GV%H_to_RZ = rho0
  nullify(US)
  call unit_no_scaling_init(US)
  call EOS_manual_init(EOS, form_of_EOS=EOS_LINEAR, Rho_T0_S0=1000., dRho_dT=-0.2, dRho_dS=0.8)
end subroutine set_up_fixtures

!> Run kappa_shear_column on a column with layer thicknesses h and the given layer-mean properties.
!! The thicknesses are the same in thickness and height units.
subroutine solve_column(nz, h, u, v, T, S, dt, CS, kappa_avg, tke_avg, tke, N2_init, S2_init, N2_mean, S2_mean)
  integer, intent(in) :: nz !< The number of layers
  real,    intent(in) :: h(nz) !< The layer thicknesses [m]
  real,    intent(in) :: u(nz) !< The zonal velocity [m s-1]
  real,    intent(in) :: v(nz) !< The meridional velocity [m s-1]
  real,    intent(in) :: T(nz) !< The temperature [degC]
  real,    intent(in) :: S(nz) !< The salinity [ppt]
  real,    intent(in) :: dt    !< The time step [s]
  type(Kappa_shear_CS), pointer :: CS !< The kappa shear control structure
  real, intent(out) :: kappa_avg(nz+1) !< The time-averaged diffusivity [m2 s-1]
  real, intent(out) :: tke_avg(nz+1) !< The time-averaged turbulent kinetic energy [m2 s-2]
  real, intent(out) :: tke(nz+1) !< The latest estimate of turbulent kinetic energy [m2 s-2]
  real, intent(out) :: N2_init(nz+1) !< The initial buoyancy frequency squared [s-2]
  real, intent(out) :: S2_init(nz+1) !< The initial squared shear [s-2]
  real, intent(out) :: N2_mean(nz+1) !< The time-averaged buoyancy frequency squared [s-2]
  real, intent(out) :: S2_mean(nz+1) !< The time-averaged squared shear [s-2]
  ! Local variables
  type(verticalGrid_type) :: GV ! The vertical grid
  type(unit_scale_type), pointer :: US ! The unit scaling
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, target :: T3d(1,1,nz) ! Temperature in the form that tv expects [degC]
  real :: kappa(nz+1) ! The first guess at diffusivity, which is the seed value [m2 s-1]

  call set_up_fixtures(nz, GV, US, EOS)
  T3d(1,1,:) = T(:)
  tv%T => T3d ; tv%eqn_of_state => EOS
  kappa(:) = CS%kappa_seed
  call kappa_shear_column(kappa, tke, dt, nz, f2_test, 0.0, h, h, u*h, v*h, T*h, S*h, kappa_avg, tke_avg, &
                          N2_init, S2_init, N2_mean, S2_mean, tv, CS, GV, US)
  call unit_scaling_end(US)
end subroutine solve_column

!> Set up a column of nz layers of equal thickness dz with a uniform shear in the zonal velocity, du/dz = shear
!! [s-1] with u = 0 at the surface, and a uniform stratification with a squared buoyancy frequency N2 [s-2].
subroutine linear_column(nz, dz, shear, N2, h, u, v, T, S)
  integer, intent(in)  :: nz    !< The number of layers
  real,    intent(in)  :: dz    !< The layer thickness [m]
  real,    intent(in)  :: shear !< The vertical shear of the zonal velocity [s-1]
  real,    intent(in)  :: N2    !< The squared buoyancy frequency [s-2]
  real,    intent(out) :: h(nz) !< The layer thicknesses [m]
  real,    intent(out) :: u(nz) !< The zonal velocity [m s-1]
  real,    intent(out) :: v(nz) !< The meridional velocity [m s-1]
  real,    intent(out) :: T(nz) !< The temperature [degC]
  real,    intent(out) :: S(nz) !< The salinity [ppt]
  integer :: k

  do k=1,nz
    h(k) = dz
    u(k) = shear * ((real(k) - 0.5) * dz)
    ! Buoyancy increases downward by N2 per meter, and only temperature changes.
    T(k) = 20.0 - (N2 / dbuoy_dT) * ((real(k) - 0.5) * dz)
  enddo
  v(:) = 0.0 ; S(:) = 35.0
end subroutine linear_column

!> Check that every element of a vector is finite and not negative.
subroutine check_nonnegative_finite(error, x, label)
  type(error_type), allocatable, intent(out) :: error !< Failure, if any
  real,             intent(in) :: x(:)  !< The values being tested [A]
  character(len=*), intent(in) :: label !< Context added to any failure message
  integer :: n

  do n=1,size(x)
    if (.not.ieee_is_finite(x(n))) then
      call test_failed(error, label//": element "//to_string(n)//" is not finite", to_string(x(n)))
      return
    elseif (x(n) < 0.0) then
      call test_failed(error, label//": element "//to_string(n)//" is negative", to_string(x(n)))
      return
    endif
  enddo
end subroutine check_nonnegative_finite

!> With dt = 0 the state is unchanged, and N2 and S2 are the finite differences at interfaces, with N2 not
!! negative and both zero at the top and bottom.
subroutine test_project_dt0(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(verticalGrid_type) :: GV
  type(unit_scale_type), pointer :: US
  type(EOS_type) :: EOS
  real :: dz(4), Idz(5), kappa(5), dbT(5), dbS(5) ! Layer thicknesses, inverse spacings and inputs [various]
  real :: u0(4), v0(4), T0(4), S0(4), u(4), v(4), T(4), Sal(4), N2(5), S2(5) ! The state and outputs [various]

  call set_up_fixtures(4, GV, US, EOS)
  dz = [1., 2., 3., 4.]
  Idz = [2./1., 2./3., 2./5., 2./7., 2./4.]
  kappa = 1.0 ; dbT = 2.0 ; dbS = 0.5
  u0 = [0., 1., 3., 2.] ; v0 = [1., 0., 0., 2.] ; T0 = [10., 9., 9.5, 8.] ; S0 = [35., 35.2, 35., 34.8]
  N2 = -1.0 ; S2 = -1.0 ; u = 0.0 ; v = 0.0 ; T = 0.0 ; Sal = 0.0
  call calculate_projected_state(kappa, u0, v0, T0, S0, 0.0, 4, dz, Idz, dbT, dbS, 0.0, u, v, T, Sal, N2, S2, GV, US)

  call check_real_array(err, u, u0, more="u is unchanged for dt=0", thr=0.) ; call collect_error(error, err)
  call check_real_array(err, v, v0, more="v is unchanged for dt=0", thr=0.) ; call collect_error(error, err)
  call check_real_array(err, T, T0, more="T is unchanged for dt=0", thr=0.) ; call collect_error(error, err)
  call check_real_array(err, Sal, S0, more="S is unchanged for dt=0", thr=0.) ; call collect_error(error, err)
  ! The shear at an interface is |du|^2 / (distance between layer centers)^2, with distances 3/2*..., i.e.
  ! the inverse distance I_dz = [2/3, 2/5, 2/7] between centers at interfaces 2, 3 and 4:
  ! S2(2) = (1+1) (2/3)^2 = 8/9, S2(3) = 4 (2/5)^2 = 16/25 and S2(4) = (1+4) (2/7)^2 = 20/49.
  call check_real_array(err, S2, [0., 8./9., 16./25., 20./49., 0.], more="S2", thr=1.e-14)
  call collect_error(error, err)
  ! N2 = I_dz (dbuoy_dT dT + dbuoy_dS dS): at interface 2 (2/3)(2*1 + 0.5*(-0.2)) = 1.9*2/3, at interface 3
  ! the sum is 2*(-0.5) + 0.5*0.2 = -0.9 < 0, so N2 is clipped to 0, and at 4 it is (2/7)(2*1.5 + 0.5*0.2).
  call check_real_array(err, N2, [0., 1.9*2./3., 0., 3.1*2./7., 0.], more="N2", thr=1.e-14)
  call collect_error(error, err)
  call unit_scaling_end(US)
end subroutine test_project_dt0

!> A uniform column is a steady state of diffusion, with no shear and no stratification.
subroutine test_project_uniform(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(verticalGrid_type) :: GV
  type(unit_scale_type), pointer :: US
  type(EOS_type) :: EOS
  real :: dz(5), Idz(6), kappa(6), dbT(6), dbS(6) ! Layer thicknesses, inverse spacings and inputs [various]
  real :: u0(5), v0(5), T0(5), S0(5), u(5), v(5), T(5), Sal(5), N2(6), S2(6) ! The state and outputs [various]

  call set_up_fixtures(5, GV, US, EOS)
  dz = [1., 2., 3., 2., 1.]
  Idz(1) = 2./dz(1) ; Idz(2:5) = 2. / (dz(1:4) + dz(2:5)) ; Idz(6) = 2./dz(5)
  kappa = [0., 0.1, 1., 10., 0.3, 0.] ; dbT = 2.0 ; dbS = 0.5
  u0 = 0.3 ; v0 = -0.7 ; T0 = 12. ; S0 = 34.
  call calculate_projected_state(kappa, u0, v0, T0, S0, 100.0, 5, dz, Idz, dbT, dbS, 0.0, u, v, T, Sal, N2, S2, GV, US)
  ! The no-slip bottom boundary condition only applies if kappa(nz+1) is not 0, which is not the case here.
  call check_real_array(err, u, u0, more="uniform u", thr=1.e-14) ; call collect_error(error, err)
  call check_real_array(err, v, v0, more="uniform v", thr=1.e-14) ; call collect_error(error, err)
  call check_real_array(err, T, T0, more="uniform T", thr=1.e-13) ; call collect_error(error, err)
  call check_real_array(err, Sal, S0, more="uniform S", thr=1.e-13) ; call collect_error(error, err)
  call check_real_array(err, S2, [0., 0., 0., 0., 0., 0.], more="S2 is 0", thr=1.e-14)
  call collect_error(error, err)
  call check_real_array(err, N2, [0., 0., 0., 0., 0., 0.], more="N2 is 0", thr=1.e-14)
  call collect_error(error, err)
  call unit_scaling_end(US)
end subroutine test_project_uniform

!> For two layers with only the middle interface mixing, the implicit solution is available in closed form:
!! the difference of any quantity between the layers is reduced by 1 / (1 + a (1/dz1 + 1/dz2)), with
!! a = dt kappa I_dz, and the thickness-weighted mean is conserved.
subroutine test_project_two_layer(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(verticalGrid_type) :: GV
  type(unit_scale_type), pointer :: US
  type(EOS_type) :: EOS
  real :: dz(2), Idz(3), kappa(3), dbT(3), dbS(3) ! Layer thicknesses, inverse spacings and inputs [various]
  real :: u0(2), v0(2), T0(2), S0(2), u(2), v(2), T(2), Sal(2), N2(3), S2(3) ! The state and outputs [various]
  real :: dt, a, f ! The time step [s], the coupling [m], and the reduction factor of differences [nondim]
  real :: mean_u, mean_v, mean_T, mean_S ! The thickness-weighted means [various]
  real :: du, dv, dTe, dSa ! The expected differences between the layers after mixing [various]
  real :: w1, w2 ! The thickness weights of the two layers [nondim]

  call set_up_fixtures(2, GV, US, EOS)
  dz = [2., 6.] ; Idz = [1., 2./8., 1.] ; kappa = [0., 0.5, 0.] ; dt = 10.0
  dbT = 2.0 ; dbS = -3.0
  u0 = [1.0, -0.5] ; v0 = [0.3, 0.9] ; T0 = [15., 12.] ; S0 = [35., 34.]
  call calculate_projected_state(kappa, u0, v0, T0, S0, dt, 2, dz, Idz, dbT, dbS, 0.0, u, v, T, Sal, N2, S2, GV, US)

  a = dt * (kappa(2) * Idz(2)) ! = 10 * 0.5 * 0.25 = 1.25
  f = 1.0 / (1.0 + a * ((1.0/dz(1)) + (1.0/dz(2))))
  w1 = dz(1) / (dz(1) + dz(2)) ; w2 = dz(2) / (dz(1) + dz(2))
  mean_u = w1*u0(1) + w2*u0(2) ; mean_v = w1*v0(1) + w2*v0(2)
  mean_T = w1*T0(1) + w2*T0(2) ; mean_S = w1*S0(1) + w2*S0(2)
  du = f * (u0(1) - u0(2)) ; dv = f * (v0(1) - v0(2)) ; dTe = f * (T0(1) - T0(2)) ; dSa = f * (S0(1) - S0(2))
  call check_real_array(err, u, [mean_u + w2*du, mean_u - w1*du], more="u", thr=1.e-14)
  call collect_error(error, err)
  call check_real_array(err, v, [mean_v + w2*dv, mean_v - w1*dv], more="v", thr=1.e-14)
  call collect_error(error, err)
  call check_real_array(err, T, [mean_T + w2*dTe, mean_T - w1*dTe], more="T", thr=1.e-13)
  call collect_error(error, err)
  call check_real_array(err, Sal, [mean_S + w2*dSa, mean_S - w1*dSa], more="S", thr=1.e-13)
  call collect_error(error, err)
  call check_real(err, S2(2), ((du*du) + (dv*dv)) * Idz(2)**2, more="S2", thr=1.e-14) ; call collect_error(error, err)
  call check_real(err, N2(2), max(0.0, Idz(2) * (dbT(2)*dTe + dbS(2)*dSa)), more="N2", thr=1.e-14)
  call collect_error(error, err)
  call check_real_array(err, [S2(1), S2(3), N2(1), N2(3)], [0., 0., 0., 0.], more="boundary N2 and S2", thr=0.)
  call collect_error(error, err)
  call unit_scaling_end(US)
end subroutine test_project_two_layer

!> Implicit diffusion with insulating boundaries conserves the thickness-weighted sums of T and S, and with
!! kappa = 0 at the bottom it also conserves momentum, and by the maximum principle of the implicit scheme
!! (its matrix is an M-matrix) it cannot create new extrema in any of the fields.
subroutine test_project_conservation(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(verticalGrid_type) :: GV
  type(unit_scale_type), pointer :: US
  type(EOS_type) :: EOS
  integer, parameter :: nz = 8 ! The number of layers
  real :: dz(nz), Idz(nz+1), kappa(nz+1), dbT(nz+1), dbS(nz+1) ! Layer thicknesses, inverse spacings, inputs
  real :: u0(nz), v0(nz), T0(nz), S0(nz), u(nz), v(nz), T(nz), Sal(nz), N2(nz+1), S2(nz+1) ! State and outputs
  real :: tol ! A tolerance for conservation of sums that are of order 100, with a few operations per layer [various]
  integer :: k, pass

  call set_up_fixtures(nz, GV, US, EOS)
  do k=1,nz
    dz(k) = 0.5 + 0.7*real(k) ; u0(k) = sin(1.3*real(k)) ; v0(k) = cos(0.7*real(k)) + 0.2
    T0(k) = 25. - 1.5*real(k) + sin(2.1*real(k)) ; S0(k) = 35. + cos(1.9*real(k))
  enddo
  Idz(1) = 2./dz(1) ; Idz(2:nz) = 2. / (dz(1:nz-1) + dz(2:nz)) ; Idz(nz+1) = 2./dz(nz)
  dbT = 1.e-3 ; dbS = -1.e-3
  tol = 1.0e-12
  do pass = 1, 2
    kappa = [0., 0.02, 0.5, 3., 0.001, 1., 40., 0.2, 0.]
    if (pass == 2) kappa(nz+1) = 5.0 ! This makes the bottom boundary condition for velocities no-slip.
    call calculate_projected_state(kappa, u0, v0, T0, S0, 50.0, nz, dz, Idz, dbT, dbS, 0.0, u, v, T, Sal, N2, S2, &
                                   GV, US)

    call check_real(err, sum(dz*T), sum(dz*T0), more="heat is conserved, pass "//to_string(pass), thr=tol)
    call collect_error(error, err)
    call check_real(err, sum(dz*Sal), sum(dz*S0), more="salt is conserved, pass "//to_string(pass), thr=tol)
    call collect_error(error, err)
    if (pass == 1) then
      call check_real(err, sum(dz*u), sum(dz*u0), more="zonal momentum is conserved", thr=tol)
      call collect_error(error, err)
      call check_real(err, sum(dz*v), sum(dz*v0), more="meridional momentum is conserved", thr=tol)
      call collect_error(error, err)
    endif
    call check_bounded(error, T, minval(T0), maxval(T0), "T extrema, pass "//to_string(pass))
    call check_bounded(error, Sal, minval(S0), maxval(S0), "S extrema, pass "//to_string(pass))
    if (pass == 1) then
      call check_bounded(error, u, minval(u0), maxval(u0), "u extrema, pass 1")
      call check_bounded(error, v, minval(v0), maxval(v0), "v extrema, pass 1")
    else
      ! With no-slip bottom boundary conditions the fields are relaxed toward 0 at the bottom.
      call check_bounded(error, u, min(0., minval(u0)), max(0., maxval(u0)), "u extrema, pass 2")
      call check_bounded(error, v, min(0., minval(v0)), max(0., maxval(v0)), "v extrema, pass 2")
    endif
  enddo
  call unit_scaling_end(US)
end subroutine test_project_conservation

!> Check that all elements of x are in [lo, hi], to within round-off.
subroutine check_bounded(error, x, lo, hi, label)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures
  real,             intent(in) :: x(:)  !< The values being tested [A]
  real,             intent(in) :: lo    !< The lower bound [A]
  real,             intent(in) :: hi    !< The upper bound [A]
  character(len=*), intent(in) :: label !< Context added to any failure message
  type(error_type), allocatable :: err ! The result of a single check
  real :: slack ! Allowed round-off excursion [A]

  slack = 1.0e-13 * max(abs(lo), abs(hi), 1.0)
  call check_real(err, minval(x), max(minval(x), lo - slack), more=label//": minimum "//to_string(minval(x))// &
                  " is below "//to_string(lo), thr=0.)
  call collect_error(error, err)
  call check_real(err, maxval(x), min(maxval(x), hi + slack), more=label//": maximum "//to_string(maxval(x))// &
                  " is above "//to_string(hi), thr=0.)
  call collect_error(error, err)
end subroutine check_bounded

!> With an enormous diffusivity the whole column is homogenized to its thickness-weighted mean, so that
!! the shear and stratification vanish.
subroutine test_project_homogenize(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(verticalGrid_type) :: GV
  type(unit_scale_type), pointer :: US
  type(EOS_type) :: EOS
  integer, parameter :: nz = 6 ! The number of layers
  real :: dz(nz), Idz(nz+1), kappa(nz+1), dbT(nz+1), dbS(nz+1) ! Layer thicknesses, inverse spacings, inputs
  real :: u0(nz), v0(nz), T0(nz), S0(nz), u(nz), v(nz), T(nz), Sal(nz), N2(nz+1), S2(nz+1) ! State and outputs
  integer :: k

  call set_up_fixtures(nz, GV, US, EOS)
  do k=1,nz
    dz(k) = 1.0 + 0.5*real(k) ; u0(k) = 0.1*real(k)**2 ; v0(k) = 1.0 - 0.3*real(k)
    T0(k) = 20. - real(k) ; S0(k) = 34. + 0.2*real(k)
  enddo
  Idz(1) = 2./dz(1) ; Idz(2:nz) = 2. / (dz(1:nz-1) + dz(2:nz)) ; Idz(nz+1) = 2./dz(nz)
  dbT = 1.e-3 ; dbS = -1.e-3
  kappa(:) = 1.0e8 ; kappa(1) = 0.0 ; kappa(nz+1) = 0.0
  call calculate_projected_state(kappa, u0, v0, T0, S0, 1.0, nz, dz, Idz, dbT, dbS, 0.0, u, v, T, Sal, N2, S2, GV, US)
  ! The differences remain of order dz/(dt kappa I_dz) ~ 1e-8 relative, so 1e-6 is a conservative tolerance.
  call check_real_array(err, u, [(sum(dz*u0)/sum(dz), k=1,nz)], more="u is the column mean", thr=1.e-6)
  call collect_error(error, err)
  call check_real_array(err, v, [(sum(dz*v0)/sum(dz), k=1,nz)], more="v is the column mean", thr=1.e-6)
  call collect_error(error, err)
  call check_real_array(err, T, [(sum(dz*T0)/sum(dz), k=1,nz)], more="T is the column mean", thr=1.e-6)
  call collect_error(error, err)
  call check_real_array(err, Sal, [(sum(dz*S0)/sum(dz), k=1,nz)], more="S is the column mean", thr=1.e-6)
  call collect_error(error, err)
  call check_real_array(err, S2, [(0.0, k=1,nz+1)], more="S2 vanishes", thr=1.e-9) ; call collect_error(error, err)
  call check_real_array(err, N2, [(0.0, k=1,nz+1)], more="N2 vanishes", thr=1.e-8) ; call collect_error(error, err)
  call unit_scaling_end(US)
end subroutine test_project_homogenize

!> If only the interfaces ks_int to ke_int have a nonzero diffusivity, passing that range gives the same
!! mixed layers as the full-column calculation, and layers outside the range are not touched.
subroutine test_project_range(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(verticalGrid_type) :: GV
  type(unit_scale_type), pointer :: US
  type(EOS_type) :: EOS
  integer, parameter :: nz = 8 ! The number of layers
  real :: dz(nz), Idz(nz+1), kappa(nz+1), dbT(nz+1), dbS(nz+1) ! Layer thicknesses, inverse spacings, inputs
  real :: u0(nz), v0(nz), T0(nz), S0(nz) ! The initial state [various]
  real :: u(nz), v(nz), T(nz), Sal(nz), N2(nz+1), S2(nz+1) ! The full-column results [various]
  real :: ur(nz), vr(nz), Tr(nz), Sr(nz), N2r(nz+1), S2r(nz+1) ! The results restricted to a range [various]
  integer :: k

  call set_up_fixtures(nz, GV, US, EOS)
  do k=1,nz
    dz(k) = 1.0 + 0.3*real(k) ; u0(k) = sin(1.1*real(k)) ; v0(k) = cos(0.9*real(k))
    T0(k) = 20. - 1.2*real(k) + 0.3*sin(3.0*real(k)) ; S0(k) = 35. + 0.1*real(k)
  enddo
  Idz(1) = 2./dz(1) ; Idz(2:nz) = 2. / (dz(1:nz-1) + dz(2:nz)) ; Idz(nz+1) = 2./dz(nz)
  dbT = 1.e-3 ; dbS = -1.e-3
  kappa = 0.0 ; kappa(4) = 0.3 ; kappa(5) = 2.0 ; kappa(6) = 0.1

  call calculate_projected_state(kappa, u0, v0, T0, S0, 30.0, nz, dz, Idz, dbT, dbS, 0.0, u, v, T, Sal, N2, S2, GV, US)
  ! The restricted version only sets layers ks-1 to ke, where ks_int=4 and ke_int=6, so set the others as they
  ! should be: unmixed.
  ur = u0 ; vr = v0 ; Tr = T0 ; Sr = S0 ; N2r = 0. ; S2r = 0.
  call calculate_projected_state(kappa, u0, v0, T0, S0, 30.0, nz, dz, Idz, dbT, dbS, 0.0, ur, vr, Tr, Sr, N2r, S2r, &
                                 GV, US, ks_int=4, ke_int=6)
  call check_real_array(err, ur, u, more="u restricted to a range", thr=1.e-14) ; call collect_error(error, err)
  call check_real_array(err, vr, v, more="v restricted to a range", thr=1.e-14) ; call collect_error(error, err)
  call check_real_array(err, Tr, T, more="T restricted to a range", thr=1.e-13) ; call collect_error(error, err)
  call check_real_array(err, Sr, Sal, more="S restricted to a range", thr=1.e-13) ; call collect_error(error, err)
  ! Interfaces 3 to 7 border the layers that were worked on.
  call check_real_array(err, S2r(3:7), S2(3:7), more="S2 restricted to a range", thr=1.e-14)
  call collect_error(error, err)
  call check_real_array(err, N2r(3:7), N2(3:7), more="N2 restricted to a range", thr=1.e-14)
  call collect_error(error, err)
  call unit_scaling_end(US)
end subroutine test_project_range

!> Velocity components smaller in magnitude than the underflow threshold are set to 0.
subroutine test_project_underflow(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(verticalGrid_type) :: GV
  type(unit_scale_type), pointer :: US
  type(EOS_type) :: EOS
  real :: dz(3), Idz(4), kappa(4), dbT(4), dbS(4) ! Layer thicknesses, inverse spacings and inputs [various]
  real :: u0(3), v0(3), T0(3), S0(3), u(3), v(3), T(3), Sal(3), N2(4), S2(4) ! The state and outputs [various]

  call set_up_fixtures(3, GV, US, EOS)
  dz = 1.0 ; Idz = [2., 1., 1., 2.] ; kappa = [0., 0.0, 0.0, 0.] ; dbT = 1.0 ; dbS = 0.0
  u0 = [0.01, -0.02, 0.5] ; v0 = [-0.5, 0.04, 0.06] ; T0 = 10. ; S0 = 35.
  call calculate_projected_state(kappa, u0, v0, T0, S0, 0.0, 3, dz, Idz, dbT, dbS, 0.05, u, v, T, Sal, N2, S2, GV, US)
  call check_real_array(err, u, [0., 0., 0.5], more="u below the threshold is 0", thr=0.)
  call collect_error(error, err)
  call check_real_array(err, v, [-0.5, 0., 0.06], more="v below the threshold is 0", thr=0.)
  call collect_error(error, err)
  ! With a nonzero kappa and dt, the same threshold applies to the result.
  kappa = [0., 1.0e-3, 1.0e-3, 0.]
  u0 = [0.01, 0.01, 0.01]
  call calculate_projected_state(kappa, u0, v0, T0, S0, 1.0, 3, dz, Idz, dbT, dbS, 0.05, u, v, T, Sal, N2, S2, GV, US)
  call check_real_array(err, u, [0., 0., 0.], more="u below the threshold after mixing is 0", thr=0.)
  call collect_error(error, err)
  call unit_scaling_end(US)
end subroutine test_project_underflow

!> Set up the grid-dependent arguments of find_kappa_tke for nz layers of thickness dz in a Boussinesq model,
!! following the construction in kappa_shear_column for uniform thicknesses.
subroutine set_up_fkt_grid(nz, dz, Idz, h_Int, dz_Int, dz_h_Int, I_L2_bdry)
  integer, intent(in)  :: nz  !< The number of layers
  real,    intent(in)  :: dz  !< The thickness of each layer [m]
  real,    intent(out) :: Idz(nz) !< The inverse of the layer thicknesses [m-1]
  real,    intent(out) :: h_Int(nz+1) !< The thickness associated with each interface [m]
  real,    intent(out) :: dz_Int(nz+1) !< The distance associated with each interface [m]
  real,    intent(out) :: dz_h_Int(nz+1) !< The ratio of distance to thickness, 1 when Boussinesq [nondim]
  real,    intent(out) :: I_L2_bdry(nz+1) !< The inverse of the squared boundary distance [m-2]
  real :: D, zt ! The total depth and the depth of an interface [m]
  integer :: K

  Idz(:) = 1.0 / dz
  ! Half of each of the two layers around an interface belongs to the interface, and the top and bottom
  ! interfaces have no thickness, but the ends are extended to account for the full thickness of layers.
  h_Int(1) = 0. ; h_Int(2:nz) = dz ; h_Int(2) = 1.5*dz ; h_Int(nz) = h_Int(nz) + 0.5*dz ; h_Int(nz+1) = 0.
  if (nz == 2) h_Int(2) = 2.0*dz
  dz_Int = h_Int ; dz_h_Int = 1.0
  D = real(nz)*dz
  I_L2_bdry(1) = 0. ; I_L2_bdry(nz+1) = 0.
  do K=2,nz
    zt = real(K-1)*dz
    I_L2_bdry(K) = (D / (zt * (D - zt)))**2
  enddo
end subroutine set_up_fkt_grid

!> If Ri >= Ri_crit everywhere, there is no source of kappa and the result is zero diffusivity, no
!! diffusivity-to-TKE ratio, and the TKE is the minimum value, max(TKE_bg, 1e-20 m2 s-2).
subroutine test_fkt_no_source(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(verticalGrid_type) :: GV
  type(unit_scale_type), pointer :: US
  type(EOS_type) :: EOS
  type(Kappa_shear_CS), pointer :: CS
  integer, parameter :: nz = 6 ! The number of layers
  real :: N2(nz+1), S2(nz+1), kappa_in(nz+1), Idz(nz), h_Int(nz+1), dz_Int(nz+1), dz_h_Int(nz+1), I_L2(nz+1) ! Inputs
  real :: K_Q(nz+1), tke(nz+1), kappa(nz+1), ksrc(nz+1), lsrc(nz+1) ! Outputs
  integer :: pass, K

  call set_up_fixtures(nz, GV, US, EOS)
  allocate(CS) ; call set_default_CS(CS)
  call set_up_fkt_grid(nz, 4.0, Idz, h_Int, dz_Int, dz_h_Int, I_L2)
  do pass = 1, 2
    S2 = 1.0e-4 ; N2 = 4.0 * (CS%RiNo_crit * S2) ! Ri = 4 Ri_crit.
    if (pass == 2) then ; S2 = 0.0 ; N2 = 0.0 ; endif ! No shear and no stratification: Ri is not < Ri_crit.
    kappa_in = 1.0 ; K_Q = 5.0
    call find_kappa_tke(N2, S2, kappa_in, Idz, h_Int, dz_Int, dz_h_Int, I_L2, f2_test, nz, CS, GV, US, K_Q, tke, &
                        kappa, &
                        ksrc, lsrc)
    call check_real_array(err, kappa, [(0.0, K=1,nz+1)], more="kappa is 0, pass "//to_string(pass), thr=0.)
    call collect_error(error, err)
    call check_real_array(err, K_Q, [(0.0, K=1,nz+1)], more="K_Q is 0, pass "//to_string(pass), thr=0.)
    call collect_error(error, err)
    call check_real_array(err, ksrc, [(0.0, K=1,nz+1)], more="kappa_src is 0, pass "//to_string(pass), thr=0.)
    call collect_error(error, err)
    call check_real_array(err, lsrc, [(0.0, K=1,nz+1)], more="local_src is 0, pass "//to_string(pass), thr=0.)
    call collect_error(error, err)
    call check_real_array(err, tke, [(1.0e-20, K=1,nz+1)], more="TKE is the minimum, pass "//to_string(pass), thr=0.)
    call collect_error(error, err)
  enddo
  deallocate(CS) ; call unit_scaling_end(US)
end subroutine test_fkt_no_source

!> The source of kappa is 2 Shearmix_rate sqrt(S2) (Ri_crit - Ri) / (Ri_crit + FRi_curvature Ri), which is
!! 2 rate S at Ri = 0, vanishes at Ri = Ri_crit and is exactly 0 for Ri >= Ri_crit and at the boundaries.
subroutine test_fkt_source_formula(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(verticalGrid_type) :: GV
  type(unit_scale_type), pointer :: US
  type(EOS_type) :: EOS
  type(Kappa_shear_CS), pointer :: CS
  integer, parameter :: nz = 6 ! The number of layers
  real :: N2(nz+1), S2(nz+1), kappa_in(nz+1), Idz(nz), h_Int(nz+1), dz_Int(nz+1), dz_h_Int(nz+1), I_L2(nz+1) ! Inputs
  real :: K_Q(nz+1), tke(nz+1), kappa(nz+1), ksrc(nz+1), lsrc(nz+1) ! Outputs
  real :: s0 ! The source at zero Richardson number [s-1]
  real :: Rc ! The critical Richardson number [nondim]

  call set_up_fixtures(nz, GV, US, EOS)
  allocate(CS) ; call set_default_CS(CS)
  Rc = CS%RiNo_crit
  call set_up_fkt_grid(nz, 4.0, Idz, h_Int, dz_Int, dz_h_Int, I_L2)
  S2 = 1.0e-4
  ! Interface 2 has Ri = 0, interface 3 has Ri = Ri_crit/2, 4 has Ri = Ri_crit, 5 has 2 Ri_crit, 6 has Ri = 0.
  N2 = Rc * S2 * [0., 0., 0.5, 1.0, 2.0, 0., 0.]
  kappa_in = 1.0 ; K_Q = 0.0
  call find_kappa_tke(N2, S2, kappa_in, Idz, h_Int, dz_Int, dz_h_Int, I_L2, f2_test, nz, CS, GV, US, K_Q, tke, kappa, &
                      ksrc, lsrc)
  s0 = 2.0 * 0.089 * 1.0e-2 ! 2 Shearmix_rate sqrt(S2) with sqrt(S2) = 1e-2 s-1.
  ! At Ri = Ri_crit/2: (Ri_crit - Ri_crit/2) / (Ri_crit + FRi_curvature Ri_crit/2) = 0.5 / (1 - 0.485).
  call check_real_array(err, ksrc, [0., s0, s0*(0.5/(1.0 - 0.485)), 0., 0., s0, 0.], &
                        more="kappa_src as a function of Ri", thr=1.e-16)
  call collect_error(error, err)
  ! The sum of the local sources contains kappa_src and background-diffusion and diffusive terms that
  ! cannot be negative, so the local source is at least the kappa source.
  call check_real(err, minval(lsrc(2:nz) - ksrc(2:nz)), max(0.0, minval(lsrc(2:nz) - ksrc(2:nz))), &
                  more="local_src >= kappa_src", thr=0.0)
  call collect_error(error, err)
  deallocate(CS) ; call unit_scaling_end(US)
end subroutine test_fkt_source_formula

!> Solve the standard sheared column with find_kappa_tke to a given tolerance.
subroutine solve_fkt(CS, GV, US, nz, dz, S2v, N2v, K_Q, tke, kappa, ksrc, lsrc, kappa_in)
  type(Kappa_shear_CS), pointer :: CS !< The kappa shear control structure
  type(verticalGrid_type), intent(in) :: GV !< The vertical grid
  type(unit_scale_type), intent(in) :: US !< The unit scaling
  integer, intent(in) :: nz !< The number of layers
  real,    intent(in) :: dz !< The layer thickness [m]
  real,    intent(in) :: S2v !< The uniform squared shear at interior interfaces [s-2]
  real,    intent(in) :: N2v !< The uniform squared buoyancy frequency at interior interfaces [s-2]
  real,    intent(inout) :: K_Q(nz+1) !< The diffusivity divided by TKE, which is set if kappa_in is not
                           !! present [s m-2 or equivalent]
  real,    intent(out) :: tke(nz+1) !< The turbulent kinetic energy [m2 s-2]
  real,    intent(out) :: kappa(nz+1) !< The diffusivity [m2 s-1]
  real,    intent(out) :: ksrc(nz+1) !< The kappa source [s-1]
  real,    intent(out) :: lsrc(nz+1) !< The local source [s-1]
  real, optional, intent(in) :: kappa_in(nz+1) !< The first guess at kappa, by default the seed value [m2 s-1]
  real :: N2(nz+1), S2(nz+1), kap0(nz+1), Idz(nz), h_Int(nz+1), dz_Int(nz+1), dz_h_Int(nz+1), I_L2(nz+1)

  call set_up_fkt_grid(nz, dz, Idz, h_Int, dz_Int, dz_h_Int, I_L2)
  S2 = S2v ; N2 = N2v ; S2(1) = 0. ; S2(nz+1) = 0. ; N2(1) = 0. ; N2(nz+1) = 0.
  kap0 = CS%kappa_seed ; if (present(kappa_in)) kap0 = kappa_in
  call find_kappa_tke(N2, S2, kap0, Idz, h_Int, dz_Int, dz_h_Int, I_L2, f2_test, nz, CS, GV, US, K_Q, tke, kappa, &
                      ksrc, lsrc)
end subroutine solve_fkt

!> A uniformly sheared and weakly stratified column gives positive, finite diffusivities at all interior
!! interfaces, none at the boundaries, TKE above its floor and a consistent diffusivity-to-TKE ratio.
subroutine test_fkt_sheared(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(verticalGrid_type) :: GV
  type(unit_scale_type), pointer :: US
  type(EOS_type) :: EOS
  type(Kappa_shear_CS), pointer :: CS
  integer, parameter :: nz = 8 ! The number of layers
  real :: K_Q(nz+1), tke(nz+1), kappa(nz+1), ksrc(nz+1), lsrc(nz+1) ! Outputs
  integer :: K

  call set_up_fixtures(nz, GV, US, EOS)
  allocate(CS) ; call set_default_CS(CS)
  K_Q = 0.0
  call solve_fkt(CS, GV, US, nz, 4.0, 1.0e-4, 1.0e-6, K_Q, tke, kappa, ksrc, lsrc)
  call check_real(err, kappa(1), 0.0, more="no diffusivity at the surface", thr=0.) ; call collect_error(error, err)
  call check_real(err, kappa(nz+1), 0.0, more="no diffusivity at the bottom", thr=0.) ; call collect_error(error, err)
  call check_nonnegative_finite(err, kappa, "kappa") ; call collect_error(error, err)
  call check_nonnegative_finite(err, tke, "tke") ; call collect_error(error, err)
  call check_nonnegative_finite(err, K_Q, "K_Q") ; call collect_error(error, err)
  do K=2,nz
    call check(err, kappa(K) > 0.0, more="kappa("//to_string(K)//") is positive at Ri = 0.01, got "// &
               to_string(kappa(K)))
    call collect_error(error, err)
    ! K_Q is the diffusivity divided by TKE where there is mixing.
    call check_real(err, K_Q(K), kappa(K) / tke(K), more="K_Q = kappa / tke at "//to_string(K), &
                    thr=1.e-10 * (kappa(K) / tke(K)), rel=.false.)
    call collect_error(error, err)
  enddo
  do K=1,nz+1
    call check(err, tke(K) >= 1.0e-20, more="TKE at "//to_string(K)//" is at least the floor of 1e-20")
    call collect_error(error, err)
  enddo
  deallocate(CS) ; call unit_scaling_end(US)
end subroutine test_fkt_sheared

!> The converged diffusivity is a fixed point of the solver to within the tolerance kappa_tol_err:
!! restarting from it changes it by less than that tolerance, and it agrees with a much more tightly
!! converged solution.
subroutine test_fkt_fixed_point(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(verticalGrid_type) :: GV
  type(unit_scale_type), pointer :: US
  type(EOS_type) :: EOS
  type(Kappa_shear_CS), pointer :: CS
  integer, parameter :: nz = 8 ! The number of layers
  real :: K_Q(nz+1), tke(nz+1), kappa(nz+1), ksrc(nz+1), lsrc(nz+1) ! Outputs
  real :: K_Q2(nz+1), tke2(nz+1), kappa2(nz+1) ! Outputs restarted from the solution
  real :: K_Q3(nz+1), tke3(nz+1), kappa3(nz+1) ! Outputs with a tight tolerance
  real :: dev_restart, dev_tight ! The largest fractional changes in kappa in the two cases [nondim]

  call set_up_fixtures(nz, GV, US, EOS)
  allocate(CS) ; call set_default_CS(CS)
  K_Q = 0.0
  call solve_fkt(CS, GV, US, nz, 4.0, 1.0e-4, 1.0e-6, K_Q, tke, kappa, ksrc, lsrc)
  K_Q2 = K_Q
  call solve_fkt(CS, GV, US, nz, 4.0, 1.0e-4, 1.0e-6, K_Q2, tke2, kappa2, ksrc, lsrc, kappa_in=kappa)
  dev_restart = maxval(abs(kappa2(2:nz) - kappa(2:nz)) / kappa(2:nz))
  call check_real(err, dev_restart, 0.0, more="restarting from the solution changes kappa by at most kappa_tol_err", &
                  thr=CS%kappa_tol_err)
  call collect_error(error, err)

  CS%kappa_tol_err = 1.0e-8 ; K_Q3 = 0.0
  call solve_fkt(CS, GV, US, nz, 4.0, 1.0e-4, 1.0e-6, K_Q3, tke3, kappa3, ksrc, lsrc)
  dev_tight = maxval(abs(kappa(2:nz) - kappa3(2:nz)) / kappa3(2:nz))
  call check_real(err, dev_tight, 0.0, more="the default solution is close to the converged one", &
                  thr=0.02)
  call collect_error(error, err)
  deallocate(CS) ; call unit_scaling_end(US)
end subroutine test_fkt_fixed_point

!> The dKdQ_iteration_bug flag selects a dimensionally inconsistent factor in the Newton iteration, which is
!! equivalent to the correct one when dz_Int = 1 m.  It affects only the path to the solution, so the
!! converged solutions are the same to within the tolerance (here 1e-6, so a bound of 1e-4 is generous), whichever
!! flag is used.  The solver is run with a tight tolerance so that the Newton's method iteration is used.
subroutine test_fkt_iter_bug(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(verticalGrid_type) :: GV
  type(unit_scale_type), pointer :: US
  type(EOS_type) :: EOS
  type(Kappa_shear_CS), pointer :: CS
  integer, parameter :: nz = 8 ! The number of layers
  real :: K_Q(nz+1), tke(nz+1), kappa_fix(nz+1), kappa_bug(nz+1), ksrc(nz+1), lsrc(nz+1) ! Outputs
  real :: dz_set(2) ! The layer thicknesses for which this is tested [m]
  real :: dev ! The largest fractional difference in the diffusivity [nondim]
  integer :: n

  call set_up_fixtures(nz, GV, US, EOS)
  allocate(CS) ; call set_default_CS(CS)
  dz_set = [1.0, 20.0]
  CS%kappa_tol_err = 1.0e-6 ! This is tight enough that Newton's method is used.
  do n=1,2
    CS%dKdQ_iteration_bug = .false. ; K_Q = 0.0
    call solve_fkt(CS, GV, US, nz, dz_set(n), 1.0e-4, 1.0e-6, K_Q, tke, kappa_fix, ksrc, lsrc)
    CS%dKdQ_iteration_bug = .true. ; K_Q = 0.0
    call solve_fkt(CS, GV, US, nz, dz_set(n), 1.0e-4, 1.0e-6, K_Q, tke, kappa_bug, ksrc, lsrc)
    dev = maxval(abs(kappa_fix(2:nz) - kappa_bug(2:nz)) / kappa_fix(2:nz))
    call check_real(err, dev, 0.0, more="difference of the bug flag for dz = "//to_string(dz_set(n)), thr=1.0e-4)
    call collect_error(error, err)
  enddo
  deallocate(CS) ; call unit_scaling_end(US)
end subroutine test_fkt_iter_bug

!> With no shear, and a stable stratification, there is no shear-driven mixing and the TKE is at its floor.
!! With u = v = 0 the initial shear is exactly zero.
subroutine test_column_no_shear(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(Kappa_shear_CS), pointer :: CS
  integer, parameter :: nz = 10 ! The number of layers
  real :: h(nz), u(nz), v(nz), T(nz), S(nz) ! The column [various]
  real :: kappa_avg(nz+1), tke_avg(nz+1), tke(nz+1), N2_init(nz+1), S2_init(nz+1), N2_mean(nz+1), S2_mean(nz+1)
  integer :: K

  allocate(CS) ; call set_default_CS(CS)
  call linear_column(nz, 4.0, 0.0, 1.0e-4, h, u, v, T, S)
  call solve_column(nz, h, u, v, T, S, 900.0, CS, kappa_avg, tke_avg, tke, N2_init, S2_init, N2_mean, S2_mean)
  call check_real_array(err, kappa_avg, [(0.0, K=1,nz+1)], more="no diffusivity", thr=0.)
  call collect_error(error, err)
  call check_real_array(err, S2_init, [(0.0, K=1,nz+1)], more="no initial shear", thr=0.)
  call collect_error(error, err)
  ! The TKE is the floor, 1e-20 m2 s-2.  This is zero for any practical purpose.
  call check_real_array(err, tke_avg, [(1.0e-20, K=1,nz+1)], more="TKE is at its floor", thr=1.e-30)
  call collect_error(error, err)

  ! Uniform velocity in a stably stratified column has no shear except for the no-slip bottom boundary
  ! layer, which is weak.
  u = 0.3 ; v = -0.2
  call solve_column(nz, h, u, v, T, S, 900.0, CS, kappa_avg, tke_avg, tke, N2_init, S2_init, N2_mean, S2_mean)
  call check_real_array(err, kappa_avg, [(0.0, K=1,nz+1)], more="no diffusivity with uniform flow", thr=0.)
  call collect_error(error, err)
  call check_real_array(err, S2_init(1:nz), [(0.0, K=1,nz)], more="negligible shear with uniform flow", thr=1.e-9)
  call collect_error(error, err)
  deallocate(CS)
end subroutine test_column_no_shear

!> Without background diffusivity a linear velocity profile has an initial S2 of shear^2 and a linear
!! temperature profile has an N2 of N2 at every interior interface and 0 at the top and bottom.
subroutine test_column_initial_n2_s2(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(Kappa_shear_CS), pointer :: CS
  integer, parameter :: nz = 10 ! The number of layers
  real :: h(nz), u(nz), v(nz), T(nz), S(nz) ! The column [various]
  real :: kappa_avg(nz+1), tke_avg(nz+1), tke(nz+1), N2_init(nz+1), S2_init(nz+1), N2_mean(nz+1), S2_mean(nz+1)
  real :: shear, N2 ! The shear [s-1] and squared buoyancy frequency [s-2] of the column
  integer :: K

  shear = 0.02 ; N2 = 4.0e-6
  allocate(CS) ; call set_default_CS(CS)
  call linear_column(nz, 4.0, shear, N2, h, u, v, T, S)

  CS%kappa_0 = 0.0 ; CS%kappa_trunc = 0.0
  call solve_column(nz, h, u, v, T, S, 900.0, CS, kappa_avg, tke_avg, tke, N2_init, S2_init, N2_mean, S2_mean)
  call check_real_array(err, S2_init, [0., (shear**2, K=2,nz), 0.], more="S2 of a linear profile, no background", &
                        thr=1.e-14)
  call collect_error(error, err)
  call check_real_array(err, N2_init, [0., (N2, K=2,nz), 0.], more="N2 of a linear profile, no background", &
                        thr=1.e-14)
  call collect_error(error, err)

  ! With the background diffusivity the profiles are changed by diffusion only close to the boundaries,
  ! where the profile is not a steady solution: the fractional change in the layer next to the boundary is
  ! of order kappa_0 dt / dz^2 ~ 6e-6, and in the next layer it is the square of that.
  CS%kappa_0 = 1.0e-7 ; CS%kappa_trunc = 1.0e-9
  call solve_column(nz, h, u, v, T, S, 900.0, CS, kappa_avg, tke_avg, tke, N2_init, S2_init, N2_mean, S2_mean)
  call check_real_array(err, S2_init(4:nz-2), [(shear**2, K=4,nz-2)], more="S2 of a linear profile, interior", &
                        thr=1.e-9*shear**2)
  call collect_error(error, err)
  call check_real_array(err, N2_init(4:nz-2), [(N2, K=4,nz-2)], more="N2 of a linear profile, interior", &
                        thr=1.e-9*N2)
  call collect_error(error, err)
  deallocate(CS)
end subroutine test_column_initial_n2_s2

!> For Ri well below Ri_crit there is mixing throughout the sheared column, and for Ri above Ri_crit
!! there is none.
subroutine test_column_ri_regimes(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(Kappa_shear_CS), pointer :: CS
  integer, parameter :: nz = 10 ! The number of layers
  real :: h(nz), u(nz), v(nz), T(nz), S(nz) ! The column [various]
  real :: kappa_avg(nz+1), tke_avg(nz+1), tke(nz+1), N2_init(nz+1), S2_init(nz+1), N2_mean(nz+1), S2_mean(nz+1)
  real :: shear, S2, Ri_set(3) ! The shear [s-1], its square [s-2] and some Richardson numbers [nondim]
  integer :: K, n

  shear = 0.02 ; S2 = shear**2
  allocate(CS) ; call set_default_CS(CS)

  ! Ri = 0.01 and 0.05, so that mixing occurs.
  Ri_set = [0.01, 0.05, 0.2]
  do n=1,3
    call linear_column(nz, 4.0, shear, Ri_set(n)*S2, h, u, v, T, S)
    call solve_column(nz, h, u, v, T, S, 900.0, CS, kappa_avg, tke_avg, tke, N2_init, S2_init, N2_mean, S2_mean)
    call check_real(err, kappa_avg(1), 0.0, more="no surface diffusivity", thr=0.) ; call collect_error(error, err)
    call check_real(err, kappa_avg(nz+1), 0.0, more="no bottom diffusivity", thr=0.) ; call collect_error(error, err)
    call check_nonnegative_finite(err, kappa_avg, "kappa, Ri="//to_string(Ri_set(n))) ; call collect_error(error, err)
    do K=2,nz
      call check(err, kappa_avg(K) > 0.0, more="kappa("//to_string(K)//") is positive for Ri = "// &
                 to_string(Ri_set(n))//", got "//to_string(kappa_avg(K)))
      call collect_error(error, err)
    enddo
  enddo

  ! Ri = 0.3, 1, 100 and 1e4 are all above the critical value of 0.25.
  Ri_set = [0.3, 1.0, 100.0]
  do n=1,3
    call linear_column(nz, 4.0, shear, Ri_set(n)*S2, h, u, v, T, S)
    call solve_column(nz, h, u, v, T, S, 900.0, CS, kappa_avg, tke_avg, tke, N2_init, S2_init, N2_mean, S2_mean)
    call check_real_array(err, kappa_avg, [(0.0, K=1,nz+1)], more="no mixing for Ri = "//to_string(Ri_set(n)), thr=0.)
    call collect_error(error, err)
  enddo
  deallocate(CS)
end subroutine test_column_ri_regimes

!> Increasing the shear, or reducing the stratification, lowers the Richardson number and cannot reduce
!! the column maximum diffusivity (or the column integral of it).
subroutine test_column_monotone(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(Kappa_shear_CS), pointer :: CS
  integer, parameter :: nz = 10 ! The number of layers
  integer, parameter :: ns = 5 ! The number of cases in each sweep
  real :: h(nz), u(nz), v(nz), T(nz), S(nz) ! The column [various]
  real :: kappa_avg(nz+1), tke_avg(nz+1), tke(nz+1), N2_init(nz+1), S2_init(nz+1), N2_mean(nz+1), S2_mean(nz+1)
  real :: shear_set(ns), N2_set(ns) ! The parameters of the two sweeps [s-1] and [s-2]
  real :: kmax(ns), ksum(ns) ! The column maximum and integral of kappa in each case [m2 s-1] and [m2 s-1]
  integer :: n, sweep

  allocate(CS) ; call set_default_CS(CS)
  shear_set = [0.005, 0.01, 0.02, 0.04, 0.08]
  N2_set = [1.0e-2, 1.0e-3, 1.0e-4, 1.0e-5, 1.0e-6]
  do sweep=1,2
    do n=1,ns
      if (sweep == 1) then ! Shear is increased at a fixed N2 = 1e-5.
        call linear_column(nz, 4.0, shear_set(n), 1.0e-5, h, u, v, T, S)
      else ! N2 is decreased at a fixed shear of 0.02 s-1, so that S2 = 4e-4 s-2.
        call linear_column(nz, 4.0, 0.02, N2_set(n), h, u, v, T, S)
      endif
      call solve_column(nz, h, u, v, T, S, 900.0, CS, kappa_avg, tke_avg, tke, N2_init, S2_init, N2_mean, S2_mean)
      kmax(n) = maxval(kappa_avg) ; ksum(n) = sum(kappa_avg)
    enddo
    do n=2,ns
      call check(err, kmax(n) >= kmax(n-1), more="max kappa does not decrease along sweep "//to_string(sweep)// &
                 ", case "//to_string(n)//": "//to_string(kmax(n-1))//" then "//to_string(kmax(n)))
      call collect_error(error, err)
      call check(err, ksum(n) >= ksum(n-1), more="summed kappa does not decrease along sweep "//to_string(sweep)// &
                 ", case "//to_string(n)//": "//to_string(ksum(n-1))//" then "//to_string(ksum(n)))
      call collect_error(error, err)
    enddo
    ! The two ends differ: the weakest forcing does not mix and the strongest does.
    call check(err, kmax(1) == 0.0, more="the weakest forcing of sweep "//to_string(sweep)//" does not mix")
    call collect_error(error, err)
    call check(err, kmax(ns) > 0.0, more="the strongest forcing of sweep "//to_string(sweep)//" mixes")
    call collect_error(error, err)
  enddo
  deallocate(CS)
end subroutine test_column_monotone

!> The diffusivity depends on the velocity only through the squared shear, so reversing the sign of the
!! velocity, or swapping its components, leaves it unchanged.
subroutine test_column_velocity_sign(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(Kappa_shear_CS), pointer :: CS
  integer, parameter :: nz = 10 ! The number of layers
  real :: h(nz), u(nz), v(nz), T(nz), S(nz) ! The column [various]
  real :: ka(nz+1), ta(nz+1), t0(nz+1), n2i(nz+1), s2i(nz+1), n2m(nz+1), s2m(nz+1) ! Reference results
  real :: kb(nz+1), tb(nz+1), tkb(nz+1), n2ib(nz+1), s2ib(nz+1), n2mb(nz+1), s2mb(nz+1) ! Results to compare
  real :: thr ! The tolerance [m2 s-1]
  integer :: k

  allocate(CS) ; call set_default_CS(CS)
  call linear_column(nz, 4.0, 0.02, 4.0e-6, h, u, v, T, S)
  do k=1,nz ; v(k) = 0.01*sin(1.7*real(k)) ; u(k) = u(k) + 0.03*cos(0.6*real(k)) ; enddo
  call solve_column(nz, h, u, v, T, S, 900.0, CS, ka, ta, t0, n2i, s2i, n2m, s2m)
  thr = 1.0e-12 * maxval(ka)
  call check(err, maxval(ka) > 0.0, more="the reference case mixes") ; call collect_error(error, err)

  call solve_column(nz, h, -u, -v, T, S, 900.0, CS, kb, tb, tkb, n2ib, s2ib, n2mb, s2mb)
  call check_real_array(err, kb, ka, more="kappa with reversed velocity", thr=thr) ; call collect_error(error, err)
  call check_real_array(err, tb, ta, more="TKE with reversed velocity", thr=1.e-12*maxval(ta))
  call collect_error(error, err)

  call solve_column(nz, h, v, u, T, S, 900.0, CS, kb, tb, tkb, n2ib, s2ib, n2mb, s2mb)
  call check_real_array(err, kb, ka, more="kappa with swapped components", thr=thr) ; call collect_error(error, err)
  deallocate(CS)
end subroutine test_column_velocity_sign

!> A constant added to the velocity does not change the shear, so with no background diffusion (which
!! creates a no-slip bottom boundary layer in the velocity that does depend on its absolute value) the
!! diffusivity is unchanged.
subroutine test_column_galilean(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(Kappa_shear_CS), pointer :: CS
  integer, parameter :: nz = 10 ! The number of layers
  real :: h(nz), u(nz), v(nz), T(nz), S(nz) ! The column [various]
  real :: ka(nz+1), ta(nz+1), t0(nz+1), n2i(nz+1), s2i(nz+1), n2m(nz+1), s2m(nz+1) ! Reference results
  real :: kb(nz+1), tb(nz+1), tkb(nz+1), n2ib(nz+1), s2ib(nz+1), n2mb(nz+1), s2mb(nz+1) ! Results to compare
  integer :: k

  allocate(CS) ; call set_default_CS(CS)
  CS%kappa_0 = 0.0 ; CS%kappa_trunc = 0.0
  call linear_column(nz, 4.0, 0.02, 4.0e-6, h, u, v, T, S)
  do k=1,nz ; v(k) = 0.01*sin(1.7*real(k)) ; enddo
  call solve_column(nz, h, u, v, T, S, 900.0, CS, ka, ta, t0, n2i, s2i, n2m, s2m)
  call check(err, maxval(ka) > 0.0, more="the reference case mixes") ; call collect_error(error, err)
  call solve_column(nz, h, u + 2.5, v - 0.7, T, S, 900.0, CS, kb, tb, tkb, n2ib, s2ib, n2mb, s2mb)
  ! The velocities lose about 1e-16 * 2.5 to round-off, which is a relative change of 1e-14 in the shear.
  call check_real_array(err, kb, ka, more="kappa with added mean velocity", thr=1.e-9*maxval(ka))
  call collect_error(error, err)
  call check_real_array(err, tb, ta, more="TKE with added mean velocity", thr=1.e-9*maxval(ta))
  call collect_error(error, err)
  deallocate(CS)
end subroutine test_column_galilean

!> Mirroring the column about its midpoint, with the stratification mirrored consistently so that it
!! remains stable, gives the mirrored diffusivity.
subroutine test_column_flip(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(Kappa_shear_CS), pointer :: CS
  integer, parameter :: nz = 10 ! The number of layers
  real :: h(nz), u(nz), v(nz), T(nz), S(nz) ! The column [various]
  real :: ka(nz+1), ta(nz+1), t0(nz+1), n2i(nz+1), s2i(nz+1), n2m(nz+1), s2m(nz+1) ! Reference results
  real :: kb(nz+1), tb(nz+1), tkb(nz+1), n2ib(nz+1), s2ib(nz+1), n2mb(nz+1), s2mb(nz+1) ! Results to compare
  integer :: k

  allocate(CS) ; call set_default_CS(CS)
  CS%kappa_0 = 0.0 ; CS%kappa_trunc = 0.0 ! The background diffusion applies a no-slip condition at the bottom only.
  do k=1,nz
    h(k) = 2.0 + 0.5*real(k) ; u(k) = 0.4 * tanh((real(k) - 5.5) / 2.0) ; v(k) = 0.1*cos(0.8*real(k))
    T(k) = 20. - 0.5*real(k) - 0.3*sin(1.1*real(k))**2 ; S(k) = 35.0
  enddo
  call solve_column(nz, h, u, v, T, S, 900.0, CS, ka, ta, t0, n2i, s2i, n2m, s2m)
  call check(err, maxval(ka) > 0.0, more="the reference case mixes") ; call collect_error(error, err)
  ! The mirror image has T' = -T, which keeps the stratification stable as it is turned upside down.
  call solve_column(nz, h(nz:1:-1), u(nz:1:-1), v(nz:1:-1), -T(nz:1:-1), S, 900.0, CS, kb, tb, tkb, n2ib, s2ib, &
                    n2mb, s2mb)
  call check_real_array(err, n2ib, n2i(nz+1:1:-1), more="the initial N2 is mirrored", thr=1.e-12*maxval(n2i))
  call collect_error(error, err)
  call check_real_array(err, s2ib, s2i(nz+1:1:-1), more="the initial S2 is mirrored", thr=1.e-12*maxval(s2i))
  call collect_error(error, err)
  call check_real_array(err, kb, ka(nz+1:1:-1), more="kappa is mirrored", thr=1.e-9*maxval(ka))
  call collect_error(error, err)
  deallocate(CS)
end subroutine test_column_flip

!> Over a range of shears, stratifications, thicknesses and time steps, all outputs are finite and the
!! diffusivities, TKE, N2 and S2 are not negative.
subroutine test_column_finite(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(Kappa_shear_CS), pointer :: CS
  integer, parameter :: nz = 8 ! The number of layers
  real :: h(nz), u(nz), v(nz), T(nz), S(nz) ! The column [various]
  real :: ka(nz+1), ta(nz+1), tk(nz+1), n2i(nz+1), s2i(nz+1), n2m(nz+1), s2m(nz+1) ! Results
  real :: shear_set(4), N2_set(4), dz_set(3), dt_set(3) ! The cases to test
  character(len=60) :: label ! A label describing the case
  integer :: i, j, k, m

  allocate(CS) ; call set_default_CS(CS)
  shear_set = [0.0, 1.0e-3, 0.05, 1.0] ; N2_set = [0.0, 1.0e-6, 1.0e-4, 1.0]
  dz_set = [0.5, 10.0, 200.0] ; dt_set = [10.0, 1800.0, 86400.0]
  do i=1,4 ; do j=1,4 ; do k=1,3 ; do m=1,3
    call linear_column(nz, dz_set(k), shear_set(i), N2_set(j), h, u, v, T, S)
    call solve_column(nz, h, u, v, T, S, dt_set(m), CS, ka, ta, tk, n2i, s2i, n2m, s2m)
    label = "shear "//to_string(shear_set(i))//", N2 "//to_string(N2_set(j))//", dz "//to_string(dz_set(k))// &
            ", dt "//to_string(dt_set(m))
    call check_nonnegative_finite(err, ka, "kappa_avg, "//trim(label)) ; call collect_error(error, err)
    call check_nonnegative_finite(err, ta, "tke_avg, "//trim(label)) ; call collect_error(error, err)
    call check_nonnegative_finite(err, tk, "tke, "//trim(label)) ; call collect_error(error, err)
    call check_nonnegative_finite(err, n2i, "N2_init, "//trim(label)) ; call collect_error(error, err)
    call check_nonnegative_finite(err, s2i, "S2_init, "//trim(label)) ; call collect_error(error, err)
    call check_nonnegative_finite(err, n2m, "N2_mean, "//trim(label)) ; call collect_error(error, err)
    call check_nonnegative_finite(err, s2m, "S2_mean, "//trim(label)) ; call collect_error(error, err)
  enddo ; enddo ; enddo ; enddo
  deallocate(CS)
end subroutine test_column_finite

!> Very thin layers, such as those left when a layer collapses, do not produce NaNs or negative values.
subroutine test_column_thin_layers(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(Kappa_shear_CS), pointer :: CS
  integer, parameter :: nz = 8 ! The number of layers
  real :: h(nz), u(nz), v(nz), T(nz), S(nz) ! The column [various]
  real :: ka(nz+1), ta(nz+1), tk(nz+1), n2i(nz+1), s2i(nz+1), n2m(nz+1), s2m(nz+1) ! Results
  real :: thin(4) ! The thicknesses of the thinned layers [m]
  integer :: n

  allocate(CS) ; call set_default_CS(CS)
  thin = [1.0e-2, 1.0e-4, 1.0e-6, 1.0e-9]
  do n=1,4
    call linear_column(nz, 4.0, 0.02, 4.0e-6, h, u, v, T, S)
    h(4) = thin(n) ; h(6) = thin(n)
    call solve_column(nz, h, u, v, T, S, 900.0, CS, ka, ta, tk, n2i, s2i, n2m, s2m)
    call check_nonnegative_finite(err, ka, "kappa_avg, thin layers "//to_string(thin(n)))
    call collect_error(error, err)
    call check_nonnegative_finite(err, ta, "tke_avg, thin layers "//to_string(thin(n))) ; call collect_error(error, err)
    call check_nonnegative_finite(err, n2i, "N2_init, thin layers "//to_string(thin(n)))
    call collect_error(error, err)
    call check_nonnegative_finite(err, s2i, "S2_init, thin layers "//to_string(thin(n)))
    call collect_error(error, err)
  enddo
  deallocate(CS)
end subroutine test_column_thin_layers

!> Changing the iteration controls changes the solution only within the accuracy of the iteration: more
!! permitted iterations or a tighter tolerance give the same column to within a loose bound, and any control
!! setting still gives finite non-negative output.
subroutine test_column_iteration_controls(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(Kappa_shear_CS), pointer :: CS
  integer, parameter :: nz = 10 ! The number of layers
  real :: h(nz), u(nz), v(nz), T(nz), S(nz) ! The column [various]
  real :: ka(nz+1), ta(nz+1), tk(nz+1), n2i(nz+1), s2i(nz+1), n2m(nz+1), s2m(nz+1) ! The default results
  real :: kb(nz+1), tb(nz+1), tkb(nz+1) ! The results with another control setting
  real :: dev ! The fractional difference in the column integral of kappa [nondim]
  real :: dev_max(6) ! The largest acceptable fractional difference for each setting [nondim]
  real :: ksum(6) ! The column integral of kappa for each setting [m2 s-1]
  integer :: n

  allocate(CS) ; call set_default_CS(CS)
  call linear_column(nz, 4.0, 0.05, 1.0e-5, h, u, v, T, S)
  call solve_column(nz, h, u, v, T, S, 21600.0, CS, ka, ta, tk, n2i, s2i, n2m, s2m)
  call check(err, maxval(ka) > 0.0, more="the default case mixes") ; call collect_error(error, err)

  ! A single iteration (1) takes the whole 6 h time step at once, which is a crude approximation.  Raising the
  ! maximum number of iterations (2) or reducing the RiNo iterations (4) makes no difference here, and a
  ! tighter tolerance (3, 5 and 6) changes kappa by less than the default tolerance of 0.1 allows.
  dev_max = [0.5, 0.01, 0.15, 0.01, 0.15, 0.15]
  do n=1,6
    call set_default_CS(CS)
    select case (n)
      case (1) ; CS%max_KS_it = 1
      case (2) ; CS%max_KS_it = 40
      case (3) ; CS%kappa_tol_err = 1.0e-3
      case (4) ; CS%max_RiNo_it = 3
      case (5) ; CS%dKdQ_iteration_bug = .true. ; CS%kappa_tol_err = 1.0e-6
      case (6) ; CS%kappa_tol_err = 1.0e-6
    end select
    call solve_column(nz, h, u, v, T, S, 21600.0, CS, kb, tb, tkb, n2i, s2i, n2m, s2m)
    call check_nonnegative_finite(err, kb, "kappa, iteration setting "//to_string(n)) ; call collect_error(error, err)
    call check_nonnegative_finite(err, tb, "tke, iteration setting "//to_string(n)) ; call collect_error(error, err)
    ksum(n) = sum(kb)
    dev = abs(ksum(n) - sum(ka)) / sum(ka)
    call check_real(err, dev, 0.0, more="fractional change in summed kappa for iteration setting "//to_string(n), &
                    thr=dev_max(n))
    call collect_error(error, err)
  enddo
  ! With a tight tolerance the bug flag only changes the path of the Newton's method iteration and not its result.
  call check_real(err, ksum(5), ksum(6), more="the dKdQ bug flag does not change a tightly converged column", &
                  thr=1.0e-4*ksum(6))
  call collect_error(error, err)
  deallocate(CS)
end subroutine test_column_iteration_controls

!> Increasing the length-scale rescaling lz_rescale, which weakens the damping by nearby boundaries, cannot
!! reduce the diffusivity.
subroutine test_column_lz_rescale(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(Kappa_shear_CS), pointer :: CS
  integer, parameter :: nz = 10 ! The number of layers
  real :: h(nz), u(nz), v(nz), T(nz), S(nz) ! The column [various]
  real :: ka(nz+1), ta(nz+1), tk(nz+1), n2i(nz+1), s2i(nz+1), n2m(nz+1), s2m(nz+1) ! The reference results
  real :: kb(nz+1), tb(nz+1)  ! The results with a different rescaling
  integer :: K

  allocate(CS) ; call set_default_CS(CS)
  call linear_column(nz, 4.0, 0.02, 4.0e-6, h, u, v, T, S)
  call solve_column(nz, h, u, v, T, S, 900.0, CS, ka, ta, tk, n2i, s2i, n2m, s2m)
  CS%lz_rescale = 3.0
  call solve_column(nz, h, u, v, T, S, 900.0, CS, kb, tb, tk, n2i, s2i, n2m, s2m)
  call check(err, maxval(kb) >= maxval(ka), more="max kappa with lz_rescale = 3 ("//to_string(maxval(kb))// &
             ") is at least the value for 1 ("//to_string(maxval(ka))//")")
  call collect_error(error, err)
  call check(err, sum(kb) >= sum(ka), more="summed kappa with lz_rescale = 3 ("//to_string(sum(kb))// &
             ") is at least the value for 1 ("//to_string(sum(ka))//")")
  call collect_error(error, err)
  deallocate(CS)
end subroutine test_column_lz_rescale

end module MOM_kappa_shear_tests
