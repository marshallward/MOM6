! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the lateral diffusion of tracers along layers, and of the epipycnal diffusion between the mixed layers
!! and the interior.
!!
!! The tests run on the shared grid of the test fixture, which a driver sets to an 8 x 6 x 5 Cartesian grid with
!! 100 km cells and 4 halo points.  As in the model, the grid is periodic in x and has walls to the north and
!! south, where the land beyond the walls has no thickness, so the flux through a wall is zero.
!!
!! The diffusion along layers is an explicit step of
!!   T(i) += Kh dt / dx**2 * (T(i-1) + T(i+1) - 2 T(i)),
!! which for a cosine mode of the tracer that fits the periodic domain, or the cell-centered cosine mode that
!! has no flux through the walls, multiplies the mode by 1 - r * 4 sin(k dx / 2)**2, with the diffusion number
!! r = Kh dt / dx**2.  The tests use this to find the diffusivity that the code applied at the u-points and at the
!! v-points, to check the way that the background diffusivity, the Eady-based diffusivity, MEKE, the resolution
!! function, the passivity and the limits combine, and to check the iterations that keep the diffusion stable.
!! The flux form conserves the content of the tracer, the sum of its concentration times the volume of each cell,
!! decreases its variance, and leaves a uniform tracer unchanged.  The epipycnal diffusion that mixes layers of
!! the same density between neighboring columns has no simple solution, so it is tested for these properties.
!! The diffusivities and the results are in MKS units, so a run with dimensional rescaling tests dimensional
!! consistency.
module MOM_tracer_hor_diff_tests

use MOM_CVMix_KPP, only : KPP_CS
use MOM_diabatic_driver, only : diabatic_CS
use MOM_diag_mediator, only : enable_averaging, disable_averaging
use MOM_EOS, only : EOS_type, EOS_init
use MOM_lateral_mixing_coeffs, only : VarMix_CS
use MOM_MEKE_types, only : MEKE_type
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real
use MOM_tracer_hor_diff, only : tracer_hordiff, tracer_hor_diff_init, tracer_hor_diff_end, tracer_hor_diff_CS
use MOM_tracer_registry, only : tracer_registry_type, tracer_registry_init, register_tracer, tracer_registry_end
use MOM_variables, only : thermo_var_ptrs, vertvisc_type
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, collect_diag_tests, collect_diag_ebt_tests, collect_diag_const_tests

real, parameter :: pi = 4.0 * atan(1.0) !< The ratio of the circumference of a circle to its diameter [nondim]
real, parameter :: dt_s = 3000.0   !< The time step of the tests [s]
real, parameter :: h0_m = 200.0    !< The thickness of the layers [m]
real, parameter :: base = 3.0      !< The mean concentration of the modes that are diffused [conc]
real, parameter :: amp = 2.0       !< The amplitude of the modes that are diffused [conc]
integer, parameter :: n_scen = 10  !< The number of scenarios of diffusivity that are tested

!> The model state that a test uses
type :: hd_state
  type(tracer_registry_type), pointer :: Reg => NULL() !< The tracer registry
  type(tracer_hor_diff_CS), pointer :: CS => NULL()    !< The diffusion control structure
  type(diabatic_CS), pointer :: diabatic => NULL()     !< No diabatic control structure, except for the
                                                       !! boundary diffusion
  type(KPP_CS), pointer :: KPP => NULL()               !< The KPP control structure that the boundary diffusion
                                                       !! needs as a boundary layer scheme
  type(EOS_type) :: EOS                    !< The equation of state
  type(thermo_var_ptrs) :: tv              !< The thermodynamic state
  type(MEKE_type) :: MEKE                  !< The MEKE fields
  type(VarMix_CS) :: VarMix                !< The variable mixing coefficients
  type(vertvisc_type) :: visc              !< The vertical viscosities, which are not used
  real, allocatable :: t1(:,:,:)           !< The first tracer [conc]
  real, allocatable :: t2(:,:,:)           !< The second tracer [conc]
  real, allocatable :: h(:,:,:)            !< The layer thicknesses [H ~> m or kg m-2]
  real, allocatable :: T(:,:,:)            !< The temperature [C ~> degC]
  real, allocatable :: S(:,:,:)            !< The salinity [S ~> ppt]
  real, allocatable :: dfx(:,:,:)          !< The zonal diffusive flux of the first tracer [conc H L2 T-1]
  real, allocatable :: dfy(:,:,:)          !< The meridional diffusive flux of the first tracer [conc H L2 T-1]
  real, allocatable :: dfx2(:,:)           !< The vertical sum of dfx [conc H L2 T-1]
  real, allocatable :: dfy2(:,:)           !< The vertical sum of dfy [conc H L2 T-1]
  real :: dt                               !< The time step [T ~> s]
  real :: dx_m                             !< The grid spacing [m]
  integer :: ni                            !< The number of cells across the domain in x
  integer :: nj                            !< The number of cells across the domain in y
end type hd_state

contains

!> Collect the tests of the tracer diffusion
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("no diffusivity, init and end", test_off), &
    new_unittest("uniform tracers are unchanged, and content is conserved", test_conservation), &
    new_unittest("modes decay at the rate of the explicit step", test_decay), &
    new_unittest("land faces block the flux", test_land), &
    new_unittest("diffusive CFL limits and iterations", test_cfl), &
    new_unittest("diffusivities from the variable mixing", test_varmix), &
    new_unittest("diffusive fluxes give the change in content", test_fluxes), &
    new_unittest("diffusion with prescribed diffusivities of an offline run", test_offline), &
    new_unittest("debugging output does not change results", test_debug), &
    new_unittest("epipycnal diffusion conserves content and makes no new extrema", test_epipycnal), &
    new_unittest("epipycnal diffusion options", test_epipycnal_options), &
    new_unittest("neutral diffusion of flat neutral surfaces is diffusion along layers", test_neutral), &
    new_unittest("horizontal boundary diffusion conserves content and follows the vertical structure", test_hbd) ]
end subroutine collect_tests

!> Collect the test of the diagnostics with the structure function of the diffusivity at full depth
subroutine collect_diag_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("diagnostics do not change the diffusion, full depth structure", test_diagnostics_full) ]
end subroutine collect_diag_tests

!> Collect the test of the diagnostics with the equivalent barotropic structure of the diffusivity
subroutine collect_diag_ebt_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("diagnostics do not change the diffusion, EBT structure", test_diagnostics_ebt) ]
end subroutine collect_diag_ebt_tests

!> Collect the test of the diagnostics of a constant diffusivity that is limited by the diffusive CFL number
subroutine collect_diag_const_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("diagnostics of a limited constant diffusivity do not change the diffusion", &
                         test_diagnostics_constant) ]
end subroutine collect_diag_const_tests

! ----------------------------------------------------------------------------------------------------------------
!  Helpers
! ----------------------------------------------------------------------------------------------------------------

!> The text of a real number
function real_str(x) result(s)
  real, intent(in) :: x !< The number
  character(len=:), allocatable :: s !< Its text
  character(len=40) :: buf

  write(buf, '(es24.16)') x
  s = trim(adjustl(buf))
end function real_str

!> Allocate the state, initialize the diffusion from the parameters of the fixture and register the tracers.
subroutine begin_case(fx, st, lines, ntr, flux_diags, hbd)
  type(test_fixture_type), target, intent(inout) :: fx  !< The model setup
  type(hd_state), target,  intent(inout) :: st  !< The state, which is allocated here
  character(len=*),        intent(in)    :: lines(:) !< Lines of MOM_input text
  integer,                 intent(in)    :: ntr !< The number of tracers, 1 or 2
  logical,       optional, intent(in)    :: flux_diags !< If true, the first tracer has diffusive flux arrays
  logical,       optional, intent(in)    :: hbd !< If true, give the module a boundary layer scheme, as
                                                !! the horizontal boundary diffusion needs
  ! Local variables
  real, pointer :: p_dfx(:,:,:), p_dfy(:,:,:), p_dfx2(:,:), p_dfy2(:,:) ! Pointers to the flux arrays [conc H L2 T-1]
  integer :: isd, ied, jsd, jed, IsdB, IedB, JsdB, JedB, nz

  call test_fixture_init(fx, "tracer_hor_diff", lines)
  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed ; nz = fx%GV%ke
  IsdB = fx%G%IsdB ; IedB = fx%G%IedB ; JsdB = fx%G%JsdB ; JedB = fx%G%JedB
  allocate(st%t1(isd:ied,jsd:jed,nz), source=1.0)
  allocate(st%t2(isd:ied,jsd:jed,nz), source=2.0)
  allocate(st%h(isd:ied,jsd:jed,nz), source=0.0)
  allocate(st%dfx(IsdB:IedB,jsd:jed,nz), source=0.0)
  allocate(st%dfy(isd:ied,JsdB:JedB,nz), source=0.0)
  allocate(st%dfx2(IsdB:IedB,jsd:jed), source=0.0)
  allocate(st%dfy2(isd:ied,JsdB:JedB), source=0.0)
  st%dt = dt_s * fx%US%s_to_T
  st%dx_m = fx%US%L_to_m * fx%G%dxT(fx%G%isc, fx%G%jsc)
  st%ni = fx%G%iec - fx%G%isc + 1 ; st%nj = fx%G%jec - fx%G%jsc + 1
  st%VarMix%use_variable_mixing = .false. ; st%VarMix%Resoln_scaled_KhTr = .false.
  call EOS_init(fx%PF, st%EOS, fx%US)
  call tracer_registry_init(fx%PF, st%Reg)
  if (present(hbd)) then ; if (hbd) then
    allocate(st%diabatic) ; allocate(st%KPP)
    st%diabatic%KPP_CSp => st%KPP
  endif ; endif
  call tracer_hor_diff_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, st%EOS, st%diabatic, st%CS)
  if (present(flux_diags)) then ; if (flux_diags) then
    p_dfx => st%dfx ; p_dfy => st%dfy ; p_dfx2 => st%dfx2 ; p_dfy2 => st%dfy2
    call register_tracer(st%t1, st%Reg, fx%PF, fx%G%HI, fx%GV, name='T1', df_x=p_dfx, df_y=p_dfy, &
                         df_2d_x=p_dfx2, df_2d_y=p_dfy2)
  else
    call register_tracer(st%t1, st%Reg, fx%PF, fx%G%HI, fx%GV, name='T1')
  endif ; else
    call register_tracer(st%t1, st%Reg, fx%PF, fx%G%HI, fx%GV, name='T1')
  endif
  if (ntr > 1) call register_tracer(st%t2, st%Reg, fx%PF, fx%G%HI, fx%GV, name='T2')
  call set_thickness(fx, st, 0.0)
end subroutine begin_case

!> Release everything that begin_case set up
subroutine end_case(fx, st)
  type(test_fixture_type), intent(inout) :: fx  !< The model setup
  type(hd_state),          intent(inout) :: st  !< The state

  call tracer_hor_diff_end(st%CS)
  call tracer_registry_end(st%Reg)
  if (associated(st%KPP)) deallocate(st%KPP)
  if (associated(st%diabatic)) deallocate(st%diabatic)
  call test_fixture_end(fx)
  deallocate(st%t1, st%t2, st%h, st%dfx, st%dfy, st%dfx2, st%dfy2)
  if (allocated(st%T)) deallocate(st%T, st%S)
  if (allocated(st%MEKE%Kh)) deallocate(st%MEKE%Kh)
  call end_varmix(st)
end subroutine end_case

!> Release the arrays of the variable mixing, if there are any
subroutine end_varmix(st)
  type(hd_state), intent(inout) :: st  !< The state

  if (allocated(st%VarMix%L2u)) deallocate(st%VarMix%L2u, st%VarMix%SN_u, st%VarMix%L2v, st%VarMix%SN_v)
  if (allocated(st%VarMix%Res_fn_h)) deallocate(st%VarMix%Res_fn_h)
  if (allocated(st%VarMix%Rd_dx_h)) deallocate(st%VarMix%Rd_dx_h)
  if (allocated(st%VarMix%khtr_struct)) deallocate(st%VarMix%khtr_struct)
  if (allocated(st%VarMix%ebt_struct)) deallocate(st%VarMix%ebt_struct)
end subroutine end_varmix

!> Set the thicknesses, which are zero on the land beyond the walls to the north and south, to values that vary
!! around the domain by the fraction amp_h of 200 m
subroutine set_thickness(fx, st, amp_h)
  type(test_fixture_type), intent(in)    :: fx  !< The model setup
  type(hd_state),          intent(inout) :: st  !< The state
  real,                    intent(in)    :: amp_h !< The fractional variation of the thickness [nondim]
  integer :: i, j, k, iw

  do k=1,fx%GV%ke ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    iw = fx%G%isc + modulo(i - fx%G%isc, st%ni)
    if ((j >= fx%G%jsc) .and. (j <= fx%G%jec)) then
      st%h(i,j,k) = (h0_m * fx%GV%m_to_H) * (1.0 + amp_h*sin(2.0*pi*real(iw - fx%G%isc)/real(st%ni) + real(j + k)))
    else
      st%h(i,j,k) = 0.0
    endif
  enddo ; enddo ; enddo
end subroutine set_thickness

!> Fill a tracer with the profile that is selected, and the periodic halos in x and the nearest values in y.
!! The profiles are 1 for a uniform tracer, 2 for the cosine mode in x, 3 for the cell-centered cosine mode of
!! the domain with walls in y, which both have a mean of base and amplitude amp, and 4 for a smooth profile that
!! varies in both directions and with depth.
subroutine set_tracer(fx, st, tr, profile)
  type(test_fixture_type), intent(in)    :: fx  !< The model setup
  type(hd_state),          intent(in)    :: st  !< The state
  real,                    intent(inout) :: tr(fx%G%isd:,fx%G%jsd:,:) !< The tracer [conc]
  integer,                 intent(in)    :: profile !< The profile to set
  integer :: i, j, k, iw, jc

  do k=1,fx%GV%ke ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    iw = modulo(i - fx%G%isc, st%ni) ; jc = min(max(j - fx%G%jsc, 0), st%nj - 1)
    select case (profile)
      case (1) ; tr(i,j,k) = base
      case (2) ; tr(i,j,k) = base + amp*cos(2.0*pi*(real(iw) + 0.5)/real(st%ni))
      case (3) ; tr(i,j,k) = base + amp*cos(pi*(real(jc) + 0.5)/real(st%nj))
      case default
        tr(i,j,k) = 1.0 + 0.5*sin(2.0*pi*(real(iw) + 0.5)/real(st%ni)) * cos(pi*(real(jc) + 0.5)/real(st%nj)) + &
                    0.1*real(k) + 0.2*cos(4.0*pi*(real(iw) + 0.5)/real(st%ni)) * sin(2.0*pi*real(jc)/real(st%nj))
    end select
  enddo ; enddo ; enddo
end subroutine set_tracer

!> The content of a tracer in the computational domain, the sum of the concentration times the volume of each cell
!! in all the layers [conc H L2 ~> conc m3 or conc kg]
real function content(fx, st, tr)
  type(test_fixture_type), intent(in) :: fx  !< The model setup
  type(hd_state),          intent(in) :: st  !< The state
  real,                    intent(in) :: tr(fx%G%isd:,fx%G%jsd:,:) !< The tracer [conc]
  integer :: i, j, k

  content = 0.0
  do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    content = content + (fx%G%areaT(i,j) * st%h(i,j,k)) * tr(i,j,k)
  enddo ; enddo ; enddo
end function content

!> The variance-like measure of a tracer, the sum of the volume of each cell times the square of the concentration
!! [conc2 H L2 ~> conc2 m3 or conc2 kg]
real function square_content(fx, st, tr)
  type(test_fixture_type), intent(in) :: fx  !< The model setup
  type(hd_state),          intent(in) :: st  !< The state
  real,                    intent(in) :: tr(fx%G%isd:,fx%G%jsd:,:) !< The tracer [conc]
  integer :: i, j, k

  square_content = 0.0
  do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    square_content = square_content + (fx%G%areaT(i,j) * st%h(i,j,k)) * tr(i,j,k)**2
  enddo ; enddo ; enddo
end function square_content

!> The largest difference between two tracers in the computational domain
real function max_diff(fx, a, b)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  real,                    intent(in) :: a(fx%G%isd:,fx%G%jsd:,:) !< One tracer [conc]
  real,                    intent(in) :: b(fx%G%isd:,fx%G%jsd:,:) !< The other tracer [conc]
  integer :: i, j, k

  max_diff = 0.0
  do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    max_diff = max(max_diff, abs(a(i,j,k) - b(i,j,k)))
  enddo ; enddo ; enddo
end function max_diff

!> The largest difference between a tracer and the cosine mode, which has decayed to the factor f of its amplitude
real function mode_error(fx, st, tr, profile, f)
  type(test_fixture_type), intent(in) :: fx  !< The model setup
  type(hd_state),          intent(in) :: st  !< The state
  real,                    intent(in) :: tr(fx%G%isd:,fx%G%jsd:,:) !< The tracer [conc]
  integer,                 intent(in) :: profile !< The profile of the mode, 2 or 3
  real,                    intent(in) :: f   !< The factor by which the amplitude of the mode has changed [nondim]
  real, allocatable :: t0(:,:,:) ! The original mode [conc]

  allocate(t0(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,fx%GV%ke))
  call set_tracer(fx, st, t0, profile)
  t0(:,:,:) = base + f*(t0(:,:,:) - base)
  mode_error = max_diff(fx, tr, t0)
  deallocate(t0)
end function mode_error

!> The factor by which the diffusion multiplies the cosine mode in x, in one explicit step with the diffusion number
!! r, which is 1 - r (2 - 2 cos(2 pi / ni))
real function factor_x(st, r)
  type(hd_state), intent(in) :: st !< The state
  real,           intent(in) :: r  !< The diffusion number Kh dt / dx**2 [nondim]

  factor_x = 1.0 - r * (2.0 - 2.0*cos(2.0*pi/real(st%ni)))
end function factor_x

!> The factor by which the diffusion multiplies the cosine mode in y that has no flux through the walls, in one
!! explicit step with the diffusion number r, which is 1 - r (2 - 2 cos(pi / nj))
real function factor_y(st, r)
  type(hd_state), intent(in) :: st !< The state
  real,           intent(in) :: r  !< The diffusion number Kh dt / dx**2 [nondim]

  factor_y = 1.0 - r * (2.0 - 2.0*cos(pi/real(st%nj)))
end function factor_y

!> Diffuse the tracers in the state
subroutine diffuse(fx, st)
  type(test_fixture_type), intent(inout) :: fx  !< The model setup
  type(hd_state),          intent(inout) :: st  !< The state

  call tracer_hordiff(st%h, st%dt, st%MEKE, st%VarMix, st%visc, fx%G, fx%GV, fx%US, st%CS, st%Reg, st%tv)
end subroutine diffuse

!> The diffusion number of a diffusivity in m2 s-1
real function r_of(st, Kh)
  type(hd_state), intent(in) :: st !< The state
  real,           intent(in) :: Kh !< The diffusivity [m2 s-1]

  r_of = (Kh * dt_s) / st%dx_m**2
end function r_of

!> Allocate the variable mixing arrays of the state and set them to a diffusivity from the Eady growth rate that is
!! 1e5 m2 s-1 times the Eady coefficient at the zonal faces and twice that at the meridional faces, a resolution
!! function of 0.5 and the ratio of the deformation radius to the grid spacing rd_dx.
subroutine set_varmix(fx, st, rd_dx, resoln, struct)
  type(test_fixture_type), intent(in)    :: fx  !< The model setup
  type(hd_state),          intent(inout) :: st  !< The state
  real,                    intent(in)    :: rd_dx !< The ratio of the deformation radius to the grid spacing [nondim]
  logical,                 intent(in)    :: resoln !< If true, scale the diffusivity with the resolution function
  real,          optional, intent(in)    :: struct !< If present, the vertical structure function of the
                                                !! diffusivity, which is uniform with this value [nondim]
  integer :: isd, ied, jsd, jed, IsdB, IedB, JsdB, JedB

  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed
  IsdB = fx%G%IsdB ; IedB = fx%G%IedB ; JsdB = fx%G%JsdB ; JedB = fx%G%JedB
  call end_varmix(st)
  st%VarMix%use_variable_mixing = .true. ; st%VarMix%Resoln_scaled_KhTr = resoln
  allocate(st%VarMix%L2u(IsdB:IedB,jsd:jed), source=1.0e10*fx%US%m_to_L**2)
  allocate(st%VarMix%SN_u(IsdB:IedB,jsd:jed), source=1.0e-5*fx%US%T_to_s)
  allocate(st%VarMix%L2v(isd:ied,JsdB:JedB), source=2.0e10*fx%US%m_to_L**2)
  allocate(st%VarMix%SN_v(isd:ied,JsdB:JedB), source=1.0e-5*fx%US%T_to_s)
  allocate(st%VarMix%Res_fn_h(isd:ied,jsd:jed), source=0.5)
  allocate(st%VarMix%Rd_dx_h(isd:ied,jsd:jed), source=rd_dx)
  if (present(struct)) then
    allocate(st%VarMix%khtr_struct(isd:ied,jsd:jed,fx%GV%ke), source=struct)
    allocate(st%VarMix%ebt_struct(isd:ied,jsd:jed,fx%GV%ke), source=struct)
  endif
end subroutine set_varmix

! ----------------------------------------------------------------------------------------------------------------
!  Tests
! ----------------------------------------------------------------------------------------------------------------

!> With no diffusivity the tracers do not change, the first initialization of the module stays, and ending it
!! deallocates the control structure.
subroutine test_off(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(hd_state), target :: st
  type(tracer_hor_diff_CS), pointer :: CS2 ! A second pointer to the control structure
  real, allocatable :: t0(:,:,:) ! The tracer before the diffusion [conc]

  call begin_case(fx, st, [character(len=40) :: 'KHTR = 0.0'], 2)
  call check(error, associated(st%CS), .true., more="the control structure is allocated")
  CS2 => st%CS
  call tracer_hor_diff_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, st%EOS, st%diabatic, st%CS)
  call check(error, associated(st%CS, CS2), .true., more="a second init keeps the control structure")
  call set_thickness(fx, st, 0.1)
  call set_tracer(fx, st, st%t1, 4)
  allocate(t0, source=st%t1)
  call diffuse(fx, st)
  call check_real(error, max_diff(fx, st%t1, t0), 0.0, thr=0.0, more="no diffusivity leaves the tracer as it was")
  call end_case(fx, st)
  call check(error, associated(st%CS), .false., more="ending the module deallocates the control structure")
end subroutine test_off

!> A uniform tracer is exactly unchanged, because the differences between cells are zero, and the diffusion of a
!! tracer with variations conserves the content, the sum of the volume times the concentration, as the flux between
!! two cells is the same for both.  It also lowers the sum of the volume times the squared concentration, since
!! the diffusion smooths the tracer, by the amount of the sum of the squared differences times the face
!! coefficients, which is positive.
subroutine test_conservation(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(hd_state), target :: st
  real, allocatable :: t0(:,:,:) ! The tracer before the diffusion [conc]
  real :: c0, q0 ! The content and the square content before the diffusion [various]

  call begin_case(fx, st, [character(len=40) :: 'KHTR = '//real_str(0.15*(1.0e10/dt_s))], 2)
  call set_thickness(fx, st, 0.3)
  call set_tracer(fx, st, st%t1, 1)
  call set_tracer(fx, st, st%t2, 4)
  allocate(t0, source=st%t2)
  c0 = content(fx, st, st%t2) ; q0 = square_content(fx, st, st%t2)
  call diffuse(fx, st)
  call check_real(error, maxval(abs(st%t1(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:) - base)), 0.0, thr=0.0, &
                  more="a uniform tracer is unchanged by diffusion")
  call check_real(error, content(fx, st, st%t2), c0, thr=1.0e-12, rel=.true., more="content is conserved")
  call check(error, max_diff(fx, st%t2, t0) > 1.0e-3, .true., more="a tracer with variations is changed")
  call check(error, square_content(fx, st, st%t2) < q0, .true., more="the diffusion lowers the variance")
  ! Concentrations that are smaller than the underflow concentration are set to zero, those that are not are kept.
  st%Reg%Tr(1)%conc_underflow = 1.0e-8
  st%t1(:,:,1:2) = 1.0e-9 ; st%t1(:,:,3:5) = 5.0e-8
  call diffuse(fx, st)
  call check_real(error, maxval(abs(st%t1(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,1:2))), 0.0, thr=0.0, &
                  more="small concentrations are set to zero")
  call check_real(error, minval(st%t1(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,3:5)), 5.0e-8, thr=1.0e-20, &
                  more="larger concentrations are kept")
  call end_case(fx, st)
end subroutine test_conservation

!> A cosine mode of the tracer in x, and a cosine mode in y that has no flux through the walls, are multiplied by
!! 1 - r (4 sin(k dx / 2)**2) in one step, with the diffusion number r of the diffusivity, and the mode in the
!! other direction does not affect that of the first.  The mode in x is the first tracer and that in y is the second.
subroutine test_decay(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(hd_state), target :: st
  real, parameter :: Kh = 2.0e5 ! The diffusivity [m2 s-1]
  real :: r ! The diffusion number [nondim]

  call begin_case(fx, st, [character(len=40) :: 'KHTR = '//real_str(Kh)], 2)
  r = r_of(st, Kh)
  call set_thickness(fx, st, 0.0)
  call set_tracer(fx, st, st%t1, 2) ; call set_tracer(fx, st, st%t2, 3)
  call diffuse(fx, st)
  call check_real(error, mode_error(fx, st, st%t1, 2, factor_x(st, r)), 0.0, thr=1.0e-12, &
                  more="the zonal mode decays at the rate of the explicit step")
  call check_real(error, mode_error(fx, st, st%t2, 3, factor_y(st, r)), 0.0, thr=1.0e-12, &
                  more="the meridional mode decays at the rate of the explicit step")
  call end_case(fx, st)
end subroutine test_decay

!> The flux through the walls is zero, because the land beyond them has no thickness, even if the tracer on the
!! land is very different, so the mode in y that has no flux through the walls is the same as it would be with
!! tracer values on the land that copy those of the ocean.
subroutine test_land(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(hd_state), target :: st
  real, parameter :: Kh = 2.0e5 ! The diffusivity [m2 s-1]
  integer :: j

  call begin_case(fx, st, [character(len=40) :: 'KHTR = '//real_str(Kh)], 2)
  call set_tracer(fx, st, st%t2, 3)
  do j=fx%G%jsd,fx%G%jsc-1 ; st%t2(:,j,:) = 1.0e3 ; enddo
  do j=fx%G%jec+1,fx%G%jed ; st%t2(:,j,:) = -1.0e3 ; enddo
  call diffuse(fx, st)
  call check_real(error, mode_error(fx, st, st%t2, 3, factor_y(st, r_of(st, Kh))), 0.0, thr=1.0e-12, &
                  more="land beyond the walls does not exchange tracer with the ocean")
  call end_case(fx, st)
end subroutine test_land

!> The number of iterations that the diffusion takes, each with a fraction of the diffusivity, follows the diffusive
!! CFL number 2 (khdt_x(I-1) + khdt_x(I) + khdt_y(J-1) + khdt_y(J)) / area = 8 r for the diffusivity here, which
!! gives ceil(8 r) iterations, and the step is the product of the factors of the iterations.  When the diffusivity
!! is limited to a CFL number of C by MAX_TR_DIFFUSION_CFL, face coefficients are limited to C / 8 times the area of
!! the cell, which is a diffusion number of C / 8, and the iterations are the next integer above C if it is checked.
subroutine test_cfl(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(hd_state), target :: st
  real, parameter :: Kh = 1.2e5 ! The diffusivity [m2 s-1], which is a diffusion number of 0.036
  real :: r ! The diffusion number [nondim]

  ! A diffusion number of 0.4 gives a CFL number of 3.2, so 4 iterations of a diffusion number of 0.1
  call begin_case(fx, st, [character(len=60) :: 'KHTR = '//real_str(0.4*(1.0e10/dt_s)), &
                           'CHECK_DIFFUSIVE_CFL = True'], 2)
  call set_tracer(fx, st, st%t1, 2) ; call set_tracer(fx, st, st%t2, 3)
  call diffuse(fx, st)
  call check_real(error, mode_error(fx, st, st%t1, 2, factor_x(st, 0.1)**4), 0.0, thr=1.0e-12, &
                  more="a CFL number of 3.2 takes 4 iterations in x")
  call check_real(error, mode_error(fx, st, st%t2, 3, factor_y(st, 0.1)**4), 0.0, thr=1.0e-12, &
                  more="a CFL number of 3.2 takes 4 iterations in y")
  call end_case(fx, st)

  ! Without a check, the diffusivity is unlimited and there is a single step
  call begin_case(fx, st, [character(len=60) :: 'KHTR = '//real_str(0.4*(1.0e10/dt_s))], 1)
  call set_tracer(fx, st, st%t1, 2)
  call diffuse(fx, st)
  call check_real(error, mode_error(fx, st, st%t1, 2, factor_x(st, 0.4)), 0.0, thr=1.0e-12, &
                  more="with no check there is a single step")
  call end_case(fx, st)

  ! A limit of a CFL number of 0.5 limits the diffusion number to 0.0625 and takes one iteration
  call begin_case(fx, st, [character(len=60) :: 'KHTR = '//real_str(0.4*(1.0e10/dt_s)), &
                           'MAX_TR_DIFFUSION_CFL = 0.5'], 2)
  call set_tracer(fx, st, st%t1, 2) ; call set_tracer(fx, st, st%t2, 3)
  call diffuse(fx, st)
  call check_real(error, mode_error(fx, st, st%t1, 2, factor_x(st, 0.0625)), 0.0, thr=1.0e-12, &
                  more="a limit of CFL 0.5 limits the zonal diffusion number to 0.0625")
  call check_real(error, mode_error(fx, st, st%t2, 3, factor_y(st, 0.0625)), 0.0, thr=1.0e-12, &
                  more="a limit of CFL 0.5 limits the meridional diffusion number to 0.0625")
  call end_case(fx, st)

  ! A limit of a CFL number of 1.5 limits the diffusion number to 0.1875 and takes 2 iterations
  call begin_case(fx, st, [character(len=60) :: 'KHTR = '//real_str(0.4*(1.0e10/dt_s)), &
                           'MAX_TR_DIFFUSION_CFL = 1.5', 'CHECK_DIFFUSIVE_CFL = True'], 2)
  call set_tracer(fx, st, st%t1, 2) ; call set_tracer(fx, st, st%t2, 3)
  call diffuse(fx, st)
  r = 0.1875 / 2.0
  call check_real(error, mode_error(fx, st, st%t1, 2, factor_x(st, r)**2), 0.0, thr=1.0e-12, &
                  more="a limit of CFL 1.5 takes 2 iterations in x")
  call check_real(error, mode_error(fx, st, st%t2, 3, factor_y(st, r)**2), 0.0, thr=1.0e-12, &
                  more="a limit of CFL 1.5 takes 2 iterations in y")
  call end_case(fx, st)

  ! A limit that is above the diffusion that is asked for changes nothing
  call begin_case(fx, st, [character(len=60) :: 'KHTR = '//real_str(Kh), 'MAX_TR_DIFFUSION_CFL = 1.5'], 1)
  call set_tracer(fx, st, st%t1, 2)
  call diffuse(fx, st)
  call check_real(error, mode_error(fx, st, st%t1, 2, factor_x(st, 0.5*r_of(st, Kh))**2), 0.0, thr=1.0e-12, &
                  more="a limit that is not reached does not limit the diffusion, but sets 2 iterations")
  call end_case(fx, st)
end subroutine test_cfl

!> The diffusivities from the variable mixing at the faces are the sum of the background, the Eady growth rate based
!! (KHTR_SLOPE_CFF times the length scale squared times the stratification and slope), and the MEKE terms, limited
!! at the top by KHTR_MAX, scaled by the resolution function, limited at the bottom by KHTR_MIN, and then scaled by
!! the passivity, which is the larger of the minimum and the coefficient times the ratio of the deformation radius to
!! the grid spacing, and limited again.  The length scale squared times the growth rate is 1e5 m2 s-1 at zonal faces
!! and 2e5 m2 s-1 at meridional faces, the MEKE term is 0.5 * sqrt(4e4 * 4e4) = 2e4 m2 s-1, and the resolution
!! function is 0.5.  Each scenario gives the diffusivities that these formulas give, which the decay of a mode in x
!! and a mode in y show.
subroutine test_varmix(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(hd_state), target :: st
  character(len=40) :: lines(n_scen,4) ! The parameters of the scenarios
  logical :: meke(n_scen), resoln(n_scen) ! True if the scenario uses MEKE or the resolution function
  real :: rd_dx(n_scen) ! The ratio of the deformation radius to the grid spacing [nondim]
  real :: Khu(n_scen), Khv(n_scen) ! The expected diffusivities at the zonal and meridional faces [m2 s-1]
  integer :: n

  lines(:,:) = 'KHTR_PASSIVITY_MIN = 0.5'
  meke(:) = .false. ; resoln(:) = .false. ; rd_dx(:) = 0.4
  ! 1: the background 1e5 and the Eady term 1e5 at u and 2e5 at v
  lines(1,1) = 'KHTR = 1.0e5' ; lines(1,2) = 'KHTR_SLOPE_CFF = 1.0' ; Khu(1) = 2.0e5 ; Khv(1) = 3.0e5
  ! 2: with MEKE, which adds 2e4
  lines(2,1) = 'KHTR = 1.0e5' ; lines(2,2) = 'KHTR_SLOPE_CFF = 1.0' ; meke(2) = .true. ; Khu(2) = 2.2e5 ; Khv(2) = 3.2e5
  ! 3: limited by a maximum of 2.5e5, which only affects v
  lines(3,1) = 'KHTR = 1.0e5' ; lines(3,2) = 'KHTR_SLOPE_CFF = 1.0' ; lines(3,3) = 'KHTR_MAX = 2.5e5'
  Khu(3) = 2.0e5 ; Khv(3) = 2.5e5
  ! 4: scaled by the resolution function of 0.5
  lines(4,1) = 'KHTR = 2.0e5' ; resoln(4) = .true. ; Khu(4) = 1.0e5 ; Khv(4) = 1.0e5
  ! 5: raised to a minimum of 3e5
  lines(5,1) = 'KHTR = 1.0e5' ; lines(5,3) = 'KHTR_MIN = 3.0e5' ; Khu(5) = 3.0e5 ; Khv(5) = 3.0e5
  ! 6: scaled by the passivity, which is the larger of 0.5 and 2 * 0.4
  lines(6,1) = 'KHTR = 1.0e5' ; lines(6,3) = 'KHTR_PASSIVITY_COEFF = 2.0' ; Khu(6) = 8.0e4 ; Khv(6) = 8.0e4
  ! 7: limited at 7e4 before the passivity and again after it, which gives 5.6e4
  lines(7,1) = 'KHTR = 1.0e5' ; lines(7,3) = 'KHTR_PASSIVITY_COEFF = 2.0' ; lines(7,4) = 'KHTR_MAX = 7.0e4'
  Khu(7) = 5.6e4 ; Khv(7) = 5.6e4
  ! 8: scaled by the passivity, which is the minimum of 0.5 as 2 * 0.1 is smaller
  lines(8,1) = 'KHTR = 1.0e5' ; lines(8,3) = 'KHTR_PASSIVITY_COEFF = 2.0' ; rd_dx(8) = 0.1
  Khu(8) = 5.0e4 ; Khv(8) = 5.0e4
  ! 9: only the Eady term
  lines(9,1) = 'KHTR = 0.0' ; lines(9,2) = 'KHTR_SLOPE_CFF = 1.0' ; Khu(9) = 1.0e5 ; Khv(9) = 2.0e5
  ! 10: the Eady term is raised at u to a minimum of 2.5e5
  lines(10,1) = 'KHTR = 1.0e5' ; lines(10,2) = 'KHTR_SLOPE_CFF = 1.0' ; lines(10,3) = 'KHTR_MIN = 2.5e5'
  Khu(10) = 2.5e5 ; Khv(10) = 3.0e5

  do n=1,n_scen
    call begin_case(fx, st, lines(n,:), 2)
    call set_varmix(fx, st, rd_dx(n), resoln(n))
    if (meke(n)) then
      allocate(st%MEKE%Kh(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=4.0e4*fx%US%m_to_L**2*fx%US%T_to_s)
      st%MEKE%KhTr_fac = 0.5
    endif
    call set_tracer(fx, st, st%t1, 2) ; call set_tracer(fx, st, st%t2, 3)
    call diffuse(fx, st)
    call check_real(error, mode_error(fx, st, st%t1, 2, factor_x(st, r_of(st, Khu(n)))), 0.0, thr=1.0e-12, &
                    more="zonal diffusivity of scenario "//char(48 + n/10)//char(48 + modulo(n,10)))
    call check_real(error, mode_error(fx, st, st%t2, 3, factor_y(st, r_of(st, Khv(n)))), 0.0, thr=1.0e-12, &
                    more="meridional diffusivity of scenario "//char(48 + n/10)//char(48 + modulo(n,10)))
    call end_case(fx, st)
  enddo
end subroutine test_varmix

!> The diffusive fluxes that are diagnosed give the change of the content of each cell, A h dT = dt (the flux
!! convergence), for several iterations and for thicknesses that vary, and the vertically integrated fluxes are the
!! sums of the fluxes in the layers.
subroutine test_fluxes(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(hd_state), target :: st
  real, allocatable :: t0(:,:,:) ! The tracer before the diffusion [conc]
  real :: err_c, err_s, scale, conv ! The errors of the budgets, a scale for them and the flux convergence
  integer :: i, j, k, itt

  do itt=1,2
    call begin_case(fx, st, [character(len=60) :: 'KHTR = '//real_str(0.2*(1.0e10/dt_s)), &
                             'CHECK_DIFFUSIVE_CFL = '//merge('True ', 'False', itt == 2)], 1, flux_diags=.true.)
    call set_thickness(fx, st, 0.3)
    call set_tracer(fx, st, st%t1, 4)
    allocate(t0, source=st%t1)
    call diffuse(fx, st)
    err_c = 0.0 ; err_s = 0.0 ; scale = maxval(abs(st%dfx)) * st%dt
    do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      conv = (st%dfx(i-1,j,k) - st%dfx(i,j,k)) + (st%dfy(i,j-1,k) - st%dfy(i,j,k))
      err_c = max(err_c, abs((fx%G%areaT(i,j) * st%h(i,j,k)) * (st%t1(i,j,k) - t0(i,j,k)) - conv*st%dt))
    enddo ; enddo ; enddo
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc-1,fx%G%iec
      err_s = max(err_s, abs(st%dfx2(i,j) - sum(st%dfx(i,j,:))))
    enddo ; enddo
    do j=fx%G%jsc-1,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      err_s = max(err_s, abs(st%dfy2(i,j) - sum(st%dfy(i,j,:))))
    enddo ; enddo
    call check(error, scale > 0.0, .true., more="the diffusive fluxes are not zero")
    call check_real(error, err_c / scale, 0.0, thr=1.0e-11, more="the flux convergence gives the change of content")
    call check_real(error, err_s / (scale / st%dt), 0.0, thr=1.0e-12, more="the vertical sums of the fluxes")
    ! The flux through the closed faces at the walls is zero
    call check_real(error, maxval(abs(st%dfy(fx%G%isc:fx%G%iec,fx%G%jsc-1,:))) + &
                    maxval(abs(st%dfy(fx%G%isc:fx%G%iec,fx%G%jec,:))), 0.0, thr=0.0, &
                    more="no flux through the walls")
    deallocate(t0)
    call end_case(fx, st)
  enddo
end subroutine test_fluxes

!> With the diffusivities times the time step prescribed, as an offline run does, the tracers diffuse as they do
!! with the diffusivity that gives the same diffusivities times the time step, which is a diffusion number times the
!! area of a cell, and the parameters of the diffusivity are not used.
subroutine test_offline(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(hd_state), target :: st
  real, allocatable :: khdt_x(:,:), khdt_y(:,:) ! The diffusivities times the time step and the face width
                                                ! over the distance between tracer points [L2 ~> m2]
  real, parameter :: r = 0.08 ! The diffusion number [nondim]

  call begin_case(fx, st, [character(len=40) :: 'KHTR = 1.0'], 2)
  allocate(khdt_x(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed), source=r*fx%G%areaT(fx%G%isc,fx%G%jsc))
  allocate(khdt_y(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB), source=r*fx%G%areaT(fx%G%isc,fx%G%jsc))
  call set_tracer(fx, st, st%t1, 2) ; call set_tracer(fx, st, st%t2, 3)
  call tracer_hordiff(st%h, st%dt, st%MEKE, st%VarMix, st%visc, fx%G, fx%GV, fx%US, st%CS, st%Reg, st%tv, &
                      do_online_flag=.false., read_khdt_x=khdt_x, read_khdt_y=khdt_y)
  call check_real(error, mode_error(fx, st, st%t1, 2, factor_x(st, r)), 0.0, thr=1.0e-12, &
                  more="prescribed zonal diffusivities give the zonal decay")
  call check_real(error, mode_error(fx, st, st%t2, 3, factor_y(st, r)), 0.0, thr=1.0e-12, &
                  more="prescribed meridional diffusivities give the meridional decay")
  call end_case(fx, st)
end subroutine test_offline

!> Debugging checksums do not change the results.
subroutine test_debug(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(hd_state), target :: st
  real, allocatable :: t0(:,:,:) ! The tracer without debugging [conc]

  call begin_case(fx, st, [character(len=40) :: 'KHTR = 1.0e5'], 1)
  call set_thickness(fx, st, 0.2) ; call set_tracer(fx, st, st%t1, 4)
  call diffuse(fx, st)
  allocate(t0, source=st%t1)
  call end_case(fx, st)
  call begin_case(fx, st, [character(len=40) :: 'KHTR = 1.0e5', 'DEBUG = True'], 1)
  call set_thickness(fx, st, 0.2) ; call set_tracer(fx, st, st%t1, 4)
  call diffuse(fx, st)
  call check_real(error, max_diff(fx, st%t1, t0), 0.0, thr=0.0, more="debugging does not change the tracer")
  call end_case(fx, st)
end subroutine test_debug

!> Set up a mixed layer, a buffer layer and three interior layers with a linear equation of state and densities that
!! vary in x, in the shared vertical grid, which is restored by restore_layers.
subroutine set_layers(fx, st, nkml_old, nkrho_old, Rlay_old)
  type(test_fixture_type), intent(inout) :: fx  !< The model setup
  type(hd_state), target,  intent(inout) :: st  !< The state
  integer,                 intent(out)   :: nkml_old !< The number of mixed layers before this call
  integer,                 intent(out)   :: nkrho_old !< The number of layers with variable densities before
  real,                    intent(out)   :: Rlay_old(5) !< The coordinate densities before [R ~> kg m-3]
  integer :: i, j, k, iw, jc
  real :: rho ! The density [kg m-3]

  nkml_old = fx%GV%nkml ; nkrho_old = fx%GV%nk_rho_varies ; Rlay_old(:) = fx%GV%Rlay(:)
  fx%GV%nkml = 1 ; fx%GV%nk_rho_varies = 2
  fx%GV%Rlay(:) = [1025.0, 1026.0, 1026.5, 1027.2, 1028.0] * fx%US%kg_m3_to_R
  allocate(st%T(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,fx%GV%ke), source=0.0)
  allocate(st%S(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,fx%GV%ke), source=35.0*fx%US%ppt_to_S)
  do k=1,fx%GV%ke ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    iw = modulo(i - fx%G%isc, st%ni) ; jc = min(max(j - fx%G%jsc, 0), st%nj - 1)
    ! The mixed layer is lighter than the layers below it, by an amount that varies in x and y, and the layers
    ! below it have the densities that are given for the interior.
    rho = 1025.5 + 1.5*sin(2.0*pi*real(iw)/real(st%ni) + 0.3) + 0.7*cos(pi*(real(jc) + 0.5)/real(st%nj))
    if (k == 2) rho = 1026.0 + 0.2*cos(2.0*pi*real(iw)/real(st%ni)) + 0.3*sin(2.0*pi*real(jc)/real(st%nj))
    if (k > 2) rho = fx%GV%Rlay(k) * fx%US%R_to_kg_m3
    ! The linear equation of state is rho = 1000 - 0.2 T + 0.8 S, with S = 35 ppt, so T = (1028 - rho) / 0.2.
    st%T(i,j,k) = ((1028.0 - rho) / 0.2) * fx%US%degC_to_C
  enddo ; enddo ; enddo
  st%tv%T => st%T ; st%tv%S => st%S ; st%tv%eqn_of_state => st%EOS ; st%tv%P_Ref = 0.0
end subroutine set_layers

!> Restore the layers of the shared vertical grid
subroutine restore_layers(fx, st, nkml_old, nkrho_old, Rlay_old)
  type(test_fixture_type), intent(inout) :: fx  !< The model setup
  type(hd_state),          intent(inout) :: st  !< The state
  integer,                 intent(in)    :: nkml_old !< The number of mixed layers before
  integer,                 intent(in)    :: nkrho_old !< The number of layers with variable densities before
  real,                    intent(in)    :: Rlay_old(5) !< The coordinate densities before [R ~> kg m-3]

  fx%GV%nkml = nkml_old ; fx%GV%nk_rho_varies = nkrho_old ; fx%GV%Rlay(:) = Rlay_old(:)
  nullify(st%tv%T, st%tv%S, st%tv%eqn_of_state)
end subroutine restore_layers

!> Epipycnal diffusion between the mixed layers and the layers below conserves the content of each tracer over all
!! the layers, a tracer that is uniform stays uniform, there are no new extrema, and a tracer with variations
!! is changed, and its variance is lowered, as the diffusion is a flux of tracer between pairs of layers
!! down their gradients.
subroutine test_epipycnal(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(hd_state), target :: st
  real, allocatable :: t0(:,:,:) ! The tracer before the diffusion [conc]
  real, allocatable :: tu(:,:,:) ! A uniform tracer [conc]
  real :: Rlay_old(5) ! The coordinate densities before the test [R ~> kg m-3]
  real :: c0, q0 ! The content and square content before the diffusion [various]
  integer :: nkml_old, nkrho_old ! The numbers of layers before the test

  call begin_case(fx, st, [character(len=60) :: 'KHTR = '//real_str(0.1*(1.0e10/dt_s)), &
                           'DIFFUSE_ML_TO_INTERIOR = True', 'EQN_OF_STATE = "LINEAR"', 'RHO_T0_S0 = 1000.', &
                           'DRHO_DT = -0.2', 'DRHO_DS = 0.8'], 2, flux_diags=.true.)
  call set_layers(fx, st, nkml_old, nkrho_old, Rlay_old)
  call set_thickness(fx, st, 0.1)
  call set_tracer(fx, st, st%t1, 1)
  call set_tracer(fx, st, st%t2, 4)
  st%Reg%Tr(1)%conc_underflow = 1.0e-30 ; st%Reg%Tr(2)%conc_underflow = 1.0e-30
  allocate(t0, source=st%t2) ; allocate(tu, source=st%t1)
  c0 = content(fx, st, st%t2) ; q0 = square_content(fx, st, st%t2)
  call diffuse(fx, st)
  call check_real(error, max_diff(fx, st%t1, tu), 0.0, thr=1.0e-13, more="a uniform tracer stays uniform")
  call check_real(error, content(fx, st, st%t2), c0, thr=1.0e-12, rel=.true., more="content is conserved")
  ! The scale of a flux is the content of a cell, base * A * h0, per time step.
  call check_real(error, maxval(abs(st%dfx2)) * st%dt, 0.0, more="the first tracer, which is uniform, has no flux", &
                  thr=1.0e-12 * (base * (fx%G%areaT(fx%G%isc,fx%G%jsc) * (h0_m*fx%GV%m_to_H))))
  call check(error, max_diff(fx, st%t2, t0) > 1.0e-4, .true., more="a tracer with variations is changed")
  call check(error, square_content(fx, st, st%t2) < q0, .true., more="the diffusion lowers the variance")
  call check(error, minval(st%t2(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:)) >= &
             minval(t0(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:)) - 1.0e-12, .true., more="no new minimum")
  call check(error, maxval(st%t2(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:)) <= &
             maxval(t0(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:)) + 1.0e-12, .true., more="no new maximum")
  call restore_layers(fx, st, nkml_old, nkrho_old, Rlay_old)
  call end_case(fx, st)
end subroutine test_epipycnal

!> Neutral diffusion with a stratification that is the same at all points has neutral surfaces that are the layers, so
!! it diffuses a tracer along layers.  A uniform tracer is unchanged, content is conserved, and a mode that is the same
!! in all of the layers decays by the factor that the diffusion along layers gives, in a single iteration.
subroutine test_neutral(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(hd_state), target :: st
  real, parameter :: Kh = 1.5e5 ! The diffusivity [m2 s-1]
  real, allocatable :: tu(:,:,:) ! A uniform tracer [conc]
  real :: c0 ! The content before the diffusion [conc H L2 ~> conc m3 or conc kg]
  integer :: i, j, k, n
  character(len=40) :: opt(2) ! Parameters of the variants
  character(len=40) :: label(6) ! Labels of the variants
  real, allocatable, target :: psurf(:,:) ! The pressure at the sea surface [R L2 T-2 ~> Pa]
  real :: Kh_n, f_exp ! The diffusivity [m2 s-1] and the expected factor for the mode of a variant [nondim]

  label = [character(len=40) :: 'plain', 'with the full depth structure', 'with the EBT structure', &
                                'iterated, surfaces recalculated', 'iterated, surfaces kept', &
                                'iterated, surfaces recalculated with a surface pressure']
  do n=1,6
    Kh_n = Kh ; if (n > 3) Kh_n = 0.4*(1.0e10/dt_s)
    opt(:) = 'KHTR_PASSIVITY_MIN = 0.5'
    if (n == 2) then ; opt(1) = 'KHTR_MIN = 1.0e3' ; opt(2) = 'FULL_DEPTH_KHTR_MIN = True' ; endif
    if (n >= 4) then
      opt(1) = 'CHECK_DIFFUSIVE_CFL = True'
      opt(2) = 'RECALC_NEUTRAL_SURF = '//merge('True ', 'False', (n == 4) .or. (n == 6))
    endif
    call begin_case(fx, st, [character(len=60) :: 'KHTR = '//real_str(Kh_n), 'USE_NEUTRAL_DIFFUSION = True', &
                             'EQN_OF_STATE = "LINEAR"', 'RHO_T0_S0 = 1000.', 'DRHO_DT = -0.2', 'DRHO_DS = 0.8', &
                             opt(1), opt(2)], 2)
    allocate(st%T(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,fx%GV%ke), source=0.0)
    allocate(st%S(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,fx%GV%ke), source=35.0*fx%US%ppt_to_S)
    do k=1,fx%GV%ke ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
      st%T(i,j,k) = (20.0 - 3.0*real(k)) * fx%US%degC_to_C
    enddo ; enddo ; enddo
    st%tv%T => st%T ; st%tv%S => st%S ; st%tv%eqn_of_state => st%EOS ; st%tv%P_Ref = 0.0
    if (n == 6) then
      allocate(psurf(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=0.0)
      st%tv%p_surf => psurf
    endif
    ! A structure function of 1 leaves the diffusivity as it is, so it is the diffusion along layers.
    if ((n > 1) .and. (n < 4)) call set_varmix(fx, st, 0.4, .false., struct=1.0)
    call set_thickness(fx, st, 0.0)
    call set_tracer(fx, st, st%t1, 2) ; call set_tracer(fx, st, st%t2, 1)
    allocate(tu, source=st%t2)
    c0 = content(fx, st, st%t1)
    call diffuse(fx, st)
    call check_real(error, max_diff(fx, st%t2, tu), 0.0, thr=1.0e-13, more="a uniform tracer stays uniform, "//label(n))
    call check_real(error, content(fx, st, st%t1), c0, thr=1.0e-12, rel=.true., more="content is conserved, "//label(n))
    ! A diffusion number of 0.4 has a CFL number of 3.2, and so 4 iterations with a diffusion number of 0.1.
    f_exp = factor_x(st, r_of(st, Kh)) ; if (n >= 4) f_exp = factor_x(st, 0.1)**4
    call check_real(error, mode_error(fx, st, st%t1, 2, f_exp), 0.0, thr=1.0e-10, &
                    more="a zonal mode decays as it does with diffusion along layers, "//label(n))
    deallocate(tu)
    nullify(st%tv%T, st%tv%S, st%tv%eqn_of_state, st%tv%p_surf)
    if (allocated(psurf)) deallocate(psurf)
    call end_case(fx, st)
  enddo
end subroutine test_neutral

!> The options of the epipycnal diffusion, the form of the expressions (answer date), the limit bug, the mixed layer
!! scale factor of zero, the iterations of a strong diffusion and the check of the diffusive CFL, all conserve content
!! and make no new extrema.
subroutine test_epipycnal_options(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(hd_state), target :: st
  real, allocatable :: t0(:,:,:) ! The tracer before the diffusion [conc]
  real :: Rlay_old(5) ! The coordinate densities before the test [R ~> kg m-3]
  real :: c0 ! The content before the diffusion [conc H L2 ~> conc m3 or conc kg]
  integer :: nkml_old, nkrho_old ! The numbers of layers before the test
  integer :: n
  character(len=40) :: opt(2) ! The parameters of the option
  character(len=3) :: tag ! The number of the option

  do n=1,6
    opt(:) = 'CHECK_DIFFUSIVE_CFL = False'
    select case (n)
      case (1) ; opt(1) = 'HOR_DIFF_ANSWER_DATE = 20240330' ; opt(2) = 'HOR_DIFF_LIMIT_BUG = False'
      case (2) ; opt(1) = 'HOR_DIFF_ANSWER_DATE = 20240330' ; opt(2) = 'HOR_DIFF_LIMIT_BUG = True'
      case (3) ; opt(1) = 'HOR_DIFF_ANSWER_DATE = 20250101'
      case (4) ; opt(1) = 'ML_KHTR_SCALE = 0.0'
      case (5) ; opt(1) = 'ML_KHTR_SCALE = 0.4' ; opt(2) = 'CHECK_DIFFUSIVE_CFL = True'
      case default ; opt(1) = 'MAX_TR_DIFFUSION_CFL = 0.4' ; opt(2) = 'CHECK_DIFFUSIVE_CFL = True'
    end select
    write(tag, '(i0)') n
    call begin_case(fx, st, [character(len=60) :: 'KHTR = '//real_str(0.3*(1.0e10/dt_s)), &
                             'DIFFUSE_ML_TO_INTERIOR = True', 'EQN_OF_STATE = "LINEAR"', 'RHO_T0_S0 = 1000.', &
                             'DRHO_DT = -0.2', 'DRHO_DS = 0.8', opt(1), opt(2)], 1)
    call set_layers(fx, st, nkml_old, nkrho_old, Rlay_old)
    call set_thickness(fx, st, 0.1)
    call set_tracer(fx, st, st%t1, 4)
    allocate(t0, source=st%t1)
    c0 = content(fx, st, st%t1)
    call diffuse(fx, st)
    call check_real(error, content(fx, st, st%t1), c0, thr=1.0e-12, rel=.true., &
                    more="content is conserved, option "//tag)
    call check(error, max_diff(fx, st%t1, t0) > 1.0e-4, .true., more="the tracer is changed, option "//tag)
    call check(error, minval(st%t1(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:)) >= &
               minval(t0(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:)) - 1.0e-12, .true., more="no new minimum, option "//tag)
    call check(error, maxval(st%t1(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:)) <= &
               maxval(t0(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:)) + 1.0e-12, .true., more="no new maximum, option "//tag)
    deallocate(t0)
    call restore_layers(fx, st, nkml_old, nkrho_old, Rlay_old)
    call end_case(fx, st)
  enddo
end subroutine test_epipycnal_options

!> Initialize the diffusion with all its diagnostics requested, with variable mixing and a vertical structure of the
!! diffusivity, and diffuse a mode in x and a mode in y, with the posting of the diagnostics enabled.  The
!! diagnostics cannot be read back, so the test checks that the modes decay as they do without them (as checked in
!! test_decay and test_varmix), and that the diffusion iterates as the CFL number requires.
subroutine run_diagnostics(error, full_depth)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  logical,                       intent(in)  :: full_depth !< If true, the minimum diffusivity is enforced at depth
  type(test_fixture_type), target :: fx
  type(hd_state), target :: st
  real :: r_u, r_v ! The diffusion numbers at the zonal and meridional faces [nondim]
  real :: Khu, Khv ! The diffusivities at the zonal and meridional faces [m2 s-1]

  call begin_case(fx, st, [character(len=60) :: 'KHTR = 1.0e5', 'KHTR_SLOPE_CFF = 1.0', 'KHTR_MIN = 1.0e4', &
                           'FULL_DEPTH_KHTR_MIN = '//merge('True ', 'False', full_depth), &
                           'CHECK_DIFFUSIVE_CFL = True'], 2)
  call set_varmix(fx, st, 0.4, .false., struct=0.5)
  Khu = 2.0e5 ; Khv = 3.0e5
  r_u = r_of(st, Khu) ; r_v = r_of(st, Khv)
  call set_tracer(fx, st, st%t1, 2) ; call set_tracer(fx, st, st%t2, 3)
  call enable_averaging(st%dt, fx%Time, fx%diag)
  call diffuse(fx, st)
  call disable_averaging(fx%diag)
  ! The diffusive CFL number is 2 (2 r_u + 2 r_v) = 4 (r_u + r_v), which is 0.15, so one iteration.
  call check_real(error, mode_error(fx, st, st%t1, 2, factor_x(st, r_u)), 0.0, thr=1.0e-12, &
                  more="the zonal mode decays as it does without diagnostics")
  call check_real(error, mode_error(fx, st, st%t2, 3, factor_y(st, r_v)), 0.0, thr=1.0e-12, &
                  more="the meridional mode decays as it does without diagnostics")
  call end_case(fx, st)
end subroutine run_diagnostics

!> Run the horizontal boundary diffusion on the first tracer, with a boundary layer that is the full depth of the
!! ocean, and return the tracer, its content and its variance measure before the diffusion and after it.
subroutine run_hbd(fx, st, lines, struct, tr_out, cont, var)
  type(test_fixture_type), target, intent(inout) :: fx !< The model setup
  type(hd_state), target,  intent(inout) :: st   !< The state
  character(len=*),        intent(in)    :: lines(:) !< Lines of MOM_input text
  real,          optional, intent(in)    :: struct !< If present, the vertical structure of the diffusivity [nondim]
  real, allocatable,       intent(out)   :: tr_out(:,:,:) !< The tracer after the diffusion [conc]
  real,                    intent(out)   :: cont(2) !< The content of the tracer before and after the diffusion
                                                    !! [conc H L2 ~> conc m3 or conc kg]
  real,                    intent(out)   :: var(2)  !< The variance measure of the tracer before and after the
                                                    !! diffusion [conc2 H L2 ~> conc2 m3 or conc2 kg]

  call begin_case(fx, st, [character(len=60) :: 'USE_HORIZONTAL_BOUNDARY_DIFFUSION = True', lines], 1, hbd=.true.)
  if (present(struct)) call set_varmix(fx, st, 0.4, .false., struct=struct)
  allocate(st%visc%h_ML(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=1000.0*fx%GV%m_to_H)
  call set_tracer(fx, st, st%t1, 2)
  cont(1) = content(fx, st, st%t1) ; var(1) = square_content(fx, st, st%t1)
  call diffuse(fx, st)
  cont(2) = content(fx, st, st%t1) ; var(2) = square_content(fx, st, st%t1)
  allocate(tr_out, source=st%t1)
  deallocate(st%visc%h_ML) ; nullify(st%visc%h_ML)
  call end_case(fx, st)
end subroutine run_hbd

!> Horizontal boundary diffusion, with a boundary layer that is the whole water column, is a flux-form diffusion
!! of the tracer between the columns, so it keeps the content of the tracer and it reduces the variance of the
!! tracer.  The vertical structure of the diffusivity scales the coefficient of each layer: a structure of one leaves
!! the diffusion as it is without a structure, and a smaller structure leaves more variance, with the full-depth
!! minimum KHTR_MIN that is the diffusivity itself restoring the diffusion of a structure of zero.
subroutine test_hbd(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(hd_state), target :: st
  real, allocatable :: t_plain(:,:,:), t_one(:,:,:), t_half(:,:,:), t_zero(:,:,:), t_full(:,:,:) ! [conc]
  real :: cont(2), var(2) ! The content and the variance measure before and after the diffusion
  real :: var_plain, var_half, var_zero ! The variance measures after the diffusion with each structure
  character(len=60) :: kh_line ! The parameter line of the diffusivity

  kh_line = 'KHTR = '//real_str(0.1*(1.0e10/dt_s))
  call run_hbd(fx, st, [character(len=60) :: kh_line], tr_out=t_plain, cont=cont, var=var)
  call check_real(error, cont(2), cont(1), rel=.true., thr=1.0e-10, &
                  more="horizontal boundary diffusion conserves the content of the tracer")
  var_plain = var(2)
  call check(error, var(2) < var(1) - 1.0e-6*var(1), .true., &
             more="horizontal boundary diffusion reduces the variance of the tracer")

  ! A structure of one in every layer is no structure
  call run_hbd(fx, st, [character(len=60) :: kh_line], struct=1.0, tr_out=t_one, cont=cont, var=var)
  call check_real(error, maxval(abs(t_one - t_plain)), 0.0, thr=1.0e-12, &
                  more="a vertical structure of one leaves the boundary diffusion as it is")
  call run_hbd(fx, st, [character(len=60) :: kh_line], struct=0.5, tr_out=t_half, cont=cont, var=var)
  var_half = var(2)
  call run_hbd(fx, st, [character(len=60) :: kh_line], struct=0.0, tr_out=t_zero, cont=cont, var=var)
  var_zero = var(2)
  call check(error, (var_plain < var_half) .and. (var_half < var_zero) .and. (var_zero < var(1)), .true., &
             more="a smaller vertical structure of the diffusivity leaves more variance")
  call check_real(error, cont(2), cont(1), rel=.true., thr=1.0e-10, &
                  more="the boundary diffusion with a structure of zero conserves the content")

  ! The full-depth minimum diffusivity, which is the diffusivity itself, restores the full diffusion
  call run_hbd(fx, st, [character(len=60) :: kh_line, 'KHTR_MIN = '//real_str(0.1*(1.0e10/dt_s)), &
                        'FULL_DEPTH_KHTR_MIN = True'], struct=0.0, tr_out=t_full, cont=cont, var=var)
  call check_real(error, maxval(abs(t_full - t_plain)), 0.0, thr=1.0e-10, &
                  more="a full-depth minimum that is the diffusivity restores the boundary diffusion")

  ! A strong diffusivity is applied in several iterations, with a CFL number of 3.2 in 4 iterations
  call run_hbd(fx, st, [character(len=60) :: 'KHTR = '//real_str(0.4*(1.0e10/dt_s)), 'CHECK_DIFFUSIVE_CFL = True'], &
               tr_out=t_full, cont=cont, var=var)
  call check_real(error, cont(2), cont(1), rel=.true., thr=1.0e-10, &
                  more="the iterated boundary diffusion conserves the content of the tracer")
  call check(error, var(2) < var_plain, .true., more="four iterations of boundary diffusion reduce the variance more")
end subroutine test_hbd

!> The diagnostics of the diffusivities are posted for a constant diffusivity that is limited by the diffusive CFL
!! number, with no variable mixing.  A limit of a CFL number of 0.5 limits the face coefficients to a diffusion number
!! of 0.5 / 8 = 0.0625, whatever the diffusivity that was asked for, and the diffusion is that of that number.
subroutine test_diagnostics_constant(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(hd_state), target :: st

  call begin_case(fx, st, [character(len=60) :: 'KHTR = '//real_str(0.4*(1.0e10/dt_s)), &
                           'MAX_TR_DIFFUSION_CFL = 0.5'], 2)
  call set_tracer(fx, st, st%t1, 2) ; call set_tracer(fx, st, st%t2, 3)
  call enable_averaging(st%dt, fx%Time, fx%diag)
  call diffuse(fx, st)
  call disable_averaging(fx%diag)
  call check_real(error, mode_error(fx, st, st%t1, 2, factor_x(st, 0.0625)), 0.0, thr=1.0e-12, &
                  more="with diagnostics a limit of CFL 0.5 limits the zonal diffusion number to 0.0625")
  call check_real(error, mode_error(fx, st, st%t2, 3, factor_y(st, 0.0625)), 0.0, thr=1.0e-12, &
                  more="with diagnostics a limit of CFL 0.5 limits the meridional diffusion number to 0.0625")
  call end_case(fx, st)
end subroutine test_diagnostics_constant

!> The diagnostics with the diffusivity structure that is enforced to a minimum at full depth
subroutine test_diagnostics_full(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call run_diagnostics(error, .true.)
end subroutine test_diagnostics_full

!> The diagnostics with the equivalent barotropic structure of the diffusivity
subroutine test_diagnostics_ebt(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call run_diagnostics(error, .false.)
end subroutine test_diagnostics_ebt

end module MOM_tracer_hor_diff_tests
