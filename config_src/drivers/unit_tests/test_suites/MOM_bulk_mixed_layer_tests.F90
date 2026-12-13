! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the bulk mixed layer of the isopycnal (layered) mode: the initialization, and the entrainment and
!! detrainment of the mixed and buffer layers under the surface forcing.
!!
!! The bulk mixed layer works only with a variable-density surface region of nkml mixed layers and nkbl buffer
!! layers, which the shared vertical grid of the test fixture does not have, so the tests set the numbers of mixed
!! layers (GV%nkml) and of mixed and buffer layers (GV%nk_rho_varies) in the shared vertical grid and restore them at
!! their end.  The state is the one of the entrainment tests: flat 100 m deep columns with five layers of 20 m, a
!! linear equation of state with rho = 1037 - 0.2 T + 0.8 S in kg m-3, a uniform temperature of 10 degC, and layer
!! densities of 1034.0 kg m-3 in layer 1, 1034.5 kg m-3 in the other mixed and buffer layers, and the target
!! densities of 1036, 1036.5 and 1037 kg m-3 in the interior layers.  Because the equation of state is linear, the
!! density of any mixture is the thickness-weighted mean of the densities of what is mixed.
!!
!! Without a Coriolis parameter, velocities or penetrating shortwave radiation the energetics of the entrainment are
!! simple.  A mixed layer of thickness H that has a mean density R entrains water of density R2 from below by
!! spending the turbulent kinetic energy (TKE) it has available at the rate dRL = g H (R2 - R) / (2 Rho0) per unit of
!! entrained thickness, so that the thickness that is entrained is TKE / dRL, up to the thickness of the layer.  The
!! TKE comes from the wind, as MSTAR ustar^3 dt, and from the potential energy that convection releases, of which
!! the fraction NSTAR is available.  Convection entrains whole layers while the mixed layer, cooled by the surface
!! fluxes, is denser than the next layer.  These relations are used to derive the expected values.
module MOM_bulk_mixed_layer_tests

use, intrinsic :: ieee_arithmetic, only : ieee_is_nan
use MOM_bulk_mixed_layer, only : bulkmixedlayer, bulkmixedlayer_init, bulkmixedlayer_CS
use MOM_bulk_mixed_layer, only : convective_adjustment, sort_ML, EF4
use MOM_entrain_diffusive_tests, only : ed_state, set_up_bulk_state, clean_up_state, set_bulk, restore_bulk
use MOM_forcing_type, only : allocate_forcing_type, deallocate_forcing_type
use MOM_opacity, only : opacity_init, opacity_end, opacity_CS, optics_type
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end, shared_grid_copy
use MOM_test_fixture, only : save_shared_grid, restore_shared_grid, set_test_fplane
use MOM_testdrive_utils, only : check, check_real, check_real_array, check_int_array, to_string
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

#include <MOM_memory.h>

public :: collect_tests
public :: bml_case, set_up_case, tear_down_case, reset_case, set_ustar, set_heating, base_lines, dt_s, Rho0_mks, mstar
public :: run_bml, check_result, count_inversions, set_water, g_mks, sal_of_rho, col_rho0

real, parameter :: dt_s = 1800.0     !< The time step used for the tests [s]
real, parameter :: Cp_mks = 3992.0   !< The heat capacity used for the tests [J kg-1 degC-1]
real, parameter :: Rho0_mks = 1035.0 !< The reference density [kg m-3]
real, parameter :: layer_m = 20.0    !< The thickness of each layer [m]
real, parameter :: mstar = 1.2       !< The default ratio of the TKE input to the cube of the friction velocity [nondim]
real, parameter :: nstar = 0.15      !< The default fraction of the released potential energy that drives
                                     !! entrainment [nondim]

character(len=60), parameter :: base_lines(11) = [ character(len=60) :: 'EQN_OF_STATE = "LINEAR"', &
    'RHO_T0_S0 = 1037.0', 'DRHO_DT = -0.2', 'DRHO_DS = 0.8', 'RHO_0 = 1035.0', 'BULK_RI_ML = 0.05', &
    'VAR_PEN_SW = False', 'EXP_OPACITY_SCHEME = "SINGLE_EXP"', 'PEN_SW_SCALE = 30.0', 'PEN_SW_FRAC = 0.6', &
    'PEN_SW_NBANDS = 1' ] !< The parameters used by most of the tests

!> Everything that a test of the bulk mixed layer needs
type :: bml_case
  type(ed_state) :: st                 !< The thicknesses, entrainments, thermodynamic state and fluxes
  real, allocatable :: u(:,:,:)        !< Zonal velocities [L T-1 ~> m s-1]
  real, allocatable :: v(:,:,:)        !< Meridional velocities [L T-1 ~> m s-1]
  real, allocatable :: BLD(:,:)        !< The mixed layer depth [Z ~> m]
  real, allocatable :: Hml(:,:)        !< The mixed layer thickness [H ~> m or kg m-2]
  real, allocatable :: h0(:,:,:)       !< The initial thicknesses [H ~> m or kg m-2]
  real, allocatable :: T0(:,:,:)       !< The initial temperatures [C ~> degC]
  real, allocatable :: S0(:,:,:)       !< The initial salinities [S ~> ppt]
  type(optics_type) :: optics          !< The optical properties
  type(opacity_CS) :: OCS              !< The control structure of the opacity module
  type(bulkmixedlayer_CS) :: CS        !< The control structure of the bulk mixed layer
  integer :: save_nkml                 !< The saved number of mixed layers
  integer :: save_nkmb                 !< The saved number of mixed and buffer layers
  integer :: nkml                      !< The number of mixed layers
  integer :: nkmb                      !< The number of mixed and buffer layers
end type bml_case

contains

!> Collect the tests of the bulk mixed layer
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("init defaults", test_init_defaults), &
    new_unittest("init reads parameters", test_init_params), &
    new_unittest("nothing happens without mixed layers", test_inactive), &
    new_unittest("no forcing leaves a stable column alone", test_no_forcing), &
    new_unittest("wind entrainment follows the TKE budget", test_wind_entrainment), &
    new_unittest("cooling deepens the mixed layer by convection", test_convection), &
    new_unittest("heating with wind gives the Monin-Obukhov depth", test_heating), &
    new_unittest("the minimum mixed layer depth", test_hmix_min), &
    new_unittest("buffer layers get at least their minimum thickness", test_buffer_layers), &
    new_unittest("surface fluxes conserve mass, heat and salt for any layering", test_budgets), &
    new_unittest("penetrating shortwave radiation", test_pen_sw), &
    new_unittest("ice shelf friction velocity", test_shelf_ustar), &
    new_unittest("a Coriolis parameter and the Ekman layer thickness", test_ekman), &
    new_unittest("river mixing adds turbulent kinetic energy", test_rivermix), &
    new_unittest("non-Boussinesq energetics", test_nonbous), &
    new_unittest("resorting the layers by density", test_resort), &
    new_unittest("limited buffer layer detrainment", test_limit_det), &
    new_unittest("a sweep of forcing strengths for every layering", test_sweep), &
    new_unittest("random surface regions and forcing conserve mass, heat and salt", test_random), &
    new_unittest("convective adjustment removes instabilities", test_convective_adjustment), &
    new_unittest("sorting of the mixed and buffer layers", test_sort_ml), &
    new_unittest("the integral of the TKE decay", test_ef4) ]
end subroutine collect_tests

! ----------------------------------------------------------------------------------------------------------------
!  Helpers
! ----------------------------------------------------------------------------------------------------------------

!> Set up a case with nkml mixed layers and nkbl buffer layers.  The densities of layers 1 to nkml+nkbl are
!! those of set_up_bulk_state and the shared vertical grid is changed until tear_down_case.
subroutine set_up_case(fx, bc, nkml, nkbl, shelf)
  type(test_fixture_type), target, intent(inout) :: fx !< The model setup, with the parameters of the test
  type(bml_case),                  intent(out)   :: bc !< The case
  integer,                         intent(in)    :: nkml !< The number of mixed layers
  integer,                         intent(in)    :: nkbl !< The number of buffer layers
  logical,               optional, intent(in)    :: shelf !< If true, allocate the ice shelf fluxes
  integer :: isd, ied, jsd, jed, nz

  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed ; nz = fx%GV%ke
  bc%nkml = nkml ; bc%nkmb = nkml + nkbl
  call set_bulk(fx, nkml, nkml+nkbl, bc%save_nkml, bc%save_nkmb)
  call set_up_bulk_state(fx, bc%st, 0.0, nkml+nkbl)
  bc%st%tv%C_p = Cp_mks * fx%US%J_kg_to_Q * fx%US%C_to_degC
  allocate(bc%u(isd:ied,jsd:jed,nz), source=0.0)
  allocate(bc%v(isd:ied,jsd:jed,nz), source=0.0)
  allocate(bc%BLD(isd:ied,jsd:jed), source=0.0)
  allocate(bc%Hml(isd:ied,jsd:jed), source=0.0)
  call allocate_forcing_type(fx%G, bc%st%fluxes, water=.true., heat=.true., salt=.true., ustar=.true., shelf=shelf)
  call opacity_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, bc%OCS, bc%optics)
  bc%optics%opacity_band(:,:,:,:) = fx%US%Z_to_m / 30.0
  bc%optics%sw_pen_band(:,:,:) = 0.0
  call bulkmixedlayer_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, bc%CS)
  bc%h0 = bc%st%h ; bc%T0 = bc%st%tv%T ; bc%S0 = bc%st%tv%S
end subroutine set_up_case

!> Release a case and restore the shared vertical grid
subroutine tear_down_case(fx, bc)
  type(test_fixture_type), intent(inout) :: fx !< The model setup
  type(bml_case),          intent(inout) :: bc !< The case

  call restore_bulk(fx, bc%save_nkml, bc%save_nkmb)
  call deallocate_forcing_type(bc%st%fluxes)
  call opacity_end(bc%OCS, bc%optics)
  call clean_up_state(bc%st)
end subroutine tear_down_case

!> Run the bulk mixed layer for one time step of dt_s, starting with zero entrainments
subroutine run_bml(fx, bc, aggregate)
  type(test_fixture_type), intent(inout) :: fx !< The model setup
  type(bml_case), target,  intent(inout) :: bc !< The case
  logical,       optional, intent(in)    :: aggregate !< If true, aggregate the water fluxes, by default false
  type(optics_type), pointer :: optp ! A pointer to the optics
  logical :: agg ! The value of aggregate

  agg = .false. ; if (present(aggregate)) agg = aggregate
  optp => bc%optics
  bc%st%ea(:,:,:) = 0.0 ; bc%st%eb(:,:,:) = 0.0
  call bulkmixedlayer(bc%st%h, bc%u, bc%v, bc%st%tv, bc%st%fluxes, dt_s*fx%US%s_to_T, bc%st%ea, bc%st%eb, &
                      fx%G, fx%GV, fx%US, bc%CS, optp, bc%BLD, bc%Hml, agg)
end subroutine run_bml

!> The gravitational acceleration [m s-2]
real function g_mks(fx)
  type(test_fixture_type), intent(in) :: fx !< The model setup

  g_mks = fx%GV%g_Earth_Z_T2 * (fx%US%Z_to_m * fx%US%s_to_T**2)
end function g_mks

!> The density of the linear equation of state of the tests [kg m-3]
real function lin_rho(T_degC, S_ppt)
  real, intent(in) :: T_degC !< The temperature [degC]
  real, intent(in) :: S_ppt  !< The salinity [ppt]

  lin_rho = 1037.0 - 0.2*T_degC + 0.8*S_ppt
end function lin_rho

!> The salinity that gives the density rho_mks at a temperature T_degC [ppt]
real function sal_of_rho(rho_mks, T_degC)
  real, intent(in) :: rho_mks !< The density [kg m-3]
  real, intent(in) :: T_degC  !< The temperature [degC]

  sal_of_rho = (rho_mks - 1037.0 + 0.2*T_degC) / 0.8
end function sal_of_rho

!> The density of layer k of column (i,j) of the state [kg m-3]
real function col_rho(fx, bc, i, j, k)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(bml_case),          intent(in) :: bc !< The case
  integer,                 intent(in) :: i  !< The i-index of the column
  integer,                 intent(in) :: j  !< The j-index of the column
  integer,                 intent(in) :: k  !< The layer

  col_rho = lin_rho(bc%st%tv%T(i,j,k) * fx%US%C_to_degC, bc%st%tv%S(i,j,k) * fx%US%S_to_ppt)
end function col_rho

!> The density of the initial layer k of column (i,j) [kg m-3]
real function col_rho0(fx, bc, i, j, k)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(bml_case),          intent(in) :: bc !< The case
  integer,                 intent(in) :: i  !< The i-index of the column
  integer,                 intent(in) :: j  !< The j-index of the column
  integer,                 intent(in) :: k  !< The layer

  col_rho0 = lin_rho(bc%T0(i,j,k) * fx%US%C_to_degC, bc%S0(i,j,k) * fx%US%S_to_ppt)
end function col_rho0

!> The potential energy of column (i,j), g times the integral of rho z dz with z up from the bottom of the column
!! and the initial layers if before is true [J m-2]
real function col_pe(fx, bc, i, j, before)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(bml_case),          intent(in) :: bc !< The case
  integer,                 intent(in) :: i  !< The i-index of the column
  integer,                 intent(in) :: j  !< The j-index of the column
  logical,                 intent(in) :: before !< If true, use the initial state
  real :: z, hk, rk ! The height of the base of the layer, its thickness and its density [m], [m] and [kg m-3]
  integer :: k

  col_pe = 0.0 ; z = 0.0
  do k=fx%GV%ke,1,-1
    if (before) then
      hk = bc%h0(i,j,k) * fx%GV%H_to_m ; rk = col_rho0(fx, bc, i, j, k)
    else
      hk = bc%st%h(i,j,k) * fx%GV%H_to_m ; rk = col_rho(fx, bc, i, j, k)
    endif
    col_pe = col_pe + g_mks(fx) * rk * hk * (z + 0.5*hk)
    z = z + hk
  enddo
end function col_pe

!> Set the friction velocity of column i (counted from 1 at the first computational point) in all rows [m s-1]
subroutine set_ustar(fx, bc, i, ustar_mks)
  type(test_fixture_type), intent(in)    :: fx !< The model setup
  type(bml_case),          intent(inout) :: bc !< The case
  integer,                 intent(in)    :: i  !< The column, from 1
  real,                    intent(in)    :: ustar_mks !< The friction velocity [m s-1]

  bc%st%fluxes%ustar(fx%G%isc+i-1,:) = ustar_mks * fx%US%m_to_Z * fx%US%T_to_s
end subroutine set_ustar

!> Set the heating of column i so that it gains X [degC m] of heat over a time step, as a net heat flux
subroutine set_heating(fx, bc, i, X_degC_m)
  type(test_fixture_type), intent(in)    :: fx !< The model setup
  type(bml_case),          intent(inout) :: bc !< The case
  integer,                 intent(in)    :: i  !< The column, from 1
  real,                    intent(in)    :: X_degC_m !< The heat gain [degC m]

  bc%st%fluxes%lw(fx%G%isc+i-1,:) = (X_degC_m * Rho0_mks * Cp_mks / dt_s) * fx%US%W_m2_to_QRZ_T
end subroutine set_heating

!> Set the evaporation (as a positive rate) and precipitation of column i [kg m-2 s-1]
subroutine set_water(fx, bc, i, evap, precip)
  type(test_fixture_type), intent(in)    :: fx !< The model setup
  type(bml_case),          intent(inout) :: bc !< The case
  integer,                 intent(in)    :: i  !< The column, from 1
  real,                    intent(in)    :: evap !< The evaporation [kg m-2 s-1]
  real,                    intent(in)    :: precip !< The precipitation [kg m-2 s-1]

  bc%st%fluxes%evap(fx%G%isc+i-1,:) = -evap * (fx%US%kg_m3_to_R * fx%US%m_to_Z * fx%US%T_to_s)
  bc%st%fluxes%lprec(fx%G%isc+i-1,:) = precip * (fx%US%kg_m3_to_R * fx%US%m_to_Z * fx%US%T_to_s)
end subroutine set_water

!> The thickness change of a layer from its entrainments, h + ea(k) - eb(k-1) + eb(k) - ea(k+1) [H ~> m or kg m-2]
real function new_h(bc, i, j, k, nz)
  type(bml_case), intent(in) :: bc !< The case
  integer,        intent(in) :: i  !< The i-index of the column
  integer,        intent(in) :: j  !< The j-index of the column
  integer,        intent(in) :: k  !< The layer
  integer,        intent(in) :: nz !< The number of layers

  new_h = bc%h0(i,j,k) + bc%st%ea(i,j,k) + bc%st%eb(i,j,k)
  if (k > 1) new_h = new_h - bc%st%eb(i,j,k-1)
  if (k < nz) new_h = new_h - bc%st%ea(i,j,k+1)
end function new_h

!> Check the properties of the result that hold for any forcing: the thicknesses follow from the entrainments, they
!! are not negative, the mass changes by the surface water flux ea(1), the entrainments are not negative apart from
!! the surface flux, the mixed layers are uniform, and, with expected changes in the column integrals, the budgets
!! of heat and salt.  The expectations are per column i = 1 to 4 and uniform in j.
subroutine check_result(error, fx, bc, label, dmass, dheat, dsalt)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures
  type(test_fixture_type),       intent(in)    :: fx    !< The model setup
  type(bml_case),                intent(in)    :: bc    !< The case, after the mixed layer step
  character(len=*),              intent(in)    :: label !< A description of the case
  real,    optional,             intent(in)    :: dmass(:) !< The expected mass change of each column [m]
  real,    optional,             intent(in)    :: dheat(:) !< The expected change of the integral of T of each
                                                           !! column [degC m]
  real,    optional,             intent(in)    :: dsalt(:) !< The expected change of the integral of S of each
                                                           !! column [ppt m]
  ! Local variables
  real :: err_h, err_m, err_T, err_S, err_ea, err_eb ! The largest errors [m], [degC m], [ppt m]
  real :: ea_min, eb_min, h_min, ml_spread ! The smallest values [m] and the difference between mixed layers [m]
  real :: m0, m1, T0s, T1s, S0s, S1s ! Column integrals of thickness, temperature and salinity [m], [degC m], [ppt m]
  integer :: i, j, k, nz, n

  nz = fx%GV%ke
  err_h = 0.0 ; err_m = 0.0 ; err_T = 0.0 ; err_S = 0.0 ; err_ea = 0.0 ; err_eb = 0.0
  ea_min = huge(ea_min) ; eb_min = huge(eb_min) ; h_min = huge(h_min) ; ml_spread = 0.0
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    n = i - fx%G%isc + 1
    m0 = 0.0 ; m1 = 0.0 ; T0s = 0.0 ; T1s = 0.0 ; S0s = 0.0 ; S1s = 0.0
    do k=1,nz
      err_h = max(err_h, abs(new_h(bc, i, j, k, nz) - bc%st%h(i,j,k)) * fx%GV%H_to_m)
      h_min = min(h_min, bc%st%h(i,j,k) * fx%GV%H_to_m)
      m0 = m0 + bc%h0(i,j,k) ; m1 = m1 + bc%st%h(i,j,k)
      T0s = T0s + bc%h0(i,j,k)*bc%T0(i,j,k) ; T1s = T1s + bc%st%h(i,j,k)*bc%st%tv%T(i,j,k)
      S0s = S0s + bc%h0(i,j,k)*bc%S0(i,j,k) ; S1s = S1s + bc%st%h(i,j,k)*bc%st%tv%S(i,j,k)
      if (k > 1) ea_min = min(ea_min, bc%st%ea(i,j,k) * fx%GV%H_to_m)
      eb_min = min(eb_min, bc%st%eb(i,j,k) * fx%GV%H_to_m)
    enddo
    err_eb = max(err_eb, abs(bc%st%eb(i,j,nz)) * fx%GV%H_to_m)
    err_m = max(err_m, abs((m1 - m0) - bc%st%ea(i,j,1)) * fx%GV%H_to_m)
    do k=2,bc%nkml
      ml_spread = max(ml_spread, abs(bc%st%tv%T(i,j,k) - bc%st%tv%T(i,j,1)) * fx%US%C_to_degC, &
                      abs(bc%st%tv%S(i,j,k) - bc%st%tv%S(i,j,1)) * fx%US%S_to_ppt)
    enddo
    if (present(dmass)) &
      err_ea = max(err_ea, abs(bc%st%ea(i,j,1) * fx%GV%H_to_m - dmass(n)))
    if (present(dheat)) &
      err_T = max(err_T, abs((T1s - T0s) * (fx%US%C_to_degC * fx%GV%H_to_m) - dheat(n)))
    if (present(dsalt)) &
      err_S = max(err_S, abs((S1s - S0s) * (fx%US%S_to_ppt * fx%GV%H_to_m) - dsalt(n)))
  enddo ; enddo
  call check_real(error, err_h, 0.0, thr=1.0e-9, more=label//": thicknesses follow from ea and eb [m]")
  call check_real(error, err_m, 0.0, thr=1.0e-9, more=label//": the mass changes by the surface water flux [m]")
  call check_real(error, err_eb, 0.0, thr=1.0e-12, more=label//": nothing enters the bottom layer from below [m]")
  call check(error, h_min >= 0.0, .true., more=label//": no layer has negative thickness")
  call check(error, ea_min >= -1.0e-9, .true., more=label//": entrainment from above is not negative")
  call check(error, eb_min >= -1.0e-9, .true., more=label//": entrainment from below is not negative")
  call check_real(error, ml_spread, 0.0, thr=1.0e-12, more=label//": the mixed layers have the same T and S")
  if (present(dmass)) call check_real(error, err_ea, 0.0, thr=1.0e-12, &
                                      more=label//": the surface water flux is the expected one [m]")
  if (present(dheat)) call check_real(error, err_T, 0.0, thr=1.0e-8, &
                                      more=label//": the heat budget [degC m]")
  if (present(dsalt)) call check_real(error, err_S, 0.0, thr=1.0e-8, &
                                      more=label//": the salt budget [ppt m]")
end subroutine check_result

! ----------------------------------------------------------------------------------------------------------------
!  Initialization
! ----------------------------------------------------------------------------------------------------------------

!> The defaults of the parameters that the initialization reads, with two mixed layers and two buffer layers, and
!! the dependence of the buffer layer defaults on their number.
subroutine test_init_defaults(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(bml_case), target :: bc ! The case
  real :: ustar_min_expect ! The default minimum friction velocity [m s-1]

  call test_fixture_init(fx, "bml_defaults", [ character(len=60) :: base_lines ])
  call set_up_case(fx, bc, 2, 2)
  call check(error, bc%CS%initialized, .true., more="the control structure is marked as initialized")
  call check(error, associated(bc%CS%diag), .true., more="the diagnostic handle is stored")
  call check(error, bc%CS%nkml, 2, more="the number of mixed layers is that of the vertical grid")
  call check(error, bc%CS%nkbl, 2, more="the number of buffer layers is the difference of the vertical grid")
  call check_real(error, bc%CS%mstar, 1.2, more="default MSTAR")
  call check_real(error, bc%CS%nstar, 0.15, more="default NSTAR")
  call check_real(error, bc%CS%nstar2, 0.15, more="NSTAR2 is NSTAR by default")
  call check_real(error, bc%CS%bulk_Ri_ML * fx%US%Z_to_L**2, 0.05, rel=.true., thr=1.0e-12, &
                  more="BULK_RI_ML is the 0.05 that the test parameters give")
  call check_real(error, bc%CS%bulk_Ri_convective * fx%US%Z_to_L**2, 0.05, rel=.true., thr=1.0e-12, &
                  more="BULK_RI_CONVECTIVE is BULK_RI_ML by default")
  call check_real(error, bc%CS%TKE_decay, 2.5, more="default TKE_DECAY")
  call check_real(error, bc%CS%vonKar, 0.41, more="default VON_KARMAN_CONST")
  call check_real(error, bc%CS%Hmix_min, 0.0, more="default HMIX_MIN")
  call check_real(error, bc%CS%H_limit_fluxes, 0.0, &
                  more="default DEPTH_LIMIT_FLUXES, which is a tenth of the HMIX_MIN of 0 [m]")
  call check_real(error, bc%CS%Allowed_T_chg * fx%US%C_to_degC, 0.5, rel=.true., thr=1.0e-12, &
                  more="default ALLOWED_DETRAIN_TEMP_CHG [degC]")
  call check_real(error, bc%CS%Allowed_S_chg * fx%US%S_to_ppt, 0.1, rel=.true., thr=1.0e-12, &
                  more="default ALLOWED_DETRAIN_SALT_CHG [ppt]")
  call check_real(error, bc%CS%dT_dS_wt * fx%US%C_to_degC * fx%US%ppt_to_S, 6.0, rel=.true., thr=1.0e-12, &
                  more="default ML_DT_DS_WEIGHT [degC ppt-1]")
  call check_real(error, bc%CS%BL_extrap_lim, -1.0, more="no limit on the extrapolation by default")
  call check_real(error, bc%CS%Hbuffer_min * fx%GV%H_to_m, 5.0, rel=.true., thr=1.0e-12, &
                  more="default BUFFER_LAYER_HMIN_THICK [m]")
  call check_real(error, bc%CS%Hbuffer_rel_min, 0.05, thr=1.0e-15, more="default BUFFER_LAYER_HMIN_REL is 0.1/nkbl")
  call check_real(error, bc%CS%BL_detrain_time * fx%US%T_to_s, 4.0*3600.0, rel=.true., thr=1.0e-12, &
                  more="default BUFFER_LAY_DETRAIN_TIME with two buffer layers [s]")
  call check_real(error, bc%CS%BL_split_rho_tol, 0.1, more="default BUFFER_SPLIT_RHO_TOL")
  call check_real(error, bc%CS%omega * fx%US%s_to_T, 7.2921e-5, rel=.true., thr=1.0e-12, more="default OMEGA [s-1]")
  call check_real(error, bc%CS%omega_frac, 0.0, more="default ML_OMEGA_FRAC")
  ustar_min_expect = 2.0e-4 * 7.2921e-5 * ((fx%GV%Angstrom_Z + fx%GV%dZ_subroundoff) * fx%US%Z_to_m)
  call check_real(error, bc%CS%ustar_min * fx%US%Z_to_m * fx%US%s_to_T, ustar_min_expect, rel=.true., thr=1.0e-10, &
                  more="default BML_USTAR_MIN [m s-1]")
  call check(error, bc%CS%ML_resort, .false., more="no resorting by default")
  call check(error, bc%CS%limit_det, .false., more="no limit on the detrainment by default")
  call check(error, bc%CS%Resolve_Ekman, .false., more="no Ekman resolution by default")
  call check(error, bc%CS%nonBous_energetics, .false., more="Boussinesq energetics in a Boussinesq model")
  call check(error, bc%CS%do_rivermix, .false., more="no river mixing by default")
  call check(error, bc%CS%correct_absorption, .false., more="no correction of the absorption depth by default")
  call check(error, bc%CS%absorb_all_SW, .false., more="shortwave radiation can reach the bottom by default")
  call check(error, bc%CS%convect_mom_bug, .false., more="the convective momentum bug is off by default")
  call check(error, bc%CS%nsw, 1, more="one band of penetrating shortwave radiation")
  call check(error, bc%CS%TKE_diagnostics, .false., more="no TKE diagnostics without diagnostic requests")
  call tear_down_case(fx, bc)
  call test_fixture_end(fx)

  ! One buffer layer has a different default for the detrainment time and the minimum thickness.
  call test_fixture_init(fx, "bml_defaults1", [ character(len=60) :: base_lines, 'HMIX_MIN = 8.0' ])
  call set_up_case(fx, bc, 1, 1)
  call check_real(error, bc%CS%BL_detrain_time * fx%US%T_to_s, 30.0*86400.0, rel=.true., thr=1.0e-12, &
                  more="default BUFFER_LAY_DETRAIN_TIME with one buffer layer [s]")
  call check_real(error, bc%CS%Hbuffer_rel_min, 0.1, thr=1.0e-15, more="default BUFFER_LAYER_HMIN_REL with one layer")
  call check_real(error, bc%CS%H_limit_fluxes * fx%GV%H_to_m, 0.8, rel=.true., thr=1.0e-12, &
                  more="default DEPTH_LIMIT_FLUXES, which is a tenth of the HMIX_MIN of 8 m [m]")
  call tear_down_case(fx, bc)
  call test_fixture_end(fx)
end subroutine test_init_defaults

!> Parameters that are set in the file are used and the ones with units are rescaled
subroutine test_init_params(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(bml_case), target :: bc ! The case

  call test_fixture_init(fx, "bml_params", [ character(len=60) :: base_lines, 'MSTAR = 1.5', 'NSTAR = 0.2', &
      'NSTAR2 = 0.3', 'TKE_DECAY = 3.0', 'VON_KARMAN_CONST = 0.4', 'HMIX_MIN = 5.0', 'LIMIT_BUFFER_DETRAIN = True', &
      'ALLOWED_DETRAIN_TEMP_CHG = 0.3', 'ALLOWED_DETRAIN_SALT_CHG = 0.05', 'ML_DT_DS_WEIGHT = 4.0', &
      'BUFFER_LAYER_EXTRAP_LIMIT = 0.5', 'BUFFER_LAYER_HMIN_THICK = 3.0', 'BUFFER_LAYER_HMIN_REL = 0.07', &
      'BUFFER_LAY_DETRAIN_TIME = 7200.0', 'BUFFER_SPLIT_RHO_TOL = 0.2', 'DEPTH_LIMIT_FLUXES = 2.0', &
      'OMEGA = 7.0e-5', 'ML_OMEGA_FRAC = 0.3', 'ML_RESORT = True', 'ML_PRESORT_NK_CONV_ADJ = 2', &
      'BML_USTAR_MIN = 1.0e-4', 'BML_NONBOUSINESQ = True', 'RESOLVE_EKMAN = True', &
      'CORRECT_ABSORPTION_DEPTH = True', 'DO_RIVERMIX = True', 'RIVERMIX_DEPTH = 10.0', &
      'BULKML_CONV_MOMENTUM_BUG = True', 'ABSORB_ALL_SW = True', 'BULK_RI_CONVECTIVE = 0.2', &
      'LIMIT_BUFFER_DET_DH_SFC = 0.4', 'LIMIT_BUFFER_DET_DH_BATHY = 0.1', 'USE_RIVER_HEAT_CONTENT = True', &
      'USE_CALVING_HEAT_CONTENT = True' ])
  call set_up_case(fx, bc, 1, 2)
  call check(error, bc%CS%nkml, 1, more="one mixed layer")
  call check(error, bc%CS%nkbl, 2, more="two buffer layers")
  call check_real(error, bc%CS%mstar, 1.5, more="MSTAR is read")
  call check_real(error, bc%CS%nstar, 0.2, more="NSTAR is read")
  call check_real(error, bc%CS%nstar2, 0.3, more="NSTAR2 is read")
  call check_real(error, bc%CS%TKE_decay, 3.0, more="TKE_DECAY is read")
  call check_real(error, bc%CS%vonKar, 0.4, more="VON_KARMAN_CONST is read")
  call check_real(error, bc%CS%Hmix_min * fx%GV%H_to_m, 5.0, rel=.true., thr=1.0e-12, more="HMIX_MIN is read [m]")
  call check(error, bc%CS%limit_det, .true., more="LIMIT_BUFFER_DETRAIN is read")
  call check_real(error, bc%CS%Allowed_T_chg * fx%US%C_to_degC, 0.3, rel=.true., thr=1.0e-12, &
                  more="ALLOWED_DETRAIN_TEMP_CHG is read [degC]")
  call check_real(error, bc%CS%Allowed_S_chg * fx%US%S_to_ppt, 0.05, rel=.true., thr=1.0e-12, &
                  more="ALLOWED_DETRAIN_SALT_CHG is read [ppt]")
  call check_real(error, bc%CS%dT_dS_wt * fx%US%C_to_degC * fx%US%ppt_to_S, 4.0, rel=.true., thr=1.0e-12, &
                  more="ML_DT_DS_WEIGHT is read [degC ppt-1]")
  call check_real(error, bc%CS%BL_extrap_lim, 0.5, more="BUFFER_LAYER_EXTRAP_LIMIT is read")
  call check_real(error, bc%CS%Hbuffer_min * fx%GV%H_to_m, 3.0, rel=.true., thr=1.0e-12, &
                  more="BUFFER_LAYER_HMIN_THICK is read [m]")
  call check_real(error, bc%CS%Hbuffer_rel_min, 0.07, more="BUFFER_LAYER_HMIN_REL is read")
  call check_real(error, bc%CS%BL_detrain_time * fx%US%T_to_s, 7200.0, rel=.true., thr=1.0e-12, &
                  more="BUFFER_LAY_DETRAIN_TIME is read [s]")
  call check_real(error, bc%CS%BL_split_rho_tol, 0.2, more="BUFFER_SPLIT_RHO_TOL is read")
  call check_real(error, bc%CS%H_limit_fluxes * fx%GV%H_to_m, 2.0, rel=.true., thr=1.0e-12, &
                  more="DEPTH_LIMIT_FLUXES is read [m]")
  call check_real(error, bc%CS%omega * fx%US%s_to_T, 7.0e-5, rel=.true., thr=1.0e-12, more="OMEGA is read [s-1]")
  call check_real(error, bc%CS%omega_frac, 0.3, more="ML_OMEGA_FRAC is read")
  call check(error, bc%CS%ML_resort, .true., more="ML_RESORT is read")
  call check(error, bc%CS%ML_presort_nz_conv_adj, 2, more="ML_PRESORT_NK_CONV_ADJ is read")
  call check_real(error, bc%CS%ustar_min * fx%US%Z_to_m * fx%US%s_to_T, 1.0e-4, rel=.true., thr=1.0e-12, &
                  more="BML_USTAR_MIN is read [m s-1]")
  call check(error, bc%CS%nonBous_energetics, .true., more="BML_NONBOUSINESQ is read")
  call check(error, bc%CS%Resolve_Ekman, .true., more="RESOLVE_EKMAN is read")
  call check(error, bc%CS%correct_absorption, .true., more="CORRECT_ABSORPTION_DEPTH is read")
  call check(error, bc%CS%do_rivermix, .true., more="DO_RIVERMIX is read")
  call check_real(error, bc%CS%rivermix_depth * fx%GV%H_to_m, 10.0, rel=.true., thr=1.0e-12, &
                  more="RIVERMIX_DEPTH is read [m]")
  call check(error, bc%CS%convect_mom_bug, .true., more="BULKML_CONV_MOMENTUM_BUG is read")
  call check(error, bc%CS%absorb_all_SW, .true., more="ABSORB_ALL_SW is read")
  call check_real(error, bc%CS%bulk_Ri_convective * fx%US%Z_to_L**2, 0.2, rel=.true., thr=1.0e-12, &
                  more="BULK_RI_CONVECTIVE is read")
  call check_real(error, bc%CS%lim_det_dH_sfc, 0.4, more="LIMIT_BUFFER_DET_DH_SFC is read")
  call check_real(error, bc%CS%lim_det_dH_bathy, 0.1, more="LIMIT_BUFFER_DET_DH_BATHY is read")
  call check(error, bc%CS%use_river_heat_content, .true., more="USE_RIVER_HEAT_CONTENT is read")
  call check(error, bc%CS%use_calving_heat_content, .true., more="USE_CALVING_HEAT_CONTENT is read")
  call tear_down_case(fx, bc)
  call test_fixture_end(fx)
end subroutine test_init_params

!> Without mixed layers in the vertical grid the initialization only marks the structure as initialized and the
!! mixed layer step returns at once, leaving the layers, the entrainments and the diagnosed depths alone.
subroutine test_inactive(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(bml_case), target :: bc ! The case
  type(bulkmixedlayer_CS) :: CS_off ! The control structure of an inactive mixed layer
  integer :: is, js

  call test_fixture_init(fx, "bml_inactive", [ character(len=60) :: base_lines ])
  call set_up_case(fx, bc, 1, 1)
  is = fx%G%isc ; js = fx%G%jsc
  call bulkmixedlayer_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS_off)
  call check(error, CS_off%initialized, .true., more="the control structure is initialized")
  fx%GV%nkml = 0
  call bulkmixedlayer_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS_off)
  call check(error, CS_off%initialized, .true., more="the control structure is initialized without mixed layers")
  call set_ustar(fx, bc, 1, 0.05)
  call set_heating(fx, bc, 1, -200.0)
  bc%st%ea(:,:,:) = 0.0 ; bc%st%eb(:,:,:) = 0.0
  call run_bml(fx, bc)
  call check_real(error, maxval(abs(bc%st%h - bc%h0)) * fx%GV%H_to_m, 0.0, thr=0.0, &
                  more="thicknesses are not changed without mixed layers [m]")
  call check_real(error, maxval(abs(bc%st%ea)) + maxval(abs(bc%st%eb)), 0.0, thr=0.0, &
                  more="there is no entrainment without mixed layers")
  call check_real(error, maxval(abs(bc%st%tv%T - bc%T0)) * fx%US%C_to_degC, 0.0, thr=0.0, &
                  more="temperatures are not changed without mixed layers [degC]")
  call check_real(error, maxval(abs(bc%Hml)), 0.0, thr=0.0, more="no mixed layer thickness is returned")
  call tear_down_case(fx, bc)
  call test_fixture_end(fx)
end subroutine test_inactive

! ----------------------------------------------------------------------------------------------------------------
!  Entrainment and detrainment
! ----------------------------------------------------------------------------------------------------------------

!> With no wind (the friction velocity is limited from below to a tiny value) and no surface fluxes a stable column
!! has nothing to mix, so with one mixed layer the layers, temperatures and salinities do not change and the mixed
!! layer is the first layer.  With two mixed layers they are only made equally thick, and the water that is left over
!! from the second goes into the buffer layers, which conserves the mass, heat and salt of the column.
subroutine test_no_forcing(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(bml_case), target :: bc ! The case
  integer :: nkml, nkbl, i, j, k, is, js
  character(len=24) :: lab ! A label for the configuration

  do nkml=1,2 ; do nkbl=1,2
    write(lab, '("nkml=",i1,", nkbl=",i1)') nkml, nkbl
    call test_fixture_init(fx, "bml_noforce_"//to_string(nkml)//to_string(nkbl), [ character(len=60) :: base_lines ])
    call set_up_case(fx, bc, nkml, nkbl)
    is = fx%G%isc ; js = fx%G%jsc
    call run_bml(fx, bc)
    call check_result(error, fx, bc, trim(lab)//", no forcing", dmass=[0.0, 0.0, 0.0, 0.0], &
                      dheat=[0.0, 0.0, 0.0, 0.0], dsalt=[0.0, 0.0, 0.0, 0.0])
    call check_real(error, bc%Hml(is,js) * fx%GV%H_to_m, layer_m, thr=1.0e-8, &
                    more=trim(lab)//": the mixed layer is the first layer [m]")
    call check_real(error, bc%BLD(is,js) * fx%US%Z_to_m, layer_m, thr=1.0e-8, &
                    more=trim(lab)//": the mixed layer depth is the first layer [m]")
    call check_real(error, maxval(abs(bc%st%tv%T - bc%T0)) * fx%US%C_to_degC, 0.0, thr=1.0e-9, &
                    more=trim(lab)//": the temperature is unchanged [degC]")
    if (nkml == 1) then
      call check_real(error, maxval(abs(bc%st%h - bc%h0)) * fx%GV%H_to_m, 0.0, thr=1.0e-8, &
                      more=trim(lab)//": the thicknesses are unchanged [m]")
      call check_real(error, maxval(abs(bc%st%tv%S - bc%S0)) * fx%US%S_to_ppt, 0.0, thr=1.0e-9, &
                      more=trim(lab)//": the salinity is unchanged [ppt]")
      call check_real(error, maxval(abs(bc%st%ea(is:fx%G%iec,js:fx%G%jec,:))) * fx%GV%H_to_m, 0.0, thr=1.0e-8, &
                      more=trim(lab)//": there is no entrainment from above [m]")
      call check_real(error, maxval(abs(bc%st%eb(is:fx%G%iec,js:fx%G%jec,:))) * fx%GV%H_to_m, 0.0, thr=1.0e-8, &
                      more=trim(lab)//": there is no entrainment from below [m]")
    else
      do j=js,fx%G%jec ; do i=is,fx%G%iec
        call check_real(error, (bc%st%h(i,j,1) - bc%st%h(i,j,2)) * fx%GV%H_to_m, 0.0, thr=1.0e-8, &
                        more=trim(lab)//": the two mixed layers are equally thick [m]")
        call check_real(error, bc%st%h(i,j,1) * fx%GV%H_to_m, 0.5 * layer_m, thr=1.0e-8, &
                        more=trim(lab)//": each mixed layer is half of the 20 m mixed layer [m]")
      enddo ; enddo
    endif
    call tear_down_case(fx, bc)
    call test_fixture_end(fx)
  enddo ; enddo
end subroutine test_no_forcing

!> Wind stirring alone, with a stable column and one mixed layer: the first layer is the mixed layer and entrains the
!! second layer, which is 0.5 kg m-3 denser, with the TKE mstar ustar^3 dt, so that it entrains h_e = TKE / dRL with
!! dRL = g h1 (R2 - R1) / (2 Rho0).  The entrained thickness grows as the cube of the friction velocity, the mixed
!! layer takes up thickness-weighted salinity (the temperatures are equal), the buffer layer loses what the mixed layer
!! gains, and the gain of potential energy of the column is the TKE that was used, Rho0 TKE.
subroutine test_wind_entrainment(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(bml_case), target :: bc ! The case
  real :: ustar(4) ! The friction velocity of each column [m s-1]
  real :: h_ent, tke, dRL, S_exp, rho1, rho2, dpe ! The entrainment [m], the TKE [m3 s-2], the work per unit of
                   ! entrainment [m2 s-2], the expected salinity [ppt], the densities and the PE gain [kg m-3], [J m-2]
  integer :: i, is, js

  call test_fixture_init(fx, "bml_wind", [ character(len=60) :: base_lines ])
  call set_up_case(fx, bc, 1, 1)
  is = fx%G%isc ; js = fx%G%jsc
  ustar = [0.01, 0.02, 0.03, 0.04]
  do i=1,4 ; call set_ustar(fx, bc, i, ustar(i)) ; enddo
  call run_bml(fx, bc)
  call check_result(error, fx, bc, "wind", dmass=[0.0, 0.0, 0.0, 0.0], dheat=[0.0, 0.0, 0.0, 0.0], &
                    dsalt=[0.0, 0.0, 0.0, 0.0])
  rho1 = col_rho0(fx, bc, is, js, 1) ; rho2 = col_rho0(fx, bc, is, js, 2)
  call check_real(error, rho1, 1034.0, thr=1.0e-12, more="the first layer is at 1034.0 kg m-3")
  call check_real(error, rho2, 1034.5, thr=1.0e-12, more="the second layer is at 1034.5 kg m-3")
  do i=1,4
    tke = mstar * ustar(i)**3 * dt_s
    dRL = 0.5 * g_mks(fx) / Rho0_mks * layer_m * (rho2 - rho1)
    h_ent = tke / dRL
    S_exp = (layer_m * bc%S0(is,js,1) + h_ent * bc%S0(is,js,2) / fx%GV%H_to_m) / (layer_m + h_ent)
    S_exp = (layer_m * (bc%S0(is,js,1) * fx%US%S_to_ppt) + h_ent * (bc%S0(is,js,2) * fx%US%S_to_ppt)) / &
            (layer_m + h_ent)
    call check_real(error, bc%Hml(is+i-1,js) * fx%GV%H_to_m, layer_m + h_ent, rel=.true., thr=1.0e-9, &
                    more="the mixed layer thickness is the first layer plus TKE/dRL [m]")
    call check_real(error, bc%BLD(is+i-1,js) * fx%US%Z_to_m, layer_m + h_ent, rel=.true., thr=1.0e-9, &
                    more="the mixed layer depth is the first layer plus TKE/dRL [m]")
    call check_real(error, bc%st%h(is+i-1,js,1) * fx%GV%H_to_m, layer_m + h_ent, rel=.true., thr=1.0e-9, &
                    more="the first layer is the mixed layer [m]")
    call check_real(error, bc%st%h(is+i-1,js,2) * fx%GV%H_to_m, layer_m - h_ent, rel=.true., thr=1.0e-9, &
                    more="the buffer layer loses what the mixed layer gains [m]")
    call check_real(error, bc%st%eb(is+i-1,js,1) * fx%GV%H_to_m, h_ent, rel=.true., thr=1.0e-9, &
                    more="the entrainment from below into the mixed layer [m]")
    call check_real(error, bc%st%ea(is+i-1,js,2) * fx%GV%H_to_m, 0.0, thr=1.0e-9, &
                    more="nothing is detrained into the buffer layer [m]")
    call check_real(error, bc%st%tv%S(is+i-1,js,1) * fx%US%S_to_ppt, S_exp, rel=.true., thr=1.0e-9, &
                    more="the mixed layer salinity is the thickness-weighted mean [ppt]")
    call check_real(error, bc%st%tv%S(is+i-1,js,2) * fx%US%S_to_ppt, bc%S0(is,js,2) * fx%US%S_to_ppt, &
                    rel=.true., thr=1.0e-12, more="the buffer layer salinity is unchanged [ppt]")
    dpe = col_pe(fx, bc, is+i-1, js, .false.) - col_pe(fx, bc, is+i-1, js, .true.)
    call check_real(error, dpe / Rho0_mks, tke, rel=.true., thr=1.0e-7, &
                    more="the potential energy gain of the column is the TKE that was used [m3 s-2]")
  enddo
  call check_real(error, (bc%Hml(is+3,js) - fx%GV%m_to_H*layer_m) / (bc%Hml(is+1,js) - fx%GV%m_to_H*layer_m), 8.0, &
                  rel=.true., thr=1.0e-8, more="doubling the friction velocity gives eight times the entrainment")
  call tear_down_case(fx, bc)
  call test_fixture_end(fx)
end subroutine test_wind_entrainment

!> Surface cooling of a stable column with one mixed layer and one buffer layer.  A heat loss of X degC m raises the
!! integral of the density of the mixed layer by 0.2 X and, in the columns here, the mixed layer then entrains whole
!! layers by convection while it is denser than the next layer.  Each entrained layer releases the potential energy
!! g h (R_tot - R h_mix) / (2 Rho0), of which the fraction nstar drives further entrainment as for the wind.
!! The columns lose 0, 40, 100 and 300 degC m of heat.  Working through the layers of 20 m and densities 1034.0,
!! 1034.5, 1036.0 and 1036.5 kg m-3 (K stands for g / (2 Rho0)) gives mixed layers of 20 m, 32 m, 41.8 m and 63.25 m:
!!   X = 40: convection takes layer 1 (releasing 160 K) and stops, since 20 * 1034.0 + 0.2 * 40 < 20 * 1034.5; the
!!       TKE of 0.15 * 160 K entrains 24 / 2 = 12 m of layer 2 (dRL = 2 K).
!!   X = 100: convection takes layers 1 and 2 (400 K + 200 K), and the TKE of 90 K entrains 90 / 50 = 1.8 m of layer 3.
!!   X = 300: convection takes layers 1 to 3 (1200 K + 1000 K + 0 K, since layer 3 is entrained by TKE), the TKE of
!!       330 K
!!       entrains layer 3 completely (using 200 K) and 130 / 40 = 3.25 m of layer 4.
subroutine test_convection(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(bml_case), target :: bc ! The case
  real :: X(4), Hml_exp(4) ! The heat loss [degC m] and expected mixed layer thickness [m]
  real :: Rtot, Htot_ml, S_tot, T_exp, S_exp ! The expected thickness-weighted integral of density, thickness,
                   ! salinity integral and mixed layer temperature and salinity [kg m-2], [m], [ppt m], [degC], [ppt]
  integer :: i, k, is, js, nfull

  call test_fixture_init(fx, "bml_convection", [ character(len=60) :: base_lines ])
  call set_up_case(fx, bc, 1, 1)
  is = fx%G%isc ; js = fx%G%jsc
  X = [0.0, 40.0, 100.0, 300.0]
  Hml_exp = [20.0, 32.0, 41.8, 63.25]
  do i=1,4 ; call set_heating(fx, bc, i, -X(i)) ; enddo
  call run_bml(fx, bc)
  call check_result(error, fx, bc, "cooling", dmass=[0.0, 0.0, 0.0, 0.0], dheat=-X, dsalt=[0.0, 0.0, 0.0, 0.0])
  do i=1,4
    call check_real(error, bc%Hml(is+i-1,js) * fx%GV%H_to_m, Hml_exp(i), rel=.true., thr=1.0e-9, &
                    more="the mixed layer thickness after convection and TKE entrainment [m]")
    ! The mixed layer holds the whole layers that are listed, and the part of the next one that the TKE entrained.
    nfull = 1 ; if (X(i) > 40.0) nfull = 2 ; if (X(i) > 100.0) nfull = 3
    Rtot = 0.0 ; Htot_ml = 0.0 ; S_tot = 0.0
    do k=1,nfull
      Htot_ml = Htot_ml + layer_m
      Rtot = Rtot + layer_m * col_rho0(fx, bc, is, js, k)
      S_tot = S_tot + layer_m * (bc%S0(is,js,k) * fx%US%S_to_ppt)
    enddo
    Rtot = Rtot + 0.2 * X(i) + (Hml_exp(i) - Htot_ml) * col_rho0(fx, bc, is, js, nfull+1)
    S_tot = S_tot + (Hml_exp(i) - Htot_ml) * (bc%S0(is,js,nfull+1) * fx%US%S_to_ppt)
    T_exp = 10.0 - X(i) / Hml_exp(i) ; S_exp = S_tot / Hml_exp(i)
    ! The temperatures of the entrained layers are all 10 degC, so the mixed layer is that temperature, cooled by X.
    call check_real(error, bc%st%tv%T(is+i-1,js,1) * fx%US%C_to_degC, T_exp, rel=.true., thr=1.0e-9, &
                    more="the mixed layer temperature is the mean of what it absorbed less the cooling [degC]")
    call check_real(error, bc%st%tv%S(is+i-1,js,1) * fx%US%S_to_ppt, S_exp, rel=.true., thr=1.0e-9, &
                    more="the mixed layer salinity is the mean of what it absorbed [ppt]")
    call check_real(error, col_rho(fx, bc, is+i-1, js, 1) * Hml_exp(i), Rtot, rel=.true., thr=1.0e-9, &
                    more="the mixed layer density is the mean of what it absorbed plus the cooling effect [kg m-2]")
    call check_real(error, bc%BLD(is+i-1,js) * fx%US%Z_to_m, Hml_exp(i), rel=.true., thr=1.0e-9, &
                    more="the mixed layer depth after cooling [m]")
    if (i > 1) call check(error, bc%Hml(is+i-1,js) > bc%Hml(is+i-2,js), .true., &
                          more="more cooling gives a deeper mixed layer")
  enddo
  call tear_down_case(fx, bc)
  call test_fixture_end(fx)
end subroutine test_convection

!> Heating of a column with wind.  The warmed mixed layer is lighter than the water below it, so the TKE of the wind
!! can only entrain until the work against buoyancy uses it up, which gives the Monin-Obukhov depth of the mixed layer
!! h = 2 Rho0 TKE / (g 0.2 X), with X [degC m] the heat gain, TKE = mstar ustar^3 dt and 0.2 kg m-3 degC-1 the thermal
!! expansion of the equation of state.  The mixed layer then has the temperature T1 + X / h, and the rest of the first
!! layer, which is a denser than the mixed layer, merges into the buffer layer below.  The columns here have
!! (ustar, X) of (0.005, 0.0436), (0.005, 0.0872), (0.005, 0.1744) and (0.0025, 0.0436) for twice the heat gain and
!! four times the heat gain (heat fluxes of 100, 200 and 400 W m-2).
subroutine test_heating(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(bml_case), target :: bc ! The case
  real :: ustar(4), X(4) ! The friction velocity [m s-1] and the heat gain [degC m] in each column
  real :: h_mo, h_bl, S_bl ! The Monin-Obukhov depth [m], the buffer layer thickness [m] and salinity [ppt]
  integer :: i, is, js

  call test_fixture_init(fx, "bml_heating", [ character(len=60) :: base_lines ])
  call set_up_case(fx, bc, 1, 1)
  is = fx%G%isc ; js = fx%G%jsc
  ustar = [0.005, 0.005, 0.005, 0.0025]
  X = [100.0, 200.0, 400.0, 100.0] * dt_s / (Rho0_mks * Cp_mks)
  do i=1,4 ; call set_ustar(fx, bc, i, ustar(i)) ; call set_heating(fx, bc, i, X(i)) ; enddo
  call run_bml(fx, bc)
  call check_result(error, fx, bc, "heating", dmass=[0.0, 0.0, 0.0, 0.0], dheat=X, dsalt=[0.0, 0.0, 0.0, 0.0])
  do i=1,4
    h_mo = 2.0 * Rho0_mks * (mstar * ustar(i)**3 * dt_s) / (g_mks(fx) * 0.2 * X(i))
    call check_real(error, bc%Hml(is+i-1,js) * fx%GV%H_to_m, h_mo, rel=.true., thr=1.0e-7, &
                    more="the mixed layer is the Monin-Obukhov depth [m]")
    call check(error, bc%Hml(is+i-1,js) < bc%h0(is,js,1), .true., more="heating makes the mixed layer shoal")
    call check_real(error, bc%st%tv%T(is+i-1,js,1) * fx%US%C_to_degC, 10.0 + X(i) / h_mo, rel=.true., thr=1.0e-7, &
                    more="the heat is all in the mixed layer [degC]")
    call check_real(error, bc%st%h(is+i-1,js,1) * fx%GV%H_to_m, h_mo, rel=.true., thr=1.0e-7, &
                    more="the first layer is the mixed layer [m]")
    ! The rest of the first layer is denser than the mixed layer and moves into the buffer layer.
    h_bl = layer_m - h_mo + layer_m
    S_bl = ((layer_m - h_mo) * (bc%S0(is,js,1) * fx%US%S_to_ppt) + layer_m * (bc%S0(is,js,2) * fx%US%S_to_ppt)) / h_bl
    call check_real(error, bc%st%h(is+i-1,js,2) * fx%GV%H_to_m, h_bl, rel=.true., thr=1.0e-7, &
                    more="the buffer layer receives the rest of the first layer [m]")
    call check_real(error, bc%st%tv%S(is+i-1,js,2) * fx%US%S_to_ppt, S_bl, rel=.true., thr=1.0e-7, &
                    more="the buffer layer salinity is the mean of what it holds [ppt]")
    call check_real(error, bc%st%tv%T(is+i-1,js,2) * fx%US%C_to_degC, 10.0, rel=.true., thr=1.0e-9, &
                    more="the buffer layer is at the original temperature [degC]")
  enddo
  call check_real(error, bc%Hml(is,js) / bc%Hml(is+1,js), 2.0, rel=.true., thr=1.0e-7, &
                  more="twice the heating gives half the Monin-Obukhov depth")
  call check_real(error, bc%Hml(is,js) / bc%Hml(is+3,js), 8.0, rel=.true., thr=1.0e-7, &
                  more="half the friction velocity gives an eighth of the Monin-Obukhov depth")
  call tear_down_case(fx, bc)
  call test_fixture_end(fx)
end subroutine test_heating

!> With a minimum mixed layer depth HMIX_MIN, a heated column with no wind still has a mixed layer of that depth,
!! which holds the heat, so the temperature is T1 + X / HMIX_MIN.
subroutine test_hmix_min(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(bml_case), target :: bc ! The case
  real :: X ! The heat gain [degC m]
  integer :: is, js

  call test_fixture_init(fx, "bml_hmixmin", [ character(len=60) :: base_lines, 'HMIX_MIN = 8.0' ])
  call set_up_case(fx, bc, 1, 1)
  is = fx%G%isc ; js = fx%G%jsc
  X = 100.0 * dt_s / (Rho0_mks * Cp_mks)
  call set_heating(fx, bc, 1, X)
  call set_heating(fx, bc, 2, X)
  call set_ustar(fx, bc, 1, 0.0)
  call set_ustar(fx, bc, 2, 0.002)
  call run_bml(fx, bc)
  call check_result(error, fx, bc, "HMIX_MIN", dheat=[X, X, 0.0, 0.0])
  call check_real(error, bc%Hml(is,js) * fx%GV%H_to_m, 8.0, rel=.true., thr=1.0e-9, &
                  more="the mixed layer has the minimum depth without wind [m]")
  call check_real(error, bc%Hml(is+1,js) * fx%GV%H_to_m, 8.0, rel=.true., thr=1.0e-9, &
                  more="the mixed layer has the minimum depth if the wind cannot deepen it [m]")
  call check_real(error, bc%st%tv%T(is,js,1) * fx%US%C_to_degC, 10.0 + X / 8.0, rel=.true., thr=1.0e-9, &
                  more="the heat is spread over the minimum mixed layer depth [degC]")
  call check_real(error, bc%Hml(is+2,js) * fx%GV%H_to_m, layer_m, rel=.true., thr=1.0e-9, &
                  more="a column that is not heated keeps the first layer as its mixed layer [m]")
  call tear_down_case(fx, bc)
  call test_fixture_end(fx)
end subroutine test_hmix_min

!> After strong cooling the mixed layer has entrained all of the layers that are lighter than the interior layers, and
!! it detrains water into the buffer layers only to the extent that the buffer layers have a minimum thickness: 10%
!! of the mixed layer thickness with one buffer layer, and with two buffer layers the smaller of BUFFER_LAYER_HMIN_REL
!! (5% here) times the mixed layer thickness and BUFFER_LAYER_HMIN_THICK, in each.  The mixed layers are the rest of
!! the thickness, divided equally.  The cooling of 100 degC m of layers of 20 m makes a mixed layer of 41.8 m, 61.09 m
!! or 80.79 m for 2, 3 or 4 mixed and buffer layers, as in test_convection.
subroutine test_buffer_layers(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(bml_case), target :: bc ! The case
  real :: Hml, h_buf, h_ml_layer ! The mixed layer thickness before detrainment, the buffer layer thickness and
                                 ! thickness of each mixed layer [m]
  real :: R_ml, R_next, hmin_thick ! The density of the mixed layer and of the water below it [kg m-3] and the cap [m]
  real, parameter :: Hml_exp(3) = [41.8, 61.0909090909091, 80.7894736842105]
                                 ! The mixed layer thickness for 2, 3 and 4 mixed and buffer layers [m]
  integer :: nkml, nkbl, pass, k, is, js
  character(len=40) :: lab ! A label for the configuration
  character(len=60) :: cap_line(1) ! The line that sets the cap on the buffer layer thickness

  do pass=1,2
    do nkml=1,2 ; do nkbl=1,2
      write(lab, '("nkml=",i1,", nkbl=",i1,", cap ",i1)') nkml, nkbl, pass
      hmin_thick = 5.0 ; cap_line(1) = 'BUFFER_LAYER_HMIN_THICK = 5.0'
      if (pass == 2) then ; hmin_thick = 2.0 ; cap_line(1) = 'BUFFER_LAYER_HMIN_THICK = 2.0' ; endif
      call test_fixture_init(fx, "bml_buffer_"//to_string(nkml)//to_string(nkbl)//to_string(pass), &
                             [ character(len=60) :: base_lines, cap_line ])
      call set_up_case(fx, bc, nkml, nkbl)
      is = fx%G%isc ; js = fx%G%jsc
      call set_heating(fx, bc, 1, -100.0)
      call run_bml(fx, bc)
      call check_result(error, fx, bc, trim(lab), dmass=[0.0, 0.0, 0.0, 0.0], dheat=[-100.0, 0.0, 0.0, 0.0], &
                        dsalt=[0.0, 0.0, 0.0, 0.0])
      Hml = bc%Hml(is,js) * fx%GV%H_to_m
      ! With one buffer layer it is 10% of the mixed layer, and with two each is the smaller of 5% of the mixed layer
      ! and the cap.
      h_buf = 0.1 * Hml ; if (nkbl == 2) h_buf = min(0.05 * Hml, hmin_thick)
      h_ml_layer = (Hml - real(nkbl) * h_buf) / real(nkml)
      ! The cooled water takes in everything down to the interior layer 3 or 4 (nkmb+1) when it is at least that dense;
      ! the thickness is that of the mixed layer plus the buffer layers, which are all absorbed.
      call check_real(error, bc%Hml(is,js) * fx%GV%H_to_m, Hml_exp(nkml+nkbl-1), rel=.true., thr=1.0e-8, &
                      more=trim(lab)//": the mixed layer thickness [m]")
      do k=1,nkml
        call check_real(error, bc%st%h(is,js,k) * fx%GV%H_to_m, h_ml_layer, rel=.true., thr=1.0e-8, &
                        more=trim(lab)//": the mixed layers share the rest of the surface region [m]")
      enddo
      do k=nkml+1,nkml+nkbl
        call check_real(error, bc%st%h(is,js,k) * fx%GV%H_to_m, h_buf, rel=.true., thr=1.0e-8, &
                        more=trim(lab)//": the buffer layers have the minimum thickness [m]")
        call check_real(error, bc%st%tv%T(is,js,k) * fx%US%C_to_degC, bc%st%tv%T(is,js,1) * fx%US%C_to_degC, &
                        rel=.true., thr=1.0e-9, &
                        more=trim(lab)//": the detrained water is that of the mixed layer [degC]")
      enddo
      R_ml = col_rho(fx, bc, is, js, 1) ; R_next = col_rho(fx, bc, is, js, nkml+nkbl+1)
      call check(error, R_ml < R_next, .true., more=trim(lab)//": the mixed layer is lighter than the interior layer")
      call tear_down_case(fx, bc)
      call test_fixture_end(fx)
    enddo ; enddo
  enddo
end subroutine test_buffer_layers

!> Every combination of mixed and buffer layers (one or two of each) with surface heating, cooling, evaporation,
!! precipitation, salt fluxes and wind in different columns conserves the mass, heat and salt of each column apart from
!! the surface fluxes.  Evaporation and precipitation are at the temperature of the surface layer, which is the same as
!! that of all of the layers here, and precipitation and evaporation bring no salt and take none, so the changes of the
!! column integrals are known exactly.  The water fluxes are run with the net flux aggregated and not.
subroutine test_budgets(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(bml_case), target :: bc ! The case
  real :: X(4), E(4), P(4), F(4), dm(4), dh(4), ds(4) ! The heat gain [degC m], evaporation, precipitation and salt
                   ! flux [kg m-2 s-1], and the resulting changes in the column integrals [m], [degC m], [ppt m]
  integer :: nkml, nkbl, agg, i
  character(len=40) :: lab ! A label for the configuration
  logical :: aggregate ! True to aggregate the freshwater fluxes

  X = [-100.0, 50.0, -20.0, -60.0]
  E = [0.0, 0.05, 0.0, 0.03]
  P = [0.0, 0.0, 0.05, 0.02]
  F = [0.0, 0.0, 1.0e-3, 0.0]
  dm = (P - E) * dt_s / Rho0_mks
  dh = X + 10.0 * dm
  ds = F * dt_s * 1000.0 / Rho0_mks
  do agg=0,1
    aggregate = (agg == 1)
    do nkml=1,2 ; do nkbl=1,2
      write(lab, '("nkml=",i1,", nkbl=",i1,", aggregate ",i1)') nkml, nkbl, agg
      call test_fixture_init(fx, "bml_budget_"//to_string(nkml)//to_string(nkbl)//to_string(agg), &
                             [ character(len=60) :: base_lines ])
      call set_up_case(fx, bc, nkml, nkbl)
      do i=1,4
        call set_heating(fx, bc, i, X(i))
        call set_water(fx, bc, i, E(i), P(i))
        bc%st%fluxes%salt_flux(fx%G%isc+i-1,:) = F(i) * (fx%US%kg_m3_to_R * fx%US%m_to_Z * fx%US%T_to_s)
      enddo
      call set_ustar(fx, bc, 1, 0.01) ; call set_ustar(fx, bc, 2, 0.02) ; call set_ustar(fx, bc, 3, 0.03)
      call set_ustar(fx, bc, 4, 0.005)
      call run_bml(fx, bc, aggregate)
      call check_result(error, fx, bc, trim(lab), dmass=dm, dheat=dh, dsalt=ds)
      call tear_down_case(fx, bc)
      call test_fixture_end(fx)
    enddo ; enddo
  enddo
end subroutine test_budgets

!> Penetrating shortwave radiation, of which 60% decays with a 30 m scale, heats the water below the mixed layer
!! too.  With ABSORB_ALL_SW all of the shortwave radiation is absorbed in the column, so that the column gains the whole
!! heat flux, while without it what reaches the bottom of the column, exp(-100/30) of the penetrating part, is lost.
!! Heating by penetrating radiation takes less TKE to mix than surface heating, so the mixed layer is deeper than
!! with the same flux at the surface.
subroutine test_pen_sw(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(bml_case), target :: bc ! The case
  real, allocatable :: Hml_sw(:) ! The mixed layer thicknesses with the shortwave radiation [m]
  real :: sw, lw, heat_in, heat_lost, X_pen ! The shortwave and other fluxes [W m-2] and the heat flux in
                   ! and lost through the bottom [degC m] and a heat gain [degC m]
  integer :: pass, i, is, js, nkml, nkbl
  character(len=60) :: lines(2) ! The parameters of this case
  character(len=24) :: lab ! A label for the case

  sw = 200.0 ; lw = -50.0
  allocate(Hml_sw(8))
  do pass=1,4
    nkml = 1 ; nkbl = 1 ; if (pass >= 3) then ; nkml = 2 ; nkbl = 2 ; endif
    lines(1) = 'ABSORB_ALL_SW = True' ; if (mod(pass,2) == 0) lines(1) = 'ABSORB_ALL_SW = False'
    lines(2) = 'CORRECT_ABSORPTION_DEPTH = False'
    write(lab, '("shortwave pass ",i1)') pass
    call test_fixture_init(fx, "bml_pensw_"//to_string(pass), [ character(len=60) :: base_lines, lines ])
    call set_up_case(fx, bc, nkml, nkbl)
    is = fx%G%isc ; js = fx%G%jsc
    bc%st%fluxes%sw(:,:) = sw * fx%US%W_m2_to_QRZ_T
    bc%st%fluxes%lw(:,:) = lw * fx%US%W_m2_to_QRZ_T
    bc%optics%sw_pen_band(1,:,:) = 0.6 * sw * fx%US%W_m2_to_QRZ_T
    do i=1,4 ; call set_ustar(fx, bc, i, 0.005*real(i)) ; enddo
    call run_bml(fx, bc)
    heat_in = (sw + lw) * dt_s / (Rho0_mks * Cp_mks)
    ! The penetrating radiation that gets to the bottom: the opacity of 1/30 m-1 acts over the 100 m of the column.
    heat_lost = 0.0 ; if (mod(pass,2) == 0) heat_lost = 0.6 * sw * dt_s / (Rho0_mks * Cp_mks) * exp(-100.0/30.0)
    call check_result(error, fx, bc, trim(lab), dmass=[0.0, 0.0, 0.0, 0.0], &
                      dheat=[(heat_in - heat_lost, i=1,4)], dsalt=[0.0, 0.0, 0.0, 0.0])
    do i=1,4
      call check(error, bc%Hml(is+i-1,js) > 0.0, .true., more=trim(lab)//": there is a mixed layer")
    enddo
    Hml_sw(2*(pass-1)+1) = bc%Hml(is+2,js) * fx%GV%H_to_m
    call tear_down_case(fx, bc)
    call test_fixture_end(fx)
  enddo
  ! The same net surface heating without any penetration, for comparison.
  call test_fixture_init(fx, "bml_pensw_0", [ character(len=60) :: base_lines ])
  call set_up_case(fx, bc, 1, 1)
  bc%st%fluxes%sw(:,:) = sw * fx%US%W_m2_to_QRZ_T
  bc%st%fluxes%lw(:,:) = lw * fx%US%W_m2_to_QRZ_T
  do i=1,4 ; call set_ustar(fx, bc, i, 0.005*real(i)) ; enddo
  call run_bml(fx, bc)
  X_pen = bc%Hml(is+2,js) * fx%GV%H_to_m
  call check(error, Hml_sw(1) > X_pen, .true., &
             more="penetrating radiation gives a deeper mixed layer than surface heating")
  call tear_down_case(fx, bc)
  call test_fixture_end(fx)
end subroutine test_pen_sw

!> Under an ice shelf the friction velocity is the average, weighted by the shelf fraction, of the ocean and ice shelf
!! values.  The entrainment of the wind-stirred mixed layer (see test_wind_entrainment) follows the cube of the
!! combined friction velocity.
subroutine test_shelf_ustar(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(bml_case), target :: bc ! The case
  real :: frac(4), u_ocn, u_shelf, u_eff, dRL, h_ent ! The shelf fraction [nondim], the two friction velocities and
                   ! the effective one [m s-1], the work per unit of entrainment [m2 s-2] and the entrainment [m]
  integer :: i, is, js

  call test_fixture_init(fx, "bml_shelf", [ character(len=60) :: base_lines ])
  call set_up_case(fx, bc, 1, 1, shelf=.true.)
  is = fx%G%isc ; js = fx%G%jsc
  frac = [0.0, 0.5, 1.0, 0.25]
  u_ocn = 0.01 ; u_shelf = 0.03
  do i=1,4
    call set_ustar(fx, bc, i, u_ocn)
    bc%st%fluxes%ustar_shelf(is+i-1,:) = u_shelf * fx%US%m_to_Z * fx%US%T_to_s
    bc%st%fluxes%frac_shelf_h(is+i-1,:) = frac(i)
  enddo
  call run_bml(fx, bc)
  call check_result(error, fx, bc, "shelf", dmass=[0.0, 0.0, 0.0, 0.0])
  do i=1,4
    u_eff = (1.0 - frac(i)) * u_ocn + frac(i) * u_shelf
    dRL = 0.5 * g_mks(fx) / Rho0_mks * layer_m * 0.5
    h_ent = mstar * u_eff**3 * dt_s / dRL
    call check_real(error, bc%Hml(is+i-1,js) * fx%GV%H_to_m, layer_m + h_ent, rel=.true., thr=1.0e-9, &
                    more="the mixed layer is deepened by the friction velocity weighted with the shelf [m]")
  enddo
  call tear_down_case(fx, bc)
  call test_fixture_end(fx)
end subroutine test_shelf_ustar

!> With a Coriolis parameter f the TKE decays with depth, and with RESOLVE_EKMAN and two mixed layers the thickness of
!! the top mixed layer is H / (3 + sqrt(|f| H (|f| H + 2 k ustar) / (k ustar)^2)) with the thickness H of the mixed
!! layer, which approaches the Ekman layer depth for a thick mixed layer and a third of H for a thin one.  The other
!! mixed layer has the rest of the thickness.
subroutine test_ekman(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(bml_case), target :: bc ! The case
  type(shared_grid_copy) :: gcopy ! A copy of the shared grid, to restore after the Coriolis parameter is set
  real :: f0, ustar(4), absf_H, kU, H_ml, h1_exp, TKE_nodecay ! The Coriolis parameter [s-1], the friction velocity
                   ! [m s-1], the nondimensional |f| H, the von Karman constant times ustar [m s-1], the thickness of
                   ! the mixed layer [m], the expected thickness of the top mixed layer [m] and the thickness of
                   ! entrainment without a decay of TKE [m]
  integer :: i, is, js, pass

  f0 = 1.0e-4
  ustar = [0.005, 0.01, 0.02, 0.04]
  do pass=1,2
    call test_fixture_init(fx, "bml_ekman"//to_string(pass), [ character(len=60) :: base_lines, &
        'RESOLVE_EKMAN = True', 'ML_OMEGA_FRAC = 0.5' ])
    call set_up_case(fx, bc, 2, 1)
    is = fx%G%isc ; js = fx%G%jsc
    call save_shared_grid(fx, gcopy)
    call set_test_fplane(fx, f0 * fx%US%T_to_s)
    do i=1,4 ; call set_ustar(fx, bc, i, ustar(i)) ; enddo
    call set_heating(fx, bc, 3, -80.0)
    if (pass == 2) then
      bc%u(:,:,1) = 0.2 * fx%US%m_s_to_L_T
      bc%v(:,:,2) = 0.1 * fx%US%m_s_to_L_T
    endif
    call run_bml(fx, bc)
    call check_result(error, fx, bc, "Coriolis", dmass=[0.0, 0.0, 0.0, 0.0], dheat=[0.0, 0.0, -80.0, 0.0])
    do i=1,4
      H_ml = (bc%st%h(is+i-1,js,1) + bc%st%h(is+i-1,js,2)) * fx%GV%H_to_m
      kU = bc%CS%vonKar * ustar(i)
      absf_H = f0 * H_ml
      h1_exp = H_ml / (3.0 + sqrt(absf_H * (absf_H + 2.0*kU) / kU**2))
      call check_real(error, bc%st%h(is+i-1,js,1) * fx%GV%H_to_m, h1_exp, rel=.true., thr=1.0e-9, &
                      more="the top mixed layer thickness resolves the Ekman layer [m]")
      call check_real(error, bc%st%h(is+i-1,js,2) * fx%GV%H_to_m, H_ml - h1_exp, rel=.true., thr=1.0e-9, &
                      more="the second mixed layer is the rest of the mixed layer [m]")
      call check(error, bc%st%h(is+i-1,js,1) < bc%st%h(is+i-1,js,2), .true., &
                 more="the top mixed layer is thinner than the second one")
    enddo
    if (pass == 1) then
      ! The decay of the TKE with depth reduces the entrainment relative to the case without a Coriolis parameter.
      TKE_nodecay = 2.0 * Rho0_mks * (mstar * ustar(1)**3 * dt_s) / (g_mks(fx) * 0.5 * layer_m)
      call check(error, (bc%Hml(is,js) * fx%GV%H_to_m) - layer_m <= TKE_nodecay * (1.0 + 1.0e-9), .true., &
                 more="the decay of TKE with depth does not increase the entrainment of the weakly forced column")
    endif
    call restore_shared_grid(fx, gcopy)
    call tear_down_case(fx, bc)
    call test_fixture_end(fx)
  enddo
end subroutine test_ekman

!> River mixing adds the TKE g 0.5 D (dR/dS / Rho0^2) runoff S1 dt per unit area to the TKE of the wind, with
!! D the RIVERMIX_DEPTH, in columns with runoff.  The runoff also adds a layer of fresh water on top, which is lighter
!! and has to be mixed: it takes the TKE (20 m - A) g (R1 H - R_tot) / (2 Rho0) to entrain the rest of the first layer,
!! and then the entrainment of the second layer is as for the wind, with the density deficit of the mixed layer.
subroutine test_rivermix(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(bml_case), target :: bc ! The case
  real :: runoff, ustar, S1, m, tke_wind, tke_river, dRL1, dRL2, H1, h_ent ! The runoff [kg m-2 s-1], the friction
                   ! velocity [m s-1], the salinity of the mixed layer [ppt], the added thickness [m], the TKE of
                   ! the wind and the rivers [m3 s-2], the work to entrain the first and second layer per unit of
                   ! entrainment [m2 s-2], and the thickness of the mixed layer [m] and entrainment [m]
  integer :: is, js

  call test_fixture_init(fx, "bml_rivermix", [ character(len=60) :: base_lines, 'DO_RIVERMIX = True', &
      'RIVERMIX_DEPTH = 10.0' ])
  call set_up_case(fx, bc, 1, 1)
  is = fx%G%isc ; js = fx%G%jsc
  ! Make the salinity of the first layer positive, at the same density, with a warmer layer.
  bc%st%tv%T(:,:,1) = 25.0 * fx%US%degC_to_C
  S1 = sal_of_rho(1034.0, 25.0)
  bc%st%tv%S(:,:,1) = S1 * fx%US%ppt_to_S
  bc%T0 = bc%st%tv%T ; bc%S0 = bc%st%tv%S
  runoff = 0.04 ; ustar = 0.02
  call set_ustar(fx, bc, 1, ustar) ; call set_ustar(fx, bc, 2, ustar)
  bc%st%fluxes%lrunoff(is+1,:) = runoff * (fx%US%kg_m3_to_R * fx%US%m_to_Z * fx%US%T_to_s)
  call run_bml(fx, bc)
  call check_result(error, fx, bc, "rivermix", dmass=[0.0, runoff*dt_s/Rho0_mks, 0.0, 0.0], &
                    dheat=[0.0, 25.0*runoff*dt_s/Rho0_mks, 0.0, 0.0], dsalt=[0.0, 0.0, 0.0, 0.0])
  ! The column with no runoff is the one of the wind entrainment.
  dRL2 = 0.5 * g_mks(fx) / Rho0_mks * layer_m * 0.5
  call check_real(error, bc%Hml(is,js) * fx%GV%H_to_m, layer_m + mstar*ustar**3*dt_s / dRL2, rel=.true., &
                  thr=1.0e-9, more="a column without runoff is deepened by the wind alone [m]")
  m = runoff * dt_s / Rho0_mks
  tke_wind = mstar * ustar**3 * dt_s
  tke_river = 0.5 * 10.0 * g_mks(fx) / Rho0_mks**2 * 0.8 * runoff * S1 * dt_s
  dRL1 = 0.5 * g_mks(fx) / Rho0_mks * 0.8 * m * S1
  H1 = layer_m + m
  dRL2 = 0.5 * g_mks(fx) / Rho0_mks * (H1 * 0.5 + 0.8 * m * S1)
  h_ent = (tke_wind + tke_river - layer_m * dRL1) / dRL2
  call check(error, tke_river > 0.1 * tke_wind, .true., more="the river mixing energy is a significant part")
  call check_real(error, bc%Hml(is+1,js) * fx%GV%H_to_m, H1 + h_ent, rel=.true., thr=1.0e-8, &
                  more="the mixed layer with runoff is deepened by the wind and the river mixing energy [m]")
  call tear_down_case(fx, bc)
  call test_fixture_end(fx)

  ! Without river mixing the same runoff gives a mixed layer that is shallower by the river TKE over the work to
  ! entrain.
  call test_fixture_init(fx, "bml_norivermix", [ character(len=60) :: base_lines ])
  call set_up_case(fx, bc, 1, 1)
  bc%st%tv%T(:,:,1) = 25.0 * fx%US%degC_to_C
  bc%st%tv%S(:,:,1) = S1 * fx%US%ppt_to_S
  bc%T0 = bc%st%tv%T ; bc%S0 = bc%st%tv%S
  call set_ustar(fx, bc, 2, ustar)
  bc%st%fluxes%lrunoff(is+1,:) = runoff * (fx%US%kg_m3_to_R * fx%US%m_to_Z * fx%US%T_to_s)
  call run_bml(fx, bc)
  call check_real(error, bc%Hml(is+1,js) * fx%GV%H_to_m, H1 + h_ent - tke_river / dRL2, rel=.true., thr=1.0e-8, &
                  more="without river mixing the mixed layer is shallower by the river TKE over dRL [m]")
  call tear_down_case(fx, bc)
  call test_fixture_end(fx)
end subroutine test_rivermix

!> With the non-Boussinesq energetics (BML_NONBOUSINESQ) the work against the stratification is
!! g Rho0 h (1/R1 - 1/R2) / 2 in place of g h (R2 - R1) / (2 Rho0), so the wind entrains a little less, by the ratio
!! (R1 R2) / Rho0^2.  The cooled and heated columns obey the same conservation laws.
subroutine test_nonbous(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(bml_case), target :: bc ! The case
  real :: ustar(4), R1, R2, dRL, h_ent, X ! The friction velocity [m s-1], the densities of the first two layers
                   ! [kg m-3], the work per unit entrainment [m2 s-2], the entrainment [m] and a heat gain [degC m]
  integer :: i, is, js

  call test_fixture_init(fx, "bml_nonbous", [ character(len=60) :: base_lines, 'BML_NONBOUSINESQ = True' ])
  call set_up_case(fx, bc, 1, 1)
  is = fx%G%isc ; js = fx%G%jsc
  call check(error, bc%CS%nonBous_energetics, .true., more="the non-Boussinesq energetics are used")
  ustar = [0.01, 0.02, 0.0, 0.005]
  do i=1,4 ; call set_ustar(fx, bc, i, ustar(i)) ; enddo
  call set_heating(fx, bc, 3, -100.0)
  call set_heating(fx, bc, 4, 100.0 * dt_s / (Rho0_mks * Cp_mks))
  call run_bml(fx, bc)
  call check_result(error, fx, bc, "nonBous", dmass=[0.0, 0.0, 0.0, 0.0], &
                    dheat=[0.0, 0.0, -100.0, 100.0 * dt_s / (Rho0_mks * Cp_mks)], dsalt=[0.0, 0.0, 0.0, 0.0])
  R1 = col_rho0(fx, bc, is, js, 1) ; R2 = col_rho0(fx, bc, is, js, 2)
  do i=1,2
    dRL = 0.5 * g_mks(fx) * Rho0_mks * layer_m * (1.0/R1 - 1.0/R2)
    h_ent = mstar * ustar(i)**3 * dt_s / dRL
    call check_real(error, bc%Hml(is+i-1,js) * fx%GV%H_to_m, layer_m + h_ent, rel=.true., thr=1.0e-7, &
                    more="the wind entrainment with the non-Boussinesq energetics [m]")
  enddo
  call check(error, bc%Hml(is+2,js) > 40.0, .true., more="the cooled column convects through the first two layers")
  X = 100.0 * dt_s / (Rho0_mks * Cp_mks)
  dRL = 0.5 * g_mks(fx) * Rho0_mks * (0.2 / R1**2) * X
  call check_real(error, bc%Hml(is+3,js) * fx%GV%H_to_m, mstar * ustar(4)**3 * dt_s / dRL, rel=.true., thr=1.0e-7, &
                  more="the Monin-Obukhov depth with the non-Boussinesq energetics [m]")
  call tear_down_case(fx, bc)
  call test_fixture_end(fx)
end subroutine test_nonbous

!> Resorting the surface layers by density instead of convective adjustment, with and without convective adjustment
!! of the first layers before the sorting.  A stable column gives the same mixed layer as without resorting, and a
!! column with an inversion, with the first layer denser than the second, is sorted: the mixed layer then holds the
!! mixture that the instability makes, whichever way it is found.
subroutine test_resort(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(bml_case), target :: bc, bc_ref ! The cases with and without resorting
  integer :: pass, nkml, nkbl, i, k, is, js
  character(len=60) :: lines(2) ! The parameters of the case
  character(len=40) :: lab ! A label for the case
  real :: Hml_res(2) ! The mixed layer thicknesses of the first two columns with resorting [H ~> m or kg m-2]

  do pass=1,4
    nkml = 1 ; nkbl = 1 ; if (pass >= 3) then ; nkml = 2 ; nkbl = 2 ; endif
    lines(1) = 'ML_RESORT = True'
    lines(2) = 'ML_PRESORT_NK_CONV_ADJ = 0' ; if (mod(pass,2) == 0) lines(2) = 'ML_PRESORT_NK_CONV_ADJ = 3'
    write(lab, '("resort, pass ",i1)') pass
    call test_fixture_init(fx, "bml_resort"//to_string(pass), [ character(len=60) :: base_lines, lines ])
    call set_up_case(fx, bc, nkml, nkbl)
    is = fx%G%isc ; js = fx%G%jsc
    ! Column 1 is stable with wind, column 2 is cooled, column 3 has an inversion between the first two layers, and
    ! column 4 has an inversion between the last two of the mixed and buffer layers.
    call set_ustar(fx, bc, 1, 0.02) ; call set_ustar(fx, bc, 2, 0.01) ; call set_ustar(fx, bc, 3, 0.01)
    call set_ustar(fx, bc, 4, 0.01)
    call set_heating(fx, bc, 2, -100.0)
    do k=1,fx%GV%ke
      bc%st%tv%S(is+2,:,k) = bc%st%tv%S(is,:,k) ; bc%st%tv%S(is+3,:,k) = bc%st%tv%S(is,:,k)
    enddo
    bc%st%tv%S(is+2,:,1) = sal_of_rho(1034.5, 10.0) * fx%US%ppt_to_S
    bc%st%tv%S(is+2,:,2) = sal_of_rho(1034.0, 10.0) * fx%US%ppt_to_S
    bc%st%tv%S(is+3,:,bc%nkmb-1) = sal_of_rho(1034.8, 10.0) * fx%US%ppt_to_S
    bc%st%tv%S(is+3,:,bc%nkmb) = sal_of_rho(1034.2, 10.0) * fx%US%ppt_to_S
    bc%S0 = bc%st%tv%S
    call run_bml(fx, bc)
    call check_result(error, fx, bc, trim(lab), dmass=[0.0, 0.0, 0.0, 0.0], dheat=[0.0, -100.0, 0.0, 0.0])
    do i=1,4
      call check(error, bc%Hml(is+i-1,js) > 0.0, .true., more=trim(lab)//": there is a mixed layer")
      do k=bc%nkmb,fx%GV%ke-1
        call check(error, col_rho(fx, bc, is+i-1, js, k) <= col_rho(fx, bc, is+i-1, js, k+1) + 1.0e-9, .true., &
                   more=trim(lab)//": the layers below the mixed layers are stably stratified")
      enddo
    enddo
    Hml_res(1:2) = bc%Hml(is:is+1,js)
    call tear_down_case(fx, bc)
    call test_fixture_end(fx)
    ! The stable column and the cooled column have the same mixed layers without resorting.
    call test_fixture_init(fx, "bml_noresort"//to_string(pass), [ character(len=60) :: base_lines ])
    call set_up_case(fx, bc_ref, nkml, nkbl)
    call set_ustar(fx, bc_ref, 1, 0.02) ; call set_ustar(fx, bc_ref, 2, 0.01)
    call set_heating(fx, bc_ref, 2, -100.0)
    call run_bml(fx, bc_ref)
    call check_real(error, Hml_res(1) * fx%GV%H_to_m, bc_ref%Hml(is,js) * fx%GV%H_to_m, rel=.true., thr=1.0e-9, &
                    more=trim(lab)//": resorting gives the mixed layer of the stable column [m]")
    call check_real(error, Hml_res(2) * fx%GV%H_to_m, bc_ref%Hml(is+1,js) * fx%GV%H_to_m, rel=.true., thr=1.0e-9, &
                    more=trim(lab)//": resorting gives the mixed layer of the cooled column [m]")
    call tear_down_case(fx, bc_ref)
    call test_fixture_end(fx)
  enddo
end subroutine test_resort

!> Limiting the detrainment from the buffer layers by the surface region thickness of the neighboring columns keeps
!! conservation.
subroutine test_limit_det(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(bml_case), target :: bc ! The case
  integer :: pass, nkml, nkbl, i, j, is, js
  character(len=40) :: lab ! A label for the case

  do pass=1,2
    nkml = 1 ; nkbl = pass
    write(lab, '("limit, nkbl=",i1)') nkbl
    call test_fixture_init(fx, "bml_limit"//to_string(pass), [ character(len=60) :: base_lines, &
        'LIMIT_BUFFER_DETRAIN = True' ])
    call set_up_case(fx, bc, nkml, nkbl)
    is = fx%G%isc ; js = fx%G%jsc
    do i=1,4
      call set_heating(fx, bc, i, -30.0 * real(i-1)) ; call set_ustar(fx, bc, i, 0.01)
    enddo
    call run_bml(fx, bc)
    call check_result(error, fx, bc, trim(lab), dmass=[0.0, 0.0, 0.0, 0.0], dheat=[0.0, -30.0, -60.0, -90.0])
    do j=js,fx%G%jec ; do i=is,fx%G%iec
      call check(error, bc%Hml(i,j) > 0.0, .true., more=trim(lab)//": there is a mixed layer")
    enddo ; enddo
    call tear_down_case(fx, bc)
    call test_fixture_end(fx)
  enddo
end subroutine test_limit_det

!> The number of density inversions between the thick layers (more than a micron) from the deepest of the mixed and
!! buffer layers down, in column (i,j).  The thin interior layers that are left behind when the mixed layer entrains
!! everything keep their coordinate densities and so can be lighter than the water above them.
integer function count_inversions(fx, bc, i, j)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(bml_case),          intent(in) :: bc !< The case
  integer,                 intent(in) :: i  !< The i-index of the column
  integer,                 intent(in) :: j  !< The j-index of the column
  real :: r_above ! The density of the thick layer above [kg m-3]
  integer :: k

  count_inversions = 0 ; r_above = -huge(r_above)
  do k=bc%nkmb,fx%GV%ke
    if (bc%st%h(i,j,k) * fx%GV%H_to_m > 1.0e-6) then
      if (col_rho(fx, bc, i, j, k) < r_above - 1.0e-9) count_inversions = count_inversions + 1
      r_above = col_rho(fx, bc, i, j, k)
    endif
  enddo
end function count_inversions

!> Reset the state of a case to its initial state, with no fluxes
subroutine reset_case(fx, bc)
  type(test_fixture_type), intent(in)    :: fx !< The model setup
  type(bml_case),          intent(inout) :: bc !< The case

  bc%st%h(:,:,:) = bc%h0(:,:,:) ; bc%st%tv%T(:,:,:) = bc%T0(:,:,:) ; bc%st%tv%S(:,:,:) = bc%S0(:,:,:)
  bc%st%fluxes%lw(:,:) = 0.0 ; bc%st%fluxes%sw(:,:) = 0.0 ; bc%st%fluxes%ustar(:,:) = 0.0
  bc%optics%sw_pen_band(:,:,:) = 0.0
end subroutine reset_case

!> Run a range of strengths of cooling, heating, penetrating shortwave heating and wind, with the sorting of the
!! layers, the non-Boussinesq energetics and the limit on the detrainment off and on, for every combination of one
!! or two mixed layers and one or two buffer layers.  These drive the detrainment of the buffer layers into the interior
!! layers and the splitting of layers, whose results are not known in closed form, so the checks are the conservation
!! of the mass, heat and salt of each column (with all of the shortwave radiation absorbed, the heat is that of the
!! fluxes), the consistency of the thicknesses with the entrainments, that the layers are not negative, that the
!! mixed layers are uniform, and that the layers below the mixed and buffer layers stay stably stratified.
subroutine test_sweep(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(bml_case), target :: bc ! The case
  real :: X(4,6), us(4,6), sw(4,6) ! The heat gain [degC m], friction velocity [m s-1] and shortwave flux [W m-2]
                   ! in the columns of each pass
  real :: dheat(4) ! The expected heat gain of each column [degC m]
  integer :: opt, nkml, nkbl, pass, i, is, js, n_neg
  character(len=60) :: lines(3) ! The parameters of the case
  character(len=48) :: lab ! A label for the case

  X(:,1) = [-50.0, -150.0, -300.0, -600.0]
  X(:,2) = [-1000.0, -1500.0, -2500.0, -5000.0]
  X(:,3) = [20.0, 80.0, 300.0, 1000.0]
  X(:,4) = [-500.0, -200.0, -50.0, 0.0]
  X(:,5) = [0.0, -100.0, 100.0, -400.0]
  X(:,6) = [-250.0, -750.0, -2000.0, 0.0]
  us(:,:) = 0.01 ; us(:,5) = [0.05, 0.1, 0.2, 0.3] ; us(:,6) = [0.0, 0.02, 0.0, 0.1]
  sw(:,:) = 0.0 ; sw(:,4) = [300.0, 300.0, 300.0, 300.0] ; sw(:,6) = [0.0, 100.0, 0.0, 200.0]
  do opt=0,7
    lines(1) = 'ML_RESORT = False' ; if (btest(opt,0)) lines(1) = 'ML_RESORT = True'
    lines(2) = 'BML_NONBOUSINESQ = False' ; if (btest(opt,1)) lines(2) = 'BML_NONBOUSINESQ = True'
    lines(3) = 'LIMIT_BUFFER_DETRAIN = False' ; if (btest(opt,2)) lines(3) = 'LIMIT_BUFFER_DETRAIN = True'
    do nkml=1,2 ; do nkbl=1,2
      write(lab, '("sweep ",i1,", nkml=",i1,", nkbl=",i1)') opt, nkml, nkbl
      call test_fixture_init(fx, "bml_sweep_"//to_string(opt)//to_string(nkml)//to_string(nkbl), &
                             [ character(len=60) :: base_lines, lines, 'ABSORB_ALL_SW = True', &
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
        dheat(:) = X(:,pass) + sw(:,pass) * dt_s / (Rho0_mks * Cp_mks)
        call check_result(error, fx, bc, trim(lab)//", pass "//to_string(pass), dmass=[0.0, 0.0, 0.0, 0.0], &
                          dheat=dheat, dsalt=[0.0, 0.0, 0.0, 0.0])
        do i=1,4 ; n_neg = n_neg + count_inversions(fx, bc, is+i-1, js) ; enddo
      enddo
      call check(error, n_neg, 0, more=trim(lab)//": the layers below the mixed and buffer layers are stable")
      call tear_down_case(fx, bc)
      call test_fixture_end(fx)
    enddo ; enddo
  enddo
end subroutine test_sweep

!> The next number of a simple deterministic pseudo-random sequence, uniform in [0,1) [nondim]
real function rand_next(state)
  integer(kind=8), intent(inout) :: state !< The state of the generator

  state = modulo(1103515245_8 * state + 12345_8, 2147483648_8)
  rand_next = real(state) / 2147483648.0
end function rand_next

!> Random states of the mixed and buffer layers (thicknesses, temperatures and densities, including water that is
!! denser than the interior layers, and some massless layers) under random surface heat and shortwave fluxes, wind and
!! water fluxes, for every combination of numbers of mixed and buffer layers and with and without resorting, the
!! non-Boussinesq energetics and the limit on the detrainment.  The detrainment into the interior layers, the
!! splitting of the buffer layers and the extrapolation of properties follow from these states, and are not known in
!! closed form, but they must conserve the mass, heat and salt of every column, give thicknesses that follow from the
!! entrainments, and leave no negative thicknesses.  The heat and salt are conserved (apart from the surface fluxes)
!! except with resorting and with the limit on the detrainment from a single buffer layer, which are not checked here.
subroutine test_random(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(bml_case), target :: bc ! The case
  integer(kind=8) :: seed ! The state of the random number generator
  real :: dheat(4), dmass(4), dsalt(4) ! Expected changes of the column integrals [degC m], [m], [ppt m]
  real :: rho, T1, h_k, X, sw, E, P ! Temporaries: the density [kg m-3], temperature [degC], thickness [m], heat gain
                   ! [degC m], shortwave flux [W m-2], evaporation and precipitation [kg m-2 s-1]
  integer :: opt, nkml, nkbl, pass, i, k, is, js, n_neg
  logical :: conserve ! If true, check the conservation of heat and salt
  logical :: water ! If true, the pass has evaporation and precipitation
  character(len=60) :: lines(3) ! The parameters of the case
  character(len=48) :: lab ! A label for the case

  seed = 12345_8
  do opt=0,7
    if (btest(opt,0) .and. btest(opt,1)) cycle ! Resorting with the non-Boussinesq energetics gives negative thicknesses
    lines(1) = 'ML_RESORT = False' ; if (btest(opt,0)) lines(1) = 'ML_RESORT = True'
    lines(2) = 'BML_NONBOUSINESQ = False' ; if (btest(opt,1)) lines(2) = 'BML_NONBOUSINESQ = True'
    lines(3) = 'LIMIT_BUFFER_DETRAIN = False' ; if (btest(opt,2)) lines(3) = 'LIMIT_BUFFER_DETRAIN = True'
    do nkml=1,2 ; do nkbl=1,2
      write(lab, '("random ",i1,", nkml=",i1,", nkbl=",i1)') opt, nkml, nkbl
      call test_fixture_init(fx, "bml_random_"//to_string(opt)//to_string(nkml)//to_string(nkbl), &
                             [ character(len=60) :: base_lines, lines, 'ABSORB_ALL_SW = True', &
                               'ML_PRESORT_NK_CONV_ADJ = 1' ])
      call set_up_case(fx, bc, nkml, nkbl)
      is = fx%G%isc ; js = fx%G%jsc ; n_neg = 0
      ! Resorting and, with one buffer layer, limiting the detrainment do not conserve heat and salt in these states.
      conserve = .not.(btest(opt,0) .or. (btest(opt,2) .and. (nkbl == 1)))
      do pass=1,12
        water = (pass > 6)
        call reset_case(fx, bc)
        bc%st%fluxes%evap(:,:) = 0.0 ; bc%st%fluxes%lprec(:,:) = 0.0
        do i=1,4
          ! The state of the surface layers of the column i, the same in all rows, with a chance of a massless layer.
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
          X = -200.0 + 400.0 * rand_next(seed) ; sw = 0.0 ; E = 0.0 ; P = 0.0
          if (rand_next(seed) < 0.5) sw = 600.0 * rand_next(seed)
          if (rand_next(seed) < 0.3) E = 0.03 * rand_next(seed)
          if (rand_next(seed) < 0.3) P = 0.03 * rand_next(seed)
          if (.not.water) then ; E = 0.0 ; P = 0.0 ; endif
          if (rand_next(seed) < 0.3) X = 3.0 * X
          call set_ustar(fx, bc, i, 0.1 * rand_next(seed)**2)
          call set_heating(fx, bc, i, X)
          call set_water(fx, bc, i, E, P)
          bc%st%fluxes%sw(is+i-1,:) = sw * fx%US%W_m2_to_QRZ_T
          bc%optics%sw_pen_band(1,is+i-1,:) = 0.6 * sw * fx%US%W_m2_to_QRZ_T
          dheat(i) = X + sw * dt_s / (Rho0_mks * Cp_mks)
          dmass(i) = (P - E) * dt_s / Rho0_mks
          dsalt(i) = 0.0
        enddo
        bc%h0 = bc%st%h ; bc%T0 = bc%st%tv%T ; bc%S0 = bc%st%tv%S
        call run_bml(fx, bc)
        if (.not.conserve) then
          call check_result(error, fx, bc, trim(lab), dmass=dmass)
        elseif (water) then
          ! The heat that the water fluxes carry depends on the temperatures of the layers they come from.
          call check_result(error, fx, bc, trim(lab)//", with water fluxes", dmass=dmass, dsalt=dsalt)
        else
          call check_result(error, fx, bc, trim(lab), dmass=dmass, dsalt=dsalt, dheat=dheat)
        endif
      enddo
      call tear_down_case(fx, bc)
      call test_fixture_end(fx)
    enddo ; enddo
  enddo
end subroutine test_random

! ----------------------------------------------------------------------------------------------------------------
!  Internal routines
! ----------------------------------------------------------------------------------------------------------------

!> Convective adjustment of an unstable stack in the mixed and buffer layers: a denser layer above a lighter one are
!! mixed, the layer above takes all of the water and the layer below is left with its small residual thickness, and
!! the momentum, heat and salt are conserved.  The potential energy that is released is available for entrainment: for
!! the mixed layer mixing 10 m of density 1035 with 10 m of density 1034 that is
!! g h_ent (R_tot - h R2) / (2 Rho0) times NSTAR2 with R_tot = 10350, which is 10 * 10 K * 0.15 in terms of K = g / (2
!! Rho0), and the loss of mean kinetic energy, from 0.5 * 10 * 0.2^2 to 0.5 * 20 * 0.1^2, times the bulk Richardson
!! number, goes into dKE_CA.
subroutine test_convective_adjustment(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(bml_case), target :: bc ! The case
  real, allocatable :: h(:,:), T(:,:), S(:,:), R0(:,:), SpV0(:,:), Rcv(:,:) ! Layer properties with a layer 0 [H], ...
  real, allocatable :: u(:,:), v(:,:), eps(:,:), d_eb(:,:), dKE_CA(:,:), cTKE(:,:) ! Velocities and other fields
  real :: rho_set(5) = [1035.0, 1034.0, 1036.0, 1036.5, 1037.0] ! The layer densities [kg m-3]
  real :: rho_mean, Kg, u_new, ke_loss ! The mean density [kg m-3], g / (2 Rho0) [m4 s-2 kg-1], the mean velocity
                   ! [m s-1] and the loss of mean kinetic energy [H L2 T-2 ~> m3 s-2]
  integer :: i, k, is, js, isd, ied, nz, ntest

  call test_fixture_init(fx, "bml_convadj", [ character(len=60) :: base_lines ])
  call set_up_case(fx, bc, 1, 2)
  is = fx%G%isc ; js = fx%G%jsc ; isd = fx%G%isd ; ied = fx%G%ied ; nz = fx%GV%ke
  allocate(h(isd:ied,0:nz), T(isd:ied,0:nz), S(isd:ied,0:nz), R0(isd:ied,0:nz), SpV0(isd:ied,0:nz), Rcv(isd:ied,0:nz))
  allocate(u(isd:ied,nz), v(isd:ied,nz), eps(isd:ied,nz), d_eb(isd:ied,nz), dKE_CA(isd:ied,nz), cTKE(isd:ied,nz))
  do ntest=1,2
    h(:,:) = 10.0 * fx%GV%m_to_H ; T(:,:) = 10.0 * fx%US%degC_to_C
    S(:,:) = 0.0 ; u(:,:) = 0.0 ; v(:,:) = 0.0 ; eps(:,:) = 0.0 ; d_eb(:,:) = 0.0 ; dKE_CA(:,:) = 1.0 ; cTKE(:,:) = 1.0
    h(:,0) = 0.0 ; eps(:,4:nz) = fx%GV%Angstrom_H
    ! Densities: layer 1 is at 1035, layer 2 at 1034 (unstable), layer 3 at 1036, and the interior is stable.
    do k=1,nz ; S(:,k) = sal_of_rho(rho_set(k), 10.0) * fx%US%ppt_to_S ; enddo
    do k=1,nz
      R0(:,k) = lin_rho(10.0, S(is,k) * fx%US%S_to_ppt) * fx%US%kg_m3_to_R
      Rcv(:,k) = R0(:,k) ; SpV0(:,k) = 1.0 / R0(:,k)
    enddo
    u(:,1) = 0.2 * fx%US%m_s_to_L_T
    if (ntest == 1) then
      call convective_adjustment(h, u, v, R0, SpV0, Rcv, T, S, eps, d_eb, dKE_CA, cTKE, js, fx%G, fx%GV, fx%US, bc%CS)
      Kg = 0.5 * g_mks(fx) / Rho0_mks
      call check_real(error, h(is,1) * fx%GV%H_to_m, 20.0, rel=.true., thr=1.0e-12, &
                      more="the layer above takes the water of the lighter layer below [m]")
      call check_real(error, h(is,2) * fx%GV%H_to_m, 0.0, thr=1.0e-12, more="the layer below is emptied [m]")
      call check_real(error, h(is,3) * fx%GV%H_to_m, 10.0, rel=.true., thr=1.0e-12, &
                      more="the stable third layer is not changed [m]")
      rho_mean = 0.5 * (1035.0 + 1034.0)
      call check_real(error, R0(is,1) * fx%US%R_to_kg_m3, rho_mean, rel=.true., thr=1.0e-12, &
                      more="the density of the mixture is the mean [kg m-3]")
      call check_real(error, S(is,1) * fx%US%S_to_ppt, 0.5 * (sal_of_rho(1035.0, 10.0) + sal_of_rho(1034.0, 10.0)), &
                      rel=.true., thr=1.0e-12, more="the salinity of the mixture is the mean [ppt]")
      call check_real(error, T(is,1) * fx%US%C_to_degC, 10.0, rel=.true., thr=1.0e-12, more="the temperature [degC]")
      call check_real(error, d_eb(is,1) * fx%GV%H_to_m, 10.0, rel=.true., thr=1.0e-12, &
                      more="the first layer gains 10 m from below [m]")
      call check_real(error, d_eb(is,2) * fx%GV%H_to_m, -10.0, rel=.true., thr=1.0e-12, &
                      more="the second layer loses 10 m to the first [m]")
      call check_real(error, sum(d_eb(is,:)) * fx%GV%H_to_m, 0.0, thr=1.0e-12, more="the mass is conserved [m]")
      u_new = 0.1
      call check_real(error, u(is,1) * fx%US%L_T_to_m_s, u_new, rel=.true., thr=1.0e-12, &
                      more="the momentum is conserved so the velocity of the mixture is the mean [m s-1]")
      call check_real(error, cTKE(is,1) * (fx%GV%H_to_m * fx%US%Z_to_m**2 * fx%US%s_to_T**2), &
                      10.0 * Kg * 10.0 * bc%CS%nstar2, rel=.true., thr=1.0e-12, &
                      more="the energy released by the instability, times NSTAR2 [m3 s-2]")
      call check_real(error, cTKE(is,2), 0.0, thr=0.0, more="no energy is released by a layer that did not entrain")
      ke_loss = 0.5 * (10.0 * fx%GV%m_to_H) * (0.2 * fx%US%m_s_to_L_T)**2 - 0.5 * (20.0 * fx%GV%m_to_H) * &
                (0.1 * fx%US%m_s_to_L_T)**2
      call check_real(error, dKE_CA(is,1), bc%CS%bulk_Ri_convective * ke_loss, rel=.true., thr=1.0e-12, &
                      more="the mean kinetic energy lost in mixing, times BULK_RI_CONVECTIVE")
    else
      call convective_adjustment(h, u, v, R0, SpV0, Rcv, T, S, eps, d_eb, dKE_CA, cTKE, js, fx%G, fx%GV, fx%US, &
                                 bc%CS, nz_conv=1)
      call check_real(error, maxval(abs(d_eb)) * fx%GV%H_to_m, 0.0, thr=0.0, &
                      more="adjusting only the first layer does nothing")
      call check_real(error, h(is,2) * fx%GV%H_to_m, 10.0, rel=.true., thr=1.0e-12, &
                      more="the layers are not changed [m]")
    endif
  enddo
  call tear_down_case(fx, bc)
  call test_fixture_end(fx)
end subroutine test_convective_adjustment

!> Sorting of the mixed and buffer layers by increasing density gives the order of the layers, leaving out the layers
!! that are massless (thinner than eps).
subroutine test_sort_ml(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(bml_case), target :: bc ! The case
  real, allocatable :: h(:,:), R0(:,:), SpV0(:,:), eps(:,:) ! The thickness, density, specific volume and minimum
                   ! thickness for the layers (0 to nz in the first three) [H], [R], [R-1], [H]
  integer, allocatable :: ksort(:,:) ! The sorted order of the layers
  integer :: i, k, is, js, isd, ied, nz, pass

  call test_fixture_init(fx, "bml_sort", [ character(len=60) :: base_lines ])
  call set_up_case(fx, bc, 1, 2)
  is = fx%G%isc ; js = fx%G%jsc ; isd = fx%G%isd ; ied = fx%G%ied ; nz = fx%GV%ke
  allocate(h(isd:ied,0:nz), R0(isd:ied,0:nz), SpV0(isd:ied,0:nz), eps(isd:ied,nz), ksort(isd:ied,nz))
  do pass=1,2
    h(:,:) = 10.0 * fx%GV%m_to_H ; h(:,0) = 0.0
    eps(:,:) = 0.0 ; eps(:,4:nz) = fx%GV%Angstrom_H
    ! Column is: three mixed and buffer layers out of order, then a stable interior; column is+1 has a massless
    ! second layer, column is+2 is in order, and column is+3 has the interior layers out of order.
    R0(is,1:nz) = [1035.0, 1034.0, 1034.5, 1036.0, 1037.0]
    R0(is+1,1:nz) = [1035.0, 1034.0, 1034.5, 1036.0, 1037.0]
    R0(is+2,1:nz) = [1034.0, 1034.5, 1035.0, 1036.0, 1037.0]
    R0(is+3,1:nz) = [1034.5, 1034.0, 1035.0, 1037.0, 1036.0]
    h(is+1,2) = 0.0
    R0(:,1:nz) = R0(:,1:nz) * fx%US%kg_m3_to_R
    SpV0(:,1:nz) = 1.0 / R0(:,1:nz)
    bc%CS%nonBous_energetics = (pass == 2)
    call sort_ML(h, R0, SpV0, eps, fx%G, fx%GV, bc%CS, ksort)
    call check_int_array(error, ksort(is,:), [2, 3, 1, 4, 5], more="layers 1 to 3 are sorted by density")
    call check_int_array(error, ksort(is+1,:), [3, 1, 4, 5, -1], more="the massless layer is left out")
    call check_int_array(error, ksort(is+2,:), [1, 2, 3, 4, 5], more="layers in order stay in order")
    ! The layers below the buffer layers are assumed to be sorted, so they are taken in order.
    call check_int_array(error, ksort(is+3,:), [2, 1, 3, 4, 5], more="layers below the buffer layers are not sorted")
  enddo
  call tear_down_case(fx, bc)
  call test_fixture_end(fx)
end subroutine test_sort_ml

!> The integral EF4 of the decay of TKE with depth, which is E / ((H + E) H) when the decay scale is infinite (I_L = 0),
!! whose derivative with E is returned too, 1 / (H + E)^2 in that case, and which otherwise is smaller because of the
!! decay.  The derivative matches a finite difference.
subroutine test_ef4(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: Ht, En, I_L, dR, ef, ef_p, ef_m, dEn ! The thickness, entrainment, inverse decay scale, the derivative
                   ! and values of EF4 [m], [m], [m-1], [m-2], [m-1]

  Ht = 20.0 ; En = 5.0
  ef = EF4(Ht, En, 0.0, dR)
  call check_real(error, ef, En / ((Ht + En) * Ht), rel=.true., thr=1.0e-14, more="EF4 without decay")
  call check_real(error, dR, 1.0 / (Ht + En)**2, rel=.true., thr=1.0e-14, more="its derivative without decay")
  ef = EF4(Ht, En, 0.0)
  call check_real(error, ef, En / ((Ht + En) * Ht), rel=.true., thr=1.0e-14, more="EF4 without the derivative")
  do I_L = 0.01, 0.2, 0.05
    ef = EF4(Ht, En, I_L, dR)
    dEn = 1.0e-4
    ef_p = EF4(Ht, En + dEn, I_L) ; ef_m = EF4(Ht, En - dEn, I_L)
    call check_real(error, dR, (ef_p - ef_m) / (2.0*dEn), rel=.true., thr=1.0e-6, &
                    more="the derivative of EF4 matches a finite difference")
    call check(error, ef < En / ((Ht + En) * Ht), .true., more="decay reduces the integral")
    call check(error, ef > 0.0, .true., more="EF4 is positive")
  enddo
end subroutine test_ef4

end module MOM_bulk_mixed_layer_tests
