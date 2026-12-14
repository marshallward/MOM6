! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the forcing types: the allocation and deallocation of the groups of fields of the forcing and mechanical
!! forcing types, the extraction of the heat, mass and salt fluxes (with the penetrating shortwave radiation from the
!! optics), the surface buoyancy flux, the friction velocity, the time averaging of the fluxes, the copies between
!! the forcing and mechanical forcing types, the net mass source, rotation of the fields by quarter turns, the
!! homogenization of the fields, and the check sums and debugging prints.
!!
!! The tests use the shared grid of the test fixture (flat 4 x 3 x 5 Cartesian) with a linear equation of state,
!! rho = 1000 - 0.2 T + 0.8 S, layers that are each 20 m thick, 12 degC at the surface and a salinity of 35 ppt.
!! The fluxes are given in MKS units as a base value for each field times a pattern that varies with the position,
!! and the expected values are calculated from these in MKS units with the documented sign conventions (all
!! fluxes are positive into the ocean): net heat is the sum of the radiative and turbulent heat fluxes, less the
!! penetrating shortwave radiation, divided by the heat capacity; net mass is the sum of the water fluxes; and so on.
!! Comparing results in MKS units means that a run with dimensional rescaling tests the consistency of the units.
module MOM_forcing_type_tests

use MOM_EOS, only : EOS_type, EOS_init
use MOM_forcing_type, only : forcing, mech_forcing, allocate_forcing_type, allocate_mech_forcing
use MOM_forcing_type, only : deallocate_forcing_type, deallocate_mech_forcing
use MOM_forcing_type, only : extractFluxes1d, extractFluxes2d, calculateBuoyancyFlux1d, calculateBuoyancyFlux2d
use MOM_forcing_type, only : find_ustar, forcing_accumulate, fluxes_accumulate, copy_common_forcing_fields
use MOM_forcing_type, only : copy_back_forcing_fields, set_derived_forcing_fields, set_net_mass_forcing
use MOM_forcing_type, only : get_net_mass_forcing, rotate_forcing, rotate_mech_forcing, homogenize_forcing
use MOM_forcing_type, only : homogenize_mech_forcing, MOM_forcing_chksum, MOM_mech_forcing_chksum
use MOM_forcing_type, only : forcing_SinglePointPrint
use MOM_grid, only : ocean_grid_type
use MOM_opacity, only : opacity_CS, optics_type, opacity_init, opacity_end
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, check_real_array
use MOM_variables, only : thermo_var_ptrs
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

#include <MOM_memory.h>

public :: collect_tests

real, parameter :: dt_s = 1800.0     !< The time step used for the tests [s]
real, parameter :: layer_m = 20.0    !< The thickness of each layer [m]
real, parameter :: Cp_mks = 3992.0   !< The heat capacity used for the tests [J kg-1 degC-1]
real, parameter :: S_ref = 35.0      !< The salinity used for the tests [ppt]
real, parameter :: T_top = 12.0      !< The temperature of the top layer [degC]
real, parameter :: pen_frac = 0.6    !< The fraction of the shortwave radiation that penetrates [nondim]
real, parameter :: pen_scale = 30.0  !< The e-folding depth of the penetrating shortwave radiation [m]
real, parameter :: rel_tol = 1.0e-11 !< The relative tolerance for comparisons that agree to roundoff [nondim]
character(len=60), parameter :: eos_lines(8) = [ character(len=60) :: 'EQN_OF_STATE = "LINEAR"', &
    'RHO_T0_S0 = 1000.0', 'DRHO_DT = -0.2', 'DRHO_DS = 0.8', 'TFREEZE_FORM = "LINEAR"', &
    'DTFREEZE_DS = -0.054', 'DTFREEZE_DP = 0.0', 'TFREEZE_S0_P0 = 0.0'] !< The parameters of the linear equation of
                       !! state and freezing point that the tests use
character(len=60), parameter :: optics_lines(5) = [ character(len=60) :: 'VAR_PEN_SW = False', &
    'EXP_OPACITY_SCHEME = "SINGLE_EXP"', 'PEN_SW_SCALE = 30.0', 'PEN_SW_FRAC = 0.6', 'PEN_SW_NBANDS = 1'] !< The
                       !! parameters of the penetrating shortwave radiation

! The identifiers of the components of the fluxes that are set by fm
integer, parameter :: iSW = 1, iLW = 2, iLAT = 3, iSENS = 4, iSIMH = 5, iHADD = 6 !< The heat fluxes: shortwave,
                       !! longwave, latent, sensible, sea ice melt heat and added heat
integer, parameter :: iEVAP = 7, iLPREC = 8, iFPREC = 9, iVPREC = 10, iLRUN = 11, iFRUN = 12 !< The water fluxes:
                       !! evaporation, liquid and frozen precipitation, virtual precipitation, liquid and frozen runoff
integer, parameter :: iLRUNG = 13, iFRUNG = 14, iSIM = 15, iSALT = 16 !< Glacier liquid and frozen runoff, sea ice
                       !! melt, and the salt flux
integer, parameter :: iHCLR = 17, iHCFR = 18, iHCLRG = 19, iHCFRG = 20 !< The heat content of liquid and frozen runoff,
                       !! and of glacier liquid and frozen runoff
integer, parameter :: iHCEVAP = 21, iHCLP = 22, iHCFP = 23, iHCCOND = 24 !< The heat content of evaporation, liquid and
                       !! frozen precipitation and condensation

!> A reference to a two-dimensional field, with its name
type :: field_ref
  character(len=28) :: name = '' !< The name of the field
  real, pointer :: p(:,:) => NULL() !< The field [various]
end type field_ref

!> The thermodynamic state, optics and fluxes that the routines work on
type :: flux_state
  type(thermo_var_ptrs) :: tv      !< The thermodynamic state
  type(EOS_type) :: EOS            !< The equation of state
  real, allocatable :: h(:,:,:)    !< Layer thicknesses [H ~> m or kg m-2]
  type(forcing) :: fl              !< The fluxes
  type(optics_type) :: optics      !< The optical properties
  type(opacity_CS) :: OCS          !< The control structure of the opacity module
end type flux_state

contains

!> Collect the tests of the forcing types
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("allocate_forcing_type allocates exactly the requested groups of fields", test_allocate_groups), &
    new_unittest("allocate_forcing_type from a reference copies its groups", test_allocate_ref), &
    new_unittest("allocate_mech_forcing allocates exactly the requested groups of fields", test_allocate_mech), &
    new_unittest("extractFluxes1d and 2d: heat, mass and salt fluxes with the documented signs", test_extract), &
    new_unittest("extractFluxes1d: shallow ocean scaling, rates and the shortwave warning", test_extract_scaling), &
    new_unittest("extractFluxes1d: runoff and calving with their own heat content", test_extract_river), &
    new_unittest("extractFluxes1d: heat content of mass fluxes from the coupler", test_extract_enthalpy), &
    new_unittest("calculateBuoyancyFlux1d and 2d follow the linear equation of state", test_buoyancy), &
    new_unittest("find_ustar from ustar, from tau_mag and from tau_mag with the specific volume", test_find_ustar), &
    new_unittest("fluxes_accumulate and forcing_accumulate time average the fluxes", test_accumulate), &
    new_unittest("copy_common_forcing_fields and copy_back_forcing_fields copy the documented fields", test_copy), &
    new_unittest("set_derived_forcing_fields gives the gustless friction velocity from the stress", test_derived), &
    new_unittest("get_net_mass_forcing and set_net_mass_forcing add up the water fluxes", test_net_mass), &
    new_unittest("rotate_forcing and rotate_mech_forcing map the indices and round trip", test_rotate), &
    new_unittest("homogenize_forcing gives the area mean everywhere and conserves the integral", test_homogenize), &
    new_unittest("homogenize_mech_forcing gives the area mean and updates ustar from the mean stress", &
                 test_homogenize_mech), &
    new_unittest("check sums and debugging prints do not change the fluxes", test_chksum) ]
end subroutine collect_tests

! ----------------------------------------------------------------------------------------------------------------
!  Helpers
! ----------------------------------------------------------------------------------------------------------------

!> The density of the Boussinesq approximation in MKS units [kg m-3]
real function rho0_mks(fx)
  type(test_fixture_type), intent(in) :: fx !< The model setup

  rho0_mks = fx%GV%Rho0 * fx%US%R_to_kg_m3
end function rho0_mks

!> The gravitational acceleration in MKS units [m s-2]
real function g_mks(fx)
  type(test_fixture_type), intent(in) :: fx !< The model setup

  g_mks = fx%GV%g_Earth_Z_T2 * (fx%US%Z_to_m * fx%US%s_to_T**2)
end function g_mks

!> The conversion from kg m-2 s-1 to the units of mass fluxes [R Z T-1 ~> kg m-2 s-1] per kg m-2 s-1
real function mass_flux_units(fx)
  type(test_fixture_type), intent(in) :: fx !< The model setup

  mass_flux_units = fx%US%kg_m3_to_R * fx%US%m_to_Z * fx%US%T_to_s
end function mass_flux_units

!> The pattern by which the fluxes vary with the offsets of the indices from the first computational point [nondim]
real function pat(ii, jj)
  integer, intent(in) :: ii !< The i-index relative to the first computational point
  integer, intent(in) :: jj !< The j-index relative to the first computational point

  pat = 1.0 + 0.1*real(ii) + 0.05*real(jj)
end function pat

!> The value of a component of the fluxes in MKS units: [W m-2] for heat fluxes and their contents and
!! [kg m-2 s-1] for the water and salt fluxes.  The evaporation, liquid precipitation and virtual precipitation of
!! some columns are changed so that these have both signs.
real function fm(c, ii, jj)
  integer, intent(in) :: c  !< The identifier of the component
  integer, intent(in) :: ii !< The i-index relative to the first computational point
  integer, intent(in) :: jj !< The j-index relative to the first computational point
  real :: base ! The value at the first point [W m-2] or [kg m-2 s-1]

  select case (c)
    case (iSW) ; base = 200.0
    case (iLW) ; base = -50.0
    case (iLAT) ; base = -30.0
    case (iSENS) ; base = -10.0
    case (iSIMH) ; base = -5.0
    case (iHADD) ; base = 7.0
    case (iEVAP) ; base = -2.0e-5
      if (ii == 1) base = -1.0e-4
      if (ii == 3) base = 1.0e-5
    case (iLPREC) ; base = 3.0e-5
      if (ii == 2) base = -1.0e-5
    case (iFPREC) ; base = 1.0e-5
    case (iVPREC) ; base = 4.0e-6
      if (ii == 3) base = -4.0e-6
    case (iLRUN) ; base = 5.0e-6
    case (iFRUN) ; base = 2.0e-6
    case (iLRUNG) ; base = 1.0e-6
    case (iFRUNG) ; base = 3.0e-7
    case (iSIM) ; base = -6.0e-6
    case (iSALT) ; base = 2.0e-6
    case (iHCLR) ; base = 0.2
    case (iHCFR) ; base = -0.4
    case (iHCLRG) ; base = 0.05
    case (iHCFRG) ; base = -0.1
    case (iHCEVAP) ; base = -30.0
    case (iHCLP) ; base = 100.0
    case (iHCFP) ; base = -20.0
    case (iHCCOND) ; base = 3.0
    case default ; base = 0.0
  end select
  fm = base * pat(ii, jj)
end function fm

!> Set a field, including its halos, to a component of the fluxes in the units of the model.  Nothing is done if
!! the field is not associated.
subroutine put_field(a, c, scale, is, js)
  real, pointer, intent(in) :: a(:,:) !< The field to set [various]
  integer, intent(in) :: c     !< The identifier of the component
  real,    intent(in) :: scale !< The conversion from MKS units to the units of the model [various W-1 m2]
  integer, intent(in) :: is    !< The first computational i-index
  integer, intent(in) :: js    !< The first computational j-index
  integer :: i, j

  if (.not.associated(a)) return
  do j=lbound(a,2),ubound(a,2) ; do i=lbound(a,1),ubound(a,1)
    a(i,j) = scale * fm(c, i-is, j-js)
  enddo ; enddo
end subroutine put_field

!> Set all of the fluxes that are allocated to the values of the components, including the halos
subroutine load_fluxes(fx, fl)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(forcing), intent(inout) :: fl !< The fluxes
  real :: QW, MF ! Conversions from MKS units to the units of heat and mass fluxes [Q R Z T-1 W-1 m2], [R Z T-1 kg-1 m2
                 ! s]
  integer :: is, js

  is = fx%G%isc ; js = fx%G%jsc
  QW = fx%US%W_m2_to_QRZ_T ; MF = mass_flux_units(fx)
  call put_field(fl%sw, iSW, QW, is, js) ; call put_field(fl%lw, iLW, QW, is, js)
  call put_field(fl%latent, iLAT, QW, is, js) ; call put_field(fl%sens, iSENS, QW, is, js)
  call put_field(fl%seaice_melt_heat, iSIMH, QW, is, js) ; call put_field(fl%heat_added, iHADD, QW, is, js)
  call put_field(fl%evap, iEVAP, MF, is, js) ; call put_field(fl%lprec, iLPREC, MF, is, js)
  call put_field(fl%fprec, iFPREC, MF, is, js) ; call put_field(fl%vprec, iVPREC, MF, is, js)
  call put_field(fl%lrunoff, iLRUN, MF, is, js) ; call put_field(fl%frunoff, iFRUN, MF, is, js)
  call put_field(fl%lrunoff_glc, iLRUNG, MF, is, js) ; call put_field(fl%frunoff_glc, iFRUNG, MF, is, js)
  call put_field(fl%seaice_melt, iSIM, MF, is, js) ; call put_field(fl%salt_flux, iSALT, MF, is, js)
  call put_field(fl%heat_content_lrunoff, iHCLR, QW, is, js)
  call put_field(fl%heat_content_frunoff, iHCFR, QW, is, js)
  call put_field(fl%heat_content_lrunoff_glc, iHCLRG, QW, is, js)
  call put_field(fl%heat_content_frunoff_glc, iHCFRG, QW, is, js)
  call put_field(fl%heat_content_evap, iHCEVAP, QW, is, js) ; call put_field(fl%heat_content_lprec, iHCLP, QW, is, js)
  call put_field(fl%heat_content_fprec, iHCFP, QW, is, js) ; call put_field(fl%heat_content_cond, iHCCOND, QW, is, js)
end subroutine load_fluxes

!> Allocate the thermodynamic state, optics and fluxes, with fluxes set by load_fluxes.  The penetrating shortwave
!! radiation of the optics is pen_frac of the shortwave flux, with an e-folding scale of pen_scale in a single band.
subroutine set_up_state(fx, st, hevap)
  type(test_fixture_type), target, intent(in) :: fx !< The model setup, with the parameters of the test
  type(flux_state), target, intent(inout) :: st !< The state, which is allocated here
  logical, intent(in) :: hevap !< If true, the heat content of evaporation is provided by the coupler
  integer :: i, j, k, isd, ied, jsd, jed, nz

  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed ; nz = fx%GV%ke
  call EOS_init(fx%PF, st%EOS, fx%US)
  allocate(st%h(isd:ied,jsd:jed,nz), source=layer_m*fx%GV%m_to_H)
  allocate(st%tv%T(isd:ied,jsd:jed,nz), source=0.0)
  allocate(st%tv%S(isd:ied,jsd:jed,nz), source=S_ref*fx%US%ppt_to_S)
  allocate(st%tv%TempxPmE(isd:ied,jsd:jed), source=0.0)
  do k=1,nz ; st%tv%T(:,:,k) = (14.0 - 2.0*real(k)) * fx%US%degC_to_C ; enddo
  st%tv%eqn_of_state => st%EOS
  st%tv%C_p = Cp_mks * fx%US%J_kg_to_Q * fx%US%C_to_degC
  call opacity_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, st%OCS, st%optics)
  call allocate_forcing_type(fx%G, st%fl, water=.true., heat=.true., salt=.true., hevap=hevap)
  allocate(st%fl%heat_added(isd:ied,jsd:jed), source=0.0)
  st%fl%C_p = st%tv%C_p
  call load_fluxes(fx, st%fl)
  do j=jsd,jed ; do i=isd,ied
    st%optics%sw_pen_band(1,i,j) = pen_frac * st%fl%sw(i,j)
    do k=1,nz ; st%optics%opacity_band(1,i,j,k) = fx%US%Z_to_m / pen_scale ; enddo
  enddo ; enddo
end subroutine set_up_state

!> Release the memory of a state
subroutine tear_down_state(st)
  type(flux_state), intent(inout) :: st !< The state

  deallocate(st%tv%T, st%tv%S, st%tv%TempxPmE, st%h)
  if (associated(st%tv%p_surf)) deallocate(st%tv%p_surf)
  call deallocate_forcing_type(st%fl)
  call opacity_end(st%OCS, st%optics)
end subroutine tear_down_state

!> Add a reference to a field to a list of fields if the field is associated
subroutine add_field(list, name, p)
  type(field_ref), allocatable, intent(inout) :: list(:) !< The list of fields
  character(len=*), intent(in) :: name !< The name of the field
  real, pointer, intent(in) :: p(:,:) !< The field [various]
  type(field_ref) :: new ! The new entry

  if (.not.associated(p)) return
  new%name = name ; new%p => p
  list = [ list, new ]
end subroutine add_field

!> True if the name of a field is among those that deallocate_forcing_type does not deallocate.  These fields are
!! allocated by allocate_forcing_type or by the tests and are left allocated by deallocate_forcing_type (a leak
!! of the production code), so the tests free them separately and list them here to count what is released.
logical function is_leaked(name)
  character(len=*), intent(in) :: name !< The name of the field

  is_leaked = any(trim(name) == [character(len=24) :: 'tau_mag_gustless', 'heat_content_vprec', 'salt_flux_in', &
                                 'salt_flux_added', 'salt_left_behind', 'lamult'])
end function is_leaked

!> The number of fields in a list with a name that starts with the given prefix
integer function count_named(list, prefix)
  type(field_ref), intent(in) :: list(:) !< The list of fields
  character(len=*), intent(in) :: prefix !< The start of the names to count
  integer :: n

  count_named = 0
  do n=1,size(list)
    if (list(n)%name(1:len(prefix)) == prefix) count_named = count_named + 1
  enddo
end function count_named

!> True if the list has a field with this name
logical function has_field(list, name)
  type(field_ref), intent(in) :: list(:) !< The list of fields
  character(len=*), intent(in) :: name !< The name of the field
  integer :: n

  has_field = .false.
  do n=1,size(list)
    if (trim(list(n)%name) == trim(name)) has_field = .true.
  enddo
end function has_field

! ----------------------------------------------------------------------------------------------------------------
!  Allocation and deallocation
! ----------------------------------------------------------------------------------------------------------------

!> Deallocate the fields that deallocate_forcing_type does not (see is_leaked), so that a test does not leak them
subroutine free_leaks(fl)
  type(forcing), intent(inout) :: fl !< The fluxes

  if (associated(fl%tau_mag_gustless)) deallocate(fl%tau_mag_gustless)
  if (associated(fl%heat_content_vprec)) deallocate(fl%heat_content_vprec)
  if (associated(fl%salt_flux_in)) deallocate(fl%salt_flux_in)
  if (associated(fl%salt_flux_added)) deallocate(fl%salt_flux_added)
  if (associated(fl%lamult)) deallocate(fl%lamult)
end subroutine free_leaks

!> Check that the fluxes have the expected number of two-dimensional fields, all with the bounds of the data domain
!! and set to zero, and that deallocate_forcing_type frees them (apart from those it is known not to free), and then
!! free all of them.
subroutine check_group(error, fx, label, fl, n_expected)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  type(test_fixture_type), intent(in) :: fx !< The model setup
  character(len=*), intent(in) :: label !< A name for the group of fields
  type(forcing), intent(inout) :: fl !< The fluxes
  integer, intent(in) :: n_expected !< The expected number of fields
  type(field_ref), allocatable :: list(:) ! The allocated fields
  integer :: n, n_left

  list = list_fluxes(fl)
  call check(error, size(list), n_expected, more=label//": the number of fields that are allocated")
  do n=1,size(list)
    call check(error, all(lbound(list(n)%p) == [fx%G%isd, fx%G%jsd]) .and. &
                      all(ubound(list(n)%p) == [fx%G%ied, fx%G%jed]), &
               more=label//": "//trim(list(n)%name)//" has the bounds of the data domain")
    call check_real(error, sum(abs(list(n)%p)), 0.0, thr=0.0, more=label//": "//trim(list(n)%name)//" is zero")
  enddo
  call deallocate_forcing_type(fl)
  list = list_fluxes(fl)
  n_left = 0
  do n=1,size(list) ; if (.not.is_leaked(list(n)%name)) n_left = n_left + 1 ; enddo
  call check(error, n_left, 0, more=label//": deallocate_forcing_type frees the fields")
  call free_leaks(fl)
end subroutine check_group

!> Each flag of allocate_forcing_type allocates its own group of fields and no others, with the bounds of the data
!! domain, and the fields are zero.  The numbers of fields are counted from the groups in the module: 11 water
!! fluxes (evaporation, liquid and frozen precipitation, virtual precipitation, four kinds of runoff, sea ice melt,
!! and the integrated mass in and out), 9 heat fluxes (the shortwave, longwave, latent, sensible, melt heat and four
!! diagnostic latent heat components), 8 heat contents of the water fluxes plus 2 for the mass entering and leaving
!! (or 1, of evaporation, when these are provided by the coupler), and so on.
subroutine test_allocate_groups(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(forcing) :: fl ! The fluxes

  call test_fixture_init(fx, "forcing_alloc")
  call allocate_forcing_type(fx%G, fl)
  call check_group(error, fx, "no flags", fl, 0)
  call allocate_forcing_type(fx%G, fl, water=.false., heat=.false., ustar=.false., press=.false.)
  call check_group(error, fx, "false flags", fl, 0)
  call allocate_forcing_type(fx%G, fl, water=.true.)
  call check_group(error, fx, "water", fl, 11)
  call allocate_forcing_type(fx%G, fl, heat=.true.)
  call check_group(error, fx, "heat", fl, 9)
  call allocate_forcing_type(fx%G, fl, water=.true., heat=.true.)
  call check_group(error, fx, "water and heat", fl, 11 + 9 + 8 + 2)
  call allocate_forcing_type(fx%G, fl, water=.true., heat=.true., hevap=.true.)
  call check_group(error, fx, "water and heat with enthalpy from the coupler", fl, 11 + 9 + 8 + 1)
  call allocate_forcing_type(fx%G, fl, ustar=.true.)
  call check_group(error, fx, "ustar", fl, 3)
  call allocate_forcing_type(fx%G, fl, tau_mag=.true.)
  call check_group(error, fx, "tau_mag", fl, 2)
  call allocate_forcing_type(fx%G, fl, ustar=.true., tau_mag=.true.)
  call check_group(error, fx, "ustar and tau_mag", fl, 4)
  call allocate_forcing_type(fx%G, fl, salt=.true.)
  call check_group(error, fx, "salt", fl, 1)
  call allocate_forcing_type(fx%G, fl, press=.true.)
  call check_group(error, fx, "pressure", fl, 1)
  call allocate_forcing_type(fx%G, fl, shelf=.true.)
  call check_group(error, fx, "ice shelf", fl, 3)
  call allocate_forcing_type(fx%G, fl, shelf=.true., shelf_sfc_accumulation=.true.)
  call check_group(error, fx, "ice shelf with surface accumulation", fl, 4)
  call allocate_forcing_type(fx%G, fl, shelf_sfc_accumulation=.true.)
  call check_group(error, fx, "surface accumulation without an ice shelf", fl, 0)
  call allocate_forcing_type(fx%G, fl, iceberg=.true.)
  call check_group(error, fx, "icebergs", fl, 3)
  call allocate_forcing_type(fx%G, fl, cfc=.true.)
  call check_group(error, fx, "CFCs", fl, 2)
  call allocate_forcing_type(fx%G, fl, waves=.true.)
  call check_group(error, fx, "waves", fl, 1)
  call allocate_forcing_type(fx%G, fl, lamult=.true.)
  call check_group(error, fx, "Langmuir enhancement", fl, 1)
  call allocate_forcing_type(fx%G, fl, marbl=.true.)
  call check_group(error, fx, "MARBL", fl, 13)
  call allocate_forcing_type(fx%G, fl, carbon=.true.)
  call check_group(error, fx, "carbon", fl, 1)
  call allocate_forcing_type(fx%G, fl, cfc=.true., marbl=.true., waves=.true.)
  call check_group(error, fx, "CFCs with MARBL and waves share fields", fl, 13)

  ! Allocating again does not replace fields that are already allocated.
  call allocate_forcing_type(fx%G, fl, water=.true.)
  fl%evap(fx%G%isc,fx%G%jsc) = 5.0
  call allocate_forcing_type(fx%G, fl, water=.true., heat=.true.)
  call check_real(error, fl%evap(fx%G%isc,fx%G%jsc), 5.0, thr=0.0, more="allocating again keeps the old fields")
  call check(error, associated(fl%sw), more="allocating again adds new groups")
  call deallocate_forcing_type(fl) ; call free_leaks(fl)

  ! Categories of ice have three-dimensional fields with one more category than requested.
  call allocate_forcing_type(fx%G, fl, ice_ncat=3)
  call check(error, associated(fl%fracr_cat) .and. associated(fl%qsw_cat), &
      more="fields of ice categories are allocated")
  call check(error, all(shape(fl%fracr_cat) == [fx%G%ied-fx%G%isd+1, fx%G%jed-fx%G%jsd+1, 4]), &
             more="the fractions of the ice categories have the data domain and 4 categories")
  call check(error, all(lbound(fl%qsw_cat) == [fx%G%isd, fx%G%jsd, 1]), &
      more="the shortwave by category has the data domain")
  call deallocate_forcing_type(fl)
  call check(error, .not.(associated(fl%fracr_cat) .or. associated(fl%qsw_cat)), &
             more="deallocate_forcing_type frees the ice categories")
  call allocate_forcing_type(fx%G, fl, ice_ncat=0)
  call check(error, .not.associated(fl%fracr_cat), more="no fields of ice categories are allocated for no categories")

  ! The flag for fixing the accumulation of ustar_gustless is the inverse of the flag for the bug.
  call check(error, fl%gustless_accum_bug, more="the bug in the accumulation of ustar_gustless is on by default")
  call allocate_forcing_type(fx%G, fl, fix_accum_bug=.true.)
  call check(error, .not.fl%gustless_accum_bug, more="fix_accum_bug turns off the bug")
  call allocate_forcing_type(fx%G, fl, fix_accum_bug=.false.)
  call check(error, fl%gustless_accum_bug, more="fix_accum_bug false turns on the bug")
  call test_fixture_end(fx)
end subroutine test_allocate_groups

!> A forcing type that is allocated from a reference has the same groups of fields, with the bounds of the grid that
!! it is given, which can be the grid with its indices rotated by a quarter turn, and has the flag for the bug in the
!! accumulation of ustar_gustless of the reference.
subroutine test_allocate_ref(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(forcing) :: ref, copy ! The reference fluxes and those allocated from them
  type(ocean_grid_type) :: Gr ! A grid with the indices of the grid of the test rotated by a quarter turn
  type(field_ref), allocatable :: lref(:), lcopy(:) ! The fields of the reference and the copy
  integer :: n, isd, ied, jsd, jed

  call test_fixture_init(fx, "forcing_alloc_ref")
  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed
  call allocate_forcing_type(fx%G, ref, water=.true., heat=.true., ustar=.true., press=.true., shelf=.true., &
                             iceberg=.true., salt=.true., tau_mag=.true., carbon=.true., fix_accum_bug=.true.)
  ! Fields that the drivers allocate are also copied.
  allocate(ref%sw_vis_dir(isd:ied,jsd:jed), ref%sw_vis_dif(isd:ied,jsd:jed), ref%sw_nir_dir(isd:ied,jsd:jed), &
           ref%sw_nir_dif(isd:ied,jsd:jed), ref%salt_flux_in(isd:ied,jsd:jed), ref%salt_flux_added(isd:ied,jsd:jed), &
           ref%p_surf_full(isd:ied,jsd:jed), ref%heat_added(isd:ied,jsd:jed), ref%buoy(isd:ied,jsd:jed), &
           ref%BBL_tidal_dis(isd:ied,jsd:jed), ref%ustar_tidal(isd:ied,jsd:jed), source=1.0)
  lref = list_fluxes(ref)

  Gr%isd = jsd ; Gr%ied = jed ; Gr%jsd = isd ; Gr%jed = ied
  Gr%IsdB = fx%G%JsdB ; Gr%IedB = fx%G%JedB ; Gr%JsdB = fx%G%IsdB ; Gr%JedB = fx%G%IedB
  call allocate_forcing_type(ref, Gr, copy, turns=1)
  lcopy = list_fluxes(copy)
  call check(error, size(lcopy), size(lref), more="the copy has as many fields as the reference")
  do n=1,size(lref)
    call check(error, has_field(lcopy, lref(n)%name), more="the copy has "//trim(lref(n)%name)//" like the reference")
  enddo
  do n=1,size(lcopy)
    call check(error, all(lbound(lcopy(n)%p) == [jsd, isd]) .and. all(ubound(lcopy(n)%p) == [jed, ied]), &
               more=trim(lcopy(n)%name)//" of the copy has the bounds of the rotated grid")
    call check_real(error, sum(abs(lcopy(n)%p)), 0.0, thr=0.0, more=trim(lcopy(n)%name)//" of the copy is zero")
  enddo
  call check(error, .not.copy%gustless_accum_bug, &
      more="the copy has the flag for the accumulation bug of the reference")
  call deallocate_forcing_type(copy) ; call free_leaks(copy)

  ! With no turns, the copy has the bounds of the grid.
  ref%gustless_accum_bug = .true.
  call allocate_forcing_type(ref, fx%G, copy)
  call check(error, size(list_fluxes(copy)), size(lref), &
      more="the copy with no turns has as many fields as the reference")
  call check(error, all(lbound(copy%evap) == [isd, jsd]), more="the copy with no turns has the bounds of the grid")
  call check(error, copy%gustless_accum_bug, more="the copy with no turns has the flag of the reference")
  call deallocate_forcing_type(copy) ; call free_leaks(copy)
  call deallocate_forcing_type(ref) ; call free_leaks(ref)
  call test_fixture_end(fx)
end subroutine test_allocate_ref

!> Deallocate the fields of a mechanical forcing type that deallocate_mech_forcing does not, so that a test does not
!! leak them
subroutine free_mech_leaks(fo)
  type(mech_forcing), intent(inout) :: fo !< The mechanical forcing

  if (associated(fo%stk_wavenumbers)) deallocate(fo%stk_wavenumbers)
  if (associated(fo%ustkb)) deallocate(fo%ustkb)
  if (associated(fo%vstkb)) deallocate(fo%vstkb)
end subroutine free_mech_leaks

!> Check that the mechanical forcing has the expected number of two-dimensional fields, and that deallocating it
!! frees them, and then free all of them
subroutine check_mech_group(error, label, fo, n_expected)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  character(len=*), intent(in) :: label !< A name for the group of fields
  type(mech_forcing), intent(inout) :: fo !< The mechanical forcing
  integer, intent(in) :: n_expected !< The expected number of fields
  type(field_ref), allocatable :: list(:) ! The allocated fields
  integer :: n

  list = list_forces(fo)
  call check(error, size(list), n_expected, more=label//": the number of fields that are allocated")
  do n=1,size(list)
    call check_real(error, sum(abs(list(n)%p)), 0.0, thr=0.0, more=label//": "//trim(list(n)%name)//" is zero")
  enddo
  call deallocate_mech_forcing(fo)
  call check(error, size(list_forces(fo)), 0, more=label//": deallocate_mech_forcing frees the fields")
  call free_mech_leaks(fo)
end subroutine check_mech_group

!> The groups of the mechanical forcing have the right fields with the right staggering: the stress on the faces of
!! the cells, 2 fields; ustar with tau_mag, 2; tau_mag alone, 1; pressure with the net mass source, 3; the ice
!! shelf rigidity and fraction at the faces, 4; and icebergs, 2.  The Stokes drift has a wave number and a pair of
!! fields for each band.  A forcing allocated from a reference has the same groups.
subroutine test_allocate_mech(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(mech_forcing) :: fo, copy ! The mechanical forcing and a copy allocated from it
  type(ocean_grid_type) :: Gr ! A grid with the indices of the grid of the test rotated by a quarter turn
  integer :: isd, ied, jsd, jed, IsdB, IedB, JsdB, JedB

  call test_fixture_init(fx, "forcing_alloc_mech")
  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed
  IsdB = fx%G%IsdB ; IedB = fx%G%IedB ; JsdB = fx%G%JsdB ; JedB = fx%G%JedB
  call allocate_mech_forcing(fx%G, fo)
  call check_mech_group(error, "no flags", fo, 0)
  call allocate_mech_forcing(fx%G, fo, stress=.true.)
  call check(error, all(lbound(fo%taux) == [IsdB, jsd]) .and. all(ubound(fo%taux) == [IedB, jed]), &
             more="taux is on the u-faces")
  call check(error, all(lbound(fo%tauy) == [isd, JsdB]) .and. all(ubound(fo%tauy) == [ied, JedB]), &
             more="tauy is on the v-faces")
  call check_mech_group(error, "stress", fo, 2)
  call allocate_mech_forcing(fx%G, fo, ustar=.true.)
  call check_mech_group(error, "ustar", fo, 2)
  call allocate_mech_forcing(fx%G, fo, tau_mag=.true.)
  call check_mech_group(error, "tau_mag", fo, 1)
  call allocate_mech_forcing(fx%G, fo, press=.true.)
  call check_mech_group(error, "pressure", fo, 3)
  call allocate_mech_forcing(fx%G, fo, shelf=.true.)
  call check(error, all(lbound(fo%rigidity_ice_u) == [IsdB, jsd]) .and. all(lbound(fo%frac_shelf_v) == [isd, JsdB]), &
             more="the ice shelf fields are on the faces")
  call check_mech_group(error, "ice shelf", fo, 4)
  call allocate_mech_forcing(fx%G, fo, iceberg=.true.)
  call check_mech_group(error, "icebergs", fo, 2)

  call allocate_mech_forcing(fx%G, fo, waves=.true., num_stk_bands=3)
  call check(error, size(fo%stk_wavenumbers) == 3, more="there is a wave number for each Stokes band")
  call check(error, all(shape(fo%ustkb) == [ied-isd+1, jed-jsd+1, 3]) .and. all(shape(fo%vstkb) == shape(fo%ustkb)), &
             more="the Stokes drift has a field for each band")
  call check_real(error, sum(abs(fo%ustkb)) + sum(abs(fo%vstkb)) + sum(abs(fo%stk_wavenumbers)), 0.0, thr=0.0, &
                  more="the Stokes drift starts at zero")
  call free_mech_leaks(fo)
  call allocate_mech_forcing(fx%G, fo, waves=.true., num_stk_bands=0)
  call check(error, .not.associated(fo%ustkb), more="there are no Stokes drift fields for no bands")
  call allocate_mech_forcing(fx%G, fo, waves=.false., num_stk_bands=3)
  call check(error, .not.associated(fo%ustkb), more="there are no Stokes drift fields without waves")

  ! From a reference, with the bounds of a rotated grid
  Gr%isd = jsd ; Gr%ied = jed ; Gr%jsd = isd ; Gr%jed = ied
  Gr%IsdB = JsdB ; Gr%IedB = JedB ; Gr%JsdB = IsdB ; Gr%JedB = IedB
  call allocate_mech_forcing(fx%G, fo, stress=.true., ustar=.true., shelf=.true., press=.true., iceberg=.true.)
  call allocate_mech_forcing(fo, Gr, copy)
  call check(error, size(list_forces(copy)), size(list_forces(fo)), more="the copy has as many fields as the reference")
  call check(error, all(lbound(copy%taux) == [JsdB, isd]) .and. all(ubound(copy%tauy) == [jed, IedB]), &
             more="the stress of the copy is on the faces of the rotated grid")
  call check(error, all(lbound(copy%p_surf) == [jsd, isd]), more="the pressure of the copy has the rotated bounds")
  call check(error, associated(copy%frac_shelf_u) .and. associated(copy%area_berg) .and. associated(copy%ustar) &
             .and. associated(copy%net_mass_src), more="the copy has the groups of the reference")
  call deallocate_mech_forcing(copy) ; call deallocate_mech_forcing(fo)
  call test_fixture_end(fx)
end subroutine test_allocate_mech

! ----------------------------------------------------------------------------------------------------------------
!  Extraction of the fluxes
! ----------------------------------------------------------------------------------------------------------------

!> Check that a value agrees with the expected value to within a relative tolerance of rel_tol
subroutine chk(error, actual, expected, more)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  real,             intent(in) :: actual   !< The value to test [A]
  real,             intent(in) :: expected !< The expected value [A]
  character(len=*), intent(in) :: more     !< A description of the value

  call check_real(error, actual, expected, thr=rel_tol*abs(expected), more=more)
end subroutine chk

!> The sum of the water fluxes into the ocean, including the salt flux if the water is in units of mass, as
!! it is when not Boussinesq, in MKS units [kg m-2 s-1]
real function exp_mass_in(fx, ii, jj)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  integer, intent(in) :: ii !< The i-index relative to the first computational point
  integer, intent(in) :: jj !< The j-index relative to the first computational point
  integer :: c

  exp_mass_in = 0.0
  do c=iEVAP,iSIM ; exp_mass_in = exp_mass_in + fm(c, ii, jj) ; enddo
  if (.not.fx%GV%Boussinesq) exp_mass_in = exp_mass_in + fm(iSALT, ii, jj)
end function exp_mass_in

!> The sum of the water fluxes that leave the ocean (those of evaporation, liquid precipitation, virtual
!! precipitation and sea ice melt that are negative) [kg m-2 s-1]
real function exp_mass_out(ii, jj)
  integer, intent(in) :: ii !< The i-index relative to the first computational point
  integer, intent(in) :: jj !< The j-index relative to the first computational point

  exp_mass_out = min(fm(iEVAP, ii, jj), 0.0) + min(fm(iLPREC, ii, jj), 0.0) + &
                 min(fm(iSIM, ii, jj), 0.0) + min(fm(iVPREC, ii, jj), 0.0)
end function exp_mass_out

!> The heat flux that is not penetrating shortwave radiation, which is that of the shortwave, longwave, latent and
!! sensible fluxes, the sea ice melt heat and the added heat, less the penetrating part of the shortwave [W m-2]
real function exp_heat(ii, jj)
  integer, intent(in) :: ii !< The i-index relative to the first computational point
  integer, intent(in) :: jj !< The j-index relative to the first computational point
  integer :: c

  exp_heat = 0.0
  do c=iSW,iHADD ; exp_heat = exp_heat + fm(c, ii, jj) ; enddo
  exp_heat = exp_heat - pen_frac * fm(iSW, ii, jj)
end function exp_heat

!> The heat flux that would be removed from the total by the heat content of runoff and calving, which are not
!! included in the net heat unless they are provided, and which is replaced by the heat of the same water at the
!! temperature of the top layer [W m-2].  The first argument chooses the liquid or frozen runoff.
real function exp_runoff_heat(frozen, ii, jj)
  logical, intent(in) :: frozen !< If true, use the frozen runoff, otherwise the liquid
  integer, intent(in) :: ii !< The i-index relative to the first computational point
  integer, intent(in) :: jj !< The j-index relative to the first computational point

  if (frozen) then
    exp_runoff_heat = (fm(iHCFR, ii, jj) - Cp_mks*T_top*fm(iFRUN, ii, jj)) + &
                      (fm(iHCFRG, ii, jj) - Cp_mks*T_top*fm(iFRUNG, ii, jj))
  else
    exp_runoff_heat = (fm(iHCLR, ii, jj) - Cp_mks*T_top*fm(iLRUN, ii, jj)) + &
                      (fm(iHCLRG, ii, jj) - Cp_mks*T_top*fm(iLRUNG, ii, jj))
  endif
end function exp_runoff_heat

!> Extract the fluxes for a row of the state with the optics and with no flux limiting, and with no heat content
!! from the runoff or calving
subroutine extract_row(fx, st, j, FluxRescaleDepth, river, calving, aggregate, nsw, nIO, nOut, nHeat, nSalt, pen)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(flux_state), target, intent(inout) :: st !< The state
  integer, intent(in) :: j !< The row to work on
  real,    intent(in) :: FluxRescaleDepth !< The depth above which fluxes are scaled away [m]
  logical, intent(in) :: river   !< If true, use the heat content of liquid runoff
  logical, intent(in) :: calving !< If true, use the heat content of frozen runoff
  logical, intent(in) :: aggregate !< If true, aggregate the mass fluxes
  integer, intent(in) :: nsw !< The number of bands of penetrating shortwave radiation
  real, intent(out) :: nIO(fx%G%isd:fx%G%ied) !< The net mass in [H ~> m or kg m-2]
  real, intent(out) :: nOut(fx%G%isd:fx%G%ied) !< The net mass out [H ~> m or kg m-2]
  real, intent(out) :: nHeat(fx%G%isd:fx%G%ied) !< The net heat [C H ~> degC m or degC kg m-2]
  real, intent(out) :: nSalt(fx%G%isd:fx%G%ied) !< The net salt [S H ~> ppt m or ppt kg m-2]
  real, intent(out) :: pen(max(1,nsw),fx%G%isd:fx%G%ied) !< The penetrating shortwave radiation
                                                           !! [C H ~> degC m or degC kg m-2]
  type(optics_type), pointer :: optics_p ! A pointer to the optics

  optics_p => st%optics
  call extractFluxes1d(fx%G, fx%GV, fx%US, st%fl, optics_p, nsw, j, dt_s*fx%US%s_to_T, &
                       FluxRescaleDepth*fx%GV%m_to_H, river, calving, st%h(:,j,:), st%tv%T(:,j,:), &
                       nIO, nOut, nHeat, nSalt, pen, st%tv, aggregate)
end subroutine extract_row

!> The mass, heat and salt fluxes that are extracted are those of the fluxes with the documented signs.  The net mass
!! flux into the ocean is the sum of the water fluxes (positive into the ocean), the mass out of the ocean is the sum
!! of those of evaporation, liquid precipitation, virtual precipitation and sea ice melt that are negative, the net
!! heat is the sum of the shortwave, longwave, latent, sensible, sea ice melt heat and added heat less the part of the
!! shortwave that penetrates, over the heat capacity, and the salt flux is in ppt kg m-2 (g m-2) per kg m-2 s-1.  The
!! penetrating shortwave radiation is that of the optics.  The heat contents that are diagnosed are the heat capacity
!! times the flux times the temperature of the top layer for the water that enters the ocean.  Rates are the same
!! as the time integrals divided by the time step.  Without the bands of penetrating shortwave radiation all of the
!! shortwave radiation is in the net heat.  The 2-d routine does the same for every row.
subroutine test_extract(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(flux_state), target :: st ! The state
  type(optics_type), pointer :: optics_p ! A pointer to the optics
  real, allocatable :: nIO(:), nOut(:), nHeat(:), nSalt(:), pen(:,:), nonpen(:) ! The extracted fluxes
  real, allocatable :: rHeat(:), rSalt(:), rMass(:), rPen(:,:) ! The rates
  real, allocatable :: nIO2(:,:), nOut2(:,:), nHeat2(:,:), nSalt2(:,:), pen2(:,:,:) ! The extracted fluxes of all rows
  real :: dt ! The time step [T ~> s]
  real :: H2kg ! The conversion from thickness units to kg m-2 [kg m-2 H-1 ~> 1 or kg m-3]
  real :: Q2W ! The conversion from heat flux units to W m-2 [W m-2 Q-1 R-1 Z-1 T ~> 1]
  real :: in_all, outv ! The sum of the mass fluxes and of those leaving the ocean [kg m-2 s-1]
  real :: hc_in, hc_out ! The heat content of the mass that enters and leaves [W m-2]
  integer :: i, j, is, ie, js, je, ii, jj, isd, ied, jsd, jed

  call test_fixture_init(fx, "forcing_extract", [ eos_lines, optics_lines ])
  call set_up_state(fx, st, .false.)
  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed
  dt = dt_s * fx%US%s_to_T ; H2kg = fx%GV%H_to_kg_m2 ; Q2W = fx%US%QRZ_T_to_W_m2
  optics_p => st%optics
  allocate(nIO(isd:ied), nOut(isd:ied), nHeat(isd:ied), nSalt(isd:ied), nonpen(isd:ied), pen(1,isd:ied))
  allocate(rHeat(isd:ied), rSalt(isd:ied), rMass(isd:ied), rPen(1,isd:ied))
  if (fx%GV%Boussinesq) call check_real(error, H2kg / fx%GV%H_to_m, rho0_mks(fx), thr=rel_tol*rho0_mks(fx), &
                                        more="a thickness of 1 m is a mass of Rho0 kg m-2 when Boussinesq")

  j = js + 1 ; jj = j - js
  call extractFluxes1d(fx%G, fx%GV, fx%US, st%fl, optics_p, 1, j, dt, 0.0, .false., .false., st%h(:,j,:), &
                       st%tv%T(:,j,:), nIO, nOut, nHeat, nSalt, pen, st%tv, .true., nonpenSW=nonpen, &
                       netmassInOut_rate=rMass, net_Heat_rate=rHeat, net_salt_rate=rSalt, pen_sw_bnd_rate=rPen)
  call check(error, st%fl%num_msg, 0, &
      more="there is no warning about penetrating shortwave radiation that is too large")
  do i=is,ie
    ii = i - is
    in_all = exp_mass_in(fx, ii, jj) ; outv = exp_mass_out(ii, jj)
    call chk(error, nIO(i) * H2kg, dt_s * in_all, "net mass flux in is the sum of the water fluxes [kg m-2]")
    call chk(error, nOut(i) * H2kg, dt_s * outv, "mass flux out is the sum of the fluxes that leave [kg m-2]")
    call chk(error, nHeat(i) * fx%US%C_to_degC * H2kg, dt_s * exp_heat(ii, jj) / Cp_mks, &
             "net heat is the surface heat less the penetrating shortwave radiation [degC kg m-2]")
    call chk(error, pen(1,i) * fx%US%C_to_degC * H2kg, dt_s * pen_frac * fm(iSW, ii, jj) / Cp_mks, &
             "penetrating shortwave radiation is that of the optics [degC kg m-2]")
    call chk(error, nonpen(i) * fx%US%C_to_degC * H2kg, dt_s * (1.0 - pen_frac) * fm(iSW, ii, jj) / Cp_mks, &
             "non-penetrating shortwave radiation is the rest of the shortwave [degC kg m-2]")
    call chk(error, nSalt(i) * fx%US%S_to_ppt * H2kg, dt_s * 1000.0 * fm(iSALT, ii, jj), &
             "net salt is 1000 times the salt flux [ppt kg m-2]")
    ! The rates are the same quantities per unit time.
    call chk(error, rMass(i) * dt, nIO(i), "the rate of mass in times the time step is the net mass in")
    call chk(error, rHeat(i) * dt, nHeat(i), "the rate of heating times the time step is the net heat")
    call chk(error, rSalt(i) * dt, nSalt(i), "the rate of salt flux times the time step is the net salt")
    call chk(error, rPen(1,i) * dt, pen(1,i), "the rate of penetrating shortwave times the time step is that flux")
    ! The heat content of the water entering the ocean at the temperature of the top layer.
    call chk(error, st%fl%heat_content_lprec(i,j) * Q2W, merge(Cp_mks*T_top*fm(iLPREC, ii, jj), 0.0, &
             fm(iLPREC, ii, jj) > 0.0), "heat content of liquid precipitation, if it enters the ocean [W m-2]")
    call chk(error, st%fl%heat_content_fprec(i,j) * Q2W, merge(Cp_mks*T_top*fm(iFPREC, ii, jj), 0.0, &
             fm(iFPREC, ii, jj) > 0.0), "heat content of frozen precipitation, if it enters the ocean [W m-2]")
    call chk(error, st%fl%heat_content_vprec(i,j) * Q2W, merge(Cp_mks*T_top*fm(iVPREC, ii, jj), 0.0, &
             fm(iVPREC, ii, jj) > 0.0), "heat content of virtual precipitation, if it enters the ocean [W m-2]")
    call chk(error, st%fl%heat_content_cond(i,j) * Q2W, merge(Cp_mks*T_top*fm(iEVAP, ii, jj), 0.0, &
             fm(iEVAP, ii, jj) > 0.0), "heat content of condensation, if the evaporation is negative [W m-2]")
    call chk(error, st%fl%heat_content_lrunoff(i,j) * Q2W, Cp_mks*T_top*fm(iLRUN, ii, jj), &
             "heat content of liquid runoff at the temperature of the top layer [W m-2]")
    call chk(error, st%fl%heat_content_frunoff(i,j) * Q2W, Cp_mks*T_top*fm(iFRUN, ii, jj), &
             "heat content of frozen runoff at the temperature of the top layer [W m-2]")
    call chk(error, st%fl%heat_content_lrunoff_glc(i,j) * Q2W, Cp_mks*T_top*fm(iLRUNG, ii, jj), &
             "heat content of glacier liquid runoff at the temperature of the top layer [W m-2]")
    call chk(error, st%fl%heat_content_frunoff_glc(i,j) * Q2W, Cp_mks*T_top*fm(iFRUNG, ii, jj), &
             "heat content of glacier frozen runoff at the temperature of the top layer [W m-2]")
    ! The aggregated heat content of the mass that enters and leaves, which depends on the sign of the net mass flux.
    if (in_all > 0.0) then
      hc_in = -Cp_mks*T_top*outv ; hc_out = Cp_mks*T_top*outv
    else
      hc_in = Cp_mks*T_top*(in_all - outv) ; hc_out = -Cp_mks*T_top*(in_all - outv)
    endif
    call chk(error, st%fl%heat_content_massin(i,j) * Q2W, hc_in, &
             "heat content of the mass that enters with the water fluxes aggregated [W m-2]")
    call chk(error, st%fl%heat_content_massout(i,j) * Q2W, hc_out, &
             "heat content of the mass that leaves with the water fluxes aggregated [W m-2]")
  enddo
  call check(error, any([(fm(iLPREC, i-is, jj) < 0.0, i=is,ie)]), &
      more="a column has liquid precipitation that is negative")
  call check(error, any([(exp_mass_in(fx, i-is, jj) > 0.0, i=is,ie)]) .and. any([(exp_mass_in(fx, i-is, jj) < 0.0, &
      i=is,ie)]), &
             more="the columns have net mass fluxes into and out of the ocean")
  call check_real(error, sum(abs(st%tv%TempxPmE)), 0.0, thr=0.0, more="TempxPmE is not changed without runoff heat")

  ! Without aggregation, the heat content of the mass that enters and leaves is set to zero.
  call extract_row(fx, st, j, 0.0, .false., .false., .false., 1, nIO, nOut, nHeat, nSalt, pen)
  call check_real(error, sum(abs(st%fl%heat_content_massin(is:ie,j))) + sum(abs(st%fl%heat_content_massout(is:ie,j))), &
                  0.0, thr=0.0, more="the heat content of the mass that enters and leaves is zero if not aggregated")

  ! With no bands of penetrating shortwave radiation, all of the shortwave radiation is in the net heat.
  call extract_row(fx, st, j, 0.0, .false., .false., .true., 0, nIO, nOut, nHeat, nSalt, pen)
  do i=is,ie
    ii = i - is
    call chk(error, nHeat(i) * fx%US%C_to_degC * H2kg, dt_s * (exp_heat(ii, jj) + pen_frac*fm(iSW, ii, jj)) / Cp_mks, &
             "with no penetrating bands all of the shortwave radiation is in the net heat [degC kg m-2]")
    call check_real(error, pen(1,i), 0.0, thr=0.0, more="there is no penetrating shortwave radiation with no bands")
  enddo

  ! The 2-d routine gives the same results for all of the rows.
  allocate(nIO2(isd:ied,jsd:jed), nOut2(isd:ied,jsd:jed), nHeat2(isd:ied,jsd:jed), nSalt2(isd:ied,jsd:jed))
  allocate(pen2(1,isd:ied,jsd:jed))
  call load_fluxes(fx, st%fl)
  call extractFluxes2d(fx%G, fx%GV, fx%US, st%fl, optics_p, 1, dt, 0.0, .false., .false., st%h, st%tv%T, &
                       nIO2, nOut2, nHeat2, nSalt2, pen2, st%tv, .false.)
  do j=js,je ; do i=is,ie
    ii = i - is ; jj = j - js
    call chk(error, nIO2(i,j) * H2kg, dt_s * exp_mass_in(fx, ii, jj), "2-d net mass flux in [kg m-2]")
    call chk(error, nOut2(i,j) * H2kg, dt_s * exp_mass_out(ii, jj), "2-d mass flux out [kg m-2]")
    call chk(error, nHeat2(i,j) * fx%US%C_to_degC * H2kg, dt_s * exp_heat(ii, jj) / Cp_mks, &
        "2-d net heat [degC kg m-2]")
    call chk(error, nSalt2(i,j) * fx%US%S_to_ppt * H2kg, dt_s * 1000.0 * fm(iSALT, ii, jj), "2-d net salt [ppt kg m-2]")
    call chk(error, pen2(1,i,j) * fx%US%C_to_degC * H2kg, dt_s * pen_frac * fm(iSW, ii, jj) / Cp_mks, &
             "2-d penetrating shortwave radiation [degC kg m-2]")
  enddo ; enddo

  call tear_down_state(st)
  call test_fixture_end(fx)
end subroutine test_extract

!> Fluxes are scaled away in shallow water: a column that is shallower than FluxRescaleDepth has all of the fluxes
!! of mass, heat, salt and penetrating shortwave radiation multiplied by the ratio of its depth to that depth.  If the
!! penetrating shortwave radiation exceeds the shortwave radiation, a warning is given, up to max_msg times.
subroutine test_extract_scaling(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(flux_state), target :: st ! The state
  real, allocatable :: nIO(:), nOut(:), nHeat(:), nSalt(:), pen(:,:) ! The fluxes without scaling
  real, allocatable :: sIO(:), sOut(:), sHeat(:), sSalt(:), spen(:,:) ! The fluxes with scaling
  real :: scale(4) ! The expected scale of the fluxes in each column [nondim]
  real :: depth(4) ! The depths of the columns [m]
  integer :: i, j, is, ie, js, isd, ied, n

  call test_fixture_init(fx, "forcing_extract_scale", [ eos_lines, optics_lines ])
  call set_up_state(fx, st, .false.)
  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; isd = fx%G%isd ; ied = fx%G%ied
  j = js
  allocate(nIO(isd:ied), nOut(isd:ied), nHeat(isd:ied), nSalt(isd:ied), pen(1,isd:ied))
  allocate(sIO(isd:ied), sOut(isd:ied), sHeat(isd:ied), sSalt(isd:ied), spen(1,isd:ied))
  call extract_row(fx, st, j, 0.0, .false., .false., .true., 1, nIO, nOut, nHeat, nSalt, pen)
  ! Make the first column 50 m deep and the second 25 m deep, the others stay 100 m deep.
  st%h(is,:,:) = 0.5 * st%h(is,:,:) ; st%h(is+1,:,:) = 0.25 * st%h(is+1,:,:)
  depth = [50.0, 25.0, 100.0, 100.0]
  do n=1,3
    call load_fluxes(fx, st%fl)
    call extract_row(fx, st, j, 100.0*real(n), .false., .false., .true., 1, sIO, sOut, sHeat, sSalt, spen)
    do i=is,ie
      scale(i-is+1) = min(1.0, depth(i-is+1) / (100.0*real(n)))
      call chk(error, sIO(i), scale(i-is+1) * nIO(i), "net mass flux is scaled by the depth over FluxRescaleDepth")
      call chk(error, sOut(i), scale(i-is+1) * nOut(i), "mass flux out is scaled by the depth over FluxRescaleDepth")
      call chk(error, sHeat(i), scale(i-is+1) * nHeat(i), "net heat is scaled by the depth over FluxRescaleDepth")
      call chk(error, sSalt(i), scale(i-is+1) * nSalt(i), "net salt is scaled by the depth over FluxRescaleDepth")
      call chk(error, spen(1,i), scale(i-is+1) * pen(1,i), "penetrating shortwave is scaled by the depth ratio")
    enddo
    if (n == 2) then
      call check_real(error, scale(1), 0.25, thr=1.0e-14, &
                      more="the 50 m column is scaled by 0.25 at FluxRescaleDepth of 200 m")
      call check_real(error, scale(3), 0.5, thr=1.0e-14, &
                      more="the 100 m column is scaled by 0.5 at FluxRescaleDepth of 200 m")
      call check_real(error, sIO(is+1), 0.125 * nIO(is+1), thr=1.0e-11*abs(nIO(is+1)), &
                      more="the 25 m column is scaled by 0.125 at FluxRescaleDepth of 200 m")
    endif
  enddo

  ! A penetrating flux that is larger than the total shortwave flux gives a warning, with a limit on the number.
  st%optics%sw_pen_band(1,:,:) = 1.5 * st%fl%sw(:,:)
  call load_fluxes(fx, st%fl)
  call extract_row(fx, st, j, 0.0, .false., .false., .true., 1, nIO, nOut, nHeat, nSalt, pen)
  call check(error, st%fl%num_msg, st%fl%max_msg, more="warnings stop at the maximum number of messages")
  call extract_row(fx, st, j, 0.0, .false., .false., .true., 1, nIO, nOut, nHeat, nSalt, pen)
  call check(error, st%fl%num_msg, 2, more="there are no more warnings once the maximum is reached")
  call tear_down_state(st)
  call test_fixture_end(fx)
end subroutine test_extract_scaling

!> Runoff and calving that have their own heat content change the net heat by their heat content less the heat of
!! the same water at the temperature of the top layer, which is how it is otherwise added.  This is also recorded in
!! TempxPmE.  Without them, the heat content is diagnosed as that of the water at the temperature of the top layer.
subroutine test_extract_river(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(flux_state), target :: st ! The state
  real, allocatable :: nIO(:), nOut(:), nHeat(:), nSalt(:), pen(:,:) ! The extracted fluxes
  real, allocatable :: base(:), TxPmE0(:) ! The net heat with neither and the TempxPmE of the first call
  real :: dheat, dT ! The expected change in the net heat and in TempxPmE [degC kg m-2]
  integer :: i, j, is, ie, js, ii, jj, isd, ied, n
  logical :: river, calving

  call test_fixture_init(fx, "forcing_extract_river", [ eos_lines, optics_lines ])
  call set_up_state(fx, st, .false.)
  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; isd = fx%G%isd ; ied = fx%G%ied
  j = js ; jj = 0
  allocate(nIO(isd:ied), nOut(isd:ied), nHeat(isd:ied), nSalt(isd:ied), pen(1,isd:ied), base(isd:ied))
  call extract_row(fx, st, j, 0.0, .false., .false., .true., 1, nIO, nOut, nHeat, nSalt, pen)
  base(:) = nHeat(:)
  do n=1,3
    river = (n /= 2) ; calving = (n >= 2)
    call load_fluxes(fx, st%fl)
    st%tv%TempxPmE(:,:) = 0.0
    call extract_row(fx, st, j, 0.0, river, calving, .true., 1, nIO, nOut, nHeat, nSalt, pen)
    do i=is,ie
      ii = i - is
      dheat = 0.0
      if (river) dheat = dheat + exp_runoff_heat(.false., ii, jj)
      if (calving) dheat = dheat + exp_runoff_heat(.true., ii, jj)
      dheat = dt_s * dheat / Cp_mks
      call check_real(error, (nHeat(i) - base(i)) * fx%US%C_to_degC * fx%GV%H_to_kg_m2, dheat, &
                      thr=1.0e-10*abs(dt_s*fm(iSW, ii, jj)/Cp_mks), &
                      more="the heat content of runoff or calving replaces that at the top temperature [degC kg m-2]")
      call check_real(error, st%tv%TempxPmE(i,j) * fx%US%C_to_degC * fx%US%RZ_to_kg_m2, dheat, &
                      thr=1.0e-10*abs(dt_s*fm(iSW, ii, jj)/Cp_mks), &
                      more="TempxPmE records the heat content of runoff or calving [degC kg m-2]")
      if (.not.river) call chk(error, st%fl%heat_content_lrunoff(i,j) * fx%US%QRZ_T_to_W_m2, &
                               Cp_mks*T_top*fm(iLRUN, ii, jj), &
                                   "liquid runoff without a heat content has that of the top layer")
      if (.not.calving) call chk(error, st%fl%heat_content_frunoff(i,j) * fx%US%QRZ_T_to_W_m2, &
                                 Cp_mks*T_top*fm(iFRUN, ii, jj), &
                                     "calving without a heat content has that of the top layer")
    enddo
  enddo
  call tear_down_state(st)
  call test_fixture_end(fx)
end subroutine test_extract_river

!> When the heat content of mass fluxes is provided by the coupler (heat_content_evap is allocated), it is included
!! in the net heat and in TempxPmE, nothing is diagnosed for it in extractFluxes1d, and only the heat content of
!! virtual precipitation is calculated, as the heat capacity times the flux times the temperature where the flux
!! enters the ocean.
subroutine test_extract_enthalpy(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(flux_state), target :: st ! The state
  real, allocatable :: nIO(:), nOut(:), nHeat(:), nSalt(:), pen(:,:) ! The extracted fluxes
  real :: hc_sum ! The heat content of the water fluxes [W m-2]
  integer :: i, j, is, ie, js, ii, jj, isd, ied

  call test_fixture_init(fx, "forcing_extract_enthalpy", [ eos_lines, optics_lines ])
  call set_up_state(fx, st, .true.)
  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; isd = fx%G%isd ; ied = fx%G%ied
  j = js ; jj = 0
  call check(error, associated(st%fl%heat_content_evap) .and. .not.associated(st%fl%heat_content_massin), &
             more="the heat content of evaporation is allocated instead of that of the mass in and out")
  allocate(nIO(isd:ied), nOut(isd:ied), nHeat(isd:ied), nSalt(isd:ied), pen(1,isd:ied))
  call extract_row(fx, st, j, 0.0, .false., .false., .true., 1, nIO, nOut, nHeat, nSalt, pen)
  do i=is,ie
    ii = i - is
    hc_sum = fm(iHCLR, ii, jj) + fm(iHCFR, ii, jj) + fm(iHCLRG, ii, jj) + fm(iHCFRG, ii, jj) + &
             fm(iHCLP, ii, jj) + fm(iHCFP, ii, jj) + fm(iHCEVAP, ii, jj) + fm(iHCCOND, ii, jj)
    call check_real(error, nHeat(i) * fx%US%C_to_degC * fx%GV%H_to_kg_m2, dt_s * (exp_heat(ii, jj) + hc_sum) / Cp_mks, &
                    thr=1.0e-10*abs(dt_s*fm(iSW, ii, jj)/Cp_mks), &
                    more="the heat content of the mass fluxes from the coupler is in the net heat [degC kg m-2]")
    call check_real(error, st%tv%TempxPmE(i,j) * fx%US%C_to_degC * fx%US%RZ_to_kg_m2, dt_s * hc_sum / Cp_mks, &
                    thr=1.0e-10*abs(dt_s*fm(iSW, ii, jj)/Cp_mks), &
                    more="TempxPmE is the heat content of the mass fluxes from the coupler [degC kg m-2]")
    call chk(error, st%fl%heat_content_vprec(i,j) * fx%US%QRZ_T_to_W_m2, &
             merge(Cp_mks*fm(iVPREC, ii, jj)*T_top, 0.0, fm(iVPREC, ii, jj) > 0.0), &
             "the heat content of virtual precipitation is calculated where it enters the ocean [W m-2]")
    call chk(error, st%fl%heat_content_lprec(i,j) * fx%US%QRZ_T_to_W_m2, fm(iHCLP, ii, jj), &
             "the heat content of liquid precipitation from the coupler is not changed [W m-2]")
    call chk(error, st%fl%heat_content_evap(i,j) * fx%US%QRZ_T_to_W_m2, fm(iHCEVAP, ii, jj), &
             "the heat content of evaporation from the coupler is not changed [W m-2]")
  enddo
  call tear_down_state(st)
  call test_fixture_end(fx)
end subroutine test_extract_enthalpy

! ----------------------------------------------------------------------------------------------------------------
!  Buoyancy flux and friction velocity
! ----------------------------------------------------------------------------------------------------------------

!> The surface buoyancy flux with a linear equation of state, rho = 1000 - 0.2 T + 0.8 S, is
!!   B = g / rhoref**2 * (0.2 * Heat - 0.8 * Salt),
!! where Heat = Q / Cp is the net heat flux into the ocean, including the shortwave radiation, in degC kg m-2 s-1, and
!! Salt = 1000 * salt_flux - S * (net mass flux) is the net salt flux less the dilution by the water flux, in
!! ppt kg m-2 s-1, and rhoref is the Boussinesq reference density or, if not Boussinesq, the density of the top layer.
!! This is positive (stabilizing) for heating and for fresh water.  Below the surface the buoyancy flux is that of
!! the penetrating shortwave radiation remaining at each interface, which decays exponentially with the optical
!! depth above the interface (the part that reaches the bottom is not redistributed in this flux).
!! The 2-d routine is the 1-d routine for each row.
subroutine test_buoyancy(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(flux_state), target :: st ! The state
  type(optics_type), pointer :: optics_p ! A pointer to the optics
  real, allocatable :: B(:,:), nHM(:), nS(:) ! The buoyancy flux [L2 T-3 ~> m2 s-3], the net heat excluding the
                                             ! shortwave
                         ! radiation [C H T-1 ~> degC m s-1 or degC kg m-2 s-1] and the net salt flux
                         ! [S H T-1 ~> ppt m s-1 or ppt kg m-2 s-1] for one row
  real, allocatable :: B3(:,:,:), nHM2(:,:), nS2(:,:) ! The same for all rows
  real :: Heat, Salt, rhoref, B_exp, frac, pen_tot ! The net heat [degC kg m-2 s-1] and salt [ppt kg m-2 s-1] fluxes,
                         ! the reference density [kg m-3], the expected buoyancy flux [m2 s-3], the fraction of the
                         ! penetrating heat that remains at an interface [nondim], and the heat that penetrates [W m-2]
  real :: BtoMKS, H2kg ! The conversions of the buoyancy flux to m2 s-3 [m2 s-3 L-2 T3] and of thicknesses to kg m-2
  integer :: i, j, k, is, ie, js, je, ii, jj, isd, ied, jsd, jed, nz

  call test_fixture_init(fx, "forcing_buoyancy", [ eos_lines, optics_lines ])
  call set_up_state(fx, st, .false.)
  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed ; nz = fx%GV%ke
  BtoMKS = fx%US%L_to_m**2 * fx%US%s_to_T**3 ; H2kg = fx%GV%H_to_kg_m2
  allocate(st%tv%p_surf(isd:ied,jsd:jed), source=0.0)
  allocate(B(isd:ied,nz+1), nHM(isd:ied), nS(isd:ied))
  allocate(B3(isd:ied,jsd:jed,nz+1), nHM2(isd:ied,jsd:jed), nS2(isd:ied,jsd:jed), source=0.0)
  optics_p => st%optics
  rhoref = rho0_mks(fx)
  if (.not.fx%GV%Boussinesq) rhoref = 1000.0 - 0.2*T_top + 0.8*S_ref

  j = js + 1 ; jj = j - js
  call calculateBuoyancyFlux1d(fx%G, fx%GV, fx%US, st%fl, optics_p, 1, st%h, st%tv%T, st%tv%S, st%tv, j, B, nHM, nS)
  do i=is,ie
    ii = i - is
    Heat = (exp_heat(ii, jj) + pen_frac*fm(iSW, ii, jj)) / Cp_mks
    Salt = 1000.0*fm(iSALT, ii, jj) - S_ref*exp_mass_in(fx, ii, jj)
    B_exp = (g_mks(fx) / rhoref**2) * (0.2*Heat - 0.8*Salt)
    call chk(error, B(i,1) * BtoMKS, B_exp, "surface buoyancy flux of the heat, water and salt fluxes [m2 s-3]")
    call chk(error, nHM(i) * fx%US%C_to_degC * H2kg * fx%US%s_to_T, exp_heat(ii, jj) / Cp_mks, &
             "net heat flux without the shortwave radiation [degC kg m-2 s-1]")
    call chk(error, nS(i) * fx%US%S_to_ppt * H2kg * fx%US%s_to_T, Salt, &
             "net salt flux including the dilution by the water flux [ppt kg m-2 s-1]")
    if (fx%GV%Boussinesq) then
      pen_tot = pen_frac * fm(iSW, ii, jj)
      do k=2,nz+1
        ! The penetrating heat flux at the top of layer k decays exponentially with the optical depth above it.  What
        ! reaches the bottom is not redistributed in this flux, so it is not zero at the bottom.
        frac = exp(-real(k-1)*layer_m/pen_scale)
        B_exp = (g_mks(fx) / rhoref**2) * 0.2 * (pen_tot * frac / Cp_mks)
        call check_real(error, B(i,k) * BtoMKS, B_exp, thr=1.0e-10*abs(B(i,2) * BtoMKS), &
                        more="buoyancy flux of the penetrating shortwave radiation at an interface [m2 s-3]")
      enddo
    endif
  enddo
  call check(error, all(B(is:ie,1) > 0.0), more="heating and net fresh water make the surface buoyancy flux positive")

  ! All of the rows
  call calculateBuoyancyFlux2d(fx%G, fx%GV, fx%US, st%fl, optics_p, st%h, st%tv%T, st%tv%S, st%tv, B3, nHM2, nS2)
  do k=1,nz+1
    call check_real_array(error, B3(is:ie,j,k), B(is:ie,k), thr=0.0, &
                          more="the 2-d buoyancy flux of a row is that of the 1-d routine")
  enddo
  call check_real_array(error, nHM2(is:ie,j), nHM(is:ie), thr=0.0, &
      more="the 2-d net heat of a row is that of the 1-d routine")
  call check_real_array(error, nS2(is:ie,j), nS(is:ie), thr=0.0, &
      more="the 2-d net salt of a row is that of the 1-d routine")
  do j=js,je ; do i=is,ie
    ii = i - is ; jj = j - js
    Heat = (exp_heat(ii, jj) + pen_frac*fm(iSW, ii, jj)) / Cp_mks
    Salt = 1000.0*fm(iSALT, ii, jj) - S_ref*exp_mass_in(fx, ii, jj)
    call chk(error, B3(i,j,1) * BtoMKS, (g_mks(fx) / rhoref**2) * (0.2*Heat - 0.8*Salt), &
             "2-d surface buoyancy flux of the heat, water and salt fluxes [m2 s-3]")
  enddo ; enddo
  call tear_down_state(st)
  call test_fixture_end(fx)
end subroutine test_buoyancy

!> Check the friction velocity from a forcing type or a mechanical forcing type for the case in which the
!! friction velocity and the stress magnitude are both available, only the first, only the second, and the second
!! with the specific volume.  The friction velocity is that of the field when it is available (and the
!! model is Boussinesq or there is no stress magnitude), or sqrt(tau_mag / Rho0), or sqrt(tau_mag * SpV), in m s-1.
!! In the units of thickness per time it is the same times the density, in kg m-2 s-1.
subroutine check_ustar_cases(error, fx, use_forces)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  type(test_fixture_type), intent(in) :: fx !< The model setup
  logical, intent(in) :: use_forces !< If true, use a mechanical forcing type, otherwise a forcing type
  type(forcing) :: fl ! The fluxes
  type(mech_forcing) :: fo ! The mechanical forcing
  type(thermo_var_ptrs) :: tv_none, tv_spv ! Thermodynamic states without and with the specific volume
  real, allocatable :: U(:,:), us(:,:), tau(:,:) ! The friction velocity [Z T-1 ~> m s-1] or
                         ! [H T-1 ~> m s-1 or kg m-2 s-1], and the fields of ustar [Z T-1 ~> m s-1] and tau_mag
                         ! [R Z2 T-2 ~> Pa]
  real :: us_mks, tau_mks, spv_mks, rho0, expect ! The values of a column in MKS units [m s-1], [Pa], [m3 kg-1],
                         ! the density [kg m-3], and the expected friction velocity [m s-1] or [kg m-2 s-1]
  real :: got ! The friction velocity from the routine in MKS units [m s-1] or [kg m-2 s-1]
  character(len=60) :: label ! A name for the case
  integer :: i, j, is, ie, js, je, isd, ied, jsd, jed, icase, units, hs
  logical :: bous, halo_ok

  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed
  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
  bous = fx%GV%Boussinesq ; rho0 = rho0_mks(fx)
  allocate(U(isd:ied,jsd:jed), us(isd:ied,jsd:jed), tau(isd:ied,jsd:jed))
  do j=jsd,jed ; do i=isd,ied
    us(i,j) = 0.01 * pat(i-is, j-js) * fx%US%m_to_Z * fx%US%T_to_s
    tau(i,j) = 0.1 * pat(i-is, j-js) * fx%US%Pa_to_RLZ_T2 * fx%US%L_to_Z
  enddo ; enddo
  allocate(tv_spv%SpV_avg(isd:ied,jsd:jed,fx%GV%ke), source=0.0)
  do j=jsd,jed ; do i=isd,ied
    tv_spv%SpV_avg(i,j,:) = (1.0 + 0.001*real(i-is)) * fx%US%R_to_kg_m3 / 1030.0
  enddo ; enddo
  tv_spv%valid_SpV_halo = 2

  do icase=1,4
    ! Case 1 has ustar and tau_mag, case 2 only ustar, case 3 only tau_mag, and case 4 only tau_mag with SpV_avg.
    if (use_forces) then
      call allocate_mech_forcing(fx%G, fo, ustar=.true.)
      fo%ustar(:,:) = us(:,:) ; fo%tau_mag(:,:) = tau(:,:)
      if (icase == 2) then ; deallocate(fo%tau_mag) ; nullify(fo%tau_mag) ; endif
      if (icase >= 3) then ; deallocate(fo%ustar) ; nullify(fo%ustar) ; endif
    else
      call allocate_forcing_type(fx%G, fl, ustar=.true.)
      fl%ustar(:,:) = us(:,:) ; fl%tau_mag(:,:) = tau(:,:)
      if (icase == 2) then ; deallocate(fl%tau_mag) ; nullify(fl%tau_mag) ; endif
      if (icase >= 3) then ; deallocate(fl%ustar) ; nullify(fl%ustar) ; endif
    endif
    write(label, '(a,i0,a,l1)') "case ", icase, " for mechanical forcing ", use_forces
    do units=1,2 ; do hs=0,1
      U(:,:) = -1.0
      if (use_forces) then
        if (icase < 4) then
          call find_ustar(fo, tv_none, U, fx%G, fx%GV, fx%US, halo=hs, H_T_units=(units == 2))
        else
          call find_ustar(fo, tv_spv, U, fx%G, fx%GV, fx%US, halo=hs, H_T_units=(units == 2))
        endif
      else
        if (icase < 4) then
          call find_ustar(fl, tv_none, U, fx%G, fx%GV, fx%US, halo=hs, H_T_units=(units == 2))
        else
          call find_ustar(fl, tv_spv, U, fx%G, fx%GV, fx%US, halo=hs, H_T_units=(units == 2))
        endif
      endif
      halo_ok = .true.
      do j=js-hs,je+hs ; do i=is-hs,ie+hs
        us_mks = 0.01 * pat(i-is, j-js) ; tau_mks = 0.1 * pat(i-is, j-js)
        spv_mks = (1.0 + 0.001*real(i-is)) / 1030.0
        select case (icase)
          case (1) ; if (bous) then ; expect = us_mks ; else ; expect = sqrt(tau_mks / rho0) ; endif
          case (2) ; expect = us_mks
          case (3) ; expect = sqrt(tau_mks / rho0)
          case default ; expect = sqrt(tau_mks * spv_mks)
        end select
        ! In units of thickness per time the result is a mass flux in kg m-2 s-1: the velocity times the density.
        if (units == 2) then
          if (icase == 4) then ; expect = sqrt(tau_mks / spv_mks) ; else ; expect = expect * rho0 ; endif
          got = U(i,j) * fx%GV%H_to_kg_m2 * fx%US%s_to_T
        else
          got = U(i,j) * fx%US%Z_to_m * fx%US%s_to_T
        endif
        call chk(error, got, expect, trim(label)//": the friction velocity")
        if ((i < is) .or. (i > ie) .or. (j < js) .or. (j > je)) halo_ok = .false.
      enddo ; enddo
      ! Only the computational domain and the requested halo are set.
      call check(error, (U(is-1,js-1) == -1.0) .eqv. (hs == 0), &
          more=trim(label)//": the halo is set only when requested")
      call check(error, U(ie+2,je+2) == -1.0, more=trim(label)//": points beyond the halo are not set")
    enddo ; enddo
    if (use_forces) then
    call deallocate_mech_forcing(fo)
    else
    call deallocate_forcing_type(fl)
    call free_leaks(fl)
    endif
  enddo
  deallocate(tv_spv%SpV_avg)
end subroutine check_ustar_cases

!> The friction velocity is calculated from the forcing type and the mechanical forcing type in the same way.
subroutine test_find_ustar(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup

  call test_fixture_init(fx, "forcing_ustar")
  call check_ustar_cases(error, fx, .false.)
  call check_ustar_cases(error, fx, .true.)
  call test_fixture_end(fx)
end subroutine test_find_ustar

! ----------------------------------------------------------------------------------------------------------------
!  Accumulation and copies
! ----------------------------------------------------------------------------------------------------------------

!> How fluxes_accumulate treats a field of the fluxes: 1 if it is time averaged, 2 if it is copied from the new
!! fluxes (or from the forces), and 0 if it is not changed
integer function accum_kind(name)
  character(len=*), intent(in) :: name !< The name of the field

  select case (trim(name))
    case ('evap', 'lprec', 'fprec', 'vprec', 'lrunoff', 'frunoff', 'lrunoff_glc', 'frunoff_glc', 'seaice_melt', 'sw', &
          'sw_vis_dir', 'sw_vis_dif', 'sw_nir_dir', 'sw_nir_dif', 'lw', 'latent', 'sens', 'salt_flux', 'heat_added', &
          'heat_content_cond', 'heat_content_evap', 'heat_content_lprec', 'heat_content_fprec', &
          'heat_content_vprec', 'heat_content_lrunoff', 'heat_content_frunoff', 'heat_content_lrunoff_glc', &
          'heat_content_frunoff_glc', 'carbon_content_lrunoff', 'noy_dep', 'nhx_dep', 'atm_co2', 'atm_alt_co2', &
          'dust_flux', 'iron_flux', 'atm_fine_dust_flux', 'atm_coarse_dust_flux', 'atm_bc_flux', &
          'seaice_dust_flux', 'seaice_bc_flux', 'ice_fraction', 'u10_sqr', 'ustar', 'tau_mag', 'tau_mag_gustless')
      accum_kind = 1
    case ('p_surf', 'p_surf_full', 'ustar_shelf', 'iceshelf_melt', 'frac_shelf_h', 'shelf_sfc_mass_flux')
      accum_kind = 2
    case default
      accum_kind = 0
  end select
end function accum_kind

!> Allocate fluxes with all of the fields that are accumulated, and the fields that the drivers allocate
subroutine allocate_accum_fluxes(fx, fl, fix_bug)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(forcing), intent(inout) :: fl !< The fluxes
  logical, intent(in) :: fix_bug !< If true, fix the bug in the accumulation of ustar_gustless
  integer :: isd, ied, jsd, jed

  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed
  call allocate_forcing_type(fx%G, fl, water=.true., heat=.true., ustar=.true., tau_mag=.true., press=.true., &
                             salt=.true., shelf=.true., marbl=.true., carbon=.true., ice_ncat=2, fix_accum_bug=fix_bug)
  allocate(fl%sw_vis_dir(isd:ied,jsd:jed), fl%sw_vis_dif(isd:ied,jsd:jed), fl%sw_nir_dir(isd:ied,jsd:jed), &
           fl%sw_nir_dif(isd:ied,jsd:jed), fl%p_surf_full(isd:ied,jsd:jed), fl%heat_added(isd:ied,jsd:jed), source=0.0)
end subroutine allocate_accum_fluxes

!> Fill all of the fields of a list with a pattern that depends on the field and on a choice of the pattern
subroutine fill_pattern(fx, list, which)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(field_ref), intent(inout) :: list(:) !< The fields to fill
  integer, intent(in) :: which !< The choice of pattern, 1 or 2
  integer :: n, i, j

  do n=1,size(list)
    do j=lbound(list(n)%p,2),ubound(list(n)%p,2) ; do i=lbound(list(n)%p,1),ubound(list(n)%p,1)
      if (which == 1) then
        list(n)%p(i,j) = real(n) * pat(i-fx%G%isc, j-fx%G%jsc)
      else
        list(n)%p(i,j) = -(real(n) + 0.5) * pat(j-fx%G%jsc, i-fx%G%isc) + 0.25
      endif
    enddo ; enddo
  enddo
end subroutine fill_pattern

!> Time averaging of the fluxes with fluxes_accumulate and forcing_accumulate.  A flux that has been averaged over
!! a time dt_old is combined with a new flux over a time dt_new as (1 - wt) old + wt new, with the weight of the new
!! flux wt = dt_new / (dt_old + dt_new) and the accumulated time the sum of the times.  The pressure and the fields
!! of the ice shelf are copied from the new fluxes (or from the forces), ustar and tau_mag are averaged from the new
!! fluxes or from the forces, and the fields that are not mentioned are not changed.  The gustless friction velocity
!! is copied, not averaged, unless the bug in the accumulation is fixed.  If there is no previous time
!! the result is the new flux.
subroutine test_accumulate(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(forcing) :: old, new, fl ! The old fluxes, the new fluxes and the accumulated fluxes
  type(mech_forcing) :: fo ! The mechanical forcing
  type(field_ref), allocatable :: lold(:), lnew(:), lfl(:), lfo(:) ! The fields of the fluxes and forces
  real :: wt, wt_expect ! The weight of the new fluxes [nondim]
  real :: expect ! The expected value of a field [various]
  integer :: n, i, j, is, ie, js, je, k, scenario, isd, ied, jsd, jed
  logical :: fix_bug, use_forces

  call test_fixture_init(fx, "forcing_accumulate")
  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed
  do scenario=1,5
    ! Scenarios 1 and 2 use the gustless bug and fix it without forces, 3 and 4 do the same with forces, and 5 has no
    ! accumulated time before.
    fix_bug = (scenario == 2) .or. (scenario == 4) ; use_forces = (scenario == 3) .or. (scenario == 4)
    call allocate_accum_fluxes(fx, old, fix_bug) ; call allocate_accum_fluxes(fx, new, fix_bug)
    call allocate_accum_fluxes(fx, fl, fix_bug)
    lold = list_fluxes(old) ; lnew = list_fluxes(new) ; lfl = list_fluxes(fl)
    call fill_pattern(fx, lold, 1) ; call fill_pattern(fx, lnew, 2) ; call fill_pattern(fx, lfl, 1)
    old%dt_buoy_accum = 1200.0 * fx%US%s_to_T ; fl%dt_buoy_accum = old%dt_buoy_accum
    new%dt_buoy_accum = 600.0 * fx%US%s_to_T
    wt_expect = 600.0 / 1800.0
    if (scenario == 5) then ; fl%dt_buoy_accum = 0.0 ; wt_expect = 1.0 ; endif
    do k=1,2
      fl%fracr_cat(:,:,k) = real(k) ; new%fracr_cat(:,:,k) = real(10*k) + 0.5
      fl%qsw_cat(:,:,k) = real(3*k) ; new%qsw_cat(:,:,k) = real(7*k) - 0.25
    enddo
    if (use_forces) then
      call allocate_mech_forcing(fx%G, fo, ustar=.true., press=.true.)
      lfo = list_forces(fo)
      call fill_pattern_mech(fx, lfo)
    endif

    if (use_forces) then
      call forcing_accumulate(new, fo, fl, fx%G, wt)
    else
      call fluxes_accumulate(new, fl, fx%G, wt)
    endif
    call check_real(error, wt, wt_expect, thr=1.0e-14, more="the weight of the new fluxes is its share of the time")
    call check_real(error, fl%dt_buoy_accum * fx%US%T_to_s, merge(600.0, 1800.0, scenario == 5), thr=1.0e-10, &
        more="the accumulated time is the sum of the times [s]")
    do n=1,size(lfl)
      do j=js,je ; do i=is,ie
        select case (accum_kind(lfl(n)%name))
          case (1)
            expect = (1.0 - wt_expect) * lold(n)%p(i,j) + wt_expect * lnew(n)%p(i,j)
            if (use_forces .and. (trim(lfl(n)%name) == 'ustar')) &
              expect = (1.0 - wt_expect) * lold(n)%p(i,j) + wt_expect * fo%ustar(i,j)
            if (use_forces .and. (trim(lfl(n)%name) == 'tau_mag')) &
              expect = (1.0 - wt_expect) * lold(n)%p(i,j) + wt_expect * fo%tau_mag(i,j)
            call check_real(error, lfl(n)%p(i,j), expect, thr=1.0e-13*(1.0 + abs(expect)), &
                            more=trim(lfl(n)%name)//" is the time average of the old and new fluxes")
          case (2)
            expect = lnew(n)%p(i,j)
            if (use_forces .and. (trim(lfl(n)%name) == 'p_surf')) expect = fo%p_surf(i,j)
            if (use_forces .and. (trim(lfl(n)%name) == 'p_surf_full')) expect = fo%p_surf_full(i,j)
            call check_real(error, lfl(n)%p(i,j), expect, thr=0.0, &
                            more=trim(lfl(n)%name)//" is copied from the new fluxes or the forces")
          case default
            if (trim(lfl(n)%name) == 'ustar_gustless') then
              expect = lnew(n)%p(i,j)
              if (fix_bug) expect = (1.0 - wt_expect) * lold(n)%p(i,j) + wt_expect * lnew(n)%p(i,j)
              call check_real(error, lfl(n)%p(i,j), expect, thr=1.0e-13*(1.0 + abs(expect)), &
                              more="ustar_gustless is copied with the bug and averaged when it is fixed")
            else
              call check_real(error, lfl(n)%p(i,j), lold(n)%p(i,j), thr=0.0, &
                              more=trim(lfl(n)%name)//" is not changed by the accumulation")
            endif
        end select
      enddo ; enddo
    enddo
    do k=1,2 ; do j=js,je ; do i=is,ie
      call check_real(error, fl%fracr_cat(i,j,k), (1.0 - wt_expect)*real(k) + wt_expect*(real(10*k) + 0.5), &
                      thr=1.0e-13*real(10*k), more="the fraction of ice in a category is time averaged")
      call check_real(error, fl%qsw_cat(i,j,k), (1.0 - wt_expect)*real(3*k) + wt_expect*(real(7*k) - 0.25), &
                      thr=1.0e-13*real(10*k), more="the shortwave radiation through a category is time averaged")
    enddo ; enddo ; enddo
    if (scenario == 5) then
      do n=1,size(lfl)
        if (accum_kind(lfl(n)%name) == 1) call check_real(error, lfl(n)%p(is,js), lnew(n)%p(is,js), thr=0.0, &
            more=trim(lfl(n)%name)//" is the new flux when there is no old time")
      enddo
    endif
    call deallocate_forcing_type(old) ; call free_leaks(old) ; call deallocate_forcing_type(new) ; call free_leaks(new)
    call deallocate_forcing_type(fl) ; call free_leaks(fl)
    if (use_forces) call deallocate_mech_forcing(fo)
  enddo
  call test_fixture_end(fx)
end subroutine test_accumulate

!> Fill the fields of a list of mechanical forcing fields with a pattern
subroutine fill_pattern_mech(fx, list)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(field_ref), intent(inout) :: list(:) !< The fields to fill
  integer :: n, i, j

  do n=1,size(list)
    do j=lbound(list(n)%p,2),ubound(list(n)%p,2) ; do i=lbound(list(n)%p,1),ubound(list(n)%p,1)
      list(n)%p(i,j) = real(n+3) * (2.0 - 0.1*real(i-fx%G%isc) + 0.05*real(j-fx%G%jsc))
    enddo ; enddo
  enddo
end subroutine fill_pattern_mech

!> copy_common_forcing_fields copies the computational domain of ustar, omega_w2x and tau_mag, and the two pressures
!! unless skip_pres is true, from the forces to the fluxes, and makes the pointer to the pressure of the fluxes that
!! is used for the sea surface height point to the same pressure as that of the forces.  copy_back_forcing_fields
!! copies the computational domain of ustar, omega_w2x and tau_mag, and nothing else, from the fluxes to the forces.
!! Fields that are only in one of the types are ignored.
subroutine test_copy(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(forcing), target :: fl ! The fluxes
  type(mech_forcing), target :: fo ! The mechanical forcing
  integer :: i, j, is, ie, js, je, isd, ied, jsd, jed, which
  real :: v ! The value that is expected [various]
  logical :: in_comp

  call test_fixture_init(fx, "forcing_copy")
  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed
  call allocate_forcing_type(fx%G, fl, ustar=.true., tau_mag=.true., press=.true.)
  allocate(fl%omega_w2x(isd:ied,jsd:jed), fl%p_surf_full(isd:ied,jsd:jed), source=-99.0)
  call allocate_mech_forcing(fx%G, fo, ustar=.true., press=.true.)
  allocate(fo%omega_w2x(isd:ied,jsd:jed), source=-99.0)
  do which=1,3
    ! Case 1 has the surface height pressure pointing to p_surf, case 2 to p_surf_full, and case 3 skips the pressure.
    fl%ustar = -99.0 ; fl%omega_w2x = -99.0 ; fl%tau_mag = -99.0 ; fl%p_surf = -99.0 ; fl%p_surf_full = -99.0
    nullify(fl%p_surf_SSH)
    do j=jsd,jed ; do i=isd,ied
      fo%ustar(i,j) = 1.0 + 0.1*real(i) + 0.01*real(j) ; fo%omega_w2x(i,j) = 2.0 + 0.1*real(i) + 0.01*real(j)
      fo%tau_mag(i,j) = 3.0 + 0.1*real(i) + 0.01*real(j) ; fo%p_surf(i,j) = 4.0 + 0.1*real(i) + 0.01*real(j)
      fo%p_surf_full(i,j) = 5.0 + 0.1*real(i) + 0.01*real(j)
    enddo ; enddo
    if (which == 2) then ; fo%p_surf_SSH => fo%p_surf_full ; else ; fo%p_surf_SSH => fo%p_surf ; endif
    call copy_common_forcing_fields(fo, fl, fx%G, skip_pres=(which == 3))
    do j=jsd,jed ; do i=isd,ied
      in_comp = (i >= is) .and. (i <= ie) .and. (j >= js) .and. (j <= je)
      v = -99.0 ; if (in_comp) v = fo%ustar(i,j)
      call check_real(error, fl%ustar(i,j), v, thr=0.0, more="ustar is copied in the computational domain only")
      v = -99.0 ; if (in_comp) v = fo%omega_w2x(i,j)
      call check_real(error, fl%omega_w2x(i,j), v, thr=0.0, more="omega_w2x is copied in the computational domain only")
      v = -99.0 ; if (in_comp) v = fo%tau_mag(i,j)
      call check_real(error, fl%tau_mag(i,j), v, thr=0.0, more="tau_mag is copied in the computational domain only")
      v = -99.0 ; if (in_comp .and. (which /= 3)) v = fo%p_surf(i,j)
      call check_real(error, fl%p_surf(i,j), v, thr=0.0, more="p_surf is copied unless skip_pres is true")
      v = -99.0 ; if (in_comp .and. (which /= 3)) v = fo%p_surf_full(i,j)
      call check_real(error, fl%p_surf_full(i,j), v, thr=0.0, more="p_surf_full is copied unless skip_pres is true")
    enddo ; enddo
    select case (which)
      case (1)
      call check(error, associated(fl%p_surf_SSH, fl%p_surf), more="p_surf_SSH of the fluxes points to p_surf")
      case (2) ; call check(error, associated(fl%p_surf_SSH, fl%p_surf_full), &
                            more="p_surf_SSH of the fluxes points to p_surf_full")
      case (3) ; call check(error, .not.associated(fl%p_surf_SSH), more="p_surf_SSH is not set if skip_pres is true")
    end select
  enddo

  ! Copying back copies the same three fields.
  fl%ustar = 0.5 ; fl%omega_w2x = 1.5 ; fl%tau_mag = 2.5 ; fl%p_surf = 3.5 ; fl%p_surf_full = 4.5
  fo%ustar = -99.0 ; fo%omega_w2x = -99.0 ; fo%tau_mag = -99.0 ; fo%p_surf = -99.0 ; fo%p_surf_full = -99.0
  call copy_back_forcing_fields(fl, fo, fx%G)
  call check_real(error, fo%ustar(is,js), 0.5, thr=0.0, more="ustar is copied back")
  call check_real(error, fo%omega_w2x(ie,je), 1.5, thr=0.0, more="omega_w2x is copied back")
  call check_real(error, fo%tau_mag(is,je), 2.5, thr=0.0, more="tau_mag is copied back")
  call check_real(error, fo%ustar(is-1,js), -99.0, thr=0.0, more="the halo of ustar is not copied back")
  call check_real(error, fo%ustar(ie,je+1), -99.0, thr=0.0, more="the halo of ustar is not copied back at the top")
  call check_real(error, fo%p_surf(is,js) + fo%p_surf_full(is,js), -198.0, thr=0.0, &
      more="the pressures are not copied back")
  ! Fields that are missing from one of the types are skipped.
  deallocate(fo%omega_w2x) ; nullify(fo%omega_w2x) ; deallocate(fl%tau_mag) ; nullify(fl%tau_mag)
  fo%ustar = -99.0
  call copy_back_forcing_fields(fl, fo, fx%G)
  call check_real(error, fo%ustar(is,js), 0.5, thr=0.0, more="ustar is copied back when other fields are missing")
  fo%ustar = 0.75
  call copy_common_forcing_fields(fo, fl, fx%G)
  call check_real(error, fl%ustar(is,js), 0.75, thr=0.0, &
      more="ustar is copied to the fluxes when other fields are missing")

  call deallocate_forcing_type(fl) ; call free_leaks(fl) ; call deallocate_mech_forcing(fo)
  call test_fixture_end(fx)
end subroutine test_copy

!> The gustless friction velocity and stress magnitude are derived from the mechanical stress on the cell faces.
!! The squared stress of a cell is the mean of the squares of the stresses on the two faces, weighted by the face
!! masks, and the magnitude of the stress is the square root of the sum of those of the two components.  The
!! friction velocity is sqrt(|tau| / Rho0), with both expressions for it (with and without the bug).  The faces on
!! the south and north walls of the grid are closed, so the cells next to them use the one open face.
subroutine test_derived(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(forcing) :: fl ! The fluxes
  type(mech_forcing) :: fo ! The mechanical forcing
  real :: tx2, ty2, mag, m1, m2 ! The squared stresses and the magnitude of the stress [Pa2] and [Pa], and masks
                                ! [nondim]
  integer :: i, j, is, ie, js, je, I1, J1, isB, jsB, bug
  real :: pa_conv ! The conversion from Pa to the units of stress [R L Z T-2 Pa-1 ~> 1]

  call test_fixture_init(fx, "forcing_derived")
  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
  pa_conv = fx%US%Pa_to_RLZ_T2
  call check_real(error, fx%G%mask2dCv(is,js-1) + fx%G%mask2dCv(is,je), 0.0, thr=0.0, &
                  more="the v-faces on the south and north walls are closed")
  call check_real(error, fx%G%mask2dCu(is-1,js) * fx%G%mask2dCu(ie,js), 1.0, thr=0.0, more="the u-faces are open")
  call allocate_forcing_type(fx%G, fl, ustar=.true., tau_mag=.true.)
  call allocate_mech_forcing(fx%G, fo, stress=.true.)
  do j=fx%G%jsd,fx%G%jed ; do I1=fx%G%IsdB,fx%G%IedB
    fo%taux(I1,j) = pa_conv * (0.04 + 0.01*real(I1) + 0.002*real(j))
  enddo ; enddo
  do J1=fx%G%JsdB,fx%G%JedB ; do i=fx%G%isd,fx%G%ied
    fo%tauy(i,J1) = pa_conv * (-0.03 + 0.005*real(J1) + 0.004*real(i))
  enddo ; enddo
  do bug=0,1
    fl%gustless_accum_bug = (bug == 1)
    fl%ustar_gustless(:,:) = -1.0 ; fl%tau_mag_gustless(:,:) = -1.0
    call set_derived_forcing_fields(fo, fl, fx%G, fx%US, fx%GV%Rho0)
    do j=js,je ; do i=is,ie
      m1 = fx%G%mask2dCu(i-1,j) ; m2 = fx%G%mask2dCu(i,j)
      tx2 = (m1 * (0.04 + 0.01*real(i-1) + 0.002*real(j))**2 + m2 * (0.04 + 0.01*real(i) + 0.002*real(j))**2) / (m1 &
          + m2)
      m1 = fx%G%mask2dCv(i,j-1) ; m2 = fx%G%mask2dCv(i,j)
      ty2 = (m1 * (-0.03 + 0.005*real(j-1) + 0.004*real(i))**2 + m2 * (-0.03 + 0.005*real(j) + 0.004*real(i))**2) / &
            (m1 + m2)
      mag = sqrt(tx2 + ty2)
      call chk(error, fl%tau_mag_gustless(i,j) * fx%US%RLZ_T2_to_Pa * fx%US%Z_to_L, mag, &
               "the gustless stress magnitude is that of the mean squared stress of the faces [Pa]")
      call chk(error, fl%ustar_gustless(i,j) * fx%US%Z_to_m * fx%US%s_to_T, sqrt(mag / rho0_mks(fx)), &
               "the gustless friction velocity is sqrt(|tau| / Rho0) [m s-1]")
    enddo ; enddo
    call check_real(error, fl%ustar_gustless(is-1,js), -1.0, thr=0.0, more="the halo of ustar_gustless is not set")
  enddo
  ! With no stress there is no friction velocity.
  fo%taux(:,:) = 0.0 ; fo%tauy(:,:) = 0.0
  call set_derived_forcing_fields(fo, fl, fx%G, fx%US, fx%GV%Rho0)
  call check_real(error, maxval(abs(fl%ustar_gustless(is:ie,js:je))), 0.0, thr=0.0, &
                  more="there is no friction velocity without a stress")

  ! Nothing is derived without the gustless fields or without the stress.
  fl%ustar_gustless(:,:) = -1.0
  deallocate(fl%ustar_gustless, fl%tau_mag_gustless) ; nullify(fl%ustar_gustless, fl%tau_mag_gustless)
  call set_derived_forcing_fields(fo, fl, fx%G, fx%US, fx%GV%Rho0)
  call check(error, .not.associated(fl%ustar_gustless), more="nothing is allocated by set_derived_forcing_fields")
  call deallocate_forcing_type(fl) ; call deallocate_mech_forcing(fo)
  call test_fixture_end(fx)
end subroutine test_derived

!> The net mass source is the sum of the liquid and frozen precipitation, the virtual precipitation, the four
!! kinds of runoff, the evaporation and the sea ice melt, which is the net mass flux into the ocean, over the
!! computational domain, and fluxes that are not allocated are not included.  set_net_mass_forcing stores it in the
!! mechanical forcing if there is room for it.  It agrees with the net mass that extractFluxes1d extracts.
subroutine test_net_mass(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(forcing) :: fl ! The fluxes
  type(mech_forcing) :: fo ! The mechanical forcing
  real, allocatable :: nms(:,:) ! The net mass source [R Z T-1 ~> kg m-2 s-1]
  real :: expect ! The expected net mass source [kg m-2 s-1]
  integer :: i, j, c, is, ie, js, je, isd, ied, jsd, jed

  call test_fixture_init(fx, "forcing_net_mass")
  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed
  call allocate_forcing_type(fx%G, fl, water=.true.)
  call load_fluxes(fx, fl)
  allocate(nms(isd:ied,jsd:jed), source=7.0)
  call get_net_mass_forcing(fl, fx%G, fx%US, nms)
  do j=js,je ; do i=is,ie
    expect = 0.0
    do c=iEVAP,iSIM ; expect = expect + fm(c, i-is, j-js) ; enddo
    call chk(error, nms(i,j) * fx%US%RZ_T_to_kg_m2s, expect, &
        "the net mass source is the sum of the water fluxes [kg m-2 s-1]")
  enddo ; enddo
  call check_real(error, nms(is-1,js) + nms(ie+1,je+1), 0.0, thr=0.0, &
      more="the net mass source is zero outside the domain")
  call check(error, any(nms(is:ie,js:je) /= 0.0), more="the net mass source is not zero")

  ! Fluxes that are not allocated are left out.
  deallocate(fl%evap, fl%frunoff_glc) ; nullify(fl%evap, fl%frunoff_glc)
  call get_net_mass_forcing(fl, fx%G, fx%US, nms)
  expect = 0.0
  do c=iLPREC,iLRUNG ; expect = expect + fm(c, 0, 0) ; enddo
  expect = expect + fm(iSIM, 0, 0)
  call chk(error, nms(is,js) * fx%US%RZ_T_to_kg_m2s, expect, &
      "fluxes that are not allocated are not in the net mass source")

  ! Storing the net mass source in the forces
  call allocate_mech_forcing(fx%G, fo, press=.true.)
  call set_net_mass_forcing(fl, fo, fx%G, fx%US)
  call check_real_array(error, pack(fo%net_mass_src(is:ie,js:je), .true.), pack(nms(is:ie,js:je), .true.), thr=0.0, &
                        more="the net mass source of the forces is the net mass source of the fluxes")
  call deallocate_mech_forcing(fo)
  call allocate_mech_forcing(fx%G, fo, ustar=.true.)
  call set_net_mass_forcing(fl, fo, fx%G, fx%US)
  call check(error, .not.associated(fo%net_mass_src), more="the net mass source is not stored without room for it")
  call deallocate_mech_forcing(fo)
  call deallocate_forcing_type(fl)
  call test_fixture_end(fx)
end subroutine test_net_mass

! ----------------------------------------------------------------------------------------------------------------
!  Rotation and homogenization
! ----------------------------------------------------------------------------------------------------------------

!> Fill each field of a list with values that are different at every point and for every field
subroutine fill_unique(list)
  type(field_ref), intent(inout) :: list(:) !< The fields to fill
  integer :: n, i, j

  do n=1,size(list)
    do j=lbound(list(n)%p,2),ubound(list(n)%p,2) ; do i=lbound(list(n)%p,1),ubound(list(n)%p,1)
      list(n)%p(i,j) = real(n) + 0.01*real(i) + 0.0001*real(j)
    enddo ; enddo
  enddo
end subroutine fill_unique

!> True if the array B is the array A rotated counterclockwise by the number of quarter turns, as described for
!! rotate_array (with indices starting at one): a quarter turn is a transpose followed by reversing the first index,
!! so that B(i,j) = A(j,n+1-i), a half turn is B(i,j) = A(m+1-i,n+1-j), and three quarter turns give B(i,j) =
!! A(m+1-j,i),
!! with A having m by n elements.  Every element of B is the element of A times the sign.
logical function rot_ok(A, B, turns, sgn)
  real,    intent(in) :: A(:,:) !< The array before rotation [various]
  real,    intent(in) :: B(:,:) !< The array after rotation [various]
  integer, intent(in) :: turns  !< The number of counterclockwise quarter turns
  real,    intent(in) :: sgn    !< A sign to multiply by, -1 or 1 [nondim]
  integer :: i, j, m, n

  m = size(A,1) ; n = size(A,2)
  rot_ok = .true.
  select case (modulo(turns, 4))
    case (0)
      if ((size(B,1) /= m) .or. (size(B,2) /= n)) then ; rot_ok = .false. ; return ; endif
      do j=1,n ; do i=1,m ; if (B(i,j) /= sgn*A(i,j)) rot_ok = .false. ; enddo ; enddo
    case (1)
      if ((size(B,1) /= n) .or. (size(B,2) /= m)) then ; rot_ok = .false. ; return ; endif
      do j=1,m ; do i=1,n ; if (B(i,j) /= sgn*A(j,n+1-i)) rot_ok = .false. ; enddo ; enddo
    case (2)
      if ((size(B,1) /= m) .or. (size(B,2) /= n)) then ; rot_ok = .false. ; return ; endif
      do j=1,n ; do i=1,m ; if (B(i,j) /= sgn*A(m+1-i,n+1-j)) rot_ok = .false. ; enddo ; enddo
    case (3)
      if ((size(B,1) /= n) .or. (size(B,2) /= m)) then ; rot_ok = .false. ; return ; endif
      do j=1,m ; do i=1,n ; if (B(i,j) /= sgn*A(m+1-j,i)) rot_ok = .false. ; enddo ; enddo
  end select
end function rot_ok

!> Set the indices of a grid to the indices of the grid of the fixture with its i and j axes exchanged, which is the
!! grid after a quarter turn
subroutine set_rotated_indices(fx, Gr)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(ocean_grid_type), intent(inout) :: Gr !< The grid with the indices of the rotated grid

  Gr%isd = fx%G%jsd ; Gr%ied = fx%G%jed ; Gr%jsd = fx%G%isd ; Gr%jed = fx%G%ied
  Gr%IsdB = fx%G%JsdB ; Gr%IedB = fx%G%JedB ; Gr%JsdB = fx%G%IsdB ; Gr%JedB = fx%G%IedB
end subroutine set_rotated_indices

!> Rotating the fluxes by 0, 1, 2 or 3 quarter turns moves every element of the fields to the position that
!! rotate_array describes (a counterclockwise rotation of the grid), and the fields that the module documents are
!! rotated and copied, along with the scalar fields.  Rotating by the remaining turns to complete a full turn gives
!! back the original fields exactly.  For the mechanical forcing the components of the stress are rotated as a
!! vector (a quarter turn exchanges them with a sign change), and the fields on the u and v faces that are not
!! vectors are exchanged without a sign change.  The pointer to the pressure of the sea surface height of the rotated
!! forcing points to the same pressure as that of the original.
subroutine test_rotate(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(forcing) :: fl, rot, back ! The fluxes, the rotated fluxes, and those rotated back
  type(mech_forcing), target :: fo, orot, oback ! The mechanical forcing, rotated and rotated back
  type(ocean_grid_type) :: Gr ! A grid with the indices rotated by a quarter turn
  type(field_ref), allocatable :: lfl(:), lrot(:), lback(:), lfo(:) ! The fields of the fluxes and forces
  integer :: turns, n, isd, ied, jsd, jed
  real :: sgn ! The sign of the rotation of a vector component [nondim]
  logical :: odd

  call test_fixture_init(fx, "forcing_rotate")
  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed
  call set_rotated_indices(fx, Gr)
  call allocate_forcing_type(fx%G, fl, water=.true., heat=.true., ustar=.true., tau_mag=.true., press=.true., &
                             salt=.true., iceberg=.true.)
  allocate(fl%sw_vis_dir(isd:ied,jsd:jed), fl%sw_vis_dif(isd:ied,jsd:jed), fl%sw_nir_dir(isd:ied,jsd:jed), &
           fl%sw_nir_dif(isd:ied,jsd:jed), fl%salt_flux_in(isd:ied,jsd:jed), fl%salt_flux_added(isd:ied,jsd:jed), &
           fl%p_surf_full(isd:ied,jsd:jed), fl%heat_added(isd:ied,jsd:jed), fl%buoy(isd:ied,jsd:jed), &
           fl%BBL_tidal_dis(isd:ied,jsd:jed), fl%ustar_tidal(isd:ied,jsd:jed), source=0.0)
  lfl = list_fluxes(fl)
  call fill_unique(lfl)
  fl%dt_buoy_accum = 42.0 ; fl%vPrecGlobalAdj = 1.5 ; fl%saltFluxGlobalAdj = 2.5 ; fl%netFWGlobalAdj = 3.5
  fl%vPrecGlobalScl = 0.25 ; fl%saltFluxGlobalScl = 0.5 ; fl%netFWGlobalScl = 0.75 ; fl%C_p = 4000.0
  fl%fluxes_used = .false. ; fl%accumulate_p_surf = .true. ; fl%num_msg = 1 ; fl%max_msg = 5

  call allocate_mech_forcing(fx%G, fo, stress=.true., ustar=.true., shelf=.true., press=.true., iceberg=.true.)
  lfo = list_forces(fo) ; call fill_unique(lfo)
  fo%p_surf_SSH => fo%p_surf
  fo%dt_force_accum = 17.0 ; fo%net_mass_src_set = .true. ; fo%accumulate_p_surf = .true.
  fo%accumulate_rigidity = .true. ; fo%initialized = .true.

  do turns=0,3
    odd = (modulo(turns, 2) == 1)
    if (odd) then
      call allocate_forcing_type(fl, Gr, rot, turns=turns)
      call allocate_mech_forcing(fo, Gr, orot)
    else
      call allocate_forcing_type(fl, fx%G, rot, turns=turns)
      call allocate_mech_forcing(fo, fx%G, orot)
    endif
    call rotate_forcing(fl, rot, turns)
    lrot = list_fluxes(rot)
    call check(error, size(lrot), size(lfl), more="the rotated fluxes have the same number of fields")
    do n=1,size(lfl)
      if (trim(lfl(n)%name) == 'mass_berg') cycle   ! This field is not rotated.
      call check(error, rot_ok(lfl(n)%p, lrot(n)%p, turns, 1.0), more=trim(lfl(n)%name)//" is rotated")
    enddo
    call check_real(error, rot%dt_buoy_accum + rot%vPrecGlobalAdj + rot%saltFluxGlobalAdj + rot%netFWGlobalAdj + &
                    rot%vPrecGlobalScl + rot%saltFluxGlobalScl + rot%netFWGlobalScl + rot%C_p, &
                    42.0 + 1.5 + 2.5 + 3.5 + 0.25 + 0.5 + 0.75 + 4000.0, thr=0.0, more="the scalars are copied")
    call check(error, (.not.rot%fluxes_used) .and. rot%accumulate_p_surf .and. (rot%num_msg == 1) .and. &
               (rot%max_msg == 5), more="the flags and message counts are copied")

    ! Rotating back by the remaining turns gives back the original
    call allocate_forcing_type(rot, fx%G, back, turns=4-turns)
    call rotate_forcing(rot, back, 4-turns)
    lback = list_fluxes(back)
    do n=1,size(lfl)
      if (trim(lfl(n)%name) == 'mass_berg') cycle
      call check(error, rot_ok(lfl(n)%p, lback(n)%p, 0, 1.0), more=trim(lfl(n)%name)//" is the same after a full turn")
    enddo

    ! The mechanical forcing
    call rotate_mech_forcing(fo, turns, orot)
    call check(error, rot_ok(fo%ustar, orot%ustar, turns, 1.0), more="ustar of the forces is rotated")
    call check(error, rot_ok(fo%tau_mag, orot%tau_mag, turns, 1.0), more="tau_mag of the forces is rotated")
    call check(error, rot_ok(fo%p_surf, orot%p_surf, turns, 1.0), more="p_surf of the forces is rotated")
    call check(error, rot_ok(fo%p_surf_full, orot%p_surf_full, turns, 1.0), more="p_surf_full of the forces is rotated")
    call check(error, rot_ok(fo%net_mass_src, orot%net_mass_src, turns, 1.0), more="net_mass_src is rotated")
    call check(error, rot_ok(fo%area_berg, orot%area_berg, turns, 1.0), more="area_berg is rotated")
    call check(error, rot_ok(fo%mass_berg, orot%mass_berg, turns, 1.0), more="mass_berg is rotated")
    ! The components of a vector are exchanged on a quarter turn, with a change of sign for the new u component
    ! after one turn, for both after two, and for the new v component after three.
    if (odd) then
      sgn = merge(-1.0, 1.0, turns == 1)
      call check(error, rot_ok(fo%tauy, orot%taux, turns, sgn), more="taux is the rotated tauy after a quarter turn")
      call check(error, rot_ok(fo%taux, orot%tauy, turns, -sgn), more="tauy is the rotated taux after a quarter turn")
      call check(error, rot_ok(fo%rigidity_ice_v, orot%rigidity_ice_u, turns, 1.0), &
                 more="the rigidity on the u-faces is that of the v-faces after a quarter turn")
      call check(error, rot_ok(fo%rigidity_ice_u, orot%rigidity_ice_v, turns, 1.0), &
                 more="the rigidity on the v-faces is that of the u-faces after a quarter turn")
      call check(error, rot_ok(fo%frac_shelf_v, orot%frac_shelf_u, turns, 1.0), &
                 more="the shelf fraction on the u-faces is that of the v-faces after a quarter turn")
      call check(error, rot_ok(fo%frac_shelf_u, orot%frac_shelf_v, turns, 1.0), &
                 more="the shelf fraction on the v-faces is that of the u-faces after a quarter turn")
    else
      sgn = merge(-1.0, 1.0, turns == 2)
      call check(error, rot_ok(fo%taux, orot%taux, turns, sgn), more="taux is rotated")
      call check(error, rot_ok(fo%tauy, orot%tauy, turns, sgn), more="tauy is rotated")
      call check(error, rot_ok(fo%rigidity_ice_u, orot%rigidity_ice_u, turns, 1.0), more="the u rigidity is rotated")
      call check(error, rot_ok(fo%frac_shelf_v, orot%frac_shelf_v, turns, 1.0), more="the v shelf fraction is rotated")
    endif
    call check(error, associated(orot%p_surf_SSH, orot%p_surf), &
        more="the pointer to the pressure for the sea surface "//&
               "height is to the same pressure as before")
    call check(error, (orot%dt_force_accum == 17.0) .and. orot%net_mass_src_set .and. orot%accumulate_p_surf .and. &
               orot%accumulate_rigidity .and. orot%initialized, more="the scalars and flags of the forces are copied")
    call allocate_mech_forcing(orot, fx%G, oback)
    call rotate_mech_forcing(orot, 4-turns, oback)
    call check(error, rot_ok(fo%taux, oback%taux, 0, 1.0) .and. rot_ok(fo%tauy, oback%tauy, 0, 1.0), &
               more="the stress is the same after a full turn")
    call check(error, rot_ok(fo%rigidity_ice_u, oback%rigidity_ice_u, 0, 1.0), &
        more="the rigidity is the same after a full turn")
    call check(error, rot_ok(fo%p_surf_full, oback%p_surf_full, 0, 1.0), &
        more="the pressure is the same after a full turn")
    call deallocate_forcing_type(rot)
    call free_leaks(rot)
    call deallocate_forcing_type(back)
    call free_leaks(back)
    call deallocate_mech_forcing(orot) ; call deallocate_mech_forcing(oback)
  enddo
  call deallocate_forcing_type(fl) ; call free_leaks(fl) ; call deallocate_mech_forcing(fo)
  call test_fixture_end(fx)
end subroutine test_rotate

!> The mean of the interior points of a field, which is the area mean of the field on a grid with equal cells
real function interior_mean(fx, p)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  real, intent(in) :: p(:,:) !< The field, with the indices starting at one in the data domain [various]

  interior_mean = sum(p(fx%G%isc-fx%G%isd+1:fx%G%iec-fx%G%isd+1, fx%G%jsc-fx%G%jsd+1:fx%G%jec-fx%G%jsd+1)) / &
                  real((fx%G%iec - fx%G%isc + 1) * (fx%G%jec - fx%G%jsc + 1))
end function interior_mean

!> Homogenizing the fluxes sets every wet point to the area mean of the field, so that the integral over the domain
!! is unchanged, and leaves the halos as they were.  The cells of the grid have equal areas and are all wet, so the
!! mean is the mean of the interior values.  Fields that are not homogenized (mass_berg) are not changed.
subroutine test_homogenize(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(forcing) :: fl ! The fluxes
  type(field_ref), allocatable :: lfl(:) ! The fields of the fluxes
  real, allocatable :: orig(:,:,:) ! The original fields [various]
  real :: avg ! The mean of a field [various]
  integer :: n, i, j, is, ie, js, je, isd, ied, jsd, jed
  logical :: halo_same

  call test_fixture_init(fx, "forcing_homogenize")
  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed
  call check_real(error, maxval(fx%G%areaT(is:ie,js:je)), minval(fx%G%areaT(is:ie,js:je)), thr=0.0, &
                  more="the cells have equal areas")
  call check(error, all(fx%G%mask2dT(is:ie,js:je) == 1.0), more="all of the cells are wet")
  ! The shelf surface accumulation is always requested, because homogenize_forcing (src/core/MOM_forcing_type.F90,
  ! line 4390) homogenizes shelf_sfc_mass_flux whenever the shelf fluxes are present, but allocate_forcing_type
  ! (line 3666) allocates that array only with shelf_sfc_accumulation, so that the call fails without it.
  call allocate_forcing_type(fx%G, fl, water=.true., heat=.true., ustar=.true., tau_mag=.true., press=.true., &
                             salt=.true., shelf=.true., shelf_sfc_accumulation=.true., iceberg=.true.)
  allocate(fl%sw_vis_dir(isd:ied,jsd:jed), fl%sw_vis_dif(isd:ied,jsd:jed), fl%sw_nir_dir(isd:ied,jsd:jed), &
           fl%sw_nir_dif(isd:ied,jsd:jed), fl%salt_flux_in(isd:ied,jsd:jed), fl%salt_flux_added(isd:ied,jsd:jed), &
           fl%p_surf_full(isd:ied,jsd:jed), fl%heat_added(isd:ied,jsd:jed), fl%buoy(isd:ied,jsd:jed), &
           fl%BBL_tidal_dis(isd:ied,jsd:jed), fl%ustar_tidal(isd:ied,jsd:jed), source=0.0)
  lfl = list_fluxes(fl)
  call fill_unique(lfl)
  allocate(orig(isd:ied,jsd:jed,size(lfl)))
  do n=1,size(lfl) ; orig(:,:,n) = lfl(n)%p(:,:) ; enddo
  call homogenize_forcing(fl, fx%G, fx%GV, fx%US)
  do n=1,size(lfl)
    avg = interior_mean(fx, orig(:,:,n))
    halo_same = .true.
    do j=jsd,jed ; do i=isd,ied
      if ((i < is) .or. (i > ie) .or. (j < js) .or. (j > je)) then
        if (lfl(n)%p(i,j) /= orig(i,j,n)) halo_same = .false.
      elseif (trim(lfl(n)%name) /= 'mass_berg') then
        call check_real(error, lfl(n)%p(i,j), avg, thr=1.0e-12*abs(avg), &
                        more=trim(lfl(n)%name)//" is the area mean in every cell")
      else
        call check_real(error, lfl(n)%p(i,j), orig(i,j,n), thr=0.0, more="mass_berg is not changed")
      endif
    enddo ; enddo
    call check(error, halo_same, more=trim(lfl(n)%name)//" is not changed in the halo")
    if (trim(lfl(n)%name) /= 'mass_berg') &
      call check_real(error, sum(lfl(n)%p(is:ie,js:je)), sum(orig(is:ie,js:je,n)), thr=1.0e-12*abs(sum(orig(is:ie, &
          js:je,n))), &
                      more=trim(lfl(n)%name)//" has the same integral after homogenization")
  enddo
  call deallocate_forcing_type(fl) ; call free_leaks(fl)
  call test_fixture_end(fx)
end subroutine test_homogenize

!> The mean of a field on the u-faces, in which each cell has the mean of its two faces that are open.  For the
!! data of the test, which is periodic in the zonal direction, this is the mean of the values on the faces to the east
!! of the cells.
real function mean_u(fx, p)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  real, intent(in) :: p(:,:) !< The field on the u-faces, with indices from one [various]
  integer :: i, j, o, q

  mean_u = 0.0
  o = 1 - fx%G%IsdB ; q = 1 - fx%G%jsd
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    mean_u = mean_u + (fx%G%mask2dCu(i-1,j)*p(i-1+o,j+q) + fx%G%mask2dCu(i,j)*p(i+o,j+q)) / &
                      max(1.0e-20, fx%G%mask2dCu(i-1,j) + fx%G%mask2dCu(i,j))
  enddo ; enddo
  mean_u = mean_u / real((fx%G%iec - fx%G%isc + 1) * (fx%G%jec - fx%G%jsc + 1))
end function mean_u

!> The mean of a field on the v-faces, in which each cell has the mean of its two faces that are open
real function mean_v(fx, p)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  real, intent(in) :: p(:,:) !< The field on the v-faces, with indices from one [various]
  integer :: i, j, o, q

  mean_v = 0.0
  o = 1 - fx%G%isd ; q = 1 - fx%G%JsdB
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    mean_v = mean_v + (fx%G%mask2dCv(i,j-1)*p(i+o,j-1+q) + fx%G%mask2dCv(i,j)*p(i+o,j+q)) / &
                      max(1.0e-20, fx%G%mask2dCv(i,j-1) + fx%G%mask2dCv(i,j))
  enddo ; enddo
  mean_v = mean_v / real((fx%G%iec - fx%G%isc + 1) * (fx%G%jec - fx%G%jsc + 1))
end function mean_v

!> Homogenizing the mechanical forcing sets the stress on the open faces and the fields at the cell centers to their
!! area means, and with UpdateUstar the friction velocity and stress magnitude are found from the mean stress,
!! sqrt(|tau| / Rho0) and |tau|, rather than as the mean of their own fields.
subroutine test_homogenize_mech(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(mech_forcing) :: fo ! The mechanical forcing
  real, allocatable :: orig(:,:,:), ou(:,:,:), ov(:,:,:) ! The original fields at the cell centers, u- and v-faces
  real :: tx, ty, tau ! The mean stress components and magnitude [Pa]
  real :: mu(1), mv(1) ! The means of the stress on the u- and v-faces [R L Z T-2 ~> Pa]
  integer :: n, i, j, is, ie, js, je, isd, ied, jsd, jed, IsdB, IedB, JsdB, JedB, update, nc
  type(field_ref), allocatable :: lc(:)

  call test_fixture_init(fx, "forcing_homogenize_mech")
  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed
  IsdB = fx%G%IsdB ; IedB = fx%G%IedB ; JsdB = fx%G%JsdB ; JedB = fx%G%JedB
  call check_real(error, fx%G%mask2dCv(is,js-1) + fx%G%mask2dCv(is,je), 0.0, thr=0.0, &
      more="the v-faces on the walls are closed")
  do update=0,1
    call allocate_mech_forcing(fx%G, fo, stress=.true., ustar=.true., press=.true., iceberg=.true.)
    ! The fields at cell centers, with a stress that is the same on the faces at the two sides of the periodic domain.
    lc = [ field_ref('ustar', fo%ustar), field_ref('tau_mag', fo%tau_mag), field_ref('p_surf', fo%p_surf), &
           field_ref('p_surf_full', fo%p_surf_full), field_ref('net_mass_src', fo%net_mass_src), &
           field_ref('area_berg', fo%area_berg), field_ref('mass_berg', fo%mass_berg) ]
    nc = size(lc)
    call fill_unique(lc)
    allocate(orig(isd:ied,jsd:jed,nc))
    do n=1,nc ; orig(:,:,n) = lc(n)%p(:,:) ; enddo
    do j=jsd,jed ; do i=IsdB,IedB
      fo%taux(i,j) = fx%US%Pa_to_RLZ_T2 * (0.05 + 0.011*real(modulo(i-is, ie-is+1)) + 0.0013*real(j))
    enddo ; enddo
    do j=JsdB,JedB ; do i=isd,ied
      fo%tauy(i,j) = fx%US%Pa_to_RLZ_T2 * (-0.03 + 0.007*real(i) + 0.0021*real(j))
    enddo ; enddo
    allocate(ou(IsdB:IedB,jsd:jed,1), ov(isd:ied,JsdB:JedB,1))
    ou(:,:,1) = fo%taux ; ov(:,:,1) = fo%tauy
    mu(1) = mean_u(fx, ou(:,:,1)) ; mv(1) = mean_v(fx, ov(:,:,1))
    ! The mean of the stress on the faces of the periodic domain is also the mean of the four faces and three rows.
    call check_real(error, mu(1), sum(ou(is:ie,js:je,1)) / real((ie-is+1)*(je-js+1)), thr=1.0e-12*abs(mu(1)), &
                    more="the mean of the stress on the faces is that of the faces of the periodic domain")
    call check_real(error, mv(1), 0.5*(sum(ov(is:ie,js,1)) + sum(ov(is:ie,js+1,1))) / real(ie-is+1), &
                    thr=1.0e-12*abs(mv(1)), more="the mean of the v-stress is that of the two open faces")

    call homogenize_mech_forcing(fo, fx%G, fx%US, fx%GV%Rho0, UpdateUstar=(update == 1))
    do j=js,je ; do i=fx%G%IscB,fx%G%IecB
      if (fx%G%mask2dCu(i,j) > 0.0) then
        call chk(error, fo%taux(i,j), mu(1), "taux of an open face is the area mean")
      endif
    enddo ; enddo
    do j=fx%G%JscB,fx%G%JecB ; do i=is,ie
      if (fx%G%mask2dCv(i,j) > 0.0) then
        call chk(error, fo%tauy(i,j), mv(1), "tauy of an open face is the area mean")
      else
        call check_real(error, fo%tauy(i,j), ov(i,j,1), thr=0.0, more="tauy of a closed face is not changed")
      endif
    enddo ; enddo
    call check_real(error, fo%taux(IsdB,js), ou(IsdB,js,1), thr=0.0, more="taux in the halo is not changed")
    tx = mu(1) * fx%US%RLZ_T2_to_Pa ; ty = mv(1) * fx%US%RLZ_T2_to_Pa
    tau = sqrt(tx**2 + ty**2)
    do n=1,nc
      do j=js,je ; do i=is,ie
        if ((update == 1) .and. (n == 1)) then
          call chk(error, fo%ustar(i,j) * fx%US%Z_to_m * fx%US%s_to_T, sqrt(tau / rho0_mks(fx)), &
                   "ustar is found from the mean stress [m s-1]")
        elseif ((update == 1) .and. (n == 2)) then
          call chk(error, fo%tau_mag(i,j) * fx%US%RLZ_T2_to_Pa * fx%US%Z_to_L, tau, "tau_mag is the mean stress [Pa]")
        else
          call chk(error, lc(n)%p(i,j), interior_mean(fx, orig(:,:,n)), trim(lc(n)%name)//" is the area mean")
        endif
      enddo ; enddo
      call check_real(error, lc(n)%p(is-1,js), orig(is-1,js,n), thr=0.0, &
          more=trim(lc(n)%name)//" in the halo is unchanged")
    enddo
    deallocate(orig, ou, ov)
    call deallocate_mech_forcing(fo)
  enddo
  call test_fixture_end(fx)
end subroutine test_homogenize_mech

!> Check sums are written for all of the fields that are allocated, with any halo, without changing the fields, and
!! the debugging print of the values at a point is written for fields that are allocated and those that are not.
subroutine test_chksum(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(forcing) :: fl ! The fluxes
  type(mech_forcing) :: fo ! The mechanical forcing
  type(field_ref), allocatable :: lfl(:), lfo(:) ! The fields
  real, allocatable :: orig(:)  ! The original values of all of the fields [various]
  integer :: hs, isd, ied, jsd, jed

  call test_fixture_init(fx, "forcing_chksum")
  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed
  call allocate_forcing_type(fx%G, fl, water=.true., heat=.true., ustar=.true., tau_mag=.true., press=.true., &
                             salt=.true., cfc=.true., shelf=.true., iceberg=.true.)
  allocate(fl%sw_vis_dir(isd:ied,jsd:jed), fl%sw_vis_dif(isd:ied,jsd:jed), fl%sw_nir_dir(isd:ied,jsd:jed), &
           fl%sw_nir_dif(isd:ied,jsd:jed), fl%buoy(isd:ied,jsd:jed), fl%BBL_tidal_dis(isd:ied,jsd:jed), &
           fl%ustar_tidal(isd:ied,jsd:jed), source=0.0)
  lfl = list_fluxes(fl) ; call fill_unique(lfl)
  call allocate_mech_forcing(fx%G, fo, stress=.true., ustar=.true., shelf=.true., press=.true.)
  lfo = list_forces(fo) ; call fill_unique(lfo)
  orig = pack_fields(lfl)
  do hs=0,2
    call MOM_forcing_chksum("test fluxes", fl, fx%G, fx%US, haloshift=hs)
  enddo
  call MOM_forcing_chksum("test default halo", fl, fx%G, fx%US)
  call check_real_array(error, pack_fields(lfl), orig, thr=0.0, more="the check sums do not change the fluxes")
  orig = pack_fields(lfo)
  do hs=0,2
    call MOM_mech_forcing_chksum("test forces", fo, fx%G, fx%US, haloshift=hs)
  enddo
  call MOM_mech_forcing_chksum("test default halo", fo, fx%G, fx%US)
  call check_real_array(error, pack_fields(lfo), orig, thr=0.0, more="the check sums do not change the forces")

  orig = pack_fields(lfl)
  call forcing_SinglePointPrint(fl, fx%G, fx%G%isc, fx%G%jsc, "the test of the single point print")
  call check_real_array(error, pack_fields(lfl), orig, thr=0.0, more="the debugging print does not change the fluxes")
  call deallocate_forcing_type(fl) ; call free_leaks(fl) ; call deallocate_mech_forcing(fo)
  call test_fixture_end(fx)
end subroutine test_chksum

!> Concatenate all of the values of the fields of a list into a vector
function pack_fields(list) result(v)
  type(field_ref), intent(in) :: list(:) !< The fields
  real, allocatable :: v(:) !< All of the values of the fields [various]
  integer :: n

  allocate(v(0))
  do n=1,size(list) ; v = [ v, pack(list(n)%p, .true.) ] ; enddo
end function pack_fields

!> Collect references to all of the two-dimensional fields of a forcing type that are associated
function list_fluxes(fl) result(list)
  type(forcing), intent(in) :: fl !< The fluxes
  type(field_ref), allocatable :: list(:) !< The associated two-dimensional fields

  allocate(list(0))
  call add_field(list, 'omega_w2x', fl%omega_w2x)
  call add_field(list, 'ustar', fl%ustar)
  call add_field(list, 'tau_mag', fl%tau_mag)
  call add_field(list, 'ustar_gustless', fl%ustar_gustless)
  call add_field(list, 'tau_mag_gustless', fl%tau_mag_gustless)
  call add_field(list, 'buoy', fl%buoy)
  call add_field(list, 'sw', fl%sw)
  call add_field(list, 'sw_vis_dir', fl%sw_vis_dir)
  call add_field(list, 'sw_vis_dif', fl%sw_vis_dif)
  call add_field(list, 'sw_nir_dir', fl%sw_nir_dir)
  call add_field(list, 'sw_nir_dif', fl%sw_nir_dif)
  call add_field(list, 'lw', fl%lw)
  call add_field(list, 'latent', fl%latent)
  call add_field(list, 'sens', fl%sens)
  call add_field(list, 'seaice_melt_heat', fl%seaice_melt_heat)
  call add_field(list, 'heat_added', fl%heat_added)
  call add_field(list, 'latent_evap_diag', fl%latent_evap_diag)
  call add_field(list, 'latent_fprec_diag', fl%latent_fprec_diag)
  call add_field(list, 'latent_frunoff_diag', fl%latent_frunoff_diag)
  call add_field(list, 'latent_frunoff_glc_diag', fl%latent_frunoff_glc_diag)
  call add_field(list, 'evap', fl%evap)
  call add_field(list, 'lprec', fl%lprec)
  call add_field(list, 'fprec', fl%fprec)
  call add_field(list, 'vprec', fl%vprec)
  call add_field(list, 'lrunoff', fl%lrunoff)
  call add_field(list, 'frunoff', fl%frunoff)
  call add_field(list, 'lrunoff_glc', fl%lrunoff_glc)
  call add_field(list, 'frunoff_glc', fl%frunoff_glc)
  call add_field(list, 'seaice_melt', fl%seaice_melt)
  call add_field(list, 'carbon_content_lrunoff', fl%carbon_content_lrunoff)
  call add_field(list, 'netMassIn', fl%netMassIn)
  call add_field(list, 'netMassOut', fl%netMassOut)
  call add_field(list, 'heat_content_cond', fl%heat_content_cond)
  call add_field(list, 'heat_content_evap', fl%heat_content_evap)
  call add_field(list, 'heat_content_lprec', fl%heat_content_lprec)
  call add_field(list, 'heat_content_fprec', fl%heat_content_fprec)
  call add_field(list, 'heat_content_vprec', fl%heat_content_vprec)
  call add_field(list, 'heat_content_lrunoff', fl%heat_content_lrunoff)
  call add_field(list, 'heat_content_frunoff', fl%heat_content_frunoff)
  call add_field(list, 'heat_content_lrunoff_glc', fl%heat_content_lrunoff_glc)
  call add_field(list, 'heat_content_frunoff_glc', fl%heat_content_frunoff_glc)
  call add_field(list, 'heat_content_massout', fl%heat_content_massout)
  call add_field(list, 'heat_content_massin', fl%heat_content_massin)
  call add_field(list, 'salt_flux', fl%salt_flux)
  call add_field(list, 'salt_flux_in', fl%salt_flux_in)
  call add_field(list, 'salt_flux_added', fl%salt_flux_added)
  call add_field(list, 'salt_left_behind', fl%salt_left_behind)
  call add_field(list, 'p_surf_full', fl%p_surf_full)
  call add_field(list, 'p_surf', fl%p_surf)
  call add_field(list, 'BBL_tidal_dis', fl%BBL_tidal_dis)
  call add_field(list, 'ustar_tidal', fl%ustar_tidal)
  call add_field(list, 'ustar_berg', fl%ustar_berg)
  call add_field(list, 'area_berg', fl%area_berg)
  call add_field(list, 'mass_berg', fl%mass_berg)
  call add_field(list, 'ustar_shelf', fl%ustar_shelf)
  call add_field(list, 'frac_shelf_h', fl%frac_shelf_h)
  call add_field(list, 'iceshelf_melt', fl%iceshelf_melt)
  call add_field(list, 'shelf_sfc_mass_flux', fl%shelf_sfc_mass_flux)
  call add_field(list, 'ice_fraction', fl%ice_fraction)
  call add_field(list, 'u10_sqr', fl%u10_sqr)
  call add_field(list, 'noy_dep', fl%noy_dep)
  call add_field(list, 'nhx_dep', fl%nhx_dep)
  call add_field(list, 'atm_co2', fl%atm_co2)
  call add_field(list, 'atm_alt_co2', fl%atm_alt_co2)
  call add_field(list, 'dust_flux', fl%dust_flux)
  call add_field(list, 'iron_flux', fl%iron_flux)
  call add_field(list, 'atm_fine_dust_flux', fl%atm_fine_dust_flux)
  call add_field(list, 'atm_coarse_dust_flux', fl%atm_coarse_dust_flux)
  call add_field(list, 'seaice_dust_flux', fl%seaice_dust_flux)
  call add_field(list, 'atm_bc_flux', fl%atm_bc_flux)
  call add_field(list, 'seaice_bc_flux', fl%seaice_bc_flux)
  call add_field(list, 'lamult', fl%lamult)
end function list_fluxes

!> Collect references to all of the two-dimensional fields of a mechanical forcing type that are associated
function list_forces(fo) result(list)
  type(mech_forcing), intent(in) :: fo !< The mechanical forcing
  type(field_ref), allocatable :: list(:) !< The associated two-dimensional fields

  allocate(list(0))
  call add_field(list, 'taux', fo%taux)
  call add_field(list, 'tauy', fo%tauy)
  call add_field(list, 'tau_mag', fo%tau_mag)
  call add_field(list, 'ustar', fo%ustar)
  call add_field(list, 'net_mass_src', fo%net_mass_src)
  call add_field(list, 'omega_w2x', fo%omega_w2x)
  call add_field(list, 'p_surf_full', fo%p_surf_full)
  call add_field(list, 'p_surf', fo%p_surf)
  call add_field(list, 'area_berg', fo%area_berg)
  call add_field(list, 'mass_berg', fo%mass_berg)
  call add_field(list, 'frac_shelf_u', fo%frac_shelf_u)
  call add_field(list, 'frac_shelf_v', fo%frac_shelf_v)
  call add_field(list, 'rigidity_ice_u', fo%rigidity_ice_u)
  call add_field(list, 'rigidity_ice_v', fo%rigidity_ice_v)
end function list_forces

end module MOM_forcing_type_tests
