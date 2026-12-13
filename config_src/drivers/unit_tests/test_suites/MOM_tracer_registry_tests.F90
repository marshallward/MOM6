! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the tracer registry: the registration of tracers with their many optional arguments, the lookup of
!! tracers by name, the checksums and inventories of tracers, and the registration and posting of the diagnostics
!! of the registered tracers.
!!
!! The checksum routines only report their results by writing to the standard error unit on the root PE, so the
!! tests connect that unit to a scratch file while the routine runs, read the lines that were written back, and
!! then connect the unit to the standard error again.  The reported statistics of a tracer are those in the units
!! that its conc_scale converts to, and the reported inventory of a tracer that is uniform is the product of the
!! concentration, the scale, the volume of the domain and the thickness, which is known in closed form.
!!
!! The diagnostics are requested by a driver that has a single test, because FMS stops a program that registers a
!! requested diagnostic twice.  That test registers the diagnostics of two tracers, one of which has the longer
!! names of the other form of the labels of diagnostics, checks that the ids are positive and that the arrays that
!! the diagnostics need are allocated, and posts the diagnostics.  The posted data cannot be read back, so it
!! checks that the posting does not change the tracers, that the previous values that are needed for tendencies
!! are updated, and that the variance of a tracer after remapping, which is built from the tracer and its square,
!! is consistent.
module MOM_tracer_registry_tests

use, intrinsic :: iso_fortran_env, only : error_unit
use MOM_diag_mediator, only : diag_grid_storage, enable_averaging, disable_averaging
use MOM_io, only : vardesc, var_desc
use MOM_restart, only : MOM_restart_CS, restart_init, restart_end, query_initialized, set_initialized
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, check_real_array, remove_file
use MOM_tracer_registry, only : tracer_registry_type, tracer_type, tracer_registry_init, register_tracer
use MOM_tracer_registry, only : tracer_registry_end, lock_tracer_registry, tracer_name_lookup
use MOM_tracer_registry, only : register_tracer_diagnostics, preALE_tracer_diagnostics, postALE_tracer_diagnostics
use MOM_tracer_registry, only : post_tracer_diagnostics_at_sync, post_tracer_transport_diagnostics
use MOM_tracer_registry, only : post_tracer_integral_diagnostics, MOM_tracer_chksum, MOM_tracer_chkinv
use MOM_variables, only : thermo_var_ptrs
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, collect_diag_tests

integer, parameter :: max_lines = 20 !< The most lines of output that are read back
integer, parameter :: line_len = 200 !< The length of the lines of output that are read back
character(len=256) :: stderr_name = '' !< The file that the standard error unit was connected to
                                       !! before the output was captured

contains

!> Collect the tests of the tracer registry
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("a registry is created, locked and deallocated", test_init), &
    new_unittest("a tracer registered by name has the default properties", test_register_defaults), &
    new_unittest("the optional arguments of register_tracer set the properties of the tracer", test_register_all), &
    new_unittest("a tracer can be registered with a description", test_register_desc), &
    new_unittest("a registered tracer is written to the restart file", test_register_restart), &
    new_unittest("tracers are found by name, whatever the case", test_name_lookup), &
    new_unittest("checksums of the tracers depend on the data and are reported in scaled units", test_chksum), &
    new_unittest("the inventories of tracers are the integrals of the concentration", test_chkinv), &
    new_unittest("diagnostics that are not requested are not registered", test_diags_not_requested) ]
end subroutine collect_tests

!> Collect the test of the diagnostics, which has to be run by a driver that requests the diagnostics
subroutine collect_diag_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("diagnostics are registered and posted and do not change the tracers", test_diagnostics) ]
end subroutine collect_diag_tests

! ----------------------------------------------------------------------------------------------------------------
!  Helpers
! ----------------------------------------------------------------------------------------------------------------

!> Send the output of the standard error unit to a file
subroutine capture_start(filename)
  character(len=*), intent(in) :: filename !< The name of the file that receives the output
  logical :: named ! True if the unit has a name that it can be reopened by

  stderr_name = ''
  inquire(unit=error_unit, named=named)
  if (named) inquire(unit=error_unit, name=stderr_name)
  close(error_unit)
  call remove_file(filename)
  open(unit=error_unit, file=filename, status='replace', action='write')
end subroutine capture_start

!> Reconnect the standard error unit and read back the lines that were written to the file
subroutine capture_end(filename, lines, n_lines)
  character(len=*),         intent(in)  :: filename !< The name of the file that received the output
  character(len=line_len),  intent(out) :: lines(max_lines) !< The lines of output
  integer,                  intent(out) :: n_lines !< The number of lines of output
  integer :: unit, ios

  close(error_unit)
  ! The unit is reconnected to the file that it was connected to, and it appends to it so that output that was
  ! redirected to a log is not overwritten.
  if (len_trim(stderr_name) == 0) stderr_name = '/dev/stderr'
  open(unit=error_unit, file=trim(stderr_name), status='old', action='write', position='append')
  lines(:) = '' ; n_lines = 0
  open(newunit=unit, file=filename, status='old', action='read')
  do
    read(unit, '(a)', iostat=ios) lines(min(n_lines+1, max_lines))
    if (ios /= 0) exit
    n_lines = n_lines + 1
  enddo
  close(unit, status='delete')
end subroutine capture_end

!> Return the first number that follows a label on a line of output, or a very large number if there is none
real function number_after(line, label)
  character(len=*), intent(in) :: line  !< A line of output
  character(len=*), intent(in) :: label !< The text that precedes the number
  integer :: p, ios

  number_after = huge(1.0)
  p = index(line, label)
  if (p == 0) return
  read(line(p+len(label):), *, iostat=ios) number_after
  if (ios /= 0) number_after = huge(1.0)
end function number_after

!> Allocate a tracer array that is uniform
subroutine alloc_tracer(fx, tr, value)
  type(test_fixture_type),         intent(in)  :: fx !< The model setup
  real, allocatable, target,       intent(out) :: tr(:,:,:) !< The tracer [conc]
  real,                            intent(in)  :: value !< The concentration [conc]

  allocate(tr(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=value)
end subroutine alloc_tracer

! ----------------------------------------------------------------------------------------------------------------
!  Registration
! ----------------------------------------------------------------------------------------------------------------

!> A registry that is initialized has no tracers and is not locked, initializing it again leaves it as it is, it can
!! be locked, and ending it deallocates it.
subroutine test_init(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(tracer_registry_type), pointer :: Reg => NULL() ! The tracer registry
  real, allocatable, target :: tr(:,:,:) ! A tracer [conc]

  call test_fixture_init(fx, "registry_init")
  call alloc_tracer(fx, tr, 1.0)
  call check(error, associated(Reg), .false., more="the registry starts unassociated")
  call tracer_registry_init(fx%PF, Reg)
  call check(error, associated(Reg), .true., more="the registry is allocated")
  call check(error, Reg%ntr, 0, more="a new registry has no tracers")
  call check(error, Reg%locked, .false., more="a new registry is not locked")
  call register_tracer(tr, Reg, fx%PF, fx%G%HI, fx%GV, name='first')
  call tracer_registry_init(fx%PF, Reg)
  call check(error, Reg%ntr, 1, more="initializing a registry that exists leaves its tracers")
  call lock_tracer_registry(Reg)
  call check(error, Reg%locked, .true., more="the registry is locked")
  call tracer_registry_end(Reg)
  call check(error, associated(Reg), .false., more="ending the registry deallocates it")
  ! A tracer that is registered with no registry creates the registry.
  call register_tracer(tr, Reg, fx%PF, fx%G%HI, fx%GV, name='second')
  call check(error, associated(Reg), .true., more="registering a tracer creates a registry")
  call check(error, Reg%ntr, 1, more="the new registry has the tracer")
  call tracer_registry_end(Reg)
  call test_fixture_end(fx)
end subroutine test_init

!> A tracer that is registered with only a name has the defaults of its properties.
subroutine test_register_defaults(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(tracer_registry_type), pointer :: Reg => NULL() ! The tracer registry
  real, allocatable, target :: tr(:,:,:) ! A tracer [conc]

  call test_fixture_init(fx, "registry_defaults")
  call alloc_tracer(fx, tr, 2.0)
  call tracer_registry_init(fx%PF, Reg)
  call register_tracer(tr, Reg, fx%PF, fx%G%HI, fx%GV, name='Dye')
  call check(error, Reg%ntr, 1, more="one tracer is registered")
  call check(error, trim(Reg%Tr(1)%name), 'Dye', more="name")
  call check(error, trim(Reg%Tr(1)%longname), 'Dye', more="the long name defaults to the name")
  call check(error, trim(Reg%Tr(1)%units), 'Conc', more="default units")
  call check(error, trim(Reg%Tr(1)%cmor_name), '', more="no CMOR name")
  call check(error, trim(Reg%Tr(1)%cmor_units), 'Conc', more="the CMOR units default to the units")
  call check(error, trim(Reg%Tr(1)%cmor_longname), '', more="no CMOR long name")
  call check(error, trim(Reg%Tr(1)%flux_nameroot), 'Dye', more="the flux name root defaults to the name")
  call check(error, trim(Reg%Tr(1)%flux_longname), 'Dye', more="the flux long name defaults to the long name")
  call check(error, trim(Reg%Tr(1)%net_surfflux_name), 'KPP_netDye', more="default name of the KPP surface flux")
  call check(error, trim(Reg%Tr(1)%NLT_budget_name), 'KPP_NLT_Dye_budget', more="default name of the KPP budget")
  call check(error, trim(Reg%Tr(1)%net_surfflux_longname), &
             'Effective net surface dye flux, as used by [CVMix] KPP', more="default long name of the KPP flux")
  call check(error, trim(Reg%Tr(1)%flux_units), '', more="no flux units")
  call check(error, trim(Reg%Tr(1)%conv_units), '', more="no convergence units")
  call check(error, trim(Reg%Tr(1)%cmor_tendprefix), '', more="no CMOR tendency prefix")
  call check_real(error, Reg%Tr(1)%conc_scale, 1.0, more="default concentration scale")
  call check_real(error, Reg%Tr(1)%conc_underflow, 0.0, more="default underflow concentration")
  call check_real(error, Reg%Tr(1)%flux_scale, fx%GV%H_to_MKS, more="the flux scale is that of the thickness")
  call check_real(error, Reg%Tr(1)%conv_scale, fx%GV%H_to_MKS, more="the convergence scale is that of the thickness")
  call check(error, Reg%Tr(1)%diag_form, 1, more="default diagnostic form")
  call check(error, Reg%Tr(1)%advect_scheme, -1, more="default advection scheme")
  call check(error, Reg%Tr(1)%registry_diags, .false., more="no registry diagnostics by default")
  call check(error, associated(Reg%Tr(1)%t, tr), .true., more="the registry points at the array")
  call check(error, associated(Reg%Tr(1)%ad_x), .false., more="no advective flux array")
  Reg%Tr(1)%t(fx%G%isc,fx%G%jsc,1) = 5.0
  call check_real(error, tr(fx%G%isc,fx%G%jsc,1), 5.0, more="changes to the pointer are changes to the tracer")
  call tracer_registry_end(Reg)
  call test_fixture_end(fx)
end subroutine test_register_defaults

!> Every optional argument of register_tracer sets the property that it documents, a convergence scale takes
!! precedence over a flux scale, which is used for the convergence if there is no convergence scale, and the tracer
!! that is returned by Tr_out is the one in the registry.
subroutine test_register_all(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(tracer_registry_type), pointer :: Reg => NULL() ! The tracer registry
  type(tracer_type), pointer :: Tr_out => NULL() ! The registered tracer
  real, allocatable, target :: tr1(:,:,:), tr2(:,:,:) ! Tracers [conc]
  real, dimension(:,:,:), pointer :: adx => NULL(), ady => NULL(), dfx => NULL(), dfy => NULL() ! Flux diagnostics
  real, dimension(:,:,:), pointer :: adv => NULL() ! The advective convergence diagnostic
  real, dimension(:,:), pointer :: adx2 => NULL(), ady2 => NULL(), dfx2 => NULL(), dfy2 => NULL() ! 2-d fluxes

  call test_fixture_init(fx, "registry_all")
  call alloc_tracer(fx, tr1, 2.0) ; call alloc_tracer(fx, tr2, 3.0)
  allocate(adx(fx%G%IsdB:fx%G%IedB, fx%G%jsd:fx%G%jed, fx%GV%ke), source=0.0)
  allocate(dfx(fx%G%IsdB:fx%G%IedB, fx%G%jsd:fx%G%jed, fx%GV%ke), source=0.0)
  allocate(ady(fx%G%isd:fx%G%ied, fx%G%JsdB:fx%G%JedB, fx%GV%ke), source=0.0)
  allocate(dfy(fx%G%isd:fx%G%ied, fx%G%JsdB:fx%G%JedB, fx%GV%ke), source=0.0)
  allocate(adv(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=0.0)
  allocate(adx2(fx%G%IsdB:fx%G%IedB, fx%G%jsd:fx%G%jed), source=0.0)
  allocate(dfx2(fx%G%IsdB:fx%G%IedB, fx%G%jsd:fx%G%jed), source=0.0)
  allocate(ady2(fx%G%isd:fx%G%ied, fx%G%JsdB:fx%G%JedB), source=0.0)
  allocate(dfy2(fx%G%isd:fx%G%ied, fx%G%JsdB:fx%G%JedB), source=0.0)
  call tracer_registry_init(fx%PF, Reg)
  call register_tracer(tr1, Reg, fx%PF, fx%G%HI, fx%GV, name='salt', longname='Ocean salinity', units='ppt', &
                       cmor_name='so', cmor_units='1e-3', cmor_longname='Sea Water Salinity', &
                       net_surfflux_name='KPP_netSalt_x', NLT_budget_name='KPP_NLT_x', &
                       net_surfflux_longname='a net salt flux', OBC_inflow=1.0, ad_x=adx, ad_y=ady, df_x=dfx, &
                       df_y=dfy, ad_2d_x=adx2, ad_2d_y=ady2, df_2d_x=dfx2, df_2d_y=dfy2, advection_xy=adv, &
                       registry_diags=.true., conc_scale=0.5, flux_nameroot='S', flux_longname='Salt', &
                       flux_units='ppt m3 s-1', flux_scale=3.0, convergence_units='ppt m s-1', &
                       convergence_scale=4.0, cmor_tendprefix='osalt', diag_form=2, underflow_conc=1.0e-9, &
                       Tr_out=Tr_out, advect_scheme=2)
  call check(error, Reg%ntr, 1, more="one tracer is registered")
  call check(error, associated(Tr_out, Reg%Tr(1)), .true., more="Tr_out is the tracer in the registry")
  call check(error, trim(Reg%Tr(1)%name), 'salt', more="name")
  call check(error, trim(Reg%Tr(1)%longname), 'Ocean salinity', more="long name")
  call check(error, trim(Reg%Tr(1)%units), 'ppt', more="units")
  call check(error, trim(Reg%Tr(1)%cmor_name), 'so', more="CMOR name")
  call check(error, trim(Reg%Tr(1)%cmor_units), '1e-3', more="CMOR units")
  call check(error, trim(Reg%Tr(1)%cmor_longname), 'Sea Water Salinity', more="CMOR long name")
  call check(error, trim(Reg%Tr(1)%net_surfflux_name), 'KPP_netSalt_x', more="name of the KPP surface flux")
  call check(error, trim(Reg%Tr(1)%NLT_budget_name), 'KPP_NLT_x', more="name of the KPP budget")
  call check(error, trim(Reg%Tr(1)%net_surfflux_longname), 'a net salt flux', more="long name of the KPP flux")
  call check(error, trim(Reg%Tr(1)%flux_nameroot), 'S', more="flux name root")
  call check(error, trim(Reg%Tr(1)%flux_longname), 'Salt', more="flux long name")
  call check(error, trim(Reg%Tr(1)%flux_units), 'ppt m3 s-1', more="flux units")
  call check(error, trim(Reg%Tr(1)%conv_units), 'ppt m s-1', more="convergence units")
  call check(error, trim(Reg%Tr(1)%cmor_tendprefix), 'osalt', more="CMOR tendency prefix")
  call check_real(error, Reg%Tr(1)%conc_scale, 0.5, more="concentration scale")
  call check_real(error, Reg%Tr(1)%conc_underflow, 1.0e-9, more="underflow concentration")
  call check_real(error, Reg%Tr(1)%flux_scale, 3.0, more="flux scale")
  call check_real(error, Reg%Tr(1)%conv_scale, 4.0, more="the convergence scale is used over the flux scale")
  call check(error, Reg%Tr(1)%diag_form, 2, more="diagnostic form")
  call check(error, Reg%Tr(1)%advect_scheme, 2, more="advection scheme")
  call check(error, Reg%Tr(1)%registry_diags, .true., more="registry diagnostics")
  call check(error, associated(Reg%Tr(1)%ad_x, adx) .and. associated(Reg%Tr(1)%ad_y, ady), .true., &
             more="advective flux arrays")
  call check(error, associated(Reg%Tr(1)%df_x, dfx) .and. associated(Reg%Tr(1)%df_y, dfy), .true., &
             more="diffusive flux arrays")
  call check(error, associated(Reg%Tr(1)%ad2d_x, adx2) .and. associated(Reg%Tr(1)%ad2d_y, ady2), .true., &
             more="vertically integrated advective flux arrays")
  call check(error, associated(Reg%Tr(1)%df2d_x, dfx2) .and. associated(Reg%Tr(1)%df2d_y, dfy2), .true., &
             more="vertically integrated diffusive flux arrays")
  call check(error, associated(Reg%Tr(1)%advection_xy, adv), .true., more="advective convergence array")

  ! A second tracer, with a flux scale but no convergence scale and a flux name root that is empty.
  call register_tracer(tr2, Reg, fx%PF, fx%G%HI, fx%GV, name='age', flux_nameroot='', flux_longname='', &
                       flux_scale=6.0, conc_scale=2.0)
  call check(error, Reg%ntr, 2, more="two tracers are registered")
  call check_real(error, Reg%Tr(2)%conv_scale, 6.0, more="the convergence scale defaults to the flux scale")
  call check(error, trim(Reg%Tr(2)%flux_nameroot), 'age', more="an empty flux name root is not used")
  call check(error, trim(Reg%Tr(2)%flux_longname), 'age', more="an empty flux long name is not used")
  call check(error, trim(Reg%Tr(1)%name), 'salt', more="the first tracer is not changed by the second")
  call tracer_registry_end(Reg)
  call test_fixture_end(fx)
end subroutine test_register_all

!> A tracer can be registered from a description of a variable instead of a name, which gives its name, units, long
!! name and CMOR name, with the CMOR units that are the units.
subroutine test_register_desc(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(tracer_registry_type), pointer :: Reg => NULL() ! The tracer registry
  real, allocatable, target :: tr(:,:,:) ! A tracer [conc]
  type(vardesc) :: vd ! The description of the tracer

  call test_fixture_init(fx, "registry_desc")
  call alloc_tracer(fx, tr, 2.0)
  call tracer_registry_init(fx%PF, Reg)
  vd = var_desc('oxygen', 'mol m-3', 'Dissolved oxygen', cmor_field_name='o2', cmor_longname='Moles of Oxygen')
  call register_tracer(tr, Reg, fx%PF, fx%G%HI, fx%GV, tr_desc=vd)
  call check(error, trim(Reg%Tr(1)%name), 'oxygen', more="name from the description")
  call check(error, trim(Reg%Tr(1)%units), 'mol m-3', more="units from the description")
  call check(error, trim(Reg%Tr(1)%longname), 'Dissolved oxygen', more="long name from the description")
  call check(error, trim(Reg%Tr(1)%cmor_name), 'o2', more="CMOR name from the description")
  call check(error, trim(Reg%Tr(1)%cmor_longname), 'Moles of Oxygen', more="CMOR long name from the description")
  call check(error, trim(Reg%Tr(1)%cmor_units), 'mol m-3', more="the CMOR units are the units")
  call check(error, trim(Reg%Tr(1)%flux_nameroot), 'oxygen', more="the flux name root is the name")
  ! Giving both a name and a description is discouraged, and the name is used.
  call register_tracer(tr, Reg, fx%PF, fx%G%HI, fx%GV, name='o2_name', tr_desc=vd)
  call check(error, trim(Reg%Tr(2)%name), 'o2_name', more="the name is used when there is also a description")
  call tracer_registry_end(Reg)
  call test_fixture_end(fx)
end subroutine test_register_desc

!> A tracer that is registered with a restart control structure is one of its restart fields, which can be marked
!! as initialized by name, as the fields that are not registered cannot.
subroutine test_register_restart(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(tracer_registry_type), pointer :: Reg => NULL() ! The tracer registry
  type(MOM_restart_CS), pointer :: restart_CS => NULL() ! The restart control structure
  real, allocatable, target :: tr1(:,:,:), tr2(:,:,:) ! Tracers [conc]

  call test_fixture_init(fx, "registry_restart")
  call alloc_tracer(fx, tr1, 2.0) ; call alloc_tracer(fx, tr2, 3.0)
  call restart_init(fx%PF, restart_CS)
  call tracer_registry_init(fx%PF, Reg)
  call register_tracer(tr1, Reg, fx%PF, fx%G%HI, fx%GV, name='in_restart', restart_CS=restart_CS)
  call register_tracer(tr2, Reg, fx%PF, fx%G%HI, fx%GV, name='optional', restart_CS=restart_CS, mandatory=.false., &
                       conc_scale=2.0)
  call check(error, query_initialized('in_restart', restart_CS), .false., more="the restart field starts uninitialized")
  call set_initialized('in_restart', restart_CS)
  call check(error, query_initialized('in_restart', restart_CS), .true., more="the restart field can be initialized")
  call check(error, query_initialized('optional', restart_CS), .false., more="the second field is not initialized")
  call set_initialized('not_a_field', restart_CS)
  call check(error, query_initialized('not_a_field', restart_CS), .false., more="an unregistered field has no state")
  call tracer_registry_end(Reg)
  call restart_end(restart_CS)
  call test_fixture_end(fx)
end subroutine test_register_restart

!> Tracers are found by name with no regard for the case of the letters, and the index and tracer are those of
!! the registry.
subroutine test_name_lookup(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(tracer_registry_type), pointer :: Reg => NULL() ! The tracer registry
  type(tracer_type), pointer :: found => NULL() ! The tracer that is found
  real, allocatable, target :: tr1(:,:,:), tr2(:,:,:), tr3(:,:,:) ! Tracers [conc]
  character(len=32) :: query ! The name that is looked up
  integer :: n

  call test_fixture_init(fx, "registry_lookup")
  call alloc_tracer(fx, tr1, 1.0) ; call alloc_tracer(fx, tr2, 2.0) ; call alloc_tracer(fx, tr3, 3.0)
  call tracer_registry_init(fx%PF, Reg)
  call register_tracer(tr1, Reg, fx%PF, fx%G%HI, fx%GV, name='Alpha')
  call register_tracer(tr2, Reg, fx%PF, fx%G%HI, fx%GV, name='beta')
  call register_tracer(tr3, Reg, fx%PF, fx%G%HI, fx%GV, name='GAMMA')
  query = 'beta'
  call tracer_name_lookup(Reg, n, found, query)
  call check(error, n, 2, more="index of an exact name")
  call check(error, associated(found, Reg%Tr(2)), .true., more="tracer of an exact name")
  query = 'ALPHA'
  call tracer_name_lookup(Reg, n, found, query)
  call check(error, n, 1, more="index of a name in other case")
  call check(error, associated(found%t, tr1), .true., more="tracer array of a name in other case")
  query = 'gamma'
  call tracer_name_lookup(Reg, n, found, query)
  call check(error, n, 3, more="index of a name in lower case")
  call check_real(error, found%t(fx%G%isc,fx%G%jsc,1), 3.0, more="values of the tracer that is found")
  call tracer_registry_end(Reg)
  call test_fixture_end(fx)
end subroutine test_name_lookup

! ----------------------------------------------------------------------------------------------------------------
!  Checksums and inventories
! ----------------------------------------------------------------------------------------------------------------

!> The checksums of a tracer array are reported with the mean, minimum and maximum of the concentration in its
!! scaled units, as one line per tracer, with the same text for the same data and different text for different
!! data, whether they are of an array of tracers or a registry.
subroutine test_chksum(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(tracer_registry_type), pointer :: Reg => NULL() ! The tracer registry
  real, allocatable, target :: tr1(:,:,:), tr2(:,:,:) ! Tracers [conc]
  character(len=line_len) :: lines(max_lines), first(max_lines) ! Lines of output
  integer :: n_lines, n_first

  call test_fixture_init(fx, "MOM_tracer_registry_chksum")
  call alloc_tracer(fx, tr1, 3.0) ; call alloc_tracer(fx, tr2, 7.0)
  tr2(fx%G%isc,fx%G%jsc,2) = 11.0
  call tracer_registry_init(fx%PF, Reg)
  call register_tracer(tr1, Reg, fx%PF, fx%G%HI, fx%GV, name='first', conc_scale=2.0)
  call register_tracer(tr2, Reg, fx%PF, fx%G%HI, fx%GV, name='second')

  call capture_start("MOM_tracer_registry_chksum_array.out")
  call MOM_tracer_chksum("array ", Reg%Tr(1:2), 2, fx%G)
  call capture_end("MOM_tracer_registry_chksum_array.out", first, n_first)
  ! Each tracer has a line of statistics and a line with its bitcount checksum.
  call check(error, n_first, 4, more="two lines are written for each tracer")
  call check(error, index(first(1), 'array first') > 0 .and. index(first(2), 'array first') > 0, .true., &
             more="the lines of the first tracer have its label")
  call check(error, index(first(3), 'array second') > 0 .and. index(first(4), 'array second') > 0, .true., &
             more="the lines of the second tracer have its label")
  call check_real(error, number_after(first(1), 'mean='), 6.0, thr=1.0e-12, &
                  more="the mean of the first tracer is in its scaled units")
  call check_real(error, number_after(first(1), 'min='), 6.0, thr=1.0e-12, more="the minimum of the first tracer")
  call check_real(error, number_after(first(3), 'min='), 7.0, thr=1.0e-12, more="the minimum of the second tracer")
  call check_real(error, number_after(first(3), 'max='), 11.0, thr=1.0e-12, more="the maximum of the second tracer")
  call check_real(error, number_after(first(3), 'mean='), (7.0*59.0 + 11.0) / 60.0, thr=1.0e-12, &
                  more="the mean of the second tracer, which has 60 points, one of which is different")
  call check(error, number_after(first(2), 'c=') > 0.0, .true., more="the checksum of the first tracer is not zero")

  call capture_start("MOM_tracer_registry_chksum_reg.out")
  call MOM_tracer_chksum("array ", Reg, fx%G)
  call capture_end("MOM_tracer_registry_chksum_reg.out", lines, n_lines)
  call check(error, n_lines, n_first, more="the registry has the same number of lines as the array")
  call check(error, all(lines(1:4) == first(1:4)), .true., more="the registry has the same checksums as the array")

  tr1(fx%G%isc+1,fx%G%jsc+1,3) = 3.5
  call capture_start("MOM_tracer_registry_chksum_changed.out")
  call MOM_tracer_chksum("array ", Reg, fx%G)
  call capture_end("MOM_tracer_registry_chksum_changed.out", lines, n_lines)
  call check(error, lines(2) /= first(2), .true., more="a change in the first tracer changes its checksum")
  call check(error, lines(4) == first(4) .and. lines(3) == first(3), .true., more="the second tracer is not affected")
  call check_real(error, number_after(lines(1), 'max='), 7.0, thr=1.0e-12, more="the maximum of the changed tracer")

  ! A registry that does not exist has no tracers to write.
  call tracer_registry_end(Reg)
  call capture_start("MOM_tracer_registry_chksum_none.out")
  call MOM_tracer_chksum("array ", Reg, fx%G)
  call capture_end("MOM_tracer_registry_chksum_none.out", lines, n_lines)
  call check(error, n_lines, 0, more="a registry that does not exist writes nothing")
  call test_fixture_end(fx)
end subroutine test_chksum

!> The inventory of a tracer is the sum over the domain of the concentration in its scaled units times the volume
!! (or mass) of the layers.  For a uniform tracer in layers of uniform thickness it is c * scale * h * area * n,
!! with the thickness of the whole column, 12 cells of 1e10 m2.  The array and registry forms agree.
subroutine test_chkinv(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(tracer_registry_type), pointer :: Reg => NULL() ! The tracer registry
  real, allocatable, target :: tr1(:,:,:), tr2(:,:,:), h(:,:,:) ! Tracers [conc] and thicknesses [H ~> m or kg m-2]
  character(len=line_len) :: lines(max_lines), first(max_lines) ! Lines of output
  real :: cell_area, col_depth ! The area of a cell [m2] and the thickness of a column [m or kg m-2]
  integer :: n_lines, n_first

  call test_fixture_init(fx, "MOM_tracer_registry_chkinv")
  call alloc_tracer(fx, tr1, 3.0) ; call alloc_tracer(fx, tr2, 7.0)
  allocate(h(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=100.0*fx%GV%m_to_H)
  call tracer_registry_init(fx%PF, Reg)
  call register_tracer(tr1, Reg, fx%PF, fx%G%HI, fx%GV, name='first', conc_scale=2.0)
  call register_tracer(tr2, Reg, fx%PF, fx%G%HI, fx%GV, name='second')
  cell_area = fx%G%areaT(fx%G%isc,fx%G%jsc) * fx%US%L_to_m**2
  col_depth = 500.0 * (fx%GV%m_to_H * fx%GV%H_to_MKS)

  call capture_start("MOM_tracer_registry_chkinv_array.out")
  call MOM_tracer_chkinv("inv", fx%G, fx%GV, h, Reg%Tr(1:2), 2)
  call capture_end("MOM_tracer_registry_chkinv_array.out", first, n_first)
  call check(error, n_first, 2, more="an inventory is written for each tracer")
  call check_real(error, number_after(first(1), 'first'), 2.0 * 3.0 * col_depth * cell_area * 12.0, thr=1.0e-12, &
                  rel=.true., more="inventory of the first tracer, in its scaled units")
  call check_real(error, number_after(first(2), 'secon'), 7.0 * col_depth * cell_area * 12.0, thr=1.0e-12, &
                  rel=.true., more="inventory of the second tracer")
  call check(error, index(first(1), 'inv') > 0, .true., more="the label is on the line")
  ! The name is truncated to five characters in the inventory lines.

  call capture_start("MOM_tracer_registry_chkinv_reg.out")
  call MOM_tracer_chkinv("inv", fx%G, fx%GV, h, Reg)
  call capture_end("MOM_tracer_registry_chkinv_reg.out", lines, n_lines)
  call check(error, n_lines, 2, more="an inventory is written for each tracer of the registry")
  call check(error, all(lines(1:2) == first(1:2)), .true., more="the registry has the same inventories as the array")

  ! Land is not counted
  fx%G%mask2dT(fx%G%isc,fx%G%jsc) = 0.0
  call capture_start("MOM_tracer_registry_chkinv_land.out")
  call MOM_tracer_chkinv("inv", fx%G, fx%GV, h, Reg)
  call capture_end("MOM_tracer_registry_chkinv_land.out", lines, n_lines)
  fx%G%mask2dT(fx%G%isc,fx%G%jsc) = 1.0
  call check_real(error, number_after(lines(2), 'secon'), 7.0 * col_depth * cell_area * 11.0, thr=1.0e-12, &
                  rel=.true., more="the inventory does not count a land point")

  call tracer_registry_end(Reg)
  call capture_start("MOM_tracer_registry_chkinv_none.out")
  call MOM_tracer_chkinv("inv", fx%G, fx%GV, h, Reg)
  call capture_end("MOM_tracer_registry_chkinv_none.out", lines, n_lines)
  call check(error, n_lines, 0, more="a registry that does not exist has no inventory")
  call test_fixture_end(fx)
end subroutine test_chkinv

! ----------------------------------------------------------------------------------------------------------------
!  Diagnostics
! ----------------------------------------------------------------------------------------------------------------

!> Diagnostics that are not requested are not registered, so that registering the diagnostics of tracers with
!! registry diagnostics gives no ids and allocates none of the arrays for fluxes, and tracers that do not use the
!! registry for diagnostics are skipped.  The routines that post diagnostics do nothing and do not change the
!! tracers or the previous values.
subroutine test_diags_not_requested(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(tracer_registry_type), pointer :: Reg => NULL() ! The tracer registry
  real, allocatable, target :: tr1(:,:,:), tr2(:,:,:), h(:,:,:) ! Tracers [conc] and thicknesses [H ~> m or kg m-2]
  type(diag_grid_storage) :: diag_prev ! The diagnostic grids at the previous step
  type(thermo_var_ptrs) :: tv ! An empty thermodynamic state
  real :: before ! A concentration before the routines [conc]

  call test_fixture_init(fx, "registry_no_diags")
  call alloc_tracer(fx, tr1, 3.0) ; call alloc_tracer(fx, tr2, 7.0)
  allocate(h(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=100.0*fx%GV%m_to_H)
  call tracer_registry_init(fx%PF, Reg)
  call register_tracer(tr1, Reg, fx%PF, fx%G%HI, fx%GV, name='quiet', registry_diags=.true., flux_nameroot='q', &
                       convergence_scale=0.001*fx%GV%H_to_kg_m2)
  call register_tracer(tr2, Reg, fx%PF, fx%G%HI, fx%GV, name='loud', registry_diags=.true., diag_form=2, &
                       cmor_name='ld', cmor_longname='A Loud Tracer', cmor_tendprefix='ld')
  call register_tracer(tr2, Reg, fx%PF, fx%G%HI, fx%GV, name='skipped')
  call register_tracer_diagnostics(Reg, h, fx%Time, fx%diag, fx%G, fx%GV, fx%US, use_ALE=.true., use_KPP=.true.)
  call check(error, Reg%ntr, 3, more="no squared tracers are added when their diagnostic is not requested")
  call check(error, Reg%Tr(1)%id_tr < 1 .and. Reg%Tr(1)%id_adx < 1 .and. Reg%Tr(1)%id_tendency < 1, .true., &
             more="no diagnostics of the first tracer are registered")
  call check(error, Reg%Tr(2)%id_tr < 1 .and. Reg%Tr(2)%id_dfxy_cont < 1 .and. Reg%Tr(2)%id_trxh_tendency < 1, &
             .true., more="no diagnostics of the second tracer are registered")
  call check(error, associated(Reg%Tr(1)%ad_x) .or. associated(Reg%Tr(1)%t_prev) .or. &
             associated(Reg%Tr(2)%advection_xy), .false., more="no arrays for diagnostics are allocated")
  call check(error, Reg%Tr(3)%id_tr < 1, .true., more="a tracer that does not use the registry is skipped")

  diag_prev%num_diag_coords = 0
  allocate(diag_prev%h_state(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=h)
  tr1(fx%G%isc,fx%G%jsc,2) = 4.0
  before = tr1(fx%G%isc,fx%G%jsc,2)
  call preALE_tracer_diagnostics(Reg, fx%G, fx%GV)
  call postALE_tracer_diagnostics(Reg, fx%G, fx%GV, fx%diag, 1.0*fx%US%s_to_T)
  call post_tracer_diagnostics_at_sync(Reg, h, diag_prev, fx%diag, fx%G, fx%GV, 1.0*fx%US%s_to_T)
  call post_tracer_transport_diagnostics(fx%G, fx%GV, Reg, h, fx%diag)
  call post_tracer_integral_diagnostics(fx%G, fx%GV, fx%US, Reg, h, tv, fx%diag)
  call check_real(error, tr1(fx%G%isc,fx%G%jsc,2), before, thr=0.0, more="posting does not change a tracer")
  call tracer_registry_end(Reg)
  call test_fixture_end(fx)
end subroutine test_diags_not_requested

!> The diagnostics of a tracer are registered, with the arrays that they need, and posted, in a driver that requests
!! all of the diagnostics of the first tracer, with the labels of the first form, and some of those of the second.
subroutine test_diagnostics(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(tracer_registry_type), pointer :: Reg => NULL() ! The tracer registry
  real, allocatable, target :: tr1(:,:,:), tr2(:,:,:), h(:,:,:) ! Tracers [conc] and thicknesses [H ~> m or kg m-2]
  real, allocatable :: tr1_0(:,:,:), tr2_0(:,:,:) ! The tracers before the diagnostics are posted [conc]
  type(diag_grid_storage) :: diag_prev ! The diagnostic grids at the previous step
  type(thermo_var_ptrs) :: tv ! An empty thermodynamic state
  integer :: i, j, k, m2

  call test_fixture_init(fx, "registry_diags")
  call alloc_tracer(fx, tr1, 3.0) ; call alloc_tracer(fx, tr2, 7.0)
  ! Layers of 60 m put the 100 m depth in the middle of the second layer.
  allocate(h(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=60.0*fx%GV%m_to_H)
  do k=1,fx%GV%ke ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    tr1(i,j,k) = 3.0 + 0.5*real(i) - 0.25*real(j) + 0.1*real(k)
    tr2(i,j,k) = 7.0 - 0.5*real(k)
  enddo ; enddo ; enddo
  call tracer_registry_init(fx%PF, Reg)
  call register_tracer(tr1, Reg, fx%PF, fx%G%HI, fx%GV, name='tra', registry_diags=.true., conc_scale=2.0)
  call register_tracer(tr2, Reg, fx%PF, fx%G%HI, fx%GV, name='trb', registry_diags=.true., diag_form=2, &
                       cmor_name='trbc', cmor_longname='B Tracer', cmor_tendprefix='trb')
  call register_tracer_diagnostics(Reg, h, fx%Time, fx%diag, fx%G, fx%GV, fx%US, use_ALE=.true., use_KPP=.true.)

  call check(error, Reg%ntr, 3, more="the squared first tracer is added to the registry")
  call check(error, Reg%Tr(1)%ind_tr_squared, 3, more="the index of the squared first tracer")
  call check(error, Reg%Tr(2)%ind_tr_squared, -1, more="the second tracer has no squared tracer")
  call check(error, trim(Reg%Tr(3)%name), 'tra2', more="the name of the squared tracer")
  call check(error, Reg%Tr(3)%registry_diags, .false., more="the squared tracer has no diagnostics")
  call check(error, Reg%Tr(1)%id_tr > 0 .and. Reg%Tr(1)%id_tr_post_horzn > 0, .true., more="tracer and post_horzn ids")
  call check(error, Reg%Tr(1)%id_adx > 0 .and. Reg%Tr(1)%id_ady > 0, .true., more="advective flux ids")
  call check(error, Reg%Tr(1)%id_adx_resolved > 0 .and. Reg%Tr(1)%id_ady_resolved > 0, .true., more="resolved ids")
  call check(error, Reg%Tr(1)%id_adx_param > 0 .and. Reg%Tr(1)%id_ady_param > 0, .true., more="parameterized ids")
  call check(error, Reg%Tr(1)%id_dfx > 0 .and. Reg%Tr(1)%id_dfy > 0, .true., more="diffusive flux ids")
  call check(error, Reg%Tr(1)%id_hbd_dfx > 0 .and. Reg%Tr(1)%id_hbd_dfy > 0, .true., more="boundary diffusion ids")
  call check(error, Reg%Tr(1)%id_adx_2d > 0 .and. Reg%Tr(1)%id_ady_2d > 0, .true., more="2d advective ids")
  call check(error, Reg%Tr(1)%id_dfx_2d > 0 .and. Reg%Tr(1)%id_dfy_2d > 0, .true., more="2d diffusive ids")
  call check(error, Reg%Tr(1)%id_hbd_dfx_2d > 0 .and. Reg%Tr(1)%id_hbd_dfy_2d > 0, .true., more="2d boundary ids")
  call check(error, Reg%Tr(1)%id_adv_xy > 0 .and. Reg%Tr(1)%id_adv_xy_2d > 0, .true., more="convergence ids")
  call check(error, Reg%Tr(1)%id_tendency > 0 .and. Reg%Tr(1)%id_trxh_tendency > 0 .and. &
             Reg%Tr(1)%id_trxh_tendency_2d > 0, .true., more="tendency ids")
  call check(error, Reg%Tr(1)%id_dfxy_cont > 0 .and. Reg%Tr(1)%id_dfxy_cont_2d > 0 .and. &
             Reg%Tr(1)%id_dfxy_conc > 0, .true., more="neutral diffusion tendency ids")
  call check(error, Reg%Tr(1)%id_hbdxy_cont > 0 .and. Reg%Tr(1)%id_hbdxy_cont_2d > 0 .and. &
             Reg%Tr(1)%id_hbdxy_conc > 0, .true., more="boundary diffusion tendency ids")
  call check(error, Reg%Tr(1)%id_remap_conc > 0 .and. Reg%Tr(1)%id_remap_cont > 0 .and. &
             Reg%Tr(1)%id_remap_cont_2d > 0, .true., more="remapping tendency ids")
  call check(error, Reg%Tr(1)%id_tr_vardec > 0, .true., more="variance decay id")
  call check(error, Reg%Tr(1)%id_zint > 0 .and. Reg%Tr(1)%id_zint_100m > 0 .and. Reg%Tr(1)%id_surf > 0, .true., &
             more="integral and surface ids")
  call check(error, Reg%Tr(1)%id_net_surfflux > 0 .and. Reg%Tr(1)%id_NLT_tendency > 0 .and. &
             Reg%Tr(1)%id_NLT_budget > 0, .true., more="KPP ids")
  call check(error, Reg%Tr(2)%id_tr > 0 .and. Reg%Tr(2)%id_dfx > 0 .and. Reg%Tr(2)%id_trxh_tendency > 0 .and. &
             Reg%Tr(2)%id_dfxy_cont > 0, .true., more="ids of the second form of labels")
  call check(error, Reg%Tr(2)%id_tr_vardec < 1 .and. Reg%Tr(2)%id_tendency < 1, .true., &
             more="diagnostics that are not requested have no ids")
  call check(error, associated(Reg%Tr(1)%ad_x) .and. associated(Reg%Tr(1)%df_y) .and. &
             associated(Reg%Tr(1)%advection_xy) .and. associated(Reg%Tr(1)%hbd_dfx_2d), .true., &
             more="arrays for the fluxes are allocated")
  call check(error, associated(Reg%Tr(1)%t_prev) .and. associated(Reg%Tr(1)%Trxh_prev), .true., &
             more="arrays of the previous values are allocated")
  call check(error, associated(Reg%Tr(2)%t_prev), .false., more="no previous values for a tendency not requested")
  call check_real_array(error, pack(Reg%Tr(1)%t_prev(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:), .true.), &
                        pack(tr1(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:), .true.), &
                        more="the previous tracer is the tracer when the diagnostics are registered")
  call check_real_array(error, pack(Reg%Tr(1)%Trxh_prev(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:), .true.), &
                        pack(tr1(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:) * h(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:), &
                             .true.), more="the previous content is the tracer times the thickness")

  ! The squared tracer is set by preALE, and the diagnostics are posted with averaging on.
  diag_prev%num_diag_coords = 0
  allocate(diag_prev%h_state(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=h)
  allocate(tr1_0, source=tr1) ; allocate(tr2_0, source=tr2)
  call enable_averaging(1.0*fx%US%s_to_T, fx%Time, fx%diag)
  call preALE_tracer_diagnostics(Reg, fx%G, fx%GV)
  m2 = Reg%Tr(1)%ind_tr_squared
  call check_real_array(error, pack(Reg%Tr(m2)%t(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:), .true.), &
                        pack(tr1(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:)**2, .true.), thr=1.0e-12, &
                        more="the squared tracer is the square of the tracer")
  call postALE_tracer_diagnostics(Reg, fx%G, fx%GV, fx%diag, 1.0*fx%US%s_to_T)
  call postALE_tracer_diagnostics(Reg, fx%G, fx%GV, fx%diag, 0.0*fx%US%s_to_T)
  ! The tracer changes in a step, and the previous values are those of the tracer afterward.
  tr1(:,:,:) = tr1(:,:,:) + 0.25 ; tr2(:,:,:) = tr2(:,:,:) - 0.5
  call post_tracer_diagnostics_at_sync(Reg, h, diag_prev, fx%diag, fx%G, fx%GV, 1.0*fx%US%s_to_T)
  call check_real_array(error, pack(Reg%Tr(1)%t_prev(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:), .true.), &
                        pack(tr1(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:), .true.), &
                        more="the previous tracer is the tracer after the diagnostics are posted")
  call check_real_array(error, pack(Reg%Tr(1)%Trxh_prev(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:), .true.), &
                        pack(tr1(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:) * h(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:), &
                             .true.), more="the previous content is the tracer times the thickness after posting")
  call post_tracer_transport_diagnostics(fx%G, fx%GV, Reg, h, fx%diag)
  call post_tracer_integral_diagnostics(fx%G, fx%GV, fx%US, Reg, h, tv, fx%diag)
  call disable_averaging(fx%diag)
  call check_real_array(error, pack(tr1(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:), .true.), &
                        pack(tr1_0(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:) + 0.25, .true.), thr=0.0, &
                        more="posting does not change the first tracer")
  call check_real_array(error, pack(tr2(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:), .true.), &
                        pack(tr2_0(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:) - 0.5, .true.), thr=0.0, &
                        more="posting does not change the second tracer")

  ! With the ids of the tendencies off, the previous values are not updated, as the tendencies are not posted.
  tr1_0(:,:,:) = tr1(:,:,:)
  Reg%Tr(1)%id_tendency = -1 ; Reg%Tr(1)%id_trxh_tendency = -1 ; Reg%Tr(1)%id_trxh_tendency_2d = -1
  tr1(:,:,:) = tr1(:,:,:) + 1.0
  call enable_averaging(1.0*fx%US%s_to_T, fx%Time, fx%diag)
  call post_tracer_diagnostics_at_sync(Reg, h, diag_prev, fx%diag, fx%G, fx%GV, 1.0*fx%US%s_to_T)
  call disable_averaging(fx%diag)
  call check_real_array(error, pack(Reg%Tr(1)%t_prev(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:), .true.), &
                        pack(tr1_0(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:), .true.), thr=0.0, &
                        more="the previous tracer is not updated if its tendency is not posted")
  call tracer_registry_end(Reg)
  call test_fixture_end(fx)
end subroutine test_diagnostics

end module MOM_tracer_registry_tests
