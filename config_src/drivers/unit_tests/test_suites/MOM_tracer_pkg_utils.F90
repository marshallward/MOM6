! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Helpers for the unit tests of the tracer packages and of the module that dispatches to them.
!!
!! A test selects the packages that it needs with parameters such as USE_IDEAL_AGE_TRACER, and pkg_setup then
!! builds what the model builds at start-up: a tracer registry, a restart control structure, and the control
!! structure of MOM_tracer_flow_control, whose registration and initialization routines are called.  The layers all
!! have the same thickness, there are no entrainment fluxes, no surface fluxes and no open boundaries.  Tests that
!! need other fields change them in the returned structure before they call pkg_step.
module MOM_tracer_pkg_utils

use MOM_forcing_type, only : forcing, allocate_forcing_type, deallocate_forcing_type
use MOM_opacity, only : optics_type
use MOM_open_boundary, only : ocean_OBC_type
use MOM_restart, only : MOM_restart_CS, restart_init, restart_end
use MOM_sponge, only : sponge_CS, initialize_sponge, sponge_end
use MOM_ALE_sponge, only : ALE_sponge_CS, initialize_ALE_sponge, ALE_sponge_end
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_time_manager, only : time_type, set_time
use MOM_tracer_flow_control, only : tracer_flow_control_CS, call_tracer_register, tracer_flow_control_init
use MOM_tracer_flow_control, only : call_tracer_column_fns, call_tracer_stocks, call_tracer_surface_state
use MOM_tracer_flow_control, only : call_tracer_set_forcing
use MOM_tracer_flow_control, only : tracer_flow_control_end
use MOM_testdrive_utils, only : check_real_array
use testdrive, only : error_type
use MOM_tracer_registry, only : tracer_registry_type, tracer_type, tracer_registry_end, tracer_name_lookup
use MOM_variables, only : surface, thermo_var_ptrs
use MOM_unit_scaling, only : unit_scale_type

implicit none ; private

public :: pkg_type, pkg_setup, pkg_end, pkg_step, pkg_surface, pkg_forcing, pkg_check, pkg_reinit
public :: pkg_get, pkg_put, pkg_stocks, pkg_inventory

!> A model setup with the tracer packages that a test selected
type :: pkg_type
  type(test_fixture_type) :: fx !< The parameters, grid, vertical grid and unit scaling
  type(tracer_registry_type), pointer :: tr_Reg => NULL() !< The tracer registry
  type(MOM_restart_CS), pointer :: restart_CS => NULL() !< The restart control structure
  type(tracer_flow_control_CS), pointer :: CS => NULL() !< The control structure of the dispatching module
  type(time_type) :: day !< The model time, to which the packages keep a pointer
  type(forcing) :: fluxes !< The surface fluxes, which are zero unless a test sets them
  type(sponge_CS), pointer :: sponge => NULL() !< The sponge that the packages may register their tracers with
  type(ALE_sponge_CS), pointer :: ALE_sponge => NULL() !< The ALE sponge that the packages may register their
                                                       !! tracers with
  type(thermo_var_ptrs) :: tv !< The temperature and salinity, which are uniform
  type(surface) :: sfc !< The surface state, with a temperature of 10 degC and a salinity of 35 ppt
  real, allocatable :: h(:,:,:) !< The layer thicknesses [H ~> m or kg m-2]
  real, allocatable :: ea(:,:,:) !< The fluid entrained into each layer from above [H ~> m or kg m-2]
  real, allocatable :: eb(:,:,:) !< The fluid entrained into each layer from below [H ~> m or kg m-2]
  real, allocatable :: mld(:,:) !< The mixed layer depth [Z ~> m]
  real :: dt !< The time step, one day [T ~> s]
end type pkg_type

contains

!> Build the tracer registry and the packages that the parameters select, and initialize their tracers.
!! The layers are each 200 m thick, the temperature is 10 degC, the salinity is 35 ppt, and the mixed layer is 150 m
!! deep.  The time is given in seconds.
subroutine pkg_setup(p, name, params, restart, time_sec, sponge_rate, ALE_sponge_rate, ALE_sponge_east_km)
  type(pkg_type), target,     intent(inout) :: p         !< The setup to build
  character(len=*),           intent(in)    :: name      !< A name for the test
  character(len=*),           intent(in)    :: params(:) !< Lines of MOM_input text for this test
  logical,          optional, intent(in)    :: restart   !< The restart argument of the initialization, false by default
  real,             optional, intent(in)    :: time_sec  !< The model time [s], zero by default
  real,             optional, intent(in)    :: sponge_rate !< The inverse of the restoring time of a sponge that
                                                         !! covers the whole domain [s-1], or no sponge if absent
  real,             optional, intent(in)    :: ALE_sponge_rate !< The inverse of the restoring time of an ALE sponge
                                                         !! in the eastern part of the domain [s-1], or no ALE
                                                         !! sponge if absent
  real,             optional, intent(in)    :: ALE_sponge_east_km !< The distance from the eastern edge of the domain
                                                         !! over which the ALE sponge applies, by default
                                                         !! 400 [km]
  ! Local variables
  type(ocean_OBC_type), pointer :: OBC => NULL() ! No open boundaries
  real, allocatable :: data_h(:,:,:) ! The thicknesses of the target layers of the ALE sponge [H ~> m or kg m-2]
  real :: east_km ! The distance from the eastern edge over which the ALE sponge applies [km]
  integer :: i, j
  real, allocatable :: Iresttime(:,:) ! The inverse of the restoring time of the sponge [T-1 ~> s-1]
  real, allocatable :: eta_ref(:,:,:) ! The interface heights that the sponge restores to [Z ~> m]
  logical :: do_restart ! The restart argument of the initialization
  integer :: isd, ied, jsd, jed, k

  do_restart = .false. ; if (present(restart)) do_restart = restart
  call test_fixture_init(p%fx, name, params)
  associate (G => p%fx%G, GV => p%fx%GV, US => p%fx%US)
    isd = G%isd ; ied = G%ied ; jsd = G%jsd ; jed = G%jed
    call tracer_registry_init_and_restart(p)
    call call_tracer_register(G, GV, US, p%fx%PF, p%CS, p%tr_Reg, p%restart_CS)

    allocate(p%h(isd:ied,jsd:jed,GV%ke), source=200.0*GV%m_to_H)
    allocate(p%ea(isd:ied,jsd:jed,GV%ke), p%eb(isd:ied,jsd:jed,GV%ke), source=0.0)
    allocate(p%mld(isd:ied,jsd:jed), source=150.0*US%m_to_Z)
    allocate(p%tv%T(isd:ied,jsd:jed,GV%ke), source=10.0*US%degC_to_C)
    allocate(p%tv%S(isd:ied,jsd:jed,GV%ke), source=35.0*US%ppt_to_S)
    call allocate_forcing_type(G, p%fluxes, water=.true., heat=.true., salt=.true., shelf=.true., cfc=.true., &
                               press=.true.)
    allocate(p%fluxes%p_surf_full(isd:ied,jsd:jed), source=0.0) ! The CFCs need this, but the forcing type does not
    allocate(p%sfc%SST(isd:ied,jsd:jed), source=10.0*US%degC_to_C)
    allocate(p%sfc%SSS(isd:ied,jsd:jed), source=35.0*US%ppt_to_S)
    p%dt = 86400.0*US%s_to_T
    p%day = set_time(0) ; if (present(time_sec)) p%day = set_time(nint(time_sec))
    if (present(sponge_rate)) then
      allocate(Iresttime(isd:ied,jsd:jed), source=sponge_rate*US%T_to_s)
      allocate(eta_ref(isd:ied,jsd:jed,GV%ke+1))
      do k=1,GV%ke+1 ; eta_ref(:,:,k) = -200.0*US%m_to_Z*real(k-1) ; enddo
      call initialize_sponge(Iresttime, eta_ref, G, p%fx%PF, p%sponge, GV)
    endif
    if (present(ALE_sponge_rate)) then
      east_km = 400.0 ; if (present(ALE_sponge_east_km)) east_km = ALE_sponge_east_km
      if (allocated(Iresttime)) deallocate(Iresttime)
      allocate(Iresttime(isd:ied,jsd:jed), source=0.0)
      do j=jsd,jed ; do i=isd,ied
        if ((G%geoLonT(i,j) >= (G%len_lon - east_km)) .and. (G%geoLonT(i,j) <= G%len_lon)) &
          Iresttime(i,j) = ALE_sponge_rate*US%T_to_s
      enddo ; enddo
      allocate(data_h(isd:ied,jsd:jed,GV%ke), source=200.0*GV%m_to_H)
      call initialize_ALE_sponge(Iresttime, G, GV, p%fx%PF, p%ALE_sponge, data_h, GV%ke)
    endif
    call tracer_flow_control_init(do_restart, p%day, G, GV, US, p%h, p%fx%PF, p%fx%diag, OBC, p%CS, &
                                  p%sponge, p%ALE_sponge, p%tv)
  end associate
end subroutine pkg_setup

!> Call the initialization of the packages again, as the model does when it reads the tracers from a restart file
!! if restart is true.
subroutine pkg_reinit(p, restart)
  type(pkg_type), target, intent(inout) :: p       !< The setup
  logical,                intent(in)    :: restart !< The restart argument of the initialization
  ! Local variables
  type(ocean_OBC_type), pointer :: OBC => NULL() ! No open boundaries

  call tracer_flow_control_init(restart, p%day, p%fx%G, p%fx%GV, p%fx%US, p%h, p%fx%PF, p%fx%diag, OBC, p%CS, &
                                p%sponge, p%ALE_sponge, p%tv)
end subroutine pkg_reinit

!> Initialize the tracer registry and the restart control structure of a setup.
subroutine tracer_registry_init_and_restart(p)
  use MOM_restart, only : restart_init
  use MOM_tracer_registry, only : tracer_registry_init
  type(pkg_type), intent(inout) :: p !< The setup being built

  call restart_init(p%fx%PF, p%restart_CS)
  call tracer_registry_init(p%fx%PF, p%tr_Reg)
end subroutine tracer_registry_init_and_restart

!> Release everything that pkg_setup allocated.
subroutine pkg_end(p)
  type(pkg_type), intent(inout) :: p !< The setup to release

  call tracer_flow_control_end(p%CS)
  if (associated(p%sponge)) call sponge_end(p%sponge)
  if (associated(p%ALE_sponge)) call ALE_sponge_end(p%ALE_sponge)
  call tracer_registry_end(p%tr_Reg)
  call restart_end(p%restart_CS)
  deallocate(p%fluxes%p_surf_full)
  call deallocate_forcing_type(p%fluxes)
  deallocate(p%h, p%ea, p%eb, p%mld, p%tv%T, p%tv%S, p%sfc%SST, p%sfc%SSS)
  call test_fixture_end(p%fx)
end subroutine pkg_end

!> Apply the column physics of every selected package once, for a time step of one day.  The thicknesses are
!! not changed.  If evap is true the entrainment limits that make the packages apply the surface fluxes are given.
subroutine pkg_step(p, evap, h_BL, debug)
  type(pkg_type), target,     intent(inout) :: p    !< The setup, whose tracers are updated
  logical,          optional, intent(in)    :: evap !< If true, pass the arguments that select the surface fluxes
  real, pointer,    optional, intent(in)    :: h_BL(:,:) !< The boundary layer thickness [H ~> m or kg m-2]
  logical,          optional, intent(in)    :: debug !< If true, the packages calculate checksums, by default false
  ! Local variables
  type(optics_type), pointer :: optics => NULL() ! No optics are needed by these packages
  logical :: use_evap ! True if the surface fluxes are applied
  logical :: use_debug ! True if the packages calculate checksums

  use_evap = .false. ; if (present(evap)) use_evap = evap
  use_debug = .false. ; if (present(debug)) use_debug = debug
  associate (G => p%fx%G, GV => p%fx%GV, US => p%fx%US)
    if (use_evap) then
      call call_tracer_column_fns(p%h, p%h, p%ea, p%eb, p%fluxes, p%mld, p%dt, G, GV, US, p%tv, optics, p%CS, &
                                  use_debug, evap_CFL_limit=0.2, minimum_forcing_depth=1.0*GV%m_to_H, h_BL=h_BL)
    else
      call call_tracer_column_fns(p%h, p%h, p%ea, p%eb, p%fluxes, p%mld, p%dt, G, GV, US, p%tv, optics, p%CS, &
                                  use_debug, h_BL=h_BL)
    endif
  end associate
end subroutine pkg_step

!> Call the surface state routines of every selected package.
subroutine pkg_surface(p)
  type(pkg_type), intent(inout) :: p !< The setup

  call call_tracer_surface_state(p%sfc, p%h, p%fx%G, p%fx%GV, p%fx%US, p%CS)
end subroutine pkg_surface

!> Call the part of the dispatcher that sets the forcing of the packages that need a surface state and fluxes
subroutine pkg_forcing(p)
  type(pkg_type), intent(inout) :: p !< The setup

  call call_tracer_set_forcing(p%sfc, p%fluxes, p%day, set_time(86400), p%fx%G, p%fx%US, p%fx%GV%Rho0, p%CS)
end subroutine pkg_forcing

!> Check that a 3-d array matches the expected values at the points of the computational domain.
subroutine pkg_check(error, p, actual, expected, more, thr)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  type(pkg_type),   intent(in) :: p    !< The setup
  real,             intent(in) :: actual(p%fx%G%isd:,p%fx%G%jsd:,:)   !< The values being tested [A]
  real,             intent(in) :: expected(p%fx%G%isd:,p%fx%G%jsd:,:) !< The expected values [A]
  character(len=*), intent(in) :: more !< Context added to any failure message
  real,   optional, intent(in) :: thr  !< The absolute tolerance for differences, by default 0 [A]
  integer :: is, ie, js, je

  is = p%fx%G%isc ; ie = p%fx%G%iec ; js = p%fx%G%jsc ; je = p%fx%G%jec
  call check_real_array(error, [actual(is:ie,js:je,:)], [expected(is:ie,js:je,:)], more=more, thr=thr)
end subroutine pkg_check

!> Return a copy of the concentration of a registered tracer, with the indexing of the grid with halos.  The
!! registry points to the tracers by sections of arrays, so their own bounds start at 1.
function pkg_get(p, name) result(t)
  type(pkg_type),   intent(in) :: p    !< The setup
  character(len=*), intent(in) :: name !< The name of the tracer
  real, allocatable :: t(:,:,:) !< The tracer concentration [conc]
  type(tracer_type), pointer :: tr => NULL() ! The registered tracer
  character(len=32) :: tr_name ! The name of the tracer, padded to the length used by the registry
  integer :: n ! The index of the tracer in the registry

  tr_name = name
  call tracer_name_lookup(p%tr_Reg, n, tr, tr_name)
  allocate(t(p%fx%G%isd:p%fx%G%ied, p%fx%G%jsd:p%fx%G%jed, p%fx%GV%ke))
  t(:,:,:) = tr%t(:,:,:)
end function pkg_get

!> Set the concentration of a registered tracer from an array with the indexing of the grid with halos.
subroutine pkg_put(p, name, t)
  type(pkg_type),   intent(in) :: p    !< The setup
  character(len=*), intent(in) :: name !< The name of the tracer
  real,             intent(in) :: t(p%fx%G%isd:,p%fx%G%jsd:,:) !< The tracer concentration [conc]
  type(tracer_type), pointer :: tr => NULL() ! The registered tracer
  character(len=32) :: tr_name ! The name of the tracer, padded to the length used by the registry
  integer :: n ! The index of the tracer in the registry

  tr_name = name
  call tracer_name_lookup(p%tr_Reg, n, tr, tr_name)
  tr%t(:,:,:) = t(:,:,:)
end subroutine pkg_put

!> Return the stocks that the dispatching module reports, with their names and units
subroutine pkg_stocks(p, values, names, units, n, stock_index)
  type(pkg_type),   intent(in)  :: p         !< The setup
  real,             intent(out) :: values(:) !< The stocks [conc kg]
  character(len=*), intent(out) :: names(:)  !< The names of the stocks
  character(len=*), intent(out) :: units(:)  !< The units of the stocks
  integer,          intent(out) :: n         !< The number of stocks
  integer, optional, intent(in) :: stock_index !< If present and positive, the index of the one stock that is wanted

  call call_tracer_stocks(p%h, values, p%fx%G, p%fx%GV, p%fx%US, p%CS, stock_names=names, stock_units=units, &
                          num_stocks=n, stock_index=stock_index)
end subroutine pkg_stocks

!> The integral of a tracer over the domain, weighted by the mass of the water, in the units of the stocks: the sum
!! of the tracer, the layer thickness converted to kg m-2 and the cell area in m2.
real function pkg_inventory(p, tr)
  type(pkg_type), intent(in) :: p          !< The setup
  real,           intent(in) :: tr(p%fx%G%isd:,p%fx%G%jsd:,:) !< The tracer [conc]
  integer :: i, j, k

  pkg_inventory = 0.0
  associate (G => p%fx%G, GV => p%fx%GV, US => p%fx%US)
    do k=1,GV%ke ; do j=G%jsc,G%jec ; do i=G%isc,G%iec
      pkg_inventory = pkg_inventory + (tr(i,j,k) * (p%h(i,j,k) * GV%H_to_kg_m2)) * &
                      ((US%L_to_m**2 * G%areaT(i,j)) * G%mask2dT(i,j))
    enddo ; enddo ; enddo
  end associate
end function pkg_inventory

end module MOM_tracer_pkg_utils
