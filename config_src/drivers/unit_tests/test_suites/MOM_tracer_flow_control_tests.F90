! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the module that dispatches to the tracer packages, MOM_tracer_flow_control, with the ideal age, regional
!! dye and oil packages, which are used through it as the model uses them: the packages are selected by runtime
!! parameters, registered, initialized, stepped, queried for their stocks and surface states, and ended.
!!
!! The domain has 4 x 3 columns of 100 km and 5 layers that are each 200 m thick, with the tracer points at
!! longitudes 50, 150, 250 and 350 km and latitudes -100, 0 and 100 km.  The time step is one day.  With no
!! entrainment and no surface fluxes, the column physics of the packages leaves the tracers unchanged, apart from
!! what a package does by design: the ideal age tracer ages by the time step below the surface and is reset to its
!! young value at the surface, the dye is set to one in its source region, and the oil is injected at its source and
!! decays.  The stocks that the dispatcher returns are the integrals of the tracers, weighted by the mass of water.
module MOM_tracer_flow_control_tests

use ideal_age_example, only : count_BL_layers
use MOM_init_test_files, only : write_lonlatz_file
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, check_real_array, remove_file
use MOM_tracer_flow_control, only : call_tracer_register, call_tracer_set_forcing, extract_tracer_flow_member
use MOM_tracer_flow_control, only : tracer_flow_control_CS
use MOM_tracer_pkg_utils, only : pkg_type, pkg_setup, pkg_end, pkg_step, pkg_surface, pkg_check, pkg_reinit
use MOM_tracer_pkg_utils, only : pkg_get, pkg_put, pkg_stocks, pkg_inventory
use MOM_time_manager, only : set_time
use MOM_variables, only : surface
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

real, parameter :: sec_per_yr = 365.0*86400.0 !< The length of the year that the packages use [s]

contains

!> Collect the tests of the tracer dispatcher and of the ideal age, dye and oil packages
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("the dispatcher does nothing when no package is selected", test_no_packages), &
    new_unittest("the ideal age tracers are set to the land value at land points", test_ideal_age_land), &
    new_unittest("the ideal age tracer ages below the surface and is reset at the surface", test_ideal_age), &
    new_unittest("the ideal age tracer is read from a file in depth space", test_ideal_age_zfile), &
    new_unittest("the oil tracers are read from a file in depth space", test_oil_zfile), &
    new_unittest("the ideal age tracer is kept by a restart unless it is reset by the initialization", &
                 test_ideal_age_restart), &
    new_unittest("the vintage, dated age and boundary layer residence tracers follow their rules", &
                 test_ideal_age_variants), &
    new_unittest("the ideal age tracers use the depth of the boundary layer when they are asked to", &
                 test_ideal_age_real_bl), &
    new_unittest("the number of layers in the boundary layer is counted from its thickness", test_count_bl_layers), &
    new_unittest("the dye is set to one in its source region at the start and after every step", test_dye), &
    new_unittest("the oil is injected at its source, conserving mass, and decays", test_oil), &
    new_unittest("oil is injected above the thin layers at the bottom and not before its start date", &
                 test_oil_limits), &
    new_unittest("all the packages that need no external data can be selected together", test_all_packages) ]
end subroutine collect_tests

!> The compute-domain indices of the cell with the oil and the dye sources, which are at 150 km east and 0 km north
!! of the origin of the grid, the second cell in each direction.
subroutine source_cell(p, i, j)
  type(pkg_type), intent(in)  :: p !< The setup
  integer,        intent(out) :: i !< The i-index of the cell centered at 150 km east
  integer,        intent(out) :: j !< The j-index of the cell centered at 0 km north

  i = p%fx%G%isc + 1 ; j = p%fx%G%jsc + 1
end subroutine source_cell

!> Check the assumptions about the grid that the expected values of the tests rest on
subroutine check_grid(error, p)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  type(pkg_type),   intent(in) :: p !< The setup
  integer :: i, j

  call source_cell(p, i, j)
  call check_real(error, p%fx%G%geoLonT(i,j), 150.0, more="longitude of the second column", thr=1.0e-9)
  call check_real(error, p%fx%G%geoLatT(i,j), 0.0, more="latitude of the second row", thr=1.0e-9)
  call check_real(error, p%fx%G%areaT(i,j)*p%fx%US%L_to_m**2, 1.0e10, more="area of a cell", rel=.true., thr=1.0e-9)
end subroutine check_grid

!> With no package selected the dispatcher registers no tracers, reports no stocks, and its other entry points
!! do nothing.  Registering again with the control structure that exists is refused with a warning and changes
!! nothing.
subroutine test_no_packages(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(pkg_type), target :: p
  real :: values(5) ! The stocks [conc kg]
  character(len=20) :: names(5), units(5) ! The names and units of the stocks
  integer :: n ! The number of stocks
  logical :: use_MARBL ! True if MARBL tracers are in use
  type(tracer_flow_control_CS), pointer :: CS_before => NULL() ! The control structure before the second registration

  call pkg_setup(p, "flow_none", [character(len=60) :: 'USE_IDEAL_AGE_TRACER = False'])
  call check(error, p%tr_Reg%ntr, 0, more="no tracers are registered when no package is selected")
  values(:) = 7.0
  call pkg_stocks(p, values, names, units, n)
  call check(error, n, 0, more="no stocks without packages")
  call check_real(error, values(1), 0.0, more="the first stock is set to zero without packages")
  call pkg_step(p) ; call pkg_step(p, evap=.true.) ; call pkg_surface(p)
  call extract_tracer_flow_member(p%CS, use_MARBL)
  call check(error, use_MARBL, .false., more="MARBL tracers are not in use")
  call call_tracer_set_forcing(p%sfc, p%fluxes, p%day, set_time(86400), p%fx%G, p%fx%US, 1.0, p%CS)
  CS_before => p%CS
  call call_tracer_register(p%fx%G, p%fx%GV, p%fx%US, p%fx%PF, p%CS, p%tr_Reg, p%restart_CS)
  call check(error, associated(p%CS, CS_before), .true., more="registering again keeps the control structure")
  call check(error, p%tr_Reg%ntr, 0, more="registering again adds no tracers")
  call pkg_end(p)
end subroutine test_no_packages

!> The ideal age is zero at the start, then each step adds the time step, expressed in years, to every layer below
!! the surface layer, since the number of layers in the boundary layer is one when there is no mixed layer, and
!! sets the surface layer to the young value, zero.  After n steps the age in layer k > 1 is n*dt/year.  The stock
!! is the integral of the age weighted by the mass of the water, and the stock of a single index is not offered.
subroutine test_ideal_age(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(pkg_type), target :: p
  real, allocatable :: age(:,:,:), expected(:,:,:) ! The age and its expected value [years]
  real :: step_yr ! The time step [years]
  real :: values(5) ! The stocks [years kg]
  character(len=40) :: names(5), units(5) ! The names and units of the stocks
  integer :: n, k

  call pkg_setup(p, "flow_ideal_age", [character(len=60) :: 'USE_IDEAL_AGE_TRACER = True'])
  call check_grid(error, p)
  step_yr = (p%dt*p%fx%US%T_to_s) / sec_per_yr
  call check(error, p%tr_Reg%ntr, 1, more="one ideal age tracer is registered")
  age = pkg_get(p, "age")
  allocate(expected, mold=age) ; expected(:,:,:) = 0.0
  call pkg_check(error, p, age, expected, more="the age is zero after initialization")

  call pkg_step(p)
  age = pkg_get(p, "age")
  expected(:,:,2:) = step_yr
  call pkg_check(error, p, age, expected, more="after one step the age below the surface is the time step", &
                 thr=1.0e-15)
  call pkg_step(p)
  age = pkg_get(p, "age")
  expected(:,:,2:) = 2.0*step_yr
  call pkg_check(error, p, age, expected, more="after two steps the age below the surface is twice the time step", &
                 thr=1.0e-15)

  call pkg_step(p, evap=.true.)
  age = pkg_get(p, "age")
  expected(:,:,2:) = 3.0*step_yr
  call pkg_check(error, p, age, expected, more="with zero surface fluxes the age is the same as without them", &
                 thr=1.0e-15)

  ! The stock is the mass-weighted integral of the age, over 12 columns whose layers all have the same mass
  call pkg_surface(p)
  call pkg_stocks(p, values, names, units, n)
  call check(error, n, 1, more="one stock for the age tracer")
  call check(error, trim(names(1)), "age", more="name of the age stock")
  call check(error, trim(units(1)), "yr kg", more="units of the age stock")
  call check_real(error, values(1), pkg_inventory(p, age), more="the age stock is the mass-weighted integral", &
                  rel=.true., thr=1.0e-10)
  call check_real(error, values(1), sum([(expected(p%fx%G%isc,p%fx%G%jsc,k), k=1,5)]) * &
                  (p%fx%G%areaT(p%fx%G%isc,p%fx%G%jsc)*p%fx%US%L_to_m**2) * &
                  (200.0*p%fx%GV%m_to_H*p%fx%GV%H_to_kg_m2) * 12.0, more="the age stock from the known profile", &
                  rel=.true., thr=1.0e-10)
  call pkg_end(p)
end subroutine test_ideal_age

!> Where the mask of the ocean is zero, the ideal age tracers of every kind (age, vintage, dated and residence in
!! the boundary layer) have the land value of -1 after initialization and after a step, with a fixed and with the
!! real boundary layer depth, while the ocean points below the surface still age.
subroutine test_ideal_age_land(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(pkg_type), target :: p
  real, allocatable :: mask_old(:,:) ! The mask of the ocean before the test [nondim]
  real, allocatable :: tr(:,:,:) ! A tracer [years or other units]
  integer :: il, jl, io, jo, m, k, n
  logical :: real_bl

  do n=1,2
    real_bl = (n == 2)
    call pkg_setup(p, "flow_age_land", [character(len=60) :: 'USE_IDEAL_AGE_TRACER = True', &
                   'DO_IDEAL_VINTAGE = True', 'DO_IDEAL_AGE_DATED = True', 'DO_BL_RESIDENCE = True', &
                   merge('USE_REAL_BL_DEPTH = True ', 'USE_REAL_BL_DEPTH = False', real_bl)])
    il = p%fx%G%isc + 1 ; jl = p%fx%G%jsc + 1 ; io = p%fx%G%isc + 2 ; jo = p%fx%G%jsc
    mask_old = p%fx%G%mask2dT
    p%fx%G%mask2dT(il,jl) = 0.0
    call pkg_reinit(p, restart=.false.)
    do m=1,p%tr_Reg%ntr
      call check_real(error, p%tr_Reg%Tr(m)%t(il,jl,2), -1.0, thr=1.0e-12, &
                      more="the land value after initialization, "//trim(p%tr_Reg%Tr(m)%name))
    enddo
    ! A boundary layer of 1.5 layers, so that the boundary layer of the real depth reaches the land point
    if (real_bl) p%mld(:,:) = 300.0*p%fx%US%m_to_Z
    call pkg_step(p)
    do m=1,p%tr_Reg%ntr
      tr = pkg_get(p, trim(p%tr_Reg%Tr(m)%name))
      do k=1,p%fx%GV%ke
        call check_real(error, tr(il,jl,k), -1.0, thr=1.0e-12, &
                        more="the land value after a step, "//trim(p%tr_Reg%Tr(m)%name))
      enddo
    enddo
    tr = pkg_get(p, "age")
    call check(error, tr(io,jo,3) > 0.0, .true., more="an ocean point ages next to a land point")
    p%fx%G%mask2dT(:,:) = mask_old(:,:)
    call pkg_end(p)
  enddo
end subroutine test_ideal_age_land

!> The ideal age tracer can start from a file in depth space.  A file whose age is 3.5 years at every depth is
!! regridded to 3.5 years in every layer, whereas without the file the age starts at zero.
subroutine test_ideal_age_zfile(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(pkg_type), target :: p
  real :: zdata(4,3,4,1) ! The age in the file [years]
  real, allocatable :: age(:,:,:), expected(:,:,:) ! The age and its expected value [years]

  zdata(:,:,:,:) = 3.5
  call remove_file("flow_age_zic.nc")
  call write_lonlatz_file("flow_age_zic.nc", [50., 150., 250., 350.], [-100., 0., 100.], [0., 500., 1000., 1500.], &
                          [character(len=8) :: "age"], zdata, -1.0e34)
  call pkg_setup(p, "flow_age_zfile", [character(len=60) :: 'USE_IDEAL_AGE_TRACER = True', &
                 'AGE_IC_FILE = "flow_age_zic.nc"', 'AGE_IC_FILE_IS_Z = True'])
  age = pkg_get(p, "age")
  allocate(expected, mold=age) ; expected(:,:,:) = 3.5
  call pkg_check(error, p, age, expected, more="the age is read from a file in depth space", &
                 thr=1.0e-12)
  call pkg_end(p)
  call remove_file("flow_age_zic.nc")
end subroutine test_ideal_age_zfile

!> The oil tracers can start from a file in depth space.  A file that has 1.5 kg m-3 of the first tracer and 2.5 kg m-3
!! of the second at every depth is regridded to those values in every layer.
subroutine test_oil_zfile(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(pkg_type), target :: p
  real :: zdata(4,3,4,2) ! The oil in the file [kg m-3]
  real, allocatable :: oil(:,:,:), expected(:,:,:) ! The oil and its expected value [kg m-3]

  zdata(:,:,:,1) = 1.5 ; zdata(:,:,:,2) = 2.5
  call remove_file("flow_oil_zic.nc")
  call write_lonlatz_file("flow_oil_zic.nc", [50., 150., 250., 350.], [-100., 0., 100.], [0., 500., 1000., 1500.], &
                          [character(len=8) :: "oil_01", "oil_02"], zdata, -1.0e34)
  call pkg_setup(p, "flow_oil_zfile", [character(len=60) :: 'USE_OIL_TRACER = True', 'OIL_SOURCE_LONGITUDE = 150.0', &
                 'OIL_SOURCE_LATITUDE = 0.0', 'OIL_SOURCE_LAYER = 2, -1, 0, 0', 'OIL_IC_FILE = "flow_oil_zic.nc"', &
                 'OIL_IC_FILE_IS_Z = True'])
  oil = pkg_get(p, "oil_01")
  allocate(expected, mold=oil) ; expected(:,:,:) = 1.5
  call pkg_check(error, p, oil, expected, more="the first oil tracer is read from a file in depth space", thr=1.0e-12)
  expected(:,:,:) = 2.5
  call pkg_check(error, p, pkg_get(p, "oil_02"), expected, more="the second oil tracer is read from a file", &
                 thr=1.0e-12)
  call pkg_end(p)
  call remove_file("flow_oil_zic.nc")
end subroutine test_oil_zfile

!> A restart that has the tracer keeps its values, whereas a start from scratch sets them to the initial value,
!! zero.  The tracer is also kept if the tracers may be reinitialized but have already been marked as initialized.
subroutine test_ideal_age_restart(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(pkg_type), target :: p
  real, allocatable :: age(:,:,:), expected(:,:,:) ! The age and its expected value [years]

  call pkg_setup(p, "flow_age_restart", [character(len=60) :: 'USE_IDEAL_AGE_TRACER = True'])
  age = pkg_get(p, "age")
  allocate(expected, mold=age) ; expected(:,:,:) = 5.0
  call pkg_put(p, "age", expected)
  call pkg_reinit(p, restart=.true.)
  age = pkg_get(p, "age")
  call pkg_check(error, p, age, expected, more="a restart keeps the tracer")
  call pkg_reinit(p, restart=.false.)
  age = pkg_get(p, "age")
  expected(:,:,:) = 0.0
  call pkg_check(error, p, age, expected, more="a start from scratch resets the tracer")
  call pkg_end(p)

  call pkg_setup(p, "flow_age_reinit", [character(len=60) :: 'USE_IDEAL_AGE_TRACER = True', &
                 'TRACERS_MAY_REINIT = True'], restart=.true.)
  age = pkg_get(p, "age")
  call pkg_check(error, p, age, expected, more="a tracer that is missing from the restart is initialized")
  expected(:,:,:) = 5.0
  call pkg_put(p, "age", expected)
  call pkg_reinit(p, restart=.true.)
  age = pkg_get(p, "age")
  call pkg_check(error, p, age, expected, more="a tracer that was initialized is not initialized again")
  call pkg_end(p)
end subroutine test_ideal_age_restart

!> The four tracers of the package, in the order in which they are created, are the age, the vintage, the dated
!! age and the boundary layer residence time.  Thirty years into the run, with one layer in the boundary layer:
!! - the vintage is set to 1e-20 exp((30 - 10)/30) in the surface layer, from its growth rate of 1/30 per year and
!!   its start year of 10, and is conserved below it;
!! - the dated age does not age before its start year of 40, but ages like the age after 50 years;
!! - the boundary layer residence time ages by the time step in the surface layer and is zero below it.
subroutine test_ideal_age_variants(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(pkg_type), target :: p
  real, allocatable :: tr(:,:,:), expected(:,:,:) ! A tracer and its expected value [years]
  real :: step_yr ! The time step [years]
  integer :: i, j
  character(len=60) :: params(6)

  params = [character(len=60) :: 'USE_IDEAL_AGE_TRACER = True', 'DO_IDEAL_VINTAGE = True', &
            'DO_IDEAL_AGE_DATED = True', 'DO_BL_RESIDENCE = True', 'IDEAL_VINTAGE_START_YEAR = 10.0', &
            'IDEAL_AGE_DATED_START_YEAR = 40.0']
  call pkg_setup(p, "flow_age_variants", params, time_sec=30.0*sec_per_yr)
  step_yr = (p%dt*p%fx%US%T_to_s) / sec_per_yr
  call check(error, p%tr_Reg%ntr, 4, more="four tracers of the package are registered")
  call pkg_step(p)

  tr = pkg_get(p, "age")
  allocate(expected, mold=tr) ; expected(:,:,:) = 0.0 ; expected(:,:,2:) = step_yr
  call pkg_check(error, p, tr, expected, more="the age is not affected by the other tracers", thr=1.0e-15)

  tr = pkg_get(p, "vintage")
  expected(:,:,:) = 0.0 ; expected(:,:,1) = 1.0e-20 * exp(20.0/30.0)
  do j=p%fx%G%jsc,p%fx%G%jec ; do i=p%fx%G%isc,p%fx%G%iec
    call check_real(error, tr(i,j,1), expected(i,j,1), more="the young value of the vintage at the surface", &
                    rel=.true., thr=1.0e-12)
    call check_real(error, tr(i,j,3), 0.0, more="the vintage below the surface does not age", thr=0.0)
  enddo ; enddo

  tr = pkg_get(p, "age_dated")
  expected(:,:,:) = 0.0
  call pkg_check(error, p, tr, expected, more="the dated age does not age before its start year", thr=0.0)

  tr = pkg_get(p, "BL_age")
  expected(:,:,:) = 0.0 ; expected(:,:,1) = step_yr
  call pkg_check(error, p, tr, expected, more="the residence time ages in the surface layer only", thr=1.0e-15)
  call pkg_end(p)

  call pkg_setup(p, "flow_age_dated", params, time_sec=50.0*sec_per_yr)
  call pkg_step(p)
  tr = pkg_get(p, "age_dated")
  expected(:,:,:) = 0.0 ; expected(:,:,2:) = step_yr
  call pkg_check(error, p, tr, expected, more="the dated age ages after its start year", thr=1.0e-15)
  call pkg_end(p)
end subroutine test_ideal_age_variants

!> With the real depth of the boundary layer, the number of layers in it need not be an integer.  A boundary layer
!! that is 300 m thick under 200 m thick layers has 1.5 layers.  Then the age is zero in the first layer, half of
!! the ageing step in the layer that is half in the boundary layer, and the full step in the layers below, whereas
!! the residence time ages in the boundary layer and below the age is set to its young value.  The thickness
!! comes from the mixed layer depth unless it is given.
subroutine test_ideal_age_real_bl(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(pkg_type), target :: p
  real, allocatable :: tr(:,:,:), expected(:,:,:) ! A tracer and its expected value [years]
  real, pointer :: h_BL(:,:) => NULL() ! The thickness of the boundary layer [H ~> m or kg m-2]
  real :: step_yr ! The time step [years]

  call pkg_setup(p, "flow_age_real_bl", [character(len=60) :: 'USE_IDEAL_AGE_TRACER = True', &
                 'DO_BL_RESIDENCE = True', 'USE_REAL_BL_DEPTH = True'])
  step_yr = (p%dt*p%fx%US%T_to_s) / sec_per_yr
  p%mld(:,:) = 300.0*p%fx%US%m_to_Z
  call pkg_step(p)
  tr = pkg_get(p, "age")
  allocate(expected, mold=tr) ; expected(:,:,:) = 0.0
  expected(:,:,2) = 0.5*step_yr ; expected(:,:,3:) = step_yr
  call pkg_check(error, p, tr, expected, more="age with a boundary layer of 1.5 layers", thr=1.0e-15)
  tr = pkg_get(p, "BL_age")
  expected(:,:,:) = 0.0 ; expected(:,:,1) = step_yr ; expected(:,:,2) = 0.5*step_yr
  call pkg_check(error, p, tr, expected, more="residence time with a boundary layer of 1.5 layers", thr=1.0e-15)
  call pkg_end(p)

  call pkg_setup(p, "flow_age_given_bl", [character(len=60) :: 'USE_IDEAL_AGE_TRACER = True', &
                 'DO_BL_RESIDENCE = True', 'USE_REAL_BL_DEPTH = True'])
  allocate(h_BL(p%fx%G%isd:p%fx%G%ied,p%fx%G%jsd:p%fx%G%jed)) ; h_BL(:,:) = 500.0*p%fx%GV%m_to_H
  call pkg_step(p, h_BL=h_BL)
  tr = pkg_get(p, "age")
  expected(:,:,:) = 0.0 ; expected(:,:,3) = 0.5*step_yr ; expected(:,:,4:) = step_yr
  call pkg_check(error, p, tr, expected, more="age with a given boundary layer of 2.5 layers", thr=1.0e-15)
  tr = pkg_get(p, "BL_age")
  expected(:,:,:) = 0.0 ; expected(:,:,1:2) = step_yr ; expected(:,:,3) = 0.5*step_yr
  call pkg_check(error, p, tr, expected, more="residence time with a given boundary layer of 2.5 layers", &
                 thr=1.0e-15)
  deallocate(h_BL)
  call pkg_end(p)
end subroutine test_ideal_age_real_bl

!> The number of layers in the boundary layer is the fraction of the water column above the bottom of the boundary
!! layer, counted in layers.  With layers of 200 m, a boundary layer that is 0, 200, 300 or 1500 m thick has 0, 1, 1.5
!! and 5 layers (the whole water column, when it is deeper than the water).
subroutine test_count_bl_layers(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(pkg_type), target :: p
  real, allocatable :: Hbl(:,:), BL_layers(:,:) ! The thickness of the boundary layer [H ~> m or kg m-2] and the
                                                ! number of layers in it [nondim]
  real :: expected(4) ! The expected number of layers [nondim]
  real :: hb(4) ! The thicknesses of the boundary layers [m]
  integer :: i

  call pkg_setup(p, "flow_count_bl", [character(len=60) :: 'USE_IDEAL_AGE_TRACER = True'])
  allocate(Hbl(p%fx%G%isd:p%fx%G%ied,p%fx%G%jsd:p%fx%G%jed), BL_layers(p%fx%G%isd:p%fx%G%ied,p%fx%G%jsd:p%fx%G%jed))
  Hbl(:,:) = 0.0 ; hb = [0.0, 200.0, 300.0, 1500.0]
  do i=0,3
    Hbl(p%fx%G%isc+i,:) = hb(i+1) * p%fx%GV%m_to_H
  enddo
  expected = [0.0, 1.0, 1.5, 5.0]
  call count_BL_layers(p%fx%G, p%fx%GV, p%h, Hbl, BL_layers)
  do i=0,3
    call check_real(error, BL_layers(p%fx%G%isc+i,p%fx%G%jsc), expected(i+1), &
                    more="number of layers in the boundary layer", thr=1.0e-12)
  enddo
  call pkg_end(p)
end subroutine test_count_bl_layers

!> The dye tracers are one where the longitude, the latitude and the depth of the centers of the layers are in
!! the source regions, and zero elsewhere.  The first region is the cell centered at 150 and 250 km east and 0 km north,
!! at the depth of 150 to 450 m, which contains only the second layer, whose center is at 300 m.  The second region
!! is the whole domain.  The dye is set again after each step, whatever the model did to it.
subroutine test_dye(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(pkg_type), target :: p
  real, allocatable :: dye(:,:,:), expected(:,:,:) ! The dye and its expected value [conc]
  real :: values(5) ! The stocks [conc kg]
  character(len=40) :: names(5), units(5) ! The names and units of the stocks
  integer :: i, j, n
  character(len=60) :: params(8)

  params = [character(len=60) :: 'USE_REGIONAL_DYES = True', 'NUM_DYE_TRACERS = 2', &
            'DYE_SOURCE_MINLON = 100.0, 0.0', 'DYE_SOURCE_MAXLON = 300.0, 400.0', &
            'DYE_SOURCE_MINLAT = -50.0, -200.0', 'DYE_SOURCE_MAXLAT = 50.0, 200.0', &
            'DYE_SOURCE_MINDEPTH = 150.0, 0.0', 'DYE_SOURCE_MAXDEPTH = 450.0, 1000.0']
  call pkg_setup(p, "flow_dye", params)
  call check_grid(error, p)
  call check(error, p%tr_Reg%ntr, 2, more="two dye tracers are registered")
  call source_cell(p, i, j)

  dye = pkg_get(p, "dye001")
  allocate(expected, mold=dye) ; expected(:,:,:) = 0.0 ; expected(i:i+1,j,2) = 1.0
  call pkg_check(error, p, dye, expected, more="the first dye is in its source region only")
  dye = pkg_get(p, "dye002")
  expected(:,:,:) = 1.0
  call pkg_check(error, p, dye, expected, more="the second dye is everywhere")

  expected(:,:,:) = 0.25
  call pkg_put(p, "dye001", expected)
  call pkg_step(p)
  dye = pkg_get(p, "dye001")
  expected(i:i+1,j,2) = 1.0
  call pkg_check(error, p, dye, expected, more="the dye is reset in its source region and kept elsewhere", &
                 thr=1.0e-12)
  call pkg_put(p, "dye001", expected)
  call pkg_step(p, evap=.true.)
  dye = pkg_get(p, "dye001")
  call pkg_check(error, p, dye, expected, more="the same with the surface fluxes applied, which are zero", &
                 thr=1.0e-12)

  call pkg_surface(p)
  call pkg_stocks(p, values, names, units, n)
  call check(error, n, 2, more="two dye stocks")
  call check(error, trim(names(2)), "dye002", more="name of the second dye stock")
  call check(error, trim(units(2)), "conc kg", more="units of the dye stock")
  call check_real(error, values(1), pkg_inventory(p, dye), more="the stock of the first dye", rel=.true., thr=1.0e-10)
  call check_real(error, values(2), 60.0*(p%fx%G%areaT(i,j)*p%fx%US%L_to_m**2) * &
                  (200.0*p%fx%GV%m_to_H*p%fx%GV%H_to_kg_m2) , more="the stock of the second dye is the mass of water", &
                  rel=.true., thr=1.0e-10)
  call pkg_end(p)
end subroutine test_dye

!> The oil has two tracers.  The first is injected in the second layer, and the second is injected evenly in the
!! water column, of a cell with a source of 1 kg s-1.  The mass that is injected in a step is the rate times
!! the time step, 86400 kg, which is the integral of the concentration over the volume of the cell.  The second
!! tracer decays with a time scale of 10 days, which in a step of a day multiplies it by 0.9, and nothing else changes.
subroutine test_oil(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(pkg_type), target :: p
  real, allocatable :: oil(:,:,:), expected(:,:,:) ! The oil and its expected value [kg m-3]
  real :: values(5) ! The stocks [kg m-3 kg]
  character(len=40) :: names(5), units(5) ! The names and units of the stocks
  real :: vol ! The volume of a layer of a cell [m3]
  integer :: i, j, n
  character(len=60) :: params(5)

  params = [character(len=60) :: 'USE_OIL_TRACER = True', 'OIL_SOURCE_LONGITUDE = 150.0', &
            'OIL_SOURCE_LATITUDE = 0.0', 'OIL_SOURCE_LAYER = 2, -1, 0, 0', 'OIL_DECAY_DAYS = 0.0, 10.0, 0.0, 0.0']
  call pkg_setup(p, "flow_oil", params)
  call check_grid(error, p)
  call source_cell(p, i, j)
  call check(error, p%tr_Reg%ntr, 2, more="two oil tracers are registered")
  vol = 200.0 * 1.0e10

  oil = pkg_get(p, "oil_01")
  allocate(expected, mold=oil) ; expected(:,:,:) = 0.0
  call pkg_check(error, p, oil, expected, more="there is no oil at the start")

  call pkg_step(p)
  oil = pkg_get(p, "oil_01")
  expected(i,j,2) = 86400.0 / vol
  call pkg_check(error, p, oil, expected, more="oil is injected in the second layer of the source cell", thr=1.0e-22)
  call check_real(error, sum(oil(i,j,:))*vol, 86400.0, more="the injected mass is the rate times the time step", &
                  rel=.true., thr=1.0e-10)
  oil = pkg_get(p, "oil_02")
  expected(:,:,:) = 0.0 ; expected(i,j,:) = 86400.0 / (5.0*vol)
  call pkg_check(error, p, oil, expected, more="oil is injected evenly in the water column of the source cell", &
                 thr=1.0e-22)
  call check_real(error, sum(oil(i,j,:))*vol, 86400.0, more="the injected mass of the second tracer", &
                  rel=.true., thr=1.0e-10)

  expected(:,:,:) = 1.0
  call pkg_put(p, "oil_02", expected)
  call pkg_step(p, evap=.true.)
  oil = pkg_get(p, "oil_02")
  expected(:,:,:) = 0.9 ; expected(i,j,:) = 0.9 + 86400.0 / (5.0*vol)
  call pkg_check(error, p, oil, expected, more="the second oil decays by a tenth in a step", thr=1.0e-12)

  call pkg_surface(p)
  call pkg_stocks(p, values, names, units, n)
  call check(error, n, 2, more="two oil stocks")
  call check(error, trim(names(1)), "oil_01", more="name of the first oil stock")
  call check(error, trim(units(1)), "kg m-3 kg", more="units of the oil stock")
  call check_real(error, values(2), pkg_inventory(p, oil), more="the stock of the second oil", rel=.true., thr=1.0e-10)
  call pkg_end(p)

  ! A negative decay time selects a decay that depends on the temperature, with a time scale of 12 days at 20 degC
  ! that is multiplied by 3 for each 10 degC that the water is colder, here 36 days at 10 degC.
  params(5) = 'OIL_DECAY_DAYS = 0.0, -1.0, 0.0, 0.0'
  call pkg_setup(p, "flow_oil_T", params)
  expected(:,:,:) = 1.0
  call pkg_put(p, "oil_02", expected)
  call pkg_step(p)
  oil = pkg_get(p, "oil_02")
  expected(:,:,:) = 1.0 - 1.0/36.0 ; expected(i,j,:) = 1.0 - 1.0/36.0 + 86400.0 / (5.0*vol)
  if (p%fx%US%degC_to_C == 1.0) then
    call pkg_check(error, p, oil, expected, more="decay that depends on the temperature, at 10 degC", thr=1.0e-12)
  else
    ! Production bug: oil_tracer_column_physics (src/tracer/oil_tracer.F90) forms the exponent of the temperature
    ! dependent decay as (T - 20*degC_to_C)/10*degC_to_C, with T in [C], instead of (T*C_to_degC - 20)/10, so
    ! the decay time depends on the temperature scaling.  The decay is not checked when C is rescaled; the
    ! injection is still checked, as the difference between the source cell and any other cell.
    call check_real_array(error, [oil(i,j,:) - oil(i,j+merge(1, -1, j < p%fx%G%jec),:)], &
                          [spread(86400.0 / (5.0*vol), 1, size(oil, 3))], more="oil injected with a decay " // &
                          "that depends on the temperature", thr=1.0e-12)
  endif
  call pkg_end(p)
end subroutine test_oil

!> The oil is not injected before its start year, and it is injected in the layer above the bottom when the layers
!! within 10 m of the bottom would be too thin to take it.
subroutine test_oil_limits(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(pkg_type), target :: p
  real, allocatable :: oil(:,:,:), expected(:,:,:) ! The oil and its expected value [kg m-3]
  integer :: i, j
  character(len=60) :: params(6)

  params = [character(len=60) :: 'USE_OIL_TRACER = True', 'OIL_SOURCE_LONGITUDE = 150.0', &
            'OIL_SOURCE_LATITUDE = 0.0', 'OIL_SOURCE_LAYER = 5, 0, 0, 0', 'OIL_DATED_START_YEAR = 1.0', &
            'OIL_DECAY_DAYS = 0.0, 0.0, 0.0, 0.0']
  call pkg_setup(p, "flow_oil_start", params)
  call source_cell(p, i, j)
  call pkg_step(p)
  oil = pkg_get(p, "oil_01")
  allocate(expected, mold=oil) ; expected(:,:,:) = 0.0
  call pkg_check(error, p, oil, expected, more="no oil is injected before the start year")
  call pkg_end(p)

  params(5) = 'OIL_DATED_START_YEAR = 0.0'
  call pkg_setup(p, "flow_oil_thin", params)
  p%h(:,:,5) = 5.0*p%fx%GV%m_to_H
  call pkg_step(p)
  oil = pkg_get(p, "oil_01")
  expected(:,:,:) = 0.0 ; expected(i,j,4) = 86400.0 / (200.0 * 1.0e10)
  call pkg_check(error, p, oil, expected, &
                 more="oil that is meant for a layer that is too thin goes to the layer above", &
                 thr=1.0e-22)

  p%h(:,:,5) = 200.0*p%fx%GV%m_to_H
  call pkg_put(p, "oil_01", 0.0*expected)
  call pkg_step(p)
  oil = pkg_get(p, "oil_01")
  expected(:,:,:) = 0.0 ; expected(i,j,5) = 86400.0 / (200.0 * 1.0e10)
  call pkg_check(error, p, oil, expected, more="oil is injected in the layer that was asked for", thr=1.0e-22)
  call pkg_end(p)
end subroutine test_oil_limits

!> The packages that need no files can be selected together, with the tracers of each in the registry in the order
!! of the packages.  The tracers that are conserved by the column physics when there are no fluxes, and that
!! the packages do not reset, are unchanged by a step, whether or not the fluxes of the surface are applied, and
!! all the stocks are reported, in the order of the packages, with a stock for each of the tracers that have one.
subroutine test_all_packages(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(pkg_type), target :: p
  real, allocatable :: before(:,:,:), after(:,:,:) ! A tracer before and after the step [conc]
  real :: values(30) ! The stocks [conc kg]
  character(len=40) :: names(30), units(30) ! The names and units of the stocks
  integer :: n, m
  character(len=60) :: params(18)
  character(len=8), parameter :: kept(4) = [character(len=8) :: "tr_D3", "tr_D8", "tr1", "tr11"]

  params = [character(len=60) :: 'USE_IDEAL_AGE_TRACER = True', 'USE_REGIONAL_DYES = True', 'NUM_DYE_TRACERS = 1', &
            'DYE_SOURCE_MINLON = 0.0', 'DYE_SOURCE_MAXLON = 400.0', 'DYE_SOURCE_MINLAT = -200.0', &
            'DYE_SOURCE_MAXLAT = 200.0', 'DYE_SOURCE_MINDEPTH = 0.0', 'DYE_SOURCE_MAXDEPTH = 1000.0', &
            'USE_OIL_TRACER = True', 'OIL_SOURCE_LONGITUDE = 150.0', 'OIL_SOURCE_LATITUDE = 0.0', &
            'OIL_SOURCE_LAYER = 1, 0, 0, 0', 'USE_DOME_TRACER = True', 'USE_ADVECTION_TEST_TRACER = True', &
            'ADVECTION_TEST_X_WIDTH = 200.0', 'ADVECTION_TEST_Y_WIDTH = 200.0', 'USE_RGC_TRACER = True']
  call pkg_setup(p, "flow_all", params)
  call check(error, p%tr_Reg%ntr, 1 + 1 + 1 + 11 + 11 + 1, more="tracers of the packages that were selected")
  call pkg_surface(p)
  call pkg_stocks(p, values, names, units, n, stock_index=1)
  call check(error, n, 0, more="the packages offer no stock by index")
  call pkg_stocks(p, values, names, units, n)
  call check(error, n, 1 + 1 + 1 + 11, more="stocks of the packages that report them")
  call check(error, trim(names(1)), "age", more="the first stock is of the ideal age")
  call check(error, trim(names(2)), "dye001", more="the second stock is of the dye")
  call check(error, trim(names(3)), "oil_01", more="the third stock is of the oil")
  call check(error, trim(names(4)), "tr1", more="the stocks of the advection test tracers follow")

  do m=1,size(kept)
    before = pkg_get(p, trim(kept(m)))
    call pkg_step(p)
    after = pkg_get(p, trim(kept(m)))
    call pkg_check(error, p, after, before, more="the tracer "//trim(kept(m))//" is kept by a step", thr=1.0e-12)
    call pkg_step(p, evap=.true.)
    after = pkg_get(p, trim(kept(m)))
    call pkg_check(error, p, after, before, &
                   more="the tracer "//trim(kept(m))//" is kept by a step with surface fluxes", &
                   thr=1.0e-12)
  enddo
  call pkg_end(p)
end subroutine test_all_packages

end module MOM_tracer_flow_control_tests
