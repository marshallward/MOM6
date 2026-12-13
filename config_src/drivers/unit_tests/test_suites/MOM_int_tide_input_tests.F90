! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the initialization and the energy input of the internal tides in MOM_internal_tide_input.
!!
!! The tests use the shared grid of the test fixture (a flat 4 x 3 x 5 Cartesian grid with 100 km cells and a depth of
!! 1000 m), a linear equation of state, rho = 1000 - 0.2 T + 0.8 S, and columns of five 100 m thick layers whose
!! temperature steps are set so that the density jumps at the interfaces are known.  The topographic roughness and the
!! tidal amplitudes are written to small netCDF files that the module reads, with values that change from column to
!! column.  The energy flux is 0.5 rho0 kappa h2 U**2 N, with the roughness h2, tidal speed U and the buoyancy
!! frequency N
!! at the bottom, which is found by hand from the density jumps in the layers within the roughness height of the
!! bottom, as the code documents.  Inputs are set in MKS units and converted with the unit scaling and the vertical grid
!! of the fixture, and results are compared in MKS units, so that running the suite with dimensional rescaling tests
!! dimensional consistency.
module MOM_int_tide_input_tests

use MOM_diag_mediator, only : enable_averaging, disable_averaging
use MOM_EOS, only : EOS_type, EOS_init
use MOM_forcing_type, only : forcing
use MOM_int_tide_input, only : int_tide_input_CS, int_tide_input_type, int_tide_input_init, int_tide_input_end
use MOM_int_tide_input, only : set_int_tide_input, get_input_TKE, get_barotropic_tidal_vel
use MOM_io, only : create_MOM_file, MOM_write_field, MOM_field, MOM_infra_file, vardesc, var_desc, SINGLE_FILE
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_test_fixture, only : shared_grid_copy, save_shared_grid, restore_shared_grid
use MOM_testdrive_utils, only : check, check_real, check_real_array
use MOM_time_manager, only : set_time
use MOM_variables, only : thermo_var_ptrs
use testdrive, only : error_type, new_unittest, to_string, unittest_type

implicit none ; private

public :: collect_tests, collect_diag_tests, collect_nonbous_tests, write_fields_file

real, parameter :: dz_m = 100.0 !< The thickness of each layer [m]
real, parameter :: dt_s = 900.0 !< The time step used for the tests [s]
real, parameter :: kappa_default = 8.0e-4 * atan(1.0) !< The default topographic wavenumber, 2 pi / 10 km [m-1]
real, parameter :: drho_dT = -0.2 !< The derivative of density with temperature of the linear EOS [kg m-3 degC-1]
real, parameter :: T_steps(5) = [0.0, 0.5, 1.0, 2.0, 4.0] !< The temperature decrease downward across each interface,
                                !! the first of which is not used [degC]

!> The model state and the structures that the internal tide input uses, for one test
type :: it_case
  type(int_tide_input_CS), pointer :: CS => NULL() !< The control structure of the module
  type(int_tide_input_type), pointer :: itide => NULL() !< The fields exchanged with the internal tides
  type(EOS_type) :: EOS !< The equation of state
  type(thermo_var_ptrs) :: tv !< The thermodynamic state
  type(forcing) :: fluxes !< The surface forcing, which is not used
  real, allocatable :: h(:,:,:) !< Layer thicknesses [H ~> m or kg m-2]
  real, allocatable :: u(:,:,:) !< Zonal velocity [L T-1 ~> m s-1]
  real, allocatable :: v(:,:,:) !< Meridional velocity [L T-1 ~> m s-1]
  real, allocatable :: T(:,:,:) !< Temperature [C ~> degC]
  real, allocatable :: S(:,:,:) !< Salinity [S ~> ppt]
  real, allocatable :: SpV(:,:,:) !< Specific volume of the layers, in non-Boussinesq mode [R-1 ~> m3 kg-1]
end type it_case

contains

!> Collect the tests of the initialization and the energy input
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("init reads and rescales the parameters and the roughness file", test_init), &
    new_unittest("init limits the roughness to a fraction of the depth", test_init_roughness), &
    new_unittest("init reads tidal amplitudes by frequency and masks shallow water", test_init_tideamp), &
    new_unittest("init does nothing when called with an associated structure, and end deallocates", test_init_twice), &
    new_unittest("energy input is 0.5 rho0 kappa h2 U**2 N with N from a uniform stratification", test_uniform), &
    new_unittest("bottom stratification averages the density jumps within the roughness height", test_n2_bottom), &
    new_unittest("bottom stratification without an equation of state uses the layer densities", test_n2_no_eos), &
    new_unittest("energy input is limited by TKE_ITIDE_MAX and scales with the tidal amplitude squared", test_limit), &
    new_unittest("zero tidal amplitude or no stratification gives no energy input", test_zero_input), &
    new_unittest("land columns get no energy input", test_land), &
    new_unittest("energy input from an arbitrary point source in x,y and in i,j, for a limited time", test_source), &
    new_unittest("debugging checksums do not change the results", test_debug), &
    new_unittest("the default smoothing diffusivity changes the temperature by a negligible amount", test_smoothing) ]
end subroutine collect_tests

!> Collect the single test that requests the diagnostics of the internal tide input
subroutine collect_diag_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("diagnostics of the energy input are registered and do not change the energy input", &
                           test_diagnostics) ]
end subroutine collect_diag_tests

!> Collect the single test of the energy input with the fully non-Boussinesq equations
subroutine collect_nonbous_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("energy input uses the near-bottom density in non-Boussinesq mode", test_nonbous) ]
end subroutine collect_nonbous_tests

!> Write fields that vary linearly from point to point to a netCDF file on the horizontal grid, with values in MKS
!! units.
subroutine write_fields_file(fx, filename, varnames, units, base, di, dj)
  type(test_fixture_type), intent(in) :: fx       !< The model setup
  character(len=*),        intent(in) :: filename !< The name of the file
  character(len=*),        intent(in) :: varnames(:) !< The names of the variables
  character(len=*),        intent(in) :: units    !< The units of the variables
  real,                    intent(in) :: base(:)  !< The values at the first point of the computational domain [A]
  real,                    intent(in) :: di(:)    !< The change in the values for each point in the i-direction [A]
  real,                    intent(in) :: dj(:)    !< The change in the values for each point in the j-direction [A]
  ! Local variables
  type(MOM_infra_file) :: io ! The file
  type(vardesc), allocatable :: vars(:) ! Descriptions of the fields
  type(MOM_field), allocatable :: fields(:) ! The fields in the file
  real, allocatable :: a(:,:) ! The field to write [A]
  integer :: i, j, n

  allocate(vars(size(varnames)), fields(size(varnames)))
  do n=1,size(varnames)
    vars(n) = var_desc(trim(varnames(n)), units, "A field for the unit tests", z_grid='1', t_grid='1')
  enddo
  call create_MOM_file(io, filename, vars, size(varnames), fields, SINGLE_FILE, G=fx%G)
  allocate(a(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.0)
  do n=1,size(varnames)
    do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
      a(i,j) = base(n) + di(n)*real(i - fx%G%isc) + dj(n)*real(j - fx%G%jsc)
    enddo ; enddo
    call MOM_write_field(io, fields(n), fx%G%Domain, a)
  enddo
  call io%close()
end subroutine write_fields_file

!> Set up the module and the state for a test.  The roughness h2 [m2] is written to a file with the value
!! h2_base + h2_di * (i - isc), the stratification is the temperature steps T_steps and the salinity is 35 ppt.
subroutine begin(fx, c, name, params, h2_base, h2_di, use_EOS, amp_base, amp_di, amp_dj)
  type(test_fixture_type), intent(inout) :: fx     !< The model setup, which gets the parameters of the test
  type(it_case), target,   intent(inout) :: c      !< The state and structures of the test
  character(len=*),        intent(in)    :: name   !< The name of the test
  character(len=*),        intent(in)    :: params(:) !< Parameters of the test, in MOM_input format
  real,                    intent(in)    :: h2_base !< The roughness at the first column [m2]
  real,                    intent(in)    :: h2_di  !< The change in the roughness for each column in i [m2]
  logical,       optional, intent(in)    :: use_EOS !< If false, there is no equation of state, which is true
                                                   !! by default
  real,          optional, intent(in)    :: amp_base(2) !< If present, the tidal speeds of the two frequencies at
                                                   !! the first column, which are written to a file [m s-1]
  real,          optional, intent(in)    :: amp_di(2) !< The change in the tidal speeds for each column in i [m s-1]
  real,          optional, intent(in)    :: amp_dj(2) !< The change in the tidal speeds for each column in j [m s-1]
  integer :: isd, ied, jsd, jed, nz, k ! The array bounds and a layer index

  ! KD_SMOOTH is zero in the tests, so that the temperatures are not smoothed, unless the test sets it.
  if (any(index(params, 'KD_SMOOTH') == 1)) then
    call test_fixture_init(fx, name, [character(len=60) :: 'EQN_OF_STATE = "LINEAR"', 'INTERNAL_TIDE_FREQS = 2', &
                                      'H2_FILE = "'//name//'_h2.nc"', params])
  else
    call test_fixture_init(fx, name, [character(len=60) :: 'EQN_OF_STATE = "LINEAR"', 'INTERNAL_TIDE_FREQS = 2', &
                                      'H2_FILE = "'//name//'_h2.nc"', 'KD_SMOOTH = 0.0', params])
  endif
  call write_fields_file(fx, name//"_h2.nc", ["h2"], "m2", [h2_base], [h2_di], [0.0])
  if (present(amp_base)) call write_fields_file(fx, name//"_u.nc", ["uA", "uB"], "m s-1", amp_base, amp_di, amp_dj)
  nullify(c%CS) ; nullify(c%itide)
  call int_tide_input_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, c%CS, c%itide)
  call EOS_init(fx%PF, c%EOS, fx%US)
  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed ; nz = fx%GV%ke
  allocate(c%h(isd:ied,jsd:jed,nz), c%T(isd:ied,jsd:jed,nz), c%S(isd:ied,jsd:jed,nz), source=0.0)
  allocate(c%u(fx%G%IsdB:fx%G%IedB,jsd:jed,nz), source=0.0)
  allocate(c%v(isd:ied,fx%G%JsdB:fx%G%JedB,nz), source=0.0)
  c%h(:,:,:) = dz_m * fx%GV%m_to_H
  c%T(:,:,1) = 15.0 * fx%US%degC_to_C
  do k=2,nz ; c%T(:,:,k) = c%T(:,:,k-1) - T_steps(k) * fx%US%degC_to_C ; enddo
  c%S(:,:,:) = 35.0 * fx%US%ppt_to_S
  c%tv%T => c%T ; c%tv%S => c%S
  c%tv%eqn_of_state => c%EOS
  if (present(use_EOS)) then ; if (.not.use_EOS) nullify(c%tv%eqn_of_state) ; endif
end subroutine begin

!> Release the module and the parameters of a test
subroutine finish(fx, c)
  type(test_fixture_type), intent(inout) :: fx !< The model setup
  type(it_case),           intent(inout) :: c  !< The state and structures of the test

  call int_tide_input_end(c%CS)
  deallocate(c%itide)
  deallocate(c%h, c%u, c%v, c%T, c%S)
  call test_fixture_end(fx)
end subroutine finish

!> Call the internal tide energy input for a test, with a time step of dt_s
subroutine run_input(fx, c)
  type(test_fixture_type), intent(in)    :: fx !< The model setup
  type(it_case),           intent(inout) :: c  !< The state and structures of the test

  call set_int_tide_input(c%u, c%v, c%h, c%tv, c%fluxes, c%itide, dt_s * fx%US%s_to_T, fx%G, fx%GV, fx%US, c%CS)
end subroutine run_input

!> Get the energy input to the internal tides from the module, allocating the array if it is not allocated
subroutine get_tke(fx, c, tke)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(it_case),           intent(in) :: c  !< The state and structures of the test
  real, allocatable,       intent(inout) :: tke(:,:,:) !< The energy input [H Z2 T-3 ~> m3 s-3 or W m-2]

  if (.not.allocated(tke)) allocate(tke(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,2))
  call get_input_TKE(fx%G, tke, 2, c%CS)
end subroutine get_tke

!> The conversion from the internal units of the energy input, [H Z2 T-3], to [W m-2]
real function to_W_m2(fx)
  type(test_fixture_type), intent(in) :: fx !< The model setup

  to_W_m2 = fx%GV%H_to_kg_m2 * fx%US%Z_to_m**2 * fx%US%s_to_T**3
end function to_W_m2

!> The conversion from the internal units of the time-invariant energy coefficient, [R Z4 H-1 T-2], to [J m-2]
!! or kg s-2
real function coef_to_mks(fx)
  type(test_fixture_type), intent(in) :: fx !< The model setup

  coef_to_mks = fx%US%R_to_kg_m3 * fx%US%Z_to_m**4 * fx%US%s_to_T**2 / fx%GV%H_to_m
end function coef_to_mks

!> The squared buoyancy frequency near the bottom of a column with 100 m layers, with the Boussinesq density
!! [s-2], from the density jumps at the interfaces of the layers within the bottom roughness amplitude.  The
!! layers are visited from the bottom up: the interface below layer k is included with half of the thickness of the
!! layers on each side, and when the center of the layer above is higher than the roughness amplitude, one more
!! interface is included and the search ends.
real function n2_expected(fx, h_amp)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  real,                    intent(in) :: h_amp !< The topographic roughness amplitude [m]
  real :: z, hb, drho, g ! The height of a layer center [m], the thickness [m] and density jump [kg m-3] summed,
                         ! and the gravitational acceleration [m s-2]
  integer :: k ! A layer index

  g = fx%GV%g_Earth * (fx%US%L_to_m**2 * fx%US%m_to_Z * fx%US%s_to_T**2)
  z = 0.5 * dz_m ; hb = 0.0 ; drho = 0.0
  do k=5,2,-1
    z = z + dz_m
    hb = hb + dz_m
    drho = drho - drho_dT * T_steps(k)
    if (z > h_amp) then
      if (k > 2) then
        hb = hb + dz_m
        drho = drho - drho_dT * T_steps(k-1)
      endif
      exit
    endif
  enddo
  n2_expected = (g / (fx%GV%Rho0 * fx%US%R_to_kg_m3)) * drho / hb
end function n2_expected

!> The energy flux into the internal tides [W m-2] for a roughness, tidal speed and buoyancy frequency,
!! with the Boussinesq reference density
real function flux_expected(fx, kappa, h2, U, N)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  real,                    intent(in) :: kappa !< The topographic wavenumber [m-1]
  real,                    intent(in) :: h2 !< The squared roughness amplitude [m2]
  real,                    intent(in) :: U  !< The tidal speed [m s-1]
  real,                    intent(in) :: N  !< The buoyancy frequency near the bottom [s-1]

  flux_expected = 0.5 * (fx%GV%Rho0 * fx%US%R_to_kg_m3) * kappa * h2 * U**2 * N
end function flux_expected

!> The parameters and the roughness file that are read are stored with the scaling of their units.
subroutine test_init(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(it_case), target :: c ! The state and structures of the test
  integer :: i, j, fr ! Indices
  real :: coef ! The expected time-invariant part of the energy input [R Z4 H-1 T-2 ~> J m-2]

  call begin(fx, c, "it_init_defaults", [character(len=60) :: 'UTIDE = 0.2'], 900.0, 100.0)
  call check(error, associated(c%CS), .true., more="the control structure is allocated")
  call check(error, c%CS%initialized, .true., more="the control structure is marked as initialized")
  call check(error, c%CS%nFreq, 2, more="the number of frequencies, INTERNAL_TIDE_FREQS")
  call check(error, associated(c%CS%diag), .true., more="the diagnostic handle is stored")
  call check(error, c%CS%debug, .false., more="default DEBUG")
  call check(error, c%CS%int_tide_source_test, .false., more="default INTERNAL_TIDE_SOURCE_TEST")
  call check_real(error, c%CS%TKE_itide_maxi * to_W_m2(fx), 1.0e3, rel=.true., thr=1.0e-12, &
                  more="default TKE_ITIDE_MAX [W m-2]")
  call check_real(error, c%CS%kappa_fill, 0.0, more="KD_SMOOTH of the test")
  call check(error, size(c%CS%id_TKE_itidal_itide), 2, more="a TKE diagnostic id for each frequency")
  call check(error, any(c%CS%id_TKE_itidal_itide > 0), .false., more="no diagnostics are requested")
  do fr=1,2 ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real(error, c%CS%tideamp(i,j,fr) * fx%US%L_T_to_m_s, 0.2, rel=.true., thr=1.0e-12, &
                    more="constant tidal amplitude UTIDE [m s-1]")
    call check_real(error, c%itide%h2(i,j) * fx%US%Z_to_m**2, 900.0 + 100.0 * real(i - fx%G%isc), rel=.true., &
                    thr=1.0e-12, more="roughness from the file, column "//to_string(i))
    ! The factor is 0.5 kappa h2 U**2 with the mass per unit height, which is Rho0 in the Boussinesq equations.
    coef = 0.5 * kappa_default * (900.0 + 100.0 * real(i - fx%G%isc)) * 0.2**2 * &
           (fx%GV%Rho0 * fx%US%R_to_kg_m3)
    call check_real(error, c%CS%TKE_itidal_coef(i,j,fr) * coef_to_mks(fx), coef, rel=.true., thr=1.0e-10, &
                    more="time-invariant energy coefficient [J m-2], frequency "//to_string(fr))
  enddo ; enddo ; enddo
  call finish(fx, c)

  call begin(fx, c, "it_init_params", [character(len=60) :: 'UTIDE = 0.1', 'KAPPA_ITIDES = 1.0e-3', &
             'KAPPA_H2_FACTOR = 2.0', 'TKE_ITIDE_MAX = 5.0e-3', 'KD_SMOOTH = 2.0e-6', 'DEBUG = True'], 900.0, 0.0)
  call check(error, c%CS%debug, .true., more="DEBUG")
  call check_real(error, c%CS%TKE_itide_maxi * to_W_m2(fx), 5.0e-3, rel=.true., thr=1.0e-12, &
                  more="TKE_ITIDE_MAX [W m-2]")
  call check_real(error, c%CS%kappa_fill * fx%GV%HZ_T_to_m2_s, 2.0e-6, rel=.true., thr=1.0e-12, &
                  more="KD_SMOOTH [m2 s-1]")
  coef = 0.5 * 2.0 * 1.0e-3 * 900.0 * 0.1**2 * (fx%GV%Rho0 * fx%US%R_to_kg_m3)
  call check_real(error, c%CS%TKE_itidal_coef(fx%G%isc,fx%G%jsc,1) * coef_to_mks(fx), coef, rel=.true., thr=1.0e-10, &
                  more="energy coefficient with KAPPA_ITIDES and KAPPA_H2_FACTOR [J m-2]")
  call finish(fx, c)
end subroutine test_init

!> The roughness that is read from the file is limited to a fraction of the depth, by default 0.1 times 1000 m.
subroutine test_init_roughness(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(it_case), target :: c ! The state and structures of the test
  integer :: i ! An index

  ! The roughness is 4000, 40000, 76000 and 112000 m2, where the heights are 63, 200, 276 and 335 m.
  call begin(fx, c, "it_rough_default", [character(len=60) :: 'UTIDE = 0.1'], 4.0e3, 3.6e4)
  do i=fx%G%isc,fx%G%iec
    call check_real(error, c%itide%h2(i,fx%G%jsc) * fx%US%Z_to_m**2, min(4.0e3 + 3.6e4 * real(i - fx%G%isc), 1.0e4), &
                    rel=.true., thr=1.0e-12, more="roughness is limited to 0.1 of the depth, column "//to_string(i))
  enddo
  call finish(fx, c)

  call begin(fx, c, "it_rough_none", [character(len=60) :: 'FRACTIONAL_ROUGHNESS_MAX = -1.0'], 4.0e3, 3.6e4)
  do i=fx%G%isc,fx%G%iec
    call check_real(error, c%itide%h2(i,fx%G%jsc) * fx%US%Z_to_m**2, 4.0e3 + 3.6e4 * real(i - fx%G%isc), &
                    rel=.true., thr=1.0e-12, more="no limit on the roughness with a negative maximum, column "// &
                    to_string(i))
  enddo
  call finish(fx, c)

  call begin(fx, c, "it_rough_half", [character(len=60) :: 'FRACTIONAL_ROUGHNESS_MAX = 0.05'], 4.0e3, 3.6e4)
  do i=fx%G%isc,fx%G%iec
    call check_real(error, c%itide%h2(i,fx%G%jsc) * fx%US%Z_to_m**2, min(4.0e3 + 3.6e4 * real(i - fx%G%isc), 2.5e3), &
                    rel=.true., thr=1.0e-12, more="roughness limited to 0.05 of the depth, column "//to_string(i))
  enddo
  call finish(fx, c)
end subroutine test_init_roughness

!> Tidal amplitudes are read from a file for each frequency, from the names in INTTIDE_AMP_VARNAMES, and are
!! set to zero where the ocean is shallower than MIN_ZBOT_ITIDES.
subroutine test_init_tideamp(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(it_case), target :: c ! The state and structures of the test
  real, allocatable :: vel(:,:,:) ! The tidal speed returned by the module [L T-1 ~> m s-1]
  integer :: i, j, fr ! Indices

  call begin(fx, c, "it_tideamp", [character(len=60) :: 'READ_TIDEAMP = True', 'TIDEAMP_FILE = "it_tideamp_u.nc"', &
             'INTTIDE_AMP_VARNAMES = "uA, uB"'], 900.0, 0.0, amp_base=[0.1, 0.3], amp_di=[0.01, 0.0], &
             amp_dj=[0.0, 0.02])
  allocate(vel(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,2))
  call get_barotropic_tidal_vel(fx%G, vel, 2, c%CS)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real(error, vel(i,j,1) * fx%US%L_T_to_m_s, 0.1 + 0.01 * real(i - fx%G%isc), rel=.true., thr=1.0e-12, &
                    more="first tidal amplitude from the file, column "//to_string(i)//","//to_string(j))
    call check_real(error, vel(i,j,2) * fx%US%L_T_to_m_s, 0.3 + 0.02 * real(j - fx%G%jsc), rel=.true., thr=1.0e-12, &
                    more="second tidal amplitude from the file, column "//to_string(i)//","//to_string(j))
  enddo ; enddo
  deallocate(vel)
  call finish(fx, c)

  call begin(fx, c, "it_tideamp_shallow", [character(len=60) :: 'UTIDE = 0.1', 'MIN_ZBOT_ITIDES = 1500.0'], 900.0, 0.0)
  allocate(vel(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,2))
  call get_barotropic_tidal_vel(fx%G, vel, 2, c%CS)
  do fr=1,2
    call check_real(error, maxval(abs(vel(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,fr))), 0.0, thr=0.0, &
                    more="no tidal amplitude where the depth is less than MIN_ZBOT_ITIDES, frequency "//to_string(fr))
  enddo
  call check_real(error, maxval(abs(c%CS%TKE_itidal_coef)), 0.0, thr=0.0, &
                  more="no energy coefficient where the depth is less than MIN_ZBOT_ITIDES")
  deallocate(vel)
  call finish(fx, c)
end subroutine test_init_tideamp

!> A second call to the initialization with associated structures returns without reallocating them.
subroutine test_init_twice(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(it_case), target :: c ! The state and structures of the test
  type(int_tide_input_CS), pointer :: first_CS ! The control structure after the first call
  type(int_tide_input_CS), pointer :: other_CS ! A control structure that is not associated
  type(int_tide_input_type), pointer :: other_itide ! A fields structure that is not associated

  call begin(fx, c, "it_init_twice", [character(len=60) :: 'UTIDE = 0.1'], 900.0, 0.0)
  first_CS => c%CS
  call int_tide_input_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, c%CS, c%itide)
  call check(error, associated(c%CS, first_CS), .true., more="the control structure is not reallocated")
  nullify(other_CS)
  other_itide => c%itide
  call int_tide_input_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, other_CS, other_itide)
  call check(error, associated(other_CS), .false., more="nothing is allocated when the fields are already associated")
  call finish(fx, c)
  call check(error, associated(c%CS), .false., more="the control structure is deallocated by the end routine")
end subroutine test_init_twice

!> With a uniform stratification the bottom buoyancy frequency is uniform and the energy flux follows the formula
!! for each frequency, with a roughness that varies from column to column.
subroutine test_uniform(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(it_case), target :: c ! The state and structures of the test
  real, allocatable :: tke(:,:,:) ! The energy input returned by the module [H Z2 T-3 ~> m3 s-3 or W m-2]
  real :: N2, h2 ! The expected squared buoyancy frequency [s-2] and the squared roughness [m2]
  integer :: i, j, fr ! Indices

  call begin(fx, c, "it_uniform", [character(len=60) :: 'UTIDE = 0.15'], 400.0, 600.0)
  call run_input(fx, c)
  call get_tke(fx, c, tke)
  do fr=1,2 ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    h2 = 400.0 + 600.0 * real(i - fx%G%isc)
    N2 = n2_expected(fx, sqrt(h2))
    call check_real(error, c%itide%Nb(i,j) * fx%US%s_to_T, sqrt(N2), rel=.true., thr=1.0e-9, &
                    more="bottom buoyancy frequency, column "//to_string(i)//","//to_string(j))
    call check_real(error, tke(i,j,fr) * to_W_m2(fx), flux_expected(fx, kappa_default, h2, 0.15, sqrt(N2)), &
                    rel=.true., thr=1.0e-9, more="energy input [W m-2], column "//to_string(i)//","//to_string(j)// &
                    ", frequency "//to_string(fr))
  enddo ; enddo ; enddo
  call check_real(error, c%itide%Rho_bot(fx%G%isc,fx%G%jsc), 0.0, thr=0.0, &
                  more="the near-bottom density is not set in Boussinesq mode")
  deallocate(tke)
  call finish(fx, c)
end subroutine test_uniform

!> The density jumps that are included in the bottom stratification are those of the layers within the roughness
!! amplitude of the bottom, plus one more, so the buoyancy frequency depends on the roughness of the column.
subroutine test_n2_bottom(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(it_case), target :: c ! The state and structures of the test
  real :: h_amp(4) ! The roughness amplitudes of the four columns [m]
  integer :: i ! An index

  h_amp = [20.0, 160.0, 300.0, 400.0]
  call begin(fx, c, "it_n2_bottom", [character(len=60) :: 'UTIDE = 0.1', 'FRACTIONAL_ROUGHNESS_MAX = 0.5'], 400.0, 0.0)
  ! The roughness of each column is set after it is read, as the file has a linear dependence on the column.
  do i=fx%G%isc,fx%G%iec
    c%itide%h2(i,:) = (h_amp(i - fx%G%isc + 1) * fx%US%m_to_Z)**2
  enddo
  call run_input(fx, c)
  do i=fx%G%isc,fx%G%iec
    call check_real(error, (c%itide%Nb(i,fx%G%jsc) * fx%US%s_to_T)**2, n2_expected(fx, h_amp(i - fx%G%isc + 1)), &
                    rel=.true., thr=1.0e-9, more="N2 at the bottom with a roughness of "// &
                    to_string(h_amp(i - fx%G%isc + 1))//" m")
  enddo
  call check(error, (c%itide%Nb(fx%G%isc,fx%G%jsc)) > (c%itide%Nb(fx%G%isc+3,fx%G%jsc)), .true., &
             more="the bottom stratification of the smoothest column is larger than that of the roughest")
  call finish(fx, c)
end subroutine test_n2_bottom

!> Without an equation of state the density jumps are the differences of the layer target densities.
subroutine test_n2_no_eos(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(it_case), target :: c ! The state and structures of the test
  real :: drho, g, N2 ! The sum of the density jumps in the bottom layers [kg m-3], the gravitational acceleration
                       ! [m s-2] and the expected squared buoyancy frequency [s-2]
  integer :: k ! A layer index

  call begin(fx, c, "it_no_eos", [character(len=60) :: 'UTIDE = 0.1'], 400.0, 0.0, use_EOS=.false.)
  call run_input(fx, c)
  ! The roughness of 20 m is less than the distance from the bottom to the center of the layer above (150 m), so
  ! the interfaces at the bottom of layers 5 and 4 are included, with a thickness of 200 m.
  g = fx%GV%g_Earth * (fx%US%L_to_m**2 * fx%US%m_to_Z * fx%US%s_to_T**2)
  drho = 0.0
  do k=4,5 ; drho = drho + (fx%GV%Rlay(k) - fx%GV%Rlay(k-1)) * fx%US%R_to_kg_m3 ; enddo
  N2 = (g / (fx%GV%Rho0 * fx%US%R_to_kg_m3)) * drho / 200.0
  call check_real(error, (c%itide%Nb(fx%G%isc,fx%G%jsc) * fx%US%s_to_T)**2, N2, rel=.true., thr=1.0e-9, &
                  more="N2 from the target densities of the layers")
  call finish(fx, c)
end subroutine test_n2_no_eos

!> The energy flux is limited by TKE_ITIDE_MAX and is proportional to the square of the tidal amplitude otherwise.
subroutine test_limit(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(it_case), target :: c ! The state and structures of the test
  real, allocatable :: tke(:,:,:) ! The energy input returned by the module [H Z2 T-3 ~> m3 s-3 or W m-2]
  real :: tke1 ! The energy input for the first tidal amplitude [W m-2]
  integer :: i ! An index

  call begin(fx, c, "it_limit_a", [character(len=60) :: 'UTIDE = 0.1'], 2500.0, 0.0)
  call run_input(fx, c)
  call get_tke(fx, c, tke)
  tke1 = tke(fx%G%isc,fx%G%jsc,1) * to_W_m2(fx)
  call finish(fx, c)
  call begin(fx, c, "it_limit_b", [character(len=60) :: 'UTIDE = 0.3'], 2500.0, 0.0)
  call run_input(fx, c)
  call get_tke(fx, c, tke)
  call check_real(error, tke(fx%G%isc,fx%G%jsc,1) * to_W_m2(fx), 9.0 * tke1, rel=.true., thr=1.0e-10, &
                  more="energy input is proportional to the tidal amplitude squared")
  call finish(fx, c)
  call begin(fx, c, "it_limit_c", [character(len=60) :: 'UTIDE = 0.3', 'TKE_ITIDE_MAX = 1.0e-3'], 2500.0, 0.0)
  call run_input(fx, c)
  call get_tke(fx, c, tke)
  do i=fx%G%isc,fx%G%iec
    call check_real(error, tke(i,fx%G%jsc,2) * to_W_m2(fx), 1.0e-3, rel=.true., thr=1.0e-12, &
                    more="energy input is limited to TKE_ITIDE_MAX [W m-2], column "//to_string(i))
  enddo
  call check(error, 9.0 * tke1 > 1.0e-3, .true., more="the unlimited flux of the test exceeds the limit")
  call finish(fx, c)
  deallocate(tke)
end subroutine test_limit

!> No tidal amplitude or no stratification gives no energy input.
subroutine test_zero_input(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(it_case), target :: c ! The state and structures of the test
  real, allocatable :: tke(:,:,:) ! The energy input returned by the module [H Z2 T-3 ~> m3 s-3 or W m-2]

  call begin(fx, c, "it_zero_u", [character(len=60) ::], 2500.0, 0.0)
  call run_input(fx, c)
  call get_tke(fx, c, tke)
  call check_real(error, maxval(abs(tke(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:))), 0.0, thr=0.0, &
                  more="no energy input with the default tidal amplitude of zero")
  call check(error, minval(c%itide%Nb(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec)) > 0.0, .true., &
             more="the bottom buoyancy frequency is still found")
  call finish(fx, c)

  call begin(fx, c, "it_zero_N", [character(len=60) :: 'UTIDE = 0.2'], 2500.0, 0.0)
  c%T(:,:,:) = 10.0 * fx%US%degC_to_C
  call run_input(fx, c)
  call get_tke(fx, c, tke)
  call check_real(error, maxval(abs(tke(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:))), 0.0, thr=0.0, &
                  more="no energy input with no stratification")
  call check_real(error, maxval(abs(c%itide%Nb(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec))), 0.0, thr=0.0, &
                  more="no stratification gives no bottom buoyancy frequency")
  ! An unstable column has no negative density jumps in the bottom stratification.
  c%T(:,:,1) = 5.0 * fx%US%degC_to_C ; c%T(:,:,2) = 20.0 * fx%US%degC_to_C
  c%T(:,:,3:5) = 10.0 * fx%US%degC_to_C
  call run_input(fx, c)
  call check_real(error, maxval(abs(c%itide%Nb(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec))), 0.0, thr=0.0, &
                  more="an unstable layer above the bottom envelope does not count")
  deallocate(tke)
  call finish(fx, c)
end subroutine test_zero_input

!> Land columns have no bottom buoyancy frequency and so no energy input.
subroutine test_land(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(it_case), target :: c ! The state and structures of the test
  real, allocatable :: tke(:,:,:) ! The energy input returned by the module [H Z2 T-3 ~> m3 s-3 or W m-2]
  type(shared_grid_copy) :: gcopy ! The copy of the shared grids that is restored at the end
  integer :: i0, j0 ! The indices of that column

  call begin(fx, c, "it_land", [character(len=60) :: 'UTIDE = 0.2'], 2500.0, 0.0)
  i0 = fx%G%isc + 1 ; j0 = fx%G%jsc + 1
  call save_shared_grid(fx, gcopy)
  fx%G%mask2dT(i0,j0) = 0.0
  call run_input(fx, c)
  call get_tke(fx, c, tke)
  call restore_shared_grid(fx, gcopy)
  call check_real(error, c%itide%Nb(i0,j0), 0.0, thr=0.0, more="no bottom buoyancy frequency on land")
  call check_real(error, tke(i0,j0,1), 0.0, thr=0.0, more="no energy input on land")
  call check(error, tke(i0+1,j0,1) > 0.0, .true., more="the neighboring ocean column has energy input")
  deallocate(tke)
  call finish(fx, c)
end subroutine test_land

!> The arbitrary point source of the tests puts 1 W m-2 into the grid cell that contains it, as long as the
!! end of the averaging period is before the source is turned off.
subroutine test_source(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(it_case), target :: c ! The state and structures of the test
  real, allocatable :: tke(:,:,:) ! The energy input returned by the module [H Z2 T-3 ~> m3 s-3 or W m-2]
  integer :: i, j, fr ! Indices
  integer :: ig, jg ! The global indices of a cell
  real :: expected ! The expected energy input [W m-2]

  ! The cells are 100 km wide and start at x = 0 and y = 0, so the point (150, 250) km is in the second cell in x and
  ! the third in y.
  call begin(fx, c, "it_source_xy", [character(len=60) :: 'UTIDE = 0.2', 'INTERNAL_TIDE_SOURCE_TEST = True', &
             'INTERNAL_TIDE_SOURCE_X = 150.0', 'INTERNAL_TIDE_SOURCE_Y = 250.0', &
             'INTERNAL_TIDE_SOURCE_TLEN_DAYS = 1'], 2500.0, 0.0)
  call enable_averaging(dt_s * fx%US%s_to_T, set_time(43200), fx%diag)
  call run_input(fx, c)
  call get_tke(fx, c, tke)
  do fr=1,2 ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    expected = 0.0
    if ((i == fx%G%isc + 1) .and. (j == fx%G%jsc + 2)) expected = 1.0
    call check_real(error, tke(i,j,fr) * to_W_m2(fx), expected, rel=(expected > 0.0), thr=1.0e-12, &
                    more="point source in x,y, cell "//to_string(i)//","//to_string(j)//", frequency "//to_string(fr))
  enddo ; enddo ; enddo
  call finish(fx, c)

  call begin(fx, c, "it_source_late", [character(len=60) :: 'UTIDE = 0.2', 'INTERNAL_TIDE_SOURCE_TEST = True', &
             'INTERNAL_TIDE_SOURCE_X = 150.0', 'INTERNAL_TIDE_SOURCE_Y = 250.0', &
             'INTERNAL_TIDE_SOURCE_TLEN_DAYS = 1'], 2500.0, 0.0)
  call enable_averaging(dt_s * fx%US%s_to_T, set_time(0, days=2), fx%diag)
  call run_input(fx, c)
  call get_tke(fx, c, tke)
  call check_real(error, maxval(abs(tke(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:))), 0.0, thr=0.0, &
                  more="the point source is off after INTERNAL_TIDE_SOURCE_TLEN_DAYS")
  call finish(fx, c)

  call begin(fx, c, "it_source_ij", [character(len=60) :: 'UTIDE = 0.2', 'INTERNAL_TIDE_SOURCE_TEST = True', &
             'INTERNAL_TIDE_USE_GLOB_IJ = True', 'INTERNAL_TIDE_SOURCE_I = 3', 'INTERNAL_TIDE_SOURCE_J = 2', &
             'INTERNAL_TIDE_SOURCE_TLEN_DAYS = 1'], 2500.0, 0.0)
  call enable_averaging(dt_s * fx%US%s_to_T, set_time(43200), fx%diag)
  call run_input(fx, c)
  call get_tke(fx, c, tke)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    ig = i + fx%G%idg_offset ; jg = j + fx%G%jdg_offset
    expected = 0.0
    if ((ig == 3) .and. (jg == 2)) expected = 1.0
    call check_real(error, tke(i,j,1) * to_W_m2(fx), expected, rel=(expected > 0.0), thr=1.0e-12, &
                    more="point source at global indices, cell "//to_string(i)//","//to_string(j))
  enddo ; enddo
  call finish(fx, c)
  deallocate(tke)
end subroutine test_source

!> The checksums that are written with DEBUG do not change the energy input.
subroutine test_debug(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(it_case), target :: c ! The state and structures of the test
  real, allocatable :: tke(:,:,:), tke0(:,:,:) ! The energy input with and without debugging [H Z2 T-3]

  call begin(fx, c, "it_debug_off", [character(len=60) :: 'UTIDE = 0.2'], 2500.0, 300.0)
  call run_input(fx, c)
  call get_tke(fx, c, tke0)
  call finish(fx, c)
  call begin(fx, c, "it_debug_on", [character(len=60) :: 'UTIDE = 0.2', 'DEBUG = True'], 2500.0, 300.0)
  call run_input(fx, c)
  call get_tke(fx, c, tke)
  call check_real_array(error, [tke(fx%G%isc:fx%G%iec,fx%G%jsc,1)], [tke0(fx%G%isc:fx%G%iec,fx%G%jsc,1)], thr=0.0, &
                        more="energy input with debugging output")
  call check(error, c%CS%debug, .true., more="debugging was on")
  call finish(fx, c)
  deallocate(tke, tke0)
end subroutine test_debug

!> The default diffusivity that smooths the temperature and salinity of thin layers changes the thick layers
!! of the test by a relative amount that is about KD_SMOOTH dt / dz**2, so the results agree with the
!! hand calculation to that accuracy.
subroutine test_smoothing(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(it_case), target :: c ! The state and structures of the test

  call begin(fx, c, "it_smoothing", [character(len=60) :: 'UTIDE = 0.2', 'KD_SMOOTH = 1.0e-6'], 900.0, 0.0)
  call run_input(fx, c)
  call check_real(error, (c%itide%Nb(fx%G%isc,fx%G%jsc) * fx%US%s_to_T)**2, n2_expected(fx, 30.0), rel=.true., &
                  thr=1.0e-3, more="N2 with the default smoothing of the layers is close to the unsmoothed value")
  call finish(fx, c)
end subroutine test_smoothing

!> With the diagnostics requested, the energy input and the bottom stratification are posted, but the posted values
!! are not read back, so this only checks that they are registered and that posting them changes nothing.
subroutine test_diagnostics(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(it_case), target :: c ! The state and structures of the test
  real, allocatable :: tke(:,:,:), tke0(:,:,:) ! The energy input with and without the posting [H Z2 T-3]
  integer :: ids(4) ! The diagnostic ids that are turned off for the second run

  call begin(fx, c, "it_diagnostics", [character(len=60) :: 'UTIDE = 0.2'], 2500.0, 300.0)
  call check(error, all(c%CS%id_TKE_itidal_itide > 0), .true., more="the energy input diagnostics are requested")
  call check(error, c%CS%id_Nb > 0, .true., more="the bottom buoyancy frequency is requested")
  call check(error, c%CS%id_N2_bot > 0, .true., more="the bottom N2 is requested")
  call enable_averaging(dt_s * fx%US%s_to_T, fx%Time, fx%diag)
  call run_input(fx, c)
  call get_tke(fx, c, tke)
  call disable_averaging(fx%diag)
  ids = [c%CS%id_TKE_itidal_itide(1), c%CS%id_TKE_itidal_itide(2), c%CS%id_Nb, c%CS%id_N2_bot]
  c%CS%id_TKE_itidal_itide(:) = -1 ; c%CS%id_Nb = -1 ; c%CS%id_N2_bot = -1
  call run_input(fx, c)
  call get_tke(fx, c, tke0)
  call check_real_array(error, [tke(fx%G%isc:fx%G%iec,fx%G%jsc,1)], [tke0(fx%G%isc:fx%G%iec,fx%G%jsc,1)], thr=0.0, &
                        more="energy input is unchanged by the diagnostics")
  call check(error, tke(fx%G%isc,fx%G%jsc,1) > 0.0, .true., more="energy input is positive")
  c%CS%id_TKE_itidal_itide(1) = ids(1) ; c%CS%id_TKE_itidal_itide(2) = ids(2)
  deallocate(tke, tke0)
  call finish(fx, c)
end subroutine test_diagnostics

!> In non-Boussinesq mode the layer thicknesses are masses, and the near-bottom density from the specific volume
!! of the layers is used in place of the reference density.  With a bottom roughness of 40 m, less than the
!! thickness of the bottom layer, the density is that of the bottom layer, which is found from the equation of state.
subroutine test_nonbous(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(it_case), target :: c ! The state and structures of the test
  real, allocatable :: tke(:,:,:) ! The energy input returned by the module [H Z2 T-3 ~> m3 s-3 or W m-2]
  real :: rho(5) ! The layer densities [kg m-3]
  real :: drho, hb, g, N2 ! The density jump [kg m-3] and mass [kg m-2] near the bottom, gravity [m s-2] and N2 [s-2]
  integer :: k ! A layer index

  call begin(fx, c, "it_nonbous", [character(len=60) :: 'UTIDE = 0.2', 'BOUSSINESQ = False'], 1600.0, 0.0)
  call check(error, fx%GV%Boussinesq, .false., more="the grid of this program is not Boussinesq")
  allocate(c%SpV(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,5))
  do k=1,5
    rho(k) = 1000.0 + drho_dT * (15.0 - sum(T_steps(2:k))) + 0.8 * 35.0
    c%SpV(:,:,k) = (1.0 / rho(k)) * fx%US%kg_m3_to_R
    ! The layers are 100 m thick, so their mass is the density times the thickness.
    c%h(:,:,k) = rho(k) * dz_m * fx%GV%kg_m2_to_H
  enddo
  allocate(c%tv%SpV_avg(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,5), source=0.0)
  c%tv%SpV_avg(:,:,:) = c%SpV(:,:,:)
  c%tv%valid_SpV_halo = 0
  call run_input(fx, c)
  call get_tke(fx, c, tke)
  g = fx%GV%g_Earth * (fx%US%L_to_m**2 * fx%US%m_to_Z * fx%US%s_to_T**2)
  ! The bottom stratification is the density jumps of the bottom two interfaces over the mass of two layers.
  drho = -drho_dT * (T_steps(5) + T_steps(4))
  hb = 0.5 * (rho(5) + rho(4)) * dz_m + 0.5 * (rho(4) + rho(3)) * dz_m
  N2 = g * drho / hb
  call check_real(error, (c%itide%Nb(fx%G%isc,fx%G%jsc) * fx%US%s_to_T)**2, N2, rel=.true., thr=1.0e-8, &
                  more="N2 in terms of the mass of the layers")
  call check_real(error, c%itide%Rho_bot(fx%G%isc,fx%G%jsc) * fx%US%R_to_kg_m3, rho(5), rel=.true., thr=1.0e-9, &
                  more="near-bottom density of the bottom layer [kg m-3]")
  call check_real(error, tke(fx%G%isc,fx%G%jsc,1) * to_W_m2(fx), &
                  0.5 * kappa_default * 1600.0 * 0.2**2 * rho(5) * sqrt(N2), rel=.true., thr=1.0e-8, &
                  more="energy input with the near-bottom density, 0.5 rho kappa h2 U**2 N [W m-2]")
  deallocate(tke, c%tv%SpV_avg, c%SpV)
  call finish(fx, c)
end subroutine test_nonbous

end module MOM_int_tide_input_tests
