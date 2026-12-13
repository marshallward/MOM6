! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the incremental update of data assimilation, MOM_oda_incupd.
!!
!! The module stores increments to the temperature, salinity and velocities on a vertical grid of its own, and adds
!! a fraction 1/nstep of them, remapped to the model layers, at each of the nstep calls of apply_oda_incupd, where
!! nstep = floor(ODA_INCUPD_NHOURS / DT_THERM + 0.001) - 1, or 1 for direct insertion (ODA_INCUPD_NHOURS = 0).  The
!! tests check that the updates over the window add up to the whole increment, that nothing is applied after it,
!! that the increments are remapped as the piecewise constant overlap of the layers (with the scheme PCM) after
!! the columns of the increment grid are scaled to the thickness of the model column, that the increments found
!! from full fields are the difference of the field and the model state remapped to the grid of the increments, and
!! that salinity is not allowed to go negative.  Inputs are set in MKS units and results are compared in MKS
!! units, so that running the suite with dimensional rescaling tests dimensional consistency.
module MOM_oda_incupd_tests

use MOM_diag_mediator, only : enable_averaging, disable_averaging
use MOM_oda_incupd, only : oda_incupd_CS, initialize_oda_incupd_fixed, initialize_oda_incupd
use MOM_oda_incupd, only : set_up_oda_incupd_field, set_up_oda_incupd_vel_field, calc_oda_increments
use MOM_oda_incupd, only : apply_oda_incupd, oda_incupd_end, init_oda_incupd_diags, output_oda_incupd_inc
use MOM_restart, only : MOM_restart_CS, restart_init, restart_end, set_initialized
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, remove_file, nc_check
use netcdf, only : nf90_open, nf90_close, nf90_inq_varid, nf90_get_var, nf90_inquire_variable, NF90_NOWRITE
use MOM_variables, only : thermo_var_ptrs
use testdrive, only : error_type, new_unittest, unittest_type, to_string

implicit none ; private

public :: collect_tests, collect_diag_tests

real, parameter :: dz_m = 100.0   !< The thickness of the model layers [m]
real, parameter :: dt_s = 600.0   !< The thermodynamic time step of the tests [s]
real, parameter :: tol = 1.0e-12  !< The relative tolerance of comparisons that only differ by rounding [nondim]

!> The data of a test of the incremental update
type :: oda_state
  type(oda_incupd_CS), pointer :: CS => NULL() !< The control structure of the module
  type(MOM_restart_CS), pointer :: restart_CS => NULL() !< The restart control structure
  type(thermo_var_ptrs) :: tv         !< The thermodynamic state, with pointers to T and S
  real, allocatable :: h(:,:,:)       !< The layer thicknesses [H ~> m or kg m-2]
  real, allocatable :: data_h(:,:,:)  !< The layer thicknesses of the increment grid [H ~> m or kg m-2]
  real, allocatable :: T(:,:,:)       !< The potential temperature [C ~> degC]
  real, allocatable :: S(:,:,:)       !< The salinity [S ~> ppt]
  real, allocatable :: u(:,:,:)       !< The zonal velocity [L T-1 ~> m s-1]
  real, allocatable :: v(:,:,:)       !< The meridional velocity [L T-1 ~> m s-1]
  integer :: nzd = 0                  !< The number of layers of the increment grid [nondim]
end type oda_state

contains

!> Collect the tests of the incremental update
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("calls without a control structure are safe", test_unused), &
    new_unittest("the increments of the window add up to the whole", test_window), &
    new_unittest("direct insertion in one step", test_direct), &
    new_unittest("increments are remapped by overlap and scaled to the column", test_remap), &
    new_unittest("increments of full fields", test_full_fields), &
    new_unittest("salinity does not become negative", test_salinity_floor), &
    new_unittest("velocities are not changed without ODA_INCUPD_UV", test_no_uv), &
    new_unittest("restart counter is used if not reset", test_ncount), &
    new_unittest("increments are written to a file", test_output), &
    new_unittest("end of the module", test_end) ]
end subroutine collect_tests

!> Collect the test of the diagnostics of the incremental update
subroutine collect_diag_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("incremental update diagnostics", test_diags) ]
end subroutine collect_diag_tests

!> The fraction of the model layer k, of nz equal layers, that is covered by the layer d of nzd equal layers of a
!! column with the same total thickness [nondim]
real function overlap(k, nz, d, nzd)
  integer, intent(in) :: k   !< The model layer
  integer, intent(in) :: nz  !< The number of model layers
  integer, intent(in) :: d   !< The layer of the increment grid
  integer, intent(in) :: nzd !< The number of layers of the increment grid

  overlap = max(0.0, min(real(k)/real(nz), real(d)/real(nzd)) - max(real(k-1)/real(nz), real(d-1)/real(nzd))) &
            * real(nz)
end function overlap

!> Set up the module, with the model state at the given temperature, salinity and velocities, increment grids of
!! nzd layers whose thicknesses are the given multiple of those of equal layers of the whole model column, and
!! the given extra lines of parameters.
subroutine setup(fx, st, name, nzd, scale_h, lines)
  type(test_fixture_type), intent(inout) :: fx    !< The model setup
  type(oda_state), target, intent(inout) :: st    !< The state to set up
  character(len=*),        intent(in)    :: name  !< The name of the test
  integer,                 intent(in)    :: nzd   !< The number of layers of the increment grid
  real,                    intent(in)    :: scale_h !< The ratio of the column thickness of the increment grid to
                                                  !! that of the model [nondim]
  character(len=*),        intent(in)    :: lines(:) !< Additional parameter lines
  integer :: k ! A layer index

  call test_fixture_init(fx, name, [ character(len=80) :: 'ODA_INCUPD = True', 'DT = 600.0', 'DT_THERM = 600.0', &
                         'ODA_REMAPPING_SCHEME = "PCM"', lines ])
  call restart_init(fx%PF, st%restart_CS)
  associate (G => fx%G, GV => fx%GV, US => fx%US)
    st%nzd = nzd
    allocate(st%h(G%isd:G%ied,G%jsd:G%jed,GV%ke), source=dz_m*GV%m_to_H)
    allocate(st%data_h(G%isd:G%ied,G%jsd:G%jed,nzd), source=scale_h*real(GV%ke)*dz_m/real(nzd)*GV%m_to_H)
    allocate(st%T(G%isd:G%ied,G%jsd:G%jed,GV%ke), st%S(G%isd:G%ied,G%jsd:G%jed,GV%ke))
    allocate(st%u(G%IsdB:G%IedB,G%jsd:G%jed,GV%ke), source=0.0)
    allocate(st%v(G%isd:G%ied,G%JsdB:G%JedB,GV%ke), source=0.0)
    do k=1,GV%ke
      st%T(:,:,k) = (10.0 + real(k)) * US%degC_to_C
      st%S(:,:,k) = (35.0 + 0.1*real(k)) * US%ppt_to_S
      st%u(:,:,k) = 0.1 * real(k) * US%m_s_to_L_T
      st%v(:,:,k) = -0.2 * real(k) * US%m_s_to_L_T
    enddo
    st%tv%T => st%T ; st%tv%S => st%S
    call initialize_oda_incupd_fixed(G, GV, US, st%CS, st%restart_CS)
    call initialize_oda_incupd(G, GV, US, fx%PF, st%CS, st%data_h, nzd, st%restart_CS)
  end associate
end subroutine setup

!> Store increments that are uniform in the horizontal and have the given values (in MKS units) in each layer of
!! the increment grid.
subroutine set_increments(fx, st, dT, dS, du, dv)
  type(test_fixture_type), intent(in)    :: fx !< The model setup
  type(oda_state),         intent(inout) :: st !< The state
  real,                    intent(in)    :: dT(:) !< The temperature increments [degC]
  real,                    intent(in)    :: dS(:) !< The salinity increments [ppt]
  real, optional,          intent(in)    :: du(:) !< The zonal velocity increments [m s-1]
  real, optional,          intent(in)    :: dv(:) !< The meridional velocity increments [m s-1]
  real, allocatable :: a(:,:,:), b(:,:,:) ! Arrays of increments [various]
  integer :: k ! A layer index

  associate (G => fx%G, GV => fx%GV, US => fx%US)
    allocate(a(G%isd:G%ied,G%jsd:G%jed,st%nzd))
    do k=1,st%nzd ; a(:,:,k) = dT(k) * US%degC_to_C ; enddo
    call set_up_oda_incupd_field(a, G, GV, st%CS)
    do k=1,st%nzd ; a(:,:,k) = dS(k) * US%ppt_to_S ; enddo
    call set_up_oda_incupd_field(a, G, GV, st%CS)
    if (present(du) .and. present(dv)) then
      deallocate(a)
      allocate(a(G%IsdB:G%IedB,G%jsd:G%jed,st%nzd), b(G%isd:G%ied,G%JsdB:G%JedB,st%nzd))
      do k=1,st%nzd
        a(:,:,k) = du(k) * US%m_s_to_L_T
        b(:,:,k) = dv(k) * US%m_s_to_L_T
      enddo
      call set_up_oda_incupd_vel_field(a, b, G, GV, st%CS)
    endif
  end associate
end subroutine set_increments

!> Release a test
subroutine teardown(fx, st)
  type(test_fixture_type), intent(inout) :: fx !< The model setup
  type(oda_state),         intent(inout) :: st !< The state

  call oda_incupd_end(st%CS)
  call restart_end(st%restart_CS)
  deallocate(st%h, st%data_h, st%T, st%S, st%u, st%v)
  call test_fixture_end(fx)
end subroutine teardown

!> The largest difference over the columns of the model's temperature, relative to the expected value, from the
!! expected change which is the given fraction of the given profile [MKS] added to the initial state, over
!! the points with the given mask.
real function max_dev(fx, st, field, prof, frac)
  type(test_fixture_type), intent(in) :: fx   !< The model setup
  type(oda_state),         intent(in) :: st   !< The state
  character(len=1),        intent(in) :: field !< The field: T, S, u or v
  real,                    intent(in) :: prof(:) !< The change of each layer of the model for the full increment [MKS]
  real,                    intent(in) :: frac !< The fraction of the increment that has been applied [nondim]
  integer :: i, j, k ! Indices
  real :: want, got, f_init ! The expected and actual values and the initial value in MKS units

  max_dev = 0.0
  do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    select case (field)
      case ('T')
        f_init = (10.0 + real(k)) ; got = st%T(i,j,k) * fx%US%C_to_degC
        want = f_init + merge(frac*prof(k), 0.0, fx%G%mask2dT(i,j) == 1.0)
      case ('S')
        f_init = (35.0 + 0.1*real(k)) ; got = st%S(i,j,k) * fx%US%S_to_ppt
        want = f_init + merge(frac*prof(k), 0.0, fx%G%mask2dT(i,j) == 1.0)
      case ('u')
        f_init = 0.1 * real(k) ; got = st%u(i,j,k) * fx%US%L_T_to_m_s
        want = f_init + merge(frac*prof(k), 0.0, fx%G%mask2dCu(i,j) == 1.0)
      case default
        f_init = -0.2 * real(k) ; got = st%v(i,j,k) * fx%US%L_T_to_m_s
        want = f_init + merge(frac*prof(k), 0.0, fx%G%mask2dCv(i,j) == 1.0)
    end select
    max_dev = max(max_dev, abs(got - want) / (abs(f_init) + abs(prof(k))))
  enddo ; enddo ; enddo
end function max_dev

!> Calls without a control structure do nothing (set_up_oda_incupd_field and set_up_oda_incupd_vel_field are not
!! called, because their array arguments are sized by the control structure and so need it to exist), and
!! the control structure cannot be set twice
subroutine test_unused(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(oda_state), target :: st ! The state
  real :: dt ! The time step [T ~> s]

  call test_fixture_init(fx, "oda_unused", [ character(len=80) :: 'ODA_INCUPD = False', 'DT = 600.0' ])
  call restart_init(fx%PF, st%restart_CS)
  allocate(st%h(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,fx%GV%ke), source=dz_m*fx%GV%m_to_H)
  allocate(st%T(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,fx%GV%ke), source=1.0)
  allocate(st%S(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,fx%GV%ke), source=1.0)
  allocate(st%u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,fx%GV%ke), source=0.0)
  allocate(st%v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,fx%GV%ke), source=0.0)
  st%tv%T => st%T ; st%tv%S => st%S
  allocate(st%data_h(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,2), source=dz_m*fx%GV%m_to_H)
  dt = dt_s * fx%US%s_to_T
  ! With a null control structure these only return.
  call initialize_oda_incupd(fx%G, fx%GV, fx%US, fx%PF, st%CS, st%data_h, 2, st%restart_CS)
  call calc_oda_increments(st%h, st%tv, st%u, st%v, fx%G, fx%GV, fx%US, st%CS)
  call apply_oda_incupd(st%h, st%tv, st%u, st%v, dt, fx%G, fx%GV, fx%US, st%CS)
  call init_oda_incupd_diags(fx%Time, fx%G, fx%GV, fx%diag, st%CS, fx%US)
  call oda_incupd_end(st%CS)
  call check(error, .not.associated(st%CS), more="no control structure without ODA_INCUPD")
  call check_real(error, maxval(abs(st%T - 1.0)), 0.0, thr=0.0, more="the state is unchanged without a module")
  ! With the module off the control structure exists but the parameters are not read.
  call initialize_oda_incupd_fixed(fx%G, fx%GV, fx%US, st%CS, st%restart_CS)
  call check(error, associated(st%CS), more="the fixed initialization allocates the control structure")
  call initialize_oda_incupd_fixed(fx%G, fx%GV, fx%US, st%CS, st%restart_CS)
  call initialize_oda_incupd(fx%G, fx%GV, fx%US, fx%PF, st%CS, st%data_h, 2, st%restart_CS)
  call teardown(fx, st)
end subroutine test_unused

!> A window of one hour with a time step of ten minutes has five updates of a fifth of the increment, and no
!! updates after them.
subroutine test_window(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(oda_state), target :: st ! The state
  real, allocatable :: pt(:), ps(:), pu(:), pv(:) ! The changes by the full increments in the model layers [MKS]
  integer :: n, nk
  real :: dt ! The time step [T ~> s]
  character(len=40) :: label

  call setup(fx, st, "oda_window", 3, 1.0, [ character(len=80) :: 'ODA_INCUPD_NHOURS = 1.0' ])
  nk = fx%GV%ke
  call set_increments(fx, st, [0.5, -0.25, 1.0], [0.1, 0.2, -0.3], [0.01, 0.02, 0.03], [-0.01, 0.0, 0.04])
  allocate(pt(nk), ps(nk), pu(nk), pv(nk))
  call layer_means(nk, 3, [0.5, -0.25, 1.0], pt)
  call layer_means(nk, 3, [0.1, 0.2, -0.3], ps)
  call layer_means(nk, 3, [0.01, 0.02, 0.03], pu)
  call layer_means(nk, 3, [-0.01, 0.0, 0.04], pv)
  dt = dt_s * fx%US%s_to_T
  do n=1,8
    call apply_oda_incupd(st%h, st%tv, st%u, st%v, dt, fx%G, fx%GV, fx%US, st%CS)
    write(label, '("after call ",i0)') n
    call check_real(error, max_dev(fx, st, 'T', pt, real(min(n,5))/5.0), 0.0, thr=tol, &
                    more="temperature has min(n,5)/5 of the increment, "//trim(label))
    call check_real(error, max_dev(fx, st, 'S', ps, real(min(n,5))/5.0), 0.0, thr=tol, &
                    more="salinity has min(n,5)/5 of the increment, "//trim(label))
    call check_real(error, max_dev(fx, st, 'u', pu, real(min(n,5))/5.0), 0.0, thr=tol, &
                    more="zonal velocity has min(n,5)/5 of the increment, "//trim(label))
    call check_real(error, max_dev(fx, st, 'v', pv, real(min(n,5))/5.0), 0.0, thr=tol, &
                    more="meridional velocity has min(n,5)/5 of the increment, "//trim(label))
  enddo
  call teardown(fx, st)
end subroutine test_window

!> The mean of the piecewise constant profile of nzd equal layers with the values vals over each of the nz equal
!! model layers [same units as vals]
subroutine layer_means(nz, nzd, vals, means)
  integer, intent(in)  :: nz       !< The number of model layers
  integer, intent(in)  :: nzd      !< The number of layers of the increment grid
  real,    intent(in)  :: vals(:)  !< The values of the layers of the increment grid [various]
  real,    intent(out) :: means(:) !< The values of the model layers [various]
  integer :: k, d ! Layer indices

  means(:) = 0.0
  do k=1,nz ; do d=1,nzd
    means(k) = means(k) + overlap(k, nz, d, nzd) * vals(d)
  enddo ; enddo
end subroutine layer_means

!> With ODA_INCUPD_NHOURS of zero the whole increment is added in the first call, and no more after it.
subroutine test_direct(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(oda_state), target :: st ! The state
  real, allocatable :: pt(:), ps(:) ! The changes by the full increments in the model layers [MKS]
  integer :: n, nk
  real :: dt ! The time step [T ~> s]

  call setup(fx, st, "oda_direct", 2, 1.0, [ character(len=80) :: 'ODA_INCUPD_NHOURS = 0.0', &
                                            'ODA_INCUPD_UV = False' ])
  nk = fx%GV%ke
  call set_increments(fx, st, [0.5, -0.25], [0.1, 0.2])
  allocate(pt(nk), ps(nk))
  call layer_means(nk, 2, [0.5, -0.25], pt)
  call layer_means(nk, 2, [0.1, 0.2], ps)
  dt = dt_s * fx%US%s_to_T
  do n=1,3
    call apply_oda_incupd(st%h, st%tv, st%u, st%v, dt, fx%G, fx%GV, fx%US, st%CS)
    call check_real(error, max_dev(fx, st, 'T', pt, 1.0), 0.0, thr=tol, &
                    more="temperature has the whole increment once, call "//char(48+n))
    call check_real(error, max_dev(fx, st, 'S', ps, 1.0), 0.0, thr=tol, &
                    more="salinity has the whole increment once, call "//char(48+n))
  enddo
  call teardown(fx, st)
end subroutine test_direct

!> An increment grid of two layers with a column thicker than the model's is scaled to the model column, and the
!! increment of each model layer is the overlap-weighted mean of the increments of the layers it overlaps.
subroutine test_remap(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(oda_state), target :: st ! The state
  real, allocatable :: pt(:), ps(:) ! The changes by the full increments in the model layers [MKS]
  integer :: nk, q
  real :: dt ! The time step [T ~> s]
  real, parameter :: scales(2) = [1.0, 1.2] ! The ratios of the thickness of the increment grids to the model's

  do q=1,2
    call setup(fx, st, "oda_remap", 2, scales(q), [ character(len=80) :: 'ODA_INCUPD_NHOURS = 0.0', &
                                                  'ODA_INCUPD_UV = False' ])
    nk = fx%GV%ke
    call set_increments(fx, st, [2.0, -1.0], [0.4, 0.1])
    allocate(pt(nk), ps(nk))
    call layer_means(nk, 2, [2.0, -1.0], pt)
    call layer_means(nk, 2, [0.4, 0.1], ps)
    dt = dt_s * fx%US%s_to_T
    call apply_oda_incupd(st%h, st%tv, st%u, st%v, dt, fx%G, fx%GV, fx%US, st%CS)
    call check_real(error, max_dev(fx, st, 'T', pt, 1.0), 0.0, thr=tol, &
                    more="temperature increments are the overlap-weighted means, scale "//char(48+q))
    call check_real(error, max_dev(fx, st, 'S', ps, 1.0), 0.0, thr=tol, &
                    more="salinity increments are the overlap-weighted means, scale "//char(48+q))
    deallocate(pt, ps)
    call teardown(fx, st)
  enddo
end subroutine test_remap

!> The increments found from full fields on a grid of two layers are the full fields less the model state remapped
!! to that grid, for the temperature, salinity and velocities, and adding all of them over the window of the
!! update gives the full fields on that grid.
subroutine test_full_fields(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(oda_state), target :: st ! The state
  real, allocatable :: pt(:), ps(:), pu(:), pv(:) ! The changes from the model to the full fields in the model layers
  real, allocatable :: mt(:), ms(:), mu(:), mv(:) ! The initial state averaged on the increment grid [MKS]
  real, allocatable :: ft(:), fs(:), fu(:), fv(:) ! The full fields on the increment grid [MKS]
  integer :: n, nk, d, k
  real :: dt ! The time step [T ~> s]

  call setup(fx, st, "oda_full", 2, 1.2, [ character(len=80) :: 'ODA_INCUPD_NHOURS = 1.0' ])
  nk = fx%GV%ke
  allocate(mt(2), ms(2), mu(2), mv(2), pt(nk), ps(nk), pu(nk), pv(nk))
  ! The model state remapped to a grid of two layers is its mean over the layers of the grid.
  mt(:) = 0.0 ; ms(:) = 0.0 ; mu(:) = 0.0 ; mv(:) = 0.0
  do d=1,2 ; do k=1,nk
    mt(d) = mt(d) + overlap(k, nk, d, 2) * (10.0 + real(k)) / real(nk) * 2.0
    ms(d) = ms(d) + overlap(k, nk, d, 2) * (35.0 + 0.1*real(k)) / real(nk) * 2.0
    mu(d) = mu(d) + overlap(k, nk, d, 2) * 0.1 * real(k) / real(nk) * 2.0
    mv(d) = mv(d) - overlap(k, nk, d, 2) * 0.2 * real(k) / real(nk) * 2.0
  enddo ; enddo
  ft = [20.0, 12.0] ; fs = [34.0, 35.5] ; fu = [0.5, -0.5] ; fv = [0.25, 0.75]
  call set_increments(fx, st, ft, fs, fu, fv)
  call calc_oda_increments(st%h, st%tv, st%u, st%v, fx%G, fx%GV, fx%US, st%CS)
  ! The increments now on the increment grid are ft-mt, which are then remapped to the model layers.
  call layer_means(nk, 2, ft - mt, pt)
  call layer_means(nk, 2, fs - ms, ps)
  call layer_means(nk, 2, fu - mu, pu)
  call layer_means(nk, 2, fv - mv, pv)
  dt = dt_s * fx%US%s_to_T
  do n=1,5
    call apply_oda_incupd(st%h, st%tv, st%u, st%v, dt, fx%G, fx%GV, fx%US, st%CS)
  enddo
  call check_real(error, max_dev(fx, st, 'T', pt, 1.0), 0.0, thr=tol, &
                  more="five updates of the increments of full temperature add the whole increment")
  call check_real(error, max_dev(fx, st, 'S', ps, 1.0), 0.0, thr=tol, &
                  more="five updates of the increments of full salinity add the whole increment")
  call check_real(error, max_dev(fx, st, 'u', pu, 1.0), 0.0, thr=tol, &
                  more="five updates of the increments of full zonal velocity add the whole increment")
  call check_real(error, max_dev(fx, st, 'v', pv, 1.0), 0.0, thr=tol, &
                  more="five updates of the increments of full meridional velocity add the whole increment")
  ! A model with a single layer of the increment grid has uniform temperature after adding full-field increments.
  call teardown(fx, st)
end subroutine test_full_fields

!> A salinity increment that would make the salinity negative sets it to zero
subroutine test_salinity_floor(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(oda_state), target :: st ! The state
  real :: dt ! The time step [T ~> s]

  call setup(fx, st, "oda_floor", 1, 1.0, [ character(len=80) :: 'ODA_INCUPD_NHOURS = 0.0', &
                                          'ODA_INCUPD_UV = False' ])
  call set_increments(fx, st, [0.0], [-40.0])
  dt = dt_s * fx%US%s_to_T
  call apply_oda_incupd(st%h, st%tv, st%u, st%v, dt, fx%G, fx%GV, fx%US, st%CS)
  call check_real(error, maxval(abs(st%S(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:))), 0.0, thr=0.0, &
                  more="salinity is limited to zero")
  call teardown(fx, st)
end subroutine test_salinity_floor

!> Velocities are not changed when ODA_INCUPD_UV is false
subroutine test_no_uv(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(oda_state), target :: st ! The state
  real, allocatable :: u0(:,:,:) ! The initial zonal velocity [L T-1 ~> m s-1]
  real :: dt ! The time step [T ~> s]

  call setup(fx, st, "oda_no_uv", 1, 1.0, [ character(len=80) :: 'ODA_INCUPD_NHOURS = 0.0', &
                                          'ODA_INCUPD_UV = False' ])
  u0 = st%u
  call set_increments(fx, st, [1.0], [0.1])
  dt = dt_s * fx%US%s_to_T
  call apply_oda_incupd(st%h, st%tv, st%u, st%v, dt, fx%G, fx%GV, fx%US, st%CS)
  call check_real(error, maxval(abs(st%u - u0)), 0.0, thr=0.0, more="the zonal velocity is not changed")
  call check(error, maxval(abs(st%T(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,1) - &
                           (11.0 + 1.0) * fx%US%degC_to_C)) < 1.0e-9, more="the temperature is changed")
  call teardown(fx, st)
end subroutine test_no_uv

!> With ODA_INCUPD_RESET_NCOUNT false and the counter marked as read from a restart, initializing the module again
!! keeps the number of updates already done, so a window of five updates (ODA_INCUPD_NHOURS of one hour with a
!! time step of ten minutes) that has had three updates only has two more.  With the counter reset, the second
!! initialization starts the window again and three more updates follow, so six fifths are applied in all.
subroutine test_ncount(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(oda_state), target :: st ! The state
  real, allocatable :: pt(:), ps(:) ! The changes by the full increments in the model layers [MKS]
  character(len=40) :: reset_line ! The parameter line for the reset of the counter
  real :: dt ! The time step [T ~> s]
  real :: frac ! The fraction of the increment that is expected to be applied [nondim]
  integer :: nk, n, q

  do q=1,2
    reset_line = merge('ODA_INCUPD_RESET_NCOUNT = True ', 'ODA_INCUPD_RESET_NCOUNT = False', q==2)
    call setup(fx, st, "oda_ncount", 1, 1.0, [ character(len=80) :: 'ODA_INCUPD_NHOURS = 1.0', &
                                              'ODA_INCUPD_UV = False', reset_line ])
    nk = fx%GV%ke
    call set_increments(fx, st, [5.0], [0.0])
    dt = dt_s * fx%US%s_to_T
    do n=1,3
      call apply_oda_incupd(st%h, st%tv, st%u, st%v, dt, fx%G, fx%GV, fx%US, st%CS)
    enddo
    ! Initialize the module again, with the counter now marked as read from a restart.
    call set_initialized("oda_incupd_ncount", st%restart_CS)
    call initialize_oda_incupd(fx%G, fx%GV, fx%US, fx%PF, st%CS, st%data_h, 1, st%restart_CS)
    do n=1,3
      call apply_oda_incupd(st%h, st%tv, st%u, st%v, dt, fx%G, fx%GV, fx%US, st%CS)
    enddo
    allocate(pt(nk), ps(nk))
    pt(:) = 5.0 ; ps(:) = 0.0
    frac = merge(6.0, 5.0, q==2) / 5.0
    if (q==2) then
      call check_real(error, max_dev(fx, st, 'T', pt, frac), 0.0, thr=tol, &
                      more="a reset counter restarts the window of updates: six fifths of the increment")
    else
      call check_real(error, max_dev(fx, st, 'T', pt, frac), 0.0, thr=tol, &
                      more="the counter from a restart limits the window: the whole increment")
    endif
    deallocate(pt, ps)
    call teardown(fx, st)
  enddo
end subroutine test_ncount

!> The increments are written to the file named by ODA_INCUPD_OUTPUT_FILE, which is removed at the start and the
!! end, and are read back from it.  The increment grid must have the same number of layers as the model for the
!! layer axis of the file.
subroutine test_output(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(oda_state), target :: st ! The state
  character(len=*), parameter :: fname = "oda_incupd_test_inc.nc" ! The name of the file
  real, allocatable :: val(:) ! The values of the increments in one column of the file [degC] or [ppt]
  real :: inc_exp ! The expected increment [degC] or [ppt]
  integer :: ncid, vid, nk, k, nd, q
  integer :: dimids(4)
  character(len=5) :: vname(2) = [ character(len=5) :: "T_inc", "S_inc" ]

  call remove_file(fname)
  call setup(fx, st, "oda_output", 5, 1.0, [ character(len=80) :: 'ODA_INCUPD_NHOURS = 1.0', &
                                           'ODA_INCUPD_OUTPUT_FILE = "oda_incupd_test_inc"' ])
  nk = fx%GV%ke
  call set_increments(fx, st, [(0.1*real(k), k=1,5)], [(0.01*real(k), k=1,5)], &
                      [(0.01*real(k), k=1,5)], [(-0.01*real(k), k=1,5)])
  call check(error, nk == 5, more="the model has the five layers of the increments")
  call output_oda_incupd_inc(fx%Time, fx%G, fx%GV, fx%PF, st%CS, fx%US)
  allocate(val(nk))
  call nc_check(nf90_open(fname, NF90_NOWRITE, ncid), "opening "//fname)
  do q=1,2
    call nc_check(nf90_inq_varid(ncid, trim(vname(q)), vid), "finding "//trim(vname(q)))
    call nc_check(nf90_inquire_variable(ncid, vid, ndims=nd, dimids=dimids), "inquiring "//trim(vname(q)))
    ! The first point of the file is a point of the first PE, and the first column is read from it.
    if (nd == 4) then
      call nc_check(nf90_get_var(ncid, vid, val, start=[1,1,1,1], count=[1,1,nk,1]), "reading "//trim(vname(q)))
    else
      call nc_check(nf90_get_var(ncid, vid, val, start=[1,1,1], count=[1,1,nk]), "reading "//trim(vname(q)))
    endif
    do k=1,nk
      inc_exp = merge(0.1, 0.01, q==1) * real(k)
      call check_real(error, val(k), inc_exp, thr=1.0e-12, &
                      more=trim(vname(q))//" written to the increments file matches the increment of layer "// &
                           to_string(k))
    enddo
  enddo
  call nc_check(nf90_close(ncid), "closing "//fname)
  call remove_file(fname)
  call teardown(fx, st)
end subroutine test_output

!> The module can be ended, and ending it twice is safe
subroutine test_end(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(oda_state), target :: st ! The state

  call setup(fx, st, "oda_end", 1, 1.0, [ character(len=80) :: 'ODA_INCUPD_NHOURS = 1.0' ])
  call set_increments(fx, st, [1.0], [0.1])
  call oda_incupd_end(st%CS)
  call check(error, .not.associated(st%CS), more="the control structure is deallocated")
  call oda_incupd_end(st%CS)
  call teardown(fx, st)
end subroutine test_end

!> The diagnostics of the increments are posted without changing the update.  The driver requests all of them.
subroutine test_diags(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(oda_state), target :: st ! The state
  real, allocatable :: T0(:,:,:) ! The temperature after a step without the diagnostics [C ~> degC]
  real :: dt ! The time step [T ~> s]

  call setup(fx, st, "oda_diags", 2, 1.0, [ character(len=80) :: 'ODA_INCUPD_NHOURS = 1.0' ])
  call init_oda_incupd_diags(fx%Time, fx%G, fx%GV, fx%diag, st%CS, fx%US)
  call set_increments(fx, st, [0.5, -0.25], [0.1, 0.2], [0.01, 0.02], [-0.01, 0.0])
  dt = dt_s * fx%US%s_to_T
  call enable_averaging(dt, fx%Time, fx%diag)
  call apply_oda_incupd(st%h, st%tv, st%u, st%v, dt, fx%G, fx%GV, fx%US, st%CS)
  call disable_averaging(fx%diag)
  T0 = st%T
  ! The update is the same fifth of the increment as without diagnostics.
  call check_real(error, maxval(abs(T0(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,1) * fx%US%C_to_degC - 11.1)), &
                  0.0, thr=1.0e-9, more="the first update is a fifth of the increment with diagnostics")
  call teardown(fx, st)
end subroutine test_diags

end module MOM_oda_incupd_tests
