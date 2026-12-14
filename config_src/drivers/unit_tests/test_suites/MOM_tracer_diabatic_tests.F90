! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the vertical diffusion and sinking of tracers (tracer_vertdiff, tracer_vertdiff_Eulerian) and of the
!! application of the surface boundary fluxes of fresh water to tracers (applyTracerBoundaryFluxesInOut).
!!
!! The tests run on the shared grid of the test fixture, with columns of five layers of different thicknesses and
!! tracer concentrations that vary between layers and columns.  The implicit solution of the vertical diffusion
!! is compared with a dense solution of the same linear system, which is built from the documented balance of each
!! layer, (h_k + e_k + e_{k+1}) T_k - e_k T_{k-1} - e_{k+1} T_{k+1} = h_k T_k(old), where e_K is the mixing
!! across interface K.  Sinking adds an upwind transport that is implicit as well, with the sinking distance
!! s_K = min(s, s_{K+1} + h_k) at interface K, and so a term s_{K+1} T_k - s_K T_{k-1} in the balance of layer k.
!! Conservation, the maximum principle, the response to surface and bottom fluxes and two-layer closed forms are
!! also checked.  The boundary fluxes are checked against hand calculations of the dilution or concentration of
!! the surface layer by precipitation and evaporation, and of the distribution of evaporation over thin layers.
!! Inputs are set in MKS units and converted to model units, and results are converted back to MKS units, so
!! that running the suite with dimensional rescaling tests dimensional consistency.
module MOM_tracer_diabatic_tests

use MOM_forcing_type, only : forcing
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, check_real_array
use MOM_tracer_diabatic, only : tracer_vertdiff, tracer_vertdiff_Eulerian, applyTracerBoundaryFluxesInOut
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, collect_single_layer_tests, solve_dense

real, parameter :: h0_m(5) = [100.0, 60.0, 150.0, 40.0, 200.0] !< The thicknesses of the layers of the first column [m]
real, parameter :: e0_m(2:5) = [3.0, 1.0, 5.0, 2.0] !< The mixing across interfaces 2 to 5 in the first column [m]
real, parameter :: tr0(5) = [10.0, 4.0, 7.0, 1.0, 9.0] !< The concentrations in the first column [conc]
real, parameter :: dt_s = 1200.0 !< The time step [s]

contains

!> Collect the tests of the tracer diabatic routines
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("uniform tracer is unchanged by vertical diffusion", test_uniform), &
    new_unittest("vertical diffusion agrees with the implicit solution and conserves content", test_vertdiff), &
    new_unittest("vertical diffusion of two layers agrees with the closed form", test_two_layers), &
    new_unittest("vertical diffusion obeys the maximum principle and reduces variance", test_variance), &
    new_unittest("surface and bottom fluxes change the content by flux times time", test_fluxes), &
    new_unittest("sinking is an implicit upwind transport", test_sinking), &
    new_unittest("sinking into a bottom reservoir conserves content", test_reservoir), &
    new_unittest("Eulerian mixing agrees with the entrainment form", test_eulerian), &
    new_unittest("land columns are not changed", test_land), &
    new_unittest("precipitation dilutes the surface layer", test_dilution), &
    new_unittest("evaporation concentrates the surface layer", test_evaporation), &
    new_unittest("evaporation is applied to deeper layers when the surface layer is thin", test_thin_layers), &
    new_unittest("evaporation is limited by the CFL fraction", test_cfl_limit), &
    new_unittest("boundary fluxes can leave the thicknesses unchanged or be absent", test_update_h), &
    new_unittest("evaporation of more than the column grounds out", test_grounding) ]
end subroutine collect_tests

!> Collect the test of a column with a single layer, which has to be run by a driver with one layer
subroutine collect_single_layer_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("a single layer is left unchanged", test_single_layer) ]
end subroutine collect_single_layer_tests

! ----------------------------------------------------------------------------------------------------------------
!  Helpers
! ----------------------------------------------------------------------------------------------------------------

!> Solve the dense linear system A x = b by Gaussian elimination with partial pivoting
function solve_dense(A_in, b_in) result(x)
  real, intent(in) :: A_in(:,:) !< The matrix, of size n x n [A]
  real, intent(in) :: b_in(:)   !< The right hand side, of length n [B]
  real :: x(size(b_in)) !< The solution [B A-1]
  ! Local variables
  real :: A(size(b_in),size(b_in)) ! A work copy of the matrix [A]
  real :: b(size(b_in)) ! A work copy of the right hand side [B]
  real :: row(size(b_in)) ! A row of the matrix that is being swapped [A]
  real :: f, tmp ! The factor for eliminating a row [nondim] and a swapped element of b [B]
  integer :: n, i, j, p

  n = size(b_in) ; A(:,:) = A_in(:,:) ; b(:) = b_in(:)
  do j=1,n
    p = j
    do i=j+1,n ; if (abs(A(i,j)) > abs(A(p,j))) p = i ; enddo
    row(:) = A(j,:) ; A(j,:) = A(p,:) ; A(p,:) = row(:)
    tmp = b(j) ; b(j) = b(p) ; b(p) = tmp
    do i=j+1,n
      f = A(i,j) / A(j,j)
      A(i,:) = A(i,:) - f * A(j,:) ; b(i) = b(i) - f * b(j)
    enddo
  enddo
  do i=n,1,-1
    x(i) = b(i)
    do j=i+1,n ; x(i) = x(i) - A(i,j) * x(j) ; enddo
    x(i) = x(i) / A(i,i)
  enddo
end function solve_dense

!> The layer thicknesses, mixing and tracer concentrations of the columns in model units.  The thicknesses and the
!! mixing of column (i,j) are those of the first column times 1 + 0.1 (i - isc) + 0.05 (j - jsc), and the tracer
!! is tr0 + 0.5 (i - isc) - 0.25 (j - jsc).  The mixing is the same across an interface for the layers on both
!! sides, ea(k) = eb(k-1), as it has to be for the content of a column to be conserved.
subroutine set_columns(fx, h, tr, ea, eb)
  type(test_fixture_type), intent(in)  :: fx !< The model setup
  real, allocatable,       intent(out) :: h(:,:,:)  !< The layer thicknesses [H ~> m or kg m-2]
  real, allocatable,       intent(out) :: tr(:,:,:) !< The tracer concentrations [conc]
  real, allocatable,       intent(out) :: ea(:,:,:) !< The mixing with the layer above [H ~> m or kg m-2]
  real, allocatable,       intent(out) :: eb(:,:,:) !< The mixing with the layer below [H ~> m or kg m-2]
  ! Local variables
  real :: sc ! The factor that varies the columns [nondim]
  integer :: i, j, k, nz

  nz = fx%GV%ke
  allocate(h(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, nz), source=0.0)
  allocate(tr(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, nz), source=0.0)
  allocate(ea(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, nz), source=0.0)
  allocate(eb(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, nz), source=0.0)
  do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    sc = 1.0 + 0.1*real(i-fx%G%isc) + 0.05*real(j-fx%G%jsc)
    do k=1,nz
      h(i,j,k) = (sc * h0_m(k)) * fx%GV%m_to_H
      tr(i,j,k) = tr0(k) + 0.5*real(i-fx%G%isc) - 0.25*real(j-fx%G%jsc)
      if (k > 1) ea(i,j,k) = (sc * e0_m(k)) * fx%GV%m_to_H
      if (k < nz) eb(i,j,k) = (sc * e0_m(k+1)) * fx%GV%m_to_H
    enddo
  enddo ; enddo
end subroutine set_columns

!> The tracer concentrations of a column after an implicit step in which the balance of layer k is
!! (h_k + s_{k+1} + e_k + e_{k+1}) T_k - (s_k + e_k) T_{k-1} - e_{k+1} T_{k+1} = h_k T_k(old) + the sources.
function column_solution(h, tr, e, sink, src_top, src_bot) result(tr_new)
  real, intent(in) :: h(:)    !< The layer thicknesses [H ~> m or kg m-2]
  real, intent(in) :: tr(:)   !< The concentrations before the step [conc]
  real, intent(in) :: e(:)    !< The mixing across the interfaces, of which e(1) and e(n+1) are not used
                              !! [H ~> m or kg m-2]
  real, intent(in) :: sink(:) !< The sinking distances at the interfaces, of which sink(1) is not used
                              !! [H ~> m or kg m-2]
  real, intent(in) :: src_top !< The time-integrated source of the tracer in the top layer [conc H ~> conc m]
  real, intent(in) :: src_bot !< The time-integrated source of the tracer in the bottom layer [conc H ~> conc m]
  real :: tr_new(size(h)) !< The concentrations after the step [conc]
  ! Local variables
  real :: A(size(h),size(h)) ! The matrix of the balances of the layers [H ~> m or kg m-2]
  real :: b(size(h)) ! The right hand sides of the balances [conc H ~> conc m]
  integer :: k, n

  n = size(h) ; A(:,:) = 0.0
  do k=1,n
    A(k,k) = h(k) + sink(k+1) + (e(k) + e(k+1))
    if (k == 1) A(k,k) = h(k) + sink(k+1) + e(k+1)
    if (k == n) A(k,k) = h(k) + sink(k+1) + e(k)
    if (k > 1) A(k,k-1) = -(sink(k) + e(k))
    if (k < n) A(k,k+1) = -e(k+1)
    b(k) = h(k) * tr(k)
  enddo
  b(1) = b(1) + src_top ; b(n) = b(n) + src_bot
  tr_new = solve_dense(A, b)
end function column_solution

!> The sinking distances at the interfaces of a column, s_K = min(s, s_{K+1} + h_k), which keep the characteristics
!! of the sinking from crossing, with no sinking out of the bottom or, if reservoir is true, a full sinking distance
!! out of the bottom
function sink_distances(h, s, reservoir) result(sink)
  real,    intent(in) :: h(:)      !< The layer thicknesses [H ~> m or kg m-2]
  real,    intent(in) :: s         !< The distance that the tracer sinks in a time step [H ~> m or kg m-2]
  logical, intent(in) :: reservoir !< True if there is a bottom reservoir for the tracer
  real :: sink(size(h)+1) !< The sinking distances at the interfaces [H ~> m or kg m-2]
  integer :: k, n

  n = size(h) ; sink(1) = 0.0
  sink(n+1) = 0.0 ; if (reservoir) sink(n+1) = s
  if (reservoir) then
    sink(2:n) = s
  else
    do k=n,2,-1 ; sink(k) = min(s, sink(k+1) + h(k)) ; enddo
  endif
end function sink_distances

!> The interface mixing of a column, from the mixing with the layer above, e_K = ea(k=K), with e(1) = e(n+1) = 0
function interface_mixing(ea) result(e)
  real, intent(in) :: ea(:) !< The mixing with the layer above [H ~> m or kg m-2]
  real :: e(size(ea)+1) !< The mixing across the interfaces [H ~> m or kg m-2]

  e(1) = 0.0 ; e(2:size(ea)) = ea(2:size(ea)) ; e(size(ea)+1) = 0.0
end function interface_mixing

!> The content of tracer in a column in MKS units, in conc m (Boussinesq) or conc kg m-2
real function content(fx, h, tr, i, j)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  real,                    intent(in) :: h(:,:,:)  !< The layer thicknesses [H ~> m or kg m-2]
  real,                    intent(in) :: tr(:,:,:) !< The tracer concentrations [conc]
  integer,                 intent(in) :: i !< The i-index of the column, in the arrays of the grid
  integer,                 intent(in) :: j !< The j-index of the column, in the arrays of the grid
  integer :: k, i0, j0

  i0 = fx%G%isd - 1 ; j0 = fx%G%jsd - 1
  content = 0.0
  do k=1,size(h,3) ; content = content + (h(i-i0,j-j0,k) * tr(i-i0,j-j0,k)) * fx%GV%H_to_MKS ; enddo
end function content

!> The density used to convert a mass flux to a thickness flux [kg m-3] in Boussinesq mode or 1 [nondim] otherwise,
!! so that a flux F [conc kg m-2 s-1] for a time dt adds F dt / rho_ref of content [conc m or conc kg m-2]
real function rho_ref(fx)
  type(test_fixture_type), intent(in) :: fx !< The model setup

  rho_ref = 1.0
  if (fx%GV%Boussinesq) rho_ref = fx%GV%Rho0 * fx%US%R_to_kg_m3
end function rho_ref

!> Check the tracers of all columns against a column solution computed with the given inputs
subroutine check_columns(error, fx, h, tr_old, tr_new, ea, sink_in, src_top, src_bot, label)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  type(test_fixture_type),       intent(in)    :: fx    !< The model setup
  real,                          intent(in)    :: h(:,:,:)      !< The layer thicknesses [H ~> m or kg m-2]
  real,                          intent(in)    :: tr_old(:,:,:) !< The concentrations before the step [conc]
  real,                          intent(in)    :: tr_new(:,:,:) !< The concentrations after the step [conc]
  real,                          intent(in)    :: ea(:,:,:)     !< The mixing with the layer above
                                                                !! [H ~> m or kg m-2]
  real,                          intent(in)    :: sink_in       !< The sinking distance in a step, or a negative
                                                                !! number for no sinking [H ~> m or kg m-2]
  real,                          intent(in)    :: src_top(:,:)  !< The time-integrated surface source
                                                                !! [conc H ~> conc m]
  real,                          intent(in)    :: src_bot(:,:)  !< The time-integrated bottom source
                                                                !! [conc H ~> conc m]
  character(len=*),              intent(in)    :: label         !< A description of the case
  ! Local variables
  real :: sink(size(h,3)+1) ! The sinking distances at the interfaces [H ~> m or kg m-2]
  real :: e(size(h,3)+1) ! The mixing across the interfaces [H ~> m or kg m-2]
  real :: expect(size(h,3)) ! The expected concentrations [conc]
  integer :: i, j, i0, j0

  i0 = fx%G%isd - 1 ; j0 = fx%G%jsd - 1
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    sink(:) = 0.0
    if (sink_in >= 0.0) sink(:) = sink_distances(h(i-i0,j-j0,:), sink_in, .false.)
    e = interface_mixing(ea(i-i0,j-j0,:))
    expect = column_solution(h(i-i0,j-j0,:), tr_old(i-i0,j-j0,:), e, sink, src_top(i-i0,j-j0), src_bot(i-i0,j-j0))
    call check_real_array(error, tr_new(i-i0,j-j0,:), expect, thr=1.0e-10, more=label)
  enddo ; enddo
end subroutine check_columns

! ----------------------------------------------------------------------------------------------------------------
!  Vertical diffusion and sinking
! ----------------------------------------------------------------------------------------------------------------

!> A uniform tracer is not changed by mixing
subroutine test_uniform(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  real, allocatable :: h(:,:,:), tr(:,:,:), ea(:,:,:), eb(:,:,:) ! The state [H ~> m or kg m-2] and [conc]
  integer :: i, j, k, i0, j0

  call test_fixture_init(fx, "tracer_uniform")
  call set_columns(fx, h, tr, ea, eb)
  tr(:,:,:) = 3.5
  call tracer_vertdiff(h, ea, eb, dt_s*fx%US%s_to_T, tr, fx%G, fx%GV)
  i0 = fx%G%isd - 1 ; j0 = fx%G%jsd - 1
  do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real(error, tr(i-i0,j-j0,k), 3.5, thr=1.0e-13, more="uniform tracer is unchanged by mixing")
  enddo ; enddo ; enddo
  call test_fixture_end(fx)
end subroutine test_uniform

!> Vertical diffusion agrees with the solution of the implicit equations and conserves the content of the column
subroutine test_vertdiff(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  real, allocatable :: h(:,:,:), tr(:,:,:), tr_old(:,:,:), ea(:,:,:), eb(:,:,:) ! The state [H ~> m or kg m-2], [conc]
  real, allocatable :: zero(:,:) ! No sources [conc H ~> conc m]
  integer :: i, j

  call test_fixture_init(fx, "tracer_vertdiff")
  call set_columns(fx, h, tr, ea, eb)
  allocate(zero(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.0)
  allocate(tr_old, source=tr)
  call tracer_vertdiff(h, ea, eb, dt_s*fx%US%s_to_T, tr, fx%G, fx%GV)
  call check_columns(error, fx, h, tr_old, tr, ea, -1.0, zero, zero, "mixing agrees with the implicit solution")
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real(error, content(fx, h, tr, i, j), content(fx, h, tr_old, i, j), thr=1.0e-12, rel=.true., &
                    more="mixing conserves the content of the column")
  enddo ; enddo
  call test_fixture_end(fx)
end subroutine test_vertdiff

!> With only the first two layers coupled by mixing e, the new concentrations are, by Cramer's rule,
!! T1 = (h1 (h2 + e) T1o + e h2 T2o) / D and T2 = (h2 (h1 + e) T2o + e h1 T1o) / D with D = h1 h2 + e (h1 + h2).
subroutine test_two_layers(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  real, allocatable :: h(:,:,:), tr(:,:,:), tr_old(:,:,:), ea(:,:,:), eb(:,:,:) ! The state [H ~> m or kg m-2], [conc]
  real :: h1, h2, e, den ! The thicknesses, mixing and determinant [H ~> m or kg m-2] and [H2 ~> m2 or kg2 m-4]
  integer :: i, j, k, i0, j0

  call test_fixture_init(fx, "tracer_two_layers")
  call set_columns(fx, h, tr, ea, eb)
  ea(:,:,3:) = 0.0 ; eb(:,:,2:) = 0.0
  allocate(tr_old, source=tr)
  call tracer_vertdiff(h, ea, eb, dt_s*fx%US%s_to_T, tr, fx%G, fx%GV)
  i0 = fx%G%isd - 1 ; j0 = fx%G%jsd - 1
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    h1 = h(i-i0,j-j0,1) ; h2 = h(i-i0,j-j0,2) ; e = ea(i-i0,j-j0,2)
    den = h1*h2 + e*(h1 + h2)
    call check_real(error, tr(i-i0,j-j0,1), (h1*(h2+e)*tr_old(i-i0,j-j0,1) + e*h2*tr_old(i-i0,j-j0,2)) / den, &
                    thr=1.0e-12, rel=.true., more="upper layer of two coupled layers")
    call check_real(error, tr(i-i0,j-j0,2), (h2*(h1+e)*tr_old(i-i0,j-j0,2) + e*h1*tr_old(i-i0,j-j0,1)) / den, &
                    thr=1.0e-12, rel=.true., more="lower layer of two coupled layers")
    do k=3,fx%GV%ke
      call check_real(error, tr(i-i0,j-j0,k), tr_old(i-i0,j-j0,k), thr=1.0e-13, rel=.true., &
                      more="layers with no mixing are unchanged")
    enddo
  enddo ; enddo
  call test_fixture_end(fx)
end subroutine test_two_layers

!> Mixing keeps the new concentrations between the old extremes (the implicit matrix is an M-matrix) and reduces
!! the thickness-weighted variance of the column, which is what a diffusion does.
subroutine test_variance(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  real, allocatable :: h(:,:,:), tr(:,:,:), tr_old(:,:,:), ea(:,:,:), eb(:,:,:) ! The state [H ~> m or kg m-2], [conc]
  real :: mean, var_old, var_new ! The mean [conc] and the thickness-weighted variances [conc2 H]
  integer :: i, j, i0, j0

  call test_fixture_init(fx, "tracer_variance")
  call set_columns(fx, h, tr, ea, eb)
  allocate(tr_old, source=tr)
  call tracer_vertdiff(h, ea, eb, dt_s*fx%US%s_to_T, tr, fx%G, fx%GV)
  i0 = fx%G%isd - 1 ; j0 = fx%G%jsd - 1
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    mean = sum(h(i-i0,j-j0,:) * tr_old(i-i0,j-j0,:)) / sum(h(i-i0,j-j0,:))
    var_old = sum(h(i-i0,j-j0,:) * (tr_old(i-i0,j-j0,:) - mean)**2)
    var_new = sum(h(i-i0,j-j0,:) * (tr(i-i0,j-j0,:) - mean)**2)
    call check(error, var_new < var_old, more="mixing reduces the variance of the column")
    call check(error, maxval(tr(i-i0,j-j0,:)) <= maxval(tr_old(i-i0,j-j0,:)), more="mixing makes no new maximum")
    call check(error, minval(tr(i-i0,j-j0,:)) >= minval(tr_old(i-i0,j-j0,:)), more="mixing makes no new minimum")
  enddo ; enddo
  call test_fixture_end(fx)
end subroutine test_variance

!> Surface and bottom fluxes add their time integral to the content of the column, with or without conversion of
!! the flux from a mass flux, and the new concentrations agree with the implicit solution with sources.
subroutine test_fluxes(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  real, allocatable :: h(:,:,:), tr(:,:,:), tr_old(:,:,:), ea(:,:,:), eb(:,:,:) ! The state [H ~> m or kg m-2], [conc]
  real, allocatable :: sfc(:,:), btm(:,:) ! The fluxes [conc R Z T-1 ~> conc kg m-2 s-1] or [conc H]
  real, allocatable :: src_sfc(:,:), src_btm(:,:), zero(:,:) ! The time-integrated sources [conc H ~> conc m]
  real, parameter :: f_sfc = 2.0e-3 ! The surface flux [conc kg m-2 s-1]
  real, parameter :: f_btm = -5.0e-4 ! The bottom flux [conc kg m-2 s-1]
  real :: change ! The change in the content of a column [conc m or conc kg m-2], which is found as the difference
                  ! of contents of order 6e3, so it has a roundoff of about 1e-12
  integer :: i, j, i0, j0

  call test_fixture_init(fx, "tracer_fluxes")
  call set_columns(fx, h, tr, ea, eb)
  allocate(tr_old, source=tr)
  allocate(sfc(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=f_sfc*fx%US%kg_m2s_to_RZ_T)
  allocate(btm(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=f_btm*fx%US%kg_m2s_to_RZ_T)
  allocate(zero(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.0)
  allocate(src_sfc(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.0)
  allocate(src_btm(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.0)
  i0 = fx%G%isd - 1 ; j0 = fx%G%jsd - 1

  ! Fluxes as mass fluxes, which are converted by dt and the reference density
  call tracer_vertdiff(h, ea, eb, dt_s*fx%US%s_to_T, tr, fx%G, fx%GV, sfc_flux=sfc, btm_flux=btm)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    change = content(fx, h, tr, i, j) - content(fx, h, tr_old, i, j)
    call check_real(error, change, (f_sfc + f_btm) * dt_s / rho_ref(fx), thr=1.0e-11, &
                    more="the content changes by the net flux times the time step")
  enddo ; enddo
  ! The sources in H units are the flux times dt divided by rho_ref, converted from m or kg m-2.
  src_sfc(:,:) = (f_sfc * dt_s / rho_ref(fx)) / fx%GV%H_to_MKS
  src_btm(:,:) = (f_btm * dt_s / rho_ref(fx)) / fx%GV%H_to_MKS
  call check_columns(error, fx, h, tr_old, tr, ea, -1.0, src_sfc, src_btm, "mixing with surface and bottom fluxes")

  ! Fluxes that are already time integrated, in [conc H], are used as they are.
  tr(:,:,:) = tr_old(:,:,:)
  call tracer_vertdiff(h, ea, eb, dt_s*fx%US%s_to_T, tr, fx%G, fx%GV, sfc_flux=src_sfc, btm_flux=src_btm, &
                       convert_flux_in=.false.)
  call check_columns(error, fx, h, tr_old, tr, ea, -1.0, src_sfc, src_btm, "integrated surface and bottom fluxes")

  ! Only a surface flux, and only a bottom flux
  tr(:,:,:) = tr_old(:,:,:)
  call tracer_vertdiff(h, ea, eb, dt_s*fx%US%s_to_T, tr, fx%G, fx%GV, sfc_flux=sfc)
  call check_columns(error, fx, h, tr_old, tr, ea, -1.0, src_sfc, zero, "mixing with a surface flux")
  tr(:,:,:) = tr_old(:,:,:)
  call tracer_vertdiff(h, ea, eb, dt_s*fx%US%s_to_T, tr, fx%G, fx%GV, btm_flux=btm)
  call check_columns(error, fx, h, tr_old, tr, ea, -1.0, zero, src_btm, "mixing with a bottom flux")
  call test_fixture_end(fx)
end subroutine test_fluxes

!> Sinking with no mixing is an implicit upwind transport, so each layer is a forward substitution from the one
!! above: T_k = (h_k T_k(old) + s_k T_{k-1}) / (h_k + s_{k+1}).  With mixing the implicit solution is used, and
!! with a distance that is more than the thickness of the bottom layer the sinking is limited.  No tracer leaves
!! through the bottom, so the content of the column is conserved.
subroutine test_sinking(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  real, allocatable :: h(:,:,:), tr(:,:,:), tr_old(:,:,:), ea(:,:,:), eb(:,:,:) ! The state [H ~> m or kg m-2], [conc]
  real, allocatable :: zero(:,:) ! No sources [conc H ~> conc m]
  real :: sink(6) ! The sinking distances at the interfaces [H ~> m or kg m-2]
  real :: expect(5) ! The expected concentrations [conc]
  real :: s, rate ! The sinking distance [H ~> m or kg m-2] and rate [m s-1]
  real, parameter :: rates(3) = [0.004, 0.002, 0.5] ! The sinking rates of the cases [m s-1]
  integer :: i, j, k, icase, i0, j0
  character(len=40) :: label

  call test_fixture_init(fx, "tracer_sinking")
  call set_columns(fx, h, tr, ea, eb)
  allocate(zero(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.0)
  i0 = fx%G%isd - 1 ; j0 = fx%G%jsd - 1
  allocate(tr_old, source=tr)
  do icase=1,3
    ! Rates of 0.004 and 0.002 m s-1 sink 4.8 and 2.4 m in a step, which is less than the bottom layer
    ! (200 m) of every column.  The rate of 0.5 m s-1 sinks 600 m, which is more than all of the layers.
    rate = rates(icase)
    s = (rate * dt_s) * fx%GV%m_to_H
    tr(:,:,:) = tr_old(:,:,:)
    if (icase == 1) then
      ! No mixing
      call tracer_vertdiff(h, 0.0*ea, 0.0*eb, dt_s*fx%US%s_to_T, tr, fx%G, fx%GV, &
                           sink_rate=rate*fx%US%m_to_Z*fx%US%T_to_s)
      do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
        sink = sink_distances(h(i-i0,j-j0,:), s, .false.)
        expect(1) = h(i-i0,j-j0,1) * tr_old(i-i0,j-j0,1) / (h(i-i0,j-j0,1) + sink(2))
        do k=2,5
          expect(k) = (h(i-i0,j-j0,k) * tr_old(i-i0,j-j0,k) + sink(k) * expect(k-1)) / (h(i-i0,j-j0,k) + sink(k+1))
        enddo
        call check_real_array(error, tr(i-i0,j-j0,:), expect, thr=1.0e-10, more="sinking without mixing")
      enddo ; enddo
    else
      call tracer_vertdiff(h, ea, eb, dt_s*fx%US%s_to_T, tr, fx%G, fx%GV, &
                           sink_rate=rate*fx%US%m_to_Z*fx%US%T_to_s)
      write(label, '("sinking with mixing at ",f5.3," m s-1")') rate
      call check_columns(error, fx, h, tr_old, tr, ea, s, zero, zero, trim(label))
    endif
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      call check_real(error, content(fx, h, tr, i, j), content(fx, h, tr_old, i, j), thr=1.0e-12, rel=.true., &
                      more="sinking conserves the content when nothing leaves through the bottom")
    enddo ; enddo
  enddo
  ! A thin bottom layer limits the sinking distance at its top to its thickness.
  h(:,:,5) = 2.0 * fx%GV%m_to_H
  tr(:,:,:) = tr_old(:,:,:)
  s = (0.004 * dt_s) * fx%GV%m_to_H
  call tracer_vertdiff(h, ea, eb, dt_s*fx%US%s_to_T, tr, fx%G, fx%GV, sink_rate=0.004*fx%US%m_to_Z*fx%US%T_to_s)
  call check_columns(error, fx, h, tr_old, tr, ea, s, zero, zero, "sinking limited by a thin bottom layer")
  call test_fixture_end(fx)
end subroutine test_sinking

!> With a bottom reservoir the tracer sinks out of the bottom of the column at the full sinking distance, and the
!! reservoir gains what the column loses, so the content of the column plus the reservoir is conserved.
subroutine test_reservoir(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  real, allocatable :: h(:,:,:), tr(:,:,:), tr_old(:,:,:), ea(:,:,:), eb(:,:,:) ! The state [H ~> m or kg m-2], [conc]
  real, allocatable :: res(:,:) ! The tracer in the bottom reservoir [conc R Z ~> conc kg m-2]
  real, allocatable :: zero(:,:) ! No sources [conc H ~> conc m]
  real :: sink(6), expect(5), s ! The sinking distances and expected concentrations, [H ~> m or kg m-2] and [conc]
  real :: lost ! The tracer content that has left the column [conc m or conc kg m-2]
  real, parameter :: rate = 0.004 ! The sinking rate [m s-1]
  integer :: i, j, i0, j0

  call test_fixture_init(fx, "tracer_reservoir")
  call set_columns(fx, h, tr, ea, eb)
  allocate(tr_old, source=tr)
  allocate(res(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=2.0)
  allocate(zero(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.0)
  i0 = fx%G%isd - 1 ; j0 = fx%G%jsd - 1
  s = (rate * dt_s) * fx%GV%m_to_H
  call tracer_vertdiff(h, ea, eb, dt_s*fx%US%s_to_T, tr, fx%G, fx%GV, btm_reservoir=res, &
                       sink_rate=rate*fx%US%m_to_Z*fx%US%T_to_s)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    sink = sink_distances(h(i-i0,j-j0,:), s, .true.)
    expect = column_solution(h(i-i0,j-j0,:), tr_old(i-i0,j-j0,:), interface_mixing(ea(i-i0,j-j0,:)), &
                             sink, 0.0, 0.0)
    call check_real_array(error, tr(i-i0,j-j0,:), expect, thr=1.0e-10, more="sinking with a bottom reservoir")
    ! The reservoir is in [conc R Z] = [conc kg m-2] in MKS units times R_to_kg_m3 * Z_to_m, and it gains the
    ! tracer that sinks through the bottom interface in the time step, s * T_5 in [conc H], converted by H_to_RZ.
    lost = (res(i,j) - 2.0) * fx%US%RZ_to_kg_m2
    call check_real(error, lost, ((s * tr(i-i0,j-j0,5)) * fx%GV%H_to_MKS) * rho_ref(fx), &
                    thr=1.0e-12, rel=.true., more="the reservoir gains the tracer that sinks out of the bottom")
    call check_real(error, content(fx, h, tr, i, j) * rho_ref(fx) + lost, &
                    content(fx, h, tr_old, i, j) * rho_ref(fx), thr=1.0e-12, &
                    rel=.true., more="the column and the reservoir together conserve the content")
  enddo ; enddo
  call test_fixture_end(fx)
end subroutine test_reservoir

!> Mixing across interfaces in the Eulerian form, with ent(K) the mixing across interface K, is the entrainment form
!! with ea(k) = ent(k) and eb(k) = ent(k+1), also with sinking, sources and a reservoir.
subroutine test_eulerian(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  real, allocatable :: h(:,:,:), tr(:,:,:), tr_old(:,:,:), ea(:,:,:), eb(:,:,:) ! The state [H ~> m or kg m-2], [conc]
  real, allocatable :: ent(:,:,:) ! The mixing across interfaces [H ~> m or kg m-2]
  real, allocatable :: tr_a(:,:,:) ! The concentrations from the entrainment form [conc]
  real, allocatable :: sfc(:,:), btm(:,:), res_a(:,:), res_e(:,:) ! Fluxes [conc R Z T-1] and reservoirs [conc R Z]
  real, allocatable :: sfc_int(:,:), btm_int(:,:) ! Time-integrated fluxes [conc H ~> conc m or conc kg m-2]
  real :: rate ! The sinking rate [m s-1]
  real, parameter :: rates(5) = [0.0, 0.004, 0.004, 0.5, 0.0] ! The sinking rates of the cases [m s-1]
  integer :: i, j, k, icase, i0, j0

  call test_fixture_init(fx, "tracer_eulerian")
  call set_columns(fx, h, tr, ea, eb)
  allocate(tr_old, source=tr) ; allocate(tr_a, source=tr)
  allocate(ent(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke+1), source=0.0)
  allocate(sfc(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=1.0e-3*fx%US%kg_m2s_to_RZ_T)
  allocate(btm(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=-2.0e-4*fx%US%kg_m2s_to_RZ_T)
  allocate(sfc_int(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=(1.0e-3*dt_s/rho_ref(fx))/fx%GV%H_to_MKS)
  allocate(btm_int(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=(-2.0e-4*dt_s/rho_ref(fx))/fx%GV%H_to_MKS)
  allocate(res_a(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=1.0)
  allocate(res_e(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=1.0)
  i0 = fx%G%isd - 1 ; j0 = fx%G%jsd - 1
  do k=2,fx%GV%ke ; ent(:,:,k) = ea(:,:,k) ; enddo
  do icase=1,5
    tr(:,:,:) = tr_old(:,:,:) ; tr_a(:,:,:) = tr_old(:,:,:)
    res_a(:,:) = 1.0 ; res_e(:,:) = 1.0
    rate = rates(icase)
    select case (icase)
      case (1)
        call tracer_vertdiff(h, ea, eb, dt_s*fx%US%s_to_T, tr_a, fx%G, fx%GV, sfc_flux=sfc, btm_flux=btm)
        call tracer_vertdiff_Eulerian(h, ent, dt_s*fx%US%s_to_T, tr, fx%G, fx%GV, sfc_flux=sfc, btm_flux=btm)
      case (2)
        call tracer_vertdiff(h, ea, eb, dt_s*fx%US%s_to_T, tr_a, fx%G, fx%GV, sfc_flux=sfc, &
                             sink_rate=rate*fx%US%m_to_Z*fx%US%T_to_s)
        call tracer_vertdiff_Eulerian(h, ent, dt_s*fx%US%s_to_T, tr, fx%G, fx%GV, sfc_flux=sfc, &
                                      sink_rate=rate*fx%US%m_to_Z*fx%US%T_to_s)
      case (3)
        call tracer_vertdiff(h, ea, eb, dt_s*fx%US%s_to_T, tr_a, fx%G, fx%GV, btm_reservoir=res_a, &
                             sink_rate=rate*fx%US%m_to_Z*fx%US%T_to_s)
        call tracer_vertdiff_Eulerian(h, ent, dt_s*fx%US%s_to_T, tr, fx%G, fx%GV, btm_reservoir=res_e, &
                                      sink_rate=rate*fx%US%m_to_Z*fx%US%T_to_s)
      case (4)
        ! A distance of 600 m limits the sinking in every layer.
        call tracer_vertdiff(h, ea, eb, dt_s*fx%US%s_to_T, tr_a, fx%G, fx%GV, sfc_flux=sfc, btm_flux=btm, &
                             sink_rate=rate*fx%US%m_to_Z*fx%US%T_to_s, convert_flux_in=.true.)
        call tracer_vertdiff_Eulerian(h, ent, dt_s*fx%US%s_to_T, tr, fx%G, fx%GV, sfc_flux=sfc, btm_flux=btm, &
                                      sink_rate=rate*fx%US%m_to_Z*fx%US%T_to_s, convert_flux_in=.true.)
      case (5)
        ! Fluxes that are already integrated in time are used as they are.
        call tracer_vertdiff(h, ea, eb, dt_s*fx%US%s_to_T, tr_a, fx%G, fx%GV, sfc_flux=sfc_int, btm_flux=btm_int, &
                             convert_flux_in=.false.)
        call tracer_vertdiff_Eulerian(h, ent, dt_s*fx%US%s_to_T, tr, fx%G, fx%GV, sfc_flux=sfc_int, &
                                      btm_flux=btm_int, convert_flux_in=.false.)
    end select
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      call check_real_array(error, tr(i-i0,j-j0,:), tr_a(i-i0,j-j0,:), thr=1.0e-10, &
                            more="Eulerian mixing agrees with the entrainment form")
      call check_real(error, res_e(i,j), res_a(i,j), thr=1.0e-12, rel=.true., &
                      more="Eulerian mixing agrees with the entrainment form for the reservoir")
    enddo ; enddo
  enddo
  call test_fixture_end(fx)
end subroutine test_eulerian

!> A column that is land is not changed, even with fluxes, while its neighbors are
subroutine test_land(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  real, allocatable :: h(:,:,:), tr(:,:,:), tr_old(:,:,:), ea(:,:,:), eb(:,:,:) ! The state [H ~> m or kg m-2], [conc]
  real, allocatable :: ent(:,:,:), sfc(:,:), res(:,:) ! Mixing [H], a flux [conc R Z T-1] and a reservoir [conc R Z]
  real :: mask_save ! The land mask of the point that is changed [nondim]
  integer :: i, j, k, i0, j0

  call test_fixture_init(fx, "tracer_land")
  call set_columns(fx, h, tr, ea, eb)
  allocate(tr_old, source=tr)
  allocate(ent(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke+1), source=0.0)
  do k=2,fx%GV%ke ; ent(:,:,k) = ea(:,:,k) ; enddo
  allocate(sfc(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=1.0e-3*fx%US%kg_m2s_to_RZ_T)
  allocate(res(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=1.0)
  i0 = fx%G%isd - 1 ; j0 = fx%G%jsd - 1
  i = fx%G%isc ; j = fx%G%jsc
  mask_save = fx%G%mask2dT(i,j) ; fx%G%mask2dT(i,j) = 0.0
  call tracer_vertdiff(h, ea, eb, dt_s*fx%US%s_to_T, tr, fx%G, fx%GV, sfc_flux=sfc)
  call check_real_array(error, tr(i-i0,j-j0,:), tr_old(i-i0,j-j0,:), more="mixing leaves a land column unchanged")
  call check(error, tr(i+1-i0,j-j0,1) /= tr_old(i+1-i0,j-j0,1), more="mixing changes the neighbor of the land column")
  tr(:,:,:) = tr_old(:,:,:)
  call tracer_vertdiff(h, ea, eb, dt_s*fx%US%s_to_T, tr, fx%G, fx%GV, btm_reservoir=res, &
                       sink_rate=0.004*fx%US%m_to_Z*fx%US%T_to_s)
  call check_real_array(error, tr(i-i0,j-j0,:), tr_old(i-i0,j-j0,:), more="sinking leaves a land column unchanged")
  call check_real(error, res(i,j), 1.0, more="sinking leaves the reservoir of a land column unchanged")
  tr(:,:,:) = tr_old(:,:,:)
  call tracer_vertdiff_Eulerian(h, ent, dt_s*fx%US%s_to_T, tr, fx%G, fx%GV, sfc_flux=sfc)
  call check_real_array(error, tr(i-i0,j-j0,:), tr_old(i-i0,j-j0,:), more="Eulerian mixing leaves land unchanged")
  tr(:,:,:) = tr_old(:,:,:)
  call tracer_vertdiff_Eulerian(h, ent, dt_s*fx%US%s_to_T, tr, fx%G, fx%GV, btm_reservoir=res, &
                                sink_rate=0.004*fx%US%m_to_Z*fx%US%T_to_s)
  call check_real_array(error, tr(i-i0,j-j0,:), tr_old(i-i0,j-j0,:), more="Eulerian sinking leaves land unchanged")
  fx%G%mask2dT(i,j) = mask_save
  call test_fixture_end(fx)
end subroutine test_land

! ----------------------------------------------------------------------------------------------------------------
!  Boundary fluxes
! ----------------------------------------------------------------------------------------------------------------

!> Set the thicknesses and concentrations of a state with thicknesses h0_m and concentrations tr0, uniform in the
!! horizontal, and the fluxes of fresh water in and out [H ~> m or kg m-2]
subroutine set_boundary_state(fx, h, tr, fl, p_m, e_m)
  type(test_fixture_type), intent(in)  :: fx !< The model setup
  real, allocatable,       intent(out) :: h(:,:,:)  !< The layer thicknesses [H ~> m or kg m-2]
  real, allocatable,       intent(out) :: tr(:,:,:) !< The tracer concentrations [conc]
  type(forcing),           intent(inout) :: fl !< The fluxes, with netMassIn and netMassOut allocated here
  real,                    intent(in)  :: p_m !< The depth of water that enters, in m of water [m]
  real,                    intent(in)  :: e_m !< The depth of water that leaves, in m of water [m]
  integer :: k

  allocate(h(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=0.0)
  allocate(tr(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=0.0)
  do k=1,fx%GV%ke ; h(:,:,k) = h0_m(k) * fx%GV%m_to_H ; tr(:,:,k) = tr0(k) ; enddo
  allocate(fl%netMassIn(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=p_m*fx%GV%m_to_H)
  allocate(fl%netMassOut(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=-e_m*fx%GV%m_to_H)
end subroutine set_boundary_state

!> Precipitation of P adds mass to the top layer, whose concentration becomes (h T + c_in P) / (h + P) if the water
!! brings tracer with total c_in P, so a tracer-free rain dilutes the layer and rain with the concentration of the
!! layer leaves it unchanged.  The total content is conserved when the incoming tracer is counted.
subroutine test_dilution(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(forcing) :: fl ! The fluxes of fresh water
  real, allocatable :: h(:,:,:), tr(:,:,:), in_flux(:,:) ! The state [H ~> m or kg m-2], [conc], and [conc H]
  real, parameter :: p_m = 0.5 ! The depth of precipitation [m]
  real, parameter :: c_in = 2.0 ! The concentration of the precipitation [conc]
  integer :: i, j, k, i0, j0

  call test_fixture_init(fx, "tracer_dilution")
  call set_boundary_state(fx, h, tr, fl, p_m, 0.0)
  i0 = fx%G%isd - 1 ; j0 = fx%G%jsd - 1
  call applyTracerBoundaryFluxesInOut(fx%G, fx%GV, tr, dt_s*fx%US%s_to_T, fl, h, 0.2, 1.0*fx%GV%m_to_H)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real(error, tr(i-i0,j-j0,1), tr0(1) * h0_m(1) / (h0_m(1) + p_m), thr=1.0e-13, rel=.true., &
                    more="tracer-free precipitation dilutes the top layer")
    call check_real(error, h(i-i0,j-j0,1) * fx%GV%H_to_MKS, h0_m(1) + p_m, thr=1.0e-13, rel=.true., &
                    more="precipitation thickens the top layer")
    do k=2,fx%GV%ke
      call check_real(error, tr(i-i0,j-j0,k), tr0(k), thr=1.0e-14, more="deeper layers are not changed by rain")
      call check_real(error, h(i-i0,j-j0,k) * fx%GV%H_to_MKS, h0_m(k), thr=1.0e-13, rel=.true., &
                      more="deeper layers keep their thickness")
    enddo
  enddo ; enddo

  ! Rain with the concentration of the layer, as the integrated tracer c_in P, keeps that concentration.
  call set_columns_back(fx, h, tr)
  allocate(in_flux(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=(tr0(1) * p_m) * fx%GV%m_to_H)
  call applyTracerBoundaryFluxesInOut(fx%G, fx%GV, tr, dt_s*fx%US%s_to_T, fl, h, 0.2, 1.0*fx%GV%m_to_H, &
                                      in_flux_optional=in_flux)
  call check_real(error, tr(fx%G%isc-i0,fx%G%jsc-j0,1), tr0(1), thr=1.0e-13, rel=.true., &
                  more="rain with the concentration of the layer leaves it unchanged")
  ! Rain that brings more tracer than the layer has changes the concentration to (h T + c_in P) / (h + P).
  call set_columns_back(fx, h, tr)
  in_flux(:,:) = (c_in * p_m) * fx%GV%m_to_H
  call applyTracerBoundaryFluxesInOut(fx%G, fx%GV, tr, dt_s*fx%US%s_to_T, fl, h, 0.2, 1.0*fx%GV%m_to_H, &
                                      in_flux_optional=in_flux)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real(error, tr(i-i0,j-j0,1), (tr0(1) * h0_m(1) + c_in * p_m) / (h0_m(1) + p_m), thr=1.0e-13, &
                    rel=.true., more="rain with tracer changes the concentration of the top layer")
    call check_real(error, content(fx, h, tr, i, j), &
                    sum(tr0 * h0_m) + c_in * p_m, thr=1.0e-12, rel=.true., &
                    more="the content changes by the tracer that comes in with the rain")
  enddo ; enddo
  call test_fixture_end(fx)
end subroutine test_dilution

!> Reset the thicknesses and concentrations of a boundary state to those of the first column
subroutine set_columns_back(fx, h, tr)
  type(test_fixture_type), intent(in)    :: fx !< The model setup
  real,                    intent(inout) :: h(:,:,:)  !< The layer thicknesses [H ~> m or kg m-2]
  real,                    intent(inout) :: tr(:,:,:) !< The tracer concentrations [conc]
  integer :: k

  do k=1,fx%GV%ke ; h(:,:,k) = h0_m(k) * fx%GV%m_to_H ; tr(:,:,k) = tr0(k) ; enddo
end subroutine set_columns_back

!> Evaporation of E removes mass from the top layer, whose concentration becomes h T / (h - E) when the water leaves
!! with no tracer, and stays at T when the water carries the tracer out at the concentration of the layer.
subroutine test_evaporation(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(forcing) :: fl ! The fluxes of fresh water
  real, allocatable :: h(:,:,:), tr(:,:,:), out_flux(:,:) ! The state [H ~> m or kg m-2], [conc], and [conc H]
  real, parameter :: e_m = 4.0 ! The depth of evaporation [m]
  integer :: i, j, i0, j0

  call test_fixture_init(fx, "tracer_evaporation")
  call set_boundary_state(fx, h, tr, fl, 0.0, e_m)
  i0 = fx%G%isd - 1 ; j0 = fx%G%jsd - 1
  call applyTracerBoundaryFluxesInOut(fx%G, fx%GV, tr, dt_s*fx%US%s_to_T, fl, h, 0.5, 0.0)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real(error, tr(i-i0,j-j0,1), tr0(1) * h0_m(1) / (h0_m(1) - e_m), thr=1.0e-13, rel=.true., &
                    more="evaporation of pure water concentrates the top layer")
    call check_real(error, h(i-i0,j-j0,1) * fx%GV%H_to_MKS, h0_m(1) - e_m, thr=1.0e-13, rel=.true., &
                    more="evaporation thins the top layer")
    call check_real(error, content(fx, h, tr, i, j), sum(tr0 * h0_m), thr=1.0e-12, rel=.true., &
                    more="evaporation of pure water conserves the tracer content")
  enddo ; enddo

  ! Water that carries the tracer out at the concentration of the layer leaves the concentration as it is.
  call set_columns_back(fx, h, tr)
  fl%netMassOut(:,:) = -e_m * fx%GV%m_to_H
  allocate(out_flux(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=-(tr0(1) * e_m) * fx%GV%m_to_H)
  call applyTracerBoundaryFluxesInOut(fx%G, fx%GV, tr, dt_s*fx%US%s_to_T, fl, h, 0.5, 0.0, &
                                      out_flux_optional=out_flux)
  call check_real(error, tr(fx%G%isc-i0,fx%G%jsc-j0,1), tr0(1), thr=1.0e-13, rel=.true., &
                  more="evaporation at the concentration of the layer leaves it unchanged")
  call check_real(error, content(fx, h, tr, fx%G%isc, fx%G%jsc), sum(tr0 * h0_m) - tr0(1) * e_m, thr=1.0e-12, &
                  rel=.true., more="the content falls by the tracer that leaves with the water")
  call test_fixture_end(fx)
end subroutine test_evaporation

!> A top layer that is thinner than the smallest depth over which fluxes are applied takes a fraction of the
!! evaporation, h / (min_depth + E), and the rest goes to the layers below.  With h1 = 0.5 m, E = 2 m and a minimum
!! depth of 1 m the fraction is 0.5/3 = 1/6, so layer 1 loses 1/3 m and layer 2, which takes everything that
!! remains (fraction 1), loses 5/3 m.
subroutine test_thin_layers(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(forcing) :: fl ! The fluxes of fresh water
  real, allocatable :: h(:,:,:), tr(:,:,:) ! The state [H ~> m or kg m-2] and [conc]
  integer :: i, j, i0, j0

  call test_fixture_init(fx, "tracer_thin_layers")
  call set_boundary_state(fx, h, tr, fl, 0.0, 2.0)
  h(:,:,1) = 0.5 * fx%GV%m_to_H
  i0 = fx%G%isd - 1 ; j0 = fx%G%jsd - 1
  call applyTracerBoundaryFluxesInOut(fx%G, fx%GV, tr, dt_s*fx%US%s_to_T, fl, h, 1.0, 1.0*fx%GV%m_to_H)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real(error, h(i-i0,j-j0,1) * fx%GV%H_to_MKS, 0.5 - 1.0/3.0, thr=1.0e-12, rel=.true., &
                    more="the thin top layer loses its share of the evaporation")
    call check_real(error, h(i-i0,j-j0,2) * fx%GV%H_to_MKS, h0_m(2) - 5.0/3.0, thr=1.0e-12, rel=.true., &
                    more="the second layer loses the rest of the evaporation")
    call check_real(error, h(i-i0,j-j0,3) * fx%GV%H_to_MKS, h0_m(3), thr=1.0e-12, rel=.true., &
                    more="the third layer is not thinned")
    call check_real(error, tr(i-i0,j-j0,1), tr0(1) * 0.5 / (0.5 - 1.0/3.0), thr=1.0e-12, rel=.true., &
                    more="concentration of the thin top layer")
    call check_real(error, tr(i-i0,j-j0,2), tr0(2) * h0_m(2) / (h0_m(2) - 5.0/3.0), thr=1.0e-12, rel=.true., &
                    more="concentration of the second layer")
    call check_real(error, tr(i-i0,j-j0,3), tr0(3), thr=1.0e-13, more="concentration of the third layer")
  enddo ; enddo
  call test_fixture_end(fx)
end subroutine test_thin_layers

!> When the evaporation that a layer would take is more than a fraction CFL of its thickness, the layer takes only
!! that fraction, and the remainder goes to the layers below.  With CFL = 1/4, E = 50 m and h1 = h2 = 100 m, layer
!! 1 loses 25 m, and layer 2 loses the remaining 25 m, which is exactly CFL h2 so it is not limited further.
subroutine test_cfl_limit(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(forcing) :: fl ! The fluxes of fresh water
  real, allocatable :: h(:,:,:), tr(:,:,:) ! The state [H ~> m or kg m-2] and [conc]
  integer :: i0, j0

  call test_fixture_init(fx, "tracer_cfl_limit")
  call set_boundary_state(fx, h, tr, fl, 0.0, 50.0)
  h(:,:,2) = 100.0 * fx%GV%m_to_H
  i0 = fx%G%isd - 1 ; j0 = fx%G%jsd - 1
  call applyTracerBoundaryFluxesInOut(fx%G, fx%GV, tr, dt_s*fx%US%s_to_T, fl, h, 0.25, 0.0)
  call check_real(error, h(fx%G%isc-i0,fx%G%jsc-j0,1) * fx%GV%H_to_MKS, 75.0, thr=1.0e-12, rel=.true., &
                  more="the first layer loses CFL times its thickness")
  call check_real(error, h(fx%G%isc-i0,fx%G%jsc-j0,2) * fx%GV%H_to_MKS, 75.0, thr=1.0e-12, rel=.true., &
                  more="the second layer loses the rest")
  call check_real(error, h(fx%G%isc-i0,fx%G%jsc-j0,3) * fx%GV%H_to_MKS, h0_m(3), thr=1.0e-12, rel=.true., &
                  more="the third layer loses nothing")
  call check_real(error, tr(fx%G%isc-i0,fx%G%jsc-j0,1), tr0(1) * 100.0 / 75.0, thr=1.0e-12, rel=.true., &
                  more="concentration of the first layer")
  call check_real(error, tr(fx%G%isc-i0,fx%G%jsc-j0,2), tr0(2) * 100.0 / 75.0, thr=1.0e-12, rel=.true., &
                  more="concentration of the second layer")
  call check_real(error, tr(fx%G%isc-i0,fx%G%jsc-j0,3), tr0(3), thr=1.0e-13, more="concentration of the third layer")
  call test_fixture_end(fx)
end subroutine test_cfl_limit

!> With update_h false the concentrations change but the thicknesses do not, and when the fluxes are not associated
!! nothing changes.
subroutine test_update_h(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(forcing) :: fl, fl_none ! The fluxes of fresh water, and fluxes with no fresh water
  real, allocatable :: h(:,:,:), tr(:,:,:) ! The state [H ~> m or kg m-2] and [conc]
  integer :: k, i0, j0

  call test_fixture_init(fx, "tracer_update_h")
  call set_boundary_state(fx, h, tr, fl, 0.5, 0.0)
  i0 = fx%G%isd - 1 ; j0 = fx%G%jsd - 1
  call applyTracerBoundaryFluxesInOut(fx%G, fx%GV, tr, dt_s*fx%US%s_to_T, fl, h, 0.2, 1.0*fx%GV%m_to_H, &
                                      update_h_opt=.false.)
  call check_real(error, h(fx%G%isc-i0,fx%G%jsc-j0,1) * fx%GV%H_to_MKS, h0_m(1), thr=1.0e-13, rel=.true., &
                  more="the thickness is not updated")
  call check_real(error, tr(fx%G%isc-i0,fx%G%jsc-j0,1), tr0(1) * h0_m(1) / (h0_m(1) + 0.5), thr=1.0e-13, &
                  rel=.true., more="the concentration is updated")
  call set_columns_back(fx, h, tr)
  call applyTracerBoundaryFluxesInOut(fx%G, fx%GV, tr, dt_s*fx%US%s_to_T, fl_none, h, 0.2, 1.0*fx%GV%m_to_H)
  do k=1,fx%GV%ke
    call check_real(error, tr(fx%G%isc-i0,fx%G%jsc-j0,k), tr0(k), more="no fluxes leave the tracer unchanged")
    call check_real(error, h(fx%G%isc-i0,fx%G%jsc-j0,k) * fx%GV%H_to_MKS, h0_m(k), thr=1.0e-13, rel=.true., &
                    more="no fluxes leave the thickness unchanged")
  enddo
  call test_fixture_end(fx)
end subroutine test_update_h

!> Evaporation of more water than there is in a column cannot be supplied, so the tracer that is to leave with it
!! is left over and is reported as a grounding in a message, which is not checked here, as the amount that is
!! left over is not returned.  Thicknesses stay non-negative, the tracer stays finite, and every column grounds
!! (12 columns is more than the five that are reported individually).
subroutine test_grounding(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(forcing) :: fl ! The fluxes of fresh water
  real, allocatable :: h(:,:,:), tr(:,:,:), out_flux(:,:) ! The state [H ~> m or kg m-2], [conc], and [conc H]
  integer :: i, j, i0, j0

  call test_fixture_init(fx, "tracer_grounding")
  call set_boundary_state(fx, h, tr, fl, 0.0, 800.0)
  allocate(out_flux(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=-1.0)
  i0 = fx%G%isd - 1 ; j0 = fx%G%jsd - 1
  call applyTracerBoundaryFluxesInOut(fx%G, fx%GV, tr, dt_s*fx%US%s_to_T, fl, h, 1.0, 0.0, out_flux_optional=out_flux)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check(error, minval(h(i-i0,j-j0,:)) >= 0.0, more="no layer has a negative thickness")
    call check(error, sum(h(i-i0,j-j0,:)) * fx%GV%H_to_MKS < 1.0e-9, more="the whole column is evaporated")
    call check(error, all(abs(tr(i-i0,j-j0,:)) < huge(1.0)), more="the tracer of the grounded column is finite")
  enddo ; enddo
  call test_fixture_end(fx)
end subroutine test_grounding

!> A column with a single layer is not changed, and a warning is issued
subroutine test_single_layer(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  real, allocatable :: h(:,:,:), tr(:,:,:), ea(:,:,:), eb(:,:,:), ent(:,:,:) ! The state, [H] and [conc], and mixing [H]
  integer :: i0, j0

  call test_fixture_init(fx, "tracer_single_layer")
  call check(error, fx%GV%ke, 1, more="the driver has a single layer")
  allocate(h(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 1), source=100.0*fx%GV%m_to_H)
  allocate(tr(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 1), source=5.0)
  allocate(ea(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 1), source=1.0*fx%GV%m_to_H)
  allocate(eb, source=ea)
  allocate(ent(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 2), source=1.0*fx%GV%m_to_H)
  i0 = fx%G%isd - 1 ; j0 = fx%G%jsd - 1
  call tracer_vertdiff(h, ea, eb, dt_s*fx%US%s_to_T, tr, fx%G, fx%GV, sfc_flux=0.0*ea(:,:,1))
  call check_real(error, tr(fx%G%isc-i0,fx%G%jsc-j0,1), 5.0, more="a single layer is not mixed, even with a flux")
  call tracer_vertdiff_Eulerian(h, ent, dt_s*fx%US%s_to_T, tr, fx%G, fx%GV)
  call check_real(error, tr(fx%G%isc-i0,fx%G%jsc-j0,1), 5.0, more="a single layer is not mixed in the Eulerian form")
  call test_fixture_end(fx)
end subroutine test_single_layer

end module MOM_tracer_diabatic_tests
