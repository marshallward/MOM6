! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Further tests of the horizontal viscosity that need more structures than the tests of MOM_hor_visc_tests: the
!! modification of the shearing strain at open boundaries and the GM+E backscatter that is driven by the barotropic
!! velocities and the isopycnal height diffusivity.  They use the helpers of MOM_hor_visc_tests on the same grid.
!! The test with open boundaries is last in the suite, because horizontal_viscosity saves the value of its local
!! variable apply_OBC (which is initialized in its declaration) from the first call with open boundaries, and a
!! call without them after that fails.
module MOM_hor_visc_more_tests

use MOM_barotropic, only : barotropic_CS
use MOM_hor_visc_tests, only : hv_state, hv_setup, hv_run, hv_finish, set_uy_flow, cmp_u, cmp_v, alloc_u, alloc_v
use MOM_hor_visc_tests, only : lam, x_cell, y_cell, x_face, n_i, n_j, grid_mks
use MOM_open_boundary, only : ocean_OBC_type, open_boundary_end
use MOM_open_boundary_tests, only : begin_case, obc_case
use MOM_dyn_horgrid, only : destroy_dyn_horgrid
use MOM_test_fixture, only : test_fixture_type
use MOM_testdrive_utils, only : check, check_real
use MOM_thickness_diffuse, only : thickness_diffuse_CS
use testdrive, only : error_type, new_unittest, unittest_type, to_string

implicit none ; private

public :: collect_tests

real, parameter :: pi = 4.0 * atan(1.0)  !< The ratio of the circumference of a circle to its diameter [nondim]

contains

!> Collect the tests of this suite
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< The tests in this suite

  tests = [ &
    new_unittest("GM+E backscatter from barotropic velocity and isopycnal diffusivity", test_gme), &
    new_unittest("divergence damping viscosity and its bounds", test_div_damp), &
    new_unittest("shearing strain at open boundaries", test_obc_strain) ]
end subroutine collect_tests

!> The divergence damping viscosity is Kd = c D**2 |S| with the Smagorinsky constant c, the grid spacing D and the
!! strain magnitude |S|, which is the divergence-free tension of the flow, and the isotropic stress -Kd div times the
!! thickness is added to the Laplacian stress.  For the zonal flow u = a x**2 / 2 (or the meridional flow
!! v = a y**2 / 2) the divergence and the tension are both a x (a y) at the cell centers, so the acceleration of the
!! face between cells i and i+1 is (Kd(i+1) div(i+1) - Kd(i) div(i)) / D, from the sum of the Laplacian stress
!! (which adds Kh a) and the divergence damping stress.  The viscosity is limited to what is stable for the time step,
!! Kmax = HORVISC_BOUND_COEF D**2 / (8 dt) on a square grid, less the Laplacian viscosity when there is one, by
!! BOUND_KH, with the same result when the biharmonic viscosity is also present.  The resolution function scales Kd
!! before the bound.
subroutine test_div_damp(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(hv_state), target :: st ! The state
  real, parameter :: a_div = 4.0e-11 ! The curvature of the velocity [m-1 s-1]
  real, parameter :: kh0 = 6.0e6 ! The Laplacian viscosity of the cases that have one [m2 s-1]
  real, parameter :: dt = 100.0 ! The time step of the test [s]
  real, parameter :: rfn = 0.4 ! The resolution function for the scaled case [nondim]
  real, parameter :: csm(7) = [0.15, 100.0, 100.0, 100.0, 100.0, 0.15, 100.0] ! Smagorinsky constants [nondim]
  real :: dxm, dym, dd, kmax, kd, kl, ex, err, scale ! Grid spacings, viscosities, and errors [m, m2 s-1, m s-2]
  real :: dv(0:20), dkd(0:20), x ! The divergence [s-1], viscosity [m2 s-1] and positions [m] at cell centers
  character(len=80) :: lines(7) ! The parameters of the cases
  logical :: lap ! True if the case has a Laplacian viscosity
  integer :: icase, idir, i, j, k, n, i0, ie, j0, je, ri, rj

  do icase=1,7
    lines(1) = 'LAPLACIAN = '//merge('True ', 'False', any(icase == [3, 4, 7]))
    lines(2) = 'BIHARMONIC = '//merge('True ', 'False', any(icase == [4, 5]))
    lines(3) = 'DIV_DAMP = True'
    lines(4) = 'DIV_DAMP_SMAG_CONST = '//to_string(csm(icase))
    lines(5) = 'BOUND_KH = '//merge('False', 'True ', icase == 1)
    lines(6) = 'HORVISC_BOUND_COEF = 1.0'
    lines(7) = 'KH = '//to_string(kh0)
    lap = any(icase == [3, 4, 7])
    do idir=1,2
      call hv_setup(fx, st, "hv_divdamp"//to_string(icase)//to_string(idir), [character(len=80) :: lines])
      if (icase >= 6) then
        st%VarMix%use_variable_mixing = .true. ; st%VarMix%Resoln_scaled_div_damp = (icase == 6)
        allocate(st%VarMix%Res_fn_h(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=rfn)
        allocate(st%VarMix%Res_fn_q(fx%G%IsdB:fx%G%IedB,fx%G%JsdB:fx%G%JedB), source=rfn)
      endif
      call grid_mks(fx, dxm, dym)
      st%um(:,:) = 0.0 ; st%vm(:,:) = 0.0
      if (idir == 1) then
        do j=fx%G%jsd,fx%G%jed ; do i=fx%G%IsdB,fx%G%IedB ; st%um(i,j) = 0.5 * a_div * x_face(fx, i)**2 ; enddo ; enddo
      else
        do j=fx%G%JsdB,fx%G%JedB ; do i=fx%G%isd,fx%G%ied
          st%vm(i,j) = 0.5 * a_div * (real(j - fx%G%jsc + 1) * dym)**2
        enddo ; enddo
      endif
      call hv_run(fx, st)
      kmax = 0.125 * dxm**2 / dt
      ! The divergence and the viscosity at the cell centers, indexed from 1 at the first cell
      n = n_i(fx) ; if (idir == 2) n = n_j(fx)
      do i=1,n
        x = (real(i) - 0.5) * dxm ; if (idir == 2) x = (real(i) - 0.5) * dym
        dv(i) = a_div * x
        kd = csm(icase) * dxm**2 * abs(dv(i))
        if (icase == 6) kd = rfn * kd
        if (icase /= 1) then
          kl = 0.0 ; if (lap) kl = kh0
          kd = min(kd, max(kmax - kl, 0.0))
        endif
        dkd(i) = kd
      enddo
      err = 0.0 ; scale = 0.0
      i0 = 2 ; ie = n - 2 ; j0 = 2 ; je = n_j(fx) - 1
      if (idir == 2) then ; i0 = 2 ; ie = n_i(fx) - 1 ; j0 = 2 ; je = n - 2 ; endif
      do k=1,fx%GV%ke
        do j=fx%G%jsc+j0-1,fx%G%jsc+je-1 ; do i=fx%G%isc+i0-1,fx%G%isc+ie-1
          ri = i - fx%G%isc + 1 ; rj = j - fx%G%jsc + 1 ! The indices of the cell to the west or south of the face
          if (idir == 1) then
            ex = (dkd(ri+1) * dv(ri+1) - dkd(ri) * dv(ri)) / dxm + merge(kh0 * a_div, 0.0, lap)
            err = max(err, abs(st%diffu(i,j,k) * fx%US%L_T2_to_m_s2 - ex))
          else
            ex = (dkd(rj+1) * dv(rj+1) - dkd(rj) * dv(rj)) / dym + merge(kh0 * a_div, 0.0, lap)
            err = max(err, abs(st%diffv(i,j,k) * fx%US%L_T2_to_m_s2 - ex))
          endif
          scale = max(scale, abs(ex))
        enddo ; enddo
      enddo
      call check_real(error, err, 0.0, thr=1.0e-7 * scale, more="divergence damping acceleration, case "// &
                      to_string(icase)//", direction "//to_string(idir))
      call check(error, scale > 0.0, .true., more="the divergence damping acceleration is not zero, case "// &
                 to_string(icase)//", direction "//to_string(idir))
      call hv_finish(fx, st)
    enddo
  enddo
end subroutine test_div_damp

!> The shearing strain at the vertices of an open boundary segment is replaced by the option OBC_STRAIN_CONFIG.
!! With a Laplacian viscosity Kh, a flow u = S y has the strain S at every vertex and gives no acceleration away
!! from the walls, and so does a flow v = S x.  If the strain at a segment is set to zero, the stress is zero there
!! and the acceleration of the cells on both sides is Kh (S(I) - S(I-1)) / dx for the meridional flow, and the same
!! with y for the zonal flow, which have opposite signs in the two cells.  The zero option removes the strain
!! from both components, and the freeslip option only the part that is the derivative of the velocity along the
!! segment, which is du/dy at the northern and southern segments and dv/dx at the eastern and western segments.  So
!! the strain from u = S y is removed at eastern and western segments only by the zero option, the strain at
!! northern and southern segments by both options, and without the option the segment changes nothing.
!! Each of the four directions of segment is tried.
subroutine test_obc_strain(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(hv_state), target :: st ! The state
  type(obc_case) :: oc ! The open boundaries and the copy of the grid that they use
  type(ocean_OBC_type), pointer :: OBC => NULL() ! The open boundaries
  real, parameter :: kh = 1.0e3 ! The Laplacian viscosity [m2 s-1]
  real, parameter :: shear = 1.0e-5 ! The shear of the flow [s-1]
  character(len=9), parameter :: cfg(6) = [character(len=9) :: 'none', 'zero', 'freeslip', 'computed', 'specified', &
                                             'specified'] ! Strain options
  character(len=20), parameter :: seg(5) = [character(len=20) :: 'I=3,J=0:N,SIMPLE', 'I=3,J=0:N,SIMPLE', &
                                            'J=4,I=N:0,SIMPLE', 'I=2,J=N:0,SIMPLE', 'J=4,I=0:N,SIMPLE'] !< Segments
  character(len=12), parameter :: nam(5) = [character(len=12) :: 'E, u(y)', 'E, v(x)', 'N, u(y)', 'W, v(x)', 'S, u(y)']
  logical, parameter :: v_flow(5) = [.false., .true., .false., .true., .false.] ! True if the flow is v = S x
  real, allocatable :: expu(:,:), expv(:,:) ! The expected accelerations [m s-2]
  real :: dxm, dym ! The grid spacings [m]
  real :: s_seg ! The strain at the segment [s-1]
  character(len=30) :: lab ! The label of the case
  real :: c_new ! The strain component that the computed or specified options give the segment [s-1]
  real :: tv ! The velocity tangential to the segment that is given to the computed option [m s-1]
  integer :: n, m, i, j, io, jo, ic ! Loop indices, offsets of the grid indices and the face index of the segment

  do m=1,5
    do n=1,6
      call begin_case(fx, "hv_obc_strain"//to_string(m)//to_string(n), [character(len=100) :: 'DT = 100.0', &
                      'LAPLACIAN = True', 'BIHARMONIC = False', 'KH = '//to_string(kh), &
                      'OBC_NUMBER_OF_SEGMENTS = 1', 'OBC_SEGMENT_001 = "'//trim(seg(m))//'"', &
                      'OBC_STRAIN_CONFIG = "'//trim(cfg(n))//'"', &
                      'OBC_SPECIFIED_STRAIN_BUG = '//merge('True ', 'False', n == 6)], oc)
      OBC => oc%OBC
      lab = trim(cfg(n)) ; if (n == 6) lab = trim(lab)//' with the bug'
      call hv_setup(fx, st, "unused", [character(len=60) ::], opened=.true.)
      call grid_mks(fx, dxm, dym)
      io = fx%G%isc - 1 ; jo = fx%G%jsc - 1
      if (v_flow(m)) then
        st%um(:,:) = 0.0
        do j=fx%G%JsdB,fx%G%JedB ; do i=fx%G%isd,fx%G%ied ; st%vm(i,j) = shear * x_cell(fx, i) ; enddo ; enddo
      else
        call set_uy_flow(fx, st, shear, 0.0, 1)
      endif
      ! The computed option takes the strain component across the segment from twice the difference between the
      ! tangential velocity of the segment and the velocity in the adjacent cell, divided by the cell width, so
      ! that tv is chosen to give the strain component c_new.  The specified option uses the gradient directly,
      ! but only when OBC_SPECIFIED_STRAIN_BUG is false, so that the last case, with the bug, changes nothing.
      c_new = 2.0 * shear
      if (n == 4) then
        select case (m)
          case (1) ; tv = 0.5 * c_new * dxm
          case (2) ; tv = shear * x_cell(fx, io+3) + 0.5 * c_new * dxm
          case (3) ; tv = shear * y_cell(fx, jo+4) + 0.5 * c_new * dym
          case (4) ; tv = shear * x_cell(fx, io+3) - 0.5 * c_new * dxm
          case (5) ; tv = shear * y_cell(fx, jo+5) - 0.5 * c_new * dym
        end select
        OBC%segment(1)%tangential_vel(:,:,:) = tv * fx%US%m_s_to_L_T
      elseif (n >= 5) then
        OBC%segment(1)%tangential_grad(:,:,:) = c_new * fx%US%T_to_s
      endif
      call hv_run(fx, st, OBC=OBC)
      ! The strain at the segment: removed by the zero option, and by the freeslip option for the derivative of
      ! the velocity along the segment.
      s_seg = shear
      if (n == 2) s_seg = 0.0
      if ((n == 3) .and. (m /= 1)) s_seg = 0.0 ! Except for u(y) at an eastern segment, which is not removed
      ! The computed and specified options replace the component across the segment, and u(y) has the other
      ! component du/dy = shear at the eastern segment.
      if ((n >= 4) .and. (n <= 5)) s_seg = c_new + merge(shear, 0.0, m == 1)
      call alloc_u(fx, expu) ; call alloc_v(fx, expv)
      select case (m)
        case (1, 2, 4)
          ic = io + merge(2, 3, m == 4)
          do j=jo+3,jo+5
            expv(ic,j) = kh * (s_seg - shear) / dxm
            expv(ic+1,j) = kh * (shear - s_seg) / dxm
          enddo
          call cmp_v(error, fx, st, expv, 3, 5, "OBC strain "//trim(lab)//", segment "//trim(nam(m)), 1.0e-7, &
                     atol=1.0e-12)
        case (3, 5)
          expu(:,jo+4) = kh * (s_seg - shear) / dym
          expu(:,jo+5) = kh * (shear - s_seg) / dym
          call cmp_u(error, fx, st, expu, 4, 5, "OBC strain "//trim(lab)//", segment "//trim(nam(m)), 1.0e-7, &
                     atol=1.0e-12)
      end select
      if ((s_seg /= shear) .and. (m /= 3) .and. (m /= 5)) &
        call check(error, abs(expv(ic,jo+3)) > 0.0, .true., more="the segment changes the strain, case "// &
                   trim(lab)//trim(nam(m)))
      if ((s_seg /= shear) .and. ((m == 3) .or. (m == 5))) &
        call check(error, abs(expu(io+1,jo+4)) > 0.0, .true., more="the segment changes the strain, case "// &
                   trim(lab)//trim(nam(m)))
      deallocate(expu, expv)
      call hv_finish(fx, st)
      call open_boundary_end(oc%OBC)
      call destroy_dyn_horgrid(oc%dG)
    enddo
  enddo
end subroutine test_obc_strain

!> The GM+E backscatter adds the stress GME_efficiency (min(H / GME_H0, 1))**2 KH_GME times the barotropic strain, with
!! KH_GME the isopycnal height diffusivity, which reduces the viscosity.  For a barotropic flow u = U cos(pi y / Ly)
!! of the same form as the baroclinic flow, a uniform diffusivity and a Laplacian viscosity Kh, the flow is damped at
!! the rate (Kh - c) lambda, with c = GME_EFFICIENCY (H / GME_H0)**2 KH_GME for a column of thickness H less than
!! GME_H0.
!! Doubling the column thickness doubles the factor to its limit of one, and a strong KH_GME is limited by GME_LIMITER.
subroutine test_gme(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(hv_state), target :: st ! The state
  type(barotropic_CS) :: BT ! The barotropic structure, with the barotropic velocities
  type(thickness_diffuse_CS) :: TD ! The isopycnal diffusivity structure
  real, parameter :: kh = 1.0e3 ! The Laplacian viscosity [m2 s-1]
  real, parameter :: kh_gme = 3.0e3 ! The isopycnal height diffusivity [m2 s-1]
  real, parameter :: effic = 0.8 ! The efficiency of the backscatter [nondim]
  real, parameter :: h0 = 1000.0 ! The depth that the backscatter tapers over [m]
  real, allocatable :: expu(:,:) ! The expected zonal acceleration [m s-2]
  real :: dxm, dym, ly ! The grid spacings and the width of the domain [m]
  real :: coef ! The backscatter coefficient c [m2 s-1]
  integer :: icase, nz

  do icase=1,3
    call hv_setup(fx, st, "hv_gme"//to_string(icase), [character(len=60) :: 'LAPLACIAN = True', &
                  'BIHARMONIC = False', 'KH = '//to_string(kh), 'USE_GME = True', 'SPLIT = True', &
                  'GME_NUM_SMOOTHINGS = 0', 'GME_EFFICIENCY = '//to_string(effic), 'GME_H0 = '//to_string(h0), &
                  merge('GME_LIMITER = 1.0e2', 'GME_LIMITER = 1.0e7', icase == 3)])
    nz = fx%GV%ke
    call grid_mks(fx, dxm, dym) ; ly = real(n_j(fx)) * dym
    allocate(BT%ubtav(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed), source=0.0)
    allocate(BT%vbtav(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB), source=0.0)
    allocate(TD%KH_u_GME(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,nz+1), source=kh_gme*fx%US%m_to_L**2*fx%US%T_to_s)
    allocate(TD%KH_v_GME(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,nz+1), source=kh_gme*fx%US%m_to_L**2*fx%US%T_to_s)
    if (icase == 2) st%h(:,:,:) = 2.0 * st%h(:,:,:)  ! The column is 1000 m thick, so the taper is one
    call set_uy_flow(fx, st, 0.0, 0.5, 1)
    BT%ubtav(:,:) = st%um(:,:) * fx%US%m_s_to_L_T
    call hv_run(fx, st, BT=BT, TD=TD)
    select case (icase)
      case (1) ; coef = effic * (real(nz) * 100.0 / h0)**2 * kh_gme
      case (2) ; coef = effic * kh_gme
      case (3) ; coef = 1.0e2
    end select
    call alloc_u(fx, expu)
    expu(:,:) = -(kh - coef) * lam(pi / ly, dym) * st%um(:,:)
    call cmp_u(error, fx, st, expu, 2, n_j(fx)-1, "GME case "//to_string(icase), 1.0e-6)
    deallocate(expu, BT%ubtav, BT%vbtav, TD%KH_u_GME, TD%KH_v_GME)
    call hv_finish(fx, st)
  enddo
end subroutine test_gme

end module MOM_hor_visc_more_tests
