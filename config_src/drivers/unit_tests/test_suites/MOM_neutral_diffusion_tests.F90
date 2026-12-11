! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the neutral diffusion parameterization.
module MOM_neutral_diffusion_tests

use MOM_EOS, only : EOS_manual_init, EOS_LINEAR
use MOM_neutral_diffusion, only : neutral_diffusion_CS
use MOM_neutral_diffusion, only : fv_diff, fvlsq_slope, interface_scalar, interpolate_for_nondim_position
use MOM_neutral_diffusion, only : find_neutral_surface_positions_continuous, absolute_positions, neutral_surface_flux
use MOM_neutral_diffusion, only : find_neutral_surface_positions_discontinuous, mark_unstable_cells
use MOM_neutral_diffusion, only : find_neutral_pos_linear
use testdrive, only : error_type, new_unittest, test_failed, to_string, unittest_type
use MOM_testdrive_utils, only : check_real, check_real_array, collect_error

implicit none ; private

public :: collect_tests

contains

!> Collect the neutral diffusion tests.
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("fv_diff", test_fv_diff), &
    new_unittest("fvlsq_slope", test_fvlsq_slope), &
    new_unittest("interface scalar", test_interface_scalar), &
    new_unittest("interpolate for nondim position", test_ifndp), &
    new_unittest("continuous identical columns", test_cont_1), &
    new_unittest("continuous right slightly cooler", test_cont_2), &
    new_unittest("continuous right slightly warmer", test_cont_3), &
    new_unittest("continuous right somewhat cooler", test_cont_4), &
    new_unittest("continuous right much cooler", test_cont_5), &
    new_unittest("continuous right with mixed layer", test_cont_6), &
    new_unittest("continuous identical columns with mixed layer", test_cont_7), &
    new_unittest("continuous right unstable mixed layer", test_cont_8), &
    new_unittest("continuous left unstable mixed layer", test_cont_9), &
    new_unittest("continuous two unstable mixed layers", test_cont_10), &
    new_unittest("discontinuous identical columns", test_disc_1), &
    new_unittest("discontinuous right slightly cooler", test_disc_2), &
    new_unittest("discontinuous left slightly cooler", test_disc_3), &
    new_unittest("discontinuous right more strongly stratified", test_disc_4), &
    new_unittest("discontinuous deep mixed layer on the right", test_disc_5), &
    new_unittest("discontinuous right unstratified column", test_disc_6), &
    new_unittest("discontinuous right unstratified column with stratified base", test_disc_7), &
    new_unittest("discontinuous identical columns with mixed layer", test_disc_8), &
    new_unittest("discontinuous left interior unstratified", test_disc_9), &
    new_unittest("discontinuous left mixed layer right unstable interior", test_disc_10), &
    new_unittest("discontinuous left thick mixed layer right unstable mixed", test_disc_11), &
    new_unittest("discontinuous unstable mixed layers left cooler", test_disc_12), &
    new_unittest("find neutral pos linear", test_linear_pos) ]
end subroutine collect_tests

!> Check fv_diff, the finite-volume estimate of a normalized gradient, on a variety of grids.
subroutine test_fv_diff(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check

  call check_real(err, fv_diff(1.,1.,1., 0.,1.,2.), 1., more="FV: Straight line on uniform grid", thr=0.)
  call collect_error(error, err)
  call check_real(err, fv_diff(1.,1.,0., 0.,4.,8.), 7., more="FV: Vanished right cell", thr=0.)
  call collect_error(error, err)
  call check_real(err, fv_diff(0.,1.,1., 0.,4.,8.), 7., more="FV: Vanished left cell", thr=0.)
  call collect_error(error, err)
  call check_real(err, fv_diff(1.,2.,4., 0.,3.,9.), 4., more="FV: Stretched grid", thr=0.)
  call collect_error(error, err)
  call check_real(err, fv_diff(2.,0.,2., 0.,1.,2.), 0., more="FV: Vanished middle cell", thr=0.)
  call collect_error(error, err)
  call check_real(err, fv_diff(0.,1.,0., 0.,1.,2.), 2., more="FV: Vanished on both sides", thr=0.)
  call collect_error(error, err)
  call check_real(err, fv_diff(1.,0.,0., 0.,1.,2.), 0., more="FV: Two vanished cell sides", thr=0.)
  call collect_error(error, err)
  call check_real(err, fv_diff(0.,0.,0., 0.,1.,2.), 0., more="FV: All vanished cells", thr=0.)
  call collect_error(error, err)
end subroutine test_fv_diff

!> Check fvlsq_slope, the least-squares slope estimate, on a variety of grids.
subroutine test_fvlsq_slope(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check

  call check_real(err, fvlsq_slope(1.,1.,1., 0.,1.,2.), 1., more="LSQ: Straight line on uniform grid", thr=0.)
  call collect_error(error, err)
  call check_real(err, fvlsq_slope(1.,1.,0., 0.,1.,2.), 1., more="LSQ: Vanished right cell", thr=0.)
  call collect_error(error, err)
  call check_real(err, fvlsq_slope(0.,1.,1., 0.,1.,2.), 1., more="LSQ: Vanished left cell", thr=0.)
  call collect_error(error, err)
  call check_real(err, fvlsq_slope(1.,2.,4., 0.,3.,9.), 2., more="LSQ: Stretched grid", thr=0.)
  call collect_error(error, err)
  call check_real(err, fvlsq_slope(1.,0.,1., 0.,1.,2.), 2., more="LSQ: Vanished middle cell", thr=0.)
  call collect_error(error, err)
  call check_real(err, fvlsq_slope(0.,1.,0., 0.,1.,2.), 0., more="LSQ: Vanished on both sides", thr=0.)
  call collect_error(error, err)
  call check_real(err, fvlsq_slope(1.,0.,0., 0.,1.,2.), 0., more="LSQ: Two vanished cell sides", thr=0.)
  call collect_error(error, err)
  call check_real(err, fvlsq_slope(0.,0.,0., 0.,1.,2.), 0., more="LSQ: All vanished cells", thr=0.)
  call collect_error(error, err)
end subroutine test_fvlsq_slope

!> Check the interface values of a scalar calculated by interface_scalar.
subroutine test_interface_scalar(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real :: Tio(5)      ! Test interface temperatures [degC]
  real :: h_neglect   ! A negligible thickness in arbitrary units [arbitrary]

  h_neglect = 1.0e-30

  call interface_scalar(4, (/10.,10.,10.,10./), (/24.,18.,12.,6./), Tio, 1, h_neglect)
  call check_real_array(err, Tio, (/24.,22.5,15.,7.5,6./), &
                        more="Linear profile, linear interface temperatures", thr=0.)
  call collect_error(error, err)
  call interface_scalar(4, (/10.,10.,10.,10./), (/24.,18.,12.,6./), Tio, 2, h_neglect)
  call check_real_array(err, Tio, (/24.,22.,15.,8.,6./), &
                        more="Linear profile, PPM interface temperatures", thr=0.)
  call collect_error(error, err)
end subroutine test_interface_scalar

!> Check interpolate_for_nondim_position, which finds the position of a zero crossing in a layer.
subroutine test_ifndp(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check

  call check_real(err, interpolate_for_nondim_position(-1.0, 0.,  1.0, 1.0), 0.5, more="Check mid-point", thr=0.)
  call collect_error(error, err)
  call check_real(err, interpolate_for_nondim_position(0.0, 0.,  1.0, 1.0), 0.0, more="Check bottom", thr=0.)
  call collect_error(error, err)
  call check_real(err, interpolate_for_nondim_position(0.1, 0.,  1.1, 1.0), 0.0, more="Check below", thr=0.)
  call collect_error(error, err)
  call check_real(err, interpolate_for_nondim_position(-1.0, 0.,  0.0, 1.0), 1.0, more="Check top", thr=0.)
  call collect_error(error, err)
  call check_real(err, interpolate_for_nondim_position(-1.0, 0., -0.1, 1.0), 1.0, more="Check above", thr=0.)
  call collect_error(error, err)
  call check_real(err, interpolate_for_nondim_position(-1.0, 0.,  3.0, 1.0), 0.25, more="Check 1/4", thr=0.)
  call collect_error(error, err)
  call check_real(err, interpolate_for_nondim_position(-3.0, 0.,  1.0, 1.0), 0.75, more="Check 3/4", thr=0.)
  call collect_error(error, err)
  call check_real(err, interpolate_for_nondim_position(1.0, 0.,  1.0, 1.0), 0.0, more="Check dRho=0 below", thr=0.)
  call collect_error(error, err)
  call check_real(err, interpolate_for_nondim_position(-1.0, 0., -1.0, 1.0), 1.0, more="Check dRho=0 above", thr=0.)
  call collect_error(error, err)
  call check_real(err, interpolate_for_nondim_position(0.0, 0.,  0.0, 1.0), 0.5, more="Check dRho=0 mid", thr=0.)
  call collect_error(error, err)
  call check_real(err, interpolate_for_nondim_position(-2.0, .5,  5.0, 0.5), 0.5, more="Check dP=0", thr=0.)
  call collect_error(error, err)
end subroutine test_ifndp

!> Check the continuous neutral surface positions: identical columns.
subroutine test_cont_1(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real, parameter :: Pint(4) = (/0.,10.,20.,30./) ! Interface positions in both columns [arbitrary]
  real :: PiL(8) ! Fractional positions of the neutral surfaces in the left column [nondim]
  real :: PiR(8) ! Fractional positions of the neutral surfaces in the right column [nondim]
  integer :: KoL(8) ! Indices of the interfaces above the neutral surfaces in the left column
  integer :: KoR(8) ! Indices of the interfaces above the neutral surfaces in the right column
  real :: hEff(7) ! Effective thickness between neutral surfaces [arbitrary]
  real :: Flx(7) ! Flux between pairs of neutral surfaces [arbitrary]
  real :: h_neglect ! A negligible thickness in arbitrary units [arbitrary]

  h_neglect = 1.0e-30

  call find_neutral_surface_positions_continuous(3, Pint, (/22.,18.,14.,10./), (/0.,0.,0.,0./), &
             (/-1.,-1.,-1.,-1./), (/1.,1.,1.,1./), & ! Left T and S, dRdT and dRdS
             Pint, (/22.,18.,14.,10./), (/0.,0.,0.,0./), &
             (/-1.,-1.,-1.,-1./), (/1.,1.,1.,1./), & ! Right T and S, dRdT and dRdS
             PiL, PiR, KoL, KoR, hEff)
  call check_nsp(error, KoL, KoR, PiL, PiR, hEff, &
                 (/1,1,2,2,3,3,3,3/), (/1,1,2,2,3,3,3,3/), &
                 (/0.,0.,0.,0.,0.,0.,1.,1./), &
                 (/0.,0.,0.,0.,0.,0.,1.,1./), &
                 (/0.,10.,0.,10.,0.,10.,0./), "Identical columns")
  call check_real_array(err, absolute_positions(3, 8, Pint, KoL, PiL), &
                        (/0.,0.,10.,10.,20.,20.,30.,30./), more="Identical columns: left positions", thr=0.)
  call collect_error(error, err)
  call check_real_array(err, absolute_positions(3, 8, Pint, KoR, PiR), &
                        (/0.,0.,10.,10.,20.,20.,30.,30./), more="Identical columns: right positions", thr=0.)
  call collect_error(error, err)

  call neutral_surface_flux(3, 2*3+2, 2, (/10.,10.,10./), (/10.,10.,10./), & ! nk, hL, hR
                            (/20.,16.,12./), (/20.,16.,12./), & ! Tl, Tr
                            PiL, PiR, KoL, KoR, hEff, Flx, .true., h_neglect)
  call check_real_array(err, Flx, (/0.,0.,0.,0.,0.,0.,0./), &
                        more="Identical columns, rho flux (=0)", thr=0.)
  call collect_error(error, err)
  call neutral_surface_flux(3, 2*3+2, 2, (/10.,10.,10./), (/10.,10.,10./), & ! nk, hL, hR
                            (/-1.,-1.,-1./), (/1.,1.,1./), & ! Sl, Sr
                            PiL, PiR, KoL, KoR, hEff, Flx, .true., h_neglect)
  call check_real_array(err, Flx, (/0.,20.,0.,20.,0.,20.,0./), more="Identical columns, S flux", thr=0.)
  call collect_error(error, err)
end subroutine test_cont_1

!> Check the continuous neutral surface positions: right column slightly cooler.
subroutine test_cont_2(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real, parameter :: Pint(4) = (/0.,10.,20.,30./) ! Interface positions in both columns [arbitrary]
  real :: PiL(8) ! Fractional positions of the neutral surfaces in the left column [nondim]
  real :: PiR(8) ! Fractional positions of the neutral surfaces in the right column [nondim]
  integer :: KoL(8) ! Indices of the interfaces above the neutral surfaces in the left column
  integer :: KoR(8) ! Indices of the interfaces above the neutral surfaces in the right column
  real :: hEff(7) ! Effective thickness between neutral surfaces [arbitrary]

  call find_neutral_surface_positions_continuous(3, Pint, (/22.,18.,14.,10./), (/0.,0.,0.,0./), &
             (/-1.,-1.,-1.,-1./), (/1.,1.,1.,1./), & ! Left T and S, dRdT and dRdS
             Pint, (/20.,16.,12.,8./), (/0.,0.,0.,0./), &
             (/-1.,-1.,-1.,-1./), (/1.,1.,1.,1./), & ! Right T and S, dRdT and dRdS
             PiL, PiR, KoL, KoR, hEff)
  call check_nsp(error, KoL, KoR, PiL, PiR, hEff, &
                 (/1,1,2,2,3,3,3,3/), (/1,1,1,2,2,3,3,3/), &
                 (/0.,0.5,0.,0.5,0.,0.5,1.,1./), &
                 (/0.,0.,0.5,0.,0.5,0.,0.5,1./), &
                 (/0.,5.,5.,5.,5.,5.,0./), "Right column slightly cooler")
  call check_real_array(err, absolute_positions(3, 8, Pint, KoL, PiL), &
                        (/0.,5.,10.,15.,20.,25.,30.,30./), more="Right column slightly cooler: left positions", thr=0.)
  call collect_error(error, err)
  call check_real_array(err, absolute_positions(3, 8, Pint, KoR, PiR), &
                        (/0.,0.,5.,10.,15.,20.,25.,30./), more="Right column slightly cooler: right positions", thr=0.)
  call collect_error(error, err)
end subroutine test_cont_2

!> Check the continuous neutral surface positions: right column slightly warmer.
subroutine test_cont_3(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real, parameter :: Pint(4) = (/0.,10.,20.,30./) ! Interface positions in both columns [arbitrary]
  real :: PiL(8) ! Fractional positions of the neutral surfaces in the left column [nondim]
  real :: PiR(8) ! Fractional positions of the neutral surfaces in the right column [nondim]
  integer :: KoL(8) ! Indices of the interfaces above the neutral surfaces in the left column
  integer :: KoR(8) ! Indices of the interfaces above the neutral surfaces in the right column
  real :: hEff(7) ! Effective thickness between neutral surfaces [arbitrary]

  call find_neutral_surface_positions_continuous(3, Pint, (/22.,18.,14.,10./), (/0.,0.,0.,0./), &
             (/-1.,-1.,-1.,-1./), (/1.,1.,1.,1./), & ! Left T and S, dRdT and dRdS
             Pint, (/24.,20.,16.,12./), (/0.,0.,0.,0./), &
             (/-1.,-1.,-1.,-1./), (/1.,1.,1.,1./), & ! Right T and S, dRdT and dRdS
             PiL, PiR, KoL, KoR, hEff)
  call check_nsp(error, KoL, KoR, PiL, PiR, hEff, &
                 (/1,1,1,2,2,3,3,3/), (/1,1,2,2,3,3,3,3/), &
                 (/0.,0.,0.5,0.,0.5,0.,0.5,1./), &
                 (/0.,0.5,0.,0.5,0.,0.5,1.,1./), &
                 (/0.,5.,5.,5.,5.,5.,0./), "Right column slightly warmer")
end subroutine test_cont_3

!> Check the continuous neutral surface positions: right column somewhat cooler.
subroutine test_cont_4(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real, parameter :: Pint(4) = (/0.,10.,20.,30./) ! Interface positions in both columns [arbitrary]
  real :: PiL(8) ! Fractional positions of the neutral surfaces in the left column [nondim]
  real :: PiR(8) ! Fractional positions of the neutral surfaces in the right column [nondim]
  integer :: KoL(8) ! Indices of the interfaces above the neutral surfaces in the left column
  integer :: KoR(8) ! Indices of the interfaces above the neutral surfaces in the right column
  real :: hEff(7) ! Effective thickness between neutral surfaces [arbitrary]

  call find_neutral_surface_positions_continuous(3, Pint, (/22.,18.,14.,10./), (/0.,0.,0.,0./), &
             (/-1.,-1.,-1.,-1./), (/1.,1.,1.,1./), & ! Left T and S, dRdT and dRdS
             Pint, (/16.,12.,8.,4./), (/0.,0.,0.,0./), &
             (/-1.,-1.,-1.,-1./), (/1.,1.,1.,1./), & ! Right T and S, dRdT and dRdS
             PiL, PiR, KoL, KoR, hEff)
  call check_nsp(error, KoL, KoR, PiL, PiR, hEff, &
                 (/1,2,2,3,3,3,3,3/), (/1,1,1,1,2,2,3,3/), &
                 (/0.,0.,0.5,0.,0.5,1.,1.,1./), &
                 (/0.,0.,0.,0.5,0.,0.5,0.,1./), &
                 (/0.,0.,5.,5.,5.,0.,0./), "Right column somewhat cooler")
end subroutine test_cont_4

!> Check the continuous neutral surface positions: right column much cooler.
subroutine test_cont_5(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real, parameter :: Pint(4) = (/0.,10.,20.,30./) ! Interface positions in both columns [arbitrary]
  real :: PiL(8) ! Fractional positions of the neutral surfaces in the left column [nondim]
  real :: PiR(8) ! Fractional positions of the neutral surfaces in the right column [nondim]
  integer :: KoL(8) ! Indices of the interfaces above the neutral surfaces in the left column
  integer :: KoR(8) ! Indices of the interfaces above the neutral surfaces in the right column
  real :: hEff(7) ! Effective thickness between neutral surfaces [arbitrary]

  call find_neutral_surface_positions_continuous(3, Pint, (/22.,18.,14.,10./), (/0.,0.,0.,0./), &
             (/-1.,-1.,-1.,-1./), (/1.,1.,1.,1./), & ! Left T and S, dRdT and dRdS
             Pint, (/9.,7.,5.,3./), (/0.,0.,0.,0./), &
             (/-1.,-1.,-1.,-1./), (/1.,1.,1.,1./), & ! Right T and S, dRdT and dRdS
             PiL, PiR, KoL, KoR, hEff)
  call check_nsp(error, KoL, KoR, PiL, PiR, hEff, &
                 (/1,2,3,3,3,3,3,3/), (/1,1,1,1,1,2,3,3/), &
                 (/0.,0.,0.,1.,1.,1.,1.,1./), &
                 (/0.,0.,0.,0.,0.,0.,0.,1./), &
                 (/0.,0.,0.,0.,0.,0.,0./), "Right column much cooler")
end subroutine test_cont_5

!> Check the continuous neutral surface positions: right column with mixed layer.
subroutine test_cont_6(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real, parameter :: Pint(4) = (/0.,10.,20.,30./) ! Interface positions in both columns [arbitrary]
  real :: PiL(8) ! Fractional positions of the neutral surfaces in the left column [nondim]
  real :: PiR(8) ! Fractional positions of the neutral surfaces in the right column [nondim]
  integer :: KoL(8) ! Indices of the interfaces above the neutral surfaces in the left column
  integer :: KoR(8) ! Indices of the interfaces above the neutral surfaces in the right column
  real :: hEff(7) ! Effective thickness between neutral surfaces [arbitrary]

  call find_neutral_surface_positions_continuous(3, Pint, (/22.,18.,14.,10./), (/0.,0.,0.,0./), &
             (/-1.,-1.,-1.,-1./), (/1.,1.,1.,1./), & ! Left T and S, dRdT and dRdS
             Pint, (/14.,14.,10.,2./), (/0.,0.,0.,0./), &
             (/-1.,-1.,-1.,-1./), (/1.,1.,1.,1./), & ! Right T and S, dRdT and dRdS
             PiL, PiR, KoL, KoR, hEff)
  call check_nsp(error, KoL, KoR, PiL, PiR, hEff, &
                 (/1,2,3,3,3,3,3,3/), (/1,1,1,1,2,3,3,3/), &
                 (/0.,0.,0.,0.,0.,1.,1.,1./), &
                 (/0.,0.,0.,0.,0.,0.,0.,1./), &
                 (/0.,0.,0.,0.,10.,0.,0./), "Right column with mixed layer")
end subroutine test_cont_6

!> Check the continuous neutral surface positions: identical columns with mixed layer.
subroutine test_cont_7(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real, parameter :: Pint(4) = (/0.,10.,20.,30./) ! Interface positions in both columns [arbitrary]
  real :: PiL(8) ! Fractional positions of the neutral surfaces in the left column [nondim]
  real :: PiR(8) ! Fractional positions of the neutral surfaces in the right column [nondim]
  integer :: KoL(8) ! Indices of the interfaces above the neutral surfaces in the left column
  integer :: KoR(8) ! Indices of the interfaces above the neutral surfaces in the right column
  real :: hEff(7) ! Effective thickness between neutral surfaces [arbitrary]

  call find_neutral_surface_positions_continuous(3, Pint, (/14.,14.,10.,2./), (/0.,0.,0.,0./), &
             (/-1.,-1.,-1.,-1./), (/1.,1.,1.,1./), & ! Left T and S, dRdT and dRdS
             Pint, (/14.,14.,10.,2./), (/0.,0.,0.,0./), &
             (/-1.,-1.,-1.,-1./), (/1.,1.,1.,1./), & ! Right T and S, dRdT and dRdS
             PiL, PiR, KoL, KoR, hEff)
  call check_nsp(error, KoL, KoR, PiL, PiR, hEff, &
                 (/1,1,2,2,3,3,3,3/), (/1,1,2,2,3,3,3,3/), &
                 (/0.,0.,0.,0.,0.,0.,1.,1./), &
                 (/0.,0.,0.,0.,0.,0.,1.,1./), &
                 (/0.,10.,0.,10.,0.,10.,0./), "Identical columns with mixed layer")
end subroutine test_cont_7

!> Check the continuous neutral surface positions: right column with unstable mixed layer.
subroutine test_cont_8(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real, parameter :: Pint(4) = (/0.,10.,20.,30./) ! Interface positions in both columns [arbitrary]
  real :: PiL(8) ! Fractional positions of the neutral surfaces in the left column [nondim]
  real :: PiR(8) ! Fractional positions of the neutral surfaces in the right column [nondim]
  integer :: KoL(8) ! Indices of the interfaces above the neutral surfaces in the left column
  integer :: KoR(8) ! Indices of the interfaces above the neutral surfaces in the right column
  real :: hEff(7) ! Effective thickness between neutral surfaces [arbitrary]

  call find_neutral_surface_positions_continuous(3, Pint, (/14.,14.,10.,2./), (/0.,0.,0.,0./), &
             (/-1.,-1.,-1.,-1./), (/1.,1.,1.,1./), & ! Left T and S, dRdT and dRdS
             Pint, (/10.,14.,12.,4./), (/0.,0.,0.,0./), &
             (/-1.,-1.,-1.,-1./), (/1.,1.,1.,1./), & ! Right T and S, dRdT and dRdS
             PiL, PiR, KoL, KoR, hEff)
  call check_nsp(error, KoL, KoR, PiL, PiR, hEff, &
                 (/1,2,3,3,3,3,3,3/), (/1,1,1,2,3,3,3,3/), &
                 (/0.,0.,0.,0.,0.,0.,.75,1./), &
                 (/0.,0.,0.,0.,0.,0.25,1.,1./), &
                 (/0.,0.,0.,0.,0.,7.5,0./), "Right column with unstable mixed layer")
end subroutine test_cont_8

!> Check the continuous neutral surface positions: left column with unstable mixed layer.
subroutine test_cont_9(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real, parameter :: Pint(4) = (/0.,10.,20.,30./) ! Interface positions in both columns [arbitrary]
  real :: PiL(8) ! Fractional positions of the neutral surfaces in the left column [nondim]
  real :: PiR(8) ! Fractional positions of the neutral surfaces in the right column [nondim]
  integer :: KoL(8) ! Indices of the interfaces above the neutral surfaces in the left column
  integer :: KoR(8) ! Indices of the interfaces above the neutral surfaces in the right column
  real :: hEff(7) ! Effective thickness between neutral surfaces [arbitrary]

  call find_neutral_surface_positions_continuous(3, Pint, (/10.,14.,12.,4./), (/0.,0.,0.,0./), &
             (/-1.,-1.,-1.,-1./), (/1.,1.,1.,1./), & ! Left T and S, dRdT and dRdS
             Pint, (/14.,14.,10.,2./), (/0.,0.,0.,0./), &
             (/-1.,-1.,-1.,-1./), (/1.,1.,1.,1./), & ! Right T and S, dRdT and dRdS
             PiL, PiR, KoL, KoR, hEff)
  call check_nsp(error, KoL, KoR, PiL, PiR, hEff, &
                 (/1,1,1,2,3,3,3,3/), (/1,2,3,3,3,3,3,3/), &
                 (/0.,0.,0.,0.,0.,0.25,1.,1./), &
                 (/0.,0.,0.,0.,0.,0.,.75,1./), &
                 (/0.,0.,0.,0.,0.,7.5,0./), "Left column with unstable mixed layer")
end subroutine test_cont_9

!> Check the continuous neutral surface positions: two unstable mixed layers.
subroutine test_cont_10(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  real, parameter :: Pint(4) = (/0.,10.,20.,30./) ! Interface positions in both columns [arbitrary]
  real :: PiL(8) ! Fractional positions of the neutral surfaces in the left column [nondim]
  real :: PiR(8) ! Fractional positions of the neutral surfaces in the right column [nondim]
  integer :: KoL(8) ! Indices of the interfaces above the neutral surfaces in the left column
  integer :: KoR(8) ! Indices of the interfaces above the neutral surfaces in the right column
  real :: hEff(7) ! Effective thickness between neutral surfaces [arbitrary]

  call find_neutral_surface_positions_continuous(3, Pint, (/8.,12.,10.,2./), (/0.,0.,0.,0./), &
             (/-1.,-1.,-1.,-1./), (/1.,1.,1.,1./), & ! Left T and S, dRdT and dRdS
             Pint, (/10.,14.,12.,4./), (/0.,0.,0.,0./), &
             (/-1.,-1.,-1.,-1./), (/1.,1.,1.,1./), & ! Right T and S, dRdT and dRdS
             PiL, PiR, KoL, KoR, hEff)
  call check_nsp(error, KoL, KoR, PiL, PiR, hEff, &
                 (/1,1,1,1,2,3,3,3/), (/1,2,3,3,3,3,3,3/), &
                 (/0.,0.,0.,0.,0.,0.,0.75,1./), &
                 (/0.,0.,0.,0.5,0.5,0.5,1.,1./), &
                 (/0.,0.,0.,0.,0.,6.,0./), "Two unstable mixed layers")
end subroutine test_cont_10

!> Check the discontinuous neutral surface positions: identical columns.
subroutine test_disc_1(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: TiL(3,2) ! Cell edge temperatures in the left column [degC]
  real :: TiR(3,2) ! Cell edge temperatures in the right column [degC]

  TiL(1,:) = (/ 22.00, 18.00 /)
  TiL(2,:) = (/ 18.00, 14.00 /)
  TiL(3,:) = (/ 14.00, 10.00 /)
  TiR(1,:) = (/ 22.00, 18.00 /)
  TiR(2,:) = (/ 18.00, 14.00 /)
  TiR(3,:) = (/ 14.00, 10.00 /)
  call check_discontinuous(error, TiL, TiR, &
    (/ 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3 /), & ! KoL
    (/ 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3, 3 /), & ! KoR
    (/ 0.00, 0.00, 1.00, 1.00, 0.00, 0.00, 1.00, 1.00, 0.00, 0.00, 1.00, 1.00 /), & ! PoL
    (/ 0.00, 0.00, 1.00, 0.00, 0.00, 0.00, 1.00, 0.00, 0.00, 0.00, 1.00, 1.00 /), & ! PoR
    (/ 0.00, 10.00, 0.00, 0.00, 0.00, 10.00, 0.00, 0.00, 0.00, 10.00, 0.00 /), & ! hEff
    "Identical Columns")
end subroutine test_disc_1

!> Check the discontinuous neutral surface positions: right slightly cooler.
subroutine test_disc_2(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: TiL(3,2) ! Cell edge temperatures in the left column [degC]
  real :: TiR(3,2) ! Cell edge temperatures in the right column [degC]

  TiL(1,:) = (/ 22.00, 18.00 /)
  TiL(2,:) = (/ 18.00, 14.00 /)
  TiL(3,:) = (/ 14.00, 10.00 /)
  TiR(1,:) = (/ 20.00, 16.00 /)
  TiR(2,:) = (/ 16.00, 12.00 /)
  TiR(3,:) = (/ 12.00, 8.00 /)
  call check_discontinuous(error, TiL, TiR, &
    (/ 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3, 3 /), & ! KoL
    (/ 1, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3 /), & ! KoR
    (/ 0.00, 0.50, 1.00, 0.00, 0.50, 0.50, 1.00, 0.00, 0.50, 0.50, 1.00, 1.00 /), & ! PoL
    (/ 0.00, 0.00, 0.50, 0.50, 1.00, 0.00, 0.50, 0.50, 1.00, 0.00, 0.50, 1.00 /), & ! PoR
    (/ 0.00, 5.00, 0.00, 5.00, 0.00, 5.00, 0.00, 5.00, 0.00, 5.00, 0.00 /), & ! hEff
    "Right slightly cooler")
end subroutine test_disc_2

!> Check the discontinuous neutral surface positions: left slightly cooler.
subroutine test_disc_3(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: TiL(3,2) ! Cell edge temperatures in the left column [degC]
  real :: TiR(3,2) ! Cell edge temperatures in the right column [degC]

  TiL(1,:) = (/ 20.00, 16.00 /)
  TiL(2,:) = (/ 16.00, 12.00 /)
  TiL(3,:) = (/ 12.00, 8.00 /)
  TiR(1,:) = (/ 22.00, 18.00 /)
  TiR(2,:) = (/ 18.00, 14.00 /)
  TiR(3,:) = (/ 14.00, 10.00 /)
  call check_discontinuous(error, TiL, TiR, &
    (/ 1, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3 /), & ! KoL
    (/ 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3, 3 /), & ! KoR
    (/ 0.00, 0.00, 0.50, 0.50, 1.00, 0.00, 0.50, 0.50, 1.00, 0.00, 0.50, 1.00 /), & ! PoL
    (/ 0.00, 0.50, 1.00, 0.00, 0.50, 0.50, 1.00, 0.00, 0.50, 0.50, 1.00, 1.00 /), & ! PoR
    (/ 0.00, 5.00, 0.00, 5.00, 0.00, 5.00, 0.00, 5.00, 0.00, 5.00, 0.00 /), & ! hEff
    "Left slightly cooler")
end subroutine test_disc_3

!> Check the discontinuous neutral surface positions: right more strongly stratified.
subroutine test_disc_4(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: TiL(3,2) ! Cell edge temperatures in the left column [degC]
  real :: TiR(3,2) ! Cell edge temperatures in the right column [degC]

  TiL(1,:) = (/ 22.00, 20.00 /)
  TiL(2,:) = (/ 18.00, 16.00 /)
  TiL(3,:) = (/ 14.00, 12.00 /)
  TiR(1,:) = (/ 32.00, 24.00 /)
  TiR(2,:) = (/ 22.00, 14.00 /)
  TiR(3,:) = (/ 12.00, 4.00 /)
  call check_discontinuous(error, TiL, TiR, &
    (/ 1, 1, 1, 1, 1, 2, 2, 3, 3, 3, 3, 3 /), & ! KoL
    (/ 1, 1, 2, 2, 2, 2, 2, 2, 3, 3, 3, 3 /), & ! KoR
    (/ 0.00, 0.00, 0.00, 0.00, 1.00, 0.00, 1.00, 0.00, 0.00, 1.00, 1.00, 1.00 /), & ! PoL
    (/ 0.00, 1.00, 0.00, 0.00, 0.25, 0.50, 0.75, 1.00, 0.00, 0.00, 0.00, 1.00 /), & ! PoR
    (/ 0.00, 0.00, 0.00, 4.00, 0.00, 4.00, 0.00, 0.00, 0.00, 0.00, 0.00 /), & ! hEff
    "Right more strongly stratified")
end subroutine test_disc_4

!> Check the discontinuous neutral surface positions: deep mixed layer on the right.
subroutine test_disc_5(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: TiL(3,2) ! Cell edge temperatures in the left column [degC]
  real :: TiR(3,2) ! Cell edge temperatures in the right column [degC]

  TiL(1,:) = (/ 22.00, 18.00 /)
  TiL(2,:) = (/ 18.00, 14.00 /)
  TiL(3,:) = (/ 14.00, 10.00 /)
  TiR(1,:) = (/ 14.00, 14.00 /)
  TiR(2,:) = (/ 14.00, 14.00 /)
  TiR(3,:) = (/ 12.00, 8.00 /)
  call check_discontinuous(error, TiL, TiR, &
    (/ 1, 1, 1, 1, 1, 1, 2, 2, 3, 3, 3, 3 /), & ! KoL
    (/ 1, 1, 2, 2, 3, 3, 3, 3, 3, 3, 3, 3 /), & ! KoR
    (/ 0.00, 0.00, 0.00, 0.00, 0.00, 1.00, 0.00, 1.00, 0.00, 0.50, 1.00, 1.00 /), & ! PoL
    (/ 0.00, 1.00, 0.00, 1.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.50, 1.00 /), & ! PoR
    (/ 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 5.00, 0.00 /), & ! hEff
    "Deep Mixed layer on the right")
end subroutine test_disc_5

!> Check the discontinuous neutral surface positions: right unstratified column.
subroutine test_disc_6(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: TiL(3,2) ! Cell edge temperatures in the left column [degC]
  real :: TiR(3,2) ! Cell edge temperatures in the right column [degC]

  TiL(1,:) = (/ 14.00, 14.00 /)
  TiL(2,:) = (/ 14.00, 12.00 /)
  TiL(3,:) = (/ 10.00, 8.00 /)
  TiR(1,:) = (/ 14.00, 14.00 /)
  TiR(2,:) = (/ 14.00, 14.00 /)
  TiR(3,:) = (/ 14.00, 14.00 /)
  call check_discontinuous(error, TiL, TiR, &
    (/ 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 3 /), & ! KoL
    (/ 1, 1, 1, 1, 2, 2, 3, 3, 3, 3, 3, 3 /), & ! KoR
    (/ 0.00, 1.00, 1.00, 1.00, 1.00, 1.00, 1.00, 1.00, 1.00, 1.00, 1.00, 1.00 /), & ! PoL
    (/ 0.00, 0.00, 0.00, 1.00, 0.00, 1.00, 0.00, 1.00, 1.00, 1.00, 1.00, 1.00 /), & ! PoR
    (/ 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00 /), & ! hEff
    "Right unstratified column")
end subroutine test_disc_6

!> Check the discontinuous neutral surface positions: right unstratified column.
subroutine test_disc_7(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: TiL(3,2) ! Cell edge temperatures in the left column [degC]
  real :: TiR(3,2) ! Cell edge temperatures in the right column [degC]

  TiL(1,:) = (/ 14.00, 14.00 /)
  TiL(2,:) = (/ 14.00, 12.00 /)
  TiL(3,:) = (/ 10.00, 8.00 /)
  TiR(1,:) = (/ 14.00, 14.00 /)
  TiR(2,:) = (/ 14.00, 14.00 /)
  TiR(3,:) = (/ 12.00, 4.00 /)
  call check_discontinuous(error, TiL, TiR, &
    (/ 1, 1, 1, 1, 1, 1, 2, 2, 2, 3, 3, 3 /), & ! KoL
    (/ 1, 1, 1, 1, 2, 2, 3, 3, 3, 3, 3, 3 /), & ! KoR
    (/ 0.00, 1.00, 1.00, 1.00, 1.00, 1.00, 0.00, 1.00, 1.00, 0.00, 1.00, 1.00 /), & ! PoL
    (/ 0.00, 0.00, 0.00, 1.00, 0.00, 1.00, 0.00, 0.00, 0.00, 0.25, 0.50, 1.00 /), & ! PoR
    (/ 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 4.00, 0.00 /), & ! hEff
    "Right unstratified column")
end subroutine test_disc_7

!> Check the discontinuous neutral surface positions: identical columns with mixed layer.
subroutine test_disc_8(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: TiL(3,2) ! Cell edge temperatures in the left column [degC]
  real :: TiR(3,2) ! Cell edge temperatures in the right column [degC]

  TiL(1,:) = (/ 14.00, 14.00 /)
  TiL(2,:) = (/ 14.00, 10.00 /)
  TiL(3,:) = (/ 10.00, 2.00 /)
  TiR(1,:) = (/ 14.00, 14.00 /)
  TiR(2,:) = (/ 14.00, 10.00 /)
  TiR(3,:) = (/ 10.00, 2.00 /)
  call check_discontinuous(error, TiL, TiR, &
    (/ 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3 /), & ! KoL
    (/ 1, 1, 1, 1, 2, 2, 2, 3, 3, 3, 3, 3 /), & ! KoR
    (/ 0.00, 1.00, 1.00, 1.00, 0.00, 0.00, 1.00, 1.00, 0.00, 0.00, 1.00, 1.00 /), & ! PoL
    (/ 0.00, 0.00, 0.00, 1.00, 0.00, 0.00, 1.00, 0.00, 0.00, 0.00, 1.00, 1.00 /), & ! PoR
    (/ 0.00, 0.00, 0.00, 0.00, 0.00, 10.00, 0.00, 0.00, 0.00, 10.00, 0.00 /), & ! hEff
    "Identical columns with mixed layer")
end subroutine test_disc_8

!> Check the discontinuous neutral surface positions: left interior unstratified.
subroutine test_disc_9(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: TiL(3,2) ! Cell edge temperatures in the left column [degC]
  real :: TiR(3,2) ! Cell edge temperatures in the right column [degC]

  TiL(1,:) = (/ 14.00, 12.00 /)
  TiL(2,:) = (/ 10.00, 10.00 /)
  TiL(3,:) = (/ 8.00, 2.00 /)
  TiR(1,:) = (/ 14.00, 12.00 /)
  TiR(2,:) = (/ 12.00, 8.00 /)
  TiR(3,:) = (/ 8.00, 2.00 /)
  call check_discontinuous(error, TiL, TiR, &
    (/ 1, 1, 1, 1, 2, 2, 3, 3, 3, 3, 3, 3 /), & ! KoL
    (/ 1, 1, 1, 2, 2, 2, 2, 2, 2, 3, 3, 3 /), & ! KoR
    (/ 0.00, 0.00, 1.00, 1.00, 0.00, 1.00, 0.00, 0.00, 0.00, 0.00, 1.00, 1.00 /), & ! PoL
    (/ 0.00, 0.00, 1.00, 0.00, 0.00, 0.00, 0.00, 1.00, 1.00, 0.00, 1.00, 1.00 /), & ! PoR
    (/ 0.00, 10.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 10.00, 0.00 /), & ! hEff
    "Left interior unstratified")
end subroutine test_disc_9

!> Check the discontinuous neutral surface positions: left mixed layer, right unstable interior.
subroutine test_disc_10(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: TiL(3,2) ! Cell edge temperatures in the left column [degC]
  real :: TiR(3,2) ! Cell edge temperatures in the right column [degC]

  TiL(1,:) = (/ 12.00, 12.00 /)
  TiL(2,:) = (/ 12.00, 10.00 /)
  TiL(3,:) = (/ 10.00, 6.00 /)
  TiR(1,:) = (/ 12.00, 10.00 /)
  TiR(2,:) = (/ 10.00, 12.00 /)
  TiR(3,:) = (/ 8.00, 4.00 /)
  call check_discontinuous(error, TiL, TiR, &
    (/ 1, 1, 2, 2, 2, 3, 3, 3, 3, 3, 3, 3 /), & ! KoL
    (/ 1, 1, 1, 1, 1, 1, 2, 2, 3, 3, 3, 3 /), & ! KoR
    (/ 0.00, 1.00, 0.00, 0.00, 1.00, 0.00, 0.00, 0.00, 0.00, 0.50, 1.00, 1.00 /), & ! PoL
    (/ 0.00, 0.00, 0.00, 0.00, 1.00, 1.00, 0.00, 1.00, 0.00, 0.00, 0.50, 1.00 /), & ! PoR
    (/ 0.00, 0.00, 0.00, 10.00, 0.00, 0.00, 0.00, 0.00, 0.00, 5.00, 0.00 /), & ! hEff
    "Left mixed layer, Right unstable interior")
end subroutine test_disc_10

!> Check the discontinuous neutral surface positions: left thick mixed layer, right unstable mixed.
subroutine test_disc_11(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: TiL(3,2) ! Cell edge temperatures in the left column [degC]
  real :: TiR(3,2) ! Cell edge temperatures in the right column [degC]

  TiL(1,:) = (/ 14.00, 14.00 /)
  TiL(2,:) = (/ 10.00, 10.00 /)
  TiL(3,:) = (/ 8.00, 6.00 /)
  TiR(1,:) = (/ 10.00, 14.00 /)
  TiR(2,:) = (/ 16.00, 16.00 /)
  TiR(3,:) = (/ 12.00, 4.00 /)
  call check_discontinuous(error, TiL, TiR, &
    (/ 1, 1, 2, 2, 2, 2, 2, 2, 3, 3, 3, 3 /), & ! KoL
    (/ 1, 1, 1, 1, 1, 1, 2, 2, 3, 3, 3, 3 /), & ! KoR
    (/ 0.00, 1.00, 0.00, 1.00, 1.00, 1.00, 1.00, 1.00, 0.00, 0.00, 1.00, 1.00 /), & ! PoL
    (/ 0.00, 0.00, 0.00, 0.00, 0.00, 1.00, 0.00, 1.00, 0.00, 0.50, 0.75, 1.00 /), & ! PoR
    (/ 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 4.00, 0.00 /), & ! hEff
    "Left thick mixed layer, Right unstable mixed")
end subroutine test_disc_11

!> Check the discontinuous neutral surface positions: unstable mixed layers, left cooler.
subroutine test_disc_12(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: TiL(3,2) ! Cell edge temperatures in the left column [degC]
  real :: TiR(3,2) ! Cell edge temperatures in the right column [degC]

  TiL(1,:) = (/ 8.00, 12.00 /)
  TiL(2,:) = (/ 12.00, 10.00 /)
  TiL(3,:) = (/ 8.00, 4.00 /)
  TiR(1,:) = (/ 10.00, 14.00 /)
  TiR(2,:) = (/ 14.00, 12.00 /)
  TiR(3,:) = (/ 10.00, 6.00 /)
  call check_discontinuous(error, TiL, TiR, &
    (/ 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3 /), & ! KoL
    (/ 1, 1, 1, 1, 2, 2, 2, 3, 3, 3, 3, 3 /), & ! KoR
    (/ 0.00, 1.00, 1.00, 1.00, 0.00, 0.00, 0.00, 1.00, 0.00, 0.00, 0.50, 1.00 /), & ! PoL
    (/ 0.00, 0.00, 0.00, 1.00, 0.00, 1.00, 1.00, 0.00, 0.00, 0.50, 1.00, 1.00 /), & ! PoR
    (/ 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 5.00, 0.00 /), & ! hEff
    "Unstable mixed layers, left cooler")
end subroutine test_disc_12

!> Check find_neutral_pos_linear for a variety of linearized equations of state.
subroutine test_linear_pos(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(error_type), allocatable :: err ! The result of a single check
  type(neutral_diffusion_CS) :: CS ! Neutral diffusion control structure

  allocate(CS%EOS)
  call EOS_manual_init(CS%EOS, form_of_EOS=EOS_LINEAR, dRho_dT=-1., dRho_dS=2.)
  ! Tests for linearized version of searching the layer for neutral surface position
  CS%delta_rho_form = 'mid_pressure'
  CS%neutral_pos_method = 1
  CS%ref_pres = -1.
  CS%max_iter = 10
  ! Unit tests require explicit initialization of tolerance
  CS%Drho_tol = 0.
  CS%x_tol = 0.

  ! EOS linear in T, uniform alpha
  call check_real(err, find_neutral_pos_linear(CS, 0., 10., 35., -0.2, 0., -0.2, 0., -0.2, 0., &
                                               (/12.,-4./), (/34.,0./)), 0.5, &
                  more="Temp Uniform Linearized Alpha/Beta", thr=2.*epsilon(1.))
  call collect_error(error, err)
  ! EOS linear in S, uniform beta
  call check_real(err, find_neutral_pos_linear(CS, 0., 10., 35., 0., 0.8, 0., 0.8, 0., 0.8, &
                                               (/12.,0./), (/34.,2./)), 0.5, &
                  more="Salt Uniform Linearized Alpha/Beta", thr=2.*epsilon(1.))
  call collect_error(error, err)
  ! EOS linear in T/S, uniform alpha/beta
  call check_real(err, find_neutral_pos_linear(CS, 0., 10., 35., -0.5, 0.5, -0.5, 0.5, -0.5, 0.5, &
                                               (/12.,-4./), (/34.,2./)), 0.5, &
                  more="Temp/salt Uniform Linearized Alpha/Beta", thr=2.*epsilon(1.))
  call collect_error(error, err)
  ! EOS linear in T, insensitive to So
  call check_real(err, find_neutral_pos_linear(CS, 0., 10., 35., -0.2, 0., -0.4, 0., -0.6, 0., &
                                               (/12.,-4./), (/34.,0./)), 0.5, &
                  more="Temp stratified Linearized Alpha/Beta", thr=2.*epsilon(1.))
  call collect_error(error, err)
  ! EOS linear in S, insensitive to T
  call check_real(err, find_neutral_pos_linear(CS, 0., 10., 35., 0., 0.8, 0., 1.0, 0., 0.5, &
                                               (/12.,0./), (/34.,2./)), 0.5, &
                  more="Salt stratified Linearized Alpha/Beta", thr=2.*epsilon(1.))
  call collect_error(error, err)

  deallocate(CS%EOS)
end subroutine test_linear_pos

!> Check the neutral surface positions between two discontinuous columns, each with three layers of
!! thickness 10, a linear equation of state that depends only on temperature, and no salinity.
subroutine check_discontinuous(error, TiL, TiR, KoL0, KoR0, PoL0, PoR0, hEff0, title)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  real,             intent(in) :: TiL(3,2)  !< Cell edge temperatures in the left column [degC]
  real,             intent(in) :: TiR(3,2)  !< Cell edge temperatures in the right column [degC]
  integer,          intent(in) :: KoL0(12)  !< Expected index of the layer in the left column
  integer,          intent(in) :: KoR0(12)  !< Expected index of the layer in the right column
  real,             intent(in) :: PoL0(12)  !< Expected fractional positions in the left column [nondim]
  real,             intent(in) :: PoR0(12)  !< Expected fractional positions in the right column [nondim]
  real,             intent(in) :: hEff0(11) !< Expected effective thicknesses between neutral surfaces [arbitrary]
  character(len=*), intent(in) :: title     !< A label for this set of checks
  ! Local variables
  integer, parameter :: nk = 3 ! The number of layers in each column
  type(neutral_diffusion_CS) :: CS ! Neutral diffusion control structure
  real, dimension(nk)   :: Sl, Sr ! Layer salinities [ppt]
  real, dimension(nk)   :: hL, hR ! Layer thicknesses [arbitrary]
  real, dimension(nk,2) :: SiL, SiR ! Cell edge salinities [ppt]
  real, dimension(nk,2) :: Pres_l, Pres_r ! Interface pressures [arbitrary]
  real, dimension(nk,2) :: ppoly_T_l, ppoly_T_r ! Linear reconstruction for T [degC]
  real, dimension(nk,2) :: ppoly_S_l, ppoly_S_r ! Linear reconstruction for S [ppt]
  logical, dimension(nk) :: stable_l, stable_r ! True where the cell is stably stratified
  integer :: KoL(12), KoR(12) ! Index of the layer where the interface is found in the left and right columns
  real :: PoL(12), PoR(12) ! Fractional position of neutral surface within layer KoL of the left column
                           ! or KoR of the right column [nondim]
  real :: hEff(11) ! Effective thickness between two neutral surfaces [arbitrary]
  integer :: k

  ! Salinity is 0 for all these tests
  allocate(CS%EOS)
  call EOS_manual_init(CS%EOS, form_of_EOS=EOS_LINEAR, dRho_dT=-1., dRho_dS=0.)
  Sl(:) = 0. ; Sr(:) = 0. ; SiL(:,:) = 0. ; SiR(:,:) = 0.
  ppoly_T_l(:,:) = 0. ; ppoly_T_r(:,:) = 0.
  ppoly_S_l(:,:) = 0. ; ppoly_S_r(:,:) = 0.
  ! Initialize any control structures needed for unit tests
  CS%ref_pres = -1.

  hL = (/10.,10.,10./) ; hR = (/10.,10.,10./)
  Pres_l(1,1) = 0. ; Pres_l(1,2) = hL(1) ; Pres_r(1,1) = 0. ; Pres_r(1,2) = hR(1)
  do k = 2,nk
    Pres_l(k,1) = Pres_l(k-1,2)
    Pres_l(k,2) = Pres_l(k,1) + hL(k)
    Pres_r(k,1) = Pres_r(k-1,2)
    Pres_r(k,2) = Pres_r(k,1) + hR(k)
  enddo
  CS%delta_rho_form = 'mid_pressure'
  CS%neutral_pos_method = 1

  call mark_unstable_cells( CS, nk, TiL, SiL, Pres_l, stable_l )
  call mark_unstable_cells( CS, nk, TiR, SiR, Pres_r, stable_r )
  call find_neutral_surface_positions_discontinuous(CS, nk, Pres_l, hL, TiL, SiL, ppoly_T_l, ppoly_S_l, stable_l, &
           Pres_r, hR, TiR, SiR, ppoly_T_r, ppoly_S_r, stable_r, PoL, PoR, KoL, KoR, hEff)
  call check_nsp(error, KoL, KoR, PoL, PoR, hEff, KoL0, KoR0, PoL0, PoR0, hEff0, title)

  deallocate(CS%EOS)
end subroutine check_discontinuous

!> Check the output of a search for neutral surface positions against the expected values.  Every
!! comparison is exact and each of the five output arrays is reported separately.
subroutine check_nsp(error, KoL, KoR, pL, pR, hEff, KoL0, KoR0, pL0, pR0, hEff0, title)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  integer,          intent(in) :: KoL(:)   !< Index of first left interface above neutral surface
  integer,          intent(in) :: KoR(:)   !< Index of first right interface above neutral surface
  real,             intent(in) :: pL(:)    !< Fractional position of neutral surface within layer
                                           !! KoL of left column [nondim]
  real,             intent(in) :: pR(:)    !< Fractional position of neutral surface within layer
                                           !! KoR of right column [nondim]
  real,             intent(in) :: hEff(:)  !< Effective thickness between two neutral surfaces [arbitrary]
  integer,          intent(in) :: KoL0(:)  !< Correct value for KoL
  integer,          intent(in) :: KoR0(:)  !< Correct value for KoR
  real,             intent(in) :: pL0(:)   !< Correct value for pL [nondim]
  real,             intent(in) :: pR0(:)   !< Correct value for pR [nondim]
  real,             intent(in) :: hEff0(:) !< Correct value for hEff [arbitrary]
  character(len=*), intent(in) :: title    !< A label for this set of checks
  ! Local variables
  type(error_type), allocatable :: err ! The result of a single check

  call check_int_array(err, KoL, KoL0, trim(title)//": KoL")
  call collect_error(error, err)
  call check_int_array(err, KoR, KoR0, trim(title)//": KoR")
  call collect_error(error, err)
  call check_real_array(err, pL, pL0, more=trim(title)//": pL", thr=0.)
  call collect_error(error, err)
  call check_real_array(err, pR, pR0, more=trim(title)//": pR", thr=0.)
  call collect_error(error, err)
  call check_real_array(err, hEff, hEff0, more=trim(title)//": hEff", thr=0.)
  call collect_error(error, err)
end subroutine check_nsp

!> Check that an integer array matches the expected values, reporting the first element that differs.
subroutine check_int_array(error, actual, expected, more)
  type(error_type), allocatable, intent(out) :: error !< Failure, if any
  integer,          intent(in) :: actual(:)   !< The values being tested
  integer,          intent(in) :: expected(:) !< The expected values
  character(len=*), intent(in) :: more        !< Context added to any failure message
  ! Local variables
  integer :: n ! An index

  if (size(actual) /= size(expected)) then
    call test_failed(error, "Integer array size mismatch", "expected "//to_string(size(expected))// &
                     " elements but got "//to_string(size(actual)), more)
    return
  endif
  do n = 1, size(actual)
    if (actual(n) /= expected(n)) then
      call test_failed(error, "Integer array mismatch", "element "//to_string(n)//", expected "// &
                       to_string(expected(n))//" but got "//to_string(actual(n)), more)
      return
    endif
  enddo
end subroutine check_int_array

end module MOM_neutral_diffusion_tests
