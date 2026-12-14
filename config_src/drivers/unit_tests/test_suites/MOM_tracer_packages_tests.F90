! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the passive tracer packages that are used through MOM_tracer_flow_control, other than the ideal age, dye
!! and oil packages: the example tracer, the DOME, ISOMIP, RGC, advection test, boundary impulse, pseudo-salt,
!! NeverWorld2 and dyed open boundary tracers, and the packages that are turned off when their libraries are not
!! available.
!!
!! The domain has 4 x 3 columns of 100 km and 5 layers that are each 200 m thick, with the tracer points at
!! longitudes 50, 150, 250 and 350 km and latitudes -100, 0 and 100 km.  The time step is one day.  Most of the
!! packages have initial conditions that are given by formulas, which are compared with values that are worked out
!! for the cells of this grid.  The column physics of every package is a vertical diffusion that conserves the
!! integral of the tracer over the column when the water that is entrained into a layer from above is the water
!! that is entrained into the layer above from below, and that leaves the tracer unchanged when there is no
!! entrainment and no surface flux.
module MOM_tracer_packages_tests

use MOM_CFC_cap, only : get_solubility, comp_CFC_schmidt
use MOM_error_handler, only : MOM_error, FATAL
use MOM_ALE_sponge, only : apply_ALE_sponge
use MOM_init_test_files, only : write_lonlatz_file
use MOM_interpolate, only : time_interp_external_init
use MOM_time_manager, only : set_calendar_type, GREGORIAN
use netcdf, only : nf90_create, nf90_def_dim, nf90_def_var, nf90_put_att, nf90_enddef, nf90_put_var, nf90_close
use netcdf, only : nf90_strerror, NF90_CLOBBER, NF90_DOUBLE, NF90_NOERR, NF90_UNLIMITED
use MOM_sponge, only : apply_sponge
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, check_real_array, remove_file
use MOM_tracer_pkg_utils, only : pkg_type, pkg_setup, pkg_end, pkg_step, pkg_surface, pkg_check, pkg_reinit, pkg_forcing
use MOM_tracer_pkg_utils, only : pkg_get, pkg_put, pkg_stocks, pkg_inventory
use MOM_variables, only : thermo_var_ptrs
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, write_ic_file, check_ic

real, parameter :: pi = 4.0*atan(1.0) !< The ratio of the circumference of a circle to its diameter [nondim]

contains

!> Collect the tests of the tracer packages
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("the example tracer has a stripe and its column physics conserves the tracer", &
                 test_tracer_example), &
    new_unittest("the DOME tracers have stripes in latitude and sheets in depth", test_DOME), &
    new_unittest("the advection test tracers have the shapes of the standard test functions", &
                 test_advection_test), &
    new_unittest("the tracers that are conserved by the column physics keep their inventory when mixed", &
                 test_mixing), &
    new_unittest("the ISOMIP tracer is injected where the ice shelf melts", test_ISOMIP), &
    new_unittest("the RGC tracer is held at one in the surface layer of the shelf", test_RGC), &
    new_unittest("the RGC tracer registers with an ALE sponge in the eastern part of the domain", test_RGC_ALE), &
    new_unittest("the boundary impulse tracer is injected in the surface layer for the source time", &
                 test_boundary_impulse), &
    new_unittest("the pseudo-salt tracer starts as the salinity and follows its fluxes", test_pseudo_salt), &
    new_unittest("the NeverWorld2 tracers are restored to the sine of the longitude, the latitude and the depth", &
                 test_nw2), &
    new_unittest("the dyed open boundary tracers start at zero and are conserved", test_dyed_obc), &
    new_unittest("tracers are read from a file", test_IC_files), &
    new_unittest("the example, DOME and RGC tracers register with a sponge that restores them to their targets", &
                 test_sponge), &
    new_unittest("the CFC tracers are forced by the difference from the equilibrium with the atmosphere", &
                 test_CFC_cap) ]
end subroutine collect_tests

!> Check the assumptions about the grid that the expected values of the tests rest on
subroutine check_grid(error, p)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  type(pkg_type),   intent(in) :: p !< The setup
  integer :: i, j

  i = p%fx%G%isc + 1 ; j = p%fx%G%jsc + 1
  call check_real(error, p%fx%G%geoLonT(i,j), 150.0, more="longitude of the second column", thr=1.0e-9)
  call check_real(error, p%fx%G%geoLatT(i,j), 0.0, more="latitude of the second row", thr=1.0e-9)
  call check_real(error, p%fx%G%areaT(i,j)*p%fx%US%L_to_m**2, 1.0e10, more="area of a cell", rel=.true., thr=1.0e-9)
end subroutine check_grid

!> Make the entrainment fluxes of a setup those of a mixing that conserves the water: the water that is entrained into
!! layer k+1 from above is the water that is entrained into layer k from below.
subroutine set_mixing(p)
  type(pkg_type), intent(inout) :: p !< The setup, whose entrainment fluxes are set
  integer :: k

  p%ea(:,:,:) = 0.0 ; p%eb(:,:,:) = 0.0
  do k=1,p%fx%GV%ke-1
    p%eb(:,:,k) = 20.0*real(k) * p%fx%GV%m_to_H
    p%ea(:,:,k+1) = p%eb(:,:,k)
  enddo
end subroutine set_mixing

!> The example tracer starts at 1e-20 plus a stripe, which is between zero and a half and does not depend on the
!! depth or the longitude, and its column physics, which solves the same equations as the standard vertical diffusion,
!! keeps the column inventory.  Its one stock has the name and units of its tracer.
!!
!! The stripe is computed in the initialization with the longitude index of the last loop that ran, which is not
!! defined at that point, so its location is not tested.
subroutine test_tracer_example(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(pkg_type), target :: p
  real, allocatable :: tr(:,:,:), before(:,:,:), expected(:,:,:) ! The tracer and its values before mixing [kg kg-1]
  real :: values(5) ! The stocks [kg kg-1 kg]
  character(len=40) :: names(5), units(5) ! The names and units of the stocks
  integer :: i, j, k, n

  call pkg_setup(p, "pkg_example", [character(len=60) :: 'USE_USER_TRACER_EXAMPLE = True', &
                 'TRACER_EXAMPLE_STRIPE_WIDTH = 100000.0', 'TRACER_EXAMPLE_STRIPE_LAT = 0.0'])
  call check(error, p%tr_Reg%ntr, 1, more="one tracer is registered")
  tr = pkg_get(p, "tr1")
  do j=p%fx%G%jsc,p%fx%G%jec ; do i=p%fx%G%isc,p%fx%G%iec
    call check(error, (tr(i,j,1) >= 1.0e-20) .and. (tr(i,j,1) <= 0.5 + 1.0e-20), .true., &
               more="the stripe is between zero and a half")
    do k=2,p%fx%GV%ke
      call check_real(error, tr(i,j,k), tr(i,j,1), more="the stripe does not depend on depth", thr=0.0)
    enddo
  enddo ; enddo

  ! A profile with a different value in each layer
  allocate(before, mold=tr) ; allocate(expected, mold=tr)
  do k=1,p%fx%GV%ke ; before(:,:,k) = real(k)**2 ; enddo
  call pkg_put(p, "tr1", before)
  call set_mixing(p)
  call pkg_step(p)
  tr = pkg_get(p, "tr1")
  call check_real(error, pkg_inventory(p, tr), pkg_inventory(p, before), more="mixing conserves the inventory", &
                  rel=.true., thr=1.0e-12)
  call check(error, maxval(abs(tr(p%fx%G%isc:p%fx%G%iec,p%fx%G%jsc:p%fx%G%jec,:) - &
                               before(p%fx%G%isc:p%fx%G%iec,p%fx%G%jsc:p%fx%G%jec,:))) > 0.1, .true., &
             more="mixing changes the profile")
  call check(error, tr(p%fx%G%isc,p%fx%G%jsc,1) > before(p%fx%G%isc,p%fx%G%jsc,1), .true., &
             more="the top layer takes up tracer from below")

  ! The step that is given the limits on the surface fluxes mixes the tracer in the same way, as this package does
  ! not apply any surface flux
  expected = tr
  call pkg_put(p, "tr1", before)
  call pkg_step(p, evap=.true.)
  call pkg_check(error, p, pkg_get(p, "tr1"), expected, more="a step with limits on the surface fluxes is the same", &
                 thr=1.0e-12)

  call pkg_put(p, "tr1", before)
  p%ea(:,:,:) = 0.0 ; p%eb(:,:,:) = 0.0
  call pkg_step(p)
  tr = pkg_get(p, "tr1")
  call pkg_check(error, p, tr, before, more="with no entrainment the tracer is unchanged", thr=1.0e-12)

  call pkg_surface(p)
  call pkg_stocks(p, values, names, units, n)
  call check(error, n, 1, more="one stock")
  call check(error, trim(names(1)), "tr1", more="name of the stock")
  call check(error, trim(units(1)), "kg kg-1 kg", more="units of the stock")
  call check_real(error, values(1), pkg_inventory(p, tr), more="the stock is the mass-weighted integral", &
                  rel=.true., thr=1.0e-10)
  call pkg_end(p)
end subroutine test_tracer_example

!> The DOME tracers are 1e-20 plus the stripes and sheets of tracer.  Tracer m = 2 to 6 is one in the stripe of latitude
!! from the start of the first stripe, -150 km, plus (m - 2) to (m - 1) widths of 100 km: tracers 2, 3 and 4 are in the
!! first, second and third rows of cells, and tracers 5 and 6 are in no cell.  Tracer m = 7 to 11 is one in a sheet that
!! is 150 m thick, starting at (m - 6) times 300 m below the surface, which is spread over the layers that it overlaps
!! as a fraction of their thickness, so the sheets are 0.5 and 0.25 in the layers 2 and 3, 0 and 0.75 in layers 3 and
!! 4, and 0.5 in layer 5, the last one being cut by the bottom, which is at 1000 m, so that only 100 m of it is in the
!! water, and the others are not in the water.
subroutine test_DOME(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(pkg_type), target :: p
  real, allocatable :: tr(:,:,:), expected(:,:,:) ! The tracer and its expected value [kg kg-1]
  real :: dz_sum ! The integral of the sheet over the depth [m]
  integer :: m, k
  character(len=8) :: name
  real, parameter :: bg = 1.0e-20 ! The initial value of the tracers [kg kg-1]

  call pkg_setup(p, "pkg_DOME", [character(len=60) :: 'USE_DOME_TRACER = True', &
                 'DOME_TRACER_STRIPE_WIDTH = 100.0', 'DOME_TRACER_STRIPE_LAT = -150.0', &
                 'DOME_TRACER_SHEET_SPACING = 300.0'])
  call check_grid(error, p)
  call check(error, p%tr_Reg%ntr, 11, more="eleven tracers are registered")
  tr = pkg_get(p, "tr_D1")
  allocate(expected, mold=tr)
  expected(:,:,:) = bg
  call pkg_check(error, p, tr, expected, more="the first DOME tracer is uniform", thr=1.0e-30)

  do m=2,6
    write(name, '("tr_D",I0)') m
    tr = pkg_get(p, trim(name))
    expected(:,:,:) = bg
    if (m <= 4) expected(:,p%fx%G%jsc+m-2,:) = bg + 1.0
    call pkg_check(error, p, tr, expected, more="the stripe of "//trim(name), thr=1.0e-14)
  enddo

  expected(:,:,:) = bg
  tr = pkg_get(p, "tr_D7")
  expected(:,:,2) = bg + 0.5 ; expected(:,:,3) = bg + 0.25
  call pkg_check(error, p, tr, expected, more="the first sheet of tracer", thr=1.0e-14)
  tr = pkg_get(p, "tr_D8")
  expected(:,:,2) = bg ; expected(:,:,3) = bg ; expected(:,:,4) = bg + 0.75
  call pkg_check(error, p, tr, expected, more="the second sheet of tracer", thr=1.0e-14)
  tr = pkg_get(p, "tr_D9")
  expected(:,:,4) = bg ; expected(:,:,5) = bg + 0.5
  call pkg_check(error, p, tr, expected, more="the third sheet of tracer, cut by the bottom", thr=1.0e-14)
  do m=10,11
    write(name, '("tr_D",I0)') m
    tr = pkg_get(p, trim(name))
    expected(:,:,:) = bg
    call pkg_check(error, p, tr, expected, more="the sheet of "//trim(name)//" is below the bottom", thr=1.0e-14)
  enddo

  do m=7,9
    write(name, '("tr_D",I0)') m
    tr = pkg_get(p, trim(name))
    dz_sum = 0.0
    do k=1,p%fx%GV%ke
      dz_sum = dz_sum + (tr(p%fx%G%isc,p%fx%G%jsc,k) - bg) * 200.0
    enddo
    call check_real(error, dz_sum, min(150.0, 1000.0 - 300.0*real(m-6)), &
                    more="the thickness of the sheet of "//trim(name), thr=1.0e-10)
  enddo

  ! The surface state of the tracers is only the coupler's.
  call pkg_surface(p)
  call pkg_step(p)
  tr = pkg_get(p, "tr_D7")
  expected(:,:,:) = bg ; expected(:,:,2) = bg + 0.5 ; expected(:,:,3) = bg + 0.25
  call pkg_check(error, p, tr, expected, more="the sheet is unchanged without entrainment", thr=1.0e-12)
  call pkg_end(p)
end subroutine test_DOME

!> The advection test tracers are the same eleven tracers that have a square wave in the first layer, a triangle
!! in the second, a cosine bell in the third, a cylinder in the fourth and a cut cylinder in the fifth, centered at
!! 150 km east and 0 km north.  The patches are 220 km wide in x and 150 km in y, so that the distance of the tracer
!! points from the center, in widths, is 100/220 and 200/220 in x, and 100/150 in y.  The tracers are kept by a
!! restart and reset by a start from scratch.  The stocks have no units added to those of the tracers.
subroutine test_advection_test(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(pkg_type), target :: p
  real, allocatable :: tr(:,:,:), expected(:,:,:) ! The tracer and its expected value [kg kg-1]
  real :: lx(0:3), ly(0:2), sx(0:3) ! The distances from the center in widths, and the signed one in x [nondim]
  real :: values(15) ! The stocks [kg kg-1 kg]
  character(len=40) :: names(15), units(15) ! The names and units of the stocks
  integer :: a, b, i0, j0, m, n
  character(len=8) :: name

  call pkg_setup(p, "pkg_advection", [character(len=60) :: 'USE_ADVECTION_TEST_TRACER = True', &
                 'ADVECTION_TEST_X_ORIGIN = 150.0', 'ADVECTION_TEST_Y_ORIGIN = 0.0', &
                 'ADVECTION_TEST_X_WIDTH = 220.0', 'ADVECTION_TEST_Y_WIDTH = 150.0'])
  call check_grid(error, p)
  call check(error, p%tr_Reg%ntr, 11, more="eleven tracers are registered")
  i0 = p%fx%G%isc ; j0 = p%fx%G%jsc
  sx = [(real(a) * 100.0 - 100.0, a=0,3)] / 220.0
  lx = abs(sx)
  ly = [100.0, 0.0, 100.0] / 150.0

  tr = pkg_get(p, "tr1")
  allocate(expected, mold=tr) ; expected(:,:,:) = 0.0
  expected(i0:i0+2,j0+1,1) = 1.0
  do b=0,2 ; do a=0,3
    expected(i0+a,j0+b,2) = max(0.0, 1.0-lx(a)) * max(0.0, 1.0-ly(b))
    expected(i0+a,j0+b,3) = (1.0+cos(pi*min(1.0,lx(a)))) * (1.0+cos(pi*min(1.0,ly(b)))) * 0.25
    if (lx(a)**2 + ly(b)**2 <= 1.0) expected(i0+a,j0+b,4) = 1.0
    if (sx(a)**2 + ly(b)**2 <= 1.0) expected(i0+a,j0+b,5) = 1.0
    if ((sx(a) > 0.0) .and. (ly(b) < 0.2)) expected(i0+a,j0+b,5) = 0.0
  enddo ; enddo
  call pkg_check(error, p, tr, expected, more="the shapes of the first tracer", thr=1.0e-12)
  call check_real(error, tr(i0+1,j0+1,3), 1.0, more="the cosine bell is one at its center", thr=1.0e-12)
  call check_real(error, tr(i0+2,j0+1,5), 0.0, more="the cut of the cylinder is east of its center", thr=0.0)
  call check_real(error, tr(i0+3,j0+0,4), 0.0, more="the tracer is zero outside the cylinder", thr=0.0)
  call check_real(error, tr(i0+3,j0+1,4), 1.0, more="the tracer is one inside the cylinder", thr=0.0)
  do m=2,11
    write(name, '("tr",I0)') m
    call pkg_check(error, p, pkg_get(p, trim(name)), expected, more="the shapes of "//trim(name), thr=1.0e-12)
  enddo

  call pkg_step(p)
  call pkg_check(error, p, pkg_get(p, "tr1"), expected, more="the tracers are unchanged by a step", thr=1.0e-12)
  call pkg_surface(p)
  call pkg_stocks(p, values, names, units, n)
  call check(error, n, 11, more="eleven stocks")
  call check(error, trim(names(11)), "tr11", more="name of the last stock")
  call check(error, trim(units(1)), "kg kg-1", more="units of the stocks")
  call check_real(error, values(1), pkg_inventory(p, expected), more="the stock is the mass-weighted integral", &
                  rel=.true., thr=1.0e-10)

  expected(:,:,:) = 3.0
  call pkg_put(p, "tr1", expected)
  call pkg_reinit(p, restart=.true.)
  call pkg_check(error, p, pkg_get(p, "tr1"), expected, more="a restart keeps the tracers")
  call pkg_end(p)
end subroutine test_advection_test

!> Tracers whose column physics is a vertical diffusion keep their integral over the column when the water that is
!! entrained from above into a layer is the water that is entrained into the layer above from below, and the mixing
!! changes their profile: this is tested for DOME tracers whose sheets have a steep profile, for the advection
!! test tracers, whose second layer is a triangle, and for the dyed open boundary tracers, with the surface fluxes
!! that are zero, applied or not.
subroutine test_mixing(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(pkg_type), target :: p
  real, allocatable :: before(:,:,:), after(:,:,:) ! A tracer before and after the mixing [kg kg-1]
  integer :: m, k, is, ie, js, je
  character(len=8) :: name
  character(len=8), parameter :: names(4) = [character(len=8) :: "tr_D7", "tr2", "tr_D8", "dye_01"]

  call pkg_setup(p, "pkg_mixing", [character(len=60) :: 'USE_DOME_TRACER = True', &
                 'USE_ADVECTION_TEST_TRACER = True', 'ADVECTION_TEST_X_WIDTH = 220.0', &
                 'ADVECTION_TEST_Y_WIDTH = 150.0', 'USE_DYED_OBC_TRACER = True', 'NUM_DYED_TRACERS = 1', &
                 'ADVECTION_TEST_X_ORIGIN = 150.0', 'DOME_TRACER_STRIPE_WIDTH = 100.0', &
                 'DOME_TRACER_STRIPE_LAT = -150.0', 'DOME_TRACER_SHEET_SPACING = 300.0'])
  is = p%fx%G%isc ; ie = p%fx%G%iec ; js = p%fx%G%jsc ; je = p%fx%G%jec
  before = pkg_get(p, "dye_01")
  do k=1,p%fx%GV%ke ; before(:,:,k) = real(k) + 0.5 ; enddo
  call pkg_put(p, "dye_01", before)
  call set_mixing(p)
  do m=1,size(names)
    name = names(m)
    before = pkg_get(p, trim(name))
    call pkg_step(p, evap=(m >= 3))
    after = pkg_get(p, trim(name))
    call check_real(error, pkg_inventory(p, after), pkg_inventory(p, before), &
                    more="mixing conserves the inventory of "//trim(name), rel=.true., thr=1.0e-10)
    call check(error, maxval(abs(after(is:ie,js:je,:) - before(is:ie,js:je,:))) > 1.0e-3, .true., &
               more="mixing changes "//trim(name))
    call pkg_put(p, trim(name), before)
  enddo
  call pkg_end(p)
end subroutine test_mixing

!> The ISOMIP tracer is the melt rate of the ice shelf divided by its maximum value in the top two layers where
!! there is melting, and zero where there is freezing, in the top two layers.  The tracer is zero at the start.
subroutine test_ISOMIP(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(pkg_type), target :: p
  real, allocatable :: tr(:,:,:), expected(:,:,:) ! The tracer and its expected value [kg kg-1]
  integer :: i, j, is, js
  integer :: pass ! Zero for the plain step and one for the step with surface fluxes

  call pkg_setup(p, "pkg_ISOMIP", [character(len=60) :: 'USE_ISOMIP_TRACER = True'])
  is = p%fx%G%isc ; js = p%fx%G%jsc
  tr = pkg_get(p, "tr_D1")
  allocate(expected, mold=tr) ; expected(:,:,:) = 0.0
  call pkg_check(error, p, tr, expected, more="the tracer starts at zero")

  do j=p%fx%G%jsd,p%fx%G%jed ; do i=p%fx%G%isd,p%fx%G%ied
    p%fluxes%iceshelf_melt(i,j) = 1.0e-6 * real(i - is + 1 + 4*(j - js)) * p%fx%US%kg_m2s_to_RZ_T
  enddo ; enddo
  p%fluxes%iceshelf_melt(is,js) = -1.0e-6 * p%fx%US%kg_m2s_to_RZ_T
  do pass=0,1
    p%fluxes%iceshelf_melt(is+3,js+2) = 1.0e-6 * 12.0 * p%fx%US%kg_m2s_to_RZ_T
    call pkg_step(p, evap=(pass==1))
    tr = pkg_get(p, "tr_D1")
    expected(:,:,:) = 0.0
    do j=js,p%fx%G%jec ; do i=is,p%fx%G%iec
      if (p%fluxes%iceshelf_melt(i,j) > 0.0) expected(i,j,1:2) = real(i - is + 1 + 4*(j - js)) / 12.0
    enddo ; enddo
    call pkg_check(error, p, tr, expected, more="the tracer is the relative melt rate in the top two layers", &
                   thr=1.0e-12)
    call check_real(error, tr(is+3,js+2,1), 1.0, more="the tracer is one where the melt rate is greatest", &
                    thr=1.0e-12)
    call check_real(error, tr(is,js,1), 0.0, more="the tracer is zero where the water freezes", thr=0.0)
  enddo
  call pkg_surface(p)
  call pkg_end(p)
end subroutine test_ISOMIP

!> The RGC tracer registers with an ALE sponge that damps it to zero in the eastern 400 km of the domain, where the
!! restoring rate is one per day.  After a step of one day the tracer is divided by 1 + 1 = 2 there, and it is as it
!! was elsewhere.
subroutine test_RGC_ALE(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(pkg_type), target :: p
  real, allocatable :: tr(:,:,:), expected(:,:,:) ! The tracer and its expected value [kg kg-1]
  integer :: i, j, k

  call pkg_setup(p, "pkg_RGC_ALE", [character(len=60) :: 'SPONGE = True', 'USE_RGC_TRACER = True', &
                 'CONT_SHELF_LENGTH = 160.0', 'LENSPONGE = 400.0'], ALE_sponge_rate=1.0/86400.0, &
                 ALE_sponge_east_km=400.0)
  call check(error, associated(p%ALE_sponge), more="the ALE sponge is set up")
  if (associated(p%ALE_sponge)) call check(error, p%ALE_sponge%fldno, 1, more="the RGC tracer is damped by the sponge")
  tr = pkg_get(p, "tr_RGC1") ; tr(:,:,:) = 0.8 ; call pkg_put(p, "tr_RGC1", tr)
  if (associated(p%ALE_sponge)) &
    call apply_ALE_sponge(p%h, p%tv, p%dt, p%fx%G, p%fx%GV, p%fx%US, p%ALE_sponge, p%day)
  allocate(expected, mold=tr) ; expected(:,:,:) = 0.8
  do k=1,p%fx%GV%ke ; do j=p%fx%G%jsd,p%fx%G%jed ; do i=p%fx%G%isd,p%fx%G%ied
    if ((p%fx%G%geoLonT(i,j) >= (p%fx%G%len_lon - 400.0)) .and. (p%fx%G%geoLonT(i,j) <= p%fx%G%len_lon)) &
      expected(i,j,k) = 0.4
  enddo ; enddo ; enddo
  call check(error, any(abs(expected(p%fx%G%isc:p%fx%G%iec,p%fx%G%jsc:p%fx%G%jec,:) - 0.4) < 1.0e-12), .true., &
             more="the sponge is in the domain")
  call pkg_check(error, p, pkg_get(p, "tr_RGC1"), expected, more="the RGC tracer is damped in the ALE sponge", &
                 thr=1.0e-12)
  call pkg_end(p)
end subroutine test_RGC_ALE

!> The RGC tracer is one in the surface layer where the longitude is within the 160 km of the continental shelf,
!! which is the first two columns, and zero elsewhere, and it is set to one there again by each step.
subroutine test_RGC(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(pkg_type), target :: p
  real, allocatable :: tr(:,:,:), expected(:,:,:) ! The tracer and its expected value [kg kg-1]
  integer :: i0

  call pkg_setup(p, "pkg_RGC", [character(len=60) :: 'USE_RGC_TRACER = True', 'CONT_SHELF_LENGTH = 160.0'])
  i0 = p%fx%G%isc
  tr = pkg_get(p, "tr_RGC1")
  allocate(expected, mold=tr) ; expected(:,:,:) = 0.0 ; expected(i0:i0+1,:,1) = 1.0
  call pkg_check(error, p, tr, expected, more="the tracer is one in the surface layer of the shelf")
  expected(:,:,:) = 0.5
  call pkg_put(p, "tr_RGC1", expected)
  call pkg_step(p)
  tr = pkg_get(p, "tr_RGC1")
  expected(i0:i0+1,:,1) = 1.0
  call pkg_check(error, p, tr, expected, more="the shelf is set to one again", thr=1.0e-12)
  call pkg_step(p, evap=.true.)
  tr = pkg_get(p, "tr_RGC1")
  call pkg_check(error, p, tr, expected, more="the same with the surface fluxes applied", thr=1.0e-12)
  call pkg_end(p)
end subroutine test_RGC

!> The boundary impulse tracer is one in the surface layer at the start, and the surface layer is set to one by
!! each step as long as the time that is left of the source is positive, and it is set to zero when it is not.  For a
!! source time of 1.5 days and steps of a day, the first two steps inject and the third does not.  The tracer is not
!! changed below the surface layer when there is no entrainment.
subroutine test_boundary_impulse(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(pkg_type), target :: p
  real, allocatable :: tr(:,:,:), expected(:,:,:) ! The tracer and its expected value [conc]
  real :: values(5) ! The stocks [kg kg-1 kg]
  character(len=40) :: names(5), units(5) ! The names and units of the stocks
  integer :: n

  call pkg_setup(p, "pkg_impulse", [character(len=60) :: 'USE_BOUNDARY_IMPULSE_TRACER = True', &
                 'IMPULSE_SOURCE_TIME = 129600.0'])
  tr = pkg_get(p, "boundary_impulse")
  allocate(expected, mold=tr) ; expected(:,:,:) = 0.0 ; expected(:,:,1) = 1.0
  call pkg_check(error, p, tr, expected, more="the tracer starts in the surface layer")
  call check(error, tr(p%fx%G%isd,p%fx%G%jsd,1) > 0.5, .true., more="the tracer is also set in the halos")

  expected(:,:,2:) = 3.0
  call pkg_put(p, "boundary_impulse", expected)
  call pkg_step(p, evap=.true.)
  tr = pkg_get(p, "boundary_impulse")
  expected(:,:,1) = 1.0
  call pkg_check(error, p, tr, expected, more="the first step injects the tracer", thr=1.0e-12)
  call pkg_step(p)
  tr = pkg_get(p, "boundary_impulse")
  call pkg_check(error, p, tr, expected, more="the second step injects the tracer too", thr=1.0e-12)
  call pkg_surface(p)
  call pkg_stocks(p, values, names, units, n)
  call check(error, n, 1, more="one stock")
  call check(error, trim(names(1)), "boundary_impulse", more="name of the stock")
  call check_real(error, values(1), pkg_inventory(p, tr), more="the stock is the mass-weighted integral", &
                  rel=.true., thr=1.0e-10)
  call pkg_step(p)
  tr = pkg_get(p, "boundary_impulse")
  expected(:,:,1) = 0.0
  call pkg_check(error, p, tr, expected, more="the third step turns the source off", thr=1.0e-12)
  call pkg_end(p)
end subroutine test_boundary_impulse

!> The pseudo-salt tracer starts as the salinity, so the difference between them, which is its only stock, is zero,
!! and it stays zero if the salinity does not change.  If the salinity is a part per thousand greater than the
!! tracer the difference is -1 everywhere.  A salt flux into the ocean adds its integral to the tracer, in parts per
!! thousand times thickness.
subroutine test_pseudo_salt(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(pkg_type), target :: p
  real, allocatable :: tr(:,:,:), expected(:,:,:) ! The tracer and its expected value [ppt]
  real :: values(5) ! The stocks [ppt kg]
  character(len=40) :: names(5), units(5) ! The names and units of the stocks
  real :: scale ! The stock of a tracer that is 1 everywhere [kg]
  real :: before, after ! The integral over a column of the thickness times the tracer [H ppt]
  integer :: n, i, j, k

  call pkg_setup(p, "pkg_pseudo_salt", [character(len=60) :: 'USE_PSEUDO_SALT_TRACER = True'])
  tr = pkg_get(p, "pseudo_salt")
  allocate(expected, mold=tr) ; expected(:,:,:) = 35.0
  call pkg_check(error, p, tr, expected, more="the tracer starts as the salinity", thr=1.0e-12)
  expected(:,:,:) = 1.0
  scale = pkg_inventory(p, expected)

  call pkg_step(p)
  call pkg_surface(p)
  call pkg_stocks(p, values, names, units, n)
  call check(error, n, 1, more="one stock")
  call check(error, trim(names(1)), "pseudo_salt", more="name of the stock")
  call check(error, trim(units(1)), "psu kg", more="units of the stock")
  call check(error, abs(values(1)) < 1.0e-12*35.0*scale, .true., more="the difference from the salinity is zero")

  p%tv%S(:,:,:) = 36.0*p%fx%US%ppt_to_S
  call pkg_step(p)
  call pkg_stocks(p, values, names, units, n)
  call check_real(error, values(1), -scale, more="the difference is -1 when the salinity is 1 ppt greater", &
                  rel=.true., thr=1.0e-10)

  p%tv%S(:,:,:) = 35.0*p%fx%US%ppt_to_S
  tr = pkg_get(p, "pseudo_salt")
  i = p%fx%G%isc ; j = p%fx%G%jsc
  before = 0.0 ; do k=1,p%fx%GV%ke ; before = before + p%h(i,j,k)*tr(i,j,k) ; enddo
  p%fluxes%salt_flux(:,:) = 1.0e-6 * p%fx%US%kg_m2s_to_RZ_T
  call pkg_step(p, evap=.true.)
  tr = pkg_get(p, "pseudo_salt")
  after = 0.0 ; do k=1,p%fx%GV%ke ; after = after + p%h(i,j,k)*tr(i,j,k) ; enddo
  call check_real(error, after - before, p%dt * (1000.0*p%fluxes%salt_flux(i,j)) * p%fx%GV%RZ_to_H, &
                  more="the tracer in a column grows by the integral of the salt flux", rel=.true., thr=1.0e-8)
  ! Asking for no more than one specific stock that this package does not have gives none, and the checksums of a
  ! step with debugging do not change the tracer.
  call pkg_stocks(p, values, names, units, n, stock_index=1)
  call check(error, n, 0, more="the package has no stock to select by its index")
  tr = pkg_get(p, "pseudo_salt")
  p%fluxes%salt_flux(:,:) = 0.0
  call pkg_step(p, debug=.true.)
  call pkg_check(error, p, pkg_get(p, "pseudo_salt"), tr, more="a step with checksums does not change the tracer", &
                 thr=1.0e-12)
  call pkg_end(p)
end subroutine test_pseudo_salt

!> The three tracers of each group of the NeverWorld2 package are restored to sin(2 pi x), where x is the fraction of
!! the domain that is east of its western edge, to y, the latitude divided by the distance of the southern edge from the
!! equator, and to minus the depth of the middle of the layer divided by the maximum depth.  A step moves a tracer
!! toward its target by the time step divided by the restoring timescale of 10 days, here a tenth of the difference.
subroutine test_nw2(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(pkg_type), target :: p
  real, allocatable :: tr(:,:,:), expected(:,:,:), goal(:,:,:) ! A tracer, its expected value and its target [nondim]
  integer :: i, j, k, i0, j0, m
  character(len=10) :: name
  real :: xs(0:3), ys(0:2) ! The sine of the longitude and the scaled latitude at the points of the grid [nondim]

  call pkg_setup(p, "pkg_nw2", [character(len=60) :: 'USE_NW2_TRACERS = True', 'NW2_TRACER_GROUPS = 1', &
                 'NW2_TRACER_RESTORE_TIMESCALE = 10.0'])
  call check_grid(error, p)
  call check_real(error, p%fx%GV%max_depth*p%fx%US%Z_to_m, 1000.0, more="maximum depth of the model", thr=1.0e-9)
  call check(error, p%tr_Reg%ntr, 3, more="three tracers are registered")
  i0 = p%fx%G%isc ; j0 = p%fx%G%jsc
  xs = sin(2.0*pi*[0.125, 0.375, 0.625, 0.875]) ; ys = [-100.0, 0.0, 100.0] / 150.0

  tr = pkg_get(p, "tracer01")
  allocate(expected, mold=tr) ; allocate(goal, mold=tr)
  do j=0,2 ; do i=0,3 ; goal(i0+i,j0+j,:) = xs(i) ; enddo ; enddo
  call pkg_check(error, p, tr, goal, more="the first tracer is the sine of the longitude", thr=1.0e-12)
  tr = pkg_get(p, "tracer02")
  do j=0,2 ; do i=0,3 ; goal(i0+i,j0+j,:) = ys(j) ; enddo ; enddo
  call pkg_check(error, p, tr, goal, more="the second tracer is the scaled latitude", thr=1.0e-12)
  tr = pkg_get(p, "tracer03")
  do k=1,p%fx%GV%ke ; goal(:,:,k) = -(100.0 + 200.0*real(k-1)) / 1000.0 ; enddo
  call pkg_check(error, p, tr, goal, more="the third tracer is minus the scaled depth", thr=1.0e-12)

  do m=1,3
    write(name, '("tracer",I2.2)') m
    tr = pkg_get(p, trim(name))
    goal = tr
    expected = goal + 1.0
    call pkg_put(p, trim(name), expected)
    call pkg_step(p, evap=(m==2))
    tr = pkg_get(p, trim(name))
    expected = goal + 0.9
    call pkg_check(error, p, tr, expected, more="the tracer "//trim(name)//" is restored by a tenth", thr=1.0e-12)
  enddo
  call pkg_end(p)
end subroutine test_nw2

!> The dyed open boundary tracers, which are two here, are zero everywhere at the start and are not changed by a step
!! with no entrainment.
subroutine test_dyed_obc(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(pkg_type), target :: p
  real, allocatable :: tr(:,:,:), expected(:,:,:) ! A tracer and its expected value [conc]

  call pkg_setup(p, "pkg_dyed_obc", [character(len=60) :: 'USE_DYED_OBC_TRACER = True', 'NUM_DYED_TRACERS = 2'])
  call check(error, p%tr_Reg%ntr, 2, more="two tracers are registered")
  tr = pkg_get(p, "dye_02")
  allocate(expected, mold=tr) ; expected(:,:,:) = 0.0
  call pkg_check(error, p, tr, expected, more="the tracer starts at zero")
  expected(:,:,:) = 2.0
  call pkg_put(p, "dye_01", expected)
  call pkg_step(p)
  call pkg_step(p, evap=.true.)
  tr = pkg_get(p, "dye_01")
  call pkg_check(error, p, tr, expected, more="the tracer is unchanged without entrainment", thr=1.0e-12)
  call pkg_end(p)
end subroutine test_dyed_obc

!> Write a file with a field for each name, on the global grid of the model with 5 layers, whose value is 10 times the
!! number of the field plus the layer number, 0.01 times the j-index and 0.001 times the i-index on the global grid.
subroutine write_ic_file(filename, names, nx, ny, nz)
  character(len=*), intent(in) :: filename !< The name of the file
  character(len=*), intent(in) :: names(:) !< The names of the fields in the file
  integer,          intent(in) :: nx !< The number of points in the x-direction of the global grid
  integer,          intent(in) :: ny !< The number of points in the y-direction of the global grid
  integer,          intent(in) :: nz !< The number of layers
  integer :: ncid, dim_x, dim_y, dim_z, var_x, var_y, var_z, n, i, j, k ! NetCDF identifiers and indices
  integer, allocatable :: var_f(:) ! NetCDF identifiers of the fields
  real, allocatable :: a(:,:,:) ! A field [conc]

  allocate(var_f(size(names)), a(nx,ny,nz))
  call nc_check(nf90_create(filename, NF90_CLOBBER, ncid))
  call nc_check(nf90_def_dim(ncid, "lon", nx, dim_x))
  call nc_check(nf90_def_dim(ncid, "lat", ny, dim_y))
  call nc_check(nf90_def_dim(ncid, "layer", nz, dim_z))
  call nc_check(nf90_def_var(ncid, "lon", NF90_DOUBLE, [dim_x], var_x))
  call nc_check(nf90_put_att(ncid, var_x, "cartesian_axis", "X"))
  call nc_check(nf90_def_var(ncid, "lat", NF90_DOUBLE, [dim_y], var_y))
  call nc_check(nf90_put_att(ncid, var_y, "cartesian_axis", "Y"))
  call nc_check(nf90_def_var(ncid, "layer", NF90_DOUBLE, [dim_z], var_z))
  call nc_check(nf90_put_att(ncid, var_z, "cartesian_axis", "Z"))
  do n=1,size(names)
    call nc_check(nf90_def_var(ncid, trim(names(n)), NF90_DOUBLE, [dim_x, dim_y, dim_z], var_f(n)))
  enddo
  call nc_check(nf90_enddef(ncid))
  call nc_check(nf90_put_var(ncid, var_x, [(real(i), i=1,nx)]))
  call nc_check(nf90_put_var(ncid, var_y, [(real(j), j=1,ny)]))
  call nc_check(nf90_put_var(ncid, var_z, [(real(k), k=1,nz)]))
  do n=1,size(names)
    do k=1,nz ; do j=1,ny ; do i=1,nx
      a(i,j,k) = ic_value(n, i, j, k)
    enddo ; enddo ; enddo
    call nc_check(nf90_put_var(ncid, var_f(n), a))
  enddo
  call nc_check(nf90_close(ncid))
end subroutine write_ic_file

!> The value of the field of a given number at a point of the global grid in the file of initial values
real function ic_value(n, i, j, k)
  integer, intent(in) :: n !< The number of the field
  integer, intent(in) :: i !< The i-index on the global grid
  integer, intent(in) :: j !< The j-index on the global grid
  integer, intent(in) :: k !< The layer number

  ic_value = 10.0*real(n) + real(k) + 0.01*real(j) + 0.001*real(i)
end function ic_value

!> Check that a tracer that was read from the file has the values of the field of the given number
subroutine check_ic(error, p, name, n)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  type(pkg_type),   intent(in) :: p    !< The setup
  character(len=*), intent(in) :: name !< The name of the tracer
  integer,          intent(in) :: n    !< The number of the field in the file
  real, allocatable :: tr(:,:,:), expected(:,:,:) ! The tracer and its expected value [conc]
  integer :: i, j, k

  tr = pkg_get(p, name)
  allocate(expected, mold=tr) ; expected(:,:,:) = 0.0
  do k=1,p%fx%GV%ke ; do j=p%fx%G%jsc,p%fx%G%jec ; do i=p%fx%G%isc,p%fx%G%iec
    expected(i,j,k) = ic_value(n, i - p%fx%G%isc + 1, j - p%fx%G%jsc + 1, k)
  enddo ; enddo ; enddo
  call pkg_check(error, p, tr, expected, more="the tracer "//trim(name)//" is read from the file", thr=1.0e-12)
end subroutine check_ic

!> The tracers of the packages that offer to read their initial values from a file read them from the file, with
!! the right field for each tracer and the right location for each point of the grid.  The file has fields that are
!! different at each point, by their number, layer and the indices of the point on the grid.
subroutine test_IC_files(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(pkg_type), target :: p
  integer :: n

  call pkg_setup(p, "pkg_ic_probe", [character(len=60) :: 'USE_IDEAL_AGE_TRACER = False'])
  call write_ic_file("tracer_ic.nc", [character(len=16) :: "age", "oil_01", "oil_02", "tr_D1", "tr_D2", "tr_D3", &
                    "tr_D4", "tr_D5", "tr_D6", "tr_D7", "tr_D8", "tr_D9", "tr_D10", "tr_D11", "tr_RGC1", "dye_01", &
                    "tr1"], p%fx%G%ieg-p%fx%G%isg+1, p%fx%G%jeg-p%fx%G%jsg+1, p%fx%GV%ke)
  call pkg_end(p)

  call pkg_setup(p, "pkg_ic_files", [character(len=60) :: 'USE_IDEAL_AGE_TRACER = True', &
                 'AGE_IC_FILE = "tracer_ic.nc"', &
                 'USE_OIL_TRACER = True', 'OIL_IC_FILE = "tracer_ic.nc"', 'OIL_SOURCE_LONGITUDE = 150.0', &
                 'OIL_SOURCE_LATITUDE = 0.0', 'OIL_SOURCE_LAYER = 2, 3, 0, 0', 'USE_DOME_TRACER = True', &
                 'DOME_TRACER_IC_FILE = "tracer_ic.nc"', 'USE_RGC_TRACER = True', &
                 'RGC_TRACER_IC_FILE = "tracer_ic.nc"', &
                 'USE_DYED_OBC_TRACER = True', 'NUM_DYED_TRACERS = 1', 'dyed_obc_TRACER_IC_FILE = "tracer_ic.nc"'])
  call check_ic(error, p, "age", 1)
  call check_ic(error, p, "oil_01", 2)
  call check_ic(error, p, "oil_02", 3)
  do n=1,11
    call check_ic(error, p, "tr_D"//trim(int_str(n)), 3 + n)
  enddo
  call check_ic(error, p, "tr_RGC1", 15)
  call check_ic(error, p, "dye_01", 16)
  call pkg_end(p)

  call pkg_setup(p, "pkg_ic_files2", [character(len=60) :: 'USE_USER_TRACER_EXAMPLE = True', &
                 'TRACER_EXAMPLE_IC_FILE = "tracer_ic.nc"', 'USE_ISOMIP_TRACER = True', &
                 'ISOMIP_TRACER_IC_FILE = "tracer_ic.nc"'])
  call check_ic(error, p, "tr1", 17)
  call check_ic(error, p, "tr_D1", 4)
  call pkg_end(p)
end subroutine test_IC_files

!> A string for a small positive integer
function int_str(n) result(str)
  integer, intent(in) :: n !< The integer
  character(len=:), allocatable :: str !< The integer as text
  character(len=12) :: buf ! A buffer for the digits

  write(buf, '(I0)') n
  str = trim(buf)
end function int_str

!> The tracers of the example, DOME and RGC packages that are meant to be restored by a sponge register with it, and
!! the sponge restores each to the target of its package.  With a sponge that covers the whole domain and
!! restores a tracer with the inverse of a day, over a time step of a day, and with the layers at the heights that
!! the sponge restores to, so that the thicknesses are left alone, the tracer is changed to the mean of the tracer and
!! the target.  The target of the example tracer is one in the layers below the middle layer, in the columns that are
!! north of the middle of the domain, and zero elsewhere, the target of the DOME tracer is zero, and the target of
!! the RGC tracer is zero in the sponge, which here is the whole domain.
subroutine test_sponge(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(pkg_type), target :: p
  type(thermo_var_ptrs) :: tv ! The thermodynamic variables, which the sponge does not use here
  real, allocatable :: tr(:,:,:), expected(:,:,:) ! A tracer and its expected value [kg kg-1]
  real, allocatable :: h(:,:,:), ea(:,:,:), eb(:,:,:) ! The thicknesses and entrainments [H ~> m or kg m-2]
  integer :: i, j, k

  call pkg_setup(p, "pkg_sponge", [character(len=60) :: 'SPONGE = True', 'USE_USER_TRACER_EXAMPLE = True', &
                 'USE_DOME_TRACER = True', 'USE_RGC_TRACER = True', 'LENSPONGE = 400.0'], sponge_rate=1.0/86400.0)
  allocate(h, mold=p%h) ; allocate(ea, mold=p%h) ; allocate(eb, mold=p%h)
  h(:,:,:) = p%h(:,:,:) ; ea(:,:,:) = 0.0 ; eb(:,:,:) = 0.0

  allocate(tr(p%fx%G%isd:p%fx%G%ied,p%fx%G%jsd:p%fx%G%jed,p%fx%GV%ke), source=0.4)
  call pkg_put(p, "tr1", tr)
  tr(:,:,:) = 0.6 ; call pkg_put(p, "tr_D1", tr)
  tr(:,:,:) = 0.8 ; call pkg_put(p, "tr_RGC1", tr)
  call apply_sponge(h, tv, p%dt, p%fx%G, p%fx%GV, p%fx%US, ea, eb, p%sponge)
  call pkg_check(error, p, h, p%h, more="the thicknesses are not changed by a sponge at rest", thr=1.0e-12)

  allocate(expected, mold=tr)
  do k=1,p%fx%GV%ke ; do j=p%fx%G%jsd,p%fx%G%jed ; do i=p%fx%G%isd,p%fx%G%ied
    expected(i,j,k) = 0.2
    if ((p%fx%G%geoLatT(i,j) > 0.5*p%fx%G%len_lat + p%fx%G%south_lat) .and. (k > p%fx%GV%ke/2)) &
      expected(i,j,k) = 0.7
  enddo ; enddo ; enddo
  call pkg_check(error, p, pkg_get(p, "tr1"), expected, more="the example tracer is restored toward its target", &
                 thr=1.0e-12)
  call check(error, any(abs(expected(p%fx%G%isc:p%fx%G%iec,p%fx%G%jsc:p%fx%G%jec,:) - 0.7) < 1.0e-12), .true., &
             more="the target is nonzero somewhere in the domain")
  expected(:,:,:) = 0.3
  call pkg_check(error, p, pkg_get(p, "tr_D1"), expected, more="the DOME tracer is restored toward zero", thr=1.0e-12)
  expected(:,:,:) = 0.4
  call pkg_check(error, p, pkg_get(p, "tr_RGC1"), expected, more="the RGC tracer is restored toward zero", thr=1.0e-12)
  call pkg_end(p)
end subroutine test_sponge

!> Write the atmospheric mole fractions of the CFCs, in parts per trillion, to a file with the time axis that the
!! tracer package reads: the values of CFC11 are 2 in the north and 1 in the south, and those of CFC12 are 4 and 3.
subroutine write_cfc_file(filename)
  character(len=*), intent(in) :: filename !< The name of the file
  integer :: ncid, dim_t, var_t, var_f(4), n ! NetCDF identifiers and an index
  character(len=8), parameter :: names(4) = [character(len=8) :: "cfc11_nh", "cfc11_sh", "cfc12_nh", "cfc12_sh"]
  real, parameter :: vals(4) = [2.0, 1.0, 4.0, 3.0] ! The mole fractions of the four fields [pico mol/mol]

  call nc_check(nf90_create(filename, NF90_CLOBBER, ncid))
  call nc_check(nf90_def_dim(ncid, "time", NF90_UNLIMITED, dim_t))
  call nc_check(nf90_def_var(ncid, "time", NF90_DOUBLE, [dim_t], var_t))
  call nc_check(nf90_put_att(ncid, var_t, "cartesian_axis", "T"))
  call nc_check(nf90_put_att(ncid, var_t, "units", "days since 0001-01-01 00:00:00"))
  call nc_check(nf90_put_att(ncid, var_t, "calendar", "gregorian"))
  do n=1,4
    call nc_check(nf90_def_var(ncid, trim(names(n)), NF90_DOUBLE, [dim_t], var_f(n)))
  enddo
  call nc_check(nf90_enddef(ncid))
  call nc_check(nf90_put_var(ncid, var_t, [0.0, 36500.0]))
  do n=1,4
    call nc_check(nf90_put_var(ncid, var_f(n), [vals(n), vals(n)]))
  enddo
  call nc_check(nf90_close(ncid))
end subroutine write_cfc_file

!> Stop with a message if a netCDF call has failed
subroutine nc_check(status)
  integer, intent(in) :: status !< The status that a netCDF call returned

  if (status /= NF90_NOERR) &
    call MOM_error(FATAL, "MOM_tracer_packages_tests: netCDF error: "//trim(nf90_strerror(status)))
end subroutine nc_check

!> The CFC tracers start at their initial values.  The forcing sets the flux of each CFC at the surface, which is
!! the piston velocity times the difference between the concentration that is in equilibrium with the atmosphere and
!! the concentration at the surface, times the density.  With the two mole fractions of the file, 1 and 2 for CFC11,
!! the atmospheric mole fraction in the three rows of cells is the southern one, the mean of the two and the northern
!! one.  A step adds the flux, times the time step, to the integral of the concentration over a column; that is what
!! is checked against the flux that is worked out from the solubility and the Schmidt number, which are tested
!! on their own elsewhere.  When the surface concentration is the equilibrium concentration the flux vanishes, and
!! when it is half of it the flux is half of the flux with no CFC.
subroutine test_CFC_cap(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(pkg_type), target :: p
  real, allocatable :: tr(:,:,:), before(:,:,:), expected(:,:,:) ! A tracer and its values [mol kg-1]
  real :: values(5) ! The stocks [mol kg-1 kg]
  character(len=40) :: names(5), units(5) ! The names and units of the stocks
  real :: atm11(3), ceq(3), ta, sal, a11, a12, sc11, sc12 ! Mole fractions [nondim] and equilibrium values [mol kg-1]
  real :: flux(3) ! The flux of CFC11 into the ocean in each row [mol m-2 s-1]
  real :: kw ! The piston velocity [m s-1]
  real :: dinv ! The change in the integral of the concentration over a column [H mol kg-1]
  real :: P_Pa ! The pressure of the atmosphere [Pa]
  real :: zdata(4,3,4,2) ! The concentrations of the CFCs in a file in depth space [mol kg-1]
  integer :: i0, j0, j, pass

  call set_calendar_type(GREGORIAN)
  call time_interp_external_init()
  call write_cfc_file("cfc_atm.nc")
  call pkg_setup(p, "pkg_CFC", [character(len=60) :: 'USE_CFC_CAP = True', 'CFC_BC_FILE = "cfc_atm.nc"', &
                 'CFC11_IC_VAL = 2.0e-12', 'CFC12_IC_VAL = 3.0e-12'])
  call check_grid(error, p)
  call check(error, p%tr_Reg%ntr, 2, more="two CFC tracers are registered")
  i0 = p%fx%G%isc ; j0 = p%fx%G%jsc
  tr = pkg_get(p, "CFC_11")
  allocate(expected, mold=tr) ; expected(:,:,:) = 2.0e-12
  call pkg_check(error, p, tr, expected, more="CFC11 starts at its initial value", thr=1.0e-25)
  tr = pkg_get(p, "CFC_12") ; expected(:,:,:) = 3.0e-12
  call pkg_check(error, p, tr, expected, more="CFC12 starts at its initial value", thr=1.0e-25)

  P_Pa = 101325.0
  p%fluxes%ice_fraction(:,:) = 0.25
  p%fluxes%u10_sqr(:,:) = 100.0 * p%fx%US%m_s_to_L_T**2
  p%fluxes%p_surf_full(:,:) = P_Pa * p%fx%US%Pa_to_RL2_T2
  ta = (10.0 + 273.15) * 0.01 ; sal = 35.0
  call get_solubility(a11, a12, ta, sal, 1.0)
  call comp_CFC_schmidt(10.0, sc11, sc12)
  kw = 6.97e-7 * (0.75*100.0) * sqrt(660.0/sc11)
  atm11 = [1.0, 1.5, 2.0] * 1.0e-12
  ceq = a11 * atm11 * (P_Pa * 9.8692316931427e-6)

  do pass=1,3
    tr = pkg_get(p, "CFC_11")
    if (pass == 1) then
      tr(:,:,:) = 0.0
    elseif (pass == 2) then
      do j=0,2 ; tr(:,j0+j,:) = ceq(j+1) ; enddo
    else
      do j=0,2 ; tr(:,j0+j,:) = 0.5*ceq(j+1) ; enddo
    endif
    call pkg_put(p, "CFC_11", tr)
    before = pkg_get(p, "CFC_11")
    call pkg_forcing(p)
    call pkg_step(p, evap=(pass==3))
    tr = pkg_get(p, "CFC_11")
    do j=0,2
      flux(j+1) = kw * (ceq(j+1) - before(i0,j0+j,1)) * (p%fx%GV%Rho0*p%fx%US%R_to_kg_m3)
      dinv = sum(p%h(i0,j0+j,:)*(tr(i0,j0+j,:) - before(i0,j0+j,:)))
      call check_real(error, dinv, p%dt*(flux(j+1)*p%fx%US%kg_m2s_to_RZ_T)*p%fx%GV%RZ_to_H, &
                      more="the change of the CFC11 in a column is the flux times the time step", &
                      thr=1.0e-9*abs(p%dt*(kw*ceq(j+1)*1035.0*p%fx%US%kg_m2s_to_RZ_T)*p%fx%GV%RZ_to_H))
    enddo
  enddo

  call pkg_stocks(p, values, names, units, j)
  call check(error, j, 2, more="two CFC stocks")
  call check(error, trim(names(2)), "CFC_12", more="name of the second stock")
  call check(error, trim(units(1)), "mol kg-1 kg", more="units of the stocks")
  call check_real(error, values(1), pkg_inventory(p, tr), more="the stock of CFC11", rel=.true., thr=1.0e-10)
  call write_ic_file("cfc_ic.nc", [character(len=16) :: "CFC_11", "CFC_12"], p%fx%G%ieg-p%fx%G%isg+1, &
                     p%fx%G%jeg-p%fx%G%jsg+1, p%fx%GV%ke)
  call pkg_end(p)

  ! The initial concentrations are read from a file when it is given
  call pkg_setup(p, "pkg_CFC_ic", [character(len=60) :: 'USE_CFC_CAP = True', 'CFC_BC_FILE = "cfc_atm.nc"', &
                 'CFC_IC_FILE = "cfc_ic.nc"'])
  call check_ic(error, p, "CFC_11", 1)
  call check_ic(error, p, "CFC_12", 2)
  call pkg_end(p)

  ! The initial concentrations are read from a file in depth space and regridded to the layers
  zdata(:,:,:,1) = 2.0e-6 ; zdata(:,:,:,2) = 3.0e-6
  call remove_file("cfc_zic.nc")
  call write_lonlatz_file("cfc_zic.nc", [50., 150., 250., 350.], [-100., 0., 100.], [0., 500., 1000., 1500.], &
                          [character(len=8) :: "CFC_11", "CFC_12"], zdata, -1.0e34)
  call pkg_setup(p, "pkg_CFC_zic", [character(len=60) :: 'USE_CFC_CAP = True', 'CFC_BC_FILE = "cfc_atm.nc"', &
                 'CFC_IC_FILE = "cfc_zic.nc"', 'CFC_IC_FILE_IS_Z = True'])
  tr = pkg_get(p, "CFC_11") ; if (allocated(expected)) deallocate(expected)
  allocate(expected, mold=tr)
  expected(:,:,:) = 2.0e-6
  call pkg_check(error, p, tr, expected, more="CFC_11 is read from a file in depth space", thr=1.0e-18)
  expected(:,:,:) = 3.0e-6
  call pkg_check(error, p, pkg_get(p, "CFC_12"), expected, more="CFC_12 is read from a file in depth space", &
                 thr=1.0e-18)
  call pkg_end(p)
  call remove_file("cfc_zic.nc")

  ! With debugging the surface fluxes are also written as checksums, and asking for one stock by its index gives none
  ! because this package has no stock to select.  The fluxes and the change of CFC11 in the columns are those of the
  ! first pass above, with the concentration at zero.
  call pkg_setup(p, "pkg_CFC_dbg", [character(len=60) :: 'USE_CFC_CAP = True', 'CFC_BC_FILE = "cfc_atm.nc"', &
                 'DEBUG = True', 'CFC11_IC_VAL = 0.0', 'CFC12_IC_VAL = 0.0'])
  p%fluxes%ice_fraction(:,:) = 0.25
  p%fluxes%u10_sqr(:,:) = 100.0 * p%fx%US%m_s_to_L_T**2
  p%fluxes%p_surf_full(:,:) = P_Pa * p%fx%US%Pa_to_RL2_T2
  call pkg_stocks(p, values, names, units, j, stock_index=1)
  call check(error, j, 0, more="the CFC package has no stock to select by its index")
  call pkg_forcing(p)
  call pkg_step(p)
  tr = pkg_get(p, "CFC_11")
  i0 = p%fx%G%isc ; j0 = p%fx%G%jsc
  do j=0,2
    dinv = sum(p%h(i0,j0+j,:)*tr(i0,j0+j,:))
    call check_real(error, dinv, p%dt*(kw*ceq(j+1)*1035.0*p%fx%US%kg_m2s_to_RZ_T)*p%fx%GV%RZ_to_H, &
                    more="the change of the CFC11 in a column with debugging is the flux times the time step", &
                    thr=1.0e-9*abs(p%dt*(kw*ceq(j+1)*1035.0*p%fx%US%kg_m2s_to_RZ_T)*p%fx%GV%RZ_to_H))
  enddo
  call pkg_end(p)
end subroutine test_CFC_cap

end module MOM_tracer_packages_tests
