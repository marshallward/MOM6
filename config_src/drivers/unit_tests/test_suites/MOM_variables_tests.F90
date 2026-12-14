! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the surface state type of MOM_variables: the arrays that allocate_surface_state allocates for each
!! combination of options, and the rotation of a surface state by quarter turns of the grid.
!!
!! A counterclockwise quarter turn of the grid moves the array element (i, j) of an m by n array to the position
!! (n+1-j, i) of the rotated array, so that the rotated array holds the element in(j, n+1-i) at (i, j) for one turn,
!! in(m+1-i, n+1-j) for two turns and in(m+1-j, i) for three.  The components of a vector (u, v) become (-v, u) for
!! each turn, so that a uniform vector (u0, v0) becomes (-v0, u0), (-u0, -v0) and (v0, -u0) for one, two and three
!! turns.
module MOM_variables_tests

use MOM_domains, only : clone_MOM_domain
use MOM_grid, only : ocean_grid_type, MOM_grid_init, MOM_grid_end
use MOM_hor_index, only : hor_index_type, rotate_hor_index
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, check_real_array, check_int_array
use MOM_variables, only : surface, allocate_surface_state, deallocate_surface_state, rotate_surface_state
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

contains

!> Collect all the tests in this suite
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("the arrays of a surface state follow the options", test_allocate), &
    new_unittest("a surface state without temperature is rotated by quarter turns", test_rotate_density) ]
end subroutine collect_tests

!> The arrays that are allocated depend on whether temperature is used (SST and SSS, and frazil unless omitted, or
!! else the surface density), on the integrals (mass, and heat and salt if there is temperature), the melt potential,
!! the ice shelf stresses and the CO2 flux of the tracers of MARBL.  The velocities and the mixed layer depth and
!! sea level are always allocated, and a second call changes nothing.
subroutine test_allocate(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(surface) :: s

  call test_fixture_init(fx, "variables_allocate")
  call allocate_surface_state(s, fx%G, use_temperature=.true., do_integrals=.true., use_meltpot=.true., &
                              use_iceshelves=.true., use_MARBL_tracers=.true.)
  call check(error, allocated(s%SST) .and. allocated(s%SSS) .and. allocated(s%frazil), .true., &
             more="temperature, salinity and frazil are allocated")
  call check(error, allocated(s%sfc_density), .false., more="there is no surface density with temperature")
  call check(error, allocated(s%ocean_mass) .and. allocated(s%ocean_heat) .and. allocated(s%ocean_salt), .true., &
             more="the integrals of mass, heat and salt are allocated")
  call check(error, allocated(s%melt_potential) .and. allocated(s%taux_shelf) .and. allocated(s%tauy_shelf) .and. &
             allocated(s%fco2), .true., more="the melt potential, ice shelf stresses and CO2 flux are allocated")
  call check(error, allocated(s%Hml) .and. allocated(s%sea_lev) .and. allocated(s%u) .and. allocated(s%v), .true., &
             more="the mixed layer depth, sea level and velocities are always allocated")
  call check_int_array(error, [size(s%u, 1), size(s%u, 2), size(s%v, 1), size(s%v, 2)], &
             [fx%G%IedB-fx%G%IsdB+1, fx%G%jed-fx%G%jsd+1, fx%G%ied-fx%G%isd+1, fx%G%JedB-fx%G%JsdB+1], &
             more="the velocities are on the faces")
  call check(error, s%arrays_allocated, .true., more="the state is marked as allocated")
  s%SST(:,:) = 3.0
  call allocate_surface_state(s, fx%G, use_temperature=.false.)
  call check_real(error, s%SST(fx%G%isc,fx%G%jsc), 3.0, thr=0.0, &
                  more="a second call does not change an allocated state")
  call deallocate_surface_state(s)
  call check(error, s%arrays_allocated .or. allocated(s%u) .or. allocated(s%Hml), .false., &
             more="the arrays of a state are released")
  call release_leftovers(s)

  call allocate_surface_state(s, fx%G, use_temperature=.false., do_integrals=.true., omit_frazil=.true.)
  call check(error, allocated(s%sfc_density), .true., more="the surface density is allocated without temperature")
  call check(error, allocated(s%SST) .or. allocated(s%SSS) .or. allocated(s%frazil), .false., &
             more="there is no temperature, salinity or frazil without temperature")
  call check(error, allocated(s%ocean_mass), .true., more="the mass integral is allocated without temperature")
  call check(error, allocated(s%ocean_heat) .or. allocated(s%ocean_salt), .false., &
             more="there are no heat and salt integrals without temperature")
  call check(error, allocated(s%melt_potential) .or. allocated(s%taux_shelf) .or. allocated(s%fco2), .false., &
             more="the optional arrays are not allocated by default")
  call deallocate_surface_state(s)
  call release_leftovers(s)

  call allocate_surface_state(s, fx%G, use_temperature=.true., do_integrals=.false., omit_frazil=.true.)
  call check(error, allocated(s%SST) .and. allocated(s%SSS), .true., more="SST and SSS are allocated")
  call check(error, allocated(s%frazil) .or. allocated(s%ocean_mass), .false., &
             more="frazil can be omitted and the integrals skipped")
  call deallocate_surface_state(s)
  call release_leftovers(s)
  call test_fixture_end(fx)
end subroutine test_allocate

!> Release the arrays that deallocate_surface_state leaves allocated: the frazil and the ice shelf stresses are not
!! released by it (MOM_variables.F90, deallocate_surface_state), so that a later allocation of the same state would
!! fail for the frazil and ice shelf stresses, and the state would also keep memory.
subroutine release_leftovers(s)
  type(surface), intent(inout) :: s !< The surface state to clean up

  if (allocated(s%frazil)) deallocate(s%frazil)
  if (allocated(s%taux_shelf)) deallocate(s%taux_shelf)
  if (allocated(s%tauy_shelf)) deallocate(s%tauy_shelf)
end subroutine release_leftovers

!> A surface state without temperature, with the integrals, the melt potential and ice shelf stresses, whose fields
!! are the integers of known formulas of the indices of the unrotated array, is rotated by one, two and three
!! quarter turns onto a grid with the rotated horizontal indices.  Each scalar array is rotated as described in
!! the description of the module, the uniform velocities and ice shelf stresses become the rotated vectors, and the
!! flags of the temperature and salinity types are copied.
subroutine test_rotate_density(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(surface) :: s_in, s_out
  type(ocean_grid_type) :: G2 ! The rotated grid
  type(hor_index_type), target :: HI2 ! The rotated horizontal indices
  integer :: turns, i, j, m, n, ic, jc
  real :: ux, vx ! The velocity that is expected for the rotated grid [m s-1]
  real, parameter :: u0 = 0.3, v0 = 0.7 ! The uniform velocities of the unrotated state [m s-1]
  real, parameter :: tx0 = 0.02, ty0 = -0.05 ! The uniform ice shelf stresses of the unrotated state [Pa]

  call test_fixture_init(fx, "variables_rotate")
  associate (G => fx%G)
    m = G%ied - G%isd + 1 ; n = G%jed - G%jsd + 1
    call allocate_surface_state(s_in, G, use_temperature=.false., do_integrals=.true., use_meltpot=.true., &
                                use_iceshelves=.true.)
    do j=G%jsd,G%jed ; do i=G%isd,G%ied
      s_in%sfc_density(i,j) = 1000.0 + 0.1*(i-G%isd+1) + 0.01*(j-G%jsd+1)
      s_in%Hml(i,j) = 20.0 + (i-G%isd+1) + 100.0*(j-G%jsd+1)
      s_in%sea_lev(i,j) = 0.5*(i-G%isd+1) - 0.25*(j-G%jsd+1)
      s_in%melt_potential(i,j) = 3.0*(i-G%isd+1) + 7.0*(j-G%jsd+1)
      s_in%ocean_mass(i,j) = 1.0e3 + (i-G%isd+1)*(j-G%jsd+1)
    enddo ; enddo
    s_in%u(:,:) = u0 ; s_in%v(:,:) = v0
    s_in%taux_shelf(:,:) = tx0 ; s_in%tauy_shelf(:,:) = ty0
    s_in%T_is_conT = .true. ; s_in%S_is_absS = .true.

    do turns=1,3
      call rotate_hor_index(G%HI, turns, HI2)
      call clone_MOM_domain(G%Domain, G2%Domain)
      call MOM_grid_init(G2, fx%PF, HI=HI2)
      call rotate_surface_state(s_in, s_out, G2, turns)
      call check(error, allocated(s_out%sfc_density) .and. .not.allocated(s_out%SST), .true., &
                 more="the rotated state has no temperature, as the input")
      call check(error, size(s_out%sfc_density, 1) == size(s_in%sfc_density, merge(1, 2, modulo(turns, 2) == 0)), &
                 .true., more="the rotated state has the rotated shape")
      do j=1,size(s_out%Hml, 2) ; do i=1,size(s_out%Hml, 1)
        select case (turns)
          case (1) ; ic = j ; jc = n+1-i
          case (2) ; ic = m+1-i ; jc = n+1-j
          case default ; ic = m+1-j ; jc = i
        end select
        call check_real(error, s_out%sfc_density(i,j), s_in%sfc_density(ic+G%isd-1,jc+G%jsd-1), thr=0.0, &
                        more="the surface density is rotated")
        call check_real(error, s_out%Hml(i,j), s_in%Hml(ic+G%isd-1,jc+G%jsd-1), thr=0.0, &
                        more="the mixed layer depth is rotated")
        call check_real(error, s_out%sea_lev(i,j), s_in%sea_lev(ic+G%isd-1,jc+G%jsd-1), thr=0.0, &
                        more="the sea level is rotated")
        call check_real(error, s_out%melt_potential(i,j), s_in%melt_potential(ic+G%isd-1,jc+G%jsd-1), thr=0.0, &
                        more="the melt potential is rotated")
        call check_real(error, s_out%ocean_mass(i,j), s_in%ocean_mass(ic+G%isd-1,jc+G%jsd-1), thr=0.0, &
                        more="the mass integral is rotated")
      enddo ; enddo
      select case (turns)
        case (1) ; ux = -v0 ; vx = u0
        case (2) ; ux = -u0 ; vx = -v0
        case default ; ux = v0 ; vx = -u0
      end select
      call check_real(error, s_out%u(G2%isc,G2%jsc), ux, thr=1.0e-15, more="the velocity u is rotated as a vector")
      call check_real(error, s_out%v(G2%isc,G2%jsc), vx, thr=1.0e-15, more="the velocity v is rotated as a vector")
      select case (turns)
        case (1) ; ux = -ty0 ; vx = tx0
        case (2) ; ux = -tx0 ; vx = -ty0
        case default ; ux = ty0 ; vx = -tx0
      end select
      call check_real(error, s_out%taux_shelf(G2%isc,G2%jsc), ux, thr=1.0e-15, &
                      more="the ice shelf stress taux is rotated as a vector")
      call check_real(error, s_out%tauy_shelf(G2%isc,G2%jsc), vx, thr=1.0e-15, &
                      more="the ice shelf stress tauy is rotated as a vector")
      call check(error, s_out%T_is_conT .and. s_out%S_is_absS, .true., &
                 more="the types of temperature and salinity are copied")
      call deallocate_surface_state(s_out)
      call release_leftovers(s_out)
      call MOM_grid_end(G2)
    enddo
    call deallocate_surface_state(s_in)
    call release_leftovers(s_in)
  end associate
  call test_fixture_end(fx)
end subroutine test_rotate_density

end module MOM_variables_tests
