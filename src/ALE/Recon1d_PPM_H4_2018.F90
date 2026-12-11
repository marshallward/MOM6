! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Piecewise Parabolic Method 1D reconstruction with h4 interpolation for edges (2018 version)
!!
!! This implementation of PPM follows White and Adcroft 2008 \cite white2008, with cells
!! resorting to PCM for extrema including first and last cells in column.
!! This scheme differs from Colella and Woodward, 1984 \cite colella1984, in the method
!! of first estimating the fourth-order accurate edge values.
!! This uses numerical expressions that predate a 2019 refactoring.
!! The first and last cells are always limited to PCM.
module Recon1d_PPM_H4_2018

use Recon1d_PPM_H4_2019, only : PPM_H4_2019
use regrid_edge_values, only : bound_edge_values, check_discontinuous_edge_values
use regrid_solvers, only :  solve_linear_system

implicit none ; private

public PPM_H4_2018

!> PPM reconstruction following White and Adcroft, 2008
!!
!! Implemented by extending recon1d_ppm_h4_2019.
!!
!! The source for the methods ultimately used by this class are:
!! - init()                 -> recon1d_ppm_h4_2019.init()
!! - reconstruct()             *locally defined
!! - average()              -> recon1d_ppm_h4_2019.average()
!! - f()                    -> recon1d_ppm_h4_2019.f()
!! - dfdx()                 -> recon1d_ppm_h4_2019.dfdx()
!! - check_reconstruction() -> recon1d_ppm_h4_2019.check_reconstruction()
!! - destroy()              -> recon1d_ppm_h4_2019.destroy()
!! - remap_to_sub_grid()    -> recon1d_type.remap_to_sub_grid()
!! - init_parent()          -> recon1d_ppm_h4_2019.init()
!! - reconstruct_parent()   -> recon1d_ppm_h4_2019.reconstruct()
type, extends (PPM_H4_2019) :: PPM_H4_2018

contains
  !> Implementation of the PPM_H4_2018 reconstruction
  procedure :: reconstruct => reconstruct

end type PPM_H4_2018

contains

!> Calculate a 1D PPM_H4_2018 reconstructions based on h(:) and u(:)
subroutine reconstruct(this, h, u)
  class(PPM_H4_2018), intent(inout) :: this !< This reconstruction
  real,               intent(in)    :: h(*) !< Grid spacing (thickness) [typically H]
  real,               intent(in)    :: u(*) !< Cell mean values [A]
  ! Local variables
  real :: slp ! The PLM slopes (difference across cell) [A]
  real :: u_l, u_r, u_c ! Left, right, and center values [A]
  real :: h_l, h_c, h_r ! Thickness of left, center and right cells [H]
  real :: h0, h1, h2, h3        ! temporary thicknesses [H]
  real :: h_min                 ! A minimal cell width [H]
  real :: f1                    ! An auxiliary variable [H]
  real :: f2                    ! An auxiliary variable [A H]
  real :: f3                    ! An auxiliary variable [H-1]
  real :: et1, et2, et3         ! terms the expression for edge values [A H]
  real :: dx                    ! Difference of successive values of x [H]
  real :: f                     ! value of polynomial at x in arbitrary units [A]
  real :: edge_l, edge_r        ! Edge values (left and right) [A]
  real :: expr1, expr2          ! Temporary expressions [A2]
  real, parameter :: hMinFrac = 1.e-5  !< A minimum fraction for min(h)/sum(h) [nondim]
  real, dimension(5) :: x ! Coordinate system with 0 at edges [H]
  real :: edge_values(this%n,2) ! Edge values [A]
  real :: ppoly_coef(this%n,3) ! Polynomial coefficients [A]
  real, dimension(4,4) :: A ! Differences in successive positions raised to various powers,
                            ! in units that vary with the second (j) index as [H^j]
  real, dimension(4)   :: B ! The right hand side of the system to solve for C [A H]
  real, dimension(4)   :: C ! The coefficients of a fit polynomial in units that vary
                            ! with the index (j) as [A H^(j-1)]
  integer :: k, n, j

  n = this%n

  ! Loop on interior cells
  do K = 3, n-1

    h0 = h(k-2)
    h1 = h(k-1)
    h2 = h(k)
    h3 = h(k+1)

    ! Avoid singularities when consecutive pairs of h vanish
    if (h0+h1==0.0 .or. h1+h2==0.0 .or. h2+h3==0.0) then
      h_min = hMinFrac*max( this%h_neglect, h0+h1+h2+h3 )
      h0 = max( h_min, h(k-2) )
      h1 = max( h_min, h(k-1) )
      h2 = max( h_min, h(k) )
      h3 = max( h_min, h(k+1) )
    endif

    f1 = (h0+h1) * (h2+h3) / (h1+h2)
    f2 = h2 * u(k-1) + h1 * u(k)
    f3 = 1.0 / (h0+h1+h2) + 1.0 / (h1+h2+h3)
    et1 = f1 * f2 * f3
    et2 = ( h2 * (h2+h3) / ( (h0+h1+h2)*(h0+h1) ) ) * &
          ((h0+2.0*h1) * u(k-1) - h1 * u(k-2))
    et3 = ( h1 * (h0+h1) / ( (h1+h2+h3)*(h2+h3) ) ) * &
          ((2.0*h2+h3) * u(k) - h2 * u(k+1))
    edge_values(k,1) = (et1 + et2 + et3) / ( h0 + h1 + h2 + h3)
    edge_values(k-1,2) = edge_values(k,1)

  enddo ! end loop on interior cells

  ! Determine first two edge values
  h_min = max( this%h_neglect, hMinFrac * (((h(1) + h(2)) + h(3)) + h(4)) )
  x(1) = 0.0
  do k = 1,4
    dx = max(h_min, h(k) )
    x(k+1) = x(k) + dx
    do j = 1,4 ; A(k,j) = ( (x(k+1)**j) - (x(k)**j) ) / real(j) ; enddo
    B(k) = u(k) * dx
  enddo

  call solve_linear_system( A, B, C, 4 )

  ! Set the edge values of the first cell
  f = 0.0
  do k = 1, 4
    f = f + C(k) * ( x(1)**(k-1) )
  enddo
  edge_values(1,1) = f
  f = 0.0
  do k = 1, 4
    f = f + C(k) * ( x(2)**(k-1) )
  enddo
  edge_values(1,2) = f
  edge_values(2,1) = edge_values(1,2)

  ! Determine two edge values of the last cell
  h_min = max( this%h_neglect, hMinFrac * (((h(n-3) + h(n-2)) + h(n-1)) + h(n)) )
  x(1) = 0.0
  do k = 1,4
    dx = max(h_min, h(n-4+k) )
    x(k+1) = x(k) + dx
    do j = 1,4 ; A(k,j) = ( (x(k+1)**j) - (x(k)**j) ) / real(j) ; enddo
    B(k) = u(n-4+k) * dx
  enddo

  call solve_linear_system( A, B, C, 4 )

  ! Set the last and second to last edge values
  f = 0.0
  do k = 1, 4
    f = f + C(k) * ( x(5)**(k-1) )
  enddo
  edge_values(n,2) = f
  f = 0.0
  do k = 1, 4
    f = f + C(k) * ( x(4)**(k-1) )
  enddo
  edge_values(n,1) = f
  edge_values(n-1,2) = edge_values(n,1)

  ! Bound edge values
  call bound_edge_values( n, h, u, edge_values, this%h_neglect, answer_date=20180101 )

  ! Make discontinuous edge values monotonic
  call check_discontinuous_edge_values( n, u, edge_values )

  ! Loop on interior cells to apply the standard
  ! PPM limiter (Colella & Woodward, JCP 84)
  do k = 2,n-1

    ! Get cell averages
    u_l = u(k-1)
    u_c = u(k)
    u_r = u(k+1)

    edge_l = edge_values(k,1)
    edge_r = edge_values(k,2)

    if ( (u_r - u_c)*(u_c - u_l) <= 0.0) then
      ! Flatten extremum
      edge_l = u_c
      edge_r = u_c
    else
      expr1 = 3.0 * (edge_r - edge_l) * ( (u_c - edge_l) + (u_c - edge_r))
      expr2 = (edge_r - edge_l) * (edge_r - edge_l)
      if ( expr1 > expr2 ) then
        ! Place extremum at right edge of cell by adjusting left edge value
        edge_l = u_c + 2.0 * ( u_c - edge_r )
        edge_l = max( min( edge_l, max(u_l, u_c) ), min(u_l, u_c) ) ! In case of round off
      elseif ( expr1 < -expr2 ) then
        ! Place extremum at left edge of cell by adjusting right edge value
        edge_r = u_c + 2.0 * ( u_c - edge_l )
        edge_r = max( min( edge_r, max(u_r, u_c) ), min(u_r, u_c) ) ! In case of round off
      endif
    endif
    ! This checks that the difference in edge values is representable
    ! and avoids overshoot problems due to round off.
    !### The 1.e-60 needs to have units of [A], so this dimensionally inconsistent.
    if ( abs( edge_r - edge_l )<max(1.e-60,epsilon(u_c)*abs(u_c)) ) then
      edge_l = u_c
      edge_r = u_c
    endif

    edge_values(k,1) = edge_l
    edge_values(k,2) = edge_r

  enddo ! end loop on interior cells

  ! PCM within boundary cells
  edge_values(1,:) = u(1)
  edge_values(n,:) = u(n)

  ! Store reconstruction
  do k = 1, n
    this%u_mean(k) = u(k)
    this%ul(k) = edge_values(k,1)
    this%ur(k) = edge_values(k,2)
  enddo

end subroutine reconstruct

!> \namespace recon1d_ppm_h4_2018
!!

end module Recon1d_PPM_H4_2018
