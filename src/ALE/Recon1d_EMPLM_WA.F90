! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Extrapolated-Monotonized Piecewise Linear Method 1D reconstruction
!!
!! This extends MPLM_WA, following White and Adcroft, 2008 \cite white2008, by extrapolating for the slopes of the
!! first and last cells. This extrapolation is used by White et al., 2009, during grid-generation.
module Recon1d_EMPLM_WA

use Recon1d_MPLM_WA, only : MPLM_WA

implicit none ; private

public EMPLM_WA

!> Extraplated Monotonic PLM reconstruction of White and Adcroft, 2008
!!
!! The source for the methods ultimately used by this class are:
!! - init()                 -> recon1d_mplm_wa           -> recon1d_plm_cw.init()
!! - reconstruct()             *locally defined
!! - average()              -> recon1d_mplm_wa           -> recon1d_plm_cw.average()
!! - f()                    -> recon1d_mplm_wa           -> recon1d_plm_cw.f()
!! - dfdx()                 -> recon1d_mplm_wa           -> recon1d_plm_cw.dfdx()
!! - check_reconstruction() -> recon1d_plm.check_reconstruction()
!! - destroy()              -> recon1d_mplm_wa           -> recon1d_plm_cw.destroy()
!! - remap_to_sub_grid()    -> recon1d_mplm_wa           -> recon1d_plm_cw        -> recon1d_type.remap_to_sub_grid()
!! - init_parent()          -> recon1d_mplm_wa           -> recon1d_plm_cw.init()
!! - reconstruct_parent()   -> recon1d_mplm_wa.reconstruct()
type, extends (MPLM_WA) :: EMPLM_WA

contains
  !> Implementation of the EMPLM_WA reconstruction with boundary extrapolation
  procedure :: reconstruct => reconstruct
  !> The fewest cells in a column that EMPLM_WA can be used for, which is three
  procedure, nopass :: min_cells => three_cells

end type EMPLM_WA

contains

!> Returns 3, the fewest cells that EMPLM_WA can be used for
integer function three_cells()

  three_cells = 3

end function three_cells

!> Calculate a 1D PLM reconstruction based on h(:) and u(:)
subroutine reconstruct(this, h, u)
  class(EMPLM_WA), intent(inout) :: this !< This reconstruction
  real,            intent(in)    :: h(*) !< Grid spacing (thickness) [typically H]
  real,            intent(in)    :: u(*) !< Cell mean values [A]
  ! Local variables
  integer :: n
  real :: slope ! Difference of u across cell [A]
  real :: edge_h2 ! Edge value found by linear interpolation [A]
  real :: slope_h2 ! Twice the difference between cell center and 2nd order edge value [A]
  real :: slope_e ! Twice the difference between cell center and neighbor edge value [A]
  real :: hn, hc ! Neighbor and central cell thicknesses adjusted by h_neglect [H]
  real :: u_min, u_max ! Working values for bounding edge values [A]

  ! Use parent (MPLM_WA) reconstruction
  call this%reconstruct_parent(h, u)

  ! Fix reconstruction for first cell
  ! Avoid division by zero for vanished cells
  hn = h(2) + this%h_neglect
  hc = h(1) + this%h_neglect
  edge_h2 = ( u(2) * hc + u(1) * hn ) / ( hn + hc )
  slope_h2 = 2.0 * ( edge_h2 - u(1) )
  slope_e = 2.0 * ( this%ul(2) - u(1) )
  slope = sign( min( abs(slope_h2), abs(slope_e) ), u(2) - u(1) )
  edge_h2 = u(1) + 0.5 * slope
  u_min = min( this%ul(2), u(1) )
  u_max = max( this%ul(2), u(1) )
  this%ur(1) = max( u_min, min( u_max, edge_h2 ) )
  this%ul(1) = u(1) - 0.5 * slope
! slope = - PLM_extrapolate_slope( h(2), h(1), this%h_neglect, this%ul(2), u(1) )
! this%ul(1) = u(1) - 0.5 * slope
! this%ur(1) = u(1) + 0.5 * slope

  ! Fix reconstruction for last cell
  n = this%n
  ! Avoid division by zero for vanished cells
  hn = h(n-1) + this%h_neglect
  hc = h(n) + this%h_neglect
  edge_h2 = ( u(n-1) * hc + u(n) * hn ) / ( hn + hc )
  slope_h2 = 2.0 * ( u(n) - edge_h2 )
  slope_e = 2.0 * ( u(n) - this%ur(n-1) )
  slope = sign( min( abs(slope_h2), abs(slope_e) ), u(n) - u(n-1) )
  edge_h2 = u(n) - 0.5 * slope
  u_min = min( this%ur(n-1), u(n) )
  u_max = max( this%ur(n-1), u(n) )
  this%ul(n) = max( u_min, min( u_max, edge_h2 ) )
  this%ur(n) = u(n) + 0.5 * slope
! slope = PLM_extrapolate_slope( h(n-1), h(n), this%h_neglect, this%ur(n-1), u(n) )
! this%ul(n) = u(n) - 0.5 * slope
! this%ur(n) = u(n) + 0.5 * slope

end subroutine reconstruct

!> Returns a PLM slope using h2 extrapolation from a cell to the left, in the same
!! arbitrary units as the input values [A].
!! Use the negative to extrapolate from the cell to the right.
real elemental pure function PLM_extrapolate_slope(h_l, h_c, h_neglect, u_l, u_c)
  real, intent(in) :: h_l !< Thickness of left cell in arbitrary grid thickness units [H]
  real, intent(in) :: h_c !< Thickness of center cell in arbitrary grid thickness units [H]
  real, intent(in) :: h_neglect !< A negligible thickness [H]
  real, intent(in) :: u_l !< Value of left cell in arbitrary units [A]
  real, intent(in) :: u_c !< Value of center cell in arbitrary units [A]
  ! Local variables
  real :: left_edge ! Left edge value [A]
  real :: hl, hc ! Left and central cell thicknesses [H]

  ! Avoid division by zero for vanished cells
  hl = h_l + h_neglect
  hc = h_c + h_neglect

  ! The h2 scheme is used to compute the left edge value
  left_edge = (u_l*hc + u_c*hl) / (hl + hc)

  PLM_extrapolate_slope = 2.0 * ( u_c - left_edge )

end function PLM_extrapolate_slope

!> \namespace recon1d_emplm_wa
!!

end module Recon1d_EMPLM_WA
