! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Piecewise Linear Method 1D reconstruction in index space and boundary extrapolation
!!
!! This implementation of PLM follows Colella and Woodward, 1984 \cite colella1984, except for assuming
!! uniform resolution so that the method is independent of grid spacing. The cell-wise reconstructions
!! are limited so that the edge values (which are also the extrema in a cell) are bounded by the neighbors.
!! The slope of the first and last cells are set so that the first interior edge values match the interior
!! cell (i.e. extrapolates from the interior).
module Recon1d_EMPLM_CWK

use Recon1d_MPLM_CWK, only : MPLM_CWK

implicit none ; private

public EMPLM_CWK

!> PLM reconstruction following Colella and Woodward, 1984
!!
!! Implemented by extending recon1d_mplm_cwk.
!!
!! The source for the methods ultimately used by this class are:
!! - init()                 -> recon1d_mplm_cwk -> recon1d_plm_cw.init()
!! - reconstruct()             *locally defined
!! - average()              -> recon1d_mplm_cwk -> recon1d_plm_cw.average()
!! - f()                    -> recon1d_mplm_cwk -> recon1d_plm_cw.f()
!! - dfdx()                 -> recon1d_mplm_cwk -> recon1d_plm_cw.dfdx()
!! - check_reconstruction() -> recon1d_plm.check_reconstruction()
!! - destroy()              -> recon1d_mplm_cwk -> recon1d_plm_cw.destroy()
!! - remap_to_sub_grid()    -> recon1d_type.remap_to_sub_grid()
!! - init_parent()          -> init()
!! - reconstruct_parent()   -> recon1d_mplm_cwk.reconstruct()
type, extends (MPLM_CWK) :: EMPLM_CWK

contains
  !> Implementation of the EMPLM_CWK reconstruction
  procedure :: reconstruct => reconstruct
  !> The fewest cells in a column that EMPLM_CWK can be used for, which is three
  procedure, nopass :: min_cells => three_cells

end type EMPLM_CWK

contains

!> Returns 3, the fewest cells that EMPLM_CWK can be used for
integer function three_cells()

  three_cells = 3

end function three_cells

!> Calculate a 1D PLM reconstructions based on h(:) and u(:)
subroutine reconstruct(this, h, u)
  class(EMPLM_CWK), intent(inout) :: this !< This reconstruction
  real,             intent(in)    :: h(*) !< Grid spacing (thickness) [typically H]
  real,             intent(in)    :: u(*) !< Cell mean values [A]
  ! Local variables
  real :: slp ! The PLM slopes (difference across cell) [A]
  real :: sigma_l, sigma_c, sigma_r ! Left, central and right slope estimates as
                                    ! differences across the cell [A]
  real :: u_min, u_max ! Minimum and maximum value across cell [A]
  real :: u_l, u_r, u_c ! Left, right, and center values [A]
  real :: u_e(this%n+1) ! Average of edge values [A]
  integer :: k, n

  n = this%n

  call this%reconstruct_parent(h, u)

  this%ur(1) = this%ul(2)
  this%ul(1) = u(1) + ( u(1) - this%ur(1) )

  this%ul(n) = this%ur(n-1)
  this%ur(n) = u(n) + ( u(n) - this%ul(n) )

end subroutine reconstruct

!> \namespace recon1d_emplm_cwk
!!

end module Recon1d_EMPLM_CWK
