! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Piecewise Parabolic Method 1D reconstruction in model index space with linear
!! extrapolation for first and last cells
!!
!! This implementation of PPM follows Colella and Woodward, 1984, using uniform thickness
!! and with cells resorting to PCM for local extrema. First and last cells use a PLM
!! representation with slope set by matching the edge of the first interior cell.
module Recon1d_EPPM_CWK

use Recon1d_type, only : Recon1d
use Recon1d_PPM_CWK, only : PPM_CWK

implicit none ; private

public EPPM_CWK

!> PPM reconstruction in index space (no grid dependence) with linear extrapolation
!! for first and last cells.
!!
!! Implemented by extending recon1d_ppm_cwk.
!!
!! The source for the methods ultimately used by this class are:
!! - init()                 -> recon1d_ppm_cwk.init()
!! - reconstruct()             *locally defined
!! - average()              -> recon1d_ppm_cwk.average()
!! - f()                    -> recon1d_ppm_cwk.f()
!! - dfdx()                 -> recon1d_ppm_cwk.dfdx()
!! - check_reconstruction() -> recon1d_ppm.check_reconstruction()
!! - destroy()              -> recon1d_ppm_cwk.destroy()
!! - remap_to_sub_grid()    -> recon1d_type.remap_to_sub_grid()
!! - init_parent()          -> recon1d_ppm_cwk.init()
!! - reconstruct_parent()   -> recon1d_ppm_cwk.reconstruct()
type, extends (PPM_CWK) :: EPPM_CWK

contains
  !> Implementation of the EPPM_CWK reconstruction
  procedure :: reconstruct => reconstruct
  !> The fewest cells in a column that EPPM_CWK can be used for, which is three
  procedure, nopass :: min_cells => three_cells

end type EPPM_CWK

contains

!> Returns 3, the fewest cells that EPPM_CWK can be used for
integer function three_cells()

  three_cells = 3

end function three_cells

!> Calculate a 1D EPPM_CWK reconstructions based on h(:) and u(:)
subroutine reconstruct(this, h, u)
  class(EPPM_CWK), intent(inout) :: this !< This reconstruction
  real,            intent(in)    :: h(*) !< Grid spacing (thickness) [typically H]
  real,            intent(in)    :: u(*) !< Cell mean values [A]
  ! Local variables
  real :: dul, dur ! Left and right cell PLM slopes [A]
  real :: u0, u1, u2 ! Far left, left, and right cell values [A]
  real :: edge ! Edge value between cell k-1 and k [A]
  real :: u_min, u_max ! Minimum and maximum value across edge [A]
  real :: a6 ! Colella and Woodward curvature [A]
  real :: du ! Difference between edges across cell [A]
  real :: slp(this%n) ! PLM slope [A]
  real, parameter :: one_sixth = 1. / 6. ! 1/6 [nondim]
  integer :: k, n

  n = this%n

  call this%reconstruct_parent( h, u )

  ! Extrapolate in first cell
  this%ur(1) = this%ul(2) ! Assume ur=ul on right edge
  this%ul(1) = u(1) + ( u(1) - this%ur(1) ) ! Linearly extrapolat across cell

  ! Extrapolate in last cell
  this%ul(n) = this%ur(n-1) ! Assume ul=ur on left edge
  this%ur(n) = u(n) + ( u(n) - this%ul(n) ) ! Linearly extrapolat across cell

end subroutine reconstruct

!> \namespace recon1d_eppm_cwk
!!

end module Recon1d_EPPM_CWK
