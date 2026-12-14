! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Piecewise Parabolic Method 1D reconstruction following Colella and Woodward, 1984, with PCM
!! in vanished layers
!!
!! This scheme is named for the hybgen_ppm_coefs() function ported from Hycom to the mom_hybgen_remap
!! module (reached with "PPM_HYBGEN"), which uses PCM for vanished layers. This implementation
!! (reached with "C_PPM_HYBGEN") is the recon1d_ppm_cw reconstruction (reached with "C_PPM_CW") with
!! PCM then used in vanished layers, i.e. layers with h <= h_neglect. It differs from "PPM_HYBGEN"
!! beyond round off in the second and penultimate cells, because recon1d_ppm_cw extrapolates the
!! slopes of the boundary cells from the interior whereas hybgen_ppm_coefs() uses zero slopes, and
!! next to vanished layers, because hybgen_ppm_coefs() also uses zero slopes in vanished layers when
!! estimating the edge values of their neighbors.
!!
!! The first version, recon1d_ppm_hybgen_v1 (reached with "C_PPM_HYBGEN_V1"), retains the
!! algorithm and expressions of "PPM_HYBGEN" so as to reproduce it bitwise.
module Recon1d_PPM_hybgen

use Recon1d_PPM_CW, only : PPM_CW

implicit none ; private

public PPM_hybgen

!> PPM reconstruction following Colella and Woodward, 1984, with PCM in vanished layers
!!
!! Implemented by extending recon1d_ppm_cw.
!!
!! The source for the methods ultimately used by this class are:
!! - init()                 -> recon1d_ppm_cw.init()
!! - reconstruct()             *locally defined
!! - average()              -> recon1d_ppm_cw.average()
!! - f()                    -> recon1d_ppm_cw.f()
!! - dfdx()                 -> recon1d_ppm_cw.dfdx()
!! - check_reconstruction() -> recon1d_ppm.check_reconstruction()
!! - destroy()              -> recon1d_ppm_cw.destroy()
!! - remap_to_sub_grid()    -> recon1d_type.remap_to_sub_grid()
!! - init_parent()          -> init()
!! - reconstruct_parent()   -> recon1d_ppm_cw.reconstruct()
type, extends (PPM_CW) :: PPM_hybgen

contains
  !> Implementation of the PPM_hybgen reconstruction
  procedure :: reconstruct => reconstruct

end type PPM_hybgen

contains

!> Calculate a 1D PPM_hybgen reconstruction based on h(:) and u(:)
!!
!! This is the PPM_CW reconstruction with PCM used in vanished layers (h <= h_neglect).
subroutine reconstruct(this, h, u)
  class(PPM_hybgen), intent(inout) :: this !< This reconstruction
  real,              intent(in)    :: h(*) !< Grid spacing (thickness) [typically H]
  real,              intent(in)    :: u(*) !< Cell mean values [A]
  ! Local variables
  integer :: k

  call this%reconstruct_parent(h, u)

  do k = 1, this%n
    if (h(k) <= this%h_neglect) then ! Vanished layers use PCM
      this%ul(k) = u(k)
      this%ur(k) = u(k)
    endif
  enddo

end subroutine reconstruct

!> \namespace recon1d_ppm_hybgen
!!

end module Recon1d_PPM_hybgen
