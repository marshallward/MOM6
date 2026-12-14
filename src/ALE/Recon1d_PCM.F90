! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> 1D reconstructions using the Piecewise Constant Method (PCM)
module Recon1d_PCM

use Recon1d_type, only : Recon1d

implicit none ; private

public PCM

!> PCM (piecewise constant) reconstruction
!!
!! The source for the methods ultimately used by this class are:
!!   init()                    *locally defined
!!   reconstruct()             *locally defined
!!   average()                 *locally defined
!!   f()                       *locally defined
!!   dfdx()                    *locally defined
!! - x()                       *locally defined
!!   check_reconstruction()    *locally defined
!!   destroy()                 *locally defined
!!   remap_to_sub_grid()    -> Recon1d%remap_to_sub_grid()
!!   init_parent()          -> init()
!!   reconstruct_parent()   -> parent()
type, extends (Recon1d) :: PCM

contains
  !> Implementation of the PCM initialization
  procedure :: init => init
  !> Implementation of the PCM reconstruction
  procedure :: reconstruct => reconstruct
  !> Implementation of the PCM average over an interval [A]
  procedure :: average => average
  !> Implementation of evaluating the PCM reconstruction at a point [A]
  procedure :: f => f
  !> Implementation of the derivative of the PCM reconstruction at a point [A]
  procedure :: dfdx => dfdx
  !> Implementation of solver for x: f(x)=t
  procedure :: x => x
  !> Implementation of deallocation for PCM
  procedure :: destroy => destroy
  !> Implementation of check reconstruction for the PCM reconstruction
  procedure :: check_reconstruction => check_reconstruction

  !> Duplicate interface to init()
  procedure :: init_parent => init
  !> Duplicate interface to reconstruct()
  procedure :: reconstruct_parent => reconstruct

end type PCM

contains

!> Initialize a 1D PCM reconstruction for n cells
subroutine init(this, n, h_neglect, check)
  class(PCM),        intent(out) :: this      !< This reconstruction
  integer,           intent(in)  :: n         !< Number of cells in this column
  real, optional,    intent(in)  :: h_neglect !< A negligibly small width used in cell reconstructions [H].
                                              !! Not used by PCM.
  logical, optional, intent(in)  :: check     !< If true, enable some consistency checking

  if (present(h_neglect)) this%n = n ! no-op to avoid compiler warning about unused dummy argument
  if (present(check)) this%check = check

  this%n = n

  allocate( this%u_mean(n) )

  this%is_initialized = .true.

end subroutine init

!> Calculate a 1D PCM reconstructions based on h(:) and u(:)
subroutine reconstruct(this, h, u)
  class(PCM), intent(inout) :: this !< This reconstruction
  real,       intent(in)    :: h(*) !< Grid spacing (thickness) [typically H]
  real,       intent(in)    :: u(*) !< Cell mean values [A]
  ! Local variables
  integer :: k

  this%u_mean(1) = h(1) ! no-op to avoid compiler warning about unused dummy argument

  do k = 1, this%n
    this%u_mean(k) = u(k)
  enddo

end subroutine reconstruct

!> Value of PCM reconstruction at a point in cell k [A]
real function f(this, k, x)
  class(PCM), intent(in) :: this !< This reconstruction
  integer,    intent(in) :: k    !< Cell number
  real,       intent(in) :: x    !< Non-dimensional position within element [nondim]

  f = this%u_mean(k)

end function f

!> Derivative of PCM reconstruction at a point in cell k [A]
real function dfdx(this, k, x)
  class(PCM), intent(in) :: this !< This reconstruction
  integer,    intent(in) :: k    !< Cell number
  real,       intent(in) :: x    !< Non-dimensional position within element [nondim]

  dfdx = 0.

end function dfdx

!> Solver for x: f(x)=t
real function x(this, k, t)
  class(PCM), intent(in) :: this !< This reconstruction
  integer,    intent(in) :: k    !< Cell number
  real,       intent(in) :: t    !< Value to solve for [A]
  real :: slp  ! Difference across cell [A]

  slp = this%u_mean(min(k+1,this%n)) - this%u_mean(max(k-1,1))
  if ( abs(slp) > 0. ) slp = sign(1., slp)
  x = 0.5 ! Fall back if t==u_mean
  ! if t>u_mean & slp=1 then x=1
  ! if t<u_mean & slp=1 then x=0
  ! if t>u_mean & slp=-1 then x=0
  ! if t<u_mean & slp=-1 then x=1
  ! if slp=0 then x=0.5
  if ( abs(t - this%u_mean(k)) > 0. ) x = 0.5 + slp * sign(0.5, t - this%u_mean(k))
end function x

!> Average between xa and xb for cell k of a 1D PCM reconstruction [A]
real function average(this, k, xa, xb)
  class(PCM), intent(in) :: this !< This reconstruction
  integer,    intent(in) :: k    !< Cell number
  real,       intent(in) :: xa   !< Start of averaging interval on element (0 to 1) [nondim]
  real,       intent(in) :: xb   !< End of averaging interval on element (0 to 1) [nondim]

  average = xb + xa ! no-op to avoid compiler warnings about unused dummy argument
  average = this%u_mean(k)

end function average

!> Deallocate the PCM reconstruction
subroutine destroy(this)
  class(PCM), intent(inout) :: this !< This reconstruction

  deallocate( this%u_mean )

end subroutine destroy

!> Checks the PCM reconstruction for consistency
logical function check_reconstruction(this, h, u)
  class(PCM), intent(in) :: this !< This reconstruction
  real,       intent(in) :: h(*) !< Grid spacing (thickness) [typically H]
  real,       intent(in) :: u(*) !< Cell mean values [A]
  ! Local variables
  integer :: k

  check_reconstruction = .false.

  do k = 1, this%n
    if ( abs( this%u_mean(k) - u(k) ) > 0. ) check_reconstruction = .true.
  enddo

end function check_reconstruction

!> \namespace recon1d_pcm
!!

end module Recon1d_PCM
