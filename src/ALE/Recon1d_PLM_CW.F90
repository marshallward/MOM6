! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Piecewise Linear Method 1D reconstruction
!!
!! This implementation of PLM follows Colella and Woodward, 1984 \cite colella1984, with cells
!! resorting to PCM for extrema including the first and last cells in column.
!! The cell-wise reconstructions are limited so that the edge values (which are also the extrema
!! in a cell) are bounded by the neighboring cell means.
!! This does not yield monotonic profiles for the general remapping problem.
module Recon1d_PLM_CW

use Recon1d_PLM, only : PLM

implicit none ; private

public PLM_CW

!> PLM reconstruction following Colella and Woodward, 1984
!!
!! The source for the methods ultimately used by this class are:
!! - init()                    *locally defined
!! - reconstruct()             *locally defined
!! - average()                 *locally defined
!! - f()                       *locally defined
!! - dfdx()                    *locally defined
!! - x()                       *locally defined
!! - check_reconstruction() -> recon1d_plm.check_reconstruction()
!! - destroy()                 *locally defined
!! - remap_to_sub_grid()    -> recon1d_type.remap_to_sub_grid()
!! - init_parent()          -> init()
!! - reconstruct_parent()   -> reconstruct()
type, extends (PLM) :: PLM_CW

contains
  !> Implementation of the PLM_CW initialization
  procedure :: init => init
  !> Implementation of the PLM_CW reconstruction
  procedure :: reconstruct => reconstruct
  !> Implementation of the PLM_CW average over an interval [A]
  procedure :: average => average
  !> Implementation of evaluating the PLM_CW reconstruction at a point [A]
  procedure :: f => f
  !> Implementation of the derivative of the PLM_CW reconstruction at a point [A]
  procedure :: dfdx => dfdx
  !> Implementation of solver for x: f(x)=t
  procedure :: x => x
  !> Implementation of deallocation for PLM_CW
  procedure :: destroy => destroy

  !> Duplicate interface to init()
  procedure :: init_parent => init
  !> Duplicate interface to reconstruct()
  procedure :: reconstruct_parent => reconstruct

end type PLM_CW

contains

!> Initialize a 1D PLM reconstruction for n cells
subroutine init(this, n, h_neglect, check)
  class(PLM_CW),     intent(out) :: this      !< This reconstruction
  integer,           intent(in)  :: n         !< Number of cells in this column
  real, optional,    intent(in)  :: h_neglect !< A negligibly small width used in cell reconstructions [H]
  logical, optional, intent(in)  :: check     !< If true, enable some consistency checking

  this%n = n

  allocate( this%u_mean(n) )
  allocate( this%ul(n) )
  allocate( this%ur(n) )

  this%h_neglect = tiny( this%u_mean(1) )
  if (present(h_neglect)) this%h_neglect = h_neglect
  this%check = .false.
  if (present(check)) this%check = check

  this%is_initialized = .true.

  ! PLM is not globally monotonic, so the edge values are not ordered across edges
  this%check_edges_ordered = .false.

end subroutine init

!> Calculate a 1D PLM reconstructions based on h(:) and u(:)
subroutine reconstruct(this, h, u)
  class(PLM_CW), intent(inout) :: this !< This reconstruction
  real,          intent(in)    :: h(*) !< Grid spacing (thickness) [typically H]
  real,          intent(in)    :: u(*) !< Cell mean values [A]
  ! Local variables
  real :: slp ! The PLM slopes (difference across cell) [A]
  real :: sigma_l, sigma_c, sigma_r ! Left, central and right slope estimates as
                                    ! differences across the cell [A]
  real :: wsig_l, wsig_r ! Weighted left and right differences used in sigma_c [A]
  real :: u_min, u_max ! Minimum and maximum value across cell [A]
  real :: u_l, u_r, u_c ! Left, right, and center values [A]
  real :: h_l, h_c, h_r ! Thickness of left, center and right cells [H]
  real :: h_c0 ! Thickness of center with h_neglect added [H]
  integer :: k, n

  n = this%n

  ! Loop over all cells
  do k = 1, n
    this%u_mean(k) = u(k)
  enddo

  ! Boundary cells use PCM
  this%ul(1) = u(1)
  this%ur(1) = u(1)

  ! Loop over interior cells
  do k = 2, n-1
    u_l = u(k-1)
    u_c = u(k)
    u_r = u(k+1)

    ! Side differences
    sigma_r = ( u_r - u_c )
    sigma_l = ( u_c - u_l )

    h_l = h(k-1)
    h_c = h(k)
    h_r = h(k+1)
    ! Avoids division by zero
    h_c0 = ( h_c + this%h_neglect )

    ! This is the second order slope given by equation 1.7 of
    ! Piecewise Parabolic Method, Colella and Woodward (1984),
    ! http://dx.doi.org/10.1016/0021-991(84)90143-8.
    ! For uniform resolution it simplifies to ( u_r - u_l )/2 .
    ! The two weighted differences are evaluated in separate statements so that neither product
    ! can be fused with the sum (FMA), which would make the slope of a reflected column differ
    ! from the negated slope. Some compilers fuse products with sums despite parentheses.
    ! Each right-hand side is also enclosed in parentheses so that compilers that inline
    ! statements into later expressions keep them intact.
    wsig_r = ( ( ( ( 2.*h_l ) + h_c ) / ( h_r + h_c0 ) ) * sigma_r )
    wsig_l = ( ( ( ( 2.*h_r ) + h_c ) / ( h_l + h_c0 ) ) * sigma_l )
    sigma_c = ( ( h_c / ( h_c0 + ( h_l + h_r ) ) ) * ( wsig_r + wsig_l ) )

    ! Limit slope so that reconstructions are bounded by neighbors
    u_min = min( u_l, u_c, u_r )
    u_max = max( u_l, u_c, u_r )

    if ( (sigma_l * sigma_r) > 0.0 ) then
      ! This limits the slope so that the edge values are bounded by the two cell averages spanning the edge
      slp = sign( min( abs(sigma_c), 2.*min( u_c - u_min, u_max - u_c ) ), sigma_c )
    else
      ! Extrema in the mean values require a PCM reconstruction
      slp = 0.0
    endif

    ! Left edge
    u_min = min( u_c, u_l )
    u_max = max( u_c, u_l )
    u_l = u_c - 0.5 * slp
    this%ul(k) = max( min( u_l, u_max), u_min )

    ! Right edge
    u_min = min( u_c, u_r )
    u_max = max( u_c, u_r )
    u_r = u_c + 0.5 * slp
    this%ur(k) = max( min( u_r, u_max), u_min )
  enddo

  ! Boundary cells use PCM
  this%ul(n) = u(n)
  this%ur(n) = u(n)

end subroutine reconstruct

!> Value of PLM_CW reconstruction at a point in cell k [A]
real function f(this, k, x)
  class(PLM_CW), intent(in) :: this !< This reconstruction
  integer,       intent(in) :: k    !< Cell number
  real,          intent(in) :: x    !< Non-dimensional position within element [nondim]
  real :: xc ! Bounded version of x [nondim]
  real :: du ! Difference across cell [A]
  real :: u_a, u_b ! Two estimate of f [A]

  du = this%ur(k) - this%ul(k)
  xc = max( 0., min( 1., x ) )

  ! This expression for u_a can overshoot u_r but is good for x<<1
  u_a = this%ul(k) + du * xc
  ! This expression for u_b can overshoot u_l but is good for 1-x<<1
  u_b = this%ur(k) + du * ( xc - 1. )

  ! Since u_a and u_b are both bounded, this will perserve uniformity
  f = 0.5 * ( u_a + u_b )

end function f

!> Derivative of PLM_CW reconstruction at a point in cell k [A]
real function dfdx(this, k, x)
  class(PLM_CW), intent(in) :: this !< This reconstruction
  integer,       intent(in) :: k    !< Cell number
  real,          intent(in) :: x    !< Non-dimensional position within element [nondim]

  dfdx = this%ur(k) - this%ul(k)

end function dfdx

!> Solver for x such that f(x)=t
real function x(this, k, t)
  class(PLM_CW), intent(in) :: this !< This reconstruction
  integer,       intent(in) :: k    !< Cell number
  real,          intent(in) :: t    !< Value to solve for [A]
  real :: slp ! Difference across cell [A]

  slp = this%ur(k) - this%ul(k)
  if ( abs(slp) > 0. ) then
    x = ( t - this%ul(k) ) / slp
    x = max( 0., min( x, 1. ) )
  else
    slp = this%ul(min(k+1,this%n)) - this%ur(max(k-1,1))
    if ( abs(slp) > 0. ) slp = sign(1., slp)
    x = 0.5 ! Fall back if t==u_mean
    ! if t>u_mean & slp=1 then x=1
    ! if t<u_mean & slp=1 then x=0
    ! if t>u_mean & slp=-1 then x=0
    ! if t<u_mean & slp=-1 then x=1
    ! if t=u_mean then slp=0
    ! if slp=0 then x=0.5
    if ( abs(t - this%u_mean(k)) > 0. ) x = 0.5 + slp * sign(0.5, t - this%u_mean(k))
  endif
end function x

!> Average between xa and xb for cell k of a 1D PLM reconstruction [A]
real function average(this, k, xa, xb)
  class(PLM_CW), intent(in) :: this !< This reconstruction
  integer,       intent(in) :: k    !< Cell number
  real,          intent(in) :: xa   !< Start of averaging interval on element (0 to 1) [nondim]
  real,          intent(in) :: xb   !< End of averaging interval on element (0 to 1) [nondim]
  real :: xmab ! Mid-point between xa and xb (0 to 1) [nondim]
  real :: u_a, u_b ! Values at xa and xb [A]

  ! This form is not guaranteed to be bounded by {ul,ur}
! u_a = this%ul(k) * ( 1. - xa ) + this%ur(k) * xa
! u_b = this%ul(k) * ( 1. - xb ) + this%ur(k) * xb
! average = 0.5 * ( u_a + u_b )

  ! Mid-point between xa and xb
  xmab = 0.5 * ( xa + xb )

  ! The following expression is exact at xmab=0 and xmab=1,
  ! i.e. gives the numerically correct values.
  ! It is not obvious that the expression is monotonic but according to
  ! https://math.stackexchange.com/questions/907329/accurate-floating-point-linear-interpolation
  ! it will be for the default rounding behavior. Otherwise is it
  ! then possible this expression can be outside the range of ul and ur?
! average = this%ul(k) * ( 1. - xmab ) + this%ur(k) * xmab
  ! Emperically it fails the uniform value test

  ! The following is more complicated but seems to ensure being within bounds.
  ! This expression for u_a can overshoot u_r but is good for xmab<<1
  u_a = this%ul(k) + ( this%ur(k)  - this%ul(k) ) * xmab
  ! This expression for u_b can overshoot u_l but is good for 1-xmab<<1
  u_b = this%ur(k) + ( this%ul(k)  - this%ur(k) ) * ( 1. - xmab )
  ! Replace xmab with -1 for xmab<0.5, 1 for xmab>=0.5
! xmab = sign(1., xmab-0.5)
  ! Select either u_a or u_b, depending whether mid-point of xa, xb is smaller/larger than 0.5
! average = xmab * u_b + ( 1. - xmab ) * u_a

  ! Since u_a and u_b are both bounded, this will perserve uniformity but will the
  ! sum be bounded? Emperically it seems to work...
  average = 0.5 * ( u_a + u_b )

end function average

!> Deallocate the PLM reconstruction
subroutine destroy(this)
  class(PLM_CW), intent(inout) :: this !< This reconstruction

  deallocate( this%u_mean, this%ul, this%ur )

end subroutine destroy

!> \namespace recon1d_plm_cw
!!

end module Recon1d_PLM_CW
