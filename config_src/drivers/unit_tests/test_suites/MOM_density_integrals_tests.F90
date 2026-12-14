! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the finite-volume pressure gradient integrals in MOM_density_integrals.
!!
!! The Boussinesq integrals (int_density_dz and its generic variants) return, for each layer with top
!! height z_t and bottom height z_b, the pressure anomaly change dpa = g Int_{z_b}^{z_t} (rho - rho_ref) dz,
!! the integral intz_dpa = g Int_{z_b}^{z_t} (z - z_b) (rho - rho_ref) dz, and the integrals in x and y of dpa
!! across the faces between neighboring columns.  The pressure in the equation of state is -rho_0 g (z - Z_0p).
!! The non-Boussinesq integrals (int_specific_vol_dp and its generic variants) return, for each layer between
!! pressures p_t and p_b, dza = Int_{p_t}^{p_b} (alpha - alpha_ref) dp, intp_dza = Int_{p_t}^{p_b} (p - p_t)
!! (alpha - alpha_ref) dp, and the integrals of dza in x and y.
!!
!! The tests use a linear equation of state, for which all of the integrals can be written down in closed form
!! (or evaluated to roundoff by Gauss-Legendre quadrature of an exact integrand), and the Wright equation of
!! state for consistency checks.  The columns are bilinear functions of the indices, so that the horizontal
!! integrals have exactly representable expected values.  Everything is in MKS units with no rescaling.
module MOM_density_integrals_tests

use MOM_density_integrals, only : int_density_dz, int_density_dz_generic_pcm, int_density_dz_generic_plm
use MOM_density_integrals, only : int_density_dz_generic_ppm, int_specific_vol_dp
use MOM_density_integrals, only : int_spec_vol_dp_generic_pcm, int_spec_vol_dp_generic_plm
use MOM_density_integrals, only : avg_specific_vol, find_depth_of_pressure_in_cell
use MOM_density_integrals, only : diagnose_mass_weight_Z, diagnose_mass_weight_p
use MOM_EOS, only : EOS_type, EOS_manual_init, EOS_LINEAR, EOS_WRIGHT, calculate_density
use MOM_hor_index, only : hor_index_type
use MOM_unit_scaling, only : unit_scale_type
use MOM_variables, only : thermo_var_ptrs
use MOM_verticalGrid, only : verticalGrid_type
use testdrive, only : error_type, new_unittest, unittest_type
use MOM_testdrive_utils, only : check, check_real
use, intrinsic :: ieee_arithmetic, only : ieee_is_nan

implicit none ; private

public :: collect_tests

integer, parameter :: nI = 6 !< The number of h-points in the i-direction of the data domain [nondim]
integer, parameter :: nJ = 5 !< The number of h-points in the j-direction of the data domain [nondim]
real, parameter :: G_e = 9.8 !< The gravitational acceleration [m s-2]
real, parameter :: rho_0 = 1030.0 !< The density used to calculate pressure from height [kg m-3]
real, parameter :: rho_ref = 1026.0 !< The reference density subtracted from the density [kg m-3]
real, parameter :: R0 = 1027.0 !< The density of the linear equation of state at T=0, S=0, p=0 [kg m-3]
real, parameter :: dRdT = -0.2 !< The temperature derivative of density in the linear equation of state
                               !! [kg m-3 degC-1]
real, parameter :: dRdS = 0.78 !< The salinity derivative of density in the linear equation of state
                               !! [kg m-3 ppt-1]
real, parameter :: c_p = 4.4e-7 !< The pressure derivative of density for a compressible linear equation
                                !! of state, roughly 1/(1500 m s-1)**2 [s2 m-2]
real, parameter :: alpha_ref = 1.0/1028.0 !< The reference specific volume [m3 kg-1]
real, parameter :: h_max = 320.0 !< An upper bound on the layer thickness in the test columns [m]
real, parameter :: dp_max = 3.0e6 !< An upper bound on the layer pressure thickness in the test columns [Pa]
!> The tolerance for dpa and the horizontal integrals [Pa].  This is 1e-12 of g rho_0 h_max (~450 ulp), which allows
!! for the roundoff in the evaluation of the equations of state (a few ulp of 1000 kg m-3, multiplied by g h) and in
!! the cancellation between rho and rho_ref.  The quantities being tested are 1e2 to 1e4 times larger than this.
real, parameter :: tol_dpa = 1.0e-12 * G_e * rho_0 * h_max
real, parameter :: tol_intz = tol_dpa * h_max !< The tolerance for intz_dpa, as for tol_dpa but with another
                                              !! factor of the layer thickness [Pa m]
!> The tolerance for dza and the horizontal integrals [m2 s-2].  This is 1e-11 of dp_max / rho_ref, which allows for
!! the roundoff in the specific volume (a few ulp of 1e-3 m3 kg-1, times dp) and in the logarithms of the closed forms.
real, parameter :: tol_dza = 1.0e-11 * dp_max / rho_ref
real, parameter :: tol_intp = tol_dza * dp_max !< The tolerance for intp_dza [Pa m2 s-2]
!> The tolerance for the face integrals of the analytic (linear EOS) specific volume integrals [m2 s-2].  These use
!! the specific volume at the mid-pressure of each layer, and a linear interpolation of the specific volume
!! anomaly (rather than of the density) across the face, which have relative errors of ~(c dp/rho)**2/12 ~ 6e-8 and
!! ~(drho/rho)**2/4 ~ 3e-8 of dp/rho ~ 3e3 m2 s-2, i.e. up to ~2e-4 m2 s-2.  The largest observed difference is
!! 1.6e-4 m2 s-2 (for the compressible case), so this has a margin of a factor of 3, and is still 1e-5 of the
!! integrals being tested.
real, parameter :: tol_dza_an = 5.0e-4

contains

!> Collect the tests of the density integrals.
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("dz: flat layers of uniform linear EOS", test_dz_flat), &
    new_unittest("dz: sloping layers, linear EOS, analytic path", test_dz_linear_analytic), &
    new_unittest("dz: sloping layers, linear EOS, quadrature path", test_dz_linear_quadrature), &
    new_unittest("dz: Wright EOS, analytic and quadrature agree", test_dz_wright_paths), &
    new_unittest("dz: rho_ref shifts the integrals exactly", test_dz_rho_ref_shift), &
    new_unittest("dz: use_inaccurate_form is mathematically equivalent", test_dz_inaccurate_form), &
    new_unittest("dz: Boole rule error falls rapidly with layer thickness", test_dz_boole_convergence), &
    new_unittest("dz: PLM reconstruction of a linear EOS", test_dz_plm_linear), &
    new_unittest("dz: PPM reconstruction of a linear EOS", test_dz_ppm_linear), &
    new_unittest("dz: PLM and PPM reduce to PCM for uniform layers", test_dz_recon_reduces_to_pcm), &
    new_unittest("dz: PLM use_inaccurate_form is mathematically equivalent", test_dz_plm_inaccurate), &
    new_unittest("dz: PLM and PPM strong mass weighting", test_dz_recon_massweight), &
    new_unittest("dz: PLM and PPM with the Stanley equation of state", test_dz_stanley), &
    new_unittest("spv: mass weighting vanishes for equal thicknesses", test_spv_massweight_equal), &
    new_unittest("spv: PLM strong mass weighting agrees with piecewise constant", test_spv_plm_massweight), &
    new_unittest("dz: mass weighting vanishes for equal thicknesses", test_dz_massweight_equal), &
    new_unittest("dz: strong mass weighting gives thickness weighted T", test_dz_massweight_strong), &
    new_unittest("dz: mass weighting of only vanished layers", test_dz_massweight_vanonly), &
    new_unittest("mass weights: Boussinesq hand values", test_massweight_z), &
    new_unittest("mass weights: pressure coordinate hand values", test_massweight_p), &
    new_unittest("spv: incompressible linear EOS", test_spv_incompressible), &
    new_unittest("spv: compressible linear EOS against the logarithm", test_spv_log), &
    new_unittest("spv: sloping layers, linear EOS", test_spv_linear_fields), &
    new_unittest("spv: PLM reconstruction of a linear EOS", test_spv_plm_linear), &
    new_unittest("spv: alpha_ref shifts the integrals exactly", test_spv_alpha_ref_shift), &
    new_unittest("avg_specific_vol: closed form and consistency with dza", test_avg_specific_vol), &
    new_unittest("find_depth_of_pressure_in_cell: uniform layer", test_find_depth_uniform), &
    new_unittest("find_depth_of_pressure_in_cell: nonlinear profile", test_find_depth_wright) ]
end subroutine collect_tests

! ------------------------------------------------------------------------------------------------------------------
! Tests of the Boussinesq integrals
! ------------------------------------------------------------------------------------------------------------------

!> For flat layers of uniform T and S in a linear EOS with no pressure dependence the integrals are
!! dpa = g (rho - rho_ref) h, intz_dpa = dpa h / 2, and (as the layers are the same) intx_dpa = inty_dpa = dpa.
subroutine test_dz_flat(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(EOS_type) :: EOS ! The equation of state structure
  type(hor_index_type) :: HI ! The horizontal index type
  real, dimension(nI,nJ) :: T, S, z_t, z_b ! The layer properties [degC], [ppt], [m], [m]
  real, dimension(nI,nJ) :: dpa, intz, e_dpa, e_intz ! The integrals and expected values [Pa], [Pa m]
  real, dimension(0:nI,nJ) :: intx, e_intx ! The x-integrals and the expected values [Pa]
  real, dimension(nI,0:nJ) :: inty, e_inty ! The y-integrals and the expected values [Pa]
  real, parameter :: h = 200.0 ! The layer thickness [m]
  real :: dp_exp ! The expected pressure anomaly change [Pa]
  integer :: q

  call small_HI(HI)
  T(:,:) = 10.0 ; S(:,:) = 35.0 ; z_t(:,:) = -100.0 ; z_b(:,:) = -100.0 - h
  dp_exp = G_e * ((R0 + dRdT*10.0 + dRdS*35.0) - rho_ref) * h
  e_dpa(:,:) = dp_exp ; e_intz(:,:) = 0.5 * dp_exp * h ; e_intx(:,:) = dp_exp ; e_inty(:,:) = dp_exp

  do q=1,2
    call init_linear(EOS, (q==2), 0.0)
    call run_density(EOS, HI, T, S, z_t, z_b, rho_ref, dpa, intz, intx, inty)
    call check_field(error, "flat dpa, quadrature="//tf(q==2), dpa, e_dpa, 1, 1, 1, nI, 1, nJ, tol_dpa)
    call check_field(error, "flat intz, quadrature="//tf(q==2), intz, e_intz, 1, 1, 1, nI, 1, nJ, tol_intz)
    call check_field(error, "flat intx, quadrature="//tf(q==2), intx, e_intx, 0, 1, 1, nI-1, 2, nJ-1, tol_dpa)
    call check_field(error, "flat inty, quadrature="//tf(q==2), inty, e_inty, 1, 0, 2, nI-1, 1, nJ-1, tol_dpa)
  enddo
end subroutine test_dz_flat

!> Sloping layers (with T, S, z_t and thickness linear in the indices) in a linear EOS, through the analytic
!! path of int_density_dz.  The exact integrals are given by lin_expected.  This includes a pressure dependent
!! density and a nonzero height of zero pressure, Z_0p.
subroutine test_dz_linear_analytic(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_linear_density(error, .false.)
end subroutine test_dz_linear_analytic

!> As test_dz_linear_analytic, but for the generic (quadrature) path.  Boole's rule is exact for the
!! polynomials of degree up to 5 that occur here.
subroutine test_dz_linear_quadrature(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_linear_density(error, .true.)
end subroutine test_dz_linear_quadrature

!> Check int_density_dz for a linear EOS against the closed forms for pressure independent and dependent density
!! and for two heights of zero pressure.
subroutine check_linear_density(error, quad)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  logical, intent(in) :: quad !< If true use the generic (quadrature) integration
  type(EOS_type) :: EOS ! The equation of state structure
  type(hor_index_type) :: HI ! The horizontal index type
  real, dimension(nI,nJ) :: T, S, z_t, z_b ! The layer properties [degC], [ppt], [m], [m]
  real, dimension(nI,nJ) :: dpa, intz, e_dpa, e_intz, z0p ! The integrals and expected values [Pa], [Pa m]
  real, dimension(0:nI,nJ) :: intx, e_intx ! The x-integrals and the expected values [Pa]
  real, dimension(nI,0:nJ) :: inty, e_inty ! The y-integrals and the expected values [Pa]
  real :: c, zz ! The pressure derivative of density [s2 m-2] and the height of zero pressure [m]
  character(len=80) :: lbl ! A label describing the case
  integer :: ic, iz

  call small_HI(HI)
  call fill_columns(T, S, z_t, z_b)
  do ic=0,1 ; do iz=0,1
    c = real(ic) * c_p ; zz = 3.0 * real(iz)
    z0p(:,:) = zz
    write(lbl, '(a,es9.2,a,f4.1,a,l1)') "c=", c, " Z_0p=", zz, " quadrature=", quad
    call init_linear(EOS, quad, c)
    call run_density(EOS, HI, T, S, z_t, z_b, rho_ref, dpa, intz, intx, inty, z0p=z0p)
    call lin_expected(T, T, T, S, S, S, z_t, z_b, c, rho_ref, zz, e_dpa, e_intz, e_intx, e_inty)
    call check_field(error, "dpa "//trim(lbl), dpa, e_dpa, 1, 1, 1, nI, 1, nJ, tol_dpa)
    call check_field(error, "intz "//trim(lbl), intz, e_intz, 1, 1, 1, nI, 1, nJ, tol_intz)
    call check_field(error, "intx "//trim(lbl), intx, e_intx, 0, 1, 1, nI-1, 2, nJ-1, tol_dpa)
    call check_field(error, "inty "//trim(lbl), inty, e_inty, 1, 0, 2, nI-1, 1, nJ-1, tol_dpa)
  enddo ; enddo
end subroutine check_linear_density

!> With the Wright EOS int_density_dz uses exact analytic integrals unless EOS_quadrature is set, in which case it
!! uses Boole's rule.  The layers here are ~200 m thick, so the density is smooth over a layer (the pressure scale
!! of the Wright EOS is ~1e9 Pa while the layer is ~2e6 Pa) and the two agree to roundoff, except for the horizontal
!! integrals when T and S vary across the face (see the comment in the test).
subroutine test_dz_wright_paths(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(EOS_type) :: EOSa, EOSq ! The equation of state structures for analytic and quadrature integrals
  type(hor_index_type) :: HI ! The horizontal index type
  real, dimension(nI,nJ) :: T, S, z_t, z_b ! The layer properties [degC], [ppt], [m], [m]
  real, dimension(nI,nJ) :: dpa_a, intz_a, dpa_q, intz_q ! The integrals [Pa], [Pa m]
  real, dimension(0:nI,nJ) :: intx_a, intx_q ! The x-integrals [Pa]
  real, dimension(nI,0:nJ) :: inty_a, inty_q ! The y-integrals [Pa]
  integer :: n

  call small_HI(HI)
  call fill_columns(T, S, z_t, z_b)
  call init_wright(EOSa, .false.) ; call init_wright(EOSq, .true.)
  do n=1,2
    ! The analytic integrals across a face interpolate the coefficients of the EOS, which are cubic functions of T,
    ! linearly across the face, while the generic ones interpolate T and S.  These are the same for T and S that are
    ! uniform in the horizontal, and otherwise differ by ~(dT/T)**2 relative differences (observed ~2e-3 for a
    ! horizontal difference of 1.5 degC), so the second set of columns uses a 0.5% tolerance.
    if (n == 1) then ; T(:,:) = 10.0 ; S(:,:) = 35.0 ; endif
    call run_density(EOSa, HI, T, S, z_t, z_b, rho_ref, dpa_a, intz_a, intx_a, inty_a)
    call run_density(EOSq, HI, T, S, z_t, z_b, rho_ref, dpa_q, intz_q, intx_q, inty_q)
    call check_field(error, "Wright dpa, case "//digit(n), dpa_q, dpa_a, 1, 1, 1, nI, 1, nJ, tol_dpa)
    call check_field(error, "Wright intz, case "//digit(n), intz_q, intz_a, 1, 1, 1, nI, 1, nJ, tol_intz)
    if (n == 1) then
      call check_field(error, "Wright intx, case 1", intx_q, intx_a, 0, 1, 1, nI-1, 2, nJ-1, tol_dpa)
      call check_field(error, "Wright inty, case 1", inty_q, inty_a, 1, 0, 2, nI-1, 1, nJ-1, tol_dpa)
    else
      call check_field(error, "Wright intx, case 2", intx_q, intx_a, 0, 1, 1, nI-1, 2, nJ-1, &
                       5.0e-3*maxval(abs(intx_a(1:nI-1,2:nJ-1))))
      call check_field(error, "Wright inty, case 2", inty_q, inty_a, 1, 0, 2, nI-1, 1, nJ-1, &
                       5.0e-3*maxval(abs(inty_a(2:nI-1,1:nJ-1))))
    endif
  enddo
end subroutine test_dz_wright_paths

!> Changing rho_ref changes the integrals by exactly the integral of the change: dpa by g h d_rho, intz_dpa by
!! g h**2 d_rho / 2, and intx_dpa by g d_rho (h_L + h_R)/2 (and similarly for inty_dpa).  This is tested for the
!! analytic linear and Wright integrals and for the Wright quadrature.
subroutine test_dz_rho_ref_shift(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(EOS_type) :: EOS ! The equation of state structure
  type(hor_index_type) :: HI ! The horizontal index type
  real, dimension(nI,nJ) :: T, S, z_t, z_b ! The layer properties [degC], [ppt], [m], [m]
  real, dimension(nI,nJ) :: dpa1, intz1, dpa2, intz2, h, e_dpa, e_intz ! The integrals [Pa], [Pa m]
  real, dimension(0:nI,nJ) :: intx1, intx2, e_intx ! The x-integrals [Pa]
  real, dimension(nI,0:nJ) :: inty1, inty2, e_inty ! The y-integrals [Pa]
  real, parameter :: rr1 = 1024.0, rr2 = 1029.0 ! Two reference densities [kg m-3]
  real, parameter :: drr = rr2 - rr1 ! The change in the reference density [kg m-3]
  character(len=40) :: lbl ! A label describing the case
  integer :: q, i, j

  call small_HI(HI)
  call fill_columns(T, S, z_t, z_b)
  h(:,:) = z_t(:,:) - z_b(:,:)
  do q=1,3
    select case (q)
      case (1) ; call init_linear(EOS, .false., c_p) ; lbl = "linear analytic"
      case (2) ; call init_wright(EOS, .false.) ; lbl = "Wright analytic"
      case (3) ; call init_wright(EOS, .true.) ; lbl = "Wright quadrature"
    end select
    call run_density(EOS, HI, T, S, z_t, z_b, rr1, dpa1, intz1, intx1, inty1)
    call run_density(EOS, HI, T, S, z_t, z_b, rr2, dpa2, intz2, intx2, inty2)
    ! The anomaly relative to the larger reference density is lower by g * drr * (the integral of 1)
    e_dpa(:,:) = -G_e * drr * h(:,:)
    e_intz(:,:) = -0.5 * G_e * drr * h(:,:)**2
    do j=2,nJ-1 ; do i=1,nI-1
      e_intx(i,j) = -G_e * drr * 0.5 * (h(i,j) + h(i+1,j))
    enddo ; enddo
    do j=1,nJ-1 ; do i=2,nI-1
      e_inty(i,j) = -G_e * drr * 0.5 * (h(i,j) + h(i,j+1))
    enddo ; enddo
    call check_field(error, trim(lbl)//" dpa", dpa2-dpa1, e_dpa, 1, 1, 1, nI, 1, nJ, tol_dpa)
    call check_field(error, trim(lbl)//" intz", intz2-intz1, e_intz, 1, 1, 1, nI, 1, nJ, tol_intz)
    call check_field(error, trim(lbl)//" intx", intx2-intx1, e_intx, 0, 1, 1, nI-1, 2, nJ-1, tol_dpa)
    call check_field(error, trim(lbl)//" inty", inty2-inty1, e_inty, 1, 0, 2, nI-1, 1, nJ-1, tol_dpa)
  enddo
end subroutine test_dz_rho_ref_shift

!> The use_inaccurate_form option subtracts rho_ref from the density after it is calculated instead of within the
!! equation of state.  This is mathematically the same, so the results agree to roundoff.
subroutine test_dz_inaccurate_form(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(EOS_type) :: EOS ! The equation of state structure
  type(hor_index_type) :: HI ! The horizontal index type
  type(unit_scale_type) :: US ! A unit scaling type, which is not used by the routine being tested
  real, dimension(nI,nJ) :: T, S, z_t, z_b ! The layer properties [degC], [ppt], [m], [m]
  real, dimension(nI,nJ) :: dpa1, intz1, dpa2, intz2 ! The integrals [Pa], [Pa m]
  real, dimension(0:nI,nJ) :: intx1, intx2 ! The x-integrals [Pa]
  real, dimension(nI,0:nJ) :: inty1, inty2 ! The y-integrals [Pa]

  call small_HI(HI)
  call fill_columns(T, S, z_t, z_b)
  call init_wright(EOS, .true.)
  dpa1(:,:) = 0.0 ; intz1(:,:) = 0.0 ; intx1(:,:) = 0.0 ; inty1(:,:) = 0.0
  dpa2(:,:) = 0.0 ; intz2(:,:) = 0.0 ; intx2(:,:) = 0.0 ; inty2(:,:) = 0.0
  call int_density_dz_generic_pcm(T, S, z_t, z_b, rho_ref, rho_0, G_e, HI, EOS, US, dpa1, intz1, intx1, inty1)
  call int_density_dz_generic_pcm(T, S, z_t, z_b, rho_ref, rho_0, G_e, HI, EOS, US, dpa2, intz2, intx2, inty2, &
                                  use_inaccurate_form=.true.)
  call check_field(error, "inaccurate form dpa", dpa2, dpa1, 1, 1, 1, nI, 1, nJ, tol_dpa)
  call check_field(error, "inaccurate form intz", intz2, intz1, 1, 1, 1, nI, 1, nJ, tol_intz)
  call check_field(error, "inaccurate form intx", intx2, intx1, 0, 1, 1, nI-1, 2, nJ-1, tol_dpa)
  call check_field(error, "inaccurate form inty", inty2, inty1, 1, 0, 2, nI-1, 1, nJ-1, tol_dpa)
end subroutine test_dz_inaccurate_form

!> The five-point Boole's rule used by the generic integrals has a local error proportional to h**7 times the sixth
!! derivative of the integrand.  It is compared with a 16-interval 5-point Gauss-Legendre rule (error ~ h**10 per
!! interval, which is at roundoff here) for the Wright EOS in very thick columns, so that the error is
!! well above roundoff, and the error is required to fall by at least 45 (2**5.5) when the thickness is halved.  The
!! observed ratios are 67 and 89 (the 40 km layer is outside the asymptotic range), approaching 2**7 = 128 for small h.
subroutine test_dz_boole_convergence(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(EOS_type) :: EOS ! The equation of state structure
  type(hor_index_type) :: HI ! The horizontal index type
  real, dimension(nI,nJ) :: T, S, z_t, z_b ! The layer properties [degC], [ppt], [m], [m]
  real, dimension(nI,nJ) :: dpa, intz ! The integrals [Pa], [Pa m]
  real, dimension(0:nI,nJ) :: intx ! The x-integrals [Pa]
  real, dimension(nI,0:nJ) :: inty ! The y-integrals [Pa]
  real :: errs(3) ! The error in dpa for each thickness [Pa]
  real :: ref ! The reference value of dpa [Pa]
  real, parameter :: h0(3) = (/ 40000.0, 20000.0, 10000.0 /) ! The layer thicknesses [m]
  integer :: n

  call small_HI(HI)
  call init_wright(EOS, .true.)
  do n=1,3
    T(:,:) = 10.0 ; S(:,:) = 35.0 ; z_t(:,:) = 0.0 ; z_b(:,:) = -h0(n)
    call run_density(EOS, HI, T, S, z_t, z_b, rho_ref, dpa, intz, intx, inty)
    ref = reference_dpa(EOS, 10.0, 35.0, 0.0, -h0(n))
    errs(n) = abs(dpa(3,3) - ref)
  enddo
  ! The error must be well above roundoff for the ratios to mean anything: 1e-9 relative is ~1e7 ulp.
  call check(error, errs(3) > 1.0e-9 * abs(ref), .true., &
                  more="Boole error at the thinnest layer is resolvable above roundoff")
  call check(error, errs(1) > 45.0*errs(2), .true., &
                  more="error(40 km) > 45 error(20 km)")
  call check(error, errs(2) > 45.0*errs(3), .true., &
                  more="error(20 km) > 45 error(10 km)")
end subroutine test_dz_boole_convergence

!> With a piecewise linear T and S in each layer (linear in z between T_t and T_b), a linear EOS has a density that
!! is linear in z, so the integrals are given by Simpson's rule applied to exact integrands (see lin_expected).
!! The layer mean T used for dpa is (T_t + T_b)/2.
subroutine test_dz_plm_linear(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(EOS_type) :: EOS ! The equation of state structure
  type(hor_index_type) :: HI ! The horizontal index type
  type(unit_scale_type) :: US ! A unit scaling type, which is not used by the routines being tested
  type(verticalGrid_type) :: GV ! A vertical grid type, of which only the number of layers is used
  type(thermo_var_ptrs) :: tv ! Thermodynamic variables, none of which are used by the PLM integrals
  real, dimension(nI,nJ,1) :: T_t, T_b, S_t, S_b ! The top and bottom values [degC], [ppt]
  real, dimension(nI,nJ,2) :: e ! The interface heights [m]
  real, dimension(nI,nJ) :: T, S, z_t, z_b, Tm, Sm, bathyT ! The layer properties and mean values [degC], [ppt], [m]
  real, dimension(nI,nJ) :: dpa, intz, e_dpa, e_intz ! The integrals and expected values [Pa], [Pa m]
  real, dimension(0:nI,nJ) :: intx, e_intx ! The x-integrals and the expected values [Pa]
  real, dimension(nI,0:nJ) :: inty, e_inty ! The y-integrals and the expected values [Pa]
  real :: c ! The pressure derivative of density [s2 m-2]
  character(len=40) :: lbl ! A label describing the case
  integer :: ic

  call small_HI(HI)
  GV%ke = 1
  call fill_columns(T, S, z_t, z_b)
  call fill_edges(T, S, T_t, T_b, S_t, S_b)
  e(:,:,1) = z_t(:,:) ; e(:,:,2) = z_b(:,:) ; bathyT(:,:) = 5000.0
  Tm(:,:) = 0.5 * (T_t(:,:,1) + T_b(:,:,1)) ; Sm(:,:) = 0.5 * (S_t(:,:,1) + S_b(:,:,1))
  do ic=0,1
    c = real(ic) * c_p
    write(lbl, '(a,es9.2)') "PLM c=", c
    call init_linear(EOS, .true., c)
    dpa(:,:) = 0.0 ; intz(:,:) = 0.0 ; intx(:,:) = 0.0 ; inty(:,:) = 0.0
    call int_density_dz_generic_plm(1, tv, T_t, T_b, S_t, S_b, e, rho_ref, rho_0, G_e, 1.0e-20, bathyT, HI, GV, EOS, &
                                    US, .false., dpa, intz, intx, inty)
    call lin_expected(T_t(:,:,1), T_b(:,:,1), Tm, S_t(:,:,1), S_b(:,:,1), Sm, z_t, z_b, c, rho_ref, 0.0, &
                      e_dpa, e_intz, e_intx, e_inty)
    call check_field(error, trim(lbl)//" dpa", dpa, e_dpa, 1, 1, 1, nI, 1, nJ, tol_dpa)
    call check_field(error, trim(lbl)//" intz", intz, e_intz, 1, 1, 1, nI, 1, nJ, tol_intz)
    call check_field(error, trim(lbl)//" intx", intx, e_intx, 0, 1, 1, nI-1, 2, nJ-1, tol_dpa)
    call check_field(error, trim(lbl)//" inty", inty, e_inty, 1, 0, 2, nI-1, 1, nJ-1, tol_dpa)
  enddo
end subroutine test_dz_plm_linear

!> The PPM reconstruction T(xi) = T_t + xi (T_b - T_t + 6 (Tbar - (T_t+T_b)/2) (1 - xi)), with xi = 0 at the top
!! and 1 at the bottom, has the layer mean Tbar.  For a linear EOS the layer integral dpa (and so intx_dpa and
!! inty_dpa) therefore depends only on the layer means tv%T and tv%S and not on the edge values, while
!! intz_dpa is given by Simpson's rule applied to the parabola (the integrand is cubic).
subroutine test_dz_ppm_linear(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(EOS_type) :: EOS ! The equation of state structure
  type(hor_index_type) :: HI ! The horizontal index type
  type(unit_scale_type) :: US ! A unit scaling type, which is not used by the routines being tested
  type(verticalGrid_type) :: GV ! A vertical grid type, of which only the number of layers is used
  type(thermo_var_ptrs) :: tv ! Thermodynamic variables, of which the layer mean T and S are used
  real, dimension(nI,nJ,1), target :: Tbar, Sbar ! The layer means [degC], [ppt]
  real, dimension(nI,nJ,1) :: T_t, T_b, S_t, S_b ! The top and bottom values [degC], [ppt]
  real, dimension(nI,nJ,1) :: T_t2, T_b2, S_t2, S_b2 ! Different top and bottom values with the same means
  real, dimension(nI,nJ,2) :: e ! The interface heights [m]
  real, dimension(nI,nJ) :: T, S, z_t, z_b, bathyT ! The layer properties [degC], [ppt], [m]
  real, dimension(nI,nJ) :: dpa, intz, dpa2, intz2, e_dpa, e_intz ! The integrals and expected values [Pa], [Pa m]
  real, dimension(0:nI,nJ) :: intx, intx2, e_intx ! The x-integrals and the expected values [Pa]
  real, dimension(nI,0:nJ) :: inty, inty2, e_inty ! The y-integrals and the expected values [Pa]
  real :: c ! The pressure derivative of density [s2 m-2]
  character(len=40) :: lbl ! A label describing the case
  integer :: ic

  call small_HI(HI)
  GV%ke = 1
  call fill_columns(T, S, z_t, z_b)
  call fill_edges(T, S, T_t, T_b, S_t, S_b)
  e(:,:,1) = z_t(:,:) ; e(:,:,2) = z_b(:,:) ; bathyT(:,:) = 5000.0
  ! Layer means that differ from the average of the edges, so that the parabolas are curved
  Tbar(:,:,1) = 0.5 * (T_t(:,:,1) + T_b(:,:,1)) + 0.35 ; Sbar(:,:,1) = 0.5 * (S_t(:,:,1) + S_b(:,:,1)) - 0.12
  tv%T => Tbar ; tv%S => Sbar
  ! A second set of edges with the same means
  T_t2 = T_t + 0.4 ; T_b2 = T_b - 0.4 ; S_t2 = S_t - 0.1 ; S_b2 = S_b + 0.1
  do ic=0,1
    c = real(ic) * c_p
    write(lbl, '(a,es9.2)') "PPM c=", c
    call init_linear(EOS, .true., c)
    dpa(:,:) = 0.0 ; intz(:,:) = 0.0 ; intx(:,:) = 0.0 ; inty(:,:) = 0.0
    call int_density_dz_generic_ppm(1, tv, T_t, T_b, S_t, S_b, e, rho_ref, rho_0, G_e, 1.0e-20, bathyT, HI, GV, &
                                    EOS, US, .false., dpa, intz, intx, inty)
    dpa2(:,:) = 0.0 ; intz2(:,:) = 0.0 ; intx2(:,:) = 0.0 ; inty2(:,:) = 0.0
    call int_density_dz_generic_ppm(1, tv, T_t2, T_b2, S_t2, S_b2, e, rho_ref, rho_0, G_e, 1.0e-20, bathyT, HI, GV, &
                                    EOS, US, .false., dpa2, intz2, intx2, inty2)
    call lin_expected(T_t(:,:,1), T_b(:,:,1), Tbar(:,:,1), S_t(:,:,1), S_b(:,:,1), Sbar(:,:,1), z_t, z_b, c, &
                      rho_ref, 0.0, e_dpa, e_intz, e_intx, e_inty)
    call check_field(error, trim(lbl)//" dpa", dpa, e_dpa, 1, 1, 1, nI, 1, nJ, tol_dpa)
    call check_field(error, trim(lbl)//" intz", intz, e_intz, 1, 1, 1, nI, 1, nJ, tol_intz)
    call check_field(error, trim(lbl)//" intx", intx, e_intx, 0, 1, 1, nI-1, 2, nJ-1, tol_dpa)
    call check_field(error, trim(lbl)//" inty", inty, e_inty, 1, 0, 2, nI-1, 1, nJ-1, tol_dpa)
    ! The layer integrals and the face integrals do not depend on the edge values, but intz does.
    call check_field(error, trim(lbl)//" dpa independent of edges", dpa2, dpa, 1, 1, 1, nI, 1, nJ, tol_dpa)
    call check_field(error, trim(lbl)//" intx independent of edges", intx2, intx, 0, 1, 1, nI-1, 2, nJ-1, tol_dpa)
    call check_field(error, trim(lbl)//" inty independent of edges", inty2, inty, 1, 0, 2, nI-1, 1, nJ-1, tol_dpa)
    call check(error, maxval(abs(intz2 - intz)) > 1.0e3 * tol_intz, .true., &
                    more=trim(lbl)//" intz does depend on the edges")
  enddo
end subroutine test_dz_ppm_linear

!> With T and S uniform over each layer (T_t = T_b = layer mean), the PLM and PPM reconstructions are the same as the
!! piecewise constant one, so all three generic integrals agree to roundoff.  The Wright EOS is used.
subroutine test_dz_recon_reduces_to_pcm(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(EOS_type) :: EOS ! The equation of state structure
  type(hor_index_type) :: HI ! The horizontal index type
  type(unit_scale_type) :: US ! A unit scaling type, which is not used by the routines being tested
  type(verticalGrid_type) :: GV ! A vertical grid type, of which only the number of layers is used
  type(thermo_var_ptrs) :: tv ! Thermodynamic variables, of which the layer mean T and S are used
  real, dimension(nI,nJ,1), target :: Tbar, Sbar ! The layer means [degC], [ppt]
  real, dimension(nI,nJ,2) :: e ! The interface heights [m]
  real, dimension(nI,nJ) :: T, S, z_t, z_b, bathyT ! The layer properties [degC], [ppt], [m]
  real, dimension(nI,nJ) :: dpa, intz, dpa_l, intz_l, dpa_p, intz_p ! The integrals [Pa], [Pa m]
  real, dimension(0:nI,nJ) :: intx, intx_l, intx_p ! The x-integrals [Pa]
  real, dimension(nI,0:nJ) :: inty, inty_l, inty_p ! The y-integrals [Pa]

  call small_HI(HI)
  GV%ke = 1
  call fill_columns(T, S, z_t, z_b)
  e(:,:,1) = z_t(:,:) ; e(:,:,2) = z_b(:,:) ; bathyT(:,:) = 5000.0
  Tbar(:,:,1) = T(:,:) ; Sbar(:,:,1) = S(:,:)
  tv%T => Tbar ; tv%S => Sbar
  call init_wright(EOS, .true.)
  call run_density(EOS, HI, T, S, z_t, z_b, rho_ref, dpa, intz, intx, inty)
  dpa_l(:,:) = 0.0 ; intz_l(:,:) = 0.0 ; intx_l(:,:) = 0.0 ; inty_l(:,:) = 0.0
  call int_density_dz_generic_plm(1, tv, Tbar, Tbar, Sbar, Sbar, e, rho_ref, rho_0, G_e, 1.0e-20, bathyT, HI, GV, &
                                  EOS, US, .false., dpa_l, intz_l, intx_l, inty_l)
  dpa_p(:,:) = 0.0 ; intz_p(:,:) = 0.0 ; intx_p(:,:) = 0.0 ; inty_p(:,:) = 0.0
  call int_density_dz_generic_ppm(1, tv, Tbar, Tbar, Sbar, Sbar, e, rho_ref, rho_0, G_e, 1.0e-20, bathyT, HI, GV, &
                                  EOS, US, .false., dpa_p, intz_p, intx_p, inty_p)
  call check_field(error, "PLM vs PCM dpa", dpa_l, dpa, 1, 1, 1, nI, 1, nJ, tol_dpa)
  call check_field(error, "PLM vs PCM intz", intz_l, intz, 1, 1, 1, nI, 1, nJ, tol_intz)
  call check_field(error, "PLM vs PCM intx", intx_l, intx, 0, 1, 1, nI-1, 2, nJ-1, tol_dpa)
  call check_field(error, "PLM vs PCM inty", inty_l, inty, 1, 0, 2, nI-1, 1, nJ-1, tol_dpa)
  call check_field(error, "PPM vs PCM dpa", dpa_p, dpa, 1, 1, 1, nI, 1, nJ, tol_dpa)
  call check_field(error, "PPM vs PCM intz", intz_p, intz, 1, 1, 1, nI, 1, nJ, tol_intz)
  call check_field(error, "PPM vs PCM intx", intx_p, intx, 0, 1, 1, nI-1, 2, nJ-1, tol_dpa)
  call check_field(error, "PPM vs PCM inty", inty_p, inty, 1, 0, 2, nI-1, 1, nJ-1, tol_dpa)
end subroutine test_dz_recon_reduces_to_pcm

!> The PLM integrals with use_inaccurate_form subtract the reference density after the density is calculated, which
!! is mathematically the same as passing it to the equation of state.
subroutine test_dz_plm_inaccurate(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(EOS_type) :: EOS ! The equation of state structure
  type(hor_index_type) :: HI ! The horizontal index type
  type(unit_scale_type) :: US ! A unit scaling type, which is not used by the routines being tested
  type(verticalGrid_type) :: GV ! A vertical grid type, of which only the number of layers is used
  type(thermo_var_ptrs) :: tv ! Thermodynamic variables, none of which are used by the PLM integrals
  real, dimension(nI,nJ,1) :: T_t, T_b, S_t, S_b ! The top and bottom values [degC], [ppt]
  real, dimension(nI,nJ,2) :: e ! The interface heights [m]
  real, dimension(nI,nJ) :: T, S, z_t, z_b, bathyT ! The layer properties [degC], [ppt], [m]
  real, dimension(nI,nJ) :: dpa, intz, dpa2, intz2 ! The integrals [Pa], [Pa m]
  real, dimension(0:nI,nJ) :: intx, intx2 ! The x-integrals [Pa]
  real, dimension(nI,0:nJ) :: inty, inty2 ! The y-integrals [Pa]

  call small_HI(HI)
  GV%ke = 1
  call fill_columns(T, S, z_t, z_b)
  call fill_edges(T, S, T_t, T_b, S_t, S_b)
  e(:,:,1) = z_t(:,:) ; e(:,:,2) = z_b(:,:) ; bathyT(:,:) = 5000.0
  call init_wright(EOS, .true.)
  dpa(:,:) = 0.0 ; intz(:,:) = 0.0 ; intx(:,:) = 0.0 ; inty(:,:) = 0.0
  call int_density_dz_generic_plm(1, tv, T_t, T_b, S_t, S_b, e, rho_ref, rho_0, G_e, 1.0e-20, bathyT, HI, GV, EOS, &
                                  US, .false., dpa, intz, intx, inty)
  dpa2(:,:) = 0.0 ; intz2(:,:) = 0.0 ; intx2(:,:) = 0.0 ; inty2(:,:) = 0.0
  call int_density_dz_generic_plm(1, tv, T_t, T_b, S_t, S_b, e, rho_ref, rho_0, G_e, 1.0e-20, bathyT, HI, GV, EOS, &
                                  US, .false., dpa2, intz2, intx2, inty2, use_inaccurate_form=.true.)
  call check_field(error, "PLM inaccurate form dpa", dpa2, dpa, 1, 1, 1, nI, 1, nJ, tol_dpa)
  call check_field(error, "PLM inaccurate form intz", intz2, intz, 1, 1, 1, nI, 1, nJ, tol_intz)
  call check_field(error, "PLM inaccurate form intx", intx2, intx, 0, 1, 1, nI-1, 2, nJ-1, tol_dpa)
  call check_field(error, "PLM inaccurate form inty", inty2, inty, 1, 0, 2, nI-1, 1, nJ-1, tol_dpa)
  call check(error, maxval(abs(dpa)) > 1.0e3 * tol_dpa, .true., more="PLM inaccurate form: the integrals are not zero")
end subroutine test_dz_plm_inaccurate

!> With a huge distance by which the cells violate hydrostatic consistency, the PLM and PPM integrals of layers that
!! are uniform tend to those of the thickness weighted interpolation, which is the limit that test_dz_massweight_strong
!! checks for the piecewise constant integrals.  Bit 2 of MassWghtInterp (the top of the column) only adds to the
!! distance.
subroutine test_dz_recon_massweight(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(EOS_type) :: EOS ! The equation of state structure
  type(hor_index_type) :: HI ! The horizontal index type
  type(unit_scale_type) :: US ! A unit scaling type, which is not used by the routines being tested
  type(verticalGrid_type) :: GV ! A vertical grid type, of which only the number of layers is used
  type(thermo_var_ptrs) :: tv ! Thermodynamic variables, of which the layer mean T and S are used
  real, dimension(nI,nJ,1), target :: Tbar, Sbar ! The layer means [degC], [ppt]
  real, dimension(nI,nJ,2) :: e ! The interface heights [m]
  real, dimension(nI,nJ) :: T, S, z_t, z_b, bathyT ! The layer properties [degC], [ppt], [m]
  real, dimension(nI,nJ) :: dpa, intz ! The integrals [Pa], [Pa m]
  real, dimension(0:nI,nJ) :: intx, e_intx ! The x-integrals and the expected values [Pa]
  real, dimension(nI,0:nJ) :: inty, e_inty ! The y-integrals and the expected values [Pa]
  integer :: iw, ip

  call small_HI(HI)
  GV%ke = 1
  call fill_columns(T, S, z_t, z_b)
  e(:,:,1) = z_t(:,:) ; e(:,:,2) = z_b(:,:) ; bathyT(:,:) = -1.0e15
  Tbar(:,:,1) = T(:,:) ; Sbar(:,:,1) = S(:,:)
  tv%T => Tbar ; tv%S => Sbar
  call init_linear(EOS, .true., 0.0)
  call mw_expected(T, S, z_t, z_b, rho_ref, e_intx, e_inty)
  do ip=1,2 ; do iw=1,3,2
    dpa(:,:) = 0.0 ; intz(:,:) = 0.0 ; intx(:,:) = 0.0 ; inty(:,:) = 0.0
    if (ip == 1) then
      call int_density_dz_generic_plm(1, tv, Tbar, Tbar, Sbar, Sbar, e, rho_ref, rho_0, G_e, 1.0e-9, bathyT, HI, GV, &
                                      EOS, US, .false., dpa, intz, intx, inty, MassWghtInterp=iw)
    else
      call int_density_dz_generic_ppm(1, tv, Tbar, Tbar, Sbar, Sbar, e, rho_ref, rho_0, G_e, 1.0e-9, bathyT, HI, GV, &
                                      EOS, US, .false., dpa, intz, intx, inty, MassWghtInterp=iw)
    endif
    call check_field(error, "reconstruction "//digit(ip)//" strong weighting intx, MassWghtInterp="//digit(iw), &
                     intx, e_intx, 0, 1, 1, nI-1, 2, nJ-1, tol_dpa)
    call check_field(error, "reconstruction "//digit(ip)//" strong weighting inty, MassWghtInterp="//digit(iw), &
                     inty, e_inty, 1, 0, 2, nI-1, 1, nJ-1, tol_dpa)
  enddo ; enddo
end subroutine test_dz_recon_massweight

!> With the Stanley equation of state, a layer of uniform T and S with uniform variances and a flat top and bottom has
!! integrals that follow from Boole's rule applied to the density with the variances at the five pressures, which
!! are found here with the equation of state.  The integrals are the same as without the variances for a linear
!! equation of state, which has no curvature, and differ for the Wright equation of state.
subroutine test_dz_stanley(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(EOS_type) :: EOS ! The equation of state structure
  type(hor_index_type) :: HI ! The horizontal index type
  type(unit_scale_type) :: US ! A unit scaling type, which is not used by the routines being tested
  type(verticalGrid_type) :: GV ! A vertical grid type, of which only the number of layers is used
  type(thermo_var_ptrs) :: tv ! Thermodynamic variables, of which the layer mean T and S and variances are used
  real, dimension(nI,nJ,1), target :: Tbar, Sbar, varT, covTS, varS ! The layer means and variances
  real, dimension(nI,nJ,2) :: e ! The interface heights [m]
  real, dimension(nI,nJ) :: bathyT ! The depth of the bathymetry [m]
  real, dimension(nI,nJ) :: dpa, intz, dpa0, intz0, e_dpa, e_intz ! The integrals and expected values [Pa], [Pa m]
  real, dimension(0:nI,nJ) :: intx, intx0, e_intx ! The x-integrals and the expected values [Pa]
  real, dimension(nI,0:nJ) :: inty, inty0, e_inty ! The y-integrals and the expected values [Pa]
  real, parameter :: dz = 200.0 ! The layer thickness [m]
  real, parameter :: z_top = -100.0 ! The height of the top of the layer [m]
  real, parameter :: c1_90 = 1.0 / 90.0 ! One over 90 [nondim]
  real :: u(5), p, rho_anom ! The density anomalies [kg m-3], the pressure [Pa] and the layer mean anomaly
  integer :: ie, ip, n

  call small_HI(HI)
  GV%ke = 1
  e(:,:,1) = z_top ; e(:,:,2) = z_top - dz ; bathyT(:,:) = 5000.0
  Tbar(:,:,1) = 10.0 ; Sbar(:,:,1) = 35.0
  varT(:,:,1) = 0.3 ; covTS(:,:,1) = -0.01 ; varS(:,:,1) = 0.02
  tv%T => Tbar ; tv%S => Sbar ; tv%varT => varT ; tv%covarTS => covTS ; tv%varS => varS
  do ie=1,2
    if (ie == 1) then ; call init_linear(EOS, .true., c_p) ; else ; call init_wright(EOS, .true.) ; endif
    do n=1,5
      p = -(G_e * rho_0) * (z_top - 0.25*real(n-1)*dz)
      call calculate_density(10.0, 35.0, p, 0.3, -0.01, 0.02, u(n), EOS, rho_ref=rho_ref)
    enddo
    rho_anom = c1_90 * (7.0*(u(1)+u(5)) + 32.0*(u(2)+u(4)) + 12.0*u(3))
    e_dpa(:,:) = G_e * dz * rho_anom
    e_intz(:,:) = 0.5 * G_e * dz**2 * (rho_anom - c1_90*(16.0*(u(4)-u(2)) + 7.0*(u(5)-u(1))))
    e_intx(:,:) = e_dpa(1,1) ; e_inty(:,:) = e_dpa(1,1)
    do ip=1,2
      dpa(:,:) = 0.0 ; intz(:,:) = 0.0 ; intx(:,:) = 0.0 ; inty(:,:) = 0.0
      dpa0(:,:) = 0.0 ; intz0(:,:) = 0.0 ; intx0(:,:) = 0.0 ; inty0(:,:) = 0.0
      if (ip == 1) then
        call int_density_dz_generic_plm(1, tv, Tbar, Tbar, Sbar, Sbar, e, rho_ref, rho_0, G_e, 1.0e-20, bathyT, HI, &
                                        GV, EOS, US, .true., dpa, intz, intx, inty)
        call int_density_dz_generic_plm(1, tv, Tbar, Tbar, Sbar, Sbar, e, rho_ref, rho_0, G_e, 1.0e-20, bathyT, HI, &
                                        GV, EOS, US, .false., dpa0, intz0, intx0, inty0)
      else
        call int_density_dz_generic_ppm(1, tv, Tbar, Tbar, Sbar, Sbar, e, rho_ref, rho_0, G_e, 1.0e-20, bathyT, HI, &
                                        GV, EOS, US, .true., dpa, intz, intx, inty)
        call int_density_dz_generic_ppm(1, tv, Tbar, Tbar, Sbar, Sbar, e, rho_ref, rho_0, G_e, 1.0e-20, bathyT, HI, &
                                        GV, EOS, US, .false., dpa0, intz0, intx0, inty0)
      endif
      call check_field(error, "Stanley dpa, EOS "//digit(ie)//", reconstruction "//digit(ip), dpa, e_dpa, 1, 1, 1, &
                       nI, 1, nJ, tol_dpa)
      call check_field(error, "Stanley intz, EOS "//digit(ie)//", reconstruction "//digit(ip), intz, e_intz, 1, 1, &
                       1, nI, 1, nJ, tol_intz)
      call check_field(error, "Stanley intx, EOS "//digit(ie)//", reconstruction "//digit(ip), intx, e_intx, 0, 1, &
                       1, nI-1, 2, nJ-1, tol_dpa)
      call check_field(error, "Stanley inty, EOS "//digit(ie)//", reconstruction "//digit(ip), inty, e_inty, 1, 0, &
                       2, nI-1, 1, nJ-1, tol_dpa)
      if (ie == 1) then
        call check_field(error, "Stanley linear EOS dpa is as without variances, reconstruction "//digit(ip), &
                         dpa, dpa0, 1, 1, 1, nI, 1, nJ, tol_dpa)
      else
        call check(error, abs(dpa(2,2) - dpa0(2,2)) > 1.0e3 * tol_dpa, .true., &
                   more="Stanley Wright EOS: the variances change dpa, reconstruction "//digit(ip))
      endif
    enddo
  enddo
end subroutine test_dz_stanley

!> For layers of equal pressure thickness the mass weights of the specific volume integrals vanish, so that the
!! integrals with mass weighting are those without, even where the cells are in violation of hydrostatic consistency
!! at the bottom or the top.
subroutine test_spv_massweight_equal(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(EOS_type) :: EOS ! The equation of state structure
  type(hor_index_type) :: HI ! The horizontal index type
  type(unit_scale_type) :: US ! A unit scaling type, which is not used by the routines being tested
  real, dimension(nI,nJ) :: T, S, z_t, z_b, p_t, p_b, bathyP, P_surf ! The layer properties and the pressure bounds
  real, dimension(nI,nJ) :: dza, intp, dza0, intp0 ! The integrals [m2 s-2], [Pa m2 s-2]
  real, dimension(0:nI,nJ) :: intx, intx0 ! The x-integrals [m2 s-2]
  real, dimension(nI,0:nJ) :: inty, inty0 ! The y-integrals [m2 s-2]
  integer :: iw

  call small_HI(HI)
  call fill_columns(T, S, z_t, z_b)
  call fill_pressures(p_t, p_b)
  p_b(:,:) = p_t(:,:) + 2.0e6 ! Equal pressure thicknesses
  bathyP(:,:) = 1.0e5 ; P_surf(:,:) = 5.0e7
  call init_linear(EOS, .true., 0.0)
  call run_spv(EOS, HI, T, S, p_t, p_b, alpha_ref, dza0, intp0, intx0, inty0)
  do iw=1,3
    dza(:,:) = 0.0 ; intp(:,:) = 0.0 ; intx(:,:) = 0.0 ; inty(:,:) = 0.0
    call int_specific_vol_dp(T, S, p_t, p_b, alpha_ref, HI, EOS, US, dza, intp, intx, inty, bathyP=bathyP, &
                             P_surf=P_surf, dP_tiny=1.0e-3, MassWghtInterp=iw)
    call check_field(error, "equal pressure thickness spv intx, MassWghtInterp="//digit(iw), intx, intx0, 0, 1, 1, &
                     nI-1, 2, nJ-1, tol_dza)
    call check_field(error, "equal pressure thickness spv inty, MassWghtInterp="//digit(iw), inty, inty0, 1, 0, 2, &
                     nI-1, 1, nJ-1, tol_dza)
    call check_field(error, "equal pressure thickness spv dza, MassWghtInterp="//digit(iw), dza, dza0, 1, 1, 1, nI, &
                     1, nJ, tol_dza)
  enddo
end subroutine test_spv_massweight_equal

!> For layers of uniform T and S the PLM specific volume integrals are those of the piecewise constant reconstruction,
!! also when the interpolation of T and S across the faces is mass weighted with huge distances by which the cells
!! violate hydrostatic consistency, at the bottom and the top.  The weighting has to change the face integrals of
!! layers of different thicknesses.
subroutine test_spv_plm_massweight(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(EOS_type) :: EOS ! The equation of state structure
  type(hor_index_type) :: HI ! The horizontal index type
  type(unit_scale_type) :: US ! A unit scaling type, which is not used by the routines being tested
  real, dimension(nI,nJ) :: T, S, z_t, z_b, p_t, p_b, bathyP, P_surf ! The layer properties and the pressure bounds
  real, dimension(nI,nJ) :: dza, intp, dza0, intp0 ! The integrals [m2 s-2], [Pa m2 s-2]
  real, dimension(0:nI,nJ) :: intx, intx0, intxn ! The x-integrals [m2 s-2]
  real, dimension(nI,0:nJ) :: inty, inty0, intyn ! The y-integrals [m2 s-2]
  integer :: iw

  call small_HI(HI)
  call fill_columns(T, S, z_t, z_b)
  call fill_pressures(p_t, p_b)
  bathyP(:,:) = -1.0e15 ; P_surf(:,:) = 1.0e15
  call init_wright(EOS, .true.)
  call run_spv(EOS, HI, T, S, p_t, p_b, alpha_ref, dza0, intp0, intxn, intyn)
  do iw=1,3,2
    dza0(:,:) = 0.0 ; intp0(:,:) = 0.0 ; intx0(:,:) = 0.0 ; inty0(:,:) = 0.0
    call int_specific_vol_dp(T, S, p_t, p_b, alpha_ref, HI, EOS, US, dza0, intp0, intx0, inty0, bathyP=bathyP, &
                             P_surf=P_surf, dP_tiny=1.0e-3, MassWghtInterp=iw)
    dza(:,:) = 0.0 ; intp(:,:) = 0.0 ; intx(:,:) = 0.0 ; inty(:,:) = 0.0
    call int_spec_vol_dp_generic_plm(T, T, S, S, p_t, p_b, alpha_ref, 1.0e-3, bathyP, HI, EOS, US, dza, &
                                     intp_dza=intp, intx_dza=intx, inty_dza=inty, P_surf=P_surf, MassWghtInterp=iw)
    call check_field(error, "PLM spv strong weighting intx, MassWghtInterp="//digit(iw), intx, intx0, 0, 1, 1, &
                     nI-1, 2, nJ-1, tol_dza)
    call check_field(error, "PLM spv strong weighting inty, MassWghtInterp="//digit(iw), inty, inty0, 1, 0, 2, &
                     nI-1, 1, nJ-1, tol_dza)
    call check_field(error, "PLM spv strong weighting dza, MassWghtInterp="//digit(iw), dza, dza0, 1, 1, 2, nI-1, &
                     2, nJ-1, tol_dza)
    call check(error, maxval(abs(intx0(1:nI-1,2:nJ-1) - intxn(1:nI-1,2:nJ-1))) > 1.0e3 * tol_dza, .true., &
               more="the weighting changes the PCM face integrals, MassWghtInterp="//digit(iw))
  enddo
end subroutine test_spv_plm_massweight

!> The mass weighting only acts where the thicknesses of neighboring layers differ (the weight is scaled by
!! ((hL-hR)/(hL+hR))**2).  For layers of equal thickness the mass weighted result is therefore identical to the
!! unweighted result for any of the MassWghtInterp bits, even with bathymetry and a sea surface that put the cells in
!! violation of hydrostatic consistency.
subroutine test_dz_massweight_equal(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(EOS_type) :: EOS ! The equation of state structure
  type(hor_index_type) :: HI ! The horizontal index type
  real, dimension(nI,nJ) :: T, S, z_t, z_b, bathyT, SSH ! The layer properties and the surfaces [degC], [ppt], [m]
  real, dimension(nI,nJ) :: dpa, intz, dpa0, intz0 ! The integrals [Pa], [Pa m]
  real, dimension(0:nI,nJ) :: intx, intx0 ! The x-integrals [Pa]
  real, dimension(nI,0:nJ) :: inty, inty0 ! The y-integrals [Pa]
  integer :: iw, q

  call small_HI(HI)
  call fill_columns(T, S, z_t, z_b)
  z_b(:,:) = z_t(:,:) - 250.0 ! Equal thicknesses
  bathyT(:,:) = -1.0e15 ; SSH(:,:) = -1.0e15
  do q=1,2
    call init_linear(EOS, (q==2), 0.0)
    call run_density(EOS, HI, T, S, z_t, z_b, rho_ref, dpa0, intz0, intx0, inty0)
    do iw=1,3
      call run_density(EOS, HI, T, S, z_t, z_b, rho_ref, dpa, intz, intx, inty, bathyT=bathyT, SSH=SSH, &
                       dz_neglect=1.0e-9, MassWghtInterp=iw)
      call check_field(error, "equal thickness intx, MassWghtInterp="//digit(iw)//", quadrature="//tf(q==2), &
                       intx, intx0, 0, 1, 1, nI-1, 2, nJ-1, tol_dpa)
      call check_field(error, "equal thickness inty, MassWghtInterp="//digit(iw)//", quadrature="//tf(q==2), &
                       inty, inty0, 1, 0, 2, nI-1, 1, nJ-1, tol_dpa)
      call check_field(error, "equal thickness dpa, MassWghtInterp="//digit(iw)//", quadrature="//tf(q==2), &
                       dpa, dpa0, 1, 1, 1, nI, 1, nJ, tol_dpa)
    enddo
  enddo
end subroutine test_dz_massweight_equal

!> With an enormous distance by which the cells violate hydrostatic consistency, the weights in the horizontal
!! interpolation of T and S tend to the thickness weights, so that T at the three interior subgrid columns of a face
!! is the layer-thickness weighted mean (hL TL + hR TR)/(hL + hR), whereas at the end columns it is the T of the
!! column.  For a pressure independent linear EOS the expected integrals then follow from Boole's rule applied to the
!! five column integrals.  Bits 1 (bathymetry), 2 (sea surface) and both give the same limit.  The relative
!! departure of the weights from the limit is ~hL hR/(hWght (hL+hR)) < 1e-10 for hWght ~ 1e8 m.
subroutine test_dz_massweight_strong(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(EOS_type) :: EOS ! The equation of state structure
  type(hor_index_type) :: HI ! The horizontal index type
  real, dimension(nI,nJ) :: T, S, z_t, z_b, bathyT, SSH ! The layer properties and the surfaces [degC], [ppt], [m]
  real, dimension(nI,nJ) :: dpa, intz, dpa0, intz0 ! The integrals [Pa], [Pa m]
  real, dimension(0:nI,nJ) :: intx, intx0, e_intx ! The x-integrals and the expected values [Pa]
  real, dimension(nI,0:nJ) :: inty, inty0, e_inty ! The y-integrals and the expected values [Pa]
  integer :: iw, q

  call small_HI(HI)
  call fill_columns(T, S, z_t, z_b)
  bathyT(:,:) = -1.0e15 ; SSH(:,:) = -1.0e15
  call mw_expected(T, S, z_t, z_b, rho_ref, e_intx, e_inty)
  do q=1,2
    call init_linear(EOS, (q==2), 0.0)
    call run_density(EOS, HI, T, S, z_t, z_b, rho_ref, dpa0, intz0, intx0, inty0)
    do iw=1,3
      call run_density(EOS, HI, T, S, z_t, z_b, rho_ref, dpa, intz, intx, inty, bathyT=bathyT, SSH=SSH, &
                       dz_neglect=1.0e-9, MassWghtInterp=iw)
      call check_field(error, "strong weighting intx, MassWghtInterp="//digit(iw)//", quadrature="//tf(q==2), &
                       intx, e_intx, 0, 1, 1, nI-1, 2, nJ-1, tol_dpa)
      call check_field(error, "strong weighting inty, MassWghtInterp="//digit(iw)//", quadrature="//tf(q==2), &
                       inty, e_inty, 1, 0, 2, nI-1, 1, nJ-1, tol_dpa)
      ! The layer integrals do not involve horizontal interpolation, so they are not changed
      call check_field(error, "strong weighting dpa unchanged, quadrature="//tf(q==2), dpa, dpa0, 1, 1, 1, nI, &
                       1, nJ, tol_dpa)
      ! This must be a real effect: the unweighted face integral is different by much more than the tolerance.
      call check(error, maxval(abs(intx0(0:nI-1,2:nJ-1) - e_intx(0:nI-1,2:nJ-1))) > 1.0, .true., &
                      more="the thickness weighting of T changes intx_dpa by more than 1 Pa")
    enddo
  enddo
end subroutine test_dz_massweight_strong

!> MassWghtInterpVanOnly restricts mass weighting to faces where at least one side is thinner than h_nv.  With the
!! default h_nv = 0 every layer here is nonvanished, so the weighting is turned off and the result is the unweighted
!! one; with h_nv larger than every layer thickness all layers are vanished and the weighting is as strong as without
!! the flag.
subroutine test_dz_massweight_vanonly(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(EOS_type) :: EOS ! The equation of state structure
  type(hor_index_type) :: HI ! The horizontal index type
  real, dimension(nI,nJ) :: T, S, z_t, z_b, bathyT ! The layer properties and the surfaces [degC], [ppt], [m]
  real, dimension(nI,nJ) :: dpa, intz, dpa0, intz0 ! The integrals [Pa], [Pa m]
  real, dimension(0:nI,nJ) :: intx, intx0, e_intx ! The x-integrals and the expected values [Pa]
  real, dimension(nI,0:nJ) :: inty, inty0, e_inty ! The y-integrals and the expected values [Pa]

  call small_HI(HI)
  call fill_columns(T, S, z_t, z_b)
  bathyT(:,:) = -1.0e15
  call mw_expected(T, S, z_t, z_b, rho_ref, e_intx, e_inty)
  call init_linear(EOS, .true., 0.0)
  call run_density(EOS, HI, T, S, z_t, z_b, rho_ref, dpa0, intz0, intx0, inty0)
  call run_density(EOS, HI, T, S, z_t, z_b, rho_ref, dpa, intz, intx, inty, bathyT=bathyT, &
                   dz_neglect=1.0e-9, MassWghtInterp=1, MassWghtInterpVanOnly=.true.)
  call check_field(error, "VanOnly with h_nv=0 intx", intx, intx0, 0, 1, 1, nI-1, 2, nJ-1, tol_dpa)
  call check_field(error, "VanOnly with h_nv=0 inty", inty, inty0, 1, 0, 2, nI-1, 1, nJ-1, tol_dpa)
  call run_density(EOS, HI, T, S, z_t, z_b, rho_ref, dpa, intz, intx, inty, bathyT=bathyT, &
                   dz_neglect=1.0e-9, MassWghtInterp=1, MassWghtInterpVanOnly=.true., h_nv=1.0e4)
  call check_field(error, "VanOnly with large h_nv intx", intx, e_intx, 0, 1, 1, nI-1, 2, nJ-1, tol_dpa)
  call check_field(error, "VanOnly with large h_nv inty", inty, e_inty, 1, 0, 2, nI-1, 1, nJ-1, tol_dpa)
end subroutine test_dz_massweight_vanonly

!> The fractional mass weights, hWght' (hL+hR) / (hWght' (hL+hR) + hL hR) with hWght' = hWght ((hL-hR)/(hL+hR))**2,
!! for a checkerboard of two kinds of column.  With A = [z_t = 0, z_b = -100 (thickness 100), bathyT = 5, SSH = -200]
!! and B = [z_t = -10, z_b = -310 (thickness 300), bathyT = 400, SSH = -200] the distances by which cells are in
!! violation of hydrostatic consistency at every face are 5 m for the bathymetry criterion
!! (-bathyT_A - z_tB = -5 + 10) and 100 m for the sea surface criterion (z_bA - SSH_B = -100 + 200).  As
!! ((hL-hR)/(hL+hR))**2 = (200/400)**2 = 1/4, hWght' = 5/4 and 25 m, and the weights are 5/4*400/(5/4*400 + 30000) =
!! 500/30500 for the bathymetry and 25*400/(25*400 + 30000) = 1/4 for the sea surface.
subroutine test_massweight_z(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(hor_index_type) :: HI ! The horizontal index type
  real, dimension(nI,nJ) :: z_t, z_b, bathyT, SSH ! The layer properties and the surfaces [m]
  real, dimension(0:nI,nJ) :: wt_u ! The weights at u-points [nondim]
  real, dimension(nI,0:nJ) :: wt_v ! The weights at v-points [nondim]
  real, dimension(0:nI,nJ) :: e_u ! The expected weights at u-points [nondim]
  real, dimension(nI,0:nJ) :: e_v ! The expected weights at v-points [nondim]
  real, parameter :: w_bathy = 500.0/30500.0 ! The weight when only the bathymetry criterion is active [nondim]
  real, parameter :: w_ssh = 0.25 ! The weight when the sea surface criterion is active [nondim]
  integer :: i, j, iw
  real :: expd(0:3) ! The expected weight for each value of MassWghtInterp [nondim]

  call small_HI(HI)
  do j=1,nJ ; do i=1,nI
    if (mod(i+j,2) == 0) then
      z_t(i,j) = 0.0 ; z_b(i,j) = -100.0 ; bathyT(i,j) = 5.0
    else
      z_t(i,j) = -10.0 ; z_b(i,j) = -310.0 ; bathyT(i,j) = 400.0
    endif
    SSH(i,j) = -200.0
  enddo ; enddo
  expd = (/ 0.0, w_bathy, w_ssh, w_ssh /)
  do iw=0,3
    wt_u(:,:) = -1.0 ; wt_v(:,:) = -1.0
    call diagnose_mass_weight_Z(z_t, z_b, bathyT, SSH, 0.0, iw, HI, wt_u, wt_v)
    e_u(:,:) = expd(iw) ; e_v(:,:) = expd(iw)
    call check_field(error, "u mass weight, MassWghtInterp="//digit(iw), wt_u, e_u, 0, 1, 1, nI-1, 2, nJ-1, 1.0e-15)
    call check_field(error, "v mass weight, MassWghtInterp="//digit(iw), wt_v, e_v, 1, 0, 2, nI-1, 1, nJ-1, 1.0e-15)
  enddo

  ! With MassWghtInterpVanOnly and the default h_nv = 0 both layers are nonvanished, so the weight is zero ...
  wt_u(:,:) = -1.0 ; wt_v(:,:) = -1.0
  call diagnose_mass_weight_Z(z_t, z_b, bathyT, SSH, 0.0, 3, HI, wt_u, wt_v, MassWghtInterpVanOnly=.true.)
  e_u(:,:) = 0.0 ; e_v(:,:) = 0.0
  call check_field(error, "u mass weight, VanOnly", wt_u, e_u, 0, 1, 1, nI-1, 2, nJ-1, 1.0e-15)
  call check_field(error, "v mass weight, VanOnly", wt_v, e_v, 1, 0, 2, nI-1, 1, nJ-1, 1.0e-15)
  ! ... but if the nonvanished thickness is greater than both of the thicknesses it is as without the flag.
  wt_u(:,:) = -1.0 ; wt_v(:,:) = -1.0
  call diagnose_mass_weight_Z(z_t, z_b, bathyT, SSH, 0.0, 3, HI, wt_u, wt_v, MassWghtInterpVanOnly=.true., h_nv=1000.0)
  e_u(:,:) = w_ssh ; e_v(:,:) = w_ssh
  call check_field(error, "u mass weight, VanOnly, h_nv=1000", wt_u, e_u, 0, 1, 1, nI-1, 2, nJ-1, 1.0e-15)
  call check_field(error, "v mass weight, VanOnly, h_nv=1000", wt_v, e_v, 1, 0, 2, nI-1, 1, nJ-1, 1.0e-15)

  ! Layers of the same thickness are not weighted.
  z_b(:,:) = z_t(:,:) - 100.0
  call diagnose_mass_weight_Z(z_t, z_b, bathyT, SSH, 0.0, 3, HI, wt_u, wt_v)
  call check_field(error, "u mass weight, equal thickness", wt_u, e_u*0.0, 0, 1, 1, nI-1, 2, nJ-1, 1.0e-15)
  call check_field(error, "v mass weight, equal thickness", wt_v, e_v*0.0, 1, 0, 2, nI-1, 1, nJ-1, 1.0e-15)
end subroutine test_massweight_z

!> The same weights as test_massweight_z in pressure coordinates, with z_t -> p_t, z_b -> p_b and the signs of
!! the bathymetry and sea surface criteria reversed (a larger pressure is lower down).  The columns are
!! A = [p_t = 0, p_b = 100, bathyP = 5, P_surf = 200] and B = [p_t = 10, p_b = 310, bathyP = 400, P_surf = 200], for
!! which the bathymetry criterion is p_tB - bathyP_A = 5 and the sea surface criterion is P_surf_B - p_bA = 100, as
!! in the Boussinesq case.
subroutine test_massweight_p(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(hor_index_type) :: HI ! The horizontal index type
  real, dimension(nI,nJ) :: p_t, p_b, bathyP, P_surf ! The layer properties and the surfaces [Pa]
  real, dimension(0:nI,nJ) :: wt_u, e_u ! The weights at u-points and their expected values [nondim]
  real, dimension(nI,0:nJ) :: wt_v, e_v ! The weights at v-points and their expected values [nondim]
  real, parameter :: w_bathy = 500.0/30500.0 ! The weight when only the bathymetry criterion is active [nondim]
  real, parameter :: w_ssh = 0.25 ! The weight when the sea surface criterion is active [nondim]
  integer :: i, j, iw
  real :: expd(0:3) ! The expected weight for each value of MassWghtInterp [nondim]

  call small_HI(HI)
  do j=1,nJ ; do i=1,nI
    if (mod(i+j,2) == 0) then
      p_t(i,j) = 0.0 ; p_b(i,j) = 100.0 ; bathyP(i,j) = 5.0
    else
      p_t(i,j) = 10.0 ; p_b(i,j) = 310.0 ; bathyP(i,j) = 400.0
    endif
    P_surf(i,j) = 200.0
  enddo ; enddo
  expd = (/ 0.0, w_bathy, w_ssh, w_ssh /)
  do iw=0,3
    wt_u(:,:) = -1.0 ; wt_v(:,:) = -1.0
    call diagnose_mass_weight_p(p_t, p_b, bathyP, P_surf, 0.0, iw, HI, wt_u, wt_v)
    e_u(:,:) = expd(iw) ; e_v(:,:) = expd(iw)
    call check_field(error, "u mass weight (p), MassWghtInterp="//digit(iw), wt_u, e_u, 0, 1, 1, nI-1, 2, nJ-1, 1.0e-15)
    call check_field(error, "v mass weight (p), MassWghtInterp="//digit(iw), wt_v, e_v, 1, 0, 2, nI-1, 1, nJ-1, 1.0e-15)
  enddo
  wt_u(:,:) = -1.0 ; wt_v(:,:) = -1.0
  call diagnose_mass_weight_p(p_t, p_b, bathyP, P_surf, 0.0, 3, HI, wt_u, wt_v, MassWghtInterpVanOnly=.true.)
  e_u(:,:) = 0.0 ; e_v(:,:) = 0.0
  call check_field(error, "u mass weight (p), VanOnly", wt_u, e_u, 0, 1, 1, nI-1, 2, nJ-1, 1.0e-15)
  call check_field(error, "v mass weight (p), VanOnly", wt_v, e_v, 1, 0, 2, nI-1, 1, nJ-1, 1.0e-15)
  wt_u(:,:) = -1.0 ; wt_v(:,:) = -1.0
  call diagnose_mass_weight_p(p_t, p_b, bathyP, P_surf, 0.0, 3, HI, wt_u, wt_v, MassWghtInterpVanOnly=.true., &
                              p_nv=1000.0)
  e_u(:,:) = w_ssh ; e_v(:,:) = w_ssh
  call check_field(error, "u mass weight (p), VanOnly, p_nv=1000", wt_u, e_u, 0, 1, 1, nI-1, 2, nJ-1, 1.0e-15)
  call check_field(error, "v mass weight (p), VanOnly, p_nv=1000", wt_v, e_v, 1, 0, 2, nI-1, 1, nJ-1, 1.0e-15)
end subroutine test_massweight_p

! ------------------------------------------------------------------------------------------------------------------
! Tests of the non-Boussinesq integrals
! ------------------------------------------------------------------------------------------------------------------

!> With a linear EOS that does not depend on pressure the specific volume is uniform in a layer, so
!! dza = (alpha - alpha_ref) dp, intp_dza = dza dp / 2, and the horizontal integrals are the exact integrals of dza
!! across the face, which is a quadratic in the distance across the face when the layers vary linearly.
subroutine test_spv_incompressible(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_linear_spv(error, 0.0, .false.)
  call check_linear_spv(error, 0.0, .true.)
end subroutine test_spv_incompressible

!> Sloping layers in a compressible linear EOS.  The generic (quadrature) path is compared with the exact integrals for
!! all four outputs.  The analytic path of int_specific_vol_dp is exact for dza and intp_dza, but its face integrals
!! have the second-order errors described for tol_dza_an, so they are compared with a looser tolerance.
subroutine test_spv_linear_fields(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_linear_spv(error, c_p, .false.)
  call check_linear_spv(error, c_p, .true.)
end subroutine test_spv_linear_fields

!> Check int_specific_vol_dp for a linear EOS with the pressure derivative c against the exact integrals.
subroutine check_linear_spv(error, c, quad)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  real, intent(in) :: c !< The pressure derivative of density [s2 m-2]
  logical, intent(in) :: quad !< If true use the generic (quadrature) integration
  type(EOS_type) :: EOS ! The equation of state structure
  type(hor_index_type) :: HI ! The horizontal index type
  real, dimension(nI,nJ) :: T, S, z_t, z_b, p_t, p_b, rt, rb ! The layer properties [degC], [ppt], [m], [m], [Pa], [Pa]
  real, dimension(nI,nJ) :: dza, intp, e_dza, e_intp ! The integrals and expected values [m2 s-2], [Pa m2 s-2]
  real, dimension(0:nI,nJ) :: intx, e_intx ! The x-integrals and the expected values [m2 s-2]
  real, dimension(nI,0:nJ) :: inty, e_inty ! The y-integrals and the expected values [m2 s-2]
  real :: tol_x ! The tolerance for the face integrals [m2 s-2]
  character(len=60) :: lbl ! A label describing the case

  call small_HI(HI)
  call fill_columns(T, S, z_t, z_b)
  call fill_pressures(p_t, p_b)
  rt(:,:) = (R0 + dRdT*T(:,:) + dRdS*S(:,:)) + c*p_t(:,:)
  rb(:,:) = (R0 + dRdT*T(:,:) + dRdS*S(:,:)) + c*p_b(:,:)
  write(lbl, '(a,es9.2,a,l1)') "c=", c, " quadrature=", quad
  call init_linear(EOS, quad, c)
  call run_spv(EOS, HI, T, S, p_t, p_b, alpha_ref, dza, intp, intx, inty)
  call spv_expected(rt, rb, p_t, p_b, alpha_ref, e_dza, e_intp, e_intx, e_inty)
  call check_field(error, "dza "//trim(lbl), dza, e_dza, 1, 1, 2, nI-1, 2, nJ-1, tol_dza)
  call check_field(error, "intp_dza "//trim(lbl), intp, e_intp, 1, 1, 2, nI-1, 2, nJ-1, tol_intp)
  if (quad) then ; tol_x = tol_dza ; else ; tol_x = tol_dza_an ; endif
  call check_field(error, "intx_dza "//trim(lbl), intx, e_intx, 0, 1, 1, nI-1, 2, nJ-1, tol_x)
  call check_field(error, "inty_dza "//trim(lbl), inty, e_inty, 1, 0, 2, nI-1, 1, nJ-1, tol_x)
end subroutine check_linear_spv

!> For a linear EOS with rho = rho_t + (c) (p - p_t) in a layer, the integral of the specific volume is a logarithm,
!! dza = ln(rho_b/rho_t)/c - alpha_ref dp, which is checked for a single layer through both paths of
!! int_specific_vol_dp.
subroutine test_spv_log(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(EOS_type) :: EOS ! The equation of state structure
  type(hor_index_type) :: HI ! The horizontal index type
  real, dimension(nI,nJ) :: T, S, p_t, p_b, dza, intp ! The layer properties and integrals [degC], [ppt], [Pa], ...
  real :: r_t, r_b, e_dza ! The densities at the top and bottom [kg m-3] and the expected dza [m2 s-2]
  integer :: q

  call small_HI(HI)
  T(:,:) = 12.0 ; S(:,:) = 34.5 ; p_t(:,:) = 4.0e6 ; p_b(:,:) = 4.0e6 + 3.0e6
  r_t = (R0 + dRdT*12.0 + dRdS*34.5) + c_p*4.0e6
  r_b = (R0 + dRdT*12.0 + dRdS*34.5) + c_p*7.0e6
  e_dza = log(r_b/r_t)/c_p - alpha_ref*3.0e6
  do q=1,2
    call init_linear(EOS, (q==2), c_p)
    call run_spv(EOS, HI, T, S, p_t, p_b, alpha_ref, dza, intp)
    call check_real(error, dza(3,3), e_dza, thr=tol_dza, more="dza from the logarithm, quadrature="//tf(q==2))
  enddo
end subroutine test_spv_log

!> A piecewise linear T and S in a layer give a density that is linear in p in a linear EOS, rho = rho_t + k (p - p_t),
!! with rho_t and rho_b from the top and bottom values, so the exact integrals are those of lin_spv.
subroutine test_spv_plm_linear(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(EOS_type) :: EOS ! The equation of state structure
  type(hor_index_type) :: HI ! The horizontal index type
  type(unit_scale_type) :: US ! A unit scaling type, which is not used by the routine being tested
  real, dimension(nI,nJ,1) :: T3t, T3b, S3t, S3b ! The top and bottom values [degC], [ppt]
  real, dimension(nI,nJ) :: T, S, z_t, z_b, T_t, T_b, S_t, S_b ! The layer properties [degC], [ppt], [m]
  real, dimension(nI,nJ) :: p_t, p_b, rt, rb, bathyP ! The pressures and densities [Pa], [kg m-3]
  real, dimension(nI,nJ) :: dza, intp, e_dza, e_intp ! The integrals and expected values [m2 s-2], [Pa m2 s-2]
  real, dimension(0:nI,nJ) :: intx, e_intx ! The x-integrals and the expected values [m2 s-2]
  real, dimension(nI,0:nJ) :: inty, e_inty ! The y-integrals and the expected values [m2 s-2]
  real :: c ! The pressure derivative of density [s2 m-2]
  character(len=40) :: lbl ! A label describing the case
  integer :: ic

  call small_HI(HI)
  call fill_columns(T, S, z_t, z_b)
  call fill_pressures(p_t, p_b)
  call fill_edges(T, S, T3t, T3b, S3t, S3b)
  T_t(:,:) = T3t(:,:,1) ; T_b(:,:) = T3b(:,:,1) ; S_t(:,:) = S3t(:,:,1) ; S_b(:,:) = S3b(:,:,1)
  bathyP(:,:) = 1.0e9
  do ic=0,1
    c = real(ic) * c_p
    write(lbl, '(a,es9.2)') "PLM spv c=", c
    rt(:,:) = (R0 + dRdT*T_t(:,:) + dRdS*S_t(:,:)) + c*p_t(:,:)
    rb(:,:) = (R0 + dRdT*T_b(:,:) + dRdS*S_b(:,:)) + c*p_b(:,:)
    call init_linear(EOS, .true., c)
    dza(:,:) = 0.0 ; intp(:,:) = 0.0 ; intx(:,:) = 0.0 ; inty(:,:) = 0.0
    call int_spec_vol_dp_generic_plm(T_t, T_b, S_t, S_b, p_t, p_b, alpha_ref, 1.0e-3, bathyP, HI, EOS, US, dza, &
                                     intp_dza=intp, intx_dza=intx, inty_dza=inty)
    call spv_expected(rt, rb, p_t, p_b, alpha_ref, e_dza, e_intp, e_intx, e_inty)
    call check_field(error, trim(lbl)//" dza", dza, e_dza, 1, 1, 2, nI-1, 2, nJ-1, tol_dza)
    call check_field(error, trim(lbl)//" intp", intp, e_intp, 1, 1, 2, nI-1, 2, nJ-1, tol_intp)
    call check_field(error, trim(lbl)//" intx", intx, e_intx, 0, 1, 1, nI-1, 2, nJ-1, tol_dza)
    call check_field(error, trim(lbl)//" inty", inty, e_inty, 1, 0, 2, nI-1, 1, nJ-1, tol_dza)
  enddo
end subroutine test_spv_plm_linear

!> Changing alpha_ref by d_alpha changes dza by -d_alpha dp, intp_dza by -d_alpha dp**2/2 and the face integrals
!! by -d_alpha (dp_L + dp_R)/2, for the analytic and generic paths.
subroutine test_spv_alpha_ref_shift(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(EOS_type) :: EOS ! The equation of state structure
  type(hor_index_type) :: HI ! The horizontal index type
  real, dimension(nI,nJ) :: T, S, z_t, z_b, p_t, p_b, dp ! The layer properties [degC], [ppt], [m], [m], [Pa], [Pa]
  real, dimension(nI,nJ) :: dza1, intp1, dza2, intp2, e_dza, e_intp ! The integrals [m2 s-2], [Pa m2 s-2]
  real, dimension(0:nI,nJ) :: intx1, intx2, e_intx ! The x-integrals and the expected values [m2 s-2]
  real, dimension(nI,0:nJ) :: inty1, inty2, e_inty ! The y-integrals and the expected values [m2 s-2]
  real, parameter :: a1 = 0.97e-3, a2 = 0.98e-3 ! Two reference specific volumes [m3 kg-1]
  integer :: q, i, j

  call small_HI(HI)
  call fill_columns(T, S, z_t, z_b)
  call fill_pressures(p_t, p_b)
  dp(:,:) = p_b(:,:) - p_t(:,:)
  e_dza(:,:) = -(a2 - a1) * dp(:,:)
  e_intp(:,:) = -0.5 * (a2 - a1) * dp(:,:)**2
  do j=2,nJ-1 ; do i=1,nI-1
    e_intx(i,j) = -(a2 - a1) * 0.5 * (dp(i,j) + dp(i+1,j))
  enddo ; enddo
  do j=1,nJ-1 ; do i=2,nI-1
    e_inty(i,j) = -(a2 - a1) * 0.5 * (dp(i,j) + dp(i,j+1))
  enddo ; enddo
  do q=1,2
    call init_linear(EOS, (q==2), c_p)
    call run_spv(EOS, HI, T, S, p_t, p_b, a1, dza1, intp1, intx1, inty1)
    call run_spv(EOS, HI, T, S, p_t, p_b, a2, dza2, intp2, intx2, inty2)
    call check_field(error, "alpha_ref shift of dza, quadrature="//tf(q==2), dza2-dza1, e_dza, 1, 1, 2, nI-1, 2, nJ-1, &
                     tol_dza)
    call check_field(error, "alpha_ref shift of intp, quadrature="//tf(q==2), intp2-intp1, e_intp, 1, 1, 2, nI-1, &
                     2, nJ-1, tol_intp)
    call check_field(error, "alpha_ref shift of intx, quadrature="//tf(q==2), intx2-intx1, e_intx, 0, 1, 1, nI-1, &
                     2, nJ-1, tol_dza)
    call check_field(error, "alpha_ref shift of inty, quadrature="//tf(q==2), inty2-inty1, e_inty, 1, 0, 2, nI-1, &
                     1, nJ-1, tol_dza)
  enddo
end subroutine test_spv_alpha_ref_shift

!> The layer average specific volume of a linear EOS with rho = rho_t + c (p - p_t) is ln(rho_b/rho_t)/(c dp), and
!! 1/rho for c = 0.  It also equals alpha_ref + dza/dp, which ties avg_specific_vol to int_specific_vol_dp.  The
!! analytic and quadrature paths of avg_specific_vol are compared with these, and for the Wright EOS with each other.
subroutine test_avg_specific_vol(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(EOS_type) :: EOS, EOS2 ! The equation of state structures
  type(hor_index_type) :: HI ! The horizontal index type
  real, dimension(nI,nJ) :: T, S, z_t, z_b, p_t, p_b, dp ! The layer properties [degC], [ppt], [m], [m], [Pa], [Pa]
  real, dimension(nI,nJ) :: avg, dza, intp, avg2 ! The average specific volumes [m3 kg-1] and integrals
  real, dimension(nI,nJ) :: e_avg ! The expected average specific volumes [m3 kg-1]
  real :: c, r_t, r_b ! The pressure derivative of density [s2 m-2] and the densities at the layer ends [kg m-3]
  real, parameter :: tol_avg = 1.0e-13 ! The tolerance for the specific volume [m3 kg-1]; ~500 ulp of 1e-3
  integer :: q, ic, i, j

  call small_HI(HI)
  call fill_columns(T, S, z_t, z_b)
  call fill_pressures(p_t, p_b)
  dp(:,:) = p_b(:,:) - p_t(:,:)
  do ic=0,1 ; do q=1,2
    c = real(ic) * c_p
    call init_linear(EOS, (q==2), c)
    avg(:,:) = 0.0
    call avg_specific_vol(T, S, p_t, dp, HI, EOS, avg)
    do j=2,nJ-1 ; do i=2,nI-1
      r_t = (R0 + dRdT*T(i,j) + dRdS*S(i,j)) + c*p_t(i,j)
      r_b = (R0 + dRdT*T(i,j) + dRdS*S(i,j)) + c*p_b(i,j)
      if (ic == 0) then ; e_avg(i,j) = 1.0 / r_t
      else ; e_avg(i,j) = log(r_b/r_t) / (c*dp(i,j)) ; endif
    enddo ; enddo
    call check_field(error, "avg_specific_vol c="//digit(ic)//" quadrature="//tf(q==2), avg, e_avg, 1, 1, 2, nI-1, &
                     2, nJ-1, tol_avg)
    call run_spv(EOS, HI, T, S, p_t, p_b, alpha_ref, dza, intp)
    call check_field(error, "avg_specific_vol vs dza c="//digit(ic)//" quadrature="//tf(q==2), &
                     alpha_ref + dza/dp, avg, 1, 1, 2, nI-1, 2, nJ-1, tol_avg)
  enddo ; enddo

  ! The Wright EOS has analytic and quadrature forms
  call init_wright(EOS, .false.) ; call init_wright(EOS2, .true.)
  call avg_specific_vol(T, S, p_t, dp, HI, EOS, avg)
  call avg_specific_vol(T, S, p_t, dp, HI, EOS2, avg2)
  call check_field(error, "avg_specific_vol Wright analytic vs quadrature", avg, avg2, 1, 1, 2, nI-1, 2, nJ-1, tol_avg)
end subroutine test_avg_specific_vol

! ------------------------------------------------------------------------------------------------------------------
! Tests of find_depth_of_pressure_in_cell
! ------------------------------------------------------------------------------------------------------------------

!> In a layer of uniform T and S in a linear EOS with no pressure dependence, the pressure is linear in z, so the
!! height at which the pressure is P_tgt is found by linear interpolation, and the pressure at the bottom is
!! P_t + g rho h.  Targets at or beyond the ends return the ends.  The result does not depend on the frac_dp_bugfix
!! flag, as the density does not depend on the pressure.
subroutine test_find_depth_uniform(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(EOS_type) :: EOS ! The equation of state structure
  type(unit_scale_type) :: US ! A unit scaling type, which is not used by the routine being tested
  real, parameter :: zt = -100.0, zb = -300.0 ! The top and bottom heights of the layer [m]
  real, parameter :: Pt = 5.0e4 ! The pressure anomaly at the top of the layer [Pa]
  real, parameter :: z_tol = 1.0e-6 ! The tolerance in the height [m]
  real :: rho ! The density of the layer [kg m-3]
  real :: dp, Pb, z_out ! The pressure change across the layer, the pressure at the bottom, and the result [Pa], [m]
  real :: frac ! The fractional distance of the target through the layer [nondim]
  integer :: n, b
  real, parameter :: fracs(5) = (/ 0.1, 0.3, 0.5, 0.8, 0.999 /) ! The fractional positions of the targets [nondim]

  call init_linear(EOS, .true., 0.0)
  rho = R0 + dRdT*8.0 + dRdS*35.0
  dp = G_e * rho * (zt - zb)
  do b=0,1
    do n=1,size(fracs)
      frac = fracs(n)
      call find_depth_of_pressure_in_cell(8.0, 8.0, 35.0, 35.0, zt, zb, Pt, Pt + frac*dp, rho_ref, G_e, EOS, US, &
                                          Pb, z_out, z_tol, (b==1))
      call check_real(error, z_out, zt + frac*(zb - zt), thr=1.0e-9, &
                      more="uniform layer height of target "//digit(n)//", bugfix="//tf(b==1))
      call check_real(error, Pb, Pt + dp, thr=1.0e-12*dp, more="uniform layer bottom pressure")
    enddo
    ! Targets at or above the top and at or below the bottom
    call find_depth_of_pressure_in_cell(8.0, 8.0, 35.0, 35.0, zt, zb, Pt, Pt, rho_ref, G_e, EOS, US, &
                                        Pb, z_out, z_tol, (b==1))
    call check_real(error, z_out, zt, thr=0.0, more="target pressure equal to the top returns the top")
    call find_depth_of_pressure_in_cell(8.0, 8.0, 35.0, 35.0, zt, zb, Pt, Pt - 10.0, rho_ref, G_e, EOS, US, &
                                        Pb, z_out, z_tol, (b==1))
    call check_real(error, z_out, zt, thr=0.0, more="target pressure above the top returns the top")
    call find_depth_of_pressure_in_cell(8.0, 8.0, 35.0, 35.0, zt, zb, Pt, Pt + dp, rho_ref, G_e, EOS, US, &
                                        Pb, z_out, z_tol, (b==1))
    call check_real(error, z_out, zb, thr=0.0, more="target pressure equal to the bottom returns the bottom")
    call find_depth_of_pressure_in_cell(8.0, 8.0, 35.0, 35.0, zt, zb, Pt, Pt + dp + 1.0e3, rho_ref, G_e, EOS, US, &
                                        Pb, z_out, z_tol, (b==1))
    call check_real(error, z_out, zb, thr=0.0, more="target pressure below the bottom returns the bottom")
  enddo
end subroutine test_find_depth_uniform

!> For a layer in which T and S vary linearly with depth in the Wright EOS, the pressure change from the top to the
!! height found by find_depth_of_pressure_in_cell must be the target, to within the tolerance, which is a pressure of
!! g rho_ref z_tol.  The pressure is g Int rho dz with p = -rho_ref g z in the EOS (with the bugfix), which is evaluated
!! here by a composite Gauss-Legendre rule.  The result must be monotonic in the target pressure, and P_b the pressure
!! change over the whole layer.
subroutine test_find_depth_wright(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(EOS_type) :: EOS ! The equation of state structure
  type(unit_scale_type) :: US ! A unit scaling type, which is not used by the routine being tested
  real, parameter :: zt = -1000.0, zb = -3000.0 ! The top and bottom heights of the layer [m]
  real, parameter :: Tt = 6.0, Tb = 2.5, St = 34.2, Sb = 34.9 ! The T [degC] and S [ppt] at the top and bottom
  real, parameter :: Pt = 1.0e5 ! The pressure anomaly at the top of the layer [Pa]
  real, parameter :: z_tol = 1.0e-6 ! The tolerance in the height [m]
  real :: dp_ref ! The reference pressure change over the whole layer [Pa]
  real :: Pb, z_out, z_prev, P_got, P_tgt ! The bottom pressure, the result [m], and pressures [Pa]
  real :: frac ! The fractional distance of the target through the layer [nondim]
  integer :: n
  real, parameter :: fracs(5) = (/ 0.1, 0.3, 0.5, 0.8, 0.95 /) ! The fractional positions of the targets [nondim]

  call init_wright(EOS, .true.)
  dp_ref = layer_pressure(EOS, Tt, Tb, St, Sb, zt, zb, 1.0)
  z_prev = zt
  do n=1,size(fracs)
    frac = fracs(n)
    P_tgt = Pt + frac*dp_ref
    call find_depth_of_pressure_in_cell(Tt, Tb, St, Sb, zt, zb, Pt, P_tgt, rho_ref, G_e, EOS, US, Pb, z_out, z_tol, &
                                        .true.)
    P_got = Pt + layer_pressure(EOS, Tt, Tb, St, Sb, zt, zb, (zt - z_out)/(zt - zb))
    call check_real(error, P_got, P_tgt, thr=2.0 * G_e * rho_ref * z_tol, &
                    more="pressure at the depth found for the target "//digit(n))
    call check_real(error, Pb, Pt + dp_ref, thr=1.0e-11*dp_ref, more="bottom pressure of the Wright layer")
    call check(error, z_out < z_prev, .true., &
                    more="the depth found is below the depth for the previous, lower target pressure")
    z_prev = z_out
  enddo
end subroutine test_find_depth_wright

! ------------------------------------------------------------------------------------------------------------------
! Helper routines
! ------------------------------------------------------------------------------------------------------------------

!> Return 'T' or 'F' for a logical, for building labels
function tf(l) result(s)
  logical, intent(in) :: l !< The logical value
  character(len=1) :: s !< 'T' or 'F'

  if (l) then ; s = "T" ; else ; s = "F" ; endif
end function tf

!> Return a one character label for a small nonnegative integer
function digit(n) result(s)
  integer, intent(in) :: n !< The integer, 0 to 9
  character(len=1) :: s !< The digit

  write(s, '(i1)') n
end function digit

!> Set up a small horizontal index type that has a computational domain of 4x3 points inside a data domain of 6x5
!! points, with symmetric memory for the vertex indices.  The data domain of the tests is (1:nI,1:nJ).
subroutine small_HI(HI)
  type(hor_index_type), intent(out) :: HI !< The horizontal index type

  HI%isd = 1 ; HI%isc = 2 ; HI%iec = nI-1 ; HI%ied = nI
  HI%jsd = 1 ; HI%jsc = 2 ; HI%jec = nJ-1 ; HI%jed = nJ
  HI%IsdB = 0 ; HI%IscB = 1 ; HI%IecB = nI-1 ; HI%IedB = nI
  HI%JsdB = 0 ; HI%JscB = 1 ; HI%JecB = nJ-1 ; HI%JedB = nJ
end subroutine small_HI

!> Initialize a linear equation of state with the test coefficients and the given pressure dependence
subroutine init_linear(EOS, quad, c)
  type(EOS_type), intent(inout) :: EOS !< The equation of state structure
  logical, intent(in) :: quad !< If true, use quadrature for the integrals of density
  real, intent(in) :: c !< The pressure derivative of density [s2 m-2]

  call EOS_manual_init(EOS, form_of_EOS=EOS_LINEAR, EOS_quadrature=quad, Rho_T0_S0=R0, drho_dT=dRdT, &
                       dRho_dS=dRdS, dRho_dp=c)
end subroutine init_linear

!> Initialize a Wright equation of state
subroutine init_wright(EOS, quad)
  type(EOS_type), intent(inout) :: EOS !< The equation of state structure
  logical, intent(in) :: quad !< If true, use quadrature for the integrals of density

  call EOS_manual_init(EOS, form_of_EOS=EOS_WRIGHT, EOS_quadrature=quad)
end subroutine init_wright

!> Fill the test columns, whose properties are bilinear functions of the indices: T and S vary smoothly, the layer
!! tops are at -(100 + 10 i + 5 j) m and the layer thicknesses are 200 + 20 i - 10 j m, which is between 170 and 310 m.
subroutine fill_columns(T, S, z_t, z_b)
  real, dimension(nI,nJ), intent(out) :: T !< Temperature [degC]
  real, dimension(nI,nJ), intent(out) :: S !< Salinity [ppt]
  real, dimension(nI,nJ), intent(out) :: z_t !< Layer top height [m]
  real, dimension(nI,nJ), intent(out) :: z_b !< Layer bottom height [m]
  integer :: i, j

  do j=1,nJ ; do i=1,nI
    T(i,j) = 5.0 + 1.5*real(i) + 0.5*real(j)
    S(i,j) = 34.0 + 0.1*real(i) - 0.2*real(j)
    z_t(i,j) = -(100.0 + 10.0*real(i) + 5.0*real(j))
    z_b(i,j) = z_t(i,j) - (200.0 + 20.0*real(i) - 10.0*real(j))
  enddo ; enddo
end subroutine fill_columns

!> Fill the top and bottom values of T and S for the test columns, which differ from the layer values
!! by bilinear functions of the indices.
subroutine fill_edges(T, S, T_t, T_b, S_t, S_b)
  real, dimension(nI,nJ), intent(in) :: T !< Temperature [degC]
  real, dimension(nI,nJ), intent(in) :: S !< Salinity [ppt]
  real, dimension(nI,nJ,1), intent(out) :: T_t !< Temperature at the layer top [degC]
  real, dimension(nI,nJ,1), intent(out) :: T_b !< Temperature at the layer bottom [degC]
  real, dimension(nI,nJ,1), intent(out) :: S_t !< Salinity at the layer top [ppt]
  real, dimension(nI,nJ,1), intent(out) :: S_b !< Salinity at the layer bottom [ppt]
  integer :: i, j

  do j=1,nJ ; do i=1,nI
    T_t(i,j,1) = T(i,j) + 0.6 + 0.05*real(i)
    T_b(i,j,1) = T(i,j) - 0.4 + 0.03*real(j)
    S_t(i,j,1) = S(i,j) + 0.05
    S_b(i,j,1) = S(i,j) - 0.08 + 0.01*real(i)
  enddo ; enddo
end subroutine fill_edges

!> Fill the pressures at the top and bottom of the test layers, which are bilinear functions of the indices, with
!! layer pressure thicknesses between 1.5e6 and 2.5e6 Pa.
subroutine fill_pressures(p_t, p_b)
  real, dimension(nI,nJ), intent(out) :: p_t !< Pressure at the layer top [Pa]
  real, dimension(nI,nJ), intent(out) :: p_b !< Pressure at the layer bottom [Pa]
  integer :: i, j

  do j=1,nJ ; do i=1,nI
    p_t(i,j) = 1.0e5 + 3.0e5*real(j) + 2.0e4*real(i)
    p_b(i,j) = p_t(i,j) + 2.0e6*(1.0 + 0.04*real(i) - 0.03*real(j))
  enddo ; enddo
end subroutine fill_pressures

!> Call int_density_dz with all of the data domain arrays.  The output arrays are set to zero beforehand.
subroutine run_density(EOS, HI, T, S, z_t, z_b, rref, dpa, intz, intx, inty, z0p, bathyT, SSH, dz_neglect, &
                       MassWghtInterp, MassWghtInterpVanOnly, h_nv)
  type(EOS_type), intent(in) :: EOS !< The equation of state structure
  type(hor_index_type), intent(in) :: HI !< The horizontal index type
  real, dimension(nI,nJ), intent(in) :: T !< Temperature [degC]
  real, dimension(nI,nJ), intent(in) :: S !< Salinity [ppt]
  real, dimension(nI,nJ), intent(in) :: z_t !< Layer top height [m]
  real, dimension(nI,nJ), intent(in) :: z_b !< Layer bottom height [m]
  real, intent(in) :: rref !< The reference density [kg m-3]
  real, dimension(nI,nJ), intent(out) :: dpa !< The pressure anomaly change [Pa]
  real, dimension(nI,nJ), intent(out) :: intz !< The vertical integral of the pressure anomaly [Pa m]
  real, dimension(0:nI,nJ), intent(out) :: intx !< The integral across u-faces [Pa]
  real, dimension(nI,0:nJ), intent(out) :: inty !< The integral across v-faces [Pa]
  real, dimension(nI,nJ), optional, intent(in) :: z0p !< The height of zero pressure [m]
  real, dimension(nI,nJ), optional, intent(in) :: bathyT !< The depth of the bathymetry [m]
  real, dimension(nI,nJ), optional, intent(in) :: SSH !< The sea surface height [m]
  real, optional, intent(in) :: dz_neglect !< A minuscule thickness [m]
  integer, optional, intent(in) :: MassWghtInterp !< The mass weighting flags
  logical, optional, intent(in) :: MassWghtInterpVanOnly !< If true, only weight near vanished layers
  real, optional, intent(in) :: h_nv !< The nonvanished thickness [m]
  type(unit_scale_type) :: US ! A unit scaling type, which is not used by the routines being tested

  dpa(:,:) = 0.0 ; intz(:,:) = 0.0 ; intx(:,:) = 0.0 ; inty(:,:) = 0.0
  call int_density_dz(T, S, z_t, z_b, rref, rho_0, G_e, HI, EOS, US, dpa, intz, intx, inty, bathyT=bathyT, SSH=SSH, &
                      dz_neglect=dz_neglect, MassWghtInterp=MassWghtInterp, Z_0p=z0p, &
                      MassWghtInterpVanOnly=MassWghtInterpVanOnly, h_nv=h_nv)
end subroutine run_density

!> Call int_specific_vol_dp with all of the data domain arrays.  The output arrays are set to zero beforehand.
subroutine run_spv(EOS, HI, T, S, p_t, p_b, aref, dza, intp, intx, inty)
  type(EOS_type), intent(in) :: EOS !< The equation of state structure
  type(hor_index_type), intent(in) :: HI !< The horizontal index type
  real, dimension(nI,nJ), intent(in) :: T !< Temperature [degC]
  real, dimension(nI,nJ), intent(in) :: S !< Salinity [ppt]
  real, dimension(nI,nJ), intent(in) :: p_t !< Layer top pressure [Pa]
  real, dimension(nI,nJ), intent(in) :: p_b !< Layer bottom pressure [Pa]
  real, intent(in) :: aref !< The reference specific volume [m3 kg-1]
  real, dimension(nI,nJ), intent(out) :: dza !< The geopotential anomaly change [m2 s-2]
  real, dimension(nI,nJ), intent(out) :: intp !< The pressure integral of the anomaly [Pa m2 s-2]
  real, dimension(0:nI,nJ), optional, intent(out) :: intx !< The integral across u-faces [m2 s-2]
  real, dimension(nI,0:nJ), optional, intent(out) :: inty !< The integral across v-faces [m2 s-2]
  type(unit_scale_type) :: US ! A unit scaling type, which is not used by the routines being tested

  dza(:,:) = 0.0 ; intp(:,:) = 0.0
  if (present(intx)) intx(:,:) = 0.0
  if (present(inty)) inty(:,:) = 0.0
  call int_specific_vol_dp(T, S, p_t, p_b, aref, HI, EOS, US, dza, intp, intx, inty)
end subroutine run_spv

!> The density anomaly relative to rref of the linear EOS at temperature Tv, salinity Sv and height z, with the
!! pressure -rho_0 g (z - z0p) [kg m-3]
real function lin_rho_anom(Tv, Sv, z, c, rref, z0p)
  real, intent(in) :: Tv !< Temperature [degC]
  real, intent(in) :: Sv !< Salinity [ppt]
  real, intent(in) :: z !< Height [m]
  real, intent(in) :: c !< The pressure derivative of density [s2 m-2]
  real, intent(in) :: rref !< The reference density [kg m-3]
  real, intent(in) :: z0p !< The height of zero pressure [m]

  lin_rho_anom = ((R0 - rref) + dRdT*Tv + dRdS*Sv) + c*(-rho_0*G_e*(z - z0p))
end function lin_rho_anom

!> The exact integrals dpa = g Int (rho - rref) dz and intz = g Int (z - z_b) (rho - rref) dz over a layer with a
!! parabolic profile of T and S, and the pressure -rho_0 g (z - z0p), for a linear EOS.  The profile is
!! T(xi) = T_t + xi (T_b - T_t) + 6 (Tm - (T_t + T_b)/2) xi (1 - xi), with xi = (z_t - z)/(z_t - z_b), and the
!! same for S, which has the layer mean Tm.  The integrand of dpa is a linear function of xi (the quadratic part
!! integrates to zero in density) and that of intz is cubic, so Simpson's rule is exact.
subroutine lin_col(Tt, Tb, Tm, St, Sb, Sm, zt, zb, c, rref, z0p, dpa, intz)
  real, intent(in) :: Tt !< Temperature at the layer top [degC]
  real, intent(in) :: Tb !< Temperature at the layer bottom [degC]
  real, intent(in) :: Tm !< Layer mean temperature [degC]
  real, intent(in) :: St !< Salinity at the layer top [ppt]
  real, intent(in) :: Sb !< Salinity at the layer bottom [ppt]
  real, intent(in) :: Sm !< Layer mean salinity [ppt]
  real, intent(in) :: zt !< Layer top height [m]
  real, intent(in) :: zb !< Layer bottom height [m]
  real, intent(in) :: c !< The pressure derivative of density [s2 m-2]
  real, intent(in) :: rref !< The reference density [kg m-3]
  real, intent(in) :: z0p !< The height of zero pressure [m]
  real, intent(out) :: dpa !< The pressure anomaly change [Pa]
  real, intent(out) :: intz !< The vertical integral of the pressure anomaly [Pa m]
  real :: h, zm ! The thickness and mid-layer height [m]
  real :: T_mid, S_mid ! The temperature and salinity in the middle of the layer [degC], [ppt]
  real :: ra_t, ra_m ! The density anomalies at the top and the middle of the layer [kg m-3]

  h = zt - zb ; zm = 0.5*(zt + zb)
  T_mid = 0.5*(Tt + Tb) + 1.5*(Tm - 0.5*(Tt + Tb))
  S_mid = 0.5*(St + Sb) + 1.5*(Sm - 0.5*(St + Sb))
  ra_t = lin_rho_anom(Tt, St, zt, c, rref, z0p)
  ra_m = lin_rho_anom(T_mid, S_mid, zm, c, rref, z0p)
  ! The mean density anomaly is that at the middle of the layer, for the linear EOS, as the mean of T is Tm.
  dpa = G_e * h * lin_rho_anom(Tm, Sm, zm, c, rref, z0p)
  ! Simpson's rule for Int (z - z_b) g ra dz, which vanishes at z_b.
  intz = (h/6.0) * (4.0*(0.5*h)*G_e*ra_m + h*G_e*ra_t)
end subroutine lin_col

!> The exact integrals for a field of columns with a parabolic profile in each (see lin_col), including the integrals
!! across faces, which are Simpson's rule in the distance across the face, as the integrand is the product of the
!! thickness and the mean density anomaly, each of which is linear in the distance for bilinear columns, and the
!! pressure dependence is also linear.
subroutine lin_expected(Tt, Tb, Tm, St, Sb, Sm, z_t, z_b, c, rref, z0p, dpa, intz, intx, inty)
  real, dimension(nI,nJ), intent(in) :: Tt !< Temperature at the layer top [degC]
  real, dimension(nI,nJ), intent(in) :: Tb !< Temperature at the layer bottom [degC]
  real, dimension(nI,nJ), intent(in) :: Tm !< Layer mean temperature [degC]
  real, dimension(nI,nJ), intent(in) :: St !< Salinity at the layer top [ppt]
  real, dimension(nI,nJ), intent(in) :: Sb !< Salinity at the layer bottom [ppt]
  real, dimension(nI,nJ), intent(in) :: Sm !< Layer mean salinity [ppt]
  real, dimension(nI,nJ), intent(in) :: z_t !< Layer top height [m]
  real, dimension(nI,nJ), intent(in) :: z_b !< Layer bottom height [m]
  real, intent(in) :: c !< The pressure derivative of density [s2 m-2]
  real, intent(in) :: rref !< The reference density [kg m-3]
  real, intent(in) :: z0p !< The height of zero pressure [m]
  real, dimension(nI,nJ), intent(out) :: dpa !< The pressure anomaly change [Pa]
  real, dimension(nI,nJ), intent(out) :: intz !< The vertical integral of the pressure anomaly [Pa m]
  real, dimension(0:nI,nJ), intent(out) :: intx !< The integral across u-faces [Pa]
  real, dimension(nI,0:nJ), intent(out) :: inty !< The integral across v-faces [Pa]
  real :: dz_unused ! A place-holder for the vertical integral at the face
  real :: f(3) ! The layer integral at the two sides and the middle of a face [Pa]
  integer :: i, j

  dpa(:,:) = 0.0 ; intz(:,:) = 0.0 ; intx(:,:) = 0.0 ; inty(:,:) = 0.0
  do j=1,nJ ; do i=1,nI
    call lin_col(Tt(i,j), Tb(i,j), Tm(i,j), St(i,j), Sb(i,j), Sm(i,j), z_t(i,j), z_b(i,j), c, rref, z0p, &
                 dpa(i,j), intz(i,j))
  enddo ; enddo
  do j=2,nJ-1 ; do i=1,nI-1
    f(1) = dpa(i,j) ; f(3) = dpa(i+1,j)
    call lin_col(0.5*(Tt(i,j)+Tt(i+1,j)), 0.5*(Tb(i,j)+Tb(i+1,j)), 0.5*(Tm(i,j)+Tm(i+1,j)), &
                 0.5*(St(i,j)+St(i+1,j)), 0.5*(Sb(i,j)+Sb(i+1,j)), 0.5*(Sm(i,j)+Sm(i+1,j)), &
                 0.5*(z_t(i,j)+z_t(i+1,j)), 0.5*(z_b(i,j)+z_b(i+1,j)), c, rref, z0p, f(2), dz_unused)
    intx(i,j) = (f(1) + 4.0*f(2) + f(3)) / 6.0
  enddo ; enddo
  do j=1,nJ-1 ; do i=2,nI-1
    f(1) = dpa(i,j) ; f(3) = dpa(i,j+1)
    call lin_col(0.5*(Tt(i,j)+Tt(i,j+1)), 0.5*(Tb(i,j)+Tb(i,j+1)), 0.5*(Tm(i,j)+Tm(i,j+1)), &
                 0.5*(St(i,j)+St(i,j+1)), 0.5*(Sb(i,j)+Sb(i,j+1)), 0.5*(Sm(i,j)+Sm(i,j+1)), &
                 0.5*(z_t(i,j)+z_t(i,j+1)), 0.5*(z_b(i,j)+z_b(i,j+1)), c, rref, z0p, f(2), dz_unused)
    inty(i,j) = (f(1) + 4.0*f(2) + f(3)) / 6.0
  enddo ; enddo
end subroutine lin_expected

!> The face integrals for a pressure independent linear EOS in the limit of overwhelming mass weighting, in which the
!! temperature and salinity at the three interior subgrid columns across a face are the thickness weighted means of
!! the two sides.  Boole's rule is applied to the end values dpa and the three interior values
!! g (thickness at that position) (rho_anom of the weighted means).
subroutine mw_expected(T, S, z_t, z_b, rref, intx, inty)
  real, dimension(nI,nJ), intent(in) :: T !< Temperature [degC]
  real, dimension(nI,nJ), intent(in) :: S !< Salinity [ppt]
  real, dimension(nI,nJ), intent(in) :: z_t !< Layer top height [m]
  real, dimension(nI,nJ), intent(in) :: z_b !< Layer bottom height [m]
  real, intent(in) :: rref !< The reference density [kg m-3]
  real, dimension(0:nI,nJ), intent(out) :: intx !< The integral across u-faces [Pa]
  real, dimension(nI,0:nJ), intent(out) :: inty !< The integral across v-faces [Pa]
  integer :: i, j

  intx(:,:) = 0.0 ; inty(:,:) = 0.0
  do j=2,nJ-1 ; do i=1,nI-1
    intx(i,j) = mw_face(T(i,j), T(i+1,j), S(i,j), S(i+1,j), z_t(i,j)-z_b(i,j), z_t(i+1,j)-z_b(i+1,j), rref)
  enddo ; enddo
  do j=1,nJ-1 ; do i=2,nI-1
    inty(i,j) = mw_face(T(i,j), T(i,j+1), S(i,j), S(i,j+1), z_t(i,j)-z_b(i,j), z_t(i,j+1)-z_b(i,j+1), rref)
  enddo ; enddo
end subroutine mw_expected

!> The integral across one face for overwhelming mass weighting in a pressure independent linear EOS [Pa]
real function mw_face(TL, TR, SL, SR, hL, hR, rref)
  real, intent(in) :: TL !< Temperature on the left [degC]
  real, intent(in) :: TR !< Temperature on the right [degC]
  real, intent(in) :: SL !< Salinity on the left [ppt]
  real, intent(in) :: SR !< Salinity on the right [ppt]
  real, intent(in) :: hL !< Layer thickness on the left [m]
  real, intent(in) :: hR !< Layer thickness on the right [m]
  real, intent(in) :: rref !< The reference density [kg m-3]
  real :: Tw, Sw ! The thickness weighted temperature and salinity [degC], [ppt]
  real :: f(5) ! The vertically integrated pressure anomaly at the five points across the face [Pa]
  real :: wL ! The weight of the left side at a point across the face [nondim]
  integer :: m

  Tw = (hL*TL + hR*TR) / (hL + hR) ; Sw = (hL*SL + hR*SR) / (hL + hR)
  f(1) = G_e * hL * lin_rho_anom(TL, SL, 0.0, 0.0, rref, 0.0)
  f(5) = G_e * hR * lin_rho_anom(TR, SR, 0.0, 0.0, rref, 0.0)
  do m=2,4
    wL = 0.25 * real(5-m)
    f(m) = G_e * (wL*hL + (1.0-wL)*hR) * lin_rho_anom(Tw, Sw, 0.0, 0.0, rref, 0.0)
  enddo
  mw_face = (7.0*(f(1) + f(5)) + 32.0*(f(2) + f(4)) + 12.0*f(3)) / 90.0
end function mw_face

!> The reference value of dpa = g Int (rho - rho_ref) dz for a layer of uniform T and S in an EOS, evaluated by a
!! 16-interval composite 5-point Gauss-Legendre rule, with the pressure -rho_0 g z [Pa].
real function reference_dpa(EOS, Tv, Sv, zt, zb)
  type(EOS_type), intent(in) :: EOS !< The equation of state structure
  real, intent(in) :: Tv !< Temperature [degC]
  real, intent(in) :: Sv !< Salinity [ppt]
  real, intent(in) :: zt !< Layer top height [m]
  real, intent(in) :: zb !< Layer bottom height [m]
  real :: x(5), w(5), Ta(5), Sa(5), pa(5), ra(5) ! Nodes [m], weights [m], and the EOS inputs and outputs
  real :: a, b, acc ! The ends of a sub-interval [m] and the accumulated integral [kg m-2]
  integer, parameter :: nsub = 16 ! The number of sub-intervals
  integer :: n

  acc = 0.0
  Ta(:) = Tv ; Sa(:) = Sv
  do n=1,nsub
    a = zb + (zt - zb)*real(n-1)/real(nsub) ; b = zb + (zt - zb)*real(n)/real(nsub)
    call gl5_nodes(a, b, x, w)
    pa(:) = -rho_0 * G_e * x(:)
    call calculate_density(Ta, Sa, pa, ra, EOS, rho_ref=rho_ref)
    acc = acc + sum_w(w, ra)
  enddo
  reference_dpa = G_e * acc
end function reference_dpa

!> The pressure change G_e Int rho dz from the layer top down by the fraction pos of the layer thickness, for T and S
!! that are linear in height and p = -rho_ref g z, evaluated by a 16-interval composite 5-point Gauss-Legendre
!! rule [Pa].
real function layer_pressure(EOS, Tt, Tb, St, Sb, zt, zb, pos)
  type(EOS_type), intent(in) :: EOS !< The equation of state structure
  real, intent(in) :: Tt !< Temperature at the top [degC]
  real, intent(in) :: Tb !< Temperature at the bottom [degC]
  real, intent(in) :: St !< Salinity at the top [ppt]
  real, intent(in) :: Sb !< Salinity at the bottom [ppt]
  real, intent(in) :: zt !< Layer top height [m]
  real, intent(in) :: zb !< Layer bottom height [m]
  real, intent(in) :: pos !< The fractional distance from the top to the lower end of the integral [nondim]
  real :: x(5), w(5), Ta(5), Sa(5), pa(5), ra(5), xi(5) ! Nodes [m], weights [m], EOS inputs and outputs, fractions
  real :: a, b, acc ! The ends of a sub-interval [m] and the accumulated integral [kg m-2]
  integer, parameter :: nsub = 16 ! The number of sub-intervals
  integer :: n

  acc = 0.0
  do n=1,nsub
    a = zt + (zb - zt)*pos*real(n-1)/real(nsub) ; b = zt + (zb - zt)*pos*real(n)/real(nsub)
    call gl5_nodes(a, b, x, w)
    xi(:) = (zt - x(:)) / (zt - zb)
    Ta(:) = Tt + xi(:)*(Tb - Tt) ; Sa(:) = St + xi(:)*(Sb - St)
    pa(:) = -rho_ref * G_e * x(:)
    call calculate_density(Ta, Sa, pa, ra, EOS)
    ! The nodes and weights are for an interval with a < b, but here a > b, so the weights are negative: this
    ! integrates from the top down, as the thickness (zt - z) is positive.
    acc = acc - sum_w(w, ra)
  enddo
  layer_pressure = G_e * acc
end function layer_pressure

!> Return the dot product of two 5-element vectors
real function sum_w(w, r)
  real, intent(in) :: w(5) !< The weights
  real, intent(in) :: r(5) !< The values
  sum_w = w(1)*r(1) + w(2)*r(2) + w(3)*r(3) + w(4)*r(4) + w(5)*r(5)
end function sum_w

!> Return the nodes and weights of 5-point Gauss-Legendre quadrature over [a, b], which is exact for polynomials of
!! degree up to 9.
subroutine gl5_nodes(a, b, x, w)
  real, intent(in)  :: a    !< The start of the interval [A]
  real, intent(in)  :: b    !< The end of the interval [A]
  real, intent(out) :: x(5) !< The quadrature nodes in [a,b] [A]
  real, intent(out) :: w(5) !< The quadrature weights, which sum to b-a [A]

  real, parameter :: xn(5) = (/ -0.906179845938663992797626878299, -0.538469310105683091036314420700, 0.0, &
                                 0.538469310105683091036314420700,  0.906179845938663992797626878299 /) ! The
                                 ! nodes on [-1,1] [nondim]
  real, parameter :: wn(5) = (/ 0.236926885056189087514264040720, 0.478628670499366468041291514836, &
                                0.568888888888888888888888888889, 0.478628670499366468041291514836, &
                                0.236926885056189087514264040720 /) ! The weights on [-1,1] [nondim]

  x(:) = (0.5*(a+b)) + (0.5*(b-a))*xn(:)
  w(:) = (0.5*(b-a))*wn(:)
end subroutine gl5_nodes

!> The exact integrals dza = Int (alpha - aref) dp and intp = Int (p - p_t) (alpha - aref) dp for a layer in which
!! the density is linear in pressure, rho(p) = rho_t + (rho_b - rho_t) (p - p_t)/dp, evaluated by a 4-interval
!! composite 5-point Gauss-Legendre rule, whose error for this smooth integrand is far below roundoff for
!! |rho_b - rho_t|/rho < 0.1 (the error is ~(0.1/8)**10 relative).
subroutine lin_spv(rt, rb, dp, aref, dza, intp)
  real, intent(in) :: rt !< Density at the top [kg m-3]
  real, intent(in) :: rb !< Density at the bottom [kg m-3]
  real, intent(in) :: dp !< Pressure change across the layer [Pa]
  real, intent(in) :: aref !< The reference specific volume [m3 kg-1]
  real, intent(out) :: dza !< The integral of specific volume anomaly [m2 s-2]
  real, intent(out) :: intp !< The integral of the pressure from the top times the anomaly [Pa m2 s-2]
  real :: x(5), w(5), a ! Nodes and weights [Pa], and the specific volume anomaly [m3 kg-1]
  real :: a0, b0 ! The ends of an interval [Pa]
  integer, parameter :: nsub = 4 ! The number of sub-intervals
  integer :: n, k

  dza = 0.0 ; intp = 0.0
  do n=1,nsub
    a0 = dp*real(n-1)/real(nsub) ; b0 = dp*real(n)/real(nsub)
    call gl5_nodes(a0, b0, x, w)
    do k=1,5
      a = 1.0 / (rt + (rb - rt)*x(k)/dp) - aref
      dza = dza + w(k)*a
      intp = intp + w(k)*x(k)*a
    enddo
  enddo
end subroutine lin_spv

!> The exact integrals for a field of layers in which the density is linear in pressure in each layer, with rt and rb
!! the densities at the top and bottom, including the integrals across faces, which are composite Gauss-Legendre
!! integrals of the exact layer integral dza as a function of the distance across the face, as the layer densities and
!! pressures are linear in that distance.
subroutine spv_expected(rt, rb, p_t, p_b, aref, dza, intp, intx, inty)
  real, dimension(nI,nJ), intent(in) :: rt !< Density at the layer top [kg m-3]
  real, dimension(nI,nJ), intent(in) :: rb !< Density at the layer bottom [kg m-3]
  real, dimension(nI,nJ), intent(in) :: p_t !< Layer top pressure [Pa]
  real, dimension(nI,nJ), intent(in) :: p_b !< Layer bottom pressure [Pa]
  real, intent(in) :: aref !< The reference specific volume [m3 kg-1]
  real, dimension(nI,nJ), intent(out) :: dza !< The integral of specific volume anomaly [m2 s-2]
  real, dimension(nI,nJ), intent(out) :: intp !< The integral of the pressure from the top times the anomaly [Pa m2 s-2]
  real, dimension(0:nI,nJ), intent(out) :: intx !< The integral across u-faces [m2 s-2]
  real, dimension(nI,0:nJ), intent(out) :: inty !< The integral across v-faces [m2 s-2]
  real :: x(5), w(5) ! Nodes and weights across a face [nondim]
  real :: xx, d, ip ! The position across the face [nondim] and the layer integrals there
  integer, parameter :: nsub = 4 ! The number of sub-intervals
  integer :: i, j, n, k

  dza(:,:) = 0.0 ; intp(:,:) = 0.0 ; intx(:,:) = 0.0 ; inty(:,:) = 0.0
  do j=1,nJ ; do i=1,nI
    call lin_spv(rt(i,j), rb(i,j), p_b(i,j) - p_t(i,j), aref, dza(i,j), intp(i,j))
  enddo ; enddo
  do j=2,nJ-1 ; do i=1,nI-1
    do n=1,nsub
      call gl5_nodes(real(n-1)/real(nsub), real(n)/real(nsub), x, w)
      do k=1,5
        xx = x(k)
        call lin_spv((1.0-xx)*rt(i,j) + xx*rt(i+1,j), (1.0-xx)*rb(i,j) + xx*rb(i+1,j), &
                     ((1.0-xx)*p_b(i,j) + xx*p_b(i+1,j)) - ((1.0-xx)*p_t(i,j) + xx*p_t(i+1,j)), aref, d, ip)
        intx(i,j) = intx(i,j) + w(k)*d
      enddo
    enddo
  enddo ; enddo
  do j=1,nJ-1 ; do i=2,nI-1
    do n=1,nsub
      call gl5_nodes(real(n-1)/real(nsub), real(n)/real(nsub), x, w)
      do k=1,5
        xx = x(k)
        call lin_spv((1.0-xx)*rt(i,j) + xx*rt(i,j+1), (1.0-xx)*rb(i,j) + xx*rb(i,j+1), &
                     ((1.0-xx)*p_b(i,j) + xx*p_b(i,j+1)) - ((1.0-xx)*p_t(i,j) + xx*p_t(i,j+1)), aref, d, ip)
        inty(i,j) = inty(i,j) + w(k)*d
      enddo
    enddo
  enddo ; enddo
end subroutine spv_expected

!> Check that an array agrees with the expected values on a range of indices to within a tolerance, reporting the
!! largest difference and where it is.  A NaN counts as a failure.
subroutine check_field(error, name, act, expd, lbi, lbj, i0, i1, j0, j1, tol)
  type(error_type), allocatable, intent(inout) :: error !< The accumulated failures
  character(len=*), intent(in) :: name !< A description of what is being checked
  integer, intent(in) :: lbi !< The lower bound of the first index of the arrays
  integer, intent(in) :: lbj !< The lower bound of the second index of the arrays
  real, intent(in) :: act(lbi:,lbj:) !< The values being tested
  real, intent(in) :: expd(lbi:,lbj:) !< The expected values
  integer, intent(in) :: i0 !< The first index of the first dimension to check
  integer, intent(in) :: i1 !< The last index of the first dimension to check
  integer, intent(in) :: j0 !< The first index of the second dimension to check
  integer, intent(in) :: j1 !< The last index of the second dimension to check
  real, intent(in) :: tol !< The tolerance for the absolute difference, in the units of the arrays
  real :: d, dmax ! The absolute difference and the largest one
  integer :: i, j, iw, jw
  character(len=240) :: msg

  dmax = 0.0 ; iw = i0 ; jw = j0
  do j=j0,j1 ; do i=i0,i1
    d = abs(act(i,j) - expd(i,j))
    if (ieee_is_nan(d)) d = huge(1.0)
    if (d > dmax) then ; dmax = d ; iw = i ; jw = j ; endif
  enddo ; enddo
  write(msg, '(a,a,2i3,a,es13.5,a,es13.5)') trim(name), ": worst point (i,j) =", iw, jw, &
        ", actual", act(iw,jw), ", expected", expd(iw,jw)
  call check_real(error, dmax, 0.0, more=trim(msg), thr=tol)
end subroutine check_field

end module MOM_density_integrals_tests
