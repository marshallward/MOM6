! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the shortwave opacity code that need a grid: opacity_init with each opacity scheme, set_opacity,
!! the extraction of slices of the optics, and the column kernels absorbRemainingSW and sumSWoverBands.
!!
!! Every expected value is in MKS units, so that when these tests are run with dimensional rescaling they
!! check that the unit conversions in the opacity code are consistent.  Conversions of the optical properties
!! are:  opacity [Z-1 ~> m-1] times US%m_to_Z gives m-1, and opacity [H-1 ~> m-1 or m2 kg-1] times
!! GV%m_to_H gives m-1 in a Boussinesq model.
module MOM_opacity_init_tests

use MOM_grid, only : ocean_grid_type
use MOM_opacity, only : opacity_CS, optics_type, opacity_init, opacity_end, set_opacity, optics_nbands
use MOM_opacity, only : extract_optics_slice, extract_optics_fields, absorbRemainingSW, sumSWoverBands
use MOM_opacity, only : lookup_ohlmann_swpen, lookup_ohlmann_opacity
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use testdrive, only : error_type, new_unittest, unittest_type
use MOM_testdrive_utils, only : check, check_real, check_real_array, to_string

implicit none ; private

public :: collect_tests

integer, parameter :: NZ_COL = 5 !< The number of layers in the columns used by the kernel tests
real, parameter :: dt_s = 1000.0 !< The time step used in the kernel tests [s]

contains

!> Collect the opacity tests that need a grid.
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("single exponential opacity and penetrating flux", test_single_exp), &
    new_unittest("double exponential bands sum to the total", test_double_exp), &
    new_unittest("Manizza opacity and bands from chlorophyll", test_manizza_chl), &
    new_unittest("Manizza multiband shortwave input and band wavelengths", test_manizza_multiband), &
    new_unittest("Morel opacity with 3-d chlorophyll", test_morel_chl3d), &
    new_unittest("Ohlmann opacity and penetrating fractions", test_ohlmann), &
    new_unittest("default optics parameters and the answer date", test_defaults_answer_date), &
    new_unittest("extract_optics_slice rescales and slices the optics", test_extract_slice), &
    new_unittest("opacity_end releases the optics", test_opacity_end), &
    new_unittest("absorbRemainingSW matches the exponential profile", test_absorb_exponential), &
    new_unittest("absorbRemainingSW with two bands", test_absorb_two_bands), &
    new_unittest("absorbRemainingSW with no shortwave changes nothing", test_absorb_zero), &
    new_unittest("absorbRemainingSW heats the top most for a short scale", test_absorb_short_scale), &
    new_unittest("absorbRemainingSW absorbs the bottom flux and limits it in thin water", test_absorb_all), &
    new_unittest("absorbRemainingSW with adjusted absorption profile", test_absorb_adjust), &
    new_unittest("absorbRemainingSW turbulent kinetic energy sink", test_absorb_tke), &
    new_unittest("absorbRemainingSW absorbs weak flux in thin layers, by answer date", test_absorb_weak), &
    new_unittest("absorbRemainingSW thin layers, skipped layers and a mixed layer", test_absorb_special), &
    new_unittest("opacity_init defaults and corrects Manizza parameters", test_init_corrections), &
    new_unittest("sumSWoverBands decays exponentially with depth", test_sum_bands), &
    new_unittest("sumSWoverBands agrees with absorbRemainingSW", test_sum_vs_absorb), &
    new_unittest("sumSWoverBands weak flux with old and new answers", test_sum_weak) ]
end subroutine collect_tests

!> Allocate a 2-d array that spans the data domain, and fill it with a constant
subroutine alloc_2d(G, a, val)
  type(ocean_grid_type),     intent(in) :: G      !< The grid
  real, pointer, intent(out)            :: a(:,:) !< The array to allocate, which is left unassociated if
                                                  !! val is not present [A]
  real, optional,            intent(in) :: val    !< The value to fill it with [A]

  a => NULL()
  if (present(val)) then
    allocate(a(G%isd:G%ied, G%jsd:G%jed), source=val)
  endif
end subroutine alloc_2d

!> Return a chlorophyll concentration that varies from point to point, and is positive [mg m-3]
real function chl_at(i, j, G)
  integer,               intent(in) :: i !< The i-index
  integer,               intent(in) :: j !< The j-index
  type(ocean_grid_type), intent(in) :: G !< The grid

  chl_at = 0.05 + 0.1*real(abs(i - G%isc)) + 0.03*real(abs(j - G%jsc))
end function chl_at

!> The Morel and Antoine (1994) opacity [m-1] for the default coefficients, evaluated as a plain power sum
real function morel_opacity_mks(chl)
  real, intent(in) :: chl !< The chlorophyll concentration, between 0.02 and 60 [mg m-3]
  real, parameter :: c(0:5) = [7.925, -6.644, 3.662, -1.815, -0.218, 0.502] ! Extinction length coefficients [m]
  real :: x ! The log10 of the chlorophyll concentration [nondim]
  integer :: n

  x = log10(chl)
  morel_opacity_mks = 0.0
  do n=0,5 ; morel_opacity_mks = morel_opacity_mks + c(n) * x**n ; enddo
  morel_opacity_mks = 1.0 / morel_opacity_mks
end function morel_opacity_mks

!> The Morel and Antoine (1994) penetrating fraction for the default coefficients, as a plain power sum [nondim]
real function morel_frac(chl)
  real, intent(in) :: chl !< The chlorophyll concentration, between 0.02 and 60 [mg m-3]
  real, parameter :: c(0:5) = [0.321, 0.008, 0.132, 0.038, -0.017, -0.007] ! Polynomial coefficients [nondim]
  real :: x ! The log10 of the chlorophyll concentration [nondim]
  integer :: n

  x = log10(chl)
  morel_frac = 1.0
  do n=0,5 ; morel_frac = morel_frac - c(n) * x**n ; enddo
end function morel_frac

!> A single exponential scheme has an opacity that is 1 / PEN_SW_SCALE everywhere, and PEN_SW_FRAC of the
!! total shortwave penetrates.
subroutine test_single_exp(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(opacity_CS) :: CS ! The opacity control structure
  type(optics_type), target :: optics ! The optics
  type(optics_type), pointer :: optics_p ! A pointer to the optics, for optics_nbands
  type(optics_type), pointer :: no_optics => NULL() ! An unassociated pointer to optics
  real, pointer :: sw_total(:,:), no_sw(:,:) ! The total shortwave and an unassociated pointer [Q R Z T-1 ~> W m-2]
  integer :: i, j, k

  call test_fixture_init(fx, "opac_single", [character(len=60) :: 'VAR_PEN_SW = False', &
      'EXP_OPACITY_SCHEME = "SINGLE_EXP"', 'PEN_SW_SCALE = 20.0', 'PEN_SW_FRAC = 0.4', 'PEN_SW_NBANDS = 1'])
  call opacity_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS, optics)
  optics_p => optics
  call check(error, optics_nbands(optics_p), 1, more="number of bands")
  call check(error, optics_nbands(no_optics), 0, more="no bands for optics that are not set up")
  call check(error, size(optics%opacity_band, 1) == 1, more="opacity_band first dimension is the band")
  call check(error, size(optics%opacity_band, 4) == fx%GV%ke, more="opacity_band last dimension is the layer")
  call check(error, size(optics%sw_pen_band, 1) == 1, more="sw_pen_band first dimension is the band")
  call check(error, size(optics%min_wavelength_band) == 1, more="one wavelength band")

  call alloc_2d(fx%G, sw_total, 250.0*fx%US%W_m2_to_QRZ_T) ; call alloc_2d(fx%G, no_sw)
  call set_opacity(optics, sw_total, no_sw, no_sw, no_sw, no_sw, fx%G, fx%GV, fx%US, CS)
  do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real(error, optics%opacity_band(1,i,j,k) * fx%US%m_to_Z, 1.0/20.0, thr=1.0e-13, &
                    more="opacity is 1 / PEN_SW_SCALE [m-1]")
  enddo ; enddo ; enddo
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real(error, optics%sw_pen_band(1,i,j) * fx%US%QRZ_T_to_W_m2, 0.4*250.0, thr=1.0e-10, &
                    more="penetrating flux is PEN_SW_FRAC times the total [W m-2]")
  enddo ; enddo

  ! Without a total shortwave flux nothing penetrates.
  deallocate(sw_total) ; call alloc_2d(fx%G, sw_total)
  optics%sw_pen_band(:,:,:) = 7.0
  call set_opacity(optics, sw_total, no_sw, no_sw, no_sw, no_sw, fx%G, fx%GV, fx%US, CS)
  call check_real(error, optics%sw_pen_band(1,fx%G%isc,fx%G%jsc), 0.0, thr=0.0, &
                  more="penetrating flux with no shortwave flux provided")

  call opacity_end(CS, optics)
  call test_fixture_end(fx)
end subroutine test_single_exp

!> A double exponential scheme splits the total into two bands by SW_1ST_EXP_RATIO, each with its own scale.
subroutine test_double_exp(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(opacity_CS) :: CS ! The opacity control structure
  type(optics_type) :: optics ! The optics
  real, pointer :: sw_total(:,:), no_sw(:,:) ! The total shortwave and an unassociated pointer [Q R Z T-1 ~> W m-2]
  integer :: i, j

  call test_fixture_init(fx, "opac_double", [character(len=60) :: 'VAR_PEN_SW = False', &
      'EXP_OPACITY_SCHEME = "DOUBLE_EXP"', 'PEN_SW_SCALE = 10.0', 'PEN_SW_SCALE_2ND = 50.0', &
      'SW_1ST_EXP_RATIO = 0.3', 'PEN_SW_NBANDS = 2'])
  call opacity_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS, optics)
  call alloc_2d(fx%G, sw_total, 180.0*fx%US%W_m2_to_QRZ_T) ; call alloc_2d(fx%G, no_sw)
  call set_opacity(optics, sw_total, no_sw, no_sw, no_sw, no_sw, fx%G, fx%GV, fx%US, CS)
  i = fx%G%isc ; j = fx%G%jsc
  call check_real(error, optics%opacity_band(1,i,j,1) * fx%US%m_to_Z, 0.1, thr=1.0e-13, more="band 1 opacity [m-1]")
  call check_real(error, optics%opacity_band(2,i,j,3) * fx%US%m_to_Z, 0.02, thr=1.0e-13, more="band 2 opacity [m-1]")
  call check_real(error, optics%sw_pen_band(1,i,j) * fx%US%QRZ_T_to_W_m2, 0.3*180.0, thr=1.0e-10, &
                  more="band 1 flux is SW_1ST_EXP_RATIO of the total [W m-2]")
  call check_real(error, optics%sw_pen_band(2,i,j) * fx%US%QRZ_T_to_W_m2, 0.7*180.0, thr=1.0e-10, &
                  more="band 2 flux is the rest of the total [W m-2]")
  call check_real(error, (optics%sw_pen_band(1,i,j) + optics%sw_pen_band(2,i,j)) * fx%US%QRZ_T_to_W_m2, 180.0, &
                  thr=1.0e-10, more="the double exponential bands sum to the total shortwave [W m-2]")
  deallocate(sw_total) ; call alloc_2d(fx%G, sw_total)
  call set_opacity(optics, sw_total, no_sw, no_sw, no_sw, no_sw, fx%G, fx%GV, fx%US, CS)
  call check_real_array(error, optics%sw_pen_band(:,i,j), [0.0, 0.0], thr=0.0, &
                        more="no penetrating flux in either band without a shortwave flux")
  call opacity_end(CS, optics)
  call test_fixture_end(fx)
end subroutine test_double_exp

!> The Manizza et al. (2005) scheme has opacity = coef_1 + coef_2 chl**pow in each of three bands, the first two
!! being the blue and red parts of the visible, which is 42% of the total shortwave.
subroutine test_manizza_chl(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(opacity_CS) :: CS ! The opacity control structure
  type(optics_type) :: optics ! The optics
  real, pointer :: sw_total(:,:), no_sw(:,:) ! The total shortwave and an unassociated pointer [Q R Z T-1 ~> W m-2]
  real, allocatable :: chl(:,:) ! The chlorophyll concentration [mg m-3]
  real :: c ! The chlorophyll concentration at a point [mg m-3]
  real :: sw_sum ! The sum of the penetrating bands at a point [W m-2]
  integer :: i, j, ip, jp

  call test_fixture_init(fx, "opac_manizza", [character(len=60) :: 'VAR_PEN_SW = True', &
      'OPACITY_SCHEME = "MANIZZA_05"', 'PEN_SW_NBANDS = 3'])
  call opacity_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS, optics)
  call check(error, CS%chl_dep_bands, 2, more="the near-infrared band does not depend on chlorophyll")
  call check_real_array(error, CS%opacity_coef(:,1) * fx%US%m_to_Z, [0.0232, 0.074], thr=1.0e-13, &
                        more="Manizza blue coefficients [m-1]")
  call check_real_array(error, CS%chl_power(:), [0.674, 0.629, 0.0], thr=1.0e-13, more="Manizza chlorophyll powers")
  call check_real(error, CS%opacity_land_value * fx%US%m_to_Z, 10.0, thr=1.0e-12, more="default land opacity [m-1]")

  allocate(chl(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.0)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec ; chl(i,j) = chl_at(i, j, fx%G) ; enddo ; enddo
  call alloc_2d(fx%G, sw_total, 100.0*fx%US%W_m2_to_QRZ_T) ; call alloc_2d(fx%G, no_sw)
  ip = fx%G%isc + 1 ; jp = fx%G%jsc + 1 ! A point that is turned into land below
  fx%G%mask2dT(ip,jp) = 0.0
  call set_opacity(optics, sw_total, no_sw, no_sw, no_sw, no_sw, fx%G, fx%GV, fx%US, CS, chl_2d=chl)
  fx%G%mask2dT(ip,jp) = 1.0

  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    c = chl(i,j)
    if ((i == ip) .and. (j == jp)) then
      call check_real(error, optics%opacity_band(1,i,j,2) * fx%US%m_to_Z, 10.0, thr=1.0e-12, &
                      more="land blue opacity is OPACITY_LAND_VALUE [m-1]")
      call check_real(error, optics%opacity_band(3,i,j,4) * fx%US%m_to_Z, 10.0, thr=1.0e-12, &
                      more="land NIR opacity is OPACITY_LAND_VALUE [m-1]")
      call check_real(error, optics%sw_pen_band(1,i,j), 0.0, thr=0.0, more="no penetrating flux over land")
    else
      call check_real(error, optics%opacity_band(1,i,j,1) * fx%US%m_to_Z, 0.0232 + 0.074 * c**0.674, thr=1.0e-12, &
                      more="Manizza blue opacity [m-1]")
      call check_real(error, optics%opacity_band(2,i,j,3) * fx%US%m_to_Z, 0.225 + 0.037 * c**0.629, thr=1.0e-12, &
                      more="Manizza red opacity [m-1]")
      call check_real(error, optics%opacity_band(3,i,j,5) * fx%US%m_to_Z, 2.86, thr=1.0e-12, &
                      more="Manizza near-infrared opacity [m-1]")
      ! The visible is 42% of the total, half of which is blue by default, and the rest is near-infrared.
      call check_real(error, optics%sw_pen_band(1,i,j) * fx%US%QRZ_T_to_W_m2, 21.0, thr=1.0e-10, &
                      more="blue flux, half of 42% of the total [W m-2]")
      call check_real(error, optics%sw_pen_band(2,i,j) * fx%US%QRZ_T_to_W_m2, 21.0, thr=1.0e-10, &
                      more="red flux, half of 42% of the total [W m-2]")
      call check_real(error, optics%sw_pen_band(3,i,j) * fx%US%QRZ_T_to_W_m2, 58.0, thr=1.0e-10, &
                      more="near-infrared flux is the remainder [W m-2]")
      sw_sum = sum(optics%sw_pen_band(:,i,j)) * fx%US%QRZ_T_to_W_m2
      call check_real(error, sw_sum, 100.0, thr=1.0e-10, more="Manizza bands sum to the total shortwave [W m-2]")
    endif
  enddo ; enddo
  ! Opacity increases with chlorophyll in the chlorophyll-dependent bands.
  call check(error, optics%opacity_band(1,fx%G%isc+3,fx%G%jsc,1) > optics%opacity_band(1,fx%G%isc,fx%G%jsc,1), &
             more="blue opacity increases with chlorophyll")
  call opacity_end(CS, optics)
  call test_fixture_end(fx)
end subroutine test_manizza_chl

!> With multi-band shortwave input, the visible flux is the sum of the direct and diffuse parts, and the near
!! infrared is split evenly between the bands beyond the second.  The default wavelength bands of the scheme
!! are visible 0-550 nm and 550-700 nm, and then equal divisions of 700-2800 nm.
subroutine test_manizza_multiband(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(opacity_CS) :: CS ! The opacity control structure
  type(optics_type) :: optics ! The optics
  real, pointer :: no_sw(:,:), vis_dir(:,:), vis_dif(:,:), nir_dir(:,:), nir_dif(:,:) ! Shortwave inputs
                                    ! [Q R Z T-1 ~> W m-2]
  real, allocatable :: chl(:,:,:) ! The chlorophyll concentration [mg m-3]
  integer :: i, j, k

  call test_fixture_init(fx, "opac_manizza4", [character(len=60) :: 'VAR_PEN_SW = True', &
      'OPACITY_SCHEME = "MANIZZA_05"', 'PEN_SW_NBANDS = 4', 'BLUE_FRAC_SW = 0.4'])
  call opacity_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS, optics)
  call check_real_array(error, optics%min_wavelength_band(:), [0.0, 550.0, 700.0, 1750.0], thr=1.0e-10, &
                        more="band lower wavelengths [nm]")
  call check_real_array(error, optics%max_wavelength_band(:), [550.0, 700.0, 1750.0, 2800.0], thr=1.0e-10, &
                        more="band upper wavelengths [nm]")
  call check(error, CS%chl_dep_bands, 2, more="chlorophyll dependent bands")
  call check_real(error, CS%opacity_coef(1,4) * fx%US%m_to_Z, 2.86, thr=1.0e-12, &
                  more="the fourth band has the properties of the third [m-1]")

  allocate(chl(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=0.3)
  call alloc_2d(fx%G, no_sw)
  call alloc_2d(fx%G, vis_dir, 30.0*fx%US%W_m2_to_QRZ_T) ; call alloc_2d(fx%G, vis_dif, 20.0*fx%US%W_m2_to_QRZ_T)
  call alloc_2d(fx%G, nir_dir, 25.0*fx%US%W_m2_to_QRZ_T) ; call alloc_2d(fx%G, nir_dif, 5.0*fx%US%W_m2_to_QRZ_T)
  call set_opacity(optics, no_sw, vis_dir, vis_dif, nir_dir, nir_dif, fx%G, fx%GV, fx%US, CS, chl_3d=chl)
  i = fx%G%isc ; j = fx%G%jsc
  call check_real_array(error, optics%sw_pen_band(:,i,j) * fx%US%QRZ_T_to_W_m2, [20.0, 30.0, 15.0, 15.0], &
                        thr=1.0e-10, more="blue (0.4 of 50), red, and two near-infrared bands (30 split) [W m-2]")
  do k=1,fx%GV%ke
    call check_real(error, optics%opacity_band(4,i,j,k) * fx%US%m_to_Z, 2.86, thr=1.0e-12, &
                    more="opacity of the fourth band [m-1]")
  enddo
  call opacity_end(CS, optics)
  call test_fixture_end(fx)
end subroutine test_manizza_multiband

!> The Morel (1988) scheme gives all bands the same opacity from the chlorophyll in each layer, but takes the
!! penetrating fraction from the surface layer only.  With only a total shortwave, half of it is visible.
subroutine test_morel_chl3d(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(opacity_CS) :: CS ! The opacity control structure
  type(optics_type) :: optics ! The optics
  real, pointer :: sw_total(:,:), no_sw(:,:), vis_dir(:,:), vis_dif(:,:) ! Shortwave inputs [Q R Z T-1 ~> W m-2]
  real, allocatable :: chl(:,:,:) ! The chlorophyll concentration [mg m-3]
  integer :: i, j, k, n

  call test_fixture_init(fx, "opac_morel", [character(len=60) :: 'VAR_PEN_SW = True', &
      'OPACITY_SCHEME = "MOREL_88"', 'PEN_SW_NBANDS = 2'])
  call opacity_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS, optics)
  allocate(chl(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=0.1)
  do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    chl(i,j,k) = chl_at(i, j, fx%G) * (1.0 + 0.5*real(k-1))
  enddo ; enddo ; enddo
  call alloc_2d(fx%G, sw_total, 200.0*fx%US%W_m2_to_QRZ_T) ; call alloc_2d(fx%G, no_sw)
  call set_opacity(optics, sw_total, no_sw, no_sw, no_sw, no_sw, fx%G, fx%GV, fx%US, CS, chl_3d=chl)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    do k=1,fx%GV%ke ; do n=1,2
      call check_real(error, optics%opacity_band(n,i,j,k) * fx%US%m_to_Z, morel_opacity_mks(chl(i,j,k)), &
                      thr=1.0e-12, rel=.true., more="Morel opacity of the chlorophyll in each layer [m-1]")
    enddo ; enddo
    do n=1,2
      call check_real(error, optics%sw_pen_band(n,i,j) * fx%US%QRZ_T_to_W_m2, &
                      0.5 * morel_frac(chl(i,j,1)) * 0.5 * 200.0, thr=1.0e-12, rel=.true., &
                      more="each of two bands gets half of the penetrating fraction of half the total [W m-2]")
    enddo
  enddo ; enddo
  ! With visible direct and diffuse fluxes the penetrating fraction applies to their sum.
  call alloc_2d(fx%G, vis_dir, 60.0*fx%US%W_m2_to_QRZ_T) ; call alloc_2d(fx%G, vis_dif, 40.0*fx%US%W_m2_to_QRZ_T)
  call set_opacity(optics, no_sw, vis_dir, vis_dif, no_sw, no_sw, fx%G, fx%GV, fx%US, CS, chl_2d=chl(:,:,1))
  i = fx%G%isc + 2 ; j = fx%G%jsc + 1
  call check_real(error, optics%sw_pen_band(1,i,j) * fx%US%QRZ_T_to_W_m2, 0.5 * morel_frac(chl(i,j,1)) * 100.0, &
                  thr=1.0e-12, rel=.true., more="penetrating flux from visible direct plus diffuse [W m-2]")
  call check_real(error, optics%opacity_band(2,i,j,4) * fx%US%m_to_Z, morel_opacity_mks(chl(i,j,1)), &
                  thr=1.0e-12, rel=.true., more="uniform chlorophyll gives the surface opacity at every depth [m-1]")
  call opacity_end(CS, optics)
  call test_fixture_end(fx)
end subroutine test_morel_chl3d

!> The Ohlmann (2003) scheme has two bands whose penetrating fractions and decay scales come from the lookup table,
!! and which are applied to the total shortwave (the sum of all four components if those are given instead).
subroutine test_ohlmann(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(opacity_CS) :: CS ! The opacity control structure
  type(optics_type) :: optics ! The optics
  real, pointer :: sw_total(:,:), no_sw(:,:), vis_dir(:,:), vis_dif(:,:), nir_dir(:,:), nir_dif(:,:) ! Shortwave
                                    ! inputs [Q R Z T-1 ~> W m-2]
  real, allocatable :: chl(:,:) ! The chlorophyll concentration [mg m-3]
  real :: A(2), B(2) ! The table coefficients [nondim] and decay scales [m-1] at a point
  integer :: i, j

  call test_fixture_init(fx, "opac_ohlmann", [character(len=60) :: 'VAR_PEN_SW = True', &
      'OPACITY_SCHEME = "OHLMANN_03"', 'PEN_SW_NBANDS = 2'])
  call opacity_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS, optics)
  call check(error, allocated(optics%a1_lut), more="the lookup table is built by opacity_init")
  call check_real(error, optics%dlog10chl, 4.0/400.0, thr=1.0e-14, more="table step")

  allocate(chl(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.1)
  call alloc_2d(fx%G, sw_total, 300.0*fx%US%W_m2_to_QRZ_T) ; call alloc_2d(fx%G, no_sw)
  call set_opacity(optics, sw_total, no_sw, no_sw, no_sw, no_sw, fx%G, fx%GV, fx%US, CS, chl_2d=chl)
  i = fx%G%isc ; j = fx%G%jsc
  ! At a table node (chlorophyll 0.1 mg m-3, Table 1a of Ohlmann 2003) the lookup is within 0.7% of the table
  ! (the nearest of table points that are half a step, 1.2% in chlorophyll, from the node).
  call check_real(error, optics%sw_pen_band(1,i,j) * fx%US%QRZ_T_to_W_m2 / 300.0, 0.4877, thr=7.0e-3, rel=.true., &
                  more="band 1 fraction at 0.1 mg m-3")
  call check_real(error, optics%sw_pen_band(2,i,j) * fx%US%QRZ_T_to_W_m2 / 300.0, 0.2703, thr=7.0e-3, rel=.true., &
                  more="band 2 fraction at 0.1 mg m-3")
  call check_real(error, optics%opacity_band(1,i,j,2) * fx%US%m_to_Z, 0.0532, thr=7.0e-3, rel=.true., &
                  more="band 1 decay scale at 0.1 mg m-3 [m-1]")
  call check_real(error, optics%opacity_band(2,i,j,5) * fx%US%m_to_Z, 0.4031, thr=7.0e-3, rel=.true., &
                  more="band 2 decay scale at 0.1 mg m-3 [m-1]")
  call check(error, sum(optics%sw_pen_band(:,i,j)) < 300.0*fx%US%W_m2_to_QRZ_T, &
             more="the Ohlmann bands do not exceed the total, the rest is absorbed at the surface")

  ! Different chlorophyll gives the looked-up values exactly, with the opacity in the layer's own chlorophyll.
  chl(i,j) = 2.0
  call set_opacity(optics, sw_total, no_sw, no_sw, no_sw, no_sw, fx%G, fx%GV, fx%US, CS, chl_2d=chl)
  A = lookup_ohlmann_swpen(2.0, optics) ; B = lookup_ohlmann_opacity(2.0, optics)
  call check_real_array(error, optics%sw_pen_band(:,i,j) * fx%US%QRZ_T_to_W_m2, 300.0*A, thr=1.0e-10, &
                        more="fluxes are the table fractions times the total [W m-2]")
  call check_real_array(error, optics%opacity_band(:,i,j,3) * fx%US%m_to_Z, B, thr=1.0e-12, &
                        more="opacities are the table decay scales [m-1]")
  call check(error, optics%opacity_band(2,i,j,3) > optics%opacity_band(1,i,j,3), &
             more="the second band is absorbed faster than the first")

  ! The total of the four shortwave components is used when they are given in place of a total.
  nullify(sw_total)
  call alloc_2d(fx%G, vis_dir, 100.0*fx%US%W_m2_to_QRZ_T) ; call alloc_2d(fx%G, vis_dif, 50.0*fx%US%W_m2_to_QRZ_T)
  call alloc_2d(fx%G, nir_dir, 100.0*fx%US%W_m2_to_QRZ_T) ; call alloc_2d(fx%G, nir_dif, 50.0*fx%US%W_m2_to_QRZ_T)
  call set_opacity(optics, sw_total, vis_dir, vis_dif, nir_dir, nir_dif, fx%G, fx%GV, fx%US, CS, chl_2d=chl)
  call check_real_array(error, optics%sw_pen_band(:,i,j) * fx%US%QRZ_T_to_W_m2, 300.0*A, thr=1.0e-10, &
                        more="fluxes from the four components sum as the total [W m-2]")
  ! No chlorophyll gives the first entries of the table, and land has no penetrating flux and the land opacity.
  chl(i+2,j) = 0.0
  fx%G%mask2dT(i+1,j) = 0.0
  call set_opacity(optics, sw_total, vis_dir, vis_dif, nir_dir, nir_dif, fx%G, fx%GV, fx%US, CS, chl_2d=chl)
  fx%G%mask2dT(i+1,j) = 1.0
  A = lookup_ohlmann_swpen(0.001, optics) ; B = lookup_ohlmann_opacity(0.001, optics)
  call check_real_array(error, optics%sw_pen_band(:,i+2,j) * fx%US%QRZ_T_to_W_m2, 300.0*A, thr=1.0e-10, &
                        more="fluxes with no chlorophyll are the first table entries [W m-2]")
  call check_real_array(error, optics%opacity_band(:,i+2,j,1) * fx%US%m_to_Z, B, thr=1.0e-12, &
                        more="opacities with no chlorophyll are the first table entries [m-1]")
  call check_real_array(error, optics%sw_pen_band(:,i+1,j), [0.0, 0.0], thr=0.0, more="no flux over land")
  call check_real_array(error, optics%opacity_band(:,i+1,j,2) * fx%US%m_to_Z, [10.0, 10.0], thr=1.0e-12, &
                        more="land opacity is OPACITY_LAND_VALUE [m-1]")
  call opacity_end(CS, optics)
  call test_fixture_end(fx)
end subroutine test_ohlmann

!> The defaults of the optics parameters, and the dependence of the minimum absorption thickness on the answer date.
subroutine test_defaults_answer_date(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(opacity_CS) :: CS ! The opacity control structure
  type(optics_type) :: optics ! The optics

  call test_fixture_init(fx, "opac_default", [character(len=60) :: 'PEN_SW_SCALE = 2.0'])
  call opacity_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS, optics)
  call check(error, optics%nbands, 1, more="default number of bands")
  call check(error, CS%var_pen_sw, .false., more="default is no variable penetration")
  call check_real(error, optics%PenSW_flux_absorb * fx%US%C_to_degC * fx%GV%H_to_m * fx%US%s_to_T, 2.5e-11, &
                  thr=1.0e-9, rel=.true., more="default PEN_SW_FLUX_ABSORB [degC m s-1]")
  call check_real(error, fx%GV%H_to_m / optics%PenSW_absorb_Invlen, 1.0, thr=1.0e-9, rel=.true., &
                  more="default absorption thickness is 1 m for current answers")
  call check_real(error, CS%pen_sw_scale * fx%US%Z_to_m, 2.0, thr=1.0e-13, more="PEN_SW_SCALE [m]")
  call check_real(error, CS%pen_sw_scale_2nd, 0.0, thr=0.0, more="single exponential has no second scale")
  call check_real(error, CS%sw_1st_exp_ratio, 1.0, thr=0.0, more="single exponential has all in the first")
  call opacity_end(CS, optics)
  call test_fixture_end(fx)

  call test_fixture_init(fx, "opac_old_date", [character(len=60) :: 'OPTICS_ANSWER_DATE = 20181231', &
      'PEN_SW_FLUX_ABSORB = 0.0', 'OPACITY_LAND_VALUE = 3.0'])
  call opacity_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS, optics)
  call check(error, optics%answer_date, 20181231, more="answer date is read")
  call check_real(error, fx%GV%H_to_m / optics%PenSW_absorb_Invlen, 0.001, thr=1.0e-9, rel=.true., &
                  more="old answers use a 1 mm absorption thickness")
  call check_real(error, optics%PenSW_flux_absorb, 0.0, thr=0.0, more="PEN_SW_FLUX_ABSORB can be zero")
  call check_real(error, CS%opacity_land_value * fx%US%m_to_Z, 3.0, thr=1.0e-13, more="land opacity [m-1]")
  call opacity_end(CS, optics)
  call test_fixture_end(fx)
end subroutine test_defaults_answer_date

!> extract_optics_slice returns the j-slice of the opacity and the surface flux, rescaled, and extract_optics_fields
!! returns the number of bands.
subroutine test_extract_slice(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(opacity_CS) :: CS ! The opacity control structure
  type(optics_type) :: optics ! The optics
  real, pointer :: sw_total(:,:), no_sw(:,:) ! Shortwave inputs [Q R Z T-1 ~> W m-2]
  real, allocatable :: chl(:,:) ! The chlorophyll concentration [mg m-3]
  real, allocatable :: opac(:,:,:), pen(:,:), spv(:,:,:) ! The slice of opacity [Z-1 ~> m-1], the slice of the
                                    ! penetrating flux [Q R Z T-1 ~> W m-2], and a specific volume [R-1 ~> m3 kg-1]
  integer :: nb, i, j, k, n, is, ie

  call test_fixture_init(fx, "opac_slice", [character(len=60) :: 'VAR_PEN_SW = True', &
      'OPACITY_SCHEME = "MANIZZA_05"', 'PEN_SW_NBANDS = 3'])
  call opacity_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS, optics)
  allocate(chl(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.2)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec ; chl(i,j) = chl_at(i, j, fx%G) ; enddo ; enddo
  call alloc_2d(fx%G, sw_total, 100.0*fx%US%W_m2_to_QRZ_T) ; call alloc_2d(fx%G, no_sw)
  call set_opacity(optics, sw_total, no_sw, no_sw, no_sw, no_sw, fx%G, fx%GV, fx%US, CS, chl_2d=chl)

  call extract_optics_fields(optics, nbands=nb)
  call check(error, nb, 3, more="extract_optics_fields number of bands")

  is = fx%G%isc ; ie = fx%G%iec ; j = fx%G%jsc + 2
  allocate(opac(3,fx%G%isd:fx%G%ied,fx%GV%ke), pen(3,fx%G%isd:fx%G%ied))
  allocate(spv(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,fx%GV%ke))
  opac(:,:,:) = -1.0 ; pen(:,:) = -1.0 ; spv(:,:,:) = (1.0 / 1025.0) * fx%US%R_to_kg_m3
  call extract_optics_slice(optics, j, fx%G, fx%GV, opacity=opac, penSW_top=pen)
  do k=1,fx%GV%ke ; do i=is,ie ; do n=1,3
    call check_real(error, opac(n,i,k), optics%opacity_band(n,i,j,k), thr=0.0, more="unscaled opacity slice")
  enddo ; enddo ; enddo
  do i=is,ie ; do n=1,3
    call check_real(error, pen(n,i), optics%sw_pen_band(n,i,j), thr=0.0, more="unscaled penetrating flux slice")
  enddo ; enddo
  call extract_optics_slice(optics, j, fx%G, fx%GV, opacity=opac, opacity_scale=0.5, penSW_top=pen, penSW_scale=4.0)
  call check_real(error, opac(2,is+1,3), 0.5 * optics%opacity_band(2,is+1,j,3), thr=1.0e-15, rel=.true., &
                  more="opacity slice is multiplied by opacity_scale")
  call check_real(error, pen(1,is+2), 4.0 * optics%sw_pen_band(1,is+2,j), thr=1.0e-15, rel=.true., &
                  more="penetrating flux slice is multiplied by penSW_scale")
  ! With a specific volume the opacity is converted from a distance to a mass basis.
  call extract_optics_slice(optics, j, fx%G, fx%GV, opacity=opac, opacity_scale=2.0, SpV_avg=spv)
  call check_real(error, opac(1,is+3,2), (2.0 * spv(is+3,j,2)) * optics%opacity_band(1,is+3,j,2), thr=1.0e-15, &
                  rel=.true., more="opacity slice is multiplied by the specific volume as well as the scale")
  ! Asking for nothing changes nothing.
  opac(:,:,:) = -1.0
  call extract_optics_slice(optics, j, fx%G, fx%GV)
  call check_real(error, opac(1,is,1), -1.0, thr=0.0, more="nothing is returned if nothing is requested")
  call opacity_end(CS, optics)
  call test_fixture_end(fx)
end subroutine test_extract_slice

!> opacity_end deallocates everything that opacity_init allocated.
subroutine test_opacity_end(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(opacity_CS) :: CS ! The opacity control structure
  type(optics_type) :: optics ! The optics

  call test_fixture_init(fx, "opac_end", [character(len=60) :: 'VAR_PEN_SW = True', &
      'OPACITY_SCHEME = "OHLMANN_03"', 'PEN_SW_NBANDS = 2'])
  call opacity_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS, optics)
  call check(error, allocated(optics%opacity_band) .and. allocated(optics%sw_pen_band) .and. &
             allocated(optics%a1_lut) .and. allocated(optics%min_wavelength_band), more="arrays set by opacity_init")
  call opacity_end(CS, optics)
  call check(error, .not.(allocated(optics%opacity_band) .or. allocated(optics%sw_pen_band) .or. &
             allocated(optics%a1_lut) .or. allocated(optics%a2_lut) .or. allocated(optics%b1_lut) .or. &
             allocated(optics%b2_lut) .or. allocated(optics%min_wavelength_band) .or. &
             allocated(optics%max_wavelength_band) .or. allocated(CS%id_opacity)), more="optics released")
  call test_fixture_end(fx)
end subroutine test_opacity_end

!> Set up optics for the column kernels with the given number of bands (1 or 2), and a thick-layer absorption of
!! the default kind.
subroutine init_kernel_optics(fx, name, nbands, extra, CS, optics)
  type(test_fixture_type), target, intent(inout) :: fx !< The model setup
  character(len=*),        intent(in)    :: name   !< The name of the test
  integer,                 intent(in)    :: nbands !< The number of bands of penetrating shortwave
  character(len=*),        intent(in)    :: extra  !< An additional parameter line
  type(opacity_CS),        intent(inout) :: CS     !< The opacity control structure
  type(optics_type),       intent(inout) :: optics !< The optics

  if (nbands == 2) then
    call test_fixture_init(fx, name, [character(len=60) :: 'EXP_OPACITY_SCHEME = "DOUBLE_EXP"', &
        'PEN_SW_SCALE = 10.0', 'PEN_SW_SCALE_2ND = 50.0', 'SW_1ST_EXP_RATIO = 0.5', 'PEN_SW_NBANDS = 2', extra])
  else
    call test_fixture_init(fx, name, [character(len=60) :: 'PEN_SW_SCALE = 10.0', 'PEN_SW_NBANDS = 1', extra])
  endif
  call opacity_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS, optics)
end subroutine init_kernel_optics

!> Apply absorbRemainingSW to a column of NZ_COL layers, the same at every i, with all inputs and outputs in MKS.
!! The temperatures start at zero and the heating in each layer is returned.
subroutine absorb_column(error, fx, optics, nsw, h_m, kappa, pen_in, hlim_m, adjust, absorb_all, T_out, pen_out, &
                         tke_out, dsv_dt_mks, eps_m, ksort, htot_m, Ttot_out)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  type(test_fixture_type), intent(in) :: fx        !< The model setup
  type(optics_type),       intent(in) :: optics    !< The optics
  integer,                 intent(in) :: nsw       !< The number of bands
  real,                    intent(in) :: h_m(NZ_COL) !< The layer thicknesses [m]
  real,                    intent(in) :: kappa(nsw) !< The opacity of each band [m-1]
  real,                    intent(in) :: pen_in(nsw) !< The surface flux in each band [degC m]
  real,                    intent(in) :: hlim_m    !< The water depth below which the flux is limited [m]
  logical,                 intent(in) :: adjust    !< If true, adjust the absorption profile
  logical,                 intent(in) :: absorb_all !< If true, absorb all of the shortwave
  real,                    intent(out) :: T_out(NZ_COL) !< The temperature change in each layer [degC]
  real,                    intent(out) :: pen_out(nsw) !< The shortwave that remains unabsorbed [degC m]
  real, optional,          intent(out) :: tke_out(NZ_COL) !< The turbulent kinetic energy change [J m-2]
  real, optional,          intent(in)  :: dsv_dt_mks !< The derivative of specific volume with temperature
                                                    !! [m3 kg-1 degC-1]
  real, optional,          intent(in)  :: eps_m(NZ_COL) !< Layer thicknesses that are not heated [m]
  integer, optional,       intent(in)  :: ksort(NZ_COL) !< The order in which layers are processed, where a
                                                    !! value of 0 means that the layer is skipped
  real, optional,          intent(in)  :: htot_m    !< The thickness of a mixed layer above the column [m]
  real, optional,          intent(out) :: Ttot_out  !< The heating of the mixed layer, integrated [degC m]
  ! Local variables
  real, allocatable :: h(:,:), op(:,:,:), T(:,:), pen(:,:), tke(:,:), dsv(:,:), eps(:,:) ! Column fields in
                       ! internal units
  real, allocatable :: htot(:), Ttot(:) ! The mixed layer thickness [H ~> m] and its heating [C H ~> degC m]
  integer, allocatable :: ks(:,:) ! The layer processing order
  integer :: i, k, n

  associate(G => fx%G, GV => fx%GV, US => fx%US)
    allocate(h(G%isd:G%ied,NZ_COL), T(G%isd:G%ied,NZ_COL), tke(G%isd:G%ied,NZ_COL), dsv(G%isd:G%ied,NZ_COL), &
             eps(G%isd:G%ied,NZ_COL), source=0.0)
    allocate(op(nsw,G%isd:G%ied,NZ_COL), pen(nsw,G%isd:G%ied))
    do k=1,NZ_COL ; h(:,k) = h_m(k) * GV%m_to_H ; enddo
    do n=1,nsw ; op(n,:,:) = kappa(n) * GV%H_to_m ; pen(n,:) = (pen_in(n) * US%degC_to_C) * GV%m_to_H ; enddo
    if (present(dsv_dt_mks)) dsv(:,:) = dsv_dt_mks * US%R_to_kg_m3 * US%C_to_degC
    if (present(eps_m)) then ; do k=1,NZ_COL ; eps(:,k) = eps_m(k) * GV%m_to_H ; enddo ; endif
    allocate(ks(G%isd:G%ied,NZ_COL), htot(G%isd:G%ied), Ttot(G%isd:G%ied))
    htot(:) = 0.0 ; Ttot(:) = 0.0
    if (present(htot_m)) htot(:) = htot_m * GV%m_to_H
    if (present(ksort)) then ; do k=1,NZ_COL ; ks(:,k) = ksort(k) ; enddo ; endif
    if (present(htot_m)) then
      call absorbRemainingSW(G, GV, US, h, op, nsw, optics, G%jsc, dt_s * US%s_to_T, hlim_m * GV%m_to_H, &
                             adjust, absorb_all, T, pen, htot=htot, Ttot=Ttot)
    elseif (present(ksort)) then
      call absorbRemainingSW(G, GV, US, h, op, nsw, optics, G%jsc, dt_s * US%s_to_T, hlim_m * GV%m_to_H, &
                             adjust, absorb_all, T, pen, ksort=ks)
    elseif (present(tke_out) .and. present(eps_m)) then
      call absorbRemainingSW(G, GV, US, h, op, nsw, optics, G%jsc, dt_s * US%s_to_T, hlim_m * GV%m_to_H, &
                             adjust, absorb_all, T, pen, eps=eps, TKE=tke, dSV_dT=dsv)
    elseif (present(tke_out)) then
      call absorbRemainingSW(G, GV, US, h, op, nsw, optics, G%jsc, dt_s * US%s_to_T, hlim_m * GV%m_to_H, &
                             adjust, absorb_all, T, pen, TKE=tke, dSV_dT=dsv)
    else
      call absorbRemainingSW(G, GV, US, h, op, nsw, optics, G%jsc, dt_s * US%s_to_T, hlim_m * GV%m_to_H, &
                             adjust, absorb_all, T, pen)
    endif
    ! The columns are independent, so any column is the same as the first.
    do i=G%isc,G%iec
      call check(error, all(T(i,:) == T(G%isc,:)), "absorb_column: column "//to_string(i)// &
                 " of the test differs from the first, but the kernel treats every i independently")
    enddo
    T_out(:) = T(G%isc,:) * US%C_to_degC
    pen_out(:) = (pen(:,G%isc) * US%C_to_degC) * GV%H_to_m
    if (present(Ttot_out)) Ttot_out = (Ttot(G%isc) * US%C_to_degC) * GV%H_to_m
    if (present(tke_out)) tke_out(:) = tke(G%isc,:) * (US%R_to_kg_m3 * US%Z_to_m**3 * US%s_to_T**2)
  end associate
end subroutine absorb_column

!> The expected heating in layer k [degC] for exponentially decaying shortwave in bands of opacity kappa [m-1],
!! with surface fluxes pen_in [degC m], is the loss of flux across the layer divided by its thickness.
subroutine exp_heating(h_m, kappa, pen_in, T_exp, pen_exp)
  real, intent(in)  :: h_m(NZ_COL)  !< The layer thicknesses [m]
  real, intent(in)  :: kappa(:)     !< The opacity of each band [m-1]
  real, intent(in)  :: pen_in(:)    !< The surface flux in each band [degC m]
  real, intent(out) :: T_exp(NZ_COL) !< The expected heating of each layer [degC]
  real, intent(out) :: pen_exp(size(kappa)) !< The expected flux out of the bottom in each band [degC m]
  real :: z_top, z_bot ! The depth of the top and bottom of a layer [m]
  integer :: k, n

  T_exp(:) = 0.0 ; z_bot = 0.0
  do k=1,NZ_COL
    z_top = z_bot ; z_bot = z_top + h_m(k)
    do n=1,size(kappa)
      T_exp(k) = T_exp(k) + pen_in(n) * (exp(-kappa(n)*z_top) - exp(-kappa(n)*z_bot)) / h_m(k)
    enddo
  enddo
  do n=1,size(kappa) ; pen_exp(n) = pen_in(n) * exp(-kappa(n)*z_bot) ; enddo
end subroutine exp_heating

!> With one band of shortwave, the heating of each layer is the flux absorbed in it, and the flux that leaves the
!! bottom is P exp(-kappa H).  Heat is conserved: the heat content change plus the flux out equals the input.
subroutine test_absorb_exponential(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(opacity_CS) :: CS ! The opacity control structure
  type(optics_type) :: optics ! The optics
  real, parameter :: h_m(NZ_COL) = [5.0, 10.0, 10.0, 15.0, 20.0] ! Layer thicknesses [m]
  real :: T(NZ_COL), pen_out(1), T_exp(NZ_COL), pen_exp(1) ! Heating [degC] and flux out [degC m]
  integer :: k

  call init_kernel_optics(fx, "opac_abs1", 1, 'OPACITY_LAND_VALUE = 10.0', CS, optics)
  call absorb_column(error, fx, optics, 1, h_m, [0.08], [0.5], 1.0e-3, .false., .false., T, pen_out)
  call exp_heating(h_m, [0.08], [0.5], T_exp, pen_exp)
  do k=1,NZ_COL
    call check_real(error, T(k), T_exp(k), thr=1.0e-12, more="heating of each layer [degC]")
  enddo
  call check_real(error, pen_out(1), pen_exp(1), thr=1.0e-12, more="flux out of the bottom [degC m]")
  call check_real(error, sum(T * h_m) + pen_out(1), 0.5, thr=1.0e-12, &
                  more="heat content change plus the flux out equals the incoming flux [degC m]")
  call check(error, all(T(2:NZ_COL) < T(1:NZ_COL-1)), more="heating decreases with depth in equal-opacity layers")
  call opacity_end(CS, optics)
  call test_fixture_end(fx)
end subroutine test_absorb_exponential

!> With two bands the heating is the sum of the heating by each band.
subroutine test_absorb_two_bands(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(opacity_CS) :: CS ! The opacity control structure
  type(optics_type) :: optics ! The optics
  real, parameter :: h_m(NZ_COL) = [5.0, 10.0, 10.0, 15.0, 20.0] ! Layer thicknesses [m]
  real :: T(NZ_COL), pen_out(2), T_exp(NZ_COL), pen_exp(2) ! Heating [degC] and flux out [degC m]
  real :: Tb(NZ_COL), pb(1) ! The heating from a single band [degC] and its flux out [degC m]
  integer :: k

  call init_kernel_optics(fx, "opac_abs2", 2, 'PEN_SW_FLUX_ABSORB = 0.0', CS, optics)
  call absorb_column(error, fx, optics, 2, h_m, [0.5, 0.02], [0.3, 0.2], 1.0e-3, .false., .false., T, pen_out)
  call exp_heating(h_m, [0.5, 0.02], [0.3, 0.2], T_exp, pen_exp)
  do k=1,NZ_COL
    call check_real(error, T(k), T_exp(k), thr=1.0e-12, more="two-band heating of each layer [degC]")
  enddo
  call check_real_array(error, pen_out, pen_exp, thr=1.0e-12, more="two-band flux out of the bottom [degC m]")
  call check_real(error, sum(T * h_m) + sum(pen_out), 0.5, thr=1.0e-12, &
                  more="two-band heat content change plus flux out equals the incoming flux [degC m]")
  ! The strongly absorbed band is almost completely absorbed in the column, so the flux out is nearly all the
  ! weak band: 0.2 exp(-0.02 * 60) = 0.0602.
  call check_real(error, pen_out(2), 0.2*exp(-1.2), thr=1.0e-12, more="weak band flux out of the bottom [degC m]")
  call check(error, pen_out(1) < 1.0e-4*pen_out(2), more="strong band is absorbed within the column")
  ! Superposition: the first band alone gives the same heating as in the two-band column.
  call absorb_column(error, fx, optics, 1, h_m, [0.5], [0.3], 1.0e-3, .false., .false., Tb, pb)
  call check_real(error, T(1) - Tb(1), 0.2*(1.0 - exp(-0.02*5.0))/5.0, thr=1.0e-12, &
                  more="the second band adds its own absorption in the top layer [degC]")
  call opacity_end(CS, optics)
  call test_fixture_end(fx)
end subroutine test_absorb_two_bands

!> With no shortwave, the temperatures and the flux are unchanged.
subroutine test_absorb_zero(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(opacity_CS) :: CS ! The opacity control structure
  type(optics_type) :: optics ! The optics
  real, parameter :: h_m(NZ_COL) = [5.0, 10.0, 10.0, 15.0, 20.0] ! Layer thicknesses [m]
  real :: T(NZ_COL), pen_out(1) ! Heating [degC] and flux out [degC m]

  call init_kernel_optics(fx, "opac_abs0", 1, 'OPACITY_LAND_VALUE = 10.0', CS, optics)
  call absorb_column(error, fx, optics, 1, h_m, [0.1], [0.0], 1.0e-3, .true., .true., T, pen_out)
  call check_real_array(error, T, [0.0, 0.0, 0.0, 0.0, 0.0], thr=0.0, more="no heating with no shortwave [degC]")
  call check_real(error, pen_out(1), 0.0, thr=0.0, more="no flux out with no shortwave [degC m]")
  call opacity_end(CS, optics)
  call test_fixture_end(fx)
end subroutine test_absorb_zero

!> A shorter e-folding scale puts more of the heat in the top layer and less out of the bottom.
subroutine test_absorb_short_scale(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(opacity_CS) :: CS ! The opacity control structure
  type(optics_type) :: optics ! The optics
  real, parameter :: h_m(NZ_COL) = [10.0, 10.0, 10.0, 10.0, 10.0] ! Layer thicknesses [m]
  real :: T_short(NZ_COL), T_long(NZ_COL), p_short(1), p_long(1) ! Heating [degC] and flux out [degC m]

  call init_kernel_optics(fx, "opac_abs_scale", 1, 'OPACITY_LAND_VALUE = 10.0', CS, optics)
  call absorb_column(error, fx, optics, 1, h_m, [1.0], [1.0], 1.0e-3, .false., .false., T_short, p_short)
  call absorb_column(error, fx, optics, 1, h_m, [0.01], [1.0], 1.0e-3, .false., .false., T_long, p_long)
  ! An opacity of 1 m-1 over a 10 m layer is an optical depth of 10, which leaves exp(-10) of the flux.
  call check_real(error, T_short(1), (1.0 - exp(-10.0)) / 10.0, thr=1.0e-12, rel=.true., &
                  more="top layer absorbs all of a short-scale flux, flux/thickness [degC]")
  call check(error, T_short(1) > T_long(1), more="the short scale heats the top layer more")
  call check(error, p_short(1) < p_long(1), more="the short scale leaves less flux at the bottom")
  call check(error, all(T_short(2:NZ_COL) < 1.0e-3 * T_short(1)), more="the short scale heats the deeper layers little")
  call check(error, all(T_long(2:NZ_COL) < T_long(1:NZ_COL-1)), more="the long scale also heats the top the most")
  call opacity_end(CS, optics)
  call test_fixture_end(fx)
end subroutine test_absorb_short_scale

!> With absorbAllSW the flux that reaches the bottom is spread through the column when the water is deep enough, and
!! otherwise only the part for which there is enough water is absorbed.  Heat is conserved either way.
subroutine test_absorb_all(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(opacity_CS) :: CS ! The opacity control structure
  type(optics_type) :: optics ! The optics
  real, parameter :: h_m(NZ_COL) = [10.0, 10.0, 10.0, 10.0, 10.0] ! Layer thicknesses [m]
  real :: T(NZ_COL), pen_out(1), T_exp(NZ_COL), pen_exp(1), T_plain(NZ_COL), p_plain(1) ! Heating [degC] and
                                    ! flux out [degC m]
  integer :: k

  call init_kernel_optics(fx, "opac_abs_all", 1, 'OPACITY_LAND_VALUE = 10.0', CS, optics)
  call exp_heating(h_m, [0.1], [1.0], T_exp, pen_exp)
  call absorb_column(error, fx, optics, 1, h_m, [0.1], [1.0], 1.0e-3, .false., .false., T_plain, p_plain)
  ! In deep water everything is absorbed, and the remainder is spread evenly over the 50 m of the column.
  call absorb_column(error, fx, optics, 1, h_m, [0.1], [1.0], 1.0e-3, .false., .true., T, pen_out)
  call check_real(error, pen_out(1), 0.0, thr=1.0e-14, more="all shortwave is absorbed in deep water [degC m]")
  do k=1,NZ_COL
    call check_real(error, T(k) - T_plain(k), p_plain(1) / 50.0, thr=1.0e-13, &
                    more="the flux from the bottom is spread over the column [degC]")
  enddo
  call check_real(error, sum(T * h_m), 1.0, thr=1.0e-12, more="all of the incoming flux heats the column [degC m]")

  ! If the water is shallower than H_limit_fluxes only a fraction h/H_limit of the remainder is absorbed.
  call absorb_column(error, fx, optics, 1, h_m, [0.1], [1.0], 100.0, .false., .true., T, pen_out)
  call check_real(error, pen_out(1), 0.5 * p_plain(1), thr=1.0e-13, &
                  more="half of the remainder is left over when the water is half the limiting depth [degC m]")
  call check_real(error, sum(T * h_m) + pen_out(1), 1.0, thr=1.0e-12, &
                  more="heat is conserved when the flux is limited in thin water [degC m]")
  do k=1,NZ_COL
    call check_real(error, T(k) - T_plain(k), 0.5 * p_plain(1) / 50.0, thr=1.0e-13, &
                    more="half of the remainder is spread through thin water [degC]")
  enddo
  call opacity_end(CS, optics)
  call test_fixture_end(fx)
end subroutine test_absorb_all

!> With adjustAbsorptionProfile part of the heating is applied to the layers above that where it is absorbed, so
!! that the mean depth of the heating is preserved.  This moves heat upward but does not change the total.
subroutine test_absorb_adjust(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(opacity_CS) :: CS ! The opacity control structure
  type(optics_type) :: optics ! The optics
  real, parameter :: h_m(NZ_COL) = [10.0, 10.0, 10.0, 10.0, 10.0] ! Layer thicknesses [m]
  real :: T(NZ_COL), pen_out(1), T_plain(NZ_COL), p_plain(1) ! Heating [degC] and flux out [degC m]

  call init_kernel_optics(fx, "opac_abs_adj", 1, 'OPACITY_LAND_VALUE = 10.0', CS, optics)
  call absorb_column(error, fx, optics, 1, h_m, [0.1], [1.0], 1.0e-3, .false., .true., T_plain, p_plain)
  call absorb_column(error, fx, optics, 1, h_m, [0.1], [1.0], 1.0e-3, .true., .true., T, pen_out)
  call check_real(error, sum(T * h_m), 1.0, thr=1.0e-12, more="adjusting the profile conserves heat [degC m]")
  call check_real(error, pen_out(1), 0.0, thr=1.0e-14, more="no flux is left in deep water [degC m]")
  call check(error, T(1) > T_plain(1), more="the top layer receives the heat moved up from below")
  call check(error, T(5) < T_plain(5), more="the bottom layer is heated less after moving heat upward")
  call check(error, any(abs(T - T_plain) > 1.0e-6), more="adjusting the profile changes the heating")
  call check(error, sum(T(1:2) * h_m(1:2)) > sum(T_plain(1:2) * h_m(1:2)), &
             more="more heat is in the upper layers after adjusting the profile")
  ! Without absorbAllSW the adjustment is still applied to the absorbed heat.
  call absorb_column(error, fx, optics, 1, h_m, [0.1], [1.0], 1.0e-3, .true., .false., T, pen_out)
  call check_real(error, sum(T * h_m) + pen_out(1), 1.0, thr=1.0e-12, &
                  more="adjusting the profile without absorbing all shortwave conserves heat [degC m]")
  ! Very weak absorption uses a series expansion for the part of the heating that is moved upward.
  call absorb_column(error, fx, optics, 1, h_m, [5.0e-7], [1.0], 1.0e-3, .true., .false., T, pen_out)
  call check_real(error, sum(T * h_m) + pen_out(1), 1.0, thr=1.0e-12, &
                  more="adjusting a weakly absorbed profile conserves heat [degC m]")
  call check_real(error, T(2) * h_m(2) + T(3) * h_m(3) + T(1) * h_m(1) + T(4) * h_m(4) + T(5) * h_m(5), &
                  1.0 - exp(-5.0e-7*50.0), thr=1.0e-12, more="the heat absorbed is the flux lost [degC m]")
  ! A thin top layer with a thick layer below, where the heat moved upward is limited by the thickness above.
  call absorb_column(error, fx, optics, 1, [0.5, 10.0, 10.0, 15.0, 14.5], [0.1], [1.0], 1.0e-3, .true., &
                     .true., T, pen_out)
  call check_real(error, sum(T * [0.5, 10.0, 10.0, 15.0, 14.5]), 1.0, thr=1.0e-12, &
                  more="adjusting with a thin top layer conserves heat [degC m]")
  call check(error, all(T > 0.0), more="every layer is heated")
  call opacity_end(CS, optics)
  call test_fixture_end(fx)
end subroutine test_absorb_adjust

!> The turbulent kinetic energy sink from heating a layer exponentially is, per unit heat absorbed,
!! -dSV_dT g rho0^2 (h/2) (od (1 + e) - 2 (1 - e)) / (od (1 - e)), for optical depth od and e = exp(-od), which is
!! what is required to mix the heating through the layer from where it is absorbed.  The expression is evaluated by
!! a series for od below 0.01, and the two forms agree.  Layers with eps do not get heated if they are thin.
subroutine test_absorb_tke(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(opacity_CS) :: CS ! The opacity control structure
  type(optics_type) :: optics ! The optics
  real, parameter :: h_m(NZ_COL) = [10.0, 10.0, 10.0, 10.0, 10.0] ! Layer thicknesses [m]
  real, parameter :: eps_m(NZ_COL) = [0.0, 0.0, 0.0, 0.0, 8.0] ! Thicknesses that are not heated [m]
  real :: T(NZ_COL), pen_out(1), T0(NZ_COL), p0(1) ! Heating [degC] and flux out [degC m]
  real :: tke(NZ_COL), tke_new(NZ_COL) ! The change in turbulent kinetic energy [J m-2]
  real :: kappa, dsv, g_Hconv2, heat, od, e, z_top ! Test values
  integer :: k, pass

  call init_kernel_optics(fx, "opac_abs_tke", 1, 'OPACITY_LAND_VALUE = 10.0', CS, optics)
  call check(error, fx%GV%Boussinesq, more="the expected values in this test are for a Boussinesq model")
  dsv = 2.0e-4 ! The derivative of specific volume with temperature [m3 kg-1 degC-1]
  ! The product of g_Earth and the square of the conversion from thickness to mass per unit area [kg2 m-5 s-2]
  g_Hconv2 = (fx%GV%g_Earth_Z_T2 * fx%US%Z_to_m * fx%US%s_to_T**2) * (fx%GV%Rho0 * fx%US%R_to_kg_m3)**2
  do pass=1,2
    if (pass == 1) then ; kappa = 0.05 ; else ; kappa = 5.0e-4 ; endif ! Optical depths of 0.5 and 0.005 per layer
    call absorb_column(error, fx, optics, 1, h_m, [kappa], [1.0], 1.0e-3, .false., .false., T, pen_out, tke, dsv)
    z_top = 0.0
    do k=1,NZ_COL
      od = kappa * h_m(k) ; e = exp(-od)
      heat = exp(-kappa*z_top) * (1.0 - e)
      call check_real(error, tke(k), -heat * dsv * (0.5*h_m(k)*g_Hconv2) * &
                      (od*(1.0+e) - 2.0*(1.0-e)) / (od*(1.0-e)), thr=1.0e-6, rel=.true., &
                      more="TKE sink for the heating of a layer [J m-2]")
      z_top = z_top + h_m(k)
    enddo
    call check(error, all(tke < 0.0), more="heating with positive dSV_dT removes TKE")
  enddo
  ! With no change of specific volume with temperature the TKE does not change.
  call absorb_column(error, fx, optics, 1, h_m, [0.05], [1.0], 1.0e-3, .false., .false., T, pen_out, tke, 0.0)
  call check_real_array(error, tke, [0.0, 0.0, 0.0, 0.0, 0.0], thr=0.0, more="no TKE change if dSV_dT is zero")
  ! A bottom layer with eps = 8 m of its 10 m is thick enough to heat only if h > 1.5 eps, which it is not.
  call absorb_column(error, fx, optics, 1, h_m, [0.05], [1.0], 1.0e-3, .false., .false., T0, p0)
  call absorb_column(error, fx, optics, 1, h_m, [0.05], [1.0], 1.0e-3, .false., .false., T, pen_out, tke, dsv, eps_m)
  call check_real(error, T(5), 0.0, thr=0.0, more="a layer thinner than 1.5 eps is not heated [degC]")
  call check_real(error, T(4), T0(4), thr=0.0, more="other layers are heated as before [degC]")
  call check_real(error, pen_out(1), exp(-0.05*40.0), thr=1.0e-12, &
                  more="the flux passes through the unheated layer and out of the bottom [degC m]")
  call check_real(error, tke(5), 0.0, thr=0.0, more="no TKE change in the unheated layer")
  call absorb_column(error, fx, optics, 1, h_m, [0.05], [1.0], 1.0e-3, .false., .false., T, pen_out, tke_new, dsv)
  call opacity_end(CS, optics)
  call test_fixture_end(fx)

  ! The old answers order the arithmetic differently, and so agree to rounding.
  call init_kernel_optics(fx, "opac_abs_tke_old", 1, 'OPTICS_ANSWER_DATE = 20181231', CS, optics)
  call absorb_column(error, fx, optics, 1, h_m, [0.05], [1.0], 1.0e-3, .false., .false., T, pen_out, tke, dsv)
  call check_real_array(error, tke, tke_new, thr=1.0e-12 * abs(tke_new(1)), &
                        more="TKE sink with the old answer date agrees with the new to rounding [J m-2]")
  call opacity_end(CS, optics)
  call test_fixture_end(fx)
end subroutine test_absorb_tke

!> The column of net penetrating flux from sumSWoverBands is the incident flux summed over the bands and
!! P exp(-kappa z) at the depth of an interface z, decaying monotonically.
subroutine test_sum_bands(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(opacity_CS) :: CS ! The opacity control structure
  type(optics_type) :: optics ! The optics
  real, parameter :: h_m(NZ_COL) = [5.0, 10.0, 10.0, 15.0, 20.0] ! Layer thicknesses [m]
  real, pointer :: sw_total(:,:), no_sw(:,:) ! Shortwave inputs [Q R Z T-1 ~> W m-2]
  real, allocatable :: h(:,:), dz(:,:), ipen(:,:), net(:,:) ! Column fields in internal units
  real :: z, exp_net ! The depth [m] and the expected net flux [degC m]
  integer :: i, k, is, ie, j

  call init_kernel_optics(fx, "opac_sum", 2, 'PEN_SW_FLUX_ABSORB = 0.0', CS, optics)
  call alloc_2d(fx%G, sw_total, 100.0*fx%US%W_m2_to_QRZ_T) ; call alloc_2d(fx%G, no_sw)
  call set_opacity(optics, sw_total, no_sw, no_sw, no_sw, no_sw, fx%G, fx%GV, fx%US, CS)
  is = fx%G%isc ; ie = fx%G%iec ; j = fx%G%jsc
  allocate(h(fx%G%isd:fx%G%ied,NZ_COL), dz(fx%G%isd:fx%G%ied,NZ_COL), net(fx%G%isd:fx%G%ied,NZ_COL+1), source=0.0)
  allocate(ipen(2,fx%G%isd:fx%G%ied))
  do k=1,NZ_COL ; h(:,k) = h_m(k) * fx%GV%m_to_H ; dz(:,k) = h_m(k) * fx%US%m_to_Z ; enddo
  ipen(1,:) = 0.5 * 0.4 * fx%US%degC_to_C * fx%GV%m_to_H ! Half of the 0.4 degC m of surface heating in the first band
  ipen(2,:) = 0.5 * 0.4 * fx%US%degC_to_C * fx%GV%m_to_H
  call sumSWoverBands(fx%G, fx%GV, fx%US, h, dz, 2, optics, j, dt_s * fx%US%s_to_T, 1.0e-3 * fx%GV%m_to_H, &
                      .false., ipen, net)
  z = 0.0
  do k=1,NZ_COL+1
    exp_net = 0.2 * exp(-0.1*z) + 0.2 * exp(-0.02*z)
    do i=is,ie
      call check_real(error, (net(i,k) * fx%US%C_to_degC) * fx%GV%H_to_m, exp_net, thr=1.0e-12, &
                      more="net penetrating flux at an interface [degC m]")
    enddo
    if (k <= NZ_COL) z = z + h_m(k)
  enddo
  do k=1,NZ_COL
    call check(error, net(is,k+1) < net(is,k), more="net flux decays with depth")
  enddo
  ! With absorbAllSW the reported profile is unchanged, as the bottom flux is only removed afterwards.
  call sumSWoverBands(fx%G, fx%GV, fx%US, h, dz, 2, optics, j, dt_s * fx%US%s_to_T, 1.0e-3 * fx%GV%m_to_H, &
                      .true., ipen, net)
  call check_real(error, (net(is,NZ_COL+1) * fx%US%C_to_degC) * fx%GV%H_to_m, 0.2*exp(-6.0) + 0.2*exp(-1.2), &
                  thr=1.0e-12, more="the net flux out of the bottom is not changed by absorbAllSW [degC m]")
  ! The same holds when the water is thinner than the limiting depth, for which the remainder is partly absorbed.
  call sumSWoverBands(fx%G, fx%GV, fx%US, h, dz, 2, optics, j, dt_s * fx%US%s_to_T, 100.0 * fx%GV%m_to_H, &
                      .true., ipen, net)
  call check_real(error, (net(is,NZ_COL+1) * fx%US%C_to_degC) * fx%GV%H_to_m, 0.2*exp(-6.0) + 0.2*exp(-1.2), &
                  thr=1.0e-12, more="the net flux out of the bottom is not changed in thin water [degC m]")
  ! With no bands there is no flux.
  net(:,:) = 3.0
  call sumSWoverBands(fx%G, fx%GV, fx%US, h, dz, 0, optics, j, dt_s * fx%US%s_to_T, 1.0e-3 * fx%GV%m_to_H, &
                      .false., ipen(1:1,:), net)
  call check_real(error, net(is,3), 0.0, thr=0.0, more="no flux with no bands")
  call opacity_end(CS, optics)
  call test_fixture_end(fx)
end subroutine test_sum_bands

!> The profile of net flux from sumSWoverBands gives the heating of each layer absorbRemainingSW applies:
!! the flux lost across each layer, divided by its thickness.  The opacity is the one that set_opacity found from
!! chlorophyll with the Morel scheme, so this also checks the consistency of the units of the opacity.
subroutine test_sum_vs_absorb(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(opacity_CS) :: CS ! The opacity control structure
  type(optics_type) :: optics ! The optics
  real, parameter :: h_m(NZ_COL) = [2.0, 4.0, 8.0, 16.0, 32.0] ! Layer thicknesses [m]
  real, pointer :: sw_total(:,:), no_sw(:,:) ! Shortwave inputs [Q R Z T-1 ~> W m-2]
  real, allocatable :: chl(:,:), h(:,:), dz(:,:), ipen(:,:), net(:,:), op_H(:,:,:), T(:,:), pen(:,:) ! Fields
  real, allocatable :: opac(:,:,:), ptop(:,:) ! A slice of opacity [Z-1 ~> m-1] and surface flux [Q R Z T-1 ~> W m-2]
  real :: chl_pt ! The chlorophyll concentration at the point being checked [mg m-3]
  real :: dT_flux ! The heating of a layer from the flux profile [degC]
  integer :: i, j, k, is, ie

  call test_fixture_init(fx, "opac_sum_abs2", [character(len=60) :: 'VAR_PEN_SW = True', &
      'OPACITY_SCHEME = "MOREL_88"', 'PEN_SW_NBANDS = 2', 'PEN_SW_FLUX_ABSORB = 0.0'])
  call opacity_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS, optics)
  is = fx%G%isc ; ie = fx%G%iec ; j = fx%G%jsc + 1
  allocate(chl(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.5)
  do i=is,ie ; chl(i,j) = chl_at(i, j, fx%G) ; enddo
  call alloc_2d(fx%G, sw_total, 400.0*fx%US%W_m2_to_QRZ_T) ; call alloc_2d(fx%G, no_sw)
  call set_opacity(optics, sw_total, no_sw, no_sw, no_sw, no_sw, fx%G, fx%GV, fx%US, CS, chl_2d=chl)

  allocate(opac(2,fx%G%isd:fx%G%ied,fx%GV%ke), ptop(2,fx%G%isd:fx%G%ied))
  call extract_optics_slice(optics, j, fx%G, fx%GV, opacity=opac, penSW_top=ptop)
  allocate(h(fx%G%isd:fx%G%ied,NZ_COL), dz(fx%G%isd:fx%G%ied,NZ_COL), net(fx%G%isd:fx%G%ied,NZ_COL+1), &
           op_H(2,fx%G%isd:fx%G%ied,NZ_COL), T(fx%G%isd:fx%G%ied,NZ_COL), source=0.0)
  allocate(ipen(2,fx%G%isd:fx%G%ied), pen(2,fx%G%isd:fx%G%ied))
  do k=1,NZ_COL ; h(:,k) = h_m(k) * fx%GV%m_to_H ; dz(:,k) = h_m(k) * fx%US%m_to_Z ; enddo
  ! The surface flux in W m-2 is converted to a heat flux in degC m by an arbitrary scale factor (1e-6),
  ! as both kernels use the same flux.
  do i=is,ie
    ipen(:,i) = ptop(:,i) * (fx%US%QRZ_T_to_W_m2 * 1.0e-6 * fx%US%degC_to_C * fx%GV%m_to_H)
    ! The opacity in per distance units of the thickness, as for a Boussinesq model
    op_H(:,i,:) = opac(:,i,:) * fx%GV%H_to_Z
  enddo
  pen(:,:) = ipen(:,:)
  call sumSWoverBands(fx%G, fx%GV, fx%US, h, dz, 2, optics, j, dt_s * fx%US%s_to_T, 1.0e-3 * fx%GV%m_to_H, &
                      .false., ipen, net)
  call absorbRemainingSW(fx%G, fx%GV, fx%US, h, op_H(:,:,:), 2, optics, j, dt_s * fx%US%s_to_T, &
                         1.0e-3 * fx%GV%m_to_H, .false., .false., T, pen)
  chl_pt = chl(is,j)
  call check_real(error, (net(is,1) * fx%US%C_to_degC) * fx%GV%H_to_m, &
                  morel_frac(chl_pt) * 0.5 * 400.0 * 1.0e-6, thr=1.0e-12, rel=.true., &
                  more="surface net flux is the Morel penetrating fraction of half the total, scaled [degC m]")
  do k=1,NZ_COL
    dT_flux = ((net(is,k) - net(is,k+1)) * fx%US%C_to_degC) / h_m(k) * fx%GV%H_to_m
    call check_real(error, T(is,k) * fx%US%C_to_degC, dT_flux, thr=1.0e-10, rel=.true., &
                    more="heating from absorbRemainingSW equals the flux divergence from sumSWoverBands [degC]")
  enddo
  call check_real(error, ((pen(1,is) + pen(2,is)) - net(is,NZ_COL+1)) * fx%US%C_to_degC * fx%GV%H_to_m, 0.0, &
                  thr=1.0e-12 * (net(is,1) * fx%US%C_to_degC * fx%GV%H_to_m), &
                  more="flux out of the bottom is the same in the two kernels [degC m]")
  call check_real(error, morel_opacity_mks(chl_pt), opac(1,is,1) * fx%US%m_to_Z, thr=1.0e-12, rel=.true., &
                  more="slice opacity is the Morel opacity [m-1]")
  call opacity_end(CS, optics)
  call test_fixture_end(fx)
end subroutine test_sum_vs_absorb

!> Weak shortwave fluxes that would not heat anything much are absorbed within the layer instead of penetrating
!! further.  With the original answers a flux below PEN_SW_FLUX_ABSORB * dt is absorbed in the first layer (with a
!! 1 mm absorption thickness), but more recent answers absorb the flux over PEN_SW_ABSORB_MINTHICK = 1 m, so that
!! some of it continues to the layer below.  The flux 2.6e-7 degC m has an optical depth of 2.66 in the first
!! layer, leaving 7% of it, which is less than the limit PEN_SW_FLUX_ABSORB * dt = 2.5e-8 degC m.
subroutine test_absorb_weak(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(opacity_CS) :: CS ! The opacity control structure
  type(optics_type) :: optics ! The optics
  real, parameter :: h_m(NZ_COL) = [10.0, 10.0, 10.0, 10.0, 10.0] ! Layer thicknesses [m]
  real, parameter :: P = 2.6e-7 ! The surface flux [degC m]
  real :: kappa ! The opacity [m-1]
  real :: T(NZ_COL), pen_out(1) ! Heating [degC] and flux out [degC m]

  kappa = -log(0.07) / 10.0
  call init_kernel_optics(fx, "opac_weak_old", 1, 'OPTICS_ANSWER_DATE = 20181231', CS, optics)
  call absorb_column(error, fx, optics, 1, h_m, [kappa], [P], 1.0e-3, .false., .false., T, pen_out)
  call check_real(error, T(1), P / 10.0, thr=1.0e-6, rel=.true., more="old answers absorb the weak flux in layer 1")
  call check_real_array(error, T(2:NZ_COL), [0.0, 0.0, 0.0, 0.0], thr=0.0, more="old answers heat nothing below")
  call check_real(error, pen_out(1), 0.0, thr=0.0, more="old answers leave no flux [degC m]")
  call opacity_end(CS, optics)
  call test_fixture_end(fx)

  call init_kernel_optics(fx, "opac_weak_new", 1, 'OPTICS_ANSWER_DATE = 20240101', CS, optics)
  call absorb_column(error, fx, optics, 1, h_m, [kappa], [P], 1.0e-3, .false., .false., T, pen_out)
  ! The flux that is absorbed in layer 1 is P less what remains, which is P - 2.5e-8 * 10 m / 1 m = 1e-8 degC m,
  ! and then that remainder, being less than the 2.5e-7 that is absorbed over 1 m, heats layer 2.
  call check_real(error, T(1), (P - 1.0e-8) / 10.0, thr=1.0e-6, rel=.true., &
                  more="newer answers absorb only part of the weak flux in layer 1 [degC]")
  call check_real(error, T(2), 1.0e-8 / 10.0, thr=1.0e-6, rel=.true., &
                  more="newer answers absorb the remainder in layer 2 [degC]")
  call check_real_array(error, T(3:NZ_COL), [0.0, 0.0, 0.0], thr=0.0, more="newer answers heat nothing below")
  call check_real(error, sum(T * h_m) + pen_out(1), P, thr=1.0e-6, rel=.true., &
                  more="heat is conserved [degC m]")
  call opacity_end(CS, optics)
  call test_fixture_end(fx)
end subroutine test_absorb_weak

!> Layers that are only a few Angstroms thick are partly heated, and heat the surrounding layer, but conserve the heat;
!! layers that are skipped by the sort order are not heated and do not absorb anything; and heating that is absorbed
!! with a mixed layer above is shared with it in proportion to thickness.
subroutine test_absorb_special(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(opacity_CS) :: CS ! The opacity control structure
  type(optics_type) :: optics ! The optics
  real, parameter :: h_m(NZ_COL) = [10.0, 10.0, 10.0, 10.0, 10.0] ! Layer thicknesses [m]
  real :: h_thin(NZ_COL) ! Layer thicknesses with one very thin layer [m]
  real :: T(NZ_COL), pen_out(1), T0(NZ_COL), p0(1) ! Heating [degC] and flux out [degC m]
  real :: Ttot ! The heating of the mixed layer [degC m]
  integer :: k

  call init_kernel_optics(fx, "opac_special", 1, 'OPACITY_LAND_VALUE = 10.0', CS, optics)
  ! A layer between 1 and 2 times the minimum thickness for heating (2 Angstrom) is heated by absorbAllSW as a fraction.
  h_thin(:) = h_m(:)
  h_thin(2) = 3.0 * fx%GV%Angstrom_H * fx%GV%H_to_m
  call absorb_column(error, fx, optics, 1, h_thin, [0.1], [1.0], 1.0e-3, .false., .true., T, pen_out)
  call check_real(error, sum(T * h_thin) + pen_out(1), 1.0, thr=1.0e-12, &
                  more="heat is conserved with a very thin layer [degC m]")
  call check_real(error, pen_out(1), 0.0, thr=1.0e-14, more="all shortwave is absorbed [degC m]")

  ! Skipping layer 3 means that it is neither heated nor attenuates the flux.
  call absorb_column(error, fx, optics, 1, h_m, [0.1], [1.0], 1.0e-3, .false., .false., T, pen_out, ksort=[1, &
                     2, 0, 4, 5])
  call check_real_array(error, T, [1.0 - exp(-1.0), exp(-1.0) - exp(-2.0), 0.0, exp(-2.0) - exp(-3.0), &
                        exp(-3.0) - exp(-4.0)] / 10.0, thr=1.0e-12, more="heating with layer 3 skipped [degC]")
  call check_real(error, pen_out(1), exp(-4.0), thr=1.0e-12, more="flux out with layer 3 skipped [degC m]")
  ! With absorbAllSW the flux from the bottom is spread only over the layers that are not skipped.
  call absorb_column(error, fx, optics, 1, h_m, [0.1], [1.0], 1.0e-3, .false., .true., T, pen_out, ksort=[1, &
                     2, 0, 4, 5])
  call check_real(error, T(3), 0.0, thr=0.0, more="the skipped layer is not heated by the flux from the bottom [degC]")
  call check_real(error, (T(1) + T(2) + T(4) + T(5)) * 10.0, 1.0, thr=1.0e-12, &
                  more="heat is conserved when a layer is skipped [degC m]")
  ! Processing the layers in the natural order is the same as not specifying an order.
  call absorb_column(error, fx, optics, 1, h_m, [0.1], [1.0], 1.0e-3, .false., .false., T0, p0)
  call absorb_column(error, fx, optics, 1, h_m, [0.1], [1.0], 1.0e-3, .false., .false., T, pen_out, ksort=[1, &
                     2, 3, 4, 5])
  call check_real_array(error, T, T0, thr=0.0, more="the natural sort order gives the same heating [degC]")

  ! A mixed layer of 20 m above shares the heat from the bottom with the layers: each gets the flux / 70 m.
  call absorb_column(error, fx, optics, 1, h_m, [0.1], [1.0], 1.0e-3, .false., .true., T, pen_out, &
                     htot_m=20.0, Ttot_out=Ttot)
  do k=1,NZ_COL
    call check_real(error, T(k) - T0(k), p0(1) / 70.0, thr=1.0e-13, &
                    more="layers share the flux from the bottom with the mixed layer [degC]")
  enddo
  call check_real(error, Ttot, 20.0 * p0(1) / 70.0, thr=1.0e-13, more="the mixed layer gets its share [degC m]")
  call check_real(error, sum(T * h_m) + Ttot, 1.0, thr=1.0e-12, more="heat is conserved with a mixed layer [degC m]")
  call opacity_end(CS, optics)
  call test_fixture_end(fx)
end subroutine test_absorb_special

!> opacity_init uses the Manizza scheme if the scheme is given as an empty string, and moves a coefficient of
!! chlorophyll in a band that does not depend on chlorophyll into the constant part of the opacity.
subroutine test_init_corrections(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(opacity_CS) :: CS ! The opacity control structure
  type(optics_type) :: optics ! The optics

  call test_fixture_init(fx, "opac_empty_scheme", [character(len=80) :: 'VAR_PEN_SW = True', &
      'OPACITY_SCHEME = ""', 'PEN_SW_NBANDS = 2'])
  call opacity_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS, optics)
  call check(error, allocated(CS%opacity_coef), more="an empty scheme falls back to the Manizza scheme")
  call check(error, size(CS%opacity_coef, 2), 2, more="Manizza coefficients are for each of two bands")
  call check_real(error, CS%opacity_coef(1,2) * fx%US%m_to_Z, 0.225, thr=1.0e-12, more="red constant coefficient [m-1]")
  call check_real_array(error, optics%max_wavelength_band(:), [550.0, 700.0], thr=1.0e-10, &
                        more="two Manizza bands cover the visible [nm]")
  call opacity_end(CS, optics)
  call test_fixture_end(fx)

  call test_fixture_init(fx, "opac_coef_move", [character(len=80) :: 'VAR_PEN_SW = True', &
      'OPACITY_SCHEME = "MANIZZA_05"', 'PEN_SW_NBANDS = 3', &
      'OPACITY_VALUES_MANIZZA = 0.0232, 0.074, 0.225, 0.037, 2.86, 0.5'])
  call opacity_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS, optics)
  call check(error, CS%chl_dep_bands, 2, more="the third band has a zero power of chlorophyll")
  call check_real(error, CS%opacity_coef(1,3) * fx%US%m_to_Z, 3.36, thr=1.0e-12, &
                  more="the chlorophyll coefficient is added to the constant for a band with zero power [m-1]")
  call check_real(error, CS%opacity_coef(2,3), 0.0, thr=0.0, more="the chlorophyll coefficient is zeroed")
  call opacity_end(CS, optics)
  call test_fixture_end(fx)
end subroutine test_init_corrections

!> The flux profile from sumSWoverBands agrees with the heating by absorbRemainingSW for weak fluxes with the old
!! answers, which use the same absorption thickness in both.  With newer answers sumSWoverBands uses a fixed
!! absorption thickness of 1 mm, rather than PEN_SW_ABSORB_MINTHICK, and only general properties are checked.
subroutine test_sum_weak(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(opacity_CS) :: CS ! The opacity control structure
  type(optics_type) :: optics ! The optics
  real, parameter :: h_m(NZ_COL) = [10.0, 10.0, 10.0, 10.0, 10.0] ! Layer thicknesses [m]
  real, parameter :: P = 2.6e-7 ! The surface flux [degC m]
  real, pointer :: sw_total(:,:), no_sw(:,:) ! Shortwave inputs [Q R Z T-1 ~> W m-2]
  real, allocatable :: h(:,:), dz(:,:), ipen(:,:), net(:,:) ! Column fields in internal units
  real :: T(NZ_COL), pen_out(1) ! Heating [degC] and flux out [degC m]
  integer :: k, pass, j, is

  do pass=1,2
    if (pass == 1) then
      call test_fixture_init(fx, "opac_sumweak_old", [character(len=60) :: 'OPTICS_ANSWER_DATE = 20181231', &
          'PEN_SW_SCALE = 10.0 ! The single exponential scale'])
    else
      call test_fixture_init(fx, "opac_sumweak_new", [character(len=60) :: 'OPTICS_ANSWER_DATE = 20240101', &
          'PEN_SW_SCALE = 10.0 ! The single exponential scale'])
    endif
    call opacity_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS, optics)
    j = fx%G%jsc ; is = fx%G%isc
    call alloc_2d(fx%G, sw_total, 1.0*fx%US%W_m2_to_QRZ_T) ; call alloc_2d(fx%G, no_sw)
    optics%opacity_band(:,:,:,:) = (-log(0.07) / 10.0) * fx%US%Z_to_m
    allocate(h(fx%G%isd:fx%G%ied,NZ_COL), dz(fx%G%isd:fx%G%ied,NZ_COL), net(fx%G%isd:fx%G%ied,NZ_COL+1), source=0.0)
    allocate(ipen(1,fx%G%isd:fx%G%ied))
    do k=1,NZ_COL ; h(:,k) = h_m(k) * fx%GV%m_to_H ; dz(:,k) = h_m(k) * fx%US%m_to_Z ; enddo
    ipen(1,:) = (P * fx%US%degC_to_C) * fx%GV%m_to_H
    call sumSWoverBands(fx%G, fx%GV, fx%US, h, dz, 1, optics, j, dt_s * fx%US%s_to_T, 1.0e-3 * fx%GV%m_to_H, &
                        .false., ipen, net)
    call check_real(error, (net(is,1) * fx%US%C_to_degC) * fx%GV%H_to_m, P, thr=1.0e-9, rel=.true., &
                    more="the surface flux is the incident flux [degC m]")
    do k=1,NZ_COL
      call check(error, (net(is,k+1) >= 0.0) .and. (net(is,k+1) <= net(is,k)), &
                 more="the net flux is positive and does not increase with depth")
    enddo
    if (pass == 1) then
      call absorb_column(error, fx, optics, 1, h_m, [-log(0.07) / 10.0], [P], 1.0e-3, .false., .false., T, pen_out)
      do k=1,NZ_COL
        call check_real(error, ((net(is,k) - net(is,k+1)) * fx%US%C_to_degC) * fx%GV%H_to_m / h_m(k), T(k), &
                        thr=1.0e-6 * P, more="old answers: flux divergence equals the heating in each layer [degC]")
      enddo
    endif
    ! A stronger flux with a much weaker transmission, and a very thin layer, exercise the other limiting branches.
    ipen(1,:) = (3.0e-4 * fx%US%degC_to_C) * fx%GV%m_to_H
    optics%opacity_band(:,:,:,:) = (-log(1.0e-5) / 10.0) * fx%US%Z_to_m
    h(:,2) = (3.0 * fx%GV%Angstrom_H)
    dz(:,2) = (3.0 * fx%GV%Angstrom_H) * fx%GV%H_to_Z
    call sumSWoverBands(fx%G, fx%GV, fx%US, h, dz, 1, optics, j, dt_s * fx%US%s_to_T, 1.0e-3 * fx%GV%m_to_H, &
                        .true., ipen, net)
    do k=1,NZ_COL
      call check(error, (net(is,k+1) >= 0.0) .and. (net(is,k+1) <= net(is,k)), &
                 more="the net flux is positive and does not increase with depth, with a thin layer")
    enddo
    deallocate(h, dz, net, ipen)
    call opacity_end(CS, optics)
    call test_fixture_end(fx)
  enddo
end subroutine test_sum_weak

end module MOM_opacity_init_tests
