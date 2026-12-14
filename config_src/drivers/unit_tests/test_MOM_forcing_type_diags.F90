! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the diagnostics of the forcing types, which requests every diagnostic that
!! register_forcing_type_diags registers.
program test_MOM_forcing_type_diags

use MOM_forcing_type_diags_tests, only : collect_tests
use MOM_test_fixture, only : set_test_diagnostics, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_diagnostics([character(len=60) :: 'ocean_model:taux', 'ocean_model:tauy', &
                           'ocean_model:tau_mag', 'ocean_model:ustar', 'ocean_model:omega_w2x', &
                           'ocean_model:ustar_berg', 'ocean_model:area_berg', 'ocean_model:mass_berg', &
                           'ocean_model:ustar_ice_cover', 'ocean_model:frac_ice_cover', &
                           'ocean_model:ice_fraction', 'ocean_model:u10_sqr', &
                           'ocean_model:ATM_FINE_DUST_FLUX_CPL', 'ocean_model:ATM_COARSE_DUST_FLUX_CPL', &
                           'ocean_model:ATM_BLACK_CARBON_FLUX_CPL', 'ocean_model:SEAICE_DUST_FLUX_CPL', &
                           'ocean_model:SEAICE_BLACK_CARBON_FLUX_CPL', 'ocean_model:p_surf', &
                           'ocean_model:TKE_tidal', 'ocean_model:buoy', 'ocean_model:PRCmE', &
                           'ocean_model:evap', 'ocean_model:seaice_melt', 'ocean_model:precip', &
                           'ocean_model:fprec', 'ocean_model:lprec', 'ocean_model:vprec', &
                           'ocean_model:frunoff', 'ocean_model:lrunoff', 'ocean_model:frunoff_glc', &
                           'ocean_model:lrunoff_glc', 'ocean_model:net_massout', 'ocean_model:net_massin', &
                           'ocean_model:massout_flux', 'ocean_model:massin_flux', 'ocean_model:total_PRCmE', &
                           'ocean_model:total_evap', 'ocean_model:total_icemelt', &
                           'ocean_model:total_precip', 'ocean_model:total_fprec', 'ocean_model:total_lprec', &
                           'ocean_model:total_vprec', 'ocean_model:total_frunoff', &
                           'ocean_model:total_lrunoff', 'ocean_model:total_frunoff_glc', &
                           'ocean_model:total_lrunoff_glc', 'ocean_model:total_net_massout', &
                           'ocean_model:total_net_massin', 'ocean_model:PRCmE_ga', 'ocean_model:evap_ga', &
                           'ocean_model:lprec_ga', 'ocean_model:fprec_ga', 'ocean_model:precip_ga', &
                           'ocean_model:vrec_ga', 'ocean_model:heat_content_frunoff', &
                           'ocean_model:heat_content_lrunoff', 'ocean_model:carbon_content_lrunoff', &
                           'ocean_model:heat_content_frunoff_glc', 'ocean_model:heat_content_lrunoff_glc', &
                           'ocean_model:hfrunoffds', 'ocean_model:heat_content_lprec', &
                           'ocean_model:heat_content_fprec', 'ocean_model:heat_content_vprec', &
                           'ocean_model:heat_content_cond', 'ocean_model:heat_content_evap', &
                           'ocean_model:hfrainds', 'ocean_model:heat_content_surfwater', &
                           'ocean_model:heat_content_massout', 'ocean_model:heat_content_massin', &
                           'ocean_model:net_heat_coupler', 'ocean_model:net_heat_surface', 'ocean_model:SW', &
                           'ocean_model:sw_vis', 'ocean_model:sw_nir', 'ocean_model:LwLatSens', &
                           'ocean_model:LW', 'ocean_model:latent', 'ocean_model:latent_evap', &
                           'ocean_model:latent_fprec_diag', 'ocean_model:latent_frunoff', &
                           'ocean_model:latent_frunoff_glc', 'ocean_model:sensible', &
                           'ocean_model:seaice_melt_heat', 'ocean_model:heat_added', &
                           'ocean_model:total_heat_content_frunoff', &
                           'ocean_model:total_heat_content_lrunoff', &
                           'ocean_model:total_heat_content_frunoff_glc', &
                           'ocean_model:total_heat_content_lrunoff_glc', &
                           'ocean_model:total_heat_content_lprec', 'ocean_model:total_heat_content_fprec', &
                           'ocean_model:total_heat_content_vprec', 'ocean_model:total_heat_content_cond', &
                           'ocean_model:total_heat_content_evap', &
                           'ocean_model:total_heat_content_surfwater', &
                           'ocean_model:total_heat_content_massout', &
                           'ocean_model:total_heat_content_massin', 'ocean_model:total_net_heat_coupler', &
                           'ocean_model:total_net_heat_surface', 'ocean_model:total_sw', &
                           'ocean_model:total_LwLatSens', 'ocean_model:total_lw', 'ocean_model:total_lat', &
                           'ocean_model:total_lat_evap', 'ocean_model:total_lat_fprec', &
                           'ocean_model:total_lat_frunoff', 'ocean_model:total_lat_frunoff_glc', &
                           'ocean_model:total_sens', 'ocean_model:total_heat_adjustment', &
                           'ocean_model:total_seaice_melt_heat', 'ocean_model:net_heat_coupler_ga', &
                           'ocean_model:net_heat_surface_ga', 'ocean_model:sw_ga', &
                           'ocean_model:LwLatSens_ga', 'ocean_model:lw_ga', 'ocean_model:lat_ga', &
                           'ocean_model:sens_ga', 'ocean_model:salt_flux', 'ocean_model:salt_flux_in', &
                           'ocean_model:salt_flux_added', 'ocean_model:salt_left_behind', &
                           'ocean_model:salt_flux_global_restoring_adjustment', &
                           'ocean_model:vprec_global_adjustment', &
                           'ocean_model:net_fresh_water_global_adjustment', &
                           'ocean_model:salt_flux_global_restoring_scaling', &
                           'ocean_model:vprec_global_scaling', 'ocean_model:net_fresh_water_global_scaling', &
                           'ocean_model:total_salt_flux', 'ocean_model:total_salt_Flux_In', &
                           'ocean_model:total_salt_Flux_Added', 'ocean_model:lamult'])
call test_infra_init()
call run_unit_test_driver(collect_tests, "test_MOM_forcing_type_diags")
call test_infra_end()

end program test_MOM_forcing_type_diags
