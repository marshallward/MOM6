! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the diagnostics of the tracer registry.
program test_MOM_tracer_registry_diags

use MOM_tracer_registry_tests, only : collect_diag_tests
use MOM_test_fixture, only : set_test_diagnostics, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_diagnostics([character(len=60) :: &
    'ocean_model:tra', 'ocean_model:tra_post_horzn', 'ocean_model:tra_adx', 'ocean_model:tra_ady', &
    'ocean_model:tra_adx_resolved', 'ocean_model:tra_ady_resolved', 'ocean_model:tra_adx_param', &
    'ocean_model:tra_ady_param', 'ocean_model:tra_dfx', 'ocean_model:tra_dfy', &
    'ocean_model:tra_hbd_diffx', 'ocean_model:tra_hbd_diffy', 'ocean_model:tra_zint', &
    'ocean_model:tra_zint_100m', 'ocean_model:tra_SURF', 'ocean_model:tra_adx_2d', &
    'ocean_model:tra_ady_2d', 'ocean_model:tra_diffx_2d', 'ocean_model:tra_diffy_2d', &
    'ocean_model:tra_hbd_diffx_2d', 'ocean_model:tra_hbd_diffy_2d', 'ocean_model:tra_advection_xy', &
    'ocean_model:tra_advection_xy_2d', 'ocean_model:tra_tendency', &
    'ocean_model:tra_dfxy_cont_tendency', 'ocean_model:tra_dfxy_cont_tendency_2d', &
    'ocean_model:tra_hbdxy_cont_tendency', 'ocean_model:tra_hbdxy_cont_tendency_2d', &
    'ocean_model:tra_dfxy_conc_tendency', 'ocean_model:tra_hbdxy_conc_tendency', &
    'ocean_model:tra_tendency_vert_remap', 'ocean_model:tra_vardec', 'ocean_model:trah_tendency', &
    'ocean_model:trah_tendency_2d', 'ocean_model:trah_tendency_vert_remap', &
    'ocean_model:trah_tendency_vert_remap_2d', 'ocean_model:KPP_nettra', &
    'ocean_model:KPP_NLT_dtradt', 'ocean_model:KPP_NLT_tra_budget', 'ocean_model:trb', &
    'ocean_model:trb_diffx', 'ocean_model:trb_diffy', 'ocean_model:trb_dfxy_cont_tendency', &
    'ocean_model:trbh_tendency'])
call test_infra_init()
call run_unit_test_driver(collect_diag_tests, "test_MOM_tracer_registry_diags")
call test_infra_end()

end program test_MOM_tracer_registry_diags
