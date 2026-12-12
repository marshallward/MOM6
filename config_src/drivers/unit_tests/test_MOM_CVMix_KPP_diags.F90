! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the diagnostics of the CVMix KPP wrapper.
program test_MOM_CVMix_KPP_diags

use MOM_CVMix_KPP_tests, only : collect_diag_tests
use MOM_test_fixture, only : set_test_diagnostics, set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_diagnostics([character(len=40) :: 'ocean_model:KPP_OBLdepth', 'ocean_model:KPP_OBLdepth_original', &
    'ocean_model:KPP_BulkRi', 'ocean_model:KPP_N', 'ocean_model:KPP_N2', 'ocean_model:KPP_Ws', &
    'ocean_model:KPP_Vt2', 'ocean_model:KPP_BulkUz2', 'ocean_model:KPP_BulkDrho', 'ocean_model:KPP_uStar', &
    'ocean_model:KPP_buoyFlux', 'ocean_model:KPP_sigma', 'ocean_model:KPP_Kv', 'ocean_model:KPP_Kheat', &
    'ocean_model:KPP_Ksalt', 'ocean_model:KPP_Tsurf', 'ocean_model:KPP_Ssurf', 'ocean_model:KPP_Usurf', &
    'ocean_model:KPP_Vsurf', 'ocean_model:KPP_Kd_in', 'ocean_model:KPP_NLtransport_heat', &
    'ocean_model:KPP_NLtransport_salt', 'ocean_model:EnhK', 'ocean_model:EnhVt2', 'ocean_model:KPP_La_SL', &
    'ocean_model:kpp_test_surfflux', 'ocean_model:kpp_test_tendency', 'ocean_model:kpp_test_budget'])
call test_infra_init()
call set_test_grid_params([character(len=40) :: 'F_0 = 1.5e-3'])
call run_unit_test_driver(collect_diag_tests, "test_MOM_CVMix_KPP_diags")
call test_infra_end()

end program test_MOM_CVMix_KPP_diags
