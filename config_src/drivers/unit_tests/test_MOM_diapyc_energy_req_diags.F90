! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the diagnostics of the energy requirement test driver in MOM_diapyc_energy_req.
program test_MOM_diapyc_energy_req_diags

use MOM_diapyc_energy_req_tests, only : collect_tests => collect_diag_tests
use MOM_test_fixture, only : set_test_diagnostics, set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_grid_params([character(len=40) :: 'F_0 = 1.0e-4'])
call set_test_diagnostics([character(len=60) :: 'ocean_model:EnReqTest_ERt', 'ocean_model:EnReqTest_ERb', &
    'ocean_model:EnReqTest_ERc', 'ocean_model:EnReqTest_ERh', 'ocean_model:EnReqTest_Kddt', &
    'ocean_model:EnReqTest_Kd', 'ocean_model:EnReqTest_h_lay', 'ocean_model:EnReqTest_z_int', &
    'ocean_model:EnReqTest_CHCt', 'ocean_model:EnReqTest_CHCb', 'ocean_model:EnReqTest_CHCc', &
    'ocean_model:EnReqTest_CHCh', 'ocean_model:EnReqTest_T0', 'ocean_model:EnReqTest_Tf', &
    'ocean_model:EnReqTest_S0', 'ocean_model:EnReqTest_Sf', 'ocean_model:EnReqTest_N2_0', &
    'ocean_model:EnReqTest_N2_f'])
call test_infra_init()
call run_unit_test_driver(collect_tests, "test_MOM_diapyc_energy_req_diags")
call test_infra_end()

end program test_MOM_diapyc_energy_req_diags
