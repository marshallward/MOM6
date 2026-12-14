! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit tests of the mesoscale streamfunction from a neural network.
program test_MOM_meso_sfn_ANN_diags

use MOM_meso_sfn_ANN_tests, only : collect_diag_tests
use MOM_test_fixture, only : set_test_diagnostics, set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_diagnostics([character(len=60) :: 'ocean_model:meso_sfn_drdx_u', 'ocean_model:meso_sfn_drdy_v', &
    'ocean_model:meso_sfn_drdz_u', 'ocean_model:meso_sfn_drdz_v', 'ocean_model:meso_sfn_drdx_c', &
    'ocean_model:meso_sfn_drdy_c', 'ocean_model:meso_sfn_flux_x_c', 'ocean_model:meso_sfn_flux_y_c', &
    'ocean_model:meso_sfn_flux_x_u', 'ocean_model:meso_sfn_flux_y_v', &
    'ocean_model:meso_sfn_unlim_u', 'ocean_model:meso_sfn_unlim_v'])
call test_infra_init()
call set_test_grid_params([character(len=40) :: 'NIGLOBAL = 8', 'NJGLOBAL = 6', 'NIHALO = 4', 'NJHALO = 4', &
                          'LENLON = 800.0', 'LENLAT = 600.0', 'COORD_CONFIG = "layer_ref"'])
call run_unit_test_driver(collect_diag_tests, "test_MOM_meso_sfn_ANN_diags")
call test_infra_end()

end program test_MOM_meso_sfn_ANN_diags
