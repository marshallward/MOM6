! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the diagnostics of the geothermal heating.
program test_MOM_geothermal_diags

use MOM_geothermal_diags_tests, only : collect_tests
use MOM_test_fixture, only : set_test_diagnostics, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_diagnostics([character(len=60) :: 'ocean_model:geo_bflx', 'ocean_model:geo_heat', &
    'ocean_model:internal_heat_heat_tendency', 'ocean_model:internal_heat_temp_tendency', &
    'ocean_model:internal_heat_h_tendency'])
call test_infra_init()
call run_unit_test_driver(collect_tests, "test_MOM_geothermal_diags")
call test_infra_end()

end program test_MOM_geothermal_diags
