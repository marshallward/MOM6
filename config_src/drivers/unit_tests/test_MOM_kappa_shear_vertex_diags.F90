! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the diagnostics of the shear-driven mixing at vertices.
program test_MOM_kappa_shear_vertex_diags

use MOM_kappa_shear_diags_tests, only : collect_vertex_tests
use MOM_test_fixture, only : set_test_diagnostics, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_diagnostics([character(len=60) :: &
    'ocean_model:Kd_shear', &
    'ocean_model:Kd_shear_vertex', &
    'ocean_model:TKE_shear', &
    'ocean_model:S2_shear_in', &
    'ocean_model:N2_shear_in', &
    'ocean_model:S2_shear_mean', &
    'ocean_model:N2_shear_mean'])
call test_infra_init()
call run_unit_test_driver(collect_vertex_tests, "test_MOM_kappa_shear_vertex_diags")
call test_infra_end()

end program test_MOM_kappa_shear_vertex_diags
