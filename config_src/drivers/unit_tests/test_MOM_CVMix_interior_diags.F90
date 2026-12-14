! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the diagnostics of the wrappers of the CVMix interior mixing schemes.
program test_MOM_CVMix_interior_diags

use MOM_CVMix_interior_tests, only : collect_diag_tests
use MOM_test_fixture, only : set_test_diagnostics, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_diagnostics([character(len=40) :: 'ocean_model:N2_shear', 'ocean_model:S2_shear', &
    'ocean_model:ri_grad_shear', 'ocean_model:ri_grad_shear_orig', 'ocean_model:kd_shear_CVMix', &
    'ocean_model:kv_shear_CVMix', 'ocean_model:N2_conv', 'ocean_model:kd_conv', 'ocean_model:kv_conv'])
call test_infra_init()
call run_unit_test_driver(collect_diag_tests, "test_MOM_CVMix_interior_diags")
call test_infra_end()

end program test_MOM_CVMix_interior_diags
