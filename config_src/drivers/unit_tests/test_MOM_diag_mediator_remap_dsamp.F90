! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the diagnostics mediator with remapped diagnostics that are downsampled.  This is in its own program
!! because downsampled diagnostics have the same axis names as the full-resolution ones, so FMS cannot write them
!! to the same file.
program test_MOM_diag_mediator_remap_dsamp

use MOM_diag_mediator_remap_tests, only : collect_tests, set_remap_dsamp, set_remap_obc, set_remap_requests
use MOM_test_fixture, only : set_test_diagnostics, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

! Remapped and downsampled diagnostics are registered in the module ocean_model_z_d2.
call set_test_diagnostics([character(len=60) :: &
    'ocean_model_z_d2:dz_TLp', 'ocean_model_z_d2:dz_Ti', 'ocean_model_z_d2:dz_ext'])
call set_remap_requests(remap=.true., dsamp=.true.)
call set_remap_dsamp(4, 2, symmetric=.true.)
call set_remap_obc(.true.)
call test_infra_init()
call run_unit_test_driver(collect_tests, "test_MOM_diag_mediator_remap_dsamp")
call test_infra_end()

end program test_MOM_diag_mediator_remap_dsamp
