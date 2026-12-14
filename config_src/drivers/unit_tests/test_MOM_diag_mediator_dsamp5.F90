! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the diagnostics mediator with diagnostics downsampled by 5 with rotationally symmetric sums.  This
!! is in its own program because downsampled diagnostics have the same axis names as the full-resolution ones,
!! so FMS cannot write them to the same file.
program test_MOM_diag_mediator_dsamp5

use MOM_diag_mediator_remap_tests, only : collect_tests, set_remap_dsamp, set_remap_grid_params, set_remap_obc
use MOM_diag_mediator_remap_tests, only : set_remap_requests
use MOM_test_fixture, only : set_test_diagnostics, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

! Downsampled diagnostics are registered in the module ocean_model_d5.
call set_test_diagnostics([character(len=60) :: &
    'ocean_model_d5:dd_TL_mmm', 'ocean_model_d5:dd_TL_mmp', 'ocean_model_d5:dd_TL_mms', &
    'ocean_model_d5:dd_TL_sss', 'ocean_model_d5:dd_CuL_pmm', 'ocean_model_d5:dd_CuL_pss', &
    'ocean_model_d5:dd_CvL_mpm', 'ocean_model_d5:dd_CvL_sps', 'ocean_model_d5:dd_T1_mmp', &
    'ocean_model_d5:dd_T1_ssp', 'ocean_model_d5:dd_Cu1_pmp', 'ocean_model_d5:dd_Cu1_psp', &
    'ocean_model_d5:dd_Cv1_mpp', 'ocean_model_d5:dd_Cv1_spp', &
    'ocean_model_d5:dd_TL_mmmk', 'ocean_model_d5:dd_T1_mmpk', &
    'ocean_model_d5:dd_T1_mmpc', 'ocean_model_d5:dd_Cu1_pmpc', 'ocean_model_d5:dd_Cv1_mppc'])
call set_remap_requests(remap=.false., dsamp=.true.)
call set_remap_dsamp(10, 5, symmetric=.true.)
call set_remap_obc(.true.)
call set_remap_grid_params([character(len=200) :: 'SYMMETRIC_DOWNSAMPLE_SUMS = True'])
call test_infra_init()
call run_unit_test_driver(collect_tests, "test_MOM_diag_mediator_dsamp5")
call test_infra_end()

end program test_MOM_diag_mediator_dsamp5
