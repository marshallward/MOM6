! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the diagnostics of horizontal boundary diffusion.
program test_MOM_hor_bnd_diffusion_diags

use MOM_hor_bnd_diffusion_diags_tests, only : collect_tests
use MOM_test_fixture, only : set_test_diagnostics, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_diagnostics([character(len=60) :: &
    'ocean_model:tr1_hbd_diffx', 'ocean_model:tr1_hbd_diffy', 'ocean_model:tr1_hbd_diffx_2d', &
    'ocean_model:tr1_hbd_diffy_2d', 'ocean_model:tr1_hbdxy_cont_tendency', &
    'ocean_model:tr1_hbdxy_cont_tendency_2d', 'ocean_model:tr1_hbdxy_conc_tendency', &
    'ocean_model:tr2_hbd_diffx', 'ocean_model:tr2_hbd_diffy', 'ocean_model:tr2_hbd_diffx_2d', &
    'ocean_model:tr2_hbd_diffy_2d', 'ocean_model:tr2_hbdxy_cont_tendency', &
    'ocean_model:tr2_hbdxy_cont_tendency_2d', 'ocean_model:tr2_hbdxy_conc_tendency'])
call test_infra_init()
call run_unit_test_driver(collect_tests, "test_MOM_hor_bnd_diffusion_diags")
call test_infra_end()

end program test_MOM_hor_bnd_diffusion_diags
