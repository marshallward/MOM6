! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the diagnostics of the mesoscale eddy kinetic energy, on an 8 x 8 beta-plane grid with
!! 100 km cells and 3 halo points.
program test_MOM_MEKE_diags

use MOM_MEKE_diags_tests, only : collect_tests
use MOM_test_fixture, only : set_test_diagnostics, set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_diagnostics([character(len=60) :: &
    'ocean_model:MEKE', 'ocean_model:MEKE_KH', 'ocean_model:MEKE_KU', 'ocean_model:MEKE_AU', &
    'ocean_model:MEKE_Ue', 'ocean_model:MEKE_Ub', 'ocean_model:MEKE_Ut', 'ocean_model:MEKE_src', &
    'ocean_model:MEKE_src_adv', 'ocean_model:MEKE_src_btm_drag', 'ocean_model:MEKE_src_mom_K4', &
    'ocean_model:MEKE_src_GM', 'ocean_model:MEKE_src_mom_lp', 'ocean_model:MEKE_src_mom_bh', &
    'ocean_model:MEKE_decay', 'ocean_model:MEKE_GM_src', 'ocean_model:MEKE_mom_src', &
    'ocean_model:MEKE_mom_src_bh', 'ocean_model:MEKE_GME_snk', 'ocean_model:MEKE_Le', &
    'ocean_model:MEKE_Lrhines', 'ocean_model:MEKE_Leady', 'ocean_model:MEKE_gamma_b', &
    'ocean_model:MEKE_gamma_t', 'ocean_model:KHMEKE_u', 'ocean_model:KHMEKE_v', 'ocean_model:MEKE_equilibrium'])
call test_infra_init()
call set_test_grid_params([character(len=40) :: 'NIGLOBAL = 8', 'NJGLOBAL = 8', 'NIHALO = 3', 'NJHALO = 3', &
                          'LENLON = 800.0', 'LENLAT = 800.0', 'F_0 = 1.0e-4', 'BETA = 1.0e-11'])
call run_unit_test_driver(collect_tests, "test_MOM_MEKE_diags")
call test_infra_end()

end program test_MOM_MEKE_diags
