!> Driver for the tests of neutral diffusion of a tracer on the small model grid, with dimensional
!! rescaling, so that the MKS results of the tests are checked to be independent of the units.
program test_MOM_neutral_diffusion_3d_rescaled

use MOM_neutral_diffusion_3d_tests, only : collect_tests
use MOM_test_fixture, only : set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call test_infra_init()
call set_test_grid_params([character(len=40) :: 'Z_RESCALE_POWER = 11', 'L_RESCALE_POWER = -7', &
                          'T_RESCALE_POWER = 5', 'H_RESCALE_POWER = -3', 'R_RESCALE_POWER = 4', &
                          'C_RESCALE_POWER = 3', 'S_RESCALE_POWER = -2', 'Q_RESCALE_POWER = 2'])
call run_unit_test_driver(collect_tests, "test_MOM_neutral_diffusion_3d_rescaled")
call test_infra_end()

end program test_MOM_neutral_diffusion_3d_rescaled
