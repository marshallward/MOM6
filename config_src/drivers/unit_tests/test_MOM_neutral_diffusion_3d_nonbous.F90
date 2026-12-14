!> Driver for the tests of neutral diffusion of a tracer on the small model grid, with dimensional
!! rescaling, so that the MKS results of the tests are checked to be independent of the units.
program test_MOM_neutral_diffusion_3d_nonbous

use MOM_neutral_diffusion_3d_tests, only : collect_tests
use MOM_test_fixture, only : set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call test_infra_init()
call set_test_grid_params([character(len=40) :: 'BOUSSINESQ = False', 'SEMI_BOUSSINESQ = False'])
call run_unit_test_driver(collect_tests, "test_MOM_neutral_diffusion_3d_nonbous")
call test_infra_end()

end program test_MOM_neutral_diffusion_3d_nonbous
