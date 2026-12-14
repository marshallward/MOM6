!> Driver for the tests of neutral diffusion of a tracer on the small model grid.
program test_MOM_neutral_diffusion_3d

use MOM_neutral_diffusion_3d_tests, only : collect_tests
use MOM_test_fixture, only : test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call test_infra_init()
call run_unit_test_driver(collect_tests, "test_MOM_neutral_diffusion_3d")
call test_infra_end()

end program test_MOM_neutral_diffusion_3d
