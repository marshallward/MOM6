!> Run the tests of the kappa shear drivers in non-Boussinesq mode
program test_MOM_kappa_shear_driver_nonbous

use MOM_kappa_shear_driver_tests, only : collect_tests_nonbous
use MOM_test_fixture, only : set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call test_infra_init()
call set_test_grid_params([character(len=40) :: 'BOUSSINESQ = False', 'SEMI_BOUSSINESQ = False'])
call run_unit_test_driver(collect_tests_nonbous, "test_MOM_kappa_shear_driver_nonbous")
call test_infra_end()

end program test_MOM_kappa_shear_driver_nonbous
