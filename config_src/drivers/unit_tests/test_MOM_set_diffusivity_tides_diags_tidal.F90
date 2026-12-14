!> Run the tests of the internal tide mixing of the diffusivity driver with its diagnostics of the tidal mixing
!! and the bottom boundary layer registered, so that the driver stores and posts them
program test_MOM_set_diffusivity_tides_diags_tidal

use MOM_set_diffusivity_tides_tests, only : collect_tidal_test, n_max_cases
use MOM_test_fixture, only : set_test_diagnostics, set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_grid_params([character(len=40) :: 'F_0 = 1.0e-4'])
call set_test_diagnostics([character(len=60) :: 'ocean_model:kbbl', 'ocean_model:bbl_thick', &
    'ocean_model:Kd_leak', 'ocean_model:Kd_Froude', 'ocean_model:Kd_itidal', 'ocean_model:Kd_quad', &
    'ocean_model:Kd_slope', 'ocean_model:prof_leak', 'ocean_model:prof_Froude', 'ocean_model:prof_itidal', &
    'ocean_model:prof_quad', 'ocean_model:prof_slope', 'ocean_model:Kd_Work', 'ocean_model:Kd_Work_added', &
    'ocean_model:maxTKE', 'ocean_model:TKE_to_Kd', 'ocean_model:N2', 'ocean_model:Kd_BBL'])
call test_infra_init()
n_max_cases = 1
call run_unit_test_driver(collect_tidal_test, "test_MOM_set_diffusivity_tides_diags_tidal")
call test_infra_end()

end program test_MOM_set_diffusivity_tides_diags_tidal
