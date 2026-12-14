!> Tests of the reading of the input directories and parameter files from input.nml.
!!
!! The tests write their own input.nml, with the names of the directories and the parameter files that have the
!! ensemble number in them, call get_MOM_input with and without an ensemble number, and check the names of the
!! directories, that the restart directory is made if it is absent, and that the parameters of the file are read.
!! The input.nml file that was there is put back at the end.
module MOM_get_input_tests

use MOM_file_parser, only : close_param_file, get_param, param_file_type
use MOM_get_input, only : directories, get_MOM_input
use MOM_testdrive_utils, only : check, remove_file
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

contains

!> Collect the tests of the input directories
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("directories and parameter files with an ensemble number", test_ensemble), &
            new_unittest("directories and parameter files without an ensemble number", test_plain) ]
end subroutine collect_tests

!> Read the text of a file into a character array, or return an empty array if there is no such file
subroutine save_file(name, lines, n)
  character(len=*),   intent(in)  :: name !< The name of the file
  character(len=200), intent(out) :: lines(100) !< The lines of the file
  integer,            intent(out) :: n    !< The number of lines
  integer :: unit, ios ! A unit number and an I/O status

  n = 0 ; lines(:) = ""
  open(newunit=unit, file=name, status='old', action='read', iostat=ios)
  if (ios /= 0) return
  do
    if (n >= 100) exit
    read(unit, '(a)', iostat=ios) lines(n+1)
    if (ios /= 0) exit
    n = n + 1
  enddo
  close(unit)
end subroutine save_file

!> Write the lines of a file
subroutine write_file(name, lines, n)
  character(len=*),   intent(in) :: name !< The name of the file
  character(len=200), intent(in) :: lines(:) !< The lines of the file
  integer,            intent(in) :: n    !< The number of lines
  integer :: unit, k ! A unit number and a line index

  open(newunit=unit, file=name, status='replace', action='write')
  do k=1,n ; write(unit, '(a)') trim(lines(k)) ; enddo
  close(unit)
end subroutine write_file

!> Write input.nml with the directories and the parameter file that are given
subroutine write_input_nml(dir_out, dir_rst_out, dir_rst_in, par_file)
  character(len=*), intent(in) :: dir_out !< The output directory
  character(len=*), intent(in) :: dir_rst_out !< The restart output directory
  character(len=*), intent(in) :: dir_rst_in !< The restart input directory
  character(len=*), intent(in) :: par_file !< The name of the parameter file
  integer :: unit ! A unit number

  open(newunit=unit, file='input.nml', status='replace', action='write')
  write(unit, '(a)') "&MOM_input_nml"
  write(unit, '(a)') "  output_directory = '"//trim(dir_out)//"'"
  write(unit, '(a)') "  restart_output_dir = '"//trim(dir_rst_out)//"'"
  write(unit, '(a)') "  restart_input_dir = '"//trim(dir_rst_in)//"'"
  write(unit, '(a)') "  input_filename = 'n'"
  write(unit, '(a)') "  parameter_filename = '"//trim(par_file)//"'"
  write(unit, '(a)') "/"
  close(unit)
end subroutine write_input_nml

!> Write a parameter file with one integer parameter
subroutine write_parameter_file(name, value)
  character(len=*), intent(in) :: name !< The name of the file
  integer,          intent(in) :: value !< The value of the parameter GET_INPUT_TEST_VALUE
  integer :: unit ! A unit number

  open(newunit=unit, file=name, status='replace', action='write')
  write(unit, '(a,i0)') "GET_INPUT_TEST_VALUE = ", value
  write(unit, '(a)') 'DOCUMENT_FILE = ""'
  close(unit)
end subroutine write_parameter_file

!> Check that a directory is there by writing a file into it, which is then removed.
subroutine check_directory(error, dir, label)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  character(len=*), intent(in) :: dir !< The directory, with a final slash
  character(len=*), intent(in) :: label !< What the directory is
  integer :: unit, ios ! A unit number and an I/O status

  open(newunit=unit, file=trim(dir)//"probe", status='replace', action='write', iostat=ios)
  call check(error, ios, 0, more="the "//trim(label)//" directory "//trim(dir)//" exists")
  if (ios == 0) close(unit, status='delete')
end subroutine check_directory

!> Test names with the number of an ensemble member
subroutine test_ensemble(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(param_file_type) :: pf ! The parameter file
  type(directories) :: dirs ! The directories
  character(len=200) :: saved(100) ! The input.nml that was there
  integer :: n_saved, v ! The number of lines and the value read

  call save_file('input.nml', saved, n_saved)
  call execute_command_line("rm -rf gi_out gi_rst_007 gi_in_007")
  call execute_command_line("mkdir gi_out gi_in_007")
  call write_input_nml("gi_out/", "gi_rst_%3E", "gi_in_%3E", "gi_params_%2E")
  call write_parameter_file("gi_params_07", 41)
  call get_MOM_input(pf, dirs, check_params=.false., default_input_filename="default_name", ensemble_num=7)
  call get_param(pf, "test_get_input", "GET_INPUT_TEST_VALUE", v, "A test value", default=-1)
  call close_param_file(pf, quiet_close=.true.)

  call check(error, trim(dirs%output_directory), "gi_out/", more="the output directory has a slash at its end")
  call check(error, trim(dirs%restart_output_dir), "gi_rst_007/", more="the ensemble number is in the restart output")
  call check(error, trim(dirs%restart_input_dir), "gi_in_007/", more="the ensemble number is in the restart input")
  call check(error, trim(dirs%input_filename), "n", more="the input file name of the namelist is used")
  call check(error, v, 41, more="the parameter file of the ensemble member is read")
  call check_directory(error, trim(dirs%restart_output_dir), "restart output that is made")

  call write_file('input.nml', saved, n_saved)
  call remove_file("gi_params_07")
  call execute_command_line("rm -rf gi_out gi_rst_007 gi_in_007")
end subroutine test_ensemble

!> Test names without an ensemble number, with the default name of the input file
subroutine test_plain(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(param_file_type) :: pf ! The parameter file
  type(directories) :: dirs ! The directories
  character(len=200) :: saved(100) ! The input.nml that was there
  integer :: n_saved, v ! The number of lines and the value read

  call save_file('input.nml', saved, n_saved)
  call execute_command_line("rm -rf gi_out gi_rst")
  call execute_command_line("mkdir gi_out")
  call write_input_nml("gi_out", "gi_rst", "gi_in", "gi_params")
  call write_parameter_file("gi_params", 17)
  call get_MOM_input(pf, dirs, check_params=.false.)
  call get_param(pf, "test_get_input", "GET_INPUT_TEST_VALUE", v, "A test value", default=-1)
  call close_param_file(pf, quiet_close=.true.)

  call check(error, trim(dirs%output_directory), "gi_out/", more="the output directory gets a slash at its end")
  call check(error, trim(dirs%restart_output_dir), "gi_rst/", more="the restart output gets a slash at its end")
  call check(error, trim(dirs%restart_input_dir), "gi_in/", more="the restart input gets a slash at its end")
  call check(error, v, 17, more="the parameter file is read")
  call check_directory(error, trim(dirs%restart_output_dir), "restart output that is made")

  call write_file('input.nml', saved, n_saved)
  call remove_file("gi_params")
  call execute_command_line("rm -rf gi_out gi_rst")
end subroutine test_plain

end module MOM_get_input_tests
