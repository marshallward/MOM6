! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the documentation of run-time parameters in the MOM_parameter_doc style files.
!!
!! The tests write the documentation files in the working directory for each type of parameter, and read them back.
!! The expected text follows the format rules of MOM_document: a line for each parameter that has the form
!! "NAME = value", padded with blanks to column 32 (if it is shorter), "!", the units in brackets and
!! "default = value" if there is a default, then the description in lines that are wrapped to 112 characters that
!! start with "! " after 32 blanks.  A parameter that equals its default is written to the ".all" file but not to the
!! ".short" file, layout parameters are only in ".layout", debugging parameters only in ".debugging", and
!! blocks are opened by "NAME%" and closed by "%NAME".  The files are replaced when the tests are run again.
module MOM_document_tests

use MOM_document, only : doc_param, doc_subroutine, doc_function, doc_module, doc_init, doc_end
use MOM_document, only : doc_openBlock, doc_closeBlock, doc_type
use MOM_time_manager, only : set_time, set_ticks_per_second, get_ticks_per_second
use MOM_testdrive_utils, only : check, remove_files
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

integer, parameter :: max_lines = 300 !< The most lines read from a file
integer, parameter :: line_len = 200 !< The longest line read from a file

contains

!> Collect the tests of the parameter documentation
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
      new_unittest("one parameter of each type", test_types), &
      new_unittest("number formats, defaults, duplicates and wrapping", test_formats), &
      new_unittest("which files are written", test_files), &
      new_unittest("extreme numbers, times with ticks and logical arrays", test_extra) ]
end subroutine collect_tests

!> Delete the four files that the documentation of a base name can write
subroutine remove_doc_files(base)
  character(len=*), intent(in) :: base !< The base name of the documentation files

  call remove_files([trim(base)//".all", trim(base)//".short", trim(base)//".layout", trim(base)//".debugging"])
end subroutine remove_doc_files

!> Read the lines of a text file, returning the number of lines, or -1 if there is no such file
subroutine read_lines(name, lines, n)
  character(len=*), intent(in) :: name !< The file name
  character(len=line_len), intent(out) :: lines(max_lines) !< The lines of the file
  integer, intent(out) :: n !< The number of lines

  integer :: unit, ios ! A unit number and an I/O status

  n = -1 ; lines(:) = ""
  open(newunit=unit, file=name, status='old', action='read', iostat=ios)
  if (ios /= 0) return
  n = 0
  do
    if (n >= max_lines) exit
    read(unit, '(a)', iostat=ios) lines(n+1)
    if (ios /= 0) exit
    n = n + 1
  enddo
  close(unit)
end subroutine read_lines

!> Check that the lines of a file are the expected lines
subroutine check_file(error, name, expect)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  character(len=*), intent(in) :: name !< The file name
  character(len=*), intent(in) :: expect(:) !< The expected lines of the file
  character(len=line_len) :: lines(max_lines) ! The lines of the file
  character(len=12) :: num ! The line number as text
  integer :: n, i ! The number of lines and a line index

  call read_lines(name, lines, n)
  call check(error, n, size(expect), more="number of lines in "//name)
  do i=1,min(n, size(expect))
    write(num, '(i0)') i
    call check(error, trim(lines(i)), trim(expect(i)), more="line "//trim(num)//" of "//name)
  enddo
end subroutine check_file

!> One parameter of each type is documented, with and without the default, with units and without, and with
!! a block, a long description, layout and debugging parameters and the module headings.  The text in all four files
!! is as expected.
subroutine test_types(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(doc_type), pointer :: doc => NULL() ! The documentation structure
  character(len=160), allocatable :: expect(:) ! The expected lines of a file

  call remove_doc_files("doc_types")
  call doc_init("doc_types", doc, minimal=.true., complete=.true., layout=.true., debugging=.true.)
  call doc_module(doc, "MOD_A", "A module that does things")
  call doc_param(doc, "NOUNITS", "no value", "m")
  call doc_param(doc, "LOG_T", "A logical", "nondim", .true., default=.true.)
  call doc_param(doc, "LOG_F", "A logical", "", .false., default=.true.)
  call doc_param(doc, "LOG_ARR", "Logical array", "", [.true., .false., .true.], default=.false.)
  call doc_param(doc, "INT_A", "An integer", "m", 7, default=7)
  call doc_param(doc, "INT_B", "An integer", "m", 8, default=7)
  call doc_param(doc, "INT_ARR", "An integer array", "m", [1, 2, 3, 4], default=3)
  call doc_param(doc, "INT_ARR2", "An integer array", "m", [1, 2, 3, 4], defaults=[1,2,3,4])
  call doc_param(doc, "REAL_A", "A real", "m", 0.1, default=0.2)
  call doc_param(doc, "REAL_B", "A real", "m", 1.0e-5, default=1.0e-5)
  call doc_param(doc, "REAL_C", "A real", "m", 1.2345e12)
  call doc_param(doc, "REAL_D", "A real", "m", 0.0)
  call doc_param(doc, "REAL_E", "A real", "m", -123.456)
  call doc_param(doc, "REAL_F", "A real", "m", 1.0e-120)
  call doc_param(doc, "REAL_G", "A real", "m", 6.02e150)
  call doc_param(doc, "REAL_ARR", "Real array", "m", [1.0, 1.0, 2.5, 2.5, 2.5, 3.0e8], default=1.0)
  call doc_param(doc, "REAL_ARR2", "Real array", "m", [1.0, 2.0], defaults=[1.0, 2.0])
  call doc_param(doc, "CHAR_A", "A string", "", "hello", default="hello")
  call doc_param(doc, "CHAR_B", "A string", "m", "hello", default="goodbye")
  call doc_param(doc, "TIME_A", "A time", set_time(3600*25+5), default=set_time(0))
  call doc_param(doc, "LAY_A", "A layout param", "", 4, layoutParam=.true.)
  call doc_param(doc, "DBG_A", "A debug param", "", .true., debuggingParam=.true.)
  call doc_openBlock(doc, "BLK", "A block")
  call doc_param(doc, "IN_BLK", "In a block", "", 3)
  call doc_closeBlock(doc, "BLK")
  call doc_param(doc, "LONG", "A very long description of the parameter that must be wrapped over several lines "// &
    "because it is longer than the maximum line length of 112 characters. \nNewline here.\tTab here "// &
    "and some more words to wrap.", "m", 3)
  call doc_subroutine(doc, "MOD_A", "sub", "A subroutine")
  call doc_function(doc, "MOD_A", "fn", "A function")
  call doc_module(doc, "MOD_L", "A layout module", layoutMod=.true., log_to_all=.true.)
  call doc_module(doc, "MOD_D", "A debug module", debuggingMod=.true., all_default=.true.)
  call doc_end(doc)

  ! The ".all" file has every parameter, including those with their default values.  The time is 1 day and 3605
  ! seconds.  The array of reals is written with repeated values as n*value.
  expect = [ character(len=160) :: &
      '! This file was written by the model and records all non-layout or deb' // &
        'ugging parameters used at run-time.', &
      '', &
      '! === module MOD_A ===', &
      '! A module that does things', &
      '#define NOUNITS                 !   [m]', &
      '                                ! no value', &
      'LOG_T = True                    !   [nondim] default = True', &
      '                                ! A logical', &
      'LOG_F = False                   ! default = True', &
      '                                ! A logical', &
      'LOG_ARR = True, False, True     ! default = False', &
      '                                ! Logical array', &
      'INT_A = 7                       !   [m] default = 7', &
      '                                ! An integer', &
      'INT_B = 8                       !   [m] default = 7', &
      '                                ! An integer', &
      'INT_ARR = 1, 2, 3, 4            !   [m] default = 3', &
      '                                ! An integer array', &
      'INT_ARR2 = 1, 2, 3, 4           !   [m] default = 1, 2, 3, 4', &
      '                                ! An integer array', &
      'REAL_A = 0.1                    !   [m] default = 0.2', &
      '                                ! A real', &
      'REAL_B = 1.0E-05                !   [m] default = 1.0E-05', &
      '                                ! A real', &
      'REAL_C = 1.2345E+12             !   [m]', &
      '                                ! A real', &
      'REAL_D = 0.0                    !   [m]', &
      '                                ! A real', &
      'REAL_E = -123.456               !   [m]', &
      '                                ! A real', &
      'REAL_F = 1.0E-120               !   [m]', &
      '                                ! A real', &
      'REAL_G = 6.02E+150              !   [m]', &
      '                                ! A real', &
      'REAL_ARR = 2*1.0, 3*2.5, 3.0E+08 !   [m] default = 1.0', &
      '                                ! Real array', &
      'REAL_ARR2 = 1.0, 2.0            !   [m] default = 1.0, 2.0', &
      '                                ! Real array', &
      'CHAR_A = "hello"                ! default = "hello"', &
      '                                ! A string', &
      'CHAR_B = "hello"                !   [m] default = "goodbye"', &
      '                                ! A string', &
      'TIME_A = 1:3605                 !   [[days : seconds]] default = 0:0', &
      '                                ! A time', &
      'BLK%', &
      '                                ! A block', &
      'IN_BLK = 3                      !', &
      '                                ! In a block', &
      '%BLK', &
      'LONG = 3                        !   [m]', &
      '                                ! A very long description of the param' // &
        'eter that must be wrapped over several', &
      '                                ! lines because it is longer than the ' // &
        'maximum line length of 112 characters.', &
      '                                ! Newline here.  Tab here and some mor' // &
        'e words to wrap.', &
      '', &
      '! === module MOD_L ===', &
      '! A layout module' ]
  call check_file(error, "doc_types.all", expect)
  ! The ".short" file does not have the parameters that equal their defaults (LOG_T, INT_A, INT_ARR2, REAL_B,
  ! REAL_ARR2, CHAR_A), but it does have those without a default.
  expect = [ character(len=160) :: &
      '! This file was written by the model and records the non-default param' // &
        'eters used at run-time.', &
      '', &
      '! === module MOD_A ===', &
      '! A module that does things', &
      '#define NOUNITS                 !   [m]', &
      '                                ! no value', &
      'LOG_F = False                   ! default = True', &
      '                                ! A logical', &
      'LOG_ARR = True, False, True     ! default = False', &
      '                                ! Logical array', &
      'INT_B = 8                       !   [m] default = 7', &
      '                                ! An integer', &
      'INT_ARR = 1, 2, 3, 4            !   [m] default = 3', &
      '                                ! An integer array', &
      'REAL_A = 0.1                    !   [m] default = 0.2', &
      '                                ! A real', &
      'REAL_C = 1.2345E+12             !   [m]', &
      '                                ! A real', &
      'REAL_D = 0.0                    !   [m]', &
      '                                ! A real', &
      'REAL_E = -123.456               !   [m]', &
      '                                ! A real', &
      'REAL_F = 1.0E-120               !   [m]', &
      '                                ! A real', &
      'REAL_G = 6.02E+150              !   [m]', &
      '                                ! A real', &
      'REAL_ARR = 2*1.0, 3*2.5, 3.0E+08 !   [m] default = 1.0', &
      '                                ! Real array', &
      'CHAR_B = "hello"                !   [m] default = "goodbye"', &
      '                                ! A string', &
      'TIME_A = 1:3605                 !   [[days : seconds]] default = 0:0', &
      '                                ! A time', &
      'BLK%', &
      '                                ! A block', &
      'IN_BLK = 3                      !', &
      '                                ! In a block', &
      '%BLK', &
      'LONG = 3                        !   [m]', &
      '                                ! A very long description of the param' // &
        'eter that must be wrapped over several', &
      '                                ! lines because it is longer than the ' // &
        'maximum line length of 112 characters.', &
      '                                ! Newline here.  Tab here and some mor' // &
        'e words to wrap.', &
      '', &
      '! === module MOD_L ===', &
      '! A layout module' ]
  call check_file(error, "doc_types.short", expect)
  ! The layout parameter and the module that is documented as having layout parameters are only in the layout file.
  expect = [ character(len=160) :: &
      '! This file was written by the model and records the layout parameters' // &
        ' used at run-time.', &
      'LAY_A = 4                       !', &
      '                                ! A layout param', &
      '', &
      '! === module MOD_L ===', &
      '! A layout module' ]
  call check_file(error, "doc_types.layout", expect)
  expect = [ character(len=160) :: &
      '! This file was written by the model and records the debugging paramet' // &
        'ers used at run-time.', &
      'DBG_A = True                    !', &
      '                                ! A debug param', &
      '', &
      '! === module MOD_D ===', &
      '! A debug module' ]
  call check_file(error, "doc_types.debugging", expect)
  call remove_doc_files("doc_types")
end subroutine test_types

!> Real numbers are written with the fewest digits that read back as the same number, default values of arrays
!! are listed compactly, a parameter that is documented twice is written once, the same name can be used in different
!! blocks, long descriptions are wrapped, and newline and tab characters are interpreted.
subroutine test_formats(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(doc_type), pointer :: doc => NULL() ! The documentation structure
  character(len=160), allocatable :: expect(:) ! The expected lines of a file
  character(len=line_len) :: lines(max_lines) ! The lines of the file
  real :: v(12), back ! The test values and a value that was read back [arbitrary]
  integer :: i, n, ios
  character(len=12) :: nm
  character(len=12) :: pre

  v = [1.0/3.0, 1234.5678, -0.001, 9999.99, 0.001, 9.999e-4, 1.0e4, 1.0e-99, 1.0e-100, 1.0e99, 2.5e100, 0.3]
  call remove_doc_files("doc_formats")
  call doc_init("doc_formats", doc, complete=.true., minimal=.false., layout=.false., debugging=.false.)
  do i=1,12
    write(nm,'("R",i0)') i
    call doc_param(doc, trim(nm), "", "", v(i))
  enddo
  call doc_param(doc, "RARR", "", "", [1.0, 2.0, 2.0, 3.0])
  call doc_param(doc, "IARRD1", "", "", [1, 2, 3], defaults=[1, 1, 1])
  call doc_param(doc, "IARRD2", "", "", [1, 2, 3, 4, 5, 6, 7, 8], defaults=[1, 1, 1, 1, 1, 1, 1, 2])
  call doc_param(doc, "RARRD", "", "", [1.0, 2.0, 3.0], defaults=[1.0, 1.0, 5.0])
  call doc_param(doc, "BLA", "", "", [.true.], like_default=.true.)
  call doc_param(doc, "DUP", "first", "", 1)
  call doc_param(doc, "DUP", "first", "", 1)
  call doc_param(doc, "DUP", "second", "", 2)
  call doc_openBlock(doc, "B1")
  call doc_param(doc, "DUP", "in a block", "", 3)
  call doc_openBlock(doc, "B2")
  call doc_param(doc, "DUP", "in a nested block", "", 3)
  call doc_closeBlock(doc, "B2")
  call doc_closeBlock(doc, "B1")
  call doc_param(doc, "W1", "  An indented description that is rather long and must be wrapped to the next line "// &
     "because it exceeds the available width for text.", "", 1)
  call doc_param(doc, "W2", "ThisIsAVeryLongWordWithoutAnySpacesThatCannotBeWrappedAtAllBecauseItIsLongerThan"// &
     "TheLineLengthAllowedByTheModule", "", 1)
  call doc_param(doc, "W3", "Line one.\nLine two.\n\nLine four after blank.", "", 1)
  call doc_param(doc, "W4", "\tTabbed start.", "", 1)
  call doc_param(doc, "A_VERY_LONG_PARAMETER_NAME_THAT_GOES_BEYOND_THE_COMMENT_COLUMN_OF_THIRTY_TWO", "desc", "", 1)
  call doc_end(doc)

  ! The values are written as the shortest strings that read back exactly, as plain numbers if between 1e-3 and
  ! 1e4 and in exponential form otherwise.  The test reads the numbers back to check that they are exactly equal.
  call read_lines("doc_formats.all", lines, n)
  do i=1,12
    write(nm,'("R",i0)') i
    pre = trim(nm)//" = "
    back = -1.0
    do n=1,max_lines
      if (index(lines(n), trim(pre)) == 1) then
        read(lines(n)(len_trim(pre)+1:), *, iostat=ios) back
        exit
      endif
    enddo
    call check(error, back == v(i), .true., more="the value of "//trim(nm)//" is read back exactly")
  enddo
  ! The exact text of every line of the file.
  expect = [ character(len=160) :: &
      '! This file was written by the model and records all non-layout or deb' // &
        'ugging parameters used at run-time.', &
      'R1 = 0.3333333333333333         !', &
      'R2 = 1234.5678                  !', &
      'R3 = -0.001                     !', &
      'R4 = 9999.99                    !', &
      'R5 = 0.001                      !', &
      'R6 = 9.999E-04                  !', &
      'R7 = 1.0E+04                    !', &
      'R8 = 1.0E-99                    !', &
      'R9 = 1.0E-100                   !', &
      'R10 = 1.0E+99                   !', &
      'R11 = 2.5E+100                  !', &
      'R12 = 0.3                       !', &
      'RARR = 1.0, 2*2.0, 3.0          !', &
      'IARRD1 = 1, 2, 3                ! default = 1, 1, 1', &
      'IARRD2 = 1, 2, 3, 4, 5, 6, 7, 8 ! default = 7*1, 2', &
      'RARRD = 1.0, 2.0, 3.0           ! default = 2*1.0, 5.0', &
      'BLA = True                      !', &
      'DUP = 1                         !', &
      '                                ! first', &
      'B1%', &
      'DUP = 3                         !', &
      '                                ! in a block', &
      'B2%', &
      'DUP = 3                         !', &
      '                                ! in a nested block', &
      '%B2', &
      '%B1', &
      'W1 = 1                          !', &
      '                                !   An indented description that is ra' // &
        'ther long and must be wrapped to the next', &
      '                                !     line because it exceeds the avai' // &
        'lable width for text.', &
      'W2 = 1                          !', &
      '                                ! ThisIsAVeryLongWordWithoutAnySpacesT' // &
        'hatCannotBeWrappedAtAllBecauseItIsLongerThanTheLineLengthAllowedByTheM' // &
        'odule', &
      'W3 = 1                          !', &
      '                                ! Line one.', &
      '                                ! Line two.', &
      '                                !', &
      '                                ! Line four after blank.', &
      'W4 = 1                          !', &
      '                                !   Tabbed start.', &
      'A_VERY_LONG_PARAMETER_NAME_THAT_GOES_BEYOND_THE_COMMENT_COLUMN_OF_THIR' // &
        'TY_TWO = 1 !', &
      '                                ! desc' ]
  call check_file(error, "doc_formats.all", expect)
  call remove_doc_files("doc_formats")
end subroutine test_formats

!> The files that are written depend on the flags that are given.  Nothing is written without a file name or a
!! documentation structure.
subroutine test_files(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(doc_type), pointer :: doc => NULL() ! The documentation structure
  character(len=line_len) :: lines(max_lines) ! The lines of the file
  character(len=*), parameter :: ext(4) = [ character(len=10) :: ".all", ".short", ".layout", ".debugging" ] !< The
                                                                         ! file name extensions
  integer :: n, k

  call remove_doc_files("doc_only_short") ; call remove_doc_files("doc_only_all")
  call remove_doc_files("doc_only_layout") ; call remove_doc_files("doc_defaults")
  call doc_init("doc_only_short", doc, minimal=.true., complete=.false., layout=.false., debugging=.false.)
  call doc_param(doc, "P1", "first", "", 1, default=2)
  call doc_param(doc, "P2", "second", "", 3, default=3)
  call doc_end(doc)
  deallocate(doc)
  call read_lines("doc_only_short.short", lines, n)
  call check(error, n, 3, more="the short file has the header and the one non-default parameter")
  call check(error, trim(lines(2)), "P1 = 1"//repeat(" ", 26)//"! default = 2", more="the short file has P1")
  call read_lines("doc_only_short.all", lines, n)
  call check(error, n, -1, more="no all file is written if only the short file is asked for")
  call read_lines("doc_only_short.layout", lines, n)
  call check(error, n, -1, more="no layout file is written if only the short file is asked for")
  call read_lines("doc_only_short.debugging", lines, n)
  call check(error, n, -1, more="no debugging file is written if only the short file is asked for")

  call doc_init("doc_only_all", doc, minimal=.false., complete=.true., layout=.false., debugging=.false.)
  call doc_param(doc, "P1", "first", "", 1, default=2)
  call doc_param(doc, "P2", "second", "", 3, default=3)
  call doc_end(doc)
  deallocate(doc)
  call read_lines("doc_only_all.all", lines, n)
  call check(error, n, 5, more="the all file has the header and the lines and descriptions of both parameters")
  call read_lines("doc_only_all.short", lines, n)
  call check(error, n, -1, more="no short file is written if only the all file is asked for")

  call doc_init("doc_only_layout", doc, minimal=.false., complete=.false., layout=.true., debugging=.false.)
  call doc_param(doc, "P1", "first", "", 1, layoutParam=.true.)
  call doc_param(doc, "P2", "second", "", 3, debuggingParam=.true.)
  call doc_end(doc)
  deallocate(doc)
  call read_lines("doc_only_layout.layout", lines, n)
  call check(error, n, 3, more="the layout file has the header and the layout parameter")
  call read_lines("doc_only_layout.debugging", lines, n)
  call check(error, n, -1, more="no debugging file is written if only the layout file is asked for")

  ! By default every file is written.
  call doc_init("doc_defaults", doc)
  call doc_param(doc, "P1", "first", "", 1)
  call doc_end(doc)
  deallocate(doc)
  do k=1,4
    call read_lines("doc_defaults"//trim(ext(k)), lines, n)
    call check(error, n >= 1, .true., more="the file is written by default: "//trim(ext(k)))
  enddo

  ! With no base name no file is made, and without a structure nothing happens.
  call doc_init("", doc)
  call doc_param(doc, "P1", "first", "", 1)
  call doc_module(doc, "MOD", "a module")
  call doc_end(doc)
  call check(error, associated(doc), .true., more="the structure exists when there is no file name")
  deallocate(doc)
  ! Only the types that do not use the structure in the declarations of their local variables are used, as those
  ! for integers, reals and times fail with an unassociated structure: the declaration of valstring in doc_param_int
  ! and the other numerical doc_param routines of src/framework/MOM_document.F90 is character(len=doc%commentColumn),
  ! which dereferences doc before the test of associated(doc).
  call doc_param(doc, "P1", "first", "", .true.)
  call doc_param(doc, "P3", "third", "", "text")
  call doc_param(doc, "P2", "second", "m")
  call doc_module(doc, "MOD", "a module")
  call doc_subroutine(doc, "MOD", "sub", "a subroutine")
  call doc_function(doc, "MOD", "fn", "a function")
  call doc_openBlock(doc, "BLK")
  call doc_closeBlock(doc, "BLK")
  call doc_end(doc)
  call check(error, associated(doc), .false., more="nothing is allocated if there is no structure")
  call remove_doc_files("doc_only_short") ; call remove_doc_files("doc_only_all")
  call remove_doc_files("doc_only_layout") ; call remove_doc_files("doc_defaults")
end subroutine test_files

!> Test the formats of numbers with many digits and large exponents, times with fractions of a second, and arrays
!! of logicals with defaults
subroutine test_extra(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(doc_type), pointer :: doc => NULL() ! The documentation structure
  character(len=160), allocatable :: expect(:) ! The expected lines of a file
  character(len=line_len) :: lines(max_lines) ! The lines of the file
  real :: v(3), back ! The test values and a value that was read back [arbitrary]
  integer :: i, n, ios, tps_old ! Indices and the ticks per second to restore
  character(len=12) :: nm
  character(len=12) :: pre

  ! The first two numbers need 16 digits, which is more than the first format that is tried for large exponents has.
  v = [1.234567890123457e150, -3.141592653589793e-120, 6.02214076e-130]
  tps_old = get_ticks_per_second()
  call set_ticks_per_second(1000)
  call remove_doc_files("doc_extra")
  call doc_init("doc_extra", doc, complete=.true., minimal=.false., layout=.false., debugging=.false.)
  do i=1,3
    write(nm,'("X",i0)') i
    call doc_param(doc, trim(nm), "", "", v(i))
  enddo
  call doc_param(doc, "TICKS", "A time with ticks", set_time(5, 1, 250), default=set_time(0))
  call doc_param(doc, "TIMEU", "A time with units", set_time(7, 0), units="s")
  call doc_param(doc, "LOGS", "Logicals", "", [.true., .true.], default=.true.)
  call doc_param(doc, "LOGF", "Logicals", "", [.false., .false.], default=.false.)
  call doc_end(doc)
  call set_ticks_per_second(tps_old)

  call read_lines("doc_extra.all", lines, n)
  do i=1,3
    write(nm,'("X",i0)') i
    pre = trim(nm)//" = "
    back = 0.0
    do n=1,max_lines
      if (index(lines(n), trim(pre)) == 1) then
        read(lines(n)(len_trim(pre)+1:), *, iostat=ios) back
        exit
      endif
    enddo
    call check(error, back == v(i), .true., more="the value of "//trim(nm)//" is read back exactly")
  enddo
  expect = [ character(len=160) :: &
      'TICKS = 1:5:250/1000            !   [[days : seconds]] default = 0:0', &
      '                                ! A time with ticks', &
      'TIMEU = 0:7                     !   [s]', &
      '                                ! A time with units', &
      'LOGS = True, True               ! default = True', &
      '                                ! Logicals', &
      'LOGF = False, False             ! default = False', &
      '                                ! Logicals' ]
  call check(error, trim(lines(1)), "! This file was written by the model and records all non-layout or deb" // &
             "ugging parameters used at run-time.", more="first line of doc_extra.all")
  do i=1,size(expect)
    call check(error, trim(lines(i+4)), trim(expect(i)), &
               more="line of doc_extra.all that starts with "//trim(expect(i)(1:5)))
  enddo
  call remove_doc_files("doc_extra")
end subroutine test_extra

end module MOM_document_tests
