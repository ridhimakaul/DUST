!./\\\\\\\\\\\...../\\\......./\\\..../\\\\\\\\\..../\\\\\\\\\\\\\.
!.\/\\\///////\\\..\/\\\......\/\\\../\\\///////\\\.\//////\\\////..
!..\/\\\.....\//\\\.\/\\\......\/\\\.\//\\\....\///.......\/\\\......
!...\/\\\......\/\\\.\/\\\......\/\\\..\////\\.............\/\\\......
!....\/\\\......\/\\\.\/\\\......\/\\\.....\///\\...........\/\\\......
!.....\/\\\......\/\\\.\/\\\......\/\\\.......\///\\\........\/\\\......
!......\/\\\....../\\\..\//\\\...../\\\../\\\....\//\\\.......\/\\\......
!.......\/\\\\\\\\\\\/....\///\\\\\\\\/..\///\\\\\\\\\/........\/\\\......
!........\///////////........\////////......\/////////..........\///.......
!!=========================================================================
!!
!! Copyright (C) 2018-2022 Politecnico di Milano,
!!                           with support from A^3 from Airbus
!!                    and  Davide   Montagnani,
!!                         Matteo   Tugnoli,
!!                         Federico Fonte
!!
!! This file is part of DUST, an aerodynamic solver for complex
!! configurations.
!!
!! Permission is hereby granted, free of charge, to any person
!! obtaining a copy of this software and associated documentation
!! files (the "Software"), to deal in the Software without
!! restriction, including without limitation the rights to use,
!! copy, modify, merge, publish, distribute, sublicense, and/or sell
!! copies of the Software, and to permit persons to whom the
!! Software is furnished to do so, subject to the following
!! conditions:
!!
!! The above copyright notice and this permission notice shall be
!! included in all copies or substantial portions of the Software.
!!
!! THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND,
!! EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES
!! OF MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND
!! NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT
!! HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY,
!! WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING
!! FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR
!! OTHER DEALINGS IN THE SOFTWARE.
!!
!! Authors:
!!          Federico Fonte
!!          Davide Montagnani
!!          Matteo Tugnoli
!!=========================================================================

!> Module to print help and version prompts

module mod_info

use mod_version, only: &
    version, git_sha1

implicit none

!> Command line arguments
character(len=32) :: arg

contains
    
subroutine parse_command_line_arguments(program_name)
 character(len=*), intent(in) :: program_name
 integer                      :: i

 do i = 1, command_argument_count()
    call get_command_argument(i, arg)

    select case (arg)
    case ('-v', '--version')
       print '(5a)', program_name, ' version ', version, ' ', git_sha1
       stop
    case ('-h', '--help')
       call print_help(program_name)
       stop
    case default
       print '(a,a,/)', 'Unrecognized command-line option: ', arg
       call print_help(program_name)
       stop
    end select
 end do
end subroutine parse_command_line_arguments

subroutine print_help(program_name)
    character(len=*), intent(in) :: program_name

    print '(3a)', 'Usage: ', program_name, ' [OPTIONS] [FILE]'

    if ( program_name == 'dust' ) then
        print '(a)', 'Run the dust solver with FILE as input, else with "dust.in" if FILE is not given.'
    else if ( program_name == 'dust_pre' ) then
        print '(a)', 'Run the dust pre-processor with FILE as input, else with "dust_pre.in" if FILE is not given.'
    else if ( program_name == 'dust_post' ) then
        print '(a)', 'Run the dust post-processor with FILE as input, else with "dust_post.in" if FILE is not given.'
    end if

    print '(a)', ''
    print '(a)', 'Optional arguments:'
    print '(a)', ''
    print '(a)', '  -v, --version     print version information and exit'
    print '(a)', '  -h, --help        print usage information and exit'
end subroutine print_help
    
end module mod_info