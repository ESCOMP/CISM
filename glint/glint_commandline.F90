!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!                                                             
!   glint_commandline.F90 - part of the Community Ice Sheet Model (CISM)  
!                                                              
!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!
!   Copyright (C) 2005-2026
!   CISM contributors - see AUTHORS file for list of contributors
!
!   This file is part of CISM.
!   SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
!
!   Licensed under the Apache License, Version 2.0, with LLVM exceptions
!   (the "License"); you may not use this file except in compliance with
!   the License. A copy of the License is in the file LICENSE in the main
!   CISM directory; the Apache License is also available at
!
!       http://www.apache.org/licenses/LICENSE-2.0
!
!   Unless required by applicable law or agreed to in writing, software
!   distributed under the License is distributed on an "AS IS" BASIS,
!   WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
!   See the License for the specific language governing permissions and
!   limitations under the License.
!
!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

#include "config.inc"

#ifdef HAVE_2003ARGS
#define NARGS   command_argument_count()
#define GETARG  get_command_argument
#else
#define NARGS   iargc
#define GETARG  getarg
#endif


module glint_commandline

  use glimmer_global, only:fname_length

  implicit none

  character(len=5000)         :: commandline_history            !< complete command line
  character(len=fname_length), dimension(:), allocatable :: &
                                 commandline_configname         !< name of ice sheet configuration file(s)
  character(len=fname_length) :: commandline_configname_scalar  !< configuration filenames, concatenated into a single string
  character(len=fname_length) :: commandline_climatename        !< name of climate configuration file

contains

  !> get the command line and parse it
  !!
  !! \author Magnus Hagdorn
  !! \date April 2009
  !! Modified by William Lipscomb, March 2021, to allow multiple ice sheet instances,
  !!  each with its own config file.
  !! The command line should be of the form:
  !! > ./cism_driver icesheet1.config icesheet2.config climate.config
  !! There can be any number of ice sheet config files, followed by a climate config file that is listed last.
  !! Note: Although Glint supports multiple ice sheet instances (plus a climate file) on the command line,
  !!       Glimmer supports only a single instance (without a climate file).

  subroutine glint_GetCommandline()

    use cism_parallel, only: main_task
    implicit none

    integer :: numargs, nfiles
    integer :: i
    integer :: num_icesheet_config  ! number of ice sheet config files

#ifndef HAVE_2003ARGS
    integer, external :: iargc
#endif
    character(len=100) :: argument
    integer, dimension(100) :: argumentIdx
    
    ! defaults

    ! get number of arguments and file names
    numargs = NARGS

    ! reconstruct command line to store commandline_history
    call GETARG(0,commandline_history)

    do i = 1,numargs
       call GETARG(i,argument)
       commandline_history = trim(commandline_history)//" "//trim(argument)
    end do
    
    if (numargs > 0) then
       i = 0
       nfiles = 0
       ! loop over command line arguments
       do while (i < numargs)
          i = i + 1
          call GETARG(i,argument)
          ! check if it is an option
          if (argument(1:1) == '-') then
             select case (trim(argument))
             case ('-h')
                call glint_commandlineHelp()
                stop
             case default
                write(*,*) 'Unknown option ',trim(argument)
                call glint_commandlineHelp()
                stop
             end select
          else
             ! it's not an option
             nfiles = nfiles+1
             argumentIdx(nfiles) = i
          end if
       end do

       if (numargs == 1) then      ! one ice sheet config file, no climate config file
          if (.not.allocated(commandline_configname)) &
               allocate(commandline_configname(1))
          call GETARG(i,commandline_configname(1))
       elseif (numargs > 1) then  ! one or more ice sheet config files, plus a climate config file
          if (.not.allocated(commandline_configname)) &
               allocate(commandline_configname(numargs-1))
          do i = 1, numargs-1
             call GETARG(i,commandline_configname(i))
          enddo
          ! assume the climate config file is listed last
          call GETARG(numargs,commandline_climatename)
       else
          write(*,*) 'Need at least one argument'
          call glint_commandlineHelp()
          stop
       end if
    else
       write(*,*) 'Enter name of climate configuration file'
       read(*,'(a)') commandline_climatename
       !TODO - Modify to allow > 1 ice sheet config files??
       write(*,*) 'Enter name of ice sheet configuration file to be read'
       allocate(commandline_configname(1))
       read(*,'(a)') commandline_configname
    end if

    ! If running multiple instances, concatenate the ice sheet config names into a single string
    commandline_configname_scalar = trim(commandline_configname(1))
    num_icesheet_config = size(commandline_configname)
    if (num_icesheet_config > 1) then
       do i = 2, num_icesheet_config
          commandline_configname_scalar = trim(commandline_configname_scalar)//' '//trim(commandline_configname(i))
       enddo
    endif

  end subroutine glint_GetCommandline

  !> print out command line
  !!
  !! \author Magnus Hagdorn
  !! \date April 2009
  !! Modified by William Lipscomb, March 2021
  subroutine glint_PrintCommandline()

    implicit none
    integer :: i

    write(*,*) 'Entire commandline'
    write(*,*) trim(commandline_history)
    write(*,*)
    write(*,*) 'commandline_climatename:   ', trim(commandline_climatename)
    write(*,*) 'commandline_configname(s): ', trim(commandline_configname_scalar)

  end subroutine glint_PrintCommandline

  !> print help message
  !!
  !! \author Magnus Hagdorn
  !! \date April 2009
  subroutine glint_commandlineHelp()
    implicit none
    character(len=500) :: pname

    call GETARG(0,pname)

    write(*,*) 'Usage: ',trim(pname),' [options] climname cfgname'
    write(*,*) 'where [options] are'
    write(*,*) '  -h:          this message'
  end subroutine glint_commandlineHelp

end module glint_commandline

