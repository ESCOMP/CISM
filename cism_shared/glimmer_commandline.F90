!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!                                                             
!   glimmer_commandline.F90 - part of the Community Ice Sheet Model (CISM)  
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

!> parsing common command line arguments
module glimmer_commandline

  use glimmer_global, only: fname_length

  use cism_parallel, only: main_task

  implicit none

  character(len=5000)         :: commandline_history     !< complete command line
  character(len=fname_length) :: commandline_configname  !< name of the configuration file

contains

  !> get the command line and parse it
  !!
  !! \author Magnus Hagdorn
  !! \date April 2009
  subroutine glimmer_GetCommandline()

    implicit none

    integer numargs,nfiles
    integer :: i
#ifndef HAVE_2003ARGS
    integer, external :: iargc
#endif
    character(len=100) :: argument
    integer, dimension(100) :: argumentIdx
    
    ! defaults

    if (main_task) then
       ! get number of arguments and file names
       numargs = NARGS
       ! reconstruct command line to store commandline_history
       call GETARG(0,commandline_history)
       do i=1,numargs
          call GETARG(i,argument)
          commandline_history = trim(commandline_history)//" "//trim(argument)
       end do
    
       if (numargs > 0) then
          i=0
          nfiles = 0
          ! loop over command line arguments
          do while (i < numargs)
             i = i + 1
             call GETARG(i,argument)
             ! check if it is an option
             if (argument(1:1) == '-') then
                select case (trim(argument))
                case ('-h')
                   call glimmer_commandlineHelp()
                   stop
                case default
                   write(*,*) 'Unkown option ',trim(argument)
                   call glimmer_commandlineHelp()
                   stop
                end select
             else
                ! it's not an option
                nfiles = nfiles+1
                argumentIdx(nfiles) = i
             end if
          end do
          if (nfiles > 0) then
             call GETARG(argumentIdx(1),commandline_configname)
          else
             write(*,*) 'Need at least one argument'
             call glimmer_commandlineHelp()
             stop
          end if
       else
          write(*,*) 'Enter name of GLIDE configuration file to be read'
          read(*,'(a)') commandline_configname
          !       commandline_configname = 'hump.config'
       end if   ! numargs > 0
    end if      ! main_task

  end subroutine glimmer_GetCommandline

  !> print out command line
  !!
  !! \author Magnus Hagdorn
  !! \date April 2009
  subroutine glimmer_PrintCommandline()

    implicit none

    if (main_task) then
       write(*,*) 'Entire commandline'
       write(*,*) trim(commandline_history)
       write(*,*)
       write(*,*) 'commandline_configname:  ', trim(commandline_configname)
    endif
  end subroutine glimmer_PrintCommandline

  !> print help message
  !!
  !! \author Magnus Hagdorn
  !! \date April 2009
  subroutine glimmer_commandlineHelp()

    implicit none
    character(len=500) :: pname

    call GETARG(0,pname)

    if (main_task) then
       write(*,*) 'Usage: ',trim(pname),' [options] cfgname'
       write(*,*) 'where [options] are'
       write(*,*) '  -h:          this message'
    endif
  end subroutine glimmer_commandlineHelp
end module glimmer_commandline
