!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!                                                             
!   gcm_cism_interface.F90 - part of the Community Ice Sheet Model (CISM)  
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

module gcm_cism_interface

  use glint_commandline
  use glide
  use cism_front_end

  use glint_example_clim
  use glint_main
  use gcm_to_cism_glint

  use glimmer_paramets, only: iulog
  use glimmer_log, only: write_log, GM_FATAL
  use glissade_types, only: DYCORE_GLISSADE

  ! Note: Options 0 and 1 used to be called GCM_MINIMAL_MODEL AND GCM_DATA_MODEL.
  !       'BASIC' refers to standalone CISM with a single input data file.
  !       'GLINT' refers to runs with the Glint interface, with a climate config file
  !         and one or more ice sheet config files.
  !       The 'GCM' prefix is a misnomer, in that both of these options use standalone CISM,
  !         uncoupled to a global climate model.

  integer, parameter :: GCM_BASIC_MODEL = 0
  integer, parameter :: GCM_GLINT_MODEL = 1
  integer, parameter :: GCM_CESM = 2

contains

subroutine gci_init_interface(which_gcm,g2c)

  use glint_commandline
  use glimmer_config
  use glide
  use glide_types
  use cism_parallel, only: main_task
 
  use cism_front_end 

  integer, intent(in) :: which_gcm
  type(gcm_to_cism_type) :: g2c   ! holds everything

  type(ConfigSection), pointer :: config   ! configuration stuff
  type(ConfigSection), pointer :: section  ! pointer to the section to be checked

  character(len=fname_length) :: fname_root ! root of log file name
  integer :: num_icesheet_config            ! number of ice sheet config files
  integer :: i

  ! call parallel_initialise
  
  ! Set the name of the log file
  ! Note: The log file name is constructed from the name of the config file.
  !       If there are multiple config files, the log file name is built by concatenating them.
  call glint_GetCommandline()

  fname_root = trim(commandline_configname(1))
  num_icesheet_config = size(commandline_configname)
  if (num_icesheet_config > 1) then
     do i = 2, num_icesheet_config
        fname_root = trim(fname_root)//'..'//trim(commandline_configname(i))
     enddo
  endif
  call open_log(unit=50, fname=logname(fname_root))

  ! Get the CISM dycore to be used
  ! Note: If there are multiple ice sheet config files, CISM assumes that each will use the same dycore,
  !        and gets the dycore from the first config file in the configname array.
  !       Either all instances are basic or all instances use glint; a mix is not supported.
  call ConfigRead(commandline_configname(1),config)
  call GetSection(config,section,'options')
  ! Note: GetDycore accepts the dycore as an integer (0, 2) or a name (glide, glissade); see glimmer_config.
  call GetDycore(section,g2c%whichdycore)
  if (main_task) write(iulog,*) 'CISM dycore type (0=Glide, 2=Glissade) = ', g2c%whichdycore
  if (g2c%whichdycore /= DYCORE_GLIDE .and. g2c%whichdycore /= DYCORE_GLISSADE) then
     call write_log('Error, dycore must be 0 or glide (Glide), or 2 or glissade (Glissade)', GM_FATAL)
  endif

  ! Check to see if running basic GCM or glint GCM.  Still need to add CESM GCM:
  call GetSection(config,section,'GLINT climate')

  if (associated(section)) then
     g2c%which_gcm = GCM_GLINT_MODEL
  else 
     g2c%which_gcm = GCM_BASIC_MODEL
  end if
  if (main_task) write(iulog,*) 'g2c%which_gcm (0 = basic, 1 = Glint) = ', g2c%which_gcm

  select case (g2c%which_gcm)
    case (GCM_BASIC_MODEL)
      if (g2c%whichdycore == DYCORE_GLIDE) then
         if (main_task) write(iulog,*) 'call cism_init_glide'
         call cism_init_glide(g2c%glide_model)
      else
         if (main_task) write(iulog,*) 'call cism_init_glissade'
         call cism_init_glissade(g2c%glissade_model)
      endif
 
    case (GCM_GLINT_MODEL)
      if (main_task) write(iulog,*) 'call g2c_glint_init'
      call g2c_glint_init(g2c)

    case (GCM_CESM)
      ! call gcm_glint_GetCommandline_proxy()
      ! call g2c_glint_init(g2c) 

    case default
      if (main_task) write(iulog,*) "Error -- unknown GCM type."
  end select

end subroutine gci_init_interface   

subroutine gci_run_model(g2c)

  type(gcm_to_cism_type) :: g2c 

  logical :: finished = .false.

  do while (.not. finished)
    select case (g2c%which_gcm)
      case (GCM_BASIC_MODEL)
        ! call gcm_update_model(gcm_model,cism_model)
        if (g2c%whichdycore == DYCORE_GLIDE) then
           call cism_run_glide(g2c%glide_model)
        else
           call cism_run_glissade(g2c%glissade_model)
        endif

      case (GCM_GLINT_MODEL,GCM_CESM)
!        if (main_task) write(iulog,*) "In gci_run_model, calling g2c_glint_run"
        call g2c_glint_run(g2c)
        call g2c_glint_climate_time_step(g2c)
      case default
    end select
    finished = (gci_finished(g2c))
  end do
end subroutine gci_run_model


! gci_finished is used to test status of GCM
function gci_finished(g2c) result(finished)

  type(gcm_to_cism_type) :: g2c
  logical :: finished
 
  select case (g2c%which_gcm)
    case (GCM_BASIC_MODEL)
      finished = .true.

    case (GCM_GLINT_MODEL,GCM_CESM)
      call g2c_glint_check_finished(g2c,finished)
    case default
  end select
  !if (main_task) write(iulog,*) "In gci_finished, finished = ",finished  

end function gci_finished


subroutine gci_finalize_interface(g2c)

  type(gcm_to_cism_type) :: g2c

  select case (g2c%which_gcm)
    case (GCM_BASIC_MODEL)
      if (g2c%whichdycore == DYCORE_GLIDE) then
         call cism_finalize_glide(g2c%glide_model)
      else
         call cism_finalize_glissade(g2c%glissade_model)
      endif
 
    case (GCM_GLINT_MODEL)
      call g2c_glint_end(g2c)

    case (GCM_CESM)
      ! call g2c_glint_end(g2c)
    case default
  end select

end subroutine gci_finalize_interface


end module gcm_cism_interface
