!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!                                                             
!   glimmer_ncparams.F90 - part of the Community Ice Sheet Model (CISM)  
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

#define NCO outfile%nc
#define NCI infile%nc

module glimmer_ncparams

  ! read netCDF I/O related configuration files
  ! written by Magnus Hagdorn, May 2004

  use glimmer_global, only: msg_length
  use glimmer_ncdf, only: glimmer_nc_meta, config_string_len

  implicit none
    
  private

  public :: glimmer_nc_readparams, default_metadata, handle_output, handle_input, configstring

  type(glimmer_nc_meta),save :: default_metadata
  character(config_string_len) :: configstring

  logical :: verbose_ncparams = .false.

contains

  !------------------------------------------------------------------------------

  subroutine glimmer_nc_readparams(funits, is_restart, config)

    ! read netCDF I/O related configuration file
    use glimmer_ncdf
    use glimmer_config
    use glimmer_global, only : fname_length

    implicit none

    type(glimmer_funits)         :: funits     ! netCDF file lists of the model instance
    integer, intent(in)          :: is_restart ! restart option (NO_RESTART, STANDARD_RESTART or HYBRID_RESTART)
    type(ConfigSection), pointer :: config     ! structure holding sections of configuration file
    
    ! local variables
    type(ConfigSection), pointer :: section
    type(glimmer_nc_output), pointer :: output => null()
    type(glimmer_nc_input), pointer :: input => null()
    type(glimmer_nc_input), pointer :: forcing => null()

    integer :: pos
    integer :: ierr
    integer :: i, n
    character(len=fname_length) :: restart_filename
    character(len=msg_length) :: message
    character(len=:), allocatable :: vars
    logical :: abort

    ! Notes on restart files:
    ! (These notes apply to standalone CISM runs; restart files are treated differently in coupled CESM runs.)
    !
    ! If a file is listed in the 'CF restart' section, then it is added to the glimmer_nc_output data structure
    !  and written at the specified frequency.
    !
    ! There should be at most one 'CF restart' section in the config file.
    ! The filename should contain the string 'restart' or '.r.'. (Coupled CESM runs use '.r.')
    !
    ! If is_restart = STANDARD_RESTART, then the file listed in 'CF restart' (provided it exists)
    !  is added to the glimmer_nc_input data structure, overriding any file listed in the 'CF input' section.
    !  The latest time slice will be read in.
    ! Thus when restarting the model, it is only necessary to set restart = 1 (i.e., STANDARD_RESTART)
    !  in the config file; it is not necesssary to change the filenames in 'CF input' or 'CF restart'.
    !
    ! If is_restart = STANDARD_RESTART and there is no 'CF restart' section, the model will abort.
    !
    ! If is_restart = HYBRID_RESTART, the file listed in 'CF input' is used to initialize the model.
    ! This file should be a restart file from a previous run (e.g., a long ice-sheet spin-up),
    !  which provides the initial ice state for the hybrid run.
    ! The differences from STANDARD_RESTART (besides the config section where the filename is given) are
    ! (1) tstep_count is set to 0, replacing the value in the CF input file.
    ! (2) The model time is set to tstart from the config file, replacing the value in the CF input file.

    ! get config string
    call ConfigAsString(config,configstring)

    ! get default meta data
    call GetSection(config,section,'CF default')
    if (associated(section)) then
       call handle_metadata(section, default_metadata, .true.)
    end if

    ! set up outputs
    call GetSection(config,section,'CF output')
    do while(associated(section))
       output => handle_output(section,output,configstring)
       if (.not.associated(funits%out_first)) then
          funits%out_first => output
       end if

       ! Check the variable list for the string '_tavg', which indicates a time-average field.
       ! If any variables contain '_tavg', then all variables in the file must have it, else the code aborts.
       ! In other words, instantaneous and time-average fields cannot be mixed in a single CF output file.

       abort = .false.
       pos = index(output%nc%vars,'_tavg')
       if (pos /= 0) then   ! at least one tavg variable is present

          ! The variables in output%nc%vars are separated by spaces. First remove any extra spaces.
          call remove_extra_spaces(output%nc%vars, vars)

          ! Check that each space is preceded by the string '_tavg'.
          n = len(vars)
          do i = 1, n
             if (vars(i:i) == ' ') then
                if (vars(i-5:i-1) /= '_tavg') then  ! the preceding variable is not a tavg variable
                   abort = .true.
                endif
             endif
          enddo

          ! Check that the final variable in the list has the '_tavg' suffix
          if (vars(n-4:n) /= '_tavg') abort = .true.

          if (abort) then
             write(message,*) 'tavg and instantaneous variables are mixed in ', trim(output%nc%filename)
             call write_log(message, GM_FATAL)
          endif

          ! Check that write_init = F, since we can't write meaningful averages at t = 0
          if (output%write_init) then
             call write_log('Please set write_init = false for the tavg output file', GM_FATAL)
          endif

       endif   ! output%nc%vars includes at least one tavg variable

       call GetSection(section%next,section,'CF output')
    end do

    ! set up restart output
    ! If there is a 'CF restart' section, the file listed there is added to the output list.
    ! Notes:
    ! (1) There should be at most one 'CF restart' section.
    ! (2) The no-variable-mixing rule applied to [CF output] files does not apply to [CF restart] files.
    !     Restart files can contain a mix of instantaneous and tavg variables if desired.

    call GetSection(config,section,'CF restart')
    if (associated(section)) then
       output => handle_output(section,output,configstring)
       if (.not.associated(funits%out_first)) then
          funits%out_first => output
       end if

       ! Make sure the filename contains 'restart'
       ! Note: CESM restart files contain '.r.' instead of 'restart'.
       !       But since they don't have a 'CF restart' section, we don't need to check here for '.r.'
       pos = index(output%nc%filename,'restart')
       if (pos == 0) then
          call write_log ('Error, filename in CF restart section should include "restart"', GM_FATAL)
       endif

       ! A standard restart reads the file named in the config file,
       !  so restart files cannot (yet) be written one file per write.
       if (output%one_file_per_write) then
          call write_log ('Error, one_file_per_write is not supported for CF restart files', GM_FATAL)
       endif
    endif

    ! Make sure that no time-average variable appears in more than one output file
    call check_duplicate_tavg(funits%out_first)

    ! set up inputs
    call GetSection(config,section,'CF input')
    do while(associated(section))
       input => handle_input(section,input)
       if (.not.associated(funits%in_first)) then
          funits%in_first => input
       end if
       call GetSection(section%next,section,'CF input')
    end do

    ! set up restart input
    if (is_restart == STANDARD_RESTART) then

       ! If there is a 'CF restart' section, the model will restart from the file listed there (if it exists).
       ! Else the model will abort.

       call GetSection(config,section,'CF restart')

       if (associated(section)) then

          ! get filename
          call GetValue(section, 'name', restart_filename)

          ! check whether a file with this name exists
          open(unit=1, file=trim(restart_filename), status='old', iostat=ierr)

          if (ierr == 0) then   ! file exists; set input pointers to the file in 'CF restart'

             ! nullify the input data structure set above
             input => null()
             funits%in_first => null()

             ! set new pointers
             input => handle_input(section,input)
             funits%in_first => input

             ! Make sure the filename contains 'restart'
             pos = index(input%nc%filename,'restart')
             if (pos == 0) then
                call write_log ('Error, filename in CF restart section should include "restart"', GM_FATAL)
             endif

             write(message,*) 'Starting from restart file:', trim(input%nc%filename)
             call write_log(message)

          else   ! file does not exist; do not reset input pointers

             write(message,*) 'Error, cannot find restart file: ', trim(restart_filename)
             call write_log(message, GM_FATAL)

          endif  ! ierr = 0 (restart file exists)

          close(unit=1)

       endif   ! associated(section)

    endif  ! is_restart

    ! setup forcings
    call GetSection(config,section,'CF forcing')
    do while(associated(section))
       forcing => handle_forcing(section,forcing)
       if (.not.associated(funits%frc_first)) then
          funits%frc_first => forcing
       end if
       call GetSection(section%next,section,'CF forcing')
    end do

    output => null()
    input => null()
    forcing => null()

  end subroutine glimmer_nc_readparams

  !==================================================================================
  ! private procedures

  !------------------------------------------------------------------------------

  subroutine check_duplicate_tavg(first)

    ! Abort if any time-average variable (i.e., a name ending in '_tavg') appears in more than
    !  one output file, including restart files.
    ! Each tavg variable is accumulated in a single model array. If the variable were listed
    !  in two files, it would be accumulated twice per timestep, and the averages would be wrong.
    ! Note: The check is based on the variable lists in the config file (vars_copy).
    !       Variables added by expanding the 'restart' keyword are not checked,
    !       but restart files normally contain only instantaneous variables.

    use glimmer_ncdf
    use glimmer_log
    implicit none

    type(glimmer_nc_output), pointer :: first   ! first element of the output list

    type(glimmer_nc_output), pointer :: oc_a, oc_b
    character(len=glimmer_nc_vars_len+2) :: list_a, list_b
    integer :: i1, i2, n

    oc_a => first
    do while (associated(oc_a))

       ! Pad the list with spaces, so each variable name is preceded and followed by a space
       list_a = ' '//trim(adjustl(oc_a%nc%vars_copy))//' '
       n = len_trim(list_a)

       ! Loop over the variable names in list_a
       i1 = 1
       do
          do while (i1 <= n)
             if (list_a(i1:i1) /= ' ') exit
             i1 = i1 + 1
          end do
          if (i1 > n) exit
          i2 = i1 + index(list_a(i1:), ' ') - 2   ! last character of this name

          if (i2 - i1 + 1 >= 5) then
             if (list_a(i2-4:i2) == '_tavg') then

                ! Look for the same name in the output files later in the list
                oc_b => oc_a%next
                do while (associated(oc_b))
                   list_b = ' '//trim(adjustl(oc_b%nc%vars_copy))//' '
                   if (index(list_b, ' '//list_a(i1:i2)//' ') /= 0) then
                      call write_log('Error: time-average variable '//list_a(i1:i2)// &
                           ' is listed in more than one output file:')
                      call write_log('  '//trim(oc_a%nc%filename))
                      call write_log('  '//trim(oc_b%nc%filename))
                      call write_log('Each tavg variable may appear in only one output file', GM_FATAL)
                   end if
                   oc_b => oc_b%next
                end do

             end if
          end if

          i1 = i2 + 2
       end do

       oc_a => oc_a%next
    end do

  end subroutine check_duplicate_tavg
  !==================================================================================

  subroutine handle_metadata(section,metadata, default)
    use glimmer_ncdf
    use glimmer_config
    implicit none
    type(ConfigSection), pointer :: section
    type(glimmer_nc_meta) ::metadata
    logical :: default

    !EIB! from gc2, may have been replaced by glimmer_version about, or vice versa??

    character(len=100), external :: glimmer_version_char

    ! local variables
    character(len=8) :: date
    character(len=10) :: time

    if (.not.default) then
       metadata%title = trim(default_metadata%title)
       metadata%institution = trim(default_metadata%institution)
       metadata%references = trim(default_metadata%references)
       metadata%comment = trim(default_metadata%comment)
    end if

    call GetValue(section,'title',metadata%title)
    call GetValue(section,'institution',metadata%institution)
    call GetValue(section,'references',metadata%references)
    call GetValue(section,'comment',metadata%comment)

    if (default) then
       call date_and_time(date,time)
       !EIB!metadata%source = 'Generated by '//trim(glimmer_version)
       metadata%source = 'Generated by '//trim(glimmer_version_char())
       write(metadata%history,fmt="(a4,'-',a2,'-',a2,' ',a2,':',a2,':',a6,' : ',a)") date(1:4),date(5:6),date(7:8),&
            !EIB!time(1:2),time(3:4),time(5:10),trim(glimmer_version)
            time(1:2),time(3:4),time(5:10),trim(glimmer_version_char())
    else
       metadata%source = trim(default_metadata%source)
       metadata%history = trim(default_metadata%history)
    end if

  end subroutine handle_metadata
  
  !------------------------------------------------------------------------------

  function handle_output(section, output, configstring)

    use glimmer_ncdf
    use glimmer_config
    use glimmer_log
    use glimmer_global, only: dp

    implicit none

    type(ConfigSection), pointer :: section
    type(glimmer_nc_output), pointer :: output
    type(glimmer_nc_output), pointer :: handle_output
    character(*),intent(in) :: configstring
    character(10) :: mode_str, xtype_str

    handle_output => add(output)
    
    mode_str = ''
    xtype_str = 'real'

    ! get filename and other info from config file
    call GetValue(section, 'name', handle_output%nc%filename)
    call GetValue(section, 'stop', handle_output%end_write)
    call GetValue(section, 'frequency', handle_output%freq)
    call GetValue(section, 'variables', handle_output%nc%vars)
    call GetValue(section, 'write_init', handle_output%write_init)
    call GetValue(section, 'external_control', handle_output%external_control)
    call GetValue(section, 'one_file_per_write', handle_output%one_file_per_write)
    call GetValue(section, 'mode', mode_str)
    call GetValue(section, 'xtype', xtype_str)

    ! handle mode field
    if (trim(mode_str)=='append' .or. trim(mode_str)=='APPEND') then
       handle_output%append = .true.
    else
       handle_output%append = .false.
    end if

    ! handle xtype field
    if (trim(xtype_str)=='real' .or. trim(xtype_str)=='REAL') then
       handle_output%default_xtype = NF90_REAL
    else if (trim(xtype_str)=='double' .or. trim(xtype_str)=='DOUBLE') then
       handle_output%default_xtype = NF90_DOUBLE
    else
       call write_log('Error, unknown xtype, must be real or double [netCDF output]',GM_FATAL)
    end if  

    ! add config data
    handle_output%metadata%config = trim(configstring)

    ! Make copy of variables for future reference
    handle_output%nc%vars_copy = handle_output%nc%vars

    ! Variables ending in '_tavg_sum' hold the running sums of time averages. They are for restart files only,
    !  and are added automatically to the restart variable list for each '_tavg' field in an output file.
    if (index(trim(handle_output%nc%vars)//' ', '_tavg_sum ') /= 0) then
       call write_log('Variables ending in _tavg_sum should not be listed in [CF output]: '// &
            'they are for restart files only, and are added automatically', GM_FATAL)
    end if

    ! get metadata
    call handle_metadata(section, handle_output%metadata, .false.)
    if (handle_output%nc%filename(1:1) == ' ') then
       call write_log('Error, no file name specified [netCDF output]',GM_FATAL)
    end if

    if (handle_output%external_control) then
       call write_log('External output control: '//trim(handle_output%nc%filename))
    end if
    if (handle_output%one_file_per_write) then
       handle_output%base_filename = handle_output%nc%filename
       call write_log('One file per write: '//trim(handle_output%nc%filename))
    end if

  end function handle_output
  
  !------------------------------------------------------------------------------

  function handle_input(section, input)

    use glimmer_ncdf
    use glimmer_config
    use glimmer_log
    use glimmer_filenames, only : filenames_inputname !EIB! not in lanl, which is newer?
    implicit none

    type(ConfigSection), pointer :: section
    type(glimmer_nc_input), pointer :: input
    type(glimmer_nc_input), pointer :: handle_input

    handle_input=>add(input)
    
    ! get filename
    call GetValue(section, 'name', handle_input%nc%filename)
    call GetValue(section, 'time', handle_input%get_time_slice)
    
    handle_input%current_time = handle_input%get_time_slice

    if (handle_input%nc%filename(1:1) == ' ') then
       call write_log('Error, no file name specified [netCDF input]',GM_FATAL)
    end if
    
    handle_input%nc%filename = trim(filenames_inputname(handle_input%nc%filename))

  end function handle_input

  !------------------------------------------------------------------------------

  function handle_forcing(section, forcing)

    use glimmer_ncdf
    use glimmer_config
    use glimmer_log
    use glimmer_filenames, only : filenames_inputname
    implicit none
    type(ConfigSection), pointer :: section
    type(glimmer_nc_input), pointer :: forcing
    type(glimmer_nc_input), pointer :: handle_forcing
    character(len=msg_length) :: message

    handle_forcing=>add(forcing)
    
    ! get filename and other info
    call GetValue(section,'name',handle_forcing%nc%filename)
    call GetValue(section,'time',handle_forcing%get_time_slice)  ! MJH don't think we'll use 'time' keyword in the forcing config
                                                                 ! section
    call GetValue(section,'time_offset',handle_forcing%time_offset)
    call GetValue(section,'nyear_cycle',handle_forcing%nyear_cycle)
    call GetValue(section,'time_start_cycle',handle_forcing%time_start_cycle)

    ! if shuffle_file is present, then read an ASCII file with a shuffled list of forcing years
    call GetValue(section,'shuffle_file', handle_forcing%shuffle_file)

    ! if read_once = true, then read in all time slices just once, at initialization
    call GetValue(section,'read_once', handle_forcing%read_once)

    handle_forcing%current_time = handle_forcing%get_time_slice

    if (handle_forcing%nc%filename(1:1)==' ') then
       call write_log('Error, no file name specified [netCDF forcing]',GM_FATAL)
    else
       write(message,*) 'Forcing file: ', trim(handle_forcing%nc%filename)
       call write_log(message)
       if (handle_forcing%time_offset /= 0) then
          write(message,*) '   time offset:', handle_forcing%time_offset
          call write_log(message)
       endif
       if (handle_forcing%nyear_cycle > 0) then
          write(message,*) '   time_start_cycle:', handle_forcing%time_start_cycle
          call write_log(message)
          write(message,*) '   nyear_cycle:', handle_forcing%nyear_cycle
          call write_log(message)
       endif
       if (trim(handle_forcing%shuffle_file) /= '') then
          write(message,*) '   shuffle_file: ', trim(handle_forcing%shuffle_file)
          call write_log(message)
       endif
       if (handle_forcing%read_once) then
          call write_log('All time slices will be read just once, at initialization')
       endif
    end if

    handle_forcing%nc%filename = trim(filenames_inputname(handle_forcing%nc%filename))

  end function handle_forcing

  !------------------------------------------------------------------------------

  subroutine remove_extra_spaces(string, new_string)

    ! Given a string, return a string without leading or trailing spaces
    ! and without any extra (2 or more together) intermediate spaces
    ! Could move this subroutine to glimmer_utils if it were called from other modules.

    use cism_parallel, only: main_task

    ! arguments
    character(len=*), intent(in) :: string
    character(len=:), allocatable, intent(out) :: new_string

    ! local variables
    integer :: i, imax

    if (verbose_ncparams .and. main_task) write(6,*) 'Input string:', len(string), string

    ! Remove any leading or trailing spaces
    new_string = trim(adjustl(string))   ! adjustl moves leading spaces to the end
    if (main_task) write(6,*) 'After removing leading and trailing spaces: ', new_string, len(new_string)

    ! Remove any extra spaces in the remaining string.
    ! The final string will have only one space between any two substrings without spaces.
    i = 1
    imax = len(new_string)
    do while (i < imax)
       if (new_string(i:i) == ' ') then
          if (new_string(i+1:i+1) == ' ') then  ! remove the extra space
             new_string = new_string(1:i) // new_string(i+2:len(new_string))
             if (verbose_ncparams .and. main_task) write(6,*) 'After space removal: ', new_string, len(new_string)
             imax = imax - 1
          else   ! increment i
             i = i+1
          endif
       else   ! increment i
          i = i+1
       endif
    enddo
    if (verbose_ncparams .and. main_task) then
       write(6,*) 'Output string: ', new_string, len(new_string)
    endif

  end subroutine remove_extra_spaces

  !------------------------------------------------------------------------------

end module glimmer_ncparams
