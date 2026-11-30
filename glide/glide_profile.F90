!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!                                                             
!   glide_profile.F90 - part of the Community Ice Sheet Model (CISM)  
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

  ! This module and (cism_profile.F90) is needed for both the Glimmer 1.x profiling functionality 
  ! and the newer GPTL profiling functionality added by Pat Worley during the SEACISM project.
  ! When GPTL profiling is enabled some of the below routines are used and others
  ! are ifdef'ed out to allow GPTL-enabled versions to be used instead.
  ! Currently, the old Glimmer 1.x profiling functionality does nothing more than
  ! print the total run time, and should eventually be deprecated, at which point
  ! the glide_profile.F90 and cism_profile.F90 modules could be cleaned up.

module glide_profile

  ! profiling for glide

  implicit none

contains

  subroutine glide_prof_init(model)

    ! initialise glide profiling
    use cism_profile
    use glide_types
    implicit none

    type(glide_global_type) :: model        !> model instance

    if (model%profile%profile_unit == 0) then
       call profile_init(model%profile,'glide.profile')
#if (defined PROFILING && ! defined CCSMCOUPLED && ! defined CESMTIMERS)
       write(model%profile%profile_unit,*) '# take a profile every ',model%numerics%profile_period,' time steps'
#endif
    end if

    ! registering glide profiles
    model%glide_prof%geomderv    = profile_register(model%profile,'horizontal derivatives')
    model%glide_prof%hvelos      = profile_register(model%profile,'horizontal velocities')
    model%glide_prof%ice_mask1   = profile_register(model%profile,'ice mask 1')
    model%glide_prof%temperature = profile_register(model%profile,'temperature')
    model%glide_prof%ice_evo     = profile_register(model%profile,'ice evolution')
    model%glide_prof%ice_mask2   = profile_register(model%profile,'ice mask 2')
    model%glide_prof%isos_water  = profile_register(model%profile,'isostasy water')
    model%glide_prof%isos        = profile_register(model%profile,'isostasy')
  end subroutine glide_prof_init
  
  subroutine glide_prof_start(model,profn)
    !> start logging profile
    use cism_profile
    use glide_types
    implicit none
    type(glide_global_type) :: model        !> model instance
    integer, intent(in)     :: profn        !> profile number

    call profile_start(model%profile,profn)
  end subroutine glide_prof_start

  subroutine glide_prof_stop(model,profn)
    !> write message to profile
    use cism_profile
    use glide_types
    implicit none
    type(glide_global_type) :: model        !> model instance
    integer, intent(in)     :: profn        !> profile number
    
    !local variables
    character (len=20) :: timestring

    call profile_stop(model%profile,profn)
    if (mod(model%numerics%tstep_count,model%numerics%profile_period)==0) then
       write(timestring,*) real(model%numerics%time)
       call profile_log(model%profile,profn,trim(timestring))
    end if
  end subroutine glide_prof_stop
end module glide_profile
