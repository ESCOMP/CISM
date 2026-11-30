!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!                                                             
!   glide_stop.F90 - part of the Community Ice Sheet Model (CISM)  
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

module glide_stop

  use glimmer_global, only: msg_length
  use glimmer_model_registry, only : deregister_model

  implicit none

  !> module containing finalisation of glide
  !> this subroutine had to be split out from glide.f90 to avoid circular dependencies

contains

  subroutine glide_finalise(model,forcewrite_arg)

    !> finalise model instance

    use glimmer_ncio
    use glimmer_log
    use glide_types
    use glide_io
    use cism_profile
    implicit none
    type(glide_global_type) :: model                 !> model instance
    logical, optional, intent(in) :: forcewrite_arg  !> if true, then force a write to output files
    character(len=msg_length) :: message

    logical :: forcewrite         !> if true, then force a write to output files

    forcewrite = .false.

    ! force write to output files if specified by the optional input argument
    if (present(forcewrite_arg)) then
       forcewrite = forcewrite_arg
    end if

    ! force write to output files if set by a model option
    if (model%options%forcewrite_final) then
       forcewrite = .true.
    endif

    call glide_io_writeall(model, model, forcewrite)

    call closeall_in(model%funits)
    call closeall_out(model%funits)

    call glide_deallocarr(model)
    call deregister_model(model%model_id)

    ! write some statistics
    call write_log('Some Stats')
    write(message,*) 'Maximum temperature iterations: ',model%temper%niter
    call write_log(message)

    ! close profile
#if (defined PROFILING || defined CCSMCOUPLED || defined CESMTIMERS)
    call profile_close(model%profile)
#endif

  end subroutine glide_finalise

end module glide_stop
