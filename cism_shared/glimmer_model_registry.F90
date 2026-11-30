!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!
!   glimmer_model_registry.F90 - part of the Community Ice Sheet Model (CISM)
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

module glimmer_model_registry

  use glimmer_global, only: msg_length
  use glimmer_log

  implicit none
  private

  !> module for counting and registering all models (i.e., model instances for different
  !> ice sheets) included in this run
  !>
  !> The registry assigns each model a model_id (1..N); it does not depend on the
  !> model type, so it can be used by any dycore.

  ! Usage is as follows:
  !
  ! Required:
  ! - Call register_model(model%model_id) for each model in initialization (this should
  !   be called relatively early in initialization, so that model%model_id is set before
  !   it's needed)
  ! - Call deregister_model(model%model_id) for each model in finalization
  !
  ! Optional:
  ! - Call set_max_models once in initialization. If this is called, it should be called
  !   before any calls to register_model. It is optional to call this; if it is not
  !   called, things will still work correctly, but some arrays will be allocated to be
  !   larger than they need to be (based on the value of default_max_models).
  ! - Call check_num_models once in initialization. It only makes sense to call this if
  !   set_max_models was called; if it is called, it should be called after all calls to
  !   register_model. This checks that the number of calls to register_model matched the
  !   expected number as set in the call to set_max_models.

  ! default_max_models is used if set_max_models is never called
  integer, parameter :: default_max_models = 8
  integer :: max_models = default_max_models
  integer :: num_models = 0  ! number of models actually registered so far

  public :: set_max_models
  public :: register_model
  public :: check_num_models
  public :: deregister_model
  public :: get_num_models
  public :: get_max_models

contains

  subroutine set_max_models(max_models_in)
    !> Set the maximum number of models that will be used in this run.
    !>
    !> If this is called, it should be called before any calls to register_model. It is
    !> optional to call this; if it is not called, things will still work correctly, but
    !> some arrays will be allocated to be larger than they need to be (based on the value
    !> of default_max_models).
    integer, intent(in) :: max_models_in

    if (num_models > 0) then
       call write_log("Attempt to call set_max_models after register_model has already been called", &
            GM_FATAL)
    end if

    max_models = max_models_in
  end subroutine set_max_models

  subroutine register_model(model_id)
    !> Registers a model, setting its model_id.
    !>
    !> This should be called relatively early in initialization so that model_id is
    !> set before it's needed.
    integer, intent(out) :: model_id  !> identifier of this model instance (1..N)

    num_models = num_models + 1

    if (num_models > max_models) then
       ! This can happen if set_max_models gave the wrong number, or (probably more
       ! likely) if set_max_models wasn't called and so we are using the default value
       ! for max_models; in the latter case, the code should either be changed to call
       ! set_max_models, or the hard-coded default_max_models should be increased.
       call write_log("Attempt to instantiate too many instances", GM_FATAL)
    end if

    model_id = num_models
  end subroutine

  subroutine check_num_models()
    !> Checks that the number of calls to register_model matched the expected number as
    !> set in the call to set_max_models. It only makes sense to call this if
    !> set_max_models was called (and assumes that the max set there is the expected
    !> actual number of models in this run); if this is called, it should be called after
    !> all calls to register_model.
    character(len=msg_length) :: message

    if (num_models /= max_models) then
       write(message,'(a,i0,a,i0,a)') 'Number of calls to register_model (', num_models, &
            ') does not match max_models (', max_models, ')'
       call write_log(trim(message), GM_FATAL)
    end if
  end subroutine check_num_models

  subroutine deregister_model(model_id)
    !> Removes a model from the registry, resetting its model_id to 0. Normally this is
    !> done only when the model is finalised (in glide_finalise or glissade_finalise).
    !>
    !> This does NOT decrement num_models, so weird behavior could arise if trying to use
    !> num_models, call register_model, etc. after calling deregister_model. As long as
    !> deregister_model is only called at the end of the run, this shouldn't be a problem.
    integer, intent(inout) :: model_id  !> identifier of this model instance (1..N)

    if (model_id < 1 .or. model_id > num_models) then
        call write_log("Attempting to deregister a non-allocated model", GM_WARNING)
    else
        model_id = 0
    end if
  end subroutine

  integer function get_num_models()
    !> Get the number of models actually registered so far.
    !>
    !> Typically this should only be called after all calls to register_model have been
    !> made.
    get_num_models = num_models
  end function get_num_models

  integer function get_max_models()
    !> Get the maximum number of models allowed in this run.
    !>
    !> If set_max_models is called at some point in initialization, get_max_models should
    !> be called after set_max_models (otherwise get_max_models will return the default,
    !> hard-coded max).
    get_max_models = max_models
  end function get_max_models

end module glimmer_model_registry
