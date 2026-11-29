!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!                                                             
!   glad_main.F90 - part of the Community Ice Sheet Model (CISM)  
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

module glad_main

  ! This module provides an interface to GCMs in the case where fields have already been
  ! downscaled to the ice sheet grid (and the GCM does its own upscaling from the ice
  ! sheet grid to the land grid).
  !
  ! This only provides code for the SMB case, not for the PDD case.

  use glimmer_global, only: dp, fname_length, msg_length
  use glad_type
  use glimmer_physcon, only: hours2seconds, set_year_length
  use glimmer_config
  use glimmer_filenames, only : process_path
  use glad_input_averages, only : get_av_start_time, accumulate_averages, &
       calculate_averages, reset_glad_input_averages, averages_okay_to_restart
  use glimmer_model_registry, only : set_max_models, check_num_models
  use glimmer_paramets, only: iulog, GLC_DEBUG, unphys_val
  use cism_parallel, only: main_task, this_rank

  implicit none
  private
  
  ! ------------------------------------------------------------
  ! glad_params derived type definition
  ! This is where default values are set.
  ! ------------------------------------------------------------

  type, public :: glad_params 

     !> Derived type containing parameters relevant to all instances of 
     !> the model - i.e. those parameters which pertain to the global model. 

     ! Ice model instances --------------------------------------

     integer                                   :: ninstances = 1       !> Number of ice model instances
     character(fname_length),pointer,dimension(:) :: config_fnames => null()    ! array of config filenames
     type(glad_instance),pointer,dimension(:) :: instances  => null() !> Array of glimmer\_instances

     ! Global model parameters ----------------------------------

     integer  :: tstep_mbal = 1        !> Mass-balance timestep (hours)
     integer  :: start_time            !> Time of first call to glad (hours)
     integer  :: time_step             !> Calling timestep of global model (hours)

     ! Parameters that can be set by the GCM calling Glad

     logical  :: gcm_restart = .false. !> If true, restart the model from a GCM restart file
     integer  :: gcm_fileunit = 99     !> Fileunit specified by GCM for reading config files

  end type glad_params

  !---------------------------------------------------------------------------------------
  ! Use of the routines here:
  !
  ! NOTE(wjs, 2015-03-24) I think this is going to need some rework in order to handle
  ! multiple instances the way I'm planning to do it in CESM, with the coupler managing
  ! these multiple instances: I think we're going to want a totally separate glad
  ! instance for each ice sheet instance. Then some of these initialization routines
  ! could be combined.
  !
  ! In model initialization:
  ! - Call glad_initialize once
  ! - Call glad_initialize_instance once per instance
  ! - Call glad_get_grid_size once per instance
  !   (this is needed so that the caller can allocate arrays appropriately)
  ! - Call glad_get_initial_outputs once per instance
  ! - Call glad_initialization_wrapup once
  !
  ! In the model run loop:
  ! - Call glad_gcm once per instance
  !---------------------------------------------------------------------------------------
  
  public :: glad_initialize
  public :: glad_initialize_instance
  public :: glad_get_grid_size
  public :: glad_get_nzocn
  public :: glad_get_initial_outputs
  public :: glad_initialization_wrapup

  public :: glad_get_grid_indices
  public :: glad_get_lat_lon
  public :: glad_get_areas
  
  public :: glad_gcm

  public :: glad_okay_to_restart

  public :: end_glad
  
  logical, parameter :: verbose_glad = .false.

  !---------------------------------------------------------------------------------------
  ! Some notes on coupling to the Community Earth System Model (CESM).  These may be applicable
  ! for coupling to other GCMs:
  !
  ! When coupled to CESM, Glad receives several fields from the coupler on the ice sheet grid:
  !   qsmb = surface mass balance (kg/m^2/s)
  !   tsfc = surface ground temperature (deg C)
  !   salinity = ocean salinity at one or more ocean levels (g/kg)
  !   tocn = ocean temperature at one or more levels (deg K)
  ! Both qsmb and tsfc are computed in the CESM land model.
  ! Both salinity and tocn are computed in the CESM ocean model.
  ! Seven fields are returned to CESM on the ice sheet grid:
  !   ice_covered = whether a grid cell is ice-covered [0,1]
  !   topo = surface elevation (m)
  !   hflx = heat flux from the ice interior to the surface (W/m^2)
  !   rofi = ice runoff (i.e., calving) (kg/m^2/s)
  !   rofl = liquid runoff (i.e., basal melting; the land model handles sfc runoff) (kg/m^2/s)
  !   ice_sheet_grid_mask = mask of ice sheet grid coverage
  !      ice_sheet_grid_mask is non-zero wherever CISM is operating - i.e., grid cells with
  !      icesheet or bare land (but not ocean).
  !
  ! The land model has the option to update its ice coverage and surface elevation, given
  ! the fields returned from Glad.
  !
  !---------------------------------------------------------------------------------------
  
contains

  subroutine glad_initialize(params, time_step, paramfile, daysinyear, start_time, &
                             gcm_restart, gcm_debug, gcm_fileunit)

    ! Initialize the model for runs coupled to a GCM. This routine initializes variables
    ! shared between instances. See above for documentation of the full initialization
    ! sequence.

    ! Subroutine argument declarations --------------------------------------------------------
    
    type(glad_params),              intent(inout) :: params      !> parameters to be set
    integer,                           intent(in)  :: time_step   !> Timestep of calling model (hours)
    character(*),dimension(:),         intent(in)  :: paramfile   !> array of configuration filenames.
    integer,                  optional,intent(in)  :: daysinyear  !> Number of days in the year
    integer,                  optional,intent(in)  :: start_time  !> Time of first call to glad (hours)
    logical,                  optional,intent(in)  :: gcm_restart ! logical flag to restart from a GCM restart file
    logical,                  optional,intent(in)  :: gcm_debug   ! logical flag from GCM to output debug information
    integer,                  optional,intent(in)  :: gcm_fileunit! fileunit for reading config files
    
    ! Begin subroutine code --------------------------------------------------------------------


    if (present(gcm_debug)) then
       GLC_DEBUG = gcm_debug
    endif

    if (GLC_DEBUG .and. main_task) then
       write(iulog,*) 'Initializing glad'
    end if

    ! Initialise start time and calling model time-step (time_step = integer number of hours)
    ! We ignore t=0 by default 

    params%time_step = time_step

    ! Note: start_time = nhour_glad = 0 for an initial run.
    !       Does this create problems given that Glad convention is to ignore t = 0?

    if (present(start_time)) then
       params%start_time = start_time
    else
       params%start_time = time_step
    end if

    params%gcm_restart = .false.
    if (present(gcm_restart)) then
       params%gcm_restart = gcm_restart
    endif

    params%gcm_fileunit = 99
    if (present(gcm_fileunit)) then
       params%gcm_fileunit = gcm_fileunit
    endif

    if (GLC_DEBUG .and. main_task) then
       write(iulog,*) 'time_step     =', params%time_step
       write(iulog,*) 'start_time    =', params%start_time
    end if

    ! Initialise year-length -------------------------------------------------------------------

    if (present(daysinyear)) then
       call set_year_length(daysinyear)
    end if

    ! ---------------------------------------------------------------
    ! Determine how many instances there are, according to what
    ! configuration files we've been provided with
    ! ---------------------------------------------------------------

    if (GLC_DEBUG .and. main_task) then
       write(iulog,*) 'paramfile(s) =', paramfile
    end if

    params%ninstances = size(paramfile)
    allocate(params%config_fnames(params%ninstances))
    params%config_fnames(:) = paramfile(:)

    allocate(params%instances(params%ninstances))

    call set_max_models(params%ninstances)

    if (GLC_DEBUG .and. main_task) then
       write(iulog,*) 'Number of instances =', params%ninstances
    end if

  end subroutine glad_initialize

  !===================================================================

  subroutine glad_initialize_instance(params, instance_index, gcm_restart_file, &
       my_forcing_start_time, test_coupling)

    ! Initialize one instance in the params structure. See above for documentation of
    ! the full initialization sequence.

    use glad_initialise, only : glad_i_initialise_gcm
    
    ! Subroutine argument declarations --------------------------------------------------------

    type(glad_params) , intent(inout)        :: params          !> parameters to be set
    integer           , intent(in)           :: instance_index  !> index of current ice sheet instance
    character(len=*)  , intent(in), optional :: gcm_restart_file ! restart filename for a GCM restart (ignored if not doing a
                                                                 ! restart)
    integer           , intent(in), optional :: my_forcing_start_time
    logical           , intent(in), optional :: test_coupling   !> if true, force frequent coupling for testing purposes

    ! Internal variables -----------------------------------------------------------------------

    integer :: forcing_start_time
    type(ConfigSection), pointer :: instance_config
    
    ! Begin subroutine code --------------------------------------------------------------------

    if (GLC_DEBUG .and. main_task) then
       write(iulog,*) 'Read config file and initialize instance #', instance_index
    end if

    call ConfigRead(process_path(params%config_fnames(instance_index)),&
         instance_config, params%gcm_fileunit)

    if (present(my_forcing_start_time)) then
       forcing_start_time = my_forcing_start_time
    else
       forcing_start_time = params%start_time
    end if

    call glad_i_initialise_gcm(instance_config,     params%instances(instance_index), &
                               forcing_start_time,  params%time_step, &
                               params%gcm_restart,  gcm_restart_file, &
                               test_coupling )

  end subroutine glad_initialize_instance

  !===================================================================

  subroutine glad_get_grid_size(params, instance_index, &
       ewn,     nsn,     npts, &
       ewn_tot, nsn_tot, npts_tot)

    ! Get the size of a grid corresponding to this instance.
    !
    ! Returns both the size of local arrays (ewn, nsn, npts) and the size of global arrays
    ! (ewn_tot, nsn_tot, npts_tot).
    !
    ! The size is returned withOUT halo cells - note that the other routines here assume
    ! that inputs and outputs do not have halo cells.
    !
    ! The caller can then allocate arrays (inputs to and outputs from glad) with size
    ! (ewn, nsn).

    type(glad_params), intent(in) :: params
    integer, intent(in) :: instance_index  ! index of current ice sheet instance
    integer, intent(out) :: ewn  ! number of east-west points owned by this proc (first dimension of arrays)
    integer, intent(out) :: nsn  ! number of north-south points owned by this proc (second dimension of arrays)
    integer, intent(out) :: npts ! total number of points owned by this proc
    integer, intent(out) :: ewn_tot ! total number of east-west points in grid
    integer, intent(out) :: nsn_tot ! total number of north-south points in grid
    integer, intent(out) :: npts_tot ! total number of points in grid
    
    type(parallel_type) :: parallel         ! info for parallel communication

    ! Copy parallel info for this instance from the parallel derived type

    parallel = params%instances(instance_index)%model%parallel

    ewn = parallel%own_ewn
    nsn = parallel%own_nsn
    npts = ewn * nsn

    ewn_tot = parallel%global_ewn
    nsn_tot = parallel%global_nsn
    npts_tot = ewn_tot * nsn_tot

  end subroutine glad_get_grid_size

  !===================================================================

  subroutine glad_get_nzocn(params, instance_index, nzocn)

    ! Get nzocn (the number of ocean levels, needed for ocean coupling fields)
    ! corresponding to this instance.

    use glissade_types, only : get_nzocn

    type(glad_params), intent(in) :: params
    integer, intent(in) :: instance_index  ! index of current ice sheet index
    integer, intent(out) :: nzocn  ! number of ocean levels, needed for ocean coupling fields

    nzocn = get_nzocn(params%instances(instance_index)%model)

  end subroutine glad_get_nzocn

  !===================================================================
  
  subroutine glad_get_initial_outputs(params,         instance_index,        &
                                      ice_covered,    topo,                  &
                                      rofi,           rofl,           hflx,  &
                                      ice_sheet_grid_mask,                   &
                                      output_flag)

    ! Get initial outputs for one instance. See above for documentation of the full
    ! initialization sequence.
    !
    ! Output arrays are assumed to NOT have halo cells.

    ! Subroutine argument declarations --------------------------------------------------------

    type(glad_params),               intent(in)    :: params
    integer,                         intent(in)    :: instance_index  !> index of current ice sheet instance

    real(dp),dimension(:,:),intent(out) :: ice_covered  ! whether each grid cell is ice-covered [0,1]
    real(dp),dimension(:,:),intent(out) :: topo         ! output surface elevation (m)
    real(dp),dimension(:,:),intent(out) :: hflx         ! output heat flux (W/m^2, positive down)
    real(dp),dimension(:,:),intent(out) :: rofi         ! output ice runoff (kg/m^2/s = mm H2O/s)
    real(dp),dimension(:,:),intent(out) :: rofl         ! output liquid runoff (kg/m^2/s = mm H2O/s)
    real(dp),dimension(:,:),intent(out) :: ice_sheet_grid_mask !mask of ice sheet grid coverage
    
    logical,                  optional,intent(out) :: output_flag !> Flag to show output set (provided for consistency)

    ! Begin subroutine code --------------------------------------------------------------------

    call glad_set_output_fields(params%instances(instance_index), &
         ice_covered, topo, rofi, rofl, hflx, &
         ice_sheet_grid_mask)
    
    if (present(output_flag)) output_flag = .true.

  end subroutine glad_get_initial_outputs
  
  !===================================================================
  
  subroutine glad_initialization_wrapup(params, ice_dt)

    type(glad_params),              intent(inout) :: params      !> parameters to be set
    integer,                  optional,intent(out) :: ice_dt      !> Ice dynamics time-step in hours

    ! Wrapup glad initialization - perform error checks, etc. See above for documentation
    ! of the full initialization sequence

    call check_num_models()

    ! Check that all mass-balance time-steps are the same length and
    ! assign that value to the top-level variable

    params%tstep_mbal = check_mbts(params%instances(:)%mbal_tstep)

    if (present(ice_dt)) then
       ice_dt = check_mbts(params%instances(:)%ice_tstep)
    end if

    if (GLC_DEBUG .and. main_task) then
       write(iulog,*) 'tstep_mbal =', params%tstep_mbal
       write(iulog,*) 'start_time =', params%start_time
       write(iulog,*) 'time_step =',  params%time_step
       if (present(ice_dt)) write(iulog,*) 'ice_dt =', ice_dt
    end if

    ! Check time-steps divide into one another appropriately.

    if (.not. (mod (params%tstep_mbal, params%time_step) == 0)) then
       call write_log('The mass-balance timestep must be an integer multiple of the forcing time-step', &
                       GM_FATAL,__FILE__,__LINE__)
    end if
    

  end subroutine glad_initialization_wrapup

  !===================================================================
  
  subroutine glad_get_grid_indices(params, instance_index, &
                                   global_indices, local_indices)

    ! Get 1-d indices for each grid cell.
    !
    ! The global indices are unique across all tasks (i.e., the global grid). The local
    ! indices go from 1 .. ncells on each task. The global indices increase going from
    ! left to right, and then from bottom to top. So the indices for the bottom
    ! (southernmost) row go 1 .. (# east-west points), etc. The local indices go in the
    ! same order.
    !
    ! The global_indices and local_indices arrays should NOT include halo cells. The
    ! returned indices also ignore halo cells.

    ! Subroutine argument declarations --------------------------------------------------------

    type(glad_params), intent(in) :: params
    integer, intent(in) :: instance_index  ! index of current ice sheet index
    integer, intent(out) :: global_indices(:,:)
    integer, intent(out) :: local_indices(:,:)

    ! Internal variables -----------------------------------------------------------------------

    integer :: own_points  ! number of points this proc is responsible for
    integer, allocatable :: counts(:)  ! count number of times each local index has been set
    integer :: local_row, local_col
    integer :: global_row, global_col
    integer :: local_index, global_index
    character(len=*), parameter :: subname = 'glad_get_grid_indices'

    integer :: own_ewn, own_nsn
    integer :: global_row_offset, global_col_offset
    integer :: global_ewn

    type(parallel_type) :: parallel         ! info for parallel communication

    ! Begin subroutine code --------------------------------------------------------------------
    
    ! Copy parallel info for this instance from the parallel derived type

    parallel = params%instances(instance_index)%model%parallel
    own_ewn = parallel%own_ewn
    own_nsn = parallel%own_nsn
    global_row_offset = parallel%global_row_offset
    global_col_offset = parallel%global_col_offset
    global_ewn = parallel%global_ewn

    ! Perform error checking on inputs
    
    if (size(global_indices, 1) /= own_ewn .or. size(global_indices, 2) /= own_nsn) then
       call write_log(subname // ' ERROR: Wrong size for global_indices', &
            GM_FATAL, __FILE__, __LINE__)
    end if

    if (size(local_indices, 1) /= own_ewn .or. size(local_indices, 2) /= own_nsn) then
       call write_log(subname // ' ERROR: Wrong size for local_indices', &
            GM_FATAL, __FILE__, __LINE__)
    end if

    ! Set global and local indices

    own_points = own_ewn * own_nsn
    allocate(counts(own_points))
    counts(:) = 0

    do local_row = 1, own_nsn
       do local_col = 1, own_ewn
          local_index = (local_row - 1)*own_ewn + local_col
          if (local_index < 1 .or. local_index > own_points) then
             write(iulog,*) subname//' ERROR: local_index out of bounds: ', &
                  local_index, own_points
             call write_log(subname // ' ERROR: local_index out of bounds', &
                  GM_FATAL, __FILE__, __LINE__)
          end if
          local_indices(local_col,local_row) = local_index
          counts(local_index) = counts(local_index) + 1
          
          global_row = local_row + global_row_offset
          global_col = local_col + global_col_offset
          global_index = (global_row - 1)*global_ewn + global_col
          global_indices(local_col,local_row) = global_index
       end do
    end do
          
    ! Make sure that each local index has been assigned exactly once
    if (any(counts /= 1)) then
       call write_log(subname // ' ERROR: not all local indices have been assigned exactly once', &
            GM_FATAL, __FILE__, __LINE__)
    end if
    
  end subroutine glad_get_grid_indices

  !===================================================================
  
  subroutine glad_get_lat_lon(params, instance_index, &
                              lats, lons)

    ! Get latitude and longitude for each grid cell

    ! Output arrays do NOT have halo cells

    use cism_parallel, only: parallel_type, parallel_convert_haloed_to_nonhaloed
    
    ! Subroutine argument declarations --------------------------------------------------------

    type(glad_params), intent(in) :: params
    integer, intent(in) :: instance_index   ! index of current ice sheet instance
    real(dp), intent(out) :: lats(:,:)      ! latitudes (degrees)
    real(dp), intent(out) :: lons(:,:)      ! longitudes (degrees)

    ! Internal variables -----------------------------------------------------------------------
    character(len=*), parameter :: subname = 'glad_get_lat_lon'

    type(parallel_type) :: parallel         ! info for parallel communication

    integer :: own_ewn, own_nsn

    ! Begin subroutine code --------------------------------------------------------------------

    ! Copy parallel info for this instance from the parallel derived type
    parallel = params%instances(instance_index)%model%parallel
    own_ewn = parallel%own_ewn
    own_nsn = parallel%own_nsn

    ! Perform error checking on inputs

    if (size(lats, 1) /= own_ewn .or. size(lats, 2) /= own_nsn) then
       call write_log(subname // ' ERROR: Wrong size for lats', &
            GM_FATAL, __FILE__, __LINE__)
    end if

    if (size(lons, 1) /= own_ewn .or. size(lons, 2) /= own_nsn) then
       call write_log(subname // ' ERROR: Wrong size for lons', &
            GM_FATAL, __FILE__, __LINE__)
    end if

    ! Retrieve the parallel derived type for this instance

    call parallel_convert_haloed_to_nonhaloed(params%instances(instance_index)%lat, lats, parallel)
    call parallel_convert_haloed_to_nonhaloed(params%instances(instance_index)%lon, lons, parallel)
    
  end subroutine glad_get_lat_lon

    !===================================================================
  
  subroutine glad_get_areas(params, instance_index, areas)

    ! Get area of each grid cell

    ! Subroutine argument declarations --------------------------------------------------------

    type(glad_params), intent(in) :: params
    integer, intent(in) :: instance_index  ! index of current ice sheet index
    real(dp), intent(out) :: areas(:,:)     ! areas (m^2)

    areas(:,:) = get_dns(params%instances(instance_index)%model) * &
                 get_dew(params%instances(instance_index)%model)
    
  end subroutine glad_get_areas

  
  !===================================================================

  subroutine glad_gcm(params,         instance_index, time,                 &
                      qsmb,           tsfc,                                 &
                      salinity,       tocn,                                 &
                      ice_covered,    topo,                                 &
                      rofi,           rofl,           hflx,                 &
                      ice_sheet_grid_mask, valid_inputs,                    &
                      output_flag,    ice_tstep)

    ! Main Glad subroutine for GCM coupling.
    !
    ! It does all temporal averaging and calls the dynamic ice sheet model when required.
    !
    ! Input fields should be taken as means over the period since the last call.
    ! See the user documentation for more information.
    !
    ! Input fields are assumed to NOT have halo cells.
    !
    ! Glad accumulates and averages ocean thermal_forcing based on salinity and tocn,
    ! but this thermal forcing is used by CISM only if model%ocean_data%ocean_data_domain = 2.
    ! Otherwise, CISM will compute thermal_forcing internally (ocean_data_domain = 0)
    ! or read it from an external file (ocean_data_domain = 1).

    use glimmer_utils
    use glad_timestep, only : glad_i_tstep_gcm
    use glimmer_log
    use glimmer_physcon, only : celsius_to_kelvin
    use glissade_types, only : get_ewn, get_nsn
    use glad_output_fluxes, only : calculate_average_output_fluxes
    use cism_parallel, only : parallel_type, parallel_convert_nonhaloed_to_haloed

    implicit none

    ! Subroutine argument declarations -------------------------------------------------------------

    type(glad_params), intent(inout) :: params          !> parameters for this run
    integer,           intent(in)    :: instance_index  !> index of current ice sheet instance
    integer,           intent(in)    :: time            !> Current model time (hours)

    real(dp),dimension(:,:),intent(in)    :: qsmb         ! input surface mass balance of glacier ice (kg/m^2/s)
    real(dp),dimension(:,:),intent(in)    :: tsfc         ! input surface ground temperature (deg C)
    real(dp),dimension(:,:,:),intent(in)  :: salinity     ! input ocean salinity (g/kg)
    real(dp),dimension(:,:,:),intent(in)  :: tocn         ! input ocean temperature (deg K)
    real(dp),dimension(:,:),intent(inout) :: ice_covered  ! whether each grid cell is ice-covered [0,1]
    real(dp),dimension(:,:),intent(inout) :: topo         ! output surface elevation (m)
    real(dp),dimension(:,:),intent(inout) :: hflx         ! output heat flux (W/m^2, positive down)
    real(dp),dimension(:,:),intent(inout) :: rofi         ! output ice runoff (kg/m^2/s = mm H2O/s)
    real(dp),dimension(:,:),intent(inout) :: rofl         ! output liquid runoff (kg/m^2/s = mm H2O/s)
    real(dp),dimension(:,:),intent(inout) :: ice_sheet_grid_mask ! mask of ice sheet grid coverage
    logical                ,intent(in)    :: valid_inputs ! glad inputs are valid

    logical,optional,intent(out)   :: output_flag     ! Set true if outputs are set
    logical,optional,intent(out)   :: ice_tstep       ! Set when an ice dynamic timestep has been done
                                                      !  and new output is available

! Internal variables ----------------------------------------------------------------------------

    integer :: ewn,nsn    ! dimensions of local grid
    integer :: nzocn      ! dimension of ocean layer
    integer :: k

    type(parallel_type) :: parallel   ! info for parallel communication

!    real(dp),dimension(:,:,:),allocatable  :: thermal_forcing  ! sub-shelf thermal_forcing (deg K)

    ! version of input fields with halo cells
    real(dp),dimension(:,:),allocatable   :: qsmb_haloed
    real(dp),dimension(:,:),allocatable   :: tsfc_haloed
    real(dp),dimension(:,:,:),allocatable :: salinity_haloed
    real(dp),dimension(:,:,:),allocatable :: tocn_haloed
    real(dp),dimension(:,:,:),allocatable :: thermal_forcing_haloed

    logical :: icets
    character(len=msg_length) :: message

    integer :: av_start_time  ! value of time from the last occasion averaging was restarted (hours)

    integer :: i, j, itest, jtest, rtest
    real(dp), dimension(:), allocatable :: zocn

    ! Begin subroutine code --------------------------------------------------------------------

    ! Reset output flag

    if (present(output_flag)) output_flag = .false.
    if (present(ice_tstep))   ice_tstep = .false.

    parallel = params%instances(instance_index)%model%parallel
    call glad_get_nzocn(params, instance_index, nzocn)
    allocate(zocn(nzocn))
    zocn(:) = params%instances(instance_index)%model%ocean_data%zocn(:)

    if (verbose_glad) then

       write(message,*) 'In glad_gcm, time (hr), valid_inputs =', time, valid_inputs
       call write_log(trim(message))

       rtest = params%instances(instance_index)%model%diagnostics%rdiag_local
       itest = params%instances(instance_index)%model%diagnostics%idiag_local
       jtest = params%instances(instance_index)%model%diagnostics%jdiag_local

       write(message,*) 'itest, jtest, rtest =', itest, jtest, rtest
       call write_log(trim(message))

       if (this_rank == rtest) then
          i = itest
          j = jtest
          write(iulog,*) 'r, i, j, nzocn =', this_rank, i, j, nzocn
          write(iulog,*) 'k, zocn:'
          do k = 1, nzocn
             write(iulog,*) k, zocn(k)
          enddo
       endif

    endif   ! verbose_glad

    ! Accumulate input fields for later averaging

    if (valid_inputs) then

       ewn = get_ewn(params%instances(instance_index)%model)
       nsn = get_nsn(params%instances(instance_index)%model)

       allocate(qsmb_haloed(ewn,nsn))
       allocate(tsfc_haloed(ewn,nsn))
       allocate(salinity_haloed(nzocn,ewn,nsn))
       allocate(tocn_haloed(nzocn,ewn,nsn))
       allocate(thermal_forcing_haloed(nzocn,ewn,nsn))       

       call parallel_convert_nonhaloed_to_haloed(qsmb, qsmb_haloed, parallel)
       call parallel_convert_nonhaloed_to_haloed(tsfc, tsfc_haloed, parallel)

       do k = 1,nzocn
          call parallel_convert_nonhaloed_to_haloed(salinity(k,:,:), salinity_haloed(k,:,:), parallel)
          call parallel_convert_nonhaloed_to_haloed(tocn(k,:,:),     tocn_haloed(k,:,:),     parallel)
          call compute_thermal_forcing_level(&
               zocn(k),                                &    ! m
               salinity_haloed(k,:,:),                 &    ! g/kg
               tocn_haloed(k,:,:) - celsius_to_kelvin, &    ! convert K to C
               thermal_forcing_haloed(k,:,:))
       enddo


       if (verbose_glad .and. this_rank == rtest) then
          i = itest
          j = jtest
          write(iulog,*) 'r, i, j =', this_rank, i, j
          write(iulog,*) 'k, zocn, temperature, salinity, thermal forcing:'
          do k = 1, nzocn
             write(iulog,'(i4, 4f11.3)') k, zocn(k), &
                  tocn_haloed(k,i,j), salinity_haloed(k,i,j), thermal_forcing_haloed(k,i,j)
          enddo
       endif

       call accumulate_averages(params%instances(instance_index)%glad_inputs, &
            qsmb = qsmb_haloed, tsfc = tsfc_haloed,                           &
            thermal_forcing = thermal_forcing_haloed,                         &
            time = time)

       deallocate(qsmb_haloed)
       deallocate(tsfc_haloed)
       deallocate(salinity_haloed)
       deallocate(tocn_haloed)
       deallocate(thermal_forcing_haloed)

    end if

    ! ---------------------------------------------------------
    ! If this is a mass balance timestep, prepare global fields, and do a timestep
    ! for each model instance
    ! ---------------------------------------------------------

    av_start_time = get_av_start_time(params%instances(instance_index)%glad_inputs)
    
    if (mod (time - av_start_time, params%time_step) /= 0) then
       
       write(message,*) 'Unexpected calling of GLAD at time ', time
       call write_log(message,GM_FATAL,__FILE__,__LINE__)

    else if (time - av_start_time + params%time_step > params%tstep_mbal) then

       write(message,*) &
            'Incomplete forcing of GLAD mass-balance time-step detected at time ', time
       call write_log(message,GM_FATAL,__FILE__,__LINE__)

    else if (time - av_start_time + params%time_step == params%tstep_mbal) then

       if  (.not. valid_inputs) then
          write(message,*) &
               'Valid_inputs cannot be .false. if trying to do a mass balance time step'
          call write_log(message,GM_FATAL,__FILE__,__LINE__)
       end if

       if (GLC_DEBUG .and. main_task) then
          write(iulog,*)' Taking a glad time step'
          write(iulog,*)'   time          = ',time
          write(iulog,*)'   av_start_time = ',av_start_time
          write(iulog,*)'   time_step     = ',params%time_step
          write(iulog,*)'   tstep_mbal    = ',params%tstep_mbal
       end if

       ! Set output_flag

       ! At present, outputs are done for each mass-balance timestep, since
       ! that involved least change to the code. However, it might be good
       ! to change the output to occur with user-specified frequency.

       if (present(output_flag)) output_flag = .true.

       ! Do a timestep for this instance

       if (time == params%instances(instance_index)%next_time) then

          params%instances(instance_index)%next_time = &
               params%instances(instance_index)%next_time + &
               params%instances(instance_index)%mbal_tstep

          ! Calculate averages by dividing by number of steps elapsed
          ! since last model timestep.

          call calculate_averages(&
               params%instances(instance_index)%glad_inputs, &
               qsmb = params%instances(instance_index)%acab, &
               tsfc = params%instances(instance_index)%artm, &
               thermal_forcing = params%instances(instance_index)%thermal_forcing)

          if (verbose_glad .and. this_rank == rtest) then
             i = itest
             j = jtest
             write(iulog,*) 'Before calling glad_i_tstep_gcm, k, zocn, average thermal forcing:'
             do k = 1, nzocn
                write(iulog,'(i4, 2f11.3)') k, zocn(k), params%instances(instance_index)%thermal_forcing(k,i,j)
             enddo
          endif

          ! Calculate total surface mass balance - multiply by time since last model timestep
          ! Note on units: We want acab to have units of meters w.e. (accumulated over mass balance time step)
          ! Initial units are kg m-2 s-1 = mm s-1
          ! Divide by 1000 to convert from mm to m
          ! Multiply by hours2seconds = 3600 to convert from 1/s to 1/hr.  (tstep_mbal has units of hours)

          !TODO - Modify code so that qsmb and acab are always in kg m-2 s-1 water equivalent?
          params%instances(instance_index)%acab(:,:) = &
               params%instances(instance_index)%acab(:,:) * &
               params%tstep_mbal * hours2seconds / 1000.d0

          if (GLC_DEBUG .and. main_task) write(iulog,*) 'Take a glad time step, instance', instance_index
          call glad_i_tstep_gcm(time, params%instances(instance_index), icets)

          call calculate_average_output_fluxes( &
               params%instances(instance_index)%glad_output_fluxes, &
               rofi_tavg = params%instances(instance_index)%rofi_tavg, &
               rofl_tavg = params%instances(instance_index)%rofl_tavg, &
               hflx_tavg = params%instances(instance_index)%hflx_tavg)

          call glad_set_output_fields(params%instances(instance_index), &
               ice_covered, topo, rofi, rofl, hflx, &
               ice_sheet_grid_mask)
          
          ! Set flag
          if (present(ice_tstep)) then
             ice_tstep = (ice_tstep .or. icets)
          end if

       endif   ! time = next_time

       ! ---------------------------------------------------------
       ! Reset averaging fields, flags and counters
       ! ---------------------------------------------------------

       call reset_glad_input_averages(params%instances(instance_index)%glad_inputs, &
            next_av_start = time + params%time_step)
       
       if (GLC_DEBUG .and. main_task) then
          write(iulog,*) 'Done in glad_gcm'
       endif

   endif    ! time - av_start_time + params%time_step > params%tstep_mbal

   deallocate(zocn)

  end subroutine glad_gcm

  !===================================================================

  subroutine compute_thermal_forcing_level(zlevel, salinity, tocn, thermal_forcing)

    ! returns the thermal forcing applied under ice shelf.
    ! The forcing depends on the level of the POP ocean. At this point only 7 fixed level are considered.
    ! Freezing temperature parameters based on Beckmann, A. and Goosse (2003), equation 2.

    use glimmer_physcon, only: tocnfrz_const, dtocnfrz_dsal, dtocnfrz_dz

    real(dp), intent(in)                  :: zlevel            ! ocean level depth (m, negative below sea level)
    real(dp),dimension(:,:),intent(in)    :: salinity          ! input ocean salinity (g/kg)
    real(dp),dimension(:,:),intent(in)    :: tocn              ! input ocean temperature (deg C)
    real(dp),dimension(:,:),intent(out)   :: thermal_forcing   ! output thermal forcing  (deg C)

    ! The following values delimit physically acceptable ranges of ocean temperature and salinity.
    ! Values outside these ranges are assumed to be invalid.
    ! Where valid ocean values do not exist (e.g., anywhere the ocean model treats as land),
    !  we set tocn = salinity = unphys_val (a value CISM uses to recogize invalid data).
    ! Valid values are later extrapolated into ice shelf cavites as needed.
    ! Note: For bilinear mapping of ocean fields by the CESM coupler (as of Aug. 2019),
    !       tocn and salinity in land regions are given a missing value of 9.96e31,
    !       much greater than tocn_max and salinity_max.

    real(dp), parameter :: salinity_max = 40.d0   ! (g/kg)
    real(dp), parameter :: salinity_min = 1.0d0   ! (g/kg)
    real(dp), parameter :: tocn_max =  30.d0      ! deg C
    real(dp), parameter :: tocn_min = -10.d0      ! deg C

    where (salinity <= salinity_min .or. salinity >= salinity_max .or. &
               tocn <= tocn_min     .or.     tocn >= tocn_max)
       thermal_forcing = unphys_val   ! defined in the glimmer_paramets module
    elsewhere
       ! Tf = 0.0939 - 0.057*S + 7.64e-4*z from Eq. 2, Beckmann & Goosse (2003)
       ! Note: z < 0 below sea level, so Tf decreases with increasing depth
       thermal_forcing = tocn - (tocnfrz_const + dtocnfrz_dsal * salinity + dtocnfrz_dz * zlevel)
    endwhere

  end subroutine compute_thermal_forcing_level

  !===================================================================

  pure logical function glad_okay_to_restart(instance)

    ! Returns true if this is an okay time to write a restart file, false if not.
    !
    ! e.g., if we know that we're in the middle of a mass balance time step, with some
    ! accumulated averages, then it is NOT an okay time to write a restart file, because
    ! we currently do not write these partial averages to restart files.

    ! Subroutine argument declarations --------------------------------------------------------

    type(glad_instance), intent(in) :: instance

    ! Internal variables -----------------------------------------------------------------------

    logical :: okay_to_restart

    ! Begin subroutine code --------------------------------------------------------------------

    okay_to_restart = .true.

    if (.not. averages_okay_to_restart(instance%glad_inputs)) then
       okay_to_restart = .false.
    end if

    ! NOTE(wjs, 2017-04-13) There may be other conditions that should be included here,
    ! particularly related to the accumulations in glad_mbal_coupling. I'm not sure
    ! exactly how that works and how we should account for that in this check.

    glad_okay_to_restart = okay_to_restart
  end function glad_okay_to_restart

  !===================================================================

  subroutine end_glad(params,close_logfile)

    !> tidy-up operations for Glad
    use glad_initialise
    use glimmer_log
    implicit none

    type(glad_params),intent(inout) :: params          ! parameters for this run
    logical, intent(in), optional    :: close_logfile   ! if true, then close the log file
                                                        ! (GCM may do this elsewhere)                                  
    integer :: i

    ! end individual instances

    do i = 1, params%ninstances
       call glad_i_end(params%instances(i))
    enddo

    if (present(close_logfile)) then
       if (close_logfile) call close_log
    else
       call close_log
    endif

    deallocate(params%config_fnames)
    deallocate(params%instances)

  end subroutine end_glad

  !----------------------------------------------------------------------
  ! PRIVATE INTERNAL GLIMMER SUBROUTINES FOLLOW.............
  !----------------------------------------------------------------------

  subroutine glad_set_output_fields(instance,        &
                                    ice_covered,    topo,                  &
                                    rofi,           rofl,           hflx,  &
                                    ice_sheet_grid_mask)

    ! Sets output fields for this instance.
    !
    ! Arguments are assumed to NOT have halo cells. This routine handles the removal of
    ! the halo cells.

    use glad_output_states, only : set_output_states
    use glissade_types, only : get_ewn, get_nsn
    use cism_parallel, only : parallel_type, parallel_convert_haloed_to_nonhaloed

    ! Subroutine argument declarations --------------------------------------------------------

    type(glad_instance), intent(in) :: instance

    real(dp),dimension(:,:),intent(out) :: ice_covered  ! whether each grid cell is ice-covered [0,1]
    real(dp),dimension(:,:),intent(out) :: topo         ! output surface elevation (m)
    real(dp),dimension(:,:),intent(out) :: hflx         ! output heat flux (W/m^2, positive down)
    real(dp),dimension(:,:),intent(out) :: rofi         ! output ice runoff (kg/m^2/s = mm H2O/s)
    real(dp),dimension(:,:),intent(out) :: rofl         ! output liquid runoff (kg/m^2/s = mm H2O/s)
    real(dp),dimension(:,:),intent(out) :: ice_sheet_grid_mask !mask of ice sheet grid coverage
    
    ! Internal variables -----------------------------------------------------------------------

    integer :: ewn,nsn    ! dimensions of local grid
    
    type(parallel_type) :: parallel   ! info for parallel communication

    ! temporary versions of output fields with halo cells
    real(dp),dimension(:,:),allocatable :: ice_covered_haloed
    real(dp),dimension(:,:),allocatable :: topo_haloed
    real(dp),dimension(:,:),allocatable :: ice_sheet_grid_mask_haloed

    ! Begin subroutine code --------------------------------------------------------------------

    parallel = instance%model%parallel
    ewn = get_ewn(instance%model)
    nsn = get_nsn(instance%model)

    allocate(ice_covered_haloed(ewn,nsn))
    allocate(topo_haloed(ewn,nsn))
    allocate(ice_sheet_grid_mask_haloed(ewn,nsn))
    
    call set_output_states(instance, &
         ice_covered_haloed, topo_haloed, ice_sheet_grid_mask_haloed)

    call parallel_convert_haloed_to_nonhaloed(ice_covered_haloed, ice_covered, parallel)
    call parallel_convert_haloed_to_nonhaloed(topo_haloed, topo, parallel)
    call parallel_convert_haloed_to_nonhaloed(instance%hflx_tavg, hflx, parallel)
    call parallel_convert_haloed_to_nonhaloed(instance%rofi_tavg, rofi, parallel)
    call parallel_convert_haloed_to_nonhaloed(instance%rofl_tavg, rofl, parallel)
    call parallel_convert_haloed_to_nonhaloed(ice_sheet_grid_mask_haloed, ice_sheet_grid_mask, parallel)

  end subroutine glad_set_output_fields

  !========================================================

  integer function check_mbts(timesteps)

    !> Checks to see that all mass-balance time-steps are
    !> the same. Flags a fatal error if not, else assigns that
    !> value to the output

    use glimmer_log

    implicit none

    integer,dimension(:) :: timesteps !> Array of mass-balance timsteps

    integer :: n,i

    n = size(timesteps)
    if (n==0) then
       check_mbts = 0
       return
    endif

    check_mbts = timesteps(1)

    do i = 2,n
       if (timesteps(i) /= check_mbts) then
          call write_log('All instances must have the same mass-balance and ice timesteps', &
               GM_FATAL,__FILE__,__LINE__)
       endif
    enddo

  end function check_mbts

!++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

end module glad_main

!++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
