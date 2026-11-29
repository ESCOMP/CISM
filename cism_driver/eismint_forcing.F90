!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!                                                             
!   eismint_forcing.F90 - part of the Community Ice Sheet Model (CISM)  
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

module eismint_forcing

  ! read configuration and generate eismint mass balance and 
  ! temperature fields

  use glimmer_global, only : dp, msg_length

  implicit none

  type eismint_climate_type

     ! holds parameters for the eismint climate

     ! For EISMINT2:
     ! airt(1) = Tmin = summit surface temperature (K)
     ! airt(2) = S_T = horizontal temperature gradient (K/m)
     ! nmsb(1) = M_max = max accumulation (m/yr)
     ! nmsb(2) = S_b = horizontal smb gradient (m/yr/m)
     ! nmsb(3) = R_el = radial distance from summit where mass balance = 0 (m)   
     !

     integer :: eismint_type = 0
     !> select EISMINT experiment
     !> \begin{description}
     !> \item[{\bf 1}] EISMINT-1 fixed margin
     !> \item[{\bf 2}] EISMINT-1 moving margin
     !> \item[{\bf 3}] EISMINT-2
     !> \end{description}

     ! NOTE: The initial nmsb values in the declarations below are appropriate
     !       for EISMINT-2, but the initial airt values are not.
     ! TODO: Change default airt values in eismint_type to be consistent with EISMINT-2?

     !> air temperature parameterisation K, K km$^{-3}$
     real(dp), dimension(2) :: airt = (/ -3.15d0, 1.d-2 /)  

     !> mass balance parameterisation:
!!     real(dp), dimension(3) :: nmsb = (/ 0.5d0, 1.05d-5, 450.0d3 /)
     real(dp), dimension(3) :: nmsb = (/ 0.5d0, 1.0d-5, 450.0d3 /)

     !> EISMINT time-dep climate forcing period, switched off when set to 0
     real(dp) :: period = 0.d0

     !> EISMINT amplitude of mass balance time-dep climate forcing
     real(dp) :: mb_amplitude = 0.2d0

  end type eismint_climate_type

contains

  subroutine eismint_initialise(eismint_climate,config)

    ! initialise eismint_climate model

    use glimmer_global, only: dp
    use glimmer_physcon, only: scyr
    use glimmer_config
    implicit none

    type(eismint_climate_type) :: eismint_climate         ! structure holding climate info
    type(ConfigSection), pointer :: config  ! structure holding sections of configuration file   

    real(dp), parameter :: acab_scale = scyr

    call eismint_readconfig(eismint_climate,config)
    call eismint_printconfig(eismint_climate)

    ! scale parameters
    ! assumes that eismint_climate%nmsb starts with units of m/yr
 
    select case(eismint_climate%eismint_type)

    case(1)   ! EISMINT-1 fixed margin
       eismint_climate%nmsb(1) = eismint_climate%nmsb(1) / acab_scale

    case(2)   ! EISMINT-1 moving margin
       eismint_climate%nmsb(1) = eismint_climate%nmsb(1) / acab_scale
       eismint_climate%nmsb(2) = eismint_climate%nmsb(2) / acab_scale

    case(3)   ! EISMINT-2
       eismint_climate%nmsb(1) = eismint_climate%nmsb(1) / acab_scale
       eismint_climate%nmsb(2) = eismint_climate%nmsb(2) / acab_scale

    end select
       
  end subroutine eismint_initialise

  subroutine eismint_readconfig(eismint_climate, config)

    ! read configuration

    use glimmer_log
    use glimmer_config
    implicit none

    type(eismint_climate_type) :: eismint_climate         ! structure holding climate info
    type(ConfigSection), pointer :: config  ! structure holding sections of configuration file   

    ! local variables
    type(ConfigSection), pointer :: section
    real(kind=dp), dimension(:), pointer :: dummy

    call GetSection(config,section,'EISMINT-1 fixed margin')
    if (associated(section)) then
       eismint_climate%eismint_type = 1
       dummy=>NULL()
       call GetValue(section,'temperature',dummy,2)
       eismint_climate%airt = (/-34.15d0, 8.d-8/)
       if (associated(dummy)) then
          eismint_climate%airt = dummy
          deallocate(dummy)
          dummy=>NULL()
       end if
       call GetValue(section,'massbalance',dummy,1)
       eismint_climate%nmsb = (/0.3d0, 0.d0, 0.d0/)
       if (associated(dummy)) then
          eismint_climate%nmsb(1) = dummy(1)
       end if
       call GetValue(section,'period',eismint_climate%period)
       call GetValue(section,'mb_amplitude',eismint_climate%mb_amplitude)
       return       
    end if

    !TODO - I think the default airt values declared above are appropriate for this case.
    !       Set them here instead.

    call GetSection(config,section,'EISMINT-1 moving margin')
    if (associated(section)) then
       eismint_climate%eismint_type = 2
       dummy=>NULL()
       call GetValue(section,'temperature',dummy,2)
       if (associated(dummy)) then
          eismint_climate%airt = dummy
          deallocate(dummy)
          dummy=>NULL()
       end if
       call GetValue(section,'massbalance',dummy,3)
       if (associated(dummy)) then
          eismint_climate%nmsb = dummy
          deallocate(dummy)
          dummy=>NULL()
       end if
       call GetValue(section,'period',eismint_climate%period)
       eismint_climate%mb_amplitude = 100000.d0
       call GetValue(section,'mb_amplitude',eismint_climate%mb_amplitude)
       return
    end if

    call GetSection(config,section,'EISMINT-2')
    if (associated(section)) then
       eismint_climate%eismint_type = 3
       dummy=>NULL()
       call GetValue(section,'temperature',dummy,2)
       if (associated(dummy)) then
          eismint_climate%airt = dummy
          deallocate(dummy)
          dummy=>NULL()
       else
          eismint_climate%airt = (/-35.d0, 1.67d-5/)
       end if
       call GetValue(section,'massbalance',dummy,3)
       if (associated(dummy)) then
          eismint_climate%nmsb = dummy
          deallocate(dummy)
          dummy=>NULL()
       end if
       return
    end if
    
    ! Other tests (DOME-TEST, ISMIP-HOM-TEST, etc.) do not require
    ! EISMINT-type input parameters.

  end subroutine eismint_readconfig

  subroutine eismint_printconfig(eismint_climate)

    ! print eismint_climate configuration

    use glimmer_log
    use cism_parallel, only: tasks

    implicit none

    type(eismint_climate_type) :: eismint_climate   ! structure holding climate info
    character(len=msg_length) :: message

    call write_log_div

    select case(eismint_climate%eismint_type)

    case(1)
       call write_log('EISMINT-1 fixed margin configuration')
       call write_log('------------------------------------')
       write(message,*) 'temperature  : ',eismint_climate%airt(1)
       call write_log(message)
       write(message,*) '               ',eismint_climate%airt(2)
       call write_log(message)
       write(message,*) 'massbalance  : ',eismint_climate%nmsb(1)
       call write_log(message)
       write(message,*) 'period       : ',eismint_climate%period
       call write_log(message)
       if (eismint_climate%period .gt. 0.d0) then
          write(message,*) 'mb amplitude : ',eismint_climate%mb_amplitude
          call write_log(message)
       end if

    case(2)
       call write_log('EISMINT-1 moving margin configuration')
       call write_log('-------------------------------------')
       write(message,*) 'temperature  : ',eismint_climate%airt(1)
       call write_log(message)
       write(message,*) '               ',eismint_climate%airt(2)
       call write_log(message)
       write(message,*) 'massbalance  : ',eismint_climate%nmsb(1)
       call write_log(message)
       write(message,*) '               ',eismint_climate%nmsb(2)
       call write_log(message)
       write(message,*) '               ',eismint_climate%nmsb(3)
       call write_log(message)
       write(message,*) 'period       : ',eismint_climate%period
       call write_log(message)
       if (eismint_climate%period .gt. 0.d0) then
          write(message,*) 'mb amplitude : ',eismint_climate%mb_amplitude
          call write_log(message)
       end if

    case(3)
       call write_log('EISMINT-2')
       call write_log('---------')
       write(message,*) 'temperature  : ',eismint_climate%airt(1)
       call write_log(message)
       write(message,*) '               ',eismint_climate%airt(2)
       call write_log(message)
       write(message,*) 'massbalance  : ',eismint_climate%nmsb(1)
       call write_log(message)
       write(message,*) '               ',eismint_climate%nmsb(2)
       call write_log(message)
       write(message,*) '               ',eismint_climate%nmsb(3)
       call write_log(message)
    end select

    ! Note: The EISMINT-1 tests might work with a parallel Glissade solver, but this has not been tested.
    !       Only EISMINT-2 has been tested in parallel as of August 2021.
    if (eismint_climate%eismint_type == 1 .or. eismint_climate%eismint_type == 2) then
       if (tasks > 1) then
          call write_log('EISMINT-1 tests are not supported for more than one processor', GM_WARNING)
       endif
    end if

    call write_log('')

  end subroutine eismint_printconfig

  subroutine eismint_massbalance(eismint_climate, time, dew, parallel, acab)

    ! calculate eismint mass balance

    use glimmer_global, only : dp
    use glimmer_physcon, only : scyr
    use glimmer_physcon, only : pi
    use cism_parallel, only: parallel_type, parallel_globalindex

    implicit none

    type(eismint_climate_type) :: eismint_climate         ! structure holding climate info
    real(dp), intent(in) :: time            ! current time
    real(dp), intent(in) :: dew             ! grid cell size (m)
    type(parallel_type), intent(in) :: parallel   ! info for parallel communication
    real(dp), dimension(:,:), intent(inout) :: acab   ! surface mass balance

    ! local variables
    integer  :: ew, ns, ew_global, ns_global
    real(dp) :: dist, ewct, nsct, grid, rel

    ewct = (parallel%global_ewn + 1.d0) / 2.d0
    nsct = (parallel%global_nsn + 1.d0) / 2.d0

    grid = real(dew,dp)

    select case(eismint_climate%eismint_type)

    case(1)
       ! EISMINT-1 fixed margin
       acab(:,:) = eismint_climate%nmsb(1)
       if (eismint_climate%period .ne. 0.d0) then
          acab(:,:) = acab(:,:) + eismint_climate%mb_amplitude * &
               sin(2.d0*pi*time/eismint_climate%period)/ scyr
       end if

    case(2)
       ! EISMINT-1 moving margin       
       if (eismint_climate%period .ne. 0.d0) then
          rel = eismint_climate%nmsb(3) + eismint_climate%mb_amplitude*sin(2.d0*pi*time/eismint_climate%period)
       else
          rel = eismint_climate%nmsb(3)
       end if

       do ns = 1,size(acab,2)
          do ew = 1,size(acab,1)
             call parallel_globalindex(ew, ns, ew_global, ns_global, parallel)
             dist = grid * sqrt((real(ew_global,kind=dp) - ewct)**2 + (real(ns_global,kind=dp) - nsct)**2)
             acab(ew,ns) = min(eismint_climate%nmsb(1), eismint_climate%nmsb(2) * (rel - dist))
          end do
       end do

    case(3)
       ! EISMINT-2
       rel = eismint_climate%nmsb(3)

       do ns = 1,size(acab,2)
          do ew = 1,size(acab,1)
             call parallel_globalindex(ew, ns, ew_global, ns_global, parallel)
             dist = grid * sqrt((real(ew_global,kind=dp) - ewct)**2 + (real(ns_global,kind=dp) - nsct)**2)
             acab(ew,ns) = min(eismint_climate%nmsb(1), eismint_climate%nmsb(2) * (rel - dist))
          end do
       end do

    end select

  end subroutine eismint_massbalance

  subroutine eismint_surftemp(eismint_climate, time, dew, parallel, thck, artm)

    ! calculate eismint air surface temperature

    use glimmer_global, only: dp
    use glimmer_physcon, only : pi
    use cism_parallel, only: parallel_type, parallel_globalindex

    implicit none

    type(eismint_climate_type) :: eismint_climate         ! structure holding climate info
    real(dp), intent(in) :: time            ! current time
    real(dp), intent(in) :: dew             ! grid cell size (m)
    type(parallel_type), intent(in) :: parallel   ! info for parallel communication
    real(dp), dimension(:,:), intent(in) :: thck      ! ice thickness
    real(dp), dimension(:,:), intent(inout) :: artm   ! surface air temperature

    ! local variables
    integer  :: ew, ns, ew_global, ns_global
    real(dp) :: dist, ewct, nsct, grid

    ewct = (parallel%global_ewn + 1.d0) / 2.d0
    nsct = (parallel%global_nsn + 1.d0) / 2.d0
    grid = real(dew,dp)

    select case(eismint_climate%eismint_type)

    case(1)
       ! EISMINT-1 fixed margin
       do ns = 1,size(artm,2)
          do ew = 1,size(artm,1)
             call parallel_globalindex(ew, ns, ew_global, ns_global, parallel)
             dist = grid * max(abs(real(ew_global,kind=dp) - ewct),abs(real(ns_global,kind=dp) - nsct))*1d-3
             artm(ew,ns) = eismint_climate%airt(1) + eismint_climate%airt(2) * dist*dist*dist
          end do
       end do
       if (eismint_climate%period .ne. 0.d0) then
          artm(:,:) = artm(:,:) + 10.d0*sin(2.d0*pi*time/eismint_climate%period)
       end if

    case(2)
       ! EISMINT-1 moving margin
       artm(:,:) = eismint_climate%airt(1) - thck(:,:) * eismint_climate%airt(2)
       if (eismint_climate%period .ne. 0.d0) then
          artm(:,:) = artm(:,:) + 10.d0*sin(2.d0*pi*time/eismint_climate%period)
       end if

    case(3)
       ! EISMINT-2
       do ns = 1,size(artm,2)
          do ew = 1,size(artm,1)
             call parallel_globalindex(ew, ns, ew_global, ns_global, parallel)
             dist = grid * sqrt((real(ew_global,kind=dp) - ewct)**2 + (real(ns_global,kind=dp) - nsct)**2)
             artm(ew,ns) = eismint_climate%airt(1)+eismint_climate%airt(2) * dist
          end do
       end do

    end select

  end subroutine eismint_surftemp

end module eismint_forcing
