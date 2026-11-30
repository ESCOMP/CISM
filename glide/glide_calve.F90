!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!                                                             
!   glide_calve.F90 - part of the Community Ice Sheet Model (CISM)   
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

#include "glide_mask.inc"
module glide_calve

  use glide_types
  use glimmer_global, only: dp

  implicit none

contains
!-------------------------------------------------------------------------------  

  subroutine glide_calve_ice(whichcalving,                   &
                             thck,         relx,             &  
                             topg,         mask,             &
                             marine_limit, calving_fraction, &    
                             eus,          calving_thck)

    ! Calve ice according to one of several alternative methods
 
    implicit none

    !---------------------------------------------------------------------
    ! Subroutine arguments
    !---------------------------------------------------------------------

    !TODO: Change mask to thkmask?  The argument passed in is model%geometry%thkmask.

    integer,                intent(in)    :: whichcalving   !> option for calving law
    real(dp),dimension(:,:),intent(inout) :: thck           !> ice thickness
    real(dp),dimension(:,:),intent(in)    :: relx           !> relaxed bedrock topography
    real(dp),dimension(:,:),intent(in)    :: topg           !> present bedrock topography
    integer, dimension(:,:), intent(in)   :: mask           !> grid type mask
    real(dp), intent(in)                  :: marine_limit   !> lower limit on topography elevation for ice to be present
    real(dp), intent(in) :: calving_fraction                !> fraction of ice lost when calving; used with whichcalving = 2
    real(dp), intent(in) :: eus                             !> eustatic sea level
    real(dp),dimension(:,:),intent(out) :: calving_thck     !> thickness lost due to calving

    integer :: ew,ns

    !---------------------------------------------------------------------
   
    calving_thck(:,:) = 0.d0

    select case (whichcalving)

    case(CALVING_NONE)    ! do nothing

        
    case(CALVING_FLOAT_ZERO) ! set thickness to zero if ice is floating

      where (GLIDE_IS_FLOAT(mask))
         calving_thck = thck
         thck = 0.0d0
      end where

    case(CALVING_FLOAT_FRACTION) ! remove fraction of ice when floating

      do ns = 2,size(thck,2)-1
         do ew = 2,size(thck,1)-1
            if (GLIDE_IS_CALVING(mask(ew,ns))) then
               calving_thck(ew,ns) = calving_fraction * thck(ew,ns)
               thck(ew,ns) =  thck(ew,ns) - calving_thck(ew,ns)
               !mask(ew,ns) = ior(mask(ew,ns), GLIDE_MASK_OCEAN)
            end if
         end do
      end do

      ! if uncomment above mask update, then call parallel_halo(mask)

    case(CALVING_RELX_THRESHOLD) ! Set thickness to zero if relaxed bedrock is below a given depth

       where (relx <= marine_limit+eus)
          calving_thck = thck
          thck = 0.0d0
       end where
       
    case(CALVING_TOPG_THRESHOLD) ! Set thickness to zero at marine edge if present bedrock is below a given level

       where (GLIDE_IS_MARINE_ICE_EDGE(mask) .and. topg < marine_limit+eus)
          calving_thck = thck
          thck = 0.0d0
       end where

    ! Huybrechts grounding line scheme for Greenland initialization

    case(CALVING_HUYBRECHTS)

       if (eus > -80.d0) then
          where (relx <= 2.d0*eus)
             calving_thck = thck
             thck = 0.0d0
          end where
       elseif (eus <= -80.d0) then
          where (relx <= (2.d0*eus - 0.25d0*(eus + 80.d0)**2.d0))
             calving_thck = thck
             thck = 0.0d0
          end where
       end if
       
    end select
    
  end subroutine glide_calve_ice

!-------------------------------------------------------------------------

end module glide_calve

!---------------------------------------------------------------------------
