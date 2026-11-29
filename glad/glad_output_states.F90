!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!                                                             
!   glad_output_states.F90 - part of the Community Ice Sheet Model (CISM)  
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

module glad_output_states

  ! This module defines routines for computing the output state variables that CISM sends
  ! to a climate model.

  use glimmer_global, only : dp
  use glissade_types, only : glissade_global_type, glissade_geometry_type
  
  implicit none
  private

  public :: set_output_states  ! set state fields output to a climate model

contains

  !++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

  subroutine set_output_states(instance, &
       ice_covered, topo, ice_sheet_grid_mask)

    use glad_type, only : glad_instance
    
    ! Arguments ----------------------------------------------------------------------------

    type(glad_instance), intent(in) :: instance
    real(dp),dimension(:,:),intent(out) :: ice_covered  ! whether each grid cell is ice-covered [0,1]
    real(dp),dimension(:,:),intent(out) :: topo         ! output surface elevation (m)
    real(dp),dimension(:,:),intent(out) :: ice_sheet_grid_mask !mask of ice sheet grid coverage

    ! Internal variables ----------------------------------------------------------------------

    integer :: nxl, nyl  ! local grid dimensions
    integer :: i, j      ! indices

    ! Begin subroutine code -------------------------------------------------------------------
    
    ! Initialize arrays. This shouldn't be necessary (because, if the below code is
    ! correct, all points should be explicitly assigned some value), but adds some safety
    ! in case any bugs creep into the below code.
    ice_covered(:,:) = 0.d0
    topo(:,:) = 0.d0
    ice_sheet_grid_mask(:,:) = 0.d0
    
    nxl = instance%lgrid%size%pt(1)
    nyl = instance%lgrid%size%pt(2)

    do j = 1, nyl
       do i = 1, nxl
          if (is_in_active_grid(instance%model%geometry, i, j)) then
             ice_sheet_grid_mask(i,j) = 1.d0

             if (instance%ice_covered_thck_scale > 0.d0) then
                ! fractional ice cover, increasing linearly with thickness up to ice_covered_thck_scale
                ice_covered(i,j) = min(1.d0, max(0.d0, instance%model%geometry%thck(i,j)) &
                                             / instance%ice_covered_thck_scale)
             elseif (is_ice_covered(instance%model%geometry, i, j)) then
                ice_covered(i,j) = 1.d0
             else
                ice_covered(i,j) = 0.d0
             end if

             ! Note that we use the same method for computing topo whether this point is
             ! ice-covered or ice-free. This is in contrast to the method for computing
             ! ice-free topo in glint_upscaling_gcm.
             topo(i,j) = instance%model%geometry%usrf(i,j)
             
          else
             ! Note that this logic implies that if (in theory) we had an ice-covered
             ! point outside the "active grid", it will get classified as ice-free for
             ! these purposes. This mimics the logic currently in glint_upscaling_gcm.
             ice_sheet_grid_mask(i,j) = 0.d0
             ice_covered(i,j) = 0.d0
             topo(i,j) = 0.d0
          end if

       end do
    end do

  end subroutine set_output_states

  
  !===================================================================

  logical function is_in_active_grid(geometry, i, j)
    ! Return true if the given point is inside the "active grid". The active grid includes
    ! any point that can receive a positive surface mass balance, which includes any
    ! point classified as land or ice sheet.
    type(glissade_geometry_type), intent(in) :: geometry
    integer, intent(in) :: i, j  ! point of interest

    real(dp) :: usrf     ! surface elevation (m)

    ! TODO(wjs, 2015-03-18) Could the logic here be replaced by the use of some existing
    ! mask? For now I am simply re-implementing the logic that was in glint.
    !
    ! (2021-09-01) See also https://github.com/ESCOMP/CISM/issues/41

    usrf = geometry%usrf(i,j)

    if (usrf > 0.d0) then
       ! points not at sea level are assumed to be land or ice sheet
       is_in_active_grid = .true.
    else
       is_in_active_grid = .false.
    end if

  end function is_in_active_grid
  
  !===================================================================

  logical function is_ice_covered(geometry, i, j)
    ! Return true if the given point is ice-covered


    type(glissade_geometry_type), intent(in) :: geometry
    integer, intent(in) :: i, j  ! point of interest

    real(dp) :: thck     ! ice thickness (m)

    ! TODO(wjs, 2015-03-18) The logic here should probably be replaced by the use of some
    ! existing mask. For now I am simply re-implementing the logic that was in glint.

    thck = geometry%thck(i,j)

    !TODO - Consider using a small positive threshold instead of 0.0d0
    if (thck > 0.d0) then
       is_ice_covered = .true.
    else
       is_ice_covered = .false.
    end if

  end function is_ice_covered

end module glad_output_states
