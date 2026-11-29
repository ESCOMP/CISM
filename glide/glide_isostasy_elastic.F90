!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!                                                             
!   glide_isostasy_elastic.F90 - part of the Community Ice Sheet Model (CISM)  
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

module glide_isostasy_elastic

  !> handle elastic lithosphere

  !> NOTE: Glide runs on a single task with no halo cells, so the elastic lithosphere
  !>       calculation is done directly on the (global) model arrays.
  !>       Glissade has its own parallel isostasy modules.

  use glimmer_global, only : dp
  use glimmer_paramets, only: iulog
  use glide_types, only: glide_isos_elastic
  use glimmer_utils, only: point_diag

  implicit none

  real(dp), private, parameter :: r_lr = 6.d0   ! influence of disk load at (0,0) is felt within a radius of r_lr*rbel_r

  private :: init_rbel, rbel_ow, rbel_iw

  logical, parameter :: verbose_elastic = .false.

!-------------------------------------------------------------------------

contains

!-------------------------------------------------------------------------
  
  subroutine init_elastic(rbel, deltax)

    !> initialise elastic lithosphere calculations

    use glimmer_physcon, only : pi
    implicit none

    type(glide_isos_elastic) :: rbel          !> structure holding elastic lithosphere data
    real(dp), intent(in) :: deltax      !> grid spacing

    ! local variables
    real(dp) :: a     ! radius of disk
    real(dp) :: r     ! distance from centre
    integer :: i,j

    ! calculate a so that a circle of radius a is equivalent to a square with size deltax
    a = deltax/sqrt(pi)

    ! initialise w
    call init_rbel(rbel, a)

    ! calculate size of operator
    rbel%wsize = int(r_lr*rbel%lr/deltax)

    ! allocate memory for operator
    allocate(rbel%w(0:rbel%wsize,0:rbel%wsize))

    ! calculating points within disk
    rbel%w(0,0) = rbel_iw(rbel,0.d0)
    r = deltax/rbel%lr
    rbel%w(0,1) = rbel_iw(rbel,r)
    rbel%w(1,0) = rbel%w(0,1)

    ! calculating points outside disk
    do j=0,rbel%wsize
       do i=2,rbel%wsize
          r = deltax * sqrt(real(i)**2 + real(j)**2)/rbel%lr
          rbel%w(i,j) = rbel_ow(rbel,r)
       end do
    end do

    do j=2,rbel%wsize
       do i=0,1
          r = deltax * sqrt(real(i)**2 + real(j)**2)/rbel%lr
          rbel%w(i,j) = rbel_ow(rbel,r)
       end do
    end do

    i=1
    j=1
    r = deltax * sqrt(real(i)**2 + real(j)**2)/rbel%lr
    rbel%w(i,j) = rbel_ow(rbel,r)

  end subroutine init_elastic

!-------------------------------------------------------------------------

  subroutine calc_elastic(&
       rbel,  load_factors,  load,  &
       idiag, jdiag)

    !> Calculate surface loading effect using elastic lithosphere approximation.
    !> Functionally equivalent to subroutine calc_elastic from Glimmer's original isostasy model.

    use cism_parallel, only: main_task

    implicit none

    type(glide_isos_elastic) :: rbel                             !> structure holding elastic litho data
    real(dp), dimension(:,:), intent(in)  :: load_factors  !> load mass divided by mantle density
    real(dp), dimension(:,:), intent(out) :: load          !> loading effect due to load_factors


    ! The following are needed only for diagnostic prints
    integer, intent(in) :: &
         idiag, jdiag                              !> coordinates of diagnostic point

    ! local variables

    integer :: ewn, nsn    !> grid dimensions

    integer :: i, j, n, m

    ! initialize

    ewn = size(load,1)
    nsn = size(load,2)

    load(:,:) = 0.0d0

    if (verbose_elastic .and. main_task) then
       write(iulog,*) 'ISOSTASY: calc_elastic'
       write(iulog,*) 'ewn/nsn =', ewn, nsn
    endif

    do j = 1, nsn

       if (verbose_elastic .and. main_task) then
          if (mod(j,100) == 0) write(iulog,*) 'j =', j   ! to see how fast the calculation is going
       endif

       do i = 1, ewn

          ! Compute load terms by summing over cells in the radius of influence
          do n = max(1,j-rbel%wsize), min(nsn,j+rbel%wsize)
             do m = max(1,i-rbel%wsize), min(ewn,i+rbel%wsize)
                load(i,j) = load(i,j) + load_factors(m,n) * rbel%w(abs(m-i),abs(n-j))
             end do
          end do

       end do  ! i
    end do  ! j

    if (verbose_elastic .and. main_task) then

       ! print value at diagnostic point
       i = idiag
       j = jdiag
       write(iulog,*) 'ISOSTASY: i, j, load:', i, j, load(i,j)

    endif  ! verbose_elastic

  end subroutine calc_elastic

!-------------------------------------------------------------------------

  subroutine finalise_elastic(rbel)
    !> clean-up data structure
    implicit none
    type(glide_isos_elastic) :: rbel     !> structure holding elastic litho data    

    deallocate(rbel%w)
  end subroutine finalise_elastic

!-------------------------------------------------------------------------

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  ! private subroutines
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  subroutine init_rbel(rbel, a)

    !> initialise elastic lithosphere calculations
    use glimmer_physcon, only: rhom,grav
    use glide_isostasy_kelvin
    implicit none
    type(glide_isos_elastic) :: rbel        !> structure holding elastic litho data
    real(dp), intent(in) :: a         !> radius of disk

    real(dp) :: dummy_a

    call set_kelvin(1.d-10,40)

    rbel%lr = (rbel%d/(rhom*grav))**0.25d0
    rbel%a  = a

    dummy_a = rbel%a/rbel%lr
    
    rbel%c1  =  dummy_a * dker(dummy_a)
    rbel%c2  = -dummy_a * dkei(dummy_a)
    rbel%cd3 =  dummy_a * dber(dummy_a)
    rbel%cd4 = -dummy_a * dbei(dummy_a)
    
  end subroutine init_rbel

!-------------------------------------------------------------------------

  function rbel_ow(rbel,r)
    use glide_isostasy_kelvin
    !> calculating deflection outside disk
    implicit none
    real(dp) :: rbel_ow
    real(dp), intent(in) :: r          !> radius, r should be scaled with lr
    type(glide_isos_elastic) :: rbel     !> structure holding elastic litho data
    
    rbel_ow = rbel%cd3*ker(r) + rbel%cd4*kei(r)
  end function rbel_ow

!-------------------------------------------------------------------------

  function rbel_iw(rbel,r)
    use glide_isostasy_kelvin
    !> calculating deflection inside disk
    implicit none
    real(dp) :: rbel_iw
    real(dp), intent(in) :: r          !> radius, r should be scaled with lr
    type(glide_isos_elastic) :: rbel         !> structure holding elastic litho data
    
    rbel_iw = 1.d0 + rbel%c1*ber(r) + rbel%c2*bei(r)
  end function rbel_iw

!-------------------------------------------------------------------------

end module glide_isostasy_elastic

!-------------------------------------------------------------------------
