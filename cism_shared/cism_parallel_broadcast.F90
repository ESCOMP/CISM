!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!                                                             
!   cism_parallel_broadcast.F90 - part of the Community Ice Sheet Model (CISM)  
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

module cism_parallel_broadcast

  ! Broadcasts from the main task to all tasks (interface broadcast).
  ! This module is one of the cism_parallel_* modules that the module cism_parallel uses;
  !  other code reaches these routines through cism_parallel.

  use glimmer_global, only : dp, sp
  use cism_parallel_core

  implicit none

  interface broadcast
     module procedure broadcast_character
     module procedure broadcast_integer
     module procedure broadcast_integer_1d
     module procedure broadcast_integer_2d
     module procedure broadcast_logical
     module procedure broadcast_logical_1d
     module procedure broadcast_real4
     module procedure broadcast_real4_1d
     module procedure broadcast_real8     
     module procedure broadcast_real8_1d
     module procedure broadcast_real8_2d
  end interface

contains

!=======================================================================

  ! subroutines belonging to the broadcast interface

  subroutine broadcast_character(c, proc)

    use mpi_mod
    implicit none
    character(len=*) :: c
    integer, intent(in), optional :: proc  ! optional argument indicating which processor to broadcast from

    integer :: ierror, n
    integer :: source ! local variable indicating which processor to broadcast from

    ! begin
    if (present(proc)) then
       source = proc
    else
       source = main_rank
    endif
    n = len(c)
    call mpi_bcast(c,n,mpi_character,source,comm,ierror)

  end subroutine broadcast_character


  subroutine broadcast_integer(i, proc)

    use mpi_mod
    implicit none
    integer :: i
    integer, intent(in), optional :: proc  ! optional argument indicating which processor to broadcast from

    integer :: ierror
    integer :: source ! local variable indicating which processor to broadcast from

    ! begin
    if (present(proc)) then
       source = proc
    else
       source = main_rank
    endif
    call mpi_bcast(i,1,mpi_integer,source,comm,ierror)

  end subroutine broadcast_integer


  subroutine broadcast_integer_1d(a, proc)

    use mpi_mod
    implicit none
    integer,dimension(:) :: a
    integer, intent(in), optional :: proc  ! optional argument indicating which processor to broadcast from

    integer :: ierror
    integer :: source ! local variable indicating which processor to broadcast from

    ! begin
    if (present(proc)) then
       source = proc
    else
       source = main_rank
    endif
    call mpi_bcast(a,size(a),mpi_integer,source,comm,ierror)

  end subroutine broadcast_integer_1d


  subroutine broadcast_logical(l, proc)

    use mpi_mod
    implicit none
    logical :: l
    integer, intent(in), optional :: proc  ! optional argument indicating which processor to broadcast from

    integer :: ierror
    integer :: source ! local variable indicating which processor to broadcast from

    ! begin
    if (present(proc)) then
       source = proc
    else
       source = main_rank
    endif
    call mpi_bcast(l,1,mpi_logical,source,comm,ierror)

  end subroutine broadcast_logical


  subroutine broadcast_logical_1d(l, proc)

    use mpi_mod
    implicit none
    logical,dimension(:) :: l
    integer, intent(in), optional :: proc  ! optional argument indicating which processor to broadcast from

    integer :: ierror
    integer :: source ! local variable indicating which processor to broadcast from

    ! begin
    if (present(proc)) then
       source = proc
    else
       source = main_rank
    endif
    call mpi_bcast(l,size(l),mpi_logical,source,comm,ierror)

  end subroutine broadcast_logical_1d


  subroutine broadcast_real4(r, proc)

    use mpi_mod
    implicit none
    real(sp) :: r
    integer, intent(in), optional :: proc  ! optional argument indicating which processor to broadcast from

    integer :: ierror
    integer :: source ! local variable indicating which processor to broadcast from

    ! begin
    if (present(proc)) then
       source = proc
    else
       source = main_rank
    endif
    call mpi_bcast(r,1,mpi_real4,source,comm,ierror)

  end subroutine broadcast_real4


  subroutine broadcast_real4_1d(a, proc)

    use mpi_mod
    implicit none
    real(sp),dimension(:) :: a
    integer, intent(in), optional :: proc  ! optional argument indicating which processor to broadcast from

    integer :: ierror
    integer :: source ! local variable indicating which processor to broadcast from

    ! begin
    if (present(proc)) then
       source = proc
    else
       source = main_rank
    endif
    call mpi_bcast(a,size(a),mpi_real4,source,comm,ierror)

  end subroutine broadcast_real4_1d


  subroutine broadcast_real8(r, proc)

    use mpi_mod
    implicit none
    real(dp) :: r
    integer, intent(in), optional :: proc  ! optional argument indicating which processor to broadcast from

    integer :: ierror
    integer :: source ! local variable indicating which processor to broadcast from

    ! begin
    if (present(proc)) then
       source = proc
    else
       source = main_rank
    endif
    call mpi_bcast(r,1,mpi_real8,source,comm,ierror)

  end subroutine broadcast_real8


  subroutine broadcast_real8_1d(a, proc)

    use mpi_mod
    implicit none
    real(dp),dimension(:) :: a
    integer, intent(in), optional :: proc  ! optional argument indicating which processor to broadcast from

    integer :: ierror
    integer :: source ! local variable indicating which processor to broadcast from

    ! begin
    if (present(proc)) then
       source = proc
    else
       source = main_rank
    endif
    call mpi_bcast(a,size(a),mpi_real8,source,comm,ierror)

  end subroutine broadcast_real8_1d


  subroutine broadcast_integer_2d(a, proc)

    use mpi_mod
    implicit none
    integer,dimension(:,:) :: a
    integer, intent(in), optional :: proc  ! optional argument indicating which processor to broadcast from

    integer :: ierror
    integer :: source ! local variable indicating which processor to broadcast from

    ! begin
    if (present(proc)) then
       source = proc
    else
       source = main_rank
    endif
    !    call mpi_bcast(a,size(a),mpi_real8,source,comm,ierror)
    call mpi_bcast(a,size(a),mpi_integer,source,comm,ierror)

  end subroutine broadcast_integer_2d


  subroutine broadcast_real8_2d(a, proc)

    use mpi_mod
    implicit none
    real(dp),dimension(:,:) :: a
    integer, intent(in), optional :: proc  ! optional argument indicating which processor to broadcast from

    integer :: ierror
    integer :: source ! local variable indicating which processor to broadcast from

    ! begin
    if (present(proc)) then
       source = proc
    else
       source = main_rank
    endif
    !    call mpi_bcast(a,size(a),mpi_real8,source,comm,ierror)
    call mpi_bcast(a,size(a),mpi_real8,source,comm,ierror)

  end subroutine broadcast_real8_2d

!=======================================================================

end module cism_parallel_broadcast

!=======================================================================
