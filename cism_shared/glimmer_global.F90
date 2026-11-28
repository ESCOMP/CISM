!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!                                                             
!   glimmer_global.F90 - part of the Community Ice Sheet Model (CISM)  
!                                                              
!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!
!   Copyright (C) 2005-2018
!   CISM contributors - see AUTHORS file for list of contributors
!
!   This file is part of CISM.
!
!   CISM is free software: you can redistribute it and/or modify it
!   under the terms of the Lesser GNU General Public License as published
!   by the Free Software Foundation, either version 3 of the License, or
!   (at your option) any later version.
!
!   CISM is distributed in the hope that it will be useful,
!   but WITHOUT ANY WARRANTY; without even the implied warranty of
!   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
!   Lesser GNU General Public License for more details.
!
!   You should have received a copy of the Lesser GNU General Public License
!   along with CISM. If not, see <http://www.gnu.org/licenses/>.
!
!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

#ifdef HAVE_CONFIG_H
#include "config.inc"
#endif

module glimmer_global

  !> Module holding global variables for CISM.
  !> Holds real and integer kind values and other global code parameters.

  implicit none

  !> Single precision --- Fortran single-precision real-type kind value
  integer,parameter :: sp = kind(1.0)

  !> Double precision --- Fortran double-precision real-type kind value
  integer,parameter :: dp = kind(1.0d0)
  
  ! Integer kinds
  ! Note: Integers are i4 by default.
  !       i8 integers can be used to generate reproducible sums
  integer, parameter :: i4 = kind(1)
  integer, parameter :: i8 = kind(1_8)

  integer,parameter :: size_t = kind(1)

  integer,parameter :: fname_length=200 !< Specifies the length of character string variables used to hold filenames.
  integer,parameter :: msg_length=500   !< length of message buffers

  character, parameter :: dirsep = '/'
  !> directory separator

  !> ASCII linefeed and carriage-return characters,
  !> and set up default newline appropriate for UNIX-type systems
  character, parameter :: linefeed = achar(10)          !< ASCII linefeed
  character, parameter :: char_ret = achar(13)          !< ASCII carriage-return
  character(2), parameter :: cr_lf = char_ret//linefeed !< default newline appropriate for UNIX-type systems
  character, parameter :: endline = linefeed

end module glimmer_global
