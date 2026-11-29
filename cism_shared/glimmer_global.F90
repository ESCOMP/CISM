!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!                                                             
!   glimmer_global.F90 - part of the Community Ice Sheet Model (CISM)  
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
