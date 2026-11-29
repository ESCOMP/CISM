
!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!                                                             
!   glimmer_utils.F90 - part of the Community Ice Sheet Model (CISM)  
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

!> Module containing utility code for Glimmer and CISM
!TODO - Move check_conformal and fix_bcs2d to Glint?  Used by glint_interp only.

module glimmer_utils

  use glimmer_global, only: dp
  use glimmer_paramets, only: iulog

  implicit none

  interface array_bcs
     module procedure array_bcs1d,array_bcs2d
  end interface

  interface check_conformal
     module procedure check_conformal_2d_real
  end interface

  interface point_diag
     module procedure point_diag_integer_2d
     module procedure point_diag_logical_2d
     module procedure point_diag_real8_2d
  end interface point_diag

  interface check_fill_values
     module procedure check_fill_values_real8_2d
     module procedure check_fill_values_real8_3d
  end interface check_fill_values

contains

  !> Returns the value of a 1D array location,checking first for the boundaries.
  !!
  !! the location is wrapped around the array boundaries until it falls within the array
  !! \author The value of the location in question.
  real(dp) function array_bcs1d(array,i)

    ! Arguments

    real(dp),dimension(:),intent(in) :: array !< The array to be indexed.
    integer,intent(in)               :: i     !< The location to be extracted.

    ! Internal variables

    integer :: n,ii

    n=size(array)
    ii=i

    if ((i<=n).and.(i>=1)) then
      array_bcs1d=array(i)
    endif

    do while (ii>n)
      ii=ii-n
    enddo

    do while (ii<1)
      ii=ii+n
    enddo

    array_bcs1d=array(ii)

  end function array_bcs1d

!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

  !> Returns the value of a 1D array location,checking first for the boundaries.
  !!
  !! the location is wrapped around the array boundaries until it falls within the array
  !! as array_bcs1d but for polar boundary conditions
  !! \author The value of the location in question.
  real(dp) function array_bcs_lats(array,i)


    ! Arguments

    real(dp),dimension(:),intent(in) :: array !< The array to be indexed.
    integer,intent(in) :: i !< The location to be extracted.

    ! Internal variables

    integer :: n,ii

    n=size(array)
    ii=i

    if ((i<=n).and.(i>=1)) then
      array_bcs_lats=array(i)
      return
    endif

    if (ii>n) then
      ii=2*n-ii
      array_bcs_lats=-180.d0+array(ii)
    endif

    if (ii<1) then
      ii=1-ii
      array_bcs_lats=180.d0-array(ii)
    endif

  end function array_bcs_lats

!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

  !> Returns the value of an array 
  !! location, checking first for the boundaries. 
  !! Over-the-pole boundary conditions are implemented here.
  !! \return The value of the location specified.
  real(dp) function array_bcs2d(array,i,j)

    ! Arguments

    real(dp),dimension(:,:),intent(in) :: array !< Array to be indexed
    integer,intent(in) :: i !< The location to be extracted    
    integer,intent(in) :: j !< The location to be extracted

    ! Internal variables

    integer :: nx,ny,ii,jj

    nx=size(array,1) ; ny=size(array,2)

    if ((i>=1).and.(i<=nx).and.(j>=1).and.(j<=ny)) then
      array_bcs2d=array(i,j)
      return
    endif

    ii=i ; jj=j

    if (jj>ny) then
      jj=2*ny-jj
      ii=ii+nx/2
    endif

    if (jj<1) then
      jj=1-jj
      ii=ii+nx/2
    endif

    do while (ii>nx) 
      ii=ii-nx
    enddo

    do while (ii<1)
      ii=ii+nx
    enddo  

    array_bcs2d=array(ii,jj)

  end function array_bcs2d

!++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

  subroutine fix_bcs2d(i,j,nx,ny)

  !> Adjusts array location indices
  !! so that they fall within the domain.

    integer,intent(inout) :: i !< The location of interest
    integer,intent(inout) :: j !< The location of interest
    integer,intent(in) :: nx  !< The size of the domain (number of points in each direction)
    integer,intent(in) :: ny  !< The size of the domain (number of points in each direction)

    if ((i>=1).and.(i<=nx).and.(j>=1).and.(j<=ny)) return

    if (j>ny) then
      j=2*ny-j
      i=i+nx/2
    endif

    if (j<1) then
      j=1-j
      i=i+nx/2
    endif

    do while (i>nx) 
      i=i-nx
    enddo

    do while (i<1)
      i=i+nx
    enddo  

  end subroutine fix_bcs2d

!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

  subroutine check_conformal_2d_real(array1,array2,label)

  !> Checks that two arrays are of the same size.

    use glimmer_log

    real(dp),dimension(:,:),intent(in) :: array1 !< The array 1 to be checked
    real(dp),dimension(:,:),intent(in) :: array2 !< The array 2 to be checked
    character(*),intent(in),optional :: label    !< Optional label, to facilitate bug tracking if the check fails.

    if ((size(array1,1)/=size(array2,1)).or.(size(array1,2)/=size(array2,2))) then
      if (present(label)) then
        call write_log('Non-conformal arrays. Label: '//label,GM_FATAL,__FILE__,__LINE__)
      else
        call write_log('ERROR: Non-conformal arrays. No label',GM_FATAL,__FILE__,__LINE__)
      endif
    endif

  end subroutine check_conformal_2d_real

!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

  !> compute horizontal sum for each vertical level
  !!
  !! Calculates the sum of a given three-dimensional field at each
  !! level. The vertical coordinate of the input is the first index of
  !! the array.
  !! \return
  !! A one-dimensional array of the same size as the first dimension of
  !! inp is returned, containing the sum of inp for 
  !! each level.
  function hsum(inp)


    implicit none

    real(dp),dimension(:,:,:),intent(in) :: inp !< The input array. The first index is the vertical, the othe two horizontal.
    real(dp),dimension(size(inp,dim=1))  :: hsum
  
    integer up

    do up=1,size(inp,dim=1)
       hsum(up) = sum(inp(up,:,:))
    end do

  end function hsum

!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

  !> Calculates the sum of a given two-dimensional field along one axis.
  !! Within GLIMMER, this function calculates the mean vertical profile
  !! in a 2D vertical slice. 
  !! \return
  !! A one-dimensional array of the same size as the first dimension of
  !! inp is returned, containing the sum of inp for 
  !! each row.

  function lsum(inp)


    implicit none

    real(dp),dimension(:,:), intent(in) :: inp !< Input array
    real(dp),dimension(size(inp,dim=1)) :: lsum
    
    lsum = sum(inp(:,:),dim=2)

  end function lsum

  !+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

  !> Tridiagonal solver. All input/output arrays should have the 
  !! same number of elements.

  subroutine tridiag(a,b,c,x,y)

    real(dp), dimension(:), intent(in)  :: a !< Lower diagonal; a(1) is ignored.
    real(dp), dimension(:), intent(in)  :: b !< Center diagonal
    real(dp), dimension(:), intent(in)  :: c !< Upper diagonal; c(n) is ignored.
    real(dp), dimension(:), intent(out) :: x !< Unknown vector
    real(dp), dimension(:), intent(in)  :: y !< Right-hand side

    real(dp), dimension(size(a)) :: aa
    real(dp), dimension(size(a)) :: bb

    integer :: n,i

    n = size(a)

    aa(1) = c(1)/b(1)
    bb(1) = y(1)/b(1)

    do i = 2,n
       aa(i) = c(i) / (b(i)-a(i)*aa(i-1))
       bb(i) = (y(i)-a(i)*bb(i-1)) / (b(i)-a(i)*aa(i-1))
    end do

    x(n) = bb(n)

    do i = n-1,1,-1
       x(i) = bb(i)-aa(i)*x(i+1)
    end do

  end subroutine tridiag

  !+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

  !> Strip leading and trailing single or double quotes from a string.
  !! Returns the string with these quote characters removed, or a copy of the original
  !! string if it didn't have leading and trailing quotes.
  function strip_quotes(str) result(stripped_str)
    character(len=*), intent(in) :: str
    character(len=len(str)) :: stripped_str

    integer :: n

    n = len_trim(str)
    if ((str(1:1) == "'" .and. str(n:n) == "'") .or. &
         (str(1:1) == '"' .and. str(n:n) == '"')) then
       ! This is a quoted string; return the string with the leading and trailing quotes removed
       stripped_str = str(2:(n-1))
    else
       stripped_str = str
    end if
  end function strip_quotes

  !+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

  subroutine calc_lsrf_usrf(thck, topg, eus, lsrf, usrf)

    ! Calculate the elevation of the lower and upper surface of the ice,
    ! given the thickness and bed topography.

    ! Note: This subroutine computes over all grid cells, not just locally owned.
    !       Output will be correct in halos only if the input is correct.
    !       Generally the units will be meters, but the output will be correct
    !        as long as the units are mutually consistent.

    use glimmer_physcon, only : rhoi, rhoo

    implicit none

    real(dp), intent(in),  dimension(:,:) :: thck   !> ice thickness
    real(dp), intent(in),  dimension(:,:) :: topg   !> bedrock topography elevation
    real(dp), intent(in)                  :: eus    !> global sea level

    real(dp), intent(out), dimension(:,:) :: lsrf   !> lower ice surface elevation
    real(dp), intent(out), dimension(:,:) :: usrf   !> upper ice surface elevation

    ! Compute lsrf by considering whether the ice is floating or not
    ! For ice-free land, lsrf = topg
    ! For ice-free ocean, lsrf = 0

    where (topg - eus < (-rhoi/rhoo) * thck)
       lsrf = eus - (rhoi/rhoo) * thck
    elsewhere
       lsrf = topg
    end where

    ! Compute usrf
    usrf = lsrf + thck

  end subroutine calc_lsrf_usrf

  !+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

  subroutine point_diag_integer_2d(&
       field,  field_string,   &
       ipt,    jpt,    rpt,    &
       irange, jrange,         &
       fmt_str)

    use cism_parallel, only: this_rank

    ! Write the value of a field in a small neighborhood around a central point

    ! input/output arguments

    integer, dimension(:,:), intent(in) :: &
         field                        ! field to be written to stdout

    character(*), intent(in) :: &
         field_string                 ! field name or a similar string, e.g. 'ice_mask'

    integer, intent(in) :: &
         ipt, jpt, rpt                ! i and j coordinates and processor rank of central point

    integer, intent(in) :: &
         irange,                    & ! range of diagnostic output in i direction
         jrange                       ! range of diagnostic output in j direction

    character(len=*), intent(in), optional :: &
         fmt_str                      ! string for fortran formatted output, default = '(f10.3)'

    ! local variables

    integer :: i, j
    integer :: ilo, jlo, ihi, jhi
    integer :: left_range, right_range
    character(8) :: fmtstr               ! string for fortran formatted output

    if (this_rank == rpt) then

       if (present(fmt_str)) then
          fmtstr = trim(fmt_str)
!          write(iulog,*) 'In point_diag, fmtstr = ', trim(fmtstr)
       else
          fmtstr = '(i10)'
!          write(iulog,*) 'In point_diag, fmtstr = ', trim(fmtstr)
       endif

       if (mod(irange,2) == 0) then  ! even number
          ilo = ipt - irange/2
          ihi = ipt + irange/2 - 1
       else   ! odd number
          ilo = ipt - (irange-1)/2
          ihi = ipt + (irange-1)/2
       endif

       if (mod(jrange,2) == 0) then  ! even number
          jlo = jpt - jrange/2
          jhi = jpt + jrange/2 - 1
       else   ! odd number
          jlo = jpt - (jrange-1)/2
          jhi = jpt + (jrange-1)/2
       endif

       ! Make sure all points are in bounds
       ilo = max(ilo,1)
       ihi = min(ihi,size(field,1))
       jlo = max(jlo,1)
       jhi = min(jhi,size(field,2))

       ! Write to stdout

       write(iulog,*) ' '
       write(iulog,*) trim(field_string), ': i, j, rank =', ipt, jpt, rpt
       do j = jhi, jlo, -1    ! top to bottom
          do i = ilo, ihi     ! left to right
             write(iulog,fmtstr,advance='no') field(i,j)
          enddo
          write(iulog,*) ' '
       enddo

    endif  ! this_rank = rtest

  end subroutine point_diag_integer_2d

!--------------------------------------------------------------------------

  subroutine point_diag_logical_2d(&
       field,  field_string,   &
       ipt,    jpt,    rpt,    &
       irange, jrange,         &
       fmt_str)

    use cism_parallel, only: this_rank

    ! Write the value of a field in a small neighborhood around a central point

    ! input/output arguments

    logical, dimension(:,:), intent(in) :: &
         field                        ! field to be written to stdout

    character(*), intent(in) :: &
         field_string                 ! field name or a similar string, e.g. 'ice_mask'

    integer, intent(in) :: &
         ipt, jpt, rpt                ! i and j coordinates and processor rank of central point

    integer, intent(in) :: &
         irange,                    & ! range of diagnostic output in i direction
         jrange                       ! range of diagnostic output in j direction

    character(len=*), intent(in), optional :: &
         fmt_str                      ! string for fortran formatted output, default = '(f10.3)'

    ! local variables

    integer :: i, j
    integer :: ilo, jlo, ihi, jhi
    integer :: left_range, right_range
    character(8) :: fmtstr               ! string for fortran formatted output

    if (this_rank == rpt) then

       if (present(fmt_str)) then
          fmtstr = trim(fmt_str)
!          write(iulog,*) 'In point_diag, fmtstr = ', trim(fmtstr)
       else
          fmtstr = '(L10)'
!          write(iulog,*) 'In point_diag, fmtstr = ', trim(fmtstr)
       endif

       if (mod(irange,2) == 0) then  ! even number
          ilo = ipt - irange/2
          ihi = ipt + irange/2 - 1
       else   ! odd number
          ilo = ipt - (irange-1)/2
          ihi = ipt + (irange-1)/2
       endif

       if (mod(jrange,2) == 0) then  ! even number
          jlo = jpt - jrange/2
          jhi = jpt + jrange/2 - 1
       else   ! odd number
          jlo = jpt - (jrange-1)/2
          jhi = jpt + (jrange-1)/2
       endif

       ! Make sure all points are in bounds
       ilo = max(ilo,1)
       ihi = min(ihi,size(field,1))
       jlo = max(jlo,1)
       jhi = min(jhi,size(field,2))

       ! Write to stdout

       write(iulog,*) ' '
       write(iulog,*) trim(field_string), ': i, j, rank =', ipt, jpt, rpt
       do j = jhi, jlo, -1    ! top to bottom
          do i = ilo, ihi     ! left to right
             write(iulog,fmtstr,advance='no') field(i,j)
          enddo
          write(iulog,*) ' '
       enddo

    endif  ! this_rank = rtest

  end subroutine point_diag_logical_2d

!--------------------------------------------------------------------------

  subroutine point_diag_real8_2d(&
       field,  field_string,   &
       ipt,    jpt,    rpt,    &
       irange, jrange,         &
       fmt_str)

    use cism_parallel, only: this_rank

    ! Write the value of a field in a small neighborhood around a central point

    ! input/output arguments

    real(dp), dimension(:,:), intent(in) :: &
         field                        ! field to be written to stdout

    character(*), intent(in) :: &
         field_string                 ! field name or a similar string, e.g. 'thck' or 'thck (m)'

    integer, intent(in) :: &
         ipt, jpt, rpt                ! i and j coordinates and processor rank of central point

    integer, intent(in) :: &
         irange,                    & ! range of diagnostic output in i direction
         jrange                       ! range of diagnostic output in j direction

    character(len=*), intent(in), optional :: &
         fmt_str                      ! string for fortran formatted output, default = '(f10.3)'

    ! local variables

    integer :: i, j
    integer :: ilo, jlo, ihi, jhi
    character(8) :: fmtstr               ! string for fortran formatted output

    if (this_rank == rpt) then

       if (present(fmt_str)) then
          fmtstr = trim(fmt_str)
       else
          fmtstr = '(f10.3)'
       endif

!       write(iulog,*) 'In point_diag, fmtstr = ', trim(fmtstr)

       if (mod(irange,2) == 0) then  ! even number
          ilo = ipt - irange/2
          ihi = ipt + irange/2 - 1
       else   ! odd number
          ilo = ipt - (irange-1)/2
          ihi = ipt + (irange-1)/2
       endif

       if (mod(jrange,2) == 0) then  ! even number
          jlo = jpt - jrange/2
          jhi = jpt + jrange/2 - 1
       else   ! odd number
          jlo = jpt - (jrange-1)/2
          jhi = jpt + (jrange-1)/2
       endif

       ! Make sure all points are in bounds
       ilo = max(ilo,1)
       ihi = min(ihi,size(field,1))
       jlo = max(jlo,1)
       jhi = min(jhi,size(field,2))

       ! Write to stdout
       write(iulog,*) ' '
       write(iulog,*) trim(field_string), ': i, j, rank =', ipt, jpt, rpt
       do j = jhi, jlo, -1    ! top to bottom
          do i = ilo, ihi     ! left to right
             write(iulog,fmtstr,advance='no') field(i,j)
          enddo
          write(iulog,*) ' '
       enddo

    endif  ! this_rank = rpt

  end subroutine point_diag_real8_2d

!--------------------------------------------------------------------------

  subroutine double_to_binary(&
       x, binary_str, binary_full, binary_sign, binary_exponent, binary_mantissa)

    ! Find the internal binary representation of a double-precision floating point number
    ! Based on the IEEE-754 standard

    use glimmer_global, only: dp, i8
    implicit none

    real(dp), intent(in) :: x
    character(len=64), intent(out) :: binary_str    ! string representation of the binary number

    integer(i8), intent(out), optional :: binary_full      ! 64 bits
    integer, intent(out), optional :: binary_sign          ! 1 bit
    integer, intent(out), optional :: binary_exponent      ! 11 bits
    integer(i8), intent(out), optional :: binary_mantissa  ! 52 bits

    integer :: i
    character(len=1) :: bin(64)
    integer (i8) :: binary_number
    integer :: sign_bit
    integer :: exponent_bits
    integer :: mantissa_bits

    logical :: verbose_binary = .false.

    ! Transfer the double value into a 64-bit integer
    binary_number = transfer(x, binary_number)

    ! Get the sign bit (bit 64)
    sign_bit = IAND(ishft(binary_number, -63), INT(1, 8))

    ! Get the exponent bits (bits 63–53)
    exponent_bits = IAND(ishft(binary_number, -52), INT(Z'7FF', 8))

    ! Extract mantissa (fraction) bits (bits 52–1)
    mantissa_bits = IAND(binary_number, INT(Z'FFFFFFFFFFFFF', 8))

    if (present(binary_full)) binary_full = binary_number
    if (present(binary_sign)) binary_sign = sign_bit
    if (present(binary_exponent)) binary_exponent = exponent_bits
    if (present(binary_mantissa)) binary_mantissa = mantissa_bits

    if (verbose_binary) then
       write(iulog,*) ' '
       write(iulog,*) 'x =', x
       write(iulog,*) 'IEEE-754 double precision representation of x:'
       write(iulog,*) 'Sign bit: ', sign_bit
       write(iulog,*) 'Exponent (11 bits):', exponent_bits
       write(iulog,*) 'Mantissa (52 bits):', mantissa_bits
    endif

    ! Convert full 64-bit integer to a binary string
    do i = 1, 64
        if (btest(binary_number, 64 - i)) then
            bin(i) = '1'
        else
            bin(i) = '0'
        end if
    end do

    binary_str = concat(bin)
    if (verbose_binary) then
       write(iulog,*) 'Full 64-bit binary:'
       write(iulog,*) ' ', binary_str
    endif

  end subroutine double_to_binary


  pure function concat(arr) result(str)
    ! Turn a character array into a string

    character(len=*), intent(in) :: arr(:)
    character(len=size(arr)) :: str
    integer :: k

    do k = 1, size(arr)
       str(k:k) = arr(k)
    end do

  end function concat

!****************************************************************************

! The following subroutines check an input field for fill values.
! By default, the fill value is given by netcdf_fill_value in glimmer_paramets,
!  and fill values are replaced by zeroes.
! Optionally, the user can pass in a different fill value and replacement value.

  subroutine check_fill_values_real8_2d(&
       field,                     &
       fill_value_in,             &
       replacement_value_in,      &
       scale_factor_in)

    use glimmer_paramets, only: netcdf_fill_value

    ! input-output arguments

    real(dp), dimension(:,:), intent(inout) :: field
    real(dp), intent(in), optional :: fill_value_in
    real(dp), intent(in), optional :: replacement_value_in

    ! A scale factor should be passed in, for instance, if the netCDF data have units
    ! of 1/yr, but there is a scale factor of scyr converting the data to units of 1/s.
    real(dp), intent(in), optional :: scale_factor_in

    ! local variables
    real(dp) :: fill_value, replacement_value, scale_factor

    if (present(fill_value_in)) then
       fill_value = fill_value_in
    else
       fill_value = netcdf_fill_value
    endif

    if (present(replacement_value_in)) then
       replacement_value = replacement_value_in
    else
       replacement_value = 0.0d0
    endif

    if (present(scale_factor_in)) then
       scale_factor = scale_factor_in
    else
       scale_factor = 1.0d0
    endif

    ! Overwrite any values whose magnitude is similar to or greater than fill_value.
    where (abs(field)*scale_factor > 0.99d0 * fill_value)
       field = replacement_value
    endwhere

  end subroutine check_fill_values_real8_2d

!--------------------------------------------------------------------------------

  subroutine check_fill_values_real8_3d(&
       field,                   &
       fill_value_in,           &
       replacement_value_in,    &
       scale_factor_in)

    use glimmer_paramets, only: netcdf_fill_value

    ! input-output arguments

    real(dp), dimension(:,:,:), intent(inout) :: field
    real(dp), intent(in), optional :: fill_value_in
    real(dp), intent(in), optional :: replacement_value_in

    ! A scale factor should be passed in, for instance, if the netCDF data have units
    ! of 1/yr, but there is a scale factor of scyr converting the data to units of 1/s.
    real(dp), intent(in), optional :: scale_factor_in

    ! local variables
    real(dp) :: fill_value, replacement_value, scale_factor

    if (present(fill_value_in)) then
       fill_value = fill_value_in
    else
       fill_value = netcdf_fill_value
    endif

    if (present(replacement_value_in)) then
       replacement_value = replacement_value_in
    else
       replacement_value = 0.0d0
    endif

    if (present(scale_factor_in)) then
       scale_factor = scale_factor_in
    else
       scale_factor = 1.0d0
    endif

    ! Overwrite any values whose magnitude is similar to or greater than fill_value.
    where (abs(field)*scale_factor > 0.99d0 * fill_value)
       field = replacement_value
    endwhere

  end subroutine check_fill_values_real8_3d

!****************************************************************************

  subroutine index_sort(array, index)

    ! Index sort: returns index such that array(index(1)) <= array(index(2)) <= ... <= array(index(n)).
    ! array is not changed. The sort is stable: entries with equal values keep their original order.
    ! The method is a bottom-up (non-recursive) merge sort: sorted runs of length 1, 2, 4, ... are
    !  merged pairwise, using a work array, until one run covers the whole array.

    use glimmer_log

    real(dp), dimension(:), intent(in) :: array   ! values to be sorted
    integer,  dimension(:), intent(out) :: index  ! indices of the values, from lowest to highest value

    integer, dimension(size(array)) :: work
    integer :: n, width, lo, mid, hi, i, j, k

    n = size(array)
    if (size(index) /= n) then
       call write_log('index_sort: array and index have different sizes', GM_FATAL, __FILE__, __LINE__)
    endif

    do i = 1, n
       index(i) = i
    enddo

    width = 1
    do while (width < n)
       lo = 1
       do while (lo + width <= n)
          ! merge the sorted runs index(lo:mid) and index(mid+1:hi)
          mid = lo + width - 1
          hi = min(lo + 2*width - 1, n)
          i = lo
          j = mid + 1
          k = lo
          do while (i <= mid .and. j <= hi)
             if (array(index(j)) < array(index(i))) then   ! take from the left run on ties (stable)
                work(k) = index(j)
                j = j + 1
             else
                work(k) = index(i)
                i = i + 1
             endif
             k = k + 1
          enddo
          do while (i <= mid)
             work(k) = index(i)
             i = i + 1
             k = k + 1
          enddo
          do while (j <= hi)
             work(k) = index(j)
             j = j + 1
             k = k + 1
          enddo
          index(lo:hi) = work(lo:hi)
          lo = lo + 2*width
       enddo
       width = 2*width
    enddo

  end subroutine index_sort

!****************************************************************************

end module glimmer_utils

!**************************************************************************** 
