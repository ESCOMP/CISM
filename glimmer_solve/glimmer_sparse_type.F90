!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!                                                             
!   glimmer_sparse_type.F90 - part of the Community Ice Sheet Model (CISM)  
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

module glimmer_sparse_type
 
  use glimmer_global, only:dp
  implicit none

  ! SLAP solver methods (the method argument of sparse_easy_solve).
  ! Glide always uses the default (BiCG). Glissade maps its linear_solver option to these
  ! (glissade_velo_higher_slap); its native parallel solvers do not use this library.
  integer, parameter :: SLAP_PCG_INCH = -1   ! PCG with incomplete Cholesky preconditioner
  integer, parameter :: SLAP_BICG = 0        ! biconjugate gradient with LU preconditioner
  integer, parameter :: SLAP_GMRES = 1       ! GMRES with LU preconditioner
  
  ! sparse matrix type
  type sparse_matrix_type
     integer :: nonzeros  ! number of nonzero elements currently stored
     integer :: order     ! order of the matrix (e.g. number of rows)
     logical :: symmetric ! True only if triangle of the symmetric matrix stored
     integer, dimension(:), pointer :: col => NULL()        ! column index
     integer, dimension(:), pointer :: row => NULL()        ! row index
     real(kind=dp), dimension(:), pointer :: val => NULL()  ! values
  end type sparse_matrix_type

  type sparse_solver_options_base
        real(kind=dp) :: tolerance ! Error tolerance
        integer :: maxiters        ! Max iterations before giving up
        integer :: method
  end type

  ! size of sparse matrix 
  integer, parameter, private :: chunksize=1000

contains

  subroutine new_sparse_matrix(order,n,mat)
    ! create a new sparse matrix
    implicit none
    integer, intent(in) :: n          ! initial size of matrix (non-zeros)
    type(sparse_matrix_type) :: mat   ! matrix
    integer, intent(in) :: order      ! Order (number of rows and columns) of the matrix
    
    if (.not.associated(mat%col)) then
       allocate(mat%row(n))
       !SLAP's sparse column scheme looks past the assumed bounds of col to see
       !what sparse storage format we're in.  To avoid array bounds problems, we
       !add 2 to the column size.  See mailing list discussion at:
       !http://forge.nesc.ac.uk/pipermail/glimmer-discuss/2005-February/000078.html
       allocate(mat%col(n+2))
       allocate(mat%val(n))
    else
       if (size(mat%row).lt.n) then
          call del_sparse_matrix(mat)
          allocate(mat%row(n))
          allocate(mat%col(n+2))
          allocate(mat%val(n))
       end if
    end if
    mat%nonzeros = 0
    mat%order = order
    mat%symmetric = .false.
  end subroutine new_sparse_matrix

  subroutine copy_sparse_matrix(inmat,outmat)
    ! copy a sparse matrix.
    ! Slap workspace allocation on the new
    ! matrix is *not* done.
    implicit none
    type(sparse_matrix_type) :: inmat  ! matrix to be copied
    type(sparse_matrix_type) :: outmat ! result matrix

    call new_sparse_matrix(inmat%order,inmat%nonzeros,outmat)
    outmat%row(:) = inmat%row(:)
    outmat%col(:) = inmat%col(:)
    outmat%val(:) = inmat%val(:)
    outmat%nonzeros = inmat%nonzeros
    outmat%symmetric = inmat%symmetric
  end subroutine copy_sparse_matrix

  subroutine grow_sparse_matrix(matrix)
    ! grow sparse matrix
    implicit none
    type(sparse_matrix_type) :: matrix ! matrix

    integer, dimension(:), pointer :: newrow,newcol
    real(kind=dp), dimension(:), pointer :: newval
    integer oldsize

    oldsize = size(matrix%val)
    
    allocate(newrow(chunksize+oldsize))
    allocate(newcol(chunksize+oldsize))
    allocate(newval(chunksize+oldsize))
    write(*,*)size(matrix%col), size(matrix%row), size(matrix%val), size(newcol), size(newrow), size(newval)
    newcol(1:oldsize) = matrix%col(:)
    newrow(1:oldsize) = matrix%row(:)
    newval(1:oldsize) = matrix%val(:)

    deallocate(matrix%col)
    deallocate(matrix%row)
    deallocate(matrix%val)

    matrix%col => newcol
    matrix%row => newrow
    matrix%val => newval

  end subroutine grow_sparse_matrix

  subroutine del_sparse_matrix(matrix)
    ! delete sparse matrix
    implicit none
    type(sparse_matrix_type) :: matrix ! matrix

    if (associated(matrix%col)) then
       deallocate(matrix%col)
       deallocate(matrix%row)
       deallocate(matrix%val)
    end if

  end subroutine del_sparse_matrix

  subroutine print_sparse(matrix, unit)
    ! print sparse matrix
    implicit none
    type(sparse_matrix_type) :: matrix ! matrix
    integer, intent(in) :: unit        ! unit to be printed to

    integer i
    do i = 1, matrix%nonzeros
       write(unit,*) matrix%col(i), matrix%row(i), matrix%val(i)
    end do
  end subroutine print_sparse

  subroutine sparse_matrix_vec_prod(matrix, vec, res)
    ! sparse matrix vector product
    implicit none
    type(sparse_matrix_type) :: matrix                ! matrix
    real(kind=dp), intent(in), dimension(:) :: vec    ! input vector
    real(kind=dp), intent(out), dimension(:) :: res   ! result vector

    integer i

    res = 0.
    do i=1,matrix%nonzeros
       res(matrix%col(i)) = res(matrix%col(i)) + vec(matrix%row(i))*matrix%val(i)
    end do
  end subroutine sparse_matrix_vec_prod

  subroutine sparse_insert_val(matrix, i, j, val)
    ! insert value into sparse matrix.  This is safe to call even if val=0
    implicit none
    type(sparse_matrix_type) :: matrix ! matrix
    integer, intent(in) :: i,j         ! column and row
    real(kind=dp), intent(in) :: val   ! value
    if (val /= 0.d0 .and. i > 0 .and. j > 0 .and. i <= matrix%order .and. j <= matrix%order) then
        matrix%nonzeros =  matrix%nonzeros + 1
        matrix%row(matrix%nonzeros) = i
        matrix%col(matrix%nonzeros) = j
        matrix%val(matrix%nonzeros) = val

        if (matrix%nonzeros .eq. size(matrix%val)) then
            call grow_sparse_matrix(matrix)
        end if
    end if
  end subroutine sparse_insert_val

  subroutine sparse_clear(matrix)
    ! Clears the sparse matrix, without deallocating any of the
    ! previously used memory
    type(sparse_matrix_type) :: matrix
    
    matrix%nonzeros = 0
    !Clearing these shouldn't be strictly necessary, but SLAP barfs if we don't
    matrix%row = 0
    matrix%col = 0
    matrix%val = 0
  end subroutine

  function is_triad_format(matrix)
    type(sparse_matrix_type) :: matrix
    logical :: is_triad_format

    is_triad_format = .not. is_column_format(matrix) .and. .not.  is_row_format(matrix)
  end function

  function is_row_format(matrix)
    type(sparse_matrix_type) :: matrix
    logical :: is_row_format

    is_row_format = matrix%row(matrix%order + 1) == matrix%nonzeros + 1
  end function

  function is_column_format(matrix)
    type(sparse_matrix_type) :: matrix
    logical :: is_column_format

    is_column_format = matrix%col(matrix%order + 1) == matrix%nonzeros + 1
  end function

  subroutine to_column_format(matrix)
    type(sparse_matrix_type) :: matrix
     
    if(is_triad_format(matrix)) then
        call ds2y(matrix%order, matrix%nonzeros, matrix%row, matrix%col, matrix%val, 0)
    end if
  end subroutine

  subroutine sort_column_format(matrix)
    ! Takes a column format matrix and sorts the row indices within each column
    ! This is not strictly needed in some compressed-column matrices
    ! (e.g. those used in SLAP), but it *is* necessary in some other libraries
    ! (e.g. UMFPACK).  For this reason, it is not done automatically in
    ! to_column_format.
    implicit none
    type(sparse_matrix_type) :: matrix
    integer :: i

    do i=1,matrix%order !Loop through each column index
      call sort(matrix%val, matrix%row, matrix%col(i), matrix%col(i+1)-1)
    end do
  end subroutine

  subroutine sort_row_format(matrix)
    ! Takes a row format matrix and sorts the column indices within each row
    ! This is not strictly needed in some compressed-row matrices
    ! (e.g. those used in SLAP), but it *is* necessary in some other libraries
    ! (e.g. PARDISO).  
    implicit none
    type(sparse_matrix_type),intent(inout) :: matrix
    integer :: i

    do i=1,matrix%order !Loop through each column index
      call sort(matrix%val, matrix%col, matrix%row(i), matrix%row(i+1)-1)
    end do
  end subroutine


  subroutine sort(values, indices, startindex, endindex)
    implicit none
    real(dp),dimension(:),intent(inout) :: values
    integer,dimension(:),intent(inout) :: indices
    integer, intent(in) :: startindex
    integer, intent(in) :: endindex
    integer :: currentindex
    real(dp) :: currentvalue
    integer :: i,j
    
    !Insertion Sort 
    do i=startindex+1,endindex
        currentindex = indices(i)
        currentvalue = values(i)

        j = i-1
        do while (j >= startindex .and. indices(j) > currentindex)
            indices(j+1) = indices(j)
            values(j+1) = values(j)
            j = j - 1
        end do
        indices(j+1) = currentindex
        values(j+1) = currentvalue
    end do
  end subroutine

end module glimmer_sparse_type
