!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!                                                             
!   cism_parallel.F90 - part of the Community Ice Sheet Model (CISM)  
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

module cism_parallel

  ! Parallel communication (MPI) for CISM.
  ! The code is in the modules below, grouped by theme. Other modules use these names
  !  through cism_parallel (all names in these modules are public):
  !   cism_parallel_core            parallel_type, shared variables (communicator, ranks, halo widths),
  !                                 MPI setup and shutdown, global and local index utilities
  !   cism_parallel_broadcast       broadcasts from the main task
  !   cism_parallel_reduce          global sums and reductions
  !   cism_parallel_halo            halo updates
  !   cism_parallel_gather_scatter  gathers, scatters, distributed reads and writes, printing
  !   cism_parallel_netcdf          netCDF wrappers (I/O on the main task)
  !   cism_parallel_decomp          domain decomposition, row and column communicators

  use cism_parallel_core
  use cism_parallel_broadcast
  use cism_parallel_reduce
  use cism_parallel_halo
  use cism_parallel_gather_scatter
  use cism_parallel_netcdf
  use cism_parallel_decomp

  implicit none

end module cism_parallel

!=======================================================================
