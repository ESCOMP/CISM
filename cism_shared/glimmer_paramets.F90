!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!                                                             
!   glimmer_paramets.F90 - part of the Community Ice Sheet Model (CISM)  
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

!> shared model parameters
module glimmer_paramets

  use glimmer_global, only : dp

  implicit none
  save

  !parameter for logging output; used to be called stdout but changed to iulog, following CTSM
  integer :: iulog = 6

  ! logical flag to turn on special DEBUG output (related to test points), false by default
  logical :: GLC_DEBUG = .false.

  ! unphysical value used for initializing certain variables (e.g., temperature) so we can tell
  !  later if they were read from an input file or otherwise computed correctly
  real(dp), parameter :: unphys_val = -99999.d0

  ! netCDF fill value
  real(dp), parameter :: netcdf_fill_value = 9.96921d+36

  ! Other numerical constants
  real(dp), parameter :: eps08 = 1.0d-08  ! small number, useful for some thresholds
  real(dp), parameter :: eps10 = 1.0d-10  ! another small number
  real(dp), parameter :: eps11 = 1.0d-11  ! another small number

  ! scaling parameters
  !WHL - Removed the old Glimmer scaling parameters, April 2025
  !      These included thk0, len0, vel0, tim0, acc0, vis0, tau0, and evs0.
  !      A few modules keep local parameters with the old values (e.g., thk_scale = 2000 m
  !      in glide_thck, velo_scale = 500 m/yr in glide_temp and glissade_velo_higher).

end module glimmer_paramets
