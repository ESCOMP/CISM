!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!                                                             
!   cism_driver.F90 - part of the Community Ice Sheet Model (CISM)  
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
program cism_driver

!  use glimmer_commandline
!  use glide
  use glimmer_paramets, only: iulog
  use gcm_cism_interface
  use cism_parallel, only: parallel_initialise, parallel_finalise

  integer :: which_gcm = GCM_GLINT_MODEL
  type(gcm_to_cism_type) :: g2c

  if (command_argument_count() == 0) then
     write(iulog,*) ""
     write(iulog,*) "Call cism_driver with either 1 or 2 arguments. Examples:"
     write(iulog,*) "cism_driver ice_sheet.config"
     write(iulog,*) "cism_driver ice_sheet.config climate.config"
     write(iulog,*) ""
     stop
  end if

  call parallel_initialise

  call gci_init_interface(which_gcm,g2c)
  call gci_run_model(g2c)
  call gci_finalize_interface(g2c)

  call parallel_finalise

end program cism_driver
