
!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!                                                             
!   glimmer_physcon.F90 - part of the Community Ice Sheet Model (CISM)  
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

!> Contains physical constants required by the ice model.
module glimmer_physcon

  use glimmer_global, only : dp

#ifdef CCSMCOUPLED 

  !Note: These CESM values are current as of September 2015.
  use shr_const_mod, only: pi=>     SHR_CONST_PI,&       ! 3.14159265358979323846
                           rhoi=>   SHR_CONST_RHOICE,&   ! 0.917e3
                           rhoo=>   SHR_CONST_RHOSW,&    ! 1.026e3
                           rhow=>   SHR_CONST_RHOFW,&    ! 1.000e3
                           rearth=> SHR_CONST_REARTH,&   ! 6.37122e6
                           grav=>   SHR_CONST_G,&        ! 9.80616
                           shci=>   SHR_CONST_CPICE,&    ! 2.11727e3
                           lhci=>   SHR_CONST_LATICE,&   ! 3.337e5
                           trpt=>   SHR_CONST_TKTRIP     ! 273.16
  implicit none  
  save
 
#else   

  implicit none  
  save
                                         
  real(dp),parameter :: pi = 3.14159265358979d0  !< Value of \f$\pi\f$.
  real(dp),parameter :: rhow = 1000.0d0          !< The density of fresh water (kg m<SUP>-3</SUP>)  
  real(dp),parameter :: rearth  = 6.37122d6      !< radius of earth (m)

  !Note: The following are not declared as parameters, because the default values can be overridden in the config file.
  !      This may be desirable for test problems such as MISMIP that specify values different from CISM's default values. 
  !      Also, it can be convenient to use the CESM values, for comparing CESM-coupled to standalone runs.
  !      If running multiple instances, be careful when setting constants in the config file,
  !       because each instance will override the values specified for the previous instance.

  real(dp) :: rhoi = 910.d0                      !< The density of ice (kg m<SUP>-3</SUP>)
  real(dp) :: rhoo = 1028.0d0                    !< The density of the ocean (kg m<SUP>-3</SUP>)
  real(dp) :: grav = 9.81d0                      !< The acceleration due to gravity (m s<SUP>-2</SUP>)
  real(dp) :: shci = 2009.0d0                    !< Specific heat capacity of ice (J kg<SUP>-1</SUP> K<SUP>-1</SUP>)
  real(dp) :: lhci = 335.0d3                     !< Latent heat of melting of ice (J kg<SUP>-1</SUP>)
  real(dp) :: trpt = 273.16d0                    !< Triple point of water (K)
!  TODO: Make the defaults equal to the CESM values.  This will change answers.
!  real(dp) :: rhoi = 917.d0                       !< The density of ice (kg m<SUP>-3</SUP>)
!  real(dp) :: rhoo = 1026.0d0                     !< The density of the ocean (kg m<SUP>-3</SUP>)
!  real(dp) :: grav = 9.80616d0                    !< The acceleration due to gravity (m s<SUP>-2</SUP>)
!  real(dp) :: shci = 2.11727d3                    !< Specific heat capacity of ice (J kg<SUP>-1</SUP> K<SUP>-1</SUP>)
!  real(dp) :: lhci = 3.337d5                      !< Latent heat of melting of ice (J kg<SUP>-1</SUP>)
!  real(dp) :: trpt = 273.16d0                     !< Triple point of water (K)
#endif

  ! The Glen flow-law exponent, n_glen, is used in Glide and Glissade.
  ! It is not a parameter, because the default can be overridden in the config file.
  ! TODO: Allow setting n_glen independently for each ice sheet instance?
  real(dp) :: n_glen = 3.0d0                     !< Exponent in Glen's flow law; user-configurable
  real(dp),parameter :: celsius_to_kelvin = 273.15d0  !< Note: Not quite equal to trpt
  real(dp),parameter :: rhom = 3300.0d0          !< The density of magma(?) (kg m<SUP>-3</SUP>) 
  real(dp),parameter :: rhos = 2600.0d0          !< The density of solid till (kg m$^{-3}$) 
  real(dp),parameter :: actenh = 139.0d3         !< Activation energy in Glen's flow law for \f$T^{*}\geq263\f$K.
                                                 ! (J mol<SUP>-1</SUP>)
  real(dp),parameter :: actenl = 60.0d3          !< Activation energy in Glen's flow law for \f$T^{*}<263\f$K. (J mol<SUP>-1</SUP>)
  real(dp),parameter :: arrmlh = 1.733d3         !< Constant of proportionality in Arrhenius relation
                                                 !< in \texttt{patebudd}, for \f$T^{*}\geq263\f$K.
                                                 !< (Pa<SUP>-3</SUP> s<SUP>-1</SUP>) 
  real(dp),parameter :: arrmll = 3.613d-13       !< Constant of proportionality in Arrhenius relation
                                                 !< in \texttt{patebudd}, for \f$T^{*}<263\f$K.
                                                 !< (Pa<SUP>-3</SUP> s<SUP>-1</SUP>) 
  real(dp),parameter :: gascon = 8.314d0         !< The gas ideal constant \f$R\f$ (J mol<SUP>-1</SUP> K<SUP>-1</SUP>)
  real(dp),parameter :: coni = 2.1d0             !< Thermal conductivity of ice (W m<SUP>-1</SUP> K<SUP>-1</SUP>)
  real(dp),parameter :: pmlt = 9.7456d-8         !< Factor for dependence of melting point on pressure (K Pa<SUP>-1</SUP>)
  real(dp),parameter :: cpw = 3974.d0            !< Specific heat of seawater (J/kg/deg);
                                                 ! value from Table 4 of Asay-Davis et al. (2016)

  !< Next two values are from the Ocean Water Freezing Point Calculator,
  !< http://www.csgnetwork.com/h2ofreezecalc.html (25 Nov. 2014)
  real(dp),parameter :: tocnfrz_sfc = -1.92d0    !< Freezing temperature Tf of seawater (deg C) at surface pressure, S = 35 PSU
  real(dp),parameter :: dtocnfrz_dh = -7.53d-4   !< Rate of change of Tf with depth (deg/m), given S = 35 PSU

  ! Next three values are from Beckmann & Goosse (2003) linearization of ocean freezing temperature, Eq. 2
  real(dp),parameter :: tocnfrz_const = 0.0939d0 !< ocean Tf at surface pressure with S = 0
  real(dp),parameter :: dtocnfrz_dsal = -0.057d0 !< rate of change of Tf with salinity (deg/psu)
  real(dp),parameter :: dtocnfrz_dz = 7.64d-4    !< rate of change of Tf with z (deg/m)

  ! Time conversions
  ! Note: days_in_year, years2hours and hours2years are used by the GCM coupling layers
  !       (Glad and Glint), which reset them at runtime by calling set_year_length.
  real(dp),parameter :: scyr = 31536000.d0       !< Number of seconds in a year of exactly 365 days
  real(dp),parameter :: scday = 86400.d0         !< Number of seconds in a day
  real(dp),parameter :: days2hours = 24.d0       !< Days to hours conversion factor
  real(dp),parameter :: hours2seconds = 3600.d0  !< Hours to seconds conversion factor
  integer  :: days_in_year = 360                 !< The number of days in a year
  real(dp) :: years2hours = 24.d0*360.d0         !< Years to hours conversion factor
  real(dp) :: hours2years = 1.d0/(24.d0*360.d0)  !< Hours to years conversion factor

contains

  subroutine set_year_length(daysinyear)

    ! Set the number of days in a year, and the year/hour conversion factors

    integer, intent(in) :: daysinyear

    days_in_year = daysinyear
    years2hours = days2hours*days_in_year
    hours2years = 1.d0/years2hours

  end subroutine set_year_length

end module glimmer_physcon
