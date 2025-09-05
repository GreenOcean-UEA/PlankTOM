MODULE trcnam_planktom
   !!======================================================================
   !!                  ***  MODULE trcnam_planktom.F90  ***
   !!
   !! TOP : read namelist variables for the PlankTOM ecosystem model
   !!
   !!======================================================================
   !!
   !! NEMO/TOP 5.0, NEMO Consortium (2024)
   !! Software governed by the CeCILL license (see ./LICENSE)
   !!
   !!----------------------------------------------------------------------
   !!
   !!   'key_planktom'     :     use the PlankTOM ecosystem model
   !!   'key_trc_n2o'      :     calculates N2O fluxes
   !!   'key_trc_ch4'      :     calculates CH4 fluxes
   !!   'key_trc_dms'      :     includes the DMS cycles and fluxes
   !!   'key_foram'        :     includes zooplankton calcifiers (foram)
   !!   'key_trc_diaadd'   :     save tracer diagnostic files 2D and 3D
   !!
   !!----------------------------------------------------------------------
   !!
   !!   Action : Read namelist input
   !!            &natdet   :     particulate aggregation parameters
   !!            &natriv   :     river elemental input parameters
   !!            &natfer   :     iron model parameters
   !!            &natpre   :     preference for food param. (including BAC)
   !!            &natzoo   :     biological param. related to heterotrophs
   !!            &natphy   :     biological param. related to phytoplankton
   !!            &natpft   :     biological param. related to all PFTs
   !!            &natquo   :     iron quota model parameters
   !!            &natlit   :     light-iron model parameters
   !!            &natzca   :     calcite and aragonite parameters
   !!            &natdms   :     DMS parametera
   !!            &natn2o   :     N2O parameters
   !!            &natch4   :     CH4 parameters
   !!            &natadd   :
   !!         &natbiodts   :     temperature diagnostic
   !!
   !!   References         :     PlankTOM12 manual, Buitenhuis et al. 2023
   !!                            https://zenodo.org/records/8388158
   !!
   !!----------------------------------------------------------------------
   !! trc_nam_planktom     :     PlankTOM model namelist read
   !!----------------------------------------------------------------------
   !USE oce_trc             !  Ocean variables
   !USE par_trc             !  TOP parameters
   !USE trc                 !  TOP variables
   !USE sms_planktom        !  sms trends
   !USE trdtrc_oce
   !USE iom                 !  I/O manager

   IMPLICIT NONE(EXTERNAL)
   PRIVATE

   PUBLIC trc_nam_planktom !  called by trcnam.F90 module

#if defined key_planktom
!
   !! * Substitutions
# include "read_nml_substitute.h90"

CONTAINS

   SUBROUTINE trc_nam_planktom
      !!----------------------------------------------------------------------
      !!                ***  ROUTINE trc_nam_planktom  ***
      !!
      !! ** Purpose  :  read PlankTOM namelist variables from namelist.trc.sms
      !!
      !!----------------------------------------------------------------------
      INTEGER            ::  jl, jm, jn, numnatpl
      CHARACTER(len=39)  ::  clname

      !!----------------------------------------------------------------------
      !! Initialisations
      !!----------------------------------------------------------------------

   END SUBROUTINE trc_nam_planktom
#endif
   !!======================================================================
END MODULE trcnam_planktom
