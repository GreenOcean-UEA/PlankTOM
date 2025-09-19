SUBROUTINE bgcbio( kt, Kbb, Kmm, Krhs )
   !!======================================================================
   !!                       ***  ROUTINE bgcbio  ***
   !!
   !! TOP : PlankTOM ecosystem model
   !!
   !!======================================================================
   !!
   !! NEMO/TOP 5.0, NEMO Consortium (2024)
   !! Software governed by the CeCILL license (see ./LICENSE)
   !!
   !!----------------------------------------------------------------------
   !!
   !!   'key_planktom'   :  use the PlankTOM ecosystem model
   !!   'key_c14b'       :  calculate 14C fluxes and concentration
   !!   'key_trc_n2o'    :  calculates N2O fluxes
   !!   'key_trc_dms'    :  includes the DMS cycles and fluxes
   !!   'key_trc_foram'  :  includes zooplankton calcifiers (foram)
   !!   'key_trc_piic'   :  addtional tracer with pre-industrical DIC
   !!   'key_trc_ch4'    :  calculates CH4 fluxes
   !!
   !!----------------------------------------------------------------------
   !!
   !!   Purpose     :  computes all ecosystem sources and sinks
   !!
   !!   Action      :  1) calls subroutines
   !!                     bgcpro  :  compute the phytoplankton production
   !!                     bgclos  :  calculate loss terms
   !!                     bgcsnk  :  compute vertical flux (sink) of particular matter
   !!                     bgcnul  :  set processes to zero to protect tracers going negative
   !!
   !!                  2) revises growth and loss variables after nul test
   !!
   !!                  3) adds ecosystem sources and sinks to tracers
   !!
   !!   References  :  PlankTOM12 manual, Buitenhuis et al. (2023)
   !!                  https://zenodo.org/records/8388158
   !!
   !!----------------------------------------------------------------------
#if defined key_planktom && key_top
!
! parameters and commons
   USE trc
   USE trp_trc
   USE sms_planktom    ! sms trends
   USE oce_trc         ! Ocean variables
   USE lbclnk
   USE lib_mpp
   USE iom
   USE traqsr
# if defined key_c14b
   USE trcsms_c14b, ONLY : rn_bfrd14
# endif
!
   IMPLICIT NONE
!
! local variables
   INTEGER  :: kt, Kbb, Kmm, Krhs
   INTEGER  :: ikt, ji, jj, jk, jl, jm, jn
   REAL     :: consum, consump, gongoc, dgongoc, mfecal, dumch4, temch4
   REAL     :: omeara, omecal, remara, remco3
   REAL     :: zgochoc(2), zgrdmp
!
# if defined key_trc_n2o
   REAL(wp) :: dumn2s, lo2n2s
# endif
!
# include "domzgr_substitute.h90"
!!
!!---------------------------------------------------------------------
!! Initialisation of variables
!!---------------------------------------------------------------------
!!
      grazing = 0.
      ppint   = 0.
      ppt     = 0.
      pptdoc  = 0.
      tchl    = 0.
      trophic = 0.
      out2d   = 0.
      out3d   = 0.
      zgochoc = 0.
!
      DO jk = 1, jpkm1
        DO jj = 2, jpj-1
          DO ji = 2, jpi-1
!
! Iron and Si deposition at the surface
! ---------------------------------------------------------------------
!
!    - The dust variable is in kgdust/m2/s (from Jickells et al. 2005)
!    - We use 0.035gFe/gdust, 0.308 gSi/gdust (or 8.8 gSi/gFe)
!    - The solubility of Fe in dust is rn_fersol (usually 2%. set in namelist)
!    - The solubility of Si in dust is 7.5%
!    - Variables irondep and sidep and in mol/L/time_step for Fe and Si, respectively
!    - kg/m3 = g/L
!    - The molecular weight of Fe and Si is 55.85 and 28.01, respectively
!    - 0.3314 is the correction so that the total iron added is the same as when iron was only added
!      at the surface (0.80037 kmol/s), and is approximately the integral of
!         (gdept_1d(jk)/gdept_1d(1))**(-0.858) over 30 layers
!
! ---------------------------------------------------------------------
!
            irondep(ji,jj,jk) = dust(ji,jj)*rn_fersol*rfact                &
!     &        *(gdept_3d(ji,jj,jk)/gdept_3d(ji,jj,1))**(-0.858)*0.3314
      &        *(gdept_1d(jk)/gdept_1d(1))**(-0.858)*0.3314/(e3t_0(ji,jj,jk)*55.85)
            sidep(ji,jj,jk) = irondep(ji,jj,jk)*(0.308/0.035)*(rn_silsol/rn_fersol)*(55.85/28.01)
          END DO
        END DO
      END DO
      IF (lwp) CALL FLUSH(numout)
!!
!! ---------------------------------------------------------------------
!! Call biological production and loss terms
!! ---------------------------------------------------------------------
!!
! Call optical/production routine to compute phytoplankton growth rate over the global ocean
! Growth rates for each element are computed (C, Si, Fe, Chl)
! ------------------------------------------------------------------------------------------
!
!     IF ( kt .EQ. nit000 ) CALL tra_qsr(kt, Kmm, ts, Krhs)
      IF (lwp) WRITE(numout,*) 'call bgcpro'
      CALL bgcpro(kt)
      IF (lwp) CALL FLUSH(numout)
!
! Calculate loss rates
! --------------------
!
!      IF (lwp) WRITE(numout,*) 'call bgclos'
!      CALL bgclos
      IF (lwp) CALL FLUSH(numout)
!
! Call subroutine for computation of the vertical flux of particulate organic matter
! ----------------------------------------------------------------------------------
!
!      IF (lwp) WRITE(numout,*) 'call bgcsnk'
!      CALL bgcsnk
      IF (lwp) CALL FLUSH(numout)
!
! Pre-compute concentration changes of the (rapidly varying) tracers to prevent them falling
! below 0
! ------------------------------------------------------------------------------------------
!
!      IF (lwp) WRITE(numout,*) 'call bgcnul'
!      CALL bgcnul
      IF (lwp) CALL FLUSH(numout)
!
#endif
!
   RETURN
   !!======================================================================
END SUBROUTINE bgcbio
