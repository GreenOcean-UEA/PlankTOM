MODULE trcini_planktom
   !!======================================================================
   !!                  ***  MODULE trcini_planktom  ***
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
   !!   'key_planktom'     :  use the PlankTOM ecosystem model
   !!   'key_trc_n2o'      :  calculates N2O fluxes
   !!   'key_trc_ch4'      :  calculates CH4 fluxes
   !!   'key_trc_piic'     :  additional tracer with pre-industrial DIC
   !!
   !!----------------------------------------------------------------------
   !!
   !!   Purpose            :  initialisation of PlankTOM biological and chemical variables
   !!
   !!   Method             :  1) set constants for carbonate chemistry as described in Broecker
   !!                            et al. (1982, Geosecs) and Edmond A. Gieskes (1970)
   !!
   !!                         2) initiate [CO3--] and ph-value by iteration (Newton-Raphson method
   !!                            for solving nonlinear simultaneous equations, see e.g.
   !!                            Scarborough, J. (1958))
   !!
   !!   References (bio.)  :  Degens, E.T, S. Kempe, and A. Spitzy (1984) Carbon Dioxide: A
   !!                         Biogeochemical Portrait. In: The Handbook of Environmental Chemistry,
   !!                         Volume 1/Part C, O. Hutzinger, Ed., Springer-Verlag, Berlin,
   !!                         Heidelberg, pp. 127-215.
   !!
   !!                         Dugdale. R.C. (1967) Nutrient Limitation in the Sea: Dynamics,
   !!                         Identification and Significance.
   !!                         Limnology and Oceanography, vol. 12, 685-695.
   !!
   !!                         Parsons, T.R., and M. Takahashi (1973)
   !!                         Biological Oceanographic Processes. Pergamon Press, 186 pp.
   !!
   !!                         Takahashi, T., W.S. Broecker, and S. Langer (1985)
   !!                         Redfield Ratio Based On Chemical Data From Isopycnal Surfaces.
   !!                         Journal of Geophysical Research, 90(C4), 6907-6924.
   !!
   !!   References (chem.) :  Berner, R. A. (1976) The Solubility of Calcite and Aragonite in Sea
   !!                         Water at Atmospheric Pressure and 34.5 o/oo Salinity. American Journal
   !!                         of Science, vol. 276, 713-730. (k'sp(aragonite)=1.45 k'sp(calcite))
   !!
   !!                         Broecker, W.S., D.W. Spencer, and H. Craig (1982) Geosecs Pacific
   !!                         Expedition. vol. 3.. Hydrographic Data 1973-1974, Superintendant of
   !!                         Documents, U.S. Government Printing Office, Washington, D.C., 137 pp..
   !!
   !!                         Culberson, C.H., and R.M. Pytkowicz (1968) Effect on Pressure on
   !!                         Carbonic Acid, Boric Acid and the ph in Sea Water. Limnology and
   !!                         Oceanography, vol. 13, 403-417.
   !!
   !!                         Dickson, A.G., and J.P. Riley (1979) The Estimation of Acid
   !!                         Dissociation Constants in Seawater. Media from Potentiometric
   !!                         Titrations With Strong Base. I. The Ionic Product of Water - KW.
   !!                         Marine Chemistry, vol. 7, 89-99.
   !!
   !!                         Edmond, J.M., and J.M.T.M. Gieskes (1970) On the Calculation of the
   !!                         Degree of Saturation of Sea Water With Respect to Calcium Carbonate
   !!                         Under in Situ Conditions. Geochim. et Cosmochim. Acta, 34, 1261-1291.
   !!
   !!                         Ingle, S.E. (1800) Solubility of Calcite in the Ocean.
   !!                         Marine Chemistry, vol. 3, 301-319.
   !!
   !!                         Ingle, S.E., C.H. Culberson, J.E. Hawley, and R.M. Pytkowicz (1973)
   !!                         The Solubility of Calcite in Seawater at Atmospheric Pressure and
   !!                         35 o/oo Salinity. Marine Chemistry, vol. 1, 295-307.
   !!
   !!                         Riley, J. P., and G. Skirrow, Eds. (1965) Chemical Oceanography.
   !!                         vol. 1, 712 pp., Academic Press, London A. New York.
   !!
   !!                         Scarborough, J. (1958) Numerical Mathematical Analysis.
   !!                         Oxford University Press, London, 4th Ed., 576 pp..
   !!
   !!                         Weiss, R. F. (1970) The Solubility of Nitrogen Oxygen and Argon in
   !!                         Water and Seawater. Deep-Sea Research, vol. 17, 721-735.
   !!
   !!                         Weiss, R. F. (1974) Carbon Dioxide in Water and Seawater: The
   !!                         Solubility of a Non Ideal Gas. Marine Chemistry, vol. 2, 203-215.
   !!
   !!                         Wooster, W.S., A.J. Lee, and G. Dietrich (1969) Redefinition Of
   !!                         Salinity. Z. Geophys., vol. 35, 611-613.
   !!
   !!----------------------------------------------------------------------
   !!   trc_ini_planktom   :  PlankTOM model namelist read
   !!----------------------------------------------------------------------
   IMPLICIT NONE

   PUBLIC trc_ini_planktom  !  called by trcini.F90 module

#if defined key_planktom

CONTAINS
   SUBROUTINE trc_ini_planktom( Kmm )
      !!---------------------------------------------------------------------
      !!                 ***  ROUTINE trc_ini_planktom  ***
      !!
      !! ** Purpose  :  initialisation of the PlankTOM biogeochemical model
      !!
      !!---------------------------------------------------------------------
      ! parameters and commons
      USE iom
      USE oce_trc          !  shared variables between ocean and passive tracers
      USE phycst
      USE sms_planktom     !  PlankTOM Source Minus Sink variables
      USE trcnam_planktom  !  PlankTOM namelist variables
      USE trc              !  passive tracers common variables
      USE trp_trc
      USE trcrst
      USE trcdta
      USE in_out_manager   !  I/O manager
      USE lib_mpp          !  distributed memory computing library

      IMPLICIT NONE

#     include "domzgr_substitute.h90"

      ! local variables
      INTEGER, INTENT(in)  ::  Kmm      ! time level indices

      INTEGER              ::  ierr, ik, ji, jj, jk, jl, jm, jn, mo, yearrc
      INTEGER              ::  numdust, numbath, numriv, numatm, numtemp, numsal
      INTEGER, PARAMETER   ::  jpmois = 12, jpan = 1

      REAL                 ::  denitide, expide, sumdepfe, sumdepsi
      REAL                 ::  sumdic, sumdoc, sumpoc, sumnit, sumpo4
      REAL                 ::  sumsil, sumfer, sumfes, sumani
      REAL                 ::  biowprf, totbio, ligz, maxlig
      REAL                 ::  dumco2, bot, h3o, dic, calk, ah2
      REAL                 ::  riverdic(jpi,jpj), riverdoc(jpi,jpj), riverpoc(jpi,jpj)
      REAL                 ::  rivernit(jpi,jpj), riverpo4(jpi,jpj), riversil(jpi,jpj)
      REAL                 ::  riverfer(jpi,jpj), atmosdin(jpi,jpj)
      REAL                 ::  cmask(jpi,jpj,jpk)

      CHARACTER(len = 20)  ::  cltra
!
      IF(lwp) WRITE(numout,*) 'trcini_planktom start'
      IF(lwp) WRITE(numout,*) '~~~~~~~~~~~~~~~~~~~~~'
      IF(lwp) CALL FLUSH(numout)
!!
!!---------------------------------------------------------------------
!! Allocate PlankTOM arrays
!!---------------------------------------------------------------------
!!
      ierr = sms_planktom_alloc()
!
      IF( lk_mpp    )  CALL mpp_sum( 'trcini_planktom', ierr )
      IF( ierr /= 0 )  CALL ctl_stop( 'STOP', 'planktom_alloc : unable to allocate PlankTOM arrays')
!!
!!---------------------------------------------------------------------
!! Read namelist variables for the PlankTOM ecosystem model
!!---------------------------------------------------------------------
!!
      CALL trc_nam_planktom
!!
!!---------------------------------------------------------------------
!! Initialisation
!!---------------------------------------------------------------------
!!
      IF(lwp) WRITE(numout,*)
      IF(lwp) WRITE(numout,*) 'initialisation'
      IF(lwp) WRITE(numout,*) '~~~~~~~~~~~~~~'
!
! initialisation of local variables
      ferat3 = 2.0e-6
      rfact  = rdt
      rfactr = 1./rfact
!
      IF(lwp) WRITE(numout,*) ' Tracer time step =', rfact, ' rdt =', rdt
      IF(lwp) WRITE(numout,*) ' ferat3           =', ferat3
!
      rjjss = rjjhh * rhhmm * rmmss     !  number of seconds in a day
      raajj = REAL(nyear_len(1), wp)    !  number of days    in a year
      raass = raajj * rjjss             !  number of seconds in a year
      rmoss = raass/12.                 !  number of seconds in a month
!
      IF(lwp) CALL FLUSH(numout)
!!
!!---------------------------------------------------------------------
!! Computation of the total atmopsheric supply of Si
!!---------------------------------------------------------------------
!!
!!   Iron and Si deposition at the surface
!!   - The dust variable is in kgdust/m2/s (from Jickells et al. 2005)
!!   - We use 0.035gFe/gdust, 0.308 gSi/gdust (or 8.8 gSi/gFe)
!!   - The solubility of Fe in dust is rn_fersol (usually 2%. set in namelist)
!!   - The solubility of Si in dust is 7.5%
!!
!!   for Mahowald at al. 2009
!!   - The dust variable is in ngFe(soluble)/m2/s
!!   - We use 8.8 gSi/gFe (0.308/0.035)
!!   - rn_fersol (set in the namelist) should be = 1 and is used as a scaling factor
!!   - The solubility of Si in dust is 7.5%, we use a mean solubility of Fe of 1.25% to scale the
!!     Si flux
!!   - Variables irondep and sidep are in mol/L/time_step fir Fe ad Si, respectively
!!   - The molecular weight of Fe and Si is 55.85 and 28.01, respectively
!!
!!---------------------------------------------------------------------
!!
      IF(lwp) WRITE(numout,*)
      IF(lwp) WRITE(numout,*) 'dust input'
      IF(lwp) WRITE(numout,*) '~~~~~~~~~~'
!
! initialise dust input from the atmosphere
      CALL iom_open('dust.orca.nc', numdust)
      DO mo = 1, jpmois
        CALL iom_get(numdust, jpdom_global, 'DEP', dustmo(:,:,mo), mo)
      END DO
      CALL iom_close(numdust)
      IF(lwp) CALL FLUSH(numout)
!
! iron and Si deposition at the surface
      DO jk = 1, jpk
        DO jj = 2, jpj-1
          DO ji = 2, jpi-1
            irondep(ji, jj, jk) = 0.
            sidep(ji, jj, jk)   = 0.
          END DO
        END DO
      END DO
!
      sumdepfe = 0.
      sumdepsi = 0.
      IF(lwp) CALL FLUSH(numout)
!
! use this if dustmo is dust depostion
!       DO mo = 1, 12
!         DO jj = 2, jpj-1
!           DO ji = 2, jpi-1
!             sumdepfe=sumdepfe+dustmo(ji,jj,mo)*0.035*rn_fersol/55.85*     &
!      &                           e1t(ji,jj)*e2t(ji,jj)*tmask(ji,jj,1)
!             sumdepsi=sumdepsi+dustmo(ji,jj,mo)*0.308*rn_silsol/28.01 *    &
!      &                           e1t(ji,jj)*e2t(ji,jj)*tmask(ji,jj,1)
!           END DO
!         END DO
!       END DO
!
! use this if dustmo is iron in dust deposition
      DO mo = 1, 12
        DO jk = 1, jpk-1
          DO jj = 2, jpj-1
            DO ji = 2, jpi-1
!              sumdepfe = sumdepfe+dustmo(ji,jj,mo)*rn_fersol/55.85         &
!      &         *(gdept_3d(ji,jj,jk)/gdept_3d(ji,jj,1))**(-0.858)*0.3314   &
!      &         *e1t(ji,jj)*e2t(ji,jj)*tmask(ji,jj,1)
!
              sumdepfe = sumdepfe+dustmo(ji,jj,mo)*rn_fersol/55.85         &
      &         *(gdept_1d(jk)/gdept_1d(1))**(-0.858)*0.3314               &
      &         *e1t(ji,jj)*e2t(ji,jj)*tmask(ji,jj,1)
            END DO
          END DO
        END DO
      END DO
      sumdepsi = sumdepfe*(0.308/0.035)*(rn_silsol/rn_fersol)*(55.85/28.01)
      IF(lwp) CALL FLUSH(numout)
!!
!!---------------------------------------------------------------------
!! Computation of the coastal mask
!!---------------------------------------------------------------------
!!
!!   Computation of an island mask to enhance costal supply of iron
!!
!!---------------------------------------------------------------------
!!
      IF(lwp) WRITE(numout,*)
      IF(lwp) WRITE(numout,*) 'compute coastal mask'
      IF(lwp) WRITE(numout,*) '~~~~~~~~~~~~~~~~~~~~'
!
      CALL iom_open('bathy.orca.nc', numbath)
      CALL iom_get(numbath, jpdom_global, 'bathy', cmask(:,:,:), jpan)
      CALL iom_close(numbath)
!
      DO jk = 1, jpk
        DO jj = 2, jpj-1
          DO ji = 2, jpi-1
!           expide   = min(8.,(gdept_3d(ji,jj,jk)/500.)**(-1.5))
            expide   = min(8.,(gdept_1d(jk)/500.)**(-1.5))
            denitide = -0.9543+0.7662*log(expide)-0.235*log(expide)**2
!
            cmask(ji,jj,jk)  = cmask(ji,jj,jk)*exp(denitide)/0.6858
            volumt(ji,jj,jk) = e1t(ji,jj) * e2t(ji,jj) * e3t_0(ji,jj,jk) * tmask(ji,jj,jk) * 1000.
          END DO
        END DO
      END DO
      IF(lwp) CALL FLUSH(numout)
!!
!!---------------------------------------------------------------------
!! Initialise the nutrient input by rivers
!!---------------------------------------------------------------------
!!
      IF(lwp) WRITE(numout,*)
      IF(lwp) WRITE(numout,*) 'river input'
      IF(lwp) WRITE(numout,*) '~~~~~~~~~~~'
!
      CALL iom_open('river.nc', numriv)
      CALL iom_get(numriv, jpdom_global, 'RIVERDIC',  riverdic(:,:), 1)
      CALL iom_get(numriv, jpdom_global, 'RIVERDOC',  riverdoc(:,:), 1)
      CALL iom_get(numriv, jpdom_global, 'RIVERPOC',  riverpoc(:,:), 1)
      CALL iom_get(numriv, jpdom_global, 'RIVERNIT',  rivernit(:,:), 1)
      CALL iom_get(numriv, jpdom_global, 'RIVERPHOS', riverpo4(:,:), 1)
      CALL iom_get(numriv, jpdom_global, 'RIVERSIL',  riversil(:,:), 1)
      CALL iom_get(numriv, jpdom_global, 'RIVERFe80', riverfer(:,:), 1)
      CALL iom_close(numriv)
!
      IF(lwp) WRITE(numout,*) ' rn_rivdic =', rn_rivdic, ' rfact =', rfact
      IF(lwp) WRITE(numout,*) ' jpi = ', jpi, ' jpj =', jpj
      IF(lwp) CALL FLUSH(numout)
!
! convert river file [Tg/gridcell/y] to [mol/L/timestep]
      DO jj = 2, jpj-1
        DO ji = 2, jpi-1
          depdic(ji,jj,1) = rn_rivdic*riverdic(ji,jj)*                                    &
      &      1E9*rfact*tmask(ji,jj,1)/(12.*raass*e1t(ji,jj)*e2t(ji,jj)*e3t_0(ji,jj,1))
          depdoc(ji,jj,1) = rn_rivdoc*riverdoc(ji,jj)*                                    &
      &      1E9*rfact*tmask(ji,jj,1)/(12.*raass*e1t(ji,jj)*e2t(ji,jj)*e3t_0(ji,jj,1))
          deppoc(ji,jj,1) = rn_rivpoc*riverpoc(ji,jj)*                                    &
      &      1E9*rfact*tmask(ji,jj,1)/(12.*raass*e1t(ji,jj)*e2t(ji,jj)*e3t_0(ji,jj,1))
          depnit(ji,jj,1) = rn_rivnit*rivernit(ji,jj)*                                    &
      &      1E9*rfact*tmask(ji,jj,1)/(14.*raass*e1t(ji,jj)*e2t(ji,jj)*e3t_0(ji,jj,1))
          deppo4(ji,jj,1) = rn_rivpo4*riverpo4(ji,jj)*                                    &
      &      122.*1E9*rfact*tmask(ji,jj,1)/(31.*raass*e1t(ji,jj)*e2t(ji,jj)*e3t_0(ji,jj,1))
          depsil(ji,jj,1) = rn_rivsil*riversil(ji,jj)*                                    &
      &      1E9*rfact*tmask(ji,jj,1)/(28.1*raass*e1t(ji,jj)*e2t(ji,jj)*e3t_0(ji,jj,1))
          depfer(ji,jj,1) = (rn_rivfer*riverfer(ji,jj)                                    &
      &      +rn_rivdoc*riverdoc(ji,jj)*ferat3)*                                          &
      &      1E9*rfact*tmask(ji,jj,1)/(55.8*raass*e1t(ji,jj)*e2t(ji,jj)*e3t_0(ji,jj,1))
        END DO
      END DO
!!
!!---------------------------------------------------------------------
!! Initialise NO3 deposition from the atmosphere
!!---------------------------------------------------------------------
!!
!!   From Duce et al. (2008); original data in mgN/mr/y
!!
!!---------------------------------------------------------------------
!!
      IF(lwp) WRITE(numout,*)
      IF(lwp) WRITE(numout,*) 'NO3 deposition'
      IF(lwp) WRITE(numout,*) '~~~~~~~~~~~~~~'
!
      CALL iom_open('ndeposition.nc', numatm)
      CALL iom_get(numatm, jpdom_global, 'ndep', atmosdin(:,:),1)
      CALL iom_close(numatm)
!
! atmospheric deposition in molN/L (/1000 mgN/g /1000 L/m3)
      DO jj = 2, jpj-1
        DO ji = 2, jpi-1
          DO jk = 1, jpk
            atmdin(ji,jj,jk) = 0.
          END DO
        END DO
      END DO
!
      sumdic = 0.
      sumdoc = 0.
      sumpoc = 0.
      sumnit = 0.
      sumpo4 = 0.
      sumsil = 0.
      sumfer = 0.
      sumani = 0.
!
      DO jj = 2, jpj-1
        DO ji = 2, jpi-1
          sumdic = sumdic+rn_rivdic*riverdic(ji,jj)*tmask(ji,jj,1)
          sumdoc = sumdoc+rn_rivdoc*riverdoc(ji,jj)*tmask(ji,jj,1)
          sumpoc = sumpoc+rn_rivpoc*riverpoc(ji,jj)*tmask(ji,jj,1)
          sumnit = sumnit+rn_rivnit*rivernit(ji,jj)*tmask(ji,jj,1)
          sumpo4 = sumpo4+rn_rivpo4*riverpo4(ji,jj)*tmask(ji,jj,1)
          sumsil = sumsil+rn_rivsil*riversil(ji,jj)*tmask(ji,jj,1)
          sumfer = sumfer+rn_rivfer*riverfer(ji,jj)*tmask(ji,jj,1)
          sumani = sumani+atmosdin(ji,jj)*tmask(ji,jj,1)
        END DO
      END DO
      sumfes = 0.
!
! rn_sedfer is in mol/m2/d
      DO jk = 1, jpk-1
        DO jj = 2, jpj-1
          DO ji = 2, jpi-1
          depfer(ji,jj,jk) = depfer(ji,jj,jk)+rn_sedfer*cmask(ji,jj,jk)         &
      &      /(e3t_0(ji,jj,jk)*rjjss)*rfact
          sumfes = sumfes+rn_sedfer*cmask(ji,jj,jk)*raajj*e1t(ji,jj)*e2t(ji,jj)
          END DO
        END DO
      END DO
!
      IF( lk_mpp ) THEN
        CALL mpp_sum( 'trcini_planktom', sumdic   )
        CALL mpp_sum( 'trcini_planktom', sumdoc   )
        CALL mpp_sum( 'trcini_planktom', sumpoc   )
        CALL mpp_sum( 'trcini_planktom', sumnit   )
        CALL mpp_sum( 'trcini_planktom', sumpo4   )
        CALL mpp_sum( 'trcini_planktom', sumsil   )
        CALL mpp_sum( 'trcini_planktom', sumdepsi )
        CALL mpp_sum( 'trcini_planktom', sumdepfe )
        CALL mpp_sum( 'trcini_planktom', sumfer   )
        CALL mpp_sum( 'trcini_planktom', sumfes   )
        CALL mpp_sum( 'trcini_planktom', sumani   )
      ENDIF
!
! convert from Tg/y to mol/timestep
      extinp(1) = (sumsil/28.1*1e12/raass+sumdepsi*1000.)*rfact
      extinp(2) = (sumpoc/12.+sumpo4/31.*122.)*1e12/raass*rfact
      extinp(3) = (((sumfer/55.8+(sumpoc+sumdoc)/12.*ferat3)*1e12+sumfes) &
      &         /raass+sumdepfe*1000.)*rfact
      extinp(4) = sumdoc*1e12/12./raass*rfact
      extinp(5) = sumdic/12.*1e12/raass*rfact/2.
      extinp(6) = sumnit/14.*1e12/raass*rfact
      extinp(7) = (sumdic/12.-sumpo4/31.*122.)*1e12/raass*rfact
!
      IF (lwp) THEN
        WRITE(numout,*)  ''
        WRITE(numout,*)  'inputs and corrections'
        WRITE(numout,*)  '~~~~~~~~~~~~~~~~~~~~~~'
        WRITE(numout,31) ' river inputs        [Tg/y]   ', 'DIC', 'DOC', 'POC', 'NO3', 'PO4', ' Si', ' Fe'
        WRITE(numout,32) '                              ', sumdic, sumdoc, sumpoc, sumnit, sumpo4, sumsil, sumfer
        WRITE(numout,*)  ''
        WRITE(numout,33) ' dust inputs Si, Fe  [kmol/s] ', sumdepsi, sumdepfe
        WRITE(numout,34) ' sediment input Fe   [mol/y]  ', sumfes
        WRITE(numout,34) ' atmospheric input N [mol N/y]', sumani
        31 FORMAT(a31, 7a20)
        32 FORMAT(a31, 7f20.5)
        33 FORMAT(a31, 2f20.5)
        34 FORMAT(a31, 1f20.5)
        CALL FLUSH(numout)
      ENDIF
!
      IF (lwp) THEN
        WRITE(numout,*)  ''
        WRITE(numout,35) ' corrections                  ', ' Si', 'POC', ' Fe', 'DOC', 'CO3', 'PON', 'DIC'
        WRITE(numout,36) '            [in mol/timestep] ', extinp(1:7)
        WRITE(numout,36) '            [in Gmol/timestep]', extinp(1:7)*1.e-9
        35 FORMAT(a31, 7a20)
        36 FORMAT(a31, 7f20.5)
        CALL FLUSH(numout)
      ENDIF
      sedcor = 0.
!
! parameters for ballasting of sinking material
! ---------------------------------------------------------------------
!
!    24, 240, 100, 60.1 are the molar weights of dry organic material, wet organic material, CaCO3,
!    and SiO2
!
!    1.08, 1.335, 1.2 are the densities or organic material, CaCO3, and SiO2
!
!    rn_siegoc and rn_sisgoc are derived by fitting sinking speeds calculcated with the
!    sedimentation function of Buitenhuis et al. 2001 to an exponential function
!
! ---------------------------------------------------------------------
!
      moworg  = 240.
      mowco3  = 100.
      mwsio2  = 60.1
      rhoorg  = 1.08
      rhoco3  = 1.335
      rhsio2  = 1.2
!
      DO jk = 1, jpk
        snkmax(jk) = min(0.9*e3t_1d(jk)*rday/rfact,rn_snkmax)
      END DO
!!
!!---------------------------------------------------------------------
!! Read in 4D observed temperature and salinity files
!!---------------------------------------------------------------------
!!
      IF(lwp) THEN
        WRITE(numout,*)
        WRITE(numout,*) 'biodts : temperature diagnostic for ecosystem and chemical processes'
        WRITE(numout,*) '~~~~~~~~~~~~~'

        SELECT CASE ( nn_biodts )  !  this value is specified in namelist.trc.sms
          CASE ( 0 ) ; WRITE(numout,*) ' nn_biodts = 0 : using default modelled T and S'
          CASE ( 1 ) ; WRITE(numout,*) ' nn_biodts = 1 : biological subroutines use obs T and S'
          CASE ( 2 ) ; WRITE(numout,*) ' nn_biodts = 2 : chemical subroutines use obs T and S'
          CASE ( 3 ) ; WRITE(numout,*) ' nn_biodts = 3 : bio. and chem. subroutines use obs T and S'
        END SELECT

        WRITE(numout,*)
        CALL FLUSH(numout)
      ENDIF
!
      CALL iom_open ( 'data_1m_potential_temperature_nomask.nc', numtemp )
      DO mo = 1, jpmois
        CALL iom_get  ( numtemp, jpdom_global, 'votemper', obstempmo(:,:,:,mo), mo )
      END DO
      CALL iom_close( numtemp )
!
      CALL iom_open ( 'data_1m_salinity_nomask.nc', numsal )
      DO mo = 1, jpmois
        CALL iom_get  ( numsal, jpdom_global, 'vosaline', obssalmo(:,:,:,mo), mo )
      END DO
      CALL iom_close( numsal )
!
      IF(lwp) CALL FLUSH(numout)
!!
!!---------------------------------------------------------------------
!! Initialize biological variables
!!---------------------------------------------------------------------
!!
      IF(lwp) WRITE(numout,*)
      IF(lwp) WRITE(numout,*) 'initialise biological variables'
      IF(lwp) WRITE(numout,*) '~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~'
!
! Set biological ratios
! ---------------------
!
      alknut = (16.+6.+1.)/122. ! N+S+P Wolf-Gladrow et al. 2007
      minfer = 1e-15
      ratn2c = 16./122.
      ratc2n = 122./16.
      rato2c = 172./122.
!
      IF(lwp) WRITE(numout,*) ' minfer =',minfer
!
! Set fractionation factors of 13C, 14C
! -------------------------------------
!
      pdb     = 0.011112
      plafr13 = 0.980
!
! Assign additional variables based on namelist options
! -------------------------------------------------------------
!
      dnsmin = (rn_snkpoc/rn_sisgoc)**(1/rn_siegoc)
      IF(lwp) WRITE(numout,*) ' dnsmin =', dnsmin
      IF(lwp) CALL FLUSH(numout)
!
! Assign grazing preferences (prfzoo) based on namelist options
! -------------------------------------------------------------
!
! totbio   :  sum of biomasses rn_bmspft(:) where rn_rpfzoo(:,:) =/= 0
! biowprf  :  sum of ( rn_bmspft(:) * rn_rpfzoo(:,:) ) for each PFT
!
      jpfoo = 0
!
      DO jm = 1, jpzft
!
! initialise variables
        totbio  = 0.
        biowprf = 0.
!
! calculate total biomass and total available biomass for each PFT
        DO jl = jppoc,jpdia+jppft-1
          IF (rn_prfzoo(jm,jl) > rtrn) THEN
            totbio  = totbio+rn_bmspft(jl)
            biowprf = biowprf+rn_bmspft(jl)*rn_prfzoo(jm,jl)

            jpfoo = jpfoo+1
            IF (jpfoo > jpfmx) STOP 'increase jpfmx'
            grizoo(1,jpfoo) = jm
            grizoo(2,jpfoo) = jl
          ENDIF
        END DO
!
! calculate preference of each zPFT for each food source
        DO jl = jppoc,jpdia+jppft-1
          prfzoo(jm,jl) = totbio/biowprf*rn_prfzoo(jm,jl)
        END DO
      END DO
      IF(lwp) CALL FLUSH(numout)
!
! Assign the preferences of bacteria remineralisation (gbaXXX) for each detrital pool
! -----------------------------------------------------------------------------------
!
! calculate total biomass and total available biomass for bacteria
      totbio  = rn_bmsdet(1)+rn_bmsdet(2)+rn_bmsdet(3)+rn_bmsdet(4)
      biowprf = rn_bmsdet(1)*rn_gbadoc+rn_bmsdet(2)*rn_gbapoc+rn_bmsdet(3)*rn_gbagoc &
      &         +rn_bmsdet(4)*rn_gbahoc
!
! calculate preference of bacteria for each organic matter source
      gbadoc = totbio/biowprf*rn_gbadoc
      gbapoc = totbio/biowprf*rn_gbapoc
      gbagoc = totbio/biowprf*rn_gbagoc
      gbahoc = totbio/biowprf*rn_gbahoc
      gbagon = totbio/biowprf*rn_gbagon
!!
!!---------------------------------------------------------------------
!! Initialize chemical variables
!!---------------------------------------------------------------------
!!
      IF(lwp) WRITE(numout,*)
      IF(lwp) WRITE(numout,*) 'initialise chemical variables'
      IF(lwp) WRITE(numout,*) '~~~~~~~~~~~~~~~~~~~~~~~~~~~~~'
!
! Set pre-industrial o2/n2 ratio
! ------------------------------
!
      atcox = 0.20946
!
! Set half precision constants
! ----------------------------
!
      smicr  = 1.E-6
      thousi = 1./1000.
      perc   = 0.01
      third  = 1./3.
!
! Set lower/upper limits for temperature and salinity
! ---------------------------------------------------
!
      salchl = 1./1.80655
      temzer = 273.16
      calcon = 1.03E-2
!
! Set coefficients for apparent solubility equilibrium of calcite (Ingle, 1800, eq. 6)
! ------------------------------------------------------------------------------------
!
      akcc1 = -34.452
      akcc2 = -39.866
      akcc3 = 110.21
      akcc4 = -7.5752E-6
!
      arafra = 0.
      calfra = 1.-arafra
      aracal = arafra*1.45+calfra
!
! Set coefficients for seawater pressure correction
! -------------------------------------------------
!
      devk1  = 24.2
      devk2  = 16.4
      devkb  = 27.5
      devk1t = 0.085
      devk2t = 0.04
      devkbt = 0.095
!
      devkst = 0.23
      devks  = 32.8*arafra+35.4*calfra
!
! Set universal gas constants
! ---------------------------
!
      rgas = 83.143
      oxyco = 1./22.4144
!
! Set boron constants
! -------------------
!
      bor1 = 0.00023
      bor2 = 1./10.82
!
! Set volumetric solubility constants for co2 in ml/l (Weiss, 1974)
! -----------------------------------------------------------------
!
      c00 = -58.0931
      c01 = 90.5069
      c02 = 22.2940
      c03 = 0.027766
      c04 = -0.025888
      c05 = 0.0050578
!
! Set coeff. for 1. dissoc. of carbonic acid (Edmond and Gieskes, 1970)
! ---------------------------------------------------------------------
!
      c10 = -2307.1266
      c11 = 2.83655
      c12 = -1.5529413
      c13 = -4.0484
      c14 = -0.20760841
      c15 = 0.08468345
      c16 = -0.00654208
      c17 = -0.001005
!
! Set coeff. for 2. dissoc. of carbonic acid (Edmond and Gieskes, 1970)
! ---------------------------------------------------------------------
!
      c20 = -3351.6106
      c21 = -9.226508
      c22 = -0.2005743
      c23 = -23.9722
      c24 = -0.106901773
      c25 = 0.1130822
      c26 = -0.00846934
      c27 = -0.001005
!
! Set coeff. for 1. dissoc. of boric acid (Edmond and Gieskes, 1970)
! ------------------------------------------------------------------
!
      cb0  = -8966.90
      cb1  = -2890.53
      cb2  = -77.942
      cb3  = 1.728
      cb4  = -0.0996
      cb5  = 148.0248
      cb6  = 137.1942
      cb7  = 1.62142
      cb8  = -24.4344
      cb9  = -25.085
      cb10 = -0.2474
      cb11 = 0.053105
!
! Set coeff. for dissoc. of water (Dickson and Riley, 1979, eq. 7, coefficient cw2 corrected from
! 0.9415 to 0.09415 after pers. commun. to B. Bacastow, 1988)
! -----------------------------------------------------------------------------------------------
!
      cw0 = -13847.26
      cw1 = 148.9652
      cw2 = -23.6521
      cw3 = 118.67
      cw4 = -5.977
      cw5 = 1.0495
      cw6 = -0.01615
!
! Set volumetric solubility constants for o2 in ml/l (Weiss, 1970)
! ----------------------------------------------------------------
!
      ox0 = -58.3877
      ox1 = 85.8079
      ox2 = 23.8439
      ox3 = -0.034892
      ox4 = 0.015568
      ox5 = -0.0019387
!
      IF(lwp) CALL FLUSH(numout)
!
! Calculate chemical tracers
! --------------------------
!
      CALL bgcche
      IF(lwp) CALL FLUSH(numout)
!
! Read atmospheric trace gas concentrations
! -----------------------------------------
!
      nutatm = 73
      IF (lwp) WRITE (numout,*) ' Reading real atmospheric CO2 option '
      OPEN(nutatm, FILE='atmco2.dat')
!
      DO ji = 1, nmaxrec
# if defined key_trc_ch4
!
! read atmospheric CH4 concentration
        read(nutatm, *,END=152) yrco2(ji),sipco2(ji),sipn2o(ji),sipch4(ji)
# else
#   if defined key_trc_n2o
!
! read atmospheric N2O concentration
        read(nutatm, *,END=152) yrco2(ji),sipco2(ji),sipn2o(ji)
#   else
        read(nutatm, *,END=152) yrco2(ji),sipco2(ji)
#   endif
# endif
      END DO
!
! read atmospheric CFC concentration
152   nutatm = 1173
      IF(lwp) CALL FLUSH(numout)
# if defined key_trc_cfc11
      IF (lwp) WRITE (numout,*) ' Reading atmospheric CFC '
      OPEN(nutatm, FILE='atmco2cfc.dat')
      DO ji = 1, 336
        read(nutatm, *) yrcfc(ji),dumco2,sipcfc(ji,1,:),sipcfc(ji,2,:),sipcfc(ji,3,:)
      END DO
      yearrc = ndastp/10000-int(yrcfc(1))+1
      IF(lwp) WRITE(numout,*) ' atm CFC11',ndastp,yrcfc(yearrc),sipcfc(yearrc,1,:)
      IF(lwp) CALL FLUSH(numout)
# endif
!
! Interpolate atmospheric CO2 concentrations
! ------------------------------------------
!
      CALL bgcatm
      IF(lwp) CALL FLUSH(numout)
!
! Calculate the temperature-dependence of PFT growth rates
! --------------------------------------------------------
!
      DO jl = jpdia, jpdia+jppft-1
        pcmax(jl) = rn_mumpft(jl)*(1.+rn_resphy(jl))/rjjss
      END DO
!
! Fix the sub-surface iron ligand concentration
! ---------------------------------------------
!
      IF (lwp) WRITE (numout,*) ' Fixing sub-surface iron ligand concentration '
!
      DO jj = 2, jpj-1
!
! between rn_liglat-10 degrees South and rn_liglat degrees South, the subsurface ligand
! concentration changes from rn_ligfrn to rn_ligfrs
        maxlig = rn_ligfrs+min(max(gphit(2,jj)+rn_liglat,0.),10.)/10.*(rn_ligfrn-rn_ligfrs)
!
! ligz increases from rn_ligdpn (depth in the north) to rn_ligdps (depth in the south)
        ligz  = rn_ligdpn+min(max(-gphit(2,jj)-rn_liglat,0.),10.)/10.*(rn_ligdps-rn_ligdpn)
!
        DO jk = 1, jpk
!
! ligand concentration (ligfer) is set to 0 at depths shallower than ligz, and to its
! (latitude-dependent) maximum below 2*ligz
          ligfer(jj,jk) = max(min(gdept_1d(jk)-ligz,ligz),0.)/ligz*maxlig
        END DO
      END DO
      IF(lwp) CALL FLUSH(numout)
!
! Initialise the fraction of phyto growth that is supported by NH4 to 1
! ---------------------------------------------------------------------
!
      DO jl = jpdia, jpdia+jppft-1
        DO jk = 1, jpk
          DO jj = 1, jpj
            DO ji = 1, jpi
              dinpft(ji,jj,jk,jl) = tmask(ji,jj,jk)
            END DO
          END DO
        END DO
      END DO
      IF(lwp) CALL FLUSH(numout)
!
! Identify the bottom depth
! -------------------------
!
      DO jj = 1, jpj
        DO ji = 1, jpi
          ik = mbkt(ji,jj)
!         IF( ik > 0 ) mdept(ji,jj) = gdept_3d(ji,jj,ik)
          IF( ik > 0 ) mdept(ji,jj) = gdept_1d(ik)
        END DO
      END DO
      IF(lwp) CALL FLUSH(numout)
!
! Assign the initial values for the carbonate variables
! -----------------------------------------------------
!
      hi = 1e-8
# if defined key_trc_piic
      pihi = 1e-8
# endif
      DO jk = 1,jpkm1
         DO jj = 1,jpj
            DO ji = 1,jpi
              DO jl = 1, 10
                bot  = borat(ji,jj,jk)
                h3o  = amax1(hi(ji,jj,jk),1.E-10)
                dic  = tr(ji,jj,jk,jpdic,Kmm)
                calk = tr(ji,jj,jk,jptal,Kmm) -                                     &
     &                 (akw3(ji,jj,jk)/h3o-h3o+bot/(1.+h3o/akb3(ji,jj,jk)))
                ah2  = sqrt((dic-calk)**2+4.*(calk*ak23(ji,jj,jk)/ak13(ji,jj,jk))   &
     &                *(2*dic-calk))
                hi(ji,jj,jk)=0.5*ak13(ji,jj,jk)/calk*((dic-calk)+ah2)
# if defined key_trc_piic
                h3o  = amax1(pihi(ji,jj,jk),1.E-10)
                dic  = tr(ji,jj,jk,jppiic,Kmm)
                calk = tr(ji,jj,jk,jptal,Kmm)- &
     &                 (akw3(ji,jj,jk)/h3o-h3o+bot/(1.+h3o/akb3(ji,jj,jk)))
                ah2  = sqrt((dic-calk)**2+4.*(calk*ak23(ji,jj,jk)/ak13(ji,jj,jk)) &
     &                *(2*dic-calk))
                pihi(ji,jj,jk) = 0.5*ak13(ji,jj,jk)/calk*((dic-calk)+ah2)
# endif
              END DO
            END DO
         END DO
      END DO
      IF(lwp) CALL FLUSH(numout)
!
! Initialise further ecosystem and output variables
! -------------------------------------------------
!
      denitr = 0.
      out2d  = 0.
      out3d  = 0.
      xvsink = 0.
!
! Don't calculate grazing terms if prfzoo==0.
      grazoo = 0.
      delo2  = 0.
!
! Set sinking into surface layer to 0.
      snkara  = 0.
      snkbfe  = 0.
      snkcal  = 0.
      snkdsi  = 0.
      snkgoc  = 0.
      snkgon  = 0.
      snkhoc  = 0.
      snkpoc  = 0.
      snksfe  = 0.
      snkufe  = 0.
      ngochoc = maxval(nn_sizzoo)
      remsed  = 0.
      stofoo(:,:,:,:,1) = 1.      !  C:C ratio
      stofoo(:,:,:,:,2) = ferat3  !  Fe:C ratio of tracers that don't have explicit Fe
!
# if defined key_trc_ch4
      proch1 = 0.
      proch2 = 0.
      proch3 = 0.
      proch4 = 0.
      proch5 = 0.
# endif
      ncf_fill = -1e35
      IF(lwp) WRITE(numout,*)
      IF(lwp) WRITE(numout,*) 'Initialisation of PlankTOM done'
      IF(lwp) WRITE(numout,*) '~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~'
      IF(lwp) WRITE(numout,*) ' jpi = ', jpi, ' jpj =', jpj, ' jpk =', jpk, ' numatm =', numatm
      IF(lwp) CALL FLUSH(numout)
!
      RETURN
   END SUBROUTINE trc_ini_planktom
#endif
   !!======================================================================
END MODULE trcini_planktom
