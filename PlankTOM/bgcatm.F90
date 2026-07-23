module bgcatm
  implicit none(type, external)

  public
  contains
    subroutine interpolate_atmospheric_data
   !!======================================================================
   !!                    ***  ROUTINE bgcatm  ***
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
   !!   Purpose     :  interpolate the atmospheric concentration in time
   !!
   !!   References  :  PlankTOM12 manual, Buitenhuis et al. (2025)
   !!                  https://zenodo.org/records/17909807
   !!
   !!----------------------------------------------------------------------
#if defined key_planktom
!
! parameters and commons
   USE trp_trc         !  passive tracers
   USE sms_planktom    !  sms trends
    use par_planktom
   USE oce_trc         !  ccean variables

   implicit none(type, external)
!
! local variables
   INTEGER :: iyy, is
   REAL    :: zyr, slope, inter
!
! Initialisation of variables
! ----------------------------
!
      iyy = ndastp/10000
      zyr = float(iyy) + (float(nday_year)-0.5)/365.
!
! verify validity of the period compared to the atmospheric CO2 data read
      IF (zyr < yrco2(1) .OR. zyr > yrco2(nmaxrec)) THEN
        WRITE(numout,*) ' Caution: The date is outside tabulated values.'
        WRITE(numout,*) ' zyr, zyr(min), zyr(max) = ', zyr, yrco2(1), yrco2(nmaxrec)
        WRITE(numout,*) ' approximate pCO2'
!
        pco2at = 278 + 0.00009 * max(zyr-1870.,0.)**2.847
# if defined key_trc_ch4
        CALL FLUSH(numout)
        STOP 'bgcatm pCH4'
# endif
      ENDIF
!
! interpolate the data in time
      DO is = 1, nmaxrec-1
        IF(zyr >= yrco2(is) .AND. zyr <= yrco2(is+1)) THEN
          slope  = (sipco2(is+1) - sipco2(is)) / (yrco2(is+1) - yrco2(is))
          inter  = sipco2(is) - slope*yrco2(is)
          pco2at = slope*zyr + inter
# if defined key_trc_n2o
          slope  = (sipn2o(is+1) - sipn2o(is)) / (yrco2(is+1) - yrco2(is))
          inter  = sipn2o(is) - slope*yrco2(is)
          pn2oat = slope*zyr + inter
# endif
# if defined key_trc_ch4
          slope  = (sipch4(is+1) - sipch4(is)) / (yrco2(is+1) - yrco2(is))
          inter  = sipch4(is) - slope*yrco2(is)
          pch4at = slope*zyr + inter
# endif
          EXIT
        ENDIF
      END DO
!
! write the output
      IF(lwp) WRITE(numout,*) ' Atmospheric xCO2 xN2O xCH4 concentration: ', &
        &  ndastp,zyr,pco2at,pn2oat,pch4at
#endif
!
   RETURN
   !!======================================================================
END SUBROUTINE interpolate_atmospheric_data
end module bgcatm
