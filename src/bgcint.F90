module bgcint
  implicit none(type, external)
  private
  public :: interpolate_variables
  contains
  subroutine interpolate_variables(kt, Kbb)

   ! begin-doc
   !!======================================================================
   !!                       ***  ROUTINE bgcint  ***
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
   !!   Purpose     :  initialise common variables at the start of PlankTOM
   !!
   !!   Action      :  - interpolate monthly dust fields
   !!                  - calculate the temperature dependence of growth/grazing
   !!                  - assign susceptibility to advection for crustaceans (unused)
   !!
   !!   References  :  PlankTOM12 manual, Buitenhuis et al. (2025)
   !!                  https://zenodo.org/records/17909807
   !!
   !!                  Wiedenmann et al., Limnology and Oceanography (2009)
   !!
   !!----------------------------------------------------------------------
   ! end-doc

!
! parameters and commons
   !USE trc             !  TOP variables
   use par_planktom, only: jpcru, jpbac, jpdia, jppft
   ! passive tracers
   use trp_trc, only: rtrn
   ! sms trends
   USE sms_planktom, ONLY: nn_biodts, rn_icecru, xtvit, dust, dustmo, obstemp, &
                           obstempmo, obssal, obssalmo, tgfunc, rn_mudpft, &
                           rn_mutpft, mdept, tsnbio, tsnche
   !  ocean variables
   USE oce_trc, ONLY: jpkm1, ts, ntei, ntej, ntsi, ntsj, rDt, wp

   USE lib_mpp, ONLY : ctl_warn
!
   USE dom_oce, ONLY : gphit   =>  gphit   !  latitude of t-point (degrees)
   USE dom_oce, ONLY : nmonth  =>  nmonth  !  current month
   USE sbc_oce, ONLY : fr_i    =>  fr_i    !  ice fraction (betwene 0 and 1)
!
   USE pyfld, ONLY : send_something_to_python
! local variables
   INTEGER, intent(in) :: kt, Kbb
   INTEGER :: ji, jj, jk, jl
   INTEGER :: icvit, nvit1t, nvit2t
   REAL(wp)    :: zdemi, zpdtmo, zt
   REAL(wp)    :: zfactd, zfacti, zfactl, zice1, zice2, zmonth
!
!!
!! -----------------------------------------------------------------------------------------
!! Demonstration on how to send fields to Python (here for temperature and salinity)
!! -----------------------------------------------------------------------------------------
!!
      CALL send_something_to_python(kt, ts(:,:,:,1,Kbb), ts(:,:,:,1,Kbb))

!!
!! ---------------------------
!! Initialisation of variables
!! ---------------------------
!!
! assign number of readings (12 months in this case)
      icvit = 12
!
! assign month of year and its middle point for interpolating monthly data
      zpdtmo = float(12*730*60*60/12)/rDt
      zdemi  = zpdtmo / 2._wp
!
! determine the monthly fraction
      zt     = (float (kt) + zdemi) / zpdtmo
!!
!! -------------------------------
!! Interpolate monthly dust fields
!! -------------------------------
!!
! determine the relative weight of the two months
      xtvit = zt - int (zt)
!
! determine the index of the two months needed for interpolating field
      nvit1t = int ((float (kt) + zdemi) / zpdtmo)
      nvit2t = nvit1t+1
      nvit1t = MOD (nvit1t-1, icvit)+1
      nvit2t = MOD (nvit2t-1, icvit)+1
!
      IF (nvit1t == 0) nvit1t = 12  ! adjustment for lower month
!
! interpolate dust at specific time
      DO jj = ntsj, ntej
        DO ji = ntsi, ntei
          dust(ji,jj) = (1._wp-xtvit)*dustmo(ji,jj,nvit1t) + xtvit*dustmo(ji,jj,nvit2t)
        END DO
      END DO
!!
!! -------------------------------------------------
!! Initialisation of temperature diagnostic (biodts)
!! -------------------------------------------------
!!
      DO jk = 1, jpkm1
        DO jj = ntsj, ntej
          DO ji = ntsi, ntei
            obstemp(ji,jj,jk) = (1._wp-xtvit)*obstempmo(ji,jj,jk,nvit1t) &
                                  + xtvit*obstempmo(ji,jj,jk,nvit2t)

            obssal(ji,jj,jk)  = (1._wp-xtvit)*obssalmo(ji,jj,jk,nvit1t) &
                                  + xtvit*obssalmo(ji,jj,jk,nvit2t)
          END DO
        END DO
      END DO
!
! Calculate the new value for tsn based on nn_biodts
!
      SELECT CASE (nn_biodts)
        CASE (0)  !  nn_biodts = 0 : using default modelled T and S
          tsnbio(:,:,:,:) = ts(:,:,:,:,Kbb)
          tsnche(:,:,:,:) = ts(:,:,:,:,Kbb)

        CASE (1)  !  nn_biodts = 1 : biological subroutines use obs T and S
          tsnbio(:,:,:,1) = obstemp
          tsnbio(:,:,:,2) = obssal
          tsnche(:,:,:,:) = ts(:,:,:,:,Kbb)

        CASE (2)  !  nn_biodts = 2 : chemical subroutines use obs T and S
          tsnbio(:,:,:,:) = ts(:,:,:,:,Kbb)
          tsnche(:,:,:,1) = obstemp
          tsnche(:,:,:,2) = obssal

        CASE (3)  !  nn_biodts = 3 : bio. and chem. subroutines use obs T and S
          tsnbio(:,:,:,1) = obstemp
          tsnbio(:,:,:,2) = obssal
          tsnche(:,:,:,1) = obstemp
          tsnche(:,:,:,2) = obssal

        CASE DEFAULT
          CALL ctl_warn("bgcint: nn_biodts is out of range")
      END SELECT
!!
!! -----------------------------------------------------------------------------------------
!! Calculate the temperature dependence of growth/grazing for all pft's - including bacteria
!! -----------------------------------------------------------------------------------------
!!
      DO jl = jpbac, jpdia+jppft-1
        DO jk = 1, jpkm1
          DO jj = ntsj, ntej
            DO ji = ntsi, ntei
              tgfunc(ji,jj,jk,jl) = exp(-1._wp*(tsnbio(ji,jj,jk,1)-rn_mutpft(jl))**2._wp &
                                       /rn_mudpft(jl)**2._wp)
            END DO
          END DO
        END DO
      END DO
!
! Increase the growth rate of crustaceans when ice is between 0.1-0.3 to represent enhanced
! recruitment as in Wiedenmann et al., Limnology and Oceanography 2009
! ---------------------------------------------------------------------------------------------
!
      DO jj = ntsj, ntej
        DO ji = ntsi, ntei
!
! zfacti is 1 when ice is greater then 0.1 and less than 0.3 and 0 otherwise
          zice1  = fr_i(ji,jj)-0.1_wp
          zice2  = fr_i(ji,jj)-0.3_wp
          zfacti = max(0._wp,zice1)/(zice1+rtrn) * min(0._wp,zice2)/(zice2+rtrn)
!
! zfactl is 1 during Aug-Nov in the SH and Feb-May in the NH and 0 otherwise
          zmonth = float(nmonth)
          zfactl =  min(gphit(ji,jj),0._wp)/(gphit(ji,jj)+rtrn) *          &
        &              (max(0._wp,(zmonth-7._wp))/(zmonth-7._wp+rtrn)) *         &
        &              (min(0._wp,(zmonth-12._wp))/(zmonth-12._wp+rtrn)) +       &
        &           max(gphit(ji,jj),0._wp)/(gphit(ji,jj)+rtrn) *          &
        &              (max(0._wp,(zmonth-1._wp))/(zmonth-1._wp+rtrn)) *         &
        &              (min(0._wp,(zmonth-6._wp))/(zmonth-6._wp+rtrn))
!
! zfactd is 1 when the depth does not exceed 600 m and 0 otherwise
          zfactd = min(0._wp,mdept(ji,jj)-600._wp)/(mdept(ji,jj)-600._wp+rtrn)
!
! multiply growth by a factor rn_icecru (Fig. 4 in Wiedenmann) when the above conditions are true
          DO jk = 1, jpkm1
            tgfunc(ji,jj,jk,jpcru) = max(1._wp, zfacti*zfactl*zfactd*rn_icecru) &
                                      * tgfunc(ji,jj,jk,jpcru)
          END DO
        END DO
      END DO
!
!
   !!======================================================================
end subroutine interpolate_variables
end module bgcint
