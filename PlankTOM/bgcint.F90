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
    use sms_planktom, only: nn_biodts, rn_icecru, xtvit, dust, dustmo, obstemp, &
                            obstempmo, obssal, obssalmo, tgfunc, rn_mudpft, &
                            rn_mutpft, mdept, tsnbio, tsnche
    !  ocean variables
    use oce_trc, only: jpkm1, ts, ntei, ntej, ntsi, ntsj, rDt, wp

    use lib_mpp, only: ctl_warn
!
    use dom_oce, only: gphit => gphit   !  latitude of t-point (degrees)
    use dom_oce, only: nmonth => nmonth  !  current month
    use sbc_oce, only: fr_i => fr_i    !  ice fraction (betwene 0 and 1)
!
! local variables
    integer, intent(in) :: kt, Kbb
    integer :: ji, jj, jk, jl
    integer :: icvit, nvit1t, nvit2t
    real(wp) :: zdemi, zpdtmo, zt
    real(wp) :: zfactd, zfacti, zfactl, zice1, zice2, zmonth
!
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
    zdemi = zpdtmo/2._wp
!
! determine the monthly fraction
    zt = (float(kt) + zdemi)/zpdtmo
!!
!! -------------------------------
!! Interpolate monthly dust fields
!! -------------------------------
!!
! determine the relative weight of the two months
    xtvit = zt - int(zt)
!
! determine the index of the two months needed for interpolating field
    nvit1t = int((float(kt) + zdemi)/zpdtmo)
    nvit2t = nvit1t + 1
    nvit1t = mod(nvit1t - 1, icvit) + 1
    nvit2t = mod(nvit2t - 1, icvit) + 1
!
    if (nvit1t == 0) nvit1t = 12  ! adjustment for lower month
!
! interpolate dust at specific time
    do jj = ntsj, ntej
      do ji = ntsi, ntei
        dust(ji, jj) = (1._wp - xtvit)*dustmo(ji, jj, nvit1t) + xtvit*dustmo(ji, jj, nvit2t)
      end do
    end do
!!
!! -------------------------------------------------
!! Initialisation of temperature diagnostic (biodts)
!! -------------------------------------------------
!!
    do jk = 1, jpkm1
      do jj = ntsj, ntej
        do ji = ntsi, ntei
          obstemp(ji, jj, jk) = (1._wp - xtvit)*obstempmo(ji, jj, jk, nvit1t) &
                                + xtvit*obstempmo(ji, jj, jk, nvit2t)

          obssal(ji, jj, jk) = (1._wp - xtvit)*obssalmo(ji, jj, jk, nvit1t) &
                               + xtvit*obssalmo(ji, jj, jk, nvit2t)
        end do
      end do
    end do
!
! Calculate the new value for tsn based on nn_biodts
!
    select case (nn_biodts)
    case (0)  !  nn_biodts = 0 : using default modelled T and S
      tsnbio(:, :, :, :) = ts(:, :, :, :, Kbb)
      tsnche(:, :, :, :) = ts(:, :, :, :, Kbb)

    case (1)  !  nn_biodts = 1 : biological subroutines use obs T and S
      tsnbio(:, :, :, 1) = obstemp
      tsnbio(:, :, :, 2) = obssal
      tsnche(:, :, :, :) = ts(:, :, :, :, Kbb)

    case (2)  !  nn_biodts = 2 : chemical subroutines use obs T and S
      tsnbio(:, :, :, :) = ts(:, :, :, :, Kbb)
      tsnche(:, :, :, 1) = obstemp
      tsnche(:, :, :, 2) = obssal

    case (3)  !  nn_biodts = 3 : bio. and chem. subroutines use obs T and S
      tsnbio(:, :, :, 1) = obstemp
      tsnbio(:, :, :, 2) = obssal
      tsnche(:, :, :, 1) = obstemp
      tsnche(:, :, :, 2) = obssal

    case DEFAULT
      call ctl_warn("bgcint: nn_biodts is out of range")
    end select
!!
!! -----------------------------------------------------------------------------------------
!! Calculate the temperature dependence of growth/grazing for all pft's - including bacteria
!! -----------------------------------------------------------------------------------------
!!
    do jl = jpbac, jpdia + jppft - 1
      do jk = 1, jpkm1
        do jj = ntsj, ntej
          do ji = ntsi, ntei
            tgfunc(ji, jj, jk, jl) = exp(-1._wp*(tsnbio(ji, jj, jk, 1) - rn_mutpft(jl))**2._wp &
                                         /rn_mudpft(jl)**2._wp)
          end do
        end do
      end do
    end do
!
! Increase the growth rate of crustaceans when ice is between 0.1-0.3 to represent enhanced
! recruitment as in Wiedenmann et al., Limnology and Oceanography 2009
! ---------------------------------------------------------------------------------------------
!
    do jj = ntsj, ntej
      do ji = ntsi, ntei
!
! zfacti is 1 when ice is greater then 0.1 and less than 0.3 and 0 otherwise
        zice1 = fr_i(ji, jj) - 0.1_wp
        zice2 = fr_i(ji, jj) - 0.3_wp
        zfacti = max(0._wp, zice1)/(zice1 + rtrn)*min(0._wp, zice2)/(zice2 + rtrn)
!
! zfactl is 1 during Aug-Nov in the SH and Feb-May in the NH and 0 otherwise
        zmonth = float(nmonth)
        zfactl = min(gphit(ji, jj), 0._wp)/(gphit(ji, jj) + rtrn)*          &
      &              (max(0._wp, (zmonth - 7._wp))/(zmonth - 7._wp + rtrn))*         &
      &              (min(0._wp, (zmonth - 12._wp))/(zmonth - 12._wp + rtrn)) +       &
      &           max(gphit(ji, jj), 0._wp)/(gphit(ji, jj) + rtrn)*          &
      &              (max(0._wp, (zmonth - 1._wp))/(zmonth - 1._wp + rtrn))*         &
      &              (min(0._wp, (zmonth - 6._wp))/(zmonth - 6._wp + rtrn))
!
! zfactd is 1 when the depth does not exceed 600 m and 0 otherwise
        zfactd = min(0._wp, mdept(ji, jj) - 600._wp)/(mdept(ji, jj) - 600._wp + rtrn)
!
! multiply growth by a factor rn_icecru (Fig. 4 in Wiedenmann) when the above conditions are true
        do jk = 1, jpkm1
          tgfunc(ji, jj, jk, jpcru) = max(1._wp, zfacti*zfactl*zfactd*rn_icecru) &
                                      *tgfunc(ji, jj, jk, jpcru)
        end do
      end do
    end do
!
!
   !!======================================================================
end subroutine interpolate_variables
end module bgcint
