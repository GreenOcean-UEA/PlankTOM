module bgcatm

  use oce_trc, only: wp

  implicit none(type, external)

  private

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
    !
    ! parameters and commons
    use sms_planktom, only: nmaxrec, pch4at, pco2at, pn2oat, yrco2, sipco2    !  sms trends
    use oce_trc, only: lwp, ndastp, nday_year, numout         !  ccean variables

    ! local variables
    integer :: iyy, is
    real(wp) :: zyr, slope, inter
    !
    ! Initialisation of variables
    ! ----------------------------
    !
    iyy = ndastp/10000
    zyr = float(iyy) + (float(nday_year)-0.5_wp)/365._wp
    !
    ! verify validity of the period compared to the atmospheric CO2 data read
    if (zyr < yrco2(1) .or. zyr > yrco2(nmaxrec)) then
      write(numout,*) ' Caution: The date is outside tabulated values.'
      write(numout,*) ' zyr, zyr(min), zyr(max) = ', zyr, yrco2(1), yrco2(nmaxrec)
      write(numout,*) ' approximate pCO2'
      !
      pco2at = approximate_pco2(zyr)
      # if defined key_trc_ch4
      call FLUSH(numout)
      stop 'bgcatm pCH4'
      # endif
    endif
    !
    ! interpolate the data in time
    do is = 1, nmaxrec-1
      if(zyr >= yrco2(is) .and. zyr <= yrco2(is+1)) then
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
        exit
      endif
    end do
    !
    ! write the output
    if(lwp) write(numout,*) ' Atmospheric xCO2 xN2O xCH4 concentration: ', &
      &  ndastp,zyr,pco2at,pn2oat,pch4at
    !
    return
    !!======================================================================
  end subroutine interpolate_atmospheric_data

  pure function approximate_pco2(year) result(pco2)
    ! Approximate pCO2 using power-law
    ! pco2_init is the value of pCO2 up to and including min_year
    real(wp), parameter :: pco2_init = 278.0_wp  !ppm
    real(wp), parameter :: min_year = 1870.0_wp  !year

    ! parameters to control how the value of pCO2 changes after min_year
    real(wp), parameter :: power = 2.847_wp
    real(wp), parameter :: prefactor = 0.00009_wp

    real(wp), intent(in) :: year
    real(wp) :: pco2

    pco2 = pco2_init + prefactor * max( year - min_year, 0._wp)**power

  end function approximate_pco2

  pure function linear_interpolate(x, x_0, y_0, x_1, y_1) result(y)

    real(wp), intent(in) :: x, x_0, y_0, x_1, y_1
    real(wp) :: y
    real(wp) :: slope, intercept

    ! TODO what to do if x_0 == x_1?
    slope = (y_1 - y_0) / (x_1 - x_0)
    intercept = y_0 - slope * x_0

    y = slope * x + intercept

  end function linear_interpolate

end module bgcatm
