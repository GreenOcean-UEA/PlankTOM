module bgcqsr
   implicit none(type, external)

   private

   public compute_solar_radiation

contains
   SUBROUTINE compute_solar_radiation(kt, Kbb, pts, Krhs)

      ! begin-doc
   !!======================================================================
   !!                       ***  ROUTINE bgcqsr  ***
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
   !!   Purpose     :  compute the temperature trend due to solar radiation penetration
   !!
   !!   References  :  PlankTOM12 manual, Buitenhuis et al. (2025)
   !!                  https://zenodo.org/records/17909807
   !!
   !!                  Manizza et al. 2005 (doi:10.1029/2004GL020778)
   !!
   !!----------------------------------------------------------------------
      ! end-doc
!
! parameters and commons
      USE trc, only: etot    !  TOP variables
      USE trp_trc, only: tr    !  passive tracers
      USE sms_planktom, only: eliblu, elired, rn_ekwred, rn_ekwgrn,   &  !  sms trends
         &   rn_krdphy, rn_kgrphy
      use par_planktom, only: jpdia, jppft
      USE oce_trc, only: wp, jpi, jpj, jpk, jpts, jpt, jpkm1, qsr, rn_abs,   &  !  ocean variables
         &   etot3, ntsi, ntsj, ntei, ntej,                                  &
         &   e3t_1d, e3t_3d    !  referenced via the e3t_0 macro (domzgr_substitute.h90)
      use output, only: is_output, output_variable
!
      INTEGER, INTENT(in) :: kt, Kbb, Krhs    !  ocean time-step and time-level indices
      REAL(wp), DIMENSION(jpi, jpj, jpk, jpts, jpt), INTENT(in) :: pts
!
! local variables
      INTEGER :: ji, jj, jk, jl
      REAL(wp) :: parlux, ekg, ekr
!
#  include "domzgr_substitute.h90"
!
! Calculate the shortwave radiation
! ---------------------------------
!
      parlux = (1 - rn_abs)/2
!
      DO jj = ntsj, ntej
      DO ji = ntsi, ntei
         eliblu(ji, jj, 1) = parlux*qsr(ji, jj)
         elired(ji, jj, 1) = eliblu(ji, jj, 1)
         etot3(ji, jj, 1) = qsr(ji, jj)
      END DO
      END DO
!
      DO jk = 1, jpkm1
      DO jj = ntsj, ntej
      DO ji = ntsi, ntei
         ekr = rn_ekwred
         ekg = rn_ekwgrn
!
         DO jl = jpdia, jpdia + jppft - 1
            ekr = ekr + tr(ji, jj, jk, jl + 2*jppft, Kbb)*rn_krdphy(jl)*1.E6_wp
            ekg = ekg + tr(ji, jj, jk, jl + 2*jppft, Kbb)*rn_kgrphy(jl)*1.E6_wp
         END DO
!
! values from Manizza et al. 2005
         eliblu(ji, jj, jk + 1) = eliblu(ji, jj, jk)*exp(-ekg*e3t_0(ji, jj, jk)/2)
         elired(ji, jj, jk + 1) = elired(ji, jj, jk)*exp(-ekr*e3t_0(ji, jj, jk)/2)
         etot(ji, jj, jk) = eliblu(ji, jj, jk + 1) + elired(ji, jj, jk + 1)
         eliblu(ji, jj, jk + 1) = eliblu(ji, jj, jk)*exp(-ekg*e3t_0(ji, jj, jk))
         elired(ji, jj, jk + 1) = elired(ji, jj, jk)*exp(-ekr*e3t_0(ji, jj, jk))
      END DO
      END DO
      END DO
!
      if (is_output("qsr3d")) call output_variable("qsr3d", etot)
!
   !!======================================================================
   END SUBROUTINE compute_solar_radiation
end module bgcqsr
