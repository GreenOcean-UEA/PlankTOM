module bgcqsr
        public
        contains
SUBROUTINE compute_solar_radiation( kt, Kbb, pts, Krhs )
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
#if defined key_planktom && key_top
!
! parameters and commons
   USE trc, only: etot                        !  TOP variables
   USE trp_trc                    !  passive tracers
   USE sms_planktom               !  sms trends
   use par_planktom
   USE oce_trc                    !  ocean variables
   USE iom                        !  I/O manager
!
   implicit none(type, external)
!
! local variables
   INTEGER :: kt, Kbb, Krhs       !  ocean time-step and time-level indices
   INTEGER :: ji, jj, jk, jl

   REAL(wp), DIMENSION(jpi,jpj,jpk,jpts,jpt) :: pts
   REAL(wp)                                  :: parlux, ekg, ekr
!
#  include "do_loop_substitute.h90"
#  include "domzgr_substitute.h90"
!
! Calculate the shortwave radiation
! ---------------------------------
!
      parlux = (1.-rn_abs)/2.
!
      DO_2D( 0, 0, 0, 0 )
        eliblu(ji,jj,1) = parlux * qsr(ji,jj)
        elired(ji,jj,1) = eliblu(ji,jj,1)
        etot3(ji,jj,1)  = qsr(ji,jj)
      END_2D
!
      DO_3D( 0, 0, 0, 0, 1, jpkm1 )
        ekr = rn_ekwred
        ekg = rn_ekwgrn
!
        DO jl = jpdia, jpdia+jppft-1
          ekr = ekr + tr(ji,jj,jk,jl+2*jppft,Kbb) * rn_krdphy(jl) * 1.E6
          ekg = ekg + tr(ji,jj,jk,jl+2*jppft,Kbb) * rn_kgrphy(jl) * 1.E6
        END DO
!
! values from Manizza et al. 2005
        eliblu(ji,jj,jk+1) = eliblu(ji,jj,jk) * exp(-ekg*e3t_0(ji,jj,jk)/2.)
        elired(ji,jj,jk+1) = elired(ji,jj,jk) * exp(-ekr*e3t_0(ji,jj,jk)/2.)
        etot(ji,jj,jk)     = eliblu(ji,jj,jk+1) + elired(ji,jj,jk+1)
        eliblu(ji,jj,jk+1) = eliblu(ji,jj,jk) * exp(-ekg*e3t_0(ji,jj,jk))
        elired(ji,jj,jk+1) = elired(ji,jj,jk) * exp(-ekr*e3t_0(ji,jj,jk))
      END_3D
!
      IF( iom_use('qsr3d') ) CALL iom_put( 'qsr3d', etot )
#endif
!
   RETURN
   !!======================================================================
END SUBROUTINE compute_solar_radiation
end module bgcqsr
