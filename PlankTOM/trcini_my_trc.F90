MODULE trcini_my_trc
  !!======================================================================
  !!                         ***  MODULE trcini_my_trc  ***
  !! TOP :   initialisation of the MY_TRC tracers
  !!======================================================================
  !! History :        !  2007  (C. Ethe, G. Madec) Original code
  !!                  !  2016  (C. Ethe, T. Lovato) Revised architecture
  !!----------------------------------------------------------------------
  !! trc_ini_my_trc   : MY_TRC model initialisation
  !!----------------------------------------------------------------------
  !!
  !!----------------------------------------------------------------------
  !!   trc_ini_planktom   :  PlankTOM model namelist read
  !!----------------------------------------------------------------------
  implicit none(type, external)

  public trc_ini_my_trc

  contains
  subroutine trc_ini_my_trc(Kmm)
      !!---------------------------------------------------------------------
      !!                 ***  ROUTINE trc_ini_planktom  ***
      !!
      !! ** Purpose  :  initialisation of the PlankTOM biogeochemical model
      !!
      !!---------------------------------------------------------------------
      ! parameters and commons
    USE initialise, only: initialise_planktom
    integer, intent(in)  ::  Kmm   !  time level index

    call initialise_planktom(Kmm)

   END SUBROUTINE trc_ini_my_trc
END MODULE trcini_my_trc
