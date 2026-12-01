MODULE par_planktom
   !======================================================================
   !
   ! TOP : PlankTOM ecosystem model
   !
   !----------------------------------------------------------------------
   !
   ! NEMO/TOP 5.0, NEMO Consortium (2024)
   ! Software governed by the CeCILL license (see ./LICENSE)
   !
   !----------------------------------------------------------------------
   !
   ! * 'key_trc_piic'   :  addtional tracer with pre-industrical DIC
   ! * 'key_trc_foram'  :  includes zooplankton calcifiers (foram)
   ! * 'key_trc_cfc11'  :  includes the CFC11 fluxes
   ! * 'key_trc_dms'    :  includes the DMS cycles and fluxes
   ! * 'key_trc_n2o'    :  calculates N2O fluxes
   ! * 'key_trc_ch4'    :  calculates CH4 fluxes
   !
   !----------------------------------------------------------------------
   !
   !   Purpose     :  set the PlankTOM parameters for the BGC model
   !
   !----------------------------------------------------------------------
   !
   !   Action      :  Assign an integer to name individual tracers. For
   !                  PlankTOM, the tracers should be in the order:
   !                    - chemical tracers
   !                    - detritus
   !                    - zooplankton
   !                    - nutrients
   !                    - phytoplankton (C, Fe, Chl, Si)
   !                    - gases
   !                    - isotopes
   !
   !----------------------------------------------------------------------
   !
   !   References  :  PlankTOM12 manual, Buitenhuis et al. (2025)
   !                  https://zenodo.org/records/17909807
   !
   !----------------------------------------------------------------------
   implicit none(type, external)
  private

   ! fix the number of PFTs
   INTEGER, PUBLIC, PARAMETER :: jpzft=5                                !  no. of zooplankton
   INTEGER, PUBLIC, PARAMETER :: jppft=6                                !  no. of phytoplankton
   INTEGER, PUBLIC, PARAMETER :: jpbft=1                                !  no. of bacteria
   INTEGER, PUBLIC, PARAMETER :: jppar=3                                !  no. of particles
   INTEGER, PUBLIC, PARAMETER :: jpfmx=jpzft*(jpzft+jppft+jpbft+jppar)  !  no. of preference params
!!
!!----------------------------------------------------------------------
!! assign an index for each additional PlankTOM variable
!!----------------------------------------------------------------------
!!
! set the carbonate tracers
   INTEGER, PUBLIC, PARAMETER :: jptal = 1  ! Alkalinity tracer index
   INTEGER, PUBLIC, PARAMETER :: jpoxy = 2  ! Oxygen tracer index
   INTEGER, PUBLIC, PARAMETER :: jpdic = 3  ! Dissolved Inorganic Carbon tracer index

! set the nutrient tracers
# if defined key_trc_piic
   INTEGER, PUBLIC, PARAMETER :: jppiic = 4
   INTEGER, PUBLIC, PARAMETER :: jpdin  = 5
# else
   INTEGER, PUBLIC, PARAMETER :: jpdin  = 4
# endif
   INTEGER, PUBLIC, PARAMETER :: jpsil  = jpdin + 1
   INTEGER, PUBLIC, PARAMETER :: jppo4  = jpdin + 2
   INTEGER, PUBLIC, PARAMETER :: jpfer  = jpdin + 3

! set the dissolved and particulate organic tracers (detritus)
   INTEGER, PUBLIC, PARAMETER :: jpdoc = jpdin + 4
   INTEGER, PUBLIC, PARAMETER :: jpdsi = jpdin + 5
   INTEGER, PUBLIC, PARAMETER :: jpcal = jpdin + 6  ! Calcite tracer index
   INTEGER, PUBLIC, PARAMETER :: jpara = jpdin + 7  ! Aragonite tracer index
   INTEGER, PUBLIC, PARAMETER :: jpgon = jpdin + 8
   INTEGER, PUBLIC, PARAMETER :: jpsfe = jpdin + 9
   INTEGER, PUBLIC, PARAMETER :: jpbfe = jpsfe + 1
   INTEGER, PUBLIC, PARAMETER :: jpufe = jpsfe + 2
   INTEGER, PUBLIC, PARAMETER :: jppoc = jpsfe + 3
   INTEGER, PUBLIC, PARAMETER :: jpgoc = jpsfe + 4
   INTEGER, PUBLIC, PARAMETER :: jphoc = jpsfe + 5

! set the bacteria PFT
   INTEGER, PUBLIC, PARAMETER :: jpbac = jpsfe + 6  ! Bacteria tracer index

! set the zooplankton PFTs
   INTEGER, PUBLIC, PARAMETER :: jppro = jpsfe + 7
# if defined key_trc_foram
   INTEGER, PUBLIC, PARAMETER :: jpfor = jpsfe + 8
   INTEGER, PUBLIC, PARAMETER :: jppte = jpsfe + 9
   INTEGER, PUBLIC, PARAMETER :: jpmes = jpsfe + 10
   INTEGER, PUBLIC, PARAMETER :: jpcru = jpsfe + 11
# else
   INTEGER, PUBLIC, PARAMETER :: jppte = jpsfe + 8
   INTEGER, PUBLIC, PARAMETER :: jpmes = jpsfe + 9
   INTEGER, PUBLIC, PARAMETER :: jpgel = jpsfe + 10
   INTEGER, PUBLIC, PARAMETER :: jpcru = jpsfe + 11
# endif
! set the phytoplankton PFTs
   INTEGER, PUBLIC, PARAMETER :: jpdia = jpcru + 1
   INTEGER, PUBLIC, PARAMETER :: jpmix = jpcru + 2
   INTEGER, PUBLIC, PARAMETER :: jpcoc = jpcru + 3
   INTEGER, PUBLIC, PARAMETER :: jppic = jpcru + 4
   INTEGER, PUBLIC, PARAMETER :: jppha = jpcru + 5
   INTEGER, PUBLIC, PARAMETER :: jpfix = jpcru + 6

! set the iron content of phytoplankton PFTs
   INTEGER, PUBLIC, PARAMETER :: jpdfe = jpcru + 7
   INTEGER, PUBLIC, PARAMETER :: jpnfe = jpcru + 8
   INTEGER, PUBLIC, PARAMETER :: jpcfe = jpcru + 9
   INTEGER, PUBLIC, PARAMETER :: jppfe = jpcru + 10
   INTEGER, PUBLIC, PARAMETER :: jphfe = jpcru + 11
   INTEGER, PUBLIC, PARAMETER :: jpffe = jpcru + 12

! set the chlorophyll content of phytoplankton PFTs
   INTEGER, PUBLIC, PARAMETER :: jpdch = jpcru + 13
   INTEGER, PUBLIC, PARAMETER :: jpnch = jpcru + 14
   INTEGER, PUBLIC, PARAMETER :: jpcch = jpcru + 15
   INTEGER, PUBLIC, PARAMETER :: jppch = jpcru + 16
   INTEGER, PUBLIC, PARAMETER :: jphch = jpcru + 17
   INTEGER, PUBLIC, PARAMETER :: jpfch = jpcru + 18

! set the silicon content of diatom PFT
   INTEGER, PUBLIC, PARAMETER :: jpbsi = jpcru + 19
# if defined key_trc_cfc11
! set the CFC11 tracer
   INTEGER, PUBLIC, PARAMETER :: jpc11 = jpcru + 20
# else
   INTEGER, PUBLIC, PARAMETER :: jpc11 = jpbsi
# endif
# if defined key_trc_dms
! set the DMS tracer
   INTEGER, PUBLIC, PARAMETER :: jpdms = jpc11 + 1
   INTEGER, PUBLIC, PARAMETER :: jpdmd = jpc11 + 2
# else
   INTEGER, PUBLIC, PARAMETER :: jpdmd = jpc11
# endif
# if defined key_trc_n2o
! set the N2O tracer
   INTEGER, PUBLIC, PARAMETER :: jpn2s = jpdmd+1
# else
   INTEGER, PUBLIC, PARAMETER :: jpn2s = jpdmd
# endif
# if defined key_trc_ch4
! set the CH4 tracers
   INTEGER, PUBLIC, PARAMETER :: jpch1  = jpn2s + 1
   INTEGER, PUBLIC, PARAMETER :: jpch2  = jpn2s + 2
   INTEGER, PUBLIC, PARAMETER :: jpch3  = jpn2s + 3
   INTEGER, PUBLIC, PARAMETER :: jpch4  = jpn2s + 4
   INTEGER, PUBLIC, PARAMETER :: jpch5  = jpn2s + 5
   INTEGER, PUBLIC, PARAMETER :: jpch6  = jpn2s + 6
   INTEGER, PUBLIC, PARAMETER :: jpch7  = jpn2s + 7
   INTEGER, PUBLIC, PARAMETER :: jpch8  = jpn2s + 8
   INTEGER, PUBLIC, PARAMETER :: jpch9  = jpn2s + 9
   INTEGER, PUBLIC, PARAMETER :: jpch10 = jpn2s + 10
   INTEGER, PUBLIC, PARAMETER :: jpch11 = jpn2s + 11
   INTEGER, PUBLIC, PARAMETER :: jpch12 = jpn2s + 12
   INTEGER, PUBLIC, PARAMETER :: jpch13 = jpn2s + 13
   INTEGER, PUBLIC, PARAMETER :: jpch14 = jpn2s + 14
   INTEGER, PUBLIC, PARAMETER :: jpch15 = jpn2s + 15
   INTEGER, PUBLIC, PARAMETER :: jpch16 = jpn2s + 16
   INTEGER, PUBLIC, PARAMETER :: jpch17 = jpn2s + 17
   INTEGER, PUBLIC, PARAMETER :: jpch18 = jpn2s + 18
   INTEGER, PUBLIC, PARAMETER :: jpch19 = jpn2s + 19
   INTEGER, PUBLIC, PARAMETER :: jpch20 = jpn2s + 20
   INTEGER, PUBLIC, PARAMETER :: jpch21 = jpn2s + 21
   INTEGER, PUBLIC, PARAMETER :: jpch22 = jpn2s + 22
   INTEGER, PUBLIC, PARAMETER :: jpch23 = jpn2s + 23
   INTEGER, PUBLIC, PARAMETER :: jpch24 = jpn2s + 24
   INTEGER, PUBLIC, PARAMETER :: jpch25 = jpn2s + 25

   INTEGER, PUBLIC, PARAMETER :: jp_planktom = jpn2s + 25
# else
   INTEGER, PUBLIC, PARAMETER :: jp_planktom = jpn2s
# endif
   !!======================================================================
END MODULE par_planktom
