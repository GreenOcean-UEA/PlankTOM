MODULE sms_planktom
   !!======================================================================
   !!                     ***  MODULE sms_planktom  ***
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
   !!   'key_planktom'  :  use the PlankTOM ecosystem model
   !!   'key_trc_n2o'   :  calculates N2O fluxes
   !!   'key_trc_ch4'   :  calculates CH4 fluxes
   !!   'key_trc_dms'   :  includes the DMS cycles and fluxes
   !!   'key_c14b'      :  calculate 14C fluxes and concentration
   !!   'key_trc_piic'  :  addtional tracer with pre-industrical DIC
   !!
   !!----------------------------------------------------------------------
   !!
   !!   Purpose     :  declare and allocate PlankTOM source minus sink (sms) variables
   !!
   !!   References  :  PlankTOM12 manual, Buitenhuis et al. (2023)
   !!                  https://zenodo.org/records/8388158
   !!
   !!----------------------------------------------------------------------

   ! parameters and commons
   USE par_oce
   USE par_trc
   USE par_planktom

   IMPLICIT NONE(EXTERNAL)
   PUBLIC
!
#  include "do_loop_substitute.h90"
!
#if defined key_planktom && defined key_top
!!
!!----------------------------------------------------------------------
!! Allocate trn variable
!!----------------------------------------------------------------------
!!
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:,:) :: trn
!!
!!----------------------------------------------------------------------
!! Variables for chemistry of the CO2 cycle
!!----------------------------------------------------------------------
!!
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:) :: akb3, ak13, ak23
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:) :: aksara, aksp, co3, hi
# if defined key_trc_piic
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:) :: pihi
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:)   :: pih2co3
# endif
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:) :: borat, hco3
      REAL, PUBLIC, SAVE                                :: atcox
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:)   :: h2co3
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:) :: akw3, chemc, discarb
!
      REAL, PUBLIC, SAVE                                :: akcc1, akcc2, akcc3, akcc4
      REAL, PUBLIC, SAVE                                :: arafra, calfra, aracal
      REAL, PUBLIC, SAVE                                :: devk1, devk2, devkb
      REAL, PUBLIC, SAVE                                :: devk1t, devk2t, devkbt, devkst, devks
      REAL, PUBLIC, SAVE                                :: bor1, bor2
      REAL, PUBLIC, SAVE                                :: c00, c01, c02, c03, c04, c05, c10, c11
      REAL, PUBLIC, SAVE                                :: c12, c13, c14, c15, c16, c17, c20, c21
      REAL, PUBLIC, SAVE                                :: c22, c23, c24, c25, c26, c27, cb0, cb1
      REAL, PUBLIC, SAVE                                :: cb2, cb3, cb4, cb5, cb6, cb7, cb8, cb9
      REAL, PUBLIC, SAVE                                :: cb10, cb11, cw0, cw1, cw2, cw3, cw4, cw5
      REAL, PUBLIC, SAVE                                :: cw6, ox0, ox1, ox2, ox3, ox4
      REAL, PUBLIC, SAVE                                :: cek0, ckb, ck1, ck2, ckw, ak1, ak2, ak0
      REAL, PUBLIC, SAVE                                :: bor, aksp0, ah
      REAL, PUBLIC, SAVE                                :: smicr, thousi, perc, third
      REAL, PUBLIC, SAVE                                :: salchl, temzer, rgas, oxyco, ox5
      REAL, PUBLIC, SAVE                                :: oxy, rrr
      REAL, PUBLIC, SAVE                                :: qtt
      REAL, PUBLIC, SAVE                                :: cpexp
!!
!!----------------------------------------------------------------------
!! Time variables
!!
!!   rjjss = number of seconds in a day (rjjhh, rhhmm, rmmss defined in OCE/DOM)
!!   raajj = number of days    in a year
!!   raass = number of seconds in a year
!!   rmoss = number of seconds in a month (raass / 12)
!!
!!----------------------------------------------------------------------
!!
      REAL, PUBLIC, SAVE        :: rfact, rfactr, xtvit, rjjss, raajj, raass, rmoss
!!
!!----------------------------------------------------------------------
!! Gas exchange variables
!!----------------------------------------------------------------------
!!
      REAL, PUBLIC, SAVE                                :: qcumul(jp_planktom)
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:)   :: kgwanin
!!
!!----------------------------------------------------------------------
!! Atmospheric CO2 data variables
!!----------------------------------------------------------------------
!!
      INTEGER, PUBLIC, PARAMETER        :: nmaxrec=5000
      INTEGER, PUBLIC, SAVE             :: nutatm
      REAL, PUBLIC, SAVE                :: yrco2(nmaxrec), sipco2(nmaxrec), pco2at, pn2oat, pch4at
      REAL, PUBLIC                      :: yrcfc(336), sipcfc(336,3,2)
!!
!!----------------------------------------------------------------------
!! Biogeochemical parameters (defined in namelist.trc.sms)
!!----------------------------------------------------------------------
!!
!!   rn_km?phy = Michaelis-Menten constants of productivity (half saturation constant; nutrient
!!               concentration, where nutrient uptake velocity is half its potential max. value)
!!               [Michaelis & Menten (1913)]
!!
!!----------------------------------------------------------------------
!
! aggregation parameters
      REAL, PUBLIC, SAVE        :: rn_ag1poc, rn_ag2poc, rn_ag3poc, rn_ag4poc, rn_ag5doc, rn_ag6doc
      REAL, PUBLIC, SAVE        :: rn_ag7doc, rn_sisgoc, rn_siegoc, rn_snkhoc, rn_snkpoc, rn_snkmax
!
! river fluxes
      REAL, PUBLIC, SAVE        :: rn_rivdic, rn_rivdoc, rn_rivfer, rn_rivnit
      REAL, PUBLIC, SAVE        :: rn_rivpo4, rn_rivpoc, rn_rivsil
!
! iron parameters
      REAL, PUBLIC, SAVE        :: rn_fersol, rn_silsol, rn_sedfer, rn_scofer, rn_scmfer
      REAL, PUBLIC, SAVE        :: rn_ligdpn, rn_ligdps, rn_ligfrn, rn_liglat, rn_ligfrs
!
! biological parameters for preferences
      INTEGER, PUBLIC, SAVE     :: jpfoo
      REAL, PUBLIC, SAVE        :: rn_bmsdet(4)
      REAL, PUBLIC, SAVE        :: rn_gbadoc, rn_gbapoc, rn_gbagoc, rn_gbagon, rn_gbahoc
      REAL, PUBLIC, SAVE        :: gbadoc, gbapoc, gbagoc, gbagon, gbahoc
      REAL, PUBLIC, SAVE        :: rn_readsi, rn_remdsi, rn_retdsi
      REAL, PUBLIC, SAVE        :: rn_bmspft(jppoc:jpdia+jppft-1)
      REAL, PUBLIC, SAVE        :: rn_prfzoo(jpzft,jppoc:jpdia+jppft-1)
      REAL, PUBLIC, SAVE        :: prfzoo(jpzft,jppoc:jpdia+jppft-1)
!
! biological parameters for heterotrophs
      INTEGER, PUBLIC, SAVE     :: nn_sizzoo(jpzft), nn_gonmin, nn_gonmax, nn_morsqu, ngochoc
      REAL, PUBLIC, SAVE        :: rn_ggebac, rn_ggtbac, rn_ggezoo(jpzft)
      REAL, PUBLIC, SAVE        :: rn_sigzoo(jpzft)
      REAL, PUBLIC, SAVE        :: rn_unazoo(jpzft)
      REAL, PUBLIC, SAVE        :: rn_gramin, rn_grazoo(jpzft), rn_grkzoo(jpzft)
      REAL, PUBLIC, SAVE        :: rn_grabac
      REAL, PUBLIC, SAVE        :: rn_kmobac, rn_kmfbac, rn_kmpbac, rn_denno3
      REAL, PUBLIC, SAVE        :: rn_morcru, rn_motcru
      REAL, PUBLIC, SAVE        :: rn_morgel, rn_mosgel, rn_motgel
      REAL, PUBLIC, SAVE        :: rn_resbac, rn_reszoo(jpzft)
      REAL, PUBLIC, SAVE        :: rn_retbac, rn_retzoo(jpzft)
      REAL, PUBLIC, SAVE        :: rn_icecru
!
! parameters for zooplankton calcifiers
      REAL, PUBLIC, SAVE        :: rn_forcal, rn_lysara, rn_pteara
!
! biological parameters for phytoplankton
      REAL, PUBLIC, SAVE        :: rn_bsidia, rn_coccal, rn_disara, rn_discal, rn_disfor
      REAL, PUBLIC, SAVE        :: rn_ferbsi, rn_kmsbsi, rn_lyoco3, rn_lyscal, rn_munfix
      REAL, PUBLIC, SAVE        :: rn_rembac,rn_silbsi,rn_sildia
      REAL, PUBLIC, SAVE        :: rn_resphy(jpdia:jpdia+jppft-1)

      REAL, PUBLIC, SAVE        :: rn_docphy(jpdia:jpdia+jppft-1)
      REAL, PUBLIC, SAVE        :: rn_domphy(jpdia:jpdia+jppft-1)
      REAL, PUBLIC, SAVE        :: rn_kmnphy(jpdia:jpdia+jppft-1)
      REAL, PUBLIC, SAVE        :: rn_kmpphy(jpdia:jpdia+jppft-1)
      REAL, PUBLIC, SAVE        :: rn_mumpft(jpdia:jpdia+jppft-1)
      REAL, PUBLIC, SAVE        :: pcmax(jpdia:jpdia+jppft-1)
!
! temperature-dependence for all PFTs
      REAL, PUBLIC, SAVE        :: rn_mutpft(jpbac:jpdia+jppft-1)
      REAL, PUBLIC, SAVE        :: rn_mudpft(jpbac:jpdia+jppft-1)
!
! parameters for the Fe-light model
      REAL, PUBLIC, SAVE        :: rn_kmfphy(jpdia:jpdia+jppft-1)
      REAL, PUBLIC, SAVE        :: rn_rhfphy(jpdia:jpdia+jppft-1)
      REAL, PUBLIC, SAVE        :: rn_qmaphy(jpdia:jpdia+jppft-1)
      REAL, PUBLIC, SAVE        :: rn_qmiphy(jpdia:jpdia+jppft-1)
      REAL, PUBLIC, SAVE        :: rn_qopphy(jpdia:jpdia+jppft-1)
!
! other light parameters
      REAL, PUBLIC, SAVE        :: rn_ekwgrn, rn_ekwred
      REAL, PUBLIC, SAVE        :: rn_alpphy(jpdia:jpdia+jppft-1)
      REAL, PUBLIC, SAVE        :: rn_kgrphy(jpdia:jpdia+jppft-1)
      REAL, PUBLIC, SAVE        :: rn_krdphy(jpdia:jpdia+jppft-1)
      REAL, PUBLIC, SAVE        :: rn_thmphy(jpdia:jpdia+jppft-1)
# if defined key_trc_dms
!
! parameters for the DMS model
      REAL, PUBLIC, SAVE        :: rn_dmsyld, rn_etomax
      REAL, PUBLIC, SAVE        :: rn_rdddms
      REAL, PUBLIC, SAVE        :: rn_xcldmd, rn_xpodms
      REAL, PUBLIC, SAVE        :: rn_xkdms, rn_xkdmd
      REAL, PUBLIC, SAVE        :: rn_assdms(jpzft)
      REAL, PUBLIC, SAVE        :: rn_rphdmd(jpdia:jpdia+jppft-1)
      REAL, PUBLIC, SAVE        :: rn_xpldmd(jpdia:jpdia+jppft-1)
# endif
# if defined key_trc_n2o
!
! parameters for the N2O model
      INTEGER, PUBLIC, SAVE     :: nn_deun2s
      REAL, PUBLIC, SAVE        :: rn_aoun2s, rn_betn2s, rn_decn2s, rn_omxn2s
      REAL, PUBLIC, SAVE        :: sipn2o(nmaxrec)
# endif
# if defined key_trc_ch4
      REAL, PUBLIC, SAVE        :: sipch4(nmaxrec)
      REAL, PUBLIC, SAVE        :: rn_proch1, rn_proch2, rn_proch3, rn_proch4, rn_proch5
      REAL, PUBLIC, SAVE        :: rn_botch1, rn_botch2, rn_botch3, rn_botch4, rn_botch5
      REAL, PUBLIC, SAVE        :: rn_conch1, rn_conch2, rn_conch3, rn_conch4, rn_conch5
      REAL, PUBLIC, SAVE        :: rn_decch4
#  if ! defined key_trc_n2o
      REAL, PUBLIC, SAVE        :: sipn2o(nmaxrec)
#  endif
# endif
!!
!!----------------------------------------------------------------------
!! Biological parameters inherited from HAMOCC3
!!----------------------------------------------------------------------
!!
!!   calcon = mean total [CA++] in seawater (moles/kg)
!!            (see Broecker A. Peng, (1982) P. 26)
!!            ([CA++] (moles/kg) = 1.026E02 * (S/35.) after Culkin (1965)
!!            cf. Broecker at al. (1982)
!!
!!   alknut = Redfield Ratio (MOLES N + TPO4 / MOLES C)
!!            (for change in alkalinity due to production/remineralisation of organic matter)
!!            N:C = 16:122, see Wolf-Gladrow et al. (2007)
!!
!!            Composition of planktonic material and respiration:
!!            C106H263O110N16P + 138 O2 -> 106 CO2 + 16 NO3- + HPO4(2-) + 122 H2O + 18 H+
!!            [see Degens et al. (1984) P. 152]
!!
!!   *PO4R*   Real ratio (MOLES P / MOLES C) (Redfield Ratio P:C)
!!
!!----------------------------------------------------------------------
!!
      REAL, PUBLIC, SAVE                                  :: alknut, ratn2c, ratc2n, rato2c
      REAL, PUBLIC, SAVE                                  :: calcon, plafr13, pdb, minfer
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:)     :: fld, flu, flu16, zkgco2
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:)     :: zkgo2, dpco2, pco2, cflx
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:)   :: prcaca, proara, prorca3, denitr
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:)   :: losara, loscal, losfor
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:)     :: dust, mdept
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:)   :: dustmo
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:,:) :: tgfunc
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:)   :: depdic, depdoc, deppoc
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:)   :: depnit, deppo4, depsil
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:)   :: depfer
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:)   :: atmdin
      REAL, PUBLIC, SAVE                                  :: extinp(7), sedcor(7)
!!
!!----------------------------------------------------------------------
!! Biological parameters inherited from PISCES
!!----------------------------------------------------------------------
!!
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:) :: bactge, delo2
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:) :: snkara, snkbfe, snkcal
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:) :: snkdsi, snkgoc, snkgon, snkhoc
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:) :: snkpoc, snksfe, snkufe
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:) :: xagg, xaggfe
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:) :: xaggdoc
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:) :: xscave, remdoc
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:) :: rempoc, remgoc, remgon, remhoc
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:) :: remsfe, rembfe, remufe
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:) :: remdsi, xaggdoc2
!!
!!----------------------------------------------------------------------
!! Biological parameters specific to PlankTOM
!!----------------------------------------------------------------------
!!
      INTEGER, PUBLIC, SAVE                                 :: nn_biodts
      REAL, PUBLIC, SAVE                                    :: dnsmin, ferat3, grizoo(2,jpfmx)
      REAL, PUBLIC, SAVE                                    :: ncf_fill, moworg, mowco3, mwsio2
      REAL, PUBLIC, SAVE                                    :: rhoorg, rhoco3, rhsio2
!
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:)         :: snkmax
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:,:,:) :: grazoo
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:,:)   :: grazoc, grazof
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:,:)   :: grapoc, grarem, grafer
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:)     :: losbsi
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:)     :: irondep, sidep
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:,:)   :: mgezoo
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:,:)   :: docphy
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:,:,:) :: prophy
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:,:,:) :: resphy
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:)     :: resbac
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:,:,:) :: stofoo
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:,:)   :: reszoo
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:)     :: torcru, torgel
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:)     :: rbafer, ubafer
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:,:)   :: dinpft
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:)     :: xlimbac
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:)     :: volumt
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:)       :: icecru, trncru, rcoast
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:)     :: prodt, ppt, pptdoc
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:)     :: tchl, out3d
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:)     :: dyphy, eliblu, elired
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:)     :: xvsink, zstre1
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:,:)   :: grazing, trophic
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:)       :: out2d, ppint
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:,:)   :: xlimpft
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:)       :: ligfer
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:)     :: trnsed, remsed
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:,:)   :: lim2mmfe, lim3fe
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:,:)   :: lim4po4, lim5si
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:,:)   :: lim6din, lim8light
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:,:)   :: obstempmo, obssalmo
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:,:)   :: tsnbio, tsnche
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:)     :: obstemp, obssal
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:)       :: zkgcfc11, fluc11
# if defined key_trc_dms
!!
!!-----------------------------------------------------------------
!! Variables for the prognostic DMS model of Vogt et al. JGR (2010)
!!-----------------------------------------------------------------
!!
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:)     :: fludms, zkgdms
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:)   :: prodms, prodmd
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:)   :: degdms, degdmd
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:)   :: dmddms
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:)   :: dmspp
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:,:) :: rphdmd
      REAL, PUBLIC, SAVE                                  :: dms_snkcount, dmd_snkcount
# endif
# if defined key_trc_n2o
!!
!!-----------------------------------------------------------------
!! Variables for the N2O model
!!-----------------------------------------------------------------
!!
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:)     :: zkgn2o, flun2s, dpn2s
# endif
# if defined key_trc_ch4
!!
!!-----------------------------------------------------------------
!! Variables for the CH4 model
!!-----------------------------------------------------------------
!!
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:)   :: zkgch4, dpch4
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:)   :: fluch1, fluch2, fluch3, fluch4, fluch5
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:)   :: fluch6, fluch7, fluch8, fluch9, fluch10
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:)   :: fluch11, fluch12, fluch13, fluch14
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:)   :: fluch15, fluch16, fluch17, fluch18
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:)   :: fluch19, fluch20, fluch21, fluch22
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:)   :: fluch23, fluch24, fluch25
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:) :: proch1, proch2, proch3, proch4, proch5
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:) :: proch6, proch7, proch8, proch9, proch10
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:) :: proch11, proch12, proch13, proch14
# endif
# if defined key_c14b
!!
!!-----------------------------------------------------------------
!! Variables for the C14 model
!!-----------------------------------------------------------------
!!
      REAL, PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:) :: d14pro,d14res
# endif

CONTAINS

   INTEGER FUNCTION sms_planktom_alloc()
      !!-------------------------------------------------------------------
      !!                ***  ROUTINE sms_planktom_alloc  ***
      !!
      !! ** Purpose  :  allocate the PlankTOM SMS variables
      !!
      !!-------------------------------------------------------------------
      USE lib_mpp, ONLY : ctl_stop
      INTEGER :: ierr(11)          !  local variables

      ierr(:) = 0

      ! trn variable
      ALLOCATE( trn(jpi,jpj,jpk,jp_planktom),                                   STAT=ierr(1)  )

      ! chemistry of the CO2 cycle
      ALLOCATE( akb3(A2D(0),jpk)  , ak13(A2D(0),jpk), ak23(A2D(0),jpk)   ,                    &
             &  aksara(A2D(0),jpk), aksp(A2D(0),jpk), co3(A2D(0),jpk)    ,                    &
             &  hi(A2D(0),jpk)    ,                                                           &
             &  borat(A2D(0),jpk) , hco3(A2D(0),jpk), h2co3(A2D(0))      ,                    &
             &  akw3(A2D(0),jpk)  , chemc(A2D(0),6) , discarb(A2D(0),jpk),      STAT=ierr(2)  )

# if defined key_trc_piic
      ! pre-industrial inorganic carbon variables
      ALLOCATE( pihi(A2D(0),jpk), pih2co3(A2D(0)),                              STAT=ierr(3)  )
# endif
      ! gas exchange
      ALLOCATE( kgwanin(A2D(0)),                                                STAT=ierr(4)  )

      ! biological parameters inherited from HAMOCC3
      ALLOCATE( fld(A2D(0))        , flu(A2D(0))       , flu16(A2D(0))     ,                  &
             &  zkgco2(A2D(0))     , zkgo2(A2D(0))     ,                                      &
             &  dpco2(A2D(0))      , pco2(A2D(0))      , cflx(A2D(0))      ,                  &
             &  prcaca(A2D(0),jpk) , proara(A2D(0),jpk),                                      &
             &  prorca3(A2D(0),jpk),                                                          &
             &  losara(A2D(0),jpk) , loscal(A2D(0),jpk), losfor(A2D(0),jpk),                  &
             &  denitr(A2D(0),jpk) , dust(A2D(0))      , dustmo(A2D(0),12) ,                  &
             &  mdept(A2D(0))      , tgfunc(A2D(0),jpk,jpbac:jpdia+jppft-1) ,                 &
             &  depdic(A2D(0),jpk) , depdoc(A2D(0),jpk), deppoc(A2D(0),jpk),                  &
             &  depnit(A2D(0),jpk) , deppo4(A2D(0),jpk), depsil(A2D(0),jpk),                  &
             &  depfer(A2D(0),jpk) , atmdin(A2D(0),jpk),                        STAT=ierr(5)  )

      ! biological parameters inherited from PISCES
      ALLOCATE( snkgoc(A2D(0),jpk) , snkcal(A2D(0),jpk)  , delo2(A2D(0),jpk) ,                &
             &  snkara(A2D(0),jpk) , snkpoc(A2D(0),jpk)  ,                                    &
             &  snkgon(A2D(0),jpk) , snkhoc(A2D(0),jpk)  , snksfe(A2D(0),jpk),                &
             &  snkbfe(A2D(0),jpk) , snkufe(A2D(0),jpk)  , snkdsi(A2D(0),jpk),                &
             &  xagg(A2D(0),jpk)   , xaggfe(A2D(0),jpk)  ,                                    &
             &  xaggdoc(A2D(0),jpk), bactge(A2D(0),jpk)  ,                                    &
             &  xscave(A2D(0),jpk) , remdoc(A2D(0),jpk)  ,                                    &
             &  rempoc(A2D(0),jpk) , remgoc(A2D(0),jpk)  , remgon(A2D(0),jpk),                &
             &  remhoc(A2D(0),jpk) , remufe(A2D(0),jpk)  ,                                    &
             &  remsfe(A2D(0),jpk) , rembfe(A2D(0),jpk)  ,                                    &
             &  remdsi(A2D(0),jpk) , xaggdoc2(A2D(0),jpk),                      STAT=ierr(6)  )

      ! biological parameters specific to PlankTOM
      ALLOCATE( snkmax(jpk)                 , grafer(A2D(0),jpk,jpzft)  ,                     &
             &  grazoc(A2D(0),jpk,jpzft)   , grazof(A2D(0),jpk,jpzft)  ,                      &
             &  grapoc(A2D(0),jpk,jpzft)   , grarem(A2D(0),jpk,jpzft)  ,                      &
             &  losbsi(A2D(0),jpk)         , irondep(A2D(0),jpk)       , sidep(A2D(0),jpk) ,  &
             &  mgezoo(A2D(0),jpk,jpzft)   , reszoo(A2D(0),jpk,jpzft)  , resbac(A2D(0),jpk),  &
             &  torcru(A2D(0),jpk)         , torgel(A2D(0),jpk),                              &
             &  rbafer(A2D(0),jpk)         , ubafer(A2D(0),jpk),                              &
             &  lim2mmfe(A2D(0),jpk,jppft) ,                                                  &
             &  lim3fe(A2D(0),jpk,jppft)   ,                                                  &
             &  lim4po4(A2D(0),jpk,jppft)  ,                                                  &
             &  lim5si(A2D(0),jpk,jppft)   ,                                                  &
             &  lim6din(A2D(0),jpk,jppft)  ,                                                  &
             &  lim8light(A2D(0),jpk,jppft),                                                  &
             &  xlimbac(A2D(0),jpk)        , volumt(A2D(0),jpk)        ,                      &
             &  grazing(A2D(0),jpk,5)      ,                                                  &
             &  prodt(A2D(0),jpk)          , ppint(A2D(0))             , ppt(A2D(0),jpk)   ,  &
             &  pptdoc(A2D(0),jpk)         , trophic(A2D(0),jpk,3)     ,                      &
             &  tchl(A2D(0),jpk)           , out2d(A2D(0))             , out3d(A2D(0),jpk) ,  &
             &  dyphy(A2D(0),jpk)          , eliblu(A2D(0),jpk)        , elired(A2D(0),jpk),  &
             &  ligfer(jpj,jpk)             , zstre1(A2D(0),jpk)       , xvsink(A2D(0),jpk),  &
             &  trnsed(A2D(0),jpdsi:jphoc) , remsed(A2D(0),jpdsi:jphoc),                      &
             &  obstempmo(A2D(0),jpk,12)   , obssalmo(A2D(0),jpk,12)   ,                      &
             &  tsnbio(A2D(0),jpk,2)       , tsnche(A2D(0),jpk,2)      ,                      &
             &  obstemp(A2D(0),jpk)        , obssal(A2D(0),jpk)        ,                      &
             &  icecru(A2D(0))             , trncru(A2D(0))            , rcoast(A2D(0))    ,  &
             &  zkgcfc11(A2D(0))           , fluc11(A2D(0))            ,                      &
             &  grazoo(A2D(0),jpk,jpzft,jppoc:jpdia+jppft-1),                                 &
             &  docphy(A2D(0),jpk,jpdia:jpdia+jppft-1)      ,                                 &
             &  prophy(A2D(0),jpk,jpdia:jpdia+jppft-1,3)    ,                                 &
             &  resphy(A2D(0),jpk,jpdia:jpdia+jppft-1,3)    ,                                 &
             &  stofoo(A2D(0),jpk,jppoc:jpdia+jppft-1,3)    ,                                 &
             &  dinpft(A2D(0),jpk,jpdia:jpdia+jppft-1)      ,                                 &
             &  xlimpft(A2D(0),jpk,jpdia:jpdia+jppft-1)     ,                   STAT=ierr(7)  )

# if defined key_trc_dms
      ! variables for the DMS model
      ALLOCATE( fludms(A2D(0))    , zkgdms(A2D(0))    ,                                       &
             &  prodms(A2D(0),jpk), prodmd(A2D(0),jpk),                                       &
             &  degdms(A2D(0),jpk), degdmd(A2D(0),jpk),                                       &
             &  dmddms(A2D(0),jpk), dmspp(A2D(0),jpk) ,                                       &
             &  rphdmd(A2D(0),jpk,jpdia:jpdia+jppft-1) ,                        STAT=ierr(8)  )
# endif
# if defined key_trc_n20
      ! variables for the N2O model
      ALLOCATE( zkgn2o(A2D(0))     , flun2s(A2D(0))     , dpn2s(A2D(0))      ,  STAT=ierr(9)  )
# endif
# if defined key_trc_ch4
      ! variables for the CH4 model
      ALLOCATE( zkgch4(A2D(0))     , fluch1(A2D(0))     , fluch2(A2D(0))     ,                &
             &  fluch3(A2D(0))     , fluch4(A2D(0))     , fluch5(A2D(0))     ,                &
             &  fluch6(A2D(0))     , fluch7(A2D(0))     , fluch8(A2D(0))     ,                &
             &  fluch9(A2D(0))     , fluch10(A2D(0))    ,                                     &
             &  fluch11(A2D(0))    , fluch12(A2D(0))    , fluch13(A2D(0))    ,                &
             &  fluch14(A2D(0))    , fluch15(A2D(0))    ,                                     &
             &  fluch16(A2D(0))    , fluch17(A2D(0))    , fluch18(A2D(0))    ,                &
             &  fluch19(A2D(0))    , fluch20(A2D(0))    ,                                     &
             &  fluch21(A2D(0))    , fluch22(A2D(0))    , fluch23(A2D(0))    ,                &
             &  fluch24(A2D(0))    , fluch25(A2D(0))    ,                                     &
             &  dpch4(A2D(0))      , proch1(A2D(0),jpk) , proch2(A2D(0),jpk) ,                &
             &  proch3(A2D(0),jpk) , proch4(A2D(0),jpk) ,                                     &
             &  proch5(A2D(0),jpk) , proch6(A2D(0),jpk) , proch7(A2D(0),jpk) ,                &
             &  proch8(A2D(0),jpk) , proch9(A2D(0),jpk) ,                                     &
             &  proch10(A2D(0),jpk), proch11(A2D(0),jpk), proch12(A2D(0),jpk),                &
             &  proch13(A2D(0),jpk), proch14(A2D(0),jpk),                       STAT=ierr(10) )
# endif
# if defined key_c14b
      ! variables for the C14 model
      ALLOCATE( d14pro(A2D(0),jpk), d14res(A2D(0),jpk),                         STAT=ierr(11) )
# endif
      sms_planktom_alloc = MAXVAL( ierr )

      IF( sms_planktom_alloc /= 0 )  CALL ctl_stop('STOP', 'sms_planktom_alloc : &
        & failed to allocate arrays')
   END FUNCTION sms_planktom_alloc
#endif
   !!======================================================================
END MODULE sms_planktom
