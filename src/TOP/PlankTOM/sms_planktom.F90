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
      ALLOCATE( trn(jpi,jpj,jpk,jp_planktom),                                      STAT=ierr(1)  )

      ! chemistry of the CO2 cycle
      ALLOCATE( akb3(jpi,jpj,jpk)  , ak13(jpi,jpj,jpk), ak23(jpi,jpj,jpk)   ,                    &
             &  aksara(jpi,jpj,jpk), aksp(jpi,jpj,jpk), co3(jpi,jpj,jpk)    ,                    &
             &  hi(jpi,jpj,jpk)    ,                                                             &
             &  borat(jpi,jpj,jpk) , hco3(jpi,jpj,jpk), h2co3(jpi,jpj)      ,                    &
             &  akw3(jpi,jpj,jpk)  , chemc(jpi,jpj,6) , discarb(jpi,jpj,jpk),      STAT=ierr(2)  )

# if defined key_trc_piic
      ! pre-industrial inorganic carbon variables
      ALLOCATE( pihi(jpi,jpj,jpk), pih2co3(jpi,jpj),                               STAT=ierr(3)  )
# endif
      ! gas exchange
      ALLOCATE( kgwanin(jpi,jpj),                                                  STAT=ierr(4)  )

      ! biological parameters inherited from HAMOCC3
      ALLOCATE( fld(jpi,jpj)        , flu(jpi,jpj)       , flu16(jpi,jpj)     ,                  &
             &  zkgco2(jpi,jpj)     , zkgo2(jpi,jpj)     ,                                       &
             &  dpco2(jpi,jpj)      , pco2(jpi,jpj)      , cflx(jpi,jpj)      ,                  &
             &  prcaca(jpi,jpj,jpk) , proara(jpi,jpj,jpk),                                       &
             &  prorca3(jpi,jpj,jpk),                                                            &
             &  losara(jpi,jpj,jpk) , loscal(jpi,jpj,jpk), losfor(jpi,jpj,jpk),                  &
             &  denitr(jpi,jpj,jpk) , dust(jpi,jpj)      , dustmo(jpi,jpj,12) ,                  &
             &  mdept(jpi,jpj)      , tgfunc(jpi,jpj,jpk,jpbac:jpdia+jppft-1) ,                  &
             &  depdic(jpi,jpj,jpk) , depdoc(jpi,jpj,jpk), deppoc(jpi,jpj,jpk),                  &
             &  depnit(jpi,jpj,jpk) , deppo4(jpi,jpj,jpk), depsil(jpi,jpj,jpk),                  &
             &  depfer(jpi,jpj,jpk) , atmdin(jpi,jpj,jpk),                         STAT=ierr(5)  )

      ! biological parameters inherited from PISCES
      ALLOCATE( snkgoc(jpi,jpj,jpk) , snkcal(jpi,jpj,jpk)  , delo2(jpi,jpj,jpk) ,                &
             &  snkara(jpi,jpj,jpk) , snkpoc(jpi,jpj,jpk)  ,                                     &
             &  snkgon(jpi,jpj,jpk) , snkhoc(jpi,jpj,jpk)  , snksfe(jpi,jpj,jpk),                &
             &  snkbfe(jpi,jpj,jpk) , snkufe(jpi,jpj,jpk)  , snkdsi(jpi,jpj,jpk),                &
             &  xagg(jpi,jpj,jpk)   , xaggfe(jpi,jpj,jpk)  ,                                     &
             &  xaggdoc(jpi,jpj,jpk), bactge(jpi,jpj,jpk)  ,                                     &
             &  xscave(jpi,jpj,jpk) , remdoc(jpi,jpj,jpk)  ,                                     &
             &  rempoc(jpi,jpj,jpk) , remgoc(jpi,jpj,jpk)  , remgon(jpi,jpj,jpk),                &
             &  remhoc(jpi,jpj,jpk) , remufe(jpi,jpj,jpk)  ,                                     &
             &  remsfe(jpi,jpj,jpk) , rembfe(jpi,jpj,jpk)  ,                                     &
             &  remdsi(jpi,jpj,jpk) , xaggdoc2(jpi,jpj,jpk),                       STAT=ierr(6)  )

      ! biological parameters specific to PlankTOM
      ALLOCATE( snkmax(jpk)                 , grafer(jpi,jpj,jpk,jpzft)  ,                       &
             &  grazoc(jpi,jpj,jpk,jpzft)   , grazof(jpi,jpj,jpk,jpzft)  ,                       &
             &  grapoc(jpi,jpj,jpk,jpzft)   , grarem(jpi,jpj,jpk,jpzft)  ,                       &
             &  losbsi(jpi,jpj,jpk)         , irondep(jpi,jpj,jpk)       , sidep(jpi,jpj,jpk) ,  &
             &  mgezoo(jpi,jpj,jpk,jpzft)   , reszoo(jpi,jpj,jpk,jpzft)  , resbac(jpi,jpj,jpk),  &
             &  torcru(jpi,jpj,jpk)         , torgel(jpi,jpj,jpk),                               &
             &  rbafer(jpi,jpj,jpk)         , ubafer(jpi,jpj,jpk),                               &
             &  lim2mmfe(jpi,jpj,jpk,jppft) ,                                                    &
             &  lim3fe(jpi,jpj,jpk,jppft)   ,                                                    &
             &  lim4po4(jpi,jpj,jpk,jppft)  ,                                                    &
             &  lim5si(jpi,jpj,jpk,jppft)   ,                                                    &
             &  lim6din(jpi,jpj,jpk,jppft)  ,                                                    &
             &  lim8light(jpi,jpj,jpk,jppft),                                                    &
             &  xlimbac(jpi,jpj,jpk)        , volumt(jpi,jpj,jpk)        ,                       &
             &  grazing(jpi,jpj,jpk,5)      ,                                                    &
             &  prodt(jpi,jpj,jpk)          , ppint(jpi,jpj)             , ppt(jpi,jpj,jpk)   ,  &
             &  pptdoc(jpi,jpj,jpk)         , trophic(jpi,jpj,jpk,3)     ,                       &
             &  tchl(jpi,jpj,jpk)           , out2d(jpi,jpj)             , out3d(jpi,jpj,jpk) ,  &
             &  dyphy(jpi,jpj,jpk)          , eliblu(jpi,jpj,jpk)        , elired(jpi,jpj,jpk),  &
             &  ligfer(jpj,jpk)             , zstre1(jpi,jpj,jpk)        , xvsink(jpi,jpj,jpk),  &
             &  trnsed(jpi,jpj,jpdsi:jphoc) , remsed(jpi,jpj,jpdsi:jphoc),                       &
             &  obstempmo(jpi,jpj,jpk,12)   , obssalmo(jpi,jpj,jpk,12)   ,                       &
             &  tsnbio(jpi,jpj,jpk,2)       , tsnche(jpi,jpj,jpk,2)      ,                       &
             &  obstemp(jpi,jpj,jpk)        , obssal(jpi,jpj,jpk)        ,                       &
             &  icecru(jpi,jpj)             , trncru(jpi,jpj)            , rcoast(jpi,jpj)    ,  &
             &  zkgcfc11(jpi,jpj)           , fluc11(jpi,jpj)            ,                       &
             &  grazoo(jpi,jpj,jpk,jpzft,jppoc:jpdia+jppft-1),                                   &
             &  docphy(jpi,jpj,jpk,jpdia:jpdia+jppft-1)      ,                                   &
             &  prophy(jpi,jpj,jpk,jpdia:jpdia+jppft-1,3)    ,                                   &
             &  resphy(jpi,jpj,jpk,jpdia:jpdia+jppft-1,3)    ,                                   &
             &  stofoo(jpi,jpj,jpk,jppoc:jpdia+jppft-1,3)    ,                                   &
             &  dinpft(jpi,jpj,jpk,jpdia:jpdia+jppft-1)      ,                                   &
             &  xlimpft(jpi,jpj,jpk,jpdia:jpdia+jppft-1)     ,                     STAT=ierr(7)  )

# if defined key_trc_dms
      ! variables for the DMS model
      ALLOCATE( fludms(jpi,jpj)    , zkgdms(jpi,jpj)    ,                                        &
             &  prodms(jpi,jpj,jpk), prodmd(jpi,jpj,jpk),                                        &
             &  degdms(jpi,jpj,jpk), degdmd(jpi,jpj,jpk),                                        &
             &  dmddms(jpi,jpj,jpk), dmspp(jpi,jpj,jpk) ,                                        &
             &  rphdmd(jpi,jpj,jpk,jpdia:jpdia+jppft-1) ,                          STAT=ierr(8)  )
# endif
# if defined key_trc_n20
      ! variables for the N2O model
      ALLOCATE( zkgn2o(jpi,jpj)     , flun2s(jpi,jpj)     , dpn2s(jpi,jpj)      ,  STAT=ierr(9)  )
# endif
# if defined key_trc_ch4
      ! variables for the CH4 model
      ALLOCATE( zkgch4(jpi,jpj)     , fluch1(jpi,jpj)     , fluch2(jpi,jpj)     ,                &
             &  fluch3(jpi,jpj)     , fluch4(jpi,jpj)     , fluch5(jpi,jpj)     ,                &
             &  fluch6(jpi,jpj)     , fluch7(jpi,jpj)     , fluch8(jpi,jpj)     ,                &
             &  fluch9(jpi,jpj)     , fluch10(jpi,jpj)    ,                                      &
             &  fluch11(jpi,jpj)    , fluch12(jpi,jpj)    , fluch13(jpi,jpj)    ,                &
             &  fluch14(jpi,jpj)    , fluch15(jpi,jpj)    ,                                      &
             &  fluch16(jpi,jpj)    , fluch17(jpi,jpj)    , fluch18(jpi,jpj)    ,                &
             &  fluch19(jpi,jpj)    , fluch20(jpi,jpj)    ,                                      &
             &  fluch21(jpi,jpj)    , fluch22(jpi,jpj)    , fluch23(jpi,jpj)    ,                &
             &  fluch24(jpi,jpj)    , fluch25(jpi,jpj)    ,                                      &
             &  dpch4(jpi,jpj)      , proch1(jpi,jpj,jpk) , proch2(jpi,jpj,jpk) ,                &
             &  proch3(jpi,jpj,jpk) , proch4(jpi,jpj,jpk) ,                                      &
             &  proch5(jpi,jpj,jpk) , proch6(jpi,jpj,jpk) , proch7(jpi,jpj,jpk) ,                &
             &  proch8(jpi,jpj,jpk) , proch9(jpi,jpj,jpk) ,                                      &
             &  proch10(jpi,jpj,jpk), proch11(jpi,jpj,jpk), proch12(jpi,jpj,jpk),                &
             &  proch13(jpi,jpj,jpk), proch14(jpi,jpj,jpk),                        STAT=ierr(10) )
# endif
# if defined key_c14b
      ! variables for the C14 model
      ALLOCATE( d14pro(jpi,jpj,jpk), d14res(jpi,jpj,jpk),                          STAT=ierr(11) )
# endif
      sms_planktom_alloc = MAXVAL( ierr )

      IF( sms_planktom_alloc /= 0 )  CALL ctl_stop('STOP', 'sms_planktom_alloc : &
        & failed to allocate arrays')
   END FUNCTION sms_planktom_alloc
#endif
   !!======================================================================
END MODULE sms_planktom
