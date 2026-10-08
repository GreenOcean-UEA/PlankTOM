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
  !!   'key_trc_n2o'   :  calculates N2O fluxes
  !!   'key_trc_ch4'   :  calculates CH4 fluxes
  !!   'key_trc_dms'   :  includes the DMS cycles and fluxes
  !!   'key_trc_piic'  :  addtional tracer with pre-industrical DIC
  !!
  !!----------------------------------------------------------------------
  !!
  !!   Purpose     :  declare and allocate PlankTOM source minus sink (sms) variables
  !!
  !!   References  :  PlankTOM12 manual, Buitenhuis et al. (2025)
  !!                  https://zenodo.org/records/17909807
  !!
  !!----------------------------------------------------------------------
  !
  ! parameters and commons
  use par_kind, only: wp
  USE par_oce, only: jpi, jpj, jpk, Nis0, Nie0, Njs0, Nje0         !  ocean parameters
  USE par_trc, only: jptra         !  tracer parameters
  USE par_planktom, only: jp_planktom, jpdia, jppft, jpfmx, jpbac, jpzft, jppoc, jphoc, jpdsi

  implicit none(type, external)
  private
  !
#  include "do_loop_substitute.h90"
  !
  !!----------------------------------------------------------------------
  !! Variables for chemistry of the CO2 cycle
  !!----------------------------------------------------------------------
  !!
  real(wp), PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:) :: akb3, ak13, ak23
  real(wp), PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:) :: aksara, aksp, co3, hi
# if defined key_trc_piic
  real(wp), PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:) :: pihi
  real(wp), PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:)   :: pih2co3
# endif
  real(wp), PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:) :: borat, hco3
  real(wp), PUBLIC, SAVE                                :: atcox
  real(wp), PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:)   :: h2co3
  real(wp), PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:) :: akw3, chemc, discarb
  !
  real(wp), PUBLIC, SAVE                                :: akcc1, akcc2, akcc3, akcc4
  real(wp), PUBLIC, SAVE                                :: arafra, calfra, aracal
  real(wp), PUBLIC, SAVE                                :: devk1, devk2, devkb
  real(wp), PUBLIC, SAVE                                :: devk1t, devk2t, devkbt, devkst, devks
  real(wp), PUBLIC, SAVE                                :: bor1, bor2
  real(wp), PUBLIC, SAVE                                :: c00, c01, c02, c03, c04, c05, c10, c11
  real(wp), PUBLIC, SAVE                                :: c12, c13, c14, c15, c16, c17, c20, c21
  real(wp), PUBLIC, SAVE                                :: c22, c23, c24, c25, c26, c27, cb0, cb1
  real(wp), PUBLIC, SAVE                                :: cb2, cb3, cb4, cb5, cb6, cb7, cb8, cb9
  real(wp), PUBLIC, SAVE                                :: cb10, cb11, cw0, cw1, cw2, cw3, cw4, cw5
  real(wp), PUBLIC, SAVE                                :: cw6, ox0, ox1, ox2, ox3, ox4
  real(wp), PUBLIC, SAVE                                :: cek0, ckb, ck1, ck2, ckw, ak1, ak2, ak0
  real(wp), PUBLIC, SAVE                                :: bor, aksp0, ah
  real(wp), PUBLIC, SAVE                                :: smicr, thousi, perc, third
  real(wp), PUBLIC, SAVE                                :: salchl, temzer, rgas, oxyco, ox5
  real(wp), PUBLIC, SAVE                                :: oxy, rrr
  real(wp), PUBLIC, SAVE                                :: qtt
  real(wp), PUBLIC, SAVE                                :: cpexp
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
  real(wp), PUBLIC, SAVE        :: rfact, rfactr, xtvit, rjjss, raajj, raass, rmoss
  !!
  !!----------------------------------------------------------------------
  !! Gas exchange variables
  !!----------------------------------------------------------------------
  !!
  real(wp), PUBLIC, SAVE                                :: qcumul(jp_planktom)
  real(wp), PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:)   :: kgwanin
  !!
  !!----------------------------------------------------------------------
  !! Atmospheric CO2 data variables
  !!----------------------------------------------------------------------
  !!
  INTEGER, PUBLIC, PARAMETER        :: nmaxrec=5000
  INTEGER, PUBLIC, SAVE             :: nutatm
  real(wp), PUBLIC, SAVE                ::   pco2at, pn2oat, pch4at
  real(wp), PUBLIC, SAVE :: sipco2(nmaxrec)
  real(wp), PUBLIC, SAVE :: yrco2(nmaxrec)
  integer, public, parameter :: cfc_records = 336
  integer, public, parameter :: cfc_species = 3  !sipcfc stores data for CFC11, CFC12, and CCl14
  integer, public, parameter :: cfc_hemispheres = 2  !Data is split into north and south hemispheres
  real(wp), PUBLIC :: yrcfc(num_cfc_rec), sipcfc(cfc_records, cfc_species, cfc_hemispheres)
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
  real(wp), PUBLIC, SAVE        :: rn_ag1poc, rn_ag2poc, rn_ag3poc, rn_ag4poc, rn_ag5doc, rn_ag6doc
  real(wp), PUBLIC, SAVE        :: rn_ag7doc, rn_sisgoc, rn_siegoc, rn_snkhoc, rn_snkpoc, rn_snkmax
  !
  ! river fluxes
  real(wp), PUBLIC, SAVE        :: rn_rivdic, rn_rivdoc, rn_rivfer, rn_rivnit
  real(wp), PUBLIC, SAVE        :: rn_rivpo4, rn_rivpoc, rn_rivsil
  !
  ! iron parameters
  real(wp), PUBLIC, SAVE        :: rn_fersol, rn_silsol, rn_sedfer, rn_scofer, rn_scmfer
  real(wp), PUBLIC, SAVE        :: rn_ligdpn, rn_ligdps, rn_ligfrn, rn_liglat, rn_ligfrs
  !
  ! biological parameters for preferences
  INTEGER, PUBLIC, SAVE     :: jpfoo
  real(wp), PUBLIC, SAVE        :: rn_bmsdet(4)
  real(wp), PUBLIC, SAVE        :: rn_gbadoc, rn_gbapoc, rn_gbagoc, rn_gbagon, rn_gbahoc
  real(wp), PUBLIC, SAVE        :: gbadoc, gbapoc, gbagoc, gbagon, gbahoc
  real(wp), PUBLIC, SAVE        :: rn_readsi, rn_remdsi, rn_retdsi
  real(wp), PUBLIC, SAVE        :: rn_bmspft(jppoc:jpdia+jppft-1)
  real(wp), PUBLIC, SAVE        :: rn_prfzoo(jpzft,jppoc:jpdia+jppft-1)
  real(wp), PUBLIC, SAVE        :: prfzoo(jpzft,jppoc:jpdia+jppft-1)
  !
  ! biological parameters for heterotrophs
  INTEGER, PUBLIC, SAVE     ::  nn_gonmin, nn_gonmax, nn_morsqu, ngochoc
  INTEGER, PUBLIC, SAVE :: nn_sizzoo(jpzft)
  real(wp), PUBLIC, SAVE        :: rn_ggebac, rn_ggtbac
  real(wp), PUBLIC, SAVE :: rn_ggezoo(jpzft)
  real(wp), PUBLIC, SAVE        :: rn_sigzoo(jpzft)
  real(wp), PUBLIC, SAVE        :: rn_unazoo(jpzft)
  real(wp), PUBLIC, SAVE        :: rn_gramin
  real(wp), PUBLIC, SAVE :: rn_grkzoo(jpzft)
  real(wp), PUBLIC, SAVE :: rn_grazoo(jpzft)
  real(wp), PUBLIC, SAVE        :: rn_grabac
  real(wp), PUBLIC, SAVE        :: rn_kmobac, rn_kmfbac, rn_kmpbac, rn_denno3
  real(wp), PUBLIC, SAVE        :: rn_morcru, rn_motcru, rn_mokcru
  real(wp), PUBLIC, SAVE        :: rn_morgel, rn_mosgel, rn_motgel, rn_mokgel
  real(wp), PUBLIC, SAVE        :: rn_resbac
  real(wp), PUBLIC, SAVE :: rn_reszoo(jpzft)
  real(wp), PUBLIC, SAVE        :: rn_retbac
  real(wp), PUBLIC, SAVE :: rn_retzoo(jpzft)
  real(wp), PUBLIC, SAVE        :: rn_icecru
  !
  ! parameters for zooplankton calcifiers
  real(wp), PUBLIC, SAVE        :: rn_forcal, rn_lysara, rn_pteara
  !
  ! biological parameters for phytoplankton
  real(wp), PUBLIC, SAVE        :: rn_bsidia, rn_coccal, rn_disara, rn_discal, rn_disfor
  real(wp), PUBLIC, SAVE        :: rn_ferbsi, rn_kmsbsi, rn_lyoco3, rn_lyscal, rn_munfix
  real(wp), PUBLIC, SAVE        :: rn_rembac,rn_silbsi,rn_sildia
  real(wp), PUBLIC, SAVE        :: rn_resphy(jpdia:jpdia+jppft-1)

  real(wp), PUBLIC, SAVE        :: rn_docphy(jpdia:jpdia+jppft-1)
  real(wp), PUBLIC, SAVE        :: rn_domphy(jpdia:jpdia+jppft-1)
  real(wp), PUBLIC, SAVE        :: rn_kmnphy(jpdia:jpdia+jppft-1)
  real(wp), PUBLIC, SAVE        :: rn_kmpphy(jpdia:jpdia+jppft-1)
  real(wp), PUBLIC, SAVE        :: rn_mumpft(jpdia:jpdia+jppft-1)
  real(wp), PUBLIC, SAVE        :: pcmax(jpdia:jpdia+jppft-1)
  !
  ! temperature-dependence for all PFTs
  real(wp), PUBLIC, SAVE        :: rn_mutpft(jpbac:jpdia+jppft-1)
  real(wp), PUBLIC, SAVE        :: rn_mudpft(jpbac:jpdia+jppft-1)
  !
  ! parameters for the Fe-light model
  real(wp), PUBLIC, SAVE        :: rn_kmfphy(jpdia:jpdia+jppft-1)
  real(wp), PUBLIC, SAVE        :: rn_rhfphy(jpdia:jpdia+jppft-1)
  real(wp), PUBLIC, SAVE        :: rn_qmaphy(jpdia:jpdia+jppft-1)
  real(wp), PUBLIC, SAVE        :: rn_qmiphy(jpdia:jpdia+jppft-1)
  real(wp), PUBLIC, SAVE        :: rn_qopphy(jpdia:jpdia+jppft-1)
  !
  ! other light parameters
  real(wp), PUBLIC, SAVE        :: rn_ekwgrn, rn_ekwred
  real(wp), PUBLIC, SAVE        :: rn_alpphy(jpdia:jpdia+jppft-1)
  real(wp), PUBLIC, SAVE        :: rn_kgrphy(jpdia:jpdia+jppft-1)
  real(wp), PUBLIC, SAVE        :: rn_krdphy(jpdia:jpdia+jppft-1)
  real(wp), PUBLIC, SAVE        :: rn_thmphy(jpdia:jpdia+jppft-1)
# if defined key_trc_dms
  !
  ! parameters for the DMS model
  real(wp), PUBLIC, SAVE        :: rn_dmsyld, rn_etomax
  real(wp), PUBLIC, SAVE        :: rn_rdddms
  real(wp), PUBLIC, SAVE        :: rn_xcldmd, rn_xpodms
  real(wp), PUBLIC, SAVE        :: rn_xkdms, rn_xkdmd
  real(wp), PUBLIC, SAVE        :: rn_assdms(jpzft)
  real(wp), PUBLIC, SAVE        :: rn_rphdmd(jpdia:jpdia+jppft-1)
  real(wp), PUBLIC, SAVE        :: rn_xpldmd(jpdia:jpdia+jppft-1)
# endif
# if defined key_trc_n2o
  !
  ! parameters for the N2O model
  INTEGER, PUBLIC, SAVE     :: nn_deun2s
  real(wp), PUBLIC, SAVE        :: rn_aoun2s, rn_betn2s, rn_decn2s, rn_omxn2s
  real(wp), PUBLIC, SAVE        :: sipn2o(nmaxrec)
# endif
# if defined key_trc_ch4
  real(wp), PUBLIC, SAVE        :: sipch4(nmaxrec)
  real(wp), PUBLIC, SAVE        :: rn_proch1, rn_proch2, rn_proch3, rn_proch4, rn_proch5
  real(wp), PUBLIC, SAVE        :: rn_botch1, rn_botch2, rn_botch3, rn_botch4, rn_botch5
  real(wp), PUBLIC, SAVE        :: rn_conch1, rn_conch2, rn_conch3, rn_conch4, rn_conch5
  real(wp), PUBLIC, SAVE        :: rn_decch4
#  if ! defined key_trc_n2o
  real(wp), PUBLIC, SAVE        :: sipn2o(nmaxrec)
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
  real(wp), PUBLIC, SAVE                                  :: alknut, ratn2c, ratc2n, rato2c
  real(wp), PUBLIC, SAVE                                  :: calcon, plafr13, pdb, minfer
  real(wp), PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:)     :: fld, flu, flu16, zkgco2
  real(wp), PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:)     :: zkgo2, dpco2, pco2, cflx
  real(wp), PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:)   :: prcaca, proara, prorca3, denitr
  real(wp), PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:)   :: losara, loscal, losfor
  real(wp), PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:)     :: dust, mdept
  real(wp), PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:)   :: dustmo
  real(wp), PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:,:) :: tgfunc
  real(wp), PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:)   :: depdic, depdoc, deppoc
  real(wp), PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:)   :: depnit, deppo4, depsil
  real(wp), PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:)   :: depfer
  real(wp), PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:)   :: atmdin
  integer, public, parameter :: num_corrected_tracers = 7
  real(wp), PUBLIC, SAVE :: extinp(num_corrected_tracers), sedcor(num_corrected_tracers)
  !!
  !!----------------------------------------------------------------------
  !! Biological parameters inherited from PISCES
  !!----------------------------------------------------------------------
  !!
  real(wp), PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:) :: bactge, delo2
  real(wp), PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:) :: snkara, snkbfe, snkcal
  real(wp), PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:) :: snkdsi, snkgoc, snkgon, snkhoc
  real(wp), PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:) :: snkpoc, snksfe, snkufe
  real(wp), PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:) :: xagg, xaggfe
  real(wp), PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:) :: xaggdoc
  real(wp), PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:) :: xscave, remdoc
  real(wp), PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:) :: rempoc, remgoc, remgon, remhoc
  real(wp), PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:) :: remsfe, rembfe, remufe
  real(wp), PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:) :: remdsi, xaggdoc2
  !!
  !!----------------------------------------------------------------------
  !! Biological parameters specific to PlankTOM
  !!----------------------------------------------------------------------
  !!
  INTEGER, PUBLIC, SAVE                                 :: nn_biodts
  real(wp), PUBLIC, SAVE                                    :: dnsmin, ferat3
  real(wp), PUBLIC, SAVE :: grizoo(2,jpfmx)
  real(wp), PUBLIC, SAVE                                    :: ncf_fill, moworg, mowco3, mwsio2
  real(wp), PUBLIC, SAVE                                    :: rhoorg, rhoco3, rhsio2
  !
  real(wp), PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:)         :: snkmax
  real(wp), PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:,:,:) :: grazoo
  real(wp), PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:,:)   :: grazoc, grazof
  real(wp), PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:,:)   :: grapoc, grarem, grafer
  real(wp), PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:)     :: losbsi
  real(wp), PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:)     :: irondep, sidep
  real(wp), PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:,:)   :: mgezoo
  real(wp), PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:,:)   :: docphy
  real(wp), PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:,:,:) :: prophy
  real(wp), PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:,:,:) :: resphy
  real(wp), PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:)     :: resbac
  real(wp), PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:,:,:) :: stofoo
  real(wp), PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:,:)   :: reszoo
  real(wp), PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:)     :: torcru, torgel
  real(wp), PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:)     :: rbafer, ubafer
  real(wp), PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:,:)   :: dinpft
  real(wp), PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:)     :: xlimbac
  real(wp), PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:)     :: volumt
  real(wp), PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:)       :: icecru, trncru, rcoast
  real(wp), PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:)     :: prodt, ppt, pptdoc
  real(wp), PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:)     :: tchl, out3d
  real(wp), PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:)     :: dyphy, eliblu, elired
  real(wp), PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:)     :: xvsink, zstre1
  real(wp), PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:,:)   :: grazing, trophic
  real(wp), PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:)       :: out2d, ppint
  real(wp), PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:,:)   :: xlimpft
  real(wp), PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:)       :: ligfer
  real(wp), PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:)     :: trnsed, remsed
  real(wp), PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:,:)   :: lim2mmfe, lim3fe
  real(wp), PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:,:)   :: lim4po4, lim5si
  real(wp), PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:,:)   :: lim6din, lim8light
  real(wp), PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:,:)   :: obstempmo, obssalmo
  real(wp), PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:,:)   :: tsnbio, tsnche
  real(wp), PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:)     :: obstemp, obssal
  real(wp), PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:)       :: zkgcfc11, fluc11
# if defined key_trc_dms
  !!
  !!-----------------------------------------------------------------
  !! Variables for the prognostic DMS model of Vogt et al. JGR (2010)
  !!-----------------------------------------------------------------
  !!
  real(wp), PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:)     :: fludms, zkgdms
  real(wp), PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:)   :: prodms, prodmd
  real(wp), PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:)   :: degdms, degdmd
  real(wp), PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:)   :: dmddms
  real(wp), PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:)   :: dmspp
  real(wp), PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:,:) :: rphdmd
  real(wp), PUBLIC, SAVE                                  :: dms_snkcount, dmd_snkcount
# endif
# if defined key_trc_n2o
  !!
  !!-----------------------------------------------------------------
  !! Variables for the N2O model
  !!-----------------------------------------------------------------
  !!
  real(wp), PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:)     :: zkgn2o, flun2s, dpn2s
# endif
# if defined key_trc_ch4
  !!
  !!-----------------------------------------------------------------
  !! Variables for the CH4 model
  !!-----------------------------------------------------------------
  !!
  real(wp), PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:)   :: zkgch4, dpch4
  real(wp), PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:)   :: fluch1, fluch2, fluch3, fluch4, fluch5
  real(wp), PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:)   :: fluch6, fluch7, fluch8, fluch9, fluch10
  real(wp), PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:)   :: fluch11, fluch12, fluch13, fluch14
  real(wp), PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:)   :: fluch15, fluch16, fluch17, fluch18
  real(wp), PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:)   :: fluch19, fluch20, fluch21, fluch22
  real(wp), PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:)   :: fluch23, fluch24, fluch25
  real(wp), PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:) :: proch1, proch2, proch3, proch4, proch5
  real(wp), PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:) :: proch6, proch7, proch8, proch9, proch10
  real(wp), PUBLIC, SAVE, ALLOCATABLE, DIMENSION(:,:,:) :: proch11, proch12, proch13, proch14
# endif

  public :: sms_planktom_alloc

  CONTAINS
  subroutine handle_error(err, message)
    USE lib_mpp, ONLY : ctl_stop  !  distributed memory computing library
    integer, intent(in) :: err
    character, intent(in) :: message(:)

    if(err /= 0) call ctl_stop("STOP", message)

  end subroutine handle_error

  FUNCTION sms_planktom_alloc() result(alloc_error)
    !!-------------------------------------------------------------------
    !!                ***  ROUTINE sms_planktom_alloc  ***
    !!
    !! ** Purpose  :  allocate the PlankTOM SMS variables
    !!
    !!-------------------------------------------------------------------
    INTEGER :: aerr, alloc_error
    character(256) :: message
    alloc_error = 0

    ! tsnbio/che variables
    allocate(tsnbio(jpi,jpj,jpk,2), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(tsnche(jpi,jpj,jpk,2), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)


    ! chemistry of the CO2 cycle
    allocate(akb3(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(ak13(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(ak23(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(aksara(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(aksp(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(co3(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(hi(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(borat(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(hco3(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(h2co3(A2D(0)), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(akw3(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(chemc(A2D(0),6), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(discarb(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)


  # if defined key_trc_piic
    ! pre-industrial inorganic carbon variables
    allocate(pihi(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(pih2co3(A2D(0)), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

  # endif
    ! gas exchange
    allocate(kgwanin(A2D(0)), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    ! biological parameters inherited from HAMOCC3
    allocate(fld(A2D(0)), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(flu(A2D(0)), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(flu16(A2D(0)), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(zkgco2(A2D(0)), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(zkgo2(A2D(0)), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(dpco2(A2D(0)), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(pco2(A2D(0)), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(cflx(A2D(0)), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(prcaca(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(proara(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(prorca3(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(losara(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(loscal(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(losfor(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(denitr(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(dust(A2D(0)), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(dustmo(A2D(0),12), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(mdept(A2D(0)), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(tgfunc(A2D(0),jpk,jpbac:jpdia+jppft-1), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(depdic(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(depdoc(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(deppoc(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(depnit(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(deppo4(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(depsil(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(depfer(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(atmdin(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)


    ! biological parameters inherited from PISCES
    allocate(snkgoc(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(snkcal(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(delo2(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(snkara(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(snkpoc(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(snkgon(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(snkhoc(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(snksfe(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(snkbfe(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(snkufe(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(snkdsi(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(xagg(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(xaggfe(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(xaggdoc(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(bactge(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(xscave(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(remdoc(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(rempoc(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(remgoc(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(remgon(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(remhoc(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(remufe(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(remsfe(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(rembfe(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(remdsi(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(xaggdoc2(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)


    ! biological parameters specific to PlankTOM
    allocate(snkmax(jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(grafer(A2D(0),jpk,jpzft), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(grazoc(A2D(0),jpk,jpzft), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(grazof(A2D(0),jpk,jpzft), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(grapoc(A2D(0),jpk,jpzft), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(grarem(A2D(0),jpk,jpzft), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(losbsi(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(irondep(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(sidep(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(mgezoo(A2D(0),jpk,jpzft), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(reszoo(A2D(0),jpk,jpzft), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(resbac(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(torcru(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(torgel(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(rbafer(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(ubafer(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(lim2mmfe(A2D(0),jpk,jppft), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(lim3fe(A2D(0),jpk,jppft), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(lim4po4(A2D(0),jpk,jppft), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(lim5si(A2D(0),jpk,jppft), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(lim6din(A2D(0),jpk,jppft), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(lim8light(A2D(0),jpk,jppft), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(xlimbac(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(volumt(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(grazing(A2D(0),jpk,5), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(prodt(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(ppint(A2D(0)), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(ppt(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(pptdoc(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(trophic(A2D(0),jpk,3), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(tchl(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(out2d(A2D(0)), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(out3d(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(dyphy(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(eliblu(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(elired(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(ligfer(jpj,jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(zstre1(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(xvsink(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(trnsed(A2D(0),jpdsi:jphoc), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(remsed(A2D(0),jpdsi:jphoc), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(obstempmo(A2D(0),jpk,12), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(obssalmo(A2D(0),jpk,12), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(obstemp(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(obssal(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(icecru(A2D(0)), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(trncru(A2D(0)), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(rcoast(A2D(0)), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(zkgcfc11(A2D(0)), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(fluc11(A2D(0)), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(grazoo(A2D(0),jpk,jpzft,jppoc:jpdia+jppft-1), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(docphy(A2D(0),jpk,jpdia:jpdia+jppft-1), state=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(prophy(A2D(0),jpk,jpdia:jpdia+jppft-1,3), state=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(resphy(A2D(0),jpk,jpdia:jpdia+jppft-1,3), state=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(stofoo(A2D(0),jpk,jppoc:jpdia+jppft-1,3), state=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(dinpft(A2D(0),jpk,jpdia:jpdia+jppft-1), state=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(xlimpft(A2D(0),jpk,jpdia:jpdia+jppft-1), state=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)


  # if defined key_trc_dms
    ! variables for the DMS model
    allocate(fludms(A2D(0)), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(zkgdms(A2D(0)), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(prodms(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(prodmd(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(degdms(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(degdmd(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(dmddms(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(dmspp(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(rphdmd(A2D(0),jpk,jpdia:jpdia+jppft-1), state=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)


  # endif

  # if defined key_trc_n20
    ! variables for the N2O model
    allocate(zkgn2o(A2D(0)), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(flun2s(A2D(0)), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(dpn2s(A2D(0)), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)


  # endif

  # if defined key_trc_ch4
    ! variables for the CH4 model
    allocate(zkgch4(A2D(0)), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(fluch1(A2D(0)), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(fluch2(A2D(0)), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(fluch3(A2D(0)), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(fluch4(A2D(0)), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(fluch5(A2D(0)), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(fluch6(A2D(0)), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(fluch7(A2D(0)), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(fluch8(A2D(0)), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(fluch9(A2D(0)), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(fluch10(A2D(0)), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(fluch11(A2D(0)), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(fluch12(A2D(0)), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(fluch13(A2D(0)), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(fluch14(A2D(0)), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(fluch15(A2D(0)), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(fluch16(A2D(0)), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(fluch17(A2D(0)), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(fluch18(A2D(0)), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(fluch19(A2D(0)), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(fluch20(A2D(0)), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(fluch21(A2D(0)), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(fluch22(A2D(0)), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(fluch23(A2D(0)), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(fluch24(A2D(0)), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(fluch25(A2D(0)), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(dpch4(A2D(0)), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(proch1(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(proch2(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(proch3(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(proch4(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(proch5(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(proch6(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(proch7(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(proch8(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(proch9(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(proch10(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(proch11(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(proch12(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(proch13(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate(proch14(A2D(0),jpk), stat=aerr, errmsg=message)
    handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

# endif

    ! Return alloc_error to allow caller to handle the error

   end function sms_planktom_alloc
   !!======================================================================
end module sms_planktom
