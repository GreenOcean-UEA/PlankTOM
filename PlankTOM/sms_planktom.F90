module sms_planktom

  ! begin-doc
  ! Declares PlankTOM source minus sink (sms) variables
  !
  !----------------------------------------------------------------------
  !
  ! NEMO/TOP 5.0, NEMO Consortium (2024)
  ! Software governed by the CeCILL license (see ./LICENSE)
  !
  !----------------------------------------------------------------------
  !
  !   - `key_trc_n2o`   :  calculates N2O fluxes
  !   - `key_trc_ch4`   :  calculates CH4 fluxes
  !   - `key_trc_dms`   :  includes the DMS cycles and fluxes
  !   - `key_trc_piic`  :  addtional tracer with pre-industrical DIC
  !
  !----------------------------------------------------------------------
  !
  !   References  :
  !     - PlankTOM12 manual, Buitenhuis et al. (2025), https://zenodo.org/records/17909807
  !
  !----------------------------------------------------------------------
  ! end-doc

  ! parameters and commons
  use par_kind, only: wp
  use par_oce, only: jpi, jpj, jpk, Nis0, Nie0, Njs0, Nje0         !  ocean parameters
  use par_trc, only: jptra         !  tracer parameters
  use par_planktom, only: jp_planktom, jpdia, jppft, jpfmx, jpbac, jpzft, jppoc, jphoc, jpdsi

  implicit none(type, external)
  private
  !
#  include "do_loop_substitute.h90"
  !
  !!----------------------------------------------------------------------
  !! Variables for chemistry of the CO2 cycle
  !!----------------------------------------------------------------------
  !!
  real(wp), public, save, allocatable, dimension(:, :, :) :: akb3, ak13, ak23
  real(wp), public, save, allocatable, dimension(:, :, :) :: aksara, aksp, co3, hi
# if defined key_trc_piic
  real(wp), public, save, allocatable, dimension(:, :, :) :: pihi
  real(wp), public, save, allocatable, dimension(:, :) :: pih2co3
# endif
  real(wp), public, save, allocatable, dimension(:, :, :) :: borat, hco3
  real(wp), public, save :: atcox
  real(wp), public, save, allocatable, dimension(:, :) :: h2co3
  real(wp), public, save, allocatable, dimension(:, :, :) :: akw3, chemc, discarb
  !
  real(wp), public, save :: akcc1, akcc2, akcc3, akcc4
  real(wp), public, save :: arafra, calfra, aracal
  real(wp), public, save :: devk1, devk2, devkb
  real(wp), public, save :: devk1t, devk2t, devkbt, devkst, devks
  real(wp), public, save :: bor1, bor2
  real(wp), public, save :: c00, c01, c02, c03, c04, c05, c10, c11
  real(wp), public, save :: c12, c13, c14, c15, c16, c17, c20, c21
  real(wp), public, save :: c22, c23, c24, c25, c26, c27, cb0, cb1
  real(wp), public, save :: cb2, cb3, cb4, cb5, cb6, cb7, cb8, cb9
  real(wp), public, save :: cb10, cb11, cw0, cw1, cw2, cw3, cw4, cw5
  real(wp), public, save :: cw6, ox0, ox1, ox2, ox3, ox4
  real(wp), public, save :: cek0, ckb, ck1, ck2, ckw, ak1, ak2, ak0
  real(wp), public, save :: bor, aksp0, ah
  real(wp), public, save :: smicr, thousi, perc, third
  real(wp), public, save :: salchl, temzer, rgas, oxyco, ox5
  real(wp), public, save :: oxy, rrr
  real(wp), public, save :: qtt
  real(wp), public, save :: cpexp
  !!
  !!----------------------------------------------------------------------
  !! Time variables
  !!
  !!   rjjhh, rhhmm, rmmss defined in OCE/DOM
  !!   raass = number of seconds in a year
  !!   rmoss = number of seconds in a month (raass / 12)
  !!
  !!----------------------------------------------------------------------
  !!
  real(wp), public, save :: rjjss  !Number of seconds in a day
  real(wp), public, save :: raajj  !Number of days in a year
  real(wp), public, save :: raass  !Number of seconds in a year
  real(wp), public, save :: rmoss  !Number of seconds in a month (raass / 12)
  real(wp), public, save :: rfact, rfactr, xtvit
  !!
  !!----------------------------------------------------------------------
  !! Gas exchange variables
  !!----------------------------------------------------------------------
  !!
  real(wp), public, save :: qcumul(jp_planktom)
  real(wp), public, save, allocatable, dimension(:, :) :: kgwanin
  !!
  !!----------------------------------------------------------------------
  !! Atmospheric CO2 data variables
  !!----------------------------------------------------------------------
  !!
  integer, public, parameter :: nmaxrec = 5000
  integer, public, save :: nutatm
  real(wp), public, save :: pco2at, pn2oat, pch4at
  real(wp), public, save :: sipco2(nmaxrec)
  real(wp), public, save :: yrco2(nmaxrec)
  integer, public, parameter :: cfc_records = 336
  integer, public, parameter :: cfc_species = 3  !sipcfc stores data for CFC11, CFC12, and CCl14
  integer, public, parameter :: cfc_hemispheres = 2  !Data is split into north and south hemispheres
  real(wp), public :: yrcfc(cfc_records), sipcfc(cfc_records, cfc_species, cfc_hemispheres)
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
  real(wp), public, save :: rn_ag1poc, rn_ag2poc, rn_ag3poc, rn_ag4poc, rn_ag5doc, rn_ag6doc
  real(wp), public, save :: rn_ag7doc, rn_sisgoc, rn_siegoc, rn_snkhoc, rn_snkpoc, rn_snkmax
  !
  ! river fluxes
  real(wp), public, save :: rn_rivdic, rn_rivdoc, rn_rivfer, rn_rivnit
  real(wp), public, save :: rn_rivpo4, rn_rivpoc, rn_rivsil
  !
  ! iron parameters
  real(wp), public, save :: rn_fersol, rn_silsol, rn_sedfer, rn_scofer, rn_scmfer
  real(wp), public, save :: rn_ligdpn, rn_ligdps, rn_ligfrn, rn_liglat, rn_ligfrs
  !
  ! biological parameters for preferences
  integer, public, save :: jpfoo
  real(wp), public, save :: rn_bmsdet(4)
  real(wp), public, save :: rn_gbadoc, rn_gbapoc, rn_gbagoc, rn_gbagon, rn_gbahoc
  real(wp), public, save :: gbadoc, gbapoc, gbagoc, gbagon, gbahoc
  real(wp), public, save :: rn_readsi, rn_remdsi, rn_retdsi
  real(wp), public, save :: rn_bmspft(jppoc:jpdia + jppft - 1)
  real(wp), public, save :: rn_prfzoo(jpzft, jppoc:jpdia + jppft - 1)
  real(wp), public, save :: prfzoo(jpzft, jppoc:jpdia + jppft - 1)
  !
  ! biological parameters for heterotrophs
  integer, public, save :: nn_gonmin, nn_gonmax, nn_morsqu, ngochoc
  integer, public, save :: nn_sizzoo(jpzft)
  real(wp), public, save :: rn_ggebac, rn_ggtbac
  real(wp), public, save :: rn_ggezoo(jpzft)
  real(wp), public, save :: rn_sigzoo(jpzft)
  real(wp), public, save :: rn_unazoo(jpzft)
  real(wp), public, save :: rn_gramin
  real(wp), public, save :: rn_grkzoo(jpzft)
  real(wp), public, save :: rn_grazoo(jpzft)
  real(wp), public, save :: rn_grabac
  real(wp), public, save :: rn_kmobac, rn_kmfbac, rn_kmpbac, rn_denno3
  real(wp), public, save :: rn_morcru, rn_motcru, rn_mokcru
  real(wp), public, save :: rn_morgel, rn_mosgel, rn_motgel, rn_mokgel
  real(wp), public, save :: rn_resbac
  real(wp), public, save :: rn_reszoo(jpzft)
  real(wp), public, save :: rn_retbac
  real(wp), public, save :: rn_retzoo(jpzft)
  real(wp), public, save :: rn_icecru
  !
  ! parameters for zooplankton calcifiers
  real(wp), public, save :: rn_forcal, rn_lysara, rn_pteara
  !
  ! biological parameters for phytoplankton
  real(wp), public, save :: rn_bsidia, rn_coccal, rn_disara, rn_discal, rn_disfor
  real(wp), public, save :: rn_ferbsi, rn_kmsbsi, rn_lyoco3, rn_lyscal, rn_munfix
  real(wp), public, save :: rn_rembac, rn_silbsi, rn_sildia
  real(wp), public, save :: rn_resphy(jpdia:jpdia + jppft - 1)

  real(wp), public, save :: rn_docphy(jpdia:jpdia + jppft - 1)
  real(wp), public, save :: rn_domphy(jpdia:jpdia + jppft - 1)
  real(wp), public, save :: rn_kmnphy(jpdia:jpdia + jppft - 1)
  real(wp), public, save :: rn_kmpphy(jpdia:jpdia + jppft - 1)
  real(wp), public, save :: rn_mumpft(jpdia:jpdia + jppft - 1)
  real(wp), public, save :: pcmax(jpdia:jpdia + jppft - 1)
  !
  ! temperature-dependence for all PFTs
  real(wp), public, save :: rn_mutpft(jpbac:jpdia + jppft - 1)
  real(wp), public, save :: rn_mudpft(jpbac:jpdia + jppft - 1)
  !
  ! parameters for the Fe-light model
  real(wp), public, save :: rn_kmfphy(jpdia:jpdia + jppft - 1)
  real(wp), public, save :: rn_rhfphy(jpdia:jpdia + jppft - 1)
  real(wp), public, save :: rn_qmaphy(jpdia:jpdia + jppft - 1)
  real(wp), public, save :: rn_qmiphy(jpdia:jpdia + jppft - 1)
  real(wp), public, save :: rn_qopphy(jpdia:jpdia + jppft - 1)
  !
  ! other light parameters
  real(wp), public, save :: rn_ekwgrn, rn_ekwred
  real(wp), public, save :: rn_alpphy(jpdia:jpdia + jppft - 1)
  real(wp), public, save :: rn_kgrphy(jpdia:jpdia + jppft - 1)
  real(wp), public, save :: rn_krdphy(jpdia:jpdia + jppft - 1)
  real(wp), public, save :: rn_thmphy(jpdia:jpdia + jppft - 1)
# if defined key_trc_dms
  !
  ! parameters for the DMS model
  real(wp), public, save :: rn_dmsyld, rn_etomax
  real(wp), public, save :: rn_rdddms
  real(wp), public, save :: rn_xcldmd, rn_xpodms
  real(wp), public, save :: rn_xkdms, rn_xkdmd
  real(wp), public, save :: rn_assdms(jpzft)
  real(wp), public, save :: rn_rphdmd(jpdia:jpdia + jppft - 1)
  real(wp), public, save :: rn_xpldmd(jpdia:jpdia + jppft - 1)
# endif
# if defined key_trc_n2o
  !
  ! parameters for the N2O model
  integer, public, save :: nn_deun2s
  real(wp), public, save :: rn_aoun2s, rn_betn2s, rn_decn2s, rn_omxn2s
  real(wp), public, save :: sipn2o(nmaxrec)
# endif
# if defined key_trc_ch4
  real(wp), public, save :: sipch4(nmaxrec)
  real(wp), public, save :: rn_proch1, rn_proch2, rn_proch3, rn_proch4, rn_proch5
  real(wp), public, save :: rn_botch1, rn_botch2, rn_botch3, rn_botch4, rn_botch5
  real(wp), public, save :: rn_conch1, rn_conch2, rn_conch3, rn_conch4, rn_conch5
  real(wp), public, save :: rn_decch4
#  if ! defined key_trc_n2o
  real(wp), public, save :: sipn2o(nmaxrec)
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
  real(wp), public, save :: alknut, ratn2c, ratc2n, rato2c
  real(wp), public, save :: calcon, plafr13, pdb, minfer
  real(wp), public, save, allocatable, dimension(:, :) :: fld, flu, flu16, zkgco2
  real(wp), public, save, allocatable, dimension(:, :) :: zkgo2, dpco2, pco2, cflx
  real(wp), public, save, allocatable, dimension(:, :, :) :: prcaca, proara, prorca3, denitr
  real(wp), public, save, allocatable, dimension(:, :, :) :: losara, loscal, losfor
  real(wp), public, save, allocatable, dimension(:, :) :: dust, mdept
  real(wp), public, save, allocatable, dimension(:, :, :) :: dustmo
  real(wp), public, save, allocatable, dimension(:, :, :, :) :: tgfunc
  real(wp), public, save, allocatable, dimension(:, :, :) :: depdic, depdoc, deppoc
  real(wp), public, save, allocatable, dimension(:, :, :) :: depnit, deppo4, depsil
  real(wp), public, save, allocatable, dimension(:, :, :) :: depfer
  real(wp), public, save, allocatable, dimension(:, :, :) :: atmdin
  integer, public, parameter :: num_corrected_tracers = 7
  real(wp), public, save :: extinp(num_corrected_tracers), sedcor(num_corrected_tracers)
  !!
  !!----------------------------------------------------------------------
  !! Biological parameters inherited from PISCES
  !!----------------------------------------------------------------------
  !!
  real(wp), public, save, allocatable, dimension(:, :, :) :: bactge, delo2
  real(wp), public, save, allocatable, dimension(:, :, :) :: snkara, snkbfe, snkcal
  real(wp), public, save, allocatable, dimension(:, :, :) :: snkdsi, snkgoc, snkgon, snkhoc
  real(wp), public, save, allocatable, dimension(:, :, :) :: snkpoc, snksfe, snkufe
  real(wp), public, save, allocatable, dimension(:, :, :) :: xagg, xaggfe
  real(wp), public, save, allocatable, dimension(:, :, :) :: xaggdoc
  real(wp), public, save, allocatable, dimension(:, :, :) :: xscave, remdoc
  real(wp), public, save, allocatable, dimension(:, :, :) :: rempoc, remgoc, remgon, remhoc
  real(wp), public, save, allocatable, dimension(:, :, :) :: remsfe, rembfe, remufe
  real(wp), public, save, allocatable, dimension(:, :, :) :: remdsi, xaggdoc2
  !!
  !!----------------------------------------------------------------------
  !! Biological parameters specific to PlankTOM
  !!----------------------------------------------------------------------
  !!
  integer, public, save :: nn_biodts
  real(wp), public, save :: dnsmin, ferat3
  real(wp), public, save :: grizoo(2, jpfmx)
  real(wp), public, save :: ncf_fill, moworg, mowco3, mwsio2
  real(wp), public, save :: rhoorg, rhoco3, rhsio2
  !
  real(wp), public, save, allocatable, dimension(:) :: snkmax
  real(wp), public, save, allocatable, dimension(:, :, :, :, :) :: grazoo
  real(wp), public, save, allocatable, dimension(:, :, :, :) :: grazoc, grazof
  real(wp), public, save, allocatable, dimension(:, :, :, :) :: grapoc, grarem, grafer
  real(wp), public, save, allocatable, dimension(:, :, :) :: losbsi
  real(wp), public, save, allocatable, dimension(:, :, :) :: irondep, sidep
  real(wp), public, save, allocatable, dimension(:, :, :, :) :: mgezoo
  real(wp), public, save, allocatable, dimension(:, :, :, :) :: docphy
  real(wp), public, save, allocatable, dimension(:, :, :, :, :) :: prophy
  real(wp), public, save, allocatable, dimension(:, :, :, :, :) :: resphy
  real(wp), public, save, allocatable, dimension(:, :, :) :: resbac
  real(wp), public, save, allocatable, dimension(:, :, :, :, :) :: stofoo
  real(wp), public, save, allocatable, dimension(:, :, :, :) :: reszoo
  real(wp), public, save, allocatable, dimension(:, :, :) :: torcru, torgel
  real(wp), public, save, allocatable, dimension(:, :, :) :: rbafer, ubafer
  real(wp), public, save, allocatable, dimension(:, :, :, :) :: dinpft
  real(wp), public, save, allocatable, dimension(:, :, :) :: xlimbac
  real(wp), public, save, allocatable, dimension(:, :, :) :: volumt
  real(wp), public, save, allocatable, dimension(:, :) :: icecru, trncru, rcoast
  real(wp), public, save, allocatable, dimension(:, :, :) :: prodt, ppt, pptdoc
  real(wp), public, save, allocatable, dimension(:, :, :) :: tchl, out3d
  real(wp), public, save, allocatable, dimension(:, :, :) :: dyphy, eliblu, elired
  real(wp), public, save, allocatable, dimension(:, :, :) :: xvsink, zstre1
  real(wp), public, save, allocatable, dimension(:, :, :, :) :: grazing, trophic
  real(wp), public, save, allocatable, dimension(:, :) :: out2d, ppint
  real(wp), public, save, allocatable, dimension(:, :, :, :) :: xlimpft
  real(wp), public, save, allocatable, dimension(:, :) :: ligfer
  real(wp), public, save, allocatable, dimension(:, :, :) :: trnsed, remsed
  real(wp), public, save, allocatable, dimension(:, :, :, :) :: lim2mmfe, lim3fe
  real(wp), public, save, allocatable, dimension(:, :, :, :) :: lim4po4, lim5si
  real(wp), public, save, allocatable, dimension(:, :, :, :) :: lim6din, lim8light
  real(wp), public, save, allocatable, dimension(:, :, :, :) :: obstempmo, obssalmo
  real(wp), public, save, allocatable, dimension(:, :, :, :) :: tsnbio, tsnche
  real(wp), public, save, allocatable, dimension(:, :, :) :: obstemp, obssal
  real(wp), public, save, allocatable, dimension(:, :) :: zkgcfc11, fluc11
# if defined key_trc_dms
  !!
  !!-----------------------------------------------------------------
  !! Variables for the prognostic DMS model of Vogt et al. JGR (2010)
  !!-----------------------------------------------------------------
  !!
  real(wp), public, save, allocatable, dimension(:, :) :: fludms, zkgdms
  real(wp), public, save, allocatable, dimension(:, :, :) :: prodms, prodmd
  real(wp), public, save, allocatable, dimension(:, :, :) :: degdms, degdmd
  real(wp), public, save, allocatable, dimension(:, :, :) :: dmddms
  real(wp), public, save, allocatable, dimension(:, :, :) :: dmspp
  real(wp), public, save, allocatable, dimension(:, :, :, :) :: rphdmd
  real(wp), public, save :: dms_snkcount, dmd_snkcount
# endif
# if defined key_trc_n2o
  !!
  !!-----------------------------------------------------------------
  !! Variables for the N2O model
  !!-----------------------------------------------------------------
  !!
  real(wp), public, save, allocatable, dimension(:, :) :: zkgn2o, flun2s, dpn2s
# endif
# if defined key_trc_ch4
  !!
  !!-----------------------------------------------------------------
  !! Variables for the CH4 model
  !!-----------------------------------------------------------------
  !!
  real(wp), public, save, allocatable, dimension(:, :) :: zkgch4, dpch4
  real(wp), public, save, allocatable, dimension(:, :) :: fluch1, fluch2, fluch3, fluch4, fluch5
  real(wp), public, save, allocatable, dimension(:, :) :: fluch6, fluch7, fluch8, fluch9, fluch10
  real(wp), public, save, allocatable, dimension(:, :) :: fluch11, fluch12, fluch13, fluch14
  real(wp), public, save, allocatable, dimension(:, :) :: fluch15, fluch16, fluch17, fluch18
  real(wp), public, save, allocatable, dimension(:, :) :: fluch19, fluch20, fluch21, fluch22
  real(wp), public, save, allocatable, dimension(:, :) :: fluch23, fluch24, fluch25
  real(wp), public, save, allocatable, dimension(:, :, :) :: proch1, proch2, proch3, proch4, proch5
  real(wp), public, save, allocatable, dimension(:, :, :) :: proch6, proch7, proch8, proch9, proch10
  real(wp), public, save, allocatable, dimension(:, :, :) :: proch11, proch12, proch13, proch14
# endif

  public :: sms_planktom_alloc

contains
  subroutine handle_error(err, message)
    ! Handle allocation errors and output the error message
    use lib_mpp, only: ctl_stop  !  distributed memory computing library
    integer, intent(in) :: err
    character, pointer, intent(in) :: message

    if (err /= 0) call ctl_stop("STOP", message)

  end subroutine handle_error

  function sms_planktom_alloc() result(alloc_error)
    ! Allocate the PlankTOM SMS variables

    integer :: aerr, alloc_error
    character(256) :: message
    alloc_error = 0

    ! tsnbio/che variables
    allocate (tsnbio(jpi, jpj, jpk, 2), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (tsnche(jpi, jpj, jpk, 2), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    ! chemistry of the CO2 cycle
    allocate (akb3(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (ak13(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (ak23(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (aksara(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (aksp(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (co3(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (hi(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (borat(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (hco3(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (h2co3(A2D(0)), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (akw3(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (chemc(A2D(0), 6), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (discarb(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

# if defined key_trc_piic
    ! pre-industrial inorganic carbon variables
    allocate (pihi(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (pih2co3(A2D(0)), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

# endif
    ! gas exchange
    allocate (kgwanin(A2D(0)), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    ! biological parameters inherited from HAMOCC3
    allocate (fld(A2D(0)), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (flu(A2D(0)), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (flu16(A2D(0)), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (zkgco2(A2D(0)), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (zkgo2(A2D(0)), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (dpco2(A2D(0)), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (pco2(A2D(0)), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (cflx(A2D(0)), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (prcaca(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (proara(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (prorca3(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (losara(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (loscal(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (losfor(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (denitr(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (dust(A2D(0)), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (dustmo(A2D(0), 12), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (mdept(A2D(0)), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (tgfunc(A2D(0), jpk, jpbac:jpdia + jppft - 1), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (depdic(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (depdoc(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (deppoc(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (depnit(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (deppo4(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (depsil(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (depfer(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (atmdin(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    ! biological parameters inherited from PISCES
    allocate (snkgoc(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (snkcal(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (delo2(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (snkara(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (snkpoc(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (snkgon(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (snkhoc(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (snksfe(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (snkbfe(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (snkufe(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (snkdsi(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (xagg(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (xaggfe(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (xaggdoc(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (bactge(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (xscave(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (remdoc(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (rempoc(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (remgoc(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (remgon(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (remhoc(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (remufe(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (remsfe(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (rembfe(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (remdsi(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (xaggdoc2(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    ! biological parameters specific to PlankTOM
    allocate (snkmax(jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (grafer(A2D(0), jpk, jpzft), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (grazoc(A2D(0), jpk, jpzft), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (grazof(A2D(0), jpk, jpzft), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (grapoc(A2D(0), jpk, jpzft), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (grarem(A2D(0), jpk, jpzft), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (losbsi(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (irondep(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (sidep(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (mgezoo(A2D(0), jpk, jpzft), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (reszoo(A2D(0), jpk, jpzft), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (resbac(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (torcru(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (torgel(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (rbafer(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (ubafer(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (lim2mmfe(A2D(0), jpk, jppft), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (lim3fe(A2D(0), jpk, jppft), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (lim4po4(A2D(0), jpk, jppft), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (lim5si(A2D(0), jpk, jppft), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (lim6din(A2D(0), jpk, jppft), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (lim8light(A2D(0), jpk, jppft), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (xlimbac(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (volumt(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (grazing(A2D(0), jpk, 5), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (prodt(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (ppint(A2D(0)), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (ppt(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (pptdoc(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (trophic(A2D(0), jpk, 3), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (tchl(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (out2d(A2D(0)), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (out3d(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (dyphy(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (eliblu(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (elired(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (ligfer(jpj, jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (zstre1(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (xvsink(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (trnsed(A2D(0), jpdsi:jphoc), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (remsed(A2D(0), jpdsi:jphoc), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (obstempmo(A2D(0), jpk, 12), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (obssalmo(A2D(0), jpk, 12), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (obstemp(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (obssal(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (icecru(A2D(0)), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (trncru(A2D(0)), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (rcoast(A2D(0)), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (zkgcfc11(A2D(0)), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (fluc11(A2D(0)), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (grazoo(A2D(0), jpk, jpzft, jppoc:jpdia + jppft - 1), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (docphy(A2D(0), jpk, jpdia:jpdia + jppft - 1), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (prophy(A2D(0), jpk, jpdia:jpdia + jppft - 1, 3), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (resphy(A2D(0), jpk, jpdia:jpdia + jppft - 1, 3), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (stofoo(A2D(0), jpk, jppoc:jpdia + jppft - 1, 3), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (dinpft(A2D(0), jpk, jpdia:jpdia + jppft - 1), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (xlimpft(A2D(0), jpk, jpdia:jpdia + jppft - 1), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

# if defined key_trc_dms
    ! variables for the DMS model
    allocate (fludms(A2D(0)), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (zkgdms(A2D(0)), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (prodms(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (prodmd(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (degdms(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (degdmd(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (dmddms(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (dmspp(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (rphdmd(A2D(0), jpk, jpdia:jpdia + jppft - 1), state=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

# endif

# if defined key_trc_n20
    ! variables for the N2O model
    allocate (zkgn2o(A2D(0)), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (flun2s(A2D(0)), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (dpn2s(A2D(0)), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

# endif

# if defined key_trc_ch4
    ! variables for the CH4 model
    allocate (zkgch4(A2D(0)), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (fluch1(A2D(0)), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (fluch2(A2D(0)), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (fluch3(A2D(0)), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (fluch4(A2D(0)), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (fluch5(A2D(0)), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (fluch6(A2D(0)), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (fluch7(A2D(0)), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (fluch8(A2D(0)), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (fluch9(A2D(0)), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (fluch10(A2D(0)), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (fluch11(A2D(0)), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (fluch12(A2D(0)), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (fluch13(A2D(0)), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (fluch14(A2D(0)), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (fluch15(A2D(0)), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (fluch16(A2D(0)), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (fluch17(A2D(0)), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (fluch18(A2D(0)), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (fluch19(A2D(0)), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (fluch20(A2D(0)), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (fluch21(A2D(0)), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (fluch22(A2D(0)), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (fluch23(A2D(0)), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (fluch24(A2D(0)), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (fluch25(A2D(0)), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (dpch4(A2D(0)), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (proch1(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (proch2(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (proch3(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (proch4(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (proch5(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (proch6(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (proch7(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (proch8(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (proch9(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (proch10(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (proch11(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (proch12(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (proch13(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

    allocate (proch14(A2D(0), jpk), stat=aerr, errmsg=message)
    call handle_error(aerr, message)
    alloc_error = max(alloc_error, aerr)

# endif

    ! Return alloc_error to allow caller to handle the error

  end function sms_planktom_alloc
   !!======================================================================
end module sms_planktom
