module read_namelists
  !!======================================================================
  !!                   ***  MODULE trcnam_planktom  ***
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
  !!   'key_trc_n2o'      :     calculates N2O fluxes
  !!   'key_trc_ch4'      :     calculates CH4 fluxes
  !!   'key_trc_dms'      :     includes the DMS cycles and fluxes
  !!   'key_foram'        :     includes zooplankton calcifiers (foram)
  !!   'key_trc_diaadd'   :     save tracer diagnostic files 2D and 3D
  !!
  !!----------------------------------------------------------------------
  !!
  !!   Purpose     :  read namelist variables for the PlankTOM ecosystem model
  !!
  !!   Action      :  Read namelist input
  !!                     &natdet  :  particulate aggregation parameters
  !!                     &natriv  :  river elemental input parameters
  !!                     &natfer  :  iron model parameters
  !!                     &natpre  :  preference for food param. (including BAC)
  !!                     &natzoo  :  biological param. related to heterotrophs
  !!                     &natphy  :  biological param. related to phytoplankton
  !!                     &natpft  :  biological param. related to all PFTs
  !!                     &natquo  :  iron quota model parameters
  !!                     &natlit  :  light-iron model parameters
  !!                     &natzca  :  calcite and aragonite parameters
  !!                     &natdms  :  DMS parametera
  !!                     &natn2o  :  N2O parameters
  !!                     &natch4  :  CH4 parameters
  !!                     &natadd  :  additional diagnostics
  !!                  &natbiodts  :  temperature diagnostic
  !!
  !!   References  :  PlankTOM12 manual, Buitenhuis et al. (2025)
  !!                  https://zenodo.org/records/17909807
  !!
  !!----------------------------------------------------------------------
  !!   trc_nam_planktom   :     PlankTOM model namelist read
  !!----------------------------------------------------------------------
  use in_out_manager, ONLY: lwp
  use lib_mpp, only: ctl_stop

  implicit none(type, external)
  private

  public read_planktom_namelists
  public read_aggregation_namelist
  public read_river_namelist
  public read_iron_namelist
  public read_predation_namelist
  public read_zooplankton_namelist
  public read_phytoplankton_namelist
  public read_pft_namelist
  public read_quota_namelist
  public read_light_iron_namelist
  public read_calcite_namelist
  public read_dms_namelist
  public read_n2o_namelist
  public read_ch4_namelist
  public read_diagnostics_namelist
  public read_temperature_diagnostics_namelist

  contains

  subroutine read_planktom_namelists

    use in_out_manager, only: numout

    integer            ::  numnatpl, ios
    character(len=80), parameter  ::  message = "Could not open PlankTOM namelist: namelist.trc.sms"

    if(lwp) then
      write(numout,*) ""
      write(numout,*) "Read namelist for PlankTOM model"
      write(numout,*) "~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~"
      call flush(numout)
    end if

    open(newunit=numnatpl, file="namelist.trc.sms", status="old", action="read", form="formatted", &
      &  iostat=ios, iomsg=message)

    if(ios /= 0) then
            CALL ctl_stop("E R R O R : Could not open PlankTOM namelist: namelist.trc.sms!")
    end if

    if(lwp) call flush(numout)

    call read_aggregation_namelist(numnatpl, numout)
    call read_river_namelist(numnatpl, numout)
    call read_iron_namelist(numnatpl, numout)
    call read_predation_namelist(numnatpl, numout)
    call read_zooplankton_namelist(numnatpl, numout)
    call read_phytoplankton_namelist(numnatpl, numout)
    call read_pft_namelist(numnatpl, numout)
    call read_quota_namelist(numnatpl, numout)
    call read_light_iron_namelist(numnatpl, numout)
    call read_calcite_namelist(numnatpl, numout)
    call read_dms_namelist(numnatpl, numout)
    call read_n2o_namelist(numnatpl, numout)
    call read_ch4_namelist(numnatpl, numout)
    call read_diagnostics_namelist(numnatpl, numout)
    call read_temperature_diagnostics_namelist(numnatpl, numout)

    if(lwp) call flush(numout)

    close(unit=numnatpl)

  end subroutine read_planktom_namelists

  subroutine read_aggregation_namelist(namelist_unit, io)

    use sms_planktom, only: rn_ag1poc, rn_ag2poc, rn_ag3poc, rn_ag4poc, rn_ag5doc, rn_ag6doc, &
                          & rn_ag7doc
    use sms_planktom, only: rn_readsi,rn_remdsi,rn_retdsi
    use sms_planktom, only: rn_sisgoc, rn_siegoc, rn_snkhoc, rn_snkpoc, rn_snkmax

    integer, intent(in) :: namelist_unit, io
    integer :: iostatus
    character(len=80), parameter  :: message = "Namelist natdet is invalid!"

    ! Aggregation parameters
    namelist /natdet/ rn_ag1poc, rn_ag2poc, rn_ag3poc, rn_ag4poc, rn_ag5doc, rn_ag6doc, rn_ag7doc
    ! DSi parameters
    namelist /natdet/ rn_readsi,rn_remdsi,rn_retdsi
    ! Sinking parameters
    namelist /natdet/ rn_sisgoc, rn_siegoc, rn_snkhoc, rn_snkpoc, rn_snkmax

    read(nml=natdet, unit=namelist_unit, iostat=iostatus, iomsg=message)
    if(iostatus /= 0) then
            CALL ctl_stop("E R R O R : Namelist natdet is invalid!")
    end if

    if(lwp) then
      write(io,*) " "
      write(io,*) "natdet"
      write(io,*) " "
      write(io,*) " aggregation term 1                         (rn_ag1poc) =", rn_ag1poc
      write(io,*) " aggregation term 2                         (rn_ag2poc) =", rn_ag2poc
      write(io,*) " aggregation term 3                         (rn_ag3poc) =", rn_ag3poc
      write(io,*) " aggregation term 4                         (rn_ag4poc) =", rn_ag4poc
      write(io,*) " aggregation term 5                         (rn_ag5doc) =", rn_ag5doc
      write(io,*) " aggregation term 6                         (rn_ag6doc) =", rn_ag6doc
      write(io,*) " aggregation term 7                         (rn_ag7doc) =", rn_ag7doc
      write(io,*) " maximum DSi degradation                    (rn_readsi) =", rn_readsi
      write(io,*) " DSi degradation at infinite T              (rn_remdsi) =", rn_remdsi
      write(io,*) " T dependence DSi degradation               (rn_retdsi) =", rn_retdsi
      write(io,*) " POC sinking speed                          (rn_snkpoc) =", rn_snkpoc
      write(io,*) " Big particles sinking multiplication       (rn_siegoc) =", rn_siegoc
      write(io,*) " Big particles sinking division             (rn_sisgoc) =", rn_sisgoc
      write(io,*) " Huge particles sinking speed               (rn_snkhoc) =", rn_snkhoc
      write(io,*) " Maximum sink speed                         (rn_snkmax) =", rn_snkmax
    end if
  end subroutine read_aggregation_namelist

  subroutine read_river_namelist(namelist_unit, io)

    use sms_planktom, only: rn_rivdic, rn_rivdoc, rn_rivfer, rn_rivnit, rn_rivpo4, rn_rivpoc, &
                          & rn_rivsil

    integer, intent(in) :: namelist_unit, io
    integer :: iostatus
    character(len=80), parameter  :: message = "Namelist natriv is invalid!"

    namelist /natriv/ rn_rivdic, rn_rivdoc, rn_rivfer, rn_rivnit, rn_rivpo4, rn_rivpoc, rn_rivsil

    read(nml=natriv, unit=namelist_unit, iostat=iostatus, iomsg=message)
    if(iostatus /= 0) then
            call ctl_stop("E R R O R : Namelist natriv is invalid!")
    end if

    if(lwp) then
        write(io,*) " "
        write(io,*) "natriv"
        write(io,*) " "
        write(io,*) " river conversion of DIC (rn_rivdic) =", rn_rivdic
        write(io,*) " river conversion of DOC (rn_rivdoc) =", rn_rivdoc
        write(io,*) " river conversion of FER (rn_rivfer) =", rn_rivfer
        write(io,*) " river conversion of NIT (rn_rivnit) =", rn_rivnit
        write(io,*) " river conversion of PO4 (rn_rivpo4) =", rn_rivpo4
        write(io,*) " river conversion of POC (rn_rivpoc) =", rn_rivpoc
        write(io,*) " river conversion of SIL (rn_rivsil) =", rn_rivsil
    end if
  end subroutine read_river_namelist

  subroutine read_iron_namelist(namelist_unit, io)

    use sms_planktom, only: rn_fersol, rn_silsol, rn_sedfer, rn_scofer, rn_scmfer, rn_ligdpn, &
                          & rn_ligdps, rn_ligfrn, rn_liglat, rn_ligfrs

    integer, intent(in) :: namelist_unit, io
    integer :: iostatus
    character(len=80), parameter  :: message = "Namelist natfer is invalid!"

    namelist /natfer/ rn_fersol, rn_silsol, rn_sedfer, rn_scofer, rn_scmfer, rn_ligdpn, rn_ligdps, &
                    & rn_ligfrn, rn_liglat, rn_ligfrs

    read(nml=natfer, unit=namelist_unit, iostat=iostatus, iomsg=message)
    if(iostatus /= 0) then
            call ctl_stop("E R R O R : Namelist natfer is invalid!")
    end if

    if(lwp) then
      write(io,*) " "
      write(io,*) "natfer"
      write(io,*) " "
      write(io,*) &
      & " solubility of iron in dust                             (rn_fersol) =", rn_fersol
      write(io,*) &
      & " solubility of silica in dust                           (rn_silsol) =", rn_silsol
      write(io,*) &
      & " coastal release of iron                                (rn_sedfer) =", rn_sedfer
      write(io,*) &
      & " scavenging rate of iron                                (rn_scofer) =", rn_scofer
      write(io,*) &
      & " minimum scavenging rate of iron                        (rn_scmfer) =", rn_scmfer
      write(io,*) &
      & " ligand concentration of iron in the north              (rn_ligfrn) =", rn_ligfrn
      write(io,*) &
      & " north boundary of SO to differentiate ligand conc.     (rn_liglat) =", rn_liglat
      write(io,*) &
      & " depth iron conc. restored to ligand conc. in the north (rn_ligdpn) =", rn_ligdpn
      write(io,*) &
      & " depth iron conc. restored to ligand conc. in the SO    (rn_ligdps) =", rn_ligdps
      write(io,*) &
      & " ligand concentration of iron in the Southern Ocean     (rn_ligfrs) =", rn_ligfrs
    end if
  end subroutine read_iron_namelist

  subroutine read_predation_namelist(namelist_unit, io)

    use trc, only: ctrcnm
    use par_planktom, only: jppoc, jpdia, jppftm, jpzft
    use sms_planktom, only: rn_bmsdet, rn_gbadoc, rn_gbagoc, rn_gbagon, rn_gbahoc, rn_gbapoc,&
    &               rn_bmspft, rn_prfzoo

    integer, intent(in) :: namelist_unit, io
    integer :: iostatus
    character(len=80), parameter  :: message = "Namelist natpre is invalid!"
    integer :: jl, jm

    namelist /natpre/ rn_bmsdet, rn_gbadoc, rn_gbagoc, rn_gbagon, rn_gbahoc, rn_gbapoc,&
    &               rn_bmspft, rn_prfzoo

    read(nml=natpre, unit=namelist_unit, iostat=iostatus, iomsg=message)
    if(iostatus /= 0) then
            call ctl_stop("E R R O R : Namelist natpre is invalid!")
    end if

    if(lwp) then
      write(io,*) " global total amount of carbon in DOC, POC, GOC, HOC    (rn_bmsdet) =" &
      &, rn_bmsdet(1),rn_bmsdet(2),rn_bmsdet(3),rn_bmsdet(4)
      write(io,*) " bacteria relative preference for DOC                   (rn_gbadoc) =" &
      &, rn_gbadoc
      write(io,*) " bacteria relative preference for GOC                   (rn_gbagoc) =" &
      &, rn_gbagoc
      write(io,*) " bacteria relative preference for GON                   (rn_gbagon) =" &
      &, rn_gbagon
      write(io,*) " bacteria relative preference for POC                   (rn_gbapoc) =" &
      &, rn_gbapoc
      write(io,*) " bacteria relative preference for HOC                   (rn_gbahoc) =" &
      &, rn_gbahoc
      write(io,*) " bacteria growth efficiency and T depend.    (rn_ggebac, rn_ggtbac) =" &
      &, rn_ggebac,rn_ggtbac
      ! output global total amount of carbon in each food source
      write(io,*) " "
      DO jl = jppoc,jpdia+jppft-1
        write(io,101) &
        & " total amount of carbon in food source ",TRIM(ctrcnm(jl)), &
        & "  (rn_bmspft) =  ",rn_bmspft(jl)
        101 FORMAT(A40, A3, A17, F5.3)
      END DO
      ! loop over each zooplankton
      DO jm = 1, jpzft
        ! loop over each food source
        DO jl = jppoc,jpdia+jppft-1
          write(io,*) " preference for ",TRIM(ctrcnm(jl)), &
          & "                         (rn_prfzoo) = ",rn_prfzoo(jm,jl)
        END DO
      end do
    end if
  end subroutine read_predation_namelist

  subroutine read_zooplankton_namelist(namelist_unit, io)

    use trc, only: ctrcnm
    use par_planktom, only: jpzft, jpbab
    use sms_planktom, only: nn_gonmin,nn_gonmax,nn_morsqu,nn_sizzoo,rn_ggebac,rn_ggtbac,rn_ggezoo, &
    &               rn_sigzoo,rn_unazoo,rn_grabac,rn_gramin,rn_grazoo,rn_kmobac,rn_grkzoo,     &
    &               rn_kmfbac,rn_kmpbac,rn_denno3,rn_morcru,rn_motcru,rn_mokcru,rn_rembac,     &
    &               rn_resbac,rn_reszoo,rn_retbac,rn_retzoo,rn_icecru

    integer, intent(in) :: namelist_unit, io
    integer :: iostatus
    character(len=80), parameter  :: message = "Namelist natzoo is invalid!"
    integer :: jm

    namelist /natzoo/ nn_gonmin,nn_gonmax,nn_morsqu,nn_sizzoo,rn_ggebac,rn_ggtbac,rn_ggezoo,     &
    &               rn_sigzoo,rn_unazoo,rn_grabac,rn_gramin,rn_grazoo,rn_kmobac,rn_grkzoo,     &
    &               rn_kmfbac,rn_kmpbac,rn_denno3,rn_morcru,rn_motcru,rn_mokcru,rn_rembac,     &
    &               rn_resbac,rn_reszoo,rn_retbac,rn_retzoo,rn_icecru

# if ! defined key_trc_foram
      namelist /natzoo/ rn_morgel,rn_motgel,rn_mokgel
# endif

    read(nml=natzoo, unit=namelist_unit, iostat=iostatus, iomsg=message)
    if(iostatus /= 0) then
            call ctl_stop("E R R O R : Namelist natzoo is invalid!")
    end if

    if(lwp) then
      ! loop over each zooplankton
        DO jm = 1, jpzft
          write(io,*) " "
          write(io,*) TRIM(ctrcnm(jpbac+jm))
          write(io,*) &
            & " maximal grazing rate                       (rn_grazoo) =", rn_grazoo(jm)
          write(io,*) &
            & " half saturation grazing                    (rn_grkzoo) =", rn_grkzoo(jm)
          write(io,*) &
            & " temperature dependance grazingrate         (rn_mutpft) =", rn_mutpft(jpbac+jm)
          write(io,*) &
            & " temperature dependance grazingrate         (rn_mudpft) =", rn_mudpft(jpbac+jm)
          write(io,*) &
            & " gross growth efficiency                    (rn_ggezoo) =", rn_ggezoo(jm)
          write(io,*) &
            & " unassimilated fraction/fecal pell.         (rn_unazoo) =", rn_unazoo(jm)
          IF (nn_sizzoo(jm) < 0 .OR. nn_sizzoo(jm) > 2) then
            CALL ctl_stop("E R R O R : nn_sizzoo element has inconsistent values")
          end if
          IF (nn_sizzoo(jm) == 0 .AND. (nn_gonmin <= jm .OR. nn_gonmax <= jm)) then
            CALL ctl_stop("E R R O R : large zoo cannot produce sPOC")
          end if
          IF (nn_sizzoo(jm) == 2 .AND. (nn_gonmin >= jm .OR. nn_gonmax >= jm)) then
            CALL ctl_stop("E R R O R : small zoo cannot produce HOC")
          end if
          write(io,*) " losses go to POC=0, GOC=1 or HOC=2         (nn_sizzoo) =", nn_sizzoo(jm)
          write(io,*) " fraction of respiration as PO4             (rn_sigzoo) =", rn_sigzoo(jm)
          write(io,*) " respiration rate of zooplankton            (rn_reszoo) =", rn_reszoo(jm)
          write(io,*) " temp. dep. zooplankton respiration         (rn_retzoo) =", rn_retzoo(jm)

        end do

        write(io,*) " "
        IF (nn_gonmin < 1 .OR. nn_gonmin > jpzft .OR. nn_gonmax < 1 .OR. nn_gonmax > jpzft) then
          CALL ctl_stop("E R R O R : nn_gonmin or nn_gonmax has illegal value")
        end if
        write(io,*) " zPFTs that feed into GON smallest, largest (nn_gonmin,nn_gonmax) =", &
          & nn_gonmin,nn_gonmax
        write(io,*) " minimum food for grazing                             (rn_gramin) =", &
          & rn_gramin

        if (nn_morsqu == 1) then
          write(io,*) " square mortality GEL and CRU                         (nn_morsqu) =", &
            & nn_morsqu
        else
          write(io,*) " mortality of GEL and CRU uses        SUM(PFT biomass; nn_morsqu) =", &
            & nn_morsqu
        end if

        write(io,*) " crustacean macrozoo mortality rate                   (rn_morcru) =", &
          & rn_morcru
        write(io,*) " temp. dep. crustacean macrozoo mortality rate        (rn_motcru) =", &
          & rn_motcru
        write(io,*) " crustacean macrozoo k-half for mortality             (rn_mokcru) =", &
          & rn_mokcru
# if ! defined key_trc_foram
        write(io,*) " gelatinous zooplankton mortality rate                (rn_morgel) =", &
          & rn_morgel
        write(io,*) " temp. dep. gelatinouszooplankton mortality rate      (rn_motgel) =", &
          & rn_motgel
        write(io,*) " gelatinous zooplankton k-half for mortality          (rn_mokgel) =", &
          & rn_mokgel
# endif
        write(io,*) " crustacean macrozoo growth enhancement under ice     (rn_icecru) =", &
          & rn_icecru
! bacteria-related parameters
        write(io,*) " "
        write(io,*) " maximum growth rate bacteria                           (rn_grabac) =" &
          &, rn_grabac
        write(io,*) " Fe half-sat. of bacteria                               (rn_kmfbac) =" &
          &, rn_kmfbac
        write(io,*) " DOC half-sat. of bacteria                              (rn_kmobac) =" &
          &, rn_kmobac
        write(io,*) " PO4 half-sat. of bacteria                              (rn_kmpbac) =" &
          &, rn_kmpbac
        write(io,*) " bacteria respiration rate and T depend.     (rn_resbac, rn_retbac) =" &
          &, rn_resbac,rn_retbac
        write(io,*) " minimum concentration for bacteria in remineralisation (rn_rembac) =" &
          &, rn_rembac
        write(io,*) " oxygen dependence denitrification                      (rn_denno3) =" &
          &, rn_denno3
    end if

  end subroutine read_zooplankton_namelist

  subroutine read_phytoplankton_namelist(namelist_unit, io)

    use trc, only: ctrcnm
    use par_planktom, only: jpdia, jppft
    use sms_planktom, only: rn_bsidia,rn_coccal,rn_discal,rn_ferbsi,rn_kmsbsi,rn_silbsi,rn_lyoco3, &
    &               rn_lyscal,rn_sildia,rn_munfix,rn_resphy,rn_docphy,rn_domphy,rn_kmnphy,     &
    &               rn_kmpphy,rn_mumpft

    integer, intent(in) :: namelist_unit, io
    integer :: iostatus
    character(len=80), parameter  :: message = "Namelist natphy is invalid!"
    integer :: jl

    namelist /natphy/ rn_bsidia,rn_coccal,rn_discal,rn_ferbsi,rn_kmsbsi,rn_silbsi,rn_lyoco3,     &
    &               rn_lyscal,rn_sildia,rn_munfix,rn_resphy,rn_docphy,rn_domphy,rn_kmnphy,     &
    &               rn_kmpphy,rn_mumpft

    read(nml=natphy, unit=namelist_unit, iostat=iostatus, iomsg=message)
    if(iostatus /= 0) then
            call ctl_stop("E R R O R : Namelist natphy is invalid!")
    end if

    if(lwp) then
        write(io,*) " maximum silification:photosynthesis diatoms (rn_bsidia) =", rn_bsidia
        write(io,*) " calcification:photosynthesis coccolithoph.  (rn_coccal) =", rn_coccal
        write(io,*) " calcite dissolution with coc loss           (rn_discal) =", rn_discal
        write(io,*) " aragonite dissolution with pte loss         (rn_disara) =", rn_disara
# if defined key_trc_foram
        write(io,*) " calcite dissolution with for loss           (rn_disfor) =", rn_disfor
        write(io,*) " calcification:grazing foraminifers          (rn_forcal) =", rn_forcal
# endif
        write(io,*) " calcification:grazing pteropods             (rn_pteara) =", rn_pteara
        write(io,*) " subsaturated max aragonite dissolution rate (rn_lysara) =", rn_lysara
        write(io,*) " subsaturated max calcite dissolution rate   (rn_lyscal) =", rn_lyscal
        write(io,*) " fraction of growth rate during N2fix      (rn_munfix) =", rn_munfix
        write(io,*) " exponent for calcite dissolution rate     (rn_lyoco3) =", rn_lyoco3
! loop over each phytoplankton
        do jl = jpdia, jpdia+jppft-1
          write(io,*) " "
          write(io,*) trim(ctrcnm(jl))
          write(io,*) " nitrogen half saturation concentrat.      (rn_kmnphy) =", rn_kmnphy(jl)
          write(io,*) " phosphate half saturation concentration   (rn_kmpphy) =", rn_kmpphy(jl)
          write(io,*) " phyto respiration as a fraction of growth (rn_resphy) =", rn_resphy(jl)
          write(io,*) " excretion ratio                           (rn_docphy) =", rn_docphy(jl)
          write(io,*) " maximum DOC excretion ratio               (rn_domphy) =", rn_domphy(jl)
          write(io,*) " optimal growth rate                       (rn_mumpft) =", rn_mumpft(jl)
  end do
        write(io,*) " "
        write(io,*) " silicate half saturation constant diatoms  (rn_sildia) =", rn_sildia
        write(io,*) " iron limited multiplier of Si:C            (rn_ferbsi) =", rn_ferbsi
        write(io,*) " silicate saturated multiplier of Si:C      (rn_silbsi) =", rn_silbsi
        write(io,*) " silicate half saturation constant for Si:C (rn_kmsbsi) =", rn_kmsbsi
    end if

  end subroutine read_phytoplankton_namelist

  subroutine read_pft_namelist(namelist_unit, io)

    use par_planktom, only: jpbac, jpdia, jppft
    use sms_planktom, only: rn_mutpft, rn_mudpft

    integer, intent(in) :: namelist_unit, io
    integer :: iostatus
    character(len=80), parameter  :: message = "Namelist natpft is invalid!"
    integer :: jl

    namelist /natpft/ rn_mutpft, rn_mudpft

    read(nml=natpft, unit=namelist_unit, iostat=iostatus, iomsg=message)
    if(iostatus /= 0) then
            call ctl_stop("E R R O R : Namelist natpft is invalid!")
    end if

    if(lwp) then
        write(io,*) " temperature depend. growth bacteria                    (rn_mutpft) =" &
          &, rn_mutpft(jpbac)
        write(io,*) " temperature depend. growth bacteria                    (rn_mudpft) =" &
          &, rn_mudpft(jpbac)
        do jl = jpdia, jpdia+jppft-1
          write(io,*) " temperature dependance growth rate        (rn_mutpft) =", rn_mutpft(jl)
          write(io,*) " temperature width growth rate mudpft      (rn_mudpft) =", rn_mudpft(jl)
        end do
    end if

  end subroutine read_pft_namelist

  subroutine read_quota_namelist(namelist_unit, io)

    use trc, only: ctrcnm
    use par_planktom, only: jpdia, jppft
    use sms_planktom, only: rn_kmfphy,rn_rhfphy,rn_qmaphy,rn_qmiphy,rn_qopphy

    integer, intent(in) :: namelist_unit, io
    integer :: iostatus
    character(len=80), parameter  :: message = "Namelist natquo is invalid!"
    integer :: jl

    namelist /natquo/ rn_kmfphy,rn_rhfphy,rn_qmaphy,rn_qmiphy,rn_qopphy

    read(nml=natquo, unit=namelist_unit, iostat=iostatus, iomsg=message)
    if(iostatus /= 0) then
            call ctl_stop("E R R O R : Namelist natquo is invalid!")
    end if

    if(lwp) then
      write(io,*) " "
      write(io,*) "natquo"
      write(io,*) " "
      ! loop over each phytoplankton
      do jl = jpdia, jpdia+jppft-1
        write(io,*) trim(ctrcnm(jl))
        write(io,*)" iron half saturation conc.              (rn_kmfphy) =", rn_kmfphy(jl)
        write(io,*)" threshold for nutrient uptake for Fe    (rn_rhfphy) =", rn_rhfphy(jl)
        write(io,*)" maximum quota for Fe                    (rn_qmaphy) =", rn_qmaphy(jl)
        write(io,*)" minimum quota for Fe                    (rn_qmiphy) =", rn_qmiphy(jl)
        write(io,*)" optimal quota for Fe                    (rn_qopphy) =", rn_qopphy(jl)
      end do
    end if

  end subroutine read_quota_namelist

  subroutine read_light_iron_namelist(namelist_unit, io)

    use trc, only: ctrcnm
    use par_planktom, only: jpdia, jppft
    use sms_planktom, only: rn_ekwgrn,rn_ekwred,rn_alpphy,rn_kgrphy,rn_krdphy,rn_thmphy

    integer, intent(in) :: namelist_unit, io
    integer :: iostatus
    character(len=80), parameter  :: message = "Namelist natlit is invalid!"
    integer :: jl

    namelist /natlit/ rn_ekwgrn,rn_ekwred,rn_alpphy,rn_kgrphy,rn_krdphy,rn_thmphy

    read(nml=natlit, unit=namelist_unit, iostat=iostatus, iomsg=message)
    if(iostatus /= 0) then
            call ctl_stop("E R R O R : Namelist natlit is invalid!")
    end if

    if(lwp) then
        write(io,*) " "
        write(io,*) "natlit"
        write(io,*) " "
        write(io,*) " red light absorption coeff. of water   (rn_ekwred) =", rn_ekwred
        write(io,*) " green light absorption coeff. of water (rn_ekwgrn) =", rn_ekwgrn
        do jl = jpdia, jpdia+jppft-1
          write(io,*) trim(ctrcnm(jl))
          write(io,*) " initial slope PI curve                 (rn_alpphy) =", rn_alpphy(jl)
          write(io,*) " maximum chl:C ratio                    (rn_thmphy) =", rn_thmphy(jl)
          write(io,*) " light absorption in the red            (rn_krdphy) =", rn_krdphy(jl)
          write(io,*) " light absorption in the blue-green     (rn_kgrphy) =", rn_kgrphy(jl)
        end do
    end if

  end subroutine read_light_iron_namelist

  subroutine read_calcite_namelist(namelist_unit, io)

    use sms_planktom, only: rn_disara,rn_disfor,rn_forcal,rn_pteara,rn_lysara

    integer, intent(in) :: namelist_unit, io
    integer :: iostatus
    character(len=80), parameter  :: message = "Namelist natzca is invalid!"

    namelist /natzca/ rn_disara,rn_disfor,rn_forcal,rn_pteara,rn_lysara

    read(nml=natzca, unit=namelist_unit, iostat=iostatus, iomsg=message)
    if(iostatus /= 0) then
            call ctl_stop("E R R O R : Namelist natzca is invalid!")
    end if

  end subroutine read_calcite_namelist

  subroutine read_dms_namelist(namelist_unit, io)

    use trc, only: ctrcnm
    use par_planktom, only: jpzft, jpdia, jppft

# if defined key_trc_dms

    use sms_planktom, only: rn_dmsyld,rn_etomax,rn_rdddms,rn_xcldmd,rn_xpodms,rn_xkdms,rn_xkdmd,   &
      &               rn_assdms,rn_rphdmd,rn_xpldmd
# endif

    integer, intent(in) :: namelist_unit, io
    integer :: iostatus
    character(len=80), parameter  :: message = "Namelist natdms is invalid!"
    integer :: jl, jm

# if defined key_trc_dms

    namelist /natdms/ rn_dmsyld,rn_etomax,rn_rdddms,rn_xcldmd,rn_xpodms,rn_xkdms,rn_xkdmd,       &
      &               rn_assdms,rn_rphdmd,rn_xpldmd

    read(nml=natdms, unit=namelist_unit, iostat=iostatus, iomsg=message)
    if(iostatus /= 0) then
            call ctl_stop("E R R O R : Namelist natdms is invalid!")
    end if

    if(lwp) then
        write(io,*) " "
        write(io,*) "natdms"
        write(io,*) " "
        write(io,*) " Ratio of DMS/DMSP released during grazing     (rn_rdddms) =", rn_rdddms
        write(io,*) " DMSP-lyase DMSPd cleavage rate                (rn_xcldmd) =", rn_xcldmd
        write(io,*) " microbial yield for DMS production            (rn_dmsyld) =", rn_dmsyld
        write(io,*) " half saturation constant for bacteria on DMSPd (rn_xkdmd) =", rn_xkdmd
        write(io,*) " half saturation constant for bacteria on DMS   (rn_xkdms) =", rn_xkdms

      ! loop over each zooplankton
        do jm = 1, jpzft
          write(io,*) " % of DMSP in fecal pellets lost           (rn_assdms) =", rn_assdms(jm)
        end do

        write(io,*) " maximum surface insolation                    (rn_etomax) =", rn_etomax

      ! loop over each phytoplankton
        do jl = jpdia, jpdia+jppft-1
          write(io,*) TRIM(ctrcnm(jl))
          write(io,*) " mean DMSP/C cell ratio                     (rn_rphdmd) =", rn_rphdmd(jl)
          write(io,*) " DMSP leakage coefficient                   (rn_xpldmd) =", rn_rphdmd(jl)
        end do
    end if
# endif
  end subroutine read_dms_namelist

  subroutine read_n2o_namelist(namelist_unit, io)

# if defined key_trc_n2o
    use sms_planktom, only: nn_deun2s,rn_aoun2s,rn_betn2s,rn_decn2s,rn_omxn2s
# endif

    integer, intent(in) :: namelist_unit, io
    integer :: iostatus
    character(len=80), parameter  :: message = "Namelist natn2o is invalid!"

# if defined key_trc_n2o

    namelist /natn2o/ nn_deun2s,rn_aoun2s,rn_betn2s,rn_decn2s,rn_omxn2s

    read(nml=natn2o, unit=namelist_unit, iostat=iostatus, iomsg=message)
    if(iostatus /= 0) then
            call ctl_stop("E R R O R : Namelist natn2o is invalid!")
    end if

    if(lwp) then
        write(io,*) " "
        write(io,*) "natn2o"
        write(io,*) " "
        write(io,*) &
          & "First depth with N2S production                     (nn_deun2s) =", nn_deun2s
        write(io,*) &
          & "N2O/AOU production ratio                            (rn_aoun2s) =", rn_aoun2s
        write(io,*) &
          & "hypoxic N2O/AOU production ratio                    (rn_betn2s) =", rn_betn2s
        write(io,*) &
          & "Exponent of decreasing N2O production with O2       (rn_decn2s) =", rn_decn2s
        write(io,*) &
          & "O2 concentration below which prod. stops increasing (rn_omxn2s) =", rn_omxn2s
    end if

# endif
  end subroutine read_n2o_namelist

  subroutine read_ch4_namelist(namelist_unit, io)

# if defined key_trc_ch4

    use sms_planktom, only: rn_proch1,rn_proch2,rn_proch3,rn_proch4,rn_proch5,                     &
      &               rn_botch1,rn_botch2,rn_botch3,rn_botch4,rn_botch5,                         &
      &               rn_conch1,rn_conch2,rn_conch3,rn_conch4,rn_conch5,                         &
      &               rn_decch4

# endif

    integer, intent(in) :: namelist_unit, io
    integer :: iostatus
    character(len=80), parameter  :: message = "Namelist natch4 is invalid!"

# if defined key_trc_ch4

    namelist /natch4/ rn_proch1,rn_proch2,rn_proch3,rn_proch4,rn_proch5,                         &
      &               rn_botch1,rn_botch2,rn_botch3,rn_botch4,rn_botch5,                         &
      &               rn_conch1,rn_conch2,rn_conch3,rn_conch4,rn_conch5,                         &
      &               rn_decch4

    read(nml=natch4, unit=namelist_unit, iostat=iostatus, iomsg=message)
    if(iostatus /= 0) then
            call ctl_stop("E R R O R : Namelist natch4 is invalid!")
    end if

    if(lwp) then
        write(io,*) " "
        write(io,*) "natch4"
        write(io,*) " "
        write(io,*) &
          & "CH4 production ratios (rn_proch?) =", rn_proch1,rn_proch2,rn_proch3,rn_proch4,rn_proch5
    end if

# endif
  end subroutine read_ch4_namelist

  subroutine read_diagnostics_namelist(namelist_unit, io)

    use sms_planktom, only: ctrc3d,ctrc3l,ctrc2d,ctrc2l,ctrc3u,ctrc2u,nn_writedia

    integer, intent(in) :: namelist_unit, io
    integer :: iostatus
    character(len=80), parameter  :: message = "Namelist natadd is invalid!"

# if defined key_trc_diaadd

    namelist /natadd/ ctrc3d,ctrc3l,ctrc2d,ctrc2l,ctrc3u,ctrc2u,nn_writedia

    read(nml=natadd, unit=namelist_unit, iostat=iostatus, iomsg=message)
    if(iostatus /= 0) then
            call ctl_stop("E R R O R : Namelist natadd is invalid!")
    end if

# endif
  end subroutine read_diagnostics_namelist

  subroutine read_temperature_diagnostics_namelist(namelist_unit, io)

    use sms_planktom, only: nn_biodts
    integer, intent(in) :: namelist_unit, io
    integer :: iostatus
    character(len=80), parameter  :: message = "Namelist nat_biodts is invalid!"

    namelist /nat_biodts/ nn_biodts

    read(nml=nat_biodts, unit=namelist_unit, &
      &  iostat=iostatus, iomsg=message)
    if(iostatus /= 0) then
            call ctl_stop("E R R O R : Namelist nat_biodts is invalid!")
    end if

  end subroutine read_temperature_diagnostics_namelist

end module read_namelists
