module initialise

  ! begin-docs
  !!
  !!   Method             :  1) set constants for carbonate chemistry as described in Broecker
  !!                            et al. (1982, Geosecs) and Edmond A. Gieskes (1970)
  !!
  !!                         2) initiate [CO3--] and ph-value by iteration (Newton-Raphson method
  !!                            for solving nonlinear simultaneous equations, see e.g.
  !!                            Scarborough, J. (1958))
  !!
  !!   References (bio.)  :  Degens, E.T, S. Kempe, and A. Spitzy (1984) Carbon Dioxide: A
  !!                         Biogeochemical Portrait. In: The Handbook of Environmental Chemistry,
  !!                         Volume 1/Part C, O. Hutzinger, Ed., Springer-Verlag, Berlin,
  !!                         Heidelberg, pp. 127-215.
  !!
  !!                         Dugdale. R.C. (1967) Nutrient Limitation in the Sea: Dynamics,
  !!                         Identification and Significance.
  !!                         Limnology and Oceanography, vol. 12, 685-695.
  !!
  !!                         Parsons, T.R., and M. Takahashi (1973)
  !!                         Biological Oceanographic Processes. Pergamon Press, 186 pp.
  !!
  !!                         Takahashi, T., W.S. Broecker, and S. Langer (1985)
  !!                         Redfield Ratio Based On Chemical Data From Isopycnal Surfaces.
  !!                         Journal of Geophysical Research, 90(C4), 6907-6924.
  !!
  !!   References (chem.) :  Berner, R. A. (1976) The Solubility of Calcite and Aragonite in Sea
  !!                         Water at Atmospheric Pressure and 34.5 o/oo Salinity. American Journal
  !!                         of Science, vol. 276, 713-730. (k'sp(aragonite)=1.45 k'sp(calcite))
  !!
  !!                         Broecker, W.S., D.W. Spencer, and H. Craig (1982) Geosecs Pacific
  !!                         Expedition. vol. 3.. Hydrographic Data 1973-1974, Superintendant of
  !!                         Documents, U.S. Government Printing Office, Washington, D.C., 137 pp..
  !!
  !!                         Culberson, C.H., and R.M. Pytkowicz (1968) Effect on Pressure on
  !!                         Carbonic Acid, Boric Acid and the ph in Sea Water. Limnology and
  !!                         Oceanography, vol. 13, 403-417.
  !!
  !!                         Dickson, A.G., and J.P. Riley (1979) The Estimation of Acid
  !!                         Dissociation Constants in Seawater. Media from Potentiometric
  !!                         Titrations With Strong Base. I. The Ionic Product of Water - KW.
  !!                         Marine Chemistry, vol. 7, 89-99.
  !!
  !!                         Edmond, J.M., and J.M.T.M. Gieskes (1970) On the Calculation of the
  !!                         Degree of Saturation of Sea Water With Respect to Calcium Carbonate
  !!                         Under in Situ Conditions. Geochim. et Cosmochim. Acta, 34, 1261-1291.
  !!
  !!                         Ingle, S.E. (1800) Solubility of Calcite in the Ocean.
  !!                         Marine Chemistry, vol. 3, 301-319.
  !!
  !!                         Ingle, S.E., C.H. Culberson, J.E. Hawley, and R.M. Pytkowicz (1973)
  !!                         The Solubility of Calcite in Seawater at Atmospheric Pressure and
  !!                         35 o/oo Salinity. Marine Chemistry, vol. 1, 295-307.
  !!
  !!                         Riley, J. P., and G. Skirrow, Eds. (1965) Chemical Oceanography.
  !!                         vol. 1, 712 pp., Academic Press, London A. New York.
  !!
  !!                         Scarborough, J. (1958) Numerical Mathematical Analysis.
  !!                         Oxford University Press, London, 4th Ed., 576 pp..
  !!
  !!                         Weiss, R. F. (1970) The Solubility of Nitrogen Oxygen and Argon in
  !!                         Water and Seawater. Deep-Sea Research, vol. 17, 721-735.
  !!
  !!                         Weiss, R. F. (1974) Carbon Dioxide in Water and Seawater: The
  !!                         Solubility of a Non Ideal Gas. Marine Chemistry, vol. 2, 203-215.
  !!
  !!                         Wooster, W.S., A.J. Lee, and G. Dietrich (1969) Redefinition Of
  !!                         Salinity. Z. Geophys., vol. 35, 611-613.
  ! end-docs

  use par_kind, only: wp

  implicit none(type, external)

  private

  public initialise_planktom

# include "domzgr_substitute.h90"

  contains
  subroutine initialise_planktom(Kmm)
    use iom, only: iom_open, iom_get, iom_close                !  I/O manager
    use iom_def, only: jpdom_global
    use par_trc, only: rtrn
    use trc, only: tr
    use dom_oce, only: mbkt, tmask, gdept_1d, gphit, e3t_1d, e3t_3d, e1t, e2t, nyear_len, rdt
    use par_oce, only: ntsj, ntej, ntsi, ntei, jpi, jpj, jpk, jpkm1
    use sms_planktom, only: ak13, ak23, akb3, akw3, dinpft, ligfer, pcmax, prfzoo, depfer, atmdin
    use sms_planktom, only: depsil, deppo4, depnit, deppoc, depdoc, depdic, sidep, irondep
    use sms_planktom, only: rn_mumpft, rn_resphy, rn_bmsdet, rn_prfzoo, rn_bmspft, nn_biodts, &
    & nn_sizzoo, rn_snkmax, rn_silsol, rn_sedfer, rn_siegoc, rn_sisgoc, rn_snkpoc, rn_rivdic, &
    & rn_rivdoc, rn_rivpoc, rn_rivnit, rn_rivpo4, rn_rivsil, rn_rivfer, rn_liglat, rn_ligfrn, &
    & rn_ligfrs, rn_ligdpn, rn_ligdps, rn_gbadoc, rn_gbapoc, rn_gbagoc, rn_gbahoc, rn_gbagon, &
    & rn_fersol
    use sms_planktom, only: snkmax, extinp, xvsink, thousi, third, temzer, snkara, snkbfe, snkcal, &
    & snkdsi, snkgoc, snkgon, snkhoc, snkpoc, snksfe, snkufe
    use sms_planktom, only: smicr, dustmo, sedcor, salchl, plafr13, pdb, ngochoc, ncf_fill
    use sms_planktom, only: mwsio2, moworg, mowco3, minfer
    use sms_planktom, only: remsed, ratn2c, ratc2n, rato2c, perc, oxyco
    use sms_planktom, only: ox0, ox1, ox2, ox3, ox4, ox5
    use sms_planktom, only: out2d, out3d
    use sms_planktom, only: rhoorg, rhoco3, rhsio2, rgas, stofoo
    use sms_planktom, only: hi, grazoo, grizoo, gbadoc, gbapoc, gbagoc, gbahoc, gbagon, ferat3
    use sms_planktom, only: dnsmin, devkst, devk1, devk2, devkb, devk1t, devk2t, devkbt, devks, &
    & denitr, delo2
    use sms_planktom, only: c00, c01, c02, c03, c04, c05, c10, c11, c12, c13, c14, c15, c16, c17
    use sms_planktom, only: c20, c21, c22, c23, c24, c25, c26, c27
    use sms_planktom, only: cw0, cw1, cw2, cw3, cw4, cw5, cw6
    use sms_planktom, only: cb0, cb1, cb2, cb3, cb4, cb5, cb6, cb7, cb8, cb9, cb10, cb11
    use sms_planktom, only: calcon, calfra
    use sms_planktom, only: obstempmo, obssalmo, mdept, akcc1, akcc2, akcc3, akcc4, alknut, arafra
    use sms_planktom, only: aracal, atcox, bor1, bor2, borat
    use sms_planktom, only: rjjss, raajj, raass, rmoss, rfact, rfactr, volumt
    use sms_planktom, only: jpfoo
    use par_planktom, only: jpzft, jppoc, jpdia, jppft, jpdic, jptal, jpfmx
# if defined key_trc_piic
    use par_planktom, only: jppiic
# endif
    use phycst, only: rjjhh, rhhmm, rmmss, rday
    use read_namelists, only: read_planktom_namelists
    !use trp_trc            !  passive tracers
    !use trcrst             !  passive tracer restart
    !use trcdta             !  passive tracer data
    use in_out_manager, only: lwp, numout     !  I/O manager
    use lib_mpp, only: ctl_stop, mpp_sum, lk_mpp            !  distributed memory computing library
    use sms_planktom, only: sms_planktom_alloc
    use bgcche, only: compute_chemical_variables
    use bgcatm, only: interpolate_atmospheric_data


    ! local variables
    integer, intent(in)  ::  Kmm   !  time level index

    integer              ::  ierr, ik, ji, jj, jk, jl, jm, jn, kitter, mo, yearrc
    integer              ::  numdust, numbath, numriv, numatm, numtemp, numsal
    integer, parameter   ::  jpmois = 12, jpan = 1

    real(wp) ::  denitide, expide, sumdepfe, sumdepsi
    real(wp) ::  sumdic, sumdoc, sumpoc, sumnit, sumpo4
    real(wp) ::  sumsil, sumfer, sumfes, sumani
    real(wp) ::  biowprf, totbio, ligz, maxlig
    real(wp) ::  dumco2, bot, h3o, dic, calk, ah2
    real(wp) ::  riverdic(jpi,jpj), riverdoc(jpi,jpj), riverpoc(jpi,jpj)
    real(wp) ::  rivernit(jpi,jpj), riverpo4(jpi,jpj), riversil(jpi,jpj)
    real(wp) ::  riverfer(jpi,jpj), atmosdin(jpi,jpj)
    real(wp) ::  cmask(jpi,jpj,jpk)

    character(len = 20)  ::  cltra

    !
    IF(lwp) WRITE(numout,*) "trcini_planktom start"
    IF(lwp) WRITE(numout,*) "~~~~~~~~~~~~~~~~~~~~~"
    IF(lwp) CALL FLUSH(numout)
    !!
    !!---------------------------------------------------------------------
    !! Allocate PlankTOM arrays
    !!---------------------------------------------------------------------
    !!
    ierr = sms_planktom_alloc()
    !
    IF(lk_mpp)  CALL mpp_sum("trcini_planktom", ierr)
    IF(ierr /= 0)  CALL ctl_stop("STOP", "planktom_alloc : unable to allocate PlankTOM arrays")
    !!
    !!---------------------------------------------------------------------
    !! Read namelist variables for the PlankTOM ecosystem model
    !!---------------------------------------------------------------------
    !!
    CALL read_planktom_namelists
    !!
    !!---------------------------------------------------------------------
    !! Initialisation
    !!---------------------------------------------------------------------
    !!
    IF(lwp) WRITE(numout,*)
    IF(lwp) WRITE(numout,*) "initialisation"
    IF(lwp) WRITE(numout,*) "~~~~~~~~~~~~~~"
    !
    ! initialisation of local variables
    ferat3 = 2.0e-6_wp
    rfact  = rdt
    rfactr = 1._wp/rfact
    !
    IF(lwp) WRITE(numout,*) " Tracer time step =", rfact, " rdt =", rdt
    IF(lwp) WRITE(numout,*) " ferat3           =", ferat3
    !
    rjjss = rjjhh * rhhmm * rmmss     !  number of seconds in a day
    raajj = real(nyear_len(1), wp)    !  number of days    in a year
    raass = raajj * rjjss             !  number of seconds in a year
    rmoss = raass/12._wp              !  number of seconds in a month
    !
    IF(lwp) CALL FLUSH(numout)
    !!
    !!---------------------------------------------------------------------
    !! Computation of the total atmopsheric supply of Si
    !!---------------------------------------------------------------------
    !!
    !!   Iron and Si deposition at the surface
    !!   - The dust variable is in kgdust/m2/s (from Jickells et al. 2005)
    !!   - We use 0.035gFe/gdust, 0.308 gSi/gdust (or 8.8 gSi/gFe)
    !!   - The solubility of Fe in dust is rn_fersol (usually 2%. set in namelist)
    !!   - The solubility of Si in dust is 7.5%
    !!
    !!   for Mahowald at al. 2009
    !!   - The dust variable is in ngFe(soluble)/m2/s
    !!   - We use 8.8 gSi/gFe (0.308/0.035)
    !!   - rn_fersol (set in the namelist) should be = 1 and is used as a scaling factor
    !!   - The solubility of Si in dust is 7.5%, we use a mean solubility of Fe of 1.25% to scale
    !!     the Si flux
    !!   - Variables irondep and sidep are in mol/L/time_step fir Fe ad Si, respectively
    !!   - The molecular weight of Fe and Si is 55.85 and 28.01, respectively
    !!
    !!---------------------------------------------------------------------
    !!
    IF(lwp) WRITE(numout,*)
    IF(lwp) WRITE(numout,*) "dust input"
    IF(lwp) WRITE(numout,*) "~~~~~~~~~~"
    !
    ! initialise dust input from the atmosphere
    CALL iom_open("dust.orca.nc", numdust)
    DO mo = 1, jpmois
      CALL iom_get(numdust, jpdom_global, "DEP", dustmo(:,:,mo), mo)
    END DO
    CALL iom_close(numdust)
    IF(lwp) CALL FLUSH(numout)

    ! iron and Si deposition at the surface
    do jk = 1, jpk
      do jj = ntsj, ntej
        do ji = ntsi, ntei
          irondep(ji, jj, jk) = 0._wp
          sidep(ji, jj, jk)   = 0._wp
        end do
      end do
    end do
    !
    sumdepfe = 0._wp
    sumdepsi = 0._wp
    IF(lwp) CALL FLUSH(numout)
    !
    ! use this if dustmo is dust depostion
    !       DO mo = 1, 12
    !         DO_2D( 0, 0, 0, 0 )
    !           sumdepfe = sumdepfe+dustmo(ji,jj,mo)*0.035*rn_fersol/55.85*     &
    !       &              e1t(ji,jj)*e2t(ji,jj)*tmask(ji,jj,1)
    !           sumdepsi = sumdepsi+dustmo(ji,jj,mo)*0.308*rn_silsol/28.01 *    &
    !       &              e1t(ji,jj)*e2t(ji,jj)*tmask(ji,jj,1)
    !         END_2D
    !       END DO
    !
    ! use this if dustmo is iron in dust deposition
    do mo = 1, 12
      do jk = 1, jpkm1
        do jj = ntsj, ntej
          do ji = ntsi, ntei
            sumdepfe = sumdepfe+dustmo(ji,jj,mo)*rn_fersol/55.85_wp         &
            &     *(gdept_1d(jk)/gdept_1d(1))**(-0.858_wp)*0.3314_wp               &
            &     *e1t(ji,jj)*e2t(ji,jj)*tmask(ji,jj,1)
          end do
        end do
      end do
    end do

    sumdepsi = sumdepfe*(0.308_wp/0.035_wp)*(rn_silsol/rn_fersol)*(55.85_wp/28.01_wp)

    IF(lwp) CALL FLUSH(numout)
    !!
    !!---------------------------------------------------------------------
    !! Computation of the coastal mask
    !!---------------------------------------------------------------------
    !!
    !!   Computation of an island mask to enhance costal supply of iron
    !!
    !!---------------------------------------------------------------------
    !!
    IF(lwp) WRITE(numout,*)
    IF(lwp) WRITE(numout,*) "compute coastal mask"
    IF(lwp) WRITE(numout,*) "~~~~~~~~~~~~~~~~~~~~"

    call iom_open("bathy.orca.nc", numbath)
    call iom_get(numbath, jpdom_global, "bathy", cmask(:,:,:), jpan)
    call iom_close(numbath)

    do jk = 1, jpk
      do jj = ntsj, ntej
        do ji = ntsi, ntei
          expide   = min(8._wp,(gdept_1d(jk)/500._wp)**(-1.5_wp))
          denitide = -0.9543_wp+0.7662_wp*log(expide)-0.235_wp*log(expide)**2

          cmask(ji,jj,jk)  = cmask(ji,jj,jk)*exp(denitide)/0.6858_wp
          volumt(ji,jj,jk) = e1t(ji,jj) * e2t(ji,jj) * e3t_0(ji,jj,jk) * tmask(ji,jj,jk) * 1000._wp
        end do
      end do
    end do

    IF(lwp) CALL FLUSH(numout)
    !!
    !!---------------------------------------------------------------------
    !! Initialise the nutrient input by rivers
    !!---------------------------------------------------------------------
    !!
    IF(lwp) WRITE(numout,*)
    IF(lwp) WRITE(numout,*) "river input"
    IF(lwp) WRITE(numout,*) "~~~~~~~~~~~"
    !
    CALL iom_open("river.nc", numriv)
    CALL iom_get(numriv, jpdom_global, "RIVERDIC",  riverdic(:,:), 1)
    CALL iom_get(numriv, jpdom_global, "RIVERDOC",  riverdoc(:,:), 1)
    CALL iom_get(numriv, jpdom_global, "RIVERPOC",  riverpoc(:,:), 1)
    CALL iom_get(numriv, jpdom_global, "RIVERNIT",  rivernit(:,:), 1)
    CALL iom_get(numriv, jpdom_global, "RIVERPHOS", riverpo4(:,:), 1)
    CALL iom_get(numriv, jpdom_global, "RIVERSIL",  riversil(:,:), 1)
    CALL iom_get(numriv, jpdom_global, "RIVERFe80", riverfer(:,:), 1)
    CALL iom_close(numriv)
    !
    IF(lwp) WRITE(numout,*) " rn_rivdic =", rn_rivdic, " rfact =", rfact
    IF(lwp) WRITE(numout,*) " jpi = ", jpi, " jpj =", jpj
    IF(lwp) CALL FLUSH(numout)

    ! convert river file [Tg/gridcell/y] to [mol/L/timestep]
    do jj = ntsj, ntej
      do ji = ntsi, ntei
        depdic(ji,jj,1) = rn_rivdic*riverdic(ji,jj)*                                    &
        &    1.e9_wp*rfact*tmask(ji,jj,1)/(12._wp*raass*e1t(ji,jj)*e2t(ji,jj)*e3t_0(ji,jj,1))
        depdoc(ji,jj,1) = rn_rivdoc*riverdoc(ji,jj)*                                    &
        &    1e9_wp*rfact*tmask(ji,jj,1)/(12._wp*raass*e1t(ji,jj)*e2t(ji,jj)*e3t_0(ji,jj,1))
        deppoc(ji,jj,1) = rn_rivpoc*riverpoc(ji,jj)*                                    &
        &    1e9_wp*rfact*tmask(ji,jj,1)/(12._wp*raass*e1t(ji,jj)*e2t(ji,jj)*e3t_0(ji,jj,1))
        depnit(ji,jj,1) = rn_rivnit*rivernit(ji,jj)*                                    &
        &    1e9_wp*rfact*tmask(ji,jj,1)/(14._wp*raass*e1t(ji,jj)*e2t(ji,jj)*e3t_0(ji,jj,1))
        deppo4(ji,jj,1) = rn_rivpo4*riverpo4(ji,jj)*                                    &
        &    122._wp*1e9_wp*rfact*tmask(ji,jj,1)/(31._wp*raass*e1t(ji,jj)*e2t(ji,jj)*e3t_0(ji,jj,1))
        depsil(ji,jj,1) = rn_rivsil*riversil(ji,jj)*                                    &
        &    1e9_wp*rfact*tmask(ji,jj,1)/(28.1_wp*raass*e1t(ji,jj)*e2t(ji,jj)*e3t_0(ji,jj,1))
        depfer(ji,jj,1) = (rn_rivfer*riverfer(ji,jj)                                    &
        &    +rn_rivdoc*riverdoc(ji,jj)*ferat3)*                                          &
        &    1e9_wp*rfact*tmask(ji,jj,1)/(55.8_wp*raass*e1t(ji,jj)*e2t(ji,jj)*e3t_0(ji,jj,1))
      end do
    end do
    !!
    !!---------------------------------------------------------------------
    !! Initialise NO3 deposition from the atmosphere
    !!---------------------------------------------------------------------
    !!
    !!   From Duce et al. (2008); original data in mgN/mr/y
    !!
    !!---------------------------------------------------------------------
    !!
    IF(lwp) WRITE(numout,*)
    IF(lwp) WRITE(numout,*) "NO3 deposition"
    IF(lwp) WRITE(numout,*) "~~~~~~~~~~~~~~"
    !
    CALL iom_open("ndeposition.nc", numatm)
    CALL iom_get(numatm, jpdom_global, "ndep", atmosdin(:,:),1)
    CALL iom_close(numatm)
    !
    ! atmospheric deposition in molN/L (/1000 mgN/g /1000 L/m3)
    do jk = 1, jpk
      do jj = ntsj, ntej
        do ji = ntsi, ntei
          atmdin(ji,jj,jk) = 0._wp
        end do
      end do
    end do

    sumdic = 0._wp
    sumdoc = 0._wp
    sumpoc = 0._wp
    sumnit = 0._wp
    sumpo4 = 0._wp
    sumsil = 0._wp
    sumfer = 0._wp
    sumani = 0._wp

    do jj = ntsj, ntej
      do ji = ntsi, ntei
        sumdic = sumdic+rn_rivdic*riverdic(ji,jj)*tmask(ji,jj,1)
        sumdoc = sumdoc+rn_rivdoc*riverdoc(ji,jj)*tmask(ji,jj,1)
        sumpoc = sumpoc+rn_rivpoc*riverpoc(ji,jj)*tmask(ji,jj,1)
        sumnit = sumnit+rn_rivnit*rivernit(ji,jj)*tmask(ji,jj,1)
        sumpo4 = sumpo4+rn_rivpo4*riverpo4(ji,jj)*tmask(ji,jj,1)
        sumsil = sumsil+rn_rivsil*riversil(ji,jj)*tmask(ji,jj,1)
        sumfer = sumfer+rn_rivfer*riverfer(ji,jj)*tmask(ji,jj,1)
        sumani = sumani+atmosdin(ji,jj)*tmask(ji,jj,1)
      end do
    end do
    !
    sumfes = 0._wp
    !
    ! rn_sedfer is in mol/m2/d
    do jk = 1, jpkm1
      do jj = ntsj, ntej
        do ji = ntsi, ntei
          depfer(ji,jj,jk) = depfer(ji,jj,jk)+rn_sedfer*cmask(ji,jj,jk)         &
          &    /(e3t_0(ji,jj,jk)*rjjss)*rfact
          sumfes = sumfes+rn_sedfer*cmask(ji,jj,jk)*raajj*e1t(ji,jj)*e2t(ji,jj)
        end do
      end do
    end do
    !
    IF(lk_mpp) THEN
      CALL mpp_sum("trcini_planktom", sumdic)
      CALL mpp_sum("trcini_planktom", sumdoc)
      CALL mpp_sum("trcini_planktom", sumpoc)
      CALL mpp_sum("trcini_planktom", sumnit)
      CALL mpp_sum("trcini_planktom", sumpo4)
      CALL mpp_sum("trcini_planktom", sumsil)
      CALL mpp_sum("trcini_planktom", sumdepsi)
      CALL mpp_sum("trcini_planktom", sumdepfe)
      CALL mpp_sum("trcini_planktom", sumfer)
      CALL mpp_sum("trcini_planktom", sumfes)
      CALL mpp_sum("trcini_planktom", sumani)
    END IF
    !
    ! convert from Tg/y to mol/timestep
    extinp(1) = (sumsil/28.1_wp*1e12_wp/raass+sumdepsi*1000._wp)*rfact
    extinp(2) = (sumpoc/12._wp+sumpo4/31._wp*122._wp)*1e12_wp/raass*rfact
    extinp(3) = (((sumfer/55.8_wp+(sumpoc+sumdoc)/12._wp*ferat3)*1e12_wp+sumfes) &
    &         /raass+sumdepfe*1000._wp)*rfact
    extinp(4) = sumdoc*1e12_wp/12._wp/raass*rfact
    extinp(5) = sumdic/12._wp*1e12_wp/raass*rfact/2._wp
    extinp(6) = sumnit/14._wp*1e12_wp/raass*rfact
    extinp(7) = (sumdic/12._wp-sumpo4/31._wp*122._wp)*1e12_wp/raass*rfact
    !
    IF (lwp) THEN
      WRITE(numout,*)  ""
      WRITE(numout,*)  "inputs and corrections"
      WRITE(numout,*)  "~~~~~~~~~~~~~~~~~~~~~~"
      WRITE(numout,31) " river inputs        [Tg/y]   ", "DIC", "DOC", "POC", "NO3", &
      & "PO4", " Si", " Fe"
      WRITE(numout,32) "                              ", sumdic, sumdoc, sumpoc, sumnit, &
      & sumpo4, sumsil, sumfer
      WRITE(numout,*)  ""
      WRITE(numout,33) " dust inputs Si, Fe  [kmol/s] ", sumdepsi, sumdepfe
      WRITE(numout,34) " sediment input Fe   [mol/y]  ", sumfes
      WRITE(numout,34) " atmospheric input N [mol N/y]", sumani
      31 FORMAT(a31, 7a20)
      32 FORMAT(a31, 7f20.5)
      33 FORMAT(a31, 2f20.5)
      34 FORMAT(a31, 1f20.5)
      CALL FLUSH(numout)
    END IF
    !
    IF (lwp) THEN
      WRITE(numout,*)  ""
      WRITE(numout,35) " corrections                  ", " Si", "POC", " Fe", "DOC", "CO3", &
      & "PON", "DIC"
      WRITE(numout,36) "            [in mol/timestep] ", extinp(1:7)
      WRITE(numout,36) "            [in Gmol/timestep]", extinp(1:7)*1.e-9_wp
      35 FORMAT(a31, 7a20)
      36 FORMAT(a31, 7f20.5)
      CALL FLUSH(numout)
    END IF
    sedcor = 0._wp
    !
    ! parameters for ballasting of sinking material
    ! ---------------------------------------------------------------------
    !
    !    24, 240, 100, 60.1 are the molar weights of dry organic material, wet organic material,
    !    CaCO3, and SiO2
    !
    !    1.08, 1.335, 1.2 are the densities or organic material, CaCO3, and SiO2
    !
    !    rn_siegoc and rn_sisgoc are derived by fitting sinking speeds calculcated with the
    !    sedimentation function of Buitenhuis et al. 2001 to an exponential function
    !
    ! ---------------------------------------------------------------------
    !
    moworg  = 240._wp
    mowco3  = 100._wp
    mwsio2  = 60.1_wp
    rhoorg  = 1.08_wp
    rhoco3  = 1.335_wp
    rhsio2  = 1.2_wp
    !
    DO jk = 1, jpk
      snkmax(jk) = min(0.9_wp*e3t_1d(jk)*rday/rfact,rn_snkmax)
    END DO
    !!
    !!---------------------------------------------------------------------
    !! Read in 4D observed temperature and salinity files
    !!---------------------------------------------------------------------
    !!
    IF(lwp) THEN
      WRITE(numout,*)
      WRITE(numout,*) "biodts : temperature diagnostic for ecosystem and chemical processes"
      WRITE(numout,*) "~~~~~~~~~~~~~"

      SELECT CASE (nn_biodts)  !  this value is specified in namelist.trc.sms
        CASE (0)
          WRITE(numout,*) " nn_biodts = 0 : using default modelled T and S"
        CASE (1)
          WRITE(numout,*) " nn_biodts = 1 : biological subroutines use obs T and S"
        CASE (2)
          WRITE(numout,*) " nn_biodts = 2 : chemical subroutines use obs T and S"
        CASE (3)
          WRITE(numout,*) " nn_biodts = 3 : bio. and chem. subroutines use obs T and S"
        CASE DEFAULT
         CALL ctl_stop("STOP", "nn_biodts: invalid value")
      END SELECT

      WRITE(numout,*)
      CALL FLUSH(numout)
    END IF
    !
    CALL iom_open ("data_1m_potential_temperature_nomask.nc", numtemp)
    DO mo = 1, jpmois
      CALL iom_get  (numtemp, jpdom_global, "votemper", obstempmo(:,:,:,mo), mo)
    END DO
    CALL iom_close(numtemp)
    !
    CALL iom_open ("data_1m_salinity_nomask.nc", numsal)
    DO mo = 1, jpmois
      CALL iom_get  (numsal, jpdom_global, "vosaline", obssalmo(:,:,:,mo), mo)
    END DO
    CALL iom_close(numsal)
    !
    IF(lwp) CALL FLUSH(numout)
    !!
    !!---------------------------------------------------------------------
    !! Initialize biological variables
    !!---------------------------------------------------------------------
    !!
    IF(lwp) WRITE(numout,*)
    IF(lwp) WRITE(numout,*) "initialise biological variables"
    IF(lwp) WRITE(numout,*) "~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~"
    !
    ! Set biological ratios
    ! ---------------------
    !
    alknut = (16._wp+6._wp+1._wp)/122._wp  ! N+S+P Wolf-Gladrow et al. 2007
    minfer = 1e-15_wp
    ratn2c = 16._wp/122._wp
    ratc2n = 122._wp/16._wp
    rato2c = 172._wp/122._wp
    !
    IF(lwp) WRITE(numout,*) " minfer =",minfer
    !
    ! Set fractionation factors of 13C, 14C
    ! -------------------------------------
    !
    pdb     = 0.011112_wp
    plafr13 = 0.980_wp
    !
    ! Assign additional variables based on namelist options
    ! -------------------------------------------------------------
    !
    dnsmin = (rn_snkpoc/rn_sisgoc)**(1/rn_siegoc)
    IF(lwp) WRITE(numout,*) " dnsmin =", dnsmin
    IF(lwp) CALL FLUSH(numout)
    !
    ! Assign grazing preferences (prfzoo) based on namelist options
    ! -------------------------------------------------------------
    !
    ! totbio   :  sum of biomasses rn_bmspft(:) where rn_rpfzoo(:,:) =/= 0
    ! biowprf  :  sum of ( rn_bmspft(:) * rn_rpfzoo(:,:) ) for each PFT
    !
    jpfoo = 0
    !
    DO jm = 1, jpzft
      !
      ! initialise variables
      totbio  = 0._wp
      biowprf = 0._wp
      !
      ! calculate total biomass and total available biomass for each PFT
      DO jl = jppoc,jpdia+jppft-1
        IF (rn_prfzoo(jm,jl) > rtrn) THEN
          totbio  = totbio+rn_bmspft(jl)
          biowprf = biowprf+rn_bmspft(jl)*rn_prfzoo(jm,jl)

          jpfoo = jpfoo+1
          IF (jpfoo > jpfmx) STOP "increase jpfmx"
          grizoo(1,jpfoo) = jm
          grizoo(2,jpfoo) = jl
        END IF
      END DO
      !
      ! calculate preference of each zPFT for each food source
      DO jl = jppoc,jpdia+jppft-1
        prfzoo(jm,jl) = totbio/biowprf*rn_prfzoo(jm,jl)
      END DO
    END DO
    IF(lwp) CALL FLUSH(numout)
    !
    ! Assign the preferences of bacteria remineralisation (gbaXXX) for each detrital pool
    ! -----------------------------------------------------------------------------------
    !
    ! calculate total biomass and total available biomass for bacteria
    totbio  = rn_bmsdet(1)+rn_bmsdet(2)+rn_bmsdet(3)+rn_bmsdet(4)
    biowprf = rn_bmsdet(1)*rn_gbadoc+rn_bmsdet(2)*rn_gbapoc+rn_bmsdet(3)*rn_gbagoc &
    &         +rn_bmsdet(4)*rn_gbahoc
    !
    ! calculate preference of bacteria for each organic matter source
    gbadoc = totbio/biowprf*rn_gbadoc
    gbapoc = totbio/biowprf*rn_gbapoc
    gbagoc = totbio/biowprf*rn_gbagoc
    gbahoc = totbio/biowprf*rn_gbahoc
    gbagon = totbio/biowprf*rn_gbagon
    !!
    !!---------------------------------------------------------------------
    !! Initialize chemical variables
    !!---------------------------------------------------------------------
    !!
    IF(lwp) WRITE(numout,*)
    IF(lwp) WRITE(numout,*) "initialise chemical variables"
    IF(lwp) WRITE(numout,*) "~~~~~~~~~~~~~~~~~~~~~~~~~~~~~"
    !
    ! Set pre-industrial o2/n2 ratio
    ! ------------------------------
    !
    atcox = 0.20946_wp
    !
    ! Set half precision constants
    ! ----------------------------
    !
    smicr  = 1.E-6_wp
    thousi = 1._wp/1000._wp
    perc   = 0.01_wp
    third  = 1._wp/3._wp
    !
    ! Set lower/upper limits for temperature and salinity
    ! ---------------------------------------------------
    !
    salchl = 1._wp/1.80655_wp
    temzer = 273.16_wp
    calcon = 1.03E-2_wp
    !
    ! Set coefficients for apparent solubility equilibrium of calcite (Ingle, 1800, eq. 6)
    ! ------------------------------------------------------------------------------------
    !
    akcc1 = -34.452_wp
    akcc2 = -39.866_wp
    akcc3 = 110.21_wp
    akcc4 = -7.5752E-6_wp
    !
    arafra = 0._wp
    calfra = 1._wp-arafra
    aracal = arafra*1.45_wp+calfra
    !
    ! Set coefficients for seawater pressure correction
    ! -------------------------------------------------
    !
    devk1  = 24.2_wp
    devk2  = 16.4_wp
    devkb  = 27.5_wp
    devk1t = 0.085_wp
    devk2t = 0.04_wp
    devkbt = 0.095_wp
    !
    devkst = 0.23_wp
    devks  = 32.8_wp*arafra+35.4_wp*calfra
    !
    ! Set universal gas constants
    ! ---------------------------
    !
    rgas = 83.143_wp
    oxyco = 1._wp/22.4144_wp
    !
    ! Set boron constants
    ! -------------------
    !
    bor1 = 0.00023_wp
    bor2 = 1._wp/10.82_wp
    !
    ! Set volumetric solubility constants for co2 in ml/l (Weiss, 1974)
    ! -----------------------------------------------------------------
    !
    c00 = -58.0931_wp
    c01 = 90.5069_wp
    c02 = 22.2940_wp
    c03 = 0.027766_wp
    c04 = -0.025888_wp
    c05 = 0.0050578_wp
    !
    ! Set coeff. for 1. dissoc. of carbonic acid (Edmond and Gieskes, 1970)
    ! ---------------------------------------------------------------------
    !
    c10 = -2307.1266_wp
    c11 = 2.83655_wp
    c12 = -1.5529413_wp
    c13 = -4.0484_wp
    c14 = -0.20760841_wp
    c15 = 0.08468345_wp
    c16 = -0.00654208_wp
    c17 = -0.001005_wp
    !
    ! Set coeff. for 2. dissoc. of carbonic acid (Edmond and Gieskes, 1970)
    ! ---------------------------------------------------------------------
    !
    c20 = -3351.6106_wp
    c21 = -9.226508_wp
    c22 = -0.2005743_wp
    c23 = -23.9722_wp
    c24 = -0.106901773_wp
    c25 = 0.1130822_wp
    c26 = -0.00846934_wp
    c27 = -0.001005_wp
    !
    ! Set coeff. for 1. dissoc. of boric acid (Edmond and Gieskes, 1970)
    ! ------------------------------------------------------------------
    !
    cb0  = -8966.90_wp
    cb1  = -2890.53_wp
    cb2  = -77.942_wp
    cb3  = 1.728_wp
    cb4  = -0.0996_wp
    cb5  = 148.0248_wp
    cb6  = 137.1942_wp
    cb7  = 1.62142_wp
    cb8  = -24.4344_wp
    cb9  = -25.085_wp
    cb10 = -0.2474_wp
    cb11 = 0.053105_wp
    !
    ! Set coeff. for dissoc. of water (Dickson and Riley, 1979, eq. 7, coefficient cw2 corrected
    ! from 0.9415 to 0.09415 after pers. commun. to B. Bacastow, 1988)
    ! ---------------------------------------------------------------------------------------------
    !
    cw0 = -13847.26_wp
    cw1 = 148.9652_wp
    cw2 = -23.6521_wp
    cw3 = 118.67_wp
    cw4 = -5.977_wp
    cw5 = 1.0495_wp
    cw6 = -0.01615_wp
    !
    ! Set volumetric solubility constants for o2 in ml/l (Weiss, 1970)
    ! ----------------------------------------------------------------
    !
    ox0 = -58.3877_wp
    ox1 = 85.8079_wp
    ox2 = 23.8439_wp
    ox3 = -0.034892_wp
    ox4 = 0.015568_wp
    ox5 = -0.0019387_wp
    !
    IF(lwp) CALL FLUSH(numout)
    !
    ! Calculate chemical tracers
    ! --------------------------
    !
    CALL compute_chemical_variables
    IF(lwp) CALL FLUSH(numout)
    !
    ! Read atmospheric trace gas concentrations
    ! -----------------------------------------
    !
    call read_atmospheric_concentrations(lwp, numout)
    if(lwp) call flush(numout)
    !
    ! Interpolate atmospheric CO2 concentrations
    ! ------------------------------------------
    !
    CALL interpolate_atmospheric_data
    IF(lwp) CALL FLUSH(numout)
    !
    ! Calculate the temperature-dependence of PFT growth rates
    ! --------------------------------------------------------
    !
    DO jl = jpdia, jpdia+jppft-1
      pcmax(jl) = rn_mumpft(jl)*(1._wp+rn_resphy(jl))/rjjss
    END DO
    !
    ! Fix the sub-surface iron ligand concentration
    ! ---------------------------------------------
    !
    IF (lwp) WRITE (numout,*) " Fixing sub-surface iron ligand concentration "
    !
    do jk = 1, jpk
      do jj = ntsj, ntej
        do ji = ntsi, ntei
          !
          ! between rn_liglat-10 degrees South and rn_liglat degrees South, the subsurface ligand
          ! concentration changes from rn_ligfrn to rn_ligfrs
          maxlig = rn_ligfrs+min(max(gphit(2,jj)+rn_liglat,0._wp),10._wp)/10._wp &
                &  * (rn_ligfrn-rn_ligfrs)
          !
          ! ligz increases from rn_ligdpn (depth in the north) to rn_ligdps (depth in the south)
          ligz  = rn_ligdpn+min(max(-gphit(2,jj)-rn_liglat,0._wp),10._wp)/10._wp &
                & * (rn_ligdps-rn_ligdpn)
          !
          ! ligand concentration (ligfer) is set to 0 at depths shallower than ligz, and to its
          ! (latitude-dependent) maximum below 2*ligz
          ligfer(jj,jk) = max(min(gdept_1d(jk)-ligz,ligz),0._wp)/ligz*maxlig
        end do
      end do
    end do

    IF(lwp) CALL FLUSH(numout)
    !
    ! Initialise the fraction of phyto growth that is supported by NH4 to 1
    ! ---------------------------------------------------------------------
    !
    do jl = jpdia, jpdia+jppft-1
      do jk = 1, jpk
        do jj = ntsj, ntej
          do ji = ntsi, ntei
            dinpft(ji,jj,jk,jl) = tmask(ji,jj,jk)
          end do
        end do
      end do
    end do

    IF(lwp) CALL FLUSH(numout)
    !
    ! Identify the bottom depth
    ! -------------------------
    !
    do jj = ntsj, ntej
      do ji = ntsi, ntei
        ik = mbkt(ji,jj)
        IF(ik > 0) mdept(ji,jj) = gdept_1d(ik)
      end do
    end do

    IF(lwp) CALL FLUSH(numout)
    !
    ! Assign the initial values for the carbonate variables
    ! -----------------------------------------------------
    !
    kitter = 10   !  max number of iterations
    !
    hi = 1e-8_wp
# if defined key_trc_piic
    pihi = 1e-8_wp
# endif
    do jk = 1, jpkm1
      do jj = ntsj, ntej
        do ji = ntsi, ntei
          DO jn = 1, kitter
            bot  = borat(ji,jj,jk)
            h3o  = max(hi(ji,jj,jk),1.E-10_wp)
            dic  = tr(ji,jj,jk,jpdic,Kmm)
            calk = MAX(tr(ji,jj,jk,jptal,Kmm) -                                   &
            &           (akw3(ji,jj,jk)/h3o-h3o+bot/(1._wp+h3o/akb3(ji,jj,jk))),1.E-3_wp)
            ah2  = sqrt((dic-calk)**2+4._wp*(calk*ak23(ji,jj,jk)/ak13(ji,jj,jk))     &
            &           *(2*dic-calk))
            hi(ji,jj,jk)=0.5_wp*ak13(ji,jj,jk)/calk*((dic-calk)+ah2)
# if defined key_trc_piic
            h3o  = max(pihi(ji,jj,jk),1.E-10_wp)
            dic  = tr(ji,jj,jk,jppiic,Kmm)
            calk = tr(ji,jj,jk,jptal,Kmm)-                                        &
            &           (akw3(ji,jj,jk)/h3o-h3o+bot/(1._wp+h3o/akb3(ji,jj,jk)))
            ah2  = sqrt((dic-calk)**2+4._wp*(calk*ak23(ji,jj,jk)/ak13(ji,jj,jk))     &
            &           *(2*dic-calk))
            pihi(ji,jj,jk) = 0.5_wp*ak13(ji,jj,jk)/calk*((dic-calk)+ah2)
# endif
          end do
        end do
      end do
    end do

    !
    IF(lwp) CALL FLUSH(numout)
    !
    ! Initialise further ecosystem and output variables
    ! -------------------------------------------------
    !
    denitr = 0._wp
    out2d  = 0._wp
    out3d  = 0._wp
    xvsink = 0._wp
    !
    ! Don't calculate grazing terms if prfzoo==0.
    grazoo = 0._wp
    delo2  = 0._wp
    !
    ! Set sinking into surface layer to 0.
    snkara  = 0._wp
    snkbfe  = 0._wp
    snkcal  = 0._wp
    snkdsi  = 0._wp
    snkgoc  = 0._wp
    snkgon  = 0._wp
    snkhoc  = 0._wp
    snkpoc  = 0._wp
    snksfe  = 0._wp
    snkufe  = 0._wp
    ngochoc = maxval(nn_sizzoo)
    remsed  = 0._wp
    stofoo(:,:,:,:,1) = 1._wp      !  C:C ratio
    stofoo(:,:,:,:,2) = ferat3  !  Fe:C ratio of tracers that don't have explicit Fe
    !
# if defined key_trc_ch4
    proch1 = 0._wp
    proch2 = 0._wp
    proch3 = 0._wp
    proch4 = 0._wp
    proch5 = 0._wp
# endif
    ncf_fill = -1e35_wp
    IF(lwp) WRITE(numout,*)
    IF(lwp) WRITE(numout,*) "Initialisation of PlankTOM done"
    IF(lwp) WRITE(numout,*) "~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~"
    IF(lwp) WRITE(numout,*) " jpi = ", jpi, " jpj =", jpj, " jpk =", jpk, " numatm =", numatm
    IF(lwp) CALL FLUSH(numout)
    !
  end subroutine initialise_planktom

  subroutine read_atmospheric_concentrations(logging, log_out)

    use sms_planktom, only: nmaxrec, yrco2, sipco2
# if defined key_trc_ch4
    use sms_planktom, only: sipch4
# endif
# if defined key_trc_n2o
    use sms_planktom, only: sipn2o
# endif
# if defined key_trc_cfc11
    use sms_planktom, only: yrcfc, dumco2, sipcfc, sipcfc, sipcfc
# endif

    ! Logging variables
    logical, intent(in) :: logging
    integer, intent(in) :: log_out

    integer :: jl, nutatm

    nutatm = 73

    IF (logging) WRITE (log_out,*) " Reading real atmospheric CO2 option "

    open(nutatm, file="atmco2.dat", action="read")

    do jl = 1, nmaxrec
# if defined key_trc_ch4

      ! read atmospheric CH4 concentration
      read(nutatm, *,END=152) yrco2(jl),sipco2(jl),sipn2o(jl),sipch4(jl)
# else
#   if defined key_trc_n2o

      ! read atmospheric N2O concentration
      read(nutatm, *,END=152) yrco2(jl),sipco2(jl),sipn2o(jl)
#   else
      read(nutatm, *,END=152) yrco2(jl),sipco2(jl)
#   endif
# endif
    end do

    ! read atmospheric CFC concentration
    152   nutatm = 1173
    if(logging) call flush(log_out)
# if defined key_trc_cfc11
    if (logging) write (log_out,*) " Reading atmospheric CFC "
    open(nutatm, file="atmco2cfc.dat", action="read")
    do ji = 1, 336
      read(nutatm, *) yrcfc(jl),dumco2,sipcfc(jl,1,:),sipcfc(jl,2,:),sipcfc(jl,3,:)
    end do

    yearrc = ndastp/10000-int(yrcfc(1))+1

    if(logging) write(log_out,*) " atm CFC11",ndastp,yrcfc(yearrc),sipcfc(yearrc,1,:)
    if(logging) call flush(log_out)
# endif
  end subroutine read_atmospheric_concentrations
end module initialise
