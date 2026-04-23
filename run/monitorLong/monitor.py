#!/usr/bin/env python3

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pathlib
import sys
import calendar
import matplotlib.ticker as ticker

# Script for creating annual plots of variables using breakdowns created during the model run process
# Will only be run at the end of the model run process

tModel  = sys.argv[1]
baseDir = sys.argv[2]

def makeSummaryFromBreakdowns(tmod, modBaseDir):
    
	saveDir = f'/{modBaseDir}/monitor/{tmod}/'
	pathlib.Path(saveDir).mkdir(parents=True, exist_ok=True)
    
	try:
		### Surface annual
		w = pd.read_csv(f'/{modBaseDir}/{tmod}/breakdown.sur.annual.dat', sep='\t')
		print('Read surface annual')

		year = w.year[2:].to_numpy().astype(int)
		Cflx  = w.Cflx[2:].to_numpy().astype(float)

		### Volume annual
		w = pd.read_csv(f'/{modBaseDir}/{tmod}/breakdown.vol.annual.dat', sep='\t')
		print('Read volume annual')

		PPT = w.PPT[2:].to_numpy().astype(float)
		PROARA = w.proara[2:].to_numpy().astype(float)
		PROCOC = w.prococ[2:].to_numpy().astype(float)
		PROBSI = w.probsi[2:].to_numpy().astype(float)

		PROCACO3 = PROARA + PROCOC

		GRACRU = w.GRACRU[2:].to_numpy().astype(float)
		GRAGEL = w.GRAGEL[2:].to_numpy().astype(float)
		GRAMES = w.GRAMES[2:].to_numpy().astype(float)
		GRAPRO = w.GRAPRO[2:].to_numpy().astype(float)
		GRAPTE = w.GRAPTE[2:].to_numpy().astype(float)

		SPT = GRACRU + GRAGEL + GRAMES + GRAPRO + GRAPTE

		### Level annual
		w = pd.read_csv(f'/{modBaseDir}/{tmod}/breakdown.lev.annual.dat', sep='\t')
		print('Read level annual')

		EXP    = w.EXP[2:].to_numpy().astype(float)
		EXPCO3 = w.ExpCO3[2:].to_numpy().astype(float)
		SI_FLX = w.sinksil[2:].to_numpy().astype(float)

		### Average annual
		w = pd.read_csv(f'/{modBaseDir}/{tmod}/breakdown.ave.annual.dat', sep='\t')
		print('Read average annual')

		TCHL = w.TChl[2:].to_numpy().astype(float)

		PO4 = w.PO4[2:].to_numpy().astype(float)
		NO3 = w.NO3[2:].to_numpy().astype(float)
		Fer = w.Fer[2:].to_numpy().astype(float)
		Si  = w.Si[2:].to_numpy().astype(float)
		O2  = w.O2[2:].to_numpy().astype(float)

		nFer = Fer * 1000 # convert units from micromoles to nanomoles
		nPO4 = PO4 / 122  # adjustment for units

		SST = w.tos[2:].to_numpy().astype(float)
		SSS = w.sos[2:].to_numpy().astype(float)
		MLD = w.mldr10_1[2:].to_numpy().astype(float)

		ICE  = w.icethic[2:].to_numpy().astype(float)
		SNOW = w.snwthic[2:].to_numpy().astype(float)

		### Integration annual
		w = pd.read_csv(f'/{modBaseDir}/{tmod}/breakdown.int.annual.dat', sep='\t')
		print('Read integration annual')

		COC = w.COC[2:].to_numpy().astype(float)
		DIA = w.DIA[2:].to_numpy().astype(float)
		FIX = w.FIX[2:].to_numpy().astype(float)
		MIX = w.MIX[2:].to_numpy().astype(float)
		PHA = w.PHA[2:].to_numpy().astype(float)
		PIC = w.PIC[2:].to_numpy().astype(float)

		BAC = w.BAC[2:].to_numpy().astype(float)
		GEL = w.GEL[2:].to_numpy().astype(float)
		CRU = w.CRU[2:].to_numpy().astype(float)
		MES = w.MES[2:].to_numpy().astype(float)
		PRO = w.PRO[2:].to_numpy().astype(float)
		PTE = w.PTE[2:].to_numpy().astype(float)
	
		### Creating annual figures for ecosystem
		ratio = 2
		fig = plt.figure()
		fig.set_figheight(6*ratio)
		fig.set_figwidth(12*ratio)

		ax1 = plt.subplot2grid(shape=(6,12), loc=(0,0), rowspan=2, colspan=3)
		ax2 = plt.subplot2grid(shape=(6,12), loc=(0,3), rowspan=2, colspan=3)
		ax3 = plt.subplot2grid(shape=(6,12), loc=(0,6), rowspan=2, colspan=3)
		ax4 = plt.subplot2grid(shape=(6,12), loc=(2,0), rowspan=2, colspan=3)
		ax5 = plt.subplot2grid(shape=(6,12), loc=(2,3), rowspan=2, colspan=3)
		ax6 = plt.subplot2grid(shape=(6,12), loc=(2,6), rowspan=2, colspan=3)
		ax7 = plt.subplot2grid(shape=(6,12), loc=(4,0), rowspan=2, colspan=3)
		ax8 = plt.subplot2grid(shape=(6,12), loc=(4,3), rowspan=2, colspan=3)
		ax9 = plt.subplot2grid(shape=(6,12), loc=(4,6), rowspan=2, colspan=3)

		ax1.plot(year, Cflx, "b"); ax1.set_title('Surface Cflx [PgCarbonPerYr]');
		ax2.plot(year, TCHL, "r"); ax2.set_title('Average Surface TChl [ug Chl/L]');
		ax3.plot(year, SPT,  "y"); ax3.set_title('Total Volume of Secondary Production [PgCarbonPerYr]');

		ax4.plot(year, PPT,      "g"); ax4.set_title('Total Volume of PP C [PgCarbonPerYr]');
		ax5.plot(year, PROCACO3, "g"); ax5.set_title('Total Volume of PP CaCO3 [PgCarbonPerYr]');
		ax6.plot(year, PROBSI,   "g"); ax6.set_title('Total Volume of PP Si [PgCarbonPerYr]');

		ax7.plot(year, EXP,    "m"); ax7.set_title('Export at 100m depth [PgCarbonPerYr]');
		ax8.plot(year, EXPCO3, "m"); ax8.set_title('CaCO3 flux at 100m depth [PgCarbonPerYr]');
		ax9.plot(year, SI_FLX, "m"); ax9.set_title('Si flux at 100m depth [PgCarbonPerYr]');

		for ax in [ax1, ax2, ax3, ax4, ax5, ax6, ax7, ax8, ax9]:
			ax.grid(linestyle='--', linewidth=0.25);
			ax.tick_params(axis='x', labelrotation=45)

		y1 = 0.2921;         ax2.axhline(y1,     color='k', linestyle='dashed', alpha=0.75)         # TCHL
		y1 = 51;  y2 = 65;   ax4.axhspan(y1, y2, color='k', alpha=0.25, fill=0, lw=0, hatch='\\\\') # PPT
		y1 = 7.8; y2 = 12.2; ax7.axhspan(y1, y2, color='k', alpha=0.25, fill=0, lw=0, hatch='\\\\') # EXP
		y1 = 0.6; y2 = 1.1;  ax8.axhspan(y1, y2, color='black', alpha=0.25, fill=0, lw=0, hatch='\\\\', label="observation range") # EXP CaCO3
		y1 = 3.4;            ax9.axhline(y1,     color='k', linestyle='dashed', alpha=0.75, label="observation value") # SI flux

		plt.tight_layout()
		fig.savefig(f'{saveDir}/{tmod}_summary_annual_ecosystem.jpg')
		print(f'Created ecosystem annual summary figure for {tmod}')

		### Creating annual figures for PFTs
		ratio = 2
		fig = plt.figure()
		fig.set_figheight(8*ratio)
		fig.set_figwidth(12*ratio)

		ax1  = plt.subplot2grid(shape=(8,12), loc=(0,0), rowspan=2, colspan=3)
		ax2  = plt.subplot2grid(shape=(8,12), loc=(0,3), rowspan=2, colspan=3)
		ax3  = plt.subplot2grid(shape=(8,12), loc=(0,6), rowspan=2, colspan=3)
		ax4  = plt.subplot2grid(shape=(8,12), loc=(0,9), rowspan=2, colspan=3)
		ax5  = plt.subplot2grid(shape=(8,12), loc=(2,0), rowspan=2, colspan=3)
		ax6  = plt.subplot2grid(shape=(8,12), loc=(2,3), rowspan=2, colspan=3)

		ax7  = plt.subplot2grid(shape=(8,12), loc=(4,0), rowspan=2, colspan=3)
		ax8  = plt.subplot2grid(shape=(8,12), loc=(4,3), rowspan=2, colspan=3)
		ax9  = plt.subplot2grid(shape=(8,12), loc=(4,6), rowspan=2, colspan=3)
		ax10 = plt.subplot2grid(shape=(8,12), loc=(4,9), rowspan=2, colspan=3)
		ax11 = plt.subplot2grid(shape=(8,12), loc=(6,0), rowspan=2, colspan=3)
		ax12 = plt.subplot2grid(shape=(8,12), loc=(6,3), rowspan=2, colspan=3)

		ax1.plot(year, COC, "b"); ax1.set_title('Coccolithophores integrated over top 200m [PgCarbon]');
		ax2.plot(year, DIA, "r"); ax2.set_title('Diatoms integrated over top 200m [PgCarbon]');
		ax3.plot(year, FIX, "g"); ax3.set_title('N2-fixers integrated over top 200m [PgCarbon]');
		ax4.plot(year, MIX, "m"); ax4.set_title('Mixed phytoplankton integrated over top 200m [PgCarbon]');
		ax5.plot(year, PHA, "y"); ax5.set_title('Phaeocystis integrated over top 200m [PgCarbon]');
		ax6.plot(year, PIC, "c"); ax6.set_title('Picophytoplankton integrated over top 200m [PgCarbon]');

		ax7.plot(year, BAC, "b"); ax7.set_title('Bacteria integrated over top 200m [PgCarbon]');
		ax8.plot(year, GEL, "r"); ax8.set_title('Jellyfish integrated over top 200m [PgCarbon]');
		ax9.plot(year, CRU, "g"); ax9.set_title('Crustaceans integrated over top 200m [PgCarbon]');
		ax10.plot(year, MES, "m"); ax10.set_title('Mesozooplankton integrated over top 200m [PgCarbon]');
		ax11.plot(year, PRO, "y"); ax11.set_title('Microzooplankton integrated over top 200m [PgCarbon]');
		ax12.plot(year, PTE, "c"); ax12.set_title('Pteropods integrated over top 200m [PgCarbon]');

		# Add in shaded regions for observations
		y1 = 0.001; y2 = 0.032; ax1.axhspan(y1, y2, color='k', alpha=0.25, fill=0, lw=0, hatch='\\\\') # COC
		y1 = 0.013; y2 = 0.75;  ax2.axhspan(y1, y2, color='k', alpha=0.25, fill=0, lw=0, hatch='\\\\') # DIA
		y1 = 0.008; y2 = 0.12;  ax3.axhspan(y1, y2, color='k', alpha=0.25, fill=0, lw=0, hatch='\\\\') # FIX
		y1 = 0.11;  y2 = 0.69;  ax5.axhspan(y1, y2, color='k', alpha=0.25, fill=0, lw=0, hatch='\\\\') # PHA
		y1 = 0.28;  y2 = 0.52;  ax6.axhspan(y1, y2, color='k', alpha=0.25, fill=0, lw=0, hatch='\\\\') # PIC

		y1 = 0.25;  y2 = 0.26;  ax7.axhspan(y1, y2, color='k', alpha=0.25, fill=0, lw=0, hatch='\\\\') # BAC
		y1 = 0.10;  y2 = 3.11;  ax8.axhspan(y1, y2, color='k', alpha=0.25, fill=0, lw=0, hatch='\\\\') # GEL
		y1 = 0.01;  y2 = 0.64;  ax9.axhspan(y1, y2, color='k', alpha=0.25, fill=0, lw=0, hatch='\\\\') # CRU
		y1 = 0.21;  y2 = 0.34; ax10.axhspan(y1, y2, color='k', alpha=0.25, fill=0, lw=0, hatch='\\\\') # MES
		y1 = 0.10;  y2 = 0.37; ax11.axhspan(y1, y2, color='k', alpha=0.25, fill=0, lw=0, hatch='\\\\') # PRO

		for ax in [ax1, ax2, ax3, ax4, ax5, ax6, ax7, ax8, ax9, ax10, ax11, ax12]:
			ax.grid(linestyle='--', linewidth=0.25);
			ax.tick_params(axis='x', labelrotation=45)
			ax.set_ylim(bottom=0)

		# Fix the upper limiter for GEL
		ax8.set_ylim(0, 1.0)

		plt.tight_layout()
		fig.savefig(f'{saveDir}/{tmod}_summary_annual_pfts.jpg')
		print(f'Created pfts annual summary figure for {tmod}')

		### Creating annual figures for nutrients
		ratio = 2
		fig = plt.figure()
		fig.set_figheight(4*ratio)
		fig.set_figwidth(12*ratio)

		ax1 = plt.subplot2grid(shape=(4,12), loc=(0,0), rowspan=2, colspan=3)
		ax2 = plt.subplot2grid(shape=(4,12), loc=(0,3), rowspan=2, colspan=3)
		ax3 = plt.subplot2grid(shape=(4,12), loc=(0,6), rowspan=2, colspan=3)
		ax4 = plt.subplot2grid(shape=(4,12), loc=(2,0), rowspan=2, colspan=3)
		ax5 = plt.subplot2grid(shape=(4,12), loc=(2,3), rowspan=2, colspan=3)

		ax1.plot(year, nPO4, "b"); ax1.set_title('Average Surface Phosphate [umol/L]');
		ax2.plot(year, NO3,  "r"); ax2.set_title('Average Surface Nitrates [umol/L]');
		ax3.plot(year, nFer, "g"); ax3.set_title('Average Surface Iron [nmol/L]');
		ax4.plot(year, Si,   "m"); ax4.set_title('Average Surface Silica [umol/L]');
		ax5.plot(year, O2,   "y"); ax5.set_title('Average Surface Oxygen [umol/L]');

		for ax in [ax1, ax2, ax3, ax4, ax5]:
			ax.grid(linestyle='--', linewidth=0.25);
			ax.tick_params(axis='x', labelrotation=45)

		for ax in [ax1, ax2, ax3, ax4]:
			ax.set_ylim(bottom=0);	

		y1 = 0.530; ax1.axhline(y1, color='k', linestyle='dashed', alpha=0.75) # PO4
		y1 = 5.152; ax2.axhline(y1, color='k', linestyle='dashed', alpha=0.75) # NO3
		y1 = 0.212; ax3.axhline(y1, color='k', linestyle='dashed', alpha=0.75) # FER
		y1 = 7.485; ax4.axhline(y1, color='k', linestyle='dashed', alpha=0.75) # Sil
		y1 = 251.1; ax5.axhline(y1, color='k', linestyle='dashed', alpha=0.75) # O2

		plt.tight_layout()
		fig.savefig(f'{saveDir}/{tmod}_summary_annual_nutrients.jpg')
		print(f'Created nutrients annual summary figure for {tmod}')

		### Creating annual figures for physics
		ratio = 2
		fig = plt.figure()
		fig.set_figheight(2*ratio)
		fig.set_figwidth(12*ratio)

		ax1 = plt.subplot2grid(shape=(2,12), loc=(0,0), rowspan=2, colspan=3)
		ax2 = plt.subplot2grid(shape=(2,12), loc=(0,3), rowspan=2, colspan=3)
		ax3 = plt.subplot2grid(shape=(2,12), loc=(0,6), rowspan=2, colspan=3)

		ax1.plot(year, SST, "b"); ax1.set_title('Average Sea Surface Temperature [degC]');
		ax2.plot(year, SSS, "r"); ax2.set_title('Average Sea Surface Salinity [1e-3]');
		ax3.plot(year, MLD, "g"); ax3.set_title('Average Mixed Layer Depth [m]');

		for ax in [ax1, ax2, ax3]:
			ax.grid(linestyle='--', linewidth=0.25);
			ax.tick_params(axis='x', labelrotation=45)

		plt.tight_layout()
		fig.savefig(f'{saveDir}/{tmod}_summary_annual_physics.jpg')
		print(f'Created physics annual summary figure for {tmod}')

		### Creating annual figures for ice
		ratio = 2
		fig = plt.figure()
		fig.set_figheight(2*ratio)
		fig.set_figwidth(9*ratio)

		ax1 = plt.subplot2grid(shape=(2,9), loc=(0,0), rowspan=2, colspan=3)
		ax2 = plt.subplot2grid(shape=(2,9), loc=(0,3), rowspan=2, colspan=3)

		ax1.plot(year, ICE,  "b"); ax1.set_title('Average Ice Thickness [m]');
		ax2.plot(year, SNOW, "r"); ax2.set_title('Average Snow Thickness [m]');

		for ax in [ax1, ax2]:
			ax.grid(linestyle='--', linewidth=0.25);
			ax.tick_params(axis='x', labelrotation=45)

		plt.tight_layout()
		fig.savefig(f'{saveDir}/{tmod}_summary_annual_ice.jpg')
		print(f'Created ice annual summary figure for {tmod}')

	except:
		print('Oops, something went awry')

# Run summary on input model
makeSummaryFromBreakdowns(tModel, baseDir)
