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

# Script for creating weekly plots of variables using breakdowns created during the model run process
# Will only be run at the end of the model run process

tModel  = sys.argv[1]
baseDir = sys.argv[2]

def makeSummaryFromBreakdowns(tmod, modBaseDir):
    
	saveDir = f'/{modBaseDir}/monitor/{tmod}/'
	pathlib.Path(saveDir).mkdir(parents=True, exist_ok=True)
    
	try:
		### Surface weekly
		w = pd.read_csv(f'/{modBaseDir}/{tmod}/breakdown.sur.weekly.dat', sep='\t')
		print('Read surface weekly')
		year = w.year[2:].to_numpy().astype(int)
		week = w.week[2:].to_numpy().astype(int)

		Cflx  = w.Cflx[2:].to_numpy().astype(float)
		Cflx_reg1 = w['Cflx.1'][2:].to_numpy().astype(float)
		Cflx_reg2 = w['Cflx.2'][2:].to_numpy().astype(float)
		Cflx_reg3 = w['Cflx.3'][2:].to_numpy().astype(float)
		Cflx_reg4 = w['Cflx.4'][2:].to_numpy().astype(float)
		Cflx_reg5 = w['Cflx.5'][2:].to_numpy().astype(float)

		### Volume weekly
		w = pd.read_csv(f'/{modBaseDir}/{tmod}/breakdown.vol.weekly.dat', sep='\t')
		print('Read volume weekly')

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

		### Level weekly
		w = pd.read_csv(f'/{modBaseDir}/{tmod}/breakdown.lev.weekly.dat', sep='\t')
		print('Read level weekly')

		EXP    = w.EXP[2:].to_numpy().astype(float)
		EXPCO3 = w.ExpCO3[2:].to_numpy().astype(float)
		SI_FLX = w.sinksil[2:].to_numpy().astype(float)

		### Average weekly
		w = pd.read_csv(f'/{modBaseDir}/{tmod}/breakdown.ave.weekly.dat', sep='\t')
		print('Read average weekly')

		TCHL = w.TChl[2:].to_numpy().astype(float)
		TCHL_reg1 = w['TChl.1'][2:].to_numpy().astype(float)
		TCHL_reg2 = w['TChl.2'][2:].to_numpy().astype(float)
		TCHL_reg3 = w['TChl.3'][2:].to_numpy().astype(float)
		TCHL_reg4 = w['TChl.4'][2:].to_numpy().astype(float)
		TCHL_reg5 = w['TChl.5'][2:].to_numpy().astype(float)

		PO4 = w.PO4[2:].to_numpy().astype(float)
		NO3 = w.NO3[2:].to_numpy().astype(float)
		Fer = w.Fer[2:].to_numpy().astype(float)
		Si  = w.Si[2:].to_numpy().astype(float)
		O2  = w.O2[2:].to_numpy().astype(float)

		nFer = Fer * 1000 # convert units from micromoles to nanomoles
		nPO4 = PO4 / 122  # adjustment for units

		pCO2 = w.pCO2[2:].to_numpy().astype(float)
		pCO2_reg1 = w['pCO2.1'][2:].to_numpy().astype(float)
		pCO2_reg2 = w['pCO2.2'][2:].to_numpy().astype(float)
		pCO2_reg3 = w['pCO2.3'][2:].to_numpy().astype(float)
		pCO2_reg4 = w['pCO2.4'][2:].to_numpy().astype(float)
		pCO2_reg5 = w['pCO2.5'][2:].to_numpy().astype(float)

		SST = w.tos[2:].to_numpy().astype(float)
		SSS = w.sos[2:].to_numpy().astype(float)
		MLD = w.mldr10_1[2:].to_numpy().astype(float)

		ICE  = w.icethic[2:].to_numpy().astype(float)
		SNOW = w.snwthic[2:].to_numpy().astype(float)

		### Integration weekly
		w = pd.read_csv(f'/{modBaseDir}/{tmod}/breakdown.int.weekly.dat', sep='\t')
		print('Read integration weekly')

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
	
		weeks = []
		for i in range (0,len(year)):
			str1 = str(year[i])
			str2 = str(week[i]).zfill(2)
			weeks.append(str1 + '-' + str2)

		ticks = round(len(weeks) / 13)

		### Creating weekly figures for ecosystem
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

		ax1.plot(weeks, Cflx, "b"); ax1.set_title('Surface Cflx [PgCarbonPerYr]');
		ax2.plot(weeks, TCHL, "r"); ax2.set_title('Average Surface TChl [ug Chl/L]');
		ax3.plot(weeks, SPT,  "y"); ax3.set_title('Total Volume of Secondary Production [PgCarbonPerYr]');

		ax4.plot(weeks, PPT,      "g"); ax4.set_title('Total Volume of PP C [PgCarbonPerYr]');
		ax5.plot(weeks, PROCACO3, "g"); ax5.set_title('Total Volume of PP CaCO3 [PgCarbonPerYr]');
		ax6.plot(weeks, PROBSI,   "g"); ax6.set_title('Total Volume of PP Si [PgCarbonPerYr]');

		ax7.plot(weeks, EXP,    "m"); ax7.set_title('Export at 100m depth [PgCarbonPerYr]');
		ax8.plot(weeks, EXPCO3, "m"); ax8.set_title('CaCO3 flux at 100m depth [PgCarbonPerYr]');
		ax9.plot(weeks, SI_FLX, "m"); ax9.set_title('Si flux at 100m depth [PgCarbonPerYr]');

		for ax in [ax1, ax2, ax3, ax4, ax5, ax6, ax7, ax8, ax9]:
			ax.grid(linestyle='--', linewidth=0.25);
			ax.tick_params(axis='x', labelrotation=45)
			ax.xaxis.set_major_locator(ticker.MultipleLocator(ticks));

		y1 = 0.2921;         ax2.axhline(y1,     color='k', linestyle='dashed', alpha=0.75)         # TCHL
		y1 = 51;  y2 = 65;   ax4.axhspan(y1, y2, color='k', alpha=0.25, fill=0, lw=0, hatch='\\\\') # PPT
		y1 = 7.8; y2 = 12.2; ax7.axhspan(y1, y2, color='k', alpha=0.25, fill=0, lw=0, hatch='\\\\') # EXP
		y1 = 0.6; y2 = 1.1;  ax8.axhspan(y1, y2, color='black', alpha=0.25, fill=0, lw=0, hatch='\\\\', label="observation range") # EXP CaCO3
		y1 = 3.4;            ax9.axhline(y1,     color='k', linestyle='dashed', alpha=0.75, label="observation value") # SI flux

		plt.tight_layout()
		fig.savefig(f'{saveDir}/{tmod}_summary_weekly_ecosystem.jpg')
		print(f'Created ecosystem weekly summary figure for {tmod}')

		# Create seasonality figures for CFLX
		ratio = 2
		fig = plt.figure()
		fig.set_figheight(5*ratio) # rows
		fig.set_figwidth(11*ratio) # columns

		ax1 = plt.subplot2grid(shape=(5,11), loc=(0,0), rowspan=3, colspan=5)
		ax2 = plt.subplot2grid(shape=(5,11), loc=(3,0), rowspan=2, colspan=5)

		ax3 = plt.subplot2grid(shape=(5,11), loc=(0,5), colspan=3)
		ax4 = plt.subplot2grid(shape=(5,11), loc=(1,5), colspan=3, sharey=ax3)
		ax5 = plt.subplot2grid(shape=(5,11), loc=(2,5), colspan=3, sharey=ax3)
		ax6 = plt.subplot2grid(shape=(5,11), loc=(3,5), colspan=3, sharey=ax3)
		ax7 = plt.subplot2grid(shape=(5,11), loc=(4,5), colspan=3, sharey=ax3)

		for ax in [ax1, ax3, ax4, ax5, ax6, ax7]:
			ax.axhline(color='black', linewidth=0.5)

		wk = np.arange(52)

		l1, = ax1.plot(weeks, Cflx, "b", label = "global average"); ax1.set_title('Surface Cflx (global) [PgC/yr]')
		ax1.plot(weeks, Cflx_reg1, "r", linewidth = 0.5);
		ax1.plot(weeks, Cflx_reg2, "g", linewidth = 0.5);
		ax1.plot(weeks, Cflx_reg3, "m", linewidth = 0.5);
		ax1.plot(weeks, Cflx_reg4, "y", linewidth = 0.5);
		ax1.plot(weeks, Cflx_reg5, "c", linewidth = 0.5);

		ax2.plot(wk, Cflx[-52:], "b", label = "global average");

		l3, = ax3.plot(wk, Cflx_reg1[-52:], "r", label = '45N - 90N'); ax3.set_title('Surface Cflx (regional) [PgC/yr]')
		l4, = ax4.plot(wk, Cflx_reg2[-52:], "g", label = '15N - 45N');
		l5, = ax5.plot(wk, Cflx_reg3[-52:], "m", label = '15S - 15N');
		l6, = ax6.plot(wk, Cflx_reg4[-52:], "y", label = '45S - 15S');
		l7, = ax7.plot(wk, Cflx_reg5[-52:], "c", label = '90S - 45S');	

		lines = [l1, l3, l4, l5, l6, l7]
		labels = ['global average', '45N-90N', '15N-45N', '15S-15N', '45S-15S', '90S-45S']

		ax1.legend(lines, labels, loc='upper right')
		
		ax1.grid(linestyle='--', linewidth=0.25)
		ax1.xaxis.set_major_locator(ticker.MultipleLocator(ticks));

		for ax in [ax2, ax3, ax4, ax5, ax6, ax7]:
			ax.legend(loc='upper right')
			ax.xaxis.set_major_locator(ticker.MultipleLocator(4));
			ax.grid(linestyle='--', linewidth=0.25)

		plt.tight_layout()
		fig.savefig(f'{saveDir}/{tmod}_summary_seasonality_cflx.jpg')
		print(f'Created Cflx seasonality summary figure for {tmod}')

		# Create seasonality figures for TCHL
		ratio = 2
		fig = plt.figure()
		fig.set_figheight(5*ratio) # rows
		fig.set_figwidth(11*ratio) # columns

		ax1 = plt.subplot2grid(shape=(5,11), loc=(0,0), rowspan=3, colspan=5)
		ax2 = plt.subplot2grid(shape=(5,11), loc=(3,0), rowspan=2, colspan=5)

		ax3 = plt.subplot2grid(shape=(5,11), loc=(0,5), colspan=3)
		ax4 = plt.subplot2grid(shape=(5,11), loc=(1,5), colspan=3, sharey=ax3)
		ax5 = plt.subplot2grid(shape=(5,11), loc=(2,5), colspan=3, sharey=ax3)
		ax6 = plt.subplot2grid(shape=(5,11), loc=(3,5), colspan=3, sharey=ax3)
		ax7 = plt.subplot2grid(shape=(5,11), loc=(4,5), colspan=3, sharey=ax3)

		for ax in [ax1, ax3, ax4, ax5, ax6, ax7]:
			ax.axhline(linestyle='--', linewidth=0.25)

		wk = np.arange(52)
		try:
			l1, = ax1.plot(weeks, TCHL, "b", label = "global average"); ax1.set_title('Average Surface TChl (global) [ug Chl/L]')
			ax1.plot(weeks, TCHL_reg1, "r", linewidth = 0.5);
			ax1.plot(weeks, TCHL_reg2, "g", linewidth = 0.5);
			ax1.plot(weeks, TCHL_reg3, "m", linewidth = 0.5);
			ax1.plot(weeks, TCHL_reg4, "y", linewidth = 0.5);
			ax1.plot(weeks, TCHL_reg5, "c", linewidth = 0.5);

			ax2.plot(wk, TCHL[-52:], "b", label = "global average");

			l3, = ax3.plot(wk, TCHL_reg1[-52:], "r", label = '45N - 90N'); ax3.set_title('Average Surface TChl (regional) [ug Chl/L]')
			l4, = ax4.plot(wk, TCHL_reg2[-52:], "g", label = '15N - 45N');
			l5, = ax5.plot(wk, TCHL_reg3[-52:], "m", label = '15S - 15N');
			l6, = ax6.plot(wk, TCHL_reg4[-52:], "y", label = '45S - 15S');
			l7, = ax7.plot(wk, TCHL_reg5[-52:], "c", label = '90S - 45S');	

			lines = [l1, l3, l4, l5, l6, l7]
			labels = ['global average', '45N-90N', '15N-45N', '15S-15N', '45S-15S', '90S-45S']
		except:
			print("No TCHL plots made")

		ax1.legend(lines, labels, loc='upper right')
		
		ax1.grid(linestyle='--', linewidth=0.25)
		ax1.xaxis.set_major_locator(ticker.MultipleLocator(ticks));

		for ax in [ax2, ax3, ax4, ax5, ax6, ax7]:
			ax.legend(loc='upper right')
			ax.xaxis.set_major_locator(ticker.MultipleLocator(4));
			ax.grid(linestyle='--', linewidth=0.25)

		plt.tight_layout()
		fig.savefig(f'{saveDir}/{tmod}_summary_seasonality_tchl.jpg')
		print(f'Created TChl seasonality summary figure for {tmod}')

		### Creating weekly figures for PFTs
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

		ax1.plot(weeks, COC, "b"); ax1.set_title('Coccolithophores integrated over top 200m [PgCarbon]');
		ax2.plot(weeks, DIA, "r"); ax2.set_title('Diatoms integrated over top 200m [PgCarbon]');
		ax3.plot(weeks, FIX, "g"); ax3.set_title('N2-fixers integrated over top 200m [PgCarbon]');
		ax4.plot(weeks, MIX, "m"); ax4.set_title('Mixed phytoplankton integrated over top 200m [PgCarbon]');
		ax5.plot(weeks, PHA, "y"); ax5.set_title('Phaeocystis integrated over top 200m [PgCarbon]');
		ax6.plot(weeks, PIC, "c"); ax6.set_title('Picophytoplankton integrated over top 200m [PgCarbon]');

		ax7.plot(weeks, BAC, "b"); ax7.set_title('Bacteria integrated over top 200m [PgCarbon]');
		ax8.plot(weeks, GEL, "r"); ax8.set_title('Jellyfish integrated over top 200m [PgCarbon]');
		ax9.plot(weeks, CRU, "g"); ax9.set_title('Crustaceans integrated over top 200m [PgCarbon]');
		ax10.plot(weeks, MES, "m"); ax10.set_title('Mesozooplankton integrated over top 200m [PgCarbon]');
		ax11.plot(weeks, PRO, "y"); ax11.set_title('Microzooplankton integrated over top 200m [PgCarbon]');
		ax12.plot(weeks, PTE, "c"); ax12.set_title('Pteropods integrated over top 200m [PgCarbon]');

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
			ax.xaxis.set_major_locator(ticker.MultipleLocator(ticks));
			ax.set_ylim(bottom=0)

		# Fix the upper limiter for GEL
		ax8.set_ylim(0, 1.0)

		plt.tight_layout()
		fig.savefig(f'{saveDir}/{tmod}_summary_weekly_pfts.jpg')
		print(f'Created pfts weekly summary figure for {tmod}')

		### Creating weekly figures for nutrients
		ratio = 2
		fig = plt.figure()
		fig.set_figheight(4*ratio)
		fig.set_figwidth(12*ratio)

		ax1 = plt.subplot2grid(shape=(4,12), loc=(0,0), rowspan=2, colspan=3)
		ax2 = plt.subplot2grid(shape=(4,12), loc=(0,3), rowspan=2, colspan=3)
		ax3 = plt.subplot2grid(shape=(4,12), loc=(0,6), rowspan=2, colspan=3)
		ax4 = plt.subplot2grid(shape=(4,12), loc=(2,0), rowspan=2, colspan=3)
		ax5 = plt.subplot2grid(shape=(4,12), loc=(2,3), rowspan=2, colspan=3)

		ax1.plot(weeks, nPO4, "b"); ax1.set_title('Average Surface Phosphate [umol/L]');
		ax2.plot(weeks, NO3,  "r"); ax2.set_title('Average Surface Nitrates [umol/L]');
		ax3.plot(weeks, nFer, "g"); ax3.set_title('Average Surface Iron [nmol/L]');
		ax4.plot(weeks, Si,   "m"); ax4.set_title('Average Surface Silica [umol/L]');
		ax5.plot(weeks, O2,   "y"); ax5.set_title('Average Surface Oxygen [umol/L]');

		for ax in [ax1, ax2, ax3, ax4, ax5]:
			ax.grid(linestyle='--', linewidth=0.25);
			ax.tick_params(axis='x', labelrotation=45)
			ax.xaxis.set_major_locator(ticker.MultipleLocator(ticks));

		for ax in [ax1, ax2, ax3, ax4]:
			ax.set_ylim(bottom=0);	

		y1 = 0.530; ax1.axhline(y1, color='k', linestyle='dashed', alpha=0.75) # PO4
		y1 = 5.152; ax2.axhline(y1, color='k', linestyle='dashed', alpha=0.75) # NO3
		y1 = 0.212; ax3.axhline(y1, color='k', linestyle='dashed', alpha=0.75) # FER
		y1 = 7.485; ax4.axhline(y1, color='k', linestyle='dashed', alpha=0.75) # Sil
		y1 = 251.1; ax5.axhline(y1, color='k', linestyle='dashed', alpha=0.75) # O2

		plt.tight_layout()
		fig.savefig(f'{saveDir}/{tmod}_summary_weekly_nutrients.jpg')
		print(f'Created nutrients weekly summary figure for {tmod}')

		### Set up figures and axes for pCO2 summary
		ratio = 2
		fig = plt.figure()
		fig.set_figheight(5*ratio) # rows
		fig.set_figwidth(11*ratio) # columns

		ax1 = plt.subplot2grid(shape=(5,11), loc=(0,0), rowspan=3, colspan=5)
		ax2 = plt.subplot2grid(shape=(5,11), loc=(3,0), rowspan=2, colspan=5)

		ax3 = plt.subplot2grid(shape=(5,11), loc=(0,5), colspan=3)
		ax4 = plt.subplot2grid(shape=(5,11), loc=(1,5), colspan=3, sharey=ax3)
		ax5 = plt.subplot2grid(shape=(5,11), loc=(2,5), colspan=3, sharey=ax3)
		ax6 = plt.subplot2grid(shape=(5,11), loc=(3,5), colspan=3, sharey=ax3)
		ax7 = plt.subplot2grid(shape=(5,11), loc=(4,5), colspan=3, sharey=ax3)

		wk = np.arange(52)

		l1, = ax1.plot(weeks, pCO2, "b", label = "global average"); ax1.set_title('Average Surface pCO2 (global) [ppm]')
		ax1.plot(weeks, pCO2_reg1, "r", linewidth = 0.5);
		ax1.plot(weeks, pCO2_reg2, "g", linewidth = 0.5);
		ax1.plot(weeks, pCO2_reg3, "m", linewidth = 0.5);
		ax1.plot(weeks, pCO2_reg4, "y", linewidth = 0.5);
		ax1.plot(weeks, pCO2_reg5, "c", linewidth = 0.5);

		ax2.plot(wk, pCO2[-52:], "b", label = "global average"); #ax2.set_xlim(left = 0)

		l3, = ax3.plot(wk, pCO2_reg1[-52:], "r", label = '45N - 90N'); ax3.set_title('Average Surface pCO2 (regional) [ppm]')
		l4, = ax4.plot(wk, pCO2_reg2[-52:], "g", label = '15N - 45N');
		l5, = ax5.plot(wk, pCO2_reg3[-52:], "m", label = '15S - 15N');
		l6, = ax6.plot(wk, pCO2_reg4[-52:], "y", label = '45S - 15S');
		l7, = ax7.plot(wk, pCO2_reg5[-52:], "c", label = '90S - 45S');	

		lines = [l1, l3, l4, l5, l6, l7]
		labels = ['global average', '45N-90N', '15N-45N', '15S-15N', '45S-15S', '90S-45S']

		ax1.legend(lines, labels, loc='upper right')
		
		ax1.grid(linestyle='--', linewidth=0.25)
		ax1.xaxis.set_major_locator(ticker.MultipleLocator(ticks));

		for ax in [ax2, ax3, ax4, ax5, ax6, ax7]:
			ax.legend(loc='upper right')
			ax.xaxis.set_major_locator(ticker.MultipleLocator(4));
			ax.grid(linestyle='--', linewidth=0.25)

		plt.tight_layout()
		fig.savefig(f'{saveDir}/{tmod}_summary_weekly_pco2.jpg')
		print(f'Created pCO2 weekly summary figure for {tmod}')

		### Creating weekly figures for physics
		ratio = 2
		fig = plt.figure()
		fig.set_figheight(2*ratio)
		fig.set_figwidth(12*ratio)

		ax1 = plt.subplot2grid(shape=(2,12), loc=(0,0), rowspan=2, colspan=3)
		ax2 = plt.subplot2grid(shape=(2,12), loc=(0,3), rowspan=2, colspan=3)
		ax3 = plt.subplot2grid(shape=(2,12), loc=(0,6), rowspan=2, colspan=3)

		ax1.plot(weeks, SST, "b"); ax1.set_title('Average Sea Surface Temperature [degC]');
		ax2.plot(weeks, SSS, "r"); ax2.set_title('Average Sea Surface Salinity [1e-3]');
		ax3.plot(weeks, MLD, "g"); ax3.set_title('Average Mixed Layer Depth [m]');

		for ax in [ax1, ax2, ax3]:
			ax.grid(linestyle='--', linewidth=0.25);
			ax.tick_params(axis='x', labelrotation=45)
			ax.xaxis.set_major_locator(ticker.MultipleLocator(ticks));

		plt.tight_layout()
		fig.savefig(f'{saveDir}/{tmod}_summary_weekly_physics.jpg')
		print(f'Created physics weekly summary figure for {tmod}')

		### Creating weekly figures for ice
		ratio = 2
		fig = plt.figure()
		fig.set_figheight(2*ratio)
		fig.set_figwidth(9*ratio)

		ax1 = plt.subplot2grid(shape=(2,9), loc=(0,0), rowspan=2, colspan=3)
		ax2 = plt.subplot2grid(shape=(2,9), loc=(0,3), rowspan=2, colspan=3)

		ax1.plot(weeks, ICE,  "b"); ax1.set_title('Average Ice Thickness [m]');
		ax2.plot(weeks, SNOW, "r"); ax2.set_title('Average Snow Thickness [m]');

		for ax in [ax1, ax2]:
			ax.grid(linestyle='--', linewidth=0.25);
			ax.tick_params(axis='x', labelrotation=45)
			ax.xaxis.set_major_locator(ticker.MultipleLocator(ticks));

		plt.tight_layout()
		fig.savefig(f'{saveDir}/{tmod}_summary_weekly_ice.jpg')
		print(f'Created ice weekly summary figure for {tmod}')

	except:
		print('Oops, something went awry')

# Run summary on input model
makeSummaryFromBreakdowns(tModel, baseDir)
