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
		## Read surface
		a = pd.read_csv(f'/{modBaseDir}/{tmod}/breakdown.sur.annual.dat', sep='\t')
		print('Read surface annual')
		year = a.year[2:].to_numpy().astype(int)

		Cflx      = a.Cflx[2:].to_numpy().astype(float)
		Cflx_reg1 = a['Cflx.1'][2:].to_numpy().astype(float)
		Cflx_reg2 = a['Cflx.2'][2:].to_numpy().astype(float)
		Cflx_reg3 = a['Cflx.3'][2:].to_numpy().astype(float)
		Cflx_reg4 = a['Cflx.4'][2:].to_numpy().astype(float)
		Cflx_reg5 = a['Cflx.5'][2:].to_numpy().astype(float)

		w = pd.read_csv(f'/{modBaseDir}/{tmod}/breakdown.sur.weekly.dat', sep='\t')
		print('Read surface weekly')

		Cflx_w      = w.Cflx[-52:].to_numpy().astype(float)
		Cflx_reg1_w = w['Cflx.1'][-52:].to_numpy().astype(float)
		Cflx_reg2_w = w['Cflx.2'][-52:].to_numpy().astype(float)
		Cflx_reg3_w = w['Cflx.3'][-52:].to_numpy().astype(float)
		Cflx_reg4_w = w['Cflx.4'][-52:].to_numpy().astype(float)
		Cflx_reg5_w = w['Cflx.5'][-52:].to_numpy().astype(float)

		## Read average
		a = pd.read_csv(f'/{modBaseDir}/{tmod}/breakdown.ave.annual.dat', sep='\t')
		print('Read average annual')
		year = a.year[2:].to_numpy().astype(int)

		TCHL      = a.TChl[2:].to_numpy().astype(float)
		TCHL_reg1 = a['TChl.1'][2:].to_numpy().astype(float)
		TCHL_reg2 = a['TChl.2'][2:].to_numpy().astype(float)
		TCHL_reg3 = a['TChl.3'][2:].to_numpy().astype(float)
		TCHL_reg4 = a['TChl.4'][2:].to_numpy().astype(float)
		TCHL_reg5 = a['TChl.5'][2:].to_numpy().astype(float)

		pCO2      = a.pCO2[2:].to_numpy().astype(float)
		pCO2_reg1 = a['pCO2.1'][2:].to_numpy().astype(float)
		pCO2_reg2 = a['pCO2.2'][2:].to_numpy().astype(float)
		pCO2_reg3 = a['pCO2.3'][2:].to_numpy().astype(float)
		pCO2_reg4 = a['pCO2.4'][2:].to_numpy().astype(float)
		pCO2_reg5 = a['pCO2.5'][2:].to_numpy().astype(float)

		w = pd.read_csv(f'/{modBaseDir}/{tmod}/breakdown.ave.weekly.dat', sep='\t')
		print('Read average weekly')

		TCHL_w      = w.TChl[-52:].to_numpy().astype(float)
		TCHL_reg1_w = w['TChl.1'][-52:].to_numpy().astype(float)
		TCHL_reg2_w = w['TChl.2'][-52:].to_numpy().astype(float)
		TCHL_reg3_w = w['TChl.3'][-52:].to_numpy().astype(float)
		TCHL_reg4_w = w['TChl.4'][-52:].to_numpy().astype(float)
		TCHL_reg5_w = w['TChl.5'][-52:].to_numpy().astype(float)

		pCO2_w      = w.pCO2[-52:].to_numpy().astype(float)
		pCO2_reg1_w = w['pCO2.1'][-52:].to_numpy().astype(float)
		pCO2_reg2_w = w['pCO2.2'][-52:].to_numpy().astype(float)
		pCO2_reg3_w = w['pCO2.3'][-52:].to_numpy().astype(float)
		pCO2_reg4_w = w['pCO2.4'][-52:].to_numpy().astype(float)
		pCO2_reg5_w = w['pCO2.5'][-52:].to_numpy().astype(float)

		wk = np.arange(1,53)

		## Create seasonality figure for CFLX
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

		l1, = ax1.plot(year, Cflx, "b", label = "global average"); ax1.set_title('Surface Cflx (global) [PgC/yr]')
		ax1.plot(year, Cflx_reg1, "r", linewidth = 0.5);
		ax1.plot(year, Cflx_reg2, "g", linewidth = 0.5);
		ax1.plot(year, Cflx_reg3, "m", linewidth = 0.5);
		ax1.plot(year, Cflx_reg4, "y", linewidth = 0.5);
		ax1.plot(year, Cflx_reg5, "c", linewidth = 0.5);

		ax2.plot(wk, Cflx_w[-52:], "b", label = "global average");

		l3, = ax3.plot(wk, Cflx_reg1_w[-52:], "r", label = '45N - 90N'); ax3.set_title('Surface Cflx (regional) [PgC/yr]')
		l4, = ax4.plot(wk, Cflx_reg2_w[-52:], "g", label = '15N - 45N');
		l5, = ax5.plot(wk, Cflx_reg3_w[-52:], "m", label = '15S - 15N');
		l6, = ax6.plot(wk, Cflx_reg4_w[-52:], "y", label = '45S - 15S');
		l7, = ax7.plot(wk, Cflx_reg5_w[-52:], "c", label = '90S - 45S');	

		lines = [l1, l3, l4, l5, l6, l7]
		labels = ['global average', '45N-90N', '15N-45N', '15S-15N', '45S-15S', '90S-45S']

		ax1.legend(lines, labels, loc='upper right')
		
		ax1.grid(linestyle='--', linewidth=0.25)

		for ax in [ax2, ax3, ax4, ax5, ax6, ax7]:
			ax.legend(loc='upper right')
			ax.xaxis.set_major_locator(ticker.MultipleLocator(4));
			ax.grid(linestyle='--', linewidth=0.25)

		plt.tight_layout()
		fig.savefig(f'{saveDir}/{tmod}_summary_seasonality_cflx.jpg')
		print(f'Created Cflx seasonality summary figure for {tmod}')

		## Create seasonality figure for TCHL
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

		l1, = ax1.plot(year, TCHL, "b", label = "global average"); ax1.set_title('Average Surface TChl (global) [ug Chl/L]')
		ax1.plot(year, TCHL_reg1, "r", linewidth = 0.5);
		ax1.plot(year, TCHL_reg2, "g", linewidth = 0.5);
		ax1.plot(year, TCHL_reg3, "m", linewidth = 0.5);
		ax1.plot(year, TCHL_reg4, "y", linewidth = 0.5);
		ax1.plot(year, TCHL_reg5, "c", linewidth = 0.5);

		ax2.plot(wk, TCHL_w[-52:], "b", label = "global average");

		l3, = ax3.plot(wk, TCHL_reg1_w[-52:], "r", label = '45N - 90N'); ax3.set_title('Average Surface TChl (regional) [ug Chl/L]')
		l4, = ax4.plot(wk, TCHL_reg2_w[-52:], "g", label = '15N - 45N');
		l5, = ax5.plot(wk, TCHL_reg3_w[-52:], "m", label = '15S - 15N');
		l6, = ax6.plot(wk, TCHL_reg4_w[-52:], "y", label = '45S - 15S');
		l7, = ax7.plot(wk, TCHL_reg5_w[-52:], "c", label = '90S - 45S');	

		lines = [l1, l3, l4, l5, l6, l7]
		labels = ['global average', '45N-90N', '15N-45N', '15S-15N', '45S-15S', '90S-45S']

		ax1.legend(lines, labels, loc='upper right')
		
		ax1.grid(linestyle='--', linewidth=0.25)

		for ax in [ax2, ax3, ax4, ax5, ax6, ax7]:
			ax.legend(loc='upper right')
			ax.xaxis.set_major_locator(ticker.MultipleLocator(4));
			ax.grid(linestyle='--', linewidth=0.25)

		plt.tight_layout()
		fig.savefig(f'{saveDir}/{tmod}_summary_seasonality_tchl.jpg')
		print(f'Created TChl seasonality summary figure for {tmod}')

		## Create seasonality figure for pCO2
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

		l1, = ax1.plot(year, pCO2, "b", label = "global average"); ax1.set_title('Average Surface pCO2 (global) [ppm]')
		ax1.plot(year, pCO2_reg1, "r", linewidth = 0.5);
		ax1.plot(year, pCO2_reg2, "g", linewidth = 0.5);
		ax1.plot(year, pCO2_reg3, "m", linewidth = 0.5);
		ax1.plot(year, pCO2_reg4, "y", linewidth = 0.5);
		ax1.plot(year, pCO2_reg5, "c", linewidth = 0.5);

		ax2.plot(wk, pCO2_w[-52:], "b", label = "global average");

		l3, = ax3.plot(wk, pCO2_reg1_w[-52:], "r", label = '45N - 90N'); ax3.set_title('Average Surface pCO2 (regional) [ppm]')
		l4, = ax4.plot(wk, pCO2_reg2_w[-52:], "g", label = '15N - 45N');
		l5, = ax5.plot(wk, pCO2_reg3_w[-52:], "m", label = '15S - 15N');
		l6, = ax6.plot(wk, pCO2_reg4_w[-52:], "y", label = '45S - 15S');
		l7, = ax7.plot(wk, pCO2_reg5_w[-52:], "c", label = '90S - 45S');	

		lines = [l1, l3, l4, l5, l6, l7]
		labels = ['global average', '45N-90N', '15N-45N', '15S-15N', '45S-15S', '90S-45S']

		ax1.legend(lines, labels, loc='upper right')
		
		ax1.grid(linestyle='--', linewidth=0.25)

		for ax in [ax2, ax3, ax4, ax5, ax6, ax7]:
			ax.legend(loc='upper right')
			ax.xaxis.set_major_locator(ticker.MultipleLocator(4));
			ax.grid(linestyle='--', linewidth=0.25)

		plt.tight_layout()
		fig.savefig(f'{saveDir}/{tmod}_summary_weekly_pco2.jpg')
		print(f'Created pCO2 weekly summary figure for {tmod}')

	except:
		print('Oops, something went awry')

# Run summary on input model
makeSummaryFromBreakdowns(tModel, baseDir)
