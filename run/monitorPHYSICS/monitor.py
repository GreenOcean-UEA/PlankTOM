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
		### Average annual
		w = pd.read_csv(f'/{modBaseDir}/{tmod}/breakdown.ave.annual.dat', sep='\t')
		print('Read average annual')

		year = w.year[2:].to_numpy().astype(int)

		SST = w.tos[2:].to_numpy().astype(float)
		SSS = w.sos[2:].to_numpy().astype(float)
		MLD = w.mldr10_1[2:].to_numpy().astype(float)

		ICE  = w.icethic[2:].to_numpy().astype(float)
		SNOW = w.snwthic[2:].to_numpy().astype(float)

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
