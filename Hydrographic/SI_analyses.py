import marimo

__generated_with = "0.23.8"
app = marimo.App(width="medium")


@app.cell
def _():
    import marimo as mo

    return (mo,)


@app.cell
def _():
    import numpy as np
    import matplotlib.pyplot as plt
    from matplotlib.pyplot import cm
    import matplotlib.lines as mlines
    from itertools import chain
    import pandas as pd
    import xarray as xr
    import sys
    import os
    import glob
    import datetime
    from scipy import stats
    from sklearn.preprocessing import PowerTransformer
    from mpl_toolkits.axes_grid1 import make_axes_locatable
    from scipy.stats import pearsonr, spearmanr
    import gsw
    import matplotlib
    import cmocean
    import scipy
    from itertools import groupby
    from numpy import random
    import seaborn as sns
    from scipy.optimize import curve_fit
    from statsmodels.regression.linear_model import WLS
    from scipy.stats import rankdata as rd
    import pingouin as pg

    matplotlib.rcParams.update({'font.size': 15})
    return gsw, np, plt, sns, xr


@app.cell
def _(sns):
    sns.set_context("notebook", font_scale=1.5, rc={"figure.figsize": (10, 7.5)})
    sns.set_theme('notebook', style='ticks')
    return


@app.cell
def _(gsw, np, xr):
    # Location of log files from AutoBOD

    wkdir = '/Users/katyabbott/Documents/MIT_WHOI_Joint_Program/Research_Projects/Microbial_respiration_CALYPSO/'
    resp_dir = wkdir + 'Data/Respiration/'
    output_dir = wkdir + 'Analyses/Respiration/Output/'
    hydrg_dir = wkdir + 'Data/Hydrographic/'
    fcm_dir = wkdir + 'Data/Flow cytometry/'
    btl_dir = wkdir + 'Data/Bottle_data/'

    ctd_ds = xr.open_dataset(hydrg_dir + 'L3_CTD_Calibrated_with_nitrate.nc')

    pressures = np.tile(ctd_ds.CTD_pres, ctd_ds.dims['n_casts']).reshape(ctd_ds.CTD_SA1.shape)

    lons = np.repeat(ctd_ds.CTD_lon, ctd_ds.dims['n_levels']).values.reshape(ctd_ds.CTD_SA1.shape)
    lats = np.repeat(ctd_ds.CTD_lat, ctd_ds.dims['n_levels']).values.reshape(ctd_ds.CTD_SA1.shape)

    o2_sol = gsw.O2sol(ctd_ds.CTD_SA1.values, ctd_ds.CTD_CT1.values, 
             pressures, lats, lons)

    o2_sol = o2_sol*((ctd_ds.CTD_Sigma01.values + 1000)/1000) #convert from umol/kg to umol/L


    AOU = o2_sol - o2_sol*ctd_ds['OXY_O2sat']/100

    ctd_ds['AOU'] = (('n_casts', 'n_levels'), AOU.data)

    ctd_ds['OXY_O2con_umol_L'] = o2_sol*ctd_ds['OXY_O2sat']/100
    return (ctd_ds,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ### Plotting CTD data from Cast 1 vs. the other casts to visualize the difference wrt to physical data
    """)
    return


@app.cell
def _():
    6*.6
    return


@app.cell
def _(ctd_ds, np, plt):
    _fig, _ax = plt.subplots(figsize=(3.6, 5.4), dpi=300)
    _twin1 = _ax.twiny()
    _twin2 = _twin1.twiny()
    _twin1.spines.bottom.set_position(('axes', -0.15))
    _p0, = _ax.plot(np.nanmean(ctd_ds.isel(n_casts=ctd_ds.cast > 10).isel(n_levels=ctd_ds.CTD_pres > 5).CTD_Sigma01, axis=0), ctd_ds.isel(n_levels=ctd_ds.CTD_pres > 5).pressure.values, color='navy', lw=4, zorder=2, ls='dashed')
    _p0_1, = _ax.plot(np.nanmean(ctd_ds.isel(n_casts=ctd_ds.cast == 1, n_levels=ctd_ds.CTD_pres > 5).CTD_Sigma01, axis=0), ctd_ds.isel(n_levels=ctd_ds.CTD_pres > 5).pressure.values, color='navy', linewidth=4, zorder=2, linestyle='solid')
    _ax.invert_yaxis()
    _p1, = _twin1.plot(np.nanmean(ctd_ds.isel(n_casts=ctd_ds.cast > 10).isel(n_levels=ctd_ds.CTD_pres > 5).CTD_SA1, axis=0), ctd_ds.isel(n_levels=ctd_ds.CTD_pres > 5).pressure.values, color='darkorange', lw=4, zorder=2, ls='dashed')
    _p1_1, = _twin1.plot(np.nanmean(ctd_ds.isel(n_casts=ctd_ds.cast == 1, n_levels=ctd_ds.CTD_pres > 5).CTD_SA1, axis=0), ctd_ds.isel(n_levels=ctd_ds.CTD_pres > 5).pressure.values, color='darkorange', linewidth=4, zorder=2, linestyle='solid')
    _p2 = _twin2.plot(np.nanmean(ctd_ds.isel(n_casts=ctd_ds.cast > 10).isel(n_levels=ctd_ds.CTD_pres > 5).CTD_CT1, axis=0), ctd_ds.isel(n_levels=ctd_ds.CTD_pres > 5).pressure.values, color='red', lw=4, zorder=2, ls='dashed')
    p2_1, = _twin2.plot(np.nanmean(ctd_ds.isel(n_casts=ctd_ds.cast == 1, n_levels=ctd_ds.CTD_pres > 5).CTD_CT1, axis=0), ctd_ds.isel(n_levels=ctd_ds.CTD_pres > 5).pressure.values, color='red', linewidth=4, zorder=2, linestyle='solid')
    _ax.xaxis.label.set_color('navy')
    _ax.set_xlabel('Density (kg m$^{-3}$)')
    _ax.yaxis.get_ticklocs(minor=True)
    _ax.minorticks_on()
    _twin1.xaxis.label.set_color('darkorange')
    _twin1.set_xlabel('Absolute Salinity')
    _twin1.yaxis.get_ticklocs(minor=True)
    _twin1.minorticks_on()
    _twin1.xaxis.set_label_coords(0.5, -0.25)
    _twin2.xaxis.label.set_color('red')
    _twin2.set_xlabel('Conservative Temperature ($\\degree$C)')
    _twin2.yaxis.get_ticklocs(minor=True)
    _twin2.minorticks_on()
    _tkw = dict(size=4, width=2)
    _ax.tick_params(axis='x', colors='navy', **_tkw)
    _twin1.tick_params(axis='x', colors='darkorange', **_tkw)
    _twin2.tick_params(axis='x', colors='red', **_tkw)
    _ax.tick_params(axis='y', **_tkw)
    _ax.set_zorder(_ax.get_zorder() + 1)
    _ax.set_frame_on(False)
    _ax.set_ylabel('Depth (m)')
    _ax.set_ylim(600, 0)
    _ax.grid(lw=0.5, c='gray', alpha=0.25)
    _ax.patch.set_edgecolor('black')
    _ax.patch.set_linewidth(1)
    _ax.plot([], [], lw=4, color='red', label='CT')
    _ax.plot([], [], lw=4, color='darkorange', label='SA')
    _ax.plot([], [], lw=4, color='navy', label='$\\sigma_0$')
    _ax.plot([], [], lw=3, color='gray', linestyle='dashed', label='All data')
    _ax.plot([], [], lw=3, color='gray', linestyle='solid', label='Cast 1')
    #plt.savefig('figures/CT_SA_sigma_Cast1_vs_background.png', dpi=300, bbox_inches='tight')
    _ax.legend(bbox_to_anchor=(0.4, 0.49), loc='center', framealpha=1, facecolor='gainsboro', fontsize=10)  #ax.set_title(f'Cast {cind}',)  #ax.text(60, 13, f'Cast {cind}')


    plt.savefig('/Users/katyabbott/Documents/MIT_WHOI_Joint_Program/Research_Projects/Microbial_respiration_CALYPSO/Manuscript/Figures/'\
                'PDF_vector_figures/T_S_sigma_deep_convection_vs_stratified.pdf', dpi=300, bbox_inches='tight', format='pdf')

    plt.show()
    return


@app.cell
def _():
    CB_color_cycle = ['#377eb8', '#ff7f00', '#4daf4a',
                      '#f781bf', '#a65628', '#984ea3',
                      '#999999', '#e41a1c', '#dede00']
    return (CB_color_cycle,)


@app.cell
def _(CB_color_cycle, ctd_ds, np, plt):
    _fig, _ax = plt.subplots(figsize=(4.5, 6.75), dpi=300)
    _twin1 = _ax.twiny()
    _twin2 = _twin1.twiny()
    _rho_color = CB_color_cycle[6]
    _sa_color = CB_color_cycle[1]
    _ct_color = CB_color_cycle[7]
    _twin1.spines.bottom.set_position(('axes', -0.125))
    _p0, = _ax.plot(np.nanmean(ctd_ds.isel(n_casts=ctd_ds.cast > 0).isel(n_levels=ctd_ds.CTD_pres > 5).CTD_Sigma01, axis=0), ctd_ds.isel(n_levels=ctd_ds.CTD_pres > 5).pressure.values, color=_rho_color, lw=4, zorder=2, ls='solid', alpha=0.9)
    _ax.invert_yaxis()
    _p1, = _twin1.plot(np.nanmean(ctd_ds.isel(n_casts=ctd_ds.cast > 0).isel(n_levels=ctd_ds.CTD_pres > 5).CTD_SA1, axis=0), ctd_ds.isel(n_levels=ctd_ds.CTD_pres > 5).pressure.values, color=_sa_color, lw=4, zorder=2, ls='solid')
    _p2 = _twin2.plot(np.nanmean(ctd_ds.isel(n_casts=ctd_ds.cast > 0).isel(n_levels=ctd_ds.CTD_pres > 5).CTD_CT1, axis=0), ctd_ds.isel(n_levels=ctd_ds.CTD_pres > 5).pressure.values, color=_ct_color, lw=4, zorder=2, ls='solid')
    _ax.xaxis.label.set_color(_rho_color)
    _ax.set_xlabel('Density (kg m$^{-3}$)')
    _ax.yaxis.get_ticklocs(minor=True)
    _ax.minorticks_on()
    # p0_1, = ax.plot(np.nanmean(ctd_ds.isel(n_casts = ctd_ds.cast == 1, n_levels = ctd_ds.CTD_pres > 5).CTD_Sigma01, axis=0), 
    #            ctd_ds.isel(n_levels = ctd_ds.CTD_pres > 5).pressure.values, color='navy', linewidth=4, zorder=2,
    #            linestyle='solid')
    _twin1.xaxis.label.set_color(_sa_color)
    _twin1.set_xlabel('Absolute Salinity')
    _twin1.yaxis.get_ticklocs(minor=True)
    _twin1.minorticks_on()
    _twin1.xaxis.set_label_coords(0.5, -0.2)
    _twin2.xaxis.label.set_color(_ct_color)
    _twin2.set_xlabel('Conservative Temperature ($\\degree$C)')
    _twin2.yaxis.get_ticklocs(minor=True)
    # p1_1, = twin1.plot(np.nanmean(ctd_ds.isel(n_casts = ctd_ds.cast == 1, n_levels = ctd_ds.CTD_pres > 5).CTD_SA1, axis=0), 
    #            ctd_ds.isel(n_levels = ctd_ds.CTD_pres > 5).pressure.values, color='darkorange', linewidth=4, zorder=2,
    #           linestyle='solid')
    _twin2.minorticks_on()
    _tkw = dict(size=4, width=2)
    _ax.tick_params(axis='x', colors=_rho_color, **_tkw)
    _twin1.tick_params(axis='x', colors=_sa_color, **_tkw)
    _twin2.tick_params(axis='x', colors=_ct_color, **_tkw)
    _ax.tick_params(axis='y', **_tkw)
    # p2_1, = twin2.plot(np.nanmean(ctd_ds.isel(n_casts = ctd_ds.cast == 1, n_levels = ctd_ds.CTD_pres > 5).CTD_CT1, axis=0), 
    #            ctd_ds.isel(n_levels = ctd_ds.CTD_pres > 5).pressure.values, color='red', linewidth=4, zorder=2,
    _ax.set_zorder(_ax.get_zorder() + 1)
    _ax.set_frame_on(False)
    _ax.set_ylabel('Depth (m)')
    _ax.set_ylim(300, 5)
    _twin2.set_xlim(13.42, 13.75)
    _ax.grid(lw=0.5, c='gray', alpha=0.25)
    _ax.patch.set_edgecolor('black')
    _ax.patch.set_linewidth(1)
    _ax.plot([], [], lw=4, color=_ct_color, label='CT')
    _ax.plot([], [], lw=4, color=_sa_color, label='SA')
    _ax.plot([], [], lw=4, color=_rho_color, label='$\\sigma_0$')
    #ax.plot([], [], lw=3, color='gray', linestyle='dashed', label='All data')
    #ax.plot([], [], lw=3, color='gray', linestyle='solid', label='Cast 1')
    #plt.savefig('figures/CT_SA_sigma_all_data.png', dpi=300, bbox_inches='tight')
    _ax.legend(bbox_to_anchor=(0.4, 0.49), loc='center', framealpha=1, facecolor='gainsboro', fontsize=15)  #ax.set_title(f'Cast {cind}',)  #ax.text(60, 13, f'Cast {cind}')
    return


@app.cell
def _(CB_color_cycle, ctd_ds, np, plt):
    _fig, _ax = plt.subplots(figsize=(3.6, 5.4), dpi=300)
    _twin1 = _ax.twiny()
    _chl_color = CB_color_cycle[2]
    #twin2 = twin1.twiny()
    _oxy_color = CB_color_cycle[0]
    _p0, = _ax.plot(np.nanmean(ctd_ds.isel(n_casts=ctd_ds.cast > 10).isel(n_levels=ctd_ds.CTD_pres > 5).FLS_chl, axis=0), ctd_ds.isel(n_levels=ctd_ds.CTD_pres > 5).pressure.values, color='olivedrab', lw=4, zorder=2, ls='dashed')
    _p0_1, = _ax.plot(np.nanmean(ctd_ds.isel(n_casts=ctd_ds.cast == 1, n_levels=ctd_ds.CTD_pres > 5).FLS_chl, axis=0), ctd_ds.isel(n_levels=ctd_ds.CTD_pres > 5).pressure.values, color='olivedrab', linewidth=4, zorder=4, linestyle='solid')
    _ax.invert_yaxis()
    #twin1.spines.bottom.set_position(("axes", -.125))
    _p1, = _twin1.plot(np.nanmean(ctd_ds.isel(n_casts=ctd_ds.cast > 10).isel(n_levels=ctd_ds.CTD_pres > 5).AOU, axis=0), ctd_ds.isel(n_levels=ctd_ds.CTD_pres > 5).pressure.values, color='chocolate', lw=4, zorder=2, ls='dashed')
    _p1_1, = _twin1.plot(np.nanmean(ctd_ds.isel(n_casts=ctd_ds.cast == 1, n_levels=ctd_ds.CTD_pres > 5).AOU, axis=0), ctd_ds.isel(n_levels=ctd_ds.CTD_pres > 5).pressure.values, color='chocolate', linewidth=4, zorder=4, linestyle='solid')
    _ax.xaxis.label.set_color('olivedrab')
    _ax.set_xlabel('Chl ($\\mu$g L$^{-1}$)')
    _ax.yaxis.get_ticklocs(minor=True)
    _ax.minorticks_on()
    _twin1.xaxis.label.set_color('chocolate')
    _twin1.set_xlabel('AOU ($\\mu$mol L$^{-1}$)')
    _twin1.yaxis.get_ticklocs(minor=True)
    _twin1.minorticks_on()
    _tkw = dict(size=4, width=2)
    _ax.tick_params(axis='x', colors='olivedrab', **_tkw)
    _twin1.tick_params(axis='x', colors='chocolate', **_tkw)
    _ax.tick_params(axis='y', **_tkw)
    _ax.set_zorder(_ax.get_zorder() + 1)
    _ax.set_frame_on(False)
    _ax.set_ylabel('Depth (m)')
    _ax.set_ylim(600, 0)
    _ax.grid(lw=0.5, c='gray', alpha=0.25)
    _ax.patch.set_edgecolor('black')
    _ax.patch.set_linewidth(1)
    _ax.plot([], [], lw=4, color='olivedrab', label='Chl')
    _ax.plot([], [], lw=4, color='chocolate', label='AOU')
    #twin2.tick_params(axis='x', colors='red', **tkw)
    #ax.plot([], [], lw=4, color='navy', label=r'$\sigma_0$')
    # ax.plot([], [], lw=3, color='gray', linestyle='solid', label='All data')
    # ax.plot([], [], lw=3, color='gray', linestyle='dashed', label='Cast 1')
    #plt.savefig('figures/Chl_AOU_Cast1_vs_background.png', dpi=300, bbox_inches='tight')
    _ax.legend(bbox_to_anchor=(0.8, 0.85), loc='center', fontsize=10, framealpha=1, facecolor='gainsboro')  #ax.set_title(f'Cast {cind}',)  #ax.text(60, 13, f'Cast {cind}')

    plt.savefig('/Users/katyabbott/Documents/MIT_WHOI_Joint_Program/Research_Projects/Microbial_respiration_CALYPSO/Manuscript/Figures/'\
                'PDF_vector_figures/Chl_AOU_deep_convection_vs_stratified.pdf', dpi=300, bbox_inches='tight', format='pdf')

    plt.show()
    return


@app.cell
def _(CB_color_cycle, ctd_ds, np, plt):
    _fig, _ax = plt.subplots(figsize=(6.0, 9), dpi=300)
    _twin1 = _ax.twiny()
    _twin2 = _twin1.twiny()
    _rho_color = CB_color_cycle[6]
    _sa_color = CB_color_cycle[1]
    _ct_color = CB_color_cycle[7]
    _chl_color = CB_color_cycle[2]
    _oxy_color = CB_color_cycle[0]
    _twin1.spines.bottom.set_position(('axes', -0.125))
    _p0, = _ax.plot(np.nanmean(ctd_ds.isel(n_casts=ctd_ds.cast > 0).isel(n_levels=ctd_ds.CTD_pres > 5).OXY_O2con_umol_L, axis=0), ctd_ds.isel(n_levels=ctd_ds.CTD_pres > 5).pressure.values, color=_oxy_color, lw=4, zorder=2, ls='solid', alpha=0.9)
    _ax.invert_yaxis()
    _p1, = _twin1.plot(np.nanmean(ctd_ds.isel(n_casts=ctd_ds.cast > 0).isel(n_levels=ctd_ds.CTD_pres > 5).CTD_SA1, axis=0), ctd_ds.isel(n_levels=ctd_ds.CTD_pres > 5).pressure.values, color=_sa_color, lw=4, zorder=2, ls='solid')
    _p2 = _twin2.plot(np.nanmean(ctd_ds.isel(n_casts=ctd_ds.cast > 0).isel(n_levels=ctd_ds.CTD_pres > 5).FLS_chl, axis=0), ctd_ds.isel(n_levels=ctd_ds.CTD_pres > 5).pressure.values, color=_chl_color, lw=4, zorder=2, ls='solid')
    _ax.xaxis.label.set_color(_oxy_color)
    _ax.set_xlabel('Dissolved oxygen ($\\mu$mol kg$^{-1}$)')
    _ax.yaxis.get_ticklocs(minor=True)
    _ax.minorticks_on()
    _twin1.xaxis.label.set_color(_sa_color)
    # p0_1, = ax.plot(np.nanmean(ctd_ds.isel(n_casts = ctd_ds.cast == 1, n_levels = ctd_ds.CTD_pres > 5).CTD_Sigma01, axis=0), 
    #            ctd_ds.isel(n_levels = ctd_ds.CTD_pres > 5).pressure.values, color='navy', linewidth=4, zorder=2,
    #            linestyle='solid')
    _twin1.set_xlabel('Absolute Salinity')
    _twin1.yaxis.get_ticklocs(minor=True)
    _twin1.minorticks_on()
    _twin1.xaxis.set_label_coords(0.5, -0.2)
    _twin2.xaxis.label.set_color(_chl_color)
    _twin2.set_xlabel('Chlorophyll ($\\mu$g L$^{-1}$)')
    _twin2.yaxis.get_ticklocs(minor=True)
    _twin2.minorticks_on()
    # p1_1, = twin1.plot(np.nanmean(ctd_ds.isel(n_casts = ctd_ds.cast == 1, n_levels = ctd_ds.CTD_pres > 5).CTD_SA1, axis=0), 
    #            ctd_ds.isel(n_levels = ctd_ds.CTD_pres > 5).pressure.values, color='darkorange', linewidth=4, zorder=2,
    #           linestyle='solid')
    _tkw = dict(size=4, width=2)
    _ax.tick_params(axis='x', colors=_oxy_color, **_tkw)
    _twin1.tick_params(axis='x', colors=_sa_color, **_tkw)
    _twin2.tick_params(axis='x', colors=_chl_color, **_tkw)
    _ax.tick_params(axis='y', **_tkw)
    _ax.set_zorder(_ax.get_zorder() + 1)
    # p2_1, = twin2.plot(np.nanmean(ctd_ds.isel(n_casts = ctd_ds.cast == 1, n_levels = ctd_ds.CTD_pres > 5).CTD_CT1, axis=0), 
    #            ctd_ds.isel(n_levels = ctd_ds.CTD_pres > 5).pressure.values, color='red', linewidth=4, zorder=2,
    _ax.set_frame_on(False)
    _ax.set_ylabel('Depth (m)')
    _ax.set_ylim(150, 5)
    _ax.grid(lw=0.5, c='gray', alpha=0.25)
    _ax.patch.set_edgecolor('black')
    _ax.patch.set_linewidth(1)
    _ax.plot([], [], lw=4, color=_chl_color, label='Chl')
    _ax.plot([], [], lw=4, color=_sa_color, label='SA')
    _ax.plot([], [], lw=4, color=_oxy_color, label='O$_2$')
    # twin2.set_xlim(13.42, 13.75)
    #ax.plot([], [], lw=3, color='gray', linestyle='dashed', label='All data')
    #ax.plot([], [], lw=3, color='gray', linestyle='solid', label='Cast 1')
    #plt.savefig('figures/CT_SA_sigma_all_data.png', dpi=300, bbox_inches='tight')
    _ax.legend(bbox_to_anchor=(0.4, 0.49), loc='center', framealpha=1, facecolor='gainsboro', fontsize=15)  #ax.set_title(f'Cast {cind}',)  #ax.text(60, 13, f'Cast {cind}')
    return


@app.cell
def _(CB_color_cycle, ctd_ds, np, plt):
    _fig, _ax = plt.subplots(figsize=(6.0, 9), dpi=300)
    _twin1 = _ax.twiny()
    _chl_color = CB_color_cycle[2]
    #twin2 = twin1.twiny()
    _oxy_color = CB_color_cycle[0]
    _p0, = _ax.plot(np.nanmean(ctd_ds.isel(n_casts=ctd_ds.cast > 0).isel(n_levels=ctd_ds.CTD_pres > 5).FLS_chl, axis=0), ctd_ds.isel(n_levels=ctd_ds.CTD_pres > 5).pressure.values, color=_chl_color, lw=4, zorder=2, ls='solid')
    _ax.invert_yaxis()
    _p1, = _twin1.plot(np.nanmean(ctd_ds.isel(n_casts=ctd_ds.cast > 0).isel(n_levels=ctd_ds.CTD_pres > 5).AOU, axis=0), ctd_ds.isel(n_levels=ctd_ds.CTD_pres > 5).pressure.values, color=_oxy_color, lw=4, zorder=2, ls='solid')
    #twin1.spines.bottom.set_position(("axes", -.125))
    _ax.xaxis.label.set_color(_chl_color)
    _ax.set_xlabel('Chl ($\\mu$g L$^{-1}$)')
    _ax.yaxis.get_ticklocs(minor=True)
    _ax.minorticks_on()
    _twin1.xaxis.label.set_color(_oxy_color)
    _twin1.set_xlabel('AOU ($\\mu$mol L$^{-1}$)')
    # p0_1, = ax.plot(np.nanmean(ctd_ds.isel(n_casts = ctd_ds.cast == 1, n_levels = ctd_ds.CTD_pres > 5).FLS_chl, axis=0), 
    #            ctd_ds.isel(n_levels = ctd_ds.CTD_pres > 5).pressure.values, color=chl_color, linewidth=4, zorder=4,
    #            linestyle='solid')
    _twin1.yaxis.get_ticklocs(minor=True)
    _twin1.minorticks_on()
    _tkw = dict(size=4, width=2)
    _ax.tick_params(axis='x', colors=_chl_color, **_tkw)
    _twin1.tick_params(axis='x', colors=_oxy_color, **_tkw)
    _ax.tick_params(axis='y', **_tkw)
    _ax.set_zorder(_ax.get_zorder() + 1)
    _ax.set_frame_on(False)
    # p1_1, = twin1.plot(np.nanmean(ctd_ds.isel(n_casts = ctd_ds.cast == 1, n_levels = ctd_ds.CTD_pres > 5).AOU, axis=0), 
    #            ctd_ds.isel(n_levels = ctd_ds.CTD_pres > 5).pressure.values, color='chocolate', linewidth=4, zorder=4,
    #           linestyle='solid')
    _ax.set_ylabel('Depth (m)')
    _ax.set_ylim(300, 0)
    _twin1.set_xlim(0, 80)
    _ax.grid(lw=0.5, c='gray', alpha=0.25)
    _ax.patch.set_edgecolor('black')
    _ax.patch.set_linewidth(1)
    _ax.plot([], [], lw=4, color=_chl_color, label='Chl')
    _ax.plot([], [], lw=4, color=_oxy_color, label='AOU')
    #twin2.tick_params(axis='x', colors='red', **tkw)
    #ax.plot([], [], lw=4, color='navy', label=r'$\sigma_0$')
    # ax.plot([], [], lw=3, color='gray', linestyle='solid', label='All data')
    # ax.plot([], [], lw=3, color='gray', linestyle='dashed', label='Cast 1')
    _ax.legend(bbox_to_anchor=(0.8, 0.85), loc='center', fontsize=15, framealpha=1, facecolor='gainsboro')  #ax.set_title(f'Cast {cind}',)  #ax.text(60, 13, f'Cast {cind}')
    return


@app.cell
def _(ctd_ds, np, plt):
    _fig, _ax = plt.subplots(figsize=(6.0, 9), dpi=150)
    _twin1 = _ax.twiny()
    _p0, = _ax.plot(np.nanmean(ctd_ds.isel(n_casts=ctd_ds.cast > 20).isel(n_levels=ctd_ds.CTD_pres > 5).Nitrate, axis=0), ctd_ds.isel(n_levels=ctd_ds.CTD_pres > 5).pressure.values, color='purple', lw=4, zorder=2, ls='dashed')
    #twin2 = twin1.twiny()
    _ax.set_xlim(0, 10)
    #twin1.spines.bottom.set_position(("axes", -.125))
    _ax.invert_yaxis()
    _p1, = _twin1.plot(np.nanmean(ctd_ds.isel(n_casts=ctd_ds.cast > 10).isel(n_levels=ctd_ds.CTD_pres > 5).OXY_O2con_umol_L, axis=0), ctd_ds.isel(n_levels=ctd_ds.CTD_pres > 5).pressure.values, color='skyblue', lw=4, zorder=2, ls='dashed')
    _ax.xaxis.label.set_color('purple')
    _ax.set_xlabel('Nitrate ($\\mu$mol L$^{-1}$)')
    _ax.yaxis.get_ticklocs(minor=True)
    _ax.minorticks_on()
    # p0_1, = ax.plot(np.nanmean(ctd_ds.isel(n_casts = ctd_ds.cast == 1, n_levels = ctd_ds.CTD_pres > 5).Nitrate, axis=0), 
    #            ctd_ds.isel(n_levels = ctd_ds.CTD_pres > 5).pressure.values, color='plum', linewidth=4, zorder=4,
    #            linestyle='solid')
    _twin1.xaxis.label.set_color('skyblue')
    _twin1.set_xlabel('O$_2$ ($\\mu$mol L$^{-1}$)')
    _twin1.yaxis.get_ticklocs(minor=True)
    _twin1.minorticks_on()
    _tkw = dict(size=4, width=2)
    _ax.tick_params(axis='x', colors='purple', **_tkw)
    _twin1.tick_params(axis='x', colors='skyblue', **_tkw)
    _ax.tick_params(axis='y', **_tkw)
    _ax.set_zorder(_ax.get_zorder() + 1)
    _ax.set_frame_on(False)
    _ax.set_ylabel('Depth (m)')
    _ax.set_ylim(500, 0)
    _ax.grid(lw=0.5, c='gray', alpha=0.25)
    _ax.patch.set_edgecolor('black')
    _ax.patch.set_linewidth(1)
    _ax.plot([], [], lw=4, color='purple', label='Nitrate')
    _ax.plot([], [], lw=4, color='skyblue', label='O$_2$')
    #twin2.tick_params(axis='x', colors='red', **tkw)
    #ax.plot([], [], lw=4, color='navy', label=r'$\sigma_0$')
    # ax.plot([], [], lw=3, color='gray', linestyle='solid', label='All data')
    # ax.plot([], [], lw=3, color='gray', linestyle='dashed', label='Cast 1')
    #plt.savefig('figures/Chl_AOU_Cast1_vs_background.png', dpi=300, bbox_inches='tight')
    _ax.legend(bbox_to_anchor=(0.8, 0.85), loc='center', fontsize=15, framealpha=1, facecolor='gainsboro')  #ax.set_title(f'Cast {cind}',)  #ax.text(60, 13, f'Cast {cind}')
    return


@app.cell
def _(ctd_ds):
    ### Calculate N2

    cast1_ds = ctd_ds.isel(n_casts = ctd_ds.cast == 1).copy()

    balearic_ds = ctd_ds.isel(n_casts = ctd_ds.cast > 10).copy()
    return balearic_ds, cast1_ds


@app.cell
def _(cast1_ds, gsw, np):
    _N2, _p_mid = gsw.Nsquared(cast1_ds.CTD_SA1.values[0, :250], cast1_ds.CTD_CT1.values[0, :250], cast1_ds.CTD_pres[:250], cast1_ds.CTD_lat.values[0])
    np.nanmean(_N2)
    return


@app.cell
def _(balearic_ds, gsw, np):
    _N2, _p_mid = gsw.Nsquared(balearic_ds.CTD_SA1.values[0, :200], balearic_ds.CTD_CT1.values[0, :200], balearic_ds.CTD_pres[:200], balearic_ds.CTD_lat.values[0])
    np.nanmean(_N2)
    return


@app.cell
def _(ctd_ds, plt):
    _fig, _ax = plt.subplots(figsize=(5, 7), dpi=150)
    plt.plot(ctd_ds.isel(n_casts=ctd_ds.cast > 10).isel(n_levels=ctd_ds.CTD_pres > 5).CTD_Sigma01.T)
    return


@app.cell
def _(ctd_ds):
    ctd_ds_nighttime = ctd_ds.isel(n_casts=(ctd_ds.UTC_time.dt.hour < 5) | (ctd_ds.UTC_time.dt.hour > 20)).isel(n_levels=(ctd_ds.CTD_pres > 4) & (ctd_ds.CTD_pres < 200)).copy()
    #twin2 = twin1.twiny()
    ctd_ds_nighttime = ctd_ds_nighttime.isel(n_casts=ctd_ds_nighttime.cast > 10)
    return (ctd_ds_nighttime,)


@app.cell
def _(ctd_ds_nighttime, plt):
    # cast 13, 18, 27, 28, 39, 41, 51, 52, 56, 60 # - casts with a DCM


    _fig, _axes = plt.subplots(1, 3, figsize=(15, 6))
    cast_i = 28
    _ax = _axes[0]
    _twin1 = _ax.twiny()
    _ax.plot(ctd_ds_nighttime.isel(n_casts=ctd_ds_nighttime.cast == cast_i).FLS_chl.values.flatten(), ctd_ds_nighttime.pressure.values, color='olivedrab', lw=4, zorder=2, ls='dashed', label='Chl')
    _twin1.set_ylabel('Depth')
    _twin1.plot(ctd_ds_nighttime.isel(n_casts=ctd_ds_nighttime.cast == cast_i).FLS_bbp.values.flatten(), ctd_ds_nighttime.pressure.values, color='chocolate', lw=4, zorder=2, ls='solid', label='b$_{bp}$(700)')
    plt.title(f'Cast {cast_i}')
    _twin1.set_ylim(100, 4)
    _fig.legend(bbox_to_anchor=(0.27, 0.75), framealpha=1, facecolor='gainsboro')
    _ax.xaxis.label.set_color('olivedrab')
    _ax.set_xlabel('Chl ($\\mu$g L$^{-1}$)')
    _ax.yaxis.get_ticklocs(minor=True)
    _ax.minorticks_on()
    _twin1.xaxis.label.set_color('saddlebrown')
    _twin1.set_xlabel('b$_{bp}$ (m$^{-1}$)')
    _twin1.yaxis.get_ticklocs(minor=True)
    _twin1.minorticks_on()
    _ax.set_ylabel('Depth (m)')
    cast_i = 56
    _ax = _axes[1]
    _twin1 = _ax.twiny()
    _ax.plot(ctd_ds_nighttime.isel(n_casts=ctd_ds_nighttime.cast == cast_i).FLS_chl.values.flatten(), ctd_ds_nighttime.pressure.values, color='olivedrab', lw=4, zorder=2, ls='dashed')
    _twin1.set_ylabel('Depth')
    _twin1.plot(ctd_ds_nighttime.isel(n_casts=ctd_ds_nighttime.cast == cast_i).FLS_bbp.values.flatten(), ctd_ds_nighttime.pressure.values, color='chocolate', lw=4, zorder=2, ls='solid')
    plt.title(f'Cast {cast_i}')
    _twin1.set_ylim(100, 4)
    cast_i = 60
    _ax = _axes[2]
    _twin1 = _ax.twiny()
    _ax.plot(ctd_ds_nighttime.isel(n_casts=ctd_ds_nighttime.cast == cast_i).FLS_chl.values.flatten(), ctd_ds_nighttime.pressure.values, color='olivedrab', lw=4, zorder=2, ls='dashed')
    _twin1.set_ylabel('Depth')
    _twin1.plot(ctd_ds_nighttime.isel(n_casts=ctd_ds_nighttime.cast == cast_i).FLS_bbp.values.flatten(), ctd_ds_nighttime.pressure.values, color='chocolate', lw=4, zorder=2, ls='solid')
    plt.title(f'Cast {cast_i}')
    _twin1.set_ylim(100, 4)
    for _ax in _axes:
    # ax.xaxis.label.set_color('olivedrab')
    # ax.set_xlabel(r'Chl ($\mu$g L$^{-1}$)')
    # ax.yaxis.get_ticklocs(minor=True)
    # ax.minorticks_on()
    # twin1.xaxis.label.set_color('saddlebrown')
    # twin1.set_xlabel(r'b$_{bp}$ (m$^{-1}$)')
    # twin1.yaxis.get_ticklocs(minor=True)
    # twin1.minorticks_on()
    #plt.savefig('figures/Chl_bbp_profiles_3_example_casts.png', dpi=300, bbox_inches='tight')
        _ax.grid(alpha=0.5, zorder=-10)

    plt.show()
    return


@app.cell
def _(ctd_ds_nighttime, np, plt):
    _fig, _ax = plt.subplots(figsize=(6.0, 9), dpi=150)
    _twin1 = _ax.twiny()
    _p0, = _ax.plot(np.nanmean(ctd_ds_nighttime.FLS_chl, axis=0), ctd_ds_nighttime.pressure.values, color='olivedrab', lw=4, zorder=2, ls='dashed')
    _ax.fill_betweenx(ctd_ds_nighttime.pressure.values, np.nanmean(ctd_ds_nighttime.FLS_chl, axis=0) - np.nanstd(ctd_ds_nighttime.FLS_chl, axis=0), np.nanmean(ctd_ds_nighttime.FLS_chl, axis=0) + np.nanstd(ctd_ds_nighttime.FLS_chl, axis=0), color='olivedrab', zorder=2, alpha=0.5)
    _ax.invert_yaxis()
    _p1, = _twin1.plot(np.nanmean(ctd_ds_nighttime.FLS_bbp, axis=0), ctd_ds_nighttime.pressure.values, color='saddlebrown', lw=4, zorder=2, ls='dashed')
    _twin1.fill_betweenx(ctd_ds_nighttime.pressure.values, np.nanmean(ctd_ds_nighttime.FLS_bbp, axis=0) - np.nanstd(ctd_ds_nighttime.FLS_bbp, axis=0), np.nanmean(ctd_ds_nighttime.FLS_bbp, axis=0) + np.nanstd(ctd_ds_nighttime.FLS_bbp, axis=0), color='saddlebrown', zorder=2, alpha=0.5)
    _ax.xaxis.label.set_color('olivedrab')
    _ax.set_xlabel('Chl ($\\mu$g L$^{-1}$)')
    _ax.yaxis.get_ticklocs(minor=True)
    _ax.minorticks_on()
    _twin1.xaxis.label.set_color('saddlebrown')
    _twin1.set_xlabel('b$_{bp}$ (m$^{-1}$)')
    _twin1.yaxis.get_ticklocs(minor=True)
    _twin1.minorticks_on()
    _tkw = dict(size=4, width=2)
    _ax.tick_params(axis='x', colors='olivedrab', **_tkw)
    _twin1.tick_params(axis='x', colors='saddlebrown', **_tkw)
    _ax.tick_params(axis='y', **_tkw)
    _ax.set_zorder(_ax.get_zorder() + 1)
    _ax.set_frame_on(False)
    _ax.set_ylabel('Depth (m)')
    _ax.set_ylim(100, 5)
    _ax.grid(lw=0.5, c='gray', alpha=0.25)
    _ax.patch.set_edgecolor('black')
    _ax.patch.set_linewidth(1)
    _ax.plot([], [], lw=4, color='olivedrab', label='Chl')
    _ax.plot([], [], lw=4, color='saddlebrown', label='b$_{bp}(700)$')
    #twin1.set_xlim(0.0005, 0.00175)
    #twin2.tick_params(axis='x', colors='red', **tkw)
    #ax.plot([], [], lw=4, color='navy', label=r'$\sigma_0$')
    # ax.plot([], [], lw=3, color='gray', linestyle='solid', label='All data')
    # ax.plot([], [], lw=3, color='gray', linestyle='dashed', label='Cast 1')
    #plt.savefig('figures/Chl_bbp_average_vertical_profile.png', dpi=300, bbox_inches='tight')
    _ax.legend(bbox_to_anchor=(0.75, 0.15), loc='center', facecolor='gainsboro', framealpha=1)  #ax.set_title(f'Cast {cind}',)  #ax.text(60, 13, f'Cast {cind}')
    return


@app.cell
def _():
    return


if __name__ == "__main__":
    app.run()
