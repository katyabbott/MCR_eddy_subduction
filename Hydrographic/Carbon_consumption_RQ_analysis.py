import marimo

__generated_with = "0.23.8"
app = marimo.App()


@app.cell
def _():
    import marimo as mo

    return (mo,)


@app.cell
def _():
    import numpy as np
    import matplotlib.pyplot as plt
    import pandas as pd
    import xarray as xr
    from scipy import stats
    from scipy.stats import pearsonr, spearmanr
    import gsw
    import matplotlib
    import cmocean
    from numpy import random
    import seaborn as sns
    from scipy.optimize import curve_fit
    matplotlib.rcParams.update({'font.size': 15})
    return cmocean, gsw, np, pd, pearsonr, plt, spearmanr, xr


@app.cell
def _():
    wkdir = '/Users/katyabbott/Documents/MIT_WHOI_Joint_Program/Research_Projects/Microbial_respiration_CALYPSO/'
    hydrg_dir = wkdir + 'Data/Hydrographic/'
    btl_dir = wkdir + 'Data/Bottle_data/'
    fcm_dir = wkdir + 'Data/Flow cytometry/'
    other_data_dir = wkdir + 'Analyses/Hydrographic/'
    return hydrg_dir, other_data_dir


@app.cell
def _(gsw, hydrg_dir, other_data_dir, pd, xr):
    cast_carbon_df = pd.read_csv(other_data_dir+'All_Casts_CTD_data_FCM_POC_DOC.csv')
    cast_carbon_phase23 = cast_carbon_df[cast_carbon_df['Cast'] > 9 ].copy()

    cast_carbon_phase23['CTD_AOU_umol_L'] = cast_carbon_phase23['CTD_AOU']*((cast_carbon_phase23['CTD_Sigma0'] + 1000)/1000)


    ctd_ds = xr.open_dataset(hydrg_dir+ 'L3_CALYPSO_CTD_Calibrated.nc')
    ctd_ds['DEPTH'] = -gsw.z_from_p(ctd_ds.PRES, ctd_ds.LAT)

    ctd_ds['DOXY_UMOL-KG'] = ctd_ds['DOXY_PSAT']*gsw.O2sol(ctd_ds.SA, ctd_ds.CT, ctd_ds.PRES, ctd_ds.LON, ctd_ds.LAT)/100

    o2_sol = gsw.O2sol(ctd_ds.SA, ctd_ds.CT, ctd_ds.PRES, ctd_ds.LON, ctd_ds.LAT)
    o2_sol = o2_sol*((ctd_ds.SIGMA0.values + 1000)/1000) #convert from umol/kg to umol/L

    ctd_ds['AOU'] = o2_sol - o2_sol*ctd_ds['DOXY_PSAT']/100

    ctd_ds['AOU_umol_L'] = ctd_ds['AOU']*((ctd_ds.SIGMA0.values + 1000)/1000) #convert from umol/kg to umol/L
    return cast_carbon_df, cast_carbon_phase23


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ### Looking at C:N ratios
    """)
    return


@app.cell
def _(cast_carbon_phase23, plt):
    plt.scatter(cast_carbon_phase23['C/N ratio'], cast_carbon_phase23['Depth (m)'])

    plt.ylim(250, 0)
    plt.xlim(3, 9)
    return


@app.cell
def _(cast_carbon_df, cast_carbon_phase23, plt):
    plt.scatter(cast_carbon_df['C/N ratio'], cast_carbon_df['CTD_Chl']/cast_carbon_df['C (ug/L)'], zorder=0,
                s=125, color='blue', edgecolor='black', label='Euphotic data')

    plt.scatter(cast_carbon_phase23[cast_carbon_phase23['Feature'] == 'ACA_05']['C/N ratio'], 
                cast_carbon_phase23[cast_carbon_phase23['Feature'] == 'ACA_05']['CTD_Chl']/cast_carbon_phase23[cast_carbon_phase23['Feature'] == 'ACA_05']['C (ug/L)'],
                s=125, color='magenta', edgecolor='black', label='ACM (0.05)')


    plt.scatter(cast_carbon_phase23[cast_carbon_phase23['Feature'] == 'ACA_025']['C/N ratio'], 
                cast_carbon_phase23[cast_carbon_phase23['Feature'] == 'ACA_025']['CTD_Chl']/cast_carbon_phase23[cast_carbon_phase23['Feature'] == 'ACA_025']['C (ug/L)'],
                s=125, color='pink', edgecolor='black', label='ACM (0.025)', alpha=1)

    plt.scatter(cast_carbon_phase23[cast_carbon_phase23['Feature'] == 'Aphotic_background']['C/N ratio'], 
                cast_carbon_phase23[cast_carbon_phase23['Feature'] == 'Aphotic_background']['CTD_Chl']/cast_carbon_phase23[cast_carbon_phase23['Feature'] == 'Aphotic_background']['C (ug/L)'],
                s=125, color='green', edgecolor='black', label='Background', zorder=0)

    #plt.ylim(250, 0)
    plt.xlim(3, 9)
    plt.legend()
    #plt.semilogx()
    #plt.semilogy()
    return


@app.cell
def _(cast_carbon_df, pearsonr, spearmanr):
    c_n_df = cast_carbon_df[['C/N ratio', 'CTD_Chl', 'C (ug/L)', 'Depth (m)']].dropna().copy()

    c_n_df = c_n_df[c_n_df['C/N ratio'] < 20] # this value should be flagged

    print(pearsonr(c_n_df['C/N ratio'], c_n_df['CTD_Chl']/c_n_df['C (ug/L)']))

    print(spearmanr(c_n_df['C/N ratio'], c_n_df['CTD_Chl']/c_n_df['C (ug/L)']))
    return (c_n_df,)


@app.cell
def _(c_n_df, pearsonr):
    print(pearsonr(c_n_df['C/N ratio'], c_n_df['Depth (m)']))
    return


@app.cell
def _(cast_carbon_phase23, cmocean, np, plt):
    plt.figure(figsize=(6, 6), dpi=300)
    # plt.scatter(cast_poc_df[cast_poc_df['Depth (m)'] < 60]['CTD_POC'], cast_poc_df[cast_poc_df['Depth (m)'] < 60]['CTD_AOU'],
    #            s=75, color='deeppink', label='POC from $c_p$')
    _cmap = cmocean.cm.dense
    #plt.twiny()
    _cp = plt.scatter(cast_carbon_phase23[cast_carbon_phase23['Depth (m)'] < 50]['C (umol/L)'], cast_carbon_phase23[cast_carbon_phase23['Depth (m)'] < 50]['CTD_AOU_umol_L'], s=100, label='Euphotic', c=cast_carbon_phase23[cast_carbon_phase23['Depth (m)'] < 50]['CTD_Sigma0'], vmin=28.75, vmax=29, cmap=_cmap)
    plt.scatter(cast_carbon_phase23[cast_carbon_phase23['Feature'] == 'ACA_05']['C (umol/L)'], cast_carbon_phase23[cast_carbon_phase23['Feature'] == 'ACA_05']['CTD_AOU_umol_L'], s=150, c=cast_carbon_phase23[cast_carbon_phase23['Feature'] == 'ACA_05']['CTD_Sigma0'], edgecolor='black', lw=2, label='Intrusion (strong)', vmin=28.75, vmax=29, cmap=_cmap, marker='d')
    plt.scatter(cast_carbon_phase23[cast_carbon_phase23['Feature'] == 'ACA_025']['C (umol/L)'], cast_carbon_phase23[cast_carbon_phase23['Feature'] == 'ACA_025']['CTD_AOU_umol_L'], s=150, c=cast_carbon_phase23[cast_carbon_phase23['Feature'] == 'ACA_025']['CTD_Sigma0'], edgecolor='gray', lw=2, zorder=0, marker='d', label='Intrusion (weak)', vmin=28.75, vmax=29, cmap=_cmap)
    plt.scatter(cast_carbon_phase23[cast_carbon_phase23['Depth (m)'] > 50]['C (umol/L)'], cast_carbon_phase23[cast_carbon_phase23['Depth (m)'] > 50]['CTD_AOU_umol_L'], s=100, label='Aphotic', c='gray', vmin=28.75, vmax=29, zorder=-2)
    plt.xlabel('POC ($\\mu$mol L$^{-1}$)')
    plt.ylabel('AOU ($\\mu$mol L$^{-1}$)')
    plt.legend(fontsize=14)
    plt.title('AOU:POC from bottle samples')
    plt.colorbar(_cp, label='Potential density anomaly (kg m$^{-3}$)', extend='both')
    plt.xlim(0, 13)
    xes = np.arange(0, 15)
    yes = 12 - xes * 1.5
    # plt.xlim(0, 60)
    # plt.ylim(0, 60)
    # plt.plot(1.1*np.arange(10, 40), np.arange(30, 0, -1), linestyle='dashed', color='black',
    #         zorder=-1, linewidth=2)
    #plt.plot(np.arange(0, 14, .5), -1.5*np.arange(0, 14, .5) + 15, color='black', lw=4, zorder=0, ls='dashed')
    #plt.plot(np.arange(0, 14, .5), -10*np.arange(0, 14, .5) + 80, color='black', lw=4, zorder=0, ls='dashed')
    #plt.ylim(-10, 50.5)
    plt.plot(xes, yes, c='black', ls='dashed', zorder=-1)

    plt.savefig('/Users/katyabbott/Documents/MIT_WHOI_Joint_Program/Research_Projects/Microbial_respiration_CALYPSO/Manuscript/Figures/'\
                'PDF_vector_figures/RQ_estimate_POC_vs_AOU.pdf', dpi=300, bbox_inches='tight', format='pdf')
    return


@app.cell
def _():
    # _fig, _axes = plt.subplots(1, 4, figsize=(18, 6))
    # for _i, _param in enumerate(['C (ug/L)', 'Bacteria_carbon_ug/L', 'CTD_Chl', 'CTD_AOU']):
    #     _ax = _axes[_i]
    #     _ax.set_xlabel(_param)
    #     _ax.scatter(cast_carbon_phase23[cast_carbon_phase23['Depth (m)'] <= 50][_param], cast_carbon_phase23[cast_carbon_phase23['Depth (m)'] <= 50]['Depth (m)'], s=200, label='Euphotic', c='slateblue', marker='*', vmin=28.75, vmax=29.0)
    #     _ax.scatter(cast_carbon_phase23[cast_carbon_phase23['Depth (m)'] > 50][_param], cast_carbon_phase23[cast_carbon_phase23['Depth (m)'] > 50]['Depth (m)'], s=75, vmin=28.75, vmax=29.0, c='slateblue')
    #     _ax.scatter(cast_carbon_phase23[cast_carbon_phase23['Feature'] == 'ACA_05'][_param], cast_carbon_phase23[cast_carbon_phase23['Feature'] == 'ACA_05']['Depth (m)'], s=150, c='orange', edgecolor='black', label='Intrusion', lw=1.5, marker='d', vmin=28.75, vmax=29.0, zorder=3)
    #     _ax.scatter(cast_carbon_phase23[cast_carbon_phase23['Feature'] == 'ACA_025'][_param], cast_carbon_phase23[cast_carbon_phase23['Feature'] == 'ACA_025']['Depth (m)'], s=150, c='orange', edgecolor=None, lw=2, marker='d', vmin=28.75, vmax=29.0)
    # _axes[0].scatter([], [], c='gray', label='Aphotic', s=75)
    # _axes[0].set_ylabel('Depth (m)')
    # _axes[0].legend()
    # _axes[1].set_xlabel('($\\mu$g/L)')
    # _axes[2].set_xlabel('($\\mu$g/L)')
    # _axes[3].set_xlabel('($\\mu$mol/kg)')
    # for _ax in _axes:
    #     _ax.set_ylim(300, 0)
    # _axes[2].semilogx()
    # _axes[2].set_xlim(0.004)
    # _axes[0].set_title('POC')
    # _axes[1].set_title('Bacterial carbon')
    # _axes[2].set_title('Chl')
    # #axes[0].set_xlabel('POC (from GFF filter) ($\mu$mol/L)')
    # #plt.title('Depth:POC from bottle samples')
    # #plt.colorbar(label = 'Potential density (kg/m$^3$)', extend='both')
    # #plt.plot(np.arange(0, 14, .5), -1.5*np.arange(0, 14, .5) + 15, color='black', lw=4, zorder=0, ls='dashed')
    # #plt.plot(np.arange(0, 14, .5), -10*np.arange(0, 14, .5) + 80, color='black', lw=4, zorder=0, ls='dashed')
    # #plt.xlim(0, 13)
    # #axes[1].semilogx()
    # #plt.ylim(-10, 50.5)
    # _axes[3].set_title('AOU')
    return


@app.cell
def _(cast_carbon_df, cast_carbon_phase23):
    cast_carbon_df['Chl:C'] = cast_carbon_df['CTD_Chl']/cast_carbon_df['C (ug/L)']
    cast_carbon_phase23['Chl:C'] = cast_carbon_phase23['CTD_Chl']/cast_carbon_phase23['C (ug/L)']
    return


@app.cell
def _(np, plt):
    import matplotlib.colors as mcolors

    def truncate_colormap(_cmap, minval=0.0, maxval=1.0, n=256):
        """Return a truncated colormap."""
        _cmap = plt.get_cmap(_cmap)
        new_colors = _cmap(np.linspace(minval, maxval, n))
        return mcolors.LinearSegmentedColormap.from_list(f'trunc({_cmap.name},{minval},{maxval})', new_colors)

    return (truncate_colormap,)


@app.cell
def _(cast_carbon_phase23, np, plt, truncate_colormap):
    _fig, _axes = plt.subplots(2, 2, figsize=(10, 12), dpi=350)
    _axes = _axes.ravel()
    _cmap = truncate_colormap('Blues', 0.2, 1.0)
    mappable = None
    for _i, _param in enumerate(['Bacteria_carbon_ug/L', 'CTD_Chl', 'CTD_AOU', 'Chl:C']):  # will store one scatter to use for the colorbar
        _ax = _axes[_i]
        _ax.set_xlabel(_param)
        sc_bg_shallow = _ax.scatter(cast_carbon_phase23[cast_carbon_phase23['Depth (m)'] <= 50][_param], cast_carbon_phase23[cast_carbon_phase23['Depth (m)'] <= 50]['Depth (m)'], s=50, c=cast_carbon_phase23[cast_carbon_phase23['Depth (m)'] <= 50]['CTD_AOU'], clip_on=False, zorder=10, cmap=_cmap, vmin=0, vmax=60)
        sc_bg_deep = _ax.scatter(cast_carbon_phase23[cast_carbon_phase23['Depth (m)'] > 50][_param], cast_carbon_phase23[cast_carbon_phase23['Depth (m)'] > 50]['Depth (m)'], c=cast_carbon_phase23[cast_carbon_phase23['Depth (m)'] > 50]['CTD_AOU'], s=50, zorder=9, cmap=_cmap, vmin=0, vmax=60)
        sc_strong = _ax.scatter(cast_carbon_phase23[cast_carbon_phase23['Feature'] == 'ACA_05'][_param], cast_carbon_phase23[cast_carbon_phase23['Feature'] == 'ACA_05']['Depth (m)'], s=150, edgecolor='black', lw=1.5, marker='d', c=cast_carbon_phase23[cast_carbon_phase23['Feature'] == 'ACA_05']['CTD_AOU'], cmap=_cmap, vmin=0, vmax=70, zorder=12)
        sc_weak = _ax.scatter(cast_carbon_phase23[cast_carbon_phase23['Feature'] == 'ACA_025'][_param], cast_carbon_phase23[cast_carbon_phase23['Feature'] == 'ACA_025']['Depth (m)'], s=125, c=cast_carbon_phase23[cast_carbon_phase23['Feature'] == 'ACA_025']['CTD_AOU'], cmap=_cmap, edgecolor='darkgray', lw=1.5, marker='d', clip_on=False, zorder=11, vmin=0, vmax=60)
        mappable = sc_bg_shallow
    _axes[0].scatter([], [], c='lightskyblue', vmin=0, vmax=50, label='Intrusion (strong)', s=150, edgecolor='black', marker='d', lw=1.5)
    _axes[0].scatter([], [], c='steelblue', vmin=0, vmax=50, label='Intrusion (weak)', s=125, edgecolor='darkgray', marker='d', lw=1.5)
    _axes[0].scatter([], [], c='navy', vmin=0, vmax=50, label='Background', s=100)
    _axes[0].set_ylabel('Depth (m)')
    _axes[2].set_ylabel('Depth (m)')
    _axes[0].legend(loc='lower right', framealpha=1, fontsize=14)
    _axes[1].set_xlabel('($\\mu$g L$^{-1}$)')
    _axes[0].set_xlabel('($\\mu$g L$^{-1}$)')
    _axes[2].set_xlabel('($\\mu$mol kg$^{-1}$)')
    _axes[3].set_xlabel('')
    for _ax in _axes:
        _ax.set_ylim(500, 0)
        _ax.set_axisbelow(True)
        _ax.grid()
    _axes[1].semilogx()
    _axes[1].set_xlim(0.004)
    _axes[3].set_title('Chl:C')
    _axes[0].set_title('Non-photosynthetic \n bacterioplankton carbon')
    _axes[1].set_title('Chl')
    _axes[2].set_title('AOU')
    _axes[1].set_yticklabels('')
    _axes[3].set_yticklabels('')
    _labels = ['A', 'B', 'C', 'D']
    for _ax, lab in zip(_axes, _labels):
        _ax.text(0.075, 0.025, lab, transform=_ax.transAxes, fontsize=16, fontweight='bold', ha='right', va='bottom', bbox=dict(boxstyle='round,pad=0.15', facecolor='white', alpha=0.8, edgecolor='none'), zorder=20)
    plt.subplots_adjust(wspace=0.05, hspace=0.25)
    pos2 = _axes[2].get_position()
    pos3 = _axes[3].get_position()
    cbar_left = pos2.x0
    cbar_right = pos3.x1
    cbar_bottom = pos2.y0 - 0.08  # store one of the scatter handles to drive the colorbar
    cbar_height = 0.02
    cax = _fig.add_axes([cbar_left, cbar_bottom, cbar_right - cbar_left, cbar_height])
    # legend “dummy” points
    cb = _fig.colorbar(mappable, cax=cax, orientation='horizontal', extend='both')
    cb.set_label('AOU ($\\mu$mol kg$^{-1}$)')



    _btm = 260
    _scale_factor = 2

    def _forward(x):
        return np.array([a if a < _btm else a / _scale_factor + _btm / _scale_factor for a in x])

    def _inverse(x):
        return np.array([a if a < _btm else a * _scale_factor + _btm * _scale_factor for a in x])

    for _ax in _axes:
        _ax.set_yscale('function', functions=(_forward, _inverse))
        _ax.set_yticks([0, 50, 100, 150, 200, 250, 300, 350, 400, 450, 500])
        if _ax in [_axes[1], _axes[3]]:
            _ax.set_yticklabels([])


    # get the combined position of the bottom two axes (C and D)
    # [left, bottom, width, height] in figure coordinates
    # -----------------------------------------------


    plt.savefig('/Users/katyabbott/Documents/MIT_WHOI_Joint_Program/Research_Projects/Microbial_respiration_CALYPSO/Manuscript/Figures/'\
                'PDF_vector_figures/Fig3_Intrusion_anomalies_Chl_AOU_BCarb_Chl-C.pdf', dpi=300, bbox_inches='tight', format='pdf')

    plt.show()  # tweak padding as needed

    return


@app.cell
def _(cast_carbon_phase23, plt):
    _fig, _ax = plt.subplots(figsize=(5, 5), dpi=300)
    _param = 'CTD_AOU'
    _ax.scatter(cast_carbon_phase23[cast_carbon_phase23['Depth (m)'] <= 50][_param], cast_carbon_phase23[cast_carbon_phase23['Depth (m)'] <= 50]['Chl:C'], s=150, label='Euphotic', c='orange', marker='+', clip_on=False, zorder=10, vmin=28.75, vmax=29.0)
    _ax.scatter(cast_carbon_phase23[cast_carbon_phase23['Feature'] == 'ACA_05'][_param], cast_carbon_phase23[cast_carbon_phase23['Feature'] == 'ACA_05']['Chl:C'], s=150, edgecolor='black', lw=1.5, marker='d', c='orange', vmin=28.75, vmax=29.0, zorder=12, label='Intrusion (strong)')
    _ax.scatter(cast_carbon_phase23[cast_carbon_phase23['Feature'] == 'ACA_025'][_param], cast_carbon_phase23[cast_carbon_phase23['Feature'] == 'ACA_025']['Chl:C'], s=125, c='orange', edgecolor='darkgray', lw=2, marker='d', clip_on=False, zorder=11, vmin=28.75, vmax=29.0, label='Intrusion (weak)')
    _ax.scatter(cast_carbon_phase23[cast_carbon_phase23['Depth (m)'] > 50][_param], cast_carbon_phase23[cast_carbon_phase23['Depth (m)'] > 50]['Chl:C'], s=100, zorder=9, label='Aphotic background', vmin=28.75, vmax=29.0, c='gray')
    plt.semilogy()
    plt.xlabel('AOU ($\\mu$mol kg$^{-1}$)')
    plt.ylabel('Chl:C')
    plt.legend(bbox_to_anchor=(1.05, 1), loc='upper left', fontsize=12)
    plt.grid()


    plt.savefig('/Users/katyabbott/Documents/MIT_WHOI_Joint_Program/Research_Projects/Microbial_respiration_CALYPSO/Manuscript/Figures/'\
                'PDF_vector_figures/Chl-C_vs_AOU.pdf', dpi=300, bbox_inches='tight', format='pdf')

    plt.show()
    return


@app.cell
def _(cast_carbon_phase23, np):
    np.corrcoef(cast_carbon_phase23.dropna(subset='Chl:C')['CTD_AOU'], cast_carbon_phase23.dropna(subset='Chl:C')['Chl:C'])
    return


@app.cell
def _(cast_carbon_phase23, np, pearsonr):
    pearsonr(cast_carbon_phase23.dropna(subset='Chl:C')['CTD_AOU'], np.log(cast_carbon_phase23.dropna(subset='Chl:C')['Chl:C']))
    return


@app.cell
def _(cast_carbon_phase23):
    cast_carbon_phase23['Phototrophs_cells-mL'] = cast_carbon_phase23['Syn_cells-mL'] + cast_carbon_phase23['Euks_cells-mL'] +  cast_carbon_phase23['Pro_cells-mL']

    cast_carbon_phase23['Microbial_cells-mL'] = cast_carbon_phase23['Phototrophs_cells-mL'] + cast_carbon_phase23['Bacteria_cells-mL']
    return


@app.cell
def _():
    # _carbon_key = 'Microbial_carbon_ug/L'  # CTD_POC C (ug/L)
    # _bacteria_key = 'Bacteria_carbon_ug/L'
    # plt.figure(figsize=(5, 8))
    # plt.scatter(100 * cast_carbon_phase23[cast_carbon_phase23['Depth (m)'] <= 50][_bacteria_key] / cast_carbon_phase23[cast_carbon_phase23['Depth (m)'] <= 50][_carbon_key], cast_carbon_phase23[cast_carbon_phase23['Depth (m)'] <= 50]['Depth (m)'], s=75, label='Euphotic', c='orange', vmin=28.75, vmax=29.0)
    # plt.scatter(100 * cast_carbon_phase23[cast_carbon_phase23['Depth (m)'] > 50][_bacteria_key] / cast_carbon_phase23[cast_carbon_phase23['Depth (m)'] > 50][_carbon_key], cast_carbon_phase23[cast_carbon_phase23['Depth (m)'] > 50]['Depth (m)'], s=75, label='Aphotic', vmin=28.75, vmax=29.0, c='gray')
    # plt.scatter(100 * cast_carbon_phase23[cast_carbon_phase23['Feature'] == 'ACA_05'][_bacteria_key] / cast_carbon_phase23[cast_carbon_phase23['Feature'] == 'ACA_05'][_carbon_key], cast_carbon_phase23[cast_carbon_phase23['Feature'] == 'ACA_05']['Depth (m)'], lw=2, s=80, c=cast_carbon_phase23[cast_carbon_phase23['Feature'] == 'ACA_05']['CTD_SA'], edgecolor='black', label='Intrusion', vmin=28.75, vmax=29.0)
    # plt.scatter(100 * cast_carbon_phase23[cast_carbon_phase23['Feature'] == 'ACA_025'][_bacteria_key] / cast_carbon_phase23[cast_carbon_phase23['Feature'] == 'ACA_025'][_carbon_key], cast_carbon_phase23[cast_carbon_phase23['Feature'] == 'ACA_025']['Depth (m)'], s=75, c=cast_carbon_phase23[cast_carbon_phase23['Feature'] == 'ACA_025']['CTD_SA'], edgecolor='gray', lw=2, vmin=28.75, vmax=29.0)
    # plt.xlabel('Bacterial fraction of overall microbial POC (%)')
    # plt.ylabel('Depth')
    # plt.title('')
    # plt.legend()
    # #plt.colorbar(label = 'Potential density (kg/m$^3$)', extend='both')
    # #plt.xlim(0, 50*1e3)
    # plt.ylim(300, 0)

    # plt.show()
    return


@app.cell
def _(cast_carbon_phase23, plt):
    _carbon_key = 'Microbial_carbon_ug/L'  # CTD_POC C (ug/L)
    _bacteria_key = 'Bacteria_carbon_ug/L'
    plt.figure(figsize=(5, 5), dpi=300)
    plt.scatter(cast_carbon_phase23[cast_carbon_phase23['Depth (m)'] <= 50]['CTD_AOU'], 100 * cast_carbon_phase23[cast_carbon_phase23['Depth (m)'] <= 50][_bacteria_key] / cast_carbon_phase23[cast_carbon_phase23['Depth (m)'] <= 50][_carbon_key], s=100, label='Euphotic', c='orange', zorder=2, vmin=28.75, vmax=29.0)
    plt.scatter(cast_carbon_phase23[cast_carbon_phase23['Feature'] == 'ACA_05']['CTD_AOU'], 100 * cast_carbon_phase23[cast_carbon_phase23['Feature'] == 'ACA_05'][_bacteria_key] / cast_carbon_phase23[cast_carbon_phase23['Feature'] == 'ACA_05'][_carbon_key], lw=1.5, s=150, c='orange', edgecolor='black', label='Intrusion (strong)', marker='d', vmin=28.75, vmax=29.0, zorder=4)
    plt.scatter(cast_carbon_phase23[cast_carbon_phase23['Feature'] == 'ACA_025']['CTD_AOU'], 100 * cast_carbon_phase23[cast_carbon_phase23['Feature'] == 'ACA_025'][_bacteria_key] / cast_carbon_phase23[cast_carbon_phase23['Feature'] == 'ACA_025'][_carbon_key], s=150, c='orange', edgecolor='darkgray', lw=2, marker='d', label='Intrusion (weak)', zorder=3, vmin=28.75, vmax=29.0)
    plt.scatter(cast_carbon_phase23[cast_carbon_phase23['Depth (m)'] > 50]['CTD_AOU'], 100 * cast_carbon_phase23[cast_carbon_phase23['Depth (m)'] > 50][_bacteria_key] / cast_carbon_phase23[cast_carbon_phase23['Depth (m)'] > 50][_carbon_key], s=100, label='Aphotic', vmin=28.75, vmax=29.0, c='gray', zorder=2)
    plt.ylabel('Bacterioplankton fraction of \n overall microbial POC (%)')
    plt.xlabel('AOU ($\\mu$mol kg$^{-1}$)')
    plt.title('')
    plt.legend(facecolor='gainsboro', framealpha=1, fontsize=12)
    plt.grid(zorder=-10)
    #plt.colorbar(label = 'Potential density (kg/m$^3$)', extend='both')
    #plt.ylim(300, 0)
    #plt.xlim(0, 50*1e3)
    plt.ylim(40, 100)


    plt.savefig('/Users/katyabbott/Documents/MIT_WHOI_Joint_Program/Research_Projects/Microbial_respiration_CALYPSO/Manuscript/Figures/'\
                'PDF_vector_figures/bacterial_carbon_percent_vs_AOU.pdf', dpi=300, bbox_inches='tight', format='pdf')

    plt.show()
    return


@app.cell
def _(cast_carbon_df, np, spearmanr):
    _x = cast_carbon_df[(cast_carbon_df['Feature'] == 'ACA_05') | (cast_carbon_df['Feature'] == 'ACA_025')]['DOC_UMOL_L_C'].values
    _y = cast_carbon_df[(cast_carbon_df['Feature'] == 'ACA_05') | (cast_carbon_df['Feature'] == 'ACA_025')]['CTD_AOU'].values
    _nan_ind = np.isnan(_x) | np.isnan(_y)
    spearmanr(_x[~_nan_ind], _y[~_nan_ind])
    return


@app.cell
def _(cast_carbon_df, np, spearmanr):
    _x = cast_carbon_df['DOC_UMOL_L_C'].values
    _y = cast_carbon_df['CTD_AOU'].values
    _nan_ind = np.isnan(_x) | np.isnan(_y)
    spearmanr(_x[~_nan_ind], _y[~_nan_ind])
    return


@app.cell
def _(cast_carbon_phase23):
    from pingouin import ancova, read_dataset

    df = cast_carbon_phase23[~cast_carbon_phase23['DOC_UMOL_L_C'].isna()].copy()
    df['Intrusion'] = 0
    df.loc[(df['Feature'] == 'ACA_05') | (df['Feature'] == 'ACA_025'), 'Intrusion'] = 1
    df = df[(df['Depth (m)'] > 0) & (df['Depth (m)'] < 300)]
    ancova(data=df, dv='DOC_UMOL_L_C', covar='Depth (m)', between='Intrusion')
    return ancova, df


@app.cell
def _(df):
    df['Intrusion'].sum()
    return


@app.cell
def _(ancova, cast_carbon_phase23, np):
    df_ancova = cast_carbon_phase23[~cast_carbon_phase23['C (ug/L)'].isna()].copy()

    df_ancova['C_log'] = np.log(df_ancova['C (ug/L)'])

    df_ancova['Intrusion'] = 0
    df_ancova.loc[(df_ancova['Feature'] == 'ACA_05') | (df_ancova['Feature'] == 'ACA_025'), 'Intrusion'] = 1
    df_ancova = df_ancova[(df_ancova['Depth (m)'] > 0) & (df_ancova['Depth (m)'] < 300)]

    ancova(data=df_ancova, dv='C_log', covar='Depth (m)', between='Intrusion')
    return (df_ancova,)


@app.cell
def _(df_ancova):
    df_ancova['Intrusion'].sum()
    return


@app.cell
def _(ancova, cast_carbon_phase23):
    df_ancova_1 = cast_carbon_phase23[~cast_carbon_phase23['CTD_AOU'].isna()].copy()
    df_ancova_1['Intrusion'] = 0
    df_ancova_1.loc[(df_ancova_1['Feature'] == 'ACA_05') | (df_ancova_1['Feature'] == 'ACA_025'), 'Intrusion'] = 1
    df_ancova_1 = df_ancova_1[(df_ancova_1['Depth (m)'] > 0) & (df_ancova_1['Depth (m)'] < 300)]
    ancova(data=df_ancova_1, dv='CTD_AOU', covar='Depth (m)', between='Intrusion')
    return


@app.cell
def _(ancova, cast_carbon_phase23, np):
    df_ancova_2 = cast_carbon_phase23[~cast_carbon_phase23['CTD_Chl'].isna()].copy()
    df_ancova_2['Chl_log'] = np.log(df_ancova_2['CTD_Chl'])
    df_ancova_2['Intrusion'] = 0
    df_ancova_2.loc[(df_ancova_2['Feature'] == 'ACA_05') | (df_ancova_2['Feature'] == 'ACA_025'), 'Intrusion'] = 1
    df_ancova_2 = df_ancova_2[(df_ancova_2['Depth (m)'] > 0) & (df_ancova_2['Depth (m)'] < 300)]
    ancova(data=df_ancova_2, dv='Chl_log', covar='Depth (m)', between='Intrusion')
    return (df_ancova_2,)


@app.cell
def _(df_ancova_2):
    df_ancova_2['Intrusion'].sum()
    return


@app.cell
def _(cast_carbon_df, cmocean, plt):
    _fig, (_ax1, _ax2) = plt.subplots(1, 2, figsize=(10, 5), dpi=300)
    strong_intr_ind = cast_carbon_df['Feature'] == 'ACA_05'
    weak_intr_ind = cast_carbon_df['Feature'] == 'ACA_025'
    nonintr_ind = (cast_carbon_df['Feature'] == 'Aphotic_background') | (cast_carbon_df['Feature'] == 'Photic_zone')
    cast_carbon_df[strong_intr_ind | weak_intr_ind].plot.scatter(y='Depth (m)', x='DOC_UMOL_L_C', ax=_ax1, color='orange', marker='d', s=125, zorder=10, label='Intrusion')
    cast_carbon_df[nonintr_ind].plot.scatter(y='Depth (m)', x='DOC_UMOL_L_C', ax=_ax1, color='gray', zorder=9, label='Background', s=60)
    _ax1.set_ylim(300, 0)
    _ax1.set_xlabel('DOC ($\\mu$mol C L$^{-1}$)')
    _ax1.legend(fontsize=14, framealpha=1, facecolor='gainsboro')
    _cp = _ax2.scatter(cast_carbon_df[strong_intr_ind | weak_intr_ind]['DOC_UMOL_L_C'], cast_carbon_df[strong_intr_ind | weak_intr_ind]['CTD_AOU'], s=150, c=cast_carbon_df[strong_intr_ind | weak_intr_ind]['CTD_Sigma0'], edgecolor='black', zorder=10, cmap=cmocean.cm.dense, marker='d', vmin=28.85, vmax=29.05)
    _ax2.scatter(cast_carbon_df[nonintr_ind]['DOC_UMOL_L_C'], cast_carbon_df[nonintr_ind]['CTD_AOU'], s=60, c='gray', zorder=5)
    plt.colorbar(_cp, label='Intrusion density anomaly (kg m$^{-3}$)', ax=_ax2)
    _ax2.set_xlabel('DOC ($\\mu$mol C L$^{-1}$)')
    _ax2.set_ylabel('AOU ($\\mu$mol O$_2$ kg$^{-1})$')
    for _ax in (_ax1, _ax2):
        _ax.grid(zorder=-2, alpha=0.5)
    plt.subplots_adjust(wspace=0.25)
    _labels = ['A', 'B']
    for _i, _ax in enumerate((_ax1, _ax2)):
    #plt.savefig('../../Manuscript/Figures/SupportingInfo/DOC_intrusions_background_comparison.png', dpi=300, bbox_inches='tight')
        _ax.text(-0.1, -0.1, _labels[_i], weight='bold', fontsize=16, transform=_ax.transAxes)

        plt.savefig('/Users/katyabbott/Documents/MIT_WHOI_Joint_Program/Research_Projects/Microbial_respiration_CALYPSO/Manuscript/Figures/'\
                'PDF_vector_figures/DOC_intrusions_background_comparison_112525.pdf', dpi=300, bbox_inches='tight', format='pdf')


    plt.show()
    return


@app.cell
def _(cast_carbon_df):
    cast_carbon_df['Picophyto_cells-mL'] = cast_carbon_df['Pro_cells-mL'] + cast_carbon_df['Syn_cells-mL'] + cast_carbon_df['Euks_cells-mL']
    return


@app.cell
def _(cast_carbon_df, plt):
    _fig, (_ax1, _ax2) = plt.subplots(1, 2, figsize=(10, 5), dpi=300)
    _ax1.scatter(cast_carbon_df['Picophyto_cells-mL'], cast_carbon_df['CTD_Sigma0'], c='black', zorder=10, s=50)
    _ax2.scatter(cast_carbon_df['Bacteria_cells-mL'], cast_carbon_df['CTD_Sigma0'], c='black', zorder=10, s=50)
    _ax2.set_yticklabels([])
    _ax1.set_ylabel('Potential density anomaly (kg m$^{-3}$)')
    _ax1.semilogx()
    _ax1.grid()
    _ax2.grid()
    _ax1.set_xlabel('(cells mL$^{-1}$)')
    _ax2.set_xlabel(' (cells mL$^{-1}$)')
    _ax1.set_title('Picophytoplankton')
    _ax2.set_title('Non-photosynthetic \n bacterioplankton')
    plt.subplots_adjust(wspace=0.1)
    for _ax in (_ax1, _ax2):
        _ax.set_ylim(29.2, 28.5)

    plt.show()
    return


@app.cell
def _():
    return


@app.cell
def _():
    return


@app.cell
def _():
    return


if __name__ == "__main__":
    app.run()
