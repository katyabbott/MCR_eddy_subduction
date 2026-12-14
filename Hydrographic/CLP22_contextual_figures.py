import marimo

__generated_with = "0.23.8"
app = marimo.App()


@app.cell
def _():
    import marimo as mo

    return (mo,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    # Context figures for 2022 CALYPSO cruise
    """)
    return


@app.cell
def _():
    import matplotlib.pyplot as plt
    from scipy.io import loadmat
    import scipy.interpolate
    import numpy as np
    import gsw
    import xarray as xr
    import glob, os
    import pandas as pd
    import matplotlib.ticker as mticker
    import matplotlib as mpl
    from matplotlib import colors
    from mpl_toolkits.axes_grid1 import make_axes_locatable
    import cmocean
    import pickle
    from sklearn import linear_model
    from sklearn.utils import shuffle
    import seaborn as sns
    import cartopy
    import cartopy.crs as ccrs
    import matplotlib.patheffects as pe
    import colorcet as cc
    from matplotlib.colors import LogNorm

    return (
        LogNorm,
        cartopy,
        ccrs,
        cmocean,
        glob,
        gsw,
        mpl,
        mticker,
        np,
        pd,
        pe,
        plt,
        scipy,
        shuffle,
        sns,
        xr,
    )


@app.cell
def _():
    CB_color_cycle = ['#377eb8', '#ff7f00', '#4daf4a',
                      '#f781bf', '#a65628', '#984ea3',
                      '#999999', '#e41a1c', '#dede00']
    return (CB_color_cycle,)


@app.cell
def _(sns):
    sns.set(style="white", font_scale=1.5, font='Verdana')
    return


@app.cell
def _(np):
    def haversine_np(lon1, lat1, lon2, lat2):
        """
        Calculate the great circle distance between two points
        on the earth (specified in decimal degrees)

        All args must be of equal length.    

        """
        lon1, lat1, lon2, lat2 = map(np.radians, [lon1, lat1, lon2, lat2])

        dlon = lon2 - lon1
        dlat = lat2 - lat1

        a = np.sin(dlat/2.0)**2 + np.cos(lat1) * np.cos(lat2) * np.sin(dlon/2.0)**2

        c = 2 * np.arcsin(np.sqrt(a))
        km = 6367 * c
        return km

    return


@app.cell
def _():
    wkdir = '/Users/katyabbott/Documents/MIT_WHOI_Joint_Program/Research_Projects/Microbial_respiration_CALYPSO/'
    resp_dir = 'Data/Respiration/'
    hydrg_dir = 'Data/Hydrographic/'
    return hydrg_dir, resp_dir, wkdir


@app.cell
def _(gsw, hydrg_dir, wkdir, xr):
    ecoctd = xr.open_dataset(wkdir + hydrg_dir + 'L3_EcoCTD_Calibrated_with_optical_backscatter.nc')
    _o2_sol = gsw.O2sol(ecoctd.CTD_SA, ecoctd.CTD_CT, ecoctd.pressure, ecoctd.CTD_lon, ecoctd.CTD_lat)
    #pressure = np.tile()
    _o2_sol = _o2_sol * ((ecoctd.CTD_Sigma0.values + 1000) / 1000)
    o2_conc_CTD = ecoctd['OXY_O2sat'].values * _o2_sol / 100
    AOU = _o2_sol - o2_conc_CTD
    ecoctd['AOU'] = AOU
    ecoctd['AOU'].attrs = {'Long_name': 'Apparent oxygen utilization', 'units': 'umol/L'}  #convert from umol/kg to umol/L
    slope_factor = 5.36064586
    deep_offset = 0.0603
    ecoctd['FLS_chl'] = (ecoctd['FLS_chl'] + 0.16) / 2.65

    # Manually applying correction to Chl calibration for EcoCTD data
    ecoctd['FLS_chl'] = (ecoctd['FLS_chl'] - deep_offset) * slope_factor
    # see data report for more details
    return (ecoctd,)


@app.cell
def _(gsw, hydrg_dir, wkdir, xr):
    ctd = xr.open_dataset(wkdir + hydrg_dir + 'L3_CALYPSO_CTD_Calibrated.nc')
    ctd['DEPTH'] = -gsw.z_from_p(ctd.PRES, ctd.LAT)
    ctd['DOXY_UMOL-KG'] = ctd['DOXY_PSAT'] * gsw.O2sol(ctd.SA, ctd.CT, ctd.PRES, ctd.LON, ctd.LAT) / 100
    _o2_sol = gsw.O2sol(ctd.SA, ctd.CT, ctd.PRES, ctd.LON, ctd.LAT)
    _o2_sol = _o2_sol * ((ctd.SIGMA0.values + 1000) / 1000)
    ctd['AOU'] = _o2_sol - _o2_sol * ctd['DOXY_PSAT'] / 100  #convert from umol/kg to umol/L
    return (ctd,)


@app.cell
def _(ecoctd, np, pd):
    df = pd.DataFrame({'temp': ecoctd.CTD_CT.values.ravel(), 'salt': ecoctd.CTD_SA.values.ravel()})
    df['chl'] = np.log10(ecoctd.FLS_chl.values.ravel())
    df['O2sat'] = ecoctd.OXY_O2sat.values.ravel()
    df['bbp'] = ecoctd.FLS_bbp2.values.ravel()
    return (df,)


@app.cell
def _(ctd, np, pd):
    df_ctd = pd.DataFrame({'temp': ctd.CT.values.ravel(),
                           'salt': ctd.SA.values.ravel()})
    df_ctd['Chl'] = np.log10(ctd.CHLA.values.ravel())
    df_ctd['Nitrate'] = ctd.NITRATE.values.ravel()
    df_ctd['cast'] = np.repeat(ctd.CAST, ctd.dims['n_levels'])
    return (df_ctd,)


@app.cell
def _(df_ctd):
    df_ctd_1 = df_ctd[df_ctd['salt'] > 38]
    return (df_ctd_1,)


@app.cell
def _(df, gsw, np):
    sa_array = np.arange(np.nanmin(df['salt']) - .2, np.nanmax(df['salt']) + .2, .1)
    ct_array = np.arange(np.nanmin(df['temp']) - .2, np.nanmax(df['temp']) + .2, .1)

    sa_grid, ct_grid = np.meshgrid(sa_array, ct_array)

    sigma_grid = gsw.sigma0(sa_grid, ct_grid)
    return ct_array, ct_grid, sa_array, sa_grid, sigma_grid


@app.cell
def _(df, np):
    oxy = df.O2sat.values
    _nan_ind = ~np.isnan(oxy)
    salt = df.salt.values[_nan_ind]
    temp = df.temp.values[_nan_ind]
    oxy = oxy[_nan_ind]
    return oxy, salt, temp


@app.cell
def _(oxy, salt, shuffle, temp):
    S, T, O2 = shuffle(salt, temp, oxy, random_state=0)
    return O2, S, T


@app.cell
def _(
    O2,
    S,
    T,
    cmocean,
    ct_array,
    ct_grid,
    np,
    plt,
    sa_array,
    sa_grid,
    sigma_grid,
):
    plt.figure(figsize=(10, 7))
    cp = plt.scatter(S, T, c=O2, alpha=0.25, s=1, cmap=cmocean.cm.matter)
    cbar = plt.colorbar(cp, label='Dissolved oxygen (% saturation)')
    _CS = plt.contour(sa_grid, ct_grid, sigma_grid, colors='black', zorder=0, linewidths=1, linestyles='dashed')
    _label_levels = np.array([_CS.levels[2], _CS.levels[3], _CS.levels[6]])
    plt.clabel(_CS, _label_levels, fontsize=15, inline_spacing=10, fmt='%2.1f', zorder=-1)  # Label every second level
    plt.ylim(ct_array[0] + 0.05, ct_array[-1] - 0.01)
    plt.xlim(sa_array[0] + 0.23, sa_array[-1] - 0.12)
    plt.gca().tick_params(bottom=True, left=True)
    cbar.solids.set(alpha=1)
    plt.xlabel('Absolute Salinity')
    #plt.savefig('figures/context_figures/TS_plot_oxygen.png', dpi=300, bbox_inches='tight')
    plt.ylabel('Conservative temperature ($\\degree$C)')
    return


@app.cell
def _(
    S,
    T,
    cmocean,
    ct_array,
    ct_grid,
    df_ctd_1,
    np,
    plt,
    sa_array,
    sa_grid,
    sigma_grid,
):
    plt.figure(figsize=(10, 7))
    plt.scatter(S, T, s=0.5, color='gray', alpha=0.5)
    plt.scatter(df_ctd_1.salt, df_ctd_1.temp, c=df_ctd_1.Nitrate, s=10, cmap=cmocean.cm.dense, alpha=0.6, vmin=0)
    cbar_1 = plt.colorbar(label=f'Nitrate ($\\mu$M)')
    _CS = plt.contour(sa_grid, ct_grid, sigma_grid, colors='black', zorder=0, linewidths=1, linestyles='dashed')
    _label_levels = np.array([_CS.levels[2], _CS.levels[3], _CS.levels[6]])
    plt.clabel(_CS, _label_levels, fontsize=15, inline_spacing=10, fmt='%2.1f', zorder=-1)
    plt.ylim(ct_array[0] + 0.05, ct_array[-1] - 0.01)
    plt.xlim(sa_array[0] + 0.23, sa_array[-1] - 0.12)
    plt.gca().tick_params(bottom=True, left=True)
    plt.xlabel('Absolute Salinity')
    plt.ylabel('Conservative temperature ($\\degree$C)')
    cbar_1.solids.set(alpha=1)
    return (cbar_1,)


@app.cell
def _(cbar_1, ct_grid, df_ctd_1, np, plt, sa_grid, sigma_grid):
    df_ctd_1['Phase'] = ' '
    df_ctd_1.loc[df_ctd_1['cast'] < 10, 'Phase'] = 'Phase 1'
    df_ctd_1.loc[(df_ctd_1['cast'] > 9) & (df_ctd_1['cast'] < 36), 'Phase'] = 'Phase 2'
    df_ctd_1.loc[df_ctd_1['cast'] > 35, 'Phase'] = 'Phase 3'
    color_dict = {'Phase 1': '#5E79FD', 'Phase 2': '#FFA400', 'Phase 3': '#FF3399'}
    _fig, ax = plt.subplots(figsize=(6, 5), dpi=150)
    for p in ['Phase 1', 'Phase 2', 'Phase 3']:
        _df_subset = df_ctd_1[df_ctd_1['Phase'] == p]
        if p == 'Phase 1':
            ax.scatter(_df_subset.salt, _df_subset.temp, c=color_dict[p], s=10, alpha=0.4, zorder=10)
        else:
            ax.scatter(_df_subset.salt, _df_subset.temp, c=color_dict[p], s=10, alpha=0.4)
    for p in ['Phase 1', 'Phase 2', 'Phase 3']:
        _df_subset = df_ctd_1[df_ctd_1['Phase'] == p]
        ax.scatter(np.nan, np.nan, c=color_dict[p], label=p, s=100, alpha=1)
    _CS = plt.contour(sa_grid, ct_grid, sigma_grid, colors='black', zorder=0, linewidths=1, linestyles='dashed')
    _label_levels = np.array([_CS.levels[2], _CS.levels[3], _CS.levels[6]])
    plt.clabel(_CS, _label_levels, fontsize=15, inline_spacing=10, fmt='%2.1f', zorder=-1)
    plt.xlim(38.2, 38.87)
    plt.ylim(13.1, 14.55)
    plt.gca().tick_params(bottom=True, left=True)
    plt.xlabel('Absolute Salinity')
    plt.ylabel('Conservative temperature ($\\degree$C)')
    cbar_1.solids.set(alpha=1)
    return (ax,)


@app.cell
def _(ax, ct_array, ct_grid, df_ctd_1, np, plt, sa_array, sa_grid, sigma_grid):
    df_ctd_1['Phase'] = ' '
    df_ctd_1.loc[df_ctd_1['cast'] < 10, 'Phase'] = 'Phase 1'
    df_ctd_1.loc[(df_ctd_1['cast'] > 5) & (df_ctd_1['cast'] < 8), 'Phase'] = 'Phase 1'
    df_ctd_1.loc[(df_ctd_1['cast'] > 9) & (df_ctd_1['cast'] < 36), 'Phase'] = 'Phase 2'
    df_ctd_1.loc[df_ctd_1['cast'] > 35, 'Phase'] = 'Phase 3'
    color_dict_1 = {'Phase 1': '#5E79FD', 'Phase 2': '#FFA400', 'Phase 3': '#FF3399'}
    _fig, _axes = plt.subplots(1, 3, figsize=(20, 6))
    for i, p_1 in enumerate(['Phase 1', 'Phase 2', 'Phase 3']):
        _df_subset = df_ctd_1[df_ctd_1['Phase'] == p_1]
        _axes[i].scatter(_df_subset.salt, _df_subset.temp, c=color_dict_1[p_1], s=10, alpha=0.4)
    for i, p_1 in enumerate(['Phase 1', 'Phase 2', 'Phase 3']):
        _df_subset = df_ctd_1[df_ctd_1['Phase'] == p_1]
        _axes[i].scatter(np.nan, np.nan, c=color_dict_1[p_1], label=p_1, s=100, alpha=1)
    ax.legend()
    for ax_1 in _axes:
        _CS = ax_1.contour(sa_grid, ct_grid, sigma_grid, colors='black', zorder=0, linewidths=1, linestyles='dashed')
        _label_levels = np.array([_CS.levels[2], _CS.levels[3], _CS.levels[6]])
        plt.clabel(_CS, _label_levels, fontsize=15, inline_spacing=10, fmt='%2.1f', zorder=-1)
        ax_1.set_ylim(ct_array[0] + 0.5, ct_array[-1] - 0.12)
        ax_1.set_xlim(sa_array[0] + 0.3, sa_array[-1] - 0.18)
        ax_1.tick_params(bottom=True, left=True)
        ax_1.set_xlabel('Absolute Salinity')
        if ax_1 != _axes[0]:
            ax_1.set_yticks([])
    _axes[0].set_ylabel('Conservative temperature ($\\degree$C)')
    return (i,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ### Calculate spice anomaly:
    - First, we want to construct a reference T and S profile at interpolated density levels (say 0.1 kg/m3), by taking the median T and S at a given density level. Some smoothing can be applied if jagged
    - Then, we want to calculate the spice anomaly for a value by taking $\alpha \Delta T + \beta\Delta S$,where $\Delta T = T - T_{ref}$ and $\Delta S = S - S_{ref}$, with $T_{ref}$ and $S_{ref}$ defined as a function of $\sigma$
    """)
    return


@app.cell
def _(ecoctd, np):
    _spacing = 0.01
    density_levels = np.arange(np.round(ecoctd.CTD_Sigma0.min(), 2), np.round(ecoctd.CTD_Sigma0.max(), 2), _spacing)
    return (density_levels,)


@app.cell
def _(density_levels, ecoctd, np, scipy):
    for i_1 in range(ecoctd.dims['n_casts']):
        _cast = ecoctd.isel(n_casts=i_1)
        _sigma = _cast.CTD_Sigma0.values
        _ct = _cast.CTD_CT.values
        _sa = _cast.CTD_SA.values
        _sa_nan_ind = ~np.isnan(_sigma) & ~np.isnan(_sa)
        _ct_nan_ind = ~np.isnan(_sigma) & ~np.isnan(_sa)
        if np.sum(_ct_nan_ind) == 0:
            _interp_vals = np.zeros(len(density_levels))
            _interp_vals[:] = np.nan
        else:
            _f_temp = scipy.interpolate.interp1d(_sigma[_ct_nan_ind], _ct[_ct_nan_ind], bounds_error=False, fill_value=np.nan)
            _interp_vals = _f_temp(density_levels)
        if i_1 == 0:
            ct_interp = _interp_vals
        else:
            ct_interp = np.vstack([ct_interp, _interp_vals])
        if np.sum(_ct_nan_ind) == 0:
            _interp_vals = np.zeros(len(density_levels))
            _interp_vals[:] = np.nan
        else:
            _f_sa = scipy.interpolate.interp1d(_sigma[_sa_nan_ind], _sa[_sa_nan_ind], bounds_error=False, fill_value=np.nan)
            _interp_vals = _f_sa(density_levels)
        if i_1 == 0:
            sa_interp = _interp_vals
        else:
            sa_interp = np.vstack([sa_interp, _interp_vals])
    return ct_interp, sa_interp


@app.cell
def _(ct_interp, ecoctd, np, plt, sa_interp):
    plt.figure(figsize=(8,8))
    plt.plot(np.nanmedian(sa_interp, axis=0), np.nanmedian(ct_interp, axis=0), linewidth=3,
            linestyle='dashed', color='black')
    plt.scatter(ecoctd.CTD_SA, ecoctd.CTD_CT, s=1)
    return


@app.cell
def _(ct_interp, np, sa_interp):
    median_S = np.nanmedian(sa_interp, axis=0)
    median_T = np.nanmedian(ct_interp, axis=0)
    return median_S, median_T


@app.cell
def _(density_levels, median_S, median_T, np):
    ### Remove NaN for where we don't have enough data to calculate
    density_levels_1 = density_levels[~np.isnan(median_S)]
    median_T_1 = median_T[~np.isnan(median_S)]
    median_S_1 = median_S[~np.isnan(median_S)]
    return density_levels_1, median_S_1, median_T_1


@app.cell
def _(density_levels_1, ecoctd, gsw, median_S_1, median_T_1, np, scipy):
    _f_sa = scipy.interpolate.interp1d(density_levels_1, median_S_1, bounds_error=False, fill_value=np.nan)
    _f_ct = scipy.interpolate.interp1d(density_levels_1, median_T_1, bounds_error=False, fill_value=np.nan)
    spice = ecoctd.CTD_SA.values.copy()
    spice[:] = np.nan
    for i_2 in range(ecoctd.dims['n_casts']):
        _cast = ecoctd.isel(n_casts=i_2)
        _sigma = _cast.CTD_Sigma0.values
        _ct = _cast.CTD_CT.values
        _sa = _cast.CTD_SA.values
        _pressure = _cast.pressure.values
        _sa_nan_ind = ~np.isnan(_sigma) & ~np.isnan(_sa)
        _ct_nan_ind = ~np.isnan(_sigma) & ~np.isnan(_sa)
        _alpha = gsw.alpha(_f_sa(_sigma), _f_ct(_sigma), _pressure)
        _beta = gsw.beta(_f_sa(_sigma), _f_ct(_sigma), _pressure)
        _spice_i = _alpha * (_ct - _f_ct(_sigma)) + _beta * (_sa - _f_sa(_sigma))
        spice[i_2] = _spice_i * (_sigma + 1000)
    return (spice,)


@app.cell
def _(ecoctd, spice):
    ecoctd['Spice_anomaly'] = (('n_casts', 'n_levels'), spice)
    ecoctd['Spice_anomaly'].attrs = {'Full_name': 'Spice anomaly on an isopycnal',
                'method': r'\rho_0 $\alpha\Delta T + \beta \Delta S$ calculated from a reference T-S profile'}
    return


@app.cell
def _(ctd, density_levels_1, gsw, median_S_1, median_T_1, np, scipy):
    _f_sa = scipy.interpolate.interp1d(density_levels_1, median_S_1, bounds_error=False, fill_value=np.nan)
    _f_ct = scipy.interpolate.interp1d(density_levels_1, median_T_1, bounds_error=False, fill_value=np.nan)
    spice_1 = ctd.SA.values.copy()
    spice_1[:] = np.nan
    for i_3 in range(ctd.dims['n_casts']):
        _cast = ctd.isel(n_casts=i_3)
        _sigma = _cast.SIGMA0.values
        _ct = _cast.CT.values
        _sa = _cast.SA.values
        _pressure = _cast.PRES.values
        _sa_nan_ind = ~np.isnan(_sigma) & ~np.isnan(_sa)
        _ct_nan_ind = ~np.isnan(_sigma) & ~np.isnan(_sa)
        _alpha = gsw.alpha(_sa, _ct, _pressure)
        _beta = gsw.beta(_sa, _ct, _pressure)
        _spice_i = _alpha * (_ct - _f_ct(_sigma)) + _beta * (_sa - _f_sa(_sigma))
        spice_1[i_3] = _spice_i * (_sigma + 1000)
    ctd['Spice_anomaly'] = (('n_casts', 'n_levels'), spice_1)
    ctd['Spice_anomaly'].attrs = {'Full_name': 'Spice anomaly on an isopycnal', 'method': '\\rho_0 $\\alpha\\Delta T + \\beta \\Delta S$ calculated from a reference T-S profile'}
    return


@app.cell
def _(ctd):
    ### Plotting individual profiles

    cast_ds = ctd.isel(n_casts = ctd.CAST == 37).copy()

    #cast_ds = ctd.isel(n_casts = ctd.cast == 3).copy()
    return (cast_ds,)


@app.cell
def _(pd, resp_dir, wkdir):
    ### Getting respiration data
    log_sheet = pd.read_csv(wkdir + resp_dir + 'logs/intrusion_respiration_samples_digital_log_sheet.csv')
    # Location of metadata CSV
    log_sheet = log_sheet.rename({'Intrusion': 'Old_intrusion_assignment', 'Checked_intrusion_102524': 'Intrusion'}, axis=1)
    df_1 = log_sheet[['Cast_Niskin', 'Depth', 'Intrusion']]
    df_1 = df_1[df_1['Cast_Niskin'].str.startswith('C')]
    # 042224 -- went through and double checked all intrusions, relabeling them in the Checked_Intrusions column
    df_1 = df_1.drop_duplicates()
    # Lots of duplicates bc we have a new 
    df_1[['Cast', 'Niskin']] = df_1['Cast_Niskin'].str.split('N', expand=True)
    return (df_1,)


@app.cell
def _(CB_color_cycle, cast_ds, df_1, np, plt):
    _fig, ax_2 = plt.subplots(figsize=(5, 6), dpi=300)
    _twin1 = ax_2.twiny()
    chl_color = 'olivedrab'
    aou_color = 'orchid'
    spice_color = CB_color_cycle[5]
    _p0, = ax_2.plot(cast_ds.CHLA.values.flatten(), cast_ds.PRES.values, color=chl_color, linewidth=5, zorder=2)
    ax_2.semilogx()
    ax_2.invert_yaxis()
    _p1, = _twin1.plot(cast_ds.AOU.values.flatten(), cast_ds.PRES.values, color=aou_color, lw=5, zorder=4, linestyle='solid')
    ax_2.xaxis.label.set_color(chl_color)
    ax_2.set_xlabel('Chl ($\\mu$g L$^{-1}$)')
    ax_2.yaxis.get_ticklocs(minor=True)
    ax_2.minorticks_on()
    _twin1.xaxis.label.set_color(aou_color)
    _twin1.set_xlabel('AOU ($\\mu$mol kg$^{-1}$)')
    _twin1.yaxis.get_ticklocs(minor=True)
    _twin1.minorticks_on()
    _twin1.xaxis.set_label_coords(0.5, 1.1)
    _top_sigma = np.interp(28.91, cast_ds.SIGMA0.values[0], cast_ds.PRES)
    _bottom_sigma = np.interp(28.96, cast_ds.SIGMA0.values[0], cast_ds.PRES)
    plt.axhline(_top_sigma, color='red', zorder=0, lw=3)
    plt.axhline(_bottom_sigma, color='red', zorder=0, lw=3)
    _tkw = dict(size=4, width=2)
    ax_2.tick_params(axis='x', colors=chl_color, **_tkw)
    _twin1.tick_params(axis='x', colors=aou_color, **_tkw)
    ax_2.tick_params(axis='y', **_tkw)
    ax_2.set_zorder(ax_2.get_zorder() + 1)
    ax_2.set_frame_on(False)
    ax_2.set_ylabel('Depth (m)')
    ax_2.set_ylim(250, 5)
    ax_2.grid(lw=0.75, c='gray', alpha=0.75)
    ax_2.patch.set_edgecolor('black')
    ax_2.patch.set_linewidth(1)
    ax_2.plot([], [], lw=4, color=chl_color, label='Chl')
    ax_2.plot([], [], lw=4, color=aou_color, label='AOU', ls='solid')
    for i_4, _row in df_1[df_1['Cast'] == 'C37'].iterrows():
        _twin1.scatter(0, _row['Depth'], c='k', zorder=20, clip_on=False, marker='>', s=175)
    _twin1.set_xlim(0, 85)
    ax_2.legend(bbox_to_anchor=(0.47, 0.875), loc='center', fontsize=16, framealpha=1, facecolor='gainsboro')

    plt.savefig('/Users/katyabbott/Documents/MIT_WHOI_Joint_Program/Research_Projects/Microbial_respiration_CALYPSO/Manuscript/Figures/'\
                'PDF_vector_figures/Cast37_Chl_AOU.pdf', dpi=300, bbox_inches='tight', format='pdf')

    plt.show()
    return


@app.cell
def _(ctd):
    transect = ctd.isel(n_casts = slice(11, 17))
    return


@app.cell
def _(mpl):
    mpl.rcParams['xtick.labelsize'] = 'medium'
    return


@app.cell
def _():
    ### Just nav-ing thru a lot of satellite data to see if we can get one good image that lines up with Cast 49
    return


@app.cell
def _(glob):
    gdrive_sat = '/Users/katyabbott/Google Drive/Shared drives/CalypsoShare/2022_Experiment/2022_Data_and_Products/Satellite_Data/raw_data/'
    glob.glob(gdrive_sat+'*')
    return (gdrive_sat,)


@app.cell
def _(gdrive_sat, glob):
    chl_files = glob.glob(gdrive_sat + 'CHL-S3/02/20220217*')

    print(chl_files)
    return


@app.cell
def _():
    # _chl_ds = xr.open_dataset(chl_files[0])
    # # here's the metadata for this: https://data.marine.copernicus.eu/product/OCEANCOLOUR_MED_BGC_L3_MY_009_143/description
    # chl = _chl_ds.isel(time=0).CHL
    # # log_chl = np.log10(chl_ds.isel(time=0).CHL)
    # chl = chl.sel(lon=slice(-4, 10), lat=slice(34, 44))
    # # log_chl = log_chl.sel(lon = slice(-4, 10), lat=slice(34, 44))
    # # log_chl_data = log_chl.values
    # lon_grid, lat_grid = np.meshgrid(chl.lon.values, chl.lat.values)
    # chl = chl.values
    return


@app.cell
def _():
    # socib_ds = xr.open_dataset('/Users/katyabbott/Downloads/dep0022_socib-rv_scb-sbe9001_L1_corr_2022-02-16_data_dm.nc')
    return


@app.cell
def _(cartopy, ccrs, chl, lat_grid, lon_grid, mticker, plt, socib_ds):
    plt.figure(figsize=(10, 6))
    ax_5 = plt.axes(projection=ccrs.PlateCarree())
    ax_5.coastlines()
    ax_5.add_feature(cartopy.feature.LAND, edgecolor='black', color='lightgray')
    ax_5.add_feature(cartopy.feature.OCEAN, color='white')
    _gl = ax_5.gridlines(crs=ccrs.PlateCarree(), draw_labels=True, linewidth=2, color='gray', alpha=0.5, linestyle='--')
    _gl.xlocator = mticker.FixedLocator([2, 3, 4, 5])
    _gl.ylocator = mticker.FixedLocator([39, 40, 41, 42, 43])
    _gl.top_labels = False
    _gl.right_labels = False
    ax_5.set_extent([0, 3, 38, 41])
    plt.pcolormesh(lon_grid, lat_grid, chl, cmap='viridis', zorder=6, vmin=0, vmax=0.3)
    plt.colorbar(label='Chlorophyll', extend='both')
    plt.scatter(socib_ds.LON, socib_ds.LAT, s=20, color='red', zorder=10)
    return


@app.cell
def _(glob, wkdir):
    glob.glob(wkdir + 'Data/Satellite/*')
    return


@app.cell
def _(glob, np, wkdir, xr):
    i_6 = 2
    chl_files_1 = sorted(glob.glob(wkdir + 'Data/Satellite/Chl/For_calibration/Multi/*'))
    _chl_ds = xr.open_dataset(chl_files_1[i_6])
    _log_chl = np.log10(_chl_ds.isel(time=0).CHL)
    _log_chl = _log_chl.sel(lon=slice(-4, 10), lat=slice(34, 44))
    log_chl_data = _log_chl.values
    chl_1 = _chl_ds.isel(time=0).CHL
    chl_1 = chl_1.sel(lon=slice(-4, 10), lat=slice(34, 44))
    chl_1 = chl_1.values
    lon_grid_1, lat_grid_1 = np.meshgrid(_log_chl.lon.values, _log_chl.lat.values)
    print(chl_files_1[i_6])
    return chl_files_1, lat_grid_1, log_chl_data, lon_grid_1


@app.cell
def _(cartopy, ccrs, lat_grid_1, log_chl_data, lon_grid_1, mticker, pe, plt):
    _fig = plt.figure(figsize=(8, 12))
    ax_6 = plt.axes(projection=ccrs.PlateCarree())
    ax_6.coastlines()
    ax_6.add_feature(cartopy.feature.LAND, edgecolor='black', color='tan')
    ax_6.add_feature(cartopy.feature.OCEAN, color='white')
    _gl = ax_6.gridlines(crs=ccrs.PlateCarree(), draw_labels=True, linewidth=2, color='gray', alpha=0.75, linestyle='--')
    _gl.xlocator = mticker.FixedLocator([2, 3, 4, 5])
    _gl.ylocator = mticker.FixedLocator([40.5, 41, 41.5, 42])
    _gl.top_labels = False
    _gl.right_labels = False
    _gl.xlabel_style = {'color': 'black'}
    _gl.xlabel_style = {'color': 'black'}
    ax_6.set_extent([2.25, 4.5, 40.25, 41.85])
    ax_6.pcolormesh(lon_grid_1, lat_grid_1, log_chl_data, cmap='viridis', zorder=3, vmin=-0.95, vmax=-0.15, alpha=0.9)
    plt.scatter(5.3698, 43.2965, zorder=5, color='red', s=50)
    plt.scatter(2.1686, 41.3874, zorder=5, color='red', s=50)
    ax_6.text(2.302186, 41.7374, 'Barcelona', color='black', path_effects=[pe.withStroke(linewidth=4, foreground='white')], zorder=6, fontsize=18)
    for spine in ax_6.spines.values():
        spine.set_edgecolor('red')
    _left, _bottom, _width, _height = [0.27, 0.68, 0.5, 0.25]
    ax2_3 = _fig.add_axes([_left, _bottom, _width, _height], projection=ccrs.PlateCarree())
    ax2_3.coastlines()
    _resol = '50m'
    _bodr = cartopy.feature.NaturalEarthFeature(category='cultural', name='admin_0_boundary_lines_land', scale=_resol, facecolor='none', alpha=0.7)
    _rivers = cartopy.feature.NaturalEarthFeature('physical', 'rivers_lake_centerlines', scale=_resol, edgecolor='b', facecolor='none')
    ax2_3.add_feature(_bodr, linestyle='-', edgecolor='k', alpha=1)
    ax2_3.add_feature(_rivers, linewidth=1)
    ax2_3.add_feature(cartopy.feature.LAND, edgecolor='black', color='tan')
    ax2_3.add_feature(cartopy.feature.OCEAN, color='lightblue')
    ax2_3.set_extent([-7, 16, 34, 44.5])
    _gl = ax2_3.gridlines(crs=ccrs.PlateCarree(), draw_labels=True, linewidth=1, color='gray', alpha=0.75, linestyle='--')
    _gl.xlocator = mticker.FixedLocator([-5, 0, 5, 10, 15])
    _gl.ylocator = mticker.FixedLocator([35, 40])
    _gl.top_labels = False
    _gl.right_labels = False
    ax2_3.plot([2.25, 4.5, 4.5, 2.25, 2.25], [40.25, 40.25, 41.75, 41.75, 40.25], color='red', linewidth=2, transform=ccrs.PlateCarree(), zorder=5)


    plt.show()
    return


@app.cell
def _(chl_files_1, np, xr):
    _chl_ds = xr.open_dataset(chl_files_1[13])
    print(chl_files_1[13])
    _log_chl = np.log10(_chl_ds.isel(time=0).CHL)
    #_log_chl = _log_chl.sel(lon=slice(-4, 10), lat=slice(34, 44))
    log_chl_data_1 = _log_chl.values
    chl_2 = _chl_ds.isel(time=0).CHL
    #chl_2 = chl_2.sel(lon=slice(-4, 10), lat=slice(34, 44))
    chl_2 = chl_2.values
    lon_grid_2, lat_grid_2 = np.meshgrid(_log_chl.lon.values, _log_chl.lat.values)
    return chl_2, lat_grid_2, log_chl_data_1, lon_grid_2


@app.cell
def _(
    cartopy,
    ccrs,
    ctd,
    ecoctd,
    lat_grid_2,
    log_chl_data_1,
    lon_grid_2,
    mticker,
    pe,
    plt,
):
    plt.figure(figsize=(8, 12))
    ax_7 = plt.axes(projection=ccrs.PlateCarree())
    ax_7.coastlines()
    ax_7.add_feature(cartopy.feature.LAND, edgecolor='black', color='lightgray')
    ax_7.add_feature(cartopy.feature.OCEAN, color='white')
    _gl = ax_7.gridlines(crs=ccrs.PlateCarree(), draw_labels=True, linewidth=2, color='gray', alpha=0.5, linestyle='--')
    _gl.xlocator = mticker.FixedLocator([-6, -4, -2, 0, 2, 4, 6, 8, 10])
    _gl.ylocator = mticker.FixedLocator([34, 36, 38, 40, 42, 44])
    _gl.top_labels = False
    _gl.right_labels = False
    _gl.xlabel_style = {'color': 'black'}
    _gl.xlabel_style = {'color': 'black'}
    ax_7.set_extent([0, 8, 36, 44])
    ax_7.pcolormesh(lon_grid_2, lat_grid_2, log_chl_data_1, cmap='viridis', zorder=3, vmin=-1.25, vmax=0.1)
    ax_7.scatter(ecoctd.CTD_lon, ecoctd.CTD_lat, s=2, color='#FAAF07', zorder=5)
    ax_7.scatter(ctd.LON, ctd.LAT, color='black', s=50, marker='*', zorder=5)
    ax_7.plot([2, 4.5, 4.5, 2, 2], [40, 40, 42, 42, 40], color='red', linewidth=2, transform=ccrs.PlateCarree(), zorder=5)
    plt.scatter(5.3698, 43.2965, zorder=5, color='red', s=50)
    plt.scatter(2.1686, 41.3874, zorder=5, color='red', s=50)
    ax_7.text(4.4698, 43.4465, 'Marseilles', color='black', path_effects=[pe.withStroke(linewidth=4, foreground='white')], fontsize=18)
    ax_7.text(1.0186, 41.5874, 'Barcelona', color='black', path_effects=[pe.withStroke(linewidth=4, foreground='white')], zorder=6, fontsize=18)
    plt.tight_layout()
    return


@app.cell
def _(ctd, pd, wkdir):
    output_dir = wkdir + 'Analyses/Respiration/Output/'
    resp_df_pooled = pd.read_csv(output_dir + 'CALYPSO_all_respiration_rates_QC_with_environmental_data_and_calibrated_Chl_pooled_093025.csv')
    resp_lons = {'Cast1': [], 'ACM': [], 'Background': [], 'Cast37': []}
    resp_lats = {'Cast1': [], 'ACM': [], 'Background': [], 'Cast37': []}
    for _row in resp_df_pooled.iterrows():
        _cast = _row[1]['Cast_number']
        cast_ds_2 = ctd.isel(n_casts=int(_cast) - 1)
        if _cast == 1:
            resp_lons['Cast1'].append(cast_ds_2['LON'].values)
            resp_lats['Cast1'].append(cast_ds_2['LAT'].values)
        elif _row[1]['Intrusion_from_anomaly'] == 1:
            resp_lons['ACM'].append(cast_ds_2['LON'].values)
            resp_lats['ACM'].append(cast_ds_2['LAT'].values)
        elif _row[1]['Intrusion_from_anomaly'] == 0:
            resp_lons['Background'].append(cast_ds_2['LON'].values)
            resp_lats['Background'].append(cast_ds_2['LAT'].values)
    return resp_lats, resp_lons


@app.cell
def _(ecoctd, plt, resp_lats, resp_lons):
    plt.figure(dpi=200)
    plt.plot(ecoctd.CTD_lon,ecoctd.CTD_lat, c='white', lw=2)
    plt.scatter(resp_lons['Background'], 
                resp_lats['Background'], zorder=10, marker='o', c='orange',
                s=200)

    plt.scatter(resp_lons['ACM'], 
                resp_lats['ACM'], zorder=10, marker='d', c='deeppink', edgecolor='k',
                s=250)


    plt.xticks([])
    plt.yticks([])

    #plt.savefig('shiptrack_with_resp.eps', format='eps',transparent=True)
    return


@app.cell
def _():
    # ### Getting respiration data

    # # Location of metadata CSV
    # log_sheet = pd.read_csv(wkdir + resp_dir + 'logs/intrusion_respiration_samples_digital_log_sheet.csv')



    # log_sheet = log_sheet.rename({"Intrusion": "Old_intrusion_assignment", "Checked_intrusion_102524": "Intrusion"}, axis=1)
    # # 042224 -- went through and double checked all intrusions, relabeling them in the Checked_Intrusions column

    # df = log_sheet[['Cast_Niskin', 'Depth', 'Intrusion']]
    # df = df[df['Cast_Niskin'].str.startswith('C')]

    # # Lots of duplicates bc we have a new 
    # df = df.drop_duplicates()

    # df[['Cast', 'Niskin']] = df['Cast_Niskin'].str.split('N', expand=True)

    # ### Linking CTD data

    # #### Keep just the cast + bottle information, the depth (so we can extract it from the CTD data), and whether it came from an intrusion (based on anomaly in Chl only -- not looking at high oxygen low chl anomalies just yet)

    # resp_lons = {'Cast1': [], 'ACM': [], 'Background': [], 'Cast37' : []}
    # resp_lats = {'Cast1': [], 'ACM': [], 'Background': [], 'Cast37': []}


    # for row in df.iterrows():
    #     cast = row[1]['Cast'][1:]
    #     cast_ds = ctd.isel(n_casts = int(cast) - 1)

    #     if cast ==  1:
    #         resp_lons['Cast1'].append(cast_ds['LON'].values)
    #         resp_lats['Cast1'].append(cast_ds['LAT'].values) 
    #     # elif cast ==  '37':
    #     #     resp_lons['Cast37'].append(cast_ds['CTD_lon'].values)
    #     #     resp_lats['Cast37'].append(cast_ds['CTD_lat'].values)   

    #     elif row[1]['Intrusion'] == 'Y':
    #         resp_lons['ACM'].append(cast_ds['LON'].values)
    #         resp_lats['ACM'].append(cast_ds['LAT'].values)  
    #     elif row[1]['Intrusion'] == 'N':
    #         resp_lons['Background'].append(cast_ds['LON'].values)
    #         resp_lats['Background'].append(cast_ds['LAT'].values)
    return


@app.cell
def _(np, resp_lats, resp_lons):
    resp_lons_all = np.concatenate([resp_lons['Cast1'], resp_lons['ACM'], resp_lons['Background']])
    resp_lats_all = np.concatenate([resp_lats['Cast1'], resp_lats['ACM'], resp_lats['Background']])
    return


@app.cell
def _(df_ctd_1):
    df_ctd_1.loc[df_ctd_1['cast'] < 10, 'Phase'] = 'Phase 1'
    df_ctd_1.loc[(df_ctd_1['cast'] > 5) & (df_ctd_1['cast'] < 8), 'Phase'] = 'Phase 1'
    df_ctd_1.loc[(df_ctd_1['cast'] > 9) & (df_ctd_1['cast'] < 36), 'Phase'] = 'Phase 2'
    df_ctd_1.loc[df_ctd_1['cast'] > 35, 'Phase'] = 'Phase 3'
    return


@app.cell
def _(ctd):
    ctd_p1 = ctd.isel(n_casts = ctd.CAST < 10)

    ctd_p2 = ctd.isel(n_casts = (ctd.CAST > 9) & (ctd.CAST < 36))

    ctd_p3 = ctd.isel(n_casts = ctd.CAST > 35)
    return ctd_p1, ctd_p2, ctd_p3


@app.cell
def _(ctd_p1, ctd_p2, ctd_p3):
    epsilon = 0.05 # adjusting bounds of region 1 bc it's less well defined to begin with

    p1_lons = (ctd_p1.LON.min() - epsilon, ctd_p1.LON.max() + epsilon)
    p1_lats = (ctd_p1.LAT.min() - epsilon, ctd_p1.LAT.max() + epsilon)

    p2_lons = (ctd_p2.LON.min()- epsilon, ctd_p2.LON.max()+ epsilon)
    p2_lats = (ctd_p2.LAT.min()- epsilon, ctd_p2.LAT.max()+ epsilon)

    p3_lons = (ctd_p3.LON.min()- epsilon, ctd_p3.LON.max()+ epsilon)
    p3_lats = (ctd_p3.LAT.min()- epsilon, ctd_p3.LAT.max()+ epsilon)
    return p1_lats, p1_lons, p2_lats, p2_lons, p3_lats, p3_lons


@app.cell
def _(ecoctd, pd):
    phase1 = ecoctd.UTC_time < pd.to_datetime('2022-02-21T08:30:00')
    phase2 = ((ecoctd.UTC_time > pd.to_datetime('2022-02-22T07:25:00')) & 
                (ecoctd.UTC_time < pd.to_datetime('2022-03-01T08:30:00')))
    phase3 = ((ecoctd.UTC_time > pd.to_datetime('2022-03-01T08:30:00')) & 
                (ecoctd.UTC_time < pd.to_datetime('2022-03-10T10:40:00')))

    ecoctd_p1 = ecoctd.isel(n_casts = phase1)
    ecoctd_p2 = ecoctd.isel(n_casts = phase2)
    ecoctd_p3 = ecoctd.isel(n_casts = phase3)
    return


@app.cell
def _():
    # # this is from EcoCTD
    # # p1_lons = (ecoctd_p1.CTD_lon.min(), ecoctd_p1.CTD_lon.max())
    # # p1_lats = (ecoctd_p1.CTD_lat.min(), ecoctd_p1.CTD_lat.max())

    # p2_lons = (ecoctd_p2.CTD_lon.min(), ecoctd_p2.CTD_lon.max())
    # p2_lats = (ecoctd_p2.CTD_lat.min(), ecoctd_p2.CTD_lat.max())

    # p3_lons = (ecoctd_p3.CTD_lon.min(), ecoctd_p3.CTD_lon.max())
    # p3_lats = (ecoctd_p3.CTD_lat.min(), ecoctd_p3.CTD_lat.max())
    return


@app.cell
def _(
    cartopy,
    ccrs,
    p1_lats,
    p1_lons,
    p2_lats,
    p2_lons,
    p3_lats,
    p3_lons,
    plt,
):
    _fig = plt.figure(figsize=(8, 12))
    ax_8 = plt.axes(projection=ccrs.PlateCarree())
    ax_8.coastlines()
    ax_8.add_feature(cartopy.feature.LAND, edgecolor='black', color='tan')
    ax_8.add_feature(cartopy.feature.OCEAN, color='white')
    ax_8.set_extent([2.25, 4.5, 40.25, 41.85])
    ax_8.plot([p3_lons[0], p3_lons[1], p3_lons[1], p3_lons[0], p3_lons[0]], [p3_lats[0], p3_lats[0], p3_lats[1], p3_lats[1], p3_lats[0]], color='red', linewidth=2, transform=ccrs.PlateCarree(), zorder=5)
    ax_8.plot([p1_lons[0], p1_lons[1], p1_lons[1], p1_lons[0], p1_lons[0]], [p1_lats[0], p1_lats[0], p1_lats[1], p1_lats[1], p1_lats[0]], color='red', linewidth=2, transform=ccrs.PlateCarree(), zorder=5)
    ax_8.plot([p2_lons[0], p2_lons[1], p2_lons[1], p2_lons[0], p2_lons[0]], [p2_lats[0], p2_lats[0], p2_lats[1], p2_lats[1], p2_lats[0]], color='red', linewidth=2, transform=ccrs.PlateCarree(), zorder=5)
    return


@app.cell
def _():
    from matplotlib import ticker

    return (ticker,)


@app.cell
def _(
    LogNorm,
    cartopy,
    ccrs,
    chl_2,
    lat_grid_2,
    lon_grid_2,
    mticker,
    p1_lats,
    p1_lons,
    p2_lats,
    p2_lons,
    p3_lats,
    p3_lons,
    pe,
    plt,
    resp_lats,
    resp_lons,
    ticker,
):
    _fig = plt.figure(figsize=(8, 12))
    ax_9 = plt.axes(projection=ccrs.PlateCarree())
    ax_9.coastlines()
    ax_9.add_feature(cartopy.feature.LAND, edgecolor='black', color='tan')
    ax_9.add_feature(cartopy.feature.OCEAN, color='white')
    _gl = ax_9.gridlines(crs=ccrs.PlateCarree(), draw_labels=True, linewidth=2, color='gray', alpha=0.75, linestyle='--')
    _gl.xlocator = mticker.FixedLocator([2, 3, 4, 5])
    _gl.ylocator = mticker.FixedLocator([40.5, 41, 41.5, 42])
    _gl.top_labels = False
    _gl.right_labels = False
    _gl.xlabel_style = {'color': 'black'}
    _gl.xlabel_style = {'color': 'black'}
    ax_9.set_extent([2.1, 4.5, 40.25, 41.85])
    cp_1 = ax_9.pcolormesh(lon_grid_2, lat_grid_2, chl_2, cmap='viridis', norm=LogNorm(vmin=0.1, vmax=0.7), zorder=3, alpha=0.9)
    ax_9.scatter(resp_lons['Cast1'], resp_lats['Cast1'], zorder=12, s=280, marker='*', color='orchid', label='Cast 1', edgecolor='black')
    ax_9.scatter(resp_lons['ACM'], resp_lats['ACM'], zorder=11, s=115, marker='d', color='orange', label='Intrusion', edgecolor='black')
    ax_9.scatter(resp_lons['Background'], resp_lats['Background'], zorder=10, s=95, marker='o', color='slateblue', label='Background', edgecolor='white')
    ax_9.legend(bbox_to_anchor=(0.83, 0.16), loc='center', fontsize=14, framealpha=1.0)
    plt.scatter(2.1686, 41.3874, zorder=5, color='white', marker='^', s=200, edgecolor='black')
    ax_9.text(2.12186, 41.475, 'Barcelona', color='black', path_effects=[pe.withStroke(linewidth=4, foreground='white')], zorder=6, fontsize=18)
    _left, _bottom, _width, _height = [0.27, 0.68, 0.5, 0.25]
    ax2_4 = _fig.add_axes([_left, _bottom, _width, _height], projection=ccrs.PlateCarree())
    ax2_4.coastlines()
    _resol = '50m'
    _bodr = cartopy.feature.NaturalEarthFeature(category='cultural', name='admin_0_boundary_lines_land', scale=_resol, facecolor='none', alpha=0.7)
    _rivers = cartopy.feature.NaturalEarthFeature('physical', 'rivers_lake_centerlines', scale=_resol, edgecolor='b', facecolor='none')
    ax2_4.add_feature(_bodr, linestyle='-', edgecolor='k', alpha=1)
    ax2_4.add_feature(_rivers, linewidth=1)
    ax2_4.add_feature(cartopy.feature.LAND, edgecolor='black', color='tan')
    ax2_4.add_feature(cartopy.feature.OCEAN, color='lightblue')
    ax2_4.set_extent([-7, 16, 34, 44.5])
    _gl = ax2_4.gridlines(crs=ccrs.PlateCarree(), draw_labels=True, linewidth=1, color='gray', alpha=0.75, linestyle='--')
    _gl.xlocator = mticker.FixedLocator([-5, 0, 5, 10, 15])
    _gl.ylocator = mticker.FixedLocator([35, 40])
    _gl.top_labels = False
    _gl.right_labels = False
    ax2_4.plot([2.25, 4.5, 4.5, 2.25, 2.25], [40.25, 40.25, 41.75, 41.75, 40.25], color='red', linewidth=2, transform=ccrs.PlateCarree(), zorder=5)
    ax_9.plot([p1_lons[0], p1_lons[1], p1_lons[1], p1_lons[0], p1_lons[0]], [p1_lats[0], p1_lats[0], p1_lats[1], p1_lats[1], p1_lats[0]], color='red', linewidth=1.5, transform=ccrs.PlateCarree(), zorder=5)
    ax_9.plot([p2_lons[0], p2_lons[1], p2_lons[1], p2_lons[0], p2_lons[0]], [p2_lats[0], p2_lats[0], p2_lats[1], p2_lats[1], p2_lats[0]], color='red', linewidth=1.5, transform=ccrs.PlateCarree(), zorder=5)
    ax_9.plot([p3_lons[0], p3_lons[1], p3_lons[1], p3_lons[0], p3_lons[0]], [p3_lats[0], p3_lats[0], p3_lats[1], p3_lats[1], p3_lats[0]], color='red', linewidth=1.5, transform=ccrs.PlateCarree(), zorder=5)
    ax_9.text(2.4, 40.6, 'R2', color='red', fontsize=17, weight='bold')
    ax_9.text(2.44, 40.965, 'R3', color='red', fontsize=17, weight='bold')
    ax_9.text(3.71, 41.59, 'R1', color='red', fontsize=17, weight='bold')
    cax = ax_9.inset_axes([1.02, 0.0, 0.03, 1])
    cb = _fig.colorbar(cp_1, cax=cax, orientation='vertical', extend='both', ticks=[0.1, 0.2, 0.3, 0.4, 0.6], label='Chl ($\\mu$g L$^{-1}$)')
    cb.ax.tick_params(labelsize=10)
    cb.formatter = ticker.StrMethodFormatter('{x:,.1f}')

    plt.savefig('/Users/katyabbott/Documents/MIT_WHOI_Joint_Program/Research_Projects/Microbial_respiration_CALYPSO/Manuscript/Figures/'\
                    'PDF_vector_figures/regional_map_ecoCTD_CTD_with_Chl_respiration_annotations.pdf', dpi=300, bbox_inches='tight', format='pdf')

    plt.show()
    # plt.savefig('../../../Manuscript/Figures/regional_map_ecoCTD_CTD_with_Chl_respiration_annotations.png', bbox_inches='tight', dpi=300)
    return


@app.cell
def _(xr):
    monthly_ocean_wkdir = '/Users/katyabbott/Documents/MIT_WHOI_Joint_Program/Research_Projects/Microbial_respiration_CALYPSO/Data/Satellite/Chl/2022_CMEMS_Med_BGC_Monthly_OceanColor/'

    march_chl_ds = xr.open_dataset(monthly_ocean_wkdir + '20220301-20220331_cmems_obs-oc_med_bgc-plankton_my_l4-multi-1km_P1M.nc')

    feb_chl_ds = xr.open_dataset(monthly_ocean_wkdir + '20220201-20220228_cmems_obs-oc_med_bgc-plankton_my_l4-multi-1km_P1M.nc')

    monthly_chl_ds = march_chl_ds.copy() # choosing this month for plotting
    return


@app.cell
def _(glob, np, wkdir, xr):
    i_7 = 2
    chl_files_2 = sorted(glob.glob(wkdir + 'Data/Satellite/Chl/For_calibration/Multi/*'))
    _chl_ds = xr.open_dataset(chl_files_2[i_7])
    _log_chl = np.log10(_chl_ds.isel(time=0).CHL)
    _log_chl = _log_chl.sel(lon=slice(-4, 10), lat=slice(34, 44))
    log_chl_data_2 = _log_chl.values
    chl_3 = _chl_ds.isel(time=0).CHL
    chl_3 = chl_3.sel(lon=slice(-4, 10), lat=slice(34, 44))
    chl_3 = chl_3.values
    print(chl_files_2[i_7])
    return


@app.cell
def _(glob, wkdir):
    glob.glob(wkdir + 'Data/Satellite/Chl/For_calibration/Multi/*')
    return


@app.cell
def _(glob, i, np, wkdir, xr):
    ### Plotting individual days for supplemental

    _i = 15
    _chl_files = sorted(glob.glob(wkdir + 'Data/Satellite/Chl/For_calibration/Multi/*'))

    chl_ds = xr.open_dataset(_chl_files[_i])
    #chl_ds = xr.open_dataset(wkdir + 'Data/Satellite/20220216_cmems_obs-oc_med_bgc-plankton_my_l3-multi-1km_P1D.nc')
    # here's the metadata for this: https://data.marine.copernicus.eu/product/OCEANCOLOUR_MED_BGC_L3_MY_009_143/description

    log_chl = np.log10(chl_ds.isel(time=0).CHL)

    log_chl = log_chl.sel(lon = slice(-4, 10), lat=slice(34, 44))
    _log_chl_data = log_chl.values

    chl = chl_ds.isel(time=0).CHL
    chl = chl.sel(lon = slice(-4, 10), lat=slice(34, 44))
    chl = chl.values



    print(_chl_files[i])

    lon_grid, lat_grid = np.meshgrid(log_chl.lon.values, log_chl.lat.values)
    return chl, lat_grid, lon_grid


@app.cell
def _(
    cartopy,
    ccrs,
    glob,
    lat_grid,
    lon_grid,
    mticker,
    np,
    pd,
    pe,
    plt,
    wkdir,
    xr,
):
    def _():
        fig, axes = plt.subplots(4, figsize=(20,24), subplot_kw={'projection': ccrs.PlateCarree()})
        for ax in axes:
               ax.coastlines(lw=2)
               ax.add_feature(cartopy.feature.LAND, edgecolor='black', color='tan')
               ax.add_feature(cartopy.feature.OCEAN, color='white')

               gl = ax.gridlines(crs=ccrs.PlateCarree(), draw_labels=True,
                             linewidth=2, color='black', alpha=1, linestyle='--', )
               gl.xlocator = mticker.FixedLocator([2, 3, 4, 5])
               gl.ylocator = mticker.FixedLocator([40.5, 41, 41.5, 42])
               if ax in [axes[0], axes[1], axes[2]]:
                      gl.bottom_labels = False
               gl.top_labels = False
               gl.right_labels = False
               #gl.bottom_labels = False
               #gl.left_labels = False
               gl.xlabel_style = {'color': 'black'}
               gl.xlabel_style = {'color': 'black'}

               ax.set_extent([2.1, 4.5, 40.25, 41.85])


               if ax == axes[0]:
                      ax.scatter(2.1686, 41.3874, zorder=5, color='white',marker='^', s=200, edgecolor='black')
                      # ax.text(4.4698, 43.4465, 'Marseilles', color='black',
                      #               path_effects=[pe.withStroke(linewidth=4, foreground="white")], fontsize=18)
                      ax.text(2.12186, 41.475, 'Barcelona', color='black',
                                    path_effects=[pe.withStroke(linewidth=4, foreground="white")], zorder=6,
                             fontsize=18)


        i = 7
        chl_files = sorted(glob.glob(wkdir + 'Data/Satellite/Chl/For_calibration/Multi/*'))
        chl_ds = xr.open_dataset(chl_files[i])
        log_chl = np.log10(chl_ds.isel(time=0).CHL)
        log_chl = log_chl.sel(lon = slice(-4, 10), lat=slice(34, 44))
        log_chl_data = log_chl.values
        print(chl_files[i])

        axes[0].pcolormesh(lon_grid, lat_grid, log_chl_data, cmap='viridis', 
                             zorder=3,vmin=-0.9, vmax=-0.25, alpha=0.9)
        axes[0].set_title(pd.to_datetime(chl_files[i].split('/')[-1].split('_')[0]).strftime('%b %d, %Y'), fontsize=20)


        i = 10
        chl_ds = xr.open_dataset(chl_files[i])
        log_chl = np.log10(chl_ds.isel(time=0).CHL)
        log_chl = log_chl.sel(lon = slice(-4, 10), lat=slice(34, 44))
        log_chl_data = log_chl.values
        print(chl_files[i])

        axes[1].pcolormesh(lon_grid, lat_grid, log_chl_data, cmap='viridis', 
                             zorder=3,vmin=-0.9, vmax=-0.25, alpha=0.9)
        axes[1].set_title(pd.to_datetime(chl_files[i].split('/')[-1].split('_')[0]).strftime('%b %d, %Y'), fontsize=20)


        i = 15
        chl_ds = xr.open_dataset(chl_files[i])
        log_chl = np.log10(chl_ds.isel(time=0).CHL)
        log_chl = log_chl.sel(lon = slice(-4, 10), lat=slice(34, 44))
        log_chl_data = log_chl.values
        print(chl_files[i])

        axes[2].pcolormesh(lon_grid, lat_grid, log_chl_data, cmap='viridis', 
                             zorder=3,vmin=-0.9, vmax=-0.25, alpha=0.9)
        axes[2].set_title(pd.to_datetime(chl_files[i].split('/')[-1].split('_')[0]).strftime('%b %d, %Y'), fontsize=20)


        i = 21
        chl_ds = xr.open_dataset(chl_files[i])
        log_chl = np.log10(chl_ds.isel(time=0).CHL)
        log_chl = log_chl.sel(lon = slice(-4, 10), lat=slice(34, 44))
        log_chl_data = log_chl.values
        print(chl_files[i])

        axes[3].pcolormesh(lon_grid, lat_grid, log_chl_data, cmap='viridis', 
                             zorder=3,vmin=-0.9, vmax=-0.25, alpha=0.9)
        axes[3].set_title(pd.to_datetime(chl_files[i].split('/')[-1].split('_')[0]).strftime('%b %d, %Y'), fontsize=20)


        plt.subplots_adjust(hspace=.1)
    
        plt.savefig('/Users/katyabbott/Documents/MIT_WHOI_Joint_Program/Research_Projects/Microbial_respiration_CALYPSO/Manuscript/Figures/'\
                    'PDF_vector_figures/hydrographic_context_Feb23_Feb26_March3_March9_2022.pdf', dpi=200, bbox_inches='tight', format='pdf')
        plt.show()
        #ax.legend(loc='upper left', bbox_to_anchor=(1,1))
        #return #plt.savefig('figures/context_figures/hydrographic_context_Feb23_Feb26_March3_March9_2022.png', bbox_inches='tight', dpi=300)


    _()
    return


@app.cell
def _():
    return


if __name__ == "__main__":
    app.run()
