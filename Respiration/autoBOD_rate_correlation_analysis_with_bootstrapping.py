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
    ### Calculating environmental-respiration correlations and measuring robustness with bootstrapping
    Some overall guidelines:
    1. Keep all data except a) positive rates/"significantly nonlinear" rates and b) rates with standard deviation exceeding 0.25 umol/L/day
       * This is based on Monte Carlo testing on synthetic data (see `autoBOD_processing_example_with_T_and_S.ipynb`). We require a std of less than 2 for the 10-point measurements made every 15 minutes, e.g. if we create a synthetic timeseries where the 10 measurements have a spread w/ std of 2 around the mean, we get an std for the rate itself of 0.23 approximately. This is also somewhat in line with what we would expect for a CV (coefficient of variation) for Winkler or for oxygen sensors generally speaking, I think.
       * Calculate a bootstrapped uncertainty interval by using Monte Carlo simulations to subsample the standard deviation for each rate (assuming a normal distribution) and recalculating the correlation coefficient. This way, we have an estimate of what the correlation would have looked like if our measurement uncertainty had led us to conclude that the rate was slightly different.

    Following the Wiki for weighted correlation coefficient, after calculating the rank order stats. For the [Monte Carlo-type simulations](https://www.jonathan-liu.com/post/correlationanalysismontecarlo/), we first do the subsampling of new values and then use those as the inputs, just as we've been using the respiration rates as inputs up to this point.

    * For the partial correlation, we calculate the rank order transformation of our variables of interest - e.g. Chl, depth and respiration. Then, we apply the weighted linear regression on just respiration vs. depth, so that our residuals take that into account. And then, on the residuals, we keep track of what was weighted vs. not and apply the correlation on the residuals.

    https://en.wikipedia.org/wiki/Pearson_correlation_coefficient#Weighted_correlation_coefficient
    """)
    return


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
    from openpyxl import load_workbook
    import glob
    import datetime
    from scipy import stats
    from sklearn.preprocessing import PowerTransformer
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
    from statistics import geometric_mean

    matplotlib.rcParams.update({'font.size': 15})
    return WLS, cm, geometric_mean, np, pd, plt, rd, scipy, sns, spearmanr


@app.cell
def _():
    std_cutoff=0.25 # this is the QC cutoff we use for rates that are too noisy! 
    return (std_cutoff,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ### AutoBOD analysis of data
    """)
    return


@app.cell
def _(pd):
    # Location of log files from AutoBOD

    wkdir = '/Users/katyabbott/Documents/MIT_WHOI_Joint_Program/Research_Projects/Microbial_respiration_CALYPSO/'
    resp_dir = wkdir + 'Data/Respiration/'
    output_dir = wkdir + 'Analyses/Respiration/Output/'
    hydrg_dir = wkdir + 'Data/Hydrographic/'
    fcm_dir = wkdir + 'Data/Flow cytometry/'
    btl_dir = wkdir + 'Data/Bottle_data/'

    log_dir = resp_dir + 'logs/AutoBOD_logs/'
    # Location of saved unpooled rates dataset
    resp_df = pd.read_csv(output_dir + 'CALYPSO_all_respiration_rates_QC_with_environmental_data_unpooled_060326.csv')

    #resp_ds = xr.open_dataset(output_dir + 'autoBOD_processed_oxygen.nc')
    # resp_df = pd.read_csv(output_dir + 'autoBOD_processed_rates_011725.csv')
    resp_df = resp_df.drop('Unnamed: 0', axis=1)

    resp_df_pooled = pd.read_csv(output_dir + 'CALYPSO_all_respiration_rates_QC_with_environmental_data_and_calibrated_Chl_pooled_060326.csv')
    resp_df_pooled = resp_df_pooled.drop('Unnamed: 0', axis=1)
    resp_df_pooled = resp_df_pooled.rename({'Pooled_mean_rate': 'Mean_rate', 'Pooled_sd': 'Std_rate'}, axis=1)
    return resp_df, resp_df_pooled


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ### Because I think a correction to our Chl calibration is needed, I'm going to manually do it right here for now

    9/15/25: No longer necessary, because we are now referenced the calibrated CTD dataset
    """)
    return


@app.cell
def _():
    # slope_factor = 5.9275
    # deep_offset = 0.0603

    # #resp_df_pooled['FLS_chl'] = (resp_df_pooled['FLS_chl'] + 0.16)/2.65 #this gets us back to 'voltage'
    # resp_df['FLS_chl'] = (resp_df['FLS_chl'] + 0.16)/2.65 

    # #resp_df_pooled['FLS_chl'] = (resp_df_pooled['FLS_chl'] - deep_offset)*slope_factor # this gets us from voltage to calibration with satellite chl
    # resp_df['FLS_chl'] = (resp_df['FLS_chl'] - deep_offset)*slope_factor
    return


@app.cell
def _(np, resp_df, std_cutoff):
    # testing this
    resp_df_1 = resp_df[~(np.abs(resp_df.Std_rate) > std_cutoff)]  # we can't distinguish a rate with this high of standard error
    rates_df = resp_df_1.copy()
    return rates_df, resp_df_1


@app.cell
def _(cm, np, plt, rates_df):
    _colors = iter(np.vstack([cm.tab20b(np.linspace(0, 1, 10)), cm.tab20b(np.linspace(0, 1, 10)), cm.tab20b(np.linspace(0, 1, 10)), cm.tab20b(np.linspace(0, 1, 10)), cm.tab20b(np.linspace(0, 1, 6))]))
    _fig, (_ax1, _ax2) = plt.subplots(2, figsize=(10, 5), gridspec_kw={'height_ratios': [3, 0.4]}, dpi=200)
    _xticks_list = []
    _j = 0
    _labels = []
    for _name, group in rates_df.sort_values(by='Depth').groupby('Bottle', sort=False):
        _c = next(_colors)
        for _i, _row in group.iterrows():
            _ax1.errorbar([_j + 1], [-_row.Mean_rate], yerr=([-_row.Lower_confidence_interval + _row.Mean_rate], [_row.Upper_confidence_interval - _row.Mean_rate]), color=_c, alpha=0.5)
            _ax1.scatter(_j + 1, -_row.Mean_rate, color=_c, label=_row.Bottle_ID, s=50)
            _j = _j + 1
        _xticks_list.append(_j)
        _labels.append(_name)
        _j = _j + 10
    _ax1.set_xticks(_xticks_list)
    _ax1.set_xticklabels(_labels, rotation=80, fontsize=12)
    _ax1.set_xlabel('Cast and Niskin ID')
    _ax1.set_ylabel('Respiration rate\n($\\mu$mol O$_2$/L/day)')
    _ax1.set_xlim(-5, _j - 5)
    _ax1.set_ylim(-0.5, 2.3)
    _ax1.axhline(0, linestyle='solid', zorder=-10, color='black')
    # _bottle_depths = rates_df.groupby('Bottle').mean('Depth')
    # _bottle_depths = _bottle_depths.sort_values(by='Depth')
    # _cp = _ax2.pcolormesh(np.expand_dims(_bottle_depths.Depth.values, 1).T, cmap=cmocean.cm.deep)
    # _ax2.set_xticklabels([])
    # _ax2.set_yticklabels([])
    # _ax2.set_xticks([])
    # _ax2.set_yticks([])
    # plt.subplots_adjust(hspace=1.0)
    # _ax2.set_xlabel('Depth (m)')
    return


@app.cell
def _(np):
    def calculate_weights(df):
        weights = []
        for _i, _row in df.iterrows():
            n = df[df['Bottle'] == _row['Bottle']].shape[0]
            weights.append(1 / n)
        return np.array(weights)

    return (calculate_weights,)


@app.cell
def _(calculate_weights, rates_df):
    weights = calculate_weights(rates_df)
    rates_df['bottle_weight'] = weights
    return


@app.cell
def _(rates_df):
    rates_df.columns
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ### Let's do a quick double-check that my understanding of Spearman is the same as what's implemented in Python packages
    """)
    return


@app.cell
def _(rates_df):
    data = rates_df[['Mean_rate','AOU', 'SIGMA0', 'Depth', 'Bacteria_cells-mL','CHLA']]
    #data = intr_euphotic_poc_A1[['Mean_rate','AOU', 'Sigma0', 'Depth', 'Bacteria_cells-mL','FLS_chl', 'C (ug/L)', 'POC']]

    #data['Chl-C'] = data['FLS_chl']/data['C (ug/L)']
    return (data,)


@app.cell
def _(data, np):
    array = data['Mean_rate'].values
    temp = array.argsort()
    ranks = np.empty_like(temp)
    ranks[temp] = np.arange(len(array))
    return


@app.cell
def _(np):
    def rank_array(array):
        temp = array.argsort()
        ranks = np.empty_like(temp)
        ranks[temp] = np.arange(len(array))
        ranks = ranks + 1  #rank order starting from 1
        return ranks

    return


@app.cell
def _(data):
    data.corr(method='spearman')
    return


@app.cell
def _(data, rd, scipy):
    def spearman_partial(var1, var2, covar):
        lr1 = scipy.stats.linregress(x=rd(data[covar]), y=rd(data[var1]))
        res_var1 = rd(data[var1]) - (rd(data[covar]) * lr1.slope + lr1.intercept)
        lr2 = scipy.stats.linregress(x=rd(data[covar]), y=rd(data[var2]))
        res_var2 = rd(data[var2]) - (rd(data[covar]) * lr2.slope + lr2.intercept)
        corr, _pval = scipy.stats.pearsonr(res_var1, res_var2)
        return (corr, _pval)

    return


@app.cell
def _(data, rd, scipy):
    covar = 'Depth'
    var1 = 'SIGMA0'
    var2 = 'Mean_rate'

    lr1 = scipy.stats.linregress(x=rd(data[covar]), y=rd(data[var1]))
    res_var1 = rd(data[var1]) - (rd(data[covar])*lr1.slope + lr1.intercept)

    lr2 = scipy.stats.linregress(x=rd(data[covar]), y=rd(data[var2]))
    res_var2 = rd(data[var2]) - (rd(data[covar])*lr2.slope + lr2.intercept)
    return res_var1, res_var2


@app.cell
def _(res_var1, res_var2, scipy):
    scipy.stats.pearsonr(res_var1, res_var2)
    return


@app.cell
def _():
    ### Ok, writing some functions for weighted correlation
    return


@app.cell
def _(np):
    def m(x, w):
        """Weighted Mean"""
        return np.sum(x * w) / np.sum(w)

    def cov(x, y, w):
        """Weighted Covariance"""
        return np.sum(w * (x - m(x, w)) * (y - m(y, w))) / np.sum(w)

    def corr(x, y, w):
        """Weighted Correlation"""
        return cov(x, y, w) / np.sqrt(cov(x, x, w) * cov(y, y, w))

    return (corr,)


@app.cell
def _(WLS, corr, np):
    def weighted_corr_p_value(X, y, w):
        from statsmodels.tools import add_constant  # I'm not sure how to get p-values without doing this extra step! 
        _nan_ind = ~np.isnan(X) & ~np.isnan(y)  # Validation does show that these two methods will produce the same thing, however
        X, y, w = (X[_nan_ind], y[_nan_ind], w[_nan_ind])
        rval = corr(X, y, w)
        X = add_constant(X)
        wls = WLS(y, X, w).fit()
        _pval = wls.pvalues[1]
        return (rval, _pval)  # Fit a statsmodel weighted linear regression, with an intercept  # Pearson/Spearman both allow for an intercept, since they're just measuring goodness of the linear fit,  # so it would be appropriate to keep it here too  # the first is the 'constant' and the second is the variable p-value

    return (weighted_corr_p_value,)


@app.cell
def _(WLS, corr, np):
    def weighted_partial_corr_pval(X, y, covar, w):
        from statsmodels.tools import add_constant
        _nan_ind = ~np.isnan(X) & ~np.isnan(y)
        X, _y, covar, w = (X[_nan_ind], y[_nan_ind], covar[_nan_ind], w[_nan_ind])
        Covar = add_constant(covar)
        wls1 = WLS(X, Covar, w).fit()
        res1 = wls1.resid
        wls2 = WLS(y, Covar, w).fit()
        res2 = wls2.resid
        rval = corr(res1, res2, w)
        res1 = add_constant(res1)
        wls_resid = WLS(res2, res1, w).fit()
        _pval = wls_resid.pvalues[1]
        return (rval, _pval)  # the first is the 'constant' and the second is the variable p-value

    return (weighted_partial_corr_pval,)


@app.cell
def _():
    # vars = ['Mean_rate', 'Depth', 'SA','CT', 'Sigma0', 
    #             'Nitrate', 'FLS_chl','POC','AOU', 'Phototroph_cells-mL', 'Syn_cells-mL','Pro_cells-mL', 'Euks_cells-mL', 'Bacteria_cells-mL']

    vars = ['Mean_rate', 'Depth', 'SA','CT', 'SIGMA0', 'NITRATE', 'AOU', 'CHLA', 
            'Phototrophs_cells-mL', 'Average_bacteria_cells-mL_over_48_hrs-mL_subtr_pro', 'Syn_cells-mL','Pro_cells-mL', 'Euks_cells-mL']
    return (vars,)


@app.function
def subset_df_by_type(_df, threshold='ACA_05'):
    if threshold == 'ACA_025':
        non_intr = _df[_df['Feature_type'] == 'Aphotic_background'].copy()
        intr = _df[(_df['Feature_type'] == 'ACA_05') | (_df['Feature_type'] == 'ACA_025')].copy()
        intr_euphotic = _df[(_df['Feature_type'] == 'ACA_05') | (_df['Feature_type'] == 'Photic_zone') | (_df['Feature_type'] == 'ACA_025')].copy()
    elif threshold == 'ACA_05':
        non_intr = _df[(_df['Feature_type'] == 'Aphotic_background') | (_df['Feature_type'] == 'ACA_025')].copy()
        intr = _df[_df['Feature_type'] == 'ACA_05'].copy()
        intr_euphotic = _df[(_df['Feature_type'] == 'ACA_05') | (_df['Feature_type'] == 'Photic_zone')].copy()
    return (non_intr, intr, intr_euphotic)


@app.cell
def _(rates_df):
    non_intr_df, intr_df, intr_euphotic_df = subset_df_by_type(rates_df,threshold='ACA_025')
    return intr_df, intr_euphotic_df, non_intr_df


@app.cell
def _(intr_df, plt):
    plt.scatter(intr_df['DOC_UMOL_L_C'], -intr_df['Mean_rate'], )
    #plt.ylim(0, 1)
    return


@app.cell
def _(intr_euphotic_df, scipy):
    scipy.stats.kendalltau(intr_euphotic_df.dropna(subset=['Bacteria_cells-mL']).Mean_rate, intr_euphotic_df.dropna(subset=['Bacteria_cells-mL'])['Bacteria_cells-mL'])
    return


@app.cell
def _(intr_df, intr_euphotic_df, non_intr_df, rates_df):
    for _df_temp in [rates_df, non_intr_df, intr_df, intr_euphotic_df]:
        print(_df_temp.shape[0])
    return


@app.cell
def _(
    intr_df,
    intr_euphotic_df,
    non_intr_df,
    np,
    pd,
    rates_df,
    rd,
    vars,
    weighted_corr_p_value,
    weighted_partial_corr_pval,
):
    _path = '../../Output/Respiration_environmental_correlations_unpooled_1210225.xlsx'
    _write = False
    if _write:
        _writer = pd.ExcelWriter(_path, engine='openpyxl')
    _sheet_names = ['All data', 'Aphotic background', 'Intrusion', 'Intrusion + euphotic']
    for _i, _df in enumerate([rates_df, non_intr_df, intr_df, intr_euphotic_df]):
        data_1 = _df[vars].copy()
        weights_1 = _df['bottle_weight'].values
        _mean_resp = -data_1['Mean_rate'].values
        _wcorr_list = []
        _wcorr_partial_list = []
        _wcorr_pval_list = []
        _wcorr_partial_pval_list = []
        for var in vars:
            _nan_ind = ~np.isnan(data_1[var].values)
            X = rd(data_1[var].values[_nan_ind])
            _y = rd(_mean_resp[_nan_ind])
            _wcorr, _pval = weighted_corr_p_value(X, _y, weights_1[_nan_ind])
            _wcorr_list.append(_wcorr)
            _wcorr_pval_list.append(_pval)
        for var in vars:
            if var == 'Depth':
                _wcorr_partial_list.append(np.nan)
                _wcorr_partial_pval_list.append(np.nan)
                continue
            _nan_ind = ~np.isnan(data_1[var].values)
            covar_1 = rd(-data_1['Depth'].values[_nan_ind])
            X = rd(data_1[var].values[_nan_ind])
            _y = rd(_mean_resp[_nan_ind])
            _wcorr, _pval = weighted_partial_corr_pval(X, _y, covar_1, weights_1[_nan_ind])
            _wcorr_partial_list.append(_wcorr)
            _wcorr_partial_pval_list.append(_pval)
        _df = pd.DataFrame({'var': vars, 'weighted_spearman': _wcorr_list, 'weighted_spearman_p_val': _wcorr_pval_list, 'weighted_partial_spearman': _wcorr_partial_list, 'weighted_partial_Spearman_pval': _wcorr_partial_pval_list})
        _df = _df.set_index('var').T
        _df = _df.drop('Mean_rate', axis=1)
        if _write:
            _df.to_excel(_writer, sheet_name=_sheet_names[_i])
    if _write:
        _writer.close()
    return


@app.cell
def _(
    np,
    rates_df,
    rd,
    vars,
    weighted_corr_p_value,
    weighted_partial_corr_pval,
):
    data_2 = rates_df[vars].copy()
    weights_2 = rates_df['bottle_weight'].values
    _mean_resp = -data_2['Mean_rate'].values
    print('Spearman correlation for all samples:')
    for var_1 in vars:
        _nan_ind = ~np.isnan(data_2[var_1].values)
        X_1 = rd(data_2[var_1].values[_nan_ind])
        _y = rd(_mean_resp[_nan_ind])
        print(var_1, weighted_corr_p_value(X_1, _y, weights_2[_nan_ind]))
    _depth = -data_2['Depth'].values
    print('\nPartial correlation with depth as covariate:')
    for var_1 in vars:
        if var_1 == 'Depth':
            continue
        _nan_ind = ~np.isnan(data_2[var_1].values)
        X_1 = rd(data_2[var_1].values[_nan_ind])
        covar_2 = rd(_depth[_nan_ind])
        _y = rd(_mean_resp[_nan_ind])
        print(var_1, weighted_partial_corr_pval(X_1, _y, covar_2, weights_2[_nan_ind]))
    return


@app.cell
def _(
    non_intr_df,
    np,
    rd,
    vars,
    weighted_corr_p_value,
    weighted_partial_corr_pval,
):
    data_3 = non_intr_df[vars].copy()
    weights_3 = non_intr_df['bottle_weight'].values
    _mean_resp = -data_3['Mean_rate'].values
    print('Spearman correlation for non-intrusion samples:')
    for var_2 in vars:
        _nan_ind = ~np.isnan(data_3[var_2].values)
        X_2 = rd(data_3[var_2].values[_nan_ind])
        _y = rd(_mean_resp[_nan_ind])
        print(var_2, weighted_corr_p_value(X_2, _y, weights_3[_nan_ind]))
    _depth = -data_3['Depth'].values
    print('\nPartial correlation with depth as covariate:')
    for var_2 in vars:
        if var_2 == 'Depth':
            continue
        _nan_ind = ~np.isnan(data_3[var_2].values)
        X_2 = rd(data_3[var_2].values[_nan_ind])
        covar_3 = rd(_depth[_nan_ind])
        _y = rd(_mean_resp[_nan_ind])
        print(var_2, weighted_partial_corr_pval(X_2, _y, covar_3, weights_3[_nan_ind]))
    return


@app.cell
def _(intr_df, plt):
    plt.scatter(intr_df['Bacteria_cells-mL_subtr_pro'], intr_df['Mean_rate'])
    return


@app.cell
def _(
    intr_df,
    np,
    rd,
    vars,
    weighted_corr_p_value,
    weighted_partial_corr_pval,
):
    data_4 = intr_df[vars].copy()
    weights_4 = intr_df['bottle_weight'].values
    _mean_resp = -data_4['Mean_rate'].values
    print('Spearman correlation for intrusion samples:')
    for var_3 in vars:
        _nan_ind = ~np.isnan(data_4[var_3].values)
        X_3 = rd(data_4[var_3].values[_nan_ind])
        _y = rd(_mean_resp[_nan_ind])
        print(var_3, weighted_corr_p_value(X_3, _y, weights_4[_nan_ind]))
    _depth = -data_4['Depth'].values
    print('\nPartial correlation with depth as covariate:')
    for var_3 in vars:
        if var_3 == 'Depth':
            continue
        _nan_ind = ~np.isnan(data_4[var_3].values)
        X_3 = rd(data_4[var_3].values[_nan_ind])
        covar_4 = rd(_depth[_nan_ind])
        _y = rd(_mean_resp[_nan_ind])
        print(var_3, weighted_partial_corr_pval(X_3, _y, covar_4, weights_4[_nan_ind]))
    return


@app.cell
def _(
    intr_euphotic_df,
    np,
    rd,
    vars,
    weighted_corr_p_value,
    weighted_partial_corr_pval,
):
    data_5 = intr_euphotic_df[vars].copy()
    weights_5 = intr_euphotic_df['bottle_weight'].values
    _mean_resp = -data_5['Mean_rate'].values
    print('Spearman correlation for intrusion + euphotic samples:')
    for var_4 in vars:
        _nan_ind = ~np.isnan(data_5[var_4].values)
        X_4 = rd(data_5[var_4].values[_nan_ind])
        _y = rd(_mean_resp[_nan_ind])
        print(var_4, weighted_corr_p_value(X_4, _y, weights_5[_nan_ind]))
    _depth = -data_5['Depth'].values
    print('\nPartial correlation with depth as covariate:')
    for var_4 in vars:
        if var_4 == 'Depth':
            continue
        _nan_ind = ~np.isnan(data_5[var_4].values)
        X_4 = rd(data_5[var_4].values[_nan_ind])
        covar_5 = rd(_depth[_nan_ind])
        _y = rd(_mean_resp[_nan_ind])
        print(var_4, weighted_partial_corr_pval(X_4, _y, covar_5, weights_5[_nan_ind]))
    return


@app.cell
def _(np, rates_df, rd, weighted_corr_p_value, weighted_partial_corr_pval):
    data_6 = rates_df.copy()
    weights_6 = np.ones(data_6.shape[0])
    _mean_resp = -data_6['Mean_rate'].values
    var_5 = 'C (umol/L)'
    print('Spearman correlation for all samples:')
    _nan_ind = ~np.isnan(data_6[var_5].values)
    print('Number of data points', sum(_nan_ind))
    _X1 = rd(data_6[var_5].values[_nan_ind])
    _y = rd(_mean_resp[_nan_ind])
    print(var_5, weighted_corr_p_value(_X1, _y, weights_6[_nan_ind]))
    covar_6 = rd(-data_6['Depth'].values[_nan_ind])
    print('\nPartial correlation with depth as covariate:')
    print(var_5, weighted_partial_corr_pval(_X1, _y, covar_6, weights_6[_nan_ind]))
    return


@app.cell
def _(non_intr_df, np, rd, weighted_corr_p_value, weighted_partial_corr_pval):
    data_7 = non_intr_df.copy()
    weights_7 = np.ones(data_7.shape[0])
    _mean_resp = -data_7['Mean_rate'].values
    var_6 = 'C (umol/L)'
    print('Spearman correlation for non-intrusion samples:')
    _nan_ind = ~np.isnan(data_7[var_6].values)
    print('Number of data points', sum(_nan_ind))
    _X1 = rd(data_7[var_6].values[_nan_ind])
    _y = rd(_mean_resp[_nan_ind])
    print(var_6, weighted_corr_p_value(_X1, _y, weights_7[_nan_ind]))
    covar_7 = rd(-data_7['Depth'].values[_nan_ind])
    print('\nPartial correlation with depth as covariate:')
    print(var_6, weighted_partial_corr_pval(_X1, _y, covar_7, weights_7[_nan_ind]))
    return


@app.cell
def _():
    return


@app.cell
def _(intr_df, np, rd, weighted_corr_p_value, weighted_partial_corr_pval):
    data_8 = intr_df.copy()
    data_8 = data_8[data_8['Cast_Niskin'] != 'C47N5']
    weights_8 = np.ones(data_8.shape[0])
    _mean_resp = -data_8['Mean_rate'].values
    var_7 = 'C (umol/L)'
    print('Spearman correlation for intrusion samples:')
    _nan_ind = ~np.isnan(data_8[var_7].values)
    print('Number of data points', sum(_nan_ind))
    X_5 = rd(data_8[var_7].values[_nan_ind])
    _y = rd(_mean_resp[_nan_ind])
    print(var_7, weighted_corr_p_value(X_5, _y, weights_8[_nan_ind]))
    covar_8 = rd(-data_8['Depth'].values[_nan_ind])
    print('\nPartial correlation with depth as covariate:')
    print(var_7, weighted_partial_corr_pval(X_5, _y, covar_8, weights_8[_nan_ind]))
    return


@app.cell
def _(
    intr_euphotic_df,
    np,
    rd,
    weighted_corr_p_value,
    weighted_partial_corr_pval,
):
    data_9 = intr_euphotic_df.copy()
    data_9 = data_9[data_9['Cast_Niskin'] != 'C47N5']
    weights_9 = np.ones(data_9.shape[0])
    _mean_resp = -data_9['Mean_rate'].values
    var_8 = 'C (umol/L)'
    print('Spearman correlation for intrusion + euphotic samples:')
    _nan_ind = ~np.isnan(data_9[var_8].values)
    print('Number of data points', sum(_nan_ind))
    X_6 = rd(data_9[var_8].values[_nan_ind])
    _y = rd(_mean_resp[_nan_ind])
    print(var_8, weighted_corr_p_value(X_6, _y, weights_9[_nan_ind]))
    covar_9 = rd(-data_9['Depth'].values[_nan_ind])
    print('\nPartial correlation with depth as covariate:')
    print(var_8, weighted_partial_corr_pval(X_6, _y, covar_9, weights_9[_nan_ind]))
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ### Computing C/N ratio correlations
    """)
    return


@app.cell
def _(
    intr_euphotic_df,
    np,
    rd,
    weighted_corr_p_value,
    weighted_partial_corr_pval,
):
    data_10 = intr_euphotic_df.copy()
    data_10 = data_10[data_10['Cast_Niskin'] != 'C47N5']
    weights_10 = np.ones(data_10.shape[0])
    _mean_resp = -data_10['Mean_rate'].values
    var_9 = 'C/N ratio'
    print('Spearman correlation for intrusion + euphotic samples:')
    _nan_ind = ~np.isnan(data_10[var_9].values)
    print('Number of data points', sum(_nan_ind))
    X_7 = rd(data_10[var_9].values[_nan_ind])
    _y = rd(_mean_resp[_nan_ind])
    print(var_9, weighted_corr_p_value(X_7, _y, weights_10[_nan_ind]))
    covar_10 = rd(-data_10['Depth'].values[_nan_ind])
    print('\nPartial correlation with depth as covariate:')
    print(var_9, weighted_partial_corr_pval(X_7, _y, covar_10, weights_10[_nan_ind]))
    return


@app.cell
def _(
    intr_euphotic_df,
    np,
    rd,
    weighted_corr_p_value,
    weighted_partial_corr_pval,
):
    data_11 = intr_euphotic_df.copy()
    data_11 = data_11[data_11['Cast_Niskin'] != 'C47N5']
    weights_11 = np.ones(data_11.shape[0])
    _mean_resp = -data_11['Mean_rate'].values / data_11['Average_bacteria_cells-mL_over_48_hrs-mL_subtr_pro'].values
    var_10 = 'C/N ratio'
    print('Spearman correlation for intrusion + euphotic samples:')
    _nan_ind = ~np.isnan(data_11[var_10].values)
    print('Number of data points', sum(_nan_ind))
    X_8 = rd(data_11[var_10].values[_nan_ind])
    _y = rd(_mean_resp[_nan_ind])
    print(var_10, weighted_corr_p_value(X_8, _y, weights_11[_nan_ind]))
    covar_11 = rd(-data_11['Depth'].values[_nan_ind])
    print('\nPartial correlation with depth as covariate:')
    print(var_10, weighted_partial_corr_pval(X_8, _y, covar_11, weights_11[_nan_ind]))
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ### DOC calculation
    """)
    return


@app.cell
def _(
    intr_df,
    intr_euphotic_df,
    non_intr_df,
    np,
    rates_df,
    rd,
    weighted_corr_p_value,
    weighted_partial_corr_pval,
):
    data_12 = rates_df.copy()
    weights_12 = np.ones(data_12.shape[0])
    _mean_resp = -data_12['Mean_rate'].values
    var_11 = 'DOC_UMOL_L_C'
    _nan_ind = ~np.isnan(data_12[var_11].values)
    print('Spearman correlation for all samples:')
    print('Number of data points', sum(_nan_ind))
    X_9 = rd(data_12[var_11].values[_nan_ind])
    _y = rd(_mean_resp[_nan_ind])
    print(var_11, weighted_corr_p_value(X_9, _y, weights_12[_nan_ind]))
    covar_12 = rd(-data_12['Depth'].values[_nan_ind])
    print('Partial correlation with depth as covariate:')
    print(var_11, weighted_partial_corr_pval(X_9, _y, covar_12, weights_12[_nan_ind]))
    data_12 = non_intr_df.copy()
    weights_12 = np.ones(data_12.shape[0])
    _mean_resp = -data_12['Mean_rate'].values
    print('\nSpearman correlation for non-intrusion samples:')
    _nan_ind = ~np.isnan(data_12[var_11].values)
    print('Number of data points', sum(_nan_ind))
    X_9 = rd(data_12[var_11].values[_nan_ind])
    _y = rd(_mean_resp[_nan_ind])
    print(var_11, weighted_corr_p_value(X_9, _y, weights_12[_nan_ind]))
    covar_12 = rd(-data_12['Depth'].values[_nan_ind])
    print('Partial correlation with depth as covariate:')
    print(var_11, weighted_partial_corr_pval(X_9, _y, covar_12, weights_12[_nan_ind]))
    data_12 = intr_df.copy()
    weights_12 = np.ones(data_12.shape[0])
    _mean_resp = -data_12['Mean_rate'].values
    print('\nSpearman correlation for intrusion samples:')
    _nan_ind = ~np.isnan(data_12[var_11].values)
    print('Number of data points', sum(_nan_ind))
    X_9 = rd(data_12[var_11].values[_nan_ind])
    _y = rd(_mean_resp[_nan_ind])
    print(var_11, weighted_corr_p_value(X_9, _y, weights_12[_nan_ind]))
    covar_12 = rd(-data_12['Depth'].values[_nan_ind])
    print('Partial correlation with depth as covariate:')
    print(var_11, weighted_partial_corr_pval(X_9, _y, covar_12, weights_12[_nan_ind]))
    data_12 = intr_euphotic_df.copy()
    weights_12 = np.ones(data_12.shape[0])
    _mean_resp = -data_12['Mean_rate'].values
    print('\nSpearman correlation for intrusion + euphotic samples:')
    _nan_ind = ~np.isnan(data_12[var_11].values)
    print('Number of data points', sum(_nan_ind))
    X_9 = rd(data_12[var_11].values[_nan_ind])
    _y = rd(_mean_resp[_nan_ind])
    print(var_11, weighted_corr_p_value(X_9, _y, weights_12[_nan_ind]))
    covar_12 = rd(-data_12['Depth'].values[_nan_ind])
    print('Partial correlation with depth as covariate:')
    print(var_11, weighted_partial_corr_pval(X_9, _y, covar_12, weights_12[_nan_ind]))
    return (var_11,)


@app.cell
def _(intr_df, intr_euphotic_df, np, rd, var_11, weighted_corr_p_value):
    data1 = intr_df.copy()
    nan_ind1 = ~np.isnan(data1[var_11].values)
    weights1 = np.ones(data1.shape[0])
    y1 = rd(-data1['Mean_rate'].values[nan_ind1])
    print('\nSpearman correlation for intrusion samples:')
    print('Number of data points', sum(nan_ind1))
    _X1 = rd(data1[var_11].values[nan_ind1])
    print(var_11, weighted_corr_p_value(_X1, y1, weights1[nan_ind1]))
    data2 = intr_euphotic_df.copy()
    nan_ind2 = ~np.isnan(data2[var_11].values)
    weights2 = np.ones(data2.shape[0])
    y2 = rd(-data2['Mean_rate'].values[nan_ind2])
    print('\nSpearman correlation for intrusion + euphotic samples:')
    print('Number of data points', sum(nan_ind2))
    X2 = rd(data2[var_11].values[nan_ind2])
    print(var_11, weighted_corr_p_value(X2, y2, weights2[nan_ind2]))
    return


@app.cell
def _(intr_df, np, rd, weighted_corr_p_value):
    data_13 = intr_df.copy()
    weights_13 = np.ones(data_13.shape[0])
    _y = rd(-data_13['Mean_rate'].values)
    var_12 = 'DOC_UMOL_L_C'
    print('Spearman correlation for all samples:')
    _nan_ind = ~np.isnan(data_13[var_12].values)
    print('Number of data points', sum(_nan_ind))
    X_10 = rd(data_13[var_12].values[_nan_ind])
    print(var_12, weighted_corr_p_value(X_10, _y[_nan_ind], weights_13[_nan_ind]))
    _y = rd(-data_13['Mean_rate'].values)
    covar_13 = rd(-data_13['Depth'].values)
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Repeating this analysis for the pooled samples
    """)
    return


@app.cell
def _(resp_df_pooled):
    resp_df_pooled.head()
    rates_df_1 = resp_df_pooled.copy()
    return (rates_df_1,)


@app.cell
def _(rates_df_1):
    rates_df_1.loc[(rates_df_1['Depth'] < 70) & (rates_df_1['Depth'] > 50), 'Feature_type'] = 'Photic_zone'
    rates_df_1.loc[(rates_df_1['Depth'] < 70) & (rates_df_1['Depth'] > 50), 'Intrusion_from_anomaly'] = 0
    rates_df_1.loc[rates_df_1['Cast_number'] == 8, 'Feature_type'] = 'Aphotic_background'  # This is near to the deep convective region, but I think it's misleading to label it as such
    return


@app.cell
def _(rates_df_1):
    rates_df_1.head()
    return


@app.cell
def _(cm, np, plt, rates_df_1):
    _colors = iter(np.vstack([cm.tab20b(np.linspace(0, 1, 10)), cm.tab20b(np.linspace(0, 1, 10)), cm.tab20b(np.linspace(0, 1, 10)), cm.tab20b(np.linspace(0, 1, 10)), cm.tab20b(np.linspace(0, 1, 6))]))
    _fig, (_ax1, _ax2) = plt.subplots(2, figsize=(10, 5), gridspec_kw={'height_ratios': [3, 0.4]}, dpi=200)
    _xticks_list = []
    _j = 0
    _labels = []
    for _name, _row in rates_df_1.sort_values(by='Depth').iterrows():
        _c = next(_colors)
        _ax1.errorbar([_j + 1], [-_row.Mean_rate], yerr=([_row.Std_rate], [_row.Std_rate]), color=_c, alpha=0.5)
        _ax1.scatter(_j + 1, -_row.Mean_rate, color=_c, label=_row.Cast_Niskin, s=50)
        _j = _j + 1
        _xticks_list.append(_j)
        _labels.append(_row['Cast_Niskin'])
        _j = _j + 10
    _ax1.set_xticks(_xticks_list)
    _ax1.set_xticklabels(_labels, rotation=80, fontsize=12)
    _ax1.set_xlabel('Cast and Niskin ID')
    _ax1.set_ylabel('Respiration rate\n($\\mu$mol O$_2$/L/day)')
    _ax1.set_xlim(-5, _j - 5)
    _ax1.set_ylim(-0.125, 1.7)
    _ax1.axhline(0, linestyle='dashed', zorder=-10, color='black')
    # _bottle_depths = rates_df_1.groupby('Cast_Niskin').mean('Depth')
    # _bottle_depths = _bottle_depths.sort_values(by='Depth')
    # _cp = _ax2.pcolormesh(np.expand_dims(_bottle_depths.Depth.values, 1).T, cmap=cmocean.cm.deep)
    _ax2.set_xticklabels([])
    _ax2.set_yticklabels([])
    _ax2.set_xticks([])
    _ax2.set_yticks([])
    plt.subplots_adjust(hspace=1.0)
    _ax2.set_xlabel('Depth (m)')
    return


@app.cell
def _():
    # vars = ['Mean_rate', 'Depth', 'SA','CT', 'Sigma0', 
    #             'Nitrate', 'FLS_chl','POC','AOU', 'Phototroph_cells-mL', 'Syn_cells-mL','Pro_cells-mL', 'Euks_cells-mL', 'Bacteria_cells-mL']
    vars_1 = ['Mean_rate', 'Depth', 'SA', 'CT', 'SIGMA0', 'AOU', 'NITRATE', 'CHLA', 'Phototrophs_cells-mL', 'Average_bacteria_cells-mL_over_48_hrs-mL_subtr_pro', 'Syn_cells-mL', 'Pro_cells-mL', 'Euks_cells-mL', 'DOC_UMOL_L_C', 'C (umol/L)']
    return (vars_1,)


@app.cell
def _(rates_df_1):
    non_intr_df_1, intr_df_1, intr_euphotic_df_1 = subset_df_by_type(rates_df_1, threshold='ACA_025')
    return intr_df_1, intr_euphotic_df_1, non_intr_df_1


@app.cell
def _(intr_euphotic_df_1):
    intr_euphotic_df_1.shape
    return


@app.cell
def _(non_intr_df_1):
    non_intr_df_1.shape
    return


@app.cell
def _(rates_df_1):
    rates_df_1.shape
    return


@app.cell
def _(intr_euphotic_df_1, scipy):
    scipy.stats.kendalltau(intr_euphotic_df_1.dropna(subset=['Bacteria_cells-mL']).Mean_rate, intr_euphotic_df_1.dropna(subset=['Bacteria_cells-mL'])['Bacteria_cells-mL'])
    return


@app.cell
def _(intr_df_1, intr_euphotic_df_1, non_intr_df_1, rates_df_1):
    for _df_temp in [rates_df_1, non_intr_df_1, intr_df_1, intr_euphotic_df_1]:
        print(_df_temp.shape[0])
    return


@app.cell
def _(
    np,
    rates_df_1,
    rd,
    vars_1,
    weighted_corr_p_value,
    weighted_partial_corr_pval,
):
    data_14 = rates_df_1[vars_1].copy()
    _mean_resp = -data_14['Mean_rate'].values
    weights_14 = np.ones(_mean_resp.shape[0])
    print('Spearman correlation for all samples:')
    for var_13 in vars_1:
        _nan_ind = ~np.isnan(data_14[var_13].values)
        X_11 = rd(data_14[var_13].values[_nan_ind])
        _y = rd(_mean_resp[_nan_ind])
        print(var_13, weighted_corr_p_value(X_11, _y, weights_14[_nan_ind]))
    _depth = -data_14['Depth'].values
    print('\nPartial correlation with depth as covariate:')
    for var_13 in vars_1:
        if var_13 == 'Depth':
            continue
        _nan_ind = ~np.isnan(data_14[var_13].values)
        X_11 = rd(data_14[var_13].values[_nan_ind])
        covar_14 = rd(_depth[_nan_ind])
        _y = rd(_mean_resp[_nan_ind])
        print(var_13, weighted_partial_corr_pval(X_11, _y, covar_14, weights_14[_nan_ind]))
    return


@app.cell
def _(
    non_intr_df_1,
    np,
    rd,
    vars_1,
    weighted_corr_p_value,
    weighted_partial_corr_pval,
):
    data_15 = non_intr_df_1[vars_1].copy()
    _mean_resp = -data_15['Mean_rate'].values
    weights_15 = np.ones(_mean_resp.shape[0])
    print('Spearman correlation for non-intr samples:')
    for var_14 in vars_1:
        _nan_ind = ~np.isnan(data_15[var_14].values)
        X_12 = rd(data_15[var_14].values[_nan_ind])
        _y = rd(_mean_resp[_nan_ind])
        print(var_14, weighted_corr_p_value(X_12, _y, weights_15[_nan_ind]))
    _depth = -data_15['Depth'].values
    print('\nPartial correlation with depth as covariate:')
    for var_14 in vars_1:
        if var_14 == 'Depth':
            continue
        _nan_ind = ~np.isnan(data_15[var_14].values)
        X_12 = rd(data_15[var_14].values[_nan_ind])
        covar_15 = rd(_depth[_nan_ind])
        _y = rd(_mean_resp[_nan_ind])
        print(var_14, weighted_partial_corr_pval(X_12, _y, covar_15, weights_15[_nan_ind]))
    return


@app.cell
def _(
    intr_df_1,
    np,
    rd,
    vars_1,
    weighted_corr_p_value,
    weighted_partial_corr_pval,
):
    data_16 = intr_df_1[vars_1].copy()
    _mean_resp = -data_16['Mean_rate'].values
    weights_16 = np.ones(_mean_resp.shape[0])
    print('Spearman correlation for intr samples:')
    for var_15 in vars_1:
        _nan_ind = ~np.isnan(data_16[var_15].values)
        X_13 = rd(data_16[var_15].values[_nan_ind])
        _y = rd(_mean_resp[_nan_ind])
        print(var_15, weighted_corr_p_value(X_13, _y, weights_16[_nan_ind]))
    _depth = -data_16['Depth'].values
    print('\nPartial correlation with depth as covariate:')
    for var_15 in vars_1:
        if var_15 == 'Depth':
            continue
        _nan_ind = ~np.isnan(data_16[var_15].values)
        X_13 = rd(data_16[var_15].values[_nan_ind])
        covar_16 = rd(_depth[_nan_ind])
        _y = rd(_mean_resp[_nan_ind])
        print(var_15, weighted_partial_corr_pval(X_13, _y, covar_16, weights_16[_nan_ind]))
    return (data_16,)


@app.cell
def _(data_16, plt):
    plt.scatter(data_16['Average_bacteria_cells-mL_over_48_hrs-mL_subtr_pro'], data_16['Mean_rate'])
    return


@app.cell
def _(
    intr_euphotic_df_1,
    np,
    rd,
    vars_1,
    weighted_corr_p_value,
    weighted_partial_corr_pval,
):
    data_17 = intr_euphotic_df_1[vars_1].copy()
    _mean_resp = -data_17['Mean_rate'].values
    weights_17 = np.ones(_mean_resp.shape[0])
    print('Spearman correlation for intr + euphotic samples:')
    for var_16 in vars_1:
        _nan_ind = ~np.isnan(data_17[var_16].values)
        X_14 = rd(data_17[var_16].values[_nan_ind])
        _y = rd(_mean_resp[_nan_ind])
        print(var_16, weighted_corr_p_value(X_14, _y, weights_17[_nan_ind]))
    _depth = -data_17['Depth'].values
    print('\nPartial correlation with depth as covariate:')
    for var_16 in vars_1:
        if var_16 == 'Depth':
            continue
        _nan_ind = ~np.isnan(data_17[var_16].values)
        X_14 = rd(data_17[var_16].values[_nan_ind])
        covar_17 = rd(_depth[_nan_ind])
        _y = rd(_mean_resp[_nan_ind])
        print(var_16, weighted_partial_corr_pval(X_14, _y, covar_17, weights_17[_nan_ind]))
    return


@app.cell
def _(
    intr_euphotic_df_1,
    np,
    rd,
    vars_1,
    weighted_corr_p_value,
    weighted_partial_corr_pval,
):
    data_18 = intr_euphotic_df_1[vars_1].copy()
    _mean_resp = -data_18['Mean_rate'].values
    weights_18 = np.ones(_mean_resp.shape[0])
    print('Spearman correlation for intr + euphotic samples:')
    for var_17 in vars_1:
        _nan_ind = ~np.isnan(data_18[var_17].values)
        X_15 = rd(data_18[var_17].values[_nan_ind])
        _y = rd(_mean_resp[_nan_ind])
        print(var_17, weighted_corr_p_value(X_15, _y, weights_18[_nan_ind]))
    _depth = -data_18['Depth'].values
    print('\nPartial correlation with depth as covariate:')
    for var_17 in vars_1:
        if var_17 == 'Depth':
            continue
        _nan_ind = ~np.isnan(data_18[var_17].values)
        X_15 = rd(data_18[var_17].values[_nan_ind])
        covar_18 = rd(_depth[_nan_ind])
        _y = rd(_mean_resp[_nan_ind])
        print(var_17, weighted_partial_corr_pval(X_15, _y, covar_18, weights_18[_nan_ind]))
    return


@app.cell
def _(
    intr_df_1,
    intr_euphotic_df_1,
    non_intr_df_1,
    np,
    pd,
    rates_df_1,
    rd,
    vars_1,
    weighted_corr_p_value,
    weighted_partial_corr_pval,
):
    _path = '../../Output/Respiration_environmental_correlations_pooled_120225.xlsx'
    _write = False
    df_dict = {}
    if _write:
        _writer = pd.ExcelWriter(_path, engine='openpyxl')
    _sheet_names = ['All data', 'Intrusion', 'Intrusion + euphotic', 'Aphotic background']
    for _i, _df in enumerate([rates_df_1, intr_df_1, intr_euphotic_df_1, non_intr_df_1]):
        data_19 = _df[vars_1].copy()
        weights_19 = np.ones(data_19.shape[0])
        _mean_resp = -data_19['Mean_rate'].values
        _wcorr_list = []
        _wcorr_partial_list = []
        _wcorr_pval_list = []
        _wcorr_partial_pval_list = []
        for var_18 in vars_1:
            _nan_ind = ~np.isnan(data_19[var_18].values)
            X_16 = rd(data_19[var_18].values[_nan_ind])
            _y = rd(_mean_resp[_nan_ind])
            _wcorr, _pval = weighted_corr_p_value(X_16, _y, weights_19[_nan_ind])
            _wcorr_list.append(_wcorr)
            _wcorr_pval_list.append(_pval)
        for var_18 in vars_1:
            if var_18 == 'Depth':
                _wcorr_partial_list.append(np.nan)
                _wcorr_partial_pval_list.append(np.nan)
                continue
            _nan_ind = ~np.isnan(data_19[var_18].values)
            covar_19 = rd(-data_19['Depth'].values[_nan_ind])
            X_16 = rd(data_19[var_18].values[_nan_ind])
            _y = rd(_mean_resp[_nan_ind])
            _wcorr, _pval = weighted_partial_corr_pval(X_16, _y, covar_19, weights_19[_nan_ind])
            _wcorr_partial_list.append(_wcorr)
            _wcorr_partial_pval_list.append(_pval)
        _df = pd.DataFrame({'var': vars_1, 'weighted_spearman': _wcorr_list, 'weighted_spearman_p_val': _wcorr_pval_list, 'weighted_partial_spearman': _wcorr_partial_list, 'weighted_partial_Spearman_pval': _wcorr_partial_pval_list})
        _df = _df.set_index('var').T
        _df = _df.drop('Mean_rate', axis=1)
        df_dict[_sheet_names[_i]] = _df.copy()
        if _write:
            _df.to_excel(_writer, sheet_name=_sheet_names[_i])
    if _write:
        _writer.close()
    return (df_dict,)


@app.cell
def _(intr_df_1, intr_euphotic_df_1, non_intr_df_1, np, rates_df_1, vars_1):
    var_19 = 'NITRATE'
    for _i, _df in enumerate([rates_df_1, intr_df_1, intr_euphotic_df_1, non_intr_df_1]):
        data_20 = _df[vars_1].copy()
        _nan_ind = ~np.isnan(data_20[var_19].values)
        print(np.sum(_nan_ind))
    return


@app.cell
def _(
    intr_df_1,
    intr_euphotic_df_1,
    non_intr_df_1,
    np,
    rates_df_1,
    rd,
    weighted_corr_p_value,
    weighted_partial_corr_pval,
):
    data_21 = rates_df_1.copy()
    weights_20 = np.ones(data_21.shape[0])
    _mean_resp = -data_21['Mean_rate'].values
    var_20 = 'DOC_UMOL_L_C'
    _nan_ind = ~np.isnan(data_21[var_20].values)
    print('Spearman correlation for all samples:')
    print('Number of data points', sum(_nan_ind))
    X_17 = rd(data_21[var_20].values[_nan_ind])
    _y = rd(_mean_resp[_nan_ind])
    print(var_20, weighted_corr_p_value(X_17, _y, weights_20[_nan_ind]))
    covar_20 = rd(-data_21['Depth'].values[_nan_ind])
    print('Partial correlation with depth as covariate:')
    print(var_20, weighted_partial_corr_pval(X_17, _y, covar_20, weights_20[_nan_ind]))
    data_21 = intr_df_1.copy()
    weights_20 = np.ones(data_21.shape[0])
    _mean_resp = -data_21['Mean_rate'].values
    print('\nSpearman correlation for intrusion samples:')
    _nan_ind = ~np.isnan(data_21[var_20].values)
    print('Number of data points', sum(_nan_ind))
    X_17 = rd(data_21[var_20].values[_nan_ind])
    _y = rd(_mean_resp[_nan_ind])
    print(var_20, weighted_corr_p_value(X_17, _y, weights_20[_nan_ind]))
    covar_20 = rd(-data_21['Depth'].values[_nan_ind])
    print('Partial correlation with depth as covariate:')
    print(var_20, weighted_partial_corr_pval(X_17, _y, covar_20, weights_20[_nan_ind]))
    data_21 = intr_euphotic_df_1.copy()
    weights_20 = np.ones(data_21.shape[0])
    _mean_resp = -data_21['Mean_rate'].values
    print('\nSpearman correlation for intrusion + euphotic samples:')
    _nan_ind = ~np.isnan(data_21[var_20].values)
    print('Number of data points', sum(_nan_ind))
    X_17 = rd(data_21[var_20].values[_nan_ind])
    _y = rd(_mean_resp[_nan_ind])
    print(var_20, weighted_corr_p_value(X_17, _y, weights_20[_nan_ind]))
    covar_20 = rd(-data_21['Depth'].values[_nan_ind])
    print('Partial correlation with depth as covariate:')
    print(var_20, weighted_partial_corr_pval(X_17, _y, covar_20, weights_20[_nan_ind]))
    data_21 = non_intr_df_1.copy()
    weights_20 = np.ones(data_21.shape[0])
    _mean_resp = -data_21['Mean_rate'].values
    print('\nSpearman correlation for non-intrusion samples:')
    _nan_ind = ~np.isnan(data_21[var_20].values)
    print('Number of data points', sum(_nan_ind))
    X_17 = rd(data_21[var_20].values[_nan_ind])
    _y = rd(_mean_resp[_nan_ind])
    print(var_20, weighted_corr_p_value(X_17, _y, weights_20[_nan_ind]))
    covar_20 = rd(-data_21['Depth'].values[_nan_ind])
    print('Partial correlation with depth as covariate:')
    print(var_20, weighted_partial_corr_pval(X_17, _y, covar_20, weights_20[_nan_ind]))
    return


@app.cell
def _(np, rates_df_1, rd, weighted_corr_p_value, weighted_partial_corr_pval):
    data_22 = rates_df_1.copy()
    weights_21 = np.ones(data_22.shape[0])
    _mean_resp = -data_22['Mean_rate'].values
    var_21 = 'C (umol/L)'
    print('Spearman correlation for all samples:')
    _nan_ind = ~np.isnan(data_22[var_21].values)
    print('Number of data points', sum(_nan_ind))
    _X1 = rd(data_22[var_21].values[_nan_ind])
    _y = rd(_mean_resp[_nan_ind])
    print(var_21, weighted_corr_p_value(_X1, _y, weights_21[_nan_ind]))
    covar_21 = rd(-data_22['Depth'].values[_nan_ind])
    print('\nPartial correlation with depth as covariate:')
    print(var_21, weighted_partial_corr_pval(_X1, _y, covar_21, weights_21[_nan_ind]))
    return


@app.cell
def _(intr_df_1, np, rd, weighted_corr_p_value, weighted_partial_corr_pval):
    data_23 = intr_df_1.copy()
    weights_22 = np.ones(data_23.shape[0])
    _mean_resp = -data_23['Mean_rate'].values
    var_22 = 'C (umol/L)'
    print('Spearman correlation for intrusion samples:')
    _nan_ind = ~np.isnan(data_23[var_22].values)
    print('Number of data points', sum(_nan_ind))
    X_18 = rd(data_23[var_22].values[_nan_ind])
    _y = rd(_mean_resp[_nan_ind])
    print(var_22, weighted_corr_p_value(X_18, _y, weights_22[_nan_ind]))
    covar_22 = rd(-data_23['Depth'].values[_nan_ind])
    print('\nPartial correlation with depth as covariate:')
    print(var_22, weighted_partial_corr_pval(X_18, _y, covar_22, weights_22[_nan_ind]))
    return


@app.cell
def _(resp_df_1):
    resp_df_1[resp_df_1['Cast_Niskin'] == 'C47N5'][['Mean_rate', 'Depth (m)', 'C (ug/L)', 'C (umol/L)']]
    return


@app.cell
def _(
    intr_euphotic_df_1,
    np,
    rd,
    weighted_corr_p_value,
    weighted_partial_corr_pval,
):
    data_24 = intr_euphotic_df_1.copy()
    weights_23 = np.ones(data_24.shape[0])
    _mean_resp = -data_24['Mean_rate'].values
    var_23 = 'C (umol/L)'
    print('Spearman correlation for intrusion + euphotic samples:')
    _nan_ind = ~np.isnan(data_24[var_23].values)
    print('Number of data points', sum(_nan_ind))
    X_19 = rd(data_24[var_23].values[_nan_ind])
    _y = rd(_mean_resp[_nan_ind])
    print(var_23, weighted_corr_p_value(X_19, _y, weights_23[_nan_ind]))
    covar_23 = rd(-data_24['Depth'].values[_nan_ind])
    print('\nPartial correlation with depth as covariate:')
    print(var_23, weighted_partial_corr_pval(X_19, _y, covar_23, weights_23[_nan_ind]))
    return


@app.cell
def _(
    non_intr_df_1,
    np,
    rd,
    weighted_corr_p_value,
    weighted_partial_corr_pval,
):
    data_25 = non_intr_df_1.copy()
    weights_24 = np.ones(data_25.shape[0])
    _mean_resp = -data_25['Mean_rate'].values
    var_24 = 'C (umol/L)'
    print('Spearman correlation for non-intrusion samples:')
    _nan_ind = ~np.isnan(data_25[var_24].values)
    print('Number of data points', sum(_nan_ind))
    _X1 = rd(data_25[var_24].values[_nan_ind])
    _y = rd(_mean_resp[_nan_ind])
    print(var_24, weighted_corr_p_value(_X1, _y, weights_24[_nan_ind]))
    covar_24 = rd(-data_25['Depth'].values[_nan_ind])
    print('\nPartial correlation with depth as covariate:')
    print(var_24, weighted_partial_corr_pval(_X1, _y, covar_24, weights_24[_nan_ind]))
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ### C/N ratio comparison
    """)
    return


@app.cell
def _(
    intr_euphotic_df_1,
    np,
    rd,
    weighted_corr_p_value,
    weighted_partial_corr_pval,
):
    data_26 = intr_euphotic_df_1.copy()
    data_26 = data_26[data_26['Cast_Niskin'] != 'C47N5']
    weights_25 = np.ones(data_26.shape[0])
    _mean_resp = -data_26['Mean_rate'].values
    var_25 = 'C/N ratio'
    print('Spearman correlation for intrusion + euphotic samples:')
    _nan_ind = ~np.isnan(data_26[var_25].values)
    print('Number of data points', sum(_nan_ind))
    X_20 = rd(data_26[var_25].values[_nan_ind])
    _y = rd(_mean_resp[_nan_ind])
    print(var_25, weighted_corr_p_value(X_20, _y, weights_25[_nan_ind]))
    covar_25 = rd(-data_26['Depth'].values[_nan_ind])
    print('\nPartial correlation with depth as covariate:')
    print(var_25, weighted_partial_corr_pval(X_20, _y, covar_25, weights_25[_nan_ind]))
    return


@app.cell
def _(
    intr_euphotic_df_1,
    np,
    rd,
    weighted_corr_p_value,
    weighted_partial_corr_pval,
):
    data_27 = intr_euphotic_df_1.copy()
    data_27 = data_27[data_27['Cast_Niskin'] != 'C47N5']
    weights_26 = np.ones(data_27.shape[0])
    _mean_resp = -data_27['Mean_rate'].values / data_27['Average_bacteria_cells-mL_over_48_hrs-mL_subtr_pro'].values
    var_26 = 'C/N ratio'
    print('Spearman correlation for intrusion + euphotic samples:')
    _nan_ind = ~np.isnan(data_27[var_26].values)
    print('Number of data points', sum(_nan_ind))
    X_21 = rd(data_27[var_26].values[_nan_ind])
    _y = rd(_mean_resp[_nan_ind])
    print(var_26, weighted_corr_p_value(X_21, _y, weights_26[_nan_ind]))
    covar_26 = rd(-data_27['Depth'].values[_nan_ind])
    print('\nPartial correlation with depth as covariate:')
    print(var_26, weighted_partial_corr_pval(X_21, _y, covar_26, weights_26[_nan_ind]))
    return


@app.cell
def _():
    ### I would like to make this into an array that can be plotted more easily
    return


@app.cell
def _(df_dict, pd):
    for key in ['All data', 'Intrusion + euphotic', 'Aphotic background']:

        if key == 'All data':

            corr_df = df_dict[key].iloc[df_dict[key].index.isin(['weighted_spearman', 'weighted_partial_spearman'])]
            corr_df = corr_df.rename({'weighted_spearman': 'weighted_spearman_'+key, 'weighted_partial_spearman': 'weighted_partial_spearman_'+key})

            pval_df = df_dict[key].iloc[df_dict[key].index.isin(['weighted_spearman_p_val', 'weighted_partial_Spearman_pval'])]
            pval_df = pval_df.rename({'weighted_spearman_p_val': 'weighted_spearman_'+key, 'weighted_partial_Spearman_pval': 'weighted_partial_spearman_'+key})

        else:
            temp_df = df_dict[key].iloc[df_dict[key].index.isin(['weighted_spearman', 'weighted_partial_spearman'])]
            temp_df = temp_df.rename({'weighted_spearman': 'weighted_spearman_'+key, 'weighted_partial_spearman': 'weighted_partial_spearman_'+key})
            corr_df = pd.concat([corr_df, temp_df])

            temp_df = df_dict[key].iloc[df_dict[key].index.isin(['weighted_spearman_p_val', 'weighted_partial_Spearman_pval'])]
            temp_df = temp_df.rename({'weighted_spearman_p_val': 'weighted_spearman_'+key, 'weighted_partial_Spearman_pval': 'weighted_partial_spearman_'+key})
            pval_df = pd.concat([pval_df, temp_df])
    return corr_df, pval_df


@app.cell
def _(corr_df, pval_df):
    corr_df_1 = corr_df.drop(['Syn_cells-mL', 'Pro_cells-mL', 'Euks_cells-mL'], axis=1)
    pval_df_1 = pval_df.drop(['Syn_cells-mL', 'Pro_cells-mL', 'Euks_cells-mL'], axis=1)
    return corr_df_1, pval_df_1


@app.cell
def _(corr_df_1):
    corr_df_1.columns
    return


@app.cell
def _(corr_df_1, pval_df_1):
    corr_df_2 = corr_df_1.rename({'SIGMA0': '$\\sigma_0$', 'CHLA': 'Chl', 'Phototrophs_cells-mL': 'Photo-\ntrophs', 'NITRATE': 'Nitrate', 'Average_bacteria_cells-mL_over_48_hrs-mL_subtr_pro': 'Non-photo.\n bacteria', 'DOC_UMOL_L_C': 'DOC', 'C (umol/L)': 'POC'}, axis=1)
    pval_df_2 = pval_df_1.rename({'SIGMA0': '$\\sigma_0$', 'CHLA': 'Chl', 'Phototrophs_cells-mL': 'Photo-\ntrophs', 'NITRATE': 'Nitrate', 'Average_bacteria_cells-mL_over_48_hrs-mL_subtr_pro': 'Non-photo.\n bacteria', 'DOC_UMOL_L_C': 'DOC', 'C (umol/L)': 'POC'}, axis=1)
    return corr_df_2, pval_df_2


@app.cell
def _(corr_df_2, pval_df_2):
    column_names = ['Depth', 'SA', 'CT', '$\\sigma_0$', 'AOU', 'Nitrate', 'DOC', 'POC', 'Chl', 'Photo-\ntrophs', 'Non-photo.\n bacteria']
    corr_df_3 = corr_df_2.reindex(columns=column_names)
    pval_df_3 = pval_df_2.reindex(columns=column_names)
    return corr_df_3, pval_df_3


@app.cell
def _(np):
    endSaturation = 1
    blueEnd = (0.05 + (1 - endSaturation) * 0.45, 0.55 + (1 - endSaturation) * 0.25, 1.0)
    redEnd = (1.0, 0.2 + (1 - endSaturation) * 0.6, 0.6 * (1 - endSaturation))
    middle = (1, 1, 1)
    import matplotlib as mpl

    def get_colormap(values, colors, name='custom'):
        values = np.sort(np.array(values))
        values = np.interp(values, (values.min(), values.max()), (0.0, 1.0))
        cmap = mpl.colors.LinearSegmentedColormap.from_list(name, list(zip(values, _colors)))
        return cmap
    values = np.array([0.0, 0.5, 1.0])
    _colors = [blueEnd, middle, redEnd]
    cmap_ = get_colormap(values, _colors)
    return cmap_, mpl


@app.cell
def _(corr_df_3, pval_df_3):
    extreme_1 = 0.05
    extreme_2 = 0.01
    extreme_3 = 0.001
    annot = [[f'{val:.2f}' + ('\n' if abs(_pval) > extreme_1 else '\n*') + ('' if abs(_pval) > extreme_2 else '*') + ('' if abs(_pval) > extreme_3 else '*') for val, _pval in zip(row1, row2)] for row1, row2 in zip(corr_df_3.to_numpy(), pval_df_3.to_numpy())]
    return (annot,)


@app.cell
def _(annot, cmap_, corr_df_3, mpl, np, plt, pval_df_3, sns):
    _fig, _ax = plt.subplots(figsize=(10, 3.5), dpi=300)
    _hm = sns.heatmap(np.round(corr_df_3, 2), cmap=cmap_, vmin=-1, vmax=1, annot=annot, fmt='', linewidths=0, ax=_ax, annot_kws={'fontsize': 15, 'color': 'k'})
    sns.heatmap(np.round(corr_df_3, 2)[pval_df_3 <= 0.05], cmap=cmap_, vmin=-1, vmax=1, annot=annot, fmt='', linewidths=0, ax=_ax, cbar=False, annot_kws={'fontsize': 15, 'weight': 'bold', 'color': 'k'})
    cb = _ax.collections[0].colorbar
    cb.set_label('Correlation', fontsize=15)
    cb.outline.set_color('black')
    cb.outline.set_linewidth(1)
    cb.ax.tick_params(labelsize=15)
    tick_locator = mpl.ticker.MaxNLocator(nbins=4)
    cb.locator = tick_locator
    cb.update_ticks()
    _ax.patch.set_edgecolor('black')
    _ax.patch.set_linewidth(4)
    plt.xticks(rotation=45, ha='right', fontsize=15)
    plt.yticks(fontsize=15, rotation=0)
    plt.ylabel('Module', size=16)
    return


@app.cell
def _(sns):
    sns.set_theme(style="white", font="Arial")
    return


@app.cell
def _(annot, cmap_, corr_df_3, np, plt, pval_df_3, sns):
    _fig, _ax = plt.subplots(figsize=(20, 4.5), dpi=300)
    _hm = sns.heatmap(np.round(corr_df_3, 2), cmap=cmap_, vmin=-1, vmax=1, annot=annot, fmt='', linewidths=0, ax=_ax, cbar=False, annot_kws={'fontsize': 15, 'color': 'k'})
    plot_df = np.round(corr_df_3, 2).copy()
    plot_df[pval_df_3 > 0.05] = np.nan
    cmap_.set_bad(color='white')
    _hm = sns.heatmap(plot_df, cmap=cmap_, vmin=-1, vmax=1, annot=annot, fmt='', linewidths=0, ax=_ax, cbar_kws={'pad': 0.015, 'shrink': 1},
                      annot_kws={'fontsize': 15, 'color': 'k'})
    _cbar = _hm.collections[1].colorbar   # the colorbar seaborn created
    _cbar.ax.tick_params(labelsize=15)
    sns.heatmap(np.round(corr_df_3, 2), mask=~(pval_df_3 <= 0.05), cmap=cmap_, vmin=-1, vmax=1, annot=annot, fmt='', linewidths=0, ax=_ax, cbar=False, annot_kws={'fontsize': 15, 'weight': 'bold', 'color': 'k'})
    _ax.patch.set_edgecolor('black')
    _ax.patch.set_linewidth(4)
    plt.xticks(rotation=45, ha='right', fontsize=15)
    plt.yticks(fontsize=15, rotation=0)
    plt.ylabel('', size=16)
    inner_labels = list(corr_df_3.index)
    _ax.set_yticklabels(inner_labels, fontsize=15, rotation=0)
    outer_labels = ['All samples \n (n=43)', 'Intrusion \n+ euphotic\n (n=20)', 'Aphotic \n (n=17)']
    group_sizes = [2, 2, 2]
    inner_labels = ['Full', 'Depth-\nnormalized'] * 3
    _ax.set_yticklabels(inner_labels, fontsize=15, rotation=0)
    start = 0
    for label, size in zip(outer_labels, group_sizes):
        center = start + size / 2
        _ax.text(-2.25, center, label, ha='left', va='center', fontsize=15, fontweight='bold', rotation=0, transform=_ax.transData, clip_on=False)
        start = start + size
    for _y in np.cumsum(group_sizes)[:-1]:
        _ax.axhline(_y, color='black', linewidth=1.5)
    plt.subplots_adjust(left=0.22)
    _ax.xaxis.tick_top()
    _ax.xaxis.set_label_position('top')
    _ax.set_xticklabels(_ax.get_xticklabels(), rotation=0, ha='center', fontsize=15)
    _ax.tick_params(axis='x', pad=8)
    _ax.set_xlabel('')

    plt.savefig('/Users/katyabbott/Documents/MIT_WHOI_Joint_Program/Research_Projects/Microbial_respiration_CALYPSO/Manuscript/Figures/'\
                'PDF_vector_figures/respiration_correlation_table.pdf', dpi=300, bbox_inches='tight', format='pdf')

    plt.show()
    return


@app.cell
def _(pval_df_3):
    pval_df_3
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ### Using some Monte Carlo-type bootstrapping to estimate whether these correlations are robust to the measurement std
    """)
    return


@app.cell
def _():
    ### What I'd like to do is construct error bars from duplicate/triplicates and their pooled s.d.s
    # e.g., so this one case with a very slow rate will appear to have a very large s.d.
    return


@app.cell
def _(rates_df_1):
    sigma = rates_df_1['Std_rate'].copy()
    rate = -rates_df_1['Mean_rate'].copy()
    #Monte Carlo simulation
    n = 2000  #Let's do 2,000 simulations
    return (n,)


@app.cell
def _(np, rd, weighted_corr_p_value):
    def montecarlo_spearman_weighted(X, rate, sigma, weights, n):
        rho_sim = np.zeros(n)  #Initialize array of Spearman correlation coefficients
        p_sim = np.zeros(n)  #Initialize array of p-values
        for _i in range(n):
            rate_sim = np.array([np.random.normal(r, s, 1) for r, s in zip(rate, sigma)])
            rho_sim[_i], p_sim[_i] = weighted_corr_p_value(rd(X), rd(rate_sim), weights)  #Generate random weights using measurement error for each rate
        return (rho_sim, p_sim)  #Calculate correlation coefficient and p-value

    return (montecarlo_spearman_weighted,)


@app.cell
def _(np, rd, weighted_partial_corr_pval):
    def montecarlo_spearman_partial_weighted(X, rate, covar, sigma, weights, n):
        rho_sim = np.zeros(n)  #Initialize array of Spearman correlation coefficients
        p_sim = np.zeros(n)  #Initialize array of p-values
        for _i in range(n):
            rate_sim = np.array([np.random.normal(r, s, 1) for r, s in zip(rate, sigma)])
            rho_sim[_i], p_sim[_i] = weighted_partial_corr_pval(rd(X), rd(rate_sim), rd(covar), weights)  #Generate random weights using measurement error for each rate
        return (rho_sim, p_sim)  #Calculate correlation coefficient and p-value

    return (montecarlo_spearman_partial_weighted,)


@app.cell
def _():
    vars_2 = ['Mean_rate', 'Depth', 'SA', 'CT', 'SIGMA0', 'AOU', 'NITRATE', 'CHLA', 'DOC_UMOL_L_C', 'C (umol/L)', 'Phototrophs_cells-mL', 'Average_bacteria_cells-mL_over_48_hrs']
    return (vars_2,)


@app.cell
def _(rates_df_1, vars_2):
    data_28 = rates_df_1[vars_2].copy()
    sigma_1 = rates_df_1['Std_rate'].copy()
    rate_1 = -rates_df_1['Mean_rate'].copy()
    return data_28, rate_1, sigma_1


@app.cell
def _(data_28, montecarlo_spearman_weighted, n, np, rate_1, sigma_1):
    rho_sim, p_sim = montecarlo_spearman_weighted(data_28['Depth'], rate_1, sigma_1, np.ones(len(rate_1)), n)
    print('Spearman correlation coefficient is ' + str(np.mean(rho_sim)) + ' +/- ' + str(np.std(rho_sim)))
    return


@app.cell
def _(pd):
    def concatenate_data_excel(corr_dict, pval_dict, corr_err_dict):
        df1 = pd.DataFrame.from_dict(_corr_dict, orient='index')
        df1 = df1.rename({0: 'Spearman correlation (mean)'}, axis=1)
        df2 = pd.DataFrame.from_dict(_pval_dict, orient='index')
        df2 = df2.rename({0: 'P-value (geomean)'}, axis=1)
        df3 = pd.DataFrame.from_dict(_corr_err_dict, orient='index')
        df3 = df3.rename({0: 'Spearman correlation (std)'}, axis=1)
        _df = pd.concat([df1, df2, df3], axis=1)
        return _df

    return (concatenate_data_excel,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ### Note: This is currently not insensitive to NaNs...
    need to figure out how to make it so for (1) nitrate and (2) phototrophs

    Also need to add in POC to this analysis to address reviewer concerns
    """)
    return


@app.cell
def _(rates_df_1):
    rates_df_1.keys()
    return


@app.cell
def _(
    concatenate_data_excel,
    display,
    geometric_mean,
    montecarlo_spearman_partial_weighted,
    montecarlo_spearman_weighted,
    n,
    np,
    rates_df_1,
    vars_2,
):
    data_29 = rates_df_1[vars_2].copy()
    sigma_2 = rates_df_1['Std_rate'].copy()
    rate_2 = -rates_df_1['Mean_rate'].copy()
    weights_27 = np.ones(rates_df_1.shape[0])
    _corr_dict = {}
    _pval_dict = {}
    _corr_err_dict = {}
    print('Spearman correlation for all samples:')
    for var_27 in vars_2:
        X_22 = data_29[var_27]
        _nan_ind = np.isnan(X_22.values)
        rho_sim_1, p_sim_1 = montecarlo_spearman_weighted(X_22[~_nan_ind], rate_2[~_nan_ind], sigma_2[~_nan_ind], weights_27[~_nan_ind], n)
        _corr_dict[var_27] = np.mean(rho_sim_1)
        _pval_dict[var_27] = geometric_mean(p_sim_1)
        _corr_err_dict[var_27] = np.std(rho_sim_1)
    _df = concatenate_data_excel(_corr_dict, _pval_dict, _corr_err_dict)
    display(_df)
    covar_27 = -data_29['Depth'].values
    _corr_dict = {}
    _pval_dict = {}
    _corr_err_dict = {}
    print('\nPartial correlation with depth as covariate:')
    for var_27 in vars_2:
        if var_27 == 'Depth':
            continue
        X_22 = data_29[var_27]
        _nan_ind = np.isnan(X_22.values)
        rho_sim_1, p_sim_1 = montecarlo_spearman_partial_weighted(X_22[~_nan_ind], rate_2[~_nan_ind], covar_27[~_nan_ind], sigma_2[~_nan_ind], weights_27[~_nan_ind], n)
        _corr_dict[var_27] = np.mean(rho_sim_1)
        _pval_dict[var_27] = geometric_mean(p_sim_1)
        _corr_err_dict[var_27] = np.std(rho_sim_1)
    _df = concatenate_data_excel(_corr_dict, _pval_dict, _corr_err_dict)
    display(_df)
    return


@app.cell
def _(
    concatenate_data_excel,
    display,
    geometric_mean,
    montecarlo_spearman_partial_weighted,
    montecarlo_spearman_weighted,
    n,
    non_intr_df_1,
    np,
    vars_2,
):
    data_30 = non_intr_df_1[vars_2].copy()
    sigma_3 = non_intr_df_1['Std_rate'].copy()
    rate_3 = -non_intr_df_1['Mean_rate'].copy()
    weights_28 = np.ones(non_intr_df_1.shape[0])
    _corr_dict = {}
    _pval_dict = {}
    _corr_err_dict = {}
    print('Spearman correlation for non-intrusion samples:')
    for var_28 in vars_2:
        X_23 = data_30[var_28]
        _nan_ind = np.isnan(X_23.values)
        rho_sim_2, p_sim_2 = montecarlo_spearman_weighted(X_23[~_nan_ind], rate_3[~_nan_ind], sigma_3[~_nan_ind], weights_28[~_nan_ind], n)
        _corr_dict[var_28] = np.mean(rho_sim_2)
        _pval_dict[var_28] = geometric_mean(p_sim_2)
        _corr_err_dict[var_28] = np.std(rho_sim_2)
    _df = concatenate_data_excel(_corr_dict, _pval_dict, _corr_err_dict)
    display(_df)
    covar_28 = -data_30['Depth'].values
    _corr_dict = {}
    _pval_dict = {}
    _corr_err_dict = {}
    print('\nPartial correlation with depth as covariate:')
    for var_28 in vars_2:
        X_23 = data_30[var_28]
        if var_28 == 'Depth':
            continue
        _nan_ind = np.isnan(X_23.values)
        rho_sim_2, p_sim_2 = montecarlo_spearman_partial_weighted(X_23[~_nan_ind], rate_3[~_nan_ind], covar_28[~_nan_ind], sigma_3[~_nan_ind], weights_28[~_nan_ind], n)
        _corr_dict[var_28] = np.mean(rho_sim_2)
        _pval_dict[var_28] = geometric_mean(p_sim_2)
        _corr_err_dict[var_28] = np.std(rho_sim_2)
    _df = concatenate_data_excel(_corr_dict, _pval_dict, _corr_err_dict)
    display(_df)
    return


@app.cell
def _(
    concatenate_data_excel,
    display,
    geometric_mean,
    intr_euphotic_df_1,
    montecarlo_spearman_partial_weighted,
    montecarlo_spearman_weighted,
    n,
    np,
    vars_2,
):
    data_31 = intr_euphotic_df_1[vars_2].copy()
    sigma_4 = intr_euphotic_df_1['Std_rate'].copy()
    rate_4 = -intr_euphotic_df_1['Mean_rate'].copy()
    weights_29 = np.ones(intr_euphotic_df_1.shape[0])
    _corr_dict = {}
    _pval_dict = {}
    _corr_err_dict = {}
    print('Spearman correlation for intrusion+euphotic samples:')
    for var_29 in vars_2:
        X_24 = data_31[var_29]
        _nan_ind = np.isnan(X_24.values)
        rho_sim_3, p_sim_3 = montecarlo_spearman_weighted(X_24[~_nan_ind], rate_4[~_nan_ind], sigma_4[~_nan_ind], weights_29[~_nan_ind], n)
        _corr_dict[var_29] = np.mean(rho_sim_3)
        _pval_dict[var_29] = geometric_mean(p_sim_3)
        _corr_err_dict[var_29] = np.std(rho_sim_3)
    _df = concatenate_data_excel(_corr_dict, _pval_dict, _corr_err_dict)
    display(_df)
    covar_29 = data_31['Depth'].values
    _corr_dict = {}
    _pval_dict = {}
    _corr_err_dict = {}
    print('\nPartial correlation with depth as covariate:')
    for var_29 in vars_2:
        X_24 = data_31[var_29]
        if var_29 == 'Depth':
            continue
        _nan_ind = np.isnan(X_24.values)
        rho_sim_3, p_sim_3 = montecarlo_spearman_partial_weighted(X_24[~_nan_ind], rate_4[~_nan_ind], covar_29[~_nan_ind], sigma_4[~_nan_ind], weights_29[~_nan_ind], n)
        _corr_dict[var_29] = np.mean(rho_sim_3)
        _pval_dict[var_29] = geometric_mean(p_sim_3)
        _corr_err_dict[var_29] = np.std(rho_sim_3)
    _df = concatenate_data_excel(_corr_dict, _pval_dict, _corr_err_dict)
    display(_df)
    return X_24, covar_29, rate_4, sigma_4, weights_29


@app.cell
def _(
    X_24,
    covar_29,
    montecarlo_spearman_partial_weighted,
    n,
    rate_4,
    sigma_4,
    weights_29,
):
    rho_sim_4, p_sim_4 = montecarlo_spearman_partial_weighted(X_24, rate_4, covar_29, 0.1 * sigma_4, weights_29, n)
    return p_sim_4, rho_sim_4


@app.cell
def _(geometric_mean, np, p_sim_4, rho_sim_4):
    (np.nanmean(rho_sim_4), np.nanmedian(p_sim_4), geometric_mean(p_sim_4))
    return


@app.cell
def _(geometric_mean, np, p_sim_4, rho_sim_4):
    (np.nanmean(rho_sim_4), np.nanmedian(p_sim_4), geometric_mean(p_sim_4))
    return


@app.cell
def _(geometric_mean, np, p_sim_4, rho_sim_4):
    (np.nanmean(rho_sim_4), np.nanmedian(p_sim_4), geometric_mean(p_sim_4))
    return


@app.cell
def _(geometric_mean, np, p_sim_4, rho_sim_4):
    (np.nanmean(rho_sim_4), np.nanmedian(p_sim_4), geometric_mean(p_sim_4))
    return


@app.cell
def _():
    ### Ok I think this is an analysis worth including in the SuppInfo (or later date)

    ### It baiscally demonstrates that even with the errors on our measurements, these correlations are robust.
    #  E.g., it's NOT that the samples *most* important for the correlation were also the noisiest
    return


@app.cell
def _(np, p_sim_4, plt):
    plt.figure(figsize=(12, 5))
    #plt.xlim(0, 0.6)
    plt.hist(np.log(p_sim_4), bins=200)
    return


@app.cell
def _(np, p_sim_4):
    np.nanmedian(p_sim_4)
    return


@app.cell
def _():
    ### I think geomean is an accurate estimate of the center for p-values, but we could also try the median as a more conservative estimate
    # The mean is not appropriate because these are not normally distributed data (this is VERY obvious from a histogram)
    return


@app.cell
def _(np, rho_sim_4):
    print('Spearman correlation coefficient is ' + str(np.mean(rho_sim_4)) + ' +/- ' + str(np.std(rho_sim_4)))
    return


@app.cell
def _(rates_df_1, vars_2):
    data_32 = rates_df_1[vars_2].copy()
    sigma_5 = rates_df_1['Std_rate'].copy()
    rate_5 = -rates_df_1['Mean_rate'].copy()
    return rate_5, sigma_5


@app.cell
def _(np, rate_5, rates_df_1, sigma_5, spearmanr):
    n_1 = 10000
    rho_sim_5 = np.zeros(n_1)
    p_sim_5 = np.zeros(n_1)
    for _i in range(n_1):
        rate_sim = np.array([np.random.normal(r, s, 1) for r, s in zip(rate_5, sigma_5)])
        rho_sim_5[_i], p_sim_5[_i] = spearmanr(rates_df_1['FLS_chl'], rate_sim)
    return (rho_sim_5,)


@app.cell
def _(np, plt, rho_sim_5):
    #Plot results
    plt.figure()
    plt.hist(rho_sim_5, density=True, bins=20)
    plt.xlabel('Spearman correlation coefficient')
    plt.ylabel('probability')
    #plt.xlim((-1,0))
    # plt.figure()
    # plt.hist(p_sim,density=True)
    # plt.xlabel('p-value')
    # plt.ylabel('probability')
    # plt.xlim((0,1e-1));
    plt.axvline(np.nanmean(rho_sim_5), linestyle='dashed', color='k')
    return


@app.cell
def _(np, rho_sim_5):
    print('Spearman correlation coefficient is ' + str(np.mean(rho_sim_5)) + ' +/- ' + str(np.std(rho_sim_5)))
    return


if __name__ == "__main__":
    app.run()
