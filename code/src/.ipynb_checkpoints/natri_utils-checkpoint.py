import pandas as pd 
import numpy as np 
import seaborn as sns
import matplotlib
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
from matplotlib.ticker import ScalarFormatter

class MidpointNormalize(mcolors.Normalize):
    def __init__(self, vmin=None, vmax=None, midpoint=None, clip=False):
        self.midpoint = midpoint
        mcolors.Normalize.__init__(self, vmin, vmax, clip)

    def __call__(self, value, clip=None):
        v_ext = np.max( [ np.abs(self.vmin), np.abs(self.vmax) ] )
        x, y = [-v_ext, self.midpoint, v_ext], [0, 0.5, 1]
        return np.ma.masked_array(np.interp(value, x, y))


COMPARTMENT_COLOR = dict()
COMPARTMENT_COLOR['Epithelial_Cells'] = '#DB3A34'
COMPARTMENT_COLOR['Stromal_Cells'] = '#F39B6D'
COMPARTMENT_COLOR['Endothelial_Cells'] = '#2882D8'
COMPARTMENT_COLOR['Immune_Cells'] = '#68A691'

LDA_THEME_COLOR = dict()
LDA_THEME_COLOR['Development and Differentiation'] = '#D98880'
LDA_THEME_COLOR['Cellular Structure and Organization'] = '#82E0AA'
LDA_THEME_COLOR['Energy Production and Metabolism'] = '#85C1E9'
LDA_THEME_COLOR['Protein Synthesis and Gene Expression'] = '#D7BDE2'
LDA_THEME_COLOR['Immune System and Defense Response'] = '#F7DC6F'
LDA_THEME_COLOR['Signal Transduction and Sensory Perception'] = '#AAB7B8'

ESTIMAND2SYM = dict()
ESTIMAND2SYM['OMEGA_DIFF'] = r'$d$'
ESTIMAND2SYM['OMEGA_GWAS'] = r'$\omega^2_{gwas}$'
ESTIMAND2SYM['OMEGA_CONTROL'] = r'$\omega^2_{ctrl}$'
ESTIMAND2SYM['OMEGA_OVERALL'] = r'$\omega^2_{overall}$'


def plot_natri_lda_vs_sceps(df_r_sceps_lda, title, out_fnm, estimand='OMEGA_DIFF', fig_width=8,
    fig_height=2, xpos_shift = -0.25, ypos_shift_pos=0.01, ypos_shift_neg=-0.015, show_legend=True,
    ylim_max=0.3, ylim_min=-0.15, figres=200):
    
    displayed_label = set()
    _, ax = plt.subplots(figsize=(fig_width,fig_height))
    num_topics = df_r_sceps_lda.shape[0]
    for i in range(num_topics):     
        xval, yval, label = i, df_r_sceps_lda.iloc[i]['R_{}'.format(estimand)], df_r_sceps_lda.iloc[i]['Assigned Theme/Category']

        if label not in displayed_label:
            ax.bar(xval, yval, color=LDA_THEME_COLOR[label],
                linewidth=0.0, label=label, align='center')
            displayed_label.add(label)
        else:
            ax.bar(xval, yval, color=LDA_THEME_COLOR[label],
                linewidth=0.0, align='center')

    for i in range(num_topics):
            xval, yval, signif_val = i, df_r_sceps_lda.iloc[i]['R_{}'.format(estimand)], df_r_sceps_lda.iloc[i]['SIGNIF']
            if signif_val == True:
                if yval > 0:
                    ax.text(xval+xpos_shift, yval+ypos_shift_pos, '\u2605', color='k', fontsize=8)
                else:
                    ax.text(xval+xpos_shift, yval+ypos_shift_neg, '\u2605', color='k', fontsize=8)


    ax.set_xlabel('', fontsize=14)
    ax.set_ylabel('R('+ESTIMAND2SYM[estimand]+', GEP usage)', fontsize=11)
    ax.set_title(title, fontsize=14)
    ax.axhline(y=0.0, ls='--', color='k', lw=1.0)
    ax.set_ylim([ylim_min, ylim_max])
    ax.set_xlim([-1, num_topics])
    if show_legend == True:
        ax.legend(ncol=2, loc=1, fontsize=9)
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.set_xticks(range(num_topics))
    ax.set_xticklabels(df_r_sceps_lda['GEP'], rotation=45, ha='right', fontsize=9)

    plt.savefig(out_fnm, bbox_inches='tight', dpi=figres)


# plot aggregated sceps stats at seaad supertype resolution
def plot_regplot_aggregated(df_result, xcol, ycol, title, out_fnm, xlabel='', ylabel='',
    parent_cell_type_col='PARENT_CELL_TYPE_y', show_legend=True, use_sci_annot=True):

    _, ax = plt.subplots(figsize=(6, 5))

    sns.regplot(x=xcol, y=ycol, data=df_result, ax=ax, ci=95, scatter_kws={'s': 0})

    all_class = pd.unique(df_result[parent_cell_type_col])
    for c in all_class:
        df_result_c = df_result[df_result[parent_cell_type_col]==c]
        sns.regplot(x=xcol, y=ycol, data=df_result_c, ax=ax, ci=95,
                    scatter_kws={'color': COMPARTMENT_COLOR[c]},
                    fit_reg=False, label=c.replace('_', ' '))
    
    if show_legend == True:
        ax.legend()
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.axvline(x=0.0, ls='--', linewidth=0.5, color='k')
    ax.axhline(y=0.0, ls='--', linewidth=0.5, color='k')
    ax.set_xlabel(xlabel, fontsize=14)
    ax.set_ylabel(ylabel, fontsize=14)
    ax.set_title(title, fontsize=14)

    if use_sci_annot == True:
        ax.yaxis.set_major_formatter(ScalarFormatter(useMathText=True))
        ax.ticklabel_format(axis='y', style='sci', scilimits=(0,0))
        ax.ticklabel_format(axis='x', style='sci', scilimits=(0,0))

    plt.tight_layout()
    plt.savefig(out_fnm, bbox_inches='tight', dpi=300)


def plot_natri_manualannotl1_cna_aggregated(df_agg_manannot1, title, out_fnm,
    xpos_shift=0.0, ypos_shift_pos=0.00007, ypos_shift_neg=0.0001, legend_loc=1, use_sci_annot=False, labelpad=0,
    show_legend=True, plot_width=10, plot_height=3, use_subclass_order=True, ylabel=""):

    plot_width = 12.5
    plot_height = 3
    _, ax = plt.subplots(figsize=(plot_width, plot_height))
    min_xval = 0
    margin = 0.5
    bar_width = 0.8

    xticks_val = []
    xticks_labels_val = []

    displayed_label = set()

    all_parent_celltype = pd.unique(df_agg_manannot1.sort_values(by=['MEAN_NCORR_SQ'], ascending=False)['PARENT_CELL_TYPE'])

    for pct in all_parent_celltype:

        df_agg_manannot1_pct = df_agg_manannot1[df_agg_manannot1['PARENT_CELL_TYPE']==pct]
        df_agg_manannot1_pct = df_agg_manannot1_pct.sort_values(by=['MEAN_NCORR_SQ'], ascending=False).reset_index(drop=True)

        xval = df_agg_manannot1_pct.index.values + min_xval
        yval = df_agg_manannot1_pct['MEAN_NCORR_SQ'].values
        xticks_val = xticks_val + xval.tolist()
        xticks_labels_val = xticks_labels_val + df_agg_manannot1_pct['CELL_TYPE'].values.tolist()

        # make bar plot
        error_kw = {'elinewidth': 0.5}
        if pct not in displayed_label:
            ax.bar(xval, yval, color=COMPARTMENT_COLOR[pct],
                linewidth=0.0, width=bar_width, label=pct.replace('_', ' '), edgecolor='k',
                error_kw=error_kw, align='center')
        else:
            ax.bar(xval, yval, width=bar_width, edgecolor='k', linewidth=0.0,
                color=COMPARTMENT_COLOR[pct], error_kw=error_kw, align='center')
        displayed_label.add(pct)

        min_xval = min_xval + df_agg_manannot1_pct.shape[0] + margin

        x_vline = ((min_xval-bar_width/2.0) + (min_xval - margin - 1.0 + bar_width/2.0)) / 2.0
        ax.axvline(x=x_vline, ls='--', color='silver', lw=0.5)

    if show_legend == True:
        ax.legend(ncol=6, loc=1, fontsize=12)
    ax.set_xticks(xticks_val)

    ax.set_xticklabels(xticks_labels_val, rotation=45, ha='right', fontsize=9)

    ax.set_ylabel(ylabel, fontsize=14)
    ax.set_title(title, fontsize=14)
    ax.set_xlim([-bar_width, min_xval-margin-bar_width/2.0])
    ylim_low, ylim_up = ax.get_ylim()

    ax.set_ylim([ylim_low-ypos_shift_neg, ylim_up+ypos_shift_neg])
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)

    if use_sci_annot == True:
        ax.yaxis.set_major_formatter(ScalarFormatter(useMathText=True))
        ax.ticklabel_format(axis='y', style='sci', scilimits=(0,0))

    plt.savefig(out_fnm, bbox_inches='tight', dpi=300)


def plot_natri_manualannotl1_sceps_aggregated(df_agg_manannot1, title, out_fnm, col='MEAN_OMEGA_DIFF',
    xpos_shift=0.0, ypos_shift_pos=0.00007, ypos_shift_neg=0.0001, legend_loc=1, use_sci_annot=False, labelpad=0,
    show_legend=True, plot_width=10, plot_height=3, use_subclass_order=True, ylabel="", ylim_up_pad=0):

    plot_width = 12.5
    plot_height = 3
    _, ax = plt.subplots(figsize=(plot_width, plot_height))
    min_xval = 0
    margin = 0.5
    bar_width = 0.8

    xticks_val = []
    xticks_labels_val = []

    displayed_label = set()

    all_parent_celltype = pd.unique(df_agg_manannot1.sort_values(by=[col], ascending=False)['cellCompartment'])

    for pct in all_parent_celltype:

        df_agg_manannot1_pct = df_agg_manannot1[df_agg_manannot1['cellCompartment']==pct]
        df_agg_manannot1_pct = df_agg_manannot1_pct.sort_values(by=[col], ascending=False).reset_index(drop=True)

        xval = df_agg_manannot1_pct.index.values + min_xval
        yval = df_agg_manannot1_pct[col].values
        xticks_val = xticks_val + xval.tolist()
        xticks_labels_val = xticks_labels_val + df_agg_manannot1_pct['CELL_TYPE'].values.tolist()

        # make bar plot
        error_kw = {'elinewidth': 0.5}
        if pct not in displayed_label:
            ax.bar(xval, yval, color=COMPARTMENT_COLOR[pct],
                linewidth=0.0, width=bar_width, label=pct.replace('_', ' '), edgecolor='k',
                error_kw=error_kw, align='center')
        else:
            ax.bar(xval, yval, width=bar_width, edgecolor='k', linewidth=0.0,
                color=COMPARTMENT_COLOR[pct], error_kw=error_kw, align='center')
        displayed_label.add(pct)

        for i in range(df_agg_manannot1_pct.shape[0]):
            xpos = xval[i]
            ypos = yval[i]
            signif_val = df_agg_manannot1_pct.iloc[i]['SIGNIF']
            if signif_val == True:
                if ypos > 0:
                    ax.text(xpos+xpos_shift, ypos+ypos_shift_pos, '\u2605', fontsize=8)
                else:
                    ax.text(xpos+xpos_shift, ypos-ypos_shift_neg, '\u2605', fontsize=8)


        min_xval = min_xval + df_agg_manannot1_pct.shape[0] + margin

        x_vline = ((min_xval-bar_width/2.0) + (min_xval - margin - 1.0 + bar_width/2.0)) / 2.0
        ax.axvline(x=x_vline, ls='--', color='silver', lw=0.5)

    if show_legend == True:
        ax.legend(ncol=6, loc=legend_loc, fontsize=12)
    ax.axhline(y=0.0, ls='--', color='k', lw=0.75)
    ax.set_xticks(xticks_val)

    ax.set_xticklabels(xticks_labels_val, rotation=45, ha='right', fontsize=9)

    ax.set_ylabel(ylabel, fontsize=14)
    ax.set_title(title, fontsize=14)
    ax.set_xlim([-bar_width, min_xval-margin-bar_width/2.0])
    ylim_low, ylim_up = ax.get_ylim()

    ax.set_ylim([ylim_low-ypos_shift_neg, ylim_up+ypos_shift_pos+ylim_up_pad])
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)

    if use_sci_annot == True:
        ax.yaxis.set_major_formatter(ScalarFormatter(useMathText=True))
        ax.ticklabel_format(axis='y', style='sci', scilimits=(0,0))

    plt.savefig(out_fnm, bbox_inches='tight', dpi=300)