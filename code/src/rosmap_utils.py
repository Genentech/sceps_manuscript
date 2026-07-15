import pandas as pd 
import numpy as np 
import seaborn as sns
import matplotlib.pyplot as plt
from matplotlib.ticker import ScalarFormatter

CELLTYPE_COLOR = dict()
CELLTYPE_COLOR['Excitatory_Neurons'] = '#DB3A34'
CELLTYPE_COLOR['Excitatory Neurons'] = '#DB3A34'
CELLTYPE_COLOR['Inhibitory_Neurons'] = '#F39B6D'
CELLTYPE_COLOR['Inhibitory Neurons'] = '#F39B6D'
CELLTYPE_COLOR['NFOL_MOL'] = '#68A691'
CELLTYPE_COLOR['NFOL/MOL'] = '#68A691'
CELLTYPE_COLOR['OPCs'] = '#77D4B4'
CELLTYPE_COLOR['Astrocyte'] = '#74E8BF'
CELLTYPE_COLOR['Microglia'] = '#2882D8'
CELLTYPE_COLOR['Macrophages'] = '#5AACFA'
CELLTYPE_COLOR['Endothelial'] = 'gray'
CELLTYPE_COLOR['Pericytes'] = '#ADADAD'


def plot_regplot_aggregated(df_result, xcol, ycol, title, out_fnm, xlabel='', ylabel='', show_legend=True):

    _, ax = plt.subplots(figsize=(6, 5))

    sns.regplot(x=xcol, y=ycol, data=df_result, ax=ax, ci=95, scatter_kws={'s': 0})

    all_class = pd.unique(df_result['PARENT_CELL_TYPE_y'])
    for c in all_class:
        df_result_c = df_result[df_result['PARENT_CELL_TYPE_y']==c]
        sns.regplot(x=xcol, y=ycol, data=df_result_c, ax=ax, ci=95,
                    scatter_kws={'color': CELLTYPE_COLOR[c]},
                    fit_reg=False, label=c)
    
    if show_legend == True:
        ax.legend(ncols=2, fontsize=8)
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.set_xlabel(xlabel, fontsize=14)
    ax.set_ylabel(ylabel, fontsize=14)
    ax.set_title(title, fontsize=14)

    plt.tight_layout()
    plt.savefig(out_fnm, bbox_inches='tight', dpi=300)


def plot_rosmap_state_cna_aggregated(df_supertype, title, out_fnm,
    xpos_shift=0.45, ypos_shift_pos=0.00007, ypos_shift_neg=0.0001, legend_loc=1, use_sci_annot=False, labelpad=0,
    show_legend=True, plot_width=10, plot_height=3, ylabel="", ylim_max=0.015):

    _, ax = plt.subplots(figsize=(plot_width, plot_height))
    min_xval = 0
    margin = 0.5
    bar_width = 0.8

    xticks_val = []
    xticks_labels_val = []

    displayed_label = set()

    all_parent_celltype = pd.unique(df_supertype.sort_values(by=['MEAN_NCORR_SQ'], ascending=False)['PARENT_CELL_TYPE'])
    
    ctfmt2orig = dict()
    for ct in all_parent_celltype:
        if ct != 'NFOL_MOL':
            ct_fmt = ct.replace('_', ' ')
        else:
            ct_fmt = ct.replace('_', '/')
        ctfmt2orig[ct_fmt] = ct

    for pct in all_parent_celltype:
        
        pct_fmt = pct.replace(' ', '_').replace('/', '_')
        df_supertype_pct = df_supertype[df_supertype['PARENT_CELL_TYPE']==pct]
        df_supertype_pct = df_supertype_pct.sort_values(by=['MEAN_NCORR_SQ'], ascending=False).reset_index(drop=True)

        xval = df_supertype_pct.index.values + min_xval
        yval = df_supertype_pct['MEAN_NCORR_SQ'].values
        xticks_val.append(np.mean(xval))
        xticks_labels_val.append(pct)

        # make bar plot
        error_kw = {'elinewidth': 0.5}
        if pct not in displayed_label:
            ax.bar(xval, yval, color=CELLTYPE_COLOR[pct],
                linewidth=0.0, width=bar_width, label=pct, edgecolor='k',
                error_kw=error_kw, align='center')
        else:
            ax.bar(xval, yval, width=bar_width, edgecolor='k', linewidth=0.0,
                color=CELLTYPE_COLOR[pct], error_kw=error_kw, align='center')
        displayed_label.add(pct)


        min_xval = min_xval + df_supertype_pct.shape[0] + margin

        x_vline = ((min_xval-bar_width/2.0) + (min_xval - margin - 1.0 + bar_width/2.0)) / 2.0
        ax.axvline(x=x_vline, ls='--', color='silver', lw=0.5)

    if show_legend == True:
        ax.legend(ncol=6, loc=legend_loc, fontsize=9)
    ax.axhline(y=0.0, ls='--', color='k', lw=0.75)
    ax.set_xticks(xticks_val)

    for i in range(len(xticks_labels_val)):
        if xticks_labels_val[i] in ctfmt2orig:
            xticks_labels_val[i] = ctfmt2orig[xticks_labels_val[i]]
    ax.set_xticklabels(xticks_labels_val, rotation=90, ha='center', fontsize=12)

    ax.set_ylabel(ylabel, fontsize=12, labelpad=labelpad)
    ax.set_title(title, fontsize=14)
    ax.set_xlim([-bar_width, min_xval-margin-bar_width/2.0])
    ax.set_ylim([0, ylim_max])
    ax.set_ylim([ax.get_ylim()[0]-ypos_shift_neg, ax.get_ylim()[1]+ypos_shift_pos])
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)

    if use_sci_annot == True:
        ax.yaxis.set_major_formatter(ScalarFormatter(useMathText=True))
        ax.ticklabel_format(axis='y', style='sci', scilimits=(0,0))

    #plt.tight_layout()
    plt.savefig(out_fnm, bbox_inches='tight', dpi=300)


# plot aggregated sceps stats at seaad supertype resolution
def plot_rosmap_state_sceps_aggregated(df_supertype, title, out_fnm,
    xpos_shift=0.45, ypos_shift_pos=0.00007, ypos_shift_neg=0.0001, legend_loc=1, use_sci_annot=False, labelpad=0,
    show_legend=True, plot_width=10, plot_height=3, ylabel="", ylim_max_pad=0.0, column='MEAN_OMEGA_DIFF'):

    _, ax = plt.subplots(figsize=(plot_width, plot_height))
    min_xval = 0
    margin = 0.5
    bar_width = 0.8

    xticks_val = []
    xticks_labels_val = []

    displayed_label = set()

    all_parent_celltype = pd.unique(df_supertype.sort_values(by=[column], ascending=False)['PARENT_CELL_TYPE'])

    ctfmt2orig = dict()
    for ct in all_parent_celltype:
        if ct != 'NFOL_MOL':
            ct_fmt = ct.replace('_', ' ')
        else:
            ct_fmt = ct.replace('_', '/')
        ctfmt2orig[ct_fmt] = ct

    for pct in all_parent_celltype:
        
        df_supertype_pct = df_supertype[df_supertype['PARENT_CELL_TYPE']==pct]
        df_supertype_pct = df_supertype_pct.sort_values(by=[column], ascending=False).reset_index(drop=True)

        xval = df_supertype_pct.index.values + min_xval
        yval = df_supertype_pct[column].values
        yerr = df_supertype_pct['SE_{}'.format(column)].values
        xticks_val.append(np.mean(xval))
        xticks_labels_val.append(pct)

        # make bar plot
        error_kw = {'elinewidth': 0.5}
        if pct not in displayed_label:
            ax.bar(xval, yval, color=CELLTYPE_COLOR[pct],
                linewidth=0.0, width=bar_width, label=pct, edgecolor='k',
                error_kw=error_kw, align='center')
        else:
            ax.bar(xval, yval, width=bar_width, edgecolor='k', linewidth=0.0,
                color=CELLTYPE_COLOR[pct], error_kw=error_kw, align='center')
        displayed_label.add(pct)

        for i in range(df_supertype_pct.shape[0]):
            xpos = xval[i]
            ypos = yval[i]
            signif_val = df_supertype_pct.iloc[i]['SIGNIF_{}'.format(column)]
            if signif_val == True:
                if ypos > 0:
                    ax.text(xpos+xpos_shift, ypos+ypos_shift_pos, '\u2605', fontsize=5)
                else:
                    ax.text(xpos+xpos_shift, ypos-ypos_shift_neg, '\u2605', fontsize=5)

        min_xval = min_xval + df_supertype_pct.shape[0] + margin

        x_vline = ((min_xval-bar_width/2.0) + (min_xval - margin - 1.0 + bar_width/2.0)) / 2.0
        ax.axvline(x=x_vline, ls='--', color='silver', lw=0.5)

    if show_legend == True:
        ax.legend(ncol=5, loc=legend_loc, fontsize=10)
    ax.axhline(y=0.0, ls='--', color='k', lw=0.75)
    ax.set_xticks(xticks_val)

    for i in range(len(xticks_labels_val)):
        if xticks_labels_val[i] in ctfmt2orig:
            xticks_labels_val[i] = ctfmt2orig[xticks_labels_val[i]]
    ax.set_xticklabels(xticks_labels_val, rotation=90, ha='center', fontsize=12)

    ax.set_ylabel(ylabel, fontsize=12, labelpad=labelpad)
    ax.set_title(title, fontsize=14)
    ax.set_xlim([-bar_width, min_xval-margin-bar_width/2.0])
    ax.set_ylim([ax.get_ylim()[0]-ypos_shift_neg, ax.get_ylim()[1]+ypos_shift_pos+ylim_max_pad])
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)

    if use_sci_annot == True:
        ax.yaxis.set_major_formatter(ScalarFormatter(useMathText=True))
        ax.ticklabel_format(axis='y', style='sci', scilimits=(0,0))

    #plt.tight_layout()
    plt.savefig(out_fnm, bbox_inches='tight', dpi=300)



# plot aggregated sceps stats at seaad subclass resolution
def plot_seaad_subclass_cna_aggregated(df_subclass, title, out_fnm,
    xpos_shift=-0.25, ylim_scale=1.32, legend_loc=1, ylim_max=0.6):

    _, ax = plt.subplots(figsize=(10, 3))
    bar_width = 0.8

    xticks_val = []
    xticks_labels_val = []

    displayed_label = set()

    all_parent_celltype = df_subclass['CELL_TYPE'].drop_duplicates().values
    xval = 0.0
    for pct in all_parent_celltype:
        
        pct_fmt = pct.replace(' ', '_').replace('/', '_')
        
        yval = df_subclass[df_subclass['CELL_TYPE']==pct]['MEAN_NCORR_SQ'].values[0]
        yerr = df_subclass[df_subclass['CELL_TYPE']==pct]['SE_MEAN_NCORR_SQ'].values[0]

        cell_type_class = AD_CELL_TYPE_CLASS[pct_fmt][0]
        if cell_type_class not in displayed_label:
            ax.bar(xval, yval, yerr=1.96*yerr, color=AD_CLASS_COLOR[cell_type_class],
                width=bar_width, label=cell_type_class, edgecolor='k',
                error_kw={'elinewidth': 1.0})
        else:
            ax.bar(xval, yval, yerr=1.96*yerr, width=bar_width,
                edgecolor='k', color=AD_CLASS_COLOR[cell_type_class],
                error_kw={'elinewidth': 1.0})
        
        xticks_val.append(xval)
        xticks_labels_val.append(pct)
        displayed_label.add(cell_type_class)

        xval = xval + 1.0

    ax.legend(ncol=3, loc=legend_loc)
    ax.axhline(y=0.0, ls='--', color='k', lw=1.0)
    ax.set_xticks(xticks_val)
    ax.set_xticklabels(xticks_labels_val, rotation=45, ha='right')
    ax.set_ylabel('mean squared CNA \n neighborhood correlation', fontsize=12)
    ax.set_title(title, fontsize=14)
    ax.set_xlim([-bar_width, xticks_val[-1]+bar_width])
    ax.set_ylim([0, ylim_max])
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)

    plt.savefig(out_fnm, bbox_inches='tight', dpi=300)


# plot aggregated sceps stats at seaad supertype resolution
def plot_seaad_supertype_cna_aggregated(df_subclass, df_supertype, title, out_fnm,
    xpos_shift=0.45, ypos_shift_pos=0.00007, ypos_shift_neg=0.0001, legend_loc=1, use_sci_annot=False, labelpad=0,
    show_legend=True, plot_width=10, plot_height=3, use_subclass_order=True, ylabel="", ylim_max=0.65):

    _, ax = plt.subplots(figsize=(plot_width, plot_height))
    min_xval = 0
    margin = 0.5
    bar_width = 0.8

    xticks_val = []
    xticks_labels_val = []

    displayed_label = set()

    if use_subclass_order == True:
        all_parent_celltype = df_subclass['CELL_TYPE'].drop_duplicates().values
    else:
        all_parent_celltype = pd.unique(df_supertype.sort_values(by=['MEAN_NCORR_SQ'], ascending=False)['PARENT_CELL_TYPE'])
    
    ctfmt2orig = dict()
    all_ct_orig = df_subclass['CELL_TYPE'].drop_duplicates().values
    for ct in all_ct_orig:
        ct_fmt = ct.replace(' ', '_').replace('/', '_')
        ctfmt2orig[ct_fmt] = ct

    for pct in all_parent_celltype:
        
        pct_fmt = pct.replace(' ', '_').replace('/', '_')
        df_supertype_pct = df_supertype[df_supertype['PARENT_CELL_TYPE']==pct]
        df_supertype_pct = df_supertype_pct.sort_values(by=['MEAN_NCORR_SQ'], ascending=False).reset_index(drop=True)

        xval = df_supertype_pct.index.values + min_xval
        yval = df_supertype_pct['MEAN_NCORR_SQ'].values
        xticks_val.append(np.mean(xval))
        xticks_labels_val.append(pct)

        # make bar plot
        error_kw = {'elinewidth': 0.5}
        cell_type_class = pd.unique(df_supertype_pct['CLASS'])[0]
        if cell_type_class not in displayed_label:
            ax.bar(xval, yval, color=AD_CLASS_COLOR[cell_type_class],
                linewidth=0.0, width=bar_width, label=cell_type_class, edgecolor='k',
                error_kw=error_kw, align='center')
        else:
            ax.bar(xval, yval, width=bar_width, edgecolor='k', linewidth=0.0,
                color=AD_CLASS_COLOR[cell_type_class], error_kw=error_kw, align='center')
        displayed_label.add(cell_type_class)


        min_xval = min_xval + df_supertype_pct.shape[0] + margin

        x_vline = ((min_xval-bar_width/2.0) + (min_xval - margin - 1.0 + bar_width/2.0)) / 2.0
        ax.axvline(x=x_vline, ls='--', color='silver', lw=0.5)

    if show_legend == True:
        ax.legend(ncol=6, loc=legend_loc, fontsize=12)
    ax.axhline(y=0.0, ls='--', color='k', lw=0.75)
    ax.set_xticks(xticks_val)

    for i in range(len(xticks_labels_val)):
        if xticks_labels_val[i] in ctfmt2orig:
            xticks_labels_val[i] = ctfmt2orig[xticks_labels_val[i]]
    ax.set_xticklabels(xticks_labels_val, rotation=90, ha='center', fontsize=12)

    ax.set_ylabel(ylabel, fontsize=12, labelpad=labelpad)
    ax.set_title(title, fontsize=14)
    ax.set_xlim([-bar_width, min_xval-margin-bar_width/2.0])
    ax.set_ylim([0, ylim_max])
    ax.set_ylim([ax.get_ylim()[0]-ypos_shift_neg, ax.get_ylim()[1]+ypos_shift_pos])
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)

    if use_sci_annot == True:
        ax.yaxis.set_major_formatter(ScalarFormatter(useMathText=True))
        ax.ticklabel_format(axis='y', style='sci', scilimits=(0,0))

    #plt.tight_layout()
    plt.savefig(out_fnm, bbox_inches='tight', dpi=300)
