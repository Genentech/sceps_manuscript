import pandas as pd 
import numpy as np 
import seaborn as sns
import matplotlib.pyplot as plt
from matplotlib.ticker import ScalarFormatter

AD_CELL_TYPE_CLASS = dict()
AD_CELL_TYPE_CLASS['Sst'] = ['Inhibitory neuron']
AD_CELL_TYPE_CLASS['Endothelial'] = ['Vasculature']
AD_CELL_TYPE_CLASS['L4_IT'] = ['Excitatory neuron']
AD_CELL_TYPE_CLASS['L4 IT'] = ['Excitatory neuron']
AD_CELL_TYPE_CLASS['L2_3_IT'] = ['Excitatory neuron']
AD_CELL_TYPE_CLASS['L2/3 IT'] = ['Excitatory neuron']
AD_CELL_TYPE_CLASS['Oligodendrocyte'] = ['Glia']
AD_CELL_TYPE_CLASS['OPC'] = ['Glia']
AD_CELL_TYPE_CLASS['VLMC'] = ['Vasculature']
AD_CELL_TYPE_CLASS['L6_IT_Car3'] = ['Excitatory neuron']
AD_CELL_TYPE_CLASS['L6 IT Car3'] = ['Excitatory neuron']
AD_CELL_TYPE_CLASS['L5_IT'] = ['Excitatory neuron']
AD_CELL_TYPE_CLASS['L5 IT'] = ['Excitatory neuron']
AD_CELL_TYPE_CLASS['L6_CT'] = ['Excitatory neuron']
AD_CELL_TYPE_CLASS['L6 CT'] = ['Excitatory neuron']
AD_CELL_TYPE_CLASS['Lamp5'] = ['Inhibitory neuron']
AD_CELL_TYPE_CLASS['Pax6'] = ['Inhibitory neuron']
AD_CELL_TYPE_CLASS['L6_IT'] = ['Excitatory neuron']
AD_CELL_TYPE_CLASS['L6 IT'] = ['Excitatory neuron']
AD_CELL_TYPE_CLASS['L5_6_NP'] = ['Excitatory neuron']
AD_CELL_TYPE_CLASS['L5/6 NP'] = ['Excitatory neuron']
AD_CELL_TYPE_CLASS['Sst_Chodl'] = ['Inhibitory neuron']
AD_CELL_TYPE_CLASS['Sst Chodl'] = ['Inhibitory neuron']
AD_CELL_TYPE_CLASS['Sncg'] = ['Inhibitory neuron']
AD_CELL_TYPE_CLASS['Microglia-PVM'] = ['Microglia-PVM']
AD_CELL_TYPE_CLASS['L5_ET'] = ['Excitatory neuron']
AD_CELL_TYPE_CLASS['L5 ET'] = ['Excitatory neuron']
AD_CELL_TYPE_CLASS['L6b'] = ['Excitatory neuron']
AD_CELL_TYPE_CLASS['Lamp5_Lhx6'] = ['Inhibitory neuron']
AD_CELL_TYPE_CLASS['Lamp5 Lhx6'] = ['Inhibitory neuron']
AD_CELL_TYPE_CLASS['Vip'] = ['Inhibitory neuron']
AD_CELL_TYPE_CLASS['Astrocyte'] = ['Glia']
AD_CELL_TYPE_CLASS['Pvalb'] = ['Inhibitory neuron']
AD_CELL_TYPE_CLASS['Chandelier'] = ['Inhibitory neuron']

AD_CLASS_COLOR = dict()
AD_CLASS_COLOR['Excitatory neuron'] = '#DB3A34'
AD_CLASS_COLOR['Inhibitory neuron'] = '#F39B6D'
AD_CLASS_COLOR['Other neuron'] = '#FFC857'
AD_CLASS_COLOR['Glia'] = '#68A691'
AD_CLASS_COLOR['Microglia-PVM'] = '#2882D8'
AD_CLASS_COLOR['Vasculature'] = '#CA5CDD'

LDA_THEME_COLOR = dict()
LDA_THEME_COLOR['Neuronal and Synaptic Processes'] = '#D98880'
LDA_THEME_COLOR['Metabolic and Biosynthetic Processes'] = '#82E0AA'
LDA_THEME_COLOR['Developmental and Morphogenesis Processes'] = '#85C1E9'
LDA_THEME_COLOR['Immune and Inflammatory Responses'] = '#D7BDE2'
LDA_THEME_COLOR['Structural and Matrix Organization'] = '#F7DC6F'

ESTIMAND2SYM = dict()
ESTIMAND2SYM['OMEGA_DIFF'] = r'$d$'
ESTIMAND2SYM['OMEGA_GWAS'] = r'$\omega^2_{gwas}$'
ESTIMAND2SYM['OMEGA_CONTROL'] = r'$\omega^2_{ctrl}$'
ESTIMAND2SYM['OMEGA_OVERALL'] = r'$\omega^2_{overall}$'



def plot_seaad_lda_vs_sceps(df_r_sceps_lda, title, out_fnm, estimand='OMEGA_DIFF',
    fig_width=8, fig_height=2, xpos_shift = -0.25, ypos_shift_pos=0.01, ypos_shift_neg=-0.015,
    show_legend=True, ylim_min=-0.075, ylim_max=0.125, figres=200):
    
    displayed_label = set()
    _, ax = plt.subplots(figsize=(fig_width,fig_height))
    num_topics = df_r_sceps_lda.shape[0]
    for i in range(num_topics):     
        xval, yval, label = i, df_r_sceps_lda.iloc[i]['R_{}'.format(estimand)], df_r_sceps_lda.iloc[i]['Theme/Category']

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

    ax.set_xlabel('')
    ax.set_ylabel('R('+ESTIMAND2SYM[estimand]+', GEP usage)', fontsize=11)
    ax.set_title(title, fontsize=14)
    ax.axhline(y=0.0, ls='--', color='k', lw=1.0)
    ax.set_ylim([ylim_min, ylim_max])
    ax.set_xlim([-1, num_topics])
    if show_legend == True:
        ax.legend(ncol=3, loc=1, fontsize=9)
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.set_xticks(range(num_topics))
    ax.set_xticklabels(df_r_sceps_lda['GEP'], rotation=45, ha='right', fontsize=9)

    plt.savefig(out_fnm, bbox_inches='tight', dpi=figres)


# plot aggregated sceps stats at seaad subclass resolution
def plot_seaad_subclass_sceps_aggregated(df_subclass, title, out_fnm,
    xpos_shift=-0.25, ylim_scale=1.32, ylim_pad=0.0, legend_loc=1, ylabel=r'aggregated $d$',
    column='MEAN_OMEGA_DIFF', figres=300):

    _, ax = plt.subplots(figsize=(8, 3))
    bar_width = 0.8

    xticks_val = []
    xticks_labels_val = []

    displayed_label = set()

    all_parent_celltype = df_subclass['CELL_TYPE'].drop_duplicates().values
    xval = 0.0
    for pct in all_parent_celltype:
        
        pct_fmt = pct.replace(' ', '_').replace('/', '_')
        
        yval = df_subclass[df_subclass['CELL_TYPE']==pct][column].values[0]
        yerr_val = df_subclass[df_subclass['CELL_TYPE']==pct]['SE_{}'.format(column)].values[0]
        signif_val = df_subclass[df_subclass['CELL_TYPE']==pct]['SIGNIF'].values[0]
        num_cell = df_subclass[df_subclass['CELL_TYPE']==pct]['SIGNIF'].values[0]

        cell_type_class = AD_CELL_TYPE_CLASS[pct_fmt][0]
        if cell_type_class not in displayed_label:
            ax.bar(xval, yval, yerr=1.96*yerr_val, color=AD_CLASS_COLOR[cell_type_class],
                width=bar_width, label=cell_type_class, edgecolor='k',
                error_kw={'elinewidth': 1.0})
        else:
            ax.bar(xval, yval, yerr=1.96*yerr_val, width=bar_width,
                edgecolor='k', color=AD_CLASS_COLOR[cell_type_class],
                error_kw={'elinewidth': 1.0})
        
        xticks_val.append(xval)
        xticks_labels_val.append(pct)
        displayed_label.add(cell_type_class)

        xval = xval + 1.0

    for i in range(df_subclass.shape[0]):
        xval = xticks_val[i]
        signif_val = df_subclass.iloc[i]['SIGNIF']
        if signif_val == True:
            ax.text(xval+xpos_shift, ax.get_ylim()[0]*ylim_scale+ylim_pad, '\u2605', color='r', fontsize=8)

    ax.legend(ncol=2, loc=legend_loc)
    ax.axhline(y=0.0, ls='--', color='k', lw=1.0)
    ax.set_xticks(xticks_val)
    ax.set_xticklabels(xticks_labels_val, rotation=45, ha='right')
    ax.set_ylabel(ylabel, fontsize=12)
    ax.set_title(title, fontsize=14)
    ax.set_xlim([-bar_width, xticks_val[-1]+bar_width])
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)

    plt.savefig(out_fnm, bbox_inches='tight', dpi=figres)


# plot aggregated sceps stats at seaad supertype resolution
def plot_seaad_supertype_sceps_aggregated(df_subclass, df_supertype, title, out_fnm,
    xpos_shift=0.45, ypos_shift_pos=0.00007, ypos_shift_neg=0.0001, legend_loc=1, use_sci_annot=False, labelpad=0,
    show_legend=True, plot_width=10, plot_height=3, use_subclass_order=True, ylabel="", ylim_max_pad=0.0,
    column='MEAN_OMEGA_DIFF', figres=300):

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
        all_parent_celltype = pd.unique(df_supertype.sort_values(by=[column], ascending=False)['PARENT_CELL_TYPE'])

    ctfmt2orig = dict()
    all_ct_orig = df_subclass['CELL_TYPE'].drop_duplicates().values
    for ct in all_ct_orig:
        ct_fmt = ct.replace(' ', '_').replace('/', '_')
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
        cell_type_class = pd.unique(df_supertype_pct['CLASS'])[0]
        if cell_type_class not in displayed_label:
            ax.bar(xval, yval, color=AD_CLASS_COLOR[cell_type_class],
                linewidth=0.0, width=bar_width, label=cell_type_class, edgecolor='k',
                error_kw=error_kw, align='center')
        else:
            ax.bar(xval, yval, width=bar_width, edgecolor='k', linewidth=0.0,
                color=AD_CLASS_COLOR[cell_type_class], error_kw=error_kw, align='center')
        displayed_label.add(cell_type_class)

        for i in range(df_supertype_pct.shape[0]):
            xpos = xval[i]
            ypos = yval[i]
            signif_val = df_supertype_pct.iloc[i]['SIGNIF']
            if signif_val == True:
                if ypos > 0:
                    ax.text(xpos+xpos_shift, ypos+ypos_shift_pos, '\u2605', fontsize=5)
                else:
                    ax.text(xpos+xpos_shift, ypos-ypos_shift_neg, '\u2605', fontsize=5)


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
    ax.set_xticklabels(xticks_labels_val, rotation=45, ha='right', fontsize=10)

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
    plt.savefig(out_fnm, bbox_inches='tight', dpi=figres)


def plot_gsea_out(df_gsea, title, ax, xshift=-1.2, legend_loc=2, fdr_thres=0.05):

    sns.scatterplot(data=df_gsea, x="NES", y="Term", hue="Gene %", size=r'$-$log$_{10}$ FDR',
                    sizes=(20, 100), legend='brief', ax=ax)
    ax.set_ylabel('')

    ax.tick_params(axis='y', labelsize=12, pad=7)
    xlim_low, xlim_hi = ax.get_xlim()
    rng = xlim_hi - xlim_low
    ax.set_xlim([xlim_low-rng/15, xlim_hi+rng/15])
    ax.set_title(title)

    xlim_low, xlim_hi = ax.get_xlim()
    for i in range(df_gsea.shape[0]):
        if df_gsea.iloc[i]['FDR q-val'] < fdr_thres:
            xpos = xlim_low + xshift
            ax.text(xpos, i+0.125, '\u2605', color='r', fontsize=8)

    ax.legend(loc=legend_loc, fontsize=8)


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
def plot_seaad_supertype_de_aggregated(df_supertype, title, out_fnm,
    xpos_shift=0.45, ypos_shift_pos=0.00007, ypos_shift_neg=0.0001, legend_loc=1, use_sci_annot=False, labelpad=0,
    show_legend=True, plot_width=10, plot_height=3, use_subclass_order=True, ylabel="", ylim_max=2.5):

    _, ax = plt.subplots(figsize=(plot_width, plot_height))
    min_xval = 0
    margin = 0.5
    bar_width = 0.8

    xticks_val = []
    xticks_labels_val = []

    displayed_label = set()

    all_parent_celltype = pd.unique(df_supertype.sort_values(by=['ENRICHMENT'], ascending=False)['PARENT_CELL_TYPE'])
    
    ctfmt2orig = dict()
    all_ct_orig = df_supertype['PARENT_CELL_TYPE'].drop_duplicates().values
    for ct in all_ct_orig:
        ct_fmt = ct.replace(' ', '_').replace('/', '_')
        ctfmt2orig[ct_fmt] = ct

    for pct in all_parent_celltype:
        
        pct_fmt = pct.replace(' ', '_').replace('/', '_')
        df_supertype_pct = df_supertype[df_supertype['PARENT_CELL_TYPE']==pct]
        df_supertype_pct = df_supertype_pct.sort_values(by=['ENRICHMENT'], ascending=False).reset_index(drop=True)

        xval = df_supertype_pct.index.values + min_xval
        yval = df_supertype_pct['ENRICHMENT'].values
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
    ax.set_ylim([0.5, 2.0])
    ax.set_ylim([ax.get_ylim()[0]-ypos_shift_neg, ax.get_ylim()[1]+ypos_shift_pos])
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)

    if use_sci_annot == True:
        ax.yaxis.set_major_formatter(ScalarFormatter(useMathText=True))
        ax.ticklabel_format(axis='y', style='sci', scilimits=(0,0))

    #plt.tight_layout()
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


# plot aggregated sceps stats at seaad supertype resolution
def plot_regplot_aggregated(df_result, xcol, ycol, title, out_fnm, xlabel='', ylabel='',
    show_legend=True, use_sci_annot=True, same_xy_lim=False):

    _, ax = plt.subplots(figsize=(6, 5))

    sns.regplot(x=xcol, y=ycol, data=df_result, ax=ax, ci=95, scatter_kws={'s': 0})

    all_class = pd.unique(df_result['CLASS'])
    for c in all_class:
        df_result_c = df_result[df_result['CLASS']==c]
        sns.regplot(x=xcol, y=ycol, data=df_result_c, ax=ax, ci=95,
                    scatter_kws={'color': AD_CLASS_COLOR[c]},
                    fit_reg=False, label=c)
    
    if show_legend == True:
        ax.legend()
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.axvline(x=0.0, ls='--', linewidth=0.5, color='k')
    ax.axhline(y=0.0, ls='--', linewidth=0.5, color='k')
    ax.set_xlabel(xlabel, fontsize=14)
    ax.set_ylabel(ylabel, fontsize=14)
    ax.set_title(title, fontsize=14)

    if same_xy_lim == True:
        xy_lim_min = min(ax.get_xlim()[0], ax.get_ylim()[0])
        xy_lim_max = max(ax.get_xlim()[1], ax.get_ylim()[1])
        ax.set_xlim((xy_lim_min, xy_lim_max))
        ax.set_ylim((xy_lim_min, xy_lim_max))

    if use_sci_annot == True:
        ax.yaxis.set_major_formatter(ScalarFormatter(useMathText=True))
        ax.ticklabel_format(axis='y', style='sci', scilimits=(0,0))
        ax.ticklabel_format(axis='x', style='sci', scilimits=(0,0))

    plt.tight_layout()
    plt.savefig(out_fnm, bbox_inches='tight', dpi=300)


# plot aggregated sceps stats at seaad supertype resolution
def plot_sceps_aggregated_pseudobulk(df_supertype, title, out_fnm,
    xpos_shift=0.45, ypos_shift_pos=0.00007, ypos_shift_neg=0.0001, legend_loc=1, use_sci_annot=False, labelpad=0,
    show_legend=True, plot_width=10, plot_height=3, ylabel="", ylim_max_pad=0.0, column='OMEGA_DIFF'):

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
        cell_type_class = AD_CELL_TYPE_CLASS[pct][0]
        error_kw = {'elinewidth': 0.5}
        if cell_type_class not in displayed_label:
            ax.bar(xval, yval, color=AD_CLASS_COLOR[cell_type_class],
                linewidth=0.0, width=bar_width, label=cell_type_class, edgecolor='k',
                error_kw=error_kw, align='center')
        else:
            ax.bar(xval, yval, width=bar_width, edgecolor='k', linewidth=0.0,
                color=AD_CLASS_COLOR[cell_type_class], error_kw=error_kw, align='center')
        displayed_label.add(cell_type_class)

        for i in range(df_supertype_pct.shape[0]):
            xpos = xval[i]
            ypos = yval[i]
            signif_val = df_supertype_pct.iloc[i]['SIGNIF_{}'.format(column)]
            if signif_val == True:
                if ypos > 0:
                    ax.text(xpos+xpos_shift, ypos+ypos_shift_pos, '\u2605', fontsize=7)
                else:
                    ax.text(xpos+xpos_shift, ypos-ypos_shift_neg, '\u2605', fontsize=7)

        min_xval = min_xval + df_supertype_pct.shape[0] + margin

        x_vline = ((min_xval-bar_width/2.0) + (min_xval - margin - 1.0 + bar_width/2.0)) / 2.0
        ax.axvline(x=x_vline, ls='--', color='silver', lw=0.5)

    if show_legend == True:
        ax.legend(ncol=5, loc=legend_loc, fontsize=12)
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