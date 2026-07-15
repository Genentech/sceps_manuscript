import pandas as pd 
import numpy as np 
import seaborn as sns
import matplotlib.pyplot as plt

AD_CELL_TYPE_CLASS = dict()
AD_CELL_TYPE_CLASS['Sst'] = ['Inhibitory neuron']
AD_CELL_TYPE_CLASS['Endothelial'] = ['Other']
AD_CELL_TYPE_CLASS['L4_IT'] = ['Excitatory neuron']
AD_CELL_TYPE_CLASS['L2_3_IT'] = ['Excitatory neuron']
AD_CELL_TYPE_CLASS['Oligodendrocyte'] = ['Glia']
AD_CELL_TYPE_CLASS['OPC'] = ['Glia']
AD_CELL_TYPE_CLASS['VLMC'] = ['Other']
AD_CELL_TYPE_CLASS['L6_IT_Car3'] = ['Excitatory neuron']
AD_CELL_TYPE_CLASS['L5_IT'] = ['Excitatory neuron']
AD_CELL_TYPE_CLASS['L6_CT'] = ['Excitatory neuron']
AD_CELL_TYPE_CLASS['Lamp5'] = ['Inhibitory neuron']
AD_CELL_TYPE_CLASS['Pax6'] = ['Other neuron']
AD_CELL_TYPE_CLASS['L6_IT'] = ['Excitatory neuron']
AD_CELL_TYPE_CLASS['L5_6_NP'] = ['Excitatory neuron']
AD_CELL_TYPE_CLASS['Sst_Chodl'] = ['Inhibitory neuron']
AD_CELL_TYPE_CLASS['Sncg'] = ['Other neuron']
AD_CELL_TYPE_CLASS['Microglia-PVM'] = ['Microglia-PVM']
AD_CELL_TYPE_CLASS['L5_ET'] = ['Excitatory neuron']
AD_CELL_TYPE_CLASS['L6b'] = ['Excitatory neuron']
AD_CELL_TYPE_CLASS['Lamp5_Lhx6'] = ['Inhibitory neuron']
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
AD_CLASS_COLOR['Other'] = 'gray'

# plot aggregated sceps stats at seaad subclass resolution
def plot_seaad_subclass_sceps_aggregated(df_subclass, title, out_fnm,
    xpos_shift=-0.25, ylim_scale=1.32, legend_loc=1):

    _, ax = plt.subplots(figsize=(8, 3))
    bar_width = 0.8

    xticks_val = []
    xticks_labels_val = []

    displayed_label = set()

    all_parent_celltype = df_subclass['CELL_TYPE'].drop_duplicates().values
    xval = 0.0
    for pct in all_parent_celltype:
        
        pct_fmt = pct.replace(' ', '_').replace('/', '_')
        
        yval = df_subclass[df_subclass['CELL_TYPE']==pct]['MEAN_OMEGA_DIFF'].values[0]
        yerr_val = df_subclass[df_subclass['CELL_TYPE']==pct]['SE_MEAN_OMEGA_DIFF'].values[0]
        signif_val = df_subclass[df_subclass['CELL_TYPE']==pct]['SIGNIF'].values[0]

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
            ax.text(xval+xpos_shift, ax.get_ylim()[0]*ylim_scale, '\u2605', color='r', fontsize=8)

    ax.legend(ncol=2, loc=legend_loc)
    ax.axhline(y=0.0, ls='--', color='k', lw=1.0)
    ax.set_xticks(xticks_val)
    ax.set_xticklabels(xticks_labels_val, rotation=45, ha='right')
    ax.set_ylabel(r'average $d$', fontsize=12)
    ax.set_title(title, fontsize=14)
    ax.set_xlim([-bar_width, xticks_val[-1]+bar_width])
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)

    plt.savefig(out_fnm, bbox_inches='tight', dpi=300)


# plot aggregated sceps stats at seaad supertype resolution
def plot_seaad_supertype_sceps_aggregated(df_subclass, df_supertype, title, out_fnm,
    xpos_shift=0.45, ypos_shift=-0.0001, legend_loc=1):

    _, ax = plt.subplots(figsize=(10, 3))
    min_xval = 0
    margin = 0.5
    bar_width = 0.8

    xticks_val = []
    xticks_labels_val = []

    displayed_label = set()

    all_parent_celltype = df_subclass['CELL_TYPE'].drop_duplicates().values
    for pct in all_parent_celltype:
        
        pct_fmt = pct.replace(' ', '_').replace('/', '_')
        df_supertype_pct = df_supertype[df_supertype['PARENT_CELLTYPE']==pct_fmt]
        df_supertype_pct = df_supertype_pct.sort_values(by=['MEAN_OMEGA_DIFF'], ascending=False).reset_index(drop=True)

        xval = df_supertype_pct.index.values + min_xval
        yval = df_supertype_pct['MEAN_OMEGA_DIFF'].values
        xticks_val.append(np.mean(xval))
        xticks_labels_val.append(pct)

        cell_type_class = pd.unique(df_supertype_pct['CLASS'])[0]
        
        if cell_type_class not in displayed_label:
            ax.bar(xval, yval, color=AD_CLASS_COLOR[cell_type_class], linewidth=0.0,
                width=bar_width, label=cell_type_class, edgecolor='k')
        else:
            ax.bar(xval, yval, width=bar_width, edgecolor='k', linewidth=0.0,
                color=AD_CLASS_COLOR[cell_type_class])
        displayed_label.add(cell_type_class)

        for i in range(df_supertype_pct.shape[0]):
            xpos = xval[i]
            ypos = yval[i]
            signif_val = df_supertype_pct.iloc[i]['SIGNIF']
            if signif_val == True:
                if ypos > 0:
                    ax.text(xpos+xpos_shift, ypos, '*', fontsize=6)
                else:
                    ax.text(xpos+xpos_shift, ypos+ypos_shift, '*', fontsize=6)

        min_xval = min_xval + df_supertype_pct.shape[0] + margin

        x_vline = ((min_xval-bar_width/2.0) + (min_xval - margin - 1.0 + bar_width/2.0)) / 2.0
        ax.axvline(x=x_vline, ls='--', color='silver', lw=0.5)

    ax.legend(ncol=3, loc=legend_loc, fontsize=8)
    ax.axhline(y=0.0, ls='--', color='k', lw=0.75)
    ax.set_xticks(xticks_val)
    ax.set_xticklabels(xticks_labels_val, rotation=90, ha='center', fontsize=8)
    ax.set_ylabel(r'average $d$', fontsize=12)
    ax.set_title(title, fontsize=14)
    ax.set_xlim([-bar_width, min_xval-margin-bar_width/2.0])
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)

    plt.savefig(out_fnm, bbox_inches='tight', dpi=300)