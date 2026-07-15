import pandas as pd
import scanpy as sc
import numpy as np
import matplotlib
import matplotlib.pyplot as plt
import seaborn as sns
import warnings
import scipy
import scipy.stats
import matplotlib.colors as mcolors
import glob, gc, argparse
from scipy.stats import norm
warnings.filterwarnings("ignore")


EPS = 1e-16
ESTIMAND_COLS = ['COEF_PROP_CELL', 'OMEGA_DIFF', 'OMEGA_GWAS', \
                 'OMEGA_CONTROL', 'OMEGA_REST', 'OMEGA_OVERALL']


def add_fdr(df_sceps, apply_control_factor=False):

    for col in ESTIMAND_COLS:
        p_col = 'P_Z_{}'.format(col)
        z_col = 'Z_{}'.format(col)

        if apply_control_factor == True:
            chi2 = np.square(df_sceps[z_col])
            factor = np.fmax(np.median(chi2) / 0.47, 1.0)
            df_sceps[p_col] = (1.0 - scipy.stats.chi2.cdf(chi2 / factor, 1))*2.0
            df_sceps[p_col] = np.fmin(df_sceps[p_col], 1.0-EPS)
            df_sceps[p_col] = np.fmax(df_sceps[p_col], EPS)

        fdr = scipy.stats.false_discovery_control(df_sceps[p_col])
        fdr_col = 'FDR_Z_{}'.format(col)
        df_sceps.loc[:, fdr_col] = fdr

        fdr_signif_col = 'FDR_SIGNIF_Z_{}'.format(col)
        signif = ((fdr < 0.05) & (df_sceps[col].values > 0))
        df_sceps.loc[:, fdr_signif_col] = signif.astype(str)


def add_fwer(df_sceps, apply_control_factor=False):

    for col in ESTIMAND_COLS:
        p_col = 'P_Z_{}'.format(col)
        z_col = 'Z_{}'.format(col)

        if apply_control_factor == True:
            chi2 = np.square(df_sceps[z_col])
            factor = np.fmax(np.median(chi2) / 0.47, 1.0)
            df_sceps[p_col] = (1.0 - scipy.stats.chi2.cdf(chi2 / factor, 1))*2.0
            df_sceps[p_col] = np.fmin(df_sceps[p_col], 1.0-EPS)
            df_sceps[p_col] = np.fmax(df_sceps[p_col], EPS)

        fwer = np.fmax(df_sceps[p_col], EPS) * df_sceps.shape[0]
        fwer_col = 'FWER_Z_{}'.format(col)
        df_sceps.loc[:, fwer_col] = fwer

        fwer_signif_col = 'FWER_SIGNIF_Z_{}'.format(col)
        df_sceps.loc[:, fwer_signif_col] = (fwer < 0.05).astype(str)


def inverse_normal(vec):
    """
    Inverse normal transform
    """

    vec_ = pd.Series(vec)
    nentry = float(vec_.shape[0])
    percentile = vec_.rank() / (nentry+1.0)
    return norm.ppf(percentile)


class MidpointNormalize(mcolors.Normalize):
    def __init__(self, vmin=None, vmax=None, midpoint=None, clip=False):
        self.midpoint = midpoint
        mcolors.Normalize.__init__(self, vmin, vmax, clip)

    def __call__(self, value, clip=None):
        v_ext = np.max( [ np.abs(self.vmin), np.abs(self.vmax) ] )
        x, y = [-v_ext, self.midpoint, v_ext], [0, 0.5, 1]
        return np.ma.masked_array(np.interp(value, x, y))


def plot_umap_disease(adata, celltype_col, outcome, title, out_fnm):

    # plot cell type labels
    ax = sc.pl.umap(adata, color=celltype_col, legend_loc='on data',
                legend_fontoutline=2, show=False, size=0, legend_fontsize='x-small')
    
    # plot disease status
    all_outcome = pd.unique(adata.obs[outcome])
    if all_outcome.shape[0] == 2:
        sc.pl.umap(adata, color=[outcome], size=0.5, ax=ax, palette={all_outcome[0]: 'blue', all_outcome[1]: 'red'},
            add_outline=False, show=False, outline_color=('gray', 'white'))
    else:
        sc.pl.umap(adata, color=[outcome], size=0.5, ax=ax,
            add_outline=False, show=False, outline_color=('gray', 'white'))

    # add title
    ax.set_title(title)

    # save figure
    plt.savefig(out_fnm, bbox_inches='tight', dpi=300)



def plot_sceps_umap_binary(adata, celltype_col, stats_col, title, out_fnm, pos_only=False):

    # plot cell type label
    ax = sc.pl.umap(adata, color=celltype_col, legend_loc='on data',
                    legend_fontoutline=2, show=False, size=0, legend_fontsize='x-small')
    
    non_signif_size = 2
    signif_size = 20.0

    #palette = {'False': 'gray', 'True': 'red'}

    estimandd_col = ''
    if stats_col.startswith('FDR'):
        estimand_col = stats_col.replace('FDR_SIGNIF_Z_','')
    else:
        estimand_col = stats_col.replace('FWER_SIGNIF_Z_','')

    if pos_only == False:
        sc.pl.umap(adata[adata.obs[stats_col]=='False'], color=stats_col, size=non_signif_size, ax=ax,
            add_outline=False, show=False, outline_color=('gray', 'white'), alpha=0.5, legend_loc=None,
            palette={'False': 'gray'})
        sc.pl.umap(adata[adata.obs[stats_col]=='True'], color=stats_col, size=signif_size, ax=ax,
            add_outline=False, show=False, outline_color=('gray', 'white'), palette={'True': 'red'},
            legend_loc=None)
    else:
        sc.pl.umap(adata[(adata.obs[stats_col]=='False') | (adata.obs[estimand_col] < 0)],
            color=stats_col, size=non_signif_size, ax=ax, add_outline=False, show=False,
            outline_color=('gray', 'white'), alpha=0.5, legend_loc=None, palette={'False': 'gray', 'True': 'gray'})
        sc.pl.umap(adata[(adata.obs[stats_col]=='True') & (adata.obs[estimand_col] > 0)],
            color=stats_col, size=signif_size, ax=ax, add_outline=False, show=False, outline_color=('gray', 'white'),
            palette={'True': 'red'}, legend_loc=None)
    
    # set title
    ax.set_title(title)

    # save figure
    plt.savefig(out_fnm, bbox_inches='tight', dpi=300)

    return ax


def plot_sceps_umap_continuous(args, adata, stats_col, title, out_fnm, plot_dot_size=0.5):

    # plot cell type labels
    ax = sc.pl.umap(adata, color=args.cell_type_col, legend_loc='on data',
                    legend_fontoutline=2, show=False, size=0, legend_fontsize='x-small')

    # plot the stats
    dot_size = plot_dot_size
    if stats_col == 'COEF_PROP_CELL':
        dot_size = 0.05

    sc.pl.umap(adata, color=[stats_col], size=dot_size, ax=ax, color_map='seismic',
        add_outline=True, show=False, outline_color=('gray', 'white'),
        norm=MidpointNormalize(midpoint=0))
    
    # add title
    ax.set_title(title)

    # save the figure
    plt.savefig(out_fnm, bbox_inches='tight', dpi=300)

    return ax


def plot_sceps_violin(args, adata, stats_col, title, out_fnm):

    group_means = adata.obs.groupby(args.cell_type_col)[stats_col].mean()
    sorted_groups = group_means.sort_values(ascending=False).index.tolist()

    fig, ax = plt.subplots(figsize=(10, 4))

    # plot cell type labels
    sc.pl.violin(adata, order=sorted_groups, keys=stats_col, groupby=args.cell_type_col,
        show=False, size=0.1, cmap='RdBu_r', ax=ax)
    ax.axhline(y=0.0, ls='--', color='k')

    # add title and labels
    ax.set_title(title)
    ax.set_xticklabels(labels=ax.get_xticklabels(), rotation=45, ha='right')

    # save the figure
    plt.savefig(out_fnm, bbox_inches='tight', dpi=300)



def plot_aggregate_sceps_bar(args, df, stats_col, title, out_fnm, width=8):

    # sort the data frame
    df = df.sort_values(by=[stats_col], ascending=False)

    # make the error bar plot
    fig, ax = plt.subplots(figsize=(width,4))
    ncell_type = df.shape[0]
    xvals = np.array(range(ncell_type))
    ax.errorbar(xvals, df[stats_col], yerr=1.96*df['SE_'+stats_col], color='C0', fmt='o')

    # set x labels
    ax.axhline(y=0.0, ls='--', color='k')
    ax.set_xticks(xvals)
    ax.set_xticklabels(labels=df['CELL_TYPE'], rotation=args.rotation, ha='right', fontdict={'fontsize':args.font_size})
    ax.set_xlim((-0.5, df.shape[0]-0.5))
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    
    # add title
    ax.set_ylabel('scEPS statistics {}'.format(stats_col), fontsize=10)
    ax.set_title(title, fontsize=12)

    plt.savefig(out_fnm, bbox_inches='tight', dpi=300)


def get_command_line_umap_plots():
 
    # Create the parser
    parser = argparse.ArgumentParser(description="make generic figures for sceps analysis")

    # Add the arguments
    parser.add_argument('--adata', type=str, required=False,
                        help='scRNA-seq data')

    parser.add_argument('--sceps-out', type=str, required=False,
                        help='sceps output')

    parser.add_argument('--vmin', type=float, required=False,
                        help='sceps output')

    parser.add_argument('--vmax', type=float, required=False,
                        help='sceps output')

    parser.add_argument('--cell-id-col', type=str, required=False,
                        help='sceps output')

    parser.add_argument('--title-prefix', type=str, required=False,
                        help='sceps output')

    parser.add_argument('--cell-type-col', type=str, required=False,
                        help='sceps output')

    parser.add_argument('--focal-cell-type', type=str, required=False, default='',
                        help='sceps output')

    parser.add_argument('--outcome', type=str, required=False,
                        help='sceps output')

    parser.add_argument('--outcome-file', type=str, required=False, default='',
                        help='A file that contains the outcome')

    parser.add_argument('--donor-id-col', type=str, required=False, default='',
                        help='A file that contains the outcome')

    parser.add_argument('--outcome-col', type=str, required=False,
                        help='sceps output')

    parser.add_argument('--batch-key', type=str, required=False, help='batch key')

    parser.add_argument('--apply-control-factor', required=False, default=False, action='store_true',
                        help='Shrink chi2 stats')

    parser.add_argument('--out-dir', type=str, required=False,
                        help='Output file name')

    # Execute the parse_args() method
    args = parser.parse_args()
    
    return args


def get_command_line_bar_plots():
 
    # Create the parser
    parser = argparse.ArgumentParser(description="make generic figures for sceps analysis")

    # Add the arguments
    parser.add_argument('--sceps-summary', type=str, required=False,
                        help='scRNA-seq data')

    parser.add_argument('--outcome', type=str, required=False,
                        help='sceps output')

    parser.add_argument('--title-prefix', type=str, required=False,
                        help='sceps output')

    parser.add_argument('--cell-type-col', type=str, required=False,
                        help='sceps output')

    parser.add_argument('--width', type=float, required=False, default=14,
                        help='sceps output')

    parser.add_argument('--rotation', type=float, required=False, default=45,
                        help='sceps output')

    parser.add_argument('--font-size', type=float, required=False, default=12,
                        help='sceps output')

    parser.add_argument('--out-dir', type=str, required=False,
                        help='Output file name')

    # Execute the parse_args() method
    args = parser.parse_args()
    
    return args