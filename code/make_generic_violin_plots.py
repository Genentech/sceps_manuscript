import glob, gc, warnings, logging, sys
import pandas as pd
import scanpy as sc
import numpy as np
import matplotlib
import matplotlib.pyplot as plt
import seaborn as sns
import scipy
import scipy.stats
from scipy.stats import norm
import matplotlib.colors as mcolors

warnings.filterwarnings("ignore")
logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')

from src.plot_utils import *

def main():
    
    # get command line arguments
    args = get_command_line_umap_plots()

    # load single-cell data
    adata = sc.read_h5ad(args.adata)
    del adata.X
    gc.collect()
    if ('UMAP' in adata.obsm) and ('X_umap' not in adata.obsm):
        adata.obsm['X_umap'] = adata.obsm['UMAP'].to_numpy()
        del adata.obsm['UMAP']
    if adata.obs.index.name == args.cell_id_col:
        adata.obs[args.cell_id_col] = adata.obs.index
    logging.info('Loaded single-cell data for {} cells and {} genes'.format(adata.shape[0], adata.shape[1]))

    # check if cell id column is already in the obs
    obs = adata.obs.copy()
    if args.cell_id_col not in obs.columns.tolist():
        if obs.index.name is None:
            args.cell_id_col = 'scEPS.index'
            obs['scEPS.index'] = obs.index.copy()
            obs.index.name = 'scEPS.index'
            adata.obs_names = obs.index
            adata.obs_names.name = 'scEPS.index'
        else:
            obs = obs.reset_index()
    adata.obs = obs

    # plot disease
    out_fnm = '{}/umap_{}_{}_{}.png'.format(args.out_dir, args.cell_type_col, 'CaseControl', args.outcome)
    title = args.outcome
    #plot_umap_disease(adata, args.cell_type_col, args.outcome_col, title, out_fnm)

    # load sceps data
    df_sceps = pd.read_table(args.sceps_out)
    logging.info('Loaded scEPS results for {} cells'.format(df_sceps.shape[0]))

    # subset adata to cells in df sceps
    adata = adata[adata.obs[args.cell_id_col].isin(df_sceps['CELL'])]
    logging.info('After intersection {} cells remain'.format(adata.shape[0]))
    gc.collect()
    
    # merge adata obs with df sceps
    adata.obs.rename(columns={args.cell_id_col: 'CELL'}, inplace=True)
    adata.obs = adata.obs.merge(df_sceps, on='CELL')
    logging.info('Merged scEPS results with AnnData obs')

    # plot sceps stats continuous scores
    for estimand in ESTIMAND_COLS:
        for prefix in ['', 'Z_']:
            col = '{}{}'.format(prefix, estimand)
            logging.info('Plotting violin for {}'.format(col))
            title = '{} \n {}'.format(args.title_prefix, col)
            out_fnm = '{}/violin_{}_{}_{}.png'.format(args.out_dir, args.cell_type_col, col, args.outcome)
            plot_sceps_violin(args, adata, col, title, out_fnm)
            gc.collect()


if __name__ == '__main__':
    main()
