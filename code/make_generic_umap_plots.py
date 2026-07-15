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
import scanpy.external as sce

warnings.filterwarnings("ignore")
logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')

from src.plot_utils import *

def main():
    
    # get command line arguments
    args = get_command_line_umap_plots()

    # load the outcome data
    df_outcome = None
    if args.outcome_file != '':
        df_outcome = pd.read_table(args.outcome_file)

    # load single-cell data
    adata = sc.read_h5ad(args.adata)
    
    if ('UMAP' in adata.obsm) and ('X_umap' not in adata.obsm):
        adata.obsm['X_umap'] = adata.obsm['UMAP'].to_numpy()
        del adata.obsm['UMAP']
        del adata.X
        gc.collect()
    elif ('UMAP' not in adata.obsm) and ('X_umap' not in adata.obsm):
        sc.pp.filter_cells(adata, min_genes=200)
        sc.pp.filter_genes(adata, min_cells=3)
        sc.pp.normalize_total(adata, target_sum=1e4)
        sc.pp.log1p(adata)
        sc.pp.highly_variable_genes(adata, min_mean=0.0125, max_mean=3, min_disp=0.5)
        adata = adata[:, adata.var.highly_variable]
        sc.pp.scale(adata, max_value=10)
        sc.tl.pca(adata)
        sce.pp.harmony_integrate(adata, args.batch_key)
        sc.pp.neighbors(adata, use_rep='X_pca_harmony')
        sc.tl.umap(adata)
        del adata.X
        gc.collect()
    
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

    # update adata.obs with outcome
    if df_outcome is not None:
        adata_donor_id = pd.unique(adata.obs[args.donor_id_col])
        df_outcome = df_outcome[df_outcome[args.donor_id_col].isin(adata_donor_id)].reset_index(drop=True)
        assert adata_donor_id.shape[0] == df_outcome.shape[0]
        adata.obs = adata.obs.reset_index().merge(df_outcome, \
                                                  on=[args.donor_id_col], \
                                                  how="left")

    # plot disease
    out_fnm = '{}/umap_{}_{}_{}.png'.format(args.out_dir, args.cell_type_col, 'CaseControl', args.outcome)
    title = args.outcome
    plot_umap_disease(adata, args.cell_type_col, args.outcome_col, title, out_fnm)

    # load sceps data
    df_sceps = pd.read_table(args.sceps_out)
    logging.info('Loaded scEPS results for {} cells'.format(df_sceps.shape[0]))

    # add fdr to scpes
    add_fdr(df_sceps, apply_control_factor=args.apply_control_factor)
    logging.info('Added FDR to scEPS results')

    # add fwer to sceps
    add_fwer(df_sceps, apply_control_factor=args.apply_control_factor)
    logging.info('Added FWER to scEPS results')

    #logging.info('Saving significance testing results')
    #out_fnm = '{}/scpes_{}_signif_test.txt.gz'.format(args.out_dir, args.outcome)
    #df_sceps.to_csv(out_fnm, sep='\t', index=False)
    #sys.exit()

    # subset adata to cells in df sceps
    adata = adata[adata.obs[args.cell_id_col].isin(df_sceps['CELL'])]
    logging.info('After intersection {} cells remain'.format(adata.shape[0]))
    gc.collect()
    
    # merge adata obs with df sceps
    adata.obs.rename(columns={args.cell_id_col: 'CELL'}, inplace=True)
    adata.obs = adata.obs.merge(df_sceps, on='CELL')
    logging.info('Merged scEPS results with AnnData obs')
    
    # subset to focal cell type
    if args.focal_cell_type != '':
        adata = adata[adata.obs[args.cell_type_col]==args.focal_cell_type]
        sc.pp.neighbors(adata, use_rep='X_scVI')
        sc.tl.umap(adata)

    # plot sceps stats signif results
    for estimand in ESTIMAND_COLS:
        prefix = 'FDR_SIGNIF_Z_'
        col = '{}{}'.format(prefix, estimand)
        logging.info('Plotting UMAP for {}'.format(col))
        title = '{} \n {}'.format(args.title_prefix, col)
        out_fnm = '{}/umap_{}_{}_{}.png'.format(args.out_dir, args.cell_type_col, col, args.outcome)
        pos_only = True
        if estimand == 'COEF_PROP_CELL':
            pos_only = False
        plot_sceps_umap_binary(adata, args.cell_type_col, col, title, out_fnm, pos_only=pos_only)
        gc.collect()

    # plot sceps stats continuous scores
    for estimand in ESTIMAND_COLS:
        for prefix in ['', 'Z_']:
            col = '{}{}'.format(prefix, estimand)
            logging.info('Plotting UMAP for {}'.format(col))
            title = '{} \n {}'.format(args.title_prefix, col)
            out_fnm = '{}/umap_{}_{}_{}.png'.format(args.out_dir, args.cell_type_col, col, args.outcome)
            plot_sceps_umap_continuous(args, adata, col, title, out_fnm)
            gc.collect()

    # plot sceps stats signif results
    for estimand in ESTIMAND_COLS:
        prefix = 'FWER_SIGNIF_Z_'
        col = '{}{}'.format(prefix, estimand)
        logging.info('Plotting UMAP for {}'.format(col))
        title = '{} \n {}'.format(args.title_prefix, col)
        out_fnm = '{}/umap_{}_{}_{}.png'.format(args.out_dir, args.cell_type_col, col, args.outcome)
        pos_only = True
        if estimand == 'COEF_PROP_CELL':
            pos_only = False
        plot_sceps_umap_binary(adata, args.cell_type_col, col, title, out_fnm, pos_only=pos_only)
        gc.collect()




if __name__ == '__main__':
    main()
