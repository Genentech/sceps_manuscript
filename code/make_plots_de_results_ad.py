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

sys.path.insert(0, '/path/to/sceps_software')

from sceps import select_top_genes

CELLTYPE_LIST = '/path/to/project_data/sceps/analysis/021_seaad_ad_combat_cognitivestatus/experiments.txt'
AD_MAGMA_OUT = '/path/to/project_data/data/alzheimer/gwas_genes/Bellenguez2022.magma.tsv'
DE_OUT_FMT = '/path/to/project_data/sceps/analysis/032_seaad_de/out/SEAAD_DE.{}.de.txt'

class Namespace:
    def __init__(self, **kwargs):
        self.__dict__.update(kwargs)

def main():
    
    df_celltype = pd.read_table(CELLTYPE_LIST, header=None)
    df_celltype.columns = ['CELL_TYPE']

    df_magma = pd.read_table(AD_MAGMA_OUT, delim_whitespace=True)
    df_magma.columns = ['gene_ids', 'sceps.SCORE']

    args = Namespace(auto_gene_selection=True, gene_id_col='gene_ids')
    df_top_genes = select_top_genes(args, df_magma)
    df_rest_genes = df_magma[~df_magma['gene_ids'].isin(df_top_genes)]['gene_ids']

    for ct in df_celltype['CELL_TYPE']:
        df_de = pd.read_table(DE_OUT_FMT.format(ct))
        
        df_de_top = df_de[df_de['gene_ids'].isin(df_top_genes)]
        df_de_top.loc[:,'LogFC_sq'] = np.square(df_de_top['LogFC'])

        df_de_rest = df_de[df_de['gene_ids'].isin(df_rest_genes)]
        df_de_rest.loc[:,'LogFC_sq'] = np.square(df_de_rest['LogFC'])

        print(ct, np.mean(df_de_top['LogFC_sq']))


if __name__ == '__main__':
    main()
