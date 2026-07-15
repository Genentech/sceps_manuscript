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
    args = get_command_line_bar_plots()

    # make summarized bar plots
    df_aggregated = pd.read_table(args.sceps_summary)
    for col in ESTIMAND_COLS:
        title = '{} MEAN_{}'.format(args.title_prefix, col)
        out_fnm = '{}/errorbar_{}_MEAN_{}_{}.png'.format(args.out_dir, args.cell_type_col, col, args.outcome)
        plot_aggregate_sceps_bar(args, df_aggregated, 'MEAN_{}'.format(col), title, out_fnm, width=args.width)


if __name__ == '__main__':
    main()
