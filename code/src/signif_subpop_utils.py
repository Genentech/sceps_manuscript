import pandas as pd
import numpy as np
import scipy
import scipy.stats
from scipy.stats import norm
from scipy.stats import chi2

EPS = 1e-16

class Namespace:
    def __init__(self, **kwargs):
        self.__dict__.update(kwargs)


def add_fdr(df, fdr_thres=0.05, col='SIGNIF_FDR_05'):
    stats_vec = df['WEIGHTED_DIFF'].values
    pval_vec = df['P_Z_WEIGHTED_DIFF'].values
    fdr_vec = scipy.stats.false_discovery_control(pval_vec)

    df.loc[:, col] = ((fdr_vec < fdr_thres) & (stats_vec > 0))

    return df