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


def calculate_mean_stats(vec, nbs=1000):

    all_mean = []
    for i in range(nbs + 1):
        if i == 0:
            vec_ = vec.copy()
        else:
            vec_ = np.random.choice(vec, size=vec.shape[0], replace=True)
        all_mean.append(np.mean(vec_))

    all_mean = np.array(all_mean)
    mean_stats = all_mean[0]
    se = np.std(all_mean[1:])

    return mean_stats, se


def corr(x, y, nbs=1000):

    r = np.corrcoef(x,y)[0,1]
    all_r_bs = []
    vec_size = x.shape[0]
    all_idx = np.array(range(vec_size))
    for i in range(nbs):
        idx = np.random.choice(all_idx, size=vec_size)
        r_bs = np.corrcoef(x[idx], y[idx])[0,1]
        all_r_bs.append(r_bs)
    se = np.std(all_r_bs)
    z = r / (se + 1e-16)
    p = norm.sf(np.fabs(z))*2

    return r, p, se



def calculate_chisq_enrichment_in_gwas_mean_matched(df_de_orig, nbs=1000, min_ngene_gwas=100):

    # initialize the output
    out = dict()

    ngene_gwas = df_de_orig.loc[df_de_orig['GWAS']==True, 'gene_ids'].shape[0]
    if ngene_gwas < min_ngene_gwas:
        return None

    ngene_tot = df_de_orig.shape[0]
    out['NGENE_GWAS'] = [ngene_gwas]
    out['NGENE_TOT'] = [ngene_tot]

    all_enrichment = []
    for i in range(nbs + 1):

        # bootstrap over the genes
        if i == 0:
            df_de = df_de_orig
        else:
            df_de = df_de_orig.sample(n=ngene_tot, replace=True)

        gwas_genes = df_de.loc[df_de['GWAS']==True, 'gene_ids']
        ctrl_genes = next_control_genes(df_de, gwas_genes, nbins=10)
        if ctrl_genes is None:
            return None

        df_de_gwas = df_de[df_de['gene_ids'].isin(gwas_genes)]
        df_de_ctrl = df_de[df_de['gene_ids'].isin(ctrl_genes)]
        agg_stat_gwas = np.mean(np.square(df_de_gwas['STAT']))
        agg_stat_ctrl = np.mean(np.square(df_de_ctrl['STAT']))

        all_enrichment.append(agg_stat_gwas/agg_stat_ctrl)

    # calculate test stats
    all_enrichment = np.array(all_enrichment)
    enrichment = all_enrichment[0]
    se = np.std(all_enrichment[1:])
    zsc = (enrichment - 1.0) / (se + EPS)
    pval = norm.sf(np.fabs(zsc))*2

    # record the results
    out['ENRICHMENT'] = [enrichment]
    out['SE'] = [se]
    out['P'] = [pval]

    # convert out to data frame
    df_out = pd.DataFrame(out)

    return df_out


def next_control_genes(adata_var, target, nbins=10):
    """
    Select mean matched control genes
    """

    out_mean = pd.qcut(adata_var['AveExpr'].values, nbins, duplicates='drop')
    adata_var['bin_mean'] = out_mean.astype(str)
    adata_var['bin_std'] = ''

    adata_var['bin'] = adata_var['bin_mean'] + ' | ' + adata_var['bin_std']

    # count occurance of top genes in each bin
    adata_var_top = adata_var[adata_var['gene_ids'].isin(target)].copy()
    adata_var['weight'] = 0.0
    top_cnt = adata_var_top['bin'].value_counts()
    for idx, cnt in enumerate(top_cnt):

        gene_idx = adata_var['bin']==top_cnt.index[idx]
        adata_var.loc[gene_idx,'weight'] = cnt

        adata_var = adata_var[~adata_var['gene_ids'].isin(target)]
        adata_var = adata_var.reset_index(drop=True)

    if np.sum(adata_var['weight']) == 0:
        return None

    # sample control genes according to the weights
    controls = adata_var.sample(n=target.shape[0], weights=adata_var['weight'])
    return controls['gene_ids']


def calculate_chisq_enrichment_in_gwas(df_de_orig, gwas_genes, nbs=1000):

    # initialize the output
    out = dict()
    df_de_orig['CHISQ'] = np.square(df_de_orig['t'])

    ngene_gwas = df_de_orig[df_de_orig['gene_ids'].isin(gwas_genes)].shape[0]
    ngene_tot = df_de_orig.shape[0]
    out['NGENE_GWAS'] = [ngene_gwas]
    out['NGENE_TOT'] = [ngene_tot]

    all_enrichment = []
    for i in range(nbs + 1):

        # bootstrap over the genes
        if i == 0:
            df_de = df_de_orig
        else:
            df_de = df_de_orig.sample(n=ngene_tot, replace=True)

        df_de_gwas = df_de[df_de['gene_ids'].isin(gwas_genes)]
        mean_chisq_gwas = np.mean(np.square(df_de_gwas['t']))
        mean_chisq_overall = np.mean(np.square(df_de_orig['t']))

        all_enrichment.append(mean_chisq_gwas / (mean_chisq_overall + EPS))

    # calculate test stats
    all_enrichment = np.array(all_enrichment)
    enrichment = all_enrichment[0]
    se = np.std(all_enrichment[1:])
    zsc = (enrichment - 1.0) / (se + EPS)
    pval = norm.sf(np.fabs(zsc))*2

    # record the results
    out['ENRICHMENT'] = [enrichment]
    out['SE'] = [se]
    out['P'] = [pval]

    # convert out to data frame
    df_out = pd.DataFrame(out)

    return df_out


def calculate_signif_deg_enrichment_in_gwas(df_de_orig, gwas_genes, nbs=1000, fdr_thres=0.05):

    # initialize the output
    out = dict()

    ngene_gwas = df_de_orig[df_de_orig['gene_ids'].isin(gwas_genes)].shape[0]
    ngene_tot = df_de_orig.shape[0]
    out['NGENE_GWAS'] = [ngene_gwas]
    out['NGENE_TOT'] = [ngene_tot]

    all_enrichment = []
    for i in range(nbs + 1):

        # bootstrap over the genes
        if i == 0:
            df_de = df_de_orig
        else:
            df_de = df_de_orig.sample(n=ngene_tot, replace=True)

        df_de_gwas = df_de[df_de['gene_ids'].isin(gwas_genes)]
        prop_signif_gwas = np.sum(df_de_gwas['FDR']<fdr_thres) / (ngene_gwas + EPS)
        prop_signif_overall = np.sum(df_de['FDR']<fdr_thres) / (ngene_tot + EPS)

        # record the initial result
        if i == 0:
            out['PROP_SIGNIF_GWAS'] = [prop_signif_gwas]
            out['PROP_SIGNIF_OVERALL'] = [prop_signif_overall]

        all_enrichment.append(prop_signif_gwas / (prop_signif_overall + EPS))

    # calculate test stats
    all_enrichment = np.array(all_enrichment)
    enrichment = all_enrichment[0]
    se = np.std(all_enrichment[1:])
    zsc = (enrichment - 1.0) / (se + EPS)
    pval = norm.sf(np.fabs(zsc))*2

    # record the results
    out['ENRICHMENT'] = [enrichment]
    out['SE'] = [se]
    out['P'] = [pval]

    # convert out to data frame
    df_out = pd.DataFrame(out)

    return df_out