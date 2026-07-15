import pandas as pd
import numpy as np
import scipy.stats as stats
from scipy.stats import chi2
from scipy.stats import norm

def cochran_q_test(estimated_stats, standard_errors):
    # Calculate weights
    weights = 1 / np.array(standard_errors)**2
    
    # Calculate weighted mean
    weighted_mean = np.sum(weights * estimated_stats) / np.sum(weights)
    
    # Calculate Q statistic
    Q = np.sum(weights * (estimated_stats - weighted_mean)**2)
    
    # Degrees of freedom
    df = len(estimated_stats) - 1
    
    # p-value
    p_value = 1 - chi2.cdf(Q, df)
    
    out_dict = {'Q': [Q], 'df': [df], 'p_value': [p_value]}
    out_df = pd.DataFrame(out_dict)

    return out_df


def cochran_q_test_bootstrap(estimated_stats, standard_errors, n_bootstrap=1000, random_state=0):
    np.random.seed(random_state)
    
    # Calculate weights
    weights = 1 / np.array(standard_errors)**2
    
    # Calculate weighted mean
    weighted_mean = np.sum(weights * estimated_stats) / np.sum(weights)
    
    # Calculate observed Q statistic
    Q_obs = np.sum(weights * (estimated_stats - weighted_mean)**2)
    
    # Bootstrap resampling
    Q_bootstrap = []
    n = len(estimated_stats)
    
    for _ in range(n_bootstrap):
        # Resample with replacement
        indices = np.random.choice(n, n, replace=True)
        resampled_stats = np.array(estimated_stats)[indices]
        resampled_weights = weights[indices]
        
        # Calculate weighted mean for resampled data
        resampled_weighted_mean = np.sum(resampled_weights * resampled_stats) / np.sum(resampled_weights)
        
        # Calculate Q statistic for resampled data
        Q_resampled = np.sum(resampled_weights * (resampled_stats - resampled_weighted_mean)**2)
        Q_bootstrap.append(Q_resampled)
    
    # Calculate p-value
    Q_bootstrap = np.array(Q_bootstrap)
    p_value = np.mean(Q_bootstrap >= Q_obs)
    Q_obs_se = np.std(Q_bootstrap)

    zscore = (Q_obs - (n-1)) / (Q_obs_se + 1e-16)
    p_value = 2 * (1 - norm.cdf(abs(zscore)))

    out_dict = {'Q_obs': [Q_obs], 'p_value': [p_value]}
    out_df = pd.DataFrame(out_dict)

    return out_df

def inverse_normal_transform(values):
    values = np.array(values)
    ranks = stats.rankdata(values, method='average')
    normalized_ranks = (ranks - 0.5) / len(values)
    transformed_values = stats.norm.ppf(normalized_ranks)
    return transformed_values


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