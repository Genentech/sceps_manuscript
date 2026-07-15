import argparse
import pandas as pd
import numpy as np
import string, os

def main():

    args = get_command_line()
    
    alphabet = list(string.ascii_lowercase)

    sceps_out = dict()
    for i, nm in enumerate(args.names):
        sceps_out[nm] = pd.read_table(args.sceps_summary[i])

    if os.path.exists(args.out):
        writer = pd.ExcelWriter(args.out, engine='openpyxl', mode='a', if_sheet_exists='replace')
    else:
        writer = pd.ExcelWriter(args.out, engine='xlsxwriter')
    
    for i, nm in enumerate(args.names):
        df_formatted = format_table(sceps_out[nm])
        df_formatted.to_excel(writer, sheet_name='{}) {}'.format(alphabet[i], nm),
                              index=False)
    
    writer.close()


def format_table(df):

    df_ = df.sort_values(by=['MEAN_WEIGHTED_DIFF'], ascending=False).reset_index(drop=True)

    col_order = ['PARENT_CELLTYPE', 'CELL_TYPE']
    col_order = col_order + ['MEAN_WEIGHTED_DIFF', 'SE_MEAN_WEIGHTED_DIFF', 'P_Z_MEAN_WEIGHTED_DIFF']
    col_order = col_order + ['MEAN_WEIGHTED_SIGMA_GWAS', 'SE_MEAN_WEIGHTED_SIGMA_GWAS', 'P_Z_MEAN_WEIGHTED_SIGMA_GWAS']
    col_order = col_order + ['MEAN_WEIGHTED_SIGMA_CONTROL', 'SE_MEAN_WEIGHTED_SIGMA_CONTROL', 'P_Z_MEAN_WEIGHTED_SIGMA_CONTROL']
    col_order = col_order + ['MEAN_WEIGHTED_SIGMA_REST', 'SE_MEAN_WEIGHTED_SIGMA_REST', 'P_Z_MEAN_WEIGHTED_SIGMA_REST']
    col_order = col_order + ['MEAN_WEIGHTED_SIGMA_OVERALL', 'SE_MEAN_WEIGHTED_SIGMA_OVERALL', 'P_Z_MEAN_WEIGHTED_SIGMA_OVERALL']
    col_order = col_order + ['MEAN_NEIGHBORHOOD_SIZE', 'MEAN_NUM_DONOR', 'MEAN_NUM_GENE_GWAS', 'MEAN_NUM_GENE_CONTROL',
                             'MEAN_NUM_GENE_REST', 'MEAN_MEAN_VAR_GWAS', 'MEAN_MEAN_VAR_CONTROL', 'MEAN_MEAN_VAR_ALL']

    df_ = df_[col_order]
    col_map = dict()
    col_map['MEAN_WEIGHTED_DIFF'] = 'mean d'
    col_map['SE_MEAN_WEIGHTED_DIFF'] = 's.e.(mean d)'
    col_map['P_Z_MEAN_WEIGHTED_DIFF'] = 'p(mean d)'

    omegasq = '\u03C9\u00B2'

    col_map['MEAN_WEIGHTED_SIGMA_GWAS'] = 'mean {}_gwas'.format(omegasq)
    col_map['SE_MEAN_WEIGHTED_SIGMA_GWAS'] = 's.e.({})'.format('mean {}_gwas'.format(omegasq))
    col_map['P_Z_MEAN_WEIGHTED_SIGMA_GWAS'] = 'p({})'.format('mean {}_gwas'.format(omegasq))

    col_map['MEAN_WEIGHTED_SIGMA_CONTROL'] = 'mean {}_control'.format(omegasq)
    col_map['SE_MEAN_WEIGHTED_SIGMA_CONTROL'] = 's.e.({})'.format('mean {}_control'.format(omegasq))
    col_map['P_Z_MEAN_WEIGHTED_SIGMA_CONTROL'] = 'p({})'.format('mean {}_control'.format(omegasq))

    col_map['MEAN_WEIGHTED_SIGMA_REST'] = 'mean {}_rest'.format(omegasq)
    col_map['SE_MEAN_WEIGHTED_SIGMA_REST'] = 's.e.({})'.format('mean {}_rest'.format(omegasq))
    col_map['P_Z_MEAN_WEIGHTED_SIGMA_REST'] = 'p({})'.format('mean {}_rest'.format(omegasq))

    col_map['MEAN_WEIGHTED_SIGMA_OVERALL'] = 'mean {}_overall'.format(omegasq)
    col_map['SE_MEAN_WEIGHTED_SIGMA_OVERALL'] = 's.e.({})'.format('mean {}_overall'.format(omegasq))
    col_map['P_Z_MEAN_WEIGHTED_SIGMA_OVERALL'] = 'p({})'.format('mean {}_overall'.format(omegasq))

    col_map['MEAN_NEIGHBORHOOD_SIZE'] = 'mean neighborhood size'
    col_map['MEAN_NUM_DONOR'] = 'mean no. donor'
    col_map['MEAN_NUM_GENE_GWAS'] = 'mean no. GWAS genes'
    col_map['MEAN_NUM_GENE_CONTROL'] = 'mean no. control genes'
    col_map['MEAN_NUM_GENE_REST'] = 'mean no. rest of genes'
    col_map['MEAN_MEAN_VAR_GWAS'] = 'mean var(GWAS genes)'
    col_map['MEAN_MEAN_VAR_CONTROL'] = 'mean var(control genes)'
    col_map['MEAN_MEAN_VAR_ALL'] = 'mean var(all genes)'

    df_.rename(columns=col_map, inplace=True)

    return df_



def get_command_line():
 
    # Create the parser
    parser = argparse.ArgumentParser(description="Summarize the results")

    # Add the arguments
    parser.add_argument('--sceps-summary', type=str, required=False, nargs='+',
                        help='scEPS cell-type level summary output')

    parser.add_argument('--names', type=str, required=False, nargs='+',
                        help='Names for the scEPS cell-type level summary output')

    parser.add_argument('--out', type=str, required=False,
                        help='Output file names')

    # Execute the parse_args() method
    args = parser.parse_args()
    
    return args


if __name__ == '__main__':
    main()


