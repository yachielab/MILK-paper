import os
import gzip
import random
import re
import pickle
import ast

import scanpy as sc
import numpy as np
import pandas as pd
import random
import itertools

import seaborn as sns
import matplotlib.pyplot as plt
import matplotlib
from matplotlib import gridspec
from glob import glob
from tqdm import tqdm
from Bio import Phylo
from Bio.Phylo.BaseTree import Tree,Clade
import collections
from collections import defaultdict, deque, Counter
import scipy as sp
from scipy.stats import pearsonr
import subprocess
from datetime import datetime

import utils

from argparse import ArgumentParser

def parse_arguments():
    parser = ArgumentParser(description="")
    parser.add_argument('-s','--spc_path',type=str,required=True,help="")
    parser.add_argument('-c','--cct_path',type=str,required=True,help="")
    parser.add_argument('-p','--cctspc_dir',type=str,required=True,help="")
    parser.add_argument('-l','--cctspc_list_path',type=str,required=True,help="")
    parser.add_argument('-o','--output_dir',type=str,required=True,help="")
    parser.add_argument('-r','--rel',type=float,required=True,help="")
    return parser.parse_args()

def process_files(dir_path):
    case_dfs = []
    shuf_dfs = []

    for file_path in sorted(glob(dir_path)):
        df = pd.read_csv(file_path, compression='gzip')
        if 'shuffle_seed' in file_path:
            shuf_dfs.append(df)
        else:
            case_dfs.append(df)

    case_df = pd.concat(case_dfs, axis=0).reset_index(drop=True)
    shuf_df = pd.concat(shuf_dfs, axis=0).reset_index(drop=True)
    
    avg_shuf_df = shuf_df[['clade_name', 'level', 'clade_purity', 'clade_rel_proportion']]\
        .groupby(['clade_name', 'level']).mean().reset_index()\
        .rename(columns={'clade_purity':'shuffled_clade_purity', 'clade_rel_proportion':'shuffled_clade_rel_proportion'})

    merged_df = pd.merge(case_df, avg_shuf_df, on=['clade_name','level'])
    merged_df['norm_clade_purity']=merged_df['clade_purity']/merged_df['shuffled_clade_purity']
    merged_df['norm_clade_rel_proportion']=merged_df['clade_rel_proportion']/merged_df['shuffled_clade_rel_proportion']

    return merged_df

def remove_nas(df):
    df = df.replace([np.inf, -np.inf], np.nan)
    df = df.dropna(subset=['clade_size', 'norm_clade_purity'])
    return df

def compute_wavg_clade_size(cctspc, rel_thresh, mode, cctspc_df, merged_spc_df, merged_cct_df):
    cct = cctspc.split('_')[0]
    spc = '_'.join(cctspc.split('_')[1:])
    
    spc_df = merged_spc_df[merged_spc_df['level']==spc].copy()
    cct_df = merged_cct_df[merged_cct_df['level']==cct].copy()

    high_rel_clades = []
    match mode:
        case 'species':
            high_rel_clades = list(spc_df[spc_df['clade_rel_proportion']>=rel_thresh].clade_name)
        case 'coarse_cell_type':
            high_rel_clades = list(cct_df[cct_df['clade_rel_proportion']>=rel_thresh].clade_name)
        case 'coarse_cell_type_species':
            high_rel_clades = list(cctspc_df[cctspc_df['clade_rel_proportion']>=rel_thresh].clade_name)
        case _:
            print('invalid mode provided', flush=True)

    spc_subset = spc_df[spc_df['clade_name'].isin(high_rel_clades)]
    cct_subset = cct_df[cct_df['clade_name'].isin(high_rel_clades)]
    cctspc_subset = cctspc_df[cctspc_df['clade_name'].isin(high_rel_clades)]
    
    spc_subset = remove_nas(spc_subset)
    cct_subset = remove_nas(cct_subset)
    cctspc_subset = remove_nas(cctspc_subset)
    
    spc_weighted_clade_size = (spc_subset['clade_size']*spc_subset['clade_purity']).sum()/spc_subset['clade_purity'].sum()
    cct_weighted_clade_size = (cct_subset['clade_size']*cct_subset['clade_purity']).sum()/cct_subset['clade_purity'].sum()
    cctspc_weighted_clade_size = (cctspc_subset['clade_size']*cctspc_subset['clade_purity']).sum()/cctspc_subset['clade_purity'].sum()

    return spc_weighted_clade_size, cct_weighted_clade_size, cctspc_weighted_clade_size

def compute_norm_wavg_clade_size(cctspc, rel_thresh, mode, cctspc_df, merged_spc_df, merged_cct_df):
    cct = cctspc.split('_')[0]
    spc = '_'.join(cctspc.split('_')[1:])
    
    spc_df = merged_spc_df[merged_spc_df['level']==spc].copy()
    cct_df = merged_cct_df[merged_cct_df['level']==cct].copy()

    high_rel_clades = []
    match mode:
        case 'species':
            high_rel_clades = list(spc_df[spc_df['clade_rel_proportion']>=rel_thresh].clade_name)
        case 'coarse_cell_type':
            high_rel_clades = list(cct_df[cct_df['clade_rel_proportion']>=rel_thresh].clade_name)
        case 'coarse_cell_type_species':
            high_rel_clades = list(cctspc_df[cctspc_df['clade_rel_proportion']>=rel_thresh].clade_name)
        case _:
            print('invalid mode provided', flush=True)

    spc_subset = spc_df[spc_df['clade_name'].isin(high_rel_clades)]
    cct_subset = cct_df[cct_df['clade_name'].isin(high_rel_clades)]
    cctspc_subset = cctspc_df[cctspc_df['clade_name'].isin(high_rel_clades)]
    
    spc_subset = remove_nas(spc_subset)
    cct_subset = remove_nas(cct_subset)
    cctspc_subset = remove_nas(cctspc_subset)
    
    spc_weighted_clade_size = (spc_subset['clade_size']*spc_subset['norm_clade_purity']).sum()/spc_subset['norm_clade_purity'].sum()
    cct_weighted_clade_size = (cct_subset['clade_size']*cct_subset['norm_clade_purity']).sum()/cct_subset['norm_clade_purity'].sum()
    cctspc_weighted_clade_size = (cctspc_subset['clade_size']*cctspc_subset['norm_clade_purity']).sum()/cctspc_subset['norm_clade_purity'].sum()

    return spc_weighted_clade_size, cct_weighted_clade_size, cctspc_weighted_clade_size


def compute_results_purity_by_cladesize():
    args = parse_arguments()

    spc_path = args.spc_path
    cct_path = args.cct_path
    cctspc_dir = args.cctspc_dir
    cctspc_list_path = args.cctspc_list_path
    rel = args.rel
    output_dir = args.output_dir

    merged_spc_df = pd.read_csv(spc_path, compression='gzip')
    merged_cct_df = pd.read_csv(cct_path, compression='gzip')

    cctspc_list = pd.read_csv(cctspc_list_path, header=None, compression='gzip')[0].tolist()

    #output path
    output_path = os.path.join(output_dir, os.path.basename(cctspc_list_path).replace('.observed_coarse_cell_type_mapped_species_pairs', f'.relative_proportion_{str(round(rel, 2))}'))
    print(f'Output path: {output_path}', flush=True)
    print(f'Relative proportion threshold: {rel}', flush=True)

    results = []

    print(f'{datetime.now()}', flush=True)

    for cctspc in tqdm(cctspc_list):
        cctspc_path = cctspc_dir + f'*{cctspc.replace(' ', '_').replace('/', ',')}*.relative_proportion_sweep.*csv.gz'
        cctspc_df = process_files(cctspc_path)

        (spc_swavg, cct_swavg, cctspc_swavg) = compute_wavg_clade_size(cctspc, rel, 'species',cctspc_df, merged_spc_df, merged_cct_df)
        (spc_cwavg, cct_cwavg, cctspc_cwavg) = compute_wavg_clade_size(cctspc, rel, 'coarse_cell_type', cctspc_df, merged_spc_df, merged_cct_df)
        (spc_cswavg, cct_cswavg, cctspc_cswavg) = compute_wavg_clade_size(cctspc, rel, 'coarse_cell_type_species', cctspc_df, merged_spc_df, merged_cct_df)

        results.append({'relative_proportion': rel,
                        'cct': cctspc.split('_')[0],
                        'spc':'_'.join(cctspc.split('_')[1:]),
                        'spc_swavg': spc_swavg,
                        'cct_swavg': cct_swavg,
                        'cctspc_swavg': cctspc_swavg,
                        'spc_cwavg': spc_cwavg,
                        'cct_cwavg': cct_cwavg,
                        'cctspc_cwavg': cctspc_cwavg,
                        'spc_cswavg': spc_cswavg,
                        'cct_cswavg': cct_cswavg,
                        'cctspc_cswavg': cctspc_cswavg
                       })

    results_df = pd.DataFrame(results)
    
    results_df.to_csv(output_path, index=False, compression='gzip')
    print(f'Saved results to {output_path}.', flush=True)

if __name__ == "__main__":
    compute_results_purity_by_cladesize()
