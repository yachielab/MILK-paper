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

from tqdm import tqdm
from Bio import Phylo
from Bio.Phylo.BaseTree import Tree,Clade
from collections import defaultdict, deque, Counter
from datetime import datetime

import utils

from argparse import ArgumentParser

def parse_arguments():
    parser = ArgumentParser(description="")
    parser.add_argument('-t','--tree_path',type=str,required=True,help="")
    parser.add_argument('-d','--dict_path',type=str,required=True,help="")
    parser.add_argument('-a','--adata_path',type=str,required=True,help="")
    parser.add_argument('-m','--mode',type=str,required=True,help="")
    parser.add_argument('-c','--cell_label',type=str,required=True,help="")
    parser.add_argument('-o','--output_dir',type=str,required=True,help="")
    parser.add_argument('-s','--shuffle',type=int,required=True,help="Indicate whether or not to shuffle tip metadata. Set to 0 for case, non-zero positive integer will be used as shuffle seed.")
    return parser.parse_args()

def compute_purity_by_cladesize():
    args = parse_arguments()

    tree_path = args.tree_path
    dict_path = args.dict_path
    adata_path = args.adata_path
    mode = args.mode
    cell_label = args.cell_label
    output_dir = args.output_dir
    shuffle = args.shuffle

    print(f'Mode: {mode}', flush=True)
    print(f'Cell label: {cell_label}', flush=True)

    #check whether case or shuffle should be computed
    if shuffle==0:
        shuffle=False
        print(f'Computing case values.', flush=True)
    else:
        shuffle_seed=shuffle
        shuffle=True
        print(f'Computing shuffle values with seed: {shuffle_seed}.', flush=True)

    #read tree object
    file_label = os.path.basename(tree_path).replace('.tree.pkl', '')
    with open(tree_path, 'rb') as file:
        tree = pickle.load(file)
    print(f'Read tree object from: {tree_path}', flush=True)

    #output path
    if shuffle:
        output_path = os.path.join(output_dir, f'{file_label}.{cell_label}.relative_proportion_sweep.shuffle_seed_{shuffle_seed}.csv.gz'.replace(' ', '_').replace('/', ','))
    else:
        output_path = os.path.join(output_dir, f'{file_label}.{cell_label}.relative_proportion_sweep.csv.gz'.replace(' ', '_').replace('/', ','))
    print(f'Output path: {output_path}', flush=True)

    #read tree clade dictionary
    with open(dict_path, 'rb') as file:
        clade_dict = pickle.load(file)
    print(f'Read tree clade dictionary from: {dict_path}', flush=True)
    
    #read mapped adata
    mapped_adata = sc.read_h5ad(adata_path)
    print(f'Read adata from: {adata_path}', flush=True)

    #generate id-label dictionary based on file  mode
    match mode:
        case 'species':
            id_mode_df = sc.get.obs_df(mapped_adata, keys=["mapped_species"]).reset_index().rename(columns={'index':'id'})
            id_mode_dict = {}
            for i,row in id_mode_df.iterrows():
                id_mode_dict[row['id']]=row['mapped_species']
        case 'coarse_cell_type':
            id_mode_df = sc.get.obs_df(mapped_adata, keys=[f'coarse_cell_type']).reset_index().rename(columns={'index':'id'})
            id_mode_dict = {}
            for i,row in id_mode_df.iterrows():
                id_mode_dict[row['id']]=row[f'coarse_cell_type']
        case 'coarse_cell_type_species':
            mapped_adata.obs[f'coarse_cell_type_mapped_species']=mapped_adata.obs[f'coarse_cell_type'].astype(str)+'_'+mapped_adata.obs['mapped_species'].astype(str)
            id_mode_df = sc.get.obs_df(mapped_adata, keys=['coarse_cell_type_mapped_species']).reset_index().rename(columns={'index':'id'})
            id_mode_dict = {}
            for i, row in id_mode_df.iterrows():
                id_mode_dict[row['id']]=row['coarse_cell_type_mapped_species']
        case _:
            sys.exit('Invalid mode. Select from: species, coarse_cell_type, and coarse_cell_type_species')
    
    mode_count = Counter(id_mode_dict.values())

    #shuffle id-label dictionary
    if shuffle:
        random.seed(shuffle_seed)
        temp1 = list(id_mode_dict.values())
        random.shuffle(temp1)
        shuffle_id_mode_dict = dict(zip(id_mode_dict, temp1))
        id_mode_dict = shuffle_id_mode_dict.copy()
    
    print(f'{datetime.now()}: Begin computing values.', flush=True)
    results = []

    for k,v in tqdm(clade_dict.items()):
        if v.group_size==1:
            continue
        clade_tips = [node.name for node in v.get_terminals()]
        clade_modes = [id_mode_dict[x] for x in clade_tips] 
        clade_mode_dict = Counter(clade_modes)
        clade_count = clade_mode_dict[cell_label]
        clade_purity = clade_mode_dict[cell_label]/sum(clade_mode_dict.values())
        clade_rel_proportion = clade_mode_dict[cell_label]/mode_count[cell_label]

        results.append({
            'clade_name':k,
            'level':cell_label,
            'mode': mode,
            'clade_size':v.group_size,
            'clade_count':clade_count,
            'clade_purity':clade_purity,
            'clade_rel_proportion':clade_rel_proportion,
            'clade_dict':clade_mode_dict
        })

    results_df = pd.DataFrame(results)
    
    if shuffle:
        results_df['shuffle_seed']=shuffle_seed
    
    results_df.to_csv(output_path, index=False, compression='gzip')
    print(f'Saved results to {output_path}.', flush=True)

if __name__ == "__main__":
    compute_purity_by_cladesize()