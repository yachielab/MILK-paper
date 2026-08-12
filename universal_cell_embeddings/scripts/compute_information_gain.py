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
    parser.add_argument('-t','--tree_path',type=str,required=True,help="")
    parser.add_argument('-d','--dict_path',type=str,required=True,help="")
    parser.add_argument('-p','--parent_child_dict_path',type=str,required=True,help="")
    parser.add_argument('-a','--adata_path',type=str,required=True,help="")
    parser.add_argument('-m','--mode',type=str,required=True,help="")
    parser.add_argument('-c','--cell_label',type=str,required=True,help="")
    parser.add_argument('-o','--output_dir',type=str,required=True,help="")
    parser.add_argument('-s','--shuffle',type=int,required=True,help="Indicate whether or not to shuffle tip metadata. Set to 0 for case, non-zero positive integer will be used as shuffle seed.")
    return parser.parse_args()

def compute_child_entropy(id_mode_dict, clade):
    clade_tips = [node.name for node in clade.get_terminals()]
    clade_modes = [id_mode_dict[x] for x in clade_tips]
    clade_entropy = utils.compute_entropy(clade_modes)
    return len(clade_tips),clade_entropy

def compute_information_gain():
    args = parse_arguments()

    tree_path = args.tree_path
    dict_path = args.dict_path
    parent_child_dict_path = args.parent_child_dict_path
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
    tree_nodes = [clade.name for clade in tree.find_clades()]
    print(f'Read tree object from: {tree_path}', flush=True)

    #output path
    if shuffle:
        output_path = os.path.join(output_dir, f'{file_label}.info_gain.{cell_label}.shuffle_seed_{shuffle_seed}.csv.gz'.replace(' ', '_').replace('/', ','))
    else:
        output_path = os.path.join(output_dir, f'{file_label}.info_gain.{cell_label}.csv.gz'.replace(' ', '_').replace('/', ','))
    print(f'Output path: {output_path}', flush=True)

    #read tree clade dictionary
    with open(dict_path, 'rb') as file:
        clade_dict = pickle.load(file)
    print(f'Read tree clade dictionary from: {dict_path}', flush=True)
    
    #read parent-child dictionary
    with open(parent_child_dict_path, 'rb') as file:
        parent_child_dict = pickle.load(file)
    print(f'Read parent-child dictionary from: {parent_child_dict_path}', flush=True)
    
    #read mapped adata
    mapped_adata = sc.read_h5ad(adata_path)
    sub_mapped_adata = mapped_adata[mapped_adata.obs_names.isin(tree_nodes)].copy()
    print(f'Read adata from: {adata_path}', flush=True)

    #generate id-label dictionary based on file  mode
    match mode:
        case 'species':
            id_mode_df = sc.get.obs_df(sub_mapped_adata, keys=["mapped_species"]).reset_index().rename(columns={'index':'id'})
            id_mode_dict = {}
            for i,row in id_mode_df.iterrows():
                id_mode_dict[row['id']]=row['mapped_species']
        case 'coarse_cell_type':
            id_mode_df = sc.get.obs_df(sub_mapped_adata, keys=[f'coarse_cell_type']).reset_index().rename(columns={'index':'id'})
            id_mode_dict = {}
            for i,row in id_mode_df.iterrows():
                id_mode_dict[row['id']]=row[f'coarse_cell_type']
        case 'coarse_cell_type_species':
            sub_mapped_adata.obs[f'coarse_cell_type_mapped_species']=sub_mapped_adata.obs[f'coarse_cell_type'].astype(str)+'_'+sub_mapped_adata.obs['mapped_species'].astype(str)
            id_mode_df = sc.get.obs_df(sub_mapped_adata, keys=['coarse_cell_type_mapped_species']).reset_index().rename(columns={'index':'id'})
            id_mode_dict = {}
            for i, row in id_mode_df.iterrows():
                id_mode_dict[row['id']]=row['coarse_cell_type_mapped_species']
        case _:
            sys.exit('Invalid mode. Select from: species, coarse_cell_type, and coarse_cell_type_species')

    #shuffle id-label dictionary
    if shuffle:
        random.seed(shuffle_seed)
        temp1 = list(id_mode_dict.values())
        random.shuffle(temp1)
        shuffle_id_mode_dict = dict(zip(id_mode_dict, temp1))
        id_mode_dict = shuffle_id_mode_dict.copy()
    
    print(f'{datetime.now()}: Begin computing values.', flush=True)
    #compute values
    results = []
    for k,v in tqdm(parent_child_dict.items()):
        parent = clade_dict[k]
        children = [clade_dict[x] for x in v]

        parent_tips = [node.name for node in parent.get_terminals()]
        parent_modes = [id_mode_dict[x] for x in parent_tips]
        parent_mode_dict = Counter(parent_modes)
        parent_purity = parent_mode_dict[cell_label]/sum(parent_mode_dict.values())
        parent_entropy = utils.compute_entropy(parent_modes)

        children_entropy = 0.0
        children_dict = {}
        for child in children:
            child_size,child_entropy = compute_child_entropy(id_mode_dict, child)
            children_dict[child.name]=child_entropy
            children_entropy+=(child_size/len(parent_tips))*child_entropy

        info_gain = parent_entropy-children_entropy

        results.append({
            'clade_name':parent.name,
            'clade_size':parent.group_size,
            'cell_label':cell_label,
            'parent_purity':parent_purity,
            'parent_entropy':parent_entropy,
            'children_entropy_dict':children_dict,
            'weighted_children_entropy':children_entropy,
            'information_gain':info_gain
        })
    
    results_df = pd.DataFrame(results)
    
    if shuffle:
        results_df['shuffle_seed']=shuffle_seed
    
    results_df.to_csv(output_path, index=False, compression='gzip')
    print(f'Saved results to {output_path}.', flush=True)

if __name__ == "__main__":
    compute_information_gain()