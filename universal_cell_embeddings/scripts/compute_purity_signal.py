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

import utils

from argparse import ArgumentParser

def parse_arguments():
    parser = ArgumentParser(description="")
    parser.add_argument('-t','--tree_path',type=str,required=True,help="")
    parser.add_argument('-d','--dict_path',type=str,required=True,help="")
    parser.add_argument('-m','--mapped_adata_path',type=str,required=True,help="")
    parser.add_argument('-f','--file_level',type=str,required=True,help="")
    parser.add_argument('-c','--cell_level',type=str,required=True,help="")
    parser.add_argument('-o','--output_dir',type=str,required=True,help="")
    parser.add_argument('-s','--shuffle',type=int,required=True,help="Indicate whether or not to shuffle tip metadata. Set to 0 for case, non-zero positive integer will be used as shuffle seed.")
    return parser.parse_args()

def compute_purity_signal():
    args = parse_arguments()

    tree_path = args.tree_path
    dict_path = args.dict_path
    mapped_adata_path = args.mapped_adata_path
    file_level = args.file_level
    cell_level = args.cell_level
    output_dir = args.output_dir

    #check shuffle
    if args.shuffle==0:
        shuffle = False
        print('Computing case values.', flush=True)
    else:
        shuffle = True
        seed_val = args.shuffle
        random.seed(seed_val)
        print(f'Computing shuffled values with seed value {seed_val}.', flush=True)

    #load tree object
    with open(tree_path, 'rb') as file:
        tree = pickle.load(file)
    file_label = os.path.basename(tree_path).replace('.tree.pkl', '')
    print(f'Read tree object from: {tree_path}', flush=True)

    #load internal clade dictionary
    with open(dict_path, 'rb') as file:
        clade_dict = pickle.load(file)
    print(f'Read internal clade dictionary from: {dict_path}', flush=True)
    
    #read adata
    mapped_adata = sc.read_h5ad(mapped_adata_path)
    tree_nodes = [clade.name for clade in tree.find_clades()]
    sub_mapped_adata = mapped_adata[mapped_adata.obs_names.isin(tree_nodes)].copy()
    tree_species_count = Counter(sub_mapped_adata.obs.mapped_species)
    print(f'Read adata from: {mapped_adata_path}', flush=True)

    #output path
    if shuffle:
        output_path = os.path.join(output_dir,file_label)+f'.purity_sweep.{file_level}_{cell_level}.shuffle_seed_{seed_val}.csv.gz'.replace(' ', '_').replace('/', ',')
    else:
        output_path = os.path.join(output_dir,file_label)+f'.purity_sweep.{file_level}_{cell_level}.csv.gz'.replace(' ', '_').replace('/', ',')
    print(f'Output file path: {output_path}', flush=True)

    #generate level/species dictionaries
    id_species_df = sc.get.obs_df(sub_mapped_adata, keys=["mapped_species"]).reset_index().rename(columns={'index':'id'})
    id_species_dict = {}
    for i,row in id_species_df.iterrows():
        id_species_dict[row['id']]=row['mapped_species']

    id_level_df = sc.get.obs_df(sub_mapped_adata, keys=[f"{file_level}"]).reset_index().rename(columns={'index':'id'})
    id_level_dict = {}
    for i,row in id_level_df.iterrows():
        id_level_dict[row['id']]=row[f'{file_level}']
    print('Generated ID to level/species dictionary.', flush=True)

    if shuffle:
        temp1 = list(id_species_dict.values())
        random.shuffle(temp1)
        shuffle_id_species_dict = dict(zip(id_species_dict, temp1))

        temp2 = list(id_level_dict.values())
        random.shuffle(temp2)
        shuffle_id_level_dict = dict(zip(id_level_dict, temp2)) 
        print('Generated shuffled ID to level/species dictionary.', flush=True)   


    results = []

    if shuffle:
        for name, clade in tqdm(clade_dict.items()):
            clade_tips = [node.name for node in clade.get_terminals()]
        
            clade_levels_dict = Counter([shuffle_id_level_dict[x] for x in clade_tips])
            if clade_levels_dict[cell_level]==0:
                continue

            clade_spcs = [shuffle_id_species_dict[x] for x in clade_tips]
            clade_spcs_dict = Counter(clade_spcs)

            results.append({
                'clade_name': name,
                'clade_size': clade.group_size,
                'level': cell_level,
                'level_dict': clade_levels_dict,
                'species_dict': clade_spcs_dict,
                'shuffle_level_purity': clade_levels_dict[cell_level]/sum(clade_levels_dict.values()),
                'shuffle_species_entropy':float(utils.compute_entropy(clade_spcs)*len(clade_spcs)),
                'shuffle_species_coverage':{k:v/tree_species_count[k] for k,v in clade_spcs_dict.items()},
                'shuffle_seed': seed_val
            })
    else:
        for name, clade in tqdm(clade_dict.items()):
            clade_tips = [node.name for node in clade.get_terminals()]
        
            clade_levels_dict = Counter([id_level_dict[x] for x in clade_tips])
            if clade_levels_dict[cell_level]==0:
                continue

            clade_spcs = [id_species_dict[x] for x in clade_tips]
            clade_spcs_dict = Counter(clade_spcs)

            results.append({
                'clade_name': name,
                'clade_size': clade.group_size,
                'level': cell_level,
                'level_dict': clade_levels_dict,
                'species_dict': clade_spcs_dict,
                'level_purity': clade_levels_dict[cell_level]/sum(clade_levels_dict.values()),
                'species_entropy':float(utils.compute_entropy(clade_spcs)*len(clade_spcs)),
                'species_coverage':{k:v/tree_species_count[k] for k,v in clade_spcs_dict.items()}
            })

    print('Converting results to dataframe.', flush=True)
    results_df = pd.DataFrame(results)
    results_df.to_csv(output_path, index=False, compression='gzip')


if __name__ == "__main__":
    compute_purity_signal()