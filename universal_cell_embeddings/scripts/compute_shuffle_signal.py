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
    parser.add_argument('-t','--tree_dir',type=str,required=True,help="")
    parser.add_argument('-m','--mapped_adata_path',type=str,required=True,help="")
    parser.add_argument('-c','--chunk_path',type=str,required=True,help="")
    parser.add_argument('-o','--output_dir',type=str,required=True,help="")
    #parser.add_argument('-s','--shuffle_seed',type=int,required=True,help="")
    return parser.parse_args()

def compute_shuffle_signal():
    args = parse_arguments()

    tree_dir = '/home/brett/work/RepresentativeSubsampling/milk_development/universal_cell_embeddings/downsampling/uce.ima_sample.euclidean.sample_1000000.cell_type_species.milk_celltype.replicate_001.euclidean.milk.out/output/'
    #tree_dir = args.tree_dir
    mapped_adata_path = args.mapped_adata_path
    chunk_path = args.chunk_path
    #shuffle_seed = args.shuffle_seed
    output_dir = args.output_dir

    file_label = os.path.basename(os.path.dirname(os.path.dirname(tree_dir))).replace('.out', '')
    file_level = "_".join(file_label.split('.')[4].split('_')[:-1])

    # output
    chunk_id = os.path.basename(chunk_path).split('.')[9].split('_')[3]
    shuffle_seed = chunk_id
    random.seed(shuffle_seed)
    output_path = os.path.join(output_dir, f'{file_label}.shuffle_{file_level}_species_signal.chunk_{chunk_id}.seed_{shuffle_seed}.csv.gz')

    # MILK tree
    edges_path = os.path.join(tree_dir, 'edges.csv.gz')
    vertices_path = os.path.join(tree_dir, 'vertices.csv.gz')

    edges_df = pd.read_csv(edges_path, compression='gzip', low_memory=False)
    vertices_df = pd.read_csv(vertices_path, compression='gzip')

    tree = utils.construct_tree_object(vertices_df,edges_df)
    print('generated MILK tree', flush=True)

    # adata
    full_adata = sc.read_h5ad(mapped_adata_path)
    print('read full mapped adata', flush=True)

    ct_df = sc.get.obs_df(full_adata, keys=[file_level])
    spc_df = sc.get.obs_df(full_adata, keys=['mapped_species'])

    ct_dict = ct_df.to_dict()[file_level]
    spc_dict = spc_df.to_dict()['mapped_species']

    for k,v in ct_dict.items():
        if pd.isna(v):
            ct_dict[k]='missing'

    for k,v in spc_dict.items():
        if pd.isna(v):
            spc_dict[k]='missing'
    print('generated id to ct/cct and species dictionaries.', flush=True)

    ct_id_df = pd.DataFrame.copy(ct_df)
    ct_id_df.reset_index(inplace=True)
    ct_id_df = ct_id_df[[f'{file_level}', 'index']]

    ct_id_dict = dict.fromkeys(full_adata.obs[file_level].unique())
    for ct in ct_id_dict.keys():
        ct_id_dict[ct] = np.array(ct_id_df[ct_id_df[file_level]==ct]['index'])
    
    spc_id_df = pd.DataFrame.copy(spc_df)
    spc_id_df.reset_index(inplace=True)
    spc_id_df = spc_id_df[['mapped_species', 'index']]

    spc_id_dict = dict.fromkeys(full_adata.obs['mapped_species'].unique())
    for spc in spc_id_dict.keys():
        spc_id_dict[spc] = np.array(spc_id_df[spc_id_df['mapped_species']==spc]['index'])
    print(f'Generated ct/cct and species to id dictionaries.', flush=True)
    
    internal_dict_path = f'/home/chae/work/milk/universal_cell_embeddings/analysis/signal_dominance/{file_level}/{file_label}.internal_node_dict.pkl'
    with open(internal_dict_path, 'rb') as file:
        internal_dict = pickle.load(file)
    print('read internal node dictionary', flush=True)

    chunks = pd.read_csv(chunk_path, compression='gzip').internal_node_id.to_list()

    clade_name = []
    clade_size = []
    shuffle_label = []
    shuffle_species = []
    shuffle_label_entropy = []
    shuffle_species_entropy = []

    print('iterating through internal node ids now', flush=True)

    for c in tqdm(chunks):
        clade = internal_dict[c]
        size = clade.count_terminals()
        
        cts = []
        spcs = []
        random_cts = []
        random_spcs = []
        
        for tip in clade.get_terminals():
            ct = ct_dict[tip.name]
            spc = spc_dict[tip.name]
            if ct!='missing':    
                cts.append(ct)
            if spc!='missing':
                spcs.append(spc)
        ct_count = Counter(cts)
        spcs_count = Counter(spcs)

        for ct,count in ct_count.items():
            random_ids = random.sample(sorted(ct_id_dict[ct]), count)
            for random_id in random_ids:
                random_spcs.append(spc_dict[random_id])

        for spc,count in spcs_count.items():
            random_ids = random.sample(sorted(spc_id_dict[spc]), count)
            for random_id in random_ids:
                random_cts.append(ct_dict[random_id])

        clade_name.append(c)
        clade_size.append(size)
        shuffle_label.append(Counter(random_cts))
        shuffle_species.append(Counter(random_spcs))
        shuffle_label_entropy.append(utils.compute_entropy(random_cts)*len(random_cts))
        shuffle_species_entropy.append(utils.compute_entropy(random_spcs)*len(random_spcs))

    signals_df = pd.DataFrame({
        'clade_name':clade_name,
        'clade_size':clade_size,
        'level':file_level,
        'shuffle_seed':shuffle_seed,
        'shuffle_label':shuffle_label,
        'shuffle_species':shuffle_species,
        'shuffle_label_entropy':shuffle_label_entropy,
        'shuffle_species_entropy':shuffle_species_entropy
    })

    signals_df.to_csv(output_path, index=False, compression='gzip')

if __name__ == "__main__":
    compute_shuffle_signal()