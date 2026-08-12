import os
import gzip
import random
import re
import pickle
import ast
import json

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
    parser.add_argument('-i','--input_path',type=str,required=True,help="")
    parser.add_argument('-c','--chunk_size',type=int,required=True,help="")
    parser.add_argument('-m','--mapped_adata_path',type=str,required=True,help="")
    parser.add_argument('-o','--output_dir',type=str,required=True,help="")
    return parser.parse_args()

def pair_distance_cell_pair_chunks():
    args = parse_arguments()

    input_path = args.input_path
    chunk_size = args.chunk_size
    mapped_adata_path = args.mapped_adata_path
    output_dir = args.output_dir+'/cell_pair_chunks/'

    print(f'Output dir: {output_dir}', flush=True)

    subtree = Phylo.read(input_path, 'newick')

    subtree_nodes = [clade.name for clade in subtree.find_clades()]
    clade_dict = utils.lookup_by_names(subtree)
    label = os.path.basename(input_path).replace('.nwk', '')
    level = os.path.basename(os.path.dirname(input_path))

    print(f'Tree label: {label}', flush=True)
    print(f'Tree level: {level}', flush=True)

    mapped_adata = sc.read_h5ad(mapped_adata_path)
    sub_mapped_adata = mapped_adata[mapped_adata.obs_names.isin(subtree_nodes)].copy()
    print(f'adata read.', flush=True)

    species_df = sc.get.obs_df(sub_mapped_adata, keys=["mapped_species"]).reset_index().rename(columns={'index':'id'})
    id_species_dict = {}
    for i,row in species_df.iterrows():
        id_species_dict[row['id']]=row['mapped_species']
    print(f'Cell ID to species dictionary generated.', flush=True)

    species = species_df['mapped_species'].unique()
    spc_pairs = list(itertools.combinations(species, 2))
    print(f'Number of species pairs: {len(spc_pairs)}', flush=True)

    cell_pairs_dict = {}

    for spc_pair in spc_pairs:
        a_cells = species_df[species_df['mapped_species']==spc_pair[0]]['id']
        b_cells = species_df[species_df['mapped_species']==spc_pair[1]]['id']

        cell_pairs = list(itertools.product(a_cells, b_cells))
        cell_pairs_chunks = [cell_pairs[i:i+chunk_size] for i in range(0, len(cell_pairs), chunk_size)]
        print(f'Number of chunks for current species pair {spc_pair}: {len(cell_pairs_chunks)}', flush=True)
        for i,chunk in enumerate(cell_pairs_chunks):
            print(f'Chunk {i}', flush=True)
            pair_dict = dict.fromkeys(chunk, (subtree.clade.name, subtree.count_terminals()))
            pair_dict_path = os.path.join(output_dir, label)+f'.species_{spc_pair[0]}_{spc_pair[1]}.pairs_chunk_{i}.pkl'
            with open(pair_dict_path, 'wb') as file:
                pickle.dump(pair_dict, file)

if __name__ == "__main__":
    pair_distance_cell_pair_chunks()