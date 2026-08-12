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
    parser.add_argument('-t','--tree_path',type=str,required=True,help="")
    parser.add_argument('-c','--chunk_path',type=str,required=True,help="")
    parser.add_argument('-m','--mapped_adata_path',type=str,required=True,help="")
    parser.add_argument('-o','--output_dir',type=str,required=True,help="")
    return parser.parse_args()

def compute_pair_distance_from_chunks():
    args = parse_arguments()

    tree_path = args.tree_path
    chunk_path = args.chunk_path
    mapped_adata_path = args.mapped_adata_path
    output_dir = args.output_dir

    #buffer length
    FLUSH_EVERY = 500000

    subtree = Phylo.read(tree_path, 'newick')

    subtree_nodes = [clade.name for clade in subtree.find_clades()]
    clade_dict = utils.lookup_by_names(subtree)
    label = os.path.basename(chunk_path).replace('.pkl', '')
    level = os.path.basename(os.path.dirname(tree_path))

    print(f'Tree label: {label}', flush=True)
    print(f'Tree level: {level}', flush=True)

    output_path = os.path.join(output_dir,label)+'.pair_distance.csv.gz'
    print(f'Saving output to: {output_path}', flush=True)

    with gzip.open(output_path, "wt") as f:
        f.write("cct_label,cell_a,cell_b,species_a,species_b,mrca_name,mrca_size\n")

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

    with open(chunk_path, 'rb') as file:
        cell_pairs_dict = pickle.load(file)
    print(f'Read current chunk of cell pairwise distance dictionary.', flush=True)
    
    node_species_dict = {}
    for clade in subtree.find_clades():
        if clade.name==subtree.root.name:
            continue
        clade_tips = [node.name for node in clade.get_terminals()]
        clade_spcs_dict = {}
        for x in clade_tips:
            spc_x = id_species_dict[x]
            if spc_x in clade_spcs_dict.keys():
                clade_spcs_dict[spc_x].append(x)
            else:
                clade_spcs_dict[spc_x]=[x]
        if len(clade_spcs_dict.keys())>1:
            node_species_dict[clade.name]=clade_spcs_dict
    print(f'Multispecies node dictionary generated.', flush=True)
    print(f'Iterating through clades & cell pairs now.', flush=True)

    cct_label=label.split('.')[4]

    for clade_name, clade_dict in tqdm(node_species_dict.items()):
        clade = next(subtree.find_clades(name=clade_name))
        clade_spcs = clade_dict.keys()
        clade_size = clade.count_terminals()
        clade_spc_pairs = [x for x in spc_pairs if (x[0] in clade_spcs) & (x[1] in clade_spcs)]

        for clade_spc_pair in clade_spc_pairs:
            clade_a_cells = clade_dict[clade_spc_pair[0]]
            clade_b_cells = clade_dict[clade_spc_pair[1]]

            clade_cell_pairs = set(itertools.product(clade_a_cells, clade_b_cells))

            for clade_cell_pair in clade_cell_pairs:
                if (clade_cell_pair in cell_pairs_dict.keys()) or (tuple([clade_cell_pair[1], clade_cell_pair[0]]) in cell_pairs_dict.keys()):
                    key = clade_cell_pair if clade_cell_pair in cell_pairs_dict else (clade_cell_pair[1], clade_cell_pair[0])
                    prev = cell_pairs_dict[key]
                    
                    if prev[1] > clade_size:
                        cell_pairs_dict[key] = (clade_name, clade_size)
        
    buffer = []
    FLUSH_EVERY = 500000

    for (cell_a, cell_b), (mrca_name, mrca_size) in cell_pairs_dict.items():
        buffer.append(
            f"{cct_label},{cell_a},{cell_b},"
            f"{id_species_dict[cell_a]},{id_species_dict[cell_b]},"
            f"{mrca_name},{mrca_size}\n"
        )

        if len(buffer) >= FLUSH_EVERY:
            with gzip.open(output_path, "at") as f:
                f.writelines(buffer)
            buffer.clear()

    if buffer:
        with gzip.open(output_path, "at") as f:
            f.writelines(buffer)
    


if __name__ == "__main__":
    compute_pair_distance_from_chunks()