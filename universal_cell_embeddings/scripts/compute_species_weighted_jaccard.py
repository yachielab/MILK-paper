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
from argparse import ArgumentParser

import seaborn as sns
import matplotlib.pyplot as plt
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

def compute_weighted_jaccard(milk_desc_species_rel_prop_tree, gt_desc_species):
    num=0.0
    denom=0.0
    all_species = set(milk_desc_species_rel_prop_tree.keys())|set(gt_desc_species)
    for spc in all_species:
        num += milk_desc_species_rel_prop_tree[spc] if (spc in gt_desc_species) & (spc in milk_desc_species_rel_prop_tree.keys()) else 0.0
        denom += 1.0 if spc in gt_desc_species else milk_desc_species_rel_prop_tree[spc]
    return float(num/denom)

def parse_arguments():
    parser = ArgumentParser(description="")
    parser.add_argument('-i','--input_path',type=str,required=True,help="")
    parser.add_argument('-m','--mapped_adata_path',type=str,required=True,help="")
    parser.add_argument('-g','--gt_path',type=str,required=True,help="")
    parser.add_argument('-o','--output_dir',type=str,required=True,help="")
    return parser.parse_args()

def compute_species_weighted_jaccard():
    args = parse_arguments()

    input_path = args.input_path
    mapped_adata_path = args.mapped_adata_path
    gt_path= args.gt_path
    output_dir = args.output_dir
    
    subtree = Phylo.read(input_path, 'newick') 
    label = os.path.basename(input_path).replace('.nwk', '')

    output_path = os.path.join(output_dir,label)+'.tree_prop.gt_subset.cell_type_weighted_jaccard.csv.gz'

    subtree_nodes = [clade.name for clade in subtree.find_clades()]
    mapped_adata = sc.read_h5ad(mapped_adata_path)
    sub_mapped_adata = mapped_adata[mapped_adata.obs_names.isin(subtree_nodes)].copy()

    species_df = sc.get.obs_df(sub_mapped_adata, keys=["mapped_species"])
    id_species_dict = {}
    for i,row in species_df.iterrows():
        id_species_dict[i]=row['mapped_species']

    species_count = Counter(species_df['mapped_species'])
    species_cellset = set(species_df.index)
    species = species_df['mapped_species'].unique()

    gt_tree = Phylo.read(gt_path, 'newick')
    gt_species = []
    for clade in gt_tree.find_clades():
        clade.name = clade.name.split('-')[0]
        if clade.is_terminal():
            gt_species.append(clade.name)

    species_to_drop = set(gt_species).difference(set(species))
    for tip in species_to_drop:
        gt_tree.prune(tip)
    
    gt_desc_dict = {}
    for clade in gt_tree.find_clades():
        tips = clade.get_terminals()
        gt_desc_dict[clade.name]=[tip.name for tip in tips]
    
    results_df = pd.DataFrame(columns=['clade_name', 'clade_size', 'clade_descendants_raw_count', 'clade_descendants_relative_proportion_tree', 'gt_match_name', 'max_weighted_jaccard'])

    for clade in subtree.find_clades():
        desc_tips = clade.get_terminals()
        if len(desc_tips)>0:
            desc_ids = [c.name for c in desc_tips if c.name in species_cellset]
            desc_species = [id_species_dict[k] for k in desc_ids]
            desc_species_raw_count = Counter(desc_species)
            
            desc_species_rel_prop_tree = {
                k:desc_species_raw_count[k] / species_count[k] if desc_species_raw_count[k] != 0 else 0
                for k in desc_species_raw_count.keys()
            }
            
            max_jaccard = 0
            gt_match = ''
            for node in gt_tree.get_nonterminals():
                jaccard = compute_weighted_jaccard(desc_species_rel_prop_tree, gt_desc_dict[node.name])

                if jaccard>max_jaccard:
                    max_jaccard = jaccard
                    gt_match = node.name

            results_df.loc[len(results_df)]=[clade.name, clade.count_terminals(), desc_species_raw_count, desc_species_rel_prop_tree, gt_match, max_jaccard]

        
    results_df.to_csv(output_path,index=False, compression='gzip')

    

if __name__ == "__main__":
    compute_species_weighted_jaccard()