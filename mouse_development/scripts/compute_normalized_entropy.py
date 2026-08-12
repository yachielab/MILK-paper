import os
import gzip
import random
import re

import scanpy as sc
import numpy as np
import pandas as pd
import random

import seaborn as sns
import matplotlib.pyplot as plt
from glob import glob
from tqdm import tqdm
from Bio import Phylo
from Bio.Phylo.BaseTree import Tree,Clade
from collections import defaultdict
from collections import Counter
import scipy.cluster.hierarchy as sch
from scipy.stats import entropy
import scipy as sp

from argparse import ArgumentParser
import collections

import utils

def parse_arguments():
    parser = ArgumentParser(description="")
    parser.add_argument('-i','--input-path',type=str,required=True,help="")
    parser.add_argument('-a','--adata-path',type=str,required=True,help="")
    parser.add_argument('-e','--entropy-path',type=str,required=True,help="")
    parser.add_argument('-s','--seed-val',type=str,required=True,help="")
    return parser.parse_args()

def compute_normalized_entropy():
    args = parse_arguments()

    input_path = args.input_path
    adata_path = args.adata_path
    entropy_path = args.entropy_path
    seed_val = args.seed_val

    label = os.path.basename(os.path.dirname(os.path.dirname(input_path))).replace(".out","")
    vertices_path = os.path.join(input_path, f"vertices.csv.gz")
    edges_path = os.path.join(input_path, f"edges.csv.gz")
    vertices_df = pd.read_csv(vertices_path)
    edges_df = pd.read_csv(edges_path, names=["source", "target"])
    tree = utils.construct_tree_object(vertices_df,edges_df)

    adata = sc.read_h5ad(adata_path)

    random.seed(seed_val)
    
    output_label = os.path.basename(entropy_path).replace(".entropy.", f".normalized_entropy.seed_{seed_val}.")
    output_path = os.path.join(os.path.dirname(entropy_path), output_label)
    print(f"{output_label}", flush=True)

    entropy_df = pd.read_csv(args.entropy_path)

    clade_dict = utils.lookup_by_names(tree)

    repid_celltype_df = sc.get.obs_df(adata, keys=["mapped_author_cell_type"])
    repid_celltype_dict = repid_celltype_df.to_dict()

    repid_devstage_df = sc.get.obs_df(adata, keys=["development_stage"])
    repid_devstage_dict = repid_devstage_df.to_dict()

    celltype_repid_df = pd.DataFrame.copy(repid_celltype_df)
    celltype_repid_df.reset_index(inplace=True)
    celltype_repid_df = celltype_repid_df[['mapped_author_cell_type', 'index']]
    
    celltype_repid_dict = dict.fromkeys(adata.obs.mapped_author_cell_type.unique())
    for celltype in celltype_repid_dict.keys():
        repids = np.array(celltype_repid_df[celltype_repid_df.mapped_author_cell_type==celltype]['index'])
        celltype_repid_dict[celltype]=repids

    devstage_repid_df = pd.DataFrame.copy(repid_devstage_df)
    devstage_repid_df.reset_index(inplace=True)
    devstage_repid_df = devstage_repid_df[['development_stage', 'index']]
    
    devstage_repid_dict = dict.fromkeys(adata.obs.development_stage.unique())
    for devstage in devstage_repid_dict.keys():
        repids = np.array(devstage_repid_df[devstage_repid_df.development_stage==devstage]['index'])
        devstage_repid_dict[devstage]=repids

    entropy_df[['shuffle_celltype_entropies', 'shuffle_devstage_entropies']]=None

    print(f"Computing shuffled entropy using seed value: {seed_val}", flush=True)
    print("Dictionaries generated. Iterating through rows.", flush=True)

    for i,row in entropy_df.iterrows():
        clade_i = clade_dict[row.clade_names]
    
        celltype_arr = []
        devstage_arr = []
        random_celltype_arr = []
        random_devstage_arr = []
    
        for tip in clade_i.get_terminals():
            tip_id = tip.representative_id
            if tip_id in adata.obs_names:
                celltype_arr.append(repid_celltype_dict['mapped_author_cell_type'][tip_id])
                devstage_arr.append(repid_devstage_dict['development_stage'][tip_id])
        celltype_count = Counter(celltype_arr)
        devstage_count = Counter(devstage_arr)
    
        for celltype,count in celltype_count.items():
            random_devstage_repids = random.sample(sorted(celltype_repid_dict[celltype]),count)
            for repid in random_devstage_repids:
                random_devstage_arr.append(repid_devstage_dict['development_stage'][repid])
                
        for devstage,count in devstage_count.items():
            random_celltype_repids = random.sample(sorted(devstage_repid_dict[devstage]),count)
            for repid in random_celltype_repids:
                random_celltype_arr.append(repid_celltype_dict['mapped_author_cell_type'][repid])
        
        entropy_df.loc[i, 'shuffle_devstage_entropies'] = utils.compute_entropy(random_devstage_arr)*row.cladesizes
        entropy_df.loc[i, 'shuffle_celltype_entropies'] = utils.compute_entropy(random_celltype_arr)*row.cladesizes

    entropy_df.to_csv(output_path,index=False,compression="gzip")


if __name__ == "__main__":
    compute_normalized_entropy()