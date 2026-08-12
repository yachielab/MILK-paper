import os
import gzip
import random
import re
import pickle

import scanpy as sc
import numpy as np
import pandas as pd
import random
import itertools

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
from argparse import ArgumentParser

import utils

def parse_arguments():
    parser = ArgumentParser(description="")
    parser.add_argument('-i','--input_dir',type=str,required=True,help="")
    parser.add_argument('-m','--mapped_adata_path',type=str,required=True,help="")
    parser.add_argument('-g','--gt_dir',type=str,required=True,help="")
    parser.add_argument('-s', '--shuffle_seed',type=int,required=True,help="")
    parser.add_argument('-o','--output_dir',type=str,required=True,help="")
    return parser.parse_args()

def compute_shuffled_cell_type_jaccard():
    args = parse_arguments()

    input_dir = args.input_dir
    mapped_adata_path = args.mapped_adata_path
    gt_dir = args.gt_dir
    shuffle_seed = args.shuffle_seed
    output_dir = args.output_dir

    print(f'input tree path: {input_dir}', flush=True)
    print(f'ground truth tree path: {gt_dir}', flush=True)
    print(f'shuffle seed: {shuffle_seed}', flush=True)
    
    output_path = os.path.join(output_dir,os.path.basename(os.path.dirname(input_dir))+f".tip.gt_cell_type_shuffled_jaccard.seed_{shuffle_seed}.csv.gz")

    print(f'output file path: {output_path}', flush=True)

    #MILK tree
    vertices_path = os.path.join(input_dir, f"vertices.csv.gz")
    edges_path = os.path.join(input_dir, f"edges.csv.gz")
    vertices_df = pd.read_csv(vertices_path)
    edges_df = pd.read_csv(edges_path, names=["source", "target"])
    tree = utils.construct_tree_object(vertices_df,edges_df)

    #adata
    mapped_adata = sc.read_h5ad(mapped_adata_path)
    print(f'mapped adata read', flush=True)

    metadata_df = sc.get.obs_df(mapped_adata, keys=["mapped_author_cell_type"])
    repid_ct_dict = {}
    for i,row in metadata_df.iterrows():
        repid_ct_dict[i]=row['mapped_author_cell_type']
    
    metadata_ct_count = Counter(metadata_df['mapped_author_cell_type'])
    metadata_cellset = set(metadata_df.index)

    temp = list(repid_ct_dict.values())
    random.seed(shuffle_seed)
    random.shuffle(temp)
    
    shuffled_repid_ct_dict = dict(zip(repid_ct_dict, temp))

    #ground truth tree
    gt_edges_path = os.path.join(gt_dir, 'edges_sub.txt')
    gt_vertices_path = os.path.join(gt_dir, 'nodes_sub.txt')

    gt_edges_df = pd.read_csv(gt_edges_path, sep="\t")
    gt_vertices_df = pd.read_csv(gt_vertices_path, sep="\t")
    
    gt_descendents_dict = gt_edges_df.groupby("x_name")["y_name"].apply(list).to_dict()
    gt_parents_dict = gt_edges_df.groupby("y_name")["x_name"].apply(list).to_dict()
    
    keys = set(gt_descendents_dict.keys()) | set(gt_parents_dict.keys())
    values = set(v for vals in gt_descendents_dict.values() for v in vals) | \
             set(v for vals in gt_parents_dict.values() for v in vals)
    gt_all_nodes = keys | values
    
    gt_desc_dict = {k:utils.get_dag_descendants(gt_descendents_dict,k) for k in gt_all_nodes}

    results_df = pd.DataFrame(columns=['clade_name', 'clade_representative_id', 'clade_size', 'clade_descendants_raw_count', 'clade_descendants_relative_proportion_tree', 'clade_descendants_relative_proportion_clade', 'gt_match_name', 'intersect', 'union', 'max_unweighted_shuffled_jaccard', 'shuffle_seed'])

    print(f'iterating through clades now', flush=True)

    for clade in tree.find_clades():
        desc_tips = clade.get_terminals()
        if len(desc_tips)>0:
            desc_repids = [c.representative_id for c in desc_tips if c.representative_id in metadata_cellset]
            desc_cts = [shuffled_repid_ct_dict[k] for k in desc_repids]
            desc_cts_raw_count = Counter(desc_cts)
            
            desc_cts_rel_prop_tree = {
                k:desc_cts_raw_count[k] / metadata_ct_count[k] if desc_cts_raw_count[k] != 0 else 0
                for k in desc_cts_raw_count.keys()
            }
            
            
            desc_cts_rel_prop_clade = {
                k:desc_cts_raw_count[k] / sum(desc_cts_raw_count.values()) if desc_cts_raw_count[k] != 0 else 0
                for k in desc_cts_raw_count.keys()
            }
    
            max_intersect = []
            max_union = []
            max_jaccard = 0
            gt_match = ''
            for node in gt_all_nodes:
                intersect = set(desc_cts_rel_prop_clade.keys())&set(gt_desc_dict[node])
                union = set(desc_cts_rel_prop_clade.keys())|set(gt_desc_dict[node])
                jaccard = len(intersect)/len(union) if len(union)>0 else 0
    
                if jaccard>max_jaccard:
                    max_intersect = intersect
                    max_union = union
                    max_jaccard = jaccard
                    gt_match = node
    
            results_df.loc[len(results_df)]=[clade.name, clade.representative_id, clade.group_size, desc_cts_raw_count, desc_cts_rel_prop_tree, desc_cts_rel_prop_clade, gt_match, max_intersect, max_union, max_jaccard, shuffle_seed]

    results_df.to_csv(output_path,index=False, compression='gzip')

if __name__ == "__main__":
    compute_shuffled_cell_type_jaccard()