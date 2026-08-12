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
import scipy.cluster.hierarchy as sch
from scipy.stats import entropy

from argparse import ArgumentParser
import collections

import utils

def parse_arguments():
    parser = ArgumentParser(description="")
    parser.add_argument('-i','--input_path',type=str,required=True,help="")
    parser.add_argument('-a','--adata_path',type=str,required=True,help="")
    parser.add_argument('-o','--output_dir',type=str,required=True,help="")
    return parser.parse_args()

def compute_clade_entropies(tree,cluster_dict,metadata_cellset):
    tree_depths               = []
    clade_names               = []
    cladesizes                = []
    clade_stage_entropies     = []
    clade_celltype_entropies  = []

    stack = [(0, tree.clade)]
    while stack:
        depth,clade = stack.pop()
        if clade.is_terminal(): continue
        cladesize      = clade.count_terminals()
        clade_name      = clade.name
        subcladesizes  = []
        for subclade in clade:
            subcladesize = subclade.count_terminals()
            subcladesizes.append(subcladesize)
            stage_labels = get_cluster_labels(subclade,cluster_dict,"stage",metadata_cellset)
            celltype_labels = get_cluster_labels(subclade,cluster_dict,"type",metadata_cellset)
            stack.append((depth+1,subclade))
        
        tree_depths.append(depth)
        clade_names.append(clade_name)
        cladesizes.append(cladesize)
        clade_stage_entropies.append(compute_entropy(stage_labels)*cladesize)
        clade_celltype_entropies.append(compute_entropy(celltype_labels)*cladesize)

    return tree_depths,clade_names,cladesizes,clade_stage_entropies,clade_celltype_entropies
    
def get_cluster_labels(clade,cluster_dict,entropy_type,metadata_cellset):
    clusters = []
    for tip in clade.get_terminals():
        if tip.representative_id in metadata_cellset:
            stage_,type_ = cluster_dict[tip.representative_id]
            if entropy_type == "stage":
                clusters.append(stage_)
            elif entropy_type == "type":
                clusters.append(type_)
    return clusters

def compute_entropy(clusters):
    labels, uniques = pd.factorize(pd.Series(clusters))
    return entropy(np.bincount(labels)/len(clusters))

def compute_tree_entropy():
    args = parse_arguments()

    input_path = args.input_path
    adata_path = args.adata_path
    output_dir = args.output_dir

    label = os.path.basename(os.path.dirname(os.path.dirname(input_path))).replace(".out","")
    vertices_path = os.path.join(input_path, 'vertices.csv.gz')
    edges_path = os.path.join(input_path, 'edges.csv.gz')
    output_path = os.path.join(output_dir, label+'.entropy.csv.gz')

    vertices_df = pd.read_csv(vertices_path)
    edges_df = pd.read_csv(edges_path, names=["source", "target"])
    tree = utils.construct_tree_object(vertices_df,edges_df)
    print(f'input MILK tree path: {args.input_path}', flush=True)
    print(f'output path: {output_path}', flush=True)

    adata = sc.read_h5ad(adata_path)
    print(f'adata path: {adata_path}', flush=True)
    print("adata generated.", flush=True)

    metadata_df = sc.get.obs_df(adata, keys=["development_stage", "mapped_author_cell_type"])
    cluster_dict = {}
    for i,row in metadata_df.iterrows():
        cluster_dict[i]=(row['development_stage'], row['mapped_author_cell_type'])
    metadata_cellset = set(metadata_df.index)
    print("metadata cellset generated.", flush=True)

    tree_depths,clade_names,cladesizes,clade_stage_entropies,clade_celltype_entropies = compute_clade_entropies(tree,cluster_dict,metadata_cellset)
    print("results computed. generating dictionary.", flush=True)
    
    n = len(cladesizes)
    evaluation_dict = {
        "treesize"            : [tree.count_terminals()]*n,
        "treedepths"          : tree_depths,
        "cladesizes"          : cladesizes,
        "clade_names"         : clade_names,
        "clade_stage_entropies"     : clade_stage_entropies,
        "clade_celltype_entropies"  : clade_celltype_entropies
    }
    evaluation_df = pd.DataFrame(evaluation_dict)
    print("dictionary generated. exporting to csv.", flush=True)

    evaluation_df.to_csv(output_path,index=False,compression="gzip")

    
if __name__ == "__main__":
    compute_tree_entropy()
