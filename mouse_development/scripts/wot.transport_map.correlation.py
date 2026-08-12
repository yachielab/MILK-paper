import os

import sys
sys.setrecursionlimit(10000)

import numpy as np
import pandas as pd
import scanpy as sc

from glob import glob
from Bio import Phylo
from argparse import ArgumentParser
from sklearn.preprocessing import normalize

def instantiate_tree(tree_path,vertices_path):
    tree = Phylo.read(tree_path,format="newick")
    vertices_df = pd.read_csv(vertices_path,index_col=0)
    for clade in tree.find_clades():
        row = vertices_df.loc[clade.name]
        clade.representative_id = row.representative_id
        clade.group_size = row.group_size
        clade.iteration = row.iteration
        clade.threshold = row.threshold
        clade.spread = row.spread
        clade.specificity = row.specificity
        clade.resolution = row.resolution
    return tree

def collapse_tree(tree):
    stack = [(tree.clade,0)]
    while stack:
        clade,depth = stack.pop()
        clade.depth = depth
        clade.branch_length = 1
        if not clade.is_terminal():
            if len(clade) == 1 and clade[0].representative_id == clade.representative_id:
                subclade = clade[0]
                while len(subclade) == 1 and subclade[0].representative_id == clade.representative_id:
                    subclade = subclade[0]
                clade.clades = [subclade]
        for subclade in clade:
            stack.append((subclade,depth+1))
    return

def parse_arguments():
    parser = ArgumentParser(description="")
    parser.add_argument('-i','--input-dir',type=str,required=True,help="")
    parser.add_argument('-t','--tmap-path',type=str,required=True,help="")
    parser.add_argument('-o','--output-path',type=str,required=True,help="")
    return parser.parse_args()

def tree_based_sampling_cell_types():
    args = parse_arguments()

    tree_path = glob(os.path.join(args.input_dir,"*.nwk"))[0]
    vertices_path = glob(os.path.join(args.input_dir,"*.vertices.csv.gz"))[0]
    tree = instantiate_tree(tree_path,vertices_path)
    collapse_tree(tree)
    adata_tmap = sc.read_h5ad(args.tmap_path)
    n,m = adata_tmap.shape
    adata_tmap.X = normalize(adata_tmap.X, norm='l1', axis=1)
    clade_map = { leaf.representative_id:leaf for leaf in tree.get_terminals() }

    depths = np.sort([leaf.depth for leaf in tree.get_terminals()])[::-1]
    max_tree_dist = depths[0]+depths[1]

    results_dict = {
        "source_id":[],
        "source_depth":[],
        "source_threshold":[],
        "target_id":[],
        "target_depth":[],
        "target_threshold":[],
        "mrca_id":[],
        "mrca_depth":[],
        "mrca_threshold":[],
        "mrca_clade_size":[],
        "tval_MAP_estimate":[],
        "tree_distance":[],
        "norm_tree_distance":[]
    }

    transport_values = np.max(adata_tmap.X,axis=1)
    target_ids = adata_tmap.var_names[np.argmax(adata_tmap.X,axis=1)]
    for i in range(n):
        source_id = adata_tmap.obs_names[i]
        target_id = target_ids[i]
        transport_val = transport_values[i]

        source_leaf = clade_map[source_id]
        target_leaf = clade_map[target_id]
        mrca_clade = tree.common_ancestor(source_leaf,target_leaf)
        treedist = (source_leaf.depth-mrca_clade.depth)+(target_leaf.depth-mrca_clade.depth)

        results_dict["source_id"].append(source_id)
        results_dict["source_depth"].append(source_leaf.depth)
        results_dict["source_threshold"].append(source_leaf.threshold)

        results_dict["target_id"].append(target_id)
        results_dict["target_depth"].append(target_leaf.depth)
        results_dict["target_threshold"].append(target_leaf.threshold)
        
        results_dict["mrca_id"].append(mrca_clade.representative_id)
        results_dict["mrca_depth"].append(mrca_clade.depth)
        results_dict["mrca_threshold"].append(mrca_clade.threshold)
        results_dict["mrca_clade_size"].append(mrca_clade.group_size)

        results_dict["tval_MAP_estimate"].append(transport_val)
        results_dict["tree_distance"].append(treedist)
        results_dict["norm_tree_distance"].append(treedist/max_tree_dist)

    results_df = pd.DataFrame(results_dict)
    results_df.to_csv(args.output_path,compression="gzip",index=False)

    print("Done!",flush=True)

if __name__ == "__main__":
    tree_based_sampling_cell_types()
