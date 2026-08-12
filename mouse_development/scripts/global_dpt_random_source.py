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

from sklearn.cluster import HDBSCAN,AgglomerativeClustering
from sklearn.linear_model import LinearRegression
from scipy.spatial.distance import euclidean
from argparse import ArgumentParser
from Bio.Cluster import distancematrix, clustercentroids
from scipy.spatial.distance import cosine
import collections

def instantiate_node(node_id,info_dict):
    node = Clade(name=node_id)
    node_dict = info_dict[node_id]
    node.representative_id = node_dict["representative_id"]
    node.group_size = node_dict["group_size"]
    node.iteration = node_dict["iteration"]
    node.threshold = node_dict["threshold"]
    node.spread = node_dict["spread"]
    node.specificity = node_dict["specificity"]
    node.resolution = node_dict["resolution"]
    return node

def construct_tree_object(vertices_df,edges_df):
    """
    For each (parent) node, provide list of (children) subnodes (top is root; bottom refers to leaves)
    """
    descendents_dict = edges_df.groupby("source")["target"].apply(list).to_dict()
    max_iteration_df = vertices_df[vertices_df["iteration"] == vertices_df["iteration"].max()]
    assert max_iteration_df.shape[0] == 1 # there must only be one group at end if MILK runs successfully

    root_id = max_iteration_df["node_id"].values[0]
    node_info_dict = vertices_df.set_index("node_id").to_dict(orient="index")

    root_node = instantiate_node(root_id,node_info_dict)
    stack = [root_node]
    while stack:
        clade = stack.pop(0)
        subclades = []
        for sample_id in descendents_dict.get(clade.name,[]):
            subclade = instantiate_node(sample_id,node_info_dict)
            subclades.append(subclade)
            stack.append(subclade)
        clade.clades = subclades

    return Tree(root_node)

def parse_arguments():
    parser = ArgumentParser(description="")
    parser.add_argument('-a','--adata-path',type=str,required=True,help="")
    parser.add_argument('-i', '--input-dir', type=str, required=True, help="")
    parser.add_argument('-o','--output-dir',type=str,required=True,help="")
    return parser.parse_args()

def global_dpt_random_source():
    args = parse_arguments()

    adata_path = args.adata_path

    label = os.path.basename(os.path.dirname(os.path.dirname(args.input_dir))).replace(".out","")
    vertices_path = os.path.join(args.input_dir, f"vertices.csv.gz")
    edges_path = os.path.join(args.input_dir, f"edges.csv.gz")

    vertices_df = pd.read_csv(vertices_path)
    edges_df = pd.read_csv(edges_path, names=["source", "target"])
    tree = construct_tree_object(vertices_df,edges_df)
    print(f"tree number terminals: {tree.count_terminals()}", flush=True)

    tree_nodes = { tip.representative_id for tip in tree.clade.get_terminals() }

    stack = [(tree.clade,0)]
    while stack:
        clade,depth = stack.pop()
        clade.depth = depth
        for subclade in clade:
            stack.append((subclade,depth+1))

    adata = sc.read_h5ad(adata_path)
    print(f"adata shape: {adata.shape}",flush=True)

    sc.pp.neighbors(adata)
    sc.tl.diffmap(adata)
    random.seed(123)
    
    for i,cell_type_i in enumerate(adata.obs['author_major_cell_cluster'].unique()):
        adata_i = adata.copy()
        label_i = os.path.basename(adata_path).replace(".h5ad", f".dpt_source_{i}.correlation.csv.gz")
        cells_i = list(tree_nodes & set(adata_i[adata_i.obs.author_major_cell_cluster == cell_type_i].obs_names)) 

        print(f"Current cell type: {cell_type_i}", flush=True)

        random_source = random.sample(sorted(cells_i),1)[0]
        adata_i.uns["iroot"] = list(adata_i.obs_names).index(random_source)
        sc.tl.dpt(adata_i)

        pseudotimes = np.sort(adata_i.obs["dpt_pseudotime"])
        sorted_ids = adata_i.obs_names[np.argsort(adata_i.obs["dpt_pseudotime"])]

        mrca_dict = {}
        stack = [tree.clade]
        while stack:
            clade = stack.pop()
            ids = { tip.representative_id for tip in clade.get_terminals() }
            if random_source not in ids: continue
            for sample_id in ids:
                mrca_dict[sample_id] = clade
            stack.extend(clade.clades) 
    
        pseudotime_dict = {}
        cell_type_dict = {}
        for sample_id,pseudotime,cell_type in zip(adata_i.obs_names,adata_i.obs["dpt_pseudotime"],adata_i.obs["author_cell_type"]):
            pseudotime_dict[sample_id] = pseudotime
            cell_type_dict[sample_id] = cell_type
    
        leaf_dict = {}
        for clade in tree.find_clades():
            clade.branch_length = 1
            if clade in mrca_dict.keys():
                clade.pseudotime = pseudotime_dict[clade.representative_id]
                clade.cell_type = cell_type_dict[clade.representative_id]
            if clade.is_terminal():
                leaf_dict[clade.representative_id] = clade

        print("Dictionaries generated. Computing results...",flush=True)
        source_clade = leaf_dict[random_source]
        results_dict = {
            "cell_id": [],
            "dpt_source_cell_id": [],
            "pseudotime":[],
            "mrca_iteration":[],
            "mrca_cladesize":[],
            "mrca_threshold":[],
            "mrca_depth": [],
            "tree_distance":[],
            "cell_type":[]
        }

        for sample_id,pseudotime in zip(sorted_ids,pseudotimes):
            if sample_id in tree_nodes:
                mrca_clade = mrca_dict[sample_id]
                sample_clade = leaf_dict[sample_id]
                results_dict["cell_id"].append(sample_id)
                results_dict["dpt_source_cell_id"].append(random_source)
                results_dict["pseudotime"].append(pseudotime)
                results_dict["mrca_iteration"].append(mrca_clade.iteration)
                results_dict["mrca_cladesize"].append(mrca_clade.group_size)
                results_dict["mrca_threshold"].append(mrca_clade.threshold)
                results_dict["mrca_depth"].append(mrca_clade.depth)
                results_dict["tree_distance"].append((source_clade.depth-mrca_clade.depth)+(sample_clade.depth-mrca_clade.depth))
                results_dict["cell_type"].append(cell_type_dict[sample_id])
            
        results_df = pd.DataFrame(results_dict)
    
        umap_df = pd.DataFrame({
                "sample_id":adata_i.obs_names,
                "umap1":adata_i.obsm["X_umap"][:,0],
                "umap2":adata_i.obsm["X_umap"][:,1],
                "dc1":adata_i.obsm["X_diffmap"][:,0],
                "dc2":adata_i.obsm["X_diffmap"][:,1],
                "author_cell_type":adata_i.obs["author_cell_type"],
                "author_major_cell_cluster":adata_i.obs["author_major_cell_cluster"],
                "cell_type":adata_i.obs["cell_type"],
                "pseudotime":adata_i.obs["dpt_pseudotime"],
                "dpt_source_cell_id":[random_source]*len(adata_i)
            })

        results_out_path_i = os.path.join(args.output_dir, label_i)
        umap_out_path_i = results_out_path_i.replace(".correlation.csv.gz", ".correlation.umap.csv.gz")
    
        results_df.to_csv(results_out_path_i,index=False,compression="gzip")
        umap_df.to_csv(umap_out_path_i,index=False,compression="gzip")

        print(f"Completed Source {i} from Cell Type {cell_type_i}",flush=True)

if __name__ == "__main__":
    global_dpt_random_source()