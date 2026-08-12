import os
import gzip
import random

import scanpy as sc
import numpy as np
import pandas as pd

import seaborn as sns
import matplotlib.pyplot as plt
from glob import glob
from tqdm import tqdm
from Bio import Phylo
from Bio.Phylo.BaseTree import Tree,Clade
from collections import defaultdict
import scipy.cluster.hierarchy as sch
from sklearn.cluster import HDBSCAN,AgglomerativeClustering
from scipy.spatial.distance import euclidean
from argparse import ArgumentParser
from Bio.Cluster import distancematrix, clustercentroids
from scipy.spatial.distance import cosine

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
    parser.add_argument('-i','--input-dir',type=str,required=True,help="")
    parser.add_argument('-p','--processed-dir',type=str,required=True,help="")
    parser.add_argument('-o','--output-path',type=str,required=True,help="")
    return parser.parse_args()

def partitioned_pseudotime_correlation_analysis():
    args = parse_arguments()

    label = os.path.basename(os.path.dirname(args.input_dir)).replace(".milk.out","")
    
    vertices_path = os.path.join(args.input_dir,"vertices.csv.gz")
    edges_path = os.path.join(args.input_dir,"edges.csv.gz")
    vertices_df = pd.read_csv(vertices_path)
    edges_df = pd.read_csv(edges_path)
    print("instantiating tree",flush=True)
    tree = construct_tree_object(vertices_df,edges_df)

    stack = [(tree.clade,0)]
    while stack:
        clade,depth = stack.pop()
        clade.depth = depth
        for subclade in clade:
            stack.append((subclade,depth+1))

    adata_path = os.path.join(args.processed_dir,f"{label}.processed.h5ad")
    adata = sc.read_h5ad(adata_path)
    print(adata.shape,flush=True)

    sc.tl.leiden(adata, flavor="igraph", n_iterations=-1, resolution=0.1)

    for cluster in adata.obs['leiden'].unique():
        adata_cluster = adata[adata.obs["leiden"] == cluster].copy()
    
        n_repeats = 10
        random.seed(123)
        dpt_source_cells = random.sample(sorted(adata_cluster.obs_names), n_repeats)
    
        sc.tl.diffmap(adata_cluster,n_comps=100)
    
        for i,source_cell in enumerate(dpt_source_cells):
            adata_cluster_i = adata_cluster.copy()
            adata_cluster_i.uns["iroot"] = np.where(adata_cluster_i.obs_names==source_cell)[0][0]
    
            sc.tl.dpt(adata_cluster_i,n_dcs=100)
    
            pseudotimes = np.sort(adata_cluster_i.obs["dpt_pseudotime"])
            sorted_ids = adata_cluster_i.obs_names[np.argsort(adata_cluster_i.obs["dpt_pseudotime"])]
    
            mrca_dict = {}
            stack = [tree.clade]
            while stack:
                clade = stack.pop()
                ids = { tip.representative_id for tip in clade.get_terminals() }
                if source_cell not in ids: continue
                for sample_id in ids:
                    if sample_id in adata_cluster_i.obs_names:
                        mrca_dict[sample_id] = clade
                stack.extend(clade.clades)   
    
            pseudotime_dict = {}
            cell_type_dict = {}
            for sample_id,pseudotime,cell_type in zip(adata_cluster_i.obs_names,adata_cluster_i.obs["dpt_pseudotime"],adata_cluster_i.obs["author_cell_type"]):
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
    
            print("Computing results...",flush=True)
            results_dict = {
                "cell_id": [],
                "source_cell_id": [],
                "leiden_group": [],
                "pseudotime":[],
                "mrca_iteration":[],
                "mrca_cladesize":[],
                "mrca_threshold":[],
                "mrca_depth": [],
                "tree_distance":[],
                "cell_type":[]
            }
    
            source_clade = leaf_dict[source_cell]
            for sample_id,pseudotime in zip(sorted_ids,pseudotimes):
                mrca_clade = mrca_dict[sample_id]
                sample_clade = leaf_dict[sample_id]
                results_dict["cell_id"].append(sample_id)
                results_dict["source_cell_id"].append(source_cell)
                results_dict["leiden_group"].append(cluster)
                results_dict["pseudotime"].append(pseudotime)
                results_dict["mrca_iteration"].append(mrca_clade.iteration)
                results_dict["mrca_cladesize"].append(mrca_clade.group_size)
                results_dict["mrca_threshold"].append(mrca_clade.threshold)
                results_dict["mrca_depth"].append(mrca_clade.depth)
                results_dict["tree_distance"].append((source_clade.depth-mrca_clade.depth)+(sample_clade.depth-mrca_clade.depth))
                results_dict["cell_type"].append(cell_type_dict[sample_id])
                
            results_df = pd.DataFrame(results_dict)
    
            umap_df = pd.DataFrame({
                "sample_id":adata_cluster_i.obs_names,
                "umap1":adata_cluster_i.obsm["X_umap"][:,0],
                "umap2":adata_cluster_i.obsm["X_umap"][:,1],
                "dc1":adata_cluster_i.obsm["X_diffmap"][:,0],
                "dc2":adata_cluster_i.obsm["X_diffmap"][:,1],
                "author_cell_type":adata_cluster_i.obs["author_cell_type"],
                "author_major_cell_cluster":adata_cluster_i.obs["author_major_cell_cluster"],
                "cell_type":adata_cluster_i.obs["cell_type"],
                "pseudotime":adata_cluster_i.obs["dpt_pseudotime"],
                "leiden_group":adata_cluster_i.obs["leiden"]
            })
    
            cluster_output_path = args.output_path.replace(".pseudotime_correlation.csv.gz",f"_group{cluster}-{i}.pseudotime_correlation.csv.gz")
            cluster_umap_output_path = args.output_path.replace(".pseudotime_correlation.csv.gz",f"_group{cluster}-{i}.pseudotime_correlation.umap.csv.gz")
    
            results_df.to_csv(cluster_output_path,index=False,compression="gzip")
            umap_df.to_csv(cluster_umap_output_path,compression="gzip",index=False)
 
            print(f"Completed: group {cluster}, source {i}",flush=True)


if __name__ == "__main__":
    partitioned_pseudotime_correlation_analysis()
