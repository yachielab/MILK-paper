import os
import sys
import gzip
import random
import numpy as np
import pandas as pd
import scanpy as sc

from Bio import Phylo
from argparse import ArgumentParser
from collections import defaultdict

def instantiate_tree(tree,vertices_df):
    for clade in tree.find_clades():
        row = vertices_df.loc[clade.name]
        clade.representative_id = row.representative_id
        clade.group_size = row.group_size
        # assert clade.group_size == clade.count_terminals()
        clade.iteration = row.iteration
        clade.threshold = row.threshold
        clade.spread = row.spread
        clade.specificity = row.specificity
        clade.resolution = row.resolution
    return

def parse_arguments():
    parser = ArgumentParser(description="")
    parser.add_argument('-t','--tree-dir',type=str,required=True,help="")
    parser.add_argument('-p','--processed-dir',type=str,required=True,help="")
    parser.add_argument('-o','--output-path',type=str,required=True,help="")
    return parser.parse_args()

def pseudotime_correlation_analysis():
    args = parse_arguments()

    label = os.path.basename(os.path.dirname(args.tree_dir)).replace(".milk.out","")
    tree_path = os.path.join(args.tree_dir,f"{label}.tree.nwk")
    vertices_path = os.path.join(args.tree_dir,f"{label}.vertices.csv.gz")
    adata_path = os.path.join(args.processed_dir,f"{label}.processed.h5ad")

    tree = Phylo.read(tree_path,format="newick")
    vertices_df = pd.read_csv(vertices_path,index_col=0)
    print("instantiating tree",flush=True)
    instantiate_tree(tree,vertices_df)

    adata = sc.read_h5ad(adata_path)
    print(adata.shape,flush=True)

    sc.tl.diffmap(adata,n_comps=100)
    root_id = tree.clade.representative_id
    adata.uns["iroot"] = np.where(adata.obs_names == root_id)[0][0]
    sc.tl.dpt(adata,n_dcs=100)

    pseudotimes = np.sort(adata.obs["dpt_pseudotime"])
    sorted_ids = adata.obs_names[np.argsort(adata.obs["dpt_pseudotime"])]

    stack = [(tree.clade,0)]
    while stack:
        clade,depth = stack.pop()
        clade.depth = depth
        if not clade.is_terminal():
            if len(clade) == 1 and clade[0].representative_id == clade.representative_id:
                subclade = clade[0]
                while len(subclade) == 1 and subclade[0].representative_id == clade.representative_id:
                    subclade = subclade[0]
                clade.clades = [subclade]
        for subclade in clade:
            stack.append((subclade,depth+1))

    mrca_dict = {}
    stack = [tree.clade]
    while stack:
        clade = stack.pop()
        ids = { tip.representative_id for tip in clade.get_terminals() }
        if root_id not in ids: continue
        for sample_id in ids:
            mrca_dict[sample_id] = clade
        stack.extend(clade.clades)

    pseudotime_dict = {}
    cell_type_dict = {}
    for sample_id,pseudotime,cell_type in zip(adata.obs_names,adata.obs["dpt_pseudotime"],adata.obs["author_cell_type"]):
        pseudotime_dict[sample_id] = pseudotime
        cell_type_dict[sample_id] = cell_type

    leaf_dict = {}
    for clade in tree.find_clades():
        clade.branch_length = 1
        clade.pseudotime = pseudotime_dict[clade.representative_id]
        clade.cell_type = cell_type_dict[clade.representative_id]
        if clade.is_terminal():
            leaf_dict[clade.representative_id] = clade

    print("Computing results...",flush=True)
    results_dict = {
        "pseudotime":[],
        "mrca_iteration":[],
        "mrca_cladesize":[],
        "mrca_threshold":[],
        "tree_distance":[],
        "cell_type":[]
    }
    root_clade = leaf_dict[root_id]
    for sample_id,pseudotime in zip(sorted_ids,pseudotimes):
        mrca_clade = mrca_dict[sample_id]
        sample_clade = leaf_dict[sample_id]
        results_dict["pseudotime"].append(pseudotime)
        results_dict["mrca_iteration"].append(mrca_clade.iteration)
        results_dict["mrca_cladesize"].append(mrca_clade.group_size)
        results_dict["mrca_threshold"].append(mrca_clade.threshold)
        results_dict["tree_distance"].append((root_clade.depth-mrca_clade.depth)+(sample_clade.depth-mrca_clade.depth))
        results_dict["cell_type"].append(cell_type_dict[sample_id])

    results_df = pd.DataFrame(results_dict)
    results_df.to_csv(args.output_path,index=False,compression="gzip")

    umap_path = args.output_path.replace(".csv.gz",".umap.csv.gz")
    umap_df = pd.DataFrame({
        "sample_id":adata.obs_names,
        "umap1":adata.obsm["X_umap"][:,0],
        "umap2":adata.obsm["X_umap"][:,1],
        "dc1":adata.obsm["X_diffmap"][:,0],
        "dc2":adata.obsm["X_diffmap"][:,1],
        "author_cell_type":adata.obs["author_cell_type"],
        "author_major_cell_cluster":adata.obs["author_major_cell_cluster"],
        "cell_type":adata.obs["cell_type"],
        "pseudotime":adata.obs["dpt_pseudotime"]
    })
    umap_df.to_csv(umap_path,compression="gzip",index=False)

    print("Done!",flush=True)

if __name__ == "__main__":
    pseudotime_correlation_analysis()
