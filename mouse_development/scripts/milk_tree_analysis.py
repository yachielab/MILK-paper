import os
import sys
import random
import numpy as np
import pandas as pd
import scanpy as sc
from argparse import ArgumentParser

from glob import glob
from collections import deque,defaultdict
from Bio.Phylo.BaseTree import Tree,Clade

def parse_arguments():
    parser = ArgumentParser(description="")
    parser.add_argument('-m','--milk-dir',type=str,required=True,help="")
    parser.add_argument('-c','--concatenated-dir',type=str,required=True,help="")
    parser.add_argument('-C','--proportion-cutoff',type=float,default=0.1,help="")
    parser.add_argument('-o','--celltype-output-path',type=str,required=True,help="")
    parser.add_argument('-O','--purity-output-path',type=str,required=True,help="")
    return parser.parse_args()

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
    queue = deque([root_node])
    while queue:
        clade = queue.popleft()
        subclades = []
        for sample_id in descendents_dict.get(clade.name,[]):
            subclade = instantiate_node(sample_id,node_info_dict)
            subclades.append(subclade)
            queue.append(subclade)
        clade.clades = subclades

    return Tree(root_node)

def collapse_degenerate_branches(tree):
    queue = deque([tree.clade])
    while queue:
        clade = queue.pop()
        if not clade.is_terminal():
            if len(clade) == 1:
                subclade = clade[0]
                while len(subclade) == 1:
                    subclade = subclade[0]
                clade.clades = [subclade]
        for subclade in clade:
            queue.append(subclade)
    return

def compute_clade_depths(tree):
    queue = deque([(tree.clade,0)])
    while queue:
        clade,depth = queue.pop()
        clade.depth = depth
        for subclade in clade:
            queue.append((subclade,depth+1))
    return

def milk_tree_analysis():
    args = parse_arguments()

    label = os.path.basename(args.milk_dir).replace(".pcs.milk.out","")
    adata_path = os.path.join(args.concatenated_dir,f"{label}.h5ad")
    print(adata_path)
    
    adata = sc.read_h5ad(adata_path)
    adata.var_names_make_unique()

    vertices_path = os.path.join(args.milk_dir,"output","vertices.csv.gz")
    edges_path = os.path.join(args.milk_dir,"output","edges.csv.gz")
    vertices_df = pd.read_csv(vertices_path)
    edges_df = pd.read_csv(edges_path)
    tree = construct_tree_object(vertices_df,edges_df)
    collapse_degenerate_branches(tree)
    compute_clade_depths(tree)

    cell_type_dict = {}
    for sample_id,cell_type in zip(adata.obs_names,adata.obs["author_cell_type"]):
        cell_type_dict[sample_id] = cell_type

    subsample_counts_dict = defaultdict(int)
    for cell_type in cell_type_dict.values():
        subsample_counts_dict[cell_type] += 1

    results_dict = {
        "sample_id":[],
        "node_id":[],
        "iteration":[],
        "threshold":[],
        "depth":[],
        "clade_size":[],
        "cell_type":[],
        "n_cells_celltype_in_clade":[],
        "n_cells_celltype_in_subsample":[],
    }

    purity_dict = {
        "sample_id":[],
        "node_id":[],
        "iteration":[],
        "threshold":[],
        "depth":[],
        "clade_size":[],
        "representative_cell_type":[],
        "representative_purity":[],
        "representative_shuffled_purity":[],
        "dominant_cell_type":[],
        "dominant_abs_count":[],
        "dominant_relative_prop":[]
    }

    tree_cell_type_list = list(cell_type_dict.values())
    for clade in tree.get_nonterminals():
        if clade.group_size == 1: continue
        representative_cell_type = cell_type_dict[clade.representative_id]

        celltype_counts_dict = defaultdict(int)
        for tip in clade.get_terminals():
            celltype_counts_dict[cell_type_dict[tip.representative_id]] += 1

        dominant_cell_type = None
        dominant_abs_count = -np.inf
        dominant_relative_prop = None
        for ct,count in celltype_counts_dict.items():
            relative_prop = count/subsample_counts_dict[ct]
            if count > dominant_abs_count:
                dominant_cell_type = ct
                dominant_abs_count = count
                dominant_relative_prop = relative_prop
                
            if relative_prop < args.proportion_cutoff: continue

            results_dict["sample_id"].append(clade.representative_id)
            results_dict["node_id"].append(clade.name)
            results_dict["iteration"].append(clade.iteration)
            results_dict["threshold"].append(clade.threshold)
            results_dict["depth"].append(clade.depth)
            results_dict["clade_size"].append(clade.group_size)
            results_dict["cell_type"].append(ct)
            results_dict["n_cells_celltype_in_clade"].append(count)
            results_dict["n_cells_celltype_in_subsample"].append(subsample_counts_dict[ct])

        purity_dict["sample_id"].append(clade.representative_id)
        purity_dict["node_id"].append(clade.name)
        purity_dict["iteration"].append(clade.iteration)
        purity_dict["threshold"].append(clade.threshold)
        purity_dict["depth"].append(clade.depth)
        purity_dict["clade_size"].append(clade.group_size)
        purity_dict["representative_cell_type"].append(cell_type)
        purity = np.mean([representative_cell_type == cell_type_dict[tip.representative_id] for tip in clade.get_terminals()])
        purity_dict["representative_purity"].append(purity)
        shuffled_purity = np.mean([representative_cell_type == ct for ct in random.sample(tree_cell_type_list,clade.group_size)])
        purity_dict["representative_shuffled_purity"].append(shuffled_purity)
        purity_dict["dominant_cell_type"].append(dominant_cell_type)
        purity_dict["dominant_abs_count"].append(dominant_abs_count)
        purity_dict["dominant_relative_prop"].append(dominant_relative_prop)

    results_df = pd.DataFrame(results_dict)
    purity_df = pd.DataFrame(purity_dict)

    results_df.to_csv(args.celltype_output_path,compression="gzip",index=False)
    purity_df.to_csv(args.purity_output_path,compression="gzip",index=False)

    print("Done!",flush=True)

if __name__ == "__main__":
    milk_tree_analysis()
