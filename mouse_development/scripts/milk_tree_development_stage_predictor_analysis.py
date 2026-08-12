import os
import math
import random
import numpy as np
import pandas as pd
import scanpy as sc
from collections import deque
from itertools import combinations
from Bio.Phylo.BaseTree import Tree,Clade

from argparse import ArgumentParser

def parse_arguments():
    parser = ArgumentParser(description="")
    parser.add_argument('-a','--adata-path',type=str,required=True,help="")
    parser.add_argument('-m','--milk-dir',type=str,required=True,help="")
    parser.add_argument('-s','--sample-size',type=int,default=10000,help="")
    parser.add_argument('-o','--output-path',type=str,required=True,help="")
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

def milk_tree_as_a_predictor_of_development_stage_analysis():
    args = parse_arguments()

    adata = sc.read_h5ad(args.adata_path)
    adata.var_names_make_unique()

    vertices_path = os.path.join(args.milk_dir,"vertices.csv.gz")
    edges_path = os.path.join(args.milk_dir,"edges.csv.gz")
    vertices_df = pd.read_csv(vertices_path)
    edges_df = pd.read_csv(edges_path)
    tree = construct_tree_object(vertices_df,edges_df)
    collapse_degenerate_branches(tree)
    compute_clade_depths(tree)
    results_dict = {
        "clade_name":[],
        "clade_size":[],
        "iteration":[],
        "threshold":[],
        "parent_depth":[],

        "cell_i":[],
        "development_stage_i":[],
        "cell_type_i":[],
        "depth_i":[],

        "cell_j":[],
        "development_stage_j":[],
        "cell_type_j":[],
        "depth_j":[],
    }

    cell_type_dict = {}
    development_stage_dict = {}
    for sample_id,cell_type,development_stage in zip(adata.obs_names,adata.obs["author_cell_type"],adata.obs["days"]):
        cell_type_dict[sample_id] = cell_type
        development_stage_dict[sample_id] = development_stage

    for clade in tree.get_nonterminals():
        tips = list(clade.get_terminals())
        if math.comb(clade.group_size,2) <= args.sample_size:
            for tip_i,tip_j in combinations(tips,2):
                results_dict["clade_name"].append(clade.representative_id)
                results_dict["clade_size"].append(clade.group_size)
                results_dict["iteration"].append(clade.iteration)
                results_dict["threshold"].append(clade.threshold)
                results_dict["parent_depth"].append(clade.depth)
                results_dict["cell_i"].append(tip_i.representative_id)
                results_dict["development_stage_i"].append(development_stage_dict[tip_i.representative_id])
                results_dict["cell_type_i"].append(cell_type_dict[tip_i.representative_id])
                results_dict["depth_i"].append(tip_i.depth)
                results_dict["cell_j"].append(tip_j.representative_id)
                results_dict["development_stage_j"].append(development_stage_dict[tip_j.representative_id])
                results_dict["cell_type_j"].append(cell_type_dict[tip_j.representative_id])
                results_dict["depth_j"].append(tip_j.depth)
        else:
            for _ in range(args.sample_size):
                tip_i,tip_j = random.sample(tips,2)
                results_dict["clade_name"].append(clade.representative_id)
                results_dict["clade_size"].append(clade.group_size)
                results_dict["iteration"].append(clade.iteration)
                results_dict["threshold"].append(clade.threshold)
                results_dict["parent_depth"].append(clade.depth)
                results_dict["cell_i"].append(tip_i.representative_id)
                results_dict["development_stage_i"].append(development_stage_dict[tip_i.representative_id])
                results_dict["cell_type_i"].append(cell_type_dict[tip_i.representative_id])
                results_dict["depth_i"].append(tip_i.depth)
                results_dict["cell_j"].append(tip_j.representative_id)
                results_dict["development_stage_j"].append(development_stage_dict[tip_j.representative_id])
                results_dict["cell_type_j"].append(cell_type_dict[tip_j.representative_id])
                results_dict["depth_j"].append(tip_j.depth)

    results_df = pd.DataFrame(results_dict)
    results_df.to_csv(args.output_path,compression="gzip",index=False)

    print("Done!",flush=True)

if __name__ == "__main__":
    milk_tree_as_a_predictor_of_development_stage_analysis()
