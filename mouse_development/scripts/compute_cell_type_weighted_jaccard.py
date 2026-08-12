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

def parse_arguments():
    parser = ArgumentParser(description="")
    parser.add_argument('-i','--input_dir',type=str,required=True,help="")
    parser.add_argument('-m','--mapped_adata_path',type=str,required=True,help="")
    parser.add_argument('-g','--gt_dir',type=str,required=True,help="")
    parser.add_argument('-o','--output_dir',type=str,required=True,help="")
    return parser.parse_args()

def compute_weighted_jaccard(milk_desc_cts_rel_prop_tree, gt_desc_cts):
    num=0.0
    denom=0.0
    all_cts = set(milk_desc_cts_rel_prop_tree.keys())|set(gt_desc_cts)
    for ct in all_cts:
        num += milk_desc_cts_rel_prop_tree[ct] if (ct in gt_desc_cts) & (ct in milk_desc_cts_rel_prop_tree.keys()) else 0.0
        denom += 1.0 if ct in gt_desc_cts else milk_desc_cts_rel_prop_tree[ct]
    return float(num/denom)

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

def get_dag_descendants(graph, node):
    descendants = {node}
    stack = list(graph.get(node, [])) 
    
    while stack:
        current = stack.pop()
        if current not in descendants:
            descendants.add(current)
            stack.extend(graph.get(current, []))
    
    return descendants

def compute_cell_type_weighted_jaccard():
    args = parse_arguments()

    input_dir = args.input_dir
    mapped_adata_path = args.mapped_adata_path
    gt_dir = args.gt_dir
    output_dir = args.output_dir

    print(f'input tree path: {input_dir}', flush=True)
    print(f'ground truth tree path: {gt_dir}', flush=True)
    
    output_path = os.path.join(output_dir,os.path.basename(os.path.dirname(input_dir))+".tree_prop.gt_cell_type_weighted_jaccard.csv.gz")
    print(f'output file path: {output_path}', flush=True)

    #MILK tree
    vertices_path = os.path.join(input_dir, f"vertices.csv.gz")
    edges_path = os.path.join(input_dir, f"edges.csv.gz")
    vertices_df = pd.read_csv(vertices_path)
    edges_df = pd.read_csv(edges_path, names=["source", "target"])
    tree = construct_tree_object(vertices_df,edges_df)

    #adata
    mapped_adata = sc.read_h5ad(mapped_adata_path)
    print(f'mapped adata read', flush=True)

    metadata_df = sc.get.obs_df(mapped_adata, keys=["mapped_author_cell_type"])
    repid_ct_dict = {}
    for i,row in metadata_df.iterrows():
        repid_ct_dict[i]=row['mapped_author_cell_type']
    
    metadata_ct_count = Counter(metadata_df['mapped_author_cell_type'])
    metadata_cellset = set(metadata_df.index)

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
    
    gt_desc_dict = {k:get_dag_descendants(gt_descendents_dict,k) for k in gt_all_nodes}

    print(f'iterating through clades now', flush=True)

    results_df = pd.DataFrame(columns=['clade_name', 'clade_representative_id', 'clade_size', 'clade_descendants_raw_count', 'clade_descendants_relative_proportion_clade', 'gt_match_name', 'max_weighted_jaccard'])

    for clade in tree.find_clades():
        desc_tips = clade.get_terminals()
        if len(desc_tips)>0:
            desc_repids = [c.representative_id for c in desc_tips if c.representative_id in metadata_cellset]
            desc_cts = [repid_ct_dict[k] for k in desc_repids]
            desc_cts_raw_count = Counter(desc_cts)
            
            desc_cts_rel_prop_tree = {
                k:desc_cts_raw_count[k] / metadata_ct_count[k] if desc_cts_raw_count[k] != 0 else 0
                for k in desc_cts_raw_count.keys()
            }

            """
            desc_cts_rel_prop_clade = {
                k:desc_cts_raw_count[k] / sum(desc_cts_raw_count.values()) if desc_cts_raw_count[k] != 0 else 0
                for k in desc_cts_raw_count.keys()
            }
            """

            max_jaccard = 0
            gt_match = ''
            for node in gt_all_nodes:
                #jaccard = compute_weighted_jaccard(desc_cts_rel_prop_clade, gt_desc_dict[node])
                jaccard = compute_weighted_jaccard(desc_cts_rel_prop_tree, gt_desc_dict[node])

                if jaccard>max_jaccard:
                    max_jaccard = jaccard
                    gt_match = node

            results_df.loc[len(results_df)]=[clade.name, clade.representative_id, clade.group_size, desc_cts_raw_count, desc_cts_rel_prop_tree, gt_match, max_jaccard]
            #results_df.loc[len(results_df)]=[clade.name, clade.representative_id, clade.group_size, desc_cts_raw_count, desc_cts_rel_prop_clade, gt_match, max_jaccard]

    results_df.to_csv(output_path,index=False, compression='gzip')

if __name__ == "__main__":
    compute_cell_type_weighted_jaccard()