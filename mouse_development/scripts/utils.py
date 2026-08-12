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
import scipy as sp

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

def r_instantiate_node(node_id,info_dict):
    node = Clade(name=node_id)
    node_dict = info_dict[node_id]
    node.system = node_dict["system"]
    node.celltype_new = node_dict["celltype_new"]
    node.celltype_num = node_dict["celltype_num"]
    return node

def r_construct_tree_object(vertices_df,edges_df):
    """
    For each (parent) node, provide list of (children) subnodes (top is root; bottom refers to leaves)
    """
    descendents_dict = edges_df.groupby("x")["y"].apply(list).to_dict()

    root_id = vertices_df[vertices_df['celltype_new']=='Oocyte'].meta_group[0]
    node_info_dict = vertices_df.set_index("meta_group").to_dict(orient="index")

    root_node = r_instantiate_node(root_id,node_info_dict)
    stack = [root_node]
    while stack:
        clade = stack.pop(0)
        clade.branch_length = 1
        subclades = []
        for sample_id in descendents_dict.get(clade.name,[]):
            subclade = r_instantiate_node(sample_id,node_info_dict)
            subclades.append(subclade)
            stack.append(subclade)
        clade.clades = subclades

    return Tree(root_node)

def lookup_by_names(tree):
    names = {}
    for clade in tree.find_clades():
        if clade.name:
            if clade.name in names:
                raise ValueError("Duplicate key: %s" % clade.name)
            names[clade.name] = clade
    return names

def compute_clade_entropies(tree,cluster_dict,metadata_cellset):
    tree_depths               = []
    clade_names               = []
    clade_representative_ids  = []
    cladesizes                = []
    clade_stage_entropies     = []
    clade_celltype_entropies  = []

    stack = [(0, tree.clade)]
    while stack:
        depth,clade = stack.pop()
        if clade.is_terminal(): continue
        cladesize      = clade.count_terminals()
        clade_name      = clade.name
        clade_representative_id = clade.representative_id
        subcladesizes  = []
        for subclade in clade:
            subcladesize = subclade.count_terminals()
            subcladesizes.append(subcladesize)
            stage_labels = get_cluster_labels(subclade,cluster_dict,"stage",metadata_cellset)
            celltype_labels = get_cluster_labels(subclade,cluster_dict,"type",metadata_cellset)
            stack.append((depth+1,subclade))
        
        tree_depths.append(depth)
        clade_names.append(clade_name)
        clade_representative_ids.append(clade_representative_ids)
        cladesizes.append(cladesize)
        clade_stage_entropies.append(compute_entropy(stage_labels)*cladesize)
        clade_celltype_entropies.append(compute_entropy(celltype_labels)*cladesize)

    return tree_depths,clade_names,clade_representative_ids,cladesizes,clade_stage_entropies,clade_celltype_entropies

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

# for NWK
def assign_tree_depth(tree):
    stack = [(tree.clade,0)]
    while stack:
        clade,depth = stack.pop()
        clade.depth = depth
        for subclade in clade:
            stack.append((subclade,depth+1))
    return tree
    
# for DAG
def count_edges_to_node(descendents_dict, root_node):
    path_lengths = defaultdict(list)
 
    stack = [(root_node, 0)]

    while stack:
        node, depth = stack.pop()
        path_lengths[node].append(depth)
        for child in descendents_dict.get(node, []):
            stack.append((child, depth + 1))

    return dict(path_lengths)

def merge_dictionaries(*dicts):
    merged = {}
    for d in dicts:
        for key, value in d.items():
            if key in merged:
                if not isinstance(merged[key], list):
                    merged[key] = [merged[key]]
                merged[key].append(value)
            else:
                merged[key] = value
    return merged

def get_dag_descendants(graph, node):
    descendants = {node}
    stack = list(graph.get(node, [])) 
    
    while stack:
        current = stack.pop()
        if current not in descendants:
            descendants.add(current)
            stack.extend(graph.get(current, []))
    
    return descendants

def get_clade_descendants(clade):
    out = []
    stack = list(clade.clades)
    while stack:
        c = stack.pop()
        out.append(c)
        stack.extend(c.clades)
    return out