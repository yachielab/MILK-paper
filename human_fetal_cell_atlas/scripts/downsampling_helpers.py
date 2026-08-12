import numpy as np
import pandas as pd
from Bio.Phylo.BaseTree import Tree,Clade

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

def top_down_initial_sampling_phase(tree,sample_size,outlier_cutoff):
    clades = [tree.clade]
    filtered_clades = []
    while clades and (len(clades) < sample_size):
        clade = clades.pop(0)
        if clade.group_size >= outlier_cutoff:
            if clade.is_terminal():
                clades.append(clade)
            else:
                clades.extend(clade.clades)
        else:
            filtered_clades.append(clade)
    return clades,filtered_clades