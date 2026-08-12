import os
import gzip
import random
import re

import scanpy as sc
import numpy as np
import pandas as pd
import random
from tqdm import tqdm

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
    node.group_size = node_dict["group_size"]
    node.iteration = node_dict["iteration"]
    node.threshold = node_dict["threshold"]
    node.representative_id = node_dict["representative_id"]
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

def lookup_by_names(tree):
    names = {}
    for clade in tree.find_clades():
        if clade.name:
            if clade.name in names:
                raise ValueError("Duplicate key: %s" % clade.name)
            names[clade.name] = clade
    return names

def lookup_internals_by_names(tree):
    names = {}
    for clade in tree.find_clades():
        if clade.group_size == 1:
            continue
        if clade.name in names:
            raise ValueError("Duplicate key: %s" % clade.name)
        names[clade.name] = clade
    return names


def compute_entropy(clusters):
    labels, uniques = pd.factorize(pd.Series(clusters))
    return entropy(np.bincount(labels)/len(clusters))