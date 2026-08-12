import os
import gzip
import random
import re
import glob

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
import scipy.stats
import itertools

import utils

def grab_all_nodes(tree):
    all_nodes = []
    for cl in tree.find_clades(order="preorder"):
        all_nodes.append(cl.name)
    return all_nodes

def parse_arguments():
    parser = ArgumentParser(description="")
    parser.add_argument('-i','--input-path',type=str,required=True,help="")
    parser.add_argument('-a','--adata-path',type=str,required=True,help="")
    parser.add_argument('-o','--output-dir',type=str,required=True,help="")
    
    return parser.parse_args()

def tree_distance_dpt_correlation_analysis():
    args = parse_arguments()
    
    input_path = args.input_path
    adata_path = args.adata_path
    output_path = os.path.join(args.output_dir,os.path.basename(adata_path).replace('.h5ad', '.treedist_devstage.csv.gz'))
    
    vertices_path = os.path.join(input_path, f"vertices.csv.gz")
    edges_path = os.path.join(input_path, f"edges.csv.gz")
    
    vertices_df = pd.read_csv(vertices_path)
    edges_df = pd.read_csv(edges_path, names=["source", "target"])
    tree = utils.construct_tree_object(vertices_df,edges_df)
    
    adata = sc.read_h5ad(adata_path)

    repid_devstage_df = sc.get.obs_df(adata, keys=["development_stage"])
    repid_devstage_dict = repid_devstage_df.to_dict()

    all_nodes = grab_all_nodes(tree)
    clades_dict = utils.lookup_by_names(tree)

    for cl in tree.find_clades():
        if cl is not tree.root:
            cl.branch_length = 1.0

    dist_df = pd.DataFrame(columns=['node1', 'node2', 'tree_distance', 'diff_dev_stage'])
    repids = list(repid_devstage_dict['development_stage'].keys())
    
    for a,b in itertools.combinations(all_nodes, 2):
        clade_a = clades_dict[a]
        clade_b = clades_dict[b]
        dist = tree.distance(clade_a, clade_b)
        devstage = None
        if (clade_a.representative_id in repids) & (clade_b.representative_id in repids):
            stage_a = int(repid_devstage_dict['development_stage'][clade_a.representative_id].split(" ")[2])
            stage_b = int(repid_devstage_dict['development_stage'][clade_b.representative_id].split(" ")[2])
            devstage = abs(stage_a-stage_b)
        r = [clade_a.name, clade_b.name, dist, devstage]
        dist_df.loc[len(dist_df)] = r

    dist_df.to_csv(output_path, index=False)

if __name__ == "__main__":
    tree_distance_dpt_correlation_analysis()