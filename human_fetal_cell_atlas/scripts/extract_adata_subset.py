import os
# import sys
import gzip
import random
# import math
import numpy as np
import pandas as pd
import scanpy as sc
from pathlib import Path
# import seaborn as sns
# import matplotlib.pyplot as plt
from Bio import Phylo
from argparse import ArgumentParser
from collections import defaultdict

def parse_arguments():
    parser = ArgumentParser(description="")
    parser.add_argument('-i','--input-dir',type=str,required=True,help="")
    parser.add_argument('--spread-weight',type=float,default=0.2,help="")
    parser.add_argument('--specificity-weight',type=float,default=0.7,help="")
    parser.add_argument('--cladesize-weight',type=float,default=0.1,help="")
    parser.add_argument('-p','--processed-dir',type=str,required=True,help="")
    # parser.add_argument('-f','--figs-dir',type=str,required=True,help="")
    # parser.add_argument('-l','--label',type=str,required=True,help="")
    parser.add_argument('-o','--output_dir',type=str,required=True,help="")
    return parser.parse_args()

def instantiate_tree(tree,vertices_df):
    treedepths = tree.depths(unit_branch_lengths=True)
    for clade in tree.find_clades():
        row = vertices_df.loc[clade.name]
        clade.representative_id = row.representative_id
        clade.group_size = row.group_size
        # assert clade.group_size == clade.count_terminals()
        clade.iteration = row.iteration
        clade.depth = treedepths[clade]
        clade.threshold = row.threshold
        clade.spread = row.spread
        clade.specificity = row.specificity
        clade.resolution = row.resolution
    return

def top_down_initial_sampling_phase(tree,sample_size,outlier_cutoff):
    # print("\tInitial top-down sampling phase...")
    # print(f"\t\tSample size: {sample_size}\n\t\tOutlier cutoff: {outlier_cutoff}")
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
    # print(f"\t\tResults: {len(clades)} clades; {len(filtered_clades)} filtered")
    return clades,filtered_clades

def get_cell_types_dictionary(adata):
    celltypes_dict = defaultdict(list)
    for representative_id,cell_type in zip(adata.obs_names,adata.obs["Main_cluster_name"]):
        celltypes_dict[cell_type].append(representative_id)
    return celltypes_dict

def random_downsampling_per_celltype(adata,sample_size):
    cutoff = sample_size//adata.obs["cell_type"].nunique()
    celltypes_dict = get_cell_types_dictionary(adata)

    sampled_ids = set()
    for cell_type,cell_list in celltypes_dict.items():
        if len(cell_list) <= cutoff:
            sampled_ids.update(cell_list)
        else:
            sampled_ids.update(random.sample(cell_list,cutoff))

    if len(sampled_ids) < sample_size:
        ids = [sample_id for sample_id in adata.obs_names if sample_id not in sampled_ids]
        random.shuffle(ids)
        m = sample_size-len(sampled_ids)
        sampled_ids.update(ids[:m])

    return sampled_ids

def milk_downsampling_unbiased(tree,sample_size,outlier_cutoff):
    # print("Milk: unbiased downsampling")
    clades,filtered_clades = top_down_initial_sampling_phase(tree,sample_size,outlier_cutoff)
    return { clade.representative_id for clade in clades }

def milk_downsampling_cladesize(tree,sample_size,outlier_cutoff,expansion_proportion=0.50):
    """ Prioritize breaking down larger clades
    """
    # print("Milk: clade size-prioritized downsampling")
    # TODO: downsample to a smaller amount! and then expand phase
    initial_phase_proportion = round(sample_size*(1-expansion_proportion))
    clades,filtered_clades = top_down_initial_sampling_phase(tree,initial_phase_proportion,outlier_cutoff)

    stack = sorted(clades,key=lambda clade: clade.group_size)[::-1]
    while stack and (len(stack) < sample_size):
        clade = stack.pop(0)
        if clade.is_terminal():
            stack.append(clade)
        else:
            stack.extend(clade.clades)
        stack = sorted(stack, key=lambda clade: clade.group_size)[::-1]

    n = len(stack)
    if n < sample_size:
        m = sample_size-n
        # print(f"\t\tAdding {m} filtered cells")
        filtered_clades = sorted(filtered_clades,key=lambda clade: clade.group_size)[::-1]
        stack.extend(filtered_clades[m:])

    return { clade.representative_id for clade in stack }

def milk_downsampling_spread(tree,sample_size,outlier_cutoff,expansion_proportion=0.50):
    """ Prioritize breaking down clades with tighter spread
    """
    # print("Milk: spread-prioritized downsampling")
    # TODO: downsample to a smaller amount! and then expand phase
    clades,filtered_clades = top_down_initial_sampling_phase(tree,round(sample_size*(1-expansion_proportion)),outlier_cutoff)
    stack = sorted(clades,key=lambda clade: (np.isnan(clade.spread),clade.spread))
    while stack and (len(stack) < sample_size):
        clade = stack.pop(0)
        if clade.is_terminal():
            stack.append(clade)
        else:
            stack.extend(clade.clades)
        stack = sorted(stack, key=lambda clade: (np.isnan(clade.spread),clade.spread))

    n = len(stack)
    if n < sample_size:
        m = sample_size-n
        # print(f"\t\tAdding {m} filtered cells")
        filtered_clades = sorted(filtered_clades,key=lambda clade: (np.isnan(clade.spread),clade.spread))
        stack.extend(filtered_clades[m:])

    return { clade.representative_id for clade in stack }

def milk_downsampling_specificity(tree,sample_size,outlier_cutoff,expansion_proportion=0.50):
    """ Prioritize breaking down clades with lower specificity (non-intuitive)
    """
    # print("Milk: specificity-prioritized downsampling")
    # TODO: downsample to a smaller amount! and then expand phase
    clades,filtered_clades = top_down_initial_sampling_phase(tree,round(sample_size*(1-expansion_proportion)),outlier_cutoff)
    stack = sorted(clades,key=lambda clade: (np.isnan(clade.specificity),clade.specificity))
    while stack and (len(stack) < sample_size):
        clade = stack.pop(0)
        if clade.is_terminal():
            stack.append(clade)
        else:
            stack.extend(clade.clades)
        stack = sorted(stack, key=lambda clade: (np.isnan(clade.specificity),clade.specificity))

    n = len(stack)
    if n < sample_size:
        m = sample_size-n
        # print(f"\t\tAdding {m} filtered cells")
        filtered_clades = sorted(filtered_clades,key=lambda clade: (np.isnan(clade.specificity),clade.specificity))
        stack.extend(filtered_clades[m:])

    return { clade.representative_id for clade in stack }

def compute_spreads(clades):
    spreads = np.array([clade.spread for clade in clades])
    if np.all(np.isnan(spreads)):
        return spreads
    min_spread = np.nanmin(spreads)
    max_spread = np.nanmax(spreads)
    if max_spread == min_spread:
        return np.zeros_like(spreads)
    return np.abs(np.subtract(np.divide(np.subtract(spreads,min_spread),max_spread-min_spread),1))

def compute_specificities(clades):
    specificities = np.array([clade.specificity for clade in clades])
    if np.all(np.isnan(specificities)):
        return specificities
    min_specificity = np.nanmin(specificities)
    max_specificity = np.nanmax(specificities)
    if max_specificity == min_specificity:
        return np.zeros_like(specificities)
    return np.abs(np.subtract(np.divide(np.subtract(specificities,min_specificity),max_specificity-min_specificity),1))

def compute_cladesizes(clades):
    cladesizes = np.array([clade.group_size for clade in clades])
    if np.all(np.isnan(cladesizes)):
        return cladesizes
    min_cladesize = np.min(cladesizes)
    max_cladesize = np.max(cladesizes)
    if max_cladesize == min_cladesize:
        return np.zeros_like(cladesizes)
    return np.divide(np.subtract(cladesizes,min_cladesize),max_cladesize-min_cladesize)

def compute_scores(clades,spread_weight,specificity_weight,cladesize_weight):
    spreads       = compute_spreads(clades)
    specificities = compute_specificities(clades)
    cladesizes    = compute_cladesizes(clades)
    scores = []
    for i in range(len(clades)):
        score = cladesizes[i]*cladesize_weight
        if not np.isnan(spreads[i]):
            score += spreads[i]*spread_weight
        if not np.isnan(specificities[i]):
            score += specificities[i]*specificity_weight
        scores.append(score)
    return np.array(scores)

def milk_downsampling_combined(tree,sample_size,outlier_cutoff,spread_weight,specificity_weight,cladesize_weight,expansion_proportion=0.5):
    clades,filtered_clades = top_down_initial_sampling_phase(tree,round(sample_size*(1-expansion_proportion)),outlier_cutoff)
    scores = compute_scores(clades,spread_weight,specificity_weight,cladesize_weight)
    stack = [clades[i] for i in np.argsort(scores)[::-1]]
    while stack and (len(stack) < sample_size):
        clade = stack.pop(0)
        if clade.is_terminal():
            stack.append(clade)
        else:
            stack.extend(clade.clades)
        scores = compute_scores(stack,spread_weight,specificity_weight,cladesize_weight)
        stack = [stack[i] for i in np.argsort(scores)[::-1]]

    if len(stack) < sample_size:
        scores = compute_scores(filtered_clades,spread_weight,specificity_weight,cladesize_weight)
        filtered_clades = [filtered_clades[i] for i in np.argsort(scores)[::-1]]
        stack.extend(filtered_clades[sample_size-len(stack):])

    return { clade.representative_id for clade in stack }

def downsampling_visualization():
    args = parse_arguments()


    print("Done!",flush=True)

if __name__ == "__main__":
    downsampling_visualization()
