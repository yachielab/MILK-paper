import os
import gzip
import numpy as np
import pandas as pd
import scanpy as sc
from Bio import Phylo
from argparse import ArgumentParser

import downsampling_helpers as helper

def parse_arguments():
    parser = ArgumentParser(description="")
    parser.add_argument('-m','--milk-dir',type=str,required=True,help="")
    parser.add_argument('--spread-weight',type=float,default=0.2,help="")
    parser.add_argument('--specificity-weight',type=float,default=0.7,help="")
    parser.add_argument('--cladesize-weight',type=float,default=0.1,help="")
    parser.add_argument("-c",'--outlier-cutoff',type=int,required=True,help="")
    parser.add_argument("-n",'--sample-size',type=int,required=True,help="")
    parser.add_argument('-o','--output-path',type=str,required=True,help="")
    return parser.parse_args()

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

def milk_downsampling_combined(tree,sample_size,outlier_cutoff,spread_weight,specificity_weight,cladesize_weight):
    clades,filtered_clades = helper.top_down_initial_sampling_phase(tree,30,outlier_cutoff)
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

    return stack

def downsampling_milk_combined():
    args = parse_arguments()

    print("downsampling_milk_combined")
    print(args.milk_dir,flush=True)
    print(args.sample_size,flush=True)
    print(args.outlier_cutoff,flush=True)
    print(args.output_path,flush=True)

    vertices_path = os.path.join(args.milk_dir,"output","vertices.csv.gz")
    vertices_df = pd.read_csv(vertices_path)
    edges_path = os.path.join(args.milk_dir,"output","edges.csv.gz")
    edges_df = pd.read_csv(edges_path)
    tree = helper.construct_tree_object(vertices_df,edges_df)

    clades = milk_downsampling_combined(
        tree=tree,
        sample_size=args.sample_size,
        outlier_cutoff=args.outlier_cutoff,
        spread_weight=args.spread_weight,
        specificity_weight=args.specificity_weight,
        cladesize_weight=args.cladesize_weight
    )
    with gzip.open(args.output_path,"wt") as handle:
        for clade in clades:
            representative_id = clade.representative_id
            group = [tip.representative_id for tip in clade.get_terminals()]
            handle.write(f"{representative_id}\t{','.join(group)}\n")

    print("Done!",flush=True)

if __name__ == "__main__":
    downsampling_milk_combined()
