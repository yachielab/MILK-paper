import os
import gzip
import random
import scanpy as sc
import numpy as np
import pandas as pd
from glob import glob
from argparse import ArgumentParser

def parse_arguments():
    parser = ArgumentParser(description="")
    parser.add_argument('-a','--adata-path',type=str,required=True,help="")
    parser.add_argument('-p','--processed-dir',type=str,required=True,help="")
    parser.add_argument('-u','--unnormalized',type=str,required=True,help="")
    parser.add_argument('-o','--output-path',type=str,required=True,help="")
    return parser.parse_args()

def compute_objective_max_log1p(X):
    return np.sum(np.log1p(np.max(X,axis=0)))

def compute_objective_var_log1p(X):
    mean = X.mean(axis=0).A.flatten()
    mean_of_squares = (X.multiply(X)).mean(axis=0).A.flatten()
    variance = mean_of_squares - mean**2
    return np.sum(np.log1p(variance))

def compute_objective_sum_log1p(X):
    return np.sum(np.log1p(np.sum(X,axis=0)))

def compute_objective_max_sqrt(X):
    return np.sum(np.sqrt(np.max(X,axis=0)))

def compute_objective_sum_sqrt(X):
    return np.sum(np.sqrt(np.sum(X,axis=0)))

def compute_objective_var_sqrt(X):
    mean = X.mean(axis=0).A.flatten()
    mean_of_squares = (X.multiply(X)).mean(axis=0).A.flatten()
    variance = mean_of_squares - mean**2
    return np.sum(np.sqrt(variance))

def submodular_optimization_subsample_analysis():
    args = parse_arguments()

    print(f"ADATA path: {args.adata_path}",flush=True)
    print(f"Processed directory: {args.processed_dir}",flush=True)
    print(f"Un-normalized adata? {args.unnormalized}",flush=True)
    print(f"Output path: {args.output_path}",flush=True)

    results_dict = {
        "organ":[],
        "filename":[],
        "obj_sum_log1p":[],
        "obj_max_log1p":[],
        "obj_var_log1p":[],
        "obj_sum_sqrt":[],
        "obj_max_sqrt":[],
        "obj_var_sqrt":[],
        "dataset_size":[],
        "n_cells_per_celltype":[],
        "cell_type":[],
    }

    organ = os.path.basename(args.adata_path).split(".")[0]
    genes_path = os.path.join(args.processed_dir,f"{organ}.no_integration.gene_list.txt.gz")
    print(f"Genes path: {genes_path}",flush=True)
    with gzip.open(genes_path,"rt") as handle:
        genes = handle.read().splitlines()
        print(f"{len(genes)} genes",flush=True)
    geneset = set(genes)

    adata = sc.read_h5ad(args.adata_path)
    adata = adata[adata.obs["Main_cluster_name"] != "nan"].copy()
    adata = adata[~adata.obs["Main_cluster_name"].isna()].copy()
    adata = adata[:,genes].copy()

    print(np.unique(adata.X[0].A),flush=True)
    if args.unnormalized == "yes":
        print(f"Normalizing and log1p transforming read counts...",flush=True)
        sc.pp.normalize_total(adata)
        sc.pp.log1p(adata)
    else:
        print("Already normalized!",flush=True)

    assert geneset == set(adata.var_names)

    print(f"Adata: {adata.shape}",flush=True)

    for cell_type in adata.obs["Main_cluster_name"].unique():
        print(f"\tCell type: {cell_type}",flush=True)
        X = adata[adata.obs["Main_cluster_name"] == cell_type].X
    
        obj_sum_log1p = compute_objective_sum_log1p(X)
        obj_max_log1p = compute_objective_max_log1p(X)
        obj_var_log1p = compute_objective_var_log1p(X)
        obj_sum_sqrt  = compute_objective_sum_sqrt(X)
        obj_max_sqrt  = compute_objective_max_sqrt(X)
        obj_var_sqrt  = compute_objective_var_sqrt(X)
    
        results_dict["organ"].append(organ)
        results_dict["filename"].append(os.path.basename(args.adata_path).replace(".h5ad",""))
        results_dict["obj_sum_log1p"].append(obj_sum_log1p)
        results_dict["obj_max_log1p"].append(obj_max_log1p)
        results_dict["obj_var_log1p"].append(obj_var_log1p)
        results_dict["obj_sum_sqrt"].append(obj_sum_sqrt)
        results_dict["obj_max_sqrt"].append(obj_max_sqrt)
        results_dict["obj_var_sqrt"].append(obj_var_sqrt)
        results_dict["dataset_size"].append(adata.shape[0])
        results_dict["n_cells_per_celltype"].append(X.shape[0])
        results_dict["cell_type"].append(cell_type)

    results_df = pd.DataFrame(results_dict)
    results_df.to_csv(args.output_path,compression="gzip",index=False)

    print("Done!",flush=True)

if __name__ == "__main__":
    submodular_optimization_subsample_analysis()
