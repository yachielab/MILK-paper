import os
import gc
import gzip
import scipy
import numpy as np
import pandas as pd
import scanpy as sc
from glob import glob
from argparse import ArgumentParser

def parse_arguments():
    parser = ArgumentParser(description="")
    parser.add_argument('-s','--subsample-path',type=str,required=True,help="")
    parser.add_argument('-p','--processed-dir',type=str,required=True,help="")
    parser.add_argument('-o','--output-path',type=str,required=True,help="")
    return parser.parse_args()

def get_compiled_genes_list(processed_dir):
    compiled_genes = set()
    pattern = os.path.join(processed_dir,"*.gene_list.txt.gz")
    for path in glob(pattern):
        with gzip.open(path,"rt") as handle:
            genes = set(handle.read().splitlines())
            compiled_genes.update(genes)
    return list(compiled_genes)

def load_subsample_dict(path):
    subsample_dict = {}
    if "random" in os.path.basename(path).replace(".txt.gz",""):
        with gzip.open(path,"rt") as handle:
            ids = handle.read().splitlines()
            for sample_id in ids:
                subsample_dict[sample_id] = [sample_id]
    else:
        with gzip.open(path,"rt") as handle:
            for line in handle:
                representative_id,group = line.strip().split("\t")
                group = group.split(",")
                subsample_dict[representative_id] = group
    return subsample_dict

def adata_construction_singlecells():
    args = parse_arguments()

    print("adata_construction_singlecells",flush=True)
    print(args.subsample_path,flush=True)
    genes = get_compiled_genes_list(args.processed_dir)
    organ = os.path.basename(args.subsample_path).split(".")[0]
    adata_path = os.path.join(args.processed_dir,f"{organ}.no_integration.complete.redo.h5ad")

    subsample_dict = load_subsample_dict(args.subsample_path)
    cells = list(subsample_dict)
    adata = sc.read_h5ad(adata_path)
    adata = adata.raw.to_adata()
    print(f"\tRaw adata: {adata.shape}",flush=True)

    adata = adata[cells,:][:,genes].copy()

    print(f"\tSubset adata: {adata.shape}",flush=True)

    print(f"\tWriting adata_subset to path: {args.output_path}",flush=True)
    adata.write(args.output_path,compression="gzip")

    print("Done!",flush=True)

if __name__ == "__main__":
    adata_construction_singlecells()
