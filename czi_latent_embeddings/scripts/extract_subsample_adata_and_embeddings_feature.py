import os
import gzip
import json
import numpy as np
import pandas as pd
import scanpy as sc
import anndata as ad
from glob import glob
from argparse import ArgumentParser

def parse_arguments():
    parser = ArgumentParser(description="")
    parser.add_argument('-s','--subsample-path',type=str,required=True,help="")
    parser.add_argument('-d','--data-dir',type=str,required=True,help="")
    parser.add_argument('-m','--model',type=str,required=True,help="")
    parser.add_argument('-o','--output-path',type=str,required=True,help="")
    return parser.parse_args()

def extract_subsample_adata_and_embeddings():
    args = parse_arguments()

    # czi.version_20240701.embedding_scvi.euclidean.sample_30000.tissue.milk_celltype.replicate_001.h5ad
    # czi.version_20240701.sample_1000000.cell_type_disease.random_celltype.replicate_003.txt.gz
    embedding_label = f"embedding_{args.model}"

    with gzip.open(args.subsample_path,"rt") as handle:
        subsampled_ids = set([int(sample_id) for sample_id in handle.read().splitlines()])

    adatas = []
    pattern = os.path.join(args.data_dir,"czi.version_20240701.adata.batch_*.h5ad")
    for adata_path in sorted(glob(pattern)):
        adata = sc.read_h5ad(adata_path)
        adata = adata[adata.obs["soma_joinid"].isin(subsampled_ids)].copy()
        if adata.shape[0] > 0:
            embedding_file = os.path.basename(adata_path).replace(".h5ad",".csv.gz").replace(".adata.",f".{embedding_label}.")
            embedding_path = os.path.join(args.data_dir,args.model,embedding_file)
            embeddings_df = pd.read_csv(embedding_path,header=None,index_col=0)
            embeddings_df = embeddings_df[embeddings_df.index.isin(subsampled_ids)].copy()
            adata.obsm[f"X_{args.model}"] = embeddings_df.loc[list(adata.obs["soma_joinid"])].to_numpy()
            adatas.append(adata)
            print(os.path.basename(adata_path),adata.shape[0],flush=True)
            del embeddings_df,adata
    
    adata = ad.concat(adatas)

    adata.write(args.output_path,compression="gzip")
    print("Done!",flush=True)

if __name__ == "__main__":
    extract_subsample_adata_and_embeddings()
