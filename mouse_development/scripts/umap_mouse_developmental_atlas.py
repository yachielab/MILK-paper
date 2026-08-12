import os
import numpy as np
import pandas as pd
import scanpy as sc
from argparse import ArgumentParser

def parse_arguments():
    parser = ArgumentParser(description="")
    parser.add_argument('-a','--adata-path',type=str,required=True,help="")
    return parser.parse_args()

def umap_call():
    args = parse_arguments()

    adata = sc.read_h5ad(args.adata_path)
    sc.pp.normalize_total(adata)
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(adata,batch_key="donor_id")
    var_select = adata.var.highly_variable_nbatches > 0
    var_genes = var_select.index[var_select]
    adata = adata[:,var_genes].copy()
    sc.tl.pca(adata,n_comps=100)
    sc.pp.neighbors(adata,metric="cosine",n_neighbors=50)
    sc.tl.umap(adata,min_dist=1,spread=3.0)
    umap_df = pd.DataFrame({
        "sample_id":adata.obs_names,
        "umap1":adata.obsm["X_umap"][:,0],
        "umap2":adata.obsm["X_umap"][:,1],
        "development_stage":adata.obs["development_stage"],
        "donor_id":adata.obs["donor_id"],
        "author_cell_type":adata.obs["author_cell_type"],
        "author_major_cell_cluster":adata.obs["author_major_cell_cluster"],
    })
    output_path = args.adata_path.replace(".h5ad",".umap.csv.gz")
    umap_df.to_csv(output_path,compression="gzip",index=False)

    print("Done!",flush=True)

if __name__ == "__main__":
    umap_call()
