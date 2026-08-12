import os
import sys
import pandas as pd
import scanpy as sc
from argparse import ArgumentParser

def parse_arguments():
    parser = ArgumentParser(description="")
    parser.add_argument('-i','--adata-path',type=str,required=True,help="")
    return parser.parse_args()

def process_embryo_dataset():
    args = parse_arguments()

    print(args.adata_path,flush=True)

    output_dir = os.path.dirname(args.adata_path)

    label = os.path.basename(args.adata_path).replace(".raw.h5ad","")

    pcs_path = os.path.join(output_dir,f"{label}.pcs.csv")
    umap_path = os.path.join(output_dir,f"{label}.umap.csv.gz")
    integrated_path = os.path.join(output_dir,f"{label}.processed.h5ad")

    adata = sc.read_h5ad(args.adata_path)

    sc.pp.filter_cells(adata,min_genes=100)
    sc.pp.filter_genes(adata,min_cells=3)
    sc.pp.normalize_total(adata)
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(adata)
    adata = adata[:,adata.var["highly_variable"]].copy()
    sc.pp.pca(adata,n_comps=100)
    sc.pp.neighbors(adata,n_neighbors=50,metric="cosine")
    sc.tl.umap(adata,min_dist=0.1,n_components=2)

    pcs_df = pd.DataFrame(adata.obsm["X_pca"])
    pcs_df.index = adata.obs_names
    pcs_df.to_csv(pcs_path,header=False)

    umap_df = pd.DataFrame({
        "cell_id":adata.obs_names,
        "cell_type":adata.obs["author_cell_type"],
        "major_cell_group":adata.obs["author_major_cell_cluster"],
        "sex":adata.obs["sex"],
        "umap1":adata.obsm["X_umap"][:,0],
        "umap2":adata.obsm["X_umap"][:,1],
        "developmental_stage":adata.obs["development_stage"],
        "donor_id":adata.obs["donor_id"]
    })
    umap_df.to_csv(umap_path,compression="gzip",index=False)

    adata.write(integrated_path,compression="gzip")

    print("Done!",flush=True)

if __name__ == "__main__":
    process_embryo_dataset()
