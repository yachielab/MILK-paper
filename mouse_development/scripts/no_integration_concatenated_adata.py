import os
import sys
import pandas as pd
import scanpy as sc
from argparse import ArgumentParser

def parse_arguments():
    parser = ArgumentParser(description="")
    parser.add_argument('-a','--adata-path',type=str,required=True,help="")
    parser.add_argument('-o','--output-dir',type=str,required=True,help="")
    return parser.parse_args()

def no_integration():
    args = parse_arguments()

    print(args.adata_path,flush=True)

    label = os.path.basename(args.adata_path).replace(".h5ad","")
    pcs_path = os.path.join(args.output_dir,f"mouse_development.{label}.no_integration.pcs.csv.gz")
    umap_path = os.path.join(args.output_dir,f"mouse_development.{label}.no_integration.umap.csv.gz")
    integrated_path = os.path.join(args.output_dir,f"mouse_development.{label}.no_integration.h5ad")
    # if os.path.exists(umap_path) and os.path.exists(pcs_path) and os.path.exists(integrated_path):
    #     print(f"Output files already exist!")
    #     print("Exiting",flush=True)
    #     sys.exit(0)

    adata = sc.read_h5ad(args.adata_path)
    batch_key = "development_stage"
    # adata.obs[batch_key] = [f"{stage}|{donor_id}" for stage,donor_id in zip(adata.obs["development_stage"],adata.obs["donor_id"])]

    sc.pp.normalize_total(adata)
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(adata,batch_key=batch_key)
    var_select = adata.var.highly_variable_nbatches > 0
    var_genes = var_select.index[var_select]
    adata = adata[:,var_genes].copy()

    print(adata.shape,flush=True)

    sc.tl.pca(adata,n_comps=100)
    sc.pp.neighbors(adata,metric="cosine",n_neighbors=50)
    sc.tl.umap(adata,min_dist=1)

    pcs_df = pd.DataFrame(adata.obsm["X_pca"])
    pcs_df.index = adata.obs_names
    pcs_df.to_csv(pcs_path,compression="gzip",header=False)

    umap_df = pd.DataFrame({
        "id":adata.obs_names,
        "cell_type":adata.obs["cell_type"],
        "umap1":adata.obsm["X_umap"][:,0],
        "umap2":adata.obsm["X_umap"][:,1],
        "developmental_stage":adata.obs["development_stage"],
        "donor_id":adata.obs["donor_id"]
    })
    umap_df.to_csv(umap_path,compression="gzip",index=False)

    adata.write(integrated_path,compression="gzip")

    print("Done!",flush=True)

if __name__ == "__main__":
    no_integration()
