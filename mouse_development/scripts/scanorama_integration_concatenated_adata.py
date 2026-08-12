import os
import gc
import sys
import scanorama
import pandas as pd
import scanpy as sc
import anndata as ad
from argparse import ArgumentParser

def parse_arguments():
    parser = ArgumentParser(description="")
    parser.add_argument('-a','--adata-path',type=str,required=True,help="")
    parser.add_argument('-o','--output-dir',type=str,required=True,help="")
    return parser.parse_args()

def scanorama_integration():
    args = parse_arguments()

    label = os.path.basename(args.adata_path).replace(".h5ad","")
    pcs_path = os.path.join(args.output_dir,f"mouse_development.{label}.scanorama.pcs.csv.gz")
    umap_path = os.path.join(args.output_dir,f"mouse_development.{label}.scanorama.umap.csv.gz")
    integrated_path = os.path.join(args.output_dir,f"mouse_development.{label}.scanorama.h5ad")
    if os.path.exists(umap_path) and os.path.exists(pcs_path) and os.path.exists(integrated_path):
        print(f"Output files already exist!")
        print("Exiting",flush=True)
        sys.exit(0)

    adata = sc.read_h5ad(args.adata_path)
    batch_key = "donor_id"
    # adata.obs[batch_key] = [f"{stage}|{donor_id}" for stage,donor_id in zip(adata.obs["development_stage"],adata.obs["donor_id"])]

    sc.pp.normalize_total(adata)
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(adata,batch_key=batch_key)
    var_select = adata.var.highly_variable_nbatches > 0
    var_genes = var_select.index[var_select]

    adatas = [adata[adata.obs[batch_key] == batch_value][:,var_genes].copy() for batch_value in adata.obs[batch_key].unique()]
    del adata
    gc.collect()

    adatas_scanorama = scanorama.correct_scanpy(adatas)
    del adatas
    gc.collect()

    adata_corrected = ad.concat(adatas_scanorama)
    del adatas_scanorama
    gc.collect()

    sc.tl.pca(adata_corrected,n_comps=100)
    sc.pp.neighbors(adata_corrected,metric="cosine",n_neighbors=50)
    sc.tl.umap(adata_corrected,min_dist=1,spread=3.0)

    pcs_df = pd.DataFrame(adata_corrected.obsm["X_pca"])
    pcs_df.index = adata_corrected.obs_names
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

    adata_corrected.write(integrated_path,compression="gzip")

    print("Done!",flush=True)

if __name__ == "__main__":
    scanorama_integration()
