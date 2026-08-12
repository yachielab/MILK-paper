import os
import sys
import scanorama
import pandas as pd
import scanpy as sc
import anndata as ad
import matplotlib.pyplot as plt
from argparse import ArgumentParser

def parse_arguments():
    parser = ArgumentParser(description="")
    parser.add_argument('-a','--adata-path',type=str,required=True,help="")
    parser.add_argument('-f','--figs-dir',type=str,required=True,help="")
    parser.add_argument('-p','--processed-dir',type=str,required=True,help="")
    return parser.parse_args()

def scanorama_integration():
    args = parse_arguments()

    label = os.path.basename(args.adata_path).split(".")[1]
    fig_path = os.path.join(args.figs_dir,f"mouse_development.{label}.scanorama_integration.png")
    pcs_path = os.path.join(args.processed_dir,f"mouse_development.{label}.scanorama_integration.csv.gz")
    if os.path.exists(fig_path) and os.path.exists(pcs_path):
        print(f"Output files already exist!\n{fig_path}\n{pcs_path}")
        sys.exit(0)

    adata = sc.read_h5ad(args.adata_path)
    sc.pp.filter_cells(adata,min_genes=100)
    sc.pp.filter_genes(adata,min_cells=3)
    sc.pp.normalize_total(adata)
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(adata,batch_key="donor_id")

    var_select = adata.var.highly_variable_nbatches > 0
    var_genes = var_select.index[var_select]
    adatas = [adata[adata.obs["donor_id"] == batch_value][:,var_genes] for batch_value in adata.obs["donor_id"].unique()]
    adatas_scanorama = scanorama.correct_scanpy(adatas)
    adata_corrected = ad.concat(adatas_scanorama)

    sc.tl.pca(adata_corrected,n_comps=100)
    sc.pp.neighbors(adata_corrected,metric="cosine",n_neighbors=50)
    sc.tl.umap(adata_corrected,min_dist=0.1,n_components=2)

    sc.pl.umap(adata_corrected,color=["disease","cell_type","tissue_type","author_experimental_id","sex","author_major_cell_cluster","author_cell_type","donor_id"],ncols=1,show=False)
    plt.savefig(fig_path,dpi=300,bbox_inches="tight")

    pcs_df = pd.DataFrame(adata_corrected.obsm["X_pca"])
    pcs_df.index = adata_corrected.obs_names
    pcs_df.to_csv(pcs_path,compression="gzip",header=False)

    print("Done!",flush=True)

if __name__ == "__main__":
    scanorama_integration()
