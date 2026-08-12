import os
import sys
import pandas as pd
import scanpy as sc
import matplotlib.pyplot as plt
from argparse import ArgumentParser

def parse_arguments():
    parser = ArgumentParser(description="")
    parser.add_argument('-a','--adata-path',type=str,required=True,help="")
    parser.add_argument('-f','--figs-dir',type=str,required=True,help="")
    parser.add_argument('-p','--processed-dir',type=str,required=True,help="")
    return parser.parse_args()


def no_integration_visualization():
    args = parse_arguments()

    label = os.path.basename(args.adata_path).split(".")[1]
    fig_path = os.path.join(args.figs_dir,f"mouse_development.{label}.no_integration.png")
    pcs_path = os.path.join(args.processed_dir,f"mouse_development.{label}.no_integration.csv.gz")
    processed_adata_path = os.path.join(args.processed_dir,f"mouse.development.{label}.no_integration.processed.h5ad")
    if os.path.exists(fig_path) and os.path.exists(pcs_path) and os.path.exists(processed_adata_path):
        print(f"Output files already exist!\n{fig_path}\n{pcs_path}\n{processed_adata_path}")
        sys.exit(0)


    adata = sc.read_h5ad(args.adata_path)
    sc.pp.filter_cells(adata,min_genes=100)
    sc.pp.filter_genes(adata,min_cells=3)
    sc.pp.normalize_total(adata)
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(adata)
    adata = adata[:,adata.var["highly_variable"]]

    sc.pp.pca(adata,n_comps=100)
    sc.pp.neighbors(adata,n_neighbors=50,metric="cosine")
    sc.tl.umap(adata,min_dist=0.1,n_components=2)

    sc.pl.umap(adata,color=["disease","cell_type","tissue_type","author_experimental_id","sex","author_major_cell_cluster","author_cell_type","donor_id"],ncols=1,show=False)
    plt.savefig(fig_path,dpi=300,bbox_inches="tight")

    pcs_df = pd.DataFrame(adata.obsm["X_pca"])
    pcs_df.index = adata.obs_names
    pcs_df.to_csv(pcs_path,compression="gzip",header=False)

    adata.write(processed_adata_path,compression="gzip")

    print("Done!",flush=True)

if __name__ == "__main__":
    no_integration_visualization()
