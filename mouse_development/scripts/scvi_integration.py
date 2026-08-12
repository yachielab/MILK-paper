import os
import scvi
import numpy as np
import scanpy as sc
from argparse import ArgumentParser

def parse_arguments():
    parser = ArgumentParser(description="")
    parser.add_argument('-c','--concatenated-adata-path',type=str,required=True,help="")
    parser.add_argument('-i','--integrated-adata-path',type=str,required=True,help="")
    parser.add_argument('-m','--model-path',type=str,required=True,help="")
    return parser.parse_args()

def scvi_integrated():
    args = parse_arguments()

    adata = sc.read_h5ad(args.concatenated_adata_path)

    adata.raw = adata.copy()
    sc.pp.normalize_total(adata)
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(adata,n_top_genes=5000)
    hvgs = adata.var_names[adata.var.highly_variable]
    adata = adata.raw.to_adata()
    adata = adata[:,hvgs].copy()
    label = os.path.basename(args.concatenated_adata_path).replace(".h5ad","")
    adata.X.data = np.round(adata.X.data).astype(int)

    scvi.model.SCVI.setup_anndata(adata,batch_key="donor_id")

    model = scvi.model.SCVI(adata,n_latent=100,n_layers=2,n_hidden=256)
    model.train(max_epochs=500)

    model.save(args.model_path, overwrite=True)

    adata.obsm["X_scvi"] = model.get_latent_representation()
    # adata.obsm["X_normalized"] = model.get_normalized_expression()
    # sc.pp.neighbors(adata,metric="cosine",n_neighbors=50,use_rep="X_scvi")
    # sc.tl.umap(adata,min_dist=1)

    adata.write(args.integrated_adata_path,compression="gzip")

    print("Done!",flush=True)

if __name__ == "__main__":
    scvi_integrated()
