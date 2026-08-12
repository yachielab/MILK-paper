import os
import umap
import scanpy as sc
import anndata as ad
from argparse import ArgumentParser

def parse_arguments():
    parser = ArgumentParser(description="")
    parser.add_argument('-q','--query-adata-path',type=str,required=True,help="")
    parser.add_argument('-r','--reference-adata-path',type=str,required=True,help="")
    parser.add_argument('-o','--output-path',type=str,required=True,help="")
    return parser.parse_args()

def umap_projection_of_query_to_reference():
    args = parse_arguments()

    ref_adata = sc.read_h5ad(args.reference_adata_path)
    query_adata = sc.read_h5ad(args.query_adata_path)

    print(f"\tReference adata shape: {ref_adata.shape}",flush=True)
    print(f"\tQuery adata shape:     {query_adata.shape}",flush=True)

    ref_adata.obs["scvi_mapping_label"] = "reference"
    query_adata.obs["scvi_mapping_label"] = "query"

    umap_model = umap.UMAP(
        n_neighbors=50,
        min_dist=1,
        metric="cosine"
    ).fit(ref_adata.obsm["X_scvi"])
    ref_adata.obsm["X_umap"] = umap_model.embedding_
    query_adata.obsm["X_umap"] = umap_model.transform(query_adata.obsm["X_scvi"])

    adata = ad.concat([ref_adata,query_adata])
    adata.obs["umap1"] = adata.obsm["X_umap"][:,0]
    adata.obs["umap2"] = adata.obsm["X_umap"][:,1]

    adata.obs.to_csv(args.output_path,compression="gzip")

    print("Done!",flush=True)

if __name__ == "__main__":
    umap_projection_of_query_to_reference()
