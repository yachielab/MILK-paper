import os
import gzip
import scanpy as sc
from argparse import ArgumentParser

def parse_arguments():
    parser = ArgumentParser(description="")
    parser.add_argument('-a','--adata-path',type=str,required=True,help="")
    parser.add_argument('-s','--subsample-path',type=str,required=True,help="")
    parser.add_argument('-o','--output-path',type=str,required=True,help="")
    return parser.parse_args()

def umap_processing():
    args = parse_arguments()

    print(f"ADATA path: {args.adata_path}",flush=True)
    print(f"Subsample path: {args.subsample_path}",flush=True)
    print(f"Output path: {args.output_path}",flush=True)

    # czi.version_20240701.embedding_scvi.euclidean.sample_30000.tissue.milk_celltype.replicate_001.h5ad
    info = os.path.basename(args.adata_path).split(".")
    model = info[2].split("_")[1]
    metric = info[3]
    print(f"Model: {model}",flush=True)
    print(f"Metric: {metric}",flush=True)

    subsample_dict = {}
    with gzip.open(args.subsample_path,"rt") as handle:
        for line in handle:
            representative_id,group = line.strip().split("\t")
            subsample_dict[representative_id] = group.split(",")

    adata = sc.read_h5ad(args.adata_path)
    print(f"ADATA shape: {adata.shape}",flush=True)
    adata.obs["cardinality"] = [len(subsample_dict[str(sample_id)]) for sample_id in adata.obs["soma_joinid"]]

    sc.pp.neighbors(adata,metric=metric,n_neighbors=50,use_rep=f"X_{model}")
    sc.tl.umap(adata,min_dist=1.0,spread=4.0)

    adata.obs[f"umap1_{model}"] = adata.obsm["X_umap"][:,0]
    adata.obs[f"umap2_{model}"] = adata.obsm["X_umap"][:,1]

    # Unintegrated negative control
    sc.pp.normalize_total(adata)
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(adata)
    adata = adata[:,adata.var["highly_variable"]].copy()
    sc.pp.pca(adata,n_comps=100)
    sc.pp.neighbors(adata,metric=metric,n_neighbors=50,use_rep=f"X_pca")
    sc.tl.umap(adata,min_dist=1.0,spread=4.0)

    adata.obs[f"umap1_unintegrated"] = adata.obsm["X_umap"][:,0]
    adata.obs[f"umap2_unintegrated"] = adata.obsm["X_umap"][:,1]

    adata.obs.to_csv(args.output_path,compression="gzip")
    print("Done!",flush=True)

if __name__ == "__main__":
    umap_processing()
