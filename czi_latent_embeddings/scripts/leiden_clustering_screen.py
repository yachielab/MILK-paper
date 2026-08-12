import os
import gzip
import numba
import numpy as np
import scanpy as sc
from argparse import ArgumentParser

def parse_arguments():
    parser = ArgumentParser(description="")
    parser.add_argument('-a','--adata-path',type=str,required=True,help="")
    parser.add_argument('-r','--resolution',type=int,required=True,help="")
    parser.add_argument('-t','--threads',type=int,required=True,help="")
    parser.add_argument('-o','--output-path',type=str,required=True,help="")
    return parser.parse_args()

def load_milk_subsample_as_dict(path):
    subsample_dict = {}
    with gzip.open(path,"rt") as handle:
        for line in handle:
            representative_id,group = line.strip().split("\t")
            subsample_dict[representative_id] = group.split(",")
    return subsample_dict

def leiden_clustering():
    args = parse_arguments()

    resolution = 2**(args.resolution-6)
    sc.settings.n_jobs = args.threads
    numba.set_num_threads(args.threads) 

    label = os.path.basename(args.adata_path).replace(".h5ad","")
    subsample_path = args.adata_path.replace(".h5ad",".txt.gz")
    info = label.split(".")
    model = info[2].split("_")[1]
    metric = info[3]
    subsampling_approach = info[6]
    adata = sc.read_h5ad(args.adata_path)
    if subsampling_approach.startswith("random_"):
        subsample_dict = { cell_id:[cell_id] for cell_id in adata.obs["soma_joinid"].astype(str) }
        metric = "euclidean"
    else:
        subsample_dict = load_milk_subsample_as_dict(subsample_path)
    adata.obs["leiden_resolution"] = resolution
    ids = adata.obs["soma_joinid"].astype(str).tolist()
    adata.obs["augmented_count"] = [ len(subsample_dict[cell_id]) for cell_id in ids ]
    if np.isnan(adata.obsm[f"X_{model}"]).any():
        adata = adata[~np.isnan(adata.obsm[f"X_{model}"]).any(axis=1)].copy()

    sc.pp.neighbors(adata,metric=metric,n_neighbors=50,use_rep=f"X_{model}")
    sc.tl.leiden(adata,resolution=resolution,neighbors_key="neighbors",random_state=21)
    adata.obs["integrated_leiden"] = adata.obs["leiden"]

    sc.pp.normalize_total(adata)
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(adata, n_top_genes=5000)
    hvgs = adata.var_names[adata.var.highly_variable]
    adata = adata[:,hvgs].copy()
    sc.pp.pca(adata,n_comps=100)
    sc.pp.neighbors(adata,metric=metric,n_neighbors=50,use_rep="X_pca")
    sc.tl.leiden(adata,resolution=resolution,neighbors_key="neighbors",random_state=21)
    adata.obs["unintegrated_leiden"] = adata.obs["leiden"]
    adata.obs = adata.obs.drop(columns=["leiden"])

    adata.obs.to_csv(args.output_path,compression="gzip",index=False)

    print("Done!",flush=True)

if __name__ == "__main__":
    leiden_clustering()
