import os
import gzip
import scanpy as sc
import numba
from argparse import ArgumentParser
import numpy as np

def parse_arguments():
    parser = ArgumentParser(description="")
    parser.add_argument('-a','--adata-path',type=str,required=True,help="")
    parser.add_argument('-r','--resolution_exp',type=int,required=True,help="")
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

def leiden_clustering_resolution_screen():
    args = parse_arguments()
    
    adata_path = args.adata_path
    resolution_exp = args.resolution_exp
    threads = args.threads
    output_path = args.output_path

    sc.settings.n_jobs = threads
    numba.set_num_threads(threads)

    resolution = 2**(resolution_exp)

    model = str(os.path.basename(adata_path)).split('.')[2].split('_')[1]
    metric = str(os.path.basename(adata_path)).split('.')[3]
    target_sampling_size = int(str(os.path.basename(adata_path)).split('.')[4].split('_')[1])
    subsampling_feature_label = str(os.path.basename(adata_path).split('.')[5])
    subsampling_approach = str(os.path.basename(adata_path).split('.')[6])

    subsample_path = adata_path.replace(".h5ad",".txt.gz")
    subsample_dict = load_milk_subsample_as_dict(subsample_path)

    adata = sc.read_h5ad(adata_path)
    adata.obs_names_make_unique()
    print(f"ADATA shape: {adata.shape}",flush=True)
    label = os.path.basename(adata_path).replace(".h5ad","")

    adata.obs["leiden_resolution"] = resolution

    ids = adata.obs["soma_joinid"].astype(str).tolist()
    adata.obs["augmented_count"] = [ len(subsample_dict[cell_id]) for cell_id in ids ]
    if np.isnan(adata.obsm[f"X_{model}"]).any():
        adata = adata[~np.isnan(adata.obsm[f"X_{model}"]).any(axis=1)].copy()

    print(f'Beginning neighborhood graph computation.', flush=True)
    sc.pp.neighbors(adata,metric=metric,n_neighbors=50,use_rep=f"X_{model}")

    print(f'Beginning leiden clustering.', flush=True)
    sc.tl.leiden(adata,resolution=resolution,neighbors_key="neighbors",random_state=21)

    adata.obs["integrated_leiden"] = adata.obs["leiden"]

    adata.obs.to_csv(output_path,compression="gzip",index=False)

    print("Done!",flush=True)


if __name__ == "__main__":
    leiden_clustering_resolution_screen()