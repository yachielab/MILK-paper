import os
import sys
import gzip
import numpy as np
import scanpy as sc
import pandas as pd
from glob import glob
from argparse import ArgumentParser

def parse_arguments():
    parser = ArgumentParser(description="")
    parser.add_argument('-a','--adata-path',type=str,required=True,help="")
    parser.add_argument('-l','--leiden-dir',type=str,required=True,help="")
    parser.add_argument('-o','--output-path',type=str,required=True,help="")
    return parser.parse_args()

def recompute_leiden_with_optimized_resolution():
    args = parse_arguments()

    adata = sc.read_h5ad(args.adata_path)
    label = os.path.basename(args.adata_path).replace(".h5ad","")
    feature = label.split(".")[-3].replace("_disease","")
    model = label.split(".")[2].split("_")[-1]
    metric = label.split(".")[3]

    top_resolution = None
    top_ari = -np.inf
    pattern = os.path.join(args.leiden_dir,f"{label}.leiden_resolution_*.csv.gz")
    print(f"Pattern: {pattern}",flush=True)
    pathlist = glob(pattern)
    if not pathlist:
        print("No leiden clustering files found!",flush=True)
        print("Exiting...",flush=True)
        sys.exit(0)
    for leiden_path in pathlist:
        leiden_df = pd.read_csv(leiden_path)
        resolution = leiden_df.loc[leiden_df[f"{feature}_ari"].idxmax()].leiden_resolution
        ari = leiden_df[f"{feature}_ari"].max()
        if ari > top_ari:
            top_resolution = resolution
            top_ari = ari

    print(f"Resolution: {top_resolution} (ARI: {top_ari})",flush=True)

    sc.pp.neighbors(adata,metric=metric,n_neighbors=50,use_rep=f"X_{model}")
    sc.tl.umap(adata,min_dist=1.0,spread=4.0)
    sc.tl.leiden(adata,resolution=resolution)

    with gzip.open(args.output_path,"wt") as handle:
        for sample_id,leiden in zip(adata.obs_names,adata.obs["leiden"]):
            handle.write(f"{sample_id}\t{leiden}\n")

    print("Done!",flush=True)

if __name__ == "__main__":
    recompute_leiden_with_optimized_resolution()
