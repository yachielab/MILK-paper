import os
import gc
import sys
import gzip
import pickle
import scanpy as sc
import anndata as ad
from glob import glob
from argparse import ArgumentParser

def parse_arguments():
    parser = ArgumentParser(description="")
    parser.add_argument('-d','--data-dir',type=str,required=True,help="")
    parser.add_argument('-s','--subsample-path',type=str,required=True,help="")
    parser.add_argument('-o','--output-path',type=str,required=True,help="")
    return parser.parse_args()

def load_subsample_dictionary(path):
    subsample_dict = {}
    with gzip.open(path,"rt") as handle:
        for line in handle:
            representative_id,group = line.strip().split("\t")
            subsample_dict[int(representative_id)] = group.split(",")
    return subsample_dict

def extract_subsampled_cell_type_adata():
    args = parse_arguments()

    subsample_dict = load_subsample_dictionary(args.subsample_path)

    print("Iterating over partitioned ADATA files...",flush=True)
    adatas = []
    pattern = os.path.join(args.data_dir,"*.h5ad")
    pathlist = sorted(glob(pattern))
    for i,adata_path in enumerate(pathlist):
        print(f"\t{i+1}/{len(pathlist)}",flush=True)
        adata = sc.read_h5ad(adata_path)
        adata = adata[adata.obs["soma_joinid"].isin(subsample_dict)].copy()
        if adata.shape[0] > 0:
            adatas.append(adata)
        del adata
        gc.collect()
    
    adata = ad.concat(adatas)
    adata.obs_names_make_unique()

    print(f"{adata.shape[0]} cells",flush=True)

    adata.write(args.output_path,compression="gzip")

    print("Done!",flush=True)

if __name__ == "__main__":
    extract_subsampled_cell_type_adata()
