import os
import gzip
import scanpy as sc
from argparse import ArgumentParser

def parse_arguments():
    parser = ArgumentParser(description="")
    parser.add_argument('-s','--subsample-path',type=str,required=True,help="")
    parser.add_argument('-d','--data-dir',type=str,required=True,help="")
    return parser.parse_args()

def load_subsample_dict(path):
    subsample_dict = {}
    if "random" in os.path.basename(path).replace(".txt.gz",""):
        with gzip.open(path,"rt") as handle:
            ids = handle.read().splitlines()
            for sample_id in ids:
                subsample_dict[sample_id] = [sample_id]
    else:
        with gzip.open(path,"rt") as handle:
            for line in handle:
                representative_id,group = line.strip().split("\t")
                group = group.split(",")
                subsample_dict[representative_id] = group
    return subsample_dict

def extract_adata_subset():
    args = parse_arguments()

    print(args.subsample_path,flush=True)

    subsample_dict = load_subsample_dict(args.subsample_path)
    subsampled_ids = set(subsample_dict)

    developmental_stage = os.path.basename(args.subsample_path).split(".")[1]
    adata_path = os.path.join(args.data_dir,f"mouse_development.{developmental_stage}.h5ad")
    adata = sc.read_h5ad(adata_path)
    print(adata.shape,flush=True)

    adata = adata[adata.obs_names.isin(subsampled_ids)].copy()

    outpath = args.subsample_path.replace(".txt.gz",".h5ad")
    adata.write(outpath,compression="gzip")

    print(outpath,flush=True)
    print(adata.shape,flush=True)

    print("Done!",flush=True)

if __name__ == "__main__":
    extract_adata_subset()
