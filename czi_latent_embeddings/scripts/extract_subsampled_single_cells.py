import os
import sys
import gzip
import scanpy as sc
from argparse import ArgumentParser

def parse_arguments():
    parser = ArgumentParser(description="")
    parser.add_argument('-s','--subsample-path',type=str,required=True,help="")
    parser.add_argument('-e','--embeddings-path',type=str,required=True,help="")
    parser.add_argument('-a','--adata-path',type=str,required=True,help="")
    return parser.parse_args()

def load_subsample_dictionary(path):
    subsample_dict = {}
    with gzip.open(path,"rt") as handle:
        for line in handle:
            representative_id,group = line.strip().split("\t")
            subsample_dict[int(representative_id)] = group.split(",")
    return subsample_dict

def extract_subsampled_cell_types_single_cells():
    args = parse_arguments()

    subsample_adata_path = args.subsample_path.replace(".subsample.txt.gz",".h5ad")
    subsample_embeddings_path = args.subsample_path.replace(".subsample.txt.gz",".csv.gz")
    print(f"Subsample ADATA path: {subsample_adata_path}",flush=True)
    print(f"Subsample embeddings path: {subsample_embeddings_path}",flush=True)
    if os.path.exists(subsample_adata_path) and os.path.exists(subsample_embeddings_path):
        print("Output files already exist! Exiting.",flush=True)
        sys.exit(0)

    subsample_dict = load_subsample_dictionary(args.subsample_path)

    try:
        adata = sc.read_h5ad(args.adata_path)
        print(f"ADATA shape (before): {adata.shape}",flush=True)
        adata = adata[adata.obs["soma_joinid"].isin(subsample_dict)].copy()
        print(f"ADATA shape (after): {adata.shape}",flush=True)
        adata.write(subsample_adata_path,compression="gzip")
    except:
        print("Warning: Unable to extract ADATA subsample!",flush=True)
        pass

    embeddings = []
    with gzip.open(args.embeddings_path,"rt") as handle:
        for line in handle:
            sample_id = int(line.strip().split(",")[0])
            if sample_id in subsample_dict:
                embeddings.append(line)

    assert len(embeddings) == len(subsample_dict)
    with gzip.open(subsample_embeddings_path,"wt") as handle:
        for embedding in embeddings:
            handle.write(embedding)

    print("Done!",flush=True)

if __name__ == "__main__":
    extract_subsampled_cell_types_single_cells()
