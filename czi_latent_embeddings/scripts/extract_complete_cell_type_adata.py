import os
import gc
import sys
import pickle
import scanpy as sc
import anndata as ad
from glob import glob
from argparse import ArgumentParser

def parse_arguments():
    parser = ArgumentParser(description="")
    parser.add_argument('-d','--data-dir',type=str,required=True,help="")
    parser.add_argument('-c','--cell-type',type=str,required=True,help="")
    parser.add_argument('-m','--cell-type-map-path',type=str,required=True,help="")
    parser.add_argument('-l','--label',type=str,required=True,help="")
    parser.add_argument('-o','--output-dir',type=str,required=True,help="")
    return parser.parse_args()

def extract_cell_type_adata():
    args = parse_arguments()

    with open(args.cell_type_map_path,"rb") as handle:
        cell_type_map = pickle.load(handle)
    
    type_id = cell_type_map[args.cell_type]
    print(f"Cell type ID: {type_id}",flush=True)

    output_path = os.path.join(args.output_dir,f"{args.label}.{type_id}.h5ad")
    if os.path.exists(output_path):
        print("Output path {output_path} already exists!",flush=True)
        print("Exiting.",flush=True)
        sys.exit(0)

    print("Iterating over partitioned ADATA files...",flush=True)
    adatas = []
    pattern = os.path.join(args.data_dir,"*.h5ad")
    pathlist = sorted(glob(pattern))
    for i,adata_path in enumerate(pathlist):
        print(f"\t{i}/{len(pathlist)}",flush=True)
        adata = sc.read_h5ad(adata_path)
        adata = adata[adata.obs["cell_type"] == args.cell_type].copy()
        if adata.shape[0] > 0:
            adatas.append(adata)
        del adata
        gc.collect()
    
    adata = ad.concat(adatas)
    adata.obs_names_make_unique()

    print(f"{adata.shape[0]} {args.cell_type}(s)",flush=True)

    adata.write(output_path,compression="gzip")

    print("Done!",flush=True)

if __name__ == "__main__":
    extract_cell_type_adata()
