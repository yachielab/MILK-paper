import os
import gc
import sys
import gzip
import pickle
import pandas as pd
from glob import glob
from argparse import ArgumentParser

def parse_arguments():
    parser = ArgumentParser(description="")
    parser.add_argument('-d','--data-dir',type=str,required=True,help="")
    parser.add_argument('-c','--cell-type',type=str,required=True,help="")
    parser.add_argument('-m','--cell-type-map-path',type=str,required=True,help="")
    parser.add_argument('-r','--raw-dir',type=str,required=True,help="")
    parser.add_argument('-l','--label',type=str,required=True,help="")
    parser.add_argument('-M','--model',type=str,required=True,help="")
    parser.add_argument('-o','--output-dir',type=str,required=True,help="")
    return parser.parse_args()

def extract_cell_type_embedding():
    args = parse_arguments()

    with open(args.cell_type_map_path,"rb") as handle:
        cell_type_map = pickle.load(handle)
    
    type_id = cell_type_map[args.cell_type]
    print(f"Cell type ID: {type_id}",flush=True)

    ids_path = os.path.join(args.data_dir,f"czi.version_20240701.{type_id}.ids.txt.gz")
    with gzip.open(ids_path,"rt") as handle:
        handle.readline()
        ids = { int(sample_id) for sample_id in handle.read().splitlines() }

    # for model in ["scvi","scgpt","geneformer"]:
    print(args.model,flush=True)
    output_path = os.path.join(args.output_dir,args.model,f"{args.label}.{type_id}.embedding_{args.model}.csv.gz")
    if os.path.exists(output_path):
        print("Output path {output_path} already exists!",flush=True)
        print("Exiting.",flush=True)
        sys.exit(0)
    
    dfs = []
    pattern = os.path.join(args.raw_dir,args.model,"*.csv.gz")
    pathlist = sorted(glob(pattern))
    for embedding_path in pathlist:
        embedding_df = pd.read_csv(embedding_path,index_col=0,header=None)
        dfs.append(embedding_df[embedding_df.index.isin(ids)].copy())
        del embedding_df
        gc.collect()

    df = pd.concat(dfs)
    df.to_csv(output_path,compression="gzip",header=False)
    print(f"Embeddings written to file: {output_path}",flush=True)

    print("Done!",flush=True)

if __name__ == "__main__":
    extract_cell_type_embedding()
