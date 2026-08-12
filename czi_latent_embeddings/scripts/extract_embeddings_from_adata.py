import os
import pandas as pd
import scanpy as sc
from argparse import ArgumentParser

def parse_arguments():
    parser = ArgumentParser(description="")
    parser.add_argument('-a','--adata-path',type=str,required=True,help="")
    parser.add_argument('-m','--model',type=str,required=True,help="")
    parser.add_argument('-o','--output-path',type=str,required=True,help="")
    return parser.parse_args()

def extract_embeddings_from_adata():
    args = parse_arguments()

    info = os.path.basename(args.adata_path).replace(".h5ad","").split(".")
    # embedding_label = info[2]
    # model = embedding_label.split("_")[1]

    adata = sc.read_h5ad(args.adata_path)

    embeddings_df = pd.DataFrame(adata.obsm[f"X_{args.model}"],index=adata.obs["soma_joinid"])

    print(f"Embeddings: {embeddings_df.shape}",flush=True)

    embeddings_df.to_csv(args.output_path,index=True,header=False)
    print("Done!",flush=True)

if __name__ == "__main__":
    extract_embeddings_from_adata()
