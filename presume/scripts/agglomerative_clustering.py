import os
import gzip
import numpy as np
import pandas as pd
from argparse import ArgumentParser
from sklearn.cluster import AgglomerativeClustering

def parse_arguments():
    parser = ArgumentParser(description="")
    parser.add_argument('-d','--distance_matrix_path',type=str,required=True,help="")
    parser.add_argument('-s','--sample_size',type=int,default=100,help="")
    return parser.parse_args()

def agglomerative_clustering():
    args = parse_arguments()

    print("Agglomerative clustering",flush=True)
    print(f"  Input path: {args.distance_matrix_path}",flush=True)

    print("  Loading distance matrix...",flush=True)
    df = pd.read_csv(args.distance_matrix_path,compression="gzip",index_col=None)
    ids = df.columns

    print("  Agglomerative clustering...",flush=True)
    clusters = AgglomerativeClustering(
        n_clusters=args.sample_size,
        metric="precomputed",
        linkage="complete"
    ).fit(df.to_numpy(dtype=np.uint16))

    print("  Writing clustering results...",flush=True)
    outpath = os.path.join(os.path.dirname(args.distance_matrix_path),"clusters.txt.gz")
    with gzip.open(outpath,"wt") as handle:
        for seq_id,cluster in zip(ids,clusters.labels_):
            handle.write(f"{seq_id},{cluster}\n")
    

    print("Done!",flush=True)

if __name__ == "__main__":
    agglomerative_clustering()
