import os
import gzip
import numpy as np
import pandas as pd
from glob import glob
from itertools import combinations
from argparse import ArgumentParser
from sklearn.cluster import AgglomerativeClustering

def parse_arguments():
    parser = ArgumentParser(description="")
    parser.add_argument('-p','--presume_dir',type=str,required=True,help="")
    return parser.parse_args()

def read_sequence_id_list(path):
    with gzip.open(path,"rt") as handle:
        ids = handle.read().splitlines()
    return ids

def all_all_matrix_construction():
    args = parse_arguments()

    id_path = os.path.join(args.presume_dir,"ids.txt.gz")
    ids     = read_sequence_id_list(id_path)
    idmap   = { seq_id:i for i,seq_id in enumerate(ids) }

    n = len(idmap)
    X = np.zeros(shape=(n,n),dtype=np.uint16)

    count = 0
    pattern = os.path.join(args.presume_dir,"batch_distances","sequences.part_*.part_*.txt.gz")
    for batch_distances_path in glob(pattern):
        print(os.path.basename(batch_distances_path),flush=True)
    
        with gzip.open(batch_distances_path,"rt") as handle:
            handle.readline()
            for line in handle:
                count += 1
                id_i,id_j,d = line.strip().split(",")
                i = idmap[id_i]
                j = idmap[id_j]
                d = int(d)
                X[i,j] = d
                X[j,i] = d
    
    # print("writing outfile...",flush=True)
    # df = pd.DataFrame(X,columns=ids)
    # outpath = os.path.join(args.presume_dir,"distance_matrix.csv.gz")
    # df.to_csv(outpath,compression="gzip",index=False)
    clusters = AgglomerativeClustering(
        n_clusters=100,
        metric="precomputed",
        linkage="complete"
    ).fit(X)

    print("  Writing clustering results...",flush=True)
    outpath = os.path.join(args.presume_dir,"clusters.txt.gz")
    with gzip.open(outpath,"wt") as handle:
        for seq_id,cluster in zip(ids,clusters.labels_):
            handle.write(f"{seq_id},{cluster}\n")
    

    print("Done!",flush=True)

if __name__ == "__main__":
    all_all_matrix_construction()
