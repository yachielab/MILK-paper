import os
import gzip
import numpy as np
import scanpy as sc
from glob import glob
from scipy.sparse import lil_matrix
from argparse import ArgumentParser


def parse_arguments():
    parser = ArgumentParser(description="")
    parser.add_argument('-s','--subsample-path',type=str,required=True,help="")
    parser.add_argument('-p','--processed-dir',type=str,required=True,help="")
    parser.add_argument('-o','--output-path',type=str,required=True,help="")
    return parser.parse_args()

def get_compiled_genes_list(processed_dir):
    compiled_genes = set()
    pattern = os.path.join(processed_dir,"*.gene_list.txt.gz")
    for path in glob(pattern):
        with gzip.open(path,"rt") as handle:
            genes = set(handle.read().splitlines())
            compiled_genes.update(genes)
    return list(compiled_genes)

def load_subsample_dict(path):
    subsample_dict = {}
    with gzip.open(path,"rt") as handle:
        for line in handle:
            representative_id,group = line.strip().split("\t")
            group = group.split(",")
            subsample_dict[representative_id] = group
    return subsample_dict

def load_distances_dict(path):
    distances_dict = {}
    try:
        with gzip.open(path,"rt") as handle:
            for line in handle:
                id_i,id_j,d = line.strip().split(",")
                distances_dict[id_j] = float(d)
    except:
        pass
    return distances_dict

def adata_construction_metacells():
    args = parse_arguments()

    print("adata_construction_metacells",flush=True)
    print(args.subsample_path,flush=True)

    organ = os.path.basename(args.subsample_path).split(".")[0]
    adata_path = os.path.join(args.processed_dir,f"{organ}.no_integration.complete.redo.h5ad")
    adata = sc.read_h5ad(adata_path)
    adata = adata.raw.to_adata()
    genes = get_compiled_genes_list(args.processed_dir)
    distances_path = args.subsample_path.replace(".replicate_001.txt.gz",".cosine_distances.csv.gz")
    subsample_dict = load_subsample_dict(args.subsample_path)
    cells = []
    for group in subsample_dict.values():
        cells.extend(group)
    adata = adata[cells][:,genes].copy()
    distances_dict = load_distances_dict(distances_path)
    if len(distances_dict) == 0:
        max_dist = 1
    else:
        max_dist = np.max(list(distances_dict.values()))
    print(adata.X.sum(axis=1))
    w = []
    index_map = {}
    for i,sample_id in enumerate(adata.obs_names):
        if sample_id in subsample_dict: # representative_id
            w.append(1)
        else:
            w.append(1-distances_dict[sample_id]/max_dist)
        index_map[sample_id] = i
    w = np.array(w).reshape(-1, 1)
    adata.X = adata.X.multiply(w).tocsr()

    n = len(subsample_dict)
    m = len(genes)
    mat = lil_matrix((n,m))
    for i,(representative_id,group) in enumerate(subsample_dict.items()):
        group_weight = np.sum(w[[index_map[sample_id] for sample_id in group]])
        mat[i] = adata[group].X.sum(axis=0).A1/group_weight

    adata_subset = adata[list(subsample_dict)]
    adata_subset.X = mat.tocsr()

    assert np.all(list(subsample_dict) == adata_subset.obs_names)

    print(f"\tWriting adata_subset to path: {args.output_path}",flush=True)
    adata_subset.write(args.output_path,compression="gzip")

    print("Done!",flush=True)

if __name__ == "__main__":
    adata_construction_metacells()
