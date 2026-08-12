import os
import gc
import bz2
import gzip
import pickle
import numpy as np
import pandas as pd
import scanpy as sc
from collections import defaultdict
from argparse import ArgumentParser
from sklearn.decomposition import IncrementalPCA

def parse_arguments():
    parser = ArgumentParser(description="")
    parser.add_argument('-a','--adata-path',type=str,required=True,help="")
    parser.add_argument('-p','--processed-dir',type=str,required=True,help="")
    parser.add_argument('-u','--unnormalized',type=str,required=True,help="")
    parser.add_argument('-r','--regulons-path',type=str,required=True,help="")
    parser.add_argument('-c','--chunk-size',type=int,default=100_000,help="")
    parser.add_argument('-o','--output-path',type=str,required=True,help="")
    return parser.parse_args()

def regulon_covariance_analysis():
    args = parse_arguments()

    organ = os.path.basename(args.adata_path).split(".")[0]
    print(f"Organ: {organ}",flush=True)

    genes_path = os.path.join(args.processed_dir,f"{organ}.no_integration.gene_list.txt.gz")
    with gzip.open(genes_path,"rt") as handle:
        genes = handle.read().splitlines()
        print(f"{len(genes)} genes",flush=True)
    geneset = set(genes)

    metadata_path = os.path.join(args.processed_dir,f"{organ}.no_integration.complete.metadata.redo.csv.gz")
    metadata_df = pd.read_csv(metadata_path,index_col=0)
    metadata_df = metadata_df[~metadata_df["cell_type"].isna()].copy()
    cell_types = sorted(metadata_df["cell_type"].unique())

    regulons_df = pd.read_csv(args.regulons_path)
    regulons_dict = defaultdict(set)
    for row in regulons_df.itertuples(index=False):
        regulons_dict[row.source].add(row.target)

    adata = sc.read_h5ad(args.adata_path)
    adata = adata[:,genes].copy()
    adata = adata[adata.obs["Main_cluster_name"] != "nan"].copy()
    adata = adata[~adata.obs["Main_cluster_name"].isna()].copy()
    if args.unnormalized == "yes":
        sc.pp.normalize_total(adata)
        sc.pp.log1p(adata)

    print(f"ADATA shape: {adata.shape}",flush=True)

    models_dict = {}
    for cell_type in cell_types:
        for source,targets in regulons_dict.items():
            if geneset.intersection(targets):
                models_dict[(cell_type,source)] = None

    info_dict = {
        "TF":[],
        "cell_type":[],
        "n_cells":[],
        "n_genes":[]
    }

    for source,targets in regulons_dict.items():
        subset_adata = adata[:,adata.var_names.isin(targets)].copy()
        if subset_adata.shape[1] == 0: continue
        for cell_type in cell_types:
            ct_subset_adata = subset_adata[subset_adata.obs["Main_cluster_name"] == cell_type]
            if ct_subset_adata.shape[0] == 0: continue
            try:
                model = IncrementalPCA(n_components=min(ct_subset_adata.shape[0],ct_subset_adata.shape[1],100))
                for i in range(0,ct_subset_adata.shape[0],args.chunk_size):
                    X_batch = ct_subset_adata.X[i:i+args.chunk_size,:].toarray()
                    model.partial_fit(X_batch)

                models_dict[(cell_type,source)] = (model.components_,model.explained_variance_ratio_)
                info_dict["TF"].append(source)
                info_dict["cell_type"].append(cell_type)
                info_dict["n_cells"].append(ct_subset_adata.shape[0])
                info_dict["n_genes"].append(ct_subset_adata.shape[1])
            except:
                pass
            del ct_subset_adata
            gc.collect()

    with bz2.BZ2File(args.output_path,"wb") as handle:
        pickle.dump(models_dict,handle)

    info_df = pd.DataFrame(info_dict)
    info_df.to_csv(args.output_path.replace(".pbz2",".info.csv.gz"),index=False,compression="gzip")

    print("Done!",flush=True)

if __name__ == "__main__":
    regulon_covariance_analysis()
