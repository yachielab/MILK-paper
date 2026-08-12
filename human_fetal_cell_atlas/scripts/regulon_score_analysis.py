import os
import gzip
import numpy as np
import pandas as pd
import scanpy as sc
from collections import defaultdict
from argparse import ArgumentParser

def parse_arguments():
    parser = ArgumentParser(description="")
    parser.add_argument('-a','--adata-path',type=str,required=True,help="")
    parser.add_argument('-g','--genes-path',type=str,required=True,help="")
    parser.add_argument('-u','--unnormalized',type=str,required=True,help="")
    parser.add_argument('-r','--regulons-path',type=str,required=True,help="")
    parser.add_argument('-o','--output-path',type=str,required=True,help="")
    return parser.parse_args()

def regulon_score_analysis():
    args = parse_arguments()

    organ = os.path.basename(args.adata_path).split(".")[0]
    print(f"Organ: {organ}",flush=True)

    regulons_df = pd.read_csv(args.regulons_path)
    up_regulons_dict = defaultdict(set)
    down_regulons_dict = defaultdict(set)
    for row in regulons_df.itertuples(index=False):
        if row.weight == 1:
            up_regulons_dict[row.source].add(row.target)
        elif row.weight == -1:
            down_regulons_dict[row.source].add(row.target)
        else:
            raise ValueError
    
    adata = sc.read_h5ad(args.adata_path)

    # assert "log1p" in adata.uns

    adata = adata[adata.obs["Main_cluster_name"] != "nan"].copy()
    adata = adata[~adata.obs["Main_cluster_name"].isna()].copy()
    
    if args.unnormalized == "yes":
        sc.pp.normalize_total(adata)
        sc.pp.log1p(adata)

    print(f"ADATA shape: {adata.shape}",flush=True)
    with gzip.open(args.genes_path,"rt") as handle:
        genes = handle.read().splitlines()
        print(f"{len(genes)} genes",flush=True)

    adata = adata[:,genes].copy()
    geneset = set(genes)

    info_dict = {
        "TF":[],
        "regulon_size":[],
        "direction":[],
        "n_captured_targets":[]
    }
    for source,targets in up_regulons_dict.items():
        captured_targets = targets.intersection(geneset)
        info_dict["TF"].append(source)
        info_dict["regulon_size"].append(len(targets))
        info_dict["direction"].append("upregulation")
        info_dict["n_captured_targets"].append(len(captured_targets))
        if captured_targets:
            try:
                sc.tl.score_genes(adata,gene_list=list(captured_targets),score_name=f'regulon|{source}|upregulation')
                adata.obs[f'regulon|{source}|upregulation'] = adata.obs[f'regulon|{source}|upregulation'].astype(np.float32)
            except:
                pass
    for source,targets in down_regulons_dict.items():
        captured_targets = targets.intersection(geneset)
        info_dict["TF"].append(source)
        info_dict["regulon_size"].append(len(targets))
        info_dict["direction"].append("downregulation")
        info_dict["n_captured_targets"].append(len(captured_targets))
        if captured_targets:
            try:
                sc.tl.score_genes(adata,gene_list=list(captured_targets),score_name=f'regulon|{source}|downregulation')
                adata.obs[f'regulon|{source}|downregulation'] = adata.obs[f'regulon|{source}|downregulation'].astype(np.float32)
            except:
                pass
    adata.obs.to_csv(args.output_path,compression="gzip")

    info_df = pd.DataFrame(info_dict)
    info_df.to_csv(args.output_path.replace(".csv.gz",".info.csv.gz"))

    print("Done!",flush=True)

if __name__ == "__main__":
    regulon_score_analysis()


