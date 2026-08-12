import os
import sys
import scvi
import torch
import numpy as np
import pandas as pd
import scanpy as sc
from glob import glob
from collections import defaultdict
from argparse import ArgumentParser
from sklearn.neighbors import NearestNeighbors

def parse_arguments():
    parser = ArgumentParser(description="")
    parser.add_argument('-q','--query-adata-path',type=str,required=True,help="")
    parser.add_argument('-r','--reference-model-path',type=str,required=True,help="")
    parser.add_argument('-k','--k',type=int,default=8,help="")
    parser.add_argument('-R','--reference-adata-path',type=str,required=True,help="")
    parser.add_argument('-T','--threads',type=int,required=True,help="")
    parser.add_argument('-o','--output-path',type=str,required=True,help="")
    return parser.parse_args()

def scarches_query_mapping_analysis_pipeline():
    args = parse_arguments()

    os.environ["OMP_NUM_THREADS"] = str(args.threads)
    os.environ["MKL_NUM_THREADS"] = str(args.threads)
    os.environ["NUMEXPR_NUM_THREADS"] = str(args.threads)
    torch.set_num_threads(args.threads) 

    reference_adata = sc.read_h5ad(args.reference_adata_path)
    reference_cells = set(reference_adata.obs_names)
    reference_genes = reference_adata.var_names
    reference_label = os.path.basename(args.reference_adata_path).replace(".h5ad","").replace("hfca.","")
    reference_model = scvi.model.SCVI.load(args.reference_model_path,adata=reference_adata)

    organ = os.path.basename(args.query_adata_path).split(".")[0]
    output_label = f"{organ}.{reference_label}"

    query_adata = sc.read_h5ad(args.query_adata_path)
    query_adata = query_adata.raw.to_adata()
    query_adata = query_adata[(query_adata.obs["Main_cluster_name"] != "nan") & (~query_adata.obs_names.isin(reference_cells))][:,reference_genes].copy()
    if query_adata.shape[0] == 0:
        print("No cells to map! Exiting.",flush=True)
        sys.exit(0)
    
    scvi.model.SCVI.prepare_query_anndata(query_adata,args.reference_model_path)
    # reference_model.adata_manager.transfer_fields(query_adata, extend_categories=True)

    new_manager = reference_model.adata_manager.transfer_fields(query_adata, extend_categories=True)
    reference_model._register_manager_for_instance(new_manager)

    print(f"Mapping {query_adata.shape[0]} query cells",flush=True)
    result = reference_model.get_latent_representation(query_adata,return_dist=True)
    means,variances = result
    query_adata.obsm["X_scvi"] = means

    print("kNN placement mapping analysis...",flush=True)
    reference_cell_types = reference_adata.obs["Main_cluster_name"].values
    query_cell_types = query_adata.obs["Main_cluster_name"].values

    reference_ct_groupsize = {}
    models_dict = {}
    k_dict = {}
    for cell_type in np.unique(reference_cell_types):
        subset_reference_adata = reference_adata[reference_adata.obs["Main_cluster_name"] == cell_type]
        k = min(subset_reference_adata.shape[0],args.k)
        k_dict[cell_type] = k
        knn_model = NearestNeighbors(n_neighbors=k,metric="cosine",n_jobs=args.threads)
        knn_model.fit(subset_reference_adata.obsm["X_scvi"])
        models_dict[cell_type] = knn_model
        reference_ct_groupsize[cell_type] = subset_reference_adata.shape[0]


    results_dict = {
        "query_organ_dataset":[],
        "reference_label":[],
        "reference_size":[],
        "query_cell_type":[],
        "query_ct_groupsize":[],
        "reference_ct_groupsize":[],
        "avg_dist_top_8nn_ct": [],
        "k":[]
    }

    for cell_type in np.unique(query_cell_types):
        subset_query_adata = query_adata[query_adata.obs["Main_cluster_name"] == cell_type]
        if cell_type not in models_dict:
            results_dict["query_organ_dataset"].append(organ)
            results_dict["reference_label"].append(reference_label)
            results_dict["reference_size"].append(reference_adata.shape[0])
            results_dict["query_cell_type"].append(cell_type)
            results_dict["query_ct_groupsize"].append(subset_query_adata.shape[0])
            results_dict["reference_ct_groupsize"].append(0)
            results_dict["avg_dist_top_8nn_ct"].append(np.nan)
            results_dict["k"].append(0)
        else:
            knn_model = models_dict[cell_type]
            distances,indices = knn_model.kneighbors(subset_query_adata.obsm["X_scvi"])
            results_dict["query_organ_dataset"].append(organ)
            results_dict["reference_label"].append(reference_label)
            results_dict["reference_size"].append(reference_adata.shape[0])
            results_dict["query_cell_type"].append(cell_type)
            results_dict["query_ct_groupsize"].append(subset_query_adata.shape[0])
            results_dict["reference_ct_groupsize"].append(reference_ct_groupsize[cell_type])
            results_dict["avg_dist_top_8nn_ct"].append(np.mean(distances))
            results_dict["k"].append(k_dict[cell_type])
    
    results_df = pd.DataFrame(results_dict)
    results_df.to_csv(args.output_path,compression="gzip",index=False)
    print("Done!",flush=True)

if __name__ == "__main__":
    scarches_query_mapping_analysis_pipeline()

