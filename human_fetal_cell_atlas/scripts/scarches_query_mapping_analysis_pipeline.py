import os
import sys
import scvi
import umap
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
    parser.add_argument('-R','--reference-adata-path',type=str,required=True,help="")
    parser.add_argument('-T','--threads',type=int,required=True,help="")
    parser.add_argument('-o','--output-dir',type=str,required=True,help="")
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
    stds = np.sqrt(variances)
    print("\tmeans",means.shape,flush=True)
    print("\tvariances",variances.shape,flush=True)

    entropy = 0.5*(np.log(2*np.pi*np.e*variances)).sum(axis=1)

    query_adata.obsm["X_scvi"] = means
    query_adata.obs["scvi_posterior_std"] = stds.mean(axis=1)
    query_adata.obs["scvi_posterior_entropy"] = entropy

    entropy_zscore = (entropy - entropy.mean()) / entropy.std()
    query_adata.obs["scvi_posterior_entropy_zscore"] = entropy_zscore

    posterior_std = query_adata.obs["scvi_posterior_std"]
    posterior_std_zscore = (posterior_std - posterior_std.mean()) / posterior_std.std()
    query_adata.obs["scvi_posterior_std_zscore"] = posterior_std_zscore

    uncertainty_path = os.path.join(args.output_dir,f"{output_label}.scarches_mapping_uncertainty.csv.gz")
    query_adata.obs.to_csv(uncertainty_path,compression="gzip")

    print("kNN placement mapping analysis...",flush=True)
    reference_cell_types = reference_adata.obs["Main_cluster_name"].values
    reference_cell_type_groupsizes = defaultdict(int)
    for cell_type in reference_cell_types:
        reference_cell_type_groupsizes[cell_type] += 1
    knn_model = NearestNeighbors(n_neighbors=128,metric="cosine",n_jobs=args.threads)
    knn_model.fit(reference_adata.obsm["X_scvi"])
    distances,indices = knn_model.kneighbors(query_adata.obsm["X_scvi"])
    neighbors_cell_types = reference_cell_types[indices]
    query_cell_types = query_adata.obs["Main_cluster_name"].values

    results_dict = {
        "query_organ_dataset":[],
        "reference_label":[],
        "query_id":[],
        "query_cell_type":[],
        "reference_cell_type_groupsize":[],
        "avg_dist_top_8nn": [],
        "avg_dist_top_16nn": [],
        "avg_dist_top_32nn": [],
        "avg_dist_top_64nn": [],
        "avg_dist_top_128nn":[],
    }
    for i,query_id in enumerate(query_adata.obs_names):
        query_cell_type = query_cell_types[i]
        query_distances = distances[i]
        cell_type_groupsize = reference_cell_type_groupsizes[query_cell_type]
        results_dict["query_organ_dataset"].append(organ)
        results_dict["reference_label"].append(reference_label)
        results_dict["query_id"].append(query_id)
        results_dict["query_cell_type"].append(query_cell_type)
        results_dict["reference_cell_type_groupsize"].append(cell_type_groupsize)
        results_dict["avg_dist_top_8nn"].append(np.mean(query_distances[:8]))
        results_dict["avg_dist_top_16nn"].append(np.mean(query_distances[:16]))
        results_dict["avg_dist_top_32nn"].append(np.mean(query_distances[:32]))
        results_dict["avg_dist_top_64nn"].append(np.mean(query_distances[:64]))
        results_dict["avg_dist_top_128nn"].append(np.mean(query_distances))
    
    neighbors_path = os.path.join(args.output_dir,f"{output_label}.scarches_mapping_neighbor_distances.csv.gz")
    results_df = pd.DataFrame(results_dict)
    results_df.to_csv(neighbors_path,compression="gzip",index=False)

    umap_model = umap.UMAP(
        n_neighbors=50,
        min_dist=1,
        metric="cosine"
    ).fit(reference_adata.obsm["X_scvi"])
    reference_adata.obsm["X_umap"] = umap_model.embedding_
    query_adata.obsm["X_umap"] = umap_model.transform(query_adata.obsm["X_scvi"])

    umap_df = pd.concat([
        pd.DataFrame({
            "cell_id":reference_adata.obs_names,
            "cell_type":reference_adata.obs["Main_cluster_name"],
            "organ":reference_adata.obs["Organ"],
            "umap1":reference_adata.obsm["X_umap"][:,0],
            "umap2":reference_adata.obsm["X_umap"][:,1]
        }),
        pd.DataFrame({
            "cell_id":query_adata.obs_names,
            "cell_type":query_adata.obs["Main_cluster_name"],
            "organ":query_adata.obs["Organ"],
            "umap1":query_adata.obsm["X_umap"][:,0],
            "umap2":query_adata.obsm["X_umap"][:,1]
        })
    ])
    umap_path = os.path.join(args.output_dir,f"{output_label}.scarches_mapping_umap.csv.gz")
    umap_df.to_csv(umap_path,compression="gzip",index=False)

    print("Done!",flush=True)

if __name__ == "__main__":
    scarches_query_mapping_analysis_pipeline()
