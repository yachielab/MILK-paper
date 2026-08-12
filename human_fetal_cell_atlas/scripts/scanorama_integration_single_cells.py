import os
import gc
import sys
import gzip
import scanorama
import pandas as pd
import scanpy as sc
import anndata as ad
from glob import glob
from argparse import ArgumentParser

def parse_arguments():
    parser = ArgumentParser(description="")
    parser.add_argument('-s','--subsamples-dir',type=str,required=True,help="")
    parser.add_argument('-p','--processed-dir',type=str,required=True,help="")
    parser.add_argument('-n','--sample-size',type=int,required=True,help="")
    parser.add_argument('-a','--sampling-approach',type=str,required=True,help="")
    parser.add_argument('-o','--output-dir',type=str,required=True,help="")
    return parser.parse_args()

def get_compiled_genes_list(processed_dir):
    compiled_genes = set()
    pattern = os.path.join(processed_dir,"*.gene_list.txt.gz")
    for path in glob(pattern):
        with gzip.open(path,"rt") as handle:
            genes = set(handle.read().splitlines())
            compiled_genes.update(genes)
    return list(compiled_genes)

def load_subsample_dict(path,sampling_approach):
    cardinality_dict = {}
    if sampling_approach == "random":
        subsample_dict = {}
        with gzip.open(path,"rt") as handle:
            sampled_ids = handle.read().splitlines()
        for sample_id in sampled_ids:
            subsample_dict[sample_id] = [sample_id]
            cardinality_dict[sample_id] = 1
    else:
        subsample_dict = {}
        with gzip.open(path,"rt") as handle:
            for line in handle:
                representative_id,group = line.strip().split("\t")
                group = group.split(",")
                subsample_dict[representative_id] = group
                cardinality_dict[representative_id] = len(group)
    return subsample_dict,cardinality_dict

def scanorama_integration_single_cells():
    args = parse_arguments()

    label = f"hfca.sample_{args.sample_size}.{args.sampling_approach}"
    pcs_path = os.path.join(args.output_dir,f"{label}.scanorama.pcs.csv.gz")
    umap_path = os.path.join(args.output_dir,f"{label}.scanorama.umap.csv.gz")
    integrated_path = os.path.join(args.output_dir,f"{label}.scanorama.h5ad")
    if os.path.exists(umap_path) and os.path.exists(pcs_path) and os.path.exists(integrated_path):
        print(f"Output files already exist!")
        print("Exiting",flush=True)
        sys.exit(0)

    genes = get_compiled_genes_list(args.processed_dir)

    print("Loading organ adatas...",flush=True)
    adatas = []
    cardinality_dict = {}
    pattern = os.path.join(args.subsamples_dir,f"*.sample_{args.sample_size}.{args.sampling_approach}.txt.gz")
    for subsample_path in glob(pattern):
        print(f"\t{subsample_path}",flush=True)
        organ = os.path.basename(subsample_path).split(".")[0]
        adata_path = os.path.join(args.processed_dir,f"{organ}.no_integration.complete.redo.h5ad")
        # distances_path = subsample_path.replace(".txt.gz",".cosine_distances.csv.gz")
        # print(f"\t{distances_path}",flush=True)
        # assert os.path.exists(adata_path)
        # assert os.path.exists(distances_path)
        subsample_dict,subsample_cardinality_dict = load_subsample_dict(subsample_path,args.sampling_approach)
        for sample_id,cardinality in subsample_cardinality_dict.items():
            cardinality_dict[sample_id] = cardinality
    
        cells = list(subsample_dict.keys())
        adata = sc.read_h5ad(adata_path)
        adata = adata[adata.obs["Main_cluster_name"] != "nan"]
        adata = adata.raw.to_adata()
        adata = adata[cells,:][:,genes].copy()
        print(f"\t\tSampled subset dimensions: {adata.shape}",flush=True)
        adatas.append(adata)
        del adata
        gc.collect()

    print("Concatenating and processing adata subsets...",flush=True)
    adata_concat = ad.concat(adatas)
    print(f"\tConcatenated adata dimensions: {adata_concat.shape}",flush=True)
    batch_key = "scanorama_batch_key"
    adata_concat.obs[batch_key] = [ f"{row['Organ']}_{row['Assay']}" for _,row in adata_concat.obs.iterrows() ]
    sc.pp.normalize_total(adata_concat)
    sc.pp.log1p(adata_concat)

    sc.pp.highly_variable_genes(adata_concat,batch_key=batch_key)
    var_select = adata_concat.var.highly_variable_nbatches > 0
    var_genes = var_select.index[var_select]

    adatas = [adata_concat[adata_concat.obs[batch_key] == batch_value][:,var_genes] for batch_value in adata_concat.obs[batch_key].unique()]

    print("Scanorama integration...",flush=True)
    adatas_scanorama = scanorama.correct_scanpy(adatas)
    adata_corrected = ad.concat(adatas_scanorama)

    del adata_concat,adatas,adatas_scanorama
    gc.collect()

    print("Processing integrated dataset...",flush=True)
    sc.tl.pca(adata_corrected,n_comps=100)
    sc.pp.neighbors(adata_corrected,metric="cosine",n_neighbors=50)
    sc.tl.umap(adata_corrected,min_dist=1)

    pcs_df = pd.DataFrame(adata_corrected.obsm["X_pca"])
    pcs_df.index = adata_corrected.obs_names
    pcs_df.to_csv(pcs_path,compression="gzip",header=False)

    umap_df = pd.DataFrame({
        "id":adata_corrected.obs_names,
        "cell_type":adata_corrected.obs["Main_cluster_name"],
        "umap1":adata_corrected.obsm["X_umap"][:,0],
        "umap2":adata_corrected.obsm["X_umap"][:,1],
        "donor_id":adata_corrected.obs["Experiment_batch"],
        "lineage":adata_corrected.obs["Organ_cell_lineage"],
        "sex":adata_corrected.obs["Sex"],
        "organ":adata_corrected.obs["Organ"],
        "cardinality":[cardinality_dict[sample_id] for sample_id in adata_corrected.obs_names]
    })
    umap_df.to_csv(umap_path,compression="gzip",index=False)

    adata_corrected.write(integrated_path,compression="gzip")

    print("Done!",flush=True)

if __name__ == "__main__":
    scanorama_integration_single_cells()
