import os
import gc
import scanpy as sc
from glob import glob
from argparse import ArgumentParser

def parse_arguments():
    parser = ArgumentParser(description="")
    parser.add_argument('-r','--reference-adata-path',type=str,required=True,help="")
    parser.add_argument('-p','--processed-dir',type=str,required=True,help="")
    parser.add_argument('-o','--output-dir',type=str,required=True,help="")
    return parser.parse_args()

def extract_query_adatas():
    args = parse_arguments()

    reference_adata = sc.read_h5ad(args.reference_adata_path)
    reference_cells = set(reference_adata.obs_names)
    reference_genes = reference_adata.var_names
    reference_label = os.path.basename(args.reference_adata_path).replace(".h5ad","").replace("hfca.","")

    pattern_j = os.path.join(args.processed_dir,"*.no_integration.complete.redo.h5ad")
    for organ_adata_path in sorted(glob(pattern_j)):
        organ = os.path.basename(organ_adata_path).split(".")[0]
        if organ == "293T_3T3": continue
        print(organ,flush=True)
        query_path = os.path.join(args.output_dir,f"{organ}.{reference_label}.query.h5ad")
        if os.path.exists(query_path): continue
        query_adata = sc.read_h5ad(organ_adata_path)
        query_adata = query_adata.raw.to_adata()
        query_adata = query_adata[(query_adata.obs["Main_cluster_name"] != "nan") & (~query_adata.obs_names.isin(reference_cells))][:,reference_genes].copy()
        if query_adata.shape[0] == 0: continue
        query_adata.write(query_path,compression="gzip")
        del query_adata
        gc.collect()

    print("Done!",flush=True)

if __name__ == "__main__":
    extract_query_adatas()
