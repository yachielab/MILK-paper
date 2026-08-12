import os
import gzip
import scanpy as sc

from glob import glob
from argparse import ArgumentParser

def parse_arguments():
    parser = ArgumentParser(description="")
    parser.add_argument('-a','--adata-path',type=str,required=True,help="")
    parser.add_argument('-s','--subsamples_dir',type=str,required=True,help="")
    parser.add_argument('-o','--output-path',type=str,required=True,help="")
    return parser.parse_args()

def extract_integrated_umap():
    args = parse_arguments()

    adata = sc.read_h5ad(args.adata_path)
    info = os.path.basename(args.adata_path).replace(".scvi_reference.h5ad","").replace("hfca.","").split(".")
    sample_size = info[0] # int(info[0].split("_")[1])
    subsampling_approach = info[1]
    replicate = info[2] # int(info[2].split("_")[1])
    information_type = info[-1]
    if subsampling_approach.startswith("random"):
        adata.obs["cardinality"] = 1
    else:
        subsample_pattern = os.path.join(args.subsamples_dir,f"*.{sample_size}.{subsampling_approach}.{replicate}.txt.gz")
        subsample_pathlist = glob(subsample_pattern)
        assert len(subsample_pathlist) == 15
        cardinality_dict = {}
        for subsample_path in subsample_pathlist:
            with gzip.open(subsample_path,"rt") as handle:
                for line in handle:
                    representative_id,group = line.strip().split("\t")
                    cardinality_dict[representative_id] = len(group.split(","))
        adata.obs["cardinality"] = [cardinality_dict[cell_id] for cell_id in adata.obs_names]

    sc.tl.umap(adata,min_dist=1,spread=3)
    adata.obs["UMAP1"] = adata.obsm["X_umap"][:,0]
    adata.obs["UMAP2"] = adata.obsm["X_umap"][:,1]

    adata.obs.to_csv(args.output_path,compression="gzip")

    print("Done!",flush=True)

if __name__ == "__main__":
    extract_integrated_umap()
