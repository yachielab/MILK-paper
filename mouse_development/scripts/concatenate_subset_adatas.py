import os
import scanpy as sc
import anndata as ad
from glob import glob
from argparse import ArgumentParser

def parse_arguments():
    parser = ArgumentParser(description="")
    parser.add_argument('-s','--subsamples-dir',type=str,required=True,help="")
    parser.add_argument('-n','--sample-size',type=str,required=True,help="")
    parser.add_argument('-a','--sampling-approach',type=str,required=True,help="")
    parser.add_argument('-f','--feature-label',type=str,required=True,help="")
    parser.add_argument('-d','--data-dir',type=str,required=True,help="")
    parser.add_argument('-o','--output-dir',type=str,required=True,help="")
    return parser.parse_args()

def concatenate_subset_adatas():
    args = parse_arguments()

    print(args.sample_size,flush=True)
    print(args.sampling_approach,flush=True)

    adatas = []
    pattern = os.path.join(args.subsamples_dir,f"mouse_development.Theiler_stage_*.{args.sample_size}.{args.feature_label}.{args.sampling_approach}.{information_type}.h5ad")
    adata_pathlist = sorted(glob(pattern))
    assert len(adata_pathlist) == 16
    for adata_path in sorted(glob(pattern)):
        print(adata_path,flush=True)
        adatas.append(sc.read_h5ad(adata_path))
    adata = ad.concat(adatas)
    outpath = os.path.join(args.output_dir,f"mouse_development.concatenated.{args.sample_size}.{args.sampling_approach}.h5ad")
    adata.write(outpath,compression="gzip")

    print("Done!",flush=True)

if __name__ == "__main__":
    concatenate_subset_adatas()
