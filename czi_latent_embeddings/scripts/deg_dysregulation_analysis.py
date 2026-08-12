import os
import re
import sys
import pandas as pd
import scanpy as sc
from argparse import ArgumentParser

def parse_arguments():
    parser = ArgumentParser(description="")
    parser.add_argument('-a','--adata-path',type=str,required=True,help="")
    parser.add_argument('-c','--cell-type',type=str,required=True,help="")
    parser.add_argument('-o','--output-dir',type=str,required=True,help="")
    return parser.parse_args()

def sanitize_label(label):
    label = label.lower()
    label = re.sub(r'[ ,]+', '_', label)
    label = re.sub(r'[^\w\-]', '', label)
    label = re.sub(r'__+', '_', label)
    return label

def deg_dysregulation_analysis():
    args = parse_arguments()

    print(args.cell_type,flush=True)

    ct_label = sanitize_label(args.cell_type)
    outpath = os.path.join(args.output_dir,f"czi.{ct_label}.normal_vs_disease_deg_analysis.csv.gz")
    if os.path.exists(outpath):
        print(f"Output file already exists: {outpath}",flush=True)
        print("Done!",flush=True)
        sys.exit(0)

    adata = sc.read_h5ad(args.adata_path)
    print(adata.shape,flush=True)

    subset_adata = adata[adata.obs["cell_type"] == args.cell_type]
    diseases = [d for d in list(subset_adata.obs["disease"].unique()) if d != "normal"]
    if not diseases:
        print("No disease states.",flush=True)
        print("Done!",flush=True)
        sys.exit(0)

    sc.tl.rank_genes_groups(
        subset_adata,
        groupby="disease",
        groups=diseases,
        reference="normal",
        method="t-test"
    )

    deg_dfs = []
    for disease in list(subset_adata.obs["disease"].unique()):
        if disease == "normal": continue
        deg_df = sc.get.rank_genes_groups_df(subset_adata, group=disease)
        deg_df['disease'] = disease
        deg_dfs.append(deg_df)

    deg_df = pd.concat(deg_dfs)
    deg_df["cell_type"] = args.cell_type
    deg_df.to_csv(outpath,compression="gzip",index=False)

    print(f"Output file written to: {outpath}",flush=True)
    print("Done!", flush=True)

if __name__ == "__main__":
    deg_dysregulation_analysis()
