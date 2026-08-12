import os
import bz2
import pickle
import numpy as np
import scanpy as sc
import pandas as pd
from argparse import ArgumentParser

from collections import defaultdict

def parse_arguments():
    parser = ArgumentParser(description="")
    parser.add_argument('-a','--adata-path',type=str,required=True,help="")
    parser.add_argument('-c','--clade-analysis-path',type=str,required=True,help="")
    parser.add_argument('-n','--negative-threshold',type=int,required=True,help="")
    parser.add_argument('-C','--min-cells-cutoff',type=int,required=True,help="")
    parser.add_argument('-o','--output-path',type=str,required=True,help="")
    return parser.parse_args()


def milk_tree_dysregulation_analysis():
    args = parse_arguments()

    negative_threshold = args.negative_threshold/100

    adata = sc.read_h5ad(args.adata_path)
    N = adata.shape[0]

    clade_analysis_df = pd.read_csv(args.clade_analysis_path,index_col=None)
    clade_analysis_df = clade_analysis_df[
        (clade_analysis_df["total_count_healthy"] >= args.min_cells_cutoff) & \
        (clade_analysis_df["total_count_disease"] >= args.min_cells_cutoff)
    ].copy()

    auxillary_path = args.clade_analysis_path.replace("clade_analysis.csv.gz","auxillary_data.pbz2")
    with bz2.BZ2File(auxillary_path,"rb") as handle:
        tree,cell_type_dict,disease_dict,total_counts_dict = pickle.load(handle)

    cell_type_dict = {str(cell_id):cell_type for cell_id,cell_type in cell_type_dict.items()}
    disease_dict = {str(cell_id):disease for cell_id,disease in disease_dict.items()}
        
    clade_counts_dict = {}
    for clade in tree.find_clades():
        counts_dict = defaultdict(int)
        for tip in clade.get_terminals():
            cell_type = cell_type_dict[str(tip.representative_id)]
            disease = disease_dict[str(tip.representative_id)]
            counts_dict[f"{cell_type}|{disease}"] += 1
        for group,clade_count in counts_dict.items():
            clade_counts_dict[f"{clade.name}|{group}"] = clade_count


    dysregulation_dict = {
        "cell_type":[],
        "disease":[],
        "threshold":[],
        "min_cells_cutoff":[],
        "negative_threshold":[],
        "dataset_size":[],
        "clade_id":[],
        "clade_size":[],
        "clade_count_healthy":[],
        "clade_count_disease":[],
        "total_count_healthy":[],
        "total_count_disease":[],
        "prop_healthy":[],
        "prop_disease":[],
        "tissue":[],
        "tissue_general":[],
        "is_dysregulated":[],
        "subclade_id_healthy":[],
        "subclade_size_healthy":[],
        "subclade_prop_healthy":[],
        "subclade_id_disease":[],
        "subclade_size_disease":[],
        "subclade_prop_disease":[]
    }
    adata.obs["group"] = adata.obs["cell_type"].astype(str)+"|"+adata.obs["disease"].astype(str)
    for group in adata.obs["group"].unique():
        cell_type,disease = group.split("|")
        if disease == "normal": continue
        subset_df = clade_analysis_df[(clade_analysis_df["cell_type"] == cell_type) & (clade_analysis_df["disease"] == disease)]
        if subset_df.shape[0] == 0: continue
        for threshold in np.around(np.arange(0.01,1.01,0.01),2):
            flag_healthy = False
            flag_disease = False
            subclade_id_healthy = tree.clade.name
            subclade_id_disease = tree.clade.name
            subclade_size_healthy = N
            subclade_size_disease = N
            subclade_prop_healthy = 0
            subclade_prop_disease = 0
            row = None
            for subset_row in subset_df.itertuples(index=False):

                if subset_row.prop_healthy >= threshold and subset_row.prop_disease >= threshold:
                    if row is None or subset_row.clade_size < row.clade_size:
                        if row is None:
                            subclade_prop_healthy = subset_row.prop_healthy
                            subclade_prop_disease = subset_row.prop_disease
                        row = subset_row

                # Enriched for healthy and not disease
                if subset_row.prop_healthy >= threshold and subset_row.prop_disease < negative_threshold: #  and subset_row.clade_size < row.clade_size:
                    flag_healthy = True
                    subclade_id_healthy = subset_row.clade_id
                    subclade_size_healthy = subset_row.clade_size
                    subclade_prop_healthy = subset_row.prop_healthy

                # Enriched for disease and not healthy
                if subset_row.prop_healthy < negative_threshold and subset_row.prop_disease >= threshold: #  and subset_row.clade_size < row.clade_size:
                    flag_disease = True
                    subclade_id_disease = subset_row.clade_id
                    subclade_size_disease = subset_row.clade_size
                    subclade_prop_disease = subset_row.prop_disease

            if row is None:
                continue
        
            flag_dysregulated = flag_healthy and flag_disease
            dysregulation_dict["cell_type"].append(cell_type)
            dysregulation_dict["disease"].append(disease)
            dysregulation_dict["threshold"].append(threshold)
            dysregulation_dict["min_cells_cutoff"].append(args.min_cells_cutoff)
            dysregulation_dict["negative_threshold"].append(negative_threshold)
            dysregulation_dict["dataset_size"].append(N)
            dysregulation_dict["clade_id"].append(row.clade_id)
            dysregulation_dict["clade_size"].append(row.clade_size)
            dysregulation_dict["clade_count_healthy"].append(row.clade_count_healthy)
            dysregulation_dict["clade_count_disease"].append(row.clade_count_disease)
            dysregulation_dict["total_count_healthy"].append(row.total_count_healthy)
            dysregulation_dict["total_count_disease"].append(row.total_count_disease)
            dysregulation_dict["prop_healthy"].append(row.prop_healthy)
            dysregulation_dict["prop_disease"].append(row.prop_disease)
            dysregulation_dict["tissue"].append(row.tissue)
            dysregulation_dict["tissue_general"].append(row.tissue_general)
            dysregulation_dict["is_dysregulated"].append(flag_dysregulated)
            dysregulation_dict["subclade_id_healthy"].append(subclade_id_healthy)
            dysregulation_dict["subclade_size_healthy"].append(subclade_size_healthy)
            dysregulation_dict["subclade_prop_healthy"].append(subclade_prop_healthy)
            dysregulation_dict["subclade_id_disease"].append(subclade_id_disease)
            dysregulation_dict["subclade_size_disease"].append(subclade_size_disease)
            dysregulation_dict["subclade_prop_disease"].append(subclade_prop_disease)
    
    dysregulation_df = pd.DataFrame(dysregulation_dict)
    dysregulation_df.to_csv(args.output_path,compression="gzip",index=False)

    print("Done!",flush=True)

if __name__ == "__main__":
    milk_tree_dysregulation_analysis()
