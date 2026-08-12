import os
import bz2
import pickle
import numpy as np
import pandas as pd
from argparse import ArgumentParser
from collections import defaultdict

def parse_arguments():
    parser = ArgumentParser(description="")
    parser.add_argument('-c','--clade-analysis-path',type=str,required=True,help="")
    parser.add_argument('-n','--negative-threshold',type=int,required=True,help="")
    parser.add_argument('-C','--min-cells-cutoff',type=int,required=True,help="")
    parser.add_argument('-t','--threshold',type=float,required=True,help="")
    parser.add_argument('-o','--output-dir',type=str,required=True,help="")
    return parser.parse_args()


def milk_tree_dysregulation_analysis():
    args = parse_arguments()
    label = os.path.basename(args.clade_analysis_path).replace(".clade_analysis.csv.gz","")

    clade_analysis_df = pd.read_csv(args.clade_analysis_path)
    clade_analysis_df = clade_analysis_df[
        (clade_analysis_df["total_count_healthy"] >= args.min_cells_cutoff) & \
        (clade_analysis_df["total_count_disease"] >= args.min_cells_cutoff)
    ].copy()

    auxillary_path = args.clade_analysis_path.replace(".clade_analysis.csv.gz",".auxillary_data.pbz2")
    with bz2.BZ2File(auxillary_path,"rb") as handle:
        tree,cell_type_dict,disease_dict,total_counts_dict = pickle.load(handle)
    clades_dict = { clade.name : clade for clade in tree.find_clades() }

    cell_types   = sorted(set(cell_type_dict.values()))
    diseases     = sorted(set(disease_dict.values()))
    n_cell_types = len(cell_types)
    n_diseases   = len(diseases)

    celltype_index_map = {var:i for i,var in enumerate(cell_types)}
    disease_index_map = {var:i for i,var in enumerate(diseases)}

    cell_types   = sorted(set(cell_type_dict.values()))
    diseases     = sorted(set(disease_dict.values()))
    n_cell_types = len(cell_types)
    n_diseases   = len(diseases)

    celltype_index_map = {var:i for i,var in enumerate(cell_types)}
    disease_index_map = {var:i for i,var in enumerate(diseases)}

    clade_counts_dict = {}
    for clade in tree.find_clades():
        counts_dict = defaultdict(int)
        for tip in clade.get_terminals():
            cell_type = cell_type_dict[tip.representative_id]
            disease = disease_dict[tip.representative_id]
            counts_dict[f"{cell_type}|{disease}"] += 1
        for group,clade_count in counts_dict.items():
            clade_counts_dict[f"{clade.name}|{group}"] = clade_count

    output_label = f"{label}.threshold_{str(args.threshold).replace('.',''):0>2}.negative_threshold_{args.negative_threshold:0>3}.min_cells_cutoff_{args.min_cells_cutoff}"

    arr = np.zeros(shape=(n_cell_types,n_diseases),dtype=np.float32)-1
    arr_map = {}
    for combination,subset_df in clade_analysis_df.groupby(["cell_type","disease"]):
        cell_type,disease = combination
        i = celltype_index_map[cell_type]
        j = disease_index_map[disease]

        robust_subset_df = subset_df[(subset_df["prop_healthy"] >= args.threshold) & (subset_df["prop_disease"] >= args.threshold)]
        if robust_subset_df.shape[0] == 0:
            arr[i,j] = 0
            assert False
        else:
            row = robust_subset_df.sort_values("clade_size",ascending=True).iloc[0] # Get the smallest clade where both healthy/disease pass the threshold
            arr[i,j] = row.clade_size
            arr_map[(cell_type,disease)] = row

    cladesize_df = pd.DataFrame(arr,index=cell_types,columns=diseases).replace([-1.0],np.nan)
    cladesize_path = os.path.join(args.output_dir,f"{output_label}.cladesize_mat.pbz2")
    with bz2.BZ2File(cladesize_path,"wb") as handle:
        pickle.dump((cladesize_df,arr_map),handle)
    print(f"File written to: {cladesize_path}",flush=True)

    neighborhood_dict = {
        "cell_type":[],
        "disease":[],
        "threshold":[],
        "min_cells_cutoff":[],
        "clade_id":[],
        "clade_size":[],
        "neighbor_cell_type":[],
        "neighbor_disease":[],
        "neighbor_clade_count":[],
        "neighbor_total_count":[],
        "neighbor_prop":[],
    }

    for (cell_type,disease),row in arr_map.items():
        if disease == "normal": continue

        clade = clades_dict[row.clade_id]
        ids = {subclade.name for subclade in clade.find_clades()}
        subset_df = clade_analysis_df[clade_analysis_df["clade_id"].isin(ids)]

        # Focusing on cell_type and disease
        subset_df = subset_df[(subset_df["cell_type"] == cell_type) & (subset_df["disease"] == disease)]
        subset_df = subset_df[(subset_df["prop_healthy"] >= args.threshold) | (subset_df["prop_disease"] >= args.threshold)]

        for group,total_count in total_counts_dict.items():
            clade_group = f"{clade.name}|{group}"
            if clade_group in clade_counts_dict:
                clade_count = clade_counts_dict[clade_group]
                p = clade_count/total_count
                if p >= args.threshold:
                    neighborhood_dict["cell_type"].append(cell_type)
                    neighborhood_dict["disease"].append(disease)
                    neighborhood_dict["threshold"].append(args.threshold)
                    neighborhood_dict["min_cells_cutoff"].append(args.min_cells_cutoff)
                    neighborhood_dict["clade_id"].append(row.clade_id)
                    neighborhood_dict["clade_size"].append(row.clade_size)
                    cell_type_,disease_ = group.split("|")
                    neighborhood_dict["neighbor_cell_type"].append(cell_type_)
                    neighborhood_dict["neighbor_disease"].append(disease_)
                    neighborhood_dict["neighbor_clade_count"].append(clade_count)
                    neighborhood_dict["neighbor_total_count"].append(total_count)
                    neighborhood_dict["neighbor_prop"].append(p)

    neighborhood_df = pd.DataFrame(neighborhood_dict)
    neighborhood_path = os.path.join(args.output_dir,f"{output_label}.neighborhood_analysis.csv.gz")
    neighborhood_df.to_csv(neighborhood_path,compression="gzip",index=False)
    print(f"File written to: {neighborhood_path}",flush=True)

    print("Done!",flush=True)

if __name__ == "__main__":
    milk_tree_dysregulation_analysis()
