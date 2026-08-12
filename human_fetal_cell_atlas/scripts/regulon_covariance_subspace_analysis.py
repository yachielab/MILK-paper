import os
import bz2
import pickle
import numpy as np
import pandas as pd
from argparse import ArgumentParser
from scipy.linalg import subspace_angles

def parse_arguments():
    parser = ArgumentParser(description="")
    parser.add_argument('-c','--complete-path',type=str,required=True,help="")
    parser.add_argument('-s','--subsample-path',type=str,required=True,help="")
    parser.add_argument('-o','--output-path',type=str,required=True,help="")
    return parser.parse_args()

def regulon_covariance_subspace_analysis():
    args = parse_arguments()

    results_dict = {
        "organ":[],
        "target_sample_size":[],
        "subsampling_approach":[],
        "subsampling_replicate":[],
        "subsample_information_type":[],
        "regulon":[],
        "n_target_genes":[],
        "cell_type":[],
        "n_cells_complete":[],
        "n_cells_subsample":[],
        "n_components_complete":[],
        "n_components_subsample":[],
        "n_components_subspace":[],
        "variance_explained_complete":[],
        "variance_explained_subsample":[],
        "n_angles":[],
        "mean_angle":[],
        "mean_wangle":[]
    }
    
    organ = os.path.basename(args.complete_path).split(".")[0]

    with bz2.BZ2File(args.complete_path,"rb") as handle:
        complete_models_dict = pickle.load(handle)

    complete_info_path = args.complete_path.replace(".pbz2",".info.csv.gz")
    complete_info_df = pd.read_csv(complete_info_path)

    info = os.path.basename(args.subsample_path).replace(".subsample_dataset.regulon_covariance_analysis.pbz2","").split(".")
    sample_size = int(info[1].split("_")[1])
    subsampling_approach = info[2]
    replicate = int(info[3].split("_")[1])
    information_type = info[4]

    with bz2.BZ2File(args.subsample_path,"rb") as handle:
        subsample_models_dict = pickle.load(handle)

    subsample_info_path = args.subsample_path.replace(".pbz2",".info.csv.gz")
    subsample_info_df = pd.read_csv(subsample_info_path)

    for (cell_type,source) in complete_models_dict:
        complete_components,complete_weights = complete_models_dict[(cell_type,source)]
        if np.isnan(complete_weights).all(): continue

        n_components_complete,n_targets = complete_components.shape
        if n_targets < 2: continue
        complete_row = complete_info_df[
            (complete_info_df["cell_type"] == cell_type) & \
            (complete_info_df["TF"] == source)
        ]
        n_cells_complete = complete_row["n_cells"].values[0]

        complete_var_explained = np.sum(complete_weights)
        subsample_model = subsample_models_dict[(cell_type,source)]
        if subsample_model is None:
            n_angles = 0
            n_cells_subsample = 0
            subsample_var_explained = 0
            mean_angle = 0
            mean_wangle = 0
            n_components_subsample,n_targets_ = 0,0
        else:
            subsample_components,subsample_weights = subsample_model
            if np.isnan(subsample_weights).all():
                n_angles = 0
                n_cells_subsample = 0
                subsample_var_explained = 0
                mean_angle = 0
                mean_wangle = 0
                n_components_subsample,n_targets_ = 0,0
            else:
                n_components_subsample,n_targets_ = subsample_components.shape
                assert n_targets == n_targets_

                subsample_row = subsample_info_df[
                    (subsample_info_df["cell_type"] == cell_type) & \
                    (subsample_info_df["TF"] == source)
                ]
                n_cells_subsample = subsample_row["n_cells"].values[0]
                subsample_var_explained = np.sum(subsample_weights)

                k = min(n_components_complete,n_components_subsample,10)
                complete_components = complete_components[:k,:]
                complete_weights = complete_weights[:k]
                subsample_components = subsample_components[:k,:]
                subsample_weights = subsample_weights[:k]
                angles = np.cos(subspace_angles(complete_components.T,subsample_components.T))
                mean_angle = np.mean(angles)
                mean_wangle = np.average(angles,weights=np.multiply(complete_weights,subsample_weights))
                n_angles = len(angles)

        results_dict["organ"].append(organ)
        results_dict["target_sample_size"].append(sample_size)
        results_dict["subsampling_approach"].append(subsampling_approach)
        results_dict["subsampling_replicate"].append(replicate)
        results_dict["subsample_information_type"].append(information_type)
        results_dict["regulon"].append(source)
        results_dict["n_target_genes"].append(complete_row["n_genes"].values[0])
        results_dict["cell_type"].append(cell_type)
        results_dict["n_cells_complete"].append(n_cells_complete)
        results_dict["n_cells_subsample"].append(n_cells_subsample)
        results_dict["n_components_complete"].append(n_components_complete)
        results_dict["n_components_subsample"].append(n_components_subsample)
        results_dict["n_components_subspace"].append(min(n_components_complete,n_components_subsample,10))
        results_dict["variance_explained_complete"].append(complete_var_explained)
        results_dict["variance_explained_subsample"].append(subsample_var_explained)
        results_dict["n_angles"].append(n_angles)
        results_dict["mean_angle"].append(mean_angle)
        results_dict["mean_wangle"].append(mean_wangle)
            
    results_df = pd.DataFrame(results_dict)
    results_df.to_csv(args.output_path,compression="gzip",index=False)
    print("Done!",flush=True)

if __name__ == "__main__":
    regulon_covariance_subspace_analysis()
