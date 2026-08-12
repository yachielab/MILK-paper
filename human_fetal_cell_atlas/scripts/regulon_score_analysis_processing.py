import os
import gzip
import numpy as np
import pandas as pd
from glob import glob
from collections import defaultdict
from argparse import ArgumentParser

def parse_arguments():
    parser = ArgumentParser(description="")
    parser.add_argument('-c','--complete-path',type=str,required=True,help="")
    parser.add_argument('-r','--regulons-path',type=str,required=True,help="")
    parser.add_argument('-p','--processed-dir',type=str,required=True,help="")
    parser.add_argument('-o','--output-path',type=str,required=True,help="")
    return parser.parse_args()

def regulon_score_analysis_processing():
    args = parse_arguments()

    regulons_df = pd.read_csv(args.regulons_path)
    up_regulons_dict = defaultdict(set)
    down_regulons_dict = defaultdict(set)
    for row in regulons_df.itertuples(index=False):
        if row.weight == 1:
            up_regulons_dict[row.source].add(row.target)
        elif row.weight == -1:
            down_regulons_dict[row.source].add(row.target)
        else:
            raise ValueError
    
    results_dict = {
        "organ":[],
        "sample_size":[],
        "subsampling_approach":[],
        "replicate":[],
        "information_type":[],
        "cell_type":[],
        "regulon":[],
        "direction":[],
        "n_targets":[],
        "n_captured_targets":[],
        "n_cells_complete":[],
        "n_cells_subsample":[],
        "avg_activity_complete":[],
        "std_activity_complete":[],
        "avg_activity_subsample":[],
        "std_activity_subsample":[],
        "n_cell_types_complete":[],
        "n_cell_types_subsample":[]
    }
    organ = os.path.basename(args.complete_path).split(".")[0]

    genes_path = os.path.join(args.processed_dir,f"{organ}.no_integration.gene_list.txt.gz")
    with gzip.open(genes_path,"rt") as handle:
        genes = set(handle.read().splitlines())

    complete_df = pd.read_csv(args.complete_path,index_col=0)
    cell_types = complete_df["Main_cluster_name"].unique()
    n_cell_types_complete = len(cell_types)

    regulon_analysis_dir = os.path.dirname(args.complete_path)
    subsample_pattern = os.path.join(regulon_analysis_dir,f"{organ}.sample_*.*.replicate_*.*.subsample_dataset.regulon_scores.csv.gz")
    subsample_pathlist = sorted(glob(subsample_pattern))
    for subsample_path in subsample_pathlist:
        info = os.path.basename(subsample_path).replace(f"{organ}.","").replace(".subsample_dataset.regulon_scores.info.csv.gz","").split(".")
        sample_size = int(info[0].split("_")[1])
        subsampling_approach = info[1]
        replicate = int(info[2].split("_")[1])
        information_type = info[3]
        subsample_df = pd.read_csv(subsample_path,index_col=0)
        n_cell_types_subsample = subsample_df["Main_cluster_name"].nunique()
        for cell_type in cell_types:
            complete_subdf = complete_df[complete_df["Main_cluster_name"] == cell_type]
            subsample_subdf = subsample_df[subsample_df["Main_cluster_name"] == cell_type] # TODO: penalized if subsample does not capture cell type
            for regulon,targets in up_regulons_dict.items():
                captured_targets = targets.intersection(genes)
                if captured_targets:
                    try:
                        complete_regulon_activity = complete_subdf.loc[:,f'regulon|{regulon}|upregulation']
                        subsample_regulon_activity = subsample_subdf.loc[:,f'regulon|{regulon}|upregulation']
                        results_dict["organ"].append(organ)
                        results_dict["sample_size"].append(sample_size)
                        results_dict["subsampling_approach"].append(subsampling_approach)
                        results_dict["replicate"].append(replicate)
                        results_dict["information_type"].append(information_type)
                        results_dict["cell_type"].append(cell_type)
                        results_dict["regulon"].append(regulon)
                        results_dict["direction"].append("upregulation")
                        results_dict["n_targets"].append(len(targets))
                        results_dict["n_captured_targets"].append(len(captured_targets))
                        results_dict["n_cells_complete"].append(complete_subdf.shape[0])
                        results_dict["n_cells_subsample"].append(subsample_subdf.shape[0])
                        results_dict["avg_activity_complete"].append(complete_regulon_activity.mean())
                        results_dict["std_activity_complete"].append(complete_regulon_activity.std())
                        results_dict["avg_activity_subsample"].append(subsample_regulon_activity.mean())
                        results_dict["std_activity_subsample"].append(subsample_regulon_activity.std())
                        results_dict["n_cell_types_complete"].append(n_cell_types_complete)
                        results_dict["n_cell_types_subsample"].append(n_cell_types_subsample)
                    except:
                        pass

            for regulon,targets in down_regulons_dict.items():
                captured_targets = targets.intersection(genes)
                if captured_targets:
                    try:
                        complete_regulon_activity = complete_subdf.loc[:,f'regulon|{regulon}|downregulation']
                        subsample_regulon_activity = subsample_subdf.loc[:,f'regulon|{regulon}|downregulation']
                        results_dict["organ"].append(organ)
                        results_dict["sample_size"].append(sample_size)
                        results_dict["subsampling_approach"].append(subsampling_approach)
                        results_dict["replicate"].append(replicate)
                        results_dict["information_type"].append(information_type)
                        results_dict["cell_type"].append(cell_type)
                        results_dict["regulon"].append(regulon)
                        results_dict["direction"].append("downregulation")
                        results_dict["n_targets"].append(len(targets))
                        results_dict["n_captured_targets"].append(len(captured_targets))
                        results_dict["n_cells_complete"].append(complete_subdf.shape[0])
                        results_dict["n_cells_subsample"].append(subsample_subdf.shape[0])
                        results_dict["avg_activity_complete"].append(complete_regulon_activity.mean())
                        results_dict["std_activity_complete"].append(complete_regulon_activity.std())
                        results_dict["avg_activity_subsample"].append(subsample_regulon_activity.mean())
                        results_dict["std_activity_subsample"].append(subsample_regulon_activity.std())
                        results_dict["n_cell_types_complete"].append(n_cell_types_complete)
                        results_dict["n_cell_types_subsample"].append(n_cell_types_subsample)
                    except:
                        pass


    results_df = pd.DataFrame(results_dict)
    results_df.to_csv(args.output_path,compression="gzip",index=False)

    print("Done!",flush=True)

if __name__ == "__main__":
    regulon_score_analysis_processing()
