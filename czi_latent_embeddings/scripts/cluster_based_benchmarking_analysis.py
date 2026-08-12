import os
import gzip
import numpy as np
import pandas as pd
from glob import glob
from collections import defaultdict
from argparse import ArgumentParser
from sklearn.metrics import adjusted_rand_score, adjusted_mutual_info_score, homogeneity_score

def parse_arguments():
    parser = ArgumentParser(description="")
    parser.add_argument('-i','--input-path',type=str,required=True,help="")
    parser.add_argument('-c','--cell-ontology-path',type=str,required=True,help="")
    parser.add_argument('-t','--tissue-ontology-path',type=str,required=True,help="")
    parser.add_argument('-o','--output-path',type=str,required=True,help="")
    return parser.parse_args()

def cluster_based_benchmarking_analysis():
    args = parse_arguments()

    cell_ontology_df = pd.read_csv(args.cell_ontology_path)
    tissue_ontology_df = pd.read_csv(args.tissue_ontology_path)

    cell_class_dict = {}
    cell_subclass_dict = {}
    for row in cell_ontology_df.itertuples(index=False):
        cell_class_dict[row.cell_type] = row.cell_class
        cell_subclass_dict[row.cell_type] = row.cell_subclass

    system_dict = {}
    organ_dict  = {}
    for row in tissue_ontology_df.itertuples(index=False):
        system_dict[row.tissue_general] = row.system
        organ_dict[row.tissue_general] = row.organ

    columns = [
        'dataset_id','assay','cell_type','development_stage','disease',
        'donor_id','sex','suspension_type','tissue','tissue_general',
        "cell_class","cell_subclass","organ","system"
    ]

    results_dict = {
        "model":[],
        "metric":[],
        "target_sample_size":[],
        "actual_sample_size":[],
        "subsampling_feature_label":[],
        "subsampling_approach":[],
        "replicate":[],
        "benchmarking_feature_label":[],
        "leiden_resolution":[],
        "ari":[],
        "ami":[],
        "homogeneity":[],
        "integrated":[],
        "augmented":[]
    }

    label = os.path.basename(args.input_path).replace(".csv.gz","")
    info = label.split(".")
    model = info[2].split("_")[1]
    metric = info[3]
    target_sample_size = int(info[4].split("_")[1])
    subsampling_feature_label = info[5]
    subsampling_approach = info[6]
    replicate = int(info[7].split("_")[1])
    df = pd.read_csv(args.input_path)
    df["cell_class"] = [cell_class_dict[ct] if ct in cell_class_dict else np.nan for ct in df["cell_type"]]
    df["cell_subclass"] = [cell_subclass_dict[ct] if ct in cell_subclass_dict else np.nan  for ct in df["cell_type"]]
    df["organ"] = [organ_dict[tissue_general] if tissue_general in organ_dict else np.nan for tissue_general in df["tissue_general"]]
    df["system"] = [system_dict[tissue_general] if tissue_general in system_dict else np.nan for tissue_general in df["tissue_general"]]
    actual_sample_size = df.shape[0]
    leiden_resolution = df["leiden_resolution"].iloc[0]
    conditions = [
        ("integrated", "original",  df["integrated_leiden"]),
        ("integrated", "augmented", df["integrated_leiden"]),
        ("unintegrated", "original",  df["unintegrated_leiden"]),
        ("unintegrated", "augmented", df["unintegrated_leiden"])
    ]
    for benchmarking_feature_label in columns:
        for integrated_flag, augmented_flag, leiden_col in conditions:
            results_dict["model"].append(model)
            results_dict["metric"].append(metric)
            results_dict["target_sample_size"].append(target_sample_size)
            results_dict["actual_sample_size"].append(actual_sample_size)
            results_dict["subsampling_feature_label"].append(subsampling_feature_label)
            results_dict["subsampling_approach"].append(subsampling_approach)
            results_dict["replicate"].append(replicate)
            results_dict["benchmarking_feature_label"].append(benchmarking_feature_label)
            results_dict["leiden_resolution"].append(leiden_resolution)
            leiden_labels = []
            benchmarking_labels = []
            for leiden,feature,count in zip(leiden_col,df[benchmarking_feature_label],df["augmented_count"]):
                if pd.isna(feature): continue
                if augmented_flag == "original":
                    count = 1
                leiden_labels.extend([leiden]*count)
                benchmarking_labels.extend([feature]*count)
            results_dict["ari"].append(adjusted_rand_score(leiden_labels,benchmarking_labels))
            results_dict["ami"].append(adjusted_mutual_info_score(leiden_labels,benchmarking_labels))
            results_dict["homogeneity"].append(homogeneity_score(leiden_labels,benchmarking_labels))
            results_dict["integrated"].append(integrated_flag)
            results_dict["augmented"].append(augmented_flag)

    results_df = pd.DataFrame(results_dict)
    results_df.to_csv(args.output_path,compression="gzip",index=False)

    print("Done!",flush=True)

if __name__ == "__main__":
    cluster_based_benchmarking_analysis()
