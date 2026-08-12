import os
import gzip
import json
import numpy as np
import pandas as pd

from glob import glob
from collections import defaultdict
from Bio.Phylo.BaseTree import Clade

from argparse import ArgumentParser

def parse_arguments():
    parser = ArgumentParser(description="")
    parser.add_argument('-i','--milk-dir',type=str,required=True,help="")
    parser.add_argument('-n','--sample-size',type=int,required=True,help="")
    parser.add_argument('-o','--output-path',type=str,required=True,help="")
    return parser.parse_args()

def extract_iteration_label(path):
    iteration = os.path.basename(path).replace(".gz","").replace(".groups.jsonl","")
    iteration = int(iteration.split(".")[-1].split("_")[-1])
    return iteration

def open_file_read(path):
    if path.endswith(".gz"):
        return gzip.open(path,"rt")
    else:
        return open(path,"r")

def instantiate_leaf_node(representative_id):
    clade = Clade(name=representative_id)
    clade.threshold = 0
    clade.iteration = -1
    clade.distances = None
    clade.specificity = None
    clade.resolution = None
    return clade

def instantiate_node_from_group_dictionary(group_dict,iteration):
    clade = Clade(name=group_dict["representative_id"])
    clade.threshold = group_dict["threshold"]
    clade.iteration = iteration
    clade.distances = group_dict["distances"]
    clade.specificity = group_dict["specificity"]
    clade.resolution = None if (clade.distances is None) else len(group_dict["distances"])
    return clade

def milk_unbiased_subsampling():
    args = parse_arguments()
    N = args.sample_size

    pattern = os.path.join(args.milk_dir,"*.groups.jsonl.gz")
    pathlist = sorted(glob(pattern))
    for groups_path in pathlist:
        iteration = int(os.path.basename(groups_path).replace(".groups.jsonl.gz","").split(".")[-1].split("_")[-1])
        n = 0
        with gzip.open(groups_path,"rt") as handle:
            for line in handle:
                n += 1
        print(f"Iteration {iteration}: {n} cells",flush=True)
        if n < N:
            groups_dict = defaultdict(set)
            spread_dict = {}
            specificity_dict = {}
            threshold_dict = {}
            ancestor_map = {}
            with gzip.open(groups_path,"rt") as handle:
                for line in handle:
                    group_dict = json.loads(line)
                    representative = group_dict["representative_id"]
                    groups_dict[representative].update(group_dict["group"])
                    spread_dict[representative] = np.mean(group_dict["distances"]) if group_dict["distances"] else None
                    specificity_dict[representative] = np.mean(group_dict["specificity"]) if group_dict["specificity"] else None
                    threshold_dict[representative] = group_dict["threshold"]
                    for sample_id in group_dict["group"]:
                        ancestor_map[sample_id] = representative
            cutoff_iteration = iteration
            print("========== Cutoff ==========",flush=True)
            break

    print("Collecting groups from previous iterations...",flush=True)
    for groups_path in pathlist[:cutoff_iteration][::-1]:
        iteration = int(os.path.basename(groups_path).replace(".groups.jsonl.gz","").split(".")[-1].split("_")[-1])
        with gzip.open(groups_path,"rt") as handle:
            for line in handle:
                group_dict = json.loads(line)
                groups_dict[ancestor_map[group_dict["representative_id"]]].update(group_dict["group"])
                for sample_id in group_dict["group"]:
                    ancestor_map[sample_id] = ancestor_map[group_dict["representative_id"]]

    results_dict = {
        "representative_id":[],
        "sample_id":[],
        "is_representative":[],
        "group_size":[],
        "iteration":[],
        "threshold":[],
        "spread":[],
        "specificity":[]
    }
    for representative_id,group in groups_dict.items():
        for sample_id in group:
            results_dict["representative_id"].append(representative_id)
            results_dict["sample_id"].append(sample_id)
            results_dict["is_representative"].append(sample_id == representative_id)
            results_dict["group_size"].append(len(group))
            results_dict["iteration"].append(cutoff_iteration)
            results_dict["threshold"].append(threshold_dict[representative_id])
            results_dict["spread"].append(spread_dict[representative_id])
            results_dict["specificity"].append(specificity_dict[representative_id])

    results_df = pd.DataFrame(results_dict)
    results_df.to_csv(args.output_path,compression="gzip",index=False)

    print("Done!",flush=True)

if __name__ == "__main__":
    milk_unbiased_subsampling()
