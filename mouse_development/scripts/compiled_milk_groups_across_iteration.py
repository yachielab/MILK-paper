import os
import gzip
import json
import numpy as np
from glob import glob
from argparse import ArgumentParser

def parse_arguments():
    parser = ArgumentParser(description="")
    parser.add_argument('-m','--milk-dir',type=str,required=True,help="")
    return parser.parse_args()

def extract_iteration(path):
    iteration = os.path.basename(path).replace(".gz","").replace(".groups.jsonl","")
    iteration = int(iteration.split(".")[-1].split("_")[-1])
    return iteration

def write_compiled_milk_groups(groups_dict,groups_path):
    with gzip.open(groups_path,"wt") as handle:
        for representative_id,group in groups_dict.items():
            handle.write(f"{representative_id}\t{','.join(group)}\n")
    return

def compiled_milk_groups_across_iteration():
    args = parse_arguments()

    pattern = os.path.join(args.milk_dir,"*.groups.jsonl.gz")
    pathlist = sorted(glob(pattern),key=extract_iteration)
    assert pathlist, "No group files!"

    compiled_groups_dict = {}
    ancestor_map = {}
    groups_path = pathlist[0]
    iteration   = extract_iteration(groups_path)+1
    with gzip.open(groups_path,"rt") as handle:
        for line in handle:
            group_dict = json.loads(line)
            representative_id = group_dict["representative_id"]
            compiled_groups_dict[representative_id] = group_dict["group"]
            for sample_id in group_dict["group"]:
                ancestor_map[sample_id] = representative_id

    compiled_groups_path = groups_path.replace(".jsonl.gz",".txt.gz")
    write_compiled_milk_groups(compiled_groups_dict,compiled_groups_path)

    print(iteration,len(compiled_groups_dict),np.sum([len(g) for g in compiled_groups_dict.values()]),flush=True)

    for groups_path in pathlist[1:]:
        iteration = extract_iteration(groups_path)+1
        update_compiled_groups_dict = {}
        update_ancestor_map = {}
        with gzip.open(groups_path,"rt") as handle:
            for line in handle:
                group_dict = json.loads(line)
                representative_id = group_dict["representative_id"]

                group = set()
                for sample_id in group_dict["group"]:
                    group.update(compiled_groups_dict[ancestor_map[sample_id]])

                update_compiled_groups_dict[representative_id] = group
                for sample_id in group:
                    update_ancestor_map[sample_id] = representative_id
        compiled_groups_dict = update_compiled_groups_dict
        ancestor_map = update_ancestor_map
        print(iteration,len(compiled_groups_dict),np.sum([len(g) for g in compiled_groups_dict.values()]),flush=True)

        compiled_groups_path = groups_path.replace(".groups.jsonl.gz",".compiled_groups.txt.gz")
        write_compiled_milk_groups(compiled_groups_dict,compiled_groups_path)

    print("Done!",flush=True)

if __name__ == "__main__":
    compiled_milk_groups_across_iteration()
