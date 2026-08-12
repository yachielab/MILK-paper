import os
import sys
import gzip
import json
from glob import glob
from argparse import ArgumentParser

def parse_arguments():
    parser = ArgumentParser(description="")
    parser.add_argument('-m','--milk-dir',type=str,required=True,help="")
    parser.add_argument("-n",'--sample-size',type=int,required=True,help="")
    parser.add_argument('-o','--output-path',type=str,required=True,help="")
    return parser.parse_args()

def downsampling_milk_unbiased():
    args = parse_arguments()

    print("downsampling_milk_unbiased")
    print(args.milk_dir,flush=True)
    print(args.sample_size,flush=True)
    print(args.output_path,flush=True)

    pattern = os.path.join(args.milk_dir,"*.groups.jsonl.gz")
    pathlist = sorted(glob(pattern))
    assert pathlist

    # Initial iteration performed separately
    groups_path = pathlist[0]
    label = os.path.join(groups_path).replace(".groups.json.gz","")
    groups_dict = {}
    with gzip.open(groups_path,"rt") as handle:
        for line in handle:
            group_dict = json.loads(line)
            for sample_id in group_dict["group"]:
                groups_dict[sample_id] = [sample_id]
    if len(groups_dict) <= args.sample_size:
        print("Trivial group initialization",len(groups_dict),"========== cutoff",flush=True)
        with gzip.open(args.output_path,"wt") as handle:
            for representative_id,group in groups_dict.items():
                handle.write(f"{representative_id}\t{','.join(group)}\n")
        print("Done!",flush=True)
        sys.exit(0)
    else:
        print(label,len(groups_dict),flush=True)

    # Carry out remaining iterations
    for groups_path in pathlist:
        label = os.path.join(groups_path).replace(".groups.json.gz","")
        groups_dict = {}
        with gzip.open(groups_path,"rt") as handle:
            for line in handle:
                group_dict = json.loads(line)
                groups_dict[group_dict["representative_id"]] = group_dict["group"]
        if len(groups_dict) <= args.sample_size:
            print(label,len(groups_dict),"========== cutoff",flush=True)
            with gzip.open(args.output_path,"wt") as handle:
                for representative_id,group in groups_dict.items():
                    handle.write(f"{representative_id}\t{','.join(group)}\n")
            print("Done!",flush=True)
            sys.exit(0)
        else:
            print(label,len(groups_dict),flush=True)


if __name__ == "__main__":
    downsampling_milk_unbiased()
