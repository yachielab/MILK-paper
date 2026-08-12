import os
import gzip
import json
import numpy as np
import pandas as pd
from glob import glob
from argparse import ArgumentParser

def parse_arguments():
    parser = ArgumentParser(description="")
    parser.add_argument('-a','--metadata-path',type=str,required=True,help="")
    parser.add_argument('-m','--milk-dir',type=str,required=True,help="")
    parser.add_argument("-f",'--feature-label',type=str,required=True,help="")
    parser.add_argument("-t",'--tissue-general',type=str,required=True,help="")
    parser.add_argument("-n",'--sample-size',type=int,required=True,help="")
    parser.add_argument('-o','--output-path',type=str,required=True,help="")
    return parser.parse_args()

def milk_downsampling_per_celltype(milk_dir,metadata_df,sample_size,feature_label):
    features = metadata_df[feature_label].unique()
    cutoff = sample_size//len(features)

    feature_dict = {}
    downsampling_dict = {feature:{} for feature in features}
    for sample_id,feature in zip(metadata_df.index,metadata_df[feature_label]):
        sample_id = str(sample_id)
        downsampling_dict[feature][sample_id] = [sample_id]
        feature_dict[sample_id] = feature

    pattern = os.path.join(milk_dir,"*.groups.jsonl.gz")
    pathlist = sorted(glob(pattern))
    assert pathlist

    for groups_path in pathlist:
        label = os.path.basename(groups_path).replace(".groups.jsonl.gz","")
        with gzip.open(groups_path,"rt") as handle:
            for line in handle:
                group_dict = json.loads(line)
                representative = group_dict["representative_id"]
                feature = feature_dict[representative]
                n_groups = len(downsampling_dict[feature])
                group = group_dict["group"]

                """
                Do not consider groups that fall under the following criteria:
                1. the number of groups of this cell type is at or below the specified cutoff
                2. the group size is 1 (i.e., a unary node where the child and parent are the same)
                """
                if (n_groups <= cutoff) or (len(group) == 1):
                    continue

                score = np.mean([(feature_dict[sample_id] == feature) for sample_id in group])
                if score != 1:
                    continue

                updated_group = []
                for sample_id in group:
                    updated_group.extend(downsampling_dict[feature].pop(sample_id,[]))
                downsampling_dict[feature][representative] = updated_group

        flag = True
        for feature,groups_dict in downsampling_dict.items():
            if len(groups_dict) > cutoff:
                flag = False
                break
        if flag:
            break

    for feature in features:
        if len(downsampling_dict[feature]) > cutoff:
            groups_dict = dict(sorted(downsampling_dict[feature].items(), key=lambda g: len(g[1]), reverse=True))
            updated_groups_dict = {}
            for representative,group in groups_dict.items():
                if len(updated_groups_dict) >= cutoff: break
                updated_groups_dict[representative] = group
            downsampling_dict[feature] = updated_groups_dict
    return downsampling_dict


def downsampling_milk_celltype():
    args = parse_arguments()

    print("downsampling_milk_celltype",flush=True)
    print(f"\tMetadata path: {args.metadata_path}",flush=True)
    print(f"\tSample size: {args.sample_size}",flush=True)
    print(f"\tMILK directory: {args.milk_dir}",flush=True)
    print(f"\tFeature: {args.feature_label}",flush=True)
    print(f"\tTissue general subset: {args.tissue_general}",flush=True)
    print(f"\tOutput path: {args.output_path}",flush=True)

    metadata_df = pd.read_csv(args.metadata_path,index_col=0,low_memory=True)
    metadata_df["tissue_general"] = [tissue_general.replace(" ","_") for tissue_general in metadata_df["tissue_general"]]

    ### Adding this specifically for tissue_general subsets!
    metadata_df = metadata_df[metadata_df["tissue_general"] == args.tissue_general].copy()

    N = metadata_df.shape[0]
    print(f"N={N}",flush=True)

    # metadata_df = adata[adata.obs["Main_cluster_name"] != "nan"].copy()
    n = 0
    downsampling_dict = milk_downsampling_per_celltype(args.milk_dir,metadata_df,args.sample_size,args.feature_label)
    print("Downsampling process completed!",flush=True)
    with gzip.open(args.output_path,"wt") as handle:
        for cell_type,groups_dict in downsampling_dict.items():
            print(f"Cell type: {cell_type} ========== {len(groups_dict)} groups.",flush=True)
            for representative_id,group in groups_dict.items():
                group = [str(sample_id) for sample_id in group]
                handle.write(f"{representative_id}\t{','.join(group)}\n")
                n += len(group)

    print(f"Finished downsampling process: {n}/{N}={n/N} coverage",flush=True)
    print("Done!",flush=True)

if __name__ == "__main__":
    downsampling_milk_celltype()
