import os
import gzip
import random
import pandas as pd
from argparse import ArgumentParser
from collections import defaultdict

def parse_arguments():
    parser = ArgumentParser(description="")
    parser.add_argument('-a','--metadata-path',type=str,required=True,help="")
    parser.add_argument("-n",'--sample-size',type=int,required=True,help="")
    parser.add_argument("-l",'--label',type=str,required=True,help="")
    parser.add_argument("-f",'--feature-label',type=str,required=True,help="")
    parser.add_argument("-r",'--replicates',type=int,default=10,help="")
    parser.add_argument("-s",'--seed',type=int,default=21,help="")
    parser.add_argument('-o','--output-dir',type=str,required=True,help="")
    return parser.parse_args()

def get_feature_dictionary(metadata_df,feature_label):
    feature_dict = defaultdict(list)
    for representative_id,feature in zip(metadata_df.index,metadata_df[feature_label]):
        feature_dict[feature].append(str(representative_id))
    return feature_dict

def random_downsampling_per_celltype(metadata_df,sample_size,feature_label):
    cutoff = sample_size//metadata_df[feature_label].nunique()
    feature_dict = get_feature_dictionary(metadata_df,feature_label)

    sampled_ids = set()
    for _,cell_list in feature_dict.items():
        if len(cell_list) <= cutoff:
            sampled_ids.update(cell_list)
        else:
            sampled_ids.update(random.sample(cell_list,cutoff))

    return sampled_ids

def downsampling_random():
    args = parse_arguments()

    random.seed(args.seed)

    print("downsampling_random",flush=True)
    print(f"\tMetadata path: {args.metadata_path}",flush=True)
    print(f"\tSample size: {args.sample_size}",flush=True)
    print(f"\tLabel: {args.label}",flush=True)
    print(f"\tFeature: {args.feature_label}",flush=True)
    print(f"\tReplicates: {args.replicates}",flush=True)
    print(f"\tOutput directory: {args.output_dir}",flush=True)

    metadata_df = pd.read_csv(args.metadata_path,index_col=0,low_memory=False)

    for r in range(args.replicates):
        if args.sample_size >= metadata_df.shape[0]:
            random_unbiased = list(metadata_df.index)
        else:
            random_unbiased = random.sample(list(metadata_df.index),args.sample_size)
        outpath = os.path.join(args.output_dir,f"{args.label}.sample_{args.sample_size}.no_features.random.replicate_{r+1:0>3}.txt.gz")
        with gzip.open(outpath,"wt") as handle:
            ids = [str(sample_id) for sample_id in random_unbiased]
            handle.write("\n".join(ids)+"\n")

        random_per_celltype = random_downsampling_per_celltype(metadata_df,args.sample_size,args.feature_label)
        outpath = os.path.join(args.output_dir,f"{args.label}.sample_{args.sample_size}.{args.feature_label}.random_celltype.replicate_{r+1:0>3}.txt.gz")
        with gzip.open(outpath,"wt") as handle:
            ids = [str(sample_id) for sample_id in random_per_celltype]
            handle.write("\n".join(ids)+"\n")

    print("Done!",flush=True)

if __name__ == "__main__":
    downsampling_random()
