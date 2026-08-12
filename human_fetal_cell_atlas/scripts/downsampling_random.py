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
    parser.add_argument("-r",'--replicates',type=int,default=10,help="")
    parser.add_argument("-s",'--seed',type=int,default=21,help="")
    parser.add_argument('-o','--output-dir',type=str,required=True,help="")
    return parser.parse_args()

def get_cell_types_dictionary(metadata_df):
    celltypes_dict = defaultdict(list)
    for representative_id,cell_type in zip(metadata_df.index,metadata_df["cell_type"]):
        celltypes_dict[cell_type].append(representative_id)
    return celltypes_dict

def random_downsampling_per_celltype(metadata_df,sample_size):
    cutoff = sample_size//metadata_df["cell_type"].nunique()
    celltypes_dict = get_cell_types_dictionary(metadata_df)

    sampled_ids = set()
    for cell_type,cell_list in celltypes_dict.items():
        if len(cell_list) <= cutoff:
            sampled_ids.update(cell_list)
        else:
            sampled_ids.update(random.sample(cell_list,cutoff))

    return sampled_ids

def downsampling_random():
    args = parse_arguments()

    random.seed(args.seed)

    print("downsampling_random_celltype")
    print(args.metadata_path,flush=True)
    print(args.sample_size,flush=True)
    print(args.replicates,flush=True)
    print(args.output_dir,flush=True)

    metadata_df = pd.read_csv(args.metadata_path,index_col=0,low_memory=False)
    metadata_df = metadata_df[~metadata_df["cell_type"].isna()].copy()
    organ = os.path.basename(args.metadata_path).split(".")[0]

    for r in range(args.replicates):
        if args.sample_size >= metadata_df.shape[0]:
            random_unbiased = list(metadata_df.index)
        else:
            random_unbiased = random.sample(list(metadata_df.index),args.sample_size)
        outpath = os.path.join(args.output_dir,f"{organ}.sample_{args.sample_size}.random.replicate_{r+1:0>3}.txt.gz")
        with gzip.open(outpath,"wt") as handle:
            handle.write("\n".join(list(random_unbiased))+"\n")

        random_per_celltype = random_downsampling_per_celltype(metadata_df,args.sample_size)
        outpath = os.path.join(args.output_dir,f"{organ}.sample_{args.sample_size}.random_celltype.replicate_{r+1:0>3}.txt.gz")
        with gzip.open(outpath,"wt") as handle:
            handle.write("\n".join(list(random_per_celltype))+"\n")

    print("Done!",flush=True)

if __name__ == "__main__":
    downsampling_random()
