import os
import gzip
import numpy as np
import pandas as pd
from argparse import ArgumentParser

import downsampling_helpers as helper

def parse_arguments():
    parser = ArgumentParser(description="")
    parser.add_argument('-m','--milk-dir',type=str,required=True,help="")
    parser.add_argument("-n",'--sample-size',type=int,required=True,help="")
    parser.add_argument("-c",'--outlier-cutoff',type=int,required=True,help="")
    parser.add_argument('-o','--output-path',type=str,required=True,help="")
    return parser.parse_args()

def milk_downsampling_specificity(tree,sample_size,outlier_cutoff):
    """ Prioritize breaking down clades with lower specificity (non-intuitive)
    """
    clades,filtered_clades = helper.top_down_initial_sampling_phase(tree,30,outlier_cutoff)
    stack = sorted(clades,key=lambda clade: (np.isnan(clade.specificity),clade.specificity))
    while stack and (len(stack) < sample_size):
        clade = stack.pop(0)
        if clade.is_terminal():
            stack.append(clade)
        else:
            stack.extend(clade.clades)
        stack = sorted(stack, key=lambda clade: (np.isnan(clade.specificity),clade.specificity))

    n = len(stack)
    if n < sample_size:
        m = sample_size-n
        # print(f"\t\tAdding {m} filtered cells")
        filtered_clades = sorted(filtered_clades,key=lambda clade: (np.isnan(clade.specificity),clade.specificity))
        stack.extend(filtered_clades[m:])

    return stack

def downsampling_milk_specificity():
    args = parse_arguments()

    print("downsampling_milk_spread")
    print(args.milk_dir,flush=True)
    print(args.sample_size,flush=True)
    print(args.outlier_cutoff,flush=True)
    print(args.output_path,flush=True)

    vertices_path = os.path.join(args.milk_dir,"output","vertices.csv.gz")
    vertices_df = pd.read_csv(vertices_path)
    edges_path = os.path.join(args.milk_dir,"output","edges.csv.gz")
    edges_df = pd.read_csv(edges_path)
    tree = helper.construct_tree_object(vertices_df,edges_df)

    clades = milk_downsampling_specificity(tree,args.sample_size,args.outlier_cutoff)
    with gzip.open(args.output_path,"wt") as handle:
        for clade in clades:
            representative_id = clade.representative_id
            group = [tip.representative_id for tip in clade.get_terminals()]
            handle.write(f"{representative_id}\t{','.join(group)}\n")


    print("Done!",flush=True)

if __name__ == "__main__":
    downsampling_milk_specificity()
