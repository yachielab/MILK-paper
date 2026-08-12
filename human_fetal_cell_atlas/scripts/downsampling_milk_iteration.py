import os
import sys
import gzip
import numpy as np
import pandas as pd
from argparse import ArgumentParser

import downsampling_helpers as helper

def parse_arguments():
    parser = ArgumentParser(description="")
    parser.add_argument('-m','--milk-dir',type=str,required=True,help="")
    parser.add_argument("-n",'--sample-size',type=int,required=True,help="")
    parser.add_argument("-u",'---upper-min-cluster-size',type=int,default=25,help="")
    parser.add_argument("-l",'---lower-min-cluster-size',type=int,default=10,help="")
    parser.add_argument('-o','--output-path',type=str,required=True,help="")
    return parser.parse_args()

def milk_downsampling_iteration(tree,sample_size,upper_min_cluster_size=10,lower_min_cluster_size=5):
    print("Function call: milk_downsampling_iteration",flush=True)
    assert upper_min_cluster_size >= lower_min_cluster_size
    """
    Get list of clades that pass the min_cluster_size threshold
    """
    clades = []
    filtered_clades = []
    for clade in tree.find_clades():
        if clade.group_size >= upper_min_cluster_size:
            clades.append(clade)
        else:
            filtered_clades.append(clade)

    """
    Add non-overlapping clades in order of smallest-to-largest recursive iteration.
    This is because the the most similar cells tend to form groups at earlier recursions.
    And prioritizing including these ensures they aren't merged into larger groups.
    """
    clades = sorted(clades,key=lambda clade: clade.iteration)
    sampled_clades = []
    covered_ids = set() # enforce non-overlapping clade sampling
    for clade in clades:
        leafset = {tip.representative_id for tip in clade.get_terminals()}
        if leafset.isdisjoint(covered_ids):
            sampled_clades.append(clade)
            covered_ids.update(leafset)
            if len(sampled_clades) >= sample_size:
                break
    print(f"{len(sampled_clades)} clades initially sampled",flush=True)

    """
    Can try to add some of the clades that were previously filtered due to min_cluster_size.
    This is intended to increase coverage of sampled clades.
    """
    if (upper_min_cluster_size-lower_min_cluster_size) >= 1 and len(sampled_clades) < sample_size:
        print(f"Adding initially filtereed clades...",flush=True)
        min_cluster_size = upper_min_cluster_size
        while filtered_clades and (len(sampled_clades) < sample_size):
            min_cluster_size -= 1 # de-incrementing min_cluster_size

            viable_clades = []
            filtered_clades_update = []
            for clade in filtered_clades:
                if clade.group_size >= min_cluster_size:
                    viable_clades.append(clade)
                else:
                    filtered_clades_update.append(clade)
            filtered_clades = filtered_clades_update
            viable_clades = sorted(viable_clades,key=lambda clade: clade.iteration)

            for clade in viable_clades:
                leafset = {tip.representative_id for tip in clade.get_terminals()}
                if not leafset.isdisjoint(covered_ids):
                    assert leafset.issubset(covered_ids)
                    continue
                sampled_clades.append(clade)
                covered_ids.update(leafset)
                if len(sampled_clades) >= sample_size:
                    break
            if min_cluster_size == 1:
                break
    print(f"{len(sampled_clades)} clades sampled after adding filtered clades",flush=True)

    """
    If the sample set is still below the target sample size, can expand clades to their children.
    """
    if len(sampled_clades) < sample_size:
        print(f"Clade expansion...",flush=True)
        sampled_clades = sorted(sampled_clades,key=lambda clade: clade.iteration)
        while len(sampled_clades) < sample_size:
            clade = sampled_clades.pop(0)
            if clade.is_terminal():
                sampled_clades.append(clade)
            else:
                sampled_clades.extend(clade.clades)
            
            break_flag = True
            for clade in sampled_clades:
                if not clade.is_terminal():
                    break_flag = False
            if break_flag:
                break
    print(f"{len(sampled_clades)} clades in final sample",flush=True)
    return sampled_clades

def downsampling_milk_iteration():
    args = parse_arguments()
    print("===================================",flush=True)
    print("downsampling_milk_iteration",flush=True)
    print(args.milk_dir,flush=True)
    print(args.sample_size,flush=True)
    print(args.upper_min_cluster_size,flush=True)
    print(args.lower_min_cluster_size,flush=True)
    print(args.output_path,flush=True)
    print("===================================",flush=True)

    vertices_path = os.path.join(args.milk_dir,"output","vertices.csv.gz")
    vertices_df = pd.read_csv(vertices_path)
    edges_path = os.path.join(args.milk_dir,"output","edges.csv.gz")
    edges_df = pd.read_csv(edges_path)
    tree = helper.construct_tree_object(vertices_df,edges_df)

    if tree.count_terminals() <= args.sample_size:
        with gzip.open(args.output_path,"wt") as handle:
            for tip in tree.get_terminals():
                handle.write(f"{tip.representative_id}\t{tip.representative_id}\n")
        print("Done!",flush=True)
        sys.exit(0)


    clades = milk_downsampling_iteration(
        tree=tree,
        sample_size=args.sample_size,
        upper_min_cluster_size=args.upper_min_cluster_size,
        lower_min_cluster_size=args.lower_min_cluster_size
    )

    print(f"{len(clades)} cells sampled.",flush=True)

    with gzip.open(args.output_path,"wt") as handle:
        for clade in clades:
            representative_id = clade.representative_id
            group = [tip.representative_id for tip in clade.get_terminals()]
            handle.write(f"{representative_id}\t{','.join(group)}\n")

    print("Done!",flush=True)

if __name__ == "__main__":
    downsampling_milk_iteration()
