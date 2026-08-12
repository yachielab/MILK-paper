import os

import sys
sys.setrecursionlimit(10000) 

import bz2
import gzip
import pickle
import numpy as np
from copy import deepcopy
from argparse import ArgumentParser
from collections import defaultdict
from Bio.Phylo.BaseTree import Clade,Tree

def parse_arguments():
    parser = ArgumentParser(description="")
    parser.add_argument('-i','--input-dir',type=str,required=True,help="")
    parser.add_argument('-l','--label',type=str,required=True,help="")
    parser.add_argument('-m','--cell-type-map-path',type=str,required=True,help="")
    parser.add_argument('-c','--cell-type',type=str,required=True,help="")
    parser.add_argument('-o','--output-dir',type=str,required=True,help="")
    return parser.parse_args()

def collapse_tree(tree):
    stack = [(tree.clade,0)]
    while stack:
        clade,depth = stack.pop()
        clade.depth = depth
        clade.branch_length = 1
        if not clade.is_terminal():
            if len(clade) == 1 and clade[0].name == clade.name:
                subclade = clade[0]
                while len(subclade) == 1 and subclade[0].name == clade.name:
                    subclade = subclade[0]
                clade.clades = [subclade]
        for subclade in clade:
            stack.append((subclade,depth+1))
    return

def cell_tree_cutoff_subsampling():
    args = parse_arguments()

    with open(args.cell_type_map_path,"rb") as handle:
        cell_type_map = pickle.load(handle)
    
    type_id = cell_type_map[args.cell_type]
    print(f"Cell type ID: {type_id}",flush=True)

    clades_path = os.path.join(args.input_dir,f"{args.label}.{type_id}.pbz2")
    full_label = os.path.basename(clades_path).replace(".pbz2","")

    with bz2.BZ2File(clades_path,"rb") as handle:
        clades = pickle.load(handle)

    subsampling_dict = defaultdict(dict)
    for cutoff in [100,250,500,750,1000,2000]:
        print(f"Cutoff: {cutoff}",flush=True)
        if len(clades) >= cutoff:
            for clade in clades[:cutoff]:
                subsampling_dict[cutoff][clade.name] = [tip.name for tip in clade.get_terminals()]
        elif np.sum([clade.count_terminals() for clade in clades]) <= cutoff:
            for clade in clades:
                for tip in clade.get_terminals():
                    subsampling_dict[cutoff][tip.name] = [tip.name]
        else:
            sampled_clades = deepcopy(clades)
            while len(sampled_clades) < cutoff:
                clade = sampled_clades.pop(0)
                sampled_clades.extend(clade.clades)
                sampled_clades = sorted(sampled_clades, key=lambda clade: clade.count_terminals(),reverse=True)
            for clade in sampled_clades:
                subsampling_dict[cutoff][clade.name] = [tip.name for tip in clade.get_terminals()]

    for cutoff,groups_dict in subsampling_dict.items():
        output_path = os.path.join(args.output_dir,f"{full_label}.cutoff_{cutoff}.milk_celltype.subsample.txt.gz")
        with gzip.open(output_path,"wt") as handle:
            for representative_id,group in groups_dict.items():
                handle.write(f"{representative_id}\t{','.join(group)}\n")
        print(f"Results written to file: {output_path}",flush=True)
    
    # print(f"Cell tree path: {cell_tree_path}",flush=True)
    # print(f"Output path: {output_path}",flush=True)

    # if os.path.exists(output_path):
    #     print(f"Output file already exists!",flush=True)
    #     print(f"\t{output_path}",flush=True)
    #     print("Exiting.",flush=True)
    #     sys.exit(0)

    # with bz2.BZ2File(cell_tree_path,"rb") as handle:
    #     cell_tree = pickle.load(handle)
    #     # assert len(clades_dict) == 1
    #     # cell_tree = Tree(list(clades_dict.values())[0])
    #     # collapse_tree(cell_tree)

    # print(f"{cell_tree.count_terminals()} cells.",flush=True)

    # if cell_tree.count_terminals() <= args.cutoff:
    #     clades = cell_tree.get_terminals()
    # else:
    #     clades = [cell_tree.clade]
    #     while len(clades) < args.cutoff:
    #         updated_clades = []
    #         for clade in clades:
    #             if clade.is_terminal():
    #                 updated_clades.append(clade)
    #             else:
    #                 updated_clades.extend(clade.clades)
    #         clades = updated_clades

    # with gzip.open(output_path,"wt") as handle:
    #     for clade in clades:
    #         group = [tip.name for tip in clade.get_terminals()]
    #         handle.write(f"{clade.name}\t{','.join(group)}\n")

    print("Done!",flush=True)

if __name__ == "__main__":
    cell_tree_cutoff_subsampling()
