import os

import sys
sys.setrecursionlimit(10000) 

import bz2
import json
import pickle
from glob import glob
from argparse import ArgumentParser
from Bio.Phylo.BaseTree import Clade,Tree

def parse_arguments():
    parser = ArgumentParser(description="")
    parser.add_argument('-d','--downsampling-dir',type=str,required=True,help="")
    parser.add_argument('-c','--cell-type',type=str,required=True,help="")
    parser.add_argument('-C','--cell-types-path',type=str,required=True,help="")
    parser.add_argument('-m','--cell-type-map-path',type=str,required=True,help="")
    parser.add_argument('-l','--label',type=str,required=True,help="")
    parser.add_argument('-o','--output-dir',type=str,required=True,help="")
    return parser.parse_args()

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

def milk_downsampling_per_celltype():
    args = parse_arguments()

    with open(args.cell_type_map_path,"rb") as handle:
        cell_type_map = pickle.load(handle)
    
    type_id = cell_type_map[args.cell_type]
    print(f"Cell type ID: {type_id}",flush=True)

    output_path = os.path.join(args.output_dir,f"{args.label}.{type_id}.pbz2")
    if os.path.exists(output_path):
        print("Output path {output_path} already exists!",flush=True)
        print("Exiting.",flush=True)
        sys.exit(0)

    print(f"Loading cell type dictionary...",flush=True)
    cell_type_dict = {}
    with open(args.cell_types_path,"r") as handle:
        handle.readline()
        for line in handle:
            sample_id,cell_type = line.strip().split("\t")
            cell_type_dict[sample_id] = cell_type

    ids = { sample_id for sample_id,ct in cell_type_dict.items() if ct == args.cell_type }
    print(f"{len(ids)} {args.cell_type}",flush=True)

    pattern = os.path.join(args.downsampling_dir,"*.groups.jsonl")
    pathlist = sorted(glob(pattern))

    clades_dict = {}

    print("Initial downsampling iteration...",flush=True)
    groups_path = pathlist[0]
    file_label = os.path.basename(groups_path).replace(".groups.jsonl","") # czi.version_20240701.embedding_scvi.iteration_270
    print(f"\t{file_label}",flush=True)
    iteration = int(file_label.split(".")[-1].split("_")[-1])
    with open(groups_path,"r") as handle:
        for line in handle:
            group_dict = json.loads(line)
            subclades = []
            for sample_id in group_dict["group"]:
                if sample_id in ids:
                    subclades.append(instantiate_leaf_node(sample_id))
            if subclades:
                # clade = instantiate_node_from_group_dictionary(group_dict,iteration)
                # clade.clades = subclades
                # clades_dict[clade.name] = clade
                if group_dict["representative_id"] in ids:
                    clade = instantiate_node_from_group_dictionary(group_dict,iteration)
                    clade.clades = subclades
                    clades_dict[clade.name] = clade
                else:
                    for subclade in subclades:
                        clades_dict[subclade.name] = subclade

    # assert sum([clade.count_terminals() for clade in clades_dict.values()]) == len(ids)

    print("Recursive downsampling iterations...",flush=True)
    for groups_path in pathlist[1:]:
        file_label = os.path.basename(groups_path).replace(".groups.jsonl","") # czi.version_20240701.embedding_scvi.iteration_270
        print(f"\t{file_label}",flush=True)
        iteration = int(os.path.basename(groups_path).split(".")[-3].split("_")[-1])
        with open(groups_path,"r") as handle:
            for line in handle:
                group_dict = json.loads(line)
                descendant_ids = []
                for sample_id in group_dict["group"]:
                    if sample_id in clades_dict:
                        descendant_ids.append(sample_id)
                if descendant_ids:
                    if group_dict["representative_id"] in ids:
                        clade = instantiate_node_from_group_dictionary(group_dict,iteration)
                        clade.clades = [clades_dict.pop(sample_id) for sample_id in descendant_ids]
                        clades_dict[clade.name] = clade
                    # clade = instantiate_node_from_group_dictionary(group_dict,iteration)
                    # clade.clades = [clades_dict.pop(sample_id) for sample_id in descendant_ids]
                    # clades_dict[clade.name] = clade

        # assert sum([clade.count_terminals() for clade in clades_dict.values()]) == len(ids)

    print(f"\n{len(clades_dict)} clades",flush=True)
    # assert len(clades_dict) == 1
    # print("Collapsing tree...",flush=True)
    # tree = Tree(list(clades_dict.values())[0])
    # collapse_tree(tree)
    clades = sorted(clades_dict.values(), key=lambda clade: clade.count_terminals(),reverse=True)

    with bz2.BZ2File(output_path,"wb") as handle:
        pickle.dump(clades,handle)
    print(f"Results written to: {output_path}",flush=True)

    print("Done!",flush=True)

if __name__ == "__main__":
    milk_downsampling_per_celltype()
