import os
import gzip
import numpy as np
import scanpy as sc
from argparse import ArgumentParser

import os
import bz2
import pickle
import pandas as pd


from glob import glob
from scipy.stats import entropy
from collections import deque,defaultdict
from Bio.Phylo.BaseTree import Tree,Clade

def instantiate_node(node_id,info_dict):
    node = Clade(name=node_id)
    node_dict = info_dict[node_id]
    node.representative_id = node_dict["representative_id"]
    node.group_size = node_dict["group_size"]
    node.iteration = node_dict["iteration"]
    node.threshold = node_dict["threshold"]
    node.spread = node_dict["spread"]
    node.specificity = node_dict["specificity"]
    node.resolution = node_dict["resolution"]
    return node

def construct_tree_object(vertices_df,edges_df):
    """
    For each (parent) node, provide list of (children) subnodes (top is root; bottom refers to leaves)
    """
    descendents_dict = edges_df.groupby("source")["target"].apply(list).to_dict()
    max_iteration_df = vertices_df[vertices_df["iteration"] == vertices_df["iteration"].max()]
    assert max_iteration_df.shape[0] == 1 # there must only be one group at end if MILK runs successfully

    root_id = max_iteration_df["node_id"].values[0]
    node_info_dict = vertices_df.set_index("node_id").to_dict(orient="index")

    root_node = instantiate_node(root_id,node_info_dict)
    queue = deque([root_node])
    while queue:
        clade = queue.popleft()
        subclades = []
        for sample_id in descendents_dict.get(clade.name,[]):
            subclade = instantiate_node(sample_id,node_info_dict)
            subclades.append(subclade)
            queue.append(subclade)
        clade.clades = subclades

    return Tree(root_node)

def collapse_degenerate_branches(tree):
    queue = deque([tree.clade])
    while queue:
        clade = queue.popleft()
        if not clade.is_terminal():
            while len(clade) == 1 and not clade[0].is_terminal():
                clade.clades = clade[0].clades

        for subclade in clade:
            queue.append(subclade)
    return

def compute_entropy(clusters):
    return entropy(np.bincount(clusters)/len(clusters))

def parse_arguments():
    parser = ArgumentParser(description="")
    parser.add_argument('-m','--milk-dir',type=str,required=True,help="")
    parser.add_argument('-c','--cell-ontology-path',type=str,required=True,help="")
    parser.add_argument('-t','--tissue-ontology-path',type=str,required=True,help="")
    parser.add_argument('-s','--subsamples-dir',type=str,required=True,help="")
    parser.add_argument('-l','--metadata-label',type=str,required=True,help="")
    return parser.parse_args()

def information_gain_analysis():
    args = parse_arguments()

    cell_ontology_df = pd.read_csv(args.cell_ontology_path)
    tissue_ontology_df = pd.read_csv(args.tissue_ontology_path)

    cell_class_dict = {}
    cell_subclass_dict = {}
    for row in cell_ontology_df.itertuples(index=False):
        cell_class_dict[row.cell_type] = row.cell_class
        cell_subclass_dict[row.cell_type] = row.cell_subclass

    system_dict = {}
    organ_dict  = {}
    for row in tissue_ontology_df.itertuples(index=False):
        system_dict[row.tissue_general] = row.system
        organ_dict[row.tissue_general] = row.organ

    columns = [
        'dataset_id','assay','cell_type','development_stage','disease',
        'donor_id','sex','suspension_type','tissue','tissue_general',
        "cell_class","cell_subclass","organ","system"
    ]

    results_dict = {
        "label":[],
        "metadata_label":[],
        "model":[],
        "metric":[],
        "target_sample_size":[],
        "feature_label":[],
        "subsampling_approach":[],
        "replicate":[],
        "clade_size":[],
        "clade_entropy":[],
        "subclade_entropies":[]
    }

    label = os.path.basename(args.milk_dir).replace(".milk.out","")

    info = label.replace("czi.version_20240701.","").split(".")
    model = info[0].split("_")[1]
    metric = info[1]
    target_sample_size = int(info[2].split("_")[1])
    feature_label = info[3]
    subsampling_approach = info[4]
    replicate = int(info[5].split("_")[1])

    subsample_path = os.path.join(args.subsamples_dir,f"{label}.txt.gz")
    subsample_dict = {}
    with gzip.open(subsample_path,"rt") as handle:
        for line in handle:
            representative_id,group = line.strip().split("\t")
            subsample_dict[representative_id] = group.split(",")
    
    adata_path = os.path.join(args.subsamples_dir,f"{label}.h5ad")
    adata = sc.read_h5ad(adata_path)

    cell_type_dict = {}
    for sample_id,cell_type in zip(adata.obs["soma_joinid"],adata.obs["cell_type"]):
        cell_type_dict[sample_id] = cell_type

    ct_int_dict = {}
    for i,ct in enumerate(sorted(set(cell_type_dict.values()))):
        ct_int_dict[ct] = i

    vertices_path = os.path.join(args.milk_dir,"output","vertices.csv.gz")
    edges_path = os.path.join(args.milk_dir,"output","edges.csv.gz")
    vertices_df = pd.read_csv(vertices_path,low_memory=False)
    edges_df = pd.read_csv(edges_path,low_memory=False)
    tree = construct_tree_object(vertices_df,edges_df)
    collapse_degenerate_branches(tree)

    for clade in tree.get_nonterminals():
        clade_size = clade.count_terminals()
        if clade_size == 1: continue
        clade_labels = [ct_int_dict[cell_type_dict[tip.representative_id]] for tip in clade.get_terminals()] 
        clade_entropy = compute_entropy(clade_labels)*clade_size
        subclade_entropy = 0
        for subclade in clade:
            subclade_size = subclade.count_terminals()
            subclade_labels = [ct_int_dict[cell_type_dict[tip.representative_id]] for tip in subclade.get_terminals()]
            subclade_entropy += compute_entropy(subclade_labels)*subclade_size

        results_dict["label"].append(label)
        results_dict["metadata_label"].append(args.metadata_label)
        results_dict["model"].append(model)
        results_dict["metric"].append(metric)
        results_dict["target_sample_size"].append(target_sample_size)
        results_dict["feature_label"].append(feature_label)
        results_dict["subsampling_approach"].append(subsampling_approach)
        results_dict["replicate"].append(replicate)
        results_dict["clade_size"].append(clade_size)
        results_dict["clade_entropy"].append(clade_entropy)
        results_dict["subclade_entropies"].append(subclade_entropy)

    results_df = pd.DataFrame(results_dict)
    results_df.to_csv(args.output_path,compression="gzip",index=False)

    print("Done!",flush=True)

if __name__ == "__main__":
    information_gain_analysis()
