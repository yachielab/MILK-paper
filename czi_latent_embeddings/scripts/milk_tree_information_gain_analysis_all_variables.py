import os
import gzip
import random
import numpy as np
import pandas as pd
from glob import glob
from collections import deque
from scipy.stats import entropy
from argparse import ArgumentParser
from Bio.Phylo.BaseTree import Tree,Clade
from collections import defaultdict

def parse_arguments():
    parser = ArgumentParser(description="")
    parser.add_argument('-m','--milk-dir',type=str,required=True,help="")
    parser.add_argument('-M','--metadata-label',type=str,required=True,help="")
    parser.add_argument('-s','--subsample-path',type=str,required=True,help="")
    parser.add_argument('-c','--cell-ontology-path',type=str,required=True,help="")
    parser.add_argument('-t','--tissue-ontology-path',type=str,required=True,help="")
    parser.add_argument('-o','--output-path',type=str,required=True,help="")
    return parser.parse_args()

def instantiate_node(node_id,info_dict):
    node = Clade(name=node_id)
    node_dict = info_dict[node_id]
    node.representative_id = str(node_dict["representative_id"])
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


def load_subsample_dict(path):
    subsample_dict = {}
    with gzip.open(path,"rt") as handle:
        for line in handle:
            representative_id,group = line.strip().split("\t")
            subsample_dict[representative_id] = group.split(",")
    return subsample_dict

def milk_tree_information_gain_analysis():
    args = parse_arguments()

    cell_ontology_df = pd.read_csv(args.cell_ontology_path)
    tissue_ontology_df = pd.read_csv(args.tissue_ontology_path)

    cell_class_dict = {}
    cell_subclass_dict = {}
    for row in cell_ontology_df.itertuples(index=False):
        cell_class_dict[row.cell_type] = row.cell_class if str(row.cell_class) != "nan" else ""
        cell_subclass_dict[row.cell_type] = row.cell_subclass if str(row.cell_subclass) != "nan" else ""

    system_dict = {}
    organ_dict  = {}
    for row in tissue_ontology_df.itertuples(index=False):
        system_dict[row.tissue_general] = row.system if str(row.system) != "nan" else ""
        organ_dict[row.tissue_general] = row.organ if str(row.organ) != "nan" else ""

    random.seed(21)

    results_dict = {
        "model":[],
        "metric":[],
        "target_sample_size":[],
        "feature_label":[],
        "subsampling_approach":[],
        "replicate":[],
        "clade_size":[],
        "augmented_clade_size":[],
        "metadata_label":[],
        "clade_entropy":[],
        "subclade_entropies":[],
        "augmented_clade_entropy":[],
        "augmented_subclade_entropies":[],
        "shuffled_clade_entropy":[],
        "shuffled_subclade_entropies":[],
        "shuffled_augmented_clade_entropy":[],
        "shuffled_augmented_subclade_entropies":[],
    }

    label = os.path.basename(args.milk_dir).replace(".milk.out","")

    info = label.replace("czi.version_20240701.","").split(".")
    model = info[0].split("_")[1]
    metric = info[1]
    target_sample_size = int(info[2].split("_")[1])
    feature_label = info[3]
    subsampling_approach = info[4]
    replicate = int(info[5].split("_")[1])

    subsample_dict = load_subsample_dict(args.subsample_path)

    metadata_dict = defaultdict(dict)
    # soma_joinid,cell_type,development_stage,disease,tissue,tissue_general,tissue_cell_type,cell_type_disease,tissue_disease,tissue_general_disease
    # for metadata_df in pd.read_csv(args.metadata_path,index_col=None,low_memory=True,chunksize=1000000):
    #     for row in metadata_df.itertuples(index=False):
    #         cell_id = str(row.soma_joinid)

    #         metadata_dict["cell_type"][cell_id] = row.cell_type
    #         metadata_dict["development_stage"][cell_id] = row.development_stage
    #         metadata_dict["disease"][cell_id] = row.disease
    #         metadata_dict["tissue"][cell_id] = row.tissue
    #         metadata_dict["tissue_general"][cell_id] = row.tissue_general
    #         metadata_dict["cell_class"][cell_id] = cell_class_dict.get(row.cell_type,"")
    #         metadata_dict["cell_subclass"][cell_id] = cell_subclass_dict.get(row.cell_type,"")
    #         metadata_dict["organ"][cell_id] = organ_dict.get(row.tissue_general,"")
    #         metadata_dict["system"][cell_id] = system_dict.get(row.tissue_general,"")

    data_path = "/home/brett/work/FRACTAL2_development/development/biased_subsampling/demonstrations/datasets/czi_datasets/h5ads_integrated_embeddings"
    pattern = os.path.join(data_path,"*.metadata.csv.gz")
    pathlist = sorted(glob(pattern))
    for path in pathlist:
        df = pd.read_csv(path,low_memory=False)
        for row in df.itertuples(index=False):
            cell_id = str(row.soma_joinid)
            metadata_dict["dataset_id"][cell_id] = str(row.dataset_id)
            metadata_dict["donor_id"][cell_id] = str(row.donor_id)
            metadata_dict["assay"][cell_id] = str(row.assay)
            metadata_dict["suspension_type"][cell_id] = str(row.suspension_type)
            metadata_dict["cell_type"][cell_id] = str(row.cell_type)
            metadata_dict["development_stage"][cell_id] = str(row.development_stage)
            metadata_dict["disease"][cell_id] = str(row.disease)
            metadata_dict["tissue"][cell_id] = str(row.tissue)
            metadata_dict["tissue_general"][cell_id] = str(row.tissue_general)
            metadata_dict["cell_class"][cell_id] = cell_class_dict.get(row.cell_type,"")
            metadata_dict["cell_subclass"][cell_id] = cell_subclass_dict.get(row.cell_type,"")
            metadata_dict["organ"][cell_id] = organ_dict.get(row.tissue_general,"")
            metadata_dict["system"][cell_id] = system_dict.get(row.tissue_general,"")


    shuffled_metadata_dict = defaultdict(dict)
    for metadata_label_,id_map in metadata_dict.items():
        shuffled_labels = list(id_map.values())
        random.shuffle(shuffled_labels)
        shuffled_metadata_dict[metadata_label_] = { cell_id:label for cell_id,label in zip(id_map.keys(),shuffled_labels) }

    vertices_path = os.path.join(args.milk_dir,"output","vertices.csv.gz")
    edges_path = os.path.join(args.milk_dir,"output","edges.csv.gz")
    vertices_df = pd.read_csv(vertices_path,low_memory=False)
    edges_df = pd.read_csv(edges_path,low_memory=False)
    tree = construct_tree_object(vertices_df,edges_df)
    collapse_degenerate_branches(tree)

    id_map = metadata_dict[args.metadata_label]
    shuffled_id_map = shuffled_metadata_dict[args.metadata_label]

    int_map = {}
    for i,label_ in enumerate(sorted(set(id_map.values()))):
        int_map[label_] = i
        
    for clade in tree.find_clades():
        clade_labels = []
        augmented_clade_labels = []
        shuffled_clade_labels = []
        augmented_shuffled_clade_labels = []
        for tip in clade.get_terminals():
            clade_labels.append(int_map[id_map[tip.representative_id]])
            shuffled_clade_labels.append(int_map[shuffled_id_map[tip.representative_id]])
            group = subsample_dict[tip.representative_id]
            for sample_id in group:
                augmented_clade_labels.append(int_map[id_map[sample_id]])
                augmented_shuffled_clade_labels.append(int_map[shuffled_id_map[sample_id]])

        clade.entropy = compute_entropy(clade_labels)
        clade.shuffled_entropy = compute_entropy(shuffled_clade_labels)
        clade.augmented_entropy = compute_entropy(augmented_clade_labels)
        clade.augmented_shuffled_entropy = compute_entropy(augmented_shuffled_clade_labels)

        clade.size = len(clade_labels)
        clade.augmented_size = len(augmented_clade_labels)

    for clade in tree.get_nonterminals():
        if clade.size == 1: continue

        results_dict["model"].append(model)
        results_dict["metric"].append(metric)
        results_dict["target_sample_size"].append(target_sample_size)
        results_dict["feature_label"].append(feature_label)
        results_dict["subsampling_approach"].append(subsampling_approach)
        results_dict["replicate"].append(replicate)

        subclade_entropies = 0
        augmented_subclade_entropies = 0
        shuffled_subclade_entropies = 0
        shuffled_augmented_subclade_entropies = 0
        for subclade in clade:
            subclade_entropies += subclade.entropy*(subclade.size/clade.size)
            augmented_subclade_entropies += subclade.augmented_entropy*(subclade.augmented_size/clade.augmented_size)
            shuffled_subclade_entropies += subclade.shuffled_entropy*(subclade.size/clade.size)
            shuffled_augmented_subclade_entropies += subclade.augmented_shuffled_entropy*(subclade.augmented_size/clade.augmented_size)

        results_dict["clade_size"].append(clade.size)
        results_dict["augmented_clade_size"].append(clade.augmented_size)

        results_dict["metadata_label"].append(args.metadata_label)

        results_dict["clade_entropy"].append(clade.entropy)
        results_dict["subclade_entropies"].append(subclade_entropies)

        results_dict["augmented_clade_entropy"].append(clade.augmented_entropy)
        results_dict["augmented_subclade_entropies"].append(augmented_subclade_entropies)

        results_dict["shuffled_clade_entropy"].append(clade.shuffled_entropy)
        results_dict["shuffled_subclade_entropies"].append(shuffled_subclade_entropies)

        results_dict["shuffled_augmented_clade_entropy"].append(clade.augmented_shuffled_entropy)
        results_dict["shuffled_augmented_subclade_entropies"].append(shuffled_augmented_subclade_entropies)


    # for clade in tree.get_nonterminals():
    #     clade_size = clade.count_terminals()
    #     if clade_size == 1: continue

    #     results_dict["model"].append(model)
    #     results_dict["metric"].append(metric)
    #     results_dict["target_sample_size"].append(target_sample_size)
    #     results_dict["feature_label"].append(feature_label)
    #     results_dict["subsampling_approach"].append(subsampling_approach)
    #     results_dict["replicate"].append(replicate)

    #     clade_labels = []
    #     augmented_clade_labels = []
    #     shuffled_clade_labels = []
    #     augmented_shuffled_clade_labels = []
    #     for tip in clade.get_terminals():
    #         clade_labels.append(int_map[id_map[tip.representative_id]])
    #         shuffled_clade_labels.append(int_map[shuffled_id_map[tip.representative_id]])
    #         group = subsample_dict[tip.representative_id]
    #         for sample_id in group:
    #             augmented_clade_labels.append(int_map[id_map[sample_id]])
    #             augmented_shuffled_clade_labels.append(int_map[shuffled_id_map[sample_id]])

    #     subclade_entropies = 0
    #     augmented_subclade_entropies = 0
    #     shuffled_subclade_entropies = 0
    #     shuffled_augmented_subclade_entropies = 0
    #     for subclade in clade:
    #         subclade_labels = []
    #         augmented_subclade_labels = []
    #         shuffled_subclade_labels = []
    #         augmented_shuffled_subclade_labels = []
    #         for tip in subclade.get_terminals():
    #             subclade_labels.append(int_map[id_map[tip.representative_id]])
    #             shuffled_subclade_labels.append(int_map[shuffled_id_map[tip.representative_id]])
    #             group = subsample_dict[tip.representative_id]
    #             for sample_id in group:
    #                 augmented_subclade_labels.append(int_map[id_map[sample_id]])
    #                 augmented_shuffled_subclade_labels.append(int_map[shuffled_id_map[sample_id]])
    #         subclade_entropies += compute_entropy(subclade_labels)*(len(subclade_labels)/len(clade_labels))
    #         augmented_subclade_entropies += compute_entropy(augmented_subclade_labels)*(len(augmented_subclade_labels)/len(augmented_clade_labels))
    #         shuffled_subclade_entropies += compute_entropy(shuffled_subclade_labels)*(len(shuffled_subclade_labels)/len(shuffled_clade_labels))
    #         shuffled_augmented_subclade_entropies += compute_entropy(augmented_shuffled_subclade_labels)*(len(augmented_shuffled_subclade_labels)/len(augmented_shuffled_clade_labels))

    #     results_dict["clade_size"].append(len(clade_labels))
    #     results_dict["augmented_clade_size"].append(len(augmented_clade_labels))

    #     results_dict["metadata_label"].append(args.metadata_label)

    #     results_dict["clade_entropy"].append(compute_entropy(clade_labels))
    #     results_dict["subclade_entropies"].append(subclade_entropies)

    #     results_dict["augmented_clade_entropy"].append(compute_entropy(augmented_clade_labels))
    #     results_dict["augmented_subclade_entropies"].append(augmented_subclade_entropies)

    #     results_dict["shuffled_clade_entropy"].append(compute_entropy(shuffled_clade_labels))
    #     results_dict["shuffled_subclade_entropies"].append(shuffled_subclade_entropies)

    #     results_dict["shuffled_augmented_clade_entropy"].append(compute_entropy(augmented_shuffled_clade_labels))
    #     results_dict["shuffled_augmented_subclade_entropies"].append(shuffled_augmented_subclade_entropies)

    # for metadata_label,id_map in metadata_dict.items():
    #     shuffled_id_map = shuffled_metadata_dict[metadata_label]
  
    #     int_map = {}
    #     for i,label in enumerate(sorted(set(id_map.values()))):
    #         int_map[label] = i

    #     for clade in tree.get_nonterminals():
    #         clade_size = clade.count_terminals()
    #         if clade_size == 1: continue

    #         results_dict["model"].append(model)
    #         results_dict["metric"].append(metric)
    #         results_dict["target_sample_size"].append(target_sample_size)
    #         results_dict["feature_label"].append(feature_label)
    #         results_dict["subsampling_approach"].append(subsampling_approach)
    #         results_dict["replicate"].append(replicate)

    #         clade_labels = []
    #         augmented_clade_labels = []
    #         shuffled_clade_labels = []
    #         augmented_shuffled_clade_labels = []
    #         for tip in clade.get_terminals():
    #             clade_labels.append(int_map[id_map[tip.representative_id]])
    #             shuffled_clade_labels.append(int_map[shuffled_id_map[tip.representative_id]])
    #             group = subsample_dict[tip.representative_id]
    #             for sample_id in group:
    #                 augmented_clade_labels.append(int_map[id_map[sample_id]])
    #                 augmented_shuffled_clade_labels.append(int_map[shuffled_id_map[sample_id]])

    #         subclade_entropies = 0
    #         augmented_subclade_entropies = 0
    #         shuffled_subclade_entropies = 0
    #         shuffled_augmented_subclade_entropies = 0
    #         for subclade in clade:
    #             subclade_labels = []
    #             augmented_subclade_labels = []
    #             shuffled_subclade_labels = []
    #             augmented_shuffled_subclade_labels = []
    #             for tip in subclade.get_terminals():
    #                 subclade_labels.append(int_map[id_map[tip.representative_id]])
    #                 shuffled_subclade_labels.append(int_map[shuffled_id_map[tip.representative_id]])
    #                 group = subsample_dict[tip.representative_id]
    #                 for sample_id in group:
    #                     augmented_subclade_labels.append(int_map[id_map[sample_id]])
    #                     augmented_shuffled_subclade_labels.append(int_map[shuffled_id_map[sample_id]])
    #             subclade_entropies += compute_entropy(subclade_labels)*(len(subclade_labels)/len(clade_labels))
    #             augmented_subclade_entropies += compute_entropy(augmented_subclade_labels)*(len(augmented_subclade_labels)/len(augmented_clade_labels))
    #             shuffled_subclade_entropies += compute_entropy(shuffled_subclade_labels)*(len(shuffled_subclade_labels)/len(shuffled_clade_labels))
    #             shuffled_augmented_subclade_entropies += compute_entropy(augmented_shuffled_subclade_labels)*(len(augmented_shuffled_subclade_labels)/len(augmented_shuffled_clade_labels))

    #         results_dict["clade_size"].append(len(clade_labels))
    #         results_dict["augmented_clade_size"].append(len(augmented_clade_labels))

    #         results_dict["metadata_label"].append(metadata_label)

    #         results_dict["clade_entropy"].append(compute_entropy(clade_labels))
    #         results_dict["subclade_entropies"].append(subclade_entropies)

    #         results_dict["augmented_clade_entropy"].append(compute_entropy(augmented_clade_labels))
    #         results_dict["augmented_subclade_entropies"].append(augmented_subclade_entropies)

    #         results_dict["shuffled_clade_entropy"].append(compute_entropy(shuffled_clade_labels))
    #         results_dict["shuffled_subclade_entropies"].append(shuffled_subclade_entropies)

    #         results_dict["shuffled_augmented_clade_entropy"].append(compute_entropy(augmented_shuffled_clade_labels))
    #         results_dict["shuffled_augmented_subclade_entropies"].append(shuffled_augmented_subclade_entropies)


    results_df = pd.DataFrame(results_dict)
    results_df.to_csv(args.output_path,compression="gzip",index=False)


    print("Done!", flush=True)

if __name__ == "__main__":
    milk_tree_information_gain_analysis()
