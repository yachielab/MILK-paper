import os
import numpy as np
import pandas as pd
from Bio.Phylo.BaseTree import Tree,Clade
from collections import deque,Counter
from argparse import ArgumentParser

def parse_arguments():
    parser = ArgumentParser(description="")
    parser.add_argument('-m','--milk-dir',type=str,required=True,help="")
    parser.add_argument('-a','--metadata-path',type=str,required=True,help="")
    parser.add_argument('-o','--output-path',type=str,required=True,help="")
    return parser.parse_args()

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
    """ For each (parent) node, provide list of (children) subnodes (top is root; bottom refers to leaves)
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

def general_downsampling_analysis():
    args = parse_arguments()

    organ = os.path.basename(args.milk_dir).split(".")[0]

    metadata_df = pd.read_csv(args.metadata_path,index_col=0)
    cell_type_dict = { cell_id:cell_type for cell_id,cell_type in zip(metadata_df.index,metadata_df["cell_type"]) }

    vertices_path = os.path.join(args.milk_dir,"output","vertices.csv.gz")
    edges_path = os.path.join(args.milk_dir,"output","edges.csv.gz")
    vertices_df = pd.read_csv(vertices_path,low_memory=False)
    edges_df = pd.read_csv(edges_path,low_memory=False)
    tree = construct_tree_object(vertices_df,edges_df)

    results_dict = {
        "organ":[],
        "iteration":[],
        "threshold":[],
        "representative_id":[],
        "group_size":[],
        "representative_cell_type":[],
        "dominant_cell_type":[],
        "representative_agreement":[],
        "dominant_agreement":[],
        "mean_distance_to_medoid":[],
        "mean_specificity_to_medoid":[]
    }

    for clade in tree.find_clades():
        results_dict["organ"].append(organ)
        results_dict["iteration"].append(clade.iteration)
        results_dict["threshold"].append(clade.threshold)
        results_dict["representative_id"].append(clade.representative_id)
        results_dict["group_size"].append(clade.group_size)

        representative_cell_type = cell_type_dict[clade.representative_id]
        results_dict["representative_cell_type"].append(representative_cell_type)

        cell_types = [cell_type_dict[tip.representative_id] for tip in clade.get_terminals()]
        cell_type_counter = Counter(cell_types)
        dominant_cell_type = cell_type_counter.most_common(1)[0][0]
        results_dict["dominant_cell_type"].append(dominant_cell_type)

        representative_agreement = np.mean([representative_cell_type == ct for ct in cell_types])
        results_dict["representative_agreement"].append(representative_agreement)

        dominant_agreement = np.mean([dominant_cell_type == ct for ct in cell_types])
        results_dict["dominant_agreement"].append(dominant_agreement)

        mean_distance = np.mean(clade.spread) if clade.spread else np.nan
        results_dict["mean_distance_to_medoid"].append(mean_distance)

        mean_specificity = np.mean(clade.specificity) if clade.specificity else np.nan
        results_dict["mean_specificity_to_medoid"].append(mean_specificity)

    results_df = pd.DataFrame(results_dict)
    results_df.to_csv(args.output_path,compression="gzip",index=False)

    print("Done!",flush=True)


if __name__ == "__main__":
    general_downsampling_analysis()