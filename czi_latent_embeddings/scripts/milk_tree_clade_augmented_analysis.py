import os
import bz2
import gzip
import pickle
import pandas as pd
from argparse import ArgumentParser

from collections import deque,defaultdict
from Bio.Phylo.BaseTree import Tree,Clade

def parse_arguments():
    parser = ArgumentParser(description="")
    parser.add_argument('-s','--subsample-path',type=str,required=True,help="")
    parser.add_argument('-M','--metadata-path',type=str,required=True,help="")
    parser.add_argument('-m','--milk-dir',type=str,required=True,help="")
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
        clade = queue.pop()
        if not clade.is_terminal():
            if len(clade) == 1:
                subclade = clade[0]
                while len(subclade) == 1:
                    subclade = subclade[0]
                clade.clades = [subclade]
        for subclade in clade:
            queue.append(subclade)
    return

def compute_clade_depths(tree):
    queue = deque([(tree.clade,0)])
    while queue:
        clade,depth = queue.pop()
        clade.depth = depth
        for subclade in clade:
            queue.append((subclade,depth+1))
    return

def load_subsample_dict(path):
    subsample_dict = {}
    with gzip.open(path,"rt") as handle:
        for line in handle:
            representative_id,group = line.strip().split("\t")
            subsample_dict[representative_id] = group.split(",")
    return subsample_dict


def milk_tree_clade_analysis():
    args = parse_arguments()

    subsample_dict = load_subsample_dict(args.subsample_path)

    # Note: these are mapping cell_type -> tissue*
    tissue_dict = {}
    tissue_general_dict = {}

    cell_type_dict = {}
    disease_dict = {}
    total_counts_dict = defaultdict(int)
    for metadata_df in pd.read_csv(args.metadata_path,index_col=None,low_memory=True,chunksize=1000000):
        for row in metadata_df.itertuples(index=False):
            cell_id = str(row.soma_joinid)
            cell_type_dict[cell_id] = row.cell_type
            disease_dict[cell_id] = row.disease
            total_counts_dict[f"{row.cell_type}|{row.disease}"] += 1
            tissue_dict[row.cell_type] = row.tissue
            tissue_general_dict[row.cell_type] = row.tissue_general

    vertices_path = os.path.join(args.milk_dir,"output","vertices.csv.gz")
    edges_path = os.path.join(args.milk_dir,"output","edges.csv.gz")
    vertices_df = pd.read_csv(vertices_path,low_memory=False)
    edges_df = pd.read_csv(edges_path,low_memory=False)
    tree = construct_tree_object(vertices_df,edges_df)
    collapse_degenerate_branches(tree)
    compute_clade_depths(tree)

    results_dict = {
        "clade_id":[],
        "representative_id":[],
        "threshold":[],
        "iteration":[],
        "clade_size":[],
        "cell_type":[],
        "cell_type_purity":[],
        "disease":[],
        "clade_count_healthy":[],
        "clade_count_disease":[],
        "total_count_healthy":[],
        "total_count_disease":[],
    }

    clades_dict = {}

    """
    Only need to consider internal nodes with at least 2 children
    """
    for clade in tree.get_nonterminals():
        if clade.group_size == 1: continue
        clades_dict[clade.name] = clade

        clade_counts_dict = {} # defaultdict(int)
        for tip in clade.get_terminals():
            cell_type = cell_type_dict[str(tip.representative_id)]
            disease = disease_dict[str(tip.representative_id)]
            if cell_type not in clade_counts_dict:
                clade_counts_dict[cell_type] = defaultdict(int)
            clade_counts_dict[cell_type][disease] += len(subsample_dict[str(tip.representative_id)])

        for cell_type,clade_diseases_dict in clade_counts_dict.items():
            total_count_healthy = total_counts_dict[f"{cell_type}|normal"]
            if total_count_healthy == 0: continue
            clade_count_healthy = clade_diseases_dict["normal"]
            cell_type_purity = sum(list(clade_diseases_dict.values()))/clade.group_size

            for disease,clade_count_disease in clade_diseases_dict.items():
                total_count_disease = total_counts_dict[f"{cell_type}|{disease}"]
                results_dict["clade_id"].append(clade.name)
                results_dict["representative_id"].append(clade.representative_id)
                results_dict["threshold"].append(clade.threshold)
                results_dict["iteration"].append(clade.iteration)
                results_dict["clade_size"].append(clade.group_size)
                results_dict["cell_type"].append(cell_type)
                results_dict["cell_type_purity"].append(cell_type_purity)
                results_dict["disease"].append(disease)
                results_dict["clade_count_healthy"].append(clade_count_healthy)
                results_dict["clade_count_disease"].append(clade_count_disease)
                results_dict["total_count_healthy"].append(total_count_healthy)
                results_dict["total_count_disease"].append(total_count_disease)

    results_df = pd.DataFrame(results_dict)
    results_df["prop_healthy"] = results_df["clade_count_healthy"]/results_df["total_count_healthy"]
    results_df["prop_disease"] = results_df["clade_count_disease"]/results_df["total_count_disease"]
    results_df["prop_clade"] = results_df["clade_size"]/tree.count_terminals()
    results_df["enrichment_healthy"] = results_df["prop_healthy"]/results_df["prop_clade"]
    results_df["enrichment_disease"] = results_df["prop_disease"]/results_df["prop_clade"]
    results_df["score"] = results_df["prop_healthy"]*results_df["prop_disease"]
    results_df["enrichment_score"] = results_df["enrichment_healthy"]*results_df["enrichment_disease"]
    results_df["tissue"] = [tissue_dict[cell_type] for cell_type in results_df["cell_type"]]
    results_df["tissue_general"] = [tissue_general_dict[cell_type] for cell_type in results_df["cell_type"]]
    
    results_df.to_csv(args.output_path,compression="gzip",index=False)

    pickle_path = args.output_path.replace(".augmented_clade_analysis.csv.gz",".augmented_auxillary_data.pbz2")
    with bz2.BZ2File(pickle_path,"wb") as handle:
        pickle.dump((tree,cell_type_dict,disease_dict,total_counts_dict),handle)

    print("Done!",flush=True)

if __name__ == "__main__":
    milk_tree_clade_analysis()
