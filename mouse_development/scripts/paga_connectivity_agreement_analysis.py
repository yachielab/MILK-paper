import os
import random
import numpy as np
import pandas as pd
import scanpy as sc

from argparse import ArgumentParser
from collections import deque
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

    depth = 0
    root_node = instantiate_node(root_id,node_info_dict)
    queue = deque([(root_node,depth)])
    while queue:
        clade,depth = queue.popleft()
        clade.depth = 0
        subclades = []
        for sample_id in descendents_dict.get(clade.name,[]):
            subclade = instantiate_node(sample_id,node_info_dict)
            subclades.append(subclade)
            queue.append((subclade,depth+1))
        clade.clades = subclades

    return Tree(root_node)

def parse_arguments():
    parser = ArgumentParser(description="")
    parser.add_argument('-t','--tree-dir',type=str,required=True,help="")
    parser.add_argument('-p','--processed-dir',type=str,required=True,help="")
    parser.add_argument('-g','--group',type=str,default="author_cell_type",help="")
    parser.add_argument('-o','--output-path',type=str,required=True,help="")
    return parser.parse_args()

def paga_connectivity_agreement_analysis():
    args = parse_arguments()

    label = os.path.basename(os.path.dirname(args.tree_dir)).replace(".pcs.milk.out","")

    vertices_path = os.path.join(args.tree_dir,"vertices.csv.gz")
    edges_path    = os.path.join(args.tree_dir,"edges.csv.gz")
    vertices_df   = pd.read_csv(vertices_path)
    edges_df      = pd.read_csv(edges_path)
    tree = construct_tree_object(vertices_df,edges_df)

    # adata_path = os.path.join(args.processed_dir,f"{label}.processed.h5ad")
    adata_path = os.path.join(args.processed_dir,f"{label}.h5ad")

    adata = sc.read_h5ad(adata_path)
    print(adata.shape,flush=True)

    ############## For concatenated data ##################
    print(np.unique(adata.X[0].A),flush=True)
    sc.pp.normalize_total(adata)
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(adata,batch_key="donor_id")
    sc.tl.pca(adata,n_comps=100)
    sc.pp.neighbors(adata,metric="cosine",n_neighbors=50)
    adata = adata[:,adata.var["highly_variable"]].copy()
    ########################################################

    sc.tl.paga(adata,groups=args.group)
    connectivities = adata.uns["paga"]["connectivities"].toarray()

    cell_types = adata.obs[args.group].cat.categories
    n_cell_types = len(cell_types)
    index_map = { cell_type:i for i,cell_type in enumerate(cell_types) }

    cell_type_list = []
    cell_type_dict = {}
    for sample_id,cell_type in zip(adata.obs_names,adata.obs[args.group]):
        cell_type_dict[sample_id] = cell_type
        cell_type_list.append(cell_type)
    
    for clade in tree.find_clades():
        clade.cell_type = cell_type_dict[clade.representative_id]
    
    results_dict = {
        "representative_id":[],
        "depth":[],
        "iteration":[],
        "threshold":[],
        "weighted_connectivity_score":[],
        "n_cell_types":[],
        "clade_size":[],
        "is_shuffled":[]
    }

    """
    Interested in connectivity between different groups (i.e., annotated cell types);
    therefore, skip nodes that are uniformly of a single cell type or leaf nodes
    """
    for clade in tree.get_nonterminals():
        vec = np.zeros(n_cell_types)
        observed_cell_types = set()
        for tip in clade.get_terminals():
            vec[index_map[tip.cell_type]] += 1
            observed_cell_types.add(tip.cell_type)
        vec /= clade.group_size
        if len(observed_cell_types) == 1:
            continue
        
        score = 0
        for i in range(n_cell_types):
            for j in range(n_cell_types):
                score += vec[i]*connectivities[i,j]*vec[j]
            
        results_dict["representative_id"].append(clade.representative_id)
        results_dict["depth"].append(clade.depth)
        results_dict["iteration"].append(clade.iteration)
        results_dict["threshold"].append(clade.threshold)
        results_dict["weighted_connectivity_score"].append(score)
        results_dict["n_cell_types"].append(len(observed_cell_types))
        results_dict["clade_size"].append(clade.group_size)
        results_dict["is_shuffled"].append(0)

        # Shuffle control
        vec = np.zeros(n_cell_types)
        observed_cell_types = set()
        for cell_type in random.sample(cell_type_list,clade.group_size):
            vec[index_map[cell_type]] += 1
            observed_cell_types.add(cell_type)
        vec /= clade.group_size

        score = 0
        for i in range(n_cell_types):
            for j in range(n_cell_types):
                score += vec[i]*connectivities[i,j]*vec[j]
            
        results_dict["representative_id"].append(clade.representative_id)
        results_dict["depth"].append(clade.depth)
        results_dict["iteration"].append(clade.iteration)
        results_dict["threshold"].append(clade.threshold)
        results_dict["weighted_connectivity_score"].append(score)
        results_dict["n_cell_types"].append(len(observed_cell_types))
        results_dict["clade_size"].append(clade.group_size)
        results_dict["is_shuffled"].append(1)

    results_df = pd.DataFrame(results_dict)
    results_df.to_csv(args.output_path,compression="gzip",index=False)

    print("Done!",flush=True)

if __name__ == "__main__":
    paga_connectivity_agreement_analysis()
