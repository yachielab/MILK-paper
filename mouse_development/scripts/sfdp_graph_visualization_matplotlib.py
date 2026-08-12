import os
import pickle
import graph_tool.all as gt
import numpy as np
import pandas as pd
import scanpy as sc

from argparse import ArgumentParser
from collections import deque
from Bio.Phylo.BaseTree import Tree,Clade

def parse_arguments():
    parser = ArgumentParser(description="")
    parser.add_argument('-m','--milk-dir',type=str,required=True,help="")
    parser.add_argument('-a','--adata-path',type=str,required=True,help="")
    parser.add_argument('-T','--threads',type=int,default=1,help="")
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

def construct_graph(t):
    g = gt.Graph(directed=False)
    vertex_ids = g.new_vertex_property("string")
    vertex_development_stages = g.new_vertex_property("string")
    vertex_major_groups = g.new_vertex_property("string")
    vertex_celltypes = g.new_vertex_property("string")
    vertex_groupsizes = g.new_vertex_property("float")
    vertex_nodeorder = g.new_vertex_property("int")
    edge_widths = g.new_edge_property("int")

    v = g.add_vertex()
    root = v
    vertex_ids[root] = t.clade.name
    vertex_development_stages[root] = t.clade.development_stage
    vertex_major_groups[root] = t.clade.major_group
    vertex_celltypes[root] = t.clade.cell_type
    tree_size = t.clade.group_size
    vertex_groupsizes[root] = np.log10(tree_size)
    vertex_nodeorder[root] = t.clade.group_size

    queue = deque([(v,t.clade)])
    while queue:
        v,clade = queue.pop()
        for subclade in clade:
            sub_v = g.add_vertex()
            e = g.add_edge(v,sub_v)
            vertex_ids[sub_v] = subclade.name
            vertex_development_stages[sub_v] = subclade.development_stage
            vertex_major_groups[sub_v] = subclade.major_group
            vertex_celltypes[sub_v] = subclade.cell_type
            vertex_groupsizes[sub_v] = np.log10(subclade.group_size) 
            vertex_nodeorder[sub_v] = subclade.group_size
            edge_widths[e] = max(1,np.log1p(subclade.group_size))
            queue.append((sub_v,subclade))

    g.vertex_properties["clade_id"] = vertex_ids
    g.vertex_properties["development_stage"] = vertex_development_stages
    g.vertex_properties["major_group"] = vertex_major_groups
    g.vertex_properties["cell_type"] = vertex_celltypes
    g.vertex_properties["group_size"] = vertex_groupsizes
    g.vertex_properties["node_order"] = vertex_nodeorder
    g.edge_properties["edge_width"] = edge_widths

    return g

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

def sfdp_graph_visualization():
    args = parse_arguments()
  
    adata = sc.read_h5ad(args.adata_path)
    vertices_path = os.path.join(args.milk_dir,"output","vertices.csv.gz")
    edges_path = os.path.join(args.milk_dir,"output","edges.csv.gz")
    vertices_df = pd.read_csv(vertices_path,low_memory=False)
    edges_df = pd.read_csv(edges_path,low_memory=False)
    tree = construct_tree_object(vertices_df,edges_df)
    collapse_degenerate_branches(tree)

    gt.openmp_set_num_threads(args.threads)

    development_stage_dict = {}
    major_group_dict = {}
    cell_type_dict = {}
    for sample_id,development_stage,cell_type,major_group in zip(
            adata.obs_names,
            adata.obs["development_stage"],
            adata.obs["author_cell_type"],
            adata.obs["author_major_cell_cluster"]
        ):
        development_stage_dict[sample_id] = development_stage
        major_group_dict[sample_id] = major_group
        cell_type_dict[sample_id] = cell_type

    for clade in tree.find_clades():
        clade.cell_type = cell_type_dict[clade.representative_id]
        clade.development_stage = development_stage_dict[clade.representative_id]
        clade.major_group = major_group_dict[clade.representative_id]

    g = construct_graph(tree)
    pos = gt.sfdp_layout(g,C=100)
    feature_dictlist = [
        development_stage_dict,
        major_group_dict,
        cell_type_dict
    ]
    with open(args.output_path,"wb") as handle:
        pickle.dump((feature_dictlist,g,pos),handle)

    print("Done!", flush=True)

if __name__ == "__main__":
    sfdp_graph_visualization()
