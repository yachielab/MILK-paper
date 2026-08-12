import os
import graph_tool.all as gt
import numpy as np
import pandas as pd
import scanpy as sc
import seaborn as sns
import matplotlib.cm as cm
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches

from Bio import Phylo
from glob import glob
from argparse import ArgumentParser

def instantiate_tree(tree,vertices_df):
    treedepths = tree.depths(unit_branch_lengths=True)
    for clade in tree.find_clades():
        row = vertices_df.loc[clade.name]
        clade.representative_id = row.representative_id
        clade.group_size = row.group_size
        # assert clade.group_size == clade.count_terminals()
        clade.iteration = row.iteration
        clade.depth = treedepths[clade]
        clade.threshold = row.threshold
        clade.spread = row.spread
        clade.specificity = row.specificity
        clade.resolution = row.resolution
    return


def parse_arguments():
    parser = ArgumentParser(description="")
    parser.add_argument('-t','--tree-dir',type=str,required=True,help="")
    parser.add_argument('-a','--adata-path',type=str,required=True,help="")
    parser.add_argument('-T','--threads',type=int,default=1,help="")
    parser.add_argument('-o','--output-path',type=str,required=True,help="")
    return parser.parse_args()

def sfdp_graph_visualization():
    args = parse_arguments()
  
    gt.openmp_set_num_threads(args.threads)

    organ = os.path.basename(os.path.dirname(args.tree_dir)).split(".")[0]
    print(organ,flush=True)

    tree_path = os.path.join(args.tree_dir,"tree.nwk")
    edges_path = os.path.join(args.tree_dir,"edges.csv.gz")
    vertices_path = os.path.join(args.tree_dir,"vertices.csv.gz")

    tree = Phylo.read(tree_path,format="newick")
    vertices_df = pd.read_csv(vertices_path,index_col=0)
    instantiate_tree(tree,vertices_df)
    idset = { tip.representative_id for tip in tree.get_terminals() }

    adata = sc.read_h5ad(args.adata_path)

    metadata_dict = {}
    for sample_id,row in adata.obs.iterrows():
        metadata_dict[sample_id] = row["disease"]

    diseases = set()

    max_depth = 0
    min_cladesize = np.inf
    for clade in tree.find_clades():
        clade.disease = metadata_dict[clade.representative_id]
        diseases.add(clade.disease)
        if np.abs(clade.depth) > max_depth:
            max_depth = np.abs(clade.depth)
        if clade.count_terminals() < min_cladesize:
            min_cladesize = clade.count_terminals()

    stack = [tree.clade]
    while stack:
        clade = stack.pop(0)
        if len(clade) == 1 and clade.representative_id == clade[0].representative_id:
            subclade = clade[0]
            while len(subclade) == 1 and subclade.representative_id == subclade[0].representative_id:
                subclade = subclade[0]
            clade.clades = [subclade]
            stack.append(subclade)
        else:
            stack.extend(clade.clades)

    """
    This information will be used to control the order in which vertices are plotted.
    Later recursions (more towards root of tree) will be plotted towards the front.
    """
    stack = [(tree.clade,0)]
    while stack:
        clade,depth = stack.pop()
        clade.depth = depth
        for subclade in clade:
            stack.append((subclade,depth-1))

    n_diseases = len(diseases)

    color_palette = sns.color_palette("Paired", n_colors=n_diseases)
    color_dict = {}
    for i,disease in enumerate(sorted(diseases)):
        if disease == "normal":
            color_dict[disease] = (0.5,0.5,0.5,0.5)
        else:
            color_dict[disease] = color_palette[i]

    g = gt.Graph(directed=False)

    vertex_diseases = g.new_vertex_property("vector<float>")
    vertex_groupsizes = g.new_vertex_property("float")
    vertex_nodeorder  = g.new_vertex_property("int")

    edge_widths = g.new_edge_property("int")

    vertex = g.add_vertex()
    vertex_diseases[vertex] = color_dict[tree.clade.disease]
    vertex_groupsizes[vertex] = np.log1p(tree.count_terminals())*2
    vertex_nodeorder[vertex]  = tree.clade.depth

    stack = [(vertex,tree.clade)]
    while stack:
        vertex,clade = stack.pop()
        for subclade in clade:

            subvertex = g.add_vertex()
            edge = g.add_edge(vertex,subvertex)

            vertex_diseases[subvertex]   = color_dict[subclade.disease]
            vertex_nodeorder[subvertex]  = subclade.depth
            vertex_groupsizes[subvertex] = np.log1p(subclade.count_terminals())*2

            edge_widths[edge] = max(1,np.log1p(subclade.count_terminals()))

            stack.append((subvertex,subclade))

    g.vertex_properties["disease"]    = vertex_diseases
    g.vertex_properties["group_size"] = vertex_groupsizes
    g.vertex_properties["node_order"] = vertex_nodeorder
    g.edge_properties["pen_width"]    = edge_widths

    pos = gt.sfdp_layout(g)

    # Developmental stage
    gt.graph_draw(
        g,
        pos=pos,
        vertex_fill_color=vertex_diseases,
        vertex_color=[0.5,0.5,0.5,0.5],
        edge_color=[0.5,0.5,0.5,0.5],
        edge_pen_width=edge_widths,
        vertex_size=vertex_groupsizes,
        vorder=vertex_nodeorder,
        output=args.output_path,
        output_size=(8000,8000),
        bg_color=None
    )

    fig,ax = plt.subplots(figsize=(10,10))  # Adjust size as needed
    legend_patches = [mpatches.Patch(color=color,label=var) for var,color in color_dict.items()]
    ax.legend(
        handles=legend_patches,
        loc="center",
        title="Disease",
        ncol=5,  # Number of columns in legend
        frameon=False  # Optional: removes box around legend
    )
    ax.axis("off")  # Hide axes
    legend_path = args.output_path.replace(".png",".legend.png")
    plt.savefig(legend_path, format="png", transparent=True)

if __name__ == "__main__":
    sfdp_graph_visualization()
