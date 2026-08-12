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
    parser.add_argument('-p','--processed-dir',type=str,required=True,help="")
    parser.add_argument('-T','--threads',type=int,default=1,help="")
    parser.add_argument('-o','--output-dir',type=str,required=True,help="")
    return parser.parse_args()

def sfdp_graph_visualization():
    args = parse_arguments()
  
    gt.openmp_set_num_threads(args.threads)

    organ = os.path.basename(os.path.dirname(args.tree_dir)).split(".")[0]
    print(organ,flush=True)

    tree_path = os.path.join(args.tree_dir,f"{organ}.tree.nwk")
    edges_path = os.path.join(args.tree_dir,f"{organ}.edges.csv.gz")
    vertices_path = os.path.join(args.tree_dir,f"{organ}.vertices.csv.gz")

    tree = Phylo.read(tree_path,format="newick")
    vertices_df = pd.read_csv(vertices_path,index_col=0)
    instantiate_tree(tree,vertices_df)
    idset = { tip.representative_id for tip in tree.get_terminals() }

    adata_path = os.path.join(args.processed_dir,f"{organ}.no_integration.complete.redo.h5ad")
    adata = sc.read_h5ad(adata_path)
    adata = adata[adata.obs_names.isin(idset)].copy()

    metadata_dict = {}
    for sample_id,row in adata.obs.iterrows():
        metadata_dict[sample_id] = (row["Development_day"],row["Main_cluster_name"],row["Organ_cell_lineage"],row["Organ"])

    development_days = set()
    cell_types = set()
    cell_lineages = set()
    organs = set()

    max_depth = 0
    min_cladesize = np.inf
    for clade in tree.find_clades():
        development_day,cell_type,cell_lineage,organ = metadata_dict[clade.representative_id]

        clade.development_day = development_day
        development_days.add(clade.development_day)

        clade.cell_type = cell_type
        cell_types.add(clade.cell_type)

        clade.cell_lineage = cell_lineage
        cell_lineages.add(clade.cell_lineage)

        clade.organ = organ
        organs.add(clade.organ)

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

    n_days = len(development_days)
    n_cell_types = len(cell_types)
    n_lineages = len(cell_lineages)
    n_organs = len(organs)



    # For development days (continuous)
    colormap = cm.get_cmap("Spectral")
    development_day_color_dict = {
        var: colormap(i / (n_days - 1)) for i, var in enumerate(sorted(development_days))
    }

    # For cell types and lineages (discrete)
    cell_type_palette = sns.color_palette("Paired", n_colors=n_cell_types)
    cell_types_color_dict = {
        var: cell_type_palette[i] for i, var in enumerate(sorted(cell_types))
    }

    lineage_palette = sns.color_palette("Set2", n_colors=n_lineages)
    cell_lineages_color_dict = {
        var: lineage_palette[i] for i, var in enumerate(sorted(cell_lineages))
    }

    organ_palette = sns.color_palette("Spectral", n_colors=n_organs)
    organs_color_dict = {
        var: organ_palette[i] for i, var in enumerate(sorted(organs))
    }

    g = gt.Graph(directed=False)

    vertex_development_day = g.new_vertex_property("vector<float>")
    vertex_cell_types = g.new_vertex_property("vector<float>")
    vertex_cell_lineages = g.new_vertex_property("vector<float>")
    vertex_organs = g.new_vertex_property("vector<float>")
    vertex_groupsizes = g.new_vertex_property("float")
    vertex_nodeorder  = g.new_vertex_property("int")

    edge_widths = g.new_edge_property("int")

    vertex = g.add_vertex()
    vertex_development_day[vertex] = development_day_color_dict[tree.clade.development_day]
    vertex_cell_types[vertex] = cell_types_color_dict[tree.clade.cell_type]
    vertex_cell_lineages[vertex] = cell_lineages_color_dict[tree.clade.cell_lineage]
    vertex_organs[vertex] = organs_color_dict[tree.clade.organ]
    vertex_groupsizes[vertex] = np.log1p(tree.count_terminals())*2
    vertex_nodeorder[vertex]  = tree.clade.depth

    stack = [(vertex,tree.clade)]
    while stack:
        vertex,clade = stack.pop()
        for subclade in clade:

            subvertex = g.add_vertex()
            edge = g.add_edge(vertex,subvertex)

            vertex_nodeorder[subvertex]  = subclade.depth
            vertex_groupsizes[subvertex] = np.log1p(subclade.count_terminals())*2
            if subclade.is_terminal():
                vertex_development_day[subvertex] = development_day_color_dict[subclade.development_day]
                vertex_cell_types[subvertex] = cell_types_color_dict[subclade.cell_type]
                vertex_cell_lineages[subvertex] = cell_lineages_color_dict[subclade.cell_lineage]
                vertex_organs[subvertex] = organs_color_dict[subclade.organ]
            else:
                # Assign a default or transparent color (e.g., grey or white)
                vertex_development_day[subvertex] = development_day_color_dict[subclade.development_day]+(0.75,)
                vertex_cell_types[subvertex] = cell_types_color_dict[subclade.cell_type]+(0.75,)
                vertex_cell_lineages[subvertex] = cell_lineages_color_dict[subclade.cell_lineage]+(0.75,)
                vertex_organs[subvertex] = organs_color_dict[subclade.organ]+(0.75,)
            edge_widths[edge] = max(1,np.log1p(subclade.count_terminals()))

            stack.append((subvertex,subclade))

    g.vertex_properties["developmental_stage"] = vertex_development_day
    g.vertex_properties["cell_type"] = vertex_cell_types
    g.vertex_properties["cell_lineage"] = vertex_cell_lineages
    g.vertex_properties["organ"] = vertex_organs
    g.vertex_properties["group_size"] = vertex_groupsizes
    g.vertex_properties["node_order"] = vertex_nodeorder
    g.edge_properties["pen_width"]    = edge_widths

    pos = gt.sfdp_layout(g)

    # Developmental stage
    gt.graph_draw(
        g,
        pos=pos,
        vertex_fill_color=vertex_development_day,
        vertex_color=[1,1,1,0.5],
        edge_color=[1,1,1,0.5],
        edge_pen_width=edge_widths,
        vertex_size=vertex_groupsizes,
        vorder=vertex_nodeorder,
        output=os.path.join(args.output_dir,f"{organ}.developmental_stage.sfdp_layout.png"),
        output_size=(3000,3000),
        bg_color=None
    )

    fig,ax = plt.subplots(figsize=(5, 5))  # Adjust size as needed
    legend_patches = [mpatches.Patch(color=color,label=var) for var,color in development_day_color_dict.items()]
    ax.legend(handles=legend_patches, loc="center", title="Developmental stage")
    ax.axis("off")  # Hide axes
    outpath = os.path.join(args.output_dir,f"{organ}.developmental_stage.legend.png")
    plt.savefig(outpath, format="png", transparent=True)

    # Cell type
    gt.graph_draw(
        g,
        pos=pos,
        vertex_fill_color=vertex_cell_types,
        vertex_color=[1,1,1,0.5],
        edge_color=[1,1,1,0.5],
        edge_pen_width=edge_widths,
        vertex_size=vertex_groupsizes,
        vorder=vertex_nodeorder,
        output=os.path.join(args.output_dir,f"{organ}.cell_type.sfdp_layout.png"),
        output_size=(3000,3000),
        bg_color=None
    )

    fig,ax = plt.subplots(figsize=(5, 5))  # Adjust size as needed
    legend_patches = [mpatches.Patch(color=color,label=var) for var,color in cell_types_color_dict.items()]
    ax.legend(handles=legend_patches, loc="center", title="Cell type")
    ax.axis("off")  # Hide axes
    outpath = os.path.join(args.output_dir,f"{organ}.cell_type.legend.png")
    plt.savefig(outpath, format="png", transparent=True)

    # Author cell types
    gt.graph_draw(
        g,
        pos=pos,
        vertex_fill_color=vertex_cell_lineages,
        vertex_color=[1,1,1,0.5],
        edge_color=[1,1,1,0.5],
        edge_pen_width=edge_widths,
        vertex_size=vertex_groupsizes,
        vorder=vertex_nodeorder,
        output=os.path.join(args.output_dir,f"{organ}.cell_lineage.sfdp_layout.png"),
        output_size=(3000,3000),
        bg_color=None
    )

    fig,ax = plt.subplots(figsize=(5, 5))  # Adjust size as needed
    legend_patches = [mpatches.Patch(color=color,label=var) for var,color in cell_lineages_color_dict.items()]
    ax.legend(handles=legend_patches, loc="center", title="Author cell type")
    ax.axis("off")  # Hide axes
    outpath = os.path.join(args.output_dir,f"{organ}.cell_lineage.legend.png")
    plt.savefig(outpath, format="png", transparent=True)

    # organs
    gt.graph_draw(
        g,
        pos=pos,
        vertex_fill_color=vertex_organs,
        vertex_color=[1,1,1,0.5],
        edge_color=[1,1,1,0.5],
        edge_pen_width=edge_widths,
        vertex_size=vertex_groupsizes,
        vorder=vertex_nodeorder,
        output=os.path.join(args.output_dir,f"{organ}.organs.sfdp_layout.png"),
        output_size=(3000,3000),
        bg_color=None
    )

    fig,ax = plt.subplots(figsize=(5, 5))  # Adjust size as needed
    legend_patches = [mpatches.Patch(color=color,label=var) for var,color in organs_color_dict.items()]
    ax.legend(handles=legend_patches, loc="center", title="Author cell type")
    ax.axis("off")  # Hide axes
    outpath = os.path.join(args.output_dir,f"{organ}.organs.legend.png")
    plt.savefig(outpath, format="png", transparent=True)


    print(args.output_dir,flush=True)
    print("Done!", flush=True)

if __name__ == "__main__":
    sfdp_graph_visualization()
