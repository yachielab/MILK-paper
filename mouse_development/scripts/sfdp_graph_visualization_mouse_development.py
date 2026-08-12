import os
import graph_tool.all as gt
import numpy as np
import pandas as pd
import scanpy as sc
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
  
    label = os.path.basename(os.path.dirname(args.tree_dir)).replace(".out","")
    tree_path = os.path.join(args.tree_dir,f"{label}.tree.nwk")
    edges_path = os.path.join(args.tree_dir,f"{label}.edges.csv.gz")
    vertices_path = os.path.join(args.tree_dir,f"{label}.vertices.csv.gz")

    tree = Phylo.read(tree_path,format="newick")
    vertices_df = pd.read_csv(vertices_path,index_col=0)
    instantiate_tree(tree,vertices_df)
    idset = { tip.representative_id for tip in tree.get_terminals() }
    metadata_dict = {}
    pattern = os.path.join(args.processed_dir,"*.h5ad")
    for adata_path in sorted(glob(pattern)):
        adata = sc.read_h5ad(adata_path)
        adata = adata[adata.obs_names.isin(idset)]
        for sample_id,row in adata.obs.iterrows():
            metadata_dict[sample_id] = (row["donor_id"],row["development_stage"],row["cell_type"],row["sex"],row["author_cell_type"],row["author_major_cell_cluster"])

    developmental_stages = set()
    cell_types = set()
    author_cell_types = set()
    author_major_cell_clusters = set()
    max_depth = 0
    min_cladesize = np.inf
    for clade in tree.find_clades():
        donor_id,development_stage,cell_type,sex,author_cell_type,author_major_cell_cluster = metadata_dict[clade.representative_id]
        clade.donor_id = donor_id
        clade.development_stage = development_stage
        developmental_stages.add(clade.development_stage)
        clade.cell_type = cell_type
        cell_types.add(clade.cell_type)
        clade.sex = sex
        clade.author_cell_type = author_cell_type
        author_cell_types.add(clade.author_cell_type)
        clade.author_major_cell_cluster = author_major_cell_cluster
        author_major_cell_clusters.add(clade.author_major_cell_cluster)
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

    # classic_cyclic_hex = [
    #     '#1F83B4','#149BAA','#21A05F','#4AA236','#85AA3A',
    #     '#BCBD22','#F1BE46','#FFB228','#FF980E','#F67116',
    #     '#D63A3A','#CA4C88','#BF48AA','#A64EB2','#8460B2','#6F63BB'
    # ]
    classic_cyclic_rgb = [
        (31, 131, 180), (20, 155, 170), (33, 160, 95), (74, 162, 54), (133, 170, 58),
        (188, 189, 34), (241, 190, 70), (255, 178, 40), (255, 152, 14), (246, 113, 22),
        (214, 58, 58), (202, 76, 136), (191, 72, 170), (166, 78, 178), (132, 96, 178), (111, 99, 187)
    ]

    # Normalize RGB tuples to [0, 1]
    classic_cyclic_rgb = [(r/255, g/255, b/255) for r, g, b in classic_cyclic_rgb]

    colormap = cm.get_cmap("Spectral")  # Use continuous colormap
    developmental_stages_color_dict = {var:classic_cyclic_rgb[i] for i,var in enumerate(sorted(developmental_stages))}
    cell_types_color_dict = {var:colormap(i/(len(cell_types)-1)) for i,var in enumerate(sorted(cell_types))}
    author_cell_types_color_dict = {var:colormap(i/(len(author_cell_types)-1)) for i,var in enumerate(sorted(author_cell_types))}
    author_major_cell_clusters_color_dict = {var:colormap(i/(len(author_major_cell_clusters)-1)) for i,var in enumerate(sorted(author_major_cell_clusters))}

    g = gt.Graph(directed=False)

    vertex_developmental_stages = g.new_vertex_property("vector<float>")
    vertex_cell_types = g.new_vertex_property("vector<float>")
    vertex_author_cell_types = g.new_vertex_property("vector<float>")
    vertex_author_major_cell_clusters = g.new_vertex_property("vector<float>")
    vertex_groupsizes = g.new_vertex_property("float")
    vertex_nodeorder  = g.new_vertex_property("int")

    edge_widths = g.new_edge_property("int")

    vertex = g.add_vertex()
    vertex_developmental_stages[vertex] = developmental_stages_color_dict[tree.clade.development_stage]
    vertex_cell_types[vertex] = cell_types_color_dict[tree.clade.cell_type]
    vertex_author_cell_types[vertex] = author_cell_types_color_dict[tree.clade.author_cell_type]
    vertex_author_major_cell_clusters[vertex] = author_major_cell_clusters_color_dict[tree.clade.author_major_cell_cluster]
    vertex_groupsizes[vertex] = np.log1p(tree.count_terminals())*2
    vertex_nodeorder[vertex]  = tree.clade.depth

    stack = [(vertex,tree.clade)]
    while stack:
        vertex,clade = stack.pop()
        for subclade in clade:
    
            subvertex = g.add_vertex()
            edge = g.add_edge(vertex,subvertex)

            # vertex_groupsizes[subvertex] = max(0.5,np.log1p(subclade.count_terminals()))*2
            vertex_nodeorder[subvertex]  = subclade.depth

            if subclade.is_terminal():
                vertex_developmental_stages[subvertex] = developmental_stages_color_dict[subclade.development_stage]
                vertex_cell_types[subvertex] = cell_types_color_dict[subclade.cell_type]
                vertex_author_cell_types[subvertex] = author_cell_types_color_dict[subclade.author_cell_type]
                vertex_author_major_cell_clusters[subvertex] = author_major_cell_clusters_color_dict[subclade.author_major_cell_cluster]
                
            else:
                # Assign a default or transparent color (e.g., grey or white)
                vertex_developmental_stages[subvertex] = developmental_stages_color_dict[subclade.development_stage]+(0.5,)
                vertex_cell_types[subvertex] = cell_types_color_dict[subclade.cell_type]+(0.5,)
                vertex_author_cell_types[subvertex] = author_cell_types_color_dict[subclade.author_cell_type]+(0.5,)
                vertex_author_major_cell_clusters[subvertex] = author_major_cell_clusters_color_dict[subclade.author_major_cell_cluster]+(0.5,)
                
            vertex_groupsizes[subvertex] = np.log1p(subclade.count_terminals())*2
            edge_widths[edge] = max(1,np.log1p(subclade.count_terminals()))

            stack.append((subvertex,subclade))

    g.vertex_properties["developmental_stage"] = vertex_developmental_stages
    g.vertex_properties["cell_type"] = vertex_cell_types
    g.vertex_properties["author_cell_type"] = vertex_author_cell_types
    g.vertex_properties["author_major_cell_cluster"] = vertex_author_major_cell_clusters

    g.vertex_properties["group_size"] = vertex_groupsizes
    g.vertex_properties["node_order"] = vertex_nodeorder
    g.edge_properties["pen_width"]    = edge_widths

    pos = gt.sfdp_layout(g)

    # Developmental stage
    gt.graph_draw(
        g,
        pos=pos,
        vertex_fill_color=vertex_developmental_stages,
        vertex_color=[1,1,1,0.5],
        edge_color=[1,1,1,0.5],
        edge_pen_width=edge_widths,
        vertex_size=vertex_groupsizes,
        vorder=vertex_nodeorder,
        output=os.path.join(args.output_dir,f"{label}.developmental_stage.sfdp_layout.png"),
        output_size=(8000,8000),
        bg_color=None
    )

    fig,ax = plt.subplots(figsize=(5, 5))  # Adjust size as needed
    legend_patches = [mpatches.Patch(color=color,label=var) for var,color in developmental_stages_color_dict.items()]
    ax.legend(handles=legend_patches, loc="center", title="Developmental stage")
    ax.axis("off")  # Hide axes
    outpath = os.path.join(args.output_dir,f"{label}.developmental_stage.legend.png")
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
        output=os.path.join(args.output_dir,f"{label}.cell_type.sfdp_layout.png"),
        output_size=(8000,8000),
        bg_color=None
    )

    fig,ax = plt.subplots(figsize=(5, 5))  # Adjust size as needed
    legend_patches = [mpatches.Patch(color=color,label=var) for var,color in cell_types_color_dict.items()]
    ax.legend(handles=legend_patches, loc="center", title="Cell type")
    ax.axis("off")  # Hide axes
    outpath = os.path.join(args.output_dir,f"{label}.cell_type.legend.png")
    plt.savefig(outpath, format="png", transparent=True)
    # Author cell types
    gt.graph_draw(
        g,
        pos=pos,
        vertex_fill_color=vertex_author_cell_types,
        vertex_color=[1,1,1,0.5],
        edge_color=[1,1,1,0.5],
        edge_pen_width=edge_widths,
        vertex_size=vertex_groupsizes,
        vorder=vertex_nodeorder,
        output=os.path.join(args.output_dir,f"{label}.author_cell_type.sfdp_layout.png"),
        output_size=(8000,8000),
        bg_color=None
    )

    fig,ax = plt.subplots(figsize=(5, 5))  # Adjust size as needed
    legend_patches = [mpatches.Patch(color=color,label=var) for var,color in author_cell_types_color_dict.items()]
    ax.legend(handles=legend_patches, loc="center", title="Author cell type")
    ax.axis("off")  # Hide axes
    outpath = os.path.join(args.output_dir,f"{label}.author_cell_type.legend.png")
    plt.savefig(outpath, format="png", transparent=True)

    # Author major cell cluster
    gt.graph_draw(
        g,
        pos=pos,
        vertex_fill_color=vertex_author_major_cell_clusters,
        vertex_color=[1,1,1,0.5],
        edge_color=[1,1,1,0.5],
        edge_pen_width=edge_widths,
        vertex_size=vertex_groupsizes,
        vorder=vertex_nodeorder,
        output=os.path.join(args.output_dir,f"{label}.author_major_cell_cluster.sfdp_layout.png"),
        output_size=(8000,4000),
        bg_color=None
    )

    fig,ax = plt.subplots(figsize=(5, 5))  # Adjust size as needed
    legend_patches = [mpatches.Patch(color=color,label=var) for var,color in author_major_cell_clusters_color_dict.items()]
    ax.legend(handles=legend_patches, loc="center", title="Author major\ncell cluster")
    ax.axis("off")  # Hide axes
    outpath = os.path.join(args.output_dir,f"{label}.author_major_cell_cluster.legend.png")
    plt.savefig(outpath, format="png", transparent=True)

    print(args.output_dir,flush=True)
    print("Done!", flush=True)

if __name__ == "__main__":
    sfdp_graph_visualization()
