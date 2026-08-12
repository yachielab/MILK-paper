import os
import pickle
import graph_tool.all as gt
import numpy as np
import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches

from argparse import ArgumentParser
from collections import deque
from Bio.Phylo.BaseTree import Tree,Clade


def parse_arguments():
    parser = ArgumentParser(description="")
    parser.add_argument('-m','--milk-dir',type=str,required=True,help="")
    parser.add_argument('-p','--processed-dir',type=str,required=True,help="")
    parser.add_argument('-T','--threads',type=int,default=1,help="")
    parser.add_argument('-w','--layout_C_param',type=int,default=1,help="")
    parser.add_argument('-o','--output-dir',type=str,required=True,help="")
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

def process_tree(tree,cell_type_dict):
    queue = deque([(tree.clade,0)])
    while queue:
        clade,depth = queue.pop()
        clade.depth = depth
        clade.cell_type = cell_type_dict[clade.representative_id]

        # Collapse degenerate branches (for MILK tree output)
        if not clade.is_terminal():
            if len(clade) == 1 and clade[0].representative_id == clade.representative_id:
                subclade = clade[0]
                while len(subclade) == 1 and subclade[0].representative_id == clade.representative_id:
                    subclade = subclade[0]
                clade.clades = [subclade]

        for subclade in clade:
            queue.append((subclade,depth+1))
    return

def construct_graph(t,color_dict):
    g = gt.Graph(directed=False)
    vertex_celltypes = g.new_vertex_property("string")
    vertex_colors = g.new_vertex_property("vector<float>")
    vertex_groupsizes = g.new_vertex_property("float")
    vertex_nodeorder = g.new_vertex_property("int")
    edge_widths = g.new_edge_property("int")

    # root
    v = g.add_vertex()
    root = v

    vertex_celltypes[root] = t.clade.cell_type
    vertex_colors[root] = color_dict[t.clade.cell_type]
    tree_size = t.clade.group_size
    vertex_groupsizes[root] = 1 # np.log1p(tree_size)
    vertex_nodeorder[root] = t.clade.iteration # t.clade.depth

    queue = deque([(v,t.clade)])
    while queue:
        v,clade = queue.pop()
        for subclade in clade:
            sub_v = g.add_vertex()
            e = g.add_edge(v,sub_v)

            vertex_celltypes[sub_v] = subclade.cell_type
            vertex_colors[sub_v] = color_dict[subclade.cell_type]
            vertex_groupsizes[sub_v] = subclade.group_size/tree_size # np.log1p(subclade.group_size) #  
            vertex_nodeorder[sub_v] = subclade.iteration # subclade.depth

            edge_widths[e] = max(1,np.log1p(subclade.group_size))
            queue.append((sub_v,subclade))

    g.vertex_properties["cell_type"] = vertex_celltypes
    g.vertex_properties["color"] = vertex_colors
    g.vertex_properties["group_size"] = vertex_groupsizes
    g.vertex_properties["node_order"] = vertex_nodeorder
    g.edge_properties["edge_width"] = edge_widths

    return g

def sfdp_graph_visualization():
    args = parse_arguments()
  
    gt.openmp_set_num_threads(args.threads)

    organ = os.path.basename(args.milk_dir).split(".")[0]
    print(organ,flush=True)

    vertices_path = os.path.join(args.milk_dir,"output","vertices.csv.gz")
    edges_path    = os.path.join(args.milk_dir,"output","edges.csv.gz")
    vertices_df   = pd.read_csv(vertices_path,low_memory=False)
    edges_df      = pd.read_csv(edges_path,low_memory=False)
    tree          = construct_tree_object(vertices_df,edges_df)

    metadata_path = os.path.join(args.processed_dir,f"{organ}.no_integration.complete.metadata.redo.csv.gz")
    metadata_df   = pd.read_csv(metadata_path,index_col=0,low_memory=False)
    metadata_df   = metadata_df[~metadata_df["cell_type"].isna()].copy()
    cell_type_dict = {}
    for sample_id,cell_type in zip(metadata_df.index,metadata_df["cell_type"]):
        cell_type_dict[sample_id] = cell_type
    cell_types = set(cell_type_dict.values())

    for clade in tree.find_clades():
        clade.cell_type = cell_type_dict[clade.representative_id]

    alpha = 0.5
    n_cell_types = len(cell_types)
    palette = sns.color_palette("Spectral",n_colors=n_cell_types)
    cell_type_color_dict = {cell_type:list(palette[i])+[alpha] for i,cell_type in enumerate(sorted(cell_types))}

    g = construct_graph(tree,cell_type_color_dict)
    pos = gt.sfdp_layout(g,C=args.layout_C_param)

    graph_path = os.path.join(args.output_dir,f"{organ}.C_{args.layout_C_param}.sfdp_graph.pickle")
    with open(graph_path,"wb") as handle:
        pickle.dump((cell_type_color_dict,g,pos),handle)


#     edge_col = (0.9,0.9,0.9,0.25) # light gray with alpha

#     fig, ax = plt.subplots(figsize=(16,16))

#     vertex_celltypes = g.vertex_properties["cell_type"]
#     vertex_colors = g.vertex_properties["color"]
#     vertex_groupsizes = g.vertex_properties["group_size"]
#     vertex_nodeorder = g.vertex_properties["node_order"]
#     edge_widths = g.edge_properties["edge_width"]

#     for edge in g.edges():
#         source = pos[edge.source()]
#         target = pos[edge.target()]
#         x_coord = (source[0],target[0])
#         y_coord = (source[1],target[1])
#         ax.plot(x_coord,y_coord,color=edge_col,linewidth=edge_widths[edge]/3,zorder=1)

    # # Draw pie chart nodes
    # for vertex in g.vertices():
    #     center = pos[vertex]
    #     radius = max(0.01,vertex_groupsizes[vertex]*args.weight)
    #     alpha = 0.75
    #     cell_type_col = vertex_celltypes[vertex]
    #     circle = plt.Circle(center,radius,color=cell_type_col,linewidth=0.01,zorder=2)
    #     ax.add_patch(circle)

    # # padding
    # pos_array = pos.get_2d_array(range(2))
    # max_radius = max(vertex_groupsizes[v]*args.weight for v in g.vertices())
    # padding = max_radius + 0.25
#     coordinates = []
#     group_sizes = []
#     colors      = []
#     for vertex in g.vertices():
#         coordinates.append(pos[vertex])
#         group_sizes.append(vertex_groupsizes[vertex])
#         colors.append(vertex_colors[vertex])
#     coordinates = np.array(coordinates)
#     group_sizes = np.log10(np.array(group_sizes)*1000)
#     colors      = np.array(colors)
#     min_group_size = np.min(group_sizes)
# #     if min_group_size < 0:
#         group_sizes = ((group_sizes+np.abs(np.min(group_sizes)))*args.weight)+0.5
#     else:
#         group_sizes = (group_sizes*args.weight)

#     ax.scatter(
#         coordinates[:,0],
#         coordinates[:,1],
#         s=group_sizes,
#         c=colors,
#         edgecolors="white",
#         linewidths=0.1,
#         alpha=0.75,
#         zorder=2
#     )

#     ax.axis('off')

#     # figs_dir = "/home/brett/work/RepresentativeSubsampling/milk_development/human_fetal_cell_atlas/figs/sfdp_graphs"
#     fig_path = os.path.join(args.output_dir,f"{organ}.weight_{args.weight}.sfdp_graph.png")
#     plt.savefig(fig_path,bbox_inches="tight",dpi=600,transparent=True)
#     print(fig_path,flush=True)

#     fig,ax = plt.subplots()
#     ax.axis('off')
#     legend_elements = [mpatches.Patch(color=col,label=cell_type) for cell_type,col in cell_type_color_dict.items()]
#     ax.legend(handles=legend_elements,loc='center',title='Cell type', title_fontsize=14,fontsize=12,frameon=True,fancybox=True)
#     legend_path = os.path.join(args.output_dir,f"{organ}.weight_{args.weight}.sfdp_graph.legend.png")
#     plt.savefig(legend_path,bbox_inches="tight",dpi=300,transparent=True)

    print("Done!", flush=True)

if __name__ == "__main__":
    sfdp_graph_visualization()
