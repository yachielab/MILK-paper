import os
import gzip
import random
import re
import pickle

import scanpy as sc
import numpy as np
import pandas as pd
import random
import itertools

import seaborn as sns
import matplotlib.pyplot as plt
from matplotlib import gridspec
from glob import glob
from tqdm import tqdm
from Bio import Phylo
from Bio.Phylo.BaseTree import Tree,Clade
from collections import defaultdict, deque
from collections import Counter
import scipy.cluster.hierarchy as sch
from scipy.stats import entropy
import scipy as sp
from collections.abc import Iterable

from argparse import ArgumentParser
import collections
from mpl_toolkits.axes_grid1.inset_locator import inset_axes

import utils

def parse_arguments():
    parser = ArgumentParser(description="")
    parser.add_argument('-i','--input_path',type=str,required=True,help="")
    parser.add_argument('-a','--adata_path',type=str,required=True,help="")
    parser.add_argument('-t','--thresh',type=float,required=True,help="")
    parser.add_argument('-o','--output_dir',type=str,required=True,help="")

    return parser.parse_args()

def compute_entropy_by_cell_type():
    args = parse_arguments()

    input_path = args.input_path
    adata_path = args.adata_path
    thresh = args.thresh
    output_dir = args.output_dir

    vertices_path = os.path.join(input_path, f"vertices.csv.gz")
    edges_path = os.path.join(input_path, f"edges.csv.gz")
    label=os.path.basename(os.path.dirname(os.path.dirname(input_path))).replace('.out','')

    vertices_df = pd.read_csv(vertices_path)
    edges_df = pd.read_csv(edges_path, names=["source", "target"])
    tree = utils.construct_tree_object(vertices_df,edges_df)
    print(f'MILK tree generated.', flush=True)

    output_path = os.path.join(output_dir, label+f'.thresh_{thresh}.cell_type_entropy.csv.gz')
    print(f'output path: {output_path}', flush=True)

    clade_dict = utils.lookup_by_names(tree)

    adata = sc.read_h5ad(adata_path)
    print(f'adata read.', flush=True)

    cts = adata.obs.mapped_author_cell_type.unique()
    name_ct_dict = sc.get.obs_df(adata,keys=['mapped_author_cell_type']).to_dict()['mapped_author_cell_type']
    ct_counts = Counter(sc.get.obs_df(adata,keys=['mapped_author_cell_type'])['mapped_author_cell_type'])

    tips = {}
    for clade in tree.find_clades():
        clade_tips = [node.name for node in clade.get_terminals()]
        clade_cts = [name_ct_dict[x] for x in clade_tips if x in name_ct_dict.keys()]
        tips[clade.name]=Counter(clade_cts)
    print(f'clade-tip dictionary generated.', flush=True)

    mrca_dict={}
    tree_size = tree.count_terminals()

    for ct in cts:
        print(f'cell type: {ct}', flush=True)
        thresh_count = ct_counts[ct]*thresh
        mrca_name=tree.root.name
        mrca_size=tree_size
        
        for clade in tree.get_nonterminals():
            clade_size=clade.count_terminals()
            if clade_size>=thresh_count:
                if (tips[clade.name][ct]>=thresh_count) & (mrca_size > clade_size):
                    mrca_name=clade.name
                    mrca_size=clade_size

        mrca_dict[ct]=mrca_name
    
    mrca_df = pd.DataFrame.from_dict(mrca_dict, orient='index').reset_index().rename(columns={'index':'mapped_author_cell_type', 0:'mrca_clade_name'})
    mrca_df.to_csv(output_path, index=False, compression='gzip')

if __name__ == "__main__":
    compute_entropy_by_cell_type()