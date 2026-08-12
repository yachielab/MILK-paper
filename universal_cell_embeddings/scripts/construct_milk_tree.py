import os
import gzip
import random
import re
import pickle
import ast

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
import collections
from collections import defaultdict, deque, Counter
import scipy as sp
from scipy.stats import pearsonr
import subprocess

import utils

edges_path='/home/brett/work/RepresentativeSubsampling/milk_development/universal_cell_embeddings/downsampling/uce.ima_sample.euclidean.milk.out/output/edges.csv.gz'
vertices_path='/home/brett/work/RepresentativeSubsampling/milk_development/universal_cell_embeddings/downsampling/uce.ima_sample.euclidean.milk.out/output/vertices.csv.gz'

vertices_df = pd.read_csv(vertices_path)
edges_df = pd.read_csv(edges_path)

tree = utils.construct_tree_object(vertices_df,edges_df)

Phylo.write(tree, "/home/chae/work/milk/universal_cell_embeddings/analysis/jaccard/milk_trees/uce.ima_sample.euclidean.milk.nwk", "newick")