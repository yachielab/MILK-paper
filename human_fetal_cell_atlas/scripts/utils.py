import os
import gzip
import random
import re
import bz2
import json
import pickle

import scanpy as sc
import numpy as np
import pandas as pd
import random
import itertools

import seaborn as sns
import matplotlib.pyplot as plt
from glob import glob
from tqdm import tqdm
from Bio import Phylo
from Bio.Phylo.BaseTree import Tree,Clade
from collections import Counter, defaultdict
from scipy.stats import entropy
import scipy as sp
from scipy.spatial import distance
from thefuzz import process,fuzz

import collections

def get_path_to_root(tree, tip_name, root_clade):
    path = tree.get_path(tip_name)
    path.insert(0, root_clade) 
    return path

def prune_tree_to_keep(tree, nodes_to_keep):
    stack = [tree.root]
    
    while stack:
        current = stack.pop()
        new_clades = []
        for child in current.clades:
            if child in nodes_to_keep:
                new_clades.append(child)
                stack.append(child) 
        current.clades = new_clades

    return tree

def jaccard_index(a, b):
    a, b = set(a), set(b)
    return float(len(a.intersection(b)) / len(a.union(b)))