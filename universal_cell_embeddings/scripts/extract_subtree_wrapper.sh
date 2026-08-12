#!/bin/bash
. ~/.bashrc
. ~/.bash_profile
. ~/.bashrc.intr

level='cell_type'

IDS_DIR="/home/chae/work/milk/universal_cell_embeddings/analysis/jaccard/milk_subtrees/${level}/ids/"
TREE_PATH="/home/chae/work/milk/universal_cell_embeddings/analysis/jaccard/milk_trees/uce.ima_sample.euclidean.milk.nwk"
OUTPUT_DIR="/home/chae/work/milk/universal_cell_embeddings/analysis/jaccard/milk_subtrees/${level}/"

for IDS_PATH in $IDS_DIR/*.ids.txt.gz
do
    qsub extract_subtree.sh $IDS_PATH $TREE_PATH $OUTPUT_DIR
done
