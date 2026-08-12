#!/bin/bash

DOWNSAMPLING_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/human_fetal_cell_atlas/work
for TREE_DIR in $DOWNSAMPLING_DIR/*.milk.out/tree_representation
do
    echo $TREE_DIR
    qsub sfdp_graph_visualization.sh $TREE_DIR
done