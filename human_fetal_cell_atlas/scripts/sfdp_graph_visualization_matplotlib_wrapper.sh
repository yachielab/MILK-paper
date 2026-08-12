#!/bin/bash

DOWNSAMPLING_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/human_fetal_cell_atlas/downsampling/milk_global_threshold
for MILK_DIR in $DOWNSAMPLING_DIR/Eye.milk.out
do
    for WEIGHT in 1 3 10 30 100
    do
        echo $TREE_DIR
        qsub sfdp_graph_visualization_matplotlib.sh $MILK_DIR $WEIGHT
    done
done