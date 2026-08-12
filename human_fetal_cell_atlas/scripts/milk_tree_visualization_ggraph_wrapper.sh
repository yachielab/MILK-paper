#!/bin/bash

FIGS_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/human_fetal_cell_atlas/figs/milk_tree_ggraph

DOWNSAMPLING_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/human_fetal_cell_atlas/downsampling/milk_global_threshold
for MILK_DIR in $DOWNSAMPLING_DIR/*.milk.out
do
    LABEL=$( basename -s ".milk.out" $MILK_DIR )
    OUTPUT_PATH=$FIGS_DIR/${LABEL}.milk_tree_ggraph.png
    if [ ! -f "$OUTPUT_PATH" ]
    then
        qsub milk_tree_visualization_ggraph.sh $MILK_DIR $OUTPUT_PATH
    fi
done