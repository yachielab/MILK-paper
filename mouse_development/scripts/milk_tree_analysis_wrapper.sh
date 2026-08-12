#!/bin/bash

DOWNSAMPLING_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/mouse_development/downsampling/milk_trees_atlas
ANALYSIS_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/mouse_development/analysis/milk_tree_analysis
for MILK_DIR in $DOWNSAMPLING_DIR/*.pcs.milk.out
do
    LABEL=$( basename -s ".pcs.milk.out" $MILK_DIR )
    CELLTYPE_OUTPUT_PATH=$ANALYSIS_DIR/${LABEL}.clade_cell_type_compositions.csv.gz
    PURITY_OUTPUT_PATH=$ANALYSIS_DIR/${LABEL}.clade_purity_scores.csv.gz
    # if [ ! -f "$CELLTYPE_OUTPUT_PATH" ] && [ ! -f "$PURITY_OUTPUT_PATH" ]
    # then
    #     qsub milk_tree_analysis.sh $MILK_DIR $CELLTYPE_OUTPUT_PATH $PURITY_OUTPUT_PATH
    # fi
    qsub milk_tree_analysis.sh $MILK_DIR $CELLTYPE_OUTPUT_PATH $PURITY_OUTPUT_PATH
done