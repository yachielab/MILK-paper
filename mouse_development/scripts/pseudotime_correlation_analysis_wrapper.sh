#!/bin/bash

DOWNSAMPLING_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/mouse_development/downsampling
OUT_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/mouse_development/analysis/pseudotime_correlation
for TREE_DIR in $DOWNSAMPLING_DIR/mouse_development.Theiler_stage_*.no_integration.milk.out/tree_representation
do
    LABEL=$( basename $( dirname $TREE_DIR ) | cut -d "." -f 1-2 )
    OUTPATH=$OUT_DIR/${LABEL}.pseudotime_correlation.csv.gz
    UMAP_PATH=$( echo $OUTPATH | sed 's/.csv.gz/.umap.csv.gz/g' )
    echo $OUTPATH
    echo $UMAP_PATH
    # if [ ! -f "$OUTPATH" ] || [ ! -f "$UMAP_PATH" ]
    # then
    #     qsub pseudotime_correlation_analysis.sh $TREE_DIR $OUTPATH
    # fi
    qsub pseudotime_correlation_analysis.sh $TREE_DIR $OUTPATH
done