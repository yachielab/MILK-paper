#!/bin/bash

DOWNSAMPLING_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/mouse_development/downsampling
OUT_DIR=/home/chae/work/milk/mouse_development/analysis/pseudotime

for INPUT_DIR in $DOWNSAMPLING_DIR/mouse_development.Theiler_stage_*.no_integration.milk.out/output
do
    LABEL=$( basename $( dirname $INPUT_DIR ) | cut -d "." -f 1-2 )
    FOLDER=$( basename $( dirname $INPUT_DIR ) | cut -d "." -f 2 )
    OUTPATH=$OUT_DIR/${FOLDER}/${LABEL}.pseudotime_correlation.csv.gz
    # UMAP_PATH=$( echo $OUTPATH | sed 's/.csv.gz/.umap.csv.gz/g' )
    # echo $OUTPATH
    # echo $UMAP_PATH
    # if [ ! -f "$OUTPATH" ] || [ ! -f "$UMAP_PATH" ]
    # then
    #     qsub pseudotme_correlation_analysis.sh $TREE_DIR $OUTPATH
    # fi
    qsub partitioned_pseudotime_correlation_analysis.sh $INPUT_DIR $OUTPATH
done
