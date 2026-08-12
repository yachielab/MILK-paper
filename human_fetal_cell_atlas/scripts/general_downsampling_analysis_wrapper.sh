#!/bin/bash

PROCESSED_DIR=/home/brett/work/FRACTAL2_development/development/biased_subsampling/demonstrations/workspace/human_fetal_cell_atlas/processed
DOWNSAMPLING_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/human_fetal_cell_atlas/downsampling/milk_global_threshold
ANALYSIS_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/human_fetal_cell_atlas/analysis/general_downsampling_analysis
for MILK_DIR in $DOWNSAMPLING_DIR/*.milk.out
do
    echo $MILK_DIR
    ORGAN=$( basename $MILK_DIR | cut -d "." -f 1 )
    METADATA_PATH=$PROCESSED_DIR/${ORGAN}.no_integration.complete.metadata.redo.csv.gz
    OUTPUT_PATH=$ANALYSIS_DIR/${ORGAN}.general_dowsampling_analysis.csv.gz
    if [ ! -f "$OUTPUT_PATH" ]
    then
        qsub general_downsampling_analysis.sh $MILK_DIR $METADATA_PATH $OUTPUT_PATH
    fi
done
