#!/bin/bash

INPUT_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/human_fetal_cell_atlas/analysis/regulon_activity_scores_update
OUTPUT_DIR=$INPUT_DIR/compiled_results
for COMPLETE_PATH in $INPUT_DIR/*.complete_dataset.regulon_scores.csv.gz
do
    echo $COMPLETE_PATH
    ORGAN=$( basename $COMPLETE_PATH | cut -d "." -f 1 )
    OUTPUT_PATH=$OUTPUT_DIR/${ORGAN}.regulon_analysis.processed.csv.gz
    if [ ! -f "$OUTPUT_PATH" ]
    then
        qsub regulon_score_analysis_processing.sh $COMPLETE_PATH $OUTPUT_PATH
    fi
done
