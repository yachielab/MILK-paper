#!/bin/bash

WORK_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/human_fetal_cell_atlas/subsamples
for SUBSAMPLE_PATH in $WORK_DIR/*.sample_*.milk*.replicate_001.txt.gz
do
    echo $SUBSAMPLE_PATH
    LABEL=$( basename $SUBSAMPLE_PATH | cut -d "." -f 1-3 )
    OUT_DIR=$( dirname $SUBSAMPLE_PATH )
    OUTPUT_PATH=$OUT_DIR/${LABEL}.cosine_distances.csv.gz
    if [ ! -f "$OUTPUT_PATH" ]
    then
        echo $SUBSAMPLE_PATH
        qsub pairwise_cosine_distances.sh $SUBSAMPLE_PATH $OUTPUT_PATH
    fi
    # echo $SUBSAMPLE_PATH
    # qsub pairwise_cosine_distances.sh $SUBSAMPLE_PATH $OUTPUT_PATH
done
