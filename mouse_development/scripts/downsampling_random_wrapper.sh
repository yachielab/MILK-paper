#!/bin/bash

PROCESSED_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/mouse_development/processed
SUBSAMPLES_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/mouse_development/subsamples
for METADATA_PATH in $PROCESSED_DIR/mouse_development.Theiler_stage_*.no_integration.processed.metadata.csv.gz
do
    for SAMPLE_SIZE in 10000 30000 100000 300000 1000000
    do 
        qsub -l s_vmem=32G downsampling_random.sh $METADATA_PATH $SAMPLE_SIZE $SUBSAMPLES_DIR
    done
done