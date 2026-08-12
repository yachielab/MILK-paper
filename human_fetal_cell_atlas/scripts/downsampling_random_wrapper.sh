#!/bin/bash

PROCESSED_DIR=/home/brett/work/FRACTAL2_development/development/biased_subsampling/demonstrations/workspace/human_fetal_cell_atlas/processed
SUBSAMPLES_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/human_fetal_cell_atlas/subsamples
for METADATA_PATH in $PROCESSED_DIR/*.no_integration.complete.metadata.redo.csv.gz
do
    ORGAN=$( basename $METADATA_PATH | cut -d "." -f 1 )
    if [ "$ORGAN" = "293T_3T3" ]; then continue; fi
    for SAMPLE_SIZE in 100 300 1000 3000 10000 30000
    do 
        if [ "$ORGAN" = "Adrenal" ] || [ "$ORGAN" = "Cerebrum" ] || [ "$ORGAN" = "Cerebellum" ]
        then
            qsub -l s_vmem=64G downsampling_random.sh $METADATA_PATH $SAMPLE_SIZE $SUBSAMPLES_DIR
        else
            qsub -l s_vmem=32G downsampling_random.sh $METADATA_PATH $SAMPLE_SIZE $SUBSAMPLES_DIR
        fi
    done
done