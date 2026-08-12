#!/bin/bash

PROCESSED_DIR=/home/brett/work/FRACTAL2_development/development/biased_subsampling/demonstrations/workspace/human_fetal_cell_atlas/processed
DOWNSAMPLING_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/human_fetal_cell_atlas/downsampling/milk_global_threshold
SUBSAMPLES_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/human_fetal_cell_atlas/subsamples
for MILK_DIR in $DOWNSAMPLING_DIR/Eye*.milk.out
do
    ORGAN=$( basename $MILK_DIR | cut -d "." -f 1 )
    if [ "$ORGAN" = "Adrenal" ] || [ "$ORGAN" = "Cerebrum" ] || [ "$ORGAN" = "Cerebellum" ]
    then
        MEMORY="-l s_vmem=32G"
    else
        MEMORY="-l s_vmem=8G"
    fi
    ADATA_PATH=$PROCESSED_DIR/${ORGAN}.no_integration.complete.redo.h5ad
    METADATA_PATH=$PROCESSED_DIR/${ORGAN}.no_integration.complete.metadata.redo.csv.gz
    for SAMPLE_SIZE in 100 300 1000 3000 10000 30000
    do
        OUTPUT_PATH=$SUBSAMPLES_DIR/${ORGAN}.sample_${SAMPLE_SIZE}.milk_celltype.replicate_001.txt.gz
        if [ ! -f "$OUTPUT_PATH" ]
        then
            qsub $MEMORY downsampling_milk_celltype.sh $METADATA_PATH $MILK_DIR $SAMPLE_SIZE $OUTPUT_PATH
        fi
    done
    break
done
