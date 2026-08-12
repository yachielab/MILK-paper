#!/bin/bash

PROCESSED_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/mouse_development/processed
DOWNSAMPLING_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/mouse_development/downsampling
SUBSAMPLES_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/mouse_development/subsamples
for MILK_DIR in $DOWNSAMPLING_DIR/mouse_development.Theiler_stage_*.no_integration.milk.out
do
    LABEL=$( basename -s ".no_integration.milk.out" $MILK_DIR )
    METADATA_PATH=$PROCESSED_DIR/${LABEL}.no_integration.processed.metadata.csv.gz
    for SAMPLE_SIZE in 25000 50000 75000 # 10000 30000 100000 300000 1000000
        do 
        OUTPUT_PATH=$SUBSAMPLES_DIR/${LABEL}.sample_${SAMPLE_SIZE}.no_features.milk_unbiased.replicate_001.txt.gz
        if [ ! -f "$OUTPUT_PATH" ]
        then
            qsub -l s_vmem=32G downsampling_milk_unbiased.sh $MILK_DIR $SAMPLE_SIZE $OUTPUT_PATH
        fi
        OUTPUT_PATH=$SUBSAMPLES_DIR/${LABEL}.sample_${SAMPLE_SIZE}.author_cell_type.milk_celltype.replicate_001.txt.gz
        if [ ! -f "$OUTPUT_PATH" ]
        then
            qsub -l s_vmem=64G downsampling_milk_celltype.sh $MILK_DIR $METADATA_PATH $FEATURE_LABEL $SAMPLE_SIZE $OUTPUT_PATH
        fi
    done
done