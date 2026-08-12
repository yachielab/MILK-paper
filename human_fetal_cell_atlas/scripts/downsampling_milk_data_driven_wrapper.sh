#!/bin/bash

DOWNSAMPLING_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/human_fetal_cell_atlas/downsampling/milk_global_threshold
SUBSAMPLES_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/human_fetal_cell_atlas/subsamples
for MILK_DIR in $DOWNSAMPLING_DIR/*.milk.out
do
    ORGAN=$( basename $MILK_DIR | cut -d "." -f 1 )
    if [ "$ORGAN" = "Adrenal" ] || [ "$ORGAN" = "Cerebrum" ] || [ "$ORGAN" = "Cerebellum" ]
    then
        MEMORY="-l s_vmem=64G"
    else
        MEMORY="-l s_vmem=32G"
    fi

    for SAMPLE_SIZE in 100 300 1000 3000 10000 30000
    do
        # OUTPUT_PATH=$SUBSAMPLES_DIR/${ORGAN}.sample_${SAMPLE_SIZE}.milk_unbiased.replicate_001.txt.gz
        # if [ ! -f "$OUTPUT_PATH" ]
        # then
        #     qsub $MEMORY downsampling_milk_unbiased.sh $MILK_DIR $SAMPLE_SIZE $OUTPUT_PATH
        # fi

        # OUTPUT_PATH=$SUBSAMPLES_DIR/${ORGAN}.sample_${SAMPLE_SIZE}.milk_cladesize.replicate_001.txt.gz
        # if [ ! -f "$OUTPUT_PATH" ]
        # then
        #     qsub $MEMORY downsampling_milk_cladesize.sh $MILK_DIR $SAMPLE_SIZE $OUTPUT_PATH
        # fi

        # OUTPUT_PATH=$SUBSAMPLES_DIR/${ORGAN}.sample_${SAMPLE_SIZE}.milk_spread.replicate_001.txt.gz
        # if [ ! -f "$OUTPUT_PATH" ]
        # then
        #     qsub $MEMORY downsampling_milk_spread.sh $MILK_DIR $SAMPLE_SIZE $OUTPUT_PATH
        # fi

        # OUTPUT_PATH=$SUBSAMPLES_DIR/${ORGAN}.sample_${SAMPLE_SIZE}.milk_specificity.replicate_001.txt.gz
        # if [ ! -f "$OUTPUT_PATH" ]
        # then
        #     qsub $MEMORY downsampling_milk_specificity.sh $MILK_DIR $SAMPLE_SIZE $OUTPUT_PATH
        # fi

        # OUTPUT_PATH=$SUBSAMPLES_DIR/${ORGAN}.sample_${SAMPLE_SIZE}.milk_combined.replicate_001.txt.gz
        # if [ ! -f "$OUTPUT_PATH" ]
        # then
        #     qsub $MEMORY downsampling_milk_combined.sh $MILK_DIR $SAMPLE_SIZE $OUTPUT_PATH
        # fi

        OUTPUT_PATH=$SUBSAMPLES_DIR/${ORGAN}.sample_${SAMPLE_SIZE}.milk_iteration.replicate_001.txt.gz
        if [ ! -f "$OUTPUT_PATH" ]
        then
            qsub $MEMORY downsampling_milk_iteration.sh $MILK_DIR $SAMPLE_SIZE $OUTPUT_PATH
        fi
    done
done
