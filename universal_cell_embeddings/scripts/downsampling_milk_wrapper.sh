#!/bin/bash

SUBSAMPLES_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/universal_cell_embeddings/subsamples
METRIC=euclidean
MILK_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/universal_cell_embeddings/downsampling/uce.ima_sample.euclidean.milk.out
LABEL=$( basename -s ".milk.out" $MILK_DIR )
for SAMPLE_SIZE in 100000 300000 1000000
    do 
    OUTPUT_PATH=$SUBSAMPLES_DIR/${LABEL}.sample_${SAMPLE_SIZE}.no_features.milk_unbiased.replicate_001.txt.gz
    if [ ! -f "$OUTPUT_PATH" ]
    then
        qsub downsampling_milk_unbiased.sh $MILK_DIR $SAMPLE_SIZE $OUTPUT_PATH
    fi
    for FEATURE_LABEL in "cell_type_species" "coarse_cell_type_species" "tissue_species"
    do
        OUTPUT_PATH=$SUBSAMPLES_DIR/${LABEL}.sample_${SAMPLE_SIZE}.${FEATURE_LABEL}.milk_celltype.replicate_001.txt.gz
        if [ ! -f "$OUTPUT_PATH" ]
        then
            qsub downsampling_milk_feature.sh $MILK_DIR $FEATURE_LABEL $SAMPLE_SIZE $OUTPUT_PATH
        fi
    done
done
