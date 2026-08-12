#!/bin/bash

DOWNSAMPLING_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/downsampling
OUTPUT_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/subsamples
for MILK_DIR in $DOWNSAMPLING_DIR/*.embedding_geneformer.euclidean.milk.out $DOWNSAMPLING_DIR/*.embedding_scgpt.euclidean.milk.out
do
    AGG_LABEL=$( basename -s ".euclidean.milk.out" $MILK_DIR | rev | cut -d "." -f 1 | rev )
    if [ "$AGG_LABEL" = "aggregated" ]; then continue; fi
    echo $MILK_DIR

    LABEL=$( basename -s ".milk.out" $MILK_DIR )
    for SUBSAMPLE_SIZE in 10000 30000 100000 300000 1000000
    do
        OUTPUT_PATH=$OUTPUT_DIR/${LABEL}.subsample_${SUBSAMPLE_SIZE}.milk_unbiased.csv.gz
        if [ ! -f "$OUTPUT_PATH" ]
        then
            echo $MILK_DIR
            echo $OUTPUT_PATH
            qsub milk_unbiased_subsampling.sh $MILK_DIR $SUBSAMPLE_SIZE $OUTPUT_PATH
        fi
    done
done