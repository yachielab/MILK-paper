#!/bin/bash

DOWNSAMPLING_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/downsampling/representative_subsamples
SUBSAMPLES_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/subsamples
OUTPUT_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/analysis/information_coverage
for MILK_DIR in $DOWNSAMPLING_DIR/*.euclidean.*.cell_type_disease.*.milk.out
do
    echo $MILK_DIR
    LABEL=$( basename -s ".milk.out" $MILK_DIR )
    SUBSAMPLE_PATH=$SUBSAMPLES_DIR/${LABEL}.txt.gz
    OUTPUT_PATH=$OUTPUT_DIR/${LABEL}.information_gain_analysis.csv.gz
    if [ ! -f "$OUTPUT_PATH" ]
    then
        qsub milk_tree_information_gain_analysis.sh $MILK_DIR $SUBSAMPLE_PATH $OUTPUT_PATH
    fi
done
