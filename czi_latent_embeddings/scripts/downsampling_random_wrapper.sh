#!/bin/bash

SUBSAMPLES_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/subsamples
for FEATURE_LABEL in "tissue_general" "tissue_disease" "tissue_general_disease" # "cell_type" "cell_type_disease"
do
    for SAMPLE_SIZE in 10000 30000 100000 300000 1000000
    do 
        qsub downsampling_random.sh $SAMPLE_SIZE $FEATURE_LABEL $SUBSAMPLES_DIR
    done
done