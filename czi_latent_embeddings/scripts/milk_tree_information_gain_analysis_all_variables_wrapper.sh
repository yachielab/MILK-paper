#!/bin/bash

DOWNSAMPLING_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/downsampling/representative_subsamples
SUBSAMPLES_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/subsamples
OUTPUT_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/analysis/information_coverage
for MILK_DIR in $DOWNSAMPLING_DIR/*.euclidean.*.milk.out
do
    echo $MILK_DIR
    for METADATA_LABEL in dataset_id assay cell_type development_stage disease donor_id suspension_type tissue tissue_general cell_class cell_subclass organ system
    do
        LABEL=$( basename -s ".milk.out" $MILK_DIR )
        SUBSAMPLE_PATH=$SUBSAMPLES_DIR/${LABEL}.txt.gz
        OUTPUT_PATH=$OUTPUT_DIR/${LABEL}.information_gain_analysis.redo.${METADATA_LABEL}.csv.gz
        echo $OUTPUT_PATH
        if [ ! -f "$OUTPUT_PATH" ]
        then
            qsub milk_tree_information_gain_analysis_all_variables.sh $MILK_DIR $SUBSAMPLE_PATH $METADATA_LABEL $OUTPUT_PATH
        fi
    done
done
