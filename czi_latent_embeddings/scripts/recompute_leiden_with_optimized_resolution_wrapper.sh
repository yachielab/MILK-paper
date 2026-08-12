#!/bin/bash

INPUT_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/subsamples
OUTPUT_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/analysis/optimized_leiden_labels
for ADATA_PATH in $INPUT_DIR/czi.version_20240701.embedding_*.*.sample_*.*_disease.*.replicate_001.h5ad
do
    LABEL=$( basename -s ".h5ad" $ADATA_PATH )
    OUTPUT_PATH=$OUTPUT_DIR/${LABEL}.leiden_labels.tsv.gz
    if [ ! -f "$OUTPUT_PATH" ]
    then
        qsub recompute_leiden_with_optimized_resolution.sh $ADATA_PATH $OUTPUT_PATH
    fi
done