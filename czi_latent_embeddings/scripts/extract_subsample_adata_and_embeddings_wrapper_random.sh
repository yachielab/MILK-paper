#!/bin/bash

SUBSAMPLES_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/subsamples
for SUBSAMPLE_PATH in $SUBSAMPLES_DIR/czi.version_20240701.sample_*.*.random_*.replicate_001.txt.gz
do
    for MODEL in scvi geneformer scgpt
    do
        LABEL=$( basename -s ".txt.gz" $SUBSAMPLE_PATH | cut -d "." -f 3-6 )
        OUTPUT_PATH=$SUBSAMPLES_DIR/czi.version_20240701.embedding_${MODEL}.none.${LABEL}.h5ad
        if [ ! -f "$OUTPUT_PATH" ]
        then
            qsub extract_subsample_adata_and_embeddings_random.sh $SUBSAMPLE_PATH $MODEL $OUTPUT_PATH
        fi
    done
done
