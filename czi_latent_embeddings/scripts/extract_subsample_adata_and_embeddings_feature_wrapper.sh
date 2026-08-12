#!/bin/bash

SUBSAMPLES_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/data/tissue_subsets
for SUBSAMPLE_PATH in $SUBSAMPLES_DIR/*.ids.txt.gz
do
    for MODEL in scvi geneformer scgpt
    do
        LABEL=$( basename -s ".ids.txt.gz" $SUBSAMPLE_PATH )
        OUTPUT_PATH=$SUBSAMPLES_DIR/${LABEL}.embedding_${MODEL}.h5ad
        if [ ! -f "$OUTPUT_PATH" ]
        then
            qsub extract_subsample_adata_and_embeddings_feature.sh $SUBSAMPLE_PATH $MODEL $OUTPUT_PATH
            # echo $SUBSAMPLE_PATH
        fi
    done
done
