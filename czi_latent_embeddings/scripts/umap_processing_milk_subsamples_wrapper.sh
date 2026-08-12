#!/bin/bash

SUBSAMPLES_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/subsamples
UMAPS_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/analysis/umaps
for ADATA_PATH in $SUBSAMPLES_DIR/czi.version_20240701.embedding_*.*.sample_*.*.*.replicate_001.h5ad
do
    echo $ADATA_PATH
    SUBSAMPLE_PATH=$( echo $ADATA_PATH | sed 's/.h5ad/.txt.gz/g' )
    echo $SUBSAMPLE_PATH
    LABEL=$( basename -s ".h5ad" $ADATA_PATH )
    OUTPUT_PATH=$UMAPS_DIR/${LABEL}.umap.csv.gz
    if [ ! -f "$OUTPUT_PATH" ]
    then
        qsub umap_processing_milk_subsamples.sh $ADATA_PATH $SUBSAMPLE_PATH $OUTPUT_PATH
    fi
done