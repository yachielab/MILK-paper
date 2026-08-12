#!/bin/bash

PROJECT_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings
DATA_DIR=$PROJECT_DIR/data
DOWNSAMPLING_DIR=$PROJECT_DIR/downsampling
CZI_LABEL=czi.version_20240701

SUBSAMPLING_APPROACH=milk_celltype
for MODEL in scvi scgpt geneformer
do
    echo $MODEL
    MODEL_LABEL=embedding_${MODEL}
    SUBSAMPLES_DIR=$DOWNSAMPLING_DIR/${CZI_LABEL}.${MODEL_LABEL}.milk.out/subsamples
    for EMBEDDINGS_PATH in $SUBSAMPLES_DIR/*.csv.gz
    do
        SUBSAMPLE_PATH=$( echo $EMBEDDINGS_PATH | sed 's/.csv.gz/.subsample.txt.gz/g' )
        OUTPUT_PATH=$( echo $SUBSAMPLE_PATH | sed 's/.subsample.txt.gz/.h5ad/g' )
        if [ ! -f "$OUTPUT_PATH" ]
        then
            echo $OUTPUT_PATH
            qsub extract_subsampled_cell_type_adata.sh $SUBSAMPLE_PATH $OUTPUT_PATH
        fi
    done
done
