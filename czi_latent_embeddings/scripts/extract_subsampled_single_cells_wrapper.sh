#!/bin/bash

PROJECT_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings
DATA_DIR=$PROJECT_DIR/data
DOWNSAMPLING_DIR=$PROJECT_DIR/downsampling
CZI_LABEL=czi.version_20240701

CELL_TYPES_PATH=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/metadata/czi.version_20240701.cell_type_list.txt
N_CELL_TYPES=$( cat $CELL_TYPES_PATH | wc -l )

SUBSAMPLING_APPROACH=milk_celltype
for MODEL in scvi scgpt geneformer
do
    echo $MODEL
    MODEL_LABEL=embedding_${MODEL}
    SUBSAMPLES_DIR=$DOWNSAMPLING_DIR/${CZI_LABEL}.${MODEL_LABEL}.milk.out/subsamples
    EMBEDDINGS_DIR=$DATA_DIR/embeddings/${MODEL}
    for CUTOFF in 2000 # 500 750 1000 # 100 250 500 750 1000 2000
    do
        echo $CUTOFF
        qsub -t 1:${N_CELL_TYPES} -tc 10 extract_subsampled_single_cells.sh $SUBSAMPLES_DIR $SUBSAMPLING_APPROACH $MODEL $CUTOFF $DATA_DIR $EMBEDDINGS_DIR
    done
done