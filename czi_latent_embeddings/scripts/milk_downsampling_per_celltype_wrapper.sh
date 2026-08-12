#!/bin/bash

CELL_TYPES_PATH=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/metadata/czi.version_20240701.cell_type_list.txt
N_CELL_TYPES=$( cat $CELL_TYPES_PATH | wc -l )
INPUT_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/downsampling
for DOWNSAMPLING_DIR in $INPUT_DIR/czi.version_20240701.embedding_*.milk.out
do
    qsub -t 1:${N_CELL_TYPES} -tc 20 milk_downsampling_per_celltype.sh $DOWNSAMPLING_DIR
    # qsub -t 1:1 milk_downsampling_per_celltype.sh $DOWNSAMPLING_DIR
done