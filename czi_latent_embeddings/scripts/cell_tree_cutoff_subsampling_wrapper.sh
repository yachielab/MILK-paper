#!/bin/bash

DOWNSAMPLING_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/downsampling
CELL_TYPES_PATH=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/metadata/czi.version_20240701.cell_type_list.txt
N_CELL_TYPES=$( cat $CELL_TYPES_PATH | wc -l )
for INPUT_DIR in $DOWNSAMPLING_DIR/czi.version_20240701.embedding_*.milk.out/downsampling_per_celltype
do
    PARENT_DIR=$( dirname $INPUT_DIR )
    SUBSAMPLES_DIR=$PARENT_DIR/subsamples
    mkdir -p $SUBSAMPLES_DIR
    qsub -t 1:${N_CELL_TYPES} -tc 20 cell_tree_cutoff_subsampling.sh $INPUT_DIR $SUBSAMPLES_DIR
    # for CUTOFF in 100 250 500 750 1000 2000
    # do
    #     qsub -t 1:${N_CELL_TYPES} -tc 10 cell_tree_cutoff_subsampling.sh $INPUT_DIR $CUTOFF $SUBSAMPLES_DIR
    #     # qsub -t 1:1 -tc 10 cell_tree_cutoff_subsampling.sh $INPUT_DIR $CUTOFF $SUBSAMPLES_DIR
    # done
    # for CELL_TREE_PATH in $INPUT_DIR/*.pbz2
    # do
    #     for CUTOFF in 100 250 500 750 1000 2000
    #     do
    #         LABEL=$( basename -s ".pbz2" $CELL_TREE_PATH )
    #         OUTPUT_PATH=$SUBSAMPLES_DIR/${LABEL}.cutoff_${CUTOFF}.txt.gz
    #         qsub cell_tree_cutoff_subsampling.sh $CELL_TREE_PATH $CUTOFF $OUTPUT_PATH
    #     done
    # done
done