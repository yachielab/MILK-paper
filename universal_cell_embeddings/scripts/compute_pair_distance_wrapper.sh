#!/bin/bash

LEVEL=$1
INPUT_DIR="/home/chae/work/milk/universal_cell_embeddings/milk_data/milk_subtrees/${LEVEL}/"
MAPPED_ADATA_PATH="/home/chae/work/milk/universal_cell_embeddings/pub_data/adata/IMA_sample.species_mapped.h5ad"
OUTPUT_DIR="/home/chae/work/milk/universal_cell_embeddings/analysis/pair_distance/${LEVEL}/"

for INPUT_PATH in $INPUT_DIR/*nwk
do
    LABEL=$( basename -s ".nwk" $INPUT_PATH ).pair_distance.csv.gz
    OUTPUT_PATH="${OUTPUT_DIR}/${LABEL}"
    
    if [ ! -f "$OUTPUT_PATH" ]; then
        qsub compute_pair_distance.sh $INPUT_PATH $MAPPED_ADATA_PATH $OUTPUT_DIR
    fi
done
