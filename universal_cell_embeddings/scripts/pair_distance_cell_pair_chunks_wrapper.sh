#!/bin/bash

LEVEL="coarse_cell_type"
INPUT_DIR="/home/chae/work/milk/universal_cell_embeddings/milk_data/milk_subtrees/${LEVEL}/"
MAPPED_ADATA_PATH="/home/chae/work/milk/universal_cell_embeddings/pub_data/adata/IMA_sample.species_mapped.h5ad"
OUTPUT_DIR="/home/chae/work/milk/universal_cell_embeddings/analysis/pair_distance/${LEVEL}/"
CHUNK_SIZE="30000000"

for INPUT_PATH in $INPUT_DIR/*nwk
do
    LABEL=$( basename -s ".nwk" $INPUT_PATH ).pair_distance.csv.gz
    OUTPUT_PATH="${OUTPUT_DIR}/${LABEL}"
    
    if [ ! -f "$OUTPUT_PATH" ] && [[ ! "$OUTPUT_PATH" == *fibroblast* ]]; then
        #echo $OUTPUT_PATH
        qsub pair_distance_cell_pair_chunks.sh $INPUT_PATH $CHUNK_SIZE $MAPPED_ADATA_PATH $OUTPUT_DIR
    fi
done
