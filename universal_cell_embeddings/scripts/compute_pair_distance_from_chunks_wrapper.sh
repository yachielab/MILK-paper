#!/bin/bash

LEVEL="coarse_cell_type"
CHUNKS_DIR="/home/chae/work/milk/universal_cell_embeddings/analysis/pair_distance/${LEVEL}/cell_pair_chunk_data/chunks_pkl/"
MILK_TREE_DIR="/home/chae/work/milk/universal_cell_embeddings/milk_data/milk_subtrees/${LEVEL}/"
MAPPED_ADATA_PATH="/home/chae/work/milk/universal_cell_embeddings/pub_data/adata/IMA_sample.species_mapped.h5ad"
OUTPUT_DIR="/home/chae/work/milk/universal_cell_embeddings/analysis/pair_distance/${LEVEL}/cell_pair_chunk_data/chunk_pair_distance/"
ORGAN="stem_cell"

for CHUNK_PATH in $CHUNKS_DIR/*pkl
do
    if [[ "$CHUNK_PATH" == *"$ORGAN"* ]];  then
        
        CCT=$(echo $(basename "$CHUNK_PATH") | cut -d '.' -f5)
        TREE_PATH=$(find "$MILK_TREE_DIR" -type f -name "*.nwk" | grep ".$CCT." || true)

        qsub -N "$ORGAN" compute_pair_distance_from_chunks.sh $TREE_PATH $CHUNK_PATH $MAPPED_ADATA_PATH $OUTPUT_DIR
    fi
    
done
