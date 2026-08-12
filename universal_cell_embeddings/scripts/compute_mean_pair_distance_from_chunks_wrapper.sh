#!/bin/bash
. ~/.bashrc
. ~/.bash_profile
. ~/.bashrc.intr

INPUT_DIR="/home/chae/work/milk/universal_cell_embeddings/analysis/pair_distance/coarse_cell_type/cell_pair_chunk_data/chunk_pair_distance/"
OUTPUT_DIR="/home/chae/work/milk/universal_cell_embeddings/analysis/pair_distance/coarse_cell_type/cell_pair_chunk_data/chunk_mean_pair_distance/"

for INPUT_PATH in $INPUT_DIR/*chunk*.pair_distance.csv.gz
do 
    BASENAME=$(basename "$INPUT_PATH")
    OUTPUT_PATH="${OUTPUT_DIR}/${BASENAME/.pair_distance.csv.gz/.mean_pair_distance.csv.gz}"

    if [ ! -f "$OUTPUT_PATH" ]; then
        CCT=$(basename "$INPUT_PATH" | cut -d '.' -f5)
        qsub -N $CCT compute_mean_pair_distance_from_chunks.sh $INPUT_PATH $OUTPUT_DIR
    fi
    
done
