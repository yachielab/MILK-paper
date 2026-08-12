#!/bin/bash
. ~/.bashrc
. ~/.bash_profile
. ~/.bashrc.intr

level="coarse_cell_type"

DISTANCE_DIR="/home/chae/work/milk/universal_cell_embeddings/analysis/pair_distance/${level}"

for DISTANCE_PATH in $DISTANCE_DIR/*chunk*.pair_distance.csv.gz 
do
    LABEL=$( basename -s ".csv.gz" $DISTANCE_PATH ).upgma_tree.nwk
    OUTPUT_PATH="${DISTANCE_DIR}/${LABEL}"

    if [ ! -f "$OUTPUT_PATH" ]; then
        #echo $OUTPUT_PATH
        qsub construct_upgma_tree.sh $DISTANCE_PATH
    fi
    
done