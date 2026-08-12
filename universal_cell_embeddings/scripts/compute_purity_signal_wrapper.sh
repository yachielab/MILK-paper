#!/bin/bash

FILE_LEVEL="$1"
NUM_CELLS="1000000"
TREE_PATH="/home/chae/work/milk/universal_cell_embeddings/milk_data/milk_trees/uce.ima_sample.euclidean.sample_${NUM_CELLS}.${FILE_LEVEL}_species.milk_celltype.replicate_001.euclidean.milk.tree.pkl"
DICT_PATH="/home/chae/work/milk/universal_cell_embeddings/milk_data/milk_trees/uce.ima_sample.euclidean.sample_${NUM_CELLS}.${FILE_LEVEL}_species.milk_celltype.replicate_001.euclidean.milk.internal_clade_dict.pkl"
MAPPED_ADATA_PATH="/home/chae/work/milk/universal_cell_embeddings/pub_data/adata/IMA_sample.species_mapped.h5ad"
CELL_LEVELS_PATH="/home/chae/work/milk/universal_cell_embeddings/analysis/purity_signal_analysis/${FILE_LEVEL}/uce.ima_sample.euclidean.sample_${NUM_CELLS}.${FILE_LEVEL}_species.milk_celltype.replicate_001.euclidean.milk.${FILE_LEVEL}s_list.csv.gz"
OUTPUT_DIR="/home/chae/work/milk/universal_cell_embeddings/analysis/purity_signal_analysis/${FILE_LEVEL}/"
# Case: 0, Shuffle: Non-zero positive integer (will be used as shuffle seed value)
SHUFFLE=$2

zcat "$CELL_LEVELS_PATH" | while IFS="," read -r line; do

    #if [ "$line" == "endothelial cell" ]; then
    #    echo $line
    #    qsub compute_purity_signal.sh "$TREE_PATH" "$DICT_PATH" "$MAPPED_ADATA_PATH" "$FILE_LEVEL" "$line" "$OUTPUT_DIR" "$SHUFFLE"
    #fi
    
    qsub compute_purity_signal.sh "$TREE_PATH" "$DICT_PATH" "$MAPPED_ADATA_PATH" "$FILE_LEVEL" "$line" "$OUTPUT_DIR" "$SHUFFLE"
done