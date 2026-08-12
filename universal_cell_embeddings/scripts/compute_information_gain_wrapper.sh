#!/bin/bash

FILE_LEVEL="coarse_cell_type"
NUM_CELLS="1000000"
# Mode: coarse_cell_type || species || coarse_cell_type_species
MODE="$1"
TREE_PATH="/home/chae/work/milk/universal_cell_embeddings/milk_data/milk_trees/uce.ima_sample.euclidean.sample_${NUM_CELLS}.${FILE_LEVEL}_species.milk_celltype.replicate_001.euclidean.milk.tree.pkl"
DICT_PATH="/home/chae/work/milk/universal_cell_embeddings/milk_data/milk_trees/uce.ima_sample.euclidean.sample_${NUM_CELLS}.${FILE_LEVEL}_species.milk_celltype.replicate_001.euclidean.milk.clade_dict.pkl"
PARENT_CHILD_DICT_PATH="/home/chae/work/milk/universal_cell_embeddings/milk_data/milk_trees/uce.ima_sample.euclidean.sample_${NUM_CELLS}.${FILE_LEVEL}_species.milk_celltype.replicate_001.euclidean.milk.parent_child_dict.pkl"
ADATA_PATH="/home/chae/work/milk/universal_cell_embeddings/pub_data/adata/IMA_sample.species_mapped.h5ad"
OUTPUT_DIR="/home/chae/work/milk/universal_cell_embeddings/analysis/information_gain_analysis/${MODE}/"
# Case: 0, Shuffle: Non-zero positive integer (will be used as shuffle seed value)
SHUFFLE="$2"

CELL_LABELS_PATH="/home/chae/work/milk/universal_cell_embeddings/analysis/information_gain_analysis/${MODE}/uce.ima_sample.euclidean.sample_${NUM_CELLS}.${FILE_LEVEL}_species.milk_celltype.replicate_001.euclidean.milk.${MODE}s_list.csv.gz"

if [ "$MODE" == "species" ]; then
    CELL_LABELS_PATH="/home/chae/work/milk/universal_cell_embeddings/analysis/information_gain_analysis/${MODE}/uce.ima_sample.euclidean.sample_${NUM_CELLS}.${FILE_LEVEL}_species.milk_celltype.replicate_001.euclidean.milk.mapped_species_list.csv.gz"
elif [ "$MODE" == "coarse_cell_type_species" ]; then
    CELL_LABELS_PATH="/home/chae/work/milk/universal_cell_embeddings/analysis/information_gain_analysis/${MODE}/uce.ima_sample.euclidean.sample_${NUM_CELLS}.${FILE_LEVEL}_species.milk_celltype.replicate_001.euclidean.milk.observed_coarse_cell_type_mapped_species_pairs.csv.gz"
fi

zcat "$CELL_LABELS_PATH" | while IFS="," read -r line; do
    if [ "$SHUFFLE" == "0" ]; then
        qsub compute_information_gain.sh "$TREE_PATH" "$DICT_PATH" "$PARENT_CHILD_DICT_PATH" "$ADATA_PATH" "$MODE" "$line" "$OUTPUT_DIR" "$SHUFFLE"
    else
        qsub -t 1:$SHUFFLE compute_information_gain_shuffle.sh "$TREE_PATH" "$DICT_PATH" "$PARENT_CHILD_DICT_PATH" "$ADATA_PATH" "$MODE" "$line" "$OUTPUT_DIR" 
    fi
done