#!/bin/bash

# Mode: coarse_cell_type || species || coarse_cell_type_species
MODE="$1"
TREE_PATH="/home/chae/work/milk/universal_cell_embeddings/milk_data/milk_trees/uce.ima_sample.euclidean.sample_1000000.coarse_cell_type_species.milk_celltype.replicate_001.euclidean.milk.tree.pkl"
DICT_PATH="/home/chae/work/milk/universal_cell_embeddings/milk_data/milk_trees/uce.ima_sample.euclidean.sample_1000000.coarse_cell_type_species.milk_celltype.replicate_001.euclidean.milk.clade_dict.pkl"
ADATA_PATH="/home/chae/work/milk/universal_cell_embeddings/pub_data/adata/uce.ima_sample.euclidean.sample_1000000.coarse_cell_type_species.milk_celltype.replicate_001.euclidean.milk.mapped.h5ad"
OUTPUT_DIR="/home/chae/work/milk/universal_cell_embeddings/analysis/purity_by_cladesize/${MODE}/raw_output/"
# Case: 0, Shuffle: Non-zero positive integer (will be used as shuffle seed value)
SHUFFLE="$2"

if [ "$MODE" == "coarse_cell_type" ]; then
    CELL_LABELS_PATH="/home/chae/work/milk/universal_cell_embeddings/analysis/purity_by_cladesize/${MODE}/uce.ima_sample.euclidean.sample_1000000.coarse_cell_type_species.milk_celltype.replicate_001.euclidean.milk.coarse_cell_types_list.csv.gz"
elif [ "$MODE" == "species" ]; then
    CELL_LABELS_PATH="/home/chae/work/milk/universal_cell_embeddings/analysis/purity_by_cladesize/${MODE}/uce.ima_sample.euclidean.sample_1000000.coarse_cell_type_species.milk_celltype.replicate_001.euclidean.milk.mapped_species_list.csv.gz"
elif [ "$MODE" == "coarse_cell_type_species" ]; then
    CELL_LABELS_PATH="/home/chae/work/milk/universal_cell_embeddings/analysis/purity_by_cladesize/${MODE}/uce.ima_sample.euclidean.sample_1000000.coarse_cell_type_species.milk_celltype.replicate_001.euclidean.milk.observed_coarse_cell_type_mapped_species_pairs.csv.gz"
fi

zcat "$CELL_LABELS_PATH" | while IFS="," read -r line; do
    if [ "$SHUFFLE" == "0" ]; then
        qsub compute_purity_by_cladesize.sh "$TREE_PATH" "$DICT_PATH" "$ADATA_PATH" "$MODE" "$line" "$OUTPUT_DIR" "$SHUFFLE"
    else
        qsub -t 1:$SHUFFLE compute_purity_by_cladesize_shuffle.sh "$TREE_PATH" "$DICT_PATH" "$ADATA_PATH" "$MODE" "$line" "$OUTPUT_DIR" 
    fi
done