#!/bin/bash

LEVEL=$1
INPUT_DIR="/home/chae/work/milk/universal_cell_embeddings/analysis/jaccard/milk_subtrees/${LEVEL}/"
MAPPED_ADATA_PATH="/home/chae/work/milk/universal_cell_embeddings/adata/IMA_sample.species_mapped.h5ad"
GT_PATH="/home/chae/work/milk/universal_cell_embeddings/analysis/jaccard/ground_truth/labeled_evolutionary_species_tree.nwk"
OUTPUT_DIR="/home/chae/work/milk/universal_cell_embeddings/analysis/jaccard/output/${LEVEL}/"

for INPUT_PATH in $INPUT_DIR/*nwk
do
    LABEL=$( basename -s ".nwk" $INPUT_PATH )
    #echo $LABEL
    #echo $OUTPUT_DIR
    qsub compute_species_weighted_jaccard.sh $INPUT_PATH $MAPPED_ADATA_PATH $GT_PATH $OUTPUT_DIR
done