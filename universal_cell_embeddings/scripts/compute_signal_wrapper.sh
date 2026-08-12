#!/bin/bash

LEVEL=$1
TREE_DIR="/home/brett/work/RepresentativeSubsampling/milk_development/universal_cell_embeddings/downsampling/uce.ima_sample.euclidean.sample_1000000.${LEVEL}_species.milk_celltype.replicate_001.euclidean.milk.out/output/"
MAPPED_ADATA_PATH="/home/chae/work/milk/universal_cell_embeddings/pub_data/adata/IMA_sample.species_mapped.h5ad"
CHUNK_DIR="/home/chae/work/milk/universal_cell_embeddings/analysis/signal_dominance/${LEVEL}/milk_node_chunks/"
OUTPUT_DIR="/home/chae/work/milk/universal_cell_embeddings/analysis/signal_dominance/${LEVEL}/output/"

for CHUNK_PATH in $CHUNK_DIR/*csv.gz
do
    LABEL=$( basename -s ".csv.gz" $CHUNK_PATH )
    #echo $LABEL
    qsub compute_signal.sh $TREE_DIR $MAPPED_ADATA_PATH $CHUNK_PATH $OUTPUT_DIR
done