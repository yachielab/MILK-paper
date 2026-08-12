#!/bin/bash

LEVEL=$1
#NUM_ITER=$2
TREE_DIR="/home/brett/work/RepresentativeSubsampling/milk_development/universal_cell_embeddings/downsampling/uce.ima_sample.euclidean.sample_1000000.cell_type_species.milk_celltype.replicate_001.euclidean.milk.out/output/"
MAPPED_ADATA_PATH="/home/chae/work/milk/universal_cell_embeddings/pub_data/adata/IMA_sample.species_mapped.h5ad"
CHUNK_DIR="/home/chae/work/milk/universal_cell_embeddings/analysis/signal_dominance/${LEVEL}/milk_node_chunks/"
OUTPUT_DIR="/home/chae/work/milk/universal_cell_embeddings/analysis/signal_dominance/${LEVEL}/output/"

:'
for CHUNK_PATH in $CHUNK_DIR/*csv.gz
do
    for i in $(seq 1 $NUM_ITER)  
        do
            LABEL=$( basename -s ".csv.gz" $CHUNK_PATH )
            #echo $TREE_DIR $MAPPED_ADATA_PATH $CHUNK_PATH $i $OUTPUT_DIR
            qsub compute_shuffle_signal.sh $TREE_DIR $MAPPED_ADATA_PATH $CHUNK_PATH $OUTPUT_DIR $i
        done
done
'

for CHUNK_PATH in $CHUNK_DIR/*csv.gz
do 
    LABEL=$( basename -s ".csv.gz" $CHUNK_PATH )
    #echo $TREE_DIR $MAPPED_ADATA_PATH $CHUNK_PATH $i $OUTPUT_DIR
    qsub compute_shuffle_signal.sh $TREE_DIR $MAPPED_ADATA_PATH $CHUNK_PATH $OUTPUT_DIR 
done
