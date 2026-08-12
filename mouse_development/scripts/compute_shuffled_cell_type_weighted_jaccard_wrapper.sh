#!/bin/bash

NUM_ITER=10

INPUT_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/mouse_development/downsampling/milk_trees_atlas/mouse_development.concatenated.sample_30000.author_cell_type.milk_celltype.replicate_001.pcs.milk.out/output
MAPPED_ADATA_PATH=/home/chae/work/milk/mouse_development/pub_data/mapped_adata/mouse_development.concatenated.sample_30000.author_cell_type.milk_celltype.replicate_001.mapped.h5ad
GT_DIR=/home/chae/work/milk/mouse_development/pub_data/
OUTPUT_DIR=/home/chae/work/milk/mouse_development/analysis/jaccard/sample_30k/

for i in $(seq 1 $NUM_ITER)
do 
    qsub compute_shuffled_cell_type_weighted_jaccard.sh $INPUT_DIR $MAPPED_ADATA_PATH $GT_DIR $i $OUTPUT_DIR
done
