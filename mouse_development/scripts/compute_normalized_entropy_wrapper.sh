#!/bin/bash

NUM_ITER=$1

INPUT_PATH='/home/brett/work/RepresentativeSubsampling/milk_development/mouse_development/downsampling/milk_trees_atlas/mouse_development.concatenated.sample_30000.author_cell_type.milk_celltype.replicate_001.pcs.milk.out/output/'
ADATA_PATH='/home/chae/work/milk/mouse_development/pub_data/mapped_adata/mouse_development.concatenated.sample_30000.author_cell_type.milk_celltype.replicate_001.mapped.h5ad'
ENTROPY_PATH='/home/chae/work/milk/mouse_development/analysis/entropy/mouse_development.concatenated.sample_30000.author_cell_type.milk_celltype.replicate_001.pcs.milk.entropy.csv.gz'

for i in $(seq 1 $NUM_ITER)
do 
    qsub compute_normalized_entropy.sh $INPUT_PATH $ADATA_PATH $ENTROPY_PATH $i
done
